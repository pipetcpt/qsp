# ============================================================================
# CML QSP v2 — validation.  Rscript cml_validate.R   (~2-3 min)
# Structural (S), PK (P), fitted anchors (A) and held-out checks (H).
# Writes cml_validation_results.csv. Exit status 0 always; the PASS/MISS
# column is the result.
# ============================================================================
setwd(if (file.exists("cml_mrgsolve_model.R")) "." else "chronic-myeloid-leukemia/second_build")
source("cml_mrgsolve_model.R")
cal <- readRDS("cml_calibrated_params.rds")
mod <- cml_load(cml_mod())
P <- as.list(param(mod))
OM <- cal$omega
N <- 500
id <- cml_vp_idata(N, OM)
IM <- list(drug = "imatinib", mg = 400, ii = 1); IM800 <- list(drug = "imatinib", mg = 400, ii = 0.5)
NI <- list(drug = "nilotinib", mg = 300, ii = 0.5); DA <- list(drug = "dasatinib", mg = 100, ii = 1)
AS <- list(drug = "asciminib", mg = 40, ii = 0.5); AS200 <- list(drug = "asciminib", mg = 200, ii = 0.5)
at <- function(o, t, v) o[[v]][which.min(abs(o$time - t))]
res <- list()
chk <- function(id, what, value, lo, hi, target, source, role) {
  ok <- is.finite(value) && value >= lo && value <= hi
  res[[length(res) + 1]] <<- data.frame(id = id, check = what, role = role,
    model = signif(value, 4), target = target, band = sprintf("[%g, %g]", signif(lo, 3), signif(hi, 3)),
    result = if (ok) "PASS" else "MISS", source = source)
  cat(sprintf("%-4s %-4s %-64s %10.4g  %s\n", id, if (ok) "PASS" else "MISS", what, value, target))
}

# ── Structural ──────────────────────────────────────────────────────────────
chk("S1", "ODE states (>= 15)", length(init(mod)), 15, Inf, ">=15", "CLAUDE.md", "structural")
chk("S2", "treatment scenarios (>= 5)", length(CML_SCENARIOS), 5, Inf, ">=5", "CLAUDE.md", "structural")
u <- cml_sim(mod, 1, end = 3650, delta = 365)
cells <- c("Q", "P", "L1", "L2", "L3", "Y0", "Y1", "Y3", "E")
drift <- max(sapply(cells, function(v) abs(u[[v]][nrow(u)] / u[[v]][1] - 1)))
chk("S3", "untreated: max relative drift of cell/immune states over 10 y", drift, 0, 1e-6,
    "exact fixed point", "derived $MAIN", "structural")
chk("S4", "BCR-ABL1 IS at diagnosis (%)", u$IS[1], 90, 100, "~100 (IS baseline)", "IS definition", "structural")
allsim <- lapply(seq_along(CML_SCENARIOS), function(k) cml_sim(mod, k, end = 3650, delta = 7))
st <- names(init(mod))
mins <- sapply(allsim, function(o) min(unlist(o[st])))
nas <- sum(sapply(allsim, function(o) sum(!is.finite(as.matrix(o[sapply(o, is.numeric)])))))
chk("S5", "min state value over 8 scenarios x 10 y (>= -1e-9)", min(mins), -1e-9, Inf, ">= 0", "-", "structural")
chk("S6", "non-finite outputs over 8 scenarios", nas, 0, 0, "0", "-", "structural")
full <- cml_sim(mod, 2, end = 1830, delta = 7)
avg  <- cml_vp(mod, data.frame(ID = 1, POT = 1, IMM = 1), IM, end = 1830)
dev <- max(abs(log10(sapply(c(91, 365, 730, 1826), function(t) at(full, t, "IS") / at(avg, t, "IS")))))
chk("S7", "dosing-interval-averaged INH vs full PK: max |dlog10 IS| (3 mo-5 y)", dev, 0, 0.1,
    "< 0.1 log", "averaging approximation", "structural")
r1 <- cml_sim(mod, 1, end = 3650, delta = 365, par = list(FR0 = 1e-2))
chk("S8", "untreated T315I fraction drift over 10 y (neutral fitness)", abs(tail(r1$RFRAC, 1) / r1$RFRAC[1] - 1),
    0, 1e-3, "~0", "Leder 2011 (neutral)", "structural")

# ── PK ──────────────────────────────────────────────────────────────────────
pkss <- function(blk1, cn) {
  o <- mrgsim(mod, events = cml_events(list(blk1)), end = 30, delta = 1 / 96) %>% as.data.frame()
  w <- o$time >= 29 - 1e-9 & o$time < 30 - 1e-9
  list(cmin = min(o[[cn]][w]), cmax = max(o[[cn]][w]), auc = mean(o[[cn]][w]) * 24)
}
im <- pkss(blk("imatinib", 400, 1, 0, 30), "C_IM")
chk("P1", "imatinib 400 mg QD Cmin,ss (ng/mL)", im$cmin, 979 * 0.8, 979 * 1.2, "979 (SD 530)", "Larson 2008", "PK")
chk("P2", "imatinib t1/2 (h)", log(2) * P$V_IM / P$CL_IM * 24, 15, 21, "~18", "Peng 2004", "PK")
im8 <- pkss(blk("imatinib", 400, 0.5, 0, 30), "C_IM")
chk("P3", "imatinib 400 mg BID Cmin,ss (ng/mL)", im8$cmin, 2690 * 0.75, 2690 * 1.25, "2690 (median)", "Guilhot 2012 (TOPS)", "PK")
chk("P4", "nilotinib t1/2 (h)", log(2) * P$V_NI / P$CL_NI * 24, 15, 19, "~17", "Tanaka 2010", "PK")
chk("P5", "dasatinib t1/2 (h)", log(2) * P$V_DA / P$CL_DA * 24, 3, 5, "3-5", "Christopher 2008 / label", "PK")
as <- pkss(blk("asciminib", 40, 0.5, 0, 30), "C_AS")
chk("P6", "asciminib 40 mg BID daily AUC,ss (ng.h/mL)", as$auc, 12600 * 0.85, 12600 * 1.15, "12,600", "Darstein 2025", "PK")
chk("P7", "asciminib CL/F (L/h)", P$CL_AS / 24, 6.84 * 0.85, 6.84 * 1.15, "6.84", "Darstein 2025", "PK")

# ── Fitted anchors ──────────────────────────────────────────────────────────
oIM <- cml_vp(mod, id, IM, end = 1830)
oNI <- cml_vp(mod, id, NI, end = 1830)
oDA <- cml_vp(mod, id, DA, end = 1830)
oAS <- cml_vp(mod, id, AS, end = 400)
chk("A1", "imatinib EMR (IS <= 10 % at 3 mo)", frac_at(oIM, 91, 10), 0.59, 0.69, "64 %", "DASISION 5-y (Cortes 2016)", "fitted")
chk("A2", "imatinib MMR at 12 mo", frac_at(oIM, 365, 0.1), 0.17, 0.27, "22 %", "ENESTnd (Saglio 2010)", "fitted")
chk("A3", "imatinib CCyR (IS <= 1 %) by 12 mo", frac_by(oIM, 365, 1), 0.64, 0.74, "69 %", "IRIS (Druker 2006)", "fitted")
chk("A4", "imatinib MMR by 5 y", frac_by(oIM, 1826, 0.1), 0.55, 0.65, "60 %", "ENESTnd 5-y (Hochhaus 2016)", "fitted")
chk("A5", "imatinib MR4.5 by 5 y", frac_by(oIM, 1826, 0.0032), 0.26, 0.36, "31 %", "ENESTnd 5-y (Hochhaus 2016)", "fitted")
chk("A6", "nilotinib 300 BID MMR at 12 mo", frac_at(oNI, 365, 0.1), 0.39, 0.49, "44 %", "ENESTnd (Saglio 2010)", "fitted")
chk("A7", "dasatinib 100 QD MMR by 12 mo", frac_by(oDA, 365, 0.1), 0.41, 0.51, "46 %", "DASISION (Kantarjian 2010)", "fitted")
chk("A8", "asciminib 40 BID MMR at week 48", frac_at(oAS, 336, 0.1), 0.627, 0.727, "67.7 %", "ASC4FIRST (Hochhaus 2024)", "fitted")
tf <- cml_tfr(mod, id, IM, years = 7.5, follow = 36 * 30.44)
chk("A9", "EURO-SKI-like TFR: MMR retained at 6 mo", tf$mrfs(6), 0.56, 0.66, "61 %", "EURO-SKI (Saussele 2018)", "fitted")
oT <- cml_vp(mod, id, AS200, end = 400, par = list(FR0 = 1))
chk("A10", "T315I, asciminib 200 BID: MMR by 12 mo", frac_by(oT, 365, 0.1), 0.18, 0.38, "28 % (5/18)", "Hughes 2019", "fitted")
chk("A11", "untreated median time to AP/BC (months)", log(2) / P$HBC / 30.44, 52, 54, "53 (58 mo survival - ~5)", "Hehlmann 1993", "fitted")

# ── Held-out ────────────────────────────────────────────────────────────────
t1 <- cml_sim(mod, 2, end = 1830, delta = 1)
s1 <- (log(at(t1, 30, "IS")) - log(at(t1, 91, "IS"))) / 61
s2 <- (log(at(t1, 365, "IS")) - log(at(t1, 1095, "IS"))) / 730
chk("H1", "typical imatinib: first slope, month 1-3 (ln/day)", s1, 0.034, 0.070, "0.052 +/- 0.018", "Tang 2011", "held-out")
chk("H2", "typical imatinib: second slope, year 1-3 (ln/day)", s2, 0.0019, 0.0095, "0.0057 +/- 0.0038", "Tang 2011", "held-out")
chk("H3", "nilotinib EMR (IS <= 10 % at 3 mo)", frac_at(oNI, 91, 10), 0.80, 0.97, "89-91 %", "Hughes 2014", "held-out")
chk("H4", "dasatinib EMR", frac_at(oDA, 91, 10), 0.75, 0.92, "84 %", "DASISION 5-y (Cortes 2016)", "held-out")
chk("H5", "nilotinib MMR by 5 y", frac_by(oNI, 1826, 0.1), 0.67, 0.87, "77 %", "ENESTnd 5-y", "held-out")
chk("H6", "nilotinib MR4.5 by 5 y", frac_by(oNI, 1826, 0.0032), 0.44, 0.64, "54 %", "ENESTnd 5-y", "held-out")
chk("H7", "dasatinib MMR by 5 y", frac_by(oDA, 1826, 0.1), 0.66, 0.86, "76 %", "DASISION 5-y", "held-out")
chk("H8", "dasatinib MR4.5 by 5 y", frac_by(oDA, 1826, 0.0032), 0.32, 0.52, "42 %", "DASISION 5-y", "held-out")
chk("H9", "imatinib MMR by 12 mo (DASISION arm)", frac_by(oIM, 365, 0.1), 0.18, 0.38, "28 %", "Kantarjian 2010", "held-out")
chk("H10", "nilotinib CCyR (IS <= 1 %) by 12 mo", frac_by(oNI, 365, 1), 0.70, 0.90, "80 %", "Saglio 2010", "held-out")
o8 <- cml_vp(mod, id, IM800, end = 400)
chk("H11", "imatinib 800 - 400 mg: MMR at 12 mo (difference)", frac_at(o8, 365, 0.1) - frac_at(oIM, 365, 0.1),
    0, 0.20, "+6 points (46 vs 40 %)", "TOPS (Cortes 2010)", "held-out")
chk("H12", "imatinib MMR at week 48 (ASC4FIRST imatinib stratum)", frac_at(oIM, 336, 0.1), 0.30, 0.50,
    "40.2 %", "ASC4FIRST (Hochhaus 2024)", "held-out")
chk("H13", "imatinib: freedom from AP/BC at 5 y", mean(oIM$PFS[oIM$time == max(oIM$time)]), 0.88, 0.97,
    "93 %", "IRIS (Druker 2006)", "held-out")
chk("H14", "EURO-SKI-like TFR: MMR retained at 24 mo", tf$mrfs(24), 0.40, 0.60, "50 %", "EURO-SKI (Saussele 2018)", "held-out")
early <- mean(tf$trel <= 6 * 30.44) / max(mean(tf$trel <= 24 * 30.44), 1e-9)
chk("H15", "share of 24-mo relapses that occur by 6 mo", early, 0.70, 0.98, "78 % (EURO-SKI), 95 % (STIM)",
    "Saussele 2018; Mahon 2010", "held-out")
tfN <- cml_tfr(mod, id, NI, years = 43.5 / 12 + 1, follow = 400)
eligN <- tfN$out %>% filter(ID %in% tfN$elig, time >= tfN$stop_t - 365, time <= tfN$stop_t) %>%
  group_by(ID) %>% summarise(ok = all(IS <= 0.0032), .groups = "drop") %>% filter(ok) %>% pull(ID)
relN <- tfN$out %>% filter(ID %in% eligN, time > tfN$stop_t, time <= tfN$stop_t + 336) %>%
  group_by(ID) %>% summarise(ok = all(IS <= 0.1), .groups = "drop")
chk("H16", "ENESTfreedom-like TFR (MR4.5 1 y): MMR at 48 wk", mean(relN$ok), 0.42, 0.62, "51.6 %",
    "ENESTfreedom (Hochhaus 2017)", "held-out")
nl <- cml_sim(mod, 1, end = 15, delta = 1, blocks = list(blk("nilotinib", 400, 0.5, 0, 15)))
chk("H17", "nilotinib 400 BID: WBC reduction at day 15", 1 - at(nl, 15, "WBC") / nl$WBC[1], 0.70, 0.90, "82 %",
    "Tanaka 2010", "held-out")
tf4 <- cml_tfr(mod, id, IM, years = 4, follow = 200); tf9 <- cml_tfr(mod, id, IM, years = 9, follow = 200)
chk("H18", "TFR 6-mo MMR retention: 9 y minus 4 y of imatinib", tf9$mrfs(6) - tf4$mrfs(6), 0.001, 1,
    "> 0 (OR 1.14 per year)", "EURO-SKI (Saussele 2018)", "held-out")

out <- do.call(rbind, res)
write.csv(out, "cml_validation_results.csv", row.names = FALSE)
cat(sprintf("\n%d / %d checks pass\n", sum(out$result == "PASS"), nrow(out)))
print(table(out$role, out$result))
