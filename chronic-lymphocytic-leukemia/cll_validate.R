# ============================================================================
# CLL QSP v2 — validation.  Rscript cll_validate.R   (~1-2 min)
# Structural (S), PK (P), kinetic inputs (I), fitted anchors (A) and held-out
# checks (H).  Writes cll_validation_results.csv.  Exit status 0 always; the
# PASS/MISS column is the result.
# ============================================================================
CLL_DIR <- if (file.exists("cll_mrgsolve_model.R")) "." else "chronic-lymphocytic-leukemia"
source(file.path(CLL_DIR, "cll_mrgsolve_model.R"))
CLL_CAL_FILE <- file.path(CLL_DIR, "cll_calibrated_params.rds")
cal <- readRDS(CLL_CAL_FILE); pop <- cal$population
mod <- cll_load(cll_mod())
P <- modifyList(as.list(param(mod)), cal$typical)
at <- function(o, t, v) o[[v]][which.min(abs(o$time - t))]
res <- list()
chk <- function(id, what, value, lo, hi, target, source, role) {
  ok <- is.finite(value) && value >= lo && value <= hi
  res[[length(res) + 1]] <<- data.frame(id = id, check = what, role = role,
    model = signif(value, 4), target = target, band = sprintf("[%g, %g]", signif(lo, 3), signif(hi, 3)),
    result = if (ok) "PASS" else "MISS", source = source)
  cat(sprintf("%-4s %-4s %-62s %10.4g  %s\n", id, if (ok) "PASS" else "MISS", what, value, target))
}

# ── Structural ──────────────────────────────────────────────────────────────
n_ode <- length(names(as.list(init(mod))))   # every compartment is an ODE state
chk("S1", "ODE states (>= 15)", n_ode, 15, Inf, ">=15", "CLAUDE.md", "structural")
chk("S2", "treatment scenarios (>= 5)", length(CLL_SCENARIOS), 5, Inf, ">=5", "CLAUDE.md", "structural")
u <- mrgsim(mod, end = 60, delta = 0.25) %>% as.data.frame()
gr <- sapply(c("S_PB", "S_LN", "S_BM"), function(v) log(u[[v]][2] / u[[v]][1]) / 0.25)
chk("S3", "untreated: max spread of compartment growth rates at t=0 (1/d)", diff(range(gr)), 0, 1e-6,
    "balanced growth", "derived homing/death", "structural")
chk("S4", "untreated burden doubling time over day 0-60 (d)", log(2) / (log(at(u, 60, "BURDEN") / u$BURDEN[1]) / 60),
    P$LDT * 0.98, P$LDT * 1.02, "LDT = 365 d", "assumption", "structural")
allsim <- lapply(seq_along(CLL_SCENARIOS), function(k) cll_sim(mod, k, 730, 1))
st <- c("IB_GUT","IB_C","BTKF","VEN_GUT","VEN_C","VEN_P","OBI_C","OBI_P","S_PB","S_LN","S_BM",
        "R_PB","R_LN","R_BM","ADP","EFF","NB","PROL","T1","T2","T3","ANC","UA","RED")
mins <- sapply(allsim, function(o) min(unlist(o[intersect(st, names(o))]), na.rm = TRUE))
nas  <- sum(sapply(allsim, function(o) sum(!is.finite(as.matrix(o[sapply(o, is.numeric)])))))
chk("S5", "min state value over 7 scenarios x 2 y (>= -1e-9)", min(mins), -1e-9, Inf, ">= 0", "-", "structural")
chk("S6", "non-finite outputs over 7 scenarios", nas, 0, 0, "0", "-", "structural")
dd <- mrgsim(mod, end = 1)  %>% as.data.frame()
chk("S7", "derived untreated tissue death DT0 (1/d) > 0", dd$DTISS[1], 1e-6, 0.01, "> 0", "derived", "structural")
o5 <- allsim[[5]]
chk("S8", "after VenO washout: |ANC/ANC0 - 1| at day 730", abs(at(o5, 730, "ANC") / 4 - 1), 0, 0.02, "-> 0", "-", "structural")

# ── PK ──────────────────────────────────────────────────────────────────────
ib <- mrgsim(mod, events = ev_ibrutinib(0, 14), end = 14, delta = 1 / 96) %>% as.data.frame()
w <- ib$time >= 13 & ib$time <= 14
auc_ib <- sum(diff(ib$time[w]) * (head(ib$C_IB[w], -1) + tail(ib$C_IB[w], -1)) / 2) * 24
chk("P1", "ibrutinib 420 mg AUC24,ss (ng.h/mL)", auc_ib, 708 * 0.85, 708 * 1.15, "708", "Imbruvica label", "PK")
chk("P2", "ibrutinib t1/2 (h)", log(2) * P$V_IB / P$CL_IB * 24, 4, 6, "4-6", "Imbruvica label", "PK")
chk("P3", "BTK occupancy at trough, day 14 (%)", at(ib, 14, "BTK_OCC"), 95, 100, ">=95",
    "Advani 2013 / Byrd 2013", "PK")
ve <- mrgsim(mod, events = ev_venetoclax(0, 400, ramp = FALSE), end = 30, delta = 1 / 96) %>% as.data.frame()
w <- ve$time >= 28 & ve$time <= 29
auc_v <- sum(diff(ve$time[w]) * (head(ve$C_VEN[w], -1) + tail(ve$C_VEN[w], -1)) / 2) * 24
chk("P4", "venetoclax 400 mg Cmax,ss (ug/mL)", max(ve$C_VEN[w]), 2.1 * 0.75, 2.1 * 1.25, "2.1", "Venclexta label", "PK")
chk("P5", "venetoclax 400 mg AUC24,ss (ug.h/mL)", auc_v, 32.8 * 0.85, 32.8 * 1.15, "32.8", "Venclexta label", "PK")
chk("P6", "venetoclax tmax (h)", (ve$time[w][which.max(ve$C_VEN[w])] - 28) * 24, 5, 8, "5-8", "Venclexta label", "PK")
vw <- mrgsim(mod, events = ev(amt = 400, cmt = "VEN_GUT", ii = 1, addl = 27), end = 34, delta = 1 / 24) %>% as.data.frame()
s1 <- vw$time >= 30 & vw$time <= 34
t12v <- log(2) / -coef(lm(log(C_VEN) ~ time, data = vw[s1, ]))[2] * 24
chk("P7", "venetoclax terminal t1/2 (h)", t12v, 14, 30, "14-26", "label 26 h; reviews 14-18 h", "PK")
# label values come from CLL11 (obinutuzumab + chlorambucil, deep responses): use the
# VenO regimen, where target-mediated clearance has also vanished by cycle 6
ob <- mrgsim(mod, events = c(ev_obinutuzumab(0), ev_venetoclax(21, 315)), end = 400, delta = 0.05) %>% as.data.frame()
c6 <- ob$time >= 140 & ob$time <= 168
chk("P8", "obinutuzumab C6 Cmax, VenO regimen (ug/mL)", max(ob$C_OBI[c6]), 466 * 0.75, 466 * 1.25, "466", "Gazyva label (CLL popPK)", "PK")
auc_o <- sum(diff(ob$time[c6]) * (head(ob$C_OBI[c6], -1) + tail(ob$C_OBI[c6], -1)) / 2)
chk("P9", "obinutuzumab C6 AUC(28 d) (ug.d/mL)", auc_o, 8961 * 0.75, 8961 * 1.25, "8961", "Gazyva label", "PK")
tl <- ob$time >= 250 & ob$time <= 400
t12o <- log(2) / -coef(lm(log(C_OBI) ~ time, data = ob[tl, ]))[2]
chk("P10", "obinutuzumab terminal t1/2 (d)", t12o, 25, 32, "26-30", "Gazyva label", "PK")

# ── kinetic inputs reproduced (deuterium labelling) ─────────────────────────
ib28 <- mrgsim(mod, events = ev_ibrutinib(0, 60), end = 60, delta = 1) %>% as.data.frame()
occ <- at(ib28, 28, "BTK_OCC") / 100
adp <- 1 - exp(-P$KAD * 28)
chk("I1", "clone-average birth on ibrutinib, day 28 (%/d)",
    100 * P$BIRTH0 * (1 - P$EB_BTK * occ), 0.02, 0.10, "0.05", "Burger 2017", "input")
chk("I2", "blood CLL death on ibrutinib, day 28 (%/d)",
    100 * (P$DPB0 + (P$DPB_BTK - P$DPB0) * max(occ - occ * adp, 0)), 0.5, 3.0, "1.5 (0-3)", "Burger 2017", "input")
chk("I3", "tissue CLL death on ibrutinib, day 28 (%/d)",
    100 * (dd$DTISS[1] + (P$DT_BTK - dd$DTISS[1]) * max(occ - occ * adp, 0)), 1.7, 3.7, "2.7 +/- 1.0", "Wodarz 2014", "input")

# ── fitted anchors ──────────────────────────────────────────────────────────
o2 <- cll_sim(mod, 2, 1460, 1)
chk("A1", "redistributed tissue cells, year 1 (% of tissue burden)", 100 * at(o2, 365, "RED") / 1000, 22, 24.6, "23.3", "Wodarz 2014", "fitted")
chk("A2", "ibrutinib: blood MRD at 4 y (log10)", at(o2, 1456, "LOGMRD"), log10(3.8e-2) - 0.05, log10(3.8e-2) + 0.05,
    "log10(3.8e-2)", "Ahn 2018", "fitted")
o4 <- cll_sim(mod, 4, 400, 1)
chk("A3", "obinutuzumab: blood CLL at C1D22 / baseline", at(o4, 21, "CLL_PB") / o4$CLL_PB[1], 0.09, 0.11, "0.10",
    "Fischer 2017 (CLL14 run-in, qualitative)", "fitted")
o3 <- cll_sim(mod, 3, 730, 1)
chk("A4", "venetoclax ramp: blood CLL at day 7 / baseline", at(o3, 7, "CLL_PB") / o3$CLL_PB[1], 0.48, 0.52, "0.5",
    "Anderson 2016 / Roberts 2016 (qualitative)", "fitted")

kg <- cal$grids$kgrid
pop_sim <- function(k, tmrd, horizon) lapply(kg, function(kv) cll_sim(mod, k, horizon, 7, list(KV = kv)))
thr <- function(y, lev) { i <- which(y <= lev)[1]; if (is.na(i)) return(Inf); if (i == 1) return(0)
  exp(approx(y[(i - 1):i], log(kg[(i - 1):i]), lev)$y) }
pfrac <- function(kthr) 1 - pnorm((log(kthr) - log(pop$KV_med)) / pop$KV_omega)   # P(kV > threshold)
s5 <- pop_sim(5, 426, 3650)
pb426 <- sapply(s5, function(o) log10(max(at(o, 427, "MRD_PB"), 1e-30)))
bm426 <- sapply(s5, function(o) log10(max(at(o, 427, "MRD_BM"), 1e-30)))
chk("A5", "CLL14: uMRD <1e-4 in blood, EOT+3 mo (%)", 100 * pfrac(thr(pb426, -4)), 74, 78, "76", "Fischer 2019", "fitted")
chk("A6", "CLL14: uMRD <1e-6 in blood (NGS), EOT+3 mo (%)", 100 * pfrac(thr(pb426, -6)), 38, 42, "40", "Al-Sawaf 2021", "fitted")
oT <- cll_sim(mod, 5, 900, 1)
dbt <- log10(2) / ((log10(at(oT, 791, "MRD_PB")) - log10(at(oT, 426, "MRD_PB"))) / 365)
chk("A7", "MRD doubling time after VenO, typical patient (d)", dbt, 76, 84, "80", "Al-Sawaf 2021", "fitted")
chk("A8", "venetoclax 400 mg: ANC nadir, typical (10^9/L)", min(o3$ANC), 1.05, 1.15, "1.1", "Roberts 2016 (41 % G3-4)", "fitted")
ttp <- function(o) {
  nad <- which.min(o$BURDEN_REL); i <- seq_len(nrow(o))
  # iwCLL-type progression after the nadir: blood CLL >= 5 x10^9/L and >= 1.5x
  # its nadir, or total burden back to >= 50 % of baseline
  pd <- (o$CLL_PB >= 5 & o$CLL_PB >= 1.5 * min(o$CLL_PB[i >= nad]) ) | o$BURDEN_REL >= 0.5
  j <- which(pd & i > nad)[1]
  if (is.na(j)) Inf else o$time[j] }
fg <- cal$grids$fgrid; tib <- cal$grids$ttp_ib; okf <- is.finite(tib)
pfs_ib <- function(t) { ft <- exp(approx(tib[okf], log(fg[okf]), t, rule = 2)$y)
  1 - pop$PR_CARRY * (1 - pnorm((log(ft) - log(pop$FR0_med)) / pop$FR0_omega)) }
chk("A9", "RESONATE-2: PFS at 5 y on ibrutinib (%)", 100 * pfs_ib(5 * 365.25), 68, 72, "70", "Burger 2020", "fitted")
chk("A10", "RESONATE-2: PFS at 7 y (%)", 100 * pfs_ib(7 * 365.25), 57, 61, "59", "Barr 2022", "fitted")

# ── held-out ────────────────────────────────────────────────────────────────
pk <- o2$time[which.max(o2$ALC[o2$time <= 365])]
chk("H1", "ibrutinib: time of ALC peak (d)", pk, 0, 60, "within 2 months", "Byrd 2013 / PCYC-1102", "held-out")
chk("H2", "ibrutinib: ALC at 8 months / baseline", at(o2, 243, "ALC") / o2$ALC[1], 0, 1, "< 1 (resolved)", "Woyach 2014", "held-out")
chk("H3", "ibrutinib: lymph-node burden at 6 months / baseline", at(o2, 182, "LN_REL"), 0, 0.5, "<= 0.5 (ORR 86 %)", "Burger 2015", "held-out")
chk("H4", "CLL14: uMRD <1e-4 in marrow, EOT+3 mo (%)", 100 * pfrac(thr(bm426, -4)), 47, 67, "57 (ITT)", "Fischer 2019", "held-out")
tt5 <- sapply(s5, ttp)
pfs_vo <- function(t) { i <- which(tt5 > t)[1]; if (is.na(i)) return(0); if (i == 1) return(1)
  kth <- exp(approx(c(tt5[i - 1], tt5[i]), log(kg[(i - 1):i]), t)$y); pfrac(kth) }
chk("H5", "CLL14: PFS at 5 y after VenO (%)", 100 * pfs_vo(5 * 365.25), 52.6, 72.6, "62.6", "Al-Sawaf 2023", "held-out")
chk("H6", "CLL14: PFS at 6 y after VenO (%)", 100 * pfs_vo(6 * 365.25), 43.1, 63.1, "53.1", "Al-Sawaf 2024", "held-out")
s6 <- lapply(kg, function(kv) cll_sim(mod, 6, 421, 421, list(KV = kv)))
pb6 <- sapply(s6, function(o) log10(max(tail(o$MRD_PB, 1), 1e-30)))
bm6 <- sapply(s6, function(o) log10(max(tail(o$MRD_BM, 1), 1e-30)))
chk("H7", "CAPTIVATE MRD cohort: uMRD in blood after 12 cycles I+V (%)", 100 * pfrac(thr(pb6, -4)), 62, 88, "75", "Wierda 2021", "held-out")
chk("H8", "CAPTIVATE MRD cohort: uMRD in marrow (%)", 100 * pfrac(thr(bm6, -4)), 55, 81, "68", "Wierda 2021", "held-out")
chk("H9", "obinutuzumab 1000 mg x6: lymph-node burden at C6 end / baseline", at(o4, 168, "LN_REL"), 0.30, 0.60,
    "~0.5 (ORR 49 %)", "Byrd 2016 (GAGE)", "held-out")
e2000 <- ev(amt = c(100, 900, 1000, 2000, 2000, rep(2000, 5)), cmt = "OBI_C", time = c(0, 1, 2, 7, 14, 28 * 1:5))
o42 <- mrgsim(mod, events = e2000, end = 200, delta = 1) %>% as.data.frame()
chk("H10", "obinutuzumab 2000 vs 1000 mg: ratio of LN burden at C6 end", at(o42, 168, "LN_REL") / at(o4, 168, "LN_REL"),
    0, 0.99, "< 1 (ORR 67 vs 49 %)", "Byrd 2016 (GAGE)", "held-out")
chk("H11", "RESONATE-2: PFS at 8.9 y (= median) (%)", 100 * pfs_ib(8.9 * 365.25), 40, 60, "50", "Barr 2022", "held-out")
o7 <- cll_sim(mod, 7, 60, 0.05)
o3f <- cll_sim(mod, 3, 60, 0.05)
chk("H12", "TLS: peak urate, 400 mg day 1 / 5-week ramp", max(o7$UA) / max(o3f$UA), 1.01, Inf, "> 1", "label ramp rationale", "held-out")
chk("H13", "VenO: ANC nadir, typical (10^9/L)", min(o5$ANC), 0.5, 1.5, "~1 (G3-4 in 53 %)", "Fischer 2019", "held-out")
chk("H14", "VenO: normal B cells 6 months after last obinutuzumab / baseline", at(o5, 140 + 182, "NB") / 0.1, 0, 0.5,
    "< 0.5 (prolonged B-cell depletion)", "Goede 2014", "held-out")

out <- do.call(rbind, res)
write.csv(out, file.path(CLL_DIR, "cll_validation_results.csv"), row.names = FALSE)
cat(sprintf("\n%d / %d checks pass\n", sum(out$result == "PASS"), nrow(out)))
print(table(out$role, out$result))
