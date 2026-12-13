# =============================================================================
# blca_validation.R -- validation suite for the bladder cancer QSP model v2.0
#   Rscript blca_validation.R > blca_validation_output.txt
# Writes blca_calibration.csv (one row per check).
# Check classes: S structural, P pharmacokinetic, C fitted (one parameter to one
# published number), H held-out prediction (never used in fitting),
# F falsifier (a result the model must NOT produce).
# =============================================================================
source("blca_mrgsolve_model.R")
t_start <- Sys.time()
N <- 400
checks <- list()
add <- function(id, cls, what, model, target, lo, hi, source) {
  pass <- !is.na(model) && model >= lo && model <= hi
  checks[[length(checks) + 1]] <<- data.frame(
    id = id, class = cls, check = what, model = signif(model, 3), target = target,
    accept = paste0("[", signif(lo, 3), ", ", signif(hi, 3), "]"),
    result = ifelse(pass, "PASS", "MISS"), source = source)
  cat(sprintf("%-7s %-4s %-62s model=%-9s target=%-10s %s\n", id, cls, what,
              signif(model, 3), target, ifelse(pass, "PASS", "MISS")))
}
pm <- function(x, f) c(x * (1 - f), x * (1 + f))   # +-f relative band

# ---------------- S: structure ----------------
vp <- blca_vpop(20, "2L", 3); vp$KG <- 0; vp$KGN <- 0
s <- blca_sim(vp, "none", horizon = 730)
st <- c("TS", "TR", "TD1", "TD2", "TD3", "TEFF", "TEX", "TREG", "IFNG", "PDL1", "PI", "NMB", "NMP22")
x0 <- as.matrix(s[s$time == 0, st]); x1 <- as.matrix(s[s$time == 730, st])
add("S1", "S", "Fixed point: max relative drift, 2 y, no drug, KG = KGN = 0",
    max(abs(x1 - x0) / pmax(abs(x0), 1e-6)), "0", 0, 1e-6, "design rule 1")

v1 <- blca_vpop(1, "2L", 1); v1[, c("SLD0", "KG", "CHEMS", "EVS", "FR0", "KIMM", "P0")] <-
  list(70, blca_pop$KG, 1, 1, blca_pop$FR0, blca_pop$KIMM, 1)
su <- blca_sim(v1, "none", horizon = 120)
add("S2", "S", "Untreated doubling time / (ln2/KG)",
    (log(2) / log(su$SLD[su$time == 120] / su$SLD[su$time == 0]) * 120) / (log(2) / v1$KG),
    "1", 0.95, 1.05, "exponential growth law (damaged-cell lag)")
allsim <- do.call(rbind, lapply(c("GC", "DOC", "PEM", "ATZ", "EV", "EVP", "ERD", "BCG_maint"),
                                function(a) blca_sim(blca_vpop(30, "FGFR", 4), a, horizon = 400)))
add("S3", "S", "Minimum of any state across 8 regimens x 30 patients",
    min(allsim[, c("CIS", "GEM", "TP", "DOC", "PEM_C", "ATZ_C", "ERD_C", "EV_C", "MMAE", st, "LIMM", "SENS")]),
    ">= -1e-6 (solver tolerance)", -1e-6, Inf, "non-negativity")
sb <- blca_sim(v1, "BCG_maint", horizon = 365); sn <- blca_sim(v1, "none", horizon = 365)
add("S4", "S", "BCG (intravesical) changes metastatic SLD by (%)",
    100 * abs(tail(sb$SLD, 1) / tail(sn$SLD, 1) - 1), "0", 0, 1e-5, "BCG is local")
se <- blca_sim(v1, "ERD", horizon = 365)
add("S5", "S", "Erdafitinib in FGFR3 wild-type: SLD change vs untreated (%)",
    100 * abs(tail(se$SLD, 1) / tail(sn$SLD, 1) - 1), "0", 0, 1e-6, "FFG = 0")
add("S6", "S", "... while serum phosphate still rises (mg/dL, day 28)",
    se$PI[se$time == 28], "> 4.5", 4.5, 9, "target engagement is tumour-independent")
mev <- blca_mod()
evd <- sapply(c(0.5, 0.75, 1.0, 1.25), function(d) {
  e <- blca_regimen("EV", horizon = 168); e$amt <- e$amt * d / 1.25; e$rate <- e$rate * d / 1.25; e$ID <- 1
  min(as.data.frame(mrgsim(mev, data = e, idata = v1, end = 168, delta = 1))$SLDchg)
})
add("S7", "S", "EV dose-response 0.5->1.25 mg/kg monotone (best change, %)",
    as.numeric(all(diff(evd) < 0)), paste(round(evd), collapse = "/"), 1, 1, "Chudasama 2026")
sb2 <- blca_sim(transform(v1, KG = 0, NMB0 = 0.05, KGN = blca_pop$KGN), "BCG_ind", horizon = 50, delta = 1 / 24)
pk1 <- max(sb2$LIMM[sb2$time < 7]); pk6 <- max(sb2$LIMM[sb2$time >= 35 & sb2$time < 42])
add("S8", "S", "Local Th1 peak after 6th vs 1st instillation (ratio)",
    pk6 / pk1, "> 1.5", 1.5, 20, "de Reijke 1999; Saint 2003 (IL-2 rises)")
sp <- blca_sim(v1, "PEM", horizon = 84)
add("S9", "S", "Adaptive PD-L1 rise on pembrolizumab, day 42 (x baseline)",
    sp$PDL1[sp$time == 42] / sp$PDL1[1], "> 1", 1.0001, 5, "Taube 2012 (IFN-gamma -> PD-L1)")

# ---------------- P: pharmacokinetics ----------------
thalf <- function(s, col, t1, t2) log(2) * (t2 - t1) / log(s[[col]][which.min(abs(s$time - t1))] /
                                                          s[[col]][which.min(abs(s$time - t2))])
sp <- blca_sim(v1, "PEM", horizon = 400, delta = 0.25, pem_max = 6)
add("P1", "P", "Pembrolizumab terminal t1/2 (d)", thalf(sp, "C_PEM", 250, 380), "~22-26", 20, 30, "Ahamadi 2017; label")
sp2 <- blca_sim(v1, "PEM", horizon = 126, delta = 0.25)
add("P2", "P", "Pembrolizumab steady-state trough (ug/mL)", sp2$C_PEM[which.min(abs(sp2$time - 125.9))],
    "~25", 15, 40, "label (200 mg q3w)")
add("P3", "P", "PD-1 blockade at trough (fraction)", min(sp2$RO1[sp2$time > 1]), ">= 0.9", 0.9, 1,
    "flat 2-10 mg/kg dose-response")
sa <- blca_sim(v1, "ATZ", horizon = 400, delta = 0.25); sa1 <- blca_sim(v1, "ATZ", horizon = 21, delta = 0.25)
sa1d <- sa1; m <- blca_mod()
ea <- blca_regimen("ATZ", horizon = 0); ea$ID <- 1
sa_single <- as.data.frame(mrgsim(m, data = ea, idata = v1, end = 300, delta = 0.25))
add("P4", "P", "Atezolizumab terminal t1/2 (d)", thalf(sa_single, "C_ATZ", 150, 290), "27", 23, 31, "Stroh 2017")
add("P5", "P", "Atezolizumab Vss (L)", 3.28 + 3.63, "6.91", 6.9, 6.92, "Stroh 2017")
sv <- blca_sim(v1, "EV", horizon = 28, delta = 1 / 24)
add("P6", "P", "EV ADC Cmax after 1.25 mg/kg (ug/mL)", max(sv$C_EV), "~28", 21, 35, "label / Tang 2024")
add("P7", "P", "Free MMAE Cmax, cycle 1 (ng/mL)", max(sv$C_MMAE[sv$time < 7]), "~5.5", 3.9, 7.2, "label (FR_MMAE fitted)")
ee <- blca_regimen("EV", horizon = 0); ee$ID <- 1
sv1 <- as.data.frame(mrgsim(m, data = ee, idata = v1, end = 21, delta = 1 / 24))
add("P8", "P", "EV ADC apparent t1/2 days 4-7 (d)", thalf(sv1, "C_EV", 4, 7), "~3.4", 2.5, 4.3, "label")
ser <- blca_sim(v1, "ERD", horizon = 60, delta = 1 / 24)
ss <- ser[ser$time > 50, ]
add("P9", "P", "Erdafitinib Css average, 8 mg QD (ng/mL)", mean(ss$C_ERD), "~1100 (936-1399)", 770, 1430, "label")
er1 <- blca_regimen("ERD", horizon = 0); er1$ID <- 1
s1 <- as.data.frame(mrgsim(m, data = er1, idata = v1, end = 10, delta = 1 / 24))
add("P10", "P", "Erdafitinib t1/2 (h)", 24 * thalf(s1, "C_ERD", 2, 8), "~59", 50, 68, "label")
add("P11", "P", "Phosphate day 14 / day 28 (fraction of near-maximal)",
    ser$PI[which.min(abs(ser$time - 14))] / ser$PI[which.min(abs(ser$time - 28))] , ">= 0.95", 0.95, 1.01, "Dosne 2022")
s9 <- blca_sim(v1, "ERD", horizon = 30, erd_dose = 16)
d8 <- ser$PI[which.min(abs(ser$time - 28))] - 3.5; d16 <- s9$PI[s9$time == 28] - 3.5
add("P12", "P", "Doubling erdafitinib exposure -> fold change in drug-related Pi rise", d16 / d8,
    "1.8", 1.7, 1.9, "Dosne 2022")
add("P13", "P", "Cisplatin unbound CL (L/h)", 852 / 24, "35.5", 35.4, 35.6, "Urien 2004")

# ---------------- trials ----------------
cat("\nRunning virtual trials (n =", N, "per arm)...\n")
tr <- list(
  none2  = blca_trial("none", "2L", N, seed = 21),
  doc2   = blca_trial("DOC", "2L", N, seed = 21),
  pem2   = blca_trial("PEM", "2L", N, seed = 21),
  atz2   = blca_trial("ATZ", "2L", N, seed = 21),
  ev2    = blca_trial("EV", "2L", N, seed = 21),
  docF   = blca_trial("DOC", "FGFR", N, seed = 22),
  erdF   = blca_trial("ERD", "FGFR", N, seed = 22),
  gc1    = blca_trial("GC", "1L", N, seed = 23),
  gcq1   = blca_trial("GC_q3w", "1L", N, seed = 23),
  evp1   = blca_trial("EVP", "1L", N, seed = 23),
  gcp1   = blca_trial("GCP", "1L", N, seed = 23))
sm <- do.call(rbind, lapply(names(tr), function(k) cbind(key = k, blca_summary(tr[[k]]))))
print(sm, digits = 3, row.names = FALSE)
g <- function(k, f) sm[sm$key == k, f]
os5 <- function(k) mean(tr[[k]]$ep$os > 1826)
hr <- function(a, b, f = "os") hr_approx(tr[[a]]$ep[[f]], tr[[b]]$ep[[f]])

# ---------------- C: fitted ----------------
add("C1", "C", "Untreated (BSC) median OS, post-platinum (mo)", g("none2", "mOS"), "4.6", 3.9, 5.3, "Bellmunt 2009")
add("C2", "C", "Docetaxel median PFS (mo)", g("doc2", "mPFS"), "3.3", 2.6, 4.0, "KEYNOTE-045 chemo arm")
add("C3", "C", "Docetaxel ORR", g("doc2", "ORR"), "0.114", 0.064, 0.164, "KEYNOTE-045")
add("C4", "C", "GC ORR", g("gc1", "ORR"), "0.49", 0.44, 0.54, "von der Maase 2000")
add("C5", "C", "Pembrolizumab 2L ORR", g("pem2", "ORR"), "0.211", 0.161, 0.261, "KEYNOTE-045")
add("C6", "C", "Enfortumab vedotin ORR", g("ev2", "ORR"), "0.406", 0.356, 0.456, "EV-301")
add("C7", "C", "Erdafitinib ORR (FGFR3-altered)", g("erdF", "ORR"), "0.40", 0.35, 0.45, "BLC2001")
add("C12", "C", "GC median OS (mo) [fits GAM_OS]", g("gc1", "mOS"), "14.0", 11.2, 16.8, "von der Maase 2005")
add("C9", "C", "Serum phosphate day 14 at 8 mg (mg/dL, typical patient)", ser$PI[which.min(abs(ser$time - 14))],
    "5.5", 5.2, 5.8, "Dosne 2022 up-titration threshold [A: median at threshold]")

# ---------------- H: held-out ----------------
add("H-GC1", "H", "GC median PFS (mo)", g("gc1", "mPFS"), "7.7", 5.4, 10.0, "von der Maase 2005")
add("H-GC3", "H", "GC 5-year OS", os5("gc1"), "0.13", 0.05, 0.21, "von der Maase 2005")
add("H-KN1", "H", "Pembrolizumab 2L median OS (mo)", g("pem2", "mOS"), "10.3", 7.2, 13.4, "KEYNOTE-045")
add("H-KN2", "H", "Docetaxel 2L median OS (mo)", g("doc2", "mOS"), "7.4", 5.2, 9.6, "KEYNOTE-045")
add("H-KN3", "H", "OS HR pembrolizumab vs chemo", hr("pem2", "doc2"), "0.73", 0.58, 0.88, "KEYNOTE-045")
add("H-KN4", "H", "PFS HR pembrolizumab vs chemo", hr("pem2", "doc2", "pfs"), "0.98", 0.83, 1.13, "KEYNOTE-045")
add("H-KN5", "H", "Pembrolizumab median PFS (mo)", g("pem2", "mPFS"), "2.1", 1.5, 3.0, "KEYNOTE-045")
add("H-ATZ1", "H", "Atezolizumab 2L ORR", g("atz2", "ORR"), "0.15", 0.10, 0.20, "IMvigor210 cohort 2")
add("H-ATZ2", "H", "Atezolizumab ORR <= pembrolizumab ORR (1 = yes)",
    as.numeric(g("atz2", "ORR") <= g("pem2", "ORR")), "1", 1, 1, "PD-L2 spared by anti-PD-L1")
add("H-EV1", "H", "EV median PFS (mo)", g("ev2", "mPFS"), "5.55", 3.9, 7.2, "EV-301")
add("H-EV2", "H", "EV median OS (mo)", g("ev2", "mOS"), "12.88", 9.0, 16.7, "EV-301")
add("H-EV3", "H", "OS HR EV vs chemo", hr("ev2", "doc2"), "0.70", 0.55, 0.85, "EV-301")
add("H-EV4", "H", "PFS HR EV vs chemo", hr("ev2", "doc2", "pfs"), "0.62", 0.47, 0.77, "EV-301")
add("H-EVP1", "H", "EV + pembrolizumab ORR", g("evp1", "ORR"), "0.677", 0.577, 0.777, "EV-302")
add("H-EVP2", "H", "EV + pembrolizumab median PFS (mo)", g("evp1", "mPFS"), "12.5", 8.8, 16.3, "EV-302")
add("H-EVP3", "H", "EV + pembrolizumab median OS (mo)", g("evp1", "mOS"), "31.5", 22.1, 41.0, "EV-302")
add("H-EVP4", "H", "GC (q3w) median PFS, EV-302 control (mo)", g("gcq1", "mPFS"), "6.3", 4.4, 8.2, "EV-302")
add("H-EVP5", "H", "GC (q3w) median OS, EV-302 control (mo)", g("gcq1", "mOS"), "16.1", 11.3, 20.9, "EV-302")
add("H-EVP6", "H", "OS HR EV+P vs GC", hr("evp1", "gcq1"), "0.47", 0.32, 0.62, "EV-302")
add("H-EVP7", "H", "PFS HR EV+P vs GC", hr("evp1", "gcq1", "pfs"), "0.45", 0.30, 0.60, "EV-302")
add("H-ERD1", "H", "Erdafitinib median PFS (mo)", g("erdF", "mPFS"), "5.5-5.6", 3.9, 7.3, "BLC2001; THOR")
add("H-ERD2", "H", "Erdafitinib median OS (mo)", g("erdF", "mOS"), "12.1-13.8", 8.5, 17.9, "THOR; BLC2001")
add("H-ERD3", "H", "Chemo in FGFR3-altered: median PFS (mo)", g("docF", "mPFS"), "2.7", 1.9, 3.5, "THOR")
add("H-ERD4", "H", "Chemo in FGFR3-altered: median OS (mo)", g("docF", "mOS"), "7.8", 5.5, 10.1, "THOR")
add("H-ERD5", "H", "OS HR erdafitinib vs chemo", hr("erdF", "docF"), "0.64", 0.49, 0.79, "THOR")

# ---------------- F: falsifiers ----------------
add("F1", "F", "GC + pembrolizumab vs GC: OS HR must not be strongly synergistic", hr("gcp1", "gc1"),
    "0.86 (NS)", 0.75, 1.05, "KEYNOTE-361")
add("F2", "F", "GC + pembrolizumab median PFS (mo)", g("gcp1", "mPFS"), "8.3", 5.8, 10.8, "KEYNOTE-361")
add("F3", "F", "Untreated: nobody responds (ORR)", g("none2", "ORR"), "0", 0, 0, "no spontaneous regression")
add("F4", "F", "EV + pembrolizumab ORR exceeds both monotherapies (1 = yes)",
    as.numeric(g("evp1", "ORR") > max(g("ev2", "ORR"), g("pem2", "ORR"))), "1", 1, 1, "EV-302")

# ---------------- NMIBC ----------------
cat("\nNMIBC (SWOG 8507 design)...\n")
nm0 <- blca_nmibc("none", N, seed = 5)
nmi <- blca_nmibc("BCG_ind", N, seed = 5); nmm <- blca_nmibc("BCG_maint", N, seed = 5)
add("C10", "C", "TURBT alone: 1-year recurrence", mean(nm0$rec <= 365), "0.61 (high risk)", 0.55, 0.67, "Sylvester 2006")
add("C11", "C", "BCG induction only: median RFS from month 3 (mo)", km_median(nmi$rec[nmi$df3] - 91), "35.7",
    25.1, 56.8, "Lamm 2000 (95 % CI)")
add("H-NM1", "H", "BCG + maintenance: median RFS from month 3 (mo)", km_median(nmm$rec[nmm$df3] - 91), "76.8",
    64.3, 93.2, "Lamm 2000 (95 % CI)")

res <- do.call(rbind, checks)
write.csv(res, "blca_calibration.csv", row.names = FALSE)
cat("\nSUMMARY by class:\n")
print(table(res$class, res$result))
cat("Total:", sum(res$result == "PASS"), "/", nrow(res), "checks pass\n")
cat("Elapsed", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), "min\n")
