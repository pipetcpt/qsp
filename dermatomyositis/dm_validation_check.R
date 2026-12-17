# =============================================================================
#  DERMATOMYOSITIS QSP MODEL — VALIDATION HARNESS
#  dm_validation_check.R
# =============================================================================
#
#  Every number quoted in dm_validation_report.md and in the header of
#  dm_mrgsolve_model.R is produced by this script. Run it with
#
#      Rscript dm_validation_check.R
#
#  It writes dm_validation_results.csv and prints a PASS/FAIL line per check.
#  Exit status is 0 only if no check FAILs.
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
})

DM_SOURCE_ONLY <- TRUE
.dir <- if (nzchar(Sys.getenv("DM_DIR"))) Sys.getenv("DM_DIR") else "."
source(file.path(.dir, "dm_mrgsolve_model.R"))

RES <- list()
chk <- function(group, what, value, target, lo, hi, units = "") {
  ok <- isTRUE(is.finite(value) && value >= lo && value <= hi)
  RES[[length(RES) + 1]] <<- data.frame(
    group = group, check = what, value = round(value, 4),
    target = target, lo = lo, hi = hi, units = units,
    result = if (ok) "PASS" else "FAIL", stringsAsFactors = FALSE)
  cat(sprintf("  [%s] %-52s %10.3f   (target %s, accept %g-%g)\n",
              if (ok) "PASS" else "FAIL", what, value, target, lo, hi))
  invisible(ok)
}
note <- function(group, what, value, target, units = "") {
  RES[[length(RES) + 1]] <<- data.frame(
    group = group, check = what, value = round(value, 4), target = target,
    lo = NA, hi = NA, units = units, result = "NOTE", stringsAsFactors = FALSE)
  cat(sprintf("  [NOTE] %-52s %10.3f   (%s)\n", what, value, target))
}

hdr <- function(x) cat(sprintf("\n%s\n%s\n", x, strrep("-", nchar(x))))

scen <- dm_scenarios(365)
TYP  <- dm_run_tis(scen[[1]], end = 365 * 24, delta = 12)
atwk <- function(df, w, col) df[[col]][which.min(abs(df$time / 168 - w))]

# =============================================================================
hdr("1. STRUCTURAL INTEGRITY")
# =============================================================================
ncmt <- length(names(mrgsolve::init(mod_dm)))
chk("structure", "compartments (project minimum 15)", ncmt, "31", 15, 99)
chk("structure", "treatment scenarios (project minimum 5)",
    length(scen), ">= 5", 5, 99)

# The model must build and run without the solver complaining.
ok_run <- all(is.finite(as.matrix(TYP[, c("MUS", "CAP", "CK", "MMT8", "CDASI", "FVC")])))
chk("structure", "no non-finite values over 1 year", as.numeric(ok_run), "1", 1, 1)

# Every state that is a fraction must stay inside its range, in every scenario
# and at every time point. This is the check version 1 of this model failed.
rng <- do.call(rbind, lapply(seq_along(scen), function(i) {
  d <- dm_run(scen[[i]], end = 365 * 24 * 2, delta = 24)
  data.frame(minCAP = min(d$CAP), maxCAP = max(d$CAP),
             minMUS = min(d$MUS), maxMUS = max(d$MUS),
             minMMT = min(d$MMT8), maxMMT = max(d$MMT8),
             minCK  = min(d$CK),   maxCK  = max(d$CK),
             minFVC = min(d$FVC),  maxFVC = max(d$FVC),
             maxISG = max(d$ISG))
}))
chk("bounded", "capillary density stays in (0,1], all scenarios, 2 y",
    as.numeric(min(rng$minCAP) > 0 && max(rng$maxCAP) <= 1.0001), "1", 1, 1)
chk("bounded", "myofibre mass stays in (0,1], all scenarios, 2 y",
    as.numeric(min(rng$minMUS) > 0 && max(rng$maxMUS) <= 1.0001), "1", 1, 1)
chk("bounded", "MMT-8 stays in [0,150], all scenarios, 2 y",
    as.numeric(min(rng$minMMT) >= 0 && max(rng$maxMMT) <= 150.001), "1", 1, 1)
chk("bounded", "CK stays below 50,000 U/L, all scenarios, 2 y",
    max(rng$maxCK), "< 50000", 0, 50000, "U/L")
chk("bounded", "FVC stays in [0,100], all scenarios, 2 y",
    as.numeric(min(rng$minFVC) >= 0 && max(rng$maxFVC) <= 100.001), "1", 1, 1)
chk("bounded", "ISG score stays below 25, all scenarios, 2 y",
    max(rng$maxISG), "< 25", 0, 25)

# Loop gain of the autoantibody -> interferon -> B cell -> autoantibody circuit.
# Version 1 of this model had a linear version of this loop with gain 1.6 and
# therefore no bounded solution; the saturating form must have gain < 1.
p <- as.list(param(mod_dm))
dIFN_dAAB <- local({
  f <- function(a) p$IFNK0 * (1 + p$IFNIMAX * a^p$IFNABH /
                               (p$IFNAB50^p$IFNABH + a^p$IFNABH)) / p$IFNKOUT
  a <- p$AAB0P; (f(a * 1.001) - f(a / 1.001)) / (a * 1.001 - a / 1.001)
})
dISG_dIFN <- p$ISGKIN / p$ISGKOUT
dB_dISG   <- p$BKIN * p$BAFFMAX * p$BAFF50 / (p$BAFF50 + dISG_dIFN)^2 / p$BKOUT
dAAB_dB   <- (p$PCKIN / p$PCKOUT) * (p$ABKSYN / p$ABKOUT)
gain <- dIFN_dAAB * dISG_dIFN * dB_dISG * dAAB_dB
chk("stability", "loop gain of the AAB-IFN-B-AAB circuit", gain, "< 1", 0, 0.999)

# =============================================================================
hdr("2. THE PATIENT AT PRESENTATION  (typical, untreated, t = 0)")
# =============================================================================
b <- TYP[1, ]
chk("baseline", "MMT-8 (ProDERM baseline mean 120.9 / 150)", b$MMT8, "120.9", 115, 127)
chk("baseline", "creatine kinase (Schiopu DM median 415 U/L)", b$CK, "415", 300, 650, "U/L")
chk("baseline", "CDASI activity (Pandya mean 23.4, SD 12.9)", b$CDASI, "23.4", 20, 27)
chk("baseline", "IFN score, fold over healthy (Baechler 14.6/5.0)", b$ISG, "2.9", 2.5, 3.4)
chk("baseline", "FVC, no ILD", b$FVC, "> 90", 90, 100, "%")
note("baseline", "capillary density", b$CAP, "fraction of normal")
note("baseline", "myofibre mass", b$MUS, "fraction of normal")
chk("baseline", "physician global activity (ProDERM 4.97)", b$PHYSGA, "4.97", 4.4, 5.5)
chk("baseline", "patient global activity (ProDERM 5.82)",   b$PTGA,   "5.82", 5.2, 6.4)
chk("baseline", "HAQ (ProDERM 1.31)",                       b$HAQ,    "1.31", 1.1, 1.5)
chk("baseline", "extramuscular activity (ProDERM 4.20)",    b$EXTRA,  "4.20", 3.7, 4.7)

# Nothing except the two slow structural states may jump at t = 0: the fast
# variables are initialised at their quasi-steady state.
d0 <- dm_run(scen[[1]], end = 24, delta = 1)
rel <- function(col) abs(d0[[col]][25] - d0[[col]][1]) / max(abs(d0[[col]][1]), 1e-9)
for (v in c("IFN", "ISG", "COMP", "AAB", "BCELL", "PLASMA", "CD8", "TREG", "TH17"))
  chk("startup", sprintf("24 h drift in %s (quasi-steady state)", v),
      100 * rel(v), "< 2%", 0, 2, "%")

# =============================================================================
hdr("3. ANTI-MDA5 PHENOTYPE")
# =============================================================================
md <- dm_run(list(par = list(MDA5 = 1), ev = NULL), end = 24, delta = 24)[1, ]
chk("mda5", "CK is near-normal (clinically amyopathic)", md$CK, "< 250 U/L", 100, 250, "U/L")
chk("mda5", "FVC at presentation (Wu 2025 median 66.8%)", md$FVC, "66.8", 60, 75, "%")
chk("mda5", "MMT-8 unchanged vs MDA5-negative", abs(md$MMT8 - b$MMT8), "0", 0, 1)
md52 <- dm_run(list(par = list(MDA5 = 1), ev = NULL), end = 365 * 24, delta = 24)
chk("mda5", "untreated FVC falls further than MDA5-negative over 1 y",
    atwk(TYP, 52, "FVC") - md52$FVC[nrow(md52)], "> 10 points", 10, 90, "points")

# =============================================================================
hdr("4. NATURAL HISTORY AND TREATMENT, TYPICAL PATIENT")
# =============================================================================
runs <- lapply(scen, function(s) dm_run_tis(s, end = 365 * 24, delta = 24))
unt <- runs[[1]]; pred <- runs[[2]]; ivig <- runs[[4]]; rtx <- runs[[5]]; bari <- runs[[6]]

chk("history", "untreated MMT-8 falls over 1 year",
    atwk(unt, 0, "MMT8") - atwk(unt, 52, "MMT8"), "> 15 points", 15, 70, "points")
chk("history", "untreated capillary density falls over 1 year",
    atwk(unt, 0, "CAP") - atwk(unt, 52, "CAP"), "> 0.10", 0.10, 0.50)
chk("history", "untreated TIS stays at no improvement at 6 months",
    atwk(unt, 24, "TIS"), "0", 0, 7.5)

chk("steroid", "prednisone lowers CK by 12 weeks",
    100 * (1 - atwk(pred, 12, "CK") / atwk(pred, 0, "CK")), "> 30%", 30, 95, "%")
chk("steroid", "prednisone raises MMT-8 by 12 weeks",
    atwk(pred, 12, "MMT8") - atwk(pred, 0, "MMT8"), "> 5 points", 5, 40, "points")

# The clinically important asymmetry: glucocorticoid treats the muscle much
# better than it treats the rash. This is an output of the model structure
# (skin is driven by the ISG score, muscle by complement and ischaemia), not a
# parameter that was set to make it so.
musc_resp <- 100 * (atwk(pred, 12, "MMT8") - atwk(pred, 0, "MMT8")) /
             (150 - atwk(pred, 0, "MMT8"))
skin_resp <- 100 * (1 - atwk(pred, 12, "CDASI") / atwk(pred, 0, "CDASI"))
chk("steroid", "muscle response exceeds skin response on steroid alone",
    musc_resp - skin_resp, "> 5 points", 5, 100, "points")
note("steroid", "muscle response to prednisone at 12 weeks", musc_resp, "% of deficit")
note("steroid", "skin response to prednisone at 12 weeks",   skin_resp, "% fall in CDASI")

chk("jak", "baricitinib clears the rash (STIR: CDASI fell 66%)",
    100 * (1 - atwk(bari, 12, "CDASI") / atwk(bari, 0, "CDASI")), "about 66%", 50, 80, "%")
# Baricitinib blocks transduction, so the ISG score must fall much further
# than interferon output does. This separation is the model's mechanistic
# claim about JAK inhibition and is worth asserting explicitly.
dISG <- 100 * (1 - atwk(bari, 12, "ISG") / atwk(bari, 0, "ISG"))
dIFN <- 100 * (1 - atwk(bari, 12, "IFN") / atwk(bari, 0, "IFN"))
chk("jak", "ISG score falls much further than IFN output", dISG - dIFN,
    "> 25 points", 25, 100, "points")

chk("rtx", "rituximab depletes CD20+ B cells within 4 weeks",
    100 * (1 - atwk(rtx, 4, "BCELL") / atwk(rtx, 0, "BCELL")), "> 90%", 90, 100, "%")
# Plasma cells are CD20-negative, so autoantibody must fall slowly and only
# partially - which is why RIM separated from its control arm so weakly.
chk("rtx", "autoantibody at 4 weeks has barely moved",
    100 * (1 - atwk(rtx, 4, "AAB") / atwk(rtx, 0, "AAB")), "< 35%", 0, 35, "%")
chk("rtx", "autoantibody is not abolished at 1 year (long-lived plasma cells)",
    100 * atwk(rtx, 52, "AAB") / atwk(rtx, 0, "AAB"), "> 15%", 15, 100, "%")

chk("ivig", "IVIG outperforms prednisone alone on MMT-8 at 6 months",
    atwk(ivig, 24, "MMT8") - atwk(pred, 24, "MMT8"), "> 5 points", 5, 60, "points")

# =============================================================================
hdr("5. PHARMACOKINETICS vs THE PUBLISHED POPULATION ESTIMATES")
# =============================================================================
pk <- function(evt, cmtconc, end, delta = 0.25) {
  d <- dm_run(list(par = list(), ev = evt), end = end, delta = delta)
  d[[cmtconc]]
}
# prednisolone: single 60 mg, terminal t1/2 (Al-Habet 1980: 4.11 h)
cp <- pk(ev(cmt = "PRED_GUT", amt = 60), "CONC_PRED", 48)
tt <- seq(0, 48, 0.25); sel <- tt >= 12 & tt <= 36
t_half_p <- log(2) / -coef(lm(log(cp[sel]) ~ tt[sel]))[2]
chk("pk", "prednisolone terminal half-life (Al-Habet 4.11 h)",
    as.numeric(t_half_p), "4.11", 3.0, 6.0, "h")
chk("pk", "prednisolone Cmax after 60 mg", max(cp), "0.5-1.2 mg/L", 0.4, 1.4, "mg/L")

# baricitinib 4 mg qd, steady state
cb <- pk(ev(cmt = "BARI_GUT", amt = 4, ii = 24, addl = 13), "CONC_BARI", 336)
chk("pk", "baricitinib Cmax at steady state (4 mg qd)", 1000 * max(tail(cb, 100)),
    "30-80 ng/mL", 20, 100, "ng/mL")
# Two compartments, so the label volume and the label half-life can both hold.
cb1 <- pk(ev(cmt = "BARI_GUT", amt = 4), "CONC_BARI", 96)
tb <- seq(0, 96, 0.25); sel <- tb >= 30 & tb <= 80
chk("pk", "baricitinib terminal half-life (label 12-16 h)",
    as.numeric(log(2) / -coef(lm(log(cb1[sel]) ~ tb[sel]))[2]), "12-16", 10, 20, "h")

# rituximab 1 g x 2: terminal half-life (Lioger 2017 base model: 17.3 d)
cr <- pk(ev(cmt = "RTX_C", amt = 1000, ii = 336, addl = 1), "CONC_RTX", 168 * 26, 6)
tr <- seq(0, 168 * 26, 6); sel <- tr >= 1500 & tr <= 3500
t_half_r <- log(2) / -coef(lm(log(cr[sel]) ~ tr[sel]))[2] / 24
chk("pk", "rituximab terminal half-life (Lioger 17.3 d)",
    as.numeric(t_half_r), "17.3", 12, 26, "d")

# IVIG 2 g/kg: rise in IgG at 2 weeks (Kuitwaard 2009: mean 7.8 g/L, SD 5.6)
ci <- pk(ev(cmt = "IVIG_C", amt = 140), "CONC_IVIG", 24 * 21, 1)
chk("pk", "IgG increment 2 weeks after 2 g/kg (Kuitwaard 7.8 g/L)",
    ci[14 * 24 + 1], "7.8", 4.0, 12.0, "g/L")

# methotrexate 20 mg: Cmax
cm <- pk(ev(cmt = "MTX_GUT", amt = 20), "CONC_MTX", 48)
chk("pk", "methotrexate Cmax after 20 mg oral", max(cm), "0.4-1.0 mg/L", 0.3, 1.2, "mg/L")

# =============================================================================
hdr("6. THE TIS INSTRUMENT ITSELF")
# =============================================================================
# The published weights must sum to 100 and the bins must be monotone.
chk("tis", "weights sum to 100",
    sum(vapply(DM_TIS_TABLE, function(x) max(x$pts), 0)), "100", 100, 100)
chk("tis", "every bin table is monotone non-decreasing",
    as.numeric(all(vapply(DM_TIS_TABLE, function(x) !is.unsorted(x$pts), TRUE))),
    "1", 1, 1)
# Reconstruct the ProDERM arm means from the PUBLISHED mean changes. This tests
# the TIS implementation against the trial independently of the ODE model.
pro <- function(dPGA, dPTGA, dMMT, dHAQ, dCK, dEX) {
  base <- list(PHYSGA = 4.97, PTGA = 5.82, MMT8 = 120.9, HAQ = 1.31,
               ENZ = 1000, EXTRA = 4.20)
  now <- list(PHYSGA = 4.97 - dPGA, PTGA = 5.82 - dPTGA, MMT8 = 120.9 + dMMT,
              HAQ = 1.31 - dHAQ, ENZ = 1000 - dCK, EXTRA = 4.20 - dEX)
  dm_tis(base, now)
}
tis_ivig <- pro(2.4, 2.2, 14.4, 0.6, 169.2, 2.2)
tis_pbo  <- pro(0.60, 1.1, 3.2, 0.2, 352.8, 0.9)
chk("tis", "TIS from the published ProDERM IVIG mean changes",
    tis_ivig, "48.4 reported", 40, 60)
chk("tis", "TIS from the published ProDERM placebo mean changes",
    tis_pbo, "21.6 reported", 15, 40)
chk("tis", "IVIG scores above placebo on the published changes",
    tis_ivig - tis_pbo, "> 10", 10, 100)

# =============================================================================
hdr("7. VIRTUAL TRIAL REPLICATION")
# =============================================================================
arms <- dm_trial_arms()
armrun <- function(nm, n = 400) dm_run_arm(arms[[nm]], n = n,
                                           weeks = c(4, 8, 12, 16, 24, 44))
at <- function(tr, w) tr[tr$week == w, ]

cat("  (simulating four arms of 400 virtual patients each...)\n")
A_pbo  <- armrun("ProDERM placebo (background therapy only)")
A_ivig <- armrun("ProDERM IVIG 2 g/kg q4w")
A_stir <- armrun("STIR tofacitinib (modelled as baricitinib 4 mg)")
A_rim  <- armrun("RIM rituximab 1 g x2")

p16 <- at(A_pbo, 16); i16 <- at(A_ivig, 16)
chk("proderm", "placebo, proportion reaching TIS >= 20 (44%)",
    100 * mean(p16$TIS >= 20), "44", 25, 60, "%")
chk("proderm", "IVIG, proportion reaching TIS >= 20 (79%)",
    100 * mean(i16$TIS >= 20), "79", 65, 95, "%")
chk("proderm", "IVIG minus placebo, TIS >= 20 (35 points)",
    100 * (mean(i16$TIS >= 20) - mean(p16$TIS >= 20)), "35", 20, 55, "points")
chk("proderm", "IVIG mean TIS at week 16 (48.4)", mean(i16$TIS), "48.4", 28, 58)
chk("proderm", "placebo mean TIS at week 16 (21.6)", mean(p16$TIS), "21.6", 8, 30)
chk("proderm", "IVIG minus placebo, mean TIS (26.4)",
    mean(i16$TIS) - mean(p16$TIS), "26.4", 12, 40)
note("proderm", "IVIG, proportion reaching TIS >= 40 (reported 68%)",
     100 * mean(i16$TIS >= 40), "68%", "%")
note("proderm", "IVIG, proportion reaching TIS >= 60 (reported 32%)",
     100 * mean(i16$TIS >= 60), "32%", "%")
note("proderm", "IVIG, mean change in MMT-8 (reported +14.4)",
     mean(i16$MMT8_OBS - i16$MMT8_OBS_0), "+14.4", "points")
# CK is the one core measure IVIG did NOT move in ProDERM.
note("proderm", "IVIG minus placebo, change in CK (reported -80, CI spans 0)",
     mean(i16$CK) - mean(p16$CK), "about 0", "U/L")

s12 <- at(A_stir, 12)
chk("stir", "tofacitinib/baricitinib, median TIS at 12 weeks (40)",
    median(s12$TIS), "40 [IQR 32.5-47.5]", 15, 50)
chk("stir", "tofacitinib/baricitinib, proportion meeting DOI (100%)",
    100 * mean(s12$TIS >= 20), "100", 45, 100, "%")
note("stir", "CDASI at trial entry (STIR reported 28)",
     mean(at(A_stir, 4)$CDASI), "28")
note("stir", "CDASI at 12 weeks (STIR reported 9.5)", mean(s12$CDASI), "9.5")

r44 <- at(A_rim, 44)
chk("rim", "rituximab, proportion meeting DOI by week 44 (83%)",
    100 * mean(r44$TIS >= 20), "83", 50, 95, "%")
med_wk <- local({
  ids <- unique(A_rim$ID)
  t20 <- vapply(ids, function(i) {
    d <- A_rim[A_rim$ID == i, ]
    w <- d$week[d$TIS >= 20]
    if (length(w)) min(w) else NA_real_
  }, 0)
  median(t20, na.rm = TRUE)
})
chk("rim", "rituximab, median time to DOI (20 weeks)", med_wk, "20", 8, 36, "weeks")

# =============================================================================
hdr("RESULT")
# =============================================================================
out <- do.call(rbind, RES)
write.csv(out, file.path(.dir, "dm_validation_results.csv"), row.names = FALSE)
np <- sum(out$result == "PASS"); nf <- sum(out$result == "FAIL")
nn <- sum(out$result == "NOTE")
cat(sprintf("\n  %d PASS   %d FAIL   %d NOTE   (%d checks)\n", np, nf, nn, np + nf))
if (nf) {
  cat("\n  Failing checks:\n")
  print(out[out$result == "FAIL", c("group", "check", "value", "target")],
        row.names = FALSE)
}
cat("\n  Written: dm_validation_results.csv\n\n")
quit(status = if (nf > 0) 1 else 0)
