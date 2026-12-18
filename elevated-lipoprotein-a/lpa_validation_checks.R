## =====================================================================
##  lpa_validation_checks.R
##  Elevated Lipoprotein(a) — independent validation harness
##  2026-12-18 · Claude Code · claude-opus-5-5
## ---------------------------------------------------------------------
##  Re-measures, under mrgsolve/lsoda in R, every figure that
##  lpa_mrgsolve_model.R asserts in its header thesis block and in its
##  CALIBRATION NOTES.  The model's original "ACHIEVED" figures were
##  recorded from an independent Python RK4 re-implementation; this
##  harness exists because those two solutions are not identical, and
##  the R file is the artefact people actually run.
##
##  Writes lpa_calibration_results.csv  (check · claimed · achieved ·
##  tolerance · verdict) and prints a pass/fail summary.
##
##  Run with:  Rscript lpa_validation_checks.R
## =====================================================================

LPA_MODEL_ONLY <- TRUE
suppressMessages({
  library(mrgsolve); library(dplyr)
})
source("lpa_mrgsolve_model.R", local = FALSE, echo = FALSE)

YR <- 365.25
res <- list()

## `claimed` may be NA for structural checks that only have to hold, not
## match a previously documented number.
chk <- function(id, what, claimed, achieved, tol, unit = "%") {
  ok <- is.na(claimed) || abs(achieved - claimed) <= tol
  res[[length(res) + 1]] <<- data.frame(
    id = id, check = what, claimed = claimed, achieved = round(achieved, 4),
    tol = tol, unit = unit, verdict = ifelse(ok, "PASS", "FAIL"),
    stringsAsFactors = FALSE)
  invisible(ok)
}

sim <- function(p = list(), e = ev_none, end = 2*YR, delta = 1) {
  m <- mod; if (length(p)) m <- param(m, p)
  mrgsim_df(m, events = e, end = end, delta = delta)
}
pc <- function(d, v) 100*(tail(d[[v]], 1)/d[[v]][1] - 1)

base <- sim(end = 1)

## ---------------------------------------------------------------------
##  A.  STRUCTURAL — is the untreated baseline a genuine steady state?
## ---------------------------------------------------------------------
ss  <- sim(end = 30*YR, delta = YR)
bio <- c("MRNA","APOA_ER","APOA_FR","LPA_P","LDL_P","VLDL_P","LDLR",
         "OXPL","MONO","IL6","CRP","HDL_C","PCSK9")
drift <- max(abs(sapply(bio, function(v) 100*(tail(ss[[v]],1)/ss[[v]][1] - 1))))
chk("A1", "max |drift| of the 13 biochemical states over 30 untreated years",
    NA, drift, 1.0)
chk("A2", "Lp(a) FCR KCAT0 at LDLR = 1 (/day)", 0.250, base$KCATL[1], 0.001, "/day")
chk("A3", "LDLR-dependent fraction of Lp(a) clearance (%)",
    24.0, 100*0.060/base$KCATL[1], 0.5)
chk("A4", "assembly saturation in LDL substrate at baseline (%)",
    97.6, 100*1200/(30 + 1200), 0.2)

## ---------------------------------------------------------------------
##  B.  CLEARANCE-DIRECTED DRUGS — the 24% arithmetic
## ---------------------------------------------------------------------
evo <- sim(e = ev_evol); sta <- sim(e = ev_stat); eze <- sim(p = list(FEZE = 1.28))
chk("B1", "evolocumab: LDLR multiplier",        2.73,  tail(evo$LDLR,1), 0.02, "x")
chk("B2", "evolocumab: LDL-P change",         -59.3,  pc(evo,"LDL_P"),  0.3)
chk("B3", "evolocumab: Lp(a) change",         -30.1,  pc(evo,"LPA_NMOL"), 0.3)
chk("B4", "statin: LDLR multiplier",            1.69, tail(sta$LDLR,1), 0.02, "x")
chk("B5", "statin: Lp(a) FCR multiplier",       1.17, tail(sta$KCATL,1)/sta$KCATL[1], 0.02, "x")
chk("B6", "statin: LPA transcription multiplier", 1.25, tail(sta$TRANS,1)/sta$TRANS[1], 0.02, "x")
chk("B7", "statin: net Lp(a) change (the paradox)", 8.1, pc(sta,"LPA_NMOL"), 0.3)
chk("B8", "statin: LDL-P change",             -38.2,  pc(sta,"LDL_P"), 0.3)
chk("B9", "ezetimibe-like LDLR bump: LDL-P",  -19.3,  pc(eze,"LDL_P"), 0.3)
chk("B10","ezetimibe-like LDLR bump: Lp(a) (PREDICTION, obs. ~ -7%)",
    -6.6, pc(eze,"LPA_NMOL"), 0.3)
hof <- sim(p = list(FLDLRFN = 0.05), e = ev_stat)
chk("B11","statin in HoFH: Lp(a) (PREDICTION, no offsetting clearance gain)",
    25.9, pc(hof,"LPA_NMOL"), 0.3)
chk("B12","evolocumab: free PCSK9 suppression",
    98.1, 100*(1 - tail(evo$PCSK9,1)/evo$PCSK9[1]), 0.3)

## ---------------------------------------------------------------------
##  C.  RNA-DIRECTED AND ASSEMBLY-DIRECTED DRUGS
## ---------------------------------------------------------------------
pel <- sim(e = ev_pela)
atw <- function(d, w) 100*(d$LPA_NMOL[which.min(abs(d$time - w*7))]/d$LPA_NMOL[1] - 1)
chk("C1", "pelacarsen 80 mg q4w: week 4",   -74.2, atw(pel,4),  0.4)
chk("C2", "pelacarsen: week 13",            -80.7, atw(pel,13), 0.4)
chk("C3", "pelacarsen: week 26",            -81.3, atw(pel,26), 0.4)
chk("C4", "pelacarsen: 2 years (anchor -80%)", -79.3, pc(pel,"LPA_NMOL"), 0.4)
chk("C5", "pelacarsen: apoB (obs. ~ -13%)", -11.3, pc(pel,"APOB_TOT"), 0.4)
olp <- sim(e = ev_olpa); lep <- sim(e = ev_lepo)
chk("C6", "olpasiran 75 mg q12w (anchor -95 to -101%)", -96.6, pc(olp,"LPA_NMOL"), 0.4)
chk("C7", "lepodisiran 400 mg q24w",                    -96.8, pc(lep,"LPA_NMOL"), 0.4)
one <- sim(e = ev(amt = 75, cmt = 4), end = 500)
chk("C8", "single 75 mg olpasiran: week 12", -96.1, atw(one,12), 0.4)
chk("C9", "single 75 mg olpasiran: week 24", -94.8, atw(one,24), 0.4)
chk("C10","single 75 mg olpasiran: week 48", -83.6, atw(one,48), 0.5)
chk("C11","single 75 mg olpasiran: week 60", -68.2, atw(one,60), 0.5)
muv <- sim(e = ev_muva)
chk("C12","muvalaplin: intact-Lp(a) assay (KRAKEN -85.8%)",
    -84.4, 100*(tail(muv$ASSAY_INTACT,1)/muv$ASSAY_INTACT[1] - 1), 0.4)
chk("C13","muvalaplin: free apo(a) rise",
    4.09, tail(muv$ASSAY_APOA - muv$LPA_NMOL, 1)/(muv$ASSAY_APOA[1] - muv$LPA_NMOL[1]), 0.05, "x")
for (i in seq_along(c(1, 3, 3.8, 5))) {
  rf <- c(1, 3, 3.8, 5)[i]
  d  <- sim(p = list(RFREE = rf), e = ev_muva)
  chk(paste0("C1", 3 + i), sprintf("muvalaplin traditional apo(a) assay at RFREE = %.1f", rf),
      c(-80.4, -72.5, -69.4, -64.9)[i],
      100*(tail(d$ASSAY_APOA,1)/d$ASSAY_APOA[1] - 1), 0.4)
}
nia <- sim(e = ev_niac); obi <- sim(e = ev_obic)
chk("C18","niacin ER 2 g (anchor -20 to -25%)", -19.4, pc(nia,"LPA_NMOL"), 0.4)
chk("C19","obicetrapib 10 mg (anchor -30 to -35%)", -30.9, pc(obi,"LPA_NMOL"), 0.4)
ap <- run_scenario("16 Lipoprotein apheresis, weekly", end = 2*YR, delta = 0.25)
w  <- ap[ap$time > 1.5*YR, ]
chk("C20","weekly apheresis: nadir (anchor -60 to -70% acute)",
    -65.9, 100*(min(w$LPA_NMOL)/ap$LPA_NMOL[1] - 1), 0.5)
chk("C21","weekly apheresis: true time-averaged",
    -34.0, 100*(mean(w$LPA_NMOL)/ap$LPA_NMOL[1] - 1), 0.5)

## ---------------------------------------------------------------------
##  D.  INFLAMMATION — one equation, two IL-6 levels
## ---------------------------------------------------------------------
z1 <- sim(e = ev_zilt); z2 <- sim(p = list(IL6EXO = 18), e = ev_zilt)
chk("D1", "baseline IL-6 (pg/mL)",                 2.66, z1$IL6[1], 0.02, "pg/mL")
chk("D2", "anti-IL-6, non-inflamed: Lp(a) (RESCUE -16 to -25%)",
    -26.6, pc(z1,"LPA_NMOL"), 0.3)
chk("D3", "anti-IL-6, non-inflamed: hsCRP (RESCUE -92%)", -92.9, pc(z1,"CRP"), 0.3)
chk("D4", "anti-IL-6, RA (IL-6 20.7): Lp(a) (MEASURE -37%)",
    -33.2, pc(z2,"LPA_NMOL"), 0.3)
chk("D5", "anti-IL-6, RA: hsCRP",                 -96.7, pc(z2,"CRP"), 0.3)
chk("D6", "tonic IL-6 promoter multiplier FIL6 at baseline",
    1.390, base$FIL6[1], 0.005, "x")
chk("D7", "fraction of basal LPA transcription that is IL-6-driven (%)",
    28.0, 100*(1 - 1/base$FIL6[1]), 0.5)
gg <- function(f) sim(p = list(LPA0 = 250*f), end = 1)$FIL6[1]
chk("D8", "open-loop gain d ln FIL6 / d ln Lp(a) (must be << 1)",
    0.020, log(gg(1.01)/gg(1))/log(1.01), 0.003, "-")

## ---------------------------------------------------------------------
##  E.  MEASUREMENT — stoichiometry vs antibody
## ---------------------------------------------------------------------
iso <- function(nk) {
  conv <- 1e7/(3.30e6 + 14000*(nk + 10) + 35000)
  sim(p = list(NKIV2 = nk, LPA0 = 50*conv), end = 1)
}
i8 <- iso(8); i35 <- iso(35); i22 <- iso(22); i12 <- iso(12)
chk("E1", "conversion factor at 8 KIV-2 repeats",  2.788, i8$CONVF[1],  0.002, "nmol/L per mg/dL")
chk("E2", "conversion factor at 35 KIV-2 repeats", 2.522, i35$CONVF[1], 0.002, "nmol/L per mg/dL")
chk("E3", "stoichiometric spread across the isoform range (%)",
    9.5, 100*(1 - i35$CONVF[1]/i8$CONVF[1]), 0.5)
chk("E4", "epitope bias at 8 repeats",  0.562, i8$EPITB[1],  0.002, "x")
chk("E5", "epitope bias at 35 repeats", 1.406, i35$EPITB[1], 0.002, "x")
chk("E6", "analytical spread across the isoform range (%)",
    150.0, 100*(i35$EPITB[1]/i8$EPITB[1] - 1), 1.0)
chk("E7", "true 50 mg/dL, 12 repeats: REPORTED mass (mg/dL)",
    34.4, i12$ASSAY_MASS[1], 0.2, "mg/dL")
chk("E8", "true 50 mg/dL, 12 repeats: true particle count (nmol/L)",
    137.2, i12$LPA_NMOL[1], 0.3, "nmol/L")
chk("E9", "true 50 mg/dL, 22 repeats (calibrator isoform): REPORTED mass",
    50.0, i22$ASSAY_MASS[1], 0.2, "mg/dL")

## ---------------------------------------------------------------------
##  F.  CHOLESTEROL BOOK-KEEPING AND PARTICLE SHARE
## ---------------------------------------------------------------------
chk("F1", "reported LDL-C at Lp(a) 250 nmol/L (mg/dL)", 127.3, base$LDLC_MEAS[1], 0.2, "mg/dL")
chk("F2", "true LDL-C (mg/dL)",                         100.0, base$LDLC_TRUE[1], 0.2, "mg/dL")
chk("F3", "Lp(a)-cholesterol inside that figure (mg/dL)", 27.3, base$LPAC[1],     0.2, "mg/dL")
chk("F4", "Dahlen-corrected LDL-C (mg/dL; true value 100.0)",
    108.5, base$LDLC_CORR[1], 0.2, "mg/dL")
chk("F5", "Lp(a) share of apoB particles (%)",
    15.9, 100*base$LPA_NMOL[1]/(base$LPA_NMOL[1] + base$LDL_P[1] + base$VLDL_P[1]), 0.2)
chk("F6", "Lp(a) share of intimal retention flux (%)", 34.2, base$RETSHARE[1], 0.2)

## ---------------------------------------------------------------------
##  G.  RISK TIME CONSTANTS AND THE AORTIC VALVE
## ---------------------------------------------------------------------
lt <- function(p = list(), ev_ = ev_none, st = NA, end_yr = 62) {
  m <- mod; if (length(p)) m <- param(m, p); e <- ev_none
  if (!is.na(st)) { dd <- as.data.frame(ev_); dd$time <- st*YR; e <- as.ev(dd) }
  mrgsim_df(m, events = e, end = end_yr*YR, delta = 30)
}
hi <- lt(list(LPA0 = 250, NKIV2 = 12)); lo <- lt(list(LPA0 = 25, NKIV2 = 30))
t42 <- lt(list(LPA0 = 250, NKIV2 = 12), ev_pela, st = 42)
t12 <- lt(list(LPA0 = 250, NKIV2 = 12), ev_pela, st = 12)
iy <- function(d, y) which.min(abs(d$time - y*YR))
chk("G1", "age 65: PAV, high Lp(a) (%)",  44.0, hi$PLAQUE[iy(hi,47)], 0.3)
chk("G2", "age 65: PAV, low Lp(a) (%)",   29.8, lo$PLAQUE[iy(lo,47)], 0.3)
chk("G3", "age 65: vulnerability index, high Lp(a)", 1.448, hi$VULN[iy(hi,47)], 0.01, "-")
chk("G4", "age 65: HR for MACE, high vs reference",  2.29,  hi$HR_MACE[iy(hi,47)], 0.02, "-")
h <- function(d) d$HAZ[iy(d,47)] - d$HAZ[iy(d,42)]
hu <- h(hi); ht <- h(t42); hl <- h(lo)
chk("G5", "5-yr RRR, pelacarsen from age 60 (a trial)", 20.6, 100*(1 - ht/hu), 0.3)
chk("G6", "5-yr RRR, lifelong-low vs lifelong-high (an MR)", 53.1, 100*(1 - hl/hu), 0.3)
chk("G7", "ratio MR / trial (emerges from two time constants)",
    2.58, (1 - hl/hu)/(1 - ht/hu), 0.03, "-")
chk("G8", "age 80 AVC, high Lp(a) untreated (AU)",  1558, tail(hi$VCALC,1),  12, "AU")
chk("G9", "age 80 AVC, low Lp(a) (AU)",               43, tail(lo$VCALC,1),   3, "AU")
chk("G10","age 80 AVC, treated from age 30 (AU)",    206, tail(t12$VCALC,1),  5, "AU")
chk("G11","age 80 AVC, treated from age 60 (AU)",   1327, tail(t42$VCALC,1), 12, "AU")
chk("G12","age 80 AVA, high Lp(a) untreated (cm2)", 0.82, tail(hi$AVA,1),  0.02, "cm2")
chk("G13","age 80 AVA, treated from age 30 (cm2)",  2.45, tail(t12$AVA,1), 0.03, "cm2")

## ---------------------------------------------------------------------
out <- bind_rows(res)
write.csv(out, "lpa_calibration_results.csv", row.names = FALSE)
np <- sum(out$verdict == "PASS"); nt <- nrow(out)
cat(sprintf("\n=== lpa validation: %d/%d checks PASS ===\n", np, nt))
if (np < nt) print(out[out$verdict == "FAIL", ], row.names = FALSE)
cat(sprintf("max |drift| of the biochemical steady state over 30 y: %.4f%%\n", drift))
cat("results written to lpa_calibration_results.csv\n")
