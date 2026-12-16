## ============================================================================
## Cystic Fibrosis QSP model v2 — automated validation suite
## ============================================================================
## Rscript cf_validation_check.R
## Writes cf_validation_results.csv and exits non-zero if any section A-E fails.
## Section F holds out-of-sample predictions: its failures are RECORDED, not
## treated as build failures, and each one is discussed in
## cf_validation_report.md.
## ============================================================================

suppressPackageStartupMessages(library(mrgsolve))
source("cf_mrgsolve_model.R")

options(width = 150)
RES <- list()
ok_count <- 0L; fail_count <- 0L

chk <- function(section, name, value, expect, lo, hi, units = "", note = "") {
  pass <- is.finite(value) && value >= lo && value <= hi
  if (pass) ok_count <<- ok_count + 1L else fail_count <<- fail_count + 1L
  RES[[length(RES) + 1L]] <<- data.frame(
    section = section, check = name,
    value = value, expected = expect, lo = lo, hi = hi,
    units = units, result = ifelse(pass, "PASS", "FAIL"), note = note,
    stringsAsFactors = FALSE)
  cat(sprintf("  [%s] %-46s %12.4g  (expect %s, %s..%s %s) %s\n",
              ifelse(pass, "PASS", "FAIL"), name, value,
              format(expect), format(lo), format(hi), units, note))
  invisible(pass)
}

hdr <- function(x) cat(sprintf("\n%s\n%s\n", x, strrep("-", nchar(x))))

## Recorded observations: compared and logged, but a miss is not a build
## failure.  Used for the label Cmax values (see section B) and for every
## out-of-sample clinical prediction (section F).
rec <- function(section, name, value, expect, lo, hi, units = "", note = "") {
  pass <- is.finite(value) && value >= lo && value <= hi
  RES[[length(RES) + 1L]] <<- data.frame(
    section = section, check = name, value = value, expected = expect,
    lo = lo, hi = hi, units = units,
    result = ifelse(pass, "PASS", "MISS"), note = note, stringsAsFactors = FALSE)
  cat(sprintf("  [%s] %-46s %12.4g  (expect %s, %s..%s %s) %s\n",
              ifelse(pass, "PASS", "MISS"), name, value, format(expect),
              format(lo), format(hi), units, note))
}

## ============================================================================
hdr("A. Structure and drug-free steady state")
## ============================================================================
cmts <- names(mrgsolve::init(cf_mod))
chk("A", "number of ODE compartments", length(cmts), ">= 15", 15, 99, "states")
chk("A", "number of parameters", length(mrgsolve::param(cf_mod)), ">= 60", 60, 400, "")

## The untreated patient must be at an exact fixed point.  v1 was not: its
## "untreated" arm drifted because the inits were guesses, so every treatment
## effect was confounded with an equilibration transient.
base <- cf_simulate("NONE", mut = 2, days = 365 * 5, delta = 24)
drift <- function(col) max(abs(base[[col]] - base[[col]][1]))
chk("A", "drug-free drift ppFEV1 over 5 years", drift("FEV1"), "< 0.5", 0, 0.5, "pp")
chk("A", "drug-free drift sweat chloride", drift("SWCL"), "< 0.5", 0, 0.5, "mmol/L")
chk("A", "drug-free drift log10 Pa", drift("LOGPA"), "< 0.05", 0, 0.05, "log10")
chk("A", "drug-free drift ASL height", drift("ASL"), "< 0.05", 0, 0.05, "um")
chk("A", "drug-free drift neutrophils", drift("NEU"), "< 0.05", 0, 0.05, "")
chk("A", "drug-free drift BMI", drift("BMIC"), "< 0.1", 0, 0.1, "kg/m2")
chk("A", "drug-free drift CFQ-R", drift("CFQR"), "< 0.5", 0, 0.5, "points")

## wild-type control: a person without CF should have normal everything
wt <- cf_simulate("NONE", mut = 0, days = 365, delta = 24)
chk("A", "wild-type CFTR function", wt$CFTRFN[nrow(wt)], "100", 99, 100.01, "%")
chk("A", "wild-type sweat chloride", wt$SWCL[nrow(wt)], "< 30", 5, 30, "mmol/L")
chk("A", "wild-type ASL height", wt$ASL[nrow(wt)], "~7", 6.5, 7.5, "um")
chk("A", "wild-type clears P. aeruginosa", wt$LOGPA[nrow(wt)], "< 4", 0, 4, "log10 CFU/mL")
chk("A", "wild-type ppFEV1", wt$FEV1[nrow(wt)], "~100", 96, 104, "%",
    "FEV1_MAX is fitted so a lung with no CFTR defect lands here")

## class I (no protein) must be at least as severe as F508del
c1 <- cf_simulate("NONE", mut = 1, days = 365, delta = 24)
chk("A", "class I CFTR function is zero", c1$CFTRFN[1], "0", -1e-9, 1e-6, "%")
chk("A", "class I ppFEV1 <= F508del ppFEV1",
    c1$FEV1[1] - base$FEV1[1], "<= 0.01", -40, 0.01, "pp")

## solver independence: the answer must not depend on hmax
s_a <- cf_simulate("ETI", 2, days = 168, delta = 24)
m_b <- mrgsolve::param(cf_mod, cf_params("ETI", 2))
s_b <- as.data.frame(mrgsolve::mrgsim(m_b, events = cf_events("ETI", 168),
                                      end = 168 * 24, delta = 24, hmax = 0.1))
chk("A", "ETI ppFEV1 identical at hmax 1 vs 0.1",
    abs(s_a$FEV1[nrow(s_a)] - s_b$FEV1[nrow(s_b)]), "< 0.02", 0, 0.02, "pp")

## compartment positivity
neg <- sapply(c("CFB", "CFC", "ASL", "MUC", "PAP", "PAB", "IL8", "NEU", "NE", "DAM"),
              function(k) min(s_a[[k]]))
chk("A", "no negative state in the ETI run", min(neg), ">= 0", -1e-6, 1e9, "")

## ============================================================================
hdr("B. Drug pharmacokinetics against the FDA labels")
## ============================================================================
pk <- cf_simulate("ETI", 2, days = 28, delta = 0.1)
win <- subset(pk, time >= 24 * 24 & time <= 25 * 24)      # day 24 -> 25
auc <- function(t, c) sum(diff(t) * (head(c, -1) + tail(c, -1)) / 2)

chk("B", "elexacaftor AUC0-24 steady state", auc(win$time, win$c_ELX), 162, 146, 178, "ug*h/mL",
    "TRIKAFTA USPI Table 7")
rec("B", "elexacaftor Cmax (recorded)", max(win$c_ELX), 9.2, 8.0, 10.4, "ug/mL",
    "V/F derived from CL/F and t1/2eff; see report section 3.2")
chk("B", "elexacaftor tmax", win$time[which.max(win$c_ELX)] - 24 * 24, 6, 4, 12, "h")
chk("B", "tezacaftor AUC0-24 steady state", auc(win$time, win$c_TEZ), 89.3, 80, 99, "ug*h/mL")
rec("B", "tezacaftor Cmax (recorded)", max(win$c_TEZ), 7.7, 6.6, 8.8, "ug/mL",
    "label V/F 82 L contradicts its own CL/F and t1/2eff")
chk("B", "tezacaftor tmax", win$time[which.max(win$c_TEZ)] - 24 * 24, 3, 2, 4, "h")

win12 <- subset(pk, time >= 24 * 24 & time <= 24 * 24 + 12)
chk("B", "ivacaftor AUC0-12 steady state", auc(win12$time, win12$c_IVA), 11.7, 10.5, 12.9, "ug*h/mL")
rec("B", "ivacaftor Cmax (recorded)", max(win12$c_IVA), 1.2, 1.02, 1.38, "ug/mL")
chk("B", "ivacaftor tmax", win12$time[which.max(win12$c_IVA)] - 24 * 24, 4, 3, 6, "h")

## Orkambi: lumacaftor exposure and the CYP3A induction of ivacaftor
ork <- cf_simulate("LUM_IVA", 2, days = 28, delta = 0.1)
ow  <- subset(ork, time >= 24 * 24 & time <= 24 * 24 + 12)
chk("B", "lumacaftor AUC0-12 steady state", auc(ow$time, ow$c_LUM), 198, 178, 218, "ug*h/mL",
    "ORKAMBI USPI Table 4")
rec("B", "lumacaftor Cmax (recorded)", max(ow$c_LUM), 25.0, 21, 29, "ug/mL",
    "same label inconsistency as tezacaftor")
chk("B", "ivacaftor AUC0-12 with lumacaftor", auc(ow$time, ow$c_IVA), 3.66, 3.1, 4.3, "ug*h/mL",
    "CYP3A induction, 250 mg dose")
rec("B", "ivacaftor Cmax with lumacaftor (recorded)", max(ow$c_IVA), 0.602, 0.48, 0.74, "ug/mL")

## inhaled tobramycin reaches a bactericidal sputum concentration
tob <- cf_simulate("TOB", 2, days = 14, delta = 0.1)
chk("B", "tobramycin sputum Cmax", max(tob$c_TOB), ">> EC50", 400, 3000, "ug/mL",
    "Geller 2002: sputum Cmax ~1200 ug/g")

## ============================================================================
hdr("C. CFTR function and sweat chloride (in-sample calibration targets)")
## ============================================================================
sw <- function(reg, mut, wk) {
  d <- cf_simulate(reg, mut, days = wk * 7, delta = 24)
  d$SWCL[nrow(d)] - d$SWCL[1]
}
chk("C", "baseline sweat chloride F508del/F508del",
    base$SWCL[1], "~100", 95, 105, "mmol/L", "trial baselines 100-103")
chk("C", "dSweatCl ETI 24 wk", sw("ETI", 2, 24), -41.8, -47.8, -35.8, "mmol/L",
    "Middleton 2019")
chk("C", "dSweatCl TEZ/IVA 24 wk", sw("TEZ_IVA", 2, 24), -10.1, -15.1, -5.1, "mmol/L",
    "Taylor-Cousar 2017 EVOLVE")
chk("C", "dSweatCl LUM/IVA 24 wk", sw("LUM_IVA", 2, 24), -8.0, -13.0, -3.0, "mmol/L",
    "Wainwright 2015")
chk("C", "dSweatCl ivacaftor G551D 24 wk", sw("IVA", 3, 24), -48.1, -54.1, -42.1, "mmol/L",
    "Ramsey 2011 STRIVE")

eti <- cf_simulate("ETI", 2, days = 168, delta = 24)
## The absolute CFTR-function scale is set by the fitted sweat-chloride curve
## and is not separately identifiable: the often-quoted "ETI restores 40-50% of
## normal CFTR" is itself a sweat-chloride inference made under a linear
## assumption, so this is a wide sanity bound, not a measurement.
chk("C", "ETI restores a substantial fraction of CFTR function",
    eti$CFTRFN[nrow(eti)], "15-60", 15, 60, "% of WT",
    "scale is set by the fitted sweat chloride readout")
chk("C", "corrector effect is sub-maximal at label dose",
    eti$corr_t[nrow(eti)], "0.4-0.95", 0.40, 0.95, "fraction")
chk("C", "potentiator effect is near-maximal at label dose",
    eti$pot_t[nrow(eti)], "> 0.75", 0.75, 1.001, "fraction")

## correctors must do nothing to a gating-only mutant, and the potentiator
## must do nothing to a mutant that makes no protein
tez_g <- cf_simulate("TEZ_IVA", 3, days = 56, delta = 24)
iva_g <- cf_simulate("IVA", 3, days = 56, delta = 24)
chk("C", "corrector adds no CFTR function on G551D",
    tez_g$CFTRFN[nrow(tez_g)] - iva_g$CFTRFN[nrow(iva_g)], "~0", -0.5, 0.5, "% of WT",
    "G551D traffics normally")
eti_c1 <- cf_simulate("ETI", 1, days = 56, delta = 24)
chk("C", "no modulator effect in class I (no protein)",
    eti_c1$CFTRFN[nrow(eti_c1)], "0", -1e-9, 1e-6, "% of WT")

## ============================================================================
hdr("D. Clinical endpoints — ETI (one ppFEV1 anchor in sample, rest predicted)")
## ============================================================================
d_at <- function(d, col, wk) d[[col]][which.min(abs(d$day - wk * 7))] - d[[col]][1]

chk("D", "baseline ppFEV1 (untreated F508del/F508del)",
    base$FEV1[1], 61.4, 56, 67, "%", "pooled modulator-trial baseline")
chk("D", "baseline exacerbation rate untreated",
    base$EXYR[nrow(base)], 1.90, 1.5, 2.4, "events/yr")
chk("D", "baseline sputum Pa density",
    base$LOGPA[1], "7.5-9.5", 7.5, 9.5, "log10 CFU/mL", "chronic Pa infection")
chk("D", "baseline ASL height F508del/F508del",
    base$ASL[1], "1.5-3", 1.5, 3.0, "um", "Matsui 1998")

chk("D", "ETI dppFEV1 at 24 wk", d_at(eti, "FEV1", 24), 14.3, 11.3, 17.3, "pp",
    "Middleton 2019 (in sample)")
rec("D", "ETI dBMI at 24 wk (prediction)", d_at(eti, "BMIC", 24), 1.04, 0.5, 1.8, "kg/m2",
    "Middleton 2019")
rec("D", "ETI dCFQ-R respiratory at 24 wk (prediction)", d_at(eti, "CFQR", 24), 20.2, 13, 28,
    "points", "Middleton 2019")

eti_rr <- eti$EXYR[nrow(eti)] / base$EXYR[nrow(base)]
rec("D", "ETI exacerbation rate ratio (prediction)", eti_rr, 0.37, 0.20, 0.58, "ratio",
    "Middleton 2019, 63% reduction")

## ETI on top of tezacaftor/ivacaftor must reproduce the active-control trial
tez <- cf_simulate("TEZ_IVA", 2, days = 28, delta = 24)
eti4 <- cf_simulate("ETI", 2, days = 28, delta = 24)
rec("D", "ETI minus TEZ/IVA dppFEV1 at 4 wk (prediction)",
    (eti4$FEV1[nrow(eti4)] - eti4$FEV1[1]) - (tez$FEV1[nrow(tez)] - tez$FEV1[1]),
    10.0, 6.5, 13.5, "pp", "Heijerman 2019 VX-445-103")
rec("D", "ETI minus TEZ/IVA dSweatCl at 4 wk (prediction)",
    (eti4$SWCL[nrow(eti4)] - eti4$SWCL[1]) - (tez$SWCL[nrow(tez)] - tez$SWCL[1]),
    -45.1 + 10.1, -41, -29, "mmol/L", "Heijerman 2019")

## response kinetics: modulator ppFEV1 gain is fast, essentially complete by
## 4 weeks and then flat - a well-replicated feature of every modulator trial
eti_long <- cf_simulate("ETI", 2, days = 365, delta = 24)
g4  <- d_at(eti_long, "FEV1", 4)
g24 <- d_at(eti_long, "FEV1", 24)
rec("D", "fraction of ETI ppFEV1 gain reached by week 4 (prediction)",
    g4 / g24, "0.7-1.05", 0.7, 1.05, "",
    "trials are essentially flat after day 15")

## ============================================================================
hdr("E. Mechanistic behaviour")
## ============================================================================
## CFTR function must increase monotonically with elexacaftor dose
doses <- c(0, 25, 50, 100, 200, 400)
fn <- sapply(doses, function(dz) {
  m <- mrgsolve::param(cf_mod, cf_params("ETI", 2))
  e <- c(ev(amt = 150, cmt = "IVAG", time = 0, ii = 12, addl = 111),
         ev(amt = 100, cmt = "TEZG", time = 0, ii = 24, addl = 55))
  if (dz > 0) e <- c(e, ev(amt = dz, cmt = "ELXG", time = 0, ii = 24, addl = 55))
  d <- as.data.frame(mrgsolve::mrgsim(m, events = e, end = 56 * 24, delta = 24, hmax = 1))
  d$CFTRFN[nrow(d)]
})
chk("E", "CFTR function monotone in elexacaftor dose",
    min(diff(fn)), "> 0", 1e-6, 1e6, "")
rec("E", "elexacaftor dose-response saturates by 400 mg (prediction)",
    (fn[6] - fn[5]) / (fn[5] - fn[4]), "< 1", 0, 1, "ratio",
    "fitted EC50 11.4 ug/mL exceeds the steady-state Cmax of 7.7")

## higher CFTR function -> taller ASL -> faster MCC -> less mucus -> higher FEV1
chk("E", "ETI raises ASL height", eti$ASL[nrow(eti)] - base$ASL[1], "> 0.5", 0.5, 6, "um")
chk("E", "ETI raises mucociliary clearance", eti$MCCR[nrow(eti)] / base$MCCR[1], "> 1.5", 1.5, 50, "x")
chk("E", "ETI lowers sputum Pa", base$LOGPA[1] - eti$LOGPA[nrow(eti)], "> 0.3", 0.3, 6, "log10",
    "ETI reduces but does not eradicate Pa")
chk("E", "ETI does not eradicate Pa in 1 year", eti$LOGPA[nrow(eti)], "> 3", 3, 9, "log10 CFU/mL",
    "biofilm refuge; PROMISE saw reduction, not clearance")
chk("E", "ETI lowers airway neutrophils", eti$NEU[nrow(eti)] / base$NEU[1], "< 0.9", 0, 0.9, "ratio")

## tobramycin must act on bacteria and not on CFTR
tobr <- cf_simulate("TOB", 2, days = 168, delta = 24)
chk("E", "tobramycin does not change CFTR function",
    abs(tobr$CFTRFN[nrow(tobr)] - base$CFTRFN[1]), "~0", 0, 1e-6, "% of WT")
## TOBI is given 28 days on / 28 days off and sputum density rebounds during
## the off month, so this has to be read at the end of an on-cycle, which is
## where Ramsey 1999 measured it (week 20 = day 140).  Reading it at day 168,
## one month into an off-cycle, showed almost no effect and is a protocol
## mismatch rather than a model defect.
tob_on <- tobr$LOGPA[which.min(abs(tobr$day - 140))]
chk("E", "tobramycin lowers sputum Pa (end of on-cycle, wk 20)",
    base$LOGPA[1] - tob_on, "0.5-3", 0.5, 3.5, "log10",
    "Ramsey 1999 TOBI: -1.1 log10 at 20 wk")
rec("E", "sputum Pa rebound after a 28-day off-cycle (recorded)",
    tobr$LOGPA[nrow(tobr)] - tob_on, "> 0", 0, 6, "log10",
    "cycling therapy does not sustain suppression")

## adjuncts must help, not hurt
adj <- cf_simulate("ETI_ADJ", 2, days = 168, delta = 24)
chk("E", "dornase + hypertonic saline add ppFEV1 on top of ETI",
    d_at(adj, "FEV1", 24) - d_at(eti, "FEV1", 24), "> 0", 0, 12, "pp")

## combination must beat each monotherapy
lum <- cf_simulate("LUM_IVA", 2, days = 168, delta = 24)
chk("E", "ETI beats tezacaftor/ivacaftor on CFTR function",
    eti$CFTRFN[nrow(eti)] - cf_simulate("TEZ_IVA", 2, 168, 24)$CFTRFN[169],
    "> 10", 10, 60, "% of WT")
chk("E", "ETI beats lumacaftor/ivacaftor on ppFEV1",
    d_at(eti, "FEV1", 24) - d_at(lum, "FEV1", 24), "> 5", 5, 30, "pp")

## ============================================================================
hdr("F. Out-of-sample predictions (failures are RECORDED, not build failures)")
## ============================================================================
oos <- function(name, value, expect, lo, hi, units, note)
  rec("F", name, value, expect, lo, hi, units, note)

iva3 <- cf_simulate("IVA", 3, days = 168, delta = 24)
base3 <- cf_simulate("NONE", 3, days = 168, delta = 24)
oos("ivacaftor G551D dppFEV1 24 wk", d_at(iva3, "FEV1", 24), 10.6, 7.6, 13.6, "pp",
    "Ramsey 2011 STRIVE")
oos("ivacaftor G551D exacerbation RR",
    iva3$EXYR[nrow(iva3)] / base3$EXYR[nrow(base3)], 0.45, 0.25, 0.70, "ratio",
    "Ramsey 2011: 55% reduction")
oos("lumacaftor/ivacaftor dppFEV1 24 wk", d_at(lum, "FEV1", 24), 2.6, 1.0, 4.5, "pp",
    "Wainwright 2015 TRAFFIC/TRANSPORT")
oos("lumacaftor/ivacaftor exacerbation RR",
    lum$EXYR[nrow(lum)] / base$EXYR[nrow(base)], 0.65, 0.45, 0.90, "ratio",
    "Wainwright 2015: 30-39% reduction")
tez24 <- cf_simulate("TEZ_IVA", 2, days = 168, delta = 24)
oos("tezacaftor/ivacaftor dppFEV1 24 wk", d_at(tez24, "FEV1", 24), 4.0, 2.2, 6.0, "pp",
    "Taylor-Cousar 2017 EVOLVE")
oos("tezacaftor/ivacaftor exacerbation RR",
    tez24$EXYR[nrow(tez24)] / base$EXYR[nrow(base)], 0.65, 0.45, 0.90, "ratio",
    "Taylor-Cousar 2017: 35% reduction")
oos("inhaled tobramycin dppFEV1 20 wk", d_at(tobr, "FEV1", 20), 6.0, 2.5, 11.0, "pp",
    "Ramsey 1999 TOBI: +10% relative, ~6 pp absolute")
oos("ETI dppFEV1 at 192 wk (long-term)",
    { e <- cf_simulate("ETI", 2, days = 192 * 7, delta = 24); d_at(e, "FEV1", 192) },
    "sustained > 10", 10, 22, "pp", "Wainwright 2025 192-week open-label extension")

## ============================================================================
hdr("G. Repository assets")
## ============================================================================
files <- c("cf_mrgsolve_model.R", "cf_shiny_app.R", "cf_references.md",
           "cf_qsp_model.dot", "cf_qsp_model.svg", "cf_qsp_model.png",
           "cf_calibration.R", "README.md")
for (f in files)
  chk("G", paste("file present:", f), as.numeric(file.exists(f)), 1, 1, 1, "")
dotn <- length(grep("^\\s+[A-Za-z0-9_]+\\s*\\[", readLines("cf_qsp_model.dot")))
chk("G", "mechanistic map node count", dotn, ">= 100", 100, 1000, "nodes")
chk("G", "mechanistic map cluster count",
    length(grep("subgraph cluster", readLines("cf_qsp_model.dot"))), ">= 8", 8, 40, "clusters")
chk("G", "reference count",
    length(grep("^[0-9]+\\. ", readLines("cf_references.md"))), ">= 30", 30, 500, "refs")

## ============================================================================
out <- do.call(rbind, RES)
write.csv(out, "cf_validation_results.csv", row.names = FALSE)

miss <- sum(out$result == "MISS")
cat(sprintf("\n==========================================================\n"))
cat(sprintf("  sections A-E, G : %d PASS / %d FAIL\n", ok_count, fail_count))
cat(sprintf("  section F       : %d of %d out-of-sample predictions hit\n",
            sum(out$section == "F" & out$result == "PASS"), sum(out$section == "F")))
cat(sprintf("  recorded rows   : %d of %d within their reference range\n",
            sum(out$result == "PASS" & grepl("recorded", out$check)) +
              sum(out$section == "F" & out$result == "PASS"),
            sum(grepl("recorded", out$check)) + sum(out$section == "F")))
cat(sprintf("  total checks    : %d\n", nrow(out)))
cat(sprintf("  wrote cf_validation_results.csv\n"))
cat(sprintf("==========================================================\n\n"))

if (fail_count > 0) quit(status = 1)
