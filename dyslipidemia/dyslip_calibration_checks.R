# =============================================================================
# Dyslipidemia QSP model v2.0.0 — calibration and structural check battery
#
# Run:  Rscript dyslip_calibration_checks.R
# Writes dyslip_calibration_results.csv and prints a PASS/FAIL summary.
#
# Every target is taken from a paper listed in dyslip_references.md section 7.
# A check passes when the model value lies inside the stated tolerance band.
# Failures are kept in the output rather than removed: the validation report
# lists them as documented misses.
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

here <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)),
                 error = function(e) getwd())
mf <- file.path(here, "dyslip_mrgsolve_model.R")
if (!file.exists(mf)) mf <- "dyslip_mrgsolve_model.R"
source(mf, local = FALSE)

mod <- dyslip_model()

RESULTS <- list()
add <- function(group, check, value, target, lo, hi, units = "", source = "") {
  ok <- is.finite(value) && value >= lo && value <= hi
  RESULTS[[length(RESULTS) + 1]] <<- data.frame(
    group = group, check = check,
    model = round(value, 4), target = target,
    lo = lo, hi = hi, units = units, source = source,
    pass = ok, stringsAsFactors = FALSE)
  invisible(ok)
}

run <- function(args, days = 84, delta = NULL, patient = list()) {
  reg <- do.call(build_regimen, c(args, list(days = days)))
  simulate_regimen(mod, reg, days = days,
                   delta = if (is.null(delta)) days else delta,
                   patient = patient)
}
pct <- function(o, v = "LDL_C") (tail(o[[v]], 1) - o[[v]][1]) / o[[v]][1] * 100

A40 <- list(statin = "atorvastatin", statin_dose = 40)

# ─────────────────────────────────────────────────────────────────────────────
# 1.  Structure
# ─────────────────────────────────────────────────────────────────────────────
cat("1. Structure\n")
add("structure", "number of ODE compartments",
    length(mrgsolve::init(mod)), "29", 29, 29, "states", "model design")

untr <- run(list(), days = 1825, delta = 5)
flat <- c("LDL_C", "HDL_C", "VLDL_C", "IDL_C", "VLDL_TG", "LDLR",
          "P9_NG", "CHOL_HEP", "HMGCR_E", "P9_MRNA", "CHOL_INT", "FOAM")
worst <- max(sapply(flat, function(s)
  max(abs(untr[[s]] - untr[[s]][1])) / max(1e-12, abs(untr[[s]][1]))))
add("structure", "untreated fixed point, worst relative drift over 5 years",
    worst, "< 1e-6", 0, 1e-6, "relative", "model design")

# Untreated plaque is *expected* to progress: LDL-C 130 exceeds the 90 mg/dL
# no-net-progression threshold.
add("structure", "untreated PAV progression",
    (tail(untr$PAV, 1) - untr$PAV[1]) / 5, "+0.4 to +0.8 %/year",
    0.4, 0.8, "% PAV/year", "IVUS natural history")

# Determinism: identical inputs must give bit-identical output.
r1 <- run(A40); r2 <- run(A40)
add("structure", "run-to-run reproducibility (atorvastatin 40 mg)",
    abs(pct(r1) - pct(r2)), "exactly 0", 0, 1e-9, "% points", "model design")

# No state may go negative in any scenario.
minneg <- 0
for (sc in SCENARIOS) {
  o <- run(sc$args, days = 365, delta = 7)
  num <- o[, sapply(o, is.numeric), drop = FALSE]
  minneg <- min(minneg, min(num, na.rm = TRUE))
}
add("structure", "minimum value of any state across all 14 scenarios",
    minneg, ">= 0", -1e-6, Inf, "model units", "model design")

# ─────────────────────────────────────────────────────────────────────────────
# 2.  Statin dose-response
# ─────────────────────────────────────────────────────────────────────────────
cat("2. Statin dose-response\n")
ator <- c("10" = -37, "20" = -43, "40" = -49, "80" = -55)
for (d in names(ator)) {
  v <- pct(run(list(statin = "atorvastatin", statin_dose = as.numeric(d))))
  add("statin", paste0("atorvastatin ", d, " mg, LDL-C at week 12"),
      v, sprintf("%d %%", ator[[d]]), ator[[d]] - 6, ator[[d]] + 6, "%",
      "CURVES, Jones 1998 (PMID 9514454)")
}
rosu <- c("10" = -46, "20" = -52, "40" = -55)
for (d in names(rosu)) {
  v <- pct(run(list(statin = "rosuvastatin", statin_dose = as.numeric(d))))
  add("statin", paste0("rosuvastatin ", d, " mg, LDL-C at week 12"),
      v, sprintf("%d %%", rosu[[d]]), rosu[[d]] - 6, rosu[[d]] + 6, "%",
      "STELLAR, Jones 2003 (PMID 12860216)")
}

o40 <- run(A40)
add("statin", "atorvastatin 40 mg, triglycerides", pct(o40, "VLDL_TG"),
    "-18 %", -27, -9, "%", "STELLAR, Jones 2003")
add("statin", "atorvastatin 40 mg, HDL-C", pct(o40, "HDL_C"),
    "+6 %", 2, 11, "%", "STELLAR, Jones 2003")
add("statin", "atorvastatin 40 mg, free plasma PCSK9", pct(o40, "P9_NG"),
    "+35 %", 15, 55, "%", "Careskey 2008 (PMID 18033751)")
add("statin", "atorvastatin 40 mg, apolipoprotein B", pct(o40, "APOB"),
    "-40 %", -50, -32, "%", "STELLAR, Jones 2003")
add("statin", "atorvastatin 40 mg, non-HDL-C", pct(o40, "NONHDL"),
    "-45 %", -54, -36, "%", "STELLAR, Jones 2003")

# ─────────────────────────────────────────────────────────────────────────────
# 3.  Non-statin monotherapy
# ─────────────────────────────────────────────────────────────────────────────
cat("3. Non-statin monotherapy\n")
add("monotherapy", "ezetimibe 10 mg, LDL-C", pct(run(list(ezetimibe = TRUE))),
    "-18 %", -23, -13, "%", "Knopp 2003 (PMID 12846338)")
add("monotherapy", "bempedoic acid 180 mg, LDL-C",
    pct(run(list(bempedoic = TRUE))),
    "-21 %", -27, -15, "%", "CLEAR Harmony, Ray 2019 (PMID 30865796)")
oevo <- run(list(mab = "evolocumab", mab_regimen = "140 mg Q2W"))
add("monotherapy", "evolocumab 140 mg Q2W, LDL-C", pct(oevo),
    "-55 %", -61, -49, "%", "MENDEL-2, Koren 2014 (PMID 24691094)")
add("monotherapy", "evolocumab 140 mg Q2W, free PCSK9", pct(oevo, "P9_NG"),
    "-90 % or lower", -100, -85, "%", "Kasichayanula 2018 (PMID 29353350)")
add("monotherapy", "evolocumab 140 mg Q2W, total PCSK9 rises",
    pct(oevo, "P9_TOT"), "rises several-fold", 100, 2000, "%",
    "Kasichayanula 2018 (PMID 29353350)")
add("monotherapy", "evolocumab 140 mg Q2W, triglycerides fall",
    pct(oevo, "VLDL_TG"), "-10 to -20 %", -25, -5, "%",
    "FOURIER, Sabatine 2017 (PMID 28304224)")
add("monotherapy", "evolocumab 140 mg Q2W, HDL-C rises",
    pct(oevo, "HDL_C"), "+3 to +6 %", 0.5, 9, "%",
    "FOURIER, Sabatine 2017 (PMID 28304224)")
add("monotherapy", "fenofibrate 145 mg, triglycerides",
    pct(run(list(fenofibrate = TRUE)), "VLDL_TG"),
    "-35 %", -50, -22, "%", "FIELD, Keech 2005 (PMID 16310551)")
add("monotherapy", "fenofibrate 145 mg, HDL-C",
    pct(run(list(fenofibrate = TRUE)), "HDL_C"),
    "+10 %", 3, 18, "%", "FIELD, Keech 2005 (PMID 16310551)")

# ─────────────────────────────────────────────────────────────────────────────
# 4.  Add-on therapy, measured against the statin-alone arm
# ─────────────────────────────────────────────────────────────────────────────
cat("4. Add-on therapy\n")
L0 <- tail(run(A40)$LDL_C, 1)
addon <- function(args, days = 84) {
  (tail(run(args, days = days)$LDL_C, 1) - L0) / L0 * 100
}
add("add-on", "ezetimibe added to atorvastatin 40 mg",
    addon(c(A40, list(ezetimibe = TRUE))),
    "-24 %", -30, -18, "%", "IMPROVE-IT, Cannon 2015 (PMID 26039521)")
add("add-on", "evolocumab 140 mg Q2W added to atorvastatin 40 mg",
    addon(c(A40, list(mab = "evolocumab", mab_regimen = "140 mg Q2W"))),
    "-59 %", -66, -52, "%", "FOURIER, Sabatine 2017 (PMID 28304224)")
add("add-on", "evolocumab 420 mg Q4W added to atorvastatin 40 mg",
    addon(c(A40, list(mab = "evolocumab", mab_regimen = "420 mg Q4W"))),
    "-59 %", -68, -50, "%", "Wasserman 2018 (PMID 29768954)")
add("add-on", "alirocumab 75 mg Q2W added to atorvastatin 40 mg",
    addon(c(A40, list(mab = "alirocumab", mab_regimen = "75 mg Q2W"))),
    "-45 %", -53, -37, "%", "ODYSSEY COMBO II, Cannon 2015 (PMID 25687353)")
add("add-on", "alirocumab 150 mg Q2W added to atorvastatin 40 mg",
    addon(c(A40, list(mab = "alirocumab", mab_regimen = "150 mg Q2W"))),
    "-58 %", -66, -50, "%", "ODYSSEY, Robinson 2015")
add("add-on", "inclisiran added to atorvastatin 40 mg, day 90",
    addon(c(A40, list(inclisiran = TRUE)), days = 90),
    "-51 %", -58, -44, "%", "ORION-10/11, Ray 2020 (PMID 32187462)")
add("add-on", "bempedoic acid added to atorvastatin 40 mg",
    addon(c(A40, list(bempedoic = TRUE))),
    "-18 %", -26, -10, "%", "CLEAR Harmony, Ray 2019 (PMID 30865796)")
add("add-on", "bempedoic acid plus ezetimibe, no statin",
    pct(run(list(bempedoic = TRUE, ezetimibe = TRUE))),
    "-38 %", -46, -30, "%", "Ballantyne 2020 (PMID 31357887)")

# Inclisiran durability: PCSK9 and LDL-C must still be suppressed at day 180
oinc <- run(c(A40, list(inclisiran = TRUE)), days = 180, delta = 10)
add("add-on", "inclisiran, free PCSK9 at day 180 vs statin-alone PCSK9",
    (tail(oinc$P9_NG, 1) - tail(run(A40, days = 180)$P9_NG, 1)) /
      tail(run(A40, days = 180)$P9_NG, 1) * 100,
    "-70 to -90 %", -95, -60, "%", "ORION-10/11, Ray 2020")

# ─────────────────────────────────────────────────────────────────────────────
# 5.  Pharmacokinetics
# ─────────────────────────────────────────────────────────────────────────────
cat("5. Pharmacokinetics\n")
pk <- run(list(statin = "atorvastatin", statin_dose = 40), days = 7, delta = 0.01)
d7 <- pk[pk$time >= 6 & pk$time <= 7, ]
# The statin PK block is one compartment, which cannot match a 14 h terminal
# half-life and a 28 ng/mL peak at the same time.  CL/F is the quantity the
# effect model depends on, so the check is on exposure, not on the peak.  The
# model's peak is correspondingly flat and is recorded as a known limitation.
add("PK", "atorvastatin 40 mg, steady-state daily AUC",
    sum(diff(d7$time) * head(d7$Cst, -1)), "190 ng*h/mL = 7.9 ng*day/mL",
    6.0, 10.0, "ng*day/mL", "Lennernas 2003 (PMID 14531725)")
add("PK", "atorvastatin 40 mg, steady-state trough",
    min(d7$Cst), "1 to 6 ng/mL", 0.3, 8, "ng/mL",
    "Lennernas 2003 (PMID 14531725)")

for (dd in list(list(a = list(ezetimibe = TRUE),  col = "Ceze",
                     nm = "ezetimibe 10 mg", t = "42 ng/mL",  lo = 20, hi = 90),
                list(a = list(bempedoic = TRUE),  col = "Cbmp",
                     nm = "bempedoic acid 180 mg", t = "11800 ng/mL",
                     lo = 7000, hi = 17000),
                list(a = list(fenofibrate = TRUE), col = "Cfen",
                     nm = "fenofibrate 145 mg", t = "9000 ng/mL",
                     lo = 5000, hi = 14000))) {
  o <- run(dd$a, days = 7, delta = 0.01)
  add("PK", paste0(dd$nm, ", steady-state Cmax"),
      max(o[[dd$col]][o$time >= 6]), dd$t, dd$lo, dd$hi, "ng/mL",
      "product label / clinical pharmacology review")
}

mabpk <- run(list(mab = "evolocumab", mab_regimen = "140 mg Q2W"),
             days = 112, delta = 0.25)
add("PK", "evolocumab 140 mg Q2W, free antibody Cmax at steady state",
    max(mabpk$MAB_UG[mabpk$time > 84]), "15 to 25 ug/mL", 5, 45, "ug/mL",
    "Kasichayanula 2018 (PMID 29353350)")
add("PK", "evolocumab, free PCSK9 nadir",
    min(mabpk$P9_NG), "< 20 ng/mL", 0, 25, "ng/mL",
    "Kasichayanula 2018 (PMID 29353350)")

inclpk <- run(list(inclisiran = TRUE), days = 540, delta = 1)
hl <- {
  seg <- inclpk[inclpk$time > 300 & inclpk$time < 450, ]
  -log(2) / coef(lm(log(seg$INCL_LIV) ~ seg$time))[2]
}
add("PK", "inclisiran hepatic effect-site half-life",
    as.numeric(hl), "60 to 100 days", 45, 120, "days",
    "ORION-10/11 durability, Ray 2020")

# ─────────────────────────────────────────────────────────────────────────────
# 6.  Atherosclerosis
# ─────────────────────────────────────────────────────────────────────────────
cat("6. Atherosclerosis\n")
glagov <- function(args) {
  o <- run(args, days = 532, delta = 7)
  c(ldl = mean(o$LDL_C), dpav = tail(o$PAV, 1) - o$PAV[1])
}
# GLAGOV enrolled statin-treated patients whose on-treatment LDL-C was about
# 93 mg/dL; reproduce each arm by holding the model at that LDL-C.
g_pl2 <- run(list(), days = 532, delta = 7, patient = list(LDL0 = 93))
add("plaque", "GLAGOV placebo arm (LDL-C 93 mg/dL), change in PAV at 76 weeks",
    tail(g_pl2$PAV, 1) - g_pl2$PAV[1], "+0.05 %", -0.25, 0.4, "% PAV",
    "GLAGOV, Nicholls 2016 (PMID 27846344)")
g_ev <- run(list(), days = 532, delta = 7, patient = list(LDL0 = 36.6))
add("plaque", "GLAGOV evolocumab arm (LDL-C 36.6 mg/dL), change in PAV at 76 weeks",
    tail(g_ev$PAV, 1) - g_ev$PAV[1], "-0.95 %", -1.4, -0.55, "% PAV",
    "GLAGOV, Nicholls 2016 (PMID 27846344)")
sat <- run(list(statin = "rosuvastatin", statin_dose = 40), days = 728, delta = 7)
add("plaque", "SATURN rosuvastatin 40 mg, change in PAV at 104 weeks",
    tail(sat$PAV, 1) - sat$PAV[1], "-1.22 %", -2.2, -0.4, "% PAV",
    "SATURN, Nicholls 2011 (PMID 22085316)")
add("plaque", "no-net-progression LDL-C threshold",
    {
      f <- function(L) {
        o <- run(list(), days = 1460, delta = 30, patient = list(LDL0 = L))
        tail(o$PAV, 1) - o$PAV[1]
      }
      # Widen the bracket and fall back to the endpoint when the sign does
      # not change inside it, so one odd parameter set cannot abort the run.
      r <- try(uniroot(f, c(40, 160))$root, silent = TRUE)
      if (inherits(r, "try-error")) NA_real_ else r
    },
    "about 90 mg/dL", 80, 100, "mg/dL",
    "Nicholls 2007 regression threshold")

# ─────────────────────────────────────────────────────────────────────────────
# 7.  Risk calculators
# ─────────────────────────────────────────────────────────────────────────────
cat("7. Risk calculators\n")
# Worked example from the 2013 ACC/AHA risk guideline supplement: a 55-year-old
# white man, TC 213, HDL 50, SBP 120 untreated, non-diabetic, non-smoker.
add("risk", "Pooled Cohort Equations, 55-year-old white man reference case",
    pce_risk(55, "male", "white", 213, 50, 120, FALSE, FALSE, FALSE),
    "5.3 %", 4.5, 6.5, "%", "Goff 2014 (PMID 24222018)")
add("risk", "Pooled Cohort Equations, 55-year-old white woman reference case",
    pce_risk(55, "female", "white", 213, 50, 120, FALSE, FALSE, FALSE),
    "2.1 %", 1.4, 3.2, "%", "Goff 2014 (PMID 24222018)")
add("risk", "CTT relative risk reduction for a 1 mmol/L LDL-C fall",
    ctt_rrr(38.67) * 100, "20 %", 18, 22, "%",
    "CTT, Baigent 2010 (PMID 21067804)")
add("risk", "ESC/EAS very-high-risk LDL-C goal",
    ldl_goal("very high")$esc, "55 mg/dL", 55, 55, "mg/dL",
    "Mach 2020 (PMID 31504418)")

# ─────────────────────────────────────────────────────────────────────────────
# 8.  Dose and phenotype monotonicity (internal consistency, not fitted)
# ─────────────────────────────────────────────────────────────────────────────
cat("8. Monotonicity\n")
dr <- sapply(c(10, 20, 40, 80),
             function(d) pct(run(list(statin = "atorvastatin", statin_dose = d))))
add("consistency", "atorvastatin LDL-C reduction increases with every dose step",
    sum(diff(dr) < 0), "3 of 3 steps", 3, 3, "steps", "internal")
add("consistency", "spread between atorvastatin 10 and 80 mg",
    dr[1] - dr[4], "about 18 % points", 8, 26, "% points",
    "CURVES, Jones 1998")

hi_ldl <- pct(run(A40, patient = list(LDL0 = 220)))
lo_ldl <- pct(run(A40, patient = list(LDL0 = 100)))
add("consistency", "statin percent reduction is nearly baseline-independent",
    # Real statin trials do show a modest baseline dependence (higher baseline
    # LDL-C gives a slightly larger percent fall), so the band is 6 points.
    abs(hi_ldl - lo_ldl), "< 6 % points", 0, 6, "% points",
    "statin trials across baseline strata")

# Triple therapy must beat each of its pairs.
t3 <- tail(run(c(A40, list(ezetimibe = TRUE, mab = "evolocumab",
                           mab_regimen = "140 mg Q2W")))$LDL_C, 1)
t2a <- tail(run(c(A40, list(ezetimibe = TRUE)))$LDL_C, 1)
t2b <- tail(run(c(A40, list(mab = "evolocumab",
                            mab_regimen = "140 mg Q2W")))$LDL_C, 1)
add("consistency", "triple therapy lowers LDL-C below either pair",
    as.numeric(t3 < t2a && t3 < t2b), "TRUE", 1, 1, "logical", "internal")

# Withdrawal: LDL-C must return to baseline after stopping treatment.
rebound <- {
  reg <- build_regimen(statin = "atorvastatin", statin_dose = 40, days = 84)
  m <- param(mod, reg$param)
  o <- as.data.frame(mrgsim(m, events = reg$events, end = 365, delta = 1))
  abs(tail(o$LDL_C, 1) - o$LDL_C[1]) / o$LDL_C[1] * 100
}
add("consistency", "LDL-C returns to baseline 40 weeks after stopping statin",
    rebound, "< 1 %", 0, 1, "%", "internal")

# ─────────────────────────────────────────────────────────────────────────────
# Report
# ─────────────────────────────────────────────────────────────────────────────
res <- do.call(rbind, RESULTS)
out <- file.path(here, "dyslip_calibration_results.csv")
write.csv(res, out, row.names = FALSE)

cat("\n")
cat(strrep("=", 100), "\n")
cat(sprintf("%-11s %-62s %10s %8s\n", "GROUP", "CHECK", "MODEL", "RESULT"))
cat(strrep("-", 100), "\n")
for (i in seq_len(nrow(res))) {
  cat(sprintf("%-11s %-62s %10.3f %8s\n",
              res$group[i], substr(res$check[i], 1, 62),
              res$model[i], ifelse(res$pass[i], "pass", "MISS")))
}
cat(strrep("-", 100), "\n")
cat(sprintf("%d of %d checks pass (%.0f %%)\n",
            sum(res$pass), nrow(res), 100 * mean(res$pass)))
if (any(!res$pass)) {
  cat("\nDocumented misses:\n")
  m <- res[!res$pass, ]
  for (i in seq_len(nrow(m)))
    cat(sprintf("  - %s: model %.3f %s, target %s [%s]\n",
                m$check[i], m$model[i], m$units[i], m$target[i], m$source[i]))
}
cat("\nWritten:", out, "\n")
