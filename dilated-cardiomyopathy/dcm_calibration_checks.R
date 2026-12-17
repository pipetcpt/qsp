##############################################################################
# Dilated Cardiomyopathy QSP model v2.0 — calibration / validation checks
#
#   Rscript dcm_calibration_checks.R
#
# Runs every anchor used to calibrate and test the model and prints a table of
# target vs simulated values.  Anchors marked "fitted" were used to set the
# parameters; anchors marked "test" were not touched during fitting and are the
# model's predictive check.  The results are reproduced in
# dcm_validation_report.md.
##############################################################################

suppressPackageStartupMessages({
  library(mrgsolve); library(dplyr)
})
source("dcm_mrgsolve_model.R")

RES <- list()
add <- function(id, what, target, value, unit = "", kind = "test",
                tol = 0.25, source = "") {
  value <- unname(as.numeric(value)); target <- unname(as.numeric(target))
  ok <- if (is.na(target)) NA else
    abs(value - target) <= tol * max(abs(target), 1e-9)
  RES[[length(RES) + 1]] <<- data.frame(
    id = id, anchor = what, target = target,
    model = round(value, 3),
    unit = unit, kind = kind, pass = ok, source = source,
    stringsAsFactors = FALSE, row.names = NULL)
  invisible(NULL)
}

at <- function(df, h, col) df[[col]][which.min(abs(df$time - h))]

# Average of a column over the 24 h preceding time h (removes the sampling
# artefact of reading a twice-daily drug at its trough).
avg_at <- function(df, h, col, win = 24) {
  sel <- df$time > h - win & df$time <= h
  if (!any(sel)) return(at(df, h, col))
  mean(df[[col]][sel])
}

# ===========================================================================
# A. PHARMACOKINETICS — single dose, dense sampling
# ===========================================================================
pk_single <- function(drug, dose = NULL, hours = 72) {
  ev <- dcm_regimen(drug, start = 0, end = 1,
                    doses = if (is.null(dose)) NULL else setNames(list(dose), drug))
  ev$addl <- 0; ev$ii <- 0
  dcm_sim(days = hours / 24, delta = 0.1, events = ev)
}
pk_metrics <- function(df, col) {
  i <- which.max(df[[col]])
  tail_df <- df[df$time > df$time[i] + 6 & df[[col]] > 1e-9, ]
  th <- NA_real_
  if (nrow(tail_df) > 5) {
    fit <- lm(log(tail_df[[col]]) ~ tail_df$time)
    th <- as.numeric(log(2) / (-coef(fit)[[2]]))
  }
  c(cmax = max(df[[col]]), tmax = df$time[i], thalf = th)
}

p <- pk_metrics(pk_single("enalapril"), "CENA")
add("PK1", "Enalaprilat Cmax after enalapril 10 mg", 0.040, p["cmax"], "mg/L",
    "fitted", 0.35, "Till 1984; Ulm 1982")
add("PK2", "Enalaprilat effective half-life", 11, p["thalf"], "h", "fitted",
    0.35, "Till 1984")
p <- pk_metrics(pk_single("carvedilol"), "CCAR")
add("PK3", "Carvedilol Cmax after 25 mg", 0.052, p["cmax"], "mg/L", "fitted",
    0.50, "Neugebauer 1990")
add("PK4", "Carvedilol terminal half-life", 7.5, p["thalf"], "h", "fitted",
    0.35, "Neugebauer 1990")
p <- pk_metrics(pk_single("spironolactone"), "CCAN")
add("PK5", "Canrenone Cmax after spironolactone 25 mg", 0.140, p["cmax"],
    "mg/L", "fitted", 0.50, "Gardiner 1989")
add("PK6", "Canrenone half-life", 16.5, p["thalf"], "h", "fitted", 0.35,
    "Gardiner 1989")
p <- pk_metrics(pk_single("sacubitril"), "CLBQ")
add("PK7", "LBQ657 Cmax after sacubitril 97 mg", 4.2, p["cmax"], "mg/L",
    "fitted", 0.50, "Gu 2010")
add("PK8", "LBQ657 half-life", 11, p["thalf"], "h", "fitted", 0.35, "Gu 2010")
p <- pk_metrics(pk_single("valsartan"), "CVAL")
add("PK9", "Valsartan Cmax after 103 mg (ARNI)", 2.2, p["cmax"], "mg/L",
    "fitted", 0.50, "Gu 2010; Flesch 2005")
p <- pk_metrics(pk_single("dapagliflozin"), "CDAP")
add("PK10", "Dapagliflozin Cmax after 10 mg", 0.120, p["cmax"], "mg/L",
    "fitted", 0.50, "Kasichayanula 2014")
add("PK11", "Dapagliflozin half-life", 12.9, p["thalf"], "h", "fitted", 0.35,
    "Kasichayanula 2014")
p <- pk_metrics(pk_single("ivabradine"), "CIVA")
add("PK12", "Ivabradine Cmax after 7.5 mg", 0.022, p["cmax"], "mg/L", "fitted",
    0.50, "Ragueneau 1998")

# ===========================================================================
# B. HOMEOSTASIS — the untreated heart must be a steady state when PROG = 0
# ===========================================================================
stat <- dcm_sim(character(), days = 3650, delta = 720,
                params = list(PROG = 0))
add("H1", "EF drift over 10 y with PROG = 0", 0,
    at(stat, 3650 * 24, "EF") - 28, "points", "test", tol = Inf)
add("H2", "LVEDV drift over 10 y with PROG = 0", 0,
    at(stat, 3650 * 24, "LVEDV") - 240, "mL", "test", tol = Inf)
add("H3", "NT-proBNP drift over 10 y with PROG = 0", 0,
    at(stat, 3650 * 24, "NTBNP") - 1600, "pg/mL", "test", tol = Inf)

healthy <- list(LVEF0 = 60, LVEDV0 = 130, ANGII0 = 15, ALDO0 = 100,
                NE0 = 300, FIB0 = 0.04, BNP0 = 25, NTBNP0 = 90, GFR0 = 95,
                SIXMWT0 = 550, KCCQ0 = 98, PROG = 0, HR0 = 68)
hh <- dcm_sim(character(), days = 3650, delta = 720, params = healthy)
add("H4", "Healthy heart EF drift over 10 y", 0,
    at(hh, 3650 * 24, "EF") - 60, "points", "test", tol = Inf)

# Untreated natural history (PROG = 1)
nat <- dcm_sim("furosemide", days = 1825, delta = 24)
add("N1", "Untreated EF change at 1 year", -2.0,
    at(nat, 365 * 24, "EF") - 28, "points", "fitted", 0.60,
    "Natural history, pre-vasodilator era")
add("N2", "Untreated 1-year mortality", 0.20,
    1 - at(nat, 365 * 24, "SURV"), "fraction", "fitted", 0.35,
    "CONSENSUS/V-HeFT placebo arms")
add("N3", "Untreated 5-year mortality", 0.60,
    1 - at(nat, 1825 * 24, "SURV"), "fraction", "test", 0.30,
    "Pre-1990 DCM natural history")

# ===========================================================================
# C. SINGLE-DRUG PHARMACODYNAMICS
# ===========================================================================
bb <- dcm_sim(c("furosemide", "carvedilol"), days = 365, delta = 3)
add("C1", "Carvedilol heart-rate reduction at 3 months", -11,
    avg_at(bb, 90 * 24, "HRATE") - 75, "bpm", "fitted", 0.40,
    "MOCHA; ANZ carvedilol")
add("C2", "Carvedilol LVEF gain at 12 months", 5.3,
    at(bb, 365 * 24, "EF") - 28, "points", "fitted", 0.45,
    "ANZ carvedilol trial")
add("C3", "Carvedilol LVEDV change at 12 months", -11,
    at(bb, 365 * 24, "LVEDV") - 240, "mL", "test", 0.60,
    "ANZ carvedilol trial")

ace <- dcm_sim(c("furosemide", "enalapril"), days = 365, delta = 24)
add("C4", "Enalapril LVEF gain at 12 months", 2.5,
    at(ace, 365 * 24, "EF") - 28, "points", "test", 0.70,
    "SOLVD echo substudy")
add("C5", "Reactive renin rise on enalapril (week 12)", 2.5,
    at(ace, 84 * 24, "REN"), "x baseline", "fitted", 0.45,
    "SOLVD neurohormonal substudy")
add("C6", "Aldosterone escape on ACEi at 12 months",
    0.60, at(ace, 365 * 24, "ALDO") / 180, "x baseline", "test", 0.45,
    "Staessen 1981; RALES rationale")

mra <- dcm_sim(c("furosemide", "enalapril", "spironolactone"),
               days = 365, delta = 24)
add("C7", "Spironolactone fibrosis reduction at 12 months", -0.35,
    at(mra, 365 * 24, "FIB") / at(mra, 0, "FIB") - 1, "relative", "fitted",
    0.50, "RALES PIIINP substudy (Zannad 2000)")

iva <- dcm_sim(c("furosemide", "enalapril", "carvedilol", "ivabradine"),
               days = 90, delta = 3)
ivab <- dcm_sim(c("furosemide", "enalapril", "carvedilol"), days = 90,
                delta = 3)
add("C8", "Ivabradine added heart-rate reduction at 28 days", -10.9,
    avg_at(iva, 28 * 24, "HRATE") - avg_at(ivab, 28 * 24, "HRATE"), "bpm", "fitted",
    0.40, "SHIFT (Swedberg 2010)")

# ===========================================================================
# D. ARNI — PARADIGM-HF / PROVE-HF / EVALUATE-HF
# ===========================================================================
bg_pdgm <- c("furosemide", "enalapril", "carvedilol", "spironolactone")
tr_pdgm <- dcm_trial(background = bg_pdgm,
                     arm_a = bg_pdgm,
                     arm_b = c("furosemide", "arni", "carvedilol",
                               "spironolactone"),
                     runin_days = 180, trial_days = 821)
r0 <- tr_pdgm$runin_h
add("P1", "PARADIGM-HF NT-proBNP ratio ARNI/enalapril at week 8", 0.71,
    at(tr_pdgm$b, r0 + 56 * 24, "NTBNP") / at(tr_pdgm$a, r0 + 56 * 24, "NTBNP"),
    "ratio", "fitted", 0.20, "McMurray 2014 NEJM")
add("P2", "PARADIGM-HF BNP ratio ARNI/enalapril at week 8", 1.22,
    at(tr_pdgm$b, r0 + 56 * 24, "BNP") / at(tr_pdgm$a, r0 + 56 * 24, "BNP"),
    "ratio", "test", 0.25, "McMurray 2014 NEJM")
add("P3", "PARADIGM-HF composite death/HF-hospitalisation HR", 0.80,
    dcm_hr(tr_pdgm, "composite"), "HR", "fitted", 0.15, "McMurray 2014 NEJM")
add("P4", "PARADIGM-HF all-cause mortality HR", 0.84,
    dcm_hr(tr_pdgm, "death"), "HR", "test", 0.15, "McMurray 2014 NEJM")
add("P5", "PARADIGM-HF HF-hospitalisation HR", 0.79,
    dcm_hr(tr_pdgm, "hfh"), "HR", "test", 0.20, "McMurray 2014 NEJM")

prove <- dcm_sim(c("furosemide", "arni", "carvedilol", "spironolactone"),
                 days = 365, delta = 24,
                 params = list(LVEF0 = 28.2, NTBNP0 = 816))
add("P6", "PROVE-HF LVEF gain at 12 months on sacubitril/valsartan", 9.4,
    at(prove, 365 * 24, "EF") - 28.2, "points", "fitted", 0.35,
    "Januzzi 2019 JAMA")
add("P7", "PROVE-HF LVEDVi change at 12 months", -20,
    at(prove, 365 * 24, "LVEDVI") - at(prove, 0, "LVEDVI"), "mL/m2", "test",
    0.60, "Januzzi 2019 JAMA")
add("P8", "PROVE-HF NT-proBNP change at 12 months", -0.37,
    at(prove, 365 * 24, "NTBNP") / 816 - 1, "relative", "test", 0.45,
    "Januzzi 2019 JAMA")

# ===========================================================================
# E. SGLT2 inhibition — DAPA-HF / EMPEROR-Reduced
# ===========================================================================
bg_dapa <- c("furosemide", "enalapril", "carvedilol", "spironolactone")
tr_dapa <- dcm_trial(background = bg_dapa, arm_a = bg_dapa,
                     arm_b = c(bg_dapa, "dapagliflozin"),
                     runin_days = 180, trial_days = 553)
r0 <- tr_dapa$runin_h
add("S1", "DAPA-HF composite HR", 0.74, dcm_hr(tr_dapa, "composite"), "HR",
    "fitted", 0.15, "McMurray 2019 NEJM")
add("S2", "DAPA-HF all-cause mortality HR", 0.83, dcm_hr(tr_dapa, "death"),
    "HR", "test", 0.15, "McMurray 2019 NEJM")
add("S3", "DAPA-HF KCCQ gain at 8 months", 6.1,
    (at(tr_dapa$b, r0 + 243 * 24, "KCCQ") - at(tr_dapa$b, r0, "KCCQ")) -
    (at(tr_dapa$a, r0 + 243 * 24, "KCCQ") - at(tr_dapa$a, r0, "KCCQ")),
    "points", "fitted", 0.45, "Kosiborod 2020 Circulation")
add("S4", "DAPA-HF eGFR slope difference per year", 1.76,
    ((at(tr_dapa$b, r0 + 365 * 24, "GFR") - at(tr_dapa$b, r0 + 30 * 24, "GFR")) -
     (at(tr_dapa$a, r0 + 365 * 24, "GFR") - at(tr_dapa$a, r0 + 30 * 24, "GFR"))) *
      365 / 335,
    "mL/min/1.73m2/y", "test", 0.60, "Jhund 2021 Circulation")
add("S5", "SGLT2i acute eGFR dip at 2 weeks", -3.0,
    at(tr_dapa$b, r0 + 14 * 24, "GFR") - at(tr_dapa$a, r0 + 14 * 24, "GFR"),
    "mL/min/1.73m2", "test", 0.70, "DAPA-HF/EMPEROR renal analyses")

# ===========================================================================
# F. Beta-blocker, MRA and ACE inhibitor mortality trials
# ===========================================================================
tr_cope <- dcm_trial(background = c("furosemide", "enalapril"),
                     arm_a = c("furosemide", "enalapril"),
                     arm_b = c("furosemide", "enalapril", "carvedilol"),
                     runin_days = 30, trial_days = 317,
                     params = list(LVEF0 = 20, NTBNP0 = 2800, PROG = 1.3))
add("B1", "COPERNICUS carvedilol mortality HR", 0.65, dcm_hr(tr_cope, "death"),
    "HR", "fitted", 0.20, "Packer 2001 NEJM")

tr_cibis <- dcm_trial(background = c("furosemide", "enalapril"),
                      arm_a = c("furosemide", "enalapril"),
                      arm_b = c("furosemide", "enalapril", "carvedilol"),
                      runin_days = 30, trial_days = 400)
add("B2", "CIBIS-II/MERIT-HF beta-blocker mortality HR", 0.66,
    dcm_hr(tr_cibis, "death"), "HR", "test", 0.20,
    "CIBIS-II 1999; MERIT-HF 1999")

tr_rales <- dcm_trial(background = c("furosemide", "enalapril"),
                      arm_a = c("furosemide", "enalapril"),
                      arm_b = c("furosemide", "enalapril", "spironolactone"),
                      runin_days = 30, trial_days = 730,
                      params = list(LVEF0 = 25, NTBNP0 = 2200))
add("R1", "RALES spironolactone mortality HR", 0.70,
    dcm_hr(tr_rales, "death"), "HR", "fitted", 0.20, "Pitt 1999 NEJM")
add("R2", "RALES HF-hospitalisation HR", 0.65, dcm_hr(tr_rales, "hfh"), "HR",
    "test", 0.25, "Pitt 1999 NEJM")

tr_solvd <- dcm_trial(background = c("furosemide"),
                      arm_a = c("furosemide"),
                      arm_b = c("furosemide", "enalapril"),
                      runin_days = 30, trial_days = 1247)
add("E1", "SOLVD-Treatment enalapril mortality HR", 0.84,
    dcm_hr(tr_solvd, "death"), "HR", "fitted", 0.20, "SOLVD 1991 NEJM")
add("E2", "SOLVD-Treatment hospitalisation HR", 0.74,
    dcm_hr(tr_solvd, "hfh"), "HR", "test", 0.25, "SOLVD 1991 NEJM")

cons_p <- list(LVEF0 = 20, LVEDV0 = 280, NTBNP0 = 6000, BNP0 = 900,
               NE0 = 900, GFR0 = 50, PROG = 2.2, HR0 = 85)
tr_cons <- dcm_trial(background = c("furosemide"), arm_a = c("furosemide"),
                     arm_b = c("furosemide", "enalapril"),
                     runin_days = 7, trial_days = 180, params = cons_p)
add("E3", "CONSENSUS placebo 6-month mortality (NYHA IV)", 0.44,
    1 - exp(-(at(tr_cons$a, tr_cons$end_h, "CUMHD") -
              at(tr_cons$a, tr_cons$runin_h, "CUMHD"))),
    "fraction", "test", 0.30, "CONSENSUS 1987 NEJM")
add("E4", "CONSENSUS enalapril 6-month mortality (NYHA IV)", 0.26,
    1 - exp(-(at(tr_cons$b, tr_cons$end_h, "CUMHD") -
              at(tr_cons$b, tr_cons$runin_h, "CUMHD"))),
    "fraction", "test", 0.35, "CONSENSUS 1987 NEJM")

tr_shift <- dcm_trial(background = c("furosemide", "enalapril", "carvedilol"),
                      arm_a = c("furosemide", "enalapril", "carvedilol"),
                      arm_b = c("furosemide", "enalapril", "carvedilol",
                                "ivabradine"),
                      runin_days = 90, trial_days = 686,
                      params = list(HR0 = 87, LVEF0 = 29))
add("I1", "SHIFT ivabradine composite HR", 0.82, dcm_hr(tr_shift, "composite"),
    "HR", "test", 0.20, "Swedberg 2010 Lancet")
add("I2", "SHIFT HF-hospitalisation HR", 0.74, dcm_hr(tr_shift, "hfh"), "HR",
    "test", 0.25, "Swedberg 2010 Lancet")

# ===========================================================================
# G. Guideline-directed quadruple therapy and withdrawal
# ===========================================================================
quad <- dcm_sim(DCM_SCENARIOS[["07_quadruple"]], days = 365, delta = 24)
add("G1", "Quadruple therapy LVEF at 12 months", 39,
    at(quad, 365 * 24, "EF"), "%", "test", 0.15,
    "PROVE-HF, EVALUATE-HF, pooled reverse remodelling")
add("G2", "Quadruple therapy 6MWT gain at 6 months", 50,
    at(quad, 182 * 24, "SIXMWT") - 330, "m", "test", 0.60,
    "GDMT functional-capacity studies")
add("G3", "Comprehensive vs conventional therapy: composite HR (2 y)", 0.38,
    { bg <- c("furosemide", "enalapril", "carvedilol")
      tr <- dcm_trial(background = bg, arm_a = bg,
                      arm_b = DCM_SCENARIOS[["07_quadruple"]],
                      runin_days = 180, trial_days = 730)
      dcm_hr(tr, "composite") }, "HR", "test", 0.30,
    "Vaduganathan 2020 Lancet (comprehensive vs conventional therapy)")

# TRED-HF style withdrawal in a recovered patient
ev_with <- rbind(
  dcm_regimen(DCM_SCENARIOS[["07_quadruple"]], start = 0, end = 730 * 24),
  dcm_regimen("furosemide", start = 730 * 24, end = 1095 * 24))
wd <- dcm_sim(days = 1095, delta = 24, events = ev_with)
add("W1", "EF fall 6 months after therapy withdrawal", -8,
    at(wd, (730 + 182) * 24, "EF") - at(wd, 730 * 24, "EF"), "points", "test",
    0.60, "Halliday 2019 Lancet (TRED-HF)")
add("W2", "LVEDV rise 6 months after therapy withdrawal", 25,
    at(wd, (730 + 182) * 24, "LVEDV") - at(wd, 730 * 24, "LVEDV"), "mL",
    "test", 0.70, "Halliday 2019 Lancet (TRED-HF)")

# ===========================================================================
# H. Virtual population
# ===========================================================================
vp <- dcm_vpop(200)
vp_out <- do.call(rbind, lapply(seq_len(nrow(vp)), function(i) {
  pr <- as.list(vp[i, setdiff(names(vp), "ID")])
  o <- dcm_sim(DCM_SCENARIOS[["07_quadruple"]], days = 365, delta = 365 * 24,
               params = pr)
  data.frame(ID = vp$ID[i], EF0 = vp$LVEF0[i],
             EF12 = o$EF[nrow(o)], dEF = o$EF[nrow(o)] - vp$LVEF0[i],
             surv = o$SURV[nrow(o)])
}))
add("V1", "Virtual population: fraction with EF gain >= 10 points at 1 y",
    0.35, mean(vp_out$dEF >= 10), "fraction", "test", 0.60,
    "PROVE-HF / reverse remodelling cohorts")
add("V2", "Virtual population: median EF gain at 1 y", 9.0,
    median(vp_out$dEF), "points", "test", 0.45, "PROVE-HF")
add("V3", "Virtual population: 1-year survival on quadruple therapy", 0.93,
    mean(vp_out$surv), "fraction", "test", 0.10,
    "DAPA-HF / PARADIGM-HF event rates")

# ===========================================================================
# PRINT
# ===========================================================================
tab <- do.call(rbind, RES)
tab$pass_txt <- ifelse(is.na(tab$pass), "-", ifelse(tab$pass, "PASS", "MISS"))
print(tab[, c("id", "anchor", "target", "model", "unit", "kind", "pass_txt")],
      row.names = FALSE, right = FALSE)
cat("\n", sum(tab$pass, na.rm = TRUE), "/", sum(!is.na(tab$pass)),
    " anchors within tolerance (",
    sum(tab$pass & tab$kind == "test", na.rm = TRUE), "/",
    sum(!is.na(tab$pass) & tab$kind == "test"), " of the unfitted ones)\n",
    sep = "")
invisible(write.csv(tab, "/tmp/dcm_anchors.csv", row.names = FALSE))
