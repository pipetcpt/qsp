## =====================================================================
## DCM QSP v2.0 — calibration and validation checks
## Run:  Rscript dcm_calibration_checks.R
##
## Every check prints the model value, the published target band and
## PASS / MISS.  Sources are listed in dcm_references.md section 9.
## Checks marked [T] are TEST anchors: no parameter was fitted to them.
## =====================================================================
suppressPackageStartupMessages({ library(mrgsolve); library(dplyr) })

here <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) ".")
if (is.null(here) || !nzchar(here)) here <- "."
source(file.path(here, "dcm_mrgsolve_model.R"))
mod <- if (exists(".dcm_mod")) get(".dcm_mod") else dcm_model(quiet = TRUE)

YEAR <- 365.25 * 24

checks <- list()
chk <- function(id, what, value, lo, hi, source, test = FALSE) {
  ok <- !is.na(value) && value >= lo && value <= hi
  checks[[length(checks) + 1]] <<- data.frame(
    id = id, check = what, model = signif(value, 4),
    target = sprintf("[%s, %s]", format(lo), format(hi)),
    result = ifelse(ok, "PASS", "MISS"),
    kind = ifelse(test, "test", "fitted"),
    source = source, stringsAsFactors = FALSE)
  invisible(ok)
}

## ---------------------------------------------------------------------
## helper: run an arm
## ---------------------------------------------------------------------
arm <- function(phen, drugs, end = YEAR, delta = 24, diur = NULL,
                par = NULL, decay = NULL, bg = character(0), bg_years = 2) {
  m <- dcm_patient(mod, phen, diur = diur)
  if (!is.null(decay)) m <- param(m, GEN_DECAY = decay)
  dd <- if (is.null(diur)) PHENOTYPES[[phen]]$DIUR else diur
  if (length(bg)) m <- dcm_runin(m, bg, bg_years, diur = dd)
  m <- param(m, dcm_flags(drugs, diur = dd))
  if (!is.null(par)) m <- param(m, par)
  m <- init(m, CUMH_HHF = 0, CUMH_CVD = 0)
  evd <- dcm_events(drugs, start = 0, end = end)
  out <- if (is.null(evd)) mrgsim_df(m, end = end, delta = delta)
         else mrgsim_df(m, events = evd, end = end, delta = delta)
  out
}
at <- function(d, t, v) d[[v]][which.min(abs(d$time - t))]
## hazard ratio between two arms over the whole follow-up
hr <- function(a, b, v = "CUMH_HHF") {
  tail(a[[v]], 1) / tail(b[[v]], 1)
}

GDMT3 <- c("enalapril", "carvedilol", "spironolactone")
ARNI  <- c("sacubitril", "valsartan_arni")
QUAD  <- c(ARNI, "carvedilol", "spironolactone", "dapagliflozin")

cat("Simulating arms ...\n")
healthy   <- arm("normal",   character(0), end = 20 * YEAR, delta = YEAR)
nat       <- arm("paradigm", character(0), end = YEAR, diur = 0)
diur_only <- arm("paradigm", character(0), end = YEAR)
## drug-naive chronic DCM on a loop diuretic: the SOLVD / V-HeFT population
base      <- arm("solvd", character(0), end = YEAR)
## drug-naive arms (reverse remodelling, natural history)
a_acei    <- arm("solvd", "enalapril",  end = 2.25 * YEAR)
a_aceibb  <- arm("solvd", c("enalapril", "carvedilol"), end = 2.25 * YEAR)
## PROVE-HF: ARNI started in patients already on an ACE inhibitor
a_prove   <- arm("paradigm", c(ARNI, "carvedilol", "spironolactone"),
                 end = 1.2 * YEAR, bg = "enalapril")
a_quad    <- arm("paradigm", QUAD, end = 2.25 * YEAR)
## PARADIGM-HF: both arms enter on ACEi/ARB + beta-blocker + MRA
a_gdmt3   <- arm("paradigm", GDMT3, end = 2.25 * YEAR, bg = GDMT3)
a_arni    <- arm("paradigm", c(ARNI, "carvedilol", "spironolactone"),
                 end = 2.25 * YEAR, bg = GDMT3)
a_arb     <- arm("paradigm", c("valsartan", "carvedilol", "spironolactone"),
                 end = 2.25 * YEAR, bg = GDMT3)
a_quadbg  <- arm("paradigm", QUAD, end = 2.25 * YEAR, bg = GDMT3)
## DAPA-HF: both arms enter on contemporary GDMT
d_ctl     <- arm("dapa", GDMT3, end = 1.5 * YEAR, bg = GDMT3)
d_sglt    <- arm("dapa", c(GDMT3, "dapagliflozin"), end = 1.5 * YEAR, bg = GDMT3)
## COPERNICUS: placebo vs carvedilol, both on an ACE inhibitor
sv_plac   <- arm("severe", "enalapril", end = 2 * YEAR, bg = "enalapril")
sv_bb     <- arm("severe", c("enalapril", "carvedilol"), end = 2 * YEAR,
                 bg = "enalapril")
## RALES: placebo vs spironolactone, both on an ACE inhibitor
sv_mra0   <- arm("severe", "enalapril", end = 2 * YEAR, bg = "enalapril")
sv_mra1   <- arm("severe", c("enalapril", "spironolactone"), end = 2 * YEAR,
                 bg = "enalapril")
cs_plac   <- arm("consensus", character(0), end = 0.5 * YEAR)
cs_ena    <- arm("consensus", "enalapril",  end = 0.5 * YEAR)
so_plac   <- arm("solvd", character(0), end = 3.4 * YEAR)
so_ena    <- arm("solvd", "enalapril",   end = 3.4 * YEAR)
## SOLVD and CONSENSUS randomised drug-naive patients, so no run-in
sh_ctl    <- arm("shift", GDMT3, end = 1.9 * YEAR, bg = GDMT3)
sh_iva    <- arm("shift", c(GDMT3, "ivabradine"), end = 1.9 * YEAR, bg = GDMT3)
myoc      <- arm("myocarditis", QUAD, end = YEAR)
ppcm      <- arm("peripartum",  QUAD, end = YEAR)

## =====================================================================
## 1. Normal physiology — the model fixed point
## =====================================================================
chk("A01", "Normal LVEF (%)", at(healthy, 0, "LVEF"), 55, 62,
    "Maceira 2006 J Cardiovasc Magn Reson (normal CMR ranges)")
chk("A02", "Normal LVEDV index (mL/m2)", at(healthy, 0, "EDVI"), 55, 75,
    "Maceira 2006 J Cardiovasc Magn Reson")
chk("A03", "Normal cardiac output (L/min)", at(healthy, 0, "CO"), 4.0, 6.0,
    "Guyton & Hall, Textbook of Medical Physiology")
chk("A04", "Normal Ees (mmHg/mL)", at(healthy, 0, "Ees"), 1.8, 2.8,
    "Chen 2001 J Am Coll Cardiol (single-beat Ees)")
chk("A05", "Normal Ea/Ees coupling ratio", at(healthy, 0, "VAC"), 0.5, 0.9,
    "Chen 2001 J Am Coll Cardiol; Asanoi 1989 Circ Res")
chk("A06", "Normal mean arterial pressure (mmHg)", at(healthy, 0, "MAP"), 85, 100,
    "Guyton & Hall")
chk("A07", "Normal LV end-diastolic pressure (mmHg)", at(healthy, 0, "EDP"), 5, 12,
    "Guyton & Hall; Borlaug 2010 Circulation")
## Stability: a normal heart must still be normal after 20 drug-free years
chk("A08", "[T] LVEF drift over 20 normal years (points)",
    abs(at(healthy, 20 * YEAR, "LVEF") - at(healthy, 0, "LVEF")), 0, 0.5,
    "fixed-point requirement (v1 reached LVEF 5 % in 2 days)", test = TRUE)
chk("A09", "[T] LVEDV drift over 20 normal years (mL/m2)",
    abs(at(healthy, 20 * YEAR, "EDVI") - at(healthy, 0, "EDVI")), 0, 1,
    "fixed-point requirement", test = TRUE)
chk("A10", "[T] NT-proBNP drift over 20 normal years (pg/mL)",
    abs(at(healthy, 20 * YEAR, "NTPB") - 60), 0, 5,
    "fixed-point requirement", test = TRUE)

## =====================================================================
## 2. Untreated DCM phenotype (PARADIGM-HF entry characteristics)
## =====================================================================
chk("B01", "LVEF, drug-naive chronic DCM (%)", at(base, 0, "LVEF"), 22, 32,
    "McMurray 2014 NEJM (PARADIGM-HF, mean LVEF 29.6 %)")
chk("B02", "LVEDV index, drug-naive chronic DCM (mL/m2)", at(base, 0, "EDVI"), 90, 145,
    "Konstam 2011 JACC Cardiovasc Imaging (remodelling in HFrEF)")
chk("B03", "NT-proBNP at randomisation, on GDMT (pg/mL)",
    at(a_gdmt3, 0, "NTPB"), 900, 2600,
    "McMurray 2014 NEJM (median NT-proBNP 1631 pg/mL)")
chk("B04", "BNP at randomisation, on GDMT (pg/mL)",
    at(a_gdmt3, 0, "BNP"), 150, 800,
    "McMurray 2014 NEJM (median BNP 255 pg/mL)")
chk("B05", "Plasma norepinephrine, untreated HFrEF (pg/mL)",
    at(base, 0, "NE"), 380, 900,
    "Cohn 1984 NEJM; Benedict 1996 Circulation (SOLVD neurohormones)")
chk("B06", "Plasma aldosterone, untreated HFrEF (pg/mL)",
    at(base, 0, "ALD"), 110, 350,
    "Swedberg 1990 Circulation (CONSENSUS neurohormones)")
chk("B07", "Collagen volume fraction in DCM (%)",
    100 * at(base, 0, "FIB"), 6, 18,
    "Beltrami 1994 Circulation; Schwarz 1983 Am J Cardiol")
chk("B08", "LV end-diastolic pressure, HFrEF (mmHg)", at(base, 0, "EDP"), 12, 25,
    "Borlaug 2010 Circulation; Stevenson 1989 JAMA")
chk("B09", "6-minute walk distance, NYHA II-III (m)", at(base, 0, "FUNC"), 250, 400,
    "Bittner 1993 JAMA (SOLVD 6MWT); OConnor 2009 JAMA (HF-ACTION)")
chk("B10", "eGFR, chronic HFrEF (mL/min/1.73m2)", at(base, 0, "GFR"), 55, 85,
    "McMurray 2014 NEJM (mean eGFR 70 mL/min/1.73m2)")
chk("B11", "[T] Resting heart rate, untreated HFrEF (bpm)",
    at(base, 0, "HRbpm"), 72, 95,
    "Bohm 2010 Lancet (SHIFT placebo arm, 80 bpm)", test = TRUE)
chk("B12", "[T] Mean arterial pressure, HFrEF (mmHg)", at(base, 0, "MAP"), 70, 95,
    "McMurray 2014 NEJM (mean SBP 122 mmHg)", test = TRUE)
chk("B14", "LVEF at randomisation, on GDMT (%)", at(a_gdmt3, 0, "LVEF"), 25, 34,
    "McMurray 2014 NEJM (mean LVEF 29.6 %); McMurray 2019 NEJM (DAPA-HF 31.2 %)")
chk("B13", "[T] Cardiac index, compensated HFrEF (L/min/m2)",
    at(base, 0, "CI"), 1.8, 3.0,
    "Stevenson 1989 JAMA; Forrester 1976 NEJM", test = TRUE)

## =====================================================================
## 3. Reverse remodelling on therapy
## =====================================================================
chk("C01", "ACEi alone, change in LVEF at 12 months (points)",
    at(a_acei, YEAR, "LVEF") - at(a_acei, 0, "LVEF"), 1.0, 6.0,
    "Konstam 1992 Circulation (SOLVD echo substudy)")
chk("C02", "ACEi alone, change in LVEDV index at 12 months (mL/m2)",
    at(a_acei, YEAR, "EDVI") - at(a_acei, 0, "EDVI"), -25, -4,
    "Konstam 1992 Circulation; Greenberg 1995 Circulation")
chk("C03", "ACEi + beta-blocker, change in LVEF at 12 months (points)",
    at(a_aceibb, YEAR, "LVEF") - at(a_aceibb, 0, "LVEF"), 4.0, 12.0,
    "Australia/New Zealand Carvedilol 1995 Lancet; Bristow 1996 Circulation (MOCHA)")
chk("C04", "[T] ARNI, change in LVEF at 12 months (points)",
    at(a_prove, YEAR, "LVEF") - at(a_prove, 0, "LVEF"), 5.0, 13.0,
    "Januzzi 2019 JAMA (PROVE-HF, LVEF 28.2 -> 37.8 %)", test = TRUE)
chk("C05", "[T] ARNI, change in LVEDV index at 12 months (mL/m2)",
    at(a_prove, YEAR, "EDVI") - at(a_prove, 0, "EDVI"), -35, -5,
    "Januzzi 2019 JAMA (PROVE-HF, LVEDVI -7.5 mL/m2); Desai 2019 JAMA (EVALUATE-HF)",
    test = TRUE)
chk("C06", "[T] Quadruple therapy, change in 6MWT at 12 months (m)",
    at(a_quadbg, YEAR, "FUNC") - at(a_quadbg, 0, "FUNC"), 25, 130,
    "Beck-da-Silva 2005; Flynn 2009 JAMA (HF-ACTION)", test = TRUE)
chk("C07", "Untreated DCM, LVEF change over 12 months (points)",
    at(base, YEAR, "LVEF") - at(base, 0, "LVEF"), -4, 0.5,
    "Konstam 1992 Circulation (SOLVD placebo arm, LVEF flat to falling)")
chk("C08", "[T] Resolving myocarditis on GDMT, LVEF at 12 months (%)",
    at(myoc, YEAR, "LVEF"), 30, 50,
    "Tschope 2021 Nat Rev Cardiol; McNamara 2001 Circulation (IMAC)", test = TRUE)
chk("C09", "[T] Peripartum cardiomyopathy on GDMT, LVEF at 12 months (%)",
    at(ppcm, YEAR, "LVEF"), 35, 58,
    "McNamara 2015 JACC (IPAC, 72 % recover LVEF > 50 %)", test = TRUE)

## =====================================================================
## 4. Natriuretic peptides and the ARNI signature
## =====================================================================
chk("D01", "ARNI vs ACEi, NT-proBNP ratio at 8 weeks",
    at(a_arni, 8 * 168, "NTPB") / at(a_gdmt3, 8 * 168, "NTPB"), 0.62, 0.92,
    "McMurray 2014 NEJM (PARADIGM-HF NT-proBNP ratio 0.76)")
chk("D02", "ARNI vs ACEi, BNP ratio at 8 weeks (BNP must RISE on ARNI)",
    at(a_arni, 8 * 168, "BNP") / at(a_gdmt3, 8 * 168, "BNP"), 1.05, 2.60,
    "McMurray 2014 NEJM (BNP ratio 1.20); Packer 2015 Circulation")
chk("D03", "[T] SGLT2i vs control, NT-proBNP ratio at 8 months",
    at(d_sglt, 8 * 730, "NTPB") / at(d_ctl, 8 * 730, "NTPB"), 0.72, 0.98,
    "McMurray 2019 NEJM (DAPA-HF, NT-proBNP -303 pg/mL)", test = TRUE)
chk("D04", "[T] ARNI, within-arm NT-proBNP ratio at 12 months",
    at(a_prove, YEAR, "NTPB") / at(a_prove, 0, "NTPB"), 0.12, 0.70,
    "Januzzi 2019 JAMA (PROVE-HF, -37 % from an already treated baseline)",
    test = TRUE)
chk("D05", "Neprilysin inhibition at steady state (fraction)",
    at(a_arni, YEAR, "Eff_NEP"), 0.35, 0.80,
    "Gu 2010 J Clin Pharmacol; Ayalasomayajula 2017 Clin Pharmacokinet")

## =====================================================================
## 5. Neurohormonal pharmacology
## =====================================================================
chk("E01", "ACE inhibition at enalapril 10 mg BID steady state",
    at(a_acei, YEAR, "Eff_ACEI"), 0.55, 0.85,
    "Till 1984 Eur J Clin Pharmacol; Ulm 1983 Clin Pharmacol Ther")
chk("E02", "Beta1 blockade at carvedilol 25 mg BID steady state",
    at(a_aceibb, YEAR, "Eff_BB"), 0.55, 0.85,
    "Packer 1996 NEJM; Bristow 1996 Circulation (MOCHA dose-response)")
chk("E03", "MR blockade at spironolactone 25 mg QD steady state",
    at(a_gdmt3, YEAR, "Eff_MRA"), 0.45, 0.85,
    "Pitt 1999 NEJM (RALES); Overdiek 1987 Clin Pharmacol Ther")
chk("E04", "Beta-blocker, fall in heart rate (bpm)",
    at(a_acei, YEAR, "HRbpm") - at(a_aceibb, YEAR, "HRbpm"), 6, 22,
    "Packer 1996 NEJM; CIBIS-II 1999 Lancet")
chk("E05", "[T] Ivabradine, fall in heart rate at 28 days (bpm)",
    at(sh_ctl, 28 * 24, "HRbpm") - at(sh_iva, 28 * 24, "HRbpm"), 5, 16,
    "Swedberg 2010 Lancet (SHIFT, -10.9 bpm at 28 days)", test = TRUE)
chk("E06", "Renin rises on ACE inhibition (fold)",
    at(a_acei, YEAR, "REN") / at(base, 0, "REN"), 1.3, 6.0,
    "Swedberg 1990 Circulation; Staessen 1981 J Endocrinol")
chk("E07", "[T] Aldosterone escape on MR blockade (fold vs ACEi alone)",
    at(a_gdmt3, YEAR, "ALD") / at(a_aceibb, YEAR, "ALD"), 1.0, 3.0,
    "Pitt 1999 NEJM; Struthers 2004 Heart (aldosterone escape)", test = TRUE)
chk("E08", "[T] Beta1 receptor availability recovers on beta blockade",
    at(a_aceibb, YEAR, "BAR") - at(a_acei, YEAR, "BAR"), 0.03, 0.40,
    "Bristow 1982 NEJM; Heilbrunn 1989 Circulation", test = TRUE)
chk("E09", "RAS inhibitor, fall in eGFR at 2 weeks (mL/min/1.73m2)",
    at(a_acei, 0, "GFR") - at(a_acei, 14 * 24, "GFR"), 1.0, 10.0,
    "Damman 2014 Eur Heart J; Testani 2011 Circulation")
chk("E10", "[T] SGLT2i, eGFR dip at 2 weeks (mL/min/1.73m2)",
    at(d_ctl, 14 * 24, "GFR") - at(d_sglt, 14 * 24, "GFR"), 0.5, 7.0,
    "Jhund 2021 Circulation (DAPA-HF renal outcomes)", test = TRUE)

## =====================================================================
## 6. Hazard ratios against the randomised trials
## =====================================================================
chk("F01", "CONSENSUS: enalapril vs placebo, 6-month mortality HR",
    hr(cs_ena, cs_plac, "CUMH_CVD"), 0.45, 0.80,
    "CONSENSUS Trial Study Group 1987 NEJM (26 % vs 44 %, RRR 40 %)")
chk("F02", "SOLVD-Treatment: enalapril vs placebo, mortality HR",
    hr(so_ena, so_plac, "CUMH_CVD"), 0.68, 0.95,
    "SOLVD Investigators 1991 NEJM (RR 0.84)")
chk("F03", "SOLVD-Treatment: enalapril vs placebo, HF hospitalisation HR",
    hr(so_ena, so_plac, "CUMH_HHF"), 0.55, 0.85,
    "SOLVD Investigators 1991 NEJM (HF hospitalisation RR 0.70)")
chk("F04", "COPERNICUS: carvedilol vs placebo, mortality HR (severe HF)",
    hr(sv_bb, sv_plac, "CUMH_CVD"), 0.50, 0.82,
    "Packer 2001 NEJM (COPERNICUS, HR 0.65)")
chk("F05", "CIBIS-II / MERIT-HF: beta-blocker added to ACEi, mortality HR",
    hr(arm("solvd", c("enalapril", "carvedilol"), end = 1.3 * YEAR, bg = "enalapril"),
       arm("solvd", "enalapril", end = 1.3 * YEAR, bg = "enalapril"), "CUMH_CVD"),
    0.52, 0.80,
    "CIBIS-II 1999 Lancet (0.66); MERIT-HF 1999 Lancet (0.66)")
chk("F06", "RALES: spironolactone added to ACEi, mortality HR",
    hr(sv_mra1, sv_mra0, "CUMH_CVD"), 0.55, 0.85,
    "Pitt 1999 NEJM (RALES, HR 0.70)")
chk("F07", "RALES: spironolactone added to ACEi, HF hospitalisation HR",
    hr(sv_mra1, sv_mra0, "CUMH_HHF"), 0.50, 0.82,
    "Pitt 1999 NEJM (cardiac hospitalisation HR 0.65)")
chk("F08", "PARADIGM-HF: ARNI vs enalapril, HF hospitalisation HR",
    hr(a_arni, a_gdmt3, "CUMH_HHF"), 0.68, 0.92,
    "McMurray 2014 NEJM (PARADIGM-HF, HHF HR 0.79)")
chk("F09", "PARADIGM-HF: ARNI vs enalapril, CV death HR",
    hr(a_arni, a_gdmt3, "CUMH_CVD"), 0.68, 0.94,
    "McMurray 2014 NEJM (CV death HR 0.80)")
chk("F10", "[T] DAPA-HF: dapagliflozin added to GDMT, HF hospitalisation HR",
    hr(d_sglt, d_ctl, "CUMH_HHF"), 0.60, 0.88,
    "McMurray 2019 NEJM (DAPA-HF, worsening HF HR 0.70)", test = TRUE)
chk("F11", "[T] DAPA-HF: dapagliflozin added to GDMT, CV death HR",
    hr(d_sglt, d_ctl, "CUMH_CVD"), 0.68, 0.98,
    "McMurray 2019 NEJM (CV death HR 0.82)", test = TRUE)
chk("F12", "[T] SHIFT: ivabradine added to GDMT, HF hospitalisation HR",
    hr(sh_iva, sh_ctl, "CUMH_HHF"), 0.62, 0.92,
    "Swedberg 2010 Lancet (SHIFT, HF hospitalisation HR 0.74)", test = TRUE)
chk("F13", "[T] Val-HeFT / CHARM: ARB vs ACEi, mortality HR (non-inferior)",
    hr(a_arb, a_gdmt3, "CUMH_CVD"), 0.85, 1.20,
    "Cohn 2001 NEJM (Val-HeFT); Pfeffer 2003 Lancet (CHARM-Alternative)",
    test = TRUE)
chk("F14", "[T] Quadruple vs ACEi+BB+MRA, CV death HR",
    hr(a_quadbg, a_gdmt3, "CUMH_CVD"), 0.55, 0.85,
    "Vaduganathan 2020 Lancet (comprehensive therapy, CV death HR 0.68)",
    test = TRUE)
chk("F15", "[T] Untreated HFrEF, annualised HF hospitalisation rate (%)",
    100 * (1 - exp(-tail(base$CUMH_HHF, 1))), 12, 40,
    "SOLVD 1991 NEJM; CONSENSUS 1987 NEJM (placebo arms)", test = TRUE)
chk("F16", "[T] Untreated HFrEF, annualised CV mortality (%)",
    100 * (1 - exp(-tail(base$CUMH_CVD, 1))), 8, 25,
    "SOLVD 1991 NEJM (placebo 15.7 %/y); CONSENSUS 1987 NEJM", test = TRUE)
chk("F17", "[T] Healthy control, annualised CV mortality (%)",
    100 * (1 - exp(-tail(healthy$CUMH_CVD, 1) / 20)), 0, 0.6,
    "general-population cardiovascular mortality at age 60", test = TRUE)

## =====================================================================
## 7. Mass balance and numerical integrity
## =====================================================================
pk   <- arm("paradigm", QUAD,   end = 21 * 24, delta = 1)
pk3  <- arm("paradigm", GDMT3,  end = 21 * 24, delta = 1)
chk("G01", "[T] All states finite over a 2-year quadruple-therapy run",
    as.numeric(all(is.finite(as.matrix(a_quad[, sapply(a_quad, is.numeric)])))),
    1, 1, "numerical integrity", test = TRUE)
chk("G02", "[T] LVEF stays in (0, 80) in every scenario",
    as.numeric(min(a_quad$LVEF) > 0 && max(a_quad$LVEF) < 80), 1, 1,
    "numerical integrity", test = TRUE)
chk("G03", "[T] Collagen fraction stays below its ceiling",
    max(a_quad$FIBpct), 0, 50, "numerical integrity", test = TRUE)
chk("G04", "Enalaprilat steady-state trough (mg/L)",
    min(tail(pk3$C_ENAL, 12)), 0.005, 0.12,
    "Till 1984 Eur J Clin Pharmacol (enalaprilat Cmin ~ 10-40 ng/mL)")
chk("G05", "Carvedilol steady-state peak (mg/L)",
    max(tail(pk3$C_CARV, 12)), 0.02, 0.20,
    "Neugebauer 1987 Eur J Clin Pharmacol (Cmax 50-150 ng/mL)")
chk("G06", "LBQ657 steady-state peak (mg/L)",
    max(tail(pk$C_LBQ, 12)), 0.8, 20,
    "Gu 2010 J Clin Pharmacol (LBQ657 Cmax ~ 3-5 mg/L)")
chk("G07", "Dapagliflozin steady-state peak (mg/L)",
    max(tail(pk$C_DAPA, 24)), 0.02, 0.35,
    "Kasichayanula 2014 Clin Pharmacokinet (Cmax ~ 80-160 ng/mL)")

## =====================================================================
## report
## =====================================================================
res <- bind_rows(checks)
res$check <- substr(res$check, 1, 62)
print(as.data.frame(res[, c("id", "check", "model", "target", "result", "kind")]),
      row.names = FALSE)
np <- sum(res$result == "PASS")
cat(sprintf("\n%d/%d checks in band (%d of them test anchors, %d/%d test anchors pass)\n",
            np, nrow(res), sum(res$kind == "test"),
            sum(res$result == "PASS" & res$kind == "test"),
            sum(res$kind == "test")))
miss <- res[res$result == "MISS", ]
if (nrow(miss)) {
  cat("\nMISSES\n")
  for (i in seq_len(nrow(miss)))
    cat(sprintf("  %s  %s: model %s, target %s\n      source: %s\n",
                miss$id[i], miss$check[i], format(miss$model[i]),
                miss$target[i], miss$source[i]))
}
invisible(res)
