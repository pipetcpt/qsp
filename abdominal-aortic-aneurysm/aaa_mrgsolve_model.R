## ============================================================================
## Abdominal Aortic Aneurysm (AAA) QSP Model — mrgsolve
## ============================================================================
## Version 2.0 (validated rewrite, 2026-12-09). See ../validation.md and
## aaa_validation_report.md for what was changed and why.
##
## Model structure (21 ODE compartments, time unit = HOURS throughout)
##   PK  (11): doxycycline 2-cmt + aortic wall (DGUT DCENT DPER DWALL)
##             simvastatin acid 1-cmt (SGUT SCENT)
##             propranolol 1-cmt     (BGUT BCENT)
##             telmisartan 2-cmt     (TGUT TCENT TPER)
##   PD  (10): wall macrophage index MAC, ROS, active MMP-9, active MMP-2,
##             VSMC density, elastin (fraction of normal aorta), load-bearing
##             collagen, intraluminal thrombus thickness ILT (mm),
##             maximal diameter DIAM (mm), cumulative rupture hazard CUMH
##
## Core idea
##   The wall dilates when the haemodynamic LOAD it carries exceeds its
##   load-bearing CAPACITY.  LOAD follows Laplace (SBP x radius) with a small
##   pulsatile (heart-rate / dP/dt) term; CAPACITY is dominated by collagen,
##   because in an established human AAA most medial elastin is already gone
##   (ELAST0 = 0.30 of normal).  Inflammation (MAC, ROS, MMPs) acts on
##   CAPACITY through collagen turnover and residual elastolysis.
##   Growth law:  dD/dt = G40 * (D/40)^PD * (LOAD/CAP)^NL  [+ covariates]
##   (G40 = 2.27 mm/y and NL = 0.84 were fitted by least squares to the RESCAN
##   growth rates at 30 and 50 mm with PD = 0.)
##
##   Disease states are normalised so that a reference AAA (D = 40 mm,
##   SBP = 140 mmHg, ILT 7.5 mm, no drug) sits at MAC = ROS = MMP9 = MMP2 =
##   VSMC = COLL = 1.  Fast states are initialised at their quasi-steady
##   values for the patient's own D0/SBP0, so there is no start-up transient.
##
## Calibration targets (all checked by running this file; see report)
##   - Natural history growth vs diameter  (RESCAN; Bown 2013 JAMA,
##     PMID 23443444): ~1.3 mm/y at 30 mm, ~3.6 mm/y at 50 mm,
##     +0.59 mm/y per 0.5 cm; mean 2.21 mm/y (Sweeting 2012, PMID 22389113)
##   - Smoking +0.35 mm/y, diabetes -0.51 mm/y growth; rupture ~4x in women,
##     ~2x in current smokers (Sweeting 2012)
##   - Rupture hazard x1.91 per +0.5 cm (RESCAN); ~0.6 %/y at 50 mm (men)
##   - Doxycycline 100 mg BID x 2 y, D0 43 mm: no effect on growth
##     (N-TA3CT; Baxter 2020 JAMA, PMID 32453369: 3.6 vs 3.6 mm / 2 y)
##   - Doxycycline 100 mg QD x 18 mo: no reduction (PHAST; Meijer 2013,
##     PMID 24490266: 4.1 vs 3.3 mm)
##   - Propranolol: 2.2 vs 2.6 mm/y, NS (PAT 2002, PMID 11802135)
##   - Telmisartan 40 mg: SBP -8.9 mmHg, growth 1.68 vs 1.78 mm/y, NS
##     (TEDY; Golledge 2020 JAMA Cardiol, PMID 32845283)
##   - Statins: no significant growth effect in meta-analysis
##     (Twine 2011 Br J Surg, PMID 21254006: SMD -0.14 mm/y, P = 0.16)
##   - Doxycycline aortic-wall anti-inflammatory effect: wall neutrophils
##     -72 % (Lindeman 2009 Circulation, PMID 19364980)
## ============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
})

aaa_code <- '
$PARAM @annotated
// ── Doxycycline PK (Agwuh 2006 JAC; t1/2 ~ 18-22 h, Vss ~ 0.75-1.6 L/kg) ──
KA_D   : 1.00  : Doxycycline absorption rate (1/h; Tmax ~ 2-3 h)
F_D    : 0.93  : Oral bioavailability
CL_D   : 3.30  : Clearance (L/h)
VC_D   : 50.0  : Central volume (L)
Q_D    : 20.0  : Inter-compartmental clearance (L/h)
VP_D   : 50.0  : Peripheral volume (L)   (Vss 100 L -> t1/2 ~ 21 h)
KW_D   : 0.10  : Plasma-to-aortic-wall equilibration rate (1/h)
KPW_D  : 1.00  : Aortic wall : plasma partition (Prall 2002 J Vasc Surg)

// ── Simvastatin acid PK (active species; Cmax ~ 2-5 ng/mL after 40 mg) ──
KA_S   : 0.80  : Absorption rate (1/h)
F_S    : 0.025 : Systemic availability of simvastatin acid
CL_S   : 60.0  : Clearance (L/h)
V_S    : 150.0 : Volume (L)

// ── Propranolol PK (F ~ 0.26, t1/2 ~ 4 h, V ~ 4 L/kg) ──
KA_B   : 1.00  : Absorption rate (1/h)
F_B    : 0.26  : Bioavailability (high first-pass)
CL_B   : 48.0  : Clearance (L/h)
V_B    : 280.0 : Volume (L)

// ── Telmisartan PK (F ~ 0.42, CL > 800 mL/min, Vss ~ 500 L, t1/2 ~ 24 h) ──
KA_T   : 1.50  : Absorption rate (1/h)
F_T    : 0.42  : Bioavailability (40 mg)
CL_T   : 48.0  : Clearance (L/h)
VC_T   : 200.0 : Central volume (L)
Q_T    : 30.0  : Inter-compartmental clearance (L/h)
VP_T   : 300.0 : Peripheral volume (L)

// ── Drug pharmacodynamics (concentrations in ng/mL) ──
IMAX_D9 : 0.80  : Doxycycline max inhibition of MMP activity
IC50_D9 : 10000 : Doxycycline IC50 for MMP-9/-2 activity (ng/mL; ~20 uM)
IMAX_DN : 0.72  : Doxycycline max suppression of ILT/neutrophil protease source (Lindeman 2009: -72 %)
IC50_DN : 1000  : Doxycycline IC50 for neutrophil suppression (ng/mL)
IMAX_SI : 0.15  : Statin max suppression of macrophage (NF-kB) activation
IC50_SI : 1.0   : Statin IC50 (ng/mL simvastatin acid)
IMAX_SR : 0.25  : Statin max suppression of NADPH-oxidase ROS
IMAX_BS : 0.07  : Propranolol max fractional SBP reduction
IMAX_BH : 0.25  : Propranolol max fractional heart-rate reduction
IC50_B  : 10.0  : Propranolol IC50 for beta-blockade (ng/mL)
IMAX_TS : 0.075 : Telmisartan max fractional SBP reduction
IC50_TS : 2.0   : Telmisartan IC50 for BP (ng/mL)
IMAX_TI : 0.05  : Telmisartan max suppression of AT1-driven wall inflammation

// ── Patient ──
D0      : 40.0  : Baseline maximal diameter (mm)
SBP0    : 140.0 : Baseline systolic BP (mmHg)
HR0     : 72.0  : Baseline heart rate (bpm)
ELAST0  : 0.30  : Residual medial elastin (fraction of normal aorta)
SMOKER  : 0     : Current smoker (0/1)
DIABETES: 0     : Diabetes mellitus (0/1)
FEMALE  : 0     : Female sex (0/1)

// ── Disease dynamics (rates per DAY; converted to per hour in $ODE) ──
K_MAC   : 0.10  : Macrophage index turnover (1/d)
K_ROS   : 0.50  : ROS turnover (1/d)
K_MMP9  : 1.00  : Active MMP-9 turnover (1/d)
K_MMP2  : 0.50  : Active MMP-2 turnover (1/d)
K_VSMC  : 0.01  : VSMC density relaxation (1/d)
K_COLL  : 0.01  : Collagen turnover (1/d; t1/2 ~ 70 d in remodelling wall)
K_EL    : 0.0001: Elastolysis rate at reference inflammation (1/d; ~3.6 %/y)
K_ILT   : 0.01  : ILT thickness relaxation (1/d)
ILT_REF : 7.5   : Reference ILT thickness at 40 mm (mm)
W_ELAST : 0.15  : Elastin share of load-bearing capacity
HR_EXP  : 0.30  : Exponent of pulsatile (HR, dP/dt) load term

// ── Growth law (calibrated to RESCAN; see header) ──
G40     : 2.27  : Growth at reference AAA (mm/y)
PD      : 0.00  : Extra diameter exponent of growth law (D-dependence enters via LOAD/CAP)
NL      : 0.84  : Exponent on LOAD/CAPACITY ratio
G_SMK   : 0.35  : Added growth in current smokers (mm/y; Sweeting 2012)
G_DM    : -0.51 : Added growth in diabetes (mm/y; Sweeting 2012)

// ── Rupture hazard ──
H50     : 0.006 : Annual rupture hazard at 50 mm, men, non-smoker (1/y)
HR_05   : 1.91  : Hazard ratio per +5 mm (RESCAN)
HR_FEM  : 4.0   : Hazard ratio, women (Sweeting 2012: almost fourfold)
HR_SMK  : 2.0   : Hazard ratio, current smokers (Sweeting 2012: doubled)

$CMT @annotated
DGUT  : Doxycycline gut (mg)
DCENT : Doxycycline central (mg)
DPER  : Doxycycline peripheral (mg)
DWALL : Doxycycline aortic wall concentration (mg/L)
SGUT  : Simvastatin gut (mg)
SCENT : Simvastatin acid central (mg)
BGUT  : Propranolol gut (mg)
BCENT : Propranolol central (mg)
TGUT  : Telmisartan gut (mg)
TCENT : Telmisartan central (mg)
TPER  : Telmisartan peripheral (mg)
MAC   : Wall macrophage activation index (ref = 1)
ROS   : Wall ROS index (ref = 1)
MMP9  : Active MMP-9 index (ref = 1)
MMP2  : Active MMP-2 index (ref = 1)
VSMC  : Medial VSMC density index (ref = 1)
ELAST : Medial elastin (fraction of normal aorta)
COLL  : Load-bearing collagen index (ref = 1)
ILT   : Intraluminal thrombus thickness (mm)
DIAM  : Maximal aortic diameter (mm)
CUMH  : Cumulative rupture hazard (dimensionless)

$MAIN
// Quasi-steady initial conditions for the patient (no drug on board)
double ilt_ss0 = 0.5 * (D0 - 25.0);
if (ilt_ss0 < 0.0) ilt_ss0 = 0.0;
double load0  = (SBP0 / 140.0) * (D0 / 40.0);
double mac0   = sqrt(load0) * (0.7 + 0.3 * ilt_ss0 / ILT_REF);
double ros0   = mac0;
double vsmc0  = 1.5 / (1.0 + 0.5 * mac0 * ros0);
double mmp9i  = (0.7 * mac0 + 0.3 * ilt_ss0 / ILT_REF) * (0.8 + 0.2 * ros0);
double mmp2i  = 0.6 * vsmc0 + 0.4 * mac0;
double deg0   = 0.15 * mmp9i + 0.10 * mmp2i + 0.75 * mac0;
double coll0  = (0.5 * vsmc0 + 0.5) / deg0;

MAC_0   = mac0;
ROS_0   = ros0;
MMP9_0  = mmp9i;
MMP2_0  = mmp2i;
VSMC_0  = vsmc0;
ELAST_0 = ELAST0;
COLL_0  = coll0;
ILT_0   = ilt_ss0;
DIAM_0  = D0;
CUMH_0  = 0.0;

$ODE
double PER_DAY = 1.0 / 24.0;     // day-1 -> h-1
double PER_YR  = 1.0 / 8760.0;   // y-1   -> h-1

// ---------- PK ----------
dxdt_DGUT  = -KA_D * DGUT;
dxdt_DCENT =  KA_D * F_D * DGUT - (CL_D + Q_D) / VC_D * DCENT + Q_D / VP_D * DPER;
dxdt_DPER  =  Q_D / VC_D * DCENT - Q_D / VP_D * DPER;
double CP_D = DCENT / VC_D * 1000.0;               // ng/mL
dxdt_DWALL =  KW_D * (KPW_D * DCENT / VC_D - DWALL);
double CW_D = DWALL * 1000.0;                       // ng/mL (wall)

dxdt_SGUT  = -KA_S * SGUT;
dxdt_SCENT =  KA_S * F_S * SGUT - CL_S / V_S * SCENT;
double CP_S = SCENT / V_S * 1000.0;

dxdt_BGUT  = -KA_B * BGUT;
dxdt_BCENT =  KA_B * F_B * BGUT - CL_B / V_B * BCENT;
double CP_B = BCENT / V_B * 1000.0;

dxdt_TGUT  = -KA_T * TGUT;
dxdt_TCENT =  KA_T * F_T * TGUT - (CL_T + Q_T) / VC_T * TCENT + Q_T / VP_T * TPER;
dxdt_TPER  =  Q_T / VC_T * TCENT - Q_T / VP_T * TPER;
double CP_T = TCENT / VC_T * 1000.0;

// ---------- Drug effects ----------
double I_D9 = IMAX_D9 * CW_D / (IC50_D9 + CW_D);
double I_DN = IMAX_DN * CW_D / (IC50_DN + CW_D);
double I_SI = IMAX_SI * CP_S / (IC50_SI + CP_S);
double I_SR = IMAX_SR * CP_S / (IC50_SI + CP_S);
double E_BS = IMAX_BS * CP_B / (IC50_B + CP_B);
double E_BH = IMAX_BH * CP_B / (IC50_B + CP_B);
double E_TS = IMAX_TS * CP_T / (IC50_TS + CP_T);
double I_TI = IMAX_TI * CP_T / (IC50_TS + CP_T);

// ---------- Haemodynamics ----------
double SBP  = SBP0 * (1.0 - E_BS - E_TS);
double HR   = HR0  * (1.0 - E_BH);
double LOAD = (SBP / 140.0) * (DIAM / 40.0) * pow(HR / HR0, HR_EXP);

// ---------- Inflammation ----------
double ILTn  = ILT / ILT_REF;
double SMAC  = sqrt(LOAD) * (0.7 + 0.3 * ILTn) * (1.0 - I_SI) * (1.0 - I_TI);
dxdt_MAC  = K_MAC * PER_DAY * (SMAC - MAC);
dxdt_ROS  = K_ROS * PER_DAY * (MAC * (1.0 - I_SR) - ROS);

// MMP-9: macrophage source + ILT/neutrophil source; doxycycline lowers the
// neutrophil source (Lindeman 2009) and directly inhibits activity
double P9 = (0.7 * MAC + 0.3 * ILTn * (1.0 - I_DN)) * (0.8 + 0.2 * ROS);
dxdt_MMP9 = K_MMP9 * PER_DAY * (P9 * (1.0 - I_D9) - MMP9);
dxdt_MMP2 = K_MMP2 * PER_DAY * ((0.6 * VSMC + 0.4 * MAC) * (1.0 - I_D9) - MMP2);

// ---------- Wall structure ----------
dxdt_VSMC = K_VSMC * PER_DAY * (1.5 / (1.0 + 0.5 * MAC * ROS) - VSMC);
// collagenolysis: MMP-9 and MMP-2 carry only a minority share; most of the
// collagenolytic burden is macrophage-derived MMP-1/-8/-12/-13 and cathepsins
// (Sukhova 2006) that doxycycline at clinical exposure barely touches
double DEG  = 0.15 * MMP9 + 0.10 * MMP2 + 0.75 * MAC;
dxdt_COLL = K_COLL * PER_DAY * ((0.5 * VSMC + 0.5) - DEG * COLL);
// elastolysis (MMP-12 from macrophages, MMP-9, MMP-2); adult elastin is not replaced
double EDEG = 0.35 * MMP9 + 0.15 * MMP2 + 0.5 * MAC;
dxdt_ELAST = -K_EL * PER_DAY * EDEG * ELAST;

double CAP = (1.0 - W_ELAST) * COLL + W_ELAST * ELAST / 0.30;

// ---------- Thrombus ----------
double ILT_SS = 0.5 * (DIAM - 25.0);
if (ILT_SS < 0.0) ILT_SS = 0.0;
dxdt_ILT = K_ILT * PER_DAY * (ILT_SS - ILT);

// ---------- Diameter (mm/y) ----------
double GROW = G40 * pow(DIAM / 40.0, PD) * pow(LOAD / CAP, NL)
              + G_SMK * SMOKER + G_DM * DIABETES;
if (GROW < 0.0) GROW = 0.0;
dxdt_DIAM = GROW * PER_YR;

// ---------- Rupture hazard (1/y) ----------
double HAZ = H50 * pow(HR_05, (DIAM - 50.0) / 5.0) *
             (FEMALE > 0.5 ? HR_FEM : 1.0) * (SMOKER > 0.5 ? HR_SMK : 1.0);
dxdt_CUMH = HAZ * PER_YR;

$TABLE
double P_RUPT = 1.0 - exp(-CUMH);
double GROWTH_MMY = GROW;
double HAZ_PCT_Y  = HAZ * 100.0;

$CAPTURE CP_D CW_D CP_S CP_B CP_T SBP HR LOAD CAP DEG GROWTH_MMY HAZ_PCT_Y P_RUPT
'

## Compile once; the Shiny app sources this file with AAA_SOURCE_ONLY = TRUE
aaa_mod <- mcode("aaa_qsp_v2", aaa_code, quiet = TRUE)

## ── Dosing helpers (time in hours) ──────────────────────────────────────────
aaa_regimen <- function(drug = c("doxy", "statin", "propranolol", "telmisartan"),
                        dose, ii, years) {
  drug <- match.arg(drug)
  cmt  <- c(doxy = "DGUT", statin = "SGUT", propranolol = "BGUT", telmisartan = "TGUT")[[drug]]
  n    <- floor(years * 8760 / ii)
  ev(cmt = cmt, amt = dose, ii = ii, addl = n - 1, time = 0)
}

## Scenario table used by both this script and the Shiny app
aaa_scenarios <- list(
  "1 Natural history"                 = list(),
  "2 Doxycycline 100 mg BID (N-TA3CT)" = list(c("doxy", 100, 12)),
  "3 Doxycycline 100 mg QD (PHAST)"   = list(c("doxy", 100, 24)),
  "4 Propranolol 40 mg TID (PAT)"     = list(c("propranolol", 40, 8)),
  "5 Simvastatin 40 mg QD"            = list(c("statin", 40, 24)),
  "6 Telmisartan 40 mg QD (TEDY)"     = list(c("telmisartan", 40, 24)),
  "7 Statin + telmisartan"            = list(c("statin", 40, 24), c("telmisartan", 40, 24)),
  "8 Doxy + statin + propranolol"     = list(c("doxy", 100, 12), c("statin", 40, 24),
                                             c("propranolol", 40, 8))
)

aaa_simulate <- function(mod = aaa_mod, regimens = list(), years = 2,
                         delta = 24, ...) {
  m <- if (length(list(...))) param(mod, ...) else mod   # param(mod) alone returns the parameter list
  end <- years * 8760
  if (length(regimens) == 0) {
    out <- mrgsim(m, end = end, delta = delta)
  } else {
    evs <- lapply(regimens, function(r)
      aaa_regimen(r[[1]], as.numeric(r[[2]]), as.numeric(r[[3]]), years))
    out <- mrgsim(m, events = do.call(c, evs), end = end, delta = delta)
  }
  as.data.frame(out) %>% mutate(year = time / 8760)
}

## ============================================================================
## Run scenarios, calibration checks and plots (skipped when sourced by Shiny)
## ============================================================================
if (!exists("AAA_SOURCE_ONLY") || !isTRUE(AAA_SOURCE_ONLY)) {

  ## -- 0. Baseline steady state: freeze diameter growth (G40 = 0, no
  ##       covariates) and confirm every fast state stays at its initial value
  ss <- aaa_simulate(years = 1, D0 = 45, G40 = 0)
  st <- c("MAC", "ROS", "MMP9", "MMP2", "VSMC", "COLL", "ILT", "DIAM")
  drift <- sapply(st, function(v) max(abs(ss[[v]] - ss[[v]][1])) / ss[[v]][1])
  cat("\n== Baseline steady-state check (max relative drift over 1 y, G40 = 0) ==\n")
  print(signif(drift, 3))
  cat("Elastin 1-y loss at reference inflammation (%):",
      round(100 * (1 - tail(ss$ELAST, 1) / ss$ELAST[1]), 2), "\n")

  ## -- 1. Calibration: natural-history growth vs diameter (RESCAN) ----------
  cal <- do.call(rbind, lapply(c(30, 35, 40, 45, 50), function(d) {
    s <- aaa_simulate(years = 0.25, D0 = d)
    data.frame(D0 = d, growth_mm_y = round(s$GROWTH_MMY[1], 2),
               rupture_pct_y = round(s$HAZ_PCT_Y[1], 3))
  }))
  cal$RESCAN_mm_y <- c(1.28, NA, NA, NA, 3.61)
  cat("\n== Natural-history growth and rupture hazard vs diameter ==\n"); print(cal)

  ## -- 2. Trial replays ------------------------------------------------------
  trial <- function(label, regimens, years, D0, obs) {
    pl <- aaa_simulate(years = years, D0 = D0)
    tr <- aaa_simulate(regimens = regimens, years = years, D0 = D0)
    data.frame(trial = label, D0 = D0, years = years,
               placebo_mm = round(tail(pl$DIAM, 1) - D0, 2),
               drug_mm    = round(tail(tr$DIAM, 1) - D0, 2),
               observed   = obs)
  }
  trials <- rbind(
    trial("N-TA3CT doxy 100 BID", list(c("doxy", 100, 12)), 2, 43,
          "3.6 vs 3.6 mm (P=0.93)"),
    trial("PHAST doxy 100 QD", list(c("doxy", 100, 24)), 1.5, 43,
          "placebo 3.3 vs doxy 4.1 mm"),
    trial("PAT propranolol", list(c("propranolol", 40, 8)), 2.5, 38,
          "2.6 vs 2.2 mm/y (NS)"),
    trial("TEDY telmisartan 40", list(c("telmisartan", 40, 24)), 2, 40,
          "1.78 vs 1.68 mm/y (NS)"),
    trial("Simvastatin 40 (obs.)", list(c("statin", 40, 24)), 2, 40,
          "SMD -0.14 mm/y, P=0.16")
  )
  cat("\n== Trial replays (diameter change, mm) ==\n"); print(trials)

  ## -- 3. Eight scenarios, 3 years from 45 mm --------------------------------
  sims <- bind_rows(lapply(names(aaa_scenarios), function(nm)
    aaa_simulate(regimens = aaa_scenarios[[nm]], years = 3, D0 = 45) %>%
      mutate(scenario = nm)))
  summ <- sims %>% group_by(scenario) %>%
    summarise(D_3y = round(last(DIAM), 1),
              t55_y = if (any(DIAM >= 55)) round(min(year[DIAM >= 55]), 2) else NA_real_,
              SBP_end = round(last(SBP), 1),
              MMP9_end = round(last(MMP9), 2),
              Prupt_3y_pct = round(100 * last(P_RUPT), 2), .groups = "drop")
  cat("\n== Scenario summary (D0 = 45 mm, 3 years) ==\n"); print(summ)

  ## -- 4. PK sanity checks ----------------------------------------------------
  pk <- aaa_simulate(regimens = list(c("doxy", 100, 12), c("statin", 40, 24),
                                     c("propranolol", 40, 8), c("telmisartan", 40, 24)),
                     years = 14 / 365, delta = 0.25)
  last_day <- subset(pk, time >= 13 * 24)
  cat("\n== Steady-state PK (day 14) ==\n")
  print(data.frame(
    drug = c("doxycycline (ng/mL)", "simvastatin acid (ng/mL)",
             "propranolol (ng/mL)", "telmisartan (ng/mL)"),
    Cmax = round(c(max(last_day$CP_D), max(last_day$CP_S), max(last_day$CP_B), max(last_day$CP_T)), 1),
    Cmin = round(c(min(last_day$CP_D), min(last_day$CP_S), min(last_day$CP_B), min(last_day$CP_T)), 1)))

  ## -- 5. Plots ----------------------------------------------------------------
  p1 <- ggplot(sims, aes(year, DIAM, colour = scenario)) + geom_line(linewidth = 0.9) +
    geom_hline(yintercept = 55, linetype = 2, colour = "red") +
    labs(x = "Years", y = "Maximal diameter (mm)",
         title = "AAA growth under eight scenarios (D0 = 45 mm)") + theme_bw()
  p2 <- ggplot(sims, aes(year, 100 * P_RUPT, colour = scenario)) + geom_line(linewidth = 0.9) +
    labs(x = "Years", y = "Cumulative rupture probability (%)") + theme_bw()
  print(p1); print(p2)
}
