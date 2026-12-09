# =====================================================================
# Achondroplasia (ACH) — mrgsolve QSP model, version 2
#
#   v1 : Claude Code Routine, 2026-07-01
#   v2 : rewritten during validation, 2026-12-09 (see acdp_validation_report.md)
#
#   Time unit : HOURS throughout (doses, PK, PD and growth). Age in years
#               is derived as AGE0 + SOLVERTIME / 8766.
#
#   Mechanism : FGFR3 G380R (constitutive kinase) -> RAF1-MEK-ERK (pERK)
#               excess in growth-plate chondrocytes -> fewer proliferating
#               and hypertrophic chondrocytes -> growth-velocity deficit.
#               CNP-NPR-B-cGMP-PKGII inhibits RAF1 (vosoritide,
#               navepegritide); infigratinib inhibits the FGFR3 kinase.
#               Growth hormone acts through IGF-1, outside the FGFR3 axis,
#               with desensitisation (effect wanes after year 1).
#
#   Growth    : AGV = HSCALE * AGV_ACH(age)                untreated ACH
#                   + GAIN(age) * (1 - DHYP)                FGFR3-pathway rescue
#                   + GH contribution                        IGF-1 axis
#               AGV_ACH(age) was fitted to achondroplasia growth references
#               (birth 47 cm, ~65 cm at 1 y, ~90 cm at 5 y, ~105 cm at 8.7 y,
#               adult ~127.5 cm, sex-averaged) and to placebo-arm AGVs (ApproaCH 4.41 cm/y at
#               mean 6 y; vosoritide phase 3 3.94 cm/y at ~8.7 y).
#               GAIN(age) is the largest velocity increment that full
#               removal of the excess pERK can add; it rises with age (Hill
#               in age) because the same CNP rescue gave +0.92 cm/y in
#               infants, +1.49 cm/y at 6 y and +1.57 cm/y at 8-9 y.
#
#   Compartments (21):
#     PK  VOS_SC VOS_C | TC_SC TC_P CNP_F | INF_GUT INF_C | GH_SC GH_C
#     PD  IGF1 GHDES PKG PERK DPROL DHYP UCGMP MAP PHOS
#     Clinical  HT SH FMD
#
#   Calibration targets and results are printed by running this file:
#       Rscript acdp_mrgsolve_model.R
#   Sourcing it from another script after setting ACDP_NO_RUN <- TRUE
#   (as the Shiny app does) defines the model and helpers only.
# =====================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

acdp_code <- '
$PROB Achondroplasia QSP model v2 (hours)

$PARAM @annotated
// ---------- Patient ----------
AGE0    : 8.0    : Age at time zero (y)
WT      : 22     : Body weight (kg)
HSCALE  : 1.0    : Individual multiplier on untreated ACH growth velocity (-)
GIND    : 1.0    : Individual multiplier on FGFR3-rescue growth gain (-)

// ---------- Untreated ACH growth velocity, cm/y (fitted, see header) ----------
AG_C    : 1.279  : Constant term (cm/y)
AG_A1   : 22.52  : Infant term amplitude (cm/y)
AG_T1   : 0.8851 : Infant term time constant (y)
AG_A2   : 3.699  : Childhood term amplitude (cm/y)
AG_T2   : 25.99  : Childhood term time constant (y)
AG_CL   : 14.8   : Age at 50 % growth-plate closure (y)
AG_CW   : 0.8    : Width of closure sigmoid (y)
LEGNAT  : 0.40   : Fraction of untreated ACH growth that is leg length (-)
LEGRES  : 0.55   : Fraction of rescued (drug) growth that is leg length (-)

// ---------- FGFR3-pathway rescue gain ----------
GMAX    : 1.90   : Max AGV increment at full pERK normalisation, older child (cm/y)
GA50    : 2.26   : Age at half-maximal gain (y)
GHILL   : 2.6    : Hill exponent of gain vs age (-)

// ---------- Vosoritide (Chan 2022: CL/F, t1/2 27.9 min, Tmax 15 min) ----------
VOS_KA  : 8.4    : SC absorption rate (1/h)
VOS_CL  : 3.26   : CL/F (L/h/kg), from AUC 276 ng.min/mL at 15 ug/kg
VOS_V   : 2.19   : V/F (L/kg)

// ---------- Navepegritide (TransCon CNP), CNP-38 equivalents ----------
TC_KA   : 0.029  : Absorption of PEG-prodrug from SC depot (1/h; t1/2 24 h)
TC_KREL : 0.0069 : CNP release from circulating prodrug (1/h; t1/2 100 h)
TC_FREL : 0.35   : Fraction of prodrug that releases active CNP (-; calibrated)

// ---------- Infigratinib (adult CL/F 33.1 L/h, V/F 1600 L, scaled by weight) ----------
INF_KA  : 0.30   : Oral absorption rate (1/h)
INF_CL  : 33.1   : CL/F at 70 kg (L/h), allometric exponent 0.75
INF_V   : 1600   : V/F at 70 kg (L), exponent 1
INF_IC50: 5.0    : Total plasma conc. for 50 % growth-plate FGFR3 inhibition (ng/mL)
INF_H   : 2.5    : Hill exponent (-)
F1_IC50 : 60     : Total plasma conc. for 50 % FGFR1 (phosphate) inhibition (ng/mL)

// ---------- Growth hormone (somatropin SC) ----------
GH_KA   : 0.25   : SC absorption (1/h)
GH_CL   : 0.14   : CL/F (L/h/kg)
GH_V    : 0.07   : V/F (L/kg)
GH_EC50 : 10     : GH conc for half-max IGF-1 drive (ng/mL)
IGF_MAX : 1.0    : Max fractional IGF-1 rise (-)
IGF_K   : 0.05   : IGF-1 turnover (1/h)
GH_GMAX : 12.3   : AGV increment at IGF-1 doubling without desensitisation (cm/y; fitted)
DES_MAX : 0.985  : Max desensitisation (-; fitted)
DES_K   : 0.00013: Desensitisation rate (1/h; t1/2 ~220 d; fitted)
DES_50  : 0.01   : IGF-1 rise for half-max desensitisation (-)

// ---------- CNP-NPR-B-cGMP-PKGII ----------
NPRB_EC50 : 1.5  : CNP conc for half-max NPR-B activation (ng/mL; Chan 2022 Cmax-AGV EC50)
PKG_K   : 0.064  : PKGII/cGMP signal turnover (1/h; t1/2 11 h; fitted)
PKG_IMAX: 1.0    : Max inhibition of RAF1->ERK flux by PKGII (-)
PKG_50  : 0.020  : PKG signal for half-max inhibition (-; fitted)
PKG_H   : 3.9    : Hill exponent (-; fitted to the 2.5-30 ug/kg dose response)

// ---------- pERK and growth plate ----------
PERK_N  : 0.40   : pERK with normal FGFR3 (fraction of untreated ACH level)
ERK_K   : 1.0    : pERK turnover (1/h)
PROL_K  : 0.00413: Proliferative-zone deficit turnover (1/h; t1/2 7 d)
HYP_K   : 0.00206: Hypertrophic-zone deficit turnover (1/h; t1/2 14 d)

// ---------- Biomarkers / safety ----------
UC0     : 400    : Baseline urinary cGMP/creatinine (pmol/mg; assumed)
UC_EMAX : 18160  : Max rise in urinary cGMP/Cr (pmol/mg; Chan 2022 phase 3)
UC_EC50 : 5.02   : CNP conc for half-max urinary cGMP (ng/mL)
UC_H    : 2.04   : Hill (-)
UC_K    : 4.0    : Urinary cGMP appearance rate (1/h)
MAP0    : 75     : Baseline mean arterial pressure (mmHg)
MAP_DROP: 10     : Max CNP-induced MAP fall (mmHg; assumed)
MAP_EC50: 5.0    : CNP conc for half-max MAP fall (ng/mL; assumed)
MAP_K   : 2.0    : MAP recovery rate (1/h)
PHOS0   : 5.0    : Baseline serum phosphate in children (mg/dL)
PHOS_MAX: 2.0    : Max phosphate rise with complete FGFR1 block (mg/dL)
PHOS_K  : 0.02   : Phosphate equilibration (1/h)

// ---------- Foramen magnum (illustrative, not calibrated) ----------
FM_NB   : 15     : ACH transverse FM diameter at birth (mm)
FM_GN   : 12     : Postnatal FM growth with normal synchondroses (mm)
FM_T    : 1.5    : Time constant of FM growth (y)
FM_ACH  : 0.45   : Fraction of normal FM growth achieved in untreated ACH (-)

$CMT @annotated
VOS_SC  : Vosoritide SC depot (ug)
VOS_C   : Vosoritide central (ug)
TC_SC   : Navepegritide SC depot (ug CNP)
TC_P    : Circulating navepegritide prodrug (ug CNP)
CNP_F   : Free CNP-38 released from prodrug (ug)
INF_GUT : Infigratinib gut (mg)
INF_C   : Infigratinib central (mg)
GH_SC   : Somatropin SC depot (mg)
GH_C    : Somatropin central (mg)
IGF1    : IGF-1 relative to baseline (-)
GHDES   : GH/IGF-1 growth-response desensitisation (-)
PKG     : cGMP-PKGII signal (fraction of max NPR-B activation)
PERK    : Growth-plate pERK (1 = untreated ACH)
DPROL   : Proliferative-zone deficit (1 = untreated ACH, 0 = normal)
DHYP    : Hypertrophic-zone deficit (1 = untreated ACH, 0 = normal)
UCGMP   : Urinary cGMP/creatinine (pmol/mg)
MAP     : Mean arterial pressure (mmHg)
PHOS    : Serum phosphate (mg/dL)
HT      : Standing height (cm)
SH      : Sitting height (cm)
FMD     : Foramen magnum transverse diameter (mm)

$MAIN
// Steady-state initial values (the caller supplies HT, SH, FMD for AGE0)
IGF1_0  = 1.0;
PERK_0  = 1.0;
DPROL_0 = 1.0;
DHYP_0  = 1.0;
UCGMP_0 = UC0;
MAP_0   = MAP0;
PHOS_0  = PHOS0;

double VV   = VOS_V * WT;
double CLV  = VOS_CL * WT;
double CLI  = INF_CL * pow(WT / 70.0, 0.75);
double VI   = INF_V * (WT / 70.0);
double VGH  = GH_V * WT;
double CLGH = GH_CL * WT;

$ODE
double AGE = AGE0 + SOLVERTIME / 8766.0;
double CLOS = 1.0 / (1.0 + exp((AGE - AG_CL) / AG_CW));

// ---- PK ----
dxdt_VOS_SC  = -VOS_KA * VOS_SC;
dxdt_VOS_C   =  VOS_KA * VOS_SC - CLV / VV * VOS_C;
dxdt_TC_SC   = -TC_KA * TC_SC;
dxdt_TC_P    =  TC_KA * TC_SC - TC_KREL * TC_P;
dxdt_CNP_F   =  TC_FREL * TC_KREL * TC_P - CLV / VV * CNP_F;
dxdt_INF_GUT = -INF_KA * INF_GUT;
dxdt_INF_C   =  INF_KA * INF_GUT - CLI / VI * INF_C;
dxdt_GH_SC   = -GH_KA * GH_SC;
dxdt_GH_C    =  GH_KA * GH_SC - CLGH / VGH * GH_C;

double CNP  = (VOS_C + CNP_F) / VV;          // ng/mL (ug/L)
double CINF = 1000.0 * INF_C / VI;           // ng/mL
double CGH  = 1000.0 * GH_C / VGH;           // ng/mL
if (CNP < 0) CNP = 0;                         // guard tiny negative solver values
if (CINF < 0) CINF = 0;
if (CGH < 0) CGH = 0;

// ---- CNP -> NPR-B -> cGMP/PKGII ----
double ANPRB = CNP / (NPRB_EC50 + CNP);
dxdt_PKG = PKG_K * (ANPRB - PKG);
double PKGp = pow(PKG > 0 ? PKG : 0.0, PKG_H);
double IPKG = PKG_IMAX * PKGp / (pow(PKG_50, PKG_H) + PKGp);

// ---- FGFR3 kinase inhibition (infigratinib) ----
double CIh  = pow(CINF, INF_H);
double IINF = CIh / (pow(INF_IC50, INF_H) + CIh);

// ---- pERK and growth plate ----
double PERK_T = PERK_N + (1.0 - PERK_N) * (1.0 - IINF) * (1.0 - IPKG);
dxdt_PERK  = ERK_K * (PERK_T - PERK);
double RESC = (1.0 - PERK) / (1.0 - PERK_N);
dxdt_DPROL = PROL_K * ((1.0 - RESC) - DPROL);
dxdt_DHYP  = HYP_K * (DPROL - DHYP);

// ---- GH / IGF-1 ----
dxdt_IGF1  = IGF_K * (1.0 + IGF_MAX * CGH / (GH_EC50 + CGH) - IGF1);
double IGFX = (IGF1 - 1.0) / IGF_MAX;
dxdt_GHDES = DES_K * (DES_MAX * IGFX / (DES_50 + IGFX) - GHDES);

// ---- Growth ----
double AGV_NAT = HSCALE * (AG_C + AG_A1 * exp(-AGE / AG_T1) + AG_A2 * exp(-AGE / AG_T2)) * CLOS;
if (AGV_NAT < 0) AGV_NAT = 0;
double GAIN   = GIND * GMAX * pow(AGE, GHILL) / (pow(GA50, GHILL) + pow(AGE, GHILL)) * CLOS;
double AGV_RES = GAIN * (1.0 - DHYP);
double AGV_GH  = GH_GMAX * IGFX * (1.0 - GHDES) * CLOS;
dxdt_HT = (AGV_NAT + AGV_RES + AGV_GH) / 8766.0;
dxdt_SH = ((1.0 - LEGNAT) * AGV_NAT + (1.0 - LEGRES) * (AGV_RES + AGV_GH)) / 8766.0;

// ---- Foramen magnum (illustrative) ----
double FMRATE = FM_GN / FM_T * exp(-AGE / FM_T);
dxdt_FMD = FMRATE * (FM_ACH + (1.0 - FM_ACH) * (1.0 - DHYP)) / 8766.0;

// ---- Biomarkers / safety ----
double CUh = pow(CNP, UC_H);
dxdt_UCGMP = UC_K * (UC0 + UC_EMAX * CUh / (pow(UC_EC50, UC_H) + CUh) - UCGMP);
dxdt_MAP   = MAP_K * (MAP0 - MAP_DROP * CNP / (MAP_EC50 + CNP) - MAP);
dxdt_PHOS  = PHOS_K * (PHOS0 + PHOS_MAX * CINF / (F1_IC50 + CINF) - PHOS);

$TABLE
double AGE_T = AGE0 + TIME / 8766.0;
double CLOS_T = 1.0 / (1.0 + exp((AGE_T - AG_CL) / AG_CW));
double C_CNP = (VOS_C + CNP_F) / VV;
double C_VOS = VOS_C / VV;
double C_INF = 1000.0 * INF_C / VI;
double C_GH  = 1000.0 * GH_C / VGH;
double RESCUE = (1.0 - PERK) / (1.0 - PERK_N);
double AGVNAT_T = HSCALE * (AG_C + AG_A1 * exp(-AGE_T / AG_T1) + AG_A2 * exp(-AGE_T / AG_T2)) * CLOS_T;
if (AGVNAT_T < 0) AGVNAT_T = 0;
double GAIN_T = GIND * GMAX * pow(AGE_T, GHILL) / (pow(GA50, GHILL) + pow(AGE_T, GHILL)) * CLOS_T;
double AGV_I = AGVNAT_T + GAIN_T * (1.0 - DHYP) + GH_GMAX * (IGF1 - 1.0) / IGF_MAX * (1.0 - GHDES) * CLOS_T;
double LEG = HT - SH;
double ULR = SH / LEG;

$CAPTURE AGE_T C_CNP C_VOS C_INF C_GH RESCUE AGV_I LEG ULR
'

acdp_mod <- mcode("acdp_v2", acdp_code, quiet = TRUE) %>%
  update(maxsteps = 200000, rtol = 1e-6, atol = 1e-9)

# ---------------------------------------------------------------------
# Reference data
# ---------------------------------------------------------------------
# CDC 2000 stature-for-age, sex-averaged median and SD (approximate,
# 0-2 y WHO length). Used only to express height as an average-stature
# z-score, which is how the vosoritide, navepegritide and infigratinib
# trials report height z.
cdc_ref <- data.frame(
  age = c(0, 0.5, 1, 1.5, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 20),
  med = c(49.9, 66.8, 75.0, 81.4, 86.4, 95.0, 102.3, 109.0, 115.4, 121.6, 127.6, 133.2,
          138.5, 144.0, 150.4, 156.5, 161.7, 165.6, 168.2, 169.8, 170.5, 170.8),
  sd  = c(1.9, 2.3, 2.7, 3.0, 3.3, 3.8, 4.2, 4.6, 5.0, 5.3, 5.6, 6.0,
          6.4, 7.0, 7.6, 8.0, 8.0, 7.8, 7.6, 7.4, 7.3, 7.3)
)
height_z <- function(age, ht) {
  m <- approx(cdc_ref$age, cdc_ref$med, xout = age, rule = 2)$y
  s <- approx(cdc_ref$age, cdc_ref$sd,  xout = age, rule = 2)$y
  (ht - m) / s
}

# Approximate weight-for-age in ACH (sex-averaged; Hoover-Fong 2007/2021)
ach_weight <- function(age) {
  approx(c(0, 1, 2, 3, 5, 8, 10, 12, 14, 18),
         c(3.3, 8.5, 11.0, 13.0, 16.5, 22.0, 27.0, 33.0, 40.0, 48.0),
         xout = age, rule = 2)$y
}

# ---------------------------------------------------------------------
# Untreated state at a given age (integrates the model from birth)
# ---------------------------------------------------------------------
acdp_start <- function(age0, hscale = 1) {
  if (age0 <= 0) return(list(HT = 47, SH = 31.5, FMD = 15))
  o <- acdp_mod %>%
    param(AGE0 = 0, HSCALE = hscale) %>%
    init(HT = 47, SH = 31.5, FMD = 15) %>%
    mrgsim(end = age0 * 8766, delta = age0 * 8766, recsort = 3) %>%
    as.data.frame()
  last <- o[nrow(o), ]
  list(HT = last$HT, SH = last$SH, FMD = last$FMD)
}

# ---------------------------------------------------------------------
# Dosing helpers. Doses are re-computed each year from weight-for-age.
#   adherence < 1 drops doses at random (seed for reproducibility).
# ---------------------------------------------------------------------
dose_table <- function(drug, dose, age0, years, wt0 = NULL, adherence = 1, seed = 1,
                       start_h = 0) {
  if (drug == "none" || dose == 0) return(NULL)
  int <- switch(drug, vos = 24, tcnp = 168, inf = 24, gh = 24)
  cmt <- switch(drug, vos = "VOS_SC", tcnp = "TC_SC", inf = "INF_GUT", gh = "GH_SC")
  times <- seq(start_h, years * 8766 - 1, by = int)
  age_at <- age0 + times / 8766
  wt <- if (is.null(wt0)) ach_weight(age_at) else wt0 * ach_weight(age_at) / ach_weight(age0)
  dd <- dose
  if (drug == "vos" && dose == -1) dd <- ifelse(age_at < 2, 30, 15)   # label-style infant regimen
  amt <- dd * wt
  if (drug == "inf" || drug == "gh") amt <- dd * wt                    # mg/kg -> mg
  keep <- rep(TRUE, length(times))
  if (adherence < 1) { set.seed(seed); keep <- runif(length(times)) < adherence }
  data.frame(ID = 1, time = times[keep], amt = amt[keep], cmt = cmt, evid = 1)
}

# ---------------------------------------------------------------------
# One patient, one regimen. Returns daily output with z-scores.
#   drug: "none","vos" (ug/kg QD; -1 = 30 <2 y / 15 >=2 y),
#         "tcnp" (ug CNP/kg QW), "inf" (mg/kg QD), "gh" (mg/kg QD)
# ---------------------------------------------------------------------
acdp_sim <- function(drug = "none", dose = 0, age0 = 8, years = 1, wt = NULL,
                     hscale = 1, gind = 1, adherence = 1, stop_after = Inf,
                     delta = 24, seed = 1, pars = list()) {
  st <- acdp_start(age0, hscale)
  wt0 <- if (is.null(wt)) ach_weight(age0) else wt
  ev <- dose_table(drug, dose, age0, min(years, stop_after), wt0, adherence, seed)
  m <- acdp_mod %>%
    param(AGE0 = age0, WT = wt0, HSCALE = hscale, GIND = gind) %>%
    init(HT = st$HT, SH = st$SH, FMD = st$FMD)
  if (length(pars)) m <- param(m, pars)
  out <- if (is.null(ev)) {
    mrgsim(m, end = years * 8766, delta = delta, add = years * 8766)
  } else {
    mrgsim(m, data = ev, end = years * 8766, delta = delta, add = years * 8766, obsonly = TRUE)
  }
  out <- as.data.frame(out)
  out$HTZ <- height_z(out$AGE_T, out$HT)
  out$drug <- drug; out$dose <- dose
  out
}

# Annualised growth velocity over [t0, t1] years from a simulation
agv_between <- function(o, t0, t1) {
  h0 <- approx(o$time, o$HT, xout = t0 * 8766)$y
  h1 <- approx(o$time, o$HT, xout = t1 * 8766)$y
  (h1 - h0) / (t1 - t0)
}

# ---------------------------------------------------------------------
# Treatment scenarios (all start at age 8 y unless stated, 1 year)
# ---------------------------------------------------------------------
acdp_scenarios <- list(
  "1 Untreated natural history"            = list(drug = "none", dose = 0),
  "2 Vosoritide 15 ug/kg SC QD"            = list(drug = "vos",  dose = 15),
  "3 Vosoritide 2.5 ug/kg SC QD"           = list(drug = "vos",  dose = 2.5),
  "4 Vosoritide 7.5 ug/kg SC QD"           = list(drug = "vos",  dose = 7.5),
  "5 Vosoritide 30 ug/kg SC QD"            = list(drug = "vos",  dose = 30),
  "6 Navepegritide 100 ug/kg SC QW"        = list(drug = "tcnp", dose = 100),
  "7 Infigratinib 0.25 mg/kg PO QD"        = list(drug = "inf",  dose = 0.25),
  "8 Infigratinib 0.128 mg/kg PO QD"       = list(drug = "inf",  dose = 0.128),
  "9 Somatropin 0.05 mg/kg SC QD"          = list(drug = "gh",   dose = 0.05),
  "10 Vosoritide 15 ug/kg, 60 % adherence" = list(drug = "vos",  dose = 15, adherence = 0.6)
)

run_scenarios <- function(age0 = 8, years = 1, delta = 24) {
  bind_rows(lapply(names(acdp_scenarios), function(nm) {
    s <- acdp_scenarios[[nm]]
    o <- acdp_sim(s$drug, s$dose, age0 = age0, years = years, delta = delta,
                  adherence = if (is.null(s$adherence)) 1 else s$adherence)
    o$scenario <- nm
    o
  }))
}

# ---------------------------------------------------------------------
# Virtual population and trial replay
#   IIV: HSCALE ~ logN(CV 8 %), GIND ~ logN(CV 30 %)
#   Ages drawn uniformly over the trial's range, shifted to its mean.
# ---------------------------------------------------------------------
acdp_vpop <- function(n, age_lo, age_hi, seed = 2026) {
  set.seed(seed)
  data.frame(id = seq_len(n),
             age0 = runif(n, age_lo, age_hi),
             hscale = exp(rnorm(n, 0, 0.08)),
             gind = exp(rnorm(n, 0, 0.30)))
}

acdp_trial <- function(drug, dose, age_lo, age_hi, n = 60, seed = 2026) {
  vp <- acdp_vpop(n, age_lo, age_hi, seed)
  res <- lapply(seq_len(n), function(i) {
    p <- vp[i, ]
    a <- acdp_sim("none", 0, p$age0, 1, hscale = p$hscale, gind = p$gind, delta = 24 * 7)
    b <- acdp_sim(drug, dose, p$age0, 1, hscale = p$hscale, gind = p$gind, delta = 24 * 7)
    data.frame(id = i, age0 = p$age0,
               agv_pbo = agv_between(a, 0, 1), agv_trt = agv_between(b, 0, 1),
               dz_pbo = tail(a$HTZ, 1) - a$HTZ[1], dz_trt = tail(b$HTZ, 1) - b$HTZ[1],
               dulr_trt = tail(b$ULR, 1) - b$ULR[1], dulr_pbo = tail(a$ULR, 1) - a$ULR[1])
  })
  bind_rows(res)
}

# =====================================================================
# Calibration and verification (runs only when this file is executed)
# =====================================================================
if (!exists("ACDP_NO_RUN") || !isTRUE(ACDP_NO_RUN)) {
  cat("\n=== 1. Untreated natural history (from birth) ===\n")
  nh <- acdp_sim("none", 0, age0 = 0, years = 20, delta = 24 * 30)
  for (a in c(1, 2, 3, 5, 6, 8.7, 10, 14, 18)) {
    i <- which.min(abs(nh$AGE_T - a))
    cat(sprintf("age %4.1f  HT %6.1f cm  AGV %5.2f cm/y  HTZ(CDC) %5.2f  U/L %4.2f\n",
                a, nh$HT[i], nh$AGV_I[i], nh$HTZ[i], nh$ULR[i]))
  }

  cat("\n=== 2. Steady state (untreated, age frozen by closure? no: check PD states) ===\n")
  ss <- acdp_sim("none", 0, age0 = 8, years = 2, delta = 24 * 30)
  cat(sprintf("max |drift| PERK %.2e DPROL %.2e DHYP %.2e IGF1 %.2e UCGMP %.2e MAP %.2e PHOS %.2e\n",
              max(abs(ss$PERK - 1)), max(abs(ss$DPROL - 1)), max(abs(ss$DHYP - 1)),
              max(abs(ss$IGF1 - 1)), max(abs(ss$UCGMP - 400)), max(abs(ss$MAP - 75)),
              max(abs(ss$PHOS - 5))))

  cat("\n=== 3. Vosoritide PK, 15 ug/kg single dose (Chan 2022: Cmax 4.75-5.8 ng/mL, Tmax 15 min, AUC 4.6 ng.h/mL) ===\n")
  pk <- acdp_sim("vos", 15, age0 = 8, years = 1 / 365, delta = 1 / 60)
  pk1 <- pk[pk$time <= 24, ]
  cat(sprintf("Cmax %.2f ng/mL at %.0f min; AUC0-24 %.2f ng.h/mL\n",
              max(pk1$C_VOS), 60 * pk1$time[which.max(pk1$C_VOS)],
              sum(diff(pk1$time) * head(pk1$C_VOS, -1))))

  cat("\n=== 4. Dose response at age 8.7 y, 1 y (Chan 2022 phase-2 E-R model: +0.70/+1.56/+1.94/+2.20 at 2.5/7.5/15/30) ===\n")
  base <- acdp_sim("none", 0, age0 = 8.7, years = 1)
  for (d in c(2.5, 7.5, 15, 30)) {
    o <- acdp_sim("vos", d, age0 = 8.7, years = 1)
    f <- acdp_sim("vos", d, age0 = 8.7, years = 7 / 365.25, delta = 0.1)
    cat(sprintf("vosoritide %5.1f ug/kg: dAGV %+.2f cm/y  trough rescue %.2f  Cmax %.2f ng/mL  peak uCGMP %.0f  MAP nadir -%.1f mmHg\n",
                d, agv_between(o, 0, 1) - agv_between(base, 0, 1),
                mean(o$RESCUE[o$time > 24 * 60]), max(f$C_VOS), max(f$UCGMP), 75 - min(f$MAP)))
  }
  for (d in c(0.016, 0.032, 0.064, 0.128, 0.25)) {
    o <- acdp_sim("inf", d, age0 = 8.7, years = 1)
    cat(sprintf("infigratinib %.3f mg/kg: dAGV %+.2f cm/y  Css %.1f ng/mL  dPhos %+.2f mg/dL\n",
                d, agv_between(o, 0, 1) - agv_between(base, 0, 1),
                mean(o$C_INF[o$time > 24 * 30]), max(o$PHOS) - 5))
  }

  cat("\n=== 5. Virtual-trial replays (n = 60 per arm) ===\n")
  replay <- function(lbl, drug, dose, lo, hi, obs) {
    r <- acdp_trial(drug, dose, lo, hi)
    cat(sprintf("%-34s age %4.1f  pbo AGV %.2f  dAGV %+.2f (obs %s)  dZ %+.2f  dU/L %+.3f\n",
                lbl, mean(r$age0), mean(r$agv_pbo), mean(r$agv_trt - r$agv_pbo), obs,
                mean(r$dz_trt - r$dz_pbo), mean(r$dulr_trt - r$dulr_pbo)))
    invisible(r)
  }
  replay("Vosoritide 15, phase 3 (5-14 y)",   "vos", 15,  5, 12.4, "+1.57; dZ +0.28")
  replay("Vosoritide infant (0.25-5 y)",      "vos", -1, 0.25, 4.9, "+0.92; dZ +0.25-0.30")
  replay("Navepegritide 100, ApproaCH (2-11)", "tcnp", 100, 2, 10, "+1.49")
  replay("Infigratinib 0.25, PROPEL 3 (3-17)", "inf", 0.25, 3, 13, "+1.74; dZ +0.32; dU/L -0.02")
  replay("Somatropin 0.05 mg/kg (3-10 y)",    "gh", 0.05,  3, 10, "Miccoli 2016: +0.74 SDS yr 1")

  cat("\n=== 6. GH waning and vosoritide durability ===\n")
  b5 <- acdp_sim("none", 0, age0 = 5, years = 5)
  g5 <- acdp_sim("gh", 0.05, age0 = 5, years = 5)
  v5 <- acdp_sim("vos", 15, age0 = 5, years = 5)
  for (y in 1:5) cat(sprintf("year %d: GH dAGV %+.2f  vosoritide dAGV %+.2f\n", y,
                             agv_between(g5, y - 1, y) - agv_between(b5, y - 1, y),
                             agv_between(v5, y - 1, y) - agv_between(b5, y - 1, y)))
  cat(sprintf("GH: dHTZ over 2 y %+.2f (Miccoli: -5.07 -> -4.07, +1.0)\n",
              (g5$HTZ[which.min(abs(g5$time - 2 * 8766))] - g5$HTZ[1]) -
              (b5$HTZ[which.min(abs(b5$time - 2 * 8766))] - b5$HTZ[1])))
  cat(sprintf("Vosoritide 3-y extra height %.2f cm (Savarirayan 2025 Med: +5.75 cm)\n",
              v5$HT[which.min(abs(v5$time - 3 * 8766))] - b5$HT[which.min(abs(b5$time - 3 * 8766))]))

  cat("\n=== 7. Scenario table (age 8 y, 1 y) ===\n")
  sc <- run_scenarios()
  tab <- sc %>% group_by(scenario) %>%
    summarise(AGV = (last(HT) - first(HT)), dHTZ = last(HTZ) - first(HTZ),
              rescue = mean(RESCUE[time > 24 * 60]), max_PHOS = max(PHOS), .groups = "drop")
  print(as.data.frame(tab), digits = 3)
}
