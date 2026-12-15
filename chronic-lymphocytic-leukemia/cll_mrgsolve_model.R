# ============================================================================
# Chronic Lymphocytic Leukemia (CLL) — QSP mrgsolve model  · v2 (2026-12-15)
# ============================================================================
# v2 replaces v1, which did not compile (see cll_validation_report.md).
#
# Time unit  : DAY for every process (PK rates converted from per-hour values)
# Amounts    : drug in mg, concentrations in mg/L (= ug/mL)
# Tumour     : CLL cells in units of 10^9 cells, in three compartments
#              blood (PB), lymph node/spleen tissue (LN) and bone marrow (BM),
#              each split into a BTKi-sensitive clone (S_*) and a BTK-C481S /
#              PLCG2-type BTKi-resistant subclone (R_*).
#
# 24 ODE states
#   PK   IB_GUT IB_C BTKF | VEN_GUT VEN_C VEN_P | OBI_C OBI_P            (8)
#   CLL  S_PB S_LN S_BM R_PB R_LN R_BM, ADP (adaptation to BTKi)       (7)
#   host EFF (ADCC effector capacity) NB (normal B cells)
#        PROL T1 T2 T3 ANC (Friberg neutrophil model) UA (urate)        (8)
#   bookkeeping RED (cumulative tissue -> blood redistribution)          (1)
#
# Key design choices (each anchor is listed in cll_validation_anchors.csv):
#  * Untreated kinetics come from in-vivo deuterium labelling: clone birth
#    0.39 %/day, blood death 0.18 %/day (Burger 2017 JCI Insight, PMID 28138560)
#    and tissue->blood egress 0.8 %/day (Wodarz 2014 Blood, PMID 24829205).
#    Homing rates and tissue death are DERIVED in $MAIN so that the untreated
#    patient starts on an exact balanced-growth trajectory (constant
#    PB:LN:BM ratios) with lymphocyte doubling time LDT.
#  * Proliferation is density dependent (log-linear, Gompertz-like): GA is
#    fitted so that MRD regrowth after venetoclax-obinutuzumab doubles every
#    80 days (Al-Sawaf 2021 J Clin Oncol, PMID 34709929).
#  * BTK occupancy drives: birth -87 % (0.39 -> 0.05 %/day), blood death
#    0.18 -> 1.5 %/day, tissue death -> 2.7 %/day and loss of homing
#    (redistribution lymphocytosis).  All from the two labelling studies.
#  * Venetoclax kills by an Emax function of plasma concentration; the
#    patient-level potency kV is log-normal (median and spread fitted to
#    CLL14 uMRD rates, cll_calibrate.R).
#  * Obinutuzumab: 2-compartment PK + tumour-burden-proportional (target-
#    mediated) clearance; ADCC kill consumes a regenerating effector pool.
# ============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

cll_code <- '
$PROB CLL QSP v2 (time in days)

$PARAM @annotated
// ---- ibrutinib PK (label: AUC24 708 ng.h/mL at 420 mg, t1/2 4-6 h) ----
KA_IB   : 36     : ibrutinib absorption (1/d) (= 1.5 /h)
CL_IB   : 14232  : CL/F (L/d) (= 593 L/h, from AUC 708 ng.h/mL)
V_IB    : 4278   : V/F (L) (t1/2 5 h)
FU_IB   : 0.027  : unbound fraction (97.3 % protein bound)
MW_IB   : 440.5  : g/mol
KIK_IB  : 25.9   : kinact/KI (1/nM/d) (= 3.0e5 /M/s, assumption)
KBTK    : 0.17   : BTK resynthesis (1/d) (t1/2 ~4 d, assumption)
// ---- venetoclax PK (label: 400 mg Cmax 2.1 ug/mL, AUC24 32.8 ug.h/mL) ----
KA_VEN  : 4.8    : absorption (1/d) (tmax 5-8 h)
CL_VEN  : 293    : CL/F (L/d) (= 12.2 L/h, from AUC)
V1_VEN  : 180    : central V/F (L)
V2_VEN  : 110    : peripheral V/F (L)
Q_VEN   : 240    : intercompartmental CL/F (L/d)
// ---- obinutuzumab PK (label: CL 0.085 L/d, t1/2 ~30 d, C6 Cmax 466 ug/mL) ----
CL_OBI  : 0.085  : linear clearance (L/d)
V1_OBI  : 2.76   : central volume (L)
V2_OBI  : 1.10   : peripheral volume (L)
Q_OBI   : 0.50   : intercompartmental clearance (L/d)
CLTM    : 0.60   : target-mediated CL at baseline burden (L/d) (assumption)
// ---- untreated CLL kinetics ----
ALC0    : 50     : CLL cells in blood at baseline (10^9/L)
VBLOOD  : 5      : blood volume (L)
FLN0    : 2.4    : LN+spleen burden / blood burden at baseline
FBM0    : 1.6    : marrow burden / blood burden at baseline
BIRTH0  : 0.0039 : clone-average birth rate at baseline (1/d) [Burger 2017]
DPB0    : 0.0018 : blood CLL death, untreated (1/d) [Burger 2017]
KEGR    : 0.008  : tissue -> blood egress (1/d) [Wodarz 2014]
LDT     : 365    : untreated lymphocyte doubling time (d) (assumption)
GA      : 0.253    : birth increase per log10 below baseline burden (fitted, regrowth 80 d)
FR0     : 0       : BTKi-resistant subclone fraction at baseline
// ---- BTK-inhibitor pharmacodynamics (at 100 % occupancy) ----
EB_BTK  : 0.872  : birth inhibition (0.39 -> 0.05 %/d) [Burger 2017]
DPB_BTK : 0.015  : blood death on BTKi (1/d) [Burger 2017]
DT_BTK  : 0.027  : tissue death on BTKi (1/d) [Wodarz 2014]
HI_BTK  : 0.532    : fractional loss of homing (fitted: 23 % redistribution)
KAD     : 0.0060   : adaptation to BTKi (1/d): excess death fades (fitted, Ahn 2018)
// ---- venetoclax pharmacodynamics ----
KV      : 0.491    : max venetoclax kill rate in blood (1/d) (fitted, ramp week 1)
EC50V   : 0.20   : venetoclax EC50 (mg/L) (assumption)
ST_V    : 0.098    : tissue/blood venetoclax sensitivity (fitted, CLL14 uMRD)
ST_VB   : 0.098    : marrow/blood venetoclax sensitivity (= ST_V; BM not identified)
SYN     : 0      : extra ven kill per unit BTK occupancy (0 = none)
// ---- obinutuzumab pharmacodynamics ----
KO      : 0.316     : max ADCC kill rate in blood (1/d) (fitted, cycle-1 ALC)
EC50O   : 10     : obinutuzumab EC50 (mg/L) (assumption)
ST_O    : 0.01   : tissue/blood obinutuzumab access (assumption)
KER     : 0.20   : effector regeneration (1/d) (assumption)
KEC     : 0.002  : effector consumption per 10^9 cells killed (assumption)
// ---- host ----
NB0     : 0.10   : normal B cells (10^9/L)
KNB     : 0.0115 : normal B-cell turnover (1/d) (t1/2 60 d)
OTHL    : 1.5    : T/NK lymphocytes (10^9/L), constant
ANC0    : 4.0    : neutrophils (10^9/L)
MTT     : 5.2    : neutrophil maturation time (d) (Friberg 2002)
GAM     : 0.16   : feedback exponent (Friberg 2002)
SLV     : 0.128    : venetoclax myelotoxicity slope (L/mg) (fitted)
UA0     : 5.0    : urate (mg/dL) with allopurinol
KUA     : 1.0    : urate elimination (1/d)
AUA     : 0.010  : urate rise per 10^9 cells lysed (mg/dL) (assumption)
BMN     : 170    : normal marrow leukocytes (10^9): 70 % infiltration at baseline (assumption)

$CMT IB_GUT IB_C BTKF VEN_GUT VEN_C VEN_P OBI_C OBI_P
     S_PB S_LN S_BM R_PB R_LN R_BM ADP EFF NB PROL T1 T2 T3 ANC UA RED

$MAIN
// baseline burden and exact balanced-growth initial state
double PB0 = ALC0 * VBLOOD;
double LN0 = FLN0 * PB0;
double BM0 = FBM0 * PB0;
double T0  = LN0 + BM0;
double N0  = PB0 + T0;
double R   = log(2.0) / LDT;                  // net growth at baseline
double BT  = BIRTH0 * N0 / T0;                // tissue birth rate at baseline
double KH  = (KEGR * T0 - (R + DPB0) * PB0) / PB0;   // total homing
double KH_LN = KH * LN0 / T0;
double KH_BM = KH * BM0 / T0;
double DT0 = KH * PB0 / T0 + BT - KEGR - R;   // untreated tissue death

S_PB_0 = PB0 * (1 - FR0);  R_PB_0 = PB0 * FR0;
S_LN_0 = LN0 * (1 - FR0);  R_LN_0 = LN0 * FR0;
S_BM_0 = BM0 * (1 - FR0);  R_BM_0 = BM0 * FR0;
BTKF_0 = 1; EFF_0 = 1; NB_0 = NB0; UA_0 = UA0;
double KTR = 4.0 / MTT;
PROL_0 = ANC0; T1_0 = ANC0; T2_0 = ANC0; T3_0 = ANC0; ANC_0 = ANC0;

$ODE
// ---------------- PK ----------------
double CIB  = IB_C / V_IB;                         // mg/L
double CIBu = CIB * FU_IB * 1e6 / MW_IB;           // unbound nM
dxdt_IB_GUT = -KA_IB * IB_GUT;
dxdt_IB_C   =  KA_IB * IB_GUT - CL_IB / V_IB * IB_C;
dxdt_BTKF   =  KBTK * (1 - BTKF) - KIK_IB * CIBu * BTKF;
double OCC  = 1 - BTKF;

double CV = VEN_C / V1_VEN;
dxdt_VEN_GUT = -KA_VEN * VEN_GUT;
dxdt_VEN_C   =  KA_VEN * VEN_GUT - (CL_VEN + Q_VEN) / V1_VEN * VEN_C + Q_VEN / V2_VEN * VEN_P;
dxdt_VEN_P   =  Q_VEN / V1_VEN * VEN_C - Q_VEN / V2_VEN * VEN_P;

double NT = S_PB + S_LN + S_BM + R_PB + R_LN + R_BM;
double NTp = NT > 1e-12 ? NT : 1e-12;
double CO = OBI_C / V1_OBI;
dxdt_OBI_C = -(CL_OBI + CLTM * NTp / N0) * CO - Q_OBI * CO + Q_OBI * OBI_P / V2_OBI;
dxdt_OBI_P =  Q_OBI * CO - Q_OBI * OBI_P / V2_OBI;

// ---------------- pharmacodynamics ----------------
// density dependence: birth rises by GA per log10 of tumour reduction (=1 at baseline)
double GOMP = 1 + GA * log10(N0 / NTp);
if (GOMP < 0) GOMP = 0;
double bS  = BT * GOMP * (1 - EB_BTK * OCC);      // sensitive birth (tissue)
double bR  = BT * GOMP;                           // resistant birth
// excess apoptosis and loss of homing on BTKi are transient: surviving cells
// adapt (BTK-independent survival / CXCR4 re-expression); birth stays inhibited
double XS  = OCC - ADP; if (XS < 0) XS = 0;
double dPBs = DPB0 + (DPB_BTK - DPB0) * XS;
double dTs  = DT0  + (DT_BTK  - DT0 ) * XS;
dxdt_ADP = KAD * (OCC - ADP);
double hS  = 1 - HI_BTK * XS;                     // homing multiplier (adapts too)
double EV  = KV * CV / (EC50V + CV) * (1 + SYN * OCC);
double EO  = KO * CO / (EC50O + CO) * EFF;
double kPB = EV + EO;                             // drug kill, blood
double kT  = ST_V  * EV + ST_O * EO;              // drug kill, lymph node
double kB  = ST_VB * EV + ST_O * EO;              // drug kill, marrow (stroma-protected)

dxdt_S_PB = KEGR * (S_LN + S_BM) - (KH_LN + KH_BM) * hS * S_PB - (dPBs + kPB) * S_PB;
dxdt_S_LN = KH_LN * hS * S_PB + (bS - KEGR - dTs - kT) * S_LN;
dxdt_S_BM = KH_BM * hS * S_PB + (bS - KEGR - dTs - kB) * S_BM;
dxdt_R_PB = KEGR * (R_LN + R_BM) - (KH_LN + KH_BM) * R_PB - (DPB0 + kPB) * R_PB;
dxdt_R_LN = KH_LN * R_PB + (bR - KEGR - DT0 - kT) * R_LN;
dxdt_R_BM = KH_BM * R_PB + (bR - KEGR - DT0 - kB) * R_BM;
// cells kept in blood because BTKi blocked their homing (Wodarz 2014 measure)
dxdt_RED  = (KH_LN + KH_BM) * HI_BTK * XS * S_PB;

double KILLO = EO * (S_PB + R_PB) + ST_O * EO * (S_LN + S_BM + R_LN + R_BM);
double LYS   = kPB * (S_PB + R_PB) + kT * (S_LN + R_LN) + kB * (S_BM + R_BM);
dxdt_EFF = KER * (1 - EFF) - KEC * KILLO * EFF;
dxdt_NB  = KNB * NB0 - (KNB + EO) * NB;
dxdt_UA  = KUA * (UA0 - UA) + AUA * LYS;

// Friberg neutrophils; venetoclax lowers progenitor proliferation
double EDRUG = SLV * CV; if (EDRUG > 1) EDRUG = 1;
double FB = pow(ANC0 / (ANC > 1e-6 ? ANC : 1e-6), GAM);
dxdt_PROL = KTR * PROL * (1 - EDRUG) * FB - KTR * PROL;
dxdt_T1   = KTR * (PROL - T1);
dxdt_T2   = KTR * (T1 - T2);
dxdt_T3   = KTR * (T2 - T3);
dxdt_ANC  = KTR * T3 - KTR * ANC;

$TABLE
double C_IB  = IB_C / V_IB * 1000;               // ng/mL
double C_VEN = VEN_C / V1_VEN;                   // ug/mL
double C_OBI = OBI_C / V1_OBI;                   // ug/mL
double BTK_OCC = 100 * (1 - BTKF);
double CLL_PB = (S_PB + R_PB) / VBLOOD;          // CLL cells 10^9/L
double ALC = CLL_PB + NB + OTHL;                 // reported lymphocyte count
double WBC = CLL_PB + NB + OTHL + ANC + 0.5;     // + monocytes etc.
double MRD_PB = CLL_PB / WBC;
double MRD_BM = (S_BM + R_BM) / (S_BM + R_BM + BMN);
double BM_INF = 100 * MRD_BM;
double LN_REL = (S_LN + R_LN) / LN0;
double BURDEN = (S_PB + S_LN + S_BM + R_PB + R_LN + R_BM);
double BURDEN_REL = BURDEN / N0;
double RES_FRAC = (R_PB + R_LN + R_BM) / (BURDEN > 1e-12 ? BURDEN : 1e-12);
double LOGMRD = log10(MRD_PB > 1e-12 ? MRD_PB : 1e-12);
double DTISS = DT0;

$CAPTURE C_IB C_VEN C_OBI BTK_OCC CLL_PB ALC WBC MRD_PB MRD_BM BM_INF LN_REL
         BURDEN BURDEN_REL RES_FRAC LOGMRD DTISS KH_LN KH_BM
'

cll_mod <- function() {
  cache_dir <- file.path(tempdir(), "cll_v2_build")
  dir.create(cache_dir, showWarnings = FALSE)
  mcode("cll_v2", cll_code, project = cache_dir, quiet = TRUE) %>%
    update(atol = 1e-10, rtol = 1e-8, maxsteps = 200000)
}

# ── calibrated parameters (written by cll_calibrate.R) ──────────────────────
CLL_CAL_FILE <- local({
  f <- "cll_calibrated_params.rds"
  if (!file.exists(f) && exists("CLL_DIR")) f <- file.path(CLL_DIR, f)
  f
})
cll_load <- function(mod = cll_mod()) {
  if (file.exists(CLL_CAL_FILE)) {
    cal <- readRDS(CLL_CAL_FILE)
    mod <- param(mod, cal$typical)
  }
  mod
}
cll_population <- function() {
  if (file.exists(CLL_CAL_FILE)) readRDS(CLL_CAL_FILE)$population else
    list(KV_med = 0.30, KV_omega = 1.0, FR0_med = 1e-3, FR0_omega = log(10))
}

# ── dosing helpers (time in days) ───────────────────────────────────────────
ev_ibrutinib <- function(start = 0, days = 365, dose = 420) {
  ev(amt = dose, cmt = "IB_GUT", time = start, ii = 1, addl = days - 1)
}
# 5-week ramp 20/50/100/200 mg then 400 mg; `days` counts total dosing days
ev_venetoclax <- function(start = 0, days = 365, ramp = TRUE, dose = 400) {
  if (!ramp) return(ev(amt = dose, cmt = "VEN_GUT", time = start, ii = 1, addl = days - 1))
  steps <- c(20, 50, 100, 200)
  e <- ev(amt = steps[1], cmt = "VEN_GUT", time = start, ii = 1, addl = 6)
  for (i in 2:4) e <- c(e, ev(amt = steps[i], cmt = "VEN_GUT", time = start + 7 * (i - 1), ii = 1, addl = 6))
  if (days > 28) e <- c(e, ev(amt = dose, cmt = "VEN_GUT", time = start + 28, ii = 1, addl = days - 29))
  e
}
# CLL11/CLL14 schedule: C1 D1 100 mg, D2 900 mg, D8 and D15 1000 mg; C2-C6 D1
ev_obinutuzumab <- function(start = 0, cycles = 6) {
  t <- c(0, 1, 7, 14, 28 * seq_len(cycles - 1))
  a <- c(100, 900, 1000, 1000, rep(1000, cycles - 1))
  ev(amt = a, cmt = "OBI_C", time = start + t)
}

# ── scenarios ───────────────────────────────────────────────────────────────
CLL_SCENARIOS <- c(
  "1 Watch & wait (untreated)",
  "2 Ibrutinib 420 mg QD continuous (RESONATE-2)",
  "3 Venetoclax ramp -> 400 mg QD continuous (M13-982)",
  "4 Obinutuzumab x6 cycles",
  "5 Venetoclax + obinutuzumab, 12 cycles (CLL14)",
  "6 Ibrutinib x3 cycles then ibrutinib + venetoclax x12 (CAPTIVATE)",
  "7 Venetoclax 400 mg from day 1, no ramp (TLS teaching case)"
)
cll_events <- function(k, horizon = 730) {
  switch(as.character(k),
    "1" = ev(amt = 0, cmt = "IB_GUT", time = 0),
    "2" = ev_ibrutinib(0, horizon),
    "3" = ev_venetoclax(0, horizon),
    "4" = ev_obinutuzumab(0),
    "5" = c(ev_obinutuzumab(0), ev_venetoclax(21, 336 - 21)),
    "6" = c(ev_ibrutinib(0, 84 + 336), ev_venetoclax(84, 336)),
    "7" = ev_venetoclax(0, horizon, ramp = FALSE))
}
cll_sim <- function(mod, k, horizon = 730, delta = 1, param = list()) {
  if (length(param)) mod <- param(mod, param)
  mrgsim(mod, events = as.ev(cll_events(k, horizon)), end = horizon, delta = delta,
         recover = FALSE) %>% as.data.frame() %>%
    mutate(scenario = CLL_SCENARIOS[k])
}

# ── run when executed directly (not when sourced by the app / scripts) ─────
if (sys.nframe() == 0L) {
  mod <- cll_load()
  res <- bind_rows(lapply(seq_along(CLL_SCENARIOS), function(k) cll_sim(mod, k, 730, 7)))
  summ <- res %>% group_by(scenario) %>% summarise(
    ALC_peak = max(ALC), ALC_d365 = ALC[which.min(abs(time - 365))],
    LN_d365 = LN_REL[which.min(abs(time - 365))],
    log10MRD_min = round(min(LOGMRD), 2), ANC_nadir = min(ANC), UA_peak = max(UA),
    .groups = "drop")
  print(as.data.frame(summ), digits = 3)
}
