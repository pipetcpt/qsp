## =============================================================================
## ADPKD (autosomal dominant polycystic kidney disease) — QSP model v2, mrgsolve
## -----------------------------------------------------------------------------
## Validated 2026-12-10 (see adpkd_validation_report.md). Time unit: HOURS.
## One year = 8766 h. t = 0 is the start of treatment (or of observation).
##
## 21 ODE states in 5 blocks
##   A  Drug PK (amounts in mg; concentrations in ng/mL)
##      tolvaptan, oral, 2-compartment with saturable (dissolution-limited)
##        absorption                          GUT_T  CEN_T  PER_T
##      everolimus, oral, whole blood         GUT_E  CEN_E
##      somatostatin analogue depot (octreotide LAR or lanreotide autogel)
##                                            DEP_S  CEN_S
##      lisinopril, oral                      GUT_A  CEN_A
##   B  Fast signalling (relative to the untreated state of the same patient = 1)
##      AVP   plasma vasopressin / copeptin (rises under V2R blockade)
##      CAMP  cyst-lining epithelial cAMP (V2R-driven + V2R-independent part;
##            somatostatin SSTR2 -> Gi lowers adenylyl cyclase activity)
##      MTOR  mTORC1 activity (partly cAMP/ERK driven; inhibited by everolimus)
##      UOSM  urine concentrating level, mOsm/kg (V2R -> AQP2)
##   C  Haemodynamics: ANG2 intrarenal angiotensin II, SBP systolic BP (mmHg),
##      HEMO reversible GFR factor (tolvaptan, ACE inhibition, BP lowering)
##   D  Kidney: CYST total cyst volume (mL); INJ tubulo-interstitial injury /
##      inflammation index (urinary MCP-1 proxy); NEPH functional nephron mass
##   E  Liver: LCYST hepatic cyst volume (mL), polycystic liver disease
##
## TKV = KV_PAR (non-cystic parenchyma) + CYST. Cyst growth is exponential
## (Grantham 2006) and its rate is the patient's untreated growth (Mayo class)
## times a signalling factor G = WB + WC*CAMP + WM*MTOR (= 1 untreated) and a
## blood-pressure factor. Nephron loss is driven by INJ, which follows cyst
## growth activity and kidney size; eGFR = GN(age) * NEPH * HEMO.
## The reversible HEMO factor reproduces the acute GFR dip on tolvaptan
## (Boertien 2013) and lets the model report a washout-equivalent
## ("structural") eGFR as measured in REPRISE.
##
## Every parameter is tagged [LIT] literature value, [CAL] calibrated to the
## target named in adpkd_validate(), or [ASSUMED] structural assumption.
## Educational / research use only — not for clinical decision making.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
})

HPY <- 8766  # hours per year

adpkd_code <- '
$PROB ADPKD QSP model v2 (hours) — cAMP / mTOR cyst growth, nephron loss, PK of 4 drug classes

$PARAM
// ---- patient --------------------------------------------------------------
AGE0   = 39     // years at t = 0
TKV0   = 1700   // mL total kidney volume at t = 0 [TEMPO 3:4 mean 1692]
GR     = 0.065  // untreated annual cyst-volume growth (TKV growth -> GR as cysts dominate) [CAL: Torres 2012 placebo 5.5 %/y]
EGFR0  = 81     // mL/min/1.73 m2 at t = 0 (off drug)
SBP0   = 128    // mmHg untreated systolic BP at t = 0
UOSM0  = 480    // mOsm/kg untreated 24-h urine osmolality [ASSUMED, TEMPO range]
KNI    = 1      // individual nephron-loss multiplier [vpop]
FGI    = 1      // individual multiplier on the growth-driven share of nephron loss [vpop]
LCYST0 = 0      // mL hepatic cyst volume at t = 0 (0 = no PLD)
LGR    = 0.06   // annual hepatic cyst growth [CAL: van Keimpema 2009 placebo +1.6 % / 24 wk]
WATER  = 0      // extra water intake, L/day (PREVENT-ADPKD)
BPADD  = 0      // mmHg extra SBP lowering by add-on antihypertensives (HALT-PKD A low target)

// ---- structure --------------------------------------------------------------
KV_PAR = 250    // mL non-cystic parenchyma, both kidneys [ASSUMED; Grantham 2006: TKV and cyst volume rise equally]
LPAR   = 1800   // mL non-cystic liver [ASSUMED]
GN25   = 118    // mL/min/1.73 m2 eGFR of a healthy 25-year-old [ASSUMED]
GNAGE  = 0.8    // mL/min/1.73 m2 per year age-related decline after 25 [ASSUMED]

// ---- tolvaptan PK (apparent, oral) -----------------------------------------
KA_T   = 1.35   // 1/h first-order absorption at low dose [CAL: Liu 2025 Cmax 15-120 mg]
GSAT_T = 21     // mg gut amount giving half-maximal absorption rate (dissolution-limited) [CAL: Liu 2025]
CL_T   = 15     // L/h CL/F [CAL: label ~4 mL/min/kg; Liu 2025 accumulation 1.2]
VC_T   = 48     // L central V/F [CAL: Liu 2025 Cmax]
Q_T    = 32     // L/h [CAL]
VP_T   = 117    // L peripheral V/F [CAL]
EC50_T = 16     // ng/mL total plasma EC50 for V2R blockade [CAL: Uosm and aquaresis]
HILL_T = 1.3    // [CAL]

// ---- everolimus PK/PD (whole blood) -----------------------------------------
KA_E   = 1.5    // 1/h, Tmax 1-2 h [LIT]
CL_E   = 22     // L/h CL/F [CAL: Walz 2010 trough 3-8 ng/mL on 2.5 mg bid]
V_E    = 650    // L V/F, t1/2 ~20 h [LIT order of magnitude]
EC50_E = 3      // ng/mL whole blood for mTORC1 inhibition [ASSUMED]
EMAX_E = 0.85   // max fractional mTORC1 inhibition [ASSUMED]

// ---- somatostatin analogue LAR (SSA_DRUG 1 = octreotide LAR, 2 = lanreotide autogel) ----
SSA_DRUG = 2
SMAX   = 0.46   // max fractional fall of epithelial cAMP via SSTR2/Gi [CAL: DIPAK 1 TKV growth 4.15 vs 5.56 %/y]
EL     = 3.8    // hepatic cyst shrinkage gain at full SSTR occupancy [CAL: van Keimpema 2009 -2.9 %]

// ---- lisinopril PK/PD -------------------------------------------------------
F_A    = 0.25   // oral bioavailability [LIT]
KA_A   = 0.3    // 1/h, Tmax ~7 h [LIT]
CL_A   = 5      // L/h renal clearance at normal GFR [LIT]
V_A    = 60     // L [ASSUMED]
EC50_A = 6      // ng/mL for ACE inhibition [ASSUMED]
IMAX_A = 0.9    // [ASSUMED]

// ---- signalling ------------------------------------------------------------
FV2    = 0.75   // share of cyst cAMP that is V2R-driven [CAL: TEMPO TKV 2.8 vs 5.5 %/y]
AVPFB  = 0.5    // fractional rise in AVP at full V2R blockade [ASSUMED; Shoaf 2007 AVP rises]
W_AVP  = 0.05   // fractional AVP fall per extra litre of water [CAL: Rangan 2022 no copeptin change]
CM     = 0.3    // cAMP-driven share of mTORC1 activity (PKA-B-Raf-ERK) [ASSUMED]
K_AVP  = 0.5    // 1/h [ASSUMED]
K_CAMP = 1.0    // 1/h [ASSUMED]
K_MTOR = 0.5    // 1/h [ASSUMED]
UMIN   = 80     // mOsm/kg maximally dilute urine [LIT]
KU     = 0.3    // V2R activation giving half-max concentration (relative) [ASSUMED]
K_U    = 1.5    // 1/h [ASSUMED]
OSMEX  = 800    // mOsm/day solute excretion [LIT typical]

// ---- cyst growth -------------------------------------------------------------
WC     = 0.60   // weight of cAMP in growth signal [CAL: TEMPO]
WM     = 0.35   // weight of mTORC1 [CAL: Walz 2010 1-y TKV +102 vs +157 mL]
WB     = 0.05   // cAMP/mTOR-independent growth [ASSUMED]
BPG    = 0.13   // fractional change in growth per 10 mmHg SBP [CAL: HALT-PKD A 5.6 vs 6.6 %/y]

// ---- RAAS and blood pressure -----------------------------------------------
RT     = 0.3    // exponent of renin/Ang II on TKV (cyst ischaemia) [ASSUMED]
SA     = 14     // mmHg SBP per unit Ang II [CAL: lisinopril ~ -12 mmHg]
K_A2   = 0.5    // 1/h [ASSUMED]
K_SBP  = 0.0139 // 1/h (3-day time constant) [ASSUMED]

// ---- haemodynamic GFR factor -------------------------------------------------
HT_T   = 0.085  // fractional reversible GFR fall at full V2R blockade [CAL: Boertien 2013 -7.8 mL/min]
HT_A   = 0.04   // at full ACE inhibition [ASSUMED]
HT_E   = 0.06   // everolimus (mTORi haemodynamic / proteinuric effect) [CAL: Walz 2010 eGFR -8.9 vs -7.7]
HBP    = 0.025  // per 10 mmHg SBP change (autoregulation) [ASSUMED]
K_H    = 0.0139 // 1/h [ASSUMED]

// ---- nephron loss ----------------------------------------------------------
KN     = 0.0104 // 1/year nephron loss at INJ = 1 [CAL: REPRISE placebo -3.61, CRISP]
PI     = 2.0    // exponent of TKV/1000 in injury [CAL: CRISP TKV > 1500 mL]
FG     = 0.80   // share of injury driven by ongoing cyst growth [CAL: REPRISE -2.34 vs -3.61]
KBP    = 0.004  // 1/year per 10 mmHg SBP above 120 [ASSUMED]
K_INJ  = 0.000463 // 1/h (90-day time constant) [ASSUMED]

$CMT GUT_T CEN_T PER_T GUT_E CEN_E DEP_S CEN_S GUT_A CEN_A
AVP CAMP MTOR UOSM ANG2 SBP HEMO CYST INJ NEPH LCYST

$MAIN
// somatostatin analogue PK by product
// octreotide LAR [LIT order; release t1/2 ~12 d]
double KR_S = 0.0025;
double CL_S = 10;
double V_S = 30;
double EC50_S = 0.8;
double F_S = 0.6;
if (SSA_DRUG == 2) { KR_S = 0.0012; CL_S = 23; V_S = 15; EC50_S = 1.5; F_S = 0.75; } // lanreotide autogel [LIT order; t1/2 ~25 d]
F_DEP_S = F_S;
F_GUT_A = F_A;
double KVP = KV_PAR;
if (KVP > 0.4 * TKV0) KVP = 0.4 * TKV0;   // small kidneys: parenchyma at most 40 %
double CYST0 = TKV0 - KVP;
double KG = log(1.0 + GR) / 8766.0;   // 1/h cyst growth (GR = untreated annual cyst-volume growth)
double KGL = log(1.0 + LGR) / 8766.0;
double A2_0 = pow(TKV0 / 1000.0, RT);
double SBPB = SBP0 - SA * (A2_0 - 1.0);
double GN0 = GN25 - GNAGE * ((AGE0 > 25) ? AGE0 - 25 : 0);
double INJ0 = pow(TKV0 / 1000.0, PI);
AVP_0 = 1; CAMP_0 = 1; MTOR_0 = 1; UOSM_0 = UOSM0; ANG2_0 = A2_0; SBP_0 = SBP0;
HEMO_0 = 1; CYST_0 = CYST0; INJ_0 = INJ0; NEPH_0 = EGFR0 / GN0; LCYST_0 = LCYST0;

$ODE
double age = AGE0 + SOLVERTIME / 8766.0;
double GN = GN25 - GNAGE * ((age > 25) ? age - 25 : 0);
double TKV = KVP + CYST;
// PK
double ABS_T = KA_T * GUT_T / (1.0 + GUT_T / GSAT_T);
dxdt_GUT_T = -ABS_T;
dxdt_CEN_T = ABS_T - CL_T / VC_T * CEN_T - Q_T / VC_T * CEN_T + Q_T / VP_T * PER_T;
dxdt_PER_T = Q_T / VC_T * CEN_T - Q_T / VP_T * PER_T;
double CT = CEN_T / VC_T * 1000.0;
dxdt_GUT_E = -KA_E * GUT_E;
dxdt_CEN_E = KA_E * GUT_E - CL_E / V_E * CEN_E;
double CE = CEN_E / V_E * 1000.0;
dxdt_DEP_S = -KR_S * DEP_S;
dxdt_CEN_S = KR_S * DEP_S - CL_S / V_S * CEN_S;
double CS = CEN_S / V_S * 1000.0;
double CLA = CL_A * NEPH * HEMO * GN / 100.0;   // lisinopril is renally cleared
if (CLA < 0.3) CLA = 0.3;
dxdt_GUT_A = -KA_A * GUT_A;
dxdt_CEN_A = KA_A * GUT_A - CLA / V_A * CEN_A;
double CA = CEN_A / V_A * 1000.0;
// occupancies
double CTH = pow(CT > 0 ? CT : 0, HILL_T);
double OCC_T = CTH / (CTH + pow(EC50_T, HILL_T));
double OCC_E = CE > 0 ? CE / (CE + EC50_E) : 0;
double OCC_S = CS > 0 ? CS / (CS + EC50_S) : 0;
double OCC_A = CA > 0 ? IMAX_A * CA / (CA + EC50_A) : 0;
// signalling
double AVPT = exp(-W_AVP * WATER) * (1.0 + AVPFB * OCC_T);
dxdt_AVP = K_AVP * (AVPT - AVP);
double V2A = AVP * (1.0 - OCC_T);
dxdt_CAMP = K_CAMP * (((1.0 - FV2) + FV2 * V2A) * (1.0 - SMAX * OCC_S) - CAMP);
dxdt_MTOR = K_MTOR * ((1.0 - CM + CM * CAMP) * (1.0 - EMAX_E * OCC_E) - MTOR);
double V2S = V2A * (1.0 + KU) / (V2A + KU);
dxdt_UOSM = K_U * (UMIN + (UOSM0 - UMIN) * V2S - UOSM);
// RAAS, BP, haemodynamics
dxdt_ANG2 = K_A2 * (pow(TKV / 1000.0, RT) * (1.0 - OCC_A) - ANG2);
dxdt_SBP = K_SBP * (SBPB + SA * (ANG2 - 1.0) - BPADD - SBP);
double HT = (1.0 - HT_T * OCC_T) * (1.0 - HT_A * OCC_A / IMAX_A) * (1.0 - HT_E * OCC_E) *
            (1.0 + HBP * (SBP - SBP0) / 10.0);
dxdt_HEMO = K_H * (HT - HEMO);
// cyst growth and nephron loss
double G = (WB + WC * CAMP + WM * MTOR) * (1.0 + BPG * (SBP - SBP0) / 10.0);
if (G < 0) G = 0;
dxdt_CYST = KG * G * CYST;
double FGe = FG * FGI; if (FGe > 1) FGe = 1;
dxdt_INJ = K_INJ * ((FGe * G + (1.0 - FGe)) * pow(TKV / 1000.0, PI) - INJ);
double BPX = (SBP > 120) ? (SBP - 120) / 10.0 : 0;
dxdt_NEPH = -NEPH * (KN * KNI * INJ + KBP * BPX) / 8766.0;
dxdt_LCYST = KGL * LCYST * (1.0 - EL * OCC_S);

$TABLE
double AGE = AGE0 + TIME / 8766.0;
double GNt = GN25 - GNAGE * ((AGE > 25) ? AGE - 25 : 0);
double TKVt = KVP + CYST;
double HTTKV = TKVt / 1.75;
double EGFR = GNt * NEPH * HEMO;
double EGFR_S = GNt * NEPH;          // washout-equivalent (structural) eGFR
double C_TLV = CEN_T / VC_T * 1000.0;
double C_EVR = CEN_E / V_E * 1000.0;
double C_SSA = CEN_S / V_S * 1000.0;
double C_LIS = CEN_A / V_A * 1000.0;
double CTHt = pow(C_TLV > 0 ? C_TLV : 0, HILL_T);
double V2OCC = 100.0 * CTHt / (CTHt + pow(EC50_T, HILL_T));
double UVOL = OSMEX / UOSM + WATER;   // L/day
double UOSM24 = OSMEX / UVOL;          // measured 24-h urine osmolality
double GROWTH = (WB + WC * CAMP + WM * MTOR) * (1.0 + BPG * (SBP - SBP0) / 10.0);
double TKVGR = 100.0 * (exp(log(1.0 + GR) * GROWTH * CYST / TKVt) - 1.0); // %/year instantaneous
double LIVER = LPAR + LCYST;
double COPEPTIN = AVP;

$CAPTURE AGE TKVt HTTKV EGFR EGFR_S C_TLV C_EVR C_SSA C_LIS V2OCC UVOL UOSM24 GROWTH TKVGR LIVER COPEPTIN
'

## -----------------------------------------------------------------------------
## Load / compile (cached)
## -----------------------------------------------------------------------------
adpkd_load <- function(cache = file.path(tempdir(), "adpkd_mrg")) {
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  m <- mcode_cache("adpkd_v2", adpkd_code, project = cache, quiet = TRUE)
  m <- update(m, rtol = 1e-7, atol = 1e-9, maxsteps = 200000)
  m
}

## -----------------------------------------------------------------------------
## Dosing. reg is a list with any of
##   tlv = c(am, pm)        tolvaptan split dose (mg), PM dose 8 h after AM
##   evr = mg               everolimus twice daily (mg per dose)
##   ssa = mg               SSA LAR every 28 days (drug chosen by SSA_DRUG)
##   lis = mg               lisinopril once daily
##   start_day, stop_day    treatment window (days; default whole run)
## -----------------------------------------------------------------------------
adpkd_events <- function(reg = list(), years = 3) {
  end_h <- years * HPY
  s0 <- if (is.null(reg$start_day)) 0 else reg$start_day * 24
  s1 <- if (is.null(reg$stop_day)) end_h else min(end_h, reg$stop_day * 24)
  n <- function(ii, off = 0) max(0, floor((s1 - s0 - off - 1e-6) / ii))
  e <- list()
  add <- function(cmt, amt, time, ii) {
    if (amt > 0 && time < s1) e[[length(e) + 1]] <<- data.frame(
      time = time, cmt = cmt, amt = amt, ii = ii, addl = n(ii, time - s0), evid = 1)
  }
  if (!is.null(reg$tlv)) { add("GUT_T", reg$tlv[1], s0, 24); if (length(reg$tlv) > 1) add("GUT_T", reg$tlv[2], s0 + 8, 24) }
  if (!is.null(reg$evr)) { add("GUT_E", reg$evr, s0, 12) }
  if (!is.null(reg$ssa)) { add("DEP_S", reg$ssa, s0, 672) }
  if (!is.null(reg$lis)) { add("GUT_A", reg$lis, s0, 24) }
  if (!length(e)) return(NULL)
  d <- do.call(rbind, e)
  d[order(d$time), ]
}

## Single patient run. par: named list of parameters. Output every `delta` h.
adpkd_run <- function(mod, par = list(), reg = list(), years = 3, delta = 24 * 7, add = numeric(0)) {
  m <- if (length(par)) param(mod, par) else mod
  e <- adpkd_events(reg, years)
  tg <- sort(unique(c(seq(0, years * HPY, by = delta), add)))
  o <- if (is.null(e)) mrgsim_df(m, add = tg, end = -1) else
    mrgsim_df(m, data = cbind(ID = 1, e), add = tg, end = -1, obsonly = TRUE)
  o$year <- o$time / HPY
  o
}

## -----------------------------------------------------------------------------
## Patient archetypes (t = 0 values)
## -----------------------------------------------------------------------------
ADPKD_PATIENTS <- list(
  tempo   = list(label = "TEMPO 3:4-like (39 y, TKV 1.7 L, eGFR 81, Mayo 1D)",
                 par = list(AGE0 = 39, TKV0 = 1700, GR = 0.065, EGFR0 = 81, SBP0 = 128)),
  reprise = list(label = "REPRISE-like (47 y, TKV 2.4 L, eGFR 41, Mayo 1D)",
                 par = list(AGE0 = 47, TKV0 = 2400, GR = 0.059, EGFR0 = 41, SBP0 = 130, UOSM0 = 400)),
  early   = list(label = "Early disease (28 y, TKV 0.8 L, eGFR 105, Mayo 1C)",
                 par = list(AGE0 = 28, TKV0 = 800, GR = 0.047, EGFR0 = 105, SBP0 = 126)),
  rapid   = list(label = "Rapid progressor (32 y, TKV 2.2 L, eGFR 85, Mayo 1E)",
                 par = list(AGE0 = 32, TKV0 = 2200, GR = 0.094, EGFR0 = 85, SBP0 = 134)),
  pld     = list(label = "Massive PLD (45 y, TKV 1.5 L, eGFR 60, liver 4.6 L)",
                 par = list(AGE0 = 45, TKV0 = 1500, GR = 0.053, EGFR0 = 60, SBP0 = 128, LCYST0 = 2800))
)

## -----------------------------------------------------------------------------
## Scenarios (prebuilt regimens)
## -----------------------------------------------------------------------------
ADPKD_SCENARIOS <- list(
  none       = list(label = "1 Untreated (standard care)", reg = list()),
  tlv_low    = list(label = "2 Tolvaptan 45/15 mg", reg = list(tlv = c(45, 15))),
  tlv_high   = list(label = "3 Tolvaptan 90/30 mg", reg = list(tlv = c(90, 30))),
  evr        = list(label = "4 Everolimus 2.5 mg bid", reg = list(evr = 2.5)),
  lan        = list(label = "5 Lanreotide 120 mg q28d", reg = list(ssa = 120), par = list(SSA_DRUG = 2)),
  oct        = list(label = "6 Octreotide LAR 40 mg q28d", reg = list(ssa = 40), par = list(SSA_DRUG = 1)),
  lis        = list(label = "7 Lisinopril 20 mg", reg = list(lis = 20)),
  lis_low    = list(label = "8 Lisinopril 20 mg + low BP target", reg = list(lis = 20), par = list(BPADD = 11)),
  water      = list(label = "9 High water intake (+1.0 L/day)", reg = list(), par = list(WATER = 1.0)),
  tlv_lis    = list(label = "10 Tolvaptan 90/30 + lisinopril 20 mg", reg = list(tlv = c(90, 30), lis = 20)),
  tlv_lan    = list(label = "11 Tolvaptan 90/30 + lanreotide 120 mg", reg = list(tlv = c(90, 30), ssa = 120), par = list(SSA_DRUG = 2))
)

adpkd_scenario <- function(mod, key, patient = "tempo", years = 3, delta = 24 * 7, extra = list()) {
  s <- ADPKD_SCENARIOS[[key]]
  par <- modifyList(modifyList(ADPKD_PATIENTS[[patient]]$par, if (is.null(s$par)) list() else s$par), extra)
  o <- adpkd_run(mod, par, s$reg, years, delta)
  o$scenario <- s$label
  o
}

adpkd_simulate_scenarios <- function(mod = adpkd_load(), patient = "tempo", years = 3, keys = names(ADPKD_SCENARIOS)) {
  do.call(rbind, lapply(keys, function(k) adpkd_scenario(mod, k, patient, years)))
}

adpkd_scenario_summary <- function(mod = adpkd_load(), patient = "tempo", years = 3) {
  d <- adpkd_simulate_scenarios(mod, patient, years)
  do.call(rbind, lapply(split(d, d$scenario), function(x) {
    f <- x[1, ]; l <- x[nrow(x), ]
    data.frame(scenario = f$scenario,
               TKV_growth_pct_y = round(100 * ((l$TKVt / f$TKVt)^(1 / years) - 1), 2),
               eGFR_end = round(l$EGFR, 1),
               eGFR_struct_slope = round((l$EGFR_S - f$EGFR_S) / years, 2),
               SBP_end = round(l$SBP, 1),
               Uosm24_end = round(l$UOSM24),
               urine_L_day = round(l$UVOL, 1),
               liver_mL = round(l$LIVER))
  })) -> s
  s[order(as.numeric(sub(" .*", "", s$scenario))), ]
}

## -----------------------------------------------------------------------------
## Virtual populations (t = 0 characteristics of each trial)
## -----------------------------------------------------------------------------
adpkd_vpop <- function(n, trial = "tempo", seed = 11) {
  set.seed(seed)
  tn <- function(m, s, lo, hi) pmin(hi, pmax(lo, rnorm(n, m, s)))
  ln <- function(med, sd, lo = 0, hi = Inf) pmin(hi, pmax(lo, med * exp(rnorm(n, 0, sd))))
  base <- function(age, tkv, gr, egfr, sbp, uosm) data.frame(
    ID = seq_len(n), AGE0 = age, TKV0 = tkv, GR = gr, EGFR0 = egfr, SBP0 = sbp, UOSM0 = uosm,
    KNI = ln(1, 0.35), FGI = 1)
  v <- switch(trial,
    # TEMPO 3:4: 18-50 y, TKV >= 750 mL, eCrCl >= 60; mean TKV 1692, growth 5.5 %/y
    tempo = base(tn(39, 7, 18, 50), ln(1450, 0.5, 750, 7000), ln(0.059, 0.45, 0.01, 0.20),
                 tn(81, 20, 45, 140), tn(128, 12, 100, 160), tn(500, 120, 250, 900)),
    # REPRISE: eGFR 25-65, age 18-65, Mayo 1C-1E
    reprise = base(tn(47, 8, 18, 65), ln(2200, 0.45, 800, 8000), ln(0.059, 0.35, 0.03, 0.15),
                   tn(41, 10.5, 25, 65), tn(130, 12, 100, 165), tn(420, 100, 250, 800)),
    # HALT-PKD A: 15-49 y, eGFR > 60, hypertensive; median TKV ~1000 mL
    halta = base(tn(37, 8, 15, 49), ln(1000, 0.55, 300, 5000), ln(0.087, 0.40, 0.01, 0.20),
                 tn(91, 17, 60, 140), tn(126, 10, 105, 160), tn(500, 120, 250, 900)),
    # Walz 2010: everolimus, median age 44, eGFR ~55, TKV ~1900 mL
    walz = base(tn(44, 9, 18, 65), ln(1900, 0.45, 750, 7000), ln(0.065, 0.40, 0.01, 0.15),
                tn(56, 17, 25, 120), tn(130, 12, 100, 165), tn(450, 110, 250, 900)),
    # SUISSE (Serra 2010): 18-40 y, CrCl >= 70, median TKV ~950 mL
    suisse = base(tn(31, 6, 18, 40), ln(950, 0.5, 300, 4000), ln(0.053, 0.45, 0.01, 0.15),
                  tn(95, 16, 70, 140), tn(127, 10, 105, 160), tn(500, 120, 250, 900)),
    # ALADIN: eGFR >= 40, mean age 37, TKV ~2000 mL
    aladin = base(tn(37, 9, 18, 65), ln(1800, 0.5, 500, 7000), ln(0.077, 0.45, 0.01, 0.20),
                  tn(83, 22, 40, 140), tn(128, 12, 100, 165), tn(500, 120, 250, 900)),
    # DIPAK 1: 18-60 y, eGFR 30-60, mean age 48
    dipak = base(tn(48.4, 7.3, 18, 60), ln(2000, 0.45, 750, 8000), ln(0.059, 0.40, 0.01, 0.15),
                 tn(50, 8, 30, 60), tn(131, 12, 100, 165), tn(430, 100, 250, 800)),
    # PREVENT-ADPKD: htTKV class 1B-1E, eGFR >= 30; placebo growth 7.8 %/y
    prevent = base(tn(41, 10, 18, 67), ln(1300, 0.5, 400, 6000), ln(0.083, 0.40, 0.02, 0.20),
                   tn(76, 22, 30, 140), tn(127, 12, 100, 165), tn(520, 120, 250, 900)),
    # CRISP: 15-46 y, CrCl >= 70, mean TKV 1060 mL; 5.27 +/- 3.92 %/y
    crisp = base(tn(32, 9, 15, 46), ln(900, 0.55, 300, 5000), ln(0.053, 0.60, 0.005, 0.25),
                 tn(94, 20, 60, 150), tn(124, 12, 100, 160), tn(520, 120, 250, 900)),
    # LOCKCYST (van Keimpema 2009): polycystic liver, mean liver 4.6 L
    lockcyst = cbind(base(tn(49, 8, 25, 70), ln(1200, 0.5, 300, 5000), ln(0.047, 0.4, 0.005, 0.15),
                          tn(75, 20, 30, 130), tn(128, 12, 100, 160), tn(480, 100, 250, 900)),
                     LCYST0 = ln(2800, 0.6, 300, 9000)),
    stop("unknown trial")
  )
  v
}

## Run a virtual trial. Returns one row per patient with baseline and end values.
adpkd_trial <- function(mod, vp, reg = list(), years = 3, par = list(), obs_years = NULL, ref_day = 0) {
  if (is.null(obs_years)) obs_years <- years
  m <- if (length(par)) param(mod, par) else mod
  times <- sort(unique(c(0, ref_day * 24, obs_years * HPY)))
  e <- adpkd_events(reg, years)
  if (is.null(e)) {
    o <- mrgsim_df(m, idata = vp, add = times, end = -1)
  } else {
    d <- do.call(rbind, lapply(vp$ID, function(i) cbind(ID = i, e)))
    o <- mrgsim_df(m, data = d, idata = vp, add = times, end = -1, obsonly = TRUE)
  }
  o
}

## Summaries used by the validation
tkv_rate <- function(o, y) {   # mean annualised % TKV growth (per patient geometric)
  b <- o[o$time == 0, ]; e <- o[abs(o$time - y * HPY) < 1, ]
  100 * ((e$TKVt / b$TKVt)^(1 / y) - 1)
}
d_at <- function(o, var, y, from = 0) {  # per-patient change of var between from and y years
  b <- o[abs(o$time - from * HPY) < 1, var]; e <- o[abs(o$time - y * HPY) < 1, var]
  e - b
}

## -----------------------------------------------------------------------------
## Validation against literature targets -> adpkd_calibration.csv
## -----------------------------------------------------------------------------
adpkd_validate <- function(mod = adpkd_load(), write = TRUE, verbose = TRUE, n_vp = 300,
                           file = file.path(if (exists(".adpkd_dir")) .adpkd_dir else
                             (if (dir.exists("adpkd")) "adpkd" else "."), "adpkd_calibration.csv")) {
  T <- list()
  tgt <- function(group, target, model, lo, hi, observed, source, use = "prediction") {
    T[[length(T) + 1]] <<- data.frame(group = group, target = target, model = signif(model, 4), lo = lo, hi = hi,
                                      observed = observed, source = source, use = use,
                                      pass = is.finite(model) && model >= lo && model <= hi)
  }
  hp <- ADPKD_PATIENTS$tempo$par

  ## ---- 0. structure: untreated fast states stay at their initial values ----
  u <- adpkd_run(mod, hp, list(), years = 0.25, delta = 24)
  drift <- max(abs(u$CAMP - 1), abs(u$MTOR - 1), abs(u$AVP - 1), abs(u$HEMO - 1),
               abs(u$UOSM - hp$UOSM0 %||% 480) / 480, abs(u$SBP - u$SBP[1]) / 128)
  tgt("Structure", "Max drift of fast states, untreated 90 d (relative)", drift, 0, 0.02, "steady state", "model check", "structural")

  ## ---- 1. tolvaptan PK (healthy volunteers, single dose) ----
  sd1 <- function(mg) {
    o <- adpkd_run(mod, hp, list(tlv = mg, stop_day = 0.5), years = 3 / 365.25, delta = 0.1)
    o
  }
  cm <- sapply(c(15, 30, 60, 120), function(d) max(sd1(d)$C_TLV))
  obs <- c(102, 245.5, 323.9, 587.1)
  for (i in 1:4) tgt("PK tolvaptan", sprintf("Cmax after %d mg single dose (ng/mL)", c(15, 30, 60, 120)[i]),
                     cm[i], obs[i] * 0.65, obs[i] * 1.35, sprintf("%.0f (healthy Chinese males)", obs[i]), "Liu 2025", "calibration")
  o60 <- sd1(60)
  tgt("PK tolvaptan", "Tmax 60 mg (h)", o60$time[which.max(o60$C_TLV)], 1.5, 4.5, "2-4 h", "Shoaf 2012; label")
  auc <- function(mg) { o <- sd1(mg); sum(diff(o$time) * (head(o$C_TLV, -1) + tail(o$C_TLV, -1)) / 2) }
  tgt("PK tolvaptan", "AUC 120 mg / AUC 30 mg (dose-proportional AUC)", auc(120) / auc(30), 3.6, 4.4, "~4 (proportional)", "Shoaf 2007; Liu 2025", "structural")
  tgt("PK tolvaptan", "Cmax 120 mg / Cmax 30 mg (less than proportional)", cm[4] / cm[2], 1.8, 3.2, "2.4", "Liu 2025; Shoaf 2007", "calibration")
  q <- adpkd_run(mod, hp, list(tlv = 60, stop_day = 7), years = 8 / 365.25, delta = 0.25)
  a1 <- with(q[q$time <= 24, ], sum(diff(time) * (head(C_TLV, -1) + tail(C_TLV, -1)) / 2))
  a7 <- with(q[q$time >= 144 & q$time <= 168, ], sum(diff(time) * (head(C_TLV, -1) + tail(C_TLV, -1)) / 2))
  tgt("PK tolvaptan", "AUC accumulation ratio, 60 mg QD day 7 / day 1", a7 / a1, 1.05, 1.45, "1.2", "Liu 2025", "calibration")

  ## ---- 2. tolvaptan PD (TEMPO-like patient, steady state week 3) ----
  pd <- function(reg) adpkd_run(mod, hp, reg, years = 22 / 365.25, delta = 0.5)
  daymean <- function(o, v) mean(o[o$time >= 480 & o$time < 504, v])
  p0 <- pd(list()); p1 <- pd(list(tlv = c(45, 15))); p3 <- pd(list(tlv = c(90, 30)))
  tgt("PD tolvaptan", "24-h urine volume untreated (L/day)", daymean(p0, "UVOL"), 1.3, 2.3, "~1.5-2 L/day", "Devuyst 2017 (baseline Uosm)", "structural")
  tgt("PD tolvaptan", "24-h urine volume on 90/30 mg (L/day)", daymean(p3, "UVOL"), 4, 7.5, "several L/day; 2-4-fold", "Shoaf 2007; Boertien 2015", "calibration")
  tgt("PD tolvaptan", "24-h urine volume ratio 45/15 vs 90/30", daymean(p1, "UVOL") / daymean(p3, "UVOL"), 0.7, 0.97, "dose-dependent, plateau >= 60 mg", "Kim 2011")
  tr <- function(o) o$UOSM24[which.min(abs(o$time - 480))]  # pre-AM-dose (trough) day 21
  tgt("PD tolvaptan", "Trough (pre-dose) urine osmolality on 45/15 mg (mOsm/kg)", tr(p1), 150, 330, "most < 300 on treatment", "Devuyst 2017", "calibration")
  tgt("PD tolvaptan", "Mean V2R occupancy over the day, 90/30 mg (%)", daymean(p3, "V2OCC"), 80, 99, "near-continuous blockade intended", "Torres 2012 (split-dose rationale)")
  tgt("PD tolvaptan", "Plasma AVP / copeptin rise on 90/30 mg (fold)", daymean(p3, "AVP"), 1.2, 1.8, "rises", "Shoaf 2007; Boertien 2015")
  gf <- function(o) o$HEMO[which.min(abs(o$time - 504))]
  tgt("PD tolvaptan", "Reversible GFR change at 3 weeks, 90/30 mg (%)", 100 * (gf(p3) - 1), -10, -4, "-7.8 mL/min of ~100 (-4 to -9 %)", "Boertien 2013", "calibration")

  ## ---- 3. everolimus PK ----
  pe <- adpkd_run(mod, hp, list(evr = 2.5), years = 21 / 365.25, delta = 0.5)
  tgt("PK everolimus", "Trough on 2.5 mg bid, day 14 (ng/mL)", pe$C_EVR[which.min(abs(pe$time - 335.9))], 3, 8, "target 3-8", "Walz 2010", "calibration")

  ## ---- 4. lisinopril ----
  pl <- adpkd_run(mod, hp, list(lis = 20), years = 0.25, delta = 24)
  tgt("PD lisinopril", "SBP fall on lisinopril 20 mg at 8 weeks (mmHg)", tail(pl$SBP, 1) - pl$SBP[1], -16, -8, "~ -10 to -14 (ACE inhibitor class)", "Schrier 2014", "calibration")

  ## ---- 5. natural history ----
  nh <- function(gr, age0 = 20) {
    tkv0 <- 150 * 1.75 * (1 + gr)^age0           # Mayo class equation htTKV0 = 150 mL/m
    # cyst-volume growth ~1.18 x the class TKV growth (non-cystic parenchyma dilutes TKV growth)
    o <- adpkd_run(mod, list(AGE0 = age0, TKV0 = tkv0, GR = 1.18 * gr, EGFR0 = 115, SBP0 = 125), list(), years = 60, delta = 24 * 91)
    i <- which(o$EGFR < 15)[1]
    list(o = o, eskd = if (is.na(i)) 100 else o$AGE[i])
  }
  n1d <- nh(0.0525); n1c <- nh(0.0375); n1b <- nh(0.0225); n1e <- nh(0.075)
  tgt("Natural history", "Age at ESKD, Mayo 1D (5.25 %/y; PKD1-truncating-like)", n1d$eskd, 50, 62, "median 55 (PKD1 truncating)", "Cornec-Le Gall 2013", "calibration")
  tgt("Natural history", "Age at ESKD, Mayo 1C (3.75 %/y; PKD1 non-truncating-like)", n1c$eskd, 60, 76, "median 67", "Cornec-Le Gall 2013")
  tgt("Natural history", "Age at ESKD, Mayo 1B (2.25 %/y; PKD2-like)", n1b$eskd, 72, 100, "median 79 (PKD2)", "Cornec-Le Gall 2013")
  tgt("Natural history", "Age at ESKD, Mayo 1E (7.5 %/y)", n1e$eskd, 38, 52, "1E: 10-y ESKD 67 %", "Irazabal 2015")
  e40 <- n1d$o$EGFR[which.min(abs(n1d$o$AGE - 30))]
  tgt("Natural history", "eGFR at age 30, Mayo 1D", e40, 85, 120, "preserved until TKV ~1.5 L", "Grantham 2006")

  vp <- adpkd_vpop(n_vp, "crisp")
  cr <- adpkd_trial(mod, vp, list(), 3)
  g <- tkv_rate(cr, 3)
  tgt("CRISP (Grantham 2006)", "TKV growth, untreated (%/y)", mean(g), 4.3, 6.3, "5.27 +/- 3.92", "Grantham 2006", "calibration")
  tgt("CRISP (Grantham 2006)", "TKV increase over 3 y (mL)", mean(d_at(cr, "TKVt", 3)), 140, 270, "204 +/- 246", "Grantham 2006")
  big <- cr$TKVt[cr$time == 0] > 1500
  tgt("CRISP (Grantham 2006)", "eGFR slope if TKV > 1500 mL (mL/min/y)", mean(d_at(cr, "EGFR", 3)[big]) / 3, -6.5, -2.5, "-4.33 +/- 8.07", "Grantham 2006", "calibration")
  tgt("CRISP (Grantham 2006)", "eGFR slope if TKV <= 1500 mL (mL/min/y)", mean(d_at(cr, "EGFR", 3)[!big]) / 3, -2.5, 0, "~ stable", "Grantham 2006")

  ## ---- 6. TEMPO 3:4 ----
  vp <- adpkd_vpop(n_vp, "tempo")
  tp <- adpkd_trial(mod, vp, list(), 3, ref_day = 21)
  tt <- adpkd_trial(mod, vp, list(tlv = c(90, 30)), 3, ref_day = 21)
  gp <- mean(tkv_rate(tp, 3)); gt <- mean(tkv_rate(tt, 3))
  tgt("TEMPO 3:4 (Torres 2012)", "TKV growth placebo (%/y)", gp, 4.9, 6.1, "5.5 (5.1-6.0)", "Torres 2012", "calibration")
  tgt("TEMPO 3:4 (Torres 2012)", "TKV growth tolvaptan (%/y)", gt, 2.3, 3.3, "2.8 (2.5-3.1)", "Torres 2012", "calibration")
  sp <- mean(d_at(tp, "EGFR", 3, from = 21 / 365.25)) / (3 - 21 / 365.25)
  st <- mean(d_at(tt, "EGFR", 3, from = 21 / 365.25)) / (3 - 21 / 365.25)
  tgt("TEMPO 3:4 (Torres 2012)", "Relative reduction of on-treatment kidney-function slope (%)", 100 * (1 - st / sp), 20, 45, "31 % (1/SCr -2.61 vs -3.81)", "Torres 2012")

  ## ---- 7. REPRISE ----
  vp <- adpkd_vpop(n_vp, "reprise")
  rp <- adpkd_trial(mod, vp, list(), 1)
  rt <- adpkd_trial(mod, vp, list(tlv = c(90, 30)), 1)
  sp <- mean(d_at(rp, "EGFR_S", 1)); st <- mean(d_at(rt, "EGFR_S", 1))
  tgt("REPRISE (Torres 2017)", "eGFR change placebo, off-drug (mL/min/1.73 m2/y)", sp, -4.1, -3.1, "-3.61 (-4.08 to -3.14)", "Torres 2017", "calibration")
  tgt("REPRISE (Torres 2017)", "eGFR change tolvaptan, off-drug (mL/min/1.73 m2/y)", st, -2.81, -1.87, "-2.34 (-2.81 to -1.87)", "Torres 2017", "calibration")
  tgt("REPRISE (Torres 2017)", "Difference tolvaptan - placebo", st - sp, 0.86, 1.68, "1.27 (0.86-1.68)", "Torres 2017")

  ## ---- 8. HALT-PKD A (low vs standard BP target, both on RAAS blockade) ----
  vp <- adpkd_vpop(n_vp, "halta")
  hs <- adpkd_trial(mod, vp, list(lis = 20), 5)
  hl <- adpkd_trial(mod, vp, list(lis = 20), 5, par = list(BPADD = 11))
  tgt("HALT-PKD A (Schrier 2014)", "TKV growth, standard BP target (%/y)", mean(tkv_rate(hs, 5)), 5.6, 7.6, "6.6", "Schrier 2014", "calibration")
  tgt("HALT-PKD A (Schrier 2014)", "TKV growth, low BP target (%/y)", mean(tkv_rate(hl, 5)), 4.8, 6.4, "5.6", "Schrier 2014")
  tgt("HALT-PKD A (Schrier 2014)", "SBP difference low - standard (mmHg)", mean(hl$SBP[hl$time > 0]) - mean(hs$SBP[hs$time > 0]), -14, -8, "~ -11 (achieved)", "Schrier 2014", "calibration")
  tgt("HALT-PKD A (Schrier 2014)", "eGFR change difference at 5 y, low - standard (mL/min)", mean(d_at(hl, "EGFR", 5)) - mean(d_at(hs, "EGFR", 5)), -3, 3, "no significant difference", "Schrier 2014")

  ## ---- 9. mTOR inhibitors ----
  vp <- adpkd_vpop(n_vp, "walz")
  wp <- adpkd_trial(mod, vp, list(), 2, obs_years = c(1, 2))
  we <- adpkd_trial(mod, vp, list(evr = 2.5), 2, obs_years = c(1, 2))
  tgt("Everolimus (Walz 2010)", "TKV increase at 1 y, placebo (mL)", mean(d_at(wp, "TKVt", 1)), 110, 205, "157", "Walz 2010", "calibration")
  tgt("Everolimus (Walz 2010)", "TKV increase at 1 y, everolimus (mL)", mean(d_at(we, "TKVt", 1)), 70, 135, "102", "Walz 2010", "calibration")
  tgt("Everolimus (Walz 2010)", "TKV increase at 2 y, everolimus / placebo", mean(d_at(we, "TKVt", 2)) / mean(d_at(wp, "TKVt", 2)), 0.6, 0.9, "230 / 301 = 0.76", "Walz 2010")
  tgt("Everolimus (Walz 2010)", "eGFR change at 2 y, everolimus - placebo (mL/min)", mean(d_at(we, "EGFR", 2)) - mean(d_at(wp, "EGFR", 2)), -3, 0.5, "-8.9 vs -7.7 (-1.2, P = 0.15)", "Walz 2010", "calibration")
  vp <- adpkd_vpop(n_vp, "suisse")
  sp <- adpkd_trial(mod, vp, list(), 1.5)
  se <- adpkd_trial(mod, vp, list(evr = 0.4), 1.5)  # sirolimus trough ~1.5-2.5 ng/mL ~ low mTORi exposure
  tgt("Sirolimus (Serra 2010)", "Median TKV at 18 mo, low-exposure mTORi / control (%)",
      100 * median(se$TKVt[se$time > 0]) / median(sp$TKVt[sp$time > 0]), 97, 105, "102 % (99-105)", "Serra 2010")

  ## ---- 10. somatostatin analogues ----
  vp <- adpkd_vpop(n_vp, "dipak")
  dp <- adpkd_trial(mod, vp, list(), 2.5, par = list(SSA_DRUG = 2))
  dl <- adpkd_trial(mod, vp, list(ssa = 120), 2.5, par = list(SSA_DRUG = 2))
  tgt("DIPAK 1 (Meijer 2018)", "TKV growth control (%/y)", mean(tkv_rate(dp, 2.5)), 4.8, 6.3, "5.56", "Meijer 2018", "calibration")
  tgt("DIPAK 1 (Meijer 2018)", "TKV growth lanreotide (%/y)", mean(tkv_rate(dl, 2.5)), 3.5, 4.8, "4.15", "Meijer 2018", "calibration")
  tgt("DIPAK 1 (Meijer 2018)", "eGFR slope difference lanreotide - control (mL/min/y)",
      (mean(d_at(dl, "EGFR", 2.5)) - mean(d_at(dp, "EGFR", 2.5))) / 2.5, -0.71, 0.56, "-0.08 (-0.71 to 0.56)", "Meijer 2018")
  vp <- adpkd_vpop(n_vp, "aladin")
  ap <- adpkd_trial(mod, vp, list(), 3, par = list(SSA_DRUG = 1), obs_years = c(1, 3))
  ao <- adpkd_trial(mod, vp, list(ssa = 40), 3, par = list(SSA_DRUG = 1), obs_years = c(1, 3))
  tgt("ALADIN (Caroli 2013)", "TKV increase at 1 y, octreotide / placebo", mean(d_at(ao, "TKVt", 1)) / mean(d_at(ap, "TKVt", 1)), 0.15, 0.6, "46 / 144 mL = 0.32", "Caroli 2013")
  tgt("ALADIN (Caroli 2013)", "TKV increase at 3 y, octreotide / placebo", mean(d_at(ao, "TKVt", 3)) / mean(d_at(ap, "TKVt", 3)), 0.3, 0.85, "220 / 454 mL = 0.48 (n.s.)", "Caroli 2013")
  vp <- adpkd_vpop(n_vp, "lockcyst")
  lp <- adpkd_trial(mod, vp, list(), 24 * 7 / 365.25, par = list(SSA_DRUG = 2))
  ll <- adpkd_trial(mod, vp, list(ssa = 120), 24 * 7 / 365.25, par = list(SSA_DRUG = 2))
  lr <- function(o) { b <- o$LIVER[o$time == 0]; e <- o$LIVER[o$time > 0]; 100 * mean(e / b - 1) }
  tgt("LOCKCYST (van Keimpema 2009)", "Liver volume change 24 wk, placebo (%)", lr(lp), 0.8, 2.4, "+1.6", "van Keimpema 2009", "calibration")
  tgt("LOCKCYST (van Keimpema 2009)", "Liver volume change 24 wk, lanreotide (%)", lr(ll), -4, -1.8, "-2.9", "van Keimpema 2009", "calibration")
  tgt("LOCKCYST (van Keimpema 2009)", "Kidney volume change 24 wk, lanreotide - placebo (%)",
      100 * mean(ll$TKVt[ll$time > 0] / ll$TKVt[ll$time == 0] - lp$TKVt[lp$time > 0] / lp$TKVt[lp$time == 0]), -6, -0.3, "-1.5 vs +3.4 (ADPKD subgroup)", "van Keimpema 2009")
  pt <- adpkd_trial(mod, adpkd_vpop(100, "lockcyst", seed = 5), list(tlv = c(90, 30)), 1)
  pu <- adpkd_trial(mod, adpkd_vpop(100, "lockcyst", seed = 5), list(), 1)
  tgt("Mechanism", "Liver volume change at 1 y, tolvaptan - untreated (%)",
      100 * mean(pt$LIVER[pt$time > 0] / pt$LIVER[pt$time == 0] - pu$LIVER[pu$time > 0] / pu$LIVER[pu$time == 0]), -0.5, 0.5,
      "no effect (no V2R on cholangiocytes)", "van Keimpema 2009; Torres 2012", "structural")

  ## ---- 11. PREVENT-ADPKD (prescribed water) ----
  vp <- adpkd_vpop(n_vp, "prevent")
  wa <- adpkd_trial(mod, vp, list(), 3)
  ww <- adpkd_trial(mod, vp, list(), 3, par = list(WATER = 0.35))
  tgt("PREVENT-ADPKD (Rangan 2022)", "24-h urine osmolality difference (mOsm/kg)", mean(ww$UOSM24[ww$time > 0]) - mean(wa$UOSM24[wa$time > 0]), -127, -54, "-91 (-127 to -54)", "Rangan 2022", "calibration")
  tgt("PREVENT-ADPKD (Rangan 2022)", "TKV growth, ad libitum (%/y)", mean(tkv_rate(wa, 3)), 6.6, 9.0, "7.8 (6.6-9.0)", "Rangan 2022")
  tgt("PREVENT-ADPKD (Rangan 2022)", "TKV growth difference, prescribed - ad libitum (%/y)", mean(tkv_rate(ww, 3)) - mean(tkv_rate(wa, 3)), -2.37, 0.44, "-0.97 (-2.37 to 0.44)", "Rangan 2022")

  res <- do.call(rbind, T)
  if (verbose) {
    op <- options(width = 220); on.exit(options(op))
    print(res[, c("group", "target", "model", "lo", "hi", "observed", "pass", "use")], right = FALSE, row.names = FALSE)
    cat(sprintf("\n%d / %d targets within range\n", sum(res$pass), nrow(res)))
  }
  if (write) write.csv(res, file, row.names = FALSE)
  invisible(res)
}

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

if (sys.nframe() == 0L && !interactive()) {
  mod <- adpkd_load()
  t0 <- Sys.time()
  adpkd_validate(mod)
  op <- options(width = 200)
  print(adpkd_scenario_summary(mod), right = FALSE, row.names = FALSE)
  options(op)
  cat("elapsed:", format(Sys.time() - t0), "\n")
}
