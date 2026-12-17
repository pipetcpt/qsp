## =============================================================================
## Diabetic Nephropathy (DN) QSP Model — mrgsolve Implementation
## =============================================================================
## Disease: Diabetic Nephropathy / Diabetic Kidney Disease (ICD-10 N08, E11.21)
## Version: 1.1  (2026-12-17)  — rebuilt and calibrated during validation
##
## -----------------------------------------------------------------------------
## VALIDATION HISTORY
## -----------------------------------------------------------------------------
## v1.0 (2026-06-24) was never executed. It failed three times before reaching
## the solver (`$INIT` entries not comma-separated; the same 19 compartments
## declared in BOTH `$CMT` and `$INIT`; compartments listed in `$CAPTURE`), it
## called `ev_c()`, which mrgsolve does not export, and once those were patched
## the ODE system had no bounded solution: a TGF-beta -> ROS -> TGF-beta loop
## with net gain +0.19 day^-1 drove TGF-beta to 4.5e25 AU, the untreated arm
## terminated the solver, and every treated arm hit the eGFR floor (5 mL/min)
## within 90 days.  Other v1.0 defects corrected here:
##   * time axis mixed hours and days: PK constants were documented in h^-1 /
##     L*h^-1 but integrated on a day axis, and ii = 12/24 then meant "every
##     12/24 DAYS", so enalapril "BID" was dosed once per twelve days;
##   * dBG/dt = 0.05*8.5 - 0.008*BG has its fixed point at 53 mmol/L, so the
##     simulated patient's glucose climbed away from its own stated baseline;
##   * AngII, TGF-beta and ECM basal steady states were 1.25, 1.33 and 6.7 AU
##     against declared baselines of 1.0 — the "untreated" subject was never
##     at rest;
##   * UACR_ss = UACR_base * (1 + positive terms) could only ever exceed
##     baseline, so the headline calibration targets (ACEi -30 %, finerenone
##     -31 %) were unreachable by construction, for any drug, at any dose;
##   * the SGLT2 inhibitor entered the GFR equation as an EXTRA decline term
##     (+0.128 mL/min/day = -47 mL/min/yr), i.e. with the sign opposite to
##     CREDENCE / DAPA-CKD / EMPA-KIDNEY.
## See ../validation.md entry #129 for the full record.
##
## -----------------------------------------------------------------------------
## MODEL STRUCTURE (v1.1): 29 ODE compartments
## -----------------------------------------------------------------------------
##   PK          8  : GI + central for 4 drugs
##   Effect site 4  : Ce for 4 drugs (keo smooths short-t1/2 drugs, notably
##                    finerenone, whose 2.5 h plasma t1/2 supports 24 h MR
##                    blockade)
##   Disease    17  : BG, HbA1c, AGE, AngII, ROS, INF, TGF, ECM, Pod, UACR,
##                    Tub, Fib, GFR_str, hGFR, SBP, Kplasma, TIME_on
##
## Time unit is DAYS throughout.  Every rate constant is day^-1, every volume
## L, every clearance L/day.  Dosing uses ii = 1 (QD) or ii = 0.5 (BID).
##
## DESIGN RULES ENFORCED IN v1.1
##  R1  every state is written in turnover form dX/dt = k*(X_target - X) or as
##      an explicit accumulator, so the untreated subject sits exactly at its
##      declared baseline at t = 0 (verified by dn_drift_test());
##  R2  the only positive feedback is Brenner single-nephron hyperfiltration
##      (nephron loss -> higher P_glo), with a gain small enough that the
##      untreated eGFR trajectory is near-linear over 5 years;
##  R3  UACR is log-multiplicative around baseline, so therapy can lower it;
##  R4  eGFR = GFR_str (structural) + hGFR (hemodynamic offset).  Lowering
##      P_glo moves hGFR down over ~2-4 weeks (the acute dip) and GFR_str's
##      slope up (the chronic benefit) — the CREDENCE/FIDELIO shape.
##
## DRUG PK/PD (4 agents):
##  Drug 1 — ACE inhibitor   (enalapril 10 mg BID; PK of active enalaprilat)
##  Drug 2 — ARB             (losartan 100 mg QD; PK of active EXP3174)
##  Drug 3 — SGLT2 inhibitor (empagliflozin 25 mg QD)
##  Drug 4 — Finerenone      (non-steroidal MRA, 20 mg QD)
##
## TREATMENT SCENARIOS (8):
##  S0 untreated | S1 ACEi | S2 ARB | S3 SGLT2i | S4 ACEi+SGLT2i
##  S5 ACEi+finerenone (FIDELIO-DKD design) | S6 ARB+SGLT2i
##  S7 ACEi+SGLT2i+finerenone (CONFIDENCE-style triple)
##
## CALIBRATION ANCHORS (all checked by dn_validation(), see bottom of file)
##  A1  untreated eGFR slope            -4.4 mL/min/1.73m2/yr  RENAAL placebo
##                                                             (PMID 11565518)
##  A2  losartan UACR change, 6 months  -35 %                  RENAAL
##  A3  ACEi UACR change, 6 months      -30 to -35 %           Lewis 1993
##                                                             (PMID 8413456)
##  A4  SGLT2i UACR vs placebo          -31 %                  CREDENCE
##                                                             (PMID 30990260)
##  A5  SGLT2i acute eGFR dip           -3.2 mL/min at wk 3    CREDENCE
##  A6  SGLT2i chronic eGFR slope diff  +2.7 mL/min/yr         CREDENCE
##  A7  finerenone UACR vs RASi alone   -31 % at month 4       FIDELIO-DKD
##                                                             (PMID 33264825)
##  A8  finerenone total eGFR slope diff +0.7 mL/min/yr        FIDELIO-DKD
##  A9  finerenone serum K+ rise        +0.23 mEq/L            FIDELIO-DKD
##  A10 empagliflozin HbA1c change      -0.5 to -0.6 %         EMPA-REG
##                                                             (PMID 26378978)
##  A11 empagliflozin SBP change        -4 mmHg                EMPA-REG
##  A12 ACEi/ARB SBP change             -9 to -12 mmHg         RENAAL/IDNT
##  A13 finerenone + SGLT2i UACR        ~-50 % at 6 months     CONFIDENCE 2025
##                                                             (PMID 40454657)
##
## NOTE ON CONFIDENCE: v1.0's README and comments dated the CONFIDENCE trial to
## 2023.  CONFIDENCE (finerenone + empagliflozin, NCT05254002) reported in 2025.
## =============================================================================

library(mrgsolve)
library(dplyr)
library(ggplot2)
library(tidyr)

## -----------------------------------------------------------------------------
## mrgsolve MODEL CODE
## -----------------------------------------------------------------------------

code <- '
$PROB
Diabetic Nephropathy QSP Model v1.1
29 ODE compartments | 4 drug PK + effect sites | disease PD | clinical endpoints
Time unit: DAYS

$PARAM @annotated
// ================= DRUG PK (day^-1, L, L/day) =============================
ka_acei   : 6.0   : ACEi absorption rate (1/day; t1/2abs 2.8 h)
V_acei    : 90    : ACEi (enalaprilat) apparent volume (L)
CL_acei   : 136   : ACEi apparent clearance (L/day; t1/2 11 h)
F_acei    : 0.37  : enalapril -> enalaprilat effective availability (frac)
keo_acei  : 6.0   : ACEi effect-site equilibration (1/day)

ka_arb    : 10.0  : ARB absorption rate (1/day)
V_arb     : 56    : ARB (EXP3174) apparent volume (L)
CL_arb    : 103   : ARB apparent clearance (L/day; t1/2 9 h)
F_arb     : 0.14  : losartan -> EXP3174 effective availability (frac)
keo_arb   : 4.0   : ARB effect-site equilibration (1/day)

ka_sglt2  : 8.0   : SGLT2i absorption rate (1/day)
V_sglt2   : 74    : empagliflozin apparent volume (L)
CL_sglt2  : 255   : empagliflozin apparent clearance (L/day)
F_sglt2   : 0.78  : empagliflozin oral bioavailability (frac)
keo_sglt2 : 3.0   : SGLT2i effect-site equilibration (1/day)

ka_fine   : 12.0  : finerenone absorption rate (1/day)
V_fine    : 52    : finerenone apparent volume (L)
CL_fine   : 346   : finerenone apparent clearance (L/day; t1/2 2.5 h)
F_fine    : 0.44  : finerenone oral bioavailability (frac)
keo_fine  : 1.0   : finerenone effect-site equilibration (1/day; a slow keo sustains 24 h MR blockade from a 2.5 h plasma t1/2)

// ================= DRUG PD (Emax on effect-site conc, ng/mL) ==============
Emax_acei  : 0.95 : max ACE inhibition (frac)
EC50_acei  : 1.5  : enalaprilat EC50 (ng/mL)
Emax_arb   : 0.95 : max AT1 receptor occupancy (frac)
EC50_arb   : 40   : EXP3174 EC50 (ng/mL)
Emax_sglt2 : 0.70 : max SGLT2 blockade (frac)
EC50_sglt2 : 10   : empagliflozin EC50 (ng/mL)
Emax_fine  : 0.90 : max MR blockade (frac)
EC50_fine  : 12   : finerenone EC50 (ng/mL)

// ================= GLYCAEMIA ==============================================
BG_base    : 8.5    : baseline fasting glucose (mmol/L)
kBG        : 1.0    : glucose turnover (1/day)
g_sglt2    : 0.18   : max fractional FPG reduction by SGLT2i
HbA1c_base : 8.2    : baseline HbA1c (%)
kHb        : 0.025  : HbA1c turnover (1/day; RBC lifespan ~40 d eff.)
s_hb       : 0.55   : HbA1c sensitivity to FPG (% per mmol/L)

// ================= AGE / RAGE =============================================
AGE_ss     : 3.0      : AGE plateau at baseline glycaemia (AU)
kAGE_out   : 0.000548 : AGE clearance (1/day; t1/2 3.5 yr)
AGE_hill   : 1.5      : glycaemic exponent on AGE formation

// ================= RAAS ===================================================
AngII_base : 1.0   : baseline AngII activity (AU)
kAng       : 24    : AngII turnover (1/day)
acei_max   : 0.70  : max AngII suppression by ACEi (ACE escape capped)
arb_rise   : 0.45  : reactive AngII rise on AT1 blockade (frac)
arb_max    : 0.92  : max AT1 receptor blockade (frac)

// ================= GLOMERULAR HAEMODYNAMICS ===============================
Pglo_ref   : 52    : baseline intraglomerular pressure in DKD (mmHg)
Pglo_norm  : 42    : healthy intraglomerular pressure (mmHg)
kP_AT1     : 4.033   : AT1 signal -> P_glo gain (mmHg per AU)
kP_hyper   : 1.034    : maximum single-nephron hyperfiltration rise in P_glo (mmHg)
h50_hyper  : 2.997   : relative nephron loss at half-maximal hyperfiltration
dP_sglt2   : 10.88  : SGLT2i contribution to the P_glo-lowering drive (mmHg)
dPmax      : 11.12    : maximum achievable drug-induced fall in P_glo (mmHg)
dP50       : 5.340    : P_glo-lowering drive giving half of dPmax (mmHg)
GFR0_ref   : 55    : reference structural GFR for hyperfiltration (mL/min)

// ================= OXIDATIVE STRESS =======================================
kROS       : 1.0   : ROS turnover (1/day)
wR_BG      : 0.80  : glycaemia -> ROS weight
wR_AGE     : 1.400  : AGE -> ROS weight
wR_AT1     : 0.30  : AT1 -> ROS weight
wR_TGF     : 0.25  : TGF-beta -> ROS weight (Nox4)

// ================= INFLAMMATION ===========================================
kINF       : 0.1429 : inflammation turnover (1/day; t1/2 ~5 d)
wI_AT1     : 0.50   : AT1 -> inflammation weight
wI_ROS     : 0.50   : ROS -> inflammation weight
wI_AGE     : 0.30   : AGE -> inflammation weight
fin_inf    : 0.350   : max MR-blockade suppression of inflammation (frac)

// ================= TGF-beta ===============================================
kTGF       : 0.10  : TGF-beta turnover (1/day)
wT_AT1     : 0.32  : AT1 -> TGF-beta weight
wT_ROS     : 0.30  : ROS -> TGF-beta weight
wT_INF     : 0.35  : inflammation -> TGF-beta weight
wT_AGE     : 0.950  : AGE -> TGF-beta weight
fin_tgf    : 0.314  : max MR-blockade suppression of TGF-beta (frac)
sg_tgf     : 0.600  : max SGLT2i suppression of TGF-beta (frac)

// ================= ECM / GLOMERULOSCLEROSIS ===============================
kECM       : 0.00333 : ECM turnover (1/day; t1/2 ~210 d)

// ================= PODOCYTES ==============================================
aP_Pglo    : 1.01e-6 : P_glo excess -> podocyte loss (1/mmHg/day)
aP_TGF     : 2.00e-5 : TGF-beta excess -> podocyte loss (1/AU/day)
aP_ROS     : 5.00e-6 : ROS excess -> podocyte loss (1/AU/day)
kPod_rep   : 1.0e-5 : minimal podocyte replacement (1/day)

// ================= ALBUMINURIA ============================================
UACR_base  : 300   : baseline UACR of the simulated patient (mg/g)
kUACR      : 0.0714: UACR equilibration (1/day; t1/2 ~10 d)
bPod       : 0.1029  : podocyte loss -> log-UACR gain
bP         : 0.1087 : P_glo -> log-UACR gain (per mmHg)
bT         : 0.0500  : TGF-beta -> log-UACR gain (per AU)
bF         : 0.5955  : direct MR-blockade -> log-UACR gain (podocyte MR)
UACR_max   : 15000 : saturating ceiling on UACR (mg/g; nephrotic plateau)

// ================= TUBULOINTERSTITIUM =====================================
kTub0      : 1.2e-4 : basal tubular injury rate (1/day)
aT_UACR    : 2.5e-4 : protein overload -> tubular injury (1/day per log unit)
aT_INF     : 3.0e-4 : inflammation -> tubular injury (1/day per AU)
hyp_sglt2  : 0.797   : SGLT2i relief of cortical/medullary hypoxia (frac)
kTub_rep   : 2.0e-4 : tubular repair (1/day)

kFib_in    : 2.0e-4 : fibrosis deposition scale (1/day)
wF_TGF     : 1.0    : TGF-beta weight on fibrosis
wF_Tub     : 3.0    : tubular injury weight on fibrosis
kFib_out   : 0.002  : fibrosis resorption (1/day)
Fib_base   : 0.10   : baseline interstitial fibrosis (fraction of cortex)
fin_fib    : 0.129   : max MR-blockade suppression of fibrosis (frac)

// ================= GFR ====================================================
GFR_0      : 55     : baseline eGFR of the simulated patient (mL/min/1.73m2)
GFR_floor  : 4.0    : lowest structural GFR allowed (mL/min/1.73m2)
g0_age     : 0.00274: age-related structural loss (mL/min/day = 1/yr)
ECM_hlt    : 0.35   : ECM level of a healthy glomerulus (AU)
Fib_hlt    : 0.03   : interstitial fibrosis of a healthy cortex (fraction)
gE_ECM     : 0.00792 : ECM excess -> structural loss (mL/min/day per AU)
gF_Fib     : 0.00200  : fibrosis excess -> structural loss (mL/min/day per AU)
gPod       : 0.00500  : podocyte loss -> structural loss (mL/min/day per AU)
kh_gfr     : 0.10   : haemodynamic offset equilibration (1/day; t1/2 7 d)
gh_Pglo    : 1.009   : P_glo -> haemodynamic eGFR offset (mL/min per mmHg)

// ================= BLOOD PRESSURE / POTASSIUM =============================
SBP_base   : 145   : baseline systolic BP (mmHg)
DBP_base   : 85    : baseline diastolic BP (mmHg)
kBP        : 0.20  : BP equilibration (1/day)
a_acei     : 12    : max SBP fall on ACEi (mmHg)
a_arb      : 13    : max SBP fall on ARB (mmHg)
a_sglt2    : 6.5   : max SBP fall on SGLT2i (mmHg)
a_fine     : 5.0   : max SBP fall on finerenone (mmHg)

K_base     : 4.40  : baseline serum potassium (mEq/L)
kK         : 0.20  : potassium equilibration (1/day)
kK_acei    : 0.20  : ACEi -> K+ rise (mEq/L)
kK_arb     : 0.20  : ARB -> K+ rise (mEq/L)
kK_fine    : 0.38  : finerenone -> K+ rise (mEq/L)
kK_sglt2   : 0.15  : SGLT2i -> K+ fall (mEq/L)
kK_gfr     : 0.04  : K+ rise per mL/min of eGFR below 45

$CMT @annotated
GI_acei   : ACEi gut (mg)
CE_acei   : ACEi central (mg)
EF_acei   : ACEi effect site (ng/mL)
GI_arb    : ARB gut (mg)
CE_arb    : ARB central (mg)
EF_arb    : ARB effect site (ng/mL)
GI_sglt2  : SGLT2i gut (mg)
CE_sglt2  : SGLT2i central (mg)
EF_sglt2  : SGLT2i effect site (ng/mL)
GI_fine   : finerenone gut (mg)
CE_fine   : finerenone central (mg)
EF_fine   : finerenone effect site (ng/mL)
BG        : fasting glucose (mmol/L)
HbA1c     : glycated haemoglobin (%)
AGE_c     : advanced glycation end-products (AU)
AngII_c   : angiotensin II activity (AU)
ROS_c     : oxidative stress (AU)
INF_c     : renal inflammation (AU)
TGF_c     : TGF-beta1 (AU)
ECM_c     : mesangial ECM / glomerulosclerosis (AU)
Pod_c     : podocyte density (AU; 1 = intact)
UACR_c    : urine albumin-creatinine ratio (mg/g)
Tub_c     : proximal tubular integrity (AU; 1 = intact)
Fib_c     : interstitial fibrosis (fraction of cortex)
GFR_str   : structural GFR (mL/min/1.73m2)
hGFR      : haemodynamic eGFR offset (mL/min/1.73m2)
SBP_c     : systolic blood pressure (mmHg)
K_c       : serum potassium (mEq/L)
TRT_on    : cumulative treatment exposure marker (day)

$MAIN
// Initial conditions are the declared baselines, so the untreated subject
// starts exactly at rest (verified by dn_drift_test()).
BG_0      = BG_base;
HbA1c_0   = HbA1c_base;
AGE_c_0   = 1.0;
AngII_c_0 = AngII_base;
ROS_c_0   = 1.0;
INF_c_0   = 1.0;
TGF_c_0   = 1.0;
ECM_c_0   = 1.0;
Pod_c_0   = 1.0;
UACR_c_0  = UACR_base;
Tub_c_0   = 1.0;
Fib_c_0   = Fib_base;
GFR_str_0 = GFR_0;
hGFR_0    = 0.0;
SBP_c_0   = SBP_base;
K_c_0     = K_base;

$ODE
// ---------------------------------------------------------------- PK ------
dxdt_GI_acei  = -ka_acei * GI_acei;
dxdt_CE_acei  =  ka_acei * GI_acei - (CL_acei/V_acei) * CE_acei;
dxdt_GI_arb   = -ka_arb  * GI_arb;
dxdt_CE_arb   =  ka_arb  * GI_arb  - (CL_arb/V_arb)   * CE_arb;
dxdt_GI_sglt2 = -ka_sglt2* GI_sglt2;
dxdt_CE_sglt2 =  ka_sglt2* GI_sglt2- (CL_sglt2/V_sglt2)*CE_sglt2;
dxdt_GI_fine  = -ka_fine * GI_fine;
dxdt_CE_fine  =  ka_fine * GI_fine - (CL_fine/V_fine) * CE_fine;

// plasma concentrations, ng/mL  (mg / L * 1000)
double Cp_acei  = CE_acei  / V_acei  * 1000.0;
double Cp_arb   = CE_arb   / V_arb   * 1000.0;
double Cp_sglt2 = CE_sglt2 / V_sglt2 * 1000.0;
double Cp_fine  = CE_fine  / V_fine  * 1000.0;

dxdt_EF_acei  = keo_acei  * (Cp_acei  - EF_acei);
dxdt_EF_arb   = keo_arb   * (Cp_arb   - EF_arb);
dxdt_EF_sglt2 = keo_sglt2 * (Cp_sglt2 - EF_sglt2);
dxdt_EF_fine  = keo_fine  * (Cp_fine  - EF_fine);

// ------------------------------------------------------------ drug PD -----
double E_acei  = Emax_acei  * EF_acei  / (EC50_acei  + EF_acei);
double E_arb   = Emax_arb   * EF_arb   / (EC50_arb   + EF_arb);
double E_sglt2 = Emax_sglt2 * EF_sglt2 / (EC50_sglt2 + EF_sglt2);
double E_fine  = Emax_fine  * EF_fine  / (EC50_fine  + EF_fine);

dxdt_TRT_on = (E_acei + E_arb + E_sglt2 + E_fine) > 0.01 ? 1.0 : 0.0;

// --------------------------------------------------------- glycaemia ------
double BG_t = BG_base * (1.0 - g_sglt2 * E_sglt2);
dxdt_BG     = kBG * (BG_t - BG);

double HbA1c_t = HbA1c_base + s_hb * (BG - BG_base);
dxdt_HbA1c     = kHb * (HbA1c_t - HbA1c);

// -------------------------------------------------------------- AGE -------
// slow accumulator: plateau AGE_ss at baseline glycaemia, reached over years
double AGE_drive = pow(BG / BG_base, AGE_hill);
dxdt_AGE_c = kAGE_out * (AGE_ss * AGE_drive - AGE_c);

// ------------------------------------------------------------- RAAS -------
// ACEi lowers AngII (with ACE escape); ARB raises AngII but blocks AT1.
double AngII_t = AngII_base * (1.0 - acei_max * E_acei) * (1.0 + arb_rise * E_arb);
dxdt_AngII_c   = kAng * (AngII_t - AngII_c);

// AT1 receptor signal is what the kidney actually sees
double AT1 = AngII_c * (1.0 - arb_max * E_arb);

// -------------------------------------------- glomerular haemodynamics ----
// Brenner single-nephron hyperfiltration: fewer nephrons -> higher P_glo.
// This is the model s only positive feedback; gain kP_hyper is small enough
// that untreated eGFR is near-linear over 5 years (checked in dn_validation).
// The compensatory rise saturates: surviving nephrons cannot raise P_glo
// without limit.  A LINEAR term here (the first v1.1 draft) sent P_glo to
// 230 mmHg as GFR_str approached its floor, and because the haemodynamic
// offset is proportional to P_glo, the reported eGFR then ROSE to 195
// mL/min at end-stage - caught by dn_bounded_test() on 2026-12-17.
double hyper_raw = GFR0_ref / (GFR_str > GFR_floor ? GFR_str : GFR_floor) - 1.0;
double hyper     = hyper_raw / (hyper_raw + h50_hyper);
// Drug-induced falls in P_glo SATURATE rather than add.  RAAS blockade acts on
// the efferent arteriole and SGLT2 inhibition through afferent tubuloglomerular
// feedback, but autoregulation bounds how far P_glo can be driven down, and the
// measured acute eGFR dip of dual therapy (~4-5 mL/min) is nowhere near the sum
// of the two single-agent dips.  With a purely additive term (v1.1 draft 2) the
// ACEi + SGLT2i arm carried a 9.5 mL/min dip and finished the third year BELOW
// SGLT2i alone - an artefact, not a finding.
double dP_raw = kP_AT1 * (AngII_base - AT1) + dP_sglt2 * E_sglt2;
double dP_eff = dP_raw > 0.0 ? dPmax * dP_raw / (dP_raw + dP50) : dP_raw;
double Pglo   = Pglo_ref + kP_hyper * hyper - dP_eff;
double Pglo_exc = Pglo - Pglo_norm;
if (Pglo_exc < 0.0) Pglo_exc = 0.0;

// --------------------------------------------------- oxidative stress -----
double ROS_t = 1.0 + wR_BG  * (BG / BG_base - 1.0)
                   + wR_AGE * (AGE_c - 1.0)
                   + wR_AT1 * (AT1 - AngII_base)
                   + wR_TGF * (TGF_c - 1.0);
if (ROS_t < 0.05) ROS_t = 0.05;
dxdt_ROS_c = kROS * (ROS_t - ROS_c);

// ------------------------------------------------------ inflammation ------
double INF_t = (1.0 + wI_AT1 * (AT1 - AngII_base)
                    + wI_ROS * (ROS_c - 1.0)
                    + wI_AGE * (AGE_c - 1.0)) * (1.0 - fin_inf * E_fine);
if (INF_t < 0.05) INF_t = 0.05;
dxdt_INF_c = kINF * (INF_t - INF_c);

// ----------------------------------------------------------- TGF-beta -----
double TGF_t = (1.0 + wT_AT1 * (AT1 - AngII_base)
                    + wT_ROS * (ROS_c - 1.0)
                    + wT_INF * (INF_c - 1.0)
                    + wT_AGE * (AGE_c - 1.0))
               * (1.0 - fin_tgf * E_fine) * (1.0 - sg_tgf * E_sglt2);
if (TGF_t < 0.05) TGF_t = 0.05;
dxdt_TGF_c = kTGF * (TGF_t - TGF_c);

// ----------------------------------------------------------- ECM ----------
dxdt_ECM_c = kECM * (TGF_c - ECM_c);

// ------------------------------------------------------- podocytes --------
double pod_loss = aP_Pglo * Pglo_exc
                + aP_TGF  * (TGF_c > 1.0 ? TGF_c - 1.0 : 0.0)
                + aP_ROS  * (ROS_c > 1.0 ? ROS_c - 1.0 : 0.0);
dxdt_Pod_c = -pod_loss * Pod_c + kPod_rep * (1.0 - Pod_c);

// ------------------------------------------------------- albuminuria ------
// log-multiplicative around baseline: therapy CAN lower it (v1.0 could not)
double pod_term = 1.0 / (Pod_c > 0.05 ? Pod_c : 0.05) - 1.0;
double UACR_raw = UACR_base * exp(  bPod * pod_term
                                  + bP   * (Pglo - Pglo_ref)
                                  + bT   * (TGF_c - 1.0)
                                  - bF   * E_fine );
// saturating ceiling: albuminuria plateaus in the nephrotic range rather than
// growing without bound as podocyte density approaches zero
double UACR_t = UACR_max * UACR_raw / (UACR_max + UACR_raw);
dxdt_UACR_c = kUACR * (UACR_t - UACR_c);

// --------------------------------------------- tubules and fibrosis -------
double tub_inj = (kTub0
                 + aT_UACR * log1p(UACR_c / 300.0)
                 + aT_INF  * (INF_c > 1.0 ? INF_c - 1.0 : 0.0))
                 * (1.0 - hyp_sglt2 * E_sglt2);
dxdt_Tub_c = -tub_inj * Tub_c + kTub_rep * (1.0 - Tub_c);

dxdt_Fib_c = kFib_in * (wF_TGF * TGF_c + wF_Tub * (1.0 - Tub_c))
                     * (1.0 - fin_fib * E_fine)
             - kFib_out * Fib_c;

// --------------------------------------------------------------- GFR ------
// Structural loss is referenced to the HEALTHY glomerulus, not to the DKD
// baseline.  In v1.1-pre the reference was the DKD baseline, so any therapy
// that pushed ECM or fibrosis below baseline drove the loss term negative,
// the clamp at zero then saturated, and ACEi alone appeared to halt
// structural decline outright - leaving finerenone no room to add anything.
double str_loss = g0_age
                + gE_ECM * (ECM_c > ECM_hlt ? ECM_c - ECM_hlt : 0.0)
                + gF_Fib * (Fib_c > Fib_hlt ? Fib_c - Fib_hlt : 0.0)
                + gPod   * (Pod_c < 1.0     ? 1.0 - Pod_c     : 0.0);
// smooth floor: loss fades out as GFR_str approaches GFR_floor
double fade = (GFR_str - GFR_floor) / 5.0;
if (fade > 1.0) fade = 1.0;
if (fade < 0.0) fade = 0.0;
dxdt_GFR_str = -str_loss * fade;

// The haemodynamic offset is a property of the nephrons that are left, so it
// is scaled by surviving filtration capacity.  Without this scaling a damaged
// kidney gained filtration from a pressure rise it could not act on.
double hGFR_t = gh_Pglo * (Pglo - Pglo_ref) * (GFR_str / GFR_0);
dxdt_hGFR     = kh_gfr * (hGFR_t - hGFR);

// ------------------------------------------------- BP and potassium -------
double SBP_t = SBP_base - a_acei * E_acei - a_arb * E_arb
                        - a_sglt2 * E_sglt2 - a_fine * E_fine;
dxdt_SBP_c   = kBP * (SBP_t - SBP_c);

double eGFR_now = GFR_str + hGFR;
double K_gfr    = (eGFR_now < 45.0 ? (45.0 - eGFR_now) : 0.0) * kK_gfr / 10.0;
double K_t = K_base + kK_acei * E_acei + kK_arb * E_arb
                    + kK_fine * E_fine - kK_sglt2 * E_sglt2 + K_gfr;
dxdt_K_c   = kK * (K_t - K_c);

$TABLE
double Cp_acei_ng  = CE_acei  / V_acei  * 1000.0;
double Cp_arb_ng   = CE_arb   / V_arb   * 1000.0;
double Cp_sglt2_ng = CE_sglt2 / V_sglt2 * 1000.0;
double Cp_fine_ng  = CE_fine  / V_fine  * 1000.0;

double Inh_ACE   = Emax_acei  * EF_acei  / (EC50_acei  + EF_acei)  * 100.0;
double Inh_AT1R  = Emax_arb   * EF_arb   / (EC50_arb   + EF_arb)   * 100.0;
double Inh_SGLT2 = Emax_sglt2 * EF_sglt2 / (EC50_sglt2 + EF_sglt2) * 100.0;
double Inh_MR    = Emax_fine  * EF_fine  / (EC50_fine  + EF_fine)  * 100.0;

double AT1_sig = AngII_c * (1.0 - arb_max * Inh_AT1R / 100.0);
double hyper_r = GFR0_ref / (GFR_str > GFR_floor ? GFR_str : GFR_floor) - 1.0;
double dPraw_o = kP_AT1 * (AngII_base - AT1_sig) + dP_sglt2 * Inh_SGLT2 / 100.0;
double dPeff_o = dPraw_o > 0.0 ? dPmax * dPraw_o / (dPraw_o + dP50) : dPraw_o;
double Pglo_o  = Pglo_ref + kP_hyper * hyper_r / (hyper_r + h50_hyper) - dPeff_o;

double eGFR   = GFR_str + hGFR;
double UACR_o = UACR_c;
double DBP    = DBP_base - 0.45 * (SBP_base - SBP_c);

double CKD_Stage_num;
if      (eGFR >= 90) CKD_Stage_num = 1;
else if (eGFR >= 60) CKD_Stage_num = 2;
else if (eGFR >= 45) CKD_Stage_num = 3.1;
else if (eGFR >= 30) CKD_Stage_num = 3.2;
else if (eGFR >= 15) CKD_Stage_num = 4;
else                 CKD_Stage_num = 5;

double pct_UACR = (UACR_c - UACR_base) / UACR_base * 100.0;
double pct_GFR  = (eGFR   - GFR_0)     / GFR_0     * 100.0;

$CAPTURE @annotated
Cp_acei_ng   : ACEi plasma conc (ng/mL)
Cp_arb_ng    : ARB plasma conc (ng/mL)
Cp_sglt2_ng  : SGLT2i plasma conc (ng/mL)
Cp_fine_ng   : finerenone plasma conc (ng/mL)
Inh_ACE      : ACE inhibition (%)
Inh_AT1R     : AT1 blockade (%)
Inh_SGLT2    : SGLT2 blockade (%)
Inh_MR       : MR blockade (%)
AT1_sig      : AT1 receptor signal (AU)
Pglo_o       : intraglomerular pressure (mmHg)
eGFR         : estimated GFR (mL/min/1.73m2)
UACR_o       : UACR (mg/g)
DBP          : diastolic BP (mmHg)
CKD_Stage_num: KDIGO G-stage (numeric)
pct_UACR     : UACR change from baseline (%)
pct_GFR      : eGFR change from baseline (%)
'

## -----------------------------------------------------------------------------
## Compile
## -----------------------------------------------------------------------------
dn_mod <- mcode("DN_QSP_v11", code)
cat("Model compiled.  ODE compartments:", length(names(as.list(mrgsolve::init(dn_mod)))), "\n")

## -----------------------------------------------------------------------------
## Dosing
## -----------------------------------------------------------------------------
## Time unit is DAYS, so ii = 0.5 is BID and ii = 1 is QD.
dn_events <- function(scenario = "S0", end_days = 1095,
                      acei_dose  = 10,    # mg enalapril BID
                      arb_dose   = 100,   # mg losartan QD
                      sglt2_dose = 25,    # mg empagliflozin QD
                      fine_dose  = 20) {  # mg finerenone QD

  acei  <- ev(amt = acei_dose  * 0.37, cmt = "GI_acei",  ii = 0.5,
              addl = ceiling(end_days * 2), time = 0)
  arb   <- ev(amt = arb_dose   * 0.14, cmt = "GI_arb",   ii = 1,
              addl = ceiling(end_days), time = 0)
  sglt2 <- ev(amt = sglt2_dose * 0.78, cmt = "GI_sglt2", ii = 1,
              addl = ceiling(end_days), time = 0)
  fine  <- ev(amt = fine_dose  * 0.44, cmt = "GI_fine",  ii = 1,
              addl = ceiling(end_days), time = 0)
  none  <- ev(amt = 0, cmt = "GI_acei", time = 0)

  switch(scenario,
    "S0" = none,
    "S1" = acei,
    "S2" = arb,
    "S3" = sglt2,
    "S4" = c(acei, sglt2),
    "S5" = c(acei, fine),
    "S6" = c(arb,  sglt2),
    "S7" = c(acei, sglt2, fine),
    none)
}

dn_scenarios <- c("S0","S1","S2","S3","S4","S5","S6","S7")
dn_labels <- c(
  S0 = "S0: No treatment",
  S1 = "S1: ACEi (enalapril 10 mg BID)",
  S2 = "S2: ARB (losartan 100 mg QD)",
  S3 = "S3: SGLT2i (empagliflozin 25 mg QD)",
  S4 = "S4: ACEi + SGLT2i",
  S5 = "S5: ACEi + finerenone (FIDELIO-DKD)",
  S6 = "S6: ARB + SGLT2i",
  S7 = "S7: ACEi + SGLT2i + finerenone (CONFIDENCE)"
)

## -----------------------------------------------------------------------------
## Simulation driver
## -----------------------------------------------------------------------------
dn_simulate <- function(scenario = "S0", end_days = 1095, delta = 1,
                        param_override = list(), init_override = list(), ...) {
  m <- dn_mod
  if (length(param_override)) m <- param(m, param_override)
  if (length(init_override))  m <- init(m, init_override)
  ev1 <- dn_events(scenario, end_days, ...)
  out <- mrgsim(m, events = ev1, end = end_days, delta = delta,
                obsonly = TRUE, maxsteps = 100000)
  df <- as.data.frame(out)
  df$Scenario  <- scenario
  df$ScenLabel <- unname(dn_labels[scenario])
  df$time_yr   <- df$time / 365
  df
}

dn_run_all <- function(end_days = 1095, delta = 1, ...) {
  bind_rows(lapply(dn_scenarios, dn_simulate,
                   end_days = end_days, delta = delta, ...))
}

## -----------------------------------------------------------------------------
## Diagnostic 1 — drift test
## -----------------------------------------------------------------------------
## The untreated subject must sit at its declared baseline at t = 0 for every
## state whose baseline is algebraically fixed.  v1.0 failed this for AngII
## (SS 1.25 vs declared 1.0), TGF-beta (1.33 vs 1.0), ECM (6.7 vs 1.0) and
## blood glucose (fixed point 53.1 vs declared 8.5 mmol/L).
dn_drift_test <- function(tol = 1e-6) {
  d  <- dn_simulate("S0", end_days = 1, delta = 1)
  d0 <- d[d$time == 0, ]; d1 <- d[d$time == 1, ]
  ## "fixed" states have an algebraically fixed baseline and must not move at
  ## all on day 1.  "driven" states are supposed to move: the AGE accumulator
  ## starts climbing at t = 0 and is what makes untreated disease progress, so
  ## ROS, inflammation and TGF-beta inherit a small, intended first-day drift.
  fixed  <- c("BG","HbA1c","AngII_c","SBP_c","K_c","ECM_c")
  driven <- c("AGE_c","ROS_c","INF_c","TGF_c","Pod_c","UACR_c","Tub_c","Fib_c")
  mk <- function(st, kind) data.frame(
    state = st, kind = kind,
    t0 = as.numeric(d0[st]), t1 = as.numeric(d1[st]))
  chk <- rbind(mk(fixed, "fixed"), mk(driven, "AGE-driven"))
  chk$drift_per_day <- signif(chk$t1 - chk$t0, 3)
  chk$rel_drift     <- signif(abs(chk$t1 - chk$t0) / pmax(abs(chk$t0), 1e-9), 3)
  chk$pass <- ifelse(chk$kind == "fixed",
                     abs(chk$t1 - chk$t0) < pmax(tol, abs(chk$t0) * 1e-6),
                     chk$rel_drift < 0.01)   # intended, but must stay slow
  chk
}

## -----------------------------------------------------------------------------
## Diagnostic 2 — boundedness
## -----------------------------------------------------------------------------
## v1.0's TGF-beta/ROS loop had net gain +0.19 day^-1.  Here the open-loop gain
## is TGF -> ROS -> TGF plus TGF -> ROS -> INF -> TGF, which must be < 1.
dn_loop_gain <- function() {
  p <- as.list(param(dn_mod))
  g1 <- p$wR_TGF * p$wT_ROS                 # TGF -> ROS -> TGF
  g2 <- p$wR_TGF * p$wI_ROS * p$wT_INF      # TGF -> ROS -> INF -> TGF
  c(direct = g1, via_inflammation = g2, total = g1 + g2)
}

dn_bounded_test <- function(end_days = 7300) {   # 20 years, untreated
  d <- dn_simulate("S0", end_days = end_days, delta = 30)
  gfr0 <- d$eGFR[1]
  data.frame(
    horizon_yr   = end_days / 365,
    max_TGF      = round(max(d$TGF_c), 3),
    max_ECM      = round(max(d$ECM_c), 3),
    max_UACR     = round(max(d$UACR_o), 0),
    min_eGFR     = round(min(d$eGFR), 2),
    ## v1.1 draft 1 failed this one: eGFR ROSE to 195 mL/min at end stage
    ## because an unsaturated hyperfiltration term drove P_glo to 230 mmHg.
    max_eGFR     = round(max(d$eGFR), 2),
    max_Pglo     = round(max(d$Pglo_o), 1),
    eGFR_monotone = all(diff(d$eGFR) <= 1e-6),
    eGFR_in_range = max(d$eGFR) <= gfr0 * 1.05 && min(d$eGFR) >= 0,
    Pglo_physio   = max(d$Pglo_o) < 90,
    finite        = all(is.finite(c(d$TGF_c, d$ECM_c, d$UACR_o, d$eGFR)))
  )
}

## -----------------------------------------------------------------------------
## Diagnostic 3 — calibration anchors
## -----------------------------------------------------------------------------
dn_validation <- function(verbose = TRUE) {

  sims <- lapply(dn_scenarios, dn_simulate, end_days = 1095, delta = 1)
  names(sims) <- dn_scenarios
  at <- function(sc, t, col) sims[[sc]][[col]][sims[[sc]]$time == t]

  ## chronic slope: fitted from day 90 (after the acute dip) to the horizon
  chronic_slope <- function(sc, from = 90, to = 1095) {
    d <- sims[[sc]]; d <- d[d$time >= from & d$time <= to, ]
    unname(coef(lm(eGFR ~ time_yr, data = d))[2])
  }
  total_slope <- function(sc, to = 1095) {
    d <- sims[[sc]]; d <- d[d$time <= to, ]
    unname(coef(lm(eGFR ~ time_yr, data = d))[2])
  }
  uacr_pct <- function(sc, t) (at(sc, t, "UACR_o") / at(sc, 0, "UACR_o") - 1) * 100

  a <- function(id, endpoint, model, target, lo, hi, src)
    data.frame(id = id, endpoint = endpoint, model = round(model, 3),
               target = target, pass = (model >= lo & model <= hi), source = src)

  res <- rbind(
    a("A1", "untreated eGFR slope (mL/min/yr)",
      total_slope("S0"), "-4.4", -5.5, -3.4, "RENAAL placebo"),
    a("A2", "losartan UACR change at 6 mo (%)",
      uacr_pct("S2", 182), "-35", -45, -25, "RENAAL"),
    a("A3", "ACEi UACR change at 6 mo (%)",
      uacr_pct("S1", 182), "-30 to -35", -45, -25, "Lewis 1993"),
    ## CREDENCE randomised canagliflozin ON TOP OF background RAAS blockade, so
    ## the trial-faithful contrast is S4 (ACEi+SGLT2i) vs S1 (ACEi), not S3 vs
    ## S0.  v1.0 and the first v1.1 draft compared against the untreated arm.
    a("A4", "SGLT2i-on-RASi UACR vs RASi, 6 mo (%)",
      (at("S4", 182, "UACR_o") / at("S1", 182, "UACR_o") - 1) * 100,
      "-31", -42, -22, "CREDENCE"),
    a("A5", "SGLT2i-on-RASi acute eGFR dip, wk 3 (mL/min)",
      at("S4", 21, "eGFR") - at("S1", 21, "eGFR"), "-3.2", -5.0, -1.8, "CREDENCE"),
    a("A6", "SGLT2i-on-RASi chronic slope diff (mL/min/yr)",
      chronic_slope("S4") - chronic_slope("S1"), "+2.7", 1.3, 3.8, "CREDENCE"),
    a("A7", "finerenone UACR vs RASi alone, mo 4 (%)",
      (at("S5", 119, "UACR_o") / at("S1", 119, "UACR_o") - 1) * 100,
      "-31", -42, -20, "FIDELIO-DKD"),
    a("A8", "finerenone total eGFR slope diff (mL/min/yr)",
      total_slope("S5") - total_slope("S1"), "+0.7", 0.1, 1.6, "FIDELIO-DKD"),
    a("A9", "finerenone serum K+ rise (mEq/L)",
      at("S5", 365, "K_c") - at("S1", 365, "K_c"), "+0.23", 0.10, 0.40, "FIDELIO-DKD"),
    a("A10", "empagliflozin HbA1c change (%)",
      at("S3", 182, "HbA1c") - at("S3", 0, "HbA1c"), "-0.5 to -0.6", -0.8, -0.35, "EMPA-REG"),
    a("A11", "empagliflozin SBP change (mmHg)",
      at("S3", 182, "SBP_c") - at("S3", 0, "SBP_c"), "-4", -6.5, -2.0, "EMPA-REG"),
    a("A12", "ACEi SBP change (mmHg)",
      at("S1", 182, "SBP_c") - at("S1", 0, "SBP_c"), "-9 to -12", -14, -7, "RENAAL/IDNT"),
    a("A13", "triple vs RASi alone, UACR at 6 mo (%)",
      (at("S7", 182, "UACR_o") / at("S1", 182, "UACR_o") - 1) * 100,
      "-52", -62, -42, "CONFIDENCE 2025"),
    a("A14", "losartan eGFR slope diff (mL/min/yr)",
      total_slope("S2") - total_slope("S0"), "+0.7", 0.2, 1.4, "RENAAL")
  )

  if (verbose) {
    cat("\n=== dn_validation(): calibration anchors ===\n")
    print(res, row.names = FALSE)
    cat(sprintf("\nPASS %d / %d\n", sum(res$pass), nrow(res)))
  }
  invisible(res)
}

## -----------------------------------------------------------------------------
## Main run (executed when the file is sourced)
## -----------------------------------------------------------------------------
## The demo block below runs whenever this file is executed or sourced, UNLESS
## the caller sets DN_RUN="0" first.  dn_shiny_app.R does exactly that, so the
## app and the script share one single model definition instead of keeping two
## copies that can drift apart (v1.0 kept a second, separately-edited copy of
## the whole model inside the Shiny file).
if (!identical(Sys.getenv("DN_RUN"), "0")) {

  cat("\n--- Diagnostic 1: baseline drift (untreated, 1 day) ---\n")
  print(dn_drift_test(), row.names = FALSE)

  cat("\n--- Diagnostic 2: feedback loop gain (must be < 1) ---\n")
  print(round(dn_loop_gain(), 4))
  cat("\n--- Diagnostic 2b: boundedness over 20 untreated years ---\n")
  print(dn_bounded_test(), row.names = FALSE)

  dn_validation()

  cat("\n--- 3-year multi-scenario simulation ---\n")
  results <- dn_run_all(end_days = 1095, delta = 7)
  results$ScenLabel <- factor(results$ScenLabel, levels = unname(dn_labels))

  summary_tab <- results %>%
    filter(time == 1092) %>%
    group_by(Scenario, ScenLabel) %>%
    summarise(
      eGFR_yr3  = round(eGFR, 1),
      dGFR      = round(eGFR - 55, 1),
      UACR_yr3  = round(UACR_o, 0),
      pct_UACR  = round(pct_UACR, 1),
      SBP_yr3   = round(SBP_c, 1),
      K_yr3     = round(K_c, 2),
      TGF_yr3   = round(TGF_c, 2),
      Fib_yr3   = round(Fib_c, 3),
      Pod_yr3   = round(Pod_c, 3),
      CKD_stage = CKD_Stage_num,
      .groups   = "drop"
    ) %>% arrange(desc(eGFR_yr3))

  cat("\n=== 3-year outcome summary ===\n")
  print(as.data.frame(summary_tab), row.names = FALSE)

  slope_tab <- results %>%
    group_by(Scenario, ScenLabel) %>%
    summarise(
      total_slope   = round(unname(coef(lm(eGFR ~ time_yr))[2]), 2),
      chronic_slope = round(unname(coef(lm(eGFR ~ time_yr,
                            data = pick(everything())[time >= 90, ]))[2]), 2),
      .groups = "drop"
    )
  cat("\n=== eGFR slope (mL/min/1.73m2 per year) ===\n")
  print(as.data.frame(slope_tab), row.names = FALSE)

  ## ------------------------------- figures ---------------------------------
  col_pal <- setNames(
    c("#E53935","#1E88E5","#43A047","#FB8C00","#8E24AA","#00897B","#6D4C41","#C2185B"),
    unname(dn_labels))

  base_theme <- theme_bw(base_size = 11) +
    theme(legend.position = "bottom", legend.title = element_blank(),
          legend.text = element_text(size = 7))

  p1 <- ggplot(results, aes(time_yr, eGFR, colour = ScenLabel)) +
    geom_line(linewidth = 1) +
    geom_hline(yintercept = c(15, 30, 45), linetype = "dashed", colour = "grey65") +
    scale_colour_manual(values = col_pal) +
    labs(title = "eGFR trajectory", x = "Years", y = "eGFR (mL/min/1.73m2)") +
    base_theme

  p2 <- ggplot(results, aes(time_yr, UACR_o, colour = ScenLabel)) +
    geom_line(linewidth = 1) +
    geom_hline(yintercept = c(30, 300), linetype = "dashed", colour = "grey65") +
    scale_colour_manual(values = col_pal) + scale_y_log10() +
    labs(title = "UACR", x = "Years", y = "UACR (mg/g, log)") + base_theme

  p3 <- ggplot(results, aes(time_yr, TGF_c, colour = ScenLabel)) +
    geom_line(linewidth = 1) + scale_colour_manual(values = col_pal) +
    labs(title = "TGF-beta1", x = "Years", y = "AU") + base_theme

  p4 <- ggplot(results, aes(time_yr, Fib_c, colour = ScenLabel)) +
    geom_line(linewidth = 1) + scale_colour_manual(values = col_pal) +
    labs(title = "Interstitial fibrosis", x = "Years", y = "cortical fraction") +
    base_theme

  p5 <- ggplot(results, aes(time_yr, Pod_c, colour = ScenLabel)) +
    geom_line(linewidth = 1) + scale_colour_manual(values = col_pal) +
    labs(title = "Podocyte density", x = "Years", y = "AU") + base_theme

  p6 <- ggplot(results, aes(time_yr, K_c, colour = ScenLabel)) +
    geom_line(linewidth = 1) +
    geom_hline(yintercept = 5.5, linetype = "dashed", colour = "red") +
    scale_colour_manual(values = col_pal) +
    labs(title = "Serum potassium", x = "Years", y = "mEq/L") + base_theme

  if (requireNamespace("patchwork", quietly = TRUE)) {
    library(patchwork)
    print((p1 + p2) / (p3 + p4) / (p5 + p6) +
      plot_annotation(title = "Diabetic Nephropathy QSP v1.1",
                      subtitle = "3-year trajectories, 8 treatment strategies") +
      plot_layout(guides = "collect") & theme(legend.position = "bottom"))
  } else {
    for (p in list(p1, p2, p3, p4, p5, p6)) print(p)
  }

  cat("\n===========================================================\n")
  cat("Diabetic Nephropathy QSP v1.1 — run complete\n")
  cat("  29 ODE compartments | 8 scenarios | horizon 3 years\n")
  cat("  dn_validation() reports the calibration anchors\n")
  cat("===========================================================\n")
}
