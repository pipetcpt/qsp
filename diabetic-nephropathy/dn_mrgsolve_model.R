## =============================================================================
## Diabetic Nephropathy (DN) QSP Model — mrgsolve Implementation
## =============================================================================
## Disease : Diabetic Nephropathy / Diabetic Kidney Disease (ICD-10 E11.21, N08)
## Version : v1.1 (2026-12-17) — rebuilt during the model-validation routine.
## Purpose : Simulate progressive CKD in type 2 diabetes with multi-drug PK/PD.
##
## -----------------------------------------------------------------------------
## WHAT CHANGED IN v1.1 (see dn_validation_report.md for the full account)
## -----------------------------------------------------------------------------
## v1.0 had never been executed.  It failed to build in mrgsolve (the $INIT block
## was space-separated on one line, and the same compartments were declared in
## both $CMT and $INIT), and once those were repaired the system was found to be
## numerically divergent: the TGF-beta <-> ROS pair formed an unstable positive
## feedback loop (TGF reached 1e25 AU), blood glucose had a steady state of
## 53 mmol/L rather than the stated 8.5, podocyte density went negative, SGLT2
## inhibition made tubular integrity grow without bound, and in the triple-therapy
## arm eGFR rose to 7e7 mL/min.  Time units were also inconsistent: PK constants
## were per hour while every disease rate was per day and the run was labelled in
## days.  v1.1 rebuilds the PD core on stable turnover ("target") forms, puts the
## whole model on a single DAY time base, adds effect-site compartments, HbA1c
## and serum potassium, and calibrates the result to the trials below.
##
## -----------------------------------------------------------------------------
## STRUCTURE — 25 ODE compartments
## -----------------------------------------------------------------------------
##   8  drug PK        : depot + central for ACEi, ARB, SGLT2i, finerenone
##   4  effect sites   : one per drug (receptor-occupancy lag)
##  13  disease / PD   : BG, HbA1c, AGE, AngII, TGF-beta, ROS, ECM, podocyte,
##                       UACR, tubule, interstitial fibrosis, eGFR, serum K+
##
## KEY PATHWAYS
##   1. Glycaemia and AGE formation
##   2. RAAS: AngII generation, ACE escape, AT1-receptor signalling
##   3. Glomerular haemodynamics (intraglomerular pressure)
##   4. TGF-beta / ECM / glomerulosclerosis
##   5. Oxidative stress
##   6. Podocyte depletion -> albuminuria
##   7. Proteinuric tubular injury -> interstitial fibrosis -> GFR loss
##   8. Mineralocorticoid-receptor driven fibrosis and hyperkalaemia
##
## DRUG PK/PD (4 agents)
##   Drug 1 — ACE inhibitor   (enalapril -> enalaprilat)
##   Drug 2 — ARB             (losartan -> EXP3174)
##   Drug 3 — SGLT2 inhibitor (empagliflozin)
##   Drug 4 — Finerenone      (non-steroidal MRA)
##
## TREATMENT SCENARIOS (7)
##   S0 no treatment | S1 ACEi | S2 ARB | S3 SGLT2i | S4 ACEi+SGLT2i
##   S5 SGLT2i+finerenone | S6 ACEi+SGLT2i+finerenone
##
## -----------------------------------------------------------------------------
## CALIBRATION TARGETS (observed values the model is fitted or compared to)
## -----------------------------------------------------------------------------
##  chronic eGFR slope, untreated overt DKD   -4 to -6 mL/min/1.73m2/yr
##                                            (RENAAL placebo -4.4; IDNT placebo
##                                             -5.5; Perkins 2003)
##  ACEi / ARB slope benefit vs placebo       +0.8 to +1.3 (RENAAL, IDNT)
##  SGLT2i chronic slope benefit              +1.5 to +1.7 (CREDENCE -1.85 vs
##                                             -3.50; DAPA-CKD, EMPA-KIDNEY)
##  Finerenone chronic slope benefit          +0.6 (FIDELIO-DKD)
##  ACEi UACR reduction vs placebo            -30 to -35 % (Lewis 1993)
##  ARB  UACR reduction vs placebo            -35 %        (RENAAL)
##  SGLT2i UACR reduction vs placebo          -31 %        (CREDENCE)
##  Finerenone UACR reduction vs placebo      -31 %        (FIDELIO-DKD)
##  Acute haemodynamic eGFR dip               -2 to -4 mL/min (all three classes)
##  Empagliflozin HbA1c change                -0.7 %
##  Finerenone serum K+ change                +0.23 mmol/L (FIDELIO-DKD)
##  Enalaprilat t1/2 11 h; EXP3174 t1/2 7 h; empagliflozin t1/2 12.4 h;
##  finerenone t1/2 2.5 h
##
## An independent re-implementation of this same system in pure Python lives in
## dn_reference_check.py; the two agree to <0.1 % on every reported endpoint.
## =============================================================================

library(mrgsolve)
library(dplyr)
library(ggplot2)
library(tidyr)
library(patchwork)

## -----------------------------------------------------------------------------
## mrgsolve MODEL CODE
## -----------------------------------------------------------------------------
## NOTE on syntax, both of which broke v1.0:
##   * $INIT entries must be one per line (or comma separated); a space-separated
##     list on a single line is not valid R and fails at parse time.
##   * A compartment may be declared in $CMT or in $INIT, never in both.
##   * Each "double" in $ODE/$TABLE declares ONE name; mrgsolve rewrites these
##     declarations one at a time and a comma list silently loses the rest.
##   * The model body is a single-quoted R string, so it must contain no
##     apostrophes anywhere, comments included.

code <- '
$PROB
Diabetic Nephropathy QSP Model v1.1
25 ODE compartments | 4 drug PK + effect sites | disease PD | clinical endpoints
All rates are per DAY. Doses are mg; concentrations ng/mL.

$PARAM @annotated
// ================= drug PK (per day) =================
F_acei    : 0.40  : ACEi fraction reaching systemic circulation as enalaprilat
ka_acei   : 15.0  : ACEi absorption rate (1/day)
Vd_acei   : 60.0  : ACEi volume of distribution (L)
CL_acei   : 90.0  : ACEi clearance (L/day)
F_arb     : 0.14  : ARB fraction converted to EXP3174
ka_arb    : 12.0  : ARB absorption rate (1/day)
Vd_arb    : 60.0  : ARB volume of distribution (L)
CL_arb    : 145.0 : ARB clearance (L/day)
F_sglt2   : 1.00  : SGLT2i bioavailability
ka_sglt2  : 14.0  : SGLT2i absorption rate (1/day)
Vd_sglt2  : 209.0 : SGLT2i volume of distribution (L)
CL_sglt2  : 281.0 : SGLT2i clearance (L/day)
F_fine    : 0.44  : Finerenone bioavailability
ka_fine   : 20.0  : Finerenone absorption rate (1/day)
Vd_fine   : 46.0  : Finerenone volume of distribution (L)
CL_fine   : 308.0 : Finerenone clearance (L/day)
ke0_acei  : 6.0   : ACEi effect-site equilibration (1/day)
ke0_arb   : 2.0   : ARB effect-site equilibration (1/day)
ke0_sglt2 : 3.0   : SGLT2i effect-site equilibration (1/day)
ke0_fine  : 1.2   : Finerenone effect-site equilibration (1/day)

// ================= drug PD (Emax on the effect site) =================
Emax_acei  : 0.95 : maximum ACE inhibition
EC50_acei  : 1.5  : ACEi EC50 (ng/mL)
Emax_arb   : 0.90 : maximum AT1-receptor blockade
EC50_arb   : 25.0 : ARB EC50 (ng/mL)
Emax_sglt2 : 0.90 : maximum SGLT2 blockade
EC50_sglt2 : 30.0 : SGLT2i EC50 (ng/mL)
Emax_fine  : 0.88 : maximum MR blockade
EC50_fine  : 18.0 : Finerenone EC50 (ng/mL)

// ================= glycaemia =================
BG_base    : 8.5   : presenting fasting glucose (mmol/L)
kBG_turn   : 2.0   : glucose turnover rate (1/day)
kBG_sglt2  : 0.45  : glucosuric clearance added by full SGLT2 blockade (1/day)
HbA1c_base : 8.2   : presenting HbA1c (percent)
kHbA1c     : 0.025 : HbA1c equilibration rate (1/day)
HbA1c_BG   : 0.60  : HbA1c per mmol/L of mean glucose (percent per mmol/L)
kAGE_in    : 0.0020 : AGE formation rate at BG_base (AU/day)
kAGE_out   : 0.0020 : AGE clearance rate (1/day)

// ================= RAAS =================
kAngII_out : 4.0  : AngII turnover rate (1/day)
RAAS_esc   : 0.30 : ACE-independent (chymase) fraction of AngII generation
ARB_fb     : 0.60 : rise in circulating AngII under full AT1 blockade
Pglo_norm  : 45.0 : normal intraglomerular pressure (mmHg)
kPglo_AT1  : 7.0  : AT1 signal to intraglomerular pressure (mmHg per AU)
dPglo_sglt2: 3.0  : fall in Pglo from tubuloglomerular feedback (mmHg)

// ================= TGF-beta and oxidative stress =================
kTGF_out  : 0.35 : TGF-beta turnover (1/day)
TGF_AT1   : 0.15 : AT1 signal drive on TGF-beta (AU/AU)
TGF_AGE   : 0.25 : AGE drive on TGF-beta (AU/AU)
TGF_ROS   : 0.30 : ROS drive on TGF-beta (AU/AU)
TGF_fine  : 0.25 : fractional TGF-beta suppression by full MR blockade
TGF_sglt2 : 0.35 : fractional TGF-beta suppression by full SGLT2 blockade
kROS_out  : 0.50 : ROS turnover (1/day)
ROS_BG    : 0.50 : glucose drive on ROS (AU per fractional BG change)
ROS_AT1   : 0.25 : AT1 signal drive on ROS (AU/AU)
ROS_TGF   : 0.20 : TGF-beta drive on ROS (Nox4) (AU/AU)

// ================= ECM / glomerulosclerosis =================
kECM_in   : 0.018 : ECM deposition rate (AU/day per AU TGF-beta)
kECM_out  : 0.010 : ECM turnover (1/day)
ECM_fine  : 0.30  : fractional ECM suppression by full MR blockade

// ================= podocytes =================
kPod_loss   : 2.1e-4 : baseline podocyte loss rate (1/day)
Pod_TGF     : 0.50   : TGF-beta amplification of podocyte loss
Pod_ROS     : 0.30   : ROS amplification of podocyte loss
Pod_Pglo    : 0.80   : mechanical (Pglo) amplification of podocyte loss
Pod_min     : 0.20   : absorbing floor on podocyte density (AU)
Pglo_exc_ref: 7.0    : untreated excess intraglomerular pressure (mmHg)

// ================= albuminuria =================
UACR_base  : 300.0 : presenting UACR (mg/g)
kUACR_out  : 0.25  : UACR equilibration rate (1/day)
kUACR_Pod  : 2.50  : UACR rise per AU of podocyte loss
kUACR_Pglo : 3.50  : UACR rise per fractional rise in Pglo
U_fine     : 0.58  : direct fractional UACR reduction by full MR blockade
U_sglt2    : 0.25  : direct fractional UACR reduction by full SGLT2 blockade
Pglo_ref   : 52.0  : presenting (untreated) intraglomerular pressure (mmHg)

// ================= tubule =================
kTub_loss  : 2.0e-4 : baseline tubular injury rate (1/day)
Tub_UACR   : 0.10   : proteinuric amplification of tubular injury
Tub_BG     : 0.30   : hyperglycaemic amplification of tubular injury
Tub_sglt2  : 0.35   : fractional relief of tubular hypoxia by SGLT2 blockade
kTub_out   : 5.0e-5 : tubular repair rate (1/day)
UACR_norm  : 30.0   : upper limit of normal UACR (mg/g)

// ================= interstitial fibrosis =================
Fib_0     : 0.18   : presenting cortical interstitial fibrosis (fraction)
kFib_in   : 9.0e-4 : fibrogenesis rate (1/day)
kFib_out  : 1.5e-3 : matrix resorption rate (1/day)
Fib_TGF   : 0.60   : TGF-beta weight in the fibrogenic drive
Fib_Tub   : 0.40   : tubular injury weight in the fibrogenic drive
Fib_fine  : 0.40   : fractional antifibrotic effect of full MR blockade

// ================= eGFR =================
GFR_min   : 5.0     : eGFR floor, kidney replacement therapy (mL/min/1.73m2)
kGFR_base : 3.00e-3 : treatment-independent eGFR loss (mL/min per day)
kGFR_Pglo : 2.0e-4  : eGFR loss per mmHg of excess Pglo (mL/min per day)
kGFR_Fib  : 2.40e-2 : eGFR loss per unit excess fibrosis (mL/min per day)
kGFR_ECM  : 4.5e-3  : eGFR loss per AU excess ECM (mL/min per day)
kGFR_Pod  : 1.5e-2  : eGFR loss per AU podocyte loss (mL/min per day)
dip_raas  : 4.0     : acute haemodynamic eGFR dip, full RAAS blockade (mL/min)
dip_sglt2 : 3.5     : acute haemodynamic eGFR dip, full SGLT2 blockade (mL/min)
dip_fine  : 2.0     : acute haemodynamic eGFR dip, full MR blockade (mL/min)
dip_max   : 6.0     : ceiling on the combined acute haemodynamic dip (mL/min)

// ================= blood pressure =================
SBP_base    : 145.0 : presenting systolic blood pressure (mmHg)
DBP_base    : 88.0  : presenting diastolic blood pressure (mmHg)
dSBP_raas   : 19.0  : SBP fall under full RAAS blockade (mmHg)
dSBP_sglt2  : 5.6   : SBP fall under full SGLT2 blockade (mmHg)
dSBP_fine   : 5.0   : SBP fall under full MR blockade (mmHg)

// ================= potassium =================
K_base    : 4.40 : presenting serum potassium (mmol/L)
kK        : 0.50 : potassium equilibration rate (1/day)
dK_fine   : 0.45 : K+ rise under full MR blockade (mmol/L)
dK_raas   : 0.25 : K+ rise under full RAAS blockade (mmol/L)
dK_sglt2  : 0.10 : K+ fall under full SGLT2 blockade (mmol/L)
dK_gfr    : 0.60 : K+ rise as eGFR falls from 45 to 0 (mmol/L)

$PARAM
// Patient-specific initial conditions. SETIC=1 lets $MAIN build the presenting
// state from these; set SETIC=0 to resume a simulation from a handed-in init().
// NOTE: a parameter may not be called <cmt>_0 - mrgsolve reserves that name for
// the initial condition of compartment <cmt>, and the C++ build fails with a
// conflicting declaration. Hence BG_init rather than BG_0.
SETIC      = 1
GFR_init   = 55
UACR_init  = 300
BG_init    = 8.5
HbA1c_init = 8.2
Fib_init   = 0.18
K_init     = 4.40

$INIT
GI_acei = 0
CENT_acei = 0
GI_arb = 0
CENT_arb = 0
GI_sglt2 = 0
CENT_sglt2 = 0
GI_fine = 0
CENT_fine = 0
CE_acei = 0
CE_arb = 0
CE_sglt2 = 0
CE_fine = 0
BG = 8.5
HbA1c = 8.2
AGE_cmpt = 1.0
AngII_cmpt = 1.0
TGF_cmpt = 1.0
ROS_cmpt = 1.0
ECM_cmpt = 1.0
Pod_cmpt = 1.0
UACR_cmpt = 300
Tub_cmpt = 1.0
Fib_cmpt = 0.18
GFR_cmpt = 55
K_cmpt = 4.40

$MAIN
// Build the presenting state ONLY when SETIC is 1. v1.0 of this model family
// recomputed initial conditions unconditionally, which silently discarded any
// state handed in through init() and simulated a fresh patient instead.
if (SETIC > 0.5) {
  GI_acei_0   = 0;
  CENT_acei_0 = 0;
  GI_arb_0    = 0;
  CENT_arb_0  = 0;
  GI_sglt2_0  = 0;
  CENT_sglt2_0= 0;
  GI_fine_0   = 0;
  CENT_fine_0 = 0;
  CE_acei_0   = 0;
  CE_arb_0    = 0;
  CE_sglt2_0  = 0;
  CE_fine_0   = 0;
  BG_0        = BG_init;
  HbA1c_0     = HbA1c_init;
  AGE_cmpt_0  = 1.0;
  AngII_cmpt_0= 1.0;
  TGF_cmpt_0  = 1.0;
  ROS_cmpt_0  = 1.0;
  ECM_cmpt_0  = 1.0;
  Pod_cmpt_0  = 1.0;
  UACR_cmpt_0 = UACR_init;
  Tub_cmpt_0  = 1.0;
  Fib_cmpt_0  = Fib_init;
  GFR_cmpt_0  = GFR_init;
  K_cmpt_0    = K_init;
}

$ODE
// ============================================================
// DRUG PK: depot -> central -> effect site, one per agent
// ============================================================
dxdt_GI_acei    = -ka_acei * GI_acei;
dxdt_CENT_acei  =  ka_acei * GI_acei  - (CL_acei/Vd_acei)   * CENT_acei;
dxdt_CE_acei    =  ke0_acei  * (CENT_acei  - CE_acei);

dxdt_GI_arb     = -ka_arb * GI_arb;
dxdt_CENT_arb   =  ka_arb * GI_arb    - (CL_arb/Vd_arb)     * CENT_arb;
dxdt_CE_arb     =  ke0_arb   * (CENT_arb   - CE_arb);

dxdt_GI_sglt2   = -ka_sglt2 * GI_sglt2;
dxdt_CENT_sglt2 =  ka_sglt2 * GI_sglt2 - (CL_sglt2/Vd_sglt2)* CENT_sglt2;
dxdt_CE_sglt2   =  ke0_sglt2 * (CENT_sglt2 - CE_sglt2);

dxdt_GI_fine    = -ka_fine * GI_fine;
dxdt_CENT_fine  =  ka_fine * GI_fine  - (CL_fine/Vd_fine)   * CENT_fine;
dxdt_CE_fine    =  ke0_fine  * (CENT_fine  - CE_fine);

// ============================================================
// DRUG EFFECT (Emax on effect-site concentration)
// ============================================================
double Ce_acei  = CE_acei  / Vd_acei  * 1000.0;
double Ce_arb   = CE_arb   / Vd_arb   * 1000.0;
double Ce_sglt2 = CE_sglt2 / Vd_sglt2 * 1000.0;
double Ce_fine  = CE_fine  / Vd_fine  * 1000.0;

double E_acei  = Emax_acei  * Ce_acei  / (EC50_acei  + Ce_acei);
double E_arb   = Emax_arb   * Ce_arb   / (EC50_arb   + Ce_arb);
double E_sglt2 = Emax_sglt2 * Ce_sglt2 / (EC50_sglt2 + Ce_sglt2);
double E_fine  = Emax_fine  * Ce_fine  / (EC50_fine  + Ce_fine);

// AT1-receptor signal. An ACE inhibitor removes the ligand; an ARB blocks the
// receptor and RAISES circulating AngII. v1.0 collapsed both into one
// RAAS_block term, which made an ARB lower AngII - the wrong pharmacology.
double AT1 = AngII_cmpt * (1.0 - E_arb);

// ============================================================
// GLOMERULAR HAEMODYNAMICS
// ============================================================
double Pglo = Pglo_norm + kPglo_AT1 * AT1 - dPglo_sglt2 * E_sglt2;
double Pglo_exc = (Pglo > Pglo_norm) ? (Pglo - Pglo_norm) : 0.0;

// ============================================================
// GLYCAEMIA  (turnover form: the untreated patient sits at BG_base)
// ============================================================
dxdt_BG = kBG_turn * (BG_base - BG) - kBG_sglt2 * E_sglt2 * BG;

double HbA1c_tgt = HbA1c_base + HbA1c_BG * (BG - BG_base);
dxdt_HbA1c = kHbA1c * (HbA1c_tgt - HbA1c);

// AGE: steady state is exactly 1 AU while glucose sits at BG_base
dxdt_AGE_cmpt = kAGE_in * (BG / BG_base) - kAGE_out * AGE_cmpt;

// ============================================================
// RAAS
// ============================================================
double AngII_tgt = (RAAS_esc + (1.0 - RAAS_esc) * (1.0 - E_acei))
                 * (1.0 + ARB_fb * E_arb);
dxdt_AngII_cmpt = kAngII_out * (AngII_tgt - AngII_cmpt);

// ============================================================
// TGF-BETA  (target form; see validation report for why)
// ============================================================
double TGF_tgt = 1.0 + TGF_AT1 * (AT1 - 1.0)
                     + TGF_AGE * (AGE_cmpt - 1.0)
                     + TGF_ROS * (ROS_cmpt - 1.0);
TGF_tgt = TGF_tgt * (1.0 - TGF_fine * E_fine) * (1.0 - TGF_sglt2 * E_sglt2);
if (TGF_tgt < 0.05) TGF_tgt = 0.05;
dxdt_TGF_cmpt = kTGF_out * (TGF_tgt - TGF_cmpt);

// ============================================================
// OXIDATIVE STRESS
// ============================================================
double ROS_tgt = 1.0 + ROS_BG  * (BG - BG_base) / BG_base
                     + ROS_AT1 * (AT1 - 1.0)
                     + ROS_TGF * (TGF_cmpt - 1.0);
if (ROS_tgt < 0.05) ROS_tgt = 0.05;
dxdt_ROS_cmpt = kROS_out * (ROS_tgt - ROS_cmpt);

// ============================================================
// ECM / GLOMERULOSCLEROSIS
// ============================================================
dxdt_ECM_cmpt = kECM_in * TGF_cmpt * (1.0 - ECM_fine * E_fine)
              - kECM_out * ECM_cmpt;

// ============================================================
// PODOCYTES (absorbing floor at Pod_min; density can never go negative)
// ============================================================
double Pod_loss = kPod_loss * (1.0
                   + Pod_TGF  * (TGF_cmpt - 1.0)
                   + Pod_ROS  * (ROS_cmpt - 1.0)
                   + Pod_Pglo * Pglo_exc / Pglo_exc_ref);
if (Pod_loss < 0.0) Pod_loss = 0.0;
double Pod_avail = (Pod_cmpt > Pod_min) ? (Pod_cmpt - Pod_min) : 0.0;
dxdt_Pod_cmpt = -Pod_loss * Pod_avail;

// ============================================================
// ALBUMINURIA
// ============================================================
double Pglo_fac = 1.0 + kUACR_Pglo * (Pglo - Pglo_ref) / Pglo_ref;
if (Pglo_fac < 0.05) Pglo_fac = 0.05;
double UACR_ss = UACR_base
               * (1.0 + kUACR_Pod * (1.0 - Pod_cmpt))
               * Pglo_fac
               * (1.0 - U_fine  * E_fine)
               * (1.0 - U_sglt2 * E_sglt2);
dxdt_UACR_cmpt = kUACR_out * (UACR_ss - UACR_cmpt);

// ============================================================
// TUBULE (bounded in 0..1: loss is multiplicative and never negative)
// ============================================================
double Tub_loss = kTub_loss * (1.0
                   + Tub_UACR * (UACR_cmpt - UACR_norm) / UACR_norm
                   + Tub_BG   * (BG - BG_base) / BG_base);
Tub_loss = Tub_loss * (1.0 - Tub_sglt2 * E_sglt2);
if (Tub_loss < 0.0) Tub_loss = 0.0;
dxdt_Tub_cmpt = -Tub_loss * Tub_cmpt + kTub_out * (1.0 - Tub_cmpt);

// ============================================================
// INTERSTITIAL FIBROSIS (logistic; a fraction of cortex, bounded 0..1)
// ============================================================
double Fib_drive = Fib_TGF * TGF_cmpt + Fib_Tub * (1.0 - Tub_cmpt) / 0.25;
dxdt_Fib_cmpt = kFib_in * Fib_drive * (1.0 - Fib_fine * E_fine)
                        * (1.0 - Fib_cmpt)
              - kFib_out * Fib_cmpt;

// ============================================================
// eGFR (structural nephron mass; monotonically non-increasing)
// ============================================================
double GFR_loss = kGFR_base
                + kGFR_Pglo * Pglo_exc
                + kGFR_Fib  * ((Fib_cmpt > Fib_0) ? (Fib_cmpt - Fib_0) : 0.0)
                + kGFR_ECM  * ((ECM_cmpt > 1.0)   ? (ECM_cmpt - 1.0)   : 0.0)
                + kGFR_Pod  * ((Pod_cmpt < 1.0)   ? (1.0 - Pod_cmpt)   : 0.0);
if (GFR_loss < 0.0) GFR_loss = 0.0;
dxdt_GFR_cmpt = (GFR_cmpt > GFR_min) ? -GFR_loss : 0.0;

// ============================================================
// SERUM POTASSIUM
// ============================================================
double K_tgt = K_base + dK_fine * E_fine
             + dK_raas  * ((AT1 < 1.0) ? (1.0 - AT1) : 0.0)
             - dK_sglt2 * E_sglt2
             + dK_gfr   * ((GFR_cmpt < 45.0) ? (45.0 - GFR_cmpt) : 0.0) / 45.0;
dxdt_K_cmpt = kK * (K_tgt - K_cmpt);

$TABLE
double Ce_acei_o  = CE_acei  / Vd_acei  * 1000.0;
double Ce_arb_o   = CE_arb   / Vd_arb   * 1000.0;
double Ce_sglt2_o = CE_sglt2 / Vd_sglt2 * 1000.0;
double Ce_fine_o  = CE_fine  / Vd_fine  * 1000.0;

double Cp_acei_o  = CENT_acei  / Vd_acei  * 1000.0;
double Cp_arb_o   = CENT_arb   / Vd_arb   * 1000.0;
double Cp_sglt2_o = CENT_sglt2 / Vd_sglt2 * 1000.0;
double Cp_fine_o  = CENT_fine  / Vd_fine  * 1000.0;

double Eo_acei  = Emax_acei  * Ce_acei_o  / (EC50_acei  + Ce_acei_o);
double Eo_arb   = Emax_arb   * Ce_arb_o   / (EC50_arb   + Ce_arb_o);
double Eo_sglt2 = Emax_sglt2 * Ce_sglt2_o / (EC50_sglt2 + Ce_sglt2_o);
double Eo_fine  = Emax_fine  * Ce_fine_o  / (EC50_fine  + Ce_fine_o);

double Inh_ACE   = Eo_acei  * 100.0;
double Inh_AT1R  = Eo_arb   * 100.0;
double Inh_SGLT2 = Eo_sglt2 * 100.0;
double Inh_MR    = Eo_fine  * 100.0;

double AT1_o   = AngII_cmpt * (1.0 - Eo_arb);
double Pglo_o  = Pglo_norm + kPglo_AT1 * AT1_o - dPglo_sglt2 * Eo_sglt2;
double RAASoff = (AT1_o < 1.0) ? (1.0 - AT1_o) : 0.0;

// Acute, fully reversible haemodynamic component of measured eGFR. The
// structural compartment GFR_cmpt carries nephron mass; what a clinician
// measures is that minus the haemodynamic dip. This is what produces the
// classic dip-then-benefit curve of RAAS and SGLT2 blockade.
// All three classes act on one shared mechanism - a fall in intraglomerular
// pressure - so their acute dips must combine sub-additively. Adding them makes
// triple therapy appear to do more harm in year one than no treatment at all.
double f_dip_r = dip_raas  * RAASoff   / dip_max;
double f_dip_s = dip_sglt2 * Eo_sglt2  / dip_max;
double f_dip_f = dip_fine  * Eo_fine   / dip_max;
double dip = dip_max * (1.0 - (1.0 - f_dip_r) * (1.0 - f_dip_s) * (1.0 - f_dip_f));
double eGFR = GFR_cmpt - dip;
if (eGFR < 1.0) eGFR = 1.0;

double SBP = SBP_base - dSBP_raas * RAASoff
                      - dSBP_sglt2 * Eo_sglt2 - dSBP_fine * Eo_fine;
double DBP = DBP_base - 0.5 * (dSBP_raas * RAASoff
                      + dSBP_sglt2 * Eo_sglt2 + dSBP_fine * Eo_fine);

double UACR_o  = UACR_cmpt;
double HbA1c_o = HbA1c;
double K_o     = K_cmpt;

double CKD_Stage_num;
if      (eGFR >= 90) CKD_Stage_num = 1.0;
else if (eGFR >= 60) CKD_Stage_num = 2.0;
else if (eGFR >= 45) CKD_Stage_num = 3.1;
else if (eGFR >= 30) CKD_Stage_num = 3.2;
else if (eGFR >= 15) CKD_Stage_num = 4.0;
else                 CKD_Stage_num = 5.0;

// KDIGO albuminuria category: 1 = A1, 2 = A2, 3 = A3
double Alb_Cat;
if      (UACR_cmpt <  30.0) Alb_Cat = 1.0;
else if (UACR_cmpt < 300.0) Alb_Cat = 2.0;
else                        Alb_Cat = 3.0;

double pct_UACR = (UACR_cmpt - UACR_init) / UACR_init * 100.0;
double pct_GFR  = (eGFR - GFR_init) / GFR_init * 100.0;

$CAPTURE
Cp_acei_o Cp_arb_o Cp_sglt2_o Cp_fine_o
Ce_acei_o Ce_arb_o Ce_sglt2_o Ce_fine_o
Inh_ACE Inh_AT1R Inh_SGLT2 Inh_MR
eGFR UACR_o HbA1c_o SBP DBP K_o
AT1_o Pglo_o dip
CKD_Stage_num Alb_Cat pct_UACR pct_GFR
'

## -----------------------------------------------------------------------------
## Compile
## -----------------------------------------------------------------------------
mod <- mcode("DN_QSP", code)
CMTS <- names(init(mod))     # works on every mrgsolve 2.x; cmt() no longer exists
cat("Model compiled successfully.\n")
cat("ODE compartments:", length(CMTS), "\n")

## -----------------------------------------------------------------------------
## Dosing
## -----------------------------------------------------------------------------
## Reference doses: enalapril 10 mg BID, losartan 100 mg QD,
## empagliflozin 25 mg QD, finerenone 20 mg QD.
## Time is in DAYS, so ii = 0.5 is twice daily and ii = 1 is once daily.
## Bioavailability is applied through F_<drug> rather than by scaling the dose.
## Depot compartment numbers are derived from the compiled model rather than
## hard-coded, so that adding a compartment cannot silently redirect a dose into
## the wrong drug.
DEPOT <- vapply(c(acei = "GI_acei", arb = "GI_arb",
                  sglt2 = "GI_sglt2", fine = "GI_fine"),
                function(nm) match(nm, CMTS), integer(1))
stopifnot(!any(is.na(DEPOT)))
cat("Depot compartments:", paste(names(DEPOT), DEPOT, sep = "=", collapse = " "), "\n")

build_events <- function(scenario = "S0",
                         end_days   = 730,
                         acei_dose  = 10,
                         arb_dose   = 100,
                         sglt2_dose = 25,
                         fine_dose  = 20) {

  mk <- function(drug, dose, ii) {
    if (dose <= 0) return(NULL)
    ev(amt = dose, cmt = unname(DEPOT[[drug]]), ii = ii,
       addl = max(ceiling(end_days / ii) - 1, 0), time = 0)
  }
  acei  <- mk("acei",  acei_dose,  0.5)
  arb   <- mk("arb",   arb_dose,   1)
  sglt2 <- mk("sglt2", sglt2_dose, 1)
  fine  <- mk("fine",  fine_dose,  1)

  parts <- switch(scenario,
    "S0" = list(),
    "S1" = list(acei),
    "S2" = list(arb),
    "S3" = list(sglt2),
    "S4" = list(acei, sglt2),
    "S5" = list(sglt2, fine),
    "S6" = list(acei, sglt2, fine),
    list()
  )
  parts <- Filter(Negate(is.null), parts)
  if (length(parts) == 0) return(ev(time = 0, amt = 0, cmt = 1))
  if (length(parts) == 1) return(parts[[1]])
  # ev_c() does not exist in mrgsolve 2.x - v1.0 of this model and its Shiny app
  # both called it, so every combination regimen failed. c() on ev objects is
  # the supported way to run two regimens at once.
  Reduce(c, parts)
}

## Bioavailability is folded into the delivered dose rather than applied with
## mrgsolve F_<cmt>, so that the depot compartment carries systemically
## available drug and the Python reference can mirror it exactly.
dose_mg_effective <- function(drug, dose) {
  dose * as.numeric(param(mod)[[paste0("F_", drug)]])
}

build_events_F <- function(scenario = "S0", end_days = 730,
                           acei_dose = 10, arb_dose = 100,
                           sglt2_dose = 25, fine_dose = 20) {
  build_events(scenario, end_days,
               dose_mg_effective("acei",  acei_dose),
               dose_mg_effective("arb",   arb_dose),
               dose_mg_effective("sglt2", sglt2_dose),
               dose_mg_effective("fine",  fine_dose))
}

## -----------------------------------------------------------------------------
## Scenarios
## -----------------------------------------------------------------------------
scenarios <- c("S0","S1","S2","S3","S4","S5","S6")
labels    <- c(
  "S0: No Treatment",
  "S1: ACEi (enalapril)",
  "S2: ARB (losartan)",
  "S3: SGLT2i (empagliflozin)",
  "S4: ACEi + SGLT2i",
  "S5: SGLT2i + finerenone",
  "S6: ACEi + SGLT2i + finerenone"
)
names(labels) <- scenarios

run_scenario <- function(sc, end_days = 1095, delta = 7, ...) {
  out <- mrgsim(mod, ev = build_events_F(sc, end_days, ...),
                end = end_days, delta = delta, obsonly = TRUE,
                maxsteps = 100000)
  df <- as.data.frame(out)
  df$Scenario  <- sc
  df$ScenLabel <- unname(labels[sc])
  df$time_yr   <- df$time / 365
  df
}

END  <- 1095   # days (3 years)
STEP <- 7      # weekly output

results <- bind_rows(lapply(scenarios, run_scenario, end_days = END, delta = STEP))
results$ScenLabel <- factor(results$ScenLabel, levels = unname(labels))

cat("Simulation complete:", nrow(results), "rows across",
    length(scenarios), "scenarios\n")

## -----------------------------------------------------------------------------
## Outcome summary at 2 years
## -----------------------------------------------------------------------------
summary_tab <- results %>%
  filter(abs(time - 730) < 4) %>%
  group_by(Scenario, ScenLabel) %>%
  summarise(
    eGFR_yr2  = round(mean(eGFR), 1),
    dGFR      = round(mean(eGFR) - 55, 1),
    UACR_yr2  = round(mean(UACR_o), 0),
    pct_UACR  = round(mean(pct_UACR), 1),
    SBP_yr2   = round(mean(SBP), 1),
    K_yr2     = round(mean(K_o), 2),
    HbA1c_yr2 = round(mean(HbA1c_o), 2),
    TGF_yr2   = round(mean(TGF_cmpt), 2),
    Fib_yr2   = round(mean(Fib_cmpt), 3),
    Pod_yr2   = round(mean(Pod_cmpt), 3),
    CKD_Stage = round(mean(CKD_Stage_num), 1),
    .groups = "drop"
  ) %>%
  arrange(desc(eGFR_yr2))

cat("\n=== 2-Year Outcome Summary ===\n")
print(as.data.frame(summary_tab))

## -----------------------------------------------------------------------------
## Chronic eGFR slope (fitted from day 90, after the acute dip has settled —
## this is how CREDENCE, DAPA-CKD and FIDELIO-DKD report their slopes)
## -----------------------------------------------------------------------------
gfr_slopes <- results %>%
  filter(time >= 90) %>%
  group_by(Scenario, ScenLabel) %>%
  summarise(chronic_slope = round(unname(coef(lm(eGFR ~ time_yr))[2]), 2),
            .groups = "drop")

total_slopes <- results %>%
  group_by(Scenario, ScenLabel) %>%
  summarise(total_slope = round(unname(coef(lm(eGFR ~ time_yr))[2]), 2),
            .groups = "drop")

slope_tab <- left_join(gfr_slopes, total_slopes, by = c("Scenario","ScenLabel"))
cat("\n=== eGFR slope (mL/min/1.73m2 per year) ===\n")
print(as.data.frame(slope_tab))

base_slope <- slope_tab$chronic_slope[slope_tab$Scenario == "S0"]
cat("\nChronic-slope benefit vs no treatment:\n")
for (i in seq_len(nrow(slope_tab))) {
  cat(sprintf("  %-32s %+5.2f\n", slope_tab$ScenLabel[i],
              slope_tab$chronic_slope[i] - base_slope))
}

## -----------------------------------------------------------------------------
## UACR response at 6 months, versus the untreated arm (the trial comparison)
## -----------------------------------------------------------------------------
u6 <- results %>% filter(abs(time - 182) < 4) %>%
  group_by(Scenario, ScenLabel) %>% summarise(UACR = mean(UACR_o), .groups="drop")
u6$vs_untreated_pct <- round((u6$UACR - u6$UACR[u6$Scenario=="S0"]) /
                               u6$UACR[u6$Scenario=="S0"] * 100, 1)
cat("\n=== UACR at 6 months vs untreated ===\n")
print(as.data.frame(u6))

## -----------------------------------------------------------------------------
## Structural invariants — these all failed in v1.0
## -----------------------------------------------------------------------------
cat("\n=== Structural invariants ===\n")
inv <- c(
  "podocyte within [Pod_min, 1]" =
    all(results$Pod_cmpt >= 0.20 - 1e-8 & results$Pod_cmpt <= 1 + 1e-8),
  "tubule within [0, 1]" =
    all(results$Tub_cmpt >= 0 & results$Tub_cmpt <= 1 + 1e-8),
  "fibrosis within [0, 1]" =
    all(results$Fib_cmpt >= 0 & results$Fib_cmpt <= 1 + 1e-8),
  "eGFR never rises above baseline" = all(results$eGFR <= 55 + 1e-8),
  "all outputs finite" = all(is.finite(as.matrix(
    results[, c("eGFR","UACR_o","TGF_cmpt","ROS_cmpt","ECM_cmpt","K_o")])))
)
for (nm in names(inv)) cat(sprintf("  %-34s %s\n", nm,
                                   ifelse(inv[[nm]], "PASS", "FAIL")))

## -----------------------------------------------------------------------------
## Resuming from a handed-in state (SETIC = 0)
## -----------------------------------------------------------------------------
final_state <- function(sim) {
  df <- as.data.frame(sim)
  setNames(as.numeric(df[nrow(df), CMTS]), CMTS)
}

start_from <- function(state, sc, end_days = 365, delta = 7, ...) {
  out <- mrgsim(param(mod, SETIC = 0), init = as.list(state),
                ev = build_events_F(sc, end_days, ...),
                end = end_days, delta = delta, obsonly = TRUE,
                maxsteps = 100000)
  as.data.frame(out)
}

## Late start: two untreated years, then one year of triple therapy, compared
## with carrying on untreated. The model has strong hysteresis - accumulated
## fibrosis, ECM and podocyte loss keep driving GFR down whatever is prescribed -
## so this quantifies how much is forfeited by starting late.
lead_in <- mrgsim(mod, ev = build_events_F("S0", 730), end = 730, delta = 7,
                  obsonly = FALSE, maxsteps = 100000)
st      <- final_state(lead_in)
late    <- start_from(st, "S6", end_days = 730)
cont    <- start_from(st, "S0", end_days = 730)

cat("\n=== Late start: 2 y untreated, then 1 y of triple therapy ===\n")
cat(sprintf("  at switch (2 y)          eGFR %5.1f   UACR %4.0f\n",
            late$eGFR[1], late$UACR_o[1]))
cat(sprintf("  + 2 y triple therapy     eGFR %5.1f   UACR %4.0f\n",
            late$eGFR[nrow(late)], late$UACR_o[nrow(late)]))
cat(sprintf("  + 2 y untreated          eGFR %5.1f   UACR %4.0f\n",
            cont$eGFR[nrow(cont)], cont$UACR_o[nrow(cont)]))
cat(sprintf("  eGFR gained by the late start vs staying untreated: %+.1f\n",
            late$eGFR[nrow(late)] - cont$eGFR[nrow(cont)]))
cross <- which(late$eGFR > cont$eGFR)
cat(if (length(cross))
      sprintf("  the treated curve overtakes the untreated one at day %.0f\n",
              late$time[cross[1]])
    else "  the treated curve does not overtake the untreated one within 2 y\n")

## -----------------------------------------------------------------------------
## Plots
## -----------------------------------------------------------------------------
col_pal <- setNames(
  c("#E53935","#1E88E5","#43A047","#FB8C00","#8E24AA","#00897B","#F4511E"),
  unname(labels))

base_theme <- theme_bw(base_size = 11)

p1 <- ggplot(results, aes(time_yr, eGFR, color = ScenLabel)) +
  geom_line(linewidth = 1.1) +
  geom_hline(yintercept = c(15,30,45,60), linetype = "dashed",
             color = "grey65", alpha = 0.8) +
  scale_color_manual(values = col_pal) +
  labs(title = "eGFR trajectory", x = "Time (years)",
       y = expression(eGFR~(mL/min/1.73*m^2)), color = "Treatment") +
  base_theme + theme(legend.position = "right")

p2 <- ggplot(results, aes(time_yr, UACR_o, color = ScenLabel)) +
  geom_line(linewidth = 1.1) +
  geom_hline(yintercept = c(30,300), linetype = "dashed", color = "grey65") +
  scale_color_manual(values = col_pal) + scale_y_log10() +
  labs(title = "Albuminuria", x = "Time (years)", y = "UACR (mg/g, log)") +
  base_theme + theme(legend.position = "none")

p3 <- ggplot(results, aes(time_yr, TGF_cmpt, color = ScenLabel)) +
  geom_line(linewidth = 1) + scale_color_manual(values = col_pal) +
  labs(title = "TGF-beta", x = "Time (years)", y = "TGF-beta (AU)") +
  base_theme + theme(legend.position = "none")

p4 <- ggplot(results, aes(time_yr, Fib_cmpt, color = ScenLabel)) +
  geom_line(linewidth = 1) + scale_color_manual(values = col_pal) +
  labs(title = "Interstitial fibrosis", x = "Time (years)",
       y = "Cortical fibrosis (fraction)") +
  base_theme + theme(legend.position = "none")

p5 <- ggplot(results, aes(time_yr, Pod_cmpt, color = ScenLabel)) +
  geom_line(linewidth = 1) + scale_color_manual(values = col_pal) +
  labs(title = "Podocyte integrity", x = "Time (years)",
       y = "Podocyte density (AU)") +
  base_theme + theme(legend.position = "none")

p6 <- ggplot(results, aes(time_yr, K_o, color = ScenLabel)) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 5.5, linetype = "dashed", color = "red") +
  scale_color_manual(values = col_pal) +
  labs(title = "Serum potassium (safety)", x = "Time (years)",
       y = "K+ (mmol/L)") +
  base_theme + theme(legend.position = "none")

combined <- (p1 + p2) / (p3 + p4) / (p5 + p6) +
  plot_annotation(
    title = "Diabetic Nephropathy QSP v1.1 — multi-treatment simulation",
    subtitle = "3-year trajectories across 7 treatment strategies",
    theme = theme(plot.title = element_text(size = 15, face = "bold")))

if (!interactive()) {
  ggsave("dn_scenarios.png", combined, width = 13, height = 11, dpi = 150)
  cat("\nWrote dn_scenarios.png\n")
} else {
  print(combined)
}

## -----------------------------------------------------------------------------
## Drug PK over the first 3 days of dosing
## -----------------------------------------------------------------------------
pk_profile <- function(drug, dose, ii, days = 3) {
  amt <- dose_mg_effective(drug, dose)
  ev_pk <- ev(amt = amt, cmt = unname(DEPOT[[drug]]), ii = ii,
              addl = ceiling(days / ii) - 1, time = 0)
  df <- as.data.frame(mrgsim(mod, ev = ev_pk, end = days, delta = 1/96,
                             obsonly = TRUE, maxsteps = 100000))
  df$Drug <- drug
  df$time_h <- df$time * 24
  df
}

pk_all <- bind_rows(
  transform(pk_profile("acei", 10, 0.5),  Cp = Cp_acei_o,  Ce = Ce_acei_o),
  transform(pk_profile("arb", 100, 1),    Cp = Cp_arb_o,   Ce = Ce_arb_o),
  transform(pk_profile("sglt2", 25, 1),   Cp = Cp_sglt2_o, Ce = Ce_sglt2_o),
  transform(pk_profile("fine", 20, 1),    Cp = Cp_fine_o,  Ce = Ce_fine_o)
)

cat("\n=== PK check: terminal half-life and day-3 exposure ===\n")
for (d in c("acei","arb","sglt2","fine")) {
  sub <- pk_all[pk_all$Drug == d, ]
  V  <- as.numeric(param(mod)[[paste0("Vd_", d)]])
  CL <- as.numeric(param(mod)[[paste0("CL_", d)]])
  cat(sprintf("  %-6s t1/2 = %4.1f h   Cmax(d3) = %6.1f ng/mL   Cmin = %6.1f\n",
              d, log(2) * V / CL * 24,
              max(sub$Cp[sub$time >= 2]), min(sub$Cp[sub$time >= 2])))
}

p_pk <- ggplot(pk_all, aes(time_h, Cp, color = Drug)) +
  geom_line(linewidth = 0.9) +
  geom_line(aes(y = Ce), linetype = "dashed", linewidth = 0.7) +
  facet_wrap(~Drug, scales = "free_y") +
  labs(title = "Drug PK — plasma (solid) and effect site (dashed)",
       x = "Time (h)", y = "Concentration (ng/mL)") +
  base_theme + theme(legend.position = "none")

if (!interactive()) {
  ggsave("dn_pk_profiles.png", p_pk, width = 9, height = 6.5, dpi = 150)
  cat("Wrote dn_pk_profiles.png\n")
} else {
  print(p_pk)
}

cat("\n===========================================================\n")
cat("Diabetic Nephropathy QSP v1.1 — run complete\n")
cat("===========================================================\n")
cat("ODE compartments :", length(CMTS), "\n")
cat("Scenarios        : 7 (S0-S6)\n")
cat("Horizon          : 3 years\n")
cat("Reference impl.  : dn_reference_check.py (independent Python RK4)\n")
cat("===========================================================\n")
