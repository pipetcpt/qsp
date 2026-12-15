###############################################################################
# Chronic Pyelonephritis / Reflux Nephropathy (CPN) — QSP model code  (v2)
# 만성 신우신염 · 역류성 신병증 정량적 시스템 약리학 모델 — 모델 코드
#
# This file defines ONE object, `cpn_code`, holding the mrgsolve model, plus the
# helper `cpn_model()` that compiles it.  Both `cpn_mrgsolve_model.R` (the
# analysis script) and `cpn_shiny_app.R` source this file, so there is exactly
# one copy of the equations in the repository.
#
# ---------------------------------------------------------------------------
# v2 rebuild — 2026-12-15 validation.  v1 (2026-06-20) never compiled and, once
# patched, was wrong in substance; see `validation.md` and the "Validation"
# section of README.md.  The structural changes are:
#
#   1. Bacteria live in THREE compartments, as natural-log CFU densities:
#      renal planktonic, a drug-tolerant intracellular/biofilm reservoir, and
#      bladder urine.  v1 had a single log10 state whose growth constant was
#      documented as a doubling time but applied to a log10 variable.
#   2. Extinction is absorbing.  A viability sigmoid multiplies BOTH growth and
#      kill, so a sterilised kidney stays sterile.  In v1 a kidney initialised
#      with zero bacteria grew its own infection back to 10^0.9 CFU/g.
#   3. Re-infection happens only by vesicoureteric reflux of infected urine
#      (a one-sided softplus pull toward the burden the urine sustains), so
#      prophylaxis — which acts in urine — has a mechanism to work through.
#   4. Every inflammatory and fibrotic state is written as k*(stimulus) - k*X
#      with stimulus == 1 at baseline, so the uninfected kidney is an EXACT
#      fixed point.  In v1 TGF-beta1 had a constitutive source with no
#      inflammatory requirement, and a never-infected kidney scarred 90 % of
#      its parenchyma within a year.
#   5. GFR is proportional to surviving parenchyma with a hyperfiltration
#      term, GFR0*(1-SCAR)*(1+hyper*SCAR).  In v1 GFR was GFR0 - 5*SCAR, so a
#      completely scarred kidney lost 4.5 mL/min and CKD stage never moved.
#   6. Ciprofloxacin PK is a correct two-compartment model in amounts.  In v1
#      the central equation was in concentration units and the peripheral one
#      in amounts, and the return flux was divided by Vp instead of Vc.
#   7. fAUC24/MIC is computed from a genuine AUC compartment.  v1 called a
#      point free-concentration/MIC ratio "fAUC/MIC" and then compared it with
#      the published target of 125.
#   8. Nitrofurantoin acts ONLY on urine bacteria.  It reaches no therapeutic
#      renal-parenchymal concentration and must not cure pyelonephritis; v1
#      let it kill parenchymal bacteria directly.
#
# ODE compartments (22)
#   PK      CIP_gut CIP_cen CIP_per TMP_gut TMP_cen NIT_gut NIT_cen NIT_ur
#   PK/PD   AUC_cip AUC_tmp TAM_tmp                (exposure accumulators)
#   Micro   LNBp LNBr LNBu                         (ln CFU/g or ln CFU/mL)
#   Immune  NEU MAC IL6
#   Fibrosis TGFB COL SCAR
#   Organ   GFR SBP
###############################################################################

cpn_code <- '
$PARAM @annotated
// ----------------------------------------------------------------- patient --
GFR0      : 100   : Baseline two-kidney GFR (mL/min/1.73m2)
B0_KIDNEY : 1e6   : Renal bacterial burden at presentation (CFU/g)
B0_RES    : 1e4   : Tolerant-reservoir burden at presentation (CFU/g)
B0_URINE  : 1e6   : Urine bacterial count at presentation (CFU/mL)
PRESENT   : 1     : Fraction of the acute inflammatory response already established at t=0 (-)
SCAR0     : 0     : Pre-existing scarred parenchymal fraction (-)
SBP0      : 118   : Baseline systolic blood pressure (mmHg)
VUR       : 3     : Vesicoureteric reflux grade, 0-5 (-)
WT        : 70    : Body weight (kg)

// ------------------------------------------------- ciprofloxacin PK (2-cmt) --
// Bergan 1987/1988; 500 mg PO BID gives Cmax 2.4-2.9 mg/L, t1/2 ~4 h, F ~0.70
KA_CIP    : 1.2   : Ciprofloxacin absorption rate constant (1/h)
F_CIP     : 0.70  : Ciprofloxacin oral bioavailability (-)
VC_CIP    : 75    : Ciprofloxacin central volume (L)
VP_CIP    : 110   : Ciprofloxacin peripheral volume (L)
Q_CIP     : 25    : Ciprofloxacin intercompartmental clearance (L/h)
CL_CIP    : 30    : Ciprofloxacin apparent clearance (L/h)
FU_CIP    : 0.70  : Ciprofloxacin unbound fraction in plasma (-)
KP_CIP    : 4.0   : Ciprofloxacin renal-tissue to free-plasma partition (-)
FE_CIP    : 0.45  : Ciprofloxacin fraction excreted unchanged in urine (-)

// ------------------------------------------------------- trimethoprim PK ----
// TMP component of TMP-SMX 160/800 BID: Cmax ~1.7 mg/L, t1/2 ~10 h, F ~0.95
KA_TMP    : 0.9   : Trimethoprim absorption rate constant (1/h)
F_TMP     : 0.95  : Trimethoprim oral bioavailability (-)
VC_TMP    : 115   : Trimethoprim volume of distribution (L)
CL_TMP    : 8.0   : Trimethoprim apparent clearance (L/h)
FU_TMP    : 0.55  : Trimethoprim unbound fraction (-)
KP_TMP    : 4.0   : Trimethoprim renal-tissue to free-plasma partition (-)
FE_TMP    : 0.60  : Trimethoprim fraction excreted unchanged in urine (-)

// ---------------------------------------------------- nitrofurantoin PK -----
// Huttner 2019: plasma Cmax < 1 mg/L, t1/2 ~1 h, urine 50-250 ug/mL
KA_NIT    : 2.0   : Nitrofurantoin absorption rate constant (1/h)
F_NIT     : 0.75  : Nitrofurantoin oral bioavailability (-)
VC_NIT    : 45    : Nitrofurantoin volume of distribution (L)
CL_NIT    : 55    : Nitrofurantoin apparent clearance (L/h)
FE_NIT    : 0.40  : Nitrofurantoin fraction excreted unchanged in urine (-)
KP_NIT    : 0.05  : Nitrofurantoin renal-PARENCHYMA partition (-) [no tissue kill]

// ------------------------------------------------------------- urine flow ---
VURINE    : 250   : Bladder urine volume, time-averaged (mL)
KVOID     : 0.21  : Bladder emptying / washout rate (1/h) ~5 voids a day

// -------------------------------------------------------- susceptibility ----
MIC_CIP   : 0.03  : Ciprofloxacin MIC of the infecting strain (mg/L)
MIC_TMP   : 0.5   : Trimethoprim MIC of the infecting strain (mg/L)
MIC_NIT   : 16    : Nitrofurantoin MIC of the infecting strain (mg/L)
RES_CIP   : 1     : Ciprofloxacin MIC multiplier (resistance factor, -)
RES_TMP   : 1     : Trimethoprim MIC multiplier (resistance factor, -)
RES_NIT   : 1     : Nitrofurantoin MIC multiplier (resistance factor, -)

// ------------------------------------------------------------ bacterial PD --
EMAX_CIP  : 0.85  : Ciprofloxacin maximum kill rate (1/h, natural log)
EC50F_CIP : 2.5   : Ciprofloxacin EC50 as a multiple of MIC (-)
HILL_CIP  : 1.6   : Ciprofloxacin Hill coefficient (-)
EMAX_TMP  : 0.95  : Trimethoprim maximum kill rate (1/h, natural log)
EC50F_TMP : 2.0   : Trimethoprim EC50 as a multiple of MIC (-)
HILL_TMP  : 1.4   : Trimethoprim Hill coefficient (-)
EMAX_NIT  : 1.20  : Nitrofurantoin maximum kill rate in urine (1/h, natural log)
EC50F_NIT : 1.0   : Nitrofurantoin EC50 as a multiple of MIC (-)
HILL_NIT  : 1.5   : Nitrofurantoin Hill coefficient (-)
// Intracellular/biofilm penetration is drug-specific: fluoroquinolones are
// concentrated several-fold inside cells, trimethoprim much less so, and
// nitrofurantoin reaches no intracellular renal reservoir at all.  A single
// shared PHI cannot reproduce both Sandberg 2012 (ciprofloxacin 7 d == 14 d)
// and Talan 2000 (trimethoprim-sulfamethoxazole needs the full 14 d).
PHI_CIP   : 0.11  : Fraction of ciprofloxacin kill reaching the reservoir (-)
PHI_TMP   : 0.048 : Fraction of trimethoprim kill reaching the reservoir (-)
PHI_NIT   : 0.0   : Fraction of nitrofurantoin kill reaching the reservoir (-)

// ---------------------------------------------------- bacterial population --
KG_P      : 0.60  : Planktonic renal growth rate (1/h) ~1.2 h doubling
KG_R      : 0.03  : Reservoir (intracellular/biofilm) growth rate (1/h)
KG_U      : 0.45  : Urine growth rate (1/h)
LNCAP_P   : 20.7  : Renal carrying capacity, ln CFU/g (= 1e9)
LNCAP_U   : 21.4  : Urine carrying capacity, ln CFU/mL (= 2e9)
LNCAP_R   : 16.1  : Reservoir carrying capacity, ln CFU/g (= 1e7)
KD_P      : 0.05  : Planktonic spontaneous death rate (1/h)
KD_R      : 0.010 : Reservoir spontaneous death rate (1/h)
// The viability midpoint must sit at ONE organism (ln 1 = 0), not below it.
// A continuous log-state has no notion of the last bacterium, so a midpoint of
// -4.6 (0.01 CFU/g) treats a compartment holding a hundredth of an organism as
// a live source: a bladder sterilised by prophylaxis still refluxed a viable
// inoculum into the kidney and re-established pyelonephritis.
LN_MIN    : 0.0   : Viability midpoint, ln CFU/g or /mL (= 1 organism)
LN_FLOOR  : -12.0 : Absorbing sterile state, ln CFU/g (= 6e-6 CFU/g)
KSTEEP    : 3.0   : Steepness of the viability sigmoid at the floor (-)
SHARP     : 3.0   : Sharpness of the one-sided softplus transfer terms (-)
KFLOOR    : 0.005 : Strength of the soft barrier driving a killed state to LN_FLOOR (1/h)
GAPS      : 4.0   : ln-CFU gap at which a transfer term reaches ~76 % of its maximum (-)

KFORM     : 0.010 : Planktonic -> reservoir conversion rate (1/h)
KDISP     : 0.012 : Reservoir -> planktonic dispersal rate (1/h)
KSHED     : 0.030 : Renal -> urine shedding rate (1/h)
KREFL     : 0.045 : Reflux re-seeding rate, per VUR grade (1/h)
VURF      : 0.20  : ln-CFU transferred per VUR grade on reflux (-)
KEXP      : 0.0   : Continuous peri-urethral re-inoculation pressure (ln CFU/mL per h)

// --------------------------------------------------------------- immunity ---
KNEU      : 0.12  : Neutrophil turnover rate (1/h)
ANEU      : 9.0   : Neutrophil recruitment gain on bacterial load (-)
KMAC      : 0.020 : Macrophage turnover rate (1/h)
AMAC      : 3.5   : Macrophage recruitment gain on bacterial load (-)
ANM       : 0.25  : Macrophage recruitment gain on neutrophils (-)
KIL6      : 0.25  : IL-6 turnover rate (1/h)
AIL6B     : 11.0  : IL-6 induction gain on bacterial load (-)
AIL6N     : 0.6   : IL-6 induction gain on neutrophils (-)
IMAX_N    : 0.42  : Maximum neutrophil-mediated kill rate (1/h)
KN50      : 2.5   : Neutrophil level for half-maximal kill, above baseline (-)
IMAX_M    : 0.10  : Maximum macrophage-mediated kill rate (1/h)
KM50      : 2.0   : Macrophage level for half-maximal kill, above baseline (-)
IMM_R     : 0.05  : Fraction of immune kill reaching the reservoir (-)
LNTHR     : 4.6   : Bacterial load giving no inflammatory drive, ln CFU/g (1e2)
KTOL_ON   : 0.0040: Rate of innate-tolerance development under sustained load (1/h)
KTOL_OFF  : 0.0009: Rate of tolerance decay once the load falls (1/h)
TOLMAX    : 0.88  : Maximum suppression of acute recruitment by tolerance (-)

// --------------------------------------------------------------- fibrosis ---
KTGF      : 0.012 : TGF-beta1 turnover rate (1/h)
ATGFM     : 0.55  : TGF-beta1 induction gain on macrophages (-)
ATGFI     : 0.10  : TGF-beta1 induction gain on IL-6 (-)
KCOL      : 0.0045: Collagen turnover rate (1/h)
COLMAX    : 6.0   : Collagen saturation level (-)
KSCAR     : 2.2e-6 : Chronic scar formation rate per unit excess collagen (1/h)
KINJ      : 7.5e-5 : Acute scar formation rate per unit squared neutrophil excess (1/h)
NEU_THR   : 2.9   : Neutrophil level below which no acute injury occurs (-)
SCARMAX   : 0.95  : Maximum scarred fraction (-)
ABP       : 0.020 : Scarring acceleration per mmHg above baseline SBP (-)

// ------------------------------------------------------------ organ level ---
KGFR      : 0.020 : Rate of GFR equilibration to its structural target (1/h)
HYPER     : 0.55  : Single-nephron hyperfiltration compensation gain (-)
KGFR_INF  : 4.0   : Acute GFR drop per unit IL-6 above baseline (mL/min)
GFR_MIN   : 5     : Lowest attainable GFR (mL/min/1.73m2)
KSBP      : 0.004 : Rate of blood-pressure equilibration (1/h)
ASBP      : 45    : Systolic BP rise at complete scarring (mmHg)

// ------------------------------------------------------ treatment switches --
ON_CIP    : 0     : Ciprofloxacin active (0/1)
ON_TMP    : 0     : Trimethoprim active (0/1)
ON_NIT    : 0     : Nitrofurantoin active (0/1)

$CMT @annotated
CIP_gut : Ciprofloxacin in gut (mg)
CIP_cen : Ciprofloxacin in central compartment (mg)
CIP_per : Ciprofloxacin in peripheral compartment (mg)
TMP_gut : Trimethoprim in gut (mg)
TMP_cen : Trimethoprim in central compartment (mg)
NIT_gut : Nitrofurantoin in gut (mg)
NIT_cen : Nitrofurantoin in central compartment (mg)
NIT_ur  : Nitrofurantoin in bladder urine (mg)
AUC_cip : Cumulative free ciprofloxacin AUC (mg*h/L)
AUC_tmp : Cumulative free trimethoprim AUC (mg*h/L)
TAM_tmp : Cumulative time free trimethoprim is above MIC (h)
LNBp    : Renal planktonic bacteria (ln CFU/g)
LNBr    : Renal tolerant reservoir (ln CFU/g)
LNBu    : Bladder urine bacteria (ln CFU/mL)
NEU     : Renal neutrophil infiltrate (normalised, 1 = resting)
MAC     : Renal macrophage pool (normalised, 1 = resting)
IL6     : Circulating IL-6 (normalised, 1 = baseline)
TOL     : Innate immune tolerance to persistent bacteriuria (0-1)
TGFB    : Renal TGF-beta1 (normalised, 1 = baseline)
COL     : Interstitial collagen (normalised, 1 = baseline)
SCAR    : Irreversibly scarred parenchymal fraction (-)
GFR     : Glomerular filtration rate (mL/min/1.73m2)
SBP     : Systolic blood pressure (mmHg)

$OMEGA @annotated @name IIV
eCL   : 0.09 : Ciprofloxacin clearance (var, log-normal)
eVC   : 0.06 : Ciprofloxacin central volume (var, log-normal)
eMIC  : 0.55 : Infecting-strain ciprofloxacin MIC (var, log-normal)
eGFR  : 0.025: Baseline GFR (var, log-normal)
eINJ  : 0.30 : Susceptibility to acute scarring (var, log-normal)

$MAIN
// Inter-individual variability.  v1 declared $OMEGA and $SIGMA blocks but no
// $MAIN or $ERROR ever referenced them, so every "virtual patient" was
// identical; these etas are the ones a virtual-population run actually uses.
double CL_CIPi  = CL_CIP * exp(eCL);
double VC_CIPi  = VC_CIP * exp(eVC);
double MIC_CIPi = MIC_CIP * exp(eMIC);
double GFR0i    = GFR0 * exp(eGFR);
double KINJi    = KINJ * exp(eINJ);

// Acute pyelonephritis at presentation: ~1e6 CFU/g parenchyma (Czaja 2007),
// a small established intracellular reservoir, and >=1e5 CFU/mL bacteriuria.
LNBp_0 = (B0_KIDNEY > 0) ? log(B0_KIDNEY) : -30.0;
LNBr_0 = (B0_RES    > 0) ? log(B0_RES)    : -30.0;
LNBu_0 = (B0_URINE  > 0) ? log(B0_URINE)  : -30.0;

// A patient does not present at the moment of inoculation: by the time of
// diagnosis the febrile illness is established, so start the inflammatory
// states on the quasi-steady values that the presenting bacterial load
// sustains, scaled by PRESENT.  Starting them at rest (as v1 did) lets an
// antibiotic sterilise the kidney before any inflammation develops, and no
// treated patient ever scars.
double drive0 = (LNBp_0 - LNTHR) / (LNCAP_P - LNTHR);
if (drive0 < 0.0) drive0 = 0.0;
if (drive0 > 1.0) drive0 = 1.0;
double neu0 = 1.0 + ANEU * drive0;
double mac0 = 1.0 + AMAC * drive0 + ANM * (neu0 - 1.0);
double il60 = 1.0 + AIL6B * drive0 + AIL6N * (neu0 - 1.0);

NEU_0  = 1.0 + PRESENT * (neu0 - 1.0);
MAC_0  = 1.0 + PRESENT * (mac0 - 1.0);
IL6_0  = 1.0 + PRESENT * (il60 - 1.0);
TOL_0  = 0.0;
TGFB_0 = 1.0;
COL_0  = 1.0;

SCAR_0 = SCAR0;
// Start on the structural GFR / SBP implied by any pre-existing scar, so a
// patient with old scars is already at his own steady state.
GFR_0  = GFR0i * (1.0 - SCAR0) * (1.0 + HYPER * SCAR0);
SBP_0  = SBP0 + ASBP * SCAR0;

$ODE
// ======================================================================= PK ==
double cip_c  = CIP_cen / VC_CIPi;                 // total plasma (mg/L)
double cip_f  = FU_CIP * cip_c;                   // free plasma (mg/L)
double cip_t  = KP_CIP * cip_f;                   // renal interstitium (mg/L)

dxdt_CIP_gut = -KA_CIP * CIP_gut;
dxdt_CIP_cen =  KA_CIP * CIP_gut
                - (CL_CIPi / VC_CIPi) * CIP_cen
                - (Q_CIP   / VC_CIPi) * CIP_cen
                + (Q_CIP   / VP_CIP)  * CIP_per;
dxdt_CIP_per =  (Q_CIP / VC_CIPi) * CIP_cen - (Q_CIP / VP_CIP) * CIP_per;

double tmp_c = TMP_cen / VC_TMP;
double tmp_f = FU_TMP * tmp_c;
double tmp_t = KP_TMP * tmp_f;

dxdt_TMP_gut = -KA_TMP * TMP_gut;
dxdt_TMP_cen =  KA_TMP * TMP_gut - (CL_TMP / VC_TMP) * TMP_cen;

double nit_c = NIT_cen / VC_NIT;
double nit_t = KP_NIT * nit_c;                    // negligible by design
double nit_u = NIT_ur / VURINE * 1000.0;          // mg/mL -> ug/mL == mg/L

dxdt_NIT_gut = -KA_NIT * NIT_gut;
dxdt_NIT_cen =  KA_NIT * NIT_gut - (CL_NIT / VC_NIT) * NIT_cen;
dxdt_NIT_ur  =  FE_NIT * (CL_NIT / VC_NIT) * NIT_cen - KVOID * NIT_ur;

// Exposure accumulators -------------------------------------------------------
dxdt_AUC_cip = cip_f;
dxdt_AUC_tmp = tmp_f;
dxdt_TAM_tmp = (tmp_f > MIC_TMP * RES_TMP) ? 1.0 : 0.0;

// Urinary drug concentrations reaching bladder bacteria (mg/L).  Both
// ciprofloxacin and trimethoprim are concentrated many-fold in urine; the
// steady-state urinary level is the renally excreted mass per unit urine flow.
double cip_u = FE_CIP * CL_CIPi * cip_c / (KVOID * VURINE / 1000.0);
double tmp_u = FE_TMP * CL_TMP * tmp_c / (KVOID * VURINE / 1000.0);

// ======================================================= PHARMACODYNAMICS ====
// lsoda can undershoot an amount compartment slightly below zero between
// steps.  pow(negative, non-integer) is NaN, which silently poisons every
// downstream state, so every concentration entering an Emax term is floored
// at zero first.
if (cip_t < 0.0) cip_t = 0.0;
if (tmp_t < 0.0) tmp_t = 0.0;
if (nit_t < 0.0) nit_t = 0.0;
if (cip_u < 0.0) cip_u = 0.0;
if (tmp_u < 0.0) tmp_u = 0.0;
if (nit_u < 0.0) nit_u = 0.0;

double mic_c = MIC_CIPi * RES_CIP;
double mic_t = MIC_TMP * RES_TMP;
double mic_n = MIC_NIT * RES_NIT;

// --- kill in renal parenchyma (ciprofloxacin + trimethoprim only) -----------
double ec_c  = EC50F_CIP * mic_c;
double kcipT = ON_CIP * EMAX_CIP * pow(cip_t, HILL_CIP) /
               (pow(ec_c, HILL_CIP) + pow(cip_t, HILL_CIP));
double ec_t  = EC50F_TMP * mic_t;
double ktmpT = ON_TMP * EMAX_TMP * pow(tmp_t, HILL_TMP) /
               (pow(ec_t, HILL_TMP) + pow(tmp_t, HILL_TMP));
// Nitrofurantoin reaches no therapeutic parenchymal concentration; this term
// is kept explicit (and near zero) rather than omitted, so the assumption is
// visible in the equations.
double ec_n  = EC50F_NIT * mic_n;
double knitT = ON_NIT * EMAX_NIT * pow(nit_t, HILL_NIT) /
               (pow(ec_n, HILL_NIT) + pow(nit_t, HILL_NIT));

double kill_tissue = kcipT + ktmpT + knitT;
double kill_reserv = PHI_CIP * kcipT + PHI_TMP * ktmpT + PHI_NIT * knitT;

// --- kill in bladder urine ---------------------------------------------------
double kcipU = ON_CIP * EMAX_CIP * pow(cip_u, HILL_CIP) /
               (pow(ec_c, HILL_CIP) + pow(cip_u, HILL_CIP));
double ktmpU = ON_TMP * EMAX_TMP * pow(tmp_u, HILL_TMP) /
               (pow(ec_t, HILL_TMP) + pow(tmp_u, HILL_TMP));
double knitU = ON_NIT * EMAX_NIT * pow(nit_u, HILL_NIT) /
               (pow(ec_n, HILL_NIT) + pow(nit_u, HILL_NIT));

double kill_urine = kcipU + ktmpU + knitU;

// ============================================================== IMMUNITY =====
// Inflammatory drive: 0 below 1e2 CFU/g, 1 at carrying capacity.
double drive = (LNBp - LNTHR) / (LNCAP_P - LNTHR);
if (drive < 0.0) drive = 0.0;
if (drive > 1.0) drive = 1.0;

double immune = IMAX_N * (NEU - 1.0) / (KN50 + (NEU - 1.0))
              + IMAX_M * (MAC - 1.0) / (KM50 + (MAC - 1.0));
if (immune < 0.0) immune = 0.0;

// ============================================================ BACTERIOLOGY ===
// Viability sigmoid: 0 below the extinction floor, 1 above it.  It multiplies
// growth AND kill, so extinction is an absorbing state and a sterile kidney
// cannot regenerate its own infection.
double viab_p = 1.0 / (1.0 + exp(-KSTEEP * (LNBp - LN_MIN)));
double viab_r = 1.0 / (1.0 + exp(-KSTEEP * (LNBr - LN_MIN)));
double viab_u = 1.0 / (1.0 + exp(-KSTEEP * (LNBu - LN_MIN)));

// One-sided (softplus) transfers: a source compartment can only pull a sink
// compartment UP toward the burden it sustains, never push it down.  Each
// transfer is gated by the VIABILITY OF ITS SOURCE, so an extinct compartment
// cannot seed anything.  Without that gate the softplus floor (log1p(exp(0)))
// is positive even between two empty compartments, and the model bootstraps
// an infection out of a sterile urinary tract.
// Guarded softplus: for large positive x, log1p(exp(SHARP*x))/SHARP -> x, and
// evaluating exp() there overflows to Inf once SHARP*x > ~709.  Without the
// guard every scenario that sterilises the kidney produces NaN within weeks.
#define SOFTPLUS(x) (((SHARP) * (x) > 30.0) ? (x) : (log1p(exp(SHARP * (x))) / SHARP))

// Transfers must SATURATE.  If the rate scales with the log gap, a single
// instant of heavy bacteriuria drives the sterile kidney up at >3 ln/h and
// re-infection is complete before any antimicrobial can act -- which makes
// prophylaxis useless for mechanical reasons rather than biological ones.
// Bounding each transfer at k (times VUR grade for reflux) means re-infecting
// a sterile kidney from the bladder takes days of sustained bacteriuria, so
// prophylaxis that clears the bladder in hours does prevent pyelonephritis.
#define XFER(x) (tanh(SOFTPLUS(x) / GAPS))

double seed_refl = viab_u * KREFL * VUR * XFER(LNBu + VURF * VUR - LNBp);
double seed_disp = viab_r * KDISP * XFER(LNBr - LNBp);
double seed_form = viab_p * KFORM * XFER(LNBp - LNBr);
double seed_shed = viab_p * KSHED * XFER(LNBp - LNBu);

// Soft lower barrier toward an absorbing sterile state.  The target must sit
// well BELOW the viability midpoint LN_MIN: parking a sterilised compartment
// at LN_MIN itself leaves it 50 % viable, and it simply regrows the moment the
// antibiotic is withdrawn.  At LN_FLOOR the viability sigmoid is ~1e-10, so
// the state is genuinely absorbing and only an external re-inoculation or
// reflux from a still-infected compartment can restart growth.
double floor_p = KFLOOR * (LN_FLOOR - LNBp) * (1.0 - viab_p);
double floor_r = KFLOOR * (LN_FLOOR - LNBr) * (1.0 - viab_r);
double floor_u = KFLOOR * (LN_FLOOR - LNBu) * (1.0 - viab_u);

dxdt_LNBp = viab_p * (KG_P * (1.0 - LNBp / LNCAP_P) - KD_P - immune - kill_tissue)
            + seed_refl + seed_disp + floor_p;

dxdt_LNBr = viab_r * (KG_R * (1.0 - LNBr / LNCAP_R) - KD_R
                      - IMM_R * immune - kill_reserv)
            + seed_form + floor_r;

dxdt_LNBu = viab_u * (KG_U * (1.0 - LNBu / LNCAP_U) - KVOID - kill_urine)
            + seed_shed + KEXP + floor_u;

// ================================================ INFLAMMATORY MEDIATORS =====
// Each is k*(stimulus) - k*X with stimulus == 1 at baseline, so the uninfected
// kidney is an exact fixed point at NEU=MAC=IL6=TGFB=COL=1.
// Innate tolerance.  Sustained bacteriuria down-regulates the acute,
// neutrophil-driven response: untreated renal infection converts to
// asymptomatic bacteriuria rather than a permanent acute attack (Svanborg
// 2006; Sunden 2010).  Tolerance decays over weeks once the load falls, so a
// later re-infection with a virulent strain mounts a fresh acute response --
// which is why scar burden tracks the NUMBER of febrile episodes rather than
// the total duration of bacteriuria (Shaikh 2010, 2014).
dxdt_TOL  = KTOL_ON * drive * (1.0 - TOL) - KTOL_OFF * TOL;
double acute = 1.0 - TOLMAX * TOL;

dxdt_NEU  = KNEU * (1.0 + ANEU  * drive * acute) - KNEU * NEU;
dxdt_MAC  = KMAC * (1.0 + AMAC  * drive + ANM   * (NEU - 1.0)) - KMAC * MAC;
dxdt_IL6  = KIL6 * (1.0 + AIL6B * drive * acute + AIL6N * (NEU - 1.0)) - KIL6 * IL6;

// ================================================================ FIBROSIS ===
dxdt_TGFB = KTGF * (1.0 + ATGFM * (MAC - 1.0) + ATGFI * (IL6 - 1.0)) - KTGF * TGFB;
dxdt_COL  = KCOL * TGFB * (1.0 - COL / COLMAX) / (1.0 - 1.0 / COLMAX) - KCOL * COL;

double col_excess = COL - 1.0;
if (col_excess < 0.0) col_excess = 0.0;
// Hypertension accelerates scarring (RAAS feedback).
double bp_gain = 1.0 + ABP * (SBP - SBP0);
// Two mechanisms, as in the DMSA literature: (i) acute neutrophil-mediated
// oxidative injury during a febrile episode, which is what produces a discrete
// post-pyelonephritic scar, and (ii) slow TGF-beta/collagen-driven
// tubulointerstitial fibrosis during smouldering chronic infection.
double neu_excess = NEU - NEU_THR;
if (neu_excess < 0.0) neu_excess = 0.0;
double acute_injury   = KINJi * neu_excess * neu_excess;
double chronic_injury = KSCAR * col_excess;
dxdt_SCAR = (acute_injury + chronic_injury) * bp_gain * (1.0 - SCAR / SCARMAX);

// ============================================================= ORGAN LEVEL ===
// Surviving parenchyma, with single-nephron hyperfiltration compensation.
double gfr_struct = GFR0i * (1.0 - SCAR) * (1.0 + HYPER * SCAR);
double gfr_target = gfr_struct - KGFR_INF * (IL6 - 1.0);
if (gfr_target < GFR_MIN) gfr_target = GFR_MIN;
dxdt_GFR = KGFR * (gfr_target - GFR);

dxdt_SBP = KSBP * (SBP0 + ASBP * SCAR - SBP);

$TABLE
double LOG10_KIDNEY = (LNBp + log(1.0 + exp(LNBr - LNBp))) / log(10.0);
double LOG10_RES    = LNBr / log(10.0);
double LOG10_URINE  = LNBu / log(10.0);
double CIP_PLASMA   = CIP_cen / VC_CIPi;
double CIP_FREE     = FU_CIP * CIP_PLASMA;
double CIP_TISSUE   = KP_CIP * CIP_FREE;
double CIP_URINE    = FE_CIP * CL_CIPi * CIP_PLASMA / (KVOID * VURINE / 1000.0);
double TMP_PLASMA   = TMP_cen / VC_TMP;
double TMP_FREE     = FU_TMP * TMP_PLASMA;
double NIT_PLASMA   = NIT_cen / VC_NIT;
double NIT_URINE    = NIT_ur / VURINE * 1000.0;

// Exposure indices.  AUCCIP / AUCTMP are the raw cumulative free AUCs, so any
// fAUC24/MIC for any window can be computed as
//     (AUC(t2) - AUC(t1)) / ((t2 - t1)/24) / MIC
// in the analysis.  fAUC24_MIC below is the running mean DAILY index since
// t = 0, which equals the on-therapy index only while dosing continues --
// after the course ends it is diluted by the drug-free time.  (v1 reported an
// instantaneous free-concentration/MIC ratio under the name "fAUC/MIC" and
// then compared it with the published target of 125, which is an AUC target.)
double AUCCIP       = AUC_cip;
double AUCTMP       = AUC_tmp;
double DAY          = (TIME > 0) ? TIME / 24.0 : 1.0e-9;
double fAUC24_MIC   = (AUC_cip / DAY) / (MIC_CIPi * RES_CIP);
double fAUC24_TMP   = (AUC_tmp / DAY) / (MIC_TMP * RES_TMP);
double PCT_TgtMIC   = (TIME > 0) ? 100.0 * TAM_tmp / TIME : 0.0;

double SCAR_PCT     = 100.0 * SCAR;
double CKD_STAGE    = (GFR >= 90) ? 1 : (GFR >= 60) ? 2 : (GFR >= 45) ? 3 :
                      (GFR >= 30) ? 3.5 : (GFR >= 15) ? 4 : 5;
// Bacteriological cure: < 1e3 CFU/g parenchyma and < 1e3 CFU/mL urine
double CURED        = (LOG10_KIDNEY < 3.0 && LOG10_URINE < 3.0) ? 1.0 : 0.0;
// Significant bacteriuria, the clinical definition of a (recurrent) UTI
double UTI_FLAG     = (LOG10_URINE >= 5.0) ? 1.0 : 0.0;
// Urosepsis risk marker: very high renal burden with a systemic IL-6 response
double SEPSIS_RISK  = (LOG10_KIDNEY > 7.5 && IL6 > 8.0) ? 1.0 : 0.0;

$CAPTURE @annotated
LOG10_KIDNEY : Renal bacterial burden (log10 CFU/g)
LOG10_RES    : Tolerant reservoir burden (log10 CFU/g)
LOG10_URINE  : Urine bacterial count (log10 CFU/mL)
CIP_PLASMA   : Ciprofloxacin total plasma concentration (mg/L)
CIP_FREE     : Ciprofloxacin free plasma concentration (mg/L)
CIP_TISSUE   : Ciprofloxacin renal interstitial concentration (mg/L)
CIP_URINE    : Ciprofloxacin urinary concentration (mg/L)
TMP_PLASMA   : Trimethoprim plasma concentration (mg/L)
TMP_FREE     : Trimethoprim free plasma concentration (mg/L)
NIT_PLASMA   : Nitrofurantoin plasma concentration (mg/L)
NIT_URINE    : Nitrofurantoin urinary concentration (mg/L)
AUCCIP       : Cumulative free ciprofloxacin AUC (mg*h/L)
AUCTMP       : Cumulative free trimethoprim AUC (mg*h/L)
fAUC24_MIC   : Running mean daily ciprofloxacin fAUC/MIC since t=0 (-)
fAUC24_TMP   : Running mean daily trimethoprim fAUC/MIC since t=0 (-)
PCT_TgtMIC   : Percentage of time trimethoprim is above MIC (%)
MIC_CIPi     : Individual ciprofloxacin MIC (mg/L)
SCAR_PCT     : Scarred parenchyma (%)
CKD_STAGE    : KDIGO CKD stage (-)
CURED        : Bacteriological cure flag (-)
UTI_FLAG     : Significant bacteriuria flag (-)
SEPSIS_RISK  : Urosepsis risk flag (-)
'

# --------------------------------------------------------------------------- #
# Compile
# --------------------------------------------------------------------------- #
cpn_model <- function(quiet = TRUE) {
  mrgsolve::mcode("cpn_qsp_v2", cpn_code, quiet = quiet)
}

# --------------------------------------------------------------------------- #
# Dosing helpers — `amt` is the DOSE; bioavailability is applied here because
# the gut compartments are written without an F_ bioavailability term.
# --------------------------------------------------------------------------- #
ev_cipro <- function(dose = 500, ndays = 14, start_day = 0, F = 0.70) {
  mrgsolve::ev(time = start_day * 24, amt = dose * F, ii = 12,
               addl = max(0, ndays * 2 - 1), cmt = "CIP_gut")
}
ev_tmp <- function(dose = 160, ndays = 14, start_day = 0, F = 0.95) {
  mrgsolve::ev(time = start_day * 24, amt = dose * F, ii = 12,
               addl = max(0, ndays * 2 - 1), cmt = "TMP_gut")
}
ev_nitro <- function(dose = 50, ndays = 365, start_day = 0, F = 0.75) {
  mrgsolve::ev(time = start_day * 24, amt = dose * F, ii = 24,
               addl = max(0, ndays - 1), cmt = "NIT_gut")
}

# Discrete re-infection: seed the bladder with `cfu` CFU/mL on the given days.
# EVID 8 REPLACES the compartment value, which is the right semantics for a
# log-scale state (adding to a log amount would be meaningless).  Whether the
# episode then becomes pyelonephritis depends on the VUR grade and on whether
# antimicrobial prophylaxis clears the bladder first -- the mechanism behind
# the RIVUR result that prophylaxis halves recurrences.
ev_reinfect <- function(days, cfu = 1e5) {
  mrgsolve::as.ev(data.frame(time = days * 24, amt = log(cfu),
                             cmt = "LNBu", evid = 8))
}
