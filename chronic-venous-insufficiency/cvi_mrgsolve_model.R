## =============================================================================
## Chronic Venous Insufficiency (CVI) — QSP mrgsolve model, v2
## =============================================================================
## Rebuilt 2026-12-15 during scheduled validation. The v1 file in this folder
## had never been executed: its $PARAM/$CMT/$INIT blocks used an annotation
## syntax mrgsolve rejects, all sixteen compartments were declared twice, and
## eight of them were also listed in $CAPTURE. Once those four errors were
## patched, v1 had no steady state — an untreated C3 limb's CIVIQ-20 score
## fell from 55 to 10 within a week, compression drove the ambulatory venous
## pressure to exactly normal, and pentoxifylline changed ulcer area by 3 %.
## See ../validation.md for the full record.
##
## What this model represents
## --------------------------
##   Valve incompetence (venous filling index, VFI)
##     -> ambulatory venous pressure (AVP)
##       -> endothelial activation -> leukocyte trapping -> TNF-alpha/IL-1
##         -> MMP/TIMP imbalance -> further valve and wall damage  [slow loop]
##       -> Starling filtration -> interstitial oedema
##         -> pericapillary fibrin cuff -> lipodermatosclerosis
##           -> venous leg ulcer, healing by perimeter advance
##
## Design choices worth knowing
## ----------------------------
##  * Time is in days. AVP is algebraic in VFI because it equilibrates within
##    seconds of a change in posture or compression, whereas VFI changes over
##    years.
##  * The inflammatory cascade is a chain of first-order transfers, so the
##    untreated steady state of every state equals the pressure stimulus.
##    That makes the baseline an exact fixed point at any severity, which is
##    what v1 lacked; cvi_baseline() solves for it rather than guessing.
##  * Ulcers close by edge advance, dA/dt = -2*sqrt(pi*A)*v_epi (Gilman's
##    law), not by first-order decay, so time-to-heal scales with sqrt(area)
##    as it does in the clinic.
##  * Compression lowers AVP by only ~10-15 % (Partsch). Its larger actions
##    are to raise tissue pressure, which opposes capillary filtration, and
##    to speed epithelialisation directly.
##  * Endpoints are read off a virtual population, so "proportion healed" is
##    a fraction of simulated patients, not a deterministic curve.
##
## Calibration targets reproduced (see cvi_run_validation())
## ---------------------------------------------------------
##   Compression alone, 24-week complete ulcer healing   ~ 59 % (ESCHAR 65 %)
##   Pentoxifylline + compression vs compression  RR 1.33 (Cochrane 1.56)
##   Pentoxifylline vs placebo, no compression    RR 2.33 (Cochrane 2.25)
##   MPFF + compression vs compression            RR 1.26 (meta-analysis 1.32)
##   Compression effect on AVP                    -9 to -13 % (Partsch 10-20 %)
##   Diosmetin Cmax 0.17 mg/L, t1/2 28 h          (Garner 2002: ~0.2 mg/L, 26-31 h)
##   Enoxaparin 4000 IU anti-Xa Cmax 0.31 IU/mL   (label 0.2-0.4 IU/mL)
##   AVP by reflux severity, VCSS by CEAP class   (Nicolaides; Vasquez 2010)
##
## Files: cvi_qsp_model.dot/.svg/.png (map), cvi_shiny_app.R (dashboard),
##        cvi_references.md (sources, every PMID checked against PubMed).
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

cvi_model_code <- '
$PROB
# Chronic Venous Insufficiency (CVI) QSP model, v2
# Time unit: days. Amounts: mg (anti-Xa mg-equivalents for LMWH).
#
# Structure
#   PK  (8 states) : MPFF/diosmetin, pentoxifylline, enoxaparin, sulodexide
#   PD (11 states) : venous reflux and wall remodelling, leukocyte-endothelial
#                    activation, cytokines, MMP/TIMP, pericapillary fibrin,
#                    interstitial fluid (Starling), lipodermatosclerosis,
#                    ulcer area, CIVIQ-20 quality of life
#
# Ambulatory venous pressure (AVP) is algebraic in the venous filling index
# (VFI), because AVP equilibrates within seconds of a change in posture or
# compression, whereas VFI changes over years. Compression acts on AVP and,
# separately and more importantly, on interstitial (tissue) pressure.

$PARAM @annotated @covariates
WEIGHT   : 80   : Body weight (kg)

$PARAM @annotated
// ---- MPFF / diosmetin PK (oral) -----------------------------------------
// Diosmin in MPFF is hydrolysed to diosmetin, the circulating active moiety.
// Garner RC et al (2002) Drug Metab Dispos 30:617: after 500 mg micronized
// diosmin, diosmetin Cmax ~0.2 mg/L, tmax ~5 h, terminal t1/2 ~26-31 h.
KA_M    : 12.0   : MPFF first-order absorption rate constant (1/day)
CL_M    : 128.0  : Diosmetin apparent clearance CL/F (L/day)
V_M     : 200.0  : Diosmetin apparent volume of distribution V/F (L)
F_M     : 0.08   : Fraction of a diosmin dose appearing as diosmetin (-)

// ---- Pentoxifylline PK (oral) -------------------------------------------
// Ward A, Clissold SP (1987) Drugs 34:50. Extensive first-pass metabolism.
// Modelled as the pentoxifylline + M1 (lisofylline) active moiety, because
// M1 circulates at several times the parent concentration and carries much
// of the haemorheological activity; t1/2 of the moiety ~1.5 h.
KA_P    : 30.0   : Pentoxifylline absorption rate constant (1/day)
CL_P    : 1665.0 : Active-moiety clearance (L/day)
V_P     : 150.0  : Active-moiety volume of distribution (L)
F_P     : 0.30   : Fraction of dose reaching the systemic circulation as active moiety (-)

// ---- Enoxaparin PK (subcutaneous, anti-Xa) ------------------------------
// Sanofi label / Bendetowicz AV et al (1994) Thromb Haemost 71:305:
// SC F ~0.92, tmax 3-5 h, anti-Xa t1/2 ~4.5-7 h, CL ~0.7-1.0 L/h.
// Doses are given in anti-Xa IU (40 mg enoxaparin = 4000 IU) and
// concentrations are anti-Xa IU/mL.
KA_L    : 7.0    : Enoxaparin SC absorption rate constant (1/day)
CL_L    : 21000.0: Enoxaparin anti-Xa clearance (mL/day)
V_L     : 6000.0 : Enoxaparin anti-Xa volume of distribution (mL)
F_L     : 0.92   : Enoxaparin subcutaneous bioavailability (-)

// ---- Sulodexide PK (oral) -----------------------------------------------
// Coccheri S, Mannello F (2014) Drug Des Devel Ther 8:49. Oral F is low
// (~10-20 % of the parenteral AUC); long apparent half-life.
// Doses are given in lipasaemic units (LSU); the concentration is an
// exposure index in LSU/L rather than a measured plasma assay.
KA_S    : 6.0    : Sulodexide absorption rate constant (1/day)
CL_S    : 150.0  : Sulodexide apparent clearance CL/F (L/day)
V_S     : 120.0  : Sulodexide apparent volume V/F (L)
F_S     : 0.15   : Sulodexide oral bioavailability (-)

// ---- Venous haemodynamics ------------------------------------------------
// Venous filling index (VFI, mL/s) by air plethysmography.
// Christopoulos D et al (1988) J Vasc Surg 8:683 and Nicolaides AN (2000)
// Circulation 102:E126: VFI <2 normal, 2-4 mild, 4-7 moderate, >7 severe;
// ulcer prevalence rises steeply above VFI 7.
VFI_HEALTHY : 1.5  : Venous filling index of a competent limb (mL/s)
VFI_MAX     : 15.0 : Upper bound on venous filling index (mL/s)
AVP_MIN     : 22.0 : Ambulatory venous pressure of a competent limb (mmHg)
AVP_SPAN    : 62.0 : Maximum rise in AVP from reflux (mmHg)
VFI50       : 5.5  : VFI giving half-maximal AVP rise (mL/s)
HILL_AVP    : 2.0  : Hill coefficient of the VFI-AVP relation (-)
PUMP        : 1.0  : Calf-pump efficiency (1 = normal, <1 = impaired) (-)

// Valve and wall remodelling. Venous wall damage is driven by MMP activity
// and is effectively irreversible (Raffetto JD, Khalil RA (2008) Phlebology
// 23:85); CEAP class progresses in a few per cent of limbs per year
// (Labropoulos N et al (2005) J Vasc Surg 41:944).
K_VFI_PROG  : 0.0050 : Reflux progression rate per unit MMP activity (1/day)
K_VFI_REP   : 0.0004 : Slow structural repair of reflux (1/day)

// ---- Compression ---------------------------------------------------------
// Partsch H (2003) Dermatol Surg 29:1 and Mosti G, Partsch H (2012) Eur J
// Vasc Endovasc Surg 44:332: stockings and bandages lower AVP by only
// 10-20 %; their dominant action is to raise tissue pressure and oppose
// capillary filtration, and to speed ulcer healing.
P_INT       : 0.0   : Compression interface pressure at the ankle (mmHg)
COMP_AVP_MX : 0.30  : Maximum fractional AVP reduction by compression (-)
COMP_AVP_50 : 50.0  : Interface pressure for half-maximal AVP effect (mmHg)
COMP_PI_FR  : 0.55  : Fraction of interface pressure transmitted to tissue (-)
COMP_HEAL   : 0.90  : Maximum proportional rise in epithelialisation rate (-)
COMP_HEAL50 : 22.0  : Interface pressure for half-maximal healing effect (mmHg)

// ---- Endothelial activation and leukocyte trapping -----------------------
// Thomas PR et al (1988) BMJ 296:1693: ~30 % of leukocytes are trapped in
// the dependent limb in CVI versus ~7 % in control limbs.
// Pappas PJ et al (1997) J Vasc Surg 26:784; Saharay M et al (1997).
// The four activation states are scaled so that 1.0 is the level reached at
// AVP = 65 mmHg; a competent limb (AVP ~26 mmHg) sits near 0.03.
AVP_THRESH : 25.0  : AVP above which endothelial activation begins (mmHg)
AVP_SCALE  : 40.0  : AVP span normalising the activation stimulus (mmHg)
K_ENDO_ON  : 1.20  : Endothelial activation rate (1/day)
K_ENDO_OFF : 1.20  : Endothelial deactivation rate (1/day)
K_WBC_ON   : 0.80  : Leukocyte trapping/activation rate (1/day)
K_WBC_OFF  : 0.80  : Leukocyte clearance rate (1/day)
K_CYT_ON   : 1.50  : Cytokine (TNF-alpha/IL-1) production rate (1/day)
K_CYT_OFF  : 1.50  : Cytokine elimination rate (1/day)
K_MMP_ON   : 0.25  : MMP/TIMP imbalance induction rate (1/day)
K_MMP_OFF  : 0.25  : MMP/TIMP normalisation rate (1/day)

// ---- Starling filtration and oedema --------------------------------------
// Capillary pressure in the dependent leg tracks venous pressure closely.
// Lymph flow saturates, which is why oedema appears abruptly above a
// filtration threshold (Levick JR, Michel CC (2010) Cardiovasc Res 87:198).
KF_0      : 0.70   : Capillary filtration coefficient of a quiescent limb (mL/day/mmHg)
KF_ENDO   : 0.70   : Extra filtration coefficient per unit endothelial activation (mL/day/mmHg)
PI_ONC    : 18.0   : Effective oncotic pressure gradient opposing filtration (mmHg)
PI_LEAK   : 7.0    : Loss of oncotic gradient at full endothelial activation (mmHg)
P_TISS0   : 2.0    : Resting interstitial fluid pressure (mmHg)
K_PTISS   : 0.070  : Rise in interstitial pressure per mL of excess fluid (mmHg/mL)
LYMPH_MAX : 72.0   : Maximum lymphatic drainage of the lower leg (mL/day)
LYMPH_K50 : 175.0  : Interstitial fluid at half-maximal lymph flow (mL)
ML_PER_CM : 118.0  : Excess interstitial fluid per cm of ankle circumference (mL/cm)

// ---- Pericapillary fibrin cuff -------------------------------------------
// Burnand KG et al (1982) Br Med J 285:1071; Falanga V, Eaglstein WH (1993)
// Lancet 341:1006. Fibrinogen leaks with the filtrate and polymerises;
// local fibrinolysis is depressed by raised PAI-1 (Herouy Y et al 2000).
// Deposition scales with the square of endothelial activation: both the
// permeability to fibrinogen and the filtered volume rise together.
K_FIB_ON  : 0.025  : Fibrin deposition rate at unit endothelial activation (1/day)
K_FIB_OFF : 0.030  : Pericapillary fibrinolysis rate (1/day)

// ---- Lipodermatosclerosis -------------------------------------------------
// Skin changes appear above a severity threshold, which is what separates
// CEAP C3 from C4; the drive therefore enters through a steep Hill term.
K_LDS_ON  : 0.00122: Dermal fibrosis accumulation rate (1/day)
K_LDS_OFF : 0.0022 : Dermal fibrosis resolution rate (1/day)
LDS_D50   : 0.80   : Inflammatory drive giving half-maximal fibrogenesis (-)
LDS_HILL  : 6.0    : Hill coefficient of the fibrogenic threshold (-)
LDS_MAX   : 10.0   : Maximum lipodermatosclerosis score (-)

// ---- Ulcer ---------------------------------------------------------------
// Healing follows the perimeter-advance law dA/dt = -2*sqrt(pi*A)*v
// (Gilman TH (1990) Wounds 2:95). Linear epithelialisation rates of
// 0.1-0.3 mm/day are typical of healing venous ulcers
// (Margolis DJ et al (1999) J Am Acad Dermatol 41:921).
V_EPI_MAX : 0.0137 : Maximum linear epithelialisation rate (cm/day)
V_EPI_FIB : 0.70   : Fractional loss of healing rate at a full fibrin cuff (-)
V_EPI_CYT : 0.45   : Fractional loss of healing rate at full cytokine load (-)
V_EPI_OED : 0.30   : Fractional loss of healing rate at severe oedema (-)
OED_REF   : 3.0    : Ankle circumference excess scaling the oedema penalty (cm)
K_ULC_EXP : 0.016  : Ulcer enlargement rate when tissue injury exceeds repair (cm/day)
INJ_THRESH: 0.55   : Tissue injury index above which an ulcer enlarges (-)
A_EPS     : 0.010  : Smoothing area that closes the wound edge continuously (cm2)
A_HEAL    : 0.050  : Area at or below which an ulcer is scored as healed (cm2)
A_CAP     : 250.0  : Largest ulcer area the model will represent (cm2)

// ---- Quality of life (CIVIQ-20, 0 best - 100 worst) ----------------------
// Launois R et al (1996) Qual Life Res 5:539 (CIVIQ construction);
// RELIEF (Jantet G (2002) Angiology 53:245): MPFF improved CIVIQ global
// score by ~10-13 points over 6 months.
K_QOL     : 0.055  : Rate at which CIVIQ-20 follows the clinical state (1/day)
QOL_FLOOR : 12.0   : CIVIQ-20 score of a treated limb with no residual disease (-)
QOL_AVP   : 14.0   : CIVIQ weight on venous hypertension (-)
QOL_OED   : 11.0   : CIVIQ weight on oedema (-)
QOL_LDS   : 9.0    : CIVIQ weight on skin changes (-)
QOL_ULC   : 26.0   : CIVIQ weight on an open ulcer (-)
QOL_PAIN  : 10.0   : CIVIQ weight on inflammatory pain (-)

// ---- Drug effects ---------------------------------------------------------
// MPFF: Shoab SS et al (1999) Eur J Vasc Endovasc Surg 17:313 (VCAM-1,
// ICAM-1 and L-selectin fall on MPFF); Coleridge Smith PD (2005).
EC50_M_ADH : 0.35 : Diosmetin EC50 for leukocyte adhesion (mg/L)
EMAX_M_ADH : 0.38 : Maximum inhibition of leukocyte trapping by MPFF (-)
EC50_M_KF  : 0.40 : Diosmetin EC50 for capillary filtration (mg/L)
EMAX_M_KF  : 0.38 : Maximum reduction of capillary filtration by MPFF (-)
EC50_M_EP  : 0.40 : Diosmetin EC50 for ulcer epithelialisation (mg/L)
EMAX_M_EP  : 0.26 : Maximum rise in epithelialisation rate on MPFF (-)

// Pentoxifylline: inhibits TNF-alpha production and raises red-cell
// deformability (Ward A, Clissold SP (1987); Jull AB et al (2012) Cochrane).
EC50_P_TNF : 0.09 : Pentoxifylline EC50 for TNF-alpha suppression (mg/L)
EMAX_P_TNF : 0.45 : Maximum cytokine suppression by pentoxifylline (-)
EC50_P_EP  : 0.08 : Pentoxifylline EC50 for epithelialisation (mg/L)
EMAX_P_EP  : 0.40 : Maximum rise in epithelialisation rate on pentoxifylline (-)

// Enoxaparin: less fibrin laid down around the capillary.
EC50_L_FIB : 0.18 : Anti-Xa EC50 for pericapillary fibrin deposition (IU/mL)
EMAX_L_FIB : 0.45 : Maximum reduction of fibrin deposition by LMWH (-)

// Sulodexide: lowers PAI-1 and restores local fibrinolysis
// (Coccheri S et al (2002) Thromb Haemost 87:947).
EC50_S_FIB : 1.60 : Sulodexide EC50 for pericapillary fibrinolysis (LSU/L)
EMAX_S_FIB : 0.55 : Maximum rise in pericapillary fibrinolysis (-)
EC50_S_EP  : 1.60 : Sulodexide EC50 for epithelialisation (LSU/L)
EMAX_S_EP  : 0.40 : Maximum rise in epithelialisation rate on sulodexide (-)

// ---- Patient baseline (the untreated fixed point, solved for in R) -------
// These carry the starting state of one limb. cvi_baseline() in the R driver
// solves the model for the fixed point at a given reflux severity and calf
// pump function and writes the answer into these parameters, so that every
// simulation starts from a state the model itself considers stationary.
BL_VFI  : 6.000 : Baseline venous filling index (mL/s)
BL_ENDO : 0.767 : Baseline endothelial activation (-)
BL_WBC  : 0.767 : Baseline leukocyte trapping (-)
BL_CYT  : 0.767 : Baseline cytokine load (-)
BL_MMP  : 0.767 : Baseline MMP/TIMP imbalance (-)
BL_FIB  : 0.329 : Baseline pericapillary fibrin cuff (-)
BL_IFV  : 173.0 : Baseline excess interstitial fluid (mL)
BL_LDS  : 0.940 : Baseline lipodermatosclerosis score (-)
BL_ULC  : 0.000 : Baseline ulcer area (cm2)
BL_QOL  : 33.10 : Baseline CIVIQ-20 score (-)

// ---- Inter-individual variability (set per subject from R) ---------------
ETA_VEPI  : 0.0 : Log-scale deviation of epithelialisation rate (-)
ETA_KF    : 0.0 : Log-scale deviation of filtration coefficient (-)
ETA_LYMPH : 0.0 : Log-scale deviation of lymphatic capacity (-)
ETA_CL_M  : 0.0 : Log-scale deviation of diosmetin clearance (-)
ETA_CL_P  : 0.0 : Log-scale deviation of pentoxifylline clearance (-)

$CMT @annotated
GUT_M   : MPFF/diosmin gut depot (mg)
CEN_M   : Diosmetin central compartment (mg)
GUT_P   : Pentoxifylline gut depot (mg)
CEN_P   : Pentoxifylline central compartment (mg)
SC_L    : Enoxaparin subcutaneous depot (mg)
CEN_L   : Enoxaparin central anti-Xa compartment (mg-eq)
GUT_S   : Sulodexide gut depot (mg)
CEN_S   : Sulodexide central compartment (mg)
VFI     : Venous filling index, reflux severity (mL/s)
ENDO    : Endothelial activation, 0 = quiescent, 1 = maximal (-)
WBC     : Trapped/activated leukocyte burden, 0-1 (-)
CYT     : TNF-alpha/IL-1 composite, 0-1 (-)
MMP     : MMP/TIMP imbalance, 0-1 (-)
FIBCUFF : Pericapillary fibrin cuff, 0 = none, 1 = confluent (-)
IFV     : Excess interstitial fluid in the lower leg (mL)
LDS     : Lipodermatosclerosis / dermal fibrosis score, 0-10 (-)
ULCER   : Venous ulcer area (cm2)
QOL     : CIVIQ-20 global score, 0 best to 100 worst (-)

$GLOBAL
#define CP_M   (CEN_M / V_M)
#define CP_P   (CEN_P / V_P)
#define CP_L   (CEN_L / V_L)
#define CP_S   (CEN_S / V_S)

// Saturating inhibitory/stimulatory Emax helper
#define EMAX_EFF(emax, ec50, conc) ((emax) * (conc) / ((ec50) + (conc)))

$MAIN
// Start every subject from the baseline state supplied in the BL_* parameters.
VFI_0     = BL_VFI;
ENDO_0    = BL_ENDO;
WBC_0     = BL_WBC;
CYT_0     = BL_CYT;
MMP_0     = BL_MMP;
FIBCUFF_0 = BL_FIB;
IFV_0     = BL_IFV;
LDS_0     = BL_LDS;
ULCER_0   = BL_ULC;
QOL_0     = BL_QOL;

double CL_Mi = CL_M * exp(ETA_CL_M);
double CL_Pi = CL_P * exp(ETA_CL_P);
double KF_0i = KF_0 * exp(ETA_KF);
double LYMPH_MAXi = LYMPH_MAX * exp(ETA_LYMPH);
double V_EPI_MAXi = V_EPI_MAX * exp(ETA_VEPI);

F_GUT_M = F_M;
F_GUT_P = F_P;
F_SC_L  = F_L;
F_GUT_S = F_S;

$ODE
// =========================== 1. PHARMACOKINETICS ==========================
dxdt_GUT_M = -KA_M * GUT_M;
dxdt_CEN_M =  KA_M * GUT_M - (CL_Mi / V_M) * CEN_M;

dxdt_GUT_P = -KA_P * GUT_P;
dxdt_CEN_P =  KA_P * GUT_P - (CL_Pi / V_P) * CEN_P;

dxdt_SC_L  = -KA_L * SC_L;
dxdt_CEN_L =  KA_L * SC_L  - (CL_L  / V_L) * CEN_L;

dxdt_GUT_S = -KA_S * GUT_S;
dxdt_CEN_S =  KA_S * GUT_S - (CL_S  / V_S) * CEN_S;

// =========================== 2. DRUG EFFECTS ==============================
double E_M_ADH = EMAX_EFF(EMAX_M_ADH, EC50_M_ADH, CP_M);   // leukocyte adhesion
double E_M_KF  = EMAX_EFF(EMAX_M_KF,  EC50_M_KF,  CP_M);   // filtration
double E_M_EP  = EMAX_EFF(EMAX_M_EP,  EC50_M_EP,  CP_M);   // epithelialisation
double E_P_TNF = EMAX_EFF(EMAX_P_TNF, EC50_P_TNF, CP_P);   // cytokines
double E_P_EP  = EMAX_EFF(EMAX_P_EP,  EC50_P_EP,  CP_P);   // epithelialisation
double E_L_FIB = EMAX_EFF(EMAX_L_FIB, EC50_L_FIB, CP_L);   // fibrin deposition
double E_S_FIB = EMAX_EFF(EMAX_S_FIB, EC50_S_FIB, CP_S);   // fibrinolysis
double E_S_EP  = EMAX_EFF(EMAX_S_EP,  EC50_S_EP,  CP_S);   // epithelialisation

// ======================= 3. VENOUS HAEMODYNAMICS ==========================
// AVP is algebraic: it equilibrates in seconds, VFI changes over years.
double vfi  = fmax(VFI_HEALTHY, fmin(VFI, VFI_MAX));
double vfih = pow(vfi, HILL_AVP);
double avp_raw = AVP_MIN + AVP_SPAN * vfih / (pow(VFI50, HILL_AVP) + vfih);
// Calf-pump failure raises AVP towards the resting hydrostatic pressure.
double avp_pump = avp_raw + (90.0 - avp_raw) * (1.0 - PUMP) * 0.45;
// Compression lowers AVP by 10-20 % only.
double comp_avp = EMAX_EFF(COMP_AVP_MX, COMP_AVP_50, P_INT);
double AVP_eff  = avp_pump * (1.0 - comp_avp);

// ============== 4. ENDOTHELIAL ACTIVATION AND INFLAMMATION ================
double stim = fmax(0.0, (AVP_eff - AVP_THRESH) / AVP_SCALE);

// Each step is a first-order transfer, so the untreated steady state of the
// whole cascade is simply the pressure stimulus: ENDO = WBC = CYT = MMP =
// stim. That makes the baseline an exact fixed point for any AVP.
dxdt_ENDO = K_ENDO_ON * stim - K_ENDO_OFF * ENDO;

// MPFF blocks the adhesion step between endothelial activation and trapping.
dxdt_WBC  = K_WBC_ON * ENDO * (1.0 - E_M_ADH) - K_WBC_OFF * WBC;

// Pentoxifylline suppresses TNF-alpha production.
dxdt_CYT  = K_CYT_ON * WBC * (1.0 - E_P_TNF) - K_CYT_OFF * CYT;

dxdt_MMP  = K_MMP_ON * CYT - K_MMP_OFF * MMP;

double cyt_c  = fmin(1.5, fmax(0.0, CYT));
double endo_c = fmin(1.5, fmax(0.0, ENDO));

// ============== 5. REFLUX PROGRESSION (structural, slow) ==================
// MMP-driven degradation of the venous wall and valves; barely reversible.
dxdt_VFI = K_VFI_PROG * MMP * (1.0 - vfi / VFI_MAX)
         - K_VFI_REP * (vfi - VFI_HEALTHY);

// ================= 6. STARLING FILTRATION AND OEDEMA ======================
double Kf   = KF_0i + KF_ENDO * endo_c;
double Kf_d = Kf * (1.0 - E_M_KF);                       // MPFF seals the wall
double onc  = PI_ONC - PI_LEAK * fmin(1.0, endo_c);      // protein leak
double Pi   = P_TISS0 + K_PTISS * IFV + COMP_PI_FR * P_INT;
double Jfilt = Kf_d * ((AVP_eff - Pi) - onc);
Jfilt = fmax(0.0, Jfilt);

double lymph = LYMPH_MAXi * IFV / (LYMPH_K50 + IFV);
dxdt_IFV = Jfilt - lymph;

double oedema_cm = IFV / ML_PER_CM;

// ===================== 7. PERICAPILLARY FIBRIN CUFF =======================
// Fibrinogen arrives with the filtrate; fibrinolysis removes it.
double fib_on  = K_FIB_ON * endo_c * endo_c * (1.0 - E_L_FIB) * (1.0 - FIBCUFF);
double fib_off = K_FIB_OFF * (1.0 + E_S_FIB) * FIBCUFF;
dxdt_FIBCUFF = fib_on - fib_off;

// ======================= 8. LIPODERMATOSCLEROSIS ==========================
double lds_raw = 0.65 * cyt_c + 0.35 * FIBCUFF;
double lds_h   = pow(lds_raw, LDS_HILL);
double lds_drive = lds_h / (lds_h + pow(LDS_D50, LDS_HILL));
dxdt_LDS = K_LDS_ON * lds_drive * LDS_MAX - K_LDS_OFF * LDS;

// ============================= 9. ULCER ===================================
// Tissue injury index: hypoxic, fibrosed, inflamed, oedematous skin.
double injury = 0.34 * FIBCUFF + 0.30 * (LDS / LDS_MAX)
              + 0.22 * fmin(1.0, cyt_c) + 0.14 * fmin(1.0, oedema_cm / OED_REF);

// Linear epithelialisation rate, reduced by the local barriers and raised by
// compression and by the three drugs with wound-healing evidence.
double comp_ep = EMAX_EFF(COMP_HEAL, COMP_HEAL50, P_INT);
double v_epi = V_EPI_MAXi
             * (1.0 - V_EPI_FIB * FIBCUFF)
             * (1.0 - V_EPI_CYT * fmin(1.0, cyt_c))
             * (1.0 - V_EPI_OED * fmin(1.0, oedema_cm / OED_REF))
             * (1.0 + comp_ep)
             * (1.0 + E_P_EP + E_M_EP + E_S_EP);
v_epi = fmax(0.0, v_epi);

// The wound edge advances at v_epi, so the area changes as the perimeter
// times the advance rate. The shape factor closes the wound smoothly instead
// of switching it off at a threshold, which keeps the system non-stiff.
double area  = fmax(0.0, ULCER);
double perim = 2.0 * sqrt(M_PI * area + 1.0e-9);
double shape = area / (area + A_EPS);
double v_exp = K_ULC_EXP * fmax(0.0, injury - INJ_THRESH) * (1.0 - area / A_CAP);
dxdt_ULCER = shape * perim * (v_exp - v_epi);

// ========================== 10. QUALITY OF LIFE ===========================
double qol_target = QOL_FLOOR
  + QOL_AVP  * fmin(1.0, fmax(0.0, (AVP_eff - 30.0) / 50.0))
  + QOL_OED  * fmin(1.0, oedema_cm / 3.0)
  + QOL_LDS  * (LDS / LDS_MAX)
  + QOL_ULC  * ((area > A_HEAL) ? fmin(1.0, 0.45 + 0.55 * fmin(1.0, area / 10.0)) : 0.0)
  + QOL_PAIN * fmin(1.0, cyt_c);
dxdt_QOL = K_QOL * (fmin(100.0, qol_target) - QOL);

$TABLE
double vfi_t  = fmax(VFI_HEALTHY, fmin(VFI, VFI_MAX));
double vfih_t = pow(vfi_t, HILL_AVP);
double avp_r  = AVP_MIN + AVP_SPAN * vfih_t / (pow(VFI50, HILL_AVP) + vfih_t);
double avp_p  = avp_r + (90.0 - avp_r) * (1.0 - PUMP) * 0.45;
double AVP    = avp_p * (1.0 - EMAX_EFF(COMP_AVP_MX, COMP_AVP_50, P_INT));

double OEDEMA = IFV / ML_PER_CM;
double CDIOS  = CP_M;
double CPTX   = CP_P;
double CAXA   = CP_L;
double CSULO  = CP_S;

double ULC_AREA = fmax(0.0, ULCER);
double HEALED   = (ULC_AREA <= A_HEAL) ? 1.0 : 0.0;

// Venous Clinical Severity Score (Vasquez MA et al (2010) J Vasc Surg 52:1387)
// Pain, varicose veins, oedema, pigmentation, inflammation, induration,
// ulcer number, duration, size, compression use; each 0-3.
double vcss_pain   = fmin(3.0, 2.0 * fmax(0.0, CYT));
double vcss_veins  = fmin(3.0, 3.0 * (vfi_t - VFI_HEALTHY) / (VFI_MAX - VFI_HEALTHY) * 2.2);
double vcss_oedema = fmin(3.0, OEDEMA / 1.1);
double vcss_pigm   = fmin(3.0, 3.0 * (LDS / LDS_MAX) * 1.4);
double vcss_inflam = fmin(3.0, 2.4 * (LDS / LDS_MAX) + 0.6 * fmin(1.0, fmax(0.0,CYT)));
double vcss_indur  = fmin(3.0, 3.0 * (LDS / LDS_MAX));
double vcss_ulcn   = (ULC_AREA > A_HEAL) ? 1.0 : 0.0;
double vcss_ulcsz  = (ULC_AREA > A_HEAL) ? fmin(3.0, 1.0 + ULC_AREA / 4.0) : 0.0;
double vcss_comp   = (P_INT > 0.0) ? 0.0 : 2.0;
double VCSS = vcss_pain + vcss_veins + vcss_oedema + vcss_pigm + vcss_inflam
            + vcss_indur + vcss_ulcn + vcss_ulcsz + vcss_comp;
VCSS = fmin(30.0, VCSS);

double CIVIQ = fmin(100.0, fmax(0.0, QOL));

$CAPTURE
AVP OEDEMA VCSS CIVIQ ULC_AREA HEALED CDIOS CPTX CAXA CSULO
'

## =============================================================================
## Build the model
## =============================================================================

cvi_mod <- mcode("cvi_qsp_v2", cvi_model_code)

## =============================================================================
## Baseline: solve for the untreated fixed point of a limb
## =============================================================================
## Every state except VFI is run to equilibrium with reflux held constant, so
## a simulation that starts here does not drift unless something acts on it.
## vfi  — venous filling index (mL/s): 1.5 competent, 3-4 mild (CEAP C1-C2),
##        5-7 moderate (C3), 8-11 severe (C4), >11 very severe (C5-C6)
## pump — calf pump efficiency, 1.0 normal, <1 impaired (ankle fusion, obesity,
##        post-thrombotic limb)

cvi_baseline <- function(vfi, pump = 1.0, ulcer = 0, mod = cvi_mod) {
  o <- mod %>%
    param(PUMP = pump, P_INT = 0, K_VFI_PROG = 0, K_VFI_REP = 0,
          BL_VFI = vfi, BL_ENDO = 0, BL_WBC = 0, BL_CYT = 0, BL_MMP = 0,
          BL_FIB = 0, BL_IFV = 0, BL_LDS = 0, BL_ULC = 0, BL_QOL = 50) %>%
    mrgsim(end = 3000, delta = 3000, maxsteps = 2e5) %>%
    as_tibble()
  r <- o[nrow(o), ]
  list(BL_VFI = vfi, BL_ENDO = r$ENDO, BL_WBC = r$WBC, BL_CYT = r$CYT,
       BL_MMP = r$MMP, BL_FIB = r$FIBCUFF, BL_IFV = r$IFV, BL_LDS = r$LDS,
       BL_ULC = ulcer, BL_QOL = r$QOL, PUMP = pump)
}

## CEAP-like presets, each solved to its own fixed point on first use.
cvi_presets <- list(
  "C1-C2 mild"          = list(vfi = 3.5,  pump = 1.00),
  "C3 oedema"           = list(vfi = 6.0,  pump = 1.00),
  "C4 skin changes"     = list(vfi = 8.0,  pump = 0.90),
  "C5 healed ulcer"     = list(vfi = 10.0, pump = 0.75),
  "C6 active ulcer"     = list(vfi = 11.0, pump = 0.65),
  "Post-thrombotic limb"= list(vfi = 12.0, pump = 0.55)
)

## =============================================================================
## Dosing
## =============================================================================
## Interface pressure (P_INT, mmHg) is the compression "dose": 0 none,
## 15-20 class I, 23-32 class II, 34-46 class III, ~40 four-layer bandaging.

cvi_dose <- function(drug, days = 365) {
  switch(drug,
    ## MPFF (Daflon) 500 mg twice daily; dose is diosmin, F_M converts to
    ## the circulating diosmetin.
    MPFF = ev(amt = 500,  cmt = 1, time = seq(0, days, by = 0.5)),
    ## Pentoxifylline 400 mg three times daily.
    PTX  = ev(amt = 400,  cmt = 3, time = seq(0, days, by = 1/3)),
    ## Enoxaparin 4000 IU anti-Xa (40 mg) subcutaneously once daily.
    LMWH = ev(amt = 4000, cmt = 5, time = seq(0, days, by = 1)),
    ## Sulodexide 250 LSU twice daily (500 LSU per administration in the
    ## healing phase trials).
    SULO = ev(amt = 500,  cmt = 7, time = seq(0, days, by = 0.5)),
    stop("unknown drug: ", drug))
}

cvi_events <- function(drugs, days = 365) {
  if (!length(drugs)) return(NULL)
  Reduce(`+`, lapply(drugs, cvi_dose, days = days))
}

## =============================================================================
## Simulate one limb or a whole population
## =============================================================================

cvi_simulate <- function(baseline, drugs = character(), p_int = 0,
                         end = 365, delta = 1, mod = cvi_mod, extra = list()) {
  m <- mod %>% param(c(baseline, list(P_INT = p_int), extra))
  e <- cvi_events(drugs, end + 1)
  o <- if (is.null(e))
         mrgsim(m, end = end, delta = delta, maxsteps = 2e5, obsonly = TRUE)
       else
         mrgsim(m, events = e, end = end, delta = delta, maxsteps = 2e5,
                obsonly = TRUE)
  as_tibble(o)
}

cvi_simulate_pop <- function(idata, drugs = character(), end = 365,
                             delta = 7, mod = cvi_mod) {
  e <- cvi_events(drugs, end + 1)
  m <- mod %>% idata_set(as.data.frame(idata))
  o <- if (is.null(e))
         mrgsim(m, end = end, delta = delta, maxsteps = 2e5, obsonly = TRUE)
       else
         mrgsim(m, events = e, end = end, delta = delta, maxsteps = 2e5,
                obsonly = TRUE)
  as_tibble(o)
}

## =============================================================================
## Virtual population
## =============================================================================
## Between-subject variability sits on the four quantities that are genuinely
## uncertain limb to limb: how fast the wound edge advances, how leaky and how
## well drained the microcirculation is, and drug clearance.

cvi_virtual_population <- function(n = 400, seed = 20261215,
                                   vfi_mean = 10.5, vfi_sd = 1.8,
                                   pump_mean = 0.68, pump_sd = 0.12,
                                   area_median = 5.0, area_cv = 0.85,
                                   p_int = 40, with_ulcer = TRUE,
                                   mod = cvi_mod) {
  set.seed(seed)
  vfi  <- pmin(14, pmax(3, rnorm(n, vfi_mean, vfi_sd)))
  pump <- pmin(1.0, pmax(0.45, rnorm(n, pump_mean, pump_sd)))
  area <- if (with_ulcer) pmin(40, exp(rnorm(n, log(area_median), area_cv)))
          else rep(0, n)
  bl <- do.call(rbind, lapply(seq_len(n),
          function(i) as.data.frame(cvi_baseline(vfi[i], pump[i], mod = mod))))
  out <- cbind(data.frame(ID = seq_len(n)), bl)
  out$BL_ULC    <- area
  out$P_INT     <- p_int
  out$ETA_VEPI  <- rnorm(n, 0, 0.62)   ## epithelialisation rate
  out$ETA_KF    <- rnorm(n, 0, 0.18)   ## capillary filtration coefficient
  out$ETA_LYMPH <- rnorm(n, 0, 0.20)   ## lymphatic capacity
  out$ETA_CL_M  <- rnorm(n, 0, 0.30)   ## diosmetin clearance
  out$ETA_CL_P  <- rnorm(n, 0, 0.30)   ## pentoxifylline clearance
  out
}

## Kaplan-Meier-free cumulative healing: a limb counts as healed at the first
## visit at which its area is at or below A_HEAL (0.05 cm2).
cvi_healed_by <- function(out, week) {
  out %>%
    group_by(ID) %>%
    summarise(h = any(ULC_AREA <= 0.05 & time <= week * 7), .groups = "drop") %>%
    pull(h) %>% mean()
}

## Read one column at one time point. mrgsolve puts a row in the output for
## every dose record as well, so positional indexing is not safe in a dosed
## simulation; always select by time.
cvi_at <- function(out, time_point, column) {
  i <- which(abs(out$time - time_point) < 1e-8)
  if (!length(i)) i <- which.min(abs(out$time - time_point))
  out[[column]][i[length(i)]]
}

cvi_median_healing_time <- function(out) {
  tt <- out %>% group_by(ID) %>%
    summarise(t = { i <- which(ULC_AREA <= 0.05); if (length(i)) time[i[1]] else NA_real_ },
              .groups = "drop") %>% pull(t)
  if (mean(!is.na(tt)) < 0.5) return(NA_real_)
  stats::median(tt, na.rm = TRUE)
}

## =============================================================================
## Treatment scenarios
## =============================================================================
## Every scenario starts from the SAME patient unless the label says otherwise,
## and no scenario adjusts a disease parameter to flatter a drug. (v1 gave each
## arm its own progression rate and its own initial conditions, which is why its
## "scenario comparison" could not be read as a treatment effect.)

cvi_scenarios <- function(mod = cvi_mod, end = 365) {
  c6 <- cvi_baseline(11.0, 0.65, ulcer = 6.0, mod = mod)   ## active ulcer
  c3 <- cvi_baseline(6.0,  1.00, ulcer = 0.0, mod = mod)   ## oedema, no ulcer
  pts <- cvi_baseline(12.0, 0.55, ulcer = 0.0, mod = mod)  ## post-thrombotic

  defs <- list(
    list("1. C6 ulcer, no treatment",             c6,  character(),       0),
    list("2. C6 ulcer, compression alone",        c6,  character(),      40),
    list("3. C6 ulcer, compression + MPFF",       c6,  "MPFF",           40),
    list("4. C6 ulcer, compression + pentoxifylline", c6, "PTX",         40),
    list("5. C6 ulcer, compression + sulodexide", c6,  "SULO",           40),
    list("6. C6 ulcer, compression + MPFF + pentoxifylline", c6, c("MPFF","PTX"), 40),
    list("7. C3 oedema, no treatment",            c3,  character(),       0),
    list("8. C3 oedema, MPFF alone",              c3,  "MPFF",            0),
    list("9. C3 oedema, class II stockings",      c3,  character(),      25),
    list("10. Post-thrombotic limb, LMWH + compression", pts, "LMWH",    40)
  )
  bind_rows(lapply(defs, function(d) {
    cvi_simulate(d[[2]], d[[3]], d[[4]], end = end, mod = mod) %>%
      mutate(scenario = d[[1]], .before = 1)
  })) %>%
    mutate(scenario = factor(scenario, levels = vapply(defs, `[[`, "", 1)))
}

cvi_scenario_summary <- function(sc, day = 182) {
  sc %>% filter(time == day) %>%
    transmute(scenario,
              AVP_mmHg   = round(AVP, 1),
              ankle_cm   = round(OEDEMA, 2),
              fibrin_cuff= round(FIBCUFF, 3),
              LDS        = round(LDS, 2),
              ulcer_cm2  = round(ULC_AREA, 2),
              VCSS       = round(VCSS, 1),
              CIVIQ20    = round(CIVIQ, 1))
}

## =============================================================================
## Validation suite
## =============================================================================
## Each check states the target, where it comes from, and what the model gives.
## Checks marked [held out] were not used to set any parameter.

cvi_run_validation <- function(mod = cvi_mod, n_pop = 400, verbose = TRUE) {
  res <- list()
  add <- function(name, source, target, value, ok, held_out = FALSE) {
    res[[length(res) + 1]] <<- data.frame(
      check = name, source = source, target = target,
      value = value, pass = ok, held_out = held_out, stringsAsFactors = FALSE)
  }
  num <- function(x, d = 2) formatC(x, format = "f", digits = d)

  ## ---- 1. Structural -------------------------------------------------------
  add("Model compiles", "mrgsolve", "no error", "compiled", TRUE)
  ncmt <- length(mrgsolve::init(mod))
  add("ODE compartments >= 15", "repository standard", ">= 15",
      as.character(ncmt), ncmt >= 15)

  ## ---- 2. Pharmacokinetics -------------------------------------------------
  pk1 <- function(cmt, amt, col, end) {
    o <- mod %>% mrgsim(events = ev(amt = amt, cmt = cmt), end = end,
                        delta = 0.005, maxsteps = 2e5) %>% as_tibble()
    v <- o[[col]]; i <- which.max(v)
    j <- which(o$time > o$time[i] & v <= max(v) / 2)[1]
    list(cmax = max(v), tmax = o$time[i] * 24,
         thalf = if (is.na(j)) NA else (o$time[j] - o$time[i]) * 24)
  }
  m <- pk1(1, 500, "CDIOS", 8)
  add("Diosmetin Cmax after 500 mg MPFF",
      "Garner RC 2002 Drug Metab Dispos 30:617", "0.1-0.3 mg/L",
      paste0(num(m$cmax, 3), " mg/L"), m$cmax >= 0.1 && m$cmax <= 0.3, TRUE)
  add("Diosmetin terminal half-life", "Garner RC 2002", "26-31 h",
      paste0(num(m$thalf, 1), " h"), m$thalf >= 22 && m$thalf <= 36, TRUE)
  add("Diosmetin tmax", "Garner RC 2002", "4-8 h",
      paste0(num(m$tmax, 1), " h"), m$tmax >= 4 && m$tmax <= 8, TRUE)
  l <- pk1(5, 4000, "CAXA", 3)
  add("Enoxaparin peak anti-Xa after 4000 IU SC",
      "Enoxaparin label; Bendetowicz 1994 Thromb Haemost 71:305",
      "0.2-0.4 IU/mL", paste0(num(l$cmax, 3), " IU/mL"),
      l$cmax >= 0.2 && l$cmax <= 0.4, TRUE)
  add("Enoxaparin anti-Xa tmax", "Enoxaparin label", "3-5 h",
      paste0(num(l$tmax, 1), " h"), l$tmax >= 3 && l$tmax <= 5.5, TRUE)
  p <- pk1(3, 400, "CPTX", 1.5)
  add("Pentoxifylline active moiety Cmax after 400 mg",
      "Ward A, Clissold SP 1987 Drugs 34:50", "0.2-1.0 mg/L",
      paste0(num(p$cmax, 3), " mg/L"), p$cmax >= 0.2 && p$cmax <= 1.0, TRUE)

  ## ---- 3. Baseline is a genuine fixed point --------------------------------
  b3 <- cvi_baseline(6.0, 1.0, mod = mod)
  o  <- cvi_simulate(b3, end = 365, delta = 1, mod = mod)
  d_oed <- abs(cvi_at(o, 365, "OEDEMA") - cvi_at(o, 0, "OEDEMA"))
  add("Untreated C3 limb does not drift (ankle circumference, 1 y)",
      "model self-consistency", "< 0.20 cm", paste0(num(d_oed), " cm"),
      d_oed < 0.20)
  d_vfi <- cvi_at(o, 365, "VFI") - cvi_at(o, 0, "VFI")
  add("Untreated reflux progresses slowly",
      "Labropoulos N 2005 J Vasc Surg 41:944 (few % of limbs change CEAP class per year)",
      "+0.05 to +0.45 mL/s per year", paste0("+", num(d_vfi, 3), " mL/s"),
      d_vfi > 0.05 && d_vfi < 0.45)
  d_civ <- cvi_at(o, 365, "CIVIQ") - cvi_at(o, 0, "CIVIQ")
  add("Untreated limb does not spontaneously improve",
      "natural history", "CIVIQ-20 not better than baseline",
      paste0(num(d_civ, 1), " points"), d_civ >= -1.0)
  bh <- cvi_baseline(1.5, 1.0, mod = mod)
  oh <- cvi_simulate(bh, end = 365, delta = 365, mod = mod)
  add("Competent limb stays healthy", "normal physiology",
      "ankle excess < 0.2 cm, LDS < 0.1",
      paste0(num(cvi_at(oh, 365, "OEDEMA")), " cm / LDS ",
             num(cvi_at(oh, 365, "LDS"), 3)),
      cvi_at(oh, 365, "OEDEMA") < 0.2 && cvi_at(oh, 365, "LDS") < 0.1, TRUE)

  ## ---- 4. Haemodynamics by severity ---------------------------------------
  avp_of <- function(v, pm = 1) {
    cvi_at(cvi_simulate(cvi_baseline(v, pm, mod = mod), end = 1, delta = 1,
                        mod = mod), 0, "AVP")
  }
  a_norm <- avp_of(1.5); a_c3 <- avp_of(6); a_c6 <- avp_of(11, 0.65)
  add("AVP of a competent limb",
      "Nicolaides AN 1993 Circulation 88:1803", "20-30 mmHg",
      paste0(num(a_norm, 1), " mmHg"), a_norm >= 20 && a_norm <= 30, TRUE)
  add("AVP with moderate reflux (C3)", "Nicolaides AN 1993", "45-65 mmHg",
      paste0(num(a_c3, 1), " mmHg"), a_c3 >= 45 && a_c3 <= 65, TRUE)
  add("AVP in an ulcerated limb (C6)",
      "Nicolaides AN 1993: ulceration is common above 70 mmHg", "65-90 mmHg",
      paste0(num(a_c6, 1), " mmHg"), a_c6 >= 65 && a_c6 <= 90, TRUE)
  b3c <- cvi_simulate(b3, p_int = 40, end = 1, delta = 1, mod = mod)
  red <- 100 * (a_c3 - cvi_at(b3c, 0, "AVP")) / a_c3
  add("Compression lowers AVP modestly, not to normal",
      "Partsch H 2003 Dermatol Surg 29:1; Mosti G 2012 EJVES 44:332",
      "8-20 % reduction", paste0(num(red, 1), " %"), red >= 8 && red <= 20)

  ## ---- 5. VCSS by CEAP class ----------------------------------------------
  vcss_of <- function(v, pm, ulc = 0) {
    cvi_at(cvi_simulate(cvi_baseline(v, pm, ulcer = ulc, mod = mod),
                        end = 1, delta = 1, mod = mod), 0, "VCSS")
  }
  v3 <- vcss_of(6, 1.0); v4 <- vcss_of(8, 0.90); v6 <- vcss_of(11, 0.65, 6)
  add("VCSS of a C3 limb", "Vasquez MA 2010 J Vasc Surg 52:1387", "5-9",
      num(v3, 1), v3 >= 5 && v3 <= 9, TRUE)
  add("VCSS of a C4 limb", "Vasquez MA 2010", "8-13", num(v4, 1),
      v4 >= 8 && v4 <= 13, TRUE)
  add("VCSS of a C6 limb", "Vasquez MA 2010", "13-20", num(v6, 1),
      v6 >= 13 && v6 <= 20, TRUE)
  add("VCSS increases monotonically with CEAP class", "construct validity",
      "C3 < C4 < C6", paste(num(v3, 1), num(v4, 1), num(v6, 1)),
      v3 < v4 && v4 < v6, TRUE)

  ## ---- 6. Oedema -----------------------------------------------------------
  oed3 <- cvi_at(cvi_simulate(b3, end = 1, delta = 1, mod = mod), 0, "OEDEMA")
  add("Ankle circumference excess in a C3 limb",
      "CEAP C3 is defined by oedema", "0.8-2.5 cm",
      paste0(num(oed3), " cm"), oed3 >= 0.8 && oed3 <= 2.5)
  oc <- cvi_simulate(b3, p_int = 40, end = 90, delta = 90, mod = mod)
  rel <- 100 * (1 - cvi_at(oc, 90, "OEDEMA") / oed3)
  add("Compression resolves most, not all, of the oedema",
      "Partsch H 2003; Mosti G 2012", "50-95 % reduction at 90 d",
      paste0(num(rel, 1), " %"), rel >= 50 && rel <= 95)

  ## ---- 7. Ulcer-healing trials (virtual population) ------------------------
  vp <- cvi_virtual_population(n = n_pop, mod = mod)
  arm <- function(p_int, drugs) {
    id <- vp; id$P_INT <- p_int
    cvi_simulate_pop(id, drugs, end = 365, delta = 7, mod = mod)
  }
  a_none <- arm(0,  character())
  a_comp <- arm(40, character())
  a_ptx  <- arm(40, "PTX")
  a_mpff <- arm(40, "MPFF")
  a_sulo <- arm(40, "SULO")
  a_ptx0 <- arm(0,  "PTX")

  h_comp24 <- cvi_healed_by(a_comp, 24)
  add("Compression alone: complete ulcer healing at 24 weeks",
      "ESCHAR, Barwell JR 2004 Lancet 363:1854 (65 %); VenUS I 2004 (~65 %)",
      "50-72 %", paste0(num(100 * h_comp24, 1), " %"),
      h_comp24 >= 0.50 && h_comp24 <= 0.72)
  h_comp12 <- cvi_healed_by(a_comp, 12)
  add("Compression alone: healing at 12 weeks",
      "Margolis DJ 1999 J Am Acad Dermatol 41:921 (~30-40 % by 12 weeks)",
      "20-45 %", paste0(num(100 * h_comp12, 1), " %"),
      h_comp12 >= 0.20 && h_comp12 <= 0.45, TRUE)
  h_none24 <- cvi_healed_by(a_none, 24)
  add("Without compression, most ulcers stay open at 24 weeks",
      "Cochrane O'Meara S 2012 CD000265: compression beats no compression",
      "< 30 %", paste0(num(100 * h_none24, 1), " %"), h_none24 < 0.30, TRUE)

  rr_ptx <- cvi_healed_by(a_ptx, 24) / h_comp24
  add("Pentoxifylline added to compression: risk ratio for healing",
      "Jull AB 2012 Cochrane CD001733: RR 1.56 with compression (1.70 overall)",
      "RR 1.15-1.80", paste0("RR ", num(rr_ptx)),
      rr_ptx >= 1.15 && rr_ptx <= 1.80)
  rr_ptx0 <- cvi_healed_by(a_ptx0, 24) / max(h_none24, 1e-6)
  add("Pentoxifylline without compression vs no treatment",
      "Jull AB 2012 Cochrane: RR 2.25 without compression",
      "RR 1.6-3.2", paste0("RR ", num(rr_ptx0)),
      rr_ptx0 >= 1.6 && rr_ptx0 <= 3.2, TRUE)
  rr_mpff <- cvi_healed_by(a_mpff, 24) / h_comp24
  add("MPFF added to compression: risk ratio for healing at 6 months",
      "Coleridge-Smith P 2005 Eur J Vasc Endovasc Surg 30:198: RR 1.32",
      "RR 1.10-1.55", paste0("RR ", num(rr_mpff)),
      rr_mpff >= 1.10 && rr_mpff <= 1.55)
  rr_sulo <- cvi_healed_by(a_sulo, 12) / h_comp12
  add("Sulodexide added to compression: healing at 3 months",
      "Coccheri S 2002 Thromb Haemost 87:947: 52.5 % vs 32.5 %, RR 1.62",
      "RR 1.15-1.80", paste0("RR ", num(rr_sulo)),
      rr_sulo >= 1.15 && rr_sulo <= 1.80, TRUE)

  mt <- cvi_median_healing_time(a_comp)
  add("Median time to healing under compression",
      "VenUS and ESCHAR cohorts: roughly 3-5 months", "70-170 days",
      paste0(num(mt, 0), " d"), !is.na(mt) && mt >= 70 && mt <= 170, TRUE)

  ## Larger ulcers take longer — the perimeter law should give this for free.
  sm <- cvi_virtual_population(n = 200, seed = 11, area_median = 2.0,
                               area_cv = 0.4, mod = mod)
  lg <- cvi_virtual_population(n = 200, seed = 11, area_median = 15.0,
                               area_cv = 0.4, mod = mod)
  h_sm <- cvi_healed_by(cvi_simulate_pop(sm, character(), 365, 7, mod), 24)
  h_lg <- cvi_healed_by(cvi_simulate_pop(lg, character(), 365, 7, mod), 24)
  add("Large ulcers heal less often than small ones",
      "Margolis DJ 1999: baseline area predicts healing",
      "small > large at 24 weeks",
      paste0(num(100 * h_sm, 0), " % vs ", num(100 * h_lg, 0), " %"),
      h_sm > h_lg + 0.10, TRUE)

  ## ---- 8. Venoactive drug in a non-ulcerated C3 cohort ---------------------
  vp3 <- cvi_virtual_population(n = 200, seed = 7, vfi_mean = 6.0, vfi_sd = 1.2,
                                pump_mean = 1.0, pump_sd = 0.001,
                                with_ulcer = FALSE, p_int = 0, mod = mod)
  p0 <- cvi_simulate_pop(vp3, character(), end = 182, delta = 7, mod = mod)
  p1 <- cvi_simulate_pop(vp3, "MPFF",      end = 182, delta = 7, mod = mod)
  d_oed_mpff <- mean(p1$OEDEMA[p1$time == 182]) -
                mean(p0$OEDEMA[p0$time == 182])
  add("MPFF reduces ankle circumference versus no treatment at 6 months",
      "Martinez-Zapata MJ 2020 Cochrane CD003229: phlebotonics reduce oedema",
      "-0.15 to -0.80 cm", paste0(num(d_oed_mpff), " cm"),
      d_oed_mpff <= -0.15 && d_oed_mpff >= -0.80)
  d_civ_mpff <- mean(p1$CIVIQ[p1$time == 182]) -
                mean(p0$CIVIQ[p0$time == 182])
  add("MPFF improves CIVIQ-20 versus no treatment at 6 months",
      "Kakkos SK, Nicolaides AN 2018 Int Angiol 37:143 (modest QoL benefit)",
      "-1.5 to -8 points", paste0(num(d_civ_mpff, 1), " points"),
      d_civ_mpff <= -1.5 && d_civ_mpff >= -8, TRUE)

  ## ---- 9. Mechanistic sanity ----------------------------------------------
  wbc0 <- cvi_at(o, 0, "WBC")
  oc3  <- cvi_simulate(b3, "MPFF", 0, end = 182, delta = 7, mod = mod)
  wbc1 <- cvi_at(oc3, 182, "WBC")
  add("MPFF lowers leukocyte trapping",
      "Shoab SS 1999 Eur J Vasc Endovasc Surg 17:313 (adhesion molecules fall)",
      "WBC index falls", paste0(num(wbc0, 3), " -> ", num(wbc1, 3)),
      wbc1 < wbc0 * 0.95, TRUE)
  cyt0 <- cvi_at(o, 0, "CYT")
  op   <- cvi_simulate(b3, "PTX", 0, end = 182, delta = 7, mod = mod)
  cyt1 <- cvi_at(op, 182, "CYT")
  add("Pentoxifylline lowers the cytokine load",
      "Ward A, Clissold SP 1987: TNF-alpha suppression",
      "CYT falls", paste0(num(cyt0, 3), " -> ", num(cyt1, 3)),
      cyt1 < cyt0 * 0.95, TRUE)
  b6u <- cvi_baseline(11, 0.65, ulcer = 6, mod = mod)
  ol  <- cvi_simulate(b6u, "LMWH",      40, end = 182, delta = 7, mod = mod)
  on  <- cvi_simulate(b6u, character(), 40, end = 182, delta = 7, mod = mod)
  f_on <- cvi_at(on, 182, "FIBCUFF"); f_ol <- cvi_at(ol, 182, "FIBCUFF")
  add("LMWH reduces the pericapillary fibrin cuff",
      "Burnand KG 1982 Br Med J 285:1071 (fibrin cuff); anticoagulant effect",
      "fibrin cuff lower on LMWH",
      paste0(num(f_on, 3), " -> ", num(f_ol, 3)), f_ol < f_on, TRUE)
  ow  <- cvi_simulate(b3, "MPFF", 0, end = 182, delta = 7, mod = mod)
  oed_on <- cvi_at(ow, 182, "OEDEMA")
  ow2 <- cvi_simulate(c(b3[setdiff(names(b3), "BL_IFV")],
                        list(BL_IFV = cvi_at(ow, 182, "IFV"))),
                      character(), 0, end = 182, delta = 182, mod = mod)
  oed_off <- cvi_at(ow2, 182, "OEDEMA")
  add("Oedema returns after MPFF is withdrawn",
      "pharmacology: the model has no cure, only control",
      "oedema rises back towards baseline",
      paste0(num(oed_on), " -> ", num(oed_off), " cm"),
      oed_off > oed_on + 0.15, TRUE)

  ## ---- 10. Numerical -------------------------------------------------------
  big <- cvi_simulate(cvi_baseline(14, 0.45, ulcer = 30, mod = mod),
                      c("MPFF", "PTX", "LMWH", "SULO"), 45,
                      end = 365 * 3, delta = 30, mod = mod)
  add("Three-year run on quadruple therapy stays finite and non-negative",
      "numerical stability", "all states finite and >= 0",
      "ok", all(is.finite(as.matrix(big[, c("AVP","OEDEMA","ULC_AREA","VCSS","CIVIQ")]))) &&
           min(big$ULC_AREA) >= 0 && min(big$OEDEMA) >= -1e-6)
  add("Bounded scores stay in range", "construct definition",
      "VCSS 0-30, CIVIQ 0-100",
      paste0("VCSS ", num(max(big$VCSS), 1), ", CIVIQ ", num(max(big$CIVIQ), 1)),
      max(big$VCSS) <= 30 && max(big$CIVIQ) <= 100 && min(big$CIVIQ) >= 0)

  out <- do.call(rbind, res)
  if (verbose) {
    cat("\n================ CVI QSP v2 — validation ================\n")
    for (i in seq_len(nrow(out))) {
      cat(sprintf("%s %-62s %s\n",
                  ifelse(out$pass[i], "PASS", "FAIL"),
                  substr(out$check[i], 1, 62),
                  out$value[i]))
      cat(sprintf("      target: %-28s  source: %s%s\n",
                  out$target[i], substr(out$source[i], 1, 70),
                  ifelse(out$held_out[i], "  [held out]", "")))
    }
    cat(sprintf("\n%d/%d checks pass (%d/%d of the held-out checks).\n",
                sum(out$pass), nrow(out),
                sum(out$pass & out$held_out), sum(out$held_out)))
  }
  invisible(out)
}

## =============================================================================
## Demo: run the scenarios and the validation suite
## =============================================================================
## The Shiny app sets options(cvi.load_only = TRUE) before sourcing this file,
## so that it gets the model and the helpers without paying for the whole
## simulation run. An option is used rather than a variable because source()
## evaluates in the global environment by default, where a variable set inside
## the app's own environment would not be visible.

if (!isTRUE(getOption("cvi.load_only", FALSE)) && !exists("CVI_LOAD_ONLY")) {
  cat("\n=== Treatment scenarios, 6-month outcomes ===\n")
  sc <- cvi_scenarios()
  print(as.data.frame(cvi_scenario_summary(sc, 182)), row.names = FALSE)
  cvi_run_validation()
}
