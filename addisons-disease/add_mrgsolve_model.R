## =============================================================================
## Addison's disease (autoimmune primary adrenal insufficiency, PAI)
## QSP model v2 — mrgsolve ODE implementation
## -----------------------------------------------------------------------------
## Validated 2026-12-10 (see add_validation_report.md). Time unit: HOURS,
## t = 0 is midnight (clock time = fmod(t + CLOCK0, 24)).
##
## 35 ODE states in 8 blocks
##   A  Hydrocortisone PK (oral IR, dual-release ER core, s.c. pump depot, i.m.
##      depot, total body cortisol with saturable CBG + linear albumin binding)
##      HC_GUT HC_MR HC_SC HC_IM CORT
##   B  HPA axis: circadian CRH drive, ACTH, delayed free-cortisol feedback,
##      tissue GR effect compartment
##      CRH ACTH GRP CE
##   C  Adrenal cortex and autoimmunity: zona fasciculata/reticularis (ZF) and
##      glomerulosa (ZG) mass, 21-hydroxylase-specific effector T cells, B cells,
##      21-OH autoantibody, rituximab, tetracosactide depot/plasma
##      ZF ZG TEFF BC AB RTX TCS_D TCS
##   D  Mineralocorticoid axis: fludrocortisone PK, aldosterone, renin, renal
##      MR genomic effect
##      FC_GUT FC_C ALDO PRC MRE
##   E  Body fluids: exchangeable Na, total body water, serum K
##      NAE TBW KS
##   F  Metabolism and tissue: glucose, HbA1c, bone (Z-score), pigmentation
##      GLU HBA1C BMDZ MEL
##   G  Adrenal androgens: oral DHEA gut, DHEA, DHEAS
##      DHEA_GUT DHEA DHEAS
##   H  Intercurrent illness and adrenal-crisis hazard
##      STRESS GAVG HCRIS
##
## Dosing (amounts): hydrocortisone mg (HC_GUT oral IR, HC_MR = ER core of
## dual-release tablet, HC_IM, CORT = i.v. bolus; s.c. pump via PUMP_TDD),
## fludrocortisone ug (FC_GUT), DHEA mg (DHEA_GUT), rituximab mg (RTX),
## tetracosactide ug (TCS_D depot i.m., TCS i.v.), illness intensity (STRESS).
##
## Parameter provenance tags: [LIT] literature value, [CAL] calibrated to the
## target named in add_validate(), [ASSUMED] structural assumption.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
})

add_code <- '
$PROB Addison disease (autoimmune PAI) QSP model v2 — hours, t = 0 midnight

$PARAM @annotated
// ---- patient ----------------------------------------------------------------
WT       : 70     : body weight (kg)
FEMALE   : 1      : 1 = female, 0 = male (DHEAS reference)
CLOCK0   : 0      : clock time at t = 0 (h)
ZF0      : 0.03   : initial zona fasciculata/reticularis mass (healthy = 1)
ZG0      : 0.005  : initial zona glomerulosa mass (healthy = 1)
TEFF0    : -1     : initial effector T cells (-1 = autoimmune equilibrium)
INIT_MAIN : 1     : 1 = initial state from $MAIN, 0 = from init()
NOCIRC   : 0      : 1 = replace the circadian drive by its daily mean (natural-history runs)
// ---- A hydrocortisone PK ------------------------------------------------------
KA_HC    : 1.6    : oral IR absorption rate (1/h) [CAL Derendorf 1991 tmax 1 h]
F_HC     : 0.96   : oral bioavailability [LIT Derendorf 1991]
KA_MR    : 0.22   : dual-release ER core release/absorption (1/h) [CAL Johannsson 2012]
F_MR     : 0.62   : ER core bioavailability [CAL Johannsson 2012 AUC]
KA_SC    : 1.2    : s.c. depot absorption (1/h) [ASSUMED]
KA_IM    : 2.5    : i.m. depot absorption (1/h) [ASSUMED]
CLF      : 135    : clearance of free cortisol, 70 kg (L/h) [CAL]
VT       : 150    : tissue volume for free cortisol, 70 kg (L) [CAL]
VB       : 6      : volume for CBG/albumin-bound cortisol, 70 kg (L) [CAL]
CBG      : 600    : CBG binding capacity (nmol/L) [LIT]
KD_CBG   : 25     : CBG dissociation constant at 37 C (nmol/L) [LIT]
RALB     : 1.2    : albumin-bound/free ratio [LIT]
PUMP_TDD : 0      : s.c. hydrocortisone pump total daily dose (mg/day)
VOMIT    : 0      : 1 = illness with vomiting (oral doses partly lost)
KVOM     : 2.0    : gut loss rate per unit illness when vomiting (1/h) [ASSUMED]
// ---- B HPA axis ---------------------------------------------------------------
CBASE    : 0.0156 : non-circadian share of hypothalamic drive [CAL]
T_ON     : 4.5    : clock time at which the morning drive starts (h) [CAL]
TAU_P    : 4.33   : time from drive onset to peak (h) [CAL]
KCRH     : 1.5    : hypothalamic drive time constant (1/h) [ASSUMED]
ACTHB    : 466    : ACTH with no glucocorticoid feedback at mean drive (pg/mL) [CAL]
KACTH    : 2.8    : ACTH elimination (1/h; t1/2 15 min) [LIT]
IC50_H   : 2.55   : free cortisol for 50% hypothalamic feedback (nmol/L) [CAL]
IC50_P   : 2.55   : free cortisol for 50% pituitary feedback (nmol/L) [CAL]
KGRP     : 1.0    : feedback GR equilibration rate (1/h) [ASSUMED]
PMAX     : 20000  : maximal cortisol secretion of a normal adrenal (nmol/h) [CAL]
EC50_A   : 142    : ACTH for half-maximal cortisol secretion (pg/mL) [CAL]
N_A      : 1.5    : Hill coefficient ACTH -> cortisol [ASSUMED]
KE0      : 0.5    : tissue GR effect equilibration (1/h) [ASSUMED]
EC50_GR  : 8      : free cortisol for half-maximal GR effect (nmol/L) [ASSUMED]
EGC0     : 0.4644 : healthy 24-h mean GR effect (reference, from add_reference())
// ---- C adrenal cortex & autoimmunity -----------------------------------------
KREG     : 1.5e-3 : maximal cortical regeneration (1/h) [ASSUMED, months]
EC50_T   : 60     : ACTH for half-maximal trophic drive (pg/mL) [ASSUMED]
KKILL    : 1.0e-3 : ZF killing per unit effector T (1/h) [CAL natural history]
KKILL_G  : 2.4    : ZG/ZF killing ratio (ZG is lost first) [ASSUMED, Betterle stages]
KTP      : 9e-4   : effector T expansion at saturating antigen (1/h) [CAL]
KTD      : 4.5e-4 : effector T contraction (1/h) [CAL]
KAG      : 0.035  : antigen for half-maximal T expansion (cortex mass) [CAL]
TMAX     : 20     : effector T carrying capacity [ASSUMED]
BHELP    : 0.7    : fraction of T expansion that needs B-cell help [ASSUMED]
KAB      : 0.02   : 21-OH antibody production (U/mL/h) [ASSUMED]
KDAB     : 0.0014 : 21-OH antibody loss (1/h; IgG t1/2 21 d) [LIT]
KBC      : 6.4e-4 : B-cell repopulation (1/h; t1/2 45 d) [LIT rituximab]
KDEP     : 0.15   : maximal rituximab B-cell depletion (1/h) [ASSUMED]
EC50_RTX : 1.0    : rituximab for half-maximal depletion (mg/L) [ASSUMED]
CL_RTX   : 0.011  : rituximab clearance (L/h) [LIT]
V_RTX    : 3.1    : rituximab central volume (L) [LIT]
K_TCSD   : 0.06   : depot tetracosactide release (1/h) [ASSUMED]
K_TCS    : 1.0    : tetracosactide elimination (1/h) [ASSUMED]
V_TCS    : 5.0    : tetracosactide volume (L) [ASSUMED]
POT_TCS  : 1.55   : ACTH-equivalent per pg tetracosactide (molar ratio) [LIT]
// ---- D mineralocorticoid axis -------------------------------------------------
KA_FC    : 1.5    : fludrocortisone absorption (1/h) [ASSUMED tmax ~1.5 h]
CL_FC    : 41     : fludrocortisone CL/F (L/h) [LIT Hamitouche 2017]
V_FC     : 82     : fludrocortisone V/F (L; t1/2 1.4 h) [LIT Hamitouche 2017]
ALD0     : 250    : healthy mean aldosterone (pmol/L) [LIT]
KALD     : 2.0    : aldosterone elimination (1/h) [LIT t1/2 20 min]
N_K      : 3.0    : potassium sensitivity of aldosterone secretion [ASSUMED]
A_ACTH   : 0.25   : ACTH contribution to aldosterone secretion [ASSUMED]
PRC0     : 20     : healthy plasma renin concentration (mU/L) [LIT]
KPRC     : 1.0    : renin turnover (1/h) [ASSUMED]
R_V      : 8.0    : renin sensitivity to ECF volume [CAL untreated PAI]
R_M      : 2.0    : renin sensitivity to MAP [ASSUMED]
R_MR     : 1.0    : direct MR suppression of renin [ASSUMED]
KD_ALD   : 600    : aldosterone MR half-occupancy (pmol/L) [ASSUMED]
KD_FC    : 75     : fludrocortisone MR half-occupancy (pg/mL) [CAL FC 0.1 mg; Hamitouche IC50 80]
KD_CMR   : 80     : free cortisol MR half-occupancy after 11b-HSD2 (nmol/L) [CAL HC 40 mg ~ FC 0.1 mg]
KMR      : 0.05   : renal MR genomic effect turnover (1/h; FC action 18-36 h) [LIT]
MRE0     : 0.3370 : healthy mean MR effect (reference, from add_reference())
// ---- E body fluids ------------------------------------------------------------
NAI      : 150    : sodium intake (mmol/day) [ASSUMED]
KI       : 80     : potassium intake (mmol/day) [ASSUMED]
KSALT    : 3.0    : salt appetite per fractional ECF deficit [ASSUMED]
A_V      : 3.0    : pressure/volume natriuresis exponent [ASSUMED]
B_MR     : 2.5    : natriuresis per unit MR effect lost [CAL]
G_K      : 2.0    : kaliuresis exponent on serum K [ASSUMED]
D_MR     : 1.3    : kaliuresis per unit MR effect [CAL]
VK       : 250    : effective K distribution volume incl. cell buffering (L) [ASSUMED]
K0       : 4.2    : healthy serum K (mmol/L) [LIT]
AVP0     : 1.5    : healthy AVP (pg/mL) [LIT]
K_OSM    : 0.06   : AVP osmotic sensitivity (1/mOsm) [LIT]
K_VOL    : 6.0    : AVP volume sensitivity [ASSUMED]
K_GCAVP  : 6.0    : AVP rise per unit GR-effect deficit [ASSUMED]
WIN_K    : 0.01   : thirst per mOsm above reference [ASSUMED]
MAP0     : 93     : healthy mean arterial pressure (mmHg) [LIT]
A_VM     : 1.5    : MAP per fractional ECF volume change [ASSUMED]
B_GC     : 0.12   : MAP permissive glucocorticoid effect [CAL]
// ---- F metabolism / tissue ------------------------------------------------------
GLU0     : 105    : healthy mean glucose (mg/dL) [LIT]
KGLU     : 0.5    : glucose turnover (1/h) [ASSUMED]
E_GLU    : 0.10   : glucose per fractional GR-effect change [CAL]
KHB      : 0.0014 : HbA1c equilibration (1/h; ~3 weeks) [LIT]
SBMD     : 2.7    : steady-state Z-score loss per unit fractional GR excess [CAL Schulz 2016]
KREM     : 1.14e-4 : bone remodelling equilibration (1/h; ~1 year) [ASSUMED]
KMEL     : 0.0014 : skin melanin turnover (1/h; ~3 weeks) [ASSUMED]
K_MSH    : 0.5    : pigmentation per log ACTH excess [ASSUMED]
ACTHN    : 25     : ACTH below which no extra pigmentation (pg/mL) [ASSUMED]
// ---- G adrenal androgens -------------------------------------------------------
PDS0     : 1.894  : healthy female DHEAS secretion at reference (umol/h) [CAL]
PDD0     : 2045   : healthy female DHEA secretion at reference (nmol/h) [CAL]
SEX_DS   : 1.5    : male/female DHEAS secretion ratio [LIT]
CL_DS    : 0.25   : DHEAS clearance (L/h) [ASSUMED t1/2 14 h]
V_DS     : 5.0    : DHEAS volume (L) [ASSUMED]
CL_D     : 85     : DHEA clearance (L/h) [LIT]
V_D      : 40     : DHEA volume (L) [ASSUMED]
F_DTS    : 0.02   : fraction of systemic DHEA sulfated (per pass) [ASSUMED]
KA_D     : 1.0    : oral DHEA absorption (1/h) [ASSUMED]
FS_MAX   : 0.407  : first-pass sulfation of oral DHEA (to DHEAS) [CAL Arlt 1998]
KM_S     : 53     : gut DHEA for half-saturation of sulfation (mg) [CAL Arlt 1998]
F_DD     : 0.088  : oral DHEA reaching circulation unchanged [CAL Arlt 1998]
// ---- H illness / crisis ----------------------------------------------------------
KSTR     : 0.019  : illness resolution (1/h; t1/2 36 h) [ASSUMED]
KDEM     : 0.75   : extra glucocorticoid demand per unit illness [ASSUMED]
KSC      : 10.0   : central HPA drive and feedback set-point shift per unit illness [ASSUMED]
HMAX     : 0.09   : maximal crisis hazard (1/h) [CAL Hahner 2015]
D50      : 0.35   : GR deficit for half-maximal hazard [ASSUMED]
NH       : 3      : hazard steepness [ASSUMED]
TOLG     : 0.75   : protection tolerated without risk, fraction of demand (healthy 12-h nadir 0.8) [ASSUMED]
KAVG     : 0.083  : averaging rate of tissue free cortisol for crisis hazard (1/h; 12 h) [ASSUMED]
EC50_C   : 25     : tissue free cortisol for half-maximal protection from crisis (nmol/L) [ASSUMED]
GC0      : 0.2306 : healthy 24-h mean of CE/(EC50_C+CE) (reference, from add_reference())

$CMT @annotated
HC_GUT   : oral IR hydrocortisone in gut (mg)
HC_MR    : dual-release ER core in gut (mg)
HC_SC    : s.c. pump depot (mg)
HC_IM    : i.m. depot (mg)
CORT     : total body cortisol (mg)
CRH      : hypothalamic CRH/AVP drive (normalised)
ACTH     : plasma ACTH (pg/mL)
GRP      : feedback-site free cortisol (nmol/L)
CE       : tissue GR effect-site free cortisol (nmol/L)
ZF       : zona fasciculata/reticularis mass (healthy 1)
ZG       : zona glomerulosa mass (healthy 1)
TEFF     : 21-OH-specific effector T cells (normalised)
BC       : B cells (healthy 1)
AB       : 21-OH autoantibody (U/mL)
RTX      : rituximab (mg)
TCS_D    : tetracosactide i.m. depot (ug)
TCS      : tetracosactide plasma (ug)
FC_GUT   : fludrocortisone gut (ug)
FC_C     : fludrocortisone body (ug)
ALDO     : plasma aldosterone (pmol/L)
PRC      : plasma renin concentration (mU/L)
MRE      : renal MR genomic effect (0-1)
NAE      : exchangeable sodium (mmol)
TBW      : total body water (L)
KS       : serum potassium (mmol/L)
GLU      : mean plasma glucose (mg/dL)
HBA1C    : HbA1c (%)
BMDZ     : BMD Z-score attributable to glucocorticoid exposure
MEL      : skin pigmentation index (healthy 1)
DHEA_GUT : oral DHEA in gut (mg)
DHEA     : DHEA body (nmol)
DHEAS    : DHEAS body (umol)
STRESS   : intercurrent illness intensity
GAVG     : 12-h running mean of glucocorticoid protection relative to healthy mean
HCRIS    : cumulative adrenal-crisis hazard

$GLOBAL
#define MW_F 2759.0
// free cortisol from amount A (nmol): A = VBs*Ctot + VTs*Cf,
// Ctot = (1+RALB)*Cf + CBG*Cf/(KD_CBG+Cf)
static double free_cort(double A, double VBs, double VTs, double cbg, double kd, double ralb) {
  if (A <= 0) return 0.0;
  double a = VBs * (1.0 + ralb) + VTs;
  double b = VBs * cbg;
  double bq = a * kd + b - A;
  return (-bq + sqrt(bq * bq + 4.0 * a * A * kd)) / (2.0 * a);
}
static double pump_w(double tod) {
  double w;
  if (tod < 4.0) w = 0.5; else if (tod < 8.0) w = 2.0; else if (tod < 16.0) w = 1.0; else w = 0.6;
  return w / (24.8 / 24.0);
}

$MAIN
double sw   = WT / 70.0;
double VBs  = VB * sw;
double VTs  = VT * sw;
double CLFs = CLF * pow(sw, 0.75);
double NAE0 = 41.0 * WT;
double KE   = 45.0 * WT;
double SNA0 = 140.0;
double TBW0 = 1.11 * (NAE0 + KE) / (SNA0 + 25.6);
double ECFV0 = 0.2 * WT;
double POSM0 = 2.0 * SNA0 + GLU0 / 18.0 + 5.0;
double UOSM0 = 50.0 + 1150.0 * AVP0 / (AVP0 + 3.0);
double OSMEX0 = 2.0 * (NAI + KI) / 24.0 + 16.7;
double WIN0  = OSMEX0 / UOSM0 + 0.033;
double DSF   = FEMALE + (1.0 - FEMALE) * SEX_DS;
// autoimmune equilibrium antigen and T cells (untreated trophic drive)
double ag0 = 0.85 * ZF0 + 0.15 * ZG0;
double tr0 = 0.9;
double TEQ = (ZF0 < 0.999 && KKILL > 0) ? KREG * (1.0 - ZF0) * tr0 / KKILL : 0.0;
if (INIT_MAIN > 0.5) {   // default initial state; add_run(init=) sets INIT_MAIN = 0
  ZF_0 = ZF0;  ZG_0 = ZG0;
  TEFF_0 = (TEFF0 < 0) ? TEQ : TEFF0;
  BC_0 = 1.0;
  AB_0 = (TEFF_0 > 0) ? KAB * ag0 / (ag0 + 0.02) * TEFF_0 / (TEFF_0 + 0.2) / KDAB * 100.0 : 0.0;
  CRH_0 = 1.0;  ACTH_0 = 20.0;
  PRC_0 = PRC0;  ALDO_0 = ALD0 * ZG0;  MRE_0 = MRE0;
  NAE_0 = NAE0;  TBW_0 = TBW0;  KS_0 = K0;
  GLU_0 = GLU0;  HBA1C_0 = (GLU0 + 46.7) / 28.7;
  MEL_0 = 1.0;  GAVG_0 = 1.0;
  DHEAS_0 = 7.4 * V_DS * ZF0 * DSF;  DHEA_0 = 23.0 * V_D * ZF0;
}

$ODE
double tod = fmod(SOLVERTIME + CLOCK0, 24.0);
// ---------------- A hydrocortisone PK ----------------
double Anm  = CORT * MW_F;
double Cf   = free_cort(Anm, VBs, VTs, CBG, KD_CBG, RALB);
double Ctot = (1.0 + RALB) * Cf + CBG * Cf / (KD_CBG + Cf);
double S    = STRESS > 0 ? STRESS : 0.0;
double vom  = VOMIT * KVOM * S;
double ain  = KA_HC * HC_GUT * F_HC + KA_MR * HC_MR * F_MR + KA_SC * HC_SC + KA_IM * HC_IM;
dxdt_HC_GUT = -KA_HC * HC_GUT - vom * HC_GUT;
dxdt_HC_MR  = -KA_MR * HC_MR  - vom * HC_MR;
dxdt_HC_SC  = PUMP_TDD / 24.0 * pump_w(tod) - KA_SC * HC_SC;
dxdt_HC_IM  = -KA_IM * HC_IM;
// ---------------- B HPA axis ----------------
double tau  = fmod(tod - T_ON + 24.0, 24.0) / TAU_P;
double circ = (CBASE + tau * tau * exp(2.0 * (1.0 - tau))) / (CBASE + TAU_P * 7.389056 * 0.25 / 24.0);
if (NOCIRC > 0.5) circ = 1.0;   // multi-year natural-history runs: daily-mean drive
double FBH  = 1.0 / (1.0 + GRP / (IC50_H * (1.0 + KSC * S)));   // illness resets the feedback set point
double FBP  = 1.0 / (1.0 + GRP / (IC50_P * (1.0 + KSC * S)));
dxdt_CRH  = KCRH * (circ * (1.0 + KSC * S) * FBH - CRH);
double TCSc = TCS / V_TCS * 1000.0 * POT_TCS;        // pg/mL ACTH-equivalent
double ACTHe = ACTH + TCSc;
dxdt_ACTH = KACTH * (ACTHB * CRH * FBP - ACTH);
dxdt_GRP  = KGRP * (Cf - GRP);
dxdt_CE   = KE0 * (Cf - CE);
double EGC  = CE / (EC50_GR + CE);
// ---------------- C adrenal cortex & autoimmunity ----------------
double ZFp = ZF > 0 ? ZF : 0.0;
double ZGp = ZG > 0 ? ZG : 0.0;
double sa  = pow(ACTHe, N_A) / (pow(EC50_A, N_A) + pow(ACTHe, N_A));
double PCORT = PMAX * ZFp * sa;                         // nmol/h
dxdt_CORT = ain + (PCORT - CLFs * Cf) / MW_F;
double troph = ACTHe / (EC50_T + ACTHe);
double tropG = PRC / (PRC + PRC0);
double Ag    = 0.85 * ZFp + 0.15 * ZGp;
double Tp    = TEFF > 0 ? TEFF : 0.0;
dxdt_ZF   = ZFp * (KREG * (1.0 - ZFp) * troph - KKILL * Tp);
dxdt_ZG   = ZGp * (KREG * (1.0 - ZGp) * tropG / 0.5 - KKILL * KKILL_G * Tp);
double help = 1.0 - BHELP * (1.0 - BC);
dxdt_TEFF = KTP * Tp * Ag / (KAG + Ag) * (1.0 - Tp / TMAX) * help - KTD * Tp;
double Crtx = RTX / V_RTX;
dxdt_BC   = KBC * (1.0 - BC) - KDEP * Crtx / (EC50_RTX + Crtx) * BC;
dxdt_AB   = KAB * 100.0 * BC * Ag / (Ag + 0.02) * Tp / (Tp + 0.2) - KDAB * AB;
dxdt_RTX  = -CL_RTX / V_RTX * RTX;
dxdt_TCS_D = -K_TCSD * TCS_D;
dxdt_TCS  = K_TCSD * TCS_D - K_TCS * TCS;
// ---------------- D mineralocorticoid axis ----------------
double FCc = FC_C / V_FC * 1000.0;                     // pg/mL
dxdt_FC_GUT = -KA_FC * FC_GUT - vom * FC_GUT;
dxdt_FC_C   = KA_FC * FC_GUT - CL_FC / V_FC * FC_C;
double Kp   = KS > 0.5 ? KS : 0.5;
dxdt_ALDO = KALD * (ALD0 * ZGp * pow(PRC / PRC0, 0.9) * pow(Kp / K0, N_K) *
                    (1.0 - A_ACTH + A_ACTH * ACTHe / 20.0) - ALDO);
double occ_n = ALDO / KD_ALD + FCc / KD_FC + Cf / KD_CMR;
double occ   = occ_n / (1.0 + occ_n);
dxdt_MRE = KMR * (occ - MRE);
// ---------------- E body fluids ----------------
double SNA  = 1.11 * (NAE + KE) / TBW - 25.6;
double ECFV = ECFV0 * (NAE / SNA) / (NAE0 / SNA0);
double rV   = ECFV / ECFV0;
double MAP  = MAP0 * (1.0 + A_VM * (rV - 1.0)) * (1.0 + B_GC * (EGC / EGC0 - 1.0));
if (MAP < 20) MAP = 20;
dxdt_PRC  = KPRC * (PRC0 * pow(1.0 / rV, R_V) * pow(MAP0 / MAP, R_M) * exp(-R_MR * (MRE - MRE0)) - PRC);
double defV = 1.0 - rV; if (defV < 0) defV = 0;
double nain = NAI / 24.0 * (1.0 + KSALT * defV);
double una  = NAI / 24.0 * pow(rV, A_V) * exp(-B_MR * (MRE - MRE0));
double uk   = KI / 24.0 * pow(Kp / K0, G_K) * exp(D_MR * (MRE - MRE0));
dxdt_NAE = nain - una;
dxdt_KS  = (KI / 24.0 - uk) / VK;
double POSM = 2.0 * SNA + GLU / 18.0 + 5.0;
double egr  = EGC / (0.5 * EGC0); if (egr > 1) egr = 1;
double AVP  = AVP0 * exp(K_OSM * (POSM - POSM0)) * pow(1.0 / rV, K_VOL) * (1.0 + K_GCAVP * (1.0 - egr));
double UOSM = 50.0 + 1150.0 * AVP / (AVP + 3.0);
double UV   = (2.0 * (una + uk) + 16.7) / UOSM;
double win  = WIN0 * (1.0 + WIN_K * (POSM - POSM0)); if (win < 0.2 * WIN0) win = 0.2 * WIN0;
dxdt_TBW = win - UV - 0.033;
// ---------------- F metabolism / tissue ----------------
dxdt_GLU   = KGLU * (GLU0 * (1.0 + E_GLU * (EGC / EGC0 - 1.0)) - GLU);
dxdt_HBA1C = KHB * ((GLU + 46.7) / 28.7 - HBA1C);
dxdt_BMDZ  = KREM * (-SBMD * (EGC / EGC0 - 1.0) - BMDZ);
double lx  = ACTHe > ACTHN ? log(ACTHe / ACTHN) : 0.0;
dxdt_MEL   = KMEL * (1.0 + K_MSH * lx - MEL);
// ---------------- G adrenal androgens ----------------
double sdh = ACTHe / (EC50_A + ACTHe) / (20.0 / (EC50_A + 20.0));
double jd  = KA_D * DHEA_GUT;
dxdt_DHEA_GUT = -jd;
dxdt_DHEA  = PDD0 * ZFp * sdh + jd * F_DD * 3467.0 - CL_D / V_D * DHEA;
dxdt_DHEAS = PDS0 * DSF * ZFp * sdh + jd * FS_MAX / (1.0 + DHEA_GUT / KM_S) * 3.467 +
             F_DTS * CL_D / V_D * DHEA / 1000.0 - CL_DS / V_DS * DHEAS;
// ---------------- H illness / crisis ----------------
dxdt_STRESS = -KSTR * STRESS;
double dem  = 1.0 + KDEM * S;
dxdt_GAVG   = KAVG * (CE / (EC50_C + CE) / GC0 - GAVG);
double def  = 1.0 - GAVG / (TOLG * dem); if (def < 0) def = 0;
dxdt_HCRIS  = HMAX * pow(def, NH) / (pow(D50, NH) + pow(def, NH));

$TABLE
double tod_t  = fmod(TIME + CLOCK0, 24.0);
double Anm_t  = CORT * MW_F;
double Cf_t   = free_cort(Anm_t, VBs, VTs, CBG, KD_CBG, RALB);
double Ctot_t = (1.0 + RALB) * Cf_t + CBG * Cf_t / (KD_CBG + Cf_t);
double SNA_t  = 1.11 * (NAE + KE) / TBW - 25.6;
double ECFV_t = ECFV0 * (NAE / SNA_t) / (NAE0 / SNA0);
double EGC_t  = CE / (EC50_GR + CE);
double MAP_t  = MAP0 * (1.0 + A_VM * (ECFV_t / ECFV0 - 1.0)) * (1.0 + B_GC * (EGC_t / EGC0 - 1.0));
double TCS_t  = TCS / V_TCS * 1000.0 * POT_TCS;
double ACTHe_t = ACTH + TCS_t;
double sa_t   = pow(ACTHe_t, N_A) / (pow(EC50_A, N_A) + pow(ACTHe_t, N_A));
double S_t    = STRESS > 0 ? STRESS : 0.0;
double egr_t  = EGC_t / (0.5 * EGC0); if (egr_t > 1) egr_t = 1;
double POSM_t = 2.0 * SNA_t + GLU / 18.0 + 5.0;
double AVP_t  = AVP0 * exp(K_OSM * (POSM_t - POSM0)) * pow(ECFV0 / ECFV_t, K_VOL) * (1.0 + K_GCAVP * (1.0 - egr_t));
double FCc_t  = FC_C / V_FC * 1000.0;
double occ_nt = ALDO / KD_ALD + FCc_t / KD_FC + Cf_t / KD_CMR;
capture CLOCK   = tod_t;
capture CORT_T  = Ctot_t;                 // total serum cortisol (nmol/L)
capture CORT_F  = Cf_t;                   // free cortisol (nmol/L)
capture FU      = Ctot_t > 0 ? Cf_t / Ctot_t : 0.0;
capture SECR    = PMAX * (ZF > 0 ? ZF : 0) * sa_t;   // adrenal cortisol secretion (nmol/h)
capture ACTH_P  = ACTHe_t;                // ACTH + tetracosactide (pg/mL)
capture GR_EFF  = EGC_t / EGC0;           // GR effect relative to healthy mean
capture FC_PG   = FCc_t;                  // fludrocortisone (pg/mL)
capture MR_OCC  = occ_nt / (1.0 + occ_nt);
capture SNA_P   = SNA_t;                  // serum Na (mmol/L)
capture K_P     = KS;
capture ECFV_L  = ECFV_t;
capture MAP_P   = MAP_t;
capture SBP     = MAP_t + 27.0;
capture AVP_P   = AVP_t;
capture DHEA_C  = DHEA / V_D;             // nmol/L
capture DHEAS_C = DHEAS / V_DS;           // umol/L
capture RTX_C   = RTX / V_RTX;
capture P_CRISIS = 1.0 - exp(-HCRIS);
capture DEMAND  = 1.0 + KDEM * S_t;
capture Ag_mass = 0.85 * ZF + 0.15 * ZG;
'

# -----------------------------------------------------------------------------
# Loading
# -----------------------------------------------------------------------------
add_load <- function(cache = file.path(tempdir(), "add_mrg")) {
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  mcode_cache("add_v2", add_code, project = cache, quiet = TRUE)
}

HEALTHY <- list(ZF0 = 1, ZG0 = 1, TEFF0 = 0)

# -----------------------------------------------------------------------------
# Dosing. A regimen is a named list (amounts per dose, clock times in hours):
#   hc     : list(t = c(7, 12, 17), d = c(10, 5, 5))  oral IR hydrocortisone (mg)
#   dr     : mg once daily at 07:00 dual-release HC (Plenadren-like; IR coat
#            share DR_IR, rest ER core)
#   pump   : mg/day by s.c. circadian pump (sets PUMP_TDD)
#   fc     : ug once daily at 07:00 fludrocortisone
#   dhea   : mg once daily at 07:00
#   ivbolus: data.frame(time, mg) i.v. hydrocortisone
#   ivinf  : c(start, hours, mg_total) continuous i.v. hydrocortisone
#   im     : data.frame(time, mg) i.m. hydrocortisone
#   ill    : c(start, intensity) intercurrent illness; sick : x-fold oral dose
#            multiplier during the first sick_days after start
#   rtx    : start time for rituximab 1 g x2 (days 0 and 14)
#   tcs_depot: c(start, weeks) depot tetracosactide 1 mg alternate days
#   synacthen: time of a 250 ug i.v. short tetracosactide test
# -----------------------------------------------------------------------------
DR_IR <- 0.25
KSTR_DEF <- 0.019
add_events <- function(reg = list(), days = 28, t0 = 0) {
  e <- list()
  n <- days
  add <- function(x) e[[length(e) + 1]] <<- x
  sick_mult <- function(tt) {
    if (is.null(reg$ill) || is.null(reg$sick)) return(rep(1, length(tt)))
    sd <- if (is.null(reg$sick_days)) 3 else reg$sick_days
    ifelse(tt >= reg$ill[1] - 0.01 & tt < reg$ill[1] + 24 * sd - 0.01, reg$sick, 1)
  }
  if (!is.null(reg$hc)) {
    tt <- as.vector(outer(reg$hc$t, 24 * (0:(n - 1)), "+")) + t0
    dd <- rep(reg$hc$d, n)
    dd <- dd * sick_mult(tt)
    add(ev(time = tt, amt = dd, cmt = "HC_GUT"))
  }
  if (!is.null(reg$dr)) {
    tt <- 7 + 24 * (0:(n - 1)) + t0
    m  <- reg$dr * sick_mult(tt)
    add(ev(time = tt, amt = m * DR_IR, cmt = "HC_GUT"))
    add(ev(time = tt, amt = m * (1 - DR_IR), cmt = "HC_MR"))
  }
  if (!is.null(reg$fc))   add(ev(time = 7 + t0, amt = reg$fc, cmt = "FC_GUT", ii = 24, addl = n - 1))
  if (!is.null(reg$dhea)) add(ev(time = 7 + t0, amt = reg$dhea, cmt = "DHEA_GUT", ii = 24, addl = n - 1))
  if (!is.null(reg$ivbolus)) add(ev(time = reg$ivbolus$time + t0, amt = reg$ivbolus$mg, cmt = "CORT"))
  if (!is.null(reg$ivinf)) add(ev(time = reg$ivinf[1] + t0, amt = reg$ivinf[3], cmt = "CORT",
                                  rate = reg$ivinf[3] / reg$ivinf[2]))
  if (!is.null(reg$im)) add(ev(time = reg$im$time + t0, amt = reg$im$mg, cmt = "HC_IM"))
  if (!is.null(reg$ill)) add(ev(time = reg$ill[1] + t0, amt = reg$ill[2] * 12 * KSTR_DEF / (1 - exp(-12 * KSTR_DEF)),
                                cmt = "STRESS", rate = reg$ill[2] * KSTR_DEF / (1 - exp(-12 * KSTR_DEF))))  # 12-h onset, peak ~ intensity
  if (!is.null(reg$rtx)) add(ev(time = reg$rtx + c(0, 336) + t0, amt = 1000, cmt = "RTX"))
  if (!is.null(reg$tcs_depot)) add(ev(time = reg$tcs_depot[1] + t0, amt = 1000, cmt = "TCS_D",
                                      ii = 48, addl = round(reg$tcs_depot[2] * 7 / 2) - 1))
  if (!is.null(reg$synacthen)) add(ev(time = reg$synacthen + t0, amt = 250, cmt = "TCS"))
  if (length(e) == 0) return(NULL)
  out <- e[[1]]
  if (length(e) > 1) for (k in 2:length(e)) out <- c(out, e[[k]])
  out
}

STD <- list(hc = list(t = c(7, 12, 17), d = c(10, 5, 5)), fc = 100)

add_run <- function(mod, par = list(), reg = list(), days = 28, delta = 0.25, init = NULL,
                    tgrid = NULL) {
  m <- if (length(par)) param(mod, par) else mod
  if (!is.null(init)) m <- param(init(m, init), INIT_MAIN = 0)
  if (!is.null(reg$pump)) m <- param(m, PUMP_TDD = reg$pump)
  e <- add_events(reg, days)
  args <- list(m, end = days * 24, delta = delta, maxsteps = 5e6, hmax = 0.5, obsonly = TRUE)
  if (!is.null(tgrid)) args$tgrid <- tgrid
  if (!is.null(e)) args$events <- e
  as.data.frame(do.call(mrgsim, args))
}

# state vector at the end of a run (for chaining burn-ins)
add_last_state <- function(mod, out) {
  st <- names(init(mod))
  x <- out[nrow(out), st, drop = FALSE]
  x$HCRIS <- 0; x$BMDZ <- 0
  as.list(x)
}

# Presenting / treated state of a patient: untreated (reg = list()) or on a
# regimen, burn-in of `days` with the cortex frozen at its initial mass.
add_burnin <- function(mod, par = list(), reg = list(), days = 60) {
  p <- modifyList(par, list(KREG = 0, KKILL = 0, KTP = 0, KTD = 0))
  o <- add_run(mod, p, reg, days = days, delta = 24)
  s <- add_last_state(mod, o)
  s$STRESS <- 0
  # restore the autoimmune equilibrium of the (unfrozen) patient
  q <- modifyList(as.list(param(mod)), par)
  teq <- if (q$ZF0 < 0.999 && q$KKILL > 0) q$KREG * (1 - q$ZF0) * 0.9 / q$KKILL else 0
  if (q$TEFF0 >= 0) teq <- q$TEFF0
  ag <- 0.85 * q$ZF0 + 0.15 * q$ZG0
  s$TEFF <- teq
  s$AB <- if (teq > 0) q$KAB * 100 * ag / (ag + 0.02) * teq / (teq + 0.2) / q$KDAB else 0
  s
}

# summary of one 24-h window of output (day index d, 0-based)
add_day <- function(out, d) out[out$time >= 24 * d & out$time < 24 * (d + 1), ]
add_auc <- function(t, y) sum(diff(t) * (head(y, -1) + tail(y, -1)) / 2)

# -----------------------------------------------------------------------------
# Healthy reference (periodic steady state) — used to set EGC0, MRE0
# -----------------------------------------------------------------------------
add_reference <- function(mod = add_load(), days = 20) {
  o <- add_run(mod, HEALTHY, list(), days = days, delta = 0.1)
  d <- add_day(o, days - 1)
  list(EGC_mean = mean(d$CE / (param(mod)$EC50_GR + d$CE)),
       GC_mean = mean(d$CE / (param(mod)$EC50_C + d$CE)),
       MRE_mean = mean(d$MRE), out = o, day = d)
}

# -----------------------------------------------------------------------------
# Scenarios (all start from the treated or presenting steady state)
# -----------------------------------------------------------------------------
add_scenarios <- list(
  S01 = list(label = "Untreated PAI at diagnosis (natural course)", reg = list(), from = "untreated"),
  S02 = list(label = "HC 10/5/5 mg + FC 0.1 mg (guideline standard)", reg = STD),
  S03 = list(label = "HC 15/5 mg twice daily + FC 0.1 mg", reg = list(hc = list(t = c(7, 15), d = c(15, 5)), fc = 100)),
  S04 = list(label = "Dual-release HC 20 mg once daily + FC 0.1 mg", reg = list(dr = 20, fc = 100)),
  S05 = list(label = "Circadian s.c. HC pump 20 mg/day + FC 0.1 mg", reg = list(pump = 20, fc = 100)),
  S06 = list(label = "HC 10/5/5 mg + FC 0.05 mg (under-replaced MC)", reg = list(hc = STD$hc, fc = 50)),
  S07 = list(label = "HC 10/5/5 mg + FC 0.2 mg (over-replaced MC)", reg = list(hc = STD$hc, fc = 200)),
  S08 = list(label = "HC 10/5/5 mg without fludrocortisone", reg = list(hc = STD$hc)),
  S09 = list(label = "HC 20/10/10 mg + FC 0.1 mg (over-replaced GC)", reg = list(hc = list(t = c(7, 12, 17), d = c(20, 10, 10)), fc = 100)),
  S10 = list(label = "Febrile illness day 10, no dose change", reg = c(STD, list(ill = c(240 + 7, 1)))),
  S11 = list(label = "Febrile illness day 10, sick-day rule (double oral HC 3 d)", reg = c(STD, list(ill = c(240 + 7, 1), sick = 2))),
  S12 = list(label = "Gastroenteritis with vomiting, double oral HC", reg = c(STD, list(ill = c(240 + 7, 1), sick = 2)), par = list(VOMIT = 1)),
  S13 = list(label = "Gastroenteritis with vomiting, 100 mg i.m. HC at 6 h", reg = c(STD, list(ill = c(240 + 7, 1), im = data.frame(time = 240 + 13, mg = 100))), par = list(VOMIT = 1)),
  S14 = list(label = "Major surgery: 100 mg i.v. then 200 mg/24 h continuous", reg = c(STD, list(ill = c(240 + 8, 2.5), ivbolus = data.frame(time = 240 + 8, mg = 100), ivinf = c(240 + 8, 24, 200)))),
  S15 = list(label = "Major surgery: 50 mg i.v. every 6 h", reg = c(STD, list(ill = c(240 + 8, 2.5), ivbolus = data.frame(time = 240 + 8 + 6 * (0:4), mg = 50)))),
  S16 = list(label = "Standard + DHEA 50 mg (women)", reg = c(STD, list(dhea = 50))),
  S17 = list(label = "New-onset: rituximab 1 g x2 + depot tetracosactide 12 wk", reg = c(STD, list(rtx = 24 * 7, tcs_depot = c(24 * 7, 12))), par = list(ZF0 = 0.06), days = 504),
  S18 = list(label = "Established: depot tetracosactide 20 wk", reg = c(STD, list(tcs_depot = c(24 * 7, 20))), days = 280)
)

add_scenario <- function(mod, key, days = NULL, delta = 0.25, base = list()) {
  s <- add_scenarios[[key]]
  par <- modifyList(base, if (is.null(s$par)) list() else s$par)
  dd <- if (!is.null(days)) days else if (!is.null(s$days)) s$days else 28
  from <- if (is.null(s$from)) "treated" else s$from
  init <- if (from == "untreated") add_burnin(mod, par, list(), 60)
          else add_burnin(mod, par, STD, 30)
  out <- add_run(mod, par, s$reg, days = dd, delta = if (dd > 60) 1 else delta, init = init)
  out$scenario <- key
  out$label <- s$label
  out
}

add_simulate_scenarios <- function(mod = add_load(), days = NULL) {
  do.call(rbind, lapply(names(add_scenarios), function(k) add_scenario(mod, k, days = days)))
}


# =============================================================================
# Validation helpers
# =============================================================================
FROZEN <- list(KREG = 0, KKILL = 0, KTP = 0, KTD = 0)

# untreated, cortex frozen at mass z (ZF = ZG = z unless zg given): 08:00 values
# and a 250 ug Synacthen test at 09:00 on day 7
add_cortex_map <- function(mod, z = c(1, 0.8, 0.6, 0.45, 0.3, 0.2, 0.15, 0.1, 0.07, 0.05, 0.03, 0.02, 0.01, 0.005, 0.002, 0.001)) {
  do.call(rbind, lapply(z, function(zz) {
    o <- add_run(mod, c(FROZEN, list(ZF0 = zz, ZG0 = zz, TEFF0 = 0)), list(synacthen = 24 * 6 + 9), days = 7, delta = 0.05)
    d <- add_day(o, 5); a <- d[which.min(abs(d$CLOCK - 8)), ]
    s30 <- o$CORT_T[which.min(abs(o$time - (24 * 6 + 9.5)))]
    s60 <- o$CORT_T[which.min(abs(o$time - (24 * 6 + 10)))]
    data.frame(z = zz, c08 = a$CORT_T, acth08 = a$ACTH_P, syn30 = s30, syn60 = s60,
               prc = mean(d$PRC), aldo = mean(d$ALDO), na = mean(d$SNA_P), k = mean(d$K_P))
  }))
}
add_interp_z <- function(map, col, value) {          # cortex mass at which `col` == value
  o <- order(map[[col]]); exp(approx(map[[col]][o], log(map$z[o]), xout = value, rule = 2)$y)
}
add_syn_from_z <- function(map, z) approx(log(map$z), map$syn30, xout = log(pmax(z, min(map$z))), rule = 2)$y

# natural-history virtual population (Coco 2006 design: 21-OH-Ab positive,
# normal adrenal function at entry). Progressors have KTP > KTD with an
# antigen equilibrium Ag* ~ lognormal; non-progressors have KTP < KTD.
add_nh_vpop <- function(n, seed = 7, p_prog = 0.33, ag_med = 0.0015, ag_sd = 2.5) {
  set.seed(seed)
  prog <- runif(n) < p_prog
  agst <- pmax(exp(rnorm(n, log(ag_med), ag_sd)), 5e-4)   # caps T expansion at KTP <= 0.023/h
  KTD <- 2.3e-4; KAG <- 0.05
  ktp <- ifelse(prog, KTD * (1 + KAG / agst), KTD * 0.8)
  data.frame(ID = seq_len(n), prog = prog, agstar = ifelse(prog, agst, NA), KTP = ktp, KTD = KTD, KAG = KAG,
             TEFF0 = exp(rnorm(n, log(0.002), 0.7)), ZF0 = 1, ZG0 = 1)
}
add_nh_run <- function(mod, vp, years = 20) {
  tg <- 8 + 24 * seq(0, 365 * years, by = 30)
  m <- param(mod, ZF0 = 1, ZG0 = 1, NOCIRC = 1)
  out <- mrgsim(m, idata = vp[, c("ID", "KTP", "KTD", "KAG", "TEFF0", "ZF0", "ZG0")], tgrid = tg,
                maxsteps = 5e7, carry_out = "")
  as.data.frame(out)[, c("ID", "time", "ZF", "ZG", "TEFF", "AB", "PRC", "CORT_T", "ACTH_P")]
}

# per-episode crisis probability (8 days from the treated steady state)
add_episode <- function(mod, init, reg, par = list()) {
  o <- add_run(mod, c(FROZEN, par), reg, days = 8, init = init, delta = 1)
  1 - exp(-o$HCRIS[nrow(o)])
}
# expected adrenal crises per 100 patient-years under an illness mix (ASSUMED):
# 2 episodes/y (Smans 2013: 0.6/y treated with antimicrobials); severity 0.5/1/2/3 with weights .40/.35/.18/.07; one third
# gastroenteritis with vomiting; `adh` = share following the sick-day rule
add_crisis_rate <- function(mod, base = STD, adh = 0.5, par = list(), sick = 2) {
  init <- add_burnin(mod, list(), base, 20)
  sev <- c(0.5, 1, 2, 3); w <- c(0.40, 0.35, 0.18, 0.07)
  tot <- 0
  for (i in seq_along(sev)) for (gi in c(0, 1)) {
    wg <- if (gi == 1) 1 / 3 else 2 / 3
    p0 <- add_episode(mod, init, c(base, list(ill = c(31, sev[i]))), c(par, VOMIT = gi))
    p1 <- add_episode(mod, init, c(base, list(ill = c(31, sev[i]), sick = sick)), c(par, VOMIT = gi))
    tot <- tot + w[i] * wg * ((1 - adh) * p0 + adh * p1)
  }
  100 * 2.0 * tot
}

# =============================================================================
# add_validate(): every calibration / validation target; writes add_calibration.csv
# =============================================================================
add_validate <- function(mod = add_load(), write = TRUE, verbose = TRUE, n_nh = 300) {
  R <- list()
  addr <- function(group, what, model, target, lo, hi, use, source)
    R[[length(R) + 1]] <<- data.frame(group = group, what = what, model = signif(model, 4), target = target,
                                      lo = lo, hi = hi, pass = is.finite(model) && model >= lo && model <= hi,
                                      use = use, source = source)
  at <- function(d, h, v) d[[v]][which.min(abs(d$CLOCK - h))]
  win <- function(d, lo, hi, v = "CORT_T") { x <- d[d$CLOCK >= lo & d$CLOCK <= hi, ]; add_auc(x$time, x[[v]]) }

  ## ---- Structure -------------------------------------------------------------
  h <- add_run(mod, HEALTHY, list(), days = 20, delta = 0.1)
  d19 <- add_day(h, 18); d20 <- add_day(h, 19)
  st <- c("CORT", "ACTH", "CRH", "ALDO", "PRC", "MRE", "NAE", "TBW", "KS", "GLU", "DHEAS", "DHEA", "GAVG")
  drift <- max(sapply(st, function(v) max(abs(d20[[v]] - d19[[v]]) / pmax(abs(d19[[v]]), 1e-9))))
  addr("Structure", "Healthy periodic steady state: max day-19 vs day-20 drift of 13 states (%)", 100 * drift, 0, 0, 0.1, "pred", "steady-state check")
  ref <- list(EGC = mean(d20$CE / (param(mod)$EC50_GR + d20$CE)), MRE = mean(d20$MRE),
              GC = mean(d20$CE / (param(mod)$EC50_C + d20$CE)))
  addr("Structure", "Reference constants reproduced (max relative error EGC0, MRE0, GC0, %)",
       100 * max(abs(c(ref$EGC / param(mod)$EGC0, ref$MRE / param(mod)$MRE0, ref$GC / param(mod)$GC0) - 1)), 0, 0, 1, "pred", "self-consistency")
  addr("Structure", "Healthy serum Na (mmol/L)", mean(d20$SNA_P), 140, 138, 142, "pred", "reference")
  addr("Structure", "Healthy MAP (mmHg)", mean(d20$MAP_P), 93, 90, 96, "pred", "reference")

  ## ---- Healthy HPA axis -------------------------------------------------------
  addr("HPA (cal)", "Cortisol production rate (mg/day)", add_auc(d20$time, d20$SECR) / 2759, 9.9, 7.2, 12.6, "cal", "Esteban 1991 PMID 1986026")
  addr("HPA (cal)", "Serum cortisol 08:00 (nmol/L)", at(d20, 8, "CORT_T"), 350, 250, 500, "cal", "reference range; Debono 2009 PMID 19223520")
  addr("HPA (cal)", "Serum cortisol 00:00 (nmol/L)", at(d20, 0, "CORT_T"), 60, 20, 100, "cal", "Debono 2009")
  addr("HPA", "Clock time of cortisol peak (h)", d20$CLOCK[which.max(d20$CORT_T)], 8, 6.5, 9, "pred", "Debono 2009")
  addr("HPA (cal)", "Plasma ACTH 08:00 (pg/mL)", at(d20, 8, "ACTH_P"), 25, 10, 50, "cal", "reference range")
  cmap <- add_cortex_map(mod)
  addr("HPA (cal)", "Synacthen 250 ug 30-min cortisol, healthy (nmol/L)", cmap$syn30[cmap$z == 1], 600, 500, 800, "cal", "Bornstein 2016 PMID 26760044")

  ## ---- Hydrocortisone PK -----------------------------------------------------------
  pkb <- c(FROZEN, list(ZF0 = 0, ZG0 = 0, TEFF0 = 0))
  ivr <- function(mg) { o <- add_run(mod, pkb, list(ivbolus = data.frame(time = 8, mg = mg)), days = 2, delta = 0.05); o[o$time >= 8, ] }
  iv20 <- ivr(20); t <- iv20$time - 8
  CL20 <- 20 * 2759 / add_auc(t, iv20$CORT_T)
  s <- t >= 2 & t <= 6; kel <- -unname(coef(lm(log(iv20$CORT_T[s]) ~ t[s]))[2])
  addr("HC PK (cal)", "i.v. 20 mg: total clearance (L/h)", CL20, 18, 14, 22, "cal", "Derendorf 1991 PMID 2050835")
  addr("HC PK (cal)", "i.v. 20 mg: terminal half-life (h)", log(2) / kel, 1.7, 1.3, 2.1, "cal", "Derendorf 1991")
  addr("HC PK", "i.v. 20 mg: volume CL x t1/2 / ln2 (L)", CL20 / kel, 44, 30, 55, "pred", "Derendorf 1991 (CL 18 L/h, t1/2 1.7 h)")
  po <- add_run(mod, pkb, list(hc = list(t = 8, d = 20)), days = 1, delta = 0.05); po <- po[po$time >= 8, ]
  addr("HC PK (cal)", "Oral 20 mg: Cmax (nmol/L)", max(po$CORT_T), 828, 650, 1000, "cal", "Derendorf 1991 (300 ng/mL)")
  addr("HC PK", "Oral 20 mg: tmax (h)", po$time[which.max(po$CORT_T)] - 8, 1, 0.5, 1.5, "pred", "Derendorf 1991")
  iv40 <- ivr(40); iv5 <- ivr(5)
  CL40 <- 40 * 2759 / add_auc(iv40$time - 8, iv40$CORT_T); CL5 <- 5 * 2759 / add_auc(iv5$time - 8, iv5$CORT_T)
  addr("HC PK", "Clearance rises with dose: CL(40 mg)/CL(20 mg)", CL40 / CL20, 1.2, 1.05, 2, "pred", "Toothaker 1982 PMID 7120045")
  addr("HC PK", "CL(20 mg)/CL(5 mg) (Toothaker: similar)", CL20 / CL5, 1.0, 0.8, 1.3, "pred", "Toothaker 1982 PMID 7120045")
  po10 <- add_run(mod, pkb, list(hc = list(t = 8, d = 10)), days = 1, delta = 0.05)
  po10 <- po10[po10$time >= 8, ]
  t100 <- po10$time[max(which(po10$CORT_T >= 100))] - 8
  addr("HC PK", "Oral 10 mg: time to fall below 100 nmol/L (h)", t100, 4.8, 2.3, 9, "pred", "Hindmarsh 2015 PMID 25369980 (289 min, 140-540)")
  fu_at <- function(ct) { cf <- uniroot(function(f) (1 + param(mod)$RALB) * f + param(mod)$CBG * f / (param(mod)$KD_CBG + f) - ct, c(0, ct))$root; cf / ct }
  addr("HC PK", "Free fraction at 400 nmol/L total (%)", 100 * fu_at(400), 7, 4, 10, "pred", "CBG binding (Lewis 2005)")
  addr("HC PK", "Free fraction at 1000 nmol/L total (%)", 100 * fu_at(1000), 25, 15, 35, "pred", "CBG saturation (Lewis 2005)")

  ## ---- Untreated PAI (presenting state) --------------------------------------------
  u0 <- add_burnin(mod, list(), list(), 60)
  u <- add_run(mod, FROZEN, list(synacthen = 24 + 9), days = 2, init = u0, delta = 0.05)
  du <- add_day(u, 0)
  addr("Untreated PAI", "08:00 cortisol (nmol/L; diagnostic < 140)", at(du, 8, "CORT_T"), 50, 0, 140, "pred", "Bornstein 2016")
  addr("Untreated PAI (cal)", "08:00 ACTH (pg/mL; diagnostic > 2x ULN = 92)", at(du, 8, "ACTH_P"), 500, 92, 2000, "cal", "Bornstein 2016")
  addr("Untreated PAI", "Synacthen 30-min cortisol (nmol/L; < 500)", u$CORT_T[which.min(abs(u$time - 33.5))], 50, 0, 500, "pred", "Bornstein 2016")
  addr("Untreated PAI", "Plasma renin, x healthy", mean(du$PRC) / 20, 4, 2, 20, "pred", "Bornstein 2016")
  addr("Untreated PAI", "Aldosterone (pmol/L; low)", mean(du$ALDO), 30, 0, 100, "pred", "Bornstein 2016")
  addr("Untreated PAI", "MAP (mmHg; hypotension)", mean(du$MAP_P), 70, 55, 80, "pred", "Husebye 2021 PMID 33484633")
  addr("Untreated PAI", "Glucose below healthy (mg/dL difference)", mean(du$GLU) - 105, -8, -20, -2, "pred", "Charmandari 2014 PMID 24503135")
  # virtual population at diagnosis: residual cortex, salt and potassium intake, weight
  set.seed(11); nvp <- 200
  vp <- data.frame(ZF0 = exp(runif(nvp, log(0.004), log(0.12))), NAI = exp(rnorm(nvp, log(140), 0.3)),
                   KI = exp(rnorm(nvp, log(80), 0.25)), WT = pmin(pmax(rnorm(nvp, 70, 13), 45), 110))
  vp$ZG0 <- vp$ZF0 * exp(rnorm(nvp, -1, 0.8))
  ele <- t(sapply(seq_len(nvp), function(i) {
    p <- as.list(vp[i, ])
    o <- add_run(mod, c(FROZEN, p, TEFF0 = 0), list(), days = 60, delta = 24)
    c(na = o$SNA_P[nrow(o)], k = o$K_P[nrow(o)])
  }))
  addr("Untreated PAI", "VP: hyponatraemia (Na < 135) at diagnosis (%)", 100 * mean(ele[, "na"] < 135), 75, 65, 85, "pred", "Charmandari 2014 (70-80 %)")
  addr("Untreated PAI", "VP: hyperkalaemia (K > 5.0) at diagnosis (%)", 100 * mean(ele[, "k"] > 5.0), 35, 25, 45, "pred", "Charmandari 2014 (30-40 %)")

  ## ---- Replacement: glucocorticoid / mineralocorticoid -----------------------------
  tr <- function(reg, days = 14, par = list()) { i0 <- add_burnin(mod, par, reg, 20)
    add_day(add_run(mod, c(FROZEN, par), reg, days = 2, init = i0, delta = 0.1), 1) }
  sd <- tr(STD); hc40 <- tr(list(hc = list(t = c(7, 12, 17), d = c(20, 10, 10))))
  fc100 <- tr(list(fc = 100)); fc50 <- tr(list(hc = STD$hc, fc = 50)); fc200 <- tr(list(hc = STD$hc, fc = 200))
  hc20 <- tr(list(hc = STD$hc))
  addr("Replacement (cal)", "HC 10/5/5 + FC 0.1 mg: renin x healthy (target upper-normal)", mean(sd$PRC) / 20, 1.2, 0.8, 1.8, "cal", "Bornstein 2016; Quinkler 2015")
  addr("Replacement", "HC 10/5/5 + FC 0.1 mg: serum K (mmol/L)", mean(sd$K_P), 4.2, 3.6, 4.8, "pred", "Bornstein 2016")
  addr("Replacement (cal)", "MR effect HC 40 mg alone / FC 0.1 mg alone", mean(hc40$MRE) / mean(fc100$MRE), 1, 0.8, 1.25, "cal", "Bornstein 2016 (40 mg HC ~ 0.1 mg FC)")
  addr("Replacement", "HC 20 mg without FC: renin x healthy (raised)", mean(hc20$PRC) / 20, 3, 1.8, 10, "pred", "Quinkler 2015 PMID 25617169")
  addr("Replacement", "FC 0.2 mg: K fall vs FC 0.1 (mmol/L)", mean(fc200$K_P) - mean(sd$K_P), -0.4, -1.2, -0.1, "pred", "Quinkler 2015")
  addr("Replacement", "FC 0.2 mg: MAP rise vs FC 0.1 (mmHg)", mean(fc200$MAP_P) - mean(sd$MAP_P), 6, 2, 20, "pred", "Quinkler 2015; Inder 2015")
  addr("Replacement", "FC 0.05 mg: renin x FC 0.1 (raised)", mean(fc50$PRC) / mean(sd$PRC), 1.5, 1.1, 3, "pred", "Quinkler 2015")
  addr("Replacement", "HC 10/5/5: pre-dose 07:00 ACTH (pg/mL; raised)", at(sd, 6.9, "ACTH_P"), 150, 63, 1000, "pred", "Oksnes 2014 PMID 24517155; Bornstein 2016")

  ## ---- Dual-release HC (Johannsson 2012) and s.c. pump (Oksnes 2014) ------------------
  tid <- list(hc = list(t = c(7, 12, 16), d = c(10, 5, 5)), fc = 100); od <- list(dr = 20, fc = 100)
  dt <- tr(tid); dd <- tr(od)
  addr("Dual-release (cal)", "AUC0-24 once-daily / thrice-daily", win(dd, 0, 24) / win(dt, 0, 24), 0.81, 0.70, 0.90, "cal", "Johannsson 2012 PMID 22112807")
  addr("Dual-release", "AUC 0-4 h after morning dose OD / TID", win(dd, 7, 11) / win(dt, 7, 11), 1.0, 0.85, 1.15, "pred", "Johannsson 2012 (sustained 0-4 h)")
  addr("Dual-release", "Late-afternoon AUC 16-20 h OD / TID", win(dd, 16, 20) / win(dt, 16, 20), 0.5, 0, 0.9, "pred", "Johannsson 2012 (reduced)")
  ilong <- add_burnin(mod, list(), tid, 20)
  lt <- add_run(mod, FROZEN, tid, days = 84, init = ilong, delta = 1); ld <- add_run(mod, FROZEN, od, days = 84, init = ilong, delta = 1)
  dsbp <- mean(tail(ld$SBP, 24 * 7)) - mean(tail(lt$SBP, 24 * 7))
  dhb  <- tail(ld$HBA1C, 1) - tail(lt$HBA1C, 1)
  addr("Dual-release", "12 wk: systolic BP OD - TID (mmHg)", dsbp, -5.5, -10, -1, "pred", "Johannsson 2012")
  addr("Dual-release", "12 wk: HbA1c OD - TID (%)", dhb, -0.1, -0.25, -0.02, "pred", "Johannsson 2012")
  pu <- tr(list(pump = 20, fc = 100))
  addr("s.c. pump", "Circadian pump 20 mg/d: 07:00 ACTH (pg/mL; normalised 7-63)", at(pu, 6.9, "ACTH_P"), 30, 7, 63, "pred", "Oksnes 2014")
  addr("s.c. pump", "Circadian pump: 08:00 cortisol (nmol/L; physiological)", at(pu, 8, "CORT_T"), 350, 200, 600, "pred", "Oksnes 2014")

  ## ---- Stress dosing (Prete 2020) ---------------------------------------------------
  i0 <- add_burnin(mod, list(), STD, 20)
  cont <- add_run(mod, FROZEN, list(ivbolus = data.frame(time = 8, mg = 100), ivinf = c(8, 48, 400), ill = c(8, 2.5)), days = 3, init = i0, delta = 0.25)
  bol  <- add_run(mod, FROZEN, list(ivbolus = data.frame(time = 8 + 6 * (0:7), mg = 50), ill = c(8, 2.5)), days = 3, init = i0, delta = 0.25)
  wc <- cont[cont$time >= 32 & cont$time <= 56, ]; wb <- bol[bol$time >= 32 & bol$time <= 56, ]
  addr("Stress dosing", "Continuous 200 mg/24 h: trough/peak on day 2", min(wc$CORT_T) / max(wc$CORT_T), 0.9, 0.7, 1, "pred", "Prete 2020 PMID 32170323")
  addr("Stress dosing", "50 mg i.v. every 6 h: trough/peak on day 2", min(wb$CORT_T) / max(wb$CORT_T), 0.2, 0, 0.35, "pred", "Prete 2020")
  addr("Stress dosing", "Continuous 200 mg/24 h: median total cortisol (nmol/L)", median(wc$CORT_T), 1500, 800, 3000, "pred", "Prete 2020 (major-stress range)")

  ## ---- DHEA (Arlt 1998; Arlt 1999) --------------------------------------------------
  dh <- function(dose, dex = TRUE) {
    pp <- c(HEALTHY, if (dex) list(PDS0 = param(mod)$PDS0 * 0.16, PDD0 = param(mod)$PDD0 * 0.18) else list())
    o <- add_run(mod, pp, if (dose > 0) list(dhea = dose) else list(), days = 6, delta = 0.1)
    x <- o[o$time >= 24 * 5 + 7 & o$time <= 24 * 5 + 19, ]
    c(DS = add_auc(x$time, x$DHEAS_C), D = add_auc(x$time, x$DHEA_C)) }
  b0 <- dh(0, FALSE); d50 <- dh(50); d100 <- dh(100)
  addr("DHEA", "Baseline DHEAS AUC0-12 (umol.h/L)", b0["DS"], 89.1, 41, 138, "pred", "Arlt 1998 PMID 9626121")
  addr("DHEA (cal)", "DHEA 50 mg: DHEAS AUC0-12 (umol.h/L)", d50["DS"], 139.6, 96, 183, "cal", "Arlt 1998")
  addr("DHEA (cal)", "DHEA 100 mg: DHEAS AUC0-12 (umol.h/L)", d100["DS"], 213.3, 192, 235, "cal", "Arlt 1998")
  addr("DHEA (cal)", "DHEA 50 mg: DHEA AUC0-12 (nmol.h/L)", d50["D"], 241, 168, 314, "cal", "Arlt 1998")
  addr("DHEA", "DHEA 100 mg: DHEA AUC0-12 (nmol.h/L)", d100["D"], 383, 277, 489, "pred", "Arlt 1998")
  ai <- tr(c(STD, list(dhea = 50)))
  addr("DHEA", "PAI woman on DHEA 50 mg: mean DHEAS (umol/L; normal 2-10)", mean(ai$DHEAS_C), 6, 2, 10, "pred", "Arlt 1999 PMID 10502590")
  addr("DHEA", "PAI woman untreated with DHEA: DHEAS (umol/L; < 1)", mean(sd$DHEAS_C), 0.3, 0, 1, "pred", "Arlt 1999")

  ## ---- Bone (Schulz 2016) -------------------------------------------------------------
  grm <- function(tdd) mean(tr(list(hc = list(t = c(7, 12, 17), d = tdd * c(.5, .25, .25)), fc = 100))$GR_EFF)
  pr <- param(mod); f2 <- 1 - exp(-pr$KREM * 24 * 730)
  dz <- function(a, b) -pr$SBMD * (grm(b) - grm(a)) * f2
  addr("Bone (cal)", "HC 30.8 -> 21.4 mg/d: lumbar Z-score change over 2 y", dz(30.8, 21.4), 0.28, 0.1, 0.45, "cal", "Schulz 2016 PMID 26811406")
  addr("Bone", "HC 18.7 -> 25.9 mg/d: femoral-neck Z-score change over 2 y", dz(18.7, 25.9), -0.22, -0.4, -0.05, "pred", "Schulz 2016")
  addr("Bone", "Steady-state Z-score at 30.8 mg/d (group 3 baseline L1-L4)", -pr$SBMD * (grm(30.8) - 1), -0.93, -1.5, -0.4, "pred", "Schulz 2016")

  ## ---- Illness and adrenal crisis (Hahner 2010/2015) ----------------------------------
  cr <- add_crisis_rate(mod)
  addr("Crisis (cal)", "Adrenal crises /100 patient-years, standard therapy, 50 % sick-day adherence", cr, 8.3, 6.3, 10.5, "cal", "Hahner 2015 PMID 25419882; Hahner 2010 PMID 19955259")
  cr_full <- add_crisis_rate(mod, adh = 1); cr_none <- add_crisis_rate(mod, adh = 0)
  addr("Crisis", "Full sick-day adherence: crises /100 PY (lower)", cr_full, 4, 0, 0.75 * cr, "pred", "Bornstein 2016 (sick-day rules)")
  addr("Crisis", "No sick-day adherence: crises /100 PY (higher)", cr_none, 12, 1.25 * cr, 40, "pred", "Hahner 2015")
  hh <- add_run(mod, HEALTHY, list(ill = c(31, 2)), days = 8, delta = 1)
  addr("Crisis", "Healthy adrenal, severe illness (S = 2): crisis probability", 1 - exp(-hh$HCRIS[nrow(hh)]), 0, 0, 0.001, "pred", "structural")
  pg2 <- add_episode(mod, i0, c(STD, list(ill = c(31, 1), sick = 2)), list(VOMIT = 1))
  pim <- add_episode(mod, i0, c(STD, list(ill = c(31, 1), sick = 2, im = data.frame(time = 37, mg = 100))), list(VOMIT = 1))
  addr("Crisis", "Gastroenteritis: 100 mg i.m. HC / oral doubling, crisis-probability ratio", pim / max(pg2, 1e-12), 0.5, 0, 0.7, "pred", "Bornstein 2016 (parenteral HC when vomiting)")
  un <- add_run(mod, FROZEN, list(), days = 60, init = u0, delta = 24)
  addr("Crisis", "Untreated PAI: probability of crisis within 30 days", 1 - exp(-un$HCRIS[un$time == 720]), 0.8, 0.5, 1, "pred", "Rushworth 2019 PMID 31461595 (fatal if untreated)")

  ## ---- Natural history, residual function, regenerative therapy ------------------------
  z_overt <- add_interp_z(cmap, "c08", 140)
  z_sub <- add_interp_z(cmap, "syn30", 400)
  vp <- add_nh_vpop(n_nh)
  nh <- add_nh_run(mod, vp, years = 20)
  yrs <- 10
  ov_t <- tapply(seq_len(nrow(nh)), nh$ID, function(ix) { x <- nh[ix, ]; k <- which(x$ZF < z_overt); if (length(k)) x$time[k[1]] else Inf })
  sb_t <- tapply(seq_len(nrow(nh)), nh$ID, function(ix) { x <- nh[ix, ]; k <- which(x$ZF < z_sub); if (length(k)) x$time[k[1]] else Inf })
  addr("Natural history (cal)", "21-OH-Ab+ adults, normal function at entry: AD within 10 y (%)", 100 * mean(ov_t <= yrs * 8760), 30.1, 20, 40, "cal", "Coco 2006 PMID 16522688")
  sub <- is.finite(sb_t)
  addr("Natural history (cal)", "Subclinical (Synacthen < 400): AD within 10 y of that stage (%)", 100 * mean(ov_t[sub] - sb_t[sub] <= yrs * 8760), 87.4, 75, 100, "cal", "Coco 2006")
  prc_t <- tapply(seq_len(nrow(nh)), nh$ID, function(ix) { x <- nh[ix, ]; k <- which(x$PRC > 40); if (length(k)) x$time[k[1]] else Inf })
  ad <- is.finite(ov_t)
  addr("Natural history", "Renin rises (> 2x) before overt AD (% of progressors)", 100 * mean(prc_t[ad] <= ov_t[ad]), 100, 80, 100, "pred", "Betterle 2002 PMID 12050123")
  # long-standing AD (>= 5 y after diagnosis): residual production
  fin <- nh[nh$time == max(nh$time), ]
  long <- fin$ID %in% as.integer(names(ov_t)[ov_t <= 15 * 8760])
  zdet <- add_interp_z(cmap, "c08", 10)
  addr("Residual function", "AD >= 5 y: residual glucocorticoid production (%)", 100 * mean(fin$ZF[long] > zdet), 30.2, 20, 40, "pred", "Saevik 2020 PMID 32392298")
  addr("Residual function", "AD >= 5 y: residual mineralocorticoid production (%)", 100 * mean(fin$ZG[long] > zdet), 13.5, 5, 22, "pred", "Saevik 2020")
  # tetracosactide in established AD (Gan 2014) and rituximab + tetracosactide in new onset (Napier 2020)
  ids <- fin$ID[long]
  base_vp <- vp[vp$ID %in% ids, ]
  regen <- function(vprow, z0, reg, wk) {
    p <- list(KTP = vprow$KTP, KTD = vprow$KTD, KAG = vprow$KAG, ZF0 = z0, ZG0 = z0 / 3)
    i1 <- add_burnin(mod, p, STD, 10)
    o <- add_run(mod, p, reg, days = wk * 7, init = i1, delta = 24 * 7)
    o$ZF
  }
  set.seed(3)
  gid <- sample(nrow(base_vp), min(40, nrow(base_vp)))
  gan <- sapply(gid, function(i) { z0 <- fin$ZF[fin$ID == base_vp$ID[i]]
    zz <- regen(base_vp[i, ], max(z0, 1e-4), c(STD, list(tcs_depot = c(0, 20))), 20); max(add_syn_from_z(cmap, zz)) })
  addr("Regeneration", "Depot tetracosactide 20 wk, established AD: peak cortisol > 400 (%)", 100 * mean(gan > 400), 15, 0, 30, "pred", "Gan 2014 PMID 24170102 (2/13)")
  nap <- t(sapply(gid, function(i) { z0 <- exp(runif(1, log(0.012), log(0.25)))
    zz <- regen(base_vp[i, ], z0, c(STD, list(rtx = 0, tcs_depot = c(0, 12))), 72)
    s0 <- add_syn_from_z(cmap, z0); sy <- add_syn_from_z(cmap, zz)
    c(any550 = any(sy[1:49] > 550), incr = max(sy[2:49]) > s0 * 1.1, resid72 = sy[length(sy)] > 26) }))
  addr("Regeneration", "Rituximab + tetracosactide, new onset: Synacthen > 550 by wk 48 (%)", 100 * mean(nap[, "any550"]), 0, 0, 10, "pred", "Napier 2020 PMID 31863094 (0/13)")
  addr("Regeneration", "Rituximab + tetracosactide: any rise in stimulated cortisol (%)", 100 * mean(nap[, "incr"]), 54, 30, 80, "pred", "Napier 2020 (7/13)")
  addr("Regeneration", "Rituximab + tetracosactide: residual function at wk 72 (%)", 100 * mean(nap[, "resid72"]), 31, 10, 55, "pred", "Napier 2020 (4/13)")

  ## ---- Pigmentation -----------------------------------------------------------------------
  pg <- add_run(mod, FROZEN, STD, days = 120, init = u0, delta = 24)
  m0 <- u0$MEL; m90 <- pg$MEL[pg$time == 90 * 24]
  addr("Pigmentation", "Hyperpigmentation excess remaining after 3 months of treatment (%)", 100 * (m90 - 1) / (m0 - 1), 25, 0, 50, "pred", "Husebye 2021 (fades over months)")

  tab <- do.call(rbind, R)
  if (write) write.csv(tab, file.path(if (file.exists("add_mrgsolve_model.R")) "." else "addisons-disease", "add_calibration.csv"), row.names = FALSE)
  if (verbose) { print(tab[, c("group", "what", "model", "target", "lo", "hi", "pass")], right = FALSE)
    cat(sprintf("\n%d / %d targets within range\n", sum(tab$pass), nrow(tab))) }
  invisible(tab)
}

# -----------------------------------------------------------------------------
# Script entry: Rscript add_mrgsolve_model.R  -> validation + scenario summary
# -----------------------------------------------------------------------------
add_scenario_summary <- function(mod = add_load()) {
  do.call(rbind, lapply(names(add_scenarios), function(k) {
    o <- add_scenario(mod, k)
    dl <- add_day(o, floor(max(o$time) / 24) - 1)
    data.frame(scenario = k, label = add_scenarios[[k]]$label,
               cort08 = round(dl$CORT_T[which.min(abs(dl$CLOCK - 8))]), acth07 = round(dl$ACTH_P[which.min(abs(dl$CLOCK - 6.9))]),
               GR_exposure = round(mean(dl$GR_EFF), 2), Na = round(mean(dl$SNA_P), 1), K = round(mean(dl$K_P), 2),
               MAP = round(mean(dl$MAP_P)), renin = round(mean(dl$PRC)), DHEAS = round(mean(dl$DHEAS_C), 2),
               P_crisis = signif(max(o$P_CRISIS), 2), ZF_end = signif(tail(o$ZF, 1), 2))
  }))
}

if (sys.nframe() == 0L && !interactive()) {
  mod <- add_load()
  t0 <- Sys.time()
  add_validate(mod)
  print(add_scenario_summary(mod), right = FALSE)
  cat("elapsed:", format(Sys.time() - t0), "\n")
}
