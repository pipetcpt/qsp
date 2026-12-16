################################################################################
# Cushing's Syndrome QSP Model (v2) - mrgsolve
# 쿠싱 증후군 정량적 시스템 약리학 모델
#
# Disease  : Cushing's syndrome / Cushing's disease (CS / CD)
# States   : 39 ODE compartments, time axis in HOURS
# Drug PK  : pasireotide SC, ketoconazole, metyrapone, osilodrostat,
#            mifepristone, cabergoline, dexamethasone (diagnostic),
#            hydrocortisone (replacement)
# Surgery  : transsphenoidal adenomectomy, bilateral adrenalectomy
#
# This file replaces the v1 model, which (a) never parsed - its `[PARAM]
# @annotated` block used `name = value : description` instead of the
# `name : value : description` that mrgsolve requires - and (b), once patched
# to compile, drove untreated Cushing's disease to free cortisol 0.18 ug/dL
# and ACTH 1.8 pg/mL within a week (i.e. Addison's disease), with muscle
# 24 -> 0.6 kg and a bone T-score falling linearly for ever.
# See cs_validation_report.md for the full defect list.
#
# ---------------------------------------------------------------------------
# Calibration anchors (all PMIDs verified in cs_references.md)
#   Physiology
#     - cortisol production rate 9-11 mg/day; MCR ~ 4-5 L/h  (Esteban 1991)
#     - free fraction rises from ~4-5 % to 15-20 % as CBG saturates
#       (Lewis 2005; Hamrahian 2004)
#     - UFC reference < 50 ug/24 h; LNSC < 4 nmol/L (Nieman 2008 guideline)
#     - plasma ACTH 10-46 pg/mL, t1/2 ~ 10 min
#   Trials
#     - Colao 2012 NEJM      pasireotide 600/900 ug BID: mUFC <= ULN at
#                            month 6 in 14.6 % / 26.3 %; median mUFC -47.9 %;
#                            hyperglycaemia-related AEs 72.8 %
#     - Pivonello 2020 LDE   osilodrostat LINC 3: 53 % complete response at
#                            week 24 (ITT), 86 % vs 29 % maintained response
#                            in the randomised withdrawal
#     - Castinetti 2014 JCEM ketoconazole: UFC normalised in 49.3 %
#     - Verhelst 1991 ClinEn metyrapone: mean cortisol controlled in ~75 %
#     - Fleseriu 2012 JCEM   mifepristone SEISMIC: 60 % glucose responders,
#                            38 % hypertension responders, ACTH/cortisol rise
#     - Pivonello 2009 JCEM  cabergoline: ~40 % early, ~30 % sustained control
#     - Petersenn 2015 Pit.  TSS remission 70-90 %, recurrence ~20 % at 5 y
#   PK
#     - pasireotide 600 ug SC: Cmax ~ 10 ng/mL, t1/2 ~ 12 h, CL/F ~ 7.6 L/h
#     - ketoconazole 400 mg:   Cmax ~ 6 ug/mL, Tmax 1-2 h, t1/2 ~ 2-3 h
#     - metyrapone 750 mg:     Cmax ~ 4 ug/mL, Tmax ~ 1 h, t1/2 ~ 2 h
#     - osilodrostat 5 mg:     Cmax ~ 0.08 ug/mL, Tmax ~ 1 h, t1/2 ~ 4 h
#     - mifepristone 600 mg:   Cmax ~ 2 ug/mL, Tmax ~ 2 h, long terminal t1/2
#     - dexamethasone 1 mg:    Cmax ~ 8 ng/mL, t1/2 ~ 4 h
################################################################################

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ============================================================
# MODEL
# ============================================================

cs_code <- '
[PROB]
Cushing syndrome QSP model v2. Time in hours. Cortisol in ug/dL.

[PARAM] @annotated
// ---------- aetiology switches -------------------------------------------
CS_TYPE   : 1   : 0 normal, 1 Cushing disease, 2 ectopic ACTH, 3 adrenal adenoma, 4 adrenal carcinoma
TUMOR0    : 1   : tumour burden at t=0 (relative units)
RESIST    : 45  : glucocorticoid feedback resistance of the tumour (fold)
KTG       : 0   : tumour growth rate (1/h; >0 only for carcinoma / regrowth)
TMAX_T    : 4.0 : tumour carrying capacity (relative units)
TSURG     : 1e7 : time of pituitary surgery (h)
RESECT    : 0.9 : fraction of tumour removed at surgery
TADX      : 1e7 : time of bilateral adrenalectomy (h)

// ---------- hypothalamus --------------------------------------------------
KCRH_S    : 0.60 : CRH synthesis rate (pmol/L/h)
KCRH_D    : 1.00 : CRH degradation (1/h)
CIRC_A    : 3.00 : circadian amplitude of CRH drive
CIRC_B    : 0.15 : non-circadian floor of CRH drive
CIRC_K    : 4.0  : sharpness of the morning CRH burst
CIRC_P    : 7.0  : clock hour of peak CRH drive (h)
IC50_CRH  : 0.35 : free cortisol equivalents giving 50 % CRH suppression (ug/dL)
NH_CRH    : 2.0  : Hill coefficient, CRH feedback

// ---------- pituitary corticotrophs --------------------------------------
KA_NORM   : 840  : ACTH secretion by normal corticotrophs (pg/mL/h per pmol/L CRH)
KA_TUM    : 520  : ACTH secretion by tumour corticotrophs (pg/mL/h per unit mass)
FCRH_T    : 0.55 : CRH-independent fraction of tumour ACTH secretion
IC50_PIT  : 0.35 : free cortisol equivalents giving 50 % corticotroph suppression (ug/dL)
NH_PIT    : 2.5  : Hill coefficient, corticotroph feedback
KA_EL     : 4.2  : plasma ACTH elimination (1/h; t1/2 ~ 10 min)
// chronic glucocorticoid excess atrophies the NON-tumorous corticotrophs;
// their slow recovery is why patients are adrenally insufficient for months
// after a curative adenomectomy
KCN       : 0.00048 : normal corticotroph trophic turnover (1/h; t1/2 ~ 60 d)
IC50_CN   : 0.50 : GR output excess halving normal corticotroph mass
CN_MIN    : 0.05 : irreducible normal corticotroph mass (fraction)

// ---------- adrenal cortex ------------------------------------------------
VMAX_F    : 11.6 : maximal cortisol secretion (ug/dL/h at ADR = 1)
KM_ACTH   : 35.0 : ACTH for half-maximal cortisol secretion (pg/mL)
NH_ACTH   : 1.6  : Hill coefficient, ACTH -> cortisol
KADR      : 0.0012 : adrenal trophic turnover (1/h; t1/2 ~ 24 d)
ACTH_N    : 19.0 : reference (eucortisolaemic) plasma ACTH (pg/mL)
KTR_ADR   : 30.0 : ACTH for half-maximal adrenal trophic drive (pg/mL)
ADR_MIN   : 0.08 : residual adrenal mass with no ACTH (fraction)
FAUT_ADR  : 14.0 : ACTH-independent cortisol output of an adrenal tumour (ug/dL/h per unit mass)
VDOC      : 48.0 : DOC secretion scale (ng/dL/h at ADR = 1)
FDOC_B    : 0.30 : DOC leaving the adrenal without 11-beta-hydroxylation
KEL_DOC   : 0.55 : DOC elimination (1/h)
KEL_S     : 1.20 : 11-deoxycortisol elimination (1/h)
VDHEA     : 0.95 : DHEAS synthesis scale (ug/dL/h)
KEL_DHEA  : 0.009 : DHEAS elimination (1/h; t1/2 ~ 3 d)

// ---------- cortisol distribution, binding, clearance ---------------------
CBG_TOT   : 25.4 : CBG binding capacity (ug/dL equivalent)
KD_CBG    : 1.10 : CBG dissociation constant (ug/dL)
K_ALB     : 0.42 : albumin-bound / free cortisol ratio
CL_FREE   : 118  : clearance referenced to FREE cortisol (L/h)
VD_F      : 13.0 : cortisol distribution volume (L)
CL_REN    : 0.280 : renal clearance of free cortisol into urine (L/h)
F_SAL     : 0.60 : salivary / plasma free cortisol ratio (11b-HSD2 in saliva)

// ---------- glucocorticoid receptor ---------------------------------------
KS_GR     : 2.0  : GR synthesis rate (1/h)
KD_GR     : 2.0  : free GR degradation (1/h)
KON_GR    : 3.6  : GR association (1/h per ug/dL free cortisol)
KT_GR     : 1.2  : translocation of the GR complex to the nucleus (1/h)
KRE_GR    : 0.55 : nuclear GR recycling (1/h)
RF_GR     : 0.85 : fraction of recycled receptor returned to cytosol
KS_MRNA   : 1.0  : GR mRNA synthesis (1/h)
KD_MRNA   : 1.0  : GR mRNA degradation (1/h)
IC50_MRNA : 2.4  : nuclear GR giving 50 % receptor down-regulation
KGRO      : 0.14 : GR transcriptional output turnover (1/h; t1/2 ~ 5 h)
GRN_REF   : 0.83 : nuclear GR at the healthy set point (normalises GRO to 1)
DEX_POT   : 26.0 : dexamethasone potency relative to cortisol (per ug/dL)
KI_MIF    : 2.00 : mifepristone Ki at GR (ug/mL, apparent on total drug)
// mifepristone also binds MR, but far more weakly than GR, so it only partly
// offsets the mineralocorticoid effect of the cortisol rise it provokes
// (SEISMIC: hypokalaemia in ~44 %, yet 38 % had a blood-pressure response)
KI_MIF_MR : 6.00 : mifepristone apparent Ki at MR (ug/mL)

// ---------- mineralocorticoid arm ----------------------------------------
KM_HSD2   : 1.25 : free cortisol for half-saturation of renal 11b-HSD2 (ug/dL)
POT_DOC   : 0.002 : MR potency of DOC relative to cortisol (per ng/dL)
K_MR      : 1.20 : MR half-activation constant (ug/dL cortisol equivalents)
MR_REF    : 0.0625 : MR activation at the healthy set point (reference)
KBP       : 0.012 : systolic BP turnover (1/h)
SBP0      : 118  : systolic BP with no excess MR or GR drive (mmHg)
SBP_MR    : 60.0 : maximal MR contribution to systolic BP (mmHg)
SBP_GR    : 9.0  : GR (non-MR) contribution to systolic BP (mmHg per unit GRO excess)
KK        : 0.030 : serum potassium turnover (1/h)
K0        : 4.25 : serum potassium with no MR excess (mmol/L)
K_MR_K    : 1.35 : maximal MR-driven fall in potassium (mmol/L)

// ---------- metabolic arm -------------------------------------------------
KSI       : 0.0035 : insulin-sensitivity turnover (1/h; t1/2 ~ 8 d)
IC50_SI   : 0.90 : GRO excess halving insulin sensitivity
GLU0      : 5.1  : fasting glucose set point (mmol/L)
KGLU      : 0.55 : glucose turnover (1/h)
HGP_GR    : 0.60 : hepatic glucose output per unit GRO excess
INS0      : 7.5  : fasting insulin set point (uU/mL)
KINS      : 1.1  : insulin turnover (1/h)
NH_ISR    : 2.0  : Hill coefficient, glucose -> insulin secretion
EMAX_PASI : 0.62 : maximal pasireotide suppression of insulin secretion
EC50_PASI : 4.0  : pasireotide concentration for half of that (ng/mL)
KA1C      : 0.0012 : HbA1c turnover (1/h; t1/2 ~ 24 d)

VAT0      : 2.8  : visceral fat with no GR excess (kg)
KVAT      : 0.0018 : visceral fat turnover (1/h)
VAT_GR    : 2.3  : maximal GR-driven visceral fat gain (kg)
IC50_VAT  : 1.1  : GRO excess for half-maximal visceral fat gain
LBM0      : 30.0 : appendicular + trunk lean mass with no GR excess (kg)
KLBM      : 0.0011 : lean mass turnover (1/h)
LBM_GR    : 0.28 : maximal fractional lean-mass loss
IC50_LBM  : 1.4  : GRO excess for half-maximal lean-mass loss
BMD0      : 0.0  : lumbar spine T-score with no GR excess
KBMD      : 0.00011 : bone turnover (1/h; t1/2 ~ 9 months)
BMD_GR    : 2.6  : maximal GR-driven fall in T-score
IC50_BMD  : 1.3  : GRO excess for half-maximal bone loss
LY0       : 2.1  : lymphocyte count with no GR excess (10^9/L)
KLY       : 0.09 : lymphocyte turnover (1/h)
IC50_LY   : 0.9  : GRO excess halving the lymphocyte count

// ---------- drug PK -------------------------------------------------------
// pasireotide SC (2-cmt, amounts in ug, concentration ng/mL)
KA_PAS    : 1.4  : pasireotide SC absorption (1/h)
F_PAS     : 0.92 : pasireotide SC bioavailability
CL_PAS    : 7.6  : pasireotide CL/F (L/h)
V1_PAS    : 42.0 : pasireotide central volume (L)
Q_PAS     : 6.0  : pasireotide intercompartmental clearance (L/h)
V2_PAS    : 65.0 : pasireotide peripheral volume (L)
EMAX_PAS  : 0.68 : maximal pasireotide suppression of ACTH secretion
EC50_PAS  : 3.0  : pasireotide EC50 for ACTH suppression (ng/mL)
NH_PAS    : 1.4  : Hill coefficient, pasireotide

// ketoconazole (amounts in mg, concentration ug/mL)
KA_KET    : 1.3  : ketoconazole absorption (1/h)
F_KET     : 0.55 : ketoconazole bioavailability
CL_KET    : 10.5 : ketoconazole CL/F (L/h)
V_KET     : 30.0 : ketoconazole volume (L)
EMAX_KET  : 0.94 : maximal ketoconazole inhibition of steroidogenesis
IC50_KET  : 0.65 : ketoconazole IC50 (ug/mL)
NH_KET    : 1.5  : Hill coefficient, ketoconazole
KET_HEP   : 0.055 : hepatotoxicity hazard scale (per ug/mL per 1000 h)

// metyrapone (amounts in mg, concentration ug/mL)
KA_MET    : 2.2  : metyrapone absorption (1/h)
F_MET     : 0.60 : metyrapone bioavailability
CL_MET    : 38.5 : metyrapone CL/F (L/h)
V_MET     : 110  : metyrapone volume (L)
EMAX_MET  : 0.92 : maximal metyrapone inhibition of CYP11B1
IC50_MET  : 0.68 : metyrapone IC50 (ug/mL)
NH_MET    : 1.2  : Hill coefficient, metyrapone

// osilodrostat (amounts in mg, concentration ug/mL)
KA_OSI    : 1.6  : osilodrostat absorption (1/h)
F_OSI     : 0.80 : osilodrostat bioavailability
CL_OSI    : 8.70 : osilodrostat CL/F (L/h)
V_OSI     : 50.0 : osilodrostat volume (L)
EMAX_OSI  : 0.93 : maximal osilodrostat inhibition of CYP11B1
IC50_OSI  : 0.030 : osilodrostat IC50 at CYP11B1 (ug/mL)
NH_OSI    : 1.3  : Hill coefficient, osilodrostat
FB2_OSI   : 1.8  : CYP11B2 / CYP11B1 potency ratio of osilodrostat

// mifepristone (amounts in mg, concentration ug/mL)
KA_MIF    : 0.75 : mifepristone absorption (1/h)
F_MIF     : 0.65 : mifepristone bioavailability
CL_MIF    : 6.5  : mifepristone CL/F (L/h)
V_MIF     : 480  : mifepristone volume (L)

// cabergoline (amounts in mg, concentration ng/mL)
KA_CAB    : 0.35 : cabergoline absorption (1/h)
F_CAB     : 0.60 : cabergoline bioavailability
CL_CAB    : 55.0 : cabergoline CL/F (L/h)
V_CAB     : 3600 : cabergoline volume (L)
EMAX_CAB  : 0.52 : maximal cabergoline suppression of ACTH secretion
EC50_CAB  : 0.030 : cabergoline EC50 (ng/mL)

// dexamethasone (amounts in mg, concentration ng/mL)
KA_DEX    : 1.8  : dexamethasone absorption (1/h)
F_DEX     : 0.80 : dexamethasone bioavailability
CL_DEX    : 15.5 : dexamethasone CL/F (L/h)
V_DEX     : 95.0 : dexamethasone volume (L)

// hydrocortisone replacement (amounts in mg -> cortisol pool)
KA_HC     : 1.5  : hydrocortisone absorption (1/h)
F_HC      : 0.95 : hydrocortisone bioavailability

[CMT] @annotated
CRH     : hypothalamic CRH drive (pmol/L)
ACTH    : plasma ACTH (pg/mL)
CORTN   : normal corticotroph functional mass (relative, 1 = normal)
ADR     : adrenal cortex mass (relative, 1 = normal)
TUMOR   : tumour burden (relative units)
FT      : plasma total cortisol (ug/dL)
S11D    : plasma 11-deoxycortisol (ug/dL)
DOC     : plasma 11-deoxycorticosterone (ng/dL)
DHEAS   : plasma DHEAS (ug/dL)
UFCACC  : cumulative urinary free cortisol (ug)
GRC     : cytosolic free GR (relative units)
GRN     : nuclear activated GR (relative units)
GRMRNA  : GR mRNA (relative units)
GRO     : GR transcriptional output (relative, 1 = normal)
SI      : insulin sensitivity (relative, 1 = normal)
GLU     : plasma glucose (mmol/L)
INS     : plasma insulin (uU/mL)
A1C     : HbA1c (percent)
VAT     : visceral adipose tissue (kg)
LBM     : lean body mass (kg)
BMD     : lumbar spine T-score
LYMPH   : lymphocyte count (10^9/L)
SBP     : systolic blood pressure (mmHg)
KSER    : serum potassium (mmol/L)
HEPTOX  : cumulative ketoconazole hepatic injury index
PAS_SC  : pasireotide SC depot (ug)
PAS_C   : pasireotide central (ug)
PAS_P   : pasireotide peripheral (ug)
KET_G   : ketoconazole gut (mg)
KET_C   : ketoconazole central (mg)
MET_G   : metyrapone gut (mg)
MET_C   : metyrapone central (mg)
OSI_G   : osilodrostat gut (mg)
OSI_C   : osilodrostat central (mg)
MIF_G   : mifepristone gut (mg)
MIF_C   : mifepristone central (mg)
CAB_G   : cabergoline gut (mg)
CAB_C   : cabergoline central (mg)
DEX_G   : dexamethasone gut (mg)
DEX_C   : dexamethasone central (mg)
HC_G    : hydrocortisone gut (mg)

[GLOBAL]
// free cortisol from total: saturable CBG + linear albumin binding
double cs_free(double tot, double cbg, double kd, double kalb) {
  if(tot <= 0.0) return 0.0;
  double A = 1.0 + kalb;
  double B = A*kd + cbg - tot;
  double C = -kd*tot;
  double disc = B*B - 4.0*A*C;
  if(disc < 0.0) disc = 0.0;
  return (-B + sqrt(disc)) / (2.0*A);
}
double hillf(double c, double ic50, double n, double emax) {
  if(c <= 0.0) return 0.0;
  double cn = pow(c, n), kn = pow(ic50, n);
  return emax * cn / (kn + cn);
}

// shared derived quantities (declared here, assigned in $ODE and $TABLE)
//__CS_DECL__

[MAIN]
// (intentionally empty - the state-dependent algebra lives in $ODE)

[ODE]
//__CS_DERIVED__

// ===================== hypothalamus - pituitary - adrenal =================
dxdt_CRH   = KCRH_S * CIRC * FB_CRH - KCRH_D * CRH;
dxdt_ACTH  = ACTH_SEC - KA_EL * ACTH;
dxdt_CORTN = KCN * (CN_TGT - CORTN);

dxdt_TUMOR = KTG * TUMOR * (1.0 - TUMOR/TMAX_T)
           - SRG * (TUMOR - TUMOR0*(1.0-RESECT))
           - ((CS_TYPE >= 3) ? ADXs : 0.0) * TUMOR;

dxdt_ADR   = KADR * (ADR_TGT - ADR) - ADXs * ADR;

// ===================== adrenal steroids ===================================
dxdt_FT    = RCORT - CL_FREE * F_FREE / VD_F + KA_HC * F_HC * HC_G * 100.0 / VD_F;
dxdt_S11D  = RS11D - KEL_S * S11D;
dxdt_DOC   = RDOC  - KEL_DOC * DOC;
dxdt_DHEAS = VDHEA * ADR * ACTH_DRV * BLK_UP - KEL_DHEA * DHEAS;
dxdt_UFCACC = CL_REN * F_FREE * 10.0;     // ug/h  (ug/dL * L/h * 10 dL/L)

// ===================== glucocorticoid receptor ============================
dxdt_GRC    = KS_GR * GRMRNA - KON_GR * DRIVE * GRC - KD_GR * GRC + RF_GR * KRE_GR * GRN;
dxdt_GRN    = KON_GR * DRIVE * GRC * KT_GR/(KT_GR + KRE_GR) - KRE_GR * GRN;
dxdt_GRMRNA = KS_MRNA * (1.0 - GRN/(IC50_MRNA + GRN)) - KD_MRNA * GRMRNA;
dxdt_GRO    = KGRO * (GRN/GRN_REF - GRO);

// ===================== metabolic ==========================================
double SI_TGT = 1.0 / (1.0 + GRO_EX/IC50_SI + 0.12*(VAT - VAT0));
dxdt_SI  = KSI * (SI_TGT - SI);

double HGP = KGLU * GLU0 * (1.0 + HGP_GR * GRO_EX);
dxdt_GLU = HGP - KGLU * GLU * (0.35 + 0.65 * SI * INS/INS0);

double E_PASI = (C_PAS > 0.0) ? EMAX_PASI * C_PAS/(EC50_PASI + C_PAS) : 0.0;
double ISR = INS0 * pow(GLU/GLU0, NH_ISR) / SI * (1.0 - E_PASI);
dxdt_INS = KINS * (ISR - INS);

double A1C_TGT = (18.0*GLU + 46.7)/28.7;
dxdt_A1C = KA1C * (A1C_TGT - A1C);

dxdt_VAT = KVAT * (VAT0 + VAT_GR*GRO_EX/(IC50_VAT + GRO_EX) - VAT);
dxdt_LBM = KLBM * (LBM0 * (1.0 - LBM_GR*GRO_EX/(IC50_LBM + GRO_EX)) - LBM);
dxdt_BMD = KBMD * (BMD0 - BMD_GR*GRO_EX/(IC50_BMD + GRO_EX) - BMD);
dxdt_LYMPH = KLY * (LY0/(1.0 + GRO_EX/IC50_LY) - LYMPH);

// ===================== cardiovascular / electrolytes ======================
dxdt_SBP  = KBP * (SBP0 + SBP_MR*MR_EX + SBP_GR*GRO_EX - SBP);
dxdt_KSER = KK  * (K0 - K_MR_K*MR_EX - KSER);

// ===================== safety =============================================
dxdt_HEPTOX = KET_HEP * C_KET;

// ===================== drug PK ============================================
dxdt_PAS_SC = -KA_PAS * PAS_SC;
dxdt_PAS_C  =  KA_PAS * F_PAS * PAS_SC - (CL_PAS + Q_PAS)/V1_PAS * PAS_C + Q_PAS/V2_PAS * PAS_P;
dxdt_PAS_P  =  Q_PAS/V1_PAS * PAS_C - Q_PAS/V2_PAS * PAS_P;

dxdt_KET_G = -KA_KET * KET_G;
dxdt_KET_C =  KA_KET * F_KET * KET_G - CL_KET/V_KET * KET_C;

dxdt_MET_G = -KA_MET * MET_G;
dxdt_MET_C =  KA_MET * F_MET * MET_G - CL_MET/V_MET * MET_C;

dxdt_OSI_G = -KA_OSI * OSI_G;
dxdt_OSI_C =  KA_OSI * F_OSI * OSI_G - CL_OSI/V_OSI * OSI_C;

dxdt_MIF_G = -KA_MIF * MIF_G;
dxdt_MIF_C =  KA_MIF * F_MIF * MIF_G - CL_MIF/V_MIF * MIF_C;

dxdt_CAB_G = -KA_CAB * CAB_G;
dxdt_CAB_C =  KA_CAB * F_CAB * CAB_G - CL_CAB/V_CAB * CAB_C;

dxdt_DEX_G = -KA_DEX * DEX_G;
dxdt_DEX_C =  KA_DEX * F_DEX * DEX_G - CL_DEX/V_DEX * DEX_C;

dxdt_HC_G  = -KA_HC * HC_G;

[TABLE]
//__CS_DERIVED__

capture cortisol_total = FT;
capture cortisol_free  = F_FREE;
capture free_fraction  = FU;
capture LNSC_nmol      = F_FREE * 27.59 * F_SAL;
capture ACTH_pg        = ACTH;
capture S11D_ugdL      = S11D;
capture DOC_ngdL       = DOC;
capture DHEAS_ugdL     = DHEAS;
capture UFC_cum        = UFCACC;
capture adrenal_mass   = ADR;
capture tumour         = TUMOR;
capture GR_nuclear     = GRN;
capture GR_output      = GRO;
capture glucose        = GLU;
capture insulin        = INS;
capture insulin_sens   = SI;
capture hba1c          = A1C;
capture vat_kg         = VAT;
capture lbm_kg         = LBM;
capture bmd_T          = BMD;
capture lymph          = LYMPH;
capture sbp            = SBP;
capture potassium      = KSER;
capture hep_index      = HEPTOX;
capture mr_activation  = MR_ACT;
capture mr_excess      = MR_EX;
capture corticotrophs  = CORTN;
capture pas_ngmL       = C_PAS;
capture keto_ugmL      = C_KET;
capture mety_ugmL      = C_MET;
capture osi_ugmL       = C_OSI;
capture mife_ugmL      = C_MIF;
capture cab_ngmL       = C_CAB;
capture dex_ngmL       = C_DEX;
capture E_acth_pas     = E_PAS;
capture E_11b_block    = 1.0 - BLK_11B;
capture E_up_block     = E_KET;
'

# The derived-quantity block.  mrgsolve hoists `double` declarations into a
# namespace shared by $ODE and $TABLE, so the names are declared once in
# $GLOBAL and merely assigned here; the same text is spliced into both
# blocks and can therefore never drift apart.
cs_derived_decl <- paste0("double ", paste(c(
  "C_PAS",
  "C_KET",
  "C_MET",
  "C_OSI",
  "C_MIF",
  "C_CAB",
  "C_DEX",
  "F_FREE",
  "FU",
  "E_PAS",
  "E_CAB",
  "E_KET",
  "E_MET",
  "E_OSI",
  "E_OSI2",
  "BLK_UP",
  "BLK_11B",
  "BLK_B2",
  "AGON",
  "OCC",
  "OCC_MR",
  "DRIVE",
  "FB_CRH",
  "FB_PIT",
  "FB_TUM",
  "t_hr",
  "CIRC",
  "PIT_TUM",
  "ECT_TUM",
  "ADR_TUM",
  "SEC_PIT",
  "SEC_ECT",
  "ACTH_SEC",
  "ADR_TGT",
  "ACTH_DRV",
  "V_PRE",
  "RCORT",
  "RS11D",
  "RDOC",
  "SPILL",
  "MR_LIG",
  "MR_ACT",
  "MR_EX",
  "GRO_EX",
  "CN_TGT",
  "SRG",
  "ADXs"
), collapse = ", "), ";")

cs_derived_block <- function(tnow) paste0(
  "// ---- derived quantities ------------------------------------------------\n",
  "// Everything below depends on the STATE, so it must be recomputed at every\n",
  "// derivative evaluation.  mrgsolve evaluates $MAIN only ONCE per output\n",
  "// record, so computing these there (as model v1 did) freezes free cortisol\n",
  "// and every drug effect between output times and destroys the solution.\n",
  "// The block is defined once in R and spliced into both $ODE and $TABLE, so\n",
  "// the two can never drift apart.\n",
  "  C_PAS = PAS_C / V1_PAS;\n",
  "  C_KET = KET_C / V_KET;          /* mg/L == ug/mL */\n",
  "  C_MET = MET_C / V_MET;\n",
  "  C_OSI = OSI_C / V_OSI;\n",
  "  C_MIF = MIF_C / V_MIF;\n",
  "  C_CAB = 1000.0 * CAB_C / V_CAB; /* mg/L -> ng/mL */\n",
  "  C_DEX = 1000.0 * DEX_C / V_DEX;\n",
  "  F_FREE = cs_free(FT, CBG_TOT, KD_CBG, K_ALB);\n",
  "  FU = (FT > 1e-9) ? F_FREE/FT : 0.0;\n",
  "  E_PAS = hillf(C_PAS, EC50_PAS, NH_PAS, EMAX_PAS);\n",
  "  E_CAB = (C_CAB > 0.0) ? EMAX_CAB * C_CAB/(EC50_CAB + C_CAB) : 0.0;\n",
  "  E_KET = hillf(C_KET, IC50_KET, NH_KET, EMAX_KET);\n",
  "  E_MET = hillf(C_MET, IC50_MET, NH_MET, EMAX_MET);\n",
  "  E_OSI = hillf(C_OSI, IC50_OSI, NH_OSI, EMAX_OSI);\n",
  "  E_OSI2 = hillf(C_OSI, IC50_OSI/FB2_OSI, NH_OSI, EMAX_OSI);\n",
  "  BLK_UP = 1.0 - E_KET;\n",
  "  BLK_11B = (1.0 - E_MET) * (1.0 - E_OSI);\n",
  "  BLK_B2 = (1.0 - E_MET) * (1.0 - E_OSI2);\n",
  "  AGON = F_FREE + DEX_POT * C_DEX / 10.0;  /* ng/mL -> ug/dL */\n",
  "  OCC = 1.0 / (1.0 + C_MIF / KI_MIF);\n",
  "  DRIVE = AGON * OCC;\n",
  "  GRO_EX = (GRO > 1.0) ? (GRO - 1.0) : 0.0;\n",
  "  CN_TGT = CN_MIN + (1.0 - CN_MIN)/(1.0 + GRO_EX/IC50_CN);\n",
  "  FB_CRH = 1.0 / (1.0 + pow(DRIVE/IC50_CRH, NH_CRH));\n",
  "  FB_PIT = 1.0 / (1.0 + pow(DRIVE/IC50_PIT, NH_PIT));\n",
  "  FB_TUM = 1.0 / (1.0 + pow(DRIVE/(IC50_PIT*RESIST), NH_PIT));\n",
  "  t_hr = fmod(", tnow, ", 24.0);\n",
  "  CIRC = CIRC_B + CIRC_A\n",
  "    * pow(0.5*(1.0+cos(2.0*M_PI*(t_hr - CIRC_P)/24.0)), CIRC_K);\n",
  "  PIT_TUM = (CS_TYPE == 1) ? TUMOR : 0.0;\n",
  "  ECT_TUM = (CS_TYPE == 2) ? TUMOR : 0.0;\n",
  "  ADR_TUM = (CS_TYPE >= 3) ? TUMOR : 0.0;\n",
  "  SEC_PIT = KA_NORM * CORTN * CRH * FB_PIT\n",
  "                 + KA_TUM * PIT_TUM * (FCRH_T + (1.0-FCRH_T)*CRH/0.30)*FB_TUM;\n",
  "  SEC_ECT = KA_TUM * 4.0 * ECT_TUM;\n",
  "  ACTH_SEC = (SEC_PIT + SEC_ECT) * (1.0 - E_PAS) * (1.0 - E_CAB);\n",
  "  ADR_TGT = ADR_MIN + (1.0 - ADR_MIN)\n",
  "                 * (ACTH/(KTR_ADR + ACTH)) / (ACTH_N/(KTR_ADR + ACTH_N));\n",
  "  ACTH_DRV = pow(ACTH, NH_ACTH)\n",
  "                  / (pow(KM_ACTH, NH_ACTH) + pow(ACTH, NH_ACTH));\n",
  "  V_PRE = VMAX_F * ADR * ACTH_DRV * BLK_UP\n",
  "               + FAUT_ADR * ADR_TUM * BLK_UP;\n",
  "  RCORT = V_PRE * BLK_11B;\n",
  "  RS11D = V_PRE * (1.0 - BLK_11B);\n",
  "  RDOC = VDOC * ADR * ACTH_DRV * BLK_UP\n",
  "               * (FDOC_B + (1.0-FDOC_B)*(1.0 - BLK_B2));\n",
  "  SPILL = F_FREE * F_FREE / (KM_HSD2 + F_FREE);\n",
  "  OCC_MR = 1.0 / (1.0 + C_MIF / KI_MIF_MR);\n",
  "  MR_LIG = (SPILL + POT_DOC*DOC) * OCC_MR;\n",
  "  MR_ACT = MR_LIG / (K_MR + MR_LIG);\n",
  "  MR_EX = (MR_ACT > MR_REF) ? (MR_ACT - MR_REF) : 0.0;\n",
  "  SRG = (", tnow, " >= TSURG && ", tnow, " < TSURG + 12.0) ? 5.0 : 0.0;\n",
  "  ADXs = (", tnow, " >= TADX) ? 5.0 : 0.0;\n"
)

cs_code <- sub("//__CS_DECL__", cs_derived_decl, cs_code, fixed = TRUE)
cs_code <- sub("//__CS_DERIVED__", cs_derived_block("SOLVERTIME"), cs_code, fixed = TRUE)
cs_code <- sub("//__CS_DERIVED__", cs_derived_block("TIME"), cs_code, fixed = TRUE)

cs_mod <- mcode("cushings_syndrome_qsp_v2", cs_code, quiet = TRUE)

# ============================================================
# BASELINE / STEADY STATE
# ============================================================
# The model has no closed-form fixed point (saturable binding, receptor
# down-regulation and the slow trophic loops are coupled) and the circadian
# drive means the attractor is a 24-hour limit cycle rather than a point.
# `cs_baseline()` integrates the autonomous system onto that cycle and returns
# the state at clock time 0, so every scenario starts from a genuine attractor
# OF ITS OWN PARAMETER SET - not from a hand-typed vector as in v1.

cs_seed <- c(
  CRH = 0.30, ACTH = 20, CORTN = 1.0, ADR = 1.0, TUMOR = 0, FT = 9, S11D = 0.5, DOC = 6,
  DHEAS = 180, UFCACC = 0, GRC = 1.0, GRN = 0.85, GRMRNA = 0.7, GRO = 1.0,
  SI = 1.0, GLU = 5.1, INS = 7.5, A1C = 5.1, VAT = 2.9, LBM = 29.7, BMD = 0,
  LYMPH = 2.0, SBP = 120, KSER = 4.2, HEPTOX = 0,
  PAS_SC = 0, PAS_C = 0, PAS_P = 0, KET_G = 0, KET_C = 0, MET_G = 0,
  MET_C = 0, OSI_G = 0, OSI_C = 0, MIF_G = 0, MIF_C = 0, CAB_G = 0,
  CAB_C = 0, DEX_G = 0, DEX_C = 0, HC_G = 0
)

cs_baseline <- function(pars = list(), years = 6, seed = cs_seed) {
  seed["TUMOR"] <- if (!is.null(pars$TUMOR0)) pars$TUMOR0 else 0
  m <- do.call(param, c(list(cs_mod), pars[setdiff(names(pars), "TUMOR")]))
  o <- m %>% init(as.list(seed)) %>%
    mrgsim(end = years * 8760, delta = 168, hmax = 1, maxsteps = 5e5) %>%
    as_tibble()
  v <- as.numeric(o[nrow(o), names(seed)])
  names(v) <- names(seed)
  v["UFCACC"] <- 0; v["HEPTOX"] <- 0
  v
}

#' Percentage drift of the key states over one further untreated year.
cs_drift <- function(init, pars = list()) {
  o <- cs_run(pars, init, NULL, days = 365, delta = 24)
  keys <- c("cortisol_total", "ACTH_pg", "adrenal_mass", "GR_output", "glucose",
            "vat_kg", "lbm_kg", "bmd_T", "sbp", "potassium", "lymph", "hba1c")
  tibble(state = keys,
         t0 = as.numeric(o[1, keys]),
         t1y = as.numeric(o[nrow(o), keys])) %>%
    mutate(drift_pct = 100 * (t1y - t0) / pmax(abs(t0), 1e-6))
}

# ============================================================
# SIMULATION HELPERS
# ============================================================

cs_run <- function(pars, init, events = NULL, days = 180, delta = 1,
                   label = NULL) {
  m <- do.call(param, c(list(cs_mod), pars)) %>% init(as.list(init))
  if (!is.null(events)) m <- m %>% ev(events)
  out <- m %>%
    mrgsim(end = days * 24, delta = delta, hmax = 0.25, maxsteps = 1e6) %>%
    as_tibble()
  if (!is.null(label)) out$scenario <- label
  out
}

#' 24-hour urinary free cortisol (ug/24 h).  UFCACC is the exact running
#' integral of renal free-cortisol excretion, so differencing it at 24-hour
#' marks gives the collection exactly - no resetting hack is needed.
cs_ufc <- function(sim) {
  sim %>%
    filter(abs(time %% 24) < 1e-9) %>%
    arrange(time) %>%
    mutate(day = time / 24, UFC = c(NA_real_, diff(UFC_cum))) %>%
    filter(!is.na(UFC)) %>%
    select(day, UFC)
}

#' Mean of a captured variable over the final `win` hours.
cs_tail <- function(sim, var, win = 24) {
  mean(sim[[var]][sim$time > max(sim$time) - win])
}

CS_ULN_UFC  <- 50     # ug/24 h, Nieman 2008 guideline reference range
CS_ULN_LNSC <- 4.0    # nmol/L

#' Build a repeated-dose event table.
cs_dose <- function(amt, cmt, ii, days, start = 0) {
  ev(time = start, amt = amt, cmt = cmt, ii = ii,
     addl = max(0, floor(days * 24 / ii) - 1))
}

# Dose compartments and the titration ladders used in the pivotal trials.
CS_DRUGS <- list(
  pasireotide  = list(cmt = "PAS_SC", ii = 12, ladder = c(600, 900)),
  ketoconazole = list(cmt = "KET_G",  ii = 12, ladder = c(200, 400, 600)),
  metyrapone   = list(cmt = "MET_G",  ii = 6,  ladder = c(250, 500, 750, 1000, 1500)),
  osilodrostat = list(cmt = "OSI_G",  ii = 12, ladder = c(2, 5, 10, 20, 30)),
  mifepristone = list(cmt = "MIF_G",  ii = 24, ladder = c(300, 600, 900, 1200)),
  cabergoline  = list(cmt = "CAB_G",  ii = 24, ladder = c(0.5, 1.0, 1.5))
)

#' Simulate a titrated course the way the pivotal trials ran it: fixed
#' reassessment blocks, step up one rung while mUFC is above the ULN and the
#' dose is tolerated, step down if cortisol falls below the lower limit.
#'
#' Returns the concatenated simulation plus the dose actually reached.
cs_titrate <- function(pars, init, drug, weeks = 24, block_wk = 2,
                       start_rung = 1, target = CS_ULN_UFC, delta = 1,
                       hypo_cortisol = 2.0, max_rung = NULL) {
  spec <- CS_DRUGS[[drug]]
  top <- length(spec$ladder)
  if (!is.null(max_rung)) top <- min(top, max_rung)
  top <- max(top, start_rung)
  rung <- start_rung
  state <- init
  t0 <- 0
  blocks <- list()
  nblk <- ceiling(weeks / block_wk)
  for (b in seq_len(nblk)) {
    days <- block_wk * 7
    evs <- cs_dose(spec$ladder[rung], spec$cmt, spec$ii, days)
    o <- cs_run(pars, state, evs, days = days, delta = delta)
    o$time <- o$time + t0
    o$dose <- spec$ladder[rung]
    blocks[[b]] <- o
    # carry the full state forward
    last <- o[nrow(o), names(cs_seed), drop = FALSE]
    state <- as.numeric(last[1, ]); names(state) <- names(cs_seed)
    t0 <- max(o$time)
    u <- cs_ufc(blocks[[b]] %>% mutate(time = time - (t0 - days * 24)))
    u_end <- mean(tail(u$UFC, 3))
    c_end <- cs_tail(o, "cortisol_total", 48)
    if (c_end < hypo_cortisol && rung > 1) {
      rung <- rung - 1
    } else if (u_end > target && rung < top) {
      rung <- rung + 1
    }
  }
  sim <- bind_rows(blocks)
  attr(sim, "final_dose") <- spec$ladder[rung]
  sim
}

# ============================================================
# VIRTUAL POPULATION
# ============================================================
# Variability is placed on the quantities the literature shows are variable:
# tumour ACTH output and its feedback resistance, adrenal responsiveness,
# cortisol clearance and binding, target-organ sensitivity, and each drug's
# apparent clearance.

cs_vpop <- function(n, seed = 20261216, type = 1, cv_scale = 1) {
  set.seed(seed)
  lv <- function(cv) exp(rnorm(n, 0, sqrt(log(1 + (cv * cv_scale)^2))))
  tibble(
    ID       = seq_len(n),
    CS_TYPE  = type,
    # disease severity: tumour burden and ACTH output per unit mass
    TUMOR0   = 1.0  * lv(0.90),
    RESIST   = pmax(4, 45 * lv(0.45)),
    KA_TUM   = 520  * lv(0.50),
    # adrenal and cortisol handling
    VMAX_F   = 11.6 * lv(0.15),
    KM_ACTH  = 35.0 * lv(0.20),
    CL_FREE  = 118  * lv(0.20),
    CBG_TOT  = 25.4 * lv(0.14),
    CL_REN   = 0.28 * lv(0.18),
    # target-organ sensitivity
    IC50_SI  = 0.90 * lv(0.30),
    K_MR     = 1.20 * lv(0.25),
    SBP0     = 118  * lv(0.07),
    GLU0     = 5.1  * lv(0.08),
    # drug disposition
    CL_PAS   = 7.6  * lv(0.35),
    CL_KET   = 10.5 * lv(0.45),
    CL_MET   = 38.5 * lv(0.40),
    CL_OSI   = 8.70 * lv(0.40),
    CL_MIF   = 6.5  * lv(0.45),
    CL_CAB   = 55.0 * lv(0.40),
    # target-site sensitivity: the main driver of partial response
    EC50_PAS = 3.00 * lv(0.50),
    IC50_KET = 0.65 * lv(0.50),
    IC50_MET = 0.68 * lv(0.45),
    IC50_OSI = 0.030 * lv(0.55),
    KI_MIF   = 2.00 * lv(0.40),
    EC50_CAB = 0.030 * lv(0.60),
    EMAX_PAS = pmin(0.95, 0.68 * lv(0.22)),
    EMAX_KET = pmin(0.98, 0.94 * lv(0.12)),
    EMAX_MET = pmin(0.99, 0.92 * lv(0.08)),
    EMAX_CAB = pmin(0.90, 0.52 * lv(0.45))
  ) %>%
    # Adverse events cap real-world titration: in LINC 3, Castinetti 2014 and
    # Verhelst 1991 a substantial minority never reach the dose their disease
    # would need.  MAXRUNG is each patient's tolerated ceiling on the ladder.
    mutate(MAXRUNG = pmax(1, pmin(5, stats::qgeom(stats::runif(n), 0.32) + 1)))
}

#' Simulate one arm of a virtual trial.
#'
#' @param drug  NULL for no treatment, otherwise a name in CS_DRUGS
#' @param fixed_dose  dose to hold constant; NULL means titrate
#' @param entry_uln screening criterion: the pivotal trials (PASPORT,
#'   LINC 3) enrolled only patients whose mean UFC was above 1.5 x ULN, so the
#'   virtual trial screens the pool the same way.  Because entry depends only
#'   on the untreated baseline, every arm that shares a `pop` enrols the same
#'   patients.
cs_vtrial <- function(n = 60, drug = NULL, weeks = 24, fixed_dose = NULL,
                      start_rung = 1, seed = 20261216, type = 1,
                      pop = NULL, override = list(), progress = FALSE,
                      entry_uln = 1.5) {
  pp <- if (is.null(pop)) cs_vpop(ceiling(n * 2.5), seed, type) else pop
  if (length(override)) for (nm in names(override)) pp[[nm]] <- override[[nm]]
  res <- list()
  screened <- 0
  for (i in seq_len(nrow(pp))) {
    if (length(res) >= n) break
    p <- as.list(pp[i, setdiff(names(pp), c("ID", "MAXRUNG"))])
    bl <- cs_baseline(p)
    base_sim <- cs_run(p, bl, NULL, days = 14, delta = 1)
    base_u <- mean(cs_ufc(base_sim)$UFC)
    screened <- screened + 1
    if (base_u < entry_uln * CS_ULN_UFC) next     # screening failure
    if (is.null(drug)) {
      o <- cs_run(p, bl, NULL, days = weeks * 7, delta = 1)
      dose_end <- 0
    } else if (!is.null(fixed_dose)) {
      spec <- CS_DRUGS[[drug]]
      o <- cs_run(p, bl, cs_dose(fixed_dose, spec$cmt, spec$ii, weeks * 7),
                  days = weeks * 7, delta = 1)
      dose_end <- fixed_dose
    } else {
      o <- cs_titrate(p, bl, drug, weeks = weeks, start_rung = start_rung,
                      max_rung = pp$MAXRUNG[i])
      dose_end <- attr(o, "final_dose")
    }
    u <- cs_ufc(o)
    res[[length(res) + 1]] <- tibble(
      ID = i,
      UFC_base = base_u,
      UFC_end  = mean(tail(u$UFC, 7)),
      dose_end = dose_end,
      cort_base = cs_tail(base_sim, "cortisol_total"),
      cort_end = cs_tail(o, "cortisol_total"),
      acth_end = cs_tail(o, "ACTH_pg"),
      lnsc_end = cs_tail(o, "LNSC_nmol"),
      glu_base = cs_tail(base_sim, "glucose"),
      glu_end  = cs_tail(o, "glucose"),
      a1c_base = cs_tail(base_sim, "hba1c"),
      a1c_end  = cs_tail(o, "hba1c"),
      sbp_base = cs_tail(base_sim, "sbp"),
      sbp_end  = cs_tail(o, "sbp"),
      k_end    = cs_tail(o, "potassium"),
      hep_end  = cs_tail(o, "hep_index"),
      state_end = list(setNames(as.numeric(o[nrow(o), names(cs_seed)]),
                                names(cs_seed)))
    )
    if (progress) cat(".")
  }
  if (progress) cat("\n")
  out <- bind_rows(res)
  attr(out, "screened") <- screened
  out %>%
    mutate(controlled = UFC_end <= CS_ULN_UFC,
           partial    = !controlled & UFC_end <= 0.5 * UFC_base,
           pct_change = 100 * (UFC_end - UFC_base) / UFC_base,
           # SEISMIC definitions: a glycaemic responder had >= 25 % fall in
           # glucose exposure above the normal set point; a hypertension
           # responder had >= 5 mmHg fall in diastolic BP, which in this model
           # corresponds to about 10 mmHg systolic.
           glu_resp   = (glu_base - glu_end) >= 0.25 * pmax(glu_base - 4.8, 0.1),
           sbp_resp   = sbp_end <= sbp_base - 10)
}

# ============================================================
# AETIOLOGY PRESETS
# ============================================================
CS_PAR <- list(
  normal  = list(CS_TYPE = 0, TUMOR0 = 0),
  CD      = list(CS_TYPE = 1, TUMOR0 = 1.0, RESIST = 45),
  ectopic = list(CS_TYPE = 2, TUMOR0 = 1.0, RESIST = 2000),
  adenoma = list(CS_TYPE = 3, TUMOR0 = 1.0),
  carcinoma = list(CS_TYPE = 4, TUMOR0 = 1.2, KTG = 0.00045)
)

# ============================================================
# TWELVE CLINICAL SCENARIOS
# ============================================================

cs_scenarios <- function() {
  BL <- lapply(CS_PAR, cs_baseline)
  d <- function(drug, dose, days) {
    s <- CS_DRUGS[[drug]]; cs_dose(dose, s$cmt, s$ii, days)
  }
  list(
    `1. Untreated Cushing disease (3 y)` =
      cs_run(CS_PAR$CD, BL$CD, NULL, days = 1095, delta = 6),
    `2. Pasireotide 600 ug SC BID` =
      cs_run(CS_PAR$CD, BL$CD, d("pasireotide", 600, 180), days = 180),
    `3. Ketoconazole 400 mg BID` =
      cs_run(CS_PAR$CD, BL$CD, d("ketoconazole", 400, 180), days = 180),
    `4. Metyrapone 750 mg QID` =
      cs_run(CS_PAR$CD, BL$CD, d("metyrapone", 750, 180), days = 180),
    `5. Osilodrostat titrated` =
      cs_titrate(CS_PAR$CD, BL$CD, "osilodrostat", weeks = 24),
    `6. Mifepristone 600 mg QD` =
      cs_run(CS_PAR$CD, BL$CD, d("mifepristone", 600, 180), days = 180),
    `7. Cabergoline 0.5 mg/day` =
      cs_run(CS_PAR$CD, BL$CD, d("cabergoline", 0.5, 180), days = 180),
    `8. Transsphenoidal surgery, complete resection` =
      cs_run(c(CS_PAR$CD, list(TSURG = 24, RESECT = 1.0)), BL$CD, NULL,
             days = 540, delta = 6),
    `9. Surgery with residual tumour (recurrence)` =
      cs_run(c(CS_PAR$CD, list(TSURG = 24, RESECT = 0.85, KTG = 0.00015,
                               TMAX_T = 1.2)),
             BL$CD, NULL, days = 1825, delta = 24),
    `10. Ectopic ACTH rescued with osilodrostat` =
      cs_titrate(CS_PAR$ectopic, BL$ectopic, "osilodrostat", weeks = 12),
    `11. Adrenal adenoma, adrenalectomy + hydrocortisone` =
      cs_run(c(CS_PAR$adenoma, list(TADX = 24)), BL$adenoma,
             c(cs_dose(15, "HC_G", 24, 365, start = 7),
               cs_dose(5, "HC_G", 24, 365, start = 13)),
             days = 365, delta = 1),
    `12. Bilateral adrenalectomy for refractory disease` =
      cs_run(c(CS_PAR$CD, list(TADX = 24)), BL$CD,
             c(cs_dose(15, "HC_G", 24, 365, start = 7),
               cs_dose(5, "HC_G", 24, 365, start = 13)),
             days = 365, delta = 1)
  )
}

# ============================================================
# DIAGNOSTIC TESTS
# ============================================================

#' Overnight (1 mg) or high-dose (8 mg) dexamethasone suppression test.
#' Dexamethasone at 23:00, serum cortisol read at 08:00 the next morning.
cs_dst <- function(pars, init, dex_mg = 1) {
  o <- cs_run(pars, init, ev(time = 23, amt = dex_mg, cmt = "DEX_G"),
              days = 2, delta = 0.25)
  base <- o$cortisol_total[which.min(abs(o$time - 8))]
  post <- o$cortisol_total[which.min(abs(o$time - 32))]
  tibble(dex_mg = dex_mg, cortisol_base = base, cortisol_post = post,
         suppression_pct = 100 * (1 - post / base),
         non_suppressed = post > 1.8)
}

# ============================================================
# PLOTS
# ============================================================

cs_theme <- theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "#2E4057"),
        strip.text = element_text(colour = "white", face = "bold"),
        panel.grid.minor = element_blank(), legend.position = "bottom",
        legend.title = element_blank())

cs_plot_scenarios <- function(scen) {
  dat <- bind_rows(lapply(names(scen)[2:7], function(n)
    scen[[n]] %>% mutate(scenario = n)))
  p1 <- ggplot(dat, aes(time / 24, cortisol_total, colour = scenario)) +
    geom_line() + labs(x = "day", y = "serum cortisol (ug/dL)",
                       title = "A. Plasma cortisol") + cs_theme
  u <- bind_rows(lapply(names(scen)[2:7], function(n)
    cs_ufc(scen[[n]]) %>% mutate(scenario = n)))
  p2 <- ggplot(u, aes(day, UFC, colour = scenario)) + geom_line() +
    geom_hline(yintercept = CS_ULN_UFC, linetype = "dashed") +
    labs(x = "day", y = "UFC (ug/24 h)", title = "B. Urinary free cortisol") +
    cs_theme
  list(cortisol = p1, ufc = p2)
}

# ============================================================
# REPORT (runs only when this file is executed directly)
# ============================================================

if (identical(environment(), globalenv()) && !interactive() &&
    isTRUE(getOption("cs.report", TRUE)) && sys.nframe() == 0L) {

  cat("\n=========== Cushing's syndrome QSP model v2 ===========\n")

  BL <- lapply(CS_PAR, cs_baseline)
  cat("\n-- Baseline attractors --\n")
  bt <- bind_rows(lapply(names(CS_PAR), function(n) {
    o <- cs_run(CS_PAR[[n]], BL[[n]], NULL, days = 4, delta = 0.25)
    last <- o %>% filter(time >= 48)
    tibble(state = n,
           cortisol_mean = mean(last$cortisol_total),
           cortisol_0800 = o$cortisol_total[which.min(abs(o$time - 56))],
           cortisol_2400 = o$cortisol_total[which.min(abs(o$time - 72))],
           LNSC = o$LNSC_nmol[which.min(abs(o$time - 72))],
           ACTH = mean(last$ACTH_pg),
           UFC = tail(cs_ufc(o)$UFC, 1),
           free_pct = 100 * mean(last$free_fraction),
           glucose = mean(last$glucose), HbA1c = mean(last$hba1c),
           SBP = mean(last$sbp), K = mean(last$potassium),
           BMD_T = mean(last$bmd_T), lymph = mean(last$lymph))
  }))
  print(as.data.frame(bt), digits = 3)

  cat("\n-- One-year drift of the Cushing-disease attractor (%) --\n")
  print(as.data.frame(cs_drift(BL$CD, CS_PAR$CD)), digits = 2)

  cat("\n-- Dexamethasone suppression tests --\n")
  dst <- bind_rows(
    cs_dst(CS_PAR$normal, BL$normal, 1) %>% mutate(subject = "normal"),
    cs_dst(CS_PAR$CD, BL$CD, 1) %>% mutate(subject = "Cushing disease"),
    cs_dst(CS_PAR$CD, BL$CD, 8) %>% mutate(subject = "Cushing disease"),
    cs_dst(CS_PAR$ectopic, BL$ectopic, 8) %>% mutate(subject = "ectopic ACTH"),
    cs_dst(CS_PAR$adenoma, BL$adenoma, 1) %>% mutate(subject = "adrenal adenoma"))
  print(as.data.frame(dst), digits = 3)

  cat("\n-- Twelve clinical scenarios --\n")
  scen <- cs_scenarios()
  for (n in names(scen)) {
    s <- scen[[n]]; u <- cs_ufc(s)
    cat(sprintf("  %-50s UFC %7.1f -> %7.1f | cortisol %6.2f | ACTH %7.1f | glucose %4.2f | SBP %5.1f | K %4.2f\n",
                n, head(u$UFC, 1), mean(tail(u$UFC, 7)),
                cs_tail(s, "cortisol_total"), cs_tail(s, "ACTH_pg"),
                cs_tail(s, "glucose"), cs_tail(s, "sbp"),
                cs_tail(s, "potassium")))
  }
  cat("\n=======================================================\n")
}
