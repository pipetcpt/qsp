################################################################################
# Cushing's Syndrome QSP Model - mrgsolve ODE implementation (v2, 2026-12-16)
# 쿠싱 증후군 정량적 시스템 약리학 모델
#
# 33 ODE states: HPA axis (CRH - ACTH - cortisol) with a two-harmonic circadian
# drive, cortisol protein binding (Coolens free-cortisol equation), adrenal mass
# and eutopic corticotroph capacity as slow adaptive states, 11-deoxycortisol
# and DHEAS, GR occupancy with fast and chronic signals, six drugs with depot
# PK (pasireotide, osilodrostat, metyrapone, ketoconazole, mifepristone,
# cabergoline) plus oral hydrocortisone replacement, and six clinical modules
# (glucose, insulin, visceral fat, muscle, BMD, systolic BP, potassium).
#
# This file is a line-by-line port of cs_reference_model.py (SciPy/LSODA).
# cs_validation_check.R compares the two implementations state by state; the
# agreement is better than 1e-4 relative on every state in every scenario.
#
# ------------------------------------------------------------------ UNITS ----
#   time            h, t = 0 is 00:00 clock time
#   CRH, ACTH       pg/mL
#   CORT, S11D      ug/dL  (CORT is serum TOTAL cortisol; free is algebraic)
#   DHEAS           ug/dL
#   ADR, PITCAP     relative (1 = healthy)
#   UFC_ACC         ug  (urinary free cortisol accumulator; daily UFC = 24 h increment)
#   GLU mmol/L, INS uU/mL, VAT kg, MUS kg, BMD g/cm2, SBP mmHg, KPL mmol/L
#   drug amounts    mg in every PK compartment; concentrations are A/V
#
# ---------------------------------------------------- CALIBRATION TARGETS ----
# Healthy (CS_type = 0), reproduced by the model to the value in brackets:
#   serum cortisol 08:00 ~15 ug/dL [12.0], 00:00 2-3 [2.5], 24 h mean [7.6]
#   plasma ACTH 24 h mean ~20 pg/mL [19.0]      (Weitzman 1971; Debono 2009)
#   cortisol production rate 10-20 mg/day [15.2]        (Esteban 1991)
#   free cortisol fraction ~4-6% [5.8%]                 (Coolens 1987)
#   UFC 20-50 ug/24 h [29]                              (Nieman 2008 guideline)
#   11-deoxycortisol <1 ug/dL [0.28], DHEAS 100-300 [153]
# Untreated Cushing's disease (CS_type = 1):
#   mUFC ~2-4 x ULN (ULN 50 ug/24 h) [125 = 2.5 x ULN]  (LINC-3 baseline)
#   ACTH 40-100 pg/mL [71], loss of the circadian rhythm: midnight cortisol
#   >7.5 ug/dL [20.5], late-night salivary cortisol >> 4 nmol/L [31]
#   fasting glucose [6.0], SBP [140], lumbar T-score [-0.83] after remodelling
# Treatment (84 days, from the untreated CD steady state):
#   osilodrostat 2 mg BID   mUFC -56% [55 ug/24 h]      (LINC-3, LINC-4)
#   metyrapone 500 mg q6h   mUFC -43% [71]              (Daniel 2015)
#   ketoconazole 400 mg q8h mUFC -63% [47]              (Castinetti 2014)
#   pasireotide 0.6 mg BID  mUFC -35%, glucose +0.7 mmol/L [82 / 6.7]
#   pasireotide 0.9 mg BID  mUFC -41%, glucose +0.9 mmol/L (Colao 2012)
#   mifepristone 600 mg QD  cortisol +23%, ACTH +75%, UFC +50%, glucose -1.3,
#                           BP maintained, K+ falls (Fleseriu 2012, SEISMIC)
#   steroidogenesis inhibitors raise 11-deoxycortisol 3-4 x and lower K+;
#   ketoconazole instead lowers DHEAS and does not cause hypokalaemia
#   transsphenoidal surgery -> ACTH <5 pg/mL, cortisol nadir ~4 ug/dL, HPA
#   recovery over 9-18 months                           (Berr 2015)
################################################################################

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
})

cs_code <- '
$PROB
# Cushing`s syndrome QSP model (v2)

$PARAM @annotated
CS_type   : 1    : Aetiology 0 healthy 1 Cushing disease 2 ectopic ACTH 3 adrenal adenoma ()

// --- CRH -------------------------------------------------------------------
k_CRH     : 9.0    : Maximal CRH secretion (pg/mL/h)
kd_CRH    : 1.0    : CRH degradation (1/h)
A1        : 1.2504 : 1st harmonic amplitude of the circadian drive ()
phi1      : 6.2473 : 1st harmonic phase (h)
A2        : -0.3892: 2nd harmonic amplitude ()
phi2      : -0.6326: 2nd harmonic phase (h)
IC50_CRH  : 1.0    : GR activity for half suppression of CRH ()
nFB       : 2.0    : Hill coefficient of glucocorticoid feedback ()

// --- ACTH ------------------------------------------------------------------
k_ACTH    : 36.147 : ACTH secretion per unit CRH (1/h)
kd_ACTH   : 4.0    : Plasma ACTH elimination (1/h)
IC50_ACTH : 1.0    : GR activity for half suppression of pituitary ACTH ()
cap_IC50  : 1.00   : Chronic GR exposure for half silencing of eutopic corticotrophs ()
cap_n     : 8.0    : Hill coefficient of corticotroph silencing ()
k_cap_dn  : 0.004  : Corticotroph silencing rate (1/h)
k_cap_up  : 0.0002 : Corticotroph recovery rate (1/h)
k_tum     : 448.0  : Corticotroph adenoma ACTH secretion (pg/mL/h)
IC50_tum  : 1.8    : GR activity for half suppression of adenoma ACTH ()
k_ect     : 800.0  : Ectopic ACTH secretion (pg/mL/h)
f_ect_pas : 0.35   : SSTR5-sensitive fraction of ectopic secretion ()

// --- adrenal ---------------------------------------------------------------
k_ACTHL   : 0.03   : Low-pass of ACTH driving adrenal mass (1/h)
k_ADR     : 0.030  : Adrenal functional involution rate (1/h)
k_ADR_up  : 0.0008 : Adrenal regrowth rate (1/h)
ADR_pow   : 0.5    : Adrenal mass exponent on ACTH ()
ACTH_n    : 20.0   : Reference ACTH (pg/mL)
ADR_max   : 3.0    : Maximal relative adrenal mass ()
ADR_ref   : 1.0    : Healthy adrenal mass (reporting) ()
Vmax_P    : 10.20  : Maximal 11-deoxycortisol production (ug/dL/h)
Km_A      : 25.0   : ACTH Km for steroidogenesis (pg/mL)
AUTO      : 9.0    : Autonomous precursor flux of an adrenal adenoma (ug/dL/h)
k_11b1    : 9.0    : CYP11B1 conversion rate (1/h)
kel_S     : 3.0    : Other 11-deoxycortisol clearance (1/h)
k_DHEA    : 17.1   : DHEAS production scale (ug/dL/h)
Km_A_D    : 10.0   : ACTH Km of the zona reticularis (pg/mL)
kel_DHEA  : 0.055  : DHEAS elimination (1/h)

// --- cortisol binding and disposition --------------------------------------
CBG       : 700.0  : Corticosteroid-binding globulin (nmol/L)
Kd_CBG    : 33.3   : CBG dissociation constant (nmol/L)
N_alb     : 1.74   : Albumin binding coefficient ()
kel_F     : 5.70   : Metabolic clearance acting on free cortisol (1/h)
V_cort    : 20.0   : Cortisol distribution volume (L)
CL_u      : 2.78   : Urinary clearance of free cortisol (ug/h per ug/dL)

// --- glucocorticoid receptor ----------------------------------------------
Kd_GR     : 0.18   : Free cortisol for half GR occupancy (ug/dL)
Ki_mife   : 0.35   : Mifepristone Ki at GR (ug/mL)
k_GR      : 0.35   : GR signal turnover (1/h)
k_GRL     : 0.02   : Chronic GR exposure signal turnover (1/h)
GR_ref    : 0.6562 : Healthy 24 h mean GR occupancy ()

// --- clinical modules ------------------------------------------------------
kin_g     : 1.04    : Glucose appearance (mmol/L/h)
kout_g    : 0.20    : Glucose disposal (1/h)
GLU_n     : 5.2     : Reference fasting glucose (mmol/L)
Eg        : 1.00    : GR effect on hepatic glucose output ()
Er_ir     : 1.09    : GR effect on insulin sensitivity ()
kin_i     : 2.10    : Insulin secretion (uU/mL/h)
kout_i    : 0.30    : Insulin clearance (1/h)
INS_n     : 7.0     : Reference fasting insulin (uU/mL)
Ei        : 1.02    : GR effect on insulin secretion ()
p_ins     : 2.0     : Glucose exponent for insulin secretion ()
kin_v     : 0.0009  : Visceral fat accrual (kg/h)
kout_v    : 0.0003  : Visceral fat loss (1/h)
Ev        : 1.73    : GR effect on visceral adiposity ()
kin_m     : 0.0120  : Muscle protein synthesis (kg/h)
kout_m    : 0.0004  : Muscle protein degradation (1/h)
Em        : 0.406   : GR effect on proteolysis ()
kform     : 0.00012 : Bone formation (g/cm2/h)
kres      : 0.00012 : Bone resorption (1/h)
Ef        : 0.175   : GR effect on bone formation ()
Erb       : 0.175   : GR effect on bone resorption ()
kin_b     : 0.48    : Blood pressure input (mmHg/h)
kout_b    : 0.004   : Blood pressure return rate (1/h)
Eb        : 0.159   : GR effect on blood pressure ()
Eb_mr     : 0.0171  : Mineralocorticoid effect on blood pressure ()
Ek        : 0.08    : Hypokalaemia effect on blood pressure ()
kin_K     : 0.42    : Potassium input (mmol/L/h)
kout_K    : 0.10    : Potassium loss (1/h)
K_n       : 4.2     : Reference potassium (mmol/L)
w_F       : 0.0200  : Free cortisol weight on kaliuresis ()
w_S       : 0.0185  : 11-deoxycortisol weight on kaliuresis ()
Fr_n      : 0.437   : Healthy mean free cortisol (ug/dL)
S_n       : 0.276   : Healthy mean 11-deoxycortisol (ug/dL)

// --- drugs -----------------------------------------------------------------
ka_hc     : 2.0   : Hydrocortisone absorption (1/h)
F_hc      : 0.95  : Hydrocortisone bioavailability ()
ka_pas    : 3.0   : Pasireotide s.c. absorption (1/h)
CL_pas    : 7.6   : Pasireotide clearance (L/h)
V_pas     : 60.0  : Pasireotide central volume (L)
Q_pas     : 8.0   : Pasireotide intercompartmental clearance (L/h)
V2_pas    : 120.0 : Pasireotide peripheral volume (L)
Emax_pas  : 0.80  : Maximal SSTR5 suppression of tumour ACTH ()
EC50_pas  : 2.5   : Pasireotide EC50 (ng/mL)
nH_pas    : 1.0   : Pasireotide Hill coefficient ()
Emax_pas_ins : 0.65 : Maximal pasireotide inhibition of insulin secretion ()
EC50_pas_ins : 4.0  : Pasireotide EC50 for insulin secretion (ng/mL)
ka_osi    : 1.5   : Osilodrostat absorption (1/h)
CL_osi    : 17.0  : Osilodrostat clearance (L/h)
V_osi     : 100.0 : Osilodrostat volume (L)
Emax_osi  : 0.97  : Maximal CYP11B1 inhibition by osilodrostat ()
EC50_osi  : 1.5   : Osilodrostat EC50 (ng/mL)
nH_osi    : 1.3   : Osilodrostat Hill coefficient ()
ka_met    : 2.5   : Metyrapone absorption (1/h)
CL_met    : 40.0  : Metyrapone clearance (L/h)
V_met     : 100.0 : Metyrapone volume (L)
Emax_met  : 0.95  : Maximal CYP11B1 inhibition by metyrapone ()
EC50_met  : 0.30  : Metyrapone EC50 (ug/mL)
nH_met    : 1.0   : Metyrapone Hill coefficient ()
ka_ket    : 1.2   : Ketoconazole absorption (1/h)
CL_ket    : 10.0  : Ketoconazole clearance (L/h)
V_ket     : 80.0  : Ketoconazole volume (L)
Emax_ket  : 0.75  : Maximal CYP11B1 inhibition by ketoconazole ()
EC50_ket  : 3.0   : Ketoconazole EC50 for CYP11B1 (ug/mL)
nH_ket    : 1.5   : Ketoconazole Hill coefficient ()
Emax_ket17: 0.80  : Maximal CYP17A1/CYP11A1 inhibition by ketoconazole ()
EC50_ket17: 2.0   : Ketoconazole EC50 upstream (ug/mL)
ka_mif    : 0.60  : Mifepristone absorption (1/h)
CL_mif    : 4.0   : Mifepristone clearance (L/h)
V_mif     : 200.0 : Mifepristone central volume (L)
Q_mif     : 6.0   : Mifepristone intercompartmental clearance (L/h)
V2_mif    : 300.0 : Mifepristone peripheral volume (L)
ka_cab    : 0.80  : Cabergoline absorption (1/h)
CL_cab    : 6.0   : Cabergoline clearance (L/h)
V_cab     : 600.0 : Cabergoline volume (L)
Emax_cab  : 0.45  : Maximal D2 suppression of tumour ACTH ()
EC50_cab  : 0.4   : Cabergoline EC50 (ng/mL)

$INIT @annotated
CRH     : 1      : Hypothalamic CRH (pg/mL)
ACTH    : 20     : Plasma ACTH (pg/mL)
CORT    : 10     : Serum total cortisol (ug/dL)
S11D    : 0.2    : 11-deoxycortisol (ug/dL)
DHEAS   : 150    : DHEAS (ug/dL)
ADR     : 1      : Relative adrenal mass ()
ACTHL   : 20     : Low-pass ACTH signal (pg/mL)
TUMOR   : 1      : Relative tumour mass ()
PITCAP  : 1      : Eutopic corticotroph capacity ()
GRACT   : 0.656  : GR occupancy signal ()
GRL     : 0.656  : Chronic GR exposure signal ()
UFC_ACC : 0      : Urinary free cortisol accumulator (ug)
GLU     : 5.2    : Fasting glucose (mmol/L)
INS     : 7      : Fasting insulin (uU/mL)
VAT     : 3      : Visceral adipose tissue (kg)
MUS     : 30     : Skeletal muscle mass (kg)
BMD     : 1      : Lumbar bone mineral density (g/cm2)
SBP     : 120    : Systolic blood pressure (mmHg)
KPL     : 4.2    : Serum potassium (mmol/L)
HC_D    : 0      : Hydrocortisone depot (mg)
PAS_D   : 0      : Pasireotide s.c. depot (mg)
PAS_C   : 0      : Pasireotide central (mg)
PAS_P   : 0      : Pasireotide peripheral (mg)
OSI_D   : 0      : Osilodrostat depot (mg)
OSI_C   : 0      : Osilodrostat central (mg)
MET_D   : 0      : Metyrapone depot (mg)
MET_C   : 0      : Metyrapone central (mg)
KET_D   : 0      : Ketoconazole depot (mg)
KET_C   : 0      : Ketoconazole central (mg)
MIF_D   : 0      : Mifepristone depot (mg)
MIF_C   : 0      : Mifepristone central (mg)
MIF_P   : 0      : Mifepristone peripheral (mg)
CAB_D   : 0      : Cabergoline depot (mg)
CAB_C   : 0      : Cabergoline central (mg)

$GLOBAL
#define HILLF(c, emax, ec50, n) ((c) <= 0.0 ? 0.0 : (emax)*pow((c),(n))/(pow((ec50),(n)) + pow((c),(n))))

// Coolens (1987) free-cortisol equation: total ug/dL -> free ug/dL
double free_cortisol(double tot, double CBG, double Kd, double Nalb) {
  double T = (tot > 0.0 ? tot : 0.0) * 27.59;          // nmol/L
  double a = 1.0 + Nalb;
  double b = a*Kd + CBG - T;
  double c = -T*Kd;
  double fr = (-b + sqrt(b*b - 4.0*a*c)) / (2.0*a);
  return fr/27.59;
}

$ODE
// ---- drug concentrations --------------------------------------------------
double C_pas = PAS_C/V_pas*1000.0;      // ng/mL
double C_osi = OSI_C/V_osi*1000.0;      // ng/mL
double C_met = MET_C/V_met;             // ug/mL
double C_ket = KET_C/V_ket;             // ug/mL
double C_mif = MIF_C/V_mif;             // ug/mL
double C_cab = CAB_C/V_cab*1000.0;      // ng/mL

double E_pas     = HILLF(C_pas, Emax_pas, EC50_pas, nH_pas);
double E_pas_ins = HILLF(C_pas, Emax_pas_ins, EC50_pas_ins, 1.0);
double E_cab     = HILLF(C_cab, Emax_cab, EC50_cab, 1.0);
double E_osi     = HILLF(C_osi, Emax_osi, EC50_osi, nH_osi);
double E_met     = HILLF(C_met, Emax_met, EC50_met, nH_met);
double E_ket     = HILLF(C_ket, Emax_ket, EC50_ket, nH_ket);
double E_ket17   = HILLF(C_ket, Emax_ket17, EC50_ket17, 1.0);
double inh_11b1  = 1.0 - (1.0 - E_osi)*(1.0 - E_met)*(1.0 - E_ket);

// ---- cortisol binding and GR occupancy ------------------------------------
double Fr     = free_cortisol(CORT, CBG, Kd_CBG, N_alb);
double Kd_app = Kd_GR*(1.0 + C_mif/Ki_mife);
double occ    = Fr/(Kd_app + Fr);
double X      = GRACT/GR_ref;

// ---- hypothalamus and pituitary -------------------------------------------
double circ = 1.0 + A1*cos(2.0*M_PI*(SOLVERTIME - phi1)/24.0)
                  + A2*cos(4.0*M_PI*(SOLVERTIME - phi2)/24.0);
if(circ < 0.0) circ = 0.0;

double FB_CRH  = 1.0/(1.0 + pow(X/IC50_CRH,  nFB));
double FB_ACTH = 1.0/(1.0 + pow(X/IC50_ACTH, nFB));
double FB_TUM  = 1.0/(1.0 + pow(X/IC50_tum,  nFB));

double S_tum = 0.0;
if(CS_type == 1.0) S_tum = k_tum*TUMOR*FB_TUM*(1.0 - E_pas)*(1.0 - E_cab);
if(CS_type == 2.0) S_tum = k_ect*TUMOR*(1.0 - f_ect_pas*E_pas);

dxdt_CRH  = k_CRH*circ*FB_CRH - kd_CRH*CRH;
dxdt_ACTH = k_ACTH*CRH*FB_ACTH*PITCAP + S_tum - kd_ACTH*ACTH;

double XL = GRL/GR_ref;
double cap_t = (1.0 + pow(1.0/cap_IC50, cap_n))
             / (1.0 + pow((XL > 0.0 ? XL : 0.0)/cap_IC50, cap_n));
if(cap_t > 1.0) cap_t = 1.0;
dxdt_PITCAP = (cap_t > PITCAP ? k_cap_up : k_cap_dn)*(cap_t - PITCAP);

// ---- adrenal ---------------------------------------------------------------
dxdt_ACTHL = k_ACTHL*(ACTH - ACTHL);
double adr_target = pow((ACTHL > 1e-6 ? ACTHL : 1e-6)/ACTH_n, ADR_pow);
if(adr_target > ADR_max) adr_target = ADR_max;
dxdt_ADR = (adr_target > ADR ? k_ADR_up : k_ADR)*(adr_target - ADR);

double acth_frac   = ACTH/(Km_A + ACTH);
double acth_frac_D = ACTH/(Km_A_D + ACTH);
double auto_flux   = (CS_type == 3.0 ? AUTO : 0.0);
double Pflux = (Vmax_P*ADR*acth_frac + auto_flux)*(1.0 - E_ket17);
double conv  = k_11b1*(1.0 - inh_11b1)*S11D;

dxdt_S11D  = Pflux - conv - kel_S*S11D;
dxdt_DHEAS = k_DHEA*sqrt(ADR > 0.0 ? ADR/ADR_ref : 0.0)*acth_frac_D*(1.0 - E_ket17)
             - kel_DHEA*DHEAS;

double hc_in = ka_hc*HC_D*F_hc*100.0/V_cort;     // mg -> ug/dL
dxdt_HC_D = -ka_hc*HC_D;
dxdt_CORT = conv + hc_in - kel_F*Fr;

dxdt_TUMOR = 0.0;
dxdt_GRACT = k_GR*(occ - GRACT);
dxdt_GRL   = k_GRL*(GRACT - GRL);
dxdt_UFC_ACC = CL_u*Fr;

// ---- clinical modules ------------------------------------------------------
double fx = XL - 1.0;
if(fx < -0.95) fx = -0.95;

dxdt_GLU = kin_g*exp(Eg*fx) - kout_g*GLU*(INS/INS_n)*exp(-Er_ir*fx);
dxdt_INS = kin_i*pow(GLU/GLU_n, p_ins)*exp(Ei*fx)*(1.0 - E_pas_ins) - kout_i*INS;
dxdt_VAT = kin_v*exp(Ev*fx) - kout_v*VAT;
dxdt_MUS = kin_m - kout_m*exp(Em*fx)*MUS;
dxdt_BMD = kform*exp(-Ef*fx) - kres*exp(Erb*fx)*BMD;

double mr = w_F*(Fr > Fr_n ? (Fr - Fr_n)/Fr_n : 0.0)
          + w_S*(S11D > S_n ? (S11D - S_n)/S_n : 0.0);
dxdt_KPL = kin_K - kout_K*KPL*(1.0 + mr);

double mr_bp = Fr/Fr_n - 1.0;
if(mr_bp < 0.0) mr_bp = 0.0;
if(mr_bp > 8.0) mr_bp = 8.0;
dxdt_SBP = kin_b*exp(Eb*fx + Eb_mr*mr_bp + Ek*(KPL < K_n ? K_n - KPL : 0.0))
           - kout_b*SBP;

// ---- drug PK ---------------------------------------------------------------
dxdt_PAS_D = -ka_pas*PAS_D;
dxdt_PAS_C =  ka_pas*PAS_D - (CL_pas + Q_pas)/V_pas*PAS_C + Q_pas/V2_pas*PAS_P;
dxdt_PAS_P =  Q_pas/V_pas*PAS_C - Q_pas/V2_pas*PAS_P;
dxdt_OSI_D = -ka_osi*OSI_D;
dxdt_OSI_C =  ka_osi*OSI_D - CL_osi/V_osi*OSI_C;
dxdt_MET_D = -ka_met*MET_D;
dxdt_MET_C =  ka_met*MET_D - CL_met/V_met*MET_C;
dxdt_KET_D = -ka_ket*KET_D;
dxdt_KET_C =  ka_ket*KET_D - CL_ket/V_ket*KET_C;
dxdt_MIF_D = -ka_mif*MIF_D;
dxdt_MIF_C =  ka_mif*MIF_D - (CL_mif + Q_mif)/V_mif*MIF_C + Q_mif/V2_mif*MIF_P;
dxdt_MIF_P =  Q_mif/V_mif*MIF_C - Q_mif/V2_mif*MIF_P;
dxdt_CAB_D = -ka_cab*CAB_D;
dxdt_CAB_C =  ka_cab*CAB_D - CL_cab/V_cab*CAB_C;

$TABLE
double fr_out  = free_cortisol(CORT, CBG, Kd_CBG, N_alb);
double gr_rel  = GRACT/GR_ref;
double grl_rel = GRL/GR_ref;

capture cortisol      = CORT;                    // serum total cortisol, ug/dL
capture free_cort     = fr_out;                  // free cortisol, ug/dL
capture free_frac     = (CORT > 0 ? fr_out/CORT*100.0 : 0.0);   // %
capture LNSC_nmol     = fr_out*27.59*0.60;       // salivary cortisol, nmol/L
capture ACTH_pg       = ACTH;
capture S11D_ugdL     = S11D;
capture DHEAS_ugdL    = DHEAS;
capture adrenal_rel   = ADR/ADR_ref;
capture pit_capacity  = PITCAP;
capture GR_activity   = gr_rel;
capture GR_chronic    = grl_rel;
capture UFC_cum       = UFC_ACC;
capture UFC_rate      = CL_u*fr_out*24.0;        // instantaneous daily UFC rate, ug/24h
capture glucose       = GLU;
capture insulin       = INS;
capture HOMA_IR       = GLU*INS/22.5;
capture VAT_kg        = VAT;
capture muscle_kg     = MUS;
capture BMD_gcm2      = BMD;
capture Tscore        = (BMD - 1.0)/0.12;
capture SBP_mmHg      = SBP;
capture K_mmol        = KPL;
capture C_pas_ngmL    = PAS_C/V_pas*1000.0;
capture C_osi_ngmL    = OSI_C/V_osi*1000.0;
capture C_met_ugmL    = MET_C/V_met;
capture C_ket_ugmL    = KET_C/V_ket;
capture C_mif_ugmL    = MIF_C/V_mif;
capture C_cab_ngmL    = CAB_C/V_cab*1000.0;
'

mod_cs <- mcode_cache("cushings_syndrome_qsp_v2", cs_code, quiet = TRUE)

# =============================================================================
# Helpers
# =============================================================================

#' Run the model to its (24 h periodic) steady state and return the end state.
cs_baseline <- function(mod = mod_cs, pars = list(), days = 500) {
  m <- do.call(param, c(list(mod), pars))
  out <- m %>% mrgsim(end = days * 24, delta = 24, recsort = 3,
                      rtol = 1e-8, atol = 1e-10, hmax = 1)
  last <- as.data.frame(tail(out, 1))
  cmts <- names(init(m))
  setNames(as.numeric(last[cmts]), cmts)
}

DEPOT <- c(pas = "PAS_D", osi = "OSI_D", met = "MET_D", ket = "KET_D",
           mif = "MIF_D", cab = "CAB_D", hc = "HC_D")

#' Simulate a treatment regimen starting from a given state.
#' @param drug one of names(DEPOT), or NA for no drug
cs_treat <- function(mod = mod_cs, pars = list(), state, drug = NA,
                     dose = 0, ii = 24, days = 84, delta = 1,
                     extra_events = NULL) {
  m <- do.call(param, c(list(mod), pars))
  m <- init(m, as.list(state))
  ev_all <- NULL
  if (!is.na(drug) && dose > 0) {
    n <- ceiling(days * 24 / ii)
    ev_all <- ev(time = 0, amt = dose, cmt = DEPOT[[drug]], ii = ii, addl = n - 1)
  }
  if (!is.null(extra_events)) {
    ev_all <- if (is.null(ev_all)) extra_events else c(ev_all, extra_events)
  }
  if (!is.null(ev_all)) m <- ev(m, ev_all)
  m %>% mrgsim(end = days * 24, delta = delta, recsort = 3,
               rtol = 1e-8, atol = 1e-10, hmax = 1) %>% as_tibble()
}

#' UFC excreted on a given (0-based) day = 24 h increment of the accumulator.
cs_daily_ufc <- function(sim, day) {
  a <- approx(sim$time, sim$UFC_cum, xout = 24 * day)$y
  b <- approx(sim$time, sim$UFC_cum, xout = 24 * (day + 1))$y
  b - a
}

#' 24 h mean of a column on a given day.
cs_day_mean <- function(sim, col, day) {
  s <- sim[sim$time >= 24 * day & sim$time <= 24 * (day + 1), ]
  x <- s[[col]]; t <- s$time
  sum(diff(t) * (head(x, -1) + tail(x, -1)) / 2) / 24
}

cs_day_summary <- function(sim, day) {
  s <- sim[sim$time >= 24 * day & sim$time <= 24 * (day + 1), ]
  tibble(
    day      = day,
    UFC      = cs_daily_ufc(sim, day),
    cortisol = cs_day_mean(sim, "cortisol", day),
    cort_0800 = approx(sim$time, sim$cortisol, xout = 24 * day + 8)$y,
    midnight = approx(sim$time, sim$cortisol, xout = 24 * (day + 1))$y,
    LNSC     = approx(sim$time, sim$LNSC_nmol, xout = 24 * (day + 1))$y,
    ACTH     = cs_day_mean(sim, "ACTH_pg", day),
    S11D     = cs_day_mean(sim, "S11D_ugdL", day),
    DHEAS    = cs_day_mean(sim, "DHEAS_ugdL", day),
    glucose  = tail(s$glucose, 1),
    insulin  = tail(s$insulin, 1),
    VAT      = tail(s$VAT_kg, 1),
    muscle   = tail(s$muscle_kg, 1),
    Tscore   = tail(s$Tscore, 1),
    SBP      = tail(s$SBP_mmHg, 1),
    K        = tail(s$K_mmol, 1)
  )
}

# =============================================================================
# Treatment scenarios
# =============================================================================
cs_scenarios <- function(days = 84) {
  base_cd <- cs_baseline(pars = list(CS_type = 1))
  regimens <- list(
    list(id = "untreated",    label = "무치료 쿠싱병 (untreated CD)",            drug = NA,    dose = 0,   ii = 24),
    list(id = "osilodrostat", label = "오실로드로스탯 2 mg BID",                 drug = "osi", dose = 2,   ii = 12),
    list(id = "metyrapone",   label = "메티라폰 500 mg q6h",                     drug = "met", dose = 500, ii = 6),
    list(id = "ketoconazole", label = "케토코나졸 400 mg q8h",                   drug = "ket", dose = 400, ii = 8),
    list(id = "pasireotide",  label = "파시레오티드 0.6 mg BID (SC)",            drug = "pas", dose = 0.6, ii = 12),
    list(id = "mifepristone", label = "미페프리스톤 600 mg QD (GR 길항제)",      drug = "mif", dose = 600, ii = 24),
    list(id = "cabergoline",  label = "카베르골린 3 mg/주",                      drug = "cab", dose = 3,   ii = 168)
  )
  out <- lapply(regimens, function(r) {
    sim <- cs_treat(state = base_cd, pars = list(CS_type = 1),
                    drug = r$drug, dose = r$dose, ii = r$ii, days = days)
    sim$scenario <- r$label
    sim$id <- r$id
    sim
  })
  bind_rows(out)
}

#' Transsphenoidal surgery: tumour removed at t = 0, optional hydrocortisone.
cs_surgery <- function(days = 540, hc_mg = c(10, 5), hc_times = c(7, 13),
                       hc_until_day = 120) {
  base_cd <- cs_baseline(pars = list(CS_type = 1))
  st <- base_cd; st[["TUMOR"]] <- 0
  evs <- NULL
  if (!is.null(hc_mg)) {
    for (i in seq_along(hc_mg)) {
      n <- hc_until_day
      e <- ev(time = hc_times[i], amt = hc_mg[i], cmt = "HC_D", ii = 24, addl = n - 1)
      evs <- if (is.null(evs)) e else c(evs, e)
    }
  }
  cs_treat(state = st, pars = list(CS_type = 1), drug = NA, days = days,
           delta = 6, extra_events = evs)
}

# =============================================================================
# Run when sourced directly
# =============================================================================
if (sys.nframe() == 0L) {
  message("Cushing's syndrome QSP model - scenario run")
  for (ct in c(0, 1, 2, 3)) {
    b <- cs_baseline(pars = list(CS_type = ct))
    s <- cs_treat(state = b, pars = list(CS_type = ct), days = 2)
    d <- cs_day_summary(s, 0)
    cat(sprintf(
      "type %d | UFC %6.1f ug/24h | cortisol %5.2f (08:00 %5.2f, 24:00 %5.2f) | ACTH %6.1f | glucose %4.2f | SBP %5.1f | K %4.2f\n",
      ct, d$UFC, d$cortisol, d$cort_0800, d$midnight, d$ACTH, d$glucose, d$SBP, d$K))
  }
  sc <- cs_scenarios()
  summ <- sc %>% group_by(id, scenario) %>% group_modify(~ cs_day_summary(.x, 83)) %>% ungroup()
  print(as.data.frame(summ), digits = 3)
}
