## ============================================================
## CTEPH QSP model - mrgsolve model code (v2)
## Chronic Thromboembolic Pulmonary Hypertension (Group 4 PH)
## ------------------------------------------------------------
## This file defines ONE object, `cteph_code`, and compiles it to
## `cteph_mod`.  Both the analysis script (cteph_mrgsolve_model.R)
## and the Shiny app (cteph_shiny_app.R) source this file, so there
## is exactly one model in the directory.
##
## v2 rebuild, 2026-12-15.  The v1 model never compiled (22
## compartments declared in both $CMT and $INIT, and 12 compartments
## listed in $CAPTURE); see cteph_validation_report.md.
##
## Units: time in HOURS, drug amounts in ug, volumes in L
##        (so concentrations are ug/L == ng/mL),
##        PVR in dyn.s/cm5, pressures in mmHg, CO in L/min.
##
## Structure
##   Obstruction   CLOT (unresolved fresh thrombus) -> OBS (organised,
##                 fibrotic obstruction).  Fraction of the pulmonary
##                 vascular cross-section lost.
##   Small vessels REM (fixed structural narrowing of the remaining
##                 arterioles) + TONE (reversible vasoconstriction).
##   Resistance    Poiseuille / parallel-bed:
##                 PVR = PVR_NORM / (patent * radius^4)
##                 patent = 1 - CLOT - OBS,  radius = 1 - REM - TONE.
##                 The 4th power is why a modest vasodilation of the
##                 remaining bed produces a large fall in PVR, and why
##                 PEA (which restores patency) and drugs (which
##                 restore radius) are not interchangeable.
##   RV            RV-arterial coupling sets stroke volume; wall stress
##                 (Laplace, relieved by hypertrophy RVH) drives
##                 fibrosis RVFIB and contractile loss RVF.
##   Outputs       SaO2, NT-proBNP, 6MWD.
##
## The baseline state is an EXACT fixed point: every zero-order
## production constant is back-solved from the baseline values, so an
## untreated, anticoagulated patient who is not perturbed does not move.
## ============================================================

cteph_code <- '
$PROB
CTEPH QSP model v2 (2026-12-15)
Riociguat / macitentan / treprostinil / PEA / BPA

$PARAM @annotated
// ---------------- Riociguat PK ----------------------------------
// Adempas label + Frey 2008/2018: CL/F 1.8 L/h in PH patients,
// Vss 30 L, absolute F 0.94, t1/2 ~12 h in patients.
KA_RIO   : 0.90  : Riociguat absorption rate (1/h)
F_RIO    : 0.94  : Riociguat absolute bioavailability
CL_RIO   : 1.69  : Riociguat clearance (L/h) [CL/F 1.8 x F]
V1_RIO   : 17.0  : Riociguat central volume (L)
V2_RIO   : 13.0  : Riociguat peripheral volume (L)
Q_RIO    : 1.60  : Riociguat intercompartmental clearance (L/h)
FM_RIO   : 0.30  : Fraction of riociguat cleared to M-1
CL_M1    : 2.10  : M-1 clearance (L/h)
V_M1     : 30.0  : M-1 volume (L)
POT_M1   : 0.10  : M-1 potency relative to riociguat

// ---------------- Macitentan PK ---------------------------------
// Opsumit label / Sidharta 2011-2013: CL/F 3.7 L/h, Vss/F 50 L,
// t1/2 16 h; ACT-132577 t1/2 48 h and ~2x the parent exposure.
KA_MAC   : 0.35  : Macitentan absorption rate (1/h)
F_MAC    : 0.75  : Macitentan bioavailability
CL_MAC   : 2.78  : Macitentan clearance (L/h)
V1_MAC   : 30.0  : Macitentan central volume (L)
V2_MAC   : 20.0  : Macitentan peripheral volume (L)
Q_MAC    : 1.00  : Macitentan intercompartmental clearance (L/h)
FM_MAC   : 0.64  : Fraction of macitentan cleared to ACT-132577
CL_ACT   : 0.90  : ACT-132577 clearance (L/h)
V_ACT    : 60.0  : ACT-132577 volume (L)
POT_ACT  : 0.60  : ACT-132577 potency relative to macitentan

// ---------------- Treprostinil PK -------------------------------
// Remodulin label: SC F ~1, Vd ~14 L, terminal t1/2 ~4 h.
KA_TRE   : 2.00  : Treprostinil SC absorption rate (1/h)
F_TRE    : 1.00  : Treprostinil SC bioavailability
CL_TRE   : 25.0  : Treprostinil clearance (L/h)
V_TRE    : 14.0  : Treprostinil volume (L)

// ---------------- Drug PD (fitted) ------------------------------
EMAX_RIO : 1.60  : Riociguat maximal fold-rise in vascular cGMP
EC50_RIO : 95.0  : Riociguat cGMP EC50 (ng/mL)
W_CGMP   : 1.00  : Weight of cGMP on vasodilatation
EMAX_ERA : 0.80  : Macitentan maximal ET-receptor occupancy
EC50_ERA : 60.0  : Macitentan ET-receptor IC50 (ng/mL equivalents)
EMAX_TRE : 1.30  : Treprostinil maximal fold-rise in vascular cAMP
EC50_TRE : 2.20  : Treprostinil cAMP EC50 (ng/mL)
W_CAMP   : 1.00  : Weight of cAMP on vasodilatation
ERA_RISE : 0.90  : Fractional rise in plasma ET-1 under ET-receptor blockade
REM_REG  : 0.55  : Maximal fractional increase in reverse remodelling under vasodilator signalling

// ---------------- Obstruction kinetics --------------------------
KLYS     : 9.625e-4 : Fresh thrombus lysis rate (1/h) [t1/2 30 d]
KORG     : 9.93e-4  : Fresh to organised thrombus rate (1/h)
// Organised, endothelialised fibrotic obstruction does not resolve
// spontaneously - that is what makes CTEPH chronic - so KRES is 0.
KRES     : 0.0   : Organised thrombus resorption rate (1/h)
KNEW     : 1.235e-4 : In-situ thrombosis rate off anticoagulation (1/h)
AC_EFF   : 1.00  : Fractional suppression of in-situ thrombosis by anticoagulation
OCC_MAX  : 0.90  : Maximum obstructed fraction of the pulmonary bed

// ---------------- Small-vessel remodelling ----------------------
KREM_OFF : 1.604e-4 : Reverse-remodelling rate (1/h) [t1/2 180 d]
REM_MAX  : 0.60  : Maximum structural narrowing
REM_FLOOR: 0.02  : Irreversible component of structural narrowing
REM_SHEAR: 0.60  : Weight of obstruction-driven shear on remodelling drive

// ---------------- Vasomotor tone --------------------------------
KTONE    : 0.35  : Rate of tone equilibration (1/h)
TONE_MAX : 0.35  : Maximum vasoconstrictor narrowing
KCON     : 4.552 : ET-1 constriction half-effect (normalised units)

// ---------------- Endothelin ------------------------------------
KOUT_ET1 : 0.693 : ET-1 elimination rate from the effect pool (1/h)
ET1_NORM : 1.60  : Normal plasma ET-1 (pg/mL)
ET1_SH   : 1.763 : Weight of disease burden on ET-1 production

// ---------------- Second messengers -----------------------------
KOUT_CG  : 0.50  : cGMP turnover (1/h)
KOUT_CA  : 0.50  : cAMP turnover (1/h)

// ---------------- Haemodynamics ---------------------------------
PVR_NORM : 80.0  : PVR of a fully patent, fully dilated bed (dyn.s/cm5)
PCWP     : 9.0   : Pulmonary capillary wedge pressure (mmHg)
HR       : 78.0  : Heart rate (bpm)
SV_MAX   : 86.08 : Stroke volume of an unloaded, normal RV (mL)
PVR50    : 1220  : PVR at which stroke volume is half-maximal (dyn.s/cm5)
HILL_SV  : 1.60  : Hill coefficient of the afterload-stroke volume curve

// ---------------- Right ventricle -------------------------------
MPAP_REF : 20.0  : Reference mPAP for RV wall stress (mmHg)
RVH0     : 25.0  : Normal RV mass index (g/m2)
RVH_MAX  : 80.0  : Maximum RV mass index (g/m2)
WTH      : 0.50  : Exponent relating RV mass to wall-stress relief
KH_OFF   : 3.472e-4 : RV mass regression rate (1/h) [t1/2 120 d]
KFIB_OFF : 2.315e-4 : RV fibrosis regression rate (1/h) [t1/2 180 d]
FIB_MAX  : 0.60  : Maximum RV interstitial fibrosis fraction
FIB_FLOOR: 0.02  : Irreversible RV fibrosis
FIB_PEN  : 0.50  : Loss of RV contractility per unit fibrosis
KRVF     : 1.0e-3 : Rate of RV contractile adaptation (1/h) [t1/2 ~29 d]
KLOAD    : 0.2997 : Contractile penalty per unit squared excess wall stress

// ---------------- Gas exchange / biomarkers / function ----------
SAO2_MAX : 99.0  : Arterial saturation of a normal lung (%)
K_VQ     : 8.00  : Saturation lost per unit obstructed fraction (%)
K_DO2    : 1.743 : Saturation lost per L/min of cardiac output deficit (%)
CO_NORM  : 6.00  : Cardiac output of a normal adult (L/min)
KOUT_BNP : 4.125e-3 : NT-proBNP turnover (1/h) [t1/2 7 d]
BNP_MIN  : 100.0 : NT-proBNP of an unloaded RV (pg/mL)
KB_BNP   : 3.000 : NT-proBNP sensitivity to RV wall stress x dilatation
K6_MAX   : 1665.0: Asymptotic 6-minute walk distance (m)
K6_DO2   : 12.50 : Oxygen delivery giving half the asymptotic 6MWD
KOUT_6   : 2.0e-3 : Rate of 6MWD adaptation (1/h) [t1/2 ~14 d]

// ---------------- Baseline state (defines the fixed point) ------
// At the chronic baseline every embolus has already lysed or organised.
CLOT_BL  : 0.000 : Baseline unresolved fresh thrombus fraction
OBS_BL   : 0.620 : Baseline organised obstruction fraction
REM_BL   : 0.1615 : Baseline small-vessel structural narrowing
TONE_BL  : 0.120 : Baseline vasoconstrictor narrowing
ET1_BL   : 3.800 : Baseline plasma ET-1 (pg/mL)
RVH_BL   : 45.00 : Baseline RV mass index (g/m2)
FIB_BL   : 0.150 : Baseline RV fibrosis fraction

// ---------------- Interventions ---------------------------------
AC       : 1     : Anticoagulation on (1) or off (0)
PE_RATE  : 0.0   : Rate of new embolic burden from recurrent PE (1/h)
SEED_IC  : 1     : Seed the initial conditions from the baseline parameters (1) or keep whatever init() supplied (0)

$CMT @annotated
DEP_RIO  : Riociguat absorption depot (ug)
CEN_RIO  : Riociguat central (ug)
PER_RIO  : Riociguat peripheral (ug)
M1_RIO   : Riociguat M-1 metabolite (ug)
DEP_MAC  : Macitentan absorption depot (ug)
CEN_MAC  : Macitentan central (ug)
PER_MAC  : Macitentan peripheral (ug)
ACT_MAC  : ACT-132577 metabolite (ug)
DEP_TRE  : Treprostinil SC depot (ug)
CEN_TRE  : Treprostinil central (ug)
CLOT     : Unresolved fresh thrombus (fraction of the bed)
OBS      : Organised fibrotic obstruction (fraction of the bed)
REM      : Small-vessel structural narrowing (fraction of radius)
TONE     : Vasoconstrictor narrowing (fraction of radius)
ET1      : Plasma endothelin-1 (pg/mL)
CGMP     : Pulmonary vascular cGMP (normalised, 1 = normal)
CAMP     : Pulmonary vascular cAMP (normalised, 1 = normal)
RVH      : RV mass index (g/m2)
RVFIB    : RV interstitial fibrosis (fraction)
RVF      : RV contractile function (fraction of normal)
SV       : Stroke volume (mL)
SAO2     : Arterial oxygen saturation (%)
NTBNP    : NT-proBNP (pg/mL)
SMWD     : 6-minute walk distance (m)

$GLOBAL
// Constants back-solved in $MAIN from the baseline state and then
// used in $ODE.  mrgsolve hoists every declaration to one block, so
// each name is declared exactly once, here, and only once.
double g_KORG;    // fresh -> organised thrombus rate (1/h)
double g_KNEW;    // in-situ thrombosis rate off anticoagulation (1/h)
double g_KIN_ET1; // zero-order ET-1 production (pg/mL/h)
double g_TMAX;    // effective maximal vasoconstrictor narrowing
double g_KREM_ON; // small-vessel remodelling on-rate
double g_KH_ON;   // RV hypertrophy on-rate
double g_KFIB_ON; // RV fibrosis on-rate
double g_PVR_BL;  // baseline PVR (dyn.s/cm5)
double g_MPAP_BL; // baseline mPAP (mmHg)
double g_ST_BL;   // baseline RV wall stress (normalised)
double g_RVF_BL;  // baseline RV contractile function
double g_SV_BL;   // baseline stroke volume (mL)
double g_CO_BL;   // baseline cardiac output (L/min)
double g_BNP_BL;  // baseline NT-proBNP driver (wall stress x dilatation)

$MAIN
// --------------------------------------------------------------
// Initial conditions: the patient starts at the baseline state.
// --------------------------------------------------------------
// SEED_IC must be 0 when the caller has supplied a state with init(),
// e.g. when restarting integration after PEA or a BPA session.  Without
// it $MAIN would silently overwrite that state on every reset and the
// procedure would have no effect at all.
if (SEED_IC > 0.5) {
  CLOT_0  = CLOT_BL;
  OBS_0   = OBS_BL;
  REM_0   = REM_BL;
  TONE_0  = TONE_BL;
  ET1_0   = ET1_BL;
  CGMP_0  = 1.0;
  CAMP_0  = 1.0;
  RVH_0   = RVH_BL;
  RVFIB_0 = FIB_BL;
}

// --------------------------------------------------------------
// Back-solve every zero-order production constant from the baseline
// state, so that an untreated, anticoagulated, unperturbed patient
// is an EXACT fixed point of the system.
// --------------------------------------------------------------
double occl_bl;
double patent_bl;
double narrow_bl;
double rad_bl;
double cap_bl;
double svf_bl;
double wall_bl;
double caprvf_bl;
double rvf_bl;
double mpap_bl;
double sv_it;
double co_it;
double st_it;
double dis_bl;
double con_bl;
double drive_bl;
double sao2_bl;
double do2_bl;
int it;

occl_bl   = CLOT_BL + OBS_BL;
patent_bl = 1.0 - occl_bl;
narrow_bl = REM_BL + TONE_BL;
if (narrow_bl > 0.85) narrow_bl = 0.85;   // same cap as $ODE
rad_bl    = 1.0 - narrow_bl;
g_PVR_BL  = PVR_NORM / (patent_bl * pow(rad_bl, 4.0));

// Obstruction.  With CLOT_BL = 0, KRES = 0 and full suppression of
// in-situ thrombosis on anticoagulation, the baseline obstruction is
// stationary by construction; nothing has to be back-solved.
cap_bl  = (OCC_MAX - occl_bl) / OCC_MAX;
g_KORG  = KORG;
g_KNEW  = KNEW;

// RV-arterial coupling: solve (RVF, mPAP) jointly.  The map is a
// contraction here, so plain fixed-point iteration converges to
// machine precision well inside 200 steps.
svf_bl    = 1.0 / (1.0 + pow(g_PVR_BL / PVR50, HILL_SV));
wall_bl   = MPAP_REF * pow(RVH_BL / RVH0, WTH);
caprvf_bl = 1.0 - FIB_PEN * FIB_BL;
rvf_bl    = 0.8;
mpap_bl   = 45.0;
// Under-relaxed (damped) iteration.  The undamped map is a
// contraction for ordinary patients but oscillates and diverges to
// NaN for extreme ones - a very obstructed, very remodelled bed
// alternates between a collapsed and a fully recovered RV.  Taking
// half a step each time makes it converge over the whole parameter
// range the dashboard sliders can reach.
for (it = 0; it < 500; ++it) {
  sv_it   = SV_MAX * rvf_bl * svf_bl;
  co_it   = sv_it * HR / 1000.0;
  mpap_bl = co_it * g_PVR_BL / 80.0 + PCWP;
  st_it   = mpap_bl / wall_bl - 1.0;
  if (st_it < 0.0) st_it = 0.0;
  rvf_bl  = 0.5 * rvf_bl + 0.5 * (caprvf_bl / (1.0 + KLOAD * st_it * st_it));
  if (rvf_bl < 1.0e-6) rvf_bl = 1.0e-6;
  if (rvf_bl > 1.0)    rvf_bl = 1.0;
}
sv_it   = SV_MAX * rvf_bl * svf_bl;
co_it   = sv_it * HR / 1000.0;
mpap_bl = co_it * g_PVR_BL / 80.0 + PCWP;
g_RVF_BL  = rvf_bl;
g_SV_BL   = SV_MAX * rvf_bl * svf_bl;
g_CO_BL   = g_SV_BL * HR / 1000.0;
g_MPAP_BL = mpap_bl;
g_ST_BL   = mpap_bl / wall_bl - 1.0;
if (g_ST_BL < 0.0) g_ST_BL = 0.0;
g_BNP_BL  = (mpap_bl / wall_bl) / g_RVF_BL;

// RV mass and fibrosis.  Guard the divisor: a patient whose baseline
// wall stress is already normal (g_ST_BL = 0) has nothing driving
// hypertrophy or fibrosis, so the on-rates are 0 and both states
// relax to RVH0 and FIB_FLOOR.  Without the guard this divides by
// zero and every state becomes NaN.
double st_den;
double rvh_hd;
double fib_hd;
st_den = g_ST_BL;
rvh_hd = RVH_MAX - RVH_BL;
fib_hd = FIB_MAX - FIB_BL;
if (st_den < 1.0e-8 || rvh_hd < 1.0e-8) {
  g_KH_ON = 0.0;
} else {
  g_KH_ON = (KH_OFF * (RVH_BL - RVH0)) / (st_den * rvh_hd);
}
if (st_den < 1.0e-8 || fib_hd < 1.0e-8) {
  g_KFIB_ON = 0.0;
} else {
  g_KFIB_ON = (KFIB_OFF * (FIB_BL - FIB_FLOOR)) / (st_den * st_den * fib_hd);
}

// Endothelin
dis_bl    = occl_bl + REM_BL;
g_KIN_ET1 = KOUT_ET1 * ET1_BL / (1.0 + ET1_SH * dis_bl);

// Vasomotor tone
con_bl  = ET1_BL / ET1_NORM;
g_TMAX  = TONE_BL * (KCON + con_bl) / con_bl;

// Small-vessel remodelling
drive_bl   = con_bl * (1.0 + REM_SHEAR * occl_bl);
g_KREM_ON  = (KREM_OFF * (REM_BL - REM_FLOOR)) / (drive_bl * (REM_MAX - REM_BL));

// Gas exchange, biomarker, walk distance
sao2_bl = SAO2_MAX - K_VQ * occl_bl - K_DO2 * (CO_NORM - g_CO_BL);
do2_bl  = g_CO_BL * sao2_bl / 100.0;
if (SEED_IC > 0.5) {
  SAO2_0  = sao2_bl;
  NTBNP_0 = BNP_MIN * pow(g_BNP_BL, KB_BNP);
  SMWD_0  = K6_MAX * do2_bl / (do2_bl + K6_DO2);
  SV_0    = g_SV_BL;
  RVF_0   = g_RVF_BL;
}

$ODE
// ==============================================================
// PHARMACOKINETICS  (amounts in ug, volumes in L -> ng/mL)
// ==============================================================
double k10r = CL_RIO / V1_RIO;
double k12r = Q_RIO  / V1_RIO;
double k21r = Q_RIO  / V2_RIO;
dxdt_DEP_RIO = -KA_RIO * DEP_RIO;
dxdt_CEN_RIO =  KA_RIO * F_RIO * DEP_RIO - (k10r + k12r) * CEN_RIO + k21r * PER_RIO;
dxdt_PER_RIO =  k12r * CEN_RIO - k21r * PER_RIO;
dxdt_M1_RIO  =  FM_RIO * k10r * CEN_RIO - (CL_M1 / V_M1) * M1_RIO;

double Cp_RIO = CEN_RIO / V1_RIO;
double Cm_RIO = M1_RIO  / V_M1;

double k10m = CL_MAC / V1_MAC;
double k12m = Q_MAC  / V1_MAC;
double k21m = Q_MAC  / V2_MAC;
dxdt_DEP_MAC = -KA_MAC * DEP_MAC;
dxdt_CEN_MAC =  KA_MAC * F_MAC * DEP_MAC - (k10m + k12m) * CEN_MAC + k21m * PER_MAC;
dxdt_PER_MAC =  k12m * CEN_MAC - k21m * PER_MAC;
dxdt_ACT_MAC =  FM_MAC * k10m * CEN_MAC - (CL_ACT / V_ACT) * ACT_MAC;

double Cp_MAC = CEN_MAC / V1_MAC;
double Cm_MAC = ACT_MAC / V_ACT;

dxdt_DEP_TRE = -KA_TRE * DEP_TRE;
dxdt_CEN_TRE =  KA_TRE * F_TRE * DEP_TRE - (CL_TRE / V_TRE) * CEN_TRE;
double Cp_TRE = CEN_TRE / V_TRE;

// ==============================================================
// RECEPTOR / SECOND-MESSENGER PHARMACODYNAMICS
// ==============================================================
// Riociguat and its M-1 metabolite stimulate soluble guanylate
// cyclase; effects are additive in potency-weighted concentration.
double RIOeq = Cp_RIO + POT_M1 * Cm_RIO;
double E_RIO = EMAX_RIO * RIOeq / (EC50_RIO + RIOeq);
dxdt_CGMP = KOUT_CG * (1.0 + E_RIO) - KOUT_CG * CGMP;

// Treprostinil raises cAMP through the IP receptor.
double E_TRE = EMAX_TRE * Cp_TRE / (EC50_TRE + Cp_TRE);
dxdt_CAMP = KOUT_CA * (1.0 + E_TRE) - KOUT_CA * CAMP;

// Macitentan + ACT-132577 occupy the ET-A/ET-B receptors.
double ERAeq = Cp_MAC + POT_ACT * Cm_MAC;
double E_ERA = EMAX_ERA * ERAeq / (EC50_ERA + ERAeq);

// ==============================================================
// ENDOTHELIN
// Plasma ET-1 rises under receptor blockade because ET-B mediated
// clearance is blocked - the opposite of what the drug does to
// ET-1 *signalling*, which is what drives tone and remodelling.
// ==============================================================
double occl   = CLOT + OBS;
double DIS    = occl + REM;
dxdt_ET1 = g_KIN_ET1 * (1.0 + ET1_SH * DIS) * (1.0 + ERA_RISE * E_ERA) - KOUT_ET1 * ET1;

// ET-1 signalling actually reaching the receptor
double con = (ET1 / ET1_NORM) * (1.0 - E_ERA);

// ==============================================================
// VASOMOTOR TONE
// ==============================================================
double dilate = 1.0 + W_CGMP * (CGMP - 1.0) + W_CAMP * (CAMP - 1.0);
if (dilate < 1.0) dilate = 1.0;
double TONEt  = (g_TMAX * con / (KCON + con)) / dilate;
if (TONEt > TONE_MAX) TONEt = TONE_MAX;
dxdt_TONE = KTONE * (TONEt - TONE);

// ==============================================================
// SMALL-VESSEL STRUCTURAL REMODELLING
// Driven by ET-1 signalling and by the shear the obstructed bed
// imposes on the vessels that remain open; reverse remodelling is
// accelerated by sustained cGMP / cAMP signalling.
// ==============================================================
double drive  = con * (1.0 + REM_SHEAR * occl);
double vd     = (dilate - 1.0) / (1.0 + (dilate - 1.0));   // 0..1 vasodilator signal
double regr   = KREM_OFF * (1.0 + REM_REG * vd);
dxdt_REM = g_KREM_ON * drive * (REM_MAX - REM) - regr * (REM - REM_FLOOR);

// ==============================================================
// OBSTRUCTION
// ==============================================================
double patent = 1.0 - occl;
if (patent < 1.0 - OCC_MAX) patent = 1.0 - OCC_MAX;
double capf   = (OCC_MAX - occl) / OCC_MAX;
if (capf < 0.0) capf = 0.0;
dxdt_CLOT = (g_KNEW * (1.0 - AC_EFF * AC) + PE_RATE) * patent - (KLYS + g_KORG) * CLOT;
dxdt_OBS  = g_KORG * CLOT * capf - KRES * OBS;

// ==============================================================
// RESISTANCE AND HAEMODYNAMICS
// ==============================================================
double narrow = REM + TONE;
if (narrow > 0.85) narrow = 0.85;
double rad    = 1.0 - narrow;
double PVR    = PVR_NORM / (patent * pow(rad, 4.0));

double SVf    = 1.0 / (1.0 + pow(PVR / PVR50, HILL_SV));
double SVt    = SV_MAX * RVF * SVf;
dxdt_SV = 0.05 * (SVt - SV);           // beat-to-beat; fast relative to disease

double CO     = SV * HR / 1000.0;
double mPAP   = CO * PVR / 80.0 + PCWP;

// ==============================================================
// RIGHT VENTRICLE
// Wall stress by Laplace, relieved by hypertrophy.
// ==============================================================
double wall   = MPAP_REF * pow(RVH / RVH0, WTH);
double wstr   = mPAP / wall;              // RV wall stress, 1 = normal
double stress = wstr - 1.0;               // pathological excess load
if (stress < 0.0) stress = 0.0;

dxdt_RVH   = g_KH_ON * stress * (RVH_MAX - RVH) - KH_OFF * (RVH - RVH0);
dxdt_RVFIB = g_KFIB_ON * stress * stress * (FIB_MAX - RVFIB) - KFIB_OFF * (RVFIB - FIB_FLOOR);

double RVFt = (1.0 - FIB_PEN * RVFIB) / (1.0 + KLOAD * stress * stress);
dxdt_RVF = KRVF * (RVFt - RVF);

// ==============================================================
// GAS EXCHANGE, BIOMARKER, FUNCTIONAL CAPACITY
// ==============================================================
double SaO2t = SAO2_MAX - K_VQ * occl - K_DO2 * (CO_NORM - CO);
if (SaO2t > SAO2_MAX) SaO2t = SAO2_MAX;
if (SaO2t < 60.0)     SaO2t = 60.0;
dxdt_SAO2 = 0.10 * (SaO2t - SAO2);

double BNPt = BNP_MIN * pow(wstr / RVF, KB_BNP);
if (BNPt > 35000.0) BNPt = 35000.0;
dxdt_NTBNP = KOUT_BNP * (BNPt - NTBNP);

double DO2  = CO * SAO2 / 100.0;
double S6t  = K6_MAX * DO2 / (DO2 + K6_DO2);
dxdt_SMWD = KOUT_6 * (S6t - SMWD);

$TABLE
// ---- concentrations ----
double CpRIO = CEN_RIO / V1_RIO;
double CmRIO = M1_RIO  / V_M1;
double CpMAC = CEN_MAC / V1_MAC;
double CmACT = ACT_MAC / V_ACT;
double CpTRE = CEN_TRE / V_TRE;

// ---- receptor-level effects ----
double RIOeqO = CpRIO + POT_M1 * CmRIO;
double E_RIOo = EMAX_RIO * RIOeqO / (EC50_RIO + RIOeqO);
double ERAeqO = CpMAC + POT_ACT * CmACT;
double E_ERAo = EMAX_ERA * ERAeqO / (EC50_ERA + ERAeqO);
double E_TREo = EMAX_TRE * CpTRE / (EC50_TRE + CpTRE);

// ---- resistance and haemodynamics ----
double occlO   = CLOT + OBS;
double patentO = 1.0 - occlO;
if (patentO < 1.0 - OCC_MAX) patentO = 1.0 - OCC_MAX;
double narrowO = REM + TONE;
if (narrowO > 0.85) narrowO = 0.85;
double PVRo    = PVR_NORM / (patentO * pow(1.0 - narrowO, 4.0));
double COo     = SV * HR / 1000.0;
double mPAPo   = COo * PVRo / 80.0 + PCWP;
double TPGo    = mPAPo - PCWP;
double CIo     = COo / 1.80;                       // BSA 1.80 m2
double SVIo    = SV / 1.80;
double PVRwu   = PVRo / 80.0;                      // Wood units
double wallO   = MPAP_REF * pow(RVH / RVH0, WTH);
double STRESSo = mPAPo / wallO;   // 1 = normal RV wall stress
double sPAPo   = 1.60 * mPAPo - 2.0;               // Chemla, sPAP ~ (mPAP+2)/0.61
double mRAPo   = 3.0 + 0.22 * (mPAPo - 20.0) + 10.0 * (1.0 - RVF);
double DO2o    = COo * SAO2 / 100.0;

// ---- WHO functional class from 6MWD ----
double WHOFC;
if      (SMWD > 440.0) WHOFC = 1.0;
else if (SMWD > 330.0) WHOFC = 2.0;
else if (SMWD > 165.0) WHOFC = 3.0;
else                   WHOFC = 4.0;

// ---- ESC/ERS 2022 three-strata risk score (1 low, 2 int, 3 high) ----
double r1 = (SMWD > 440.0) ? 1.0 : ((SMWD >= 165.0) ? 2.0 : 3.0);
double r2 = (NTBNP < 300.0) ? 1.0 : ((NTBNP <= 1100.0) ? 2.0 : 3.0);
double r3 = (mRAPo < 8.0) ? 1.0 : ((mRAPo <= 14.0) ? 2.0 : 3.0);
double r4 = (CIo >= 2.5) ? 1.0 : ((CIo >= 2.0) ? 2.0 : 3.0);
double RISK = (r1 + r2 + r3 + r4) / 4.0;

$CAPTURE @annotated
CpRIO   : Riociguat plasma concentration (ng/mL)
CmRIO   : M-1 metabolite concentration (ng/mL)
CpMAC   : Macitentan plasma concentration (ng/mL)
CmACT   : ACT-132577 concentration (ng/mL)
CpTRE   : Treprostinil plasma concentration (ng/mL)
E_RIOo  : Fractional cGMP stimulation by riociguat
E_ERAo  : ET-receptor occupancy by macitentan + ACT-132577
E_TREo  : Fractional cAMP stimulation by treprostinil
occlO   : Obstructed fraction of the pulmonary bed
patentO : Patent fraction of the pulmonary bed
narrowO : Narrowing of the remaining small vessels
PVRo    : Pulmonary vascular resistance (dyn.s/cm5)
PVRwu   : Pulmonary vascular resistance (Wood units)
COo     : Cardiac output (L/min)
CIo     : Cardiac index (L/min/m2)
SVIo    : Stroke volume index (mL/m2)
mPAPo   : Mean pulmonary artery pressure (mmHg)
sPAPo   : Systolic pulmonary artery pressure (mmHg)
mRAPo   : Mean right atrial pressure (mmHg)
TPGo    : Transpulmonary gradient (mmHg)
STRESSo : RV wall stress (normalised)
DO2o    : Oxygen delivery index (L/min)
WHOFC   : WHO functional class
RISK    : ESC/ERS 2022 risk score (1 low, 2 intermediate, 3 high)
'

cteph_mod <- mrgsolve::mcode_cache("cteph_v2", cteph_code, quiet = TRUE)

## ============================================================
## Shared simulation helper
## ------------------------------------------------------------
## Doses are given in clinical units and converted here:
##   rio_mg  riociguat, mg per dose, three times daily
##   mac_mg  macitentan, mg once daily
##   tre_ng  treprostinil, ng/kg/min continuous SC (70 kg assumed)
##
## PEA and BPA are mechanical: they restore patency of the pulmonary
## bed.  They are applied as instantaneous reductions of the
## obstruction states between integration segments rather than as
## terms inside $ODE, because lsoda can otherwise step straight over
## a short in-ODE pulse.
## ============================================================
cteph_simulate <- function(mod,
                           weeks     = 52,
                           rio_mg    = 0,
                           mac_mg    = 0,
                           tre_ng    = 0,
                           ac        = 1,
                           pea_frac  = 0,        # fraction of obstruction cleared by PEA at t = 0
                           bpa_n     = 0,        # number of BPA sessions
                           bpa_frac  = 0.14,     # fraction of remaining obstruction opened per session
                           bpa_every = 4,        # weeks between BPA sessions
                           params    = list(),
                           init      = list(),
                           delta     = 24) {
  tend <- weeks * 7 * 24
  m <- mrgsolve::param(mod, c(list(AC = ac), params))
  if (length(init)) m <- mrgsolve::init(m, init)

  ev_list <- list()
  if (rio_mg > 0)
    ev_list[[length(ev_list) + 1]] <-
      mrgsolve::ev(amt = rio_mg * 1000, cmt = "DEP_RIO", ii = 8,  addl = ceiling(tend / 8))
  if (mac_mg > 0)
    ev_list[[length(ev_list) + 1]] <-
      mrgsolve::ev(amt = mac_mg * 1000, cmt = "DEP_MAC", ii = 24, addl = ceiling(tend / 24))
  if (tre_ng > 0)
    # ng/kg/min x 70 kg x 60 min / 1000 = ug per hour, delivered hourly
    ev_list[[length(ev_list) + 1]] <-
      mrgsolve::ev(amt = tre_ng * 70 * 60 / 1000, cmt = "DEP_TRE", ii = 1, addl = ceiling(tend))
  events <- if (length(ev_list)) Reduce(`+`, ev_list) else NULL

  # times at which a mechanical intervention changes the state
  cuts <- numeric(0)
  if (pea_frac > 0) cuts <- c(cuts, 0)
  if (bpa_n    > 0) cuts <- c(cuts, (seq_len(bpa_n) - 1) * bpa_every * 7 * 24)
  cuts <- sort(unique(cuts[cuts < tend]))

  run_seg <- function(mm, t0, t1) {
    o <- if (is.null(events)) {
      mrgsolve::mrgsim(mm, start = t0, end = t1, delta = delta)
    } else {
      mrgsolve::mrgsim(mm, events = events, start = t0, end = t1, delta = delta)
    }
    as.data.frame(o)
  }

  if (!length(cuts)) {
    out <- run_seg(m, 0, tend)
  } else {
    out <- NULL
    state <- NULL
    bounds <- c(cuts, tend)
    cmts <- names(as.list(mrgsolve::init(mod)))
    for (k in seq_along(cuts)) {
      t0 <- cuts[k]; t1 <- bounds[k + 1]
      if (is.null(state)) {
        # the state just before the first procedure is the baseline one
        state <- unlist(run_seg(m, 0, 0)[1, cmts])
      }
      m <- mrgsolve::param(m, list(SEED_IC = 0))
      frac <- if (t0 == 0 && pea_frac > 0) pea_frac else bpa_frac
      state["CLOT"] <- state["CLOT"] * (1 - frac)
      state["OBS"]  <- state["OBS"]  * (1 - frac)
      m <- mrgsolve::init(m, as.list(state))
      seg <- run_seg(m, t0, t1)
      if (!is.null(out)) seg <- seg[seg$time > max(out$time), , drop = FALSE]
      out <- rbind(out, seg)
      state <- unlist(seg[nrow(seg), cmts])
    }
  }
  out$week <- out$time / (7 * 24)
  out
}
