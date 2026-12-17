##############################################################################
# Dilated Cardiomyopathy (DCM) — mrgsolve QSP Model  v2.0 (2026-12-17)
#
# v2 rebuild following the validation of v1 (see dcm_validation_report.md).
# v1 did not have a steady state (aldosterone 200 -> 3.8 pg/mL, BNP 800 -> 16,
# LVEF 25 -> 5 % within a day), mixed units, and gave valsartan a constant
# concentration derived from its dose.  This version is written so that the
# untreated patient IS a steady state by construction: every production term is
# written as kout * (target - state) with the target equal to the baseline when
# no drug is present, and all progression is carried by one explicit injury
# state (INJ).  Setting PROG = 0 therefore gives an exactly stationary heart,
# which is the homeostasis test in the validation report.
#
# Time unit: hours throughout (PK and PD).  Doses are given in mg.
#
# States (30 ODEs)
#   PK  (16): enalapril depot/enalaprilat, carvedilol depot/central,
#             spironolactone depot/canrenone, sacubitril depot/LBQ657,
#             valsartan depot/central, dapagliflozin depot/central,
#             ivabradine depot/central, furosemide depot/central
#   PD  (14): REN, AngII, ALDO, NE, IL6, TGFB, FIB, VOL,
#             LVEDV, LVESV, BNP, NTBNP, GFR, GFRREF,
#             SIXMWT, KCCQ, INJ, CUMHD, CUMHH
#   (PD block is 19 states; 16 + 19 = 35 compartments in total.)
#
# Calibration sources (full list and the achieved values are in
# dcm_validation_report.md; PMIDs are in dcm_references.md):
#   PK      — enalaprilat, carvedilol, canrenone, LBQ657, valsartan,
#             dapagliflozin, ivabradine single/multiple-dose pharmacokinetics
#   SOLVD-Treatment (enalapril)      mortality HR 0.84
#   CONSENSUS (enalapril, NYHA IV)   6-month mortality 26 % vs 44 %
#   COPERNICUS / CIBIS-II / MERIT-HF (beta-blocker) mortality HR 0.65-0.66
#   ANZ carvedilol / MOCHA           LVEF +5 to +8 points, LVEDV -10 to -15 mL
#   RALES (spironolactone)           mortality HR 0.70
#   PARADIGM-HF (sacubitril/valsartan vs enalapril) primary HR 0.80,
#                                    NT-proBNP ratio 0.71 at week 8, BNP up
#   PROVE-HF / EVALUATE-HF (ARNI)    LVEF +9.4 points at 12 months
#   DAPA-HF / EMPEROR-Reduced        primary HR 0.74 / 0.75, KCCQ +6 points,
#                                    eGFR slope -1.1 vs -2.9 mL/min/1.73m2/year
#   SHIFT (ivabradine)               HR -10.9 bpm at 28 days, primary HR 0.82
#   TRED-HF                          40 % relapse 6 months after withdrawal
##############################################################################

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

# ============================================================
# 1. MODEL SPECIFICATION
# ============================================================

code_dcm <- '
$PROB Dilated Cardiomyopathy (DCM) QSP model v2.0 — hours, mg

$PARAM @annotated
// ---------------- Baseline phenotype (reference DCM patient) -------------
LVEF0    : 28    : Baseline LV ejection fraction (%)
LVEDV0   : 240   : Baseline LV end-diastolic volume (mL)
HR0      : 75    : Baseline heart rate (bpm)
BSA      : 1.9   : Body surface area (m2)
ANGII0   : 25    : Baseline angiotensin II (pg/mL)
ALDO0    : 180   : Baseline aldosterone (pg/mL)
NE0      : 550   : Baseline plasma norepinephrine (pg/mL)
FIB0     : 0.18  : Baseline interstitial fibrosis (fraction)
BNP0     : 250   : Baseline BNP (pg/mL)
NTBNP0   : 1600  : Baseline NT-proBNP (pg/mL)
GFR0     : 65    : Baseline eGFR (mL/min/1.73m2)
SIXMWT0  : 330   : Baseline 6-minute walk distance (m)
KCCQ0    : 65    : Baseline KCCQ clinical summary score (points)

// ---------------- Disease progression -------------------------------------
PROG     : 1     : Progression scale (0 = stationary heart, 1 = reference DCM)
KPROG    : 6.0e-5 : Intrinsic injury growth rate (1/h ~ 6.7%/year)
PINJ_AT1 : 0.20  : AT1 signalling amplification of injury growth
PINJ_B1  : 0.45  : beta1 signalling amplification of injury growth
PINJ_FIB : 0.35  : Fibrosis amplification of injury growth
INJ_MAX  : 2.6   : Ceiling of the intrinsic injury state
RECOV    : 1     : Reverse-remodelling capacity (1 = typical non-ischaemic DCM)

// ---------------- PK: enalapril -> enalaprilat -----------------------------
KA_ENA   : 0.70  : Enalapril absorption rate (1/h)
F_ENA    : 0.40  : Enalapril absorbed/converted fraction
CL_ENA   : 7.0   : Enalaprilat clearance (L/h)
V_ENA    : 110   : Enalaprilat volume of distribution (L)
// ---------------- PK: carvedilol -------------------------------------------
KA_CAR   : 1.0   : Carvedilol absorption rate (1/h)
F_CAR    : 0.25  : Carvedilol oral bioavailability
CL_CAR   : 12.0  : Carvedilol clearance (L/h, apparent on absorbed dose)
V_CAR    : 120   : Carvedilol volume of distribution (L)
// ---------------- PK: spironolactone -> canrenone --------------------------
KA_SPR   : 0.60  : Spironolactone absorption rate (1/h)
F_SPR    : 0.35  : Fraction of dose appearing as canrenone
CL_SPR   : 2.52  : Canrenone clearance (L/h)
V_SPR    : 60    : Canrenone volume of distribution (L)
// ---------------- PK: sacubitril -> LBQ657 ---------------------------------
KA_SAC   : 1.20  : Sacubitril absorption rate (1/h)
F_SAC    : 0.60  : Sacubitril -> LBQ657 available fraction
CL_SAC   : 0.90  : LBQ657 clearance (L/h)
V_SAC    : 13    : LBQ657 volume of distribution (L)
// ---------------- PK: valsartan (ARNI component) ---------------------------
KA_VAL   : 1.00  : Valsartan absorption rate (1/h)
F_VAL    : 0.60  : Valsartan bioavailability from the ARNI complex
CL_VAL   : 2.00  : Valsartan clearance (L/h)
V_VAL    : 29    : Valsartan volume of distribution (L)
// ---------------- PK: dapagliflozin ----------------------------------------
KA_DAP   : 1.50  : Dapagliflozin absorption rate (1/h)
F_DAP    : 0.78  : Dapagliflozin bioavailability
CL_DAP   : 3.80  : Dapagliflozin clearance (L/h)
V_DAP    : 70    : Dapagliflozin volume of distribution (L)
// ---------------- PK: ivabradine -------------------------------------------
KA_IVA   : 1.10  : Ivabradine absorption rate (1/h)
F_IVA    : 0.40  : Ivabradine bioavailability
CL_IVA   : 10.1  : Ivabradine clearance (L/h, effective half-life 11 h incl. S18982)
V_IVA    : 160   : Ivabradine volume of distribution (L)
// ---------------- PK: furosemide (background loop diuretic) ---------------
KA_FUR   : 1.50  : Furosemide absorption rate (1/h)
F_FUR    : 0.55  : Furosemide bioavailability
CL_FUR   : 9.0   : Furosemide clearance (L/h)
V_FUR    : 14    : Furosemide volume of distribution (L)

// ---------------- Drug effect (Emax) --------------------------------------
EMAX_ACEI : 0.90  : Max ACE inhibition
EC50_ACEI : 0.005 : Enalaprilat EC50 (mg/L)
EMAX_ARB  : 0.85  : Max AT1 receptor blockade
EC50_ARB  : 0.80  : Valsartan EC50 (mg/L)
EMAX_BB   : 0.80  : Max beta1 blockade
EC50_BB   : 0.012 : Carvedilol EC50 (mg/L)
EMAX_MRA  : 0.85  : Max mineralocorticoid receptor blockade
EC50_MRA  : 0.060 : Canrenone EC50 (mg/L)
EMAX_NEP  : 0.90  : Max neprilysin inhibition
EC50_NEP  : 0.50  : LBQ657 EC50 (mg/L)
EMAX_SGL  : 1.00  : Max SGLT2 inhibition
EC50_SGL  : 0.020 : Dapagliflozin EC50 (mg/L)
EMAX_IVA  : 0.22  : Max If-channel mediated heart-rate reduction
EC50_IVA  : 0.010 : Ivabradine EC50 (mg/L)
EMAX_DIU  : 1.00  : Max loop diuretic effect
EC50_DIU  : 0.60  : Furosemide EC50 (mg/L)

// ---------------- Renin / angiotensin / aldosterone ------------------------
K_REN    : 0.05  : Renin turnover rate (1/h)
A_ACEI   : 1.50  : Reactive renin rise with ACE inhibition
A_ARB    : 0.80  : Reactive renin rise with AT1 blockade
A_MRA    : 0.50  : Reactive renin rise with MR blockade
A_SGL    : 0.30  : Reactive renin rise with SGLT2 inhibition
A_DIU    : 0.60  : Reactive renin rise with loop diuretic
A_NE     : 0.50  : beta1-driven renin release
A_VOL    : 1.00  : Volume-dependent renin suppression
KOUT_ANG : 0.50  : Angiotensin II turnover (1/h)
KOUT_ALD : 0.30  : Aldosterone turnover (1/h)
ALD_BAS  : 0.25  : AngII-independent aldosterone fraction (escape)

// ---------------- Sympathetic nervous system -------------------------------
K_NE     : 0.20  : Norepinephrine turnover (1/h)
G_CI     : 1.20  : Baroreflex gain on cardiac index
G_AT1_NE : 0.20  : AngII facilitation of NE release
BB_SPILL : 0.15  : Reduction of NE spillover by beta-blockade
HR_NE    : 0.25  : Heart-rate sensitivity to beta1 signalling
P_FILL   : 0.45  : Diastolic filling compensation exponent for heart rate

// ---------------- Inflammation and fibrosis --------------------------------
K_IL6    : 0.10  : IL-6 turnover (1/h)
I_NE     : 0.40  : beta1 signalling -> IL-6
I_FIB    : 0.30  : Fibrosis -> IL-6
I_CONG   : 0.30  : Congestion -> IL-6
K_TGFB   : 0.08  : TGF-beta turnover (1/h)
T_AT1    : 0.40  : AT1 signalling -> TGF-beta
T_MR     : 0.40  : MR signalling -> TGF-beta
T_IL6    : 0.20  : IL-6 -> TGF-beta
KF_OFF   : 2.5e-4 : Collagen degradation rate (1/h)
FIB_MAX  : 0.60  : Maximum interstitial fibrosis fraction
D_MRA_F  : 0.35  : MR blockade acceleration of collagen turnover
D_SGL_F  : 0.25  : SGLT2 inhibition acceleration of collagen turnover

// ---------------- Volume / congestion --------------------------------------
K_VOL    : 0.02  : Congestion index turnover (1/h)
V_MR     : 0.35  : MR signalling -> sodium retention
V_AT1    : 0.15  : AT1 signalling -> sodium retention
V_SGL    : 0.20  : SGLT2 inhibition osmotic diuresis
V_NEP    : 0.30  : Natriuretic-peptide mediated natriuresis and venodilation
V_DIU    : 0.12  : Loop diuretic effect on congestion
V_CO     : 0.18  : Low-output driven renal sodium retention
VOL_MIN  : 0.45  : Floor of the congestion index

// ---------------- Remodelling ----------------------------------------------
W_AT1    : 0.14  : Weight of AT1 signalling in the remodelling drive
W_B1     : 0.30  : Weight of beta1 signalling
W_FIB    : 0.15  : Weight of fibrosis
W_VOL    : 0.10  : Weight of congestion (wall stress)
W_IL6    : 0.10  : Weight of inflammation
W_INJ    : 0.21  : Weight of intrinsic injury
B_BB     : 0.15  : Direct beta-blocker reverse remodelling
B_NEP    : 0.06  : Direct neprilysin inhibition reverse remodelling
B_SGL    : 0.09  : Direct SGLT2 inhibition reverse remodelling
B_IVA    : 0.06  : Direct heart-rate reduction reverse remodelling
D_MIN    : 0.15  : Floor of the remodelling drive
P_EDV    : 0.17  : Exponent linking the drive to end-diastolic volume
P_ESV    : 0.38  : Exponent linking the drive to end-systolic volume
K_REM    : 2.0e-4 : Remodelling rate constant (1/h, t1/2 ~ 144 days)

// ---------------- Natriuretic peptides -------------------------------------
K_NEP_B  : 0.90  : Neprilysin-mediated BNP clearance (1/h)
K_OTH_B  : 1.20  : NPR-C and renal BNP clearance (1/h)
K_NT     : 0.40  : NT-proBNP clearance (1/h)
P_WS     : 1.50  : Wall-stress exponent on end-diastolic volume

// ---------------- Renal function -------------------------------------------
K_GFR    : 0.02  : eGFR equilibration rate (1/h)
G_CO     : 0.25  : Cardiac index -> eGFR coupling
DIP_RAAS : 4.0   : Acute eGFR dip with RAAS inhibition (mL/min/1.73m2)
DIP_SGL  : 3.0   : Acute eGFR dip with SGLT2 inhibition (mL/min/1.73m2)
DIP_DIU  : 2.0   : Acute eGFR dip with loop diuretic (mL/min/1.73m2)
SLOPE_G  : 3.3e-4 : Untreated chronic eGFR decline (mL/min/1.73m2 per hour x 1e0)
PG_SGL   : 0.60  : SGLT2 inhibition slowing of eGFR decline
PG_NEP   : 0.25  : ARNI slowing of eGFR decline
PG_AT1   : 0.30  : AT1 signalling acceleration of eGFR decline

// ---------------- Functional capacity --------------------------------------
K_6MWT   : 0.004 : 6MWT adaptation rate (1/h)
S_CI     : 0.25  : Cardiac index -> 6MWT
S_VOL    : 0.20  : Congestion -> 6MWT
S_IL6    : 0.10  : Inflammation -> 6MWT
K_KCCQ   : 0.004 : KCCQ adaptation rate (1/h)
Q_CI     : 45    : Cardiac index -> KCCQ (points per unit relative change)
Q_VOL    : 40    : Congestion -> KCCQ (points per unit relative change)
Q_IL6    : 8     : Inflammation -> KCCQ (points per unit relative change)

// ---------------- Outcome hazard reference values --------------------------
// The hazard model is anchored to FIXED population references, not to the
// baseline of each simulated patient, so that a sicker phenotype really does
// carry a higher hazard (this was the defect that made the first v2 draft
// reproduce CONSENSUS placebo mortality as 11 % instead of 44 %).
NT_REF   : 1600  : Reference NT-proBNP (pg/mL)
EF_REF   : 28    : Reference LV ejection fraction (%)
GFR_REF  : 65    : Reference eGFR (mL/min/1.73m2)
HR_REF   : 75    : Reference heart rate (bpm)

// ---------------- Outcome hazards ------------------------------------------
H0_DEATH : 2.30e-5 : Untreated all-cause mortality hazard (1/h ~ 20%/year)
H0_HFH   : 3.80e-5 : Untreated HF hospitalisation hazard (1/h ~ 28%/year)
HB_NT    : 0.42  : log NT-proBNP ratio -> log hazard
HB_EF    : 0.55  : Hazard per 10 EF points below baseline
HB_VOL   : 0.55  : Congestion -> log hazard
HB_GFR   : 0.60  : Renal dysfunction -> log hazard
HB_HR    : 0.15  : Hazard per 10 bpm above baseline
HB_NT_H  : 0.70  : log NT-proBNP ratio -> log HF-hospitalisation hazard
HB_VOL_H : 1.20  : Congestion -> log HF-hospitalisation hazard
HB_HR_H  : 0.30  : Hazard per 10 bpm above reference (HF hospitalisation)
SD_BB    : 0.25  : Sudden-death reduction by beta-blockade (not via EF)
SD_MRA   : 0.25  : Sudden-death reduction by MR blockade (not via EF)

$CMT @annotated
ENAD   : Enalapril gut depot (mg)
ENAC   : Enalaprilat central (mg)
CARD   : Carvedilol gut depot (mg)
CARC   : Carvedilol central (mg)
SPRD   : Spironolactone gut depot (mg)
CANC   : Canrenone central (mg)
SACD   : Sacubitril gut depot (mg)
LBQC   : LBQ657 central (mg)
VALD   : Valsartan gut depot (mg)
VALC   : Valsartan central (mg)
DAPD   : Dapagliflozin gut depot (mg)
DAPC   : Dapagliflozin central (mg)
IVAD   : Ivabradine gut depot (mg)
IVAC   : Ivabradine central (mg)
FURD   : Furosemide gut depot (mg)
FURC   : Furosemide central (mg)
REN    : Renin activity (normalised to 1 at baseline)
ANGII  : Angiotensin II (pg/mL)
ALDO   : Aldosterone (pg/mL)
NE     : Plasma norepinephrine (pg/mL)
IL6    : Interleukin-6 (normalised to 1 at baseline)
TGFB   : TGF-beta (normalised to 1 at baseline)
FIB    : Interstitial fibrosis (fraction of myocardium)
VOL    : Congestion / volume index (normalised to 1 at baseline)
LVEDV  : LV end-diastolic volume (mL)
LVESV  : LV end-systolic volume (mL)
BNP    : BNP (pg/mL)
NTBNP  : NT-proBNP (pg/mL)
GFR    : eGFR (mL/min/1.73m2)
GFRREF : Structural eGFR reference (mL/min/1.73m2)
SIXMWT : 6-minute walk distance (m)
KCCQ   : KCCQ clinical summary score (points)
INJ    : Intrinsic myocardial injury (normalised to 1 at baseline)
CUMHD  : Cumulative mortality hazard
CUMHH  : Cumulative HF-hospitalisation hazard

$GLOBAL
// Baseline-derived constants, set in $MAIN and used in $ODE
double LVESV0_;     // baseline end-systolic volume (mL)
double CI0_;        // baseline cardiac index (L/min/m2)
double KF_ON_;      // collagen synthesis rate giving FIB0 at steady state
double KSEC_B_;     // BNP secretion rate giving BNP0 at steady state
double KSEC_NT_;    // NT-proBNP secretion rate giving NTBNP0 at steady state
#define EMAXFN(emax, ec50, conc) ((emax) * (conc) / ((ec50) + (conc)))

$MAIN
// ---- Derived baseline constants (make t = 0 a steady state) --------------
LVESV0_ = LVEDV0 * (1.0 - LVEF0 / 100.0);
CI0_    = (LVEDV0 - LVESV0_) * HR0 / 1000.0 / BSA;
KF_ON_  = KF_OFF * FIB0 / (FIB_MAX - FIB0);
KSEC_B_ = (K_NEP_B + K_OTH_B) * BNP0;
KSEC_NT_= K_NT * NTBNP0;

// ---- Initial conditions --------------------------------------------------
REN_0    = 1.0;
ANGII_0  = ANGII0;
ALDO_0   = ALDO0;
NE_0     = NE0;
IL6_0    = 1.0;
TGFB_0   = 1.0;
FIB_0    = FIB0;
VOL_0    = 1.0;
LVEDV_0  = LVEDV0;
LVESV_0  = LVESV0_;
BNP_0    = BNP0;
NTBNP_0  = NTBNP0;
GFR_0    = GFR0;
GFRREF_0 = GFR0;
SIXMWT_0 = SIXMWT0;
KCCQ_0   = KCCQ0;
INJ_0    = 1.0;
CUMHD_0  = 0.0;
CUMHH_0  = 0.0;

$ODE
// ==========================================================================
// 1. PHARMACOKINETICS  (first-order absorption, one-compartment disposition)
// ==========================================================================
double C_ENA = ENAC / V_ENA;   // enalaprilat  (mg/L)
double C_CAR = CARC / V_CAR;   // carvedilol
double C_CAN = CANC / V_SPR;   // canrenone
double C_LBQ = LBQC / V_SAC;   // LBQ657
double C_VAL = VALC / V_VAL;   // valsartan
double C_DAP = DAPC / V_DAP;   // dapagliflozin
double C_IVA = IVAC / V_IVA;   // ivabradine
double C_FUR = FURC / V_FUR;   // furosemide

dxdt_ENAD = -KA_ENA * ENAD;
dxdt_ENAC =  KA_ENA * ENAD * F_ENA - CL_ENA * C_ENA;
dxdt_CARD = -KA_CAR * CARD;
dxdt_CARC =  KA_CAR * CARD * F_CAR - CL_CAR * C_CAR;
dxdt_SPRD = -KA_SPR * SPRD;
dxdt_CANC =  KA_SPR * SPRD * F_SPR - CL_SPR * C_CAN;
dxdt_SACD = -KA_SAC * SACD;
dxdt_LBQC =  KA_SAC * SACD * F_SAC - CL_SAC * C_LBQ;
dxdt_VALD = -KA_VAL * VALD;
dxdt_VALC =  KA_VAL * VALD * F_VAL - CL_VAL * C_VAL;
dxdt_DAPD = -KA_DAP * DAPD;
dxdt_DAPC =  KA_DAP * DAPD * F_DAP - CL_DAP * C_DAP;
dxdt_IVAD = -KA_IVA * IVAD;
dxdt_IVAC =  KA_IVA * IVAD * F_IVA - CL_IVA * C_IVA;
dxdt_FURD = -KA_FUR * FURD;
dxdt_FURC =  KA_FUR * FURD * F_FUR - CL_FUR * C_FUR;

// ==========================================================================
// 2. DRUG EFFECTS
// ==========================================================================
double E_ACEI = EMAXFN(EMAX_ACEI, EC50_ACEI, C_ENA);
double E_ARB  = EMAXFN(EMAX_ARB,  EC50_ARB,  C_VAL);
double E_BB   = EMAXFN(EMAX_BB,   EC50_BB,   C_CAR);
double E_MRA  = EMAXFN(EMAX_MRA,  EC50_MRA,  C_CAN);
double E_NEP  = EMAXFN(EMAX_NEP,  EC50_NEP,  C_LBQ);
double E_SGL  = EMAXFN(EMAX_SGL,  EC50_SGL,  C_DAP);
double E_IVA  = EMAXFN(EMAX_IVA,  EC50_IVA,  C_IVA);
double E_DIU  = EMAXFN(EMAX_DIU,  EC50_DIU,  C_FUR);

// ==========================================================================
// 3. HAEMODYNAMICS (algebraic)
// ==========================================================================
double SB1   = (NE / NE0) * (1.0 - E_BB);          // beta1 receptor signalling
double HR    = HR0 * (1.0 + HR_NE * (SB1 - 1.0)) * (1.0 - E_IVA);
if (HR < 40.0) HR = 40.0;
double FILL  = pow(HR0 / HR, P_FILL);              // longer diastole fills more
double SV    = (LVEDV - LVESV) * FILL;             // stroke volume (mL)
double COi   = SV * HR / 1000.0;                   // cardiac output (L/min)
double CI    = COi / BSA;                           // cardiac index
if (CI < 0.5) CI = 0.5;
double EFi   = 100.0 * (LVEDV - LVESV) / LVEDV;    // ejection fraction (%)

// ==========================================================================
// 4. NEUROHORMONAL AXES
// ==========================================================================
// --- Renin (reactive rise with every neurohormonal blocker and diuretic) ---
double REN_T = 1.0 + A_ACEI * E_ACEI + A_ARB * E_ARB + A_MRA * E_MRA
                   + A_SGL * E_SGL + A_DIU * E_DIU
                   + A_NE * (SB1 - 1.0) + A_VOL * (1.0 - VOL);
if (REN_T < 0.1) REN_T = 0.1;
dxdt_REN = K_REN * (REN_T - REN);

// --- Angiotensin II: renin-driven production, ACE inhibition blocks it -----
dxdt_ANGII = KOUT_ANG * (ANGII0 * REN * (1.0 - E_ACEI) - ANGII);
double SAT1 = (ANGII / ANGII0) * (1.0 - E_ARB);    // AT1 receptor signalling

// --- Aldosterone: AngII-dependent plus an escape fraction ------------------
double ALDO_T = ALDO0 * (ALD_BAS + (1.0 - ALD_BAS) * SAT1);
dxdt_ALDO = KOUT_ALD * (ALDO_T - ALDO);
double SMR = (ALDO / ALDO0) * (1.0 - E_MRA);       // MR signalling

// --- Norepinephrine: baroreflex response to low cardiac index --------------
double NE_T = NE0 * (1.0 + G_CI * (CI0_ / CI - 1.0) + G_AT1_NE * (SAT1 - 1.0))
                  * (1.0 - BB_SPILL * E_BB);
if (NE_T < 50.0) NE_T = 50.0;
dxdt_NE = K_NE * (NE_T - NE);

// ==========================================================================
// 5. INFLAMMATION AND FIBROSIS
// ==========================================================================
double IL6_T = 1.0 + I_NE * (SB1 - 1.0) + I_FIB * (FIB / FIB0 - 1.0)
                   + I_CONG * (VOL - 1.0);
if (IL6_T < 0.1) IL6_T = 0.1;
dxdt_IL6 = K_IL6 * (IL6_T - IL6);

double TGFB_T = 1.0 + T_AT1 * (SAT1 - 1.0) + T_MR * (SMR - 1.0)
                    + T_IL6 * (IL6 - 1.0);
if (TGFB_T < 0.05) TGFB_T = 0.05;
dxdt_TGFB = K_TGFB * (TGFB_T - TGFB);

double FIB_DEG = KF_OFF * (1.0 + D_MRA_F * E_MRA + D_SGL_F * E_SGL);
dxdt_FIB = KF_ON_ * TGFB * (FIB_MAX - FIB) - FIB_DEG * FIB;

// ==========================================================================
// 6. VOLUME / CONGESTION
// ==========================================================================
double VOL_T = 1.0 + V_MR * (SMR - 1.0) + V_AT1 * (SAT1 - 1.0)
                   + V_CO * (CI0_ / CI - 1.0)
                   - V_SGL * E_SGL - V_DIU * E_DIU - V_NEP * E_NEP;
if (VOL_T < VOL_MIN) VOL_T = VOL_MIN;
dxdt_VOL = K_VOL * (VOL_T - VOL);

// ==========================================================================
// 7. INTRINSIC INJURY AND VENTRICULAR REMODELLING
// ==========================================================================
double INJ_AMP = 1.0 + PINJ_AT1 * (SAT1 - 1.0) + PINJ_B1 * (SB1 - 1.0)
                     + PINJ_FIB * (FIB / FIB0 - 1.0);
if (INJ_AMP < 0.0) INJ_AMP = 0.0;
dxdt_INJ = PROG * KPROG * INJ * INJ_AMP * (1.0 - INJ / INJ_MAX);

double DRIVE = W_AT1 * SAT1 + W_B1 * SB1 + W_FIB * (FIB / FIB0)
             + W_VOL * VOL + W_IL6 * IL6 + W_INJ * INJ
             - RECOV * (B_BB * E_BB + B_NEP * E_NEP + B_SGL * E_SGL
                        + B_IVA * E_IVA);
if (DRIVE < D_MIN) DRIVE = D_MIN;

double EDV_T = LVEDV0  * pow(DRIVE, P_EDV);
double ESV_T = LVESV0_ * pow(DRIVE, P_ESV);
dxdt_LVEDV = K_REM * (EDV_T - LVEDV);
dxdt_LVESV = K_REM * (ESV_T - LVESV);

// ==========================================================================
// 8. NATRIURETIC PEPTIDES
// ==========================================================================
// Wall stress rises with chamber size and filling pressure (congestion)
double WS = pow(LVEDV / LVEDV0, P_WS) * VOL;
dxdt_BNP   = KSEC_B_ * WS - (K_NEP_B * (1.0 - E_NEP) + K_OTH_B) * BNP;
dxdt_NTBNP = KSEC_NT_ * WS - K_NT * pow(GFR / GFR0, 0.8) * NTBNP;

// ==========================================================================
// 9. RENAL FUNCTION
// ==========================================================================
// Structural reference declines over time; SGLT2i/ARNI slow it, AngII speeds it
dxdt_GFRREF = -SLOPE_G * (1.0 + PG_AT1 * (SAT1 - 1.0))
                       * (1.0 - PG_SGL * E_SGL - PG_NEP * E_NEP);
double GFR_T = GFRREF * (1.0 + G_CO * (CI / CI0_ - 1.0))
               - DIP_RAAS * (E_ACEI + E_ARB + 0.3 * E_NEP)
               - DIP_SGL * E_SGL - DIP_DIU * E_DIU;
if (GFR_T < 5.0) GFR_T = 5.0;
dxdt_GFR = K_GFR * (GFR_T - GFR);

// ==========================================================================
// 10. FUNCTIONAL CAPACITY AND SYMPTOMS
// ==========================================================================
double MWT_T = SIXMWT0 * (1.0 + S_CI * (CI / CI0_ - 1.0)
                              - S_VOL * (VOL - 1.0) - S_IL6 * (IL6 - 1.0));
if (MWT_T < 0.0) MWT_T = 0.0;
dxdt_SIXMWT = K_6MWT * (MWT_T - SIXMWT);

double KCCQ_T = KCCQ0 + Q_CI * (CI / CI0_ - 1.0) - Q_VOL * (VOL - 1.0)
                      - Q_IL6 * (IL6 - 1.0);
if (KCCQ_T > 100.0) KCCQ_T = 100.0;
if (KCCQ_T < 0.0)   KCCQ_T = 0.0;
dxdt_KCCQ = K_KCCQ * (KCCQ_T - KCCQ);

// ==========================================================================
// 11. OUTCOME HAZARDS
// ==========================================================================
double LNR = HB_NT * log(NTBNP / NT_REF)
           + HB_EF * (EF_REF - EFi) / 10.0
           + HB_VOL * (VOL - 1.0)
           + HB_GFR * (1.0 - GFR / GFR_REF)
           + HB_HR * (HR - HR_REF) / 10.0;
double LNRH = HB_NT_H * log(NTBNP / NT_REF)
            + HB_EF * (EF_REF - EFi) / 10.0
            + HB_VOL_H * (VOL - 1.0)
            + HB_GFR * (1.0 - GFR / GFR_REF)
            + HB_HR_H * (HR - HR_REF) / 10.0;
dxdt_CUMHD = H0_DEATH * exp(LNR) * (1.0 - SD_BB * E_BB) * (1.0 - SD_MRA * E_MRA);
dxdt_CUMHH = H0_HFH  * exp(LNRH);

$TABLE
double SB1_o  = (NE / NE0) * (1.0 - EMAXFN(EMAX_BB, EC50_BB, CARC / V_CAR));
double HR_o   = HR0 * (1.0 + HR_NE * (SB1_o - 1.0))
                * (1.0 - EMAXFN(EMAX_IVA, EC50_IVA, IVAC / V_IVA));
if (HR_o < 40.0) HR_o = 40.0;
double FILL_o = pow(HR0 / HR_o, P_FILL);
double SV_o   = (LVEDV - LVESV) * FILL_o;

capture EF        = 100.0 * (LVEDV - LVESV) / LVEDV;
capture SVOL      = SV_o;
capture HRATE     = HR_o;
capture CO        = SV_o * HR_o / 1000.0;
capture CARDIDX   = SV_o * HR_o / 1000.0 / BSA;
capture LVEDVI    = LVEDV / BSA;
capture LVESVI    = LVESV / BSA;
capture SURV      = exp(-CUMHD);
capture HFHFREE   = exp(-CUMHH);
capture EVENTFREE = exp(-(CUMHD + CUMHH));
capture NYHA      = (EF < 20 ? 3.6 : EF < 28 ? 3.1 : EF < 35 ? 2.6 : EF < 45 ? 2.1 : 1.6);
capture CENA      = ENAC / V_ENA;
capture CCAR      = CARC / V_CAR;
capture CCAN      = CANC / V_SPR;
capture CLBQ      = LBQC / V_SAC;
capture CVAL      = VALC / V_VAL;
capture CDAP      = DAPC / V_DAP;
capture CIVA      = IVAC / V_IVA;
capture CFUR      = FURC / V_FUR;
capture EACEI     = EMAXFN(EMAX_ACEI, EC50_ACEI, ENAC / V_ENA);
capture EARB      = EMAXFN(EMAX_ARB,  EC50_ARB,  VALC / V_VAL);
capture EBB       = EMAXFN(EMAX_BB,   EC50_BB,   CARC / V_CAR);
capture EMRA      = EMAXFN(EMAX_MRA,  EC50_MRA,  CANC / V_SPR);
capture ENEP      = EMAXFN(EMAX_NEP,  EC50_NEP,  LBQC / V_SAC);
capture ESGL      = EMAXFN(EMAX_SGL,  EC50_SGL,  DAPC / V_DAP);
capture EIVAC     = EMAXFN(EMAX_IVA,  EC50_IVA,  IVAC / V_IVA);
'

mod_dcm <- mcode_cache("dcm_qsp_v2", code_dcm)

# ============================================================
# 2. REGIMEN BUILDER
# ============================================================
# Doses are target (guideline) doses unless given explicitly.
DCM_DOSES <- list(
  enalapril      = list(cmt = "ENAD", amt = 10,  ii = 12),   # 10 mg BID
  carvedilol     = list(cmt = "CARD", amt = 25,  ii = 12),   # 25 mg BID
  spironolactone = list(cmt = "SPRD", amt = 25,  ii = 24),   # 25 mg QD
  sacubitril     = list(cmt = "SACD", amt = 97,  ii = 12),   # Entresto 97/103 BID
  valsartan      = list(cmt = "VALD", amt = 103, ii = 12),
  dapagliflozin  = list(cmt = "DAPD", amt = 10,  ii = 24),   # 10 mg QD
  ivabradine     = list(cmt = "IVAD", amt = 7.5, ii = 12),   # 7.5 mg BID
  furosemide     = list(cmt = "FURD", amt = 40,  ii = 24)    # 40 mg QD background
)

#' Build a dosing event table.
#'
#' @param drugs character vector of drug names (see DCM_DOSES), optionally a
#'   named numeric vector giving the dose in mg.
#' @param start,end start and end of dosing (hours). ARNI adds both the
#'   sacubitril and valsartan components automatically.
dcm_regimen <- function(drugs = character(), start = 0, end = 8766,
                        doses = NULL) {
  if ("arni" %in% drugs) {
    drugs <- setdiff(drugs, "arni")
    drugs <- c(drugs, "sacubitril", "valsartan")
  }
  if (length(drugs) == 0) {
    return(data.frame(ID = 1, time = 0, amt = 0, cmt = 1, evid = 0,
                      ii = 0, addl = 0))
  }
  ev_list <- lapply(drugs, function(d) {
    spec <- DCM_DOSES[[d]]
    if (is.null(spec)) stop("unknown drug: ", d)
    amt <- if (!is.null(doses) && d %in% names(doses)) doses[[d]] else spec$amt
    n   <- max(0, floor((end - start) / spec$ii))
    data.frame(ID = 1, time = start, amt = amt, cmt = spec$cmt,
               evid = 1, ii = spec$ii, addl = n)
  })
  out <- do.call(rbind, ev_list)
  out[order(out$time), ]
}

#' Simulate one regimen.
#'
#' @param drugs drugs started at t = 0 (see dcm_regimen)
#' @param days simulation length in days
#' @param delta observation spacing in hours
#' @param params named list/vector of parameter overrides
#' @param events optional pre-built event table (overrides `drugs`)
dcm_sim <- function(drugs = character(), days = 365, delta = 24,
                    params = NULL, events = NULL, doses = NULL) {
  end_h <- days * 24
  ev <- if (!is.null(events)) events else
    dcm_regimen(drugs, start = 0, end = end_h, doses = doses)
  m <- mod_dcm
  if (!is.null(params)) m <- param(m, params)
  m %>%
    data_set(ev) %>%
    mrgsim(end = end_h, delta = delta, hmax = 2, obsonly = TRUE) %>%
    as.data.frame()
}

# ============================================================
# 3. TREATMENT SCENARIOS
# ============================================================
# Each scenario is a list of drug sets with the hour at which they start.
DCM_SCENARIOS <- list(
  "01_untreated"            = c("furosemide"),
  "02_ACEi"                 = c("furosemide", "enalapril"),
  "03_BB"                   = c("furosemide", "carvedilol"),
  "04_ACEi_BB"              = c("furosemide", "enalapril", "carvedilol"),
  "05_ACEi_BB_MRA"          = c("furosemide", "enalapril", "carvedilol",
                                "spironolactone"),
  "06_ARNI_BB_MRA"          = c("furosemide", "arni", "carvedilol",
                                "spironolactone"),
  "07_quadruple"            = c("furosemide", "arni", "carvedilol",
                                "spironolactone", "dapagliflozin"),
  "08_quadruple_ivabradine" = c("furosemide", "arni", "carvedilol",
                                "spironolactone", "dapagliflozin",
                                "ivabradine"),
  "09_ACEi_BB_MRA_SGLT2i"   = c("furosemide", "enalapril", "carvedilol",
                                "spironolactone", "dapagliflozin"),
  "10_MRA_only"             = c("furosemide", "spironolactone")
)

#' Run every scenario in DCM_SCENARIOS and return a long data frame.
dcm_run_scenarios <- function(days = 365, delta = 24, params = NULL) {
  do.call(rbind, lapply(names(DCM_SCENARIOS), function(nm) {
    out <- dcm_sim(DCM_SCENARIOS[[nm]], days = days, delta = delta,
                   params = params)
    out$scenario <- nm
    out$week <- out$time / 168
    out
  }))
}

#' Two-arm virtual trial: a run-in on `background`, then randomisation.
#'
#' Returns one data frame per arm with the cumulative hazards, from which the
#' hazard ratio over the trial is computed as the ratio of cumulative hazards.
dcm_trial <- function(background, arm_a, arm_b,
                      runin_days = 180, trial_days = 912,
                      params = NULL) {
  total_days <- runin_days + trial_days
  run_arm <- function(drugs_after) {
    ev <- rbind(
      dcm_regimen(background, start = 0, end = runin_days * 24),
      dcm_regimen(drugs_after, start = runin_days * 24,
                  end = total_days * 24)
    )
    out <- dcm_sim(days = total_days, delta = 24, params = params, events = ev)
    out$phase <- ifelse(out$time < runin_days * 24, "run-in", "randomised")
    out
  }
  list(a = run_arm(arm_a), b = run_arm(arm_b),
       runin_h = runin_days * 24, end_h = total_days * 24)
}

#' Hazard ratio between the two arms of a dcm_trial over the randomised period.
dcm_hr <- function(tr, what = c("death", "hfh", "composite")) {
  what <- match.arg(what)
  cumh <- function(df) {
    i0 <- which.min(abs(df$time - tr$runin_h))
    i1 <- which.min(abs(df$time - tr$end_h))
    d <- df$CUMHD[i1] - df$CUMHD[i0]
    h <- df$CUMHH[i1] - df$CUMHH[i0]
    switch(what, death = d, hfh = h, composite = d + h)
  }
  cumh(tr$b) / cumh(tr$a)
}

# ============================================================
# 4. VIRTUAL POPULATION
# ============================================================
#' Draw a virtual DCM population (log-normal on the severity parameters).
dcm_vpop <- function(n = 200, seed = 20261217) {
  set.seed(seed)
  data.frame(
    ID      = seq_len(n),
    LVEF0   = pmin(45, pmax(12, rnorm(n, 28, 6))),
    LVEDV0  = pmax(150, rnorm(n, 240, 45)),
    NTBNP0  = exp(rnorm(n, log(1600), 0.75)),
    BNP0    = exp(rnorm(n, log(250), 0.70)),
    NE0     = exp(rnorm(n, log(550), 0.35)),
    GFR0    = pmax(20, rnorm(n, 65, 18)),
    FIB0    = pmin(0.45, pmax(0.05, rnorm(n, 0.18, 0.06))),
    HR0     = pmax(55, rnorm(n, 75, 12)),
    PROG    = exp(rnorm(n, 0, 0.45)),
    RECOV   = exp(rnorm(n, 0, 0.35))
  )
}

# ============================================================
# 5. QUICK DEMONSTRATION (only when run as a script)
# ============================================================
if (sys.nframe() == 0) {
  res <- dcm_run_scenarios(days = 365)
  summ <- res %>%
    filter(time %in% c(0, 84 * 24, 182 * 24, 365 * 24)) %>%
    transmute(scenario, day = time / 24,
              EF = round(EF, 1), LVEDV = round(LVEDV),
              NTproBNP = round(NTBNP), BNP = round(BNP),
              HR = round(HRATE), SixMWT = round(SIXMWT),
              KCCQ = round(KCCQ), eGFR = round(GFR, 1),
              Surv = round(SURV, 3))
  print(summ, row.names = FALSE)
  cat("\nDCM QSP model v2.0 — scenarios run successfully.\n")
}
