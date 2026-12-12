# =============================================================================
#  Calcific Aortic Valve Stenosis (CAVS / AS) — QSP model, v2 (2026-12-12)
#  석회화 대동맥판 협착증 — 정량적 시스템 약리학 모델 v2
#
#  source("as_mrgsolve_model.R") defines AS_MODEL_CODE and as_model().
#  Scenarios, the virtual cohorts and every README number live in as_sim.R;
#  the checks are in as_validation.R (output: as_validation_output.txt).
#
#  TIME UNIT: DAYS everywhere (PK rate constants are per day, too).
#  Amounts: mg. Concentrations: rosuvastatin, MK-7, ramiprilat ng/mL;
#  evolocumab, denosumab ug/mL (= mg/L).
#
#  Structure (33 ODE states)
#   PK (13)      rosuvastatin 2-cmt oral; evolocumab SC + linear/MM elimination;
#                denosumab SC + linear/MM elimination; MK-7 oral 1-cmt;
#                ramipril -> ramiprilat 1-cmt; pelacarsen-like Lp(a) ASO
#                SC depot -> liver.
#   Lipids (2)   LDL-C (statin inhibits production, PCSK9i raises clearance),
#                Lp(a) (ASO inhibits production, PCSK9i raises clearance).
#   Valve (7)    OXPL (valvular oxidised-phospholipid burden, mostly carried
#                by Lp(a)), INFL (valve macrophage inflammation), RANKL (free
#                valvular RANKL), OSTEO (osteogenic VIC programme), MGPC
#                (carboxylated MGP fraction), CS (CT Agatston score, AU;
#                calcification begets calcification: dCS ~ CS), CTX (serum
#                bone-resorption marker = denosumab target engagement).
#   LV (6)       ANG (angiotensin II index), LVMI (g/m2), ECV (diffuse
#                interstitial fibrosis, %), LGE (replacement fibrosis,
#                % LV mass, irreversible), LVEF (%), NTPRO (pg/mL).
#   Switch (1)   AVR (index patient; set to 1 by a dose record).
#   Cohort (4)   C_AS asymptomatic native valve, C_SS symptomatic native valve,
#                C_AVR alive after AVR, C_D dead — a Markov cohort whose
#                transition hazards are driven by the mechanistic native-valve
#                trajectory (peak velocity) of the same patient type.
#
#  Haemodynamics are algebraic (beat-to-beat is far faster than days):
#   AVA_native = AVA_MIN + (AVA_N - AVA_MIN) / (1 + CS / CS50)
#      CS50 is set so that the sex-specific CT thresholds for severe AS
#      (men ~2,000 AU, women ~1,200-1,300 AU; Clavel 2013, Pawade 2018)
#      map onto AVA ~1.0 cm2.
#   Gorlin: MPG = (Q / (44.3 * AVA))^2, Q = SV / ejection time;
#   Vmax = sqrt(MPG / 2.4) (MPG ~ 2.4 Vmax^2).
#   Valvulo-arterial impedance Zva = (SBP + MPG) / SVI drives LV remodelling.
#
#  Calibration sources (numbers and PMIDs in as_references.md,
#  checks and results in as_validation_output.txt):
#   PK: rosuvastatin label/Martin 2003; evolocumab label/Kasichayanula 2018;
#       denosumab label/Sutjandra 2011; MK-7 Schurgers 2007; ramipril label;
#       pelacarsen Tsimikas 2020.
#   Lipids: STELLAR-type rosuvastatin dose response; FOURIER LDL and Lp(a).
#   Valve: Otto 1997 / Rosenhek 2000 / Pellikka 2005 haemodynamic progression
#       and event-free survival; Nguyen 2015 calcium progression; Capoulade
#       2015 Lp(a)/OxPL; SALTIRE, SEAS, ASTRONOMER (lipid lowering null);
#       SALTIRE2 (denosumab null); BASIK2 (MK-7 null).
#   LV: RIAS (ramipril, LV mass); Everett 2020 (LGE progression, no
#       regression after AVR); PARTNER B (1-y mortality with and without TAVR).
#  Weights that could not be identified from data are labelled ASSUMPTION.
# =============================================================================

AS_MODEL_CODE <- '
$PROB Calcific aortic stenosis QSP model v2 (time in days)

$PARAM @annotated
// ---------------- patient ----------------
AGE      : 72    : Age at t = 0 (y)
SEX      : 0     : 0 = male, 1 = female
BSA      : 1.90  : Body surface area (m2)
SBP      : 140   : Systolic blood pressure (mmHg)
CS0      : 1200  : Aortic valve calcium score at t = 0 (AU)
LDL0     : 3.2   : Untreated LDL-C (mmol/L)
LPA0     : 30    : Untreated Lp(a) (mg/dL)
LGE0     : 0     : Replacement fibrosis at t = 0 (% LV mass)
COMORB   : 1.0   : Multiplier on background mortality
PHOS_F   : 1.0   : Multiplier on calcification (CKD / mineral stress)
BAV      : 0     : 1 = bicuspid valve (faster calcification)
COH_SYM0 : 0     : Fraction of cohort symptomatic at t = 0

// ---------------- valve calcification ----------------
KCS      : 0.00060 : Calcium score relative growth at OSTEO = 1, CS -> 0 (1/d)
CSMAX    : 6000  : Calcium score ceiling (AU) (relative growth falls with CS, Nguyen 2015)
BAV_F    : 1.35  : Calcification multiplier for bicuspid valves (ASSUMPTION)
LDLREF   : 3.2   : LDL-C at which OXPL = 1 (mmol/L)
LPAREF   : 30    : Lp(a) at which OXPL = 1 (mg/dL)
W_LDL    : 0.15  : Share of LDL in valvular OxPL delivery (rest Lp(a))
W_INF    : 0.33  : Share of OSTEO drive from inflammation (fitted, Capoulade 2015)
W_RANK   : 0.05  : Share of OSTEO drive from RANKL (fitted, SALTIRE2 null)
A_RANK   : 0.5   : Sensitivity of valve RANKL to inflammation
G_MGP    : 0.15  : Max OSTEO reduction at full MGP carboxylation (fitted, BASIK2)
K_OXPL   : 0.0077 : OxPL turnover (1/d, t1/2 90 d)
K_INF    : 0.023 : Inflammation turnover (1/d, t1/2 30 d)
K_RANK   : 0.05  : Valve RANKL turnover (1/d)
K_OST    : 0.0039 : Osteogenic programme turnover (1/d, t1/2 180 d)
STAT_INF : 0.10  : Max pleiotropic anti-inflammatory statin effect (ASSUMPTION)

// ---------------- haemodynamics ----------------
AVA_N    : 3.5   : Normal aortic valve area (cm2)
AVA_MIN  : 0.40  : Asymptotic minimum area (cm2)
CS50_M   : 480   : Calcium score halving the area excess, men (AU)
CS50_F   : 300   : Same, women (AU)
EOA      : 1.80  : Prosthesis effective orifice area after AVR (cm2)
SV_N     : 80    : Stroke volume at normal LVEF (mL)
ET       : 0.30  : Ejection time (s)
EF_N     : 63    : Normal LVEF (%)
ZREF     : 3.3   : Reference valvulo-arterial impedance (mmHg per mL/m2)

// ---------------- LV ----------------
LVMI_N   : 88    : LV mass index with no pressure overload (g/m2)
A_LVH    : 1.0   : Exponent of LVMI on Zva / ZREF
G_ANG_M  : 0.06  : LVMI change per unit change of AngII index (fitted, RIAS)
K_LVMI   : 0.0058 : LV mass turnover (1/d, t1/2 120 d)
ECV_N    : 26    : Normal extracellular volume fraction (%)
C_ECV    : 3.0   : ECV rise per unit Zva above ZREF (%)
G_ANG_E  : 0.30  : ECV sensitivity to AngII index
K_ECV    : 0.0019 : Diffuse fibrosis turnover (1/d, t1/2 1 y)
K_LGE    : 0.0080 : Replacement fibrosis growth per unit Zva above Z_LGE (%LV/d)
LGE_MAX  : 40    : Ceiling of replacement fibrosis (% LV mass)
Z_LGE    : 4.0   : Zva threshold for replacement fibrosis
A_EFZ    : 8.0   : LVEF loss per unit Zva above Z_EF (%)
Z_EF     : 4.8   : Zva threshold for afterload mismatch
A_EFL    : 0.5   : LVEF loss per % LGE
K_EF     : 0.0116 : LVEF adaptation rate (1/d, t1/2 60 d)
NT_N     : 120   : NT-proBNP with no overload (pg/mL)
B_NTZ    : 1.2   : log NT-proBNP per unit Zva above ZREF
B_NTE    : 0.35  : log NT-proBNP per 10 % LVEF below EF_N
B_NTL    : 0.30  : log NT-proBNP per 10 % LGE
K_NT     : 10    : NT-proBNP elimination (1/d)

// ---------------- clinical (cohort) ----------------
HSMAX    : 0.38  : Max symptom-onset hazard (1/y)
VS50     : 3.8   : Native Vmax at half-max symptom hazard (m/s)
NS       : 5     : Hill coefficient of symptom hazard on Vmax
BS       : 1.10  : log sudden-death hazard per m/s
SD4      : 0.010 : Sudden-death hazard, asymptomatic, at Vmax 4 (1/y)
HD4      : 0.30  : AS death hazard once symptomatic, untreated, Vmax 4 (1/y)
BD       : 0.30  : log symptomatic death hazard per m/s
GOMP_A   : 3.6e-5 : Background mortality, Gompertz scale (1/y)
GOMP_B   : 0.09  : Background mortality, Gompertz slope (1/y of age)
KREF     : 4.0   : Referral rate symptomatic -> AVR (1/y; 0 = no AVR)
KEARLY   : 0     : Early-AVR rate for asymptomatic patients (1/y)
EARLY_V  : 4.0   : Native Vmax at which early AVR becomes active (m/s)
PROC_M   : 0.01  : Procedural (30-day) mortality of AVR
POST_F   : 1.0   : Background-mortality multiplier after AVR

// ---------------- rosuvastatin ----------------
ROS_F    : 0.20  : Oral bioavailability
ROS_KA   : 6    : Absorption (1/d)
ROS_CL   : 1174  : Clearance (L/d, 48.9 L/h)
ROS_V1   : 110    : Central volume (L)
ROS_Q    : 22    : Intercompartmental clearance (L/d)
ROS_V2   : 24    : Peripheral volume (L) (Vss 134 L, Martin 2003)
ROS_EMAX : 0.60  : Max fractional inhibition of LDL production
ROS_EC50 : 0.13  : EC50 (ng/mL)

// ---------------- evolocumab ----------------
EVO_F    : 0.72  : SC bioavailability
EVO_KA   : 0.5  : Absorption (1/d)
EVO_V    : 3.8   : Volume (L)
EVO_CL   : 0.22  : Linear clearance (L/d)
EVO_VM   : 0.5   : Target-mediated max elimination (mg/d)
EVO_KM   : 2.0   : Target-mediated Km (ug/mL)
EVO_SMAX : 1.65  : Max fractional increase of LDL clearance
EVO_EC50 : 1.0   : EC50 (ug/mL)
EVO_LPA  : 0.40  : Max fractional increase of Lp(a) clearance

// ---------------- denosumab ----------------
DMB_F    : 0.62  : SC bioavailability
DMB_KA   : 0.20  : Absorption (1/d)
DMB_V    : 3.8   : Volume (L)
DMB_CL   : 0.085 : Linear clearance (L/d)
DMB_VM   : 0.030 : Target-mediated max elimination (mg/d)
DMB_KM   : 0.30  : Target-mediated Km (ug/mL)
DMB_IC50 : 0.02  : IC50 for RANKL neutralisation (ug/mL)
DMB_IMAX : 0.95  : Max RANKL neutralisation
CTX0     : 0.50  : Baseline serum CTX (ng/mL)
K_CTX    : 0.25  : CTX turnover (1/d)

// ---------------- vitamin K2 (MK-7) ----------------
MK7_F    : 1.0   : Bioavailability (folded into CL/F, V/F)
MK7_KA   : 16   : Absorption (1/d)
MK7_V    : 360   : V/F (L)
MK7_CL   : 52    : CL/F (L/d, t1/2 ~4.8 d: 7-8x accumulation, Schurgers 2007)
MK7_EMAX : 0.80  : Max carboxylation of the uncarboxylated MGP pool
MK7_EC50 : 18   : EC50 (ng/mL)
MGPC0    : 0.40  : Baseline carboxylated MGP fraction
DPUC0    : 600   : Baseline dp-ucMGP (pmol/L)
K_MGP    : 0.05  : MGP carboxylation turnover (1/d)

// ---------------- ramipril ----------------
RAM_F    : 0.44  : Fraction of dose appearing as ramiprilat
RAM_KA   : 8.0   : Absorption/conversion (1/d)
RAM_V    : 500   : Ramiprilat volume (L)
RAM_CL   : 900   : Ramiprilat clearance (L/d)
RAM_IMAX : 0.90  : Max AngII suppression
RAM_IC50 : 0.50  : IC50 (ng/mL)
K_ANG    : 1.0   : AngII-index turnover (1/d)

// ---------------- Lp(a) antisense ----------------
ASO_KA   : 1.0   : SC -> liver transfer (1/d)
ASO_KE   : 0.028 : Liver elimination (1/d, t1/2 ~25 d)
ASO_IMAX : 0.90  : Max inhibition of Lp(a) production
ASO_IC50 : 30    : IC50 (liver amount, mg)

// ---------------- lipid turnover ----------------
K_LDL    : 0.35  : LDL fractional catabolic rate (1/d)
K_LPA    : 0.30  : Lp(a) fractional catabolic rate (1/d)

$CMT @annotated
ROS_GUT  : Rosuvastatin gut (mg)
ROS_C    : Rosuvastatin central (mg)
ROS_P    : Rosuvastatin peripheral (mg)
EVO_SC   : Evolocumab SC depot (mg)
EVO_C    : Evolocumab central (mg)
DMB_SC   : Denosumab SC depot (mg)
DMB_C    : Denosumab central (mg)
MK7_GUT  : MK-7 gut (mg)
MK7_C    : MK-7 central (mg)
RAM_GUT  : Ramipril gut (mg)
RAM_C    : Ramiprilat central (mg)
ASO_SC   : Lp(a) ASO SC depot (mg)
ASO_LIV  : Lp(a) ASO liver (mg)
LDL      : LDL-C (mmol/L)
LPA      : Lp(a) (mg/dL)
OXPL     : Valvular OxPL burden (index)
INFL     : Valve inflammation (index)
RANKL    : Free valvular RANKL (index)
OSTEO    : Osteogenic VIC programme (index)
MGPC     : Carboxylated MGP fraction
CS       : Aortic valve calcium score (AU)
CTX      : Serum CTX (ng/mL)
ANG      : Angiotensin II (index)
LVMI     : LV mass index (g/m2)
ECV      : Extracellular volume (%)
LGE      : Replacement fibrosis (% LV mass)
LVEF     : LV ejection fraction (%)
NTPRO    : NT-proBNP (pg/mL)
AVR      : Index patient has had AVR (0/1)
C_AS     : Cohort: asymptomatic, native valve
C_SS     : Cohort: symptomatic, native valve
C_AVR    : Cohort: alive after AVR
C_D      : Cohort: dead

$GLOBAL
struct Hemo { double AVAn, AVA, SV, SVI, MPG, Vmax, MPGn, Vn, Zva; };
Hemo hemo(double cs, double cs50, double avan, double avamin, double eoa,
          double avr, double ef, double svn, double efn, double bsa,
          double et, double sbp) {
  Hemo h;
  double c = cs > 0 ? cs : 0;
  h.AVAn = avamin + (avan - avamin) / (1.0 + c / cs50);
  h.AVA  = avr > 0.5 ? eoa : h.AVAn;
  double e = ef > 5 ? ef : 5;
  h.SV   = svn * e / efn;
  h.SVI  = h.SV / bsa;
  double q = h.SV / et;
  h.MPG  = pow(q / (44.3 * h.AVA), 2.0);
  h.MPGn = pow(q / (44.3 * h.AVAn), 2.0);
  h.Vmax = sqrt(h.MPG / 2.4);
  h.Vn   = sqrt(h.MPGn / 2.4);
  h.Zva  = (sbp + h.MPG) / h.SVI;
  return h;
}
double pos(double x) { return x > 0 ? x : 0; }

$MAIN
F_ROS_GUT = ROS_F;
F_EVO_SC  = EVO_F;
F_DMB_SC  = DMB_F;
F_MK7_GUT = MK7_F;
F_RAM_GUT = RAM_F;

double cs50  = SEX > 0.5 ? CS50_F : CS50_M;
double kcs   = KCS * PHOS_F * (BAV > 0.5 ? BAV_F : 1.0);
double oxpl0 = W_LDL * LDL0 / LDLREF + (1 - W_LDL) * LPA0 / LPAREF;
double rank0 = 1 + A_RANK * (oxpl0 - 1);
double ost0  = (1 - W_INF - W_RANK) + W_INF * oxpl0 + W_RANK * rank0;
// LV states start at their quasi-steady values for the presenting valve
Hemo h0      = hemo(CS0, cs50, AVA_N, AVA_MIN, EOA, 0, EF_N, SV_N, EF_N, BSA, ET, SBP);
double ef0   = EF_N - A_EFZ * pos(h0.Zva - Z_EF) - A_EFL * LGE0;
h0           = hemo(CS0, cs50, AVA_N, AVA_MIN, EOA, 0, ef0, SV_N, EF_N, BSA, ET, SBP);
ef0          = EF_N - A_EFZ * pos(h0.Zva - Z_EF) - A_EFL * LGE0;
h0           = hemo(CS0, cs50, AVA_N, AVA_MIN, EOA, 0, ef0, SV_N, EF_N, BSA, ET, SBP);

LDL_0   = LDL0;
LPA_0   = LPA0;
OXPL_0  = oxpl0;
INFL_0  = oxpl0;
RANKL_0 = rank0;
OSTEO_0 = ost0;
MGPC_0  = MGPC0;
CS_0    = CS0;
CTX_0   = CTX0;
ANG_0   = 1.0;
LVMI_0  = LVMI_N * pow(h0.Zva / ZREF, A_LVH);
ECV_0   = ECV_N + C_ECV * pos(h0.Zva - ZREF);
LGE_0   = LGE0;
LVEF_0  = ef0;
NTPRO_0 = NT_N * exp(B_NTZ * pos(h0.Zva - ZREF) + B_NTE * pos(EF_N - ef0) / 10.0 + B_NTL * LGE0 / 10.0);
C_AS_0  = 1 - COH_SYM0;
C_SS_0  = COH_SYM0;

$ODE
// ---------- PK ----------
double c_ros = ROS_C / ROS_V1 * 1000.0;           // ng/mL
double c_evo = EVO_C / EVO_V;                     // ug/mL
double c_dmb = DMB_C / DMB_V;                     // ug/mL
double c_mk7 = MK7_C / MK7_V * 1000.0;            // ng/mL
double c_ram = RAM_C / RAM_V * 1000.0;            // ng/mL

dxdt_ROS_GUT = -ROS_KA * ROS_GUT;
dxdt_ROS_C   =  ROS_KA * ROS_GUT - (ROS_CL + ROS_Q) / ROS_V1 * ROS_C + ROS_Q / ROS_V2 * ROS_P;
dxdt_ROS_P   =  ROS_Q / ROS_V1 * ROS_C - ROS_Q / ROS_V2 * ROS_P;
dxdt_EVO_SC  = -EVO_KA * EVO_SC;
dxdt_EVO_C   =  EVO_KA * EVO_SC - EVO_CL / EVO_V * EVO_C - EVO_VM * c_evo / (EVO_KM + c_evo);
dxdt_DMB_SC  = -DMB_KA * DMB_SC;
dxdt_DMB_C   =  DMB_KA * DMB_SC - DMB_CL / DMB_V * DMB_C - DMB_VM * c_dmb / (DMB_KM + c_dmb);
dxdt_MK7_GUT = -MK7_KA * MK7_GUT;
dxdt_MK7_C   =  MK7_KA * MK7_GUT - MK7_CL / MK7_V * MK7_C;
dxdt_RAM_GUT = -RAM_KA * RAM_GUT;
dxdt_RAM_C   =  RAM_KA * RAM_GUT - RAM_CL / RAM_V * RAM_C;
dxdt_ASO_SC  = -ASO_KA * ASO_SC;
dxdt_ASO_LIV =  ASO_KA * ASO_SC - ASO_KE * ASO_LIV;

// ---------- PD effects ----------
double e_ros = ROS_EMAX * c_ros / (ROS_EC50 + c_ros);
double s_evo = EVO_SMAX * c_evo / (EVO_EC50 + c_evo);
double s_evl = EVO_LPA  * c_evo / (EVO_EC50 + c_evo);
double i_dmb = DMB_IMAX * c_dmb / (DMB_IC50 + c_dmb);
double e_mk7 = MK7_EMAX * c_mk7 / (MK7_EC50 + c_mk7);
double i_ram = RAM_IMAX * c_ram / (RAM_IC50 + c_ram);
double i_aso = ASO_IMAX * ASO_LIV / (ASO_IC50 + ASO_LIV);

// ---------- lipids ----------
dxdt_LDL = K_LDL * LDL0 * (1 - e_ros) - K_LDL * (1 + s_evo) * LDL;
dxdt_LPA = K_LPA * LPA0 * (1 - i_aso) - K_LPA * (1 + s_evl) * LPA;

// ---------- valve biology ----------
double oxpl_t = W_LDL * LDL / LDLREF + (1 - W_LDL) * LPA / LPAREF;
double infl_t = OXPL * (1 - STAT_INF * e_ros / ROS_EMAX);
double rank_t = (1 + A_RANK * (INFL - 1)) * (1 - i_dmb);
double mgp_t  = MGPC0 + (1 - MGPC0) * e_mk7;
double dmgp   = (MGPC - MGPC0) / (1 - MGPC0);
double ost_t  = ((1 - W_INF - W_RANK) + W_INF * INFL + W_RANK * RANKL) * (1 - G_MGP * dmgp);
dxdt_OXPL  = K_OXPL * (oxpl_t - OXPL);
dxdt_INFL  = K_INF  * (infl_t - INFL);
dxdt_RANKL = K_RANK * (rank_t - RANKL);
dxdt_MGPC  = K_MGP  * (mgp_t  - MGPC);
dxdt_OSTEO = K_OST  * (ost_t  - OSTEO);
dxdt_CS    = kcs * OSTEO * CS * (1 - CS / CSMAX);
dxdt_CTX   = K_CTX * (CTX0 * (1 - i_dmb) - CTX);

// ---------- haemodynamics and LV ----------
Hemo h = hemo(CS, cs50, AVA_N, AVA_MIN, EOA, AVR, LVEF, SV_N, EF_N, BSA, ET, SBP);
dxdt_ANG   = K_ANG * ((1 - i_ram) - ANG);
double lvmi_t = LVMI_N * pow(h.Zva / ZREF, A_LVH) * (1 + G_ANG_M * (ANG - 1));
double ecv_t  = ECV_N + C_ECV * pos(h.Zva - ZREF) * (1 + G_ANG_E * (ANG - 1));
double ef_t   = EF_N - A_EFZ * pos(h.Zva - Z_EF) - A_EFL * LGE;
dxdt_LVMI  = K_LVMI * (lvmi_t - LVMI);
dxdt_ECV   = K_ECV  * (ecv_t - ECV);
dxdt_LGE   = K_LGE  * pos(h.Zva - Z_LGE) * (1 + G_ANG_E * (ANG - 1)) * (1 - LGE / LGE_MAX);
dxdt_LVEF  = K_EF   * (ef_t - LVEF);
double nt_t = NT_N * exp(B_NTZ * pos(h.Zva - ZREF) + B_NTE * pos(EF_N - LVEF) / 10.0 + B_NTL * LGE / 10.0);
dxdt_NTPRO = K_NT * (nt_t - NTPRO);
dxdt_AVR   = 0;

// ---------- cohort (hazards per year -> per day) ----------
double age   = AGE + SOLVERTIME / 365.25;
double h_bg  = COMORB * GOMP_A * exp(GOMP_B * age);
double h_sym = HSMAX * pow(h.Vn, NS) / (pow(VS50, NS) + pow(h.Vn, NS));
double h_sd  = SD4 * exp(BS * (h.Vn - 4.0));
double h_das = HD4 * exp(BD * (h.Vn - 4.0));
double k_e   = h.Vn >= EARLY_V ? KEARLY : 0.0;
double f_as_avr = k_e * C_AS;
double f_ss_avr = KREF * C_SS;
dxdt_C_AS  = (-(h_sym + h_bg + h_sd) * C_AS - f_as_avr) / 365.25;
dxdt_C_SS  = (h_sym * C_AS - (h_bg + h_das) * C_SS - f_ss_avr) / 365.25;
dxdt_C_AVR = ((f_as_avr + f_ss_avr) * (1 - PROC_M) - POST_F * h_bg * C_AVR) / 365.25;
dxdt_C_D   = ((h_bg + h_sd) * C_AS + (h_bg + h_das) * C_SS + POST_F * h_bg * C_AVR
              + (f_as_avr + f_ss_avr) * PROC_M) / 365.25;

$TABLE
Hemo ht = hemo(CS, cs50, AVA_N, AVA_MIN, EOA, AVR, LVEF, SV_N, EF_N, BSA, ET, SBP);
capture C_ROS  = ROS_C / ROS_V1 * 1000.0;
capture C_EVO  = EVO_C / EVO_V;
capture C_DMB  = DMB_C / DMB_V;
capture C_MK7  = MK7_C / MK7_V * 1000.0;
capture C_RAM  = RAM_C / RAM_V * 1000.0;
capture AVA_NAT = ht.AVAn;
capture AVA_EFF = ht.AVA;
capture MPG    = ht.MPG;
capture VMAX   = ht.Vmax;
capture VMAX_NAT = ht.Vn;
capture MPG_NAT  = ht.MPGn;
capture SVI    = ht.SVI;
capture ZVA    = ht.Zva;
capture DPUCMGP = DPUC0 * (1 - MGPC) / (1 - MGPC0);
capture GRADE  = ht.AVAn >= 1.5 ? 1 : (ht.AVAn >= 1.0 ? 2 : 3);
capture ALIVE  = 1 - C_D;
capture EVENT_FREE = C_AS;
capture YEAR   = TIME / 365.25;
'

# Compile once per R session. The build directory is per-session so that two
# sessions sharing a directory cannot unload each other's shared object.
as_model <- function() {
  if (!exists(".as_mod", envir = .GlobalEnv)) {
    dir.create(file.path(tempdir(), "as_build"), showWarnings = FALSE)
    m <- mrgsolve::mcode("as_qsp_v2", AS_MODEL_CODE,
                         project = file.path(tempdir(), "as_build"), quiet = TRUE)
    assign(".as_mod", m, envir = .GlobalEnv)
  }
  get(".as_mod", envir = .GlobalEnv)
}
