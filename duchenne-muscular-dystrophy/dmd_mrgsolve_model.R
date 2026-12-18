## ============================================================
## Duchenne Muscular Dystrophy (DMD) QSP Model — v2.0
## mrgsolve ODE-based Quantitative Systems Pharmacology Model
##
## Disease : DMD (dystrophinopathy, OMIM #310200)
## Version : 2.0  (2026-12-18 rebuild; supersedes v1.0 of 2026-06-25,
##                 which did not compile — see dmd_validation_report.md)
##
## Time unit        : hours.  Simulations run on an AGE axis: the model is
##                    started at AGE_START (default 2.0 y) and age is
##                    reported as AGE_START + time/8760.
## ODE compartments : 29
## Scenarios        : 12 named regimens
##
## Design principles that v1.0 violated and v2.0 enforces
## ------------------------------------------------------
##  (1) The HEALTHY state (DYS = 100 % of normal) is an exact fixed point.
##      `dmd_steady_state_check()` verifies the drift numerically.
##  (2) Every state that is a fraction stays in [0, 1] by construction
##      (production terms carry the (1 - x) factor; loss terms carry x).
##  (3) No endpoint (6MWD, NSAA, FVC, LVEF, CK) is its own ODE with a
##      hand-set decline constant.  All five are algebraic read-outs in
##      $TABLE of the three muscle-mass states, so a treatment can only
##      move an endpoint by moving muscle.
##  (4) Every drug is dosed in its real clinical unit into a PK model whose
##      exposure is checked against a published Cmax / t-half / trough.
##
## Calibration anchors (computed, not asserted — run dmd_calibration_checks.R)
## --------------------------------------------------------------------------
##   McDonald 2018 Lancet         loss of ambulation, untreated vs daily GC
##   Bello 2016 Neurology         CINRG DNHS LoA by genotype/steroid
##   Henricson 2013 Muscle Nerve  CINRG DNHS glucocorticoid outcomes
##   Mazzone 2010/2011            NSAA and 6MWD natural history
##   Mendell 2016 Ann Neurol      eteplirsen dystrophin 0.93 % of normal
##   Clemens 2020 JAMA Neurol     viltolarsen dystrophin 5.9 % of normal
##   Frank 2020 Neurology         golodirsen dystrophin 1.02 % of normal
##   Mendell 2023/2025 EMBARK     SRP-9001 micro-dystrophin 34 % at wk 12
##   Mercuri 2024 Lancet Neurol   givinostat EPIDYS 4-stair-climb
##   Guglieri 2022 JAMA Neurol    vamorolone VBP15-004
##   Buyse 2015 Lancet (DELOS)    idebenone peak expiratory flow
##   Willcocks 2016 / Barnard 2018  MRI vastus lateralis fat fraction
##   Desguerre 2009 J Neuropathol endomysial fibrosis at age 5-7
##   Zatz 1991 / Rodillo 1989     serum CK trajectory with age
##   Nigro 1990 / Ashwath 2014    LVEF trajectory, cardiomyopathy prevalence
## ============================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

## ===================================================================
## MODEL DEFINITION
## ===================================================================

code_dmd <- "
$PROB DMD QSP model v2.0 - 29-compartment ODE system

$PARAM @annotated
// ---------- patient / anthropometry ----------
AGE_START : 2.0    : Age at which the simulation starts (years)
DYS_GENO  : 0.1    : Genotype dystrophin, percent of normal (DMD ~0.1, BMD 10-40, healthy 100)
BW_INT    : 12.0   : Body weight intercept at age 2 (kg)
BW_SLP    : 3.2    : Body weight gain per year (kg/y)
BW_CAP    : 60.0   : Body weight plateau (kg)
MICRO_POT : 0.25   : Functional potency of micro-dystrophin vs full-length (fraction)

// ---------- glucocorticoid PK (prednisolone-equivalent engine) ----------
KA_GC     : 2.0    : GC absorption rate constant (1/h)
F_GC      : 0.80   : GC oral bioavailability (fraction)
CL_GC     : 12.0   : GC apparent clearance (L/h/70 kg)
V1_GC     : 40.0   : GC central volume (L/70 kg)
V2_GC     : 30.0   : GC peripheral volume (L/70 kg)
Q_GC      : 6.0    : GC inter-compartmental clearance (L/h/70 kg)
POT_GC    : 1.0    : GC potency relative to prednisolone (mg for mg)
KB_GC     : 0.035  : GC biophase (receptor-transduction) turnover rate (1/h)
SE_GC     : 1.0    : GC systemic side-effect burden multiplier (vamorolone < GC)
WG_GC     : 1.0    : GC weight-gain propensity (prednisone 1.0, deflazacort 0.35, vamorolone 0)
WG_MAX    : 16.0   : Excess body weight at full GC occupancy and maximum propensity (kg)
KWG       : 5.7e-5 : Rate at which excess body weight approaches its plateau (1/h)
EC50_GC   : 60.0   : GC biophase EC50 for NF-kB inhibition (prednisolone-eq ng/mL)
EMAX_GCNF : 0.55   : GC maximum fractional inhibition of NF-kB activation
EMAX_GCNE : 0.25   : GC maximum fractional reduction of necrosis flux
EMAX_GCRG : 0.25   : GC maximum fractional reduction of satellite-cell regeneration

// ---------- antisense oligonucleotide (PMO) PK ----------
CL_ASO    : 339.0  : ASO plasma clearance (mL/h/kg)
V1_ASO    : 290.0  : ASO central volume (mL/kg)
V2_ASO    : 310.0  : ASO peripheral volume (mL/kg)
Q_ASO     : 80.0   : ASO inter-compartmental clearance (mL/h/kg)
KUP_ASO   : 0.0042 : ASO plasma-to-myonuclear uptake rate (1/h)
KEL_ASO   : 0.0048 : ASO myonuclear elimination rate (1/h, muscle t-half ~6 d)
ESKIP     : 0.0    : Exon-skipping efficiency of the ASO in use (percent dystrophin per unit myonuclear ASO)

// ---------- AAV micro-dystrophin gene therapy ----------
KTR_AAV   : 0.030  : AAV blood-to-muscle transduction rate (1/h)
KCL_AAV   : 0.055  : AAV non-productive circulating clearance (1/h)
VG_REF    : 1.33e14: Reference vector dose (vg/kg) giving MICRO_REF expression
MICRO_REF : 34.0   : Micro-dystrophin at week 12 after VG_REF (percent of normal)
KDIL_AAV  : 1.1e-5 : Episomal vector loss/dilution rate (1/h, half-life ~7 y)
KEXP_MIC  : 0.0045 : Micro-dystrophin protein accumulation rate (1/h)
KDEG_MIC  : 0.0045 : Micro-dystrophin protein degradation rate (1/h)

// ---------- givinostat (HDAC inhibitor) ----------
KA_GIV    : 1.1    : Givinostat absorption rate constant (1/h)
CL_GIV    : 62.0   : Givinostat apparent clearance (L/h/70 kg)
V_GIV     : 300.0  : Givinostat apparent volume (L/70 kg)
EC50_GIV  : 25.0   : Givinostat EC50 (ng/mL)
EMAX_GVF  : 0.55   : Givinostat maximum fractional reduction of fibrogenesis
EMAX_GVA  : 0.55   : Givinostat maximum fractional reduction of adipogenesis
EMAX_GVR  : 0.30   : Givinostat maximum fractional increase of regeneration

// ---------- idebenone ----------
KA_IDB    : 1.4    : Idebenone absorption rate constant (1/h)
CL_IDB    : 2200.0 : Idebenone apparent clearance (L/h/70 kg)
V_IDB     : 3500.0 : Idebenone apparent volume (L/70 kg)
EC50_IDB  : 20.0   : Idebenone EC50 (ng/mL)
EMAX_IDB  : 0.45   : Idebenone maximum fractional reduction of ROS production

// ---------- dystrophin -> sarcolemmal protection ----------
EC50_DYS  : 20.0   : Dystrophin for half-maximal sarcolemmal protection (percent of normal)
HILL_DYS  : 1.60   : Hill coefficient, dystrophin protection

// ---------- calcium / ROS / inflammation ----------
KCA_BAS   : 1.0    : Basal cytosolic Ca influx (normalised units/h)
KCA_LEAK  : 1.62   : Dystrophin-dependent Ca leak coefficient (normalised units/h)
KCA_OUT   : 1.0    : Cytosolic Ca extrusion rate (1/h)
KROS_IN   : 0.5    : ROS production rate (normalised units/h)
AROS_CA   : 0.82   : Ca-to-ROS amplification coefficient
KROS_EL   : 0.5    : ROS elimination rate (1/h)
KNF_IN    : 0.10   : NF-kB activation rate (normalised units/h)
ANF_ROS   : 0.90   : ROS-to-NF-kB amplification coefficient
KNF_EL    : 0.10   : NF-kB deactivation rate (1/h)
KM1_IN    : 0.0085 : M1 macrophage recruitment rate (normalised units/h)
KM1_EL    : 0.0060 : M1 macrophage loss rate (1/h)
KM12      : 0.0025 : M1-to-M2 phenotype switch rate (1/h)
KM2_EL    : 0.0025 : M2 macrophage loss rate (1/h)
EMAX_GCM1 : 0.55   : GC maximum fractional reduction of M1 recruitment
KTGF_IN   : 0.010  : TGF-beta1 production rate from macrophages (normalised units/h)
FM1_TGF   : 0.30   : Fraction of TGF-beta1 drive contributed by M1 (rest from M2)
KTGF_EL   : 0.010  : TGF-beta1 clearance rate (1/h)

// ---------- fibro-fatty replacement ----------
KFIB_IN   : 1.495e-6 : Fibrogenesis rate constant (1/h per unit TGF-beta)
KFIB_RES  : 2.751e-5 : Fibrolysis rate constant (1/h, requires intact regeneration)
KFAT_IN   : 1.690e-6 : FAP adipogenesis rate constant (1/h per unit M2)
KFAT_RES  : 5.182e-5 : Adipose clearance rate constant (1/h, requires intact regeneration)
KFIB_SC   : 2.0    : Amplification of fibrogenesis by failed regeneration
KFAT_SC   : 3.0    : Amplification of adipogenesis by failed regeneration
FIB_HLTH  : 0.05   : Endomysial connective-tissue fraction in healthy muscle
FAT_HLTH  : 0.03   : Intramuscular fat fraction in healthy muscle

// ---------- satellite cells / muscle mass ----------
KSC_REN   : 3.0e-6 : Satellite-cell pool renewal rate (1/h)
KSC_EXH   : 1.30e-6 : Satellite-cell exhaustion rate per unit necrosis flux (1/h)
KSC_FIB   : 2.44e-5 : Satellite-cell niche loss per unit fibro-fatty fraction (1/h)
KREG      : 0.0022 : Muscle regeneration rate constant (1/h)
KNEC      : 3.0e-5 : Muscle necrosis rate constant (1/h per unit necrosis flux)
NEC_BAS   : 0.030  : Basal (healthy) myofibre turnover flux (normalised)
LOAD_PW   : 0.50   : Exponent of the mechanical-overload feedback
LOAD_MAX  : 4.0    : Cap on the mechanical-overload multiplier
LOAD_RESP : 0.10   : Mechanical-load weight for respiratory muscle
LOAD_CARD : 0.05   : Mechanical-load weight for cardiac muscle
KREG_RESP : 1.00   : Regeneration rate multiplier, respiratory muscle
KREG_CARD : 0.90   : Regeneration rate multiplier, cardiac muscle
FFR_RESP  : 1.50   : Relative fibro-fatty involvement of respiratory muscle
FFL_RESP  : 0.36   : Limb fibro-fatty excess that respiratory muscle tolerates before it is involved
FFL_CARD  : 0.30   : Limb fibro-fatty excess that cardiac muscle tolerates before it is involved
FFR_CARD  : 0.85   : Relative fibro-fatty involvement of cardiac muscle
KNEC_RESP : 0.10   : Necrosis rate multiplier, respiratory muscle
KNEC_CARD : 0.06   : Necrosis rate multiplier, cardiac muscle

// ---------- clinical read-outs ----------
SWD_INT   : 470.0  : Healthy-boy 6MWD intercept at age 5 (m)
SWD_SLP   : 21.0   : Healthy-boy 6MWD gain per year (m/y)
SWD_CAP   : 640.0  : Healthy-boy 6MWD plateau (m)
AMB_M50   : 0.380  : Muscle mass at half-maximal ambulatory performance (fraction)
AMB_HILL  : 3.2    : Hill coefficient, muscle mass to ambulatory performance
NSAA_M50  : 0.330  : Muscle mass at half-maximal NSAA (fraction)
NSAA_HILL : 2.4    : Hill coefficient, muscle mass to NSAA
NSAA_MAT  : 2.0    : Age at which NSAA motor maturation is half-complete (years)
FVC_PW    : 1.00   : Exponent linking respiratory muscle mass to FVC percent predicted
PEF_PW    : 0.90   : Exponent linking respiratory muscle mass to PEF percent predicted
LVEF_HLT  : 66.0   : LVEF of a healthy boy (percent)
LVEF_FLR  : 0.36   : Fraction of healthy LVEF retained at zero cardiac reserve
CK_SCALE  : 6.0e3  : Serum CK scale factor (U/L per unit necrosis flux per unit muscle)
CK_BAS    : 110.0  : Serum CK floor (U/L)
EMAX_GCCK : 0.70   : GC maximum fractional reduction of sarcolemmal CK leak
TTS_REF   : 0.26   : Healthy 4-stair-climb velocity (stairs/s)
KSE_GC    : 1.3e-5 : Glucocorticoid cumulative side-effect accrual rate (1/h per ng/mL)

$CMT @annotated
GC_D    : Glucocorticoid gut depot (mg prednisolone-equivalent)
GC_C    : Glucocorticoid central plasma (mg)
GC_P    : Glucocorticoid peripheral tissue (mg)
GC_B    : Glucocorticoid biophase / receptor transduction signal (ng/mL-equivalent)
ASO_C   : Antisense oligonucleotide plasma (mg)
ASO_P   : Antisense oligonucleotide peripheral tissue (mg)
ASO_M   : Antisense oligonucleotide myonuclear pool (normalised units)
AAV_C   : AAV vector circulating (vg/kg)
AAV_M   : AAV vector genomes resident in muscle (vg/kg-equivalent)
GIV_D   : Givinostat gut depot (mg)
GIV_C   : Givinostat plasma (mg)
IDB_D   : Idebenone gut depot (mg)
IDB_C   : Idebenone plasma (mg)
DYS_S   : Exon-skipped dystrophin (percent of normal)
DYS_M   : AAV micro-dystrophin protein (percent of normal, potency-weighted elsewhere)
CAI     : Cytosolic calcium (normalised, healthy = 1)
ROS     : Reactive oxygen species (normalised, healthy = 1)
NFKB    : NF-kB transcriptional activity (normalised, healthy = 1)
M1      : M1 macrophage density (normalised, healthy = 1)
M2      : M2 macrophage density (normalised, healthy = 1)
TGFB    : Active TGF-beta1 (normalised, healthy = 1)
FIB     : Endomysial fibrosis, fraction of muscle cross-section
FAT     : Intramuscular fat, fraction of muscle cross-section
SC      : Satellite-cell functional pool (fraction of normal)
MUSL    : Ambulatory (limb) contractile muscle mass (fraction of age-matched normal)
MUSR    : Respiratory muscle mass (fraction of age-matched normal)
MUSH    : Cardiac contractile reserve (fraction of age-matched normal)
GCAUC   : Cumulative glucocorticoid side-effect burden (arbitrary units)
BWX     : Excess body weight attributable to glucocorticoid treatment (kg)

$MAIN
// ---- initial conditions: the healthy fixed point, scaled by genotype ----
// Healthy muscle sits at CAP = 1 - FIB_HLTH - FAT_HLTH with SC = 1.
double zcap0 = 1.0 - FIB_HLTH - FAT_HLTH;
double zmusl0 = zcap0 * KREG / (KREG + KNEC * NEC_BAS);
double zmusr0 = zcap0 * (KREG * KREG_RESP) / (KREG * KREG_RESP + KNEC * NEC_BAS * KNEC_RESP);
double zmush0 = zcap0 * (KREG * KREG_CARD) / (KREG * KREG_CARD + KNEC * NEC_BAS * KNEC_CARD);
GC_D_0   = 0.0;   GC_C_0 = 0.0;   GC_P_0 = 0.0;   GC_B_0 = 0.0;
ASO_C_0  = 0.0;   ASO_P_0 = 0.0;  ASO_M_0 = 0.0;
AAV_C_0  = 0.0;   AAV_M_0 = 0.0;
GIV_D_0  = 0.0;   GIV_C_0 = 0.0;  IDB_D_0 = 0.0;  IDB_C_0 = 0.0;
DYS_S_0  = 0.0;   DYS_M_0 = 0.0;
CAI_0    = 1.0;   ROS_0 = 1.0;    NFKB_0 = 1.0;
M1_0     = 1.0;   M2_0 = 1.0;     TGFB_0 = 1.0;
FIB_0    = FIB_HLTH;
FAT_0    = FAT_HLTH;
SC_0     = 1.0;
MUSL_0   = zmusl0;
MUSR_0   = zmusr0;
MUSH_0   = zmush0;
GCAUC_0  = 0.0;
BWX_0    = 0.0;

$ODE
// =====================================================================
// 0. age, body size, weight-based scaling
// =====================================================================
double AGE = AGE_START + SOLVERTIME / 8760.0;
double BW  = BW_INT + BW_SLP * AGE;
if (BW > BW_CAP) BW = BW_CAP;
BW = BW + BWX;      // glucocorticoid-induced weight gain adds mechanical load
double WSC = BW / 70.0;                       // allometric-free linear scaler

// =====================================================================
// 1. glucocorticoid PK (prednisolone-equivalent) and biophase
// =====================================================================
double CL_GCi = CL_GC * WSC;
double V1_GCi = V1_GC * WSC;
double V2_GCi = V2_GC * WSC;
double Q_GCi  = Q_GC  * WSC;
double CP_GC  = GC_C / V1_GCi * 1000.0;       // ng/mL, prednisolone-equivalent

dxdt_GC_D = -KA_GC * GC_D;
dxdt_GC_C =  KA_GC * GC_D
           - (CL_GCi / V1_GCi) * GC_C
           - (Q_GCi  / V1_GCi) * GC_C
           + (Q_GCi  / V2_GCi) * GC_P;
dxdt_GC_P =  (Q_GCi / V1_GCi) * GC_C - (Q_GCi / V2_GCi) * GC_P;

// Receptor-mediated transduction: daily oral spikes become a smooth signal.
dxdt_GC_B = KB_GC * (CP_GC - GC_B);

double GC_OCC = GC_B / (EC50_GC + GC_B);      // 0-1 biophase occupancy

// =====================================================================
// 2. antisense oligonucleotide PK (mg; weight-scaled volumes)
// =====================================================================
double V1_ASOi = V1_ASO / 1000.0 * BW;        // L
double V2_ASOi = V2_ASO / 1000.0 * BW;        // L
double CL_ASOi = CL_ASO / 1000.0 * BW;        // L/h
double Q_ASOi  = Q_ASO  / 1000.0 * BW;        // L/h
double CP_ASO  = ASO_C / V1_ASOi;             // mg/L = ug/mL

dxdt_ASO_C = -(CL_ASOi / V1_ASOi) * ASO_C
             -(Q_ASOi  / V1_ASOi) * ASO_C
             +(Q_ASOi  / V2_ASOi) * ASO_P;
dxdt_ASO_P =  (Q_ASOi / V1_ASOi) * ASO_C - (Q_ASOi / V2_ASOi) * ASO_P
             - KUP_ASO * ASO_P;
// Myonuclear pool is driven by tissue exposure per kg so that mg/kg dosing
// gives a weight-independent steady state.
dxdt_ASO_M =  KUP_ASO * (ASO_P / BW) * 1000.0 - KEL_ASO * ASO_M;

// Exon-skipped dystrophin: production proportional to myonuclear ASO,
// turnover set by the dystrophin protein half-life (~3 weeks).
double KDYS_OUT = 0.00096;                     // 1/h, dystrophin t-half ~30 d
dxdt_DYS_S = KDYS_OUT * (ESKIP * ASO_M - DYS_S);

// =====================================================================
// 3. AAV micro-dystrophin gene therapy
// =====================================================================
dxdt_AAV_C = -(KTR_AAV + KCL_AAV) * AAV_C;
dxdt_AAV_M =  KTR_AAV * AAV_C - KDIL_AAV * AAV_M;
// Transcription/translation of the resident vector, normalised so that the
// reference dose reaches MICRO_REF percent of normal at week 12.
double MIC_TGT = MICRO_REF * (AAV_M / (VG_REF * KTR_AAV / (KTR_AAV + KCL_AAV)));
dxdt_DYS_M = KEXP_MIC * MIC_TGT - KDEG_MIC * DYS_M;

// =====================================================================
// 4. givinostat and idebenone PK
// =====================================================================
dxdt_GIV_D = -KA_GIV * GIV_D;
dxdt_GIV_C =  KA_GIV * GIV_D - (CL_GIV * WSC) / (V_GIV * WSC) * GIV_C;
double CP_GIV  = GIV_C / (V_GIV * WSC) * 1000.0;        // ng/mL
double GIV_OCC = CP_GIV / (EC50_GIV + CP_GIV);

dxdt_IDB_D = -KA_IDB * IDB_D;
dxdt_IDB_C =  KA_IDB * IDB_D - (CL_IDB * WSC) / (V_IDB * WSC) * IDB_C;
double CP_IDB  = IDB_C / (V_IDB * WSC) * 1000.0;        // ng/mL
double IDB_OCC = CP_IDB / (EC50_IDB + CP_IDB);

// =====================================================================
// 5. dystrophin-equivalent and sarcolemmal protection
// =====================================================================
double DYS_EQ = DYS_GENO + DYS_S + MICRO_POT * DYS_M;
if (DYS_EQ < 1e-6) DYS_EQ = 1e-6;
double zp  = pow(DYS_EQ, HILL_DYS);
double zp0 = pow(100.0,  HILL_DYS);
double ze  = pow(EC50_DYS, HILL_DYS);
// Normalised so that PROT = 1 exactly at DYS_EQ = 100 % of normal.
double PROT = (zp / (ze + zp)) / (zp0 / (ze + zp0));
if (PROT > 1.0) PROT = 1.0;

// =====================================================================
// 6. mechanical overload feedback
// =====================================================================
double ztmref = 1.0 - FIB_HLTH - FAT_HLTH;
double ztmnow = MUSL; if (ztmnow < 0.02) ztmnow = 0.02;
double LOAD = pow((BW / (BW_INT + BW_SLP * 2.0)) * (ztmref / ztmnow), LOAD_PW);
if (LOAD > LOAD_MAX) LOAD = LOAD_MAX;
double LOAD_R = 1.0 + LOAD_RESP * (LOAD - 1.0);
double LOAD_H = 1.0 + LOAD_CARD * (LOAD - 1.0);

// =====================================================================
// 7. calcium, ROS, NF-kB, macrophages, TGF-beta
// =====================================================================
double GC_NEC = 1.0 - EMAX_GCNE * GC_OCC;      // GC reduction of necrosis flux

dxdt_CAI = KCA_BAS + KCA_LEAK * (1.0 - PROT) - KCA_OUT * CAI;

double ROS_PROD = KROS_IN * (1.0 + AROS_CA * (CAI - 1.0)) * (1.0 - EMAX_IDB * IDB_OCC);
if (ROS_PROD < 0.0) ROS_PROD = 0.0;
dxdt_ROS = ROS_PROD - KROS_EL * ROS;

double NF_DRV = 1.0 + ANF_ROS * (ROS - 1.0);
if (NF_DRV < 0.0) NF_DRV = 0.0;
dxdt_NFKB = KNF_IN * NF_DRV * (1.0 - EMAX_GCNF * GC_OCC) - KNF_EL * NFKB;

dxdt_M1 = KM1_IN * NFKB * (1.0 - EMAX_GCM1 * GC_OCC) - (KM1_EL + KM12) * M1;
dxdt_M2 = KM12 * M1 - KM2_EL * M2;
dxdt_TGFB = KTGF_IN * (FM1_TGF * M1 + (1.0 - FM1_TGF) * M2) - KTGF_EL * TGFB;

// =====================================================================
// 8. necrosis flux, satellite cells, fibro-fatty replacement
// =====================================================================
// Necrosis is Ca- and ROS-driven, gated by the absence of dystrophin,
// and is exactly NEC_BAS when dystrophin is normal (PROT = 1, CAI = ROS = 1).
double NECRO = NEC_BAS + (1.0 - PROT) * CAI * ROS * LOAD * GC_NEC;

double REGEN_CAP = 1.0 - FIB - FAT;
if (REGEN_CAP < 0.0) REGEN_CAP = 0.0;
double REG_MOD = (1.0 - EMAX_GCRG * GC_OCC) * (1.0 + EMAX_GVR * GIV_OCC);

double NEC_XS = NECRO - NEC_BAS;   if (NEC_XS < 0.0) NEC_XS = 0.0;
double FF_XS  = (FIB + FAT) - (FIB_HLTH + FAT_HLTH); if (FF_XS < 0.0) FF_XS = 0.0;
dxdt_SC = KSC_REN * (1.0 - SC) - KSC_EXH * NEC_XS * SC - KSC_FIB * FF_XS * SC;

// Fibrogenesis saturates at the free cross-section; fibrolysis requires a
// working satellite-cell compartment, so it switches off as DMD progresses.
// Failed regeneration is what turns FAPs into fibroblasts and adipocytes
// (Uezumi 2010), so both fluxes are amplified as the satellite-cell pool fails.
double FAIL = 1.0 - SC; if (FAIL < 0.0) FAIL = 0.0;
dxdt_FIB = KFIB_IN * TGFB * (1.0 + KFIB_SC * FAIL) * (1.0 - EMAX_GVF * GIV_OCC) * REGEN_CAP
           - KFIB_RES * FIB * SC * PROT;
dxdt_FAT = KFAT_IN * M2 * (1.0 + KFAT_SC * FAIL) * (1.0 - EMAX_GVA * GIV_OCC) * REGEN_CAP
           - KFAT_RES * FAT * SC * PROT;

// =====================================================================
// 9. muscle mass balance — limb, respiratory, cardiac
// =====================================================================
// Respiratory and cardiac muscle are replaced by fibro-fatty tissue more
// slowly than ambulatory limb muscle, so each carries its own capacity.
double FF_EXC = (FIB + FAT) - (FIB_HLTH + FAT_HLTH); if (FF_EXC < 0.0) FF_EXC = 0.0;
// Diaphragm and myocardium are spared until limb fibro-fatty replacement is
// advanced, which is why FVC%predicted and LVEF stay normal through the first
// decade and then fall steeply (Birnkrant 2018; Nigro 1990).
double FFR_X = FF_EXC - FFL_RESP; if (FFR_X < 0.0) FFR_X = 0.0;
double FFH_X = FF_EXC - FFL_CARD; if (FFH_X < 0.0) FFH_X = 0.0;
double CAP_R = 1.0 - (FIB_HLTH + FAT_HLTH) - FFR_RESP * FFR_X; if (CAP_R < 0.0) CAP_R = 0.0;
double CAP_H = 1.0 - (FIB_HLTH + FAT_HLTH) - FFR_CARD * FFH_X; if (CAP_H < 0.0) CAP_H = 0.0;
double zcl = REGEN_CAP - MUSL; if (zcl < 0.0) zcl = 0.0;
double zcr = CAP_R - MUSR; if (zcr < 0.0) zcr = 0.0;
double zch = CAP_H - MUSH; if (zch < 0.0) zch = 0.0;

double NECRO_R = NEC_BAS + (1.0 - PROT) * CAI * ROS * LOAD_R * GC_NEC * KNEC_RESP;
double NECRO_H = NEC_BAS + (1.0 - PROT) * CAI * ROS * LOAD_H * GC_NEC * KNEC_CARD;

dxdt_MUSL = KREG * SC * REG_MOD * zcl - KNEC * NECRO * MUSL;
dxdt_MUSR = KREG * KREG_RESP * SC * REG_MOD * zcr - KNEC * NECRO_R * MUSR;
dxdt_MUSH = KREG * KREG_CARD * SC * REG_MOD * zch - KNEC * NECRO_H * MUSH;

// =====================================================================
// 10. cumulative glucocorticoid side-effect burden
// =====================================================================
dxdt_GCAUC = KSE_GC * SE_GC * CP_GC;

// Glucocorticoid-induced weight gain. Prednisone causes substantially more
// than deflazacort, and vamorolone essentially none; because body weight
// feeds the mechanical-overload term, this is the route by which the model
// separates deflazacort from prednisone at equivalent receptor occupancy.
dxdt_BWX = KWG * (WG_MAX * WG_GC * GC_OCC - BWX);

$TABLE
double AGEy = AGE_START + TIME / 8760.0;
double BWt  = BW_INT + BW_SLP * AGEy;
if (BWt > BW_CAP) BWt = BW_CAP;
BWt = BWt + BWX;

// ---- dystrophin and exposures ----
double DYS_EQt = DYS_GENO + DYS_S + MICRO_POT * DYS_M;
double DYS_TOT = DYS_GENO + DYS_S + DYS_M;               // measured by Western blot
double CP_GCt  = GC_C / (V1_GC * BWt / 70.0) * 1000.0;   // ng/mL pred-equivalent
double CP_ASOt = ASO_C / (V1_ASO / 1000.0 * BWt);        // ug/mL
double CP_GIVt = GIV_C / (V_GIV * BWt / 70.0) * 1000.0;  // ng/mL
double CP_IDBt = IDB_C / (V_IDB * BWt / 70.0) * 1000.0;  // ng/mL
double GCOCCt  = GC_B / (EC50_GC + GC_B);

// ---- ambulatory function ----
double zma = pow(MUSL, AMB_HILL);
double AMB = zma / (pow(AMB_M50, AMB_HILL) + zma);

double SWD_NORM = SWD_INT + SWD_SLP * (AGEy - 5.0);
if (SWD_NORM > SWD_CAP) SWD_NORM = SWD_CAP;
if (SWD_NORM < 120.0)   SWD_NORM = 120.0;
double SWD = SWD_NORM * AMB;                 // 6-minute walk distance, m

// ---- North Star Ambulatory Assessment (0-34) ----
double zmn  = pow(MUSL, NSAA_HILL);
double MATU = AGEy / (NSAA_MAT + AGEy) / (12.0 / (NSAA_MAT + 12.0));  // motor maturation
if (MATU > 1.0) MATU = 1.0;
double NSAA = 34.0 * MATU * zmn / (pow(NSAA_M50, NSAA_HILL) + zmn);
if (NSAA < 0.0) NSAA = 0.0;

// ---- timed function tests ----
double CLIMB4 = (AMB > 0.02) ? (4.0 / (TTS_REF * 4.0 * AMB)) : 999.0;   // 4-stair climb, s
double TTSTAND = (AMB > 0.02) ? (1.0 / (0.70 * AMB)) : 999.0;           // rise from floor, s

// ---- respiratory ----
double qcap = 1.0 - FIB_HLTH - FAT_HLTH;
double qrefR = qcap * (KREG * KREG_RESP) / (KREG * KREG_RESP + KNEC * NEC_BAS * KNEC_RESP);
double qrefH = qcap * (KREG * KREG_CARD) / (KREG * KREG_CARD + KNEC * NEC_BAS * KNEC_CARD);
double zfr = MUSR / qrefR; if (zfr > 1.0) zfr = 1.0;
double FVCpp = 100.0 * pow(zfr, FVC_PW);
double PEFpp = 100.0 * pow(zfr, PEF_PW);

// ---- cardiac ----
double zhr = MUSH / qrefH; if (zhr > 1.0) zhr = 1.0;
double LVEF = LVEF_HLT * (LVEF_FLR + (1.0 - LVEF_FLR) * zhr);

// ---- sarcolemmal protection and mechanical load, recomputed for output ----
double zdq = DYS_EQt; if (zdq < 1e-6) zdq = 1e-6;
double zpt = pow(zdq, HILL_DYS);
double zp100 = pow(100.0, HILL_DYS);
double zec = pow(EC50_DYS, HILL_DYS);
double PROTECT = (zpt / (zec + zpt)) / (zp100 / (zec + zp100));
if (PROTECT > 1.0) PROTECT = 1.0;

double qmref = 1.0 - FIB_HLTH - FAT_HLTH;
double qmnow = MUSL; if (qmnow < 0.02) qmnow = 0.02;
double LOADt = pow((BWt / (BW_INT + BW_SLP * 2.0)) * (qmref / qmnow), LOAD_PW);
if (LOADt > LOAD_MAX) LOADt = LOAD_MAX;
double NECROt = NEC_BAS + (1.0 - PROTECT) * CAI * ROS * LOADt
                * (1.0 - EMAX_GCNE * GCOCCt);

// ---- serum CK: leak flux per unit surviving muscle mass ----
// Glucocorticoids stabilise the sarcolemma, which is why serum CK falls
// within weeks of starting treatment, before any functional change.
double CKfl  = (1.0 - PROTECT) * CAI * ROS
               * (1.0 - EMAX_GCNE * GCOCCt) * (1.0 - EMAX_GCCK * GCOCCt);
double CK = CK_BAS + CK_SCALE * CKfl * MUSL;

// ---- composite / clinical flags ----
double FATpct = 100.0 * FAT;
double FIBpct = 100.0 * FIB;
double LOA   = (SWD < 30.0) ? 1.0 : 0.0;             // loss of ambulation
double CMP   = (LVEF < 55.0) ? 1.0 : 0.0;            // cardiomyopathy
double RESPF = (FVCpp < 30.0) ? 1.0 : 0.0;           // respiratory failure threshold

$CAPTURE AGEy BWt DYS_EQt DYS_TOT CP_GCt CP_ASOt CP_GIVt CP_IDBt GCOCCt PROTECT
         AMB SWD NSAA CLIMB4 TTSTAND FVCpp PEFpp LVEF CK FATpct FIBpct LOA CMP RESPF
         NECROt LOADt
"

mod_dmd <- mcode("dmd_qsp_v2", code_dmd, quiet = TRUE)

## ===================================================================
## DRUG LIBRARY — parameter sets, in published clinical units
## ===================================================================

## --- glucocorticoids: one PK engine, drug-specific parameters ----------
## Prednisolone is the reference. Deflazacort is dosed as the prodrug and
## acts through 21-desacetyl-deflazacort (faster clearance, shorter t-half).
## Vamorolone is a dissociative steroid: similar NF-kB effect per mg of
## biophase signal but a much lower systemic side-effect burden.
GC_LIB <- list(
  prednisone   = list(KA_GC = 2.0, F_GC = 0.80, CL_GC = 12.0, V1_GC = 40.0,
                      V2_GC = 30.0, Q_GC = 6.0, POT_GC = 1.00, SE_GC = 1.00,
                      WG_GC = 1.00),
  deflazacort  = list(KA_GC = 2.2, F_GC = 0.80, CL_GC = 13.5, V1_GC = 45.0,
                      V2_GC = 35.0, Q_GC = 7.0, POT_GC = 1.00, SE_GC = 0.72,
                      WG_GC = 0.35),
  vamorolone   = list(KA_GC = 1.6, F_GC = 0.72, CL_GC = 46.0, V1_GC = 110.0,
                      V2_GC = 70.0, Q_GC = 12.0, POT_GC = 0.340, SE_GC = 0.26,
                      WG_GC = 0.02)
)

## --- exon-skipping PMOs: ESKIP calibrated to the reported dystrophin ----
## percentage reached on the label regimen (see dmd_calibration_checks.R).
ASO_LIB <- list(
  eteplirsen  = list(ESKIP = 0.00624, dose = 30, label = "Eteplirsen 30 mg/kg/wk"),
  golodirsen  = list(ESKIP = 0.00687, dose = 30, label = "Golodirsen 30 mg/kg/wk"),
  casimersen  = list(ESKIP = 0.01199, dose = 30, label = "Casimersen 30 mg/kg/wk"),
  viltolarsen = list(ESKIP = 0.01557, dose = 80, label = "Viltolarsen 80 mg/kg/wk")
)

## ===================================================================
## DOSING HELPERS
## ===================================================================

hrs <- function(years) years * 8760

#' Build a daily oral glucocorticoid regimen.
#' @param drug one of names(GC_LIB)
#' @param mgkg mg/kg/day of the drug as prescribed
#' @param start_age,stop_age ages (years) between which it is given
#' @param regimen "daily" or "intermittent" (10 days on / 10 days off)
gc_regimen <- function(drug, mgkg, start_age, stop_age, age_start = 2,
                       bw_int = 12, bw_slp = 3.2, bw_cap = 60,
                       regimen = c("daily", "intermittent")) {
  regimen <- match.arg(regimen)
  pot  <- GC_LIB[[drug]]$POT_GC
  fgc  <- GC_LIB[[drug]]$F_GC
  t0 <- hrs(start_age - age_start); t1 <- hrs(stop_age - age_start) - 24
  days <- if (t1 < t0) t0 else seq(t0, t1, by = 24)
  if (regimen == "intermittent") {
    cyc  <- floor((days / 24) %% 20)
    days <- days[cyc < 10]
  }
  age  <- age_start + days / 8760
  bw   <- pmin(bw_int + bw_slp * age, bw_cap)
  ev(time = days, amt = mgkg * bw * pot * fgc, cmt = "GC_D", evid = 1)
}

#' Weekly IV antisense oligonucleotide.
aso_regimen <- function(mgkg, start_age, stop_age, age_start = 2,
                        bw_int = 12, bw_slp = 3.2, bw_cap = 60) {
  t0 <- hrs(start_age - age_start); t1 <- hrs(stop_age - age_start) - 168
  wk  <- if (t1 < t0) t0 else seq(t0, t1, by = 168)
  age <- age_start + wk / 8760
  bw  <- pmin(bw_int + bw_slp * age, bw_cap)
  ev(time = wk, amt = mgkg * bw, cmt = "ASO_C", evid = 1)
}

#' Single IV AAV micro-dystrophin infusion (vg/kg).
aav_regimen <- function(vgkg, at_age, age_start = 2) {
  ev(time = hrs(at_age - age_start), amt = vgkg, cmt = "AAV_C", evid = 1)
}

#' Twice-daily oral givinostat, label weight bands (mg per dose).
giv_regimen <- function(mg_bid, start_age, stop_age, age_start = 2) {
  t0 <- hrs(start_age - age_start); t1 <- hrs(stop_age - age_start) - 12
  t  <- if (t1 < t0) t0 else seq(t0, t1, by = 12)
  ev(time = t, amt = mg_bid, cmt = "GIV_D", evid = 1)
}

#' Three-times-daily oral idebenone 300 mg (DELOS regimen).
idb_regimen <- function(mg_tid = 300, start_age, stop_age, age_start = 2) {
  t0 <- hrs(start_age - age_start); t1 <- hrs(stop_age - age_start) - 8
  t  <- if (t1 < t0) t0 else seq(t0, t1, by = 8)
  ev(time = t, amt = mg_tid, cmt = "IDB_D", evid = 1)
}

## ===================================================================
## SCENARIO ENGINE
## ===================================================================

#' Simulate one named regimen on the age axis.
#'
#' @param gc        NULL or list(drug=, mgkg=, start=, stop=, regimen=)
#' @param aso       NULL or list(drug=, start=, stop=)
#' @param aav       NULL or list(vgkg=, at=)
#' @param giv       NULL or list(mg_bid=, start=, stop=)
#' @param idb       NULL or list(start=, stop=)
#' @param genotype  dystrophin percent of normal (0.1 = DMD, 100 = healthy)
dmd_simulate <- function(label = "scenario",
                         gc = NULL, aso = NULL, aav = NULL,
                         giv = NULL, idb = NULL,
                         age_start = 2, age_end = 25,
                         genotype = 0.1, delta = 168,
                         extra_param = list()) {

  pars <- c(list(AGE_START = age_start, DYS_GENO = genotype), extra_param)
  evs  <- list()

  if (!is.null(gc)) {
    pars <- modifyList(pars, GC_LIB[[gc$drug]])
    evs[[length(evs) + 1]] <- gc_regimen(
      gc$drug, gc$mgkg, gc$start, gc$stop, age_start,
      regimen = if (is.null(gc$regimen)) "daily" else gc$regimen)
  }
  if (!is.null(aso)) {
    pars$ESKIP <- ASO_LIB[[aso$drug]]$ESKIP
    evs[[length(evs) + 1]] <- aso_regimen(ASO_LIB[[aso$drug]]$dose,
                                          aso$start, aso$stop, age_start)
  }
  if (!is.null(aav)) evs[[length(evs) + 1]] <- aav_regimen(aav$vgkg, aav$at, age_start)
  if (!is.null(giv)) evs[[length(evs) + 1]] <- giv_regimen(giv$mg_bid, giv$start, giv$stop, age_start)
  if (!is.null(idb)) evs[[length(evs) + 1]] <- idb_regimen(300, idb$start, idb$stop, age_start)

  m <- param(mod_dmd, pars)
  e <- if (length(evs) == 0) ev(time = 0, amt = 0, cmt = "GC_D", evid = 1) else
         as.ev(do.call(rbind, lapply(evs, as.data.frame)) %>% arrange(time))

  out <- mrgsim(m, e, end = hrs(age_end - age_start), delta = delta,
                obsonly = TRUE, maxsteps = 500000, hmax = 24)
  df <- as.data.frame(out)
  df$scenario <- label
  df
}

## ===================================================================
## THE 12 NAMED SCENARIOS
## ===================================================================

DMD_SCENARIOS <- list(
  "01 Natural history (no treatment)" = list(),
  "02 Prednisone 0.75 mg/kg/d from age 5" =
    list(gc = list(drug = "prednisone", mgkg = 0.75, start = 5, stop = 25)),
  "03 Deflazacort 0.9 mg/kg/d from age 5" =
    list(gc = list(drug = "deflazacort", mgkg = 0.9, start = 5, stop = 25)),
  "04 Vamorolone 6 mg/kg/d from age 5" =
    list(gc = list(drug = "vamorolone", mgkg = 6.0, start = 5, stop = 25)),
  "05 Intermittent prednisone 10on/10off" =
    list(gc = list(drug = "prednisone", mgkg = 0.75, start = 5, stop = 25,
                   regimen = "intermittent")),
  "06 Late deflazacort start (age 8)" =
    list(gc = list(drug = "deflazacort", mgkg = 0.9, start = 8, stop = 25)),
  "07 Deflazacort + eteplirsen" =
    list(gc = list(drug = "deflazacort", mgkg = 0.9, start = 5, stop = 25),
         aso = list(drug = "eteplirsen", start = 6, stop = 25)),
  "08 Deflazacort + viltolarsen" =
    list(gc = list(drug = "deflazacort", mgkg = 0.9, start = 5, stop = 25),
         aso = list(drug = "viltolarsen", start = 6, stop = 25)),
  "09 Deflazacort + givinostat" =
    list(gc = list(drug = "deflazacort", mgkg = 0.9, start = 5, stop = 25),
         giv = list(mg_bid = 53, start = 6, stop = 25)),
  "10 Deflazacort + idebenone" =
    list(gc = list(drug = "deflazacort", mgkg = 0.9, start = 5, stop = 25),
         idb = list(start = 6, stop = 25)),
  "11 Deflazacort + gene therapy (age 5)" =
    list(gc = list(drug = "deflazacort", mgkg = 0.9, start = 5, stop = 25),
         aav = list(vgkg = 1.33e14, at = 5)),
  "12 Deflazacort + gene therapy + givinostat" =
    list(gc = list(drug = "deflazacort", mgkg = 0.9, start = 5, stop = 25),
         aav = list(vgkg = 1.33e14, at = 5),
         giv = list(mg_bid = 53, start = 6, stop = 25))
)

#' Run every named scenario and return one long data frame.
dmd_run_all <- function(age_end = 25, delta = 168, genotype = 0.1) {
  bind_rows(lapply(names(DMD_SCENARIOS), function(nm) {
    args <- DMD_SCENARIOS[[nm]]
    args$label     <- nm
    args$age_end   <- age_end
    args$delta     <- delta
    args$genotype  <- genotype
    do.call(dmd_simulate, args)
  }))
}

## ===================================================================
## DERIVED CLINICAL SUMMARIES
## ===================================================================

#' Age at loss of ambulation (first age at which 6MWD < 30 m).
dmd_loa_age <- function(df) {
  lost <- df[df$SWD < 30, ]
  if (nrow(lost) == 0) return(NA_real_)
  min(lost$AGEy)
}

#' Age at which an endpoint first crosses a threshold.
dmd_cross_age <- function(df, var, thresh, below = TRUE) {
  hit <- if (below) df[df[[var]] < thresh, ] else df[df[[var]] > thresh, ]
  if (nrow(hit) == 0) return(NA_real_)
  min(hit$AGEy)
}

#' Value of a variable at a given age.
dmd_at_age <- function(df, var, age) df[[var]][which.min(abs(df$AGEy - age))]

#' Annualised slope of a variable between two ages.
dmd_slope <- function(df, var, a1, a2) {
  (dmd_at_age(df, var, a2) - dmd_at_age(df, var, a1)) / (a2 - a1)
}

#' Clinical summary table for a set of scenario runs.
dmd_summary <- function(all) {
  all %>%
    group_by(scenario) %>%
    group_modify(~ tibble::tibble(
      LoA_age      = dmd_loa_age(.x),
      SWD_age7     = dmd_at_age(.x, "SWD", 7),
      SWD_age10    = dmd_at_age(.x, "SWD", 10),
      NSAA_age7    = dmd_at_age(.x, "NSAA", 7),
      NSAA_age10   = dmd_at_age(.x, "NSAA", 10),
      FVC_age12    = dmd_at_age(.x, "FVCpp", 12),
      FVC_age18    = dmd_at_age(.x, "FVCpp", 18),
      LVEF_age18   = dmd_at_age(.x, "LVEF", 18),
      Fat_age12    = dmd_at_age(.x, "FATpct", 12),
      CK_age5      = dmd_at_age(.x, "CK", 5),
      Dys_age10    = dmd_at_age(.x, "DYS_TOT", 10),
      Age_FVC30    = dmd_cross_age(.x, "FVCpp", 30),
      Age_LVEF55   = dmd_cross_age(.x, "LVEF", 55),
      GC_burden_18 = dmd_at_age(.x, "GCAUC", 18)
    )) %>%
    ungroup() %>%
    mutate(across(where(is.numeric), ~ round(.x, 2)))
}

## ===================================================================
## STEADY-STATE / STRUCTURAL SELF-TEST
## ===================================================================

#' A healthy boy (dystrophin 100 %) must be an exact fixed point of the
#' 25 disease states.  Returns the maximum relative drift over 20 years.
dmd_steady_state_check <- function(years = 20, verbose = TRUE) {
  out <- dmd_simulate(label = "healthy", genotype = 100, age_start = 2,
                      age_end = 2 + years, delta = 168)
  states <- c("CAI", "ROS", "NFKB", "M1", "M2", "TGFB",
              "FIB", "FAT", "SC", "MUSL", "MUSR", "MUSH")
  d <- sapply(states, function(s) {
    v <- out[[s]]
    abs(v[length(v)] - v[1]) / max(abs(v[1]), 1e-12)
  })
  if (verbose) {
    cat("Healthy fixed-point drift over", years, "years (relative):\n")
    print(signif(d, 3))
    cat("Maximum relative drift:", signif(max(d), 3), "\n")
    cat("Healthy 6MWD at age 10:", round(dmd_at_age(out, "SWD", 10), 1), "m\n")
    cat("Healthy NSAA at age 10:", round(dmd_at_age(out, "NSAA", 10), 1), "\n")
    cat("Healthy FVC%p at age 12:", round(dmd_at_age(out, "FVCpp", 12), 1), "\n")
    cat("Healthy LVEF at age 18:", round(dmd_at_age(out, "LVEF", 18), 1), "%\n")
    cat("Healthy serum CK:", round(dmd_at_age(out, "CK", 10)), "U/L\n")
  }
  invisible(max(d))
}

## ===================================================================
## SCRIPT ENTRY POINT
## ===================================================================

if (sys.nframe() == 0L || identical(environment(), globalenv())) {
  if (!interactive() && identical(Sys.getenv("DMD_QUIET"), "")) {
    cat("DMD QSP model v2.0 compiled.\n")
    cat("  ODE compartments:", length(init(mod_dmd)), "\n")
    cat("  Parameters      :", length(param(mod_dmd)), "\n")
    cat("  Scenarios       :", length(DMD_SCENARIOS), "\n\n")

    dmd_steady_state_check()

    cat("\nRunning", length(DMD_SCENARIOS), "scenarios to age 25 ...\n")
    all <- dmd_run_all()
    print(as.data.frame(dmd_summary(all)))
  }
}
