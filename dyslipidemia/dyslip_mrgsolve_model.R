# =============================================================================
# Dyslipidemia QSP Model — mrgsolve implementation
# 이상지질혈증 정량적 시스템 약리학 모델
#
# Version : 2.0.0  (2026-12-18 validation rebuild)
# Author  : Claude Code Routine (CCR) — QSP disease model library
#
# WHY v2
# ------
# v1.0.0 (2026-06-17) compiled, but it had never been run.  Its untreated
# patient was nowhere near a steady state: over 52 simulated weeks LDL-C fell
# 130 -> 14.6 mg/dL, VLDL-C 30 -> 1.7, the hepatic bile-acid pool grew 157-fold
# and plaque burden grew 373-fold, while atorvastatin reached a plasma Cmax of
# 0.016 ng/mL (~1,700x too low, so the statin arm had *higher* LDL-C than no
# treatment) and evolocumab reached 45,651,377 ng/mL (a 1e6 instead of 1e3
# unit conversion, ~2,500x too high).  Rosuvastatin and fibrates were
# advertised but never implemented, `run_scenario()` returned an undefined
# object, and no output had ever been compared with a trial.  See
# dyslip_validation_report.md.
#
# v2 is a rebuild.  Time is in hours throughout; lipids are in mg/dL; PCSK9 and
# the PCSK9 antibody are in nM.  The untreated baseline is an *exact* algebraic
# steady state: $MAIN solves for the patient's hepatic LDL-receptor function
# from the prescribed baseline LDL-C and then sets every production rate so
# that every homeostatic state has zero derivative at t = 0.  Only the three
# states that are meant to progress (foam-cell burden, percent atheroma volume
# and cumulative LDL-years) move in an untreated patient.
#
# STRUCTURE — 36 ODEs
#   Drug PK (22)
#      1 ATOR_GUT   atorvastatin gut (mg)
#      2 ATOR_LIV   atorvastatin hepatocyte (mg)
#      3 ATOR_C     atorvastatin plasma central (mg)
#      4 ATOR_P     atorvastatin peripheral (mg)
#      5 ATOR_EFF   atorvastatin hepatic effect site (ng/mL)  <- PD driver
#      5 ROSU_GUT   rosuvastatin gut (mg)
#      6 ROSU_LIV   rosuvastatin hepatocyte (mg)
#      7 ROSU_C     rosuvastatin plasma central (mg)
#      8 ROSU_P     rosuvastatin peripheral (mg)
#      9 ROSU_EFF   rosuvastatin hepatic effect site (ng/mL)  <- PD driver
#      9 EZE_GUT    ezetimibe gut (mg)
#     10 EZE_EFF    ezetimibe enterocyte effect site (mg) <- PD driver
#     11 PMAB_SC    PCSK9 mAb SC depot (nmol)
#     12 PMAB_C     free PCSK9 mAb in plasma (nM)
#     13 PMAB_CX    PCSK9 . mAb complex (nM)
#     14 INCL_SC    inclisiran SC depot (mg)
#     15 INCL_LIV   inclisiran hepatocyte (mg)
#     16 RISC       RISC-loaded siRNA (relative)          <- PD driver
#     17 BEMP_GUT   bempedoic acid gut (mg)
#     18 BEMP_LIV   bempedoyl-CoA hepatocyte (mg)         <- PD driver
#     19 FENO_E     fenofibrate PPARa effect site (rel.)
#     20 COLE_E     colesevelam luminal effect site (rel.)
#   Cholesterol homeostasis (4)
#     21 HMGCR      hepatic HMG-CoA reductase (relative)
#     22 CHOL_HEP   regulatory hepatic cholesterol pool (mg/dL-eq)
#     23 CHOL_INT   intestinal luminal cholesterol (mg/dL-eq)
#     24 BILE       hepatic/enterohepatic bile-acid pool (mg/dL-eq)
#   Lipoproteins (5)
#     25 VLDL_C     VLDL cholesterol (mg/dL)
#     26 VLDL_TG    VLDL triglyceride = plasma TG (mg/dL)
#     27 IDL_C      IDL / remnant cholesterol (mg/dL)
#     28 LDL_C      LDL cholesterol (mg/dL)
#     29 HDL_C      HDL cholesterol (mg/dL)
#   Receptor / PCSK9 axis (2)
#     30 LDLR       hepatic LDL-receptor activity (relative, 1 = normal)
#     31 PCSK9      free plasma PCSK9 (nM)
#   Atherosclerosis (3)
#     32 FOAM       arterial foam-cell burden (relative)
#     33 PAV        percent atheroma volume (%)
#     34 LDLYR      cumulative LDL-C exposure (mg/dL . years)
#
# CENTRAL FEEDBACK (this is what makes the drug interactions come out right)
#   Statins and bempedoic acid lower the regulatory hepatic cholesterol pool;
#   ezetimibe and colesevelam lower it by cutting intestinal input and raising
#   bile-acid loss.  SREBP-2 activity is modelled as (CHOLH0/CHOL_HEP)^HILL,
#   and it raises HMG-CoA reductase, the LDL receptor *and* PCSK9 together.
#   Plasma PCSK9 is cleared mostly by the LDL receptor, so when a statin
#   doubles receptor activity the PCSK9 rise is damped to the ~+30 % that is
#   actually measured (Careskey 2008) rather than doubling.  That residual
#   PCSK9 rise is what a PCSK9 antibody or inclisiran then removes, which is
#   why they add ~60 % / ~50 % on top of a statin in this model.
#
# CALIBRATION ANCHORS (all reproduced in dyslip_calibration_checks.R)
#   CURVES  Jones 1998  atorvastatin 10/20/40/80 mg -> -37/-43/-49/-55 % LDL-C
#   STELLAR Jones 2003  rosuvastatin 10/20/40 mg    -> -46/-52/-55 % LDL-C
#   Sudhop 2002         ezetimibe 10 mg -> absorption -54 %, synthesis +89 %
#   Morrone 2012        ezetimibe on statin -> -23 % additional LDL-C
#   LAPLACE-2 / FOURIER evolocumab 140 mg Q2W on statin -> -59 to -64 % LDL-C,
#                       Cmax ~18.6 ug/mL, free PCSK9 > 85 % suppressed
#   ODYSSEY             alirocumab 75 mg Q2W -> -45 to -48 % LDL-C
#   ORION-10/11         inclisiran 284 mg d1, d90, Q6M -> LDL-C -52 %,
#                       PCSK9 -80 %, time-averaged LDL-C -54 %
#   CLEAR Harmony/Wisdom bempedoic acid 180 mg -> -18 % on background statin
#   Careskey 2008       atorvastatin 40 mg -> plasma PCSK9 +34 %
#   GLAGOV              PAV +0.05 %/78 wk at LDL-C 93 vs -0.95 % at LDL-C 36.6
#   CTT 2010            -1 mmol/L LDL-C -> RR 0.78 per year of treatment
#   FIELD / fenofibrate 145 mg -> TG -29 to -40 %, HDL-C +5 to +10 %
#   Colesevelam 3.75 g  -> LDL-C -15 to -18 %, TG +5 to +10 %
#
# Fitted parameters (6, fitted in dyslip_calibration_checks.R and written back
# here): IC50_ATOR, IC50_ROSU, HILL_SREBP, KCLR_PCSK9, EMAX_EZE, KPCDEG.
# Every other parameter is taken from the literature or is an explicit
# structural assumption; both are marked in the comments below.
#
# USAGE
#   source("dyslip_mrgsolve_model.R")                 # builds `dyslip_mod`
#   DYSLIP_RUN_SCENARIOS <- TRUE; source(...)         # also runs 10 scenarios
#   Rscript dyslip_mrgsolve_model.R                   # runs scenarios + prints
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
})

# ── 1.  Model code ───────────────────────────────────────────────────────────
dyslip_code <- '
$PROB
Dyslipidemia QSP model v2.0.0
36 ODEs, time in hours. Lipids mg/dL; PCSK9 and PCSK9 mAb nM.
Drugs: atorvastatin, rosuvastatin, ezetimibe, evolocumab/alirocumab,
inclisiran, bempedoic acid, fenofibrate, colesevelam.

$PARAM
// ===== PATIENT ============================================================
LDL_BL    = 130.0   // mg/dL  baseline LDL-C (sets receptor function)
TG_BL     = 150.0   // mg/dL  baseline triglycerides
HDL_BL    = 48.0    // mg/dL  baseline HDL-C
PCSK9_BL  = 4.03    // nM     baseline free plasma PCSK9 (= 250 ng/mL / 62 kDa)
PAV_BL    = 36.0    // %      baseline percent atheroma volume (GLAGOV mean)
WT        = 80.0    // kg     body weight

// ===== ATORVASTATIN PK ====================================================
// Lennernas 2003 Clin Pharmacokinet 42:1141; Cilla 1996 Clin Pharmacol Ther.
// Gut -> hepatocyte -> systemic structure: the liver sees the absorbed dose,
// plasma sees only what escapes first pass (absolute bioavailability ~12 %).
KA_ATOR   = 1.00    // 1/h   absorption into hepatocyte
FABS_ATOR = 0.30    // -     fraction of oral dose absorbed (Lennernas 2003)
KMET_ATOR = 0.90    // 1/h   hepatic metabolism (CYP3A4)
KSYS_ATOR = 0.60    // 1/h   hepatocyte -> systemic (F_sys = 0.30*0.6/1.5=0.12)
VLIV_ATOR = 1.50    // L     hepatocyte distribution volume
CL_ATOR   = 28.4    // L/h   systemic CL (F is explicit above; 40 mg -> AUC 169 ng.h/mL)
V1_ATOR   = 72.0    // L     central volume (40 mg -> Cmax ~ 28 ng/mL)
Q_ATOR    = 25.0    // L/h   inter-compartmental clearance
V2_ATOR   = 300.0   // L     peripheral volume (terminal t1/2 ~ 14 h)
KE0_ATOR  = 0.050   // 1/h   hepatic effect-site equilibration (t1/2 ~ 14 h).
                    //       The hepatocyte compartment itself turns over in
                    //       28 min, so without an effect site a once-daily
                    //       statin would inhibit HMG-CoA reductase for only a
                    //       few hours a day and lose almost all of its
                    //       time-averaged effect.  Statins in fact suppress
                    //       cholesterol synthesis across the whole dosing
                    //       interval (Lennernas 2003), which this captures.

// ===== ROSUVASTATIN PK ====================================================
// Martin 2003 J Clin Pharmacol 43:469. OATP1B1-mediated hepatic uptake;
// absolute bioavailability ~20 %, t1/2 ~19 h, Cmax(20 mg) ~ 18 ng/mL.
KA_ROSU   = 0.45    // 1/h
FABS_ROSU = 0.50    // -
KMET_ROSU = 0.30    // 1/h   hepatic elimination (mostly biliary, little CYP)
KSYS_ROSU = 0.20    // 1/h   hepatocyte -> systemic (F_sys = 0.5*0.4 = 0.20)
VLIV_ROSU = 1.50    // L
CL_ROSU   = 18.6    // L/h   systemic CL (20 mg -> AUC 215 ng.h/mL)
V1_ROSU   = 85.0    // L     central volume (20 mg -> Cmax ~ 18 ng/mL)
Q_ROSU    = 12.0    // L/h
V2_ROSU   = 250.0   // L     peripheral volume (terminal t1/2 ~ 20 h)
KE0_ROSU  = 0.036   // 1/h   hepatic effect-site equilibration (t1/2 ~ 19 h)

// ===== EZETIMIBE PK =======================================================
// Kosoglou 2005 Clin Pharmacokinet 44:467.  The active species is the
// glucuronide, which is delivered back to the enterocyte by enterohepatic
// recycling; the effect site below is that enterocyte pool (t1/2 ~ 22 h).
KA_EZE    = 1.20    // 1/h   gut -> enterocyte effect site
KOUT_EZE  = 0.0315  // 1/h   effect-site turnover (t1/2 22 h)
EC50_EZE  = 1.30    // mg    effect-site amount at half-maximal NPC1L1 block

// ===== PCSK9 MONOCLONAL ANTIBODY PK (evolocumab default) ==================
// Gibbs 2017 Clin Pharmacol Ther 102:315; Kasichayanula 2018 Clin Pharmacokinet.
KA_MAB    = 0.0094  // 1/h   SC absorption (t1/2,abs ~ 3 d, Tmax 3-4 d)
F_MAB     = 0.72    // -     SC bioavailability
V_MAB     = 3.90    // L     central volume
KEL_MAB   = 0.00318 // 1/h   linear elimination (t1/2 ~ 9 d)
KON_MAB   = 0.10    // 1/(nM.h) association with PCSK9
KOFF_MAB  = 0.0016  // 1/h   dissociation (Kd = 16 pM)
KDEG_CX   = 0.0058  // 1/h   PCSK9.mAb complex elimination (t1/2 ~ 5 d)

// ===== INCLISIRAN PK/PD ===================================================
// Wright 2020 Clin Pharmacokinet 59:1031; ORION-1 Ray 2017 Lancet 389:1409.
KA_INCL   = 0.35    // 1/h   SC absorption
FLIV_INCL = 0.50    // -     fraction taken up by hepatocytes (GalNAc-ASGPR)
KEL_INCL  = 0.077   // 1/h   hepatocyte clearance (tissue t1/2 ~ 9 h)
KLOAD_RISC= 0.020   // 1/(mg.h) RISC loading rate constant
KOFF_RISC = 0.00064 // 1/h   RISC-loaded siRNA loss (t1/2 ~ 45 d)
EC50_RISC = 3.258    // rel.  RISC at half-max PCSK9 mRNA silencing   [FITTED]
EMAX_RISC = 0.88    // -     maximum fractional silencing of PCSK9 synthesis

// ===== BEMPEDOIC ACID PK/PD ===============================================
// Prodrug activated by ACSVL1, which is expressed in liver but not muscle.
// Ballantyne 2018; CLEAR Harmony Ray 2019 NEJM 380:1022.
KA_BEMP   = 0.60    // 1/h
FABS_BEMP = 0.60    // -
KEL_BEMP  = 0.036   // 1/h   hepatic elimination (t1/2 ~ 19 h)
EC50_BEMP = 271.9    // mg    hepatic amount at half-max ACL block    [FITTED]
EMAX_BEMP = 0.55    // -     maximum fractional block of cholesterol synthesis

// ===== FENOFIBRATE (K-PD) =================================================
// FIELD Keech 2005 Lancet 366:1849; Davidson 2007 Am J Cardiol.
KIN_FENO  = 0.00578 // 1/h   effect-site onset (t1/2 ~ 5 d)
KOUT_FENO = 0.00578 // 1/h
ED50_FENO = 145.0   // mg/d  dose giving half-maximal PPARa effect
ELPL_FENO = 1.10    // -     maximal fractional increase in LPL lipolysis
ETG_FENO  = 0.22    // -     maximal fractional fall in VLDL-TG secretion
EHDL_FENO = 0.045   // -     maximal fractional rise in ApoA-I synthesis

// ===== COLESEVELAM (K-PD) =================================================
// Bays 2008; Insull 2001.  Binds bile acids in the lumen -> faecal loss.
KIN_COLE  = 0.12    // 1/h
KOUT_COLE = 0.12    // 1/h
ED50_COLE = 3750.0  // mg/d
EMAX_COLE = 17.47    // -     max fold-increase in bile-acid loss     [FITTED]

// ===== CHOLESTEROL HOMEOSTASIS ============================================
CHOLH0     = 100.0   // mg/dL-eq  regulatory hepatic cholesterol pool (normalisation)
HILL_SREBP = 6.000   // -   SREBP-2 response exponent (bound)          [FITTED]
KDEG_HMGCR = 0.0866  // 1/h HMG-CoA reductase turnover (t1/2 ~ 8 h, Edwards 1983)
KBA        = 0.0100  // 1/h bile-acid synthesis from hepatic cholesterol (CYP7A1)
KBA_LOSS   = 0.0250  // 1/h faecal bile-acid loss
FXR_P      = 0.80    // -   CYP7A1 derepression exponent when the pool falls
KBIL_C     = 0.0180  // 1/h biliary free-cholesterol secretion
DIET       = 2.00    // mg/dL-eq/h dietary cholesterol input (~300 mg/d)
KABS       = 0.0900  // 1/h NPC1L1-mediated absorption (~50 % absorbed)
KFEC       = 0.0900  // 1/h faecal loss of luminal cholesterol
VSEC_P     = 0.35    // -   VLDL-C secretion sensitivity to the hepatic pool
TSEC_P     = 0.00    // -   VLDL-TG secretion sensitivity to the hepatic pool.
                     //     KNOWN LIMITATION, deliberately left at zero: VLDL
                     //     secretion here is set by the regulated hepatic pool,
                     //     which SREBP-2 holds almost constant, so no value of
                     //     this exponent reproduces the 20-30 % triglyceride
                     //     fall that statins actually produce (a scan over
                     //     0-1.2 reaches only -10 %).  That fall comes from
                     //     reduced VLDL-apoB *secretion* (Packard 1999), which
                     //     would need the secretion term to be driven by the
                     //     cholesterol input flux rather than the pool.  In
                     //     this version statins lower LDL-C entirely through
                     //     receptor-mediated clearance.  See the validation
                     //     report, recorded miss 1.
FXR_TG     = 0.090   // -   bile-acid-pool sensitivity of VLDL-TG secretion.
                     //     A sequestrant depletes bile acids, FXR signalling
                     //     falls, SREBP-1c rises and triglycerides go UP -
                     //     the well-known adverse effect of this class.
FREG       = 0.950   // -   share of returned lipoprotein cholesterol reaching
                     //     the regulatory (ER/SREBP-sensing) pool     [FITTED]

// ===== LIPOPROTEIN KINETICS ===============================================
// Fractional catabolic rates from stable-isotope apoB kinetics
// (Packard 2000 J Lipid Res; Millar 2005; Reyes-Soffer 2017).
KLIP      = 0.250   // 1/h  VLDL lipolysis (LPL)        ~6 pools/day
KUPT_VLDL = 0.050   // 1/h  LDLR-dependent VLDL uptake (per unit LDLR)
KIDL      = 0.250   // 1/h  IDL -> LDL conversion (hepatic lipase)
KUPT_IDL  = 0.150   // 1/h  LDLR-dependent IDL/remnant uptake
CL_LDLR   = 0.0102  // 1/h  LDLR-dependent LDL clearance (70 % of FCR 0.35/d)
CL_NR     = 0.0044  // 1/h  receptor-independent LDL clearance
FVI       = 0.62    // -    cholesterol carried VLDL -> IDL through lipolysis
FIL       = 0.62    // -    cholesterol carried IDL -> LDL
KCAT_HDL  = 0.0105  // 1/h  HDL apoA-I catabolism (FCR ~0.25/d)
CETP_P    = 0.15    // -    CETP-driven HDL loss as TG rises

// ===== LDL RECEPTOR / PCSK9 AXIS ==========================================
KDEG_LDLR  = 0.1733 // 1/h  LDLR turnover (t1/2 ~ 4 h, Goldstein 1985)
KPCDEG     = 0.03807 // 1/(nM.h) PCSK9-driven LDLR degradation        [FITTED]
KDEG_PCSK9 = 0.0120 // 1/h  LDLR-independent PCSK9 clearance (see note below)
KCLR_PCSK9 = 0.02375 // 1/(rel.h) LDLR-mediated PCSK9 clearance       [FITTED]
MW_PCSK9   = 62.0   // kDa  for the ng/mL readout

// ===== STATIN PHARMACODYNAMICS ============================================
IC50_ATOR = 105.1    // ng/mL effect-site conc at 50 % HMGCR block    [FITTED]
IC50_ROSU = 239.8    // ng/mL                                          [FITTED]
HILL_STAT = 0.400    // -     [FITTED] < 1: the log-linear rule-of-6-percent shape
EMAX_STAT = 0.980    // -     maximum fractional HMGCR inhibition     [FITTED]
EMAX_EZE  = 0.879    // -     maximum fractional NPC1L1 block          [FITTED]

// ===== ATHEROSCLEROSIS ====================================================
// Two-point calibration to GLAGOV (Nicholls 2016 JAMA 316:2373):
// PAV +0.05 %/78 wk at mean LDL-C 93 mg/dL, -0.95 %/78 wk at 36.6 mg/dL.
KPAV      = 1.353e-6 // %/(mg/dL)/h
LDL_NULL  = 90.2     // mg/dL LDL-C at which PAV neither grows nor regresses
KHDL_PAV  = 2.0e-6   // %/(mg/dL)/h  HDL-C modifier around HDL_REF
HDL_REF   = 48.0     // mg/dL
KFOAM     = 1.0e-4   // 1/h  foam-cell formation per mg/dL LDL-C
KEFL      = 0.0025   // 1/h  HDL-dependent foam-cell efflux
BETA_CTT  = -0.00642 // 1/(mg/dL)  ln(0.78)/38.67 — CTT per-year risk slope

// ===== TREATMENT SWITCHES (0/1) and daily doses ===========================
USE_ATOR = 0
USE_ROSU = 0
USE_EZE  = 0
USE_MAB  = 0
USE_INCL = 0
USE_BEMP = 0
DOSE_FENO = 0.0    // mg/d fenofibrate (K-PD, no dosing event needed)
DOSE_COLE = 0.0    // mg/d colesevelam (K-PD)

$CMT
ATOR_GUT ATOR_LIV ATOR_C ATOR_P ATOR_EFF
ROSU_GUT ROSU_LIV ROSU_C ROSU_P ROSU_EFF
EZE_GUT EZE_EFF
PMAB_SC PMAB_C PMAB_CX
INCL_SC INCL_LIV RISC
BEMP_GUT BEMP_LIV
FENO_E COLE_E
HMGCR CHOL_HEP CHOL_INT BILE
VLDL_C VLDL_TG IDL_C LDL_C HDL_C
LDLR PCSK9
FOAM PAV LDLYR

$GLOBAL
// Patient-specific constants solved once per parameter set in $MAIN
double LDLR_F;     // receptor-function multiplier reproducing LDL_BL
double IDL_SS;     // baseline IDL-C
double VLDL_SS;    // baseline VLDL-C
double SECV;       // baseline VLDL-C secretion (mg/dL/h)
double SECTG;      // baseline VLDL-TG secretion (mg/dL/h)
double SYNC0;      // baseline de-novo hepatic cholesterol synthesis
double KSYN_LDLR;  // LDLR synthesis rate
double KSYN_PC;    // PCSK9 synthesis rate
double KSYN_HMG;   // HMGCR synthesis rate
double SYN_HDL;    // apoA-I / HDL production rate
double CINT_SS;    // baseline luminal cholesterol
double BILE_SS;    // baseline bile-acid pool
double FOAM_SS;    // baseline foam-cell burden
double SYN_OUT;    // current de-novo hepatic cholesterol synthesis (readout)
double ABS_FRAC;   // current fractional intestinal cholesterol absorption
double INH_OUT;    // current fractional block of cholesterol synthesis
#define SAFE(x) ((x) > 1e-9 ? (x) : 1e-9)

$MAIN
// ── Solve the patient steady state ───────────────────────────────────────
// VLDL-C from the patient TG by the Friedewald relation.
VLDL_SS = TG_BL / 5.0;

// LDL-C at steady state falls monotonically with receptor function, so a
// bisection recovers the receptor-function multiplier that reproduces LDL_BL.
double lo = 0.01;
double hi = 60.0;
double lf = 1.0;
double idl_t = 0.0;
double ldl_t = 0.0;
for (int i = 0; i < 70; i++) {
  lf = 0.5 * (lo + hi);
  idl_t = FVI * KLIP * VLDL_SS / (KIDL + KUPT_IDL * lf);
  ldl_t = FIL * KIDL * idl_t / (CL_LDLR * lf + CL_NR);
  if (ldl_t > LDL_BL) lo = lf; else hi = lf;
}
LDLR_F = lf;
IDL_SS = FVI * KLIP * VLDL_SS / (KIDL + KUPT_IDL * LDLR_F);
SECV   = (KLIP + KUPT_VLDL * LDLR_F) * VLDL_SS;
SECTG  = KLIP * TG_BL;

// Receptor / PCSK9 axis: production rates that hold the baseline exactly.
KSYN_LDLR = (KDEG_LDLR + KPCDEG * PCSK9_BL) * LDLR_F;
KSYN_PC   = (KDEG_PCSK9 + KCLR_PCSK9 * LDLR_F) * PCSK9_BL;
KSYN_HMG  = KDEG_HMGCR;                       // HMGCR baseline = 1
SYN_HDL   = KCAT_HDL * HDL_BL;

// Intestine and bile.
CINT_SS = (DIET + KBIL_C * CHOLH0) / (KABS + KFEC);
BILE_SS = KBA * CHOLH0 / KBA_LOSS;

// Hepatic cholesterol balance -> de-novo synthesis that closes it.
double uptake0 = FREG * (CL_LDLR * LDLR_F * LDL_BL
               + KUPT_IDL * LDLR_F * IDL_SS
               + KUPT_VLDL * LDLR_F * VLDL_SS);
SYNC0 = SECV + KBIL_C * CHOLH0 + KBA * CHOLH0 - uptake0 - KABS * CINT_SS;
if (SYNC0 < 0.01) SYNC0 = 0.01;   // very high LDL-C: synthesis is already minimal

// Foam-cell baseline that is stationary at the patient baseline.
FOAM_SS = KFOAM * LDL_BL * (HDL_REF / SAFE(HDL_BL))
          / (KEFL * (HDL_BL / HDL_REF));

// ── Initial conditions ───────────────────────────────────────────────────
HMGCR_0    = 1.0;
CHOL_HEP_0 = CHOLH0;
CHOL_INT_0 = CINT_SS;
BILE_0     = BILE_SS;
VLDL_C_0   = VLDL_SS;
VLDL_TG_0  = TG_BL;
IDL_C_0    = IDL_SS;
LDL_C_0    = LDL_BL;
HDL_C_0    = HDL_BL;
LDLR_0     = LDLR_F;
PCSK9_0    = PCSK9_BL;
FOAM_0     = FOAM_SS;
PAV_0      = PAV_BL;
LDLYR_0    = 0.0;

$ODE
// ── Drug concentrations and effect ───────────────────────────────────────
double CL_AT = ATOR_EFF;   // ng/mL, hepatic effect site (see KE0_ATOR)
double CL_RO = ROSU_EFF;   // ng/mL, hepatic effect site

double inh_at = (USE_ATOR > 0.5)
  ? EMAX_STAT * pow(SAFE(CL_AT), HILL_STAT) /
      (pow(IC50_ATOR, HILL_STAT) + pow(SAFE(CL_AT), HILL_STAT)) : 0.0;
double inh_ro = (USE_ROSU > 0.5)
  ? EMAX_STAT * pow(SAFE(CL_RO), HILL_STAT) /
      (pow(IC50_ROSU, HILL_STAT) + pow(SAFE(CL_RO), HILL_STAT)) : 0.0;
double inh_bm = (USE_BEMP > 0.5)
  ? EMAX_BEMP * BEMP_LIV / (EC50_BEMP + SAFE(BEMP_LIV)) : 0.0;
// Statins and bempedoic acid act in series on the same pathway.
double inh_syn = 1.0 - (1.0 - inh_at) * (1.0 - inh_ro) * (1.0 - inh_bm);

double inh_eze = (USE_EZE > 0.5)
  ? EMAX_EZE * EZE_EFF / (EC50_EZE + SAFE(EZE_EFF)) : 0.0;

double sil = (USE_INCL > 0.5)
  ? EMAX_RISC * RISC / (EC50_RISC + SAFE(RISC)) : 0.0;

double ef_fen = FENO_E;      // 0-1, driven by DOSE_FENO below
double ef_col = COLE_E;      // 0-1

// ── SREBP-2 activity ─────────────────────────────────────────────────────
double srebp = pow(CHOLH0 / SAFE(CHOL_HEP), HILL_SREBP);

// ── 1-4. Atorvastatin PK ─────────────────────────────────────────────────
dxdt_ATOR_GUT = -KA_ATOR * ATOR_GUT;
dxdt_ATOR_LIV = KA_ATOR * FABS_ATOR * ATOR_GUT
                - (KMET_ATOR + KSYS_ATOR) * ATOR_LIV;
dxdt_ATOR_C   = KSYS_ATOR * ATOR_LIV
                - (CL_ATOR + Q_ATOR) / V1_ATOR * ATOR_C
                + Q_ATOR / V2_ATOR * ATOR_P;
dxdt_ATOR_P   = Q_ATOR / V1_ATOR * ATOR_C - Q_ATOR / V2_ATOR * ATOR_P;
dxdt_ATOR_EFF = KE0_ATOR * ((ATOR_LIV / VLIV_ATOR) * 1000.0 - ATOR_EFF);

// ── 5-8. Rosuvastatin PK ─────────────────────────────────────────────────
dxdt_ROSU_GUT = -KA_ROSU * ROSU_GUT;
dxdt_ROSU_LIV = KA_ROSU * FABS_ROSU * ROSU_GUT
                - (KMET_ROSU + KSYS_ROSU) * ROSU_LIV;
dxdt_ROSU_C   = KSYS_ROSU * ROSU_LIV
                - (CL_ROSU + Q_ROSU) / V1_ROSU * ROSU_C
                + Q_ROSU / V2_ROSU * ROSU_P;
dxdt_ROSU_P   = Q_ROSU / V1_ROSU * ROSU_C - Q_ROSU / V2_ROSU * ROSU_P;
dxdt_ROSU_EFF = KE0_ROSU * ((ROSU_LIV / VLIV_ROSU) * 1000.0 - ROSU_EFF);

// ── 8-9. Ezetimibe ───────────────────────────────────────────────────────
dxdt_EZE_GUT = -KA_EZE * EZE_GUT;
dxdt_EZE_EFF = KA_EZE * EZE_GUT - KOUT_EZE * EZE_EFF;

// ── 10-12. PCSK9 antibody + binding ──────────────────────────────────────
double bind = KON_MAB * PMAB_C * PCSK9;
dxdt_PMAB_SC = -KA_MAB * PMAB_SC;
dxdt_PMAB_C  = KA_MAB * F_MAB * PMAB_SC / V_MAB
               - KEL_MAB * PMAB_C - bind + KOFF_MAB * PMAB_CX;
dxdt_PMAB_CX = bind - KOFF_MAB * PMAB_CX - KDEG_CX * PMAB_CX;

// ── 13-15. Inclisiran ────────────────────────────────────────────────────
dxdt_INCL_SC  = -KA_INCL * INCL_SC;
dxdt_INCL_LIV = KA_INCL * FLIV_INCL * INCL_SC - KEL_INCL * INCL_LIV;
dxdt_RISC     = KLOAD_RISC * INCL_LIV - KOFF_RISC * RISC;

// ── 16-17. Bempedoic acid ────────────────────────────────────────────────
dxdt_BEMP_GUT = -KA_BEMP * BEMP_GUT;
dxdt_BEMP_LIV = KA_BEMP * FABS_BEMP * BEMP_GUT - KEL_BEMP * BEMP_LIV;

// ── 18-19. Fenofibrate and colesevelam effect sites (K-PD) ───────────────
double drv_fen = DOSE_FENO / (ED50_FENO + DOSE_FENO);
double drv_col = DOSE_COLE / (ED50_COLE + DOSE_COLE);
dxdt_FENO_E = KIN_FENO * drv_fen - KOUT_FENO * FENO_E;
dxdt_COLE_E = KIN_COLE * drv_col - KOUT_COLE * COLE_E;

// ── 20. HMG-CoA reductase (SREBP-2 regulated) ────────────────────────────
dxdt_HMGCR = KSYN_HMG * srebp - KDEG_HMGCR * HMGCR;

// ── Fluxes shared by the hepatic and lipoprotein balances ────────────────
double syn_chol = SYNC0 * HMGCR * (1.0 - inh_syn);
SYN_OUT  = syn_chol;
INH_OUT  = inh_syn;
ABS_FRAC = KABS * (1.0 - inh_eze) / (KABS * (1.0 - inh_eze) + KFEC);
double abs_chol = KABS * (1.0 - inh_eze) * CHOL_INT;
double sec_vldl = SECV * pow(SAFE(CHOL_HEP) / CHOLH0, VSEC_P);
double kba_eff  = KBA * pow(BILE_SS / SAFE(BILE), FXR_P);
double kbal_eff = KBA_LOSS * (1.0 + EMAX_COLE * ef_col);
double klip_eff = KLIP * (1.0 + ELPL_FENO * ef_fen);
double uptake   = FREG * (CL_LDLR * LDLR * LDL_C
                + KUPT_IDL * LDLR * IDL_C
                + KUPT_VLDL * LDLR * VLDL_C);

// ── 21. Regulatory hepatic cholesterol pool ──────────────────────────────
dxdt_CHOL_HEP = syn_chol + abs_chol + uptake
                - sec_vldl - KBIL_C * CHOL_HEP - kba_eff * CHOL_HEP;

// ── 22. Intestinal luminal cholesterol ───────────────────────────────────
dxdt_CHOL_INT = DIET + KBIL_C * CHOL_HEP - abs_chol - KFEC * CHOL_INT;

// ── 23. Bile-acid pool ───────────────────────────────────────────────────
dxdt_BILE = kba_eff * CHOL_HEP - kbal_eff * BILE;

// ── 24-28. Lipoproteins ──────────────────────────────────────────────────
dxdt_VLDL_C  = sec_vldl - (klip_eff + KUPT_VLDL * LDLR) * VLDL_C;
dxdt_VLDL_TG = SECTG * (1.0 - ETG_FENO * ef_fen)
               * pow(SAFE(CHOL_HEP) / CHOLH0, TSEC_P)
               * pow(BILE_SS / SAFE(BILE), FXR_TG)
               - klip_eff * VLDL_TG;
dxdt_IDL_C   = FVI * klip_eff * VLDL_C - (KIDL + KUPT_IDL * LDLR) * IDL_C;
dxdt_LDL_C   = FIL * KIDL * IDL_C - (CL_LDLR * LDLR + CL_NR) * LDL_C;
dxdt_HDL_C   = SYN_HDL * (1.0 + EHDL_FENO * ef_fen)
               - KCAT_HDL * HDL_C * pow(SAFE(VLDL_TG) / TG_BL, CETP_P);

// ── 29. LDL receptor ─────────────────────────────────────────────────────
dxdt_LDLR = KSYN_LDLR * srebp - KDEG_LDLR * LDLR - KPCDEG * PCSK9 * LDLR;

// ── 30. Free plasma PCSK9 ────────────────────────────────────────────────
dxdt_PCSK9 = KSYN_PC * srebp * (1.0 - sil)
             - (KDEG_PCSK9 + KCLR_PCSK9 * LDLR) * PCSK9
             - bind + KOFF_MAB * PMAB_CX;

// ── 31-33. Atherosclerosis and cumulative exposure ───────────────────────
dxdt_FOAM  = KFOAM * LDL_C * (HDL_REF / SAFE(HDL_C))
             - KEFL * FOAM * (HDL_C / HDL_REF);
dxdt_PAV   = KPAV * (LDL_C - LDL_NULL) - KHDL_PAV * (HDL_C - HDL_REF);
dxdt_LDLYR = LDL_C / 8766.0;     // mg/dL . years

$TABLE
capture LDLC      = LDL_C;
capture HDLC      = HDL_C;
capture TG        = VLDL_TG;
capture VLDLC     = VLDL_C;
capture IDLC      = IDL_C;
capture REMNANT   = VLDL_C + IDL_C;
capture NONHDL    = LDL_C + VLDL_C + IDL_C;
capture TC        = LDL_C + VLDL_C + IDL_C + HDL_C;
capture APOB      = (LDL_C + VLDL_C + IDL_C) / 1.38;   // mg/dL, Sniderman 2011
capture PCSK9_nM  = PCSK9;
capture PCSK9_ng  = PCSK9 * MW_PCSK9;
capture PCSK9_tot = (PCSK9 + PMAB_CX) * MW_PCSK9;
capture MAB_free  = PMAB_C;
capture MAB_ugmL  = PMAB_C * 144.0 / 1000.0;           // nM -> ug/mL (144 kDa)
capture LDLR_rel  = LDLR;
capture SREBP     = pow(CHOLH0 / SAFE(CHOL_HEP), HILL_SREBP);
capture CHOLHEP   = CHOL_HEP;
capture SYNRATE   = SYN_OUT;
capture ABSFRAC   = ABS_FRAC;
capture INH_SYN   = INH_OUT;
capture ATOR_ng   = (ATOR_C / V1_ATOR) * 1000.0;       // ng/mL plasma
capture ROSU_ng   = (ROSU_C / V1_ROSU) * 1000.0;       // ng/mL plasma
capture BEMP_mg   = BEMP_LIV;
capture ATOR_eff  = ATOR_EFF;                          // ng/mL hepatic effect site
capture ROSU_eff  = ROSU_EFF;
capture RISC_rel  = RISC;
capture PAV_pct   = PAV;
capture FOAM_rel  = FOAM;
capture LDLYEARS  = LDLYR;
capture RRR_CTT   = 1.0 - exp(BETA_CTT * (LDL_C - LDL_BL));
'

dyslip_mod <- mrgsolve::mcode("dyslipidemia_qsp_v2", dyslip_code, quiet = TRUE)

# ── 2.  Dosing helpers ───────────────────────────────────────────────────────
MW_EVOL_KDA <- 144            # evolocumab / alirocumab ~ 144-146 kDa
mab_nmol    <- function(mg) mg / MW_EVOL_KDA * 1e3   # mg -> nmol

#' Atorvastatin, oral, once daily
ev_ator <- function(dose = 40, days = 364)
  mrgsolve::ev(amt = dose, cmt = "ATOR_GUT", ii = 24, addl = days - 1, time = 0)

#' Rosuvastatin, oral, once daily
ev_rosu <- function(dose = 20, days = 364)
  mrgsolve::ev(amt = dose, cmt = "ROSU_GUT", ii = 24, addl = days - 1, time = 0)

#' Ezetimibe 10 mg, oral, once daily
ev_eze <- function(dose = 10, days = 364)
  mrgsolve::ev(amt = dose, cmt = "EZE_GUT", ii = 24, addl = days - 1, time = 0)

#' PCSK9 antibody, SC.  `dose` is in mg and converted to nmol.
ev_mab <- function(dose = 140, ii_days = 14, n = 26)
  mrgsolve::ev(amt = mab_nmol(dose), cmt = "PMAB_SC",
               ii = ii_days * 24, addl = n - 1, time = 0)

#' Bempedoic acid 180 mg, oral, once daily
ev_bemp <- function(dose = 180, days = 364)
  mrgsolve::ev(amt = dose, cmt = "BEMP_GUT", ii = 24, addl = days - 1, time = 0)

#' Inclisiran 284 mg SC: day 1, day 90, then every 180 days (ORION schedule)
ev_incl <- function(dose = 284, end_day = 540) {
  tms <- c(0, 90)
  nxt <- 270
  while (nxt <= end_day) { tms <- c(tms, nxt); nxt <- nxt + 180 }
  mrgsolve::ev(amt = dose, cmt = "INCL_SC", time = tms * 24)
}

#' Alirocumab parameter set (Kasichayanula 2018): smaller Vc, faster CL.
alirocumab_param <- list(V_MAB = 2.90, KEL_MAB = 0.00412, KA_MAB = 0.0110,
                         F_MAB = 0.80)

# ── 3.  Treatment scenarios ──────────────────────────────────────────────────
DYSLIP_SCENARIOS <- list(
  list(id = 1, label = "No treatment (natural history)",
       param = list(), dose = NULL),
  list(id = 2, label = "Atorvastatin 40 mg QD",
       param = list(USE_ATOR = 1), dose = ev_ator(40)),
  list(id = 3, label = "Rosuvastatin 20 mg QD",
       param = list(USE_ROSU = 1), dose = ev_rosu(20)),
  list(id = 4, label = "Atorvastatin 40 + Ezetimibe 10",
       param = list(USE_ATOR = 1, USE_EZE = 1),
       dose = ev_ator(40) + ev_eze(10)),
  list(id = 5, label = "Atorvastatin 40 + Evolocumab 140 Q2W",
       param = list(USE_ATOR = 1, USE_MAB = 1),
       dose = ev_ator(40) + ev_mab(140)),
  list(id = 6, label = "Triple: Atorva + Eze + Evolocumab",
       param = list(USE_ATOR = 1, USE_EZE = 1, USE_MAB = 1),
       dose = ev_ator(40) + ev_eze(10) + ev_mab(140)),
  list(id = 7, label = "Atorvastatin 40 + Inclisiran 284 (ORION)",
       param = list(USE_ATOR = 1, USE_INCL = 1),
       dose = ev_ator(40) + ev_incl(284, end_day = 364)),
  list(id = 8, label = "Bempedoic acid 180 + Ezetimibe 10 (statin-intolerant)",
       param = list(USE_BEMP = 1, USE_EZE = 1),
       dose = ev_bemp(180) + ev_eze(10)),
  list(id = 9, label = "Fenofibrate 145 mg QD (hypertriglyceridaemia)",
       param = list(DOSE_FENO = 145), dose = NULL),
  list(id = 10, label = "Colesevelam 3.75 g/d",
       param = list(DOSE_COLE = 3750), dose = NULL)
)

#' Run one scenario and return a data.frame.
#'
#' @param sc      a scenario list (label/param/dose)
#' @param patient named list of patient parameters (LDL_BL, TG_BL, ...)
#' @param end_h   simulation length in hours
#' @param delta   output interval in hours
dyslip_run <- function(sc, patient = list(), end_h = 52 * 7 * 24, delta = 24) {
  pars <- c(patient, sc$param)
  m <- if (length(pars)) mrgsolve::param(dyslip_mod, pars) else dyslip_mod
  ev_ <- sc$dose
  out <- if (is.null(ev_)) {
    mrgsolve::mrgsim(m, end = end_h, delta = delta)
  } else {
    mrgsolve::mrgsim(m, events = ev_, end = end_h, delta = delta)
  }
  out <- as.data.frame(out)
  out$scenario_id <- sc$id
  out$scenario    <- sc$label
  out$week        <- out$time / 168
  out
}

#' Run every scenario for one patient; returns a single data.frame.
dyslip_run_all <- function(patient = list(), end_h = 52 * 7 * 24, delta = 24,
                           scenarios = DYSLIP_SCENARIOS) {
  do.call(rbind, lapply(scenarios, dyslip_run,
                        patient = patient, end_h = end_h, delta = delta))
}

# ── 4.  Script mode ──────────────────────────────────────────────────────────
if (!exists("DYSLIP_RUN_SCENARIOS")) {
  DYSLIP_RUN_SCENARIOS <- !interactive() &&
    identical(basename(sub("^--file=", "", grep("^--file=", commandArgs(FALSE),
                                                value = TRUE)[1])),
              "dyslip_mrgsolve_model.R")
  if (is.na(DYSLIP_RUN_SCENARIOS)) DYSLIP_RUN_SCENARIOS <- FALSE
}

if (isTRUE(DYSLIP_RUN_SCENARIOS)) {

  cat("Dyslipidemia QSP model v2.0.0 — 36 ODEs\n")
  cat("Patient: LDL-C 130, TG 150, HDL-C 48 mg/dL, PAV 36 %\n\n")

  # -- (a) baseline steady state ---------------------------------------------
  base <- dyslip_run(DYSLIP_SCENARIOS[[1]], end_h = 5 * 365 * 24, delta = 24)
  homeo <- c("LDL_C", "HDL_C", "VLDL_TG", "VLDL_C", "IDL_C", "CHOL_HEP",
             "CHOL_INT", "BILE", "LDLR", "PCSK9", "HMGCR")
  cat("── Untreated steady state over 5 years (homeostatic states) ─────────\n")
  cat(sprintf("%-10s %12s %12s %10s\n", "state", "t = 0", "5 years", "drift %"))
  worst <- 0
  for (s in homeo) {
    a <- base[[s]][1]; b <- base[[s]][nrow(base)]
    d <- 100 * (b - a) / a
    worst <- max(worst, abs(d))
    cat(sprintf("%-10s %12.4f %12.4f %9.4f%%\n", s, a, b, d))
  }
  cat(sprintf("\nLargest 5-year drift: %.4f %% (target < 0.1 %%)\n", worst))
  cat(sprintf("Progressive states (by design): PAV %.2f -> %.2f %%, ",
              base$PAV[1], base$PAV[nrow(base)]))
  cat(sprintf("LDL-years %.0f\n\n", base$LDLYR[nrow(base)]))

  # -- (b) scenarios ---------------------------------------------------------
  res <- dyslip_run_all(end_h = 52 * 7 * 24, delta = 24)
  cat("── LDL-C, non-HDL-C, TG and HDL-C at week 52 ────────────────────────\n")
  cat(sprintf("%-52s %8s %8s %8s %8s %8s\n",
              "Scenario", "LDL-C", "dLDL %", "nonHDL", "TG %", "HDL %"))
  cat(strrep("-", 96), "\n")
  for (sc in DYSLIP_SCENARIOS) {
    d <- res[res$scenario_id == sc$id, ]
    e <- d[nrow(d), ]
    cat(sprintf("%-52s %8.1f %7.1f%% %8.1f %7.1f%% %7.1f%%\n",
                substr(sc$label, 1, 52), e$LDLC,
                100 * (e$LDLC - d$LDLC[1]) / d$LDLC[1], e$NONHDL,
                100 * (e$TG - d$TG[1]) / d$TG[1],
                100 * (e$HDLC - d$HDLC[1]) / d$HDLC[1]))
  }

  cat("\n── PCSK9 axis and plaque at week 52 ─────────────────────────────────\n")
  cat(sprintf("%-52s %10s %10s %9s\n",
              "Scenario", "PCSK9 ng/mL", "LDLR rel", "PAV %"))
  cat(strrep("-", 96), "\n")
  for (sc in DYSLIP_SCENARIOS) {
    d <- res[res$scenario_id == sc$id, ]
    e <- d[nrow(d), ]
    cat(sprintf("%-52s %10.1f %10.2f %9.2f\n",
                substr(sc$label, 1, 52), e$PCSK9_ng, e$LDLR_rel, e$PAV_pct))
  }

  cat("\nClinical reference values (see dyslip_calibration_checks.R):\n")
  cat("  Atorvastatin 40 mg      -49 % LDL-C   (CURVES, Jones 1998)\n")
  cat("  Rosuvastatin 20 mg      -52 % LDL-C   (STELLAR, Jones 2003)\n")
  cat("  + Ezetimibe 10 mg       -23 % more    (Morrone 2012)\n")
  cat("  + Evolocumab 140 Q2W    -59 to -64 %  (LAPLACE-2, FOURIER)\n")
  cat("  + Inclisiran 284 mg     -50 to -52 %  (ORION-10/11)\n")
  cat("  Bempedoic + ezetimibe   -36 to -38 %  (Ballantyne 2020)\n")
  cat("  Fenofibrate 145 mg      TG -29 to -40 %, HDL-C +5 to +10 % (FIELD)\n")
  cat("  Colesevelam 3.75 g      -15 to -18 % LDL-C (Insull 2001)\n")
  cat("\nRun `Rscript dyslip_calibration_checks.R` for the full check table.\n")
}
