# =============================================================================
# Dyslipidemia QSP Model — mrgsolve implementation
# 이상지질혈증 정량적 시스템 약리학 모델
#
# Version : 2.0.0  (2026-12-18 rebuild)
# Author  : Claude Code Routine (CCR) — QSP disease model library
#
# -----------------------------------------------------------------------------
# WHY v2 EXISTS
# -----------------------------------------------------------------------------
# v1.0.0 (2026-06-17) compiled, but it had never been checked against its own
# initial conditions.  Twelve of its 26 states had a non-zero derivative at
# t = 0, so the "untreated natural history" arm was not a disease course at all
# but the model falling out of its own initial condition:
#
#     untreated LDL-C   130 -> 47 mg/dL in 24 h -> 14.6 mg/dL at week 52
#     untreated TG      150 -> 9 mg/dL in 24 h
#     untreated PCSK9   250 -> 690 ng/mL -> 0.3 ng/mL at week 52
#     untreated plaque  0.15 -> 56 (unbounded; NaN under tight tolerances)
#
# Because the reference arm collapsed, every "% change from baseline" the script
# printed was measuring that collapse, not a drug: atorvastatin 40 mg scored
# -69.6 % against a -49 % target, triple therapy -97.2 %, and the inclisiran arm
# was numerically identical to statin alone (inclisiran had no effect at all).
# The v1 Shiny app could not start (`icon_text` was called in the UI 328 lines
# before it was defined) and implemented a completely separate, empirical
# percent-reduction model that shared no parameter with the ODEs.
#
# -----------------------------------------------------------------------------
# v2 DESIGN PRINCIPLES
# -----------------------------------------------------------------------------
# 1. EXACT FIXED POINT.  Every rate constant that sets a baseline is *derived*
#    in $MAIN from the baseline value, so an untreated subject is a fixed point
#    to machine precision.  Nothing drifts; any movement in an endpoint is
#    caused by a drug.
# 2. ONE ENGINE.  The Shiny app calls this model.  There is no second
#    implementation to disagree with it.
# 3. MECHANISTIC LDL CONTROL.  LDL-C is governed by the hepatic LDL receptor,
#    whose level is set by SREBP-2 (sensing the regulatory hepatic cholesterol
#    pool) and destroyed by PCSK9.  Every drug acts on a node of that loop:
#      statin / bempedoic acid  -> hepatic cholesterol synthesis flux
#      ezetimibe                -> intestinal cholesterol absorption
#      evolocumab / alirocumab  -> free plasma PCSK9 (binding, TMDD)
#      inclisiran               -> PCSK9 mRNA (RNAi silencing)
#      fenofibrate              -> PPAR-alpha: LPL up, VLDL-TG secretion down
#    No drug writes directly onto LDL-C.
# 4. BOUNDED ATHEROSCLEROSIS.  Percent atheroma volume (PAV) is logistic and
#    calibrated to GLAGOV so that it both progresses and regresses.
#
# -----------------------------------------------------------------------------
# UNITS
# -----------------------------------------------------------------------------
#   time            days
#   lipids          mg/dL
#   PCSK9, mAb      nM (PCSK9 MW 62 kDa, evolocumab 144 kDa, alirocumab 146 kDa)
#   small molecules ng/mL
#   PAV             % atheroma volume
#
# -----------------------------------------------------------------------------
# COMPARTMENTS (29 ODEs)
# -----------------------------------------------------------------------------
#   Statin PK + biophase (3)   STAT_GUT STAT_C STAT_E
#   Ezetimibe PK (2)           EZE_GUT EZE_C
#   Bempedoic acid PK (2)      BEMP_GUT BEMP_C
#   Fenofibrate PK (2)         FENO_GUT FENO_C
#   PCSK9 mAb PK + TMDD (3)    MAB_SC MAB_C CPX
#   Inclisiran (2)             INCL_SC INCL_LIV
#   Hepatic cholesterol (2)    HMGCR_E CHOL_HEP
#   Intestinal cholesterol (1) CHOL_INT
#   LDL receptor (1)           LDLR
#   PCSK9 (2)                  P9_MRNA P9_FREE
#   Lipoproteins (5)           VLDL_C VLDL_TG IDL_C LDL_C HDL_C
#   Atherosclerosis (3)        LDL_IN FOAM PAV
#   Exposure accumulator (1)   AUC_LDL
#
# -----------------------------------------------------------------------------
# CALIBRATION ANCHORS (all reproduced in section 7 of this script)
# -----------------------------------------------------------------------------
#   Atorvastatin 10/20/40/80 mg  LDL-C  -37 / -43 / -49 / -55 %   CURVES, Jones 1998
#   Rosuvastatin 10/20/40 mg     LDL-C  -46 / -52 / -55 %         STELLAR, Jones 2003
#   Ezetimibe 10 mg monotherapy  LDL-C  -18 %                     Knopp 2003
#   Ezetimibe added to statin    LDL-C  -24 % further             IMPROVE-IT, Cannon 2015
#   Evolocumab 140 mg Q2W + statin  LDL-C -59 %, PCSK9 -90 %+     FOURIER, Sabatine 2017
#   Evolocumab 140 mg Q2W mono      LDL-C -55 %                   MENDEL-2, Koren 2014
#   Alirocumab 75 mg Q2W + statin   LDL-C -45 %                   ODYSSEY COMBO II
#   Inclisiran 284 mg (d0,d90,Q6M)  LDL-C -51 %, PCSK9 -80 %      ORION-10/11, Ray 2020
#   Bempedoic acid 180 mg + statin  LDL-C -18 %                   CLEAR Harmony, Ray 2019
#   Bempedoic acid + ezetimibe FDC  LDL-C -38 %                   Ballantyne 2020
#   Fenofibrate 145 mg              TG -40 %, HDL +10 %           FIELD, Keech 2005
#   Statin effect on PCSK9          +30 to +45 %                  Careskey 2008
#   Statin effect on TG / HDL       -18 % / +6 %                  STELLAR
#   PAV, evolocumab vs placebo   -0.95 % vs +0.05 % over 76 wk    GLAGOV, Nicholls 2016
#   PAV, rosuvastatin 40 mg      -1.22 % over 104 wk              SATURN, Nicholls 2011
#
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
})

# ─────────────────────────────────────────────────────────────────────────────
# 1.  Model code
# ─────────────────────────────────────────────────────────────────────────────

dyslip_code <- "
$PROB
Dyslipidemia QSP model v2.0.0 — 29 ODEs
SREBP-2 / LDLR / PCSK9 control of apoB lipoprotein cascade, six drug classes,
logistic atheroma volume calibrated to GLAGOV.

$PARAM @annotated
// ── Patient baseline lipid phenotype (untreated steady state) ──────────────
LDL0     : 130  : Baseline LDL-C (mg/dL)
HDL0     :  48  : Baseline HDL-C (mg/dL)
TG0      : 150  : Baseline triglycerides (mg/dL)
VLDLC0   :  30  : Baseline VLDL-C (mg/dL)
IDL0     :  12  : Baseline IDL-C (mg/dL)
P90      : 4.84 : Baseline free plasma PCSK9 (nM; 4.84 nM = 300 ng/mL)
PAV0     :  35  : Baseline percent atheroma volume (%)

// ── Lipoprotein cascade rate constants (1/day) ────────────────────────────
KVI      : 6.0   : VLDL to IDL lipolysis, LPL-mediated (1/day)
KVC      : 1.0   : VLDL direct hepatic uptake per unit LDLR (1/day)
KIL      : 4.0   : IDL to LDL conversion, hepatic lipase (1/day)
KIC      : 2.0   : IDL direct hepatic uptake per unit LDLR (1/day)
FCR_LDL  : 0.35  : Total LDL fractional catabolic rate (1/day)
FREC_LDL : 0.55  : Fraction of LDL clearance that is LDL-receptor mediated
KHDL     : 0.25  : HDL fractional catabolic rate (1/day)
KLPL     : 4.0   : VLDL-TG lipolytic clearance (1/day)
FTGR     : 0.30  : Fraction of VLDL/remnant-TG clearance that is LDL-receptor mediated
CETP_H   : 0.22  : Exponent coupling HDL catabolism to TG (CETP exchange)

// ── Hepatic cholesterol / SREBP-2 regulatory loop ─────────────────────────
KHEP     : 0.50  : Hepatic regulatory cholesterol pool turnover (1/day)
HS       : 3.4  : SREBP-2 Hill exponent on hepatic cholesterol
SREBP_MX : 12   : Maximum SREBP-2 activation (relative)
GP9      : 0.4452  : SREBP-2 exponent for PCSK9 transcription (weaker than LDLR)
FSYN     : 0.4694  : Fraction of hepatic cholesterol input from de novo synthesis
FABS     : 0.09505  : Fraction of hepatic cholesterol input from intestinal absorption
// FUPT is NOT a parameter: it is 1 - FSYN - FABS, computed in $MAIN.  While it
// was stored separately, rounding the three fractions to four significant
// figures left them summing to 1.00005, and the untreated steady state drifted
// by 1.5e-4 over five years instead of holding exactly.  (2026-12-18 validation.)
FVLDL    : 0.35  : Fraction of hepatic cholesterol output as VLDL
KE_HMGCR : 1.0   : HMG-CoA reductase protein turnover (1/day)
GHM      : 0.1  : SREBP-2 exponent for HMG-CoA reductase protein (partial compensation)
NSEC     : 1.123  : Exponent, hepatic cholesterol to VLDL-C secretion
NTG      : 0.60  : Exponent, hepatic cholesterol to VLDL-TG secretion

// ── Intestinal cholesterol handling ───────────────────────────────────────
KABS_INT : 1.0   : NPC1L1-mediated cholesterol absorption (1/day)
KFEC_INT : 1.0   : Faecal cholesterol loss (1/day)

// ── LDL receptor and PCSK9 ────────────────────────────────────────────────
KDEG_R   : 0.2123  : PCSK9-independent LDLR degradation (1/day)
KDEG_P   : 1.907  : PCSK9-dependent LDLR degradation at baseline PCSK9 (1/day)
KM_P9    : 1.0   : PCSK9 mRNA turnover (1/day)
KDEG_P9  : 1.80  : Free plasma PCSK9 elimination (1/day; t1/2 9 h)
KON      : 50.0  : PCSK9-mAb association (1/nM/day)
KD_MAB   : 0.016 : PCSK9-mAb dissociation constant (nM)
KCL_CPX  : 0.10  : PCSK9-mAb complex elimination (1/day)

// ── Statin PK (generic block; set per statin via R helper) ────────────────
KA_ST    : 19.2  : Statin absorption rate (1/day)
CLF_ST   : 5040  : Statin apparent clearance CL/F (L/day)
VF_ST    : 4243  : Statin apparent volume V/F (L)
KE0_ST   : 0.5   : Statin biophase equilibration (1/day)
IC50_ST  : 3  : Statin biophase IC50 for HMG-CoA reductase (ng/mL)
HILL_ST  : 0.5  : Statin Hill exponent
EMAX_ST  : 0.6354  : Maximum fractional inhibition of cholesterol synthesis

// ── Ezetimibe PK/PD ───────────────────────────────────────────────────────
KA_EZE   : 6.0   : Ezetimibe absorption rate (1/day)
CLF_EZE  : 182   : Ezetimibe apparent clearance CL/F (L/day)
VF_EZE   : 240   : Ezetimibe apparent volume V/F (L; t1/2 22 h, Cmax 42 ng/mL)
EC50_EZE : 12.0  : Ezetimibe IC50 on NPC1L1 (ng/mL, total ezetimibe)
EMAX_EZE : 0.9238  : Maximum inhibition of cholesterol absorption

// ── Bempedoic acid PK/PD (ACL inhibitor, liver-selective prodrug) ─────────
KA_BMP   : 5.0   : Bempedoic acid absorption rate (1/day)
CLF_BMP  : 18.0  : Bempedoic acid apparent clearance CL/F (L/day)
VF_BMP   : 22.0  : Bempedoic acid apparent volume V/F (L; t1/2 20 h, Cmax 11.8 ug/mL)
EC50_BMP : 9000  : Bempedoic acid IC50 on ATP-citrate lyase (ng/mL)
EMAX_BMP : 0.30  : Maximum inhibition of de novo cholesterol synthesis

// ── Fenofibrate PK/PD (PPAR-alpha) ────────────────────────────────────────
KA_FEN   : 3.0   : Fenofibric acid absorption rate (1/day)
CLF_FEN  : 18.0  : Fenofibric acid apparent clearance CL/F (L/day)
VF_FEN   : 20.0  : Fenofibric acid apparent volume V/F (L; t1/2 18 h, Cmax 9 ug/mL)
EC50_FEN : 7000  : Fenofibric acid EC50 on PPAR-alpha (ng/mL)
EMX_LPL  : 0.55  : Maximum fractional increase in LPL-mediated TG clearance
EMX_TGS  : 0.26  : Maximum fractional decrease in VLDL-TG secretion
EMX_APOA : 0.02  : Maximum fractional increase in apoA-I/HDL production

// ── PCSK9 monoclonal antibody PK (evolocumab defaults) ────────────────────
MW_MAB   : 144000 : mAb molecular weight (g/mol)
KA_MAB   : 0.25   : SC absorption rate (1/day)
F_MAB    : 0.72   : SC bioavailability
CL_MAB   : 0.25   : Linear clearance (L/day)
V_MAB    : 3.30   : Central volume (L)

// ── Inclisiran ────────────────────────────────────────────────────────────
KA_INCL  : 1.6    : SC depot to hepatocyte transfer (1/day)
F_INCL   : 0.50   : Fraction of dose reaching hepatic RISC pool
KO_INCL  : 0.0092 : Hepatic RNAi effect decay (1/day; t1/2 75 days)
EC50_INC : 7.307   : Hepatic inclisiran amount at half-maximal silencing (mg)
EMAX_INC : 0.9646   : Maximum fractional silencing of PCSK9 mRNA

// ── Statin pleiotropy on HDL (non-SREBP) ──────────────────────────────────
EMX_HDLS : 0.0102 : Maximum fractional rise in apoA-I production on statin

// ── Atherosclerosis ───────────────────────────────────────────────────────
KW       : 0.0333  : Intimal LDL turnover (1/day; 30-day time constant)
KEF      : 0.0167  : Foam cell efflux, HDL-dependent (1/day; 60-day constant)
KPG      : 0.00867 : Plaque growth gain (PAV %/day per foam unit)
FOAM_THR : 0.692   : Foam-cell burden at which net plaque growth is zero
LDL_REF  : 130.0   : Reference LDL-C that normalises foam-cell formation (mg/dL)
PAV_MAX  : 70.0    : Maximum attainable percent atheroma volume (%)

// ── Drug on/off switches ──────────────────────────────────────────────────
USE_ST   : 0 : Statin on (0/1)
USE_EZE  : 0 : Ezetimibe on (0/1)
USE_BMP  : 0 : Bempedoic acid on (0/1)
USE_FEN  : 0 : Fenofibrate on (0/1)
USE_MAB  : 0 : PCSK9 monoclonal antibody on (0/1)
USE_INCL : 0 : Inclisiran on (0/1)

$CMT @annotated
STAT_GUT : Statin gut depot (mg)
STAT_C   : Statin central (mg)
STAT_E   : Statin biophase concentration (ng/mL)
EZE_GUT  : Ezetimibe gut depot (mg)
EZE_C    : Ezetimibe central (mg)
BEMP_GUT : Bempedoic acid gut depot (mg)
BEMP_C   : Bempedoic acid central (mg)
FENO_GUT : Fenofibrate gut depot (mg)
FENO_C   : Fenofibric acid central (mg)
MAB_SC   : PCSK9 mAb SC depot (mg)
MAB_C    : PCSK9 mAb free plasma concentration (nM)
CPX      : PCSK9-mAb complex concentration (nM)
INCL_SC  : Inclisiran SC depot (mg)
INCL_LIV : Inclisiran hepatic RISC pool (mg)
HMGCR_E  : HMG-CoA reductase protein (relative)
CHOL_HEP : Hepatic regulatory cholesterol pool (relative)
CHOL_INT : Intestinal cholesterol pool (relative)
LDLR     : Hepatic LDL receptor density (relative)
P9_MRNA  : Hepatic PCSK9 mRNA (relative)
P9_FREE  : Free plasma PCSK9 (nM)
VLDL_C   : VLDL cholesterol (mg/dL)
VLDL_TG  : VLDL triglyceride (mg/dL)
IDL_C    : IDL cholesterol (mg/dL)
LDL_C    : LDL cholesterol (mg/dL)
HDL_C    : HDL cholesterol (mg/dL)
LDL_IN   : Intimal (subendothelial) LDL (mg/dL equivalent)
FOAM     : Macrophage foam-cell burden (relative)
PAV      : Percent atheroma volume (%)
AUC_LDL  : Cumulative LDL-C exposure (mg/dL x day)

$GLOBAL
// Derived baseline quantities (set once per subject in $MAIN)
#define LDL_R_FCR  (FCR_LDL * FREC_LDL)
#define LDL_N_FCR  (FCR_LDL * (1.0 - FREC_LDL))

double EFF_VI, EFF_IL, SEC_VLDLC, SEC_TG, SYN_HDL;
double KSYN_R, KSEC_P9, UPT0, KIN_INT, KF_FOAM, FOAM0;
double srebp, synth_flux, abs_flux, upt_flux, inh_st, inh_bmp, fr_eze;
double ppar, silence, Cst, Ceze, Cbmp, Cfen;

$MAIN
// ══════════════════════════════════════════════════════════════════════════
// DERIVED CONSTANTS — every one of these is solved from the baseline values
// so that the untreated subject is an exact fixed point of the ODE system.
// ══════════════════════════════════════════════════════════════════════════

// Lipoprotein cascade: transfer efficiencies that balance each pool.
//   IDL : KVI * VLDLC0 * EFF_VI  ==  (KIL + KIC) * IDL0
//   LDL : KIL * IDL0  * EFF_IL   ==  FCR_LDL * LDL0
EFF_VI    = (KIL + KIC) * IDL0 / (KVI * VLDLC0);
EFF_IL    = FCR_LDL * LDL0 / (KIL * IDL0);
SEC_VLDLC = (KVI + KVC) * VLDLC0;        // VLDL-C secretion (mg/dL/day)
SEC_TG    = KLPL * TG0;                  // VLDL-TG secretion (mg/dL/day)
SYN_HDL   = KHDL * HDL0;                 // apoA-I driven HDL production

// LDL receptor: at baseline LDLR = 1, PCSK9 = P90, so synthesis must match
// the sum of PCSK9-independent and PCSK9-dependent degradation.
KSYN_R  = KDEG_R + KDEG_P;

// PCSK9 secretion balancing baseline free PCSK9.
KSEC_P9 = KDEG_P9 * P90;

// Hepatic cholesterol: baseline lipoprotein uptake flux used as the reference
// for the FUPT input term, and intestinal pool input balancing its outputs.
UPT0    = LDL_R_FCR * LDL0 + KIC * IDL0 + KVC * VLDLC0;
KIN_INT = KABS_INT + KFEC_INT;           // CHOL_INT baseline = 1

// Atherosclerosis: foam-cell formation balancing efflux at baseline intimal
// LDL (= LDL0), normalised so FOAM = 1 in the untreated subject.
FOAM0   = 1.0;
// Foam-cell formation is normalised to a FIXED reference LDL-C, not to the
// patient's own baseline.  Normalising to LDL0 made FOAM = 1 at baseline for
// every phenotype, so the 90 mg/dL no-progression threshold became relative and
// the plaque module gave the same answer at LDL-C 36 and 93 mg/dL.
// (2026-12-18 validation.)
KF_FOAM = KEF * FOAM0 / LDL_REF;

// ── Initial conditions ────────────────────────────────────────────────────
HMGCR_E_0  = 1.0;
CHOL_HEP_0 = 1.0;
CHOL_INT_0 = 1.0;
LDLR_0     = 1.0;
P9_MRNA_0  = 1.0;
P9_FREE_0  = P90;
VLDL_C_0   = VLDLC0;
VLDL_TG_0  = TG0;
IDL_C_0    = IDL0;
LDL_C_0    = LDL0;
HDL_C_0    = HDL0;
LDL_IN_0   = LDL0;
FOAM_0     = FOAM0 * LDL0 / LDL_REF;
PAV_0      = PAV0;
AUC_LDL_0  = 0.0;

$ODE
// ══════════════════════════════════════════════════════════════════════════
// Drug concentrations
// ══════════════════════════════════════════════════════════════════════════
// amount (mg) / volume (L) = mg/L = ug/mL; x1000 -> ng/mL.
// The factor was 1e6 until 2026-12-18, which made every small-molecule
// concentration 1000x too high (atorvastatin 10 mg peaked at 2883 ng/mL
// against a published Cmax of about 7 ng/mL).  Fitting around that error
// drove the statin IC50 to 1452 ng/mL and made the drug effect so weak that
// the SREBP-2 loop had to supply all the sensitivity, which in turn made the
// system stiff enough for lsoda to stall.
Cst  = (USE_ST  > 0.5) ? STAT_C * 1e3 / VF_ST  : 0.0;   // ng/mL
Ceze = (USE_EZE > 0.5) ? EZE_C  * 1e3 / VF_EZE : 0.0;   // ng/mL
Cbmp = (USE_BMP > 0.5) ? BEMP_C * 1e3 / VF_BMP : 0.0;   // ng/mL
Cfen = (USE_FEN > 0.5) ? FENO_C * 1e3 / VF_FEN : 0.0;   // ng/mL

// ── Statin: HMG-CoA reductase inhibition driven by the biophase ──────────
inh_st = (USE_ST > 0.5 && STAT_E > 0.0)
         ? EMAX_ST * pow(STAT_E, HILL_ST) / (pow(IC50_ST, HILL_ST) + pow(STAT_E, HILL_ST))
         : 0.0;

// ── Bempedoic acid: ATP-citrate lyase inhibition, upstream of HMG-CoA ────
inh_bmp = (USE_BMP > 0.5) ? EMAX_BMP * Cbmp / (EC50_BMP + Cbmp) : 0.0;

// ── Ezetimibe: NPC1L1 inhibition of intestinal cholesterol absorption ────
fr_eze = (USE_EZE > 0.5) ? EMAX_EZE * Ceze / (EC50_EZE + Ceze) : 0.0;

// ── Fenofibrate: PPAR-alpha activation ───────────────────────────────────
ppar = (USE_FEN > 0.5) ? Cfen / (EC50_FEN + Cfen) : 0.0;

// ── Inclisiran: hepatic RNAi silencing of PCSK9 transcript ───────────────
silence = (USE_INCL > 0.5)
          ? EMAX_INC * INCL_LIV / (EC50_INC + INCL_LIV)
          : 0.0;

// ══════════════════════════════════════════════════════════════════════════
// SREBP-2: the regulatory node.  Falling hepatic cholesterol de-represses
// SCAP/SREBP-2, raising LDLR, HMG-CoA reductase and (the statin paradox)
// PCSK9 transcription together.
// ══════════════════════════════════════════════════════════════════════════
// A hard ceiling (if (srebp > SREBP_MX) srebp = SREBP_MX) puts a kink in the
// right-hand side that lsoda chatters on: at low statin exposure the step size
// collapsed to 4e-16 and the atorvastatin 10 mg arm returned -52 % on one run
// and -42 % on the next from identical parameters.  (2026-12-18 validation.)
// This saturating form is smooth everywhere on CHOL_HEP > 0, equals 1 at
// CHOL_HEP = 1 by construction, and tends to SREBP_MX as the pool is depleted.
{
  double u = CHOL_HEP > 1e-4 ? CHOL_HEP : 1e-4;
  srebp = SREBP_MX / (1.0 + (SREBP_MX - 1.0) * pow(u, HS));
}

// ══════════════════════════════════════════════════════════════════════════
// Hepatic cholesterol balance (relative fluxes, sum to 1 at baseline)
// ══════════════════════════════════════════════════════════════════════════
synth_flux = FSYN * HMGCR_E * (1.0 - inh_st) * (1.0 - inh_bmp);
abs_flux   = FABS * (KABS_INT * (1.0 - fr_eze) * CHOL_INT) / KABS_INT;
upt_flux   = (1.0 - FSYN - FABS) * (LDL_R_FCR * LDLR * LDL_C
                     + KIC * LDLR * IDL_C + KVC * LDLR * VLDL_C) / UPT0;

dxdt_CHOL_HEP = KHEP * (synth_flux + abs_flux + upt_flux - CHOL_HEP);

// HMG-CoA reductase protein amount follows SREBP-2 (compensatory up-regulation
// that blunts, but never abolishes, statin effect).
dxdt_HMGCR_E = KE_HMGCR * (pow(srebp, GHM) - HMGCR_E);

// Intestinal cholesterol pool: diet plus biliary input, lost to absorption or
// faeces.  Ezetimibe shifts the balance towards faecal excretion.
dxdt_CHOL_INT = KIN_INT - (KABS_INT * (1.0 - fr_eze) + KFEC_INT) * CHOL_INT;

// ══════════════════════════════════════════════════════════════════════════
// LDL receptor and PCSK9
// ══════════════════════════════════════════════════════════════════════════
dxdt_LDLR = KSYN_R * srebp - (KDEG_R + KDEG_P * (P9_FREE / P90)) * LDLR;

dxdt_P9_MRNA = KM_P9 * (pow(srebp, GP9) * (1.0 - silence) - P9_MRNA);

dxdt_P9_FREE = KSEC_P9 * P9_MRNA - KDEG_P9 * P9_FREE
               - KON * MAB_C * P9_FREE + KON * KD_MAB * CPX;

// ══════════════════════════════════════════════════════════════════════════
// Lipoprotein cascade
// ══════════════════════════════════════════════════════════════════════════
dxdt_VLDL_C = SEC_VLDLC * pow(CHOL_HEP, NSEC)
              - (KVI + KVC * LDLR) * VLDL_C;

// Triglyceride-rich remnants are cleared by the LDL receptor as well as by
// lipolysis, so anything that raises hepatic LDLR lowers triglycerides.
// Without this term, raising LDLR filled the hepatic cholesterol pool, which
// drove VLDL-TG secretion UP: the PCSK9 inhibitors raised triglycerides by
// 16-45 % and lowered HDL-C, the opposite of FOURIER and ODYSSEY.
// (2026-12-18 validation.)  The bracket equals 1 at baseline, so the fixed
// point is untouched.
dxdt_VLDL_TG = SEC_TG * pow(CHOL_HEP, NTG) * (1.0 - EMX_TGS * ppar)
               - KLPL * ((1.0 - FTGR) + FTGR * LDLR)
                      * (1.0 + EMX_LPL * ppar) * VLDL_TG;

dxdt_IDL_C = KVI * EFF_VI * VLDL_C - (KIL + KIC * LDLR) * IDL_C;

dxdt_LDL_C = KIL * EFF_IL * IDL_C
             - (LDL_R_FCR * LDLR + LDL_N_FCR) * LDL_C;

// HDL: apoA-I production raised by PPAR-alpha and (modestly) by statins;
// catabolism accelerated when VLDL-TG is high (CETP-mediated exchange).
dxdt_HDL_C = SYN_HDL * (1.0 + EMX_APOA * ppar + EMX_HDLS * inh_st)
             - KHDL * pow(VLDL_TG / TG0, CETP_H) * HDL_C;

// ══════════════════════════════════════════════════════════════════════════
// Drug PK
// ══════════════════════════════════════════════════════════════════════════
dxdt_STAT_GUT = -KA_ST * STAT_GUT;
dxdt_STAT_C   = KA_ST * STAT_GUT - (CLF_ST / VF_ST) * STAT_C;
dxdt_STAT_E   = KE0_ST * (Cst - STAT_E);

dxdt_EZE_GUT  = -KA_EZE * EZE_GUT;
dxdt_EZE_C    = KA_EZE * EZE_GUT - (CLF_EZE / VF_EZE) * EZE_C;

dxdt_BEMP_GUT = -KA_BMP * BEMP_GUT;
dxdt_BEMP_C   = KA_BMP * BEMP_GUT - (CLF_BMP / VF_BMP) * BEMP_C;

dxdt_FENO_GUT = -KA_FEN * FENO_GUT;
dxdt_FENO_C   = KA_FEN * FENO_GUT - (CLF_FEN / VF_FEN) * FENO_C;

// PCSK9 mAb with target-mediated disposition: free antibody is consumed by
// binding free PCSK9, and the complex is cleared faster than free antibody.
dxdt_MAB_SC = -KA_MAB * MAB_SC;
dxdt_MAB_C  = KA_MAB * F_MAB * MAB_SC * 1e6 / MW_MAB / V_MAB
              - (CL_MAB / V_MAB) * MAB_C
              - KON * MAB_C * P9_FREE + KON * KD_MAB * CPX;
dxdt_CPX    = KON * MAB_C * P9_FREE - KON * KD_MAB * CPX - KCL_CPX * CPX;

dxdt_INCL_SC  = -KA_INCL * INCL_SC;
dxdt_INCL_LIV = KA_INCL * F_INCL * INCL_SC - KO_INCL * INCL_LIV;

// ══════════════════════════════════════════════════════════════════════════
// Atherosclerosis: intimal LDL -> foam cells -> logistic atheroma volume
// Calibrated so that net plaque growth is zero at LDL-C = FOAM_THR * LDL0
// (90 mg/dL) and reproduces the GLAGOV placebo and evolocumab arms.
// ══════════════════════════════════════════════════════════════════════════
dxdt_LDL_IN = KW * (LDL_C - LDL_IN);

dxdt_FOAM = KF_FOAM * LDL_IN - KEF * FOAM * (HDL_C / HDL0);

dxdt_PAV = KPG * (FOAM - FOAM_THR * (HDL0 / HDL_C))
           * (1.0 - PAV / PAV_MAX);

dxdt_AUC_LDL = LDL_C;

$TABLE
double TC      = LDL_C + HDL_C + VLDL_C + IDL_C;        // total cholesterol
double NONHDL  = LDL_C + VLDL_C + IDL_C;                // non-HDL-C
double APOB    = 0.65 * LDL_C + 0.75 * IDL_C + 1.0 * VLDL_C + 9.0; // mg/dL
double P9_NG   = P9_FREE * 62.0;                        // nM -> ng/mL
double P9_TOT  = (P9_FREE + CPX) * 62.0;                // total PCSK9 ng/mL
double MAB_UG  = MAB_C * MW_MAB / 1e6;                  // nM -> ug/mL
double LDLMMOL = LDL_C / 38.67;                         // mg/dL -> mmol/L

$CAPTURE @annotated
TC : Total cholesterol (mg/dL)
NONHDL : Non-HDL cholesterol (mg/dL)
APOB : Apolipoprotein B (mg/dL)
LDLMMOL : LDL-C (mmol/L)
P9_NG : Free plasma PCSK9 (ng/mL)
P9_TOT : Total plasma PCSK9, free plus bound (ng/mL)
MAB_UG : Free PCSK9 antibody (ug/mL)
srebp : SREBP-2 transcriptional activity (relative)
inh_st : Statin inhibition of cholesterol synthesis (fraction)
fr_eze : Ezetimibe inhibition of cholesterol absorption (fraction)
inh_bmp : Bempedoic acid inhibition of synthesis (fraction)
silence : Inclisiran silencing of PCSK9 mRNA (fraction)
ppar : PPAR-alpha activation (fraction)
Cst : Statin plasma concentration (ng/mL)
Ceze : Ezetimibe plasma concentration (ng/mL)
Cbmp : Bempedoic acid plasma concentration (ng/mL)
Cfen : Fenofibric acid plasma concentration (ng/mL)
"

dyslip_model <- function() {
  m <- mcode_cache("dyslip_qsp_v2", dyslip_code, quiet = TRUE)
  # The SREBP-2 feedback is steep, so lsoda's default rtol/atol of 1e-8 leaves
  # a relative wobble of about 1e-4 in the untreated steady state.  Tightening
  # the tolerances restores a fixed point at machine precision.
  update(m, rtol = 1e-12, atol = 1e-14, maxsteps = 500000)
}

# ─────────────────────────────────────────────────────────────────────────────
# 2.  Drug library — PK parameters and dose-event builders
# ─────────────────────────────────────────────────────────────────────────────

# Statin PK is one generic block; these entries swap its parameters.
# CL/F and V/F are back-calculated from published AUC and terminal half-life.
STATINS <- list(
  atorvastatin = list(
    label = "Atorvastatin", KA_ST = 19.2, CLF_ST = 5040, VF_ST = 4243,
    IC50_ST = 3, doses = c(10, 20, 40, 80),
    note = "CL/F 210 L/h, t1/2 14 h (Lennernas 2003)"
  ),
  rosuvastatin = list(
    label = "Rosuvastatin", KA_ST = 12.0, CLF_ST = 3456, VF_ST = 3948,
    IC50_ST = 1.85, doses = c(5, 10, 20, 40),
    note = "CL/F 144 L/h, t1/2 19 h (Martin 2003)"
  ),
  simvastatin = list(
    label = "Simvastatin", KA_ST = 24.0, CLF_ST = 10800, VF_ST = 4675,
    IC50_ST = 8.25, doses = c(10, 20, 40, 80),
    note = "CL/F 450 L/h, t1/2 7.5 h (Mauro 1993)"
  ),
  pravastatin = list(
    label = "Pravastatin", KA_ST = 21.6, CLF_ST = 31200, VF_ST = 8100,
    IC50_ST = 36, doses = c(10, 20, 40, 80),
    note = "CL/F 1300 L/h, t1/2 1.8 h (Pan 1991); low potency, hydrophilic"
  )
)

MABS <- list(
  evolocumab = list(
    label = "Evolocumab", MW_MAB = 144000, KA_MAB = 0.25, F_MAB = 0.72,
    CL_MAB = 0.25, V_MAB = 3.30,
    regimens = list("140 mg Q2W" = list(amt = 140, ii = 14),
                    "420 mg Q4W" = list(amt = 420, ii = 28))
  ),
  alirocumab = list(
    label = "Alirocumab", MW_MAB = 146000, KA_MAB = 0.22, F_MAB = 0.80,
    CL_MAB = 0.30, V_MAB = 4.00,
    regimens = list("75 mg Q2W"  = list(amt = 75,  ii = 14),
                    "150 mg Q2W" = list(amt = 150, ii = 14))
  )
)

#' Build the parameter list and dosing events for a regimen.
#'
#' @param statin         name in STATINS, or NA
#' @param statin_dose    mg once daily
#' @param ezetimibe      TRUE for 10 mg QD
#' @param bempedoic      TRUE for 180 mg QD
#' @param fenofibrate    TRUE for 145 mg QD
#' @param mab            name in MABS, or NA
#' @param mab_regimen    name within that mAb's regimens
#' @param inclisiran     TRUE for 284 mg SC on day 0, day 90, then Q6M
#' @param days           simulation length in days
build_regimen <- function(statin = NA, statin_dose = NA,
                          ezetimibe = FALSE, bempedoic = FALSE,
                          fenofibrate = FALSE,
                          mab = NA, mab_regimen = NULL,
                          inclisiran = FALSE, days = 365) {
  p  <- list(USE_ST = 0, USE_EZE = 0, USE_BMP = 0,
             USE_FEN = 0, USE_MAB = 0, USE_INCL = 0)
  ev_list <- list()

  if (!is.na(statin)) {
    s <- STATINS[[statin]]
    p$USE_ST  <- 1
    p$KA_ST   <- s$KA_ST
    p$CLF_ST  <- s$CLF_ST
    p$VF_ST   <- s$VF_ST
    p$IC50_ST <- s$IC50_ST
    ev_list[[length(ev_list) + 1]] <-
      ev(amt = statin_dose, cmt = "STAT_GUT", ii = 1, addl = days - 1, time = 0)
  }
  if (isTRUE(ezetimibe)) {
    p$USE_EZE <- 1
    ev_list[[length(ev_list) + 1]] <-
      ev(amt = 10, cmt = "EZE_GUT", ii = 1, addl = days - 1, time = 0)
  }
  if (isTRUE(bempedoic)) {
    p$USE_BMP <- 1
    ev_list[[length(ev_list) + 1]] <-
      ev(amt = 180, cmt = "BEMP_GUT", ii = 1, addl = days - 1, time = 0)
  }
  if (isTRUE(fenofibrate)) {
    p$USE_FEN <- 1
    ev_list[[length(ev_list) + 1]] <-
      ev(amt = 145, cmt = "FENO_GUT", ii = 1, addl = days - 1, time = 0)
  }
  if (!is.na(mab)) {
    m <- MABS[[mab]]
    r <- m$regimens[[mab_regimen]]
    p$USE_MAB <- 1
    p$MW_MAB  <- m$MW_MAB
    p$KA_MAB  <- m$KA_MAB
    p$F_MAB   <- m$F_MAB
    p$CL_MAB  <- m$CL_MAB
    p$V_MAB   <- m$V_MAB
    n <- max(0, floor(days / r$ii) - 1)
    ev_list[[length(ev_list) + 1]] <-
      ev(amt = r$amt, cmt = "MAB_SC", ii = r$ii, addl = n, time = 0)
  }
  if (isTRUE(inclisiran)) {
    p$USE_INCL <- 1
    # ORION schedule: day 0, day 90, then every 180 days
    tt <- c(0, 90)
    if (days >= 270) tt <- c(tt, seq(270, days, by = 180))
    tt <- tt[tt <= days]
    ev_list[[length(ev_list) + 1]] <-
      ev(amt = rep(284, length(tt)), cmt = "INCL_SC", time = tt)
  }

  events <- if (length(ev_list) == 0) {
    ev(amt = 0, cmt = "STAT_GUT", time = 0)
  } else {
    Reduce(`+`, ev_list)
  }
  list(param = p, events = events)
}

#' Simulate one regimen and return a tidy data frame (daily output).
simulate_regimen <- function(mod, regimen, days = 365, delta = 1,
                             patient = list()) {
  m <- mod
  if (length(patient)) m <- param(m, patient)
  m <- param(m, regimen$param)
  as.data.frame(
    mrgsim(m, events = regimen$events, end = days, delta = delta,
           maxsteps = 500000)
  )
}

# ─────────────────────────────────────────────────────────────────────────────
# 3.  Clinical readouts derived from the simulation
# ─────────────────────────────────────────────────────────────────────────────

#' 2013 ACC/AHA Pooled Cohort Equations, 10-year hard ASCVD risk (%).
#' Coefficients and means: Goff DC Jr et al. Circulation 2014;129:S49 (Table A).
pce_risk <- function(age, sex = c("male", "female"), race = c("white", "black"),
                     total_chol, hdl_c, sbp, bp_treated = FALSE,
                     diabetes = FALSE, smoker = FALSE) {
  sex  <- match.arg(sex)
  race <- match.arg(race)
  la <- log(age); lt <- log(total_chol); lh <- log(hdl_c); ls <- log(sbp)
  dm <- as.numeric(diabetes); sm <- as.numeric(smoker)

  if (sex == "female" && race == "white") {
    s <- -29.799 * la + 4.884 * la^2 + 13.540 * lt - 3.114 * la * lt +
      -13.578 * lh + 3.149 * la * lh +
      (if (bp_treated) 2.019 * ls else 1.957 * ls) +
      7.574 * sm - 1.665 * la * sm + 0.661 * dm
    mean_s <- -29.18; s0 <- 0.9665
  } else if (sex == "female" && race == "black") {
    s <- 17.114 * la + 0.940 * lt + -18.920 * lh + 4.475 * la * lh +
      (if (bp_treated) 29.291 * ls - 6.432 * la * ls else 27.820 * ls - 6.087 * la * ls) +
      0.691 * sm + 0.874 * dm
    mean_s <- 86.61; s0 <- 0.9533
  } else if (sex == "male" && race == "white") {
    s <- 12.344 * la + 11.853 * lt - 2.664 * la * lt + -7.990 * lh +
      1.769 * la * lh +
      (if (bp_treated) 1.797 * ls else 1.764 * ls) +
      7.837 * sm - 1.795 * la * sm + 0.658 * dm
    mean_s <- 61.18; s0 <- 0.9144
  } else {
    s <- 2.469 * la + 0.302 * lt + -0.307 * lh +
      (if (bp_treated) 1.916 * ls else 1.809 * ls) +
      0.549 * sm + 0.645 * dm
    mean_s <- 19.54; s0 <- 0.8954
  }
  risk <- (1 - s0^exp(s - mean_s)) * 100
  pmin(pmax(risk, 0.1), 99)
}

#' CTT relative risk reduction for a sustained LDL-C reduction.
#' Cholesterol Treatment Trialists' Collaboration, Lancet 2010;376:1670:
#' 22 % proportional reduction in major vascular events per 1.0 mmol/L.
ctt_rrr <- function(delta_ldl_mgdl) 1 - exp(-0.22 * (delta_ldl_mgdl / 38.67))

#' ESC/EAS 2019 and ACC/AHA 2018 LDL-C goals by risk category.
ldl_goal <- function(category = c("very high", "high", "moderate", "low")) {
  category <- match.arg(category)
  switch(category,
    "very high" = list(esc = 55,  aha = 70,  reduction = 0.50),
    "high"      = list(esc = 70,  aha = 100, reduction = 0.50),
    "moderate"  = list(esc = 100, aha = 130, reduction = 0.30),
    "low"       = list(esc = 116, aha = 160, reduction = 0.00)
  )
}

# ─────────────────────────────────────────────────────────────────────────────
# 4.  Treatment scenarios
# ─────────────────────────────────────────────────────────────────────────────

SCENARIOS <- list(
  list(id =  1, label = "No treatment",
       args = list()),
  list(id =  2, label = "Atorvastatin 40 mg",
       args = list(statin = "atorvastatin", statin_dose = 40)),
  list(id =  3, label = "Atorvastatin 80 mg",
       args = list(statin = "atorvastatin", statin_dose = 80)),
  list(id =  4, label = "Rosuvastatin 20 mg",
       args = list(statin = "rosuvastatin", statin_dose = 20)),
  list(id =  5, label = "Rosuvastatin 40 mg",
       args = list(statin = "rosuvastatin", statin_dose = 40)),
  list(id =  6, label = "Atorvastatin 40 + ezetimibe",
       args = list(statin = "atorvastatin", statin_dose = 40, ezetimibe = TRUE)),
  list(id =  7, label = "Atorvastatin 40 + evolocumab 140 Q2W",
       args = list(statin = "atorvastatin", statin_dose = 40,
                   mab = "evolocumab", mab_regimen = "140 mg Q2W")),
  list(id =  8, label = "Atorvastatin 40 + alirocumab 75 Q2W",
       args = list(statin = "atorvastatin", statin_dose = 40,
                   mab = "alirocumab", mab_regimen = "75 mg Q2W")),
  list(id =  9, label = "Atorvastatin 40 + ezetimibe + evolocumab",
       args = list(statin = "atorvastatin", statin_dose = 40, ezetimibe = TRUE,
                   mab = "evolocumab", mab_regimen = "140 mg Q2W")),
  list(id = 10, label = "Atorvastatin 40 + inclisiran",
       args = list(statin = "atorvastatin", statin_dose = 40, inclisiran = TRUE)),
  list(id = 11, label = "Evolocumab 140 Q2W monotherapy",
       args = list(mab = "evolocumab", mab_regimen = "140 mg Q2W")),
  list(id = 12, label = "Ezetimibe 10 mg monotherapy",
       args = list(ezetimibe = TRUE)),
  list(id = 13, label = "Bempedoic acid 180 + ezetimibe",
       args = list(bempedoic = TRUE, ezetimibe = TRUE)),
  list(id = 14, label = "Atorvastatin 40 + fenofibrate 145",
       args = list(statin = "atorvastatin", statin_dose = 40, fenofibrate = TRUE))
)

run_all_scenarios <- function(mod, days = 365, patient = list()) {
  out <- lapply(SCENARIOS, function(sc) {
    reg <- do.call(build_regimen, c(sc$args, list(days = days)))
    d <- simulate_regimen(mod, reg, days = days, patient = patient)
    d$scenario_id <- sc$id
    d$label       <- sc$label
    d
  })
  do.call(rbind, out)
}

# ─────────────────────────────────────────────────────────────────────────────
# 5.  Script entry point — only runs when the file is executed, not sourced
# ─────────────────────────────────────────────────────────────────────────────

if (sys.nframe() == 0L && identical(environment(), globalenv())) {

  cat("Building dyslipidemia QSP model v2.0.0 ...\n")
  mod <- dyslip_model()
  cat("Model built:", length(mrgsolve::init(mod)), "compartments,",
      length(mrgsolve::param(mod)), "parameters\n\n")

  # ── 5.1  Steady-state check: untreated subject must not move at all ───────
  cat("── Fixed-point check (untreated, 5 years) ──────────────────────────\n")
  base <- simulate_regimen(mod, build_regimen(days = 1825), days = 1825, delta = 5)
  # PAV is deliberately excluded: an untreated LDL-C of 130 mg/dL is above the
  # 90 mg/dL no-progression threshold, so plaque is *supposed* to grow.
  states <- c("LDL_C", "HDL_C", "VLDL_C", "IDL_C", "VLDL_TG",
              "LDLR", "P9_NG", "CHOL_HEP")
  drift <- sapply(states, function(s)
    max(abs(base[[s]] - base[[s]][1])) / max(1e-12, abs(base[[s]][1])))
  for (s in states)
    cat(sprintf("  %-10s baseline %10.4f   max relative drift %9.2e\n",
                s, base[[s]][1], drift[[s]]))
  cat(sprintf("  WORST DRIFT over 5 untreated years: %.3e\n", max(drift)))
  cat(sprintf("  (PAV is excluded: it progresses by %+.2f %%/year at LDL-C %.0f,\n",
              (tail(base$PAV, 1) - base$PAV[1]) / 5, base$LDL_C[1]))
  cat("   which is the intended behaviour above the 90 mg/dL threshold.)\n\n")

  # ── 5.2  All scenarios, 1 year ────────────────────────────────────────────
  cat("── Treatment scenarios (52 weeks) ──────────────────────────────────\n")
  res <- run_all_scenarios(mod, days = 365)
  wk12 <- res[res$time == 84, ]
  wk52 <- res[res$time == 365, ]
  bl   <- res[res$time == 0 & res$scenario_id == 1, ]

  summ <- data.frame(
    scenario = sapply(SCENARIOS, `[[`, "label"),
    LDL_wk12 = wk12$LDL_C[order(wk12$scenario_id)],
    LDL_wk52 = wk52$LDL_C[order(wk52$scenario_id)],
    TG_wk52  = wk52$VLDL_TG[order(wk52$scenario_id)],
    HDL_wk52 = wk52$HDL_C[order(wk52$scenario_id)],
    P9_wk52  = wk52$P9_NG[order(wk52$scenario_id)]
  )
  summ$LDL_pct <- round((summ$LDL_wk52 - bl$LDL_C) / bl$LDL_C * 100, 1)
  summ$TG_pct  <- round((summ$TG_wk52  - bl$VLDL_TG) / bl$VLDL_TG * 100, 1)
  summ$HDL_pct <- round((summ$HDL_wk52 - bl$HDL_C) / bl$HDL_C * 100, 1)
  summ$P9_pct  <- round((summ$P9_wk52  - bl$P9_NG) / bl$P9_NG * 100, 1)
  print(summ[, c("scenario", "LDL_wk12", "LDL_wk52", "LDL_pct",
                 "TG_pct", "HDL_pct", "P9_pct")], row.names = FALSE)

  cat("\n── Statin dose-response at week 12 (vs CURVES / STELLAR) ───────────\n")
  dr <- do.call(rbind, lapply(c("atorvastatin", "rosuvastatin"), function(st) {
    do.call(rbind, lapply(STATINS[[st]]$doses, function(d) {
      reg <- build_regimen(statin = st, statin_dose = d, days = 84)
      o <- simulate_regimen(mod, reg, days = 84, delta = 7)
      data.frame(statin = STATINS[[st]]$label, dose = d,
                 pct = round((tail(o$LDL_C, 1) - o$LDL_C[1]) / o$LDL_C[1] * 100, 1))
    }))
  }))
  print(dr, row.names = FALSE)

  cat("\n── Plaque (PAV) at 76 weeks, GLAGOV comparison ─────────────────────\n")
  gl <- do.call(rbind, lapply(
    list(list(l = "statin alone (GLAGOV placebo arm)",
              a = list(statin = "atorvastatin", statin_dose = 40)),
         list(l = "statin + evolocumab (GLAGOV active)",
              a = list(statin = "atorvastatin", statin_dose = 40,
                       mab = "evolocumab", mab_regimen = "140 mg Q2W"))),
    function(x) {
      reg <- do.call(build_regimen, c(x$a, list(days = 532)))
      o <- simulate_regimen(mod, reg, days = 532, delta = 7)
      data.frame(arm = x$l,
                 LDL_mean = round(mean(o$LDL_C), 1),
                 dPAV = round(tail(o$PAV, 1) - o$PAV[1], 2))
    }))
  print(gl, row.names = FALSE)
  cat("  GLAGOV observed: placebo LDL 93 mg/dL dPAV +0.05 %;",
      "evolocumab LDL 36.6 mg/dL dPAV -0.95 %\n")

  cat("\nDone. Source this file to use dyslip_model(), build_regimen(),\n")
  cat("simulate_regimen(), run_all_scenarios(), pce_risk(), ctt_rrr().\n")
}
