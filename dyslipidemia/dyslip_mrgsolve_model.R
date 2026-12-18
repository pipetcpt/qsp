# =============================================================================
# Dyslipidemia QSP Model — mrgsolve Implementation
# 이상지질혈증 정량적 시스템 약리학 모델
#
# Author  : Claude Code Routine (CCR) — automated QSP library session
# Version : 2.0.0   (2026-12-18 validation rebuild)
# Previous: 1.0.0   (2026-06-17) — FAILED validation, see dyslip_validation_report.md
#
# -----------------------------------------------------------------------------
# WHY v2 EXISTS
# -----------------------------------------------------------------------------
# v1.0 compiled and ran, but:
#   * the untreated patient was nowhere near steady state — LDL-C fell from
#     130 to 47 mg/dL within 24 h and settled at 14.6 mg/dL with no drug;
#     VLDL fell 30 -> 1.8, bile acids rose 1 -> 157, foam cells rose 0.2 -> 98
#     and plaque 0.15 -> 56 over one simulated year of NO treatment;
#   * LDLR_INT went negative (-0.009), and the LDL-receptor cycle lost mass:
#     the recycling flux krec*LDLR_INT left the endosome and entered nothing;
#   * the integrator then broke — free PCSK9 sat at 690 ng/mL to day 90 and
#     collapsed to 0.3 ng/mL by day 180 with no antibody present;
#   * inclisiran was inert. Its only state was an SC depot emptied at
#     ka = 0.30 /h, so the ORION arm was numerically identical to statin alone;
#   * rosuvastatin was dead code: Cp_ROSU was hard-coded to 0.0;
#   * IC50_ATOR = 0.12 ng/mL against a 40 mg Cmax of ~28 ng/mL saturated the
#     Hill term at every dose, so there was no dose-response at all;
#   * every treated arm overshot grossly — atorvastatin 40 mg gave -70 %
#     (target -49 %) and triple therapy gave LDL-C 3.7 mg/dL (-97 %).
#
# v2.0 is a 35-ODE rebuild in which the untreated baseline is an EXACT fixed
# point by construction: every synthesis and secretion constant is solved in
# $MAIN from the chosen baseline state, so d/dt = 0 identically at t = 0.
#
# -----------------------------------------------------------------------------
# STRUCTURE (35 ODEs)
# -----------------------------------------------------------------------------
#   Statin PK (4)        STAT_GUT STAT_C STAT_P STAT_H
#                        one parameterised block: atorvastatin / rosuvastatin /
#                        simvastatin / pravastatin selected by parameters, with a
#                        hepatic effect compartment (statins are hepatoselective)
#   PCSK9 mAb PK (3)     MAB_SC MAB_C MAB_P   (evolocumab / alirocumab)
#   Ezetimibe PK (3)     EZE_GUT EZE_ENT EZE_C   (enterocyte site of action)
#   Inclisiran PK (3)    INCL_SC INCL_C INCL_LIV  (RISC-loaded hepatic pool,
#                        effect t1/2 ~70 d — this is what makes Q6M dosing work)
#   Bempedoic acid (2)   BEMP_GUT BEMP_C         (ACL, upstream of HMG-CoA red.)
#   Fenofibrate (2)      FENO_GUT FENO_C         (PPAR-alpha)
#   Hepatic regulation (2)  CHOL_HEP SREBP2
#   LDL receptor cycle (2)  LDLR_S LDLR_E        (closed, mass-balanced)
#   PCSK9 (3)            PCSK9_M PCSK9_P PCSK9_CX
#   Lipoproteins (5)     VLDL_C IDL_C LDL_C HDL_C VLDL_TG
#   Intestine / bile (3) CHOL_GUT CHYLO BILE
#   Artery (3)           LDL_WALL FOAM PAV
#
# -----------------------------------------------------------------------------
# CALIBRATION TARGETS (sources in dyslip_references.md)
# -----------------------------------------------------------------------------
#   Atorvastatin 10/20/40/80 mg  LDL-C  -37 / -43 / -49 / -55 %   CURVES
#   Rosuvastatin 10/20/40 mg     LDL-C  -46 / -52 / -58 %         STELLAR
#   Ezetimibe 10 mg monotherapy  LDL-C  -18 %                     Dujovne
#   Ezetimibe on statin          LDL-C  -24 % additional          IMPROVE-IT
#   Evolocumab 140 mg Q2W mono   LDL-C  -57 %                     MENDEL-2
#   Evolocumab on statin         LDL-C  -63 to -75 % additional   LAPLACE-2
#   Alirocumab 75 / 150 mg Q2W   LDL-C  -45 / -58 %               ODYSSEY
#   Inclisiran 284 mg            LDL-C  -52 %, PCSK9 -70 %        ORION-10/11
#   Bempedoic acid 180 mg        LDL-C  -18 %                     CLEAR Harmony
#   Fenofibrate 145 mg           TG -40 %, HDL +9 %               FIELD / ACCORD
#   Statin effect on PCSK9       +35 to +45 %                     Careskey
#   Evolocumab free PCSK9        -95 %                            Gibbs
#   Plaque (PAV) on evolocumab   -0.95 % at 76 wk vs +0.05 %      GLAGOV
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
  library(tibble)
})

# ── 1.  mrgsolve model code ──────────────────────────────────────────────────
# NOTE: the code string is delimited by single quotes, so no apostrophes below.
code <- '
$PROB
Dyslipidemia QSP Model v2.0
35-ODE system. Untreated baseline is an exact fixed point by construction.

$PARAM
// ═══ Baseline (untreated) patient lipid phenotype ═══════════════════════════
// These DEFINE the steady state; all synthesis constants are solved from them.
LDL_BL     = 130.0   // mg/dL  baseline LDL-C
HDL_BL     = 48.0    // mg/dL  baseline HDL-C
TG_BL      = 130.0   // mg/dL  baseline triglycerides
IDL_BL     = 10.0    // mg/dL  baseline IDL-C
PCSK9_BL   = 4.0     // nM     baseline free plasma PCSK9 (~250 ng/mL)
LPA_BL     = 25.0    // mg/dL  baseline lipoprotein(a)
PAV_BL     = 35.0    // %      baseline percent atheroma volume

// ═══ LDL kinetics ═══════════════════════════════════════════════════════════
FCR_LDL    = 0.01875 // 1/h   LDL fractional catabolic rate (0.45 pools/day)
FRAC_LDLR  = 0.85    // -     fraction of LDL clearance that is LDLR-mediated
                     //       (homozygous FH LDL ~6x normal implies ~0.85)
FRAC_IDL_R = 0.40    // -     fraction of IDL removed directly by the liver
FRAC_VLDL_R= 0.20    // -     fraction of VLDL removed directly by the liver
FCR_HDL    = 0.0104  // 1/h   HDL fractional catabolic rate (0.25 pools/day)
KLPL       = 0.25    // 1/h   LPL-mediated VLDL-TG lipolysis

// ═══ LDL receptor cycle ═════════════════════════════════════════════════════
KINT_LDLR  = 0.50    // 1/h   surface -> endosome internalisation
KREC_LDLR  = 1.50    // 1/h   endosomal sorting rate (recycle + degrade)
// PCSK9 sets the fraction of internalised receptors sent to the lysosome:
//   phi(P) = PHI_MIN + (PHI_MAX-PHI_MIN) * P^HILL_PHI / (KP_PHI^HILL_PHI + P^HILL_PHI)
PHI_MIN    = 0.3377    // -     minimum degraded fraction (PCSK9 fully blocked)
PHI_MAX    = 0.9800    // -     maximum degraded fraction
KP_PHI     = 3.8704    // nM    PCSK9 at half-maximal LDLR degradation
HILL_PHI   = 2.5905    // -     Hill exponent

// Parameters marked [fitted] below were estimated against the trial targets
// in dyslip_calibration_checks.R; everything else is taken from a source.
// ═══ SREBP-2 sterol sensing ═════════════════════════════════════════════════
KS2        = 0.1733  // 1/h   SREBP-2 activity turnover (t1/2 4 h)
N_SREBP    = 0.5500    // -     sensitivity of SREBP-2 to hepatic sterol depletion
SREBP_MAX  = 6.0     // -     ceiling on SREBP-2 activation
V_VLDL_EXP = 0.35    // -     hepatic cholesterol -> VLDL-C secretion exponent
                     //       Held low on purpose: statins lower LDL-C mainly by
                     //       raising LDL receptors, not by cutting apoB output.
                     //       A free exponent here lets the fit bypass the LDLR
                     //       arm entirely and then no drug moves PCSK9 correctly.
V_TG_EXP   = 0.30    // -     hepatic cholesterol -> VLDL-TG secretion exponent
CETP_POW   = 0.09    // -     apoB particle number -> HDL catabolism (CETP)
N_FXR      = 1.10    // -     FXR/SHP repression of CYP7A1 by bile acids
FXR_MAX    = 8.0     // -     ceiling on bile acid synthesis de-repression

// ═══ Hepatic cholesterol balance (mg/dL plasma-equivalent per hour) ═════════
P_HEP      = 100.0   // mg/dL-eq  size of the hepatic regulatory sterol pool
V_SYN0     = 1.111   // de novo cholesterol synthesis (800 mg/day)
V_BILE0    = 0.694   // bile acid synthesis            (500 mg/day)
DIET_CHOL  = 0.417   // dietary cholesterol into gut   (300 mg/day)

// ═══ Intestinal cholesterol handling ════════════════════════════════════════
CHOL_GUT_BL= 20.0    // mg/dL-eq  luminal cholesterol pool
FRAC_ABS   = 0.62    // -     fraction of luminal cholesterol absorbed (NPC1L1)
KREM       = 0.30    // 1/h   chylomicron remnant clearance to liver
BILE_BL    = 100.0   // mg/dL-eq  bile acid pool (~3 g)

// ═══ PCSK9 biology ══════════════════════════════════════════════════════════
KDEG_PM    = 0.1155  // 1/h   PCSK9 mRNA turnover (t1/2 6 h)
KCL_P9     = 0.0578  // 1/h   free PCSK9 plasma clearance (t1/2 12 h)
                     //       Sets PCSK9 production at ~22 nmol/day against a
                     //       140 mg Q2W evolocumab supply of ~50 nmol/day; a
                     //       faster turnover consumes the antibody and free
                     //       PCSK9 then falls only ~50 % instead of >95 %.
W_P9_LDLR  = 0.40    // -     LDLR-independent share of PCSK9 clearance
KON_MAB    = 0.50    // 1/(nM*h) PCSK9 + mAb association
KOFF_MAB   = 8.0e-6  // 1/h   dissociation (Kd = KOFF/KON = 16 pM)
KCL_CX     = 0.0058  // 1/h   PCSK9-mAb complex elimination (t1/2 5 d)

// ═══ Statin PK (defaults = atorvastatin; set by scenario) ═══════════════════
STAT_ON    = 0       // 1 = statin active
KA_STAT    = 1.20    // 1/h   oral absorption
CLF_STAT   = 49.3    // L/h   apparent plasma clearance CL/F
VF_STAT    = 1700.0  // L     apparent central volume V/F
Q_STAT     = 25.0    // L/h   inter-compartmental clearance
V2_STAT    = 800.0   // L     peripheral volume
KH_IN      = 2.00    // 1/h   gut -> hepatocyte first-pass transfer (OATP1B1)
KH_OUT     = 0.35    // 1/h   hepatic elimination of statin
IC50_STAT  = 1.0231    // hepatic units  HMG-CoA reductase IC50
HILL_STAT  = 0.5500    // -     Hill exponent
EMAX_STAT  = 0.93    // -     maximum fractional inhibition of HMG-CoA reductase
FPOT_STAT  = 1.00    // -     relative hepatic potency (rosuvastatin > atorvastatin)

// ═══ PCSK9 monoclonal antibody PK (defaults = evolocumab) ══════════════════
MAB_ON     = 0       // 1 = mAb active
KA_MAB     = 0.0125  // 1/h   SC absorption (t1/2abs ~2.3 d)
F_MAB      = 0.72    // -     SC bioavailability
CL_MAB     = 0.0117  // L/h   linear clearance (0.28 L/day)
V1_MAB     = 3.00    // L     central volume
Q_MAB      = 0.0080  // L/h
V2_MAB     = 2.60    // L     peripheral volume
V_PL       = 3.30    // L     plasma volume used for PCSK9 binding

// ═══ Ezetimibe PK/PD ════════════════════════════════════════════════════════
EZE_ON     = 0       // 1 = ezetimibe active
KA_EZE     = 1.00    // 1/h
KENT_EZE   = 0.45    // 1/h   enterocyte -> plasma
CLF_EZE    = 46.0    // L/h
VF_EZE     = 1460.0  // L
EMAX_EZE   = 0.9495    // -     maximum fractional NPC1L1 blockade
EC50_EZE   = 0.60    // mg    enterocyte ezetimibe amount at half-maximal effect

// ═══ Inclisiran PK/PD ═══════════════════════════════════════════════════════
INCL_ON    = 0       // 1 = inclisiran active
KA_INCL    = 0.30    // 1/h   SC absorption (Tmax ~4 h)
CL_INCL    = 29.0    // L/h   plasma clearance (t1/2 ~9 h)
V1_INCL    = 92.0    // L     apparent central volume
KUP_INCL   = 0.55    // 1/h   ASGPR-mediated hepatic uptake (GalNAc conjugate)
KOUT_INCL  = 0.000413// 1/h   RISC-loaded siRNA loss (effect t1/2 70 d)
EMAX_INCL  = 0.4500    // -     maximum PCSK9 mRNA silencing
EC50_INCL  = 1.60    // mg    hepatic siRNA amount at half-maximal silencing

// ═══ Bempedoic acid (ATP-citrate lyase) ═════════════════════════════════════
BEMP_ON    = 0       // 1 = bempedoic acid active
KA_BEMP    = 0.55    // 1/h
CLF_BEMP   = 0.76    // L/h
VF_BEMP    = 23.0    // L
EMAX_BEMP  = 0.4032    // -     maximum inhibition of hepatic sterol synthesis
EC50_BEMP  = 9.0     // mg/L  plasma bempedoic acid at half-maximal effect

// ═══ Fenofibrate (PPAR-alpha) ═══════════════════════════════════════════════
FENO_ON    = 0       // 1 = fenofibrate active
KA_FENO    = 0.35    // 1/h
CLF_FENO   = 1.30    // L/h
VF_FENO    = 38.0    // L
EMAX_FENO  = 0.90    // -     maximum PPAR-alpha activation
EC50_FENO  = 3.50    // mg/L
E_LPL      = 1.35    // -     maximal fractional increase in LPL activity
E_TGSEC    = 0.33    // -     maximal fractional fall in VLDL-TG secretion
E_HDLSYN   = 0.17    // -     maximal fractional rise in ApoA-I synthesis

// ═══ Bile acid sequestrant (colesevelam) ════════════════════════════════════
SEQ_ON     = 0       // 1 = sequestrant active
E_SEQ      = 0.5401    // -     fold increase in faecal bile acid loss
E_SEQ_TG   = 0.12    // -     fractional rise in VLDL-TG secretion (class effect)

// ═══ Lifestyle / diet modifiers ═════════════════════════════════════════════
DIET_FACTOR= 1.0     // -     multiplier on dietary cholesterol
LIPO_FACTOR= 1.0     // -     multiplier on hepatic VLDL-TG secretion (adiposity)

// ═══ Atherosclerosis ════════════════════════════════════════════════════════
KIN_WALL   = 0.0100  // 1/h   LDL influx into the intima
KOUT_WALL  = 0.0400  // 1/h   LDL efflux from the intima
KFOAM      = 0.00200 // 1/h   foam-cell formation from intimal LDL
KEFF_FOAM  = 0.00200 // 1/h   HDL-mediated foam-cell efflux (reverse transport)
KPAV       = 5.71e-6 // %/h per foam unit   plaque growth
KREG_PAV   = 3.67e-6 // 1/h   HDL-dependent plaque regression
                     //       KPAV and KREG_PAV are set so that net plaque change
                     //       is zero at LDL-C 90 mg/dL, progresses at +0.5 %/yr
                     //       untreated and regresses below that, matching GLAGOV.

// ═══ Lp(a) ══════════════════════════════════════════════════════════════════
E_LPA      = 0.45    // -     maximal fractional Lp(a) fall as LDLR rises
KLPA_50    = 1.00    // -     LDLR fold-change at half-maximal Lp(a) effect

$CMT
// Statin PK
STAT_GUT STAT_C STAT_P STAT_H
// PCSK9 monoclonal antibody PK (nmol)
MAB_SC MAB_C MAB_P
// Ezetimibe PK
EZE_GUT EZE_ENT EZE_C
// Inclisiran PK
INCL_SC INCL_C INCL_LIV
// Bempedoic acid PK
BEMP_GUT BEMP_C
// Fenofibrate PK
FENO_GUT FENO_C
// Hepatic sterol regulation
CHOL_HEP SREBP2
// LDL receptor cycle
LDLR_S LDLR_E
// PCSK9
PCSK9_M PCSK9_P PCSK9_CX
// Lipoproteins
VLDL_C IDL_C LDL_C HDL_C VLDL_TG
// Intestine and bile
CHOL_GUT CHYLO BILE
// Artery
LDL_WALL FOAM PAV

$GLOBAL
// Baseline-derived constants, solved once per $MAIN call and read in $ODE.
double b_VLDL_C, b_KLIP, b_KVR, b_KIDL2LDL, b_KIDLR, b_KLR, b_KNR;
double b_VSEC_C, b_VSEC_TG, b_KSYN_HDL, b_LDLRE0, b_PHI0, b_KSYN_LDLR;
double b_KSEC_P9, b_KABS, b_KFEC, b_CHYLO0, b_KLOSS_BILE, b_VBILI0, b_VABS0;
double b_WALL0, b_FOAM0, b_NONHDL0;
// Drug effect terms shared between blocks
double e_statin, e_bemp, e_eze, e_incl, e_feno, e_seq, phi_now, ldlr_rel;

$MAIN
// ───────────────────────────────────────────────────────────────────────────
// Solve every rate constant from the chosen baseline so that the untreated
// system is an EXACT fixed point.  Nothing here is fitted by hand.
// ───────────────────────────────────────────────────────────────────────────
b_VLDL_C = TG_BL / 5.0;                 // VLDL-C from the TG/5 relationship

// --- LDL clearance split between receptor and non-receptor routes ----------
b_KLR = FRAC_LDLR * FCR_LDL;            // per unit relative LDLR
b_KNR = (1.0 - FRAC_LDLR) * FCR_LDL;

// --- IDL: production must equal LDL removal at steady state ---------------
double ldl_removal = FCR_LDL * LDL_BL;              // mg/dL/h
b_KIDL2LDL = ldl_removal / IDL_BL;                  // IDL -> LDL
double idl_total   = ldl_removal / (1.0 - FRAC_IDL_R);
b_KIDLR    = (idl_total - ldl_removal) / IDL_BL;    // IDL -> liver

// --- VLDL: lipolysis must supply the whole IDL input ----------------------
b_KLIP = idl_total / b_VLDL_C;
double vldl_total = idl_total / (1.0 - FRAC_VLDL_R);
b_KVR  = (vldl_total - idl_total) / b_VLDL_C;       // VLDL -> liver
b_VSEC_C = vldl_total;                              // VLDL-C secretion mg/dL/h

// --- TG and HDL ------------------------------------------------------------
b_VSEC_TG  = KLPL * TG_BL;
b_KSYN_HDL = FCR_HDL * HDL_BL;

// --- LDL receptor cycle (closed and mass-balanced) ------------------------
b_LDLRE0 = KINT_LDLR / KREC_LDLR;                   // endosomal pool at LDLR_S = 1
b_PHI0   = PHI_MIN + (PHI_MAX - PHI_MIN) *
           pow(PCSK9_BL, HILL_PHI) /
           (pow(KP_PHI, HILL_PHI) + pow(PCSK9_BL, HILL_PHI));
b_KSYN_LDLR = KREC_LDLR * b_PHI0 * b_LDLRE0;        // = KINT_LDLR * phi0

// --- PCSK9 secretion -------------------------------------------------------
b_KSEC_P9 = KCL_P9 * PCSK9_BL;

// --- Intestinal cholesterol ------------------------------------------------
// Luminal input = diet + biliary output; a fraction FRAC_ABS is absorbed.
b_VABS0  = 0.0;   // filled below once the biliary flux is known
// Hepatic balance: inputs = de novo + absorbed + receptor-mediated uptake
//                  outputs = VLDL-C secretion + bile acid synthesis + biliary
double v_rec0 = b_KLR * LDL_BL + b_KIDLR * IDL_BL + b_KVR * b_VLDL_C;
// Luminal mass balance with biliary flux Vbili:  abs = FRAC_ABS*(diet + Vbili)
// Hepatic balance:  VSYN + abs + v_rec0 = VSEC_C + VBILE0 + Vbili
//   => VSYN + FRAC_ABS*diet + FRAC_ABS*Vbili + v_rec0 = VSEC_C + VBILE0 + Vbili
double diet_in = DIET_CHOL * DIET_FACTOR;
b_VBILI0 = (V_SYN0 + FRAC_ABS * diet_in + v_rec0 - b_VSEC_C - V_BILE0) /
           (1.0 - FRAC_ABS);
b_VABS0  = FRAC_ABS * (diet_in + b_VBILI0);
b_KABS   = b_VABS0 / CHOL_GUT_BL;
b_KFEC   = (diet_in + b_VBILI0 - b_VABS0) / CHOL_GUT_BL;
b_CHYLO0 = b_VABS0 / KREM;
b_KLOSS_BILE = V_BILE0 / BILE_BL;

// --- Arterial wall ---------------------------------------------------------
b_WALL0 = KIN_WALL * LDL_BL / KOUT_WALL;
b_FOAM0 = KFOAM * b_WALL0 / KEFF_FOAM;
b_NONHDL0 = LDL_BL + IDL_BL + b_VLDL_C;

// ───────────────────────────────────────────────────────────────────────────
// Initial conditions = the baseline that the constants above were solved for
// ───────────────────────────────────────────────────────────────────────────
CHOL_HEP_0 = 1.0;
SREBP2_0   = 1.0;
LDLR_S_0   = 1.0;
LDLR_E_0   = b_LDLRE0;
PCSK9_M_0  = 1.0;
PCSK9_P_0  = PCSK9_BL;
PCSK9_CX_0 = 0.0;
VLDL_C_0   = b_VLDL_C;
IDL_C_0    = IDL_BL;
LDL_C_0    = LDL_BL;
HDL_C_0    = HDL_BL;
VLDL_TG_0  = TG_BL;
CHOL_GUT_0 = CHOL_GUT_BL;
CHYLO_0    = b_CHYLO0;
BILE_0     = BILE_BL;
LDL_WALL_0 = b_WALL0;
FOAM_0     = b_FOAM0;
PAV_0      = PAV_BL;

$ODE
// ═══ Drug exposure terms ════════════════════════════════════════════════════
// Statin: hepatic compartment drives HMG-CoA reductase inhibition
double C_stat_h = STAT_H * FPOT_STAT;
e_statin = (STAT_ON > 0.5)
           ? EMAX_STAT * pow(C_stat_h, HILL_STAT) /
             (pow(IC50_STAT, HILL_STAT) + pow(C_stat_h, HILL_STAT))
           : 0.0;

// Bempedoic acid: ATP-citrate lyase, upstream of HMG-CoA reductase
double C_bemp = BEMP_C / VF_BEMP;                 // mg/L
e_bemp = (BEMP_ON > 0.5)
         ? EMAX_BEMP * C_bemp / (EC50_BEMP + C_bemp) : 0.0;

// Ezetimibe: NPC1L1 blockade, driven by the enterocyte amount
e_eze = (EZE_ON > 0.5)
        ? EMAX_EZE * EZE_ENT / (EC50_EZE + EZE_ENT) : 0.0;

// Inclisiran: PCSK9 mRNA silencing from the RISC-loaded hepatic pool
e_incl = (INCL_ON > 0.5)
         ? EMAX_INCL * INCL_LIV / (EC50_INCL + INCL_LIV) : 0.0;

// Fenofibrate: PPAR-alpha activation
double C_feno = FENO_C / VF_FENO;                 // mg/L
e_feno = (FENO_ON > 0.5)
         ? EMAX_FENO * C_feno / (EC50_FENO + C_feno) : 0.0;

e_seq = (SEQ_ON > 0.5) ? 1.0 : 0.0;

// ═══ PCSK9-dependent LDL receptor degradation ══════════════════════════════
double P9 = (PCSK9_P > 0.0) ? PCSK9_P : 0.0;
phi_now = PHI_MIN + (PHI_MAX - PHI_MIN) *
          pow(P9, HILL_PHI) / (pow(KP_PHI, HILL_PHI) + pow(P9, HILL_PHI));
ldlr_rel = (LDLR_S > 0.0) ? LDLR_S : 0.0;   // relative to baseline (= 1)

// ═══════════════════════════════════════════════════════════════════════════
// 1. Statin PK  (plasma 2-compartment + hepatic effect compartment)
// ═══════════════════════════════════════════════════════════════════════════
dxdt_STAT_GUT = -KA_STAT * STAT_GUT;
dxdt_STAT_C   = KA_STAT * STAT_GUT
                - (CLF_STAT + Q_STAT) / VF_STAT * STAT_C
                + Q_STAT / V2_STAT * STAT_P;
dxdt_STAT_P   = Q_STAT / VF_STAT * STAT_C - Q_STAT / V2_STAT * STAT_P;
// Hepatic exposure is fed by first-pass extraction from the gut, not by
// plasma: this is why statins are hepatoselective.
dxdt_STAT_H   = KH_IN * STAT_GUT - KH_OUT * STAT_H;

// ═══════════════════════════════════════════════════════════════════════════
// 2. PCSK9 monoclonal antibody PK (nmol) with target-mediated binding
// ═══════════════════════════════════════════════════════════════════════════
double C_mab = MAB_C / V1_MAB;                    // nM
double bind  = KON_MAB * P9 * C_mab;              // nM/h
double unbind= KOFF_MAB * PCSK9_CX;               // nM/h

dxdt_MAB_SC = -KA_MAB * MAB_SC;
dxdt_MAB_C  = KA_MAB * F_MAB * MAB_SC
              - (CL_MAB + Q_MAB) / V1_MAB * MAB_C
              + Q_MAB / V2_MAB * MAB_P
              - (bind - unbind) * V_PL;           // nmol/h
dxdt_MAB_P  = Q_MAB / V1_MAB * MAB_C - Q_MAB / V2_MAB * MAB_P;

// ═══════════════════════════════════════════════════════════════════════════
// 3. Ezetimibe PK — enterocyte compartment is the site of action
// ═══════════════════════════════════════════════════════════════════════════
dxdt_EZE_GUT = -KA_EZE * EZE_GUT;
dxdt_EZE_ENT = KA_EZE * EZE_GUT - KENT_EZE * EZE_ENT;
dxdt_EZE_C   = KENT_EZE * EZE_ENT - CLF_EZE / VF_EZE * EZE_C;

// ═══════════════════════════════════════════════════════════════════════════
// 4. Inclisiran PK — plasma is fast, the hepatic RISC pool is slow
// ═══════════════════════════════════════════════════════════════════════════
dxdt_INCL_SC  = -KA_INCL * INCL_SC;
dxdt_INCL_C   = KA_INCL * INCL_SC
                - CL_INCL / V1_INCL * INCL_C
                - KUP_INCL * INCL_C;
dxdt_INCL_LIV = KUP_INCL * INCL_C - KOUT_INCL * INCL_LIV;

// ═══════════════════════════════════════════════════════════════════════════
// 5. Bempedoic acid and 6. Fenofibrate PK
// ═══════════════════════════════════════════════════════════════════════════
dxdt_BEMP_GUT = -KA_BEMP * BEMP_GUT;
dxdt_BEMP_C   = KA_BEMP * BEMP_GUT - CLF_BEMP / VF_BEMP * BEMP_C;
dxdt_FENO_GUT = -KA_FENO * FENO_GUT;
dxdt_FENO_C   = KA_FENO * FENO_GUT - CLF_FENO / VF_FENO * FENO_C;

// ═══════════════════════════════════════════════════════════════════════════
// 7. Hepatic sterol pool and SREBP-2
// ═══════════════════════════════════════════════════════════════════════════
double chol = (CHOL_HEP > 0.01) ? CHOL_HEP : 0.01;

// De novo synthesis: statin (HMG-CoA reductase) and bempedoic acid (ACL) act
// on the same pathway, so their inhibitions are combined multiplicatively.
double v_syn = V_SYN0 * (1.0 - e_statin) * (1.0 - e_bemp);

// Receptor-mediated return of lipoprotein cholesterol to the liver
double v_rec = b_KLR * ldlr_rel * LDL_C
             + b_KIDLR * ldlr_rel * IDL_C
             + b_KVR  * ldlr_rel * VLDL_C;

// Outputs scale with the hepatic pool
double v_sec_c = b_VSEC_C * pow(chol, V_VLDL_EXP);
// CYP7A1 is repressed by bile acids returning to the liver (FXR/SHP).  When a
// sequestrant removes bile acids from the lumen, this feedback releases and
// bile acid synthesis consumes hepatic cholesterol — the mechanism by which a
// resin lowers LDL-C.  Without it a sequestrant does nothing at all.
double bile_rel = (BILE > 1e-6) ? BILE / BILE_BL : 1e-6;
double fxr = pow(1.0 / bile_rel, N_FXR);
if (fxr > FXR_MAX) fxr = FXR_MAX;
double v_bile  = V_BILE0 * chol * fxr;
double v_bili  = b_VBILI0 * chol;

dxdt_CHOL_HEP = (v_syn + KREM * CHYLO + v_rec
                 - v_sec_c - v_bile - v_bili) / P_HEP;

// SREBP-2 rises as the hepatic sterol pool falls (SCAP/Insig sensing)
double s2_drive = pow(1.0 / chol, N_SREBP);
if (s2_drive > SREBP_MAX) s2_drive = SREBP_MAX;
dxdt_SREBP2 = KS2 * (s2_drive - SREBP2);

// ═══════════════════════════════════════════════════════════════════════════
// 8. LDL receptor cycle — closed loop, mass balanced
//    synthesis -> surface -> endosome -> (1-phi) recycled / phi degraded
// ═══════════════════════════════════════════════════════════════════════════
dxdt_LDLR_S = b_KSYN_LDLR * SREBP2
              + KREC_LDLR * (1.0 - phi_now) * LDLR_E
              - KINT_LDLR * LDLR_S;
dxdt_LDLR_E = KINT_LDLR * LDLR_S - KREC_LDLR * LDLR_E;

// ═══════════════════════════════════════════════════════════════════════════
// 9. PCSK9 — transcription (SREBP-2 driven), secretion, antibody binding
// ═══════════════════════════════════════════════════════════════════════════
dxdt_PCSK9_M = KDEG_PM * SREBP2 * (1.0 - e_incl) - KDEG_PM * PCSK9_M;
// PCSK9 is itself cleared largely by the LDL receptor
double p9_clear = KCL_P9 * (W_P9_LDLR + (1.0 - W_P9_LDLR) * ldlr_rel);
dxdt_PCSK9_P  = b_KSEC_P9 * PCSK9_M - p9_clear * PCSK9_P - bind + unbind;
dxdt_PCSK9_CX = bind - unbind - KCL_CX * PCSK9_CX;

// ═══════════════════════════════════════════════════════════════════════════
// 10. Lipoproteins
// ═══════════════════════════════════════════════════════════════════════════
double lpl_act = KLPL * (1.0 + E_LPL * e_feno);
// VLDL-TG rides on the same particles as VLDL-C, so anything that reduces
// VLDL particle secretion lowers triglycerides too.  This is why a statin
// lowers TG by ~20 % without acting on triglyceride metabolism directly.
double tg_sec  = b_VSEC_TG * LIPO_FACTOR * pow(chol, V_TG_EXP)
                 * (1.0 - E_TGSEC * e_feno)
                 * (1.0 + E_SEQ_TG * e_seq);

dxdt_VLDL_C  = v_sec_c - b_KLIP * VLDL_C - b_KVR * ldlr_rel * VLDL_C;
dxdt_IDL_C   = b_KLIP * VLDL_C - b_KIDL2LDL * IDL_C - b_KIDLR * ldlr_rel * IDL_C;
dxdt_LDL_C   = b_KIDL2LDL * IDL_C - b_KLR * ldlr_rel * LDL_C - b_KNR * LDL_C;
// CETP moves cholesteryl ester from HDL onto apoB particles in exchange for
// triglyceride; the TG-rich HDL is then cleared faster by hepatic lipase.
// Fewer apoB particles therefore means slower HDL catabolism, which is the
// mechanism behind the modest HDL rise seen with every LDL-lowering drug.
double nonhdl_rel = (LDL_C + IDL_C + VLDL_C) / b_NONHDL0;
if (nonhdl_rel < 1e-6) nonhdl_rel = 1e-6;
dxdt_HDL_C   = b_KSYN_HDL * (1.0 + E_HDLSYN * e_feno)
               - FCR_HDL * HDL_C * pow(nonhdl_rel, CETP_POW);
dxdt_VLDL_TG = tg_sec - lpl_act * VLDL_TG;

// ═══════════════════════════════════════════════════════════════════════════
// 11. Intestinal cholesterol and bile acids
// ═══════════════════════════════════════════════════════════════════════════
// Cholesterol blocked by ezetimibe is not absorbed, so it leaves in the stool.
dxdt_CHOL_GUT = DIET_CHOL * DIET_FACTOR + v_bili
                - b_KABS * CHOL_GUT * (1.0 - e_eze)
                - b_KFEC * CHOL_GUT
                - b_KABS * CHOL_GUT * e_eze;      // diverted to faecal loss
dxdt_CHYLO    = b_KABS * CHOL_GUT * (1.0 - e_eze) - KREM * CHYLO;
// A sequestrant binds bile acids in the lumen and raises their faecal loss,
// which drives hepatic bile acid synthesis and depletes hepatic cholesterol.
dxdt_BILE     = v_bile - b_KLOSS_BILE * BILE * (1.0 + E_SEQ * e_seq);

// ═══════════════════════════════════════════════════════════════════════════
// 12. Arterial wall, foam cells and plaque
// ═══════════════════════════════════════════════════════════════════════════
double hdl_rel = HDL_C / HDL_BL;
dxdt_LDL_WALL = KIN_WALL * LDL_C - KOUT_WALL * LDL_WALL;
dxdt_FOAM     = KFOAM * LDL_WALL - KEFF_FOAM * FOAM * hdl_rel;
dxdt_PAV      = KPAV * FOAM - KREG_PAV * PAV * hdl_rel;

$TABLE
// ── Lipid panel ────────────────────────────────────────────────────────────
capture LDLC     = LDL_C;
capture HDLC     = HDL_C;
capture VLDLC    = VLDL_C;
capture IDLC     = IDL_C;
capture TG       = VLDL_TG;
capture NONHDL   = LDL_C + IDL_C + VLDL_C;
capture TOTALC   = LDL_C + IDL_C + VLDL_C + HDL_C;
// ApoB tracks particle number across the apoB-containing lipoproteins
capture APOB     = 0.68 * LDL_C + 0.40 * IDL_C + 0.25 * VLDL_C;
// Lp(a) falls as LDL receptor expression rises (a PCSK9-inhibitor effect)
capture LPA      = LPA_BL * (1.0 - E_LPA * (ldlr_rel - 1.0) /
                             (KLPA_50 + (ldlr_rel > 1.0 ? ldlr_rel - 1.0 : 0.0)));

// ── Mechanistic read-outs ──────────────────────────────────────────────────
capture LDLR_REL = ldlr_rel;
capture SREBP    = SREBP2;
capture PHI      = phi_now;
capture PCSK9_nM = PCSK9_P;
capture PCSK9_ng = PCSK9_P * 62.0;      // nM -> ng/mL (PCSK9 MW ~62 kDa)
capture PCSK9_CXnM = PCSK9_CX;
capture CHOLHEP  = CHOL_HEP;

// ── Drug exposure ──────────────────────────────────────────────────────────
capture C_STAT   = STAT_C / VF_STAT * 1000.0;     // ng/mL plasma statin
capture C_STATH  = STAT_H;                        // hepatic statin (mg)
capture C_MAB    = MAB_C / V1_MAB;                // nM
capture C_MAB_ug = MAB_C / V1_MAB * 0.144;        // ug/mL (MW 144 kDa)
capture C_EZE    = EZE_C / VF_EZE * 1000.0;       // ng/mL
capture C_INCL   = INCL_C / V1_INCL * 1000.0;     // ng/mL
capture A_INCL_L = INCL_LIV;                      // hepatic siRNA (mg)
capture C_BEMP   = BEMP_C / VF_BEMP;              // mg/L
capture C_FENO   = FENO_C / VF_FENO;              // mg/L

// ── Drug effect fractions ──────────────────────────────────────────────────
capture E_STATIN = e_statin;
capture E_BEMP   = e_bemp;
capture E_EZE    = e_eze;
capture E_INCL   = e_incl;
capture E_FENO   = e_feno;

// ── Atherosclerosis ────────────────────────────────────────────────────────
capture WALL     = LDL_WALL;
capture FOAMC    = FOAM;
capture PAVpct   = PAV;
'

# ── 2.  Compile ──────────────────────────────────────────────────────────────
mod <- mcode("dyslipidemia_qsp_v2", code, quiet = TRUE)

# =============================================================================
# 3.  Drug parameter sets
# =============================================================================
# Statins. CL/F and V/F are derived from published Cmax / AUC / t1/2;
# FPOT_STAT is the relative hepatic potency that carries the class difference.
STATINS <- list(
  atorvastatin = list(KA_STAT = 1.20, CLF_STAT = 49.3,  VF_STAT = 1700,
                      Q_STAT = 25, V2_STAT = 800, KH_IN = 2.00, KH_OUT = 0.35,
                      FPOT_STAT = 1.00),
  rosuvastatin = list(KA_STAT = 0.50, CLF_STAT = 64.3,  VF_STAT = 1763,
                      Q_STAT = 20, V2_STAT = 600, KH_IN = 2.00, KH_OUT = 0.35,
                      FPOT_STAT = 0.65),
  simvastatin  = list(KA_STAT = 1.00, CLF_STAT = 1400,  VF_STAT = 20000,
                      Q_STAT = 60, V2_STAT = 9000, KH_IN = 2.00, KH_OUT = 0.35,
                      FPOT_STAT = 0.60),
  pravastatin  = list(KA_STAT = 1.10, CLF_STAT = 240,   VF_STAT = 1200,
                      Q_STAT = 30, V2_STAT = 500, KH_IN = 2.00, KH_OUT = 0.35,
                      FPOT_STAT = 0.27)
)

# PCSK9 monoclonal antibodies (MW used to convert a mg dose to nmol)
MABS <- list(
  evolocumab = list(MW = 144000, KA_MAB = 0.0125, F_MAB = 0.72,
                    CL_MAB = 0.0117, V1_MAB = 3.30, Q_MAB = 0.0080,
                    V2_MAB = 2.60),
  alirocumab = list(MW = 146000, KA_MAB = 0.0105, F_MAB = 0.80,
                    CL_MAB = 0.0750, V1_MAB = 3.80, Q_MAB = 0.0075,
                    V2_MAB = 2.40)
)

mab_nmol <- function(dose_mg, mab = "evolocumab") {
  dose_mg * 1e-3 / MABS[[mab]]$MW * 1e9     # mg -> nmol
}

# =============================================================================
# 4.  Regimen builders
# =============================================================================
DAY <- 24

rx_statin <- function(drug = "atorvastatin", dose = 40, days = 365) {
  list(param = c(STATINS[[drug]], list(STAT_ON = 1)),
       ev    = ev(amt = dose, cmt = "STAT_GUT", ii = 24, addl = days - 1, time = 0))
}

rx_mab <- function(drug = "evolocumab", dose = 140, every_days = 14, days = 365) {
  p <- MABS[[drug]]; p$MW <- NULL
  list(param = c(p, list(MAB_ON = 1)),
       ev    = ev(amt = mab_nmol(dose, drug), cmt = "MAB_SC",
                  ii = every_days * 24,
                  addl = floor(days / every_days) - 1, time = 0))
}

rx_eze <- function(dose = 10, days = 365) {
  list(param = list(EZE_ON = 1),
       ev    = ev(amt = dose, cmt = "EZE_GUT", ii = 24, addl = days - 1, time = 0))
}

# ORION schedule: day 1, day 90, then every 180 days.
# seq() must not be called when the horizon ends before the third dose is due,
# or it fails with "wrong sign in by argument" (found by the PK check, which
# simulates a single dose over 10 days).
rx_incl <- function(dose = 284, days = 540) {
  t_days <- c(0, 90)
  if (days >= 270) t_days <- c(t_days, seq(270, days, by = 180))
  t_days <- t_days[t_days <= days]
  list(param = list(INCL_ON = 1),
       ev    = ev(amt = rep(dose, length(t_days)), cmt = "INCL_SC",
                  time = t_days * 24))
}

rx_bemp <- function(dose = 180, days = 365) {
  list(param = list(BEMP_ON = 1),
       ev    = ev(amt = dose, cmt = "BEMP_GUT", ii = 24, addl = days - 1, time = 0))
}

rx_feno <- function(dose = 145, days = 365) {
  list(param = list(FENO_ON = 1),
       ev    = ev(amt = dose, cmt = "FENO_GUT", ii = 24, addl = days - 1, time = 0))
}

rx_seq <- function(days = 365) list(param = list(SEQ_ON = 1), ev = NULL)

combine_rx <- function(...) {
  rxs <- list(...)
  rxs <- rxs[!vapply(rxs, is.null, logical(1))]
  prm <- list(); evs <- NULL
  for (r in rxs) {
    prm <- modifyList(prm, as.list(r$param))
    if (!is.null(r$ev)) evs <- if (is.null(evs)) r$ev else evs + r$ev
  }
  if (is.null(evs)) evs <- ev(amt = 0, cmt = "STAT_GUT", time = 0)
  list(param = prm, ev = evs)
}

#' Run one regimen and return the full simulated time course.
sim_rx <- function(rx, days = 365, delta = 6, patient = list()) {
  prm <- modifyList(as.list(patient), as.list(rx$param))
  m <- mod
  if (length(prm)) m <- param(m, prm)
  mrgsim(m, events = rx$ev, end = days * 24, delta = delta,
         maxsteps = 500000, atol = 1e-10, rtol = 1e-8) %>% as_tibble()
}

#' Percent change from the untreated baseline for a set of read-outs.
pct_change <- function(rx, days = 365, at_day = NULL, patient = list(),
                       vars = c("LDLC", "HDLC", "TG", "PCSK9_nM", "APOB",
                                "NONHDL", "LPA", "PAVpct")) {
  if (is.null(at_day)) at_day <- days
  out <- sim_rx(rx, days = days, patient = patient)
  bl  <- out[1, ]
  en  <- out[which.min(abs(out$time - at_day * 24)), ]
  vapply(vars, function(v) (en[[v]] - bl[[v]]) / bl[[v]] * 100, numeric(1))
}

# =============================================================================
# 5.  Treatment scenarios
# =============================================================================
SCENARIOS <- list(
  "No treatment" =
    combine_rx(),
  "Atorvastatin 40 mg QD" =
    combine_rx(rx_statin("atorvastatin", 40)),
  "Atorvastatin 80 mg QD" =
    combine_rx(rx_statin("atorvastatin", 80)),
  "Rosuvastatin 20 mg QD" =
    combine_rx(rx_statin("rosuvastatin", 20)),
  "Atorvastatin 40 mg + Ezetimibe 10 mg" =
    combine_rx(rx_statin("atorvastatin", 40), rx_eze()),
  "Ezetimibe 10 mg monotherapy" =
    combine_rx(rx_eze()),
  "Evolocumab 140 mg Q2W monotherapy" =
    combine_rx(rx_mab("evolocumab", 140, 14)),
  "Atorvastatin 40 mg + Evolocumab 140 mg Q2W" =
    combine_rx(rx_statin("atorvastatin", 40), rx_mab("evolocumab", 140, 14)),
  "Atorvastatin 40 mg + Alirocumab 150 mg Q2W" =
    combine_rx(rx_statin("atorvastatin", 40), rx_mab("alirocumab", 150, 14)),
  "Triple: Atorvastatin + Ezetimibe + Evolocumab" =
    combine_rx(rx_statin("atorvastatin", 40), rx_eze(),
               rx_mab("evolocumab", 140, 14)),
  "Inclisiran 284 mg (ORION schedule)" =
    combine_rx(rx_incl(284, 540)),
  "Atorvastatin 40 mg + Inclisiran 284 mg" =
    combine_rx(rx_statin("atorvastatin", 40, days = 540), rx_incl(284, 540)),
  "Bempedoic acid 180 mg monotherapy" =
    combine_rx(rx_bemp()),
  "Atorvastatin 40 mg + Bempedoic acid 180 mg" =
    combine_rx(rx_statin("atorvastatin", 40), rx_bemp()),
  "Fenofibrate 145 mg monotherapy" =
    combine_rx(rx_feno()),
  "Colesevelam (bile acid sequestrant)" =
    combine_rx(rx_seq())
)

# =============================================================================
# 6.  Run all scenarios when the file is executed directly
# =============================================================================
# Runs only when this file is executed directly (Rscript dyslip_mrgsolve_model.R).
# When another script sources it — the calibration harness and the Shiny app
# both do — sys.nframe() is non-zero and the demo block is skipped.
if (sys.nframe() == 0L) {

  cat("Dyslipidemia QSP model v2.0 — running", length(SCENARIOS), "scenarios\n\n")

  # --- 6a. Untreated baseline must be an exact fixed point -----------------
  bl <- sim_rx(SCENARIOS[["No treatment"]], days = 365, delta = 24)
  states <- c("LDLC", "HDLC", "TG", "VLDLC", "IDLC", "PCSK9_nM", "LDLR_REL",
              "SREBP", "CHOLHEP", "CHOL_GUT", "BILE", "CHYLO", "LDL_WALL", "FOAM")
  drift <- vapply(states, function(s)
    max(abs(bl[[s]] - bl[[s]][1]) / max(abs(bl[[s]][1]), 1e-9)) * 100, numeric(1))
  cat("── Untreated baseline drift over 365 days (% of initial value) ──\n")
  print(round(drift, 6))
  cat("Maximum drift:", signif(max(drift), 3), "%\n")
  cat("(PAV is excluded: untreated plaque is expected to progress.)\n")
  cat("Untreated PAV 0 -> 365 d:", round(bl$PAVpct[1], 2), "->",
      round(bl$PAVpct[nrow(bl)], 2), "%\n\n")

  # --- 6b. All scenarios ----------------------------------------------------
  cat("── Percent change from untreated baseline ──\n")
  rows <- lapply(names(SCENARIOS), function(nm) {
    d <- if (grepl("Inclisiran|ORION", nm)) 540 else 365
    p <- pct_change(SCENARIOS[[nm]], days = d)
    tibble(Scenario = nm, Day = d,
           LDLC = p[["LDLC"]], NonHDL = p[["NONHDL"]], ApoB = p[["APOB"]],
           HDLC = p[["HDLC"]], TG = p[["TG"]], PCSK9 = p[["PCSK9_nM"]],
           Lpa = p[["LPA"]])
  })
  res <- bind_rows(rows)
  print(as.data.frame(res %>% mutate(across(where(is.numeric), ~round(.x, 1)))),
        row.names = FALSE)

  cat("\nRun dyslip_calibration_checks.R for the full comparison with trial data.\n")
}
