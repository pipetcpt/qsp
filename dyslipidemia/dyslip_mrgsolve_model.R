# =============================================================================
# Dyslipidemia QSP Model — mrgsolve implementation (v2.0)
# 이상지질혈증 정량적 시스템 약리학 모델
#
# v1.0 (2026-06-17) was replaced on 2026-12-18 after validation
# (see dyslip_validation_report.md). v2.0 is a full rebuild:
#   * ONE time unit (days) for PK and PD.
#   * The untreated reference patient is an exact steady state: every derived
#     rate constant is solved in $MAIN from the baseline values, and the
#     whole-body cholesterol balance closes (synthesis + diet = faecal neutral
#     sterol + bile acid loss).
#   * Phenotypes (FH, PCSK9 gain-of-function, hypertriglyceridaemia, ...) are
#     set by multipliers and equilibrated with dyslip_init() before dosing.
#
# Structure (31 ODEs)
#   Drug PK (17)
#     ATV_GUT ATV_C          atorvastatin (mg)        - oral, 1-cpt, F 0.14
#     ROS_GUT ROS_C          rosuvastatin (mg)        - oral, 1-cpt, F 0.20
#     EZE_GUT EZE_C          total ezetimibe (mg)     - oral, t1/2 22 h
#     BA_GUT  BA_C           bempedoic acid (mg)      - oral, t1/2 21 h
#     FEN_GUT FEN_C          fenofibric acid (mg)     - oral, t1/2 20 h
#     MAB_SC MAB_C MAB_P     anti-PCSK9 mAb (mg)      - SC, 2-cpt (evolocumab
#                                                     default; alirocumab by
#                                                     parameter set)
#     CPLX                   PCSK9-mAb complex (nM)   - target-mediated disposition
#     INC_SC INC_PL INC_LIV  inclisiran (mg)          - SC -> plasma -> hepatic
#                                                     RISC-loaded pool
#   Hepatic cholesterol / SREBP-2 axis (4)
#     CH      hepatic regulatory cholesterol pool (mg)
#     HMGCR   HMG-CoA reductase protein (relative)
#     LDLR    hepatic LDL receptor (relative)
#     PCSK9M  PCSK9 mRNA (relative)
#   Plasma (6)
#     PCSK9   free plasma PCSK9 (nM)
#     VLDL    VLDL-C (mg/dL)      IDL  IDL-C (mg/dL)
#     LDL     LDL-C (mg/dL)       HDL  HDL-C (mg/dL)
#     LPA     Lp(a) (nmol/L)
#   Arterial wall and outcome (4)
#     LDLW    intimal LDL exposure (mg/dL, 30-day lag)
#     PAV     percent atheroma volume (IVUS, %)
#     LDLX    effective LDL for event risk (mg/dL, 1-year lag)
#     CUMH    cumulative MACE hazard (-)
#
# Calibration (see dyslip_validation_checks.R: 71 checks)
#   Statin dose-response      STELLAR (Jones 2003)  ATV 10/20/40/80, ROS 10/20/40
#   Statin -> PCSK9 +34 %     Careskey 2008 (atorvastatin 40 mg)
#   Ezetimibe absorption -54% Sudhop 2002;  LDL -18.6 % (Pandor 2009 meta)
#   Bempedoic acid            CLEAR Serenity / CLEAR Harmony / Ballantyne 2020
#   Evolocumab                FOURIER -59 %, single-dose Cmax/AUC (label)
#   Inclisiran                ORION-10/11 day-510 LDL and PCSK9
#   Fenofibrate               FIELD lipid changes
#   IVUS PAV                  REVERSAL, ASTEROID, SATURN, GLAGOV (fit)
#   Event risk                CTT 22 % per mmol/L (fixed); FOURIER / IMPROVE-IT
#                             are out-of-sample checks
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

dyslip_code <- '
$PROB Dyslipidemia QSP model v2.0 (time unit: day)

$PARAM
// ---- Reference untreated patient (primary hypercholesterolaemia) --------
LDL0 = 160      // mg/dL  baseline LDL-C
IDL0 = 15       // mg/dL  baseline IDL-C
VLDL0 = 25      // mg/dL  baseline VLDL-C
HDL0 = 45       // mg/dL  baseline HDL-C
P0 = 4.0        // nM     free PCSK9 (~290 ng/mL, MW 72 kDa)
LPA0 = 50       // nmol/L Lp(a)
CH0 = 3000      // mg     hepatic regulatory cholesterol pool
TGX = 10        // mg/dL  TG not carried in VLDL/IDL (fasting chylomicron remnants etc)

// ---- Lipoprotein kinetics ----------------------------------------------
FCR_LDL = 0.35  // 1/d    LDL fractional catabolic rate (apoB kinetics)
F_REC = 0.80    // -      receptor-mediated share of LDL clearance
F_CETP = 0.30   // -      share of LDL-C appearance supplied by CETP from HDL
F_HL = 0.60     // -      share of IDL converted to LDL (rest taken up by LDLR)
F_VDIR = 0.30   // -      share of VLDL removed directly by LDLR (statin TG -20 %)
J_SRBI0 = 10    // mg/dL/d HDL-C selective uptake by SR-BI at baseline
Q_TG_HDL = 0.4  // -      HDL catabolism sensitivity to TG (CETP/HL exchange)

// ---- Hepatic cholesterol balance (mg/d) --------------------------------
VPL = 30        // dL     plasma volume
FSYN0 = 600     // mg/d   SREBP-responsive hepatic de novo synthesis (fit range 600-1200)
DIET = 300      // mg/d   dietary cholesterol
FABS0 = 0.50    // -      fractional cholesterol absorption
JBA0 = 400      // mg/d   bile-acid synthesis (CYP7A1)
V_EXP = 0.5     // -      VLDL secretion sensitivity to hepatic cholesterol

// ---- SREBP-2 regulation ------------------------------------------------
G_SREBP = 10     // -      SREBP activity = (CH0/CH)^G_SREBP (tight hepatic sterol homeostasis)
EXP_HMG = 2.284  // -      HMGCR induction exponent                (fit: STELLAR + ezetimibe)
EXP_LDLR = 0.6724 // -     LDLR transcription exponent            (fit: STELLAR)
EXP_PCSK9 = 0.3160 // -    PCSK9 transcription exponent           (fit: Careskey 2008)
K_HMG = 2.0     // 1/d    HMGCR protein turnover (t1/2 8 h)
K_LDLR = 2.0    // 1/d    LDLR turnover (t1/2 8 h)
F_PD = 0.4563     // -      PCSK9-directed share of LDLR degradation  (fit: FOURIER)
K_PM = 2.0      // 1/d    PCSK9 mRNA turnover
K_P = 2.0       // 1/d    free PCSK9 elimination (t1/2 8 h)
A_LPA = 0.2155    // -      Lp(a) production sensitivity to PCSK9 (fit: FOURIER Lp(a) -27 %)
K_LPA = 0.198   // 1/d    Lp(a) turnover (t1/2 3.5 d)

// ---- Phenotype multipliers (1 = reference) ------------------------------
LDLR_CAP = 1    // LDLR capacity (heterozygous FH ~0.5)
PCSK9_GOF = 1   // PCSK9 activity on LDLR (gain-of-function >1)
VLDL_MULT = 1   // hepatic VLDL secretion (insulin resistance, high TG >1)
LPA_MULT = 1    // apo(a) production (LPA genotype)

// ---- Atorvastatin (Lennernas 2003) -------------------------------------
KA_ATV = 24     // 1/d
F_ATV = 0.14
V_ATV = 381     // L
KE_ATV = 0.832  // 1/d   HMG-CoA inhibitory activity t1/2 20 h
EC50_ATV = 0.4574 // ng/mL (fit: STELLAR)
// ---- Rosuvastatin (Martin 2003) ----------------------------------------
KA_ROS = 8      // 1/d   Tmax 3-5 h
F_ROS = 0.20
V_ROS = 500     // L     apparent (Cmax 6.06 ng/mL after 20 mg, Martin 2003)
KE_ROS = 0.876  // 1/d   t1/2 19 h
EC50_ROS = 0.1308 // ng/mL (fit: STELLAR)
// ---- Shared statin effect on HMGCR activity ------------------------------
IMAX_ST = 0.9824 // -    (fit)
H_ST = 0.9262    // -     Hill (fit)

// ---- Ezetimibe (Kosoglou 2005) -----------------------------------------
KA_EZE = 12     // 1/d
V_EZE = 150     // L     apparent
KE_EZE = 0.756  // 1/d   t1/2 22 h (enterohepatic recycling)
IMAX_EZE = 0.65 // -     max inhibition of fractional absorption
EC50_EZE = 12 // ng/mL (fit: Sudhop 2002 -54 %)

// ---- Bempedoic acid ----------------------------------------------------
KA_BA = 8       // 1/d
V_BA = 18       // L     apparent
KE_BA = 0.792   // 1/d   t1/2 21 h
IMAX_BA = 0.730  // -     max ACL-mediated reduction of hepatic synthesis flux
EC50_BA = 3   // mg/L  (fit: CLEAR Serenity)

// ---- Fenofibric acid ---------------------------------------------------
KA_FEN = 6      // 1/d
V_FEN = 30      // L
KE_FEN = 0.832  // 1/d   t1/2 20 h
EC50_FEN = 3.0  // mg/L
A_FEN_LPL = 0.2254 // -     max increase in lipolysis (LPL activity, apoC-III down)
B_FEN_VS = 0.3568 // -     max reduction in VLDL secretion
C_FEN_HDL = 0.0275 // -    max increase in HDL production (apoA-I)
A_ST_HDL = 0.08 // -     statin increase in HDL production at full inhibition

// ---- Anti-PCSK9 mAb (evolocumab default) --------------------------------
KA_MAB = 0.32   // 1/d
F_MAB = 0.72
V1_MAB = 2.0    // L
V2_MAB = 1.5    // L
Q_MAB = 0.30    // L/d
CL_MAB = 0.265   // L/d   linear (FcRn) clearance
MW_MAB = 144000 // g/mol
KON = 86.4      // 1/(nM d)  (1e6 /M/s)
KD_MAB = 0.016  // nM    evolocumab K_D 16 pM
K_CPLX = 0.50   // 1/d   complex elimination

// ---- Inclisiran --------------------------------------------------------
KA_INC = 6      // 1/d   SC absorption (Tmax ~4 h)
KE_INC = 3.0    // 1/d   plasma elimination (t1/2 ~5.5 h)
F_LIV = 0.70    // -     share taken up by hepatocytes (ASGPR)
K_LIV = 0.00272 // 1/d   decay of RISC-loaded siRNA, t1/2 ~255 d (fit: ORION-1/3/10/11)
RMAX_INC = 106.2 // -    with EC50_INC >> hepatic load the effect is linear:
EC50_INC = 10000 // mg   R = 0.0106 per mg loaded (fit; Emax form kept for extrapolation)

// ---- Arterial wall and events -------------------------------------------
TAU_W = 30      // d     intimal LDL lag
A_PAV = 0.0151  // %PAV per year per mg/dL (fit: IVUS trials)
L0_PAV = 90.5     // mg/dL LDL-C at which PAV neither progresses nor regresses (fit)
TAU_X = 365     // d     lag between LDL lowering and full risk benefit
H0 = 0.045      // 1/yr  MACE hazard at LDL_REF (FOURIER placebo arm)
LDL_REF = 92    // mg/dL
BETA_CTT = 0.248 // per mmol/L  (-ln 0.78, CTT 2010)

$CMT ATV_GUT ATV_C ROS_GUT ROS_C EZE_GUT EZE_C BA_GUT BA_C FEN_GUT FEN_C
     MAB_SC MAB_C MAB_P CPLX INC_SC INC_PL INC_LIV

// PD states start at the reference steady state (= the $PARAM baseline values;
// check S1). Any phenotype or baseline change is equilibrated by dyslip_init().
$INIT CH = 3000, HMGCR = 1, LDLR = 1, PCSK9M = 1, PCSK9 = 4.0, VLDL = 25, IDL = 15,
      LDL = 160, HDL = 45, LPA = 50, LDLW = 160, PAV = 40, LDLX = 160, CUMH = 0

$MAIN
// ---- Steady-state algebra for the reference patient ---------------------
double LDLPROD = FCR_LDL * LDL0;                    // mg/dL/d LDL-C appearance
double KR0  = F_REC * FCR_LDL;                      // receptor clearance at LDLR = 1
double KNR  = (1.0 - F_REC) * FCR_LDL;
double KC   = F_CETP * LDLPROD / HDL0;              // CETP HDL->LDL
double KHL  = (1.0 - F_CETP) * LDLPROD / IDL0;      // IDL->LDL
double FV   = (1.0 - F_CETP) * LDLPROD / F_HL;      // VLDL->IDL lipolysis flux
double KRI0 = (FV - (1.0 - F_CETP) * LDLPROD) / IDL0;
double JV0  = FV / (1.0 - F_VDIR);                  // VLDL-C secretion mg/dL/d
double KL   = FV / VLDL0;
double KRV0 = F_VDIR * JV0 / VLDL0;
double KS   = J_SRBI0 / HDL0;
double FPER = (KC + KS) * HDL0 - KNR * LDL0;        // efflux beyond NR-LDL uptake; total peripheral
                                                    // efflux is held constant (peripheral SREBP homeostasis)
double JBIL0 = (FSYN0 + FABS0 * DIET
               + VPL * (KR0 * LDL0 + KRI0 * IDL0 + KRV0 * VLDL0 + KS * HDL0)
               - VPL * JV0 - JBA0) / (1.0 - FABS0);
double KBIL = JBIL0 / CH0;
double KBA  = JBA0 / CH0;
double TG0  = 5.0 * VLDL0 + IDL0 + TGX;
double KOFF = KD_MAB * KON;


F_ATV_GUT = F_ATV;
F_ROS_GUT = F_ROS;
F_MAB_SC = F_MAB;

$ODE
// ---- Drug PK ------------------------------------------------------------
dxdt_ATV_GUT = -KA_ATV * ATV_GUT;
dxdt_ATV_C   =  KA_ATV * ATV_GUT - KE_ATV * ATV_C;
dxdt_ROS_GUT = -KA_ROS * ROS_GUT;
dxdt_ROS_C   =  KA_ROS * ROS_GUT - KE_ROS * ROS_C;
dxdt_EZE_GUT = -KA_EZE * EZE_GUT;
dxdt_EZE_C   =  KA_EZE * EZE_GUT - KE_EZE * EZE_C;
dxdt_BA_GUT  = -KA_BA * BA_GUT;
dxdt_BA_C    =  KA_BA * BA_GUT - KE_BA * BA_C;
dxdt_FEN_GUT = -KA_FEN * FEN_GUT;
dxdt_FEN_C   =  KA_FEN * FEN_GUT - KE_FEN * FEN_C;

double C_ATV = ATV_C / V_ATV * 1000.0;   // ng/mL
double C_ROS = ROS_C / V_ROS * 1000.0;   // ng/mL
double C_EZE = EZE_C / V_EZE * 1000.0;   // ng/mL
double C_BA  = BA_C / V_BA;              // mg/L
double C_FEN = FEN_C / V_FEN;            // mg/L

double U_ST = C_ATV / EC50_ATV + C_ROS / EC50_ROS;
if (U_ST < 0) U_ST = 0;
double I_ST  = IMAX_ST * pow(U_ST, H_ST) / (1.0 + pow(U_ST, H_ST));
double I_EZE = IMAX_EZE * C_EZE / (EC50_EZE + C_EZE);
double I_BA  = IMAX_BA * C_BA / (EC50_BA + C_BA);
double E_FEN = C_FEN / (EC50_FEN + C_FEN);

// anti-PCSK9 mAb: 2-compartment PK + binding to free PCSK9 (nM)
double C_MAB  = MAB_C / V1_MAB * 1.0e6 / MW_MAB;           // nM
double JBIND  = KON * C_MAB * PCSK9 - KOFF * CPLX;          // nM/d
dxdt_MAB_SC = -KA_MAB * MAB_SC;
dxdt_MAB_C  =  KA_MAB * MAB_SC - (CL_MAB + Q_MAB) / V1_MAB * MAB_C
               + Q_MAB / V2_MAB * MAB_P - JBIND * V1_MAB * MW_MAB / 1.0e6;
dxdt_MAB_P  =  Q_MAB / V1_MAB * MAB_C - Q_MAB / V2_MAB * MAB_P;
dxdt_CPLX   =  JBIND - K_CPLX * CPLX;

// inclisiran
dxdt_INC_SC  = -KA_INC * INC_SC;
dxdt_INC_PL  =  KA_INC * INC_SC - KE_INC * INC_PL;
dxdt_INC_LIV =  F_LIV * KE_INC * INC_PL - K_LIV * INC_LIV;
double R_INC = RMAX_INC * INC_LIV / (EC50_INC + INC_LIV);

// ---- Hepatic SREBP-2 axis -------------------------------------------------
double CHp = CH > 1.0 ? CH : 1.0;
double S   = pow(CH0 / CHp, G_SREBP);
dxdt_HMGCR  = K_HMG * (pow(S, EXP_HMG) - HMGCR);
double PFR  = (PCSK9 > 0 ? PCSK9 : 0) / P0;                 // free PCSK9 / baseline
dxdt_LDLR   = K_LDLR * (LDLR_CAP * pow(S, EXP_LDLR)
              - LDLR * ((1.0 - F_PD) + F_PD * PCSK9_GOF * PFR));
dxdt_PCSK9M = K_PM * (pow(S, EXP_PCSK9) - PCSK9M * (1.0 + R_INC));
dxdt_PCSK9  = K_P * P0 * PCSK9M - K_P * PCSK9 - JBIND;

// ---- Lipoproteins ---------------------------------------------------------
double TG     = 5.0 * VLDL + IDL + TGX;
double TGr    = TG / TG0 > 0.05 ? TG / TG0 : 0.05;
double JV     = JV0 * VLDL_MULT * pow(CHp / CH0, V_EXP) * (1.0 - B_FEN_VS * E_FEN);
double LPLx   = 1.0 + A_FEN_LPL * E_FEN;
double KSe    = KS * pow(TGr, Q_TG_HDL);
double LDLRp  = LDLR > 0 ? LDLR : 0;
double HPROD  = (FPER + KNR * LDL0) * (1.0 + A_ST_HDL * I_ST / IMAX_ST + C_FEN_HDL * E_FEN);

dxdt_VLDL = JV - KL * LPLx * VLDL - KRV0 * LDLRp * VLDL;
dxdt_IDL  = KL * LPLx * VLDL - (KHL + KRI0 * LDLRp) * IDL;
dxdt_LDL  = KHL * IDL + KC * HDL - (KR0 * LDLRp + KNR) * LDL;
dxdt_HDL  = HPROD - (KC + KSe) * HDL;
dxdt_LPA  = K_LPA * LPA0 * LPA_MULT * (1.0 + A_LPA * (PFR - 1.0)) - K_LPA * LPA;

// ---- Hepatic cholesterol pool (mg) ---------------------------------------
double JSYN = FSYN0 * HMGCR * (1.0 - I_ST) * (1.0 - I_BA);
double JBIL = KBIL * CHp;
double JABS = FABS0 * (1.0 - I_EZE) * (DIET + JBIL);
double JUPT = VPL * (KR0 * LDLRp * LDL + KRI0 * LDLRp * IDL + KRV0 * LDLRp * VLDL + KSe * HDL);
dxdt_CH = JSYN + JABS + JUPT - VPL * JV - JBIL - KBA * CHp;

// ---- Arterial wall and events -------------------------------------------
dxdt_LDLW = (LDL - LDLW) / TAU_W;
dxdt_PAV  = A_PAV / 365.0 * (LDLW - L0_PAV);
dxdt_LDLX = (LDL - LDLX) / TAU_X;
dxdt_CUMH = H0 / 365.0 * exp(BETA_CTT * (LDLX - LDL_REF) / 38.67);

$TABLE
double TC     = LDL + HDL + VLDL + IDL;
capture TGc   = 5.0 * VLDL + IDL + TGX;
capture NONHDL = TC - HDL;
capture TCc   = TC;
capture LDLF  = TC - HDL - (5.0 * VLDL + IDL + TGX) / 5.0;  // Friedewald LDL-C
capture APOB  = 0.65 * (LDL + IDL) + 0.45 * VLDL + 10;      // mg/dL, approximate
capture CATV  = ATV_C / V_ATV * 1000.0;
capture CROS  = ROS_C / V_ROS * 1000.0;
capture CEZE  = EZE_C / V_EZE * 1000.0;
capture CBA   = BA_C / V_BA;
capture CFEN  = FEN_C / V_FEN;
capture CMAB  = MAB_C / V1_MAB;                              // mg/L = ug/mL
capture CINC  = INC_PL;
capture PCSK9_ng = PCSK9 * 72;                               // ng/mL free
capture PCSK9_tot_ng = (PCSK9 + CPLX) * 72;                  // ng/mL total
capture ISTc  = I_ST;
capture IEZEc = I_EZE;
capture IBAc  = I_BA;
capture EFENc = E_FEN;
capture RINCc = R_INC;
capture SREBP = S;
capture JSYNc = JSYN;
capture JABSc = JABS;
capture JBILc = JBIL;
capture JBAc  = KBA * CHp;
capture DIETc = DIET;
capture FECAL = (1.0 - FABS0 * (1.0 - I_EZE)) * (DIET + JBIL);
capture RISK  = 1.0 - exp(-CUMH);
capture HAZ   = H0 * exp(BETA_CTT * (LDLX - LDL_REF) / 38.67);
'

# -----------------------------------------------------------------------------
# Compile (cached by mrgsolve in tempdir)
# -----------------------------------------------------------------------------
dyslip_model <- function() mcode("dyslip_v2", dyslip_code, quiet = TRUE)

# Alirocumab parameter set (overrides the mAb block)
ALIROCUMAB <- list(KA_MAB = 0.25, F_MAB = 0.85, V1_MAB = 3.3, CL_MAB = 0.20,
                   MW_MAB = 146000, KD_MAB = 0.58)

# Phenotype presets for the Shiny app and the checks
PHENOTYPES <- list(
  "Primary hypercholesterolaemia (reference)" = list(),
  "Heterozygous FH (LDLR 50 %)"             = list(LDLR_CAP = 0.5),
  "PCSK9 gain-of-function"                  = list(PCSK9_GOF = 2.0),
  "Mixed dyslipidaemia (VLDL x2)"           = list(VLDL_MULT = 2.0),
  "High Lp(a) (x4)"                         = list(LPA_MULT = 4.0),
  "Mild hypercholesterolaemia"              = list(VLDL_MULT = 0.8)
)

# Equilibrate a phenotype off-drug and return a model with that steady state
# as its initial condition (time 0 = start of treatment).
dyslip_init <- function(mod, pars = list(), years = 5) {
  if (length(pars) == 0) return(mod)
  m <- param(mod, pars)
  o <- mrgsim(m, end = years * 365, delta = years * 365, output = "df")
  last <- o[nrow(o), ]
  st <- names(init(m))
  ini <- as.list(unlist(last[st]))
  ini$CUMH <- 0
  ini$PAV <- 40
  ini$LDLX <- last$LDL
  ini$LDLW <- last$LDL
  init(m, ini)
}

# -----------------------------------------------------------------------------
# Dosing regimens (time in days, doses in mg)
# -----------------------------------------------------------------------------
dose_regimen <- function(drug, dose, days) {
  switch(drug,
    atorvastatin   = ev(amt = dose, cmt = "ATV_GUT", ii = 1, addl = days - 1),
    rosuvastatin   = ev(amt = dose, cmt = "ROS_GUT", ii = 1, addl = days - 1),
    ezetimibe      = ev(amt = dose, cmt = "EZE_GUT", ii = 1, addl = days - 1),
    bempedoic      = ev(amt = dose, cmt = "BA_GUT",  ii = 1, addl = days - 1),
    fenofibrate    = ev(amt = dose, cmt = "FEN_GUT", ii = 1, addl = days - 1),
    evolocumab_q2w = ev(amt = dose, cmt = "MAB_SC", ii = 14, addl = floor((days - 1) / 14)),
    evolocumab_qm  = ev(amt = dose, cmt = "MAB_SC", ii = 28, addl = floor((days - 1) / 28)),
    alirocumab_q2w = ev(amt = dose, cmt = "MAB_SC", ii = 14, addl = floor((days - 1) / 14)),
    inclisiran     = {
      t <- c(0, 90, if (days > 270) seq(270, days, by = 180)); t <- t[t < days]
      ev(amt = dose, cmt = "INC_SC", time = t)
    },
    stop("unknown drug ", drug))
}

# Treatment scenarios: list of (drug, dose)
SCENARIOS <- list(
  "1. No treatment"                       = list(),
  "2. Atorvastatin 40 mg"                 = list(c("atorvastatin", 40)),
  "3. Rosuvastatin 20 mg"                 = list(c("rosuvastatin", 20)),
  "4. Atorvastatin 40 + ezetimibe 10"     = list(c("atorvastatin", 40), c("ezetimibe", 10)),
  "5. Atorvastatin 40 + evolocumab Q2W"   = list(c("atorvastatin", 40), c("evolocumab_q2w", 140)),
  "6. Atorvastatin 40 + alirocumab 150 Q2W" = list(c("atorvastatin", 40), c("alirocumab_q2w", 150)),
  "7. Atorvastatin 40 + inclisiran"       = list(c("atorvastatin", 40), c("inclisiran", 284)),
  "8. Atorvastatin 40 + bempedoic acid"   = list(c("atorvastatin", 40), c("bempedoic", 180)),
  "9. Statin intolerant: bempedoic + ezetimibe" = list(c("bempedoic", 180), c("ezetimibe", 10)),
  "10. Triple: rosuva 20 + eze + evolocumab" = list(c("rosuvastatin", 20), c("ezetimibe", 10), c("evolocumab_q2w", 140)),
  "11. Atorvastatin 40 + fenofibrate 145" = list(c("atorvastatin", 40), c("fenofibrate", 145)),
  "12. Evolocumab monotherapy"            = list(c("evolocumab_q2w", 140))
)

scenario_events <- function(sc, days) {
  if (length(sc) == 0) return(NULL)
  evs <- lapply(sc, function(d) dose_regimen(d[1], as.numeric(d[2]), days))
  Reduce(`+`, evs)
}

# Run one scenario. 'pheno' = phenotype parameter list.
run_scenario <- function(mod, sc, days = 365, pheno = list(), delta = 1, extra = list()) {
  m <- dyslip_init(mod, pheno)
  usesAli <- any(vapply(sc, function(d) d[1] == "alirocumab_q2w", logical(1)))
  if (usesAli) m <- param(m, ALIROCUMAB)
  if (length(extra)) m <- param(m, extra)
  e <- scenario_events(sc, days)
  if (is.null(e)) mrgsim(m, end = days, delta = delta, output = "df")
  else mrgsim(m, events = e, end = days, delta = delta, output = "df")
}

# Mean over the last 'win' days of a column (trough-to-peak averaging for
# daily oral and Q2W SC regimens)
tail_mean <- function(out, col, t_end, win = 28) {
  mean(out[[col]][out$time > t_end - win & out$time <= t_end])
}

# -----------------------------------------------------------------------------
# Stand-alone run: 12 scenarios over 1 year
# -----------------------------------------------------------------------------
if (sys.nframe() == 0) {
  mod <- dyslip_model()
  res <- lapply(names(SCENARIOS), function(nm) {
    o <- run_scenario(mod, SCENARIOS[[nm]], days = 365)
    data.frame(scenario = nm,
               LDL = tail_mean(o, "LDL", 365), HDL = tail_mean(o, "HDL", 365),
               TG = tail_mean(o, "TGc", 365), PCSK9 = tail_mean(o, "PCSK9_ng", 365),
               LPA = tail_mean(o, "LPA", 365), dPAV = o$PAV[nrow(o)] - 40)
  })
  res <- do.call(rbind, res)
  res$LDL_pct <- round(100 * (res$LDL / 160 - 1), 1)
  print(res, digits = 3, row.names = FALSE)
}
