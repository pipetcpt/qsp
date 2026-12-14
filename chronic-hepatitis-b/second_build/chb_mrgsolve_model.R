## =====================================================================
## Chronic Hepatitis B (CHB) — mrgsolve QSP model, v2
## 만성 B형 간염 QSP 모델 v2
##
## v2 was rebuilt on 2026-12-14 during the scheduled validation (see
## chb_validation_report.md). v1 (2026-06-18) did not compile. Patched, an
## untreated patient cleared HBV within 28 days, all six arms were identical,
## and daily doses fired every 24 days (an hour/day mix-up).
##
## Time unit: DAY for every state (PK and disease).
##
## 26 ODE compartments
##   PK (13):       ETV_GUT ETV_C ETV_P ETV_E | TFV_GUT TAF_GUT TFV_C TFV_P TFV_E |
##                  PEG_SC PEG_C | KD_SC KD_LIV
##   Virus/host (10): H I C R V S Z EAG E X
##   Clinical (3):  ALT FIB CHCC
##
## Exact chronic steady state
##   Each virtual patient is defined by set-point targets
##   (V0, I0, S0, FZ, EA0, E0, X0). $MAIN solves the infection, production
##   and immune constants (BETA, PV, AC, AZ, AE, PHIZ, KAMP, KRP, KX, KPE)
##   that make those targets an exact fixed point of the virus/host ODEs.
##   The uninfected state (I = V = S = Z = 0, H = 1 - D0/RPRO) is also an
##   exact fixed point. Fibrosis and HCC hazard are not at steady state:
##   they are the slow natural-history outputs, calibrated to REVEAL.
##
## Calibration (chb_calibrate.R -> chb_calibration_output.txt)
##   Tsiang 1999 (PMID 10347131): virion t1/2 1.1 d; infected-cell t1/2 18 d
##   Chang 2006 (16525137): ETV HBeAg+ wk48 HBV DNA <300 copies 67 %, HBeAg seroconversion 21 %
##   Lai 2006 (16525138):   ETV HBeAg- wk48 <300 copies 90 %
##   Lau 2005 (15987917):   Peg-IFN HBeAg+ HBeAg seroconversion at wk72 32 %
##   Hou 2024 (39774313):   xalnesiran 100 mg + NA HBsAg loss 7 %; NA alone 0 %
##   Chen 2006 (16391218), Iloeje 2006 (16530509): REVEAL HCC and cirrhosis extremes
##   PK: Yan 2006 ETV (17050790); Kearney 2004 TFV (15217303); Peg-IFN label
## Held-out tests: chb_validate.R (chb_validation_anchors.csv).
## =====================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

chb_code <- '
$PROB Chronic hepatitis B QSP v2 (time in days)

$PARAM @annotated
// ---- patient set point (solved into rate constants in $MAIN) ----
V0    : 1e8    : Untreated HBV DNA set point (IU/mL)
I0    : 0.40   : Infected hepatocyte fraction at set point
S0    : 2e4    : HBsAg set point (IU/mL)
FZ    : 0.15   : Fraction of HBsAg made from integrated DNA at set point
EA0   : 300    : HBeAg set point (PEIU/mL; 0 = HBeAg-negative)
E0    : 1.0    : HBV-specific effector T-cell activity at set point (rel.)
X0    : 0.60   : T-cell exhaustion at set point (0-1)
AGE   : 35     : Age at time 0 (y)
FIB0  : 1.5    : METAVIR fibrosis at time 0 (0-4, continuous)
// ---- hepatocytes ----
RPRO  : 0.5    : Max hepatocyte proliferation (1/d)
D0    : 0.003  : Basal hepatocyte death (1/d)
KK    : 0.021875 : CTL cytolysis per unit functional E (1/d)
KC    : 0.015909 : Non-cytolytic cure per unit functional E (1/d)
XREF  : 0.85   : Reference exhaustion (functional E = E*(1-X)/(1-XREF))
NXS   : 2.0    : Hill coefficient of HBsAg-driven exhaustion
// ---- intracellular replication / virions ----
CV    : 0.63   : Virion clearance (1/d; t1/2 1.1 d, Tsiang 1999)
KRO   : 0.45   : Capsid rcDNA turnover (1/d)
LAMC  : 0.0015893 : cccDNA decay in non-dividing cells (1/d; t1/2 ~1 y)
CMAX  : 3      : cccDNA per-cell capacity relative to set point
CNEW  : 0.3    : cccDNA of a newly infected cell (rel.)
PSI   : 0.5    : cccDNA fraction lost per division
// ---- antigens ----
CS    : 0.099  : HBsAg clearance (1/d; t1/2 7 d)
CE    : 0.139  : HBeAg clearance (1/d; t1/2 5 d)
KZ0   : 0.00042845 : Integrant HBsAg pool turnover (1/d)
THZ   : 0.1837 : CTL kill of integrant-bearing cells relative to infected cells
FEC   : 1.9971 : Functional effector giving half-max clearance of integrant cells
NFE   : 2.8749 : Hill coefficient of that help threshold
// ---- adaptive immunity ----
DE    : 0.05   : Effector decay (1/d)
EMEM  : 0.03   : Memory/baseline effector level (rel.)
KA    : 0.099002 : Antigen (I*C + WZ*Z) giving half-max expansion
R0G   : 2.141  : Expansion gain at set point (saturable clonal expansion; >1)
WZ    : 0.054985 : Antigen weight of the integrant pool
KS    : 374.61 : HBsAg giving half-max exhaustion drive (IU/mL)
RX    : 0.02   : Exhaustion recovery (1/d)
KAB   : 0.61697 : Anti-HBs seroconversion gain (extra HBsAg clearance per unit FE)
SAB   : 106.03 : HBsAg (IU/mL) above which free antigen still neutralises anti-HBs
// ---- ALT / fibrosis / HCC ----
ALTN  : 22     : Normal ALT (IU/L)
AALT  : 9051.3 : ALT rise per unit cytolysis rate (IU/L per 1/d)
KALT  : 0.35   : ALT clearance (1/d; t1/2 47 h)
FPROP : 1      : Individual fibrosis susceptibility (lognormal, median 1)
KFIB  : 0.00083713 : Fibrosis progression per unit drive (1/d)
WVF   : 0.32028 : Weight of viral replication in fibrosis drive
KREG  : 0.00096003 : Fibrosis regression (1/d)
H0    : 0.00000064847 : HCC baseline hazard at age 40, F0, HBV DNA <=100 IU/mL (1/d)
BF    : 0.79571 : HCC log-hazard per METAVIR stage
BV    : 0.2029 : HCC log-hazard per log10 HBV DNA above 2
BAGE  : 0.07   : HCC log-hazard per year of age
// ---- entecavir (Yan 2006: Cmax,ss 4.2 ng/mL, Cmin,ss 0.3, effective t1/2 24 h) ----
ETV_KA : 60    : Absorption (1/d)
ETV_F  : 1.0   : Bioavailability
ETV_CL : 600   : Clearance (L/d; ~25 L/h, renal)
ETV_VC : 95    : Central volume (L)
ETV_Q  : 170   : Intercompartmental clearance (L/d)
ETV_VP : 900   : Peripheral volume (L)
ETV_KE0: 1.11  : Hepatocyte ETV-TP equilibration (1/d; t1/2 15 h)
ETV_EC : 0.012 : Effect-site EC50 (ng/mL plasma equivalent)
ETV_EM: 5.2506 : Max log10 reduction of reverse transcription
// ---- tenofovir (Kearney 2004: TDF Cmax 300 ng/mL, t1/2 17 h, TFV-DP >=60 h) ----
TFV_KA : 24    : Absorption (1/d)
TDF_F  : 0.113 : Systemic TFV (mg) per mg TDF (0.452 TFV fraction x F 0.25)
TFV_CL : 355   : Clearance (L/d)
TFV_VC : 80    : Central volume (L)
TFV_Q  : 600   : Intercompartmental clearance (L/d)
TFV_VP : 260   : Peripheral volume (L)
TFV_KE0: 0.28  : TFV-DP equilibration (1/d; t1/2 60 h)
TFV_EC : 2.0   : Effect-site EC50 (ng/mL plasma equivalent)
TFV_EM: 5.2506 : Max log10 reduction of reverse transcription
TAF_FP : 0.136 : Systemic TFV (mg) per mg TAF (~10 % of TDF exposure at 25 mg)
TAF_GL : 1.07  : Hepatic TFV-DP loading per mg TAF (effect-site ng/mL)
// ---- peginterferon alfa-2a (label: steady-state trough ~16 ng/mL, P:T 1.5-2) ----
PEG_KA : 0.30  : SC absorption (1/d)
PEG_F  : 0.84  : Bioavailability
PEG_CL : 1.10  : Clearance (L/d)
PEG_V  : 5.5   : Volume (L)
PEG_EC : 8.0   : EC50 (ng/mL)
PEG_TX: 0.73763 : Max inhibition of cccDNA transcription
PEG_IM: 1.919  : Max stimulation of effector expansion
PEG_DG : 0.012 : Max cccDNA degradation (1/d)
// ---- transcript knock-down agent (GalNAc-siRNA default; ASO via overrides) ----
KD_KA  : 3.0   : SC depot to liver (1/d)
KD_KEL : 0.023 : Liver loss (1/d; t1/2 ~30 d)
KD_EC : 10.679 : Liver amount for half-max knock-down (mg)
KD_IM  : 0.995 : Max knock-down of HBV transcripts
KD_IMM : 0.0   : Immune stimulation by the agent (fraction of PEG_IM)
// ---- switches ----
FREEZE : 0     : 1 = hold FIB and CHCC fixed (burn-in)

$CMT @annotated
ETV_GUT : ETV gut (mg)
ETV_C   : ETV central (mg)
ETV_P   : ETV peripheral (mg)
ETV_E   : ETV-TP effect site (ng/mL equiv)
TFV_GUT : TDF gut (mg)
TAF_GUT : TAF gut (mg)
TFV_C   : TFV central (mg)
TFV_P   : TFV peripheral (mg)
TFV_E   : TFV-DP effect site (ng/mL equiv)
PEG_SC  : Peg-IFN SC depot (ug)
PEG_C   : Peg-IFN central (ug)
KD_SC   : Knock-down agent SC depot (mg)
KD_LIV  : Knock-down agent in liver (mg)
H       : Uninfected hepatocytes (fraction of liver)
I       : Infected hepatocytes (fraction of liver)
C       : cccDNA per infected cell (rel. to set point)
R       : Capsid rcDNA per infected cell (rel.)
V       : Serum HBV DNA (IU/mL)
S       : Serum HBsAg (IU/mL)
Z       : Integrated-DNA HBsAg pool (rel. to set point)
EAG     : Serum HBeAg (PEIU/mL)
E       : HBV-specific effector T cells (rel.)
X       : T-cell exhaustion (0-1)
ALT     : Serum ALT (IU/L)
FIB     : METAVIR fibrosis (0-4, continuous)
CHCC    : Cumulative HCC hazard

$MAIN
F_ETV_GUT = ETV_F;
F_TFV_GUT = TDF_F;
F_PEG_SC  = PEG_F;

// ---------- solve the chronic set point ----------
double INFD = (V0 > 0 && I0 > 0) ? 1.0 : 0.0;
double FE0  = E0*(1.0-X0)/(1.0-XREF);         // functional effector at set point
double LL   = KK*FE0*I0*INFD;
double DISC = (RPRO-D0)*(RPRO-D0) - 4.0*RPRO*LL;
if(DISC < 0) DISC = 0;
double TOT0 = ((RPRO-D0) + sqrt(DISC))/(2.0*RPRO);
double G0   = RPRO*(1.0-TOT0) - D0;
double HS   = TOT0 - I0*INFD;
double BETA = INFD*(G0*HS + KC*FE0*I0)/(V0*HS + 1e-300);
double INF0 = INFD*BETA*V0*HS/(I0 + 1e-300);
double PV   = INFD*CV*V0/(I0 + 1e-300);
double KAMP = (LAMC + PSI*RPRO*(1.0-TOT0) + INF0*(1.0-CNEW))/(1.0-1.0/CMAX);
double KRP  = KRO + INF0;
double ABC0 = KAB*FE0*SAB/(S0 + SAB);         // anti-HBs activity at set point
double CSE0 = CS*(1.0 + ABC0);
double AC   = INFD*(1.0-FZ)*CSE0*S0/(I0 + 1e-300);
double AZ   = INFD*FZ*CSE0*S0;
// Clearance of integrant-bearing hepatocytes needs recovered T-cell help, so it
// is a threshold function of the functional effector level. This makes HBsAg
// loss all-or-none, as it is clinically (Hadziyannis 2012, Yuen 2022).
double ZK0  = KZ0 + THZ*KK*FE0*pow(FE0, NFE)/(pow(FE0, NFE) + pow(FEC, NFE));
double PHIZ = INFD*ZK0/(BETA*V0*HS + 1e-300);
double AE   = INFD*CE*EA0/(I0 + 1e-300);
double FS0  = pow(S0, NXS)/(pow(S0, NXS) + pow(KS, NXS));
double KX   = INFD*RX*X0/(FS0*(1.0-X0) + 1e-300);
double A0   = I0 + WZ;                         // I*C + WZ*Z at set point (C = Z = 1)
double EK   = E0/(R0G - 1.0);                // expansion saturation level
double KPE  = INFD*DE*(E0 - EMEM)*R0G/(E0*A0/(A0+KA)*(1.0-X0) + 1e-300);
double ALT0 = ALTN + AALT*KK*FE0*I0*INFD;

if(NEWIND <= 1) {
  H_0 = HS; I_0 = I0*INFD; C_0 = INFD; R_0 = INFD;
  V_0 = V0*INFD; S_0 = S0*INFD; Z_0 = INFD; EAG_0 = EA0*INFD;
  E_0 = INFD > 0 ? E0 : EMEM; X_0 = X0*INFD; ALT_0 = ALT0; FIB_0 = FIB0;
}

$ODE
// ---------- PK ----------
dxdt_ETV_GUT = -ETV_KA*ETV_GUT;
dxdt_ETV_C   =  ETV_KA*ETV_GUT - (ETV_CL+ETV_Q)/ETV_VC*ETV_C + ETV_Q/ETV_VP*ETV_P;
dxdt_ETV_P   =  ETV_Q/ETV_VC*ETV_C - ETV_Q/ETV_VP*ETV_P;
double CETV  =  1000.0*ETV_C/ETV_VC;
dxdt_ETV_E   =  ETV_KE0*(CETV - ETV_E);

dxdt_TFV_GUT = -TFV_KA*TFV_GUT;
dxdt_TAF_GUT = -TFV_KA*TAF_GUT;
dxdt_TFV_C   =  TFV_KA*TFV_GUT + TFV_KA*TAF_FP*TAF_GUT
               - (TFV_CL+TFV_Q)/TFV_VC*TFV_C + TFV_Q/TFV_VP*TFV_P;
dxdt_TFV_P   =  TFV_Q/TFV_VC*TFV_C - TFV_Q/TFV_VP*TFV_P;
double CTFV  =  1000.0*TFV_C/TFV_VC;
dxdt_TFV_E   =  TFV_KE0*(CTFV - TFV_E) + TFV_KA*TAF_GL*TAF_GUT;

dxdt_PEG_SC  = -PEG_KA*PEG_SC;
dxdt_PEG_C   =  PEG_KA*PEG_SC - PEG_CL/PEG_V*PEG_C;
double CPEG  =  PEG_C/PEG_V;                     // ug/L = ng/mL

dxdt_KD_SC   = -KD_KA*KD_SC;
dxdt_KD_LIV  =  KD_KA*KD_SC - KD_KEL*KD_LIV;

// ---------- drug effects ----------
double LRE   = ETV_EM*ETV_E/(ETV_E + ETV_EC);     // log10 reduction (ETV)
double LRT   = TFV_EM*TFV_E/(TFV_E + TFV_EC);     // log10 reduction (TFV)
double ONEME = pow(10.0, -(LRE + LRT));          // 1 - NUC efficacy (Bliss)
double FPEG  = CPEG/(CPEG + PEG_EC);
double TX    = PEG_TX*FPEG;                      // cccDNA transcription block
double KDF   = KD_IM*KD_LIV/(KD_LIV + KD_EC);    // transcript knock-down
double IM    = PEG_IM*FPEG + KD_IMM*PEG_IM*KDF/KD_IM;
double DG    = PEG_DG*FPEG;

// ---------- hepatocytes ----------
double TOT   = H + I;
double DIV   = RPRO*(1.0 - TOT);
double FE    = E*(1.0 - X)/(1.0 - XREF);       // functional effector
double KAP   = KC*FE;
double NEWI  = BETA*V*H;
dxdt_H = DIV*H - D0*H - NEWI + KAP*I;
dxdt_I = DIV*I - D0*I - KK*FE*I - KAP*I + NEWI;

// ---------- intracellular ----------
double INFL  = NEWI/(I + 1e-10);
dxdt_C = KAMP*R*(1.0 - C/CMAX) - (LAMC + PSI*DIV + DG)*C - INFL*(C - CNEW);
dxdt_R = KRP*C*ONEME*(1.0-TX)*(1.0-KDF) - (KRO + INFL)*R;

// ---------- serum markers ----------
dxdt_V   = PV*I*R - CV*V;
// Anti-HBs appears only when the antigen load is low and the HBV-specific
// response has recovered (Hadziyannis 2012, Chu 2010): immune-complex
// clearance then accelerates HBsAg disappearance.
double ABC  = KAB*FE*SAB/(S + SAB);
dxdt_S   = (AC*I*C*(1.0-TX) + AZ*Z)*(1.0-KDF) - CS*(1.0 + ABC)*S;
double ZKILL = KZ0 + THZ*KK*FE*pow(FE, NFE)/(pow(FE, NFE) + pow(FEC, NFE));
dxdt_Z   = PHIZ*NEWI - ZKILL*Z;
dxdt_EAG = AE*I*C*(1.0-TX)*(1.0-KDF) - CE*EAG;

// ---------- adaptive immunity ----------
double ANT = I*C + WZ*Z;
dxdt_X = KX*pow(S, NXS)/(pow(S, NXS) + pow(KS, NXS))*(1.0 - X) - RX*X;
dxdt_E = DE*EMEM + KPE*E/(1.0 + E/EK)*ANT/(ANT + KA)*(1.0 - X)*(1.0 + IM) - DE*E;

// ---------- clinical ----------
double LV    = log10(V + 1.0);
double VEX   = LV > 2.0 ? LV - 2.0 : 0.0;
dxdt_ALT = KALT*(ALTN + AALT*KK*FE*I - ALT);
double DRV   = (ALT > ALTN ? (ALT - ALTN)/ALTN : 0.0) + WVF*VEX;
dxdt_FIB  = (1.0-FREEZE)*(FPROP*KFIB*DRV*(4.0 - FIB) - KREG*FIB/(1.0 + DRV));
double AGEN  = AGE + SOLVERTIME/365.25;
dxdt_CHCC = (1.0-FREEZE)*H0*exp(BAGE*(AGEN-40.0) + BF*FIB + BV*VEX);

$TABLE
double LOGV   = log10(V > 1e-3 ? V : 1e-3);
double LOGS   = log10(S > 1e-4 ? S : 1e-4);
double LOGE   = log10(EAG > 1e-4 ? EAG : 1e-4);
double CETVo  = 1000.0*ETV_C/ETV_VC;
double CTFVo  = 1000.0*TFV_C/TFV_VC;
double CPEGo  = PEG_C/PEG_V;
double NUCLOG = ETV_EM*ETV_E/(ETV_E+ETV_EC) + TFV_EM*TFV_E/(TFV_E+TFV_EC);
double KDo    = KD_IM*KD_LIV/(KD_LIV + KD_EC);
double CCCT   = I*C;
double PHCC   = 1.0 - exp(-CHCC);
double TOTo   = H + I;
$CAPTURE LOGV LOGS LOGE CETVo CTFVo CPEGo NUCLOG KDo CCCT PHCC TOTo
'

chb_mod <- mcode("chb_v2", chb_code, quiet = TRUE) %>%
  update(atol = 1e-10, rtol = 1e-7, maxsteps = 1e6)

## ---------------------------------------------------------------------
## Constants and helpers
## ---------------------------------------------------------------------
COPIES_PER_IU <- 5.82    # Roche COBAS conversion used by the trials cited
LLOQ_300C     <- 300 / COPIES_PER_IU   # 51.5 IU/mL (Chang 2006 / Lai 2006 PCR)
LLOQ_400C     <- 400 / COPIES_PER_IU   # 68.7 IU/mL (Marcellin 2008)
HBEAG_LOSS    <- 0.3     # PEIU/mL (~1 S/CO qualitative cut-off; assumption)
HBSAG_LOSS    <- 0.05    # IU/mL

## Virtual-population generator --------------------------------------
## pheno: "eplus"  HBeAg-positive immune-active (Chang 2006 / Lau 2005 like)
##        "eneg"   HBeAg-negative chronic hepatitis (Lai 2006 / Marcellin 2004 like)
##        "reveal" community cohort, mostly HBeAg-negative, mixed viral load
chb_pop_par <- list(
  E_MED = 0.7851,  E_SD = 0.6389,    # effector activity (lognormal; fitted)
  X_EPLUS = 0.8635, X_ENEG = 0.9608, # exhaustion set point medians (fitted)
  ALTN_SD = 0.8552,                # spread of the non-HBV ALT floor
  FPROP_SD = 2.084                  # spread of fibrosis susceptibility
)

chb_vp <- function(n, pheno = c("eplus", "eneg", "reveal"), seed = 1,
                   pp = chb_pop_par) {
  pheno <- match.arg(pheno)
  set.seed(seed)
  z <- function(m, s) rnorm(n, m, s)
  lgt <- function(p, s) plogis(qlogis(p) + rnorm(n, 0, s))
  if (pheno == "eplus") {
    d <- data.frame(V0 = 10^z(8.7, 0.6), I0 = lgt(0.45, 0.6),
                    S0 = 10^z(4.3, 0.45), FZ = lgt(0.10, 0.6),
                    EA0 = 10^z(2.6, 0.5), X0 = lgt(pp$X_EPLUS, 0.4),
                    AGE = pmax(18, z(35, 10)), FIB0 = runif(n, 0.5, 2.5))
  } else if (pheno == "eneg") {
    d <- data.frame(V0 = 10^z(6.85, 1.0), I0 = lgt(0.15, 0.7),
                    S0 = 10^z(3.4, 0.5), FZ = lgt(0.60, 0.7),
                    EA0 = 0, X0 = lgt(pp$X_ENEG, 0.4),
                    AGE = pmax(18, z(44, 10)), FIB0 = runif(n, 0.8, 2.8))
  } else {
    lv <- z(4.0, 1.4)                     # log10 IU/mL, REVEAL-like spread
    d <- data.frame(V0 = 10^lv, I0 = plogis(qlogis(0.03) + 0.55*(lv - 4) + rnorm(n, 0, 0.5)),
                    S0 = 10^(2.4 + 0.33*lv + rnorm(n, 0, 0.4)), FZ = lgt(0.6, 0.6),
                    EA0 = ifelse(lv > 6.5, 10^z(2.3, 0.5), 0), X0 = lgt(pp$X_ENEG, 0.4),
                    AGE = pmin(65, pmax(30, z(45, 9))), FIB0 = runif(n, 0, 1.5))
  }
  d$E0 <- exp(log(pp$E_MED) + rnorm(n, 0, pp$E_SD))
  ## non-HBV ALT floor (steatosis, alcohol, assay ULN): lognormal around 22 IU/L
  d$ALTN <- 22*exp(rnorm(n, 0, pp$ALTN_SD))
  ## fibrosis susceptibility (alcohol, steatosis, genetics, immune pattern)
  d$FPROP <- exp(rnorm(n, 0, pp$FPROP_SD))
  d$ID <- seq_len(n)
  d[, c("ID", setdiff(names(d), "ID"))]
}

## Stability screen: chronic patients are observed at a stable set point, so
## a virtual patient is kept only if its untreated set point holds for 10 y
## (|drift| < 0.05 log10 in HBV DNA and HBsAg). Rejection is ~1 %.
chb_screen <- function(vp) {
  o <- mrgsim_df(param(chb_mod, FREEZE = 1), idata = vp, end = 3650, delta = 3650)
  o0 <- o[o$time == 0, ]; o1 <- o[o$time == 3650, ]
  ok <- abs(log10(o1$V + 1e-9) - log10(o0$V)) < 0.05 &
        abs(log10(o1$S + 1e-9) - log10(o0$S)) < 0.05
  vp <- vp[ok, ]
  vp$ID <- seq_len(nrow(vp))
  vp
}

## Dosing ------------------------------------------------------------
## start/dur in days; returns an mrgsolve ev object
chb_dose <- function(drug, start = 0, dur = 336, dose = NULL, smooth = FALSE) {
  d0 <- c(ETV = 0.5, TDF = 300, TAF = 25, PEG = 180, SIRNA = 100, ASO = 300)[[drug]]
  amt <- if (is.null(dose)) d0 else dose
  cmt <- c(ETV = "ETV_GUT", TDF = "TFV_GUT", TAF = "TAF_GUT", PEG = "PEG_SC",
           SIRNA = "KD_SC", ASO = "KD_SC")[[drug]]
  ii  <- c(ETV = 1, TDF = 1, TAF = 1, PEG = 7, SIRNA = 28, ASO = 7)[[drug]]
  n   <- max(1, round(dur/ii))
  ## smooth = TRUE replaces once-daily oral NUC dosing by a zero-order input of
  ## the same daily amount (used for long population runs; the effect sites
  ## have t1/2 15-60 h, so outcomes agree with true daily dosing — checked in
  ## chb_validate.R). Injectables are always given as bolus doses.
  if (smooth && ii == 1) {
    ## With a rate-based infusion mrgsolve sets duration = amt*F/rate, so the
    ## rate must carry the same bioavailability as the dose or the infusion
    ## ends early (this silently truncated TDF arms to 38 of 336 days).
    f   <- if (drug == "TDF") as.numeric(param(chb_mod)$TDF_F) else 1
    tot <- amt*n; rt <- amt*f
    return(ev(cmt = cmt, amt = tot, rate = rt, time = start))
  }
  ev(cmt = cmt, amt = amt, ii = ii, addl = n - 1, time = start)
}
## Antisense (bepirovirsen) parameter overrides: unconjugated ASO with
## shorter liver residence, weekly dosing and TLR8-mediated immune activity.
ASO_PAR <- list(KD_KEL = 0.035, KD_EC = 60, KD_IM = 0.99, KD_IMM = 0.35)

## Run a population ---------------------------------------------------
chb_run <- function(idata, events = NULL, end = 336, delta = 7, par = list(),
                    add = numeric(0), obsonly = TRUE) {
  m <- chb_mod
  if (length(par)) m <- param(m, par)
  tg <- sort(unique(c(seq(0, end, by = delta), add)))
  if (is.null(events)) {
    out <- mrgsim_df(m, idata = idata, tgrid = tg, end = end, obsonly = obsonly)
  } else {
    if (inherits(events, "list")) events <- Reduce(c, events)
    out <- mrgsim_df(m, idata = idata, events = events, tgrid = tg, end = end,
                     obsonly = obsonly)
  }
  out
}

## Endpoint helpers ---------------------------------------------------
at_day <- function(out, day) out[abs(out$time - day) < 1e-6, ]
pct <- function(x) round(100*mean(x), 1)

## ---------------------------------------------------------------------
## Demonstration scenarios (run only when this file is executed directly)
## ---------------------------------------------------------------------
chb_scenarios <- function(n = 200, seed = 11) {
  ep <- chb_vp(n, "eplus", seed)
  en <- chb_vp(n, "eneg", seed + 1)
  wk48 <- 336; wk72 <- 504
  sc <- list(
    list("Untreated (HBeAg+)",               ep, NULL, list()),
    list("Entecavir 0.5 mg QD (HBeAg+)",     ep, chb_dose("ETV", 0, 3*365), list()),
    list("TDF 300 mg QD (HBeAg+)",           ep, chb_dose("TDF", 0, 3*365), list()),
    list("TAF 25 mg QD (HBeAg+)",            ep, chb_dose("TAF", 0, 3*365), list()),
    list("Peg-IFN alfa-2a 48 wk (HBeAg+)",   ep, chb_dose("PEG", 0, wk48), list()),
    list("Entecavir 0.5 mg QD (HBeAg-)",     en, chb_dose("ETV", 0, 3*365), list()),
    list("Peg-IFN alfa-2a 48 wk (HBeAg-)",   en, chb_dose("PEG", 0, wk48), list()),
    list("TDF + Peg-IFN 48 wk, then TDF",    en, list(chb_dose("TDF", 0, 3*365), chb_dose("PEG", 0, wk48)), list()),
    list("NUC 3 y, then + siRNA 48 wk",      en, list(chb_dose("ETV", 0, 3*365), chb_dose("SIRNA", 365, wk48)), list())
  )
  bind_rows(lapply(sc, function(s) {
    o <- chb_run(s[[2]], s[[3]], end = 3*365, delta = 7, par = s[[4]])
    o$Scenario <- s[[1]]; o
  }))
}

if (sys.nframe() == 0L) {
  res <- chb_scenarios()
  summ <- res %>% filter(time %in% c(336, 504, 1092)) %>%
    group_by(Scenario, time) %>%
    summarise(median_logV = median(LOGV),
              pct_lt_300c = pct(V < LLOQ_300C),
              pct_HBeAg_loss = pct(EAG < HBEAG_LOSS),
              pct_HBsAg_loss = pct(S < HBSAG_LOSS),
              median_ALT = median(ALT), mean_FIB = mean(FIB),
              .groups = "drop")
  print(as.data.frame(summ), digits = 3)
}
