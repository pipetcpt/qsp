## =============================================================================
##  bd_mrgsolve_model.R — Bipolar Disorder (BD-I) QSP model, v2.0
##
##  Rebuilt 2026-12-13 by the scheduled validation routine (see
##  bd_validation_report.md). v1 never compiled (10 compartments in $CAPTURE,
##  SOLVERTIME in $MAIN), and once patched it had no steady state: untreated
##  MADRS rose 30 -> 127,668 in 12 weeks, GSK-3b was 95 % inhibited with no
##  drug on board, YMRS and MADRS were never initialised (every scenario
##  "responded" from a score of 0), and quetiapine 300 mg peaked at 0.04 ng/mL.
##
##  Time unit: HOUR. Disease rate constants are entered per DAY and divided by
##  24 in $ODE. Concentrations: lithium mmol/L (= mEq/L), valproate ug/mL
##  (total and unbound), quetiapine / norquetiapine ng/mL, lamotrigine ug/mL.
##
##  Structure (28 ODE states)
##   1. Drug PK (10): lithium 2-cmt oral (CL = 25 % of CrCl); valproate 1-cmt
##      with saturable albumin binding (unbound clearance is linear, so total
##      Css rises less than dose-proportionally); quetiapine 1-cmt (apparent
##      oral parameters) -> norquetiapine; lamotrigine 1-cmt with valproate
##      inhibition of glucuronidation.
##   2. Disease core (12): two episode processes, EPI_M (mania) and EPI_D
##      (depression), that decay at their natural-history rates; eight
##      mediator indices (DA tone, PKC/MARCKS, GSK-3b, BDNF, monoamine tone,
##      glutamate, IL-6, cortisol) that each relax to
##         target = (1 + a * episode drive) * (drug modulation)
##      and are exactly 1 with no episode and no drug; and a Stuart-Landau
##      circadian oscillator (amplitude damped by episodes, period lengthened
##      by lithium).
##   3. Clinical (6): YMRS, MADRS and GAF (first-order rating lags), weight
##      change, and cumulative hazards of manic (HM) and depressive (HD)
##      recurrence for maintenance trials.
##
##   Manic drive  Mdrive = max(0, DA*(1 - gD2*occD2)*PKC - 1) / (Mfull - 1)
##   Depr. drive  Dlin   = sum_k w_k * (deviation_k / a_k)   (= EPI_D untreated)
##   YMRS -> Y0 + Yspan*Mdrive ;  MADRS -> M0 + Mspan*max(0, Dlin)
##   Recurrence hazards (euthymic, maintenance):
##      hM = h0M * (DA*(1-gD2*occD2)*PKC)^nM ;  hD = h0D * exp(nD * Dlin)
##
##  Calibration (sources and every check: bd_validation.R, bd_calibration.csv)
##   fitted   : kEM  <- Bowden 2005 placebo YMRS change day 21 (-6.7)
##              kED  <- placebo MADRS change week 8, BOLDER I / EMBOLDEN I
##              PKC inhibition by Li <- Bowden 2005 (Li similar to QTP, -14.6)
##              gD2  <- Bowden 2005 quetiapine day 21 (-14.6)
##              VPA PKC IC50 <- Bowden 1994 (divalproex = lithium) (1500 mg/d)
##              gMono <- BOLDER I + EMBOLDEN I quetiapine 300 mg vs placebo
##              ILTG <- modest lamotrigine effect (Geddes 2009 IPD meta)
##              gGB  <- EMBOLDEN I lithium vs placebo (-1.8, n.s.)
##              nM, nD <- Geddes 2004 lithium RR mania 0.62, depression 0.72
##              h0D  <- Goodwin 2004 placebo median time to depressive episode
##   held out : Bowden 2005 day 7 and day 84, Solomon 2010 episode duration,
##              BALANCE (3 HRs), Trial 126 (3 HRs), Trial 144 (6 HRs),
##              Goodwin 2004 polarity of lamotrigine, Kapur 2000 trough D2
##              occupancy, Allen 2006 VPA level-response, EMBOLDEN/BOLDER
##              300 vs 600 mg, Vieta 2008 weight, LTG-VPA interaction.
##
##  Usage:
##    source("bd_mrgsolve_model.R")             # builds `bp`, defines helpers
##    out <- bp_run("li_mania", patient = "mania", days = 21)
##    bp_trial("qtp_dep300", patient = "depression", day = 56)
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

bp_code <- '
$PROB Bipolar disorder QSP v2.0 (time = hour)

$PARAM @annotated
// ---------- patient
WT      : 75    : body weight (kg)
CRCL    : 100   : creatinine clearance (mL/min)
MAN0    : 0     : initial manic episode intensity (1 = YMRS ~32)
DEP0    : 0     : initial depressive episode intensity (1 = MADRS ~30)
// ---------- lithium (Sproule 2002; Ward 1994; Grandjean 2009)
KA_LI   : 0.9   : absorption (1/h), IR carbonate
FR_LI   : 0.25  : lithium CL / creatinine CL
VC_LI   : 25    : central volume (L)
VP_LI   : 30    : peripheral volume (L)
Q_LI    : 3.0   : intercompartmental CL (L/h)
// ---------- valproate (Perucca 2002; Cramer 1986 binding)
KA_VPA  : 0.6   : absorption (1/h), divalproex DR
V_VPA   : 9     : volume of total drug (L) (0.12 L/kg)
CLU_VPA : 5.5   : unbound clearance (L/h)
BMAX_VPA: 173   : albumin binding capacity (ug/mL) (~2 sites x 0.6 mM albumin)
KD_VPA  : 10    : binding dissociation constant (ug/mL unbound)
// ---------- quetiapine / norquetiapine (DeVane 2001; label)
KA_QTP  : 1.5   : absorption (1/h), IR
V_QTP   : 700   : apparent volume (L)
CL_QTP  : 81    : apparent clearance (L/h); t1/2 ~6 h
FM_NQT  : 0.5   : fraction of CL forming norquetiapine (mass basis)
V_NQT   : 900   : norquetiapine volume (L)
CL_NQT  : 62    : norquetiapine CL (L/h); t1/2 ~10 h
// ---------- lamotrigine (Rambeck 1993; Yuen 1992)
KA_LTG  : 1.2   : absorption (1/h)
V_LTG   : 80    : apparent volume (L)
CL_LTG  : 1.7   : apparent CL, monotherapy (L/h); t1/2 ~33 h
IMAX_VL : 0.55  : max inhibition of LTG CL by valproate
IC50_VL : 10    : total VPA (ug/mL) for half-max LTG inhibition
// ---------- receptor / target engagement
EC50_D2 : 300   : quetiapine (ng/mL) for 50 % D2 occupancy (Kapur 2000)
EC50_NET: 190   : norquetiapine (ng/mL) for 50 % NET occupancy (Nyberg 2013)
EC50_H1 : 15    : quetiapine+norQ (ng/mL) for 50 % H1 effect (assumption)
IMAX_PKCL: 0.60 : max PKC/MARCKS inhibition by lithium
IC50_PKCL: 2.21 : lithium (mmol/L) for half-max PKC inhibition (fitted)
IMAX_PKCV: 0.60 : max PKC/MARCKS inhibition by valproate
IC50_PKCV: 27.7   : unbound VPA (ug/mL) for half-max PKC inhibition (fitted)
IMAX_GL : 0.50  : max GSK-3b inhibition by lithium
IC50_GL : 0.80  : lithium (mmol/L) for half-max GSK-3b inhibition
IMAX_GV : 0.25  : max GSK-3b inhibition by valproate
IC50_GV : 10    : unbound VPA (ug/mL) for half-max GSK-3b inhibition
EMAX_BV : 0.10  : BDNF induction by valproate (HDAC inhibition)
IMAX_IL : 0.30  : max IL-6 suppression by lithium
IC50_IL : 0.60  : lithium (mmol/L) for half-max IL-6 suppression
IMAX_LTG: 0.239  : max glutamate-release inhibition by lamotrigine (fitted)
IC50_LTG: 3.0   : lamotrigine (ug/mL) for half-max effect
TAU_LI  : 0.8   : max circadian period lengthening by lithium (h)
EC50_TAU: 1.0   : lithium (mmol/L) for half-max period lengthening
// ---------- disease core (rates per day)
KEM     : 0.01319 : natural decay of manic episode process (1/d) (fitted)
KED     : 0.01174 : natural decay of depressive episode process (1/d) (fitted)
A_DA    : 0.5   : DA tone excess at full mania
A_PKC   : 0.5   : PKC excess at full mania
A_GSK   : 0.3   : GSK-3b excess per unit episode
A_BDNF  : 0.35  : BDNF deficit at full depression (mania x 0.6)
A_HT    : 0.30  : monoamine-tone deficit at full depression
A_GLU   : 0.30  : glutamate excess at full depression (mania x 0.25)
A_IL6   : 0.60  : IL-6 excess at full depression (mania x 0.5)
A_CORT  : 0.30  : cortisol excess at full depression (mania x 0.25)
K_DA    : 2.0   : DA tone turnover (1/d)
K_PKC   : 0.20  : PKC/MARCKS turnover (1/d)
K_GSK   : 0.50  : GSK-3b turnover (1/d)
K_BDNF  : 0.10  : BDNF turnover (1/d)
K_HT    : 0.15  : monoamine adaptation (1/d)
K_GLU   : 0.50  : glutamate turnover (1/d)
K_IL6   : 0.30  : IL-6 turnover (1/d)
K_CORT  : 0.30  : HPA turnover (1/d)
G_GB    : 0.265  : BDNF sensitivity to GSK-3b (BDNF ~ GSK^-G_GB) (fitted)
GD2     : 0.343  : weight of D2 blockade in manic drive (fitted)
G_MONO  : 0.654  : monoamine-tone gain per unit NET occupancy (fitted)
W_BDNF  : 0.25  : weight of BDNF deficit in depressive drive
W_HT    : 0.30  : weight of monoamine deficit
W_GLU   : 0.20  : weight of glutamate excess
W_IL6   : 0.10  : weight of IL-6 excess
W_CORT  : 0.15  : weight of cortisol excess
// ---------- circadian (Stuart-Landau)
LAM_C   : 0.5   : amplitude relaxation (1/h)
C_EPI   : 0.4   : fractional amplitude loss at full episode
// ---------- clinical scales
Y0      : 2     : euthymic YMRS
YSPAN   : 30    : YMRS added by full manic drive
M0      : 4     : euthymic MADRS
MSPAN   : 26    : MADRS added by full depressive drive
K_Y     : 0.5   : YMRS rating lag (1/d)
K_M     : 0.5   : MADRS rating lag (1/d)
K_GAF   : 0.2   : GAF lag (1/d)
GAF0    : 90    : euthymic GAF
GAF_Y   : 1.6   : GAF points lost per YMRS point
GAF_M   : 1.6   : GAF points lost per MADRS point
// ---------- recurrence (maintenance)
H0M     : 0.0010 : placebo manic recurrence hazard (1/d)
H0D     : 0.00257: placebo depressive recurrence hazard (1/d) (fitted)
NM      : 3.23  : exponent on manic vulnerability (fitted)
ND      : 4.73   : exponent on depressive vulnerability (fitted)
// ---------- weight
K_WT    : 0.0084 : approach to drug weight plateau (1/d)
WMAX_Q  : 3.5   : quetiapine plateau weight gain (kg)
WMAX_V  : 3.0   : valproate plateau weight gain (kg)
WMAX_L  : 1.5   : lithium plateau weight gain (kg)

$CMT @annotated
LIG   : lithium gut (mmol)
LIC   : lithium central (mmol)
LIP   : lithium peripheral (mmol)
VPAG  : valproate gut (mg)
VPAC  : valproate body, total (mg)
QTPG  : quetiapine gut (mg)
QTPC  : quetiapine central (mg)
NQTC  : norquetiapine central (mg)
LTGG  : lamotrigine gut (mg)
LTGC  : lamotrigine central (mg)
EPIM  : manic episode process (0-1)
EPID  : depressive episode process (0-1)
DA    : striatal dopamine tone index
PKC   : PKC / MARCKS activity index
GSK   : GSK-3b activity index
BDNF  : BDNF index
HT    : monoamine (5-HT/NE) tone index
GLU   : glutamate release index
IL6   : IL-6 index
CORT  : cortisol (daily mean) index
CLKX  : circadian oscillator x
CLKY  : circadian oscillator y
YMRS  : Young Mania Rating Scale
MADRS : Montgomery-Asberg Depression Rating Scale
GAF   : Global Assessment of Functioning
WTG   : drug-related weight change (kg)
HM    : cumulative manic recurrence hazard
HD    : cumulative depressive recurrence hazard

$GLOBAL
double vpa_unbound(double C, double B, double K) {
  if (C <= 0) return 0.0;
  double b = K + B - C;
  return 0.5 * (-b + sqrt(b * b + 4.0 * K * C));
}

$MAIN
double MFULL = (1.0 + A_DA) * (1.0 + A_PKC);
double AMP0  = 1.0;
if (NEWIND <= 1) {
  EPIM_0 = MAN0;
  EPID_0 = DEP0;
  DA_0   = 1.0 + A_DA * MAN0;
  PKC_0  = 1.0 + A_PKC * MAN0;
  GSK_0  = 1.0 + A_GSK * (MAN0 + DEP0);
  BDNF_0 = (1.0 - A_BDNF * (DEP0 + 0.6 * MAN0)) * pow(GSK_0, -G_GB);
  HT_0   = 1.0 - A_HT * DEP0;
  GLU_0  = 1.0 + A_GLU * (DEP0 + 0.25 * MAN0);
  IL6_0  = 1.0 + A_IL6 * (DEP0 + 0.5 * MAN0);
  CORT_0 = 1.0 + A_CORT * (DEP0 + 0.25 * MAN0);
  double ep0 = MAN0 + DEP0; if (ep0 > 1) ep0 = 1;
  CLKX_0 = AMP0 * (1.0 - C_EPI * ep0);
  CLKY_0 = 0.0;
  double md0 = (DA_0 * PKC_0 - 1.0) / (MFULL - 1.0); if (md0 < 0) md0 = 0;
  double dl0 = W_BDNF * (1.0 - BDNF_0) / (1.0 - (1.0 - A_BDNF) * pow(1.0 + A_GSK, -G_GB)) + W_HT * (1.0 - HT_0) / A_HT +
               W_GLU * (GLU_0 - 1.0) / A_GLU + W_IL6 * (IL6_0 - 1.0) / A_IL6 +
               W_CORT * (CORT_0 - 1.0) / A_CORT;
  if (dl0 < 0) dl0 = 0;
  YMRS_0  = Y0 + YSPAN * md0;
  MADRS_0 = M0 + MSPAN * dl0;
  double g0 = GAF0 - GAF_Y * (YMRS_0 - Y0) - GAF_M * (MADRS_0 - M0);
  if (g0 < 1) g0 = 1;
  GAF_0 = g0;
}

$ODE
// ---------------- PK
double CLLI = FR_LI * CRCL * 0.06;                 // L/h
double Cli  = LIC / VC_LI;                          // mmol/L
double Cvt  = VPAC / V_VPA;                         // total ug/mL
double Cvu  = vpa_unbound(Cvt, BMAX_VPA, KD_VPA);   // unbound ug/mL
double Cq   = QTPC / V_QTP * 1000.0;                // ng/mL
double Cnq  = NQTC / V_NQT * 1000.0;                // ng/mL
double Cl   = LTGC / V_LTG;                         // ug/mL
double inhVL = IMAX_VL * Cvt / (IC50_VL + Cvt);

dxdt_LIG  = -KA_LI * LIG;
dxdt_LIC  =  KA_LI * LIG - CLLI * Cli - Q_LI * (Cli - LIP / VP_LI);
dxdt_LIP  =  Q_LI * (Cli - LIP / VP_LI);
dxdt_VPAG = -KA_VPA * VPAG;
dxdt_VPAC =  KA_VPA * VPAG - CLU_VPA * Cvu;
dxdt_QTPG = -KA_QTP * QTPG;
dxdt_QTPC =  KA_QTP * QTPG - CL_QTP * QTPC / V_QTP;
dxdt_NQTC =  FM_NQT * CL_QTP * QTPC / V_QTP - CL_NQT * NQTC / V_NQT;
dxdt_LTGG = -KA_LTG * LTGG;
dxdt_LTGC =  KA_LTG * LTGG - CL_LTG * (1.0 - inhVL) * Cl;

// ---------------- target engagement
double occD2  = Cq / (EC50_D2 + Cq);
double occNET = Cnq / (EC50_NET + Cnq);
double iPKC   = 1.0 - (1.0 - IMAX_PKCL * Cli / (IC50_PKCL + Cli)) *
                      (1.0 - IMAX_PKCV * Cvu / (IC50_PKCV + Cvu));
double iGSK   = 1.0 - (1.0 - IMAX_GL * Cli / (IC50_GL + Cli)) *
                      (1.0 - IMAX_GV * Cvu / (IC50_GV + Cvu));
double eBV    = EMAX_BV * Cvu / (IC50_GV + Cvu);
double iIL    = IMAX_IL * Cli / (IC50_IL + Cli);
double iLTG   = IMAX_LTG * Cl / (IC50_LTG + Cl);

// ---------------- disease core (per day -> per hour)
double em = EPIM; if (em < 0) em = 0;
double ed = EPID; if (ed < 0) ed = 0;
dxdt_EPIM = -KEM / 24.0 * EPIM;
dxdt_EPID = -KED / 24.0 * EPID;
dxdt_DA   = K_DA   / 24.0 * ((1.0 + A_DA * em) - DA);
dxdt_PKC  = K_PKC  / 24.0 * ((1.0 + A_PKC * em) * (1.0 - iPKC) - PKC);
dxdt_GSK  = K_GSK  / 24.0 * ((1.0 + A_GSK * (em + ed)) * (1.0 - iGSK) - GSK);
double gsk = GSK; if (gsk < 0.05) gsk = 0.05;
dxdt_BDNF = K_BDNF / 24.0 * ((1.0 - A_BDNF * (ed + 0.6 * em)) * (1.0 + eBV) * pow(gsk, -G_GB) - BDNF);
dxdt_HT   = K_HT   / 24.0 * ((1.0 - A_HT * ed) * (1.0 + G_MONO * occNET) - HT);
dxdt_GLU  = K_GLU  / 24.0 * ((1.0 + A_GLU * (ed + 0.25 * em)) * (1.0 - iLTG) - GLU);
dxdt_IL6  = K_IL6  / 24.0 * ((1.0 + A_IL6 * (ed + 0.5 * em)) * (1.0 - iIL) - IL6);
dxdt_CORT = K_CORT / 24.0 * ((1.0 + A_CORT * (ed + 0.25 * em)) - CORT);

// circadian Stuart-Landau oscillator: amplitude A, period 24 h + lithium
double ep = em + ed; if (ep > 1) ep = 1;
double Aamp  = AMP0 * (1.0 - C_EPI * ep);
double tau   = 24.0 + TAU_LI * Cli / (EC50_TAU + Cli);
double wc    = 2.0 * 3.14159265358979 / tau;
double r2    = CLKX * CLKX + CLKY * CLKY;
double gr    = LAM_C * (1.0 - r2 / (Aamp * Aamp));
dxdt_CLKX = gr * CLKX - wc * CLKY;
dxdt_CLKY = gr * CLKY + wc * CLKX;

// ---------------- drives and clinical scales
double Mprod  = DA * (1.0 - GD2 * occD2) * PKC;
double Mdrive = (Mprod - 1.0) / (MFULL - 1.0); if (Mdrive < 0) Mdrive = 0;
double DBN    = 1.0 - (1.0 - A_BDNF) * pow(1.0 + A_GSK, -G_GB);  // BDNF deficit at full depression
double Dlin   = W_BDNF * (1.0 - BDNF) / DBN + W_HT * (1.0 - HT) / A_HT +
                W_GLU * (GLU - 1.0) / A_GLU + W_IL6 * (IL6 - 1.0) / A_IL6 +
                W_CORT * (CORT - 1.0) / A_CORT;
double Ddrive = Dlin; if (Ddrive < 0) Ddrive = 0;
dxdt_YMRS  = K_Y / 24.0 * (Y0 + YSPAN * Mdrive - YMRS);
dxdt_MADRS = K_M / 24.0 * (M0 + MSPAN * Ddrive - MADRS);
double gtar = GAF0 - GAF_Y * (YMRS - Y0) - GAF_M * (MADRS - M0);
if (gtar < 1) gtar = 1;
dxdt_GAF = K_GAF / 24.0 * (gtar - GAF);

double eH1 = (Cq + Cnq) / (EC50_H1 + Cq + Cnq);
double eV  = Cvt / (50.0 + Cvt);
double eL  = Cli / (0.5 + Cli);
dxdt_WTG = K_WT / 24.0 * (WMAX_Q * eH1 + WMAX_V * eV + WMAX_L * eL - WTG);

double mprod = Mprod; if (mprod < 1e-6) mprod = 1e-6;
dxdt_HM = H0M / 24.0 * pow(mprod, NM);
dxdt_HD = H0D / 24.0 * exp(ND * Dlin);

$TABLE
double C_LI   = LIC / VC_LI;
double C_VPA  = VPAC / V_VPA;
double C_VPAU = vpa_unbound(C_VPA, BMAX_VPA, KD_VPA);
double FU_VPA = C_VPA > 1e-9 ? C_VPAU / C_VPA : 0.0;
double C_QTP  = QTPC / V_QTP * 1000.0;
double C_NQT  = NQTC / V_NQT * 1000.0;
double C_LTG  = LTGC / V_LTG;
double OCC_D2  = 100.0 * C_QTP / (EC50_D2 + C_QTP);
double OCC_NET = 100.0 * C_NQT / (EC50_NET + C_NQT);
double MDRIVE = (DA * (1.0 - GD2 * OCC_D2 / 100.0) * PKC - 1.0) / ((1.0 + A_DA) * (1.0 + A_PKC) - 1.0);
if (MDRIVE < 0) MDRIVE = 0;
double DDRIVE = W_BDNF * (1.0 - BDNF) / (1.0 - (1.0 - A_BDNF) * pow(1.0 + A_GSK, -G_GB)) + W_HT * (1.0 - HT) / A_HT +
                W_GLU * (GLU - 1.0) / A_GLU + W_IL6 * (IL6 - 1.0) / A_IL6 +
                W_CORT * (CORT - 1.0) / A_CORT;
double CIRC_AMP = sqrt(CLKX * CLKX + CLKY * CLKY);
double CORT_CIRC = CORT * (1.0 + 0.5 * CLKX);
double P_MANIA = 1.0 - exp(-HM);
double P_DEPR  = 1.0 - exp(-HD);
double P_ANY   = 1.0 - exp(-(HM + HD));
double LI_TOXIC = C_LI > 1.5 ? 1.0 : 0.0;
double DAY = TIME / 24.0;

$CAPTURE DAY C_LI C_VPA C_VPAU FU_VPA C_QTP C_NQT C_LTG OCC_D2 OCC_NET
MDRIVE DDRIVE CIRC_AMP CORT_CIRC P_MANIA P_DEPR P_ANY LI_TOXIC
'

bp <- mcode_cache("bd_bipolar_v2", bp_code, quiet = TRUE)

## -----------------------------------------------------------------------------
##  Dosing helpers (all doses in mg of the marketed salt; times in hours)
## -----------------------------------------------------------------------------
LI2CO3_MMOL_PER_MG <- 2 / 73.89   # 300 mg lithium carbonate = 8.12 mmol Li+

.cm <- function(nm) which(names(as.list(init(bp))) == nm)

## A daily schedule: `mg_day` split into `n_daily` doses, from day `start` for `days`.
.daily <- function(cmt, mg_day, n_daily = 1, start = 0, days = 365, scale = 1) {
  if (days <= 0 || mg_day <= 0) return(NULL)
  ev(cmt = .cm(cmt), amt = mg_day / n_daily * scale, ii = 24 / n_daily,
     addl = days * n_daily - 1, time = start * 24)
}
## Piecewise titration: steps = list(c(mg_day, days), ...)
.titrate <- function(cmt, steps, n_daily = 1, start = 0, total_days = 365, scale = 1) {
  t <- start; out <- NULL
  for (i in seq_along(steps)) {
    s <- steps[[i]]
    d <- if (i == length(steps)) total_days - (t - start) else s[2]
    if (d > 0) out <- bp_combine(out, .daily(cmt, s[1], n_daily, t, d, scale))
    t <- t + s[2]
  }
  out
}
bp_combine <- function(...) {
  l <- Filter(Negate(is.null), list(...))
  if (!length(l)) return(NULL)
  Reduce(function(a, b) a + b, l)
}

dose_lithium <- function(mg_day = 900, n_daily = 2, start = 0, days = 365)
  .daily("LIG", mg_day, n_daily, start, days, scale = LI2CO3_MMOL_PER_MG)
dose_valproate <- function(mg_day = 1000, n_daily = 2, start = 0, days = 365)
  .daily("VPAG", mg_day, n_daily, start, days)
dose_quetiapine <- function(mg_day = 300, n_daily = 1, start = 0, days = 365,
                            titration = c(50, 100, 200)) {
  steps <- c(lapply(titration, function(x) c(x, 1)), list(c(mg_day, days)))
  .titrate("QTPG", steps, n_daily, start, days)
}
dose_lamotrigine <- function(mg_day = 200, start = 0, days = 365,
                             titration = list(c(25, 14), c(50, 14), c(100, 7))) {
  .titrate("LTGG", c(titration, list(c(mg_day, days))), 1, start, days)
}

## -----------------------------------------------------------------------------
##  Regimens and patient types
## -----------------------------------------------------------------------------
bp_regimens <- data.frame(
  key = c("none", "li_mania", "vpa_mania", "qtp_mania", "li_qtp_mania",
          "qtp_dep300", "qtp_dep600", "ltg_dep", "li_dep", "li_qtp_dep",
          "li_maint", "vpa_maint", "li_vpa_maint", "ltg_maint", "qtp_maint",
          "li_qtp_maint", "ltg_vpa_maint"),
  label = c("No treatment (placebo)",
            "Lithium 1200 mg/d (mania)",
            "Divalproex 1500 mg/d (mania)",
            "Quetiapine 600 mg/d (mania)",
            "Lithium 1200 + quetiapine 600 (mania)",
            "Quetiapine 300 mg qhs (depression)",
            "Quetiapine 600 mg qhs (depression)",
            "Lamotrigine 25->200 mg (depression)",
            "Lithium 900 mg/d (depression)",
            "Lithium 900 + quetiapine 300 (depression)",
            "Lithium 900 mg/d (maintenance)",
            "Divalproex 1000 mg/d (maintenance)",
            "Lithium 900 + divalproex 1000 (maintenance)",
            "Lamotrigine 200 mg/d (maintenance)",
            "Quetiapine 400 mg/d (maintenance)",
            "Lithium 900 + quetiapine 400 (maintenance)",
            "Lamotrigine 200 + divalproex 1000 (maintenance)"),
  phase = c("any", rep("mania", 4), rep("depression", 5), rep("euthymic", 7)),
  stringsAsFactors = FALSE)

bp_regimen <- function(key, days = 365) {
  qtp_mania <- function(d) dose_quetiapine(600, 2, days = d, titration = c(100, 200, 300, 400))
  switch(key,
    none          = NULL,
    li_mania      = dose_lithium(1200, 2, days = days),
    vpa_mania     = dose_valproate(1500, 2, days = days),
    qtp_mania     = qtp_mania(days),
    li_qtp_mania  = bp_combine(dose_lithium(1200, 2, days = days), qtp_mania(days)),
    qtp_dep300    = dose_quetiapine(300, 1, days = days),
    qtp_dep600    = dose_quetiapine(600, 1, days = days, titration = c(50, 100, 200, 300, 400)),
    ltg_dep       = dose_lamotrigine(200, days = days),
    li_dep        = dose_lithium(900, 2, days = days),
    li_qtp_dep    = bp_combine(dose_lithium(900, 2, days = days), dose_quetiapine(300, 1, days = days)),
    li_maint      = dose_lithium(900, 2, days = days),
    vpa_maint     = dose_valproate(1000, 2, days = days),
    li_vpa_maint  = bp_combine(dose_lithium(900, 2, days = days), dose_valproate(1000, 2, days = days)),
    ltg_maint     = dose_lamotrigine(200, days = days, titration = list()),
    qtp_maint     = dose_quetiapine(400, 2, days = days, titration = c()),
    li_qtp_maint  = bp_combine(dose_lithium(900, 2, days = days), dose_quetiapine(400, 2, days = days, titration = c())),
    ltg_vpa_maint = bp_combine(dose_lamotrigine(200, days = days, titration = list()),
                               dose_valproate(1000, 2, days = days)),
    stop("unknown regimen: ", key))
}

bp_patient <- function(type = c("mania", "depression", "euthymic")) {
  type <- match.arg(type)
  switch(type,
         mania      = list(MAN0 = 1, DEP0 = 0),
         depression = list(MAN0 = 0, DEP0 = 1),
         euthymic   = list(MAN0 = 0, DEP0 = 0))
}

`%||%` <- function(a, b) if (is.null(a)) b else a

## Simulate one regimen. `regimen` is a key or an ev object (or NULL).
bp_run <- function(regimen = "none", patient = "mania", days = 84, pars = list(),
                   delta = 24, end = days * 24) {
  e <- if (is.character(regimen)) bp_regimen(regimen, days = ceiling(end / 24)) else regimen
  p <- modifyList(if (is.character(patient)) bp_patient(patient) else patient, pars)
  m <- param(bp, p)
  out <- if (is.null(e)) mrgsim(m, end = end, delta = delta, obsonly = TRUE, maxsteps = 1e6)
         else mrgsim(m, events = e, end = end, delta = delta, obsonly = TRUE, maxsteps = 1e6)
  as.data.frame(out)
}

## Trial-style readout: change from baseline at `day` (YMRS for mania, MADRS
## for depression), for one regimen.
bp_trial <- function(regimen, patient = "mania", day = 21, pars = list()) {
  r <- bp_run(regimen, patient, days = day, pars = pars, delta = 24)
  sc <- if ((if (is.character(patient)) patient else "mania") == "depression") "MADRS" else "YMRS"
  v <- r[[sc]]
  c(baseline = v[1], end = v[nrow(r)], change = v[nrow(r)] - v[1])
}

## Maintenance hazard ratio over `days` (constant-hazard equivalent):
## cumulative hazard of `regimen` / cumulative hazard of `ref`.
bp_hr <- function(regimen, ref = "none", days = 365, which = c("any", "mania", "depression"),
                  pars = list()) {
  which <- match.arg(which)
  h <- function(k) {
    r <- bp_run(k, "euthymic", days = days, pars = pars, delta = 24)
    z <- r[nrow(r), ]
    switch(which, any = z$HM + z$HD, mania = z$HM, depression = z$HD)
  }
  h(regimen) / h(ref)
}

bp_cmt_names <- function() names(as.list(init(bp)))

## -----------------------------------------------------------------------------
##  Console summary when run as a script
## -----------------------------------------------------------------------------
if (sys.nframe() == 0L) {
  cat("Bipolar disorder QSP v2.0 —", length(bp_cmt_names()), "ODE states\n\n")
  rows <- list()
  for (k in c("none", "li_mania", "vpa_mania", "qtp_mania", "li_qtp_mania")) {
    t <- bp_trial(k, "mania", 21)
    rows[[length(rows) + 1]] <- data.frame(regimen = k, endpoint = "YMRS d21",
                                           baseline = t[1], change = t[3])
  }
  for (k in c("none", "qtp_dep300", "qtp_dep600", "li_dep", "li_qtp_dep", "ltg_dep")) {
    d <- if (k == "ltg_dep") 49 else 56
    t <- bp_trial(k, "depression", d)
    rows[[length(rows) + 1]] <- data.frame(regimen = k, endpoint = paste0("MADRS d", d),
                                           baseline = t[1], change = t[3])
  }
  tab <- do.call(rbind, rows); rownames(tab) <- NULL
  tab$baseline <- round(tab$baseline, 1); tab$change <- round(tab$change, 1)
  print(tab)
  cat("\nMaintenance, 1-year hazard ratio vs placebo (any / mania / depression):\n")
  for (k in c("li_maint", "vpa_maint", "li_vpa_maint", "ltg_maint", "qtp_maint", "li_qtp_maint")) {
    cat(sprintf("  %-14s %.2f / %.2f / %.2f\n", k, bp_hr(k, which = "any"),
                bp_hr(k, which = "mania"), bp_hr(k, which = "depression")))
  }
}
