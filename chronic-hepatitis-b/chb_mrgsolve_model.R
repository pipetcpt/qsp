## ============================================================================
## Chronic Hepatitis B (CHB) — mrgsolve QSP model, v2 (validated rebuild)
## ----------------------------------------------------------------------------
## v1 (2026-06-18) never compiled: $MAIN declared ETV_Cp/TFV_Cp/IFN_Cp and
## $TABLE re-declared them with `capture`. Patched, it mixed hours (PK, dosing
## ii = 24) with days (viral/immune rates, sim end), so ETV was given every
## 24 days, and an untreated patient cleared HBV DNA within a year; all six
## arms were indistinguishable. v2 is a rebuild. See chb_validation_report.md.
##
## Usage (sourceable; nothing is simulated on source):
##   source("chb_mrgsolve_model.R")
##   pop <- chb_pop(400, cohort = "eplus")             # virtual HBeAg+ cohort
##   out <- chb_run(pop, chb_regimen("ETV"), end = 336) # 48-week ETV
##   chb_scenarios()                                     # the 8 named scenarios
##
## TIME UNIT: days everywhere (PK, dosing, virology, immunology, fibrosis).
## Liver: hepatocyte fractions (T + I <= 1). HBV DNA IU/mL; HBsAg IU/mL;
## HBeAg PEIU/mL; cccDNA copies per infected hepatocyte. 1 IU = 5.82 copies.
##
## Structure (26 ODEs)
##   PK (12): ETV gut/central/peripheral/effect (ETV-TP proxy);
##            TDF gut, TFV central/peripheral/effect (TFV-DP proxy);
##            Peg-IFN-a2a SC depot/central; ASO (bepirovirsen) SC depot/liver.
##   Disease (14): T uninfected, I infected hepatocytes; CC cccDNA/cell;
##            R1, R2 intracellular replicative-intermediate pools (relative);
##            V serum HBV DNA; S HBsAg; E HBeAg; Z integrant-bearing cells
##            (relative); X CD8 T-cell exhaustion; ALT; HSC activation;
##            FIB Metavir fibrosis (continuous); HCCH cumulative HCC hazard.
##
## Key design decisions (each tied to data)
##  * NUCs block reverse transcription. Their effect is a log-suppression
##    Emax on new rcDNA synthesis: log10 suppression = LSMAX * f(C), with
##    f = Ce/(Ce+EC50). With an effectively complete block, serum HBV DNA
##    falls ~5-7 log in a year while cccDNA falls ~1 log and HBsAg ~0.2 log
##    (Wong 2013, PMID 23376799). An infected-cell-loss second phase (Tsiang
##    1999) cannot do this without an equal fall in cccDNA/HBsAg.
##  * Two intracellular replicative pools reproduce the multiphasic decline:
##    R1 (t1/2 1 d, the exported mature-capsid pool; Murray 2006) and R2
##    (t1/2 18 d, the 2nd-phase t1/2 of Tsiang 1999 / Lewin 2001).
##  * Untreated baseline is an EXACT steady state for every virtual patient:
##    beta, rT, krec, Z input, kX, KH and every production rate are solved
##    from that patient's baseline. Only FIB and HCCH evolve (natural history).
##  * HBsAg comes from cccDNA transcripts (fraction FC) and integrated DNA
##    (1-FC) (Wooddell 2017, PMID 28954926); HBeAg comes only from cccDNA.
##  * Immune control: killing kappa_eff = KAP*(1-X)/(1-X0)*(1+GIFN*fIFN),
##    with an equal non-cytolytic cccDNA purge (Guidotti 1999). Exhaustion
##    X is driven by viral load and HBsAg, so it relaxes when antigen falls
##    (Boni 2001, PMID 11283861).
##
## Calibrated (fitted) vs held-out: see chb_calibrate.R and
## chb_validation_anchors.csv. Fitted: LSMU (ETV 67 % <300 copies), KREF
## (ETV 21 % HBeAg seroconversion), GIFN (Lau 2005 32 %), KC/FC (Wong 2013),
## HCC gradient (REVEAL) and BF (Liaw 2004 placebo), KFR (Chang 2010).
## ============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

chb_code <- '
$PROB Chronic hepatitis B QSP v2 (days)

$PARAM @annotated
// ---- patient baseline (virtual-patient level) ----
EPOS   : 1      : HBeAg status (1 = positive, 0 = negative)
LV0    : 8.9    : Baseline log10 HBV DNA (IU/mL)
LS0    : 4.2    : Baseline log10 HBsAg (IU/mL)
LE0    : 2.5    : Baseline log10 HBeAg (PEIU/mL; ignored if EPOS = 0)
I0     : 0.5    : Baseline infected hepatocyte fraction
LIV    : 0.95   : Baseline total hepatocyte occupancy (T + I)
C0     : 2      : Baseline cccDNA copies per infected cell
CMAXR  : 2      : cccDNA capacity / baseline (cmax = CMAXR*C0)
FC     : 0.2266 : Baseline HBsAg fraction from cccDNA, HBeAg+ (fitted, Wong 2013)
F0     : 1.8    : Baseline fibrosis (Metavir 0-4, continuous)
KAP    : 0.000572: Immune killing rate of infected cells at baseline (/d)
LSMAX  : 8.043  : Max NUC log10 suppression of rcDNA synthesis (individual)
ALTB   : 40     : Replication-linked (bystander) ALT excess at baseline (U/L)
KFRI   : 1      : Individual multiplier on fibrosis regression
// ---- virology ----
DH     : 0.001  : Hepatocyte turnover (/d; t1/2 ~1.9 y, assumption)
CV     : 4.2    : Virion clearance (/d; t1/2 ~4 h, Murray 2006)
KR1    : 0.693  : Fast replicative pool turnover (/d; t1/2 1 d)
KR2    : 0.0385 : Slow replicative pool turnover (/d; t1/2 18 d, Tsiang 1999)
F1     : 0.98   : Fraction of virion output from the fast pool
KC     : 0.0005 : Per-cell cccDNA loss without recycling (/d; t1/2 ~3.8 y, assumption)
PHI    : 1.0    : Non-cytolytic cccDNA purge per unit killing (assumption)
KS     : 0.173  : HBsAg serum clearance (/d; t1/2 4 d, assumption)
KE     : 0.099  : HBeAg serum clearance (/d; t1/2 7 d, assumption)
THZ    : 0.3    : Relative immune clearance of integrant-only cells (assumption)
// ---- immunology ----
X0     : 0.6    : Baseline CD8 exhaustion (0-1)
RX     : 0.0077 : Exhaustion recovery (/d; t1/2 90 d, assumption; Boni 2001)
WV     : 0.5    : Weight of HBV DNA (vs HBsAg) in exhaustion drive
LVREF  : 7.9    : Reference log10(HBV DNA/10) for bystander ALT scaling
KREF   : 0.0025 : Reference killing rate for ALT scaling (/d)
// ---- liver injury / fibrosis / HCC ----
ALTN   : 25     : Normal ALT (U/L)
AULN   : 40     : ALT upper limit of normal; fibrogenic drive = ALT above ULN (U/L)
AK     : 40     : ALT excess per reference killing flux (U/L)
KALT   : 0.35   : ALT serum turnover (/d; t1/2 ~2 d)
KH     : 0.0167 : HSC activation per unit inflammation (/d)
DHSC   : 0.05   : HSC deactivation (/d)
KFP    : 0.2161 : Fibrogenesis per unit activated HSC (Metavir/d; fitted, Iloeje 2006)
KFR    : 0.0006564: Fibrosis regression (/d; fitted, Chang 2010; t1/2 2.9 y)
H0HCC  : 2.96e-6: Baseline HCC hazard at F = 1, HBV DNA <300 copies (/d; REVEAL 108/1e5 py)
BF     : 0.388  : log hazard per Metavir unit (fitted, Liaw 2004 placebo)
AV     : 9.7    : Max fold-excess HCC hazard from viraemia (REVEAL)
LV50   : 4.9    : log10 copies/mL at half-max viraemia hazard (REVEAL)
SV     : 0.35   : Slope of viraemia hazard (log10 copies)
// ---- ETV PK (fitted to label: SS Cmax 4.2, Cmin 0.3 ng/mL, AUC 14.8) ----
EKA    : 36     : ETV absorption (/d)
ECL    : 811    : ETV CL/F (L/d)
EVC    : 41.3   : ETV Vc/F (L)
EQ     : 1064   : ETV Q/F (L/d)
EVP    : 1312   : ETV Vp/F (L)
EKE0   : 1.11   : ETV-TP effect-site rate (/d; intracellular t1/2 ~15 h)
EEC50  : 0.05   : ETV effect-site EC50 for log-suppression (ng/mL)
// ---- TDF PK (TFV; label: Cmax 300, Cmin 64 ng/mL, AUC 2290) ----
TKA    : 24     : TDF absorption (/d)
TCL    : 3144   : TFV CL/F (L/d, per mg TDF)
TVC    : 345.9  : TFV Vc/F (L)
TQ     : 11485  : TFV Q/F (L/d)
TVP    : 6473   : TFV Vp/F (L)
TKE0   : 0.173  : TFV-DP effect-site rate (/d; t1/2 4 d, assumption)
TEC50  : 7.6    : TFV effect-site EC50 (ng/mL; set equipotent to ETV at label doses)
// ---- Peg-IFN-a2a PK/PD (label: Cmax1 14, SS 25/16 ng/mL) ----
IKA    : 0.455  : SC absorption (/d)
ICL    : 1.198  : CL/F (L/d)
IV     : 7.156  : V/F (L)
IEC50  : 5      : EC50 (ng/mL)
IEMAX  : 0.9    : Max inhibition of cccDNA transcription
GIFN   : 2.348  : Max immune-killing boost (fitted, Lau 2005)
// ---- ASO (bepirovirsen) KPD ----
AKA    : 1.0    : SC-to-liver transfer (/d)
AKEL   : 0.029  : Liver ASO elimination (/d; t1/2 24 d, assumption)
AEC50  : 600    : Liver amount at half-max knockdown (mg)
AEMAX  : 0.99   : Max knockdown of HBV RNAs (2 log)

$CMT @annotated
ETVGUT : ETV gut (mg)
ETVC   : ETV central (mg)
ETVP   : ETV peripheral (mg)
ETVE   : ETV effect site (ng/mL)
TDFGUT : TDF gut (mg)
TFVC   : TFV central (mg TDF-equivalent)
TFVP   : TFV peripheral (mg)
TFVE   : TFV-DP effect site (ng/mL)
IFNSC  : Peg-IFN SC depot (ug)
IFNC   : Peg-IFN central (ug)
ASOSC  : ASO SC depot (mg)
ASOL   : ASO liver (mg)
T      : Uninfected hepatocytes (fraction)
I      : Infected hepatocytes (fraction)
CC     : cccDNA per infected cell (copies)
R1     : Fast replicative pool (relative)
R2     : Slow replicative pool (relative)
V      : Serum HBV DNA (IU/mL)
S      : Serum HBsAg (IU/mL)
E      : Serum HBeAg (PEIU/mL)
Z      : Integrant-bearing hepatocytes (relative)
X      : CD8 T-cell exhaustion (0-1)
ALT    : Serum ALT (U/L)
HSC    : Activated HSC (fraction)
FIB    : Fibrosis (Metavir, continuous)
HCCH   : Cumulative HCC hazard

$MAIN
// ---- derived steady-state constants (exact untreated steady state) ----
double V0   = pow(10.0, LV0);
double S0   = pow(10.0, LS0);
double E0   = EPOS > 0.5 ? pow(10.0, LE0) : 0.0;
double T0   = LIV - I0;
double BETA = (DH + KAP) * I0 / (V0 * T0);
double RT   = (DH + BETA * V0) / (1.0 - LIV);
double CMAX = CMAXR * C0;
double KREC = (KC + PHI * KAP) * C0 / (1.0 - C0 / CMAX);
double KX   = RX * X0 / (1.0 - X0);
double LVN0 = log10(V0 / 10.0 + 1.0);
double LSN0 = log10(S0 / 0.05 + 1.0);
double ALT0 = ALTN + AK * KAP * I0 / (KREF * 0.5) + ALTB * pow(LVN0 / LVREF, 2.0);
double INF0 = ALT0 > AULN ? (ALT0 - AULN) / AULN : 0.0;
double H0   = KH * INF0 / (KH * INF0 + DHSC);

ETVGUT_0 = 0; ETVC_0 = 0; ETVP_0 = 0; ETVE_0 = 0;
TDFGUT_0 = 0; TFVC_0 = 0; TFVP_0 = 0; TFVE_0 = 0;
IFNSC_0 = 0; IFNC_0 = 0; ASOSC_0 = 0; ASOL_0 = 0;
T_0 = T0; I_0 = I0; CC_0 = C0; R1_0 = 1; R2_0 = 1;
V_0 = V0; S_0 = S0; E_0 = E0; Z_0 = 1; X_0 = X0;
ALT_0 = ALT0; HSC_0 = H0; FIB_0 = F0; HCCH_0 = 0;

$ODE
// ---- PK ----
double CPE = 1000.0 * ETVC / EVC;           // ETV ng/mL
double CPT = 1000.0 * TFVC / TVC;           // TFV ng/mL
double CPI = IFNC / IV;                     // Peg-IFN ng/mL (ug/L)
dxdt_ETVGUT = -EKA * ETVGUT;
dxdt_ETVC   =  EKA * ETVGUT - (ECL + EQ) / EVC * ETVC + EQ / EVP * ETVP;
dxdt_ETVP   =  EQ / EVC * ETVC - EQ / EVP * ETVP;
dxdt_ETVE   =  EKE0 * (CPE - ETVE);
dxdt_TDFGUT = -TKA * TDFGUT;
dxdt_TFVC   =  TKA * TDFGUT - (TCL + TQ) / TVC * TFVC + TQ / TVP * TFVP;
dxdt_TFVP   =  TQ / TVC * TFVC - TQ / TVP * TFVP;
dxdt_TFVE   =  TKE0 * (CPT - TFVE);
dxdt_IFNSC  = -IKA * IFNSC;
dxdt_IFNC   =  IKA * IFNSC - ICL / IV * IFNC;
dxdt_ASOSC  = -AKA * ASOSC;
dxdt_ASOL   =  AKA * ASOSC - AKEL * ASOL;

// ---- PD ----
double fE  = ETVE / (ETVE + EEC50);
double fT  = TFVE / (TFVE + TEC50);
double LSN = LSMAX * (1.0 - (1.0 - fE) * (1.0 - fT));   // log10 RT block
double fI  = CPI / (CPI + IEC50);
double tx  = 1.0 - IEMAX * fI;                          // cccDNA transcription
double si  = 1.0 - AEMAX * ASOL / (ASOL + AEC50);        // HBV RNA knockdown
double D   = tx * si * pow(10.0, -LSN);                  // new rcDNA synthesis

// ---- immune ----
double Vp  = V > 0 ? V : 0.0;
double Sp  = S > 0 ? S : 0.0;
double lv  = log10(Vp / 10.0 + 1.0);
double ls  = log10(Sp / 0.05 + 1.0);
double G   = WV * lv / LVN0 + (1.0 - WV) * ls / LSN0;
double KAPE = KAP * (1.0 - X) / (1.0 - X0) * (1.0 + GIFN * fI);

// ---- hepatocytes ----
double INF = BETA * Vp * T;
dxdt_T  = RT * T * (1.0 - T - I) - DH * T - INF;
dxdt_I  = INF - (DH + KAPE) * I;

// ---- intracellular replication and cccDNA ----
dxdt_R1 = KR1 * (D - R1);
dxdt_R2 = KR2 * (D - R2);
double RR = F1 * R1 + (1.0 - F1) * R2;
dxdt_CC = KREC * RR * (1.0 - CC / CMAX) - (KC + PHI * KAPE) * CC;
double Q  = I * CC / (I0 * C0);                         // total cccDNA, relative

// ---- serum markers ----
dxdt_V = CV * V0 * Q * RR - CV * V;
dxdt_Z = THZ * KAP * INF / (BETA * V0 * T0) - THZ * KAPE * Z;
dxdt_S = KS * S0 * (FC * Q * tx * si + (1.0 - FC) * Z * si) - KS * S;
dxdt_E = KE * E0 * Q * tx * si - KE * E;
dxdt_X = KX * G * (1.0 - X) - RX * X;

// ---- injury, fibrosis, HCC ----
double lvr  = lv / LVREF;
double ALTT = ALTN + AK * KAPE * I / (KREF * 0.5) + ALTB * lvr * lvr;
dxdt_ALT = KALT * (ALTT - ALT);
double INFL = (ALT - AULN) / AULN; if (INFL < 0) INFL = 0;
dxdt_HSC = KH * INFL * (1.0 - HSC) - DHSC * HSC;
dxdt_FIB = KFP * HSC * (1.0 - FIB / 4.2) - KFR * KFRI * FIB;
double LC  = log10(Vp * 5.82 + 1.0);
double HZ  = H0HCC * exp(BF * (FIB - 1.0)) * (1.0 + AV / (1.0 + exp(-(LC - LV50) / SV)));
dxdt_HCCH = HZ;

$TABLE
capture C_ETV  = 1000.0 * ETVC / EVC;
capture C_TFV  = 1000.0 * TFVC / TVC;
capture C_IFN  = IFNC / IV;
capture LOGV   = log10(V > 1e-3 ? V : 1e-3);
capture LOGS   = log10(S > 1e-4 ? S : 1e-4);
capture LOGE   = EPOS > 0.5 ? log10(E > 1e-6 ? E : 1e-6) : -6.0;
capture DLOGE  = EPOS > 0.5 ? LOGE - LE0 : 0.0;
capture LOGCCC = log10(I * CC / (I0 * C0) + 1e-12);     // total cccDNA vs baseline
capture LOGRNA = log10(I * CC / (I0 * C0) * (1.0 - IEMAX * (IFNC / IV) / ((IFNC / IV) + IEC50)) * (1.0 - AEMAX * ASOL / (ASOL + AEC50)) + 1e-12);
capture LSUP   = LSMAX * (1.0 - (1.0 - ETVE / (ETVE + EEC50)) * (1.0 - TFVE / (TFVE + TEC50)));
capture KILL   = KAP * (1.0 - X) / (1.0 - X0) * (1.0 + GIFN * (IFNC / IV) / ((IFNC / IV) + IEC50));
capture CUMHCC = 1.0 - exp(-HCCH);
capture INFFR  = I / (T + I);
'

chb_mod <- mcode("chb_v2", chb_code, quiet = TRUE)

## ---------------------------------------------------------------------------
## Virtual populations
## ---------------------------------------------------------------------------
## Population-level parameters (fitted values are written by chb_calibrate.R)
CHB_POP <- list(
  LSMU   = 8.043, LSSD = 0.7,     # NUC log-suppression capacity (fitted mean, Chang 2006 67 %)
  KAPMED = 0.000572, KAPOM = 1.5,   # immune killing: median (fitted, Wong cccDNA), log-SD
  THE    = 0.837,                 # HBeAg-loss threshold, log10 fall (fitted, Chang 2006)
  ALTBMED = 40,  ALTBOM = 0.5,    # bystander ALT
  KFROM  = 0.5                    # log-SD of fibrosis regression
)

## Trial-cohort baselines (log10 IU/mL; copies converted with 5.82 copies/IU)
CHB_COHORTS <- list(
  eplus    = list(EPOS = 1, LV0 = 9.62 - 0.765, LVSD = 0.85, LS0 = 4.3, LSSD = 0.6,
                  LE0 = 2.5, LESD = 0.7, I0 = 0.5, F0 = 1.8, FSD = 0.8, FC = NA),
  eminus   = list(EPOS = 0, LV0 = 7.6 - 0.765,  LVSD = 1.1,  LS0 = 3.4, LSSD = 0.6,
                  LE0 = 0,   LESD = 0,   I0 = 0.2, F0 = 2.1, FSD = 0.9, FC = 0.10),
  tdfplus  = list(EPOS = 1, LV0 = 8.64 - 0.765, LVSD = 0.85, LS0 = 4.3, LSSD = 0.6,
                  LE0 = 2.5, LESD = 0.7, I0 = 0.5, F0 = 1.8, FSD = 0.8, FC = NA),
  tdfminus = list(EPOS = 0, LV0 = 6.86 - 0.765, LVSD = 1.1,  LS0 = 3.4, LSSD = 0.6,
                  LE0 = 0,   LESD = 0,   I0 = 0.2, F0 = 2.1, FSD = 0.9, FC = 0.10),
  cirrhosis = list(EPOS = 0, LV0 = 6.0, LVSD = 1.3, LS0 = 3.3, LSSD = 0.6,
                  LE0 = 0,   LESD = 0,   I0 = 0.2, F0 = 3.75, FSD = 0.15, FC = 0.10)
)

chb_pop <- function(n, cohort = "eplus", seed = 1, pop = CHB_POP, fc_pos = NULL) {
  set.seed(seed)
  co <- CHB_COHORTS[[cohort]]
  fc <- if (is.na(co$FC)) (if (is.null(fc_pos)) param(chb_mod)$FC else fc_pos) else co$FC
  tn <- function(m, s, lo, hi) pmin(pmax(rnorm(n, m, s), lo), hi)
  data.frame(
    ID    = seq_len(n),
    EPOS  = co$EPOS,
    LV0   = tn(co$LV0, co$LVSD, 4.0, 10.5),
    LS0   = tn(co$LS0, co$LSSD, 1.5, 5.5),
    LE0   = if (co$EPOS == 1) tn(co$LE0, co$LESD, 0.5, 4) else 0,
    I0    = co$I0,
    FC    = fc,
    F0    = tn(co$F0, co$FSD, 0, 4),
    KAP   = pop$KAPMED * exp(rnorm(n, 0, pop$KAPOM)),
    LSMAX = pmax(rnorm(n, pop$LSMU, pop$LSSD), 1),
    ALTB  = pop$ALTBMED * exp(rnorm(n, 0, pop$ALTBOM)),
    KFRI  = exp(rnorm(n, 0, pop$KFROM))
  )
}

## ---------------------------------------------------------------------------
## Regimens (time in days; dose amounts in mg, Peg-IFN in ug)
## ---------------------------------------------------------------------------
chb_regimen <- function(arm = c("none", "ETV", "TDF", "PEG", "ETV+PEG", "ETV+ASO",
                                "TDF+ASO", "ETV_0.1"),
                        nuc_days = 3650, peg_weeks = 48, peg_start = 0,
                        aso_weeks = 24, aso_start = 0) {
  arm <- match.arg(arm)
  e <- list()
  if (arm %in% c("ETV", "ETV+PEG", "ETV+ASO"))
    e[[length(e) + 1]] <- ev(cmt = "ETVGUT", amt = 0.5, ii = 1, addl = nuc_days - 1)
  if (arm == "ETV_0.1")
    e[[length(e) + 1]] <- ev(cmt = "ETVGUT", amt = 0.1, ii = 1, addl = nuc_days - 1)
  if (arm %in% c("TDF", "TDF+ASO"))
    e[[length(e) + 1]] <- ev(cmt = "TDFGUT", amt = 300, ii = 1, addl = nuc_days - 1)
  if (arm %in% c("PEG", "ETV+PEG"))
    e[[length(e) + 1]] <- ev(cmt = "IFNSC", amt = 180, ii = 7, addl = peg_weeks - 1, time = peg_start)
  if (arm %in% c("ETV+ASO", "TDF+ASO")) {
    # B-Clear group 1: 300 mg weekly x 24 wk + loading doses on days 4 and 11
    e[[length(e) + 1]] <- ev(cmt = "ASOSC", amt = 300, ii = 7, addl = aso_weeks - 1, time = aso_start)
    e[[length(e) + 1]] <- ev(cmt = "ASOSC", amt = 300, time = aso_start + c(3, 10))
  }
  if (!length(e)) return(ev(cmt = "ETVGUT", amt = 0, time = 0))
  Reduce(c, e)
}

## Run a regimen for a population; returns one row per ID x output time.
chb_run <- function(pop, regimen, end = 336, delta = 7, add = numeric(0), param_over = list()) {
  m <- if (length(param_over)) param(chb_mod, param_over) else chb_mod
  out <- mrgsim_ei(m, regimen, idata = pop, end = end, delta = delta, add = add,
                   maxsteps = 1e6, rtol = 1e-8, atol = 1e-10, output = "df",
                   carry_out = "EPOS")
  out
}

## Endpoint helpers. LLOQ thresholds are in IU/mL.
LLOQ_300c <- 300 / 5.82   # 51.5 IU/mL (Chang/Lai 2006)
LLOQ_400c <- 400 / 5.82   # 68.7 IU/mL (Marcellin 2008)
chb_endpoints <- function(out, t) {
  d <- out[abs(out$time - t) < 1e-6, ]
  data.frame(
    n          = nrow(d),
    und300     = mean(d$V < LLOQ_300c),
    und400     = mean(d$V < LLOQ_400c),
    lt1e5c     = mean(d$V * 5.82 < 1e5),
    lt2e4c     = mean(d$V * 5.82 < 2e4),
    eloss      = if (all(d$EPOS == 1)) mean(d$DLOGE < -CHB_POP$THE) else NA,
    sloss      = mean(d$S < 0.05),
    altnorm    = mean(d$ALT < 40),
    meanlogV   = mean(d$LOGV),
    meanLOGS   = mean(d$LOGS)
  )
}

## Named scenarios used by the validation script and the Shiny app.
chb_scenarios <- function() list(
  "Untreated"                  = list(arm = "none"),
  "Entecavir 0.5 mg QD"        = list(arm = "ETV"),
  "Tenofovir DF 300 mg QD"     = list(arm = "TDF"),
  "Peg-IFN-a2a 180 ug QW x48"  = list(arm = "PEG"),
  "ETV + Peg-IFN add-on (wk 0)" = list(arm = "ETV+PEG"),
  "ETV + bepirovirsen 24 wk"   = list(arm = "ETV+ASO"),
  "Entecavir 0.1 mg QD"        = list(arm = "ETV_0.1"),
  "ETV 48 wk then stop"        = list(arm = "ETV", nuc_days = 336)
)
