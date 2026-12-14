## ============================================================================
## Chronic Hepatitis C (CHC) — mrgsolve QSP model, v2 (validated rebuild)
## ----------------------------------------------------------------------------
## v1 (2026-06-23) never compiled: all 20 compartments were declared in both
## $CMT and $INIT ("Duplicated model names"); the Shiny app embedded a second
## copy of the same code. Patched, an untreated patient cleared HCV within a
## week (CTL killing 0.1/h on top of delta), ALT peaked at 5.4 million U/L,
## and four of the seven regimens returned NaN. v2 is a rebuild; see
## HCV_validation_report.md.
##
## Usage (sourceable; nothing is simulated on source):
##   source("HCV_mrgsolve_model.R")
##   pop <- hcv_pop(400, "ion3")                         # virtual GT1 cohort
##   out <- hcv_run(pop, hcv_regimen("LDV/SOF", weeks = 8))
##   hcv_svr(out, eot = 56)                              # SVR12 fraction
##   hcv_scenarios()                                     # named scenarios
##
## TIME UNIT: days everywhere. Doses in mg (Peg-IFN in ug). Concentrations in
## ng/mL (RBV ug/mL). HCV RNA in IU/mL. Liver: T = uninfected hepatocyte
## fraction; I = number of HCV-RNA-positive hepatocytes in the whole liver;
## W = total intracellular HCV RNA in the liver (copies); m = W/I.
##
## Structure (24 ODEs)
##   PK (16): SOF gut / SOF plasma / GS-331007 plasma / hepatic SOF-TP (relative)
##            LDV gut/central; VEL gut/central; GLE gut/central; PIB gut/central;
##            RBV gut/central; Peg-IFN-a2a SC depot/central.
##   Disease (8): T, I, W, V (serum HCV RNA), ALT, HSC activation,
##            FIB (Metavir, continuous), HCCH (cumulative HCC hazard).
##
## Virology (multiscale, Guedj 2013 PMID 23431163; Rong 2013 PMID 23935469):
##   intracellular RNA replicates with logistic saturation,
##     births per copy b = ALPHA (1 - eps_a) (1 - m/RMAX),
##   and is lost by export (RHO (1 - eps_s)) and degradation (MU). Infected
##   cells die at DEL (immune; Neumann 1998 PMID 9756471). A cell whose last
##   RNA copy is lost is cured (non-cytolytic): with Poisson-distributed copies,
##   cure flux = kd * W * exp(-lambda), m = lambda / (1 - exp(-lambda)).
##   Cure boundary (Snoeck 2010 PMID 20463660): when I < 1 cell, infection and
##   virion production stop for good (ALIVE = 0).
##   DAAs: SOF, NS3/4A PI and NS5A inhibitors block replication (eps_a); NS5A
##   inhibitors also block assembly/secretion (eps_s; Guedj 2013 99 % / 99.8 %).
##   Peg-IFN and RBV block replication (eps_a), with patient-level IFN Emax.
##   Every untreated virtual patient is an EXACT steady state: beta, RMAX, PV,
##   regeneration vacancy and ALT production are solved from the baseline.
##
## Calibrated (fitted) parameters are listed in HCV_calibrate.R and
## HCV_validation_anchors.csv; everything else is a sourced value or a
## flagged assumption.
## ============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

hcv_code <- '
$PROB CHC QSP v2 (days). See header of HCV_mrgsolve_model.R.

$PARAM @annotated
// ---- Sofosbuvir: SOF -> GS-331007 (plasma marker) and hepatic SOF-TP ----
SKA    : 48     : SOF absorption (/d; Tmax 0.5-1 h)
SKEL   : 33.3   : SOF plasma elimination (/d; t1/2 0.5 h)
GFR    : 0.4915 : GS-331007 mass formed per mg SOF (MW 260/529)
GCL    : 363    : GS-331007 CL/F (L/d; AUCtau ~13,000 ng.h/mL)
GV     : 590    : GS-331007 V/F (L; t1/2 27 h)
TPK    : 0.693  : SOF-TP hepatic loss (/d; t1/2 24 h, assumption)
TPEC50 : 0.5456 : SOF-TP EC50, relative to 400 mg SS mean (fitted, FISSION GT2)
SGT3   : 1.638  : SOF-TP EC50 fold-shift for GT3 (fitted, FISSION GT3)
// ---- Ledipasvir (label HCV pts: Cmax 323, AUCtau 7290 ng.h/mL, t1/2 47 h) ----
LKA    : 24     : LDV ka (/d)
LCL    : 296    : LDV CL/F (L/d)
LV     : 838    : LDV V/F (L)
LEC50  : 0.0276 : LDV EC50 GT1a replicon (ng/mL; 0.031 nM)
// ---- Velpatasvir (label: Cmax 259, AUCtau 2970, t1/2 15 h) ----
VKA    : 29     : VEL ka (/d)
VCL    : 808    : VEL CL/F (L/d)
VV     : 729    : VEL V/F (L)
VEC50  : 0.0124 : VEL EC50 GT1a replicon (ng/mL; 0.014 nM)
// ---- Glecaprevir (label: Cmax 597, AUC24 4800, t1/2 6 h) ----
GKA    : 7.2    : GLE ka (/d)
GCLG   : 1500   : GLE CL/F (L/d)
GVG    : 541    : GLE V/F (L)
GEC50  : 0.713  : GLE EC50 GT1a replicon (ng/mL; 0.85 nM)
// ---- Pibrentasvir (label: Cmax 110, AUC24 1430, t1/2 13 h) ----
PKA    : 12     : PIB ka (/d)
PCL    : 2014   : PIB CL/F (L/d)
PV_    : 1573   : PIB V/F (L)
PEC50  : 0.0020 : PIB EC50 GT1a replicon (ng/mL; 1.8 pM)
// ---- Ribavirin (Css ~2.5 ug/mL at 1000-1200 mg/d; t1/2 ~12 d multiple dose) ----
RKA    : 24     : RBV ka (/d)
RCL    : 440    : RBV CL/F (L/d)
RV     : 7885   : RBV V/F (L)
REC50  : 1.0    : RBV EC50 (ug/mL, assumption)
ERBV   : 0.390  : RBV max replication block (fitted, Fried 2002 PEG mono vs PR)
// ---- Peg-IFN-a2a (Cmax1 14, SS 25/16 ng/mL; same PK as CHB v2) ----
IKA    : 0.455  : SC absorption (/d)
ICL    : 1.198  : CL/F (L/d)
IV     : 7.156  : V/F (L)
IEC50  : 1.0    : IFN EC50 (ng/mL, assumption)
// ---- DAA class Emax (Guedj 2013 daclatasvir; PI assumed like NS5A for eps_a) ----
EA5A   : 0.99   : NS5A inhibitor max replication block
ES5A   : 0.998  : NS5A inhibitor max assembly/secretion block
EAPI   : 0.99   : NS3/4A PI max replication block (assumption)
// ---- Virology ----
ALPHA  : 40     : Max intracellular RNA replication rate (/copy/d; Guedj 2013)
RHO    : 8.2    : RNA export/assembly rate (/d; Guedj 2013 order)
CV     : 22.3   : Serum virion clearance (/d; t1/2 45 min, Guedj 2013)
NHEP   : 2.0e11 : Hepatocytes per liver
KREG   : 0.5    : Regeneration of vacant hepatocyte space (/d, assumption)
DT     : 0.0019 : Uninfected hepatocyte turnover (/d; t1/2 ~1 y, assumption)
// ---- Patient-level (overridden by idata) ----
GT     : 1      : Genotype code 1=1a 2=1b 3=GT2 4=GT3 5=GT4-6
RAS    : 0      : Baseline NS5A RAS (>100-fold LDV; Y93H for GT3)
LV0    : 6.4    : Baseline log10 HCV RNA (IU/mL)
I0F    : 0.15   : Baseline infected hepatocyte fraction
M0     : 10     : Baseline HCV RNA copies per infected cell
DEL    : 0.14   : Infected-cell death rate (/d; Neumann 1998 median)
MU     : 0.562  : Intracellular RNA degradation (/d; fitted median)
ELOG   : 1.0    : Patient IFN Emax on logit scale
ALT0   : 70     : Baseline ALT (U/L)
F0     : 1.5    : Baseline Metavir fibrosis (continuous 0-4+)
KFPI   : 1      : Patient multiplier on fibrogenesis
KFRI   : 1      : Patient multiplier on fibrosis regression
// ---- Liver injury / fibrosis / HCC ----
ALTN   : 25     : Normal ALT (U/L)
KALT   : 0.354  : ALT elimination (/d; t1/2 47 h)
KHSC   : 0.0231 : HSC activation turnover (/d; t1/2 30 d, assumption)
KFP    : 3.197e-4 : Fibrogenesis per unit inflammation (/d; fitted, Poynard 1997)
KFR    : 9.666e-5 : Fibrosis regression (/d; fitted, DAmbrosio 2012)
HS50   : 0.2    : Inflammation that halves regression (assumption)
H0     : 1.211e-5 : HCC hazard at F = 4, no inflammation (/d; fitted, van der Meer 2012)
BH     : 1.0    : HCC hazard log-slope per Metavir unit (assumption)
KZ     : 2.0    : HCC hazard increase per unit inflammation (assumption)

$CMT @annotated
SOFG  : SOF gut (mg)
SOFP  : SOF plasma (mg)
GSC   : GS-331007 central (mg)
TP    : Hepatic SOF-TP (relative to 400 mg SS mean)
LDVG  : LDV gut (mg)
LDVC  : LDV central (mg)
VELG  : VEL gut (mg)
VELC  : VEL central (mg)
GLEG  : GLE gut (mg)
GLEC  : GLE central (mg)
PIBG  : PIB gut (mg)
PIBC  : PIB central (mg)
RBVG  : RBV gut (mg)
RBVC  : RBV central (mg)
IFNSC : Peg-IFN SC depot (ug)
IFNC  : Peg-IFN central (ug)
T     : Uninfected hepatocyte fraction
I     : HCV-RNA-positive hepatocytes (cells per liver)
W     : Intracellular HCV RNA (copies per liver)
V     : Serum HCV RNA (IU/mL)
ALT   : ALT (U/L)
HSC   : HSC activation (inflammation units)
FIB   : Metavir fibrosis (continuous)
HCCH  : Cumulative HCC hazard

$GLOBAL
// lambda from m = lambda / (1 - exp(-lambda)), m >= 1 (zero-truncated Poisson mean)
double lam_of_m(double m) {
  if (m <= 1.0 + 1e-9) return 0.0;
  double l = (m < 1.5) ? 2.0 * (m - 1.0) : m;
  for (int k = 0; k < 30; ++k) {
    double e = exp(-l);
    double f = l - m * (1.0 - e);
    double fp = 1.0 - m * e;
    if (fabs(fp) < 1e-12) break;
    double ln = l - f / fp;
    if (ln <= 0) ln = l / 2.0;
    if (fabs(ln - l) < 1e-12 * (1.0 + l)) { l = ln; break; }
    l = ln;
  }
  return l;
}

$MAIN
// genotype / RAS fold-shifts on replicon EC50 (label microbiology; see report)
double sL = 1.0;
double sV = 1.0;
double sG = 1.0;
double sP = 1.0;
double sS = 1.0;
double gt23 = 0.0;
if (GT == 2) { sL = 0.13;  sV = 1.14; sG = 1.11; sP = 2.4; }
if (GT == 3) { sL = 680;   sV = 0.71; sG = 2.6;  sP = 2.8; gt23 = 1.0; }
if (GT == 4) { sL = 5400;  sV = 0.29; sG = 2.2;  sP = 1.2; sS = SGT3; gt23 = 1.0; }
if (GT == 5) { sL = 12.6;  sV = 0.64; sG = 3.3;  sP = 1.1; }
if (RAS > 0.5) { sL *= 300; sV *= 100; sP *= 3; }

// baseline steady state (exact, per patient)
double V0   = pow(10.0, LV0);
double I0   = I0F * NHEP;
double W0   = M0 * I0;
double kd0  = RHO + MU;
double lam0 = lam_of_m(M0);
double c0   = kd0 * M0 * exp(-lam0);                 // per-cell cure rate at baseline
double b0   = kd0 + DEL - (DEL + c0) / M0;           // births per copy at baseline
double RMAX = M0 / (1.0 - b0 / ALPHA);
double vac0 = (DT * (1.0 - I0F) + DEL * I0F) / (KREG + DT);
double T0   = 1.0 - I0F - vac0;
double BETA = (DEL + c0) * I0 / (NHEP * V0 * T0);
double PVR  = CV * V0 / (RHO * W0);
double EMI  = 1.0 / (1.0 + exp(-(ELOG)));             // patient IFN Emax

T_0 = T0; I_0 = I0; W_0 = W0; V_0 = V0;
ALT_0 = ALT0; FIB_0 = F0;
HSC_0 = (ALT0 > ALTN) ? (ALT0 - ALTN) / ALTN : 0.0;
HCCH_0 = 0;

$ODE
// ---- PK ----
double CG  = GSC / GV * 1000.0;           // GS-331007 ng/mL
double CL_ = LDVC / LV * 1000.0;          // LDV ng/mL
double CVn = VELC / VV * 1000.0;          // VEL ng/mL
double CGL = GLEC / GVG * 1000.0;         // GLE ng/mL
double CP  = PIBC / PV_ * 1000.0;         // PIB ng/mL
double CR  = RBVC / RV;                   // RBV ug/mL
double CI  = IFNC / IV;                   // Peg-IFN ng/mL

dxdt_SOFG  = -SKA * SOFG;
dxdt_SOFP  =  SKA * SOFG - SKEL * SOFP;
dxdt_GSC   =  GFR * SKEL * SOFP - GCL / GV * GSC;
dxdt_TP    =  TPK * (SKEL * SOFP / 400.0) - TPK * TP;
dxdt_LDVG  = -LKA * LDVG;  dxdt_LDVC = LKA * LDVG - LCL / LV * LDVC;
dxdt_VELG  = -VKA * VELG;  dxdt_VELC = VKA * VELG - VCL / VV * VELC;
dxdt_GLEG  = -GKA * GLEG;  dxdt_GLEC = GKA * GLEG - GCLG / GVG * GLEC;
dxdt_PIBG  = -PKA * PIBG;  dxdt_PIBC = PKA * PIBG - PCL / PV_ * PIBC;
dxdt_RBVG  = -RKA * RBVG;  dxdt_RBVC = RKA * RBVG - RCL / RV * RBVC;
dxdt_IFNSC = -IKA * IFNSC; dxdt_IFNC = IKA * IFNSC - ICL / IV * IFNC;

// ---- PD ----
double uL = CL_ / (LEC50 * sL);
double uV = CVn / (VEC50 * sV);
double uP = CP / (PEC50 * sP);
double fL = uL / (1 + uL);
double fV = uV / (1 + uV);
double fP = uP / (1 + uP);
double fG = CGL / (CGL + GEC50 * sG);
double eSOF = TP / (TP + TPEC50 * sS);
double ePI  = EAPI * fG;
double eIFN = EMI * CI / (CI + IEC50);
double eRBV = ERBV * CR / (CR + REC50);
double ea = 1.0 - (1.0 - eSOF) * (1.0 - EA5A * fL) * (1.0 - EA5A * fV) * (1.0 - EA5A * fP)
                * (1.0 - ePI) * (1.0 - eIFN) * (1.0 - eRBV);
double es = 1.0 - (1.0 - ES5A * fL) * (1.0 - ES5A * fV) * (1.0 - ES5A * fP);

// ---- virology ----
double Ip    = (I > 1e-300) ? I : 1e-300;
double m     = W / Ip; if (m < 1.0) m = 1.0;
double lam   = lam_of_m(m);
double kd    = RHO * (1.0 - es) + MU;
double mb    = (m < RMAX) ? m : RMAX;
double b     = ALPHA * (1.0 - ea) * (1.0 - mb / RMAX);
double cure  = kd * W * exp(-lam);
if (cure > kd * I) cure = kd * I;
double ALIVE = (I >= 1.0) ? 1.0 : 0.0;
double inf   = ALIVE * BETA * V * T * NHEP;          // new infected cells per day

dxdt_T = KREG * (1.0 - T - I / NHEP) - DT * T - inf / NHEP + cure / NHEP;
dxdt_I = inf - DEL * I - cure;
dxdt_W = (b - kd - DEL) * W + inf;
if (ALIVE < 0.5) {            // below the cure boundary: the sub-cellular remnant only decays
  dxdt_I = -(DEL + kd) * I;
  dxdt_W = -(DEL + kd) * W;
}
dxdt_V = ALIVE * PVR * RHO * (1.0 - es) * W - CV * V;

// ---- liver ----
double ALTSS = ALTN + (ALT0 - ALTN) * I / I0;
dxdt_ALT = KALT * (ALTSS - ALT);
double Z = (ALT > ALTN) ? (ALT - ALTN) / ALTN : 0.0;
dxdt_HSC = KHSC * (Z - HSC);
double Hp = (HSC > 0) ? HSC : 0.0;
dxdt_FIB = KFP * KFPI * Hp * (1.0 - FIB / 6.0) - KFR * KFRI * FIB / (1.0 + Hp / HS50);
dxdt_HCCH = H0 * exp(BH * (FIB - 4.0)) * (1.0 + KZ * Hp);

$TABLE
capture C_GS  = GSC / GV * 1000.0;
capture C_LDV = LDVC / LV * 1000.0;
capture C_VEL = VELC / VV * 1000.0;
capture C_GLE = GLEC / GVG * 1000.0;
capture C_PIB = PIBC / PV_ * 1000.0;
capture C_RBV = RBVC / RV;
capture C_IFN = IFNC / IV;
capture LOGV  = log10(V + 1e-3);
capture LOGI  = log10(I + 1e-3);
capture MPC   = (I > 1e-12) ? W / I : 0.0;
capture CURED = (I < 1.0) ? 1.0 : 0.0;
capture PHCC  = 1.0 - exp(-HCCH);
capture EPSA  = ea;
capture EPSS  = es;
capture ALIVEF = ALIVE;
'

hcv_mod <- mcode("hcv_qsp_v2", hcv_code, quiet = TRUE)

## ---------------------------------------------------------------------------
## Population parameters (medians / IIV). Fitted values are set in
## HCV_calibrate.R and written back here (see report section 2).
## ---------------------------------------------------------------------------
HCV_POP <- list(
  MUMED = 0.5619, MUOM = 0.30,        # RNA degradation: median fitted (ION-3), IIV fixed (assumption)
  DELMED = 0.14, DELOM = 0.9,         # Neumann 1998: t1/2 1.7-70 d
  M0MED = 10, M0OM = 0.5,             # copies per infected cell (assumption)
  I0MED = 0.15, I0OM = 0.6,           # infected fraction (Kandathil 2013: 21-45 % at high VL)
  EMU = -1.452, ESD = 1.5, EGT23 = 1.695, # IFN Emax logit: GT1 mean (fitted) / SD (assumption) / GT2-3 shift (fitted)
  ALTXMED = 40, ALTXOM = 0.6,         # ALT excess over normal at baseline
  KFPOM = 0.8, KFROM = 0.8,
  RAS1A = 0.08, RASG3 = 0.09          # baseline NS5A RAS prevalence (assumption)
)

## Trial-like cohorts. gt = probabilities for codes 1..5; cirr = fraction F4.
HCV_COHORTS <- list(
  ion3       = list(gt = c(.80, .20, 0, 0, 0),    lv = 6.5, cirr = 0,    fmu = 1.5),
  ion1       = list(gt = c(.67, .33, 0, 0, 0),    lv = 6.4, cirr = 0.16, fmu = 1.6),
  electron   = list(gt = c(.80, .20, 0, 0, 0),    lv = 6.3, cirr = 0,    fmu = 1.5),
  astral1    = list(gt = c(.34, .19, .17, 0, .30), lv = 6.3, cirr = 0.19, fmu = 1.8),
  gt2        = list(gt = c(0, 0, 1, 0, 0),        lv = 6.3, cirr = 0.14, fmu = 1.6),
  gt3        = list(gt = c(0, 0, 0, 1, 0),        lv = 6.2, cirr = 0.20, fmu = 1.8),
  gt3_nc     = list(gt = c(0, 0, 0, 1, 0),        lv = 6.2, cirr = 0,    fmu = 1.5),
  endurance1 = list(gt = c(.45, .55, 0, 0, 0),    lv = 6.2, cirr = 0,    fmu = 1.3),
  gt1_pr     = list(gt = c(.65, .35, 0, 0, 0),    lv = 6.2, cirr = 0.12, fmu = 1.8),
  gt1_pr_hi  = list(gt = c(.65, .35, 0, 0, 0),    lv = 6.7, cirr = 0.12, fmu = 1.8, lvmin = 5.9),
  gt23_pr    = list(gt = c(0, 0, .5, .5, 0),      lv = 6.0, cirr = 0.10, fmu = 1.6),
  neutrino   = list(gt = c(.69, .20, 0, 0, .11),  lv = 6.4, cirr = 0.17, fmu = 1.8),
  advanced   = list(gt = c(.60, .40, 0, 0, 0),    lv = 6.2, cirr = 0.54, fmu = 3.4, fmin = 3),
  natural    = list(gt = c(.60, .40, 0, 0, 0),    lv = 6.2, cirr = 0,    fmu = 0, fsd = 0)
)

hcv_pop <- function(n, cohort = "ion3", seed = 1, pop = HCV_POP) {
  set.seed(seed)
  co <- HCV_COHORTS[[cohort]]
  tn <- function(mu, s, lo, hi) pmin(pmax(rnorm(n, mu, s), lo), hi)
  gt <- sample(1:5, n, replace = TRUE, prob = co$gt)
  rasp <- ifelse(gt == 1, pop$RAS1A, ifelse(gt == 4, pop$RASG3, 0))
  cir <- runif(n) < co$cirr
  fsd <- if (is.null(co$fsd)) 0.8 else co$fsd
  fmin <- if (is.null(co$fmin)) 0 else co$fmin
  f0 <- ifelse(cir, 4, tn(co$fmu, fsd, fmin, 3.4))
  lv <- tn(co$lv, 0.6, if (is.null(co$lvmin)) 4.0 else co$lvmin, 7.8)
  data.frame(
    ID   = seq_len(n),
    GT   = gt,
    RAS  = as.numeric(runif(n) < rasp),
    LV0  = lv,
    I0F  = pmin(pop$I0MED * exp(rnorm(n, 0, pop$I0OM)), 0.5),
    M0   = pmax(pop$M0MED * exp(rnorm(n, 0, pop$M0OM)), 2),
    DEL  = pmin(pmax(pop$DELMED * exp(rnorm(n, 0, pop$DELOM)), 0.01), 0.7),
    MU   = pmin(pmax(pop$MUMED * exp(rnorm(n, 0, pop$MUOM)), 0.02), 5),
    ELOG = pop$EMU + pop$EGT23 * (gt %in% c(3, 4)) + rnorm(n, 0, pop$ESD),
    ALT0 = 25 + pop$ALTXMED * exp(rnorm(n, 0, pop$ALTXOM)),
    F0   = f0,
    KFPI = exp(rnorm(n, 0, pop$KFPOM)),
    KFRI = exp(rnorm(n, 0, pop$KFROM)),
    CIRR = as.numeric(cir)
  )
}

## ---------------------------------------------------------------------------
## Regimens (doses at label strength; time in days)
## ---------------------------------------------------------------------------
hcv_regimen <- function(arm = c("none", "LDV/SOF", "LDV/SOF+RBV", "SOF/VEL", "SOF/VEL+RBV",
                                "GLE/PIB", "SOF+RBV", "PEG+RBV", "PEG", "SOF+PEG+RBV",
                                "LDV", "VEL", "SOF"),
                        weeks = 12, rbv_mg = 1100, ldv_mg = 90, vel_mg = 100, sof_mg = 400,
                        rbv_bid = FALSE) {
  arm <- match.arg(arm)
  nd <- weeks * 7
  e <- list()
  add <- function(x) e[[length(e) + 1]] <<- x
  if (arm %in% c("LDV/SOF", "LDV/SOF+RBV", "SOF/VEL", "SOF/VEL+RBV", "SOF+RBV", "SOF+PEG+RBV", "SOF"))
    add(ev(cmt = "SOFG", amt = sof_mg, ii = 1, addl = nd - 1))
  if (arm %in% c("LDV/SOF", "LDV/SOF+RBV", "LDV")) add(ev(cmt = "LDVG", amt = ldv_mg, ii = 1, addl = nd - 1))
  if (arm %in% c("SOF/VEL", "SOF/VEL+RBV", "VEL")) add(ev(cmt = "VELG", amt = vel_mg, ii = 1, addl = nd - 1))
  if (arm == "GLE/PIB") {
    add(ev(cmt = "GLEG", amt = 300, ii = 1, addl = nd - 1))
    add(ev(cmt = "PIBG", amt = 120, ii = 1, addl = nd - 1))
  }
  # RBV 600 mg BID: plasma t1/2 ~12 d keeps the peak-trough swing < 2 %, so the
  # BID doses are given as an equivalent zero-order input (rbv_bid = TRUE gives discrete doses)
  if (grepl("RBV", arm)) {
    if (rbv_bid) add(ev(cmt = "RBVG", amt = rbv_mg / 2, ii = 0.5, addl = 2 * nd - 1))
    else add(ev(cmt = "RBVC", amt = rbv_mg * nd, rate = rbv_mg))
  }
  if (arm %in% c("PEG+RBV", "PEG", "SOF+PEG+RBV")) add(ev(cmt = "IFNSC", amt = 180, ii = 7, addl = weeks - 1))
  if (!length(e)) return(ev(cmt = "SOFG", amt = 0, time = 0))
  Reduce(c, e)
}

## Run a regimen for a population; one row per ID x output time.
hcv_run <- function(pop, regimen, end = 365, delta = 7, add = numeric(0), param_over = list(),
                    rtol = 1e-8, atol = 1e-6) {
  m <- if (length(param_over)) param(hcv_mod, param_over) else hcv_mod
  sim <- function(p, rt, at) mrgsim_ei(m, regimen, idata = p, end = end, delta = delta, add = add,
            maxsteps = 5e6, rtol = rt, atol = at, output = "df",
            carry_out = c("GT", "RAS", "CIRR"), recover = "F0")
  out <- tryCatch(suppressMessages(sim(pop, rtol, atol)), error = function(e) NULL)
  if (!is.null(out)) return(out)
  # rare stiff patient: simulate one by one and relax the tolerance only where needed
  do.call(rbind, lapply(seq_len(nrow(pop)), function(i)
    tryCatch(suppressMessages(sim(pop[i, , drop = FALSE], rtol, atol)),
             error = function(e) sim(pop[i, , drop = FALSE], 1e-6, 1e-3))))
}

## SVR12: cure boundary crossed (I < 1 cell) by EOT + 12 wk, and HCV RNA < 15 IU/mL then.
hcv_svr <- function(out, eot, lloq = 15) {
  d <- out[abs(out$time - (eot + 84)) < 1e-6, ]
  d <- d[!duplicated(d$ID, fromLast = TRUE), ]
  mean(d$CURED > 0.5 & d$V < lloq)
}

## Endpoint table at a set of times.
hcv_at <- function(out, t) {
  d <- out[abs(out$time - t) < 1e-6, ]
  d[!duplicated(d$ID, fromLast = TRUE), ]
}

## Named scenarios (arm, weeks, cohort) used by validation and Shiny.
hcv_scenarios <- function() list(
  "Untreated"                    = list(arm = "none",        weeks = 12, cohort = "ion1"),
  "LDV/SOF 12 wk (GT1)"          = list(arm = "LDV/SOF",     weeks = 12, cohort = "ion1"),
  "LDV/SOF 8 wk (GT1, non-cirr)" = list(arm = "LDV/SOF",     weeks = 8,  cohort = "ion3"),
  "SOF/VEL 12 wk (pangenotypic)" = list(arm = "SOF/VEL",     weeks = 12, cohort = "astral1"),
  "GLE/PIB 8 wk (GT1, non-cirr)" = list(arm = "GLE/PIB",     weeks = 8,  cohort = "endurance1"),
  "SOF/VEL 12 wk (GT3)"          = list(arm = "SOF/VEL",     weeks = 12, cohort = "gt3"),
  "SOF+RBV 24 wk (GT3)"          = list(arm = "SOF+RBV",     weeks = 24, cohort = "gt3"),
  "Peg-IFN+RBV 48 wk (GT1)"      = list(arm = "PEG+RBV",     weeks = 48, cohort = "gt1_pr"),
  "LDV/SOF+RBV 6 wk (GT1)"       = list(arm = "LDV/SOF+RBV", weeks = 6,  cohort = "electron")
)
