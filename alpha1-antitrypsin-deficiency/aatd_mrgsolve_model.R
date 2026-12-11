## ============================================================================
## Alpha-1 Antitrypsin Deficiency (AATD, PI*ZZ) — QSP model
## ============================================================================
## Version : 2.0 (2026-12-11) — rebuilt during scheduled validation.
##           v1.0 (2026-06-24) did not compile and is described in
##           aatd_validation_report.md.
## Units   : time in days; AAT amounts in micromol, AAT concentrations in uM
##           (1 uM AAT = 52 mg/L = 5.2 mg/dL); ELF neutrophil elastase in nM;
##           CT lung density (PD15, TLC) in g/L; FEV1 in L and % predicted;
##           ALT in U/L; hepatic globule burden on the 0-9 PAS-D score.
##
## Structure (23 ODE states)
##   PK      AAT_C, AAT_P                serum AAT (central/peripheral)
##           ELF_A                       epithelial lining fluid AAT
##           SIR_D, SIR_E                fazirsiran depot / RISC effect
##           NEI_D, NEI_C                alvelestat depot / central
##           AAV_E                       investigational AAV expression
##   Lung    PMN, IL8, NE, MMP12         protease-antiprotease balance
##           VAL360, DESM                NE activity biomarkers
##           DENS, FEV1                  CT lung density, spirometry
##   Liver   Z_ER, Z_POL, ERS            Z-AAT monomer, polymer, ER stress
##           ALT, HSC, COLL, FIB         injury, stellate cells, fibrosis
##   Book    CUMEL                       cumulative elastin loss (mass-balance)
##
## Calibration anchors (all PMIDs verified against PubMed, see
## aatd_references.md):
##   Wewers 1987 NEJM 3494198      ZZ serum AAT 30 mg/dL (5.8 uM) -> trough
##                                 126 mg/dL on 60 mg/kg/wk; anti-NE capacity
##                                 5.4 -> 13.3 uM; ELF AAT 0.46 -> 1.89 uM (d6)
##   Chapman 2015 Lancet 26026936  RAPID: lung density (PD15, TLC) -2.19 g/L/yr
##                                 placebo vs -1.45 g/L/yr A1PI (diff 0.74,
##                                 95% CI 0.06-1.42)
##   McElvaney 2017 LRM 27916480   RAPID-OLE: delayed start -2.26 -> -1.26 g/L/yr
##   Dirksen 1999 AJRCCM 10556107  Danish-Dutch, 250 mg/kg q4wk: 2.6 vs 1.5 g/L/yr
##   NHLBI Registry 1998 9655706   FEV1 decline 54 mL/yr; 5-yr mortality 19 %
##   Strnad 2022 NEJM 35748699     fazirsiran: liver Z-AAT -83 %, serum nadir
##                                 -90 %, globule score 7.4 -> 2.3, ALT normalised
##   Wells 2025 ERJ 40967767       alvelestat 240 mg bid: >90 % blood NE
##                                 suppression and lower Aa-Val360/desmosine;
##                                 120 mg bid: NE suppressed, biomarkers unchanged
## ============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

AATD_MW_KDA <- 52      # alpha-1 antitrypsin monomer, kDa
AATD_WT     <- 70      # reference body weight, kg

## mg/kg of A1PI -> micromol for a WT-kg patient
aatd_amt <- function(mg_per_kg, wt = AATD_WT) mg_per_kg * wt / AATD_MW_KDA

code <- '
$PROB Alpha-1 antitrypsin deficiency (PI*ZZ) QSP model v2.0

$PARAM @annotated
// ---- serum AAT disposition (fitted to Wewers 1987 augmentation PK) --------
CL      : 0.44  : Serum AAT clearance (L/d)
VC      : 3.50  : Central volume (L)
Q       : 1.00  : Intercompartmental clearance (L/d)
VP      : 3.00  : Peripheral volume (L)
SYN_Z   : 2.55  : Endogenous Z-AAT secretion (umol/d, PI*ZZ)
FF_Z    : 0.93  : Anti-NE active fraction of endogenous Z-AAT (-)
FF_AUG  : 0.43  : Anti-NE active fraction of infused plasma-derived A1PI (-)
KELF    : 3.00  : ELF AAT equilibration rate (1/d)
RELF    : 0.080 : Steady-state ELF:serum AAT ratio (-)

// ---- lung protease-antiprotease balance ----------------------------------
KIN_PMN : 0.50  : Lung neutrophil influx (1/d, normalised pool)
KOUT_PMN: 0.50  : Lung neutrophil egress (1/d)
CHEMO   : 0.35  : IL-8 driven neutrophil recruitment (-)
KIN_IL8 : 1.00  : IL-8 production (1/d, normalised)
KOUT_IL8: 1.00  : IL-8 elimination (1/d)
AMP_IL8 : 0.004 : NE-driven IL-8 amplification (1/nM)
KREL_NE : 672   : NE release per unit neutrophil (nM/d)
KASS_NE : 18.0  : AAT-NE association (1/uM/d, ELF)
KCL_NE  : 2.0   : AAT-independent NE clearance (1/d)
KIN_M12 : 1.00  : MMP-12 release from macrophages (1/d, normalised)
KOUT_M12: 1.00  : MMP-12 elimination (1/d)
AMP_M12 : 0.003 : NE-driven MMP-12 induction (1/nM)
SMOKE   : 1.00  : Smoking multiplier on neutrophil influx and MMP-12 (1 = ex-smoker)

// ---- biomarkers of NE activity -------------------------------------------
KVAL    : 0.60  : Aa-Val360 formation per nM free NE (nM/d)
KOUT_VAL: 0.60  : Aa-Val360 elimination (1/d)
KDESM   : 1.00  : Desmosine release per unit elastin loss (-)
KOUT_DES: 1.00  : Desmosine elimination (1/d)

// ---- lung structure and function -----------------------------------------
DMAX_NE : 3.46   : Maximum NE-driven density loss (g/L/yr)
KM_NE   : 100    : Free NE giving half-maximal destruction (nM)
KD_M12  : 0.435  : Density loss per unit MMP-12 (g/L/yr)
DENS_MIN: 8.0    : Lower bound of CT lung density (g/L)
FEV1_PR : 3.60   : Predicted FEV1 (L)
KF_DENS : 0.0180 : FEV1 loss per g/L of density loss (L per g/L)
KF_BASE : 0.0146 : Density-independent FEV1 decline (L/yr)

// ---- hepatic Z-AAT handling ----------------------------------------------
SYN_ER  : 10.0  : Z-AAT entry into the ER (relative units/d)
KPOLY   : 0.0045: Polymerisation of ER Z-AAT (1/d)
KERAD   : 0.45  : ERAD of monomeric Z-AAT (1/d)
KAUTO   : 0.0045: Autophagic clearance of Z polymer (1/d, t1/2 ~154 d)
KERS    : 0.10  : ER stress generation per unit polymer (1/d)
KOUT_ERS: 0.10  : ER stress resolution (1/d)
KALT    : 6.0   : ALT release per unit ER stress (U/L/d)
KOUT_ALT: 0.10  : ALT elimination (1/d)
KHSC    : 0.030 : Stellate cell activation per unit ER stress (1/d)
KOUT_HSC: 0.030 : Stellate cell deactivation (1/d)
HSC_MAX : 3.00  : Maximum activated stellate cell pool (-)
KCOL    : 0.020 : Collagen synthesis per unit activated HSC (1/d)
KOUT_COL: 0.020 : Collagen degradation (1/d)
COL_HOM : 0.7470: Collagen set point at which fibrosis is stable (-)
KFIB    : 0.0720: METAVIR stage change per unit collagen excess (1/d)
IRR_FRAC: 0.40  : Fraction of established fibrosis that cannot regress (-)

// ---- fazirsiran (GalNAc-siRNA, Strnad 2022) ------------------------------
KA_SIR  : 0.50  : Fazirsiran absorption from SC depot (1/d)
KOUT_SIR: 0.0115: RISC-loaded siRNA loss (1/d, t1/2 ~60 d)
EMAX_SIR: 0.93  : Maximum SERPINA1 knockdown (-)
EC50_SIR: 18.0  : Fazirsiran effect-site EC50 (effect units)

// ---- alvelestat (oral NE inhibitor, Wells 2025) --------------------------
KA_NEI  : 12.0  : Alvelestat absorption (1/d)
CL_NEI  : 600   : Alvelestat CL/F (L/d)
V_NEI   : 126   : Alvelestat V/F (L, terminal t1/2 ~3.5 h)
EMAX_NEI: 0.97  : Maximum NE inhibition (-)
IC50_NEI: 0.170 : Alvelestat IC50 (mg/L)
HILL_NEI: 2.0   : Hill coefficient of NE inhibition (-)

// ---- investigational AAV gene transfer -----------------------------------
KON_AAV : 0.10  : Rise of AAV-driven M-AAT expression (1/d)
KOFF_AAV: 0.00040: Loss of AAV-driven expression (1/d)
AAV_SYN : 0.0   : Steady-state M-AAT expression from AAV (umol/d)

// ---- patient descriptors --------------------------------------------------
DENS0   : 45.0  : Baseline CT lung density PD15 at TLC (g/L)
FEV10   : 1.70  : Baseline FEV1 (L)
FIB0    : 2.00  : Baseline METAVIR fibrosis stage (0-4)
GLOB0   : 7.40  : Baseline hepatic globule score (0-9) at reference polymer
AUG_ON  : 0     : Flag, augmentation given as events (bookkeeping only)

$CMT @annotated
AAT_C  : Endogenous Z-AAT, central (umol)
AAT_P  : Endogenous Z-AAT, peripheral (umol)
AUG_C  : Infused A1PI, central (umol)
AUG_P  : Infused A1PI, peripheral (umol)
ELF_A  : ELF endogenous Z-AAT (uM)
ELF_G  : ELF infused A1PI (uM)
PMN    : Lung neutrophils (normalised, 1 = PI*ZZ baseline)
IL8    : Lung IL-8 (normalised)
NE     : Free neutrophil elastase in ELF (nM)
MMP12  : Lung MMP-12 (normalised)
VAL360 : Plasma Aa-Val360 (nM)
DESM   : Desmosine/isodesmosine (normalised)
DENS   : CT lung density PD15 at TLC (g/L)
FEV1   : FEV1 (L)
Z_ER   : Hepatocyte ER Z-AAT monomer (relative)
Z_POL  : Hepatocyte Z-AAT polymer / globule burden (relative)
ERS    : ER stress (normalised, 1 = PI*ZZ baseline)
ALT    : Serum ALT (U/L)
HSC    : Activated hepatic stellate cells (relative)
COLL   : Hepatic collagen (relative)
FIB    : METAVIR fibrosis stage (0-4)
SIR_D  : Fazirsiran SC depot (effect units)
SIR_E  : Fazirsiran RISC effect site (effect units)
NEI_D  : Alvelestat gut depot (mg)
NEI_C  : Alvelestat central (mg)
AAV_E  : AAV expression effect site (-)
CUMEL  : Cumulative lung density lost (g/L, bookkeeping)

$MAIN
// analytic baselines so that the untreated PI*ZZ patient starts at steady state
double ss_aat_c = SYN_Z * VC / CL;                     // umol
AAT_C_0 = ss_aat_c;
AAT_P_0 = (ss_aat_c / VC) * VP;        // peripheral at the same concentration
AUG_C_0 = 0.0;
AUG_P_0 = 0.0;
ELF_A_0 = RELF * ss_aat_c / VC;
ELF_G_0 = 0.0;

// fixed point of the IL-8 / neutrophil / NE loop at baseline
double elf0 = ELF_A_0 * FF_Z;
double ne_i = 0.0;
double il8_i = 1.0;
double pmn_i = 0.0;
for (int i = 0; i < 200; i++) {
  pmn_i = SMOKE * KIN_PMN * (1.0 + CHEMO * il8_i) / KOUT_PMN;
  ne_i  = KREL_NE * pmn_i / (KASS_NE * elf0 + KCL_NE);
  il8_i = KIN_IL8 * (1.0 + AMP_IL8 * ne_i) / KOUT_IL8;
}
IL8_0   = il8_i;
PMN_0   = pmn_i;
NE_0    = ne_i;
MMP12_0 = SMOKE * KIN_M12 * (1.0 + AMP_M12 * NE_0) / KOUT_M12;
VAL360_0= KVAL * NE_0 / KOUT_VAL;

Z_ER_0  = SYN_ER / (KPOLY + KERAD);
Z_POL_0 = KPOLY * Z_ER_0 / KAUTO;
ERS_0   = 1.0;                                          // normalised to baseline
ALT_0   = KALT * ERS_0 / KOUT_ALT;
HSC_0   = KHSC * ERS_0 / (KOUT_HSC + KHSC * ERS_0 / HSC_MAX);
COLL_0  = KCOL * HSC_0 / KOUT_COL;
FIB_0   = FIB0;
DENS_0  = DENS0;
FEV1_0  = FEV10;
DESM_0  = 1.0;

// reference polymer burden used to normalise ER stress and the globule score
double ZPOL_REF = (SYN_ER / (KPOLY + KERAD)) * KPOLY / KAUTO;

$ODE
// ---------- drug exposure --------------------------------------------------
dxdt_SIR_D = -KA_SIR * SIR_D;
dxdt_SIR_E =  KA_SIR * SIR_D - KOUT_SIR * SIR_E;
double kd_sir = EMAX_SIR * SIR_E / (EC50_SIR + SIR_E);          // SERPINA1 knockdown

dxdt_NEI_D = -KA_NEI * NEI_D;
dxdt_NEI_C =  KA_NEI * NEI_D - (CL_NEI / V_NEI) * NEI_C;
double cp_nei = NEI_C / V_NEI;                                   // mg/L
double cph    = pow(cp_nei, HILL_NEI);
double inh_ne = EMAX_NEI * cph / (pow(IC50_NEI, HILL_NEI) + cph); // NE inhibition

dxdt_AAV_E = -KOFF_AAV * AAV_E;   // dosed as an effect-site bolus

// ---------- serum and ELF AAT ---------------------------------------------
double cc = AAT_C / VC;                                          // uM, endogenous
double cp = AAT_P / VP;
double gc = AUG_C / VC;                                          // uM, infused
double gp = AUG_P / VP;
dxdt_AAT_C = SYN_Z * (1.0 - kd_sir) + AAV_SYN * AAV_E / (1.0 + AAV_E)
             - CL * cc - Q * cc + Q * cp;
dxdt_AAT_P = Q * cc - Q * cp;
dxdt_AUG_C = -CL * gc - Q * gc + Q * gp;
dxdt_AUG_P =  Q * gc - Q * gp;
dxdt_ELF_A = KELF * (RELF * cc - ELF_A);
dxdt_ELF_G = KELF * (RELF * gc - ELF_G);
double elf_act = ELF_A * FF_Z + ELF_G * FF_AUG;                  // anti-NE active

// ---------- lung protease-antiprotease balance ----------------------------
dxdt_PMN   = SMOKE * KIN_PMN * (1.0 + CHEMO * IL8) - KOUT_PMN * PMN;
dxdt_IL8   = KIN_IL8 * (1.0 + AMP_IL8 * NE) - KOUT_IL8 * IL8;
dxdt_NE    = KREL_NE * PMN * (1.0 - inh_ne) - KASS_NE * elf_act * NE - KCL_NE * NE;
dxdt_MMP12 = SMOKE * KIN_M12 * (1.0 + AMP_M12 * NE) - KOUT_M12 * MMP12;

// ---------- lung structure -------------------------------------------------
double destructible = (DENS - DENS_MIN) / (DENS0 - DENS_MIN);
if (destructible < 0.0) destructible = 0.0;
if (destructible > 1.0) destructible = 1.0;
double dens_loss = destructible *
                   (DMAX_NE * NE / (KM_NE + NE) + KD_M12 * MMP12) / 365.0;
dxdt_DENS  = -dens_loss;
dxdt_CUMEL =  dens_loss;
dxdt_FEV1  = -(KF_DENS * dens_loss * 365.0 + KF_BASE) / 365.0;

dxdt_VAL360 = KVAL * NE - KOUT_VAL * VAL360;
dxdt_DESM   = KDESM * (dens_loss * 365.0 / 2.19) - KOUT_DES * DESM;

// ---------- hepatic Z-AAT --------------------------------------------------
dxdt_Z_ER  = SYN_ER * (1.0 - kd_sir) - (KPOLY + KERAD) * Z_ER;
dxdt_Z_POL = KPOLY * Z_ER - KAUTO * Z_POL;
double zpol_rel = Z_POL / ZPOL_REF;
dxdt_ERS   = KERS * zpol_rel - KOUT_ERS * ERS;
dxdt_ALT   = KALT * ERS - KOUT_ALT * ALT;
dxdt_HSC   = KHSC * ERS * (1.0 - HSC / HSC_MAX) - KOUT_HSC * HSC;
dxdt_COLL  = KCOL * HSC - KOUT_COL * COLL;
// fibrosis drive, smoothly bounded to the 0-4 METAVIR range
double fib_drive = KFIB * (COLL - COL_HOM);
double fib_irr = IRR_FRAC * FIB0;              // scar that does not regress
double fib_reg = (FIB > fib_irr) ? (FIB - fib_irr) / 4.0 : 0.0;
double fib_rate = (fib_drive >= 0.0) ? fib_drive * (4.0 - FIB) / 4.0
                                     : fib_drive * fib_reg;
dxdt_FIB   = fib_rate;

$TABLE
double SERUM_UM   = (AAT_C + AUG_C) / VC;       // antigenic serum AAT (uM)
double SERUM_MGDL = SERUM_UM * 5.2;             // mg/dL
double ANTINE_UM  = (AAT_C / VC) * FF_Z + (AUG_C / VC) * FF_AUG;
double ELF_UM     = ELF_A + ELF_G;              // total ELF AAT (uM)
double ELF_ACT    = ELF_A * FF_Z + ELF_G * FF_AUG;
double ZSERUM_UM  = AAT_C / VC;                 // endogenous Z-AAT only (uM)
double FEV1_PCT   = 100.0 * FEV1 / FEV1_PR;
double EMPH       = 100.0 * (1.0 - DENS / 55.0);         // vs normal PD15 55 g/L
double GLOBULE    = GLOB0 * (Z_POL / ((SYN_ER/(KPOLY+KERAD))*KPOLY/KAUTO));
double LIVER_Z    = 100.0 * (Z_POL + Z_ER) /
                    (((SYN_ER/(KPOLY+KERAD))*KPOLY/KAUTO) + SYN_ER/(KPOLY+KERAD));
int GOLD = 1;
if (FEV1_PCT < 80.0) GOLD = 2;
if (FEV1_PCT < 50.0) GOLD = 3;
if (FEV1_PCT < 30.0) GOLD = 4;
double EXAC = 0.55 * exp(-0.028 * (FEV1_PCT - 50.0));    // exacerbations/yr
double PROTECT = (ANTINE_UM >= 11.0) ? 1.0 : 0.0;

$CAPTURE @annotated
SERUM_UM   : Serum AAT, antigenic (uM)
SERUM_MGDL : Serum AAT (mg/dL)
ANTINE_UM  : Serum anti-NE capacity (uM)
ELF_UM     : ELF AAT (uM)
FEV1_PCT   : FEV1 (% predicted)
EMPH       : Emphysema index (%)
GLOBULE    : Hepatic globule score (0-9)
LIVER_Z    : Liver Z-AAT (% of untreated)
GOLD       : GOLD grade
EXAC       : Exacerbation rate (per year)
PROTECT    : Anti-NE capacity above the 11 uM threshold (0/1)
ELF_ACT    : Active (anti-NE) ELF AAT (uM)
ZSERUM_UM  : Endogenous Z-AAT in serum (uM)
'

mod_aatd <- mcode_cache("AATD_QSP_v2", code)
mod_aatd <- update(mod_aatd, maxsteps = 500000)

## ---------------------------------------------------------------------------
## Dosing helpers
## ---------------------------------------------------------------------------

## IV A1PI augmentation; `mgkg` mg/kg every `interval` days
aatd_augment <- function(mgkg = 60, interval = 7, start = 0, end = 730,
                         wt = AATD_WT) {
  ev(time = seq(start, end, by = interval), amt = aatd_amt(mgkg, wt),
     cmt = "AUG_C")
}

## Fazirsiran 200 mg SC on day 1, week 4, then every 12 weeks (Strnad 2022)
aatd_fazirsiran <- function(dose = 200, end = 730, start = 0) {
  tms <- c(start, start + 28, seq(start + 112, end, by = 84))
  ev(time = tms[tms <= end], amt = dose, cmt = "SIR_D")
}

## Alvelestat oral bid
aatd_alvelestat <- function(mg = 240, end = 730, start = 0) {
  ev(time = seq(start, end, by = 0.5), amt = mg, cmt = "NEI_D")
}

## Single AAV administration (investigational; expression set by AAV_SYN)
aatd_aav <- function(day = 0) ev(time = day, amt = 0.01, cmt = "AAV_E")

## ---------------------------------------------------------------------------
## Simulation drivers
## ---------------------------------------------------------------------------

aatd_run <- function(events = NULL, end = 730, delta = 7, param = list(),
                     init = list(), ...) {
  m <- mod_aatd
  if (length(param)) m <- param(m, param)
  if (length(init))  m <- init(m, init)
  if (is.null(events)) {
    out <- mrgsim(m, end = end, delta = delta, ...)
  } else {
    out <- mrgsim(m, events = events, end = end, delta = delta, ...)
  }
  as.data.frame(out)
}

## annual slope (per year) of a column, by least squares over the whole run
aatd_slope <- function(df, col, from = 0, to = Inf) {
  d <- df[df$time >= from & df$time <= to, ]
  unname(coef(lm(d[[col]] ~ I(d$time / 365)))[2])
}

## Virtual PI*ZZ population (RAPID-like: never/ex-smokers, FEV1 35-70 % pred)
aatd_pop <- function(n = 200, seed = 20261211, smoker_frac = 0) {
  set.seed(seed)
  data.frame(
    ID      = seq_len(n),
    CL      = 0.44 * exp(rnorm(n, 0, 0.22)),
    SYN_Z   = 2.55 * exp(rnorm(n, 0, 0.25)),
    KIN_PMN = 0.50 * exp(rnorm(n, 0, 0.30)),
    DMAX_NE = 3.46 * exp(rnorm(n, 0, 0.30)),
    KD_M12  = 0.435 * exp(rnorm(n, 0, 0.35)),
    SMOKE   = ifelse(runif(n) < smoker_frac, 2.5, 1.0),
    DENS0   = pmax(20, rnorm(n, 45, 12)),
    FEV10   = pmax(0.8, rnorm(n, 1.70, 0.45)),
    FIB0    = pmin(4, pmax(0, round(rnorm(n, 2.0, 0.9)))),
    SYN_ER  = 10.0 * exp(rnorm(n, 0, 0.25))
  )
}

## Simulate a population, optionally with an event table applied to everyone
aatd_trial <- function(pop, events = NULL, end = 730, delta = 28) {
  idata <- pop
  if (is.null(events)) {
    out <- mrgsim(mod_aatd, idata = idata, end = end, delta = delta)
  } else {
    out <- mrgsim(mod_aatd, idata = idata, events = events, end = end,
                  delta = delta)
  }
  as.data.frame(out)
}

## per-subject annual slope of a column
aatd_slopes <- function(df, col) {
  sapply(split(df, df$ID), function(d) aatd_slope(d, col))
}

## ---------------------------------------------------------------------------
## Treatment scenarios
## ---------------------------------------------------------------------------

aatd_scenarios <- function(end = 730) {
  list(
    "S1 Untreated (PI*ZZ ex-smoker)"      = list(ev = NULL, p = list()),
    "S2 A1PI 60 mg/kg weekly"             = list(ev = aatd_augment(60, 7, end = end), p = list()),
    "S3 A1PI 120 mg/kg weekly"            = list(ev = aatd_augment(120, 7, end = end), p = list()),
    "S4 A1PI 250 mg/kg q4wk"              = list(ev = aatd_augment(250, 28, end = end), p = list()),
    "S5 Fazirsiran 200 mg SC"             = list(ev = aatd_fazirsiran(200, end = end), p = list()),
    "S6 Alvelestat 240 mg bid"            = list(ev = aatd_alvelestat(240, end = end), p = list()),
    "S7 A1PI 60 mg/kg + alvelestat"       = list(ev = aatd_augment(60, 7, end = end) +
                                                      aatd_alvelestat(240, end = end), p = list()),
    "S8 Fazirsiran + A1PI 60 mg/kg"       = list(ev = aatd_fazirsiran(200, end = end) +
                                                      aatd_augment(60, 7, end = end), p = list()),
    "S9 Continued smoking, untreated"     = list(ev = NULL, p = list(SMOKE = 2.5))
  )
}

aatd_run_scenarios <- function(end = 730, delta = 7) {
  sc <- aatd_scenarios(end)
  do.call(rbind, lapply(names(sc), function(nm) {
    d <- aatd_run(events = sc[[nm]]$ev, end = end, delta = delta,
                  param = sc[[nm]]$p)
    d$Scenario <- nm
    d
  }))
}

## ---------------------------------------------------------------------------
## Validation / calibration suite
## ---------------------------------------------------------------------------

aatd_validate <- function(verbose = TRUE) {
  chk <- list()
  add <- function(name, observed, model, tol, source, kind) {
    ok <- if (is.na(tol)) isTRUE(all.equal(as.numeric(model), 1)) else
      (abs(model - observed) <= tol)
    chk[[length(chk) + 1]] <<- data.frame(
      check = name, observed = observed, model = model, tolerance = tol,
      pass = ok, kind = kind, source = source, stringsAsFactors = FALSE)
  }

  ## -- 1. untreated steady state (PK/immune states must not drift) ----------
  u5 <- aatd_run(end = 1825, delta = 7)
  add("Untreated serum AAT steady (uM, 5 y drift)", 0,
      max(abs(u5$SERUM_UM - u5$SERUM_UM[1])), 0.01,
      "structural", "structural")
  add("Untreated free NE steady (nM, 5 y drift)", 0,
      max(abs(u5$NE - u5$NE[1])), 0.5, "structural", "structural")
  add("States non-negative over 5 y", 0,
      as.numeric(min(u5$DENS, u5$NE, u5$ELF_A, u5$Z_POL, u5$FIB) >= 0), NA,
      "structural", "structural")

  ## -- 2. PI*ZZ baseline biochemistry (Wewers 1987) -------------------------
  add("PI*ZZ serum AAT (mg/dL)", 30, u5$SERUM_MGDL[1], 3,
      "Wewers 1987 NEJM 3494198", "fitted")
  add("PI*ZZ serum anti-NE capacity (uM)", 5.4, u5$ANTINE_UM[1], 0.6,
      "Wewers 1987 NEJM 3494198", "fitted")
  add("PI*ZZ ELF AAT (uM)", 0.46, u5$ELF_UM[1], 0.08,
      "Wewers 1987 NEJM 3494198", "fitted")

  ## -- 3. augmentation PK (60 mg/kg weekly, steady state) -------------------
  aug <- aatd_run(aatd_augment(60, 7, end = 182), end = 182, delta = 0.25)
  ss  <- aug[aug$time >= 126, ]
  troughs <- ss[abs(ss$time %% 7) < 1e-6 & ss$time > 126, ]
  add("Trough serum AAT on 60 mg/kg/wk (mg/dL)", 126,
      min(tail(troughs$SERUM_MGDL, 4)), 12,
      "Wewers 1987 NEJM 3494198", "fitted")
  add("Trough anti-NE capacity on 60 mg/kg/wk (uM)", 13.3,
      min(tail(troughs$ANTINE_UM, 4)), 1.5,
      "Wewers 1987 NEJM 3494198", "fitted")
  d6 <- aug[abs(aug$time - 174) < 1e-6, ]       # 6 days after the day-168 dose
  add("ELF AAT 6 d after infusion (uM)", 1.89, d6$ELF_UM[1], 0.35,
      "Wewers 1987 NEJM 3494198", "fitted")

  ## -- 4. RAPID lung density slopes (2 y) -----------------------------------
  pl <- aatd_run(end = 730, delta = 7)
  tr <- aatd_run(aatd_augment(60, 7, end = 730), end = 730, delta = 7)
  s_pl <- aatd_slope(pl, "DENS"); s_tr <- aatd_slope(tr, "DENS")
  add("RAPID placebo lung density slope (g/L/yr)", -2.19, s_pl, 0.20,
      "Chapman 2015 Lancet 26026936", "fitted")
  add("RAPID A1PI lung density slope (g/L/yr)", -1.45, s_tr, 0.22,
      "Chapman 2015 Lancet 26026936", "fitted")
  add("RAPID treatment difference (g/L/yr)", 0.74, s_tr - s_pl, 0.34,
      "Chapman 2015 Lancet 26026936 (95% CI 0.06-1.42)", "fitted")

  ## -- 5. Danish-Dutch trial, 250 mg/kg q4wk (held out) ---------------------
  dd <- aatd_run(aatd_augment(250, 28, end = 1095), end = 1095, delta = 7)
  add("Danish-Dutch 250 mg/kg q4wk slope (g/L/yr)", -1.5,
      aatd_slope(dd, "DENS"), 0.45, "Dirksen 1999 AJRCCM 10556107", "held out")
  add("Danish-Dutch placebo slope (g/L/yr)", -2.6,
      aatd_slope(aatd_run(end = 1095, delta = 7), "DENS"), 0.5,
      "Dirksen 1999 AJRCCM 10556107", "held out")

  ## -- 6. RAPID-OLE delayed start (held out) --------------------------------
  ole <- aatd_run(aatd_augment(60, 7, start = 730, end = 1460), end = 1460,
                  delta = 7)
  add("RAPID-OLE delayed start, months 0-24 (g/L/yr)", -2.26,
      aatd_slope(ole, "DENS", 0, 730), 0.30,
      "McElvaney 2017 Lancet Respir Med 27916480", "held out")
  add("RAPID-OLE delayed start, months 24-48 (g/L/yr)", -1.26,
      aatd_slope(ole, "DENS", 760, 1460), 0.40,
      "McElvaney 2017 Lancet Respir Med 27916480", "held out")

  ## -- 7. FEV1 decline (NHLBI Registry) -------------------------------------
  f5 <- aatd_run(end = 1825, delta = 28)
  add("Untreated FEV1 decline (mL/yr)", 54,
      -1000 * aatd_slope(f5, "FEV1"), 12,
      "NHLBI Registry 1998 AJRCCM 9655706", "fitted")
  f5t <- aatd_run(aatd_augment(60, 7, end = 1825), end = 1825, delta = 28)
  add("A1PI FEV1 decline slower than untreated (mL/yr)", 1,
      as.numeric(-1000 * aatd_slope(f5t, "FEV1") <
                 -1000 * aatd_slope(f5, "FEV1")), NA,
      "NHLBI Registry 1998 AJRCCM 9655706 (27 mL/yr in FEV1 35-49 % subgroup)",
      "held out")

  ## -- 8. smoking (held out, directional) -----------------------------------
  sm <- aatd_run(end = 730, delta = 7, param = list(SMOKE = 2.5))
  add("Current smoking accelerates density loss (ratio)", 2.0,
      aatd_slope(sm, "DENS") / s_pl, 0.9,
      "Piitulainen 1999 / Dawkins 2009 (natural history)", "held out")

  ## -- 9. fazirsiran (Strnad 2022) ------------------------------------------
  fz <- aatd_run(aatd_fazirsiran(200, end = 730), end = 730, delta = 7)
  nadir <- 100 * (1 - min(fz$ZSERUM_UM) / fz$ZSERUM_UM[1])
  add("Fazirsiran serum Z-AAT nadir (% reduction)", 90, nadir, 6,
      "Strnad 2022 NEJM 35748699", "fitted")
  w48 <- fz[fz$time == 336, ]
  add("Fazirsiran liver Z-AAT at wk 48 (% reduction)", 83,
      100 - w48$LIVER_Z[1], 8, "Strnad 2022 NEJM 35748699", "fitted")
  add("Fazirsiran globule score at wk 48 (0-9)", 2.3, w48$GLOBULE[1], 0.8,
      "Strnad 2022 NEJM 35748699", "fitted")
  add("Fazirsiran ALT at wk 48 (U/L, normalised)", 30, w48$ALT[1], 12,
      "Strnad 2022 NEJM 35748699", "held out")
  add("Untreated ALT (U/L, PI*ZZ with fibrosis)", 60, u5$ALT[1], 15,
      "Strnad 2022 NEJM 35748699 (baseline ALT ~60 U/L)", "fitted")

  ## fibrosis regression in a virtual cohort (Strnad: 7/15 improved >=1 stage)
  pop <- aatd_pop(n = 60, seed = 7)
  fzp <- aatd_trial(pop, aatd_fazirsiran(200, end = 336), end = 336, delta = 28)
  d0  <- fzp[fzp$time == 0, c("ID", "FIB")]; names(d0)[2] <- "FIB0"
  d1  <- fzp[fzp$time == 336, c("ID", "FIB")]
  mg  <- merge(d0, d1)
  frac <- mean((mg$FIB0 - mg$FIB) >= 1.0 & mg$FIB0 >= 1)
  add("Fazirsiran fibrosis improvement at wk 48 (fraction)", 0.47, frac, 0.25,
      "Strnad 2022 NEJM 35748699 (7/15)", "held out")

  ## -- 10. alvelestat (Wells 2025) ------------------------------------------
  a240 <- aatd_run(aatd_alvelestat(240, end = 84), end = 84, delta = 0.25)
  a120 <- aatd_run(aatd_alvelestat(120, end = 84), end = 84, delta = 0.25)
  base_ne <- u5$NE[1]
  sup240 <- 100 * (1 - mean(a240$NE[a240$time >= 70]) / base_ne)
  sup120 <- 100 * (1 - mean(a120$NE[a120$time >= 70]) / base_ne)
  add("Alvelestat 240 mg bid NE suppression (%)", 92, sup240, 7,
      "Wells 2025 ERJ 40967767 (>90 %)", "fitted")
  add("Alvelestat 120 mg bid NE suppression less than 240 mg (%)", 1,
      as.numeric(sup120 < sup240 - 5), NA,
      "Wells 2025 ERJ 40967767", "held out")
  v240 <- 100 * (1 - mean(a240$VAL360[a240$time >= 70]) / u5$VAL360[1])
  v120 <- 100 * (1 - mean(a120$VAL360[a120$time >= 70]) / u5$VAL360[1])
  add("Aa-Val360 falls more on 240 than on 120 mg bid (pp)", 1,
      as.numeric(v240 - v120 >= 10), NA,
      "Wells 2025 ERJ 40967767", "held out")

  ## -- 11. fazirsiran lung trade-off (directional, untested) ----------------
  add("Fazirsiran lowers ELF AAT and raises free NE", 1,
      as.numeric(min(fz$ELF_UM) < u5$ELF_UM[1] &&
                 max(fz$NE) > u5$NE[1]), NA,
      "model prediction; not measured in Strnad 2022", "prediction")

  ## -- 12. combination ordering ---------------------------------------------
  cmb <- aatd_run(aatd_augment(60, 7, end = 730) + aatd_alvelestat(240, end = 730),
                  end = 730, delta = 7)
  add("A1PI + alvelestat slower density loss than A1PI alone", 1,
      as.numeric(aatd_slope(cmb, "DENS") > s_tr), NA,
      "model prediction; ATALANTa measured biomarkers only", "prediction")

  res <- do.call(rbind, chk)
  if (verbose) {
    cat(sprintf("%-62s %9s %9s  %s\n", "check", "observed", "model", "pass"))
    for (i in seq_len(nrow(res)))
      cat(sprintf("%-62s %9.3f %9.3f  %s\n", substr(res$check[i], 1, 62),
                  res$observed[i], res$model[i],
                  ifelse(res$pass[i], "PASS", "FAIL")))
    cat(sprintf("\n%d/%d checks pass\n", sum(res$pass), nrow(res)))
  }
  invisible(res)
}

## ---------------------------------------------------------------------------
## Entry point: run the suite and write the artefacts
## ---------------------------------------------------------------------------

main_aatd <- function(dir = ".") {
  con <- file(file.path(dir, "aatd_validation_output.txt"), open = "wt")
  sink(con, split = TRUE)
  on.exit({sink(); close(con)}, add = TRUE)
  cat("AATD QSP model v2.0 - validation run\n")
  cat(format(Sys.time(), "%Y-%m-%d %H:%M %Z"), "|",
      R.version.string, "| mrgsolve",
      as.character(utils::packageVersion("mrgsolve")), "\n\n")
  res <- aatd_validate(verbose = TRUE)
  write.csv(res, file.path(dir, "aatd_calibration.csv"), row.names = FALSE)

  sc <- aatd_run_scenarios(end = 1825, delta = 28)
  y5 <- sc[sc$time == 1820, c("Scenario", "SERUM_UM", "ELF_UM", "NE", "DENS",
                              "FEV1", "FEV1_PCT", "GLOBULE", "ALT", "FIB")]
  y5 <- y5[!duplicated(y5$Scenario), ]
  cat("\n5-year scenario outcomes\n")
  print(format(y5, digits = 3), row.names = FALSE)
  invisible(list(checks = res, scenarios = sc))
}

## Run with:  Rscript -e 'source("aatd_mrgsolve_model.R"); main_aatd(".")'
if (identical(Sys.getenv("AATD_MAIN"), "1")) main_aatd(".")
