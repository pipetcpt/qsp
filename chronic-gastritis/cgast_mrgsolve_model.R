## =============================================================================
## Chronic Gastritis (H. pylori gastritis → Correa cascade) — QSP model, v2
## 만성 위염 (H. pylori 위염 → Correa 연쇄) QSP 모델 v2
##
## v2 was rebuilt during the 2026-12-14 validation (see cgast_validation_report.md).
## v1 did not compile, mixed per-day rates with an hourly clock, had no steady
## state, and could never eradicate H. pylori (log10 load fell to -22 and regrew).
##
## TIME UNIT: days throughout. Doses in mg; plasma concentrations in mg/L
## (vonoprazan in ug/L). Rates per day.
##
## 24 ODE states
##   Acid blockers : PPIG PPIC PUMP              (PPI gut, plasma, active H+/K+-ATPase fraction)
##                   VPZG VPZC VPZE              (vonoprazan gut, plasma, canalicular effect site)
##   Antibiotics   : AMXG AMXC CLRG CLRC MTZG MTZC TETG TETC
##   Bismuth       : BIS                         (luminal bismuth, topical)
##   H. pylori     : LH                          (natural log of load / carrying capacity 1e8 CFU)
##   Host          : ACT CHR                     (neutrophilic activity, mononuclear chronic inflammation; 0-1)
##                   GAS PG1 PG2                 (serum gastrin pg/mL, pepsinogen I and II ng/mL)
##                   ATR IM                      (fraction of glands atrophic / metaplastic; normal = 1-ATR-IM)
##                   CUMH                        (cumulative gastric-cancer hazard)
##
## Steady states
##   * Uninfected (LH = LHFLOOR): every state is exactly at rest (ACT = CHR = ATR = IM = 0,
##     GAS = G0, PG1 = P10, PG2 = P20, PUMP = 1). Drift is checked in cgast_validate.R.
##   * Chronic infection: the fast subsystem (LH, ACT, CHR, GAS, PG) is at its fixed point;
##     ATR / IM progress slowly by design (that is the disease).
##
## Calibrated parameters (cgast_calibrate.R; each anchor named in $PARAM):
##   KINACT, VIC50, S50, NH            intragastric pH>4 holding time (Kagami 2016)
##   EA, EC, EB, FMIN, OMK, EC50A      eradication (Furuta 2001, Chey 2022, Zhang 2015, Malfertheiner 2011)
##   + cgast_PITT (R constant)         ITT completion factor for ITT/mITT anchors
##   GI, PI1, PI2                      serum gastrin/PG in infection (Ohkusa 2004, solved exactly)
##   KA, HC, WINF                      atrophy incidence (Kuipers 1995), cancer incidence (Uemura 2001)
##                                     and atrophy gradient (Ohata 2004). KR is set a priori from Ohkusa 2004.
## Everything else is fixed a priori and annotated.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
})

cgast_code <- '
$PROB Chronic H. pylori gastritis QSP model v2 (days)

$PARAM
// ---------------- PPI (omeprazole-equivalent dose; Kirchheiner 2009 potency) ----------------
PPI_KA   = 36      // /d   (tmax ~1-2 h)
PPI_V    = 20      // L    (0.3 L/kg; Andersson 1996)
PPI_CL   = 480     // L/d  homozygous EM (t1/2 ~0.7 h; Andersson 1996)
GENO     = 1       // CYP2C19: 1 homEM, 2 hetEM, 3 PM
CLF_HET  = 0.40    // CL multiplier hetEM (AUC x2.5; Furuta 2007 review)
CLF_PM   = 0.12    // CL multiplier PM (AUC x8)
KPUMP    = 0.40    // /d   pump resynthesis (t1/2 ~42 h; acid recovers in 3-5 d) - assumption
KINACT   = 14.40   // L/mg/d  covalent pump inactivation  [fitted: Kagami 2016 esomeprazole HTR]
// ---------------- Vonoprazan (Jenkins 2015; Sakurai 2015) ----------------
VPZ_KA   = 24      // /d
VPZ_V    = 1000    // L    (V/F)
VPZ_CL   = 2100    // L/d  (CL/F; t1/2 ~7.9 h)
VPZ_KE0  = 1.0     // /d   slow canalicular dissociation - assumption
VIC50    = 1.216   // ug/L effect-site IC50  [fitted: Kagami 2016 vonoprazan HTR]
// ---------------- Antibiotics (F, ka /d, V L, CL L/d) ----------------
AMX_F = 0.80, AMX_KA = 48, AMX_V = 27, AMX_CL = 340  // t1/2 1.3 h; Cmax 1 g ~14 mg/L
CLR_F = 0.55, CLR_KA = 36, CLR_V = 100, CLR_CL = 290  // t1/2 5.7 h; Css 1.5-2.5 mg/L (Fraschini 1993)
MTZ_F = 1.00, MTZ_KA = 48, MTZ_V = 45, MTZ_CL = 96  // t1/2 7.8 h (Mattila 1983)
TET_F = 0.70, TET_KA = 24, TET_V = 130, TET_CL = 290  // t1/2 7.5 h
BIS_KE = 12        // /d   luminal clearance of topical bismuth (gastric emptying)
// ---------------- H. pylori ----------------
RG     = 1.4       // /d   intrinsic net growth (doubling ~12 h) - assumption
D0     = 0.05      // /d   host clearance
ALLEE  = 2.86e-7   // Allee constant: extinction threshold ALLEE*D0/RG = 1e-8 = 1 CFU of 1e8
LHFLOOR = -40      // ln-load floor = uninfected / eradicated (absorbing)
KHAB   = 0.5       // relative habitability of atrophic (non-metaplastic) mucosa; IM = 0
HM     = 0.01      // load giving half-maximal inflammatory drive
// kill (ln-units/d at saturation)  [fitted: Furuta 2001, Chey 2022, Zhang 2015, Malfertheiner 2011]
EA = 6.44, EC = 5.01, EM = 8.0, ET = 2.0, EB = 0.491  // EM, ET fixed a priori (one MTZ/TET anchor only)
EC50A = 0.857, EC50C = 0.5, EC50M = 4.0, EC50T = 2.0, B50 = 50  // plasma mg/L; luminal mg (EC50A fitted)
HA = 3             // Hill coefficient of amoxicillin (time-dependent killing: TID >> BID) - assumption
RESC = 0, RESM = 0, RESA = 0  // resistance flags
FRC = 100, FRM = 8, FRA = 10  // EC50 multipliers in resistant strains (MIC shift) - assumption
FMIN = 0.0292        // fraction of AMX/CLR activity retained at fully acidic pH   [fitted]
ETAK = 1           // individual kill multiplier (tolerance: biofilm, coccoid forms, load)
OMK = 0.480         // between-patient SD of log(ETAK)   [fitted]
// ---------------- Acid / pH ----------------
S50 = 0.2574, NH = 3.643  // HTR(pH>4) = 1/(1+(S/S50)^NH)  [fitted: Kagami 2016]
IINF = 0.15        // fractional inhibition of secretion by active inflammation (IL-1b) - assumption
// ---------------- Inflammation ----------------
KACT = 0.10        // /d  neutrophil activity t1/2 7 d (Ohkusa 2004: resolves by 1-3 mo)
KCHR = 0.0077      // /d  mononuclear infiltrate t1/2 90 d - assumption (Ohkusa 2004: 12-15 mo)
// ---------------- Gastrin & pepsinogen (Ohkusa 2004 Hp-negative means) ----------------
G0 = 53.5, P10 = 52.6, P20 = 9.2
KG = 0.5, KP = 1.0  // /d turnover of serum levels
GAMG = 0.55, SG50 = 0.05  // acid feedback on gastrin: ((1+SG50)/(S+SG50))^GAMG - assumption
GI  = 0.950                   // gastrin rise per unit chronic inflammation  [solved: Ohkusa 2004 131.9 pg/mL]
PI1 = 1.111                   // PG I rise per unit inflammation             [solved: Ohkusa 2004 81.3 ng/mL]
PI2 = 1.978                   // PG II rise per unit inflammation            [solved: Ohkusa 2004 25.9 ng/mL]
FACT1 = 0.8, FACT2 = 0.8  // share of the PG rise carried by neutrophilic activity (falls in 1-3 mo)
// ---------------- Correa cascade ----------------
KA   = 2.52e-5      // /d  atrophy rate per unit chronic inflammation (individual: x ETAA) [fitted: Kuipers 1995, 2-biopsy readout; best attainable]
ETAA = 1
KR   = 3.85e-3      // /d  regeneration of atrophic glands once inflammation abates (t1/2 6 mo; a priori from Ohkusa 2004: atrophy regresses by 12-15 mo)
KM   = 4.0e-5      // /d  atrophic -> metaplastic glands (x ETAA); ~30 % of lesion is IM at 50 - assumption
M0   = 0.25        // inflammation-independent IM drive (point of no return) - assumption
KMR  = 0           // IM regression (Rokkas 2007: none)
// ---------------- Gastric cancer hazard ----------------
HC   = 2.585e-3      // /y per unit lesion load at age 50  [fitted: Uemura 2001 2.9 % in 7.8 y]
WINF = 0.661       // weight of chronic inflammation (normal mucosa)  [fitted: Ohata 2004 HR C/B]
WIM  = 3.0         // weight of IM relative to atrophy (Uemura 2001 RR IM 6.4 vs atrophy 4.9) - assumption
BAGE = 0.04        // /y age gradient - assumption
AGE0 = 5           // age (y) at time 0
HRISK = 1          // individual cancer-hazard multiplier (e.g. family history, smoking)
// ---------------- Initial state (defaults = uninfected; infected runs set LH0 = cgast_lh_star(), ACT0 = CHR0 = 1) ----
LH0 = -40, ACT0 = 0, CHR0 = 0, ATR0 = 0, IM0 = 0

$CMT PPIG PPIC PUMP VPZG VPZC VPZE AMXG AMXC CLRG CLRC MTZG MTZC TETG TETC BIS
     LH ACT CHR GAS PG1 PG2 ATR IM CUMH

$MAIN
double clf = (GENO > 2.5) ? CLF_PM : ((GENO > 1.5) ? CLF_HET : 1.0);
F_AMXG = AMX_F;
F_CLRG = CLR_F;
F_MTZG = MTZ_F;
F_TETG = TET_F;
PUMP_0 = 1.0;
LH_0 = LH0;
ACT_0 = ACT0;
CHR_0 = CHR0;
ATR_0 = ATR0;
IM_0 = IM0;
double glc0 = 1.0 - ATR0 - IM0;
double s0 = glc0 * (1.0 - IINF * ACT0);
GAS_0 = G0 * (1.0 + GI * CHR0) * pow((1.0 + SG50) / (s0 + SG50), GAMG);
PG1_0 = P10 * glc0 * (1.0 + PI1 * (FACT1 * ACT0 + (1.0 - FACT1) * CHR0));
PG2_0 = P20 * (1.0 - 0.5 * IM0) * (1.0 + PI2 * (FACT2 * ACT0 + (1.0 - FACT2) * CHR0));

$ODE
// ---- PK ----
double Cppi = PPIC / PPI_V;
dxdt_PPIG = -PPI_KA * PPIG;
dxdt_PPIC =  PPI_KA * PPIG - PPI_CL * clf * Cppi;
dxdt_PUMP =  KPUMP * (1.0 - PUMP) - KINACT * Cppi * PUMP;
double Cvpz = 1000.0 * VPZC / VPZ_V;            // ug/L
dxdt_VPZG = -VPZ_KA * VPZG;
dxdt_VPZC =  VPZ_KA * VPZG - VPZ_CL * VPZC / VPZ_V;
dxdt_VPZE =  VPZ_KE0 * (Cvpz - VPZE);
double Ivpz = VPZE / (VPZE + VIC50);
double Ca = AMXC / AMX_V;
double Cc = CLRC / CLR_V;
double Cm = MTZC / MTZ_V;
double Ct = TETC / TET_V;
dxdt_AMXG = -AMX_KA * AMXG;  dxdt_AMXC = AMX_KA * AMXG - AMX_CL * Ca;
dxdt_CLRG = -CLR_KA * CLRG;  dxdt_CLRC = CLR_KA * CLRG - CLR_CL * Cc;
dxdt_MTZG = -MTZ_KA * MTZG;  dxdt_MTZC = MTZ_KA * MTZG - MTZ_CL * Cm;
dxdt_TETG = -TET_KA * TETG;  dxdt_TETC = TET_KA * TETG - TET_CL * Ct;
dxdt_BIS  = -BIS_KE * BIS;

// ---- acid secretion and intragastric pH ----
double GLC = 1.0 - ATR - IM; if (GLC < 0) GLC = 0;
double S = GLC * PUMP * (1.0 - Ivpz) * (1.0 - IINF * ACT);
double HTR = 1.0 / (1.0 + pow(S / S50 + 1e-12, NH));
double fph = FMIN + (1.0 - FMIN) * HTR;

// ---- H. pylori (log-load) ----
double H = (LH > LHFLOOR + 0.5) ? exp(LH) : 0.0;
double KEFF = GLC + KHAB * ATR + 1e-6;
double ec50a = EC50A * (RESA > 0.5 ? FRA : 1.0);
double effa = pow(Ca, HA) / (pow(Ca, HA) + pow(ec50a, HA));
double kill = ETAK * ( fph * ( EA * effa
                             + EC * Cc / (Cc + EC50C * (RESC > 0.5 ? FRC : 1.0)) )
                     + EM * Cm / (Cm + EC50M * (RESM > 0.5 ? FRM : 1.0))
                     + ET * Ct / (Ct + EC50T)
                     + EB * BIS / (BIS + B50) );
double grow = RG * (1.0 - H / KEFF) * H / (H + ALLEE);
double xfl = LH - LHFLOOR; if (xfl < 0) xfl = 0;
dxdt_LH = (grow - D0 - kill) * (1.0 - exp(-xfl));   // smooth absorbing floor (factor = 1 above ~ -30)
double HS = H / (H + HM);

// ---- inflammation ----
dxdt_ACT = KACT * (HS - ACT);
dxdt_CHR = KCHR * (HS - CHR);

// ---- gastrin and pepsinogens ----
double Gt = G0 * (1.0 + GI * CHR) * pow((1.0 + SG50) / (S + SG50), GAMG);
dxdt_GAS = KG * (Gt - GAS);
double inf1 = FACT1 * ACT + (1.0 - FACT1) * CHR;
double inf2 = FACT2 * ACT + (1.0 - FACT2) * CHR;
dxdt_PG1 = KP * (P10 * GLC * (1.0 + PI1 * inf1) - PG1);
dxdt_PG2 = KP * (P20 * (1.0 - 0.5 * IM) * (1.0 + PI2 * inf2) - PG2);

// ---- Correa cascade ----
dxdt_ATR = KA * ETAA * CHR * GLC - KR * (1.0 - CHR) * ATR - KM * ETAA * (CHR + M0) * ATR;
dxdt_IM  = KM * ETAA * (CHR + M0) * ATR - KMR * IM;

// ---- gastric cancer hazard (per day) ----
double age = AGE0 + SOLVERTIME / 365.25;
dxdt_CUMH = HRISK * HC / 365.25 * exp(BAGE * (age - 50.0)) * (WINF * CHR * GLC + ATR + WIM * IM);

$TABLE
double AGE = AGE0 + TIME / 365.25;
double CPPI = PPIC / PPI_V;
double CVPZ = 1000.0 * VPZC / VPZ_V;
double CAMX = AMXC / AMX_V;
double CCLR = CLRC / CLR_V;
double CMTZ = MTZC / MTZ_V;
double CTET = TETC / TET_V;
double glc = 1.0 - ATR - IM;
double SEC = glc * PUMP * (1.0 - VPZE / (VPZE + VIC50)) * (1.0 - IINF * ACT);
double HTR4 = 1.0 / (1.0 + pow(SEC / S50 + 1e-12, NH));
double PH = 4.0 + 1.2 * log((HTR4 + 1e-9) / (1.0 - HTR4 + 1e-9));   // logistic pH distribution, sd ~1.2
double LOAD10 = (LH > LHFLOOR + 0.01) ? (LH / log(10.0) + 8.0) : -99;   // log10 CFU per stomach
double HPPOS = (LOAD10 > 4.0) ? 1 : 0;    // detectable by UBT/stool antigen
double PGR = PG1 / PG2;
double PGPOS = (PG1 <= 70.0 && PGR <= 3.0) ? 1 : 0;   // Miki criterion for atrophy
double LESION = ATR + IM;
double PCAN = 1.0 - exp(-CUMH);
$CAPTURE AGE CPPI CVPZ CAMX CCLR CMTZ CTET SEC HTR4 PH LOAD10 HPPOS PGR PGPOS LESION PCAN
'

cgast_mod <- mcode_cache("cgast_v2", cgast_code, quiet = TRUE) %>%
  update(atol = 1e-10, rtol = 1e-8, maxsteps = 1e6)

## -----------------------------------------------------------------------------
## Helpers
## -----------------------------------------------------------------------------

## Fraction of randomised patients who complete therapy and test of cure in ITT/mITT trial analyses
## (applied only when comparing with ITT/mITT anchors; per-protocol anchors use 1)   [fitted: Chey 2022, Malfertheiner 2011]
cgast_PITT <- 0.806

## Kirchheiner 2009 relative potency (omeprazole = 1)
PPI_POTENCY <- c(omeprazole = 1, esomeprazole = 1.6, lansoprazole = 0.9,
                 rabeprazole = 1.82, pantoprazole = 0.23)

## Fixed point of the H. pylori load at carrying capacity k (used as the infected start)
cgast_lh_star <- function(p = param(cgast_mod), k = 1) {
  p <- as.list(p); a <- p$RG / k; b <- -(p$RG - p$D0); c <- p$D0 * p$ALLEE
  log((-b + sqrt(b^2 - 4 * a * c)) / (2 * a))
}

## Regimen: list(days, ppi = list(drug, dose, ii), vpz = list(dose, ii), amx/clr/mtz/tet/bis = list(dose, ii))
## Dosing interval ii in days (BID 0.5, TID 1/3, QID 0.25).
cgast_regimen_ev <- function(reg, t0 = 0) {
  d <- reg$days; out <- list()
  addev <- function(cmt, amt, ii) {
    n <- round(d / ii)
    ev(time = t0, cmt = cmt, amt = amt, ii = ii, addl = n - 1)
  }
  if (!is.null(reg$ppi)) out$ppi <- addev("PPIG", reg$ppi$dose * PPI_POTENCY[[reg$ppi$drug]], reg$ppi$ii)
  if (!is.null(reg$vpz)) out$vpz <- addev("VPZG", reg$vpz$dose, reg$vpz$ii)
  for (ab in c("amx", "clr", "mtz", "tet", "bis")) {
    if (!is.null(reg[[ab]])) out[[ab]] <- addev(paste0(toupper(ab), ifelse(ab == "bis", "", "G")),
                                                reg[[ab]]$dose, reg[[ab]]$ii)
  }
  if (!length(out)) return(NULL)
  Reduce(c, unname(out))
}

## Named regimens used throughout (doses as in the trials)
BID <- 0.5; TID <- 1/3; QID <- 0.25
cgast_regimens <- list(
  "PPI triple 14 d (LPZ30+AMX1g+CLR500 bid)" =
    list(days = 14, ppi = list(drug = "lansoprazole", dose = 30, ii = BID),
         amx = list(dose = 1000, ii = BID), clr = list(dose = 500, ii = BID)),
  "PPI triple 7 d (OME20+AMX1g+CLR500 bid)" =
    list(days = 7, ppi = list(drug = "omeprazole", dose = 20, ii = BID),
         amx = list(dose = 1000, ii = BID), clr = list(dose = 500, ii = BID)),
  "Bismuth quadruple 10 d (OME20 bid + Bi/MTZ/TET qid)" =
    list(days = 10, ppi = list(drug = "omeprazole", dose = 20, ii = BID),
         bis = list(dose = 420, ii = QID), mtz = list(dose = 375, ii = QID), tet = list(dose = 375, ii = QID)),
  "Bismuth quadruple 14 d (LPZ30+AMX1g+MTZ400 qid+Bi220)" =
    list(days = 14, ppi = list(drug = "lansoprazole", dose = 30, ii = BID), bis = list(dose = 220, ii = BID),
         amx = list(dose = 1000, ii = BID), mtz = list(dose = 400, ii = QID)),
  "Vonoprazan triple 14 d (VPZ20+AMX1g+CLR500 bid)" =
    list(days = 14, vpz = list(dose = 20, ii = BID),
         amx = list(dose = 1000, ii = BID), clr = list(dose = 500, ii = BID)),
  "Vonoprazan dual 14 d (VPZ20 bid + AMX1g tid)" =
    list(days = 14, vpz = list(dose = 20, ii = BID), amx = list(dose = 1000, ii = TID)),
  "PPI monotherapy 8 wk (OME20 bid)" =
    list(days = 56, ppi = list(drug = "omeprazole", dose = 20, ii = BID))
)

## Virtual population for eradication runs.
## geno = c(homEM, hetEM, PM) frequencies; resC/resM = primary resistance prevalence.
## Regions: Western CYP2C19 70/27/3 %, East Asian 35/47/18 % (Furuta 2007 review).
cgast_pop <- function(n = 400, geno = c(0.70, 0.27, 0.03), resC = 0.20, resM = 0.30,
                      omk = as.list(param(cgast_mod))$OMK, seed = 2026) {
  set.seed(seed)
  u <- runif(n)
  tibble(ID = seq_len(n),
         GENO = ifelse(u < geno[1], 1, ifelse(u < geno[1] + geno[2], 2, 3)),
         RESC = as.numeric(runif(n) < resC),
         RESM = as.numeric(runif(n) < resM),
         ETAK = exp(omk * rnorm(n)))
}

## Run one regimen over a population; returns per-patient cure (test-of-cure 28 d after therapy end).
## The disease states start at the chronic-infection fixed point of the fast subsystem.
cgast_eradicate <- function(reg, pop, mod = cgast_mod, toc = 28) {
  m <- param(mod, LH0 = cgast_lh_star(param(mod)), ACT0 = 1, CHR0 = 1)
  e <- cgast_regimen_ev(reg)
  tend <- reg$days + toc
  out <- m %>% ev(e) %>% idata_set(pop) %>%
    mrgsim(end = tend, delta = tend, obsonly = TRUE, output = "df")
  last <- out[out$time == tend, ]
  pop$cured <- as.numeric(last$LOAD10[match(pop$ID, last$ID)] < 0)
  pop
}

## Semi-analytic population cure probability.
## Within a stratum (CYP2C19 genotype x CLR resistance x MTZ resistance) cure is monotone in the
## individual kill multiplier ETAK, so bisection finds the critical log(ETAK*) and
## P(cure | stratum) = 1 - pnorm(log(ETAK*) / OMK). This makes the calibration objective smooth.
cgast_cure_table <- function(reg, mod = cgast_mod, toc = 28, iter = 13, par = list()) {
  m <- if (length(par)) param(mod, par) else mod
  m <- param(m, LH0 = cgast_lh_star(param(m)), ACT0 = 1, CHR0 = 1)
  st <- expand.grid(GENO = 1:3, RESC = 0:1, RESM = 0:1)
  st$ID <- seq_len(nrow(st)); lo <- rep(-5, nrow(st)); hi <- rep(5, nrow(st))
  e <- cgast_regimen_ev(reg); tend <- reg$days + toc
  for (k in seq_len(iter)) {
    mid <- (lo + hi) / 2
    o <- m %>% ev(e) %>% idata_set(mutate(st, ETAK = exp(mid))) %>%
      mrgsim(end = tend, delta = tend, obsonly = TRUE, output = "df")
    cur <- o$LOAD10[o$time == tend] < 0
    hi <- ifelse(cur, mid, hi); lo <- ifelse(cur, lo, mid)
  }
  st$lcrit <- (lo + hi) / 2
  st
}
cgast_cure_prob <- function(tab, geno = c(0.70, 0.27, 0.03), resC = 0.20, resM = 0.30,
                            omk = as.list(param(cgast_mod))$OMK, by = NULL) {
  w <- geno[tab$GENO] * ifelse(tab$RESC == 1, resC, 1 - resC) * ifelse(tab$RESM == 1, resM, 1 - resM)
  p <- 1 - pnorm(tab$lcrit / omk)
  if (is.null(by)) return(sum(w * p) / sum(w))
  sapply(split(seq_along(p), tab[[by]]), function(i) sum(w[i] * p[i]) / sum(w[i]))
}

## Typical-patient time course (single ID) with optional regimen started at day t0.
cgast_sim <- function(reg = NULL, t0 = 0, end = 120, delta = 0.25, par = list(), infected = TRUE,
                      init_state = list(), mod = cgast_mod) {  # init_state e.g. list(ATR0 = 0.3, IM0 = 0.1)
  m <- if (length(par)) param(mod, par) else mod
  if (infected) m <- param(m, LH0 = cgast_lh_star(param(m)), ACT0 = 1, CHR0 = 1)
  if (length(init_state)) m <- param(m, init_state)
  e <- if (!is.null(reg)) cgast_regimen_ev(reg, t0) else NULL
  if (!is.null(e)) m <- ev(m, e)
  mrgsim(m, end = end, delta = delta, output = "df")
}

## Lifetime natural history from infection at age a_inf: returns states at the requested ages.
## pop must contain ETAA (atrophy propensity); optional HRISK.
cgast_natural <- function(pop, ages, a_inf = 5, mod = cgast_mod, par = list()) {
  m <- param(mod, modifyList(list(AGE0 = a_inf), par))
  m <- param(m, LH0 = cgast_lh_star(param(m)), ACT0 = 1, CHR0 = 1)
  tg <- (ages - a_inf) * 365.25
  out <- mrgsim(m, idata = pop, end = -1, add = sort(unique(c(0, tg))), output = "df", obsonly = TRUE)
  if (!any(tg == 0)) out <- out[out$time > 0, ]
  out
}

## Long-term trial: infected cohort from a_inf; at age_tx the cured fraction (given per patient in
## pop$cured) has H. pylori removed (LH set to the floor). Follow for fu years.
## Returns per-patient cumulative cancer probability over follow-up and lesion states.
cgast_longterm <- function(pop, age_tx, fu, a_inf = 5, mod = cgast_mod, par = list(), grid = NULL) {
  m <- param(mod, modifyList(list(AGE0 = a_inf), par))
  m <- param(m, LH0 = cgast_lh_star(param(m)), ACT0 = 1, CHR0 = 1)
  ttx <- (age_tx - a_inf) * 365.25
  if (is.null(grid)) grid <- c(0, fu)
  obs <- expand.grid(ID = pop$ID, time = c(0, ttx + grid * 365.25)) %>% mutate(evid = 0, cmt = 0, amt = 0)
  cured <- if ("cured" %in% names(pop)) pop$ID[pop$cured == 1] else integer(0)
  dos <- tibble(ID = cured, time = ttx, evid = 8, cmt = match("LH", names(init(m))),
                amt = as.list(param(m))$LHFLOOR)
  d <- bind_rows(dos, obs) %>% arrange(ID, time, desc(evid))
  idat <- pop %>% select(any_of(c("ID", "ETAA", "HRISK")))
  mrgsim(m, data = d, idata = idat, output = "df", obsonly = TRUE) %>%
    filter(time >= ttx) %>% distinct(ID, time, .keep_all = TRUE) %>%
    mutate(fu = (time - ttx) / 365.25) %>%
    group_by(ID) %>% mutate(pcan_fu = 1 - exp(-(CUMH - CUMH[which.min(fu)]))) %>% ungroup()
}

## Atrophy-propensity population (log-normal; OMA fixed = 0.9, assumption)
cgast_hostpop <- function(n = 2000, oma = 0.9, seed = 7) {
  set.seed(seed); tibble(ID = seq_len(n), ETAA = exp(oma * rnorm(n)))
}

## -----------------------------------------------------------------------------
## Scenarios (run when the file is executed directly)
## -----------------------------------------------------------------------------
if (sys.nframe() == 0) {
  cat("Chronic gastritis QSP v2 — scenario summary\n\n")
  pop <- cgast_pop(400, resC = 0.20, resM = 0.30)
  for (nm in names(cgast_regimens)) {
    r <- cgast_eradicate(cgast_regimens[[nm]], pop)
    cat(sprintf("%-55s eradication %5.1f %%  (CLR-S %5.1f / CLR-R %5.1f)\n", nm, 100 * mean(r$cured),
                100 * mean(r$cured[r$RESC == 0]), 100 * mean(r$cured[r$RESC == 1])))
  }
  hp <- cgast_hostpop(1000)
  nat <- cgast_natural(hp, ages = c(30, 50, 70))
  s <- nat %>% group_by(AGE = round(AGE)) %>%
    summarise(atrophy_ge20 = mean(LESION >= 0.2), IM_ge10 = mean(IM >= 0.1),
              PG_positive = mean(PGPOS), cum_cancer = mean(PCAN), .groups = "drop")
  cat("\nUntreated natural history (infected at age 5):\n"); print(as.data.frame(s), digits = 3)
}
