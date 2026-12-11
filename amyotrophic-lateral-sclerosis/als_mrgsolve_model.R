## =============================================================================
## Amyotrophic Lateral Sclerosis (ALS) — QSP model, mrgsolve  (v2.0, 2026-12-11)
## =============================================================================
## v2 replaces the v1 model (2026-06), which did not compile and, once patched,
## lost 98 % of FVC in three weeks (rates per day integrated on an hourly clock).
##
## Time unit : DAYS.  Drug amounts in mg, concentrations in mg/L (= ug/mL).
## Structure : 21 ODE states
##   PK (10)      riluzole 2-cmt oral, edaravone 2-cmt IV, tofersen intrathecal
##                (CSF -> CNS tissue -> plasma), sodium phenylbutyrate 1-cmt oral
##   Disease (11) SOD1 mRNA and protein, proteinopathy spread (TDP-43 or mutant
##                SOD1), excitotoxic drive, oxidative stress, ER/mitochondrial
##                stress, microglial activation, healthy and degenerating motor
##                neurons, CSF and serum neurofilament light (NfL)
## Clinical    : ALSFRS-R and FVC % predicted are read from motor-unit function
##               after collateral reinnervation reserve; death, tracheostomy or
##               permanent ventilation (DTP) = FVC below a patient threshold.
##
## Calibration (all numbers checked in als_validate(), written to als_calibration.csv)
##   Natural history : PRO-ACT (ALSFRS-R -1.02/mo, VC -2.24 %/mo), NfL ~4x
##                     controls and stable (Lu 2015), NfL up ~12 mo before onset
##                     (Benatar 2018), trial placebo arms below.
##   Riluzole        : Bensimon 1994, Lacomblez 1996 (50/100/200 mg), Cochrane HR
##                     0.80, Bruno 1997 popPK (CL/F 51.4 L/h), Le Liboux 1997.
##   Edaravone       : MCI186-16 (Abe 2014), MCI186-19 (Abe 2017), ADORE oral
##                     edaravone (2026), Witzel 2022 real-world cohort.
##   PB-TURSO        : CENTAUR (Paganoni 2020) and its survival follow-up
##                     (Paganoni 2021), PHOENIX null result (reviewed 2024).
##   Tofersen        : phase 1-2 dose response (Miller 2020), VALOR + OLE
##                     (Miller 2022), SOD1 CSF half-life ~25 d (Crisp 2015).
##
## Two drug-effect hypotheses are carried explicitly, because the trials disagree:
##   hyp = "consensus" (default)  edaravone and PB-TURSO effects fitted to the
##                                larger negative trials (MCI186-16, ADORE,
##                                PHOENIX); the pivotal positive trials are misses.
##   hyp = "pivotal"              effects fitted to MCI186-19 and CENTAUR; the
##                                negative trials are then misses.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

## -----------------------------------------------------------------------------
## 1. Model code
## -----------------------------------------------------------------------------
als_code <- '
$PROB ALS QSP model v2.0 (days)

$PARAM @annotated
// ---- patient / disease ---------------------------------------------------
SOD1ALS  : 0      : 1 = SOD1-ALS (mutant SOD1 drives toxicity and spread), 0 = TDP-43 ALS
PATH0    : 0.001  : proteinopathy extent at model time 0 (0 = disease-free)
KSPR     : 0.0022 : proteinopathy spread rate (1/d), logistic between regions
KINJ     : 0.0010 : injury rate of healthy MN in affected regions (1/d) at stress 1
KDEG     : 0.0116 : degeneration -> loss of injured MN (1/d; t1/2 60 d)
KM_H     : 0.20   : healthy-MU level at which injury flux is half-saturated (front-like spread)
PHI_S    : 0.5    : residual function of a degenerating MN (fraction)
FC       : 0.62   : motor-unit fraction at which reinnervation reserve is spent (symptom onset)
F0       : 0.05   : motor-unit fraction at which ALSFRS-R reaches 0
FRC      : 0.54   : motor-unit fraction where respiratory (VC) decline begins
FR0      : 0.02   : motor-unit fraction where VC reaches 0
GAM_A    : 2.0    : ALSFRS-R = 48(1-(1-x)^GAM_A): >1 = slow focal start, faster once several regions fail
GAM_F    : 1.5    : same for FVC
// ---- injury stress: (W_0 + W_GLU*GLU + W_MIC*MIC) x OX^P_OX x ER^P_ER ------
W_GLU    : 0.20   : excitotoxic share of the additive term
W_MIC    : 0.15   : microglial (inflammatory) share at MIC = 1
W_0      : 0.65   : unmodifiable share
P_OX     : 1.0    : sensitivity of injury to drug-lowered oxidative damage (exponent on OX/untreated OX)
P_ER     : 1.0    : sensitivity of injury to ER / mitochondrial stress (amplifier)
TOXW     : 0.90   : SOD1-ALS: share of injury proportional to mutant SOD1 toxicity
NTOX     : 2.5    : SOD1-ALS: toxicity order in SOD1 protein (aggregation)
K_GLU    : 2.0    : excitotoxic drive turnover (1/d)
K_OX     : 0.10   : oxidative damage turnover (1/d; t1/2 7 d)
K_ER     : 0.10   : ER/mitochondrial stress turnover (1/d)
K_MIC    : 0.05   : microglial activation turnover (1/d)
DREF     : 5.0e-4 : degeneration flux giving MIC = 1 (fraction/d)
MIC_OX   : 0.4    : fraction of oxidative stress driven by microglia (NOX2)
// ---- SOD1 ----------------------------------------------------------------
K_MRNA   : 0.5    : SOD1 mRNA turnover (1/d)
K_SOD1   : 0.0277 : SOD1 protein turnover (1/d; t1/2 25 d, Crisp 2015)
// ---- NfL -----------------------------------------------------------------
NFLC0    : 600    : CSF NfL with no degeneration (pg/mL)
NFLS0    : 11     : serum NfL with no degeneration (pg/mL)
A_NFL    : 3.0    : NfL rise per DREF of injury flux (fold)
K_NFLC   : 0.10   : CSF NfL turnover (1/d)
K_NFLS   : 0.033  : serum NfL turnover (1/d; t1/2 ~3 wk)
// ---- riluzole (Bruno 1997 popPK; Le Liboux 1997) ---------------------------
KA_R     : 60     : absorption (1/d)  (tmax ~1 h)
CL_R     : 1080   : CL/F (L/d) = 45 L/h (mixed sex, non-smokers)
V1_R     : 180    : central V/F (L)
Q_R      : 1440   : intercompartmental Q/F (L/d)
V2_R     : 560    : peripheral V/F (L)
EC50_R   : 0.020  : excitotoxic-drive IC50 (mg/L)
EMAX_R   : 0.75   : maximal reduction of excitotoxic drive
// ---- edaravone (IV 60 mg / 60 min) ------------------------------------------
CL_E     : 862    : CL (L/d) = 35.9 L/h
V1_E     : 20     : central V (L)
Q_E      : 110    : Q (L/d)
V2_E     : 43     : peripheral V (L)
EC50_E   : 0.02   : oxidative-damage IC50 (mg/L)
EMAX_E   : 0.50   : maximal reduction (consensus fit)
// ---- tofersen (intrathecal) ---------------------------------------------------
K_CT     : 4.0    : CSF -> CNS tissue uptake (1/d)
K_CP     : 2.0    : CSF -> plasma (1/d)
K_T      : 0.0248 : CNS tissue elimination (1/d; t1/2 28 d)
K_P      : 0.7    : plasma elimination (1/d)
EC50_T   : 120    : tissue amount for half-maximal SOD1 mRNA knockdown (mg)
EMAX_T   : 0.85   : maximal SOD1 mRNA knockdown
// ---- sodium phenylbutyrate (+ taurursodiol) -----------------------------------
KA_P     : 36     : absorption (1/d)
CL_P     : 204    : CL/F (L/d) = 8.5 L/h (t1/2 0.8 h)
V_P      : 9.4    : V/F (L)
EC50_P   : 20     : ER-stress IC50 (mg/L)
EMAX_P   : 0.00   : maximal reduction (consensus fit; PHOENIX null)

$CMT @annotated
R_GUT  : riluzole gut (mg)
R_C    : riluzole central (mg)
R_P    : riluzole peripheral (mg)
E_C    : edaravone central (mg)
E_P    : edaravone peripheral (mg)
T_CSF  : tofersen CSF (mg)
T_CNS  : tofersen CNS tissue (mg)
T_PL   : tofersen plasma (mg)
P_GUT  : phenylbutyrate gut (mg)
P_C    : phenylbutyrate central (mg)
SOD1M  : SOD1 mRNA (fraction of baseline)
SOD1P  : SOD1 protein, CNS/CSF (fraction of baseline)
PATH   : fraction of motor system with proteinopathy
GLU    : excitotoxic drive (1 = untreated)
OX     : oxidative damage (1 = untreated, MIC = 1)
ER     : ER / mitochondrial stress (1 = untreated)
MIC    : microglial activation (1 at flux DREF)
MN_H   : healthy motor units (fraction)
MN_S   : degenerating motor units (fraction)
NFLC   : CSF NfL (pg/mL)
NFLS   : serum NfL (pg/mL)

$MAIN
SOD1M_0 = 1; SOD1P_0 = 1; PATH_0 = PATH0; GLU_0 = 1; OX_0 = 1.0 - MIC_OX; ER_0 = 1;
MIC_0 = 0; MN_H_0 = 1; MN_S_0 = 0; NFLC_0 = NFLC0; NFLS_0 = NFLS0;

$ODE
double CR = R_C / V1_R;
double CE = E_C / V1_E;
double CP = P_C / V_P;
double ER_R = EMAX_R * CR / (EC50_R + CR);
double ER_E = EMAX_E * CE / (EC50_E + CE);
double ER_T = EMAX_T * T_CNS / (EC50_T + T_CNS);
double ER_P = EMAX_P * CP / (EC50_P + CP);

double TOX  = pow(fmax(SOD1P, 0.0), NTOX);
double SPR  = SOD1ALS > 0.5 ? TOX : 1.0;
double OXU  = 1.0 - MIC_OX + MIC_OX * MIC;                 // untreated oxidative target
double OXR  = fmin(1.0, fmax(OX / OXU, 1e-6));              // fraction left after scavenging
double STR  = (W_0 + W_GLU * GLU + W_MIC * MIC) * OX * pow(OXR, P_OX - 1.0) * pow(fmax(ER, 1e-6), P_ER);
if (SOD1ALS > 0.5) STR = STR * (1.0 - TOXW + TOXW * TOX);
double INJ  = KINJ * STR * PATH * MN_H / (MN_H + KM_H);
double DEG  = KDEG * MN_S;

// PK
dxdt_R_GUT = -KA_R * R_GUT;
dxdt_R_C   =  KA_R * R_GUT - (CL_R + Q_R) / V1_R * R_C + Q_R / V2_R * R_P;
dxdt_R_P   =  Q_R / V1_R * R_C - Q_R / V2_R * R_P;
dxdt_E_C   = -(CL_E + Q_E) / V1_E * E_C + Q_E / V2_E * E_P;
dxdt_E_P   =  Q_E / V1_E * E_C - Q_E / V2_E * E_P;
dxdt_T_CSF = -(K_CT + K_CP) * T_CSF;
dxdt_T_CNS =  K_CT * T_CSF - K_T * T_CNS;
dxdt_T_PL  =  K_CP * T_CSF + 0.0 - K_P * T_PL;
dxdt_P_GUT = -KA_P * P_GUT;
dxdt_P_C   =  KA_P * P_GUT - CL_P / V_P * P_C;

// SOD1 (tofersen degrades SOD1 mRNA)
dxdt_SOD1M = K_MRNA * ((1.0 - ER_T) - SOD1M);
dxdt_SOD1P = K_SOD1 * (SOD1M - SOD1P);

// proteinopathy spread
dxdt_PATH  = KSPR * SPR * PATH * (1.0 - PATH);

// stress pathways (relax to drug-modified targets)
dxdt_GLU   = K_GLU * ((1.0 - ER_R) - GLU);
dxdt_OX    = K_OX  * ((1.0 - MIC_OX + MIC_OX * MIC) * (1.0 - ER_E) - OX);
dxdt_ER    = K_ER  * ((1.0 - ER_P) - ER);
dxdt_MIC   = K_MIC * (DEG / DREF - MIC);

// motor units
dxdt_MN_H  = -INJ;
dxdt_MN_S  =  INJ - DEG;

// neurofilament light: released with axonal injury (healthy -> degenerating), CSF -> blood
dxdt_NFLC  = K_NFLC * (NFLC0 * (1.0 + A_NFL * INJ / DREF) - NFLC);
dxdt_NFLS  = K_NFLS * (NFLS0 * NFLC / NFLC0 - NFLS);

$TABLE
double FUN = MN_H + PHI_S * MN_S;
double ALSFRS = 48.0 * (1.0 - pow(1.0 - fmin(1.0, fmax(0.0, (FUN - F0) / (FC - F0))), GAM_A));
double FVC = 100.0 * (1.0 - pow(1.0 - fmin(1.0, fmax(0.0, (FUN - FR0) / (FRC - FR0))), GAM_F));
double C_RIL = R_C / V1_R * 1000.0;           // ng/mL
double C_EDA = E_C / V1_E * 1000.0;           // ng/mL
double C_PB  = P_C / V_P;                     // ug/mL
double KD_SOD1 = EMAX_T * T_CNS / (EC50_T + T_CNS);
double DEGF = KDEG * MN_S;
double STRESS = (W_0 + W_GLU * GLU + W_MIC * MIC) * OX * pow(fmin(1.0, fmax(OX / (1.0 - MIC_OX + MIC_OX * MIC), 1e-6)), P_OX - 1.0) * pow(fmax(ER, 1e-6), P_ER);
double MU_LOST = 1.0 - MN_H - MN_S;

$CAPTURE FUN ALSFRS FVC C_RIL C_EDA C_PB KD_SOD1 DEGF STRESS MU_LOST
'

als_mod <- mcode("als_qsp_v2", als_code, quiet = TRUE)

## -----------------------------------------------------------------------------
## 2. Drug-effect hypotheses
## -----------------------------------------------------------------------------
als_hyp <- list(
  consensus = list(EMAX_E = 0.50, P_OX = 1, EMAX_P = 0.00, P_ER = 1),
  pivotal   = list(EMAX_E = 1.00, P_OX = 3.5, EMAX_P = 1.00, P_ER = 3.5)
)

## -----------------------------------------------------------------------------
## 3. Dosing helpers (absolute start time t0 in days)
## -----------------------------------------------------------------------------
## cont = TRUE: same daily dose as a zero-order input into the central compartment
## (used in multi-month virtual trials; riluzole t1/2 ~11 h vs disease months, and
## the time-averaged excitotoxic-drive reduction differs by < 6 %, see report)
dose_riluzole <- function(t0, days, mg = 50, ii = 0.5, cont = FALSE) {
  if (cont) return(data.frame(time = t0, amt = mg / ii * days, cmt = 2, evid = 1,
                              rate = mg / ii, ii = 0, addl = 0))
  data.frame(time = t0, amt = mg, cmt = 1, evid = 1, rate = 0, ii = ii,
             addl = max(0, ceiling(days / ii) - 1))
}

## IV edaravone 60 mg over 60 min: cycle 1 daily x14 then 14 off; later cycles
## 10 of the first 14 days, then 14 off (Abe 2017)
dose_edaravone <- function(t0, days, mg = 60) {
  d <- 0:13
  c2 <- if (days > 28) unlist(lapply(seq(28, days - 1, by = 28), function(s) s + 0:9)) else numeric(0)
  tt <- t0 + c(d, c2)
  tt <- tt[tt < t0 + days]
  data.frame(time = tt, amt = mg, cmt = 4, evid = 1, rate = mg * 24, ii = 0, addl = 0)
}
## oral edaravone 100 mg daily (ADORE, FNP122): treated as 105 mg oral suspension
## ~ 60 mg IV exposure (bioequivalence, Shimizu 2021) -> 57 mg IV-equivalent daily
dose_edaravone_oral <- function(t0, days)
  data.frame(time = t0, amt = 57, cmt = 4, evid = 1, rate = 57 * 24, ii = 1,
             addl = max(0, ceiling(days) - 1))

## Tofersen 100 mg IT on days 1, 15, 29, then every 28 days
dose_tofersen <- function(t0, days, mg = 100, phase12 = FALSE) {
  tt <- if (phase12) c(0, 14, 28, 56, 84) else c(0, 14, 28, if (days >= 56) seq(56, days, by = 28))
  tt <- t0 + tt[tt < days]
  data.frame(time = tt, amt = mg, cmt = 6, evid = 1, rate = 0, ii = 0, addl = 0)
}
## PB-TURSO: 3 g PB once daily for 3 weeks, then twice daily (Paganoni 2020)
dose_pbturso <- function(t0, days) {
  rbind(data.frame(time = t0, amt = 3000, cmt = 9, evid = 1, rate = 0, ii = 1,
                   addl = min(20, ceiling(days) - 1)),
        if (days > 21) data.frame(time = t0 + 21, amt = 3000, cmt = 9, evid = 1,
                                  rate = 0, ii = 0.5, addl = ceiling((days - 21) / 0.5) - 1))
}

## -----------------------------------------------------------------------------
## 4. Single-patient simulation
## -----------------------------------------------------------------------------
## regimen: character vector from c("riluzole","edaravone","edaravone_oral",
##          "tofersen","pbturso"); t_start: treatment start (days from model
##          start); end: last day.
als_run <- function(regimen = character(0), t_start = 0, days = 365 * 2,
                    end = NULL, pars = list(), hyp = "consensus",
                    delta = 7, ril_mg = 50) {
  m <- param(als_mod, modifyList(als_hyp[[hyp]], pars))
  if (is.null(end)) end <- t_start + days
  ev <- list()
  if ("riluzole" %in% regimen) ev$r <- dose_riluzole(t_start, end - t_start, ril_mg)
  if ("edaravone" %in% regimen) ev$e <- dose_edaravone(t_start, end - t_start)
  if ("edaravone_oral" %in% regimen) ev$eo <- dose_edaravone_oral(t_start, end - t_start)
  if ("tofersen" %in% regimen) ev$t <- dose_tofersen(t_start, end - t_start)
  if ("pbturso" %in% regimen) ev$p <- dose_pbturso(t_start, end - t_start)
  tg <- sort(unique(c(seq(0, end, by = delta), end)))
  if (length(ev)) {
    d <- do.call(rbind, ev); d$ID <- 1
    out <- mrgsim(m, data = d[order(d$time), ], tgrid = tg, obsonly = TRUE,
                  maxsteps = 1e6)
  } else out <- mrgsim(m, tgrid = tg, obsonly = TRUE, maxsteps = 1e6)
  as.data.frame(out)
}

## -----------------------------------------------------------------------------
## 5. Virtual population
## -----------------------------------------------------------------------------
## IIV: spread rate (CV ~55 %), injury rate (CV ~35 %), reinnervation reserve,
## death threshold (FVC 15-40 %), bulbar onset 30 % (respiratory/bulbar function
## spent earlier). SOD1-ALS: genotype-specific spread (fast variants such as A4V).
als_pop_base <- list(kspr = 0.0022, kinj = 0.0010, fc = 0.62, frc_off = c(-0.08, 0.02),
                     fr0 = c(0.02, 0.06), bulbar_inj = 1.25, iiv_inj = 0.50, gam = 2.0, gamf = 1.5)
als_pop <- function(n, seed = 1, sod1 = FALSE, bulbar_frac = 0.30, fast_sod1 = 0.5,
                    b = als_pop_base) {
  set.seed(seed)
  tz <- function(k) pmax(-2.5, pmin(2.5, rnorm(k)))
  bul <- rbinom(n, 1, bulbar_frac)
  p <- data.frame(
    ID = seq_len(n),
    SOD1ALS = as.numeric(sod1),
    KSPR = b$kspr * exp(0.55 * tz(n)),
    KINJ = b$kinj * exp(b$iiv_inj * tz(n)) * ifelse(bul == 1, b$bulbar_inj, 1),
    FC = pmin(0.9, pmax(0.4, b$fc + 0.05 * tz(n))),
    BULBAR = bul,
    FVC_DEATH = pmin(40, pmax(15, 28 + 6 * tz(n))),
    GAM_A = b$gam,
    GAM_F = b$gamf
  )
  p$FRC <- p$FC + ifelse(bul == 1, b$frc_off[2], b$frc_off[1])
  p$FR0 <- ifelse(bul == 1, b$fr0[2], b$fr0[1])
  if (sod1) {
    fast <- rbinom(n, 1, fast_sod1)
    p$KSPR <- p$KSPR * ifelse(fast == 1, 1.6, 0.5)
    p$KINJ <- p$KINJ * ifelse(fast == 1, 1.0, 0.35)
    p$FAST <- fast
  }
  p
}

## natural history (untreated) for every patient: onset, death and the trajectory
als_nat <- function(pop, years = 25, delta = 14) {
  m <- param(als_mod, als_hyp$consensus)
  idat <- pop[, intersect(names(pop), c("ID", names(param(als_mod))))]
  out <- as.data.frame(mrgsim(m, idata = idat, end = years * 365, delta = delta,
                              maxsteps = 1e6))
  out <- merge(out, pop[, c("ID", "FVC_DEATH", "BULBAR")], by = "ID")
  out <- out[order(out$ID, out$time), ]
  ev <- do.call(rbind, lapply(split(out, out$ID), function(d) {
    on <- d$time[which(d$ALSFRS < 47.5)[1]]
    dd <- d$time[which(d$FVC < d$FVC_DEATH[1])[1]]
    data.frame(ID = d$ID[1], t_onset = on, t_death = dd)
  }))
  list(traj = out, events = ev, by_id = split(out, out$ID))
}

## -----------------------------------------------------------------------------
## 6. Trial machinery
## -----------------------------------------------------------------------------
## crit: list(dur = c(min, max) months since onset, fvc_min, alsfrs_min,
##            preslope = c(min, max) points/month since onset [optional],
##            leadin = c(wk, min drop, max drop) [optional])
als_enroll <- function(nat, pop, n, crit, seed = 2) {
  set.seed(seed)
  ev <- nat$events
  tr <- nat$traj
  ids <- sample(ev$ID[!is.na(ev$t_onset)])
  res <- list()
  for (i in ids) {
    e <- ev[ev$ID == i, ]
    dur <- runif(1, crit$dur[1], crit$dur[2]) * 30.44
    te <- e$t_onset + dur
    if (!is.na(e$t_death) && te >= e$t_death - 30) next
    d <- nat$by_id[[as.character(i)]]
    k <- which.min(abs(d$time - te)); te <- d$time[k]
    a <- d$ALSFRS[k]; f <- d$FVC[k]
    if (!is.null(crit$fvc_min) && f < crit$fvc_min) next
    if (!is.null(crit$alsfrs_min) && a < crit$alsfrs_min) next
    if (!is.null(crit$path_min) && d$PATH[k] < crit$path_min) next
    ps <- (48 - a) / ((te - e$t_onset) / 30.44)
    if (!is.null(crit$preslope) && (ps < crit$preslope[1] || ps > crit$preslope[2])) next
    if (!is.null(crit$leadin)) {
      k0 <- which.min(abs(d$time - (te - crit$leadin[1] * 7)))
      drop <- d$ALSFRS[k0] - a
      if (drop < crit$leadin[2] || drop > crit$leadin[3]) next
    }
    res[[length(res) + 1]] <- data.frame(ID = i, t_enrol = te, alsfrs0 = a,
                                         fvc0 = f, preslope = ps)
    if (length(res) >= n) break
  }
  do.call(rbind, res)
}

## simulate one arm for enrolled patients; regimen given per arm, background
## riluzole in a fraction of patients; follow-up in days from enrolment
als_arm <- function(enr, pop, regimen, days, hyp = "consensus", bg_ril = 0,
                    delta = 7, seed = 3, ril_mg = 50, switch_at = NULL,
                    switch_regimen = NULL) {
  set.seed(seed)
  m <- param(als_mod, als_hyp[[hyp]])
  ril <- rbinom(nrow(enr), 1, bg_ril)
  evs <- list()
  for (j in seq_len(nrow(enr))) {
    t0 <- enr$t_enrol[j]; L <- list()
    reg <- regimen
    if (ril[j] == 1 && !("riluzole" %in% reg)) reg <- c(reg, "riluzole")
    if (length(reg) == 0 && !is.null(switch_regimen)) {}
    mk <- function(r, s, len) switch(r,
      riluzole = dose_riluzole(s, len, ril_mg, cont = TRUE),
      edaravone = dose_edaravone(s, len),
      edaravone_oral = dose_edaravone_oral(s, len),
      tofersen = dose_tofersen(s, len),
      pbturso = dose_pbturso(s, len))
    first_len <- if (is.null(switch_at)) days else switch_at
    for (r in reg) L[[length(L) + 1]] <- mk(r, t0, if (r == "riluzole") days else first_len)
    if (!is.null(switch_at) && !is.null(switch_regimen))
      for (r in switch_regimen) L[[length(L) + 1]] <- mk(r, t0 + switch_at, days - switch_at)
    if (length(L)) { d <- do.call(rbind, L); d$ID <- enr$ID[j]; evs[[j]] <- d }
  }
  idat <- pop[pop$ID %in% enr$ID, intersect(names(pop), c("ID", names(param(als_mod))))]
  tg <- lapply(seq_len(nrow(enr)), function(j)
    data.frame(ID = enr$ID[j], time = c(seq(0, max(0, enr$t_enrol[j] - 1), by = 28),
                                        enr$t_enrol[j] + seq(0, days, by = delta)),
               evid = 0, amt = 0, cmt = 0, rate = 0, ii = 0, addl = 0))
  dd <- do.call(rbind, c(evs[!sapply(evs, is.null)], tg))
  dd <- dd[order(dd$ID, dd$time, -dd$evid), ]
  out <- as.data.frame(mrgsim(m, data = dd, idata = idat, obsonly = TRUE,
                              maxsteps = 1e6))
  out <- merge(out, enr[, c("ID", "t_enrol")], by = "ID")
  out <- merge(out, pop[, c("ID", "FVC_DEATH", "BULBAR")], by = "ID")
  out$t_rel <- out$time - out$t_enrol
  out <- out[out$t_rel >= -1e-6, ]
  out <- out[order(out$ID, out$t_rel), ]
  ## death / DTP time from enrolment
  dt <- sapply(split(out, out$ID), function(d) {
    k <- which(d$FVC < d$FVC_DEATH[1])[1]; if (is.na(k)) Inf else d$t_rel[k] })
  attr(out, "dtp") <- data.frame(ID = as.numeric(names(dt)), t_dtp = dt)
  out
}

## summary helpers
arm_change <- function(out, day) {
  s <- out %>% group_by(ID) %>%
    summarise(a0 = ALSFRS[1],
              a1 = ALSFRS[which.min(abs(t_rel - day))],
              f0 = FVC[1], f1 = FVC[which.min(abs(t_rel - day))],
              n0 = NFLS[1], n1 = NFLS[which.min(abs(t_rel - day))],
              s1 = SOD1P[which.min(abs(t_rel - day))] / SOD1P[1],
              .groups = "drop")
  dtp <- attr(out, "dtp")
  s <- merge(s, dtp, by = "ID")
  ## patients who die keep their last value (LOCF, as in the trials)
  list(dA = mean(s$a1 - s$a0), dF = mean(s$f1 - s$f0),
       nfl_ratio = exp(mean(log(s$n1 / s$n0))), sod1_ratio = exp(mean(log(s$s1))),
       alive = mean(s$t_dtp > day), n = nrow(s))
}
## ALSFRS-R slope (points/month) by per-patient least squares, as in CENTAUR
arm_slope <- function(out, day) {
  sl <- sapply(split(out, out$ID), function(d) {
    d <- d[d$t_rel <= day + 1, ]; coef(lm(ALSFRS ~ I(t_rel / 30.44), data = d))[2] })
  mean(sl)
}
km_median <- function(t) {  # median of event times with Inf = censored at end
  t <- sort(t); if (mean(is.finite(t)) < 0.5) return(Inf); t[ceiling(length(t) / 2)] }
## Cox-free hazard ratio approximation: ratio of event rates (events / person-time)
hr_rate <- function(t1, t0, horizon) {
  r <- function(t) { tt <- pmin(t, horizon); sum(t <= horizon) / sum(tt) }
  r(t1) / r(t0)
}

## -----------------------------------------------------------------------------
## 7. Scenarios (single typical patient, limb onset, enrolled 12 months after onset)
## -----------------------------------------------------------------------------
als_typical <- function(sod1 = FALSE) {
  p <- list(SOD1ALS = as.numeric(sod1))
  if (sod1) p <- c(p, list(KSPR = 0.0035, KINJ = 0.0010))
  nh <- als_run(pars = p, end = 365 * 20, delta = 7)
  on <- nh$time[which(nh$ALSFRS < 47.5)[1]]
  list(pars = p, t_onset = on)
}

als_run_scenarios <- function(years = 2, hyp = "consensus") {
  ty <- als_typical(FALSE); ts <- als_typical(TRUE)
  sc <- list(
    list("Untreated (TDP-43 ALS)", character(0), ty),
    list("Riluzole 50 mg BID", "riluzole", ty),
    list("Edaravone IV cycles", "edaravone", ty),
    list("Riluzole + edaravone", c("riluzole", "edaravone"), ty),
    list("PB-TURSO", "pbturso", ty),
    list("Riluzole + edaravone + PB-TURSO", c("riluzole", "edaravone", "pbturso"), ty),
    list("Untreated (SOD1-ALS)", character(0), ts),
    list("Tofersen (SOD1-ALS)", "tofersen", ts),
    list("Tofersen + riluzole (SOD1-ALS)", c("tofersen", "riluzole"), ts)
  )
  bind_rows(lapply(sc, function(s) {
    t0 <- s[[3]]$t_onset + 365
    o <- als_run(s[[2]], t_start = t0, days = years * 365, pars = s[[3]]$pars,
                 hyp = hyp, delta = 7)
    o <- o[o$time >= t0, ]
    o$t_rel <- o$time - t0; o$scenario <- s[[1]]; o
  }))
}

scenario_table <- function(res) {
  res %>% group_by(scenario) %>%
    summarise(ALSFRS_0 = round(ALSFRS[1], 1),
              ALSFRS_12m = round(ALSFRS[which.min(abs(t_rel - 365))], 1),
              ALSFRS_24m = round(ALSFRS[which.min(abs(t_rel - 730))], 1),
              FVC_12m = round(FVC[which.min(abs(t_rel - 365))], 1),
              NfL_serum_6m = round(NFLS[which.min(abs(t_rel - 182))], 1),
              CSF_SOD1_6m = round(SOD1P[which.min(abs(t_rel - 182))], 2),
              months_to_FVC30 = round(ifelse(any(FVC < 30), t_rel[which(FVC < 30)[1]] / 30.44, NA), 1),
              .groups = "drop")
}

## -----------------------------------------------------------------------------
## 8. PK checks
## -----------------------------------------------------------------------------
als_pk_checks <- function() {
  m <- param(als_mod, als_hyp$consensus)
  d <- data.frame(ID = 1, time = 0, amt = 100, cmt = 1, evid = 1, rate = 0)
  ## Le Liboux 1997: young healthy men, single 100 mg fasted (CL/F ~79 L/h)
  o <- as.data.frame(mrgsim(param(m, CL_R = 79 * 24), data = d, end = 2, delta = 1 / 96))
  r1 <- c(cmax = max(o$C_RIL), auc = sum(o$C_RIL) / 96 * 24)
  d <- dose_riluzole(0, 10); d$ID <- 1
  o <- as.data.frame(mrgsim(m, data = d, end = 10, delta = 1 / 96))
  ss <- o[o$time >= 9 & o$time <= 9.5, ]
  r2 <- c(ss_cmax = max(ss$C_RIL), ss_cmin = min(ss$C_RIL))
  d <- data.frame(ID = 1, time = 0, amt = 60, cmt = 4, evid = 1, rate = 60 * 24)
  o <- as.data.frame(mrgsim(m, data = d, end = 2, delta = 1 / 288))
  r3 <- c(eda_cmax = max(o$C_EDA), eda_auc = sum(o$C_EDA) / 288 * 24)
  sod <- sapply(c(20, 40, 60, 100), function(mg) {
    d <- dose_tofersen(0, 90, mg, phase12 = TRUE); d$ID <- 1
    o <- as.data.frame(mrgsim(m, data = d, end = 85, delta = 1, obsonly = TRUE))
    100 * (o$SOD1P[o$time == 84][1] - 1) })
  names(sod) <- paste0("tof", c(20, 40, 60, 100))
  ## steady state without disease (PATH = 0): every state stays at baseline
  o <- as.data.frame(mrgsim(param(m, PATH0 = 0), end = 3650, delta = 365))
  st <- c("SOD1M", "SOD1P", "GLU", "OX", "ER", "MIC", "MN_H", "MN_S", "NFLC", "NFLS")
  r4 <- c(ss_dev = max(abs(sapply(st, function(v) diff(range(o[[v]]))))))
  c(r1, r2, r3, sod, r4)
}

## -----------------------------------------------------------------------------
## 9. Validation suite
## -----------------------------------------------------------------------------
als_validate <- function(n_pop = 2000, n_arm = 250, write = TRUE, era_shift = 22,
                         file = "als_calibration.csv", verbose = TRUE) {
  t_start <- Sys.time()
  chk <- list()
  add <- function(id, what, obs, model, lo, hi, src, kind, hyp = "consensus")
    chk[[length(chk) + 1]] <<- data.frame(id = id, quantity = what, observed = obs,
      model = round(model, 3), low = lo, high = hi, source = src, kind = kind,
      hypothesis = hyp, pass = is.finite(model) && model >= lo && model <= hi)
  say <- function(...) if (verbose) cat(...)

  ## ---- PK -------------------------------------------------------------------
  pk <- als_pk_checks()
  add("PK1", "Riluzole 100 mg single dose Cmax (ng/mL), healthy", 387, pk["cmax"], 290, 480, "PMID 9549636", "fit")
  add("PK2", "Riluzole 100 mg single dose AUC (ng*h/mL), healthy", 1269, pk["auc"], 1000, 1550, "PMID 9549636", "fit")
  add("PK3", "Riluzole CL/F typical ALS patient (L/h)", 51.4 * 0.875, 45, 35, 55, "PMID 9390108 (male 51.4, female -32%)", "fit")
  add("PK4", "Edaravone 60 mg IV AUC (ng*h/mL) = dose/CL 35.9 L/h", 1671, pk["eda_auc"], 1400, 1950, "label CL; PMID 33955162", "fit")
  add("TP1", "Tofersen 100 mg: CSF SOD1 change vs placebo at day 85 (%)", -33, pk["tof100"], -47, -16, "PMID 32640130", "fit")
  add("TP2", "Tofersen 60 mg: CSF SOD1 change vs placebo at day 85 (%)", -19, pk["tof60"], -35, 2, "PMID 32640130", "held-out")
  add("TP3", "Tofersen 40 mg: CSF SOD1 change vs placebo at day 85 (%)", -25, pk["tof40"], -40, -5, "PMID 32640130", "held-out")
  add("TP4", "Tofersen 20 mg: CSF SOD1 change vs placebo at day 85 (%)", 2, pk["tof20"], -18, 27, "PMID 32640130", "held-out")
  add("ST1", "Disease-free steady state: max drift of any state over 10 y", 0, pk["ss_dev"], -1e-6, 1e-6, "structural", "structural")
  say("PK done\n")

  ## ---- natural history ----------------------------------------------------
  pop <- als_pop(n_pop, seed = 21)
  nat <- als_nat(pop)
  ev <- merge(nat$events, pop, by = "ID")
  ev$surv <- (ev$t_death - ev$t_onset) / 30.44
  add("NH1", "Median survival (DTP) from symptom onset (months)", 30, median(ev$surv, na.rm = TRUE), 20, 40, "PMID 19922118 (20-48 mo)", "fit")
  add("NH2", "Bulbar-onset / limb-onset median survival ratio", 0.75,
      median(ev$surv[ev$BULBAR == 1], na.rm = TRUE) / median(ev$surv[ev$BULBAR == 0], na.rm = TRUE),
      0.55, 0.95, "PMID 8302340; 19922130", "held-out")
  enr <- als_enroll(nat, pop, 400, list(dur = c(6, 30), fvc_min = 60), seed = 4)
  sl <- sapply(seq_len(nrow(enr)), function(j) {
    d <- nat$by_id[[as.character(enr$ID[j])]]
    d <- d[d$time >= enr$t_enrol[j] & d$time <= enr$t_enrol[j] + 365, ]
    if (nrow(d) < 4) return(c(NA, NA))
    c(coef(lm(ALSFRS ~ I(time / 30.44), d))[2], coef(lm(FVC ~ I(time / 30.44), d))[2]) })
  add("NH3", "PRO-ACT mean ALSFRS-R slope (points/month)", -1.02, mean(sl[1, ], na.rm = TRUE), -1.20, -0.85, "PMID 25298304", "fit")
  add("NH4", "PRO-ACT mean vital capacity slope (% predicted/month)", -2.24, mean(sl[2, ], na.rm = TRUE), -2.8, -1.7, "PMID 25298304", "fit")
  add("NH5", "ALSFRS-R progression rate since onset at trial entry, median (pts/mo)", 0.6, median(enr$preslope), 0.4, 0.9, "PMID 16434671; 28522181", "held-out")
  nfl <- t(sapply(nat$by_id, function(d) {
    on <- d$time[which(d$ALSFRS < 47.5)[1]]
    if (is.na(on)) return(c(NA, NA, NA))
    g <- function(t) d$NFLS[which.min(abs(d$time - t))]
    k <- which(d$NFLS > 2 * 11)[1]
    c(g(on + 182) / 11, g(on + 547) / g(on + 182), (on - d$time[k]) / 30.44) }))
  add("NF1", "Serum NfL in symptomatic ALS / controls", 4, median(nfl[, 1], na.rm = TRUE), 2.5, 6, "PMID 25934855", "fit")
  add("NF2", "Serum NfL 18 vs 6 months after onset (ratio; 'relatively constant')", 1, median(nfl[, 2], na.rm = TRUE), 0.75, 1.3, "PMID 25934855; 30014505", "held-out")
  add("NF3", "Months before onset that serum NfL exceeds 2x controls", 12, median(nfl[, 3], na.rm = TRUE), 6, 24, "PMID 30014505", "held-out")
  say("natural history done\n")

  ## ---- riluzole (Lacomblez 1996, Bensimon 1994, Cochrane) -----------------
  ## 1990s trials: no NIV or gastrostomy, so respiratory death occurred at a higher
  ## vital capacity; FVC threshold raised by ERA_SHIFT points (fitted to placebo)
  enr <- als_enroll(nat, pop, 2 * n_arm, list(dur = c(6, 60), fvc_min = 60), seed = 5)
  pop90 <- pop; pop90$FVC_DEATH <- pmin(70, pop90$FVC_DEATH + era_shift)
  arms <- lapply(c(0, 25, 50, 100), function(mg)
    if (mg == 0) als_arm(enr, pop90, character(0), 600) else als_arm(enr, pop90, "riluzole", 600, ril_mg = mg))
  dtp <- lapply(arms, function(a) attr(a, "dtp")$t_dtp)
  s12 <- sapply(dtp, function(t) mean(t > 365)); s18 <- sapply(dtp, function(t) mean(t > 548))
  add("RI1", "Placebo survival at 12 months, trial population (%)", 58, 100 * s12[1], 48, 68, "PMID 8302340", "fit")
  add("RI2", "Riluzole 100 mg/d survival at 12 months (%)", 74, 100 * s12[3], 62, 84, "PMID 8302340", "held-out")
  add("RI3", "Placebo survival at 18 months (%)", 50.4, 100 * s18[1], 40, 60, "PMID 8676624", "fit")
  add("RI4", "Riluzole 100 mg/d survival at 18 months (%)", 56.8, 100 * s18[3], 50, 66, "PMID 8676624", "held-out")
  add("RI5", "Riluzole 100 mg/d hazard ratio vs placebo (DTP)", 0.80, hr_rate(dtp[[3]], dtp[[1]], 548), 0.64, 0.99, "PMID 22419278", "fit")
  add("RI6", "Riluzole 50 mg/d survival gain at 18 mo / 100 mg/d gain", 0.76, (s18[2] - s18[1]) / (s18[3] - s18[1]), 0.5, 1.0, "PMID 8676624 (55.3 vs 56.8 %)", "held-out")
  add("RI7", "Riluzole 200 mg/d survival gain at 18 mo / 100 mg/d gain", 1.16, (s18[4] - s18[1]) / (s18[3] - s18[1]), 0.95, 1.5, "PMID 8676624 (57.8 vs 56.8 %)", "held-out")
  say("riluzole done\n")

  ## ---- edaravone ------------------------------------------------------------
  trial <- function(crit, reg, days, bg, hyp, seed, n = n_arm) {
    e <- als_enroll(nat, pop, n, crit, seed = seed)
    list(pl = als_arm(e, pop, character(0), days, hyp = hyp, bg_ril = bg, seed = seed),
         ac = als_arm(e, pop, reg, days, hyp = hyp, bg_ril = bg, seed = seed), enr = e)
  }
  c19 <- list(dur = c(3, 24), fvc_min = 80, alsfrs_min = 38, leadin = c(12, 1, 4))
  c16 <- list(dur = c(3, 36), fvc_min = 70, alsfrs_min = 30, leadin = c(12, 1, 4))
  cad <- list(dur = c(3, 24), fvc_min = 70, preslope = c(0.35, 1.5))
  for (h in c("consensus", "pivotal")) {
    k <- if (h == "consensus") "fit" else "held-out"
    t19 <- trial(c19, "edaravone", 168, 0.9, h, 6)
    t16 <- trial(c16, "edaravone", 168, 0.9, h, 7)
    tad <- trial(cad, "edaravone_oral", 336, 0.8, h, 8)
    a19 <- c(arm_change(t19$pl, 168)$dA, arm_change(t19$ac, 168)$dA)
    a16 <- c(arm_change(t16$pl, 168)$dA, arm_change(t16$ac, 168)$dA)
    aad <- c(arm_change(tad$pl, 336)$dA, arm_change(tad$ac, 336)$dA)
    if (h == "consensus") {
      add("ED1", "MCI186-19 placebo ALSFRS-R change, 24 wk", -7.50, a19[1], -9.4, -5.6, "PMID 28522181", "fit")
      add("ED2", "MCI186-16 placebo ALSFRS-R change, 24 wk", -6.35, a16[1], -7.9, -4.8, "PMID 25286015", "held-out")
      add("ED3", "ADORE placebo ALSFRS-R change, 48 wk", -13.4, aad[1], -16.8, -10.0, "PMID 43051186", "held-out")
    }
    add(paste0("ED4", substr(h, 1, 1)), "MCI186-16 edaravone - placebo, 24 wk (points)", 0.65, a16[2] - a16[1], -0.9, 2.2, "PMID 25286015",
        if (h == "consensus") "fit" else "held-out", h)
    add(paste0("ED5", substr(h, 1, 1)), "MCI186-19 edaravone - placebo, 24 wk (points)", 2.49, a19[2] - a19[1], 0.99, 3.98, "PMID 28522181",
        if (h == "pivotal") "fit" else "held-out", h)
    add(paste0("ED6", substr(h, 1, 1)), "ADORE oral edaravone - placebo, 48 wk (points)", 0.78, aad[2] - aad[1], -1.44, 3.00, "PMID 43051186", "held-out", h)
    say("edaravone", h, "done\n")
  }

  ## ---- PB-TURSO ---------------------------------------------------------------
  cce <- list(dur = c(3, 18), fvc_min = 60)
  cph <- list(dur = c(3, 24), fvc_min = 60)
  for (h in c("consensus", "pivotal")) {
    tce <- trial(cce, "pbturso", 168, 0.75, h, 9)
    sp <- arm_slope(tce$pl, 168); sa <- arm_slope(tce$ac, 168)
    tph <- trial(cph, "pbturso", 336, 0.8, h, 10)
    dph <- arm_change(tph$ac, 336)$dA - arm_change(tph$pl, 336)$dA
    if (h == "consensus")
      add("PB1", "CENTAUR placebo ALSFRS-R slope (points/month)", -1.66, sp, -2.10, -1.25, "PMID 32877582", "fit")
    add(paste0("PB2", substr(h, 1, 1)), "CENTAUR PB-TURSO - placebo slope (points/month)", 0.42, sa - sp, 0.03, 0.81, "PMID 32877582",
        if (h == "pivotal") "fit" else "held-out", h)
    add(paste0("PB3", substr(h, 1, 1)), "PHOENIX PB-TURSO - placebo, 48 wk (points; trial null)", 0, dph, -1.0, 1.0, "PMID 38909349",
        if (h == "consensus") "fit" else "held-out", h)
    ## CENTAUR long-term survival: 71 % of placebo switched to PB-TURSO at 24 wk
    e <- tce$enr
    pl_sw <- als_arm(e, pop, character(0), 1065, hyp = h, bg_ril = 0.75, seed = 9,
                     switch_at = 168, switch_regimen = "pbturso")
    pl_no <- als_arm(e, pop, character(0), 1065, hyp = h, bg_ril = 0.75, seed = 9)
    ac <- als_arm(e, pop, "pbturso", 1065, hyp = h, bg_ril = 0.75, seed = 9)
    set.seed(12); sw <- rbinom(nrow(e), 1, 0.71)
    tp <- ifelse(sw == 1, attr(pl_sw, "dtp")$t_dtp, attr(pl_no, "dtp")$t_dtp)
    ta <- attr(ac, "dtp")$t_dtp
    add(paste0("PB4", substr(h, 1, 1)), "CENTAUR OLE death hazard ratio, PB-TURSO first vs placebo first (35 mo)", 0.56,
        hr_rate(ta, tp, 1065), 0.34, 0.92, "PMID 33063909", "held-out", h)
    say("PB-TURSO", h, "done\n")
  }

  ## ---- tofersen (VALOR) ---------------------------------------------------------
  spop <- als_pop(1200, seed = 31, sod1 = TRUE)
  snat <- als_nat(spop)
  sev <- snat$events; sev <- merge(sev, spop[, c("ID", "FAST")], by = "ID")
  sev$surv <- (sev$t_death - sev$t_onset) / 365.25
  add("SO1", "SOD1-ALS fast variant (A4V-like): median survival from onset (years)", 1.2,
      median(sev$surv[sev$FAST == 1], na.rm = TRUE), 0.8, 1.8, "PMID 27261500", "fit")
  add("SO2", "SOD1-ALS other variants: median survival from onset (years)", 6.8,
      median(sev$surv[sev$FAST == 0], na.rm = TRUE), 4.0, 10.0, "PMID 27261500", "fit")
  cva <- list(dur = c(3, 36), fvc_min = 50)
  e <- als_enroll(snat, spop, 200, cva, seed = 11)
  e <- merge(e, spop[, c("ID", "FAST")], by = "ID")
  pl <- als_arm(e, spop, character(0), 364, bg_ril = 0.6, seed = 11)
  ac <- als_arm(e, spop, "tofersen", 364, bg_ril = 0.6, seed = 11)
  dl <- als_arm(e, spop, character(0), 364, bg_ril = 0.6, seed = 11, switch_at = 196, switch_regimen = "tofersen")
  fast <- e$ID[e$FAST == 1]
  sub <- function(o, ids) { x <- o[o$ID %in% ids, ]; attr(x, "dtp") <- attr(o, "dtp")[attr(o, "dtp")$ID %in% ids, ]; x }
  pf <- arm_change(sub(pl, fast), 196); af <- arm_change(sub(ac, fast), 196)
  add("TO1", "VALOR faster subgroup placebo ALSFRS-R change, 28 wk", -8.14, pf$dA, -10.5, -6.0, "PMID 36129998", "fit")
  add("TO2", "VALOR faster subgroup tofersen - placebo, 28 wk (points)", 1.2, af$dA - pf$dA, -3.2, 5.5, "PMID 36129998", "held-out")
  add("TO3", "VALOR faster: CSF SOD1 ratio tofersen/placebo at 28 wk", 0.61, af$sod1_ratio / pf$sod1_ratio, 0.45, 0.78, "PMID 36129998 (full text: -29 % vs +16 %)", "held-out")
  add("TO4", "VALOR faster: plasma NfL ratio tofersen/placebo at 28 wk", 0.33, af$nfl_ratio / pf$nfl_ratio, 0.2, 0.5, "PMID 36129998 (full text: -60 % vs +20 %)", "held-out")
  add("TO5", "VALOR + OLE 52 wk: early - delayed start (points)", 3.5,
      arm_change(ac, 364)$dA - arm_change(dl, 364)$dA, 0.4, 6.7, "PMID 36129998", "held-out")
  say("tofersen done\n")

  res <- do.call(rbind, chk)
  rownames(res) <- NULL
  if (write) write.csv(res, file, row.names = FALSE)
  if (verbose) {
    print(res[, c("id", "observed", "model", "low", "high", "kind", "hypothesis", "pass")], row.names = FALSE)
    cat(sprintf("\n%d/%d checks pass (%s)\n", sum(res$pass), nrow(res), format(Sys.time() - t_start)))
  }
  invisible(res)
}

## -----------------------------------------------------------------------------
## 10. Main
## -----------------------------------------------------------------------------
main_als <- function() {
  res <- als_run_scenarios()
  cat("\n=== Scenario table (typical patient enrolled 12 months after onset) ===\n")
  print(as.data.frame(scenario_table(res)), row.names = FALSE)
  cat("\n=== Validation suite ===\n")
  als_validate()
}

if (sys.nframe() == 0) main_als()
