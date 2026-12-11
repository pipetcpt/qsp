################################################################################
##  Alopecia Areata (AA) — QSP model, v2 (validated 2026-12-11)
##  mrgsolve ODE model, time unit = HOURS
##
##  From R:      source("aa_mrgsolve_model.R"); o <- aa_run("bari4")
##  From shell:  Rscript aa_mrgsolve_model.R   (runs main_aa(): scenarios,
##               virtual trials, calibration checks; writes aa_calibration.csv
##               and aa_validation_output.txt)
##
##  v1 -> v2 (see aa_validation_report.md).  v1 did not build (all 20
##  compartments declared in both $CMT and $INIT; $TABLE used variables local
##  to $ODE).  Patched to run, the untreated patient diverged to NaN within
##  60 h (an unbounded CD8/NK/IFN-g loop), baricitinib 1-6 mg all took SALT
##  from 50 to 0.6 within ONE week (hair cannot regrow that fast), one
##  shared central compartment carried every drug, ritlecitinib reached NaN,
##  and the "SALT50" calibration claims (35.9 / 22.8 / 6.2 %) were the
##  BRAVE-AA SALT<=20 rates, never produced by the code.
##
##  v2 structure (20 ODE states):
##    PK   baricitinib gut/central/peripheral (3), ritlecitinib gut/central (2)
##         + free JAK3 fraction (covalent inactivation, 1),
##         tofacitinib gut/central (2)
##    JAK-STAT loop (relative to the patient's untreated state = 1):
##         perifollicular IFN-g, follicular pSTAT1, IL-15, CD8 pSTAT5,
##         CXCL10, MHC-I/NKG2DL (immune-privilege collapse),
##         CD8+NKG2D+ effectors, resident-memory pool (8)
##    Hair follicles: dystrophic/arrested, regrowing-1, regrowing-2 (3);
##         normal anagen = 1 - the rest.  Cumulative drug AUC tracker (1).
##  SALT = 100 * (1 - normal - 0.5 * regrowing-2).
##
##  Fixed point.  Every immune state is written as k * (target - X) with
##  target = 1 at no drug, and the follicle states start at the analytic
##  steady state of the patient's baseline SALT (the damage rate KD is solved
##  for by bisection in $MAIN).  Untreated drift over 3 years: 0.
##
##  Responder rates need between-patient variability, so trials are run on a
##  virtual population (aa_pop): baseline SALT 50-100 (45 % >= 95, as in
##  BRAVE-AA), log-normal IIV on drug clearance and on the attack threshold
##  A50, a small slow drift of autoimmune drive, and a minority of patients
##  whose drive falls spontaneously (the placebo responders).
##
##  Calibration (fitted, see aa_validate()):
##    * PK: baricitinib CL/F 17 L/h (Shi 2014), ritlecitinib CL 43.7 L/h,
##      Vss 73.8 L, F 0.64 (Bauman 2024), tofacitinib CL/F 26.7 L/h, V/F 125 L
##      (Ma 2018)
##    * BRAVE-AA1 week-36 SALT<=20: baricitinib 4 mg 38.8 %, 2 mg 22.8 %,
##      placebo 6.2 % (King 2022 NEJM)
##    * ALLEGRO week-24 SALT<=20, ritlecitinib 50 mg 23 % (King 2023 Lancet)
##    * BRAVE-AA1 randomised withdrawal: 0 % lost benefit at 4 weeks,
##      ~10 % at 8 weeks, 80 % by week 152 (King 2024 JAMA Dermatol)
##  Held out: BRAVE-AA2, ALLEGRO 30 mg / 10 mg / 200-mg loading arms and
##  placebo, ALLEGRO phase 2a SALT30, tofacitinib open-label SALT50 at
##  3 months (Kennedy Crispin 2016), relapse time after tofacitinib, 4-mg
##  responders maintained at week 104, recapture on retreatment.
################################################################################

suppressPackageStartupMessages(library(mrgsolve))

aa_code <- '
$PROB Alopecia areata QSP v2 (hours)

$PARAM
// ---------------- PK ----------------
KA_B   = 2.0     // baricitinib absorption (1/h); Tmax ~1-1.5 h (Shi 2014)
CL_B   = 17.0    // CL/F (L/h), healthy volunteers (Shi 2014)
VC_B   = 60.0    // Vc/F (L)   bi-exponential decline (Shi 2014); split assumed
Q_B    = 4.0     // Q/F  (L/h) assumed
VP_B   = 40.0    // Vp/F (L)   assumed (terminal t1/2 ~ 9 h)
KA_R   = 2.5     // ritlecitinib absorption (1/h); Tmax ~0.5 h (Bauman 2024)
CL_R   = 68.3    // CL/F = 43.7 / 0.64 (L/h) (Bauman 2024)
V_R    = 115.0   // V/F  = 73.8 / 0.64 (L)   (Bauman 2024)
KA_T   = 3.0     // tofacitinib absorption (1/h); zero-order D 0.69 h (Ma 2018)
CL_T   = 26.7    // CL/F (L/h) (Ma 2018)
V_T    = 125.0   // V/F (L)    (Ma 2018)
ETA_CL = 0       // individual log-deviation of drug clearance

// ---------------- JAK pharmacology ----------------
IC50_B1 = 33     // baricitinib IC50 on IFN-g -> pSTAT1 (JAK1/2), total ng/mL (fitted)
IC50_B5 = 33     // baricitinib IC50 on IL-15 -> pSTAT5 via JAK1 (ng/mL) (= IC50_B1, assumed)
RT1     = 2.0    // tofacitinib / baricitinib molar IC50 ratio, IFN-g arm (assumed: weaker JAK2 block)
RT5     = 0.5    // ... IL-15 arm (tofacitinib also blocks JAK3; assumed 2x)
KSYN3   = 0.0289 // JAK3 resynthesis (1/h), t1/2 24 h (assumed)
KINACT  = 0.0008   // ritlecitinib covalent JAK3 inactivation (1/h per ng/mL) (fitted)
ETA_P   = 0      // individual log-deviation of JAK-pathway dependence (scales all IC50s up, KINACT down)

// ---------------- immune loop exponents ----------------
G15  = 1.0       // IL-15 ~ pSTAT1^G15 (IFN-g induces follicular IL-15)
GC   = 1.0       // CXCL10 ~ pSTAT1^GC
GMHC = 1.0       // MHC-I / NKG2DL ~ pSTAT1^GMHC
GX   = 0.25       // effector recruitment ~ CXCL10^GX
GA   = 0.25       // effector activation/expansion ~ pSTAT5^GA
GM   = 0.25       // resident-memory survival ~ pSTAT5^GM

// ---------------- turnover (1/h) ----------------
K_IFN = 0.1155   // IFN-g t1/2 6 h
K_PS  = 2.0      // STAT phosphorylation equilibrates in ~1 h
K_15  = 0.0289   // IL-15 t1/2 24 h
K_CX  = 0.0289   // CXCL10 t1/2 24 h
K_MHC = 0.00413  // MHC-I / NKG2DL t1/2 7 d
K_TE  = 0.00578  // effector CD8 t1/2 5 d
K_TRM = 0.00048  // resident-memory t1/2 60 d (fitted to BRAVE-AA1 withdrawal; 30-240 d all fit)

// ---------------- hair follicles ----------------
SALT0 = 85       // baseline SALT score (sets KD)
KR0   = 0.0020   // max re-entry of arrested follicles into anagen (1/h) (fitted)
A50   = 0.95     // attack level halving re-entry (fitted)
NH    = 1.5      // Hill coefficient of re-entry block
ETA_A = 0        // individual log-deviation of A50
KTR   = 0.0020   // transit through each regrowing stage (1/h) (fitted)

// ---------------- autoimmune drive drift ----------------
SD    = 0        // individual log-change of drive (spontaneous course)
TAU_D = 4368     // drift time constant (h) = 26 weeks

$CMT GUT_B CEN_B PER_B GUT_R CEN_R J3F GUT_T CEN_T
     IFNG PS1 IL15 PS5 CX10 MHC TEFF TRM
     FD FR1 FR2 AUCB

$GLOBAL
double salt_of_kd(double d, double a, double b) {
  double bd = b + d;
  double FD = d / (a + d);
  double FR1 = a*FD/bd;
  double FR2 = b*FR1/bd;
  double FA = 1.0 - FD - FR1 - FR2;
  return 100.0 * (1.0 - FA - 0.5*FR2);
}

$MAIN
double A50i = A50 * exp(ETA_A);
double kr1  = KR0 / (1.0 + pow(1.0/A50i, NH));
double s0   = SALT0; if (s0 > 99.5) s0 = 99.5; if (s0 < 1) s0 = 1;
double lo = -20.0;                           // bisection on log(KD)
double hi = 5.0;
for (int it = 0; it < 80; ++it) {
  double mid = 0.5*(lo+hi);
  if (salt_of_kd(exp(mid), kr1, KTR) > s0) hi = mid; else lo = mid;
}
double KD = exp(0.5*(lo+hi));
double bd = KTR + KD;
double FD00 = KD / (kr1 + KD);
J3F_0  = 1; IFNG_0 = 1; PS1_0 = 1; IL15_0 = 1; PS5_0 = 1; CX10_0 = 1;
MHC_0  = 1; TEFF_0 = 1; TRM_0 = 1;
FD_0   = FD00;
FR1_0  = kr1*FD00/bd;
FR2_0  = KTR*kr1*FD00/(bd*bd);
double CLi = exp(ETA_CL);
double Pi  = exp(ETA_P);

$ODE
double Cb = CEN_B / VC_B * 1000.0;           // ng/mL
double Cr = CEN_R / V_R  * 1000.0;
double Ct = CEN_T / V_T  * 1000.0;
dxdt_GUT_B = -KA_B*GUT_B;
dxdt_CEN_B =  KA_B*GUT_B - (CL_B*CLi + Q_B)/VC_B*CEN_B + Q_B/VP_B*PER_B;
dxdt_PER_B =  Q_B/VC_B*CEN_B - Q_B/VP_B*PER_B;
dxdt_GUT_R = -KA_R*GUT_R;
dxdt_CEN_R =  KA_R*GUT_R - CL_R*CLi/V_R*CEN_R;
dxdt_GUT_T = -KA_T*GUT_T;
dxdt_CEN_T =  KA_T*GUT_T - CL_T*CLi/V_T*CEN_T;
dxdt_J3F   =  KSYN3*(1.0 - J3F) - KINACT/Pi*Cr*J3F;
dxdt_AUCB  =  Cb;

// JAK inhibition. IFN-g signals via JAK1/JAK2; IL-15 via JAK1/JAK3.
double IC50_T1 = IC50_B1 * (312.4/371.4) * RT1;
double IC50_T5 = IC50_B5 * (312.4/371.4) * RT5;
double u1 = (Cb/IC50_B1 + Ct/IC50_T1)/Pi;
double INH1 = u1/(1.0 + u1);                     // IFN-g arm
double u5 = (Cb/IC50_B5 + Ct/IC50_T5)/Pi;
double S5J = (1.0/(1.0 + u5)) * J3F;             // IL-15 arm: JAK1 x JAK3 left

// Autoimmune drive with slow spontaneous drift
double AD = exp(SD * (1.0 - exp(-SOLVERTIME/TAU_D)));

// JAK-STAT immune loop (all = 1 untreated)
dxdt_PS1  = K_PS *(IFNG*(1.0-INH1) - PS1);
dxdt_IL15 = K_15 *(pow(PS1, G15) - IL15);
dxdt_PS5  = K_PS *(IL15*S5J - PS5);
dxdt_CX10 = K_CX *(pow(PS1, GC) - CX10);
dxdt_MHC  = K_MHC*(pow(PS1, GMHC) - MHC);
dxdt_TRM  = K_TRM*(pow(PS5, GM) - TRM);
dxdt_TEFF = K_TE *(AD*TRM*pow(CX10, GX)*pow(PS5, GA) - TEFF);
dxdt_IFNG = K_IFN*(TEFF - IFNG);

// Follicle attack and hair cycle
double ATK = TEFF*MHC;
double KR  = KR0/(1.0 + pow(ATK/A50i, NH));
double FA  = 1.0 - FD - FR1 - FR2;
dxdt_FD  = KD*ATK*(FA + FR1 + FR2) - KR*FD;   // regrowing follicles are attacked too
dxdt_FR1 = KR*FD - KTR*FR1 - KD*ATK*FR1;
dxdt_FR2 = KTR*FR1 - KTR*FR2 - KD*ATK*FR2;

$TABLE
capture C_bari = CEN_B / VC_B * 1000.0;
capture C_ritl = CEN_R / V_R * 1000.0;
capture C_tofa = CEN_T / V_T * 1000.0;
double u1t = (C_bari/IC50_B1 + C_tofa/(IC50_B1*(312.4/371.4)*RT1))/Pi;
double u5t = (C_bari/IC50_B5 + C_tofa/(IC50_B5*(312.4/371.4)*RT5))/Pi;
capture pSTAT1_inh = 100.0 * u1t/(1.0+u1t);
capture pSTAT5_inh = 100.0 * (1.0 - J3F/(1.0+u5t));
capture JAK3_occ = 100.0 * (1.0 - J3F);
capture ATTACK = TEFF*MHC;
capture HAIR = 100.0 * (1.0 - FD - FR1 - FR2);
capture SALT = 100.0 * (FD + FR1 + 0.5*FR2);
capture KDi = KD;
'

## ---------------------------------------------------------------------------
## model handle
## ---------------------------------------------------------------------------
.aa_env <- new.env()
aa_model <- function() {
  if (is.null(.aa_env$mod))
    .aa_env$mod <- mcode_cache("aa_v2", aa_code, quiet = TRUE)
  .aa_env$mod
}

## ---------------------------------------------------------------------------
## regimens: list(drug, dose_mg, interval_h, loading = c(mg, days))
## ---------------------------------------------------------------------------
AA_REGIMENS <- list(
  placebo   = list(label = "Placebo",                         drug = "none"),
  bari2     = list(label = "Baricitinib 2 mg qd",             drug = "bari", mg = 2,  ii = 24),
  bari4     = list(label = "Baricitinib 4 mg qd",             drug = "bari", mg = 4,  ii = 24),
  ritl10    = list(label = "Ritlecitinib 10 mg qd",           drug = "ritl", mg = 10, ii = 24),
  ritl30    = list(label = "Ritlecitinib 30 mg qd",           drug = "ritl", mg = 30, ii = 24),
  ritl50    = list(label = "Ritlecitinib 50 mg qd",           drug = "ritl", mg = 50, ii = 24),
  ritl200_50 = list(label = "Ritlecitinib 200 mg x4 wk -> 50 mg", drug = "ritl", mg = 50, ii = 24, load = c(200, 28)),
  ritl200_30 = list(label = "Ritlecitinib 200 mg x4 wk -> 30 mg", drug = "ritl", mg = 30, ii = 24, load = c(200, 28)),
  tofa5bid  = list(label = "Tofacitinib 5 mg bid",            drug = "tofa", mg = 5,  ii = 12)
)
AA_CMT <- c(bari = 1, ritl = 4, tofa = 7)

aa_events <- function(reg, weeks, start_h = 0) {
  r <- if (is.character(reg)) AA_REGIMENS[[reg]] else reg
  if (is.null(r) || r$drug == "none" || weeks <= 0) return(NULL)
  end_h <- weeks * 168
  t <- seq(0, end_h - 1e-6, by = r$ii)
  amt <- rep(r$mg, length(t))
  if (!is.null(r$load)) amt[t < r$load[2] * 24] <- r$load[1]
  data.frame(time = start_h + t, amt = amt, cmt = AA_CMT[[r$drug]], evid = 1)
}

## ---------------------------------------------------------------------------
## single patient
## ---------------------------------------------------------------------------
aa_run <- function(reg = "bari4", weeks = 36, param = list(), delta = 24,
                   off_weeks = 0) {
  mod <- if (length(param)) param(aa_model(), param) else aa_model()
  ev <- aa_events(reg, weeks)
  end <- (weeks + off_weeks) * 168
  if (is.null(ev)) ev <- data.frame(time = 0, amt = 0, cmt = 1, evid = 1)
  d <- cbind(ID = 1, ev)
  out <- mrgsim_d(mod, d, end = end, delta = delta, obsonly = TRUE)
  o <- as.data.frame(out)
  o$week <- o$time / 168
  o$regimen <- if (is.character(reg)) AA_REGIMENS[[reg]]$label else "custom"
  o
}

## ---------------------------------------------------------------------------
## virtual population
## ---------------------------------------------------------------------------
AA_POP <- list(p_very_severe = 0.45,   # SALT 95-100 at baseline (BRAVE-AA ~45 %)
               om_cl = 0.30,           # IIV on CL/F (assumed)
               om_a = 0.50,            # IIV on attack threshold A50 (assumed)
               om_p = 1.00,            # IIV on JAK-pathway dependence (fitted)
               sd_drift = 0.08,        # SD of slow drive drift in non-remitters (assumed)
               p_rem = 0.06,           # fraction entering spontaneous remission (fitted to placebo)
               rem_depth = 1.5)        # log-fall of drive in a remitter (assumed)

aa_pop <- function(n = 400, seed = 2026, pop = AA_POP) {
  set.seed(seed)
  vs <- runif(n) < pop$p_very_severe
  data.frame(ID = seq_len(n),
             SALT0 = ifelse(vs, runif(n, 95, 100), runif(n, 50, 94.9)),
             ETA_CL = rnorm(n, 0, pop$om_cl),
             ETA_A = rnorm(n, 0, pop$om_a),
             ETA_P = rnorm(n, 0, pop$om_p),
             SD = ifelse(runif(n) < pop$p_rem, -pop$rem_depth, rnorm(n, 0, pop$sd_drift)))
}

## simulate a population on one regimen; returns SALT by patient and week
aa_trial_sim <- function(reg, weeks = 36, idata = aa_pop(), param = list(),
                         obs_weeks = seq(0, weeks, by = 4), off_weeks = 0,
                         restart_reg = NULL) {
  mod <- if (length(param)) param(aa_model(), param) else aa_model()
  ev <- aa_events(reg, weeks)
  end <- (weeks + off_weeks) * 168
  ids <- idata$ID
  if (is.null(ev)) ev <- data.frame(time = 0, amt = 0, cmt = 1, evid = 1)
  d <- do.call(rbind, lapply(ids, function(i) cbind(ID = i, ev)))
  obs <- expand.grid(time = sort(unique(c(obs_weeks, weeks + off_weeks))) * 168, ID = ids)
  obs$amt <- 0; obs$cmt <- 1; obs$evid <- 0
  d <- rbind(d, obs[, c("ID", "time", "amt", "cmt", "evid")])
  d <- d[order(d$ID, d$time, -d$evid), ]
  out <- mrgsim(data_set(idata_set(mod, idata), d), obsonly = TRUE, end = -1, recsort = 3)
  o <- as.data.frame(out)
  o$week <- o$time / 168
  o <- merge(o, idata[, c("ID", "SALT0")], by = "ID")
  o
}

## responder summary at a week
aa_rates <- function(o, week) {
  s <- o[abs(o$week - week) < 1e-6, ]
  c(SALT20 = 100 * mean(s$SALT <= 20),
    SALT10 = 100 * mean(s$SALT <= 10),
    SALT50pct = 100 * mean(s$SALT <= 0.5 * s$SALT0),
    SALT30pct = 100 * mean(s$SALT <= 0.7 * s$SALT0),
    dSALT = mean(s$SALT - s$SALT0))
}

aa_trial <- function(reg, week = 36, idata = aa_pop(), param = list()) {
  aa_rates(aa_trial_sim(reg, weeks = week, idata = idata, param = param), week)
}

## ---------------------------------------------------------------------------
## randomised withdrawal (BRAVE-AA1): 52 wk on drug, responders to placebo
## ---------------------------------------------------------------------------
aa_withdrawal <- function(reg = "bari4", idata = aa_pop(), param = list(),
                          on_weeks = 52, off_weeks = 100, retreat_weeks = 52) {
  o <- aa_trial_sim(reg, weeks = on_weeks, idata = idata, param = param,
                    obs_weeks = c(seq(0, on_weeks, 4), on_weeks + c(4, 8, 12, 16, 24, 36, 52, 76, 100)),
                    off_weeks = off_weeks)
  s52 <- o[abs(o$week - on_weeks) < 1e-6, c("ID", "SALT")]
  resp <- s52$ID[s52$SALT <= 20]
  w <- merge(o[o$ID %in% resp & o$week > on_weeks, ], setNames(s52, c("ID", "S52")), by = "ID")
  w$lost <- w$SALT - w$S52 > 20
  first_loss <- tapply(ifelse(w$lost, w$week, Inf), w$ID, min)
  lost_by <- function(k) 100 * mean(first_loss <= on_weeks + k)
  ## continuous-treatment comparator to week 104
  oc <- aa_trial_sim(reg, weeks = on_weeks + 52, idata = idata[idata$ID %in% resp, ],
                     param = param, obs_weeks = c(on_weeks, on_weeks + 52))
  maint104 <- 100 * mean(oc$SALT[abs(oc$week - on_weeks - 52) < 1e-6] <= 20)
  ## retreatment of those who lost benefit: restart from the relapsed state
  rec <- NA
  lost_ids <- as.integer(names(first_loss)[is.finite(first_loss)])
  if (length(lost_ids) > 0 && retreat_weeks > 0) {
    tl <- first_loss[as.character(lost_ids)]
    mod <- if (length(param)) param(aa_model(), param) else aa_model()
    r <- AA_REGIMENS[[reg]]
    res <- sapply(seq_along(lost_ids), function(k) {
      i <- lost_ids[k]; t_off <- (tl[[k]] - on_weeks)
      d1 <- aa_events(reg, on_weeks)
      d2 <- aa_events(reg, retreat_weeks, start_h = (on_weeks + t_off) * 168)
      dd <- cbind(ID = i, rbind(d1, d2))
      end <- (on_weeks + t_off + retreat_weeks) * 168
      oo <- as.data.frame(mrgsim(data_set(idata_set(mod, idata[idata$ID == i, ]), dd),
                                 end = end, delta = 168 * 4, obsonly = TRUE))
      any(oo$SALT[oo$time > (on_weeks + t_off) * 168] <= 20)
    })
    rec <- 100 * mean(res)
  }
  c(n_resp = length(resp), lost_4wk = lost_by(4), lost_8wk = lost_by(8),
    lost_by_wk152 = lost_by(100), maintained_wk104_continuous = maint104,
    recaptured = rec)
}

## ---------------------------------------------------------------------------
## PK summary at steady state (typical patient)
## ---------------------------------------------------------------------------
aa_pk <- function() {
  f <- function(reg, col) {
    o <- aa_run(reg, weeks = 2, delta = 0.1)
    s <- o[o$time >= 13 * 24 & o$time < 14 * 24, ]
    tmax <- s$time[which.max(s[[col]])] - 13 * 24
    last <- o[o$time >= 13 * 24, ]
    ## terminal t1/2 from the last 24 h of the 2-week run after dosing stops
    c(Cmax = max(s[[col]]), Tmax = tmax, Cmin = min(s[[col]]),
      Cavg = mean(s[[col]]))
  }
  t_half <- function(reg, col, tt) {
    o <- aa_run(reg, weeks = 1, delta = 0.1, off_weeks = 1)
    y <- sapply(tt, function(x) o[[col]][which.min(abs(o$time - x))])
    log(2) * diff(tt) / log(y[1] / y[2])
  }
  list(baricitinib_4mg = c(f("bari4", "C_bari"), t_half = t_half("bari4", "C_bari", c(156, 168)),
                           AUC24 = 4000 / 17),
       ritlecitinib_50mg = c(f("ritl50", "C_ritl"), t_half = t_half("ritl50", "C_ritl", c(148, 152))),
       tofacitinib_5mg_bid = c(f("tofa5bid", "C_tofa"), t_half = t_half("tofa5bid", "C_tofa", c(160, 166))))
}

## ---------------------------------------------------------------------------
## structural check: untreated fixed point
## ---------------------------------------------------------------------------
aa_steady_check <- function(years = 3) {
  o <- aa_run("placebo", weeks = 0, off_weeks = years * 52, delta = 168,
              param = list(SALT0 = 85))
  v <- c("IFNG", "PS1", "IL15", "PS5", "CX10", "MHC", "TEFF", "TRM", "FD", "FR1", "FR2", "SALT")
  max(abs(unlist(lapply(v, function(x) o[[x]] / o[[x]][1] - 1))))
}

## ---------------------------------------------------------------------------
## calibration and held-out checks
## ---------------------------------------------------------------------------
aa_validate <- function(n = 400, verbose = TRUE) {
  pop <- aa_pop(n, seed = 2026)
  pop2 <- aa_pop(n, seed = 7)          # second trial population (BRAVE-AA2)
  r <- list()
  add <- function(check, model, low, high, role, source)
    r[[length(r) + 1]] <<- data.frame(check, model = round(model, 2), low, high, role, source,
                                      pass = model >= low & model <= high)
  add("Untreated fixed point: max relative drift over 3 y", aa_steady_check(), 0, 1e-6, "structural", "-")
  pk <- aa_pk()
  add("Baricitinib Tmax (h)", pk$baricitinib_4mg[["Tmax"]], 0.5, 1.6, "fitted", "Shi 2014 (<=1.5 h)")
  add("Ritlecitinib 50 mg t1/2 (h)", pk$ritlecitinib_50mg[["t_half"]], 0.9, 2.5, "fitted", "Bauman 2024 (CL 43.7 L/h, Vss 73.8 L)")
  add("Tofacitinib 5 mg bid t1/2 (h)", pk$tofacitinib_5mg_bid[["t_half"]], 2.5, 4.0, "fitted", "Ma 2018 (CL/F 26.7, V/F 125)")

  bp <- aa_trial("placebo", 36, pop); b2 <- aa_trial("bari2", 36, pop); b4 <- aa_trial("bari4", 36, pop)
  add("BRAVE-AA1 wk36 SALT<=20, placebo (%)", bp[["SALT20"]], 3.5, 9, "fitted", "King 2022 NEJM: 6.2")
  add("BRAVE-AA1 wk36 SALT<=20, baricitinib 2 mg (%)", b2[["SALT20"]], 18, 28, "fitted", "King 2022 NEJM: 22.8")
  add("BRAVE-AA1 wk36 SALT<=20, baricitinib 4 mg (%)", b4[["SALT20"]], 33, 44, "fitted", "King 2022 NEJM: 38.8")
  bp2 <- aa_trial("placebo", 36, pop2); b22 <- aa_trial("bari2", 36, pop2); b42 <- aa_trial("bari4", 36, pop2)
  add("BRAVE-AA2 wk36 SALT<=20, placebo (%)", bp2[["SALT20"]], 1, 8, "held out", "King 2022 NEJM: 3.3")
  add("BRAVE-AA2 wk36 SALT<=20, baricitinib 2 mg (%)", b22[["SALT20"]], 14, 27, "held out", "King 2022 NEJM: 19.4")
  add("BRAVE-AA2 wk36 SALT<=20, baricitinib 4 mg (%)", b42[["SALT20"]], 30, 44, "held out", "King 2022 NEJM: 35.9")

  rp <- aa_trial("placebo", 24, pop); r50 <- aa_trial("ritl50", 24, pop)
  add("ALLEGRO wk24 SALT<=20, ritlecitinib 50 mg (%)", r50[["SALT20"]], 18, 28, "fitted", "King 2023 Lancet: 23")
  r30 <- aa_trial("ritl30", 24, pop); r10 <- aa_trial("ritl10", 24, pop)
  l50 <- aa_trial("ritl200_50", 24, pop); l30 <- aa_trial("ritl200_30", 24, pop)
  add("ALLEGRO wk24 SALT<=20, placebo (%)", rp[["SALT20"]], 0, 5, "held out", "King 2023 Lancet: 2")
  add("ALLEGRO wk24 SALT<=20, ritlecitinib 30 mg (%)", r30[["SALT20"]], 9, 19, "held out", "King 2023 Lancet: 14")
  add("ALLEGRO wk24 SALT<=20, 200 mg load -> 50 mg (%)", l50[["SALT20"]], 25, 37, "held out", "King 2023 Lancet: 31")
  add("ALLEGRO wk24 SALT<=20, 200 mg load -> 30 mg (%)", l30[["SALT20"]], 16, 28, "held out", "King 2023 Lancet: 22")
  add("ALLEGRO phase 2a wk24 SALT30, 200 mg load -> 50 mg (%)", l50[["SALT30pct"]], 38, 62, "fitted (shape)", "King 2021 JAAD: 50 (90% CI 38-62)")
  add("ALLEGRO phase 2a wk24 SALT30, placebo (%)", rp[["SALT30pct"]], 0, 9, "held out", "King 2021 JAAD: 2 (90% CI 0-9)")
  add("ALLEGRO phase 2a wk24 dSALT vs placebo, 200->50 mg (points)", rp[["dSALT"]] - l50[["dSALT"]], 18.8, 43.5, "fitted (shape)",
      "King 2021 JAAD: 31.1 (95% CI 18.8-43.5)")
  t12 <- aa_trial("tofa5bid", 12, pop)
  add("Tofacitinib 5 mg bid, >=50% SALT improvement at 3 mo (%)", t12[["SALT50pct"]], 20, 44, "held out",
      "Kennedy Crispin 2016: 32 (n=66, open-label)")

  w <- aa_withdrawal("bari4", idata = pop)
  add("BRAVE-AA1 withdrawal: lost benefit by 4 wk off (%)", w[["lost_4wk"]], 0, 5, "fitted", "King 2024 JAMA Derm: 0")
  add("BRAVE-AA1 withdrawal: lost benefit by 8 wk off (%)", w[["lost_8wk"]], 3, 25, "fitted", "King 2024 JAMA Derm: 10-11")
  add("BRAVE-AA1 withdrawal: lost benefit by wk152 (%)", w[["lost_by_wk152"]], 65, 95, "fitted", "King 2024 JAMA Derm: 80")
  add("BRAVE 4 mg wk52 responders maintaining SALT<=20 at wk104 (%)", w[["maintained_wk104_continuous"]], 82, 100, "held out",
      "Senna 2024 JEADV: 90.7")
  add("BRAVE-AA1 retreatment: recaptured SALT<=20 (%)", w[["recaptured"]], 60, 100, "held out", "King 2024 JAMA Derm: 87.5 (4 mg)")

  ## relapse after a 3-month tofacitinib course (Kennedy Crispin 2016: 8.5 weeks)
  tr <- aa_trial_sim("tofa5bid", weeks = 12, idata = pop, obs_weeks = c(12, 12 + 1:26), off_weeks = 26)
  s12 <- tr[abs(tr$week - 12) < 1e-6, ]
  resp <- s12$ID[s12$SALT <= 0.5 * s12$SALT0]
  rr <- tr[tr$ID %in% resp & tr$week > 12, ]
  rr <- merge(rr, setNames(s12[, c("ID", "SALT")], c("ID", "S12")), by = "ID")
  tt <- tapply(ifelse(rr$SALT - rr$S12 > 10, rr$week - 12, Inf), rr$ID, min)
  add("Tofacitinib responders: median weeks to relapse off drug", median(tt), 4, 14, "held out",
      "Kennedy Crispin 2016: 8.5")
  out <- do.call(rbind, r)
  rownames(out) <- NULL
  attr(out, "rates") <- rbind(placebo36 = bp, bari2_36 = b2, bari4_36 = b4,
                              placebo24 = rp, ritl10 = r10, ritl30 = r30, ritl50 = r50,
                              ritl200_30 = l30, ritl200_50 = l50, tofa5bid_12 = t12)
  attr(out, "withdrawal") <- w
  attr(out, "pk") <- pk
  if (verbose) print(out[, c("check", "model", "low", "high", "role", "pass")])
  out
}

## ---------------------------------------------------------------------------
## main
## ---------------------------------------------------------------------------
main_aa <- function(dir = ".") {
  cat("Alopecia areata QSP v2\n")
  v <- aa_validate()
  write.csv(v, file.path(dir, "aa_calibration.csv"), row.names = FALSE)
  sink(file.path(dir, "aa_validation_output.txt"))
  cat("== Alopecia areata QSP v2 — validation output ==\n\n== PK (typical patient, steady state) ==\n")
  print(lapply(attr(v, "pk"), round, 2))
  cat("\n== Virtual-trial responder rates (n = 400, seed 2026) ==\n")
  print(round(attr(v, "rates"), 1))
  cat("\n== BRAVE-AA1 randomised withdrawal (4 mg) ==\n")
  print(round(attr(v, "withdrawal"), 1))
  cat("\n== Typical patient (SALT0 85), week 36 ==\n")
  tp <- do.call(rbind, lapply(c("placebo", "bari2", "bari4", "ritl50", "tofa5bid"), function(g) {
    o <- aa_run(g, weeks = 36, delta = 168)
    l <- o[nrow(o), ]
    data.frame(regimen = AA_REGIMENS[[g]]$label, SALT = round(l$SALT, 1), TEFF = round(l$TEFF, 3),
               CXCL10 = round(l$CX10, 3), MHC = round(l$MHC, 3), TRM = round(l$TRM, 3))
  }))
  print(tp)
  cat("\n== Calibration / held-out checks ==\n")
  print(v[, c("check", "model", "low", "high", "role", "pass")])
  cat(sprintf("\n%d/%d checks pass\n", sum(v$pass), nrow(v)))
  sink()
  cat(sprintf("%d/%d checks pass\n", sum(v$pass), nrow(v)))
  invisible(v)
}

if (sys.nframe() == 0) main_aa()
