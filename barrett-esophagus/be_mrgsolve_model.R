## ============================================================================
##  Barrett's Esophagus (BE) — QSP model, v2.0 (validated 2026-12-12)
## ============================================================================
##  Run:     Rscript be_mrgsolve_model.R          (all scenarios + validation)
##  Source:  source("be_mrgsolve_model.R")        (defines be_mod and helpers)
##
##  Time unit: DAYS.  Three layers in one ODE system:
##   (1) Drug PK/PD — esomeprazole (CYP2C19-dependent clearance, covalent
##       H+/K+-ATPase inactivation, pump resynthesis), vonoprazan (reversible
##       K+-competitive block via an effect compartment), aspirin (irreversible
##       mucosal COX acetylation). Intragastric pH>4 holding time follows from
##       the remaining acid output.
##   (2) Reflux physiology — oesophageal acid exposure time (AET, % of 24 h with
##       pH<4) and duodenogastro-oesophageal (bile) reflux both fall with gastric
##       acidity (Champion 1994: omeprazole lowers both), antireflux surgery
##       lowers both mechanically; injury -> mucosal inflammation -> PGE2
##       (COX-dependent); gastrin rises with acid suppression.
##   (3) Histology — a patient-level Markov chain in ODE form: probabilities of
##       NDBE, LGD, HGD, intramucosal cancer (IMC), invasive EAC and two
##       remission states after endoscopic eradication (early, stable). Forward
##       transitions scale with a mechanistic progression drive
##       D = floor + PHI * inflammation + PSI * PGE2, with patient covariates
##       (sex, age, smoking, segment length, frailty).
##
##  Long simulations: PK with daily dosing for 10 years is wasteful, so drug
##  effects are first computed from a 10-day explicit-dosing run of the same
##  model (be_regimen_effects(): day-9 to day-10 means), then passed to the
##  long run as parameters (PKMODE = 0). PKMODE = 1 uses the PK states directly.
##
##  Cumulative incidences ignore death from other causes.
##  Research / teaching use only; not for clinical decisions.
## ============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

be_code <- '
$PROB Barrett oesophagus QSP v2 (days)

$PARAM
// ---------------- mode / regimen-average inputs (PKMODE = 0) --------------
PKMODE = 1
XA1 = 1, XB1 = 1, CX1 = 1, SUP1 = 0   // regimen 1: mean ACIDF^(1+BETA), ACIDF^BETA, COX, suppression
XA2 = 1, XB2 = 1, CX2 = 1, SUP2 = 0   // regimen 2 (from TSW)
TSW = 1e9                              // day of regimen switch
SURG = 0, TSURG = 0                    // antireflux surgery flag, day
SURG_A = 0.85, SURG_B = 0.85           // fractional fall in acid / bile reflux after fundoplication (assumption)

// ---------------- patient ------------------------------------------------
AET0  = 12      // % time pH<4, off therapy (Champion 1994 BE: 13.8)
DGER0 = 30      // % time bile absorbance > 0.14, off therapy (Champion 1994 BE: 32.8)
LEN0  = 3       // cm, Prague M
SEXM  = 1       // 1 male
AGE0  = 60      // y
SMK   = 0       // 1 current/ever smoker
FRAIL = 1       // unexplained individual progression multiplier
P0L = 0, P0H = 0, P0C = 0              // initial probability of LGD, HGD, IMC

// ---------------- esomeprazole -----------------------------------------
E_KA = 24       // 1/d (1.0/h; tmax ~1.3 h)
E_F  = 0.89     // repeated-dose bioavailability (Andersson 2001)
E_V  = 16       // L
E_CL = 216      // L/d (9 L/h at steady state; t1/2 ~1.2 h)
CYP  = 1        // CYP2C19 clearance multiplier: UM 1.6, NM 1, IM 0.55, PM 0.2
E_KIN = 20.5    // L/mg/d, covalent inactivation of active pumps (fitted, Katz 2004 + Rohss 2002 day-1/day-5)
KMULT = 1       // individual PPI responsiveness
PUMP_KSYN = 0.308 // 1/d, pump resynthesis (t1/2 54 h)
FA0 = 0.7       // share of functional pumps that are active (PPI-accessible) at steady state (assumption)
KX = 2.86       // 1/d, recruitment of resting pumps into the active pool (fitted, Rohss 2002 day-1/day-5)

// ---------------- vonoprazan --------------------------------------------
V_KA = 33.6     // 1/d (tmax <= 2 h, Jenkins 2015)
V_V  = 1000     // L (apparent)
V_CL = 1920     // L/d (t1/2 ~8.7 h, Jenkins 2015)
V_KE0 = 3       // 1/d, slow canalicular equilibration (accumulates in the parietal cell)
V_IC50 = 1.95   // ng/mL in effect compartment (fitted, Jenkins 2015 40 mg 93.2 %)

// ---------------- aspirin ------------------------------------------------
A_KA = 72       // 1/d
A_F  = 0.68
A_V  = 10       // L
A_KE = 50       // 1/d (t1/2 ~20 min)
A_KAC = 4       // L/mg/d, mucosal COX acetylation: ~50 % at 325 mg, ~25 % at 81 mg (assumption)
COX_KREC = 1.0  // 1/d, epithelial COX resynthesis

// ---------------- gastric acid -> pH -------------------------------------
H0  = 0.12      // untreated fraction of 24 h with intragastric pH>4
NH  = 1.91      // steepness of acid-output -> pH>4 relation (fitted, Katz 2004)
BETA = 1.82     // bile (volume) reflux ~ gastric acidity^BETA (fitted, Champion 1994)

// ---------------- injury / inflammation ---------------------------------
AET_R = 12, DGER_R = 30   // reference untreated exposures (injury = 1)
WA = 0.65, WB = 0.35      // injury weights of acid and bile
K_AET = 3       // 1/d, daily averaging of exposure
K_INJ = 0.23    // 1/d (t1/2 3 d)
K_INF = 0.05    // 1/d (t1/2 14 d, oesophagitis healing over weeks)
PGC = 0.4       // constitutive (reflux-independent) share of mucosal PGE2
K_PGE = 2       // 1/d
G0 = 30         // pg/mL fasting gastrin
GMAX = 3, GH = 2  // gastrin rise at full suppression (assumption)
K_G = 0.1       // 1/d
KAPG = 0        // trophic gastrin effect on progression (hypothesis knob, default off)

// ---------------- progression drive -------------------------------------
PHI = 0.45      // reflux-inflammation share of the drive (fitted, PPI vs none)
PSI = 0.45      // PGE2 share of the drive (fitted, aspirin vs none)
OR_MALE = 2.16, OR_AGE = 1.03, OR_SMK = 1.47, OR_LEN = 1.25  // Krishnamoorthi 2018

// ---------------- histology transitions (per year, reference patient, D = 1)
R_NL = 0.010    // NDBE -> LGD (fixed; fitting drove it to 0)
R_LN = 0.25     // LGD -> NDBE (regression)
R_NH = 0.00412  // NDBE -> HGD (fitted, Hvid-Jensen + Anaparthy)
R_LH = 0.195    // LGD -> HGD (fitted, Duits 2015)
R_LC = 0.0406   // LGD -> IMC, fast progressors (fitted, SURF EAC 8.8 %)
R_HC = 0.149    // HGD -> IMC (fitted, Rastogi 2008)
R_CI = 0.5      // IMC -> invasive (assumption)

// ---------------- endoscopic therapy ------------------------------------
K_ABLD = 0.693  // 1/d, decay of one RFA session (one unit, t1/2 1 d)
KE_IM  = 0.332  // 1/d per unit: metaplasia -> remission (per-session clearance 1-exp(-KE_IM/K_ABLD))
KE_D   = 0.133  // 1/d per unit: dysplasia -> NDBE (clone destroyed, IM left)
HGD_RES = 0.66  // relative ablation sensitivity of HGD (fitted, AIM CE-D 81 % in HGD)
K_EMRD = 0.693, KE_EMR = 2.1  // EMR: one unit removes ~95 % of a visible lesion
K_STR  = 0.010  // 1/d per unit: stricture per session
R_RE1 = 0.217, R_MAT = 0.569, R_RE2 = 0.02   // per year: early-remission recurrence, maturation, late recurrence
RFL = 0.3, INF_TX = 0.03                  // recurrence ~ (RFL + inflammation)/(RFL + INF_TX)

$CMT E_GUT E_CENT PUMP PACT V_GUT V_CENT V_EFF A_GUT A_CENT COX HTR_AUC
AET DGER INJ INFL PGE2 GAS ABL EMR
SN SL SH SC SI CRE CRS CUM_HE CUM_EAC CUM_STR CUM_REC

$MAIN
F_E_GUT = E_F;
F_A_GUT = A_F;
PUMP_0 = 1; PACT_0 = FA0; COX_0 = 1;
AET_0 = AET0; DGER_0 = DGER0;
double inj00 = WA*AET0/AET_R + WB*DGER0/DGER_R;
INJ_0 = inj00; INFL_0 = inj00;
PGE2_0 = PGC + (1.0 - PGC)*inj00;
GAS_0 = G0;
SL_0 = P0L; SH_0 = P0H; SC_0 = P0C;
SN_0 = 1.0 - P0L - P0H - P0C;
double A50 = pow(H0/(1.0 - H0), 1.0/NH);

$ODE
// ---- 1. PK -------------------------------------------------------------
double Ce = E_CENT/E_V;                       // mg/L
dxdt_E_GUT  = -E_KA*E_GUT;
dxdt_E_CENT =  E_KA*E_GUT - E_CL*CYP/E_V*E_CENT;
double kill = E_KIN*KMULT*Ce*PACT;              // covalent inactivation of active pumps
dxdt_PACT   =  KX*(FA0*PUMP - PACT) - kill;
dxdt_PUMP   =  PUMP_KSYN*(1.0 - PUMP) - kill;

double Cv = 1000.0*V_CENT/V_V;                // ng/mL
dxdt_V_GUT  = -V_KA*V_GUT;
dxdt_V_CENT =  V_KA*V_GUT - V_CL/V_V*V_CENT;
dxdt_V_EFF  =  V_KE0*(Cv - V_EFF);
double vinh = V_EFF/(V_EFF + V_IC50);

double Ca = A_CENT/A_V;                       // mg/L
dxdt_A_GUT  = -A_KA*A_GUT;
dxdt_A_CENT =  A_KA*A_GUT - A_KE*A_CENT;
dxdt_COX    =  COX_KREC*(1.0 - COX) - A_KAC*Ca*COX;

// ---- 2. gastric acidity -------------------------------------------------
double Aout = PUMP*(1.0 - vinh);
if (Aout < 1e-9) Aout = 1e-9;
double htr  = 1.0/(1.0 + pow(Aout/A50, NH));
double acidf = (1.0 - htr)/(1.0 - H0);
dxdt_HTR_AUC = htr;

double xa = 1.0;
double xb = 1.0;
double cx = 1.0;
double sup = 0.0;
if (PKMODE > 0.5) {
  xa = pow(acidf, 1.0 + BETA); xb = pow(acidf, BETA); cx = COX; sup = 1.0 - acidf;
} else {
  double w = 1.0/(1.0 + exp(-(SOLVERTIME - TSW)/2.0));   // 2-day ramp
  xa  = (1-w)*XA1  + w*XA2;  xb = (1-w)*XB1 + w*XB2;
  cx  = (1-w)*CX1  + w*CX2;  sup = (1-w)*SUP1 + w*SUP2;
}
double ws = (SURG > 0.5) ? 1.0/(1.0 + exp(-(SOLVERTIME - TSURG)/2.0)) : 0.0;

// ---- 3. reflux, injury, inflammation -------------------------------------
dxdt_AET  = K_AET*(AET0 *xa*(1.0 - SURG_A*ws) - AET);
dxdt_DGER = K_AET*(DGER0*xb*(1.0 - SURG_B*ws) - DGER);
double inj_t = WA*AET/AET_R + WB*DGER/DGER_R;
dxdt_INJ  = K_INJ*(inj_t - INJ);
dxdt_INFL = K_INF*(INJ - INFL);
dxdt_PGE2 = K_PGE*((PGC + (1.0 - PGC)*INFL)*cx - PGE2);
dxdt_GAS  = K_G*(G0*(1.0 + GMAX*pow(sup, GH)) - GAS);

double D = (1.0 - PHI - PSI) + PHI*INFL + PSI*PGE2;
D = D*(1.0 + KAPG*(GAS/G0 - 1.0));
if (D < 0) D = 0;

// ---- 4. histology ---------------------------------------------------------
double age = AGE0 + SOLVERTIME/365.25;
double prm = FRAIL*pow(OR_MALE, SEXM - 1.0)*pow(OR_AGE, age - 60.0)*pow(OR_SMK, SMK);
double lf  = pow(OR_LEN, LEN0 - 3.0);
double y = 1.0/365.25;
double fNL = R_NL*y*D*prm*lf*SN;
double fNH = R_NH*y*D*prm*lf*SN;
double fLN = R_LN*y*SL;
double fLH = R_LH*y*D*prm*SL;
double fLC = R_LC*y*D*prm*SL;
double fHC = R_HC*y*D*SH;
double fCI = R_CI*y*SC;

dxdt_ABL = -K_ABLD*ABL;
dxdt_EMR = -K_EMRD*EMR;
double aN = KE_IM*ABL*SN;
double aL = KE_IM*ABL*SL;
double dL = KE_D*ABL*SL;
double aH = HGD_RES*KE_IM*ABL*SH;
double dH = HGD_RES*KE_D*ABL*SH;
double eH = KE_EMR*EMR*SH;
double eC = KE_EMR*EMR*SC;

double rrm = (RFL + INFL)/(RFL + INF_TX);
double fR1 = R_RE1*y*rrm*CRE;
double fM  = R_MAT*y*CRE;
double fR2 = R_RE2*y*rrm*CRS;

dxdt_SN  = -fNL - fNH + fLN - aN + dL + dH + eH + eC + fR1 + fR2;
dxdt_SL  =  fNL - fLN - fLH - fLC - aL - dL;
dxdt_SH  =  fNH + fLH - fHC - aH - dH - eH;
dxdt_SC  =  fLC + fHC - fCI - eC;
dxdt_SI  =  fCI;
dxdt_CRE =  aN + aL + aH - fR1 - fM;
dxdt_CRS =  fM - fR2;
dxdt_CUM_HE  = fNH + fLH + fLC;
dxdt_CUM_EAC = fLC + fHC;
dxdt_CUM_STR = K_STR*ABL*(1.0 - CUM_STR);
dxdt_CUM_REC = fR1 + fR2;

$TABLE
double Ce_t = E_CENT/E_V;
double Aout_t = PUMP*(1.0 - V_EFF/(V_EFF + V_IC50));
if (Aout_t < 1e-9) Aout_t = 1e-9;
capture ESO_ngmL = 1000.0*Ce_t;
capture VPZ_ngmL = 1000.0*V_CENT/V_V;
capture ASA_mgL  = A_CENT/A_V;
capture PUMPf    = PUMP;
capture HTRinst  = 1.0/(1.0 + pow(Aout_t/A50, NH));
capture COXinh   = 1.0 - COX;
capture GASTRIN  = GAS;
capture GASfold  = GAS/G0;
capture PGE2rel  = PGE2;
double Dt = ((1.0 - PHI - PSI) + PHI*INFL + PSI*PGE2)*(1.0 + KAPG*(GAS/G0 - 1.0));
capture DRIVE    = Dt;
capture P_NDBE = SN;
capture P_LGD  = SL;
capture P_HGD  = SH;
capture P_EAC  = SC + SI;
capture P_CEIM = CRE + CRS;
capture P_CED  = SN + CRE + CRS;
capture LEN_exp = LEN0*(SN + SL + SH + SC + SI);
capture SYMPT   = 10.0*AET/(AET + 6.0);
'

be_mod <- mcode_cache("be_v2", be_code, quiet = TRUE)

## ---------------------------------------------------------------------------
## Regimens (doses in mg into the gut compartments)
## ---------------------------------------------------------------------------
BE_REGIMENS <- list(
  "None"                   = list(),
  "Esomeprazole 20 mg QD"  = list(list(cmt = "E_GUT", amt = 20, ii = 1)),
  "Esomeprazole 40 mg QD"  = list(list(cmt = "E_GUT", amt = 40, ii = 1)),
  "Esomeprazole 20 mg BID" = list(list(cmt = "E_GUT", amt = 20, ii = 0.5)),
  "Esomeprazole 40 mg BID" = list(list(cmt = "E_GUT", amt = 40, ii = 0.5)),
  "Vonoprazan 20 mg QD"    = list(list(cmt = "V_GUT", amt = 20, ii = 1)),
  "Vonoprazan 40 mg QD"    = list(list(cmt = "V_GUT", amt = 40, ii = 1)),
  "Aspirin 81 mg QD"       = list(list(cmt = "A_GUT", amt = 81, ii = 1)),
  "Aspirin 300 mg QD"      = list(list(cmt = "A_GUT", amt = 300, ii = 1)),
  "Aspirin 325 mg QD"      = list(list(cmt = "A_GUT", amt = 325, ii = 1))
)
## combine regimens by name, e.g. be_reg("Esomeprazole 40 mg BID", "Aspirin 300 mg QD")
be_reg <- function(...) do.call(c, BE_REGIMENS[c(...)])

be_dose_ev <- function(reg, days, start = 0) {
  if (length(reg) == 0) return(NULL)
  evs <- lapply(reg, function(r) ev(cmt = r$cmt, amt = r$amt, ii = r$ii, time = start,
                                    addl = round(days / r$ii) - 1))
  Reduce(`+`, evs)
}

## Day-(D-1) to day-D means of the drug effects for each individual in `idata`
## (PKMODE = 1, explicit dosing). Returns XA, XB, CX, SUP and HTR per ID.
be_regimen_effects <- function(reg, idata = data.frame(ID = 1), days = 10, mod = be_mod) {
  if (length(reg) == 0)
    return(data.frame(ID = idata$ID, XA = 1, XB = 1, CX = 1, SUP = 0, HTR = NA_real_))
  p <- as.list(param(mod))
  e <- be_dose_ev(reg, days)
  out <- mod %>% param(PKMODE = 1) %>%
    mrgsim(events = e, idata = idata, end = days, delta = 1 / 288, obsonly = TRUE,
           Request = c("PUMP", "V_EFF", "COX", "HTRinst")) %>% as.data.frame()
  out <- out[out$time > days - 1, ]
  pars <- function(id, nm) if (nm %in% names(idata)) idata[[nm]][idata$ID == id] else p[[nm]]
  do.call(rbind, lapply(split(out, out$ID), function(d) {
    id <- d$ID[1]
    beta <- pars(id, "BETA"); H0 <- pars(id, "H0")
    acidf <- (1 - d$HTRinst) / (1 - H0)
    data.frame(ID = id, XA = mean(acidf^(1 + beta)), XB = mean(acidf^beta),
               CX = mean(d$COX), SUP = mean(1 - acidf), HTR = mean(d$HTRinst))
  }))
}

## Long simulation. reg1 from day 0; optional reg2 from tsw. `abl` = days of
## RFA sessions, `emr` = days of EMR. idata may carry patient parameters.
be_sim <- function(reg1 = list(), reg2 = NULL, tsw = 1e9, years = 10, idata = data.frame(ID = 1),
                   abl = numeric(0), emr = numeric(0), par = list(), delta = 7, mod = be_mod) {
  m <- if (length(par)) param(mod, par) else mod
  e1 <- be_regimen_effects(reg1, idata, mod = m)
  idd <- merge(idata, transmute(e1, ID, XA1 = XA, XB1 = XB, CX1 = CX, SUP1 = SUP), by = "ID")
  if (!is.null(reg2)) {
    e2 <- be_regimen_effects(reg2, idata, mod = m)
    idd <- merge(idd, transmute(e2, ID, XA2 = XA, XB2 = XB, CX2 = CX, SUP2 = SUP), by = "ID")
  } else {
    idd <- mutate(idd, XA2 = XA1, XB2 = XB1, CX2 = CX1, SUP2 = SUP1)
  }
  evl <- list()
  if (length(abl)) evl <- c(evl, lapply(abl, function(t) ev(cmt = "ABL", amt = 1, time = t)))
  if (length(emr)) evl <- c(evl, lapply(emr, function(t) ev(cmt = "EMR", amt = 1, time = t)))
  end <- years * 365.25
  tg <- sort(unique(c(seq(0, end, by = delta), end)))
  s <- m %>% param(PKMODE = 0, TSW = tsw)
  out <- if (length(evl)) {
    e <- Reduce(`+`, evl)
    mrgsim(s, events = e, idata = idd, tgrid = tg, obsonly = TRUE)
  } else mrgsim(s, idata = idd, tgrid = tg)
  as.data.frame(out)
}

## ---------------------------------------------------------------------------
## Virtual population
## ---------------------------------------------------------------------------
be_population <- function(n = 300, seed = 1, male = 0.75, age = 62, len_med = 3,
                          smk = 0.5, p0l = 0, p0h = 0) {
  set.seed(seed)
  sdF <- 0.8
  ## Patients enrolled BECAUSE they have LGD are a size-biased sample of the
  ## frailty distribution (prevalence of LGD is proportional to FRAIL): the
  ## log-mean shifts by +sdF^2 (mean exp(sdF^2) = 1.9).
  muF <- if (p0l > 0) sdF^2 / 2 else -sdF^2 / 2
  cyp <- sample(c(1.6, 1, 0.55, 0.2), n, replace = TRUE, prob = c(0.30, 0.40, 0.27, 0.03))
  data.frame(
    ID    = seq_len(n),
    SEXM  = rbinom(n, 1, male),
    AGE0  = pmin(pmax(rnorm(n, age, 10), 30), 85),
    SMK   = rbinom(n, 1, smk),
    LEN0  = pmin(pmax(exp(rnorm(n, log(len_med), 0.6)), 1), 15),
    AET0  = exp(rnorm(n, log(12), 0.5)),
    DGER0 = exp(rnorm(n, log(30), 0.5)),
    FRAIL = exp(rnorm(n, muF, sdF)),
    CYP   = cyp,
    KMULT = exp(rnorm(n, 0, 0.3)),
    P0L = p0l, P0H = p0h
  )
}

## population mean of selected outputs at given times
be_pop_mean <- function(sim, vars, times) {
  sim %>% filter(time %in% times) %>% group_by(time) %>%
    summarise(across(all_of(vars), mean), .groups = "drop")
}

## ---------------------------------------------------------------------------
## Scenarios (reference patient: male 60 y, NDBE 3 cm unless stated)
## ---------------------------------------------------------------------------
BE_RFA4 <- c(0, 60, 120, 270)          # AIM-style course: 0, 2, 4, 9 months
BE_SCENARIOS <- list(
  "1. NDBE, no acid suppression" = list(reg1 = list()),
  "2. NDBE, esomeprazole 20 mg QD (AspECT low)" = list(reg1 = be_reg("Esomeprazole 20 mg QD")),
  "3. NDBE, esomeprazole 40 mg BID (AspECT high)" = list(reg1 = be_reg("Esomeprazole 40 mg BID")),
  "4. NDBE, esomeprazole 20 mg QD + aspirin 300 mg" = list(reg1 = be_reg("Esomeprazole 20 mg QD", "Aspirin 300 mg QD")),
  "5. NDBE, esomeprazole 40 mg BID + aspirin 300 mg" = list(reg1 = be_reg("Esomeprazole 40 mg BID", "Aspirin 300 mg QD")),
  "6. NDBE, vonoprazan 20 mg QD" = list(reg1 = be_reg("Vonoprazan 20 mg QD")),
  "7. NDBE, fundoplication at year 1 (PPI stopped)" = list(reg1 = be_reg("Esomeprazole 40 mg QD"), reg2 = list(), tsw = 365, par = list(SURG = 1, TSURG = 365)),
  "8. Confirmed LGD, surveillance on PPI 40 mg BID" = list(reg1 = be_reg("Esomeprazole 40 mg BID"), par = list(P0L = 1, LEN0 = 4)),
  "9. Confirmed LGD, RFA x4 on PPI 40 mg BID" = list(reg1 = be_reg("Esomeprazole 40 mg BID"), par = list(P0L = 1, LEN0 = 4), abl = BE_RFA4),
  "10. HGD/IMC lesion, EMR then RFA x3 on PPI 40 mg BID" = list(reg1 = be_reg("Esomeprazole 40 mg BID"), par = list(P0H = 0.6, P0C = 0.4, LEN0 = 5), emr = 0, abl = c(60, 120, 270)),
  "11. HGD, surveillance on PPI 40 mg BID" = list(reg1 = be_reg("Esomeprazole 40 mg BID"), par = list(P0H = 1, LEN0 = 5))
)

be_run_scenario <- function(sc, years = 10, delta = 7) {
  be_sim(reg1 = sc$reg1, reg2 = sc$reg2, tsw = if (is.null(sc$tsw)) 1e9 else sc$tsw,
         years = years, abl = if (is.null(sc$abl)) numeric(0) else sc$abl,
         emr = if (is.null(sc$emr)) numeric(0) else sc$emr,
         par = if (is.null(sc$par)) list() else sc$par, delta = delta)
}

be_scenarios <- function(years = 10, delta = 7) {
  do.call(rbind, lapply(names(BE_SCENARIOS), function(nm)
    cbind(scenario = nm, be_run_scenario(BE_SCENARIOS[[nm]], years, delta))))
}

## ---------------------------------------------------------------------------
## Validation: every check has a source, an accepted band and a type
##   structural / fitted / held-out / revised / PK / falsifier
## ---------------------------------------------------------------------------
be_validate <- function(n = 300, verbose = TRUE) {
  res <- list()
  add <- function(id, type, what, model, lo, hi, source) {
    res[[length(res) + 1]] <<- data.frame(id = id, type = type, check = what,
      model = signif(model, 4), lo = lo, hi = hi, pass = is.finite(model) && model >= lo && model <= hi,
      source = source)
  }
  yr <- 365.25
  ## ---- PK / pH ---------------------------------------------------------
  pkrun <- function(reg, days, p = list()) {
    be_mod %>% param(c(list(PKMODE = 1), p)) %>%
      mrgsim_e(be_dose_ev(reg, days), end = days, delta = 1/288, obsonly = TRUE) %>% as.data.frame()
  }
  htr_day <- function(o, d) mean(o$HTRinst[o$time > d - 1 & o$time <= d])
  o40 <- pkrun(be_reg("Esomeprazole 40 mg QD"), 5)
  o20b <- pkrun(be_reg("Esomeprazole 20 mg BID"), 5)
  o40b <- pkrun(be_reg("Esomeprazole 40 mg BID"), 5)
  o20 <- pkrun(be_reg("Esomeprazole 20 mg QD"), 5)
  add("PK1", "fitted", "Esomeprazole 40 mg QD, day-5 pH>4 holding (%)", 100 * htr_day(o40, 5), 54, 65, "Katz 2004 (59.2 %)")
  add("PK2", "fitted", "Esomeprazole 20 mg BID, day-5 pH>4 (%)", 100 * htr_day(o20b, 5), 67, 79, "Katz 2004 (73.0 %)")
  add("PK3", "fitted", "Esomeprazole 40 mg BID, day-5 pH>4 (%)", 100 * htr_day(o40b, 5), 74.5, 85.7, "Katz 2004 (80.1 %, CI 74.5-85.7)")
  add("PK4", "held-out", "Esomeprazole 40 mg QD, day-1 pH>4 (%)", 100 * htr_day(o40, 1), 38, 56, "Rohss 2002 (48.6 %)")
  add("PK5", "held-out", "Esomeprazole 40 mg QD, day-5 pH>4 in GERD (%)", 100 * htr_day(o40, 5), 55, 75, "Rohss 2002 (68.4 %)")
  add("PK6", "held-out", "Esomeprazole 40 mg BID in long-segment BE, pH>4 (%)", 100 * htr_day(o40b, 5), 74, 88, "Spechler 2006 (81.4 %)")
  add("PK7", "held-out", "Esomeprazole 20 mg QD < 40 mg QD (difference, % points)", 100 * (htr_day(o40, 5) - htr_day(o20, 5)), 3, 20, "Kagami 2016 / Katz 2004 dose order")
  d5 <- o40[o40$time > 4 & o40$time <= 5, ]
  tmax <- (d5$time[which.max(d5$ESO_ngmL)] - 4) * 24
  add("PK8", "PK", "Esomeprazole 40 mg tmax (h)", tmax, 1, 2.5, "Andersson 2001")
  c3 <- o40$ESO_ngmL[which.min(abs(o40$time - (4 + 4/24)))]; c5 <- o40$ESO_ngmL[which.min(abs(o40$time - (4 + 6/24)))]
  add("PK9", "PK", "Esomeprazole terminal t1/2, 4-6 h post-dose (h)", 2 * log(2) / log(c3 / c5), 0.9, 2, "Andersson 2001 (~1.3 h)")
  ov40 <- pkrun(be_reg("Vonoprazan 40 mg QD"), 7)
  ov20 <- pkrun(be_reg("Vonoprazan 20 mg QD"), 7)
  add("PK10", "fitted", "Vonoprazan 40 mg QD, day-7 pH>4 (%)", 100 * htr_day(ov40, 7), 88, 97, "Jenkins 2015 UK (93.2 %)")
  add("PK11", "held-out", "Vonoprazan 20 mg QD, day-7 pH>4 (%)", 100 * htr_day(ov20, 7), 80, 97, "Kagami 2016 (95 %, Japanese)")
  dv <- ov20[ov20$time > 6 & ov20$time <= 7, ]
  add("PK12", "PK", "Vonoprazan tmax (h)", (dv$time[which.max(dv$VPZ_ngmL)] - 6) * 24, 0.5, 2.5, "Jenkins 2015 (<= 2 h)")
  tail_v <- be_mod %>% param(PKMODE = 1) %>% mrgsim_e(ev(cmt = "V_GUT", amt = 20), end = 2, delta = 1/288) %>% as.data.frame()
  i1 <- which.min(abs(tail_v$time - 0.5)); i2 <- which.min(abs(tail_v$time - 1.0))
  add("PK13", "PK", "Vonoprazan terminal t1/2 (h)", 12 * log(2) / log(tail_v$VPZ_ngmL[i1] / tail_v$VPZ_ngmL[i2]), 6, 10, "Jenkins 2015 (up to 9 h)")
  add("PK14", "held-out", "Vonoprazan 20 mg QD > esomeprazole 40 mg QD (pH>4 % points)", 100 * (htr_day(ov20, 7) - htr_day(o40, 5)), 5, 40, "Kagami 2016")
  pm <- pkrun(be_reg("Esomeprazole 20 mg QD"), 7, list(CYP = 0.2))
  um <- pkrun(be_reg("Esomeprazole 20 mg QD"), 7, list(CYP = 1.6))
  add("PK15", "held-out", "CYP2C19 PM minus UM, esomeprazole 20 mg QD pH>4 (% points)", 100 * (htr_day(pm, 7) - htr_day(um, 7)), 10, 50, "Kagami 2016; Klotz 2006")

  ## ---- reflux exposure --------------------------------------------------
  eb <- be_regimen_effects(be_reg("Esomeprazole 20 mg BID"))
  add("RF1", "fitted", "PPI BID: bile reflux on/off ratio", eb$XB, 0.08, 0.22, "Champion 1994 (32.8 -> 4.7 %, 0.14)")
  add("RF2", "held-out", "PPI BID: oesophageal acid exposure on/off ratio", eb$XA, 0.01, 0.12, "Champion 1994 (13.8 -> 0.8 %, 0.06)")
  pop <- be_population(n, seed = 11, male = 0.8, len_med = 5, smk = 0.5)
  pop$AET0 <- exp(rnorm(n, log(14), 0.9))     # long-segment BE, wide reflux spread
  ef <- be_regimen_effects(be_reg("Esomeprazole 40 mg BID"), pop)
  aet_on <- pop$AET0 * ef$XA[match(pop$ID, ef$ID)]
  add("RF3", "held-out", "Long-segment BE on 40 mg BID: mean oesophageal AET (%)", mean(aet_on), 0.3, 5, "Spechler 2006 (< 5 %)")
  add("RF4", "held-out", "Long-segment BE on 40 mg BID: AET > 5 % (% of patients)", 100 * mean(aet_on > 5), 8, 30, "Spechler 2006 (23 %)")

  ## ---- natural history -------------------------------------------------
  bg <- be_reg("Esomeprazole 40 mg QD")       # background care in surveillance cohorts
  ndbe <- be_population(n, seed = 1, male = 0.67, len_med = 3, smk = 0.5)
  s <- be_sim(bg, idata = ndbe, years = 6, delta = 365.25 / 4)
  m <- be_pop_mean(s, c("CUM_EAC", "CUM_HE"), c(yr, 6 * yr) %>% round(4))
  m <- s %>% group_by(time) %>% summarise(e = mean(CUM_EAC), h = mean(CUM_HE)) %>% as.data.frame()
  at <- function(df, col, t) df[[col]][which.min(abs(df$time - t))]
  eac_rate <- (at(m, "e", 6 * yr) - at(m, "e", yr)) / 5
  add("NH1", "fitted", "NDBE on standard PPI: EAC incidence years 2-6 (per 1000 PY)", 1000 * eac_rate, 0.7, 1.5, "Hvid-Jensen 2011 (1.0)")
  ndbe2 <- be_population(n, seed = 2, male = 0.88, len_med = 3, smk = 0.5)
  ndbe2$LEN0 <- pmin(pmax(exp(rnorm(n, log(2.6), 0.75)), 1), 15)   # mean ~3.6 cm
  s2 <- be_sim(bg, idata = ndbe2, years = 6, delta = 365.25 / 4)
  m2 <- s2 %>% group_by(time) %>% summarise(e = mean(CUM_EAC), h = mean(CUM_HE)) %>% as.data.frame()
  add("NH2", "fitted", "NDBE (88 % male, mean 3.6 cm): HGD/EAC years 2-6 (%/y)", 100 * (at(m2, "h", 6 * yr) - at(m2, "h", yr)) / 5, 0.5, 0.85, "Anaparthy 2013 (0.67 %/y)")
  add("NH3", "held-out", "NDBE: EAC incidence years 2-6 (%/y)", 100 * (at(m2, "e", 6 * yr) - at(m2, "e", yr)) / 5, 0.09, 0.38, "Desai 2012 (0.33 %/y; 0.19 % SSBE)")
  ss <- ndbe2; ss$LEN0 <- pmin(ss$LEN0, 2.9)
  sl <- ndbe2; sl$LEN0 <- pmax(sl$LEN0, 3)
  rs <- be_sim(bg, idata = ss, years = 6, delta = 365.25) %>% group_by(time) %>% summarise(h = mean(CUM_HE)) %>% as.data.frame()
  rl <- be_sim(bg, idata = sl, years = 6, delta = 365.25) %>% group_by(time) %>% summarise(h = mean(CUM_HE)) %>% as.data.frame()
  add("NH4", "held-out", "Short (<3 cm) vs long segment: HGD/EAC risk ratio", at(rs, "h", 6 * yr) / at(rl, "h", 6 * yr), 0.2, 0.7, "Desai 2012 (0.19/0.33); Anaparthy 2013")

  lgd <- be_population(n, seed = 3, male = 0.76, len_med = 4, smk = 0.5, p0l = 1)
  sL <- be_sim(be_reg("Esomeprazole 40 mg BID"), idata = lgd, years = 3.25, delta = 365.25 / 12)
  mL <- sL %>% group_by(time) %>% summarise(h = mean(CUM_HE), e = mean(CUM_EAC), l = mean(P_LGD),
                                            ced = mean(P_CED)) %>% as.data.frame()
  add("NH5", "fitted", "Confirmed LGD: HGD/EAC over 3.25 y (% per patient-year)", 100 * at(mL, "h", 3.25 * yr) / 3.25, 7, 11.5, "Duits 2015 (9.1 %/PY)")
  add("NH6", "held-out", "SURF control: HGD/EAC at 3 y (%)", 100 * at(mL, "h", 3 * yr), 17, 36, "Phoa 2014 (26.5 %)")
  add("NH7", "fitted", "SURF control: EAC at 3 y (%)", 100 * at(mL, "e", 3 * yr), 4, 14, "Phoa 2014 (8.8 %)")
  add("NH8", "held-out", "SURF control: no dysplasia at 3 y (%)", 100 * at(mL, "ced", 3 * yr), 15, 45, "Phoa 2014 (27.9 %)")
  hgd <- be_population(n, seed = 4, male = 0.8, len_med = 5, smk = 0.5, p0h = 1)
  sH <- be_sim(bg, idata = hgd, years = 5, delta = 365.25 / 12)
  mH <- sH %>% group_by(time) %>% summarise(e = mean(CUM_EAC)) %>% as.data.frame()
  add("NH9", "fitted", "HGD under surveillance: EAC incidence over 5 y (% per PY, person-time)",
      100 * at(mH, "e", 5 * yr) / mean(sapply(seq(0, 5, by = 1/12), function(t) 1 - at(mH, "e", t * yr))) / 5, 5, 8.2, "Rastogi 2008 (6.58/100 PY)")

  ## ---- AIM dysplasia (mixed LGD/HGD, all on esomeprazole 40 mg BID) -------
  aimL <- be_population(n, seed = 5, male = 0.85, len_med = 4, p0l = 1)
  aimH <- be_population(n, seed = 6, male = 0.85, len_med = 4, p0h = 1)
  bid <- be_reg("Esomeprazole 40 mg BID")
  shamL <- be_sim(bid, idata = aimL, years = 1, delta = 30); shamH <- be_sim(bid, idata = aimH, years = 1, delta = 30)
  rfaL <- be_sim(bid, idata = aimL, years = 1, delta = 30, abl = BE_RFA4); rfaH <- be_sim(bid, idata = aimH, years = 1, delta = 30, abl = BE_RFA4)
  last <- function(s, v) mean(s[[v]][s$time == max(s$time)])
  add("AIM1", "fitted", "AIM: CE-D at 12 mo, LGD on RFA (%)", 100 * last(rfaL, "P_CED"), 85, 96, "Shaheen 2009 (90.5 %)")
  add("AIM2", "fitted", "AIM: CE-D at 12 mo, HGD on RFA (%)", 100 * last(rfaH, "P_CED"), 72, 90, "Shaheen 2009 (81.0 %)")
  add("AIM3", "fitted", "AIM: CE-IM at 12 mo, RFA (%)", 100 * (last(rfaL, "P_CEIM") + last(rfaH, "P_CEIM")) / 2, 70, 85, "Shaheen 2009 (77.4 %)")
  add("AIM4", "held-out", "AIM sham: CE-D at 12 mo, LGD (%)", 100 * last(shamL, "P_CED"), 12, 35, "Shaheen 2009 (22.7 %)")
  add("AIM5", "held-out", "AIM sham: progression at 12 mo, mixed LGD/HGD (%)",
      100 * (last(shamL, "CUM_HE") + last(shamH, "CUM_EAC")) / 2, 8, 26, "Shaheen 2009 (16.3 %)")
  add("AIM6", "held-out", "AIM sham: cancer at 12 mo, mixed (%)", 100 * (last(shamL, "CUM_EAC") + last(shamH, "CUM_EAC")) / 2, 3, 16, "Shaheen 2009 (9.3 %)")
  add("AIM7", "held-out", "AIM RFA: progression at 12 mo, mixed (%)",
      100 * (last(rfaL, "CUM_HE") + last(rfaH, "CUM_EAC")) / 2, 0.5, 8, "Shaheen 2009 (3.6 %)")
  add("AIM8", "held-out", "AIM RFA: stricture (%)", 100 * last(rfaL, "CUM_STR"), 3, 10, "Shaheen 2009 (6.0 %)")
  add("AE1", "fitted", "Stricture after a 4-session course (%)", 100 * last(rfaL, "CUM_STR"), 4.2, 7.4, "Qumseya 2016 (5.6 %)")

  ## ---- SURF ablation arm --------------------------------------------------
  surf <- be_sim(bid, idata = lgd, years = 3, delta = 30, abl = BE_RFA4)
  add("SURF1", "held-out", "SURF RFA: HGD/EAC at 3 y (%)", 100 * last(surf, "CUM_HE"), 0, 5, "Phoa 2014 (1.5 %)")
  add("SURF2", "held-out", "SURF RFA: CE-D at 3 y (%)", 100 * last(surf, "P_CED"), 85, 99, "Phoa 2014 (92.6 %)")
  add("SURF3", "held-out", "SURF RFA: CE-IM at 3 y (%)", 100 * last(surf, "P_CEIM"), 65, 92, "Phoa 2014 (88.2 %)")
  add("SURF4", "held-out", "SURF RFA: stricture (%)", 100 * last(surf, "CUM_STR"), 3, 14, "Phoa 2014 (11.8 %)")

  ## ---- recurrence after CE-IM (patients in remission at 12 months) -------
  rec <- be_sim(bid, idata = aimL, years = 4, delta = 365.25 / 12, abl = BE_RFA4)
  rr <- rec %>% group_by(time) %>% summarise(rem = mean(P_CEIM), rec = mean(CUM_REC)) %>% as.data.frame()
  ir <- function(y1) {   # recurrences in year y1 per patient-year in remission
    (at(rr, "rec", (y1 + 1) * yr) - at(rr, "rec", y1 * yr)) /
      mean(sapply(seq(y1, y1 + 1, by = 1/12), function(t) at(rr, "rem", t * yr)))
  }
  add("REC1", "fitted", "IM recurrence, 1st year after CE-IM (%/PY)", 100 * ir(1), 8, 17, "Sawas 2018 (12 %)")
  add("REC2", "fitted", "IM recurrence, 2nd year (%/PY)", 100 * ir(2), 4, 11, "Sawas 2018 (7 %)")
  add("REC3", "held-out", "IM recurrence, 3rd year (%/PY)", 100 * ir(3), 1, 7, "Sawas 2018 (3 %)")

  ## ---- chemoprevention ------------------------------------------------------
  pop9 <- be_population(n, seed = 7, male = 0.84, len_med = 4.5, smk = 0.5)
  run9 <- function(reg, par = list(), reg2 = NULL, tsw = 1e9) {
    s <- be_sim(reg, reg2 = reg2, tsw = tsw, idata = pop9, years = 9, delta = 365.25 / 2, par = par)
    mean(s$CUM_HE[s$time == max(s$time)])
  }
  none <- run9(list()); lo <- run9(be_reg("Esomeprazole 20 mg QD")); hi <- run9(be_reg("Esomeprazole 40 mg BID"))
  std <- run9(be_reg("Esomeprazole 40 mg QD"))
  loA <- run9(be_reg("Esomeprazole 20 mg QD", "Aspirin 300 mg QD")); hiA <- run9(be_reg("Esomeprazole 40 mg BID", "Aspirin 300 mg QD"))
  stdA <- run9(be_reg("Esomeprazole 40 mg QD", "Aspirin 300 mg QD"))
  add("CP1", "fitted", "PPI (40 mg QD) vs none: 9-y HGD/EAC risk ratio", std / none, 0.35, 0.6, "Singh 2014 OR 0.29; Krishnamoorthi 2018 OR 0.55")
  add("CP2", "fitted", "Aspirin 300 mg on PPI vs PPI alone: 9-y HGD/EAC risk ratio", stdA / std, 0.55, 0.75, "Zhang 2014 RR 0.63")
  add("CP3", "held-out", "AspECT: high vs low-dose PPI, HGD/EAC risk ratio", hi / lo, 0.55, 0.9, "Jankowski 2018 (composite event ratio 0.80, TR 1.27)")
  add("CP4", "held-out", "AspECT: aspirin vs none (on either PPI), HGD/EAC risk ratio", (loA + hiA) / (lo + hi), 0.55, 0.9, "Jankowski 2018 (composite event ratio 0.83, TR 1.24)")
  add("CP5", "held-out", "AspECT: high PPI + aspirin vs low PPI alone, HGD/EAC risk ratio", hiA / lo, 0.3, 0.75, "Jankowski 2018 (TR 1.59)")
  add("CP6", "held-out", "AspECT: 9-y HGD/EAC risk in the low-dose PPI arm (%)", 100 * lo, 1.5, 8, "Jankowski 2018 (313 composite events incl. deaths in 2557: < 12 %)")
  surgpar <- list(SURG = 1, TSURG = 0)
  surg <- run9(list(), par = surgpar)
  add("CP7", "held-out", "Antireflux surgery vs PPI 40 mg QD in BE: risk ratio", surg / std, 0.2, 1.08, "Maret-Ouda 2016 IRR 0.46 (0.20-1.08)")
  ## Falk 2012: change in tissue PGE2 after 28 days on esomeprazole 40 mg BID +/- aspirin
  fpop <- be_population(n, seed = 8, len_med = 4)
  pge <- function(reg) { s <- be_sim(be_reg("Esomeprazole 40 mg QD"), reg2 = reg, tsw = 180, idata = fpop, years = 208/365.25, delta = 1)
    b <- mean(s$PGE2rel[s$time == 180]); a <- mean(s$PGE2rel[s$time == 208]); b - a }
  dA <- pge(be_reg("Esomeprazole 40 mg BID")); dB <- pge(be_reg("Esomeprazole 40 mg BID", "Aspirin 81 mg QD"))
  dC <- pge(be_reg("Esomeprazole 40 mg BID", "Aspirin 325 mg QD"))
  add("PG1", "held-out", "Falk 2012: PGE2 fall, aspirin 325 vs placebo arm (ratio of falls)", dC / dA, 1.5, 6, "Falk 2012 (174.9/67.6 = 2.6)")
  add("PG2", "held-out", "Falk 2012: PGE2 fall, aspirin 81 vs placebo arm (ratio of falls)", dB / dA, 1.1, 4, "Falk 2012 (123.9/67.6 = 1.8)")
  add("PG3", "held-out", "Falk 2012: esomeprazole alone lowers PGE2 (fall > 0)", dA, 1e-4, 1, "Falk 2012 (arm A -67.6 pg/mL)")

  ## ---- structural and falsifiers --------------------------------------------
  base <- be_sim(list(), years = 10, delta = 365.25)
  drift <- max(abs(base$INFL - base$INFL[1]), abs(base$AET - base$AET[1]), abs(base$PGE2 - base$PGE2[1]))
  add("S1", "structural", "Untreated physiology is a steady state (max drift over 10 y)", drift, 0, 1e-6, "-")
  tot <- with(base, SN + SL + SH + SC + SI + CRE + CRS)
  add("S2", "structural", "Histology probabilities sum to 1 (max error)", max(abs(tot - 1)), 0, 1e-6, "-")
  sc10 <- be_run_scenario(BE_SCENARIOS[["10. HGD/IMC lesion, EMR then RFA x3 on PPI 40 mg BID"]], years = 3)
  tot2 <- with(sc10, SN + SL + SH + SC + SI + CRE + CRS)
  add("S3", "structural", "Mass balance with EMR + RFA (max error)", max(abs(tot2 - 1)), 0, 1e-6, "-")
  add("S4", "structural", "Every scenario finite", as.numeric(all(is.finite(as.matrix(be_scenarios(10, 30)[, -1])))), 1, 1, "-")
  add("F1", "falsifier", "Aspirin does not change acid exposure (AET ratio)",
      be_regimen_effects(be_reg("Aspirin 300 mg QD"))$XA, 0.999, 1.001, "pharmacology")
  hgdpop <- be_population(100, seed = 9, p0h = 1)
  hp <- be_sim(be_reg("Esomeprazole 40 mg BID"), idata = hgdpop, years = 1, delta = 365.25)
  add("F2", "falsifier", "High-dose PPI cannot clear HGD (P[HGD or worse] at 1 y)", mean(1 - hp$P_CED[hp$time == max(hp$time)]), 0.85, 1, "AIM sham 19 % CE-D in HGD")
  r_noppi <- be_sim(list(), idata = aimL, years = 3, delta = 30, abl = BE_RFA4)
  add("F3", "falsifier", "Ablation without acid suppression: more recurrence (ratio vs PPI BID at 3 y)",
      last(r_noppi, "CUM_REC") / last(rec[rec$time <= 3 * yr + 1, ], "CUM_REC"), 1.5, 10, "Krishnan 2012")
  add("F4", "falsifier", "Gastrin rises with acid suppression (40 mg BID, fold)",
      { s <- be_sim(be_reg("Esomeprazole 40 mg BID"), years = 1, delta = 30); max(s$GASfold) }, 1.5, 4, "Klotz 2006; Jenkins 2015")
  add("F5", "falsifier", "PPI dose order: none > 20 QD > 40 QD > 40 BID (1 = holds)",
      as.numeric(none > lo && lo > std && std > hi), 1, 1, "AspECT; Singh 2014")

  out <- do.call(rbind, res)
  if (verbose) {
    print(out[, c("id", "type", "check", "model", "lo", "hi", "pass")], row.names = FALSE, right = FALSE)
    cat(sprintf("\n%d/%d checks pass\n", sum(out$pass), nrow(out)))
  }
  out
}

## ---------------------------------------------------------------------------
if (sys.nframe() == 0) {
  t0 <- Sys.time()
  sc <- be_scenarios(10, 30)
  summ <- sc %>% group_by(scenario) %>% filter(time == max(time)) %>%
    transmute(years = round(time / 365.25, 1), AET_pct = round(AET, 2), bile_pct = round(DGER, 2),
              inflammation = round(INFL, 3), PGE2_rel = round(PGE2rel, 3), gastrin_fold = round(GASfold, 2),
              drive = round(DRIVE, 3), HGD_EAC_10y_pct = round(100 * CUM_HE, 2), EAC_10y_pct = round(100 * CUM_EAC, 2),
              CE_IM_pct = round(100 * P_CEIM, 1), stricture_pct = round(100 * CUM_STR, 1)) %>% as.data.frame()
  print(summ, row.names = FALSE)
  write.csv(summ, "be_scenarios.csv", row.names = FALSE)
  v <- be_validate(300)
  write.csv(v, "be_calibration.csv", row.names = FALSE)
  cat(sprintf("run time %.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
