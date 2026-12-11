################################################################################
##  Allergic Rhinitis (AR) — QSP model, v2 (validated 2026-12-11)
##  mrgsolve ODE model, time unit = HOURS
##
##  From R:      source("ar_mrgsolve_model.R"); o <- ar_run("fp")
##  From shell:  Rscript ar_mrgsolve_model.R   (runs main_ar(): scenarios,
##               trial calibration checks, writes ar_calibration.csv)
##
##  v1 -> v2 (see ar_validation_report.md).  v1 did not parse ($INIT written
##  as "name = value : text" under @annotated) or compile (capture lines in
##  $TABLE that also listed compartments).  Patched to run, it had no steady
##  state (blood eosinophils 300 -> 0.4 /uL, free IgE 50 -> 80 with no allergen
##  or drug), fluticasone was a constant infusion that ignored the dose,
##  montelukast had t1/2 9 min (CL 45 L/h: the label value is 45 mL/min),
##  omalizumab CL 0.14 mL/h, the allergen was one pulse on day 28, so every arm
##  ended week 12 at the same TNSS, and fluticasone, montelukast and
##  omalizumab had no effect on TNSS at all.
##
##  v2 structure (23 ODE states):
##    PK   cetirizine (2), montelukast (2), intranasal fluticasone (1)
##         + GR genomic effect (1), omalizumab SC + central (2)
##    IgE  free IgE, omalizumab:IgE complex, mast-cell FceRI-bound IgE (3)
##    Nose allergen load, granule pool, histamine, cysteinyl-LT (4)
##    Th2  nasal type-2 cytokine index (IL-4/IL-13), IL-5 (2)
##    Eos  marrow precursor, blood, nasal tissue (3)
##    Prim mucosal mast-cell number (priming) (1)
##    Trial placebo/expectation response (1), daily-score accumulators (2)
##  The off-season state (no allergen, no drug) is an exact fixed point by
##  construction: every turnover equation is written as k * (target - X)
##  with target = 1 (or the baseline value) when allergen and drug are 0.
##
##  Calibration (fitted, see ar_validate()):
##    * cetirizine, montelukast, omalizumab PK to published Cmax/Tmax/t1/2
##    * placebo-adjusted TNSS in 2-week seasonal-AR trials: cetirizine,
##      fluticasone propionate 200 ug, montelukast 10 mg (Wilson 2004
##      meta-analysis ordering), omalizumab 300 mg (Casale 2001 JAMA)
##  Held out (not fitted): AH + INCS ~ INCS alone (Ratner 1998), symptom
##  profile of each class, INCS onset, FceRI down-regulation (MacGlashan
##  1997), total IgE rise on omalizumab, in-season blood eosinophilia.
################################################################################

suppressPackageStartupMessages(library(mrgsolve))

AR_CODE <- '
$PROB Allergic rhinitis QSP v2 (hours)

$PARAM @annotated
// ---- patient / season ----
WT       : 70     : body weight (kg)
IGE0     : 1.89   : baseline free IgE (nM; 150 IU/mL x 2.4 ng/IU / 190 kDa)
EB0      : 250    : off-season blood eosinophils (cells/uL)
POLLEN   : 1      : pollen exposure scale (1 = typical peak season day)
TRIAL    : 0      : 1 = patient enrolled in a blinded trial (placebo response)
T_RAND   : 0      : time of randomisation (h)

// ---- cetirizine (Simons 1993 / label) ----
KA_CET   : 3.0    : absorption rate (1/h)
CL_CET   : 2.7    : CL/F (L/h; Lefebvre 1988 AUC 3721 ng.h/mL)
V_CET    : 35     : V/F (L; 1-compartment compromise, t1/2 9 h)
FU_CET   : 0.07   : unbound fraction in plasma
KI_CET   : 6.3    : H1 Ki (nM, Gillard 2002)
MW_CET   : 388.9  : molar mass (g/mol)

// ---- montelukast (Cheng 1996 / Zhao 1997) ----
KA_MLK   : 0.9    : absorption rate (1/h)
LAG_MLK  : 1.0    : absorption lag (h)
CL_MLK   : 4.1    : CL/F (L/h; Cheng 1996 AUC 2441 ng.h/mL)
V_MLK    : 17     : V/F (L)
KI_MLK   : 8          : apparent CysLT1 Kb on total plasma conc (ng/mL; fitted)

// ---- intranasal fluticasone propionate ----
K_FP     : 0.10   : mucosal loss of FP (1/h; mucociliary + absorption)
EC50_FP  : 40         : mucosal FP amount for half-maximal GR activation (ug)
K_GR     : 0.10   : GR genomic effect turnover (1/h)
IMX_TH2  : 0.30     : max GR suppression of nasal Th2 cytokines
IMX_MC   : 0.95     : max GR suppression of mucosal mast-cell recruitment
IMX_EOS  : 1.0       : GR-induced increase of tissue eosinophil apoptosis (fold-1)

// ---- omalizumab (Hayashi 2007 binding model, 1:1 approximation) ----
KA_OMA   : 0.0188 : SC absorption (1/h; 0.45 /d)
FBIO_OMA : 0.62   : SC bioavailability
V_OMA    : 5.9    : volume, drug, IgE and complex (L; Hayashi 2007)
KEL_OMA  : 0.00124: free omalizumab elimination (1/h; CL 7.32 mL/h, t1/2 23 d)
KEL_IGE  : 0.0120 : free IgE elimination (1/h; CL 71 mL/h, t1/2 2.4 d)
KEL_CPX  : 0.00224: complex elimination (1/h; CL 7.32 + 5.86 mL/h)
KD_OMA   : 1.07   : omalizumab:IgE KD (nM)
KON_OMA  : 0.5    : association rate (1/nM/h)
MW_OMA   : 149    : omalizumab molar mass (kDa)
K_FCE    : 0.0029 : mast-cell FceRI-IgE turnover (1/h; t1/2 ~ 10 d)

// ---- mast cell / mediators ----
K_AG     : 1.5    : nasal allergen clearance (1/h; mucociliary)
EC50_AG  : 0.015    : allergen x armed-IgE for half-maximal crosslinking
H_AG     : 1.0    : Hill coefficient of crosslinking
K_DG     : 0.12   : maximal fractional degranulation (1/h)
K_RF     : 0.02     : granule refilling (1/h; t1/2 ~ 23 h)
K_HIS    : 3.0    : nasal histamine removal (1/h)
K_LT     : 1.0    : nasal CysLT removal (1/h)
LT_MC    : 1.0    : CysLT made per unit mast-cell release
LT_EOS   : 0.05   : CysLT made per unit tissue eosinophil index

// ---- type-2 inflammation ----
K_TH2    : 0.03   : nasal Th2 cytokine turnover (1/h)
A_TH2    : 3.0    : max allergen-driven Th2 increase (fold-1)
K_IL5    : 0.03   : IL-5 turnover (1/h)
K_EM     : 0.0139 : marrow eosinophil maturation (1/h; ~3 d)
G_EM     : 0.6    : IL-5 sensitivity of eosinopoiesis
K_EB     : 0.04   : blood eosinophil loss other than to the nose (1/h)
K_MIG    : 0.002  : blood -> nasal migration at baseline (1/h)
K_EN     : 0.012  : nasal eosinophil turnover (1/h; t1/2 ~ 2.4 d)
G_ENS    : 0.5    : IL-5 survival exponent for tissue eosinophils
K_MCN    : 0.0144 : mucosal mast-cell number turnover (1/h; t1/2 ~ 2 d)
A_MCN    : 0.8    : mucosal mast-cell increase per unit Th2 rise
G_NHR    : 0.60     : nasal hyper-responsiveness exponent on tissue eosinophils

// ---- symptoms (each item 0-3) ----
EC50_H   : 5.0       : histamine for half-maximal H1 response
EC50_L   : 1.5    : CysLT for half-maximal CysLT1 response
EI50     : 2.0    : excess tissue eosinophils for half-maximal late-phase response
W_SNZ    : 16        : sneezing drive
W_ITC    : 14        : itching drive
W_RHN    : 15        : rhinorrhoea drive
W_CNG    : 10        : congestion drive
FH_SNZ   : 0.6    : H1 share of sneezing/itch drive (rest: PGD2, kinins, neuropeptides)
FH_RHN   : 0.45   : H1 share of rhinorrhoea drive
FL_RHN   : 0.15   : CysLT1 share of rhinorrhoea drive
FH_CNG   : 0.15   : H1 share of congestion drive
FL_CNG   : 0.30   : CysLT1 share of congestion drive
FI_CNG   : 0.35   : late-phase (eosinophilic) share of congestion drive
N_SYM    : 0         : Hill exponent of symptom perception (threshold)
PMAX     : 0.30     : maximal placebo (expectation) response, fraction of score
K_PL     : 0.0096 : placebo response onset (1/h; t1/2 ~ 3 d)

$CMT @annotated
CET_GUT  : cetirizine gut (mg)
CET_C    : cetirizine central (mg)
MLK_GUT  : montelukast gut (mg)
MLK_C    : montelukast central (mg)
FP_N     : fluticasone propionate on nasal mucosa (ug)
GRE      : FP glucocorticoid-receptor genomic effect (0-1)
OMA_SC   : omalizumab SC depot (mg)
OMA      : free omalizumab (nM)
IGE      : free IgE (nM)
CPX      : omalizumab:IgE complex (nM)
FCE      : mast-cell FceRI-bound IgE (rel. to baseline)
AG       : nasal allergen load (AU)
GRAN     : mast-cell granule content (fraction)
HIS      : nasal histamine (rel.)
LT       : nasal cysteinyl leukotrienes (rel.)
TH2      : nasal Th2 cytokines IL-4/IL-13 (rel.)
IL5      : IL-5 (rel.)
EOSM     : marrow eosinophil output (rel.)
EOSB     : blood eosinophils (cells/uL)
EOSN     : nasal tissue eosinophils (rel.)
MCN      : mucosal mast-cell number (rel.; priming)
PLA      : placebo/expectation response (fraction)
AUC_TNSS : time integral of TNSS (score x h)

$GLOBAL
// item score 0-3 from a symptom drive d: N_SYM <= 0 -> 3 tanh(d/3) (near-linear,
// soft cap); N_SYM > 0 -> Hill sigmoid 3 d^n / (1 + d^n)
static double item(double d, double n) {
  if (n <= 0) return 3.0 * tanh(d / 3.0);   // near-linear drive -> score, soft cap at 3
  double x = pow(d, n); return 3.0 * x / (1.0 + x);
}

$MAIN
F_OMA_SC = FBIO_OMA;
ALAG_MLK_GUT = LAG_MLK;
IGE_0  = IGE0;
EOSB_0 = EB0;
GRAN_0 = 1;  FCE_0 = 1;  TH2_0 = 1;  IL5_0 = 1;  EOSM_0 = 1;  EOSN_0 = 1;  MCN_0 = 1;
LT_0   = LT_EOS;   // eosinophil tone: LT = LT_EOS at EOSN = 1
double KSYN_IGE = KEL_IGE * IGE0;
double KOFF_OMA = KD_OMA * KON_OMA;
double CONV_OMA = 1000.0 / MW_OMA;   // mg/L -> nM

$ODE
// ---- PK ----
dxdt_CET_GUT = -KA_CET * CET_GUT;
dxdt_CET_C   =  KA_CET * CET_GUT - CL_CET / V_CET * CET_C;
dxdt_MLK_GUT = -KA_MLK * MLK_GUT;
dxdt_MLK_C   =  KA_MLK * MLK_GUT - CL_MLK / V_MLK * MLK_C;
dxdt_FP_N    = -K_FP * FP_N;
double occ_fp = FP_N / (FP_N + EC50_FP);
dxdt_GRE     =  K_GR * (occ_fp - GRE);

double cet_ng  = CET_C / V_CET * 1000.0;                 // ng/mL total
double cet_fnM = cet_ng * FU_CET / MW_CET * 1000.0;      // nM unbound
double mlk_ng  = MLK_C / V_MLK * 1000.0;                 // ng/mL total

// ---- omalizumab / IgE (concentrations in nM) ----
double bind = KON_OMA * OMA * IGE - KOFF_OMA * CPX;
dxdt_OMA_SC = -KA_OMA * OMA_SC;
dxdt_OMA    =  KA_OMA * OMA_SC * CONV_OMA / V_OMA - KEL_OMA * OMA - bind;
dxdt_IGE    =  KSYN_IGE - KEL_IGE * IGE - bind;
dxdt_CPX    =  bind - KEL_CPX * CPX;
dxdt_FCE    =  K_FCE * (IGE / IGE0 - FCE);

// ---- allergen and mast cell ----
dxdt_AG = -K_AG * AG;                                     // input = daytime infusion events
double xag  = AG * FCE / EC50_AG;
double Sx   = pow(xag, H_AG) / (1.0 + pow(xag, H_AG));
double rel  = K_DG * Sx * GRAN * MCN;                     // release per hour (rel. units)
dxdt_GRAN = K_RF * (1.0 - GRAN) - K_DG * Sx * GRAN;
dxdt_HIS  = K_HIS * rel / K_DG - K_HIS * HIS;             // HIS = rel/K_DG in quasi-steady state
dxdt_LT   = K_LT * (LT_MC * rel / K_DG + LT_EOS * EOSN) - K_LT * LT;

// ---- type-2 inflammation ----
double gr_th2 = 1.0 - IMX_TH2 * GRE;
dxdt_TH2  = K_TH2 * ((1.0 + A_TH2 * Sx) * gr_th2 - TH2);
dxdt_IL5  = K_IL5 * (TH2 - IL5);
dxdt_EOSM = K_EM * (pow(IL5, G_EM) - EOSM);
dxdt_EOSB = (K_EB + K_MIG) * EB0 * EOSM - K_EB * EOSB - K_MIG * TH2 * EOSB;
dxdt_EOSN = K_EN * (TH2 * EOSB / EB0 - EOSN * (1.0 + IMX_EOS * GRE) / pow(IL5, G_ENS));
dxdt_MCN  = K_MCN * ((1.0 + A_MCN * (TH2 - 1.0)) * (1.0 - IMX_MC * GRE) - MCN);

// ---- placebo response ----
double on_trial = (TRIAL > 0.5 && SOLVERTIME >= T_RAND) ? 1.0 : 0.0;
dxdt_PLA = K_PL * (PMAX * on_trial - PLA);

// ---- symptoms ----
double AH  = HIS / (HIS + EC50_H * (1.0 + cet_fnM / KI_CET));
double AP  = HIS / (HIS + EC50_H);   // co-released non-H1 mast-cell mediators (PGD2, kinins, tryptase-PAR2, neuropeptides)
double AL  = LT  / (LT  + EC50_L * (1.0 + mlk_ng / KI_MLK));
double exE = EOSN > 1.0 ? EOSN - 1.0 : 0.0;
double AI  = exE / (exE + EI50);
double NHR = pow(EOSN, G_NHR);
double snz = item(W_SNZ * (FH_SNZ * AH + (1.0 - FH_SNZ) * AP) * NHR, N_SYM);
double itc = item(W_ITC * (FH_SNZ * AH + (1.0 - FH_SNZ) * AP) * NHR, N_SYM);
double rhn = item(W_RHN * (FH_RHN * AH + FL_RHN * AL + (1.0 - FH_RHN - FL_RHN) * AP) * NHR, N_SYM);
double cng = item(W_CNG * (FH_CNG * AH + FL_CNG * AL + FI_CNG * AI + (1.0 - FH_CNG - FL_CNG - FI_CNG) * AP), N_SYM);
double tnss = (snz + itc + rhn + cng) * (1.0 - PLA);
dxdt_AUC_TNSS = tnss;

$TABLE
double CET   = CET_C / V_CET * 1000.0;
double MLK   = MLK_C / V_MLK * 1000.0;
double OMA_UG = OMA / CONV_OMA + CPX / CONV_OMA;          // total omalizumab, ug/mL (1:1)
double FREE_IGE_IU = IGE  / 0.0126;                        // IU/mL
double TOT_IGE_IU  = (IGE + CPX) / 0.0126;
double cfn = CET * FU_CET / MW_CET * 1000.0;               // unbound nM
double H1_OCC  = 100.0 * cfn / (cfn + KI_CET);
double LT1_OCC = 100.0 * MLK / (MLK + KI_MLK);
double xag2 = AG * FCE / EC50_AG;
double SX   = pow(xag2, H_AG) / (1.0 + pow(xag2, H_AG));
double ah  = HIS / (HIS + EC50_H * (1.0 + cfn / KI_CET));
double ap  = HIS / (HIS + EC50_H);
double al  = LT  / (LT  + EC50_L * (1.0 + MLK / KI_MLK));
double exe = EOSN > 1.0 ? EOSN - 1.0 : 0.0;
double ai  = exe / (exe + EI50);
double nhr = pow(EOSN, G_NHR);
double SNEEZE = item(W_SNZ * (FH_SNZ * ah + (1.0 - FH_SNZ) * ap) * nhr, N_SYM) * (1.0 - PLA);
double ITCH   = item(W_ITC * (FH_SNZ * ah + (1.0 - FH_SNZ) * ap) * nhr, N_SYM) * (1.0 - PLA);
double RHINO  = item(W_RHN * (FH_RHN * ah + FL_RHN * al + (1.0 - FH_RHN - FL_RHN) * ap) * nhr, N_SYM) * (1.0 - PLA);
double CONGEST= item(W_CNG * (FH_CNG * ah + FL_CNG * al + FI_CNG * ai + (1.0 - FH_CNG - FL_CNG - FI_CNG) * ap), N_SYM) * (1.0 - PLA);
double TNSS = SNEEZE + ITCH + RHINO + CONGEST;
double GR_PCT = 100.0 * GRE;
double FCE_PCT = 100.0 * FCE;

$CAPTURE CET MLK OMA_UG FREE_IGE_IU TOT_IGE_IU H1_OCC LT1_OCC GR_PCT FCE_PCT SX
         SNEEZE ITCH RHINO CONGEST TNSS
'

## ---------------------------------------------------------------------------
## model handle
## ---------------------------------------------------------------------------
.ar_env <- new.env()
ar_model <- function() {
  if (is.null(.ar_env$mod)) .ar_env$mod <- mcode("ar_v2", AR_CODE, quiet = TRUE)
  .ar_env$mod
}

## ---------------------------------------------------------------------------
## dosing helpers (time in hours; day 0 = start of pollen season)
## ---------------------------------------------------------------------------
H <- 24
rep_ev <- function(amt, cmt, ii, from_d, to_d, clock = 8, rate = 0) {
  n <- floor((to_d - from_d) * H / ii)
  if (n < 1) return(NULL)
  ev(amt = amt, cmt = cmt, time = from_d * H + clock, ii = ii, addl = n - 1, rate = rate)
}
## daytime pollen exposure 07:00-19:00, POLLEN AU/h scale (amt = 12 h x scale)
pollen_ev <- function(from_d = 0, to_d = 42, scale = 1) {
  if (scale <= 0) return(NULL)
  rep_ev(12 * scale, "AG", 24, from_d, to_d, clock = 7, rate = scale)
}
bind_ev <- function(...) {
  l <- Filter(Negate(is.null), list(...))
  if (!length(l)) return(NULL)
  d <- do.call(rbind, lapply(l, function(x) as.data.frame(x)[, c("time", "cmt", "amt", "ii", "addl", "rate", "evid")]))
  as.ev(d[order(d$time), ])
}

## drug regimens: from/to in days
drug_ev <- function(drugs, from_d, to_d, oma_from_d = from_d) {
  bind_ev(
    if ("cet" %in% drugs) rep_ev(10,  "CET_GUT", 24, from_d, to_d),
    if ("fp"  %in% drugs) rep_ev(200, "FP_N",    24, from_d, to_d),   # 2 x 50 ug per nostril
    if ("mlk" %in% drugs) rep_ev(10,  "MLK_GUT", 24, from_d, to_d, clock = 20),
    if ("oma" %in% drugs) rep_ev(300, "OMA_SC",  28 * 24, oma_from_d, to_d)
  )
}

AR_SCENARIOS <- list(
  untreated = list(label = "Untreated season (no trial)",       drugs = character(), trial = 0),
  placebo   = list(label = "Placebo (trial)",                   drugs = character()),
  cet       = list(label = "Cetirizine 10 mg qd",               drugs = "cet"),
  fp        = list(label = "Fluticasone propionate 200 ug qd",  drugs = "fp"),
  mlk       = list(label = "Montelukast 10 mg qd",              drugs = "mlk"),
  cet_mlk   = list(label = "Cetirizine + montelukast",          drugs = c("cet", "mlk")),
  cet_fp    = list(label = "Cetirizine + fluticasone",          drugs = c("cet", "fp")),
  triple    = list(label = "Cetirizine + fluticasone + montelukast", drugs = c("cet", "fp", "mlk")),
  oma       = list(label = "Omalizumab 300 mg q4w (from 4 wk pre-season)", drugs = "oma", rand_d = -28),
  placebo_pre = list(label = "Placebo randomised 4 wk pre-season", drugs = character(), rand_d = -28)
)

## A seasonal-AR trial: pollen season from day 0 to day `season_d`;
## randomisation on day `rand_d` (default 14: patients qualify on in-season
## symptoms during a 1-week run-in, days 7-14);
## drug from randomisation to the end of the season.  The omalizumab arm and
## its own placebo arm are randomised 4 weeks before the season (Casale 2001).
ar_run <- function(name = "placebo", drugs = NULL, season_d = 56, rand_d = NULL,
                   pollen = 1, pre_d = 35, post_d = 14, delta = 0.5,
                   param = list(), mod = ar_model(), trial = NULL, oma_start_d = NULL) {
  sc <- AR_SCENARIOS[[name]]
  if (is.null(drugs)) drugs <- if (is.null(sc)) character() else sc$drugs
  if (is.null(trial)) trial <- if (!is.null(sc$trial)) sc$trial else 1
  if (is.null(rand_d)) rand_d <- if (!is.null(sc$rand_d)) sc$rand_d else 14
  if (is.null(oma_start_d)) oma_start_d <- rand_d
  ## shift so that the simulation starts pre_d days before the season
  sh <- pre_d
  e <- bind_ev(pollen_ev(sh, sh + season_d, pollen),
               drug_ev(drugs, sh + rand_d, sh + season_d, oma_from_d = sh + oma_start_d))
  m <- param(mod, c(list(TRIAL = trial, T_RAND = (sh + rand_d) * H, POLLEN = pollen), param))
  end <- (sh + season_d + post_d) * H
  o <- if (is.null(e)) mrgsim_df(m, end = end, delta = delta)
       else mrgsim_df(m, events = e, end = end, delta = delta, obsonly = TRUE)
  o$day <- o$time / H - sh
  o$scenario <- name
  o
}

## daily mean TNSS (reflective 24-h average) from the AUC accumulator
daily_tnss <- function(o) {
  d <- floor(min(o$day)):(floor(max(o$day)) - 1)
  a <- sapply(d, function(k) approx(o$day, o$AUC_TNSS, k)$y)
  b <- sapply(d + 1, function(k) approx(o$day, o$AUC_TNSS, k)$y)
  data.frame(day = d, TNSS = (b - a) / H)
}
## mean daily TNSS over a window of study days [from, to)
mean_tnss <- function(o, from, to) {
  a <- approx(o$day, o$AUC_TNSS, from)$y; b <- approx(o$day, o$AUC_TNSS, to)$y
  (b - a) / ((to - from) * H)
}
## mean of any output over a window
win_mean <- function(o, v, from, to) mean(o[[v]][o$day >= from & o$day < to])
at <- function(o, d, v) o[[v]][which.min(abs(o$day - d))]

## ---------------------------------------------------------------------------
## steady-state check: off-season, no drug -> every state stays at its init
## ---------------------------------------------------------------------------
ar_steady_check <- function(mod = ar_model()) {
  o <- mrgsim_df(mod, end = 24 * 365, delta = 24)
  st <- setdiff(names(init(mod)), c("AUC_TNSS"))
  drift <- sapply(st, function(s) max(abs(o[[s]] - o[[s]][1])) / max(1e-12, abs(o[[s]][1]) + 1e-12))
  list(max_rel_drift = max(drift), worst = names(which.max(drift)), tnss = o$TNSS[1])
}

## ---------------------------------------------------------------------------
## PK checks
## ---------------------------------------------------------------------------
ar_pk <- function(mod = ar_model()) {
  pk1 <- function(cmt, out, amt = 10, days = 1) {
    o <- mrgsim_df(mod, events = ev(amt = amt, cmt = cmt), end = days * 24, delta = 0.05)
    c(Cmax = max(o[[out]]), Tmax = o$time[which.max(o[[out]])],
      C24 = o[[out]][which.min(abs(o$time - 24))])
  }
  p <- as.list(param(mod))
  oma <- mrgsim_df(mod, events = ev(amt = 300, cmt = "OMA_SC"), end = 24 * 84, delta = 6)
  list(
    cetirizine = c(pk1("CET_GUT", "CET"), t12 = log(2) * p$V_CET / p$CL_CET),
    montelukast = c(pk1("MLK_GUT", "MLK"), t12 = log(2) * p$V_MLK / p$CL_MLK),
    omalizumab = c(Cmax_ug_mL = max(oma$OMA_UG), Tmax_d = oma$time[which.max(oma$OMA_UG)] / 24,
                   free_IgE_nadir_pct = 100 * min(oma$FREE_IGE_IU) / oma$FREE_IGE_IU[1],
                   total_IgE_fold_d28 = oma$TOT_IGE_IU[oma$time == 24 * 28] / oma$TOT_IGE_IU[1])
  )
}

## ---------------------------------------------------------------------------
## Trial checks.  Run-in = season days 7-14; TNSS window = 2 weeks after
## randomisation (days 14-28); omalizumab = whole 8-week season.
## ---------------------------------------------------------------------------
ar_trials <- function(mod = ar_model()) {
  nm <- names(AR_SCENARIOS)
  runs <- lapply(nm, function(n) ar_run(n, mod = mod)); names(runs) <- nm
  base <- sapply(runs, function(o) mean_tnss(o, 7, 14))
  wk12 <- sapply(runs, function(o) mean_tnss(o, 14, 28))
  oma6 <- sapply(runs, function(o) mean_tnss(o, 0, 56))
  data.frame(scenario = nm, label = sapply(AR_SCENARIOS, `[[`, "label"),
             TNSS_prerand = round(base, 2), TNSS_wk1_2 = round(wk12, 2),
             diff_vs_placebo = round(wk12 - wk12[["placebo"]], 2),
             TNSS_season = round(oma6, 2),
             rel_vs_placebo_season = round(100 * (oma6 / ifelse(nm %in% c("oma", "placebo_pre"), oma6[["placebo_pre"]], oma6[["placebo"]]) - 1), 1),
             row.names = NULL)
}

## component effects (mean item score over days 14-28) for the symptom-profile check
ar_components <- function(mod = ar_model()) {
  arms <- c("placebo", "cet", "fp", "mlk")
  do.call(rbind, lapply(arms, function(n) {
    o <- ar_run(n, mod = mod)
    data.frame(arm = n, sneeze = win_mean(o, "SNEEZE", 14, 28), itch = win_mean(o, "ITCH", 14, 28),
               rhino = win_mean(o, "RHINO", 14, 28), congestion = win_mean(o, "CONGEST", 14, 28))
  }))
}

## onset: daily TNSS difference vs placebo on the first 7 treatment days
ar_onset <- function(mod = ar_model()) {
  pl <- daily_tnss(ar_run("placebo", mod = mod))
  sapply(c("cet", "fp", "mlk"), function(n) {
    d <- daily_tnss(ar_run(n, mod = mod))
    round(d$TNSS[d$day %in% 14:20] - pl$TNSS[pl$day %in% 14:20], 2)
  })
}

## ---------------------------------------------------------------------------
## validation table
## ---------------------------------------------------------------------------
ar_validate <- function(mod = ar_model()) {
  pk <- ar_pk(mod); tr <- ar_trials(mod); cp <- ar_components(mod); st <- ar_steady_check(mod)
  un <- ar_run("untreated", mod = mod)
  oma <- ar_run("oma", mod = mod)
  onset <- as.data.frame(ar_onset(mod))
  ce <- ar_run("cet", mod = mod)
  h1_24 <- at(ce, 27 + 8 / 24, "H1_OCC")    # 24 h after the day-26 08:00 dose
  g <- function(n, v) tr[tr$scenario == n, v]
  pl <- g("placebo", "TNSS_wk1_2")
  cc <- function(a, v) cp[cp$arm == a, v] - cp[cp$arm == "placebo", v]
  rows <- list(
    c("Off-season fixed point: max relative drift over 1 y", st$max_rel_drift, 0, 1e-8, "structural", "-"),
    c("Cetirizine 10 mg Cmax (ng/mL)", pk$cetirizine["Cmax"], 250, 380, "fitted", "Lefebvre 1988 (337)"),
    c("Cetirizine Tmax (h)", pk$cetirizine["Tmax"], 0.7, 1.6, "fitted", "Lefebvre 1988 (1.1)"),
    c("Cetirizine t1/2 (h)", pk$cetirizine["t12"], 7.5, 11, "fitted", "Lefebvre 1988; Horsmans 1993"),
    c("Cetirizine unbound H1 occupancy 24 h post-dose (%)", h1_24, 45, 75, "held out", "Purohit 2001 wheal inhibition ~60 % at 24 h"),
    c("Montelukast 10 mg Cmax (ng/mL)", pk$montelukast["Cmax"], 300, 450, "fitted", "Cheng 1996 (385)"),
    c("Montelukast Tmax (h)", pk$montelukast["Tmax"], 2.5, 4.5, "fitted", "Cheng 1996 (3.7)"),
    c("Montelukast t1/2 (h)", pk$montelukast["t12"], 2.7, 5.5, "fitted", "Cheng 1996; Zhao 1997"),
    c("Omalizumab 300 mg SC Tmax (d)", pk$omalizumab["Tmax_d"], 6, 9, "fitted", "label"),
    c("Omalizumab free IgE nadir (% of baseline)", pk$omalizumab["free_IgE_nadir_pct"], 0, 5, "held out", "MacGlashan 1997 (~1 %); Casale 2001"),
    c("Omalizumab total IgE at day 28 (fold)", pk$omalizumab["total_IgE_fold_d28"], 2, 6, "held out", "Hayashi 2007; Lowe 2009 (complex accumulation)"),
    c("Untreated peak-season TNSS, days 14-56 (0-12)", mean_tnss(un, 14, 56), 7.5, 10, "fitted", "SAR trial entry"),
    c("Placebo arm: TNSS change from run-in, wk 1-2 (%)", 100 * (pl / g("placebo", "TNSS_prerand") - 1), -25, -10, "fitted", "Carr 2012 (~-17 %); Philip 2002 (~-12 %)"),
    c("Cetirizine - placebo, TNSS wk 1-2", g("cet", "diff_vs_placebo"), -1.1, -0.7, "fitted", "Wilson 2004 (AH 7 % of max); Philip 2002"),
    c("Fluticasone 200 ug - placebo, TNSS wk 1-2", g("fp", "diff_vs_placebo"), -2.3, -1.0, "fitted", "Wilson 2004 (17 %); Carr 2012 (-1.05)"),
    c("Montelukast - placebo, TNSS wk 1-2", g("mlk", "diff_vs_placebo"), -0.75, -0.4, "fitted", "Wilson 2004 (5 %); Philip 2002 (4.3 %)"),
    c("Omalizumab vs its placebo, season-mean TNSS (%)", g("oma", "rel_vs_placebo_season"), -32, -15, "fitted", "Casale 2001 (0.75 vs 0.98: -23 %)"),
    c("INCS better than AH (FP - cetirizine)", g("fp", "TNSS_wk1_2") - g("cet", "TNSS_wk1_2"), -1.6, -0.4, "held out", "Weiner 1998 (SMD -0.42); Wilson 2004 (10 %)"),
    c("AH at least as good as LTRA (cet - mlk)", g("cet", "TNSS_wk1_2") - g("mlk", "TNSS_wk1_2"), -0.6, 0, "held out", "Wilson 2004 (2 %, 0-4 %); Philip 2002"),
    c("AH + INCS vs INCS alone", g("cet_fp", "TNSS_wk1_2") - g("fp", "TNSS_wk1_2"), -0.6, 0, "held out", "Ratner 1998 (n.s.); Carr 2012 (-0.3)"),
    c("INCS onset: TNSS vs placebo on day 2 (16-40 h after 1st dose)", onset[["fp"]][2], -1, -0.2, "held out", "LaForce 1994 (effective within 24 h)"),
    c("INCS beats AH on sneezing (FP effect / cet effect)", cc("fp", "sneeze") / cc("cet", "sneeze"), 1, 4, "held out", "Weiner 1998 (sneezing SMD -0.49)"),
    c("AH: congestion effect / sneeze effect", cc("cet", "congestion") / cc("cet", "sneeze"), 0, 0.5, "held out", "class profile"),
    c("LTRA: share of effect on congestion + rhinorrhoea (%)", 100 * (cc("mlk", "congestion") + cc("mlk", "rhino")) / (cc("mlk", "congestion") + cc("mlk", "rhino") + cc("mlk", "sneeze") + cc("mlk", "itch")), 90, 100, "held out", "class profile (no H1 action)"),
    c("Mast-cell FceRI-IgE after 12 wk of omalizumab (% baseline)", at(oma, 56, "FCE_PCT"), 0, 20, "held out", "MacGlashan 1997 (basophils -96 %)"),
    c("Blood eosinophils, peak season / off-season", max(un$EOSB) / un$EOSB[1], 1.3, 2.5, "held out", "Orhan 2004 (70 -> 162 /uL, children)"),
    c("Nasal eosinophils: FP / placebo at day 28", at(ar_run("fp", mod = mod), 28, "EOSN") / at(ar_run("placebo", mod = mod), 28, "EOSN"), 0.1, 0.6, "held out", "Bascom 1988 (steroid blocks eosinophil influx)")
  )
  df <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(df) <- c("check", "model", "low", "high", "role", "source")
  df$model <- signif(as.numeric(df$model), 3); df$model[abs(df$model) < 1e-12] <- 0; df$low <- as.numeric(df$low); df$high <- as.numeric(df$high)
  df$pass <- df$model >= df$low & df$model <= df$high
  df
}

## ---------------------------------------------------------------------------
## main
## ---------------------------------------------------------------------------
main_ar <- function(write_csv = TRUE, dir = ".") {
  op <- options(width = 200); on.exit(options(op))
  mod <- ar_model()
  cat("== PK ==\n"); print(ar_pk(mod))
  cat("\n== Trial arms ==\n"); print(ar_trials(mod))
  cat("\n== Symptom components, days 14-28 ==\n"); print(ar_components(mod), digits = 3)
  cat("\n== Daily TNSS difference vs placebo, treatment days 1-7 ==\n"); print(ar_onset(mod))
  v <- ar_validate(mod)
  cat("\n== Validation ==\n")
  pv <- v[, c("check", "model", "low", "high", "role", "pass")]
  for (k in c("model", "low", "high")) pv[[k]] <- format(pv[[k]], digits = 3, scientific = FALSE, drop0trailing = TRUE)
  print(pv, row.names = FALSE, right = FALSE)
  cat(sprintf("\n%d/%d checks pass\n", sum(v$pass), nrow(v)))
  if (write_csv) write.csv(v, file.path(dir, "ar_calibration.csv"), row.names = FALSE)
  invisible(v)
}

if (sys.nframe() == 0L && !interactive()) main_ar()
