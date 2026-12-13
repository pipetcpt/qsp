## =============================================================================
## Bullous Pemphigoid (BP) — mrgsolve QSP model, v2.0
## 수포성 유천포창 QSP 모델 v2.0
##
## v1 (2026-06-19, CCR) did not compile and, once patched, its untreated
## disease resolved by itself within a year while prednisolone added nothing.
## v2 (2026-12-13) is a rebuild; see bp_validation_report.md.
##
## TIME UNIT: day.  Drug amounts in mg (clobetasol: grams of 0.05 % cream).
## Disease states are relative to a typical presenting patient (drive A = 1),
## except: anti-BP180 IgG (ELISA U/mL), blood eosinophils (x10^9/L),
## BPDAI components (points), itch (NRS 0-10), new blisters (per day).
##
## Parameter tags:  [LIT] literature value · [FIT Cn] fitted in bp_fit.R to
## calibration target Cn · [ASSUMED] structural assumption, not calibrated.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

bp_code <- '
$PROB
Bullous pemphigoid QSP model v2.0 (days). 13 PK + 17 disease ODE states.

$PARAM @annotated
// ---- patient --------------------------------------------------------------
WT    : 65   : body weight (kg)
AGE   : 78   : age (years) [LIT BLISTER mean 77.7]
A0    : 1    : presenting autoimmune drive (1 = typical)
G0    : 110  : anti-BP180 IgG ELISA per unit drive (U/mL) [ASSUMED]
WE    : 0.5  : weight of the IgE-mast-cell path in lesional drive [ASSUMED]
EB    : 0.45 : eosinophilia per unit Th2 (x10^9/L) [ASSUMED]
GCS   : 1    : glucocorticoid sensitivity multiplier (on potency)
KA    : 0.003 : tolerance recovery: decay rate of the set-point (1/d) [FIT C5]
KAM   : 1    : between-patient multiplier on KA
KR    : 0.02 : re-expansion rate of the autoreactive response toward its set-point (1/d) [ASSUMED]
FTA   : 0.6  : share of the topical effect that reaches the autoreactive response (skin-draining nodes) [ASSUMED]
FGA   : 0.8  : share of the drive that glucocorticoids can hold below its set-point [ASSUMED]

// ---- prednisolone (oral prednisone/prednisolone) --------------------------
KA_P  : 36   : absorption (1/d) [LIT]
F_P   : 0.8  : bioavailability as prednisolone [LIT]
CL_P  : 216  : clearance (L/d; 9 L/h) [LIT]
V_P   : 42   : volume (L) [LIT]
KE0   : 1.0  : genomic effect-site equilibration (1/d) [ASSUMED]
EC50_GC : 0.060 : effect-site prednisolone for half-max effect (mg/L) [FIT C1]
EMAX_GC : 0.97  : maximal systemic GC suppression [FIT C1]
HGC   : 1.5  : Hill coefficient [ASSUMED]

// ---- topical clobetasol propionate 0.05 % cream ----------------------------
K_TOP   : 1.5  : loss from skin (1/d) [ASSUMED]
EC50_TOP: 1    : skin cream amount for half-max local effect (g) [ASSUMED]
EMAX_TOP: 0.95 : maximal local suppression [FIT C2]
PEQ_TOP : 0.25 : systemic prednisolone-equivalent per g absorbed (mg/g) [ASSUMED]

// ---- doxycycline ------------------------------------------------------------
KA_D  : 24   : absorption (1/d) [LIT Saivin 1988]
F_D   : 0.93 : bioavailability [LIT]
CL_D  : 48   : clearance (L/d) [LIT]
V_D   : 60   : volume (L) [LIT]
EC50_DOX: 0.5: protease/neutrophil inhibition EC50 (mg/L; sub-antimicrobial doxycycline inhibits MMPs) [ASSUMED]
EMAX_DOX: 0.60 : maximal inhibition of DEJ cleavage [FIT C3]

// ---- dupilumab (Kovalenko 2020 popPK, 2-cmt + Michaelis-Menten) -----------
KA_U  : 0.307 : (1/d) [LIT]
F_U   : 0.643 : [LIT]
VC_U  : 2.48  : (L) [LIT]
VP_U  : 1.47  : (L) [LIT]
Q_U   : 0.213 : (L/d) [LIT]
CL_U  : 0.12  : linear clearance (L/d) [FIT C0; Kovalenko 2020 structure]
VM_U  : 1.07  : (mg/L/d) [LIT]
KM_U  : 0.01  : (mg/L) [LIT]
EC50_DUP: 2.0 : IL-4Ra blockade EC50 (mg/L) [ASSUMED]

// ---- omalizumab ---------------------------------------------------------------
KA_O  : 0.45  : (1/d) [LIT]
F_O   : 0.62  : [LIT]
V_O   : 5.9   : (L; 78 mL/kg x 75 kg) [LIT]
CL_O  : 0.18  : (L/d) [LIT]
KD_O  : 5     : effective in vivo omalizumab:IgE KD (nM) [ASSUMED]
KFC   : 0.0476: FcERI-bound IgE turnover on mast cells (1/d; t1/2 ~ 2 wk) [LIT approx]

// ---- rituximab (Ng 2005 popPK) -----------------------------------------------
VC_R  : 3.1   : (L) [LIT]
VP_R  : 2.8   : (L) [ASSUMED]
Q_R   : 0.6   : (L/d) [ASSUMED]
CL_R  : 0.335 : (L/d) [LIT]
KRTX  : 3     : max CD20 B-cell kill (1/d) [ASSUMED]
EC50_R: 1     : (mg/L) [ASSUMED]
KB    : 0.016 : CD20 B-cell repopulation (1/d) [ASSUMED]

// ---- immune and tissue kinetics ------------------------------------------------
KT    : 0.2   : Th2 turnover (1/d) [ASSUMED]
WBT   : 0.5   : share of Th2 drive that needs B-cell antigen presentation [ASSUMED]
WH    : 0.5   : Th2-help share of plasmablast generation [ASSUMED]
FGCB  : 0.5   : GC effect on plasmablast generation relative to Th2 [ASSUMED]
KPB   : 0.25  : plasmablast turnover (1/d) [LIT approx 3-5 d]
KLL   : 0.0019: long-lived plasma cell turnover (1/d; t1/2 1 y) [ASSUMED]
WLL   : 0.15  : share of anti-BP180 IgG made by LLPC at presentation [ASSUMED]
KGD   : 0.033 : IgG catabolism (1/d; t1/2 21 d) [LIT]
KED   : 0.277 : serum IgE catabolism (1/d; t1/2 2.5 d) [LIT]
KEO   : 0.33  : blood eosinophil turnover (1/d) [ASSUMED]
EOS_N : 0.15  : eosinophils without Th2 drive (x10^9/L) [LIT]
KI    : 0.5   : lesional inflammation turnover (1/d) [ASSUMED]
KG50  : 60    : anti-BP180 IgG for half-max complement activation (U/mL) [ASSUMED]
WC    : 1.0   : weight of complement-neutrophil path [ASSUMED]
WEO   : 0.4   : weight of eosinophil path [ASSUMED]
NBMAX : 60    : max new blisters per day [ASSUMED]
I50   : 2.2   : inflammation giving half-max blister formation [ASSUMED]
NH    : 4     : Hill for blister formation (threshold IgG dose in passive transfer) [ASSUMED]
LIFE  : 2     : intact-blister lifetime (d) [ASSUMED]
KL    : 0.14  : erosion/blister BPDAI healing (1/d) [ASSUMED]
LMAX  : 100   : max BPDAI erosion/blister activity [ASSUMED]
KU    : 0.25  : urticaria/erythema turnover (1/d) [ASSUMED]
UMAX  : 60    : max BPDAI urticaria/erythema [ASSUMED]
U50   : 1.0   : [ASSUMED]
KIT   : 0.33  : itch turnover (1/d) [ASSUMED]
IT50  : 0.9   : itch drive at NRS 5 [ASSUMED]

// ---- outcome hazards (per day) -------------------------------------------------
H0    : 0.0002  : background death hazard at 78 y (1/d; ~7 %/y) [LIT Persson 2021]
HD    : 0.00030 : death hazard per unit relative lesional activity [FIT C6]
HGC_D : 0.0020  : death hazard per mg/kg/d systemic prednisolone-eq [FIT C6]
S0    : 0.00045 : background related-SAE hazard (1/d) [FIT C7]
SGC   : 0.0040  : related-SAE hazard per mg/kg/d prednisolone-eq [FIT C7]

$CMT @annotated
PRED_GUT : prednisolone gut (mg)
PRED_C   : prednisolone plasma (mg)
GCE      : GC effect-site concentration (mg/L)
TOP_SK   : clobetasol cream on skin (g)
DOX_GUT  : doxycycline gut (mg)
DOX_C    : doxycycline central (mg)
DUP_SC   : dupilumab SC depot (mg)
DUP_C    : dupilumab central (mg)
DUP_P    : dupilumab peripheral (mg)
OMA_SC   : omalizumab SC depot (mg)
OMA_C    : omalizumab central (mg)
RTX_C    : rituximab central (mg)
RTX_P    : rituximab peripheral (mg)
ASET     : autoimmune set-point (rel.)
AUTO     : autoimmune drive (rel.)
TH2      : Th2 / IL-4-IL-13 output (rel.)
BCELL    : circulating CD20+ B cells (fraction of normal)
PB       : autoreactive plasmablasts (rel.)
LLPC     : autoreactive long-lived plasma cells (rel.)
IGG      : anti-BP180 NC16A IgG (U/mL)
IGE      : anti-BP180 IgE (rel.)
FCER     : autoreactive IgE on mast-cell FcERI (rel.)
EOS      : blood eosinophils (x10^9/L)
INF      : lesional inflammation (rel.)
LES      : BPDAI erosion/blister activity (points)
URT      : BPDAI urticaria/erythema activity (points)
ITCH     : pruritus NRS (0-10)
CUMGC    : cumulative systemic prednisolone-equivalent (mg)
HDEATH   : cumulative death hazard
HSAE     : cumulative related grade 3-5 adverse-event hazard

$MAIN
// ---- presenting quasi-steady state for drive A0 (no drug) ----
double IGE0 = A0 * A0;
double EOS0 = EOS_N + EB * A0;
double D0   = WC * (G0*A0) / ((G0*A0) + KG50) + WE * IGE0 + WEO * A0 * (EOS0/0.6);  // mast factor = 1 at presentation
AUTO_0 = A0; ASET_0 = A0; TH2_0 = A0; BCELL_0 = 1; PB_0 = A0; LLPC_0 = A0;
IGG_0 = G0 * A0; IGE_0 = IGE0; FCER_0 = IGE0; EOS_0 = EOS0; INF_0 = D0;
double g0 = pow(D0, NH) / (pow(I50, NH) + pow(D0, NH));
LES_0 = LMAX * g0;
URT_0 = UMAX * D0 * D0 / (U50 * U50 + D0 * D0);
double it0 = 0.5 * A0 + 0.3 * IGE0 + 0.4 * D0;
ITCH_0 = 10 * it0 * it0 / (IT50 * IT50 + it0 * it0);

$ODE
// ---------------- PK ----------------
double Cp   = PRED_C / V_P;                 // mg/L prednisolone
double topsys = PEQ_TOP * K_TOP * TOP_SK;   // mg/d pred-eq absorbed
dxdt_PRED_GUT = -KA_P * PRED_GUT;
dxdt_PRED_C   =  KA_P * F_P * PRED_GUT + topsys - CL_P * Cp;
dxdt_GCE      =  KE0 * (Cp - GCE);
dxdt_TOP_SK   = -K_TOP * TOP_SK;
dxdt_DOX_GUT  = -KA_D * DOX_GUT;
dxdt_DOX_C    =  KA_D * F_D * DOX_GUT - CL_D / V_D * DOX_C;
double Cu = DUP_C / VC_U;
dxdt_DUP_SC = -KA_U * DUP_SC;
dxdt_DUP_C  =  KA_U * F_U * DUP_SC - CL_U * Cu - Q_U * Cu + Q_U * DUP_P / VP_U
               - VM_U * Cu / (KM_U + Cu) * VC_U;
dxdt_DUP_P  =  Q_U * Cu - Q_U * DUP_P / VP_U;
dxdt_OMA_SC = -KA_O * OMA_SC;
dxdt_OMA_C  =  KA_O * F_O * OMA_SC - CL_O / V_O * OMA_C;
double Cr = RTX_C / VC_R;
dxdt_RTX_C = -CL_R * Cr - Q_R * Cr + Q_R * RTX_P / VP_R;
dxdt_RTX_P =  Q_R * Cr - Q_R * RTX_P / VP_R;

// ---------------- drug effects ----------------
double ge   = GCS * (GCE > 0 ? GCE : 0);
double E_GC = EMAX_GC * pow(ge, HGC) / (pow(EC50_GC, HGC) + pow(ge, HGC));
double E_TOP = EMAX_TOP * TOP_SK / (EC50_TOP * GCS + TOP_SK);
double Cd   = DOX_C / V_D;
double E_DOX = EMAX_DOX * Cd / (EC50_DOX + Cd);
double E_DUP = Cu / (EC50_DUP + Cu);
double Co_nM = (OMA_C / V_O) * 6.7;        // 1 mg/L = 6.7 nM
double FFREE = 1.0 / (1.0 + Co_nM / KD_O);  // free fraction of IgE
double E_RTX = Cr / (EC50_R + Cr);

// ---------------- immune layer ----------------
double S4 = TH2 * (1 - E_DUP);              // effective IL-4/IL-13 signalling
double help = (1 - WH) * AUTO + WH * S4;
dxdt_TH2   = KT * (AUTO * (1 - E_GC) - TH2);
dxdt_BCELL = KB * (1 - BCELL) - KRTX * E_RTX * BCELL;
dxdt_PB    = KPB * (BCELL * help * (1 - FGCB * E_GC) - PB);
dxdt_LLPC  = KLL * (PB - LLPC);
dxdt_IGG   = KGD * (G0 * ((1 - WLL) * PB + WLL * LLPC) - IGG);
dxdt_IGE   = KED * (PB * S4 - IGE);
dxdt_FCER  = KFC * (IGE * FFREE - FCER);
dxdt_EOS   = KEO * (EOS_N * (1 - 0.6 * E_GC) + EB * TH2 * (1 - E_GC) - EOS);

// ---------------- tissue layer ----------------
double dC = WC * IGG / (IGG + KG50);
double dM = WE * FCER;
double MAST = FCER / (IGE0 > 0 ? IGE0 : 1);          // mast-cell activation relative to presentation
double dE = WEO * S4 * (EOS / 0.6) * (0.4 + 0.6 * MAST);  // eotaxin/IL-5 from mast cells
double DRV = (dC + dM + dE) * (1 - E_GC) * (1 - E_TOP);
dxdt_INF = KI * (DRV - INF);
double ie = (INF > 0 ? INF : 0) * (1 - E_DOX);       // protease step
double gB = pow(ie, NH) / (pow(I50, NH) + pow(ie, NH));
dxdt_LES = KL * (LMAX * gB - LES);
double infp = (INF > 0 ? INF : 0);
dxdt_URT = KU * (UMAX * infp * infp / (U50 * U50 + infp * infp) - URT);
double it = (0.5 * S4 + 0.3 * FCER + 0.4 * infp) * (1 - 0.7 * E_TOP);
dxdt_ITCH = KIT * (10 * it * it / (IT50 * IT50 + it * it) - ITCH);

// ---------------- autoimmune drive ----------------
// The autoreactive T/B response (AUTO) relaxes toward a set-point (ASET) that
// falls slowly as tolerance returns (BP is self-limited over years).
// Glucocorticoids hold AUTO below the set-point; when they are withdrawn the
// response re-expands with time constant 1/KR, so relapse follows months later
// if the set-point is still above the blistering threshold.
double act = INF / (D0 > 0 ? D0 : 1);
if (act < 0) act = 0;
dxdt_ASET = -KA * KAM * ASET;
double E_SUP = 1 - (1 - E_GC) * (1 - FTA * E_TOP);   // systemic + skin-local immunosuppression
dxdt_AUTO = KR * (ASET * (1 - FGA * E_SUP) * (1 - WBT + WBT * BCELL) - AUTO);

// ---------------- exposure and hazards ----------------
double pdose = CL_P * (GCE > 0 ? GCE : 0) / F_P / WT;  // mg/kg/d pred-eq
dxdt_CUMGC  = CL_P * Cp / F_P;
double hage = exp(0.08 * (AGE - 78));
dxdt_HDEATH = H0 * hage + HD * act * hage + HGC_D * pdose * hage;
dxdt_HSAE   = S0 + SGC * pdose;

$TABLE
double Cpred_ngmL = PRED_C / V_P * 1000;
double Cdox_mgL   = DOX_C / V_D;
double Cdup_mgL   = DUP_C / VC_U;
double Coma_mgL   = OMA_C / V_O;
double Crtx_mgL   = RTX_C / VC_R;
double ie2 = (INF > 0 ? INF : 0) * (1 - EMAX_DOX * Cdox_mgL / (EC50_DOX + Cdox_mgL));
double NB  = NBMAX * pow(ie2, NH) / (pow(I50, NH) + pow(ie2, NH));
double BLISTERS = NB * LIFE;
double BPDAI = LES + URT;
double PDOSE = CL_P * (GCE > 0 ? GCE : 0) / F_P / WT;
double SURV = exp(-HDEATH);
double PSAE = 1 - exp(-HSAE);
double FREE_IGE = 1.0 / (1.0 + Coma_mgL * 6.7 / KD_O);

$CAPTURE Cpred_ngmL Cdox_mgL Cdup_mgL Coma_mgL Crtx_mgL NB BLISTERS BPDAI PDOSE SURV PSAE FREE_IGE
'

## Fitted values (bp_fit.R writes bp_fit.csv; the model reads it when present)
bp_dir <- local({
  d <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL)
  if (is.null(d) || !file.exists(file.path(d, "bp_mrgsolve_model.R"))) {
    d <- if (file.exists("bp_mrgsolve_model.R")) "." else "bullous-pemphigoid"
  }
  d
})

bp_build <- function() {
  m <- mcode_cache("bp_v2", bp_code, quiet = TRUE)
  m <- update(m, rtol = 1e-5, atol = 1e-6)   # checked: max change in new blisters/day < 1e-4
  f <- file.path(bp_dir, "bp_fit.csv")
  if (file.exists(f)) {
    fit <- read.csv(f)
    p <- setNames(as.list(fit$value), fit$param)
    m <- param(m, p)
  }
  m
}
mod <- bp_build()

## ---------------------------------------------------------------------------
## Dosing helpers (time in days)
## ---------------------------------------------------------------------------
daily_ev <- function(cmt, amts, start = 0) {
  ## amts: vector of daily amounts from day `start`; zeros skipped
  d <- data.frame(time = start + seq_along(amts) - 1, amt = amts)
  d <- d[d$amt > 0, ]
  if (!nrow(d)) return(NULL)
  as.ev(data.frame(time = d$time, amt = d$amt, cmt = cmt, evid = 1))
}

## Oral prednisone/prednisolone: full dose to day `full`, then cut by `cut`
## every `step` days to `floor` mg/kg, held to `stop` days.
pred_schedule <- function(mgkg, wt = 65, full = 36, cut = 0.15, step = 21,
                          floor = 0.1, stop = 365, horizon = stop) {
  d <- numeric(horizon); dose <- mgkg
  for (t in seq_len(horizon)) {
    if (t > full && ((t - full) %% step == 1)) dose <- max(floor, dose * (1 - cut))
    if (t > stop) dose <- 0
    d[t] <- dose * wt
  }
  round(d / 2.5) * 2.5                       # tablets of 2.5 mg
}
## Linear taper: full dose to `full`, then linear to 0 at `end`
pred_linear <- function(mgkg, wt = 65, full = 28, end = 112, horizon = end) {
  t <- seq_len(horizon)
  f <- ifelse(t <= full, 1, pmax(0, (end - t) / (end - full)))
  round(mgkg * wt * f / 2.5) * 2.5
}
## Topical clobetasol propionate 0.05 % (g/day). Joly 2009 standard regimen:
## g0 until 15 days after control (day 36), then 20 g/d (month 1), 10 g/d
## (month 2), 10 g every 2 days (month 3), 10 g twice weekly (month 4),
## 10 g weekly to month 12. Mild regimen: the same halving compressed into
## 4 months from g0 = 10-30 g/d.
top_schedule <- function(g0 = 40, mild = FALSE, stop = if (mild) 120 else 365, horizon = stop) {
  t <- seq_len(horizon)
  if (!mild) {
    g <- ifelse(t <= 36, g0, ifelse(t <= 66, g0 / 2, ifelse(t <= 96, g0 / 4,
         ifelse(t <= 126, g0 / 8, ifelse(t <= 156, g0 * 2 / 7 / 4, g0 / 7 / 4)))))
  } else {
    g <- ifelse(t <= 36, g0, ifelse(t <= 66, g0 / 2, ifelse(t <= 96, g0 / 4, g0 / 8)))
  }
  g[t > stop] <- 0
  g
}
dox_ev  <- function(days = 364, start = 0) ev(cmt = "DOX_GUT", amt = 200, ii = 1, addl = days - 1, time = start)
dup_ev  <- function(weeks = 52, start = 0)
  ev(cmt = "DUP_SC", amt = 600, time = start) +
  ev(cmt = "DUP_SC", amt = 300, ii = 14, addl = weeks / 2 - 1, time = start + 14)
oma_ev  <- function(dose = 300, ii = 28, n = 13, start = 0) ev(cmt = "OMA_SC", amt = dose, ii = ii, addl = n - 1, time = start)
rtx_ev  <- function(start = 0, second = TRUE)
  if (second) ev(cmt = "RTX_C", amt = 1000, time = start) + ev(cmt = "RTX_C", amt = 1000, time = start + 14) else
    ev(cmt = "RTX_C", amt = 1000, time = start)

combine_ev <- function(...) {
  l <- Filter(Negate(is.null), list(...))
  Reduce(`+`, l)
}

## ---------------------------------------------------------------------------
## Virtual population (presenting BP)
## ---------------------------------------------------------------------------
bp_population <- function(n, seed = 1) {
  set.seed(seed)
  data.frame(
    ID  = seq_len(n),
    A0  = exp(rnorm(n, log(1.0), 0.45)),
    G0  = exp(rnorm(n, log(110), 0.6)),
    WE  = exp(rnorm(n, log(0.5), 0.7)),
    EB  = exp(rnorm(n, log(0.45), 0.5)),
    GCS = exp(rnorm(n, 0, 0.6)),
    KAM = exp(rnorm(n, 0, 0.4)),
    AGE = pmin(98, pmax(55, rnorm(n, 78, 9))),
    WT  = pmin(100, pmax(40, rnorm(n, 65, 12)))
  )
}

## ---------------------------------------------------------------------------
## Named scenarios (single typical patient, 1 year)
## ---------------------------------------------------------------------------
bp_scenarios <- function(wt = 65) {
  list(
    "Untreated"                         = NULL,
    "Oral prednisone 0.5 mg/kg, taper"  = daily_ev("PRED_GUT", pred_schedule(0.5, wt)),
    "Oral prednisone 1 mg/kg, taper"    = daily_ev("PRED_GUT", pred_schedule(1.0, wt)),
    "Clobetasol 40 g/d (Joly 2002)"     = daily_ev("TOP_SK", top_schedule(40)),
    "Clobetasol mild 10-30 g/d (Joly 2009)" =
      daily_ev("TOP_SK", top_schedule(30, mild = TRUE)),
    "Doxycycline 200 mg/d (BLISTER)"    = dox_ev(),
    "Dupilumab + OCS taper (LIBERTY-BP)" = combine_ev(dup_ev(52), daily_ev("PRED_GUT", pred_linear(0.5, wt))),
    "Placebo + OCS taper (LIBERTY-BP)"   = daily_ev("PRED_GUT", pred_linear(0.5, wt)),
    "Omalizumab 300 mg q4w + low OCS"    = combine_ev(oma_ev(), daily_ev("PRED_GUT", pred_linear(0.3, wt, full = 28, end = 120))),
    "Rituximab 1 g x2 + short OCS"       = combine_ev(rtx_ev(), daily_ev("PRED_GUT", pred_linear(0.5, wt, full = 28, end = 90)))
  )
}

run_bp <- function(events = NULL, end = 365, delta = 1, m = mod, ...) {
  p <- list(...); if (length(p)) m <- param(m, p)
  if (is.null(events)) mrgsim_df(m, end = end, delta = delta, obsonly = TRUE)
  else mrgsim_df(m, events = events, end = end, delta = delta, obsonly = TRUE)
}

if (sys.nframe() == 0) {
  sc <- bp_scenarios()
  res <- bind_rows(lapply(names(sc), function(s) run_bp(sc[[s]]) %>% mutate(scenario = s)))
  print(res %>% filter(time %in% c(0, 21, 42, 112, 252, 365)) %>%
          select(scenario, time, NB, BPDAI, ITCH, IGG, EOS, PDOSE, SURV) %>%
          mutate(across(where(is.numeric), ~ round(.x, 3))) %>% as.data.frame())
}
