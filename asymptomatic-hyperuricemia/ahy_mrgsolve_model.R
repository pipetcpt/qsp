## =============================================================================
## Asymptomatic Hyperuricemia (AHY) — QSP mrgsolve model, version 2
## 무증상 고요산혈증 정량적 시스템 약리학 모델 (v2, 2026-12-12 재검증 후 재구축)
##
## v1 (2026-06) never ran: compartments in $CAPTURE stopped mcode(); once that
## was patched, parameter names clashed with compartment initial values, and
## once that was patched serum urate fell from 7.5 to 0.03 mg/dL within the
## first time unit in every arm (no steady state; drugs were constant
## infusions; the uricosuric could not act because FEUA was capped). See
## ahy_validation_report.md.
##
## v2 design
##   * Time in HOURS. PK constants per hour; long-term disease rates are written
##     per YEAR and divided by 8766 inside $ODE.
##   * Urate is one miscible pool (Vd 0.34 L/kg; ~1200 mg at 5 mg/dL).
##     Production P0 (mg/day) is entirely XO-dependent. Elimination = renal
##     (GFR x FEUA) + intestinal (ABCG2). The baseline FEUA is SOLVED from the
##     patient's measured untreated SUA, so the untreated patient is an exact
##     fixed point of the urate sub-system for any phenotype.
##   * Drugs: allopurinol -> oxypurinol (renally cleared, co-reabsorbed by
##     URAT1), febuxostat, dotinurad (selective URAT1 inhibitor), empagliflozin
##     (glycosuria-driven uricosuria). XO inhibition is an explicit
##     drug-enzyme complex (slow off-rate), so once-daily dosing of a
##     3-hour-half-life drug still suppresses urate all day.
##   * Disease: MSU deposit grows only while SUA exceeds the saturation
##     threshold and dissolves below it; first-gout hazard rises with deposit.
##     eGFR, SBP and MACE carry ONLY the causal urate effect that randomised
##     trials and Mendelian randomisation allow (PHI_CV = 0 by default; the
##     observational association can be switched on to show what it would
##     predict, and ALL-HEART then refutes it).
##
## Parameter tags:  [LIT] literature value · [CAL] fitted to a target in
##   ahy_validate() · [ASSUMED] modelling assumption, not identifiable here.
##
## Usage:  source("ahy_mrgsolve_model.R")  -> defines functions only.
##         Rscript ahy_mrgsolve_model.R    -> scenarios + validation, writes
##         ahy_calibration.csv and ahy_scenarios.csv.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

ahy_code <- '
$PROB
Asymptomatic hyperuricemia QSP model v2 (time unit: hour)

$PARAM
// ---- patient / phenotype -------------------------------------------------
BW       = 70     // kg
SUA0     = 7.5    // mg/dL, untreated baseline serum urate (defines FEUA)
GFR0     = 95     // mL/min/1.73m2, baseline eGFR
SBP0     = 132    // mmHg, baseline systolic BP
P0       = 750    // mg/day, urate production at baseline intake [LIT ~700-800]
VU_KG    = 0.34   // L/kg, urate distribution volume [LIT miscible pool ~1200 mg at 5 mg/dL]
CLG_REF  = 3.3    // L/day, intestinal (ABCG2) urate clearance at full function [LIT ~1/3 of excretion]
ABCG2_FN = 1.0    // functional ABCG2 fraction (0.5 ~ severe dysfunction) [ASSUMED scale]
FE_ADAPT = 0.5    // FEUA rises as (GFR0/GFR)^FE_ADAPT when GFR falls [ASSUMED]
GUT_CKD  = 0.5    // relative rise of intestinal clearance at GFR -> 0 [ASSUMED]
// ---- lifestyle (change at LS_T) ----------------------------------------------
ALC0     = 0      // drinks/day at baseline
ALC1     = 0      // drinks/day after LS_T
FRU0     = 0      // excess (hypercaloric) fructose g/day at baseline
FRU1     = 0      // excess fructose g/day after LS_T
LS_T     = 1e6    // day of lifestyle change
K_ALC    = 0.015  // fractional production per drink/day [CAL Fukui 2024: -0.11 mg/dL on stopping 1 drink/d]
K_FRU    = 0.00048// fractional production per g/day excess fructose [CAL Wang 2012: +0.52 mg/dL at ~215 g/d]
// ---- allopurinol / oxypurinol (Day 2007) -----------------------------------
KA_AL    = 1.5    // 1/h [LIT Tmax ~1-1.5 h]
CL_AL    = 66     // L/h, CL/F 15.8 mL/min/kg [LIT]
V_AL     = 92     // L,  V/F 1.31 L/kg [LIT]
FM_OX    = 0.9    // oxypurinol formed per allopurinol [LIT]
V_OX     = 41     // L,  V/F 0.59 L/kg [LIT]
CLR_OX   = 0.19   // oxypurinol renal clearance / creatinine clearance [LIT]
CLNR_OX  = 0.05   // L/h non-renal [ASSUMED small]
F_OX_U   = 0.5    // share of the uricosuric FE rise that also applies to oxypurinol [ASSUMED; Day 2007 qualitative]
// ---- febuxostat (Khosravan 2006) -------------------------------------------
KA_FB    = 2.0    // 1/h [LIT Tmax 0.5-1.3 h]
CL_FB    = 11     // L/h CL/F [LIT 10-12]
V_FB     = 45     // L [LIT Vss 33-64]
// ---- dotinurad (Liu 2025) -------------------------------------------------
KA_DT    = 0.8    // 1/h [LIT Tmax 3 h]
CL_DT    = 0.9    // L/h, from Cavg,ss 186 ng/mL at 4 mg [LIT]
V_DT     = 13     // L, t1/2 10 h [LIT]
// ---- empagliflozin --------------------------------------------------------
KA_EM    = 1.0    // 1/h [LIT Tmax 1.5 h]
CL_EM    = 10.6   // L/h [LIT]
V_EM     = 74     // L [LIT]
EC50_EM  = 0.009  // mg/L, plasma conc. for half-maximal glycosuria [ASSUMED]
E_SG     = 0.033  // fractional cut in urate reabsorption at full SGLT2 effect [CAL Zhao 2018]
// ---- target engagement ---------------------------------------------------
KOFF_OX  = 0.14   // 1/h oxypurinol-XO dissociation [ASSUMED]
KD_OX    = 14.5    // mg/L in-vivo oxypurinol KD [CAL CONFIRMS]
KOFF_FB  = 0.10   // 1/h febuxostat-XO dissociation [ASSUMED]
KD_FB    = 0.147   // mg/L in-vivo febuxostat KD (total plasma) [CAL CONFIRMS]
IMAX_XO  = 0.87   // max fractional suppression of urate production [CAL]
EC50_DT  = 0.455  // mg/L dotinurad URAT1 EC50 [CAL Hosoya 2020]
FU_MAX   = 0.454  // max fractional cut in urate reabsorption by URAT1 block [CAL Hosoya 2020]
// ---- crystals and gout ----------------------------------------------------
SSAT     = 6.0    // mg/dL effective saturation (6.8 at 37C, ~6 in cooler peripheral joints) [CAL Dalbeth 2018; hit lower bound 6.0]
NDEP     = 1.86    // deposition exponent on supersaturation [CAL Dalbeth 2018]
HU_YEARS = 5      // years of hyperuricaemia before baseline (sets deposit) [ASSUMED]
KDIS     = 2.4    // 1/(mg/dL*year) dissolution [CAL FACT tophus, febuxostat 80]
KH       = 1.67e-4  // 1/year first-gout hazard per deposit unit [CAL Dalbeth 2018]
H0       = 7.8e-4 // 1/year background gout hazard [CAL Dalbeth 2018 <6 mg/dL]
KMOB     = 4.2e-5 // gout hazard per unit dissolution/year (ULT mobilisation flares) [CAL bound: KH x 0.25 y keeps FEATHER RR inside its CI; KH x 1 y did not]
// ---- kidney, BP, CV ---------------------------------------------------------
KG0      = 0.8    // mL/min/1.73m2/year eGFR decline not due to urate [ASSUMED, scenario-specific]
THETA_UA = 0.18   // mL/min/1.73m2/year extra decline per mg/dL above 6 [CAL FEATHER + CKD-FIX pooled]
BETA_BP  = 0.15   // mmHg SBP per mg/dL urate (causal) [CAL Gaffo 2021 adults]
TAU_BP   = 14     // days, SBP response time [ASSUMED]
HCV0     = 0.01   // 1/year MACE hazard at baseline [scenario input]
HR_UA    = 1.12   // observational MACE HR per mg/dL [LIT Kim 2010]
PHI_CV   = 0      // causal share of HR_UA (0 = Mendelian randomisation null) [LIT Keenan 2016]
HR_SBP10 = 1.25   // MACE HR per 10 mmHg SBP [LIT Ettehad 2016]

$CMT GUT_AL ALLO OXY GUT_FB FEB GUT_DT DOT GUT_EM EMPA
     XOX XFB URATE UURINE UGUT DEP HGOUT SBP EGFR HCV

$GLOBAL
#define HPY 8766.0

$MAIN
double C0    = SUA0 * 10.0;            // mg/L
double VU    = VU_KG * BW;             // L
double CLg0  = CLG_REF / 24.0 * ABCG2_FN;      // L/h
double CLt0  = (P0 / 24.0) / C0;               // L/h total clearance at baseline
double FE0   = (CLt0 - CLg0) / (GFR0 * 0.06);  // solved baseline FEUA
if (FE0 < 0.005) FE0 = 0.005;
double sig0  = SUA0 - SSAT;
URATE_0 = C0 * VU;
SBP_0   = SBP0;
EGFR_0  = GFR0;
DEP_0   = (sig0 > 0) ? HU_YEARS * pow(sig0, NDEP) : 0.0;

$ODE
double C   = URATE / VU;
double S   = C / 10.0;
double gfr = EGFR > 5.0 ? EGFR : 5.0;
// --- PK ---
double Cal = ALLO / V_AL;
double Cox = OXY / V_OX;
double Cfb = FEB / V_FB;
double Cdt = DOT / V_DT;
double Cem = EMPA / V_EM;
// --- renal urate handling ---
double FEb  = FE0 * pow(GFR0 / gfr, FE_ADAPT);
if (FEb > 0.9) FEb = 0.9;
double oDT  = Cdt / (Cdt + EC50_DT);
double gsc  = (gfr - 45.0) / 45.0;  gsc = gsc < 0 ? 0 : (gsc > 1 ? 1 : gsc);
double sg   = E_SG * Cem / (Cem + EC50_EM) * gsc;
double R    = (1.0 - FEb) * (1.0 - FU_MAX * oDT) * (1.0 - sg);
double FE   = 1.0 - R;
double Urat = FE / FEb;
double CLr  = gfr * 0.06 * FE;
double gdef = 1.0 - gfr / GFR0;  gdef = gdef < 0 ? 0 : gdef;
double CLg  = CLg0 * (1.0 + GUT_CKD * gdef);
// --- drugs ---
double CLox = CLR_OX * gfr * 0.06 * (1.0 + F_OX_U * (Urat - 1.0)) + CLNR_OX;
dxdt_GUT_AL = -KA_AL * GUT_AL;
dxdt_ALLO   =  KA_AL * GUT_AL - CL_AL * Cal;
dxdt_OXY    =  FM_OX * CL_AL * Cal - CLox * Cox;
dxdt_GUT_FB = -KA_FB * GUT_FB;
dxdt_FEB    =  KA_FB * GUT_FB - CL_FB * Cfb;
dxdt_GUT_DT = -KA_DT * GUT_DT;
dxdt_DOT    =  KA_DT * GUT_DT - CL_DT * Cdt;
dxdt_GUT_EM = -KA_EM * GUT_EM;
dxdt_EMPA   =  KA_EM * GUT_EM - CL_EM * Cem;
// --- XO-drug complexes (fractions of XO) ---
double xfree = 1.0 - XOX - XFB;  if (xfree < 0) xfree = 0;
dxdt_XOX = KOFF_OX / KD_OX * Cox * xfree - KOFF_OX * XOX;
dxdt_XFB = KOFF_FB / KD_FB * Cfb * xfree - KOFF_FB * XFB;
// --- urate production ---
double day  = SOLVERTIME / 24.0;
double alc  = day < LS_T ? ALC0 : ALC1;
double fru  = day < LS_T ? FRU0 : FRU1;
double life = 1.0 + K_ALC * (alc - ALC0) + K_FRU * (fru - FRU0);
double Prod = P0 / 24.0 * life * (1.0 - IMAX_XO * (XOX + XFB));
dxdt_URATE  = Prod - (CLr + CLg) * C;
dxdt_UURINE = CLr * C;
dxdt_UGUT   = CLg * C;
// --- crystals and gout (per year -> per hour) ---
double sig  = S - SSAT;
double dep  = sig > 0 ? pow(sig, NDEP) : 0.0;
double diss = sig < 0 ? KDIS * (-sig) * DEP : 0.0;
dxdt_DEP   = (dep - diss) / HPY;
dxdt_HGOUT = (H0 + KH * DEP + KMOB * diss) / HPY;
// --- BP, kidney, CV ---
double SBPt = SBP0 + BETA_BP * (S - SUA0);
dxdt_SBP  = (SBPt - SBP) / (TAU_BP * 24.0);
double ex6 = S - 6.0;  ex6 = ex6 > 0 ? ex6 : 0;
dxdt_EGFR = EGFR > 5.0 ? -(KG0 + THETA_UA * ex6) / HPY : 0.0;
double lnh = log(HCV0) + PHI_CV * log(HR_UA) * (S - SUA0) + log(HR_SBP10) * (SBP - SBP0) / 10.0;
dxdt_HCV  = exp(lnh) / HPY;

$TABLE
double SUA    = URATE / VU / 10.0;
double tgfr   = EGFR > 5.0 ? EGFR : 5.0;
double tFEb   = FE0 * pow(GFR0 / tgfr, FE_ADAPT);  if (tFEb > 0.9) tFEb = 0.9;
double tCdt   = DOT / V_DT;
double tCem   = EMPA / V_EM;
double tgsc   = (tgfr - 45.0) / 45.0;  tgsc = tgsc < 0 ? 0 : (tgsc > 1 ? 1 : tgsc);
double tR     = (1.0 - tFEb) * (1.0 - FU_MAX * tCdt / (tCdt + EC50_DT)) *
                (1.0 - E_SG * tCem / (tCem + EC50_EM) * tgsc);
double FEUA   = (1.0 - tR) * 100.0;                       // %
double UUE    = tgfr * 0.06 * (1.0 - tR) * SUA * 10.0 * 24.0;   // mg/day urinary urate
double tgd    = 1.0 - tgfr / GFR0;  tgd = tgd < 0 ? 0 : tgd;
double GUTEX  = CLG_REF * ABCG2_FN * (1.0 + GUT_CKD * tgd) * SUA * 10.0; // mg/day
double XO_INH = (XOX + XFB) * 100.0;                      // % XO occupied
double URAT1_OCC = tCdt / (tCdt + EC50_DT) * 100.0;
double OXY_mgL = OXY / V_OX;
double ALLO_ngmL = ALLO / V_AL * 1000.0;
double FEB_ngmL = FEB / V_FB * 1000.0;
double DOT_ngmL = DOT / V_DT * 1000.0;
double EMPA_ngmL = EMPA / V_EM * 1000.0;
double tsig   = SUA - SSAT;
double tdiss  = tsig < 0 ? KDIS * (-tsig) * DEP : 0.0;
double GOUT_HAZ = (H0 + KH * DEP + KMOB * tdiss) * 100.0; // % per year
double P_GOUT = (1.0 - exp(-HGOUT)) * 100.0;              // cumulative %
double P_MACE = (1.0 - exp(-HCV)) * 100.0;
double DAY    = TIME / 24.0;
double YEAR   = TIME / HPY;
double POOL   = URATE;                                    // mg

$CAPTURE DAY YEAR SUA FEUA UUE GUTEX XO_INH URAT1_OCC OXY_mgL ALLO_ngmL FEB_ngmL
         DOT_ngmL EMPA_ngmL GOUT_HAZ P_GOUT P_MACE POOL FE0
'

## ---------------------------------------------------------------------------
## Model loading (compiled once per session, cached in tempdir)
## ---------------------------------------------------------------------------
ahy_model <- local({
  m <- NULL
  function() {
    if (is.null(m)) m <<- mcode_cache("ahy_v2", ahy_code, quiet = TRUE)
    m
  }
})

## ---------------------------------------------------------------------------
## Dosing helpers. Regimens are data frames: drug, mg, start (day), days.
## drug in "allo", "feb", "dot", "empa".
## ---------------------------------------------------------------------------
.ahy_cmt <- c(allo = "GUT_AL", feb = "GUT_FB", dot = "GUT_DT", empa = "GUT_EM")

ahy_regimen <- function(...) {
  x <- list(...)
  if (!length(x)) return(data.frame(drug = character(), mg = numeric(),
                                    start = numeric(), days = numeric()))
  do.call(rbind, lapply(x, function(r) data.frame(drug = r[[1]], mg = as.numeric(r[[2]]),
          start = as.numeric(r[[3]]), days = as.numeric(r[[4]]))))
}

ahy_events <- function(reg, ii = 24) {
  if (is.null(reg) || !nrow(reg)) return(NULL)
  rows <- lapply(seq_len(nrow(reg)), function(i) {
    r <- reg[i, ]
    n <- max(1, round(r$days * 24 / ii))
    data.frame(time = r$start * 24, cmt = .ahy_cmt[[r$drug]], amt = r$mg,
               ii = ii, addl = n - 1, evid = 1)
  })
  ev <- do.call(rbind, rows)
  ev[order(ev$time), ]
}

## Single simulation. par: named list of parameter overrides.
ahy_run <- function(par = list(), reg = NULL, days = 365, delta = 24,
                    obs_times = NULL, ii = 24) {
  mod <- ahy_model()
  if (length(par)) mod <- param(mod, par)
  ev <- ahy_events(reg, ii)
  args <- list(x = mod, end = days * 24, delta = delta, rtol = 1e-8, atol = 1e-10,
               maxsteps = 1e6, hmax = 2)
  if (!is.null(obs_times)) { args$end <- -1; args$add <- sort(unique(c(0, obs_times))) }
  if (!is.null(ev)) args$events <- as.ev(ev)
  as.data.frame(do.call(mrgsim_df, args))
}

## Population run: idata has one row per subject with parameter columns.
ahy_run_pop <- function(idata, reg_fun, days, obs_day, par = list()) {
  ## simulate in chunks of 50 subjects (one large data set is much slower)
  if (nrow(idata) > 50) {
    k <- split(seq_len(nrow(idata)), ceiling(seq_len(nrow(idata)) / 50))
    return(do.call(rbind, lapply(k, function(i) ahy_run_pop(idata[i, ], reg_fun, days, obs_day, par))))
  }
  mod <- ahy_model()
  if (length(par)) mod <- param(mod, par)
  ev <- do.call(rbind, lapply(seq_len(nrow(idata)), function(i) {
    e <- ahy_events(reg_fun(idata[i, ]))
    if (is.null(e)) return(NULL)
    e$ID <- idata$ID[i]; e
  }))
  out <- mrgsim_df(mod, idata = idata, data = if (!is.null(ev)) ev[, c("ID", "time", "cmt", "amt", "ii", "addl", "evid")] else NULL,
                   end = -1, add = c(0, obs_day * 24), rtol = 1e-7, atol = 1e-9,
                   maxsteps = 1e6, hmax = 2, carry_out = character())
  out[out$time == obs_day * 24 & !duplicated(out[, c("ID", "time")], fromLast = TRUE), ]
}

## ---------------------------------------------------------------------------
## Treatment scenarios (8). Each returns a daily trajectory over `years`.
## ---------------------------------------------------------------------------
ahy_scenario_defs <- function() {
  base <- list(SUA0 = 8.2, GFR0 = 80, SBP0 = 134, HCV0 = 0.012, KG0 = 0.8)
  yrs <- 5
  D <- 365 * yrs
  list(
    "01 No treatment (SUA 8.2)"                  = list(par = base, reg = NULL),
    "02 Lifestyle: stop 2 drinks/d + 100 g fructose" = list(par = c(base, list(ALC0 = 2, ALC1 = 0, FRU0 = 100, FRU1 = 0, LS_T = 0)), reg = NULL),
    "03 Allopurinol 100 -> 300 mg"               = list(par = base, reg = ahy_regimen(list("allo", 100, 0, 28), list("allo", 300, 28, D - 28))),
    "04 Febuxostat 40 mg"                        = list(par = base, reg = ahy_regimen(list("feb", 40, 0, D))),
    "05 Febuxostat 10 -> 20 -> 40 mg (FREED)"    = list(par = base, reg = ahy_regimen(list("feb", 10, 0, 28), list("feb", 20, 28, 28), list("feb", 40, 56, D - 56))),
    "06 Dotinurad 0.5 -> 1 -> 2 mg"              = list(par = base, reg = ahy_regimen(list("dot", 0.5, 0, 28), list("dot", 1, 28, 28), list("dot", 2, 56, D - 56))),
    "07 Empagliflozin 10 mg (T2D)"               = list(par = base, reg = ahy_regimen(list("empa", 10, 0, D))),
    "08 Allopurinol 300 + dotinurad 2 mg"        = list(par = base, reg = ahy_regimen(list("allo", 300, 0, D), list("dot", 2, 0, D))),
    "09 Severe ABCG2 dysfunction, no treatment"  = list(par = c(base, list(ABCG2_FN = 0.5)), reg = NULL),
    "10 Causal-CV hypothesis + febuxostat 40"   = list(par = c(base, list(PHI_CV = 1)), reg = ahy_regimen(list("feb", 40, 0, D)))
  )
}

ahy_scenarios <- function(years = 5, delta = 24) {
  defs <- ahy_scenario_defs()
  bind_rows(lapply(names(defs), function(nm) {
    d <- defs[[nm]]
    o <- ahy_run(d$par, d$reg, days = 365 * years, delta = delta)
    o$scenario <- nm
    o
  }))
}

ahy_scenario_summary <- function(sc) {
  sc %>% group_by(scenario) %>%
    summarise(SUA_wk12 = SUA[which.min(abs(DAY - 84))],
              SUA_end = last(SUA),
              FEUA_end = last(FEUA), UUE_end = last(UUE),
              Deposit_end = last(DEP),
              Gout_5y_pct = last(P_GOUT),
              eGFR_end = last(EGFR),
              SBP_end = last(SBP),
              MACE_5y_pct = last(P_MACE), .groups = "drop") %>%
    mutate(across(where(is.numeric), ~ round(.x, 2)))
}

## ---------------------------------------------------------------------------
## Calibration and validation
## ---------------------------------------------------------------------------
## Steady-state % change in SUA (trough, day `obs`) for a typical subject.
ahy_pct_change <- function(par, drug, mg, obs = 84, ii = 24) {
  o <- ahy_run(par, ahy_regimen(list(drug, mg, 0, obs + 1)), obs_times = obs * 24, ii = ii)
  s <- o$SUA[o$time == obs * 24][1]
  100 * (s / par$SUA0 - 1)
}

## Virtual CONFIRMS/FACT population (gout, SUA >= 8).
ahy_gout_pop <- function(n = 600, mean_sua = 9.6, sd_sua = 1.2, seed = 11) {
  set.seed(seed)
  s <- numeric(0)
  while (length(s) < n) { x <- rnorm(n, mean_sua, sd_sua); s <- c(s, x[x >= 8 & x <= 13]) }
  g <- pmin(pmax(rnorm(n, 75, 20), 30), 120)
  p <- as.list(param(ahy_model()))
  data.frame(ID = seq_len(n), SUA0 = s[seq_len(n)], GFR0 = g,
             BW = pmin(pmax(rnorm(n, 95, 18), 55), 160),
             CL_FB = p$CL_FB * exp(rnorm(n, 0, 0.3)),     # IIV CV ~30% [ASSUMED]
             KD_OX = p$KD_OX * exp(rnorm(n, 0, 0.35)),
             KD_FB = p$KD_FB * exp(rnorm(n, 0, 0.35)),
             noise = rnorm(n, 0, 0.4),
             adh = rbinom(n, 1, 0.85))   # 15% not taking drug [ASSUMED]
}

## Fraction reaching <6 mg/dL at trough on `obs` day(s). With several visit
## days, every visit must be <6 (FACT primary end point: last three monthly
## values); each visit gets independent measurement noise (SD 0.4 mg/dL).
ahy_pct_target <- function(pop, drug, mg_fun, obs = 84, par = list(), seed = 99) {
  regf <- function(r) ahy_regimen(list(drug, mg_fun(r) * if (is.null(r$adh)) 1 else r$adh, 0, max(obs) + 1))
  ok <- rep(TRUE, nrow(pop))
  set.seed(seed)
  for (k in seq_along(obs)) {
    out <- ahy_run_pop(pop, regf, days = max(obs) + 1, obs_day = obs[k], par = par)
    out <- out[match(pop$ID, out$ID), ]
    nz <- if (k == 1) pop$noise else rnorm(nrow(pop), 0, 0.4)
    ok <- ok & (out$SUA + nz < 6)
  }
  100 * mean(ok)
}

## Dalbeth 2018: 15-y cumulative incidence by baseline SUA band.
ahy_gout_band <- function(lo, hi, years = 15, par = list()) {
  pts <- seq(lo + (hi - lo) / 10, hi - (hi - lo) / 10, length.out = 5)
  mean(sapply(pts, function(s) {
    o <- ahy_run(c(par, list(SUA0 = s)), NULL, obs_times = years * 8766)
    tail(o$P_GOUT, 1)
  }))
}

ahy_validate <- function(write = TRUE, quick = FALSE) {
  res <- list()
  add <- function(area, target, model, lo, hi, type, source) {
    res[[length(res) + 1]] <<- data.frame(area = area, target = target,
      model = round(model, 3), lower = lo, upper = hi,
      pass = is.finite(model) && xor(model >= lo && model <= hi, grepl("falsifier", type)),
      type = type, source = source)
  }
  ## --- structural ---
  o <- ahy_run(list(KG0 = 0, THETA_UA = 0), NULL, days = 3650, delta = 240)
  add("Structural", "Untreated SUA drift over 10 y at constant eGFR (mg/dL)", max(abs(o$SUA - 7.5)), 0, 1e-6, "structural", "fixed point by construction")
  m <- o[nrow(o), ]
  add("Structural", "Urate mass balance error at 10 y (% of excreted)",
      100 * abs(750 * 3650 - (m$UURINE + m$UGUT + (m$URATE - 7.5 * 10 * 0.34 * 70))) / (750 * 3650), 0, 0.1, "structural", "production = urine + gut + delta pool")
  add("Structural", "Miscible urate pool at SUA 5 mg/dL (mg)", 5 * 10 * 0.34 * 70, 1000, 1500, "fitted", "Benedict/Scott isotope studies ~1200 mg")
  add("Structural", "Renal share of urate excretion at baseline (%)", 100 * m$UUE / (m$UUE + m$GUTEX), 60, 75, "structural", "Sorensen: ~2/3 renal")
  add("Structural", "Baseline FEUA (%) in SUA 7.5 underexcretor", m$FEUA, 3.5, 6.5, "held-out", "Perez-Ruiz 2002: FEUA <5.5-6% in underexcretors")
  ## SUA half-time after full XO block
  ob <- ahy_run(list(), ahy_regimen(list("feb", 120, 0, 30)), days = 30, delta = 6)
  drop <- ob$SUA[1] - min(ob$SUA)
  t50 <- ob$DAY[which(ob$SUA <= ob$SUA[1] - drop / 2)[1]]
  add("Structural", "Time to half of febuxostat 120 mg SUA fall (days)", t50, 0.5, 3, "held-out", "urate pool turnover ~0.6/day")

  ## --- PK ---
  pk <- ahy_run(list(), ahy_regimen(list("allo", 300, 0, 14)), days = 14, delta = 0.25)
  ss <- pk[pk$DAY >= 13 & pk$DAY <= 14, ]
  add("PK", "Oxypurinol Cavg,ss on allopurinol 300 mg (mg/L)", mean(ss$OXY_mgL), 5, 15, "held-out", "Day 2007 / Stamp: 5-15 mg/L")
  hl <- ahy_run(list(), ahy_regimen(list("allo", 300, 0, 1)), days = 6, delta = 0.25)
  x <- hl[hl$DAY >= 2 & hl$DAY <= 5, ]
  add("PK", "Oxypurinol t1/2 (h)", log(2) / -coef(lm(log(OXY_mgL) ~ time, x))[2], 17, 30, "held-out", "Day 2007: 23.3 +/- 6.0 h")
  pf <- ahy_run(list(), ahy_regimen(list("feb", 80, 0, 1)), days = 1, delta = 0.1)
  add("PK", "Febuxostat 80 mg Tmax (h)", pf$time[which.max(pf$FEB_ngmL)], 0.5, 1.5, "held-out", "Khosravan 2006: 0.5-1.3 h")
  pd <- ahy_run(list(), ahy_regimen(list("dot", 4, 0, 1)), days = 2, delta = 0.1)
  add("PK", "Dotinurad 4 mg Cmax (ng/mL)", max(pd$DOT_ngmL), 290, 440, "held-out", "Liu 2025: 365 +/- 35")
  add("PK", "Dotinurad 4 mg Tmax (h)", pd$time[which.max(pd$DOT_ngmL)], 2.5, 4, "held-out", "Liu 2025: 3.0-3.5 h")

  ## --- urate-lowering PD (typical subject) ---
  hv <- list(SUA0 = 5.8, GFR0 = 110)
  add("PD", "Febuxostat 10 mg % SUA change, healthy (d14)", ahy_pct_change(hv, "feb", 10, 14), -33, -21, "held-out", "Khosravan 2006: 27% at lowest dose")
  add("PD", "Febuxostat 120 mg % SUA change, healthy (d14)", ahy_pct_change(hv, "feb", 120, 14), -76, -60, "held-out", "Khosravan 2006: linear to 120 mg, 76% max at 240")
  hy <- list(SUA0 = 8.0, GFR0 = 85)
  for (d in list(c(0.5, -21.81), c(1, -33.77), c(2, -42.66), c(4, -61.09))) {
    add("PD", sprintf("Dotinurad %g mg %% SUA change (wk 12)", d[1]), ahy_pct_change(hy, "dot", d[1]),
        d[2] - 5, d[2] + 5, "fitted", sprintf("Hosoya 2020: %.1f%%", d[2]))
  }
  t2 <- list(SUA0 = 5.5, GFR0 = 85)
  e <- ahy_pct_change(t2, "empa", 10) * 5.5 / 100
  add("PD", "Empagliflozin 10 mg SUA change (mg/dL), eGFR 85", e, -0.90, -0.64, "fitted", "Zhao 2018: -45.8 umol/L (-0.77 mg/dL)")
  e2 <- ahy_pct_change(list(SUA0 = 5.5, GFR0 = 45), "empa", 10) * 5.5 / 100
  add("PD", "Empagliflozin effect at eGFR 45 / eGFR 85", e2 / e, -0.05, 0.33, "held-out", "Zhao 2018: abolished at eGFR <60")
  ## ULT combination: dotinurad raises oxypurinol clearance
  c1 <- ahy_pct_change(hy, "allo", 300)
  o2 <- ahy_run(hy, ahy_regimen(list("allo", 300, 0, 85), list("dot", 2, 0, 85)), obs_times = 84 * 24)
  c2 <- 100 * (tail(o2$SUA, 1) / 8 - 1)
  add("PD", "Allopurinol + dotinurad 2 mg % change (more than either alone)", c2, -80, min(c1, -42.66) - 3, "held-out", "Day 2007: net greater hypouricaemia")
  ## lifestyle
  add("PD", "Stopping 1 drink/day, SUA change (mg/dL) at SUA 7.5",
      tail(ahy_run(list(ALC0 = 1, ALC1 = 0, LS_T = 0), NULL, obs_times = 60 * 24)$SUA, 1) - 7.5, -0.154, -0.066, "fitted", "Fukui 2024: -0.110 (-0.154 to -0.066)")
  add("PD", "+215 g/d hypercaloric fructose, SUA change (mg/dL) at SUA 5",
      tail(ahy_run(list(SUA0 = 5, FRU1 = 215, LS_T = 0), NULL, obs_times = 60 * 24)$SUA, 1) - 5, 0.26, 0.78, "fitted", "Wang 2012: +31 umol/L (15-47)")
  ## ABCG2: same SUA, renal overload
  a1 <- tail(ahy_run(list(), NULL, obs_times = 24)$UUE, 1)
  a2 <- tail(ahy_run(list(ABCG2_FN = 0.5), NULL, obs_times = 24)$UUE, 1)
  add("PD", "Urinary urate, ABCG2 50% vs 100% at equal SUA (ratio)", a2 / a1, 1.05, 2, "held-out", "Ichida 2012: ABCG2 dysfunction raises urinary urate")

  ## --- population trials ---
  if (!quick) {
    pop <- ahy_gout_pop()
    allo_dose <- function(r) if (r$GFR0 < 60) 200 else 300
    add("Trial", "CONFIRMS allopurinol 300/200: % <6 mg/dL", ahy_pct_target(pop, "allo", allo_dose, 168), 35, 49, "fitted", "Becker 2010: 42%")
    add("Trial", "CONFIRMS febuxostat 40: % <6 mg/dL", ahy_pct_target(pop, "feb", function(r) 40, 168), 38, 52, "fitted", "Becker 2010: 45%")
    add("Trial", "CONFIRMS febuxostat 80: % <6 mg/dL", ahy_pct_target(pop, "feb", function(r) 80, 168), 60, 74, "fitted", "Becker 2010: 67%")
    pop2 <- ahy_gout_pop(mean_sua = 9.8, seed = 12)
    add("Trial", "FACT febuxostat 120: % <6 mg/dL at last 3 monthly visits", ahy_pct_target(pop2, "feb", function(r) 120, c(308, 336, 364)), 54, 70, "held-out", "Becker 2005: 62%")
    add("Trial", "FACT febuxostat 80: % <6 mg/dL at last 3 monthly visits", ahy_pct_target(pop2, "feb", function(r) 80, c(308, 336, 364)), 45, 61, "held-out", "Becker 2005: 53%")
    add("Trial", "FACT allopurinol 300: % <6 mg/dL at last 3 monthly visits", ahy_pct_target(pop2, "allo", function(r) 300, c(308, 336, 364)), 13, 29, "held-out", "Becker 2005: 21%")
  }

  ## --- natural history of gout (Dalbeth 2018 IPD, 15-y cumulative incidence) ---
  bands <- list(c(4, 6, 1.1), c(6, 7, 2.9), c(7, 8, 7.0), c(8, 9, 15.3), c(9, 10, 28.2), c(10, 11, 49))
  for (b in bands) {
    v <- ahy_gout_band(b[1], b[2])
    add("Gout", sprintf("15-y gout incidence, SUA %g-%g (%%)", b[1], b[2]), v, b[3] / 1.6, b[3] * 1.6, "fitted",
        sprintf("Dalbeth 2018: %.1f%% (HR-derived except ends)", b[3]))
  }
  o <- ahy_run(list(SUA0 = 9.5), NULL, obs_times = 5 * 8766)
  add("Gout", "5-y gout incidence at SUA 9-10 (%)", tail(o$P_GOUT, 1), 5, 25, "held-out", "Campion 1987: 22% (>=9); Dalbeth 2018 cohort lower")
  o <- ahy_run(list(SUA0 = 8), NULL, obs_times = 8766 * c(1, 2))
  add("Gout", "Annual gout incidence at SUA 7-8.9 (%/y)", tail(diff(o$P_GOUT), 1), 0.2, 1.2, "held-out", "Campion 1987: 0.5%/y")
  ## tophus dissolution, FACT
  tp <- list(SUA0 = 9.8, GFR0 = 75, HU_YEARS = 20)
  f1 <- ahy_run(tp, ahy_regimen(list("feb", 80, 0, 365)), obs_times = 364 * 24)
  f0 <- ahy_run(tp, NULL, obs_times = 24)
  ar <- function(o) 100 * (1 - (tail(o$DEP, 1) / f0$DEP[1])^(2 / 3))
  add("Gout", "FACT febuxostat 80: tophus area reduction at 52 wk (%)", ar(f1), 70, 92, "fitted", "Becker 2005: median 83%")
  f2 <- ahy_run(tp, ahy_regimen(list("allo", 300, 0, 365)), obs_times = 364 * 24)
  add("Gout", "FACT allopurinol 300: tophus area reduction at 52 wk (%)", ar(f2), 30, 70, "held-out (expected miss)", "Becker 2005: median 50%")

  ## --- FEATHER (CKD 3, AHY, febuxostat vs placebo, 108 wk) ---
  fp <- list(SUA0 = 7.8, GFR0 = 45, KG0 = 0.47 - 0.18 * 1.8, HU_YEARS = 10)
  T <- 108 * 7
  pl <- ahy_run(fp, NULL, days = T, delta = 24)
  fb <- ahy_run(fp, ahy_regimen(list("feb", 10, 0, 28), list("feb", 20, 28, 28), list("feb", 40, 56, T - 56)), days = T, delta = 24)
  sl <- function(o) coef(lm(EGFR ~ YEAR, o[o$DAY >= 0, ]))[2]
  add("Kidney", "FEATHER placebo eGFR slope (mL/min/1.73m2/y)", sl(pl), -0.6, -0.35, "fitted", "Kimura 2018: -0.47 (background KG0 set)")
  add("Kidney", "FEATHER febuxostat - placebo slope difference", sl(fb) - sl(pl), -0.21, 1.62, "held-out", "Kimura 2018: 0.70 (-0.21 to 1.62)")
  add("Kidney", "FEATHER febuxostat on-treatment SUA (mg/dL)", mean(fb$SUA[fb$DAY > 84]), 3.5, 5.5, "held-out", "Kimura 2018: ~4.2")
  rr <- tail(fb$P_GOUT, 1) / tail(pl$P_GOUT, 1)
  add("Kidney", "FEATHER gouty arthritis risk ratio feb/placebo", rr, 0.036, 0.68, "fitted (bound on KMOB)", "Kimura 2018: 2/219 vs 13/222, RR 0.16 (95% CI ~0.04-0.68)")
  add("Kidney", "FEATHER placebo gouty arthritis over 108 wk (%)", tail(pl$P_GOUT, 1), 2.5, 10, "held-out (expected miss)", "Kimura 2018: 5.86%")
  ## CKD-FIX
  cp <- list(SUA0 = 8.2, GFR0 = 31.7, KG0 = 3.23 - 0.18 * 2.2)
  T <- 104 * 7
  pl <- ahy_run(cp, NULL, days = T)
  al <- ahy_run(cp, ahy_regimen(list("allo", 100, 0, 28), list("allo", 200, 28, 28), list("allo", 300, 56, T - 56)), days = T)
  add("Kidney", "CKD-FIX allopurinol - placebo slope difference", sl(al) - sl(pl), -1.18, 0.97, "held-out", "Badve 2020: -0.10 (-1.18 to 0.97)")

  ## --- BP ---
  g <- list(SUA0 = 5.6, GFR0 = 110, SBP0 = 128)
  o <- ahy_run(g, ahy_regimen(list("allo", 300, 0, 30)), obs_times = 29 * 24)
  add("BP", "Gaffo 2021 adults: allopurinol 300 SBP change vs placebo (mmHg)", tail(o$SBP, 1) - 128, -2.6, 1.9, "fitted", "Gaffo 2021: -1.39 vs -1.06 (SEM ~1.1)")
  fa <- list(SUA0 = 6.9, GFR0 = 120, SBP0 = 138, BW = 70, BETA_BP = 0.15)
  o <- ahy_run(fa, ahy_regimen(list("allo", 200, 0, 28)), obs_times = 27 * 24, ii = 12)
  add("BP", "Feig 2008 adolescents: model SBP change with ADULT beta (mmHg)", tail(o$SBP, 1) - 138, -9.3, -2.5, "held-out (expected miss)", "Feig 2008: -6.9 vs -2.0 placebo (diff -4.9)")

  ## --- CV ---
  ah <- list(SUA0 = 6.0, GFR0 = 70, SBP0 = 138, HCV0 = 0.0237)
  T <- round(4.8 * 365)
  uc <- ahy_run(ah, NULL, obs_times = T * 24)
  reg <- ahy_regimen(list("allo", 100, 0, 14), list("allo", 300, 14, 14), list("allo", 600, 28, T - 28))
  a0 <- ahy_run(ah, reg, obs_times = T * 24)
  a1 <- ahy_run(c(ah, list(PHI_CV = 1)), reg, obs_times = T * 24)
  hr <- function(a) tail(a$HCV, 1) / tail(uc$HCV, 1)
  add("CV", "ALL-HEART HR, causal share 0 (default)", hr(a0), 0.89, 1.21, "held-out", "Mackenzie 2022: HR 1.04 (0.89-1.21)")
  add("CV", "ALL-HEART HR if observational association were causal: must fall OUTSIDE the trial CI", hr(a1), 0.89, 1.21, "falsifier", "Mackenzie 2022: HR 1.04 (0.89-1.21)")
  fr <- list(SUA0 = 7.9, GFR0 = 60, SBP0 = 136, HCV0 = 0.03)
  T <- 3 * 365
  n0 <- ahy_run(fr, NULL, obs_times = T * 24)
  n1 <- ahy_run(fr, ahy_regimen(list("feb", 10, 0, 28), list("feb", 20, 28, 28), list("feb", 40, 56, T - 56)), obs_times = T * 24)
  add("CV", "FREED composite HR (model: CV part only, causal share 0)", tail(n1$HCV, 1) / tail(n0$HCV, 1), 0.59, 0.95, "held-out (expected miss)", "Kojima 2019: HR 0.75 (0.59-0.95), driven by 'renal impairment'")

  out <- do.call(rbind, res)
  if (write) write.csv(out, "ahy_calibration.csv", row.names = FALSE)
  out
}

## ---------------------------------------------------------------------------
## Script entry point
## ---------------------------------------------------------------------------
if (sys.nframe() == 0L) {
  t0 <- Sys.time()
  sc <- ahy_scenarios()
  sm <- ahy_scenario_summary(sc)
  write.csv(sm, "ahy_scenarios.csv", row.names = FALSE)
  cat("\n=== Scenario summary (5 years) ===\n"); print(as.data.frame(sm), row.names = FALSE)
  v <- ahy_validate()
  cat("\n=== Validation ===\n")
  print(v[, c("area", "target", "model", "lower", "upper", "pass", "type")], row.names = FALSE)
  cat(sprintf("\n%d/%d checks pass (%.1f min)\n", sum(v$pass), nrow(v), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
