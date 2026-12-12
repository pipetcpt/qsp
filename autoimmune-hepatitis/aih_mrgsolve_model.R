## =============================================================================
## Autoimmune hepatitis (AIH) — QSP model v2.0 (mrgsolve)
## 자가면역 간염 정량적 시스템 약리학 모델
##
## v1.0 (2026-06-18) did not compile (`capture` declared after C++ code in
## $TABLE), its rituximab doses crashed (rate = -2 with no duration), its time
## base was hours while every disease rate was per day (untreated Th1 x4.8 and
## IgG 72 g/L within 24 h, then frozen), the prednisolone taper was defined but
## never used, low TPMT activity *reduced* 6-TGN, and no treatment reached
## biochemical remission. v2 is a rebuild; see aih_validation_report.md.
##
## Time unit: DAY. Drugs in mg and mg/L; 6-TGN in pmol/8x10^8 RBC; ALT/AST in
## U/L (ULN 40); IgG in g/L (ULN 16); fibrosis on a continuous 0-4 (METAVIR-like)
## scale; liver stiffness in kPa.
##
## ODE states (26)
##   PK  : PG PC (prednisolone gut/central) · BG BC (budesonide gut/systemic) ·
##         GCE GCS (hepatic and systemic glucocorticoid effect compartments) ·
##         AG MP TGN (azathioprine gut -> 6-MP -> RBC 6-TGN) · MG MPA (MMF -> MPA) ·
##         R1 R2 (rituximab central/peripheral)
##   PD  : AT (liver-infiltrating autoreactive T cells) · TM (tissue-resident
##         memory T cells, reseed AT; why remission relapses off drug) · TR (Tregs) · BN (CD20+ B
##         cells, % normal) · PCL (IgG-secreting plasma cells) · AAB (autoantibody
##         titre) · IGG (serum IgG) · INF (necro-inflammatory activity) · HEP
##         (functional hepatocyte mass) · ALT · AST · HSC (activated stellate cells)
##         · FIB (fibrosis stage)
##
## Run `Rscript aih_mrgsolve_model.R` to compile, run every scenario and the
## calibration suite, and write aih_calibration.csv / aih_scenarios.csv /
## aih_validation_output.txt.
## =============================================================================

suppressPackageStartupMessages(library(mrgsolve))

aih_code <- '
$PROB Autoimmune hepatitis QSP v2.0 (time = days)

$PARAM @annotated
// ---- patient ---------------------------------------------------------------
WT     : 70     : body weight (kg)
DRV    : 1      : autoreactive drive (antigen presentation, HLA-DR3/DR4 risk) (-)
TH     : 0.0015 : activation threshold of autoreactive T-cell expansion (-)
GS     : 1      : steroid insensitivity (multiplier on GC EC50) (-)
AS     : 1      : 6-TGN insensitivity (multiplier on TGN EC50) (-)
MS     : 1      : MPA insensitivity (multiplier on MPA EC50) (-)
TPMT   : 1      : TPMT activity (1 wild type, 0.5 heterozygous, 0.05 deficient)
KHI    : 0.042  : hepatocyte death per unit necro-inflammatory activity (1/d)
GI     : 1      : IgG gain per unit plasma-cell activity (-)
WB     : 0.35   : share of T-cell help that depends on B cells as APCs (-)
FREEZE : 0      : 1 = hold fibrosis constant (burn-in to the untreated state)
// ---- prednisolone (prednisone given as prednisolone equivalents) ----------
KAP    : 36     : absorption rate (1/d; ka 1.5/h)
FP     : 0.85   : bioavailability of prednisolone from prednisone
CLP    : 240    : clearance (L/d; 10 L/h; Rose 1981)
VP     : 50     : volume (L) -> t1/2 3.5 h
// ---- budesonide -----------------------------------------------------------
KAB    : 24     : absorption rate (1/d)
FB     : 0.12   : systemic availability (9-21 %; x2.5 in cirrhosis, Edsbacker 2004)
CLB    : 2000   : systemic clearance (L/d; 83 L/h)
VB     : 300    : volume (L) -> t1/2 2.5 h
QH     : 2160   : hepatic blood flow (L/d; 90 L/h)
POTB   : 25     : GR potency of budesonide per mg/L relative to prednisolone (fitted, Manns 2010)
// ---- glucocorticoid PD ----------------------------------------------------
KE0    : 2      : effect-compartment rate (1/d; genomic delay)
GC50   : 0.15   : prednisolone-equivalent concentration for half-maximal GC effect (mg/L)
ETG    : 0.50   : max GC inhibition of autoreactive T-cell expansion
EIG    : 0.90   : max GC inhibition of hepatic necro-inflammation (fast)
GI50   : 0.03   : prednisolone-eq concentration for half-maximal anti-inflammatory effect (mg/L)
EAPO   : 0.2    : GC-induced increase in effector T-cell loss at full effect
// ---- azathioprine -> 6-MP -> 6-TGN ----------------------------------------
KAA    : 36     : AZA absorption and conversion (1/d)
FA     : 0.26   : 6-MP mg per mg AZA reaching the circulation (0.55 molar x 0.47)
K6     : 12     : 6-MP elimination (1/d; t1/2 1.4 h)
HG     : 0.05   : relative flux 6-MP -> HPRT -> 6-TGN
MGP    : 0.90   : relative flux 6-MP -> TPMT -> 6-MMP (scaled by TPMT)
XO     : 0.05   : relative flux 6-MP -> xanthine oxidase
KTGS   : 13.6   : RBC 6-TGN formed per mg 6-MP through HPRT (pmol/8e8 RBC per mg)
KTGE   : 0.099  : RBC 6-TGN elimination (1/d; t1/2 7 d)
EAZ    : 0.70   : max 6-TGN inhibition of T-cell expansion
TG50   : 200    : 6-TGN for half-maximal effect (pmol/8e8 RBC; Dhaliwal 2012)
// ---- MMF -> MPA -----------------------------------------------------------
KAM    : 24     : absorption + hydrolysis (1/d)
FM     : 0.695  : MPA mg per mg MMF (0.739 molar x 0.94)
CLM    : 408    : MPA clearance (L/d; 17 L/h)
VM     : 400    : apparent volume incl. enterohepatic cycling (L) -> t1/2 16 h
EMM    : 0.55   : max MPA inhibition of lymphocyte proliferation
MP50   : 1.5    : MPA concentration for half-maximal effect (mg/L)
// ---- rituximab ------------------------------------------------------------
CLR    : 0.30   : linear clearance (L/d; Ng 2005)
V1R    : 3.1    : central volume (L)
QR     : 0.5    : inter-compartmental clearance (L/d)
V2R    : 3.5    : peripheral volume (L)
KKILL  : 1.5    : max B-cell depletion rate (1/d)
RC50   : 1.0    : rituximab for half-maximal depletion (mg/L)
KBR    : 0.012  : B-cell repopulation rate (1/d)
// ---- autoimmunity ---------------------------------------------------------
S0     : 0.000001: de novo seeding of autoreactive T cells (1/d)
RAT    : 0.06   : max expansion rate of autoreactive T cells (1/d)
KAT    : 0.025  : basal loss of autoreactive T cells (1/d)
KREG   : 0.5    : Treg-mediated loss per unit Treg (-)
KC     : 0.027  : crowding (niche) loss (1/d)
KMD    : 0.00095: memory T-cell formation/decay (1/d; t1/2 2 y)
KMS    : 0.0002 : reseeding of effector T cells from memory (1/d)
KTR    : 0.1    : Treg turnover (1/d)
TR0    : 1      : Treg level without inflammation (-)
KPC    : 0.03   : plasma-cell turnover (1/d)
KIG    : 0.033  : IgG catabolism (1/d; t1/2 21 d)
IGGN   : 11     : IgG without autoimmune hypergammaglobulinaemia (g/L)
// ---- liver ----------------------------------------------------------------
KIN    : 0.5    : necro-inflammation turnover (1/d)
WAB    : 0.1    : share of injury driven by antibody/complement and NK cells (-)
KH0    : 0.003  : normal hepatocyte turnover (1/d)
RH     : 0.25   : max regenerative rate (1/d)
FIBH   : 0.06   : loss of regenerative capacity per fibrosis stage (-)
ALTN   : 22     : ALT at normal hepatocyte turnover (U/L)
ASTN   : 22     : AST at normal hepatocyte turnover (U/L)
RAS    : 0.7    : AST released per ALT unit (AST/ALT ratio in hepatitis)
KALT   : 0.35   : ALT elimination (1/d; t1/2 47 h)
KAST   : 1.0    : AST elimination (1/d; t1/2 17 h)
KHS    : 0.05   : stellate-cell activation/deactivation (1/d)
HS0    : 0.02   : activated stellate cells without inflammation (-)
KF     : 0.004  : fibrogenesis per activated stellate unit (stage/d)
FMAX   : 4.6    : fibrosis ceiling (stage)
KFR    : 0.0006 : fibrolysis (1/d)
HSR    : 0.1    : stellate activity halving fibrolysis (-)

$CMT @annotated
PG  : prednisolone gut (mg)
PC  : prednisolone central (mg)
BG  : budesonide gut (mg)
BC  : budesonide systemic (mg)
GCE : hepatic glucocorticoid effect compartment (prednisolone-eq mg/L)
GCS : systemic glucocorticoid effect compartment (prednisolone-eq mg/L)
AG  : azathioprine gut (mg)
MP  : 6-mercaptopurine (mg)
TGN : RBC 6-thioguanine nucleotides (pmol/8e8 RBC)
MG  : MMF gut (mg)
MPA : mycophenolic acid (mg)
R1  : rituximab central (mg)
R2  : rituximab peripheral (mg)
AT  : liver-infiltrating autoreactive T cells (rel. to untreated)
TM  : autoreactive tissue-resident memory T cells (rel.)
TR  : regulatory T cells (rel.)
BN  : CD20+ B cells (% normal)
PCL : IgG-secreting plasma-cell activity (rel.)
AAB : autoantibody titre (rel.)
IGG : serum IgG (g/L)
INF : hepatic necro-inflammatory activity (rel.)
HEP : functional hepatocyte mass (fraction of normal)
ALT : serum ALT (U/L)
AST : serum AST (U/L)
HSC : activated hepatic stellate cells (rel.)
FIB : fibrosis stage (0-4)

$ODE
// ---- PK -------------------------------------------------------------------
double CP   = PC / VP;
double CB   = BC / VB;
double CBP  = KAB * BG / QH;                 // portal budesonide increment
double CLIV = CP + POTB * (CB + CBP);        // liver sees portal + systemic
double CSYS = CP + POTB * CB;
dxdt_PG  = -KAP * PG;
dxdt_PC  =  FP * KAP * PG - CLP * CP;
dxdt_BG  = -KAB * BG;
dxdt_BC  =  FB * KAB * BG - CLB * CB;
dxdt_GCE =  KE0 * (CLIV - GCE);
dxdt_GCS =  KE0 * (CSYS - GCS);

double FH = HG / (HG + MGP * TPMT + XO);
dxdt_AG  = -KAA * AG;
dxdt_MP  =  FA * KAA * AG - K6 * MP;
dxdt_TGN =  KTGS * FH * K6 * MP - KTGE * TGN;

double CM = MPA / VM;
dxdt_MG  = -KAM * MG;
dxdt_MPA =  FM * KAM * MG - CLM * CM;

double CR = R1 / V1R;
dxdt_R1  = -CLR * CR - QR * CR + QR * R2 / V2R;
dxdt_R2  =  QR * CR - QR * R2 / V2R;

// ---- drug effects ---------------------------------------------------------
double EGC  = GCE / (GC50 * GS + GCE);
double EAZA = EAZ * TGN / (TG50 * AS + TGN);
double EMPA = EMM * CM / (MP50 * MS + CM);
double ET   = ETG * EGC;
double EI   = EIG * GCE / (GI50 * GS + GCE);
double PROL = (1 - ET) * (1 - EAZA) * (1 - EMPA);
double APC  = 1 - WB + WB * BN / 100.0;

// ---- autoimmunity ---------------------------------------------------------
double ATp  = AT > 0 ? AT : 0;
double EXPN = RAT * DRV * PROL * APC * ATp * ATp * ATp / (TH * TH + ATp * ATp);
dxdt_AT  = S0 + KMS * TM + EXPN - KAT * (1 + KREG * TR + EAPO * EGC) * AT - KC * ATp * AT;
dxdt_TM  = KMD * (AT - TM);
dxdt_TR  = KTR * (TR0 * (1 + 0.4 * EGC) / (1 + 0.5 * INF) - TR);
dxdt_BN  = KBR * (100 - BN) - KKILL * CR / (RC50 + CR) * BN;
dxdt_PCL = KPC * (AT * (0.4 + 0.6 * BN / 100.0) * (1 - 0.9 * EMPA) * (1 - 0.3 * EGC) - PCL);
dxdt_AAB = KIG * (PCL - AAB);
dxdt_IGG = KIG * (IGGN * (1 + GI * PCL) - IGG);

// ---- liver ----------------------------------------------------------------
double INFT = (1 - EI) * ((1 - WAB) * AT + WAB * AAB);
dxdt_INF = KIN * (INFT - INF);
double KD   = KH0 + KHI * INF;
double HMAX = (1 - FIBH * FIB) / (1 - KH0 / RH);
dxdt_HEP = RH * HEP * (1 - HEP / HMAX) - KD * HEP;
double FLUX = KD * HEP / KH0;               // hepatocyte death relative to normal
dxdt_ALT = KALT * (ALTN * FLUX - ALT);
dxdt_AST = KAST * (ASTN * (1 + RAS * (FLUX - 1)) * (1 + 0.1 * FIB) - AST);
dxdt_HSC = KHS * (INF + HS0 - HSC);
dxdt_FIB = (1 - FREEZE) * (KF * HSC * (FMAX - FIB) / FMAX - KFR * FIB / (1 + HSC / HSR));

$TABLE
capture C_PRED = CP;
capture C_BUD  = CB * 1000;                 // ug/L
capture C_LIVGC = CLIV;
capture C_SYSGC = CSYS;
capture C_MPA  = CM;
capture C_RTX  = CR;
capture E_GC   = EGC;
capture E_AZA  = EAZA;
capture E_MPA  = EMPA;
capture SUPPR  = 1 - PROL;
capture ALT_X  = ALT / 40.0;
capture AST_X  = AST / 40.0;
capture IGG_X  = IGG / 16.0;
capture LSM    = 4.5 * exp(0.36 * FIB) * (1 + 0.25 * INF);
capture BILI   = 0.6 + 8.0 * pow(fmax(0.0, 0.8 - HEP), 1.5);
capture ALB    = 4.4 * fmin(1.0, 0.35 + 0.65 * HEP / 0.95);
capture CBR    = (ALT < 40 && AST < 40 && IGG < 16) ? 1 : 0;
capture GCSE   = GCS / (GC50 + GCS);         // systemic GC exposure index (side effects)
'

.aih_cache <- new.env()
aih_model <- function() {
  if (is.null(.aih_cache$mod)) {
    m <- mrgsolve::mcode("aih_v2", aih_code, quiet = TRUE)
    ## default initial state = healthy liver (disease states are set by aih_steady())
    .aih_cache$mod <- mrgsolve::init(m, list(TR = 1, BN = 100, HEP = 1, ALT = 22, AST = 22, IGG = 11, HSC = 0.02))
  }
  .aih_cache$mod
}
STATE_NAMES <- c("PG","PC","BG","BC","GCE","GCS","AG","MP","TGN","MG","MPA","R1","R2",
                 "AT","TM","TR","BN","PCL","AAB","IGG","INF","HEP","ALT","AST","HSC","FIB")

## =============================================================================
## Regimens. Oral drugs are given by default as zero-order daily input over each
## dose step (rate = mg/day into the gut), which reproduces the daily-average
## exposure that drives the slow PD; `bolus = TRUE` gives once-daily doses for
## the PK tab.
## =============================================================================
.cmb <- function(lst) {
  lst <- Filter(Negate(is.null), lst)
  if (!length(lst)) return(NULL)
  Reduce(function(a, b) c(a, b), lst)
}
.step <- function(t0, mg, days, cmt, bolus = FALSE) {
  if (mg <= 0 || days <= 0) return(NULL)
  if (bolus) mrgsolve::ev(time = t0, amt = mg, cmt = cmt, ii = 1, addl = max(0, round(days) - 1))
  else mrgsolve::ev(time = t0, amt = mg * days, rate = mg, cmt = cmt)
}
.sched <- function(t0, tab, cmt, bolus = FALSE) {
  st <- t0 + c(0, cumsum(tab$days))[seq_len(nrow(tab))]
  .cmb(lapply(seq_len(nrow(tab)), function(i) .step(st[i], tab$mg[i], tab$days[i], cmt, bolus)))
}
## prednisolone schedules (mg/day, days)
aih_pred_tab <- function(type = c("easl", "manns", "mono", "maint"), total = 1095, maint = 5) {
  type <- match.arg(type)
  tab <- switch(type,
    easl  = data.frame(mg = c(40, 30, 25, 20, 15, 12.5, 10, 7.5), days = c(14, 7, 7, 14, 14, 28, 98, 182)),
    manns = data.frame(mg = c(40, 30, 20, 15, 10), days = c(14, 7, 21, 14, 126)),
    mono  = data.frame(mg = c(60, 40, 30, 25, 20, 15), days = c(7, 7, 14, 14, 56, 84)),
    maint = data.frame(mg = maint, days = total))
  used <- sum(tab$days)
  if (type != "maint" && total > used && maint > 0) tab <- rbind(tab, data.frame(mg = maint, days = total - used))
  if (type != "maint" && total < used) { cs <- cumsum(tab$days); k <- which(cs >= total)[1]
    tab <- tab[seq_len(k), ]; tab$days[k] <- total - c(0, cs)[k] }
  tab
}
aih_pred <- function(t0 = 0, type = "easl", total = 1095, maint = 5, bolus = FALSE)
  .sched(t0, aih_pred_tab(type, total, maint), "PG", bolus)
aih_bud <- function(t0 = 0, total = 365, full_days = 84, bolus = FALSE)
  .sched(t0, data.frame(mg = c(9, 6), days = c(min(full_days, total), max(0, total - full_days))), "BG", bolus)
aih_aza <- function(t0 = 14, mgkg = 1.5, wt = 70, total = 1095, bolus = FALSE) {
  tgt <- round(mgkg * wt / 25) * 25
  .sched(t0, data.frame(mg = c(50, tgt), days = c(14, max(0, total - 14))), "AG", bolus)
}
aih_mmf <- function(t0 = 0, g = 2, total = 1095, bolus = FALSE)
  .sched(t0, data.frame(mg = c(1000, g * 1000), days = c(14, max(0, total - 14))), "MG", bolus)
aih_rtx <- function(t0 = 0, mg = 1000, n = 2, interval = 14)
  mrgsolve::ev(time = t0 + (seq_len(n) - 1) * interval, amt = mg, rate = mg * 6, cmt = "R1")  # 4-h infusion

## =============================================================================
## Simulation helpers
## =============================================================================
aih_run <- function(par = list(), events = NULL, init = NULL, end = 365, delta = 1, add = numeric(0)) {
  m <- aih_model()
  par <- par[!duplicated(names(par), fromLast = TRUE)]
  if (length(par)) m <- mrgsolve::param(m, par[names(par) %in% names(mrgsolve::param(m))])
  if (!is.null(init)) m <- mrgsolve::init(m, as.list(init))
  tg <- sort(unique(c(seq(0, end, by = delta), add)))
  out <- if (is.null(events)) mrgsolve::mrgsim(m, tgrid = tg, end = -1, obsonly = TRUE)
         else mrgsolve::mrgsim(m, events = events, tgrid = tg, end = -1, obsonly = TRUE)
  as.data.frame(out)
}
aih_seed <- function(fib = 2) {
  s <- setNames(rep(0, length(STATE_NAMES)), STATE_NAMES)
  s[c("AT","TM","TR","BN","PCL","AAB","IGG","INF","HEP","ALT","AST","HSC","FIB")] <-
    c(1, 1, 0.7, 100, 1, 1, 22, 1, 0.85, 300, 220, 1, fib)
  s
}
## untreated disease state with fibrosis held at `fib`
aih_steady <- function(par = list(), fib = 2, burn = 3000, seed = aih_seed(fib)) {
  seed["FIB"] <- fib
  o <- aih_run(par = c(par, FREEZE = 1), init = seed, end = burn, delta = burn)
  unlist(o[nrow(o), STATE_NAMES])
}
aih_healthy <- function(par = list()) {
  s <- setNames(rep(0, length(STATE_NAMES)), STATE_NAMES)
  s[c("AT","TM","TR","BN","PCL","AAB","IGG","INF","HEP","ALT","AST","HSC","FIB")] <-
    c(1e-5, 0, 1, 100, 1e-5, 1e-5, 11, 1e-5, 1, 22, 22, 0.02, 0.2)
  o <- aih_run(par = c(par, FREEZE = 0), init = s, end = 5000, delta = 5000)
  unlist(o[nrow(o), STATE_NAMES])
}
aih_ref_par <- function() list(DRV = 1, TH = 0.0015, GS = 1, AS = 1, MS = 1, TPMT = 1, KHI = 0.042, GI = 1, WT = 70)

## =============================================================================
## Virtual population (treatment-naive AIH at diagnosis)
##   DRV / KHI   disease activity -> ALT spread (median ~7x ULN)
##   TH          activation threshold -> durable vs relapsing remission
##   GS AS MS    steroid / 6-TGN / MPA sensitivity
##   TPMT        89 % wild type, 10.7 % heterozygous, 0.3 % deficient
##   KTGS CLM    6-TGN formation and MPA clearance variability
##   FIB0        fibrosis at diagnosis: ~30 % cirrhosis in unselected cohorts
## =============================================================================
aih_vpop <- function(n = 400, seed = 2010, cirrhosis = c("mixed", "none")) {
  cirrhosis <- match.arg(cirrhosis)
  set.seed(seed)
  ln <- function(med, sd) med * exp(rnorm(n, 0, sd))
  u <- runif(n)
  fib0 <- if (cirrhosis == "none") runif(n, 0.3, 3.3)
          else ifelse(runif(n) < 0.3, runif(n, 3.6, 4.4), runif(n, 0.3, 3.3))
  data.frame(ID = seq_len(n), WT = pmin(pmax(rnorm(n, 70, 12), 45), 115),
             DRV = ln(1, 0.25), TH = ln(0.0015, 0.9), GS = ln(1, 0.9), AS = ln(1, 0.8), MS = ln(1, 0.5),
             TPMT = ifelse(u < 0.003, 0.05, ifelse(u < 0.11, 0.5, 1)),
             KTGS = ln(13.6, 0.35), CLM = ln(408, 0.3),
             KHI = ln(0.042, 0.45), GI = ln(1, 0.45), FIB0 = fib0)
}
aih_pop_steady <- function(pop, burn = 3000, active_only = TRUE) {
  seed <- aih_seed(2)
  id <- pop
  for (s in STATE_NAMES) id[[paste0(s, "_0")]] <- seed[[s]]
  id$FIB_0 <- pop$FIB0
  id$FREEZE <- 1
  m <- aih_model()
  o <- as.data.frame(mrgsolve::mrgsim(m, idata = id, end = burn, delta = burn, obsonly = TRUE))
  o <- o[o$time == burn, ]
  for (s in STATE_NAMES) id[[paste0(s, "_0")]] <- o[[s]][match(id$ID, o$ID)]
  id$FREEZE <- 0
  id$ALT0 <- id$ALT_0; id$AST0 <- id$AST_0; id$IGG0 <- id$IGG_0
  ## diagnosis requires active disease: ALT > 2 x ULN (inclusion criterion of Manns
  ## 2010); low-drive parameter sets that settle in the tolerant state are dropped
  if (active_only) id <- id[id$ALT0 > 80, ]
  id
}
## simulate a population; ev_fun(row) returns an ev object (or NULL)
aih_sim_pop <- function(id, ev_fun = NULL, end = 365, delta = 1, par = list(), add = numeric(0)) {
  m <- aih_model(); if (length(par)) m <- mrgsolve::param(m, par)
  tg <- sort(unique(c(seq(0, end, by = delta), add)))
  evs <- if (is.null(ev_fun)) list() else lapply(seq_len(nrow(id)), function(i) {
    e <- ev_fun(id[i, ]); if (is.null(e)) return(NULL)
    d <- as.data.frame(e); d$ID <- id$ID[i]; d })
  evs <- Filter(Negate(is.null), evs)
  if (!length(evs))
    return(as.data.frame(mrgsolve::mrgsim(m, idata = id, tgrid = tg, end = -1, obsonly = TRUE)))
  evd <- do.call(rbind, lapply(evs, function(d) {
    for (nm in c("time","cmt","amt","rate","ii","addl","evid")) if (is.null(d[[nm]])) d[[nm]] <- 0
    d[, c("ID","time","cmt","amt","rate","ii","addl","evid")] }))
  evd$evid[evd$evid == 0] <- 1
  if (is.character(evd$cmt)) evd$cmt <- match(evd$cmt, STATE_NAMES)
  evd <- evd[order(evd$ID, evd$time), ]
  as.data.frame(mrgsolve::mrgsim(m, data = evd, idata = id, tgrid = tg, end = -1, obsonly = TRUE,
                                  carry_out = character(0)))
}
## carry the end state of one population run into the next as *_0 columns
aih_carry <- function(id, sim, t) {
  o <- sim[sim$time == t, ]
  for (s in STATE_NAMES) id[[paste0(s, "_0")]] <- o[[s]][match(id$ID, o$ID)]
  id
}

## =============================================================================
## Endpoints (IAIHG; Pape 2022)
##   complete biochemical response (CBR): ALT and AST <= ULN (40 U/L) and IgG <= 16 g/L
##   Manns 2010 endpoint: ALT and AST normal; CAMARO endpoint: ALT and IgG normal
##   loss of remission requiring retreatment: ALT > 2 x ULN (van Gerven 2013 used
##   ALT > 3 x ULN for relapse plus "rising ALT" for loss of remission)
## =============================================================================
.atv <- function(s, t, v) { x <- s[s$time == t, ]; x[[v]][order(x$ID)] }
.first_time <- function(sim, cond_fun, t0) {
  s <- sim[sim$time >= t0, ]; s <- s[order(s$ID, s$time), ]
  hit <- cond_fun(s)
  tapply(ifelse(hit, s$time - t0, NA), s$ID, function(x) if (all(is.na(x))) Inf else min(x, na.rm = TRUE))
}

## first-line induction trials -------------------------------------------------
aih_trial_induction <- function(id, arm = c("pred_aza_manns", "bud_aza", "pred_aza_easl", "pred_mmf",
                                            "pred_mono", "aza_mono", "untreated"), end = 182, aza_stop = 0) {
  arm <- match.arg(arm)
  ## aza_stop: share of patients who stop azathioprine for adverse events at week 6
  ## (CAMARO: 8/31 = 25.8 % in the azathioprine arm); prednisolone continues.
  if (aza_stop > 0) { set.seed(31); stop_id <- id$ID[runif(nrow(id)) < aza_stop] } else stop_id <- integer(0)
  aza_days <- function(r) if (r$ID %in% stop_id) 42 else end
  f <- switch(arm,
    pred_aza_manns = function(r) .cmb(list(aih_pred(0, "manns", end, 10), aih_aza(14, 1.5, r$WT, end))),
    bud_aza        = function(r) .cmb(list(aih_bud(0, end), aih_aza(14, 1.5, r$WT, end))),
    pred_aza_easl  = function(r) .cmb(list(aih_pred(0, "easl", end, 5), aih_aza(14, 1.5, r$WT, aza_days(r) - 14))),
    pred_mmf       = function(r) .cmb(list(aih_pred(0, "easl", end, 5), aih_mmf(0, 2, end))),
    pred_mono      = function(r) aih_pred(0, "mono", end, 10),
    aza_mono       = function(r) aih_aza(0, 2, r$WT, end),
    untreated      = NULL)
  aih_sim_pop(id, f, end = end, delta = 7)
}
.rate <- function(x) mean(x) * 100

## long-term maintenance and withdrawal ---------------------------------------
## (1) induction with prednisolone + AZA for `ind` days; (2) patients in CBR at
## every monthly check during the last `stable` days are "in remission";
## (3) maintenance arms from there.
aih_remission_cohort <- function(id, ind = 1095, stable = 730, aza_mgkg = 1.5, pred_maint = 5, keep_pred = TRUE) {
  f <- function(r) .cmb(list(aih_pred(0, "easl", if (keep_pred) ind else 545, pred_maint),
                             aih_aza(14, aza_mgkg, r$WT, ind)))
  s <- aih_sim_pop(id, f, end = ind, delta = 30.4375 / 1, add = ind)
  chk <- s[s$time >= ind - stable, ]
  ok <- tapply(chk$CBR == 1, chk$ID, all)
  list(id = aih_carry(id, s, ind)[id$ID %in% as.integer(names(ok)[ok]), ], sim = s,
       frac = mean(ok))
}
aih_trial_maint <- function(rid, arm = c("withdraw_all", "aza2_alone", "pred_aza", "pred_no_aza"),
                            end = 1095, pred_mg = 5) {
  arm <- match.arg(arm)
  f <- switch(arm,
    withdraw_all = function(r) .cmb(list(aih_pred(0, "maint", 42, pred_mg / 2), aih_aza(0, 0.75, r$WT, 56))),
    aza2_alone   = function(r) .cmb(list(aih_pred(0, "maint", 56, pred_mg / 2), aih_aza(0, 2, r$WT, end))),
    pred_aza     = function(r) .cmb(list(aih_pred(0, "maint", end, pred_mg), aih_aza(0, 1, r$WT, end))),
    pred_no_aza  = function(r) aih_pred(0, "maint", end, pred_mg))
  aih_sim_pop(rid, f, end = end, delta = 7)
}
.relapse_cdf <- function(sim, years, thr = 80) {
  tt <- .first_time(sim, function(s) s$ALT > thr, 0)
  sapply(years, function(y) mean(tt <= y * 365.25) * 100)
}

## =============================================================================
## Reference-patient scenarios
## =============================================================================
aih_scenario_defs <- function() data.frame(
  sid = 1:10,
  scenario = c("Untreated", "Prednisolone monotherapy (60 mg taper -> 20 mg, Soloway 1972)",
               "Prednisolone + azathioprine (EASL standard)", "Budesonide + azathioprine (non-cirrhotic)",
               "Prednisolone + MMF 2 g/d (CAMARO)", "Pred + AZA, all drugs withdrawn after 2 y remission",
               "Pred + AZA, then AZA 2 mg/kg monotherapy from 1 y", "Steroid-refractory (GS x5): pred + AZA, rituximab 1 g x2 at 6 mo",
               "TPMT heterozygote on pred + AZA 2 mg/kg", "Cirrhosis: budesonide + AZA (systemic F x2.5)"),
  stringsAsFactors = FALSE)
aih_scenario_events <- function(sid, wt = 70, end = 1095) {
  switch(as.character(sid),
    "1" = NULL,
    "2" = aih_pred(0, "mono", end, 20),
    "3" = .cmb(list(aih_pred(0, "easl", end, 5), aih_aza(14, 1.5, wt, end))),
    "4" = .cmb(list(aih_bud(0, end), aih_aza(14, 1.5, wt, end))),
    "5" = .cmb(list(aih_pred(0, "easl", end, 5), aih_mmf(0, 2, end))),
    "6" = .cmb(list(aih_pred(0, "easl", 730, 5), aih_aza(14, 1.5, wt, 730))),
    "7" = .cmb(list(aih_pred(0, "easl", 365, 5), aih_aza(14, 1.5, wt, 365), aih_aza(365, 2, wt, end - 365))),
    "8" = .cmb(list(aih_pred(0, "easl", end, 10), aih_aza(14, 1.5, wt, end), aih_rtx(182))),
    "9" = .cmb(list(aih_pred(0, "easl", end, 5), aih_aza(14, 2, wt, end))),
    "10" = .cmb(list(aih_bud(0, end), aih_aza(14, 1.5, wt, end))))
}
aih_scenario_par <- function(sid) {
  p <- aih_ref_par()
  if (sid == 8) p$GS <- 5
  if (sid == 9) p$TPMT <- 0.5
  if (sid == 10) p$FB <- 0.30
  p
}
aih_scenario_fib <- function(sid) if (sid == 10) 4 else 2
aih_scenario_run <- function(sid, end = 1095, delta = 1) {
  p <- aih_scenario_par(sid)
  x0 <- aih_steady(p, fib = aih_scenario_fib(sid))
  o <- aih_run(p, events = aih_scenario_events(sid, p$WT, end), init = x0, end = end, delta = delta)
  o$sid <- sid; o$scenario <- aih_scenario_defs()$scenario[sid]; o
}
aih_scenarios <- function(end = 1095, delta = 1)
  do.call(rbind, lapply(aih_scenario_defs()$sid, aih_scenario_run, end = end, delta = delta))
aih_scenario_summary <- function(sc = aih_scenarios()) {
  do.call(rbind, lapply(split(sc, sc$sid), function(s) {
    at <- function(t, v) s[[v]][which.min(abs(s$time - t))]
    cbr_t <- s$time[s$CBR == 1]
    data.frame(sid = s$sid[1], scenario = s$scenario[1],
               ALT_0 = round(at(0, "ALT")), ALT_w4 = round(at(28, "ALT")), ALT_m6 = round(at(182, "ALT")),
               ALT_m12 = round(at(365, "ALT")), ALT_m36 = round(at(1095, "ALT")),
               IgG_0 = round(at(0, "IGG"), 1), IgG_m6 = round(at(182, "IGG"), 1),
               first_CBR_day = if (length(cbr_t)) min(cbr_t) else NA,
               CBR_m6 = at(182, "CBR"), CBR_m36 = at(1095, "CBR"),
               TGN_m6 = round(at(182, "TGN")), Fib_0 = round(at(0, "FIB"), 2), Fib_m36 = round(at(1095, "FIB"), 2),
               LSM_0 = round(at(0, "LSM"), 1), LSM_m36 = round(at(1095, "LSM"), 1),
               GC_systemic_m3 = round(at(91, "GCSE"), 2), stringsAsFactors = FALSE)
  }))
}

## =============================================================================
## Calibration and validation suite
## =============================================================================
aih_validate <- function(write = TRUE, path = NULL, n = 400) {
  if (is.null(path)) path <- if (file.exists("aih_mrgsolve_model.R")) "." else "autoimmune-hepatitis"
  res <- list()
  add <- function(area, target, model, lower, upper, type, source)
    res[[length(res) + 1]] <<- data.frame(area = area, target = target, model = signif(model, 3), lower = lower,
                                          upper = upper, pass = is.finite(model) && model >= lower && model <= upper,
                                          type = type, source = source, stringsAsFactors = FALSE)
  rp <- aih_ref_par()
  ## ---- structural -----------------------------------------------------------
  x0 <- aih_steady(rp, 2)
  u <- aih_run(c(rp, FREEZE = 1), init = x0, end = 730, delta = 730)
  add("Structural", "Untreated disease state is a fixed point (max |change| of AT, ALT, IgG over 2 y, %)",
      100 * max(abs(c(u$AT[2] / u$AT[1], u$ALT[2] / u$ALT[1], u$IGG[2] / u$IGG[1]) - 1)), 0, 1, "structural", "-")
  h <- aih_healthy(rp)
  add("Structural", "Healthy state (AT ~ 0) stays healthy: ALT (U/L)", h[["ALT"]], 15, 30, "structural", "-")
  add("Structural", "Healthy state: fibrosis stage", h[["FIB"]], 0, 0.5, "structural", "-")
  hu <- aih_run(rp, init = h, end = 1825, delta = 1825)
  add("Structural", "Healthy state is stable over 5 y (AT stays < 0.02)", hu$AT[2], 0, 0.02, "structural", "-")
  ## ---- PK -------------------------------------------------------------------
  pk <- aih_run(rp, events = mrgsolve::ev(amt = 40, cmt = "PG"), end = 2, delta = 1 / 96)
  i <- which.max(pk$C_PRED); tl <- pk$time > pk$time[i] + 0.2 & pk$time < pk$time[i] + 0.6
  th <- log(2) / -coef(lm(log(C_PRED) ~ time, data = pk[tl, ]))[2] * 24
  add("PK", "Prednisolone terminal t1/2 (h)", th, 2, 4, "held-out", "Rose 1981 (2.6-3.6 h)")
  add("PK", "Prednisone 40 mg -> prednisolone Cmax (mg/L)", max(pk$C_PRED), 0.4, 1.2, "held-out", "Rose 1981")
  mm <- aih_run(rp, events = mrgsolve::ev(amt = 1000, cmt = "MG", ii = 0.5, addl = 27), end = 14, delta = 1 / 96)
  w <- mm$time >= 13 & mm$time <= 13.5
  add("PK", "MMF 1 g bid: MPA AUC0-12 at steady state (mg.h/L)", sum(mm$C_MPA[w][-1]) * (1 / 96) * 24, 30, 60,
      "held-out", "Bullingham 1998")
  bu <- aih_run(rp, events = mrgsolve::ev(amt = 9, cmt = "BG"), end = 2, delta = 1 / 96)
  pr <- aih_run(rp, events = mrgsolve::ev(amt = 9, cmt = "PG"), end = 2, delta = 1 / 96)
  bci <- aih_run(c(rp, FB = 0.3), events = mrgsolve::ev(amt = 9, cmt = "BG"), end = 2, delta = 1 / 96)
  add("PK", "Budesonide: systemic exposure in cirrhosis vs normal (AUC ratio)", sum(bci$C_BUD) / sum(bu$C_BUD), 2, 3,
      "held-out", "Edsbacker 2004 (2.5-fold)")
  add("PK", "Budesonide 9 mg: hepatic / systemic GC exposure ratio", sum(bu$C_LIVGC) / sum(bu$C_SYSGC), 4, 20,
      "held-out", "Edsbacker 2004 (first-pass 80-90 %)")
  rt <- aih_run(rp, events = aih_rtx(0), end = 200, delta = 1)
  tt <- rt$time >= 60 & rt$time <= 150
  add("PK", "Rituximab terminal t1/2 (d)", log(2) / -coef(lm(log(C_RTX) ~ time, data = rt[tt, ]))[2], 15, 25,
      "held-out", "Ng 2005 (~19 d)")
  add("PK", "Rituximab 1 g x2: CD20+ B cells at day 28 (% normal)", rt$BN[rt$time == 28], 0, 5, "held-out",
      "Burak 2013; Than 2019")
  az <- aih_run(rp, events = aih_aza(0, 2, 70, 180), end = 180, delta = 1)
  add("PK", "AZA 2 mg/kg, wild-type TPMT: RBC 6-TGN at steady state (pmol/8e8)", tail(az$TGN, 1), 180, 320,
      "held-out", "Dhaliwal 2012 (237 in remission, 1.7 mg/kg)")
  azh <- aih_run(c(rp, TPMT = 0.5), events = aih_aza(0, 2, 70, 180), end = 180, delta = 1)
  add("PK", "TPMT heterozygote / wild type 6-TGN ratio", tail(azh$TGN, 1) / tail(az$TGN, 1), 1.5, 2.5,
      "held-out", "Lennard 1989")
  azd <- aih_run(c(rp, TPMT = 0.05), events = aih_aza(0, 2, 70, 180), end = 180, delta = 1)
  add("Falsifier", "TPMT deficient on AZA 2 mg/kg: 6-TGN in toxic range (> 450 pmol)", tail(azd$TGN, 1), 450, 1e5,
      "falsifier", "Lennard 1989")
  i28 <- which(az$time == 28); i180 <- nrow(az)
  add("PK", "6-TGN: share of steady state reached by week 4 (%)", 100 * az$TGN[i28] / az$TGN[i180], 80, 100,
      "held-out", "RBC TGN t1/2 ~1 week")
  ## ---- reference patient --------------------------------------------------------
  add("Natural history", "Untreated reference patient ALT at diagnosis (x ULN)", x0[["ALT"]] / 40, 4, 12, "fitted",
      "Manns 2010; Pape 2020 (typical 5-10 x ULN)")
  add("Natural history", "Untreated reference patient IgG (g/L)", x0[["IGG"]], 18, 28, "fitted", "Hennes 2008")
  nh <- aih_run(rp, init = x0, end = 3650, delta = 5)
  tF4 <- nh$time[which(nh$FIB >= 4)[1]] / 365.25
  add("Natural history", "Untreated F2 -> cirrhosis (F4) time (years)", ifelse(is.na(tF4), Inf, tF4), 2, 8, "held-out",
      "Cook 1971; Kirk 1980 (untreated: cirrhosis, median survival 3.3 y)")
  add("Natural history", "Untreated: liver stiffness change (%/year)", 100 * ((nh$LSM[nh$time == 1095] / nh$LSM[1])^(1 / 3) - 1),
      1.7, 30, "held-out", "Hartl 2018 (no remission +1.7 %/y, under treatment)")
  ## ---- virtual population -------------------------------------------------------
  pop  <- aih_vpop(n, cirrhosis = "none")
  popm <- aih_vpop(n, seed = 2024, cirrhosis = "mixed")
  idn <- aih_pop_steady(pop[pop$TPMT > 0.1, ])
  idm <- aih_pop_steady(popm[popm$TPMT > 0.1, ])
  add("Cohort", "Treatment-naive cohort: median ALT at diagnosis (x ULN)", median(idm$ALT0) / 40, 4, 12, "fitted",
      "Pape 2020; Snijders 2024")
  add("Cohort", "Treatment-naive cohort: median IgG (g/L)", median(idm$IGG0), 18, 28, "fitted", "Hennes 2008; Snijders 2024")
  add("Cohort", "Treatment-naive cohort: IgG > ULN (%)", .rate(idm$IGG0 > 16), 70, 95, "held-out",
      "Hennes 2008 (IgG raised in ~85 %)")
  ## Manns 2010 (non-cirrhotic)
  sm_p <- aih_trial_induction(idn, "pred_aza_manns")
  sm_b <- aih_trial_induction(idn, "bud_aza")
  cb <- function(s) .atv(s, 182, "ALT") < 40 & .atv(s, 182, "AST") < 40
  add("Cohort: Manns 2010", "Budesonide + AZA: ALT and AST normal at 6 mo (%)", .rate(cb(sm_b)), 50, 70, "fitted",
      "Manns 2010: 60 %")
  add("Cohort: Manns 2010", "Prednisone 40->10 mg + AZA: ALT and AST normal at 6 mo (%)", .rate(cb(sm_p)), 29, 49, "fitted",
      "Manns 2010: 38.8 %")
  se_b <- .atv(sm_b, 91, "GCSE"); se_p <- .atv(sm_p, 91, "GCSE")
  add("Cohort: Manns 2010", "Systemic GC exposure index at 3 mo, budesonide / prednisone (ratio)",
      mean(se_b) / mean(se_p), 0.1, 0.6, "held-out", "Manns 2010: steroid side effects 28 % vs 53 %")
  ## CAMARO (Snijders 2024)
  sc_m <- aih_trial_induction(idm, "pred_mmf", end = 168)
  sc_a <- aih_trial_induction(idm, "pred_aza_easl", end = 168, aza_stop = 0.258)
  ca <- function(s) .atv(s, 168, "ALT") < 40 & .atv(s, 168, "IGG") < 16
  add("Cohort: CAMARO", "MMF + prednisolone: ALT and IgG normal at 24 wk (%)", .rate(ca(sc_m)), 40, 72, "fitted",
      "Snijders 2024: 56.4 %")
  add("Cohort: CAMARO", "AZA + prednisolone (25.8 % stop AZA at wk 6): ALT and IgG normal at 24 wk (%)", .rate(ca(sc_a)), 15, 45, "held-out",
      "Snijders 2024: 29.0 %")
  ## rapid response (Pape 2020)
  e8 <- 1 - .atv(sc_a, 56, "AST") / .atv(sc_a, 0, "AST")
  n26 <- .atv(sc_a, 168, "ALT") < 40 & .atv(sc_a, 168, "AST") < 40
  rr <- e8 >= 0.8
  add("Cohort: Pape 2020", "Transaminase normalisation at 26 wk: rapid (>=80 % AST fall at 8 wk) minus non-rapid responders (%-points)",
      if (sum(rr) > 5 && sum(!rr) > 5) 100 * (mean(n26[rr]) - mean(n26[!rr])) else NA, 15, 80, "held-out",
      "Pape 2020: rapid response predicts normalisation")
  ## falsifiers: monotherapy
  s_aza <- aih_trial_induction(idn, "aza_mono", end = 56)
  s_pm  <- aih_trial_induction(idn, "pred_mono", end = 56)
  add("Falsifier", "AZA monotherapy: median ALT fall by week 4 (%)", 100 * median(1 - .atv(s_aza, 28, "ALT") / .atv(s_aza, 0, "ALT")),
      -5, 35, "falsifier", "Murray-Lyon 1973: AZA alone inferior to prednisone for induction")
  add("Falsifier", "Prednisolone monotherapy: median ALT fall by week 4 (%)", 100 * median(1 - .atv(s_pm, 28, "ALT") / .atv(s_pm, 0, "ALT")),
      60, 95, "falsifier", "Soloway 1972; Pape 2020")
  ## Soloway 1972 (Mayo): prednisone 60 mg -> 20 mg vs prednisone 30 mg -> 10 mg + AZA 50 mg;
  ## "remission" then meant AST < 2 x normal. Both regimens were similarly effective (Lamers 2010).
  mono <- function(r) .sched(0, data.frame(mg = c(60, 40, 30, 20), days = c(7, 7, 14, 700)), "PG")
  comb <- function(r) .cmb(list(.sched(0, data.frame(mg = c(30, 20, 15, 10), days = c(7, 7, 14, 700)), "PG"),
                                aih_aza(0, 0.7, r$WT, 728)))
  s_mo <- aih_sim_pop(idm, mono, end = 364, delta = 7); s_co <- aih_sim_pop(idm, comb, end = 364, delta = 7)
  add("Cohort: Soloway 1972", "ALT < 2 x ULN at 1 y: prednisone 60->20 mg / prednisone 30->10 mg + AZA 50 mg (ratio)",
      mean(.atv(s_mo, 364, "ALT") < 80) / mean(.atv(s_co, 364, "ALT") < 80), 0.75, 1.33, "held-out",
      "Soloway 1972; Lamers 2010 (no difference between regimens)")
  add("Cohort: Soloway 1972", "Untreated: ALT < 2 x ULN at 1 y (%)", .rate(.atv(aih_sim_pop(idm, NULL, end = 364, delta = 364), 364, "ALT") < 80),
      0, 10, "falsifier", "Soloway 1972; Cook 1971 (no spontaneous remission of severe disease)")
  ## long-term remission cohort (pred + AZA, 3 y; remission for the last 2 y)
  rc <- aih_remission_cohort(idm)
  add("Cohort: maintenance", "Pred + AZA for 3 y: in sustained CBR for the last 2 y (%)", 100 * rc$frac, 45, 80, "held-out",
      "van Gerven 2013 (131/844 eligible for withdrawal); Hoeroldt 2011")
  rid <- rc$id
  w_all <- aih_trial_maint(rid, "withdraw_all", end = 1095)
  rel <- .relapse_cdf(w_all, c(1, 2, 3))
  add("Cohort: van Gerven 2013", "All drugs withdrawn: retreatment by 1 y (%)", rel[1], 49, 69, "fitted", "van Gerven 2013: 59 %")
  add("Cohort: van Gerven 2013", "All drugs withdrawn: retreatment by 2 y (%)", rel[2], 63, 83, "held-out", "van Gerven 2013: 73 %")
  add("Cohort: van Gerven 2013", "All drugs withdrawn: retreatment by 3 y (%)", rel[3], 71, 91, "held-out", "van Gerven 2013: 81 %")
  ## Johnson 1995: AZA 2 mg/kg alone
  w_aza <- aih_trial_maint(rid, "aza2_alone", end = 2044)
  kept <- 100 - .relapse_cdf(w_aza, 67 / 12, thr = 40)
  add("Cohort: Johnson 1995", "AZA 2 mg/kg alone after prednisolone withdrawal: remission kept at 67 mo (%)", kept, 70, 92,
      "held-out", "Johnson 1995: 83 %")
  ## Stellon 1985: AZA withdrawal vs continuation on prednisolone
  w_pa <- aih_trial_maint(rid, "pred_aza", end = 1095, pred_mg = 7.5)
  w_pn <- aih_trial_maint(rid, "pred_no_aza", end = 1095, pred_mg = 7.5)
  add("Cohort: Stellon 1985", "Prednisolone continued, AZA withdrawn: relapse by 3 y (%)", .relapse_cdf(w_pn, 3, 80), 15, 50,
      "held-out", "Stellon 1985: 32 %")
  add("Cohort: Stellon 1985", "Prednisolone + AZA continued: relapse by 3 y (%)", .relapse_cdf(w_pa, 3, 80), 0, 15,
      "held-out", "Stellon 1985: 6 %")
  ## Dhaliwal 2012: TGN in those who keep vs lose remission on AZA
  tg <- .atv(w_aza, 364, "TGN"); lost <- .first_time(w_aza, function(s) s$ALT > 40, 0) < 2040
  add("Cohort: Dhaliwal 2012", "AZA maintenance: mean 6-TGN, remission kept minus lost (pmol/8e8)",
      if (sum(lost) >= 3) mean(tg[!lost]) - mean(tg[lost]) else NA, 10, 200, "held-out", "Dhaliwal 2012: 237 vs 177")
  ## fibrosis under treatment (Hartl 2018; Czaja 2004)
  lt <- aih_sim_pop(idm, function(r) .cmb(list(aih_pred(0, "easl", 1825, 5), aih_aza(14, 1.5, r$WT, 1825))),
                    end = 1825, delta = 30.4375, add = c(182, 1825))
  lt <- lt[order(lt$ID, lt$time), ]
  ls_rate <- 100 * ((.atv(lt, 1825, "LSM") / .atv(lt, 182, "LSM"))^(1 / ((1825 - 182) / 365.25)) - 1)
  inrem <- tapply(lt$CBR[lt$time >= 182] == 1, lt$ID[lt$time >= 182], mean) >= 0.8
  add("Cohort: Hartl 2018", "Liver stiffness change in sustained CBR (%/year)", median(ls_rate[inrem]), -15, -3, "held-out",
      "Hartl 2018: -7.5 %/y")
  add("Cohort: Hartl 2018", "Liver stiffness change without CBR (%/year)",
      if (sum(!inrem) >= 5) median(ls_rate[!inrem]) else NA, -4, 8, "held-out", "Hartl 2018: +1.7 %/y")
  dF <- .atv(lt, 1825, "FIB") - .atv(lt, 0, "FIB")
  add("Cohort: Czaja 2004", "Fibrosis improved by >= 0.5 stage over 5 y of treatment (%)", .rate(dF <= -0.5), 35, 75, "held-out",
      "Czaja 2004: 53 % improved")
  ## rituximab in difficult-to-manage AIH (Burak 2013; Than 2019)
  ref <- idm[idm$GS > quantile(idm$GS, 0.8), ]
  base <- function(r) .cmb(list(aih_pred(0, "easl", 900, 10), aih_aza(14, 1.5, r$WT, 900)))
  s0 <- aih_sim_pop(ref, base, end = 182, delta = 182)
  ref2 <- aih_carry(ref, s0, 182)
  ref2 <- ref2[ref2$AST_0 > 40, ]
  srx <- aih_sim_pop(ref2, function(r) .cmb(list(aih_pred(0, "maint", 730, 10), aih_aza(0, 1.5, r$WT, 730), aih_rtx(0))),
                     end = 730, delta = 7)
  sno <- aih_sim_pop(ref2, function(r) .cmb(list(aih_pred(0, "maint", 730, 10), aih_aza(0, 1.5, r$WT, 730))),
                     end = 730, delta = 7)
  add("Cohort: rituximab", "Refractory on pred + AZA, add rituximab 1 g x2: mean AST fall by week 24 (%)",
      100 * (1 - mean(.atv(srx, 168, "AST")) / mean(.atv(srx, 0, "AST"))), 40, 80, "held-out", "Burak 2013: 90 -> 31 U/L (-65 %)")
  add("Cohort: rituximab", "Refractory + rituximab: mean IgG fall by week 24 (%)",
      100 * (1 - mean(.atv(srx, 168, "IGG")) / mean(.atv(srx, 0, "IGG"))), 15, 45, "held-out", "Burak 2013: 16.4 -> 11.5 g/L (-30 %)")
  add("Falsifier", "Refractory patients without rituximab: mean AST change by week 24 (%)",
      100 * (mean(.atv(sno, 168, "AST")) / mean(.atv(sno, 0, "AST")) - 1), -20, 20, "falsifier",
      "Refractory = persistent activity on standard therapy")
  ## other falsifiers
  bl <- aih_run(c(rp, WB = 0), events = aih_rtx(0), init = aih_steady(c(rp, WB = 0), 2), end = 168, delta = 168)
  add("Falsifier", "If T-cell help did not depend on B cells (WB = 0), rituximab alone lowers ALT by < 30 %",
      100 * (1 - bl$ALT[2] / bl$ALT[1]), -5, 30, "falsifier", "mechanism check")
  out <- do.call(rbind, res)
  ss <- aih_scenario_summary()
  if (write) {
    utils::write.csv(out, file.path(path, "aih_calibration.csv"), row.names = FALSE)
    utils::write.csv(ss, file.path(path, "aih_scenarios.csv"), row.names = FALSE)
  }
  invisible(list(checks = out, scenarios = ss))
}

aih_validate_report <- function(v) {
  ck <- v$checks
  cat(sprintf("AIH QSP v2 - %d/%d checks pass\n", sum(ck$pass), nrow(ck)))
  for (ty in c("structural", "fitted", "held-out", "falsifier"))
    cat(sprintf("  %-10s %d/%d\n", ty, sum(ck$pass[ck$type == ty]), sum(ck$type == ty)))
  cat("\nAll checks\n")
  for (i in seq_len(nrow(ck))) cat(sprintf("  %s [%s] %s: %s (%s-%s) %s\n", if (ck$pass[i]) "PASS" else "MISS",
                                           ck$area[i], ck$target[i], ck$model[i], ck$lower[i], ck$upper[i], ck$source[i]))
  cat("\nScenario comparison\n")
  print(v$scenarios[, c("sid", "ALT_0", "ALT_w4", "ALT_m6", "ALT_m12", "ALT_m36", "IgG_0", "IgG_m6", "first_CBR_day",
                        "CBR_m6", "CBR_m36", "TGN_m6", "Fib_0", "Fib_m36", "LSM_m36", "GC_systemic_m3")], row.names = FALSE)
}

if (!interactive() && sys.nframe() == 0) {
  v <- aih_validate(write = TRUE)
  sink("aih_validation_output.txt"); cat("AIH QSP model v2.0 - validation run\n\n"); aih_validate_report(v); sink()
  aih_validate_report(v)
}
