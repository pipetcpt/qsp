## =============================================================================
## Type 1 autoimmune pancreatitis (IgG4-related pancreatitis, AIP) — QSP model v2.0
## 1형 자가면역 췌장염 (IgG4 관련 췌장염) 정량적 시스템 약리학 모델 (mrgsolve)
##
## v1.0 (2026-06-19) did not compile (all 24 compartments declared in both $CMT
## and $INIT, 15 of them also in $CAPTURE, and assignments to state variables in
## $ODE), and its rituximab doses crashed (rate = -2 without a modelled
## duration). Patched until it ran, the time base was hours while cytokine and
## cell rates were mixed per-hour / per-day: the untreated patient lost all Th2
## cells and plasmablasts within 30 days (a spontaneous cure), yet exocrine
## function fell from 72 % to 0.15 %. Serum IgG4 was 1,200 ng/mL (0.12 mg/dL),
## below the normal range, labelled as active AIP. v2 is a rebuild; see
## aip_validation_report.md.
##
## Time unit: DAY. Drugs in mg and mg/L; 6-TGN in pmol/8x10^8 RBC; serum IgG4 in
## mg/dL (ULN 135); circulating plasmablasts in cells/mL; bilirubin in mg/dL;
## faecal elastase-1 in ug/g; HbA1c in %; fibrosis as the fraction of
## parenchyma replaced (0-1).
##
## ODE states (24)
##   PK : PG PC (prednisolone gut/central) · GCE (glucocorticoid effect
##        compartment) · AG MP TGN (azathioprine gut -> 6-MP -> RBC 6-TGN) ·
##        R1 R2 (rituximab, anti-CD20) · I1 I2 (inebilizumab, anti-CD19)
##   PD : AT (autoreactive CD4 T cells: Tfh2 + cytotoxic CD4 T cells) · TM
##        (memory reservoir that reseeds AT; why remission relapses off drug) ·
##        BN (circulating CD19+CD20+ B cells, % normal) · PB (plasmablasts,
##        CD19low CD20-, cells/mL) · LL (long-lived IgG4 plasma cells) · IG4
##        (serum IgG4) · INF (pancreatic lymphoplasmacytic inflammation) · BD
##        (bile-duct inflammation, IgG4-related sclerosing cholangitis) · BILI
##        (bilirubin) · PSC (activated pancreatic stellate cells) · FIB
##        (storiform fibrosis) · ACI (acinar mass) · BET (beta-cell function) ·
##        HBA (HbA1c)
##
## Run `Rscript aip_mrgsolve_model.R` to compile, run every scenario and the
## calibration suite, and write aip_calibration.csv / aip_scenarios.csv /
## aip_validation_output.txt.
## =============================================================================

suppressPackageStartupMessages(library(mrgsolve))

aip_code <- '
$PROB Type 1 autoimmune pancreatitis QSP v2.0 (time = days)

$PARAM @annotated
// ---- patient ---------------------------------------------------------------
WT     : 65     : body weight (kg)
DRV    : 1      : autoreactive drive (antigen presentation, HLA risk) (-)
TH     : 0.2    : activation threshold of autoreactive T-cell expansion (-, fitted to Masamune 2017)
GS     : 1      : steroid insensitivity (multiplier on GC EC50s) (-)
AS     : 1      : 6-TGN insensitivity (multiplier on TGN EC50) (-)
TPMT   : 1      : TPMT activity (1 wild type, 0.5 heterozygous, 0.05 deficient)
BINV   : 1      : bile-duct involvement (0 = none; 1 = typical IgG4-SC) (-)
GI     : 1      : IgG4 gain per unit plasma-cell activity (-)
BRES   : 1      : beta-cell reserve before AIP (1 normal; <0.75 pre-existing diabetes)
FREEZE : 0      : 1 = hold fibrosis constant (burn-in to the untreated state)
// ---- prednisolone (Japanese practice gives prednisolone; prednisone ~ equal mg) --
KAP    : 36     : absorption rate (1/d; ka 1.5/h)
FP     : 1      : bioavailability (prednisolone ~ 1; prednisone -> prednisolone 0.85)
CLP    : 240    : clearance (L/d; 10 L/h; Rose 1981)
VP     : 50     : volume (L) -> t1/2 3.5 h
KE0    : 2      : effect-compartment rate (1/d; genomic delay)
GC50   : 0.08   : GC concentration for half-maximal immunosuppression (mg/L, fitted to Masamune 2017)
ETG    : 0.70   : max GC inhibition of autoreactive T-cell expansion
EAPO   : 1.0    : GC-induced increase in effector T-cell loss at full effect
EIG    : 0.92   : max GC inhibition of tissue inflammation (fast, oedema + infiltrate)
GI50   : 0.02   : GC concentration for half-maximal anti-inflammatory effect (mg/L)
EPB    : 0.30   : max GC inhibition of plasmablast generation (Wallace 2015)
KIRG   : 0.50   : GC-induced insulin resistance at full effect (-)
// ---- azathioprine -> 6-MP -> 6-TGN (as in the AIH model, Lennard 1989) ------
KAA    : 36     : AZA absorption and conversion (1/d)
FA     : 0.26   : 6-MP mg per mg AZA reaching the circulation
K6     : 12     : 6-MP elimination (1/d; t1/2 1.4 h)
HG     : 0.05   : relative flux 6-MP -> HPRT -> 6-TGN
MGP    : 0.90   : relative flux 6-MP -> TPMT -> 6-MMP (scaled by TPMT)
XO     : 0.05   : relative flux 6-MP -> xanthine oxidase
KTGS   : 13.6   : RBC 6-TGN formed per mg 6-MP through HPRT (pmol/8e8 RBC per mg)
KTGE   : 0.099  : RBC 6-TGN elimination (1/d; t1/2 7 d)
EAZ    : 0.50   : max 6-TGN inhibition of lymphocyte expansion (Hart 2013: IM failure 45 %)
TG50   : 200    : 6-TGN for half-maximal effect (pmol/8e8 RBC; Dhaliwal 2012)
// ---- rituximab (anti-CD20) -------------------------------------------------
CLR    : 0.30   : linear clearance (L/d; Ng 2005)
V1R    : 3.1    : central volume (L)
QR     : 0.5    : inter-compartmental clearance (L/d)
V2R    : 3.5    : peripheral volume (L)
KKR    : 1.5    : max B-cell depletion rate (1/d)
RC50   : 1.0    : rituximab for half-maximal depletion (mg/L)
// ---- inebilizumab (anti-CD19) ------------------------------------------------
CLI    : 0.19   : linear clearance (L/d; NMOSD population PK)
V1I    : 3.0    : central volume (L)
QI     : 0.5    : inter-compartmental clearance (L/d)
V2I    : 2.3    : peripheral volume (L)
KKI    : 1.5    : max CD19+ cell depletion rate (1/d)
IC50   : 1.0    : inebilizumab for half-maximal depletion (mg/L)
KPI    : 0.6    : relative depletion of CD19-low plasmablasts by inebilizumab (-)
KBR    : 0.012  : B-cell repopulation rate (1/d)
// ---- autoimmunity ------------------------------------------------------------
S0     : 0.000001: de novo seeding of autoreactive T cells (1/d)
RAT    : 0.06   : max expansion rate of autoreactive T cells (1/d)
KAT    : 0.03   : basal loss of autoreactive T cells (1/d)
KC     : 0.03   : crowding (niche) loss (1/d)
WB     : 0.80   : share of T-cell activation that needs B cells as APCs (Mattoo 2016; fitted to Majumder 2018)
KMD    : 0.00095: memory reservoir formation/decay (1/d; t1/2 2 y)
KMS    : 0.002  : reseeding of effector T cells from memory (1/d, fitted to Masamune 2017)
KMB    : 0.008  : loss of the memory reservoir under full B-cell depletion (1/d; memory B cells are CD20+CD19+)
PBH    : 100    : plasmablasts without AIP (cells/mL; Wallace 2015 healthy median 94)
PBD    : 4600   : plasmablasts added at reference disease activity (cells/mL)
KPB    : 0.2    : plasmablast turnover (1/d)
KLL    : 0.003  : long-lived plasma-cell turnover (1/d; t1/2 ~ 8 mo)
FPB    : 0.55   : share of excess IgG4 secreted by short-lived plasmablasts (-)
KIG    : 0.033  : IgG4 catabolism (1/d; t1/2 21 d)
IGN    : 40     : serum IgG4 without AIP (mg/dL; Hamano 2001 median 51)
IGD    : 410    : excess IgG4 at reference activity (mg/dL)
// ---- pancreas and bile duct --------------------------------------------------
KIN    : 0.25   : turnover of tissue inflammation / swelling (1/d)
KBL    : 0.30   : bilirubin relaxation (1/d)
BTH    : 0.30   : bile-duct inflammation above which the duct is obstructed (-)
BMX    : 9      : bilirubin rise per unit obstruction (mg/dL)
KHS    : 0.05   : stellate-cell activation/deactivation (1/d)
HS0    : 0.01   : activated stellate cells without inflammation (-)
KF     : 0.0004 : fibrogenesis per activated stellate unit (fraction/d)
KFR    : 0.0002 : fibrolysis (1/d)
HSR    : 0.1    : stellate activity halving fibrolysis (-)
KAR    : 0.01   : acinar regeneration toward the non-fibrotic capacity (1/d)
KAD    : 0.003  : acinar loss per unit inflammation (1/d)
WEX    : 0.55   : reversible loss of exocrine output from ductal compression (-)
FE1N   : 480    : faecal elastase-1 with full exocrine function (ug/g)
KBE    : 0.05   : beta-cell function relaxation (1/d)
WBI    : 0.32   : reversible beta-cell dysfunction at full inflammation (-)
WBF    : 0.70   : beta-cell loss per unit fibrosis (-)
KHB    : 0.023  : HbA1c relaxation (1/d; t1/2 30 d)

$CMT @annotated
PG   : prednisolone gut (mg)
PC   : prednisolone central (mg)
GCE  : glucocorticoid effect compartment (mg/L)
AG   : azathioprine gut (mg)
MP   : 6-mercaptopurine (mg)
TGN  : RBC 6-thioguanine nucleotides (pmol/8e8 RBC)
R1   : rituximab central (mg)
R2   : rituximab peripheral (mg)
I1   : inebilizumab central (mg)
I2   : inebilizumab peripheral (mg)
AT   : autoreactive CD4 T cells, Tfh2 + CD4 CTL (rel. to untreated)
TM   : autoreactive memory reservoir, memory B + T cells (rel.)
BN   : circulating CD20+CD19+ B cells (% normal)
PB   : circulating plasmablasts (cells/mL)
LL   : long-lived IgG4 plasma cells (rel.)
IG4  : serum IgG4 (mg/dL)
INF  : pancreatic lymphoplasmacytic inflammation / swelling (rel.)
BD   : bile-duct inflammation (rel.)
BILI : serum total bilirubin (mg/dL)
PSC  : activated pancreatic stellate cells (rel.)
FIB  : storiform fibrosis (fraction of parenchyma)
ACI  : functional acinar mass (fraction of normal)
BET  : beta-cell function (fraction of normal)
HBA  : HbA1c (%)

$ODE
// ---- PK -------------------------------------------------------------------
double CP = PC / VP;
dxdt_PG  = -KAP * PG;
dxdt_PC  =  FP * KAP * PG - CLP * CP;
dxdt_GCE =  KE0 * (CP - GCE);

double FH = HG / (HG + MGP * TPMT + XO);
dxdt_AG  = -KAA * AG;
dxdt_MP  =  FA * KAA * AG - K6 * MP;
dxdt_TGN =  KTGS * FH * K6 * MP - KTGE * TGN;

double CR = R1 / V1R;
dxdt_R1  = -CLR * CR - QR * CR + QR * R2 / V2R;
dxdt_R2  =  QR * CR - QR * R2 / V2R;
double CI = I1 / V1I;
dxdt_I1  = -CLI * CI - QI * CI + QI * I2 / V2I;
dxdt_I2  =  QI * CI - QI * I2 / V2I;

// ---- drug effects ---------------------------------------------------------
double GCp  = GCE > 0 ? GCE : 0;
double EGC  = GCp / (GC50 * GS + GCp);
double EI   = EIG * GCp / (GI50 * GS + GCp);
double EAZA = EAZ * TGN / (TG50 * AS + TGN);
double PROL = (1 - ETG * EGC) * (1 - EAZA);
double DR   = KKR * CR / (RC50 + CR);
double DI   = KKI * CI / (IC50 + CI);
double APC  = 1 - WB + WB * BN / 100.0;

// ---- autoimmunity ---------------------------------------------------------
double ATp  = AT > 0 ? AT : 0;
double EXPN = RAT * DRV * PROL * APC * ATp * ATp * ATp / (TH * TH + ATp * ATp);
dxdt_AT  = S0 + KMS * TM + EXPN - KAT * (1 + EAPO * EGC) * AT - KC * ATp * AT;
dxdt_TM  = KMD * (AT - TM) - KMB * WB * (DR + DI) / KKR * TM;
dxdt_BN  = KBR * (100 - BN) - (DR + DI) * BN;
double PBS = ATp * (0.1 + 0.9 * BN / 100.0) * (1 - EPB * EGC) * (1 - EAZA);
dxdt_PB  = KPB * (PBH + PBD * PBS - PB) - KPI * DI * PB;
double PBR = (PB - PBH) / PBD; if (PBR < 0) PBR = 0;
dxdt_LL  = KLL * (PBR - LL);
dxdt_IG4 = KIG * (IGN + IGD * GI * (FPB * PBR + (1 - FPB) * LL) - IG4);

// ---- pancreas and bile duct -----------------------------------------------
dxdt_INF  = KIN * ((1 - EI) * ATp - INF);
dxdt_BD   = KIN * (BINV * (1 - EI) * ATp - BD);
double OBS = BD + 0.4 * BINV * FIB - BTH; if (OBS < 0) OBS = 0;
dxdt_BILI = KBL * (0.6 + BMX * pow(OBS, 1.3) - BILI);
dxdt_PSC  = KHS * (INF + HS0 - PSC);
dxdt_FIB  = (1 - FREEZE) * (KF * PSC * (1 - FIB) - KFR * FIB / (1 + PSC / HSR));
dxdt_ACI  = KAR * ((1 - FIB) - ACI) - KAD * INF * ACI;
double INFc = INF < 1.5 ? INF : 1.5;
dxdt_BET  = KBE * (BRES * (1 - WBF * FIB) * (1 - WBI * INFc / (1 + INFc) * 2) - BET);
double DEM = (1 + KIRG * EGC) / (BET > 0.05 ? BET : 0.05);
double HBT = 5.2 + 2.0 * (DEM > 1 ? DEM - 1 : 0);
dxdt_HBA  = KHB * (HBT - HBA);

$TABLE
capture C_PRED = CP;
capture C_RTX  = CR;
capture C_INEB = CI;
capture E_GC   = EGC;
capture E_INFL = EI;
capture E_AZA  = EAZA;
capture SUPPR  = 1 - PROL * APC;
double EXOF = ACI * (1 - WEX * fmin(fmax(INF, 0.0), 1.0));   // ductal compression is reversible
capture EXO    = EXOF;
capture FE1    = FE1N * pow(fmax(0.0, EXOF), 1.5);
capture IG4_X  = IG4 / 135.0;
capture DM     = HBA >= 6.5 ? 1 : 0;
capture REM    = (INF < 0.3 && BD < 0.3 && BILI < 1.2) ? 1 : 0;
capture ACTIVE = (INF > 0.5 || BD > 0.5) ? 1 : 0;
capture GCSE   = EGC;
'

.aip_cache <- new.env()
aip_model <- function() {
  if (is.null(.aip_cache$mod)) {
    m <- mrgsolve::mcode("aip_v2", aip_code, quiet = TRUE)
    ## default initial state = healthy pancreas (disease states come from aip_steady())
    .aip_cache$mod <- mrgsolve::init(m, list(BN = 100, PB = 100, IG4 = 40, BILI = 0.6, PSC = 0.01,
                                             FIB = 0.05, ACI = 0.95, BET = 1, HBA = 5.2))
  }
  .aip_cache$mod
}
STATE_NAMES <- c("PG","PC","GCE","AG","MP","TGN","R1","R2","I1","I2",
                 "AT","TM","BN","PB","LL","IG4","INF","BD","BILI","PSC","FIB","ACI","BET","HBA")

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
  tab <- tab[tab$days > 0, , drop = FALSE]
  if (!nrow(tab)) return(NULL)
  st <- t0 + c(0, cumsum(tab$days))[seq_len(nrow(tab))]
  .cmb(lapply(seq_len(nrow(tab)), function(i) .step(st[i], tab$mg[i], tab$days[i], cmt, bolus)))
}
## Prednisolone schedules (mg/day, days)
##   jp     Japanese consensus (Kamisawa 2009; Okazaki 2017): 0.6 mg/kg/d (40 mg at
##          65 kg) for 4 weeks, then -5 mg every 2 weeks to the maintenance dose
##          (~ 3 months to 5 mg); Masamune 2017 used this induction.
##   low    Buijs 2014 low-dose arm: 20 mg for 4 weeks, -5 mg every 2 weeks
##   short  MITIGATE glucocorticoid taper: 40 mg tapered to 0 over 8 weeks
aip_pred_tab <- function(type = c("jp", "low", "short", "maint"), total = 1095, maint = 5, start = 40) {
  type <- match.arg(type)
  tab <- switch(type,
    jp    = { s <- seq(start, 10, by = -5); data.frame(mg = c(s, 7.5), days = c(28, rep(14, length(s) - 1), 14)) },
    low   = data.frame(mg = c(20, 15, 10, 7.5), days = c(28, 14, 14, 14)),
    short = data.frame(mg = c(40, 30, 20, 10, 5), days = c(14, 14, 14, 7, 7)),
    maint = data.frame(mg = maint, days = total))
  used <- sum(tab$days)
  if (type %in% c("jp", "low") && total > used && maint > 0) tab <- rbind(tab, data.frame(mg = maint, days = total - used))
  if (type != "maint" && total < used) { cs <- cumsum(tab$days); k <- which(cs >= total)[1]
    tab <- tab[seq_len(k), ]; tab$days[k] <- total - c(0, cs)[k] }
  tab
}
aip_pred <- function(t0 = 0, type = "jp", total = 1095, maint = 5, start = 40, bolus = FALSE)
  .sched(t0, aip_pred_tab(type, total, maint, start), "PG", bolus)
aip_aza <- function(t0 = 0, mgkg = 2, wt = 65, total = 1095, bolus = FALSE) {
  tgt <- round(mgkg * wt / 25) * 25
  .sched(t0, data.frame(mg = c(50, tgt), days = c(min(14, total), max(0, total - 14))), "AG", bolus)
}
## rituximab: 1 g x2 two weeks apart (Carruthers 2015) or 375 mg/m2 weekly x4 (Mayo
## induction); maintenance 375 mg/m2 (~ 650 mg) every 3 months for 2 years (Majumder 2018)
aip_rtx <- function(t0 = 0, mg = 1000, n = 2, interval = 14)
  mrgsolve::ev(time = t0 + (seq_len(n) - 1) * interval, amt = mg, rate = mg * 6, cmt = "R1")  # 4-h infusion
aip_rtx_maint <- function(t0 = 0, mg = 650, years = 2)
  aip_rtx(t0 + 91, mg, n = floor(years * 4), interval = 91)
## inebilizumab 300 mg IV on days 1 and 15 and week 26 (MITIGATE)
aip_ineb <- function(t0 = 0, mg = 300, times = c(0, 14, 182))
  mrgsolve::ev(time = t0 + times, amt = mg, rate = mg * 16, cmt = "I1")              # 90-min infusion

## =============================================================================
## Simulation helpers
## =============================================================================
aip_run <- function(par = list(), events = NULL, init = NULL, end = 365, delta = 1, add = numeric(0)) {
  m <- aip_model()
  par <- par[!duplicated(names(par), fromLast = TRUE)]
  if (length(par)) m <- mrgsolve::param(m, par[names(par) %in% names(mrgsolve::param(m))])
  if (!is.null(init)) m <- mrgsolve::init(m, as.list(init))
  tg <- sort(unique(c(seq(0, end, by = delta), add)))
  out <- if (is.null(events)) mrgsolve::mrgsim(m, tgrid = tg, end = -1, obsonly = TRUE)
         else mrgsolve::mrgsim(m, events = events, tgrid = tg, end = -1, obsonly = TRUE)
  as.data.frame(out)
}
aip_seed <- function(fib = 0.15, binv = 1) {
  s <- setNames(rep(0, length(STATE_NAMES)), STATE_NAMES)
  s[c("AT","TM","BN","PB","LL","IG4","INF","BD","BILI","PSC","FIB","ACI","BET","HBA")] <-
    c(1, 1, 100, 4700, 1, 450, 1, binv, 5, 1, fib, 0.7, 0.6, 6.5)
  s
}
## untreated disease state with fibrosis held at `fib`
aip_steady <- function(par = list(), fib = 0.15, burn = 3000) {
  seed <- aip_seed(fib, if (is.null(par$BINV)) 1 else par$BINV)
  o <- aip_run(par = c(par, FREEZE = 1), init = seed, end = burn, delta = burn)
  unlist(o[nrow(o), STATE_NAMES])
}
aip_healthy <- function(par = list()) {
  s <- setNames(rep(0, length(STATE_NAMES)), STATE_NAMES)
  s[c("AT","TM","BN","PB","LL","IG4","INF","BD","BILI","PSC","FIB","ACI","BET","HBA")] <-
    c(1e-5, 0, 100, 100, 0, 40, 0, 0, 0.6, 0.01, 0.05, 0.95, 1, 5.2)
  o <- aip_run(par = c(par, FREEZE = 0), init = s, end = 5000, delta = 5000)
  unlist(o[nrow(o), STATE_NAMES])
}
aip_ref_par <- function() list(DRV = 1, TH = 0.2, GS = 1, AS = 1, TPMT = 1, BINV = 1, GI = 1, BRES = 1, WB = 0.8, WT = 65)

## =============================================================================
## Virtual population (treatment-naive type 1 AIP at diagnosis)
##   DRV          autoreactive drive -> IgG4, plasmablasts and relapse tendency
##   TH           activation threshold -> durable vs relapsing remission
##   BINV         IgG4-SC: present in ~ 60 %, more likely with higher drive
##                (Hart 2013: relapse 56 % with IgG4-SC vs 26 % without)
##   GS AS GI     steroid / 6-TGN sensitivity, IgG4 gain (~ 20-35 % seronegative)
##   WB           B-cell dependence of T-cell activation (rituximab / inebilizumab response)
##   BRES         beta-cell reserve (pre-existing diabetes in ~ 1/3, Nishimori 2006)
##   FIB0         fibrosis at diagnosis (sampled; duration before diagnosis unknown)
## =============================================================================
aip_vpop <- function(n = 400, seed = 2017) {
  set.seed(seed)
  ln <- function(med, sd) med * exp(rnorm(n, 0, sd))
  drv <- ln(1, 0.20)
  pb  <- plogis(0.4 + 8 * log(drv))
  binv <- ifelse(runif(n) < pb, ln(1, 0.35), 0)
  u <- runif(n)
  data.frame(ID = seq_len(n), WT = pmin(pmax(rnorm(n, 65, 11), 42), 110),
             DRV = drv, TH = ln(0.2, 0.8), GS = ln(1, 0.6), AS = ln(1, 0.6),
             TPMT = ifelse(u < 0.003, 0.05, ifelse(u < 0.11, 0.5, 1)),
             BINV = binv, GI = ln(0.75, 1.0), WB = plogis(qlogis(0.8) + rnorm(n, 0, 1.2)), KTGS = ln(13.6, 0.35),
             BRES = pmin(1.15, ln(0.95, 0.25)), FIB0 = runif(n, 0.05, 0.35))
}
aip_pop_steady <- function(pop, burn = 3000, active_only = TRUE) {
  id <- pop
  seed <- aip_seed(0.15, 1)
  for (s in STATE_NAMES) id[[paste0(s, "_0")]] <- seed[[s]]
  id$BD_0 <- pop$BINV
  id$FIB_0 <- pop$FIB0
  id$FREEZE <- 1
  m <- aip_model()
  o <- as.data.frame(mrgsolve::mrgsim(m, idata = id, end = burn, delta = burn, obsonly = TRUE))
  o <- o[o$time == burn, ]
  for (s in STATE_NAMES) id[[paste0(s, "_0")]] <- o[[s]][match(id$ID, o$ID)]
  id$FREEZE <- 0
  id$IG40 <- id$IG4_0; id$PB0 <- id$PB_0; id$BILI0 <- id$BILI_0; id$HBA0 <- id$HBA_0
  id$FE10 <- 480 * pmax(0, id$ACI_0 * (1 - 0.55 * pmin(pmax(id$INF_0, 0), 1)))^1.5
  ## diagnosis requires active disease (pancreatic swelling): parameter sets that
  ## settle in the tolerant state are dropped
  if (active_only) id <- id[id$INF_0 > 0.5, ]
  id
}
## simulate a population; ev_fun(row) returns an ev object (or NULL)
aip_sim_pop <- function(id, ev_fun = NULL, end = 365, delta = 1, par = list(), add = numeric(0)) {
  m <- aip_model(); if (length(par)) m <- mrgsolve::param(m, par)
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
aip_carry <- function(id, sim, t) {
  o <- sim[sim$time == t, ]
  for (s in STATE_NAMES) id[[paste0(s, "_0")]] <- o[[s]][match(id$ID, o$ID)]
  id
}

## =============================================================================
## Endpoints
##   remission (REM): pancreatic and bile-duct inflammation < 0.3 and bilirubin
##     < 1.2 mg/dL (radiological + biochemical remission)
##   relapse / flare: after remission, pancreatic or bile-duct inflammation
##     rises above 0.5 (recurrent swelling, stricture or jaundice)
## =============================================================================
.atv <- function(s, t, v) { x <- s[s$time == t, ]; x[[v]][order(x$ID)] }
.first_time <- function(sim, cond_fun, t0) {
  s <- sim[sim$time >= t0, ]; s <- s[order(s$ID, s$time), ]
  hit <- cond_fun(s)
  tapply(ifelse(hit, s$time - t0, NA), s$ID, function(x) if (all(is.na(x))) Inf else min(x, na.rm = TRUE))
}
.rate <- function(x) mean(x) * 100
.relapse <- function(sim, t0, years) {
  tt <- .first_time(sim, function(s) s$INF > 0.5 | s$BD > 0.5, t0)
  sapply(years, function(y) mean(tt <= y * 365.25) * 100)
}

## =============================================================================
## Reference-patient scenarios
## =============================================================================
aip_scenario_defs <- function() data.frame(
  sid = 1:10,
  scenario = c("Untreated",
               "Prednisolone 0.6 mg/kg taper, maintenance 5 mg for 3 y (Masamune maintenance arm)",
               "Prednisolone 0.6 mg/kg taper, stopped at 26 wk (Masamune cessation arm)",
               "Low-dose prednisolone 20 mg induction (Buijs 2014)",
               "Rituximab 1 g x2 without glucocorticoids (Carruthers 2015)",
               "Rituximab induction + 650 mg every 3 mo for 2 y (Majumder 2018)",
               "Inebilizumab 300 mg d1, d15, wk 26 + 8-wk GC taper (MITIGATE)",
               "8-wk GC taper alone (MITIGATE placebo arm)",
               "Relapse-prone: steroid taper stopped at 26 wk, then azathioprine 2 mg/kg",
               "Steroid-resistant (GC EC50 x5): prednisolone, rituximab 1 g x2 at 3 mo"),
  stringsAsFactors = FALSE)
aip_scenario_events <- function(sid, wt = 65, end = 1095) {
  switch(as.character(sid),
    "1" = NULL,
    "2" = aip_pred(0, "jp", end, 5),
    "3" = aip_pred(0, "jp", 182, 5),
    "4" = aip_pred(0, "low", 182, 5),
    "5" = aip_rtx(0),
    "6" = .cmb(list(aip_rtx(0, 650, 4, 7), aip_rtx_maint(21))),
    "7" = .cmb(list(aip_pred(0, "short", 56), aip_ineb(0))),
    "8" = aip_pred(0, "short", 56),
    "9" = .cmb(list(aip_pred(0, "jp", 182, 5), aip_aza(182, 2, wt, end - 182))),
    "10" = .cmb(list(aip_pred(0, "jp", end, 7.5), aip_rtx(91))))
}
aip_scenario_par <- function(sid) {
  p <- aip_ref_par()
  if (sid == 9) p$TH <- 0.08
  if (sid == 10) p$GS <- 5
  p
}
aip_scenario_run <- function(sid, end = 1095, delta = 1) {
  p <- aip_scenario_par(sid)
  x0 <- aip_steady(p)
  o <- aip_run(p, events = aip_scenario_events(sid, p$WT, end), init = x0, end = end, delta = delta)
  o$sid <- sid; o$scenario <- aip_scenario_defs()$scenario[sid]; o
}
aip_scenarios <- function(end = 1095, delta = 1)
  do.call(rbind, lapply(aip_scenario_defs()$sid, aip_scenario_run, end = end, delta = delta))
aip_scenario_summary <- function(sc = aip_scenarios()) {
  do.call(rbind, lapply(split(sc, sc$sid), function(s) {
    at <- function(t, v) s[[v]][which.min(abs(s$time - t))]
    rem_t <- s$time[s$REM == 1]
    rel <- if (length(rem_t)) { a <- s$time[s$time > min(rem_t) & (s$INF > 0.5 | s$BD > 0.5)]; if (length(a)) min(a) else NA } else NA
    data.frame(sid = s$sid[1], scenario = s$scenario[1],
               IgG4_0 = round(at(0, "IG4")), IgG4_m3 = round(at(91, "IG4")), IgG4_m12 = round(at(365, "IG4")),
               PB_0 = round(at(0, "PB")), PB_m3 = round(at(91, "PB")),
               Bili_0 = round(at(0, "BILI"), 1), Bili_w4 = round(at(28, "BILI"), 1),
               INF_w2 = round(at(14, "INF"), 2), first_remission_day = if (length(rem_t)) min(rem_t) else NA,
               relapse_day = rel, INF_m36 = round(at(1095, "INF"), 2),
               FE1_0 = round(at(0, "FE1")), FE1_m6 = round(at(182, "FE1")),
               HbA1c_0 = round(at(0, "HBA"), 1), HbA1c_m1 = round(at(30, "HBA"), 1), HbA1c_m12 = round(at(365, "HBA"), 1),
               Fib_0 = round(at(0, "FIB"), 2), Fib_m36 = round(at(1095, "FIB"), 2),
               Bcell_m6 = round(at(182, "BN")), stringsAsFactors = FALSE)
  }))
}

## =============================================================================
## Calibration and validation suite
## =============================================================================
aip_validate <- function(write = TRUE, path = NULL, n = 400) {
  if (is.null(path)) path <- if (file.exists("aip_mrgsolve_model.R")) "." else "autoimmune-pancreatitis"
  res <- list()
  add <- function(area, target, model, lower, upper, type, source)
    res[[length(res) + 1]] <<- data.frame(area = area, target = target, model = signif(model, 3), lower = lower,
                                          upper = upper, pass = is.finite(model) && model >= lower && model <= upper,
                                          type = type, source = source, stringsAsFactors = FALSE)
  rp <- aip_ref_par()
  ## ---- structural -----------------------------------------------------------
  x0 <- aip_steady(rp)
  u <- aip_run(c(rp, FREEZE = 1), init = x0, end = 730, delta = 730)
  add("Structural", "Untreated disease state is a fixed point (max |change| of AT, IgG4, plasmablasts, bilirubin over 2 y, %)",
      100 * max(abs(c(u$AT[2] / u$AT[1], u$IG4[2] / u$IG4[1], u$PB[2] / u$PB[1], u$BILI[2] / u$BILI[1]) - 1)), 0, 1,
      "structural", "-")
  h <- aip_healthy(rp)
  add("Structural", "Healthy state (AT ~ 0): serum IgG4 (mg/dL)", h[["IG4"]], 20, 70, "structural", "Hamano 2001: normal median 51")
  add("Structural", "Healthy state: faecal elastase-1 (ug/g)", 480 * (h[["ACI"]])^1.5, 300, 600, "structural", "normal > 200")
  add("Structural", "Healthy state: HbA1c (%)", h[["HBA"]], 4.8, 5.7, "structural", "-")
  hu <- aip_run(rp, init = h, end = 1825, delta = 1825)
  add("Structural", "Healthy state is stable over 5 y (AT stays < 0.01)", hu$AT[2], 0, 0.01, "structural", "-")
  ## ---- PK -------------------------------------------------------------------
  pk <- aip_run(rp, events = mrgsolve::ev(amt = 40, cmt = "PG"), end = 2, delta = 1 / 96)
  i <- which.max(pk$C_PRED); tl <- pk$time > pk$time[i] + 0.2 & pk$time < pk$time[i] + 0.6
  th <- log(2) / -coef(lm(log(C_PRED) ~ time, data = pk[tl, ]))[2] * 24
  add("PK", "Prednisolone terminal t1/2 (h)", th, 2, 4, "held-out", "Rose 1981 (2.6-3.6 h)")
  add("PK", "Prednisolone 40 mg: Cmax (mg/L)", max(pk$C_PRED), 0.4, 1.2, "held-out", "Rose 1981")
  rt <- aip_run(rp, events = aip_rtx(0), end = 200, delta = 1)
  tt <- rt$time >= 60 & rt$time <= 150
  add("PK", "Rituximab terminal t1/2 (d)", log(2) / -coef(lm(log(C_RTX) ~ time, data = rt[tt, ]))[2], 15, 25,
      "held-out", "Ng 2005 (~19 d)")
  add("PK", "Rituximab 1 g x2: CD20+ B cells at day 28 (% normal)", rt$BN[rt$time == 28], 0, 5, "held-out",
      "Carruthers 2015 (complete depletion)")
  rl <- aip_run(rp, events = aip_rtx(0), end = 600, delta = 1)
  trep <- rl$time[rl$time > 60 & rl$BN > 10][1]
  add("PK", "Rituximab 1 g x2: B-cell return above 10 % of normal (months)", trep / 30.4, 5, 12, "held-out",
      "Carruthers 2015; Wallace 2016 (repopulation ~ 6-9 mo)")
  ib <- aip_run(rp, events = aip_ineb(0), end = 365, delta = 1)
  ti <- ib$time >= 60 & ib$time <= 170
  add("PK", "Inebilizumab terminal t1/2 (d)", log(2) / -coef(lm(log(C_INEB) ~ time, data = ib[ti, ]))[2], 12, 25,
      "held-out", "Inebilizumab label (~18 d)")
  add("PK", "Inebilizumab d1/d15/wk26: CD19+ B cells at wk 52 (% normal)", ib$BN[ib$time == 364], 0, 20, "held-out",
      "MITIGATE: sustained depletion through week 52")
  az <- aip_run(rp, events = aip_aza(0, 2, 65, 180), end = 180, delta = 1)
  add("PK", "AZA 2 mg/kg, wild-type TPMT: RBC 6-TGN at steady state (pmol/8e8)", tail(az$TGN, 1), 180, 320,
      "held-out", "Dhaliwal 2012; Lennard 1989")
  ## ---- reference patient -------------------------------------------------------
  add("Natural history", "Untreated reference patient: serum IgG4 (mg/dL)", x0[["IG4"]], 300, 700, "fitted",
      "Hamano 2001 (median 663); Carruthers 2015 (mean 911 in elevated)")
  add("Natural history", "Untreated reference patient: plasmablasts (cells/mL)", x0[["PB"]], 3000, 7000, "fitted",
      "Wallace 2015 (median 4,698)")
  add("Natural history", "Untreated reference patient with IgG4-SC: bilirubin (mg/dL)", x0[["BILI"]], 3, 12, "fitted",
      "obstructive jaundice at presentation")
  nh <- aip_run(rp, init = x0, end = 3650, delta = 5)
  add("Natural history", "Untreated: fibrosis after 10 y (fraction of parenchyma)", tail(nh$FIB, 1), 0.45, 0.9, "held-out",
      "Hirano 2007; Kamisawa 2014 (untreated -> atrophy, stones, diabetes)")
  add("Natural history", "Untreated: no spontaneous remission of the reference patient within 2 y (INF at 2 y)",
      nh$INF[nh$time == 730], 0.5, 2, "falsifier", "Hirano 2007: 70 % unfavourable events untreated")
  ## ---- virtual population -------------------------------------------------------
  pop <- aip_vpop(n)
  id <- aip_pop_steady(pop[pop$TPMT > 0.1, ])
  add("Cohort", "Treatment-naive cohort: median serum IgG4 (mg/dL)", median(id$IG40), 250, 700, "fitted",
      "Hamano 2001 (663); Ghazale 2007")
  add("Cohort", "Treatment-naive cohort: IgG4 > 135 mg/dL (%)", .rate(id$IG40 > 135), 65, 90, "held-out",
      "Ghazale 2007 (76 % > 140); Wallace 2015 (36 % normal in IgG4-RD)")
  add("Cohort", "Treatment-naive cohort: median plasmablasts (cells/mL)", median(id$PB0), 2500, 8000, "held-out",
      "Wallace 2015 (4,698)")
  add("Cohort", "Treatment-naive cohort: obstructive jaundice, bilirubin > 3 mg/dL (%)", .rate(id$BILI0 > 3), 40, 75,
      "held-out", "Kamisawa 2009 (60 % treated for jaundice); Ghazale 2008 (77 % of IAC)")
  add("Cohort", "Treatment-naive cohort: faecal elastase-1 < 100 ug/g (%)", .rate(id$FE10 < 100), 45, 80, "held-out",
      "Frulloni 2010: 62 %")
  add("Cohort", "Treatment-naive cohort: mean faecal elastase-1 (ug/g)", mean(id$FE10), 60, 170, "held-out",
      "Frulloni 2010: 107 +/- 126")
  add("Cohort", "Treatment-naive cohort: diabetes, HbA1c >= 6.5 % (%)", .rate(id$HBA0 >= 6.5), 20, 70, "held-out",
      "Frulloni 2010: 24 %; Nishimori 2006: 66.5 % (survey)")
  ## standard induction + Masamune 2017 arms
  s_m <- aip_sim_pop(id, function(r) aip_pred(0, "jp", 1277, 5), end = 1277, delta = 7, add = c(14, 28, 84, 182))
  s_c <- aip_sim_pop(id, function(r) aip_pred(0, "jp", 182, 5), end = 1277, delta = 7, add = c(14, 28, 84, 182))
  add("Cohort: induction", "Prednisolone 0.6 mg/kg: pancreatic swelling reduced >= 50 % at 2 wk (%)",
      .rate(.atv(s_m, 14, "INF") <= 0.5 * id$INF_0[order(id$ID)]), 90, 100, "held-out", "Moon 2008 (2-week steroid trial: all AIP responded)")
  add("Cohort: induction", "Prednisolone 0.6 mg/kg: remission by 12 wk (%)", .rate(.atv(s_m, 84, "REM") == 1), 92, 100,
      "held-out", "Kamisawa 2009: 98 %; Hart 2013: 99 %")
  add("Cohort: induction", "Jaundiced patients: bilirubin < 1.2 mg/dL by 12 wk (%)",
      .rate(.atv(s_m, 84, "BILI")[id$BILI0[order(id$ID)] > 3] < 1.2), 85, 100, "held-out",
      "Ghazale 2008: stents removed in 17/18 (94 %)")
  ig12 <- .atv(s_m, 364, "IG4"); el <- id$IG40[order(id$ID)] > 135
  add("Cohort: induction", "Elevated IgG4: decreased on steroids at 3 mo (%)", .rate(.atv(s_m, 91, "IG4")[el] < id$IG40[order(id$ID)][el]),
      95, 100, "held-out", "Tabata 2011: decreased in all")
  add("Cohort: induction", "Elevated IgG4: normalised (< 135 mg/dL) at 1 y on maintenance (%)", .rate(ig12[el] < 135), 30, 65,
      "held-out", "Tabata 2011: 46 %")
  pbr <- .atv(s_m, 182, "PB")
  add("Cohort: induction", "Plasmablasts in steroid-induced remission at 6 mo (median, cells/mL)", median(pbr), 400, 2500,
      "held-out", "Wallace 2015: 1,419 in remission")
  fe6 <- .atv(s_m, 182, "FE1")
  add("Cohort: Frulloni 2010", "Faecal elastase-1 after steroids (6 mo, mean ug/g)", mean(fe6), 160, 330, "held-out",
      "Frulloni 2010: 237 +/- 193")
  add("Cohort: Frulloni 2010", "Faecal elastase-1 increased after steroids (%)", .rate(fe6 > id$FE10[order(id$ID)]), 90, 100,
      "held-out", "Frulloni 2010: increased in all")
  dm0 <- id$HBA0[order(id$ID)] >= 6.5; hb12 <- .atv(s_m, 364, "HBA"); hb0 <- id$HBA0[order(id$ID)]
  add("Cohort: Nishimori 2006", "Diabetes at diagnosis: glycaemic control improved at 1 y (HbA1c down >= 0.5 %) (%)",
      .rate((hb0 - hb12)[dm0] >= 0.5), 35, 75, "held-out", "Nishimori 2006: 55 % (onset with AIP), 36 % (pre-existing)")
  hb3 <- .atv(s_m, 91, "HBA")
  add("Cohort: Nishimori 2006", "No diabetes at diagnosis: new diabetes on steroids at 3 mo (%)", .rate(hb3[!dm0] >= 6.5), 0, 20,
      "held-out", "Nishimori 2006: < 20 % new or worse")
  ## Masamune 2017 RCT: identical induction; maintenance 5-7.5 mg for 3 y vs cessation at
  ## 26 wk. Relapses are counted from remission (week 12) to year 3 in both arms.
  r12 <- .atv(s_m, 84, "REM") == 1; ids <- sort(id$ID)[r12]
  sm2 <- s_m[s_m$ID %in% ids, ]; sc2 <- s_c[s_c$ID %in% ids, ]
  yy <- (1095 - 84) / 365.25
  rc <- .relapse(sc2, 84, yy); rm <- .relapse(sm2, 84, yy)
  add("Cohort: Masamune 2017", "Cessation at 26 wk: relapse within 3 y (%)", rc, 43, 73, "fitted", "Masamune 2017: 57.9 % (11/19)")
  add("Cohort: Masamune 2017", "Maintenance 5 mg for 3 y: relapse within 3 y (%)", rm, 10, 37, "fitted", "Masamune 2017: 23.3 % (7/30)")
  add("Cohort: Kamisawa 2009", "Relapse on maintenance / after stopping (ratio)", rm / max(rc, 1e-9), 0.25, 0.85, "held-out",
      "Kamisawa 2009: 23 % vs 34 % (ratio 0.68); Masamune 2017: 0.40")
  remc <- r12
  ## Hart 2013: relapse with vs without IgG4-SC (cessation practice)
  bil <- id$BINV[order(id$ID)][remc] > 0
  ttc <- .first_time(sc2, function(s) s$INF > 0.5 | s$BD > 0.5, 84) <= yy * 365.25
  add("Cohort: Hart 2013", "Relapse within 3 y after stopping: with / without IgG4-SC (ratio)",
      if (sum(!bil) >= 5) mean(ttc[bil]) / max(mean(ttc[!bil]), 1e-9) else NA, 1.3, 4, "held-out",
      "Hart 2013: 56 % vs 26 % (ratio 2.2)")
  ig6 <- .atv(sc2, 182, "IG4")
  add("Cohort: Tabata 2011", "IgG4 still > 135 mg/dL at steroid withdrawal: relapse within 3 y, elevated / normalised (ratio)",
      if (sum(ig6 <= 135) >= 5) mean(ttc[ig6 > 135]) / max(mean(ttc[ig6 <= 135]), 1e-9) else NA, 1.1, 5, "held-out",
      "Tabata 2011: IgG4 not normalised in 3/4 relapsers")
  ## Buijs 2014: low vs high dose induction; response = radiological improvement
  ## (pancreatic swelling down >= 50 %) and bilirubin < 1.2 mg/dL at 6 months
  s_l <- aip_sim_pop(id, function(r) aip_pred(0, "low", 182, 5), end = 182, delta = 7)
  resp <- function(s) .atv(s, 182, "INF") <= 0.5 * id$INF_0[order(id$ID)] & .atv(s, 182, "BILI") < 1.2
  add("Cohort: Buijs 2014", "Response at 6 mo: prednisolone 20 mg / 40 mg induction (ratio)",
      mean(resp(s_l)) / mean(resp(s_m)), 0.85, 1.05, "held-out", "Buijs 2014: comparable (10-60 mg)")
  ## MITIGATE (Stone 2025): 8-wk GC taper +/- inebilizumab; flare by week 52
  s_pl <- aip_sim_pop(id, function(r) aip_pred(0, "short", 56), end = 364, delta = 7, add = 56)
  s_in <- aip_sim_pop(id, function(r) .cmb(list(aip_pred(0, "short", 56), aip_ineb(0))), end = 364, delta = 7, add = 56)
  fl <- function(s) .rate(.first_time(s, function(x) x$INF > 0.5 | x$BD > 0.5, 56) <= 364 - 56)
  add("Cohort: MITIGATE", "Placebo + 8-wk GC taper: flare by week 52 (%)", fl(s_pl), 45, 75, "held-out", "Stone 2025: 60 %")
  add("Cohort: MITIGATE", "Inebilizumab + 8-wk GC taper: flare by week 52 (%)", fl(s_in), 2, 20, "held-out", "Stone 2025: 10 %")
  ## Carruthers 2015: rituximab without glucocorticoids
  s_r <- aip_sim_pop(id, function(r) aip_rtx(0), end = 365, delta = 7, add = 182)
  ini <- id$INF_0[order(id$ID)]
  add("Cohort: Carruthers 2015", "Rituximab 1 g x2 alone: response (inflammation down >= 50 %) at 6 mo (%)",
      .rate(.atv(s_r, 182, "INF") <= 0.5 * ini), 85, 100, "held-out", "Carruthers 2015: 97 %")
  add("Cohort: Carruthers 2015", "Rituximab alone: complete remission (inflammation < 0.1) at 6 mo (%)",
      .rate(.atv(s_r, 182, "INF") < 0.1 & .atv(s_r, 182, "BD") < 0.1), 30, 65, "held-out", "Carruthers 2015: 47 %")
  ige <- id$IG40[order(id$ID)] > 135
  add("Cohort: Carruthers 2015", "Rituximab alone, elevated IgG4: mean IgG4 fall at 6 mo (%)",
      100 * (1 - mean(.atv(s_r, 182, "IG4")[ige]) / mean(id$IG40[order(id$ID)][ige])), 35, 70, "held-out",
      "Carruthers 2015: 911 -> 422 mg/dL (-54 %)")
  add("Cohort: Wallace 2015", "Rituximab: plasmablasts fall at 3 mo (median %)",
      100 * median(1 - .atv(s_r, 91, "PB") / id$PB0[order(id$ID)]), 60, 100, "held-out", "Wallace 2015; Mattoo 2014")
  ## Majumder 2018: rituximab induction with or without maintenance (relapse-prone referral population)
  rpop <- id[id$ID %in% sort(id$ID)[remc][ttc], ]
  if (nrow(rpop) >= 10) {
    ind <- function(r) aip_rtx(0, 650, 4, 7)
    mnt <- function(r) .cmb(list(aip_rtx(0, 650, 4, 7), aip_rtx_maint(21)))
    s_i <- aip_sim_pop(rpop, ind, end = 1095 + 91, delta = 7)
    s_x <- aip_sim_pop(rpop, mnt, end = 1095 + 91, delta = 7)
    add("Cohort: Majumder 2018", "Relapse-prone, rituximab induction only: relapse within 3 y (%)", .relapse(s_i, 91, 3), 30, 65,
        "held-out", "Majumder 2018: 45 %")
    add("Cohort: Majumder 2018", "Relapse-prone, rituximab + maintenance 2 y: relapse within 3 y (%)", .relapse(s_x, 91, 3), 0, 25,
        "held-out", "Majumder 2018: 11 %")
    ## Hart 2013 (Mayo): relapse treated with steroids alone vs steroids + immunomodulator
    s_s <- aip_sim_pop(rpop, function(r) aip_pred(0, "jp", 182, 5), end = 1277, delta = 7)
    s_a <- aip_sim_pop(rpop, function(r) .cmb(list(aip_pred(0, "jp", 182, 5), aip_aza(14, 2, r$WT, 1263))), end = 1277, delta = 7)
    ra <- .relapse(s_a, 182, 3); rs <- .relapse(s_s, 182, 3)
    add("Cohort: Hart 2013", "Relapse-prone, steroid + AZA 2 mg/kg: relapse within 3 y on AZA (%)", ra, 25, 65, "held-out",
        "Hart 2013: nearly half relapse on immunomodulators")
    add("Cohort: Hart 2013", "Relapse-prone, re-treated with rituximab: remission at 6 mo (%)",
        .rate(.atv(s_x, 182, "REM") == 1), 70, 100, "held-out", "Hart 2013: 83 % (10/12)")
    add("Falsifier", "Relapse-prone: steroid + AZA does not prevent relapse as well as rituximab maintenance (AZA / RTX-maint relapse, ratio > 1.5)",
        ra / max(.relapse(s_x, 91, 3), 1), 1.5, 100, "falsifier", "Hart 2013; Majumder 2018")
  }
  ## falsifiers
  un <- aip_sim_pop(id, NULL, end = 365, delta = 365)
  add("Falsifier", "Untreated cohort: remission at 1 y (%)", .rate(.atv(un, 365, "REM") == 1), 0, 10, "falsifier",
      "Model has no spontaneous remission; see limitations (Kamisawa 2009: 74 % of untreated, mostly mild)")
  aa <- aip_sim_pop(id, function(r) aip_aza(0, 2, r$WT, 120), end = 28, delta = 14)
  add("Falsifier", "AZA monotherapy: pancreatic swelling reduced >= 50 % at 2 wk (%)", .rate(.atv(aa, 14, "INF") <= 0.5 * ini), 0, 10,
      "falsifier", "AZA is not an induction agent (onset over months)")
  bl <- aip_run(c(rp, WB = 0), events = aip_rtx(0), init = aip_steady(c(rp, WB = 0)), end = 182, delta = 182)
  add("Falsifier", "If T-cell activation did not need B cells (WB = 0), rituximab alone lowers inflammation by < 30 %",
      100 * (1 - bl$INF[2] / bl$INF[1]), -5, 30, "falsifier", "mechanism check (Mattoo 2016)")
  rr <- aip_run(rp, events = aip_rtx(0), init = x0, end = 182, delta = 1)
  ri <- aip_run(rp, events = aip_ineb(0), init = x0, end = 182, delta = 1)
  add("Falsifier", "Inebilizumab depletes CD19-low plasmablasts faster than rituximab (day-7 PB, INEB / RTX ratio < 0.8)",
      ri$PB[ri$time == 7] / rr$PB[rr$time == 7], 0, 0.8, "falsifier", "CD19 is on plasmablasts (Stone 2025)")
  out <- do.call(rbind, res)
  ss <- aip_scenario_summary()
  if (write) {
    utils::write.csv(out, file.path(path, "aip_calibration.csv"), row.names = FALSE)
    utils::write.csv(ss, file.path(path, "aip_scenarios.csv"), row.names = FALSE)
  }
  invisible(list(checks = out, scenarios = ss))
}

aip_validate_report <- function(v) {
  ck <- v$checks
  cat(sprintf("AIP QSP v2 - %d/%d checks pass\n", sum(ck$pass), nrow(ck)))
  for (ty in c("structural", "fitted", "held-out", "falsifier"))
    cat(sprintf("  %-10s %d/%d\n", ty, sum(ck$pass[ck$type == ty]), sum(ck$type == ty)))
  cat("\nAll checks\n")
  for (i in seq_len(nrow(ck))) cat(sprintf("  %s [%s] %s: %s (%s-%s) %s\n", if (ck$pass[i]) "PASS" else "MISS",
                                           ck$area[i], ck$target[i], ck$model[i], ck$lower[i], ck$upper[i], ck$source[i]))
  cat("\nScenario comparison\n")
  print(v$scenarios[, setdiff(names(v$scenarios), "scenario")], row.names = FALSE)
}

if (!interactive() && sys.nframe() == 0) {
  v <- aip_validate(write = TRUE)
  sink("aip_validation_output.txt"); cat("AIP QSP model v2.0 - validation run\n\n"); aip_validate_report(v); sink()
  aip_validate_report(v)
}
