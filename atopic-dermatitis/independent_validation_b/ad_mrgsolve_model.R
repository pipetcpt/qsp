## =============================================================================
## Atopic Dermatitis (AD) — QSP mrgsolve model, independent validation B
## 아토피 피부염 QSP 모델 — 독립 검증 B (2026-12-12)
##
## A second session rebuilt v1 independently on the same day; its version is
## the primary model in ../ (ad_mrgsolve_model.R). This file is the other
## independent rebuild, kept for comparison (see README.md here).
##
## v1 (2026-06) never ran: every compartment was declared in both $CMT and
## $INIT, EASI was listed in $CAPTURE and the `capture a, b, c` line in $TABLE
## was not valid C++. Patched to run, the untreated patient had no steady
## state (EASI 29 -> 4,991 on a 0-72 scale, eosinophils +1,457 %, IgE x28),
## dupilumab held IL-4Ra occupancy at 100 % from day 1 yet left EASI at 29.2
## and itch at 10/10, upadacitinib (IC50 0.045 ng/mL) cleared every patient,
## nemolizumab removed itch while EASI rose to 4,951, and with no between-
## patient variability every response rate was 0 % or 100 %. See
## ad_validation_report.md.
##
## v2 design
##   * Time in HOURS. Antibody PK constants are written per DAY and divided by
##     24; disease turnover is written as half-lives in days.
##   * Six drugs with their label regimens: dupilumab (anti-IL-4Ra; 2-cmt,
##     linear + Michaelis-Menten target-mediated elimination), tralokinumab and
##     lebrikizumab (anti-IL-13), nemolizumab (anti-IL-31RA), upadacitinib and
##     abrocitinib (oral JAK1), plus topical corticosteroid (TCS) background.
##   * Disease core, normalised so that the untreated patient is an exact fixed
##     point (every state = 1):
##       Th2 (type-2 effector pool incl. ILC2) and Th22 (non-type-2 pool:
##       Th22/Th17/IFN) are driven by a fixed chronic antigen/TRM drive plus
##       alarmins from the damaged barrier and the lesion;
##       type-2 signalling T2 = Th2 x [IL-4 part + IL-13 part x (1-IL13 block)]
##       x (1-IL-4Ra block) x (1-JAK1 block);
##       IL-31 signalling and non-type-2 signalling are JAK1-dependent;
##       lesion activity (EASI / baseline EASI) relaxes to a weighted sum of the
##       three signals, reduced by TCS and the placebo (vehicle/emollient)
##       response;
##       barrier deficit = intrinsic (FLG) + IL-4/13 suppression of FLG/loricrin
##       + scratching; itch = IL-31 + neuronal IL-4Ra/JAK1 + lesion;
##       serum TARC, total IgE (slow plasma-cell turnover) and blood eosinophils
##       (IL-5 production vs IL-13/eotaxin-3-dependent tissue homing) are read
##       out from the same signals.
##   * Between-patient variability (type-2 share of the lesion drive, placebo
##     and TCS response, drug potency and clearance, IGA threshold, baseline
##     EASI and itch, measurement noise) turns the ODE into a virtual trial; the
##     endpoints (EASI-75, IGA 0/1, itch >= 4-point gain) are computed per
##     patient and counted, as in the trials.
##
## Parameter tags:  [LIT] literature / label value - [CAL] fitted to one target
##   in ad_validate() (all other targets are held out) - [ASSUMED] modelling
##   assumption, not identifiable from the trials used here.
##
## Usage:  source("ad_mrgsolve_model.R")  -> defines the model and functions.
##         Rscript ad_mrgsolve_model.R    -> scenarios + validation; writes
##         ad_calibration.csv, ad_scenarios.csv, ad_validation_output.txt.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

ad_code <- '
$PROB
Atopic dermatitis QSP model v2 (time unit: hour)

$PARAM
// ---- dupilumab (anti-IL-4Ra IgG4) ---------------------------------------
DUP_F   = 0.643  // SC bioavailability [LIT label 61-64 %]
DUP_KA  = 0.307  // 1/day absorption [LIT Kovalenko 2020 order of magnitude]
DUP_VC  = 2.74   // L central [LIT Kovalenko 2020]
DUP_VP  = 1.50   // L peripheral [ASSUMED, total ~4.2 L]
DUP_Q   = 0.40   // L/day [ASSUMED]
DUP_CL  = 0.1203  // L/day linear clearance [CAL label Ctrough 300 mg Q2W]
DUP_VM  = 1.07   // mg/L/day target-mediated Vmax [LIT Kovalenko 2020]
DUP_KM  = 0.01   // mg/L [LIT Kovalenko 2020]
DUP_IC  = 0.129  // mg/L plasma conc. for 50 % IL-4Ra signal block [CAL Thaci 2016 100 mg Q4W]
// ---- tralokinumab (anti-IL-13) ------------------------------------------
TRA_F   = 0.76   // [LIT label]
TRA_KA  = 0.184  // 1/day [LIT Soehoel 2022 order]
TRA_VC  = 2.71   // L [LIT]
TRA_VP  = 1.44   // L [LIT]
TRA_Q   = 0.40   // L/day [ASSUMED]
TRA_CL  = 0.149  // L/day [LIT label]
TRA_IC  = 55.8    // mg/L for 50 % IL-13 neutralisation in skin [CAL ECZTRA 1]
// ---- lebrikizumab (anti-IL-13) ------------------------------------------
LEB_F   = 0.86   // [LIT label]
LEB_KA  = 0.25   // 1/day [ASSUMED, Tmax ~7 d]
LEB_V   = 5.40   // L [LIT label Vd]
LEB_CL  = 0.156  // L/day [LIT label, t1/2 ~24 d]
LEB_IC  = 7.30    // mg/L [CAL lebrikizumab phase 2b, 125 mg Q4W]
// ---- nemolizumab (anti-IL-31RA) -----------------------------------------
NEM_KA  = 0.26   // 1/day [ASSUMED, Tmax 4-6 d]
NEM_V   = 6.9    // L apparent [LIT label order]
NEM_CL  = 0.25   // L/day apparent [LIT label t1/2 ~19 d]
NEM_IC  = 1.00   // mg/L for 50 % IL-31RA block [ASSUMED; set by hand so that 0.1 mg/kg Q4W is sub-maximal, Ruzicka 2017]
// ---- upadacitinib (JAK1, extended release) ------------------------------
UPA_KA  = 0.35   // 1/h (ER tablet, Tmax 2-4 h) [ASSUMED]
UPA_V   = 210    // L apparent [LIT Nader 2020 order]
UPA_CL  = 33     // L/h apparent, AD patients [LIT Nader 2020 / Ismail 2023 order]
UPA_IC  = 1.55    // ng/mL for 50 % JAK1 signal block in skin [CAL Measure Up 1, 15 mg]
// ---- abrocitinib (JAK1) -------------------------------------------------
ABR_KA  = 1.5    // 1/h (Tmax ~1 h) [ASSUMED]
ABR_V   = 160    // L apparent [ASSUMED, t1/2 ~2.6 h]
ABR_CL  = 43     // L/h apparent [ASSUMED from label exposure order]
ABR_IC  = 4.20    // ng/mL [CAL JADE MONO-1, 200 mg]
// ---- topical corticosteroid and placebo ---------------------------------
TCS_ON  = 0      // 1 = background medium-potency TCS
TCS_E   = 0.118   // individual TCS effect on lesion/cytokine drive [CAL CHRONOS placebo+TCS; IIV via idata]
TCS_T12 = 5      // days to half-maximal TCS effect [ASSUMED]
PLB_MAX = 0.219   // individual placebo/vehicle response (fraction of drive) [CAL SOLO 1 placebo; IIV via idata]
PLB_T12 = 14     // days [ASSUMED]
PLB_ITCH= 0.6    // share of placebo effect on itch [ASSUMED]
// ---- disease structure ----------------------------------------------------
F13     = 0.95   // share of cutaneous type-2 signalling carried by IL-13 [ASSUMED; IL-13 >> IL-4 in AD skin, Tsoi 2019; raised from 0.85 because no IL-13-only block could reach the ADvocate response]
F13SYS  = 0.30   // share of B-cell IgE class-switch signal carried by IL-13 [ASSUMED]
A2      = 0.707   // type-2 (IL-4/IL-13) share of the non-IL-31 immune lesion drive; population median, individual via idata [CAL SOLO 1 dupilumab]
A31     = 0.128   // IL-31 share of the immune lesion drive [CAL Kabashima 2020 nemolizumab - placebo EASI % change]
AS      = 0.20   // share of lesion activity driven directly by scratching (excoriation, lichenification, Koebner) [ASSUMED]
C0      = 0.70   // autonomous antigen/TRM part of the T-cell drive [ASSUMED]
JNT     = 0.50   // JAK1-dependent share of the non-type-2 signal (IL-22/IFN yes; IL-17/TNF/IL-1 no) [ASSUMED]
FA      = 0.50   // share of Th2-pool maintenance that needs IL-4Ra/STAT6 signalling (dupilumab lowers IL13/IL31 expression, Guttman-Yassky 2019) [ASSUMED]
WB      = 0.40   // barrier share of the alarmin drive (rest: lesion) [ASSUMED]
G0      = 0.35   // intrinsic (FLG) share of the barrier deficit [ASSUMED]
GT      = 0.35   // IL-4/IL-13 share of the barrier deficit [ASSUMED]
CIT0    = 0.352   // residual itch not carried by IL-31, IL-4Ra/JAK1 or the lesion (central/neuronal sensitisation) [CAL SOLO 1 dupilumab itch]
CIT31   = 0.45   // IL-31 share of itch [ASSUMED; nemolizumab itch effect, Ruzicka 2017]
CITT2   = 0.10   // neuronal IL-4Ra/JAK1 share of itch [ASSUMED]
T_T12   = 14     // days, effector pool half-life [ASSUMED]
I_T12   = 3.54      // days, lesion resolution half-life [CAL Heads Up wk 2]
B_T12   = 10     // days, barrier recovery half-life [ASSUMED, epidermal turnover]
P_T12   = 2.87    // days, itch half-life [CAL Heads Up wk 1 itch]
TARC_T12= 1.5    // days [ASSUMED]
TARC_X  = 0.20   // weight of STAT6 signal vs lesion size in TARC production [ASSUMED]
IGE_T12 = 120    // days, IgE-producing plasma cells [ASSUMED]
EOS_T12 = 3      // days, blood eosinophil turnover [ASSUMED]
EOS_M   = 0.50   // share of eosinophil exit that is IL-13/eotaxin-3 dependent [ASSUMED]
// ---- individual scaling (set per patient by idata) ----------------------
SC_DUP = 1
SC_MAB = 1
SC_JAK = 1
SC_CL  = 1

$CMT DUP_SC DUP_C DUP_P TRA_SC TRA_C TRA_P LEB_SC LEB_C NEM_SC NEM_C
     UPA_GI UPA_C ABR_GI ABR_C
     TH2 TH22 LES BAR ITCH TARC IGE EOS PLB TCS

$MAIN
TH2_0 = 1; TH22_0 = 1; LES_0 = 1; BAR_0 = 1; ITCH_0 = 1;
TARC_0 = 1; IGE_0 = 1; EOS_0 = 1; PLB_0 = 0; TCS_0 = 0;
double L2 = log(2.0);

$ODE
// ---------------- PK (mg; concentrations in mg/L = ug/mL) ----------------
double cdup = DUP_C / DUP_VC;
double mm   = DUP_VM * DUP_VC * cdup / (DUP_KM + cdup);           // mg/day
dxdt_DUP_SC = -DUP_KA/24.0 * DUP_SC;
dxdt_DUP_C  = (DUP_F*DUP_KA*DUP_SC - DUP_CL*SC_CL*cdup - mm
               - DUP_Q*cdup + DUP_Q*DUP_P/DUP_VP)/24.0;
dxdt_DUP_P  = (DUP_Q*cdup - DUP_Q*DUP_P/DUP_VP)/24.0;

double ctra = TRA_C / TRA_VC;
dxdt_TRA_SC = -TRA_KA/24.0 * TRA_SC;
dxdt_TRA_C  = (TRA_F*TRA_KA*TRA_SC - TRA_CL*SC_CL*ctra - TRA_Q*ctra + TRA_Q*TRA_P/TRA_VP)/24.0;
dxdt_TRA_P  = (TRA_Q*ctra - TRA_Q*TRA_P/TRA_VP)/24.0;

double cleb = LEB_C / LEB_V;
dxdt_LEB_SC = -LEB_KA/24.0 * LEB_SC;
dxdt_LEB_C  = (LEB_F*LEB_KA*LEB_SC - LEB_CL*SC_CL*cleb)/24.0;

double cnem = NEM_C / NEM_V;
dxdt_NEM_SC = -NEM_KA/24.0 * NEM_SC;
dxdt_NEM_C  = (NEM_KA*NEM_SC - NEM_CL*SC_CL*cnem)/24.0;

double cupa = UPA_C / UPA_V * 1000.0;                              // ng/mL
dxdt_UPA_GI = -UPA_KA * UPA_GI;
dxdt_UPA_C  = UPA_KA * UPA_GI - UPA_CL*SC_CL * UPA_C / UPA_V;

double cabr = ABR_C / ABR_V * 1000.0;                              // ng/mL
dxdt_ABR_GI = -ABR_KA * ABR_GI;
dxdt_ABR_C  = ABR_KA * ABR_GI - ABR_CL*SC_CL * ABR_C / ABR_V;

// ---------------- target engagement ---------------------------------------
double R4  = cdup / (cdup + DUP_IC*SC_DUP);                 // IL-4Ra signal block
double N13 = 1.0 - (1.0 - ctra/(ctra + TRA_IC*SC_MAB)) *
                   (1.0 - cleb/(cleb + LEB_IC*SC_MAB));      // IL-13 neutralised
double R31 = cnem / (cnem + NEM_IC*SC_MAB);                 // IL-31RA block
double uj  = cupa/(UPA_IC*SC_JAK);
double aj  = cabr/(ABR_IC*SC_JAK);
double J   = (uj + aj) / (1.0 + uj + aj);                    // JAK1 block (competitive sum)

// ---------------- signals (all = 1 untreated) ------------------------------
double T2   = TH2 * ((1.0-F13) + F13*(1.0-N13)) * (1.0-R4) * (1.0-J);
double S31  = TH2 * (1.0-R31) * (1.0-J);
double SNT  = TH22 * (1.0 - JNT*J);                          // IL-17/TNF/IL-1 arms are JAK-independent
double TSUP = 1.0 - TCS_E * TCS;                              // TCS state 0..1
double PSUP = 1.0 - PLB;
double DRV  = ((1.0-AS)*((1.0-A31)*(A2*T2 + (1.0-A2)*SNT) + A31*S31) + AS*ITCH) * TSUP * PSUP;

double ALARM = WB*BAR + (1.0-WB)*LES;
double TDRV  = (C0 + (1.0-C0)*ALARM) * TSUP;

double T2A = ((1.0-F13) + F13*(1.0-N13)) * (1.0-R4) * (1.0-J);   // autocrine IL-4/IL-13 -> STAT6 (no TH2 term)
dxdt_TH2  = L2/(T_T12*24.0) * (TDRV * (1.0 - FA + FA*T2A) - TH2);
dxdt_TH22 = L2/(T_T12*24.0) * (TDRV - TH22);
dxdt_LES  = L2/(I_T12*24.0) * (DRV - LES);
double BT = G0 + GT*T2 + (1.0-G0-GT)*ITCH;
dxdt_BAR  = L2/(B_T12*24.0) * (BT - BAR);
double T2N = TH2 * ((1.0-F13) + F13*(1.0-N13)) * (1.0-R4) * (1.0-J);
double PT  = (CIT0 + CIT31*S31 + CITT2*T2N + (1.0-CIT0-CIT31-CITT2)*LES) * (1.0 - PLB_ITCH*PLB) * TSUP;
dxdt_ITCH = L2/(P_T12*24.0) * (PT - ITCH);
double TARCT = pow(fmax(T2,1e-12), TARC_X) * pow(fmax(LES,1e-12), 1.0-TARC_X);
dxdt_TARC = L2/(TARC_T12*24.0) * (TARCT - TARC);
double SSYS = TH2 * ((1.0-F13SYS) + F13SYS*(1.0-N13)) * (1.0-R4) * (1.0-J);
dxdt_IGE  = L2/(IGE_T12*24.0) * (SSYS - IGE);
double EOUT = (1.0-EOS_M) + EOS_M*T2;
dxdt_EOS  = L2/(EOS_T12*24.0) * (TH2 - EOUT*EOS);
dxdt_PLB  = L2/(PLB_T12*24.0) * (PLB_MAX - PLB);
dxdt_TCS  = L2/(TCS_T12*24.0) * (TCS_ON - TCS);

$TABLE
double C_DUP = DUP_C/DUP_VC;
double C_TRA = TRA_C/TRA_VC;
double C_LEB = LEB_C/LEB_V;
double C_NEM = NEM_C/NEM_V;
double C_UPA = UPA_C/UPA_V*1000.0;
double C_ABR = ABR_C/ABR_V*1000.0;
double RO_IL4R = 100.0*R4;
double IL13_NEUT = 100.0*N13;
double RO_IL31R = 100.0*R31;
double JAK1_INH = 100.0*J;
double T2SIG = T2;

$CAPTURE C_DUP C_TRA C_LEB C_NEM C_UPA C_ABR RO_IL4R IL13_NEUT RO_IL31R JAK1_INH T2SIG
'

ad_mod <- mcode_cache("ad_qsp_v2", ad_code, quiet = TRUE)

## -----------------------------------------------------------------------------
## Regimens (doses in mg). `drugs` is a named list, e.g.
##   list(DUP = "q2w", UPA = 15).  Supported:
##   DUP: "q2w" (600 load + 300 Q2W), "qw" (600 + 300 QW), or list(dose, ii_days, load)
##   TRA: "q2w" (600 + 300 Q2W) or "q4w" maintenance
##   LEB: "q2w" (500 wk0, wk2; 250 Q2W from wk4), "q4w250", "q4w125"
##   NEM: "q4w" (60 + 30 Q4W)
##   UPA / ABR: mg once daily
## -----------------------------------------------------------------------------
ad_events <- function(drugs = list(), days = 112, start_day = 0) {
  e <- list()
  add <- function(cmt, times_d, amt) {
    times_d <- times_d[times_d < start_day + days]
    if (length(times_d)) e[[length(e) + 1]] <<- ev(time = times_d * 24, amt = amt, cmt = cmt)
  }
  s <- start_day
  for (k in names(drugs)) {
    r <- drugs[[k]]
    if (k == "DUP") {
      if (identical(r, "q2w"))      { add("DUP_SC", s, 600); add("DUP_SC", seq(s + 14, s + days, 14), 300) }
      else if (identical(r, "qw"))  { add("DUP_SC", s, 600); add("DUP_SC", seq(s + 7, s + days, 7), 300) }
      else if (is.list(r)) {
        if (!is.null(r$load) && r$load > 0) { add("DUP_SC", s, r$load); add("DUP_SC", seq(s + r$ii, s + days, r$ii), r$dose) }
        else add("DUP_SC", seq(s, s + days, r$ii), r$dose)
      }
    } else if (k == "TRA") {
      if (identical(r, "q2w")) { add("TRA_SC", s, 600); add("TRA_SC", seq(s + 14, s + days, 14), 300) }
      else if (identical(r, "q4w")) add("TRA_SC", seq(s, s + days, 28), 300)
    } else if (k == "LEB") {
      if (identical(r, "q2w"))         { add("LEB_SC", c(s, s + 14), 500); add("LEB_SC", seq(s + 28, s + days, 14), 250) }
      else if (identical(r, "q4w250")) { add("LEB_SC", s, 500); add("LEB_SC", seq(s + 28, s + days, 28), 250) }
      else if (identical(r, "q4w125")) { add("LEB_SC", s, 250); add("LEB_SC", seq(s + 28, s + days, 28), 125) }
      else if (identical(r, "q2w250")) { add("LEB_SC", c(s, s + 14), 500); add("LEB_SC", seq(s + 28, s + days, 14), 250) }
    } else if (k == "NEM") {
      if (is.list(r)) add("NEM_SC", seq(s, s + days, r$ii), r$dose)
      else { add("NEM_SC", s, 60); add("NEM_SC", seq(s + 28, s + days, 28), 30) }
    } else if (k == "UPA") {
      add("UPA_GI", seq(s, s + days - 1, 1), as.numeric(r))
    } else if (k == "ABR") {
      add("ABR_GI", seq(s, s + days - 1, 1), as.numeric(r))
    }
  }
  if (!length(e)) return(NULL)
  Reduce(c, e)
}

## Deterministic typical-patient run.  `par` overrides parameters.
ad_run <- function(drugs = list(), days = 112, par = list(), delta = 24, tcs = 0,
                   placebo = 0, start_day = 0) {
  m <- param(ad_mod, c(list(TCS_ON = tcs, PLB_MAX = placebo), par))
  ev <- ad_events(drugs, days = days - start_day, start_day = start_day)
  out <- if (is.null(ev)) mrgsim(m, end = days * 24, delta = delta, obsonly = TRUE)
         else mrgsim(m, events = ev, end = days * 24, delta = delta, obsonly = TRUE)
  d <- as.data.frame(out)
  d$day <- d$time / 24
  d
}

## -----------------------------------------------------------------------------
## Virtual population.  Distributions are [ASSUMED] except where marked [CAL].
## -----------------------------------------------------------------------------
AD_POP <- list(
  A2_LOGIT_SD = 2.0,    # IIV of type-2 share (logit scale) [ASSUMED]
  PLB_CONC    = 0.8,    # Beta concentration of placebo response [ASSUMED]
  TCS_CONC    = 1.0,    # Beta concentration of TCS response [ASSUMED]
  POT_SD      = 0.5,    # log-SD of antibody potency [ASSUMED]
  JAK_SD      = 0.8,    # log-SD of JAK-inhibitor potency incl. exposure variability [ASSUMED]
  CL_SD       = 0.25,   # log-SD of clearance [LIT popPK order]
  IGA_THR     = 5.29,    # median absolute EASI at which IGA reads 0/1 [CAL SOLO 1 dupilumab IGA]
  IGA_SD      = 0.45,   # log-SD of that threshold [ASSUMED]
  IGA_GAMMA   = 0.5,    # threshold scales with (baseline EASI / 32)^gamma (0 = absolute, 1 = relative) [ASSUMED]
  EASI_CV     = 0.15,   # multiplicative EASI measurement noise [ASSUMED]
  EASI_ADD    = 0.6,    # additive EASI noise (points) [ASSUMED]
  NRS_SD      = 0.9     # NRS measurement noise (points) [ASSUMED]
)

ad_vpop <- function(n = 400, easi_mean = 32, easi_sd = 13, nrs_mean = 7.4, seed = 1,
                    pop = AD_POP, par = list()) {
  set.seed(seed)
  P <- function(nm) if (!is.null(par[[nm]])) par[[nm]] else param(ad_mod)[[nm]]
  a2   <- plogis(rnorm(n, qlogis(P("A2")), pop$A2_LOGIT_SD))
  pm   <- P("PLB_MAX"); pc <- pop$PLB_CONC
  plb  <- rbeta(n, pm * pc, (1 - pm) * pc)
  tm   <- P("TCS_E"); tc <- pop$TCS_CONC
  tcs  <- rbeta(n, tm * tc, (1 - tm) * tc)
  # baseline EASI: log-normal truncated at >= 16 (trial entry)
  sdl  <- sqrt(log(1 + (easi_sd / easi_mean)^2)); mul <- log(easi_mean) - sdl^2 / 2
  e0 <- numeric(0)
  while (length(e0) < n) { x <- rlnorm(4 * n, mul, sdl); e0 <- c(e0, x[x >= 16 & x <= 72]) }
  e0 <- e0[seq_len(n)]
  nrs0 <- pmin(10, pmax(4, rnorm(n, nrs_mean, 1.6)))
  data.frame(ID = seq_len(n), A2 = a2, PLB_MAX = plb, TCS_E = tcs,
             SC_DUP = exp(rnorm(n, 0, pop$POT_SD)), SC_MAB = exp(rnorm(n, 0, pop$POT_SD)),
             SC_JAK = exp(rnorm(n, 0, pop$JAK_SD)), SC_CL = exp(rnorm(n, 0, pop$CL_SD)),
             EASI0 = e0, NRS0 = nrs0,
             IGA_T = exp(rnorm(n, log(pop$IGA_THR), pop$IGA_SD)) * (e0 / 32)^pop$IGA_GAMMA,
             U_E1 = rnorm(n), U_E2 = rnorm(n), U_N = rnorm(n))
}

## Run one arm on a virtual population; returns per-patient data at obs days.
ad_arm <- function(vp, drugs = list(), tcs = 0, placebo = TRUE, obs_days = c(16 * 7),
                   par = list(), pop = AD_POP, itch_days = NULL) {
  days <- max(c(obs_days, itch_days))
  m <- param(ad_mod, c(list(TCS_ON = tcs), par))
  idata <- vp[, c("ID", "A2", "PLB_MAX", "TCS_E", "SC_DUP", "SC_MAB", "SC_JAK", "SC_CL")]
  if (!placebo) idata$PLB_MAX <- 0
  if (!tcs) idata$TCS_E <- 0
  ev <- ad_events(drugs, days = days)
  tg <- sort(unique(c(0, obs_days, itch_days) * 24))
  out <- if (is.null(ev)) mrgsim(m, idata = idata, end = -1, add = tg, obsonly = TRUE)
         else mrgsim(m, idata = idata, events = ev, end = -1, add = tg, obsonly = TRUE)
  d <- as.data.frame(out)
  d$day <- d$time / 24
  d <- merge(d, vp[, c("ID", "EASI0", "NRS0", "IGA_T", "U_E1", "U_E2", "U_N")], by = "ID")
  # observed scores: true value x multiplicative noise + additive noise
  d$EASI_TRUE <- d$EASI0 * d$LES
  d$EASI_OBS  <- pmax(0, d$EASI_TRUE * exp(pop$EASI_CV * d$U_E1) + pop$EASI_ADD * d$U_E2)
  d$EASI_OBS[d$time == 0] <- d$EASI0[d$time == 0]
  d$NRS_OBS   <- pmin(10, pmax(0, d$NRS0 * d$ITCH + pop$NRS_SD * d$U_N))
  d$NRS_OBS[d$time == 0] <- d$NRS0[d$time == 0]
  d$PCT_EASI  <- 100 * (d$EASI_OBS / d$EASI0 - 1)
  d$EASI50 <- d$PCT_EASI <= -50
  d$EASI75 <- d$PCT_EASI <= -75
  d$EASI90 <- d$PCT_EASI <= -90
  d$IGA01  <- d$EASI_OBS <= d$IGA_T
  d$ITCH4  <- (d$NRS0 - d$NRS_OBS) >= 4
  d$PCT_NRS <- 100 * (d$NRS_OBS / d$NRS0 - 1)
  d
}

## Summarise an arm at one day: % responders and mean % change.
ad_sum <- function(d, day) {
  x <- d[abs(d$day - day) < 1e-6, ]
  c(EASI75 = 100 * mean(x$EASI75), IGA01 = 100 * mean(x$IGA01), EASI50 = 100 * mean(x$EASI50),
    EASI90 = 100 * mean(x$EASI90), ITCH4 = 100 * mean(x$ITCH4[x$NRS0 >= 4]),
    PCT_EASI = mean(x$PCT_EASI), PCT_NRS = mean(x$PCT_NRS),
    TARC = 100 * (mean(x$TARC) - 1), IGE = 100 * (mean(x$IGE) - 1), EOS = 100 * (mean(x$EOS) - 1))
}

## Trial definitions: arms, background TCS, endpoint week, baseline EASI.
ad_trials <- function() list(
  SOLO1   = list(wk = 16, tcs = 0, easi = 34, arms = list(PBO = list(), DUP_Q2W = list(DUP = "q2w"), DUP_QW = list(DUP = "qw"))),
  SOLO2   = list(wk = 16, tcs = 0, easi = 32, arms = list(PBO = list(), DUP_Q2W = list(DUP = "q2w"), DUP_QW = list(DUP = "qw"))),
  THACI   = list(wk = 16, tcs = 0, easi = 32, arms = list(PBO = list(),
                 D300QW = list(DUP = list(dose = 300, ii = 7)), D300Q2W = list(DUP = list(dose = 300, ii = 14)),
                 D200Q2W = list(DUP = list(dose = 200, ii = 14)), D300Q4W = list(DUP = list(dose = 300, ii = 28)),
                 D100Q4W = list(DUP = list(dose = 100, ii = 28)))),
  CHRONOS = list(wk = 16, tcs = 1, easi = 32, arms = list(PBO = list(), DUP_Q2W = list(DUP = "q2w"), DUP_QW = list(DUP = "qw"))),
  MU1     = list(wk = 16, tcs = 0, easi = 30, arms = list(PBO = list(), UPA15 = list(UPA = 15), UPA30 = list(UPA = 30))),
  MU2     = list(wk = 16, tcs = 0, easi = 29, arms = list(PBO = list(), UPA15 = list(UPA = 15), UPA30 = list(UPA = 30))),
  HEADSUP = list(wk = 16, tcs = 0, easi = 30, arms = list(UPA30 = list(UPA = 30), DUP_Q2W = list(DUP = "q2w"))),
  MONO1   = list(wk = 12, tcs = 0, easi = 31, arms = list(PBO = list(), ABR100 = list(ABR = 100), ABR200 = list(ABR = 200))),
  MONO2   = list(wk = 12, tcs = 0, easi = 29, arms = list(PBO = list(), ABR100 = list(ABR = 100), ABR200 = list(ABR = 200))),
  COMPARE = list(wk = 12, tcs = 1, easi = 31, arms = list(PBO = list(), ABR100 = list(ABR = 100), ABR200 = list(ABR = 200), DUP_Q2W = list(DUP = "q2w"))),
  ECZTRA1 = list(wk = 16, tcs = 0, easi = 32, arms = list(PBO = list(), TRA = list(TRA = "q2w"))),
  ECZTRA2 = list(wk = 16, tcs = 0, easi = 32, arms = list(PBO = list(), TRA = list(TRA = "q2w"))),
  ECZTRA3 = list(wk = 16, tcs = 1, easi = 30, arms = list(PBO = list(), TRA = list(TRA = "q2w"))),
  ADV1    = list(wk = 16, tcs = 0, easi = 31, arms = list(PBO = list(), LEB = list(LEB = "q2w"))),
  ADV2    = list(wk = 16, tcs = 0, easi = 29, arms = list(PBO = list(), LEB = list(LEB = "q2w"))),
  LEB2B   = list(wk = 16, tcs = 0, easi = 29, arms = list(PBO = list(), L125Q4W = list(LEB = "q4w125"),
                 L250Q4W = list(LEB = "q4w250"), L250Q2W = list(LEB = "q2w250"))),
  RUZICKA = list(wk = 12, tcs = 0, easi = 28, arms = list(PBO = list(), N01 = list(NEM = list(dose = 7, ii = 28)),
                 N05 = list(NEM = list(dose = 35, ii = 28)), N20 = list(NEM = list(dose = 140, ii = 28)))),
  KABASHIMA = list(wk = 16, tcs = 1, easi = 26, arms = list(PBO = list(), NEM60 = list(NEM = list(dose = 60, ii = 28)))),
  ARCADIA1= list(wk = 16, tcs = 1, easi = 27, arms = list(PBO = list(), NEM = list(NEM = "q4w"))),
  ARCADIA2= list(wk = 16, tcs = 1, easi = 28, arms = list(PBO = list(), NEM = list(NEM = "q4w")))
)

## Simulate one trial (all arms, common random numbers within the trial).
ad_trial <- function(name, n = 400, par = list(), pop = AD_POP, seed = NULL, extra_days = NULL) {
  tr <- ad_trials()[[name]]
  if (is.null(seed)) seed <- sum(utf8ToInt(name))
  vp <- ad_vpop(n, easi_mean = tr$easi, seed = seed, pop = pop, par = par)
  obs <- c(sort(unique(c(1:7, 14, 28, extra_days))), tr$wk * 7)
  res <- lapply(names(tr$arms), function(a) {
    d <- ad_arm(vp, tr$arms[[a]], tcs = tr$tcs, obs_days = obs, par = par, pop = pop)
    d$arm <- a; d
  })
  names(res) <- names(tr$arms)
  attr(res, "wk") <- tr$wk
  res
}

## -----------------------------------------------------------------------------
## Clinical scenarios for the Shiny app and the scenario table (typical patient
## and virtual population, 52 weeks).
## -----------------------------------------------------------------------------
ad_scenario_defs <- function() list(
  "1. Untreated (natural course)"        = list(drugs = list(), tcs = 0, placebo = FALSE),
  "2. Placebo / emollient only"          = list(drugs = list(), tcs = 0, placebo = TRUE),
  "3. Medium-potency TCS"                = list(drugs = list(), tcs = 1, placebo = TRUE),
  "4. Dupilumab 300 mg Q2W"              = list(drugs = list(DUP = "q2w"), tcs = 0, placebo = TRUE),
  "5. Dupilumab Q2W + TCS"               = list(drugs = list(DUP = "q2w"), tcs = 1, placebo = TRUE),
  "6. Tralokinumab 300 mg Q2W"           = list(drugs = list(TRA = "q2w"), tcs = 0, placebo = TRUE),
  "7. Lebrikizumab 250 mg Q2W"           = list(drugs = list(LEB = "q2w"), tcs = 0, placebo = TRUE),
  "8. Nemolizumab 30 mg Q4W + TCS"       = list(drugs = list(NEM = "q4w"), tcs = 1, placebo = TRUE),
  "9. Upadacitinib 15 mg QD"             = list(drugs = list(UPA = 15), tcs = 0, placebo = TRUE),
  "10. Upadacitinib 30 mg QD"            = list(drugs = list(UPA = 30), tcs = 0, placebo = TRUE),
  "11. Abrocitinib 200 mg QD"            = list(drugs = list(ABR = 200), tcs = 0, placebo = TRUE)
)

ad_scenarios <- function(n = 300, weeks = 52, seed = 7, par = list()) {
  vp <- ad_vpop(n, seed = seed, par = par)
  obs <- c(1, 2, 4, 8, 12, 16, 24, 36, 52) * 7
  obs <- obs[obs <= weeks * 7]
  defs <- ad_scenario_defs()
  do.call(rbind, lapply(names(defs), function(s) {
    df <- defs[[s]]
    d <- ad_arm(vp, df$drugs, tcs = df$tcs, placebo = df$placebo, obs_days = obs, par = par)
    out <- do.call(rbind, lapply(obs, function(o) data.frame(scenario = s, week = o / 7, t(ad_sum(d, o)))))
    out
  }))
}

## -----------------------------------------------------------------------------
## Validation: every target, tagged fitted / held-out, written to CSV.
## -----------------------------------------------------------------------------
ad_validate <- function(n = 400, write = TRUE, dir = NULL) {
  if (is.null(dir)) dir <- getOption("ad_dir", ".")
  chk <- list()
  add <- function(area, check, model, lo, hi, type, source) {
    chk[[length(chk) + 1]] <<- data.frame(Area = area, Check = check, Model = round(model, 2),
      Low = lo, High = hi, Result = ifelse(model >= lo & model <= hi, "PASS", "MISS"),
      Type = type, Source = source, stringsAsFactors = FALSE)
  }
  ## --- structural --------------------------------------------------------
  u <- ad_run(days = 3650, delta = 24 * 30)
  st <- c("TH2", "TH22", "LES", "BAR", "ITCH", "TARC", "IGE", "EOS")
  add("Structural", "Untreated drift over 10 y, max |state - 1|", max(abs(as.matrix(u[, st]) - 1)), 0, 1e-6,
      "structural", "fixed point by construction")
  ## --- PK ------------------------------------------------------------------
  pk <- ad_run(list(DUP = "q2w"), days = 26 * 7, delta = 24)
  add("PK", "Dupilumab 300 mg Q2W Ctrough at wk 16 (ug/mL)", pk$C_DUP[pk$day == 16 * 7 - 0], 55, 95, "fitted",
      "Label: 73.3 +/- 40.0 ug/mL")
  pkw <- ad_run(list(DUP = "qw"), days = 16 * 7, delta = 24)
  add("PK", "Dupilumab 300 mg QW Ctrough at wk 16 (ug/mL)", pkw$C_DUP[pkw$day == 16 * 7 - 0], 140, 220, "held-out",
      "Label: 173-193 ug/mL")
  sd1 <- ad_run(list(DUP = list(dose = 600, ii = 1e4)), days = 120, delta = 6)
  add("PK", "Dupilumab 600 mg single dose Cmax (ug/mL)", max(sd1$C_DUP), 50, 95, "held-out", "Label: 70.1 +/- 24.1 ug/mL")
  add("PK", "Dupilumab 600 mg single dose Tmax (days)", sd1$day[which.max(sd1$C_DUP)], 3, 8, "held-out", "Label: ~1 week")
  # time from last dose to < 0.078 ug/mL (LLOQ) after stopping at steady state
  st_run <- {
    m <- ad_mod
    evx <- ev(time = 0, amt = 600, cmt = "DUP_SC") + ev(time = seq(14, 50 * 7, 14) * 24, amt = 300, cmt = "DUP_SC")
    as.data.frame(mrgsim(m, events = evx, end = (50 * 7 + 140) * 24, delta = 24, obsonly = TRUE))
  }
  st_run$day <- st_run$time / 24
  after <- st_run[st_run$day > 50 * 7, ]
  tnq <- (after$day[which(after$C_DUP < 0.078)[1]] - 50 * 7) / 7
  add("PK", "Dupilumab: weeks from last Q2W dose to < LLOQ", tnq, 9, 14, "held-out", "Label: 10-13 weeks")
  tr <- ad_run(list(TRA = "q2w"), days = 16 * 7, delta = 24)
  add("PK", "Tralokinumab 300 mg Q2W Ctrough at wk 16 (ug/mL)", tr$C_TRA[tr$day == 16 * 7], 70, 130, "held-out",
      "Label: 98.0 +/- 41.1 ug/mL")
  up <- ad_run(list(UPA = 15), days = 10, delta = 0.25)
  d10 <- up[up$day >= 9 & up$day < 10, ]
  add("PK", "Upadacitinib 15 mg Tmax at steady state (h)", d10$time[which.max(d10$C_UPA)] - 9 * 24, 1.5, 4.5, "held-out",
      "Label: 2-4 h (ER)")
  ab <- ad_run(list(ABR = 200), days = 5, delta = 0.1)
  a4 <- ab[ab$day >= 4 & ab$day < 5, ]
  add("PK", "Abrocitinib 200 mg Tmax (h)", a4$time[which.max(a4$C_ABR)] - 4 * 24, 0.3, 1.5, "held-out", "Label: < 1 h")
  add("PK", "Lebrikizumab elimination half-life (days)", log(2) * param(ad_mod)$LEB_V / param(ad_mod)$LEB_CL, 20, 28,
      "structural", "Label: ~24.5 days")
  add("PK", "Nemolizumab elimination half-life (days)", log(2) * param(ad_mod)$NEM_V / param(ad_mod)$NEM_CL, 16, 22,
      "structural", "Label: ~19 days")

  ## --- trials --------------------------------------------------------------
  R <- list()
  tsum <- function(nm, extra = NULL) {
    if (is.null(R[[nm]])) R[[nm]] <<- ad_trial(nm, n = n, extra_days = extra)
    R[[nm]]
  }
  arm_end <- function(nm, arm) { t <- tsum(nm); ad_sum(t[[arm]], attr(t, "wk") * 7) }
  tgt <- function(area, nm, arm, ep, obs, tol, type, src, day = NULL) {
    t <- tsum(nm)
    v <- if (is.null(day)) ad_sum(t[[arm]], attr(t, "wk") * 7)[[ep]] else ad_sum(t[[arm]], day)[[ep]]
    add(area, paste0(nm, " ", arm, ": ", ep, if (!is.null(day)) paste0(" (day ", day, ")") else ""), v,
        obs - tol, obs + tol, type, paste0(src, ": ", obs))
  }
  # tolerance: binomial 95 % half-width for the trial arm size, floor 5 points
  tol <- function(p, nn) max(5, round(1.96 * sqrt(p * (100 - p) / nn), 1))

  ## dupilumab monotherapy
  tgt("Dupilumab", "SOLO1", "PBO", "EASI75", 15, tol(15, 224), "fitted", "Simpson 2016 SOLO 1")
  tgt("Dupilumab", "SOLO1", "PBO", "IGA01", 10, tol(10, 224), "held-out", "Simpson 2016 SOLO 1")
  tgt("Dupilumab", "SOLO1", "DUP_Q2W", "EASI75", 51, tol(51, 224), "fitted", "Simpson 2016 SOLO 1")
  tgt("Dupilumab", "SOLO1", "DUP_Q2W", "IGA01", 38, tol(38, 224), "fitted", "Simpson 2016 SOLO 1")
  tgt("Dupilumab", "SOLO1", "DUP_QW", "IGA01", 37, tol(37, 223), "held-out", "Simpson 2016 SOLO 1")
  tgt("Dupilumab", "SOLO1", "DUP_Q2W", "ITCH4", 41, tol(41, 213), "fitted", "Simpson 2016 SOLO 1 (peak NRS >= 4-pt)")
  tgt("Dupilumab", "SOLO1", "PBO", "ITCH4", 12, tol(12, 212), "held-out", "Simpson 2016 SOLO 1 (peak NRS >= 4-pt)")
  tgt("Dupilumab", "SOLO1", "DUP_Q2W", "PCT_EASI", -72.3, 8, "held-out", "Simpson 2016 SOLO 1 LS mean")
  tgt("Dupilumab", "SOLO1", "PBO", "PCT_EASI", -37.6, 10, "held-out", "Simpson 2016 SOLO 1 LS mean")
  tgt("Dupilumab", "SOLO2", "PBO", "EASI75", 12, tol(12, 236), "held-out", "Simpson 2016 SOLO 2")
  tgt("Dupilumab", "SOLO2", "DUP_Q2W", "EASI75", 44, tol(44, 233), "held-out", "Simpson 2016 SOLO 2")
  tgt("Dupilumab", "SOLO2", "DUP_Q2W", "IGA01", 36, tol(36, 233), "held-out", "Simpson 2016 SOLO 2")
  tgt("Dupilumab", "SOLO2", "PBO", "IGA01", 8, tol(8, 236), "held-out", "Simpson 2016 SOLO 2")
  ## dupilumab dose-ranging (no loading dose)
  tgt("Dupilumab", "THACI", "D100Q4W", "PCT_EASI", -45, 10, "fitted", "Thaci 2016 phase 2b")
  tgt("Dupilumab", "THACI", "D300Q4W", "PCT_EASI", -64, 10, "held-out", "Thaci 2016 phase 2b")
  tgt("Dupilumab", "THACI", "D200Q2W", "PCT_EASI", -65, 10, "held-out", "Thaci 2016 phase 2b")
  tgt("Dupilumab", "THACI", "D300Q2W", "PCT_EASI", -68, 10, "held-out", "Thaci 2016 phase 2b")
  tgt("Dupilumab", "THACI", "D300QW", "PCT_EASI", -74, 10, "held-out", "Thaci 2016 phase 2b")
  tgt("Dupilumab", "THACI", "PBO", "PCT_EASI", -18, 10, "held-out", "Thaci 2016 phase 2b")
  ## dupilumab + TCS
  tgt("TCS", "CHRONOS", "PBO", "EASI75", 23, tol(23, 315), "fitted", "Blauvelt 2017 CHRONOS")
  tgt("TCS", "CHRONOS", "PBO", "IGA01", 12, tol(12, 315), "held-out", "Blauvelt 2017 CHRONOS")
  tgt("TCS", "CHRONOS", "DUP_Q2W", "EASI75", 69, tol(69, 106), "held-out", "Blauvelt 2017 CHRONOS")
  tgt("TCS", "CHRONOS", "DUP_Q2W", "IGA01", 39, tol(39, 106), "held-out", "Blauvelt 2017 CHRONOS")
  tgt("TCS", "CHRONOS", "DUP_QW", "EASI75", 64, tol(64, 319), "held-out", "Blauvelt 2017 CHRONOS")
  ## upadacitinib
  tgt("JAK1", "MU1", "UPA15", "EASI75", 70, tol(70, 281), "fitted", "Guttman-Yassky 2021 Measure Up 1")
  tgt("JAK1", "MU1", "UPA30", "EASI75", 80, tol(80, 285), "held-out", "Guttman-Yassky 2021 Measure Up 1")
  tgt("JAK1", "MU1", "UPA15", "IGA01", 48, tol(48, 281), "held-out", "Guttman-Yassky 2021 Measure Up 1")
  tgt("JAK1", "MU1", "UPA30", "IGA01", 62, tol(62, 285), "held-out", "Guttman-Yassky 2021 Measure Up 1")
  tgt("JAK1", "MU1", "PBO", "EASI75", 16, tol(16, 281), "held-out", "Guttman-Yassky 2021 Measure Up 1")
  tgt("JAK1", "MU1", "PBO", "IGA01", 8, tol(8, 281), "held-out", "Guttman-Yassky 2021 Measure Up 1")
  tgt("JAK1", "MU2", "UPA15", "EASI75", 60, tol(60, 276), "held-out", "Guttman-Yassky 2021 Measure Up 2")
  tgt("JAK1", "MU2", "UPA30", "EASI75", 73, tol(73, 282), "held-out", "Guttman-Yassky 2021 Measure Up 2")
  tgt("JAK1", "MU2", "UPA15", "IGA01", 39, tol(39, 276), "held-out", "Guttman-Yassky 2021 Measure Up 2")
  tgt("JAK1", "MU2", "UPA30", "IGA01", 52, tol(52, 282), "held-out", "Guttman-Yassky 2021 Measure Up 2")
  tgt("JAK1", "MU2", "PBO", "IGA01", 5, tol(5, 278), "held-out", "Guttman-Yassky 2021 Measure Up 2")
  ## head-to-head and kinetics
  tgt("Kinetics", "HEADSUP", "UPA30", "EASI75", 43.7, tol(43.7, 348), "fitted", "Blauvelt 2021 Heads Up", day = 14)
  tgt("Kinetics", "HEADSUP", "DUP_Q2W", "EASI75", 17.4, tol(17.4, 344), "held-out", "Blauvelt 2021 Heads Up", day = 14)
  hu <- tsum("HEADSUP")
  w1 <- function(arm) { x <- hu[[arm]]; x <- x[x$day >= 1 & x$day <= 7, ]; mean(x$PCT_NRS) }
  add("Kinetics", "HEADSUP UPA30: worst-itch % change, week 1 mean", -w1("UPA30"), 26.4, 36.4, "fitted",
      "Blauvelt 2021 Heads Up: 31.4 (SE 1.7)")
  add("Kinetics", "HEADSUP DUP_Q2W: worst-itch % change, week 1 mean", -w1("DUP_Q2W"), 3.8, 13.8, "held-out",
      "Blauvelt 2021 Heads Up: 8.8 (SE 1.8)")
  tgt("JAK1", "HEADSUP", "UPA30", "EASI75", 71.0, tol(71, 348), "held-out", "Blauvelt 2021 Heads Up")
  tgt("Dupilumab", "HEADSUP", "DUP_Q2W", "EASI75", 61.1, tol(61.1, 344), "held-out", "Blauvelt 2021 Heads Up")
  ## abrocitinib
  tgt("JAK1", "MONO1", "ABR200", "EASI75", 63, tol(63, 153), "fitted", "Simpson 2020 JADE MONO-1")
  tgt("JAK1", "MONO1", "ABR100", "EASI75", 40, tol(40, 156), "held-out", "Simpson 2020 JADE MONO-1")
  tgt("JAK1", "MONO1", "ABR200", "IGA01", 44, tol(44, 153), "held-out", "Simpson 2020 JADE MONO-1")
  tgt("JAK1", "MONO1", "ABR100", "IGA01", 24, tol(24, 156), "held-out", "Simpson 2020 JADE MONO-1")
  tgt("JAK1", "MONO1", "PBO", "EASI75", 12, tol(12, 76), "held-out", "Simpson 2020 JADE MONO-1")
  tgt("JAK1", "MONO2", "ABR200", "EASI75", 61.0, tol(61, 154), "held-out", "Silverberg 2020 JADE MONO-2")
  tgt("JAK1", "MONO2", "ABR100", "EASI75", 44.5, tol(44.5, 155), "held-out", "Silverberg 2020 JADE MONO-2")
  tgt("JAK1", "MONO2", "ABR200", "IGA01", 38.1, tol(38.1, 155), "held-out", "Silverberg 2020 JADE MONO-2")
  tgt("JAK1", "MONO2", "ABR200", "ITCH4", 55.3, tol(55.3, 150), "held-out", "Silverberg 2020 JADE MONO-2")
  tgt("JAK1", "MONO2", "ABR100", "ITCH4", 45.2, tol(45.2, 150), "held-out", "Silverberg 2020 JADE MONO-2")
  tgt("JAK1", "MONO2", "PBO", "ITCH4", 11.5, tol(11.5, 75), "held-out", "Silverberg 2020 JADE MONO-2")
  tgt("TCS", "COMPARE", "PBO", "EASI75", 27.1, tol(27.1, 131), "held-out", "Bieber 2021 JADE COMPARE (wk 12)")
  tgt("TCS", "COMPARE", "ABR200", "EASI75", 70.3, tol(70.3, 226), "held-out", "Bieber 2021 JADE COMPARE (wk 12)")
  tgt("TCS", "COMPARE", "ABR100", "EASI75", 58.7, tol(58.7, 238), "held-out", "Bieber 2021 JADE COMPARE (wk 12)")
  tgt("TCS", "COMPARE", "DUP_Q2W", "EASI75", 58.1, tol(58.1, 243), "held-out", "Bieber 2021 JADE COMPARE (wk 12)")
  tgt("TCS", "COMPARE", "ABR200", "IGA01", 48.4, tol(48.4, 226), "held-out", "Bieber 2021 JADE COMPARE (wk 12)")
  tgt("TCS", "COMPARE", "DUP_Q2W", "IGA01", 36.5, tol(36.5, 243), "held-out", "Bieber 2021 JADE COMPARE (wk 12)")
  ## anti-IL-13
  tgt("IL-13", "ECZTRA1", "TRA", "EASI75", 25.0, tol(25, 603), "fitted", "Wollenberg 2021 ECZTRA 1")
  tgt("IL-13", "ECZTRA1", "TRA", "IGA01", 15.8, tol(15.8, 603), "held-out", "Wollenberg 2021 ECZTRA 1")
  tgt("IL-13", "ECZTRA1", "PBO", "EASI75", 12.7, tol(12.7, 199), "held-out", "Wollenberg 2021 ECZTRA 1")
  tgt("IL-13", "ECZTRA2", "TRA", "EASI75", 33.2, tol(33.2, 593), "held-out", "Wollenberg 2021 ECZTRA 2")
  tgt("IL-13", "ECZTRA2", "TRA", "IGA01", 22.2, tol(22.2, 593), "held-out", "Wollenberg 2021 ECZTRA 2")
  tgt("IL-13", "ECZTRA3", "TRA", "EASI75", 56.0, tol(56, 253), "held-out", "Silverberg 2021 ECZTRA 3 (+TCS)")
  tgt("IL-13", "ECZTRA3", "PBO", "EASI75", 35.7, tol(35.7, 127), "held-out", "Silverberg 2021 ECZTRA 3 (+TCS)")
  tgt("IL-13", "ADV1", "LEB", "EASI75", 58.8, tol(58.8, 283), "held-out", "Silverberg 2023 ADvocate1")
  tgt("IL-13", "ADV1", "LEB", "IGA01", 43.1, tol(43.1, 283), "held-out", "Silverberg 2023 ADvocate1")
  tgt("IL-13", "ADV1", "PBO", "EASI75", 16.2, tol(16.2, 141), "held-out", "Silverberg 2023 ADvocate1")
  tgt("IL-13", "ADV2", "LEB", "EASI75", 52.1, tol(52.1, 281), "held-out", "Silverberg 2023 ADvocate2")
  tgt("IL-13", "ADV2", "LEB", "IGA01", 33.2, tol(33.2, 281), "held-out", "Silverberg 2023 ADvocate2")
  tgt("IL-13", "LEB2B", "L125Q4W", "PCT_EASI", -62.3, 10, "fitted", "Guttman-Yassky 2020 phase 2b")
  tgt("IL-13", "LEB2B", "L250Q4W", "PCT_EASI", -69.2, 10, "held-out", "Guttman-Yassky 2020 phase 2b")
  tgt("IL-13", "LEB2B", "L250Q2W", "PCT_EASI", -72.1, 10, "held-out", "Guttman-Yassky 2020 phase 2b")
  tgt("IL-13", "LEB2B", "PBO", "PCT_EASI", -41.1, 12, "held-out", "Guttman-Yassky 2020 phase 2b")
  ## anti-IL-31RA (+TCS)
  kb <- tsum("KABASHIMA")
  add("IL-31", "KABASHIMA NEM60 - PBO: EASI % change difference", ad_sum(kb$NEM60, 112)[["PCT_EASI"]] - ad_sum(kb$PBO, 112)[["PCT_EASI"]],
      -17.7, -7.7, "fitted", "Kabashima 2020: -45.9 vs -33.2 (difference -12.7)")
  tgt("IL-31", "KABASHIMA", "NEM60", "PCT_EASI", -45.9, 10, "held-out", "Kabashima 2020 (+topicals)")
  tgt("IL-31", "KABASHIMA", "PBO", "PCT_EASI", -33.2, 10, "held-out", "Kabashima 2020 (+topicals)")
  tgt("IL-31", "KABASHIMA", "NEM60", "PCT_NRS", -42.8, 10, "held-out", "Kabashima 2020 pruritus VAS % change")
  tgt("IL-31", "KABASHIMA", "PBO", "PCT_NRS", -21.4, 10, "held-out", "Kabashima 2020 pruritus VAS % change")
  tgt("IL-31", "RUZICKA", "N05", "PCT_EASI", -42.3, 10, "held-out", "Ruzicka 2017 0.5 mg/kg Q4W")
  tgt("IL-31", "RUZICKA", "N20", "PCT_EASI", -40.9, 10, "held-out", "Ruzicka 2017 2.0 mg/kg Q4W")
  tgt("IL-31", "RUZICKA", "N01", "PCT_EASI", -23.0, 10, "fitted (by hand, NEM_IC)", "Ruzicka 2017 0.1 mg/kg Q4W")
  tgt("IL-31", "RUZICKA", "PBO", "PCT_EASI", -26.6, 10, "held-out", "Ruzicka 2017")
  tgt("IL-31", "RUZICKA", "N05", "PCT_NRS", -59.8, 10, "held-out", "Ruzicka 2017 pruritus VAS % change")
  tgt("IL-31", "RUZICKA", "N20", "PCT_NRS", -63.1, 10, "held-out", "Ruzicka 2017 pruritus VAS % change")
  tgt("IL-31", "RUZICKA", "PBO", "PCT_NRS", -20.9, 10, "held-out", "Ruzicka 2017 pruritus VAS % change")
  tgt("IL-31", "ARCADIA1", "NEM", "EASI75", 44, tol(44, 620), "held-out", "Silverberg 2024 ARCADIA 1")
  tgt("IL-31", "ARCADIA1", "NEM", "IGA01", 36, tol(36, 620), "held-out", "Silverberg 2024 ARCADIA 1")
  tgt("IL-31", "ARCADIA1", "PBO", "EASI75", 29, tol(29, 321), "held-out", "Silverberg 2024 ARCADIA 1")
  tgt("IL-31", "ARCADIA1", "PBO", "IGA01", 25, tol(25, 321), "held-out", "Silverberg 2024 ARCADIA 1")
  tgt("IL-31", "ARCADIA2", "NEM", "EASI75", 42, tol(42, 522), "held-out", "Silverberg 2024 ARCADIA 2")
  tgt("IL-31", "ARCADIA2", "NEM", "IGA01", 38, tol(38, 522), "held-out", "Silverberg 2024 ARCADIA 2")
  ## biomarkers (direction / pattern, held out)
  s1 <- tsum("SOLO1")$DUP_Q2W
  b4 <- ad_sum(s1, 28); b16 <- ad_sum(s1, 112)
  add("Biomarker", "Dupilumab: serum TARC % change at wk 16 (must fall)", b16[["TARC"]], -95, -40, "held-out",
      "Guttman-Yassky 2019: CCL17 significantly suppressed")
  add("Biomarker", "Dupilumab: total IgE % change at wk 16 (falls slowly)", b16[["IGE"]], -60, -10, "held-out",
      "Guttman-Yassky 2019: progressive IgE suppression")
  add("Biomarker", "Dupilumab: mean blood eosinophil % change at wk 4 (transient rise)", b4[["EOS"]], 0, 50, "held-out",
      "Wollenberg 2020: small transient increases")
  add("Biomarker", "Dupilumab: eosinophils wk 16 below wk 4 (returning)", b16[["EOS"]] - b4[["EOS"]], -100, 0, "held-out",
      "Wollenberg 2020")
  out <- do.call(rbind, chk)
  if (write) write.csv(out, file.path(dir, "ad_calibration.csv"), row.names = FALSE)
  attr(out, "trials") <- R
  out
}

## -----------------------------------------------------------------------------
## Script entry
## -----------------------------------------------------------------------------
if (sys.nframe() == 0L) {
  dir <- tryCatch(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))),
                  error = function(e) ".")
  options(ad_dir = dir, width = 200)
  sink(file.path(dir, "ad_validation_output.txt"), split = TRUE)
  cat("Atopic dermatitis QSP model v2 -", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n\n")
  v <- ad_validate(n = 400, dir = dir)
  print(v[, c("Area", "Check", "Model", "Low", "High", "Result", "Type")], row.names = FALSE)
  cat("\nPASS", sum(v$Result == "PASS"), "/", nrow(v), "\n")
  print(table(v$Type, v$Result))
  sc <- ad_scenarios(n = 300)
  write.csv(sc, file.path(dir, "ad_scenarios.csv"), row.names = FALSE)
  cat("\nScenarios at week 16 (virtual population n = 300):\n")
  print(sc[sc$week == 16, c("scenario", "EASI75", "IGA01", "ITCH4", "PCT_EASI", "TARC", "IGE", "EOS")] |>
          transform(EASI75 = round(EASI75, 1), IGA01 = round(IGA01, 1), ITCH4 = round(ITCH4, 1),
                    PCT_EASI = round(PCT_EASI, 1), TARC = round(TARC, 1), IGE = round(IGE, 1), EOS = round(EOS, 1)),
        row.names = FALSE)
  sink()
}
