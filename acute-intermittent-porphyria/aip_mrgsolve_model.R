# =====================================================================
# Acute Intermittent Porphyria (AIP) — mrgsolve QSP model, version 2
#
#   v1 : Claude Code Routine, 2026-06-25 (did not compile; see report)
#   v2 : rewritten during validation, 2026-12-09
#        (see aip_validation_report.md and ../validation.md)
#
#   Time unit : HOURS throughout.
#   Amounts   : givosiran mg; hemin (heme arginate / hemin) mg;
#               hepatic ALA, PBG pools µmol (whole liver);
#               plasma ALA, PBG µmol/L; urine ALA, PBG mmol/mol creatinine.
#
#   Mechanism :
#     Hepatic ALAS1 (mRNA -> protein) sets the ALA synthesis flux
#     J = J0 * ALAS1 activity. ALA dehydratase (ALAD, high capacity,
#     2 ALA -> 1 PBG) feeds PBG to PBG deaminase (PBGD / HMBS), modelled as
#     a saturable Michaelis-Menten enzyme whose Vmax is 50 % in AIP
#     (PBGD_ACT = 0.5). 4 PBG -> 1 heme. Free (regulatory) hepatic heme
#     represses ALAS1 synthesis (Hill), is consumed by hemoprotein (CYP)
#     assembly and by heme oxygenase-1 (HO-1, itself heme-inducible).
#     When ALAS1 is induced (porphyrinogenic drugs, fasting / PGC-1a,
#     luteal progesterone, infection: TRIG) and heme demand rises, the
#     half-normal PBGD saturates, heme production is capped, heme falls,
#     ALAS1 is de-repressed and PBG (and, via PBG inhibition of ALAD
#     throughput, ALA) overflow into plasma and urine. Plasma ALA, through
#     a slow effect compartment (NTOX, neural ALA), triggers an acute
#     neurovisceral attack when it exceeds the patient's threshold.
#     Givosiran (GalNAc-siRNA): SC depot -> 2 transit -> plasma (ASGPR
#     hepatic uptake ~ 90 % of clearance, rest renal) -> hepatocyte
#     endosomal depot -> slow release into RISC -> RISC-mediated ALAS1
#     mRNA cleavage (Emax on mRNA degradation). Active metabolite
#     AS(N-1)3' givosiran is tracked in plasma (formed from parent).
#     Hemin IV: plasma (hemopexin/albumin bound, t1/2 ~ 11 h) -> hepatic
#     uptake; a fraction enters the regulatory heme pool (represses ALAS1),
#     the remainder is degraded by HO-1. Glucose loading lowers induction
#     (PGC-1a). Lower regulatory heme lowers cystathionine beta-synthase
#     (heme enzyme) activity -> plasma homocysteine (givosiran safety
#     signal). eGFR declines with chronic ALA exposure (AHP CKD).
#
#   Compartments (23):
#     PK  GIV_SC GIV_T1 GIV_T2 GIV_C GIVM_C GIV_EN GIV_RISC | HEM_C
#     PD  ALAS1M ALAS1P ALA_L PBG_L HEME HO1 ALA_P PBG_P TRIG NTOX HCY GFR
#     Cumulative  UALA UPBG AUCALA
#
#   Baseline: aip_init() solves the untreated steady state numerically
#   for each patient (no trigger, no drug), so every individual starts at
#   their own steady state. Check: aip_ss_check() returns max |dx/dt|.
#
#   Calibration (see aip_validate(); printed when this file is run):
#     Givosiran PK      label / Agarwal 2020: Tmax ~3 h, t1/2 ~6 h,
#                       Cmax ~320 ng/mL, AUC ~4,100 ng.h/mL at 2.5 mg/kg
#     ENVISION          Balwani 2020: AAR 12.5 vs 3.2 (-74 %), median
#                       10.7 vs 1.0, attack-free 16 vs 50 %, urine ALA
#                       and PBG at month 3/6
#     Phase 1 part A/C  Sardh 2019: single-dose ALA/PBG lowering and
#                       duration; monthly vs quarterly dosing
#     Heme arginate PK  Tenhunen 1987: t1/2 ~ 11 h
#     Hemin effect      Mustajoki 1989 / Herrick 1989: PBG fall over 4 d
#     Liver transplant  Soonawalla 2004: PBG normal within 24 h
#     AAV5-PBGD         D'Avola 2016: no ALA/PBG change at doses tested
#
#   Usage:
#     Rscript aip_mrgsolve_model.R     # scenarios + calibration report
#     AIP_NO_RUN <- TRUE; source("aip_mrgsolve_model.R")   # definitions only
# =====================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

H_D <- 24
H_Y <- 24 * 365.25
H_M <- 24 * 28          # one dosing month (28 d)

aip_code <- '
$PROB AIP QSP v2 (hours) - heme pathway, ALAS1 feedback, givosiran, hemin

$PARAM
// ---- patient ---------------------------------------------------------
WT      = 65     // body weight (kg)
PBGD_ACT= 0.5    // hepatic PBGD Vmax relative to normal (0.5 = AIP)
IND_B   = 1.0    // basal ALAS1 induction (1 = healthy; ~2.3 recurrent attackers)
DEM_B   = 1.0    // basal hepatic heme demand (CYP assembly) relative to normal
ATK_TH  = 3.0    // neural-ALA (plasma-equivalent) threshold for an acute attack (umol/L)
CREX    = 0.42   // creatinine excretion (mmol/h; ~10 mmol/d)
GFR0    = 100    // baseline eGFR (mL/min/1.73m2)
FEMALE  = 1      // 1 = luteal-phase ALAS1 induction active (CYC_A > 0)
CYC_A   = 0.0    // amplitude of luteal ALAS1 induction (fraction)
CYC_PH  = 0      // cycle phase offset (h)
GLU_T0  = -1     // IV glucose loading (300 g/d) start (h); <0 = none
GLU_T1  = -1     // glucose loading end (h)

// ---- heme pathway ---------------------------------------------------
J0      = 25     // healthy hepatic ALA synthesis flux (umol/h; ~45 mg heme/d)
KM_A    = 0.347  // ALAS1 mRNA degradation (1/h; t1/2 2 h)
KP_A    = 0.231  // ALAS1 protein turnover (1/h; t1/2 3 h)
KH_REP  = 0.5    // regulatory heme for half-maximal ALAS1 repression (rel.)
NH_REP  = 2.0    // Hill coefficient of heme repression
KALAD   = 60     // ALAD first-order rate on hepatic ALA (1/h)
KI_PBG  = 7.0    // PBG level halving ALAD throughput (umol hepatic PBG)
KX_ALA  = 0.6    // hepatic ALA efflux to plasma (1/h)
PBGD_CAP= 2.1    // normal PBGD Vmax / healthy PBG flux (AIP Vmax just above basal flux)
KM_PBGD = 0.2    // PBGD Km (umol hepatic PBG)
KX_PBG  = 0.3    // hepatic PBG efflux to plasma (1/h)
V_ALA   = 13     // ALA distribution volume (L, ~extracellular water)
V_PBG   = 13     // PBG distribution volume (L)
FR_ALA  = 0.7    // renal ALA clearance / GFR (70 mL/min; Floderus 2006)
FR_PBG  = 0.7    // renal PBG clearance / GFR (71 mL/min; Floderus 2006)
KH      = 0.5    // regulatory heme turnover (1/h)
W_HO    = 0.3    // fraction of heme loss through HO-1 at baseline
HO_MAX  = 4.0    // max HO-1 induction (fold over basal)
HO_EC   = 1.0    // heme excess giving half-max HO-1 induction (rel.)
KHO     = 0.058  // HO-1 turnover (1/h; t1/2 12 h)

// ---- triggers / attack ----------------------------------------------
KTRIG   = 0.0193 // trigger decay (1/h; t1/2 36 h)
DEM_TR  = 0.3    // extra heme demand per unit trigger
KE0     = 0.029  // plasma -> neural ALA equilibration (1/h; t1/2 24 h)
GLU_E   = 0.35   // fractional reduction of ALAS1 induction by glucose

// ---- givosiran PK (label; Agarwal 2020) -----------------------------
KA_G    = 0.11   // SC absorption from depot (1/h; terminal t1/2 ~6 h, flip-flop)
KTR_G   = 1.2    // transit rate between absorption steps (1/h)
F_G     = 0.88   // SC bioavailability relative to CL/F (AUC 4,130 ng.h/mL)
V_G     = 10.4   // apparent central volume (L; label popPK)
CL_G    = 35.1   // apparent plasma clearance (L/h; label)
FR_G    = 0.10   // renal fraction of clearance (urine 5-14 %; label)
FM_G    = 0.80   // fraction of clearance forming AS(N-1)3 givosiran (AUCm/AUCp 0.45)
CL_M    = 64.7   // metabolite clearance (L/h; label)
K_REL   = 0.0035 // endosome -> RISC loading (1/h; t1/2 ~8 d)
K_END   = 0.010  // endosomal degradation (1/h)
K_RISC  = 0.0006 // RISC-siRNA decay (1/h; t1/2 ~48 d; single-dose effect ~6 mo)
EMAX_G  = 5.0    // max fold increase of ALAS1 mRNA degradation (max KD 83 %)
EC50_G  = 90     // RISC-loaded givosiran giving half-max effect (mg-eq)

// ---- hemin PK (Tenhunen 1987) ---------------------------------------
V_HEM   = 3.4    // hemin plasma volume (L)
K_HEM   = 0.064  // hemin elimination (1/h; t1/2 10.8 h), ~all hepatic
F_REG   = 0.70   // fraction of hepatic hemin reaching the regulatory pool (calibrated: Mustajoki 1993)
MW_HEM  = 0.6165 // heme mg per umol

// ---- homocysteine & kidney ------------------------------------------
HCY0    = 10     // baseline plasma homocysteine (umol/L)
K_HCY   = 0.029  // homocysteine turnover (1/h; t1/2 24 h)
G_CBS   = 1.0    // sensitivity of CBS activity to regulatory heme
K_GFR   = 0.000114 // age-related eGFR loss (mL/min per h; 1 per year)
K_GFRA  = 0.00011  // ALA-driven eGFR loss per umol/L plasma ALA (per h)

$CMT GIV_SC GIV_T1 GIV_T2 GIV_C GIVM_C GIV_EN GIV_RISC HEM_C
     ALAS1M ALAS1P ALA_L PBG_L HEME HO1 ALA_P PBG_P TRIG NTOX HCY GFR
     UALA UPBG AUCALA

$PARAM // initial conditions (set by aip_init())
I_AM = 1, I_AP = 1, I_AL = 0.41, I_PL = 0.07, I_H = 1, I_HO = 1,
I_ALP = 0.04, I_PBP = 0.003, I_NT = 0.04

$MAIN
ALAS1M_0 = I_AM; ALAS1P_0 = I_AP; ALA_L_0 = I_AL; PBG_L_0 = I_PL;
HEME_0 = I_H; HO1_0 = I_HO; ALA_P_0 = I_ALP; PBG_P_0 = I_PBP;
NTOX_0 = I_NT; HCY_0 = HCY0 / pow(I_H, G_CBS); GFR_0 = GFR0;
double VMAX_P = PBGD_CAP * 0.5 * J0;          // normal PBGD Vmax (umol PBG/h)
double PROD0  = J0 / 8.0;                     // healthy heme production (umol/h)
double FREP0  = 1.0 + pow(1.0 / KH_REP, NH_REP);
double CBS0   = pow(1.0, G_CBS);

$ODE
// ---- givosiran ------------------------------------------------------
double CG   = GIV_C / V_G;                    // mg/L = ug/mL
double CM   = GIVM_C / V_G;
dxdt_GIV_SC = -KA_G * GIV_SC;
dxdt_GIV_T1 =  F_G * KA_G * GIV_SC - KTR_G * GIV_T1;
dxdt_GIV_T2 =  KTR_G * GIV_T1 - KTR_G * GIV_T2;
dxdt_GIV_C  =  KTR_G * GIV_T2 - CL_G * CG;
dxdt_GIVM_C =  FM_G * CL_G * CG - CL_M * CM;
// hepatic (ASGPR) uptake of parent and equipotent metabolite
dxdt_GIV_EN =  (1.0 - FM_G - FR_G) * CL_G * CG + (1.0 - FR_G) * CL_M * CM
              - (K_REL + K_END) * GIV_EN;
dxdt_GIV_RISC = K_REL * GIV_EN - K_RISC * GIV_RISC;
double ESI  = EMAX_G * GIV_RISC / (EC50_G + GIV_RISC);

// ---- hemin ----------------------------------------------------------
double HEM_UP = K_HEM * HEM_C / MW_HEM;        // umol/h taken up by liver
dxdt_HEM_C  = -K_HEM * HEM_C;

// ---- induction ------------------------------------------------------
double TR   = TRIG > 0 ? TRIG : 0;
double CYC  = 0;
if (FEMALE > 0 && CYC_A > 0) {
  double ph = 2.0 * 3.14159265 * (SOLVERTIME - CYC_PH) / (28.0 * 24.0);
  CYC = CYC_A * (sin(ph) > 0 ? sin(ph) : 0);
}
double GLU  = (SOLVERTIME >= GLU_T0 && SOLVERTIME < GLU_T1) ? 1.0 : 0.0;
double IND  = IND_B * (1.0 + TR) * (1.0 + CYC) * (1.0 - GLU_E * GLU);
double DEM  = DEM_B * (1.0 + DEM_TR * TR);

// ---- ALAS1 ----------------------------------------------------------
double Hp   = HEME > 0 ? HEME : 0;
double FREP = FREP0 / (1.0 + pow(Hp / KH_REP, NH_REP));
dxdt_ALAS1M = KM_A * IND * FREP - KM_A * (1.0 + ESI) * ALAS1M;
dxdt_ALAS1P = KP_A * (ALAS1M - ALAS1P);

// ---- ALA / PBG / heme (liver) ---------------------------------------
double JALA  = J0 * ALAS1P;
double VALAD = KALAD * ALA_L / (1.0 + PBG_L / KI_PBG);
double VPBGD = PBGD_ACT * VMAX_P * PBG_L / (KM_PBGD + PBG_L);
double EXA   = KX_ALA * ALA_L;
double EXP_  = KX_PBG * PBG_L;
dxdt_ALA_L  = JALA - VALAD - EXA;
dxdt_PBG_L  = 0.5 * VALAD - VPBGD - EXP_;
double PROD  = VPBGD / 4.0;
double LOSS  = Hp * (DEM * (1.0 - W_HO) + W_HO * HO1);
dxdt_HEME   = KH * ((PROD + F_REG * HEM_UP) / PROD0 - LOSS);
double HEX  = Hp - 1.0 > 0 ? Hp - 1.0 : 0;
dxdt_HO1    = KHO * (1.0 + (HO_MAX - 1.0) * HEX / (HO_EC + HEX) - HO1);

// ---- plasma ALA / PBG, urine ---------------------------------------
double GFRL  = GFR * 0.06;                     // mL/min -> L/h
double CLRA  = FR_ALA * GFRL;
double CLRP  = FR_PBG * GFRL;
dxdt_ALA_P  = (EXA - CLRA * ALA_P) / V_ALA;
dxdt_PBG_P  = (EXP_ - CLRP * PBG_P) / V_PBG;
dxdt_UALA   = CLRA * ALA_P;
dxdt_UPBG   = CLRP * PBG_P;
dxdt_AUCALA = ALA_P;

// ---- trigger, neural ALA, homocysteine, kidney ----------------------
dxdt_TRIG   = -KTRIG * TRIG;
dxdt_NTOX   = KE0 * (ALA_P - NTOX);
double CBS  = pow(Hp, G_CBS) / CBS0;
dxdt_HCY    = K_HCY * (HCY0 - CBS * HCY);
dxdt_GFR    = -K_GFR - K_GFRA * ALA_P;

$TABLE
double CGIV   = GIV_C / V_G * 1000.0;          // ng/mL
double CGIVM  = GIVM_C / V_G * 1000.0;         // ng/mL
double CHEM   = HEM_C / V_HEM;                 // ug/mL (mg/L)
double UALA_R = FR_ALA * GFR * 0.06 * ALA_P / CREX;   // mmol/mol creatinine
double UPBG_R = FR_PBG * GFR * 0.06 * PBG_P / CREX;
double KD     = 1.0 - 1.0 / (1.0 + EMAX_G * GIV_RISC / (EC50_G + GIV_RISC));
double TH_EFF = ATK_TH;
double ATTACK = NTOX > TH_EFF ? 1 : 0;
double PAIN   = 10.0 * NTOX / (NTOX + TH_EFF);  // 0-10 pain proxy (5 at threshold)
double HEMEPROD = PBGD_ACT * PBGD_CAP * 0.5 * J0 * PBG_L / (KM_PBGD + PBG_L) / 4.0;

$CAPTURE CGIV CGIVM CHEM UALA_R UPBG_R KD ATTACK PAIN HEMEPROD TH_EFF
'

aip_mod <- mcode("aip_qsp_v2", aip_code, quiet = TRUE)
mod <- aip_mod

# ---------------------------------------------------------------------
# Steady state (no drug, no trigger) for a parameter list
# ---------------------------------------------------------------------
aip_init <- function(p = list()) {
  q <- modifyList(as.list(param(aip_mod)), p)
  vmaxp <- q$PBGD_CAP * 0.5 * q$J0
  prod0 <- q$J0 / 8
  frep0 <- 1 + (1 / q$KH_REP)^q$NH_REP
  # given heme H, compute everything else; residual = heme balance
  given_h <- function(H) {
    am <- q$IND_B * frep0 / (1 + (H / q$KH_REP)^q$NH_REP)
    J  <- q$J0 * am
    # PBG_L solves: J*KALAD/(KALAD+KX(1+P/KI)) ... solve ALA/PBG jointly
    f <- function(P) {
      al  <- J / (q$KALAD / (1 + P / q$KI_PBG) + q$KX_ALA)
      va  <- q$KALAD * al / (1 + P / q$KI_PBG)
      0.5 * va - q$PBGD_ACT * vmaxp * P / (q$KM_PBGD + P) - q$KX_PBG * P
    }
    P  <- uniroot(f, c(0, 1e6), tol = 1e-12)$root
    al <- J / (q$KALAD / (1 + P / q$KI_PBG) + q$KX_ALA)
    prod <- q$PBGD_ACT * vmaxp * P / (q$KM_PBGD + P) / 4
    hex <- max(H - 1, 0)
    ho  <- 1 + (q$HO_MAX - 1) * hex / (q$HO_EC + hex)
    res <- prod / prod0 - H * (q$DEM_B * (1 - q$W_HO) + q$W_HO * ho)
    list(res = res, am = am, al = al, P = P, ho = ho)
  }
  H <- uniroot(function(h) given_h(h)$res, c(1e-6, 50), tol = 1e-12)$root
  s <- given_h(H)
  gl <- q$GFR0 * 0.06
  alp <- q$KX_ALA * s$al / (q$FR_ALA * gl)
  pbp <- q$KX_PBG * s$P / (q$FR_PBG * gl)
  list(I_AM = s$am, I_AP = s$am, I_AL = s$al, I_PL = s$P, I_H = H,
       I_HO = s$ho, I_ALP = alp, I_PBP = pbp, I_NT = alp,
       HCY0 = q$HCY0)
}

# Parameter list with steady-state initial conditions. The attack threshold
# is kept at least 30 % above the patient's own untreated neural ALA (a
# patient cannot be in a permanent attack at steady state).
aip_with_init <- function(p = list()) {
  s <- aip_init(p); s$HCY0 <- NULL
  p <- modifyList(p, s)
  th <- if (is.null(p$ATK_TH)) param(aip_mod)$ATK_TH else p$ATK_TH
  p$ATK_TH <- max(th, 1.3 * s$I_NT)
  p
}

# max |dx/dt| at the computed steady state (should be ~0)
aip_ss_check <- function(p = list()) {
  pp <- aip_with_init(p)
  o <- aip_mod %>% param(pp) %>% param(K_GFR = 0, K_GFRA = 0) %>% mrgsim(end = 24 * 200, delta = 24) %>% as.data.frame()
  st <- c("ALAS1M", "ALA_L", "PBG_L", "HEME", "ALA_P", "PBG_P", "HCY")
  max(abs(unlist(o[nrow(o), st]) / unlist(o[1, st]) - 1))
}

# ---------------------------------------------------------------------
# Dosing helpers (time in hours)
# ---------------------------------------------------------------------
aip_giv <- function(mgkg = 2.5, wt = 65, start = 0, n = 13, ii = H_M) {
  ev(amt = mgkg * wt, cmt = "GIV_SC", time = start, addl = n - 1, ii = ii)
}
# hemin / heme arginate 3 mg/kg over 30 min daily x days
aip_hemin <- function(t0, mgkg = 3, wt = 65, days = 4) {
  amt <- mgkg * wt
  ev(amt = amt, cmt = "HEM_C", time = t0, rate = amt / 0.5, addl = days - 1, ii = 24)
}
aip_trigger <- function(times, amp) {
  ev(amt = amp, cmt = "TRIG", time = times)
}

# ---------------------------------------------------------------------
# Recurrent-attack phenotype and virtual population
# ---------------------------------------------------------------------
# Typical ENVISION patient: recurrent attacks, chronically induced ALAS1.
aip_typical <- list(IND_B = 2.3, DEM_B = 1.0, ATK_TH = 3.0, PBGD_ACT = 0.5,
                    WT = 65, FEMALE = 1, CYC_A = 0)
TRIG_RATE <- 60      # median trigger episodes per year (recurrent attacker)
TRIG_AMP  <- 0.8     # median trigger amplitude (added fold ALAS1 induction)

aip_vpop <- function(n = 400, seed = 2026) {
  set.seed(seed)
  tibble(
    ID      = seq_len(n),
    WT      = pmin(pmax(rnorm(n, 66, 14), 40), 120),
    PBGD_ACT= pmin(pmax(rnorm(n, 0.5, 0.06), 0.3), 0.7),
    IND_B   = exp(rnorm(n, log(aip_typical$IND_B), 0.30)),
    DEM_B   = exp(rnorm(n, 0, 0.05)),
    ATK_TH  = exp(rnorm(n, log(aip_typical$ATK_TH), 0.40)),
    EC50_G  = exp(rnorm(n, log(param(aip_mod)$EC50_G), 0.7)),
    TRATE   = pmin(exp(rnorm(n, log(TRIG_RATE), 0.9)), 150),
    TAMP    = exp(rnorm(n, log(TRIG_AMP), 0.30))
  )
}

# event table: triggers (Poisson) from time 0, optional givosiran / weekly
# hemin from `start` (end of run-in), per patient
aip_events_pop <- function(vp, end, giv_mgkg = 0, giv_ii = H_M, seed = 1,
                           hemin_proph = FALSE, start = 0) {
  set.seed(seed)
  out <- vector("list", nrow(vp))
  for (i in seq_len(nrow(vp))) {
    nt <- rpois(1, vp$TRATE[i] * end / H_Y)
    tt <- sort(runif(nt, 0, end))
    amp <- vp$TAMP[i] * exp(rnorm(nt, 0, 0.35))
    d <- if (nt) data.frame(ID = vp$ID[i], time = tt, amt = amp, cmt = "TRIG",
                            evid = 1, rate = 0) else NULL
    if (giv_mgkg > 0) {
      td <- seq(start, end - 1, by = giv_ii)
      d <- rbind(d, data.frame(ID = vp$ID[i], time = td, amt = giv_mgkg * vp$WT[i],
                               cmt = "GIV_SC", evid = 1, rate = 0))
    }
    if (hemin_proph) {
      td <- seq(start, end - 1, by = 7 * 24)
      a <- 3 * vp$WT[i]
      d <- rbind(d, data.frame(ID = vp$ID[i], time = td, amt = a, cmt = "HEM_C",
                               evid = 1, rate = a / 0.5))
    }
    if (is.null(d)) d <- data.frame(ID = vp$ID[i], time = 0, amt = 0, cmt = "TRIG",
                                    evid = 1, rate = 0)
    out[[i]] <- d
  }
  bind_rows(out) %>% arrange(ID, time)
}

aip_idata <- function(vp) {
  rows <- lapply(seq_len(nrow(vp)), function(i) {
    p <- list(WT = vp$WT[i], PBGD_ACT = vp$PBGD_ACT[i], IND_B = vp$IND_B[i],
              DEM_B = vp$DEM_B[i], ATK_TH = vp$ATK_TH[i], EC50_G = vp$EC50_G[i])
    as.data.frame(c(list(ID = vp$ID[i]), aip_with_init(p)))
  })
  bind_rows(rows)
}

# count attacks: upward crossings of NTOX over ATK_TH, attacks separated by
# >= 2 days below threshold are distinct
aip_count_attacks <- function(o) {
  o %>% group_by(ID) %>% arrange(time, .by_group = TRUE) %>%
    summarise(n_att = {
      a <- ATTACK > 0.5
      on <- which(a & !c(FALSE, head(a, -1)))
      if (!length(on)) 0L else {
        off <- which(!a & c(FALSE, head(a, -1)))
        keep <- 1L
        if (length(on) > 1) for (k in 2:length(on)) {
          last_off <- max(c(-Inf, off[off < on[k]]))
          if (time[on[k]] - time[last_off] >= 48) keep <- keep + 1L
        }
        keep
      }
    }, days_attack = sum(ATTACK) * (time[2] - time[1]) / 24, .groups = "drop")
}

# Simulate a randomized period (ENVISION: 6 months) for a vpop. Triggers run
# through a run-in (default 90 d) so that "baseline" biomarkers and the
# sensitisation state reflect ongoing attacks; time in the output is
# re-based to randomisation (time 0).
aip_trial <- function(vp, dur = 6 * 30.4 * 24, giv_mgkg = 0, giv_ii = H_M,
                      seed = 11, delta = 4, hemin_proph = FALSE, run_in = 90 * 24,
                      outvars = c("ATTACK", "UALA_R", "UPBG_R", "KD", "HEME", "HCY",
                                  "NTOX", "ALAS1M", "GFR", "TH_EFF", "PAIN")) {
  idata <- aip_idata(vp)
  end <- run_in + dur
  dat <- aip_events_pop(vp, end, giv_mgkg, giv_ii, seed, hemin_proph, start = run_in)
  o <- aip_mod %>% idata_set(idata) %>% data_set(dat) %>%
    mrgsim(end = end, delta = delta, obsonly = TRUE, outvars = outvars) %>%
    as.data.frame() %>% filter(time >= run_in) %>% mutate(time = time - run_in)
  att <- aip_count_attacks(o)
  att$AAR <- att$n_att / (dur / H_Y)
  list(out = o, att = att)
}

# urine biomarker at a time (median across patients), and change vs baseline
aip_marker_at <- function(o, t, var) {
  o %>% filter(abs(time - t) < 1e-6) %>% pull(!!var)
}

# ---------------------------------------------------------------------
# Deterministic scenarios (typical patient)
# ---------------------------------------------------------------------
aip_sim1 <- function(events = NULL, p = list(), end = 365 * 24, delta = 2) {
  pp <- aip_with_init(modifyList(aip_typical, p))
  m <- aip_mod %>% param(pp)
  if (!is.null(events)) m <- m %>% ev(events)
  m %>% mrgsim(end = end, delta = delta) %>% as.data.frame()
}

# A standard trigger train for the typical patient (same in every scenario)
aip_std_triggers <- function(end = 365 * 24, seed = 7, rate = TRIG_RATE, amp = TRIG_AMP) {
  set.seed(seed)
  nt <- rpois(1, rate * end / H_Y)
  tt <- sort(runif(nt, 0, end))
  aip_trigger(tt, amp * exp(rnorm(nt, 0, 0.35)))
}

aip_scenarios <- function(end = 365 * 24, delta = 4) {
  tr <- aip_std_triggers(end)
  wt <- aip_typical$WT
  sc <- list(
    "1 Natural history (recurrent attacks)" = list(ev = tr),
    "2 Givosiran 2.5 mg/kg monthly"          = list(ev = tr + aip_giv(2.5, wt)),
    "3 Givosiran 1.25 mg/kg monthly"         = list(ev = tr + aip_giv(1.25, wt)),
    "4 Givosiran 5 mg/kg every 3 months"     = list(ev = tr + aip_giv(5, wt, n = 5, ii = 3 * H_M)),
    "5 Hemin prophylaxis 3 mg/kg weekly"     = list(ev = tr + aip_hemin(0, 3, wt, days = 1) +
                                                      ev(amt = 3 * wt, cmt = "HEM_C", time = 7 * 24,
                                                         rate = 3 * wt / 0.5, addl = 50, ii = 7 * 24)),
    "6 Liver transplant (PBGD normal)"       = list(ev = tr, p = list(PBGD_ACT = 1.0)),
    "7 AAV5-PBGD gene therapy (+5 % PBGD)"   = list(ev = tr, p = list(PBGD_ACT = 0.55)),
    "8 Latent carrier (no recurrent attacks)" = list(ev = tr, p = list(IND_B = 1.0))
  )
  bind_rows(lapply(names(sc), function(nm) {
    s <- sc[[nm]]
    aip_sim1(s$ev, if (is.null(s$p)) list() else s$p, end, delta) %>%
      mutate(scenario = nm)
  }))
}

# Acute attack treated with hemin and/or glucose vs untreated
aip_attack_sim <- function(treat = c("none", "hemin", "glucose", "hemin+glucose"),
                           start = 24 * 10, amp = 0.4, delay = 48, p = list()) {
  treat <- match.arg(treat)
  # sustained precipitant (e.g. infection / fasting): a trigger dose every
  # 12 h for 7 days, giving a severe attack that needs admission
  e <- ev(amt = amp, cmt = "TRIG", time = start, addl = 13, ii = 12)
  tt <- start + delay
  if (treat %in% c("hemin", "hemin+glucose")) e <- e + aip_hemin(tt, 3, aip_typical$WT, 4)
  pp <- aip_with_init(modifyList(aip_typical, p))
  if (treat %in% c("glucose", "hemin+glucose")) pp <- c(pp, list(GLU_T0 = tt, GLU_T1 = tt + 72))
  aip_mod %>% param(pp) %>% ev(e) %>% mrgsim(end = 24 * 30, delta = 1) %>%
    as.data.frame() %>% mutate(treat = treat)
}

# Liver transplant: PBGD becomes normal at time 0 in a recurrent attacker
aip_transplant_sim <- function(end = 24 * 7) {
  pp <- aip_with_init(aip_typical)
  pp$PBGD_ACT <- 1.0
  aip_mod %>% param(pp) %>% mrgsim(end = end, delta = 1) %>% as.data.frame()
}

# ---------------------------------------------------------------------
# Calibration / validation report
# ---------------------------------------------------------------------
aip_validate <- function(n = 300, seed = 2026) {
  R <- list()
  add <- function(study, endpoint, observed, model, note = "")
    R[[length(R) + 1]] <<- data.frame(study = study, endpoint = endpoint,
                                      observed = observed, model = model, note = note)
  f1 <- function(x) formatC(x, format = "f", digits = 1)
  f2 <- function(x) formatC(x, format = "f", digits = 2)
  pct <- function(x) paste0(f1(x), " %")

  # steady state
  add("Untreated steady state", "max relative drift over 200 d", "0", formatC(aip_ss_check(aip_typical), format = "e", digits = 1))

  # urine levels: healthy, latent, typical recurrent attacker
  u <- function(p) { s <- aip_init(p); q <- modifyList(as.list(param(aip_mod)), p)
    c(q$FR_ALA * q$GFR0 * 0.06 * s$I_ALP / q$CREX, q$FR_PBG * q$GFR0 * 0.06 * s$I_PBP / q$CREX) }
  h <- u(list(PBGD_ACT = 1)); l <- u(list(IND_B = 1))
  add("Healthy (Agarwal 2021 ULN)", "urine ALA / PBG (mmol/mol Cr)", "< 1.47 / < 0.137", paste(f2(h[1]), "/", f2(h[2])))
  add("Latent HMBS carrier", "urine ALA / PBG (mmol/mol Cr)", "normal to mildly raised PBG", paste(f2(l[1]), "/", f2(l[2])))

  # givosiran PK (2.5 mg/kg, 65 kg)
  o <- aip_mod %>% param(aip_with_init(aip_typical)) %>% ev(aip_giv(2.5, 65, n = 1)) %>%
    mrgsim(end = 48, delta = 0.1) %>% as.data.frame()
  i <- which.max(o$CGIV); j <- which(o$time >= o$time[i] + 4)[1]; k <- which(o$time >= o$time[i] + 16)[1]
  add("Givosiran PK (label)", "Cmax (ng/mL)", "321 (CV 51 %)", f1(max(o$CGIV)))
  add("Givosiran PK (label)", "Tmax (h)", "3 (0.5-8)", f1(o$time[i]))
  add("Givosiran PK (label)", "AUC0-24 (ng.h/mL)", "4,130 (CV 43 %)", f1(sum(o$CGIV[o$time < 24]) * 0.1))
  add("Givosiran PK (label)", "terminal t1/2 (h)", "6 (4-10)", f1(12 * log(2) / log(o$CGIV[j] / o$CGIV[k])))
  add("Givosiran PK (label)", "metabolite / parent AUC", "0.45 (0.35-0.75)", f2(sum(o$CGIVM) / sum(o$CGIV)))

  # virtual ENVISION
  vp <- aip_vpop(n, seed)
  pl <- aip_trial(vp, seed = seed + 1)
  gv <- aip_trial(vp, giv_mgkg = 2.5, seed = seed + 1)
  sm <- function(x) c(mean(x$att$AAR), median(x$att$AAR), 100 * mean(x$att$n_att == 0))
  sp <- sm(pl); sg <- sm(gv)
  add("ENVISION (Balwani 2020)", "placebo mean AAR", "12.5", f1(sp[1]))
  add("ENVISION (Balwani 2020)", "givosiran mean AAR", "3.2", f1(sg[1]))
  add("ENVISION (Balwani 2020)", "AAR reduction", "74 %", pct(100 * (1 - sg[1] / sp[1])))
  add("ENVISION (Balwani 2020)", "median AAR placebo / givosiran", "10.7 / 1.0", paste(f1(sp[2]), "/", f1(sg[2])))
  add("ENVISION (Balwani 2020)", "attack-free over 6 mo placebo / givosiran", "17 % / 50 %", paste(pct(sp[3]), "/", pct(sg[3])))
  med <- function(x, t, v) median(x$out[abs(x$out$time - t) < 1e-6, v])
  add("ENVISION (Balwani 2020)", "baseline urine ALA / PBG (mmol/mol Cr)", "17.5-20 / 47-50 (mean)",
      paste(f1(med(pl, 0, "UALA_R")), "/", f1(med(pl, 0, "UPBG_R"))), "median of vpop")
  add("ENVISION (Balwani 2020)", "month-3 urine ALA placebo / givosiran", "15.7 / 0.8 (median)",
      paste(f1(med(pl, 84 * 24, "UALA_R")), "/", f2(med(gv, 84 * 24, "UALA_R"))))
  add("ENVISION (Balwani 2020)", "month-6 urine ALA placebo / givosiran", "16.2 / 1.3 (median)",
      paste(f1(med(pl, 180 * 24, "UALA_R")), "/", f2(med(gv, 180 * 24, "UALA_R"))))
  add("ENVISION (Balwani 2020)", "month-6 urine PBG placebo / givosiran", "35.1 / 4.4 (median)",
      paste(f1(med(pl, 180 * 24, "UPBG_R")), "/", f2(med(gv, 180 * 24, "UPBG_R"))))
  # label PD: median % reduction from baseline in givosiran arm
  red <- function(t, v) { b <- gv$out[gv$out$time == 0, v]; x <- gv$out[abs(gv$out$time - t) < 1e-6, v]
    100 * median(1 - x / b) }
  add("Givosiran PD (label)", "urine ALA reduction day 14 / month 3", "83.7 % / 93.8 %", paste(pct(red(14 * 24, "UALA_R")), "/", pct(red(84 * 24, "UALA_R"))))
  add("Givosiran PD (label)", "urine PBG reduction day 14 / month 3", "75.1 % / 94.5 %", paste(pct(red(14 * 24, "UPBG_R")), "/", pct(red(84 * 24, "UPBG_R"))))
  add("Phase 1 (Sardh 2019)", "ALAS1 mRNA reduction, monthly 2.5 mg/kg", "up to 67 %", pct(100 * median(1 - gv$out$ALAS1M[abs(gv$out$time - 84 * 24) < 1e-6] /
                                                                                          gv$out$ALAS1M[gv$out$time == 0])), "hepatic mRNA vs baseline; observed is urinary cERNA")
  hc <- med(gv, 180 * 24, "HCY") / med(gv, 0, "HCY")
  add("Givosiran safety (label, OLE)", "plasma homocysteine month 6 vs baseline", "increased (AE in 16 %)", paste0("x", f2(hc)))

  # single dose duration (typical patient, no triggers)
  o <- aip_mod %>% param(aip_with_init(aip_typical)) %>% ev(aip_giv(2.5, 65, n = 1)) %>%
    mrgsim(end = 24 * 300, delta = 24) %>% as.data.frame()
  r <- 100 * (1 - o$UALA_R / o$UALA_R[1])
  add("Phase 1 part A (Sardh 2019)", "single 2.5 mg/kg: max ALA reduction", "91 %", pct(max(r)), "typical patient")
  add("Phase 1 part A (Sardh 2019)", "time ALA stays > 20 % lowered (d)", "~150-180", f1(o$time[max(which(r > 20))] / 24))

  # monthly vs quarterly
  qv <- aip_trial(vp[1:min(n, 150), ], giv_mgkg = 5, giv_ii = 3 * H_M, seed = seed + 1)
  q2 <- aip_trial(vp[1:min(n, 150), ], giv_mgkg = 2.5, seed = seed + 1)
  add("Phase 1 part C (Sardh 2019)", "ALA at day 165 (q3m trough), 2.5 mg/kg monthly vs 5 mg/kg q3m", "monthly deeper and more sustained",
      paste(f2(med(q2, 165 * 24, "UALA_R")), "vs", f2(med(qv, 165 * 24, "UALA_R"))))
  q125 <- aip_trial(vp[1:min(n, 150), ], giv_mgkg = 1.25, seed = seed + 1)
  add("ENVISION OLE (Ventura 2022)", "mean AAR 1.25 vs 2.5 mg/kg monthly", "both low; ALA less suppressed on 1.25",
      paste(f1(mean(q125$att$AAR)), "vs", f1(mean(q2$att$AAR)), "(ALA", f2(med(q125, 180 * 24, "UALA_R")), "vs", f2(med(q2, 180 * 24, "UALA_R")), ")"))
  hp <- aip_trial(vp[1:min(n, 150), ], hemin_proph = TRUE, seed = seed + 1)
  pl150 <- aip_trial(vp[1:min(n, 150), ], seed = seed + 1)
  add("Hemin prophylaxis (Marsden 2015)", "AAR weekly 3 mg/kg vs none", "67 % of patients fewer attacks",
      paste(f1(mean(hp$att$AAR)), "vs", f1(mean(pl150$att$AAR)), "; fewer attacks in",
            pct(100 * mean(hp$att$n_att < pl150$att$n_att))))

  # hemin for an acute attack
  oh <- aip_attack_sim("hemin"); on <- aip_attack_sim("none")
  t0 <- 24 * 12
  rr <- function(o, v, d) 100 * o[[v]][o$time == t0 + 24 * d][1] / o[[v]][o$time == t0][1]
  add("Heme arginate (Mustajoki 1993)", "PBG / ALA after 4 infusions (% of pre)", "16 % / 12 %",
      paste(pct(rr(oh, "UPBG_R", 4)), "/", pct(rr(oh, "UALA_R", 4))))
  add("Heme arginate RCT (Herrick 1989)", "PBG day 4, hemin / placebo ratio", "0.17 (40 vs 235 umol/24 h)",
      f2(rr(oh, "UPBG_R", 4) / rr(on, "UPBG_R", 4)))
  ohp <- aip_mod %>% param(aip_with_init(aip_typical)) %>% ev(aip_hemin(0, 3, 65, 1)) %>%
    mrgsim(end = 72, delta = 0.25) %>% as.data.frame()
  add("Heme arginate PK (Tokola 1986)", "Vd (L) / t1/2 (h)", "3.37 / 10.8",
      paste(f1(param(aip_mod)$V_HEM), "/", f1(log(2) / param(aip_mod)$K_HEM)),
      paste0("fixed inputs; model Cmax ", f1(max(ohp$CHEM)), " ug/mL"))

  # liver transplant, gene therapy
  lt <- aip_transplant_sim()
  add("Liver transplant (Soonawalla 2004)", "urine PBG 24 h after transplant (% of pre)", "normalised within 24 h",
      paste0(pct(100 * lt$UPBG_R[lt$time == 24][1] / lt$UPBG_R[1]), " (", f2(lt$UPBG_R[lt$time == 24][1]), " mmol/mol)"),
      "graft keeps the recipient ALAS1 induction (IND_B)")
  g0 <- u(aip_typical[c("IND_B", "PBGD_ACT")]); g1 <- u(list(IND_B = aip_typical$IND_B, PBGD_ACT = 0.55))
  add("AAV5-PBGD (D'Avola 2016)", "urine PBG change with +5 % PBGD", "no meaningful change", pct(100 * (g1[2] / g0[2] - 1)))

  out <- bind_rows(R)
  attr(out, "trial") <- list(placebo = pl, givosiran = gv)
  out
}

# ---------------------------------------------------------------------
# Run (skipped when AIP_NO_RUN is TRUE)
# ---------------------------------------------------------------------
if (!exists("AIP_NO_RUN") || !isTRUE(AIP_NO_RUN)) {
  cat("AIP QSP v2 - compartments:", length(init(aip_mod)), "\n\n")
  sc <- aip_scenarios()
  cat("Typical patient, 12 months, same trigger train in every scenario:\n")
  summ <- sc %>% group_by(scenario) %>% arrange(time, .by_group = TRUE) %>%
    summarise(attacks = sum(ATTACK > 0.5 & lag(ATTACK, default = 0) < 0.5),
              days_in_attack = sum(ATTACK) * 4 / 24,
              mean_uALA = mean(UALA_R), mean_uPBG = mean(UPBG_R),
              HCY_12mo = last(HCY), eGFR_12mo = last(GFR), .groups = "drop")
  print(as.data.frame(summ), digits = 3)
  cat("\nAcute attack (sustained precipitant), treatment from day 12:\n")
  at <- bind_rows(lapply(c("none", "hemin", "glucose", "hemin+glucose"), aip_attack_sim))
  print(as.data.frame(at %>% group_by(treat) %>%
    summarise(peak_neural_ALA = max(NTOX), attack_days = sum(ATTACK) / 24,
              uPBG_day16 = UPBG_R[time == 24 * 16], .groups = "drop")), digits = 3)
  cat("\nCalibration against clinical data (vpop n = 300):\n")
  val <- aip_validate()
  print(val, right = FALSE, row.names = FALSE)
  f <- tryCatch(file.path(dirname(sys.frame(1)$ofile), "aip_calibration.csv"),
                error = function(e) "aip_calibration.csv")
  write.csv(val, f, row.names = FALSE)
}
