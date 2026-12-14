## =============================================================================
## Cervical Cancer QSP Model — mrgsolve ODE implementation (v2, 2026-12-14)
## HPV-driven cervical carcinoma: chemoradiation (CCRT) for locally advanced
## disease (LACC) and systemic therapy for recurrent/metastatic (R/M) disease
## =============================================================================
##
## v2 replaces v1 entirely. v1 did not compile (compartments declared in both
## $CMT and $INIT; parameters SCCAg_0/HPVload_0/CD8T_0 clashing with the
## implicit initial-condition names; assignments to state variables inside
## $ODE). Once patched it mixed per-hour PK constants with a per-day clock,
## kept radiotherapy "on" for 730 days, collapsed the tumour to 1e-15 cm3 and
## then NaN under CCRT, and let the 1L chemo+bev+pembro arm grow 40 -> 1165 cm3.
## See cc_validation_report.md.
##
## TIME UNIT: day.  TUMOUR UNIT: cm3 (1 cm3 ~ 1e9 cells; clonogen density
## RHO = 1e8 clonogens/cm3 is used only for Poisson tumour-control probability).
##
## Compartments (25 ODEs)
##   PK (cisplatin, paclitaxel, bevacizumab, pembrolizumab, tisotumab vedotin,
##   generic 2L single-agent chemotherapy)
##    1 CIS     free (ultrafilterable) cisplatin, mg            1-cmt, t1/2 ~24 min
##    2 ADD     Pt-DNA adduct burden (relative units)           repair t1/2 ~2 d
##    3 PAC1    paclitaxel central, mg                           2-cmt
##    4 PAC2    paclitaxel peripheral, mg
##    5 BEV1    bevacizumab central, mg                          2-cmt (Lu 2008)
##    6 BEV2    bevacizumab peripheral, mg
##    7 PEM1    pembrolizumab central, mg                        2-cmt (Ahamadi 2017)
##    8 PEM2    pembrolizumab peripheral, mg
##    9 ADC1    tisotumab vedotin central, mg                    2-cmt (Gibiansky 2022)
##   10 ADC2    tisotumab vedotin peripheral, mg
##   11 MMAE    intratumoural MMAE exposure (ADC-equivalent mg/L, delay t1/2 2.56 d)
##   12 ICX     generic 2L chemotherapy (topotecan/vinorelbine/gemcitabine...), units
##   Radiotherapy (linear-quadratic with Lea-Catcheside incomplete repair)
##   13 RTX     radiation dose awaiting delivery (Gy; bolus per fraction)
##   14 FXD     within-fraction dose not yet repaired (Gy; repair t1/2 1.5 h)
##   15 CUMD    cumulative physical dose (Gy)
##   16 REG     regenerative (accelerated repopulation) signal
##   Tumour
##   17 AS      site A (primary / measurable disease) chemo-sensitive viable cells, cm3
##   18 AR      site A chemo-resistant viable cells, cm3
##   19 AD      site A lethally damaged (dying) cells, cm3, cleared t1/2 ~15 d
##   20 OB      occult distant micrometastases (LACC only; not irradiated), cm3
##   Immune / biomarkers
##   21 EFF     CD8+ effector activity (relative; 1 = baseline)
##   22 VEGFT   total plasma VEGF-A (free + bevacizumab-bound), pg/mL
##   23 SCC     serum SCC-Ag, ng/mL (t1/2 2.2 h)
##   24 CTH     circulating HPV DNA, copies/mL (t1/2 ~2 h)
##   25 DTH     cumulative tumour cell death (cm3) — bookkeeping for mass balance
##
## Calibration (fitted; see cc_fit.R, cc_fit.csv):
##   R/M  : GOG-240 chemo and chemo+bev, KEYNOTE-826 placebo and pembrolizumab arms,
##          innovaTV 301 TV and investigator-choice arms (ORR + median PFS),
##          GOG-240 chemo-alone OS
##   LACC : EMBRACE-I 5-y local control (alpha), KEYNOTE-A18 placebo-CCRT 24-mo PFS
## Held-out (cc_validation.R): KEYNOTE-826 HRs and OS, GOG-240 bev OS and HR,
##   innovaTV 301 OS and HRs, innovaTV 204 and KEYNOTE-158 ORR, KEYNOTE-A18 PFS/OS
##   HRs, CCRT vs RT alone (Morris 1999 / CCCMAC), overall-treatment-time effect
##   (Petereit 1995), mid-RT regression (Mayr 2010), ctHPV (Han 2024, Seo 2025),
##   SCC-Ag normalisation, PK half-lives. Result: 41/60 checks; misses are listed
##   in cc_validation_report.md.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
  library(survival)
})

cc_code <- '
$PROB Cervical cancer QSP v2 (time: day; tumour: cm3)

$PARAM
// ---- cisplatin (free platinum) ----------------------------------------
CL_CIS = 840, V_CIS = 20,        // L/d (35 L/h), L  (Reece 1987: t1/2 ~ 20-30 min)
K_ADD = 12, K_REPA = 0.35,       // adduct formation per mg/L*d ; repair 1/d
// ---- paclitaxel -------------------------------------------------------
CL_PAC = 432, V1_PAC = 12, Q_PAC = 240, V2_PAC = 90,   // L/d, L
EC50_PAC = 0.05,                 // mg/L (~0.06 uM; time-above-threshold driver)
// ---- bevacizumab (Lu 2008, typical female) ------------------------------
CL_BEV = 0.207, V1_BEV = 2.39, Q_BEV = 0.47, V2_BEV = 3.0,
KD_BEV = 0.5,                    // nM, VEGF-A binding
// ---- pembrolizumab (Ahamadi 2017) ------------------------------------------
CL_PEM = 0.22, V1_PEM = 3.48, Q_PEM = 0.795, V2_PEM = 4.06,
EC50_RO = 0.5,                   // mg/L for tumour PD-1 occupancy
// ---- tisotumab vedotin (Gibiansky 2022) -----------------------------------
CL_ADC = 1.42, V1_ADC = 3.10, Q_ADC = 0.6, V2_ADC = 2.2,
KE_MMAE = 0.27,                  // 1/d (delay compartment t1/2 2.56 d)
EC50_MMAE = 3.0,                 // ADC-equivalent mg/L
// ---- generic 2L chemotherapy (investigator choice) -----------------------
K_ICX = 2.0,                     // 1/d
// ---- radiotherapy ---------------------------------------------------------
K_DEL = 1000,                    // 1/d dose delivery (fraction delivered in ~1-3 min)
K_RPR = 11.1,                    // 1/d sublethal-damage repair (t1/2 1.5 h)
ALPHA = 0.25, AB = 10,           // 1/Gy ; alpha/beta Gy (individual ALPHA via idata)
EPS_RS = 0.35, K_RS = 0.5,       // max cisplatin radiosensitisation of alpha; ADD50
K_RG = 0.0515, K_RGO = 0.03,     // repopulation signal on/off (onset ~19 d; Huang 2012)
D_PROLIF = 0.6,                  // Gy/d repopulation dose-equivalent (Withers 1988)
// ---- tumour growth and kill ---------------------------------------------
G = 0.0116,                      // 1/d net growth at VREF (doubling ~60 d), idata
KCAP = 3000, VREF = 50, GMAX = 1,// Gompertz plateau cm3; reference cm3; growth capped at G below VREF
RFR = 0.05,                      // resistant fraction of site A at t=0, idata
V0 = 40,                         // site A volume at t=0, idata
OB0 = 0,                         // occult distant burden at t=0 (cm3), idata
F_R = 0.10,                      // relative chemo sensitivity of resistant cells
K_PT = 0.35,                     // 1/d per unit ADD
K_PAC = 0.20,                    // 1/d at full paclitaxel effect
K_ICXK = 0.10,                   // 1/d at full generic 2L chemo effect
K_TV = 0.10,                     // 1/d at full MMAE effect
I_BEV = 0.5,                     // max fractional growth inhibition by VEGF blockade
K_ICI = 0.02,                    // 1/d max immune kill with full PD-1 blockade, idata
CPSF = 1,                        // PD-L1 CPS factor (1: CPS>=1; 0.35: CPS<1)
K_ET = 50,                       // cm3, effector:target saturation
K_CLR = 0.046,                   // 1/d dying-cell clearance (t1/2 15 d), idata
// ---- immune ---------------------------------------------------------------
K_EFF = 0.1, S_ICD = 1.0, K_ICD = 5,  // 1/d ; max ICD boost ; cm3
// ---- biomarkers ------------------------------------------------------------
VEGF_H = 60, VEGF_T = 1.5,       // free VEGF-A steady state: host pg/mL ; pg/mL per cm3 tumour
KDEG_V = 20, KEL_C = 0.5,        // free VEGF 1/d ; bev-VEGF complex 1/d (assumption)
SCC_FLOOR = 0.8, SCC_P = 0.125,  // ng/mL non-tumour ; ng/mL per cm3 (idata)
KDEG_SCC = 7.56,                 // 1/d (t1/2 2.2 h; Yoshimasu 1999)
CT_Q = 2.0, CT_KILL = 80, KCL_CT = 8.3, // copies/mL/d per cm3 viable ; per cm3 of cells cleared ; 1/d

$CMT CIS ADD PAC1 PAC2 BEV1 BEV2 PEM1 PEM2 ADC1 ADC2 MMAE ICX
     RTX FXD CUMD REG AS AR AD OB EFF VEGFT SCC CTH DTH

$MAIN
AS_0  = V0 * (1.0 - RFR);
AR_0  = V0 * RFR;
OB_0  = OB0;
EFF_0 = 1.0;
double VEGF_ss = (VEGF_H + VEGF_T * V0) ;
VEGFT_0 = VEGF_ss;
SCC_0 = SCC_FLOOR + SCC_P * V0;
CTH_0 = CT_Q * V0 / KCL_CT;
double BETA = ALPHA / AB;

$ODE
// ---------------- PK ----------------
double Ccis = CIS / V_CIS;                        // mg/L
dxdt_CIS  = -CL_CIS / V_CIS * CIS;
dxdt_ADD  = K_ADD * Ccis - K_REPA * ADD;

double Cpac = PAC1 / V1_PAC;
dxdt_PAC1 = -(CL_PAC + Q_PAC) / V1_PAC * PAC1 + Q_PAC / V2_PAC * PAC2;
dxdt_PAC2 =  Q_PAC / V1_PAC * PAC1 - Q_PAC / V2_PAC * PAC2;

double Cbev = BEV1 / V1_BEV;                      // mg/L
dxdt_BEV1 = -(CL_BEV + Q_BEV) / V1_BEV * BEV1 + Q_BEV / V2_BEV * BEV2;
dxdt_BEV2 =  Q_BEV / V1_BEV * BEV1 - Q_BEV / V2_BEV * BEV2;

double Cpem = PEM1 / V1_PEM;
dxdt_PEM1 = -(CL_PEM + Q_PEM) / V1_PEM * PEM1 + Q_PEM / V2_PEM * PEM2;
dxdt_PEM2 =  Q_PEM / V1_PEM * PEM1 - Q_PEM / V2_PEM * PEM2;

double Cadc = ADC1 / V1_ADC;
dxdt_ADC1 = -(CL_ADC + Q_ADC) / V1_ADC * ADC1 + Q_ADC / V2_ADC * ADC2;
dxdt_ADC2 =  Q_ADC / V1_ADC * ADC1 - Q_ADC / V2_ADC * ADC2;
dxdt_MMAE = KE_MMAE * (Cadc - MMAE);

dxdt_ICX  = -K_ICX * ICX;

// ---------------- drug effects ----------------
double E_pac  = Cpac / (Cpac + EC50_PAC);
double E_icx  = ICX / (ICX + 0.5);
double E_mmae = MMAE / (MMAE + EC50_MMAE);
double Cbev_nM = Cbev * 1000.0 / 149.0;
double f_free  = KD_BEV / (KD_BEV + Cbev_nM);     // free fraction of VEGF-A
double RO      = Cpem / (Cpem + EC50_RO);         // PD-1 occupancy

// ---------------- radiotherapy (LQ + Lea-Catcheside) ----------------
double Ddot   = K_DEL * RTX;                      // Gy/d being delivered
dxdt_RTX  = -Ddot;
dxdt_FXD  =  Ddot - K_RPR * FXD;
dxdt_CUMD =  Ddot;
dxdt_REG  =  K_RG * Ddot - K_RGO * REG;
double alpha_eff = ALPHA * (1.0 + EPS_RS * ADD / (ADD + K_RS));
double h_RT  = Ddot * (alpha_eff + 2.0 * BETA * FXD);
double REG4  = pow(REG, 4.0);
double f_rep = REG4 / (REG4 + 1.0);

// ---------------- tumour ----------------
double VA   = AS + AR + AD;
double Vtot = VA + OB;
double VAv  = AS + AR;
double gA   = log(KCAP / fmax(VA, 1e-12)) / log(KCAP / VREF);
gA = fmin(gA, GMAX);
double gB   = log(KCAP / fmax(OB, 1e-12)) / log(KCAP / VREF);
gB = fmin(gB, GMAX);
double bev_inh = 1.0 - I_BEV * (1.0 - f_free);
double h_chem  = K_PT * ADD + K_PAC * E_pac + K_ICXK * E_icx;
double h_tv    = K_TV * E_mmae;
double h_ici   = K_ICI * CPSF * RO * EFF / (1.0 + Vtot / K_ET);
double growA   = G * gA * bev_inh + D_PROLIF * ALPHA * f_rep;
double growB   = G * gB * bev_inh;

double killS = (h_RT + h_chem + h_tv + h_ici) * AS;
double killR = (h_RT + F_R * h_chem + h_tv + h_ici) * AR;
double killB = (h_chem + h_tv + h_ici) * OB;
double clr   = K_CLR * AD;

dxdt_AS = growA * AS - killS;
dxdt_AR = growA * AR - killR;
dxdt_AD = killS + killR - clr;
dxdt_OB = growB * OB - killB;
dxdt_DTH = clr + killB;

// ---------------- immune ----------------
dxdt_EFF = K_EFF * (1.0 + S_ICD * AD / (AD + K_ICD) - EFF);

// ---------------- biomarkers ----------------
double VEGF_free = VEGFT * f_free;
dxdt_VEGFT = KDEG_V * (VEGF_H + VEGF_T * Vtot) - KDEG_V * VEGF_free - KEL_C * (VEGFT - VEGF_free);
dxdt_SCC   = KDEG_SCC * (SCC_FLOOR + SCC_P * Vtot) - KDEG_SCC * SCC;
dxdt_CTH   = CT_Q * (VAv + OB) + CT_KILL * (clr + killB) - KCL_CT * CTH;

$TABLE
double VA_t   = AS + AR + AD;
double Dratio = pow(VA_t / V0, 1.0/3.0);
capture C_CIS  = CIS / V_CIS;
capture C_PAC  = PAC1 / V1_PAC;
capture C_BEV  = BEV1 / V1_BEV;
capture C_PEM  = PEM1 / V1_PEM;
capture C_ADC  = ADC1 / V1_ADC;
capture PD1_RO = (PEM1 / V1_PEM) / (PEM1 / V1_PEM + EC50_RO);
capture VEGF_FREE = VEGFT * KD_BEV / (KD_BEV + BEV1 / V1_BEV * 1000.0 / 149.0);
capture VA_TOT = VA_t;
capture VA_VIA = AS + AR;
capture V_TOT  = VA_t + OB;
capture D_RATIO = Dratio;
capture FRAC_R = AR / fmax(AS + AR, 1e-30);
'

mod_cc <- mcode_cache("cc_v2", cc_code, quiet = TRUE)

## ---------------------------------------------------------------------------
## Typical patient, dosing helpers (BSA 1.7 m2, 67 kg)
## ---------------------------------------------------------------------------
BSA <- 1.7; WT <- 67
RHO <- 1e8                 # clonogens per cm3 (10 % of cells), TCP only

ev_cis <- function(times, mg_m2 = 40) {
  ev(cmt = "CIS", amt = mg_m2 * BSA, rate = mg_m2 * BSA * 24, time = times)       # 1-h infusion
}
ev_pac <- function(times, mg_m2 = 175) {
  ev(cmt = "PAC1", amt = mg_m2 * BSA, rate = mg_m2 * BSA * 8, time = times)       # 3-h infusion
}
ev_bev <- function(times, mg_kg = 15) ev(cmt = "BEV1", amt = mg_kg * WT, time = times)
ev_pem <- function(times, mg = 200)   ev(cmt = "PEM1", amt = mg, time = times)
ev_adc <- function(times, mg_kg = 2)  ev(cmt = "ADC1", amt = min(mg_kg * WT, 200), time = times)
ev_icx <- function(times)             ev(cmt = "ICX",  amt = 1, time = times)
ev_rt  <- function(times, dose)       ev(cmt = "RTX",  amt = dose, time = times)

## Standard LACC radiotherapy: EBRT 45 Gy / 25 fx (Mon-Fri) + HDR brachy 7 Gy x 4.
## brachy_start lets the overall treatment time (OTT) be prolonged.
rt_schedule <- function(brachy_start = 35, brachy_gap = c(0, 3, 7, 10)) {
  ebrt <- as.vector(outer(0:4, seq(0, 28, 7), "+"))
  rbind(data.frame(time = sort(ebrt), dose = 1.8),
        data.frame(time = brachy_start + brachy_gap, dose = 7))
}

as_events <- function(...) {
  e <- list(...); e <- e[!vapply(e, is.null, TRUE)]
  df <- bind_rows(lapply(e, as.data.frame))
  df$evid <- 1
  if (!"rate" %in% names(df)) df$rate <- 0
  df$rate[is.na(df$rate)] <- 0
  df[order(df$time), c("time", "cmt", "amt", "rate", "evid")]
}

## Named regimens (doses before day `stop` are kept: used to stop at progression)
regimen <- function(arm, stop = Inf, bev = TRUE) {
  q3 <- function(n, start = 0) start + 21 * (0:(n - 1))
  e <- switch(arm,
    untreated  = NULL,
    rt_alone   = list(ev_rt(rt_schedule()$time, rt_schedule()$dose)),
    ccrt       = list(ev_rt(rt_schedule()$time, rt_schedule()$dose), ev_cis(seq(0, 28, 7))),
    ccrt_pembro= list(ev_rt(rt_schedule()$time, rt_schedule()$dose), ev_cis(seq(0, 28, 7)),
                      ev_pem(q3(5)), ev_pem(105 + 42 * (0:14), mg = 400)),
    chemo      = list(ev_cis(q3(6), 50), ev_pac(q3(6))),
    chemo_bev  = list(ev_cis(q3(6), 50), ev_pac(q3(6)), ev_bev(q3(52))),
    chemo_pembro = c(list(ev_cis(q3(6), 50), ev_pac(q3(6)), ev_pem(q3(35))),
                     if (bev) list(ev_bev(q3(52)))),
    chemo_placebo = c(list(ev_cis(q3(6), 50), ev_pac(q3(6))), if (bev) list(ev_bev(q3(52)))),
    pembro     = list(ev_pem(q3(35))),
    tv         = list(ev_adc(q3(52))),
    ic_chemo   = list(ev_icx(q3(52))),
    stop("unknown arm: ", arm))
  if (is.null(e)) return(NULL)
  ev <- do.call(as_events, e)
  ev[ev$time < stop, , drop = FALSE]
}

## custom CCRT with modified OTT (brachy start day) for the OTT analysis
regimen_ott <- function(brachy_start, cis = TRUE) {
  s <- rt_schedule(brachy_start)
  do.call(as_events, c(list(ev_rt(s$time, s$dose)), if (cis) list(ev_cis(seq(0, 28, 7)))))
}

## ---------------------------------------------------------------------------
## Fitted population parameters (cc_fit.R -> cc_fit.csv; defaults below equal the 2026-12-14 fit)
## ---------------------------------------------------------------------------
cc_pop <- list(                         # defaults = cc_fit.csv (2026-12-14)
  G_med    = 0.01221, G_sd    = 0.6,     # lognormal net growth at <= 50 cm3 (1/d)
  V0_RM    = 40,     V0_RM_sd = 0.8,    # R/M measurable burden (cm3)
  V0_LA    = 40,     V0_LA_sd = 0.7,    # LACC primary volume (cm3)
  R1L      = 0.2200, R2L = 0.6597, R_sd = 1.5,  # logit-normal resistant fraction
  KICI_med = 0.00542, KICI_sd = 1.2,
  ALPHA_mu = 0.3390, ALPHA_sd = 0.08,
  OB_med   = 8.080e-03, OB_sd   = 3.0,     # occult distant burden in LACC (cm3)
  P_OB0    = 0.25,                       # fraction of LACC with no occult disease
  KCLR_med = 0.0560, KCLR_sd = 0.4,
  FDEATH   = 6.373,  FDEATH_sd = 0.6,    # lethal burden = FDEATH x baseline (R/M)
  PRS_med  = 13.3 * 30.4375              # LACC post-recurrence survival median (d) = R/M 1L chemo OS
)
fit_file <- file.path(if (exists("CC_DIR")) CC_DIR else ".", "cc_fit.csv")
if (file.exists(fit_file)) {
  ff <- read.csv(fit_file, stringsAsFactors = FALSE)
  for (i in seq_len(nrow(ff))) cc_pop[[ff$par[i]]] <- ff$value[i]
}
FIXED <- list(K_PT = 0.2343, K_PAC = 0.1339, I_BEV = 0.4078, K_TV = 0.01415, K_ICXK = 0.3215)
if (file.exists(fit_file)) for (nm in names(FIXED)) if (!is.null(cc_pop[[nm]])) FIXED[[nm]] <- cc_pop[[nm]]

## ---------------------------------------------------------------------------
## Virtual populations
## ---------------------------------------------------------------------------
make_vpop <- function(n, setting = c("RM1L", "RM2L", "LACC"), seed = 1, pop = cc_pop) {
  setting <- match.arg(setting)
  set.seed(seed)
  z <- matrix(rnorm(n * 8), n)
  logit_inv <- function(x) 1 / (1 + exp(-x))
  r_med <- if (setting == "RM2L") pop$R2L else pop$R1L
  vp <- data.frame(
    ID    = seq_len(n),
    G     = pop$G_med * exp(pop$G_sd * z[, 1]),
    RFR   = logit_inv(qlogis(r_med) + pop$R_sd * z[, 2]),
    K_ICI = pop$KICI_med * exp(pop$KICI_sd * z[, 3]),
    K_CLR = pop$KCLR_med * exp(pop$KCLR_sd * z[, 4]),
    SCC_P = 0.125 * exp(0.9 * z[, 5]),
    FDEATH = pop$FDEATH * exp(pop$FDEATH_sd * z[, 6]),
    U1 = runif(n), U2 = runif(n), U3 = runif(n),
    SJ = runif(n, -7, 7)          # visit-window jitter of scheduled scans (days)
  )
  if (setting == "LACC") {
    vp$V0    <- pop$V0_LA * exp(pop$V0_LA_sd * z[, 7])
    vp$ALPHA <- pmax(0.03, pop$ALPHA_mu + pop$ALPHA_sd * z[, 8])
    has_ob   <- runif(n) > pop$P_OB0
    vp$OB0   <- ifelse(has_ob, pop$OB_med * exp(pop$OB_sd * rnorm(n)), 0)
    vp$OB0   <- pmin(vp$OB0, 0.4)
  } else {
    vp$V0    <- pop$V0_RM * exp(pop$V0_RM_sd * z[, 7])
    vp$ALPHA <- pop$ALPHA_mu
    vp$OB0   <- 0
  }
  vp
}

## Expand one regimen per ID (optionally truncated at a per-ID stop day,
## optionally with a per-ID bevacizumab flag) into an mrgsolve data set
build_data <- function(vp, arm, stop = NULL, bev = NULL) {
  out <- vector("list", nrow(vp))
  for (i in seq_len(nrow(vp))) {
    st <- if (is.null(stop)) Inf else stop[i]
    bv <- if (is.null(bev)) TRUE else bev[i]
    e  <- regimen(arm, st, bv)
    if (is.null(e) || nrow(e) == 0) e <- data.frame(time = 0, cmt = "ICX", amt = 0, rate = 0, evid = 1)
    e$ID <- vp$ID[i]
    out[[i]] <- e
  }
  bind_rows(out)
}

run_arm <- function(vp, arm, end = 3 * 365, stop = NULL, bev = NULL, delta = 7,
                    extra_times = NULL, pars = FIXED, CPSF = 1, data = NULL) {
  d <- if (is.null(data)) build_data(vp, arm, stop, bev) else data
  tg <- sort(unique(c(seq(0, end, delta), extra_times)))
  mod_cc %>% param(pars) %>% param(CPSF = CPSF) %>%
    idata_set(vp[, c("ID", "G", "RFR", "K_ICI", "K_CLR", "SCC_P", "V0", "ALPHA", "OB0")]) %>%
    data_set(d) %>%
    mrgsim_df(tgrid = tg, end = -1, obsonly = TRUE, maxsteps = 1e6,
              rtol = 1e-6, atol = 1e-10, hmax = 0.5)
}

## ---------------------------------------------------------------------------
## Endpoints
## ---------------------------------------------------------------------------
## RECIST 1.1 on a sphere-equivalent diameter: D/D0 = (V/V0)^(1/3).
## PR/CR: D <= 0.7 D0 ; PD: D >= 1.2 x nadir D. Assessment every `q` days.
## Lethal burden for OS: V >= FDEATH x V0 (after therapy stops at progression).
recist_rm <- function(sim, vp, q = 42, confirm = FALSE, horizon = 3 * 365) {
  res <- lapply(split(sim, sim$ID), function(s) {
    id <- s$ID[1]; p <- vp[vp$ID == id, ]
    scans <- seq(q, horizon - 7, q) + p$SJ
    dr <- approx(s$time, s$D_RATIO, scans, rule = 2)$y
    nadir <- cummin(c(1, dr))[-1]
    nadir_prev <- c(1, head(nadir, -1))
    pd_i <- which(dr >= 1.2 * nadir_prev)
    pfs <- if (length(pd_i)) scans[pd_i[1]] else NA
    upto <- if (length(pd_i)) pd_i[1] - 1 else length(scans)
    resp <- dr[seq_len(upto)] <= 0.7
    rsp <- if (confirm) any(resp[-1] & resp[-length(resp)]) else any(resp)
    if (upto == 0) rsp <- FALSE
    data.frame(ID = id, resp = rsp, pfs = ifelse(is.na(pfs), horizon, pfs),
               pfs_ev = !is.na(pfs), best = min(c(dr[seq_len(upto)], 1)))
  })
  bind_rows(res)
}

death_time <- function(sim, vp, horizon = 3 * 365) {
  bind_rows(lapply(split(sim, sim$ID), function(s) {
    p <- vp[vp$ID == s$ID[1], ]
    k <- which(s$V_TOT >= p$FDEATH * p$V0)
    data.frame(ID = s$ID[1], os = if (length(k)) s$time[k[1]] else horizon, os_ev = length(k) > 0)
  }))
}

## Full R/M trial arm: simulate, read PFS at scans, stop all therapy at PD,
## re-simulate, read OS from the lethal-burden rule.
trial_rm <- function(vp, arm, q = 42, confirm = FALSE, horizon = 3 * 365,
                     bev = NULL, CPSF = 1, pars = FIXED) {
  scans <- seq(q, horizon, q)
  s1 <- run_arm(vp, arm, horizon, bev = bev, extra_times = scans, CPSF = CPSF, pars = pars)
  r  <- recist_rm(s1, vp, q, confirm, horizon)
  s2 <- run_arm(vp, arm, horizon, stop = r$pfs, bev = bev, extra_times = scans, CPSF = CPSF, pars = pars)
  d  <- death_time(s2, vp, horizon)
  out <- merge(r, d, by = "ID")
  out$os <- pmax(out$os, out$pfs * out$pfs_ev)   # death cannot precede a recorded PD scan
  attr(out, "sim") <- s2
  out
}

## LACC: Poisson tumour control at site A and at the occult site; recurrence
## = (local) site-A mass > max(1 cm3, 1.728 x nadir) or (distant) occult site
## > 0.5 cm3, assessed q12w for 2 y then q24w, starting at day 90.
trial_lacc <- function(vp, arm, horizon = 5 * 365, CPSF = 1, pars = FIXED, data = NULL) {
  scans <- c(seq(90, 730, 84), seq(730 + 168, horizon, 168))
  s <- run_arm(vp, arm, horizon, extra_times = c(scans, 28, 31, 35, 49), CPSF = CPSF,
               pars = pars, data = data)
  res <- lapply(split(s, s$ID), function(x) {
    p <- vp[vp$ID == x$ID[1], ]
    tcpA <- exp(-RHO * min(x$VA_VIA))
    tcpB <- if (p$OB0 > 0) exp(-RHO * min(x$OB)) else 1
    localfail <- p$U1 > tcpA
    distfail  <- p$U2 > tcpB
    va <- approx(x$time, x$VA_TOT, scans, rule = 2)$y
    ob <- approx(x$time, x$OB, scans, rule = 2)$y
    nad <- cummin(va)
    tl <- if (localfail) scans[which(va > pmax(1, 1.728 * nad))[1]] else NA
    td <- if (distfail) scans[which(ob > 0.5)[1]] else NA
    tl <- ifelse(is.na(tl), Inf, tl); td <- ifelse(is.na(td), Inf, td)
    t_ev <- min(tl, td)
    ## death: recurrence + post-recurrence survival (exponential, median PRS_med;
    ## no salvage-specific modelling) — LACC OS is therefore driven by PFS alone
    tdth <- if (is.finite(t_ev)) t_ev + cc_pop$PRS_med * log(1 / p$U3) / log(2) else Inf
    v28 <- approx(x$time, x$VA_TOT, 31)$y / p$V0
    data.frame(ID = p$ID, tcpA = tcpA, local = is.finite(tl), distant = is.finite(td),
               t_local = min(tl, horizon), t_dist = min(td, horizon),
               pfs = min(t_ev, horizon), pfs_ev = is.finite(t_ev),
               os = min(tdth, horizon), os_ev = is.finite(tdth),
               resid31 = v28, cumdose = max(x$CUMD))
  })
  out <- bind_rows(res)
  attr(out, "sim") <- s
  out
}

km_at <- function(t, ev, at) {
  f <- survfit(Surv(t, ev) ~ 1)
  summary(f, times = at, extend = TRUE)$surv
}
km_median <- function(t, ev) {
  f <- survfit(Surv(t, ev) ~ 1)
  unname(summary(f)$table["median"])
}
hr_cox <- function(t1, e1, t0, e0) {
  d <- data.frame(t = c(t1, t0), e = c(e1, e0), g = rep(1:0, c(length(t1), length(t0))))
  unname(exp(coef(coxph(Surv(t, e) ~ g, data = d))))
}

## ---------------------------------------------------------------------------
## Scenario summary (run as a script)
## ---------------------------------------------------------------------------
if (sys.nframe() == 0L || isTRUE(getOption("cc.run_main"))) {
  t0 <- Sys.time()
  m2d <- 30.4375
  N <- 300
  vp1 <- make_vpop(N, "RM1L", seed = 11)
  vp2 <- make_vpop(N, "RM2L", seed = 12)
  vpL <- make_vpop(N, "LACC", seed = 13)
  set.seed(14); bevflag <- runif(N) < 0.63
  rows <- list()
  add_rm <- function(lbl, r) {
    rows[[length(rows) + 1]] <<- data.frame(
      scenario = lbl, ORR = round(100 * mean(r$resp), 1),
      mPFS_mo = round(km_median(r$pfs, r$pfs_ev) / m2d, 1),
      mOS_mo = round(km_median(r$os, r$os_ev) / m2d, 1), PFS24 = NA, OS36 = NA)
  }
  add_la <- function(lbl, r) {
    rows[[length(rows) + 1]] <<- data.frame(
      scenario = lbl, ORR = NA, mPFS_mo = NA, mOS_mo = NA,
      PFS24 = round(100 * km_at(r$pfs, r$pfs_ev, 730), 1),
      OS36 = round(100 * km_at(r$os, r$os_ev, 1095), 1))
  }
  add_la("S1 LACC: RT alone", trial_lacc(vpL, "rt_alone"))
  add_la("S2 LACC: cisplatin CCRT", trial_lacc(vpL, "ccrt"))
  add_la("S3 LACC: CCRT + pembrolizumab (KEYNOTE-A18)", trial_lacc(vpL, "ccrt_pembro"))
  add_rm("S4 R/M 1L: cisplatin-paclitaxel (GOG-240)", trial_rm(vp1, "chemo"))
  add_rm("S5 R/M 1L: + bevacizumab (GOG-240)", trial_rm(vp1, "chemo_bev"))
  add_rm("S6 R/M 1L: + pembrolizumab +/- bev (KEYNOTE-826)", trial_rm(vp1, "chemo_pembro", q = 63, confirm = TRUE, bev = bevflag))
  add_rm("S7 R/M 2L: tisotumab vedotin (innovaTV 301)", trial_rm(vp2, "tv", confirm = TRUE))
  add_rm("S8 R/M 2L: investigator-choice chemo (innovaTV 301)", trial_rm(vp2, "ic_chemo", confirm = TRUE))
  add_rm("S9 R/M 2L: pembrolizumab mono (KEYNOTE-158)", trial_rm(vp2, "pembro", q = 63, confirm = TRUE))
  print(bind_rows(rows), row.names = FALSE)
  cat(sprintf("runtime %.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
