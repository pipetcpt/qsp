## ============================================================================
## Alzheimer's disease (AD) — QSP model
## ============================================================================
## Version : 2.0 (2026-12-11) — rebuilt during scheduled validation.
##           v1.0 (2026-06) did not compile (compartments listed in $CAPTURE);
##           once patched, untreated MMSE fell from 28 to 6 within one year,
##           donepezil drove acetylcholine to 1,100x baseline and then NaN,
##           and lecanemab 1-20 mg/kg gave identical results. See
##           ad_validation_report.md.
## Units   : time in days (age = AGE0 + time/365.25). Disease rates are written
##           per year and divided by 365.25 inside $ODE. Drug amounts in mg,
##           concentrations in mg/L (= ug/mL); donepezil and memantine are
##           reported in ng/mL. Amyloid plaque is in Centiloids (CL).
##
## Structure (19 ODE states)
##   PK      DON_GUT, DON_C     donepezil (oral, 1-compartment)
##           MEM_GUT, MEM_C     memantine (oral, 1-compartment)
##           LEC_C, LEC_P       lecanemab (IV, 2-compartment)
##           DNM_C, DNM_P       donanemab (IV, 2-compartment)
##   Amyloid ABS                soluble Abeta42 (ISF, normalised; production vs
##                              age-dependent clearance and plaque sequestration)
##           ABO                soluble aggregates (oligomers/protofibrils):
##                              primary nucleation + plaque-catalysed secondary
##                              nucleation; bound by lecanemab
##           PLQ                plaque (Centiloids): growth from ABO, microglial
##                              clearance, antibody-mediated removal
##   Tau     PTAU               soluble p-tau (plasma p-tau217, fold of normal)
##           TAU                neocortical tau tangles (tau-PET SUVR above 1.10):
##                              amyloid-gated seeding and self-propagation
##   Glia    MIC                microglial/astrocytic activation (1 = resting)
##   Neuro   NEU                neuronal/synaptic integrity (1 = healthy);
##                              CDR-SB = 18 x (1 - NEU)
##           BFCN               basal forebrain cholinergic neurons (fraction)
##   Effect  CHE, NME           effect compartments for cortical AChE inhibition
##                              and NMDA-receptor occupancy (symptomatic effect)
##   Safety  ARIA               cumulative ARIA-E hazard (antibody-driven plaque
##                              removal rate, APOE e4 dose)
##
## The disease starts from a healthy steady state at age 30. Abeta clearance
## slows with age (Patterson 2015: 2.5-fold longer Abeta half-life over five
## decades) and with each APOE e4 allele; once aggregation outpaces saturable
## microglial clearance, plaque grows autocatalytically and sequesters soluble
## Abeta, which gives the sigmoid amyloid time course. Aggregates above a
## threshold gate tau seeding/spread; tau (plus a smaller direct aggregate
## term) drives neurodegeneration and CDR-SB.
##
## Calibration anchors (PMIDs verified, see ad_references.md)
##   Bateman 2006 Nat Med 16799555      Abeta FCR 8.3 %/h -> KS 1.99/day
##   Patterson 2015 Ann Neurol 26040676 2.5-fold longer half-life over 50 y
##   Villemagne 2013 Lancet Neurol 23477989  12.0 y from SUVR 1.2 to 1.5 (18 to
##                                      46 CL), 19.2 y from 1.5 to AD level
##                                      (118 CL), positivity 17 y and memory
##                                      impairment 3.3 y before dementia
##   Jack 2013 Neurology 23446680       inverted-U accumulation rate, plateau
##   Jansen 2015 JAMA 25988462          age at 15 % amyloid positivity:
##                                      e4/e4 40, e3/e4 55, e3/e3 65 y
##   Gueorguieva 2025 A&D 40667684      donanemab t1/2 12.1 d; plaque
##                                      re-accumulation 2.8 CL/y; >15 ug/mL
##   Gueorguieva 2023 CPT 36805552      donanemab: most cleared by 52 weeks
##   Mintun 2021 NEJM 33720637          donanemab -85.06 CL vs placebo, 76 wk
##   van Dyck 2023 NEJM 36449413        CLARITY AD: CDR-SB 1.21 vs 1.66
##                                      (-0.45), -59.1 CL, ADAS-cog14 -1.44,
##                                      ARIA-E 12.6 %
##   Sims 2023 JAMA 37459141            TRAILBLAZER-ALZ 2: CDR-SB low/medium
##                                      tau 1.20 vs 1.88, combined 1.72 vs 2.42;
##                                      ARIA-E 24.0 %
##   Wang 2025 A&D 40172303             modified donanemab titration ARIA-E
##                                      13.7 % vs 23.7 % at 24 weeks
##   Honig 2024 ART 38730496            lecanemab ARIA-E: e4 carriers 16.8 %,
##                                      homozygotes 34.5 %
##   Rogers 1998 BJCP 9839759           donepezil t1/2 79.5 h
##   Bohnen 2005 JNNP 15716518          cortical AChE inhibition 19.1 % (PET)
##   Birks 2018 Cochrane 29923184       donepezil 10 mg 26 wk: ADAS-cog -2.67,
##                                      MMSE +1.05
##   Howard 2012 NEJM 22397651          DOMINO: donepezil +1.9 SMMSE,
##                                      memantine +1.2 SMMSE (moderate-severe)
##   Periclou 2006 CPT 16413248         memantine 10 mg bid Cmax,ss 82 ng/mL
##   Swanson 2021 ART 33865446          lecanemab phase 2: -0.306 SUVr (18 mo)
##
## Usage
##   source("ad_mrgsolve_model.R")     # defines functions only
##   main_ad()                         # validation + scenarios, writes
##                                     # ad_calibration.csv and
##                                     # ad_validation_output.txt
## ============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

AD_Y <- 365.25

ad_code <- '
$PROB Alzheimer disease QSP model v2.0 (time in days)

$PARAM
// ---- subject ----
AGE0 = 30, WT = 70, APOE4 = 0, FAD = 0, AGING = 1
ETA_CLR = 0, ETA_TAU = 0, ETA_NEU = 0
// initial disease state (negative = healthy steady state at age 30)
I_ABS = -1, I_ABO = -1, I_PLQ = -1, I_PTAU = -1, I_TAU = -1
I_MIC = -1, I_NEU = -1, I_BFCN = -1, I_VASC = -1
// ---- donepezil: Rogers 1998 t1/2 79.5 h; V/F 12 L/kg ----
KA_DON = 36, V_DON = 840, T12_DON = 3.3125
IC50_DON = 0.2418     // mg/L, apparent cortical AChE IC50 (Bohnen 2005 19.1 %)
// ---- memantine: Periclou 2006 ----
KA_MEM = 9.6, V_MEM = 850, CL_MEM = 245
FU_MEM = 0.55, IC50_MEM = 0.179   // mg/L (1 uM), NMDA channel block
// ---- lecanemab (IV) ----
CL_LEC = 0.434, V1_LEC = 3.22, Q_LEC = 0.50, V2_LEC = 0.80
KMAX_LEC = 0.5494, EC50_LEC = 40     // plaque removal (1/y, ug/mL)
KPF_LEC = 3.0, EC50_PF = 30       // protofibril neutralisation
// ---- donanemab (IV) ----
CL_DNM = 0.42, V1_DNM = 3.4, Q_DNM = 0.6, V2_DNM = 3.0
KMAX_DNM = 2.0974, EC50_DNM = 12
// ---- amyloid (fitted: Villemagne 2013, Gueorguieva 2025) ----
KS = 1.99, KSEQ = 2.98, KAGE = 0.0183, APOE_CLR = 0.85, APOE_CLR2 = 0.50
KA_AGG = 0.1, A0 = 0.0465, PREF = 143.68
G0 = 4.6685, VCLR = 0.5360, KCLR = 0.4442, PMAX = 174.2, MIC_CLR = 0.5, FADX = 1.2
// ---- tau (fitted) ----
ATHR = 71.01, A50 = 36.08, KT0 = 0.02527, KT = 0.09094, FT = 3.2200, TMAX = 1.5, TSC = 0.6483
// ---- glia and p-tau ----
KMIC = 4, MP = 1.0, P50M = 40, MT = 1.0
KPT = 4, APT = 2.0, P50PT = 3.0, BPT = 2.0
// ---- neurodegeneration / cholinergic ----
KN = 0.09753, NT = 1.5, WA = 1.0702, TN50 = 0.1, KBF = 0.25
// ---- symptomatic effect ----
KE0_DON = 0.1, FD = 0.3933, KE0_MEM = 0.1, FM = 0.2669
// ---- ARIA-E ----
KV_LEC = 27, KV_DNM = 600, EC50V = 1000, KVR = 0.5, CAR_LEC = 9.059
KAR = 0.0026498, NAR = 2, AR_E4_1 = 1.8, AR_E4_2 = 6.3

$CMT DON_GUT DON_C MEM_GUT MEM_C LEC_C LEC_P DNM_C DNM_P
ABS ABO PLQ PTAU TAU MIC NEU BFCN VASC CHE NME ARIA

$MAIN
double CLRA = (APOE4 >= 2 ? APOE_CLR2 : pow(APOE_CLR, APOE4)) * exp(ETA_CLR);
double ABS_h = 1.0 / CLRA;
ABS_0  = I_ABS  >= 0 ? I_ABS  : ABS_h;
ABO_0  = I_ABO  >= 0 ? I_ABO  : (1.0 + FAD * FADX) * (1.0 + FAD * FADX) * ABS_h * ABS_h * A0;
PLQ_0  = I_PLQ  >= 0 ? I_PLQ  : 0.0;
PTAU_0 = I_PTAU >= 0 ? I_PTAU : 1.0 + APT * ABO_0 / (ABO_0 + P50PT);
TAU_0  = I_TAU  >= 0 ? I_TAU  : 0.0;
MIC_0  = I_MIC  >= 0 ? I_MIC  : 1.0;
NEU_0  = I_NEU  >= 0 ? I_NEU  : 1.0;
BFCN_0 = I_BFCN >= 0 ? I_BFCN : 1.0;
VASC_0 = I_VASC >= 0 ? I_VASC : PLQ_0 / 100.0;
double CL_DON = 0.693147 * V_DON / T12_DON;

$ODE
double Y = 365.25;
double age  = AGE0 + SOLVERTIME / Y;
double agef = exp(2.0 * KAGE * (age - 30.0) * AGING);
// ---------------- PK ----------------
double c_don = DON_C / V_DON;
double c_mem = MEM_C / V_MEM;
double c_lec = LEC_C / V1_LEC;
double c_dnm = DNM_C / V1_DNM;
dxdt_DON_GUT = -KA_DON * DON_GUT;
dxdt_DON_C   =  KA_DON * DON_GUT - CL_DON / V_DON * DON_C;
dxdt_MEM_GUT = -KA_MEM * MEM_GUT;
dxdt_MEM_C   =  KA_MEM * MEM_GUT - CL_MEM / V_MEM * MEM_C;
dxdt_LEC_C = -(CL_LEC + Q_LEC) / V1_LEC * LEC_C + Q_LEC / V2_LEC * LEC_P;
dxdt_LEC_P =  Q_LEC / V1_LEC * LEC_C - Q_LEC / V2_LEC * LEC_P;
dxdt_DNM_C = -(CL_DNM + Q_DNM) / V1_DNM * DNM_C + Q_DNM / V2_DNM * DNM_P;
dxdt_DNM_P =  Q_DNM / V1_DNM * DNM_C - Q_DNM / V2_DNM * DNM_P;
double inh   = c_don / (c_don + IC50_DON);
double occ   = FU_MEM * c_mem / (FU_MEM * c_mem + IC50_MEM);
double e_lec = c_lec / (c_lec + EC50_LEC);
double e_pf  = c_lec / (c_lec + EC50_PF);
double e_dnm = c_dnm / (c_dnm + EC50_DNM);
// ---------------- amyloid ----------------
double Plq = PLQ > 0 ? PLQ : 0.0;
double prod = 1.0 + FAD * FADX;
dxdt_ABS = KS * (prod - (CLRA + KSEQ * Plq / 100.0) * ABS);
double Sf = prod / CLRA;                              // free Abeta42 supply
double ABO_ss = Sf * Sf * (A0 * agef + Plq / PREF);   // age-dependent primary + plaque-catalysed secondary nucleation
dxdt_ABO = KA_AGG * (ABO_ss - ABO) - KA_AGG * KPF_LEC * e_pf * ABO;
double rm_lec = KMAX_LEC * e_lec * Plq;
double rm_dnm = KMAX_DNM * e_dnm * Plq;
double clr_mg = VCLR * (1.0 + MIC_CLR * (MIC - 1.0)) * Plq / (Plq + KCLR);
double cap = Plq < PMAX ? 1.0 - Plq / PMAX : 0.0;
dxdt_PLQ = (G0 * ABO * cap - clr_mg - rm_lec - rm_dnm) / Y;
// ---------------- tau ----------------
double aex  = Plq - ATHR > 0 ? Plq - ATHR : 0.0;
double amyd = aex / (aex + A50);
double Tau  = TAU > 0 ? TAU : 0.0;
dxdt_TAU  = (KT0 * amyd + KT * exp(ETA_TAU) * (amyd + FT) * Tau * (1.0 - Tau / TMAX)) / Y;
dxdt_MIC  = KMIC * (1.0 + MP * Plq / (Plq + P50M) + MT * Tau - MIC) / Y;
dxdt_PTAU = KPT * (1.0 + APT * ABO / (ABO + P50PT) + BPT * Tau - PTAU) / Y;
// ---------------- neurodegeneration ----------------
dxdt_NEU  = -KN * exp(ETA_NEU) * (pow(Tau, NT) + WA * amyd * Tau / (Tau + TN50)) * NEU / Y;
dxdt_BFCN = -KBF * Tau * BFCN / Y;
// ---------------- symptomatic effect sites ----------------
dxdt_CHE = KE0_DON * (inh - CHE);
dxdt_NME = KE0_MEM * (occ - NME);
// ---------------- ARIA-E hazard ----------------
double arf = APOE4 >= 2 ? AR_E4_2 : (APOE4 >= 1 ? AR_E4_1 : 1.0);
// vascular (CAA) amyloid tracks plaque; antibodies strip it, and the ARIA-E
// hazard rises steeply with the stripping rate (titration lowers the peak)
double Vasc = VASC > 0 ? VASC : 0.0;
double vf_lec = KV_LEC * c_lec / (c_lec + EC50V) * Vasc;
double vf_dnm = KV_DNM * c_dnm / (c_dnm + EC50V) * Vasc;
dxdt_VASC = (KVR * (Plq / 100.0 - VASC) - vf_lec - vf_dnm) / Y;
dxdt_ARIA = KAR * arf * (CAR_LEC * pow(vf_lec, NAR) + pow(vf_dnm, NAR)) / Y;

$TABLE
double AGE = AGE0 + TIME / 365.25;
double CL = PLQ;
double TAU_SUVR = 1.10 + TSC * TAU;
double CDRSB_S = 18.0 * (1.0 - NEU);
double che = CHE < 0.99 ? CHE : 0.99;
double SYM = 1.0 - (1.0 - FD * che / (1.0 - che)) * (1.0 - FM * NME);
double CDRSB = CDRSB_S * (1.0 - SYM);
double MMSE  = 30.0 - 1.45 * CDRSB;
if (MMSE < 0) MMSE = 0;
double ADAS11 = 6.0 + 3.2 * CDRSB;
double ADAS14 = 4.0 + 1.25 * ADAS11;
double CSF_AB42 = 1100.0 * ABS * CLRA;
double PTAU217 = PTAU;
double GFAP = 100.0 * (1.0 + 0.8 * (MIC - 1.0));
double C_DON = DON_C / V_DON * 1000.0;
double C_MEM = MEM_C / V_MEM * 1000.0;
double C_LEC = LEC_C / V1_LEC;
double C_DNM = DNM_C / V1_DNM;
double AChE_INH = 100.0 * C_DON / (C_DON + 1000.0 * IC50_DON);
double ACH = BFCN / (1.0 - AChE_INH / 100.0);
double NMDA_OCC = 100.0 * FU_MEM * C_MEM / (FU_MEM * C_MEM + 1000.0 * IC50_MEM);
double P_ARIA = 1.0 - exp(-ARIA);

$CAPTURE AGE CL TAU_SUVR CDRSB_S CDRSB MMSE ADAS11 ADAS14 CSF_AB42 PTAU217 GFAP
C_DON C_MEM C_LEC C_DNM AChE_INH ACH NMDA_OCC SYM P_ARIA
'

ad_mod <- function() mcode_cache("ad_v2", ad_code, quiet = TRUE)

AD_STATES <- c("ABS", "ABO", "PLQ", "PTAU", "TAU", "MIC", "NEU", "BFCN", "VASC")

## ---------------------------------------------------------------------------
## Dosing
## ---------------------------------------------------------------------------
## drug: donepezil | memantine | lecanemab | lecanemab_maint | donanemab |
##       donanemab_mod ; start in days; weeks of treatment
ad_dose <- function(drug, start = 0, weeks = 78, wt = 70, dose = NULL) {
  d <- function(time, amt, cmt, ii = 0, addl = 0, rate = 0)
    data.frame(time = time, amt = amt, cmt = cmt, ii = ii, addl = addl,
               rate = rate, evid = 1)
  n_days <- weeks * 7
  switch(drug,
    donepezil = {
      # 5 mg for 4 weeks, then 10 mg (or `dose`) once daily
      dd <- if (is.null(dose)) 10 else dose
      rbind(d(start, min(5, dd), "DON_GUT", 1, 27),
            d(start + 28, dd, "DON_GUT", 1, max(0, n_days - 29)))
    },
    memantine = {
      # weekly titration 5 -> 10 -> 15 -> 20 mg/day, then 10 mg twice daily
      rbind(d(start, 5, "MEM_GUT", 1, 6),
            d(start + 7, 5, "MEM_GUT", 0.5, 13),
            d(start + 14, 7.5, "MEM_GUT", 0.5, 13),
            d(start + 21, 10, "MEM_GUT", 0.5, max(0, 2 * (n_days - 21) - 1)))
    },
    lecanemab = {
      amt <- if (is.null(dose)) 10 * wt else dose
      n <- floor(n_days / 14)
      d(start, amt, "LEC_C", 14, n - 1, rate = amt * 24)   # 1-h infusion
    },
    lecanemab_maint = {
      # 10 mg/kg q2w for 18 months, then 10 mg/kg q4w (2025 label update)
      amt <- 10 * wt
      n1 <- floor(78 * 7 / 14)
      n2 <- max(0, floor((n_days - n1 * 14) / 28))
      out <- d(start, amt, "LEC_C", 14, n1 - 1, rate = amt * 24)
      if (n2 > 0) out <- rbind(out, d(start + n1 * 14, amt, "LEC_C", 28, n2 - 1, rate = amt * 24))
      out
    },
    donanemab = {
      n <- floor(n_days / 28)
      rbind(d(start, 700, "DNM_C", 28, 2, rate = 700 * 48),
            d(start + 84, 1400, "DNM_C", 28, max(0, n - 4), rate = 1400 * 48))
    },
    donanemab_mod = {
      n <- floor(n_days / 28)
      rbind(d(start, 350, "DNM_C", rate = 350 * 48),
            d(start + 28, 700, "DNM_C", rate = 700 * 48),
            d(start + 56, 1050, "DNM_C", rate = 1050 * 48),
            d(start + 84, 1400, "DNM_C", 28, max(0, n - 4), rate = 1400 * 48))
    },
    stop("unknown drug ", drug))
}

ad_events <- function(drugs, start = 0, weeks = 78, wt = 70) {
  if (length(drugs) == 0) return(NULL)
  ev <- do.call(rbind, lapply(drugs, ad_dose, start = start, weeks = weeks, wt = wt))
  ev[order(ev$time), ]
}

## ---------------------------------------------------------------------------
## Single-subject runs
## ---------------------------------------------------------------------------
## Typical patient used for natural-history fitting: APOE e3/e3, ETA_CLR -0.42
## (46 CL at 66 y, dementia at 83 y). Scenarios use the modal trial participant,
## an APOE e3/e4 heterozygote with the same ETA (CDR-SB 3.2 at ~73 y).
## Population median e3/e3 person: ETA_CLR 0.05.
AD_TYPICAL <- list(ETA_CLR = -0.42, APOE4 = 0)
AD_SCEN_APOE <- 1

ad_param <- function(mod, ...) {
  p <- list(...)
  p <- p[names(p) %in% names(param(mod))]
  if (length(p)) mod <- param(mod, p)
  mod
}

## Natural history from the healthy state at age 30
ad_natural <- function(mod = ad_mod(), end_age = 100, delta = AD_Y / 12, ...) {
  m <- ad_param(mod, AGE0 = 30, ...)
  m <- ad_param(m, ...)
  as.data.frame(mrgsim(m, end = (end_age - 30) * AD_Y, delta = delta, obsonly = TRUE))
}

## Disease state of a subject at a given age (named list of I_* values)
ad_state_at <- function(df, age) {
  i <- which.min(abs(df$AGE - age))
  s <- as.list(df[i, AD_STATES])
  names(s) <- paste0("I_", AD_STATES)
  s
}

## Treat a subject from `start_age` for `weeks` (optionally from a supplied state)
ad_treat <- function(drugs = character(0), start_age = 75, weeks = 78, mod = ad_mod(),
                     state = NULL, delta = 7, extra_weeks = 0, wt = 70, ...) {
  if (is.null(state)) {
    nh <- ad_natural(mod, end_age = start_age + 0.1, delta = AD_Y / 52, ...)
    state <- ad_state_at(nh, start_age)
  }
  m <- do.call(ad_param, c(list(mod), state, list(AGE0 = start_age), list(...)))
  end <- (weeks + extra_weeks) * 7
  ev <- ad_events(drugs, 0, weeks, wt = wt)
  if (is.null(ev)) {
    out <- mrgsim(m, end = end, delta = delta, obsonly = TRUE)
  } else {
    ev$ID <- 1
    out <- mrgsim(m, data = ev, end = end, delta = delta, obsonly = TRUE)
  }
  as.data.frame(out)
}

## ---------------------------------------------------------------------------
## Virtual population and trials
## ---------------------------------------------------------------------------
AD_APOE_TRIAL <- c(0.31, 0.53, 0.16)   # non-carrier / heterozygote / homozygote

ad_pop <- function(n = 3000, seed = 20261211, apoe = NULL, mu_clr = 0.05,
                   om_clr = 0.45, om_tau = 0.50, om_neu = 0.15) {
  set.seed(seed)
  data.frame(ID = seq_len(n),
             APOE4 = if (is.null(apoe)) sample(0:2, n, TRUE, prob = c(0.70, 0.27, 0.03)) else apoe,
             ETA_CLR = rnorm(n, mu_clr, om_clr),
             ETA_TAU = rnorm(n, 0, om_tau),
             ETA_NEU = rnorm(n, 0, om_neu))
}

ad_pop_sim <- function(pop, mod = ad_mod(), end_age = 100, delta = AD_Y / 4) {
  m <- param(mod, AGE0 = 30)
  as.data.frame(mrgsim(m, idata = pop, end = (end_age - 30) * AD_Y, delta = delta,
                       obsonly = TRUE, carry_out = "APOE4"))
}

## Enrol subjects at a random time inside the early-AD window
## (CDR-SB lo..hi, amyloid >= cl_min, age 50-90, optional tau window).
ad_enroll <- function(sim, pop, n = 400, seed = 1, cdr = c(0.5, 5.5), cl_min = 30,
                      tau = c(-Inf, Inf), age = c(50, 90), apoe_mix = AD_APOE_TRIAL) {
  set.seed(seed)
  el <- sim[sim$CDRSB >= cdr[1] & sim$CDRSB <= cdr[2] & sim$CL >= cl_min &
              sim$TAU_SUVR >= tau[1] & sim$TAU_SUVR <= tau[2] &
              sim$AGE >= age[1] & sim$AGE <= age[2], ]
  pick <- el %>% group_by(ID) %>% slice_sample(n = 1) %>% ungroup() %>% as.data.frame()
  pick <- merge(pick, pop[, c("ID", "ETA_CLR", "ETA_TAU", "ETA_NEU")], by = "ID")
  # match the trial APOE distribution
  out <- do.call(rbind, lapply(0:2, function(g) {
    k <- round(n * apoe_mix[g + 1]); cand <- pick[pick$APOE4 == g, ]
    if (nrow(cand) == 0 || k == 0) return(NULL)
    cand[sample(nrow(cand), k, replace = nrow(cand) < k), ]
  }))
  st <- out[, AD_STATES]; names(st) <- paste0("I_", AD_STATES)
  data.frame(ID = seq_len(nrow(out)), AGE0 = out$AGE, APOE4 = out$APOE4,
             ETA_CLR = out$ETA_CLR, ETA_TAU = out$ETA_TAU, ETA_NEU = out$ETA_NEU, st)
}

## Run one arm of a trial for an enrolled cohort. Donanemab arms apply the
## TRAILBLAZER-ALZ 2 dose-completion rule (switch to placebo once amyloid
## < 11 CL at week 24 or 52).
ad_trial <- function(cohort, drugs = character(0), weeks = 78, mod = ad_mod(),
                     delta = 7, stop_rule = any(grepl("donanemab", drugs)), extra_weeks = 0) {
  end <- (weeks + extra_weeks) * 7
  run <- function(stop_day) {
    if (length(drugs) == 0) {
      return(as.data.frame(mrgsim(mod, idata = cohort, end = end, delta = delta,
                                  obsonly = TRUE, carry_out = "APOE4")))
    }
    ev <- do.call(rbind, lapply(seq_len(nrow(cohort)), function(i) {
      e <- ad_events(drugs, 0, weeks)
      e <- e[e$time < stop_day[i], ]
      # truncate repeated doses at the stop day
      if (nrow(e)) {
        last <- e$time + e$ii * e$addl
        over <- e$ii > 0 & last >= stop_day[i]
        e$addl[over] <- pmax(0, ceiling((stop_day[i] - e$time[over]) / e$ii[over]) - 1)
      }
      if (nrow(e)) e$ID <- cohort$ID[i]
      e
    }))
    ev <- ev[order(ev$ID, ev$time), ]
    as.data.frame(mrgsim(mod, data = ev, idata = cohort, end = end, delta = delta,
                         obsonly = TRUE, carry_out = "APOE4"))
  }
  stop_day <- rep(Inf, nrow(cohort))
  out <- run(stop_day)
  if (stop_rule) {
    for (wk in c(24, 52)) {
      at <- out[abs(out$time - wk * 7) < delta / 2, c("ID", "CL")]
      done <- at$ID[at$CL < 11 & is.infinite(stop_day[match(at$ID, cohort$ID)])]
      if (length(done)) {
        stop_day[match(done, cohort$ID)] <- wk * 7
        out <- run(stop_day)
      }
    }
  }
  out$stop_day <- stop_day[match(out$ID, cohort$ID)]
  out
}

## Change from baseline at week `wk` (mean over the cohort)
ad_change <- function(out, var, wk) {
  b <- out[out$time == 0, c("ID", var)]
  e <- out[abs(out$time - wk * 7) < 3.6, c("ID", var)]
  m <- merge(b, e, by = "ID")
  mean(m[[3]] - m[[2]])
}
ad_at <- function(out, var, wk) mean(out[abs(out$time - wk * 7) < 3.6, var])

## ---------------------------------------------------------------------------
## Scenarios (APOE e3/e4 patient, treatment from CDR-SB 3.2 at ~73 y unless stated)
## ---------------------------------------------------------------------------
ad_scenarios <- function() {
  list(
    list(key = "untreated",   label = "1. Untreated (natural history)", drugs = character(0)),
    list(key = "donepezil",   label = "2. Donepezil 10 mg/day", drugs = "donepezil"),
    list(key = "memantine",   label = "3. Memantine 10 mg bid", drugs = "memantine"),
    list(key = "don_mem",     label = "4. Donepezil + memantine", drugs = c("donepezil", "memantine")),
    list(key = "lecanemab",   label = "5. Lecanemab 10 mg/kg q2w", drugs = "lecanemab"),
    list(key = "lec_maint",   label = "6. Lecanemab q2w 18 mo -> q4w maintenance", drugs = "lecanemab_maint"),
    list(key = "donanemab",   label = "7. Donanemab (700 x3 -> 1400 mg q4w, stop when cleared)", drugs = "donanemab"),
    list(key = "donanemab_mod", label = "8. Donanemab modified titration", drugs = "donanemab_mod"),
    list(key = "lec_don",     label = "9. Lecanemab + donepezil", drugs = c("lecanemab", "donepezil")),
    list(key = "lec_e4e4",    label = "10. Lecanemab, APOE e4/e4", drugs = "lecanemab", APOE4 = 2),
    list(key = "lec_late",    label = "11. Lecanemab started at moderate AD (CDR-SB ~9)", drugs = "lecanemab", late = TRUE),
    list(key = "fad",         label = "12. PSEN1/APP carrier (Abeta42 production x2.2), untreated", drugs = character(0), FAD = 1)
  )
}

ad_run_scenarios <- function(years = 4, mod = ad_mod(), which = NULL) {
  sc <- ad_scenarios()
  if (!is.null(which)) sc <- Filter(function(s) s$key %in% which, sc)
  nh <- ad_natural(mod, end_age = 100, delta = AD_Y / 52, ETA_CLR = AD_TYPICAL$ETA_CLR,
                   APOE4 = AD_SCEN_APOE)
  age_early <- nh$AGE[which(nh$CDRSB >= 3.2)[1]]
  age_late  <- nh$AGE[which(nh$CDRSB >= 9)[1]]
  do.call(rbind, lapply(sc, function(s) {
    apoe <- if (is.null(s$APOE4)) AD_SCEN_APOE else s$APOE4
    fad  <- if (is.null(s$FAD)) 0 else s$FAD
    if (apoe != AD_SCEN_APOE || fad != 0) {
      nh2 <- ad_natural(mod, end_age = 100, delta = AD_Y / 52, ETA_CLR = AD_TYPICAL$ETA_CLR,
                        APOE4 = apoe, FAD = fad)
      a0 <- nh2$AGE[which(nh2$CDRSB >= 3.2)[1]]
    } else { nh2 <- nh; a0 <- if (isTRUE(s$late)) age_late else age_early }
    st <- ad_state_at(nh2, a0)
    w <- years * 52
    dr <- s$drugs
    out <- do.call(ad_treat, c(list(drugs = dr, start_age = a0, weeks = w, mod = mod,
                                    state = st, delta = 7), list(ETA_CLR = AD_TYPICAL$ETA_CLR,
                                    APOE4 = apoe, FAD = fad)))
    out$scenario <- s$label; out$key <- s$key; out$years <- out$time / AD_Y
    out
  }))
}

ad_scenario_summary <- function(sim) {
  sim %>% group_by(key, scenario) %>%
    summarise(start_age = round(first(AGE), 1),
              CDRSB_0 = round(first(CDRSB), 2),
              dCDRSB_18m = round(CDRSB[which.min(abs(time - 546))] - first(CDRSB), 2),
              dCDRSB_4y = round(last(CDRSB) - first(CDRSB), 2),
              MMSE_4y = round(last(MMSE), 1),
              CL_0 = round(first(CL), 1), CL_18m = round(CL[which.min(abs(time - 546))], 1),
              CL_4y = round(last(CL), 1),
              tau_4y = round(last(TAU_SUVR), 3),
              P_ARIA = round(100 * max(P_ARIA), 1), .groups = "drop") %>%
    arrange(as.integer(sub("\\..*", "", scenario))) %>% as.data.frame()
}

## ---------------------------------------------------------------------------
## Validation: every check is written to ad_calibration.csv
##   kind = fitted (used to set a parameter), held-out (not used in fitting),
##          structural (mass balance, steady state, bounds)
## ---------------------------------------------------------------------------
ad_cohorts <- function(mod = ad_mod(), n = 300) {
  pop <- ad_pop()
  sim <- ad_pop_sim(pop, mod)
  list(pop = pop, sim = sim,
       # CLARITY AD: MCI/mild AD (MMSE 22-30), amyloid positive
       clarity = ad_enroll(sim, pop, n = n, cdr = c(1.5, 6.0), age = c(50, 85), seed = 1),
       # TRAILBLAZER-ALZ 2: MMSE 20-28, amyloid >= 37 CL, tau PET positive
       tb = ad_enroll(sim, pop, n = n, cdr = c(1.4, 6.9), cl_min = 37, tau = c(1.15, Inf),
                      age = c(50, 85), seed = 2),
       # donepezil RCTs (Birks 2018): mild-moderate AD, MMSE ~10-26
       mildmod = ad_enroll(sim, pop, n = 200, cdr = c(2.8, 12.4), age = c(55, 90), seed = 3,
                           apoe_mix = c(0.45, 0.45, 0.10)),
       # DOMINO: moderate-severe AD, SMMSE 5-13
       severe = ad_enroll(sim, pop, n = 200, cdr = c(11.7, 17.2), age = c(55, 95), seed = 4,
                          apoe_mix = c(0.45, 0.45, 0.10)))
}

ad_validate <- function(verbose = TRUE, mod = ad_mod()) {
  res <- list()
  add <- function(check, observed, model, lower, upper, source, kind) {
    res[[length(res) + 1]] <<- data.frame(check = check, observed = observed, model = model,
      lower = lower, upper = upper, pass = is.finite(model) && model >= lower && model <= upper,
      source = source, kind = kind, stringsAsFactors = FALSE)
  }
  Y <- AD_Y
  ## ---- structural -------------------------------------------------------
  hs <- as.data.frame(mrgsim(param(mod, AGING = 0, AGE0 = 30), end = 500 * Y, delta = 50 * Y))
  st <- as.list(hs[nrow(hs), AD_STATES]); names(st) <- paste0("I_", AD_STATES)
  h2 <- as.data.frame(mrgsim(do.call(param, c(list(mod), st, list(AGING = 0, AGE0 = 30))),
                             end = 100 * Y, delta = 5 * Y))
  drift <- max(sapply(AD_STATES, function(v) max(abs(h2[[v]] - h2[[v]][1]))))
  add("Healthy (no ageing): disease states stay at steady state for 100 y (max drift)", 0, drift,
      0, 1e-6, "structural", "structural")
  nh <- ad_natural(mod, end_age = 100, delta = Y / 24, ETA_CLR = AD_TYPICAL$ETA_CLR)
  ok <- all(nh[, AD_STATES] > -1e-9) && all(nh$NEU <= 1 + 1e-12) && max(nh$CL) < 250
  add("All disease states non-negative and bounded (30-100 y)", 1, as.numeric(ok), 1, 1,
      "structural", "structural")
  d <- ad_treat("donepezil", start_age = 40, weeks = 10, mod = mod, delta = 1 / 48, ETA_CLR = 2)
  ss <- d[d$time >= 63 & d$time <= 64, ]
  auc <- sum(diff(ss$time) * (head(ss$C_DON, -1) + tail(ss$C_DON, -1)) / 2) / 1000
  cl_don <- 0.693147 * param(mod)$V_DON / param(mod)$T12_DON
  add("Donepezil mass balance AUC(tau,ss)*CL/dose", 1, auc * cl_don / 10, 0.98, 1.02,
      "structural", "structural")

  ## ---- PK ---------------------------------------------------------------
  t12 <- function(df, col, from, to) {
    x <- df[df$time >= from & df$time <= to & df[[col]] > 0, ]
    log(2) / -coef(lm(log(x[[col]]) ~ x$time))[2]
  }
  dd <- ad_treat("donepezil", start_age = 40, weeks = 8, extra_weeks = 3, mod = mod,
                 delta = 1 / 24, ETA_CLR = 2)
  add("Donepezil terminal t1/2 (h)", 79.5, 24 * t12(dd, "C_DON", 58, 75), 60.5, 98.5,
      "Rogers 1998 BJCP (79.5 +/- 19.0 h)", "fitted")
  add("Donepezil 10 mg/d: cortical AChE inhibition at steady state (%)", 19.1,
      mean(ss$AChE_INH), 9.7, 28.5, "Bohnen 2005 JNNP (PET, 19.1 +/- 9.4 %)", "fitted")
  m <- ad_treat("memantine", start_age = 40, weeks = 8, mod = mod, delta = 1 / 24, ETA_CLR = 2)
  add("Memantine 10 mg bid: steady-state Cmax (ng/mL)", 82,
      max(m$C_MEM[m$time > 49]), 70, 95, "Periclou 2006 CPT (82, 95% CI 70-95)", "fitted")
  dn <- ad_treat("donanemab", start_age = 40, weeks = 24, extra_weeks = 12, mod = mod,
                 delta = 1 / 4, ETA_CLR = 2)
  add("Donanemab terminal t1/2 (days)", 12.1, t12(dn, "C_DNM", 215, 250), 10, 14,
      "Gueorguieva 2025 A&D", "fitted")
  add("Donanemab 1400 mg q4w: mean concentration above 15 ug/mL threshold", 15,
      mean(dn$C_DNM[dn$time >= 140 & dn$time < 168]), 15, Inf,
      "Gueorguieva 2025 A&D (amyloid reduction needs > 15 ug/mL)", "held-out")
  lc <- ad_treat("lecanemab", start_age = 40, weeks = 26, extra_weeks = 6, mod = mod,
                 delta = 1 / 4, ETA_CLR = 2)
  add("Lecanemab terminal t1/2 (days)", 6, t12(lc, "C_LEC", 190, 215), 5, 7,
      "Lecanemab prescribing information (5-7 d)", "fitted")

  ## ---- natural history (typical patient) ----------------------------------
  f_age <- function(v, x) nh$AGE[which(v >= x)[1]]
  a18 <- f_age(nh$CL, 18); a46 <- f_age(nh$CL, 46); a118 <- f_age(nh$CL, 118)
  adem <- f_age(nh$CDRSB, 4.5); amci <- f_age(nh$CDRSB, 1.0)
  add("Amyloid PiB SUVR 1.2 -> 1.5 (18 -> 46 CL): duration (y)", 12.0, a46 - a18, 10.1, 14.9,
      "Villemagne 2013 Lancet Neurol", "fitted")
  add("Amyloid SUVR 1.5 -> AD level (46 -> 118 CL): duration (y)", 19.2, a118 - a46, 16.8, 22.5,
      "Villemagne 2013 Lancet Neurol", "fitted")
  add("Amyloid positivity (46 CL) precedes dementia (CDR-SB 4.5) by (y)", 17.0, adem - a46,
      14.9, 19.9, "Villemagne 2013 Lancet Neurol", "fitted")
  add("Memory impairment (CDR-SB 1) precedes dementia by (y)", 3.3, adem - amci, 2.5, 4.5,
      "Villemagne 2013 Lancet Neurol", "fitted")
  nx <- ad_natural(mod, end_age = 125, delta = Y / 24, ETA_CLR = AD_TYPICAL$ETA_CLR)
  rate_at <- function(x) { i <- which(nx$CL >= x)[1]; (nx$CL[i + 24] - nx$CL[i]) }
  inv_u <- rate_at(60) > rate_at(10) && rate_at(60) > rate_at(140)
  add("Amyloid accumulation rate is an inverted U of amyloid level (10 < 60 > 140 CL)", 1,
      as.numeric(inv_u), 1, 1, "Jack 2013 Neurology", "held-out")
  # plaque removed to 5 CL at 78 y (soluble aggregates and vascular amyloid reset)
  s78 <- ad_state_at(nh, 78); s78$I_PLQ <- 5; s78$I_ABO <- -1; s78$I_VASC <- 0.05
  rg <- ad_treat(character(0), start_age = 78, weeks = 104, mod = mod, state = s78,
                 ETA_CLR = AD_TYPICAL$ETA_CLR)
  add("Plaque re-accumulation after clearance at 78 y (CL/y, first 2 y from 5 CL)", 2.8,
      (rg$CL[nrow(rg)] - 5) / 2, 2.16, 3.11, "Gueorguieva 2025 A&D (2.8, 2.16-3.11)", "fitted")
  fd <- ad_natural(mod, end_age = 100, delta = Y / 24, FAD = 1, ETA_CLR = 0.05)
  add("PSEN1/APP carrier: amyloid PET positive -> dementia (y)", 18,
      fd$AGE[which(fd$CDRSB >= 4.5)[1]] - fd$AGE[which(fd$CL >= 24)[1]], 14, 22,
      "Bateman 2012 NEJM (DIAN: PET 15 y before onset, dementia 3 y after)", "held-out")

  ## ---- population ---------------------------------------------------------
  co <- ad_cohorts(mod)
  sim <- co$sim
  cu <- sim[sim$CDRSB < 0.5, ]
  cu$a <- round(cu$AGE)
  age15 <- function(g) { s <- cu[cu$APOE4 == g, ]; p <- tapply(s$CL >= 24, s$a, mean)
    as.numeric(names(p))[which(p >= 0.15)[1]] }
  add("Age at 15 % amyloid positivity, APOE e3/e3 (y)", 65, age15(0), 60, 70, "Jansen 2015 JAMA", "fitted")
  add("Age at 15 % amyloid positivity, APOE e3/e4 (y)", 55, age15(1), 50, 60, "Jansen 2015 JAMA", "fitted")
  add("Age at 15 % amyloid positivity, APOE e4/e4 (y)", 40, age15(2), 35, 45, "Jansen 2015 JAMA", "fitted")
  pa <- tapply(cu$CL >= 24, cu$a, mean)
  add("Amyloid positivity in cognitively normal at 50 y (%)", 10, 100 * pa[["50"]], 8, 13,
      "Jansen 2015 JAMA", "held-out")
  add("Amyloid positivity in cognitively normal at 90 y (%)", 44, 100 * pa[["90"]], 37, 51,
      "Jansen 2015 JAMA", "held-out")

  ## ---- CLARITY AD ---------------------------------------------------------
  cl <- co$clarity
  pl <- ad_trial(cl, character(0), 78, mod, extra_weeks = 52)
  le <- ad_trial(cl, "lecanemab", 78, mod, extra_weeks = 52)
  dif <- function(a, b, v, wk) ad_change(a, v, wk) - ad_change(b, v, wk)
  add("CLARITY AD baseline CDR-SB", 3.2, mean(18 * (1 - cl$I_NEU)), 2.9, 3.5, "van Dyck 2023 NEJM", "fitted")
  add("CLARITY AD placebo CDR-SB change at 18 mo", 1.66, ad_change(pl, "CDRSB", 78), 1.50, 1.82,
      "van Dyck 2023 NEJM", "fitted")
  add("CLARITY AD lecanemab - placebo CDR-SB at 18 mo", -0.45, dif(le, pl, "CDRSB", 78), -0.67, -0.23,
      "van Dyck 2023 NEJM", "fitted")
  add("CLARITY AD lecanemab - placebo amyloid at 18 mo (CL)", -59.1, dif(le, pl, "CL", 78), -62.6, -55.6,
      "van Dyck 2023 NEJM", "fitted")
  add("CLARITY AD lecanemab - placebo ADAS-cog14 at 18 mo", -1.44, dif(le, pl, "ADAS14", 78), -2.27, -0.61,
      "van Dyck 2023 NEJM", "held-out")
  add("Lecanemab phase 2 (10 mg/kg q2w) amyloid change at 18 mo (CL; -0.306 florbetapir SUVr x 183)",
      -56, ad_change(le, "CL", 78), -66, -46, "Swanson 2021 ART; Navitsky 2018 A&D", "held-out")
  le_end <- le[abs(le$time - 78 * 7) < 3.6, ]
  add("CLARITY AD ARIA-E incidence, lecanemab (%)", 12.6, 100 * mean(le_end$P_ARIA), 10.6, 14.6,
      "van Dyck 2023 NEJM", "fitted")
  add("Lecanemab ARIA-E in APOE e4 carriers (%)", 16.8, 100 * mean(le_end$P_ARIA[le_end$APOE4 > 0]),
      13.8, 19.8, "Honig 2024 ART (core + OLE)", "fitted")
  add("Lecanemab ARIA-E in APOE e4 homozygotes (%)", 34.5, 100 * mean(le_end$P_ARIA[le_end$APOE4 == 2]),
      28.5, 40.5, "Honig 2024 ART (core + OLE)", "fitted")
  le26 <- le[abs(le$time - 26 * 7) < 3.6, ]
  add("Lecanemab: share of 18-month ARIA-E occurring by 6 months", 0.8,
      mean(le26$P_ARIA) / mean(le_end$P_ARIA), 0.7, 1, "Honig 2024 ART (ARIA-E mostly within 3-6 mo)", "held-out")
  ## ---- TRAILBLAZER-ALZ / -ALZ 2 / -ALZ 6 ---------------------------------
  tb <- co$tb
  low <- tb[1.10 + param(mod)$TSC * tb$I_TAU <= 1.46, ]
  tpl <- ad_trial(tb, character(0), 76, mod)
  tdn <- ad_trial(tb, "donanemab", 76, mod)
  lowid <- tb$ID[1.10 + param(mod)$TSC * tb$I_TAU <= 1.46]
  sub <- function(o, ids) o[o$ID %in% ids, ]
  add("TRAILBLAZER-ALZ 2: low/medium-tau share of tau-positive cohort", 0.68, nrow(low) / nrow(tb),
      0.6, 0.8, "Sims 2023 JAMA", "held-out")
  add("TRAILBLAZER-ALZ 2 placebo CDR-SB change, low/medium tau (76 wk)", 1.88,
      ad_change(sub(tpl, lowid), "CDRSB", 76), 1.68, 2.08, "Sims 2023 JAMA", "held-out")
  add("TRAILBLAZER-ALZ 2 placebo CDR-SB change, combined (76 wk)", 2.42,
      ad_change(tpl, "CDRSB", 76), 2.0, 2.84, "Sims 2023 JAMA", "held-out")
  add("TRAILBLAZER-ALZ 2 donanemab - placebo CDR-SB, low/medium tau", -0.67,
      dif(sub(tdn, lowid), sub(tpl, lowid), "CDRSB", 76), -0.95, -0.40, "Sims 2023 JAMA", "held-out")
  add("TRAILBLAZER-ALZ 2 donanemab - placebo CDR-SB, combined", -0.70,
      dif(tdn, tpl, "CDRSB", 76), -0.95, -0.45, "Sims 2023 JAMA", "held-out")
  add("TRAILBLAZER-ALZ donanemab - placebo amyloid at 76 wk (CL)", -85.06,
      dif(sub(tdn, lowid), sub(tpl, lowid), "CL", 76), -100, -70, "Mintun 2021 NEJM (model baseline ~10 CL higher)", "held-out")
  add("TRAILBLAZER-ALZ donanemab - placebo tau PET at 76 wk (|SUVR difference| small)", 0.01,
      abs(dif(sub(tdn, lowid), sub(tpl, lowid), "TAU_SUVR", 76)), 0, 0.05, "Mintun 2021 NEJM", "held-out")
  stop_d <- tapply(tdn$stop_day, tdn$ID, min)
  cl52 <- tdn[abs(tdn$time - 52 * 7) < 3.6, ]
  add("Donanemab: share with amyloid < 24.1 CL by 52 weeks", 0.6, mean(cl52$CL < 24.1), 0.5, 1,
      "Gueorguieva 2023 CPT (majority cleared by 52 wk)", "fitted")
  add("Donanemab: plasma p-tau217 below placebo at 12 weeks (difference, fold)", -0.1,
      dif(tdn, tpl, "PTAU217", 12), -Inf, 0, "Pontecorvo 2022 JAMA Neurol", "held-out")
  e76 <- tdn[abs(tdn$time - 76 * 7) < 3.6, ]
  add("TRAILBLAZER-ALZ 2 ARIA-E, donanemab (%)", 24.0, 100 * mean(e76$P_ARIA), 21, 27,
      "Sims 2023 JAMA", "held-out")
  a24 <- function(drug) { o <- ad_trial(tb, drug, 24, mod, stop_rule = FALSE)
    100 * mean(o$P_ARIA[abs(o$time - 24 * 7) < 3.6]) }
  add("TRAILBLAZER-ALZ 6 ARIA-E at 24 wk, standard titration (%)", 23.7, a24("donanemab"), 21.7, 25.7,
      "Wang 2025 A&D", "fitted")
  add("TRAILBLAZER-ALZ 6 ARIA-E at 24 wk, modified titration (%)", 13.7, a24("donanemab_mod"), 11.7, 15.7,
      "Wang 2025 A&D", "fitted")

  ## ---- symptomatic drugs ----------------------------------------------------
  mm <- co$mildmod; sv <- co$severe
  p26 <- ad_trial(mm, character(0), 26, mod, extra_weeks = 6)
  d26 <- ad_trial(mm, "donepezil", 26, mod, extra_weeks = 6)
  add("Donepezil 10 mg vs placebo, MMSE at 26 wk (mild-moderate)", 1.05, dif(d26, p26, "MMSE", 26),
      0.73, 1.37, "Birks 2018 Cochrane", "fitted")
  add("Donepezil 10 mg vs placebo, ADAS-cog at 26 wk (mild-moderate)", -2.67, dif(d26, p26, "ADAS11", 26),
      -3.31, -2.02, "Birks 2018 Cochrane", "held-out")
  w0 <- dif(d26, p26, "ADAS11", 26); w6 <- dif(d26, p26, "ADAS11", 32)
  add("Donepezil effect remaining after 6-week placebo washout (fraction)", 0, w6 / w0, -0.1, 0.25,
      "Rogers 1998 Neurology", "held-out")
  s0 <- ad_trial(sv, character(0), 52, mod)
  add("DOMINO: donepezil continued vs stopped, SMMSE at 52 wk (moderate-severe)", 1.9,
      dif(ad_trial(sv, "donepezil", 52, mod), s0, "MMSE", 52), 1.3, 2.5, "Howard 2012 NEJM", "held-out")
  add("DOMINO: memantine vs placebo, SMMSE at 52 wk", 1.2,
      dif(ad_trial(sv, "memantine", 52, mod), s0, "MMSE", 52), 0.6, 1.8, "Howard 2012 NEJM", "fitted")

  out <- do.call(rbind, res)
  if (verbose) {
    cat(sprintf("%-92s %9s %9s  %s\n", "check", "observed", "model", "pass"))
    for (i in seq_len(nrow(out)))
      cat(sprintf("%-92s %9.3f %9.3f  %s\n", substr(out$check[i], 1, 92), out$observed[i],
                  out$model[i], ifelse(out$pass[i], "PASS", "MISS")))
    cat(sprintf("\n%d/%d checks pass (%d fitted, %d held-out, %d structural)\n", sum(out$pass),
                nrow(out), sum(out$kind == "fitted"), sum(out$kind == "held-out"),
                sum(out$kind == "structural")))
  }
  invisible(out)
}

main_ad <- function(dir = ".") {
  mod <- ad_mod()
  log <- file.path(dir, "ad_validation_output.txt")
  sink(log, split = TRUE)
  on.exit(sink(), add = TRUE)
  cat("Alzheimer's disease QSP model v2.0 - validation run\n")
  cat(format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "|", R.version.string, "| mrgsolve",
      as.character(packageVersion("mrgsolve")), "\n\n")
  val <- ad_validate(mod = mod)
  write.csv(val, file.path(dir, "ad_calibration.csv"), row.names = FALSE)
  cat("\nScenario summary (APOE e3/e4 patient from CDR-SB 3.2, 4 years)\n")
  print(ad_scenario_summary(ad_run_scenarios(4, mod)), row.names = FALSE)
  invisible(val)
}

if (sys.nframe() == 0) main_ad()
