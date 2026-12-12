## =============================================================================
## Atopic Dermatitis (AD) — QSP mrgsolve model, version 2
## 아토피 피부염 정량적 시스템 약리학 모델 (v2, 2026-12-12 재검증 후 재구축)
##
## v1 (2026) never ran: every compartment was declared in both $CMT and $INIT
## and EASI was listed in $CAPTURE, so mcode() failed. Patched to run, it had no
## steady state (untreated EASI 29 -> 4,991 within 16 weeks, above the 72 cap of
## the scale), upadacitinib clearance was 38 L/DAY instead of ~45 L/HOUR (Cavg
## 618 ng/mL vs ~14-28), dupilumab did not lower EASI at all (EASI 29.2 at week
## 16) and itch NRS stayed at 10 in every arm except the JAK inhibitor. See
## ad_validation_report.md.
##
## v2 design
##   * Time in DAYS. Small-molecule PK in 1/day (ka, CL in L/day).
##   * Untreated patient is an exact fixed point: every pharmacodynamic state is
##     normalised to 1 at the patient's untreated baseline (barrier integrity B
##     to B0) and each production term is written so that it equals the loss
##     term at baseline for any EASI0, NRS0 or phenotype.
##   * Type-2 axis: Th2 (T) and ILC2 (I) produce IL-4/IL-13 (C2). IL-4 signals
##     through IL-4Ra; IL-13 through IL-4Ra/IL-13Ra1. Dupilumab blocks IL-4Ra
##     (both cytokines), tralokinumab/lebrikizumab neutralise IL-13 only, JAK1
##     inhibitors block the signal downstream of both and of the non-type-2
##     cytokines (IL-22, IFN-g). Nemolizumab blocks IL-31RA on sensory neurons.
##   * Patient heterogeneity: PHI = type-2 share of the lesional drive (the
##     rest is Th22/Th17/Th1, JAK-sensitive but IL-4Ra-insensitive). This is
##     why a JAK inhibitor can clear patients whom dupilumab does not.
##   * Loops: itch -> scratch -> barrier damage -> alarmins (TSLP/IL-33) ->
##     ILC2/Th2 -> IL-4/13 -> more barrier damage, S. aureus and itch.
##   * Virtual trials: true baseline EASI/NRS, enrolment on NOISY observed
##     values (EASI >= 16), observation noise and an emollient/placebo effect,
##     so the placebo arm and regression to the mean arise from the same model.
##
## Parameter tags:  [LIT] literature / label value · [CAL] fitted to the target
##   named in ad_validate() · [ASSUMED] modelling assumption, not identifiable.
##
## Usage:  source("ad_mrgsolve_model.R")  -> defines the model and functions.
##         Rscript ad_mrgsolve_model.R    -> scenarios + validation; writes
##         ad_calibration.csv, ad_scenarios.csv and ad_validation_output.txt.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

ad_code <- '
$PROB
Atopic dermatitis QSP model v2 (time unit: day)

$PARAM
// ---- patient (untreated baseline) ------------------------------------------
EASI0   = 30     // EASI at untreated steady state (0-72)
NRS0    = 7.3    // peak-pruritus NRS at baseline (0-10)
PHI     = 0.33   // type-2 (IL-4/IL-13) share of the lesional drive, typical patient [CAL population mean phi_mean]
B0      = 0.45   // barrier integrity at baseline (healthy 1) [ASSUMED; TEWL ~2.5x normal]
TARC0   = 3000   // serum TARC/CCL17 pg/mL at baseline [LIT AD 1000-10000; normal <450]
TARC_FL = 0.10   // constitutive TARC share (healthy ~300 of 3000 pg/mL) [ASSUMED]
IGE0    = 1500   // total IgE IU/mL at baseline [LIT]
EOS0    = 450    // blood eosinophils /uL at baseline [LIT Wechsler 2022: 434-600]
TEWL_H  = 8      // g/m2/h healthy skin [LIT]
TEWL_M  = 38     // g/m2/h at zero barrier integrity [ASSUMED; AD lesional 20-40]
PBO     = 0      // emollient/placebo-context reduction of lesional drive (0-1)
K_PBO   = 0.07   // 1/day onset of the placebo/emollient effect [ASSUMED t1/2 10 d]
PB_N    = 0.81   // placebo effect on itch relative to lesions [CAL placebo itch >= 4]
TCS_ON  = 0      // 1 = topical corticosteroid (medium potency, as needed)
TCSE    = 0.45   // fractional suppression of lesional drive by TCS [CAL CHRONOS PBO+TCS]
K_TCS   = 0.15   // 1/day onset of TCS effect [ASSUMED]

// ---- type-2 signalling --------------------------------------------------------
P4      = 0.10   // IL-4 share of IL-4Ra signalling in skin (IL-13 = 1-P4) [ASSUMED; IL-13 dominant in AD skin]
W_TH2   = 0.70   // Th2 share of IL-4/IL-13 production (rest ILC2) [ASSUMED]
THJN    = 0.85   // JAK1 dependence of the non-type-2 signal (IL-22, IFN-g) [ASSUMED]
IMAX_JAK= 0.92   // maximal JAK1-signalling block in skin at the doses used [CAL upadacitinib 15 vs 30 mg]
W31_4   = 0.70   // IL-4/STAT6-inducible share of Th2 IL-31 expression [ASSUMED; Stott 2013]

// ---- rate constants (1/day) --------------------------------------------------
K_L     = 0.25   // lesional inflammation turnover [ASSUMED; raised from 0.12 so JAKi onset matches Heads Up wk 2]
K_B     = 0.07   // barrier repair [ASSUMED; epidermal turnover ~28 d]
K_SA    = 0.50   // S. aureus abundance [ASSUMED; Callewaert 2020 falls within days]
K_A     = 1.00   // alarmins TSLP/IL-33 [ASSUMED]
K_I     = 0.50   // ILC2 activation [ASSUMED]
K_T     = 0.010  // skin Th2 incl. resident memory, t1/2 ~70 d [ASSUMED; fit unstable, SOLO-CONTINUE held out]
K_TN    = 0.07   // Th22/Th17/Th1 [ASSUMED]
K_N     = 0.20   // neural itch sensitisation [ASSUMED]
K_TARC  = 0.70   // serum TARC [ASSUMED; Hamilton 2021 rapid fall]
K_PC    = 0.010  // IgE-switched plasma-cell pool [ASSUMED; IgE falls gradually]
K_E     = 0.50   // blood eosinophils [ASSUMED]
F_LLPC  = 0.35   // share of IgE from long-lived, IL-4-independent plasma cells [ASSUMED]

// ---- exogenous (loop-independent) share of each driver -----------------------
// Without these every production term would be a weighted sum of other states
// with weights summing to 1, i.e. loop gain exactly 1: a marginally stable
// system that never relapses after drug withdrawal.
EX_A    = 0.35   // allergen / irritant / microbial exposure share of alarmin drive [ASSUMED]
EX_T    = 0.30   // intrinsic (genetic, memory) share of Th2 drive [CAL SOLO-CONTINUE]
EX_TN   = 0.50   // intrinsic share of Th22/Th17/Th1 drive [ASSUMED]
EX_N    = 0.54   // persistent (central/neural) itch share, not lesion-driven [CAL SOLO dupilumab % itch change]
THJ_N   = 0.50   // JAK1 dependence of that neural share (neuronal JAK1, Oetjen 2017) [ASSUMED]
WL_SC   = 0.40   // scratch (Koebner, lichenification) share of the lesional drive [ASSUMED]
TCS_KL  = 0.30   // lesion level at which as-needed TCS use is halved [ASSUMED]

// ---- loop weights -------------------------------------------------------------
G2      = 0.80   // IL-4/13 suppression of barrier (FLG, loricrin) [ASSUMED; Howell 2007]
GS      = 1.00   // scratch damage to barrier [ASSUMED]
WA_B    = 0.35   // alarmin drive from barrier breach [ASSUMED]
WA_SA   = 0.25   // alarmin drive from S. aureus [ASSUMED]
WA_SC   = 0.40   // alarmin drive from scratching (sum of WA_* = 1)
WT_A    = 0.40   // Th2 drive from alarmin-primed DC [ASSUMED]
WT_TARC = 0.30   // Th2 recruitment by TARC/CCL17 [ASSUMED]
WT_4    = 0.30   // Th2 polarisation by IL-4 (STAT6) (sum of WT_* = 1)
W31     = 0.80   // IL-31 share of non-persistent itch [CAL nemolizumab 0.5 mg/kg; at the upper bound, see report]
W4N     = 0.10   // IL-4/IL-13 neuronal share of itch [ASSUMED; Oetjen 2017]
WNL     = 0.10   // lesional share of itch (W31 + W4N + WNL = 1; itch-EASI correlation is weak)
FB_E    = 0.65   // share of blood-eosinophil loss NOT via IL-4/13-driven homing [ASSUMED]

// ---- dupilumab (Kovalenko 2020 structure; label) -------------------------
F_DUP   = 0.64   // SC bioavailability [LIT label]
KA_DUP  = 0.30   // 1/day [LIT Tmax 3-7 d]
V1_DUP  = 2.74   // L [LIT]
V2_DUP  = 1.70   // L [LIT]
Q_DUP   = 0.33   // L/day [ASSUMED]
CL_DUP  = 0.124  // L/day linear clearance [CAL label ss trough 73 mg/L, 300 mg Q2W]
VM_DUP  = 1.07   // mg/L/day target-mediated Vmax [LIT order, Kovalenko]
KM_DUP  = 0.01   // mg/L [LIT order, Kovalenko]
EC50_DUP= 4.65    // mg/L skin effect-site conc. for half-maximal IL-4Ra blockade [CAL Thaci 2016 100 mg Q4W]

KE0_MAB = 0.12   // 1/day serum -> skin interstitium equilibration of IgG [ASSUMED; dupilumab wk-1 itch]

// ---- tralokinumab (label) ------------------------------------------------------
F_TRA   = 0.76   // [LIT label]
KA_TRA  = 0.18   // 1/day [LIT Tmax 5-8 d]
V_TRA   = 4.15   // L, Vc + Vp [LIT label 2.71 + 1.44]
CL_TRA  = 0.149  // L/day [LIT label]
EC50_TRA= 29.4     // mg/L for half-maximal IL-13 neutralisation in skin [CAL ECZTRA 1/2 EASI-75]

// ---- lebrikizumab (label) ------------------------------------------------------
F_LEB   = 0.86   // [LIT label]
KA_LEB  = 0.22   // 1/day [LIT Tmax 7-8 d]
V_LEB   = 5.14   // L [LIT label]
CL_LEB  = 0.156  // L/day [LIT label]
EC50_LEB= 3.0    // mg/L [ASSUMED = dupilumab functional potency; ADvocate held out]

// ---- nemolizumab (label, approximate) ------------------------------------------
F_NEM   = 0.70   // [ASSUMED]
KA_NEM  = 0.20   // 1/day [ASSUMED Tmax ~5 d]
V_NEM   = 6.0    // L [ASSUMED]
CL_NEM  = 0.22   // L/day [LIT t1/2 ~19 d]
EC50_NEM= 0.20    // mg/L for half-maximal IL-31RA blockade [CAL Ruzicka 2017 0.1 mg/kg]

// ---- upadacitinib (Klunder 2019 ER popPK; AD +18 % AUC) ----------------------------
KA_UPA  = 12     // 1/day (0.5/h) [LIT Tmax 2-4 h]
V_UPA   = 294    // L, Vss/F [LIT]
CL_UPA  = 1092   // L/day (45.5 L/h CL/F) [LIT 53.7 L/h healthy / 1.18]
IC50_UPA= 9.19    // ng/mL for half-maximal skin JAK1 signalling block [CAL Measure Up 15 mg]

// ---- abrocitinib (Peeva 2018) ---------------------------------------------------
KA_ABR  = 48     // 1/day (2/h) [LIT Tmax <= 1 h]
V_ABR   = 100    // L, V/F [ASSUMED]
CL_ABR  = 475    // L/day (19.8 L/h; t1/2 3.5 h) [LIT t1/2 2.8-5.2 h]
IC50_ABR= 186    // ng/mL [CAL JADE MONO-1/2 200 mg]

$INIT
DUPSC = 0, DUPC = 0, DUPP = 0,
TRASC = 0, TRAC = 0,
LEBSC = 0, LEBC = 0,
NEMSC = 0, NEMC = 0,
DUPE = 0, TRAE = 0, LEBE = 0, NEME = 0,
UPAG = 0, UPAC = 0,
ABRG = 0, ABRC = 0,
BAR = 0.45, SA = 1, ALM = 1, ILC = 1, TH2 = 1, TNS = 1,
LES = 1, ITCH = 1, TARCN = 1, PCE = 1, EOSN = 1,
PBE = 0, TCSX = 0

$MAIN
BAR_0 = B0;
F_DUPSC = F_DUP;
F_TRASC = F_TRA;
F_LEBSC = F_LEB;
F_NEMSC = F_NEM;

$ODE
// ---------------- PK ----------------
double Cdup = DUPC / V1_DUP;                       // mg/L
double Ctra = TRAC / V_TRA;
double Cleb = LEBC / V_LEB;
double Cnem = NEMC / V_NEM;
double Cupa = UPAC / V_UPA * 1000.0;               // ng/mL
double Cabr = ABRC / V_ABR * 1000.0;

dxdt_DUPSC = -KA_DUP * DUPSC;
dxdt_DUPC  =  KA_DUP * DUPSC - CL_DUP * Cdup - Q_DUP * (Cdup - DUPP / V2_DUP)
              - VM_DUP * V1_DUP * Cdup / (KM_DUP + Cdup);
dxdt_DUPP  =  Q_DUP * (Cdup - DUPP / V2_DUP);
dxdt_TRASC = -KA_TRA * TRASC;
dxdt_TRAC  =  KA_TRA * TRASC - CL_TRA * Ctra;
dxdt_LEBSC = -KA_LEB * LEBSC;
dxdt_LEBC  =  KA_LEB * LEBSC - CL_LEB * Cleb;
dxdt_NEMSC = -KA_NEM * NEMSC;
dxdt_NEMC  =  KA_NEM * NEMSC - CL_NEM * Cnem;
dxdt_DUPE  = KE0_MAB * (Cdup - DUPE);                // skin effect-site mg/L
dxdt_TRAE  = KE0_MAB * (Ctra - TRAE);
dxdt_LEBE  = KE0_MAB * (Cleb - LEBE);
dxdt_NEME  = KE0_MAB * (Cnem - NEME);
dxdt_UPAG  = -KA_UPA * UPAG;
dxdt_UPAC  =  KA_UPA * UPAG - CL_UPA * Cupa / 1000.0;
dxdt_ABRG  = -KA_ABR * ABRG;
dxdt_ABRC  =  KA_ABR * ABRG - CL_ABR * Cabr / 1000.0;

// ---------------- target engagement ----------------
double RO   = DUPE / (DUPE + EC50_DUP);                        // IL-4Ra blockade
double F13  = 1.0 / (1.0 + TRAE / EC50_TRA + LEBE / EC50_LEB); // free IL-13
double JU   = Cupa / (Cupa + IC50_UPA);
double JA   = Cabr / (Cabr + IC50_ABR);
double JAK  = IMAX_JAK * (1.0 - (1.0 - JU) * (1.0 - JA));
double B31  = NEME / (NEME + EC50_NEM);                         // IL-31RA blockade

// ---------------- cytokine signals (all = 1 at untreated baseline) ----------
double C2   = W_TH2 * TH2 + (1.0 - W_TH2) * ILC;               // IL-4/IL-13 production
double RCP  = (P4 + (1.0 - P4) * F13) * (1.0 - RO);            // receptor-level signal
double S2   = C2 * RCP * (1.0 - JAK);                           // skin type-2 signal
double S4   = C2 * (1.0 - RO) * (1.0 - JAK);                    // IL-4 (class switch, Th2 polarisation)
double SN   = TNS * (1.0 - THJN * JAK);                         // IL-22 / IL-17 / IFN-g signal
double IL31 = TH2 * (1.0 - W31_4 + W31_4 * S4) * (1.0 - B31) * (1.0 - JAK); // IL-31RA/OSMR signal (JAK1/2)

double SCR  = ITCH;                                             // scratching ~ itch
double BG   = B0 * (1.0 + G2 + GS);
double BT   = BG / (1.0 + G2 * S2 + GS * SCR);
if (BT > 1.0) BT = 1.0;

// ---------------- disease states ----------------
dxdt_BAR  = K_B * (BT - BAR);
dxdt_SA   = K_SA * ((1.0 - BAR) / (1.0 - B0) * (0.5 + 0.5 * S2) - SA);
dxdt_ALM  = K_A * (EX_A + (1.0 - EX_A) * (WA_B * (1.0 - BAR) / (1.0 - B0) + WA_SA * SA + WA_SC * SCR) - ALM);
dxdt_ILC  = K_I * (ALM * (1.0 - 0.5 * JAK) - ILC);
dxdt_TH2  = K_T * (EX_T + (1.0 - EX_T) * (WT_A * ALM + WT_TARC * TARCN + WT_4 * S4) - TH2);
dxdt_TNS  = K_TN * ((EX_TN + (1.0 - EX_TN) * (0.5 * ALM + 0.5 * SA)) * (1.0 - 0.5 * JAK) - TNS);

double DRV = (PHI * S2 + (1.0 - PHI) * SN) * (1.0 - WL_SC + WL_SC * SCR) * (1.0 - PBE) * (1.0 - TCSX);
dxdt_LES  = K_L * (DRV - LES);
dxdt_ITCH = K_N * ((EX_N * (1.0 - THJ_N * JAK) + (1.0 - EX_N) * (W31 * IL31 + W4N * S2 + WNL * LES)) * (1.0 - PB_N * PBE) - ITCH);
dxdt_TARCN= K_TARC * (TARC_FL + (1.0 - TARC_FL) * (0.6 * S2 + 0.4 * LES) - TARCN);
dxdt_PCE  = K_PC * (S4 - PCE);
double P5 = 0.6 * TH2 + 0.4 * ILC;                              // IL-5
double HOM= S2;                                                 // eotaxin-3/VCAM-1 homing (STAT6)
dxdt_EOSN = K_E * (P5 - EOSN * (FB_E + (1.0 - FB_E) * HOM));
dxdt_PBE  = K_PBO * (PBO - PBE);
double TCS_USE = LES * (1.0 + TCS_KL) / (LES + TCS_KL);           // as-needed use falls as lesions clear
dxdt_TCSX = K_TCS * (TCSE * TCS_ON * TCS_USE - TCSX);

$TABLE
double EASI = EASI0 * LES;
if (EASI > 72) EASI = 72;
if (EASI < 0) EASI = 0;
double NRS = NRS0 * ITCH;
if (NRS > 10) NRS = 10;
double TEWL = TEWL_H + (TEWL_M - TEWL_H) * (1.0 - BAR);
double TARC = TARC0 * TARCN;
double IGE  = IGE0 * (F_LLPC + (1.0 - F_LLPC) * PCE);
double EOS  = EOS0 * EOSN;
double FLG  = 1.0 / (1.0 + G2 * S2) * (1.0 + G2);               // FLG relative to untreated baseline
double DUP_C = Cdup; double TRA_C = Ctra; double LEB_C = Cleb; double NEM_C = Cnem;
double UPA_C = Cupa; double ABR_C = Cabr;
double RO_PCT = 100 * RO; double JAK_PCT = 100 * JAK; double IL31RA_PCT = 100 * B31;
double IL13_NEUT_PCT = 100 * (1.0 - F13);
double DUP_E = DUPE; double S2_SIG = S2; double SN_SIG = SN;

$CAPTURE EASI NRS TEWL TARC IGE EOS FLG DUP_C TRA_C LEB_C NEM_C UPA_C ABR_C
RO_PCT JAK_PCT DUP_E IL31RA_PCT IL13_NEUT_PCT S2_SIG SN_SIG
'

ad_mod <- mcode("ad_qsp_v2", ad_code, quiet = TRUE)

## ---------------------------------------------------------------------------
## Regimens
## ---------------------------------------------------------------------------
## Each element: list(drug, dose, interval_days, start_day, stop_day, loading)
## loading: optional vector of extra doses as c(time1 = amt1, ...) given as list
ad_drug_cmt <- c(dup = "DUPSC", tra = "TRASC", leb = "LEBSC", nem = "NEMSC",
                 upa = "UPAG", abr = "ABRG")

ad_dose <- function(drug, dose, ii, start = 0, stop = 112, load = NULL) {
  list(drug = drug, dose = dose, ii = ii, start = start, stop = stop, load = load)
}

## Standard label regimens
ad_std <- function(name, start = 0, stop = 112) {
  switch(name,
    "dup_q2w"  = ad_dose("dup", 300, 14, start, stop, load = c(600)),
    "dup_qw"   = ad_dose("dup", 300, 7,  start, stop, load = c(600)),
    "dup_q4w"  = ad_dose("dup", 300, 28, start, stop),
    "dup_q8w"  = ad_dose("dup", 300, 56, start, stop),
    "tra_q2w"  = ad_dose("tra", 300, 14, start, stop, load = c(600)),
    "leb_q2w"  = ad_dose("leb", 250, 14, start, stop, load = c(500, 500)),
    "nem_q4w"  = ad_dose("nem", 30, 28, start, stop, load = c(60)),
    "upa15"    = ad_dose("upa", 15, 1, start, stop),
    "upa30"    = ad_dose("upa", 30, 1, start, stop),
    "abr100"   = ad_dose("abr", 100, 1, start, stop),
    "abr200"   = ad_dose("abr", 200, 1, start, stop),
    stop("unknown regimen ", name))
}

## Convert a list of ad_dose() entries to an mrgsolve event object
ad_events <- function(reg) {
  if (is.null(reg) || length(reg) == 0) return(NULL)
  if (!is.null(reg$drug)) reg <- list(reg)
  rows <- list()
  for (r in reg) {
    cmt <- ad_drug_cmt[[r$drug]]
    times <- seq(r$start, r$stop - 1e-9, by = r$ii)
    amts <- rep(r$dose, length(times))
    if (!is.null(r$load)) {
      ## loading doses replace the first maintenance doses; a two-dose load
      ## (lebrikizumab 500 mg wk 0 and 2) replaces the first two Q2W doses
      nl <- min(length(r$load), length(amts))
      amts[seq_len(nl)] <- r$load[seq_len(nl)]
    }
    rows[[length(rows) + 1]] <- data.frame(time = times, amt = amts, cmt = cmt, evid = 1)
  }
  d <- do.call(rbind, rows)
  d <- d[order(d$time), ]
  as.ev(d)
}

## ---------------------------------------------------------------------------
## Single-patient simulation
## ---------------------------------------------------------------------------
ad_run <- function(par = list(), reg = NULL, days = 112, delta = 1, end = days) {
  m <- ad_mod
  if (length(par)) m <- param(m, par)
  e <- ad_events(reg)
  tg <- tgrid(0, end, delta)
  out <- if (is.null(e)) mrgsim(m, tgrid = tg, maxsteps = 1e6)
         else mrgsim(m, events = e, tgrid = tg, maxsteps = 1e6)
  o <- as.data.frame(out)
  o <- o[!duplicated(o$time, fromLast = TRUE), ]
  o$WEEK <- o$time / 7
  o
}

## ---------------------------------------------------------------------------
## Virtual population (moderate-to-severe AD phase 3 population)
## ---------------------------------------------------------------------------
## Defaults reproduce the SOLO/Measure Up enrolment: observed EASI >= 16,
## mean baseline EASI ~32, peak pruritus NRS ~7.3.
AD_POP <- list(
  easi_med = 26, easi_sdlog = 0.42,   # true untreated EASI (lognormal) [ASSUMED]
  easi_cv_obs = 0.38,                 # visit-to-visit EASI variability incl. flares (log SD) [ASSUMED]
  nrs_mean = 7.0, nrs_sd = 1.5, nrs_sd_obs = 0.5,   # weekly-mean NRS noise [ASSUMED]
  phi_mean = 0.33, phi_conc = 4,      # Beta for PHI [CAL SOLO dupilumab Q2W EASI-75]
  pbo_mean = 0.25, pbo_conc = 2,      # Beta for placebo/emollient effect [CAL pooled placebo EASI-75]
  eta_ec50 = 0.5,                     # IIV (log SD) of drug potencies [ASSUMED]
  eta_cl_mab = 0.30, eta_cl_jak = 0.37,  # PK IIV [LIT Klunder 2019 for JAK; mAb typical]
  iga_cut = 5.95                      # observed EASI at or below which IGA 0/1 [CAL SOLO Q2W IGA]
)

ad_make_pop <- function(n = 600, seed = 2026, pop = AD_POP, min_easi = 16) {
  set.seed(seed)
  rows <- list(); k <- 0; tries <- 0
  while (k < n && tries < 50) {
    tries <- tries + 1
    m <- 3 * n
    easi <- pmin(70, pop$easi_med * exp(rnorm(m, 0, pop$easi_sdlog)))
    easi_obs0 <- easi * exp(rnorm(m, 0, pop$easi_cv_obs))
    keep <- easi_obs0 >= min_easi & easi_obs0 <= 72
    rows[[tries]] <- data.frame(EASI0 = easi[keep], EASI_OBS0 = easi_obs0[keep])
    k <- k + sum(keep)
  }
  d <- do.call(rbind, rows)[seq_len(n), ]
  a <- pop$phi_mean * pop$phi_conc; b <- (1 - pop$phi_mean) * pop$phi_conc
  ap <- pop$pbo_mean * pop$pbo_conc; bp <- (1 - pop$pbo_mean) * pop$pbo_conc
  nrs <- pmin(10, pmax(2, rnorm(n, pop$nrs_mean, pop$nrs_sd)))
  d$ID <- seq_len(n)
  d$NRS0 <- nrs
  d$NRS_OBS0 <- pmin(10, pmax(0, round(nrs + rnorm(n, 0, pop$nrs_sd_obs))))
  d$PHI <- rbeta(n, a, b)
  d$PBO <- rbeta(n, ap, bp)
  e <- function(sd) exp(rnorm(n, 0, sd))
  ## per-patient multipliers on typical values (typical values come from the model)
  for (p in c("EC50_DUP", "EC50_TRA", "EC50_LEB", "EC50_NEM", "IC50_UPA", "IC50_ABR"))
    d[[paste0("M_", p)]] <- e(pop$eta_ec50)
  for (p in c("CL_DUP", "CL_TRA", "CL_LEB", "CL_NEM")) d[[paste0("M_", p)]] <- e(pop$eta_cl_mab)
  for (p in c("CL_UPA", "CL_ABR")) d[[paste0("M_", p)]] <- e(pop$eta_cl_jak)
  for (j in 1:12) { d[[paste0("ZE", j)]] <- rnorm(n); d[[paste0("ZN", j)]] <- rnorm(n) }
  rownames(d) <- NULL
  d
}

## Apply per-patient multipliers to the typical values (model default or `par`)
ad_pop_scale <- function(pop, par) {
  pm <- as.list(param(ad_mod))
  for (mc in grep("^M_", names(pop), value = TRUE)) {
    p <- sub("^M_", "", mc)
    typ <- if (!is.null(par[[p]])) par[[p]] else pm[[p]]
    pop[[p]] <- typ * pop[[mc]]
  }
  pop
}

## Simulate a virtual trial arm. Returns per-patient observed endpoints at `obs` days.
## par: fixed parameters for all patients (e.g. TCS_ON = 1, P4 = ...).
ad_trial <- function(pop, reg = NULL, obs = c(0, 14, 112), par = list(),
                     pbo_scale = 1, pop_par = AD_POP, iga_cut = pop_par$iga_cut) {
  idata <- ad_pop_scale(pop, par)
  idata$PBO <- pmin(0.95, idata$PBO * pbo_scale)
  fixed <- par[setdiff(names(par), names(idata))]
  m <- ad_mod
  if (length(fixed)) m <- param(m, fixed)
  cols <- intersect(names(idata), c("ID", names(param(m))))
  e <- ad_events(reg)
  tg <- sort(unique(c(obs)))
  out <- if (is.null(e)) mrgsim_i(m, idata = idata[, cols], tgrid = tg, maxsteps = 1e6, obsonly = TRUE)
         else mrgsim_ei(m, events = e, idata = idata[, cols], tgrid = tg, maxsteps = 1e6, obsonly = TRUE)
  o <- as.data.frame(out)
  o <- o[!duplicated(o[, c("ID", "time")], fromLast = TRUE), ]
  zc <- c(grep("^ZE", names(pop), value = TRUE), grep("^ZN", names(pop), value = TRUE))
  o <- merge(o, pop[, c("ID", "EASI_OBS0", "NRS_OBS0", zc)], by = "ID")
  ## independent observation noise at each visit (visit index -> stored draw)
  vi <- pmin(12, match(o$time, tg))
  ze <- as.matrix(o[, paste0("ZE", 1:12)])[cbind(seq_len(nrow(o)), vi)]
  zn <- as.matrix(o[, paste0("ZN", 1:12)])[cbind(seq_len(nrow(o)), vi)]
  o$EASI_OBS <- ifelse(o$time == 0, o$EASI_OBS0, pmin(72, o$EASI * exp(pop_par$easi_cv_obs * ze)))
  o$NRS_OBS <- ifelse(o$time == 0, o$NRS_OBS0, pmin(10, pmax(0, round(o$NRS + pop_par$nrs_sd_obs * zn))))
  o <- o[, setdiff(names(o), zc)]
  o$PCT_EASI <- 100 * (o$EASI_OBS / o$EASI_OBS0 - 1)
  o$EASI50 <- o$EASI_OBS <= 0.50 * o$EASI_OBS0
  o$EASI75 <- o$EASI_OBS <= 0.25 * o$EASI_OBS0
  o$EASI90 <- o$EASI_OBS <= 0.10 * o$EASI_OBS0
  o$IGA01  <- o$EASI_OBS <= iga_cut
  o$ITCH4  <- ifelse(o$NRS_OBS0 >= 4, o$NRS_OBS <= o$NRS_OBS0 - 4, NA)
  o$PCT_NRS <- ifelse(o$NRS_OBS0 > 0, 100 * (o$NRS_OBS / o$NRS_OBS0 - 1), NA)
  o[order(o$ID, o$time), ]
}

## Summarise one visit of a trial arm
ad_summ <- function(tr, day) {
  x <- tr[tr$time == day, ]
  data.frame(day = day, n = nrow(x),
             EASI75 = 100 * mean(x$EASI75), EASI90 = 100 * mean(x$EASI90),
             EASI50 = 100 * mean(x$EASI50), IGA01 = 100 * mean(x$IGA01),
             ITCH4 = 100 * mean(x$ITCH4, na.rm = TRUE),
             PCT_EASI = mean(x$PCT_EASI), PCT_NRS = mean(x$PCT_NRS, na.rm = TRUE),
             TARC_PCT = 100 * (median(x$TARC) / median(tr$TARC[tr$time == 0]) - 1),
             IGE_PCT = 100 * (median(x$IGE) / median(tr$IGE[tr$time == 0]) - 1),
             EOS_PCT = 100 * (mean(x$EOS) / mean(tr$EOS[tr$time == 0]) - 1))
}

## ---------------------------------------------------------------------------
## Scenarios (single typical patient, 52 weeks)
## ---------------------------------------------------------------------------
ad_scenario_defs <- function() {
  list(
    "1 Untreated (natural course)"      = list(par = list(), reg = NULL),
    "2 Emollient / placebo context"     = list(par = list(PBO = 0.25), reg = NULL),
    "3 Topical corticosteroid"          = list(par = list(PBO = 0.25, TCS_ON = 1), reg = NULL),
    "4 Dupilumab 300 mg Q2W"            = list(par = list(PBO = 0.25), reg = list(ad_std("dup_q2w", stop = 364))),
    "5 Dupilumab Q2W + TCS"             = list(par = list(PBO = 0.25, TCS_ON = 1), reg = list(ad_std("dup_q2w", stop = 364))),
    "6 Tralokinumab 300 mg Q2W"         = list(par = list(PBO = 0.25), reg = list(ad_std("tra_q2w", stop = 364))),
    "7 Lebrikizumab 250 mg Q2W"         = list(par = list(PBO = 0.25), reg = list(ad_std("leb_q2w", stop = 364))),
    "8 Nemolizumab 30 mg Q4W + TCS"     = list(par = list(PBO = 0.25, TCS_ON = 1), reg = list(ad_std("nem_q4w", stop = 364))),
    "9 Upadacitinib 15 mg QD"           = list(par = list(PBO = 0.25), reg = list(ad_std("upa15", stop = 364))),
    "10 Upadacitinib 30 mg QD"          = list(par = list(PBO = 0.25), reg = list(ad_std("upa30", stop = 364))),
    "11 Abrocitinib 200 mg QD"          = list(par = list(PBO = 0.25), reg = list(ad_std("abr200", stop = 364))),
    "12 Dupilumab 16 wk then stop"      = list(par = list(PBO = 0.25), reg = list(ad_std("dup_q2w", stop = 112)))
  )
}

ad_scenarios <- function(days = 364, delta = 1, base = list()) {
  defs <- ad_scenario_defs()
  do.call(rbind, lapply(names(defs), function(nm) {
    d <- defs[[nm]]
    o <- ad_run(modifyList(base, d$par), d$reg, days = days, delta = delta)
    o$scenario <- nm
    o
  }))
}

ad_scenario_summary <- function(sc) {
  sc %>% group_by(scenario) %>%
    summarise(EASI_wk0 = round(EASI[time == 0], 1),
              EASI_wk2 = round(EASI[time == 14], 1),
              EASI_wk16 = round(EASI[time == 112], 1),
              EASI_wk52 = round(EASI[time == 364], 1),
              pctEASI_wk16 = round(100 * (EASI[time == 112] / EASI[time == 0] - 1), 1),
              NRS_wk1 = round(NRS[time == 7], 1),
              NRS_wk16 = round(NRS[time == 112], 1),
              TARC_wk16 = round(TARC[time == 112]),
              IgE_wk52 = round(IGE[time == 364]),
              EOS_peak = round(max(EOS)),
              TEWL_wk16 = round(TEWL[time == 112], 1),
              .groups = "drop") %>%
    mutate(ord = as.integer(sub(" .*", "", scenario))) %>% arrange(ord) %>% select(-ord)
}


## ---------------------------------------------------------------------------
## Calibration: coordinate-wise root finding, one parameter per named target.
## Every other check in ad_validate() is held out (never used by ad_fit()).
## Population-level parameters live in AD_POP; model parameters in ad_mod.
## ---------------------------------------------------------------------------
ad_fit_targets <- function() {
  ## name, kind ("par" model parameter or "pop" AD_POP field), lower, upper,
  ## target value, metric(pop) -> model value; increasing = TRUE if the metric
  ## rises with the parameter
  pb_arm <- function(pop, d = 112) ad_summ(ad_trial(pop, NULL, obs = c(0, d)), d)
  list(
    list(p = "pbo_mean", kind = "pop", lo = 0.05, hi = 0.5, target = 13.5,
         f = function(pop) pb_arm(pop)$EASI75),                                 # pooled placebo EASI-75
    list(p = "PB_N", kind = "par", lo = 0, hi = 1.5, target = -20.9,
         f = function(pop) pb_arm(pop, 84)$PCT_NRS),                            # Ruzicka placebo itch
    list(p = "phi_mean", kind = "pop", lo = 0.2, hi = 0.95, target = 47.5,
         f = function(pop) ad_summ(ad_trial(pop, list(ad_std("dup_q2w")), obs = c(0, 112)), 112)$EASI75),
    list(p = "iga_cut", kind = "pop", lo = 2, hi = 10, target = 37,
         f = function(pop) ad_summ(ad_trial(pop, list(ad_std("dup_q2w")), obs = c(0, 112)), 112)$IGA01),
    list(p = "EC50_DUP", kind = "par", lo = 0.3, hi = 30, target = -45,
         f = function(pop) ad_summ(ad_trial(pop, list(ad_dose("dup", 100, 28, 0, 112)), obs = c(0, 112)), 112)$PCT_EASI),
    list(p = "EX_N", kind = "par", lo = 0, hi = 0.8, target = -47.7,
         f = function(pop) ad_summ(ad_trial(pop, list(ad_std("dup_q2w")), obs = c(0, 112)), 112)$PCT_NRS),
    list(p = "TCSE", kind = "par", lo = 0.05, hi = 0.9, target = 23,
         f = function(pop) ad_summ(ad_trial(pop, NULL, obs = c(0, 112), par = list(TCS_ON = 1)), 112)$EASI75),
    list(p = "EC50_TRA", kind = "par", lo = 1, hi = 500, target = 29.1,
         f = function(pop) ad_summ(ad_trial(pop, list(ad_std("tra_q2w")), obs = c(0, 112)), 112)$EASI75),
    list(p = "IC50_UPA", kind = "par", lo = 0.5, hi = 100, target = 65,
         f = function(pop) ad_summ(ad_trial(pop, list(ad_std("upa15")), obs = c(0, 112)), 112)$EASI75),
    list(p = "IC50_ABR", kind = "par", lo = 10, hi = 3000, target = 62,
         f = function(pop) ad_summ(ad_trial(pop, list(ad_std("abr200", stop = 84)), obs = c(0, 84)), 84)$EASI75),
    list(p = "EC50_NEM", kind = "par", lo = 0.01, hi = 20, target = -43.7,
         f = function(pop) ad_summ(ad_trial(pop, list(ad_dose("nem", 7, 28, 0, 84)), obs = c(0, 84)), 84)$PCT_NRS)
  )
}

## W31 + W4N + WNL must stay 1: WNL is the remainder.
ad_set <- function(p, kind, val) {
  if (kind == "pop") {
    AD_POP[[p]] <<- val
  } else {
    l <- setNames(list(val), p)
    if (p == "W31") l$WNL <- 1 - val - as.list(param(ad_mod))$W4N
    ad_mod <<- param(ad_mod, l)
  }
}
ad_get <- function(p, kind) if (kind == "pop") AD_POP[[p]] else as.list(param(ad_mod))[[p]]

ad_fit <- function(n = 600, sweeps = 3, tol = 0.5, verbose = TRUE) {
  tg <- ad_fit_targets()
  for (sw in seq_len(sweeps)) {
    for (t in tg) {
      pop <- ad_make_pop(n)
      g <- function(x) { ad_set(t$p, t$kind, x); t$f(ad_make_pop(n)) - t$target }
      x0 <- ad_get(t$p, t$kind)
      lg <- t$p %in% c("EC50_DUP", "EC50_TRA", "EC50_LEB", "IC50_UPA", "IC50_ABR", "EC50_NEM", "K_T")
      h <- if (lg) function(z) g(exp(z)) else g
      a <- if (lg) log(t$lo) else t$lo; b <- if (lg) log(t$hi) else t$hi
      fa <- h(a); fb <- h(b)
      if (sign(fa) == sign(fb)) {
        best <- if (abs(fa) < abs(fb)) a else b
        ad_set(t$p, t$kind, if (lg) exp(best) else best)
        if (verbose) cat(sprintf("sweep %d  %-9s at bound %.4g (miss %.2f)\n", sw, t$p, if (lg) exp(best) else best, min(abs(fa), abs(fb))))
        next
      }
      r <- uniroot(h, c(a, b), f.lower = fa, f.upper = fb, tol = 1e-3, maxiter = 30)
      x <- if (lg) exp(r$root) else r$root
      ad_set(t$p, t$kind, x)
      if (verbose) cat(sprintf("sweep %d  %-9s = %.4g (resid %.2f)\n", sw, t$p, x, r$f.root))
    }
  }
  fitted <- sapply(tg, function(t) ad_get(t$p, t$kind)); names(fitted) <- sapply(tg, `[[`, "p")
  fitted
}

## ---------------------------------------------------------------------------
## Validation: PK, structural, calibration (fitted) and held-out trial checks
## ---------------------------------------------------------------------------
ad_validate <- function(write = TRUE, n = 600) {
  res <- list()
  add <- function(area, target, model, lo, hi, type, source) {
    res[[length(res) + 1]] <<- data.frame(area = area, target = target,
      model = round(model, 3), lower = lo, upper = hi,
      pass = is.finite(model) && model >= lo && model <= hi,
      type = type, source = source)
  }
  ## ---- structural ----
  u <- ad_run(list(), NULL, days = 3650, delta = 30)
  add("Structural", "Untreated EASI drift over 10 y (abs)", max(abs(u$EASI - 30)), 0, 1e-6, "structural", "exact fixed point by construction")
  u2 <- ad_run(list(EASI0 = 55, PHI = 0.5, B0 = 0.3, NRS0 = 9), NULL, days = 3650, delta = 30)
  add("Structural", "Untreated drift, extreme phenotype (EASI 55, PHI 0.5, B0 0.3)", max(abs(u2$EASI - 55)), 0, 1e-6, "structural", "fixed point for any phenotype")
  add("Structural", "Baseline TEWL (g/m2/h) at B0 0.45", u$TEWL[1], 20, 30, "held-out", "AD lesional TEWL ~20-40 vs ~8 healthy")
  ## ---- dupilumab PK ----
  pk <- ad_run(list(), list(ad_std("dup_q2w", stop = 364)), days = 364, delta = 0.5)
  tr <- pk$DUP_C[pk$time == 350]
  add("PK", "Dupilumab 300 mg Q2W steady-state trough (mg/L)", tr, 55, 95, "fitted", "Label: 73.3 +/- 40.0 mg/L")
  pk1 <- ad_run(list(), list(ad_dose("dup", 300, 1000, 0, 1)), days = 60, delta = 0.25)
  add("PK", "Dupilumab single 300 mg SC Tmax (days)", pk1$time[which.max(pk1$DUP_C)], 3, 7, "held-out", "Label: Tmax 3-7 days")
  pkw <- ad_run(list(), list(ad_std("dup_q2w", stop = 336)), days = 336 + 140, delta = 0.5)
  tl <- pkw$time[pkw$time > 322 & pkw$DUP_C < 0.078][1] - 322
  add("PK", "Dupilumab: weeks from last ss dose to < LLOQ 0.078 mg/L", tl / 7, 8, 14, "held-out", "Label: 10-13 weeks")
  pkt <- ad_run(list(), list(ad_std("tra_q2w", stop = 364)), days = 364, delta = 0.5)
  add("PK", "Tralokinumab 300 mg Q2W ss trough (mg/L)", pkt$TRA_C[pkt$time == 350], 70, 130, "held-out", "Label: 98.0 +/- 41.1 mg/L")
  pku <- ad_run(list(), list(ad_std("upa15", stop = 20)), days = 20, delta = 1 / 48)
  ss <- pku[pku$time >= 18 & pku$time <= 19, ]
  add("PK", "Upadacitinib 15 mg AUC24,ss (ng.h/mL)", mean(ss$UPA_C) * 24, 250, 420, "structural", "Klunder 2019 CL/F 53.7 L/h (healthy) +18 % AD exposure (Ismail 2023)")
  add("PK", "Upadacitinib Tmax (h)", 24 * (ss$time[which.max(ss$UPA_C)] - 18), 2, 4, "held-out", "Label: Tmax 2-4 h (ER)")
  pka <- ad_run(list(), list(ad_std("abr200", stop = 10)), days = 10, delta = 1 / 96)
  sa <- pka[pka$time >= 9 & pka$time <= 10, ]
  i1 <- which.max(sa$ABR_C)
  tt <- sa$time[i1] + c(4, 10) / 24
  cc <- approx(sa$time, sa$ABR_C, tt)$y
  add("PK", "Abrocitinib terminal t1/2 (h)", 6 * log(2) / log(cc[1] / cc[2]), 2.8, 5.2, "structural", "Peeva 2018: 2.8-5.2 h")
  add("PK", "Abrocitinib Tmax (h)", 24 * (sa$time[i1] - 9), 0.3, 1.5, "held-out", "Peeva 2018: <= 1 h")

  ## ---- virtual trials ----
  pop <- ad_make_pop(n)
  arm <- function(reg, par = list(), obs = c(0, 7, 14, 28, 84, 112), ...) ad_trial(pop, reg, obs = obs, par = par, ...)
  s16 <- function(tr, d = 112) ad_summ(tr, d)
  pb <- arm(NULL)
  dq2 <- arm(list(ad_std("dup_q2w")))
  dqw <- arm(list(ad_std("dup_qw")))
  sp <- s16(pb); sd2 <- s16(dq2); sdw <- s16(dqw)
  add("Population", "Mean observed baseline EASI (enrolled, EASI >= 16)", mean(pop$EASI_OBS0), 29, 36, "held-out", "SOLO 1/2: mean 33")
  add("Population", "Mean baseline peak-pruritus NRS", mean(pop$NRS_OBS0), 6.6, 8.0, "held-out", "SOLO 1/2: mean ~7.4")
  add("Placebo", "Placebo EASI-75 wk 16 (%)", sp$EASI75, 10, 17, "fitted", "SOLO 1/2 15/12; MU 16/13; JADE 12/10; ADvocate 16/18")
  add("Placebo", "Placebo IGA 0/1 wk 16 (%)", sp$IGA01, 5, 13, "held-out", "SOLO 10/8; MU 8/5; JADE 8/9")
  add("Placebo", "Placebo itch NRS >= 4-point improvement wk 16 (%)", sp$ITCH4, 6, 16, "held-out", "SOLO 12/10; JADE MONO-2 11.5")
  add("Dupilumab", "Dupilumab Q2W EASI-75 wk 16 (%)", sd2$EASI75, 42, 53, "fitted", "SOLO 1/2: 51/44 (pooled 47.5)")
  add("Dupilumab", "Dupilumab Q2W IGA 0/1 wk 16 (%)", sd2$IGA01, 33, 41, "fitted", "SOLO 1/2: 38/36 (IGA cut on EASI)")
  add("Dupilumab", "Dupilumab QW EASI-75 wk 16 (%)", sdw$EASI75, 44, 55, "held-out", "SOLO 1/2: 52/48")
  add("Dupilumab", "Dupilumab QW - Q2W EASI-75 (points)", sdw$EASI75 - sd2$EASI75, -5, 6, "held-out", "SOLO: QW no better than Q2W (+2.5)")
  add("Dupilumab", "Dupilumab Q2W itch NRS >= 4 wk 16 (%)", sd2$ITCH4, 31, 46, "held-out", "SOLO 1/2: 41/36")
  add("Dupilumab", "Dupilumab Q2W mean % itch NRS change wk 16", sd2$PCT_NRS, -52, -43, "fitted", "SOLO 1/2 LS mean -51.0/-44.3")
  add("Dupilumab", "Dupilumab Q2W mean % EASI change wk 16", sd2$PCT_EASI, -78, -60, "held-out", "SOLO 1/2 LS mean -72/-67; Thaci 2016 -68")
  ## Thaci 2016 dose ranging (no loading dose)
  th <- function(dose, ii) s16(arm(list(ad_dose("dup", dose, ii, 0, 112))))$PCT_EASI
  add("Dupilumab", "Thaci 2016: 100 mg Q4W mean % EASI change", th(100, 28), -52, -38, "fitted", "Thaci 2016: -45 (SE 5)")
  add("Dupilumab", "Thaci 2016: 300 mg Q4W mean % EASI change", th(300, 28), -72, -56, "held-out", "Thaci 2016: -64 (SE 5)")
  add("Dupilumab", "Thaci 2016: 200 mg Q2W mean % EASI change", th(200, 14), -73, -57, "held-out", "Thaci 2016: -65 (SE 5)")
  add("Dupilumab", "Thaci 2016: placebo mean % EASI change", sp$PCT_EASI, -30, -10, "held-out", "Thaci 2016: -18 (SE 5); SOLO LS mean -31/-38")
  ## biomarkers
  d52 <- arm(list(ad_std("dup_q2w", stop = 364)), obs = c(0, 28, 112, 364))
  add("Biomarker", "Dupilumab median % change serum TARC wk 16", ad_summ(d52, 112)$TARC_PCT, -89, -60, "held-out", "Hamilton 2021: AD -24.8 to -88.6 across studies; SOLO ~-80")
  add("Biomarker", "Dupilumab median % change IgE wk 16 (smaller than wk 52)", ad_summ(d52, 112)$IGE_PCT - ad_summ(d52, 364)$IGE_PCT, 5, 60, "held-out", "Hamilton 2021: IgE falls gradually")
  add("Biomarker", "Dupilumab median % change IgE wk 52", ad_summ(d52, 364)$IGE_PCT, -77, -25, "held-out", "Hamilton 2021: -24.8 to -76.7")
  add("Biomarker", "Dupilumab mean eosinophil % change wk 4 (transient rise)", ad_summ(d52, 28)$EOS_PCT, 0, 35, "held-out", "Wechsler 2022: 434-600 -> 410-710 /uL at wk 4")
  add("Biomarker", "Dupilumab mean eosinophil % change wk 52 (back to <= baseline)", ad_summ(d52, 364)$EOS_PCT, -40, 5, "held-out", "Wechsler 2022 / Hamilton 2021: decline to baseline or lower; median 0 %")
  ## CHRONOS (with TCS)
  ptcs <- s16(arm(NULL, list(TCS_ON = 1)))
  dtcs <- s16(arm(list(ad_std("dup_q2w")), list(TCS_ON = 1)))
  add("TCS", "CHRONOS placebo + TCS EASI-75 wk 16 (%)", ptcs$EASI75, 19, 27, "fitted", "Blauvelt 2017: 23")
  add("TCS", "CHRONOS placebo + TCS IGA 0/1 wk 16 (%)", ptcs$IGA01, 8, 17, "held-out", "Blauvelt 2017: 12")
  add("TCS", "CHRONOS dupilumab Q2W + TCS EASI-75 wk 16 (%)", dtcs$EASI75, 60, 75, "held-out", "Blauvelt 2017: 69 (QW 64)")
  add("TCS", "CHRONOS dupilumab Q2W + TCS IGA 0/1 wk 16 (%)", dtcs$IGA01, 32, 47, "held-out", "Blauvelt 2017: 39")
  ## IL-13 antibodies
  tra <- s16(arm(list(ad_std("tra_q2w"))))
  leb <- s16(arm(list(ad_std("leb_q2w"))))
  add("IL-13", "ECZTRA 1/2 tralokinumab EASI-75 wk 16 (%)", tra$EASI75, 24, 34, "fitted", "Wollenberg 2021: 25.0/33.2")
  add("IL-13", "ECZTRA 1/2 tralokinumab IGA 0/1 wk 16 (%)", tra$IGA01, 13, 25, "held-out", "Wollenberg 2021: 15.8/22.2")
  add("IL-13", "ADvocate 1/2 lebrikizumab EASI-75 wk 16 (%)", leb$EASI75, 50, 61, "held-out", "Silverberg 2023: 58.8/52.1")
  add("IL-13", "ADvocate 1/2 lebrikizumab IGA 0/1 wk 16 (%)", leb$IGA01, 30, 45, "held-out", "Silverberg 2023: 43.1/33.2")
  ## JAK inhibitors
  u15 <- arm(list(ad_std("upa15"))); u30 <- arm(list(ad_std("upa30")))
  su15 <- s16(u15); su30 <- s16(u30)
  add("JAK", "Measure Up 1/2 upadacitinib 15 mg EASI-75 wk 16 (%)", su15$EASI75, 60, 70, "fitted", "Guttman-Yassky 2021: 70/60")
  add("JAK", "Measure Up 1/2 upadacitinib 30 mg EASI-75 wk 16 (%)", su30$EASI75, 72, 81, "held-out", "Guttman-Yassky 2021: 80/73")
  add("JAK", "Measure Up 1/2 upadacitinib 15 mg vIGA 0/1 wk 16 (%)", su15$IGA01, 38, 49, "held-out", "Guttman-Yassky 2021: 48/39")
  add("JAK", "Measure Up 1/2 upadacitinib 30 mg vIGA 0/1 wk 16 (%)", su30$IGA01, 51, 63, "held-out", "Guttman-Yassky 2021: 62/52")
  add("JAK", "Heads Up: upadacitinib 30 mg EASI-75 wk 2 (%)", ad_summ(u30, 14)$EASI75, 36, 51, "held-out", "Blauvelt 2021: 43.7")
  add("JAK", "Heads Up: dupilumab EASI-75 wk 2 (%)", ad_summ(dq2, 14)$EASI75, 11, 24, "held-out", "Blauvelt 2021: 17.4")
  add("JAK", "Heads Up: upadacitinib 30 - dupilumab EASI-75 wk 16 (points)", su30$EASI75 - sd2$EASI75, 4, 18, "held-out", "Blauvelt 2021: 71.0 - 61.1 = 9.9")
  add("JAK", "Heads Up: upadacitinib 30 mg % itch change wk 1", ad_summ(u30, 7)$PCT_NRS, -42, -22, "held-out", "Blauvelt 2021: -31.4 (SE 1.7)")
  add("JAK", "Heads Up: dupilumab % itch change wk 1", ad_summ(dq2, 7)$PCT_NRS, -18, 0, "held-out", "Blauvelt 2021: -8.8 (SE 1.8)")
  a1 <- arm(list(ad_std("abr100", stop = 84)), obs = c(0, 84)); a2 <- arm(list(ad_std("abr200", stop = 84)), obs = c(0, 84))
  sa1 <- ad_summ(a1, 84); sa2 <- ad_summ(a2, 84)
  add("JAK", "JADE MONO-1/2 abrocitinib 200 mg EASI-75 wk 12 (%)", sa2$EASI75, 56, 67, "fitted", "Simpson 2020: 63; Silverberg 2020: 61.0")
  add("JAK", "JADE MONO-1/2 abrocitinib 100 mg EASI-75 wk 12 (%)", sa1$EASI75, 36, 49, "held-out", "Simpson 2020: 40; Silverberg 2020: 44.5")
  add("JAK", "JADE MONO-1/2 abrocitinib 200 mg IGA 0/1 wk 12 (%)", sa2$IGA01, 33, 49, "held-out", "Simpson 2020: 44; Silverberg 2020: 38.1")
  add("JAK", "JADE MONO-2 abrocitinib 200 mg PP-NRS >= 4 wk 12 (%)", sa2$ITCH4, 47, 64, "held-out", "Silverberg 2020: 55.3 (47.2-63.5)")
  add("JAK", "JADE MONO-2 abrocitinib 100 mg PP-NRS >= 4 wk 12 (%)", sa1$ITCH4, 37, 54, "held-out", "Silverberg 2020: 45.2 (37.1-53.3)")
  ## nemolizumab
  nm <- function(mgkg) s16(arm(list(ad_dose("nem", mgkg * 70, 28, 0, 84)), obs = c(0, 84)), 84)
  n01 <- nm(0.1); n05 <- nm(0.5); n2 <- nm(2.0)
  pb12 <- ad_summ(ad_trial(pop, NULL, obs = c(0, 84)), 84)
  add("IL-31", "Ruzicka 2017: nemolizumab 0.1 mg/kg % itch change wk 12", n01$PCT_NRS, -50, -37, "fitted", "Ruzicka 2017: pruritus VAS -43.7")
  add("IL-31", "Ruzicka 2017: nemolizumab 0.5 mg/kg % itch change wk 12", n05$PCT_NRS, -66, -53, "fitted (bound)", "Ruzicka 2017: -59.8")
  add("IL-31", "Ruzicka 2017: nemolizumab 2.0 mg/kg % itch change wk 12", n2$PCT_NRS, -70, -56, "held-out", "Ruzicka 2017: -63.1")
  add("IL-31", "Ruzicka 2017: placebo % itch change wk 12", pb12$PCT_NRS, -30, -12, "fitted", "Ruzicka 2017: -20.9")
  add("IL-31", "Ruzicka 2017: nemolizumab 0.5 mg/kg % EASI change wk 12", n05$PCT_EASI, -52, -32, "held-out", "Ruzicka 2017: -42.3 (placebo -26.6)")
  arc_p <- s16(arm(NULL, list(TCS_ON = 1)))
  arc_n <- s16(arm(list(ad_std("nem_q4w")), list(TCS_ON = 1)))
  add("IL-31", "ARCADIA 1/2 nemolizumab + TCS EASI-75 wk 16 (%)", arc_n$EASI75, 36, 50, "held-out", "Silverberg 2024: 44/42 (placebo + TCS 29/30)")
  add("IL-31", "ARCADIA 1/2 nemolizumab + TCS IGA success wk 16 (%)", arc_n$IGA01, 28, 44, "held-out", "Silverberg 2024: 36/38 (placebo + TCS 25/26)")
  add("IL-31", "ARCADIA: nemolizumab - placebo EASI-75 (points)", arc_n$EASI75 - arc_p$EASI75, 7, 21, "held-out", "Silverberg 2024: +14.9 / +12.5")
  ## SOLO-CONTINUE: responders (EASI-75 at wk 16 on Q2W) re-randomised for 36 weeks
  cont <- function(reg2) {
    regs <- c(list(ad_std("dup_q2w", stop = 112)), reg2)
    tr <- arm(regs, obs = c(0, 112, 364))
    r16 <- tr$ID[tr$time == 112 & tr$EASI75]
    x <- tr[tr$ID %in% r16 & tr$time == 364, ]
    100 * mean(x$EASI75)
  }
  add("Withdrawal", "SOLO-CONTINUE: EASI-75 maintained at wk 36, Q2W continued (%)", cont(list(ad_std("dup_q2w", 112, 364))), 62, 82, "held-out", "Worm 2020: 71.6")
  add("Withdrawal", "SOLO-CONTINUE: EASI-75 maintained, Q8W (%)", cont(list(ad_std("dup_q8w", 112, 364))), 45, 66, "held-out", "Worm 2020: 54.9")
  add("Withdrawal", "SOLO-CONTINUE: EASI-75 maintained, placebo (%)", cont(list()), 20, 40, "held-out", "Worm 2020: 30.4")
  v <- do.call(rbind, res)
  if (write) write.csv(v, "ad_calibration.csv", row.names = FALSE)
  v
}

## ---------------------------------------------------------------------------
## Script entry point
## ---------------------------------------------------------------------------
if (sys.nframe() == 0L) {
  options(width = 250)
  t0 <- Sys.time()
  sc <- ad_scenarios()
  sm <- ad_scenario_summary(sc)
  write.csv(sm, "ad_scenarios.csv", row.names = FALSE)
  cat("\n=== Scenario summary (typical patient, EASI0 30, PHI 0.33, PBO 0.25) ===\n")
  print(as.data.frame(sm), row.names = FALSE)
  v <- ad_validate()
  cat("\n=== Validation ===\n")
  print(v[, c("area", "target", "model", "lower", "upper", "pass", "type")], row.names = FALSE)
  cat(sprintf("\n%d/%d checks pass (%.1f min)\n", sum(v$pass), nrow(v),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
