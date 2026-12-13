## =============================================================================
## Benign Prostatic Hyperplasia (BPH) QSP model, v2.0 (mrgsolve)
## =============================================================================
## Rebuilt 2026-12-13 during the scheduled validation (see bph_validation_report.md).
## v1 did not compile; once patched it had no steady state (untreated prostate
## 40 -> 913 mL in 2 years) and finasteride did not lower serum DHT.
##
## Time unit: DAYS.  Drug amounts: mg.  Concentrations: ng/mL (= ug/L).
## Volumes: mL of prostate tissue.  Androgens: nmol/L (serum), nmol/kg (tissue).
##
## Structure (29 ODE states)
##   PK (12)        tamsulosin, doxazosin, finasteride (gut + central),
##                  dutasteride (gut + central + peripheral, parallel linear and
##                  saturable elimination; Gisleskog 1999), tadalafil (gut + central + effect site)
##   Enzymes (2)    SRD5A1 / SRD5A2 active fraction; zero-order resynthesis and
##                  irreversible, drug-driven inactivation (Gisleskog 1998)
##   Androgens (4)  serum T (with weak DHT feedback), serum DHT,
##                  intraprostatic DHT and T
##   AR (1)         nuclear AR signal, normalised (1 = untreated)
##   Tissue (3)     hyperplastic programme H, epithelium, stroma (mL)
##   PSA (1)
##   Outlet (2)     smooth-muscle tone (alpha1 / PDE5) and bladder remodelling
##   Placebo (2)    onset and waning of the placebo / regression response
##   Events (2)     cumulative hazards of AUR and BPH surgery
##
## Untreated baseline: a balanced exponential growth (1.6 %/y, Rhodes 1999).
## All state ratios are constant without drug; $MAIN starts each subject on
## that manifold, so the only untreated drift is the defined growth.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

bph_code <- '
$PROB BPH QSP v2.0 - days; 29 ODE states

$PARAM @annotated
// ---------------- patient ----------------
V0     : 45    : baseline total prostate volume (mL)
IPSS0  : 17    : baseline IPSS (points)
QMAX0  : 10.5  : baseline Qmax (mL/s)
PSA0   : 2.8   : baseline serum PSA (ng/mL)
PLAC   : 1     : 1 = trial context (placebo/regression response on), 0 = off
// ---------------- tamsulosin (MR 0.4 mg) ----------------
KA_TAM : 1.15  : absorption (1/d); flip-flop, apparent t1/2 ~14.5 h
F_TAM  : 1.0   : bioavailability (MR, Franco-Salinas 2010)
CL_TAM : 69.1  : clearance (L/d) = 2.88 L/h (label)
V_TAM  : 16    : volume (L) (label)
EC_TAM : 8.0   : total plasma conc. for half-maximal alpha1 effect (ng/mL) (fitted, Oelke 2012)
// ---------------- doxazosin (standard) ----------------
KA_DOX : 24    : absorption (1/d)
F_DOX  : 0.65  : bioavailability (label)
CL_DOX : 77    : clearance (L/d); t1/2 ~22 h with V 100 L (label)
V_DOX  : 100   : volume (L)
EC_DOX : 7.5   : (ng/mL) class-equivalent to terazosin 10 mg at 8 mg (assumed)
// ---------------- finasteride ----------------
KA_FIN : 48    : absorption (1/d); tmax 1-2 h
F_FIN  : 0.63  : bioavailability (Steiner 1996)
CL_FIN : 237.6 : clearance (L/d) = 165 mL/min
V_FIN  : 76    : volume (L); t1/2 5.3 h (Steiner 4.7-7.1 h)
// ---------------- dutasteride (apparent, Gisleskog 1999) ----------------
KA_DUT : 24    : absorption (1/d)
V1_DUT : 140   : central volume (L) (fitted to single-dose Cmax ~2.5 ng/mL)
V2_DUT : 371   : peripheral volume (L); V1+V2 = 511 L (Gisleskog 1999)
Q_DUT  : 720   : intercompartmental clearance (L/d); short distribution phase
CL_DUT : 9.0   : linear clearance (L/d) (fitted to Css ~40 ng/mL; Gisleskog 13.9 in young men)
CLM_DUT: 148.8 : maximal saturable clearance (L/d) = 6.2 L/h (Gisleskog 1999)
KM_DUT : 0.96  : Km of saturable pathway (ng/mL) (Gisleskog 1999)
// ---------------- tadalafil ----------------
KA_TAD : 36    : absorption (1/d); tmax ~2 h
CL_TAD : 59.5  : CL/F (L/d) = 2.48 L/h (Forgue 2006)
V_TAD  : 62.6  : Vz/F (L) (Forgue 2006); t1/2 17.5 h
// ---------------- 5alpha-reductase turnover and inactivation ----------------
KENZ   : 0.277 : enzyme resynthesis (1/d), t1/2 2.5 d (assumed; DHT recovers <14 d after finasteride)
KF2    : 0.40  : finasteride inactivation of SRD5A2 (1/d per ng/mL) (fitted, Clark 2004 -70.8 %)
KF1    : 0.002 : finasteride inactivation of SRD5A1 (1/d per ng/mL) (~200-fold weaker, assumed)
KD2    : 1.2   : dutasteride inactivation of SRD5A2 (1/d per ng/mL) (3 x finasteride, Gisleskog 1998)
KD1MX  : 9.0   : dutasteride max inactivation rate of SRD5A1 (1/d) (fitted, Clark 2004)
KD1C   : 450   : dutasteride conc. for half-max SRD5A1 inactivation (ng/mL) (fitted, Clark 2004)
F2S    : 0.80  : share of serum DHT made by SRD5A2 (Gisleskog 1998)
// ---------------- androgens ----------------
T0     : 15    : serum testosterone (nmol/L)
CASTF  : 1     : testicular testosterone output multiplier (0.05 = medical castration; cross-check of Peters 1987)
DHT0   : 1.5   : serum DHT (nmol/L)
KT     : 0.5   : testosterone set-point relaxation (1/d)
GAMT   : 0.06  : feedback exponent of serum DHT on T production (assumed)
KDHT   : 5     : serum DHT elimination (1/d)
DHTP0  : 10.3  : intraprostatic DHT (nmol/kg) (McConnell 1992, placebo)
TPR0   : 0.7   : intraprostatic T (nmol/kg) (McConnell 1992, placebo)
KP     : 4     : intraprostatic androgen turnover (1/d)
P1L    : 0.06  : local SRD5A1 share of intraprostatic DHT (fitted)
PSER   : 0.06  : serum-derived share of intraprostatic DHT (fitted)
KAPPA  : 9     : ratio of T reduction to T efflux in prostate (assumed; Wurzel 2007 T_PR < control DHT)
RHO    : 5     : AR potency of DHT relative to T (assumed)
KA_AR  : 0.30  : androgen signal giving half-maximal AR transduction (normalised; assumed)
KAR    : 1.0   : AR signal relaxation (1/d)
// ---------------- tissue ----------------
G      : 4.35e-5 : hyperplastic growth (1/d) = 1.6 %/y (Rhodes 1999)
NG     : 2     : exponent of AR signal on growth (assumed)
FE     : 0.38  : epithelial share of prostate volume (fitted, Marks 1997)
NE     : 4     : AR exponent of the androgen-dependent epithelium (assumed steep)
EF     : 0.35  : androgen-independent epithelial floor (fitted, Marks 1997 -55 %)
MS     : 0.15  : androgen-dependent share of stroma (fitted; Marks 1997: little change)
KE     : 0.0154: epithelial turnover (1/d), t1/2 45 d (assumed)
KS     : 0.00385: stromal turnover (1/d), t1/2 180 d (assumed)
KPSA   : 0.257 : PSA elimination (1/d), t1/2 2.7 d (Brandle 1999)
NP     : 0.40  : AR exponent of PSA transcription (fitted, Marks 1997 -48 %)
PSAE   : 0.60  : share of serum PSA from the androgen-dependent epithelium (assumed; rest outer gland)
// ---------------- outlet resistance, flow and symptoms ----------------
DYN    : 0.246  : smooth-muscle (alpha1) share of outlet resistance at 40 mL (fitted, VA 1996 Qmax)
BULK   : 0.154  : prostatic bulk share of outlet resistance at 40 mL (fitted, Gormley 1992 Qmax)
BETA   : 3     : exponent of prostate volume on bulk resistance (assumed; makes small glands respond little)
// the rest (1 - DYN - BULK) is non-prostatic outlet/bladder-neck resistance
LAMQ   : 0.5   : Qmax proportional to R^-0.5 (orifice flow)
KTONE  : 24    : tone relaxation (1/d); onset within hours (Lepor 1998)
ITAD_T : 0.10  : maximal tadalafil relaxation of outlet tone (assumed small; no Qmax effect)
WO     : 0.50  : obstructive (voiding) share of IPSS (assumed; 4 of 7 items are voiding items)
NU     : 0.5   : exponent of static obstruction on bladder remodelling (assumed)
IA_S   : 0.262  : alpha1 blockade effect on storage/afferent component (fitted, VA 1996)
KDET   : 0.00385: bladder remodelling (1/d), t1/2 180 d (assumed)
EMAX_TD: 0.305  : maximal tadalafil reduction of storage/afferent component (fitted, Roehrborn 2008)
EC_TAD : 38.9    : tadalafil conc. for half-max storage effect (ng/mL) (fitted, Roehrborn 2008)
HILL_TD: 2.17     : Hill coefficient of the tadalafil storage effect (fitted, Roehrborn 2008 plateau)
KTDE   : 0.109  : tadalafil effect-site equilibration (1/d) (fitted, Oelke 2012 week 1 vs week 12)
// ---------------- placebo / regression response ----------------
PMAX   : 2.33   : placebo IPSS improvement (points) (fitted, Roehrborn 2008 placebo)
QPMAX  : 0.8   : placebo Qmax gain (mL/s) (assumed, VA/Gormley/Lepor mid-range)
KPON   : 0.10  : placebo onset (1/d), t1/2 7 d
KPOFF  : 5.8e-5: placebo waning (1/d), t1/2 ~33 y, i.e. barely wanes (fitted, PLESS placebo 4 y)
// ---------------- events ----------------
HA     : 4.60e-5 : AUR hazard at 55 mL (1/d) (fitted, PLESS placebo 7 % / 4 y)
AEXP   : 1.2   : volume exponent of AUR hazard (fitted, Marberger 2000 strata)
CA     : 0.306   : AR-signal exponent of AUR hazard (fitted, PLESS RR 57 %)
DA     : 1.0   : outlet-resistance exponent of AUR hazard (assumed)
HS     : 6.93e-5 : BPH-surgery hazard at 55 mL (1/d) (fitted, PLESS placebo 10 % / 4 y)
BEXP   : 1.2   : volume exponent of surgery hazard (set = AEXP)
CS     : 0.693   : AR-signal exponent of surgery hazard (fitted, PLESS RR 55 %)

$CMT @annotated
TAM_G : tamsulosin gut (mg)
TAM_C : tamsulosin central (mg)
DOX_G : doxazosin gut (mg)
DOX_C : doxazosin central (mg)
FIN_G : finasteride gut (mg)
FIN_C : finasteride central (mg)
DUT_G : dutasteride gut (mg)
DUT_C : dutasteride central (mg)
DUT_P : dutasteride peripheral (mg)
TAD_G : tadalafil gut (mg)
TAD_C : tadalafil central (mg)
E1    : SRD5A1 active fraction
E2    : SRD5A2 active fraction
TS    : serum testosterone (nmol/L)
DHTS  : serum DHT (nmol/L)
DHTP  : intraprostatic DHT (nmol/kg)
TPR   : intraprostatic testosterone (nmol/kg)
ARS   : AR signal (normalised)
HYP   : hyperplastic programme (mL)
EPI   : epithelial volume (mL)
STR   : stromal volume (mL)
PSA   : serum PSA (ng/mL)
TONE  : outlet smooth-muscle tone (normalised)
DET   : bladder remodelling, storage component (normalised)
PLON  : placebo onset (0-1)
PLWN  : placebo waning (1-0)
TDE   : tadalafil effect-site concentration (ng/mL)
CHA   : cumulative AUR hazard
CHS   : cumulative surgery hazard

$MAIN
double FS = 1.0 - FE;
// balanced exponential growth without drug: EPI/H and STR/H constant
double eE = KE / (KE + G);
double eS = KS / (KS + G);
double H0 = V0 / (FE * eE + FS * eS);
double ARn0 = 1.0 / (1.0 + KA_AR);                 // baseline transduction
double STR40 = 40.0 * FS * eS / (FE * eE + FS * eS); // stroma of a 40 mL gland
double RB = (1.0 - DYN - BULK) + BULK * pow(V0 / 40.0, BETA) + DYN * (FS * eS * H0) / STR40;
E1_0 = 1; E2_0 = 1; TS_0 = T0; DHTS_0 = DHT0; DHTP_0 = DHTP0; TPR_0 = TPR0; ARS_0 = 1;
HYP_0 = H0; EPI_0 = FE * eE * H0; STR_0 = FS * eS * H0;
PSA_0 = PSA0; TONE_0 = 1; DET_0 = 1; PLON_0 = 0; PLWN_0 = 1; TDE_0 = 0; CHA_0 = 0; CHS_0 = 0;
double EPI_REF = FE * eE * H0;

$ODE
// ---------- PK ----------
dxdt_TAM_G = -KA_TAM * TAM_G;
dxdt_TAM_C =  F_TAM * KA_TAM * TAM_G - CL_TAM / V_TAM * TAM_C;
dxdt_DOX_G = -KA_DOX * DOX_G;
dxdt_DOX_C =  F_DOX * KA_DOX * DOX_G - CL_DOX / V_DOX * DOX_C;
dxdt_FIN_G = -KA_FIN * FIN_G;
dxdt_FIN_C =  F_FIN * KA_FIN * FIN_G - CL_FIN / V_FIN * FIN_C;
double CDUT = 1000.0 * DUT_C / V1_DUT;
double CLD  = CL_DUT + CLM_DUT * KM_DUT / (KM_DUT + CDUT);
dxdt_DUT_G = -KA_DUT * DUT_G;
dxdt_DUT_C =  KA_DUT * DUT_G - CLD / V1_DUT * DUT_C - Q_DUT / V1_DUT * DUT_C + Q_DUT / V2_DUT * DUT_P;
dxdt_DUT_P =  Q_DUT / V1_DUT * DUT_C - Q_DUT / V2_DUT * DUT_P;
dxdt_TAD_G = -KA_TAD * TAD_G;
dxdt_TAD_C =  KA_TAD * TAD_G - CL_TAD / V_TAD * TAD_C;

double CTAM = 1000.0 * TAM_C / V_TAM;
double CDOX = 1000.0 * DOX_C / V_DOX;
double CFIN = 1000.0 * FIN_C / V_FIN;
double CTAD = 1000.0 * TAD_C / V_TAD;

// ---------- 5alpha-reductase ----------
double kin2 = KF2 * CFIN + KD2 * CDUT;
double kin1 = KF1 * CFIN + KD1MX * CDUT / (KD1C + CDUT);
dxdt_E2 = KENZ * (1.0 - E2) - kin2 * E2;
dxdt_E1 = KENZ * (1.0 - E1) - kin1 * E1;

// ---------- androgens ----------
double dhtr = DHTS / DHT0; if (dhtr < 1e-4) dhtr = 1e-4;
dxdt_TS   = KT * (T0 * CASTF * pow(dhtr, -GAMT) - TS);
double Tr = TS / T0;
dxdt_DHTS = KDHT * (DHT0 * Tr * (F2S * E2 + (1.0 - F2S) * E1) - DHTS);
double ELOC = (1.0 - P1L) * E2 + P1L * E1;               // local prostatic 5AR activity
dxdt_DHTP = KP * (DHTP0 * ((1.0 - PSER) * Tr * ELOC + PSER * DHTS / DHT0) - DHTP);
dxdt_TPR  = KP * (TPR0 * Tr * (1.0 + KAPPA) / (1.0 + KAPPA * ELOC) - TPR);
double AND = (DHTP + TPR / RHO) / (DHTP0 + TPR0 / RHO);
double ARt = (AND / (AND + KA_AR)) / ARn0;
dxdt_ARS = KAR * (ARt - ARS);

// ---------- tissue ----------
double ARp = ARS; if (ARp < 1e-6) ARp = 1e-6;
dxdt_HYP = G * HYP * pow(ARp, NG);
dxdt_EPI = KE * (FE * HYP * (EF + (1.0 - EF) * pow(ARp, NE)) - EPI);
dxdt_STR = KS * (FS * HYP * (1.0 - MS + MS * ARp) - STR);
double VOL = EPI + STR;
dxdt_PSA = KPSA * (PSA0 * (PSAE * EPI / EPI_REF + 1.0 - PSAE) * pow(ARp, NP) - PSA);

// ---------- outlet tone, flow, bladder ----------
double oT = CTAM / EC_TAM + CDOX / EC_DOX;
double EALPHA = oT / (1.0 + oT);
dxdt_TDE = KTDE * (CTAD - TDE);
double TDEp = TDE; if (TDEp < 0) TDEp = 0;
double ETADS  = EMAX_TD * pow(TDEp, HILL_TD) / (pow(EC_TAD, HILL_TD) + pow(TDEp, HILL_TD));
double ETADT  = (ETADS / EMAX_TD) * ITAD_T;
dxdt_TONE = KTONE * ((1.0 - EALPHA) * (1.0 - ETADT) - TONE);
double R  = (1.0 - DYN - BULK) + BULK * pow(VOL / 40.0, BETA) + DYN * (STR / STR40) * TONE;
double Rn = R / RB;
// storage/afferent component: slow remodelling towards obstruction-static load
double Rstat = ((1.0 - DYN - BULK) + BULK * pow(VOL / 40.0, BETA) + DYN * (STR / STR40)) / RB;
dxdt_DET = KDET * (pow(Rstat, NU) - DET);
dxdt_PLON = PLAC * KPON * (1.0 - PLON);
dxdt_PLWN = -KPOFF * PLWN;

// ---------- events ----------
dxdt_CHA = HA * pow(VOL / 55.0, AEXP) * pow(ARp, CA) * pow(Rn, DA);
dxdt_CHS = HS * pow(VOL / 55.0, BEXP) * pow(ARp, CS);

$TABLE
// recompute derived quantities at the output time (ODE-block values are not guaranteed current)
CTAM = 1000.0 * TAM_C / V_TAM; CDOX = 1000.0 * DOX_C / V_DOX; CFIN = 1000.0 * FIN_C / V_FIN;
CDUT = 1000.0 * DUT_C / V1_DUT; CTAD = 1000.0 * TAD_C / V_TAD;
oT = CTAM / EC_TAM + CDOX / EC_DOX; EALPHA = oT / (1.0 + oT);
TDEp = TDE; if (TDEp < 0) TDEp = 0;
ETADS = EMAX_TD * pow(TDEp, HILL_TD) / (pow(EC_TAD, HILL_TD) + pow(TDEp, HILL_TD));
AND = (DHTP + TPR / RHO) / (DHTP0 + TPR0 / RHO);
VOL = EPI + STR;
R  = (1.0 - DYN - BULK) + BULK * pow(VOL / 40.0, BETA) + DYN * (STR / STR40) * TONE;
Rn = R / RB;
double PLA = PLON * PLWN;
double STORE = DET * (1.0 - ETADS) * (1.0 - IA_S * EALPHA);
double IPSS = IPSS0 * (WO * Rn + (1.0 - WO) * STORE) - PMAX * PLA;
if (IPSS < 0) IPSS = 0; if (IPSS > 35) IPSS = 35;
double QMAX = QMAX0 * pow(Rn, -LAMQ) + QPMAX * PLA;
double AUR = 1.0 - exp(-CHA);
double SURG = 1.0 - exp(-CHS);

$CAPTURE CTAM CDOX CFIN CDUT CTAD EALPHA ETADS AND VOL Rn IPSS QMAX PLA AUR SURG
'

bph_mod <- mcode("bph_qsp_v2", bph_code, quiet = TRUE)

## -----------------------------------------------------------------------------
## Dosing helpers
## -----------------------------------------------------------------------------
## regimen: named list, e.g. list(tam = 0.4, dut = 0.5, fin = 0, dox = 8, tad = 5)
## Doses in mg once daily from day 0 for `days` days.
bph_regimen <- function(reg, days) {
  cmt <- c(tam = "TAM_G", dox = "DOX_G", fin = "FIN_G", dut = "DUT_G", tad = "TAD_G")
  evs <- list()
  for (d in names(reg)) {
    if (!is.null(reg[[d]]) && reg[[d]] > 0)
      evs[[length(evs) + 1]] <- ev(amt = reg[[d]], cmt = cmt[[d]], ii = 1, addl = days - 1)
  }
  if (length(evs) == 0) return(NULL)
  Reduce(c, evs)
}

## Deterministic simulation of one typical patient.
bph_sim <- function(reg = list(), days = 730, delta = 1, param = list(), mod = bph_mod) {
  m <- if (length(param)) mrgsolve::param(mod, param) else mod
  e <- bph_regimen(reg, days)
  out <- if (is.null(e)) mrgsim_df(m, end = days, delta = delta)
         else mrgsim_df(m, events = e, end = days, delta = delta)
  out
}

## Virtual-population trial arm: prostate volume lognormal around the trial mean
## (CV 0.40, truncated to the trial inclusion range). Continuous endpoints are
## the arm mean; event endpoints are the mean cumulative incidence.
bph_vpop <- function(n = 300, vmean = 55, cv = 0.40, vmin = 25, vmax = 150, seed = 1) {
  set.seed(seed)
  s <- sqrt(log(1 + cv^2)); mu <- log(vmean) - s^2 / 2
  v <- numeric(0)
  while (length(v) < n) { x <- rlnorm(2 * n, mu, s); v <- c(v, x[x >= vmin & x <= vmax]) }
  v <- v[1:n]
  v * vmean / mean(v)           # keep the arm mean equal to the trial mean
}

bph_trial <- function(reg = list(), days = 365 * 4, vmean = 55, ipss0 = 17, qmax0 = 10.5,
                      psa0 = 2.8, n = 300, vmin = 25, vmax = 150, times = NULL,
                      param = list(), mod = bph_mod, seed = 1) {
  v <- bph_vpop(n, vmean, vmin = vmin, vmax = vmax, seed = seed)
  # PSA scales log-linearly with volume (Roehrborn 1999): PSA ~ V^1.3 around the mean
  idata <- data.frame(ID = seq_len(n), V0 = v, IPSS0 = ipss0, QMAX0 = qmax0,
                      PSA0 = psa0 * (v / vmean)^1.3 / mean((v / vmean)^1.3))
  m <- if (length(param)) mrgsolve::param(mod, param) else mod
  if (is.null(times)) times <- c(0, 7, 14, 28, 56, 84, 91, 182, 273, 365, 547, 730, 1095, 1460, 1642)
  times <- sort(unique(times[times <= days]))
  e <- bph_regimen(reg, days)
  out <- if (is.null(e)) mrgsim_df(m, idata = idata, tgrid = times, end = days, obsonly = TRUE)
         else mrgsim_df(m, idata = idata, events = e, tgrid = times, end = days, obsonly = TRUE)
  out %>% group_by(time) %>%
    summarise(IPSS = mean(IPSS), QMAX = mean(QMAX), VOL = mean(VOL),
              PSA = mean(PSA), DHTS = mean(DHTS), DHTP = mean(DHTP), AUR = mean(AUR),
              SURG = mean(SURG), AUR_SURG = mean(1 - exp(-(CHA + CHS))), .groups = "drop") %>%
    mutate(dIPSS = IPSS - IPSS[1], dQMAX = QMAX - QMAX[1], dVOLpct = 100 * (VOL / VOL[1] - 1),
           dPSApct = 100 * (PSA / PSA[1] - 1))
}

## -----------------------------------------------------------------------------
## Treatment scenarios (9)
## -----------------------------------------------------------------------------
bph_scenarios <- list(
  "Watchful waiting"                 = list(),
  "Tamsulosin 0.4 mg"                = list(tam = 0.4),
  "Doxazosin 8 mg"                   = list(dox = 8),
  "Finasteride 5 mg"                 = list(fin = 5),
  "Dutasteride 0.5 mg"               = list(dut = 0.5),
  "Tadalafil 5 mg"                   = list(tad = 5),
  "Dutasteride + tamsulosin"         = list(dut = 0.5, tam = 0.4),
  "Finasteride + doxazosin"          = list(fin = 5, dox = 8),
  "Tamsulosin + tadalafil"           = list(tam = 0.4, tad = 5)
)

bph_scenario_table <- function(days = 1460, vmean = 55, ipss0 = 16.5, qmax0 = 10.7, psa0 = 4.0, n = 100) {
  bind_rows(lapply(names(bph_scenarios), function(nm) {
    r <- bph_trial(bph_scenarios[[nm]], days = days, vmean = vmean, ipss0 = ipss0,
                   qmax0 = qmax0, psa0 = psa0, n = n, vmin = 30)
    r %>% filter(time %in% c(365, 730, days)) %>% mutate(scenario = nm)
  }))
}

if (sys.nframe() == 0L) {
  tab <- bph_scenario_table()
  print(tab %>% select(scenario, time, dIPSS, dQMAX, dVOLpct, dPSApct, AUR, SURG, AUR_SURG) %>%
          as.data.frame(), digits = 3)
}
