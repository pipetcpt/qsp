##  ============================================================================
##  Dry Eye Disease (DED, 건성안) — QSP / PK-PD model   ·   version 2.0
##  ============================================================================
##  v2.0 (2026-12-18) replaces v1.0, which did not parse in mrgsolve and, once
##  patched, had no steady state (untreated Schirmer 9 -> 0.2 mm, mucin -> 0,
##  OSDI 45 -> 100 within 90 days).  See ded_validation_report.md.
##
##  Time unit : HOURS throughout (topical drops wash out in minutes, Th17 cells,
##              goblet cells and the lacrimal gland turn over in weeks-months;
##              slow rate constants are written as ln2 / (half-life in days*24)).
##  Structure : 25 ODE states
##    PK  (12) CSA_T/CSA_C  cyclosporine tear film -> ocular-surface tissue (ug)
##             LIF_T/LIF_C  lifitegrast tear film -> tissue (ug)
##             LE_T/LE_C    loteprednol etabonate tear film -> tissue (ug)
##             PFHO         perfluorohexyloctane surface film (uL)
##             VAR_N/VAR_P  varenicline nasal mucosa (ug) -> plasma (ug)
##             DQS          diquafosol on conjunctival P2Y2 receptors (ug)
##             LUB          vehicle / artificial-tear fluid on the eye (uL)
##             NASV         mechanical nasal stimulation by any spray (vehicle)
##    PD  (13) OSM (tear osmolarity, mOsm/L), INN (innate cytokine tone),
##             DC (antigen-presenting-cell maturation), TH17 (conjunctival
##             effector T cells), MMP9 (tear MMP-9, ng/mL), GC (goblet-cell
##             density), BAR (corneal epithelial barrier), LG (lacrimal
##             secretory capacity), MG (functional meibomian glands = lipid
##             layer), NERVE (sub-basal nerve density), SENS (nociceptor
##             sensitisation), IOP (mmHg), PLAC (expectation response)
##  Tear film : Mishima/Gaffney-type water balance.  Inflow = lacrimal flow
##              (F0 1.03 uL/min x gland capacity x neural drive) + varenicline
##              reflex flow + diquafosol conjunctival flow + mixed vehicle;
##              outflow by evaporation (0.14 uL/min with a full lipid layer,
##              up to 2.5x with gland loss; Tomlinson 2009, Mathers 1993).
##              Osmolarity rises with the evaporation/inflow ratio and saturates
##              (meniscus buffering; Gaffney 2010), so severe ADDE stays < 360.
##  Steady state: the untreated patient is pre-equilibrated with ded_init()
##              (20-year drug-free run, all slow states <1e-9 drift); the
##              default initial values below are that state for the default
##              parameters (mixed MGD 0.40 + lacrimal deficit 0.28).
##  Scenarios : 12 named regimens in ded_scenarios() (sourced by the Shiny app
##              and by ded_calibration_checks.R).
##  Calibration: ded_calibration_checks.R compares every published anchor
##              (Tomlinson 2009, Lemp 2011, Chotikavanich 2009, Goldberg 2019,
##              OPUS-2/3, GOBI, MOJAVE, ONSET-2, Takamura 2012, Korenfeld 2021,
##              DREAM 2018) with the model; results in ded_calibration_results.csv.
##  Disclaimer: research / education only - not for clinical decisions.
##  ============================================================================

ded_code <- '
$PROB Dry eye disease QSP model v2.0 (hours)

$PARAM @annotated
// ---- patient phenotype ----------------------------------------------------
MGD_SEV  : 0.40 : meibomian gland dropout fraction (0 healthy, 1 total)
ADDE_SEV : 0.28 : intrinsic lacrimal secretory deficit (0 healthy, 1 none)
AUTO     : 0    : Sjogren autoimmune drive (0 none, 1 typical pSS) - raises the Th17 set-point
REFR     : 0    : prior LASIK (1) - fractional sub-basal nerve transection 40 pct
HUMID    : 1    : environmental evaporative load (1 office; 1.3 dry cabin)
IOP0     : 15   : baseline intraocular pressure (mmHg)
STEROID_RESP : 1 : steroid-response multiplier (1 typical, 6 high responder)
TRIAL    : 0    : 1 = enrolled in a masked trial (expectation response on symptoms)
// ---- tear-film water balance (Tomlinson 2009 meta-analysis) ---------------
F0       : 1.03 : normal lacrimal tear flow (uL/min)
E0       : 0.14 : evaporation with an intact lipid layer (uL/min)
KEVAP    : 1.5  : fractional rise in evaporation per unit lipid-layer loss
OSM_LAC  : 283  : osmolarity of secreted lacrimal fluid (mOsm/L)
GOSM     : 75.3 : max osmolarity rise from evaporation (mOsm/L; meniscus saturation)
R50_OSM  : 0.403 : evaporation/inflow ratio giving half of GOSM
OSM_H    : 302  : healthy reference osmolarity (Lemp 2011)
KOSM     : 4    : 1/h, tear osmolarity equilibration (~10 min)
TBUT_H   : 12   : healthy tear break-up time (s)
SCH_H    : 17   : healthy Schirmer I (mm/5 min)
// ---- inflammation network (normalised: healthy = 1) -----------------------
A_OSM    : 0.20 : innate activation per 10 mOsm/L above healthy
A_BU     : 0.6  : innate activation from tear-film break-up (desiccation)
A_TA     : 0.10 : innate amplification by effector T-cell activity
K_INN    : 0.029 : 1/h, innate cytokine turnover (t1/2 1 d)
A_DC     : 0.8  : APC maturation per unit innate activation
K_DC     : 0.0096 : 1/h, APC turnover (t1/2 3 d)
A_TH     : 0.6  : Th17 expansion per unit APC activation
AUTO_TH  : 1.6  : extra Th17 set-point per unit AUTO (Sjogren)
K_TH     : 0.0019 : 1/h, effector T-cell turnover (t1/2 15 d)
MMP0     : 8.4  : healthy tear MMP-9 (ng/mL; Chotikavanich 2009)
A_MI     : 5.5  : MMP-9 fold-rise per unit innate activation
A_MT     : 0.6  : MMP-9 fold-rise per unit T-cell activity
K_MMP    : 0.029 : 1/h, MMP-9 turnover (t1/2 1 d)
A_GC     : 0.3  : goblet-cell loss per unit T-cell activity (IFN-g/IL-17)
K_GC     : 0.0041 : 1/h, goblet-cell turnover (t1/2 7 d)
A_BM     : 0.10 : barrier damage per unit MMP-9 fold-rise
A_BO     : 0.08 : barrier damage per 10 mOsm/L
A_BF     : 0.5  : barrier damage from blink friction on an unstable film
K_BAR    : 0.0058 : 1/h, epithelial turnover (t1/2 5 d)
A_LG     : 1.3  : lacrimal capacity loss per unit primed Th17 excess
K_LG     : 0.00072 : 1/h, lacrimal gland remodelling (t1/2 40 d)
A_MG     : 0.05 : meibomian gland loss per unit innate activation
K_MG     : 0.00024 : 1/h, meibomian gland remodelling (t1/2 120 d)
A_N      : 0.10 : sub-basal nerve loss per unit innate activation
K_N      : 0.00032 : 1/h, nerve remodelling (t1/2 90 d)
A_S1     : 1.5  : sensitisation per unit nerve loss
A_S2     : 0.12 : sensitisation per unit innate activation
K_S      : 0.0019 : 1/h, sensitisation turnover (t1/2 15 d)
// ---- symptom read-outs ----------------------------------------------------
W_OSM    : 0.25 : symptom weight per 10 mOsm/L
W_BU     : 1.0  : symptom weight of film break-up
W_BAR    : 2.0  : symptom weight of epithelial damage
W_INN    : 0.25 : symptom weight of innate inflammatory mediators
W_TA     : 2.4  : symptom weight of effector T-cell activity (neuro-immune sensitisation)
D50_EDS  : 1.15 : drive giving eye-dryness VAS 50
D50_OSDI : 3.8  : drive giving OSDI 50
K_PL     : 0.0041 : 1/h, onset of expectation response (t1/2 7 d)
PL_EFF   : 0.25 : max fractional symptom relief from expectation
// ---- ocular-surface tissue and tear-film kinetics -------------------------
KT       : 30   : 1/h, drainage of an instilled drop (t1/2 1.4 min)
M_TIS    : 0.20 : g, cornea + bulbar conjunctiva mass
// cyclosporine (Restasis 0.05 pct, Cequa 0.09 pct; Tang-Liu 2005)
FA_CSA   : 0.004 : fraction of tear-film loss absorbed into tissue
FA_CEQ   : 1.0  : nanomicellar absorption multiplier (1.5 for Cequa)
KC_CSA   : 0.029 : 1/h, tissue elimination (t1/2 24 h)
EC50_CSA : 0.24 : ug/g, tissue level for immunomodulation (Tang-Liu 2005)
IMAX_CSA : 0.6  : max inhibition of Th17 priming/expansion (IL-2/calcineurin)
IA_CSA   : 0.10 : max inhibition of effector T-cell cytokine release
// lifitegrast 5 pct (LFA-1/ICAM-1)
FA_LIF   : 0.002 : fraction absorbed
KC_LIF   : 0.17 : 1/h, tissue elimination (t1/2 4 h)
EC50_LIF : 0.5  : ug/g
IMAX_LIF : 0.35 : max inhibition of LFA-1-dependent T-cell activity
IR_LIF   : 0.15 : max inhibition of T-cell recruitment
// loteprednol etabonate 0.25 pct (soft steroid)
FA_LE    : 0.01 : fraction absorbed
KC_LE    : 0.23 : 1/h, tissue hydrolysis (t1/2 3 h)
EC50_LE  : 0.4  : ug/g
IMAX_LE  : 0.45 : max inhibition of innate cytokine production
DIOP_LE  : 0.6  : mmHg IOP rise at full GR occupancy (typical responder)
K_IOP    : 0.0041 : 1/h, IOP response turnover (t1/2 7 d)
// perfluorohexyloctane (Miebo/NOV03)
K_PF     : 0.35 : 1/h, loss of the surface film (t1/2 2 h)
EC50_PF  : 1.5  : uL of film for half-maximal evaporation block
IMAX_PF  : 0.52 : max fractional evaporation reduction
PFLUB    : 0.5  : max friction relief by the SFA film
// varenicline nasal spray (Tyrvaya/OC-01; Nau 2021)
KA_VAR   : 1.5  : 1/h, nasal absorption / loss
F_VAR    : 0.6  : systemic bioavailability of the nasal dose
CL_VAR   : 10   : L/h, systemic clearance
V_VAR    : 200  : L, apparent volume
EC50_VAR : 15   : ug in nasal mucosa for half-maximal reflex
FREF_MAX : 0.25 : uL/min maximal trigeminal-parasympathetic reflex tear flow
FREF_VEH : 1.1  : uL/min max reflex tear flow from mechanical nasal stimulation (spray vehicle)
K_NV     : 4    : 1/h, decay of mechanical nasal stimulation (t1/2 10 min)
// diquafosol 3 pct (P2Y2)
KD_DQS   : 1.4  : 1/h, loss from receptor biophase (t1/2 30 min)
EC50_DQS : 100  : ug
FDQ_MAX  : 0.04 : uL/min max conjunctival water secretion
MDQ_MAX  : 0.2  : max fractional rise in mucin secretion
// vehicle / artificial tears
K_LUB    : 2    : 1/h, clearance of mixed drop fluid (t1/2 21 min; HA 0.1 pct 1.5)
FMIX     : 0.25 : fraction of drop volume that mixes with the tear film
OSM_VEH  : 205  : osmolarity of mixed vehicle fluid (hypotonic 0.6 pct saline)
LUB50    : 2    : uL for half-maximal friction relief
LUBMAX   : 0.8  : max friction relief while lubricant present

// Compartments (initial values in the INIT block):
// CSA_T cyclosporine in tear film (ug) | CSA_C cyclosporine in tissue (ug)
// LIF_T / LIF_C lifitegrast tear / tissue (ug) | LE_T / LE_C loteprednol (ug)
// PFHO perfluorohexyloctane film (uL) | VAR_N varenicline nasal (ug) | VAR_P plasma (ug)
// DQS diquafosol biophase (ug) | LUB mixed vehicle fluid (uL) | NASV nasal stimulation (1/spray)
// OSM tear osmolarity (mOsm/L) | INN innate tone | DC APC maturation | TH17 effector T cells
// MMP9 tear MMP-9 (ng/mL) | GC goblet cells | BAR barrier | LG lacrimal capacity
// MG meibomian glands | NERVE nerve density | SENS sensitisation | IOP (mmHg) | PLAC expectation

$INIT
CSA_T=0, CSA_C=0, LIF_T=0, LIF_C=0, LE_T=0, LE_C=0, PFHO=0, VAR_N=0, VAR_P=0,
DQS=0, LUB=0, NASV=0, OSM=323.5842, INN=1.7752, DC=1.6202, TH17=1.3721,
MMP9=46.0900, GC=0.8996, BAR=0.5329, LG=0.4853, MG=0.5776, NERVE=0.9281,
SENS=1.2009, IOP=15, PLAC=0

$GLOBAL
#define POS(x) ((x) > 0 ? (x) : 0)

$ODE
// ---------------- PK ----------------
double fa_csa = FA_CSA * FA_CEQ;
dxdt_CSA_T = -KT*CSA_T;
dxdt_CSA_C =  KT*fa_csa*CSA_T - KC_CSA*CSA_C;
dxdt_LIF_T = -KT*LIF_T;
dxdt_LIF_C =  KT*FA_LIF*LIF_T - KC_LIF*LIF_C;
dxdt_LE_T  = -KT*LE_T;
dxdt_LE_C  =  KT*FA_LE*LE_T - KC_LE*LE_C;
dxdt_PFHO  = -K_PF*PFHO;
dxdt_VAR_N = -KA_VAR*VAR_N;
dxdt_VAR_P =  F_VAR*KA_VAR*VAR_N - CL_VAR/V_VAR*VAR_P;
dxdt_DQS   = -KD_DQS*DQS;
dxdt_LUB   = -K_LUB*LUB;
dxdt_NASV  = -K_NV*NASV;

double C_CSA = CSA_C/M_TIS;
double C_LIF = LIF_C/M_TIS;
double C_LE = LE_C/M_TIS;
double O_CSA = C_CSA/(C_CSA+EC50_CSA);
double O_LIF = C_LIF/(C_LIF+EC50_LIF);
double O_LE  = C_LE /(C_LE +EC50_LE);
double O_PF  = PFHO/(PFHO+EC50_PF);
double O_VAR = VAR_N/(VAR_N+EC50_VAR);
double O_DQS = DQS/(DQS+EC50_DQS);
double O_LUB = LUB/(LUB+LUB50);

// ---------------- tear-film water balance ----------------
double ND    = 0.6 + 0.4*NERVE;                       // corneal-afferent neural drive
double F_LAC = F0*LG*ND + FREF_MAX*O_VAR + FREF_VEH*NASV/(NASV+1);  // uL/min
double F_DQ  = FDQ_MAX*O_DQS;
double F_MIX = FMIX*K_LUB*LUB/60.0;                   // uL/min mixed vehicle
double F_IN  = F_LAC + F_DQ + F_MIX;
double EVAP  = E0*HUMID*(1 + KEVAP*(1-MG))*(1 - IMAX_PF*O_PF);
double OSM_IN = (OSM_LAC*(F_LAC+F_DQ) + OSM_VEH*F_MIX)/F_IN;
double RATIO  = EVAP/F_IN;
double OSM_SS = OSM_IN + GOSM*RATIO/(RATIO + R50_OSM);
dxdt_OSM = KOSM*(OSM_SS - OSM);

double MUC  = GC*(1 + MDQ_MAX*O_DQS);
double FREL = F_IN/F0; if (FREL > 1.5) FREL = 1.5;
double TBUT = TBUT_H*pow(MG,0.45)*pow(MUC,0.5)*pow(FREL,0.3)*pow(BAR,0.3);
double S_OSM = POS(OSM - OSM_H)/10.0;
double S_BU  = POS(1 - TBUT/TBUT_H);
double FRIC  = S_BU*(1 - LUBMAX*O_LUB)*(1 - PFLUB*O_PF);

// ---------------- inflammation ----------------
double TA = TH17*(1 - IMAX_LIF*O_LIF)*(1 - IA_CSA*O_CSA);   // effector activity
double INN_T = (1 + A_OSM*S_OSM + A_BU*FRIC + A_TA*(TA-1))*(1 - IMAX_LE*O_LE);
if (INN_T < 0.2) INN_T = 0.2;
dxdt_INN = K_INN*(INN_T - INN);
double DC_T = (1 + A_DC*(INN-1))*(1 - 0.5*IMAX_LE*O_LE);
if (DC_T < 0.2) DC_T = 0.2;
dxdt_DC = K_DC*(DC_T - DC);
double TH_T = (1 + AUTO_TH*AUTO)*(1 + A_TH*(DC-1)*(1 - IR_LIF*O_LIF))*(1 - IMAX_CSA*O_CSA);
if (TH_T < 0.2) TH_T = 0.2;
dxdt_TH17 = K_TH*(TH_T - TH17);
double MMP_T = MMP0*(1 + A_MI*POS(INN-1) + A_MT*POS(TA-1));
dxdt_MMP9 = K_MMP*(MMP_T - MMP9);

// ---------------- tissue remodelling ----------------
dxdt_GC  = K_GC*(1.0/(1 + A_GC*POS(TA-1)) - GC);
double BAR_T = 1.0/(1 + A_BM*POS(MMP9/MMP0-1) + A_BO*S_OSM + A_BF*FRIC);
dxdt_BAR = K_BAR*(BAR_T - BAR);
// lacrimal infiltration follows the primed Th17 pool (lymph-node priming, CsA-sensitive),
// not LFA-1-dependent activity at the ocular surface
dxdt_LG  = K_LG*((1-ADDE_SEV)/(1 + A_LG*POS(TH17-1)) - LG);
dxdt_MG  = K_MG*((1-MGD_SEV)/(1 + A_MG*POS(INN-1)) - MG);
dxdt_NERVE = K_N*((1-0.4*REFR)/(1 + A_N*POS(INN-1)) - NERVE);
dxdt_SENS  = K_S*(1 + A_S1*POS(1-NERVE) + A_S2*POS(INN-1) - SENS);
dxdt_IOP   = K_IOP*(IOP0 + DIOP_LE*STEROID_RESP*O_LE - IOP);
dxdt_PLAC  = K_PL*(TRIAL - PLAC);

$TABLE
double fa_csa_t = FA_CSA*FA_CEQ;
double C_CSA_t = CSA_C/M_TIS;
double C_LIF_t = LIF_C/M_TIS;
double C_LE_t = LE_C/M_TIS;
double oVAR = VAR_N/(VAR_N+EC50_VAR);
double oDQS = DQS/(DQS+EC50_DQS);
double oPF = PFHO/(PFHO+EC50_PF);
double oLUB = LUB/(LUB+LUB50);
double fl  = F0*LG*(0.6+0.4*NERVE) + FREF_MAX*oVAR + FREF_VEH*NASV/(NASV+1);
double fin = fl + FDQ_MAX*oDQS + FMIX*K_LUB*LUB/60.0;
double ev  = E0*HUMID*(1 + KEVAP*(1-MG))*(1 - IMAX_PF*oPF);
double muc = GC*(1 + MDQ_MAX*oDQS);
double frel = fin/F0; if (frel > 1.5) frel = 1.5;
capture TBUT_s = TBUT_H*pow(MG,0.45)*pow(muc,0.5)*pow(frel,0.3)*pow(BAR,0.3);
capture Schirmer = SCH_H*pow(fl/F0,1.2)*(0.6+0.4*NERVE);
capture tCFS = 15*(1-BAR);
capture Flow = fin;
capture Evap = ev;
double sb  = POS(1 - TBUT_s/TBUT_H);
double ta  = TH17*(1 - IMAX_LIF*C_LIF_t/(C_LIF_t+EC50_LIF))*(1 - IA_CSA*C_CSA_t/(C_CSA_t+EC50_CSA));
double lub = 1 - (1 - LUBMAX*oLUB)*(1 - PFLUB*oPF);
double D   = SENS*(W_OSM*POS(OSM-OSM_H)/10.0 + W_BU*sb*(1-lub) + W_BAR*(1-BAR) + W_INN*POS(INN-1) + W_TA*POS(ta-1));
double rel = 1 - PL_EFF*PLAC;
capture Drive = D;
capture EDS  = 100*D/(D+D50_EDS)*rel;
capture OSDI = 100*D/(D+D50_OSDI)*rel;
capture Cp_VAR = VAR_P/V_VAR;   // ug/L = ng/mL
capture Ctis_CSA = C_CSA_t;
capture Ctis_LIF = C_LIF_t;
capture Ctis_LE  = C_LE_t;
capture Occ_CSA = C_CSA_t/(C_CSA_t+EC50_CSA);
capture Occ_LIF = C_LIF_t/(C_LIF_t+EC50_LIF);
capture Occ_LE  = C_LE_t/(C_LE_t+EC50_LE);
capture Occ_PF = oPF;
capture Occ_VAR = oVAR;
capture Occ_DQS = oDQS;
'

## ---------------------------------------------------------------------------
## R helpers
## ---------------------------------------------------------------------------
suppressPackageStartupMessages({ library(mrgsolve); library(dplyr) })

ded_load <- function() {
  mcode_cache("ded_v2", ded_code, quiet = TRUE, soloc = file.path(tempdir(), "ded_v2"))
}

DED_STATES_PD <- c("OSM","INN","DC","TH17","MMP9","GC","BAR","LG","MG","NERVE","SENS","IOP")

## Pre-equilibrate the drug-free patient: 20-year run, returns model with init().
ded_init <- function(mod, ...) {
  p <- list(...)
  m <- if (length(p)) param(mod, p) else mod
  m <- param(m, TRIAL = 0)
  s <- mrgsim(m, end = 24*365*20, delta = 24*365*20, recsort = 3) %>% as.data.frame()
  last <- s[nrow(s), ]
  init(m, as.list(last[DED_STATES_PD]))
}

## Dosing helpers (time in h).  start_d, dur_d in days.
.rep  <- function(cmt, amt, per_day, dur_d, start_d = 0)
  ev(cmt = cmt, amt = amt, ii = 24/per_day, addl = round(per_day*dur_d) - 1, time = 24*start_d)
.drop <- function(cmt, amt, per_day, dur_d, start_d = 0, vehicle_uL = 28)
  c(.rep(cmt, amt, per_day, dur_d, start_d), .rep("LUB", vehicle_uL, per_day, dur_d, start_d))

## Regimens (single eye-drop masses: 28 uL drop x concentration)
ded_regimen <- function(name, dur_d = 84) {
  switch(name,
    "none"        = NULL,
    "vehicle_bid" = .rep("LUB", 28, 2, dur_d),
    "saline_qid"  = .rep("LUB", 28, 4, dur_d),
    "csa05"       = .drop("CSA_T", 14,   2, dur_d),            # 0.05 pct
    "csa09"       = .drop("CSA_T", 25.2, 2, dur_d),            # 0.09 pct
    "lif"         = .drop("LIF_T", 1400, 2, dur_d),            # 5 pct
    "le"          = .drop("LE_T",  70,   4, min(dur_d, 14)),   # 0.25 pct x 2 wk
    "pfho"        = .rep("PFHO",  11,   4, dur_d),             # neat SFA, ~11 uL drop
    "var"         = c(.rep("VAR_N", 60, 2, dur_d), .rep("NASV", 1, 2, dur_d)),  # 0.03 mg/nostril
    "nasal_veh"   = .rep("NASV", 1, 2, dur_d),
    "dqs"         = .drop("DQS",   840,  6, dur_d),            # 3 pct
    "ha"          = .rep("LUB", 28, 6, dur_d),                 # HA 0.1 pct (with K_LUB 1.5)
    "le_csa"      = c(.drop("LE_T", 70, 4, 14), .drop("CSA_T", 14, 2, dur_d)),
    stop("unknown regimen ", name))
}

## Run one regimen on a pre-equilibrated model
ded_run <- function(mod, regimen, dur_d = 84, delta = 1, extra = list(), trial = 1) {
  m <- param(mod, c(list(TRIAL = trial), extra))   # extra may be empty
  e <- ded_regimen(regimen, dur_d)
  if (is.null(e)) out <- mrgsim(m, end = 24*dur_d, delta = delta)
  else            out <- mrgsim(m, events = e, end = 24*dur_d, delta = delta)
  as.data.frame(out)
}

## 12 named scenarios (default patient: mixed MGD + mild ADDE)
ded_scenarios <- function() list(
  "S1  Untreated natural history"                       = list(reg = "none",        par = list(), trial = 0),
  "S2  Vehicle BID (emulsion vehicle)"                  = list(reg = "vehicle_bid", par = list()),
  "S3  Cyclosporine 0.05% BID (Restasis)"               = list(reg = "csa05",       par = list()),
  "S4  Cyclosporine 0.09% BID (Cequa)"                  = list(reg = "csa09",       par = list(FA_CEQ = 1.5)),
  "S5  Lifitegrast 5% BID (Xiidra)"                     = list(reg = "lif",         par = list()),
  "S6  Loteprednol 0.25% QID x 2 wk (Eysuvis)"          = list(reg = "le",          par = list()),
  "S7  Hypotonic saline QID (GOBI control)"             = list(reg = "saline_qid",  par = list()),
  "S8  Perfluorohexyloctane QID (Miebo)"                = list(reg = "pfho",        par = list()),
  "S9  Varenicline nasal spray BID (Tyrvaya)"           = list(reg = "var",         par = list()),
  "S10 Diquafosol 3% 6x/day"                            = list(reg = "dqs",         par = list()),
  "S11 Hyaluronate 0.1% 6x/day"                         = list(reg = "ha",          par = list(K_LUB = 1.5, OSM_VEH = 290)),
  "S12 Loteprednol 2 wk induction + cyclosporine 0.05%" = list(reg = "le_csa",      par = list())
)

## Per-day trough/mean summaries (useful for daily plots)
ded_daily <- function(df) {
  tmax <- max(df$time)
  df %>% filter(time < tmax | tmax %% 24 != 0) %>%      # drop the lone sample that opens an unfinished day
    mutate(day = floor(time/24)) %>% group_by(day) %>%
    summarise(across(c(OSM, INN, TH17, MMP9, GC, BAR, LG, MG, NERVE, SENS, IOP,
                       TBUT_s, Schirmer, tCFS, EDS, OSDI, Flow, Evap), mean), .groups = "drop")
}

if (sys.nframe() == 0) {
  mod <- ded_init(ded_load())
  sc <- ded_scenarios()
  res <- lapply(names(sc), function(n) {
    m <- if (length(sc[[n]]$par)) param(mod, sc[[n]]$par) else mod
    d <- ded_run(m, sc[[n]]$reg, dur_d = 84, delta = 24,
                 trial = if (is.null(sc[[n]]$trial)) 1 else sc[[n]]$trial)
    d0 <- d[1, ]; d1 <- d[nrow(d), ]
    data.frame(scenario = n, OSM = d1$OSM, TBUT = d1$TBUT_s, Schirmer = d1$Schirmer,
               tCFS = d1$tCFS, MMP9 = d1$MMP9, EDS = d1$EDS, OSDI = d1$OSDI)
  })
  print(do.call(rbind, res), digits = 3)
}
