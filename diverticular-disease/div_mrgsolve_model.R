## =============================================================================
##  div_mrgsolve_model.R  ·  v2.0 (validated rebuild, 2026-12-17)
##  Diverticular Disease (게실병) — QSP model in mrgsolve
## =============================================================================
##
##  STRUCTURE — three clocks, one time unit (DAYS, every rate is 1/day)
##
##   (1) Ageing clock (decades)  COLX (wall elastosis / collagen cross-linking)
##       → DIV (diverticula count).  Diverticulosis is an age-driven structural
##       process; intraluminal pressure enters only weakly (aPRES), because the
##       Painter–Burkitt "low fibre → high pressure → diverticula" chain is NOT
##       supported by modern colonoscopy cohorts (Peery 2012, 2016).
##
##   (2) Luminal clock (days–weeks)  STOOL, PRES, COMM, SCFA, PATH, BARR, CHR,
##       VH.  Fibre raises stool mass and butyrogenic commensals → SCFA → barrier
##       at the diverticular neck; pathobionts expand in diverticular niches.
##       Low-grade mucosal inflammation (CHR, calprotectin-like) drives visceral
##       hypersensitivity (VH) and SUDD symptoms.  All luminal states have
##       closed-form steady states that are applied at t = 0 (SSINIT = 1).
##
##   (3) Episode clock (hours–days)  TB (peridiverticular tissue bacteria after
##       a micro-perforation), ABSC (walled-off abscess), NEU (tissue neutrophil
##       inflammation), IL6, CRP.  An episode is started by a bolus into TB
##       (the inoculum).  Its residue, SCAR (post-inflammatory neuro-muscular
##       damage), raises both later diverticulitis hazard and VH.
##
##   Diverticulitis risk is a HAZARD, integrated in CUMH:
##       h = H0 · DIV/(DIV+DH50) · PATH^aP · ((1-BARR)/(1-BREF))^aB
##             · (1 + gSCAR·SCAR) · exp(bAGE·(age-60)) · FRAIL
##   P(no episode by t) = exp(-CUMH).  Low-grade inflammation (CHR) is
##   deliberately NOT in h: mesalamine lowers CHR and symptoms but did not
##   prevent recurrence in PREVENT1/2 or Kruis 2017; the model reproduces that
##   null by construction, and says so (see README §Limitations).
##
##  DRUGS
##   Rifaximin      RIFG  luminal amount (mg); stool conc. = RIFG/(fCOL·STOOL)
##   Mesalamine     MESD (small-bowel transit) → MESL (colonic lumen, mg)
##                  → MESM (mucosal 5-ASA, ng/mg)
##   Ciprofloxacin  CIPD (gut) → CIPC (plasma, mg/L)
##   Metronidazole  METD (gut) → METC (plasma, mg/L)
##   Fibre          parameter FIBER (g/day total intake; supplement = add to it)
##   NSAID          parameter NSAID (0/1, regular use)
##
##  25 ODE states.  Calibration: div_calibration_checks.R (35 checks).
##  References: div_references.md  ·  Validation: div_validation_report.md
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

div_code <- '
$PROB Diverticular disease QSP v2.0 (time unit = day)

$PARAM @annotated
// ---- patient / covariates ----------------------------------------------
AGE0    : 60     : Age at t = 0 (years)
FIBER   : 15     : Total dietary fibre intake (g/day); Western ~15
NSAID   : 0      : Regular non-aspirin NSAID use (0/1)
SSINIT  : 1      : 1 = start luminal/structural states at their steady state for AGE0, FIBER
FRAIL   : 1      : Individual hazard frailty (VP, lognormal, mean-1 scale)
SUSD    : 1      : Individual diverticulum-formation susceptibility (VP, lognormal)
VHS     : 1      : Individual visceral-sensitivity gain (VP)
SCAR0   : 0      : Pre-existing post-inflammatory damage at t = 0 (prior episodes)

// ---- ageing clock: wall and diverticula ------------------------------------
kCX     : 6.849e-5 : Elastosis accrual (1/day) = 1/(40 y); COLX = (age-20)/40 in health
gCX     : 0.10   : Extra elastosis per unit CHR/CH0 above 1
kD      : 2.2e-4  : Diverticulum formation scale (1/day) [fit: Peery 2016 prevalence]
nCX     : 2.1    : Power of COLX in formation [fit: Peery 2016 age gradient]
aPRES   : 0.3    : Weak pressure dependence of formation [Peery 2012: fibre not protective]

// ---- luminal clock ---------------------------------------------------------
S0      : 80     : Fibre-independent stool mass (g/day)
sF      : 5.0    : Stool mass per g fibre (g/g) [Cummings]
kST     : 0.5    : Stool-mass adaptation rate (1/day)
P0      : 20     : Sigmoid segmental pressure at reference stool 155 g/day (mmHg)
kPR     : 2.0    : Pressure adaptation rate (1/day)
CMAX    : 1.6    : Max commensal (butyrogen) abundance, relative to Western = 1
F50C    : 15     : Fibre for half-max commensal capacity (g/day)
rC      : 0.05   : Commensal recovery rate (1/day; t1/2 ~2 wk) [Dethlefsen/Ponziani]
SC0     : 15     : Colonic butyrate at Western diet (mmol/kg)
kSC     : 1.0    : SCFA turnover (1/day)
rP      : 0.03   : Pathobiont relaxation rate in diverticular niches (1/day; t1/2 ~3 wk) [fit: Papi 1995 sustained effect]
aPC     : 0.4    : Competitive suppression exponent, commensal -> pathobiont
gDP     : 1.0    : Extra pathobiont niche capacity at saturating diverticula
D50P    : 10     : Diverticula for half-max niche effect
BMAX    : 0.95   : Max barrier integrity
SC50    : 1.5    : Butyrate for half-max barrier support (mmol/kg)
dNS     : 0.18   : Fractional barrier loss with regular NSAID [fit: Strate 2011 HR 1.72]
kB      : 0.2    : Barrier relaxation rate (1/day)
CH0     : 60     : Low-grade inflammation at reference (calprotectin-like, ug/g)
BREF    : 0.864   : Reference barrier (Western diet, no NSAID)
kCH     : 0.10   : Low-grade inflammation turnover (1/day)
gSCH    : 0.5    : Extra CHR per unit SCAR
VH0     : 10     : Visceral hypersensitivity at reference (% fall in pain threshold)
gVC     : 1.0    : Exponent of VH on relative low-grade inflammation
gVS     : 12     : VH per unit SCAR
kVH     : 0.03   : VH relaxation (1/day; t1/2 ~3 wk)
wVH     : 0.9    : Symptom-score weight of visceral hypersensitivity (pain)
wPA     : 0.7    : Symptom-score weight of pathobiont load (bloating)
wPR     : 0.75   : Symptom-score weight of segmental pressure (motor/cramping)

// ---- hazard ----------------------------------------------------------------
H0      : 0.0095 : Diverticulitis hazard at reference (1/year) for DIV -> inf [fit: Shahedi 2013]
DH50    : 5      : Diverticula for half-max hazard
aP      : 1.0    : Hazard exponent on pathobiont load
aB      : 0.7    : Hazard exponent on relative barrier defect
gSCAR   : 45      : Hazard multiplier per unit SCAR [fit: AVOD/DIABOLO 1-2 y recurrence]
bAGE    : -0.0274 : Age coefficient (per year) = ln(0.76)/10 [Shahedi 2013 input]

// ---- episode clock ---------------------------------------------------------
rG      : 1.6    : Net bacterial growth in peridiverticular tissue (1/day)
KTB     : 60     : Tissue carrying capacity (relative)
kRES    : 0.5    : Resident-macrophage clearance capacity (units/day)
KRES    : 0.2    : Load for half-saturation of resident clearance
kRESA   : 0.02   : Resident clearance of abscess remnants (units/day; removes sub-threshold residue)
kKN     : 0.6    : Neutrophil killing (1/day per NEU unit)
KSAT    : 8      : Bacterial load for half-saturation of killing
kAF     : 0.6    : Max rate of sequestration into abscess (1/day)
TBA     : 5      : Tissue load at half-max abscess formation
rA      : 0.8    : Abscess bacterial growth (1/day)
KABS    : 40     : Abscess capacity
A50     : 0.5    : Abscess mass for half-max self-sustaining growth (Allee threshold)
fNA     : 0.08   : Neutrophil killing efficiency inside abscess (fraction)
penA    : 0.25   : Antibiotic penetration into abscess (fraction)
kNR     : 4.0    : Max neutrophil recruitment (units/day)
N50     : 0.5    : Bacterial load for half-max recruitment
kND     : 0.15   : Tissue inflammation resolution (1/day)
IL60    : 2      : Baseline IL-6 (pg/mL)
aIL6    : 8      : IL-6 per NEU unit (pg/mL)
aIL6A   : 100      : Extra IL-6 per abscess unit (pg/mL; walled-off pus)
kIL6    : 8      : IL-6 turnover (1/day; t1/2 ~2 h)
CRP0    : 1.5    : Baseline CRP (mg/L)
aCRP    : 5.0     : Initial slope of CRP on IL-6 above baseline (mg/L per pg/mL)
CRPMAX  : 500    : Hepatic ceiling on CRP (mg/L; highest values in peritonitis/sepsis)
kCRP    : 0.875  : CRP elimination (1/day; t1/2 19 h) [Vigushin 1993]
kSIN    : 0.02   : SCAR accrual per NEU-day
SCMAX   : 3      : Ceiling on post-inflammatory damage
kSOUT   : 0.0019   : SCAR loss (1/day; t1/2 ~1 y) [fit: recurrence front-loading, Bharucha/Hall]

// ---- rifaximin -------------------------------------------------------------
kFE     : 1.0    : Faecal transit elimination (1/day) [Descombe 1994: >97% faecal]
fCOL    : 0.358    : Colonic content as fraction of daily stool mass [fit: Jiang 2000 7961 ug/g]
EC50RX  : 747     : Stool rifaximin for half-max effect (ug/g; MIC90 50 ug/mL [Jiang 2000], most drug bound/insoluble)
kRXP    : 0.12   : Max rifaximin kill on pathobionts (1/day)
kRXC    : 0.01   : Max rifaximin collateral effect on commensals (1/day; eubiotic)

// ---- mesalamine ------------------------------------------------------------
fMES    : 0.75   : Fraction of oral dose delivered to colon (delayed release)
kTR     : 4.0    : Small-bowel transit to colon (1/day; ~6 h)
kMEL    : 3.0    : Colonic 5-ASA loss by absorption/acetylation (1/day)
kMUP    : 0.0032   : Mucosal uptake (ng/mg per ug/g per day)
kMO     : 1.75   : Mucosal 5-ASA loss (1/day) [Pimpo 2010: 56 -> 9.7 ng/mg in 1 day]
EC50M   : 3      : Mucosal 5-ASA for half-max anti-inflammatory effect (ng/mg)
EMAXM   : 0.7    : Max inhibition of low-grade inflammation

// ---- systemic antibiotics --------------------------------------------------
kaCIP   : 30     : Cipro absorption (1/day)
FCIP    : 0.78   : Cipro bioavailability [Lettieri 1992]
VCIP    : 178    : Cipro Vss (L) [Lettieri 1992]
keCIP   : 3.87   : Cipro elimination (1/day; t1/2 4.3 h) [Lettieri 1992]
EC50CIP : 0.25   : Cipro tissue-kill EC50 (mg/L; Enterobacterales MIC range)
kaMET   : 30     : Metronidazole absorption (1/day)
FMET    : 1.0    : Metronidazole bioavailability [Lau 1992]
VMET    : 50     : Metronidazole V (L) [Lau 1992, 0.6-0.8 L/kg]
keMET   : 2.08   : Metronidazole elimination (1/day; t1/2 8 h) [Lau 1992]
EC50MET : 1.0    : Metronidazole anaerobe-kill EC50 (mg/L)
kABX    : 3.0    : Max systemic-antibiotic kill of tissue bacteria (1/day)
kABC    : 0.10   : Collateral kill of commensals by systemic antibiotics (1/day)

$CMT @annotated
COLX  : Wall elastosis / cross-linking index (0 at age 20, 1 at 60)
DIV   : Diverticula count (n)
STOOL : Stool mass (g/day)
PRES  : Sigmoid segmental pressure (mmHg)
COMM  : Butyrogenic commensal abundance (relative)
SCFA  : Colonic butyrate (mmol/kg)
PATH  : Pathobiont load in diverticular niches (relative)
BARR  : Mucosal barrier integrity at diverticular neck (0-1)
CHR   : Low-grade mucosal inflammation (calprotectin-like, ug/g)
VH    : Visceral hypersensitivity (% fall in pain threshold)
SCAR  : Post-inflammatory neuromuscular damage (relative)
CUMH  : Cumulative diverticulitis hazard (-)
TB    : Peridiverticular tissue bacteria (relative)
ABSC  : Abscess bacterial mass (relative)
NEU   : Tissue neutrophil inflammation (units)
IL6   : Plasma IL-6 (pg/mL)
CRP   : Plasma CRP (mg/L)
RIFG  : Rifaximin luminal amount (mg)
MESD  : Mesalamine in small-bowel transit (mg)
MESL  : Mesalamine colonic lumen (mg)
MESM  : Mucosal 5-ASA (ng/mg)
CIPD  : Ciprofloxacin gut depot (mg)
CIPC  : Ciprofloxacin plasma (mg/L)
METD  : Metronidazole gut depot (mg)
METC  : Metronidazole plasma (mg/L)

$MAIN
// closed-form steady state of the luminal clock (drug-free, SCAR = SCAR0)
double STss  = S0 + sF * FIBER;
double PRss  = P0 * sqrt(155.0 / STss);
double CMss  = CMAX * FIBER / (FIBER + F50C) / (CMAX * 15.0 / (15.0 + F50C));
double SCss  = SC0 * pow(FIBER / 15.0, 0.7) * CMss;
double CX0   = (AGE0 - 20.0) / 40.0;
if (CX0 < 0) CX0 = 0;
double DVss  = kD * 365.0 * SUSD * pow(PRss / P0, aPRES) * 40.0 / (nCX + 1.0) * pow(CX0, nCX + 1.0);
double PAss  = (1.0 + gDP * DVss / (DVss + D50P)) / (1.0 + 0.5 * gDP) * pow(1.0 / CMss, aPC);
double BAss  = BMAX * SCss / (SCss + SC50) * (1.0 - dNS * NSAID);
double CHss  = CH0 * (PAss * (1.0 - BAss) / (1.0 - BREF)) * (1.0 + gSCH * SCAR0);
double VHss  = VH0 * pow(CHss / CH0, gVC) + gVS * SCAR0;
if (VHss < 0) VHss = 0;

if (SSINIT > 0.5) {
  COLX_0 = CX0;  DIV_0 = DVss;  STOOL_0 = STss;  PRES_0 = PRss;  COMM_0 = CMss;
  SCFA_0 = SCss; PATH_0 = PAss; BARR_0 = BAss;   CHR_0 = CHss;   VH_0 = VHss;
  SCAR_0 = SCAR0; IL6_0 = IL60; CRP_0 = CRP0;
}

$ODE
double age = AGE0 + SOLVERTIME / 365.0;

// ---- drug exposure ----
double Crx  = (RIFG > 0 ? RIFG : 0) * 1000.0 / (fCOL * STOOL);          // ug/g stool
double Erx  = Crx / (Crx + EC50RX);
double Clum = (MESL > 0 ? MESL : 0) * 1000.0 / (fCOL * STOOL);          // ug/g
double Imes = EMAXM * MESM / (MESM + EC50M);
double Ecip = CIPC / (CIPC + EC50CIP);
double Emet = METC / (METC + EC50MET);
double Eabx = 1.0 - (1.0 - Ecip) * (1.0 - Emet);

// ---- ageing clock ----
double CHrel = CHR / CH0;
dxdt_COLX = kCX * (1.0 + gCX * (CHrel > 1.0 ? CHrel - 1.0 : 0.0));
double cx = (COLX > 0 ? COLX : 0);
dxdt_DIV  = kD * SUSD * pow(cx, nCX) * pow(PRES / P0, aPRES);

// ---- luminal clock ----
double Kc   = CMAX * FIBER / (FIBER + F50C) / (CMAX * 15.0 / (15.0 + F50C));
dxdt_STOOL = kST * (S0 + sF * FIBER - STOOL);
dxdt_PRES  = kPR * (P0 * sqrt(155.0 / STOOL) - PRES);
dxdt_COMM  = rC * (Kc - COMM) - (kRXC * Erx + kABC * Eabx) * COMM;
dxdt_SCFA  = kSC * (SC0 * pow(FIBER / 15.0, 0.7) * COMM - SCFA);
double Ptar = (1.0 + gDP * DIV / (DIV + D50P)) / (1.0 + 0.5 * gDP) * pow(1.0 / COMM, aPC);
dxdt_PATH  = rP * (Ptar - PATH) - (kRXP * Erx + kABC * Eabx) * PATH;
double Btar = BMAX * SCFA / (SCFA + SC50) * (1.0 - dNS * NSAID);
dxdt_BARR  = kB * (Btar - BARR);
double CHtar = CH0 * (PATH * (1.0 - BARR) / (1.0 - BREF)) * (1.0 + gSCH * SCAR) * (1.0 - Imes);
dxdt_CHR   = kCH * (CHtar - CHR);
double VHtar = VH0 * pow(CHR / CH0, gVC) + gVS * SCAR;
if (VHtar < 0) VHtar = 0;
dxdt_VH    = kVH * (VHtar - VH);

// ---- hazard ----
double bdef = (1.0 - BARR) / (1.0 - BREF);
double hz = H0 / 365.0 * DIV / (DIV + DH50) * pow(PATH > 0 ? PATH : 0, aP) * pow(bdef, aB)
            * (1.0 + gSCAR * SCAR) * exp(bAGE * (age - 60.0)) * FRAIL;
dxdt_CUMH = hz;

// ---- episode clock ----
double tb = (TB > 0 ? TB : 0);
double ab = (ABSC > 0 ? ABSC : 0);
double ne = (NEU > 0 ? NEU : 0);
double kill  = kKN * ne / (1.0 + tb / KSAT);
double form  = kAF * pow(tb, 4) / (pow(tb, 4) + pow(TBA, 4));
dxdt_TB   = rG * tb * (1.0 - tb / KTB) - kRES * tb / (tb + KRES) - kill * tb - kABX * Eabx * tb - form * tb;
dxdt_ABSC = form * tb + rA * ab * (1.0 - ab / KABS) * ab / (ab + A50) - fNA * kKN * ne / (1.0 + ab / KSAT) * ab
            - penA * kABX * Eabx * ab - kRESA * ab / (ab + KRES);
dxdt_NEU  = kNR * (tb + ab) / (tb + ab + N50) - kND * ne;
dxdt_IL6  = kIL6 * (IL60 + aIL6 * ne + aIL6A * ab - IL6);
double dIL6 = (IL6 > IL60 ? IL6 - IL60 : 0.0);
dxdt_CRP  = kCRP * (CRP0 + CRPMAX * dIL6 / (dIL6 + CRPMAX / aCRP) - CRP);
dxdt_SCAR = kSIN * ne * (1.0 - SCAR / SCMAX) - kSOUT * SCAR;

// ---- PK ----
dxdt_RIFG = -kFE * RIFG;
dxdt_MESD = -kTR * MESD;
dxdt_MESL = fMES * kTR * MESD - (kFE + kMEL) * MESL;
dxdt_MESM = kMUP * Clum - kMO * MESM;
dxdt_CIPD = -kaCIP * CIPD;
dxdt_CIPC = FCIP * kaCIP * CIPD / VCIP - keCIP * CIPC;
dxdt_METD = -kaMET * METD;
dxdt_METC = FMET * kaMET * METD / VMET - keMET * METC;

$TABLE
double AGE    = AGE0 + TIME / 365.0;
double PDIV   = 1.0 - exp(-CUMH);                 // P(>=1 diverticulitis episode since t0)
double CRXstool = (RIFG > 0 ? RIFG : 0) * 1000.0 / (fCOL * STOOL);
double MESinh = EMAXM * MESM / (MESM + EC50M);
// SUDD symptom score (0-10): visceral hypersensitivity plus bloating from pathobionts
double SYM    = VHS * (wVH * VH / VH0 + wPA * PATH + wPR * PRES / P0);
if (SYM > 10) SYM = 10;
// episode pain (0-10 VAS) and clinical labels
double PAIN   = 10.0 * NEU / (NEU + 3.0);
double COMPL  = (ABSC > 1.0 ? 1.0 : 0.0);         // abscess >1 unit = complicated
double MICRO  = COMM / (COMM + PATH);

$CAPTURE AGE PDIV CRXstool MESinh SYM PAIN COMPL MICRO
'

## -----------------------------------------------------------------------------
##  Build (cached in tempdir); every consumer calls div_model()
## -----------------------------------------------------------------------------
div_model <- local({
  m <- NULL
  function() {
    if (is.null(m)) m <<- mcode_cache("div_qsp_v2", div_code, quiet = TRUE)
    m
  }
})

## -----------------------------------------------------------------------------
##  Dosing helpers (all times in DAYS; doses in mg)
## -----------------------------------------------------------------------------
rifaximin_cyclic <- function(dose = 400, per_day = 2, days_on = 7, months = 12,
                             start = 0) {
  t <- unlist(lapply(seq_len(months) - 1, function(m)
    start + m * 30 + seq(0, days_on - 1/per_day, by = 1/per_day)))
  data.frame(time = t, amt = dose, cmt = "RIFG", evid = 1)
}
mesalamine_daily <- function(g_day = 1.6, days = 365, start = 0, days_on = NULL) {
  t <- start + seq(0, days - 1)
  if (!is.null(days_on)) t <- t[(t - start) %% 30 < days_on]
  data.frame(time = t, amt = g_day * 1000, cmt = "MESD", evid = 1)
}
cipro_metro <- function(start = 1.5, days = 7) {
  rbind(data.frame(time = start + seq(0, days - 0.5, by = 0.5), amt = 500, cmt = "CIPD", evid = 1),
        data.frame(time = start + seq(0, days - 1/3, by = 1/3), amt = 500, cmt = "METD", evid = 1))
}
episode <- function(inoc = 0.5, time = 0) {
  data.frame(time = time, amt = inoc, cmt = "TB", evid = 1)
}
as_events <- function(..., ID = 1) {
  d <- dplyr::bind_rows(...)
  if (!nrow(d)) return(NULL)
  d$ID <- ID
  d[order(d$time), c("ID", "time", "amt", "cmt", "evid")]
}

## -----------------------------------------------------------------------------
##  Virtual population
## -----------------------------------------------------------------------------
##  FRAIL: lognormal, omega 0.5, scaled to mean 1 (hazard heterogeneity, incl.
##         the ~40-50 % heritable component, Granlund 2012; Strate 2013)
##  SUSD : lognormal, omega 2.9 (fitted to the >=1 vs >10 diverticula split,
##         Peery 2016)
##  VHS  : lognormal, omega 0.45 (visceral sensitivity; Clemens 2004, Humes 2012)
##  Deterministic quadrature: quantiles of a standard normal (no MC noise).
make_vp <- function(n = 400, age = 60, seed = NULL, fiber = 15, nsaid = 0,
                    om_frail = getOption("div.om_frail", 0.5)) {
  z <- function(k) {
    if (is.null(seed)) qnorm((seq_len(n) - 0.5) / n)[k] else rnorm(n)
  }
  if (!is.null(seed)) set.seed(seed)
  idx <- seq_len(n)
  # independent orderings for the three random effects
  o1 <- idx; o2 <- ((idx * 7919) %% n) + 1; o3 <- ((idx * 104729) %% n) + 1
  zz <- qnorm((idx - 0.5) / n)
  data.frame(ID = idx, AGE0 = age, FIBER = fiber, NSAID = nsaid,
             FRAIL = exp(om_frail * zz[o1] - om_frail^2 / 2),
             SUSD  = exp(2.9 * zz[o2]),
             VHS   = exp(0.45 * zz[o3] - 0.45^2 / 2))
}

## Simulate a population; returns the mrgsim data frame
sim_vp <- function(idata, end = 365, delta = 1, events = NULL, param = list(),
                   obsonly = TRUE) {
  m <- div_model()
  if (length(param)) {
    m <- mrgsolve::param(m, param)
    idata <- idata[, c("ID", setdiff(names(idata), c("ID", names(param)))), drop = FALSE]
  }
  if (is.null(events)) {
    out <- mrgsim_i(m, idata = idata, end = end, delta = delta, obsonly = obsonly)
  } else {
    ev <- do.call(rbind, lapply(idata$ID, function(i) transform(events, ID = i)))
    ev <- merge(ev, idata, by = "ID")          # individual parameters ride on the data set
    out <- mrgsim_d(m, data = ev[order(ev$ID, ev$time), ], end = end, delta = delta,
                    obsonly = obsonly)
  }
  as.data.frame(out)
}

## Mean-hazard incidence (episodes per 1000 person-years) over a window
.at <- function(df, t) { tt <- unique(df$time); df[df$time == tt[which.min(abs(tt - t))], ] }
incidence_py <- function(df, t1, t2, weight = NULL) {
  a <- .at(df, t1); b <- .at(df, t2)
  w <- if (is.null(weight)) rep(1, nrow(a)) else weight
  dH <- b$CUMH - a$CUMH
  1000 * sum(w * dH) / sum(w) / ((b$time[1] - a$time[1]) / 365)
}
## Population probability of >=1 episode in (t1, t2], optional weights
p_event <- function(df, t1, t2, weight = NULL) {
  a <- .at(df, t1); b <- .at(df, t2)
  w <- if (is.null(weight)) rep(1, nrow(a)) else weight
  sum(w * (1 - exp(-(b$CUMH - a$CUMH)))) / sum(w)
}

## -----------------------------------------------------------------------------
##  Named scenarios (single typical patient unless noted) — used by the app
## -----------------------------------------------------------------------------
div_scenarios <- c(
  "S1  Natural history, Western diet (15 g/d)",
  "S2  High-fibre diet (30 g/d)",
  "S3  Regular NSAID use",
  "S4  Cyclic rifaximin 400 mg BID 7 d/month + fibre",
  "S5  Mesalamine 1.6 g/d continuous",
  "S6  Acute episode, observation (no antibiotics)",
  "S7  Acute episode, cipro + metro 7 d",
  "S8  Large inoculum (complicated), observation",
  "S9  Large inoculum (complicated), cipro + metro 7 d",
  "S10 Post-episode: fibre + cyclic rifaximin",
  "S11 Post-episode: mesalamine 1.6 g/d",
  "S12 Combination: fibre + rifaximin + mesalamine"
)

run_scenario <- function(s, age = 60, years = 1, inoc_small = 0.5, inoc_large = 2.5,
                         fiber = 15, nsaid = 0, delta = NULL) {
  end <- years * 365
  if (is.null(delta)) delta <- if (end <= 60) 0.05 else 1
  m <- param(div_model(), AGE0 = age, FIBER = fiber, NSAID = nsaid)
  k <- as.integer(sub("^S(\\d+).*", "\\1", s))
  ev <- NULL; p <- list()
  post <- k %in% c(10, 11)
  if (k == 2 || k == 10 || k == 12) p$FIBER <- 30
  if (k == 3) p$NSAID <- 1
  if (k %in% c(4, 10, 12)) ev <- rbind(ev, rifaximin_cyclic(months = ceiling(years * 12.2)))
  if (k %in% c(5, 11, 12)) ev <- rbind(ev, mesalamine_daily(days = end))
  if (k %in% 6:9) ev <- rbind(ev, episode(if (k %in% 8:9) inoc_large else inoc_small))
  if (k %in% c(7, 9)) ev <- rbind(ev, cipro_metro())
  if (post) p$SCAR0 <- 0.6   # SCAR 30 d after the S6 episode (computed: 0.61)
  if (length(p)) m <- param(m, p)
  out <- if (is.null(ev)) mrgsim(m, end = end, delta = delta)
         else mrgsim_d(m, data = as_events(ev), end = end, delta = delta, obsonly = TRUE)
  d <- as.data.frame(out); d$scenario <- s; d
}

## -----------------------------------------------------------------------------
##  Script mode: run every scenario and print a summary
## -----------------------------------------------------------------------------
if (sys.nframe() == 0L) {
  res <- bind_rows(lapply(div_scenarios, function(s)
    run_scenario(s, years = if (grepl("Acute|inoculum", s)) 0.25 else 1)))
  summ <- res %>% group_by(scenario) %>% summarise(
    days = max(time), CRP_peak = round(max(CRP), 1), PAIN_peak = round(max(PAIN), 1),
    ABSC_peak = round(max(ABSC), 2), PATH_end = round(last(PATH), 2),
    CHR_end = round(last(CHR), 1), VH_end = round(last(VH), 1), SYM_end = round(last(SYM), 2),
    P_episode = round(last(PDIV), 4), .groups = "drop")
  print(as.data.frame(summ), row.names = FALSE)
}
