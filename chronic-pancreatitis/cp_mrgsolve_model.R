## ============================================================================
##  Chronic Pancreatitis (CP) QSP model — mrgsolve implementation, v2
##  v1: 2026-06-19 (Claude Code Routine) · v2 rebuild: 2026-12-15 (validation)
##
##  Time unit: DAYS throughout (PK rate constants are converted from /h).
##
##  Why a rebuild: v1 never compiled (mread_cache() given model code as a file
##  name; 9 compartments in $CAPTURE). Patched, it stalled by day 14 at the
##  default severity (stellate-cell activation reached its hard clamp at 1.0
##  in 10 days and the clamp chattered); fibrosis rose 5 -> 43 % in 10 days;
##  the healthy state (SEVERITY = 0) was not a fixed point; PERT only changed
##  a $TABLE variable; opioids "decayed" sensitisation. See
##  cp_validation_report.md.
##
##  Structure (27 ODEs)
##   PK (7)      tramadol gut / central, O-desmethyltramadol (M1),
##               pregabalin gut / central, antioxidant capacity (AOXC),
##               opioid tolerance (TOL)
##   Procedures  ENDO (endoscopic ductal patency, ESWL + stent),
##   (4)         SURG (surgical drainage patency), RESX (resection pulse),
##               GLAND (remaining gland fraction)
##   Disease     ROS, INJ (acinar necro-inflammation), CYT (TNF-a/IL-6),
##   (12)        TGFB, PSC (activated stellate fraction), COL (collagen
##               fraction), ACI (acinar mass), BETA (beta-cell mass),
##               CALC (calcification), OBS (ductal obstruction/hypertension),
##               NEU (pancreatic neuropathy), CS (central sensitisation)
##   Outcomes    GLU (fasting glucose), HBA1C, WT (body weight),
##   (4)         VITD (25-OH vitamin D)
##
##  Healthy pancreas (ALC = SMK = GEN = 0) is an exact fixed point of every
##  disease state. Disease is driven by aetiology (TIGAR-O style inputs:
##  alcohol, smoking, genetic/idiopathic) and self-sustained in part by
##  ductal obstruction; it burns out as acinar mass is lost.
##
##  Fitted parameters (one trial anchor each; everything else held out):
##    EFFP   in-vivo lipolytic efficiency of PERT   <- Whitcomb 2010 (AJG)
##    EPGB   pregabalin max. central effect          <- Olesen 2011 (Gastro)
##    PLAC   placebo response in pain trials         <- Olesen 2011 placebo arm
##    KREE   endoscopic patency loss                 <- Cahen 2007 endoscopy arm
##    KBL    beta-cell loss rate                     <- Malka 2000 (83 % DM at 25 y)
##  (fits in cp_vp.R; values below are the fitted values)
## ============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

cp_code <- '
$PROB Chronic pancreatitis QSP model v2 (days)

$PARAM @annotated
// ---------------- aetiology (TIGAR-O inputs) -------------------------------
ALC    : 1     : alcohol exposure (1 = ~5 drinks/day, 0 = none) (.)
SMK    : 1     : active smoking (1 = ~1 pack/day) (.)
GEN    : 0     : genetic / idiopathic drive (PRSS1/SPINK1/CFTR) (.)
TQALC  : 1e9   : day alcohol stops (d)
TQSMK  : 1e9   : day smoking stops (d)
DRV    : 1     : individual susceptibility multiplier on injury drive (.)
AOX0   : 1     : baseline antioxidant capacity (1 replete; ~0.6 deficient) (.)
// ---------------- oxidative stress / injury ---------------------------------
AALC   : 0.5   : ROS production by alcohol (.)
ASMK   : 0.15  : ROS production by smoking (.)
AINJ   : 0.3   : ROS production by injury (.)
KROS   : 1.0   : ROS turnover (1/d)
BALC   : 0.6   : injury drive by alcohol (.)
BSMK   : 0.1   : injury drive by smoking (.)
BGEN   : 0.6   : injury drive by genetic risk (.)
BOBS   : 0.6   : injury drive by ductal hypertension (.)
FIA    : 0.3   : fraction of inflammation independent of acinar mass (periductal) (.)
KINJ   : 0.07  : injury turnover (1/d; t1/2 ~10 d)
CINJ   : 1.0   : cytokine fold-rise per unit injury (.)
KCYT   : 0.5   : cytokine turnover (1/d)
// ---------------- stellate cells and fibrosis -------------------------------
TINJ   : 1.5   : TGF-b rise per unit injury (.)
TPSC   : 0.015 : TGF-b autocrine rise per fold PSC activation (.)
KTGF   : 0.3   : TGF-b turnover (1/d)
SALC   : 0.5   : direct PSC activation by ethanol (.)
P0     : 0.01  : activated PSC fraction, healthy (.)
KPD    : 0.0333: PSC deactivation/apoptosis (1/d; 30 d)
KCOL   : 0.00025: fractional collagen turnover, healthy (1/d; t1/2 ~7.6 y)
KMC    : 0.05  : collagen level at half-max MMP degradation (.)
C0     : 0.05  : collagen fraction, healthy (.)
// ---------------- parenchyma ------------------------------------------------
KREG   : 0.004 : acinar regeneration (1/d)
KLOSS  : 0.0012: acinar loss per unit injury (1/d)
AEXP   : 2     : exponent of fibrotic loss of acinar capacity (.)
KBR    : 0.0027: beta-cell regeneration (1/d)
KBL    : 0.0061: beta-cell loss at full islet fibrosis (1/d)  [fitted]
F50B   : 0.60  : normalised fibrosis giving half-max islet loss (.)
NB     : 4     : Hill coefficient, islet loss (.)
// ---------------- stones / duct ---------------------------------------------
KCA    : 0.0002: calcification rate per unit injury (1/d)
CSMK   : 1.5   : smoking amplification of calcification (.)
KCAD   : 0.00005: spontaneous stone clearance (1/d)
WCA    : 0.8   : duct obstruction per unit calcification (.)
WST    : 0.5   : duct obstruction per unit fibrosis (stricture) (.)
KOBS   : 0.15  : duct obstruction equilibration (1/d)
KSEC   : 0.2   : acinar mass giving half-max secretion pressure (.)
DENDO  : 0.75  : decompression by a patent endoscopic drainage (.)
DSURG  : 0.90  : decompression by a patent surgical drainage (.)
KREE   : 0.0126: loss of endoscopic patency (1/d)  [fitted]
KRES   : 0.0001: loss of surgical anastomosis patency (1/d)
KRX    : 5     : resection pulse rate (1/d)
RESB   : 1.3   : islet:acinar removal ratio for a distal resection (.)
// ---------------- pain ------------------------------------------------------
KNEU   : 0.0055: neuropathy turnover (1/d; ~6 mo)
NCYT   : 0.5   : neural remodelling per fold cytokine (.)
WO     : 1.5   : nociception from ductal hypertension (.)
WI     : 0.5   : nociception from parenchymal inflammation (.)
WN     : 1.0   : nociception from neuropathy (.)
KCS    : 0.0083: central sensitisation turnover (1/d; ~4 mo)
GCS    : 1.0   : central gain per unit sensitisation (.)
X50    : 3.0   : nociceptive drive for NRS 5 (.)
HP     : 1.5   : Hill coefficient, pain (.)
PLAC   : 0.24  : placebo response in a blinded pain trial (fraction)  [fitted]
PLACON : 0     : 1 inside a blinded trial arm (.)
// ---------------- tramadol / M1 (Grond 2004) --------------------------------
KAT    : 36    : tramadol absorption (1/d; 1.5/h)
FT     : 0.75  : tramadol bioavailability (.)
CLT    : 600   : tramadol clearance (L/d; 25 L/h)
VT     : 200   : tramadol volume (L)
FM1    : 0.35  : fraction of CL forming M1, lumps first-pass formation (CYP2D6) (.)
CLM    : 450   : M1 clearance (L/d; 18.7 L/h)
VM     : 200   : M1 volume (L)
EOPI   : 0.45  : max. analgesic effect of tramadol + M1 (.)
ECT    : 0.30  : tramadol potency (mg/L; MEAC ~0.29)
ECM    : 0.04  : M1 potency (mg/L; MEAC ~0.04)
KTOL   : 0.033 : tolerance development (1/d)
FTOL   : 0.5   : max. loss of opioid effect through tolerance (.)
// ---------------- pregabalin (Bockbrader 2010) ------------------------------
KAP    : 48    : pregabalin absorption (1/d; 2/h)
FP     : 0.9   : pregabalin bioavailability (.)
CLP    : 106   : pregabalin clearance (L/d; 4.4 L/h, = CLcr)
VP     : 35    : pregabalin volume (L)
EPGB   : 0.733 : max. inhibition of central gain (.)  [fitted]
ECP    : 2.0   : pregabalin EC50 (mg/L)
// ---------------- antioxidants (selenium, vit C/E, methionine) --------------
AOXON  : 0     : antioxidant supplement on (.)
TAOX0  : 0     : supplement start (d)
TAOX1  : 1e9   : supplement stop (d)
AOXMX  : 1.1   : antioxidant capacity on full supplementation (.)
EAOX   : 0.9   : fraction of the gap to AOXMX closed (.)
KAOX   : 0.05  : antioxidant repletion (1/d)
// ---------------- PERT -------------------------------------------------------
PERTU  : 0     : lipase units per main meal (Ph.Eur.) (U)
TPERT  : 0     : PERT start (d)
EFFP   : 0.0986: in-vivo lipolytic efficiency of PERT (.)  [fitted]
PPI    : 0     : acid suppression with PERT (0/1) (.)
LIPN   : 3e5   : normal postprandial lipase output per meal (U)
FOBS   : 0.3   : outflow loss per unit duct obstruction (.)
CFAMN  : 0.40  : CFA with no lipase (.)
CFAMX  : 0.96  : CFA ceiling (.)
L50    : 0.023 : lipase fraction for half-max CFA (DiMagno 1973) (.)
HC     : 2     : Hill coefficient, CFA (.)
// ---------------- metabolic / nutrition --------------------------------------
GN     : 5.0   : normal fasting glucose (mmol/L)
GK     : 1.333 : glucose rise per (1/beta - 1) (mmol/L)
KGLU   : 1     : glucose equilibration (1/d)
KA1C   : 0.0286: HbA1c turnover (1/d; ~35 d)
INS    : 0     : basal insulin (U/kg/d)
TINS   : 0     : insulin start (d)
KINS   : 0.8   : beta-cell equivalents per U/kg/d of insulin (.)
WT0    : 70    : body weight, healthy (kg)
FATIN  : 100   : dietary fat (g/d)
KWT    : 0.0083: weight equilibration (1/d; Hall)
VD0    : 30    : 25-OH vitamin D, healthy (ng/mL)
KVD    : 0.03  : vitamin D turnover (1/d)
// ---------------- hypothetical antifibrotic (no human CP evidence) -----------
EAF    : 0     : inhibition of PSC activation (.)
TAF    : 0     : antifibrotic start (d)
// ---------------- bookkeeping ----------------------------------------------
HEALTHY0 : 1   : 1 = start from the healthy fixed point (.)

$INIT @annotated
TGUT  : 0    : tramadol gut (mg)
TCEN  : 0    : tramadol central (mg)
M1C   : 0    : O-desmethyltramadol central (mg)
PGUT  : 0    : pregabalin gut (mg)
PCEN  : 0    : pregabalin central (mg)
AOXC  : 1    : antioxidant capacity (.)
TOL   : 0    : opioid tolerance (0-1)
ENDO  : 0    : endoscopic drainage patency (dose 1 = new stent/ESWL)
SURG  : 0    : surgical drainage patency (dose 1 = operation)
RESX  : 0    : resection pulse (dose -log(1-fraction))
GLAND : 1    : remaining gland fraction (.)
ROS   : 1    : oxidative stress (healthy 1)
INJ   : 0    : acinar necro-inflammation (healthy 0)
CYT   : 1    : TNF-a/IL-6 index (healthy 1)
TGFB  : 1    : TGF-b index (healthy 1)
PSC   : 0.01 : activated stellate-cell fraction
COL   : 0.05 : collagen fraction of parenchyma
ACI   : 1    : acinar mass (fraction of normal)
BETA  : 1    : beta-cell mass (fraction of normal)
CALC  : 0    : calcification index (0-1)
OBS   : 0    : ductal obstruction / hypertension (0-1)
NEU   : 0    : pancreatic neuropathy (healthy 0)
CS    : 0    : central sensitisation (healthy 0)
GLU   : 5    : fasting glucose (mmol/L)
HBA1C : 4.73 : HbA1c (%)
WT    : 70   : body weight (kg)
VITD  : 30   : 25-OH vitamin D (ng/mL)

$MAIN
// HEALTHY0 = 1: start from the healthy fixed point for the current parameters.
// HEALTHY0 = 0: use the supplied initial state (init()), e.g. presenting_state().
if (HEALTHY0 > 0) {
AOXC_0  = AOX0;
GLAND_0 = 1;
ROS_0   = 1.0 / AOX0;
CYT_0   = 1;
TGFB_0  = 1;
PSC_0   = P0;
COL_0   = C0;
ACI_0   = 1;
BETA_0  = 1;
GLU_0   = GN;
HBA1C_0 = (GN * 18.0 * 1.1 + 46.7) / 28.7;
WT_0    = WT0;
VITD_0  = VD0;
}

$ODE
double t = SOLVERTIME;
double alc = (t < TQALC) ? ALC : 0.0;
double smk = (t < TQSMK) ? SMK : 0.0;

// ---- PK (mg, L, d) ----
double CT  = TCEN / VT;               // tramadol mg/L
double CM  = M1C / VM;                // M1 mg/L
double CP  = PCEN / VP;               // pregabalin mg/L
dxdt_TGUT = -KAT * TGUT;
dxdt_TCEN =  FT * KAT * TGUT - CLT * CT;
dxdt_M1C  =  FM1 * CLT * CT - CLM * CM;
dxdt_PGUT = -KAP * PGUT;
dxdt_PCEN =  FP * KAP * PGUT - CLP * CP;

double U    = CT / ECT + CM / ECM;
double EOR  = EOPI * U / (1.0 + U);               // raw opioid effect
dxdt_TOL    = KTOL * (EOR / EOPI - TOL);
double EOP  = EOR * (1.0 - FTOL * TOL);
double EPG  = EPGB * CP / (ECP + CP);

double aoxon = (AOXON > 0 && t >= TAOX0 && t < TAOX1) ? 1.0 : 0.0;
double aoxt  = AOX0 + aoxon * EAOX * fmax(AOXMX - AOX0, 0.0);
dxdt_AOXC = KAOX * (aoxt - AOXC);

// ---- procedures ----
double pe = fmin(ENDO, 1.0);
double ps = fmin(SURG, 1.0);
double DEC = 1.0 - (1.0 - DENDO * pe) * (1.0 - DSURG * ps);
dxdt_ENDO  = -KREE * ENDO;
dxdt_SURG  = -KRES * SURG;
dxdt_RESX  = -KRX * RESX;
double rx  = KRX * RESX;                          // fractional removal rate
dxdt_GLAND = -rx * GLAND;

// ---- disease ----
double FN   = fmax(COL - C0, 0.0) / (1.0 - C0);  // normalised fibrosis
// intraductal pressure needs both obstruction and ongoing secretion:
// a burnt-out gland no longer generates ductal hypertension
double SEC  = ACI * (1.0 + KSEC) / (ACI + KSEC);
double DP   = OBS * SEC;
double drv  = DRV * (BALC * alc + BSMK * smk + BGEN * GEN) + BOBS * DP;
dxdt_ROS = KROS * ((1.0 + AALC * alc + ASMK * smk + AINJ * INJ) / AOXC - ROS);
double rosx = ROS;                                 // oxidant load (healthy 1/AOX0)
dxdt_INJ = KINJ * (drv * (FIA + (1.0 - FIA) * ACI) * rosx - INJ);
dxdt_CYT = KCYT * (1.0 + CINJ * INJ - CYT);
dxdt_TGFB = KTGF * (1.0 + TINJ * INJ + TPSC * (PSC / P0 - 1.0) - TGFB);
double eaf  = (t >= TAF) ? EAF : 0.0;
double S    = TGFB * TGFB * CYT * (1.0 + SALC * alc) / (1.0) * (1.0 - eaf);
double KPA  = KPD * P0 / (1.0 - P0);               // healthy fixed point
dxdt_PSC = KPA * S * (1.0 - PSC) - KPD * PSC;
// deposition by activated PSC; saturable (MMP-limited) degradation, so
// established fibrosis regresses only slowly (healthy fixed point exact)
double KDEP = KCOL * C0 / (P0 * (1.0 - C0));
double VDEG = KCOL * (KMC + C0);
dxdt_COL = KDEP * PSC * (1.0 - COL) - VDEG * COL / (KMC + COL);
double AMX  = GLAND * pow(1.0 - FN, AEXP);
dxdt_ACI  = KREG * ACI * (AMX - ACI) - KLOSS * INJ * ACI - rx * ACI;
double HB   = pow(FN, NB) / (pow(F50B, NB) + pow(FN, NB));
dxdt_BETA = KBR * BETA * (GLAND - BETA) - KBL * HB * BETA - RESB * rx * BETA;
dxdt_CALC = KCA * INJ * (1.0 + CSMK * smk) * (1.0 - CALC) - KCAD * CALC;
double OT   = fmin(1.0, WCA * CALC + WST * FN);
dxdt_OBS  = KOBS * (OT * (1.0 - DEC) - OBS);
dxdt_NEU  = KNEU * (NCYT * (CYT - 1.0) - NEU);
double NOC  = WO * DP + WI * INJ + WN * NEU;
dxdt_CS   = KCS * (NOC - CS);

// ---- metabolic / nutrition ----
double ins  = (t >= TINS) ? INS : 0.0;
double BE   = fmax(BETA + KINS * ins, 0.08);
double GT   = GN + GK * (1.0 / BE - 1.0);
dxdt_GLU  = KGLU * (GT - GLU);
dxdt_HBA1C = KA1C * ((GLU * 18.0 * 1.1 + 46.7) / 28.7 - HBA1C);
double pert = (t >= TPERT) ? PERTU : 0.0;
double LEND = ACI * (1.0 - FOBS * OBS);
double LPRT = pert * EFFP * (1.0 + 0.5 * PPI) / LIPN;
double LL   = LEND + LPRT;
double CFAo = CFAMN + (CFAMX - CFAMN) * pow(LL, HC) / (pow(L50, HC) + pow(LL, HC));
double CFAh = CFAMN + (CFAMX - CFAMN) / (pow(L50, HC) + 1.0);
dxdt_WT   = KWT * (WT0 - (CFAh - CFAo) * FATIN * 9.3 / 22.0 - WT);
dxdt_VITD = KVD * (VD0 * (0.4 + 0.6 * fmin(1.0, CFAo / CFAh)) - VITD);

$TABLE
double FNt   = fmax(COL - C0, 0.0) / (1.0 - C0);
double DPt   = OBS * ACI * (1.0 + KSEC) / (ACI + KSEC);
double NOCt  = WO * DPt + WI * INJ + WN * NEU;
double CTt   = TCEN / VT;
double CMt   = M1C / VM;
double CPt   = PCEN / VP;
double Ut    = CTt / ECT + CMt / ECM;
double EOPt  = EOPI * Ut / (1.0 + Ut) * (1.0 - FTOL * TOL);
double EPGt  = EPGB * CPt / (ECP + CPt);
double X     = NOCt * (1.0 + GCS * CS * (1.0 - EPGt));
double NRS0  = 10.0 * pow(X, HP) / (pow(X50, HP) + pow(X, HP));
double NRS   = NRS0 * (1.0 - EOPt) * (1.0 - PLAC * PLACON);
double pertt = (TIME >= TPERT) ? PERTU : 0.0;
double LENDt = ACI * (1.0 - FOBS * OBS);
double LIP   = LENDt + pertt * EFFP * (1.0 + 0.5 * PPI) / LIPN;
double CFA   = 100.0 * (CFAMN + (CFAMX - CFAMN) * pow(LIP, HC) / (pow(L50, HC) + pow(LIP, HC)));
double FE1   = 450.0 * ACI;                     // faecal elastase-1 (ug/g); PERT-blind
double STFAT = FATIN * (1.0 - CFA / 100.0);     // stool fat (g/d)
double FIBP  = 100.0 * COL;
double PSCP  = 100.0 * PSC;
double TNF   = 8.0 * CYT;                       // serum TNF-a (pg/mL), healthy ~8
double IL6   = 2.0 * CYT;                       // serum IL-6 (pg/mL), healthy ~2
double LIPS  = 40.0 * ACI * (1.0 + 2.0 * INJ);  // serum lipase (U/L)
double CTng  = 1000.0 * CTt;
double CMng  = 1000.0 * CMt;
double DM    = (GLU >= 7.0 || HBA1C >= 6.5) ? 1.0 : 0.0;
double EPI   = (CFA < 93.0) ? 1.0 : 0.0;

$CAPTURE DPt NRS NRS0 NOCt X CFA FE1 STFAT FIBP PSCP TNF IL6 LIPS CTng CMng CPt EOPt EPGt DM EPI LIP FNt
'

mod <- mcode("cp_qsp_v2", cp_code, atol = 1e-9, rtol = 1e-8, maxsteps = 200000,
             hmax = 1, quiet = TRUE)

## ---------------------------------------------------------------------------
## Helpers
## ---------------------------------------------------------------------------
## param() with no arguments returns the parameter list, not the model.
setp <- function(m, ...) { a <- list(...); if (length(a)) param(m, a) else m }

## Times at which a switch inside $ODE changes value; passed to mrgsim(add=)
## so lsoda always stops on them.
disc_times <- function(m) {
  p <- as.list(param(m))
  tt <- c(p$TQALC, p$TQSMK, p$TAOX0, p$TAOX1, p$TPERT, p$TINS, p$TAF)
  tt <- tt[is.finite(tt) & tt > 0 & tt < 1e8]
  sort(unique(c(tt, tt + 1e-6)))
}

## The "presenting patient": state reached after `years` of untreated disease
## (from a healthy pancreas), used as the initial condition of the scenarios.
presenting_state <- function(m = mod, years = 6, ...) {
  m2 <- setp(m, ...)
  o <- mrgsim(m2, end = years * 365, delta = years * 365, add = disc_times(m2),
              obsonly = TRUE)
  s <- as.data.frame(o)
  s <- s[nrow(s), names(init(m2))]
  s$TGUT <- s$TCEN <- s$M1C <- s$PGUT <- s$PCEN <- 0
  s$TOL <- 0; s$ENDO <- 0; s$SURG <- 0; s$RESX <- 0
  unlist(s)
}

## Dosing helpers (time in days)
dose_tramadol <- function(mg = 100, per_day = 3, start = 0, days = 730)
  ev(cmt = "TGUT", amt = mg, ii = 1 / per_day, addl = days * per_day - 1, time = start)
dose_pregabalin <- function(mg = 150, per_day = 2, start = 0, days = 730)
  ev(cmt = "PGUT", amt = mg, ii = 1 / per_day, addl = days * per_day - 1, time = start)
## Olesen 2011 titration: 75 mg bid (d1-3), 150 mg bid (d4-7), 300 mg bid thereafter
dose_pregabalin_olesen <- function(days = 21)
  c(ev(cmt = "PGUT", amt = 75,  ii = 0.5, addl = 5),
    ev(cmt = "PGUT", amt = 150, ii = 0.5, addl = 7, time = 3),
    ev(cmt = "PGUT", amt = 300, ii = 0.5, addl = 2 * (days - 7) - 1, time = 7))
## Endoscopy (Cahen 2007): ESWL + stent at day 0, stent exchanges for one year
endo_protocol <- function(start = 0, exchanges = c(90, 180, 270, 365))
  ev(cmt = "ENDO", amt = 1, time = start + c(0, exchanges))
surgery <- function(time = 0) ev(cmt = "SURG", amt = 1, time = time)
## Distal pancreatectomy removing a fraction `frac` of the gland
resection <- function(time = 0, frac = 0.5) ev(cmt = "RESX", amt = -log(1 - frac), time = time)

ev_none <- function() ev(cmt = "TGUT", amt = 0, time = 0)

run_scn <- function(m, events = ev_none(), end = 730, delta = 1, init_state = NULL) {
  if (!is.null(init_state)) m <- param(init(m, as.list(init_state)), HEALTHY0 = 0)
  mrgsim(m, events = events, end = end, delta = delta, add = disc_times(m),
         obsonly = TRUE)
}

## ---------------------------------------------------------------------------
## Treatment scenarios (2 years from the presenting patient)
## ---------------------------------------------------------------------------
scenario_list <- function() list(
  "1 Untreated (drinking, smoking)" = list(p = list(), e = NULL),
  "2 Alcohol + smoking cessation"   = list(p = list(TQALC = 0, TQSMK = 0), e = NULL),
  "3 PERT 50,000 U/meal + PPI"      = list(p = list(PERTU = 50000, PPI = 1), e = NULL),
  "4 Pregabalin 300 mg bid"         = list(p = list(), e = "pgb"),
  "5 Tramadol 100 mg tid"           = list(p = list(), e = "tra"),
  "6 Antioxidants (replete pt.)"    = list(p = list(AOXON = 1), e = NULL),
  "7 Endoscopy (ESWL + stent 1 y)"  = list(p = list(), e = "endo"),
  "8 Surgical drainage (LPJ)"       = list(p = list(), e = "surg"),
  "9 Basal insulin 0.3 U/kg/d"      = list(p = list(INS = 0.3), e = NULL),
  "10 Comprehensive"                = list(p = list(TQALC = 0, TQSMK = 0, PERTU = 50000,
                                                    PPI = 1, INS = 0.3), e = "pgb+surg"),
  "11 Hypothetical antifibrotic"    = list(p = list(EAF = 0.5), e = NULL)
)

make_events <- function(code, days = 730) {
  if (is.null(code)) return(ev_none())
  parts <- strsplit(code, "+", fixed = TRUE)[[1]]
  evs <- lapply(parts, function(x) switch(x,
    pgb  = dose_pregabalin(300, 2, days = days),
    tra  = dose_tramadol(100, 3, days = days),
    endo = endo_protocol(),
    surg = surgery(0)))
  Reduce(c, evs)
}

run_all <- function(years_dx = 8, days = 730, delta = 7) {
  st <- presenting_state(mod, years = years_dx)
  sl <- scenario_list()
  bind_rows(lapply(names(sl), function(nm) {
    s <- sl[[nm]]
    m <- do.call(setp, c(list(mod), s$p))
    as.data.frame(run_scn(m, make_events(s$e, days), end = days, delta = delta,
                          init_state = st)) %>% mutate(scenario = nm)
  }))
}

summarise_scenarios <- function(df) {
  df %>% group_by(scenario) %>% filter(time == max(time)) %>%
    summarise(NRS = round(NRS, 1), CFA = round(CFA, 1), FE1 = round(FE1),
              Fibrosis = round(FIBP, 1), Acinar = round(100 * ACI, 1),
              Beta = round(100 * BETA, 1), HbA1c = round(HBA1C, 2),
              Weight = round(WT, 1), VitD = round(VITD, 1), .groups = "drop")
}

if (isTRUE(getOption("cp.autorun", FALSE))) {
  print(summarise_scenarios(run_all()), width = 150)
}
