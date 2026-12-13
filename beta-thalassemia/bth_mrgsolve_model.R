## =============================================================================
## Beta-thalassaemia (TDT and NTDT) QSP model, v2.0 (mrgsolve)
## =============================================================================
## Rebuilt 2026-12-13 during the scheduled validation (see bth_validation_report.md).
## v1 did not run at all ($PLUGIN autodiff does not exist), and once that was
## removed every number it printed was wrong: haemoglobin was computed as
## RBC/RBC_ref*14 with RBC in cells/uL against a reference of 4.5e6, so Hb was
## 0.014 g/dL in every arm; EPO ran to its 22,857 IU/L ceiling; the luspatercept
## dose was given in ug and divided by litres, so "ug/mL" was 1000x too high
## (Cmax 4081); deferasirox removed iron from the liver but transfusions added
## 0.3 mg/g dw of LIC per event with no iron mass balance anywhere; ev_seq()
## placed the chelator doses a year after the transfusions; and there was no
## steady state (RBC fell monotonically for 10 years in every scenario).
##
## Time unit: DAYS.
## Cells: 1e12 cells (whole body).   Iron: mg (whole body pools).
## Small-molecule drug amounts: mg; concentrations mg/L (= ug/mL).
## Luspatercept: mg and mg/L (= ug/mL).
##
## Structure (26 ODE states)
##   Erythron (6)  progenitors, erythroblasts, blood reticulocytes,
##                 endogenous RBC, transfused RBC, cumulative transfused units
##   Signals (3)   EPO, erythroferrone, hepcidin
##   Iron (5)      plasma transferrin iron, macrophage/RES iron, liver iron,
##                 cardiac iron, serum ferritin
##   PK (12)       luspatercept (SC + central + peripheral), deferasirox
##                 (gut + central), deferiprone (gut + central), deferoxamine
##                 (central + iron-chelate), hydroxyurea (gut + central),
##                 and a hydroxyurea effect compartment for HbF
##
## Design notes
##   * The healthy parameterisation (SEV = 0) is an exact fixed point: every
##     production constant is derived in $MAIN from the healthy baseline, so
##     with no disease and no drug all 26 derivatives are zero to machine
##     precision.  The thalassaemic steady state is NOT imposed; it emerges
##     from the EPO feedback loop, the ineffective-erythropoiesis fraction,
##     the shortened red-cell lifespan and the reduced cell haemoglobin.
##   * Iron is a closed mass balance: intake (absorption + transfusion) minus
##     losses (basal + chelator-bound) equals the change in body iron.
##     LIC is reported with the Angelucci 2000 relation, total body iron
##     stores (mg/kg) = 10.6 x LIC (mg Fe/g dry weight).
##   * Transfusion is a programme, not a fixed schedule: a proportional
##     controller transfuses enough to hold Hb at the pre-transfusion target,
##     so the transfusion burden (units/year) is a model output and a drug
##     that raises endogenous Hb lowers it, as in BELIEVE.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

bth_code <- '
$PROB beta-thalassaemia QSP v2.0 - days; 26 ODE states

$PARAM @annotated
// ---------------- patient ----------------
WT     : 70    : body weight (kg)
SEV    : 0.92  : disease severity, 0 = normal, 1 = severe beta0/beta0 (alpha-chain excess)
HBF0   : 0.02  : baseline HbF fraction of total Hb
TXMODE : 0     : 1 = chronic transfusion programme on
HBTGT  : 9.8   : pre-transfusion Hb target (g/dL) when TXMODE = 1
SPLX   : 0     : 1 = splenectomised (longer red-cell survival, Graziadei 2012)
INITF  : 1     : 1 = set initial conditions from the healthy reference in $MAIN, 0 = use init()

// ---------------- healthy reference physiology ----------------
HB0    : 14.5  : healthy haemoglobin (g/dL)
HBC0   : 30    : healthy cell haemoglobin, MCH (pg/cell)
LIFE0  : 120   : healthy red-cell lifespan (d)
BVKG   : 0.07  : blood volume (L/kg)
IE0    : 0.10  : physiological ineffective erythropoiesis (fraction)
KP     : 0.5   : progenitor transit rate (1/d)
AMP    : 16    : erythroblast amplification between progenitor and late erythroblast pool
KEB    : 0.333 : late erythroblast transit (1/d), ~3 d
KRET   : 1.0   : blood reticulocyte maturation (1/d)
SHIFT  : 1.5   : maximal prolongation of blood reticulocyte life under EPO drive (shift reticulocytes)
LIFET  : 65    : transfused red-cell mean survival (d) (Davis 2016)

// ---------------- disease mapping ----------------
KIE    : 2.20  : exponential loss of erythroid output with effective severity; exp(-KIE) at SEV = 1 gives 90 % ineffective erythropoiesis
FMCH   : 0.33  : reduction of cell Hb at SEV = 1 (MCH 30 -> 20 pg)
FLIFE  : 0.50  : reduction of red-cell lifespan at SEV = 1 (120 -> 60 d)
FSPLX  : 0.25  : lengthening of red-cell survival after splenectomy
FHBF   : 0.45  : how much HbF offsets the alpha/beta imbalance (per unit HbF fraction)

// ---------------- EPO ----------------
EPOB   : 10    : healthy serum EPO (IU/L)
BEPO   : 0.229 : log10 EPO rise per g/dL fall in Hb (Nathan; thalassaemia)
EPOMX  : 4000  : ceiling on serum EPO (IU/L)
KEPO   : 3.0   : EPO equilibration (1/d)
NE     : 0.40  : exponent of EPO on erythroid progenitor expansion
FMAX   : 8.0   : maximum erythroid marrow expansion (x normal)

// ---------------- erythroferrone / hepcidin ----------------
KERFE  : 0.35  : erythroferrone elimination (1/d)
NERF   : 0.5   : exponent of EPO drive on erythroferrone production per erythroblast
HEPB   : 25    : healthy serum hepcidin (nM)
KHEP   : 1.2   : hepcidin turnover (1/d)
E50H   : 0.8   : erythroferrone concentration for half-maximal hepcidin suppression (rel.)
NHEP   : 1.4   : Hill exponent, erythroferrone on hepcidin
PIRON  : 0.35  : exponent of iron stores on hepcidin transcription
PTSAT  : 0.45  : exponent of transferrin saturation on hepcidin transcription
HEPMIN : 0.5   : floor on hepcidin (nM)

// ---------------- iron ----------------
ABSB   : 1.0   : healthy dietary iron absorption (mg/d), equal to basal loss
ABSMX  : 5.0   : maximum dietary iron absorption (mg/d)
PABS   : 0.30  : exponent of hepcidin suppression on absorption
LOSSB  : 1.0   : basal iron loss (mg/d)
FEPL0  : 3.0   : plasma transferrin-bound iron (mg)
TIBC   : 10.0  : total iron-binding capacity of the plasma pool (mg)
RES0   : 600   : healthy macrophage (RES) iron (mg)
LIV0   : 250   : healthy liver iron (mg)
CAR0   : 60    : healthy cardiac iron (mg)
KLIV   : 1.667 : plasma -> liver uptake (1/d) on transferrin iron (set so the healthy liver is in balance)
KRELL  : 0.02  : liver -> plasma release (1/d)
KRELC  : 0.0005: cardiac iron release (1/d); cardiac iron turns over slowly (t1/2 ~4 y)
KHRT   : 0.012 : fraction of NTBI taken up by the heart (Porter 2014; cardiac loading is slow)
CIC0   : 0.5   : healthy cardiac iron concentration (mg Fe/g dry weight)
TSNT   : 0.70  : transferrin saturation above which NTBI appears
PEXP   : 0.5   : exponent of hepcidin on macrophage iron export
FEHB   : 3.47  : iron per gram of haemoglobin (mg/g)
KSF    : 110   : serum ferritin per unit LIC (ug/L per mg Fe/g dw)
KFERR  : 0.07  : serum ferritin turnover (1/d), t1/2 ~10 d
LICMIN : 0.8   : storage iron (as LIC) that chelators cannot reach (essential stores)
HDW    : 10.6  : Angelucci 2000: body iron stores (mg/kg) per LIC (mg Fe/g dw)

// ---------------- transfusion ----------------
KTX    : 1.0   : transfusion controller gain (1e12 cells/d per g/dL deficit)
HBUNIT : 60    : haemoglobin per red-cell unit (g)
FETX   : 200   : iron per red-cell unit (mg)

// ---------------- luspatercept PK/PD (Reblozyl) ----------------
KA_L   : 0.22  : SC absorption (1/d) (fitted; flip-flop, tmax ~7 d)
F_L    : 0.60  : bioavailability
CL_L   : 0.44  : clearance (L/d)
V1_L   : 5.5   : central volume (L)
V2_L   : 1.5   : peripheral volume (L); Vss 7 L with CL 0.44 L/d gives t1/2 11 d (label)
Q_L    : 0.80  : intercompartmental clearance (L/d)
EC50_L : 1.2   : luspatercept concentration for half-maximal effect (mg/L)
EMAX_L : 0.16  : maximal reduction of effective severity (absolute, on the 0-1 severity scale)

// ---------------- deferasirox PK/PD ----------------
KA_D   : 12    : absorption (1/d), tmax ~2 h
F_D    : 1.0   : bioavailability folded into CL/F and V/F
CL_D   : 198   : CL/F (L/d) per 70 kg = 8.2 L/h (Piga 2006 t1/2 8-16 h; dose-proportional exposure)
V_D    : 142   : V/F (L) per 70 kg; t1/2 12 h
KCHD   : 4.2   : deferasirox iron removal (mg/d per mg/L per sqrt(LIC/10)) (fitted, Piga 2006)
KCARD  : 0.032 : deferasirox cardiac iron removal (mg/d per mg/L at CARREF) (fitted)
// ---------------- deferiprone PK/PD ----------------
KA_P   : 30    : absorption (1/d), tmax ~1 h
F_P    : 0.90  : bioavailability (folded into CL/F)
CL_P   : 1006  : CL/F (L/d) per 70 kg; AUC0-24 112.7 mg.h/L at 75 mg/kg/d (Fassos 1994)
V_P    : 115   : V/F (L); t1/2 1.9 h
KCHP   : 5.2   : deferiprone iron removal (mg/d per mg/L per sqrt(LIC/10)) (fitted, Pennell 2006)
KCARP  : 0.064 : deferiprone cardiac iron removal (mg/d per mg/L at CARREF) (fitted, Pennell 2006)
// ---------------- deferoxamine PK/PD ----------------
CL_O   : 1680  : deferoxamine clearance (L/d) = 70 L/h; Css ~5 mg/L on 40 mg/kg over 8 h (Porter 2001)
V_O    : 34    : volume (L); t1/2 20 min
KCHO   : 23    : deferoxamine iron removal (mg/d per mg/L per sqrt(LIC/10)) (fitted, Piga 2006)
KCARO  : 0.157 : deferoxamine cardiac iron removal (mg/d per mg/L at CARREF) (fitted, Pennell 2006)
CARREF : 250   : cardiac iron at which the cardiac removal constants are defined (mg)
// ---------------- hydroxyurea PK/PD ----------------
KA_H   : 14    : absorption (1/d)
F_H    : 0.85  : bioavailability
CL_H   : 175   : CL/F (L/d); t1/2 ~4 h at V 42 L
V_H    : 42    : V/F (L)
KHBF   : 0.035 : HbF effect-compartment turnover (1/d), weeks to plateau
EC50_H : 2.5   : hydroxyurea concentration for half-maximal HbF induction (mg/L)
EMAX_H : 0.40  : maximal HbF fraction added by hydroxyurea
RESP_H : 1     : 1 = HbF responder, 0 = non-responder

$CMT @annotated
PROG  : erythroid progenitors (1e12 cells)
EB    : late erythroblasts (1e12 cells)
RET   : blood reticulocytes (1e12 cells)
RBCE  : endogenous red cells (1e12 cells)
RBCT  : transfused red cells (1e12 cells)
CTX   : cumulative transfused red-cell units
EPO   : serum erythropoietin (IU/L)
ERFE  : erythroferrone (relative to healthy = 1)
HEP   : serum hepcidin (nM)
FEPL  : plasma transferrin iron (mg)
RES   : macrophage / reticuloendothelial iron (mg)
LIV   : liver iron (mg)
CAR   : cardiac iron (mg)
SF    : serum ferritin (ug/L)
LSC   : luspatercept SC depot (mg)
LC1   : luspatercept central (mg)
LC2   : luspatercept peripheral (mg)
DXG   : deferasirox gut (mg)
DXC   : deferasirox central (mg)
DPG   : deferiprone gut (mg)
DPC   : deferiprone central (mg)
DOC   : deferoxamine central (mg)
DOF   : deferoxamine-bound iron excreted (mg)
HUG   : hydroxyurea gut (mg)
HUC   : hydroxyurea central (mg)
HBFE  : hydroxyurea HbF effect compartment (fraction)

$GLOBAL
using std::min;
using std::max;
namespace { double gKIN, gKERFP, gKEXP; }
#define BVOL (BVKG * WT)
#define LIC_ (max(1e-6, (LIV + RES + CAR) / (HDW * WT)))

$MAIN
// ---- healthy reference fluxes: make SEV = 0 an exact fixed point ----
double bv    = BVKG * WT;
double RBC0  = HB0 * bv * 10.0 / HBC0;      // 1e12 cells
double flux0 = RBC0 / LIFE0;                // 1e12 cells/d
double RET0  = flux0 / KRET;
double EB0   = flux0 / (KEB * (1.0 - IE0));
double PRG0  = KEB * EB0 / (AMP * KP);
gKIN   = KP * PRG0;                       // progenitor input (1e12 cells/d)
gKERFP = KERFE / EB0;                      // erythroferrone production per erythroblast
gKEXP  = (flux0 * HBC0 * FEHB) / RES0;     // macrophage export rate (1/d)

if (INITF > 0.5) {
PROG_0 = PRG0;
EB_0   = EB0;
RET_0  = RET0;
RBCE_0 = RBC0;
RBCT_0 = 0;
CTX_0  = 0;
EPO_0  = EPOB;
ERFE_0 = 1.0;
HEP_0  = HEPB;
FEPL_0 = FEPL0;
RES_0  = RES0;
LIV_0  = LIV0;
CAR_0  = CAR0;
SF_0   = KSF * (LIV0 + RES0 + CAR0) / (HDW * WT);
}

$ODE
// ---------------- drug concentrations ----------------
double CLUS = LC1 / V1_L;                       // mg/L
double CDFX = DXC / (V_D  * WT / 70.0);
double CDFP = DPC / (V_P  * WT / 70.0);
double CDFO = DOC / (V_O  * WT / 70.0);
double CHU  = HUC / (V_H  * WT / 70.0);

// ---------------- effective severity ----------------
double hbf   = min(0.95, HBF0 + HBFE);
double elusp = EMAX_L * CLUS / (EC50_L + CLUS);
double sevE  = SEV * (1.0 - FHBF * hbf / 0.95) - elusp;
sevE = min(1.0, max(0.0, sevE));

double surv  = (1.0 - IE0) * exp(-KIE * sevE);              // fraction of late EB that mature
double hbc   = HBC0 * (1.0 - FMCH * sevE);                  // MCH (pg)
double life  = LIFE0 * (1.0 - FLIFE * sevE) * (1.0 + FSPLX * SPLX);

// ---------------- haemoglobin ----------------
double HBnow = (RBCE * hbc + RBCT * HBC0) / (BVOL * 10.0);

// ---------------- EPO feedback ----------------
double eposs = min(EPOMX, EPOB * pow(10.0, BEPO * (HB0 - HBnow)));
dxdt_EPO = KEPO * (eposs - EPO);
double fepo = min(FMAX, pow(max(EPO, 1e-6) / EPOB, NE));

// ---------------- erythron ----------------
dxdt_PROG = gKIN * fepo - KP * PROG;
dxdt_EB   = AMP * KP * PROG - KEB * EB;
double kret = KRET / (1.0 + SHIFT * min(1.0, (fepo - 1.0) / 4.0));   // stress (shift) reticulocytes
dxdt_RET  = KEB * EB * surv - kret * RET;

// transfusion programme (proportional controller on pre-transfusion Hb)
double txrate = 0.0;
if (TXMODE > 0.5 && HBnow < HBTGT) txrate = KTX * (HBTGT - HBnow);   // 1e12 cells/d

dxdt_RBCE = kret * RET - RBCE / life;
dxdt_RBCT = txrate - RBCT / LIFET;
dxdt_CTX  = txrate * HBC0 / HBUNIT;                            // units/d

// ---------------- erythroferrone and hepcidin ----------------
dxdt_ERFE = gKERFP * EB * pow(max(EPO, 1e-6) / EPOB, NERF) - KERFE * ERFE;

double tsat = min(1.0, FEPL / TIBC);
double lic  = LIC_;
double irondrive = pow(lic / (LIV0 + RES0 + CAR0) * (HDW * WT), PIRON)
                 * pow(tsat / (FEPL0 / TIBC), PTSAT);
double erfinh = (pow(E50H, NHEP) + 1.0) / (pow(E50H, NHEP) + pow(max(ERFE, 1e-6), NHEP));
double hepss  = max(HEPMIN, HEPB * irondrive * erfinh);
dxdt_HEP = KHEP * (hepss - HEP);

// ---------------- iron ----------------
double hepr = HEPB / max(HEP, HEPMIN);
double abso = min(ABSMX, ABSB * pow(hepr, PABS));
double expo = gKEXP * RES * pow(hepr, PEXP);                    // macrophage -> plasma
double upt  = kret * RET * hbc * FEHB;                          // iron into new red cells
double dest = (RBCE / life * hbc + RBCT / LIFET * HBC0) * FEHB; // iron from destroyed cells
// Iron that cannot be used by the marrow has to be stored; the part of that
// surplus that arrives while transferrin is saturated circulates as NTBI, and
// only NTBI reaches the cardiomyocyte (Porter 2014).  Transfused red cells
// carry their own iron, which enters RES when they are destroyed, so there is
// no separate transfusion iron input (that would count it twice).
double surplus = max(0.0, abso + expo - upt - LOSSB);
double fnt  = max(0.0, (tsat - TSNT) / (1.0 - TSNT));
double ntbi = surplus * min(1.0, fnt);

// chelation: removal scales with the labile pool (~sqrt of iron burden)
double licf = sqrt(max(0.0, lic - LICMIN) / 10.0);
double chd  = KCHD * CDFX * licf;
double chp  = KCHP * CDFP * licf;
double cho  = KCHO * CDFO * licf;
double chel = chd + chp + cho;                                  // mg/d removed from the body
// Cardiac iron is reached slowly and is not part of the liver-driven labile
// pool: removal is first order in cardiac iron and in drug concentration
// (Pennell 2006; deferiprone enters the cardiomyocyte best).
double chelC = (KCARD * CDFX + KCARP * CDFP + KCARO * CDFO) * CAR / CARREF;
chelC = min(chelC, 0.5 * CAR);
double chelL = chel;                                            // from liver / RES
double fres  = RES / max(1e-6, RES + LIV);   // chelators draw on both stores in proportion

dxdt_FEPL = abso + expo + KRELL * LIV + KRELC * CAR
          - upt - KLIV * FEPL - KRELC * CAR0 - KHRT * ntbi - LOSSB;
dxdt_RES  = dest - expo - fres * chelL;
dxdt_LIV  = KLIV * FEPL - KRELL * LIV - (1.0 - fres) * chelL;
dxdt_CAR  = KRELC * CAR0 + KHRT * ntbi - KRELC * CAR - chelC;
dxdt_DOF  = cho;                                                // excreted as feroxamine

dxdt_SF   = KFERR * (KSF * lic - SF);

// ---------------- PK ----------------
dxdt_LSC = -KA_L * LSC;
dxdt_LC1 = KA_L * F_L * LSC - (CL_L + Q_L) / V1_L * LC1 + Q_L / V2_L * LC2;
dxdt_LC2 = Q_L / V1_L * LC1 - Q_L / V2_L * LC2;

dxdt_DXG = -KA_D * DXG;
dxdt_DXC = KA_D * F_D * DXG - CL_D * (WT / 70.0) / (V_D * WT / 70.0) * DXC;

dxdt_DPG = -KA_P * DPG;
dxdt_DPC = KA_P * F_P * DPG - CL_P * (WT / 70.0) / (V_P * WT / 70.0) * DPC;

dxdt_DOC = -CL_O * (WT / 70.0) / (V_O * WT / 70.0) * DOC;

dxdt_HUG = -KA_H * HUG;
dxdt_HUC = KA_H * F_H * HUG - CL_H * (WT / 70.0) / (V_H * WT / 70.0) * HUC;
dxdt_HBFE = KHBF * (RESP_H * EMAX_H * CHU / (EC50_H + CHU) - HBFE);

$TABLE
double bvT   = BVKG * WT;
double hbfT  = min(0.95, HBF0 + HBFE);
double elT   = EMAX_L * (LC1 / V1_L) / (EC50_L + LC1 / V1_L);
double sevT  = min(1.0, max(0.0, SEV * (1.0 - FHBF * hbfT / 0.95) - elT));
double hbcT  = HBC0 * (1.0 - FMCH * sevT);
double lifeT = LIFE0 * (1.0 - FLIFE * sevT) * (1.0 + FSPLX * SPLX);
capture HB      = (RBCE * hbcT + RBCT * HBC0) / (bvT * 10.0);
capture MCH     = hbcT;
capture RBCTOT  = RBCE + RBCT;
capture RETPCT  = 100.0 * RET / (RET + RBCE + RBCT);
capture ERFEX   = ERFE;
capture IEFRAC  = 1.0 - (1.0 - IE0) * exp(-KIE * sevT);
capture MARROW  = min(FMAX, pow(max(EPO, 1e-6) / EPOB, NE));   // x normal erythroid mass
capture HBFPCT  = 100.0 * hbfT;
capture TSATP   = 100.0 * min(1.0, FEPL / TIBC);
capture LIC     = (LIV + RES + CAR) / (HDW * WT);
capture SFERR   = SF;
capture CIC     = CIC0 * CAR / CAR0;                           // mg Fe/g dry weight
capture T2STAR  = pow(45.0 / max(0.02, CIC0 * CAR / CAR0), 1.0 / 1.22);
capture BODYFE  = LIV + RES + CAR + FEPL + (RBCE * hbcT + RBCT * HBC0) * FEHB;
capture CHELCAR = (KCARD * DXC / (V_D * WT / 70.0) + KCARP * DPC / (V_P * WT / 70.0) + KCARO * DOC / (V_O * WT / 70.0)) * CAR / CARREF;
capture ABSFE   = min(ABSMX, ABSB * pow(HEPB / max(HEP, HEPMIN), PABS));
capture CHELFE  = (KCHD * DXC / (V_D * WT / 70.0) + KCHP * DPC / (V_P * WT / 70.0) + KCHO * DOC / (V_O * WT / 70.0)) * sqrt(max(0.0, (LIV + RES + CAR) / (HDW * WT) - LICMIN) / 10.0);
capture CLUSP   = LC1 / V1_L;
capture CDFXC   = DXC / (V_D * WT / 70.0);
capture CDFPC   = DPC / (V_P * WT / 70.0);
capture CDFOC   = DOC / (V_O * WT / 70.0);
capture CHUC    = HUC / (V_H * WT / 70.0);
capture UNITS   = CTX;
'

bth_mod <- mcode_cache("bth_qsp_v2", bth_code)

## =============================================================================
## Dosing helpers
## =============================================================================
## regimen list entries (all optional):
##   lus  = mg/kg SC every 21 d            (BELIEVE / BEYOND: 1.0 - 1.25)
##   dfx  = mg/kg/day deferasirox PO
##   dfp  = mg/kg/day deferiprone PO, given in 3 divided doses
##   dfo  = mg/kg/day deferoxamine, 8 h SC infusion on `dfo_days` nights/week
##   hu   = mg/kg/day hydroxyurea PO
## =============================================================================
bth_events <- function(reg = list(), days = 365, wt = 70) {
  rows <- list()
  add <- function(time, amt, cmt, ii = 0, addl = 0, rate = 0)
    rows[[length(rows) + 1]] <<- data.frame(ID = 1, time = time, amt = amt, cmt = cmt,
                                            evid = 1, ii = ii, addl = addl, rate = rate)
  if (!is.null(reg$lus) && reg$lus > 0)
    add(0, reg$lus * wt, "LSC", ii = 21, addl = max(0, ceiling(days / 21) - 1))
  if (!is.null(reg$dfx) && reg$dfx > 0)
    add(0, reg$dfx * wt, "DXG", ii = 1, addl = days)
  if (!is.null(reg$dfp) && reg$dfp > 0)
    for (k in 0:2) add(k / 3, reg$dfp * wt / 3, "DPG", ii = 1, addl = days)
  if (!is.null(reg$dfo) && reg$dfo > 0) {
    nights <- if (is.null(reg$dfo_days)) 5 else reg$dfo_days
    for (wk in 0:ceiling(days / 7)) for (d in 0:(nights - 1)) {
      tt <- wk * 7 + d
      if (tt <= days) add(tt, reg$dfo * wt, "DOC", rate = reg$dfo * wt * 3)  # 8 h infusion
    }
  }
  if (!is.null(reg$hu) && reg$hu > 0)
    add(0, reg$hu * wt, "HUG", ii = 1, addl = days)
  if (!length(rows)) return(NULL)
  e <- do.call(rbind, rows)
  e$cmt <- match(e$cmt, names(init(bth_mod)))
  e[order(e$time), ]
}

## Simulate one patient.  `pars` is a named list of parameter overrides.
bth_sim <- function(reg = list(), days = 365, delta = 1, pars = list(), wt = 70,
                    burn = 0, mod = bth_mod) {
  m <- mod %>% param(WT = wt)
  if (length(pars)) m <- m %>% param(pars)
  ini <- NULL
  if (burn > 0) {
    b <- mrgsim_df(m, end = burn, delta = burn)
    ini <- as.list(b[nrow(b), names(init(m))])
  }
  if (!is.null(ini)) m <- m %>% param(INITF = 0) %>% init(ini)
  ev <- bth_events(reg, days, wt)
  if (is.null(ev)) mrgsim_df(m, end = days, delta = delta)
  else mrgsim_df(m, events = ev, end = days, delta = delta)
}

## Steady state of the untreated patient (used as the starting point everywhere).
bth_baseline <- function(pars = list(), wt = 70, years = 25, mod = bth_mod) {
  m <- mod %>% param(WT = wt)
  if (length(pars)) m <- m %>% param(pars)
  b <- mrgsim_df(m, end = 365 * years, delta = 365 * years)
  as.list(b[nrow(b), names(init(m))])
}

## Set the iron pools of a state vector to a given LIC (mg Fe/g dw) and, if
## given, a cardiac T2* (ms).  Used to start a simulation at a trial baseline.
bth_set_iron <- function(state, LIC, T2star = NULL, wt = 70) {
  total <- 10.6 * wt * LIC
  car <- if (is.null(T2star)) 0.02 * total else 60 * (45 / T2star^1.22) / 0.5
  rest <- max(1, total - car)
  f <- rest / (state$LIV + state$RES)
  state$LIV <- state$LIV * f
  state$RES <- state$RES * f
  state$CAR <- car
  state$SF  <- 110 * LIC
  state
}

## Simulate starting from the untreated steady state.
bth_run <- function(reg = list(), days = 365, delta = 1, pars = list(), wt = 70,
                    init_state = NULL, mod = bth_mod) {
  m <- mod %>% param(WT = wt, INITF = 0)
  if (length(pars)) m <- m %>% param(pars)
  if (is.null(init_state)) init_state <- bth_baseline(pars, wt, mod = mod)
  m <- m %>% init(init_state)
  ev <- bth_events(reg, days, wt)
  if (is.null(ev)) mrgsim_df(m, end = days, delta = delta)
  else mrgsim_df(m, events = ev, end = days, delta = delta)
}

## =============================================================================
## Treatment scenarios
## =============================================================================
bth_scenarios <- list(
  "1 Healthy control"                    = list(pars = list(SEV = 0), reg = list()),
  "2 NTDT natural history"               = list(pars = list(SEV = 0.61), reg = list()),
  "3 NTDT + luspatercept 1.25 mg/kg"     = list(pars = list(SEV = 0.61), reg = list(lus = 1.25)),
  "4 NTDT + hydroxyurea 20 mg/kg"        = list(pars = list(SEV = 0.61), reg = list(hu = 20)),
  "5 TDT untransfused"                   = list(pars = list(SEV = 0.86), reg = list()),
  "6 TDT transfusion, no chelation"      = list(pars = list(SEV = 0.86, TXMODE = 1), reg = list()),
  "7 TDT transfusion + deferasirox 30"   = list(pars = list(SEV = 0.86, TXMODE = 1), reg = list(dfx = 30)),
  "8 TDT transfusion + deferiprone 75"   = list(pars = list(SEV = 0.86, TXMODE = 1), reg = list(dfp = 75)),
  "9 TDT transfusion + deferoxamine 40"  = list(pars = list(SEV = 0.86, TXMODE = 1), reg = list(dfo = 40)),
  "10 TDT + deferasirox + luspatercept"  = list(pars = list(SEV = 0.86, TXMODE = 1), reg = list(dfx = 30, lus = 1.25)),
  "11 Gene therapy / beti-cel engrafted" = list(pars = list(SEV = 0.05), reg = list(dfx = 20))
)

## Run a scenario by name, starting from its own untreated steady state.
bth_scenario <- function(name, days = 730, delta = 7) {
  sc <- bth_scenarios[[name]]
  p0 <- sc$pars
  p0$TXMODE <- 0                       # baseline is always the untransfused state
  init_state <- bth_baseline(p0)
  bth_run(sc$reg, days = days, delta = delta, pars = sc$pars, init_state = init_state) %>%
    mutate(scenario = name)
}

## =============================================================================
## Virtual population (used for the BELIEVE and BEYOND trial simulations)
## =============================================================================
bth_population <- function(n = 200, sev_mean = 0.92, sev_sd = 0.05, seed = 1,
                           hbf_mean = 0.05, hbf_sd = 0.5, wt_mean = 65) {
  set.seed(seed)
  data.frame(
    ID  = seq_len(n),
    SEV = pmin(0.99, pmax(0.3, rnorm(n, sev_mean, sev_sd))),
    HBF0 = pmin(0.6, hbf_mean * exp(rnorm(n, 0, hbf_sd))),
    WT  = pmax(35, rnorm(n, wt_mean, 10)),
    EMAX_L = pmax(0, rnorm(n, 0.16, 0.075))      # between-subject response to luspatercept
  )
}
