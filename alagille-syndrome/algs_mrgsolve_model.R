# =====================================================================
# Alagille syndrome (ALGS) — mrgsolve QSP model, v2
#
#   v1  : Claude Code Routine, 2026-07-30 (44 ODEs)
#   v2  : validation rewrite, 2026-12-11 (Claude Code, claude-opus-5-5)
#         see algs_validation_report.md for what was wrong with v1.
#
#   Time unit : day.  Bile acid (BA) amounts in umol per kg body weight,
#               so the model does not need a growth curve for the
#               bile-acid system; drug doses are ug/kg as labelled.
#
#   Structure (34 ODEs)
#     IBAT inhibitor (4)   DPROX, DILE, RO, DSYS
#     Bile acids     (5)   BAH hepatocyte, BAL proximal lumen, BAI ileal
#                          lumen, BAC colon, BAS systemic
#     Synthesis      (2)   FGF19 (ileal signal), CYP (CYP7A1 activity)
#     Liver          (5)   DPR duct:portal-tract ratio, DUCTR ductular
#                          reaction, HSC, FIB (0-4), BILI (mg/dL)
#     Chemistry      (3)   GGTX, ALTX, LPX (lipoprotein X)
#     Pruritus       (3)   ATX (autotaxin/LPA), ITCH (0-4), XAN
#     Nutrition      (6)   VITD, VITE, VITK, VITA, IGF1, HTZ
#     Portal HT      (1)   PLT
#     Hazards        (5)   HQ itch-driven LT/diversion, HB bilirubin-driven
#                          LT, HP clinically evident portal hypertension,
#                          HD non-hepatic death, CUMEX cumulative load
#
#   The one structural fact the model turns on:  the liver can export
#   bile acid only as fast as its ducts carry it (saturable export with
#   Vmax = duct capacity JCAP, which scales with DPR^2).  Whatever the
#   ducts cannot carry is returned to blood and must leave the body in
#   urine.  An ileal bile acid transporter (IBAT/ASBT) inhibitor works
#   by converting part of the enterohepatic return into faecal loss, so
#   its effect is bounded by how much bile actually reaches the gut,
#   i.e. by duct capacity.
#
#   Healthy liver (DPR 1.2, JCAP 2x normal biliary output) is an exact
#   fixed point: sBA ~2.5 umol/L, bilirubin 0.5 mg/dL, no injury, no
#   fibrosis, no itch (sc00_steady_state()).
# =====================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

algs_code <- '
$PROB Alagille syndrome QSP model v2 (34 ODEs, time in days)

$PARAM @annotated
// ---- patient ---------------------------------------------------------
AGE0   : 0.5   : Age at simulation start (y)
DPR0   : 0.20  : Duct:portal-tract ratio at start (normal 0.9-1.8)
DPRM   : 0.40  : Ceiling of postnatal duct maturation/repair (-)
KDR    : 0.00077 : Postnatal duct maturation rate (1/d; t1/2 2.5 y)
KDL    : 0.00008 : Duct loss per unit fibrosis stage (1/d)
RENF   : 1.0   : Individual renal/sulfation BA clearance multiplier (-)
SUSC   : 1.0   : Individual fibrosis susceptibility (-)
ISENS  : 1.0   : Individual itch sensitivity (-)
BASEAGE: 0     : 1 = AGE0 refers to a pre-equilibrated state (ignored)

// ---- bile acid synthesis and regulation ------------------------------
SYN0   : 12    : Basal BA synthesis (umol/kg/d)
AG     : 2.0   : Max derepression of CYP7A1 when ileal FGF19 is absent (1+AG fold)
KFXR   : 0.15  : Hepatic FXR/SHP repression per unit excess hepatocyte load (-)
KCYP   : 0.5   : CYP7A1 turnover (1/d)
KFGF   : 6.0   : FGF19 signal turnover (1/d)
UPTN   : 390.6 : Normal ileal BA uptake (umol/kg/d), defines FGF19 = 1

// ---- bile acid transport --------------------------------------------
DPRN   : 1.2   : Normal duct:portal-tract ratio (-)
JN     : 800   : Duct capacity of a normal liver (umol/kg/d; 2x normal output)
GD     : 3.0   : Exponent, duct capacity vs DPR (number x lumen area)
KMH    : 2.0   : Hepatocyte BA at half-maximal export (umol/kg)
LTH    : 1.5   : Hepatocyte load above which adaptation and injury start (-)
KSP0   : 1.0   : Constitutive basolateral efflux MRP3/MRP4/OSTab (1/d)
KIND   : 10    : Max fold-induction of basolateral efflux by load (-)
KI50   : 5     : Excess load for half-maximal adaptive induction (-)
E0     : 0.90  : Hepatic first-pass extraction of portal BA (-)
KNT    : 0.004 : NTCP down-regulation per unit excess load (-)
QH     : 17    : Hepatic plasma flow (L/kg/d)
KMU    : 20    : sBA at half-saturation of hepatic uptake (umol/L)
CLR0   : 0.004 : Basal renal BA clearance (L/kg/d)
KREN   : 15    : Max fold-increase of renal clearance (sulfation, MRP4) (-)
VDBA   : 0.20  : BA distribution volume (L/kg)
KTI    : 8.0   : Proximal lumen -> terminal ileum transit (1/d)
KIL    : 10.0  : Terminal ileal turnover (1/d)
EPS0   : 0.97  : Ileal fractional reabsorption, uninhibited (-)
KFEC   : 1.0   : Colonic transit (1/d)

// ---- IBAT inhibitor (lumen-acting) ----------------------------------
POT    : 1.0   : Potency per ug/kg (odevixibat 1, maralixibat 0.25)
KA1    : 6.0   : Upper gut -> terminal ileum (1/d)
KA2    : 6.0   : Ileal lumen -> colon (1/d)
FSYS   : 0.005 : Fraction absorbed (illustrative; labels report minimal absorption)
KSYS   : 7.0   : Systemic elimination (1/d; t1/2 ~2.4 h)
KON    : 0.010 : ASBT binding per ug/kg ileal drug (1/d per ug/kg)
KOFF   : 0.70  : ASBT unbinding / transporter renewal (1/d)
IMAX   : 0.95  : Maximum fractional ASBT blockade (-)

// ---- other therapies --------------------------------------------------
UDCA   : 0     : Ursodeoxycholic acid 20 mg/kg/d (0/1)
CHOLB  : 0     : Cholestyramine luminal binding fraction (0-1)
RIF    : 0     : Rifampicin (0/1)
NALT   : 0     : Naltrexone (0/1)
FPEBD  : 0     : Fraction of bile diverted externally (PEBD ~0.5)
MCT    : 0     : MCT-enriched formula + fat-soluble vitamin supplementation (0/1)

// ---- injury, ducts, fibrosis ----------------------------------------
L50    : 10    : Excess load for half-maximal injury signal (-)
KDU    : 0.05  : Ductular reaction turnover (1/d)
S50    : 15    : Biliary stasis index at half-maximal ductular reaction (-)
KHA    : 0.004 : Stellate activation rate (1/d)
KHD    : 0.004 : Stellate deactivation rate (1/d)
KFF    : 0.0012: Fibrogenesis rate (1/d)
KFR    : 0.0002: Fibrosis regression rate (1/d)

// ---- bilirubin --------------------------------------------------------
PB     : 4.0   : Bilirubin production (mg/kg/d)
CLB0   : 0.80  : Normal hepatobiliary bilirubin clearance (L/kg/d)
GB     : 1.5   : Exponent, bilirubin clearance vs DPR (-)
CLBR   : 0.012 : Renal clearance of conjugated bilirubin (L/kg/d)
FBF    : 0.5   : Fractional loss of bilirubin clearance at FIB 4 (-)
KBI    : 0.3   : Bilirubin equilibration (1/d)

// ---- chemistry, lipids, xanthoma -------------------------------------
KGG    : 0.1   : GGT turnover (1/d)
GGTN   : 20    : Normal GGT (U/L)
KGGT   : 1000  : GGT per unit ductular reaction (U/L)
GGP    : 0.6   : Exponent, ductular reaction -> GGT (-)
KAL    : 0.2   : ALT turnover (1/d)
ALTN   : 25    : Normal ALT (U/L)
KALT   : 190   : ALT per unit injury signal (U/L)
KLPX   : 0.05  : Lipoprotein X turnover (1/d)
TC0    : 160   : Cholesterol without LpX (mg/dL)
KTC    : 450   : Cholesterol per unit LpX (mg/dL)
XTHR   : 500   : Cholesterol threshold for xanthoma (mg/dL)
KXF    : 0.00004: Xanthoma formation per mg/dL above threshold (1/d)
KXR    : 0.004 : Xanthoma regression (1/d)

// ---- pruritus ---------------------------------------------------------
SBAR   : 100   : Reference sBA for the itch law (umol/L)
WBA    : 1.0   : Weight, bile-acid arm of itch drive (-)
QBA    : 1.0   : Exponent, sBA -> itch drive (-)
WATX   : 0.3   : Weight, autotaxin/LPA arm (-)
KATX   : 0.05  : Autotaxin turnover (1/d)
KATXL  : 1.0   : Autotaxin rise per unit injury signal (-)
D50    : 1.6   : Half-maximal itch drive (-)
HI     : 2.0   : Hill exponent, itch (-)
KIT    : 0.15  : Itch equilibration (1/d)
PBOMAX : 0     : Placebo/observer effect on REPORTED itch (points)
PBOK   : 0.05  : Placebo onset (1/d)

// ---- nutrition and growth --------------------------------------------
CDUON  : 8.0   : Normal duodenal BA concentration with a meal (mM)
CMC    : 2.0   : Critical micellar concentration (mM)
FMIN   : 0.50  : Micelle-independent fat absorption (-)
FMAX   : 0.96  : Maximum fat absorption (-)
KVD    : 0.02  : Vitamin D turnover (1/d)
KVE    : 0.03  : Vitamin E turnover (1/d)
KVK    : 0.25  : Vitamin K turnover (1/d)
KVA    : 0.02  : Vitamin A turnover (1/d)
KIG    : 0.05  : IGF-1 turnover (1/d)
KGHR   : 0.6   : GH resistance per unit injury signal (-)
KHT    : 0.002 : Height z adaptation (1/d)
HTZG   : -1.2  : Genetic/syndromic height z offset in ALGS (-)
KHF    : 0.6   : Height z cost of fat malabsorption (per unit loss of FATREL)
KHI    : 0.5   : Height z cost of GH resistance (-)

// ---- portal hypertension ----------------------------------------------
PLT0   : 320   : Platelets without hypersplenism (10^9/L)
PPH    : 13    : Portal pressure index at half platelet loss (mmHg)
KPLT   : 0.05  : Platelet equilibration (1/d)

// ---- hazards (per day) --------------------------------------------------
HQ0    : 1.14e-5: Itch/xanthoma-driven LT or biliary diversion at ITCH 3 (1/d)
NQ     : 1.40  : Exponent of itch hazard (-)
FQLT   : 0.75  : Share of itch-driven events that are LT (rest = diversion)
HB0    : 1.22e-4: Bilirubin-driven LT hazard at BILI 5 mg/dL (1/d)
NB     : 1.55  : Exponent of bilirubin hazard (-)
NS     : 0.96   : Exponent of sBA in the cholestatic LT hazard (Perez 2025) (-)
HP0    : 0.0254 : Clinically evident portal hypertension hazard at FIB 4 (1/d)
NP     : 7.02  : Exponent of portal hypertension hazard (-)
FPLT   : 0.25  : LT hazard attached to portal hypertension, fraction of HP (-)
HC0    : 1.5e-4: Cardiac death hazard in infancy (1/d)
KCA    : 0.8   : Decay of cardiac hazard with age (1/y)
HV0    : 4.0e-6: Vascular / other non-hepatic death hazard (1/d)
FLD    : 0.10  : Share of liver events that are deaths (-)

$INIT @annotated
DPROX : 0 : IBAT inhibitor, upper gut (ug/kg)
DILE  : 0 : IBAT inhibitor, terminal ileal lumen (ug/kg)
RO    : 0 : ASBT occupancy (-)
DSYS  : 0 : IBAT inhibitor, systemic (ug/kg)
BAH   : 2 : Hepatocyte bile acid (umol/kg)
BAL   : 0 : Biliary tree + proximal small-bowel lumen BA (umol/kg)
BAI   : 0 : Terminal ileal lumen BA (umol/kg)
BAC   : 0 : Colonic BA (umol/kg)
BAS   : 0.5 : Systemic BA (umol/kg)
FGF19 : 1 : Ileal FGF19 signal, normal = 1 (-)
CYP   : 1 : CYP7A1 activity, normal = 1 (-)
DPR   : 0.2 : Bile duct:portal tract ratio (-)
DUCTR : 0 : Ductular reaction, 0-1 (-)
HSC   : 0 : Activated stellate cell fraction (-)
FIB   : 0 : Fibrosis stage 0-4 (-)
BILI  : 0.5 : Serum total bilirubin (mg/dL)
GGTX  : 20 : Serum GGT (U/L)
ALTX  : 25 : Serum ALT (U/L)
LPX   : 0 : Lipoprotein X, 0-1 (-)
ATX   : 1 : Autotaxin/LPA, normal = 1 (-)
ITCH  : 0 : Pruritus 0-4, drug-attributable (-)
XAN   : 0 : Xanthoma burden 0-4 (-)
VITD  : 1 : Vitamin D status, normal = 1 (-)
VITE  : 1 : Vitamin E status, normal = 1 (-)
VITK  : 1 : Vitamin K status, normal = 1 (-)
VITA  : 1 : Vitamin A status, normal = 1 (-)
IGF1  : 1 : IGF-1, normal = 1 (-)
HTZ   : -1 : Height z-score (-)
PLT   : 320 : Platelets (10^9/L)
HQ    : 0 : Cumulative itch-driven LT/diversion hazard (-)
HB    : 0 : Cumulative bilirubin-driven LT hazard (-)
HP    : 0 : Cumulative portal-hypertension hazard (-)
HD    : 0 : Cumulative non-hepatic death hazard (-)
CUMEX : 0 : Cumulative excess hepatocyte load (load-days)

$ODE
double AGE = AGE0 + SOLVERTIME / 365.25;

// ---- 1. IBAT inhibitor ------------------------------------------------
dxdt_DPROX = -KA1 * DPROX;
dxdt_DILE  =  KA1 * DPROX * (1.0 - FSYS) - KA2 * DILE;
dxdt_DSYS  =  KA1 * DPROX * FSYS - KSYS * DSYS;
dxdt_RO    =  KON * POT * DILE * (1.0 - RO) - KOFF * RO;
double INH = IMAX * RO;

// ---- 2. duct capacity and hepatocyte load ---------------------------
double JCAP = JN * pow(fmax(DPR, 1e-4) / DPRN, GD) * (1.0 + 0.10 * UDCA);
double LOAD = BAH / KMH;                       // 1 in a healthy liver
double XS   = fmax(0.0, LOAD - LTH);            // excess load above the healthy range
double IND  = XS / (KI50 + XS);                 // adaptive induction 0-1
double INJ  = XS / (L50 + XS) * (1.0 - 0.20 * UDCA);  // injury signal 0-1

// ---- 3. bile acid fluxes (umol/kg/d) ------------------------------------
double EXCR  = JCAP * BAH / (KMH + BAH);        // canalicular + ductal export
double SPILL = KSP0 * (1.0 + KIND * IND) * BAH; // basolateral efflux
double E     = E0 / (1.0 + KNT * XS);           // NTCP down-regulation
double SBA   = BAS / VDBA;                      // umol/L
double CLU   = E * QH * KMU / (KMU + SBA);      // saturable hepatic uptake (NTCP/OATP)
double CLR   = CLR0 * RENF * (1.0 + KREN * IND) * (1.0 + 0.2 * RIF);
double EPSE  = EPS0 * (1.0 - INH) * (1.0 - CHOLB);
double UPT   = EPSE * KIL * BAI;                // ileal uptake -> portal

double FGFT  = UPT / UPTN;
dxdt_FGF19 = KFGF * (FGFT - FGF19);
double CYPT  = (1.0 + AG) / (1.0 + AG * fmin(FGF19, 1.5)) / (1.0 + KFXR * XS);
dxdt_CYP   = KCYP * (CYPT - CYP);
double SYN   = SYN0 * CYP;

dxdt_BAH = SYN + E * UPT + CLU * SBA - EXCR - SPILL;
dxdt_BAL = EXCR * (1.0 - FPEBD) - KTI * BAL;
dxdt_BAI = KTI * BAL - KIL * BAI;
dxdt_BAC = (1.0 - EPSE) * KIL * BAI - KFEC * BAC;
dxdt_BAS = SPILL + (1.0 - E) * UPT - (CLU + CLR) * SBA;

// ---- 4. ducts, injury, fibrosis -----------------------------------------
dxdt_DPR   = KDR * (DPRM - DPR) - KDL * FIB * DPR;
// Biliary stasis: how far the residual ducts are from normal drainage
// (1 in a normal liver; the same duct deficit that limits bilirubin).
double STAS = pow(DPRN / fmax(DPR, 1e-4), GB);
dxdt_DUCTR = KDU * (INJ * STAS / (STAS + S50) - DUCTR);
dxdt_HSC   = KHA * DUCTR * (1.0 - HSC) - KHD * HSC;
dxdt_FIB   = KFF * SUSC * HSC * (4.0 - FIB) - KFR * FIB;
dxdt_CUMEX = XS;

// ---- 5. bilirubin (shares the ductal bottleneck) -------------------------
double CLB  = CLB0 * pow(fmin(1.0, fmax(DPR, 1e-4) / DPRN), GB) *
              (1.0 - FBF * pow(FIB / 4.0, 2.0)) * (1.0 + 0.05 * UDCA);
double BILT = 0.1 * PB / (CLB + CLBR);           // mg/dL
dxdt_BILI = KBI * (BILT - BILI);

// ---- 6. chemistry and lipids ---------------------------------------------
dxdt_GGTX = KGG * (GGTN + KGGT * pow(fmax(DUCTR, 0.0), GGP) - GGTX);
dxdt_ALTX = KAL * (ALTN + KALT * INJ * (1.0 + 0.3 * RIF) - ALTX);
dxdt_LPX  = KLPX * (INJ - LPX);
double TCHOL = TC0 + KTC * LPX;
dxdt_XAN  = KXF * fmax(0.0, TCHOL - XTHR) * (4.0 - XAN) - KXR * XAN;

// ---- 7. pruritus ---------------------------------------------------------
dxdt_ATX  = KATX * ((1.0 + KATXL * DUCTR) * (1.0 - 0.4 * RIF) - ATX);
double DRV  = ISENS * (WBA * pow(SBA / SBAR, QBA) + WATX * fmax(0.0, ATX - 1.0));
double ITT  = 4.0 * pow(DRV, HI) / (pow(D50, HI) + pow(DRV, HI)) *
              (1.0 - 0.25 * NALT);
dxdt_ITCH = KIT * (ITT - ITCH);

// ---- 8. micellar window, vitamins, growth ----------------------------------
double GUTBA  = EXCR * (1.0 - FPEBD);                       // umol/kg/d to gut
double CDUO   = CDUON * sqrt(GUTBA / 400.0) * (1.0 - CHOLB);
double FATABS = FMIN + (FMAX - FMIN) * CDUO * CDUO / (CMC * CMC + CDUO * CDUO);
double FATN   = FMIN + (FMAX - FMIN) * CDUON * CDUON / (CMC * CMC + CDUON * CDUON);
double FATREL = fmin(1.0, FATABS / FATN + 0.15 * MCT);
double VSUP   = 1.0 + 0.6 * MCT;                            // vitamin supplementation
dxdt_VITD = KVD * (fmin(1.2, FATREL * FATREL * VSUP) - VITD);
dxdt_VITE = KVE * (fmin(1.2, FATREL * FATREL * VSUP) - VITE);
dxdt_VITK = KVK * (fmin(1.2, FATREL * FATREL * VSUP) - VITK);
dxdt_VITA = KVA * (fmin(1.2, FATREL * FATREL * VSUP) - VITA);
dxdt_IGF1 = KIG * (1.0 / (1.0 + KGHR * INJ) - IGF1);
double HTT = HTZG - KHF * (1.0 - FATREL) - KHI * (1.0 - IGF1);
dxdt_HTZ  = KHT * (HTT - HTZ);

// ---- 9. portal hypertension -------------------------------------------------
double PORTP = 5.0 + 3.0 * pow(FIB, 1.5);
dxdt_PLT = KPLT * (PLT0 / (1.0 + pow(PORTP / PPH, 4.0)) - PLT);

// ---- 10. hazards --------------------------------------------------------------
dxdt_HQ = HQ0 * pow(fmax(ITCH, 0.0) / 3.0, NQ) * (1.0 + 0.5 * XAN);
dxdt_HB = HB0 * pow(fmax(BILI, 0.1) / 5.0, NB) * pow(fmax(SBA, 1.0) / 100.0, NS);
dxdt_HP = HP0 * pow(fmax(FIB, 0.0) / 4.0, NP);
dxdt_HD = HC0 * exp(-KCA * AGE) + HV0;

$TABLE
double AGEY  = AGE0 + TIME / 365.25;
double JCAPT = JN * pow(fmax(DPR, 1e-4) / DPRN, GD) * (1.0 + 0.10 * UDCA);
double LD    = BAH / KMH;
double XST   = fmax(0.0, LD - LTH);
double INDT  = XST / (KI50 + XST);
double sBA   = BAS / VDBA;
double EXT   = JCAPT * BAH / (KMH + BAH);
double EPST  = EPS0 * (1.0 - IMAX * RO) * (1.0 - CHOLB);
double UPTT  = EPST * KIL * BAI;
double FEC   = KFEC * BAC;                                   // faecal BA (umol/kg/d)
double URN   = CLR0 * RENF * (1.0 + KREN * INDT) * (1.0 + 0.2 * RIF) * sBA; // urinary
double SYNT  = SYN0 * CYP;
double PHI   = (EXT > 0) ? UPTT / (SYNT + UPTT) : 0;         // enterohepatic share of input
double BLOCK = IMAX * RO;
double GUTT  = EXT * (1.0 - FPEBD);
double CDUOT = CDUON * sqrt(GUTT / 400.0) * (1.0 - CHOLB);
double FATA  = FMIN + (FMAX - FMIN) * CDUOT * CDUOT / (CMC * CMC + CDUOT * CDUOT);
double TCH   = TC0 + KTC * LPX;
double PBOT  = PBOMAX * (1.0 - exp(-PBOK * TIME));
double ITCHR = fmax(0.0, ITCH - PBOT);                       // reported score
double C4    = 20.0 * CYP;                                   // serum 7aC4 surrogate (ng/mL)
double FGFS  = 150.0 * FGF19;                                // serum FGF19 surrogate (pg/mL)
double INR   = 1.0 + 1.2 * fmax(0.0, 1.0 - VITK) + 0.3 * pow(FIB / 4.0, 2.0);
double PORT  = 5.0 + 3.0 * pow(FIB, 1.5);
double HLT   = FQLT * HQ + HB + FPLT * HP;                   // liver transplant
double NLS   = exp(-(HLT + FLD * (HB + HP)));                // native liver survival
double ALEFS = exp(-(HLT + HP + FLD * (HB + HP)));           // free of CEPH, LT, death (GALA)
double EFS   = exp(-(HQ + HB + HP + FPLT * HP + FLD * (HB + HP) + HD)); // Hansen EFS
double SURV  = exp(-(HD + FLD * (HB + HP)));
double DSYSC = DSYS * 1000.0 / 0.6;                          // ng/mL if Vd 0.6 L/kg (illustrative)

$CAPTURE AGEY JCAPT LD sBA EXT FEC URN SYNT PHI BLOCK FATA TCH ITCHR C4 FGFS INR PORT
         HLT NLS ALEFS EFS SURV DSYSC
'

mod_algs <- mcode_cache("algs_v2", algs_code, quiet = TRUE)

yr <- function(x) x * 365.25

# ---------------------------------------------------------------------
#  Fast-state equilibration: hold the slow structural states (DPR, FIB,
#  HSC) fixed and let the bile-acid / chemistry states settle, so that a
#  simulation starts from the quasi-steady state of its own duct
#  capacity instead of a hard-coded vector.
# ---------------------------------------------------------------------
FAST_FREEZE <- list(KDR = 0, KDL = 0, KHA = 0, KHD = 0, KFF = 0, KFR = 0,
                    KHT = 0, HQ0 = 0, HB0 = 0, HP0 = 0, HC0 = 0, HV0 = 0)
HAZ_CMT <- c("HQ", "HB", "HP", "HD", "CUMEX")

algs_init <- function(par = list(), fib = 0, hsc = NULL, htz = NULL, burn = 800) {
  m <- param(mod_algs, modifyList(par, FAST_FREEZE))
  dpr <- if (is.null(par$DPR0)) 0.35 else par$DPR0
  i0 <- list(FIB = fib, HSC = if (is.null(hsc)) min(0.9, fib / 3) else hsc,
             DPR = dpr)
  m <- init(m, i0)
  o <- mrgsim_df(m, end = burn, delta = burn, atol = 1e-10, rtol = 1e-8)
  st <- as.list(o[nrow(o), names(init(mod_algs))])
  for (z in HAZ_CMT) st[[z]] <- 0
  if (!is.null(htz)) st$HTZ <- htz
  st
}

#' Simulate one patient. `par` = parameter list; `dose` = data frame or ev
#' of IBAT-inhibitor doses (ug/kg into DPROX); `init` from algs_init().
algs_sim <- function(par = list(), end = 365, delta = 1, dose = NULL,
                     init = NULL, ...) {
  m <- mod_algs
  if (length(par)) m <- param(m, par)
  if (is.null(init)) init <- algs_init(par)
  m <- init(m, init)
  if (is.null(dose)) {
    mrgsim_df(m, end = end, delta = delta, atol = 1e-9, rtol = 1e-7, ...)
  } else {
    mrgsim_df(m, events = dose, end = end, delta = delta,
              atol = 1e-9, rtol = 1e-7, ...)
  }
}

#' Daily dosing of an IBAT inhibitor
ibat_ev <- function(dose_ugkg, start = 0, days = 168, ii = 1, bid = FALSE) {
  if (bid) {
    ev(amt = dose_ugkg, cmt = "DPROX", time = start, ii = 0.5,
       addl = floor(days / 0.5) - 1)
  } else {
    ev(amt = dose_ugkg, cmt = "DPROX", time = start, ii = ii,
       addl = floor(days / ii) - 1)
  }
}

# Drug definitions.  Odevixibat is the potency reference.  POT for
# maralixibat is set so that 380 ug/kg/d gives ~the same 24-week sBA
# effect as odevixibat 120 ug/kg/d, which is what ICONIC (-96 umol/L at
# week 48) and ASSERT (-90 umol/L at weeks 20-24) jointly show.
DRUGS <- list(
  odevixibat  = list(dose = 120, POT = 1.00, bid = FALSE),
  maralixibat = list(dose = 380, POT = 0.25, bid = FALSE),
  maralixibat_bid = list(dose = 380, POT = 0.25, bid = TRUE)
)

# Typical ALGS trial patient: 5.5 y (ASSERT median), DPR 0.35 (bilirubin
# ~3 mg/dL), whose 24-week odevixibat response is close to the ASSERT mean.
TYPICAL <- list(AGE0 = 5.5, DPR0 = 0.35, DPRM = 0.35, KDR = 0)

# =====================================================================
#  SCENARIOS (typical patient, 24 weeks unless noted)
# =====================================================================
scenario_list <- function() {
  list(
    "Untreated"                       = list(par = list(), dose = NULL),
    "Odevixibat 120 ug/kg/d"          = list(par = list(POT = 1), dose = "odevixibat"),
    "Maralixibat 380 ug/kg/d"         = list(par = list(POT = 0.25), dose = "maralixibat"),
    "Maralixibat 380 ug/kg BID"       = list(par = list(POT = 0.25), dose = "maralixibat_bid"),
    "UDCA 20 mg/kg/d"                 = list(par = list(UDCA = 1), dose = NULL),
    "Cholestyramine"                  = list(par = list(CHOLB = 0.20), dose = NULL),
    "Rifampicin"                      = list(par = list(RIF = 1), dose = NULL),
    "Naltrexone"                      = list(par = list(NALT = 1), dose = NULL),
    "PEBD (surgical diversion)"       = list(par = list(FPEBD = 0.5), dose = NULL),
    "Odevixibat + MCT/vitamins"       = list(par = list(POT = 1, MCT = 1), dose = "odevixibat")
  )
}

run_scenario <- function(name, base = TYPICAL, days = 168, fib = 1.5,
                         delta = 1) {
  s <- scenario_list()[[name]]
  par <- modifyList(base, s$par)
  init <- algs_init(base, fib = fib)
  dose <- NULL
  if (!is.null(s$dose)) {
    d <- DRUGS[[s$dose]]
    dose <- ibat_ev(d$dose, 0, days, bid = d$bid)
  }
  out <- algs_sim(par, end = days, delta = delta, dose = dose, init = init)
  out$scenario <- name
  out
}

run_scenarios <- function(days = 168, base = TYPICAL) {
  bind_rows(lapply(names(scenario_list()), run_scenario, base = base,
                   days = days))
}

scenario_table <- function(days = 168, base = TYPICAL) {
  d <- run_scenarios(days, base)
  d %>% group_by(scenario) %>%
    summarise(sBA_0 = first(sBA), sBA_end = last(sBA),
              sBA_pct = 100 * (last(sBA) / first(sBA) - 1),
              itch_0 = first(ITCH), itch_end = last(ITCH),
              bili_end = last(BILI), ALT_end = last(ALTX),
              chol_end = last(TCH), fat_abs = last(FATA),
              vitD = last(VITD), C4_fold = last(C4) / first(C4),
              faecal_fold = last(FEC) / first(FEC), .groups = "drop") %>%
    mutate(scenario = factor(scenario, names(scenario_list()))) %>%
    arrange(scenario)
}

# =====================================================================
#  STRUCTURAL CHECKS
# =====================================================================
sc00_steady_state <- function() {
  healthy <- list(DPR0 = 1.2, DPRM = 1.2, AGE0 = 5)
  i <- algs_init(healthy, fib = 0, hsc = 0, htz = 0)
  o <- algs_sim(modifyList(healthy, list(HTZG = 0)), end = yr(5), delta = 30,
                init = i)
  st <- c("BAH", "BAS", "CYP", "FGF19", "DPR", "FIB", "HSC", "BILI", "ITCH",
          "GGTX", "ALTX", "LPX", "HTZ")
  drift <- max(abs(unlist(o[nrow(o), st]) - unlist(o[1, st])) /
                 pmax(1, abs(unlist(o[1, st]))))
  # mass balance: synthesis = faecal + urinary loss at steady state
  mb <- (o$FEC[1] + o$URN[1]) / o$SYNT[1]
  a <- algs_init(TYPICAL, fib = 1.5)
  oa <- algs_sim(modifyList(TYPICAL, FAST_FREEZE), end = 365, delta = 365,
                 init = a)
  fst <- c("BAH", "BAS", "CYP", "FGF19", "BILI")
  drifta <- max(abs(unlist(oa[2, fst]) - unlist(oa[1, fst])) /
                  abs(unlist(oa[1, fst])))
  mba <- (oa$FEC[1] + oa$URN[1]) / oa$SYNT[1]
  list(healthy = o[1, c("sBA", "BILI", "ITCH", "GGTX", "ALTX", "TCH", "FATA",
                        "JCAPT", "LD", "PHI")],
       healthy_drift_5y = drift, healthy_mass_balance = mb,
       algs = oa[1, c("sBA", "BILI", "ITCH", "GGTX", "ALTX", "TCH", "FATA",
                      "JCAPT", "LD", "PHI", "C4")],
       algs_fast_drift_1y = drifta, algs_mass_balance = mba)
}

#' Duct-capacity sweep: baseline phenotype and 24-week odevixibat response
duct_sweep <- function(dpr = c(0.08, 0.10, 0.12, 0.15, 0.18, 0.20, 0.25,
                               0.30, 0.40, 0.55, 0.75, 1.0, 1.2),
                       drug = "odevixibat") {
  d <- DRUGS[[drug]]
  bind_rows(lapply(dpr, function(x) {
    b <- list(AGE0 = 5.5, DPR0 = x, DPRM = x, KDR = 0, POT = d$POT)
    i <- algs_init(b, fib = 1)
    o <- algs_sim(b, end = 168, delta = 1, init = i,
                  dose = ibat_ev(d$dose, 0, 168, bid = d$bid))
    w <- o$time >= 140 & o$time <= 168
    data.frame(DPR = x, JCAP_x_syn = o$JCAPT[1] / 12, bili = o$BILI[1],
               sBA_0 = o$sBA[1], sBA_24w = mean(o$sBA[w]),
               pct = 100 * (mean(o$sBA[w]) / o$sBA[1] - 1),
               PHI = o$PHI[1], itch_0 = o$ITCH[1],
               itch_24w = mean(o$ITCH[w]))
  }))
}

# =====================================================================
#  VIRTUAL POPULATION AND NATURAL HISTORY (GALA, ChiLDReN)
# =====================================================================
#  Each virtual child starts at 6 months with a duct:portal-tract ratio
#  DPR0 and a ceiling DPRM it can mature towards (postnatal duct
#  branching / ductular repair).  Individual renal BA clearance, fibrosis
#  susceptibility and itch sensitivity carry the rest of the spread.
VP_PAR <- list(dpr_med = 0.16, dpr_sd = 0.42, gain_med = 3.25, gain_sd = 0.55,
               ren_sd = 0.45, susc_sd = 0.50, isens_sd = 0.20,
               fib0_med = 0.8)

make_vp <- function(n = 400, seed = 11, vp = VP_PAR) {
  set.seed(seed)
  dpr0 <- pmin(0.9, vp$dpr_med * exp(rnorm(n, 0, vp$dpr_sd)))
  gain <- 1 + (vp$gain_med - 1) * exp(rnorm(n, 0, vp$gain_sd))
  data.frame(
    ID    = seq_len(n),
    DPR0  = dpr0,
    DPRM  = pmin(1.2, dpr0 * gain),
    RENF  = exp(rnorm(n, 0, vp$ren_sd)),
    SUSC  = exp(rnorm(n, 0, vp$susc_sd)),
    ISENS = exp(rnorm(n, 0, vp$isens_sd)),
    FIB0  = pmin(2.5, vp$fib0_med * exp(rnorm(n, 0, 0.4)))
  )
}

#' Initial states for a virtual population (fast states equilibrated).
#' Done by one frozen population run rather than per patient.
vp_init <- function(vp, age0 = 0.5, burn = 800) {
  idat <- vp %>% mutate(AGE0 = age0, DPR_0 = DPR0)
  m <- param(mod_algs, FAST_FREEZE)
  i <- init(mod_algs)
  # start every child at its own fibrosis stage, HSC proportional
  idat$FIB_0 <- NULL
  o <- mrgsim_df(m, idata = idat %>% select(ID, AGE0, DPR0, DPRM, RENF, SUSC,
                                             ISENS, DPR_0),
                 end = burn, delta = burn, atol = 1e-9, rtol = 1e-7,
                 carry_out = "ID")
  o <- o[o$time == burn, ]
  st <- o[, c("ID", names(i))]
  st$FIB <- vp$FIB0[match(st$ID, vp$ID)]
  st$HSC <- pmin(0.9, st$FIB / 3)
  for (z in HAZ_CMT) st[[z]] <- 0
  names(st)[-1] <- paste0(names(st)[-1], "_0")
  st
}

#' Simulate the whole virtual population (optionally with dosing data).
vp_sim <- function(vp, end, delta = 30.4375, age0 = 0.5, par = list(),
                   data = NULL, init_df = NULL, obsonly = TRUE) {
  if (is.null(init_df)) init_df <- vp_init(vp, age0)
  idat <- vp %>% select(ID, DPR0, DPRM, RENF, SUSC, ISENS) %>%
    mutate(AGE0 = age0) %>% left_join(init_df, by = "ID")
  m <- mod_algs
  if (length(par)) m <- param(m, par)
  if (is.null(data)) {
    mrgsim_df(m, idata = idat, end = end, delta = delta, atol = 1e-8,
              rtol = 1e-6, carry_out = "ID", obsonly = obsonly)
  } else {
    mrgsim_df(m, data = data, idata = idat, end = end, delta = delta,
              atol = 1e-8, rtol = 1e-6, carry_out = "ID", obsonly = obsonly)
  }
}

#' Natural history to age 18 and the GALA / ChiLDReN summary statistics.
natural_history <- function(vp = make_vp(), par = list()) {
  o <- vp_sim(vp, end = yr(17.5), delta = 30.4375, age0 = 0.5, par = par)
  o$AGEY <- 0.5 + o$time / 365.25
  o
}

#' Rate ratio from expected events / expected person-time (exact for a
#' deterministic cumulative hazard, the population limit of Kaplan-Meier
#' plus Cox with one categorical covariate under proportional hazards).
rate_ratio <- function(S_end, PT, grp, ref) {
  ev <- tapply(1 - S_end, grp, sum); pt <- tapply(PT, grp, sum)
  (ev / pt) / (ev[ref] / pt[ref])
}

gala_summary <- function(nh) {
  at <- function(a) nh %>% group_by(ID) %>%
    slice(which.min(abs(AGEY - a))) %>% ungroup()
  tb612 <- nh %>% filter(AGEY >= 0.5, AGEY <= 1.0) %>% group_by(ID) %>%
    summarise(tb = median(BILI), .groups = "drop")
  strat <- cut(tb612$tb, c(-Inf, 5, 10, Inf), right = FALSE,
               labels = c("<5", "5-10", ">=10"))
  pt <- nh %>% group_by(ID) %>% arrange(time) %>%
    summarise(pt_lt = sum(exp(-HLT) * 30.4375) / 365.25,
              pt_ce = sum(exp(-(HP)) * 30.4375) / 365.25,
              S_lt = exp(-last(HLT)), S_ce = exp(-last(HP)),
              nls18 = last(NLS), .groups = "drop")
  hr_lt <- rate_ratio(pt$S_lt, pt$pt_lt, strat, "<5")
  hr_ce <- rate_ratio(pt$S_ce, pt$pt_ce, strat, "<5")
  # survivors-weighted cross-sectional medians (ChiLDReN: native-liver
  # participants only), weighting each child by P(native liver)
  wmed <- function(x, w) { o <- order(x); x <- x[o]; w <- cumsum(w[o]) / sum(w)
                           x[which(w >= 0.5)[1]] }
  a1 <- nh %>% filter(AGEY < 1); a13 <- nh %>% filter(AGEY >= 13)
  list(
    NLS = sapply(c(5, 10, 18), function(a) 100 * mean(at(a)$NLS)),
    ALE = sapply(c(10, 18), function(a) 100 * (1 - mean(at(a)$ALEFS))),
    HR_LT = hr_lt, HR_CEPH = hr_ce,
    NLS18_TBlt5 = 100 * mean(pt$nls18[strat == "<5"]),
    share_TB = 100 * table(strat) / length(strat),
    TB_med_lt1 = wmed(a1$BILI, a1$NLS), TB_med_ge13 = wmed(a13$BILI, a13$NLS),
    GGT_med_lt1 = wmed(a1$GGTX, a1$NLS), GGT_med_ge13 = wmed(a13$GGTX, a13$NLS),
    sBA_TB_r = with(at(3), cor(log(sBA), log(BILI))),
    perez = local({
      sb <- nh %>% filter(AGEY >= 0.5, AGEY <= 1.0) %>% group_by(ID) %>%
        summarise(sb = median(sBA), .groups = "drop")
      hi <- sb$ID[sb$sb > 102]; n7 <- at(7)
      c(hi = 100 * mean(n7$NLS[n7$ID %in% hi]), lo = 100 * mean(n7$NLS[!n7$ID %in% hi]),
        share_hi = 100 * length(hi) / nrow(sb),
        ratio = log(mean(n7$NLS[n7$ID %in% hi])) / log(mean(n7$NLS[!n7$ID %in% hi])))
    }),
    sBA_TB_r_lin = with(at(3), cor(sBA, BILI)),
    HTZ_mean = sapply(c(2, 5, 10, 15), function(a) {
      x <- at(a); weighted.mean(x$HTZ, x$NLS) }),
    HTZ_slope_per10 = with(at(5), 10 * coef(lm(HTZ ~ BILI))[2]),
    CEPH_by18 = 100 * mean(1 - exp(-at(18)$HP)),
    TB_q = quantile(tb612$tb, c(0.1, 0.25, 0.5, 0.75, 0.9))
  )
}

# =====================================================================
#  VIRTUAL TRIALS
# =====================================================================
#  Patients are drawn from the natural-history population at a random
#  age, screened on the state the model gives them at that age, and then
#  treated.  This means the trial baseline (sBA, itch, bilirubin) is a
#  model output, not an input.

#' Screen the natural-history population at trial entry
trial_population <- function(n_screen = 900, seed = 21, age_lo = 1,
                             age_hi = 17, age_med = 5.5, sba_min = 100,
                             itch_min = 2.0, tb_max = 15, nh_par = list()) {
  vp <- make_vp(n_screen, seed)
  set.seed(seed + 1)
  # entry age: log-normal around the trial median, truncated
  age <- pmin(age_hi, pmax(age_lo, age_med * exp(rnorm(n_screen, 0, 0.55))))
  nh <- vp_sim(vp, end = yr(17), delta = 30.4375, age0 = 0.5, par = nh_par)
  nh$AGEY <- 0.5 + nh$time / 365.25
  ent <- nh %>% mutate(entry = age[ID]) %>% group_by(ID) %>%
    slice(which.min(abs(AGEY - entry))) %>% ungroup()
  ok <- ent$sBA >= sba_min & ent$ITCH >= itch_min & ent$BILI <= tb_max &
        runif(nrow(ent)) < ent$NLS                    # alive with native liver
  ok <- ok %in% TRUE
  list(vp = vp[ok, ], entry = ent[ok, ], all_entry = ent)
}

#' State of the selected patients at trial entry -> init data frame
entry_init <- function(tp) {
  i <- names(init(mod_algs))
  st <- tp$entry[, c("ID", i)]
  for (z in HAZ_CMT) st[[z]] <- 0
  names(st)[-1] <- paste0(names(st)[-1], "_0")
  st
}

#' Build a dosing data set: arm = drug name or "placebo"
trial_doses <- function(ids, drug, days, start = 0) {
  if (is.null(drug)) return(NULL)
  d <- DRUGS[[drug]]
  e <- ibat_ev(d$dose, start, days, bid = d$bid)
  as.data.frame(ev_rep(e, ids))
}

run_arm <- function(tp, ids, drug, days, par = list(), delta = 7,
                    tstop = NULL, pbo = 0) {
  vp <- tp$vp[tp$vp$ID %in% ids, ]
  ini <- entry_init(tp); ini <- ini[ini$ID %in% ids, ]
  age <- tp$entry$AGEY[match(vp$ID, tp$entry$ID)]
  idat <- vp %>% select(ID, DPR0, DPRM, RENF, SUSC, ISENS) %>%
    mutate(AGE0 = age, PBOMAX = pbo) %>% left_join(ini, by = "ID")
  pr <- modifyList(par, if (!is.null(drug)) list(POT = DRUGS[[drug]]$POT) else list())
  m <- mod_algs
  if (length(pr)) m <- param(m, pr)
  dat <- if (!is.null(drug)) trial_doses(ids, drug, if (is.null(tstop)) days else tstop)
         else NULL
  o <- if (is.null(dat)) {
    mrgsim_df(m, idata = idat, end = days, delta = delta, atol = 1e-8,
              rtol = 1e-6, carry_out = "ID")
  } else {
    mrgsim_df(m, data = dat, idata = idat, end = days, delta = delta,
              atol = 1e-8, rtol = 1e-6, carry_out = "ID", obsonly = TRUE)
  }
  o
}

wmean <- function(o, col, lo, hi) {
  o %>% filter(time >= lo, time <= hi) %>% group_by(ID) %>%
    summarise(v = mean(.data[[col]]), .groups = "drop")
}

chg <- function(o, col, lo, hi) {
  b <- o %>% filter(time == 0) %>% select(ID, b = all_of(col))
  w <- wmean(o, col, lo, hi)
  left_join(b, w, by = "ID") %>% mutate(d = v - b)
}

#' ASSERT: odevixibat 120 ug/kg/d vs placebo, 24 weeks, 2:1
#' Entry: genetically confirmed ALGS, significant pruritus, elevated sBA.
trial_assert <- function(tp = trial_population(), pbo = 0.8, seed = 5) {
  set.seed(seed)
  ids <- tp$vp$ID
  drug_ids <- sample(ids, round(length(ids) * 2 / 3))
  pbo_ids <- setdiff(ids, drug_ids)
  od <- run_arm(tp, drug_ids, "odevixibat", 168, pbo = pbo)
  op <- run_arm(tp, pbo_ids, NULL, 168, pbo = pbo)
  s_d <- chg(od, "sBA", 140, 168); s_p <- chg(op, "sBA", 140, 168)
  i_d <- chg(od, "ITCHR", 147, 168); i_p <- chg(op, "ITCHR", 147, 168)
  list(n = c(drug = length(drug_ids), placebo = length(pbo_ids)),
       sBA_base = c(mean(s_d$b), mean(s_p$b)),
       sBA_end = c(mean(s_d$v), mean(s_p$v)),
       sBA_chg = c(mean(s_d$d), mean(s_p$d)),
       sBA_diff = mean(s_d$d) - mean(s_p$d),
       itch_base = c(mean(i_d$b), mean(i_p$b)),
       itch_chg = c(mean(i_d$d), mean(i_p$d)),
       itch_diff = mean(i_d$d) - mean(i_p$d),
       sBA_resp50 = 100 * mean(s_d$v <= 0.5 * s_d$b),
       bili_chg = mean(chg(od, "BILI", 140, 168)$d),
       c4_fold = mean(wmean(od, "C4", 140, 168)$v) / mean(od$C4[od$time == 0]),
       age_med = median(tp$entry$AGEY), tb_base = mean(tp$entry$BILI),
       od = od, op = op)
}

#' ICONIC: maralixibat 380 ug/kg/d open-label 18 wk, 4-wk randomised
#' withdrawal (weeks 18-22) to placebo or continued drug, then open
#' label to week 48.
trial_iconic <- function(tp = trial_population(seed = 31, age_med = 5.4,
                                               n_screen = 700),
                         pbo = 0.8, seed = 7) {
  set.seed(seed)
  ids <- tp$vp$ID
  wd <- sample(ids, round(length(ids) / 2)); cont <- setdiff(ids, wd)
  d <- DRUGS$maralixibat
  # continued drug: 48 weeks of daily dosing
  oc <- run_arm(tp, cont, "maralixibat", 336, pbo = pbo, delta = 1)
  # withdrawal arm: doses days 0-125 and 154-335
  vp <- tp$vp[tp$vp$ID %in% wd, ]
  e1 <- ibat_ev(d$dose, 0, 126); e2 <- ibat_ev(d$dose, 154, 182)
  dat <- as.data.frame(ev_rep(c(e1, e2), wd))
  ini <- entry_init(tp); ini <- ini[ini$ID %in% wd, ]
  idat <- vp %>% select(ID, DPR0, DPRM, RENF, SUSC, ISENS) %>%
    mutate(AGE0 = tp$entry$AGEY[match(ID, tp$entry$ID)], PBOMAX = pbo) %>%
    left_join(ini, by = "ID")
  ow <- mrgsim_df(param(mod_algs, POT = d$POT), data = dat, idata = idat,
                  end = 336, delta = 1, atol = 1e-8, rtol = 1e-6,
                  carry_out = "ID", obsonly = TRUE)
  all <- bind_rows(oc, ow)
  s48 <- chg(all, "sBA", 329, 336); i48 <- chg(all, "ITCHR", 308, 336)
  # RWD: change from week 18 to week 22
  rw <- function(o, col) {
    a <- o %>% filter(time == 126) %>% select(ID, a = all_of(col))
    b <- o %>% filter(time == 154) %>% select(ID, b = all_of(col))
    mean(left_join(a, b, by = "ID") %>% mutate(d = b - a) %>% pull(d))
  }
  list(n = length(ids), sBA_base = mean(s48$b),
       sBA_wk48 = mean(s48$d), itch_wk48 = mean(i48$d),
       rwd_sBA_pbo = rw(ow, "sBA"), rwd_sBA_cont = rw(oc, "sBA"),
       rwd_itch_pbo = rw(ow, "ITCHR"), rwd_itch_cont = rw(oc, "ITCHR"),
       rwd_diff = rw(oc, "sBA") - rw(ow, "sBA"), oc = oc, ow = ow)
}

#' ITCH (Shneider 2018): maralixibat 70/140/280 ug/kg/d vs placebo, 13 wk
trial_itch <- function(tp = trial_population(seed = 41, n_screen = 700),
                       pbo = 0.6, seed = 9) {
  set.seed(seed)
  ids <- sample(tp$vp$ID)
  g <- split(ids, rep(1:4, length.out = length(ids)))
  res <- lapply(seq_along(c(0, 70, 140, 280)), function(k) {
    dose <- c(0, 70, 140, 280)[k]
    if (dose == 0) {
      o <- run_arm(tp, g[[k]], NULL, 91, pbo = pbo)
    } else {
      DRUGS$tmp <<- list(dose = dose, POT = DRUGS$maralixibat$POT, bid = FALSE)
      o <- run_arm(tp, g[[k]], "tmp", 91, pbo = pbo)
    }
    c(dose = dose, itch = mean(chg(o, "ITCHR", 84, 91)$d),
      sBA = mean(chg(o, "sBA", 84, 91)$d),
      sBA_pct = 100 * mean(chg(o, "sBA", 84, 91)$d / chg(o, "sBA", 84, 91)$b))
  })
  DRUGS$tmp <<- NULL
  r <- as.data.frame(do.call(rbind, res))
  r$itch_vs_pbo <- r$itch - r$itch[1]; r$sBA_vs_pbo <- r$sBA - r$sBA[1]
  r
}

#' Maralixibat vs natural history, event-free survival over 6 years
#' (Hansen 2024: HR 0.305).  Same virtual patients, treated or not.
trial_efs <- function(tp = trial_population(seed = 51, n_screen = 900),
                      years = 6) {
  ids <- tp$vp$ID; days <- yr(years)
  # ICONIC/long-term extension dosing: 380 ug/kg once daily, BID from year 1
  vp <- tp$vp
  ini <- entry_init(tp)
  idat <- vp %>% select(ID, DPR0, DPRM, RENF, SUSC, ISENS) %>%
    mutate(AGE0 = tp$entry$AGEY[match(ID, tp$entry$ID)]) %>%
    left_join(ini, by = "ID")
  d <- DRUGS$maralixibat
  e <- c(ibat_ev(d$dose, 0, 365), ibat_ev(d$dose, 365, days - 365, bid = TRUE))
  dat <- as.data.frame(ev_rep(e, ids))
  m <- param(mod_algs, POT = d$POT)
  ot <- mrgsim_df(m, data = dat, idata = idat, end = days, delta = 30.4375,
                  atol = 1e-8, rtol = 1e-6, carry_out = "ID", obsonly = TRUE)
  on <- mrgsim_df(m, idata = idat, end = days, delta = 30.4375, atol = 1e-8,
                  rtol = 1e-6, carry_out = "ID")
  summ <- function(o) o %>% group_by(ID) %>%
    summarise(S = last(EFS), pt = sum(EFS) * 30.4375 / 365.25,
              nls = last(NLS), .groups = "drop")
  st <- summ(ot); sn <- summ(on)
  hr <- (sum(1 - st$S) / sum(st$pt)) / (sum(1 - sn$S) / sum(sn$pt))
  # same, but without the itch-driven component (bile-acid exposure only)
  list(n = length(ids), EFS_treated = 100 * mean(st$S),
       EFS_untreated = 100 * mean(sn$S), HR = hr,
       NLS_treated = 100 * mean(st$nls), NLS_untreated = 100 * mean(sn$nls),
       ot = ot, on = on)
}

#' PEBD in ALGS (Wang 2017, ChiLDReN): bilirubin, cholesterol, ALT,
#' pruritus 12-24 months after surgery, in patients with severe disease.
trial_pebd <- function(tp = trial_population(seed = 61, n_screen = 900,
                                             sba_min = 150, itch_min = 2.8)) {
  ids <- tp$vp$ID
  on <- run_arm(tp, ids, NULL, 730, par = list(FPEBD = 0.5), delta = 30)
  b <- on %>% filter(time == 0); e <- on %>% filter(time >= 365, time <= 730) %>%
    group_by(ID) %>% summarise(across(c(BILI, TCH, ALTX, ITCH), mean))
  list(n = length(ids), bili = c(mean(b$BILI), mean(e$BILI)),
       chol = c(mean(b$TCH), mean(e$TCH)),
       ALT = c(mean(b$ALTX), mean(e$ALTX)),
       severe_itch = c(100 * mean(b$ITCH >= 3), 100 * mean(e$ITCH >= 3)))
}

# =====================================================================
#  CALIBRATION TABLE
# =====================================================================
calibration_table <- function(write = TRUE, file = "algs_calibration.csv") {
  t0 <- Sys.time()
  ss <- sc00_steady_state()
  vp <- make_vp(500)
  nh <- natural_history(vp)
  g  <- gala_summary(nh)
  tp <- trial_population()
  a  <- trial_assert(tp)
  ic <- trial_iconic()
  it <- trial_itch()
  ef <- trial_efs()
  pe <- trial_pebd()
  sw <- duct_sweep()
  sc <- scenario_table()
  row <- function(group, target, model, obs, lo, hi, use, source) {
    data.frame(group = group, target = target, model = signif(model, 3),
               observed = obs, lo = lo, hi = hi,
               within = ifelse(model >= lo & model <= hi, "yes", "no"),
               use = use, source = source, stringsAsFactors = FALSE)
  }
  odx <- sc %>% filter(scenario == "Odevixibat 120 ug/kg/d")
  chx <- sc %>% filter(scenario == "Cholestyramine")
  unt <- sc %>% filter(scenario == "Untreated")
  tab <- bind_rows(
    row("structural", "Healthy liver: max drift of 13 states over 5 y (relative, absolute below 1)",
        ss$healthy_drift_5y, "0 (fixed point)", 0, 1e-4, "structural", "-"),
    row("structural", "Healthy liver: (faecal + urinary BA) / synthesis",
        ss$healthy_mass_balance, "1", 0.999, 1.001, "structural", "-"),
    row("structural", "ALGS typical patient, slow states frozen: fast-state drift over 1 y",
        ss$algs_fast_drift_1y, "0", 0, 1e-3, "structural", "-"),
    row("physiology", "Healthy serum bile acid (umol/L)", ss$healthy$sBA,
        "<10 (fasting 1-5)", 1, 8, "lit", "Angelin 1982; Hofmann 2008"),
    row("physiology", "Healthy total bilirubin (mg/dL)", ss$healthy$BILI,
        "0.3-1.0", 0.3, 1.0, "lit", "-"),
    row("physiology", "Healthy pruritus score (0-4)", ss$healthy$ITCH, "0",
        0, 0.1, "structural", "-"),
    row("physiology", "Healthy enterohepatic share of hepatocyte BA input",
        ss$healthy$PHI, "~0.95-0.98 (pool recycled 20-50x per synthesis)",
        0.93, 0.99, "lit", "Hofmann 2008"),
    row("natural history", "GALA native liver survival at 10 y (%)", g$NLS[2],
        "54.4", 48, 61, "cal", "Vandriel 2023"),
    row("natural history", "GALA native liver survival at 18 y (%)", g$NLS[3],
        "40.3", 34, 47, "cal", "Vandriel 2023"),
    row("natural history", "GALA adverse liver event (CEPH, LT, death) by 10 y (%)",
        g$ALE[1], "51.5", 45, 58, "cal", "Vandriel 2023"),
    row("natural history", "GALA adverse liver event by 18 y (%)", g$ALE[2],
        "66.0", 59, 73, "cal", "Vandriel 2023"),
    row("natural history", "GALA LT hazard ratio, TB 5-10 vs <5 mg/dL at 6-12 mo",
        g$HR_LT[2], "4.8 (2.4-9.7)", 2.4, 9.7, "cal", "Vandriel 2023"),
    row("natural history", "GALA LT hazard ratio, TB >=10 vs <5 mg/dL at 6-12 mo",
        g$HR_LT[3], "15.6 (8.7-28.2)", 8.7, 28.2, "cal", "Vandriel 2023"),
    row("natural history", "GALA CEPH hazard ratio, TB 5-10 vs <5",
        g$HR_CEPH[2], "4.1 (1.6-10.8)", 1.6, 10.8, "pred", "Vandriel 2023"),
    row("natural history", "GALA CEPH hazard ratio, TB >=10 vs <5",
        g$HR_CEPH[3], "8.0 (3.4-18.4)", 3.4, 18.4, "pred", "Vandriel 2023"),
    row("natural history", "GALA NLS at 18 y if TB <5 mg/dL at 6-12 mo (%)",
        g$NLS18_TBlt5, "79", 70, 88, "pred", "Vandriel 2023"),
    row("natural history", "ChiLDReN median bilirubin <1 y (mg/dL)",
        g$TB_med_lt1, "6.9", 4.5, 9.5, "cal", "Kamath 2020"),
    row("natural history", "ChiLDReN median bilirubin >=13 y, native liver (mg/dL)",
        g$TB_med_ge13, "1.3", 0.8, 2.5, "cal", "Kamath 2020"),
    row("natural history", "ChiLDReN median GGT <1 y (U/L)", g$GGT_med_lt1,
        "612", 400, 850, "cal", "Kamath 2020"),
    row("natural history", "ChiLDReN median GGT >=13 y (U/L)", g$GGT_med_ge13,
        "268", 150, 400, "pred", "Kamath 2020"),
    row("natural history", "ChiLDReN height z, mean over ages 2-15",
        mean(g$HTZ_mean), "< -1.0 at all ages", -2.2, -1.0, "pred", "Kamath 2020"),
    row("natural history", "ChiLDReN height z change per +10 mg/dL bilirubin",
        g$HTZ_slope_per10, "-0.10 (P=0.03)", -0.5, -0.03, "pred", "Kamath 2020"),
    row("natural history", "GALA correlation of sBA with bilirubin (r)",
        g$sBA_TB_r_lin, "0.47", 0.3, 0.65, "pred", "Perez 2025"),
    row("natural history", "Perez: NLS 7 y, first-year sBA >102 vs <=102 (ratio of cumulative hazards)",
        g$perez[["ratio"]], "2.2 (67.2 % vs 83.5 %)", 1.5, 3.2, "cal", "Perez 2025"),
    row("ASSERT", "Baseline sBA, trial population (umol/L)", mean(a$sBA_base),
        "237 / 246", 180, 300, "pred", "Ovchinsky 2024"),
    row("ASSERT", "Odevixibat: sBA change, wk 20-24 (umol/L)", a$sBA_chg[1],
        "-90 (-133 to -48)", -133, -48, "cal", "Ovchinsky 2024"),
    row("ASSERT", "Placebo: sBA change (umol/L)", a$sBA_chg[2],
        "+22 (-35 to 80)", -35, 80, "pred", "Ovchinsky 2024"),
    row("ASSERT", "sBA difference vs placebo (umol/L)", a$sBA_diff,
        "-113 (-179 to -47)", -179, -47, "cal", "Ovchinsky 2024"),
    row("ASSERT", "Baseline scratching/itch score", mean(a$itch_base),
        "2.8 / 3.0", 2.4, 3.3, "pred", "Ovchinsky 2024"),
    row("ASSERT", "Odevixibat: itch change wk 21-24", a$itch_chg[1],
        "-1.7 (-2.0 to -1.3)", -2.0, -1.3, "cal", "Ovchinsky 2024"),
    row("ASSERT", "Placebo: itch change", a$itch_chg[2], "-0.8 (-1.3 to -0.3)",
        -1.3, -0.3, "cal", "Ovchinsky 2024"),
    row("ASSERT", "Itch difference vs placebo", a$itch_diff, "-0.9 (-1.4 to -0.3)",
        -1.4, -0.3, "cal", "Ovchinsky 2024"),
    row("ICONIC", "Maralixibat: sBA change baseline to wk 48 (umol/L)",
        ic$sBA_wk48, "-96 (-162 to -31)", -162, -31, "pred", "Gonzales 2021"),
    row("ICONIC", "Maralixibat: pruritus change to wk 48 (open label)",
        ic$itch_wk48, "-1.6 (-2.1 to -1.1)", -2.1, -1.1, "pred", "Gonzales 2021"),
    row("ICONIC", "RWD: sBA rise on switch to placebo, wk 18-22 (umol/L)",
        ic$rwd_sBA_pbo, "+94 (23 to 164)", 23, 164, "pred", "Gonzales 2021"),
    row("ICONIC", "RWD: pruritus rise on switch to placebo",
        ic$rwd_itch_pbo, "+1.7 (1.2 to 2.2)", 1.2, 2.2, "pred", "Gonzales 2021"),
    row("ICONIC", "RWD: sBA difference continued vs placebo (umol/L)",
        ic$rwd_diff, "-117 (-232 to -2)", -232, -2, "pred", "Gonzales 2021"),
    row("ITCH", "Maralixibat 140 + 280 ug/kg/d vs placebo: ItchRO diff, wk 13",
        mean(it$itch_vs_pbo[3:4]), "-0.47 (-1.14 to 0.20)", -1.14, 0.20, "pred",
        "Shneider 2018"),
    row("ITCH", "Maralixibat 70 ug/kg/d vs placebo: ItchRO diff",
        it$itch_vs_pbo[2], "-0.89 (-1.70 to -0.08)", -1.70, -0.08, "pred",
        "Shneider 2018"),
    row("EFS", "Maralixibat 6 y vs natural history: EFS hazard ratio",
        ef$HR, "0.305 (0.189-0.491)", 0.189, 0.491, "pred", "Hansen 2024"),
    row("PEBD", "PEBD in ALGS: bilirubin change 12-24 mo (mg/dL)",
        pe$bili[2] - pe$bili[1], "no significant fall", -1.5, 1.0, "pred",
        "Wang 2017"),
    row("PEBD", "PEBD in ALGS: cholesterol change (%)",
        100 * (pe$chol[2] / pe$chol[1] - 1), "-34 (695 -> 457)", -50, -18,
        "pred", "Wang 2017"),
    row("PEBD", "PEBD in ALGS: ALT change (%)",
        100 * (pe$ALT[2] / pe$ALT[1] - 1), "+43 (182 -> 260)", 10, 80, "pred",
        "Wang 2017"),
    row("PEBD", "PEBD in ALGS: severe pruritus after surgery (%)",
        pe$severe_itch[2], "9 (from 100)", 0, 25, "pred", "Wang 2017"),
    row("pharmacology", "Odevixibat 24 wk: bilirubin change, typical patient (mg/dL)",
        odx$bili_end - unt$bili_end, "no meaningful change (ICONIC, real-world)",
        -0.3, 0.3, "pred", "Gonzales 2021; Himes 2024"),
    row("pharmacology", "ASSERT drug arm: serum C4 (BA synthesis) fold-change at wk 24",
        a$c4_fold, ">1 (synthesis derepressed)", 1.1, 4, "pred",
        "Al-Dury 2018; Kamath 2020 (Liver Int)"),
    row("pharmacology", "Cholestyramine vs odevixibat: fat absorption (typical patient)",
        chx$fat_abs - odx$fat_abs, "sequestrant lowers micellar BA; IBATi does not",
        -0.5, -0.02, "assumption", "Hofmann 1964; Carey 1970")
  )
  attr(tab, "elapsed") <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  attr(tab, "objects") <- list(ss = ss, g = g, a = a, ic = ic, it = it,
                               ef = ef, pe = pe, sw = sw, sc = sc)
  if (write) write.csv(tab, file, row.names = FALSE)
  tab
}

# =====================================================================
#  RUN AS SCRIPT
# =====================================================================
if (sys.nframe() == 0L && !interactive()) {
  options(width = 160)
  cat("\n== Steady state ==\n"); str(sc00_steady_state())
  cat("\n== Scenarios: typical patient (5.5 y, DPR 0.35, F1.5), 24 weeks ==\n")
  print(as.data.frame(scenario_table()), digits = 3)
  cat("\n== Duct-capacity sweep, odevixibat 120 ug/kg/d ==\n")
  print(duct_sweep(), digits = 3)
  cat("\n== Calibration ==\n")
  tab <- calibration_table(file = file.path(
    if (dir.exists("alagille-syndrome")) "alagille-syndrome" else ".",
    "algs_calibration.csv"))
  print(tab[, c("group", "target", "model", "observed", "within")], right = FALSE)
  cat(sprintf("\n%d/%d targets within range (%.0f s)\n",
              sum(tab$within == "yes"), nrow(tab), attr(tab, "elapsed")))
}
