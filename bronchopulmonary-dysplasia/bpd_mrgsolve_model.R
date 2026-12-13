## =============================================================================
##  Bronchopulmonary Dysplasia (BPD) — QSP model v2.0 (mrgsolve)
##  기관지폐이형성증 QSP 모델 v2.0
## =============================================================================
##  Rebuilt 2026-12-13 during the scheduled validation (see
##  bpd_validation_report.md). v1 did not parse (multi-line @annotated
##  descriptions) or compile (two `double d` declarations in $ODE); once patched
##  its default birth weight gave a 34-week infant 18 kg, an un-normalised PVR
##  gave a healthy 28-week infant 16 % "mortality", and any-BPD was 100 % in its
##  own virtual population. v2 keeps v1's central idea and rebuilds the rest.
##
##  CENTRAL IDEA (kept from v1). Alveolarisation is a developmental programme
##  on the postmenstrual-age (PMA) clock. The septation drive S_dev(PMA) is a
##  two-sided Gaussian; the surface an uninjured infant would have,
##     ALV_ideal(PMA) = AMAX - (AMAX - A20) * exp(-r * PHI(PMA)),
##  is known in closed form (PHI = integral of S_dev). Injury does not mainly
##  destroy alveoli: it closes a multiplicative growth gate
##     G = VEGF^WV * IGF^WI * RA^WR * NO^WN / (1 + AG_T*TGF) * (1 - AG_GR*GR_systemic)
##  with G = 1 in a healthy, vitamin-A-replete infant, so an uninjured infant
##  follows ALV_ideal exactly (structural check S1). The surface that the
##  programme was scheduled to build and did not is counted in LOSTW.
##
##  WHAT IS NEW IN v2
##   * Time = days of postnatal life; PMA = GA + t/7. PK amounts are per kg
##     body weight (mg/kg, umol/kg), so doses are given as label mg/kg events.
##   * Real neonatal PK where a source exists: caffeine (Lee 1997 clearance,
##     Charles 2008 volume), dexamethasone (Lugo 1996, GA-dependent),
##     azithromycin (Merchan 2015, 2-compartment), vitamin A (IM depot ->
##     body pool -> RBP-limited plasma retinol, Tyson 1999 retinol data).
##   * One respiratory-need index RN drives support (SUP), invasive
##     ventilation (MV), FiO2, oxygen days and the BPD read-out, so "BPD at
##     36 weeks" is a threshold on the same quantity the clinician escalates on.
##   * Inflammation, TGF-beta, oxidant and gate states are relative to the
##     healthy infant (0 or 1), so the uninjured infant is at rest.
##   * Mortality = immaturity hazard (GA-dependent, early) + respiratory
##     failure + hypoxaemia + pulmonary hypertension + sepsis.
##   * A virtual-trial layer (bpd_vpop, bpd_trial) runs each trial on its own
##     population, paired treated vs control, and reports the trial endpoints
##     as expectations (death, BPD among survivors, death or BPD, survival
##     without BPD, moderate/severe BPD).
##
##  Parameter tags: [LIT] literature value (bpd_references.md), [FIT Cn] fitted
##  in bpd_fit.R to calibration target Cn, [ASSUMED] structural choice.
##
##  Files: bpd_fit.R (fit, writes bpd_fit.csv), bpd_validation.R (held-out
##  checks, writes bpd_calibration.csv), bpd_shiny_app.R, bpd_shiny_test.R.
##
##  Research / teaching model. NOT for clinical decisions.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

.bpd_dir <- local({
  d <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL)
  if (is.null(d) || !file.exists(file.path(d, "bpd_mrgsolve_model.R"))) d <- getwd()
  d
})

bpd_code <- '
$PROB BPD QSP v2.0 - developmental-window growth gate, respiratory-need loop,
neonatal PK, virtual trials. Time unit: day of postnatal life.

$GLOBAL
#define BPD_SQRT2     1.41421356237309505
#define BPD_SQRT_PI_2 1.25331413731550025
double bpd_gint(double a, double b, double m, double w) {
  return w * BPD_SQRT_PI_2 * (erf((b - m) / (w * BPD_SQRT2)) - erf((a - m) / (w * BPD_SQRT2)));
}
// integral of the two-sided Gaussian septation drive from PMA 20 to p (weeks)
double bpd_phi(double p, double pk, double wl, double wr) {
  if (p <= 20.0) return 0.0;
  if (p <= pk) return bpd_gint(20.0, p, pk, wl);
  return bpd_gint(20.0, pk, pk, wl) + bpd_gint(pk, p, pk, wr);
}
double bpd_plogis(double x) { return 1.0 / (1.0 + exp(-x)); }
double bpd_pos(double x) { return x > 0.0 ? x : 0.0; }

$PARAM @annotated
GA       : 25.0   : Gestational age at birth (weeks) [patient]
BW       : 0.75   : Birth weight (kg) [patient]
CHORIO   : 0      : Histologic chorioamnionitis (0/1) [patient]
ANS      : 1      : Complete antenatal corticosteroid course (0/1) [patient]
MALE     : 1      : Male sex (0/1) [patient]
IUGR     : 0      : Growth restriction (0/1) [patient]
UREA0    : 0      : Airway Ureaplasma colonisation at birth (0/1) [patient]
PDA0     : 1      : Haemodynamically significant PDA (0/1) [patient]
PDA_TC   : 21     : Day of spontaneous PDA closure [patient]
ETAL     : 0      : Lung injury susceptibility random effect (log scale) [patient]
ETAA     : 0      : Apnoea severity random effect (log scale) [patient]
ETAD     : 0      : Mortality frailty random effect (log scale) [patient]
ETAR     : 0      : Retinol-binding capacity random effect (log scale) [patient]
PMAPK    : 32.0   : PMA of peak septation drive (weeks) [ASSUMED; Schittny 2017]
SDW_L    : 6.0    : Rising-limb width of S_dev (weeks) [ASSUMED]
SDW_R    : 14.0   : Falling-limb width of S_dev (weeks) [ASSUMED]
AMAX     : 4.0    : Asymptotic alveolar surface (1 = healthy 36-wk lung) [ASSUMED]
A20      : 0.02   : Alveolar surface at PMA 20 wk [ASSUMED]
KALV     : 0.2826 : Programme constant (ALV_ideal = 1 at PMA 36) [derived]
KDEG     : 0.004  : Protease-driven surface loss per unit NEU (1/d) [ASSUMED]
LISA     : 0      : Less-invasive surfactant, no delivery-room intubation (0/1) [care]
VTV      : 0      : Volume-targeted ventilation (0/1) [care]
SPO2LO   : 0      : Low SpO2 target 85-89 % (0/1; 0 = 91-95 %) [care]
SURF     : 1      : Exogenous surfactant (0/1) [care]
NUTR     : 0      : Enhanced early protein-energy intake (0/1) [care]
FLUID    : 0      : Liberal fluid index (0-1) [care]
INO_PPM  : 0      : Inhaled NO (ppm) during INO_T0-INO_T1 [care]
INO_T0   : 999    : Day iNO starts [care]
INO_T1   : 999    : Day iNO stops [care]
FURO_T0  : 999    : Day furosemide starts [care]
FURO_T1  : 999    : Day furosemide stops [care]
PDA_TX   : 999    : Day of pharmacological PDA closure [care]
SEP_T0   : 999    : Day a late-onset sepsis episode starts [care]
SEP_DUR  : 7      : Sepsis episode duration (d) [care]
IMM_P50  : 30.0   : PMA at which immaturity-related respiratory need halves (wk) [ASSUMED; CAP PPV end]
IMM_S    : 1.3    : Width of immaturity decline (wk) [ASSUMED]
RDS_MAX  : 1.2    : Surfactant-deficiency load at birth for the most immature [ASSUMED]
KRDS     : 0.35   : Resolution rate of surfactant deficiency (1/d) [ASSUMED; RDS resolves in 3-7 d]
KR       : 1.0    : Weight of RDS in respiratory need [ASSUMED]
KD       : 2.0    : Weight of alveolar-capillary deficit in respiratory need [ASSUMED]
KF       : 0.5    : Weight of septal fibrosis in respiratory need [ASSUMED]
KE       : 1.0    : Weight of excess lung water in respiratory need [ASSUMED]
KI       : 0.3    : Weight of active inflammation in respiratory need [ASSUMED]
RES      : 0.344  : Respiratory need tolerated on room air (BPD threshold) [FIT C3]
SIGB     : 0.10   : Spread of the BPD threshold between infants and units [ASSUMED]
KFIO     : 1.09   : Steepness of FiO2 above the threshold (per unit need) [FIT C9]
THPP     : 0.95   : Respiratory need above which positive pressure is needed [ASSUMED]
THMV     : 1.7    : Drive at half-probability of invasive ventilation [ASSUMED]
SMV      : 0.12   : Steepness of the ventilation decision [ASSUMED]
LISA_D   : 0.25   : Higher intubation threshold under a LISA/CPAP strategy [ASSUMED]
HYS      : 0.3    : Ventilator dependence, extubation needs drive this far below the intubation threshold [ASSUMED]
TAU_SUP  : 0.5    : Clinician lag for support intensity (d) [ASSUMED]
TAU_MV   : 1.5    : Clinician lag for intubation/extubation (d) [ASSUMED]
AP_P50   : 33.0   : PMA at which apnoea of prematurity halves (wk) [ASSUMED]
AP_S     : 1.5    : Width of apnoea maturation (wk) [ASSUMED]
WAP      : 1.0    : Weight of apnoea in the ventilation decision [ASSUMED]
KVILI    : 0.7     : Ventilator-induced injury gain [ASSUMED]
NV       : 1.5    : Power on support intensity in VILI [ASSUMED]
FNIV     : 0.08   : Relative injury of non-invasive support [ASSUMED]
EFF_VTV  : 0.5    : Fractional VILI reduction by volume targeting [FIT C5]
KOX      : 0.3    : Hyperoxic injury gain [ASSUMED]
NOX      : 1.2    : Power on excess FiO2 [ASSUMED]
AOX0     : 1.5    : Mature antioxidant capacity [ASSUMED]
AOXPMA   : 31.0   : PMA of half antioxidant maturation (wk) [ASSUMED]
BANDF    : 0.85   : FiO2 multiplier on the low SpO2 target [ASSUMED]
KCHO     : 1.2    : Peak antenatal inflammatory hit (chorioamnionitis) [ASSUMED]
TCHO     : 7.0    : Decay time of the antenatal hit (d) [ASSUMED]
KURE     : 0.25   : Injury per unit Ureaplasma burden [ASSUMED]
KSEP     : 1.0    : Injury per sepsis episode [ASSUMED]
KPDA     : 0.0    : Injury per unit PDA shunt [ASSUMED 0; closure trials null]
I50      : 3.0    : Injury drive at half-maximal inflammation [ASSUMED]
KINF     : 1.0    : Inflammation relaxation rate (1/d) [ASSUMED]
KNEU     : 0.6    : Neutrophil/protease relaxation (1/d) [ASSUMED]
KTGF     : 0.3    : TGF-beta relaxation (1/d) [ASSUMED]
WTM      : 0.5    : Mechanical share of TGF-beta activation [ASSUMED]
KOXS     : 2.0    : Oxidant relaxation (1/d) [ASSUMED]
TAU_V    : 2.0    : VEGF turnover (d) [ASSUMED]
TAU_I    : 3.0    : IGF-1 axis turnover (d) [ASSUMED]
TAU_R    : 3.0    : Retinoate signalling turnover (d) [ASSUMED]
AV_I     : 1.0    : Inflammatory suppression of VEGF [ASSUMED; Bhatt 2001]
AV_O     : 0.6    : Oxidant suppression of VEGF [ASSUMED]
AI_I     : 0.6    : Inflammatory suppression of IGF-1 [ASSUMED; Hellstrom]
AI_GR    : 0.4    : Glucocorticoid suppression of IGF-1 [ASSUMED]
AN_O     : 0.7    : Oxidant uncoupling of eNOS [ASSUMED]
WV       : 0.35   : Gate weight VEGF [ASSUMED]
WI       : 0.25   : Gate weight IGF-1 [ASSUMED]
WN       : 0.15   : Gate weight NO-cGMP [ASSUMED]
WR       : 0.25   : Gate weight retinoate [FIT C8]
AG_T     : 1.5    : TGF-beta arrest of septation [ASSUMED]
AG_GR    : 0.25   : Systemic glucocorticoid antiproliferative effect on the gate (Emax) [ASSUMED; Lok 2024]
KFIB     : 0.04   : Septal fibrosis gain (1/d) [ASSUMED]
KFIBO    : 0.04   : Septal fibrosis resolution (1/d) [ASSUMED]
KED      : 0.5    : Lung water accumulation gain (1/d) [ASSUMED]
KEDO     : 1.0    : Lung water clearance (1/d) [ASSUMED]
FURO_E   : 0.6    : Fractional increase in lung-water clearance by furosemide [ASSUMED]
KVR      : 0.05   : Vascular remodelling gain (1/d) [ASSUMED]
KVRO     : 0.03   : Vascular remodelling regression (1/d) [ASSUMED]
INO_EC50 : 8      : iNO ppm at half-maximal effect [ASSUMED]
INO_EMAX : 0.5    : Maximal iNO effect on NO-cGMP signalling [ASSUMED]
H0       : 0.0506 : Immaturity death hazard at GA 24 (1/d) [FIT C1]
BGA      : 0.51   : Decline of immaturity hazard per week of GA [FIT C2]
TH0      : 7.0    : Decay time of immaturity hazard (d) [ASSUMED]
HRESP    : 0.004  : Hazard per unit respiratory need above 1.2 (1/d) [ASSUMED]
HHX      : 0.002  : Hazard per unit hypoxaemia burden (1/d) [FIT C7]
HPH      : 0.002  : Hazard per unit PVR above 2 (1/d) [ASSUMED]
HSEP     : 0.01   : Hazard during sepsis (1/d) [ASSUMED]
GR0      : 0.0145 : Maximal fractional weight gain (1/d) [ASSUMED; Ehrenkranz 2006]
WL0      : 0.03   : Peak early fractional weight loss (1/d) [ASSUMED]
TWL      : 3.0    : Decay of early weight loss (d) [ASSUMED]
AW_GR    : 0.35   : Glucocorticoid suppression of weight gain [ASSUMED]
AW_I     : 0.3    : Inflammatory suppression of weight gain [ASSUMED]
AW_CAF   : 0.25   : Transient caffeine suppression of weight gain (Emax) [ASSUMED; CAP]
CAF_KA   : 24     : Caffeine absorption (1/d) [ASSUMED]
CAF_V    : 0.84   : Caffeine volume (L/kg) [LIT Charles 2008]
CAF_CLW  : 0.00399: Caffeine CL weight term (L/h per kg) [LIT Lee 1997]
CAF_CLP  : 0.000128: Caffeine CL postnatal-age term (L/h per day) [LIT Lee 1997]
CAF_EC50 : 5.0    : Caffeine conc. at half-maximal apnoea effect (mg/L) [ASSUMED]
CAF_EMAX : 0.8    : Maximal fractional apnoea reduction by caffeine [FIT C4]
DEX_CL1  : 2.43   : Dexamethasone CL, GA < 27 wk (L/kg/d) [LIT Lugo 1996]
DEX_V1   : 1.26   : Dexamethasone V, GA < 27 wk (L/kg) [LIT Lugo 1996]
DEX_CL2  : 10.9   : Dexamethasone CL, GA > 27 wk (L/kg/d) [LIT Lugo 1996]
DEX_V2   : 2.19   : Dexamethasone V, GA > 27 wk (L/kg) [LIT Lugo 1996]
HC_CL    : 6.0    : Hydrocortisone CL (L/kg/d) [ASSUMED; 1 mg/kg/d adds ~17 ug/dL]
HC_V     : 1.0    : Hydrocortisone V (L/kg) [ASSUMED]
HC_POT   : 0.04   : Hydrocortisone GR potency relative to dexamethasone [LIT 1:25]
BUD_POT  : 2.0    : Budesonide GR potency relative to dexamethasone [ASSUMED]
BUD_FDEP : 0.10   : Inhaled budesonide lung deposition fraction [ASSUMED]
BUD_VL   : 0.025  : Lung tissue volume (L/kg) [ASSUMED]
BUD_KLS  : 5.5    : Lung-to-systemic budesonide transfer (1/d) [ASSUMED]
BUD_CL   : 29     : Budesonide systemic CL (L/kg/d) [ASSUMED; adult]
BUD_V    : 3.0    : Budesonide systemic V (L/kg) [ASSUMED]
GR_EC50  : 0.004  : Dex-equivalent mg/L at half-maximal GR occupancy, ~10 nM [ASSUMED]
GR_EMAXR : 0.8    : Emax of GR transrepression of lung inflammation [ASSUMED]
GR_ECOMP : 0.6    : Emax of GR effect on respiratory need, compliance and extubation [FIT C6]
VA_KA    : 0.3    : IM vitamin A absorption (1/d) [ASSUMED]
VA_KEL   : 0.05   : Body retinol pool turnover (1/d) [ASSUMED]
VA_DIET  : 0.05   : Baseline retinol intake (umol/kg/d) [ASSUMED]
RET_MAX  : 0.88   : Plasma retinol ceiling set by RBP (umol/L) [ASSUMED; Tyson 1999 retinol shares]
RET_S50  : 0.275  : Body pool at half the ceiling (umol/kg) [ASSUMED; baseline 0.69 umol/L]
KM_RA    : 0.5    : Plasma retinol at half-maximal RAR signalling (umol/L) [ASSUMED]
CREF     : 0.88   : Plasma retinol of a vitamin-A-replete infant (RA = 1) (umol/L) [ASSUMED]
AZ_CL    : 0.15   : Azithromycin CL (L/h/kg^0.75) [LIT Merchan 2015]
AZ_V1    : 1.88   : Azithromycin central V (L/kg) [LIT Merchan 2015]
AZ_Q     : 1.79   : Azithromycin intercompartmental CL (L/h/kg^0.75) [LIT Merchan 2015]
AZ_V2    : 13.0   : Azithromycin peripheral V (L/kg) [LIT Merchan 2015]
AZ_EC50  : 0.10   : Azithromycin conc. at half-maximal Ureaplasma kill (mg/L) [ASSUMED]
AZ_KILL  : 3.0    : Maximal Ureaplasma kill rate (1/d) [ASSUMED]
AZ_AI    : 0.0    : Non-antimicrobial anti-inflammatory effect of azithromycin [ASSUMED 0]
U_GROW   : 0.15   : Ureaplasma net growth rate (1/d) [ASSUMED]

$CMT @annotated
CAFG  : Caffeine base, gut (mg/kg)
CAFC  : Caffeine base, central (mg/kg)
DEX   : Dexamethasone, central (mg/kg)
HC    : Hydrocortisone, central (mg/kg)
BUDA  : Inhaled budesonide, device dose (mg)
BUDL  : Budesonide in lung (mg/kg)
BUDS  : Budesonide, systemic (mg/kg)
VAD   : Vitamin A IM depot (thousand IU)
VAS   : Body retinol pool (umol/kg)
AZ1   : Azithromycin, central (mg/kg)
AZ2   : Azithromycin, peripheral (mg/kg)
INF   : Lung inflammation (NF-kB / IL-1beta composite; 0 = healthy)
NEU   : Airway neutrophil / protease burden (0 = healthy)
TGF   : Active TGF-beta (0 = healthy)
OX    : Oxidant burden (0 = healthy)
VEGF  : VEGF signalling (1 = healthy)
IGF   : IGF-1 axis (1 = healthy for PMA)
RA    : Retinoate signalling (1 = vitamin-A replete)
ALV   : Alveolar surface (1 = healthy 36-wk lung)
CAP   : Microvascular density (1 = healthy 36-wk lung)
FIB   : Septal fibrosis (0 = none)
EDM   : Excess lung water (0 = none)
RDS   : Surfactant deficiency / atelectasis load
SUP   : Respiratory support intensity (tracks need RN)
MV    : Probability of invasive ventilation
UREA  : Ureaplasma burden (0-1)
VREM  : Pulmonary vascular remodelling (0 = none)
WT    : Body weight (kg)
LOSTW : Lost developmental window (surface not built)
VDAYS : Cumulative invasive-ventilation days
O2D   : Cumulative supplemental-oxygen days
PPD   : Cumulative positive-pressure days
CUMH  : Cumulative death hazard
DEXEQ : Cumulative systemic dexamethasone-equivalent exposure (mg/kg)

$MAIN
double phi_ga = bpd_phi(GA, PMAPK, SDW_L, SDW_R);
double r_prog = KALV / bpd_phi(36.0, PMAPK, SDW_L, SDW_R);
double alv_b  = AMAX - (AMAX - A20) * exp(-r_prog * phi_ga);
ALV_0  = alv_b;
CAP_0  = alv_b;
VEGF_0 = 1.0;
IGF_0  = (IUGR > 0.5) ? 0.8 : 1.0;
double vas0 = VA_DIET / VA_KEL;
double cret0 = RET_MAX * exp(ETAR) * vas0 / (RET_S50 + vas0);
RA_0   = (cret0 / (KM_RA + cret0)) / (CREF / (KM_RA + CREF));
VAS_0  = vas0;
INF_0  = 0.35 * CHORIO;
NEU_0  = 0.35 * CHORIO;
TGF_0  = 0.20 * CHORIO;
RDS_0  = RDS_MAX * bpd_plogis((29.0 - GA) / 1.5) * (1.0 - 0.35 * ANS) * ((SURF > 0.5) ? 0.6 : 1.0);
double imm0 = bpd_plogis((IMM_P50 - GA) / IMM_S);
SUP_0  = imm0 + KR * RDS_0;
MV_0   = (LISA > 0.5) ? 0.0 : 1.0;
UREA_0 = (UREA0 > 0.5) ? 0.5 : 0.0;
WT_0   = BW;
F_BUDA = 1.0;

$ODE
double PMA  = GA + SOLVERTIME / 7.0;
double wt   = (WT > 0.3) ? WT : 0.3;
double r_p  = KALV / bpd_phi(36.0, PMAPK, SDW_L, SDW_R);
double zS   = (PMA - PMAPK) / ((PMA < PMAPK) ? SDW_L : SDW_R);
double SDEV = exp(-0.5 * zS * zS);
double AID  = AMAX - (AMAX - A20) * exp(-r_p * bpd_phi(PMA, PMAPK, SDW_L, SDW_R));

// ---- PK: concentrations ----------------------------------------------------
double cafcl = 24.0 * (CAF_CLW + CAF_CLP * SOLVERTIME / wt);       // L/kg/d
double Ccaf  = CAFC / CAF_V;
double fga   = bpd_plogis((GA - 27.0) / 0.5);
double dexcl = DEX_CL1 + (DEX_CL2 - DEX_CL1) * fga;
double dexv  = DEX_V1 + (DEX_V2 - DEX_V1) * fga;
double Cdex  = DEX / dexv;
double Chc   = HC / HC_V;
double Cbl   = BUDL / BUD_VL;
double Cbs   = BUDS / BUD_V;
double azcl  = 24.0 * AZ_CL * pow(wt, -0.25);
double azq   = 24.0 * AZ_Q * pow(wt, -0.25);
double Caz   = AZ1 / AZ_V1;
double Cret  = RET_MAX * exp(ETAR) * VAS / (RET_S50 + VAS);

double DXs  = Cdex + HC_POT * Chc + BUD_POT * Cbs;
double DXl  = DXs + BUD_POT * Cbl;
double GRs  = DXs / (GR_EC50 + DXs);
double GRl  = DXl / (GR_EC50 + DXl);
double Etr  = GR_EMAXR * GRl;
double Ecmp = GR_ECOMP * GRl;
double Ecaf = CAF_EMAX * Ccaf / (CAF_EC50 + Ccaf);
double ino  = (SOLVERTIME >= INO_T0 && SOLVERTIME < INO_T1) ? INO_PPM : 0.0;
double Eino = INO_EMAX * ino / (INO_EC50 + ino);
double Efur = (SOLVERTIME >= FURO_T0 && SOLVERTIME < FURO_T1) ? FURO_E : 0.0;
double Eaz  = AZ_KILL * Caz / (AZ_EC50 + Caz);

// ---- respiratory need, support, FiO2 --------------------------------------
double ra  = ALV / AID; if (ra < 1e-3) ra = 1e-3;
double rc  = CAP / AID; if (rc < 1e-3) rc = 1e-3;
double DEF = bpd_pos(1.0 - pow(ra, 0.6) * pow(rc, 0.4));
double IMM = bpd_plogis((IMM_P50 - PMA) / IMM_S);
double RN  = (IMM + KR * RDS + KD * DEF + KF * FIB + KE * EDM + KI * INF) * (1.0 - Ecmp);
double APN = exp(ETAA) * bpd_plogis((AP_P50 - PMA) / AP_S) * (1.0 - Ecaf);
double thmv = THMV + LISA_D * LISA - HYS * MV;
double mvt = bpd_plogis((SUP + WAP * APN - thmv) / SMV);
double FiO2 = 0.21 + 0.79 * (1.0 - exp(-KFIO * bpd_pos(SUP - RES)));
if (SPO2LO > 0.5) FiO2 = 0.21 + (FiO2 - 0.21) * BANDF;

// ---- injury drive ------------------------------------------------------------
double eL   = exp(ETAL);
double VILI = KVILI * eL * pow(bpd_pos(SUP), NV) * (MV * (1.0 - EFF_VTV * VTV) + FNIV * (1.0 - MV));
double aox  = AOX0 * bpd_plogis((PMA - AOXPMA) / 2.5);
double fex  = (FiO2 - 0.21) / 0.79;
double OXI  = KOX * eL * pow(bpd_pos(fex), NOX) / (1.0 + aox);
double pda  = (PDA0 > 0.5 && SOLVERTIME >= 1.0 && SOLVERTIME < PDA_TC && SOLVERTIME < PDA_TX) ? 1.0 : 0.0;
double sep  = (SOLVERTIME >= SEP_T0 && SOLVERTIME < SEP_T0 + SEP_DUR) ? 1.0 : 0.0;
double ante = KCHO * CHORIO * exp(-SOLVERTIME / TCHO);
double INJ  = VILI + OXI + ante + KURE * UREA + KSEP * sep + KPDA * pda;

// ---- inflammation -----------------------------------------------------------
double inft = INJ / (I50 + INJ) * (1.0 - Etr) * (1.0 - AZ_AI * ((Caz > 0.01) ? 1.0 : 0.0));
dxdt_INF = KINF * (inft - INF);
dxdt_NEU = KNEU * (INF - NEU);
dxdt_TGF = KTGF * (WTM * VILI / (I50 + VILI) + (1.0 - WTM) * INF - TGF);
dxdt_OX  = KOXS * (OXI / (I50 + OXI) + 0.3 * NEU - OX);

// ---- growth gate --------------------------------------------------------------
double vegft = 1.0 / (1.0 + AV_I * INF + AV_O * OX);
double igft  = ((IUGR > 0.5) ? 0.8 : 1.0) * (1.0 + 0.10 * NUTR) * (1.0 - AI_GR * GRs) / (1.0 + AI_I * INF);
double rat   = (Cret / (KM_RA + Cret)) / (CREF / (KM_RA + CREF));
dxdt_VEGF = (vegft - VEGF) / TAU_V;
dxdt_IGF  = (igft - IGF) / TAU_I;
dxdt_RA   = (rat - RA) / TAU_R;
double NOF = (1.0 + Eino) / (1.0 + AN_O * OX);
double v_e = (VEGF > 1e-4) ? VEGF : 1e-4;
double i_e = (IGF  > 1e-4) ? IGF  : 1e-4;
double r_e = (RA   > 1e-4) ? RA   : 1e-4;
double G  = exp(WV * log(v_e) + WI * log(i_e) + WR * log(r_e) + WN * log(NOF))
            / (1.0 + AG_T * TGF) * (1.0 - AG_GR * GRs);
double Gv = exp(0.5 * log(v_e) + 0.3 * log(NOF) + 0.2 * log(i_e)) * (1.0 - AG_GR * GRs);

// ---- structure ---------------------------------------------------------------
double head  = r_p * SDEV / 7.0 * (AMAX - ALV);
double headc = r_p * SDEV / 7.0 * (AMAX - CAP);
dxdt_ALV   = head * G - KDEG * NEU * ALV;
dxdt_CAP   = headc * Gv - 0.6 * KDEG * NEU * CAP;
dxdt_LOSTW = head * bpd_pos(1.0 - G);
dxdt_FIB   = KFIB * TGF - KFIBO * FIB;
dxdt_EDM   = KED * (0.2 * pda + 0.5 * INF + 0.4 * FLUID) - KEDO * EDM * (1.0 + Efur);
dxdt_RDS   = -KRDS * RDS;
dxdt_SUP   = (RN - SUP) / TAU_SUP;
dxdt_MV    = (mvt - MV) / TAU_MV;

// ---- Ureaplasma, pulmonary vascular -----------------------------------------
dxdt_UREA = U_GROW * UREA * (1.0 - UREA) - Eaz * UREA;
double HX  = SPO2LO + 0.3 * APN;
double PVR = pow(1.0 / rc, 1.2) * (1.0 + VREM) / (1.0 + 0.5 * Eino);
dxdt_VREM = KVR * (HX + 0.5 * OX + bpd_pos(1.0 - rc)) - KVRO * VREM;

// ---- PK ODEs -------------------------------------------------------------------
dxdt_CAFG = -CAF_KA * CAFG;
dxdt_CAFC =  CAF_KA * CAFG - cafcl * Ccaf;
dxdt_DEX  = -dexcl * Cdex;
dxdt_HC   = -HC_CL * Chc;
dxdt_BUDA = -50.0 * BUDA;
dxdt_BUDL =  50.0 * BUDA * BUD_FDEP / BW - BUD_KLS * BUDL;
dxdt_BUDS =  BUD_KLS * BUDL - BUD_CL * Cbs;
dxdt_VAD  = -VA_KA * VAD;
dxdt_VAS  =  VA_KA * VAD * 1.047 / BW + VA_DIET - VA_KEL * VAS;
dxdt_AZ1  = -azcl * Caz - azq * Caz + azq * AZ2 / AZ_V2;
dxdt_AZ2  =  azq * Caz - azq * AZ2 / AZ_V2;

// ---- body weight and accumulators --------------------------------------------
double gr = GR0 * (1.0 + 0.08 * NUTR) * (1.0 - AW_GR * GRs) * (1.0 - AW_I * INF)
            * (1.0 - AW_CAF * Ccaf / (CAF_EC50 + Ccaf) * exp(-SOLVERTIME / 21.0));
dxdt_WT    = WT * (gr - WL0 * exp(-SOLVERTIME / TWL));
dxdt_VDAYS = MV;
dxdt_O2D   = bpd_plogis((FiO2 - 0.215) / 0.003);
dxdt_PPD   = bpd_plogis((SUP + WAP * APN - THPP) / 0.03);
double hz  = H0 * exp(-BGA * (GA - 24.0)) * exp(ETAD) * exp(-SOLVERTIME / TH0)
             + HRESP * bpd_pos(RN - 1.2) + HHX * HX + HPH * bpd_pos(PVR - 2.0) + HSEP * sep;
dxdt_CUMH  = hz;
dxdt_DEXEQ = dexcl * Cdex + HC_POT * HC_CL * Chc + BUD_POT * BUD_CL * Cbs;

$TABLE
double PMAo = GA + TIME / 7.0;
double r_o  = KALV / bpd_phi(36.0, PMAPK, SDW_L, SDW_R);
double ALV_ID = AMAX - (AMAX - A20) * exp(-r_o * bpd_phi(PMAo, PMAPK, SDW_L, SDW_R));
double zo   = (PMAo - PMAPK) / ((PMAo < PMAPK) ? SDW_L : SDW_R);
double SDEVo = exp(-0.5 * zo * zo);
double ALV_PCT = 100.0 * ALV / ALV_ID;
double CAP_PCT = 100.0 * CAP / ALV_ID;
double FIO2 = 0.21 + 0.79 * (1.0 - exp(-KFIO * bpd_pos(SUP - RES)));
if (SPO2LO > 0.5) FIO2 = 0.21 + (FIO2 - 0.21) * BANDF;
double PSURV = exp(-CUMH);
double PBPD  = bpd_plogis((SUP - RES) / SIGB);
double PMOD  = bpd_plogis((SUP - RES - 0.121 / KFIO) / SIGB);
double rco = CAP / ALV_ID; if (rco < 1e-3) rco = 1e-3;
double ino_o = (TIME >= INO_T0 && TIME < INO_T1) ? INO_PPM : 0.0;
double PVRo = pow(1.0 / rco, 1.2) * (1.0 + VREM) / (1.0 + 0.5 * INO_EMAX * ino_o / (INO_EC50 + ino_o));
double fga_o = 1.0 / (1.0 + exp(-(GA - 27.0) / 0.5));
double Ccaf_o = CAFC / CAF_V;
double Cdex_o = DEX / (DEX_V1 + (DEX_V2 - DEX_V1) * fga_o);
double Chc_o  = HC / HC_V;
double Cbl_o  = BUDL / BUD_VL;
double Cbs_o  = BUDS / BUD_V;
double Caz_o  = AZ1 / AZ_V1;
double Cret_o = RET_MAX * exp(ETAR) * VAS / (RET_S50 + VAS);
double DXl_o  = Cdex_o + HC_POT * Chc_o + BUD_POT * (Cbs_o + Cbl_o);
double DXs_o  = Cdex_o + HC_POT * Chc_o + BUD_POT * Cbs_o;
double GRl_o  = DXl_o / (GR_EC50 + DXl_o);
double GRs_o  = DXs_o / (GR_EC50 + DXs_o);
double APNo = exp(ETAA) / (1.0 + exp(-(AP_P50 - PMAo) / AP_S)) * (1.0 - CAF_EMAX * Ccaf_o / (CAF_EC50 + Ccaf_o));
double PPDRV = SUP + WAP * APNo;

$CAPTURE PMAo ALV_ID SDEVo ALV_PCT CAP_PCT FIO2 PSURV PBPD PMOD PVRo Ccaf_o Cdex_o Chc_o Cbl_o Cbs_o Caz_o Cret_o GRl_o GRs_o APNo PPDRV
'

.bpd_build <- function() {
  mcode("bpd_qsp_v2", bpd_code, soloc = file.path(tempdir(), "bpd_v2"), quiet = TRUE)
}
mod <- .bpd_build()

## ----------------------------------------------------------------------------
## Fitted parameters (bpd_fit.R writes bpd_fit.csv; the model reads it)
## ----------------------------------------------------------------------------
bpd_fitted <- local({
  f <- file.path(.bpd_dir, "bpd_fit.csv")
  if (file.exists(f)) { x <- read.csv(f); setNames(as.list(x$value), x$param) } else list()
})
if (length(bpd_fitted)) mod <- param(mod, bpd_fitted)

## ============================================================================
## Dosing regimens (event objects; amounts per kg unless stated)
## ============================================================================
## Caffeine is dosed as caffeine BASE (citrate mg/kg x 0.5).
bpd_ev <- list(
  none = NULL,
  ## CAP: caffeine citrate 20 mg/kg load, 5 mg/kg/d (Schmidt 2006); median start day 3
  caffeine = function(t0 = 3, ld = 20, md = 5, days = 63)
    ev(time = t0, amt = 0.5 * ld, cmt = "CAFG") +
    ev(time = t0 + 1, amt = 0.5 * md, cmt = "CAFG", ii = 1, addl = days - 1),
  ## PREMILOC: hydrocortisone 0.5 mg/kg q12h d0-6, then 0.5 mg/kg/d x 3 (Baud 2016)
  hc_premiloc = function(t0 = 0.5)
    ev(time = t0, amt = 0.5, cmt = "HC", ii = 0.5, addl = 13) +
    ev(time = t0 + 7, amt = 0.5, cmt = "HC", ii = 1, addl = 2),
  ## DART: dexamethasone 0.15/0.10/0.05/0.02 mg/kg/d for 3/3/2/2 d, in 2 doses (Doyle 2006)
  dex_dart = function(t0 = 23) {
    s <- c(rep(0.15, 3), rep(0.10, 3), rep(0.05, 2), rep(0.02, 2))
    as.ev(data.frame(time = t0 + rep(0:9, each = 2) + rep(c(0, 0.5), 10),
                     amt = rep(s / 2, each = 2), cmt = "DEX", evid = 1))
  },
  ## early high-dose dexamethasone, Yeh-type: 0.5/0.25/0.10/0.05 mg/kg/d, 3 d each, from day 1
  dex_early = function(t0 = 1) {
    s <- c(rep(0.5, 3), rep(0.25, 3), rep(0.10, 3), rep(0.05, 3))
    as.ev(data.frame(time = t0 + rep(0:11, each = 2) + rep(c(0, 0.5), 12),
                     amt = rep(s / 2, each = 2), cmt = "DEX", evid = 1))
  },
  ## Watterberg 2022: HC 4 mg/kg/d x2, 2 x3, 1 x3, 0.5 x2 (q6h-q12h; given as daily totals in 2 doses)
  hc_late = function(t0 = 18) {
    s <- c(4, 4, 2, 2, 2, 1, 1, 1, 0.5, 0.5)
    as.ev(data.frame(time = t0 + rep(0:9, each = 2) + rep(c(0, 0.5), 10),
                     amt = rep(s / 2, each = 2), cmt = "HC", evid = 1))
  },
  ## SToP-BPD: HC 5 mg/kg/d x7, 3.75 x5, 2.5 x3, 1.25 x7 (22 d, 72.5 mg/kg; Onland 2019)
  hc_stop = function(t0 = 10) {
    s <- c(rep(5, 7), rep(3.75, 5), rep(2.5, 3), rep(1.25, 7))
    as.ev(data.frame(time = t0 + rep(0:21, each = 2) + rep(c(0, 0.5), 22),
                     amt = rep(s / 2, each = 2), cmt = "HC", evid = 1))
  },
  ## intratracheal budesonide 0.25 mg/kg in surfactant (Yeh 2016 / PLUSS); n doses q8h
  bud_it = function(t0 = 0.1, n = 1) ev(time = t0, amt = 0.25, cmt = "BUDL", ii = 1/3, addl = n - 1),
  ## NEUROSIS: inhaled budesonide 400 ug q12h d0-13, then 200 ug q12h to day 'days' (device dose, mg)
  bud_inh = function(t0 = 0.5, days = 49)
    ev(time = t0, amt = 0.4, cmt = "BUDA", ii = 0.5, addl = 27) +
    ev(time = t0 + 14, amt = 0.2, cmt = "BUDA", ii = 0.5, addl = 2 * (days - 14) - 1),
  ## Tyson 1999: vitamin A 5000 IU IM Mon/Wed/Fri for 4 weeks (12 doses), from day 2 (thousand IU)
  vitA = function(t0 = 2) as.ev(data.frame(time = t0 + c(0, 2, 4, 7, 9, 11, 14, 16, 18, 21, 23, 25),
                                           amt = 5, cmt = "VAD", evid = 1)),
  ## AZTEC: azithromycin 20 mg/kg/d x3 then 10 mg/kg/d x7, IV, from day 1 (Lowe 2024)
  azi_aztec = function(t0 = 1)
    ev(time = t0, amt = 20, cmt = "AZ1", ii = 1, addl = 2) +
    ev(time = t0 + 3, amt = 10, cmt = "AZ1", ii = 1, addl = 6),
  ## Ballard 2011: azithromycin 10 mg/kg/d x7 then 5 mg/kg/d to 6 weeks
  azi_ballard = function(t0 = 1)
    ev(time = t0, amt = 10, cmt = "AZ1", ii = 1, addl = 6) +
    ev(time = t0 + 7, amt = 5, cmt = "AZ1", ii = 1, addl = 34)
)

## ============================================================================
## Virtual population
## ============================================================================
#' Generate a virtual preterm population.
#' GA is drawn from a truncated normal and rounded to whole days, so the day
#' of 36 weeks PMA is an integer. Birth weight follows a GA growth curve
#' (0.65 kg at 24 wk, +13 %/wk; Fenton-like) with 15 % log-normal spread.
bpd_vpop <- function(n = 200, seed = 1, ga_mean = 26, ga_sd = 1.4, ga_min = 23, ga_max = 28.86,
                     bw_max = Inf, p_chorio = 0.40, p_ans = 0.85, p_urea = 0.35, p_pda = 0.45,
                     om_l = 0.6, om_a = 0.4, om_d = 0.7, om_r = 0.3) {
  set.seed(seed)
  ga <- numeric(0)
  while (length(ga) < n) {
    x <- rnorm(4 * n, ga_mean, ga_sd)
    ga <- c(ga, x[x >= ga_min & x <= ga_max])
  }
  ga <- round(ga[1:n] * 7) / 7
  bw <- 0.65 * exp(0.13 * (ga - 24)) * exp(rnorm(n, 0, 0.15))
  bw <- pmin(bw, bw_max)
  data.frame(ID = seq_len(n), GA = ga, BW = bw,
             CHORIO = rbinom(n, 1, p_chorio), ANS = rbinom(n, 1, p_ans),
             MALE = rbinom(n, 1, 0.5), IUGR = as.integer(bw < 0.75 * 0.65 * exp(0.13 * (ga - 24))),
             UREA0 = rbinom(n, 1, p_urea), PDA0 = rbinom(n, 1, p_pda),
             PDA_TC = round(runif(n, 7, 35)),
             ETAL = rnorm(n, 0, om_l), ETAA = rnorm(n, 0, om_a), ETAD = rnorm(n, 0, om_d),
             ETAR = rnorm(n, 0, om_r))
}

## ============================================================================
## Simulation helpers
## ============================================================================
#' Simulate a population under one arm. `arm` = list(par = list(...), ev = ev or NULL)
#' Returns the full daily output (obsonly).
bpd_sim_pop <- function(pop, arm = list(), tend = NULL, delta = 1, m = mod) {
  if (is.null(tend)) tend <- ceiling(max((36 - pop$GA) * 7)) + 1
  mm <- m
  if (length(arm$par)) mm <- param(mm, arm$par)
  out <- if (is.null(arm$ev)) {
    mrgsim(mm, idata = pop, end = tend, delta = delta, obsonly = TRUE,
           atol = 1e-8, rtol = 1e-6, maxsteps = 50000, output = "df")
  } else {
    mrgsim(mm, idata = pop, events = arm$ev, end = tend, delta = delta, obsonly = TRUE,
           atol = 1e-8, rtol = 1e-6, maxsteps = 50000, output = "df")
  }
  out
}

#' One row per infant at a given PMA (default 36 weeks) or at a given day.
bpd_at <- function(sim, pop, pma = 36, day = NULL) {
  t <- if (is.null(day)) round((pma - pop$GA) * 7) else rep(day, nrow(pop))
  key <- data.frame(ID = pop$ID, time = t)
  r <- merge(key, sim, by = c("ID", "time"), all.x = TRUE, sort = FALSE)
  r[order(r$ID), ]
}

#' Trial endpoints (expectations over the virtual population)
bpd_endpoints <- function(r36) {
  S <- r36$PSURV; Pb <- r36$PBPD; Pm <- r36$PMOD
  c(death = mean(1 - S),
    bpd_surv = sum(S * Pb) / sum(S),
    modsev_surv = sum(S * Pm) / sum(S),
    death_or_bpd = mean(1 - S + S * Pb),
    death_or_modsev = mean(1 - S + S * Pm),
    surv_no_bpd = mean(S * (1 - Pb)),
    surv_no_modsev = mean(S * (1 - Pm)),
    vent_days = mean(r36$VDAYS), o2_days = mean(r36$O2D), pp_days = mean(r36$PPD),
    alv_pct = mean(r36$ALV_PCT), lostw = mean(r36$LOSTW), wt36 = mean(r36$WT),
    dexeq = mean(r36$DEXEQ))
}

#' Run a paired two-arm virtual trial: same infants, control vs treated arm.
#' `enrol` optionally selects infants by their control-arm state on day `enrol_day`
#' (e.g. still ventilated), mirroring trials that enrolled ventilator-dependent infants.
bpd_trial <- function(pop, ctl = list(), trt = list(), enrol = NULL, enrol_day = NULL, m = mod) {
  sc <- bpd_sim_pop(pop, ctl, m = m)
  st <- bpd_sim_pop(pop, trt, m = m)
  keep <- rep(TRUE, nrow(pop))
  if (!is.null(enrol)) {
    e <- bpd_at(sc, pop, day = enrol_day)
    keep <- enrol(e)
    if (sum(keep) < 5) warning("fewer than 5 infants enrolled")
  }
  p2 <- pop[keep, ]
  rc <- bpd_at(sc[sc$ID %in% p2$ID, ], p2)
  rt <- bpd_at(st[st$ID %in% p2$ID, ], p2)
  list(ctl = bpd_endpoints(rc), trt = bpd_endpoints(rt), n = nrow(p2),
       sim_ctl = sc[sc$ID %in% p2$ID, ], sim_trt = st[st$ID %in% p2$ID, ], pop = p2)
}

## ============================================================================
## Scenario library (single 25-week reference infant, deterministic)
## ============================================================================
## The reference infant: GA 25+0, 0.75 kg, chorioamnionitis, intubated in the
## delivery room, PDA open to day 21, no adjunct therapy, typical susceptibility.
BPD_reference <- data.frame(ID = 1, GA = 25, BW = 0.75, CHORIO = 1, ANS = 1, MALE = 1, IUGR = 0,
                            UREA0 = 0, PDA0 = 1, PDA_TC = 21, ETAL = 0, ETAA = 0, ETAD = 0, ETAR = 0)

BPD_scenarios <- list(
  "S00 no adjunct therapy"                 = list(),
  "S01 caffeine (CAP dosing, day 3)"        = list(ev = bpd_ev$caffeine()),
  "S02 LISA / CPAP (no DR intubation)"      = list(par = list(LISA = 1)),
  "S03 volume-targeted ventilation"         = list(par = list(VTV = 1)),
  "S04 early HC (PREMILOC)"                 = list(ev = bpd_ev$hc_premiloc()),
  "S05 late low-dose dex (DART, day 23)"    = list(ev = bpd_ev$dex_dart(23)),
  "S06 early high-dose dex (day 1)"         = list(ev = bpd_ev$dex_early(1)),
  "S07 IT budesonide + surfactant"          = list(ev = bpd_ev$bud_it(0.1, 2)),
  "S08 inhaled budesonide (NEUROSIS)"       = list(ev = bpd_ev$bud_inh()),
  "S09 vitamin A (Tyson)"                   = list(ev = bpd_ev$vitA()),
  "S10 azithromycin, Ureaplasma-positive"   = list(par = list(), ev = bpd_ev$azi_aztec(), ure = 1),
  "S11 Ureaplasma-positive, no azithro"     = list(ure = 1),
  "S12 early PDA closure (day 3)"           = list(par = list(PDA_TX = 3)),
  "S13 furosemide days 21-35"               = list(par = list(FURO_T0 = 21, FURO_T1 = 35)),
  "S14 iNO 20 ppm days 7-31 (NO CLD-like)"  = list(par = list(INO_PPM = 20, INO_T0 = 7, INO_T1 = 31)),
  "S15 low SpO2 target 85-89 %"             = list(par = list(SPO2LO = 1), ev = bpd_ev$caffeine()),
  "S16 early bundle (LISA+VTV+caffeine+vitA+HC)" =
    list(par = list(LISA = 1, VTV = 1), ev = bpd_ev$caffeine(1) + bpd_ev$vitA() + bpd_ev$hc_premiloc()),
  "S17 late bundle (same drugs from day 21 + DART)" =
    list(par = list(VTV = 1), ev = bpd_ev$caffeine(21) + bpd_ev$vitA(21) + bpd_ev$dex_dart(21))
)

#' Run one scenario on the reference infant (or another one-row population)
BPD_run <- function(sc = list(), infant = BPD_reference, end_pma = 40, delta = 0.25) {
  inf <- infant
  if (!is.null(sc$ure)) inf$UREA0 <- sc$ure
  bpd_sim_pop(inf, sc, tend = (end_pma - inf$GA[1]) * 7, delta = delta)
}

#' Endpoint table for all scenarios at 36 weeks PMA
BPD_simulate_scenarios <- function(scen = BPD_scenarios, infant = BPD_reference) {
  do.call(rbind, lapply(names(scen), function(nm) {
    s <- BPD_run(scen[[nm]], infant, end_pma = 36.2)
    inf <- infant; if (!is.null(scen[[nm]]$ure)) inf$UREA0 <- scen[[nm]]$ure
    r <- bpd_at(s, inf)
    data.frame(scenario = nm, ALV_pct = round(r$ALV_PCT, 1), LOSTW = round(r$LOSTW, 3),
               FiO2_36 = round(r$FIO2, 3), P_BPD = round(r$PBPD, 3), P_modsev = round(r$PMOD, 3),
               P_survive = round(r$PSURV, 3), vent_days = round(r$VDAYS, 1),
               O2_days = round(r$O2D, 1), PVR = round(r$PVRo, 2), weight_kg = round(r$WT, 2),
               DEXEQ = round(r$DEXEQ, 3))
  }))
}

#' Timing vs potency: an idealised anti-inflammatory "gate opener" (lung GR-like
#' transrepression without antiproliferative cost) started on different days.
BPD_timing <- function(start_days = c(1, 3, 7, 14, 21, 28), infant = BPD_reference) {
  base <- bpd_at(BPD_run(list(), infant, 36.2), infant)$ALV_PCT
  do.call(rbind, lapply(start_days, function(t0) {
    f <- function(e) {
      sc <- list(par = list(AG_GR = 0, GR_ECOMP = 0, GR_EMAXR = e, AI_GR = 0, AW_GR = 0),
                 ev = ev(time = t0, amt = 0.1, cmt = "DEX", ii = 0.5, addl = 2 * (36.2 * 7 - 25 * 7)))
      bpd_at(BPD_run(sc, infant, 36.2), infant)$ALV_PCT
    }
    data.frame(start_day = t0, ALV_pct_weak40 = round(f(0.4), 1), ALV_pct_strong90 = round(f(0.9), 1),
               ALV_pct_untreated = round(base, 1))
  }))
}

if (interactive()) {
  print(BPD_simulate_scenarios(), row.names = FALSE)
  print(BPD_timing())
}
