## =============================================================================
## Congenital Adrenal Hyperplasia (CAH) due to 21-hydroxylase deficiency
## QSP model -- mrgsolve implementation, version 2 (2026-12-16)
## =============================================================================
##
## This file is an mrgsolve MODEL SPECIFICATION FILE and is read with
##
##   library(mrgsolve)
##   mod <- mread("cah_mrgsolve_model.R")
##   e   <- mod@envir
##   e$cah_report(mod)        # every analysis below, in order
##
## It replaces version 1, which could not be loaded at all (a missing comma in
## $SET, $INIT written with "=" instead of ":", every compartment declared in
## both $CMT and $INIT, and two C++ variables declared on one line), and which,
## once those four defects were patched, simulated no disease whatsoever:
## untreated salt-wasting CAH settled at 17-OHP 0.054 nmol/L, ACTH 0.36 pg/mL
## and cortisol 0.0004 nmol/L -- the same numbers the model produced with a
## completely normal enzyme -- while aldosterone was identical (91 pmol/L) in
## both.  See cah_validation_report.md.
##
## ---------------------------------------------------------------------------
## STRUCTURE (39 ODE states, time in hours)
## ---------------------------------------------------------------------------
##   HPA axis            CRH, ACTH, adrenal steroidogenic capacity (hyperplasia)
##   Adrenal pathway     9 normalised intra-adrenal pools: pregnenolone,
##                       17OH-pregnenolone, progesterone, 17OHP, DOC,
##                       11-deoxycortisol, DHEA, androstenedione, 11OH-A4
##   Plasma biomarkers   cortisol (saturable CBG binding), aldosterone, 17OHP,
##                       androstenedione, DHEAS, 11-ketotestosterone,
##                       testosterone, LH
##   Salt-wasting axis   plasma renin activity, potassium, ECF volume deficit
##   Long-term outcome   time-averaged glucocorticoid exposure, height SDS,
##                       bone-age advance, lumbar BMD Z-score
##   Drug PK             hydrocortisone (dosed into the cortisol pool itself),
##                       prednisolone, dexamethasone, fludrocortisone,
##                       tildacerfont (2-cpt), crinecerfont (2-cpt)
##
## ---------------------------------------------------------------------------
## DESIGN DECISIONS
## ---------------------------------------------------------------------------
## 1. The intra-adrenal pathway is written in NORMALISED pool units in which a
##    wild-type gland sits at exactly 1.0 for every pool.  Each pool's total
##    disposal rate constant is DERIVED in $MAIN from the inflow it receives at
##    that operating point, so the wild-type model is an exact steady state by
##    construction rather than by tuning (verified over ten simulated years by
##    e$cah_steady_state_check()).  Plasma concentrations are separate states
##    fed by spillover from those pools, so plasma kinetics (the 17-OHP
##    half-life) and glandular turnover are no longer forced to be the same
##    number -- the error that made the v1 pathway impossible to calibrate.
## 2. CYP21A2 deficiency enters as ONE parameter, f21, the fractional residual
##    enzyme activity.  Everything else -- 17-OHP accumulation, androgen
##    excess, cortisol deficiency, aldosterone deficiency, the renin rise,
##    hyperkalaemia, adrenal hyperplasia -- is emergent.  The phenotypes are
##    not switches: f21 ~0.001 gives salt wasting, ~0.02 simple virilising,
##    ~0.3 non-classical, because the zona glomerulosa has no ACTH-driven
##    reserve with which to compensate while the fasciculata has.
## 3. The 21-hydroxylase step is Michaelis-Menten, so the precursor rise that
##    partially rescues cortisol synthesis in milder genotypes is explicit.
##    In the zona glomerulosa the same branch point is solved in closed form
##    (branch_pool() in $GLOBAL) because its turnover is minutes.
## 4. Oral hydrocortisone is not a separate "drug": it is dosed into the
##    cortisol compartment, which carries saturable CBG binding, so the
##    well-documented non-linearity of hydrocortisone PK follows from the
##    binding protein rather than from an empirical term.
## 5. 11-oxygenated androgens (11OH-androstenedione, 11-ketotestosterone) are
##    carried explicitly: they are adrenal-specific, stay elevated after
##    gonadal suppression, and are now preferred biomarkers of adrenal
##    androgen excess in 21-OHD.
##
## ---------------------------------------------------------------------------
## CALIBRATION TARGETS (values from the cited papers, not from the model)
## ---------------------------------------------------------------------------
##   Normal adult      cortisol 24 h mean ~280 nmol/L, ACTH ~25 pg/mL,
##                     17-OHP <6 nmol/L, A4 ~5 nmol/L, aldosterone ~250 pmol/L
##   Untreated classic 17-OHP several hundred nmol/L, ACTH several hundred
##                     pg/mL, cortisol low, aldosterone low, PRA >10x normal,
##                     hyperkalaemia (Speiser 2018 Endocrine Society guideline)
##   Hydrocortisone PK Cmax ~700-900 nmol/L after 20 mg oral, t1/2 ~1.7 h
##                     (Derendorf 1991; Mah 2004)
##   CAHtalyst Adult   PMID 38828955.  Baseline glucocorticoid 17.6 mg/m2/d,
##                     A4 620 ng/dL; week 4 A4 -299 ng/dL on crinecerfont vs
##                     +45.5 on placebo; week 24 dose -27.3% vs -10.3%;
##                     physiological dose with A4 control 63% vs 18%.
##   CAHtalyst Peds    PMID 38828945.  Baseline 16.4 mg/m2/d, A4 431 ng/dL
##                     (15.0 nmol/L); week 4 A4 -197 ng/dL vs +71; observed
##                     A4 208 vs 545 ng/dL; week 28 dose -18.0% vs +5.6%.
##   Crinecerfont ph2  PMID 34653252 (adults, 100 mg BID x 14 d): ACTH -66%,
##                     17-OHP -64%, A4 -64% (medians).  PMID 37216921
##                     (adolescents, 50 mg BID x 14 d): -57 / -69 / -58%.
##   Tildacerfont ph2  PMID 34146101 (adults, A4 > 2x ULN, 2 weeks):
##                     ACTH -59.4% to -28.4%, 17-OHP -38.3% to +0.3%,
##                     A4 -24.2% to -18.1%, with no clear dose response.  The
##                     in-vivo CRF1 potency of tildacerfont here is FITTED to
##                     that weaker response; it is not a binding constant.
##   Male gonadal axis PMID 37284216: tildacerfont 400 mg QD for 12 weeks,
##                     A4/T 2.44 -> 0.68, LH 0.44 -> 0.87 IU/L.
##   Final height      classic CAH adult height about -1.0 to -1.4 SDS
##                     (Muthusamy 2010 meta-analysis, PMID 20823467).
##
## Version 1's "clinical trial validation" table cited a tildacerfont phase 3
## trial "CAH2301 (Sarafoglou NEJM 2023)" and a crinecerfont trial "CARES
## (Merke NEJM 2024)".  Neither exists.  CAH2301 is the crinecerfont PAEDIATRIC
## phase 3 trial (CAHtalyst Pediatric, Sarafoglou, NEJM 2024;391:493-503); the
## adult crinecerfont trial is CAHtalyst Adult (Auchus, NEJM 2024;391:504-514);
## and tildacerfont has never reported a positive phase 3 trial.
## =============================================================================

$PROB
# CAH / 21-hydroxylase deficiency QSP model (v2)

$PARAM @annotated
// ---------------- genotype / patient ---------------------------------------
f21       : 0.0010 : Residual CYP21A2 activity, fraction of wild type
SEX       : 1      : 1 = male, 0 = female
BSA       : 1.73   : Body surface area (m2)
AGE       : 25.0   : Chronological age at the start of the simulation (years)
SALT      : 1.0    : Dietary salt intake (1 = normal)

// ---------------- CRH / ACTH -----------------------------------------------
kCRH      : 6.0    : CRH turnover rate constant (1/h)
A_circ    : 0.95   : Amplitude of the circadian CRH drive (fraction)
n_circ    : 2.0    : Sharpness of the circadian CRH waveform
t_peak    : 6.0    : Clock hour of the peak CRH drive (h)
ACTHn     : 5.4    : Normal 24 h mean plasma ACTH (pmol/L)
kACTH     : 0.92   : ACTH elimination rate constant (1/h)
fbas      : 0.14   : CRH-independent fraction of ACTH secretion
IC50fb    : 2.50   : Free glucocorticoid activity for half-maximal feedback (nmol/L)
nfb       : 1.6    : Hill coefficient of glucocorticoid feedback
fb_pit    : 0.70   : Share of the feedback acting at the pituitary
fmax_crf  : 0.86   : Maximum blockade of the CRH-driven component of ACTH

// ---------------- adrenal trophic capacity ---------------------------------
kADR      : 0.00139: Adrenal remodelling rate constant (1/h; t1/2 ~3 weeks)
Emax_adr  : 1.50   : Maximum ACTH-driven gain in steroidogenic capacity
EC50_adr  : 6.0    : ACTH ratio above normal for half-maximal hyperplasia
ADRmin    : 0.25   : Lower bound on adrenal capacity

// ---------------- acute ACTH drive -----------------------------------------
Rmax_ACTH : 9.0    : Maximum acute amplification of steroidogenic flux

// ---------------- adrenal pathway branch fractions -------------------------
// Each adrenal pool has an explicit turnover rate constant (a kinetic
// property) and an inflow SIGNAL whose weights sum to 1 at the wild-type
// operating point, so every normalised pool equals 1.0 in a normal gland.
kPREG     : 6.0    : Pregnenolone pool turnover (1/h)
kP17      : 4.0    : 17OH-pregnenolone pool turnover (1/h)
kPROG     : 4.0    : Progesterone pool turnover (1/h)
kOHP      : 3.0    : 17OHP total disposal rate constant at wild type (1/h)
kDOC      : 3.0    : DOC pool turnover (1/h)
kCMPDS    : 4.0    : 11-deoxycortisol pool turnover (1/h)
kDHEA     : 1.5    : Adrenal DHEA pool turnover (1/h)
kA4a      : 1.5    : Adrenal androstenedione pool turnover (1/h)
k11OH     : 0.8    : Adrenal 11OH-androstenedione pool turnover (1/h)
w_OHP_d4  : 0.49   : Share of 17OHP production from the delta-4 (progesterone) route
d_21      : 0.920  : 21-hydroxylation share of 17OHP disposal at wild type
s_lyase   : 0.10   : Share of adrenal androstenedione arising from the 17OHP lyase
Km21      : 60.0   : CYP21A2 Km in normalised pool units
e_11b1    : 0.90   : 11-deoxycortisol -> cortisol (CYP11B1), carried for annotation
b_lyase   : 0.30   : CYP17A1 17,20-lyase activity (1 = wild type share), scales DHEA

// ---------------- plasma set points ----------------------------------------
OHP17n    : 3.06   : Normal plasma 17OHP (nmol/L)
kelOHP    : 0.80   : Plasma 17OHP elimination rate constant (1/h)
A4n       : 5.05   : Normal plasma androstenedione (nmol/L)
kelA4     : 0.60   : Plasma androstenedione elimination (1/h)
DHEASn    : 6.0    : Normal plasma DHEAS (umol/L)
kelDHEAS  : 0.055  : Plasma DHEAS elimination (1/h)
KT11n     : 1.23   : Normal plasma 11-ketotestosterone (nmol/L)
kelKT     : 0.50   : Plasma 11-ketotestosterone elimination (1/h)
CORTn     : 170.0  : Normal 24 h mean plasma total cortisol (nmol/L)
Pcort     : 40.5   : Normal cortisol production rate (nmol/L/h; ~15 mg/day)
Vd_cort   : 45.0   : Cortisol volume of distribution (L)
CBG_max   : 700.0  : Corticosteroid-binding globulin capacity (nmol/L)
CBG_Kd    : 20.0   : CBG dissociation constant (nmol/L)
alb_k     : 9.0    : Albumin-bound to free cortisol ratio
ALDOn     : 250.0  : Normal plasma aldosterone (pmol/L)
kelALDO   : 2.1    : Aldosterone elimination rate constant (1/h)
Kzg       : 60.0   : CYP21A2 Km in the zona glomerulosa (normalised units)
d21zg     : 0.90   : 21-hydroxylation share of zona glomerulosa precursor flux
AngII_max : 16.0   : Maximum renin-driven gain of aldosterone synthesis
TESTOn_M  : 15.0   : Normal male plasma testosterone (nmol/L)
TESTOn_F  : 1.2    : Normal female plasma testosterone (nmol/L)
kelT      : 0.46   : Testosterone elimination rate constant (1/h)
fconv_M   : 0.10   : Peripheral A4 -> testosterone conversion, male (1/h)
fconv_F   : 0.072  : Peripheral A4 -> testosterone conversion, female (1/h)
LHn       : 4.0    : Normal plasma LH (IU/L)
kelLH     : 0.92   : LH elimination rate constant (1/h)
IC50_LH   : 1.0    : Androgen index for half-maximal LH suppression
nLH       : 3.0    : Hill coefficient of androgen feedback on LH

// ---------------- renin / electrolytes -------------------------------------
PRAn      : 1.0    : Normal plasma renin activity (ng/mL/h)
kelPRA    : 1.4    : Renin elimination rate constant (1/h)
IC50_MC   : 0.10   : Mineralocorticoid activity for half-maximal renin suppression
nMC       : 1.3    : Hill coefficient of mineralocorticoid feedback on renin
kvol      : 8.0    : Gain of ECF depletion on renin secretion
KPLn      : 4.2    : Normal plasma potassium (mmol/L)
kK        : 0.25   : Potassium turnover rate constant (1/h)
kMC_K     : 0.90   : Mineralocorticoid sensitivity of renal potassium excretion
kECF      : 0.03   : ECF volume turnover rate constant (1/h)
kMC_Na    : 0.20   : Maximum fractional ECF deficit at zero mineralocorticoid

// ---------------- growth / bone --------------------------------------------
kGC_exp   : 0.0833 : Averaging rate constant for glucocorticoid exposure (1/h)
HCeq_phys : 11.0   : Physiological hydrocortisone dose for reference (mg/m2/day)
kHT_GC    : 0.100  : Height SDS lost per unit of excess GC exposure index per year
kHT_BA    : 0.60   : Height SDS lost per year of bone-age advance per year
kBA       : 0.32   : Maximum bone-age advance (years per year)
KmBA      : 1.2    : Androgen index above normal for half-maximal bone-age advance
kBMD      : 0.055  : BMD Z lost per unit of excess GC exposure index per year
kBMDrec   : 0.08   : BMD Z recovery rate constant (per year)

// ---------------- hydrocortisone (dosed into the cortisol pool) ------------
HC_F      : 0.95   : Hydrocortisone oral bioavailability
HC_ka     : 2.2    : Hydrocortisone absorption rate constant (1/h)
// ---------------- prednisolone ---------------------------------------------
PRED_F    : 0.82   : Prednisolone oral bioavailability
PRED_ka   : 1.6    : Prednisolone absorption rate constant (1/h)
PRED_CL   : 8.5    : Prednisolone clearance (L/h)
PRED_V    : 32.0   : Prednisolone volume of distribution (L)
PRED_pot  : 4.0    : Prednisolone glucocorticoid potency (x hydrocortisone)
kappa_PRED: 0.0238 : Prednisolone free-activity coefficient (fitted to 5 mg = 20 mg HC)
// ---------------- dexamethasone --------------------------------------------
DEX_F     : 0.81   : Dexamethasone oral bioavailability
DEX_ka    : 1.5    : Dexamethasone absorption rate constant (1/h)
DEX_CL    : 11.0   : Dexamethasone clearance (L/h)
DEX_V     : 55.0   : Dexamethasone volume of distribution (L)
DEX_pot   : 30.0   : Dexamethasone glucocorticoid potency (x hydrocortisone)
kappa_DEX : 0.0302 : Dexamethasone free-activity coefficient (fitted to 0.75 mg = 20 mg HC)
// ---------------- fludrocortisone ------------------------------------------
FC_F      : 0.90   : Fludrocortisone oral bioavailability
FC_ka     : 2.0    : Fludrocortisone absorption rate constant (1/h)
FC_CL     : 11.0   : Fludrocortisone clearance (L/h)
FC_V      : 48.0   : Fludrocortisone volume of distribution (L)
FC_MC     : 0.45   : Fludrocortisone apparent mineralocorticoid potency (x aldosterone, molar, fitted)
FC_GC     : 12.0   : Fludrocortisone glucocorticoid potency (x hydrocortisone)
kappa_FC  : 0.0320 : Fludrocortisone free-activity coefficient (fitted)
// ---------------- tildacerfont ---------------------------------------------
TILD_F    : 0.60   : Tildacerfont oral bioavailability
TILD_ka   : 0.45   : Tildacerfont absorption rate constant (1/h)
TILD_CL   : 10.0   : Tildacerfont clearance (L/h)
TILD_V1   : 95.0   : Tildacerfont central volume (L)
TILD_Q    : 6.0    : Tildacerfont intercompartmental clearance (L/h)
TILD_V2   : 130.0  : Tildacerfont peripheral volume (L)
TILD_IC50 : 2100.0 : Tildacerfont apparent in-vivo CRF1 IC50 (nmol/L; fitted)
TILD_n    : 1.0    : Tildacerfont Hill coefficient
TILD_MW   : 464.5  : Tildacerfont molecular weight (g/mol)
// ---------------- crinecerfont ---------------------------------------------
CRINE_F   : 0.55   : Crinecerfont oral bioavailability
CRINE_ka  : 0.60   : Crinecerfont absorption rate constant (1/h)
CRINE_CL  : 14.0   : Crinecerfont clearance (L/h)
CRINE_V1  : 85.0   : Crinecerfont central volume (L)
CRINE_Q   : 5.0    : Crinecerfont intercompartmental clearance (L/h)
CRINE_V2  : 110.0  : Crinecerfont peripheral volume (L)
CRINE_IC50: 95.0   : Crinecerfont apparent in-vivo CRF1 IC50 (nmol/L; fitted)
CRINE_n   : 1.1    : Crinecerfont Hill coefficient
CRINE_MW  : 455.4  : Crinecerfont molecular weight (g/mol)

$GLOBAL
#define MW_CORT 362.46
#define MW_PRED 360.44
#define MW_DEX  392.46
#define MW_FC   380.45

// Free cortisol from total cortisol, with one saturable (CBG) and one linear
// (albumin) binding site:  CORT = F*(1+alb) + Bmax*F/(Kd+F)
double free_cortisol(double tot, double Bmax, double Kd, double alb) {
  if (tot <= 0.0) return 0.0;
  double A = 1.0 + alb;
  double b = A * Kd + Bmax - tot;
  double disc = b * b + 4.0 * A * tot * Kd;
  return (-b + sqrt(disc)) / (2.0 * A);
}

// Quasi-steady precursor pool at a Michaelis-Menten 21-hydroxylase branch:
//   J = Vm*f*Y/(K+Y) + kout*Y     (positive root)
double branch_pool(double J, double Vm, double f, double K, double kout) {
  if (J <= 0.0 || kout <= 0.0) return 0.0;
  double B = Vm * f + kout * K - J;
  double disc = B * B + 4.0 * kout * J * K;
  return (-B + sqrt(disc)) / (2.0 * kout);
}

$MAIN
// ===========================================================================
// Rate constants derived so that the WILD-TYPE gland is an exact steady state
// with every normalised pool equal to 1.0: each pool's total disposal rate
// constant equals the inflow it receives at that operating point.
// ===========================================================================
double Vm21     = d_21 * kOHP * (Km21 + 1.0);   // CYP21A2 Vmax at the 17OHP branch
double kout_OHP = (1.0 - d_21) * kOHP;          // everything else leaving 17OHP
double v21n     = d_21 * kOHP;                  // wild-type 21-hydroxylation flux

double Fcortn = free_cortisol(CORTn, CBG_max, CBG_Kd, alb_k);
double fb_nrm = 1.0 / (1.0 + pow(Fcortn / IC50fb, nfb));
double EC50_A = (Rmax_ACTH - 1.0) * ACTHn;
double Sn     = ACTHn / (EC50_A + ACTHn);
double Vm_zg  = d21zg * (Kzg + 1.0);
double kout_zg = 1.0 - d21zg;
double gren_nrm = 1.0 / (1.0 + pow(1.0 / IC50_MC, nMC));
double flhn   = 1.0 / (1.0 + pow(1.0 / IC50_LH, nLH));

double TESTOn = (SEX > 0.5) ? TESTOn_M : TESTOn_F;
double fconv  = (SEX > 0.5) ? fconv_M  : fconv_F;
double gon_n  = kelT * TESTOn - fconv * A4n;
if (gon_n < 0.0) gon_n = 0.0;

$ODE
// ---- circadian CRH drive --------------------------------------------------
double tod = fmod(SOLVERTIME, 24.0);
if (tod < 0.0) tod += 24.0;
double circ = pow(1.0 + A_circ * cos(2.0 * M_PI * (tod - t_peak) / 24.0), n_circ)
              / (1.0 + 0.5 * n_circ * (n_circ - 1.0) * A_circ * A_circ / 2.0);
if (circ < 0.001) circ = 0.001;

// ---- free glucocorticoid activity ----------------------------------------
double Fcort = free_cortisol(CORT, CBG_max, CBG_Kd, alb_k);
double PRED_nM = PRED_C / PRED_V * 1.0e6 / MW_PRED;
double DEX_nM  = DEX_C  / DEX_V  * 1.0e6 / MW_DEX;
double FC_nM   = FC_C   / FC_V   * 1.0e6 / MW_FC;
// synthetic glucocorticoids are far less CBG-bound than cortisol
double GCact = Fcort + kappa_PRED * PRED_nM * PRED_pot
                     + kappa_DEX  * DEX_nM  * DEX_pot
                     + kappa_FC   * FC_nM   * FC_GC;

// ---- CRF1 receptor occupancy (two competing antagonists) ------------------
double TILD_nM  = TILD_C / TILD_V1  * 1.0e6 / TILD_MW;
double CRINE_nM = CRIN_C / CRINE_V1 * 1.0e6 / CRINE_MW;
double occ_T = (TILD_nM  > 0.0) ? pow(TILD_nM,  TILD_n)  / (pow(TILD_IC50,  TILD_n)  + pow(TILD_nM,  TILD_n))  : 0.0;
double occ_C = (CRINE_nM > 0.0) ? pow(CRINE_nM, CRINE_n) / (pow(CRINE_IC50, CRINE_n) + pow(CRINE_nM, CRINE_n)) : 0.0;
double occ   = occ_T + occ_C - occ_T * occ_C;
double CRF1_block = fmax_crf * occ;

// ---- glucocorticoid feedback, normalised to 1 at the normal set point -----
double fb  = (1.0 / (1.0 + pow(GCact / IC50fb, nfb))) / fb_nrm;
double fb_p = fb_pit * fb + (1.0 - fb_pit);   // pituitary share
double fb_h = (1.0 - fb_pit) * fb + fb_pit;   // hypothalamic share

// ---- acute ACTH drive of steroidogenesis ---------------------------------
double drive = (ACTH / (EC50_A + ACTH)) / Sn;
double STAR  = drive * ADR;

// ---- zona glomerulosa: closed-form quasi-steady precursor pool ------------
double PRAr   = PRA / PRAn;
double AngII  = 1.0 + (AngII_max - 1.0) * (PRAr - 1.0) / (4.0 + fabs(PRAr - 1.0));
if (AngII < 0.05) AngII = 0.05;
double Kdrive = 1.0 + 1.2 * (KPL / KPLn - 1.0);
if (Kdrive < 0.1) Kdrive = 0.1;
double Yzg   = branch_pool(AngII * Kdrive, Vm_zg, f21, Kzg, kout_zg);
double v21zg = Vm_zg * f21 * Yzg / (Kzg + Yzg);

// ---- mineralocorticoid activity (aldosterone + fludrocortisone) -----------
double MCact = (ALDO + FC_nM * 1000.0 * FC_MC) / ALDOn;
if (MCact < 1.0e-9) MCact = 1.0e-9;

// ---- androgen index -------------------------------------------------------
double AND_IX = (A4p / A4n + KT11p / KT11n + TESTO / TESTOn) / 3.0;

// ---- glucocorticoid exposure index: 1.0 = physiological cortisol exposure.
// A dimensionless index is used rather than a hydrocortisone-equivalent dose
// because CBG saturation makes free cortisol exposure a convex function of
// the oral dose, so the two are not proportional.
double GCidx = GCEXP / Fcortn;
double GCex  = GCidx - 1.0;
if (GCex < 0.0) GCex = 0.0;

// ---- still growing? -------------------------------------------------------
double age_t = AGE + SOLVERTIME / 8760.0;
double growing = ((SEX > 0.5 && age_t < 18.0) || (SEX < 0.5 && age_t < 16.0)) ? 1.0 : 0.0;

// ============================= HPA axis ====================================
dxdt_CRH = kCRH * (circ * fb_h - CRH);

dxdt_ACTH = kACTH * ACTHn * (fbas + (1.0 - fbas) * CRH * (1.0 - CRF1_block)) * fb_p
            - kACTH * ACTH;

double ratio  = ACTH / ACTHn;
double ADRtgt = 1.0 + Emax_adr * (ratio - 1.0) / (EC50_adr + fabs(ratio - 1.0));
if (ADRtgt < ADRmin) ADRtgt = ADRmin;
dxdt_ADR = kADR * (ADRtgt - ADR);

// ===================== intra-adrenal steroid pathway =======================
double v21_OHP = Vm21 * f21 * aOHP / (Km21 + aOHP);    // CYP21A2, fasciculata

dxdt_aPREG  = kPREG * (STAR - aPREG);
dxdt_aP17   = kP17  * (aPREG - aP17);
dxdt_aPROG  = kPROG * (aPREG - aPROG);
// 17OHP: inflow from both routes, disposal through CYP21A2 (saturable) and
// everything else.  Losing CYP21A2 removes 92% of the disposal, which is why
// the pool can rise by more than an order of magnitude.
dxdt_aOHP   = kOHP * (w_OHP_d4 * aPROG + (1.0 - w_OHP_d4) * aP17)
              - v21_OHP - kout_OHP * aOHP;
dxdt_aDOC   = kDOC   * (f21 * aPROG - aDOC);
dxdt_aCMPDS = kCMPDS * (v21_OHP / v21n - aCMPDS);
dxdt_aDHEA  = kDHEA  * ((b_lyase / 0.30) * aP17 - aDHEA);
dxdt_aA4    = kA4a   * ((1.0 - s_lyase) * aDHEA + s_lyase * aOHP - aA4);
dxdt_a11OH  = k11OH  * (aA4 - a11OH);

// ===================== plasma steroid biomarkers ===========================
dxdt_OHP17p = kelOHP   * (OHP17n * aOHP  - OHP17p);
dxdt_A4p    = kelA4    * (A4n    * aA4   - A4p);
dxdt_DHEASp = kelDHEAS * (DHEASn * aDHEA - DHEASp);
dxdt_KT11p  = kelKT    * (KT11n  * a11OH - KT11p);

// cortisol: adrenal secretion + oral hydrocortisone, cleared in proportion to
// the FREE concentration, so CBG saturation makes the PK non-linear
double hc_abs = HC_F * HC_ka * HC_GUT * 1.0e6 / (MW_CORT * Vd_cort);
dxdt_CORT = Pcort * aCMPDS + hc_abs - (Pcort / Fcortn) * Fcort;

// aldosterone
dxdt_ALDO = kelALDO * (ALDOn * v21zg / d21zg - ALDO);

// ===================== gonadal axis ========================================
dxdt_TESTO = fconv * A4p + gon_n * (LH / LHn) - kelT * TESTO;
dxdt_LH = kelLH * (LHn * (1.0 / (1.0 + pow(AND_IX / IC50_LH, nLH))) / flhn - LH);

// ===================== renin / electrolytes / volume =======================
double gren = ((1.0 / (1.0 + pow(MCact / IC50_MC, nMC))) / gren_nrm)
              * (1.0 + kvol * ECFD);
dxdt_PRA = kelPRA * (PRAn * gren - PRA);

double mc_fn = pow(MCact, 0.30);
double k_target = KPLn * (1.0 + kMC_K * (1.0 - mc_fn));
if (k_target < 2.6) k_target = 2.6;          // hypokalaemia floor
dxdt_KPL = kK * (k_target - KPL);
double ecf_target = kMC_Na * (1.0 - mc_fn) / SALT;
if (ecf_target < 0.0) ecf_target = 0.0;
dxdt_ECFD = kECF * (ecf_target - ECFD);

// ===================== long-term outcomes ==================================
dxdt_GCEXP = kGC_exp * (GCact - GCEXP);

double ba_rate = kBA * (AND_IX - 1.0) / (KmBA + fabs(AND_IX - 1.0));   // yr/yr
if (BAADV <= 0.0 && ba_rate < 0.0) ba_rate = 0.0;
dxdt_BAADV = growing * ba_rate / 8760.0;
dxdt_HTSDS = growing * (-kHT_GC * GCex - kHT_BA * ba_rate) / 8760.0;
dxdt_BMDZ  = (-kBMD * GCex - kBMDrec * BMDZ) / 8760.0;

// ===================== drug PK =============================================
dxdt_HC_GUT   = -HC_ka * HC_GUT;

dxdt_PRED_GUT = -PRED_ka * PRED_GUT;
dxdt_PRED_C   =  PRED_F * PRED_ka * PRED_GUT - PRED_CL / PRED_V * PRED_C;

dxdt_DEX_GUT  = -DEX_ka * DEX_GUT;
dxdt_DEX_C    =  DEX_F * DEX_ka * DEX_GUT - DEX_CL / DEX_V * DEX_C;

dxdt_FC_GUT   = -FC_ka * FC_GUT;
dxdt_FC_C     =  FC_F * FC_ka * FC_GUT - FC_CL / FC_V * FC_C;

dxdt_TILD_GUT = -TILD_ka * TILD_GUT;
dxdt_TILD_C   =  TILD_F * TILD_ka * TILD_GUT
                 - (TILD_CL + TILD_Q) / TILD_V1 * TILD_C
                 + TILD_Q / TILD_V2 * TILD_P;
dxdt_TILD_P   =  TILD_Q / TILD_V1 * TILD_C - TILD_Q / TILD_V2 * TILD_P;

dxdt_CRIN_GUT = -CRINE_ka * CRIN_GUT;
dxdt_CRIN_C   =  CRINE_F * CRINE_ka * CRIN_GUT
                 - (CRINE_CL + CRINE_Q) / CRINE_V1 * CRIN_C
                 + CRINE_Q / CRINE_V2 * CRIN_P;
dxdt_CRIN_P   =  CRINE_Q / CRINE_V1 * CRIN_C - CRINE_Q / CRINE_V2 * CRIN_P;

$TABLE
capture ACTH_pgmL   = ACTH * 4.541;          // ACTH MW 4541 Da
capture cortisol    = CORT;
capture cortisol_ug = CORT / 27.59;          // ug/dL
capture free_cort   = Fcort;
capture OHP_nmol    = OHP17p;
capture OHP_ngdL    = OHP17p * 33.06;        // 17-OHP MW 330.5
capture A4_nmol     = A4p;
capture A4_ngdL     = A4p * 28.64;           // androstenedione MW 286.4
capture T_nmol      = TESTO;
capture T_ngdL      = TESTO * 28.84;
capture A4_T_ratio  = (TESTO > 1.0e-6) ? A4p / TESTO : 0.0;
capture KT11_nmol   = KT11p;
capture DHEAS_umol  = DHEASp;
capture aldo_pmol   = ALDO;
capture PRA_ngmLh   = PRA;
capture K_mmol      = KPL;
capture ECF_deficit = ECFD * 100.0;
capture LH_IUL      = LH;
capture adrenal_cap = ADR;
capture ACTH_ratio  = ACTH / ACTHn;
capture CRF1_pct    = CRF1_block * 100.0;
capture GC_index    = GCidx;
capture androgen_ix = AND_IX;
capture height_sds  = HTSDS;
capture boneage_adv = BAADV;
capture BMD_Z       = BMDZ;
capture crine_ngmL  = CRIN_C / CRINE_V1 * 1000.0;
capture tilda_ngmL  = TILD_C / TILD_V1  * 1000.0;
capture pred_ngmL   = PRED_C / PRED_V   * 1000.0;
capture dex_ngmL    = DEX_C  / DEX_V    * 1000.0;
capture fc_ngmL     = FC_C   / FC_V     * 1000.0;
capture crisis      = (KPL > 6.0 && ECFD > 0.08 && Fcort < 2.0) ? 1.0 : 0.0;

$INIT @annotated
CRH      : 1     : Hypothalamic CRH drive (normalised)
ACTH     : 5.5   : Plasma ACTH (pmol/L)
ADR      : 1     : Adrenal steroidogenic capacity (normalised)
aPREG    : 1     : Adrenal pregnenolone pool (normalised)
aP17     : 1     : Adrenal 17OH-pregnenolone pool (normalised)
aPROG    : 1     : Adrenal progesterone pool (normalised)
aOHP     : 1     : Adrenal 17OH-progesterone pool (normalised)
aDOC     : 1     : Adrenal 11-deoxycorticosterone pool (normalised)
aCMPDS   : 1     : Adrenal 11-deoxycortisol pool (normalised)
aDHEA    : 1     : Adrenal DHEA pool (normalised)
aA4      : 1     : Adrenal androstenedione pool (normalised)
a11OH    : 1     : Adrenal 11OH-androstenedione pool (normalised)
CORT     : 170   : Plasma total cortisol (nmol/L)
ALDO     : 250   : Plasma aldosterone (pmol/L)
OHP17p   : 3     : Plasma 17OH-progesterone (nmol/L)
A4p      : 5     : Plasma androstenedione (nmol/L)
DHEASp   : 6     : Plasma DHEAS (umol/L)
KT11p    : 1.2   : Plasma 11-ketotestosterone (nmol/L)
TESTO    : 15    : Plasma testosterone (nmol/L)
LH       : 4     : Plasma LH (IU/L)
PRA      : 1     : Plasma renin activity (ng/mL/h)
KPL      : 4.2   : Plasma potassium (mmol/L)
ECFD     : 0     : Extracellular fluid volume deficit (fraction)
GCEXP    : 6.0   : Time-averaged free glucocorticoid activity (nmol/L)
HTSDS    : 0     : Height standard deviation score
BAADV    : 0     : Bone age advance over chronological age (years)
BMDZ     : 0     : Lumbar spine BMD Z-score
HC_GUT   : 0     : Hydrocortisone gut depot (mg)
PRED_GUT : 0     : Prednisolone gut depot (mg)
PRED_C   : 0     : Prednisolone central amount (mg)
DEX_GUT  : 0     : Dexamethasone gut depot (mg)
DEX_C    : 0     : Dexamethasone central amount (mg)
FC_GUT   : 0     : Fludrocortisone gut depot (mg)
FC_C     : 0     : Fludrocortisone central amount (mg)
TILD_GUT : 0     : Tildacerfont gut depot (mg)
TILD_C   : 0     : Tildacerfont central amount (mg)
TILD_P   : 0     : Tildacerfont peripheral amount (mg)
CRIN_GUT : 0     : Crinecerfont gut depot (mg)
CRIN_C   : 0     : Crinecerfont central amount (mg)
CRIN_P   : 0     : Crinecerfont peripheral amount (mg)

$SET delta = 0.5, end = 720, maxsteps = 500000, atol = 1e-8, rtol = 1e-6

$ENV

DAY  <- 24
YEAR <- 8760

## phenotypes: f21 is the only disease parameter
PHENOTYPE <- list(
  normal = list(f21 = 1.0,    label = "Wild type"),
  SW     = list(f21 = 0.0010, label = "Salt wasting (null)"),
  SV     = list(f21 = 0.020,  label = "Simple virilising"),
  NC     = list(f21 = 0.300,  label = "Non-classical"))

## Combine event objects into one, ordered by time.
comb_ev <- function(...) {
  parts <- Filter(Negate(is.null), list(...))
  if (!length(parts)) return(NULL)
  d <- do.call(rbind, lapply(parts, as.data.frame))
  d <- d[order(d$time), , drop = FALSE]
  mrgsolve::as.ev(d)
}

## ---------------------------------------------------------------------------
## Burn the model in to the steady state of a given phenotype and return a
## model whose initial conditions ARE that steady state, so that no scenario
## below ever starts off equilibrium.
## ---------------------------------------------------------------------------
cah_steady <- function(mod, f21 = NULL, pheno = NULL, years = 3, ...) {
  if (!is.null(pheno)) f21 <- PHENOTYPE[[pheno]]$f21
  pars <- list(...)
  if (!is.null(f21)) pars$f21 <- f21
  m <- if (length(pars)) do.call(mrgsolve::param, c(list(mod), pars)) else mod
  mb <- mrgsolve::param(m, AGE = 40)            # not growing during burn-in
  out <- as.data.frame(mrgsolve::mrgsim(mb, end = years * YEAR, delta = YEAR))
  cmts <- names(mrgsolve::init(m))
  iv <- as.list(out[nrow(out), cmts])
  iv$HTSDS <- 0; iv$BAADV <- 0; iv$BMDZ <- 0
  do.call(mrgsolve::init, c(list(m), iv))
}

## Mean of an output over the last `days` of a simulation.
tail_mean <- function(d, col, days = 7) {
  tmax <- max(d$time)
  mean(d[[col]][d$time >= tmax - days * DAY], na.rm = TRUE)
}

## Value at the 08:00 morning trough of a given day -- how 17-OHP and
## androstenedione are measured in every trial cited above.
morning <- function(d, col, day = NULL) {
  tmax <- max(d$time)
  if (is.null(day)) day <- floor(tmax / DAY)
  idx <- which.min(abs(d$time - ((day - 1) * DAY + 6.5)))
  d[[col]][idx]
}

## ---------------------------------------------------------------------------
## dosing helpers
## ---------------------------------------------------------------------------
.ev_split <- function(total_mg, times, cmt, days, start) {
  per <- total_mg / length(times)
  parts <- lapply(times, function(h)
    mrgsolve::ev(time = start + h, amt = per, cmt = cmt,
                 ii = DAY, addl = max(days - 1, 0)))
  do.call(comb_ev, parts)
}
ev_HC    <- function(total_mg, times = c(7, 13, 19), days = 365, start = 0)
  .ev_split(total_mg, times, "HC_GUT", days, start)
ev_PRED  <- function(total_mg, times = c(8, 20), days = 365, start = 0)
  .ev_split(total_mg, times, "PRED_GUT", days, start)
ev_DEX   <- function(mg = 0.25, hour = 22, days = 365, start = 0)
  .ev_split(mg, hour, "DEX_GUT", days, start)
ev_FC    <- function(mcg = 100, hour = 8, days = 365, start = 0)
  .ev_split(mcg / 1000, hour, "FC_GUT", days, start)
## the CRF1 antagonists are prescribed per administration, not per day
ev_CRINE <- function(mg = 100, times = c(8, 20), days = 365, start = 0)
  .ev_split(mg * length(times), times, "CRIN_GUT", days, start)
ev_TILD  <- function(mg = 400, times = c(8), days = 365, start = 0)
  .ev_split(mg * length(times), times, "TILD_GUT", days, start)

sim <- function(m, events = NULL, days = 30, delta = 0.25) {
  if (is.null(events))
    as.data.frame(mrgsolve::mrgsim(m, end = days * DAY, delta = delta))
  else
    as.data.frame(mrgsolve::mrgsim(m, events = events, end = days * DAY,
                                   delta = delta))
}

## Continue from the end state of a previous simulation.
carry <- function(m, d) {
  cmts <- names(mrgsolve::init(m))
  do.call(mrgsolve::init, c(list(m), as.list(d[nrow(d), cmts])))
}

## ---------------------------------------------------------------------------
## 1. steady state / drift
## ---------------------------------------------------------------------------
cah_steady_state_check <- function(mod) {
  cat("\n== 1. Wild-type steady state (10 years, no drug) ==\n")
  m <- mrgsolve::param(mod, f21 = 1.0, AGE = 40)
  d <- sim(m, days = 3650, delta = 2)
  cmts <- setdiff(names(mrgsolve::init(m)), c("HTSDS", "BAADV", "BMDZ"))
  ## the wild-type model is a 24 h LIMIT CYCLE, not a fixed point, so drift is
  ## measured between the mean of the first and of the last simulated month
  first <- d$time <= 30 * DAY
  last  <- d$time >= max(d$time) - 30 * DAY
  drift <- sapply(cmts, function(k) {
    a <- mean(d[[k]][first]); b <- mean(d[[k]][last])
    if (max(abs(d[[k]])) < 1e-12) return(0)
    (b - a) / max(abs(a), 1e-12) * 100
  })
  cat(sprintf("  max |drift| of the monthly mean over 10 y: %.4f %% (%s)\n",
              max(abs(drift)), names(which.max(abs(drift)))))
  cat(sprintf("  24 h mean cortisol %.0f nmol/L | ACTH %.1f pg/mL | 17-OHP %.2f nmol/L\n",
              tail_mean(d, "cortisol", 30), tail_mean(d, "ACTH_pgmL", 30),
              tail_mean(d, "OHP_nmol", 30)))
  cat(sprintf("  A4 %.2f nmol/L | aldosterone %.0f pmol/L | PRA %.2f | K %.2f mmol/L\n",
              tail_mean(d, "A4_nmol", 30), tail_mean(d, "aldo_pmol", 30),
              tail_mean(d, "PRA_ngmLh", 30), tail_mean(d, "K_mmol", 30)))
  dd <- sim(m, days = 3, delta = 0.25); dd <- dd[dd$time >= 48, ]
  cat(sprintf("  circadian cortisol: peak %.0f at %02d:00, nadir %.0f at %02d:00\n",
              max(dd$cortisol), as.integer(dd$time[which.max(dd$cortisol)] %% 24),
              min(dd$cortisol), as.integer(dd$time[which.min(dd$cortisol)] %% 24)))
  invisible(drift)
}

## ---------------------------------------------------------------------------
## 2. untreated phenotype spectrum
## ---------------------------------------------------------------------------
cah_phenotypes <- function(mod) {
  cat("\n== 2. Untreated phenotype spectrum (f21 is the only difference) ==\n")
  tab <- do.call(rbind, lapply(names(PHENOTYPE), function(p) {
    m <- cah_steady(mod, pheno = p)
    d <- sim(m, days = 14, delta = 0.5)
    data.frame(phenotype = PHENOTYPE[[p]]$label, f21 = PHENOTYPE[[p]]$f21,
               cortisol = tail_mean(d, "cortisol", 7),
               ACTH_pgmL = tail_mean(d, "ACTH_pgmL", 7),
               OHP_nmol = morning(d, "OHP_nmol"),
               A4_nmol = morning(d, "A4_nmol"),
               KT11 = morning(d, "KT11_nmol"),
               aldo_pmol = tail_mean(d, "aldo_pmol", 7),
               PRA = tail_mean(d, "PRA_ngmLh", 7),
               K = tail_mean(d, "K_mmol", 7),
               ECFdef_pct = tail_mean(d, "ECF_deficit", 7),
               adrenal = tail_mean(d, "adrenal_cap", 7))
  }))
  print(tab, digits = 3, row.names = FALSE)
  invisible(tab)
}

## ---------------------------------------------------------------------------
## 3. hydrocortisone PK
## ---------------------------------------------------------------------------
cah_hc_pk <- function(mod) {
  cat("\n== 3. Hydrocortisone PK, single oral dose (salt-wasting adult) ==\n")
  m <- cah_steady(mod, pheno = "SW")
  tab <- do.call(rbind, lapply(c(10, 20, 40), function(dose) {
    d <- sim(m, events = mrgsolve::ev(time = 8, amt = dose, cmt = "HC_GUT"),
             days = 1, delta = 0.05)
    pre <- d$cortisol[d$time < 8]
    base <- pre[length(pre)]
    cmax <- max(d$cortisol); tmax <- d$time[which.max(d$cortisol)] - 8
    after <- d[d$time > 8 + tmax, ]
    hit <- which(after$cortisol <= base + (cmax - base) / 2)
    half <- if (length(hit)) after$time[hit[1]] - (8 + tmax) else NA
    data.frame(dose_mg = dose, Cmax_nmol = cmax, Cmax_ugdL = cmax / 27.59,
               Tmax_h = tmax, t_half_h = half, free_Cmax = max(d$free_cort))
  }))
  print(tab, digits = 3, row.names = FALSE)
  cat("  observed: 20 mg oral gives Cmax about 700-900 nmol/L at ~1 h, t1/2 ~1.7 h\n")
  invisible(tab)
}

## ---------------------------------------------------------------------------
## 4. treatment scenarios
## ---------------------------------------------------------------------------
cah_scenarios <- function(mod, days = 180) {
  cat("\n== 4. Treatment scenarios, classic salt-wasting adult (180 days) ==\n")
  m <- cah_steady(mod, pheno = "SW")
  fc <- ev_FC(100, days = days)
  scn <- list(
    "1 untreated"                    = NULL,
    "2 HC 20 mg/d TID + FC"          = comb_ev(ev_HC(20, days = days), fc),
    "3 HC 30 mg/d TID + FC"          = comb_ev(ev_HC(30, days = days), fc),
    "4 prednisolone 5 mg/d BID + FC" = comb_ev(ev_PRED(5, days = days), fc),
    "5 dexamethasone 0.5 mg + FC"    = comb_ev(ev_DEX(0.5, days = days), fc),
    "6 crinecerfont 100 BID + HC 13 + FC" =
      comb_ev(ev_CRINE(100, days = days), ev_HC(13, days = days), fc),
    "7 tildacerfont 400 QD + HC 13 + FC" =
      comb_ev(ev_TILD(400, days = days), ev_HC(13, days = days), fc))
  tab <- do.call(rbind, lapply(names(scn), function(nm) {
    d <- sim(m, events = scn[[nm]], days = days, delta = 1)
    data.frame(scenario = nm, OHP_nmol = morning(d, "OHP_nmol"),
               A4_ngdL = morning(d, "A4_ngdL"),
               ACTH_pgmL = morning(d, "ACTH_pgmL"),
               cortisol = tail_mean(d, "cortisol", 7),
               GCidx = tail_mean(d, "GC_index", 7),
               aldo = tail_mean(d, "aldo_pmol", 7),
               PRA = tail_mean(d, "PRA_ngmLh", 7),
               K = tail_mean(d, "K_mmol", 7),
               BMD_Z = d$BMD_Z[nrow(d)])
  }))
  print(tab, digits = 3, row.names = FALSE)
  invisible(tab)
}

## ---------------------------------------------------------------------------
## 5. CRF1 antagonist phase 2 trials
## ---------------------------------------------------------------------------
cah_crf1_phase2 <- function(mod, hc = 20) {
  cat("\n== 5. CRF1 antagonist phase 2: 14 days, glucocorticoid dose unchanged ==\n")
  m <- cah_steady(mod, pheno = "SW")
  base <- sim(m, events = comb_ev(ev_HC(hc, days = 30), ev_FC(100, days = 30)),
              days = 28, delta = 0.5)
  b <- c(ACTH = morning(base, "ACTH_pgmL", 28), OHP = morning(base, "OHP_nmol", 28),
         A4 = morning(base, "A4_nmol", 28))
  m2 <- carry(m, base)
  run <- function(ev_drug) {
    d <- sim(m2, events = comb_ev(ev_drug, ev_HC(hc, days = 15),
                                  ev_FC(100, days = 15)), days = 14, delta = 0.5)
    a <- c(ACTH = morning(d, "ACTH_pgmL", 14), OHP = morning(d, "OHP_nmol", 14),
           A4 = morning(d, "A4_nmol", 14))
    round((a - b) / b * 100, 1)
  }
  r1 <- run(ev_CRINE(100, c(8, 20), days = 14))
  r2 <- run(ev_CRINE(50,  c(8, 20), days = 14))
  r3 <- run(ev_TILD(400,  c(8),     days = 14))
  cat(sprintf("  baseline on HC %d mg/d: ACTH %.0f pg/mL, 17-OHP %.0f nmol/L, A4 %.1f nmol/L\n",
              hc, b["ACTH"], b["OHP"], b["A4"]))
  cat(sprintf("  crinecerfont 100 mg BID  model %+.0f / %+.0f / %+.0f %%  | observed -66 / -64 / -64 (ACTH/17OHP/A4)\n",
              r1["ACTH"], r1["OHP"], r1["A4"]))
  cat(sprintf("  crinecerfont  50 mg BID  model %+.0f / %+.0f / %+.0f %%  | observed -57 / -69 / -58 (adolescents)\n",
              r2["ACTH"], r2["OHP"], r2["A4"]))
  cat(sprintf("  tildacerfont 400 mg QD   model %+.0f / %+.0f / %+.0f %%  | observed -59..-28 / -38..0 / -24..-18\n",
              r3["ACTH"], r3["OHP"], r3["A4"]))
  invisible(rbind(crine100 = r1, crine50 = r2, tilda400 = r3))
}

## ---------------------------------------------------------------------------
## 6. glucocorticoid dose vs androstenedione control
## ---------------------------------------------------------------------------
cah_dose_reduction <- function(mod, doses = c(30, 25, 20, 17, 15, 13, 11, 9)) {
  cat("\n== 6. Glucocorticoid dose vs androstenedione, with and without\n")
  cat("      crinecerfont 100 mg BID (CAHtalyst dose-reduction logic) ==\n")
  m <- cah_steady(mod, pheno = "SW")
  tab <- do.call(rbind, lapply(doses, function(mgd) {
    one <- function(crine) {
      evs <- comb_ev(ev_HC(mgd, days = 70), ev_FC(100, days = 70),
                     if (crine) ev_CRINE(100, days = 70) else NULL)
      d <- sim(m, events = evs, days = 70, delta = 1)
      c(A4 = morning(d, "A4_ngdL", 70), GCidx = tail_mean(d, "GC_index", 7))
    }
    a <- one(FALSE); b <- one(TRUE)
    data.frame(HC_mg_day = mgd, HC_mgm2 = mgd / 1.73,
               A4_ngdL_noDrug = unname(a["A4"]), A4_ngdL_crine = unname(b["A4"]),
               GC_index = unname(a["GCidx"]))
  }))
  print(tab, digits = 3, row.names = FALSE)
  cat("  trial definition of control: A4 <= 120% of baseline or within the\n")
  cat("  reference range (about <= 250 ng/dL)\n")
  invisible(tab)
}

## ---------------------------------------------------------------------------
## 7. CAHtalyst Adult week 4, virtual population
## ---------------------------------------------------------------------------
cah_vpop <- function(mod, n = 60, seed = 240816, hc_mgm2 = 17.6, weeks = 4,
                     ULN = 290, quiet = FALSE) {
  set.seed(seed)
  ## Between-patient variability.  CAHtalyst Adult enrolled patients whose
  ## androstenedione was ABOVE the reference range on a stable glucocorticoid
  ## dose, so the same entry criterion is applied to the virtual patients
  ## (ULN = 290 ng/dL); the unselected population is reported as well.
  f21v   <- pmin(exp(rnorm(n, log(0.0015), 0.9)), 0.03)
  emaxv  <- pmax(0.4, rnorm(n, 1.5, 0.35))
  ic50v  <- exp(rnorm(n, log(2.5), 0.30))
  lyasev <- exp(rnorm(n, log(0.30), 0.45))      # CYP17A1 lyase activity
  rmaxv  <- pmax(3, rnorm(n, 9, 2.5))           # adrenal ACTH responsiveness
  clv    <- exp(rnorm(n, log(14), 0.35))
  hc     <- hc_mgm2 * 1.73
  rows <- lapply(seq_len(n), function(i) {
    m <- cah_steady(mod, f21 = f21v[i], Emax_adr = emaxv[i], IC50fb = ic50v[i],
                    b_lyase = lyasev[i], Rmax_ACTH = rmaxv[i],
                    CRINE_CL = clv[i], years = 3)
    ev_base <- comb_ev(ev_HC(hc, days = 7 * weeks + 30),
                       ev_FC(100, days = 7 * weeks + 30))
    ri <- sim(m, events = ev_base, days = 28, delta = 1)
    m2 <- carry(m, ri)
    base <- morning(ri, "A4_ngdL", 28)
    d_pbo <- sim(m2, events = ev_base, days = 7 * weeks, delta = 1)
    d_crn <- sim(m2, events = comb_ev(ev_base, ev_CRINE(100, days = 7 * weeks + 1)),
                 days = 7 * weeks, delta = 1)
    data.frame(id = i, f21 = f21v[i], base_ngdL = base,
               placebo = morning(d_pbo, "A4_ngdL", 7 * weeks),
               crinecerfont = morning(d_crn, "A4_ngdL", 7 * weeks),
               GC_index = tail_mean(d_crn, "GC_index", 7))
  })
  d <- do.call(rbind, rows)
  enrol <- d[d$base_ngdL > ULN, , drop = FALSE]
  mk <- function(x, lab) data.frame(
    population = lab, n = nrow(x), base_ngdL = mean(x$base_ngdL),
    placebo_wk = mean(x$placebo), crine_wk = mean(x$crinecerfont),
    d_placebo = mean(x$placebo - x$base_ngdL),
    d_crine = mean(x$crinecerfont - x$base_ngdL))
  agg <- rbind(mk(d, "all virtual patients"),
               if (nrow(enrol) > 2) mk(enrol, "A4 > ULN (trial entry)") else NULL)
  if (!quiet) {
    cat("\n== 7. CAHtalyst Adult week 4, virtual population (n = ", n, ") ==\n", sep = "")
    print(agg, digits = 3, row.names = FALSE)
    cat("  observed (PMID 38828955): baseline A4 620 ng/dL, week-4 change\n")
    cat("  -299 ng/dL on crinecerfont and +45.5 ng/dL on placebo\n")
  }
  attr(agg, "patients") <- d
  invisible(agg)
}

## ---------------------------------------------------------------------------
## 8. salt-wasting axis
## ---------------------------------------------------------------------------
cah_crisis <- function(mod) {
  cat("\n== 8. Salt-wasting axis: mineralocorticoid dose and salt intake ==\n")
  m <- cah_steady(mod, pheno = "SW")
  arms <- list(
    "HC 20, no fludrocortisone" = list(ev_HC(20, days = 40), 1),
    "HC 20 + FC 50 mcg"         = list(comb_ev(ev_HC(20, days = 40), ev_FC(50, days = 40)), 1),
    "HC 20 + FC 100 mcg"        = list(comb_ev(ev_HC(20, days = 40), ev_FC(100, days = 40)), 1),
    "HC 20 + FC 200 mcg"        = list(comb_ev(ev_HC(20, days = 40), ev_FC(200, days = 40)), 1),
    "HC 20 + FC 100 + salt x2"  = list(comb_ev(ev_HC(20, days = 40), ev_FC(100, days = 40)), 2),
    "nothing at all"            = list(NULL, 1))
  tab <- do.call(rbind, lapply(names(arms), function(nm) {
    mm <- mrgsolve::param(m, SALT = arms[[nm]][[2]])
    d <- sim(mm, events = arms[[nm]][[1]], days = 30, delta = 1)
    data.frame(arm = nm, K_mmol = tail_mean(d, "K_mmol", 5),
               PRA = tail_mean(d, "PRA_ngmLh", 5),
               ECFdef_pct = tail_mean(d, "ECF_deficit", 5),
               aldo = tail_mean(d, "aldo_pmol", 5),
               crisis_hours = sum(d$crisis > 0))
  }))
  print(tab, digits = 3, row.names = FALSE)
  invisible(tab)
}

## ---------------------------------------------------------------------------
## 9. growth: the two-sided risk
## ---------------------------------------------------------------------------
cah_growth <- function(mod, from_age = 4, to_age = 18) {
  cat(sprintf("\n== 9. Growth from age %d to %d, salt-wasting boy ==\n",
              from_age, to_age))
  yrs <- to_age - from_age
  nd <- ceiling(yrs * 365)
  m0 <- mrgsolve::param(cah_steady(mod, pheno = "SW"), AGE = from_age, BSA = 1.0)
  tab <- do.call(rbind, lapply(c(8, 11, 13, 15, 18, 25), function(mgm2) {
    d <- sim(m0, events = comb_ev(ev_HC(mgm2, days = nd), ev_FC(100, days = nd)),
             days = yrs * 365, delta = DAY * 7)
    data.frame(HC_mgm2 = mgm2, A4_nmol = tail_mean(d, "A4_nmol", 60),
               GCidx = tail_mean(d, "GC_index", 60),
               boneage_adv = d$boneage_adv[nrow(d)],
               height_SDS = d$height_sds[nrow(d)], BMD_Z = d$BMD_Z[nrow(d)])
  }))
  print(tab, digits = 3, row.names = FALSE)
  d <- sim(m0, events = comb_ev(ev_HC(9, days = nd), ev_FC(100, days = nd),
                                ev_CRINE(50, days = nd)),
           days = yrs * 365, delta = DAY * 7)
  cat(sprintf("  HC 9 mg/m2/d + crinecerfont 50 mg BID: A4 %.1f nmol/L, bone age %+.2f y, height %+.2f SDS, BMD Z %+.2f\n",
              tail_mean(d, "A4_nmol", 60), d$boneage_adv[nrow(d)],
              d$height_sds[nrow(d)], d$BMD_Z[nrow(d)]))
  cat("  observed: classic CAH adult height about -1.0 to -1.4 SDS (PMID 20823467)\n")
  invisible(tab)
}

## ---------------------------------------------------------------------------
## 10. male gonadal axis
## ---------------------------------------------------------------------------
cah_male_axis <- function(mod) {
  cat("\n== 10. Adrenal androgen excess and the gonadal axis (men) ==\n")
  m <- cah_steady(mod, pheno = "SW", SEX = 1)
  arms <- list(
    "HC 20 mg/d" = comb_ev(ev_HC(20, days = 90), ev_FC(100, days = 90)),
    "HC 20 + tildacerfont 400 QD" = comb_ev(ev_HC(20, days = 90), ev_FC(100, days = 90),
                                            ev_TILD(400, days = 90)),
    "HC 20 + crinecerfont 100 BID" = comb_ev(ev_HC(20, days = 90), ev_FC(100, days = 90),
                                             ev_CRINE(100, days = 90)))
  tab <- do.call(rbind, lapply(names(arms), function(nm) {
    d <- sim(m, events = arms[[nm]], days = 84, delta = 1)
    data.frame(arm = nm, A4_ngdL = morning(d, "A4_ngdL", 84),
               T_ngdL = morning(d, "T_ngdL", 84),
               A4_T = morning(d, "A4_T_ratio", 84),
               LH_IUL = tail_mean(d, "LH_IUL", 7))
  }))
  print(tab, digits = 3, row.names = FALSE)
  cat("  observed (tildacerfont 400 mg QD, 12 weeks, PMID 37284216):\n")
  cat("  A4/T 2.44 -> 0.68, LH 0.44 -> 0.87 IU/L\n")
  invisible(tab)
}

## ---------------------------------------------------------------------------
## everything
## ---------------------------------------------------------------------------
cah_report <- function(mod, vpop_n = 40) {
  invisible(list(
    steady     = cah_steady_state_check(mod),
    phenotypes = cah_phenotypes(mod),
    hc_pk      = cah_hc_pk(mod),
    scenarios  = cah_scenarios(mod),
    phase2     = cah_crf1_phase2(mod),
    dose_red   = cah_dose_reduction(mod),
    vpop       = cah_vpop(mod, n = vpop_n),
    crisis     = cah_crisis(mod),
    growth     = cah_growth(mod),
    male       = cah_male_axis(mod)))
}
