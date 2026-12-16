## =============================================================================
## Congenital Adrenal Hyperplasia (CAH) - 21-Hydroxylase Deficiency
## QSP model, mrgsolve implementation --- VERSION 2 (2026-12-16 rebuild)
## =============================================================================
##
## WHY v2 EXISTS
## -------------
## v1 (committed with the original model) never compiled: it had four
## independent fatal errors ($SET without a comma, an `=` instead of `:` in an
## annotated $INIT block, $CMT and $INIT both declaring the same 30 names, and
## two C++ variables declared in one `double` statement). When those were
## patched by hand during the 2026-12-16 validation it ran, and every
## prediction was wrong: the CRH compartment relaxed to 0.043 instead of its
## stated baseline of 1.0, ACTH fell from 50 to 0.016 pmol/L (0.36 pg/mL) in a
## disease whose defining feature is ACTH excess, 17-OHP fell from 120 to 0.055
## nmol/L, cortisol reached 2e-4 nmol/L for BOTH the CAH and the "normal"
## genotype, aldosterone was 91 pmol/L in salt-wasting CAH (no salt wasting),
## and because growth was written with per-year coefficients inside a per-hour
## ODE, one simulated year produced a height of -181 SDS and a bone age 421
## years ahead of chronological. Nothing in v1 was salvageable, so v2 is a
## rebuild.
##
## WHAT v2 DOES DIFFERENTLY
## ------------------------
##  1. Zonal adrenal.  The zona fasciculata/reticularis (ACTH-driven, cortisol
##     and androgen) and the zona glomerulosa (renin/angiotensin-driven,
##     aldosterone) are separate chains that share only the CYP21A2 block.
##     This is what makes salt wasting fall out of the model instead of being
##     imposed: renin rises, but renin acts on CYP11B2, which is DOWNSTREAM of
##     the block, so it cannot rescue aldosterone. In v1 renin fed aldosterone
##     directly and bypassed the enzyme defect entirely.
##  2. One closed feedback loop.  cortisol -| ACTH -> adrenal trophic mass ->
##     steroid flux -> cortisol. Disease is produced by ONE parameter,
##     CYP21A2_res (residual 21-hydroxylase activity as a fraction of normal).
##     At CYP21A2_res = 1 the model is a normal adult; nothing else changes.
##  3. Every rate is per hour.  Growth, bone age and BMD carry an explicit
##     1/HRS_PER_YR factor, and bone age is a state in years (BA_Y) whose
##     advance over chronological age (AGE_Y, also a state) is a capture.
##  4. PK compartments hold amounts (mg); concentrations are computed. v1's
##     two-compartment transfers mixed a concentration and an amount and did
##     not conserve drug.
##  5. Sodium balance is a state, so a salt-wasting crisis (falling serum Na,
##     rising K, rising renin) can actually be simulated, and stress dosing can
##     rescue it.
##
## CALIBRATION ANCHORS (all verified in cah_references.md)
## -------------------------------------------------------
##   Normal adult, CYP21A2_res = 1:
##     cortisol daily mean ~250 nmol/L, ACTH ~30 pg/mL, 17-OHP < 6 nmol/L,
##     androstenedione 3-10 nmol/L, aldosterone 150-400 pmol/L, PRA index 1.
##   Untreated classic salt-wasting CAH (CYP21A2_res ~ 0.002):
##     17-OHP > 150 nmol/L (>5,000 ng/dL), ACTH > 200 pg/mL, androstenedione
##     > 25 nmol/L, cortisol < 100 nmol/L, aldosterone < 60 pmol/L with PRA
##     >10x normal, hyponatraemia with hyperkalaemia.
##     (Speiser 2018 Endocrine Society guideline; Claahsen-van der Grinten
##     2022 Endocr Rev; Pang 1988 newborn-screening series.)
##   Non-classic CAH (CYP21A2_res ~ 0.30): 17-OHP 6-30 nmol/L baseline,
##     normal cortisol and aldosterone, mild androgen excess.
##   Crinecerfont, CAHtalyst Adult (Auchus 2024 NEJM): 100 mg BID on top of a
##     stable supraphysiologic glucocorticoid dose lowered androstenedione by
##     roughly half at week 4 and allowed the glucocorticoid dose to be cut
##     ~27% by week 24 while androstenedione stayed controlled.
##   Crinecerfont, CAHtalyst Pediatric (Sarafoglou 2024 NEJM): comparable
##     androstenedione fall, ~18% glucocorticoid dose reduction at week 28.
##   Tildacerfont phase 2 (Sarafoglou 2021 JCEM): in poorly controlled adults
##     400 mg QD lowered 17-OHP and androstenedione substantially but did not
##     normalise them in all patients.
##   Hydrocortisone PK: Charmandari 2001 J Endocrinol / JCEM 2001 (CAH),
##     Mah 2004 Clin Endocrinol (weight-related dosing).
##
## HOW TO USE
## ----------
##   source("cah_mrgsolve_model.R")          # builds `cah_mod`, runs scenarios
##   options(cah.model.only = TRUE); source(...)   # builds the model only
##     (the Shiny app does this)
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

CAH_MODEL_ONLY <- isTRUE(getOption("cah.model.only", FALSE))

# =============================================================================
# Model code
# =============================================================================
cah_model_code <- '
$PROB
CAH (21-hydroxylase deficiency) QSP model v2
Zonal adrenal steroidogenesis, closed HPA feedback, sodium balance,
growth/bone, PK-PD for HC / prednisolone / dexamethasone / fludrocortisone /
crinecerfont / tildacerfont. All rates per hour.

$PARAM @annotated
// ---------------- genotype ----------------
CYP21A2_res  : 0.0005: Residual 21-hydroxylase activity, fraction of normal (1=normal, 0.0005=SW, 0.015=SV, 0.15=NC)

// ---------------- body size ----------------
WT           : 0.0   : Body weight (kg); 0 = derive from age
WT_REF       : 70.0  : Reference adult weight (kg) for allometric scaling

// ---------------- CRH / ACTH ----------------
kout_CRH     : 1.2   : CRH turnover (1/h)
CRH_ss       : 1.0   : CRH set point (normalized)
fb_CRH       : 0.60  : Max fractional GC inhibition of CRH drive
IC50_CRH     : 250.0 : GC-equivalent for half-maximal CRH inhibition (nmol/L)
kin_ACTH     : 251.0 : ACTH synthesis rate constant (pmol/L/h)
kout_ACTH    : 2.80  : ACTH elimination (1/h; t-half ~15 min)
IC50_GC      : 80.0  : GC-equivalent for half-maximal ACTH inhibition (nmol/L)
n_GC         : 2.20  : Hill coefficient, GC feedback on ACTH
circ_amp     : 0.55  : Circadian amplitude of ACTH drive (fraction)
circ_peak_h  : 6.0   : Clock hour of peak ACTH drive
AVP_tone     : 0.10  : CRF1-independent (AVP) fraction of ACTH drive

// ---------------- adrenal trophic mass ----------------
ACTH_ref     : 6.6   : Reference adult ACTH (pmol/L; ~30 pg/mL)
k_adr        : 0.00139 : Adrenal mass turnover (1/h; t-half ~3 weeks)
ADR_max      : 3.0   : Maximum adrenal hyperplasia (x normal)
adr_pow      : 0.50  : ACTH exponent for trophic drive

// ---------------- zona fasciculata / reticularis ----------------
Vmax_ZF      : 788.0 : Max StAR/CYP11A1 flux into ZF pregnenolone (nmol/L/h)
Km_ACTH      : 8.0   : ACTH for half-maximal steroidogenic flux (pmol/L)
k_17a        : 1.20  : CYP17A1 17a-hydroxylase, PREG -> 17OH-PREG (1/h)
k_3b_zf      : 0.20  : HSD3B2, PREG -> PROG (1/h)
k_3b         : 0.80  : HSD3B2, 17OH-PREG -> 17-OHP (1/h)
k_lyase      : 0.08  : CYP17A1 17,20-lyase, 17OH-PREG -> DHEA (1/h)
k_17a_prog   : 0.50  : CYP17A1, PROG -> 17-OHP (1/h)
k_21         : 40.0  : CYP21A2 rate constant at full activity (1/h)
k_11b1       : 20.0  : CYP11B1, 11-deoxycortisol -> cortisol (1/h)
k_shunt      : 0.070 : 17-OHP -> androstenedione shunt incl. backdoor route (1/h)
k_dhea_a4    : 0.30  : DHEA -> androstenedione (1/h)
k_a4_t       : 0.060 : Androstenedione -> testosterone, peripheral (1/h)

// ---------------- zona glomerulosa ----------------
Vmax_ZG      : 0.550 : Max flux into ZG progesterone (nmol/L/h)
k_11b2       : 6.0   : CYP11B2, DOC -> corticosterone (1/h, at normal AngII)
k_as         : 3.0   : Aldosterone synthase, corticosterone -> aldosterone (1/h, at normal AngII)
ZG_pow       : 0.60  : Renin/AngII exponent on ZG drive
ZG_max       : 4.0   : Maximum ZG drive multiplier

// ---------------- steroid clearances ----------------
kcl_PREG     : 0.60  : Pregnenolone clearance (1/h)
kcl_PROG     : 0.90  : Progesterone clearance (1/h)
kcl_P17PREG  : 0.60  : 17OH-pregnenolone clearance (1/h)
kcl_OHP17    : 0.90  : 17-OHP clearance (1/h; t-half ~45 min)
kcl_S11D     : 0.90  : 11-deoxycortisol clearance (1/h)
kcl_CORT     : 0.42  : Cortisol clearance (1/h; t-half ~100 min)
kcl_DHEA     : 1.00  : DHEA clearance (1/h)
kcl_A4       : 0.60  : Androstenedione clearance (1/h)
kcl_T        : 0.30  : Testosterone clearance (1/h)
kcl_DOC      : 0.90  : DOC clearance (1/h)
kcl_CORTB    : 0.90  : Corticosterone clearance (1/h)
kcl_ALD      : 1.40  : Aldosterone clearance (1/h; t-half ~30 min)
GONADAL_T    : 0.0   : Gonadal testosterone input (nmol/L/h; 0=prepubertal/female)

// ---------------- renin / sodium ----------------
ALD_ref      : 250.0 : Reference aldosterone (pmol/L)
DOC_MC_rel   : 0.02  : DOC mineralocorticoid potency relative to aldosterone (molar)
FC_MC_rel    : 0.20  : Fludrocortisone MC potency relative to aldosterone (molar)
HC_MC_rel    : 0.0003: Hydrocortisone MC potency relative to aldosterone (molar)
MC50         : 0.229 : MC activity for half-maximal renin suppression (x normal)
MC50r        : 0.300 : MC activity for half-maximal renal Na retention
RENIN_max    : 20.0  : Maximum PRA (x normal)
k_renin      : 0.35  : Renin turnover (1/h)
k_na_loss    : 1.10  : Max renal Na loss rate when MC absent (mmol/kg/h-equivalent)
k_na_rep     : 0.060 : Na repletion by intake/thirst (1/h)
NADEF_max    : 16.0  : Maximum attainable Na/volume deficit (self-limiting GFR fall)
NA_SENS      : 0.85  : Serum Na fall per unit Na deficit (mmol/L per unit)
K_SENS       : 0.32  : Serum K rise per unit Na deficit (mmol/L per unit)
NA_BASE      : 140.0 : Normal serum sodium (mmol/L)
K_BASE       : 4.10  : Normal serum potassium (mmol/L)
STRESS       : 0.0   : Intercurrent illness index (0=well, 1=major illness)
stress_na    : 1.50  : Multiplier on Na loss per unit stress
stress_need  : 2.00  : Multiplier on GC requirement per unit stress

// ---------------- growth / bone ----------------
HRS_PER_YR   : 8766.0 : Hours per year
A4_ref_age   : 3.0   : Age-appropriate androstenedione (nmol/L)
K_andro      : 12.0  : Androgen excess index giving half-maximal growth/bone effect
K_gcx        : 1.0   : GC excess index giving half-maximal growth suppression
k_ba         : 0.90  : Maximum bone-age acceleration above 1.0 (yr/yr)
BA_max_rate  : 3.0   : Maximum bone-age advance rate (yr/yr)
HV_A         : 13.5  : Pre-pubertal height-velocity scale (cm/yr)
HV_B         : 0.130 : Pre-pubertal height-velocity decay with bone age (1/yr)
HV_PUB       : 5.0   : Pubertal growth-spurt amplitude (cm/yr)
BA_PUB       : 12.5  : Bone age at peak height velocity (yr)
BA_PUB_SD    : 1.80  : Width of the pubertal spurt in bone-age years
HV_POW       : 0.60  : Exponent coupling height velocity to bone-age velocity
k_gv_gc      : 0.35  : Max fractional height-velocity loss from GC excess
HT_REF_ADULT : 170.0 : Reference adult height (cm)
HT_SD        : 7.00  : Adult height SD (cm)
GC_physio    : 250.0 : Physiologic daily-mean GC equivalent (nmol/L)
keo_GC       : 0.0417: Rate of the 24 h GC exposure average (1/h)
k_bmd_gc     : 0.045 : Max BMD loss per yr from GC excess
k_bmd_rec    : 0.080 : BMD recovery (1/yr)
EPIPHYS_BA   : 15.5  : Bone age at which linear growth stops (yr)

// ---------------- hydrocortisone PK ----------------
HC_F   : 0.95 : HC oral bioavailability
HC_ka  : 2.00 : HC absorption (1/h)
HC_CL  : 14.0 : HC clearance (L/h)
HC_V1  : 22.0 : HC central volume (L)
HC_Q   : 6.00 : HC intercompartmental clearance (L/h)
HC_V2  : 10.0 : HC peripheral volume (L)
HC_nM  : 2759.0 : nmol/L per mg/L hydrocortisone
HC_pot : 1.00 : HC glucocorticoid potency (reference)

// ---------------- prednisolone PK ----------------
PRED_F  : 0.82 : Prednisolone bioavailability
PRED_ka : 2.00 : Prednisolone absorption (1/h)
PRED_CL : 10.5 : Prednisolone clearance (L/h)
PRED_V  : 35.0 : Prednisolone volume (L)
PRED_nM : 2775.0 : nmol/L per mg/L prednisolone
PRED_pot: 4.00 : Prednisolone GC potency (molar, vs cortisol)

// ---------------- dexamethasone PK ----------------
DEX_F  : 0.78 : Dexamethasone bioavailability
DEX_ka : 1.80 : Dexamethasone absorption (1/h)
DEX_CL : 6.00 : Dexamethasone clearance (L/h)
DEX_V  : 40.0 : Dexamethasone volume (L)
DEX_nM : 2548.0 : nmol/L per mg/L dexamethasone
DEX_pot: 25.0 : Dexamethasone GC potency (molar, vs cortisol)

// ---------------- fludrocortisone PK ----------------
FC_F  : 0.90 : Fludrocortisone bioavailability
FC_ka : 3.00 : Fludrocortisone absorption (1/h)
FC_CL : 10.0 : Fludrocortisone clearance (L/h)
FC_V  : 30.0 : Fludrocortisone volume (L)
FC_nM : 2628.0 : nmol/L per mg/L fludrocortisone
FC_GC_pot : 12.0 : Fludrocortisone glucocorticoid potency (molar, vs cortisol)
keo_FC    : 0.045: Fludrocortisone MR effect-compartment rate (1/h; t-half ~15 h)

// ---------------- crinecerfont PK/PD ----------------
CRINE_F   : 0.50 : Crinecerfont bioavailability
CRINE_ka  : 1.20 : Crinecerfont absorption (1/h)
CRINE_CL  : 12.0 : Crinecerfont clearance (L/h)
CRINE_V   : 130.0: Crinecerfont volume (L)
CRINE_IC50: 0.045: Crinecerfont plasma conc for half-maximal CRF1 block (mg/L)
CRINE_n   : 1.50 : Crinecerfont Hill coefficient

// ---------------- tildacerfont PK/PD ----------------
TILD_F   : 0.65 : Tildacerfont bioavailability
TILD_ka  : 0.80 : Tildacerfont absorption (1/h)
TILD_CL  : 12.0 : Tildacerfont clearance (L/h)
TILD_V1  : 80.0 : Tildacerfont central volume (L)
TILD_Q   : 4.00 : Tildacerfont intercompartmental clearance (L/h)
TILD_V2  : 120.0: Tildacerfont peripheral volume (L)
TILD_IC50: 0.180: Tildacerfont plasma conc for half-maximal CRF1 block (mg/L)
TILD_n   : 1.20 : Tildacerfont Hill coefficient
CRF_Emax : 0.90 : Maximum achievable CRF1-pathway block (AVP drive is spared)

$CMT @annotated
CIRC1    : Circadian oscillator, cosine component (peak = 1)
CIRC2    : Circadian oscillator, sine component
GC_AVG   : 24 h running average of GC-equivalent exposure (nmol/L)
CRH      : Hypothalamic CRH drive (normalized)
ACTH     : Plasma ACTH (pmol/L)
ADR      : Adrenal ZF/ZR trophic mass (x normal)
PREG     : ZF pregnenolone (nmol/L)
PROG     : ZF progesterone (nmol/L)
P17PREG  : 17OH-pregnenolone (nmol/L)
OHP17    : 17-hydroxyprogesterone (nmol/L)
S11D     : 11-deoxycortisol, compound S (nmol/L)
CORTISOL : Endogenous cortisol (nmol/L)
DHEA     : DHEA (nmol/L)
A4       : Androstenedione (nmol/L)
TESTO    : Testosterone (nmol/L)
PROG_ZG  : ZG progesterone (nmol/L)
DOC      : 11-deoxycorticosterone, zona glomerulosa (nmol/L)
DOCF     : 11-deoxycorticosterone, zona fasciculata origin (nmol/L)
CORTB    : Corticosterone (nmol/L)
ALDOST   : Aldosterone (pmol/L)
RENIN    : Plasma renin activity index (x normal)
NADEF    : Sodium/volume deficit (normalized)
AGE_Y    : Chronological age (yr)
BA_Y     : Bone age (yr)
HT_CM    : Height (cm)
BMD      : Lumbar BMD (x normal)
HC_GUT   : Hydrocortisone gut (mg)
HC_C     : Hydrocortisone central (mg)
HC_P     : Hydrocortisone peripheral (mg)
PRED_GUT : Prednisolone gut (mg)
PRED_C   : Prednisolone central (mg)
DEX_GUT  : Dexamethasone gut (mg)
DEX_C    : Dexamethasone central (mg)
FC_GUT   : Fludrocortisone gut (mg)
FC_C     : Fludrocortisone central (mg)
FC_E     : Fludrocortisone MR effect-site concentration (mg/L)
CRINE_GUT: Crinecerfont gut (mg)
CRINE_C  : Crinecerfont central (mg)
TILD_GUT : Tildacerfont gut (mg)
TILD_C   : Tildacerfont central (mg)
TILD_P   : Tildacerfont peripheral (mg)

$OMEGA @annotated @block
e_res   : 0.250 : IIV on residual CYP21A2 activity (log)
e_hccl  : 0.00 0.090 : IIV on hydrocortisone clearance (log)
e_adh   : 0.00 0.00 0.120 : IIV on adherence / exposure (log)

$MAIN
// Only quantities that are constant between records belong here: anything
// state-dependent must live in $ODE, because $MAIN is evaluated ONCE per
// output record. (v2 of this model briefly had the whole feedback structure
// in $MAIN, which made androstenedione depend on the OUTPUT GRID -- 77 nmol/L
// on a 15 min grid versus 143 nmol/L on a 4 h grid for the same patient.)
double RES    = CYP21A2_res * exp(e_res);
double HC_CLe = HC_CL * exp(e_hccl);
double ADH    = exp(e_adh);
double k21e   = k_21 * RES;
$ODE
// ---- circadian drive -----------------------------------------------------
// CIRC1/CIRC2 are an exact harmonic oscillator, so the circadian signal is a
// true function of integration time. Writing it as cos(SOLVERTIME) instead
// made the whole solution depend on the OUTPUT grid, because the explicit
// clock was only refreshed once per output record: with a 4 h grid the model
// held the morning ACTH peak for four hours and androstenedione came out
// nearly twice as high as with a 15 min grid.
double w = 2.0 * M_PI / 24.0;
dxdt_CIRC1 =  w * CIRC2;
dxdt_CIRC2 = -w * CIRC1;
double circ = 1.0 + circ_amp * CIRC1;
if (circ < 0.05) circ = 0.05;

// ======================= body size and drug exposure ====================
// Body weight: supplied, or a simple paediatric curve, so that the same
// milligram dose produces a child-appropriate exposure. All clearances scale
// as WT^0.75 and all volumes as WT.
double WTi = WT;
if (WTi <= 0.0) WTi = 8.0 + 2.5 * AGE_Y;
if (WTi > WT_REF) WTi = WT_REF;
double SF_CL = pow(WTi / WT_REF, 0.75);
double SF_V  = WTi / WT_REF;
double HC_CLi = HC_CLe * SF_CL;

double V1i    = HC_V1   * SF_V;
double V2i    = HC_V2   * SF_V;
double PREDVi = PRED_V  * SF_V;
double DEXVi  = DEX_V   * SF_V;
double FCVi   = FC_V    * SF_V;
double CRINEVi= CRINE_V * SF_V;
double TILDV1i= TILD_V1 * SF_V;
double TILDV2i= TILD_V2 * SF_V;

double HCc    = HC_C    / V1i;        // mg/L
double PREDc  = PRED_C  / PREDVi;
double DEXc   = DEX_C   / DEXVi;
double FCc    = FC_C    / FCVi;
double CRINEc = CRINE_C / CRINEVi;
double TILDc  = TILD_C  / TILDV1i;

// ---- glucocorticoid equivalent exposure (nmol/L cortisol-equivalent) ---
double GC_drug = HCc  * HC_nM   * HC_pot
               + PREDc* PRED_nM * PRED_pot
               + DEXc * DEX_nM  * DEX_pot
               + FCc  * FC_nM   * FC_GC_pot;
double GC_eq = CORTISOL + GC_drug;

// ---- CRF1 receptor blockade -------------------------------------------
double crine_occ = 0.0;
double tild_occ  = 0.0;
if (CRINEc > 0.0) crine_occ = pow(CRINEc, CRINE_n) / (pow(CRINE_IC50, CRINE_n) + pow(CRINEc, CRINE_n));
if (TILDc  > 0.0) tild_occ  = pow(TILDc,  TILD_n)  / (pow(TILD_IC50,  TILD_n)  + pow(TILDc,  TILD_n));
double CRF_block = CRF_Emax * (crine_occ + tild_occ - crine_occ * tild_occ);

// ---- GC negative feedback ---------------------------------------------
double gc_p = GC_eq;
if (gc_p < 0.0) gc_p = 0.0;
double ACTH_fb = 1.0 / (1.0 + pow(gc_p / IC50_GC, n_GC));
double CRH_target = CRH_ss * (1.0 - fb_CRH * (gc_p / (IC50_CRH + gc_p)));

// ---- ACTH drive: CRF1 pathway + AVP tone ------------------------------
double CRH_drive = CRH * (1.0 - CRF_block) * (1.0 - AVP_tone) + AVP_tone;

// ---- mineralocorticoid activity (x normal) -----------------------------
double MC_act = (ALDOST
                 + (DOC + DOCF) * 1000.0 * DOC_MC_rel
                 + FC_E * FC_nM  * 1000.0 * FC_MC_rel
                 + HCc  * HC_nM  * 1000.0 * HC_MC_rel) / ALD_ref;
// pow() of a negative base with a fractional exponent is NaN, and the solver
// can momentarily carry a state a hair below zero, so every base is clamped.
if (MC_act < 0.0) MC_act = 0.0;
double MC_occ  = pow(MC_act, 2.0)  / (pow(MC50,  2.0) + pow(MC_act, 2.0));
double MC_occr = pow(MC_act, 1.5)  / (pow(MC50r, 1.5) + pow(MC_act, 1.5));
// renal Na handling is referenced to a normal subject (MC_act = 1), so a
// normal subject has zero Na deficit by construction
double MC_ref  = 1.0 / (pow(MC50r, 1.5) + 1.0);
double na_gap  = 1.0 - MC_occr / MC_ref;
if (na_gap < 0.0) na_gap = 0.0;

// ---- zona glomerulosa drive from renin/AngII ---------------------------
double renin_p = RENIN;
if (renin_p < 0.0) renin_p = 0.0;
double ZG_drive = pow(renin_p, ZG_pow);
if (ZG_drive > ZG_max) ZG_drive = ZG_max;

// ---- adrenal trophic target -------------------------------------------
double acth_p = ACTH;
if (acth_p < 0.0) acth_p = 0.0;
double ADR_target = pow(acth_p / ACTH_ref, adr_pow);
if (ADR_target > ADR_max) ADR_target = ADR_max;
if (ADR_target < 0.20)    ADR_target = 0.20;

// ---- indices used by growth / bone ------------------------------------
double andro_idx = A4 / A4_ref_age - 1.0;
if (andro_idx < 0.0) andro_idx = 0.0;
double andro_eff = andro_idx / (andro_idx + K_andro);   // saturating
double gc_need   = GC_physio * (1.0 + (stress_need - 1.0) * STRESS);
// Growth, bone and the adequacy of replacement depend on DAILY exposure, not
// on the instantaneous concentration: a healthy person is transiently above
// 250 nmol/L every morning without being over-replaced.
double gc_idx    = GC_AVG / gc_need - 1.0;     // >0 over-replacement
double gc_defi   = -gc_idx;                     // >0 under-replacement
if (gc_idx < 0.0) gc_idx = 0.0;
if (gc_defi < 0.0) gc_defi = 0.0;
double gcx_eff = gc_idx / (gc_idx + K_gcx);             // saturating
double growing = 1.0;
if (BA_Y > EPIPHYS_BA) growing = 0.0;

// ---- ACTH-driven steroidogenic input into the zona fasciculata ----------
double V_ZF = Vmax_ZF * ADR * (acth_p / (acth_p + Km_ACTH)) * circ;

// ======================= HPA axis =======================================
dxdt_GC_AVG = keo_GC * (gc_p - GC_AVG);
dxdt_CRH  = kout_CRH * (CRH_target - CRH);
dxdt_ACTH = kin_ACTH * CRH_drive * circ * ACTH_fb - kout_ACTH * ACTH;
dxdt_ADR  = k_adr * (ADR_target - ADR);

// ======================= zona fasciculata / reticularis =================
dxdt_PREG    = V_ZF - (k_17a + k_3b_zf + kcl_PREG) * PREG;
dxdt_PROG    = k_3b_zf * PREG - (k_17a_prog + k21e + kcl_PROG) * PROG;
dxdt_P17PREG = k_17a * PREG - (k_3b + k_lyase + kcl_P17PREG) * P17PREG;
dxdt_OHP17   = k_3b * P17PREG + k_17a_prog * PROG
               - (k21e + k_shunt + kcl_OHP17) * OHP17;
dxdt_S11D    = k21e * OHP17 - (k_11b1 + kcl_S11D) * S11D;
dxdt_CORTISOL= k_11b1 * S11D - kcl_CORT * CORTISOL;
dxdt_DHEA    = k_lyase * P17PREG - (k_dhea_a4 + kcl_DHEA) * DHEA;
dxdt_A4      = k_dhea_a4 * DHEA + k_shunt * OHP17 - (k_a4_t + kcl_A4) * A4;
dxdt_TESTO   = k_a4_t * A4 + GONADAL_T - kcl_T * TESTO;

// ======================= zona glomerulosa ===============================
dxdt_PROG_ZG = Vmax_ZG * ZG_drive - (k21e + kcl_PROG) * PROG_ZG;
dxdt_DOC     = k21e * PROG_ZG - (k_11b2 * ZG_drive + kcl_DOC) * DOC;
// ZF-derived DOC circulates and is 11beta-hydroxylated to corticosterone by
// CYP11B1, but it has no access to aldosterone synthase (ZG-restricted), so it
// cannot rescue aldosterone. It is the reason plasma DOC is LOW, not high, in
// 21-hydroxylase deficiency (unlike 11beta-hydroxylase deficiency).
dxdt_DOCF    = k21e * PROG - (k_11b1 + kcl_DOC) * DOCF;
dxdt_CORTB   = k_11b2 * ZG_drive * DOC - (k_as * ZG_drive + kcl_CORTB) * CORTB;
dxdt_ALDOST  = k_as * ZG_drive * CORTB * 1000.0 - kcl_ALD * ALDOST;

// ======================= renin / sodium =================================
dxdt_RENIN = k_renin * (RENIN_max * (1.0 - MC_occ) - RENIN);
// As the deficit grows, GFR and therefore filtered sodium fall, so the loss is
// self-limiting; without this the model produces sodium concentrations that are
// incompatible with life.
double na_room = 1.0 - NADEF / NADEF_max;
if (na_room < 0.0) na_room = 0.0;
dxdt_NADEF = k_na_loss * na_gap * na_room * (1.0 + stress_na * STRESS)
             - k_na_rep * NADEF;

// ======================= growth / bone ==================================
dxdt_AGE_Y = 1.0 / HRS_PER_YR;

double ba_rate = 1.0 + k_ba * andro_eff;
if (ba_rate > BA_max_rate) ba_rate = BA_max_rate;
dxdt_BA_Y = growing * ba_rate / HRS_PER_YR + (1.0 - growing) / HRS_PER_YR;

// Height velocity is a function of BONE age, so a child whose bone age runs
// fast grows fast and then fuses early: androgen excess buys height velocity
// and pays for it with a shortened growth period. This is the mechanism that
// makes poorly controlled CAH end up SHORT despite being tall as a child.
double hv = HV_A * exp(-HV_B * BA_Y)
            + HV_PUB * exp(-0.5 * pow((BA_Y - BA_PUB) / BA_PUB_SD, 2.0));
// Linear growth and skeletal maturation accelerate together, but growth
// accelerates SUB-proportionally (HV_POW < 1). A child with androgen excess is
// therefore tall for age while growing, and loses height overall because the
// height gained per year of bone age is less than the bone age spent getting
// it. Setting HV_POW = 1 would make adult height independent of control.
double hv_tot = hv * pow(ba_rate, HV_POW) * (1.0 - k_gv_gc * gcx_eff);
if (hv_tot < 0.0) hv_tot = 0.0;
dxdt_HT_CM = growing * hv_tot / HRS_PER_YR;

dxdt_BMD = (-k_bmd_gc * gcx_eff + k_bmd_rec * (1.0 - BMD)) / HRS_PER_YR;

// ======================= PK =============================================
dxdt_HC_GUT = -HC_ka * HC_GUT;
dxdt_HC_C   = HC_F * ADH * HC_ka * HC_GUT
              - (HC_CLi / V1i) * HC_C
              - (HC_Q * SF_CL / V1i) * HC_C + (HC_Q * SF_CL / V2i) * HC_P;
dxdt_HC_P   = (HC_Q * SF_CL / V1i) * HC_C - (HC_Q * SF_CL / V2i) * HC_P;

dxdt_PRED_GUT = -PRED_ka * PRED_GUT;
dxdt_PRED_C   = PRED_F * ADH * PRED_ka * PRED_GUT - (PRED_CL * SF_CL / PREDVi) * PRED_C;

dxdt_DEX_GUT = -DEX_ka * DEX_GUT;
dxdt_DEX_C   = DEX_F * ADH * DEX_ka * DEX_GUT - (DEX_CL * SF_CL / DEXVi) * DEX_C;

dxdt_FC_GUT = -FC_ka * FC_GUT;
dxdt_FC_C   = FC_F * ADH * FC_ka * FC_GUT - (FC_CL * SF_CL / FCVi) * FC_C;
// The mineralocorticoid effect of fludrocortisone long outlasts its plasma
// concentration (biological half-life 18-36 h), so MR signalling is driven by
// an effect compartment rather than by plasma directly.
dxdt_FC_E   = keo_FC * (FCc - FC_E);

dxdt_CRINE_GUT = -CRINE_ka * CRINE_GUT;
dxdt_CRINE_C   = CRINE_F * ADH * CRINE_ka * CRINE_GUT - (CRINE_CL * SF_CL / CRINEVi) * CRINE_C;

dxdt_TILD_GUT = -TILD_ka * TILD_GUT;
dxdt_TILD_C   = TILD_F * ADH * TILD_ka * TILD_GUT
                - (TILD_CL * SF_CL / TILDV1i) * TILD_C
                - (TILD_Q * SF_CL / TILDV1i) * TILD_C + (TILD_Q * SF_CL / TILDV2i) * TILD_P;
dxdt_TILD_P   = (TILD_Q * SF_CL / TILDV1i) * TILD_C - (TILD_Q * SF_CL / TILDV2i) * TILD_P;

$TABLE
// -------------------------------------------------------------------------
// IMPORTANT: $MAIN runs BEFORE the integration step of the record being
// written, so anything captured from a $MAIN local is reported one output
// record late (a lag equal to the output interval). Every derived quantity
// below is therefore recomputed here from the CURRENT state. Only states and
// parameters may be used.
// -------------------------------------------------------------------------
double t_WT = WT;
if (t_WT <= 0.0) t_WT = 8.0 + 2.5 * AGE_Y;
if (t_WT > WT_REF) t_WT = WT_REF;
double t_SFV = t_WT / WT_REF;

double t_HCc    = HC_C    / (HC_V1   * t_SFV);
double t_PREDc  = PRED_C  / (PRED_V  * t_SFV);
double t_DEXc   = DEX_C   / (DEX_V   * t_SFV);
double t_FCc    = FC_C    / (FC_V    * t_SFV);
double t_CRINEc = CRINE_C / (CRINE_V * t_SFV);
double t_TILDc  = TILD_C  / (TILD_V1 * t_SFV);

double t_GCdrug = t_HCc  * HC_nM   * HC_pot
                + t_PREDc* PRED_nM * PRED_pot
                + t_DEXc * DEX_nM  * DEX_pot
                + t_FCc  * FC_nM   * FC_GC_pot;
double t_GCeq = CORTISOL + t_GCdrug;

double t_cocc = 0.0;
double t_tocc = 0.0;
if (t_CRINEc > 0.0) t_cocc = pow(t_CRINEc, CRINE_n) / (pow(CRINE_IC50, CRINE_n) + pow(t_CRINEc, CRINE_n));
if (t_TILDc  > 0.0) t_tocc = pow(t_TILDc,  TILD_n)  / (pow(TILD_IC50,  TILD_n)  + pow(t_TILDc,  TILD_n));
double t_block = CRF_Emax * (t_cocc + t_tocc - t_cocc * t_tocc);

double t_MC = (ALDOST
               + (DOC + DOCF) * 1000.0 * DOC_MC_rel
               + FC_E * FC_nM * 1000.0 * FC_MC_rel
               + t_HCc * HC_nM * 1000.0 * HC_MC_rel) / ALD_ref;
if (t_MC < 0.0) t_MC = 0.0;

double t_renin = RENIN;
if (t_renin < 0.0) t_renin = 0.0;
double t_ZG = pow(t_renin, ZG_pow);
if (t_ZG > ZG_max) t_ZG = ZG_max;

double t_andro = A4 / A4_ref_age - 1.0;
if (t_andro < 0.0) t_andro = 0.0;
double t_need = GC_physio * (1.0 + (stress_need - 1.0) * STRESS);
double t_gcx = GC_AVG / t_need - 1.0;
double t_gcd = -t_gcx;
if (t_gcx < 0.0) t_gcx = 0.0;
if (t_gcd < 0.0) t_gcd = 0.0;

double t_Na = NA_BASE - NA_SENS * NADEF;
double t_K  = K_BASE  + K_SENS  * NADEF;

capture ACTH_pgmL   = ACTH * 4.541;            // 1 pmol/L = 4.541 pg/mL
capture OHP17_ngdL  = OHP17 * 33.04;           // nmol/L -> ng/dL
capture A4_ngdL     = A4 * 28.64;
capture T_ngdL      = TESTO * 28.84;
capture CORT_ugdL   = CORTISOL / 27.59;        // nmol/L -> ug/dL
capture ALD_ngdL    = ALDOST / 27.74;          // pmol/L -> ng/dL
capture DOC_plasma  = DOC + DOCF;              // total circulating DOC (nmol/L)
capture GC_eq_nM    = t_GCeq;
capture GC_avg_nM   = GC_AVG;
capture GC_drug_nM  = t_GCdrug;
capture HC_mgL      = t_HCc;
capture PRED_mgL    = t_PREDc;
capture DEX_mgL     = t_DEXc;
capture FC_mgL      = t_FCc;
capture FC_eff_mgL  = FC_E;
capture CRINE_mgL   = t_CRINEc;
capture TILD_mgL    = t_TILDc;
capture CRF1_block  = t_block * 100.0;
capture MC_activity = t_MC;
capture serum_Na    = t_Na;
capture serum_K     = t_K;
capture BA_adv      = BA_Y - AGE_Y;
capture HT_SDS_ad   = (HT_CM - HT_REF_ADULT) / HT_SD;   // adult-height SDS once fused
capture growing_f   = (BA_Y > EPIPHYS_BA) ? 0.0 : 1.0;
capture adrenal_x   = ADR;
capture ZG_drive_x  = t_ZG;
capture gc_excess   = t_gcx;
capture gc_deficit  = t_gcd;
capture andro_index = t_andro;
capture andro_eff_f = t_andro / (t_andro + K_andro);
capture body_wt     = t_WT;
capture circ_drive  = 1.0 + circ_amp * CIRC1;
// Adrenal/salt-wasting crisis: hyponatraemia AND hyperkalaemia AND an
// inadequate glucocorticoid supply for the current level of stress.
capture crisis      = ((t_Na < 133.0) && (t_K > 6.0) && (t_gcd > 0.50)) ? 1.0 : 0.0;
capture res_i       = CYP21A2_res * exp(e_res);

$CAPTURE CYP21A2_res

$SET delta = 1, end = 8760, rtol = 1e-10, atol = 1e-12, maxsteps = 100000
'

# Baseline state: an adult with normal 21-hydroxylase activity. Every scenario
# starts here and the disease is produced only by lowering CYP21A2_res, so the
# genotype runs below are also a test that the normal control is a fixed point.
CAH_INIT <- c(
  # circadian phase at t = 0 (midnight) for a peak at circ_peak_h = 6:00
  CIRC1 = 0.0, CIRC2 = 1.0,
  GC_AVG = 228.0, CRH = 1.0, ACTH = 6.6, ADR = 1.0,
  PREG = 178, PROG = 0.9, P17PREG = 138, OHP17 = 2.7, S11D = 0.6,
  CORTISOL = 250, DHEA = 16, A4 = 6.7, TESTO = 1.3,
  PROG_ZG = 0.0134, DOC = 0.078, DOCF = 1.65, CORTB = 0.12, ALDOST = 257,
  RENIN = 1.0, NADEF = 0.0,
  AGE_Y = 25, BA_Y = 25, HT_CM = 170, BMD = 1.0,
  HC_GUT = 0, HC_C = 0, HC_P = 0,
  PRED_GUT = 0, PRED_C = 0, DEX_GUT = 0, DEX_C = 0,
  FC_GUT = 0, FC_C = 0, FC_E = 0, CRINE_GUT = 0, CRINE_C = 0,
  TILD_GUT = 0, TILD_C = 0, TILD_P = 0
)

cah_mod <- mcode_cache("cah_qsp_v2", cah_model_code)
cah_mod <- do.call(init, c(list(cah_mod), as.list(CAH_INIT)))

# =============================================================================
# Dosing helpers
# =============================================================================

#' Repeating oral regimen expressed as an mrgsolve event table
#' @param amt mg per administration
#' @param times clock hours of administration within a day
#' @param days number of days
#' @param cmt target compartment name
#' @param start_day first day (0-based) on which the drug is given
dose_sched <- function(amt, times, days, cmt, start_day = 0) {
  if (amt <= 0 || days <= 0) return(NULL)
  grid <- expand.grid(d = seq(start_day, days - 1), t = times)
  # mrgsolve requires event records in time order
  ev(amt = amt, time = sort(grid$d * 24 + grid$t), cmt = cmt)
}

hc_reg    <- function(mg_day, days, split = c(0.5, 0.25, 0.25),
                      times = c(7, 13, 19), start_day = 0) {
  evs <- lapply(seq_along(times), function(i)
    dose_sched(mg_day * split[i], times[i], days, "HC_GUT", start_day))
  evs <- Filter(Negate(is.null), evs)
  if (!length(evs)) return(NULL)
  Reduce(c, evs)
}
fc_reg    <- function(ug_day, days, start_day = 0)
  dose_sched(ug_day / 1000, 8, days, "FC_GUT", start_day)
pred_reg  <- function(mg_day, days, start_day = 0)
  c(dose_sched(mg_day * 0.4, 8, days, "PRED_GUT", start_day),
    dose_sched(mg_day * 0.6, 22, days, "PRED_GUT", start_day))
dex_reg   <- function(mg_day, days, start_day = 0)
  dose_sched(mg_day, 22, days, "DEX_GUT", start_day)
crine_reg <- function(mg_dose, days, start_day = 0)
  dose_sched(mg_dose, c(8, 20), days, "CRINE_GUT", start_day)
tild_reg  <- function(mg_dose, days, start_day = 0)
  dose_sched(mg_dose, 8, days, "TILD_GUT", start_day)

combine_ev <- function(...) {
  evs <- Filter(Negate(is.null), list(...))
  if (!length(evs)) return(NULL)
  Reduce(c, evs)
}

#' Run one scenario
#' @param label scenario name
#' @param pars named list of parameter overrides
#' @param events event object or NULL
#' @param days simulated days
#' @param delta output interval (h)
#' @param inits named list of init overrides
run_cah <- function(label, pars = list(), events = NULL, days = 365,
                    delta = 1, inits = list(), nid = 1, seed = NULL) {
  m <- cah_mod
  if (length(pars)) m <- do.call(param, c(list(m), pars))
  if (length(inits)) m <- do.call(init, c(list(m), inits))
  if (nid == 1) m <- zero_re(m) else if (!is.null(seed)) set.seed(seed)
  args <- list(m, end = days * 24, delta = delta)
  if (!is.null(events)) args$events <- events
  if (nid > 1) args$nid <- nid
  out <- as.data.frame(do.call(mrgsim, args))
  out$scenario <- label
  out$day <- out$time / 24
  out
}

#' Daily mean of a column over the last `n` days of a run
last_mean <- function(df, col, n = 28) {
  tmax <- max(df$time)
  sub <- df[df$time >= tmax - n * 24, , drop = FALSE]
  mean(sub[[col]], na.rm = TRUE)
}
#' Daily mean over a window of days [a, b)
win_mean <- function(df, col, a, b) {
  sub <- df[df$day >= a & df$day < b, , drop = FALSE]
  mean(sub[[col]], na.rm = TRUE)
}

# Genotype presets (residual CYP21A2 activity, fraction of normal)
CAH_GENOTYPE <- c(
  "Normal"                    = 1.0000,
  "Classic salt-wasting"      = 0.0005,
  "Classic simple-virilizing" = 0.0150,
  "Non-classic"               = 0.1500
)

# Steady state of the untreated model for a given genotype, reached by
# simulating long enough for the adrenal trophic compartment (t-half 3 weeks)
# to equilibrate.
cah_steady <- function(res, days = 365) {
  run_cah("ss", pars = list(CYP21A2_res = res), days = days, delta = 1)
}

if (!CAH_MODEL_ONLY) {

  message("Congenital adrenal hyperplasia QSP model v2 - running scenarios")

  # ===========================================================================
  # SCENARIO 1  Normal physiology (CYP21A2_res = 1) - the model's control
  # ===========================================================================
  s_normal <- run_cah("Normal physiology", list(CYP21A2_res = CAH_GENOTYPE[['Normal']]), days = 400)

  # ===========================================================================
  # SCENARIO 2  Untreated classic salt-wasting CAH
  # ===========================================================================
  s_sw <- run_cah("Untreated classic SW-CAH", list(CYP21A2_res = CAH_GENOTYPE[['Classic salt-wasting']]), days = 400)

  # ===========================================================================
  # SCENARIO 3  Untreated simple-virilizing and non-classic CAH
  # ===========================================================================
  s_sv <- run_cah("Untreated SV-CAH", list(CYP21A2_res = CAH_GENOTYPE[['Classic simple-virilizing']]), days = 400)
  s_nc <- run_cah("Untreated NC-CAH", list(CYP21A2_res = CAH_GENOTYPE[['Non-classic']]), days = 400)

  # ===========================================================================
  # SCENARIO 4  Conventional replacement: hydrocortisone 25 mg/d TID + FC 100 ug
  # ===========================================================================
  sw_init <- as.list(tail(s_sw, 1)[, mrgsolve::outvars(cah_mod)$cmt])
  ev_std <- combine_ev(hc_reg(25, 365), fc_reg(100, 365))
  s_std <- run_cah("HC 25 mg/d + FC 100 ug", list(CYP21A2_res = CAH_GENOTYPE[['Classic salt-wasting']]),
                   ev_std, days = 365, inits = sw_init)

  # ===========================================================================
  # SCENARIO 5  Supraphysiologic hydrocortisone 35 mg/d (over-replacement)
  # ===========================================================================
  ev_hi <- combine_ev(hc_reg(35, 365), fc_reg(100, 365))
  s_hi <- run_cah("HC 35 mg/d + FC (over-replacement)", list(CYP21A2_res = CAH_GENOTYPE[['Classic salt-wasting']]),
                  ev_hi, days = 365, inits = sw_init)

  # ===========================================================================
  # SCENARIO 6  Prednisolone 6 mg/d + FC
  # ===========================================================================
  ev_pred <- combine_ev(pred_reg(6, 365), fc_reg(100, 365))
  s_pred <- run_cah("Prednisolone 6 mg/d + FC", list(CYP21A2_res = CAH_GENOTYPE[['Classic salt-wasting']]),
                    ev_pred, days = 365, inits = sw_init)

  # ===========================================================================
  # SCENARIO 7  Dexamethasone 0.5 mg at night, non-classic CAH
  # ===========================================================================
  nc_init <- as.list(tail(s_nc, 1)[, mrgsolve::outvars(cah_mod)$cmt])
  s_dex <- run_cah("DEX 0.5 mg QHS (NC-CAH)", list(CYP21A2_res = CAH_GENOTYPE[['Non-classic']]),
                   dex_reg(0.5, 365), days = 365, inits = nc_init)

  # ===========================================================================
  # SCENARIO 8  Crinecerfont 100 mg BID added to HC, then GC dose reduction
  #             (CAHtalyst Adult design: 4 weeks at stable GC, then taper)
  # ===========================================================================
  # Run-in: supraphysiologic HC 30 mg/d (CAHtalyst mean baseline GC dose was
  # ~30 mg/m2/d HC-equivalent, i.e. clearly supraphysiologic).
  # CAHtalyst reported glucocorticoid dose as mg/m2/day of hydrocortisone
  # equivalent (mean ~30), which for a 1.8 m2 adult is about 50 mg/day.
  ev_runin <- combine_ev(hc_reg(45, 120), fc_reg(100, 120))
  s_runin <- run_cah("Run-in HC 45 mg/d", list(CYP21A2_res = CAH_GENOTYPE[['Classic salt-wasting']]),
                     ev_runin, days = 120, inits = sw_init)
  runin_init <- as.list(tail(s_runin, 1)[, mrgsolve::outvars(cah_mod)$cmt])

  # Placebo arm: GC unchanged for 24 weeks
  ev_plac <- combine_ev(hc_reg(45, 168), fc_reg(100, 168))
  s_plac <- run_cah("Placebo + HC 45 mg/d", list(CYP21A2_res = CAH_GENOTYPE[['Classic salt-wasting']]),
                    ev_plac, days = 168, inits = runin_init)

  # Crinecerfont arm: weeks 0-4 HC unchanged, then taper to 17 mg/d by week 12
  ev_crine <- combine_ev(
    crine_reg(100, 168),
    hc_reg(45, 28),
    hc_reg(36, 56, start_day = 28),
    hc_reg(26, 168, start_day = 84),
    fc_reg(100, 168)
  )
  s_crine <- run_cah("Crinecerfont 100 mg BID + GC taper",
                     list(CYP21A2_res = CAH_GENOTYPE[['Classic salt-wasting']]), ev_crine, days = 168,
                     inits = runin_init)

  # ===========================================================================
  # SCENARIO 9  Tildacerfont 400 mg QD added to HC 30 mg/d (phase 2 design)
  # ===========================================================================
  ev_tild <- combine_ev(tild_reg(400, 168), hc_reg(45, 168), fc_reg(100, 168))
  s_tild <- run_cah("Tildacerfont 400 mg QD + HC 45 mg/d",
                    list(CYP21A2_res = CAH_GENOTYPE[['Classic salt-wasting']]), ev_tild, days = 168,
                    inits = runin_init)

  # ===========================================================================
  # SCENARIO 10  Salt-wasting crisis: treatment interruption + illness,
  #              then stress-dose rescue
  # ===========================================================================
  # 30 days stable, then all medication stopped on day 30 with an intercurrent
  # illness, then on day 37 stress-dose HC 60 mg/d + FC restarts.
  ev_crisis <- combine_ev(
    hc_reg(25, 30), fc_reg(100, 30),
    hc_reg(60, 60, start_day = 37), fc_reg(150, 60, start_day = 37)
  )
  s_crisis_pre  <- run_cah("Crisis", list(CYP21A2_res = CAH_GENOTYPE[['Classic salt-wasting']], STRESS = 0),
                           combine_ev(hc_reg(25, 30), fc_reg(100, 30)),
                           days = 30, inits = sw_init)
  crisis_init <- as.list(tail(s_crisis_pre, 1)[, mrgsolve::outvars(cah_mod)$cmt])
  s_crisis_off <- run_cah("Crisis", list(CYP21A2_res = CAH_GENOTYPE[['Classic salt-wasting']], STRESS = 1),
                          NULL, days = 7, inits = crisis_init)
  crisis_init2 <- as.list(tail(s_crisis_off, 1)[, mrgsolve::outvars(cah_mod)$cmt])
  s_crisis_rx  <- run_cah("Crisis", list(CYP21A2_res = CAH_GENOTYPE[['Classic salt-wasting']], STRESS = 1),
                          combine_ev(hc_reg(60, 14), fc_reg(150, 14)),
                          days = 14, inits = crisis_init2)

  # ===========================================================================
  # SCENARIO 11  Childhood growth, 10 years from age 4:
  #              under-treated vs adequately treated vs over-treated SW-CAH
  # ===========================================================================
  # A 4-year-old with classic SW-CAH followed to age 20 (growth is complete
  # well before then in every arm). Height at age 4 is taken as 102 cm.
  peds_init <- modifyList(sw_init, list(AGE_Y = 4, BA_Y = 4, HT_CM = 102, BMD = 1))
  growth_years <- 16
  gd <- growth_years * 365
  peds <- function(label, hc_mg, fc_ug = 50, crine_mg = 0) {
    run_cah(label, list(CYP21A2_res = CAH_GENOTYPE[['Classic salt-wasting']]),
            combine_ev(hc_reg(hc_mg, gd), fc_reg(fc_ug, gd),
                       if (crine_mg > 0) crine_reg(crine_mg, gd) else NULL),
            days = gd, delta = 24, inits = peds_init)
  }
  # normal child control: the growth sub-model must put a healthy child at
  # roughly the reference adult height
  s_g_norm <- run_cah("Child: normal physiology",
                      list(CYP21A2_res = CAH_GENOTYPE[['Normal']]), NULL,
                      days = gd, delta = 24,
                      inits = modifyList(as.list(CAH_INIT),
                                         list(AGE_Y = 4, BA_Y = 4, HT_CM = 102)))
  s_g_none  <- peds("Child: untreated",        0)
  s_g_under <- peds("Child: under-treated",    5)
  s_g_good  <- peds("Child: conventional",    12)
  s_g_crine <- peds("Child: HC 10 + crine 50", 10, crine_mg = 50)
  s_g_over  <- peds("Child: over-treated",    22)

  # ===========================================================================
  # SCENARIO 12  Virtual population: 200 SW-CAH adults on HC 25 mg/d + FC,
  #              with and without crinecerfont 100 mg BID
  # ===========================================================================
  set.seed(20261216)
  vp_std <- run_cah("VP: HC 25 mg/d", list(CYP21A2_res = CAH_GENOTYPE[['Classic salt-wasting']]),
                    combine_ev(hc_reg(25, 120), fc_reg(100, 120)),
                    days = 120, delta = 6, inits = sw_init,
                    nid = 200, seed = 20261216)
  set.seed(20261216)
  vp_cri <- run_cah("VP: HC 25 mg/d + crinecerfont", list(CYP21A2_res = CAH_GENOTYPE[['Classic salt-wasting']]),
                    combine_ev(hc_reg(25, 120), fc_reg(100, 120),
                               crine_reg(100, 120)),
                    days = 120, delta = 6, inits = sw_init,
                    nid = 200, seed = 20261216)

  # ===========================================================================
  # Report
  # ===========================================================================
  fmt <- function(x, d = 1) formatC(x, format = "f", digits = d)
  line <- function(...) cat(sprintf(...), "\n", sep = "")

  cat("\n=====================================================================\n")
  cat(" CAH QSP v2 - steady state by genotype (daily means, final 28 days)\n")
  cat("=====================================================================\n")
  line("%-26s %9s %9s %9s %9s %9s %7s",
       "Genotype", "ACTH", "cortisol", "17-OHP", "A4", "aldo", "PRA")
  line("%-26s %9s %9s %9s %9s %9s %7s",
       "", "pg/mL", "nmol/L", "nmol/L", "nmol/L", "pmol/L", "xnorm")
  for (s in list(s_normal, s_nc, s_sv, s_sw)) {
    line("%-26s %9s %9s %9s %9s %9s %7s", s$scenario[1],
         fmt(last_mean(s, "ACTH_pgmL")), fmt(last_mean(s, "CORTISOL")),
         fmt(last_mean(s, "OHP17")), fmt(last_mean(s, "A4"), 2),
         fmt(last_mean(s, "ALDOST")), fmt(last_mean(s, "RENIN"), 2))
  }
  line("")
  line("Serum Na / K at steady state: normal %s / %s, SW-CAH %s / %s mmol/L",
       fmt(last_mean(s_normal, "serum_Na")), fmt(last_mean(s_normal, "serum_K"), 2),
       fmt(last_mean(s_sw, "serum_Na")), fmt(last_mean(s_sw, "serum_K"), 2))
  line("Adrenal trophic mass: normal %sx, SW-CAH %sx",
       fmt(last_mean(s_normal, "adrenal_x"), 2), fmt(last_mean(s_sw, "adrenal_x"), 2))

  cat("\n=====================================================================\n")
  cat(" Treatment scenarios (daily means over the final 28 days)\n")
  cat("=====================================================================\n")
  line("%-34s %9s %9s %9s %9s %7s",
       "Scenario", "ACTH", "17-OHP", "A4", "aldo", "PRA")
  for (s in list(s_sw, s_std, s_hi, s_pred, s_dex)) {
    line("%-34s %9s %9s %9s %9s %7s", s$scenario[1],
         fmt(last_mean(s, "ACTH_pgmL")), fmt(last_mean(s, "OHP17")),
         fmt(last_mean(s, "A4"), 2), fmt(last_mean(s, "ALDOST")),
         fmt(last_mean(s, "RENIN"), 2))
  }

  cat("\n=====================================================================\n")
  cat(" CRF1 antagonists\n")
  cat("=====================================================================\n")
  base_a4   <- win_mean(s_runin, "A4", 112, 120)
  base_ohp  <- win_mean(s_runin, "OHP17", 112, 120)
  w4_a4_c   <- win_mean(s_crine, "A4", 24, 28)
  w4_a4_p   <- win_mean(s_plac,  "A4", 24, 28)
  w4_ohp_c  <- win_mean(s_crine, "OHP17", 24, 28)
  w4_a4_t   <- win_mean(s_tild,  "A4", 24, 28)
  w4_ohp_t  <- win_mean(s_tild,  "OHP17", 24, 28)
  line("Run-in baseline (HC 45 mg/d): A4 %s nmol/L (%s ng/dL), 17-OHP %s nmol/L",
       fmt(base_a4, 2), fmt(base_a4 * 28.64, 0), fmt(base_ohp, 1))
  line("Crinecerfont wk4: A4 %s nmol/L (%s%%), 17-OHP %s nmol/L (%s%%)",
       fmt(w4_a4_c, 2), fmt(100 * (w4_a4_c - base_a4) / base_a4, 1),
       fmt(w4_ohp_c, 1), fmt(100 * (w4_ohp_c - base_ohp) / base_ohp, 1))
  line("Placebo    wk4: A4 %s nmol/L (%s%%)",
       fmt(w4_a4_p, 2), fmt(100 * (w4_a4_p - base_a4) / base_a4, 1))
  line("Tildacerfont wk4: A4 %s nmol/L (%s%%), 17-OHP %s nmol/L (%s%%)",
       fmt(w4_a4_t, 2), fmt(100 * (w4_a4_t - base_a4) / base_a4, 1),
       fmt(w4_ohp_t, 1), fmt(100 * (w4_ohp_t - base_ohp) / base_ohp, 1))
  line("Crinecerfont wk24 on HC 26 mg/d (-42%% GC dose): A4 %s nmol/L, CRF1 block %s%%",
       fmt(win_mean(s_crine, "A4", 160, 168), 2),
       fmt(win_mean(s_crine, "CRF1_block", 160, 168), 1))

  cat("\n=====================================================================\n")
  cat(" Salt-wasting crisis and rescue\n")
  cat("=====================================================================\n")
  line("On treatment (day 30): Na %s, K %s, aldo %s pmol/L, PRA %s",
       fmt(tail(s_crisis_pre$serum_Na, 1)), fmt(tail(s_crisis_pre$serum_K, 1), 2),
       fmt(tail(s_crisis_pre$ALDOST, 1)), fmt(tail(s_crisis_pre$RENIN, 1), 2))
  line("After 7 days off treatment + illness: Na %s, K %s, cortisol %s nmol/L, crisis flag %s",
       fmt(tail(s_crisis_off$serum_Na, 1)), fmt(tail(s_crisis_off$serum_K, 1), 2),
       fmt(tail(s_crisis_off$CORTISOL, 1)), fmt(tail(s_crisis_off$crisis, 1), 0))
  line("14 days after stress-dose rescue: Na %s, K %s, crisis flag %s",
       fmt(tail(s_crisis_rx$serum_Na, 1)), fmt(tail(s_crisis_rx$serum_K, 1), 2),
       fmt(tail(s_crisis_rx$crisis, 1), 0))

  cat("\n=====================================================================\n")
  cat(" Childhood growth: classic SW-CAH followed from age 4 to adult height\n")
  cat("=====================================================================\n")
  line("%-26s %9s %9s %9s %9s %9s", "Arm", "adult cm", "adult SDS",
       "fuse age", "BMD", "A4 nmol/L")
  for (s in list(s_g_norm, s_g_none, s_g_under, s_g_good, s_g_crine, s_g_over)) {
    fuse <- s$AGE_Y[which(s$growing_f < 0.5)[1]]
    line("%-26s %9s %9s %9s %9s %9s", s$scenario[1],
         fmt(tail(s$HT_CM, 1), 1), fmt(tail(s$HT_SDS_ad, 1), 2),
         fmt(ifelse(is.na(fuse), NA, fuse), 1),
         fmt(tail(s$BMD, 1), 3), fmt(win_mean(s, "A4", 365 * 2, 365 * 8), 1))
  }

  cat("\n=====================================================================\n")
  cat(" Virtual population (n = 200 SW-CAH adults, final 28 days)\n")
  cat("=====================================================================\n")
  vp_summary <- function(df) {
    tmax <- max(df$time)
    sub <- df[df$time >= tmax - 28 * 24, ]
    per_id <- sub %>% group_by(ID) %>%
      summarise(A4 = mean(A4), OHP17 = mean(OHP17), ACTH = mean(ACTH_pgmL),
                .groups = "drop")
    per_id
  }
  v1s <- vp_summary(vp_std); v2s <- vp_summary(vp_cri)
  line("HC alone          : A4 median %s nmol/L (IQR %s-%s), %s%% with A4 < 2x ULN (<20 nmol/L)",
       fmt(median(v1s$A4), 2), fmt(quantile(v1s$A4, .25), 2),
       fmt(quantile(v1s$A4, .75), 2), fmt(100 * mean(v1s$A4 < 20), 0))
  line("HC + crinecerfont : A4 median %s nmol/L (IQR %s-%s), %s%% with A4 < 2x ULN",
       fmt(median(v2s$A4), 2), fmt(quantile(v2s$A4, .25), 2),
       fmt(quantile(v2s$A4, .75), 2), fmt(100 * mean(v2s$A4 < 20), 0))
  cat("\n")
}
