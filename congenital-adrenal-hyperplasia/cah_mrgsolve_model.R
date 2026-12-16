## =============================================================================
## Congenital Adrenal Hyperplasia (21-hydroxylase deficiency) - QSP model v2
## 선천성 부신증식증 (21-수산화효소 결핍증) QSP 모델 v2
## =============================================================================
## Rebuilt 2026-12-16 during scheduled validation (see cah_validation_report.md).
## Version 1 of this model never parsed in R, and after the three parse/compile
## defects were patched the untreated salt-wasting patient cured herself within
## a week (ACTH 1100 -> 0.36 pg/mL, 17-OHP 120 -> 0.055 nmol/L) while height SDS
## reached -181 and bone age ran 421 years ahead.  Nothing of v1 is reused here.
##
## STRUCTURE (39 ODE states, time unit = hours)
##   HPA axis            ACTH with a circadian CRH drive, a genomic glucocorticoid
##                       effect site, a slow ACTH average and an adrenal
##                       steroidogenic-capacity (hyperplasia) state.
##   Steroidogenesis     The adrenal pathway is solved as an intracellular flux
##                       partition: at each enzymatic node the flux splits
##                       between the competing enzymes and the secretion (leak)
##                       into plasma in proportion to pseudo-first-order rates.
##                       CYP21A2 deficiency (f21) therefore re-routes flux
##                       mechanistically - 17-OHP accumulates and the delta-4
##                       17,20-lyase branch to androstenedione takes a far larger
##                       share - instead of being imposed as a fitted shunt.
##   Plasma steroids     PREG, 17OH-PREG, PROG, 17-OHP, DOC, 11-deoxycortisol,
##                       corticosterone, cortisol (2 cpt, CBG/albumin binding),
##                       DHEA, DHEAS, androstenedione, testosterone and the
##                       11-oxygenated androgens 11OH-A4 and 11-ketotestosterone.
##   Mineralocorticoid   Aldosterone (CYP21A2-dependent, renin-stimulated),
##                       sodium/volume balance and plasma renin activity.
##   Growth and bone     Height SDS, bone-age advance, lumbar BMD z-score.
##   Drug PK/PD          Hydrocortisone (dosed into the cortisol compartment,
##                       because hydrocortisone IS cortisol), prednisolone,
##                       dexamethasone, fludrocortisone, and the CRF1 receptor
##                       antagonists crinecerfont and tildacerfont.
##   Body size           Allometric scaling of clearances (WT^0.75), volumes (WT)
##                       and adrenal flux (BSA), so the paediatric arm is run on
##                       the same parameters as the adult arm.
##
## CALIBRATION (details and misses: cah_validation_report.md section 4)
##   Normal adult        ACTH 20-25 pg/mL mean with a morning peak near 40,
##                       08:00 cortisol ~370 nmol/L, cortisol production
##                       ~18 mg/day, 17-OHP ~2.9 nmol/L, A4 ~2.5 nmol/L,
##                       aldosterone ~300 pmol/L, PRA ~1.0 ng/mL/h.
##   CAHtalyst Adult     Auchus RJ et al. N Engl J Med 2024;391:504-514
##                       (PMID 38828955); NCT04490915.
##   CAHtalyst Paediatric Sarafoglou K et al. N Engl J Med 2024;391:493-503
##                       (PMID 38828945); NCT04806451.
##   Tildacerfont ph 2   Sarafoglou K et al. J Clin Endocrinol Metab
##                       2021;106:e4666-e4679 (PMID 34146101).
##   Endocrine Society   Speiser PW et al. J Clin Endocrinol Metab
##                       2018;103:4043-4088 (PMID 30272171).
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

# -----------------------------------------------------------------------------
# Model code
# -----------------------------------------------------------------------------
cah_model_code <- '
$PROB
CAH 21-hydroxylase deficiency QSP model v2 (time unit: hours)

$PARAM @annotated
// ---------------- HPA axis ----------------
ACTH_SEC_MAX : 520.0 : Maximal corticotroph ACTH secretion (pmol/L/h)
f_basal      : 0.05  : CRH-independent fraction of ACTH secretion (-)
kappa_circ   : 2.20  : Sharpness of the circadian CRH drive (-)
t_peak       : 7.0   : Clock hour of peak CRH drive (h)
kel_ACTH     : 3.5   : ACTH elimination rate constant (1/h; t1/2 12 min)
IC50_GC      : 2.50  : Free-cortisol-equivalent IC50 for ACTH feedback (nmol/L)
n_GC         : 1.7   : Hill coefficient for GC feedback (-)
keo_GC       : 0.18  : Equilibration rate constant for the genomic GC feedback effect site (1/h)
I_max        : 0.97  : Maximal fractional ACTH suppression by GC (-)

// ---------------- Adrenal trophic state ----------------
tau_ACTHavg  : 168.0 : Time constant of ACTH averaging for trophic signal (h)
Km_troph     : 10.0  : ACTH for half-maximal trophic adrenal growth (pmol/L)
ACTH_REF     : 4.91  : Reference mean ACTH defining normal adrenal mass (pmol/L)
tau_ADR      : 500.0 : Time constant of adrenal mass change (h)

// ---------------- Steroidogenic flux ----------------
J_STAR_MAX   : 53400.0 : Maximal cholesterol->pregnenolone flux (nmol/h)
Km_ACTH      : 15.0  : ACTH for half-maximal StAR flux (pmol/L)
n_StAR       : 2.0   : Hill coefficient of the ACTH-steroidogenesis response (-)
f21          : 1.0   : Residual CYP21A2 activity (fraction of normal)
a17a         : 60.0  : CYP17A1 17a-hydroxylase pseudo-rate (-)
a3b          : 40.0  : HSD3B2 pseudo-rate (-)
a_lyase5     : 30.0  : CYP17A1 17,20-lyase on delta-5 substrate (-)
a_lyase4     : 1.40  : CYP17A1 17,20-lyase on delta-4 substrate 17OHP (-)
a21          : 100.0 : CYP21A2 pseudo-rate at full activity (-)
a11b1        : 80.0  : CYP11B1 pseudo-rate (-)
a11b1_A      : 26.0  : CYP11B1 on androstenedione -> 11OH-A4 (-)
L_leak       : 8.0   : Secretion (leak) pseudo-rate from each intracellular pool (-)
L_leak_S     : 3.0   : Secretion pseudo-rate for 11-deoxycortisol (-)
L_leak_D     : 2.0   : Secretion pseudo-rate for 11-deoxycorticosterone (-)

// ---------------- Steroid clearances (L/h) ----------------
CL_PREG   : 110.0 : Pregnenolone metabolic clearance (L/h)
CL_P17PRE : 90.0  : 17OH-pregnenolone metabolic clearance (L/h)
CL_PROG   : 110.0 : Progesterone metabolic clearance (L/h)
CL_OHP    : 60.0  : 17OH-progesterone metabolic clearance (L/h)
CL_DOC    : 62.0  : 11-deoxycorticosterone clearance (L/h)
CL_S11D   : 60.0  : 11-deoxycortisol clearance (L/h)
CL_CORTB  : 100.0 : Corticosterone clearance (L/h)
CL_DHEA   : 83.0  : DHEA clearance (L/h)
CL_DHEAS  : 0.50  : DHEAS clearance (L/h)
CL_A4     : 83.0  : Androstenedione clearance (L/h)
CL_T      : 40.0  : Testosterone clearance (L/h)
CL_OHA4   : 70.0  : 11beta-OH-androstenedione clearance (L/h)
CL_11KT   : 55.0  : 11-ketotestosterone clearance (L/h)
CL_ALDO   : 90.0  : Aldosterone clearance (L/h)
V_STER    : 45.0  : Common distribution volume for non-cortisol steroids (L)
V_DHEAS   : 12.0  : DHEAS distribution volume (L)

// ---------------- Peripheral conversion ----------------
fr_DHEA_A4 : 0.15 : Fraction of cleared DHEA converted to androstenedione (-)
fr_A4_T    : 0.055: Fraction of cleared A4 converted to testosterone (-)
fr_A4_OHA4 : 0.0  : Peripheral A4 -> 11OHA4 (none; adrenal only) (-)
fr_OHA4_11KT: 0.20: Fraction of cleared 11OHA4 appearing as 11-ketotestosterone (-)
fr_DHEA_S  : 1.00 : Fraction of DHEA flux sulfated to DHEAS (-)
T_GONAD    : 25.0 : Gonadal plus direct adrenal testosterone secretion (nmol/h; 25 female, 700 male)

// ---------------- Cortisol disposition ----------------
CL_CORT_INT : 215.0 : Intrinsic clearance acting on free cortisol (L/h)
V1_CORT  : 14.0  : Cortisol central volume (L)
V2_CORT  : 12.0  : Cortisol peripheral volume (L)
Q_CORT   : 15.0  : Cortisol intercompartmental clearance (L/h)
CBG      : 800.0 : Corticosteroid-binding globulin capacity (nmol/L)
Kd_CBG   : 30.0  : Cortisol-CBG dissociation constant (nmol/L)
alb_f    : 0.70  : Albumin-bound cortisol per unit free cortisol (-)

// ---------------- Mineralocorticoid axis ----------------
V_ALDO_MAX : 16600.0 : Maximal aldosterone secretion (pmol/h)
a21g       : 100.0 : CYP21A2 pseudo-rate in zona glomerulosa (-)
L_leak_g   : 8.0   : Glomerulosa precursor leak pseudo-rate (-)
E_PRA_ALDO : 2.2   : Maximal renin stimulation of aldosterone (-)
K_PRA_ALDO : 2.5   : PRA for half-maximal aldosterone stimulation (ng/mL/h)
kin_PRA    : 0.20  : Renin production rate constant (1/h)
kout_PRA   : 0.20  : Renin elimination rate constant (1/h)
S_NA_PRA   : 2.40  : Log-linear sensitivity of renin secretion to sodium/volume deficit (-)
kNa_in     : 0.030 : Rate constant of sodium/volume loss without MC action (1/h)
kNa_out    : 0.030 : Rate constant of sodium/volume repletion (1/h)
MC_REF_ACT : 311.0 : Mineralocorticoid activity of the normal state (pmol/L aldo-eq)
MC50       : 300.0 : Aldosterone-equivalent for half-maximal MC effect (pmol/L)
pot_FC_MC  : 650.0 : Fludrocortisone MC potency vs aldosterone (pmol/L per nmol/L)
pot_CORT_MC: 0.6   : Cortisol MC potency vs aldosterone (pmol/L per nmol/L)
pot_DOC_MC : 30.0  : DOC MC potency vs aldosterone (pmol/L per nmol/L)

// ---------------- Growth, bone, BMD ----------------
GV_REF     : 5.5   : Reference height velocity (cm/yr)
SD_HT      : 5.6   : Height SD at reference age (cm)
AND_50     : 12.0  : Androgen bioactivity for half-maximal growth/bone effect (nmol/L)
k_GV_AND   : 0.45  : Fractional increase in height velocity at maximal androgen (-)
k_BA       : 2.6   : Maximal bone-age advance above chronological (yr/yr)
IC50_GC_GRO: 420.0 : Mean free-cortisol-equivalent suppressing growth 50 pct (nmol/L)
n_GC_GRO   : 2.0   : Hill coefficient for GC growth suppression (-)
tau_GCavg  : 240.0 : Time constant for averaging GC exposure (h)
k_BMD_loss : 0.0022: BMD z-score loss per unit GC excess per 1000 h (-)
k_BMD_rec  : 0.0004: BMD z-score recovery rate (1/h)
BMD_target : 0.0   : BMD z-score target without GC excess (-)

// ---------------- Hydrocortisone PK ----------------
HC_F  : 0.94 : Hydrocortisone oral bioavailability (-)
HC_ka : 1.20 : Hydrocortisone absorption rate constant (1/h)
MW_HC : 362.5: Cortisol molecular weight (g/mol)

// ---------------- Prednisolone PK/PD ----------------
PRED_F  : 0.82 : Prednisolone bioavailability (-)
PRED_ka : 1.8  : Prednisolone absorption rate constant (1/h)
PRED_CL : 9.0  : Prednisolone clearance (L/h)
PRED_V  : 32.0 : Prednisolone volume of distribution (L)
PRED_fu : 0.25 : Prednisolone unbound fraction (-)
PRED_pot: 3.5  : Prednisolone GC-receptor potency vs cortisol (-)
MW_PRED : 360.4: Prednisolone molecular weight (g/mol)

// ---------------- Dexamethasone PK/PD ----------------
DEX_F  : 0.81 : Dexamethasone bioavailability (-)
DEX_ka : 1.6  : Dexamethasone absorption rate constant (1/h)
DEX_CL : 9.5  : Dexamethasone clearance (L/h)
DEX_V  : 55.0 : Dexamethasone volume of distribution (L)
DEX_fu : 0.68 : Dexamethasone unbound fraction (-)
DEX_pot: 15.0 : Dexamethasone GC-receptor potency vs cortisol (-)
MW_DEX : 392.5: Dexamethasone molecular weight (g/mol)

// ---------------- Fludrocortisone PK ----------------
FC_F  : 0.90 : Fludrocortisone bioavailability (-)
FC_ka : 2.0  : Fludrocortisone absorption rate constant (1/h)
FC_CL : 12.0 : Fludrocortisone clearance (L/h)
FC_V  : 60.0 : Fludrocortisone volume of distribution (L)
FC_GC_pot : 10.0 : Fludrocortisone GC potency vs cortisol (-)
MW_FC : 380.5: Fludrocortisone molecular weight (g/mol)

// ---------------- Crinecerfont PK/PD ----------------
CRI_F  : 0.55  : Crinecerfont bioavailability (-)
CRI_ka : 0.75  : Crinecerfont absorption rate constant (1/h)
CRI_CL : 10.5  : Crinecerfont apparent clearance (L/h)
CRI_V1 : 95.0  : Crinecerfont central volume (L)
CRI_Q  : 12.0  : Crinecerfont intercompartmental clearance (L/h)
CRI_V2 : 130.0 : Crinecerfont peripheral volume (L)
CRI_IC50 : 0.40 : Crinecerfont concentration for half-maximal CRF1 blockade (mg/L)
CRI_n    : 1.3  : Crinecerfont Hill coefficient (-)
CRI_Emax : 0.90 : Maximal fractional blockade of CRH drive by crinecerfont (-)

// ---------------- Tildacerfont PK/PD ----------------
TIL_F  : 0.60  : Tildacerfont bioavailability (-)
TIL_ka : 0.55  : Tildacerfont absorption rate constant (1/h)
TIL_CL : 3.6   : Tildacerfont apparent clearance (L/h)
TIL_V  : 135.0 : Tildacerfont apparent volume (L)
TIL_IC50 : 4.00: Tildacerfont concentration for half-maximal CRF1 blockade (mg/L)
TIL_n    : 1.0 : Tildacerfont Hill coefficient (-)
TIL_Emax : 0.78: Maximal fractional blockade of CRH drive by tildacerfont (-)

// ---------------- Patient covariates ----------------
WT      : 70.0 : Body weight (kg)
BSA     : 1.75 : Body surface area (m2)
STRESS  : 0.0  : Illness/stress drive on CRH (added fraction) (-)

$GLOBAL
// free (unbound) cortisol from total cortisol, CBG and albumin binding
double free_cortisol(double tot, double cbg, double kd, double alb) {
  double aa = 1.0 + alb;
  double bb = (1.0 + alb) * kd + cbg - tot;
  double cc = -tot * kd;
  double f = (-bb + sqrt(bb * bb - 4.0 * aa * cc)) / (2.0 * aa);
  return (f > 0.0) ? f : 0.0;
}
double crf_occ(double c, double ic50, double n, double emax) {
  if (c <= 0.0) return 0.0;
  return emax * pow(c, n) / (pow(ic50, n) + pow(c, n));
}

$MAIN
// (all algebra that depends on the current state is evaluated in $ODE,
//  because SOLVERTIME is only available there; $TABLE recomputes captures)

$ODE
// ---- allometric scaling on body size ----
double sCL = pow(WT / 70.0, 0.75);
double sV  = WT / 70.0;
double sFL = BSA / 1.75;

// ---- state-dependent algebra (evaluated at the current solver time) ----
FCORT = free_cortisol(CORT, CBG, Kd_CBG, alb_f);
GCEQ  = FCORT + PRED_pot * PRED_fu * PREDC + DEX_pot * DEX_fu * DEXC
              + FC_GC_pot * FCC;
occ_CRI = crf_occ(CRIC, CRI_IC50, CRI_n, CRI_Emax);
occ_TIL = crf_occ(TILC, TIL_IC50, TIL_n, TIL_Emax);
CRF_block = occ_CRI + occ_TIL - occ_CRI * occ_TIL;
if (CRF_block > 0.95) CRF_block = 0.95;
double clock_h = fmod(SOLVERTIME, 24.0);
double drive = exp(kappa_circ * (cos(2.0 * M_PI * (clock_h - t_peak) / 24.0) - 1.0)) + STRESS;

// =========================================================================
// 1. HPA AXIS
// =========================================================================
dxdt_GCE = keo_GC * (GCEQ - GCE);
double gc_inhib = 1.0 - I_max * pow(GCE, n_GC) / (pow(IC50_GC, n_GC) + pow(GCE, n_GC));
double acth_sec = ACTH_SEC_MAX * (f_basal + (1.0 - f_basal) * drive * (1.0 - CRF_block)) * gc_inhib;
dxdt_ACTH    = acth_sec - kel_ACTH * ACTH;
dxdt_ACTHAVG = (ACTH - ACTHAVG) / tau_ACTHavg;

double ADR_t = (ACTHAVG / (Km_troph + ACTHAVG)) * ((Km_troph + ACTH_REF) / ACTH_REF);
dxdt_ADR = (ADR_t - ADR) / tau_ADR;

// =========================================================================
// 2. ADRENAL STEROIDOGENESIS (intracellular flux partitioning, quasi-SS)
// =========================================================================
double J_star = J_STAR_MAX * sFL * ADR * pow(ACTH, n_StAR) / (pow(Km_ACTH, n_StAR) + pow(ACTH, n_StAR));

double a21e  = a21 * f21;

// pregnenolone node
double tot_PREG = a17a + a3b + L_leak;
double f_PREG_P17 = a17a / tot_PREG;
double f_PREG_PROG = a3b / tot_PREG;
double f_PREG_out = L_leak / tot_PREG;

// 17OH-pregnenolone node
double tot_P17 = a3b + a_lyase5 + L_leak;
double f_P17_OHP  = a3b / tot_P17;
double f_P17_DHEA = a_lyase5 / tot_P17;
double f_P17_out  = L_leak / tot_P17;

// progesterone node
double tot_PROG = a17a + a21e + L_leak;
double f_PROG_OHP = a17a / tot_PROG;
double f_PROG_DOC = a21e / tot_PROG;
double f_PROG_out = L_leak / tot_PROG;

// 17OHP node
double tot_OHP = a21e + a_lyase4 + L_leak;
double f_OHP_S11D = a21e / tot_OHP;
double f_OHP_A4   = a_lyase4 / tot_OHP;
double f_OHP_out  = L_leak / tot_OHP;

// DOC node
double tot_DOC = a11b1 + L_leak_D;
double f_DOC_B   = a11b1 / tot_DOC;
double f_DOC_out = L_leak_D / tot_DOC;

// 11-deoxycortisol node
double tot_S = a11b1 + L_leak_S;
double f_S_CORT = a11b1 / tot_S;
double f_S_out  = L_leak_S / tot_S;

// DHEA node (secreted or 3bHSD to A4 intracellularly)
double tot_DHEA = a3b + L_leak;
double f_DHEA_A4i = a3b / tot_DHEA * 0.25;
double f_DHEA_out = 1.0 - f_DHEA_A4i;

// intra-adrenal androstenedione node
double tot_A4i = a11b1_A + L_leak;
double f_A4_OHA4i = a11b1_A / tot_A4i;
double f_A4_out   = L_leak / tot_A4i;

// fluxes (nmol/h)
double J_P17  = J_star * f_PREG_P17;
double J_PROG = J_star * f_PREG_PROG;
double J_OHP  = J_P17 * f_P17_OHP + J_PROG * f_PROG_OHP;
double J_DHEAi= J_P17 * f_P17_DHEA;
double J_DOCi = J_PROG * f_PROG_DOC;
double J_S11D = J_OHP * f_OHP_S11D;
double J_A4i  = J_OHP * f_OHP_A4 + J_DHEAi * f_DHEA_A4i;

// secretion rates into plasma (nmol/h)
double SR_PREG = J_star * f_PREG_out;
double SR_P17  = J_P17  * f_P17_out;
double SR_PROG = J_PROG * f_PROG_out;
double SR_OHP  = J_OHP  * f_OHP_out;
double SR_DOC  = J_DOCi * f_DOC_out;
double SR_CORTB= J_DOCi * f_DOC_B;
double SR_S11D = J_S11D * f_S_out;
double SR_CORT = J_S11D * f_S_CORT;
double SR_DHEA = J_DHEAi* f_DHEA_out;
double SR_A4   = J_A4i  * f_A4_out;
double SR_OHA4 = J_A4i  * f_A4_OHA4i;

// =========================================================================
// 3. PLASMA STEROID KINETICS
// =========================================================================
dxdt_PREG   = (SR_PREG - CL_PREG * sCL * PREG)   / (V_STER * sV);
dxdt_P17PRE = (SR_P17  - CL_P17PRE * sCL * P17PRE) / (V_STER * sV);
dxdt_PROG   = (SR_PROG - CL_PROG * sCL * PROG)   / (V_STER * sV);
dxdt_OHP17  = (SR_OHP  - CL_OHP * sCL * OHP17)  / (V_STER * sV);
dxdt_DOC    = (SR_DOC  - CL_DOC * sCL * DOC)    / (V_STER * sV);
dxdt_S11D   = (SR_S11D - CL_S11D * sCL * S11D)   / (V_STER * sV);
dxdt_CORTB  = (SR_CORTB- CL_CORTB * sCL * CORTB)  / (V_STER * sV);

// DHEA / DHEAS
double CLR_DHEA = CL_DHEA * sCL * DHEA;
dxdt_DHEA  = (SR_DHEA - CLR_DHEA) / (V_STER * sV);
dxdt_DHEAS = (fr_DHEA_S * CLR_DHEA - CL_DHEAS * sCL * DHEAS) / (V_DHEAS * sV);

// androstenedione: adrenal secretion + peripheral DHEA conversion
double CLR_A4 = CL_A4 * sCL * A4;
dxdt_A4 = (SR_A4 + fr_DHEA_A4 * CLR_DHEA - CLR_A4) / (V_STER * sV);

// testosterone
dxdt_TESTO = (fr_A4_T * CLR_A4 + T_GONAD * sFL - CL_T * sCL * TESTO) / (V_STER * sV);

// 11-oxygenated androgens
double CLR_OHA4 = CL_OHA4 * sCL * OHA4;
dxdt_OHA4 = (SR_OHA4 + fr_A4_OHA4 * CLR_A4 - CLR_OHA4) / (V_STER * sV);
dxdt_KT11 = (fr_OHA4_11KT * CLR_OHA4 - CL_11KT * sCL * KT11) / (V_STER * sV);

// =========================================================================
// 4. CORTISOL DISPOSITION (2-compartment, free-driven elimination)
// =========================================================================
double hc_in = HC_F * HC_ka * HCGUT * 1.0e6 / MW_HC;   // mg -> nmol/h
dxdt_HCGUT = -HC_ka * HCGUT;
dxdt_CORT  = (SR_CORT + hc_in - CL_CORT_INT * sCL * FCORT - Q_CORT * sCL * CORT) / (V1_CORT * sV)
             + Q_CORT * sCL * (CORTP / (V2_CORT * sV)) / (V1_CORT * sV);
dxdt_CORTP = Q_CORT * sCL * CORT - Q_CORT * sCL * (CORTP / (V2_CORT * sV));

// =========================================================================
// 5. MINERALOCORTICOID AXIS
// =========================================================================
double ald_stim = 1.0 + E_PRA_ALDO * PRA / (K_PRA_ALDO + PRA);
double g21 = a21g * f21 / (a21g * f21 + L_leak_g);
double g21n = a21g / (a21g + L_leak_g);
double SR_ALDO = V_ALDO_MAX * sFL * ald_stim * g21 / g21n;
dxdt_ALDO = (SR_ALDO - CL_ALDO * sCL * ALDO) / (V_STER * sV);

double MC_act = ALDO + pot_FC_MC * FCC + pot_CORT_MC * FCORT + pot_DOC_MC * DOC;
double MC_eff = MC_act / (MC50 + MC_act);
double MC_ref = MC_REF_ACT / (MC50 + MC_REF_ACT);
dxdt_NAVOL = kNa_in * (MC_ref - MC_eff) / MC_ref - kNa_out * NAVOL;

dxdt_PRA = kin_PRA * exp(S_NA_PRA * NAVOL) - kout_PRA * PRA;

// =========================================================================
// 6. GROWTH, BONE AGE, BMD
// =========================================================================
dxdt_GCAVG = (GCEQ - GCAVG) / tau_GCavg;
double AND_BIO = TESTO + 0.45 * KT11 + 0.06 * A4;
double and_eff = AND_BIO / (AND_50 + AND_BIO);
double gc_sup  = 1.0 / (1.0 + pow(GCAVG / IC50_GC_GRO, n_GC_GRO));
double GV = GV_REF * (1.0 + k_GV_AND * and_eff) * gc_sup;
dxdt_HTSDS = (GV - GV_REF) / SD_HT / 8766.0;
dxdt_BAADV = k_BA * and_eff / 8766.0;

double GC_exc = GCAVG - 25.0;
if (GC_exc < 0.0) GC_exc = 0.0;
dxdt_BMDZ = -k_BMD_loss * GC_exc / 1000.0 + k_BMD_rec * (BMD_target - BMDZ);

// =========================================================================
// 7. OTHER DRUG PK
// =========================================================================
dxdt_PREDG = -PRED_ka * PREDG;
dxdt_PREDC = (PRED_F * PRED_ka * PREDG * 1.0e6 / MW_PRED - PRED_CL * sCL * PREDC) / (PRED_V * sV);
dxdt_DEXG  = -DEX_ka * DEXG;
dxdt_DEXC  = (DEX_F * DEX_ka * DEXG * 1.0e6 / MW_DEX - DEX_CL * sCL * DEXC) / (DEX_V * sV);
dxdt_FCG   = -FC_ka * FCG;
dxdt_FCC   = (FC_F * FC_ka * FCG * 1.0e6 / MW_FC - FC_CL * sCL * FCC) / (FC_V * sV);

dxdt_CRIG = -CRI_ka * CRIG;
dxdt_CRIC = (CRI_F * CRI_ka * CRIG - CRI_CL * sCL * CRIC - CRI_Q * sCL * CRIC) / (CRI_V1 * sV)
            + CRI_Q * sCL * (CRIP / (CRI_V2 * sV)) / (CRI_V1 * sV);
dxdt_CRIP = CRI_Q * sCL * CRIC - CRI_Q * sCL * (CRIP / (CRI_V2 * sV));

dxdt_TILG = -TIL_ka * TILG;
dxdt_TILC = (TIL_F * TIL_ka * TILG - TIL_CL * sCL * TILC) / (TIL_V * sV);

// cumulative glucocorticoid exposure in hydrocortisone equivalents (mg)
dxdt_GCCUM = (HC_F * HC_ka * HCGUT)
           + (PRED_F * PRED_ka * PREDG) * 4.0
           + (DEX_F  * DEX_ka  * DEXG)  * 80.0;

$TABLE
double FCORT = free_cortisol(CORT, CBG, Kd_CBG, alb_f);
double GCEQ  = FCORT + PRED_pot * PRED_fu * PREDC + DEX_pot * DEX_fu * DEXC
              + FC_GC_pot * FCC;
double occ_CRI = crf_occ(CRIC, CRI_IC50, CRI_n, CRI_Emax);
double occ_TIL = crf_occ(TILC, TIL_IC50, TIL_n, TIL_Emax);
double CRF_block = occ_CRI + occ_TIL - occ_CRI * occ_TIL;
if (CRF_block > 0.95) CRF_block = 0.95;
capture ACTH_pgmL   = ACTH * 4.541;
capture CORT_ugdL   = CORT * 0.03625;
capture FCORT_nM    = FCORT;
capture GCEQ_nM     = GCEQ;
capture OHP17_ngdL  = OHP17 * 33.05;
capture A4_ngdL     = A4 * 28.64;
capture TESTO_ngdL  = TESTO * 28.84;
capture KT11_ngdL   = KT11 * 30.44;
capture OHA4_ngdL   = OHA4 * 30.24;
capture DHEAS_ugdL  = DHEAS * 0.03685;
capture ALDO_ngdL   = ALDO * 0.03607;
capture CRF_block_pct = CRF_block * 100.0;
capture ARR         = ALDO / (PRA + 0.01);
capture HC_eq_day   = GCCUM;
capture AND_bio     = TESTO + 0.45 * KT11 + 0.06 * A4;

$INIT @annotated
ACTH : 5.5 : Plasma ACTH (pmol/L)
ACTHAVG : 5.5 : Slow average of ACTH for trophic signal (pmol/L)
GCE : 11.0 : Glucocorticoid feedback effect site (free-cortisol equivalents, nmol/L)
ADR : 1.0 : Adrenal steroidogenic capacity (x normal)
PREG : 3.0 : Plasma pregnenolone (nmol/L)
P17PRE : 2.0 : Plasma 17OH-pregnenolone (nmol/L)
PROG : 0.6 : Plasma progesterone (nmol/L)
OHP17 : 3.0 : Plasma 17OH-progesterone (nmol/L)
DOC : 0.3 : Plasma 11-deoxycorticosterone (nmol/L)
S11D : 1.5 : Plasma 11-deoxycortisol (nmol/L)
CORTB : 12.0 : Plasma corticosterone (nmol/L)
CORT : 300.0 : Plasma cortisol, central (nmol/L)
CORTP : 400.0 : Cortisol peripheral compartment (nmol)
DHEA : 17.0 : Plasma DHEA (nmol/L)
DHEAS : 6000.0 : Plasma DHEA sulfate (nmol/L)
A4 : 4.0 : Plasma androstenedione (nmol/L)
TESTO : 1.0 : Plasma testosterone (nmol/L)
OHA4 : 4.0 : Plasma 11beta-OH-androstenedione (nmol/L)
KT11 : 1.2 : Plasma 11-ketotestosterone (nmol/L)
ALDO : 300.0 : Plasma aldosterone (pmol/L)
PRA : 1.0 : Plasma renin activity (ng/mL/h)
NAVOL : 0.0 : Sodium/volume deficit (normalized)
GCAVG : 25.0 : Slow average GC exposure (free-cortisol equivalents, nmol/L)
HTSDS : 0.0 : Height standard deviation score
BAADV : 0.0 : Bone age advance over chronological age (yr)
BMDZ : 0.0 : Lumbar spine BMD z-score
HCGUT : 0 : Hydrocortisone in gut (mg)
PREDG : 0 : Prednisolone in gut (mg)
PREDC : 0 : Plasma prednisolone (nmol/L)
DEXG : 0 : Dexamethasone in gut (mg)
DEXC : 0 : Plasma dexamethasone (nmol/L)
FCG : 0 : Fludrocortisone in gut (mg)
FCC : 0 : Plasma fludrocortisone (nmol/L)
CRIG : 0 : Crinecerfont in gut (mg)
CRIC : 0 : Plasma crinecerfont (mg/L)
CRIP : 0 : Crinecerfont peripheral (mg)
TILG : 0 : Tildacerfont in gut (mg)
TILC : 0 : Plasma tildacerfont (mg/L)
GCCUM : 0 : Cumulative hydrocortisone-equivalent exposure (mg)

$SET delta = 1, end = 2400
'

# -----------------------------------------------------------------------------
# Build
# -----------------------------------------------------------------------------
cah_mod <- mcode_cache("cah_qsp_v2", cah_model_code)
mod <- cah_mod

# -----------------------------------------------------------------------------
# Phenotypes: residual CYP21A2 activity (fraction of normal)
#   Classic salt-wasting      f21 ~ 0.000-0.005   (null / severe mutations)
#   Classic simple-virilizing f21 ~ 0.01 -0.03    (I172N and similar)
#   Non-classical             f21 ~ 0.10 -0.50    (V281L, P30L)
# Speiser PW et al. JCEM 2018 (PMID 30272171); Krone N & Arlt W, Best Pract Res
# Clin Endocrinol Metab 2009 (PMID 19500762).
# -----------------------------------------------------------------------------
CAH_PHENOTYPE <- c(SW = 0.002, SV = 0.015, NC = 0.250,
                   TRIAL_ADULT = 0.008, TRIAL_PED = 0.020)
# Adults and children entering the CAHtalyst trials had carried untreated or
# poorly controlled disease for years, so the trial-representative patient is
# given a hyperplastic adrenal (steroidogenic capacity 1.6 x the reference).
TRIAL_ADRENAL <- 85000
# Children have carried the disease for fewer years, so their adrenal is
# assumed less hyperplastic than the adult trial cohort.
PED_ADRENAL <- 62000

# Dosing helpers --------------------------------------------------------------
hc_regimen <- function(mg_m2_day, bsa = 1.75, days = 320,
                       times = c(7, 13, 19), frac = c(0.5, 0.25, 0.25),
                       start_day = 0) {
  stopifnot(abs(sum(frac) - 1) < 1e-9)
  total <- mg_m2_day * bsa
  do.call(c, lapply(seq_along(times), function(i)
    ev(amt = total * frac[i], cmt = "HCGUT",
       time = start_day * 24 + times[i], ii = 24, addl = days - 1)))
}
fc_regimen <- function(mcg_day, days = 320, start_day = 0)
  ev(amt = mcg_day / 1000, cmt = "FCG", time = start_day * 24 + 8,
     ii = 24, addl = days - 1)
oral_regimen <- function(cmt, mg_day, n_per_day = 2, days = 320,
                         times = NULL, start_day = 0) {
  if (is.null(times)) times <- switch(as.character(n_per_day),
                                      "1" = 8, "2" = c(8, 20), "3" = c(7, 13, 19))
  do.call(c, lapply(times, function(t)
    ev(amt = mg_day / length(times), cmt = cmt,
       time = start_day * 24 + t, ii = 24, addl = days - 1)))
}

run_cah <- function(pars = list(), events = NULL, days = 320, delta = 0.5) {
  m <- if (length(pars)) do.call(param, c(list(cah_mod), pars)) else cah_mod
  as.data.frame(mrgsim(m, events = events, end = days * 24,
                       delta = delta, maxsteps = 1e6))
}
# pre-morning-dose (07:00) sample on a given day - the sampling time used in
# the CAHtalyst trials
predose <- function(out, day, hour = 7)
  out[which.min(abs(out$time - (day * 24 + hour))), ]
day_mean <- function(out, day) {
  w <- out[out$time > (day - 1) * 24 & out$time <= day * 24, ]
  as.data.frame(lapply(w[, sapply(w, is.numeric), drop = FALSE], mean))
}

CAL <- list()
add_target <- function(label, source, observed, model, unit = "", ok) {
  CAL[[length(CAL) + 1]] <<- data.frame(
    target = label, source = source, observed = observed,
    model = model, unit = unit, pass = ok, stringsAsFactors = FALSE)
  invisible(NULL)
}
near <- function(model, observed, rel = 0.25, abs_tol = NA) {
  if (!is.na(abs_tol)) return(abs(model - observed) <= abs_tol)
  abs(model - observed) <= rel * abs(observed)
}
within_range <- function(model, lo, hi) model >= lo & model <= hi

if (!exists("CAH_MODEL_ONLY") || !isTRUE(CAH_MODEL_ONLY)) {

message("\n=========================================================")
message("CAH QSP model v2 - scenario suite")
message("=========================================================")

## ---------------------------------------------------------------------------
## SCENARIO 0  Healthy adrenal physiology (the model's reference state)
## ---------------------------------------------------------------------------
message("\n[0] Healthy adult reference state")
s0 <- run_cah(days = 200)
d0 <- s0[s0$time > 199 * 24, ]
at0 <- function(v, h) d0[[v]][which.min(abs(d0$time %% 24 - h))]
cort_prod <- mean(d0$FCORT_nM) * 215 * 24 * 362.5 / 1e6
cat(sprintf("  ACTH %.0f pg/mL (08:00 %.0f, 23:00 %.0f) | cortisol 08:00 %.0f nmol/L, nadir %.0f\n",
            mean(d0$ACTH_pgmL), at0("ACTH_pgmL", 8), at0("ACTH_pgmL", 23),
            at0("CORT", 8), min(d0$CORT)))
cat(sprintf("  cortisol production %.1f mg/day | 17-OHP %.2f | A4 %.2f | T %.2f nmol/L\n",
            cort_prod, mean(d0$OHP17), mean(d0$A4), mean(d0$TESTO)))
cat(sprintf("  aldosterone %.0f pmol/L | PRA %.2f ng/mL/h | adrenal capacity %.3f\n",
            mean(d0$ALDO), mean(d0$PRA), mean(d0$ADR)))
add_target("Normal mean ACTH", "Reference interval 10-50 pg/mL", "10-50",
           sprintf("%.0f", mean(d0$ACTH_pgmL)), "pg/mL",
           within_range(mean(d0$ACTH_pgmL), 10, 50))
add_target("Normal 08:00 cortisol", "Reference interval 250-550 nmol/L", "250-550",
           sprintf("%.0f", at0("CORT", 8)), "nmol/L",
           within_range(at0("CORT", 8), 250, 550))
add_target("Cortisol production rate", "Esteban NV et al. 1991 (PMID 1986026)",
           "15-22", sprintf("%.1f", cort_prod), "mg/day",
           within_range(cort_prod, 15, 22))
add_target("Normal 17-OHP", "Reference interval 0.6-6 nmol/L", "0.6-6.0",
           sprintf("%.2f", mean(d0$OHP17)), "nmol/L",
           within_range(mean(d0$OHP17), 0.6, 6))
add_target("Normal androstenedione", "Reference interval 1.0-5.5 nmol/L", "1.0-5.5",
           sprintf("%.2f", mean(d0$A4)), "nmol/L",
           within_range(mean(d0$A4), 1.0, 5.5))
add_target("Normal aldosterone", "Reference interval 100-450 pmol/L", "100-450",
           sprintf("%.0f", mean(d0$ALDO)), "pmol/L",
           within_range(mean(d0$ALDO), 100, 450))
add_target("Normal PRA", "Reference interval 0.3-3 ng/mL/h", "0.3-3.0",
           sprintf("%.2f", mean(d0$PRA)), "ng/mL/h",
           within_range(mean(d0$PRA), 0.3, 3))
add_target("Baseline is a steady state", "model requirement",
           "drift < 1%/100 d",
           sprintf("%.2f%%", 100 * abs(mean(d0$ADR) - 1)),
           "", abs(mean(d0$ADR) - 1) < 0.01)

## ---------------------------------------------------------------------------
## SCENARIO 1  Untreated classic salt-wasting CAH (natural history)
## ---------------------------------------------------------------------------
message("[1] Untreated classic salt-wasting CAH")
s1 <- run_cah(list(f21 = CAH_PHENOTYPE[["SW"]]), days = 300)
d1 <- s1[s1$time > 299 * 24, ]
at1 <- function(v, h) d1[[v]][which.min(abs(d1$time %% 24 - h))]
cat(sprintf("  ACTH %.0f pg/mL (08:00 %.0f) | cortisol %.0f nmol/L | 17-OHP %.0f ng/dL (08:00 %.0f)\n",
            mean(d1$ACTH_pgmL), at1("ACTH_pgmL", 8), mean(d1$CORT),
            mean(d1$OHP17_ngdL), at1("OHP17_ngdL", 8)))
cat(sprintf("  A4 %.0f ng/dL | testosterone %.1f nmol/L | 11-ketotestosterone %.1f nmol/L\n",
            mean(d1$A4_ngdL), mean(d1$TESTO), mean(d1$KT11)))
cat(sprintf("  aldosterone %.0f pmol/L | PRA %.1f ng/mL/h | Na/volume deficit %.2f | adrenal capacity %.2f\n",
            mean(d1$ALDO), mean(d1$PRA), mean(d1$NAVOL), mean(d1$ADR)))
add_target("Untreated SW: 08:00 17-OHP", "Classic 21OHD >10 000 ng/dL (PMID 30272171)",
           ">10000", sprintf("%.0f", at1("OHP17_ngdL", 8)), "ng/dL",
           at1("OHP17_ngdL", 8) > 10000)
add_target("Untreated SW: cortisol", "Severe cortisol deficiency <140 nmol/L",
           "<140", sprintf("%.0f", mean(d1$CORT)), "nmol/L", mean(d1$CORT) < 140)
add_target("Untreated SW: aldosterone low with high renin",
           "Salt-wasting phenotype", "ALDO <100, PRA >3",
           sprintf("ALDO %.0f, PRA %.1f", mean(d1$ALDO), mean(d1$PRA)), "",
           mean(d1$ALDO) < 100 && mean(d1$PRA) > 3)
add_target("Untreated SW: adrenal hyperplasia", "ACTH-driven trophic growth",
           "1.5-3.0 x normal", sprintf("%.2f", mean(d1$ADR)), "x",
           within_range(mean(d1$ADR), 1.5, 3.0))
add_target("Untreated SW: 11-oxyandrogens exceed testosterone",
           "Turcu AF et al. Eur J Endocrinol 2016 (PMID 26865584)",
           "11KT > T", sprintf("11KT %.1f vs T %.1f nmol/L", mean(d1$KT11), mean(d1$TESTO)),
           "", mean(d1$KT11) > mean(d1$TESTO))

## ---------------------------------------------------------------------------
## SCENARIO 2  Severity spectrum: SW / SV / NC
## ---------------------------------------------------------------------------
message("[2] Severity spectrum (SW / SV / NC)")
spec <- lapply(c("SW", "SV", "NC"), function(ph) {
  o <- run_cah(list(f21 = CAH_PHENOTYPE[[ph]]), days = 300)
  d <- o[o$time > 299 * 24, ]
  data.frame(phenotype = ph, f21 = CAH_PHENOTYPE[[ph]],
             ACTH_pgmL = mean(d$ACTH_pgmL),
             cortisol_0800 = d$CORT[which.min(abs(d$time %% 24 - 8))],
             OHP17_0800_ngdL = d$OHP17_ngdL[which.min(abs(d$time %% 24 - 8))],
             A4_ngdL = mean(d$A4_ngdL), ALDO = mean(d$ALDO), PRA = mean(d$PRA))
})
spec <- bind_rows(spec)
print(spec, digits = 3, row.names = FALSE)
nc <- spec[spec$phenotype == "NC", ]
add_target("Non-classical CAH: 08:00 17-OHP",
           "NC diagnostic range 200-2000 ng/dL (PMID 30272171)", "200-2000",
           sprintf("%.0f", nc$OHP17_0800_ngdL), "ng/dL",
           within_range(nc$OHP17_0800_ngdL, 200, 2000))
add_target("Non-classical CAH: cortisol preserved", "NC has no adrenal crisis",
           ">250 at 08:00", sprintf("%.0f", nc$cortisol_0800), "nmol/L",
           nc$cortisol_0800 > 250)
add_target("Severity ordering 17-OHP", "SW > SV > NC", "monotone",
           paste(round(spec$OHP17_0800_ngdL), collapse = " > "), "",
           all(diff(spec$OHP17_0800_ngdL) < 0))
add_target("Severity ordering aldosterone", "SW < SV < NC", "monotone",
           paste(round(spec$ALDO), collapse = " < "), "",
           all(diff(spec$ALDO) > 0))

## ---------------------------------------------------------------------------
## SCENARIO 3  Hydrocortisone pharmacokinetics
## ---------------------------------------------------------------------------
message("[3] Hydrocortisone PK (20 mg single oral dose)")
s3 <- run_cah(list(f21 = CAH_PHENOTYPE[["SW"]]),
              events = ev(amt = 20, cmt = "HCGUT", time = 200 * 24),
              days = 200 + 1, delta = 0.1)
w3 <- s3[s3$time >= 200 * 24, ]; w3$t <- w3$time - 200 * 24
cmax <- max(w3$CORT); tmax <- w3$t[which.max(w3$CORT)]
ln <- lm(log(CORT) ~ t, data = w3[w3$t > 2 & w3$t < 6, ])
thalf <- log(2) / (-coef(ln)[2])
fu_peak <- w3$FCORT_nM[which.max(w3$CORT)] / cmax
cat(sprintf("  Cmax %.0f nmol/L at %.1f h | t1/2 (2-6 h) %.2f h | unbound fraction %.1f%% at peak vs %.1f%% at baseline\n",
            cmax, tmax, thalf, 100 * fu_peak, 100 * mean(d0$FCORT_nM) / mean(d0$CORT)))
add_target("HC 20 mg: Cmax", "Mah PM et al. Clin Endocrinol 2004 (PMID 15355454)",
           "800-1500", sprintf("%.0f", cmax), "nmol/L", within_range(cmax, 800, 1500))
add_target("HC 20 mg: Tmax", "Mah PM et al. 2004 (PMID 15355454)", "0.5-1.5",
           sprintf("%.1f", tmax), "h", within_range(tmax, 0.5, 1.5))
add_target("Cortisol apparent half-life", "Mah PM et al. 2004 (PMID 15355454)",
           "1.3-2.5", sprintf("%.2f", thalf), "h", within_range(thalf, 1.3, 2.5))
add_target("CBG saturation raises free fraction",
           "Moisan MP Steroids 2014 (PMID 24252379)",
           "free fraction rises with dose",
           sprintf("%.1f%% -> %.1f%%", 100 * mean(d0$FCORT_nM) / mean(d0$CORT), 100 * fu_peak),
           "", fu_peak > 2 * mean(d0$FCORT_nM) / mean(d0$CORT))

## ---------------------------------------------------------------------------
## SCENARIO 4  CAHtalyst Adult - crinecerfont added at a stable glucocorticoid dose
##             Auchus RJ et al. NEJM 2024;391:504-514 (PMID 38828955)
## ---------------------------------------------------------------------------
message("[4] CAHtalyst Adult: crinecerfont 100 mg BID, weeks 0-4")
ad_par <- list(f21 = CAH_PHENOTYPE[["TRIAL_ADULT"]], J_STAR_MAX = TRIAL_ADRENAL,
               WT = 70, BSA = 1.75)
base_ev <- hc_regimen(17.6, bsa = 1.75, days = 320) + fc_regimen(100, days = 320)
s4_pbo <- run_cah(ad_par, base_ev, days = 232)
cri_ev <- base_ev + ev(amt = 100, cmt = "CRIG", time = 200 * 24 + 8, ii = 12, addl = 63)
s4_cri <- run_cah(ad_par, cri_ev, days = 232)
b4 <- predose(s4_pbo, 199); p4 <- predose(s4_pbo, 228); c4 <- predose(s4_cri, 228)
cat(sprintf("  baseline A4 %.0f ng/dL, 17-OHP %.0f ng/dL, ACTH %.0f pg/mL\n",
            b4$A4_ngdL, b4$OHP17_ngdL, b4$ACTH_pgmL))
cat(sprintf("  week 4 crinecerfont  A4 %.0f (%+.0f ng/dL) | placebo A4 %.0f (%+.0f)\n",
            c4$A4_ngdL, c4$A4_ngdL - b4$A4_ngdL, p4$A4_ngdL, p4$A4_ngdL - b4$A4_ngdL))
cat(sprintf("  week 4 crinecerfont  17-OHP %.0f ng/dL | ACTH %.0f pg/mL | CRF1 blockade %.0f%%\n",
            c4$OHP17_ngdL, c4$ACTH_pgmL, c4$CRF_block_pct))
add_target("CAHtalyst Adult: baseline A4 (fitted)",
           "Auchus 2024 (PMID 38828955)", "620", sprintf("%.0f", b4$A4_ngdL),
           "ng/dL", near(b4$A4_ngdL, 620, rel = 0.15))
add_target("CAHtalyst Adult: week-4 A4 change on crinecerfont",
           "Auchus 2024 (PMID 38828955)", "-299",
           sprintf("%+.0f", c4$A4_ngdL - b4$A4_ngdL), "ng/dL",
           near(c4$A4_ngdL - b4$A4_ngdL, -299, rel = 0.30))
add_target("CAHtalyst Adult: week-4 A4 change on placebo",
           "Auchus 2024 (PMID 38828955)", "+45.5",
           sprintf("%+.0f", p4$A4_ngdL - b4$A4_ngdL), "ng/dL",
           abs(p4$A4_ngdL - b4$A4_ngdL) < 60)

## ---------------------------------------------------------------------------
## SCENARIO 5  CAHtalyst Paediatric - crinecerfont 50 mg BID, weeks 0-4
##             Sarafoglou K et al. NEJM 2024;391:493-503 (PMID 38828945)
## ---------------------------------------------------------------------------
message("[5] CAHtalyst Paediatric: crinecerfont 50 mg BID, weeks 0-4")
pd_par <- list(f21 = CAH_PHENOTYPE[["TRIAL_PED"]], J_STAR_MAX = PED_ADRENAL,
               WT = 35, BSA = 1.20, T_GONAD = 5, GV_REF = 5.5)
ped_ev <- hc_regimen(16.4, bsa = 1.20, days = 320) + fc_regimen(70, days = 320)
s5_pbo <- run_cah(pd_par, ped_ev, days = 232)
s5_cri <- run_cah(pd_par, ped_ev + ev(amt = 50, cmt = "CRIG",
                                      time = 200 * 24 + 8, ii = 12, addl = 63),
                  days = 232)
b5 <- predose(s5_pbo, 199); p5 <- predose(s5_pbo, 228); c5 <- predose(s5_cri, 228)
cat(sprintf("  baseline A4 %.0f ng/dL | week 4 crinecerfont %.0f (%+.0f) | placebo %.0f (%+.0f)\n",
            b5$A4_ngdL, c5$A4_ngdL, c5$A4_ngdL - b5$A4_ngdL,
            p5$A4_ngdL, p5$A4_ngdL - b5$A4_ngdL))
add_target("CAHtalyst Paediatric: baseline A4 (fitted)",
           "Sarafoglou 2024 (PMID 38828945)", "431",
           sprintf("%.0f", b5$A4_ngdL), "ng/dL", near(b5$A4_ngdL, 431, rel = 0.20))
add_target("CAHtalyst Paediatric: week-4 A4 change on crinecerfont",
           "Sarafoglou 2024 (PMID 38828945)", "-197",
           sprintf("%+.0f", c5$A4_ngdL - b5$A4_ngdL), "ng/dL",
           near(c5$A4_ngdL - b5$A4_ngdL, -197, rel = 0.35))
add_target("CAHtalyst Paediatric: observed week-4 A4 on crinecerfont",
           "Sarafoglou 2024 (PMID 38828945)", "208",
           sprintf("%.0f", c5$A4_ngdL), "ng/dL", near(c5$A4_ngdL, 208, rel = 0.60))

## ---------------------------------------------------------------------------
## SCENARIO 6  Tildacerfont phase 2 (12 weeks, patients with A4 > 2x ULN)
##             Sarafoglou K et al. JCEM 2021;106:e4666 (PMID 34146101)
## ---------------------------------------------------------------------------
message("[6] Tildacerfont 200 and 400 mg QD, 12 weeks")
til <- lapply(c(200, 400), function(d) {
  o <- run_cah(ad_par, base_ev + ev(amt = d, cmt = "TILG",
                                    time = 200 * 24 + 8, ii = 24, addl = 90),
               days = 285)
  w <- predose(o, 284)
  data.frame(dose = d,
             A4_pct = 100 * (w$A4_ngdL - b4$A4_ngdL) / b4$A4_ngdL,
             OHP_pct = 100 * (w$OHP17_ngdL - b4$OHP17_ngdL) / b4$OHP17_ngdL,
             ACTH_pct = 100 * (w$ACTH_pgmL - b4$ACTH_pgmL) / b4$ACTH_pgmL,
             block = w$CRF_block_pct)
})
til <- bind_rows(til); print(til, digits = 3, row.names = FALSE)
add_target("Tildacerfont 200 mg: A4 change",
           "Sarafoglou 2021 (PMID 34146101) -24.2 to -18.1%", "-24 to -18",
           sprintf("%+.0f%%", til$A4_pct[1]), "%",
           within_range(til$A4_pct[1], -30, -12))
add_target("Tildacerfont 200 mg: 17-OHP change",
           "Sarafoglou 2021 (PMID 34146101) -38.3 to +0.3%", "-38 to 0",
           sprintf("%+.0f%%", til$OHP_pct[1]), "%",
           within_range(til$OHP_pct[1], -40, 2))
add_target("Tildacerfont 200 mg: ACTH change",
           "Sarafoglou 2021 (PMID 34146101) -59.4 to -28.4%", "-59 to -28",
           sprintf("%+.0f%%", til$ACTH_pct[1]), "%",
           within_range(til$ACTH_pct[1], -65, -25))
add_target("Crinecerfont lowers A4 more than tildacerfont",
           "CAHtalyst vs tildacerfont phase 2", "crinecerfont larger",
           sprintf("%.0f%% vs %.0f%%",
                   100 * (c4$A4_ngdL - b4$A4_ngdL) / b4$A4_ngdL, til$A4_pct[1]),
           "", (c4$A4_ngdL - b4$A4_ngdL) / b4$A4_ngdL * 100 < til$A4_pct[1])

## ---------------------------------------------------------------------------
## SCENARIO 7  Glucocorticoid choice: hydrocortisone, prednisolone, dexamethasone
## ---------------------------------------------------------------------------
message("[7] Glucocorticoid comparison in classic CAH")
gc_arms <- list(
  list(name = "Hydrocortisone 17.6 mg/m2/day TID", ev = base_ev),
  list(name = "Hydrocortisone 11 mg/m2/day TID",
       ev = hc_regimen(11, days = 320) + fc_regimen(100, days = 320)),
  list(name = "Prednisolone 5 mg/day BID",
       ev = oral_regimen("PREDG", 5, 2, days = 320) + fc_regimen(100, days = 320)),
  list(name = "Prednisolone 7.5 mg/day BID",
       ev = oral_regimen("PREDG", 7.5, 2, days = 320) + fc_regimen(100, days = 320)),
  list(name = "Dexamethasone 0.25 mg nocte",
       ev = oral_regimen("DEXG", 0.25, 1, days = 320, times = 22) + fc_regimen(100, days = 320)),
  list(name = "Dexamethasone 0.5 mg nocte",
       ev = oral_regimen("DEXG", 0.5, 1, days = 320, times = 22) + fc_regimen(100, days = 320)))
gc_tab <- bind_rows(lapply(gc_arms, function(a) {
  o <- run_cah(ad_par, a$ev, days = 250); w <- predose(o, 249)
  d <- day_mean(o, 249)
  data.frame(regimen = a$name, A4_ngdL = w$A4_ngdL, OHP17_ngdL = w$OHP17_ngdL,
             ACTH_pgmL = w$ACTH_pgmL, mean_GCeq_nM = d$GCEQ_nM, BMD_z = w$BMDZ)
}))
print(gc_tab, digits = 3, row.names = FALSE)
add_target("Lower hydrocortisone dose worsens androgen control",
           "Dose-response requirement", "A4 higher at 11 than 17.6 mg/m2",
           sprintf("%.0f vs %.0f ng/dL", gc_tab$A4_ngdL[2], gc_tab$A4_ngdL[1]), "",
           gc_tab$A4_ngdL[2] > gc_tab$A4_ngdL[1])
add_target("Long-acting glucocorticoids suppress androgens more than hydrocortisone",
           "Rivkees SA & Crawford JD Pediatrics 2000 (PMID 11015521)",
           "prednisolone/dexamethasone < hydrocortisone",
           sprintf("PRED %.0f, DEX %.0f vs HC %.0f ng/dL",
                   gc_tab$A4_ngdL[3], gc_tab$A4_ngdL[5], gc_tab$A4_ngdL[1]), "",
           gc_tab$A4_ngdL[3] < gc_tab$A4_ngdL[1] && gc_tab$A4_ngdL[5] < gc_tab$A4_ngdL[1])

## ---------------------------------------------------------------------------
## SCENARIO 8  Fludrocortisone titration against plasma renin activity
## ---------------------------------------------------------------------------
message("[8] Fludrocortisone dose-renin relationship (salt-wasting CAH)")
fc_tab <- bind_rows(lapply(c(0, 50, 100, 150, 200), function(mcg) {
  e <- hc_regimen(15, days = 300)
  if (mcg > 0) e <- e + fc_regimen(mcg, days = 300)
  o <- run_cah(list(f21 = CAH_PHENOTYPE[["SW"]]), e, days = 260)
  d <- day_mean(o, 259)
  data.frame(fludrocortisone_mcg = mcg, PRA = d$PRA, Na_volume_deficit = d$NAVOL,
             aldosterone = d$ALDO, A4_ngdL = d$A4_ngdL)
}))
print(fc_tab, digits = 3, row.names = FALSE)
add_target("Untreated salt-wasting: renin markedly raised",
           "Bonfig W & Schwarz HP Clin Endocrinol 2014 (PMID 24818525)",
           "PRA > 3", sprintf("%.1f", fc_tab$PRA[1]), "ng/mL/h", fc_tab$PRA[1] > 3)
add_target("Fludrocortisone 100 mcg/day normalises renin",
           "Speiser 2018 (PMID 30272171)", "PRA 0.5-2.0",
           sprintf("%.2f", fc_tab$PRA[3]), "ng/mL/h",
           within_range(fc_tab$PRA[3], 0.5, 2.0))
add_target("Renin falls monotonically with fludrocortisone dose",
           "Dose-response requirement", "monotone decreasing",
           paste(round(fc_tab$PRA, 2), collapse = " > "), "",
           all(diff(fc_tab$PRA) < 0))
add_target("Plasma renin activity never negative", "mass-balance requirement",
           ">= 0", sprintf("%.3f", min(fc_tab$PRA)), "ng/mL/h", min(fc_tab$PRA) >= 0)

## ---------------------------------------------------------------------------
## SCENARIO 9  Intercurrent illness: stress dosing versus missed doses
## ---------------------------------------------------------------------------
message("[9] Intercurrent illness: stress dosing vs omitted doses")
ill_start <- 200; ill_days <- 3
stress_on <- list(f21 = CAH_PHENOTYPE[["SW"]], STRESS = 1.5)
routine <- hc_regimen(15, days = 220) + fc_regimen(100, days = 220)
triple  <- hc_regimen(15, days = ill_start) + fc_regimen(100, days = 220) +
  hc_regimen(45, days = ill_days, start_day = ill_start) +
  hc_regimen(15, days = 220 - ill_start - ill_days, start_day = ill_start + ill_days)
omitted <- hc_regimen(15, days = ill_start) + fc_regimen(100, days = 220) +
  hc_regimen(15, days = 220 - ill_start - ill_days, start_day = ill_start + ill_days)
ill_tab <- bind_rows(lapply(list(list("Usual dose during illness", routine),
                                 list("Stress dose x3", triple),
                                 list("Doses omitted for 3 days", omitted)),
                            function(a) {
  o <- run_cah(stress_on, a[[2]], days = ill_start + ill_days)
  d <- day_mean(o, ill_start + ill_days)
  data.frame(arm = a[[1]], mean_cortisol = d$CORT, min_cortisol = min(
    o$CORT[o$time > (ill_start + ill_days - 1) * 24]),
    mean_free_cortisol = d$FCORT_nM, ACTH_pgmL = d$ACTH_pgmL, A4_ngdL = d$A4_ngdL)
}))
print(ill_tab, digits = 3, row.names = FALSE)
add_target("Stress dosing raises free-cortisol exposure above the usual dose",
           "Speiser 2018 (PMID 30272171) stress dosing guidance",
           "x2.5 or more free cortisol",
           sprintf("%.1f x free (%.1f x total; CBG saturates)",
                   ill_tab$mean_free_cortisol[2] / ill_tab$mean_free_cortisol[1],
                   ill_tab$mean_cortisol[2] / ill_tab$mean_cortisol[1]), "",
           ill_tab$mean_free_cortisol[2] / ill_tab$mean_free_cortisol[1] >= 2.5)
add_target("Omitted doses during illness leave the patient cortisol-deficient",
           "Adrenal crisis mechanism", "< 140 nmol/L mean",
           sprintf("%.0f", ill_tab$mean_cortisol[3]), "nmol/L",
           ill_tab$mean_cortisol[3] < 140)

## ---------------------------------------------------------------------------
## SCENARIO 10  Childhood growth: poor versus good biochemical control
## ---------------------------------------------------------------------------
message("[10] Six years of childhood growth under poor and good control")
growth_arms <- list(
  list(name = "Undertreated (8 mg/m2/day)", dose = 8),
  list(name = "Guideline dose (12 mg/m2/day)", dose = 12),
  list(name = "Overtreated (22 mg/m2/day)", dose = 22))
gr_tab <- bind_rows(lapply(growth_arms, function(a) {
  e <- hc_regimen(a$dose, bsa = 1.0, days = 6 * 365) + fc_regimen(80, days = 6 * 365)
  o <- run_cah(list(f21 = CAH_PHENOTYPE[["SV"]], WT = 25, BSA = 1.0, T_GONAD = 2),
               e, days = 6 * 365, delta = 6)
  d <- day_mean(o, 6 * 365)
  data.frame(arm = a$name, A4_ngdL = d$A4_ngdL, height_SDS = d$HTSDS,
             bone_age_advance_yr = d$BAADV, BMD_z = d$BMDZ)
}))
print(gr_tab, digits = 3, row.names = FALSE)
add_target("Undertreatment advances bone age",
           "Bonfig W et al. JCEM 2009 (PMID 19622620)", "> 1 year over 6 years",
           sprintf("%.1f", gr_tab$bone_age_advance_yr[1]), "yr",
           gr_tab$bone_age_advance_yr[1] > 1)
add_target("Overtreatment reduces height SDS",
           "Muthusamy K et al. JCEM 2010 (PMID 20823467)", "height SDS falls",
           sprintf("%.2f", gr_tab$height_SDS[3]), "SDS",
           gr_tab$height_SDS[3] < gr_tab$height_SDS[2])
add_target("Overtreatment lowers BMD z-score",
           "Rangaswamaiah S et al. Front Endocrinol 2020 (PMID 32903805)", "BMD z falls",
           sprintf("%.2f", gr_tab$BMD_z[3]), "z",
           gr_tab$BMD_z[3] < gr_tab$BMD_z[2])
add_target("Bone-age advance is greatest with the lowest dose",
           "Dose-response requirement", "monotone",
           paste(round(gr_tab$bone_age_advance_yr, 2), collapse = " > "), "",
           all(diff(gr_tab$bone_age_advance_yr) < 0))

## ---------------------------------------------------------------------------
## SCENARIO 11  Virtual population: the CAHtalyst Adult 24-week titration
## ---------------------------------------------------------------------------
message("[11] Virtual population (n = 120): 24-week glucocorticoid reduction")
set.seed(20261216)
NVP <- 120
vp <- data.frame(
  ID   = seq_len(NVP),
  f21  = pmin(0.05, exp(rnorm(NVP, log(0.008), 0.55))),
  JS   = TRIAL_ADRENAL * exp(rnorm(NVP, 0, 0.22)),
  LY4  = 0.90 * exp(rnorm(NVP, 0, 0.30)),
  CRCL = 10.5 * exp(rnorm(NVP, 0, 0.30)),
  WT   = pmax(45, rnorm(NVP, 75, 14)))
vp$BSA  <- round(0.0235 * (vp$WT ^ 0.51456) * (168 ^ 0.42246), 2)
vp$dose0 <- pmax(8, rnorm(NVP, 17.6, 4.5))      # mg/m2/day hydrocortisone equivalents
ULN_A4 <- 150            # ng/dL, upper limit of normal
# The CAHtalyst protocols reduced the glucocorticoid dose towards a physiologic
# target and did not go below it, so the titration has the same floor.
PHYS_TARGET <- 11.0      # mg/m2/day hydrocortisone equivalents

titrate <- function(i, drug = c("crinecerfont", "placebo")) {
  drug <- match.arg(drug)
  P <- list(f21 = vp$f21[i], J_STAR_MAX = vp$JS[i], a_lyase4 = vp$LY4[i],
            CRI_CL = vp$CRCL[i], WT = vp$WT[i], BSA = vp$BSA[i])
  dose <- vp$dose0[i]
  burn <- hc_regimen(dose, bsa = vp$BSA[i], days = 200) + fc_regimen(100, days = 200)
  o <- run_cah(P, burn, days = 200, delta = 2)
  st <- unlist(o[nrow(o), names(init(cah_mod))])
  a4_base <- predose(o, 199)$A4_ngdL
  thr <- max(1.2 * a4_base, ULN_A4)
  m <- do.call(param, c(list(cah_mod), P))
  blocks <- 6                                   # 4-week blocks to week 24
  for (b in seq_len(blocks)) {
    trial_dose <- if (b == 1) dose else max(PHYS_TARGET, dose * 0.80)
    if (b > 1 && trial_dose >= dose) break      # already at the protocol floor
    e <- hc_regimen(trial_dose, bsa = vp$BSA[i], days = 28) + fc_regimen(100, days = 28)
    if (drug == "crinecerfont")
      e <- e + ev(amt = 100, cmt = "CRIG", time = 8, ii = 12, addl = 55)
    oo <- as.data.frame(mrgsim(init(m, as.list(st)), events = e,
                               end = 28 * 24, delta = 2, maxsteps = 1e6))
    a4 <- predose(oo, 27)$A4_ngdL
    if (b == 1 || a4 <= thr) {
      dose <- trial_dose
      st <- unlist(oo[nrow(oo), names(init(cah_mod))])
      controlled <- a4 <= thr
    } else break                                # reduction failed: keep last dose
  }
  data.frame(ID = i, arm = drug, dose0 = vp$dose0[i], dose24 = dose,
             pct_change = 100 * (dose - vp$dose0[i]) / vp$dose0[i],
             a4_base = a4_base, a4_final = a4, controlled = controlled,
             physiologic = dose <= 11 & controlled)
}
vp_res <- bind_rows(lapply(seq_len(NVP), titrate, drug = "crinecerfont"),
                    lapply(seq_len(NVP), titrate, drug = "placebo"))
vp_sum <- vp_res %>% group_by(arm) %>%
  summarise(n = n(), mean_dose_change_pct = mean(pct_change),
            physiologic_pct = 100 * mean(physiologic),
            a4_control_pct = 100 * mean(controlled), .groups = "drop")
print(as.data.frame(vp_sum), digits = 3, row.names = FALSE)
cri_s <- vp_sum[vp_sum$arm == "crinecerfont", ]; pbo_s <- vp_sum[vp_sum$arm == "placebo", ]
add_target("CAHtalyst Adult: week-24 glucocorticoid dose change, crinecerfont",
           "Auchus 2024 (PMID 38828955)", "-27.3%",
           sprintf("%+.1f%%", cri_s$mean_dose_change_pct), "%",
           near(cri_s$mean_dose_change_pct, -27.3, abs_tol = 8))
add_target("CAHtalyst Adult: week-24 glucocorticoid dose change, placebo",
           "Auchus 2024 (PMID 38828955)", "-10.3%",
           sprintf("%+.1f%%", pbo_s$mean_dose_change_pct), "%",
           near(pbo_s$mean_dose_change_pct, -10.3, abs_tol = 8))
add_target("CAHtalyst Adult: physiologic dose with androgen control, crinecerfont",
           "Auchus 2024 (PMID 38828955)", "63%",
           sprintf("%.0f%%", cri_s$physiologic_pct), "%",
           near(cri_s$physiologic_pct, 63, abs_tol = 15))
add_target("CAHtalyst Adult: physiologic dose with androgen control, placebo",
           "Auchus 2024 (PMID 38828955)", "18%",
           sprintf("%.0f%%", pbo_s$physiologic_pct), "%",
           near(pbo_s$physiologic_pct, 18, abs_tol = 15))

## ---------------------------------------------------------------------------
## Falsification checks
## ---------------------------------------------------------------------------
message("[12] Falsification checks")
f_norm_treat <- run_cah(list(f21 = 1.0), base_ev, days = 230)
fn <- day_mean(f_norm_treat, 229)
add_target("Falsifier: a normal adrenal on hydrocortisone is suppressed, not stimulated",
           "physiological requirement", "24 h mean ACTH below normal",
           sprintf("%.0f vs %.0f pg/mL", fn$ACTH_pgmL, mean(d0$ACTH_pgmL)), "",
           fn$ACTH_pgmL < mean(d0$ACTH_pgmL))
f_nodrug <- run_cah(list(f21 = CAH_PHENOTYPE[["SW"]]),
                    ev(amt = 0, cmt = "CRIG", time = 0), days = 250)
add_target("Falsifier: untreated CAH does not resolve on its own",
           "v1 failure mode", "17-OHP stays high",
           sprintf("%.0f ng/dL at day 250", day_mean(f_nodrug, 250)$OHP17_ngdL), "",
           day_mean(f_nodrug, 250)$OHP17_ngdL > 3000)
f_nostate <- run_cah(list(f21 = CAH_PHENOTYPE[["SW"]]), base_ev, days = 400)
neg <- sapply(c("ACTH","CORT","OHP17","A4","TESTO","ALDO","PRA","DHEAS","KT11"),
              function(v) min(f_nostate[[v]]))
add_target("Falsifier: no state goes negative over 400 days",
           "mass-balance requirement", ">= 0",
           sprintf("min = %.3f (%s)", min(neg), names(neg)[which.min(neg)]), "",
           min(neg) >= 0)
f_hi <- run_cah(ad_par, base_ev + ev(amt = 1000, cmt = "CRIG", time = 200 * 24 + 8,
                                     ii = 12, addl = 55), days = 230)
add_target("Falsifier: CRF1 blockade cannot abolish adrenal androgens",
           "ACTH secretion has a CRH-independent component",
           "A4 stays above zero",
           sprintf("%.0f ng/dL at 500 mg BID", predose(f_hi, 229)$A4_ngdL), "",
           predose(f_hi, 229)$A4_ngdL > 20)

## ---------------------------------------------------------------------------
## Calibration table
## ---------------------------------------------------------------------------
cal <- bind_rows(CAL)
cal$pass <- ifelse(cal$pass, "PASS", "MISS")
cat("\n\n================ CALIBRATION TABLE ================\n")
print(as.data.frame(cal[, c("target", "observed", "model", "unit", "pass")]),
      right = FALSE, row.names = FALSE)
cat(sprintf("\n%d of %d checks pass (%.0f%%)\n",
            sum(cal$pass == "PASS"), nrow(cal),
            100 * mean(cal$pass == "PASS")))
if (any(cal$pass == "MISS")) {
  cat("\nRecorded misses:\n")
  print(as.data.frame(cal[cal$pass == "MISS", c("target", "observed", "model")]),
        right = FALSE, row.names = FALSE)
}
if (!is.null(getOption("cah.write_calibration")))
  write.csv(cal, getOption("cah.write_calibration"), row.names = FALSE)

}  # end of scenario block
