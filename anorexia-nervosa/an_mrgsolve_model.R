##  Anorexia Nervosa (AN) — QSP / PK-PD model
##  ============================================================================
##  Version  : v2.0 (2026-12-11 validation rebuild — see an_validation_report.md)
##             v1 compiled, but the presenting patient was not at a steady state
##             (untreated BMI 14 -> 11.3 and BMD Z-score -1.6 -> -12.6 in 10 y),
##             every outpatient arm reached full weight restoration within a
##             year, olanzapine overshot to BMI 23.9, and the fluoxetine "gate"
##             predicted a relapse-prevention benefit that Walsh 2006 refutes.
##  Engine   : mrgsolve (>= 1.5). This file is a pure mrgsolve model
##             specification. Load it with
##                 source("an_sim.R"); mod <- an_load_model()
##             or  mrgsolve::mread_file("an_mrgsolve_model.R", project = ".")
##
##  Disease  : Cognitively driven restriction (eating-disorder "drive") defends
##             a low body weight. The defended weight is an explicit set point:
##             the untreated patient eats exactly what holds the presenting BMI
##             (weight-stable chronic AN), and any fall in drive raises the set
##             point. Starvation itself raises drive (Minnesota semi-starvation
##             effect), so low weight perpetuates the cognition. Energy balance
##             drives a Forbes-partitioned FM/FFM body composition with
##             adaptive thermogenesis; a single starvation index (slow body-store
##             deficit + fast energy-flow deficit) drives leptin, ghrelin, low T3,
##             hypercortisolaemia, GH resistance (low IGF-1) and the leptin/
##             adiposity-gated GnRH pulse generator (functional hypothalamic
##             amenorrhoea). Bone: low formation (IGF-1, cortisol, marrow fat)
##             and, in adolescents, failed oestrogen-dependent peak-bone-mass
##             accrual, so the BMD Z-score falls against accruing peers.
##             Refeeding: intake above the tissue-adapted intake drives an
##             insulin surge that shifts phosphate, potassium and magnesium onto
##             an occult total-body deficit that scales with malnutrition.
##
##  Time     : days.
##  Units    : kcal/day, kg, kg/m^2; leptin ng/mL, ghrelin pg/mL, free T3 pg/mL,
##             cortisol ug/dL, estradiol pg/mL, IGF-1 ng/mL, P1NP ug/L,
##             CTX ng/mL, heart rate bpm, phosphate and magnesium mg/dL,
##             potassium mEq/L. Drugs: amounts in mg (teriparatide ug),
##             concentrations reported in ng/mL (estradiol pg/mL).
##  State    : 32 ODE compartments. With no treatment (no meal plan, no doses)
##             every state except the relative BMD (cumulative by definition)
##             starts at an exact closed-form steady state.
##  Disclaimer: research / education only. NOT a refeeding protocol.
##  ============================================================================

$PROB
Anorexia nervosa QSP v2: set-point restriction, Forbes body composition,
starvation neuroendocrine cascade, bone accrual/remodelling, refeeding
electrolyte shifts, olanzapine / fluoxetine / transdermal E2 / teriparatide /
risedronate PK-PD and psychotherapy.

$PARAM @annotated
// ---- patient ---------------------------------------------------------------
HT          : 1.63  : m, height
BASE_BMI    : 14.0  : kg/m2, presenting BMI (= defended weight while untreated)
MEDIAN_BMI  : 20.5  : kg/m2, median BMI for age and sex (%mBMI denominator)
FM_FRAC0    : 0.10  : presenting fat fraction of body weight
SEV         : 0.80  : trait severity of eating-disorder cognition (0-1)
PURGE       : 0     : 1 = binge/purge subtype
ADOLESCENT  : 1     : 1 = adolescent (peak-bone-mass accrual, FBT eligible)
ILLNESS_DUR : 1.5   : years of illness (scales the occult phosphate deficit)
BMD_Z0      : -1.0  : presenting lumbar-spine BMD Z-score
HR_BRADY_MAX: 46    : bpm, maximal bradycardic adaptation (individual vagal tone)

// ---- care setting and meal plan -------------------------------------------
INPATIENT   : 0     : 1 = supervised inpatient meals (until DISCHARGE_DAY)
DISCHARGE_DAY: 0    : day of discharge to outpatient care (0 = never)
FBT         : 0     : 1 = outpatient family-based treatment (parents plate meals)
EI_START    : 0     : kcal/day, starting meal plan (0 = no plan)
EI_ESCAL    : 0     : kcal/day per day, plan escalation
EI_PLAN_MAX : 3200  : kcal/day, plan ceiling
POST_DC_PLAN: 2400  : kcal/day, outpatient plan after discharge
ADH_IN      : 0.95  : fraction of the plan excess eaten when supervised
ADH_FBT     : 0.35  : fraction of the plan excess eaten under parental supervision
ADH_IND     : 0.30  : fraction eaten with individual therapy, x (1 - drive)
GOAL_LO     : 0.95  : %mBMI where the plan starts tapering to maintenance
GOAL_HI     : 1.02  : %mBMI where the plan is pure maintenance
GI_SAT_MAX  : 0.15  : max fractional loss of the plan excess (early satiety)
K_REST      : 1.6   : intake correction per unit (target - actual) %mBMI
PURGE_LOSS  : 0.20  : fraction of intake lost by purging at full drive
PROPH       : 0     : 1 = phosphate/magnesium/thiamine prophylaxis
KOUT_EI     : 0.25  : 1/day, intake adjustment toward target

// ---- eating-disorder cognition -------------------------------------------
KOUT_DRIVE  : 0.04  : 1/day, drive equilibration
K_STARVE    : 0.60  : starvation-perpetuation gain (Minnesota effect)
DRIVE_FLOOR : 0.05  : residual drive
TXR         : 1.0   : individual responsiveness to psychotherapy (multiplier)
KOUT_TX     : 0.10  : 1/day, decay of therapy engagement between sessions
EC50_TX     : 1.0   : sessions-equivalent for half-maximal engagement
EMAX_TX     : 0.25  : max fractional drive reduction while in therapy
K_COG       : 0.020 : 1/day, consolidation of durable cognitive change
K_COG_OFF   : 0.004 : 1/day, erosion of consolidated change per unit store deficit
COG_MAX     : 0.60  : max fractional drive reduction from consolidated change

// ---- energy expenditure ----------------------------------------------------
RMR_C       : 500   : kcal/day, Cunningham 1980 intercept
RMR_FFM     : 22.0  : kcal/kg FFM/day (Cunningham 1980)
RMR_FM      : 3.0   : kcal/kg FM/day
PAL0        : 0.35  : non-exercise activity as a fraction of REE
PAL_IN      : 0.15  : non-exercise activity when hospitalised (bed rest / activity restriction)
K_EXER      : 300   : kcal/day, compulsive exercise at full drive
K_SIH       : 0.50  : semi-starvation hyperactivity gain (low leptin)
EXER_IN     : 0.10  : fraction of exercise left when supervised
TEF_FRAC    : 0.10  : thermic effect of food
ADAPT_MAX   : 0.25  : max adaptive thermogenesis (fraction of REE)
KOUT_ADAPT  : 0.08  : 1/day
K_HYPERMET  : 0.30  : fractional REE rise at full refeeding surge

// ---- body composition (Forbes) --------------------------------------------
FORBES_C    : 10.4  : kg
RATIO_MIN   : 0.40  : lower bound on dFFM/dFM
RATIO_MAX   : 4.0   : upper bound on dFFM/dFM
RHO_FM_GAIN : 10850 : kcal/kg fat deposited (incl. synthesis)
RHO_FM_LOSS : 9440  : kcal/kg fat mobilised
RHO_FFM_GAIN: 2600  : kcal/kg lean (incl. glycogen-water and synthesis)
RHO_FFM_LOSS: 1800  : kcal/kg lean lost
K_CORT_PART : 0.25  : extra lean share of weight loss per unit hypercortisolaemia

// ---- starvation index -----------------------------------------------------
STORE_REF   : 0.35  : %mBMI deficit giving a maximal store signal
W_STORE     : 0.75  : weight of the store deficit
W_FLOW      : 0.45  : weight of the energy-flow deficit
FLOW_MIN    : -0.30 : most negative flow term (overfeeding)

// ---- hormones ---------------------------------------------------------------
K_LEP_FM    : 0.72  : ng/mL leptin per kg fat
LEP_ACUTE   : 0.35  : extra fractional leptin fall per unit starvation index
KOUT_LEP    : 2.5   : 1/day
LEP_NORM    : 11.0  : ng/mL
GHRL_NORM   : 620   : pg/mL
GHRL_MAX    : 1450  : pg/mL
KOUT_GHRL   : 1.5   : 1/day
T3_NORM     : 3.1   : pg/mL
T3_SUPP     : 0.55  : max fractional T3 fall
KOUT_T3     : 0.25  : 1/day
CORT_NORM   : 12.0  : ug/dL
K_CORT_DEF  : 0.55  : fractional cortisol rise per unit starvation index
K_CORT_DRV  : 0.20  : fractional cortisol rise per unit drive
KOUT_CORT   : 0.6   : 1/day
LEP50_GNRH  : 1.85  : ng/mL, leptin gate (Kopp 1997)
LEP_HILL    : 4     : -
FM_FRAC_GATE: 0.13  : fat fraction at half-maximal reproductive gate
FAT_HILL    : 3     : -
K_CORT_GNRH : 0.85  : cortisol brake on GnRH
KOUT_GNRH   : 0.025 : 1/day, pulse-generator recovery (months)
E2_BASAL    : 8     : pg/mL, non-ovarian estradiol
E2_MAX      : 70    : pg/mL, ovarian estradiol at full pulsatility
KOUT_E2     : 0.9   : 1/day
E2_NORM     : 65    : pg/mL
IGF1_NORM   : 300   : ng/mL
K_IGF       : 1.3   : IGF-1 = norm x exp(-K_IGF x starvation index)
KOUT_IGF1   : 0.35  : 1/day
OCP_ORAL    : 0     : 1 = oral ethinyl-estradiol contraceptive
OCP_IGF_SUPP: 0.20  : fractional IGF-1 suppression by oral EE (hepatic first pass)

// ---- bone -----------------------------------------------------------------
P1NP_NORM   : 1     : P1NP relative to age norm (state is a ratio)
CTX_NORM    : 1     : CTX relative to age norm (state is a ratio)
A_P1NP_IGF  : 0.85  : IGF-1 exponent of formation
K_P1NP_CORT : 0.30  : formation loss per unit relative hypercortisolaemia
K_P1NP_LEP  : 0.22  : formation loss from marrow adipogenic switch (low leptin)
B_CTX_ADOL  : 1.2   : IGF-1 (growth-turnover) exponent of resorption, adolescent
B_CTX_ADULT : 0.80  : same, adult
K_CTX_E2    : 0.55  : resorption rise per unit oestrogen deficit
K_CTX_CORT  : 0.28  : resorption rise per unit relative hypercortisolaemia
KOUT_P1NP   : 0.10  : 1/day
KOUT_CTX    : 0.20  : 1/day
K_BMD       : 0.050 : 1/year, BMD change per unit (formation - resorption)
ACCR_ADOL   : 0.030 : 1/year, peer peak-bone-mass accrual (adolescent)
BMD_SD      : 0.10  : relative BMD per Z-score unit

// ---- cardiac --------------------------------------------------------------
HR_NORM     : 72    : bpm
KOUT_HR     : 0.30  : 1/day
QTC_BASE    : 400   : ms
K_QTC_K     : 26    : ms per mEq/L below 4.0
K_QTC_MG    : 12    : ms per mg/dL below 2.0
K_QTC_BRADY : 0.35  : ms per bpm below 60

// ---- refeeding electrolytes -----------------------------------------------
DEPL_A      : 1.6   : occult deficit per unit %mBMI deficit
DEPL_B      : 0.35  : extra deficit per year of illness, per unit %mBMI deficit
K_DEPL_ON   : 0.02  : 1/day, accrual of occult deficit
K_DEPL_OFF  : 0.04  : 1/day per 1000 kcal/day positive balance, repletion
K_REPL_PROPH: 0.15  : 1/day, extra repletion with prophylaxis
KOUT_EIA    : 0.15  : 1/day, tissue adaptation to current intake
K_SURGE     : 1000  : kcal/day per unit surge
S50_SURGE   : 0.25  : surge for half-maximal insulin-driven shift
PHOS_NORM   : 3.9   : mg/dL
KOUT_PHOS   : 0.8   : 1/day
K_SHIFT_P   : 3.8   : mg/dL/day at full shift x deficit^2
K_NORM      : 4.1   : mEq/L
KOUT_K      : 0.7   : 1/day
K_SHIFT_K   : 0.55  : mEq/L/day
K_PURGE_K   : 0.45  : mEq/L/day loss at full purging
MG_NORM     : 2.05  : mg/dL
KOUT_MG     : 0.7   : 1/day
K_SHIFT_MG  : 0.40  : mg/dL/day
PROPH_EFF   : 0.6   : fraction of the shift offset by prophylaxis
THIA_DIET   : 0.00025 : 1/day per kcal, dietary thiamine repletion
K_THIA_GLYC : 0.0004  : 1/day per kcal x surge, thiamine use
KOUT_THIA   : 0.02  : 1/day
THIA_PROPH  : 0.10  : 1/day, thiamine repletion with prophylaxis

// ---- olanzapine (Callaghan 1999; Bigos 2008 popPK) ------------------------
KA_OLZ      : 12    : 1/day (tmax ~5 h)
CL_OLZ      : 380   : L/day CL/F (female non-smoker ~16 L/h)
V_OLZ       : 1000  : L, V/F
SMOKER      : 0     : 1 = smoker (CYP1A2 induction, CL x 1.5)
EC50_OLZ    : 12    : ng/mL, appetite/set-point effect
OLZ_SP      : 0.065 : max rise in defended %mBMI (H1/5-HT2C appetite)
EMAX_OLZ_COG: 0.03  : max fractional drive reduction (Attia 2019: none)

// ---- fluoxetine (Altamura 1994) ------------------------------------------
CL_FLX      : 190   : L/day, fluoxetine total clearance (t1/2 ~2.6 d)
FM_NFLX     : 0.60  : fraction of fluoxetine clearance forming norfluoxetine
V_FLX       : 700   : L
CL_NFLX     : 54    : L/day (t1/2 ~9 d)
EC50_SERT   : 80    : ng/mL, fluoxetine + norfluoxetine for 50 % SERT occupancy
EMAX_FLX    : 0.04  : max fractional drive reduction (Walsh 2006: none)
GATE_MBMI50 : 0.90  : %mBMI at half-open nutritional gate
GATE_HILL   : 8     : -

// ---- transdermal estradiol 100 ug/day (twice-weekly patch) ---------------
KA_E2P      : 4.0   : 1/day, skin depot to circulation (patch itself is zero-order)
CL_E2       : 1300  : L/day, estradiol metabolic clearance
V_E2        : 260   : L

// ---- teriparatide 20 ug/day and risedronate 35 mg/week --------------------
KOUT_TPTD   : 6.0   : 1/day, anabolic effect compartment
EC50_TPTD   : 1.0   : ug
EMAX_TPTD_P : 1.5   : max fractional P1NP rise
K_TPTD_BMD  : 0.21  : 1/year, direct anabolic (modelling-based) BMD gain
FBIO_BIS       : 0.0063: oral bioavailability of risedronate
F_BONE      : 0.50  : fraction of absorbed dose taken up by bone
KOUT_BIS    : 0.03  : 1/day, release from active bone surface
EC50_BIS    : 0.03  : mg on bone
EMAX_BIS    : 0.70  : max fractional resorption suppression

$CMT @annotated
OLZ_GUT  : olanzapine gut depot (mg)
OLZ_C    : olanzapine central (mg)
FLX_C    : fluoxetine (mg)
NFLX_C   : norfluoxetine (mg)
E2_DEP   : estradiol patch depot (mg)
E2_X     : exogenous estradiol (mg)
TPTD     : teriparatide anabolic effect compartment (ug)
BIS      : risedronate on bone surface (mg)
THERAPY  : psychotherapy engagement (sessions)
COG      : consolidated cognitive change (0-1)
DRIVE    : eating-disorder cognition drive (0-1)
EI       : energy intake (kcal/day)
EI_ADAPT : tissue-adapted intake (kcal/day)
FM       : fat mass (kg)
FFM      : fat-free mass (kg)
ADAPT    : adaptive thermogenesis (fraction)
LEP      : leptin (ng/mL)
GHRL     : acyl-ghrelin (pg/mL)
T3       : free T3 (pg/mL)
CORT     : cortisol (ug/dL)
GNRH     : GnRH pulse index (0-1)
E2       : endogenous estradiol (pg/mL)
IGF1     : IGF-1 (ng/mL)
P1NP     : formation marker (ratio to age norm)
CTX      : resorption marker (ratio to age norm)
BMDR     : lumbar BMD relative to presentation
HR       : heart rate (bpm)
DEPL     : occult phosphate deficit (0-1)
PHOS     : serum phosphate (mg/dL)
POT      : serum potassium (mEq/L)
MG       : serum magnesium (mg/dL)
THIA     : thiamine stores (0-1)

$GLOBAL
static double clamp01(double x) { return x < 0 ? 0 : (x > 1 ? 1 : x); }
static double hill(double x, double x50, double n) {
  if (x <= 0) return 0;
  return pow(x, n) / (pow(x50, n) + pow(x, n));
}

$MAIN
// ---------------- closed-form untreated steady state -----------------------
double W0     = BASE_BMI * HT * HT;
double PM0    = BASE_BMI / MEDIAN_BMI;
double FM0    = W0 * FM_FRAC0;
double FFM0   = W0 - FM0;
double starve0 = K_STARVE * (1 - PM0/0.95); if (starve0 < 0) starve0 = 0;
double DRIVE0 = SEV * (1 + starve0);
if (DRIVE0 > 1) DRIVE0 = 1; if (DRIVE0 < DRIVE_FLOOR) DRIVE0 = DRIVE_FLOOR;
double fdef0  = clamp01(W_STORE * clamp01((1 - PM0)/STORE_REF));
double ADAPT0 = ADAPT_MAX * fdef0;
double LEP0   = K_LEP_FM * FM0 * (1 - LEP_ACUTE * fdef0); if (LEP0 < 0.1) LEP0 = 0.1;
double CORT0  = CORT_NORM * (1 + K_CORT_DEF * fdef0 + K_CORT_DRV * DRIVE0);
double T30    = T3_NORM * (1 - T3_SUPP * fdef0);
double cbr0   = 1.0 / (1 + K_CORT_GNRH * (CORT0/CORT_NORM - 1)); if (cbr0 > 1) cbr0 = 1;
double GNRH0  = hill(LEP0, LEP50_GNRH, LEP_HILL) * hill(FM0/W0, FM_FRAC_GATE, FAT_HILL) * cbr0;
double E20    = E2_BASAL + E2_MAX * GNRH0;
double IGF10  = IGF1_NORM * exp(-K_IGF * fdef0) * (1 - OCP_ORAL * OCP_IGF_SUPP);
double crel0  = CORT0/CORT_NORM - 1; if (crel0 < 0) crel0 = 0;
double ldef0  = clamp01(1 - LEP0/LEP_NORM);
double e2eff0 = (OCP_ORAL > 0) ? E2_NORM : E20;
double edef0  = clamp01(1 - e2eff0/E2_NORM);
double bctx   = (ADOLESCENT > 0) ? B_CTX_ADOL : B_CTX_ADULT;
double P1NP0  = P1NP_NORM * pow(IGF10/IGF1_NORM, A_P1NP_IGF) * (1 - K_P1NP_CORT*crel0) * (1 - K_P1NP_LEP*ldef0);
double CTX0   = CTX_NORM * pow(IGF10/IGF1_NORM, bctx) * (1 + K_CTX_E2*edef0) * (1 + K_CTX_CORT*crel0);
double HR0    = HR_NORM - HR_BRADY_MAX * (0.6*(1 - T30/T3_NORM) + 0.4*fdef0); if (HR0 < 32) HR0 = 32;
double DEPL0  = (1 - PM0) * (DEPL_A + DEPL_B * ILLNESS_DUR);
if (DEPL0 > 0.95) DEPL0 = 0.95; if (DEPL0 < 0) DEPL0 = 0;
double POT0   = K_NORM - K_PURGE_K * (PURGE > 0 ? DRIVE0 : 0) / KOUT_K;
// weight-stable intake = maintenance requirement at presentation
double sih0   = 1 + K_SIH * (1 - LEP0/LEP_NORM); if (sih0 < 1) sih0 = 1;
double REE0   = (RMR_C + RMR_FFM*FFM0 + RMR_FM*FM0) * (1 - ADAPT0);
double need0  = REE0 * (1 + PAL0) + K_EXER * DRIVE0 * sih0;
double EI0    = need0 / (1 - TEF_FRAC);
if (PURGE > 0) EI0 = EI0 / (1 - PURGE_LOSS * DRIVE0);  // eaten; the purged part is lost
double EIA0   = EI0 * (1 - PURGE_LOSS * (PURGE > 0 ? DRIVE0 : 0));
double THIA0  = THIA_DIET*EIA0 / (THIA_DIET*EIA0 + KOUT_THIA);

OLZ_GUT_0 = 0; OLZ_C_0 = 0; FLX_C_0 = 0; NFLX_C_0 = 0; E2_DEP_0 = 0; E2_X_0 = 0;
TPTD_0 = 0; BIS_0 = 0; THERAPY_0 = 0; COG_0 = 0;
DRIVE_0 = DRIVE0; EI_0 = EI0; EI_ADAPT_0 = EI0; FM_0 = FM0; FFM_0 = FFM0;
ADAPT_0 = ADAPT0; LEP_0 = LEP0;
GHRL_0 = GHRL_NORM + (GHRL_MAX - GHRL_NORM) * clamp01(1 - PM0);
T3_0 = T30; CORT_0 = CORT0; GNRH_0 = GNRH0; E2_0 = E20; IGF1_0 = IGF10;
P1NP_0 = P1NP0; CTX_0 = CTX0; BMDR_0 = 1; HR_0 = HR0;
DEPL_0 = DEPL0; PHOS_0 = PHOS_NORM; POT_0 = POT0; MG_0 = MG_NORM; THIA_0 = THIA0;

$ODE
// ---------------- care setting and plan -------------------------------------
bool  dc    = (DISCHARGE_DAY > 0 && SOLVERTIME > DISCHARGE_DAY);
double inpt = (INPATIENT > 0 && !dc) ? 1.0 : 0.0;
double plan = 0;
if (EI_START > 0) {
  plan = EI_START + EI_ESCAL * SOLVERTIME;
  if (plan > EI_PLAN_MAX) plan = EI_PLAN_MAX;
}
if (dc) plan = POST_DC_PLAN;

// ---------------- PK -------------------------------------------------------
double cl_olz = CL_OLZ * (SMOKER > 0 ? 1.5 : 1.0);
dxdt_OLZ_GUT = -KA_OLZ * OLZ_GUT;
dxdt_OLZ_C   =  KA_OLZ * OLZ_GUT - cl_olz/V_OLZ * OLZ_C;
dxdt_FLX_C   = -CL_FLX/V_FLX * FLX_C;
dxdt_NFLX_C  =  FM_NFLX * CL_FLX/V_FLX * FLX_C - CL_NFLX/V_FLX * NFLX_C;
dxdt_E2_DEP  = -KA_E2P * E2_DEP;
dxdt_E2_X    =  KA_E2P * E2_DEP - CL_E2/V_E2 * E2_X;
dxdt_TPTD    = -KOUT_TPTD * TPTD;
dxdt_BIS     = -KOUT_BIS * BIS;
dxdt_THERAPY = -KOUT_TX * THERAPY;

double c_olz  = OLZ_C / V_OLZ * 1000.0;                 // ng/mL
double c_ser  = (FLX_C + NFLX_C) / V_FLX * 1000.0;      // ng/mL
double e2x    = E2_X / V_E2 * 1.0e6;                    // pg/mL
double olz_o  = c_olz / (EC50_OLZ + c_olz);
double sert   = c_ser / (EC50_SERT + c_ser);
double tx_o   = THERAPY / (EC50_TX + THERAPY);
double tx_eff = EMAX_TX * TXR * tx_o; if (tx_eff > 0.9) tx_eff = 0.9;
double tptd_o = TPTD / (EC50_TPTD + TPTD);
double bis_e  = EMAX_BIS * BIS / (EC50_BIS + BIS);

// ---------------- anthropometrics and expenditure --------------------------
double WT    = FM + FFM;
double PM    = WT / (HT*HT) / MEDIAN_BMI;
double PM0b  = BASE_BMI / MEDIAN_BMI;
double surge = (EI - EI_ADAPT) / K_SURGE; if (surge < 0) surge = 0;
double sfrac = surge / (S50_SURGE + surge);
double REE   = (RMR_C + RMR_FFM*FFM + RMR_FM*FM) * (1 - ADAPT) * (1 + K_HYPERMET * sfrac);
double sih   = 1 + K_SIH * (1 - LEP/LEP_NORM); if (sih < 1) sih = 1;
double EXER  = K_EXER * DRIVE * sih * (inpt > 0 ? EXER_IN : 1.0);
double need  = REE * (1 + (inpt > 0 ? PAL_IN : PAL0)) + EXER;
double maint = need / (1 - TEF_FRAC);
double purge_act = (PURGE > 0) ? DRIVE : 0.0;
double EIabs = EI * (1 - PURGE_LOSS * purge_act);       // absorbed intake
double EB    = EIabs - need - TEF_FRAC * EIabs;

double store_def = clamp01((1 - PM)/STORE_REF);
double flow_def  = 1 - EIabs / maint;
if (flow_def < FLOW_MIN) flow_def = FLOW_MIN; if (flow_def > 1) flow_def = 1;
double fdef = clamp01(W_STORE * store_def + W_FLOW * flow_def);

// ---------------- cognition --------------------------------------------------
double starve = K_STARVE * (1 - PM/0.95); if (starve < 0) starve = 0;
double gate   = hill(PM, GATE_MBMI50, GATE_HILL);
double flx_e  = EMAX_FLX * sert * gate;
double drv_t  = SEV * (1 + starve) * (1 - tx_eff) * (1 - COG_MAX * COG)
                * (1 - EMAX_OLZ_COG * olz_o) * (1 - flx_e);
if (drv_t > 1) drv_t = 1; if (drv_t < DRIVE_FLOOR) drv_t = DRIVE_FLOOR;
double DRIVEss = SEV * (1 + K_STARVE * (PM0b < 0.95 ? 1 - PM0b/0.95 : 0));
if (DRIVEss > 1) DRIVEss = 1; if (DRIVEss < DRIVE_FLOOR) DRIVEss = DRIVE_FLOOR;
dxdt_DRIVE = KOUT_DRIVE * (drv_t - DRIVE);
dxdt_COG   = K_COG * TXR * tx_o * (1 - COG) - K_COG_OFF * store_def * COG;

// ---------------- intake --------------------------------------------------------
// defended %mBMI: the presenting BMI at the untreated drive, rising toward the
// median as drive falls; olanzapine adds an appetite-driven rise.
double pm_tgt = 1 - (1 - PM0b) * DRIVE / DRIVEss + OLZ_SP * olz_o;
double free_i = maint * (1 + K_REST * (pm_tgt - PM));
if (free_i < 0.4*maint) free_i = 0.4*maint; if (free_i > 1.6*maint) free_i = 1.6*maint;
double sup = inpt > 0 ? ADH_IN : (FBT > 0 ? ADH_FBT : ADH_IND * (1 - DRIVE));
double taper = clamp01((PM - GOAL_LO)/(GOAL_HI - GOAL_LO));
double gi_pen = GI_SAT_MAX * clamp01(1 - PM);
double excess = plan - free_i; if (excess < 0) excess = 0;
double ei_t = free_i + sup * excess * (1 - taper) * (1 - gi_pen);
// supervised inpatient meals replace self-chosen intake, also when the plan is below it
if (inpt > 0 && plan > 0) {
  double pl = plan * (1 - taper) + maint * taper;
  ei_t = sup * (pl > free_i ? free_i + (pl - free_i) * (1 - gi_pen) : pl) + (1 - sup) * free_i;
}
if (PURGE > 0) ei_t = ei_t / (1 - PURGE_LOSS * DRIVEss);   // purgers eat more, lose more
if (ei_t < 150) ei_t = 150;
dxdt_EI       = KOUT_EI * (ei_t - EI);
dxdt_EI_ADAPT = KOUT_EIA * (EI - EI_ADAPT);

// ---------------- body composition --------------------------------------------
double crel = CORT/CORT_NORM - 1; if (crel < 0) crel = 0;
double ratio = FORBES_C / FM;
if (EB < 0) ratio *= (1 + K_CORT_PART * crel);
if (ratio < RATIO_MIN) ratio = RATIO_MIN; if (ratio > RATIO_MAX) ratio = RATIO_MAX;
double rfm  = EB >= 0 ? RHO_FM_GAIN  : RHO_FM_LOSS;
double rffm = EB >= 0 ? RHO_FFM_GAIN : RHO_FFM_LOSS;
double dFM  = EB / (rfm + rffm * ratio);
dxdt_FM  = dFM;
dxdt_FFM = ratio * dFM;
if (FM  < 0.5 && dxdt_FM  < 0) dxdt_FM  = 0;
if (FFM < 20  && dxdt_FFM < 0) dxdt_FFM = 0;
dxdt_ADAPT = KOUT_ADAPT * (ADAPT_MAX * fdef - ADAPT);

// ---------------- hormones -------------------------------------------------------
double lep_t = K_LEP_FM * FM * (1 - LEP_ACUTE * fdef); if (lep_t < 0.1) lep_t = 0.1;
dxdt_LEP  = KOUT_LEP * (lep_t - LEP);
dxdt_GHRL = KOUT_GHRL * (GHRL_NORM + (GHRL_MAX - GHRL_NORM) * clamp01(1 - PM) - GHRL);
dxdt_T3   = KOUT_T3 * (T3_NORM * (1 - T3_SUPP * fdef) - T3);
dxdt_CORT = KOUT_CORT * (CORT_NORM * (1 + K_CORT_DEF * fdef + K_CORT_DRV * DRIVE) - CORT);
double cbr = 1.0 / (1 + K_CORT_GNRH * (CORT/CORT_NORM - 1)); if (cbr > 1) cbr = 1;
dxdt_GNRH = KOUT_GNRH * (hill(LEP, LEP50_GNRH, LEP_HILL) * hill(FM/WT, FM_FRAC_GATE, FAT_HILL) * cbr - GNRH);
dxdt_E2   = KOUT_E2 * (E2_BASAL + E2_MAX * GNRH - E2);
dxdt_IGF1 = KOUT_IGF1 * (IGF1_NORM * exp(-K_IGF * fdef) * (1 - OCP_ORAL * OCP_IGF_SUPP) - IGF1);

// ---------------- bone -------------------------------------------------------------
double E2tot = E2 + e2x;
double e2eff = (OCP_ORAL > 0) ? E2_NORM : E2tot;            // EE fully oestrogenic at bone
double ldef  = clamp01(1 - LEP/LEP_NORM);
double edef  = clamp01(1 - e2eff/E2_NORM);
double bc    = (ADOLESCENT > 0) ? B_CTX_ADOL : B_CTX_ADULT;
double p1np_t = P1NP_NORM * pow(IGF1/IGF1_NORM, A_P1NP_IGF) * (1 - K_P1NP_CORT*crel)
                * (1 - K_P1NP_LEP*ldef) * (1 + EMAX_TPTD_P * tptd_o);
double ctx_t  = CTX_NORM * pow(IGF1/IGF1_NORM, bc) * (1 + K_CTX_E2*edef)
                * (1 + K_CTX_CORT*crel) * (1 - bis_e);
dxdt_P1NP = KOUT_P1NP * (p1np_t - P1NP);
dxdt_CTX  = KOUT_CTX  * (ctx_t - CTX);
// adolescents accrue peak bone mass only with adequate oestrogen and IGF-1
double e2ad  = e2eff / E2_NORM; if (e2ad > 1) e2ad = 1;
double igfad = IGF1 / IGF1_NORM; if (igfad > 1) igfad = 1;
double accr  = (ADOLESCENT > 0) ? ACCR_ADOL * e2ad * pow(igfad, 0.3) : 0.0;
dxdt_BMDR = BMDR * ((K_BMD * ((P1NP - 1) - (CTX - 1)) + accr + K_TPTD_BMD * tptd_o) / 365.0);

// ---------------- heart rate ---------------------------------------------------------
double hr_t = HR_NORM - HR_BRADY_MAX * (0.6*(1 - T3/T3_NORM) + 0.4*fdef); if (hr_t < 32) hr_t = 32;
dxdt_HR = KOUT_HR * (hr_t - HR);

// ---------------- refeeding --------------------------------------------------------
double depl_t = (1 - PM) * (DEPL_A + DEPL_B * ILLNESS_DUR);
if (depl_t > 0.95) depl_t = 0.95; if (depl_t < 0) depl_t = 0;
double on   = (depl_t > DEPL) ? K_DEPL_ON * (depl_t - DEPL) : 0.0;
double repl = (EB > 0 ? K_DEPL_OFF * EB/1000.0 : 0.0) + K_REPL_PROPH * PROPH;
dxdt_DEPL = on - repl * DEPL;
double shift = sfrac * DEPL * DEPL * (1 - PROPH_EFF * PROPH);
dxdt_PHOS = KOUT_PHOS * (PHOS_NORM - PHOS) - K_SHIFT_P  * shift;
dxdt_POT  = KOUT_K    * (K_NORM - POT)     - K_SHIFT_K  * shift - K_PURGE_K * purge_act;
dxdt_MG   = KOUT_MG   * (MG_NORM - MG)     - K_SHIFT_MG * shift;
dxdt_THIA = THIA_DIET * EIabs * (1 - THIA) + THIA_PROPH * PROPH * (1 - THIA)
            - K_THIA_GLYC * EIabs * sfrac * THIA - KOUT_THIA * THIA;

$TABLE
double WTt   = FM + FFM;
double BMIt  = WTt / (HT*HT);
double pmb   = 100.0 * BMIt / MEDIAN_BMI;
double peer  = (ADOLESCENT > 0) ? exp(ACCR_ADOL * TIME / 365.0) : 1.0;
double Z     = BMD_Z0 + (BMDR/peer - 1) / BMD_SD;
double qtc   = QTC_BASE + K_QTC_K*(4.0 - POT) + K_QTC_MG*(2.0 - MG) + K_QTC_BRADY*(60 - HR);
if (qtc < 360) qtc = 360;
double E2all = E2 + E2_X / V_E2 * 1.0e6;
double EDEQ  = 4.8 * DRIVE;
capture BMI = BMIt;
capture EB_kcal = (EI*(1 - PURGE_LOSS*(PURGE > 0 ? DRIVE : 0)))*(1 - TEF_FRAC) - ((RMR_C + RMR_FFM*FFM + RMR_FM*FM)*(1 - ADAPT)*(1 + K_HYPERMET*(EI > EI_ADAPT ? ((EI-EI_ADAPT)/K_SURGE)/(S50_SURGE + (EI-EI_ADAPT)/K_SURGE) : 0))*(1 + ((INPATIENT > 0 && !(DISCHARGE_DAY > 0 && TIME > DISCHARGE_DAY)) ? PAL_IN : PAL0)) + K_EXER*DRIVE*(LEP < LEP_NORM ? 1 + K_SIH*(1 - LEP/LEP_NORM) : 1)*((INPATIENT > 0 && !(DISCHARGE_DAY > 0 && TIME > DISCHARGE_DAY)) ? EXER_IN : 1.0));
capture pmBMI = pmb;
capture Weight = WTt;
capture FatPct = 100.0 * FM / WTt;
capture EDEQ_global = EDEQ;
capture Remission = (pmb >= 95 && EDEQ < 2.77) ? 1 : 0;
capture Cp_OLZ = OLZ_C / V_OLZ * 1000.0;
capture Cp_FLX = FLX_C / V_FLX * 1000.0;
capture Cp_NFLX = NFLX_C / V_FLX * 1000.0;
capture SERT_occ = 100.0 * ((FLX_C + NFLX_C)/V_FLX*1000.0) / (EC50_SERT + (FLX_C + NFLX_C)/V_FLX*1000.0);
capture E2_total = E2all;
capture BMD_Z = Z;
capture BMD_pct = 100.0 * (BMDR - 1);
capture QTc = qtc;
capture Menses = (GNRH >= 0.5) ? 1 : 0;
capture Stable = (HR >= 45 && pmb >= 75) ? 1 : 0;
capture REE_kg = (RMR_C + RMR_FFM*FFM + RMR_FM*FM) * (1 - ADAPT) *
  (1 + K_HYPERMET * (EI > EI_ADAPT ? ((EI-EI_ADAPT)/K_SURGE)/(S50_SURGE + (EI-EI_ADAPT)/K_SURGE) : 0)) / WTt;
