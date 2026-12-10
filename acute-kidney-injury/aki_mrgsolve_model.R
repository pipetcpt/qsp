## =====================================================================
## Acute Kidney Injury (AKI) — QSP mrgsolve model, v2 (2026-12-10)
## =====================================================================
## Subtypes covered: ischaemia-reperfusion (IRI, e.g. cardiac surgery),
## nephrotoxic (cisplatin) and sepsis-associated AKI (SA-AKI).
##
## v2 replaces the v1 model (2026-06-28), which did not load (compartments
## in $CAPTURE) and whose baseline was not a steady state: with no insult at
## all, ATP grew without bound, ROS rose to >10^4 and tubular viability fell
## to 0.  See aki_validation_report.md for the full defect list.
##
## Conventions
##   time              hours
##   amounts           mg (furosemide, NAC, cisplatin), ug (noradrenaline)
##   concentrations    mg/L (drugs), ng/mL (NGAL, KIM-1), pg/mL (cytokines)
##   serum creatinine  carried as mg/L in the model, reported as mg/dL
##   cell pools        fractions of the proximal tubular mass (TUB+INJ+DEAD=1)
##
## Every structural parameter is either taken from a cited source (see
## aki_references.md) or marked ASSUMED and calibrated against the targets in
## aki_validate() / aki_calibration.csv.
## =====================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
})

aki_code <- '
$PROB
Acute kidney injury QSP model (v2)
26 ODEs: furosemide / noradrenaline / NAC / cisplatin PK, oxygen delivery and
ATP, xanthine-oxidase substrate, ROS/GSH redox, a three-pool tubular mass
(viable / injured / lost), haemodynamics and GFR, creatinine and cystatin C,
NGAL and KIM-1, urine output, TNF/IL-6, repair capacity and the
TGF-beta - myofibroblast - fibrosis arm that drives AKI-to-CKD.

$PARAM @annotated
WT      :  70   : Body weight (kg)
GFR0    : 100   : Baseline GFR (mL/min/1.73m2)
SCR_B   :   0.9 : Baseline serum creatinine (mg/dL)
CYSC_B  :   0.8 : Baseline cystatin C (mg/L)
MAP0    :  85   : Baseline mean arterial pressure (mmHg)
MAP_AUT :  75   : Lower limit of renal autoregulation (mmHg)

// --- insults (smooth square waves in time) -------------------------------
ISCH    :   0   : Ischaemia severity, fraction of renal blood flow lost (0-1)
ISCH_T0 :   0   : Ischaemia start (h)
ISCH_DUR:   0   : Ischaemia duration (h)
SEPS    :   0   : Sepsis severity (0-1)
SEPS_T0 :   0   : Sepsis start (h)
KSEPS   :   0.0144 : Sepsis resolution rate (1/h, t1/2 2 d)
HYPOV   :   0   : Additional MAP fall from hypovolaemia (fraction)

// --- oxygen delivery and ATP ---------------------------------------------
KATP    :   6   : ATP equilibration rate (1/h) [ASSUMED, minutes-scale]
SHUNT   :   0.22: Fraction of O2 delivery lost to microvascular shunting at SEPS=1
KHXP    :   0.8 : Hypoxanthine accumulation rate (1/h) [ASSUMED]
KHXO    :   2.0 : Xanthine-oxidase turnover on reperfusion (1/h) [ASSUMED]

// --- redox ----------------------------------------------------------------
KROS0   :   0.5 : GSH-independent ROS removal (SOD/catalase/Prx) (1/h) [ASSUMED]
KROSG   :   0.5 : GSH-dependent ROS removal (1/h) [ASSUMED]
AROS_HX :   1.2 : ROS yield per unit xanthine-oxidase flux [ASSUMED]
AROS_INF:   0.90: ROS production from inflammation [ASSUMED]
AROS_CIS:   0.30: ROS production from kidney platinum [ASSUMED]
KGSYN   :   0.50: GSH synthesis and GSSG recycling toward normal (1/h)
KGOX    :   0.35: GSH oxidation per unit excess ROS (1/h)
EMAX_NAC:   1.0 : Maximum fractional increase in GSH synthesis by NAC
EC50_NAC: 100   : NAC concentration for half-maximal GSH effect (mg/L)

// --- tubular injury, death and regeneration -------------------------------
KINJ_A  :   1.2 : Maximum ATP-depletion (necrotic) injury rate (1/h)
EC50_A  :   0.55: ATP deficit for half-maximal necrotic injury
HILL_A  :   4   : Hill coefficient of the ATP-injury relation
KINJ_S  :   0.05: Maximum oxidative/inflammatory/toxic injury rate (1/h)
EC50_S  :   0.35: Composite stress for half-maximal injury
HILL_S  :   2   : Hill coefficient of the stress-injury relation
W_ATP   :   1.0 : Weight of ATP depletion in the composite stress
W_ROS   :   0.35: Weight of oxidative stress in the composite stress
W_INF   :   0.25: Weight of inflammation in the composite stress
W_CIS   :   0.16: Weight of kidney platinum in the composite stress
EC50_ROSX:  1.5 : Excess ROS for half-maximal oxidative stress
EC50_TNF :  60  : TNF-alpha above baseline for half-maximal effect (pg/mL)
EC50_IL6 : 150  : IL-6 above baseline for half-maximal effect (pg/mL)
EC50_CIS :   3  : Kidney platinum for half-maximal toxic stress (mg/L)
KCE_CIS  :   0.020: Transduction rate of platinum injury signalling (1/h)
KDEATH  :   0.30: Maximum injured -> lost rate (1/h)
EC50_D  :   1.2 : Stress for half-maximal cell death
HILL_D  :   3   : Hill coefficient of the stress-death relation
KREDIF  :   0.011: Injured -> viable redifferentiation (1/h)
KREGEN  :   0.012: Regeneration of lost tubular mass (1/h)

// --- haemodynamics and GFR -------------------------------------------------
EMAX_NE :   0.33: Maximum fractional MAP increase by noradrenaline
EC50_NE :   2.0 : Noradrenaline concentration for half-maximal MAP effect (ug/L)
V_NE    :  14   : Noradrenaline volume of distribution (L)
CL_NE   : 233   : Noradrenaline clearance (L/h, t1/2 ~2.5 min)
FR_INJ   :   0.35: Filtration retained by injured (dedifferentiated) nephrons
K_TGF   :   0.60: Tubuloglomerular-feedback and backleak loss per unit damaged mass

// --- creatinine, cystatin C, CRRT -----------------------------------------
FVD_CR  :   0.6 : Creatinine distribution volume (L/kg)
KCYS_EL :   0.09: Cystatin C elimination at normal GFR (1/h)
CRRT    :   0   : CRRT on (1) / off (0)
CRRT_T0 :   0   : CRRT start (h)
CRRT_EFF:  25   : CRRT effluent dose (mL/kg/h)
CRRT_IL6:   0.3 : CRRT IL-6 clearance (L/h)

// --- urine output ----------------------------------------------------------
FE_H2O  :   0.010: Baseline fractional excretion of filtered water
FE_TUB  :   0.035: Extra fractional excretion from tubular Na wasting (damaged mass = 1)
FE_FUR  :   0.110: Maximum extra fractional excretion from loop blockade
EC50_FUR:   1.2 : Luminal furosemide index for half-maximal natriuresis [ASSUMED]
OAT_CAP :   1.0 : Tubular secretory (OAT1/3) capacity, 1 = normal

// --- furosemide PK (2-compartment) ----------------------------------------
KA_FUR  :   1.4 : Oral absorption rate (1/h)
F_FUR   :   0.55: Oral bioavailability
V1_FUR  :   9   : Central volume (L)
V2_FUR  :   7   : Peripheral volume (L)
Q_FUR   :   3   : Intercompartmental clearance (L/h)
CLNR_FUR:   3.4 : Non-renal furosemide clearance (L/h)
CLR_FUR :   5.0 : Renal furosemide clearance at normal function (L/h)

// --- NAC PK ----------------------------------------------------------------
V_NAC   :  22   : NAC volume of distribution (L)
CL_NAC  :  20   : NAC clearance (L/h)

// --- cisplatin PK (free platinum) -----------------------------------------
V1_CIS  :  18   : Free platinum central volume (L)
V2_CIS  :  40   : Free platinum peripheral volume (L)
Q_CIS   :  12   : Free platinum intercompartmental clearance (L/h)
CL_CIS  :  40   : Free platinum clearance (L/h)
V_KID   :   0.3 : Kidney tissue volume (L)
KUP_CIS :   0.55: OCT2-mediated kidney platinum uptake (L/h)
KOUT_CIS:   0.012: Kidney platinum efflux (1/h, t1/2 ~2.4 d)

// --- inflammation ----------------------------------------------------------
TNF_B   :   3   : Baseline TNF-alpha (pg/mL)
IL6_B   :   5   : Baseline IL-6 (pg/mL)
KTNF_D  :   0.5 : TNF-alpha elimination (1/h)
KIL6_D  :   0.15: IL-6 elimination (1/h)
A_TNF_S :  35   : TNF induction by sepsis
A_TNF_D :   1.5 : TNF induction by the cell-death (DAMP) flux
A_TNF_C :   0.8 : TNF induction by standing damaged tubular mass
A_IL6_S :  90   : IL-6 induction by sepsis
A_IL6_T :  12   : IL-6 induction by TNF
A_IL6_D :   6   : IL-6 induction by damaged tubular mass
A_IL6_P :   8   : IL-6 induction by the cell-death (DAMP) flux

// --- biomarkers ------------------------------------------------------------
NGAL_B  :   8   : Baseline plasma NGAL (ng/mL)
KNG_EL  :   1.00: NGAL elimination (1/h)
A_NG_INJ: 300   : NGAL release per unit injured mass (ng/mL/h)
A_NG_INF:   1.5 : NGAL release from systemic inflammation
KIM1_B  :   0.4 : Baseline urinary KIM-1 (ng/mL)
KKIM_EL :   0.045: KIM-1 elimination (1/h)
A_KIM   :  20   : KIM-1 shedding per unit damaged mass (ng/mL/h)

// --- repair, TGF-beta, fibrosis -------------------------------------------
KREP_P  :   0.02 : Recovery of repair capacity (1/h)
KREP_I  :   0.020: Loss of repair capacity per unit excess IL-6 (1/h)
KREP_F  :   0.010: Loss of repair capacity from fibrosis (1/h)
KTGF_D  :   0.02 : TGF-beta1 turnover (1/h)
A_TGF_D :   1.2  : TGF-beta1 induction by damaged tubular mass
A_TGF_I :   1.20 : TGF-beta1 induction per unit excess IL-6
KMYO_A  :   0.0004: Basal myofibroblast activation (1/h)
KMYO_D  :   0.02 : Myofibroblast turnover (1/h)
KMYO_T  :   0.006: Myofibroblast activation per unit TGF-beta1 above baseline (1/h)
KFIB    :   0.0022: Fibrosis accrual per unit excess myofibroblast (1/h)
KFIB_R  :   0.0009: Fibrosis resolution (1/h)

$CMT @annotated
FUR_GUT : Furosemide, gut (mg)
FUR_CEN : Furosemide, central (mg)
FUR_PER : Furosemide, peripheral (mg)
NE_CEN  : Noradrenaline, central (ug)
NAC_CEN : N-acetylcysteine, central (mg)
CIS_CEN : Free platinum, central (mg)
CIS_PER : Free platinum, peripheral (mg)
CIS_KID : Platinum in kidney tissue (mg)
ATP     : Tubular ATP (fraction of normal)
HX      : Hypoxanthine / XO substrate pool (normalised)
ROS     : Reactive oxygen species (normalised, 1 = normal)
GSH     : Glutathione (normalised, 1 = normal)
TUB     : Viable proximal tubular mass (fraction)
INJ     : Injured / dedifferentiated tubular mass (fraction)
DEAD    : Lost tubular mass (fraction)
TNF     : TNF-alpha (pg/mL)
IL6     : IL-6 (pg/mL)
NGAL    : Plasma NGAL (ng/mL)
KIM1    : Urinary KIM-1 (ng/mL)
CRE     : Serum creatinine (mg/L)
CYSC    : Serum cystatin C (mg/L)
UO      : Cumulative urine output (L)
REPAIR  : Repair capacity (normalised)
TGFB    : TGF-beta1 (normalised)
MYO     : Myofibroblast burden (fraction)
FIB     : Interstitial fibrosis (fraction)
CISEFF  : Platinum injury signal (DNA damage / p53 axis, 0-1)

$MAIN
// ---- self-consistent baseline (every state starts at its steady state) ----
double CLCR0  = 0.06 * GFR0;                 // L/h at baseline GFR
double CRPROD = SCR_B * 10.0 * CLCR0;        // mg/h, ~1.3 g/d at 0.9 mg/dL
double MYO_SS = KMYO_A / (KMYO_A + KMYO_D);

ATP_0    = 1.0;
HX_0     = 0.0;
ROS_0    = 1.0;
GSH_0    = 1.0;
TUB_0    = 1.0;
INJ_0    = 0.0;
DEAD_0   = 0.0;
TNF_0    = TNF_B;
IL6_0    = IL6_B;
NGAL_0   = NGAL_B;
KIM1_0   = KIM1_B;
CRE_0    = SCR_B * 10.0;
CYSC_0   = CYSC_B;
REPAIR_0 = 1.0;
TGFB_0   = 1.0;
MYO_0    = MYO_SS;
FIB_0    = 0.0;
CISEFF_0 = 0.0;
UO_0     = 0.0;

$ODE
double t = SOLVERTIME;

// ---- insult time courses (smooth, to keep lsoda happy) -------------------
double w     = 0.05;
double isch  = ISCH * 0.5 * (tanh((t - ISCH_T0) / w) - tanh((t - ISCH_T0 - ISCH_DUR) / w));
double sep_on= 0.5 * (1.0 + tanh((t - SEPS_T0) / w));
double seps  = SEPS * sep_on * exp(-KSEPS * fmax(0.0, t - SEPS_T0));
double crrt  = CRRT * 0.5 * (1.0 + tanh((t - CRRT_T0) / w));

// ---- drug concentrations --------------------------------------------------
double C_FUR = FUR_CEN / V1_FUR;              // mg/L
double C_NE  = NE_CEN  / V_NE;                // ug/L
double C_NAC = NAC_CEN / V_NAC;               // mg/L
double C_CIS = CIS_CEN / V1_CIS;              // mg/L
double C_KID = CIS_KID / V_KID;               // mg/L kidney tissue

// ---- haemodynamics --------------------------------------------------------
double E_NE  = EMAX_NE * C_NE / (EC50_NE + C_NE);
double MAP   = MAP0 * (1.0 - 0.35 * seps - HYPOV) * (1.0 + E_NE);
double auto_reg = MAP / MAP_AUT;
if(auto_reg > 1.0) auto_reg = 1.0;
if(auto_reg < 0.0) auto_reg = 0.0;
double RBF   = auto_reg * (1.0 - isch);       // relative renal blood flow
double DO2   = RBF * (1.0 - SHUNT * seps);    // effective O2 delivery

// ---- GFR ------------------------------------------------------------------
double damaged = INJ + DEAD;
double neph    = TUB + FR_INJ * INJ;
double gfr_rel = RBF * neph * (1.0 - K_TGF * damaged);
if(gfr_rel < 0.0) gfr_rel = 0.0;
double GFR     = GFR0 * gfr_rel;              // mL/min/1.73m2

// ---- energy and redox -----------------------------------------------------
double xo_flux = KHXO * HX * RBF;             // reperfusion burst
double E_NAC   = EMAX_NAC * C_NAC / (EC50_NAC + C_NAC);
// All inflammatory and oxidative drivers enter as saturating (0-1) functions of
// the excess over baseline, so that septic cytokine levels cannot drive the
// injury terms to arbitrarily large values.
double ros_ex  = ROS - 1.0; if(ros_ex < 0.0) ros_ex = 0.0;
double tnf_x   = TNF - TNF_B; if(tnf_x < 0.0) tnf_x = 0.0;
double il6_x   = IL6 - IL6_B; if(il6_x < 0.0) il6_x = 0.0;
double FX_ROS   = ros_ex / (ros_ex + EC50_ROSX);
double FX_TNF   = tnf_x  / (tnf_x  + EC50_TNF);
double FX_IL6   = il6_x  / (il6_x  + EC50_IL6);
double FX_CIS   = CISEFF;   // slow transduction of platinum exposure (below)

dxdt_ATP = KATP * (DO2 - ATP);
dxdt_HX  = KHXP * (1.0 - ATP) - xo_flux;
// ROS removal has a GSH-independent arm (SOD, catalase, peroxiredoxin), so the
// redox system stays bounded when glutathione is consumed.
dxdt_ROS = (KROS0 + KROSG) * (1.0 + AROS_HX * xo_flux + AROS_INF * FX_TNF + AROS_CIS * FX_CIS)
           - (KROS0 + KROSG * GSH) * ROS;
// GSH is restored by synthesis and GSSG recycling; NAC supplies cysteine.
dxdt_GSH = KGSYN * (1.0 - GSH) * (1.0 + E_NAC) - KGOX * ros_ex * GSH;

// ---- composite tubular stress --------------------------------------------
double atp_def = 1.0 - ATP; if(atp_def < 0.0) atp_def = 0.0;
double stress  = W_ATP * atp_def + W_ROS * FX_ROS + W_INF * FX_TNF + W_CIS * FX_CIS;
// Two injury arms: rapid necrosis when ATP collapses (minutes to an hour), and
// slower oxidative / inflammatory / toxic injury (hours to days).
double hz_a    = KINJ_A * pow(atp_def, HILL_A) / (pow(EC50_A, HILL_A) + pow(atp_def, HILL_A));
double sub     = W_ROS * FX_ROS + W_INF * FX_TNF + W_CIS * FX_CIS;
double hz_s    = KINJ_S * pow(sub, HILL_S) / (pow(EC50_S, HILL_S) + pow(sub, HILL_S));
double hz      = hz_a + hz_s;
double death   = KDEATH * pow(stress, HILL_D) / (pow(EC50_D, HILL_D) + pow(stress, HILL_D));
double redif   = KREDIF * REPAIR;
// Lost tubular mass regenerates only where it has not been replaced by scar,
// so persistent fibrosis fixes a permanent nephron deficit (AKI-to-CKD).
double recoverable = DEAD - FIB; if(recoverable < 0.0) recoverable = 0.0;
double regen   = KREGEN * REPAIR * TUB;

// three-pool tubular mass: TUB + INJ + DEAD is conserved at 1
dxdt_TUB  =  -hz * TUB + redif * INJ + regen * recoverable;
dxdt_INJ  =   hz * TUB - redif * INJ - death * INJ;
dxdt_DEAD =  death * INJ - regen * recoverable;

// ---- inflammation ---------------------------------------------------------
// DAMPs are released when cells die, so the inflammatory drive resolves with
// the injury itself instead of tracking the standing damaged mass for ever.
double damp = 100.0 * death * INJ;
dxdt_TNF = KTNF_D * TNF_B * (1.0 + A_TNF_S * seps + A_TNF_D * damp + A_TNF_C * damaged)
           - KTNF_D * TNF;
dxdt_IL6 = KIL6_D * IL6_B * (1.0 + A_IL6_S * seps + A_IL6_T * FX_TNF
             + A_IL6_D * damaged + A_IL6_P * damp)
           - KIL6_D * IL6 - crrt * CRRT_IL6 * IL6 / 12.0;

// ---- biomarkers -----------------------------------------------------------
dxdt_NGAL = KNG_EL * NGAL_B + A_NG_INJ * INJ * (1.0 + A_NG_INF * FX_TNF)
            - KNG_EL * (0.55 + 0.45 * gfr_rel) * NGAL;
dxdt_KIM1 = KKIM_EL * KIM1_B + A_KIM * damaged - KKIM_EL * KIM1;

// ---- creatinine and cystatin C -------------------------------------------
double VD_CR  = FVD_CR * WT;
double CL_CRRT= crrt * CRRT_EFF * WT / 1000.0;          // L/h
double CL_CR  = 0.06 * GFR + CL_CRRT;                   // L/h
dxdt_CRE  = (SCR_B * 10.0 * 0.06 * GFR0) / VD_CR - CL_CR * CRE / VD_CR;
dxdt_CYSC = KCYS_EL * CYSC_B * (1.0 + 0.35 * FX_TNF)
            - KCYS_EL * (gfr_rel + CL_CRRT / (0.06 * GFR0)) * CYSC;

// ---- urine output ---------------------------------------------------------
// luminal furosemide index: plasma concentration x secretory capacity,
// both OAT-mediated secretion and filtration fall with renal function
double lum_fur = C_FUR * OAT_CAP * (TUB + 0.3 * INJ) * (0.4 + 0.6 * gfr_rel);
double E_FUR   = FE_FUR * lum_fur / (EC50_FUR + lum_fur);
double fe      = FE_H2O + FE_TUB * damaged + E_FUR;
double filt_Lh = GFR * 60.0 / 1000.0;                   // L/h filtered
dxdt_UO = filt_Lh * fe;

// ---- repair, TGF-beta, fibrosis ------------------------------------------
dxdt_REPAIR = KREP_P * (1.0 - REPAIR) - KREP_I * FX_IL6 * REPAIR - KREP_F * FIB * REPAIR;
dxdt_TGFB   = KTGF_D * (1.0 + A_TGF_D * damaged + A_TGF_I * FX_IL6) - KTGF_D * TGFB;
double tgf_ex = TGFB - 1.0; if(tgf_ex < 0.0) tgf_ex = 0.0;
dxdt_MYO    = (KMYO_A + KMYO_T * tgf_ex) * (1.0 - MYO) - KMYO_D * MYO;
double myo_ex = MYO - KMYO_A / (KMYO_A + KMYO_D); if(myo_ex < 0.0) myo_ex = 0.0;
dxdt_FIB    = KFIB * myo_ex * (1.0 - FIB) - KFIB_R * FIB;

// ---- drug PK --------------------------------------------------------------
double clr_fur = CLR_FUR * (0.3 + 0.7 * gfr_rel) * OAT_CAP;
dxdt_FUR_GUT = -KA_FUR * FUR_GUT;
dxdt_FUR_CEN = F_FUR * KA_FUR * FUR_GUT
               - (CLNR_FUR + clr_fur) / V1_FUR * FUR_CEN
               - Q_FUR / V1_FUR * FUR_CEN + Q_FUR / V2_FUR * FUR_PER;
dxdt_FUR_PER = Q_FUR / V1_FUR * FUR_CEN - Q_FUR / V2_FUR * FUR_PER;

dxdt_NE_CEN  = -CL_NE / V_NE * NE_CEN;
dxdt_NAC_CEN = -CL_NAC / V_NAC * NAC_CEN;

dxdt_CIS_CEN = -(CL_CIS / V1_CIS) * CIS_CEN
               - Q_CIS / V1_CIS * CIS_CEN + Q_CIS / V2_CIS * CIS_PER
               - KUP_CIS * C_CIS + KOUT_CIS * CIS_KID;
dxdt_CIS_PER = Q_CIS / V1_CIS * CIS_CEN - Q_CIS / V2_CIS * CIS_PER;
dxdt_CIS_KID = KUP_CIS * C_CIS - KOUT_CIS * CIS_KID;
// Cisplatin nephrotoxicity is delayed: DNA adducts and p53-driven apoptosis
// take days to translate kidney platinum into functional injury.
dxdt_CISEFF  = KCE_CIS * (C_KID / (C_KID + EC50_CIS) - CISEFF);

$TABLE
double SCR     = CRE / 10.0;                       // mg/dL
double SCR_FC  = SCR / SCR_B;
double eGFR    = GFR;
double GFR_PCT = 100.0 * gfr_rel;
double UO_RATE = filt_Lh * fe * 1000.0 / WT;       // mL/kg/h
double FENA    = 100.0 * fe;                       // fractional excretion proxy (%)
double DAMAGE  = 100.0 * damaged;                  // % tubular mass injured or lost
double VIABLE  = 100.0 * TUB;
double MAP_OUT = MAP;
double RBF_OUT = 100.0 * RBF;
double CFUR    = C_FUR;
double CNE     = C_NE;
double CNAC    = C_NAC;
double CCIS    = C_CIS;
double CKID    = C_KID;
double STRESS  = stress;

int STAGE = 0;
if(SCR_FC >= 1.5) STAGE = 1;
if(SCR_FC >= 2.0) STAGE = 2;
if(SCR_FC >= 3.0 || SCR >= 4.0) STAGE = 3;

$CAPTURE SCR SCR_FC eGFR GFR_PCT UO_RATE FENA DAMAGE VIABLE STAGE
MAP_OUT RBF_OUT CFUR CNE CNAC CCIS CKID STRESS
'

aki_mod <- mcode_cache("AKI_QSP_v2", aki_code)

## =====================================================================
## Helpers
## =====================================================================

## Noradrenaline infusion in ug/kg/min for `dur` hours, starting at `start`
ne_inf <- function(rate_ugkgmin, dur, start = 0, wt = 70) {
  r <- rate_ugkgmin * wt * 60          # ug/h
  ev(time = start, amt = r * dur, rate = r, cmt = "NE_CEN")
}

## Furosemide: IV bolus (cmt FUR_CEN) or oral (cmt FUR_GUT)
fur_ev <- function(dose = 40, ii = 12, addl = 13, start = 2, route = c("iv", "po")) {
  route <- match.arg(route)
  ev(time = start, amt = dose, ii = ii, addl = addl,
     cmt = if (route == "iv") "FUR_CEN" else "FUR_GUT")
}

## NAC: 150 mg/kg over 1 h, then 50 mg/kg over 4 h, then 100 mg/kg over 16 h
nac_ev <- function(start = 0, wt = 70) {
  ev(time = start,      amt = 150 * wt, rate = 150 * wt / 1,  cmt = "NAC_CEN") +
  ev(time = start + 1,  amt =  50 * wt, rate =  50 * wt / 4,  cmt = "NAC_CEN") +
  ev(time = start + 5,  amt = 100 * wt, rate = 100 * wt / 16, cmt = "NAC_CEN")
}

## Cisplatin 75 mg/m2 (BSA 1.73) over 1 h
cis_ev <- function(dose_m2 = 75, bsa = 1.73, start = 0, inf_h = 1) {
  amt <- dose_m2 * bsa
  ev(time = start, amt = amt, rate = amt / inf_h, cmt = "CIS_CEN")
}

aki_sim <- function(mod = aki_mod, events = NULL, end = 24 * 14, delta = 0.5, ...) {
  p <- list(...)
  m <- if (length(p)) do.call(mrgsolve::param, c(list(mod), p)) else mod
  out <- if (is.null(events)) {
    mrgsolve::mrgsim(m, end = end, delta = delta, maxsteps = 1e5)
  } else {
    mrgsolve::mrgsim(m, events = events, end = end, delta = delta, maxsteps = 1e5)
  }
  as_tibble(out)
}

## 6-hourly urine output in mL/kg/h (KDIGO urine criterion)
uo_window <- function(d, wt = 70, win = 6) {
  d %>%
    mutate(block = floor(time / win)) %>%
    group_by(block) %>%
    summarise(span = max(time) - min(time), time = max(time),
              uo = (max(UO) - min(UO)) * 1000 / wt / win, .groups = "drop") %>%
    # drop an incomplete trailing window, which would read as spurious oliguria
    dplyr::filter(span >= 0.7 * win) %>%
    select(-span)
}

## KDIGO stage from the creatinine and urine criteria
kdigo_stage <- function(d, wt = 70) {
  scr_stage <- max(d$STAGE)
  uo <- uo_window(d, wt)
  uo_stage <- if (any(uo$uo < 0.3)) 3 else if (any(uo$uo < 0.5)) 1 else 0
  max(scr_stage, uo_stage)
}

## =====================================================================
## Scenarios
## =====================================================================

aki_scenarios <- function() {
  s <- list()

  ## 0. No insult — steady-state control
  s[["Control (no insult)"]] <-
    aki_sim(end = 24 * 90, delta = 6)

  ## 1. Moderate IRI (cardiac surgery, 35 min of warm ischaemia)
  s[["IRI moderate (cardiac surgery)"]] <-
    aki_sim(ISCH = 0.85, ISCH_T0 = 1, ISCH_DUR = 0.58, end = 24 * 14)

  ## 2. Severe IRI (prolonged ischaemia + shock)
  s[["IRI severe"]] <-
    aki_sim(ISCH = 0.95, ISCH_T0 = 1, ISCH_DUR = 1.5, HYPOV = 0.12, end = 24 * 90, delta = 1)

  ## 3. Moderate IRI + furosemide 40 mg IV q12h
  s[["IRI + furosemide 40 mg q12h"]] <-
    aki_sim(events = fur_ev(40, 12, 13, start = 4, route = "iv"),
            ISCH = 0.85, ISCH_T0 = 1, ISCH_DUR = 0.58, end = 24 * 14)

  ## 4. Moderate IRI + NAC (full IV protocol, started before the insult)
  s[["IRI + NAC"]] <-
    aki_sim(events = nac_ev(start = 0),
            ISCH = 0.85, ISCH_T0 = 1, ISCH_DUR = 0.58, end = 24 * 14)

  ## 5a. Sepsis-associated AKI, moderate sepsis
  s[["SA-AKI moderate"]] <-
    aki_sim(SEPS = 0.6, SEPS_T0 = 1, end = 24 * 14)

  ## 5b. Septic shock, no vasopressor
  s[["Septic shock (no vasopressor)"]] <-
    aki_sim(SEPS = 0.8, SEPS_T0 = 1, end = 24 * 14)

  ## 6. SA-AKI + noradrenaline 0.2 ug/kg/min for 48 h
  s[["Septic shock + noradrenaline"]] <-
    aki_sim(events = ne_inf(0.2, dur = 48, start = 1),
            SEPS = 0.8, SEPS_T0 = 1, end = 24 * 14)

  ## 7. SA-AKI + noradrenaline + CRRT from 24 h
  s[["Septic shock + NE + CRRT"]] <-
    aki_sim(events = ne_inf(0.2, dur = 48, start = 1),
            SEPS = 0.8, SEPS_T0 = 1, CRRT = 1, CRRT_T0 = 24, end = 24 * 14)

  ## 8. Nephrotoxic AKI: cisplatin 75 mg/m2, one cycle
  s[["Cisplatin 75 mg/m2"]] <-
    aki_sim(events = cis_ev(75), end = 24 * 21)

  ## 9. Cisplatin, three cycles q3w
  s[["Cisplatin x3 cycles"]] <-
    aki_sim(events = cis_ev(75) + cis_ev(75, start = 504) + cis_ev(75, start = 1008),
            end = 24 * 63, delta = 1)

  ## 10. Severe IRI followed out to 90 days (AKI-to-CKD)
  s[["Severe IRI, 90-day follow-up"]] <-
    aki_sim(ISCH = 0.98, ISCH_T0 = 1, ISCH_DUR = 3.0, HYPOV = 0.20,
            end = 24 * 90, delta = 2)

  bind_rows(lapply(names(s), function(n) mutate(s[[n]], Scenario = n)))
}

## =====================================================================
## Calibration against published data
## =====================================================================

aki_validate <- function(write_csv = TRUE) {
  tg <- function(target, observed, model, source) {
    tibble(Target = target, Observed = observed, Model = model, Source = source)
  }
  r <- list()

  ## --- baseline steady state ---------------------------------------------
  base <- aki_sim(end = 24 * 180, delta = 24)
  drift <- max(abs(base$SCR - base$SCR[1])) +
           max(abs(base$VIABLE - base$VIABLE[1])) / 100 +
           max(abs(base$eGFR - base$eGFR[1])) / 100
  r[[length(r) + 1]] <- tg("Baseline drift over 180 d (sCr + viability + GFR)",
                           "0 (true steady state)", sprintf("%.2e", drift),
                           "model self-consistency")
  mb <- aki_sim(ISCH = 0.95, ISCH_T0 = 1, ISCH_DUR = 1.5, end = 24 * 30, delta = 1)
  r[[length(r) + 1]] <- tg("Tubular mass balance TUB+INJ+DEAD during severe AKI",
                           "1 (conserved)",
                           sprintf("%.12f-%.12f", min(mb$TUB + mb$INJ + mb$DEAD),
                                   max(mb$TUB + mb$INJ + mb$DEAD)), "model self-consistency")
  r[[length(r) + 1]] <- tg("Severe AKI: urine output at the nadir (mL/kg/h)",
                           "<0.5 (KDIGO urine criterion)",
                           sprintf("%.2f", min(uo_window(mb)$uo)), "KDIGO 2012")
  r[[length(r) + 1]] <- tg("Baseline sCr (mg/dL)", "0.9", sprintf("%.2f", base$SCR[1]), "set point")
  r[[length(r) + 1]] <- tg("Baseline urine output (mL/kg/h)", "0.8-1.5",
                           sprintf("%.2f", mean(base$UO_RATE)), "normal physiology")
  r[[length(r) + 1]] <- tg("Baseline cystatin C (mg/L)", "0.6-1.0",
                           sprintf("%.2f", base$CYSC[1]), "Koyner 2008")

  ## --- IRI, cardiac-surgery-like ------------------------------------------
  iri <- aki_sim(ISCH = 0.85, ISCH_T0 = 1, ISCH_DUR = 0.58, end = 24 * 14, delta = 0.25)
  pk_scr <- max(iri$SCR); t_pk <- iri$time[which.max(iri$SCR)]
  back <- iri$time[iri$time > t_pk & iri$SCR < 1.1 * iri$SCR[1]]
  r[[length(r) + 1]] <- tg("Cardiac-surgery AKI: peak sCr fold-rise",
                           "1.5-1.9x (KDIGO stage 1)", sprintf("%.2fx", pk_scr / iri$SCR[1]),
                           "KDIGO 2012; Meersch 2017")
  r[[length(r) + 1]] <- tg("Cardiac-surgery AKI: time to peak sCr (h)", "36-72",
                           sprintf("%.0f", t_pk), "Meersch 2017")
  r[[length(r) + 1]] <- tg("Cardiac-surgery AKI: sCr back within 10 % of baseline (d)",
                           "5-7", if (length(back)) sprintf("%.1f", back[1] / 24) else ">14",
                           "KDIGO 2012 (stage 1 recovery)")
  t_ngal <- iri$time[which.max(iri$NGAL)]
  r[[length(r) + 1]] <- tg("NGAL: time to peak after the insult (h)", "2-6",
                           sprintf("%.1f", t_ngal - 1), "Mishra 2003; Haase 2009")
  r[[length(r) + 1]] <- tg("NGAL: peak fold-rise over baseline", "10-25x",
                           sprintf("%.1fx", max(iri$NGAL) / iri$NGAL[1]), "Mishra 2003")
  t_kim <- iri$time[which.max(iri$KIM1)]
  r[[length(r) + 1]] <- tg("KIM-1: time to peak (h)", "24-48",
                           sprintf("%.0f", t_kim - 1), "Han 2002; Vaidya 2010")
  r[[length(r) + 1]] <- tg("NGAL peaks before sCr", "yes",
                           if (t_ngal < t_pk) "yes" else "no", "Mishra 2003")

  ## --- furosemide ---------------------------------------------------------
  fpk <- aki_sim(events = ev(amt = 40, cmt = "FUR_CEN"), end = 12, delta = 0.05)
  cmax <- max(fpk$CFUR)
  tail <- fpk %>% dplyr::filter(time >= 2, time <= 8)
  thalf <- log(2) / -coef(lm(log(tail$CFUR) ~ tail$time))[2]
  r[[length(r) + 1]] <- tg("Furosemide 40 mg IV: C0 (mg/L)", "3-6", sprintf("%.1f", cmax),
                           "Ponto 1990 (Vc ~0.1-0.2 L/kg)")
  r[[length(r) + 1]] <- tg("Furosemide: terminal half-life (h)", "1-2",
                           sprintf("%.1f", thalf), "Ponto 1990")
  fuo <- aki_sim(events = ev(amt = 40, cmt = "FUR_CEN"), end = 24, delta = 0.25)
  base24 <- aki_sim(end = 24, delta = 0.25)
  r[[length(r) + 1]] <- tg("Furosemide 40 mg IV: urine in the first 4 h (mL)",
                           "1000-2000",
                           sprintf("%.0f", (approx(fuo$time, fuo$UO, 4)$y) * 1000),
                           "Brater 1998")
  iri_f <- aki_sim(events = fur_ev(40, 12, 13, start = 4, route = "iv"),
                   ISCH = 0.85, ISCH_T0 = 1, ISCH_DUR = 0.58, end = 24 * 14, delta = 0.25)
  r[[length(r) + 1]] <- tg("Furosemide in established AKI: change in peak sCr",
                           "none (no renal benefit)",
                           sprintf("%+.1f %%", 100 * (max(iri_f$SCR) / max(iri$SCR) - 1)),
                           "Cantarovich 2004; Ho 2010; Bagshaw 2007")
  r[[length(r) + 1]] <- tg("Furosemide in AKI: urine output vs no furosemide (day 1-7)",
                           "increased (2-3x)",
                           sprintf("%.1fx", (max(iri_f$UO) - iri_f$UO[1]) / (max(iri$UO) - iri$UO[1])),
                           "Ho 2010; Cantarovich 2004")

  ## --- NAC ----------------------------------------------------------------
  nac <- aki_sim(events = nac_ev(), end = 48, delta = 0.25)
  r[[length(r) + 1]] <- tg("NAC 150 mg/kg over 1 h: peak plasma (mg/L)", "300-700",
                           sprintf("%.0f", max(nac$CNAC)), "Prescott 1989")
  iri_n <- aki_sim(events = nac_ev(start = 0), ISCH = 0.85, ISCH_T0 = 1,
                   ISCH_DUR = 0.58, end = 24 * 14, delta = 0.25)
  r[[length(r) + 1]] <- tg("NAC prophylaxis: change in peak sCr",
                           "no clinically relevant benefit",
                           sprintf("%+.1f %%", 100 * (max(iri_n$SCR) / max(iri$SCR) - 1)),
                           "ACT 2011; PRESERVE 2018")

  ## --- sepsis-associated AKI ----------------------------------------------
  sep  <- aki_sim(SEPS = 0.8, SEPS_T0 = 1, end = 24 * 14, delta = 0.25)
  sepn <- aki_sim(events = ne_inf(0.2, 48, 1), SEPS = 0.8, SEPS_T0 = 1,
                  end = 24 * 14, delta = 0.25)
  r[[length(r) + 1]] <- tg("SA-AKI: nadir MAP without vasopressor (mmHg)", "55-65",
                           sprintf("%.0f", min(sep$MAP_OUT)), "SEPSISPAM 2014")
  r[[length(r) + 1]] <- tg("SA-AKI: MAP on noradrenaline 0.2 ug/kg/min (mmHg)", "65-75",
                           sprintf("%.0f", min(sepn$MAP_OUT[sepn$time > 2 & sepn$time < 48])),
                           "SEPSISPAM 2014")
  r[[length(r) + 1]] <- tg("SA-AKI: renal blood flow at the AKI nadir (% of normal)",
                           "preserved or raised, not ischaemic",
                           sprintf("%.0f %%", min(sep$RBF_OUT)), "Langenberg 2005; Prowle 2011")
  r[[length(r) + 1]] <- tg("SA-AKI: peak IL-6 (pg/mL)", "100-1000 in septic shock",
                           sprintf("%.0f", max(sep$IL6)), "Gomez 2014")
  sep06 <- aki_sim(SEPS = 0.6, SEPS_T0 = 1, end = 24 * 14, delta = 0.5)
  r[[length(r) + 1]] <- tg("SA-AKI (moderate sepsis): peak sCr fold-rise", "2-3x (KDIGO 2-3)",
                           sprintf("%.2fx", max(sep06$SCR) / sep06$SCR[1]), "Poston 2019")
  r[[length(r) + 1]] <- tg("Septic shock, no vasopressor: peak sCr fold-rise",
                           "3x or more (KDIGO 3, often RRT)",
                           sprintf("%.2fx", max(sep$SCR) / sep$SCR[1]), "Poston 2019; Bagshaw 2007")
  r[[length(r) + 1]] <- tg("Noradrenaline: reduction in peak sCr vs no vasopressor",
                           "improves renal function",
                           sprintf("%+.1f %%", 100 * (max(sepn$SCR) / max(sep$SCR) - 1)),
                           "SEPSISPAM 2014; Asfar 2014")

  ## --- CRRT ----------------------------------------------------------------
  crrt <- aki_sim(events = ne_inf(0.2, 48, 1), SEPS = 0.8, SEPS_T0 = 1,
                  CRRT = 1, CRRT_T0 = 24, end = 24 * 14, delta = 0.25)
  r[[length(r) + 1]] <- tg("CRRT 25 mL/kg/h: sCr 24 h after starting, vs no CRRT",
                           "falls by roughly half",
                           sprintf("%.0f %%", 100 * approx(crrt$time, crrt$SCR, 48)$y /
                                     approx(sepn$time, sepn$SCR, 48)$y),
                           "RENAL 2009; ATN 2008")
  crrt_hi <- aki_sim(events = ne_inf(0.2, 48, 1), SEPS = 0.8, SEPS_T0 = 1,
                     CRRT = 1, CRRT_T0 = 24, CRRT_EFF = 40, end = 24 * 14, delta = 1)
  r[[length(r) + 1]] <- tg("CRRT 40 vs 25 mL/kg/h: tubular damage at day 14",
                           "no benefit from higher intensity",
                           sprintf("%.1f vs %.1f %% damaged",
                                   tail(crrt_hi$DAMAGE, 1), tail(crrt$DAMAGE, 1)),
                           "RENAL 2009; ATN 2008")

  ## --- cisplatin ------------------------------------------------------------
  cis <- aki_sim(events = cis_ev(75), end = 24 * 21, delta = 0.5)
  r[[length(r) + 1]] <- tg("Cisplatin: free platinum half-life (h)", "0.5-1 (initial)",
                           sprintf("%.1f", log(2) / (coef(lm(log(CCIS) ~ time,
                                   data = dplyr::filter(cis, time > 1, time < 3)))[2] * -1)),
                           "Urien 2004; Johnsson 1996")
  r[[length(r) + 1]] <- tg("Cisplatin: peak sCr (day after the dose)", "7-10",
                           sprintf("%.1f", cis$time[which.max(cis$SCR)] / 24),
                           "Pabla 2008; Latcha 2016")
  r[[length(r) + 1]] <- tg("Cisplatin 75 mg/m2, one cycle: peak sCr fold-rise",
                           "1.2-1.5x (20-30 % develop AKI)",
                           sprintf("%.2fx", max(cis$SCR) / cis$SCR[1]), "Latcha 2016")
  cis3 <- aki_sim(events = cis_ev(75) + cis_ev(75, start = 504) + cis_ev(75, start = 1008),
                  end = 24 * 63, delta = 1)
  r[[length(r) + 1]] <- tg("Cisplatin x3 cycles: fall in GFR at 9 weeks",
                           "10-30 % cumulative",
                           sprintf("%.0f %%", 100 - tail(cis3$GFR_PCT, 1)), "Latcha 2016")

  ## --- AKI to CKD -----------------------------------------------------------
  sev <- aki_sim(ISCH = 0.98, ISCH_T0 = 1, ISCH_DUR = 3.0, HYPOV = 0.20,
                 end = 24 * 90, delta = 2)
  r[[length(r) + 1]] <- tg("Severe AKI: peak KDIGO stage", "3",
                           sprintf("%d", kdigo_stage(sev)), "KDIGO 2012")
  r[[length(r) + 1]] <- tg("Severe AKI: eGFR at 90 days (mL/min/1.73m2)",
                           "often <60 after severe AKI",
                           sprintf("%.0f", tail(sev$eGFR, 1)), "Coca 2009; Chawla 2014")
  r[[length(r) + 1]] <- tg("Severe AKI: interstitial fibrosis at 90 days",
                           "present (AKI-to-CKD)",
                           sprintf("%.1f %%", 100 * tail(sev$FIB, 1)), "Venkatachalam 2015")
  mod_long <- aki_sim(ISCH = 0.85, ISCH_T0 = 1, ISCH_DUR = 0.58, end = 24 * 90, delta = 2)
  r[[length(r) + 1]] <- tg("Moderate AKI: eGFR at 90 days (mL/min/1.73m2)",
                           "returns to near baseline",
                           sprintf("%.0f", tail(mod_long$eGFR, 1)), "Coca 2009")

  out <- bind_rows(r)
  if (write_csv) write.csv(out, "aki_calibration.csv", row.names = FALSE)
  out
}

## =====================================================================
## Run from the command line: Rscript aki_mrgsolve_model.R
## =====================================================================

if (sys.nframe() == 0) {
  cat("=== AKI QSP model v2 ===\n")
  cat("Compartments:", length(mrgsolve::init(aki_mod)), "\n\n")

  sc <- aki_scenarios()
  summ <- sc %>%
    group_by(Scenario) %>%
    summarise(
      peak_sCr   = round(max(SCR), 2),
      peak_stage = max(STAGE),
      nadir_eGFR = round(min(eGFR), 1),
      peak_NGAL  = round(max(NGAL), 0),
      peak_IL6   = round(max(IL6), 0),
      min_viable = round(min(VIABLE), 1),
      urine_d1   = round(1000 * approx(time, UO, 24)$y / 70 / 24, 2),
      final_eGFR = round(dplyr::last(eGFR), 1),
      fibrosis   = round(100 * dplyr::last(FIB), 2),
      .groups = "drop"
    )
  cat("--- Scenario summary ---\n")
  print(as.data.frame(summ))

  cat("\n--- Calibration ---\n")
  print(as.data.frame(aki_validate()))
  cat("\nWritten: aki_calibration.csv\n")
}
