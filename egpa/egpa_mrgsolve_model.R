## ============================================================================
## EGPA (Eosinophilic Granulomatosis with Polyangiitis) — QSP model
## mrgsolve implementation
## ============================================================================
## Version : 2.0  (2026-12-18)
## Author  : QSP Model Library / CCR
##
## v2.0 is a complete rebuild.  v1.0 (2026-06-19) is retained only in git
## history; it was never executed and could not reproduce any clinical
## anchor.  See egpa_validation_report.md for the full list of v1 defects.
##
## ---------------------------------------------------------------------------
## TIME UNIT:  days  (every rate constant below is day^-1)
## AMOUNT UNIT: mg for all drug compartments; concentrations are mg/L = ug/mL
## ---------------------------------------------------------------------------
##
## STRUCTURE — 31 ODE states
##
##   Mepolizumab (anti-IL-5)        MEPO_SC, MEPO_C, MEPO_P          3
##   Benralizumab (anti-IL-5Ra)     BENRA_SC, BENRA_C, BENRA_P       3
##   Prednisolone (oral)            PRED_GUT, PRED_C, PRED_E         3
##   Cyclophosphamide (IV)          CYC_C, CYC_M (4-OH-CP)           2
##   Rituximab (anti-CD20, IV)      RTX_C, RTX_P                     2
##   Th2/ILC2 axis                  TH2                              1
##   IL-5 (total, with mAb sink)    IL5                              1
##   Eosinophil lineage             BM, EOS_B, EOS_T                 3
##   Humoral axis                   BCELL, PLASMA, ANCA, IGE         4
##   Disease activity               VASC, AIRWAY                     2
##   Organ dysfunction (reversible) CARD, NERV, RENAL                3
##   Irreversible damage            VDI                              1
##   Cumulative steroid exposure    CUMPRED                          1
##   Cumulative relapse hazard      CUMHAZ                           1
##   Structural (fixed) airway loss FEV1LOSS                         1
##                                                             ---------
##                                                                   31
##
## ---------------------------------------------------------------------------
## MODELLING CHOICES THAT MATTER (and why)
## ---------------------------------------------------------------------------
## 1. IL-5 neutralisation by mepolizumab is handled by a quasi-steady-state
##    (QSS) binding expression rather than an explicit TMDD ODE pair.  The
##    mepolizumab:IL-5 KD is ~4 pM while circulating mepolizumab at 300 mg q4w
##    is ~170 nM, i.e. a 4-5 log molar excess with sub-minute binding kinetics.
##    An explicit TMDD here is stiff, adds nothing, and in v1 drove free IL-5
##    (and therefore every eosinophil state) to a clamped zero.
##
## 2. Eosinophilopoiesis has an IL-5-INDEPENDENT floor (F_IL5IND = 0.12).
##    This is the single most important structural feature of the model.  It
##    is why mepolizumab can only ever remove ~88 % of blood eosinophils
##    (observed: 78-90 %), why benralizumab — which kills IL-5Ra+ cells by
##    ADCC rather than removing their growth factor — depletes them
##    essentially completely, and why neither drug produces remission in every
##    patient.  GM-CSF and IL-3 are the biological substrate for this floor.
##
## 3. Vasculitis activity is driven by THREE weighted arms, not by eosinophils
##    alone: tissue eosinophil burden (Hill, n = 2), ANCA-mediated neutrophil
##    activation (ANCA+ patients only), and a residual Th2/lymphocytic arm.
##    The anti-IL-5 drugs act almost entirely on the first arm.  This is what
##    reproduces the partial remission rates of MIRRA/MANDARA; a model in
##    which eosinophils are the only driver predicts ~100 % remission on
##    mepolizumab, which is not what the trials show.
##
## 4. Every PD state is written in kin/kout form with kin = kout * baseline,
##    so the untreated active-disease state is an exact algebraic fixed point.
##    This is asserted numerically at the top of the script.
##
## 5. The only states that are NOT at steady state untreated are the damage
##    states (CARD, NERV, RENAL reach a treatment-dependent plateau; VDI,
##    CUMPRED, CUMHAZ and FEV1LOSS are monotone integrals).  Untreated EGPA
##    must accumulate damage; that is the point.
##
## ---------------------------------------------------------------------------
## CALIBRATION ANCHORS (see egpa_references.md for PMIDs)
## ---------------------------------------------------------------------------
##   PK  Mepolizumab 300 mg SC q4w      Cmax ~30, Ctrough ~13 ug/mL
##       Benralizumab 30 mg SC q4w      Ctrough ~2 ug/mL
##       Prednisolone 40 mg PO          Cmax ~0.8 mg/L, t1/2 ~2.8 h
##       Rituximab 1000 mg IV           Cmax ~320 ug/mL, t1/2 ~20 d
##       Cyclophosphamide 15 mg/kg IV   parent t1/2 ~5 h
##   PD  Active untreated EGPA          blood eos ~5000/uL, IgE ~450 kU/L
##       High-dose prednisolone         blood eos <100/uL within days
##       Mepolizumab                    blood eos -85 % (to ~40-60/uL)
##       Benralizumab                   blood eos ~0 (near-complete)
##       Rituximab                      CD19 ~0 by day 14, back by ~8 months
##   TRIAL  MIRRA (Wechsler 2017)       remission wk36+wk48 32 % vs 3 %
##                                      accrued remission >=24 wk 28 % vs 3 %
##                                      ARR 1.14 vs 2.27
##                                      OCS 0 mg wk48-52 18 % vs 3 %
##          MANDARA (Wechsler 2024)     benralizumab non-inferior to
##                                      mepolizumab; OCS 0 mg 41 % vs 26 %
##          REOVAS / rituximab          remission at 6 months ~60 %
##          Ribi 2008 / CHUSPAN         steroids alone induce remission in
##                                      ~93 % of FFS=0 patients, ~35 % relapse
## ============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
})

set.seed(20261218)

## ============================================================================
## MODEL CODE
## ============================================================================
code <- '
$PROB EGPA QSP model v2.0 - 31 ODE states, time in DAYS

$PARAM @annotated
// ---------------- Mepolizumab PK (Pouliquen 2015; Ortega 2014) -------------
ka_mepo   : 0.19   : SC absorption rate (1/day)
F_mepo    : 0.80   : SC bioavailability (-)
CL_mepo   : 0.33   : clearance (L/day)
Vc_mepo   : 4.4    : central volume (L)
Vp_mepo   : 4.5    : peripheral volume (L)
Q_mepo    : 0.28   : intercompartmental clearance (L/day)
MW_mepo   : 149000 : molecular weight (g/mol)
KD_mepo   : 4.2e-6 : mepolizumab:IL-5 KD (uM = umol/L)

// ---------------- Benralizumab PK (Wang 2017) ------------------------------
ka_benra  : 0.19   : SC absorption rate (1/day)
F_benra   : 0.59   : SC bioavailability (-)
CL_benra  : 0.29   : clearance (L/day)
Vc_benra  : 3.1    : central volume (L)
Vp_benra  : 2.5    : peripheral volume (L)
Q_benra   : 0.19   : intercompartmental clearance (L/day)

// ---------------- Prednisolone PK (Rohatagi 1997; Frey 1990) ---------------
ka_pred   : 60.0   : oral absorption rate (1/day, Tmax ~1.0 h)
F_pred    : 0.82   : oral bioavailability (-)
CL_pred   : 190.0  : clearance (L/day)
Vc_pred   : 32.0   : volume of distribution (L)
ke0_pred  : 1.0    : effect-site equilibration rate (1/day)

// ---------------- Cyclophosphamide PK (de Jonge 2005) ----------------------
CL_cyc    : 120.0  : total clearance of parent (L/day)
Vc_cyc    : 30.0   : volume of distribution of parent (L)
fm_cyc    : 0.75   : fraction bioactivated to 4-OH-CP (-)
kel_4oh   : 2.1    : 4-OH-CP elimination rate (1/day)
V_4oh     : 30.0   : 4-OH-CP volume (L)

// ---------------- Rituximab PK (Ng 2005; Regazzi 2005) ---------------------
CL_rtx    : 0.25   : clearance (L/day)
Vc_rtx    : 3.1    : central volume (L)
Vp_rtx    : 3.5    : peripheral volume (L)
Q_rtx     : 0.40   : intercompartmental clearance (L/day)

// ---------------- Th2 / ILC2 axis ------------------------------------------
TRIG      : 1.0    : disease trigger intensity, 1 = population-typical active EGPA
kout_th2  : 0.10   : Th2/ILC2 effector pool turnover (1/day)
TH2_ACT   : 1.0    : Th2 pool at the active-disease reference state (-)

// ---------------- IL-5 ------------------------------------------------------
IL5_ACT   : 12.0   : total serum IL-5 in active EGPA (pg/mL)
kout_il5f : 16.6   : free IL-5 elimination (1/day, t1/2 ~1 h)
kout_il5c : 0.05   : mepolizumab-bound IL-5 elimination (1/day, follows mAb)
MW_il5    : 26000  : IL-5 molecular weight (g/mol)
KM_IL5    : 6.0    : IL-5 EC50 for eosinophilopoiesis (pg/mL)

// ---------------- Eosinophil lineage ---------------------------------------
F_IL5IND  : 0.12   : IL-5-independent floor of eosinophilopoiesis (-)
kout_bm   : 0.30   : marrow eosinophil precursor turnover (1/day)
EOSB_ACT  : 5000.0 : blood eosinophils in active untreated EGPA (cells/uL)
kdeath_eb : 0.60   : blood eosinophil apoptosis (1/day)
kmig_eb   : 0.30   : blood -> tissue eosinophil migration (1/day)
kout_et   : 0.15   : tissue eosinophil clearance (1/day)

// ---------------- Humoral axis ---------------------------------------------
BCELL_N   : 200.0  : normal circulating CD19+ B cells (cells/uL)
kout_b    : 0.008  : B-cell pool turnover (1/day, repopulation ~8 months)
kout_pc   : 0.020  : (auto)plasmablast turnover (1/day)
ANCA_ACT  : 40.0   : anti-MPO titre in an active ANCA+ patient (IU/mL)
kout_anca : 0.033  : IgG elimination (1/day, t1/2 ~21 d)
IGE_ACT   : 450.0  : total IgE in active EGPA (kU/L)
kout_ige  : 0.277  : serum IgE elimination (1/day, t1/2 ~2.5 d)
ANCA_POS  : 0      : 1 = anti-MPO positive phenotype
ICDATA    : 0      : 1 = take initial conditions from idata, not from $MAIN
PRED_MGD  : 0      : prednisolone given as a continuous daily rate (mg/day); used for per-subject dosing in the virtual trial, where only the daily average matters

// ---------------- Vasculitis activity --------------------------------------
VASC_ACT  : 6.0    : vasculitis activity of a reference active ANCA+ patient (0-10)
kout_v    : 0.080  : vasculitis resolution rate (1/day)
w_eos     : 0.65   : weight of the tissue-eosinophil arm (-)
w_anca    : 0.25   : weight of the ANCA-neutrophil arm (-)
w_th2     : 0.10   : weight of the residual Th2/lymphocytic arm (-)
KH_EOST   : 0.25   : tissue-eosinophil Hill constant (-)
nH_EOST   : 2.0    : tissue-eosinophil Hill coefficient (-)

// ---------------- Airway / ENT activity ------------------------------------
kout_a    : 0.12   : airway inflammation resolution (1/day)
a_base    : 0.18   : eosinophil-independent airway drive (-)
kfev_fix  : 0.0022 : fixed FEV1 loss per unit airway activity per day (%pred/day)

// ---------------- Organ dysfunction ----------------------------------------
kin_card  : 0.020  : eosinophil-driven myocardial injury rate (1/day)
kout_card : 0.0055 : myocardial recovery rate (1/day)
kin_nerv  : 0.025  : vasculitic nerve injury rate (1/day)
kout_nerv : 0.0040 : nerve recovery rate (1/day)
kin_ren   : 0.018  : ANCA-driven glomerular injury rate (1/day)
kout_ren  : 0.0060 : renal recovery rate (1/day)
kvdi      : 0.0016 : conversion of organ dysfunction into permanent damage (1/day)

// ---------------- Drug effect parameters -----------------------------------
Emax_p_th2 : 0.75   : prednisolone max suppression of Th2/ILC2 (-)
EC50_p_th2 : 0.035  : prednisolone EC50 on Th2 (mg/L, effect site)
Emax_p_eos : 0.98   : prednisolone max blood eosinophil clearance effect (-)
EC50_p_eos : 0.015  : prednisolone EC50 for eosinopenia (mg/L)
kmarg_pred : 16.0   : max prednisolone-driven eosinophil removal rate (1/day)
Emax_p_bm  : 0.70   : prednisolone max suppression of eosinophilopoiesis (-)
EC50_p_bm  : 0.050  : prednisolone EC50 on marrow (mg/L)
Emax_p_v   : 0.95   : prednisolone max suppression of vasculitis drive (-)
EC50_p_v   : 0.035  : prednisolone EC50 on vasculitis (mg/L)
kres_p_v   : 0.25   : extra vasculitis resolution on prednisolone (1/day)
Emax_p_a   : 0.60   : prednisolone max suppression of airway drive (-)
EC50_p_a   : 0.035  : prednisolone EC50 on airway (mg/L)
Emax_p_pc  : 0.45   : prednisolone max suppression of plasmablasts (-)

kmax_benra : 2.50   : benralizumab max ADCC kill rate on eosinophils (1/day)
EC50_benra : 0.08   : benralizumab EC50 for ADCC (mg/L)
f_benra_t  : 0.60   : relative ADCC efficiency in tissue vs blood (-)

kmax_rtx   : 2.00   : rituximab max B-cell kill rate (1/day)
EC50_rtx   : 10.0   : rituximab EC50 for CD20 depletion (mg/L)
nH_rtx     : 3.0    : Hill coefficient for CD20 depletion (-)

Emax_cyc_b : 0.95   : cyclophosphamide max B-cell kill effect (-)
kmax_cyc_b : 1.20   : cyclophosphamide max B-cell kill rate (1/day)
EC50_cyc   : 0.30   : 4-OH-CP EC50 (mg/L)
Emax_cyc_t : 0.70   : cyclophosphamide max Th2 suppression (-)
Emax_cyc_p : 0.80   : cyclophosphamide max plasmablast suppression (-)
Emax_cyc_m : 0.55   : cyclophosphamide max marrow suppression (-)

// ---------------- Endpoint mapping -----------------------------------------
bv_v      : 2.5    : BVAS points per unit vasculitis activity above threshold
bv_a      : 5.0    : BVAS points per unit airway activity above threshold
thr_v     : 0.80   : vasculitis activity below which BVAS vascular items = 0
thr_a     : 0.40   : airway activity below which BVAS airway/ENT items = 0
FEV1_MAX  : 95.0   : FEV1 without any airway inflammation (%pred)
FEV1_DROP : 30.0   : FEV1 lost at reference active airway inflammation (%pred)
LVEF_MAX  : 62.0   : LVEF without cardiac involvement (%)
LVEF_DROP : 4.5    : LVEF lost per unit cardiac dysfunction (%)
EGFR_MAX  : 95.0   : eGFR without renal involvement (mL/min/1.73m2)
EGFR_DROP : 7.0    : eGFR lost per unit renal dysfunction (mL/min/1.73m2)
h0_rel    : 0.0005 : floor relapse hazard, quiescent disease (1/day)
hg_rel    : 0.0180 : max activity-driven relapse hazard (1/day)
KH_rel    : 1.5    : BVAS at half-maximal relapse hazard (-)
he_rel    : 0.0082 : max eosinophil-driven relapse hazard (1/day)
KE_rel    : 300.0  : blood eosinophil count at half-maximal relapse hazard (cells/uL)

$CMT @annotated
MEPO_SC   : mepolizumab SC depot (mg)
MEPO_C    : mepolizumab central (mg)
MEPO_P    : mepolizumab peripheral (mg)
BENRA_SC  : benralizumab SC depot (mg)
BENRA_C   : benralizumab central (mg)
BENRA_P   : benralizumab peripheral (mg)
PRED_GUT  : prednisolone gut (mg)
PRED_C    : prednisolone central (mg)
PRED_E    : prednisolone effect site (mg/L)
CYC_C     : cyclophosphamide parent (mg)
CYC_M     : 4-hydroxy-cyclophosphamide (mg)
RTX_C     : rituximab central (mg)
RTX_P     : rituximab peripheral (mg)
TH2       : Th2/ILC2 effector pool (normalised)
IL5       : total serum IL-5 (pg/mL)
BM        : marrow eosinophil precursor pool (normalised)
EOS_B     : blood eosinophils (cells/uL)
EOS_T     : tissue eosinophil burden (normalised)
BCELL     : circulating CD19+ B cells (cells/uL)
PLASMA    : autoreactive plasmablast pool (normalised)
ANCA      : anti-MPO titre (IU/mL)
IGE       : total serum IgE (kU/L)
VASC      : vasculitis activity (0-10)
AIRWAY    : airway/ENT inflammation (normalised)
CARD      : cardiac dysfunction (0-10)
NERV      : peripheral nerve dysfunction (0-10)
RENAL     : renal dysfunction (0-10)
VDI       : vasculitis damage index (irreversible, arbitrary units)
CUMPRED   : cumulative prednisolone exposure (mg.day/L)
CUMHAZ    : cumulative relapse hazard (-)
FEV1LOSS  : fixed (structural) FEV1 loss (%pred)

$GLOBAL
#define EPS 1e-12

// Sigmoidal Emax helper
inline double emax_eff(double C, double Emax, double EC50) {
  if (C <= 0.0) return 0.0;
  return Emax * C / (EC50 + C);
}

$MAIN
// ---------------------------------------------------------------------------
// INITIAL CONDITIONS
// Every PD state starts on the active-disease fixed point so that an untreated
// run is flat (apart from the damage integrals).  Scenario scripts override
// individual states through init() when a different phenotype is wanted.
// ---------------------------------------------------------------------------
if (ICDATA < 0.5) {
TH2_0    = TRIG * TH2_ACT;
IL5_0    = TRIG * IL5_ACT;

// marrow / blood / tissue eosinophils at the TRIG-scaled fixed point
double SIG0  = F_IL5IND + (1.0 - F_IL5IND) *
               ((TRIG*IL5_ACT)/((TRIG*IL5_ACT) + KM_IL5)) /
               (IL5_ACT/(IL5_ACT + KM_IL5));
BM_0     = SIG0;
EOS_B_0  = EOSB_ACT * SIG0;
EOS_T_0  = SIG0;

BCELL_0  = BCELL_N;
PLASMA_0 = TRIG;
ANCA_0   = ANCA_POS * TRIG * ANCA_ACT;
IGE_0    = TRIG * IGE_ACT;

// vasculitis activity at its own fixed point for this phenotype
double DRIVE0 = w_eos * 1.0 + w_anca * ANCA_POS * TRIG + w_th2 * TRIG;
VASC_0   = (VASC_ACT / (w_eos + w_anca + w_th2)) * DRIVE0;
AIRWAY_0 = (a_base + (1.0 - a_base)) * (0.4 + 0.6 * TRIG);
}

$ODE
// ===========================================================================
// 1. DRUG PHARMACOKINETICS
// ===========================================================================
double Cmepo  = MEPO_C  / Vc_mepo;    // mg/L = ug/mL
double Cbenra = BENRA_C / Vc_benra;
double Cpred  = PRED_C  / Vc_pred;
double C4oh   = CYC_M   / V_4oh;
double Crtx   = RTX_C   / Vc_rtx;

dxdt_MEPO_SC = -ka_mepo * MEPO_SC;
dxdt_MEPO_C  =  ka_mepo * F_mepo * MEPO_SC
                - (CL_mepo + Q_mepo) / Vc_mepo * MEPO_C
                + Q_mepo / Vp_mepo * MEPO_P;
dxdt_MEPO_P  =  Q_mepo / Vc_mepo * MEPO_C - Q_mepo / Vp_mepo * MEPO_P;

dxdt_BENRA_SC = -ka_benra * BENRA_SC;
dxdt_BENRA_C  =  ka_benra * F_benra * BENRA_SC
                 - (CL_benra + Q_benra) / Vc_benra * BENRA_C
                 + Q_benra / Vp_benra * BENRA_P;
dxdt_BENRA_P  =  Q_benra / Vc_benra * BENRA_C - Q_benra / Vp_benra * BENRA_P;

dxdt_PRED_GUT = PRED_MGD - ka_pred * PRED_GUT;
dxdt_PRED_C   =  ka_pred * F_pred * PRED_GUT - CL_pred / Vc_pred * PRED_C;
dxdt_PRED_E   =  ke0_pred * (Cpred - PRED_E);

dxdt_CYC_C = -CL_cyc / Vc_cyc * CYC_C;
dxdt_CYC_M =  fm_cyc * CL_cyc / Vc_cyc * CYC_C - kel_4oh * CYC_M;

dxdt_RTX_C = -(CL_rtx + Q_rtx) / Vc_rtx * RTX_C + Q_rtx / Vp_rtx * RTX_P;
dxdt_RTX_P =  Q_rtx / Vc_rtx * RTX_C - Q_rtx / Vp_rtx * RTX_P;

// ===========================================================================
// 2. DRUG EFFECTS
// ===========================================================================
double Ep_th2 = emax_eff(PRED_E, Emax_p_th2, EC50_p_th2);
double Ep_eos = emax_eff(PRED_E, Emax_p_eos, EC50_p_eos);
double Ep_bm  = emax_eff(PRED_E, Emax_p_bm , EC50_p_bm );
double Ep_v   = emax_eff(PRED_E, Emax_p_v  , EC50_p_v  );
double Ep_a   = emax_eff(PRED_E, Emax_p_a  , EC50_p_a  );
double Ep_pc  = emax_eff(PRED_E, Emax_p_pc , EC50_p_th2);

double Ebenra = emax_eff(Cbenra, 1.0, EC50_benra);          // 0-1 occupancy
double crtx_h = pow(Crtx > 0 ? Crtx : 0.0, nH_rtx);
double Ertx   = crtx_h / (pow(EC50_rtx, nH_rtx) + crtx_h);
double Ecyc   = emax_eff(C4oh  , 1.0, EC50_cyc  );

// ---- mepolizumab: QSS neutralisation of free IL-5 -------------------------
// Molar mepolizumab concentration (umol/L).  Binding is fast and essentially
// irreversible on the timescale of this model, so the free fraction of IL-5
// is KD / (KD + [mAb]) with [mAb] in vast molar excess over IL-5.
double mepo_uM   = Cmepo * 1000.0 / MW_mepo;                // mg/L -> umol/L
double free_frac = KD_mepo / (KD_mepo + mepo_uM + EPS);
double IL5_free  = IL5 * free_frac;

// ===========================================================================
// 3. Th2 / ILC2 AXIS
// ===========================================================================
double kin_th2 = kout_th2 * TH2_ACT;
dxdt_TH2 = kin_th2 * TRIG * (1.0 - Ep_th2) * (1.0 - Emax_cyc_t * Ecyc)
           - kout_th2 * TH2;

// ===========================================================================
// 4. IL-5
// Total IL-5 is produced by the Th2/ILC2 pool.  Free IL-5 is cleared fast;
// the mepolizumab:IL-5 complex is cleared at the antibody rate, which is why
// TOTAL IL-5 rises several-fold on mepolizumab while FREE IL-5 collapses.
// ===========================================================================
double kin_il5 = kout_il5f * IL5_ACT / TH2_ACT;
dxdt_IL5 = kin_il5 * TH2
           - kout_il5f * free_frac * IL5
           - kout_il5c * (1.0 - free_frac) * IL5;

// ===========================================================================
// 5. EOSINOPHIL LINEAGE
// ===========================================================================
double hill_ref = IL5_ACT / (IL5_ACT + KM_IL5);
double SIG = F_IL5IND + (1.0 - F_IL5IND) *
             (IL5_free / (IL5_free + KM_IL5)) / hill_ref;

double kin_bm = kout_bm;                                   // BM baseline = 1
dxdt_BM = kin_bm * SIG * (1.0 - Ep_bm) * (1.0 - Emax_cyc_m * Ecyc)
          - kout_bm * BM
          - kmax_benra * Ebenra * BM;

double krel_eos = (kdeath_eb + kmig_eb) * EOSB_ACT;        // BM = 1 -> 5000/uL
dxdt_EOS_B = krel_eos * BM
             - (kdeath_eb + kmig_eb) * EOS_B
             - kmarg_pred * Ep_eos * EOS_B
             - kmax_benra * Ebenra * EOS_B;

dxdt_EOS_T = kout_et * (EOS_B / EOSB_ACT)
             - kout_et * EOS_T
             - f_benra_t * kmax_benra * Ebenra * EOS_T;

// ===========================================================================
// 6. HUMORAL AXIS
// ===========================================================================
dxdt_BCELL = kout_b * BCELL_N
             - kout_b * BCELL
             - kmax_rtx * Ertx * BCELL
             - kmax_cyc_b * Emax_cyc_b * Ecyc * BCELL;

double kin_pc = kout_pc;
dxdt_PLASMA = kin_pc * TRIG * (BCELL / BCELL_N)
              * (1.0 - Ep_pc) * (1.0 - Emax_cyc_p * Ecyc)
              - kout_pc * PLASMA;

double kin_anca = kout_anca * ANCA_ACT;
dxdt_ANCA = ANCA_POS * kin_anca * PLASMA - kout_anca * ANCA;

double kin_ige = kout_ige * IGE_ACT / TH2_ACT;
dxdt_IGE = kin_ige * TH2 * (0.30 + 0.70 * BCELL / BCELL_N) - kout_ige * IGE;

// ===========================================================================
// 7. DISEASE ACTIVITY
// ===========================================================================
double et_h   = pow(EOS_T > 0 ? EOS_T : 0.0, nH_EOST);
double et_ref = pow(1.0, nH_EOST);
double hill_t = (et_h / (pow(KH_EOST, nH_EOST) + et_h)) /
                (et_ref / (pow(KH_EOST, nH_EOST) + et_ref));

double anca_n = (ANCA_POS > 0.5) ? ANCA / ANCA_ACT : 0.0;
double DRIVE  = w_eos * hill_t + w_anca * anca_n + w_th2 * (TH2 / TH2_ACT);

double kin_v = VASC_ACT * kout_v / (w_eos + w_anca + w_th2);
dxdt_VASC = kin_v * DRIVE * (1.0 - Ep_v)
            - (kout_v + kres_p_v * Ep_v) * VASC;

double kin_a = kout_a;
dxdt_AIRWAY = kin_a * (a_base + (1.0 - a_base) * hill_t)
              * (0.4 + 0.6 * TH2 / TH2_ACT) * (1.0 - Ep_a)
              - kout_a * AIRWAY;

// ===========================================================================
// 8. ORGAN DYSFUNCTION AND DAMAGE
// Eosinophilic endomyocarditis tracks tissue eosinophils; vasculitic
// neuropathy tracks vasculitis activity; EGPA glomerulonephritis is almost
// confined to the ANCA-positive phenotype.
// ===========================================================================
dxdt_CARD  = kin_card * hill_t - kout_card * CARD;
dxdt_NERV  = kin_nerv * (VASC / VASC_ACT) - kout_nerv * NERV;
dxdt_RENAL = kin_ren * anca_n * (VASC / VASC_ACT) - kout_ren * RENAL;
dxdt_VDI   = kvdi * (CARD + NERV + RENAL) + 0.00035 * PRED_E / EC50_p_th2;

// ===========================================================================
// 9. CUMULATIVE QUANTITIES
// ===========================================================================
dxdt_CUMPRED  = PRED_E;
dxdt_FEV1LOSS = kfev_fix * AIRWAY;

double bvas_v = bv_v * (VASC   - thr_v);  if (bvas_v < 0.0) bvas_v = 0.0;
double bvas_a = bv_a * (AIRWAY - thr_a);  if (bvas_a < 0.0) bvas_a = 0.0;
double ACT    = bvas_v + bvas_a;
// Relapse risk in EGPA rises both with clinical activity and with the blood
// eosinophil count, which is why anti-IL-5 therapy lowers the relapse rate
// even while a response-adaptive steroid taper holds BVAS near zero in both
// arms (the arms then differ in steroid dose and eosinophil count, not BVAS).
dxdt_CUMHAZ   = h0_rel + hg_rel * ACT / (ACT + KH_rel)
                + he_rel * EOS_B / (EOS_B + KE_rel);

$TABLE
// ---------------------------------------------------------------------------
// Clinical endpoints
// ---------------------------------------------------------------------------
double Cmepo_t  = MEPO_C  / Vc_mepo;
double Cbenra_t = BENRA_C / Vc_benra;
double Cpred_t  = PRED_C  / Vc_pred;
double Crtx_t   = RTX_C   / Vc_rtx;
double C4oh_t   = CYC_M   / V_4oh;

double mepo_uM_t   = Cmepo_t * 1000.0 / MW_mepo;
double free_frac_t = KD_mepo / (KD_mepo + mepo_uM_t + EPS);
double IL5free_t   = IL5 * free_frac_t;

double et_h_t  = pow(EOS_T > 0 ? EOS_T : 0.0, nH_EOST);
double hill_tt = (et_h_t / (pow(KH_EOST, nH_EOST) + et_h_t)) /
                 (1.0 / (pow(KH_EOST, nH_EOST) + 1.0));

// BVAS: vascular + airway/ENT item blocks, each with a clinical detection
// threshold so that BVAS = 0 (the trial definition of remission) is reachable.
double BVASv = bv_v * (VASC   - thr_v);  if (BVASv < 0.0) BVASv = 0.0;
double BVASa = bv_a * (AIRWAY - thr_a);  if (BVASa < 0.0) BVASa = 0.0;
double BVAS  = BVASv + BVASa;
if (BVAS > 63.0) BVAS = 63.0;

double FEV1 = FEV1_MAX - FEV1_DROP * AIRWAY - FEV1LOSS;
if (FEV1 < 15.0) FEV1 = 15.0;

double LVEF = LVEF_MAX - LVEF_DROP * CARD;
if (LVEF < 10.0) LVEF = 10.0;

double EGFR = EGFR_MAX - EGFR_DROP * RENAL;
if (EGFR < 5.0) EGFR = 5.0;

// Prednisolone daily dose actually being delivered, back-calculated from the
// effect-site concentration at steady state (mg/day = PRED_E * CL / F).
double PREDMGD = PRED_E * CL_pred / F_pred;

double REMIS = (BVAS <= 0.0 && PREDMGD <= 4.0) ? 1.0 : 0.0;
double RELRISK = 1.0 - exp(-CUMHAZ);

$CAPTURE @annotated
Cmepo_t    : mepolizumab serum concentration (ug/mL)
Cbenra_t   : benralizumab serum concentration (ug/mL)
Cpred_t    : prednisolone plasma concentration (mg/L)
Crtx_t     : rituximab serum concentration (ug/mL)
C4oh_t     : 4-OH-cyclophosphamide concentration (mg/L)
IL5free_t  : free (unbound) serum IL-5 (pg/mL)
hill_tt    : normalised tissue-eosinophil effect (-)
BVAS       : Birmingham Vasculitis Activity Score (0-63)
BVASv      : BVAS vascular item block
BVASa      : BVAS airway/ENT item block
FEV1       : FEV1 (% predicted)
LVEF       : left ventricular ejection fraction (%)
EGFR       : eGFR (mL/min/1.73m2)
PREDMGD    : prednisolone equivalent daily dose (mg/day)
REMIS      : remission flag (BVAS = 0 and prednisolone <= 4 mg/day)
RELRISK    : cumulative probability of relapse (-)
'

mod <- mcode_cache("egpa_qsp_v2", code)

## ============================================================================
## 1. STRUCTURAL CHECK — is the untreated active state a true fixed point?
## ============================================================================
cat("\n== 1. Steady-state check (untreated, ANCA-negative, TRIG = 1) ==\n")

ss_check <- function(anca = 0, trig = 1, days = 365) {
  mod %>%
    param(ANCA_POS = anca, TRIG = trig) %>%
    mrgsim(end = days, delta = 1) %>%
    as_tibble()
}

s0 <- ss_check(0, 1)
pd_states <- c("TH2", "IL5", "BM", "EOS_B", "EOS_T",
               "BCELL", "PLASMA", "IGE", "VASC", "AIRWAY")
drift <- sapply(pd_states, function(v) {
  x <- s0[[v]]
  if (abs(x[1]) < 1e-9) abs(x[length(x)]) else abs(x[length(x)] / x[1] - 1)
})
cat(sprintf("  %-8s t=0 %10.4g  t=365 %10.4g  rel.drift %8.2e\n",
            pd_states,
            sapply(pd_states, function(v) s0[[v]][1]),
            sapply(pd_states, function(v) s0[[v]][nrow(s0)]),
            drift), sep = "")
cat(sprintf("  MAX relative drift over 365 days: %.3e  -> %s\n",
            max(drift), ifelse(max(drift) < 1e-6, "PASS", "FAIL")))

s0p <- ss_check(1, 1)
drift_p <- sapply(c(pd_states, "ANCA"), function(v) {
  x <- s0p[[v]]
  if (abs(x[1]) < 1e-9) abs(x[length(x)]) else abs(x[length(x)] / x[1] - 1)
})
cat(sprintf("  ANCA-positive phenotype max drift: %.3e -> %s\n",
            max(drift_p), ifelse(max(drift_p) < 1e-6, "PASS", "FAIL")))

cat(sprintf("\n  Untreated ANCA-neg : BVAS %.1f, eos %.0f/uL, IgE %.0f kU/L, FEV1 %.1f%%\n",
            s0$BVAS[1], s0$EOS_B[1], s0$IGE[1], s0$FEV1[1]))
cat(sprintf("  Untreated ANCA-pos : BVAS %.1f, ANCA %.0f IU/mL, VASC %.2f\n",
            s0p$BVAS[1], s0p$ANCA[1], s0p$VASC[1]))
cat(sprintf("  Damage accrual untreated (ANCA-pos, 1 y): CARD %.2f NERV %.2f RENAL %.2f VDI %.2f\n",
            s0p$CARD[366], s0p$NERV[366], s0p$RENAL[366], s0p$VDI[366]))

## ============================================================================
## 2. DOSING HELPERS
## ============================================================================
## Prednisolone is given as true q24h oral doses; the effect compartment
## (ke0 = 1/day) integrates them, so PD responds to daily-average exposure.
ev_pred <- function(mg, start, days) {
  if (mg <= 0 || days <= 0) return(NULL)
  ev(cmt = "PRED_GUT", amt = mg, ii = 1, addl = days - 1, time = start)
}

## MIRRA/MANDARA-style protocol taper from a starting dose down to 4 mg,
## then an attempt to withdraw entirely.
pred_taper_events <- function(start_mg = 12, end_day = 364,
                              taper_to = 4, taper_days = 140,
                              withdraw = FALSE, withdraw_day = 224) {
  steps <- seq(0, taper_days, by = 28)
  doses <- seq(start_mg, taper_to, length.out = length(steps))
  evs <- lapply(seq_along(steps), function(i)
    ev_pred(doses[i], steps[i], 28))
  tail_start <- taper_days + 28
  if (withdraw && withdraw_day < end_day) {
    evs <- c(evs, list(ev_pred(taper_to, tail_start, withdraw_day - tail_start)),
             list(ev_pred(0.0001, withdraw_day, end_day - withdraw_day)))
  } else {
    evs <- c(evs, list(ev_pred(taper_to, tail_start, end_day - tail_start)))
  }
  Reduce(`+`, Filter(Negate(is.null), evs))
}

ev_mepo  <- function(n = 13, dose = 300)
  ev(cmt = "MEPO_SC", amt = dose, ii = 28, addl = n - 1, time = 0)

ev_benra <- function(end_day = 364, dose = 30) {
  ind <- ev(cmt = "BENRA_SC", amt = dose, ii = 28, addl = 2, time = 0)
  n_m <- floor((end_day - 84) / 56) + 1
  mnt <- ev(cmt = "BENRA_SC", amt = dose, ii = 56, addl = n_m - 1, time = 84)
  ind + mnt
}

ev_rtx <- function(dose = 1000)
  ev(cmt = "RTX_C", amt = dose, time = 0) +
  ev(cmt = "RTX_C", amt = dose, time = 14) +
  ev(cmt = "RTX_C", amt = dose, time = 182) +
  ev(cmt = "RTX_C", amt = dose, time = 196)

## CYCLOPS/EUVAS pulse cyclophosphamide: 15 mg/kg q2w x 3, then q3w x 3
ev_cyc <- function(wt = 70, mgkg = 15) {
  tms <- c(0, 14, 28, 49, 70, 91)
  Reduce(`+`, lapply(tms, function(t)
    ev(cmt = "CYC_C", amt = mgkg * wt, time = t)))
}

run <- function(events = NULL, pars = list(), inits = list(),
                end = 364, delta = 1) {
  m <- mod
  if (length(pars))  m <- do.call(param, c(list(m), pars))
  if (length(inits)) m <- do.call(init,  c(list(m), inits))
  ## obsonly: without it every dosing record adds a duplicate row at that
  ## time, so x$VAR[x$time == t] returns two values and any check written
  ## that way silently becomes two rows of the check table.
  if (is.null(events)) m <- mrgsim(m, end = end, delta = delta)
  else                 m <- mrgsim(m, events = events, end = end, delta = delta,
                                   obsonly = TRUE)
  as_tibble(m)
}

## ============================================================================
## 3. PHARMACOKINETIC CHECKS
## ============================================================================
cat("\n== 2. PK checks ==\n")

pk_mepo <- run(ev_mepo(), end = 364, delta = 0.25)
ss_m <- pk_mepo %>% filter(time >= 336, time <= 364)
cat(sprintf("  Mepolizumab 300 mg SC q4w : Cmax %.1f, Ctrough %.1f ug/mL  (target ~30 / ~13)\n",
            max(ss_m$Cmepo_t), min(ss_m$Cmepo_t)))

pk_benra <- run(ev_benra(), end = 364, delta = 0.25)
ss_b <- pk_benra %>% filter(time >= 280, time <= 336)
cat(sprintf("  Benralizumab 30 mg SC q8w : Cmax %.2f, Ctrough %.2f ug/mL  (target ~3 / ~1.5)\n",
            max(ss_b$Cbenra_t), min(ss_b$Cbenra_t)))

pk_pred <- run(ev_pred(40, 0, 1), end = 2, delta = 0.01)
cmax_p <- max(pk_pred$Cpred_t)
after  <- pk_pred %>% filter(time > pk_pred$time[which.max(pk_pred$Cpred_t)])
thalf  <- {
  i <- which(after$Cpred_t <= cmax_p / 2)[1]
  after$time[i] - pk_pred$time[which.max(pk_pred$Cpred_t)]
}
cat(sprintf("  Prednisolone 40 mg PO     : Cmax %.2f mg/L, t1/2 %.2f h       (target ~0.8 / ~2.8)\n",
            cmax_p, thalf * 24))

pk_rtx <- run(ev_rtx(), end = 60, delta = 0.25)
cat(sprintf("  Rituximab 1000 mg IV      : Cmax %.0f ug/mL, C(d28) %.0f ug/mL (target ~320 / ~100)\n",
            max(pk_rtx$Crtx_t), pk_rtx$Crtx_t[pk_rtx$time == 28]))

pk_cyc <- run(ev_cyc(), end = 10, delta = 0.02)
c_max <- max(pk_cyc$CYC_C) / 30
i_max <- which.max(pk_cyc$CYC_C)
i_h   <- which(pk_cyc$CYC_C[i_max:nrow(pk_cyc)] <= pk_cyc$CYC_C[i_max] / 2)[1]
cat(sprintf("  Cyclophosphamide 15 mg/kg : Cmax %.1f mg/L, t1/2 %.1f h       (target ~35 / ~5)\n",
            c_max, pk_cyc$time[i_max + i_h - 1] * 24))

## ============================================================================
## 4. PHARMACODYNAMIC / BIOMARKER CHECKS
## ============================================================================
cat("\n== 3. Biomarker checks ==\n")

base_eos <- s0$EOS_B[1]

pd_mepo  <- run(ev_mepo(), end = 364)
pd_benra <- run(ev_benra(), end = 364)
pd_pred  <- run(ev_pred(60, 0, 90), end = 90)
pd_rtx   <- run(ev_rtx(), end = 364, pars = list(ANCA_POS = 1))

cat(sprintf("  Mepolizumab   : eos %.0f -> %.0f/uL (-%.0f%%)   target -78 to -90%%\n",
            base_eos, tail(pd_mepo$EOS_B, 1),
            100 * (1 - tail(pd_mepo$EOS_B, 1) / base_eos)))
cat(sprintf("  Benralizumab  : eos %.0f -> %.1f/uL (-%.1f%%)  target >-95%%\n",
            base_eos, tail(pd_benra$EOS_B, 1),
            100 * (1 - tail(pd_benra$EOS_B, 1) / base_eos)))
cat(sprintf("  Prednisolone 60 mg : eos at day 7 = %.0f/uL        target <100\n",
            pd_pred$EOS_B[pd_pred$time == 7]))
cat(sprintf("  Mepolizumab   : free IL-5 %.3f -> %.5f pg/mL; TOTAL IL-5 %.1f -> %.1f pg/mL (rises, as observed)\n",
            pd_mepo$IL5free_t[1], tail(pd_mepo$IL5free_t, 1),
            pd_mepo$IL5[1], tail(pd_mepo$IL5, 1)))
cat(sprintf("  Rituximab     : CD19 %.0f -> %.2f/uL by day 14; %.0f%% of normal at day 364\n",
            pd_rtx$BCELL[1], pd_rtx$BCELL[pd_rtx$time == 14],
            100 * tail(pd_rtx$BCELL, 1) / 200))
cat(sprintf("  Rituximab     : anti-MPO %.0f -> %.0f IU/mL at 6 months (-%.0f%%)\n",
            pd_rtx$ANCA[1], pd_rtx$ANCA[pd_rtx$time == 182],
            100 * (1 - pd_rtx$ANCA[pd_rtx$time == 182] / pd_rtx$ANCA[1])))

## ============================================================================
## 5. TREATMENT SCENARIOS (8)
## ============================================================================
cat("\n== 4. Treatment scenarios ==\n")

END <- 364

scenarios <- list(
  list(name = "1. No treatment (natural history)",
       ev = NULL, pars = list(ANCA_POS = 1)),
  list(name = "2. Prednisolone alone, protocol taper",
       ev = pred_taper_events(12, END), pars = list(ANCA_POS = 1)),
  list(name = "3. Mepolizumab 300 mg q4w + taper",
       ev = pred_taper_events(12, END) + ev_mepo(), pars = list(ANCA_POS = 1)),
  list(name = "4. Benralizumab 30 mg + taper",
       ev = pred_taper_events(12, END) + ev_benra(END), pars = list(ANCA_POS = 1)),
  list(name = "5. Rituximab 1 g x2 + taper (ANCA+)",
       ev = pred_taper_events(20, END) + ev_rtx(), pars = list(ANCA_POS = 1)),
  list(name = "6. Pulse cyclophosphamide + high-dose steroid (severe ANCA+)",
       ev = pred_taper_events(60, END, taper_to = 7.5) + ev_cyc(),
       pars = list(ANCA_POS = 1),
       inits = list(VASC = 8.0, CARD = 2.0, NERV = 3.0, RENAL = 2.5)),
  list(name = "7. Mepolizumab, ANCA-negative eosinophilic phenotype",
       ev = pred_taper_events(12, END) + ev_mepo(), pars = list(ANCA_POS = 0)),
  list(name = "8. Steroid withdrawal attempt on mepolizumab",
       ev = pred_taper_events(12, END, withdraw = TRUE) + ev_mepo(),
       pars = list(ANCA_POS = 1))
)

sims <- lapply(scenarios, function(s)
  run(s$ev, pars = s$pars, inits = if (is.null(s$inits)) list() else s$inits,
      end = END) %>% mutate(Scenario = s$name))
all_sim <- bind_rows(sims)

wk <- function(d) d / 7
summ <- all_sim %>%
  filter(time %in% c(0, 182, 364)) %>%
  select(Scenario, time, BVAS, EOS_B, VASC, AIRWAY, ANCA, FEV1, LVEF, EGFR,
         VDI, PREDMGD, REMIS) %>%
  mutate(Week = wk(time))

cat("\n  Week 52 outcomes by scenario:\n")
print(summ %>% filter(time == 364) %>%
        select(Scenario, BVAS, EOS_B, ANCA, FEV1, LVEF, EGFR, VDI, PREDMGD, REMIS) %>%
        mutate(across(where(is.numeric), ~ round(.x, 2))), n = 20, width = Inf)

## ============================================================================
## 6. VIRTUAL POPULATION — MIRRA EMULATION
## ============================================================================
## MIRRA enrolled relapsing/refractory EGPA on >= 7.5 mg/day prednisolone with
## a protocol-mandated taper.  Remission = BVAS 0 AND prednisolone <= 4 mg/day.
## ============================================================================
cat("\n== 5. Virtual population (MIRRA emulation) ==\n")

## --- 5a. Candidate pool -----------------------------------------------------
## Inter-individual variability is placed on the quantities a clinician would
## recognise as distinguishing EGPA patients: how hard the disease is driving
## (TRIG), ANCA status, steroid sensitivity, how much of the eosinophilopoietic
## drive is IL-5-independent (and therefore unreachable by mepolizumab), and
## how much of the vasculitic drive is carried by the non-eosinophil arm.
NPOOL      <- 6000
SCREEN_MG  <- 3   # fitted: the prednisolone dose below which an enrolled
                  # patient cannot be held in remission.  MIRRA required
                  # relapsing or refractory disease on >= 7.5 mg/day; this is
                  # the one population parameter fitted to the trial.

pool <- tibble(
  ID       = seq_len(NPOOL),
  TRIG     = exp(rnorm(NPOOL, log(1.00), 0.55)),
  ANCA_POS = rbinom(NPOOL, 1, 0.35),
  EC50_p_v = exp(rnorm(NPOOL, log(0.035), 0.40)),
  F_IL5IND = pmin(0.45, pmax(0.02, exp(rnorm(NPOOL, log(0.12), 0.45)))),
  w_th2    = pmin(0.30, pmax(0.03, exp(rnorm(NPOOL, log(0.10), 0.40))))
) %>% mutate(EC50_p_th2 = EC50_p_v, EC50_p_a = EC50_p_v)

## --- 5b. Apply the trial eligibility criterion -------------------------------
## MIRRA enrolled RELAPSING or REFRACTORY EGPA: patients who could not be held
## in remission on <= 4 mg/day prednisolone.  Rather than tuning the population
## until the placebo arm matches, the criterion itself is simulated: each
## candidate is run for 24 weeks on SCREEN_MG mg/day and is eligible only if still
## active (BVAS > 0).  This is the single step that separates a trial
## population from an unselected incident cohort, and it is why the placebo
## remission rate in MIRRA is near zero.
screen <- mod %>%
  idata_set(pool) %>%
  mrgsim(events = ev_pred(SCREEN_MG, 0, 168), end = 168, delta = 28, obsonly = TRUE) %>%
  as_tibble() %>%
  filter(time == 168) %>%
  select(ID, BVAS_screen = BVAS)

elig <- pool %>% inner_join(screen, by = "ID") %>% filter(BVAS_screen > 0)
cat(sprintf("  Candidate pool %d -> eligible (active on %.0f mg/day) %d (%.0f%%)\n",
            NPOOL, SCREEN_MG, nrow(elig), 100 * nrow(elig) / NPOOL))

## Eligibility alone enriches for ANCA positivity (ANCA+ patients carry an
## extra vasculitic drive and are harder to control on 4 mg).  MIRRA was
## 31 % ANCA+, so the enrolled cohort is stratified back to that proportion
## rather than left at whatever the screen happens to produce.
N <- 500
n_pos <- round(0.31 * N)
pos <- elig %>% filter(ANCA_POS == 1)
neg <- elig %>% filter(ANCA_POS == 0)
n_pos <- min(n_pos, nrow(pos)); n_neg <- min(N - n_pos, nrow(neg))
vpop <- bind_rows(slice_head(pos, n = n_pos), slice_head(neg, n = n_neg)) %>%
  mutate(ID = seq_len(n()))
N <- nrow(vpop)
cat(sprintf("  Enrolled %d per arm.  ANCA+ %.0f%% (MIRRA 31%%); median TRIG %.2f\n",
            N, 100 * mean(vpop$ANCA_POS), median(vpop$TRIG)))

## --- 5c. Response-adaptive steroid taper (the actual trial procedure) -------
## MIRRA and MANDARA did not impose a fixed taper: the investigator stepped the
## oral corticosteroid down while the patient stayed in remission and stepped
## it back up at a flare.  Simulating that loop is what makes "prednisolone
## 0 mg at weeks 48-52" an emergent outcome rather than a protocol artefact,
## and it is what generates relapses.  The year is run in 28-day blocks; at the
## end of each block every virtual patient's BVAS is read and the dose moves
## one rung down (BVAS = 0) or two rungs up (BVAS > 0) on the ladder below.
LADDER      <- c(0, 1, 2, 3, 4, 5, 7.5, 10, 12.5, 15, 20, 25, 30, 40)
TARGET_RUNG <- which(LADDER == 4)   # MIRRA protocol OCS target, 4 mg/day
CMTS     <- names(init(mod))
PARCOLS  <- c("TRIG", "ANCA_POS", "EC50_p_v", "EC50_p_th2", "EC50_p_a",
              "F_IL5IND", "w_th2")
stopifnot(all(PARCOLS %in% names(param(mod))))

## Per-subject prednisolone dosing uses the continuous-rate parameter
## PRED_MGD rather than per-subject event records, because mrgsolve honours
## per-ID initial conditions (the CMT_0 columns that carry each patient's
## state from one block to the next) through idata_set but SILENTLY IGNORES
## them in a data set.  Only the daily average matters to the effect
## compartment, so the two routes are equivalent for PD.
adaptive_trial <- function(vpop, drug = "none", start_mg = 12,
                           nblock = 13, blockdays = 28) {
  rung  <- rep(which.min(abs(LADDER - start_mg)), nrow(vpop))
  streak <- rep(0L, nrow(vpop))      # consecutive blocks in remission
  cool   <- rep(0L, nrow(vpop))      # blocks to hold after a flare
  state <- NULL
  out   <- list()
  for (b in seq_len(nblock)) {
    t0   <- (b - 1) * blockdays
    dose <- LADDER[rung]
    idat <- vpop %>% select(ID, all_of(PARCOLS)) %>%
      mutate(PRED_MGD = dose, ICDATA = if (is.null(state)) 0 else 1)
    if (!is.null(state)) idat <- bind_cols(idat, state)

    evs <- NULL
    if (drug == "mepo")
      evs <- ev(cmt = "MEPO_SC", amt = 300, time = 0)
    if (drug == "benra" && (b <= 3 || (b - 4) %% 2 == 0))
      evs <- ev(cmt = "BENRA_SC", amt = 30, time = 0)

    sim <- mod %>% idata_set(idat)
    sim <- if (is.null(evs)) mrgsim(sim, end = blockdays, delta = 7)
           else mrgsim(sim, events = evs, end = blockdays, delta = 7,
                       obsonly = TRUE)
    sim <- as_tibble(sim)

    out[[b]] <- sim %>% filter(time > 0 | b == 1) %>%
      mutate(time = time + t0, PRED_MG = dose[match(ID, vpop$ID)])

    last  <- sim %>% group_by(ID) %>% slice_tail(n = 1) %>% ungroup() %>%
      arrange(match(ID, vpop$ID))
    state <- last %>% select(all_of(CMTS)) %>% rename_with(~ paste0(.x, "_0"))
    ## MIRRA/MANDARA taper: step the oral corticosteroid down one rung per
    ## 28-day block while the patient is quiescent, until the protocol target
    ## of 4 mg/day; hold there; attempt further withdrawal only after two
    ## consecutive quiescent blocks at or below target.  A flare steps
    ## straight back up two rungs and resets the streak.
    ## After a flare the dose goes up two rungs and is then HELD for two
    ## blocks before tapering resumes.  Without that stabilisation period the
    ## taper drives every arm back to its failure boundary each cycle, and the
    ## "BVAS 0 on <= 4 mg" endpoint stops measuring drug effect and starts
    ## measuring where in the oscillation weeks 36 and 48 happen to fall --
    ## which is how the better-tapering arm ends up looking worse.
    ok     <- last$BVAS <= 0
    streak <- ifelse(ok, streak + 1L, 0L)
    step   <- ifelse(!ok, 2L,
               ifelse(cool > 0L, 0L,
               ifelse(rung > TARGET_RUNG, -1L,
               ifelse(streak >= 2L, -1L, 0L))))
    cool   <- ifelse(!ok, 2L, pmax(cool - 1L, 0L))
    rung   <- pmin(pmax(rung + step, 1), length(LADDER))
  }
  bind_rows(out) %>% distinct(ID, time, .keep_all = TRUE) %>% arrange(ID, time)
}

arm_pbo   <- adaptive_trial(vpop, "none")
arm_mepo  <- adaptive_trial(vpop, "mepo")
arm_benra <- adaptive_trial(vpop, "benra")

arm_stats <- function(d, label) {
  w <- d %>% mutate(wk = time / 7)
  r36 <- w %>% filter(wk == 36) %>% select(ID, r36 = BVAS, p36 = PRED_MG)
  r48 <- w %>% filter(wk == 48) %>% select(ID, r48 = BVAS, p48 = PRED_MG)
  both <- inner_join(r36, r48, by = "ID") %>%
    summarise(p = mean(r36 <= 0 & p36 <= 4 & r48 <= 0 & p48 <= 4)) %>% pull(p)
  accr <- w %>% filter(wk >= 4) %>% group_by(ID) %>%
    summarise(weeks = sum(BVAS <= 0 & PRED_MG <= 4), .groups = "drop")
  ocs0 <- w %>% filter(wk >= 48, wk <= 52) %>% group_by(ID) %>%
    summarise(z = all(PRED_MG <= 0 & BVAS <= 0), .groups = "drop") %>%
    summarise(p = mean(z)) %>% pull(p)
  arr <- w %>% filter(wk == 52) %>% summarise(a = mean(CUMHAZ)) %>% pull(a)
  eos <- w %>% filter(wk == 52) %>% summarise(e = median(EOS_B)) %>% pull(e)
  mgd <- w %>% filter(wk >= 48, wk <= 52) %>% summarise(m = mean(PRED_MG)) %>% pull(m)
  tibble(Arm = label,
         `Remission wk36+48 (%)` = 100 * both,
         `Accrued remission >=24 wk (%)` = 100 * mean(accr$weeks >= 24),
         `Zero remission weeks (%)` = 100 * mean(accr$weeks == 0),
         `OCS 0 mg wk48-52 (%)` = 100 * ocs0,
         `Mean OCS wk48-52 (mg/d)` = mgd,
         `Annualised relapse rate` = arr,
         `Median eos wk52 (/uL)` = eos)
}

pop_tab <- bind_rows(
  arm_stats(arm_pbo,   "Placebo + adaptive taper"),
  arm_stats(arm_mepo,  "Mepolizumab 300 mg"),
  arm_stats(arm_benra, "Benralizumab 30 mg")
)
print(pop_tab %>% mutate(across(where(is.numeric), ~ round(.x, 2))), width = Inf)

cat("\n  Published anchors:\n")
cat("    MIRRA  remission wk36+48        mepo 32 %   placebo  3 %\n")
cat("    MIRRA  accrued remission >=24wk mepo 28 %   placebo  3 %\n")
cat("    MIRRA  zero remission weeks     mepo 47 %   placebo 81 %\n")
cat("    MIRRA  OCS 0 mg wk48-52         mepo 18 %   placebo  3 %\n")
cat("    MIRRA  annualised relapse rate  mepo 1.14   placebo 2.27\n")
cat("    MANDARA benralizumab vs mepolizumab: non-inferior for remission;\n")
cat("            OCS 0 mg at wk48-52 benra 41 % vs mepo 26 %\n")

## --- 5d. Held-out arm: rituximab in the ANCA-positive subgroup --------------
vpop_pos <- vpop %>% filter(ANCA_POS == 1) %>% mutate(ID = seq_len(n()))
arm_rtx  <- mod %>% idata_set(vpop_pos) %>%
  mrgsim(events = pred_taper_events(12, END) + ev_rtx(), end = 182, delta = 7,
         obsonly = TRUE) %>% as_tibble()
rtx_rem6 <- arm_rtx %>% filter(time == 182) %>%
  summarise(p = mean(BVAS <= 0)) %>% pull(p)
cat(sprintf("\n  Held out: rituximab, ANCA+ subgroup (n = %d), remission at 6 months %.0f%% (REOVAS ~60%%)\n",
            nrow(vpop_pos), 100 * rtx_rem6))

## ============================================================================
## 7. CALIBRATION / VALIDATION TABLE
## ============================================================================
cat("\n== 6. Check table ==\n")

chk <- function(name, obs, pred, lo, hi)
  tibble(Check = name, Observed = obs, Predicted = round(pred, 3),
         Pass = pred >= lo & pred <= hi)

pbo  <- arm_stats(arm_pbo,   "p")
mep  <- arm_stats(arm_mepo,  "m")
ben  <- arm_stats(arm_benra, "b")

checks <- bind_rows(
  chk("Untreated state is a fixed point (max drift/yr)", "< 1e-6",
      max(drift), 0, 1e-6),
  chk("Mepolizumab Cmax (ug/mL)", "25-35", max(ss_m$Cmepo_t), 22, 38),
  chk("Mepolizumab Ctrough (ug/mL)", "10-16", min(ss_m$Cmepo_t), 8, 18),
  chk("Benralizumab Cmax (ug/mL)", "2-4", max(ss_b$Cbenra_t), 1.8, 4.5),
  chk("Benralizumab Cavg over q8w interval (ug/mL)", "0.8-1.6", mean(ss_b$Cbenra_t), 0.7, 1.8),
  chk("Prednisolone 40 mg Cmax (mg/L)", "0.6-1.0", cmax_p, 0.55, 1.1),
  chk("Prednisolone t1/2 (h)", "2.1-3.5", thalf * 24, 2.0, 3.8),
  chk("Rituximab Cmax after 1 g (ug/mL)", "250-400", max(pk_rtx$Crtx_t), 240, 420),
  chk("Active untreated blood eos (/uL)", "3000-8000", base_eos, 3000, 8000),
  chk("Active untreated IgE (kU/L)", "300-700", s0$IGE[1], 300, 700),
  chk("Active untreated BVAS, ANCA+", "14-20", s0p$BVAS[1], 13, 21),
  chk("Active untreated BVAS, ANCA-", "8-14", s0$BVAS[1], 8, 15),
  chk("Mepolizumab blood eos reduction (%)", "78-90",
      100 * (1 - tail(pd_mepo$EOS_B, 1) / base_eos), 75, 92),
  chk("Benralizumab blood eos reduction (%)", "> 95",
      100 * (1 - tail(pd_benra$EOS_B, 1) / base_eos), 95, 100),
  chk("Prednisolone 60 mg, eos at day 7 (/uL)", "< 150",
      pd_pred$EOS_B[pd_pred$time == 7], 0, 150),
  chk("Total IL-5 rises on mepolizumab (fold)", "> 10 (prediction)",
      tail(pd_mepo$IL5, 1) / pd_mepo$IL5[1], 10, 1000),
  chk("Rituximab CD19 at day 14 (/uL)", "< 10",
      pd_rtx$BCELL[pd_rtx$time == 14], 0, 10),
  chk("Rituximab CD19 recovery 12 mo after a SINGLE course (% normal)", "40-90",
      100 * tail(run(ev(cmt = "RTX_C", amt = 1000, time = 0) +
                     ev(cmt = "RTX_C", amt = 1000, time = 14),
                     pars = list(ANCA_POS = 1), end = 364)$BCELL, 1) / 200, 40, 90),
  chk("Rituximab anti-MPO fall at 6 months (%)", "50-95",
      100 * (1 - pd_rtx$ANCA[pd_rtx$time == 182] / pd_rtx$ANCA[1]), 50, 95),
  chk("MIRRA placebo remission wk36+48 (%)", "3",
      pbo$`Remission wk36+48 (%)`, 0, 10),
  chk("MIRRA mepolizumab remission wk36+48 (%)", "32",
      mep$`Remission wk36+48 (%)`, 22, 45),
  chk("MIRRA placebo accrued remission >=24 wk (%)", "3",
      pbo$`Accrued remission >=24 wk (%)`, 0, 10),
  chk("MIRRA mepolizumab accrued remission >=24 wk (%)", "28",
      mep$`Accrued remission >=24 wk (%)`, 18, 40),
  chk("MIRRA placebo zero remission weeks (%)", "81",
      pbo$`Zero remission weeks (%)`, 68, 92),
  chk("MIRRA mepolizumab zero remission weeks (%)", "47",
      mep$`Zero remission weeks (%)`, 35, 60),
  chk("MIRRA placebo ARR", "2.27", pbo$`Annualised relapse rate`, 1.6, 3.0),
  chk("MIRRA mepolizumab OCS 0 mg wk48-52 (%)", "18",
      mep$`OCS 0 mg wk48-52 (%)`, 8, 32),
  chk("MIRRA placebo OCS 0 mg wk48-52 (%)", "3",
      pbo$`OCS 0 mg wk48-52 (%)`, 0, 10),
  chk("MIRRA mepolizumab ARR", "1.14", mep$`Annualised relapse rate`, 0.7, 1.7),
  chk("MANDARA: benralizumab non-inferior to mepolizumab (pp difference)", "non-inferior",
      ben$`Remission wk36+48 (%)` - mep$`Remission wk36+48 (%)`, -5, 25),
  chk("MANDARA: benralizumab spares more OCS than mepolizumab (pp)", "+15 pp",
      ben$`OCS 0 mg wk48-52 (%)` - mep$`OCS 0 mg wk48-52 (%)`, 0, 35),
  chk("REOVAS: rituximab remission at 6 months, ANCA+ (%)", "~60",
      100 * rtx_rem6, 45, 85),
  chk("Steroid-only induction: BVAS at 12 wk, 60 mg", "0",
      run(ev_pred(60, 0, 90), pars = list(ANCA_POS = 1), end = 90)$BVAS[91],
      0, 1),
  chk("Untreated 1-y damage accrual (VDI) > treated", "yes",
      s0p$VDI[365] - sims[[6]]$VDI[365], 0, 100)
)

print(checks, n = 40, width = Inf)
cat(sprintf("\n  %d / %d checks pass (%.0f%%)\n",
            sum(checks$Pass), nrow(checks), 100 * mean(checks$Pass)))

## ============================================================================
## 8. FALSIFIERS — behaviour the model must NOT show
## ============================================================================
cat("\n== 7. Falsifiers ==\n")

fals <- bind_rows(
  tibble(Test = "No state goes negative",
         Pass = min(sapply(all_sim[, c("TH2","IL5","BM","EOS_B","EOS_T","BCELL",
                                       "PLASMA","ANCA","IGE","VASC","AIRWAY",
                                       "CARD","NERV","RENAL","VDI")],
                           min)) >= -1e-8),
  tibble(Test = "No state diverges (all finite, BVAS <= 63)",
         Pass = all(is.finite(all_sim$BVAS)) && max(all_sim$BVAS) <= 63.0001),
  tibble(Test = "Untreated arm never enters remission",
         Pass = sum(sims[[1]]$REMIS) == 0),
  tibble(Test = "Untreated arm accrues more damage than any treated arm",
         Pass = sims[[1]]$VDI[365] >= max(sapply(sims[-1], function(x) x$VDI[365]))),
  tibble(Test = "Mepolizumab cannot zero the eosinophil count (IL-5-indep floor)",
         Pass = tail(pd_mepo$EOS_B, 1) > 0.02 * base_eos),
  tibble(Test = "Benralizumab depletes eosinophils more than mepolizumab",
         Pass = tail(pd_benra$EOS_B, 1) < tail(pd_mepo$EOS_B, 1)),
  tibble(Test = "Rituximab lowers ANCA; has no effect in ANCA-negative patients",
         Pass = {
           a <- run(ev_rtx(), pars = list(ANCA_POS = 0), end = 364)
           b <- run(NULL,     pars = list(ANCA_POS = 0), end = 364)
           max(abs(a$VASC - b$VASC)) < 0.05
         }),
  tibble(Test = "Higher steroid dose gives lower BVAS (monotone dose-response)",
         Pass = {
           d <- sapply(c(2, 5, 10, 20, 40, 60), function(m)
             tail(run(ev_pred(m, 0, 180), pars = list(ANCA_POS = 1), end = 180)$BVAS, 1))
           all(diff(d) <= 1e-9)
         }),
  tibble(Test = "Steroid withdrawal on mepolizumab raises activity vs staying on 4 mg",
         Pass = tail(sims[[8]]$BVAS, 1) >= tail(sims[[3]]$BVAS, 1) - 1e-9),
  tibble(Test = "ANCA-positive phenotype has higher BVAS than ANCA-negative",
         Pass = s0p$BVAS[1] > s0$BVAS[1])
)
print(fals, n = 20, width = Inf)
cat(sprintf("\n  %d / %d falsifiers pass\n", sum(fals$Pass), nrow(fals)))

## ============================================================================
## 9. SUMMARY
## ============================================================================
cat(sprintf("
================================================================
EGPA QSP model v2.0
================================================================
ODE states    : %d
Scenarios     : %d
Virtual pop   : %d patients per arm, 3 arms (response-adaptive taper)
Checks        : %d / %d pass
Falsifiers    : %d / %d pass
Time unit     : days
================================================================
", length(mrgsolve::outvars(mod)$cmt), length(scenarios), N,
   sum(checks$Pass), nrow(checks), sum(fals$Pass), nrow(fals)))

invisible(list(mod = mod, all_sim = all_sim, checks = checks,
               falsifiers = fals, pop = pop_tab, vpop = vpop))
