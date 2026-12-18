# =============================================================================
# EGPA (eosinophilic granulomatosis with polyangiitis) QSP model - v2.0
#
#   source("egpa_mrgsolve_model.R")      # defines the model and helpers only
#   Rscript egpa_mrgsolve_model.R        # also runs the 12 demo scenarios
#
# v2.0 (2026-12-18) is a full rebuild of v1.0 (2026-06-19); see
# egpa_validation_report.md for what was wrong with v1.0 and how v2.0 was fitted.
#
# Time unit: day.  33 ODEs.
#
#   PK  mepolizumab (SC depot, central, peripheral)          3
#       benralizumab (SC depot, central, peripheral)         3
#       prednisone: daily dose state PDOSE (mg/d), plasma
#         prednisolone, effect site; relapse flag REL        4
#       cyclophosphamide (central)                           1
#       rituximab (central, peripheral)                      2
#   PD  Th2/ILC2 activity, total serum IL-5, two marrow eosinophil
#       maturation compartments, blood and tissue eosinophils, vasculitic
#       inflammation, airway/sinonasal inflammation, B-cell precursors,
#       circulating B cells, plasmablasts, MPO-ANCA, total IgE, neuropathy,
#       myocarditis, myocardial fibrosis, renal injury, cumulative GC dose,
#       exacerbation trigger, active-phase fraction                        20
#
# Key design choices
#   * The untreated patient is an exact steady state: every PD state is set in
#     $MAIN from the algebraic fixed point, so a no-drug run does not drift.
#   * Mepolizumab binds free IL-5 (quasi-equilibrium); the complex is cleared
#     slowly, so total IL-5 rises while free IL-5 falls.
#   * Benralizumab depletes IL-5Ra+ eosinophils by ADCC in marrow, blood and
#     tissue; it does not neutralise IL-5.
#   * Oral glucocorticoid is a daily-dose state that the model itself tapers
#     (ADAPT = 1): it tapers while BVAS is 0 and is raised to a rescue dose on
#     relapse, which reproduces the investigator-driven taper of MIRRA/MANDARA.
#   * BVAS (0-63) is a mapping of vasculitic + airway/sinonasal activity;
#     remission = BVAS 0 (BVAS < 1 in the continuous model) plus a GC limit.
#   * A virtual population (egpa_vpop) varies disease drive, GC sensitivity,
#     the IL-5-independent (IL-13/IgE) share of airway disease and ANCA status.
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

EGPA_CODE <- '
$PROB EGPA QSP v2.0 - 33 ODEs, time in days

$PARAM @annotated
// ---------------- mepolizumab PK (Smith 2011 Clin Pharmacokinet) ----------
KA_M   : 0.23   : SC absorption rate (1/d)
F_M    : 0.74   : SC bioavailability (64-75 %)
CL_M   : 0.22   : clearance (L/d) (0.064-0.163 mL/h/kg)
VC_M   : 3.3    : central volume (L)
VP_M   : 2.0    : peripheral volume (L)
Q_M    : 0.60   : intercompartmental clearance (L/d)
MW_M   : 149    : molecular weight (kDa)
KD_M   : 0.04   : functional dissociation constant for IL-5 (nM) - FIT
// ---------------- benralizumab PK (Yan 2019 Clin Pharmacokinet) -----------
KA_B   : 0.196  : SC absorption (1/d) (absorption t1/2 3.54 d)
F_B    : 0.589  : SC bioavailability
CL_B   : 0.291  : clearance (L/d)
VC_B   : 3.13   : central volume (L)
VP_B   : 2.52   : peripheral volume (L)
Q_B    : 0.60   : intercompartmental clearance (L/d) - assumed
EC50_B : 0.010  : IL-5Ra occupancy EC50 (ug/mL) - assumed
KADCC  : 12     : max ADCC kill rate of IL-5Ra+ eosinophils (1/d) - FIT
// ---------------- prednisone / prednisolone (Rose 1981) -------------------
F_P    : 0.80   : prednisone -> prednisolone availability
CL_P   : 240    : prednisolone clearance (L/d), linearised (~10 L/h)
V_P    : 45     : prednisolone volume (L)
KE0_P  : 1.0    : effect-site equilibration (1/d), genomic delay
EC50_G : 45     : GC potency, effect-site prednisolone (ng/mL) - VPOP
HG     : 1.0    : GC Hill coefficient
// ---------------- GC taper controller -------------------------------------
ADAPT  : 1      : 1 = BVAS-driven taper and rescue, 0 = fixed exponential taper
P_ENTRY: 0      : prednisone dose at time 0 (mg/d)
T_CTRL : 0      : time at which tapering/rescue starts (d)
T_HOLD : 0      : additional hold at full dose after T_CTRL (d)
T_BIO  : 1e9    : start of a 28-d stable-dose window (trial entry), no taper
K_TAPP : 0.015  : proportional taper rate (1/d)
R_TAP  : 0.05   : linear taper rate (mg/d per d)
P_RESC : 15     : rescue dose on relapse (mg/d)
K_ESC  : 0.5    : rate of dose escalation toward rescue (1/d)
B_REL  : 3      : BVAS that triggers a relapse
K_RON  : 2      : relapse flag on-rate (1/d)
K_ROFF : 0.15   : relapse flag off-rate while BVAS 0 (1/d)
P_FLOOR: 0      : lowest dose of a fixed taper (mg/d)
K_TAPX : 0.02   : fixed taper rate (1/d), ADAPT = 0
// ---------------- cyclophosphamide ----------------------------------------
CL_C   : 84     : clearance (L/d)
V_C    : 40     : volume (L)
KCYC   : 0.06   : lymphocyte kill per mg/L per d - FIT
// ---------------- rituximab ------------------------------------------------
CL_R   : 0.25   : clearance (L/d)
VC_R   : 3.1    : central volume (L)
VP_R   : 2.0    : peripheral volume (L)
Q_R    : 0.50   : intercompartmental clearance (L/d)
EC50_R : 0.002  : CD20 kill EC50 (ug/mL) - FIT to EGPA B-cell depletion
KRTX   : 20     : max B-cell kill rate (1/d)
// ---------------- disease drive / patient ---------------------------------
DZ     : 6      : Th2/ILC2 activation relative to healthy (active EGPA) - VPOP
ANCAPOS: 0      : 1 = MPO-ANCA positive phenotype
DA     : 1      : plasmablast drive of ANCA (relative)
CARD_S : 0      : myocardial susceptibility (0 = none, 1 = cardiac phenotype)
DMG_SS : 1      : 1 = start organ injury at its untreated steady state, 0 = at 0
KTRG   : 0.10   : decay of an exacerbation trigger (1/d) (infection, allergen)
FCHR   : 0.35   : chronic (post-induction) Th2 drive as a fraction of DZ - VPOP
K_PH   : 0.02   : resolution of the active phase per unit GC effect (1/d) - FIT
K_PHB  : 0.001  : resolution of the active phase with B-cell depletion (1/d)
K_PHC  : 0.5    : resolution of the active phase per unit cyclophosphamide kill
// ---------------- Th2 / IL-5 ----------------------------------------------
KTH    : 0.10   : Th2/ILC2 turnover (1/d)
F_BT   : 0.10   : share of Th2 drive that needs B-cell help
IL5_H  : 1.0    : healthy free serum IL-5 (pg/mL)
K5F    : 10     : free IL-5 elimination (1/d)
K5C    : 0.10   : mepolizumab-IL-5 complex elimination (1/d)
// ---------------- eosinophils ---------------------------------------------
F_IND  : 0.30   : IL-5-independent share of healthy eosinopoiesis - FIT
G5     : 1.8    : gain of eosinopoiesis on free IL-5 (power) - FIT
KTR    : 0.25   : marrow maturation transit rate, x2 compartments (1/d)
KB     : 0.92   : blood eosinophil egress (1/d) (t1/2 18 h)
EB_H   : 150    : healthy blood eosinophils (cells/uL)
KTA    : 0.25   : tissue eosinophil death rate (1/d)
A_S    : 0.30   : IL-5 tissue survival slope
A_R    : 0.50   : Th2 (eotaxin) recruitment exponent
// ---------------- GC effects (fraction or fold at full occupancy) ---------
IMX_T  : 0.60   : Th2/ILC2 drive inhibition
IMX_P  : 0.70   : marrow eosinopoiesis inhibition
IMX_B  : 3.0    : fold increase of blood eosinophil clearance
IMX_TA : 2.0    : fold increase of tissue eosinophil apoptosis
IMX_V  : 0.90   : vasculitic inflammation inhibition
IMX_A  : 0.80   : airway inflammation inhibition
IMX_PB : 0.30   : plasmablast inhibition
// ---------------- vasculitis / airway -------------------------------------
KV     : 0.15   : vasculitic inflammation rate constant (1/d)
X50V   : 8      : excess tissue eosinophils for half-max vasculitis
NV     : 2      : Hill coefficient
W_AN   : 0.6    : ANCA contribution to vasculitis (max)
K_AN   : 20     : ANCA half-effect (IU/mL)
K_PR   : 2      : excess Th2 activity for half-max neutrophil priming of ANCA injury
KA     : 0.20   : airway inflammation rate constant (1/d)
W_AE   : 0.6    : eosinophil-driven airway inflammation (max)
X50A   : 4      : excess tissue eosinophils for half-max airway effect
W_A13  : 0.35   : IL-5-independent (IL-13/IgE) airway inflammation (max) - VPOP
T13    : 3      : excess Th2 for half-max IL-13 airway effect
B_V    : 15     : BVAS points per unit vasculitic inflammation
B_A    : 8      : BVAS points per unit airway inflammation above threshold
AW_THR : 0.10   : airway inflammation that is scored as quiescent
// ---------------- B cells / ANCA / IgE ------------------------------------
B0     : 200    : healthy circulating B cells (cells/uL)
KBP    : 0.0004 : lumped B-cell compartment regeneration (1/d) - FIT (slow in AAV)
KBO    : 0.03   : circulating B-cell turnover (1/d)
F_PRE  : 0.9    : rituximab kill of CD20+ precursors relative to blood
KPB    : 0.25   : plasmablast turnover (1/d)
AN_SC  : 60     : ANCA titre at DA = 1 (IU/mL)
KAN    : 0.033  : ANCA (IgG) elimination (1/d)
IGE_H  : 50     : healthy total IgE (IU/mL)
KIGE   : 0.25   : IgE turnover (1/d)
// ---------------- organ injury --------------------------------------------
KN     : 0.002  : neuropathy accrual (1/d per unit vasculitis)
KNR    : 0.002  : neuropathy repair (1/d)
KM     : 0.05   : myocarditis accrual (1/d)
KMR    : 0.03   : myocarditis resolution (1/d)
KF     : 0.002  : fibrosis from myocarditis (1/d)
KRD    : 0.004  : renal injury accrual, ANCA+ (1/d per unit vasculitis)
KRDR   : 0.003  : renal recovery (1/d)
EGFR0  : 95     : baseline eGFR (mL/min/1.73 m2)
LVEF0  : 62     : baseline LVEF (%)
FEV10  : 85     : FEV1 % predicted with no airway inflammation

$CMT @annotated
MEPO_SC : mepolizumab SC depot (mg)
MEPO_C  : mepolizumab central (mg)
MEPO_P  : mepolizumab peripheral (mg)
BENRA_SC: benralizumab SC depot (mg)
BENRA_C : benralizumab central (mg)
BENRA_P : benralizumab peripheral (mg)
PDOSE   : daily prednisone dose (mg/d)
PRED    : plasma prednisolone (mg)
PRED_E  : prednisolone effect site (ng/mL)
REL     : relapse flag (0-1)
CYC     : cyclophosphamide (mg)
RTX_C   : rituximab central (mg)
RTX_P   : rituximab peripheral (mg)
TH2     : Th2/ILC2 activity (healthy = 1)
IL5T    : total serum IL-5, free + bound (pg/mL)
E1      : marrow eosinophil precursors (healthy = 1)
E2      : maturing IL-5Ra+ marrow eosinophils (healthy = 1)
EOSB    : blood eosinophils (cells/uL)
EOST    : tissue eosinophils (healthy = 1)
VASC    : vasculitic inflammation (0-1+)
AIRW    : airway/sinonasal inflammation (0-1)
BPRE    : CD20+ B-cell precursors (healthy = 1)
BC      : circulating B cells (cells/uL)
PB      : plasmablasts (relative)
ANCA    : MPO-ANCA (IU/mL)
IGE     : total IgE (IU/mL)
NEUR    : neuropathy damage (0-1)
MYO     : active myocarditis (0-1)
FIB     : myocardial fibrosis (0-1, irreversible)
RENAL   : renal injury (0-1)
GCUM    : cumulative prednisone (g)
TRG     : exacerbation trigger (fractional increase of Th2 drive)
PHASE   : active-phase fraction of the disease drive (1 = untreated active)

$GLOBAL
double hillx(double x, double x50, double n) {
  if (x <= 0) return 0.0;
  double xn = pow(x, n);
  return xn / (pow(x50, n) + xn);
}

$MAIN
// ---- untreated steady state (algebraic fixed point) ----------------------
double th2_ss  = DZ;
double s5_ss   = DZ;                                    // free IL-5 / healthy
double stim_ss = F_IND + (1 - F_IND) * pow(s5_ss, G5);
double surv_ss = 1 + A_S * (s5_ss - 1);
double recr_ss = pow(th2_ss, A_R);
double eost_ss = stim_ss * recr_ss * surv_ss;
double xs_ss   = eost_ss - 1; if (xs_ss < 0) xs_ss = 0;
double pb_ss   = ANCAPOS * DA;
double anca_ss = AN_SC * pb_ss;
double xt_ss   = th2_ss - 1; if (xt_ss < 0) xt_ss = 0;
double vasc_ss = hillx(xs_ss, X50V, NV) + ANCAPOS * W_AN * anca_ss / (anca_ss + K_AN) * xt_ss / (xt_ss + K_PR);
double airw_ss = W_AE * xs_ss / (X50A + xs_ss) + W_A13 * xt_ss / (T13 + xt_ss);
double nkn     = KN * vasc_ss;
double myd     = KM * CARD_S * hillx(xs_ss, X50V, 1.0);

TH2_0   = th2_ss;
IL5T_0  = IL5_H * th2_ss;
E1_0    = stim_ss;
E2_0    = stim_ss;
EOSB_0  = EB_H * stim_ss;
EOST_0  = eost_ss;
VASC_0  = vasc_ss;
AIRW_0  = airw_ss;
BPRE_0  = 1;
BC_0    = B0;
PB_0    = pb_ss;
ANCA_0  = anca_ss;
IGE_0   = IGE_H * pow(th2_ss, 0.8);
NEUR_0  = DMG_SS * nkn / (nkn + KNR);
MYO_0   = DMG_SS * myd / (myd + KMR);
RENAL_0 = DMG_SS * ANCAPOS * KRD * vasc_ss / (ANCAPOS * KRD * vasc_ss + KRDR + 1e-12);
PHASE_0 = 1;
PDOSE_0 = P_ENTRY;
PRED_0  = F_P * P_ENTRY / (CL_P / V_P);
PRED_E_0 = F_P * P_ENTRY / CL_P * 1000;

$ODE
// ---------------- PK -------------------------------------------------------
double Cm  = MEPO_C / VC_M;                 // ug/mL
double Cb  = BENRA_C / VC_B;                // ug/mL
double Cp  = PRED / V_P * 1000;             // ng/mL (daily-average equivalent)
double Cc  = CYC / V_C;                     // mg/L
double Cr  = RTX_C / VC_R;                  // ug/mL

dxdt_MEPO_SC = -KA_M * MEPO_SC;
dxdt_MEPO_C  = F_M * KA_M * MEPO_SC - CL_M * Cm - Q_M * Cm + Q_M * MEPO_P / VP_M;
dxdt_MEPO_P  = Q_M * Cm - Q_M * MEPO_P / VP_M;
dxdt_BENRA_SC = -KA_B * BENRA_SC;
dxdt_BENRA_C  = F_B * KA_B * BENRA_SC - CL_B * Cb - Q_B * Cb + Q_B * BENRA_P / VP_B;
dxdt_BENRA_P  = Q_B * Cb - Q_B * BENRA_P / VP_B;
dxdt_CYC   = -CL_C * Cc;
dxdt_RTX_C = -CL_R * Cr - Q_R * Cr + Q_R * RTX_P / VP_R;
dxdt_RTX_P =  Q_R * Cr - Q_R * RTX_P / VP_R;

// glucocorticoid
double pd = PDOSE; if (pd < 0) pd = 0;
dxdt_PRED   = F_P * pd - (CL_P / V_P) * PRED;
dxdt_PRED_E = KE0_P * (Cp - PRED_E);
double ce   = PRED_E; if (ce < 0) ce = 0;
double Egc  = hillx(ce, EC50_G, HG);

// drug effects
double f5   = 1.0 / (1.0 + Cm * 1000.0 / MW_M / KD_M);     // free IL-5 fraction
double Ob   = Cb / (Cb + EC50_B);                           // IL-5Ra occupancy
double kadc = KADCC * Ob;
double Or   = Cr / (Cr + EC50_R);
double kcy  = KCYC * Cc;

// ---------------- Th2 / IL-5 ----------------------------------------------
double bn   = BC / B0;
double help = 1 - F_BT + F_BT * (bn > 1 ? 1 : bn);
double trg = TRG > 0 ? TRG : 0;
dxdt_TRG  = -KTRG * TRG;
double ph = PHASE > 0 ? PHASE : 0;
double dzt = DZ * (FCHR + (1 - FCHR) * ph);
dxdt_PHASE = -(K_PH * Egc + K_PHB * (1 - (bn > 1 ? 1 : bn)) + K_PHC * kcy) * PHASE;
dxdt_TH2  = KTH * (dzt * (1 + trg) * help * (1 - IMX_T * Egc) - TH2) - kcy * TH2;
dxdt_IL5T = K5F * IL5_H * TH2 - (K5F * f5 + K5C * (1 - f5)) * IL5T;
double IL5F = f5 * IL5T;
double s5   = IL5F / IL5_H;

// ---------------- eosinophils ---------------------------------------------
double stim = F_IND + (1 - F_IND) * pow(s5 > 0 ? s5 : 0, G5);
dxdt_E1   = KTR * (stim * (1 - IMX_P * Egc) - E1);
dxdt_E2   = KTR * E1 - KTR * E2 - kadc * E2;
dxdt_EOSB = KB * EB_H * E2 - KB * (1 + IMX_B * Egc) * EOSB - kadc * EOSB;
double th2p = TH2 > 0 ? TH2 : 0;
double surv = 1 + A_S * (s5 - 1); if (surv < 0.2) surv = 0.2;
double recr = pow(th2p, A_R);
dxdt_EOST = KTA * (EOSB / EB_H) * recr - KTA * (1 + IMX_TA * Egc) * EOST / surv - kadc * EOST;

// ---------------- vasculitis / airway -------------------------------------
double xs = EOST - 1; if (xs < 0) xs = 0;
double an = ANCA > 0 ? ANCA : 0;
double xt = TH2 - 1; if (xt < 0) xt = 0;
double vt = hillx(xs, X50V, NV) + ANCAPOS * W_AN * an / (an + K_AN) * xt / (xt + K_PR);
dxdt_VASC = KV * (vt * (1 - IMX_V * Egc) - VASC);
double at = W_AE * xs / (X50A + xs) + W_A13 * xt / (T13 + xt);
dxdt_AIRW = KA * (at * (1 - IMX_A * Egc) - AIRW);

// ---------------- B cells / ANCA / IgE ------------------------------------
dxdt_BPRE = KBP * (1 - BPRE) - F_PRE * KRTX * Or * BPRE - kcy * BPRE;
dxdt_BC   = KBO * (B0 * BPRE - BC) - KRTX * Or * BC - kcy * BC;
dxdt_PB   = KPB * (ANCAPOS * DA * bn * (1 - IMX_PB * Egc) - PB) - kcy * PB;
dxdt_ANCA = KAN * (AN_SC * PB - ANCA);
dxdt_IGE  = KIGE * (IGE_H * pow(th2p, 0.8) * (0.4 + 0.6 * (bn > 1 ? 1 : bn)) - IGE);

// ---------------- organ injury --------------------------------------------
double vp = VASC > 0 ? VASC : 0;
dxdt_NEUR  = KN * vp * (1 - NEUR) - KNR * NEUR;
dxdt_MYO   = KM * CARD_S * hillx(xs, X50V, 1.0) * (1 - MYO) - KMR * MYO;
dxdt_FIB   = KF * MYO * (1 - FIB);
dxdt_RENAL = ANCAPOS * KRD * vp * (1 - RENAL) - KRDR * RENAL;
dxdt_GCUM  = pd / 1000.0;

// ---------------- BVAS and GC controller ----------------------------------
double aw_ex = AIRW - AW_THR; if (aw_ex < 0) aw_ex = 0;
double bvas  = B_V * vp + B_A * aw_ex / (1 - AW_THR);
double quiet = 1.0 / (1.0 + exp((bvas - 1.0) / 0.15));
double flare = 1.0 / (1.0 + exp(-(bvas - B_REL) / 0.3));
double on    = SOLVERTIME >= T_CTRL ? 1.0 : 0.0;
double run   = SOLVERTIME >= T_CTRL + T_HOLD ? 1.0 : 0.0;
if (SOLVERTIME >= T_BIO && SOLVERTIME < T_BIO + 28) run = 0.0;
dxdt_REL = on * ADAPT * (K_RON * flare * (1 - REL) - K_ROFF * quiet * REL);
double r = REL; if (r < 0) r = 0; if (r > 1) r = 1;
if (ADAPT > 0.5) {
  double esc = P_RESC - pd; if (esc < 0) esc = 0;
  dxdt_PDOSE = on * (K_ESC * r * esc
               - run * quiet * (1 - r) * (K_TAPP * pd + R_TAP) * pd / (pd + 0.25));
} else {
  dxdt_PDOSE = run * (-K_TAPX * (pd - P_FLOOR));
  if (pd <= P_FLOOR) dxdt_PDOSE = 0;
}

$TABLE
double CM_ugmL  = MEPO_C / VC_M;
double CB_ugmL  = BENRA_C / VC_B;
double CR_ugmL  = RTX_C / VC_R;
double PRED_ngmL = PRED / V_P * 1000;
double f5t   = 1.0 / (1.0 + CM_ugmL * 1000.0 / MW_M / KD_M);
double IL5_FREE = f5t * IL5T;
double xs_t  = EOST - 1; if (xs_t < 0) xs_t = 0;
double aw_t  = AIRW - AW_THR; if (aw_t < 0) aw_t = 0;
double BVAS  = B_V * (VASC > 0 ? VASC : 0) + B_A * aw_t / (1 - AW_THR);
if (BVAS > 63) BVAS = 63;
double EGFR  = EGFR0 * (1 - RENAL);
double LVEF  = LVEF0 * (1 - 0.30 * MYO - 0.50 * FIB);
double FEV1  = FEV10 * (1 - 0.35 * AIRW);
double NIS   = 100 * NEUR;                  // neuropathy impairment, % of max
double VDI   = 3 * NEUR + 2 * FIB + 2 * RENAL + (GCUM > 10 ? 1 : 0) + (GCUM > 20 ? 1 : 0);
double PDOSE_mg = PDOSE > 0 ? PDOSE : 0;

$CAPTURE CM_ugmL CB_ugmL CR_ugmL PRED_ngmL IL5_FREE BVAS EGFR LVEF FEV1 NIS VDI PDOSE_mg
'

# -----------------------------------------------------------------------------
# Model builder
# -----------------------------------------------------------------------------
egpa_model <- function(...) {
  m <- mcode_cache("egpa_qsp_v2", EGPA_CODE, quiet = TRUE,
                   soloc = file.path(tempdir(), "egpa_v2_so"))
  m <- update(m, atol = 1e-10, rtol = 1e-8, maxsteps = 200000)
  if (length(list(...))) m <- param(m, ...)
  m
}

# -----------------------------------------------------------------------------
# Dosing helpers (time in days)
# -----------------------------------------------------------------------------
dose_mepo  <- function(mg = 300, start = 0, n = 13, tau = 28)
  ev(cmt = "MEPO_SC", amt = mg, time = start, ii = tau, addl = n - 1)
dose_benra <- function(mg = 30, start = 0, n = 13, tau = 28)
  ev(cmt = "BENRA_SC", amt = mg, time = start, ii = tau, addl = n - 1)
dose_benra_asthma <- function(start = 0, n_total = 8)   # q4w x3 then q8w
  c(ev(cmt = "BENRA_SC", amt = 30, time = start, ii = 28, addl = 2),
    ev(cmt = "BENRA_SC", amt = 30, time = start + 84, ii = 56, addl = n_total - 4))
dose_rtx   <- function(start = 0, mg = 1000)            # 1 g d0 + d14
  ev(cmt = "RTX_C", amt = mg, time = start, ii = 14, addl = 1)
dose_cyc   <- function(start = 0, mg = 1050, n = 6)     # 15 mg/kg (70 kg) pulses
  c(ev(cmt = "CYC", amt = mg, time = start, ii = 14, addl = 2),
    ev(cmt = "CYC", amt = mg, time = start + 42, ii = 21, addl = n - 4))

# Patient phenotypes (parameter sets)
PHENOTYPES <- list(
  "Active EGPA, ANCA-negative (reference)" = list(DZ = 6, ANCAPOS = 0, CARD_S = 0),
  "Active EGPA, MPO-ANCA-positive"         = list(DZ = 6, ANCAPOS = 1, DA = 1, CARD_S = 0),
  "Active EGPA with eosinophilic myocarditis" = list(DZ = 7, ANCAPOS = 0, CARD_S = 1),
  "Mild (asthma-predominant) EGPA"         = list(DZ = 4, ANCAPOS = 0, CARD_S = 0, W_A13 = 0.5),
  "Severe hypereosinophilic EGPA"          = list(DZ = 9, ANCAPOS = 0, CARD_S = 0.5)
)

# Treatment scenarios: induction of newly diagnosed / active disease (time 0 =
# start of treatment). Each returns list(param = ..., ev = ...).
SCENARIOS <- list(
  "1. Untreated (natural course)" =
    list(param = list(P_ENTRY = 0, ADAPT = 0), ev = NULL),
  "2. Prednisone 1 mg/kg, adaptive taper" =
    list(param = list(P_ENTRY = 60, T_HOLD = 21), ev = NULL),
  "3. Prednisone, fixed taper to 5 mg (no relapse rescue)" =
    list(param = list(P_ENTRY = 60, T_HOLD = 21, ADAPT = 0, P_FLOOR = 5, K_TAPX = 0.02), ev = NULL),
  "4. Prednisone + mepolizumab 300 mg q4w" =
    list(param = list(P_ENTRY = 60, T_HOLD = 21), ev = "mepo300"),
  "5. Prednisone + mepolizumab 100 mg q4w" =
    list(param = list(P_ENTRY = 60, T_HOLD = 21), ev = "mepo100"),
  "6. Prednisone + benralizumab 30 mg q4w" =
    list(param = list(P_ENTRY = 60, T_HOLD = 21), ev = "benra"),
  "7. Prednisone + rituximab 1 g x2" =
    list(param = list(P_ENTRY = 60, T_HOLD = 21), ev = "rtx"),
  "8. Prednisone + cyclophosphamide x6 pulses" =
    list(param = list(P_ENTRY = 60, T_HOLD = 21), ev = "cyc"),
  "9. Cyclophosphamide then mepolizumab maintenance" =
    list(param = list(P_ENTRY = 60, T_HOLD = 21), ev = "cyc+mepo"),
  "10. Rituximab + mepolizumab" =
    list(param = list(P_ENTRY = 60, T_HOLD = 21), ev = "rtx+mepo"),
  "11. Mepolizumab stopped at week 52" =
    list(param = list(P_ENTRY = 60, T_HOLD = 21), ev = "mepo_stop"),
  "12. Benralizumab without glucocorticoid" =
    list(param = list(P_ENTRY = 0), ev = "benra")
)

scenario_events <- function(key, start = 0) {
  if (is.null(key)) return(NULL)
  switch(key,
    mepo300   = dose_mepo(300, start, n = 40),
    mepo100   = dose_mepo(100, start, n = 40),
    benra     = dose_benra(30, start, n = 40),
    rtx       = dose_rtx(start),
    cyc       = dose_cyc(start),
    "cyc+mepo" = c(dose_cyc(start), dose_mepo(300, start + 168, n = 34)),
    "rtx+mepo" = c(dose_rtx(start), dose_mepo(300, start, n = 40)),
    mepo_stop = dose_mepo(300, start, n = 13),
    stop("unknown dosing key ", key))
}

# Run one scenario for one phenotype. Returns a data.frame (time in days).
run_scenario <- function(mod, sc, days = 728, pheno = list(), extra = list(), delta = 1) {
  p <- modifyList(modifyList(pheno, sc$param), extra)
  m <- do.call(param, c(list(mod), p))
  e <- scenario_events(sc$ev, start = 0)
  out <- if (is.null(e)) mrgsim_df(m, end = days, delta = delta)
         else mrgsim_df(m, events = as.ev(e), end = days, delta = delta)
  out
}

tail_mean <- function(o, col, t1, t0 = t1 - 28) mean(o[[col]][o$time > t0 & o$time <= t1])

# -----------------------------------------------------------------------------
# Virtual population for relapsing/refractory EGPA (MIRRA / MANDARA design)
#   Parameters were fitted to the MIRRA primary end point (see report).
# -----------------------------------------------------------------------------
VPOP_PAR <- list(dz_med = 6.0, dz_cv = 0.40, ec50_med = 40, ec50_cv = 0.50,
                 a13_med = 0.45, a13_cv = 0.50, p_anca = 0.31,
                 fchr_med = 0.30, fchr_cv = 0.6, trig_shape = 1)

# Source population of newly diagnosed, active EGPA (31 % MPO-ANCA+, Comarmond 2013)
egpa_vpop <- function(n = 1000, seed = 20261218, vp = VPOP_PAR) {
  set.seed(seed)
  ln <- function(med, cv) med * exp(rnorm(n, 0, sqrt(log(1 + cv^2))))
  data.frame(ID = seq_len(n),
             DZ = ln(vp$dz_med, vp$dz_cv),
             EC50_G = ln(vp$ec50_med, vp$ec50_cv),
             W_A13 = pmin(ln(vp$a13_med, vp$a13_cv), 0.9),
             FCHR = pmin(ln(vp$fchr_med, vp$fchr_cv), 1),
             TMULT = rgamma(n, shape = vp$trig_shape, rate = vp$trig_shape),
             ANCAPOS = rbinom(n, 1, vp$p_anca))
}

# Exacerbation triggers (viral infection, allergen exposure, ...): a Poisson
# process per patient; each trigger raises the Th2/ILC2 drive by A_TRG and
# decays with KTRG. Returns a data.frame of dosing records into TRG.
trigger_events <- function(ids, t_end, rate_yr = 3, amp = 1, seed = 1, mult = rep(1, length(ids))) {
  set.seed(seed)
  do.call(rbind, lapply(seq_along(ids), function(k) {
    i <- ids[k]
    n <- rpois(1, rate_yr * mult[k] * t_end / 365)
    if (n == 0) return(NULL)
    data.frame(ID = i, time = sort(runif(n, 0, t_end)), amt = amp * exp(rnorm(n, 0, 0.4)),
               cmt = "TRG", evid = 1, ii = 0, addl = 0)
  }))
}

# Expand an mrgsolve event object to a data.frame for every ID
ev_for_ids <- function(e, ids) {
  if (is.null(e)) return(NULL)
  d <- as.data.frame(as.ev(e))
  d <- d[, intersect(c("time", "amt", "cmt", "evid", "ii", "addl"), names(d))]
  do.call(rbind, lapply(ids, function(i) cbind(ID = i, d)))
}

TRIG_PAR <- list(rate_yr = 4, amp = 0.6)

run_pop <- function(m, pop, drug, t_end, tg, trig = TRIG_PAR, seed = 7) {
  # a zero-amount record for every ID keeps patients without any event in the run
  ev0 <- data.frame(ID = pop$ID, time = 0, amt = 0, cmt = "TRG", evid = 1, ii = 0, addl = 0)
  ev <- rbind(ev0, ev_for_ids(drug, pop$ID),
              if (trig$rate_yr > 0) trigger_events(pop$ID, t_end, trig$rate_yr, trig$amp, seed,
                                                   if (is.null(pop$TMULT)) rep(1, nrow(pop)) else pop$TMULT))
  ev$cmt <- as.character(ev$cmt)
  ev <- ev[order(ev$ID, ev$time), ]
  mrgsim_df(m, data = ev, idata = pop, tgrid = tg)
}

# Simulate a 52-week relapsing/refractory trial arm (MIRRA / MANDARA design).
# Every patient of the source population starts untreated and active, receives
# prednisone 1 mg/kg with the BVAS-driven taper for `pre` days (standard care),
# and is eligible if still on 7.5-50 mg/d at that point (relapsing/refractory).
# The biologic starts at `pre`; the dose is held stable for 4 weeks and then the
# taper resumes. Returns the post-entry rows for eligible patients only.
#   arm: "placebo", "mepo300", "mepo100", "benra"
sim_trial <- function(mod, pop, arm = "placebo", pre = 365, weeks = 52, trig = TRIG_PAR) {
  m <- param(mod, T_CTRL = 0, T_HOLD = 21, T_BIO = pre, DMG_SS = 0)
  idat <- pop; idat$P_ENTRY <- 60
  e <- switch(arm,
    placebo = NULL,
    mepo300 = dose_mepo(300, pre, n = 13),
    mepo100 = dose_mepo(100, pre, n = 13),
    benra   = dose_benra(30, pre, n = 13))
  tg <- c(seq(0, pre - 1, by = 7), pre + seq(0, weeks * 7, by = 1))
  o <- run_pop(m, idat, e, pre + weeks * 7, tg, trig)
  o <- o[o$time >= pre, ]
  o <- o[!duplicated(o[, c("ID", "time")], fromLast = TRUE), ]
  o$day <- o$time - pre
  elig <- o$ID[o$day == 0 & o$PDOSE_mg >= 7.5 & o$PDOSE_mg <= 50]
  o[o$ID %in% elig, ]
}

# Trial end points per patient (MIRRA definitions; GC limit configurable)
trial_endpoints <- function(o, gc_lim = 4) {
  o$rem <- o$BVAS < 1 & o$PDOSE_mg <= gc_lim + 1e-9
  o %>% group_by(ID) %>% summarise(
    rem36_48 = rem[which.min(abs(day - 252))] & rem[which.min(abs(day - 336))],
    accrued_wk = sum(rem[day >= 1]) / 7,
    any_rem = any(rem[day >= 1]),
    relapses = sum(diff(REL > 0.5) == 1),
    gc_48_52 = mean(PDOSE_mg[day > 336 & day <= 364]),
    gc_zero = mean(PDOSE_mg[day > 336 & day <= 364]) < 0.5,
    eos52 = EOSB[which.min(abs(day - 364))],
    eos0 = EOSB[which.min(abs(day - 0))],
    .groups = "drop")
}

summarise_trial <- function(ep) {
  c(rem36_48 = 100 * mean(ep$rem36_48),
    accrued24 = 100 * mean(ep$accrued_wk >= 24),
    no_rem = 100 * mean(!ep$any_rem),
    arr = mean(ep$relapses),
    gc_le4 = 100 * mean(ep$gc_48_52 <= 4),
    gc_zero = 100 * mean(ep$gc_zero),
    eos0 = mean(ep$eos0), eos52 = mean(ep$eos52))
}

# Induction trial for newly diagnosed/relapsing active EGPA (REOVAS / CHUSPAN):
# untreated active disease at time 0, prednisone 1 mg/kg for 3 weeks, then the
# BVAS-driven taper.
sim_induction <- function(mod, pop, arm = "gc", days = 360, trig = TRIG_PAR) {
  m <- param(mod, T_CTRL = 0, T_HOLD = 21, DMG_SS = 0)
  idat <- pop; idat$P_ENTRY <- 60
  e <- switch(arm, gc = NULL, rtx = dose_rtx(0), cyc = dose_cyc(0),
              mepo = dose_mepo(300, 0, n = 13))
  o <- run_pop(m, idat, e, days, seq(0, days, by = 1), trig)
  o[!duplicated(o[, c("ID", "time")], fromLast = TRUE), ]
}

induction_endpoints <- function(o) {
  o %>% group_by(ID) %>% summarise(
    rem180 = BVAS[time == 180] < 1 & PDOSE_mg[time == 180] <= 7.5,
    rem360 = BVAS[time == 360] < 1 & PDOSE_mg[time == 360] <= 7.5,
    anyrem = any(BVAS[time <= 180] < 1),
    relapse = any(diff(REL[time >= 42] > 0.5) == 1),
    gc_mean = mean(PDOSE_mg), .groups = "drop")
}

# -----------------------------------------------------------------------------
# Demo: run all scenarios for the reference phenotype
# -----------------------------------------------------------------------------
if (sys.nframe() == 0L) {
  mod <- egpa_model()
  res <- lapply(names(SCENARIOS), function(nm) {
    o <- run_scenario(mod, SCENARIOS[[nm]], 728, pheno = PHENOTYPES[[1]], delta = 7)
    w <- o[o$time == 364, ]
    data.frame(scenario = nm, EOS_wk52 = round(w$EOSB), BVAS_wk52 = round(w$BVAS, 1),
               pred_mg_wk52 = round(w$PDOSE_mg, 1), GC_cum_g_yr1 = round(w$GCUM, 1),
               FEV1 = round(w$FEV1, 1), B_cells = round(w$BC))
  })
  print(do.call(rbind, res), row.names = FALSE)
}
