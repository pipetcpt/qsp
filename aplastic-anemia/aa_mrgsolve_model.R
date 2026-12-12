# =============================================================================
#  Acquired Aplastic Anemia (AA/SAA) — QSP model, v2 (2026-12-12)
#  재생불량성 빈혈 — 정량적 시스템 약리학 모델 v2
#
#  source("aa_mrgsolve_model.R") defines AA_MODEL_CODE and aa_model().
#  Scenarios, virtual populations and every README number live in aa_sim.R;
#  the checks are in aa_validation.R (output: aa_validation_output.txt).
#
#  TIME UNIT: DAYS everywhere (every rate constant is per day).
#  Amounts: mg.  Concentrations: ATG mg/L, cyclosporine ng/mL (whole blood),
#  eltrombopag ug/mL (= mg/L), danazol ng/mL.
#
#  Structure (26 ODE states)
#   PK (9)     hATG/rATG (IV, 2-cmt); cyclosporine (oral, 1-cmt);
#              eltrombopag (oral, 2-cmt); danazol (oral, 1-cmt).
#   Immune (3) TEFF autoreactive effector T-cell activity (1 = the activity of
#              an average untreated SAA patient), TREG, IFNG.
#   Marrow (9) HSC (% of normal), erythroid progenitors, reticulocytes,
#              circulating red cells, granulocytic progenitors, neutrophils,
#              megakaryocytes, platelets, marrow cellularity.
#   Clone (2)  PNH (GPI-deficient fraction), CEV (cumulative probability of
#              clonal evolution to an abnormal karyotype / MDS).
#   Outcome(3) SURV (probability alive), CUMRBC and CUMPLT (transfused units).
#
#  Core mechanism.  The stem-cell pool is logistic with an immune death term,
#      dHSC/dt = r * HSC * (1 - HSC/100) - KILL * HSC,
#  so an untreated patient sits at the exact fixed point
#      HSC* = 100 * (1 - KILL/r).
#  This is why the two drug classes are not interchangeable: immunosuppression
#  (ATG, cyclosporine) lowers KILL, while eltrombopag raises r, because it
#  engages c-MPL at a site that IFN-gamma does not occlude (Alvarado 2019),
#  and danazol raises r slightly (telomere support).  Residual stem-cell
#  failure, response, relapse after cyclosporine withdrawal, and the
#  eltrombopag-monotherapy response in refractory disease all follow from that
#  one relation instead of from hard-coded response rates.
#
#  The untreated patient is an exact steady state: the immune kill rate is
#  derived inside the model from the presenting stem-cell pool, and every
#  initial condition is computed from the parameters, so a run with no drug
#  is flat.
#
#  Calibration sources (full citations and PMIDs in aa_references.md,
#  numerical results in aa_validation_output.txt):
#   PK   eltrombopag Gibiansky 2011 (CL/F 0.668 L/h, Vc/F 8.76 L, Vp/F 11.3 L,
#        Q/F 0.399 L/h; East Asian CL/F -33 %); cyclosporine Neoral label and
#        the 150-250 ng/mL trough target; ATGAM and Thymoglobulin labels,
#        Regan 2001 (active versus total ATG), Pool 2026 (lymphocyte-binding
#        ATGAM exposure and recovery).
#   PD   Zoumbos 1985, Sloand 2002 (IFN-gamma), Solomou 2007 and Kordasti 2016
#        (Treg deficiency), Alvarado 2019 (eltrombopag versus IFN-gamma),
#        Hanson & Slichter 1985 (platelet lifespan 10.5 d plus a fixed
#        requirement of 7.1 x 10^9/L/day).
#   Trials  Champlin 1983 (ATG versus supportive care), Rosenfeld 2003,
#        Scheinberg 2011 (hATG versus rATG), Scheinberg 2014 (relapse on a
#        cyclosporine taper), Olnes 2012 and Winkler 2019 (eltrombopag
#        monotherapy in refractory disease), Townsley 2017 (IST plus
#        eltrombopag), RACE / Peffault de Latour 2022, Townsley 2016
#        (danazol), Yoshizato 2015 (clonal haematopoiesis), Sugimori 2006
#        (PNH clone and response).
#  Parameters that could not be identified from data are labelled ASSUMPTION.
# =============================================================================

AA_MODEL_CODE <- '
$PROB Acquired aplastic anemia QSP model v2 (time in days)

$SET end = 730, delta = 1, rtol = 1e-10, atol = 1e-12, maxsteps = 1000000

$PARAM @annotated
WT       : 70   : body weight (kg)
HGB_N    : 15.0 : normal haemoglobin for this patient (g/dL)
ANC_N    : 3.0  : normal absolute neutrophil count (10^9/L)
PLT_N    : 250  : normal platelet count (10^9/L)
ARC_N    : 60   : normal absolute reticulocyte count (10^9/L)
CELL_N   : 50   : normal marrow cellularity for age (%)
AGE      : 30   : age (y, descriptive)

HSC_PRES : 13.5 : stem-cell pool at presentation (% of normal); the immune kill rate is derived from it so t = 0 is an exact fixed point
TEFF0    : 1.0  : autoreactive effector T-cell activity at presentation (1 = average untreated SAA)
TMAX     : 1.6  : maximum effector T-cell activity
KT_D     : 0.02 : autoreactive memory/effector T-cell loss rate (1/d) - these clones are long-lived, so the pool regrows over months, not days
KT_SRC   : 0.0004 : antigen-driven effector T-cell source (activity/d) - depletion alone cannot cure the clone
TREG50   : 1.0  : Treg activity for half-maximal suppression of effector proliferation
TREG_H   : 4.0  : Hill coefficient of Treg suppression - with the IFN-gamma/Treg loop this makes the immune system bistable (active autoimmunity vs restored tolerance)
KR_P     : 0.004 : Treg production (activity/d)
KR_D     : 0.02 : Treg loss rate (1/d) - Treg reconstitution after lymphodepletion takes weeks to months; whether Treg recover before the autoreactive clone regrows decides remission versus relapse
TREG_REB : 8.0  : Treg production released when the Th1/IFN-gamma milieu subsides; Treg at presentation = KR_P*(1+TREG_REB/2)/KR_D (deficient, Solomou 2007), after successful IST ~1.8x that (Kordasti 2016)
KI_PROD  : 540  : IFN-gamma production (pg/mL/d per activity unit)
KI_CL    : 12   : IFN-gamma clearance (1/d, t1/2 ~1.4 h)
IFNG_REF : 45   : IFN-gamma of an average untreated SAA patient (pg/mL)

R_SELF   : 0.0045 : stem-cell self-renewal rate (1/d) ASSUMPTION fitted to the RACE response rates and median time to first response
TREG_PRO : 0.30  : maximum fractional protection of stem cells by Treg
TREGK    : 1.0   : Treg activity for half-maximal protection
HSC_FLOOR: 0.20  : lowest stem-cell pool the model allows (% of normal)

KE_OUT   : 0.14 : erythroid progenitor maturation (1/d, ~7 d transit)
W_E      : 0.45 : IFN-gamma suppression weight on erythroid progenitors
KRET     : 1.0  : reticulocyte maturation to red cells (1/d)
KRBC     : 0.00833 : red cell loss (1/d, 120-day lifespan)
KG_OUT   : 0.15 : granulocytic progenitor maturation (1/d)
W_G      : 0.35 : IFN-gamma suppression weight on granulocytic progenitors
KANC     : 2.38 : neutrophil disappearance (1/d, t1/2 ~7 h)
KMK_OUT  : 0.20 : megakaryocyte maturation (1/d)
W_M      : 0.40 : IFN-gamma suppression weight on megakaryocytes
PLT_LS   : 10.5 : maximum platelet lifespan (d; Hanson 1985)
PLT_FIX  : 7.1  : fixed platelet requirement (10^9/L/d; Hanson 1985)
PLT_FIXK : 5.0  : platelet count for half the fixed requirement (10^9/L)
EPO_MAXF : 2.5  : maximum fold increase of erythroid drive by EPO
EPO_K    : 0.30 : relative haemoglobin deficit for half-maximal EPO drive
KBM      : 0.10 : marrow cellularity equilibration (1/d)
BM_POW   : 0.70 : exponent linking stem-cell pool to cellularity

ATG_V    : 7.0  : ATG central (plasma) volume (L)
ATG_VP   : 10.0 : ATG peripheral (interstitial) volume (L)
ATG_Q    : 1.0  : ATG intercompartmental clearance (L/d)
ATG_T12  : 5.7  : ATG elimination half-life (d; ATGAM ~5.7, Thymoglobulin ~4)
ATG_EMAX : 3.0  : maximum effector T-cell killing rate (1/d)
ATG_EC50 : 20.0 : ATG for half-maximal T-cell killing (mg/L); set so that profound lymphodepletion lasts about a month (rabbit ATG is far more potent per mg)
ATG_HILL : 1.5  : Hill coefficient for ATG depletion
ATG_TSEL : 0.60 : Treg killing relative to effector killing (horse ATG spares Treg; rabbit ATG does not - Scheinberg 2011, Pool 2026)

CSA_KA   : 12.0 : cyclosporine absorption rate (1/d)
CSA_CLF  : 1680 : cyclosporine apparent clearance (L/d = 70 L/h)
CSA_VF   : 1000 : cyclosporine apparent volume (L)
CSA_EMAX : 0.80 : maximum inhibition of effector T-cell proliferation
CSA_EC50 : 120  : whole-blood cyclosporine for half-maximal inhibition (ng/mL)

EPG_KA   : 7.2  : eltrombopag absorption rate (1/d)
EPG_CLF  : 16.0 : eltrombopag apparent clearance (L/d; Gibiansky 2011, 0.668 L/h)
EPG_VC   : 8.76 : eltrombopag central volume (L)
EPG_VP   : 11.3 : eltrombopag peripheral volume (L)
EPG_Q    : 9.6  : eltrombopag intercompartmental clearance (L/d)
EPG_EMAX : 1.00 : maximum fractional c-MPL engagement
EPG_EC50 : 5.0  : eltrombopag for half-maximal c-MPL effect (ug/mL)
EPG_SELF : 1.50 : fractional increase of stem-cell self-renewal at full c-MPL effect (calibrated to the RACE 6-month overall response and median time to response)
EPG_MK   : 3.00 : fractional increase of megakaryocyte output at full c-MPL effect (TPO-mimetic; calibrated to the median platelet increment in Olnes 2012)

DAN_KA   : 6.0  : danazol absorption rate (1/d)
DAN_CLF  : 1440 : danazol apparent clearance (L/d)
DAN_VF   : 1000 : danazol apparent volume (L)
DAN_EMAX : 0.50 : maximum fractional increase of stem-cell self-renewal (Townsley 2016)
DAN_EC50 : 300  : danazol for half-maximal effect (ng/mL)

K_PNH    : 0.004 : PNH clone expansion rate under immune attack (1/d)
PNH_MAX  : 0.60  : maximum PNH clone fraction
PNH_PRES : 0.0   : PNH clone at presentation (fraction)
CEV_BASE : 0.000015 : baseline hazard of clonal evolution (1/d) ASSUMPTION fitted to Yoshizato 2015 (~15 % by 10 years)
CEV_HSC  : 0.00004 : extra hazard at an empty marrow (1/d)
CEV_EPG  : 0.00030 : extra hazard at full eltrombopag exposure (1/d; Winkler 2019: 19 % karyotypic evolution, most within 6 months)

H_INF    : 1.10 : maximum infection hazard at ANC 0 (1/y)
H_INF50  : 0.30 : ANC for half the infection hazard (10^9/L)
H_BLD    : 0.58 : maximum bleeding hazard at platelets 0 (1/y)
H_BLD50  : 8.0  : platelet count for half the bleeding hazard (10^9/L)
H_BASE   : 0.012 : background mortality (1/y)
HINF_ATG : 2.0  : extra infection hazard while ATG lymphodepletion is maximal (fold); rabbit ATG depletes longer, which is the trial-observed excess of infection deaths (Scheinberg 2011)
SUPPORT  : 1.0  : quality of transfusion and antimicrobial support (1 = modern, 0 = none); modern support removes 75 % of the count-driven hazard
TX_HGB   : 7.5  : haemoglobin transfusion threshold (g/dL)
TX_PLT   : 10.0 : platelet transfusion threshold (10^9/L)
TX_HGB_U : 1.0  : haemoglobin rise per red-cell unit (g/dL)
TX_PLT_U : 25.0 : platelet rise per platelet unit (10^9/L)
KTX_R    : 0.50 : red-cell transfusion controller gain (1/d)
KTX_P    : 1.00 : platelet transfusion controller gain (1/d)

$CMT @annotated
ATG_C  : ATG central (mg)
ATG_P  : ATG peripheral (mg)
CSA_G  : cyclosporine gut (mg)
CSA_C  : cyclosporine central (mg)
EPG_G  : eltrombopag gut (mg)
EPG_C  : eltrombopag central (mg)
EPG_P  : eltrombopag peripheral (mg)
DAN_G  : danazol gut (mg)
DAN_C  : danazol central (mg)
TEFF   : autoreactive effector T-cell activity
TREG   : regulatory T-cell activity
IFNG   : IFN-gamma (pg/mL)
HSC    : haematopoietic stem cell pool (% of normal)
PE     : erythroid progenitors (% of normal)
RET    : reticulocytes (% of normal)
RBC    : circulating red cell mass (% of normal)
PG     : granulocytic progenitors (% of normal)
ANCP   : circulating neutrophils (% of normal)
MK     : megakaryocytes (% of normal)
PLT    : platelets (10^9/L)
BM     : marrow cellularity (%)
PNH    : PNH (GPI-deficient) clone fraction
CEV    : cumulative probability of clonal evolution
SURV   : probability alive
CUMRBC : cumulative red-cell units
CUMPLT : cumulative platelet units

$GLOBAL
#define HSC_SAFE (HSC > HSC_FLOOR ? HSC : HSC_FLOOR)

namespace { double KKILL = 0.0; double KTP = 0.0; }

// EPO drive as a function of haemoglobin (quasi-steady)
double epo_drive(double hgb, double hgbn, double emaxf, double k) {
  double def = 1.0 - hgb / hgbn;
  if (def < 0.0) def = 0.0;
  return 1.0 + emaxf * def / (k + def);
}

// platelet count that balances a given production rate
//   prod = PLT/ls + fx*PLT/(PLT+k)        (Hanson & Slichter 1985)
double plt_ss(double prod, double ls, double fx, double k) {
  double b = k + fx * ls - prod * ls;
  return 0.5 * (-b + sqrt(b * b + 4.0 * prod * ls * k));
}

$MAIN
// ---------------------------------------------------------------------------
// The immune kill rate and the effector proliferation rate are derived from
// the presenting state, so a patient given nothing does not move.
// ---------------------------------------------------------------------------
double treg_ss = KR_P * (1.0 + TREG_REB / 2.0) / KR_D;
double ifng_ss = KI_PROD * TEFF0 / KI_CL;
double ifu_ss  = ifng_ss / IFNG_REF;
double prot_ss = 1.0 - TREG_PRO * treg_ss / (treg_ss + TREGK);

double hsc_ss = HSC_PRES;
if (hsc_ss < HSC_FLOOR) hsc_ss = HSC_FLOOR;
if (hsc_ss > 100.0)     hsc_ss = 100.0;

KKILL = (ifu_ss > 1e-9 && prot_ss > 1e-9)
  ? R_SELF * (1.0 - hsc_ss / 100.0) / (ifu_ss * prot_ss) : 0.0;

KTP = (TEFF0 > 1e-9 && TEFF0 < TMAX)
  ? ((KT_D * TEFF0 - KT_SRC) * (1.0 + pow(treg_ss / TREG50, TREG_H))) /
    (TEFF0 * (1.0 - TEFF0 / TMAX))
  : 0.0;
if (KTP < 0.0) KTP = 0.0;

if (NEWIND <= 1) {
  // Erythron and platelets are implicit (EPO feedback and the transfusion
  // controller both depend on the count), so both are solved by bisection:
  // the result is the exact fixed point of the ODE system at t = 0.
  double lo = 0.01;
  double hi = HGB_N;
  double pe0 = 100.0;
  double rbc0 = 100.0;
  for (int ie = 0; ie < 200; ++ie) {
    double mid = 0.5 * (lo + hi);
    double epof_i = epo_drive(mid, HGB_N, EPO_MAXF, EPO_K);
    double pe_i = 100.0 * (hsc_ss / 100.0) * epof_i / (1.0 + W_E * ifu_ss);
    double tx_i = KTX_R * SUPPORT * 100.0 *
                  ((TX_HGB - mid) > 0.0 ? (TX_HGB - mid) : 0.0) / HGB_N;
    double rbc_i = pe_i + tx_i / KRBC;
    double hgb_i = HGB_N * rbc_i / 100.0;
    if (hgb_i > mid) lo = mid; else hi = mid;
    pe0 = pe_i;
    rbc0 = rbc_i;
  }
  double pg0 = 100.0 * (hsc_ss / 100.0) / (1.0 + W_G * ifu_ss);
  double mk0 = 100.0 * (hsc_ss / 100.0) / (1.0 + W_M * ifu_ss);

  double kp = PLT_N / PLT_LS + PLT_FIX * PLT_N / (PLT_N + PLT_FIXK);
  double prod0 = kp * mk0 / 100.0;
  double plo = 1e-6;
  double phi = 10.0 * PLT_N;
  for (int ip = 0; ip < 200; ++ip) {
    double pm = 0.5 * (plo + phi);
    double txp = KTX_P * SUPPORT * ((TX_PLT - pm) > 0.0 ? (TX_PLT - pm) : 0.0);
    double net = prod0 + txp - pm / PLT_LS - PLT_FIX * pm / (pm + PLT_FIXK);
    if (net > 0.0) plo = pm; else phi = pm;
  }
  double plt0 = 0.5 * (plo + phi);

  TEFF_0 = TEFF0;
  TREG_0 = treg_ss;
  IFNG_0 = ifng_ss;
  HSC_0  = hsc_ss;
  PE_0   = pe0;
  RET_0  = pe0;
  RBC_0  = rbc0;
  PG_0   = pg0;
  ANCP_0 = pg0;
  MK_0   = mk0;
  PLT_0  = plt0;
  BM_0   = CELL_N * pow(hsc_ss / 100.0, BM_POW);
  PNH_0  = PNH_PRES;
  CEV_0  = 0.0;
  SURV_0 = 1.0;
}

$ODE
double C_ATG = ATG_C / ATG_V;                    // mg/L
double C_CSA = 1000.0 * CSA_C / CSA_VF;          // ng/mL
double C_EPG = EPG_C / EPG_VC;                   // ug/mL
double C_DAN = 1000.0 * DAN_C / DAN_VF;          // ng/mL

double E_ATG = ATG_EMAX * pow(C_ATG, ATG_HILL) /
               (pow(ATG_EC50, ATG_HILL) + pow(C_ATG, ATG_HILL) + 1e-12);
double E_CSA = CSA_EMAX * C_CSA / (CSA_EC50 + C_CSA + 1e-12);
double E_EPG = EPG_EMAX * C_EPG / (EPG_EC50 + C_EPG + 1e-12);
double E_DAN = DAN_EMAX * C_DAN / (DAN_EC50 + C_DAN + 1e-12);

// ----------------------------------- PK ------------------------------------
double katg = log(2.0) / ATG_T12;
dxdt_ATG_C = -katg * ATG_C - ATG_Q / ATG_V * ATG_C + ATG_Q / ATG_VP * ATG_P;
dxdt_ATG_P =  ATG_Q / ATG_V * ATG_C - ATG_Q / ATG_VP * ATG_P;

dxdt_CSA_G = -CSA_KA * CSA_G;
dxdt_CSA_C =  CSA_KA * CSA_G - CSA_CLF / CSA_VF * CSA_C;

dxdt_EPG_G = -EPG_KA * EPG_G;
dxdt_EPG_C =  EPG_KA * EPG_G - EPG_CLF / EPG_VC * EPG_C
             - EPG_Q / EPG_VC * EPG_C + EPG_Q / EPG_VP * EPG_P;
dxdt_EPG_P =  EPG_Q / EPG_VC * EPG_C - EPG_Q / EPG_VP * EPG_P;

dxdt_DAN_G = -DAN_KA * DAN_G;
dxdt_DAN_C =  DAN_KA * DAN_G - DAN_CLF / DAN_VF * DAN_C;

// --------------------------------- immunity --------------------------------
double tf   = TEFF > 0.0 ? TEFF : 0.0;
double tr   = TREG > 0.0 ? TREG : 0.0;
double grow = 1.0 - tf / TMAX;
if (grow < 0.0) grow = 0.0;
double prolif = KTP * tf * grow * (1.0 - E_CSA) /
                (1.0 + pow(tr / TREG50, TREG_H));
dxdt_TEFF = prolif + KT_SRC - KT_D * tf - E_ATG * tf;
// Treg production is released as the IFN-gamma/Th1 milieu subsides: this
// positive loop (effector -> IFN-gamma -| Treg -| effector) is what makes
// remission a second stable state rather than a transient dip.
double ifu_t = IFNG / IFNG_REF;
dxdt_TREG = KR_P * (1.0 + TREG_REB / (1.0 + ifu_t)) - KR_D * tr
            - ATG_TSEL * E_ATG * tr;
dxdt_IFNG = KI_PROD * tf - KI_CL * IFNG;

// ------------------------------- stem cells --------------------------------
double ifu  = IFNG / IFNG_REF;
double prot = 1.0 - TREG_PRO * TREG / (TREG + TREGK);
double KILL = KKILL * ifu * prot;
double r    = R_SELF * (1.0 + EPG_SELF * E_EPG + E_DAN);
dxdt_HSC = r * HSC_SAFE * (1.0 - HSC_SAFE / 100.0) - KILL * HSC_SAFE;

// ------------------------------ erythropoiesis -----------------------------
double hgb  = HGB_N * RBC / 100.0;
double epof = epo_drive(hgb, HGB_N, EPO_MAXF, EPO_K);
dxdt_PE  = KE_OUT * (100.0 * (HSC_SAFE / 100.0) * epof / (1.0 + W_E * ifu)) - KE_OUT * PE;
dxdt_RET = KRET * PE - KRET * RET;
double tx_r = (hgb < TX_HGB) ? KTX_R * SUPPORT * 100.0 * (TX_HGB - hgb) / HGB_N : 0.0;
dxdt_RBC = KRBC * RET - KRBC * RBC + tx_r;

// ------------------------------ granulopoiesis -----------------------------
dxdt_PG   = KG_OUT * (100.0 * (HSC_SAFE / 100.0) / (1.0 + W_G * ifu)) - KG_OUT * PG;
dxdt_ANCP = KANC * PG - KANC * ANCP;

// ----------------------------- megakaryopoiesis ----------------------------
dxdt_MK = KMK_OUT * (100.0 * (HSC_SAFE / 100.0) * (1.0 + EPG_MK * E_EPG) /
                     (1.0 + W_M * ifu)) - KMK_OUT * MK;
double kp_norm = PLT_N / PLT_LS + PLT_FIX * PLT_N / (PLT_N + PLT_FIXK);
double tx_p = (PLT < TX_PLT) ? KTX_P * SUPPORT * (TX_PLT - PLT) : 0.0;
dxdt_PLT = kp_norm * MK / 100.0 + tx_p - PLT / PLT_LS - PLT_FIX * PLT / (PLT + PLT_FIXK);

// --------------------------------- marrow ----------------------------------
dxdt_BM = KBM * (CELL_N * pow(HSC_SAFE / 100.0, BM_POW) - BM);

// ------------------------------ clones & outcome ---------------------------
dxdt_PNH = K_PNH * ifu * PNH * (1.0 - PNH / PNH_MAX);
dxdt_CEV = (CEV_BASE + CEV_HSC * (1.0 - HSC_SAFE / 100.0) + CEV_EPG * E_EPG) * (1.0 - CEV);

double anc = ANC_N * (ANCP > 0.0 ? ANCP : 0.0) / 100.0;
double pltp = PLT > 0.0 ? PLT : 0.0;
double h_inf = H_INF * (1.0 + HINF_ATG * E_ATG / (ATG_EMAX + 1e-12)) /
               (1.0 + pow(anc / H_INF50, 3.0));
double h_bld = H_BLD / (1.0 + pow(pltp / H_BLD50, 3.0));
double hazard = (H_BASE + (h_inf + h_bld) * (1.0 - 0.75 * SUPPORT)) / 365.0;
dxdt_SURV = -hazard * SURV;

// transfusion burden: the support actually delivered, in units per day
dxdt_CUMRBC = tx_r * HGB_N / 100.0 / TX_HGB_U;
dxdt_CUMPLT = tx_p / TX_PLT_U;

$TABLE
capture HGB  = HGB_N * RBC / 100.0;                 // g/dL
capture ANC  = ANC_N * ANCP / 100.0;                // 10^9/L
capture PLTC = PLT;                                 // 10^9/L
capture ARC  = ARC_N * RET / 100.0;                 // 10^9/L
capture CELL = BM;                                  // % cellularity
capture CATG = ATG_C / ATG_V;                       // mg/L
capture CCSA = 1000.0 * CSA_C / CSA_VF;             // ng/mL
capture CEPG = EPG_C / EPG_VC;                      // ug/mL
capture CDAN = 1000.0 * DAN_C / DAN_VF;             // ng/mL
capture IFNGC = IFNG;                               // pg/mL

// response criteria (Camitta severity; Killick 2016 / NIH response)
capture CR = (HGB >= 10.0 && ANC >= 1.0 && PLTC >= 100.0) ? 1.0 : 0.0;
capture PR = (CR < 0.5 && HGB >= 8.0 && ANC >= 0.5 && PLTC >= 20.0) ? 1.0 : 0.0;
capture OR = (CR > 0.5 || PR > 0.5) ? 1.0 : 0.0;
capture SAAF  = (ANC < 0.5 && (PLTC < 20.0 || ARC < 20.0)) ? 1.0 : 0.0;
capture VSAAF = (ANC < 0.2) ? 1.0 : 0.0;
capture TXDEP = (HGB < TX_HGB + 0.25 || PLTC < TX_PLT + 0.5) ? 1.0 : 0.0;
'

#' Compile the AA model (cached in the global environment within a session).
aa_model <- function(force = FALSE) {
  if (force || !exists(".AA_MOD", envir = globalenv())) {
    mod <- mrgsolve::mcode("aplastic_anemia_qsp_v2", AA_MODEL_CODE, quiet = TRUE)
    # the immune states span many orders of magnitude (effector activity falls
    # below 1e-6 during lymphodepletion), so the solver needs tight tolerances
    mod <- mrgsolve::update(mod, rtol = 1e-12, atol = 1e-14, hmax = 5, maxsteps = 1e6)
    assign(".AA_MOD", mod, envir = globalenv())
  }
  get(".AA_MOD", envir = globalenv())
}

#' Compile and apply a named list of parameter overrides.
aa_model_p <- function(p = list()) {
  m <- aa_model()
  if (length(p)) m <- mrgsolve::param(m, p)
  m
}
