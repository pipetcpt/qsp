## =============================================================================
## Eosinophilic Esophagitis (EoE) QSP Model - mrgsolve implementation
## Version : 2.0  (validated rebuild, 2026-12-18; v1.0 of 2026-06-24 replaced)
## Time    : days.   Doses in mg.   Antibody concentrations in mg/L (= ug/mL).
##
## Why v2: v1.0 did not compile ($CMT and an annotated $INIT both declared the
## same 18 compartments, $INIT used "X = v : text" which the annotated parser
## rejects, and six compartments were listed in $CAPTURE).  Once patched, the
## untreated patient was not at rest: tissue eosinophils rose 80 -> 1,810/hpf,
## blood eosinophils 600 -> 890/uL, eotaxin-3 400 -> 681 pg/mL and "fibrosis"
## reached 2.0 on a 0-1 scale.  Dupilumab 300 mg q2w still left 1,215 eos/hpf
## at week 24 (TREET: 60 % of patients <=6/hpf), budesonide doses of 1 mg were
## added to a compartment in mg/L with no volume, and cendakimab - a
## subcutaneous IgG antibody - was dosed as a 160 mg ORAL tablet daily.
## See eoe_validation_report.md.
##
## Architecture (25 ODEs)
##  PK (10): budesonide in oesophageal mucosa (topical, BID); dupilumab SC
##           depot, central, peripheral (linear + target-mediated Michaelis-
##           Menten elimination, Kovalenko 2020 structure); mepolizumab SC
##           depot, central, peripheral; cendakimab SC depot, central; PPI
##           effect compartment.
##  Disease (15): food-antigen exposure, epithelial TSLP, mucosal Th2/ILC2
##           activity, tissue IL-13, serum IL-5, epithelial eotaxin-3 (CCL26),
##           epithelial barrier (DSG1) integrity, bone-marrow eosinophil
##           output, blood eosinophils, tissue (peak) eosinophils, mast cells,
##           TGF-beta1, lamina-propria fibrosis, dysphagia symptom state,
##           placebo/expectation state.
##
## Inflammatory states are written dX/dt = k * (X0 * drive - X) (or an
## equivalent normalised production/loss form) with drive = 1 at the untreated
## baseline, so the untreated patient is an exact fixed point.  Fibrosis is the
## one state that is NOT at rest: untreated EoE progresses to stricture over
## years (Schoepfer 2013), so FIB follows dF/dt = kf*drive*(1-F) - kr*F and
## its initial value is the analytic solution for the disease duration DUR.
##
## Calibration (details and outcome in eoe_validation_report.md):
##  - Dupilumab PK: label 12.3 (single 300 mg Cmax 30.5 mg/L at ~1 wk; steady
##    trough 55-80 mg/L q2w and 173-195 mg/L qw; F 61-66 %; Vss ~4.8 L)
##  - Mepolizumab PK: label (CL 0.28 L/d, Vc 3.6 L, t1/2 16-22 d, F ~80 %)
##  - Cendakimab PK: no published popPK; IgG-typical values (assumption)
##  - Histology: TREET (Dellon 2022), EOS-1/EOS-2 (Lucendo 2019, Straumann
##    2020), ORBIT1 (Hirano 2022), MERLyN (Dellon 2023), cendakimab phase 2/3
##    (Hirano 2019, Dellon 2025), PPI and diet meta-analyses (Lucendo 2016,
##    Arias 2014), 1FED vs 6FED RCT (Kliewer 2023)
##  - Natural history: stricture prevalence vs diagnostic delay (Schoepfer 2013)
## =============================================================================
suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

eoe_code <- '
$PROB EoE QSP v2.0 - 25 ODEs, time in days

$PARAM @annotated
// ---------------- patient / disease ----------------
EOST0   : 90    : Baseline peak tissue eosinophils (eos/hpf)
EOSB0   : 400   : Baseline blood eosinophils (cells/uL)
IL13_BL : 30    : Baseline tissue IL-13 (pg/mL, display scale)
IL5_BL  : 3     : Baseline serum IL-5 (pg/mL)
CCL26_0 : 300   : Baseline eotaxin-3 fold over normal (display; normal = 1)
MAST0   : 25    : Baseline intraepithelial mast cells (/hpf)
BAR0    : 0.40  : Baseline barrier (DSG1) integrity (1 = normal)
DSQ0    : 35    : Baseline Dysphagia Symptom Questionnaire (0-84)
DUR     : 6     : Untreated disease duration at baseline (years)
FIND    : 0.10  : Share of eosinophil recruitment independent of IL-4Ra/STAT6
KIND    : 1.0   : Gain of STAT6-independent recruitment (1 = baseline)
GRS     : 1.0   : Individual steroid sensitivity (multiplies GR effects)
PPIR    : 0     : Individual PPI responsiveness (max eotaxin-3 inhibition, 0-1; responder share fitted)
ANTD    : 1     : Antigen exposure on current diet (1 = unrestricted)
TRIAL   : 0     : Blinded-trial context (1 = placebo/expectation effect on)
WT      : 75    : Body weight (kg)

// ---------------- rate constants (1/day) ----------------
k_ant   : 1.0   : Antigen washout after diet change
k_tslp  : 0.5   : TSLP turnover
k_th2   : 0.03  : Self-renewal rate of the tissue-resident Th2 pool (logistic; fitted with k_gap, EOS-2 relapse)
k_gap   : 0.06  : Max GR-induced depletion of the Th2 pool (1/day; fitted, EOS-2 median relapse 87 d)
k_il13  : 1.0   : IL-13 turnover
k_il5   : 1.0   : IL-5 turnover
k_eot   : 0.7   : Eotaxin-3 transcript turnover
k_bar   : 0.10  : Epithelial renewal (DSG1 recovery)
k_bm    : 0.25  : Bone-marrow eosinophil output turnover
k_eb    : 1.0   : Blood eosinophil turnover (t1/2 ~ 18 h)
k_et    : 0.12  : Tissue eosinophil turnover
k_mast  : 0.04  : Mast cell turnover
k_tgf   : 0.20  : TGF-beta1 turnover
kf_fib  : 0.000287 : Fibrosis accrual at baseline drive (median; fitted, Schoepfer 2013)
kr_fib  : 0.00004 : Fibrosis resolution
k_sym   : 0.07  : Dysphagia symptom response
k_pla   : 0.15  : Placebo/expectation onset

// ---------------- disease couplings ----------------
a_ant   : 1.0   : Antigen exponent on Th2 pool capacity
a_out   : 0.5   : Antigen exponent on Th2 cytokine output (restimulation)
a_tslp  : 0.5   : TSLP exponent on Th2 drive
h_eot   : 1.5   : STAT6 -> eotaxin-3 Hill exponent
p_rec   : 0.8   : Eotaxin-3 exponent on eosinophil recruitment
q_blood : 0.35  : Blood-eosinophil exponent on recruitment (fitted, MERLyN mean change)
f_surv  : 0.35  : IL-5 dependent share of tissue eosinophil survival
f_bm    : 0.15  : IL-5 independent share of marrow output
g_il5   : 1.0   : IL-5 exponent on marrow output
w13     : 0.85  : IL-13 share of STAT6 signal (rest IL-4)

// ---------------- budesonide (topical) ----------------
k_muc   : 6.0   : Mucosal budesonide loss (1/day; t1/2 ~2.8 h)
FDEL    : 1.0   : Mucosal deposition (ODT = 1)
EC50_gr : 0.01  : Mucosal budesonide giving half-maximal GR effect (mg)
Gmax_th2: 0.80  : Max GR inhibition of mucosal Th2 activity
Gmax_eot: 0.90  : Max GR inhibition of eotaxin-3 transcription
Gmax_ap : 8.0   : Max GR increase of tissue eosinophil apoptosis (fold - 1)
Gmax_5  : 0.50  : Max GR inhibition of the mucosal share of IL-5
f5m     : 0.30  : Share of serum IL-5 made by oesophageal Th2 (rest systemic atopy)
f_home  : 0.20  : Share of blood eosinophil loss that is IL-4Ra-dependent tissue homing
f_dm    : 0.15  : Share of deep-wall IL-13 signal from mucosal Th2 (rest lamina propria)
Gmax_dp : 0.40  : Max GR inhibition of deep-wall IL-13 signalling

// ---------------- dupilumab ----------------
ka_dup  : 0.33  : SC absorption (1/day)
F_dup   : 0.64  : SC bioavailability
CL_dup  : 0.125 : Linear clearance (L/day)
Vc_dup  : 2.7   : Central volume (L)
Vp_dup  : 1.9   : Peripheral volume (L)
Q_dup   : 0.55  : Intercompartmental clearance (L/day)
Vm_dup  : 1.07  : Target-mediated Vmax (mg/L/day)
Km_dup  : 0.01  : Target-mediated Km (mg/L)
IC50_dup: 2.0   : Serum conc. for half IL-4Ra blockade in epithelium (mg/L)
IC50_dpd: 160   : Serum conc. for half blockade in deep wall (mg/L; fitted, TREET QW vs Q2W DSQ)
h_dpd   : 4.0   : Hill coefficient, deep-wall blockade (fitted with IC50_dpd)

// ---------------- mepolizumab ----------------
ka_mep  : 0.35  : SC absorption (1/day)
F_mep   : 0.70  : SC bioavailability (64-75 %, Ortega 2014 PK)
CL_mep  : 0.16  : Clearance (L/day; IV 250 mg AUC 1557 mg.d/L)
Vc_mep  : 2.4   : Central volume (L; IV 250 mg Cmax 109 mg/L)
Vp_mep  : 2.6   : Peripheral volume (L; Vss 49-93 mL/kg)
Q_mep   : 0.6   : Intercompartmental clearance (L/day)
IC50_mep: 0.45  : Serum conc. for half-maximal eosinophil effect (mg/L; Smith 2011)

// ---------------- cendakimab ----------------
ka_cen  : 0.25  : SC absorption (1/day) [assumption]
F_cen   : 0.70  : SC bioavailability [assumption]
CL_cen  : 0.20  : Clearance (L/day) [assumption]
V_cen   : 6.0   : Volume (L) [assumption]
IC50_cen: 4     : Serum conc. for half neutralisation of tissue IL-13 (mg/L; fitted, phase 3 28.6 %)

// ---------------- PPI ----------------
k_ppi   : 1.0   : PPI effect-compartment rate (1/day)

// ---------------- symptoms ----------------
w_c     : 0.30  : Non-modifiable share of DSQ (perception, central)
w_i     : 0.10  : Mucosal-inflammation share of DSQ
w_d     : 0.45  : Deep-wall IL-4Ra/STAT6 (dysmotility) share of DSQ
w_f     : 0.15  : Fibrostenotic share of DSQ
Pmax    : 0.33  : Maximum placebo/expectation DSQ reduction (fraction; fitted, TREET placebo)

// ---------------- read-outs ----------------
DIST_N  : 22    : Normal distensibility plateau (mm)
a_dfib  : 6     : Distensibility loss at FIB = 1 (mm)
a_dinf  : 2.5   : Distensibility loss from baseline inflammation (mm)

$CMT @annotated
BUD     : Budesonide in oesophageal mucosa (mg)
DUP_SC  : Dupilumab SC depot (mg)
DUP_C   : Dupilumab central (mg)
DUP_P   : Dupilumab peripheral (mg)
MEP_SC  : Mepolizumab SC depot (mg)
MEP_C   : Mepolizumab central (mg)
MEP_P   : Mepolizumab peripheral (mg)
CEN_SC  : Cendakimab SC depot (mg)
CEN_C   : Cendakimab central (mg)
PPI_E   : PPI effect compartment (dose units)
ANT     : Food-antigen exposure (1 = unrestricted diet)
TSLP    : Epithelial TSLP (fold baseline)
TH2     : Mucosal Th2/ILC2 activity (fold baseline)
IL13    : Tissue IL-13 (fold baseline)
IL5     : Serum IL-5 (fold baseline)
EOT     : Eotaxin-3 / CCL26 expression (fold baseline)
BAR     : Barrier (DSG1) integrity (0-1)
EBM     : Marrow eosinophil output (fold baseline)
EOSB    : Blood eosinophils (cells/uL)
EOST    : Peak tissue eosinophils (eos/hpf)
MAST    : Intraepithelial mast cells (/hpf)
TGFB    : TGF-beta1 (fold baseline)
FIB     : Lamina propria fibrosis (0-1)
SYM     : Dysphagia state (fraction of DSQ0, before placebo)
PLA     : Placebo/expectation state (0-1)

$MAIN
ANT_0 = 1; TSLP_0 = 1; TH2_0 = 1; IL13_0 = 1; IL5_0 = 1; EOT_0 = 1;
BAR_0 = BAR0; EBM_0 = 1; EOSB_0 = EOSB0; EOST_0 = EOST0;
MAST_0 = MAST0; TGFB_0 = 1; SYM_0 = 1; PLA_0 = 0;
double FIBEQ = kf_fib / (kf_fib + kr_fib);
FIB_0 = FIBEQ * (1.0 - exp(-(kf_fib + kr_fib) * DUR * 365.25));
double FIBB = FIB_0 > 1e-6 ? FIB_0 : 1e-6;      // baseline fibrosis for scaling
double WTS = pow(WT / 75.0, 0.8);                // allometric weight effect on mAb CL/V

$ODE
// ---------- PK ----------
double Cdup = DUP_C / (Vc_dup * WTS);
double Cmep = MEP_C / (Vc_mep * WTS);
double Ccen = CEN_C / (V_cen * WTS);
dxdt_BUD    = -k_muc * BUD;
dxdt_DUP_SC = -ka_dup * DUP_SC;
dxdt_DUP_C  =  ka_dup * F_dup * DUP_SC - CL_dup * WTS * Cdup
               - Q_dup * WTS * (Cdup - DUP_P / (Vp_dup * WTS))
               - Vm_dup * Vc_dup * WTS * Cdup / (Km_dup + Cdup);
dxdt_DUP_P  =  Q_dup * WTS * (Cdup - DUP_P / (Vp_dup * WTS));
dxdt_MEP_SC = -ka_mep * MEP_SC;
dxdt_MEP_C  =  ka_mep * F_mep * MEP_SC - CL_mep * WTS * Cmep
               - Q_mep * WTS * (Cmep - MEP_P / (Vp_mep * WTS));
dxdt_MEP_P  =  Q_mep * WTS * (Cmep - MEP_P / (Vp_mep * WTS));
dxdt_CEN_SC = -ka_cen * CEN_SC;
dxdt_CEN_C  =  ka_cen * F_cen * CEN_SC - CL_cen * WTS * Ccen;
dxdt_PPI_E  = -k_ppi * PPI_E;

// ---------- drug effects ----------
double Bm   = FDEL * BUD;                        // deposited mucosal budesonide (mg)
double GR   = GRS * Bm / (Bm + EC50_gr);         // GR activation 0..GRS
if (GR > 1) GR = 1;
double Idup = Cdup / (Cdup + IC50_dup);          // epithelial IL-4Ra blockade
double Iddp = pow(Cdup, h_dpd) / (pow(Cdup, h_dpd) + pow(IC50_dpd, h_dpd)); // deep wall
double Imep = Cmep / (Cmep + IC50_mep);          // IL-5 neutralised fraction
double Icen = Ccen / (Ccen + IC50_cen);          // IL-13 neutralised fraction (tissue)
double Ippi = PPIR * PPI_E / (PPI_E + 0.05);     // PPI: STAT6-eotaxin-3 promoter block

// ---------- disease ----------
double IL13f = IL13 * (1.0 - Icen);              // free IL-13 (fold)
double IL5f  = IL5 * (1.0 - Imep);               // free IL-5 (fold)
// cytokine output = Th2 pool x antigen restimulation x (1 - GR transrepression)
double Y2    = TH2 * pow(ANT, a_out) * (1.0 - Gmax_th2 * GR);
double STAT6 = (w13 * IL13f + (1.0 - w13) * Y2) * (1.0 - Idup);
// deep wall: same deep/epithelial potency ratio for both antibodies (IC50_dpd/IC50_dup)
double IC50_cdp = IC50_cen * IC50_dpd / IC50_dup;
double Icdp = pow(Ccen, h_dpd) / (pow(Ccen, h_dpd) + pow(IC50_cdp, h_dpd));
double STATD = ((1.0 - f_dm) * (w13 * (1.0 - Icdp) + 1.0 - w13) + f_dm * (w13 * IL13f + (1.0 - w13) * Y2))
               * (1.0 - Iddp) * (1.0 - Gmax_dp * GR);
double EOSTn = EOST / EOST0;
double MASTn = MAST / MAST0;
double DMG   = (0.7 * STAT6 + 0.3 * EOSTn) * (1.0 - Ippi);   // barrier damage (acid share removed by PPI)

dxdt_ANT  = k_ant  * (ANTD - ANT);
dxdt_TSLP = k_tslp * ((1.0 - BAR) / (1.0 - BAR0) - TSLP);
// Th2 pool: self-renewing (logistic) toward an antigen/TSLP-set capacity; steroid depletes it
dxdt_TH2  = k_th2  * TH2 * (pow(ANT, a_ant) * pow(TSLP, a_tslp) - TH2) - k_gap * GR * TH2;
dxdt_IL13 = k_il13 * (Y2 - IL13);
dxdt_IL5  = k_il5  * ((1.0 - f5m) + f5m * Y2 * (1.0 - Gmax_5 * GR) / (1.0 - Gmax_th2 * GR) - IL5);
dxdt_EOT  = k_eot  * (pow(STAT6, h_eot) * (1.0 - Gmax_eot * GR) * (1.0 - Ippi) - EOT);
dxdt_BAR  = k_bar  * (1.0 - BAR) - k_bar * (1.0 - BAR0) / BAR0 * DMG * BAR;
dxdt_EBM  = k_bm   * (f_bm + (1.0 - f_bm) * pow(IL5f, g_il5) - EBM);
dxdt_EOSB = k_eb   * (EOSB0 * EBM - EOSB * (1.0 - f_home * Idup));
double REC  = (1.0 - FIND) * pow(EOT, p_rec) + FIND * KIND * Y2;   // recruitment drive
double SURV = (1.0 - f_surv) + f_surv * IL5f;                       // IL-5 survival
double APOP = 1.0 + Gmax_ap * GR;
dxdt_EOST = k_et * EOST0 * REC * pow(EOSB / EOSB0, q_blood) - k_et * EOST * APOP / SURV;
dxdt_MAST = k_mast * (MAST0 * (0.35 * TSLP + 0.35 * STAT6 + 0.30 * IL5f) - MAST);
dxdt_TGFB = k_tgf  * (0.6 * EOSTn + 0.4 * MASTn - TGFB);
dxdt_FIB  = kf_fib * (0.5 * TGFB + 0.5 * STAT6) * (1.0 - FIB) - kr_fib * FIB;
double INF = 0.6 * EOSTn + 0.4 * (1.0 - BAR) / (1.0 - BAR0);
double SYMT = w_c + w_i * INF + w_d * STATD + w_f * FIB / FIBB;
dxdt_SYM  = k_sym * (SYMT - SYM);
dxdt_PLA  = k_pla * (TRIAL * Pmax - PLA);

$TABLE
double CDUP = DUP_C / (Vc_dup * WTS);
double CMEP = MEP_C / (Vc_mep * WTS);
double CCEN = CEN_C / (V_cen * WTS);
double IL13pg = IL13_BL * IL13;
double IL5pg  = IL5_BL * IL5;
double IL5free = IL5_BL * IL5 * (1.0 - CMEP / (CMEP + IC50_mep));
double CCL26  = CCL26_0 * EOT;
double DSQ    = DSQ0 * SYM * (1.0 - PLA);
double DSQchg = DSQ - DSQ0;
double EOSpct = 100.0 * (EOST / EOST0 - 1.0);
double REM15  = EOST < 15 ? 1 : 0;
double REM6   = EOST <= 6 ? 1 : 0;
// EREFS (one level, 0-9): edema 0-1, exudates 0-2, furrows 0-2 from inflammation;
// rings 0-3, stricture 0-1 from fibrosis.  Not calibrated (see report).
double infl   = EOST / (EOST + 30.0);
double dmg    = 1.0 - BAR;
double EREFS  = 1.0 * dmg + 2.0 * infl + 2.0 * (0.5 * infl + 0.5 * dmg) +
                3.0 * FIB + 1.0 * (FIB > 0.5 ? (FIB - 0.5) * 2.0 : 0.0);
double DIST   = DIST_N - a_dfib * FIB - a_dinf * (0.5 * EOST / EOST0 + 0.5 * (1.0 - BAR) / (1.0 - BAR0));
double GRact  = GRS * FDEL * BUD / (FDEL * BUD + EC50_gr);
double POSTN  = 0.5 * TGFB + 0.5 * (w13 * IL13 * (1.0 - CCEN / (CCEN + IC50_cen)) + (1.0 - w13) * TH2) * (1.0 - CDUP / (CDUP + IC50_dup));

$CAPTURE CDUP CMEP CCEN IL13pg IL5pg IL5free CCL26 DSQ DSQchg EOSpct REM15 REM6 EREFS DIST GRact POSTN
'

## -----------------------------------------------------------------------------
## Build
## -----------------------------------------------------------------------------
eoe_model <- function() {
  mcode_cache("eoe_qsp_v2", eoe_code, quiet = TRUE) %>%
    update(atol = 1e-10, rtol = 1e-8, maxsteps = 50000)
}

## -----------------------------------------------------------------------------
## Regimens.  Scenario names -> labels
## -----------------------------------------------------------------------------
eoe_scenarios <- c(
  natural   = "No treatment",
  placebo   = "Placebo (blinded trial)",
  bot1      = "Budesonide ODT 1 mg BID",
  bot05     = "Budesonide ODT 0.5 mg BID",
  bos2      = "Budesonide oral suspension 2 mg BID",
  dupqw     = "Dupilumab 300 mg QW",
  dupq2w    = "Dupilumab 300 mg Q2W",
  mepo300   = "Mepolizumab 300 mg Q4W",
  cen360    = "Cendakimab 360 mg QW",
  cen180    = "Cendakimab 180 mg QW",
  ppi       = "PPI (omeprazole 20 mg BID)",
  fed1      = "1-food (milk) elimination diet",
  fed6      = "6-food elimination diet",
  elemental = "Elemental (amino-acid) diet",
  dup_bot   = "Dupilumab QW + budesonide ODT"
)

## ODT/BOS mucosal deposition: ODT = 1 (reference).  BOS deposition is fitted
## to ORBIT1 (see report) - it is not a prediction.
FDEL_BOS <- 0.007

eoe_regimen <- function(scen, tx_days = 168, dose_scale = 1) {
  d <- function(cmt, amt, ii) {
    n <- max(1, floor((tx_days - 1e-9) / ii) + 1)
    ev(cmt = cmt, amt = amt * dose_scale, ii = ii, addl = n - 1, time = 0)
  }
  switch(scen,
    natural = NULL, placebo = NULL, ppi = d("PPI_E", 1, 1),
    fed1 = NULL, fed6 = NULL, elemental = NULL,
    bot1  = d("BUD", 1, 0.5),
    bot05 = d("BUD", 0.5, 0.5),
    bos2  = d("BUD", 2, 0.5),
    dupqw  = d("DUP_SC", 300, 7),
    dupq2w = c(ev(cmt = "DUP_SC", amt = 300 * dose_scale, time = 0),  # 600 mg loading
               d("DUP_SC", 300, 14)),
    mepo300 = d("MEP_SC", 300, 28),
    cen360 = d("CEN_SC", 360, 7),
    cen180 = d("CEN_SC", 180, 7),
    dup_bot = c(d("DUP_SC", 300, 7), d("BUD", 1, 0.5)),
    stop("unknown scenario ", scen))
}

## Scenario-specific parameters (diet, trial context, formulation)
eoe_scen_par <- function(scen, p = list()) {
  p$TRIAL <- if (scen %in% c("natural", "fed1", "fed6", "elemental", "ppi")) 0 else 1
  if (scen == "bos2") p$FDEL <- FDEL_BOS
  p
}

## Diet: an individual's antigen exposure is the share of their trigger foods
## that the diet leaves in.  MILK = share of triggers due to milk, COV6 = share
## covered by 6FED (milk, wheat, egg, soy, fish/shellfish, nuts).
eoe_diet_ant <- function(scen, MILK = 0.6, COV6 = 0.85) {
  switch(scen, fed1 = 1 - MILK, fed6 = 1 - COV6, elemental = 0.03, 1)
}

## -----------------------------------------------------------------------------
## Single typical-patient simulation
## -----------------------------------------------------------------------------
eoe_sim <- function(mod, scen, tx_days = 168, end_days = tx_days, delta = 1,
                    dose_scale = 1, par = list(), MILK = 0.6, COV6 = 0.85) {
  p <- eoe_scen_par(scen, par)
  p$ANTD <- eoe_diet_ant(scen, MILK, COV6)
  if (scen == "ppi" && is.null(par$PPIR)) p$PPIR <- 0.6
  m <- do.call(param, c(list(mod), p))
  e <- eoe_regimen(scen, tx_days, dose_scale)
  out <- if (is.null(e)) mrgsim(m, end = end_days, delta = delta, obsonly = TRUE)
         else mrgsim(m, events = e, end = end_days, delta = delta, obsonly = TRUE)
  out <- as.data.frame(out)
  out$week <- out$time / 7
  out$scenario <- scen
  out$label <- unname(eoe_scenarios[scen])
  out
}

## -----------------------------------------------------------------------------
## Virtual population.  Between-patient variability on the things that make
## responses differ in trials: baseline eosinophilia, the share of
## eosinophil recruitment that does not run through IL-4Ra/STAT6, steroid
## sensitivity, PPI responsiveness, trigger-food mix, mAb clearance, weight.
## Fitted: FIND distribution (TREET QW), PPI responder share (Lucendo 2016),
## MILK/COV6 (Kliewer 2023), f_surv spread (MERLyN), kf median and spread
## (Schoepfer 2013).  Everything else is fixed a priori.
## -----------------------------------------------------------------------------
eoe_vpop <- function(n = 400, seed = 20261218, eos_med = 75, eos_sd = 0.55,
                     find_a = 1.2, find_b = 5, ppi_p = 0.80, milk_a = 3, milk_b = 1.5,
                     fs_a = 0.5, fs_b = 0.8, kf_med = 2.87e-4, kf_om = 2.0) {
  set.seed(seed)
  eos <- exp(rnorm(n * 3, log(eos_med), eos_sd)); eos <- eos[eos >= 15][1:n]
  data.frame(
    ID     = seq_len(n),
    EOST0  = eos,
    EOSB0  = exp(rnorm(n, log(400), 0.45)),
    FIND   = rbeta(n, find_a, find_b),
    f_surv = rbeta(n, fs_a, fs_b),
    NOISE  = rnorm(n, 0, 1),
    GRS    = pmin(1, exp(rnorm(n, log(1.0), 0.35))),
    PPIR   = ifelse(runif(n) < ppi_p, runif(n, 0.95, 1.0), runif(n, 0, 0.3)),
    MILK   = rbeta(n, milk_a, milk_b),
    COV6   = rbeta(n, 2.6, 1.2),
    DSQ0   = pmin(84, pmax(10, rnorm(n, 35, 12))),
    DUR    = exp(rnorm(n, log(6), 0.8)),
    kf_fib = kf_med * exp(rnorm(n, 0, kf_om)),
    WT     = pmin(130, pmax(40, rnorm(n, 75, 15))),
    CLV    = exp(rnorm(n, 0, 0.30))
  )
}

## Run a scenario across the virtual population; returns one row per patient
## per output time.
eoe_vtrial <- function(mod, scen, vp, tx_days = 168, end_days = tx_days,
                       times = c(0, 42, 84, 112, 168), dose_scale = 1,
                       sd_obs = 0.45, seed_obs = 7) {
  idat <- vp
  idat$ANTD <- mapply(function(m, c) eoe_diet_ant(scen, m, c), vp$MILK, vp$COV6)
  if (scen != "ppi") idat$PPIR <- 0
  base <- eoe_scen_par(scen, list())
  for (nm in names(base)) idat[[nm]] <- base[[nm]]
  idat$CL_dup <- param(mod)$CL_dup * idat$CLV
  idat$CL_mep <- param(mod)$CL_mep * idat$CLV
  idat$CL_cen <- param(mod)$CL_cen * idat$CLV
  keep <- intersect(names(idat), c("ID", names(param(mod))))
  idat <- idat[, keep]
  e <- eoe_regimen(scen, tx_days, dose_scale)
  m <- mod
  out <- if (is.null(e)) mrgsim(m, idata = idat, end = end_days, add = times, delta = end_days,
                                obsonly = TRUE)
         else mrgsim(m, idata = idat, events = as.ev(as.data.frame(e) %>% merge(data.frame(ID = idat$ID)) %>% arrange(ID, time)),
                     end = end_days, add = times, delta = end_days, obsonly = TRUE)
  out <- as.data.frame(out)
  out <- out[out$time %in% times, ]
  ## Biopsy sampling: EoE is patchy, so the observed peak count is the true
  ## peak times log-normal sampling error (SD 0.45 on the log scale, fixed a
  ## priori), drawn per patient and visit with a fixed seed.
  set.seed(seed_obs)
  z <- matrix(rnorm(max(vp$ID) * (length(times) + 1), 0, sd_obs), nrow = max(vp$ID))
  out$EOSTobs <- out$EOST * exp(z[cbind(out$ID, match(out$time, times))])
  out$scenario <- scen
  out
}

## Proportion meeting a histologic threshold at a given day
eoe_rate <- function(vt, day, thr = 6, strict = FALSE, obs = TRUE) {
  x <- if (obs) vt$EOSTobs[vt$time == day] else vt$EOST[vt$time == day]
  if (strict) mean(x < thr) else mean(x <= thr)
}

## =============================================================================
## Stand-alone run: typical patient, all scenarios, 24 weeks
## =============================================================================
if (sys.nframe() == 0) {
  options(width = 160)
  mod <- eoe_model()
  res <- bind_rows(lapply(names(eoe_scenarios), function(s)
    eoe_sim(mod, s, tx_days = 168, end_days = 168, delta = 7)))
  tab <- res %>% filter(week %in% c(0, 6, 12, 24)) %>%
    transmute(label, week, EOST = round(EOST, 1), EOSB = round(EOSB), CCL26 = round(CCL26),
              BAR = round(BAR, 2), FIB = round(FIB, 3), DSQ = round(DSQ, 1),
              EREFS = round(EREFS, 1), DIST = round(DIST, 1))
  print(as.data.frame(tab), row.names = FALSE)
}
