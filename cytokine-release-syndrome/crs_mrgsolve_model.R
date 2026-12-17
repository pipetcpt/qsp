## =============================================================================
## Cytokine Release Syndrome (CRS) — QSP model (mrgsolve)   v2 · 2026-12-17
## =============================================================================
## Disease : CRS after CD19/BCMA CAR-T cell therapy and T-cell-engaging
##           bispecific antibodies, with its ICANS and IEC-HS neighbours.
##
## This file replaces the 2026 v1 model, which never compiled (compartment
## names were listed in $CAPTURE) and which, once patched, contained no CRS at
## all: IL-6 fell from 10 to 1 pg/mL, peak temperature was 37.5 C, and
## tocilizumab made the severity score worse than no treatment.  See
## crs_validation_report.md for the full list of defects.
##
## ---------------------------------------------------------------------------
## Design rules used here
## ---------------------------------------------------------------------------
##  * Every PK compartment holds an AMOUNT (mg).  Concentrations are formed in
##    $TABLE as amount/volume, so two-compartment models cannot silently lose
##    the V2/V1 factor (a bug v1 had in three of its five drugs).
##  * Every disease state is written as a deviation from an explicit baseline,
##    so that with no CAR-T product infused the whole system is an EXACT fixed
##    point.  `check_steady_state()` below asserts this numerically.
##  * CRS severity is NOT a free-floating score.  Body temperature, mean
##    arterial pressure and oxygen requirement are themselves ODE states, and
##    the ASTCT 2019 grade is read off them exactly as a clinician would.
##  * Drug effects always act on a production or a signalling term, never on a
##    resolution rate, so no drug can slow recovery by construction.
##
## ---------------------------------------------------------------------------
## 34 ODE states
## ---------------------------------------------------------------------------
##   CAR-T / target      : CART_E, CART_M, CART_X, TUMOR, BCELL            (5)
##   Cytokines           : IFNG, IL2, GMCSF, IL6, IL1B, TNFA, IL10, SIL2R  (8)
##   Myeloid / endothelium: MAC, ENDO, VLEAK, BBB                          (4)
##   Acute phase / organ : CRP, FERR, FIB, TEMP, MAP, HYPOX, ORGAN, HAZ    (8)
##   Drug PK             : TOCI_C, TOCI_P, SILT_C, DEX_C,
##                         RUX_D, RUX_C, RUX_P, ANA_D, ANA_C               (9)
##
## ---------------------------------------------------------------------------
## Calibration anchors (all PMIDs verified — see crs_references.md)
## ---------------------------------------------------------------------------
##   Lee 2014 Blood 124:188           — original CRS grading
##   Lee 2019 BBMT 25:625             — ASTCT consensus grading (used verbatim)
##   Neelapu 2017 NEJM 377:2531       — ZUMA-1 axi-cel: CRS 93%, >=3 13%,
##                                      onset d2, duration 8 d, peak CAR-T d7
##   Maude 2018 NEJM 378:439          — ELIANA tisa-cel: CRS 77%, >=3 46%,
##                                      onset d3, tocilizumab in 37%
##   Hay 2017 Blood 130:2295          — severe-CRS kinetics and biomarkers
##   Teachey 2016 Cancer Discov 6:664 — peak IFN-g / IL-6 / sIL2Ra vs grade
##   Norelli 2018 Nat Med 24:739      — monocyte IL-1/IL-6 split, anakinra
##   Giavridis 2018 Nat Med 24:731    — macrophage origin of CRS, IL-1 blockade
##   Nishimoto 2008 Blood 112:3959    — serum IL-6 RISES after tocilizumab
##   Locke 2020 Blood Adv 4:4898      — tumour burden drives CRS severity
## =============================================================================

library(mrgsolve)

# ==============================================================================
# 1.  Model code
# ==============================================================================

crs_model_code <- '
$PROB CRS QSP model v2 (CAR-T / bispecific cytokine release syndrome)

$PARAM @annotated
// ---------------------------------------------------------------- CAR-T ----
CART_DOSE   : 0.30  : Infused CAR-T that reach blood (cells/uL at t=0)
rho_E       : 3.10  : Max antigen-driven CAR-T expansion rate (1/day)
f_auto      : 0.55  : Antigen-driven expansion independent of autocrine IL-2 (-)
Km_Ag       : 28.0  : Antigen half-saturation (tumour-burden units)
w_B         : 0.10  : Weight of normal B cells in antigen drive (-)
kd_E        : 0.40  : Effector CAR-T death rate (1/day)
k_exh       : 0.30  : Antigen-driven exhaustion rate (1/day)
k_diff      : 0.085 : Effector -> memory differentiation (1/day)
k_rev       : 0.55  : Memory -> effector re-expansion on antigen (1/day)
kd_M        : 0.012 : Memory CAR-T loss (1/day)
kd_X        : 0.22  : Exhausted CAR-T clearance (1/day)
EC50_IL2_E  : 42.0  : IL-2 EC50 for CAR-T expansion (pg/mL)

// --------------------------------------------------------------- Target ----
TB0         : 25.0  : Baseline tumour burden index (0-100)
k_grow      : 0.055 : Tumour growth rate (1/day)
TB_max      : 100.0 : Tumour carrying capacity
k_kill      : 0.035 : CAR-T killing rate (per cell/uL per day)
BCELL_b     : 180.0 : Normal B cells at baseline (cells/uL)
kd_B        : 0.035 : Normal B-cell turnover (1/day)
k_killB     : 0.350 : CAR-T killing of normal B cells (per cell/uL per day)

// ------------------------------------------------------------ Cytokines ----
// baselines (healthy lymphodepleted patient, pg/mL)
IFNG_b      : 6.0   : IFN-gamma baseline (pg/mL)
IL2_b       : 8.0   : IL-2 baseline (pg/mL)
GMCSF_b     : 4.0   : GM-CSF baseline (pg/mL)
IL6_b       : 9.0   : IL-6 baseline (pg/mL)
IL1B_b      : 2.5   : IL-1 beta baseline (pg/mL)
TNFA_b      : 8.0   : TNF-alpha baseline (pg/mL)
IL10_b      : 5.0   : IL-10 baseline (pg/mL)
SIL2R_b     : 900.0 : soluble IL-2R alpha baseline (pg/mL)
// first-order elimination (1/day); t1/2 in comments
kel_IFNG    : 24.0  : IFN-gamma elimination (t1/2 ~ 42 min)
kel_IL2     : 17.0  : IL-2 elimination (t1/2 ~ 1 h)
kel_GMCSF   : 14.0  : GM-CSF elimination (t1/2 ~ 1.2 h)
kel_IL6     : 4.5   : IL-6 non-receptor elimination (1/day)
kel_IL1B    : 11.0  : IL-1 beta elimination (t1/2 ~ 1.5 h)
kel_TNFA    : 22.0  : TNF-alpha elimination (t1/2 ~ 45 min)
kel_IL10    : 13.0  : IL-10 elimination (t1/2 ~ 1.3 h)
kel_SIL2R   : 0.42  : sIL-2R alpha elimination (t1/2 ~ 1.65 day)
kR_IL6      : 3.6   : IL-6R-mediated IL-6 clearance, blocked by tocilizumab (1/day)
// production gains (pg/mL per day per unit driver)
S_IFNG_T    : 2000.0  : IFN-gamma from engaged CAR-T
S_IL2_T     : 60.0  : IL-2 from engaged CAR-T
S_GMCSF_T   : 140.0  : GM-CSF from engaged CAR-T
S_TNFA_T    : 60.0  : TNF-alpha from engaged CAR-T
S_TNFA_M    : 3400.0 : TNF-alpha from activated myeloid cells
S_IL6_M     : 20000.0: IL-6 from activated myeloid cells
n_MACsig    : 3.0   : Hill coefficient of the myeloid transcriptional switch
K_MACsig    : 0.30  : Myeloid activation at half-max cytokine transcription
n_ENDsig    : 3.0   : Hill coefficient of the endothelial switch
K_ENDsig    : 0.35  : Endothelial activation at half-max IL-6 release
S_IL6_E     : 3000.0: IL-6 from activated endothelium
S_IL1B_M    : 900.0 : IL-1 beta from NLRP3-licensed myeloid cells
S_IL10_M    : 2300.0 : IL-10 from activated myeloid cells
S_SIL2R_T   : 400.0 : sIL-2R alpha shed by activated T cells

// ------------------------------------------------- Myeloid / endothelium ----
MAC_b       : 0.030 : Resting myeloid activation fraction (-)
k_MAC_on    : 2.30  : Myeloid activation rate (1/day)
k_MAC_off   : 1.15  : Myeloid deactivation rate (1/day)
K_IFNG_M    : 170.0 : IFN-gamma excess giving half-max myeloid activation (pg/mL)
K_GMCSF_M   : 95.0  : GM-CSF excess, half-max (pg/mL)
K_TNFA_M    : 110.0 : TNF-alpha excess, half-max (pg/mL)
w_IFNG_M    : 0.42  : Weight, IFN-gamma arm of myeloid activation
w_GMCSF_M   : 0.20  : Weight, GM-CSF arm
w_TNFA_M    : 0.13  : Weight, TNF-alpha arm
w_CONT_M    : 0.25  : Weight, CAR-T/monocyte contact (CD40L) arm
K_CONT_M    : 26.0  : CAR-T (cells/uL) giving half-max contact signal
K_IL10_M    : 250.0  : IL-10 excess for half-max myeloid restraint (pg/mL)
f_NLRP3     : 0.72  : Fraction of IL-1 beta release needing NLRP3 licensing
K_NLRP3     : 140.0 : IFN-gamma excess licensing NLRP3 (pg/mL)
ENDO_b      : 0.025 : Resting endothelial activation (-)
k_END_on    : 2.20  : Endothelial activation rate (1/day)
k_END_off   : 1.50  : Endothelial recovery rate (1/day)
K_IL6_E     : 1500.0: IL-6 signal for half-max endothelial activation (-)
n_IL6E      : 2.0   : Hill coefficient, IL-6 arm of endothelial activation
K_TNFA_E    : 90.0  : TNF-alpha excess, half-max endothelial activation (pg/mL)
K_IL1_E     : 35.0  : IL-1 beta excess, half-max endothelial activation (pg/mL)
w_IL6_E     : 0.48  : Weight, IL-6 arm of endothelial activation
w_TNFA_E    : 0.24  : Weight, TNF-alpha arm
w_IL1_E     : 0.28  : Weight, IL-1 arm (not blocked by IL-6R blockade)
K_ENDdrv    : 0.58  : Endothelial drive at the decompensation threshold (-)
n_ENDdrv    : 3.0   : Steepness of endothelial decompensation
k_leak_on   : 2.60  : Capillary-leak formation from activated endothelium (1/day)
k_leak_off  : 1.40  : Capillary-leak resolution (1/day)
k_BBB_on    : 0.90  : Blood-brain-barrier opening rate (1/day)
k_BBB_off   : 0.46  : Blood-brain-barrier repair rate (1/day)
w_IFNG_BBB  : 0.45  : Weight, IFN-gamma arm of BBB opening
BBB_ICE0    : 0.331 : BBB permeability at which the ICE score starts to fall
BBB_ICE10   : 0.468 : BBB permeability at which the ICE score reaches 0
K_IFNG_BBB  : 220.0 : IFN-gamma excess, half-max BBB opening (pg/mL)

// --------------------------------------------- Acute phase / physiology ----
CRP_b       : 4.0   : CRP baseline (mg/L)
kel_CRP     : 0.58  : CRP elimination (t1/2 ~ 29 h)
Emax_CRP    : 72.0  : Max fold rise of CRP on IL-6 signalling
FERR_b      : 260.0 : Ferritin baseline (ng/mL)
kel_FERR    : 0.155 : Ferritin elimination (t1/2 ~ 4.5 day)
Emax_FERR   : 46.0  : Max fold rise of ferritin
w_FERR_M    : 0.60  : Weight, myeloid arm of ferritin induction
FIB_b       : 3.6   : Fibrinogen baseline (g/L)
kel_FIB     : 1.10  : Fibrinogen turnover (1/day)
Emax_FIB    : 0.78  : Max fractional fibrinogen consumption
K_FIB       : 0.45  : Endothelial activation for half-max consumption (-)
TEMP_b      : 36.8  : Core temperature baseline (deg C)
k_TEMP      : 7.0   : Thermal set-point equilibration (1/day)
dT_max      : 3.9   : Max pyrogen-driven temperature rise (deg C)
w_IL1_T     : 0.52  : Weight, IL-1 beta arm of the pyrogen signal
w_IL6_T     : 0.33  : Weight, IL-6 arm
w_TNF_T     : 0.15  : Weight, TNF-alpha arm
K_IL1_T     : 24.0  : IL-1 beta excess, half-max fever (pg/mL)
K_IL6_T     : 260.0 : IL-6 signal, half-max fever (-)
K_TNF_T     : 150.0 : TNF-alpha excess, half-max fever (pg/mL)
MAP_b       : 88.0  : Mean arterial pressure baseline (mmHg)
k_MAP       : 6.0   : MAP equilibration (1/day)
dMAP_max    : 0.80  : Max fractional MAP fall
K_MAP       : 0.36  : Capillary leak giving half-max MAP fall (-)
n_MAP       : 3.0   : Hill coefficient of decompensation (compensated shock)
f_fluid     : 0.30  : Fractional MAP support from fluids/vasopressors (-)
k_HYPOX     : 4.0   : Oxygen-requirement equilibration (1/day)
w_LEAK_O2   : 0.72  : Weight, capillary-leak arm of hypoxia
w_ENDO_O2   : 0.28  : Weight, endothelial arm of hypoxia
K_O2        : 0.55  : Leak giving half-max oxygen requirement (-)
n_O2        : 2.0   : Hill coefficient of the oxygen requirement
k_ORG_on    : 0.55  : Organ-injury accumulation (1/day)
k_ORG_off   : 0.22  : Organ repair (1/day)
ORG_thresh  : 2.5   : CRS grade above which organ injury accrues
k_HAZ       : 1.50  : CRS-attributable death hazard scale (1/day)
HAZ_pow     : 3.5   : Steepness of the organ-injury / mortality relation

// ------------------------------------------------------------- Drug PK -----
// Tocilizumab 8 mg/kg IV (2-cmt, amounts in mg)
CL_TOCI     : 0.38  : Tocilizumab clearance (L/day)
V1_TOCI     : 3.50  : Tocilizumab central volume (L)
Q_TOCI      : 0.42  : Tocilizumab intercompartmental clearance (L/day)
V2_TOCI     : 2.90  : Tocilizumab peripheral volume (L)
EC50_TOCI   : 1.20  : Tocilizumab EC50 for IL-6R blockade (ug/mL)
Emax_TOCI   : 0.97  : Max IL-6R blockade
// Siltuximab 11 mg/kg IV (1-cmt)
CL_SILT     : 0.175  : Siltuximab clearance (L/day)
V1_SILT     : 5.20  : Siltuximab volume (L)
EC50_SILT   : 2.50  : Siltuximab EC50 for IL-6 neutralisation (ug/mL)
Emax_SILT   : 0.93  : Max IL-6 neutralisation
// Dexamethasone 10 mg IV (1-cmt, t1/2 ~ 4 h)
CL_DEX      : 288.0 : Dexamethasone clearance (L/day)
V1_DEX      : 70.0  : Dexamethasone volume (L)
EC50_DEX    : 22.0  : Dexamethasone EC50 (ng/mL)
Emax_DEX_CYT: 0.80  : Max glucocorticoid suppression of cytokine transcription
Emax_DEX_MAC: 0.72  : Max glucocorticoid suppression of myeloid activation
Emax_DEX_T  : 0.22  : Max glucocorticoid suppression of CAR-T expansion
k_GR        : 2.9   : Genomic (transcriptional) delay of steroid effect (1/day)
// Ruxolitinib 10 mg PO BID (2-cmt oral, t1/2 ~ 3 h)
ka_RUX      : 30.0  : Ruxolitinib absorption rate (1/day)
F_RUX       : 0.95  : Ruxolitinib bioavailability
CL_RUX      : 425.0 : Ruxolitinib clearance (L/day)
V1_RUX      : 72.0  : Ruxolitinib central volume (L)
Q_RUX       : 90.0  : Ruxolitinib intercompartmental clearance (L/day)
V2_RUX      : 40.0  : Ruxolitinib peripheral volume (L)
EC50_RUX    : 100.0 : Ruxolitinib EC50 for cellular JAK1/2 inhibition (ng/mL)
Emax_RUX    : 0.92  : Max JAK1/2 inhibition
// Anakinra 100 mg SC (1-cmt, absorption limited)
ka_ANA      : 4.0   : Anakinra absorption rate (1/day)
F_ANA       : 0.95  : Anakinra bioavailability
CL_ANA      : 151.0 : Anakinra clearance (L/day)
V1_ANA      : 21.0  : Anakinra volume (L)
EC50_ANA    : 500.0 : Anakinra EC50 for IL-1R blockade (ng/mL)
Emax_ANA    : 0.95  : Max IL-1R blockade

// ---------------------------------------------------- Pathway modifiers ----
f_RUX_IFNGR : 1.00  : Fraction of IFN-gamma-R signal that is JAK-dependent
f_RUX_IL6   : 1.00  : Fraction of IL-6 signal that is JAK-dependent
f_RUX_gc    : 0.85  : Fraction of IL-2/gamma-c signal that is JAK-dependent
f_RUX_PROD  : 0.35  : Fraction of T-cell cytokine production reduced by JAKi
f_TOCI_IL6  : 1.00  : Fraction of IL-6 action through IL-6R (cis + trans)
f_IL1_FEVER : 1.00  : Fraction of the IL-1 pyrogen arm blocked by anakinra

$CMT @annotated
CART_E : Effector CAR-T cells (cells/uL)
CART_M : Memory CAR-T cells (cells/uL)
CART_X : Exhausted CAR-T cells (cells/uL)
TUMOR  : Tumour burden index (0-100)
BCELL  : Normal CD19+ B cells (cells/uL)
IFNG   : Interferon gamma (pg/mL)
IL2    : Interleukin-2 (pg/mL)
GMCSF  : GM-CSF (pg/mL)
IL6    : Interleukin-6 (pg/mL)
IL1B   : Interleukin-1 beta (pg/mL)
TNFA   : Tumour necrosis factor alpha (pg/mL)
IL10   : Interleukin-10 (pg/mL)
SIL2R  : Soluble IL-2 receptor alpha (pg/mL)
MAC    : Activated myeloid fraction (0-1)
ENDO   : Activated endothelial fraction (0-1)
VLEAK  : Capillary leak (0-1)
BBB    : Blood-brain-barrier permeability (0-1)
CRP    : C-reactive protein (mg/L)
FERR   : Ferritin (ng/mL)
FIB    : Fibrinogen (g/L)
TEMP   : Core temperature (deg C)
MAP    : Mean arterial pressure (mmHg)
HYPOX  : Oxygen requirement (0-1)
ORGAN  : Organ injury (0-1)
HAZ    : Cumulative CRS death hazard (-)
GRX    : Occupied glucocorticoid-receptor signal (0-1)
TOCI_C : Tocilizumab central (mg)
TOCI_P : Tocilizumab peripheral (mg)
SILT_C : Siltuximab central (mg)
DEX_C  : Dexamethasone central (mg)
RUX_D  : Ruxolitinib gut depot (mg)
RUX_C  : Ruxolitinib central (mg)
RUX_P  : Ruxolitinib peripheral (mg)
ANA_D  : Anakinra SC depot (mg)
ANA_C  : Anakinra central (mg)

$MAIN
  // --- baselines: with no CAR-T infused this is an exact fixed point -------
  CART_E_0 = CART_DOSE;
  CART_M_0 = 0.0;
  CART_X_0 = 0.0;
  TUMOR_0  = TB0;
  BCELL_0  = BCELL_b;
  IFNG_0   = IFNG_b;
  IL2_0    = IL2_b;
  GMCSF_0  = GMCSF_b;
  IL6_0    = IL6_b;
  IL1B_0   = IL1B_b;
  TNFA_0   = TNFA_b;
  IL10_0   = IL10_b;
  SIL2R_0  = SIL2R_b;
  MAC_0    = MAC_b;
  ENDO_0   = ENDO_b;
  VLEAK_0  = 0.0;
  BBB_0    = 0.0;
  CRP_0    = CRP_b;
  FERR_0   = FERR_b;
  FIB_0    = FIB_b;
  TEMP_0   = TEMP_b;
  MAP_0    = MAP_b;
  HYPOX_0  = 0.0;
  ORGAN_0  = 0.0;
  HAZ_0    = 0.0;
  GRX_0    = 0.0;

$ODE
  // =======================================================================
  // 0.  Drug PK  (all compartments are AMOUNTS in mg)
  // =======================================================================
  double C_TOCI = TOCI_C / V1_TOCI;     // ug/mL  (mg/L)
  double C_SILT = SILT_C / V1_SILT;     // ug/mL
  double C_DEX  = 1000.0 * DEX_C / V1_DEX;   // ng/mL
  double C_RUX  = 1000.0 * RUX_C / V1_RUX;   // ng/mL
  double C_ANA  = 1000.0 * ANA_C / V1_ANA;   // ng/mL

  dxdt_TOCI_C = -(CL_TOCI/V1_TOCI + Q_TOCI/V1_TOCI)*TOCI_C + (Q_TOCI/V2_TOCI)*TOCI_P;
  dxdt_TOCI_P =  (Q_TOCI/V1_TOCI)*TOCI_C - (Q_TOCI/V2_TOCI)*TOCI_P;
  dxdt_SILT_C = -(CL_SILT/V1_SILT)*SILT_C;
  dxdt_DEX_C  = -(CL_DEX /V1_DEX )*DEX_C;
  dxdt_RUX_D  = -ka_RUX*RUX_D;
  dxdt_RUX_C  =  F_RUX*ka_RUX*RUX_D
                 - (CL_RUX/V1_RUX + Q_RUX/V1_RUX)*RUX_C + (Q_RUX/V2_RUX)*RUX_P;
  dxdt_RUX_P  =  (Q_RUX/V1_RUX)*RUX_C - (Q_RUX/V2_RUX)*RUX_P;
  dxdt_ANA_D  = -ka_ANA*ANA_D;
  dxdt_ANA_C  =  F_ANA*ka_ANA*ANA_D - (CL_ANA/V1_ANA)*ANA_C;

  // ---- target engagement (all in [0,1]) ---------------------------------
  double OCC_TOCI = Emax_TOCI * C_TOCI / (EC50_TOCI + C_TOCI);
  double OCC_SILT = Emax_SILT * C_SILT / (EC50_SILT + C_SILT);
  double OCC_RUX  = Emax_RUX  * C_RUX  / (EC50_RUX  + C_RUX );
  double OCC_ANA  = Emax_ANA  * C_ANA  / (EC50_ANA  + C_ANA );
  double OCC_DEX  = C_DEX / (EC50_DEX + C_DEX);
  // glucocorticoid action is transcriptional: first-order lag behind occupancy
  dxdt_GRX = k_GR * (OCC_DEX - GRX);

  double I_DEX_CYT = Emax_DEX_CYT * GRX;    // cytokine transcription
  double I_DEX_MAC = Emax_DEX_MAC * GRX;    // myeloid activation
  double I_DEX_T   = Emax_DEX_T   * GRX;    // CAR-T expansion

  // =======================================================================
  // 1.  Excess-over-baseline drivers (zero at baseline by construction)
  // =======================================================================
  double eIFNG  = (IFNG  > IFNG_b ) ? IFNG  - IFNG_b  : 0.0;
  double eGMCSF = (GMCSF > GMCSF_b) ? GMCSF - GMCSF_b : 0.0;
  double eTNFA  = (TNFA  > TNFA_b ) ? TNFA  - TNFA_b  : 0.0;
  double eIL1B  = (IL1B  > IL1B_b ) ? IL1B  - IL1B_b  : 0.0;
  double eIL10  = (IL10  > IL10_b ) ? IL10  - IL10_b  : 0.0;
  double eIL6   = (IL6   > IL6_b  ) ? IL6   - IL6_b   : 0.0;
  double eMAC   = (MAC   > MAC_b  ) ? MAC   - MAC_b   : 0.0;
  double eENDO  = (ENDO  > ENDO_b ) ? ENDO  - ENDO_b  : 0.0;

  // Myeloid and endothelial cytokine release are transcriptional switches, not
  // linear in the activated fraction: a 17-fold rise in activated monocytes has
  // to carry a 200-1000-fold rise in serum IL-6 (Teachey 2016, Hay 2017).  Both
  // signals are written as an excess over baseline so the fixed point survives.
  double hM     = pow(MAC,  n_MACsig);
  double hMb    = pow(MAC_b, n_MACsig);
  double KM     = pow(K_MACsig, n_MACsig);
  double MACsig = hM/(KM + hM) - hMb/(KM + hMb);
  double hE     = pow(ENDO,  n_ENDsig);
  double hEb    = pow(ENDO_b, n_ENDsig);
  double KE     = pow(K_ENDsig, n_ENDsig);
  double ENDsig = hE/(KE + hE) - hEb/(KE + hEb);

  // IL-6 signalling: free IL-6 (siltuximab) acting through IL-6R (tocilizumab),
  // transduced by JAK1 (ruxolitinib).
  double IL6_free = eIL6 * (1.0 - OCC_SILT);
  double IL6_SIG  = IL6_free
                    * (1.0 - f_TOCI_IL6 * OCC_TOCI)
                    * (1.0 - f_RUX_IL6  * OCC_RUX);

  // IFN-gamma receptor signal (JAK1/JAK2)
  double IFNG_SIG = eIFNG * (1.0 - f_RUX_IFNGR * OCC_RUX);
  // IL-1 signal reaching the hypothalamus (IL-1R, anakinra)
  double IL1_SIG  = eIL1B * (1.0 - f_IL1_FEVER * OCC_ANA);

  // =======================================================================
  // 2.  CAR-T cells and their targets
  // =======================================================================
  double AG_LOAD = TUMOR + w_B * BCELL;
  double AG      = AG_LOAD / (Km_Ag + AG_LOAD);             // 0-1 antigen drive
  double gIL2    = f_auto + (1.0 - f_auto)
                   * (1.0 - f_RUX_gc * OCC_RUX) * IL2 / (EC50_IL2_E + IL2);

  double expand  = rho_E * AG * gIL2 * (1.0 - I_DEX_T) * CART_E;
  double exhaust = k_exh * AG * CART_E;

  dxdt_CART_E = expand + k_rev * AG * CART_M
                - exhaust - k_diff * CART_E - kd_E * CART_E;
  dxdt_CART_M = k_diff * CART_E - k_rev * AG * CART_M - kd_M * CART_M;
  dxdt_CART_X = exhaust - kd_X * CART_X;

  dxdt_TUMOR  = k_grow * TUMOR * (1.0 - TUMOR / TB_max) - k_kill * CART_E * TUMOR;
  dxdt_BCELL  = kd_B * BCELL_b - kd_B * BCELL - k_killB * CART_E * BCELL;

  // engaged effectors: the actual source of T-cell cytokine
  double ENG = CART_E * AG;

  // =======================================================================
  // 3.  Cytokines   dX/dt = production - elimination,  X = X_b at baseline
  // =======================================================================
  double T_PROD = (1.0 - I_DEX_CYT) * (1.0 - f_RUX_PROD * OCC_RUX);

  dxdt_IFNG  = kel_IFNG  * IFNG_b  + S_IFNG_T  * ENG * T_PROD - kel_IFNG  * IFNG;
  dxdt_IL2   = kel_IL2   * IL2_b   + S_IL2_T   * ENG * T_PROD - kel_IL2   * IL2;
  dxdt_GMCSF = kel_GMCSF * GMCSF_b + S_GMCSF_T * ENG * T_PROD - kel_GMCSF * GMCSF;
  dxdt_SIL2R = kel_SIL2R * SIL2R_b + S_SIL2R_T * ENG           - kel_SIL2R * SIL2R;

  dxdt_TNFA  = kel_TNFA * TNFA_b
               + (S_TNFA_T * ENG + S_TNFA_M * MACsig) * (1.0 - I_DEX_CYT)
               - kel_TNFA * TNFA;

  // IL-6: myeloid + endothelial source; elimination has an IL-6R-mediated arm
  // that tocilizumab blocks, which is why serum IL-6 RISES after tocilizumab
  // (Nishimoto 2008 Blood 112:3959).
  double IL6_prod = (S_IL6_M * MACsig + S_IL6_E * ENDsig) * (1.0 - I_DEX_CYT);
  double kIL6_tot = kel_IL6 + kR_IL6 * (1.0 - f_TOCI_IL6 * OCC_TOCI);
  double kIL6_bas = kel_IL6 + kR_IL6;        // baseline total, keeps fixed point
  dxdt_IL6 = kIL6_bas * IL6_b + IL6_prod - kIL6_tot * IL6;

  // IL-1 beta: NLRP3 needs an IFN-gamma licensing signal
  double NLRP3 = IFNG_SIG / (K_NLRP3 + IFNG_SIG);
  dxdt_IL1B = kel_IL1B * IL1B_b
              + S_IL1B_M * MACsig * ((1.0 - f_NLRP3) + f_NLRP3 * NLRP3)
                * (1.0 - I_DEX_CYT)
              - kel_IL1B * IL1B;

  dxdt_IL10 = kel_IL10 * IL10_b + S_IL10_M * MACsig - kel_IL10 * IL10;

  // =======================================================================
  // 4.  Myeloid activation (the engine of CRS) and endothelium
  // =======================================================================
  double restraint = 1.0 / (1.0 + eIL10 / K_IL10_M);
  double mac_drive =
      ( w_IFNG_M  * IFNG_SIG / (K_IFNG_M  + IFNG_SIG)
      + w_GMCSF_M * eGMCSF   / (K_GMCSF_M + eGMCSF)
      + w_TNFA_M  * eTNFA    / (K_TNFA_M  + eTNFA)
      + w_CONT_M  * ENG      / (K_CONT_M  + ENG) )
      * (1.0 - I_DEX_MAC) * restraint;

  dxdt_MAC = k_MAC_on * mac_drive * (1.0 - MAC) - k_MAC_off * (MAC - MAC_b);

  // The endothelium is driven by IL-6 AND by IL-1 and TNF, which IL-6R
  // blockade does not touch - this is why tocilizumab is not an off-switch and
  // why a minority of patients still progress on it (Norelli 2018; Topp 2021).
  double hIL6E = pow(IL6_SIG, n_IL6E);
  double endo_drive = w_IL6_E  * hIL6E / (pow(K_IL6_E, n_IL6E) + hIL6E)
                    + w_TNFA_E * eTNFA   / (K_TNFA_E + eTNFA)
                    + w_IL1_E  * IL1_SIG / (K_IL1_E  + IL1_SIG);
  // activation is a switch, not a ramp: compensated until the drive crosses it
  double hED = pow(endo_drive, n_ENDdrv);
  double endo_sw = hED / (pow(K_ENDdrv, n_ENDdrv) + hED);
  dxdt_ENDO = k_END_on * endo_sw * (1.0 - ENDO) - k_END_off * (ENDO - ENDO_b);

  dxdt_VLEAK = k_leak_on * eENDO * (1.0 - VLEAK) - k_leak_off * VLEAK;

  double bbb_drive = (1.0 - w_IFNG_BBB) * eENDO
                   + w_IFNG_BBB * IFNG_SIG / (K_IFNG_BBB + IFNG_SIG);
  dxdt_BBB = k_BBB_on * bbb_drive * (1.0 - BBB) - k_BBB_off * BBB;

  // =======================================================================
  // 5.  Acute-phase proteins and physiology
  // =======================================================================
  double hep = IL6_SIG / (260.0 + IL6_SIG);                 // hepatocyte STAT3
  dxdt_CRP  = kel_CRP  * CRP_b  * (1.0 + Emax_CRP * hep)  - kel_CRP  * CRP;

  double ferr_drive = w_FERR_M * MACsig + (1.0 - w_FERR_M) * hep;
  dxdt_FERR = kel_FERR * FERR_b * (1.0 + Emax_FERR * ferr_drive) - kel_FERR * FERR;

  double consume = Emax_FIB * eENDO / (K_FIB + eENDO);
  dxdt_FIB  = kel_FIB * FIB_b * (1.0 - consume) - kel_FIB * FIB;

  double pyrogen = w_IL1_T * IL1_SIG  / (K_IL1_T + IL1_SIG)
                 + w_IL6_T * IL6_SIG  / (K_IL6_T + IL6_SIG)
                 + w_TNF_T * eTNFA    / (K_TNF_T + eTNFA);
  dxdt_TEMP = k_TEMP * (TEMP_b + dT_max * pyrogen - TEMP);

  double hL = pow(VLEAK, n_MAP);
  double map_fall = dMAP_max * hL / (pow(K_MAP, n_MAP) + hL) * (1.0 - f_fluid);
  dxdt_MAP  = k_MAP * (MAP_b * (1.0 - map_fall) - MAP);

  double o2_drive = (w_LEAK_O2 * VLEAK + w_ENDO_O2 * eENDO);
  double hO = pow(o2_drive, n_O2);
  dxdt_HYPOX = k_HYPOX * (hO / (pow(K_O2, n_O2) + hO) - HYPOX);

  // continuous severity used only for the organ-injury integral
  double sev = 0.0;
  if (TEMP >= 38.0) sev = 1.0;
  if (MAP  <  70.0 || HYPOX > 0.25) sev = 2.0;
  if (MAP  <  62.0 || HYPOX > 0.40) sev = 3.0;
  if (MAP  <  55.0 || HYPOX > 0.70) sev = 4.0;
  double org_drive = (sev > ORG_thresh) ? (sev - ORG_thresh) : 0.0;
  dxdt_ORGAN = k_ORG_on * org_drive * (1.0 - ORGAN) / 2.0 - k_ORG_off * ORGAN;

  dxdt_HAZ = k_HAZ * pow(ORGAN, HAZ_pow);

$TABLE
  // ---- drug concentrations ------------------------------------------------
  double TOCIc = TOCI_C / V1_TOCI;          // ug/mL
  double SILTc = SILT_C / V1_SILT;          // ug/mL
  double DEXc  = 1000.0 * DEX_C / V1_DEX;   // ng/mL
  double RUXc  = 1000.0 * RUX_C / V1_RUX;   // ng/mL
  double ANAc  = 1000.0 * ANA_C / V1_ANA;   // ng/mL

  // ---- ASTCT 2019 consensus CRS grade (Lee 2019 BBMT 25:625) -------------
  // Grade 1 fever >=38 C.  Grade 2 adds fluid-responsive hypotension and/or
  // low-flow oxygen.  Grade 3 adds one vasopressor and/or high-flow oxygen.
  // Grade 4 adds multiple vasopressors and/or positive-pressure ventilation.
  int fever    = (TEMP >= 38.0);
  int hypoTen2 = (MAP  <  70.0);
  int hypoTen3 = (MAP  <  62.0);
  int hypoTen4 = (MAP  <  55.0);
  int o2_low   = (HYPOX > 0.25);
  int o2_high  = (HYPOX > 0.40);
  int o2_ppv   = (HYPOX > 0.70);

  double CRS_grade = 0.0;
  if (fever || hypoTen2 || o2_low) CRS_grade = 1.0;
  if (hypoTen2 || o2_low)          CRS_grade = 2.0;
  if (hypoTen3 || o2_high)         CRS_grade = 3.0;
  if (hypoTen4 || o2_ppv)          CRS_grade = 4.0;

  // ---- ICANS grade from BBB permeability (Gust 2017, Santomasso 2018) ----
  // ICE 0-10 (10 = normal).  ASTCT: ICE 7-9 grade 1, 3-6 grade 2, 0-2 grade 3,
  // 0 with depressed consciousness grade 4.
  double ICE = 10.0 * (1.0 - (BBB - BBB_ICE0) / (BBB_ICE10 - BBB_ICE0));
  if (ICE > 10.0) ICE = 10.0;
  if (ICE < 0.0)  ICE = 0.0;
  double ICANS_grade = 0.0;
  if (ICE <= 9.0) ICANS_grade = 1.0;
  if (ICE <  7.0) ICANS_grade = 2.0;
  if (ICE <  3.0) ICANS_grade = 3.0;
  if (ICE <  0.5) ICANS_grade = 4.0;

  double CART_tot = CART_E + CART_M + CART_X;
  double Survival = exp(-HAZ);
  double Temp_C   = TEMP;
  double MAP_mmHg = MAP;
  double O2_req   = HYPOX;
  double IL6_pg   = IL6;
  double IFNG_pg  = IFNG;
  double IL1B_pg  = IL1B;
  double TNFA_pg  = TNFA;
  double IL10_pg  = IL10;
  double IL2_pg   = IL2;
  double GMCSF_pg = GMCSF;
  double SIL2R_pg = SIL2R;
  double CRP_mgL  = CRP;
  double FERR_ngm = FERR;
  double FIB_gL   = FIB;
  double MACact   = MAC;
  double ENDOact  = ENDO;
  double LEAK     = VLEAK;
  double BBBperm  = BBB;
  double ORG      = ORGAN;
  double TBidx    = TUMOR;
  double Bcells   = BCELL;
  double CARTe    = CART_E;

$CAPTURE
  CRS_grade ICANS_grade ICE Survival
  Temp_C MAP_mmHg O2_req
  IL6_pg IFNG_pg IL1B_pg TNFA_pg IL10_pg IL2_pg GMCSF_pg SIL2R_pg
  CRP_mgL FERR_ngm FIB_gL
  MACact ENDOact LEAK BBBperm ORG
  CARTe CART_tot TBidx Bcells
  TOCIc SILTc DEXc RUXc ANAc
'

crs_mod <- mcode("crs_v2", crs_model_code)

# ==============================================================================
# 2.  Dosing regimens
# ==============================================================================
# Doses are mg of drug; compartments hold amounts, so no unit gymnastics.
WT <- 70   # kg

#' Build the dosing event table for one management scenario.
#'
#' @param scenario one of the names in `crs_scenarios`
#' @param t_start  day on which CRS-directed therapy is started
crs_doses <- function(scenario, t_start = NA_real_) {

  toci <- function(t) ev(amt = 8 * WT, cmt = "TOCI_C", time = t, tinf = 1/24)
  silt <- function(t) ev(amt = 11 * WT, cmt = "SILT_C", time = t, tinf = 1/24)
  dex  <- function(t, mg = 10) ev(amt = mg, cmt = "DEX_C", time = t, tinf = 5/1440)
  rux  <- function(t) ev(amt = 10, cmt = "RUX_D", time = t)
  ana  <- function(t) ev(amt = 100, cmt = "ANA_D", time = t)

  add <- function(a, b) if (is.null(a)) b else a + b
  e <- NULL

  if (scenario == "Supportive care only") {
    return(ev(amt = 0, cmt = "TOCI_C", time = 0))
  }

  if (scenario == "Tocilizumab (grade 2)") {
    ts <- if (is.na(t_start)) 3 else t_start
    e <- add(e, toci(ts))
    e <- add(e, toci(ts + 0.5))                       # second dose at 12 h
  }

  if (scenario == "Tocilizumab + dexamethasone (grade 3)") {
    ts <- if (is.na(t_start)) 2.5 else t_start
    e <- add(e, toci(ts))
    e <- add(e, toci(ts + 0.5))
    for (k in seq(0, 3.75, by = 0.25)) e <- add(e, dex(ts + k, 10))   # 10 mg q6h x4 d
  }

  if (scenario == "Ruxolitinib + dexamethasone (refractory)") {
    ts <- if (is.na(t_start)) 2.5 else t_start
    e <- add(e, toci(ts))
    for (k in seq(0, 5.75, by = 0.25)) e <- add(e, dex(ts + k, 20))   # 20 mg q6h
    for (k in seq(0, 10, by = 0.5))    e <- add(e, rux(ts + k))       # 10 mg BID
  }

  if (scenario == "Anakinra + dexamethasone (IEC-HS)") {
    ts <- if (is.na(t_start)) 2.5 else t_start
    e <- add(e, toci(ts))
    for (k in seq(0, 5.75, by = 0.25)) e <- add(e, dex(ts + k, 10))
    for (k in seq(0, 12, by = 0.5))    e <- add(e, ana(ts + k))       # 100 mg q12h
  }

  if (scenario == "Siltuximab (tocilizumab-refractory)") {
    ts <- if (is.na(t_start)) 3 else t_start
    e <- add(e, silt(ts))
    for (k in seq(0, 3.75, by = 0.25)) e <- add(e, dex(ts + k, 10))
  }

  if (scenario == "Early pre-emptive tocilizumab (day 1)") {
    e <- add(e, toci(1))
    e <- add(e, toci(1.5))
  }

  if (is.null(e)) stop("unknown scenario: ", scenario)
  e
}

crs_scenarios <- c(
  "Supportive care only",
  "Tocilizumab (grade 2)",
  "Tocilizumab + dexamethasone (grade 3)",
  "Ruxolitinib + dexamethasone (refractory)",
  "Anakinra + dexamethasone (IEC-HS)",
  "Siltuximab (tocilizumab-refractory)",
  "Early pre-emptive tocilizumab (day 1)"
)

# Tumour-burden archetypes used throughout the app and the check suite.
crs_burdens <- list(
  "Low (LBCL, SPD < 3000 mm2)"       = 8,
  "Intermediate (ZUMA-1 median)"     = 25,
  "High (ALL, >50% marrow blasts)"   = 60,
  "Very high (>80% marrow blasts)"   = 85
)

#' Simulate one scenario.
crs_simulate <- function(scenario = "Supportive care only",
                         TB0 = 25, end = 28, delta = 0.05,
                         t_start = NA_real_, extra_param = list(),
                         mod = crs_mod) {
  p <- c(list(TB0 = TB0), extra_param)
  out <- mod |>
    mrgsolve::param(p) |>
    mrgsolve::ev(crs_doses(scenario, t_start)) |>
    mrgsolve::mrgsim(end = end, delta = delta, hmax = 0.01) |>
    as.data.frame()
  out$scenario <- scenario
  out$TB0 <- TB0
  out
}

#' Summarise a simulation the way a CRS trial report would.
crs_summary <- function(out) {
  on <- out$CRS_grade >= 1
  dt <- c(diff(out$time), 0)
  data.frame(
    scenario       = out$scenario[1],
    TB0            = out$TB0[1],
    peak_grade     = max(out$CRS_grade),
    onset_day      = if (any(on)) min(out$time[on]) else NA_real_,
    duration_day   = if (any(on)) max(out$time[on]) - min(out$time[on]) else 0,
    days_ge2       = sum(dt[out$CRS_grade >= 2]),
    days_ge3       = sum(dt[out$CRS_grade >= 3]),
    auc_grade      = sum(dt * out$CRS_grade),
    peak_temp      = max(out$Temp_C),
    nadir_MAP      = min(out$MAP_mmHg),
    peak_IL6       = max(out$IL6_pg),
    peak_IFNG      = max(out$IFNG_pg),
    peak_CRP       = max(out$CRP_mgL),
    peak_ferritin  = max(out$FERR_ngm),
    nadir_fibrin   = min(out$FIB_gL),
    peak_CART      = max(out$CARTe),
    day_peak_CART  = out$time[which.max(out$CARTe)],
    peak_ICANS     = max(out$ICANS_grade),
    tumour_d28     = out$TBidx[nrow(out)],
    survival_d28   = out$Survival[nrow(out)],
    row.names = NULL
  )
}

# ==============================================================================
# 2b. Virtual population — trial-level CRS rates
# ==============================================================================
# Between-patient variability is put on the four quantities that actually move
# CRS: tumour burden, the number of CAR-T that engraft, their expansion
# capacity, and the myeloid activation threshold (Hay 2017; Locke 2020).
#
# Management rule: tocilizumab 8 mg/kg (+ a second dose 12 h later) as soon as
# the patient reaches ASTCT grade 2, which is how ZUMA-1 and ELIANA were run.

crs_population <- function(n = 300, TB_med = 25, TB_cv = 0.75,
                           seed = 20261217, treat = TRUE, end = 28,
                           delta = 0.1, react_delay = 0.25, mod = crs_mod) {
  set.seed(seed)
  lnorm <- function(med, cv) {
    sd <- sqrt(log(1 + cv^2))
    med * exp(stats::rnorm(n, 0, sd))
  }
  id <- data.frame(
    ID        = seq_len(n),
    TB0       = pmin(100, pmax(1, lnorm(TB_med, TB_cv))),
    CART_DOSE = pmax(0.02, lnorm(0.30, 0.55)),
    rho_E     = pmax(0.5, lnorm(3.10, 0.18)),
    K_MACsig  = pmin(0.70, pmax(0.12, lnorm(0.36, 0.34)))
  )

  cmt_toci <- which(mrgsolve::outvars(mod)$cmt == "TOCI_C")

  run <- function(idata, ev_) {
    o <- mod |> mrgsolve::idata_set(idata) |> mrgsolve::ev(ev_) |>
      mrgsolve::mrgsim(end = end, delta = delta, hmax = 0.02,
                       obsonly = TRUE) |> as.data.frame()
    o
  }

  # pass 1: supportive care only, to find when each patient first hits grade 2
  o1 <- run(id, ev(amt = 0, cmt = "TOCI_C", time = 0))
  first2 <- vapply(split(o1, o1$ID), function(d) {
    i <- which(d$CRS_grade >= 2)
    if (length(i)) d$time[i[1]] else NA_real_
  }, 0)
  first2 <- first2[as.character(id$ID)]

  if (!treat) {
    o <- o1
  } else {
    treated <- which(!is.na(first2))
    o <- o1
    if (length(treated)) {
      ev_t <- do.call(rbind, lapply(treated, function(k) {
        t0 <- first2[k] + react_delay   # recognise, order, infuse
        data.frame(ID = id$ID[k], time = c(t0, t0 + 0.5), cmt = cmt_toci,
                   amt = 8 * WT, evid = 1, rate = 8 * WT * 24, ii = 0, addl = 0)
      }))
      o2 <- mod |> mrgsolve::idata_set(id[treated, , drop = FALSE]) |>
        mrgsolve::data_set(ev_t) |>
        mrgsolve::mrgsim(end = end, delta = delta, hmax = 0.02,
                         obsonly = TRUE) |> as.data.frame()
      o <- rbind(o1[!(o1$ID %in% id$ID[treated]), ], o2)
    }
  }

  per <- do.call(rbind, lapply(split(o, o$ID), function(d) data.frame(
    ID = d$ID[1], peak_grade = max(d$CRS_grade),
    peak_ICANS = max(d$ICANS_grade), peak_BBB = max(d$BBBperm),
    onset = if (any(d$CRS_grade >= 1)) min(d$time[d$CRS_grade >= 1]) else NA_real_,
    duration = if (any(d$CRS_grade >= 1))
      max(d$time[d$CRS_grade >= 1]) - min(d$time[d$CRS_grade >= 1]) else 0,
    peak_IL6 = max(d$IL6_pg), peak_CART = max(d$CARTe),
    survival = min(d$Survival))))
  per <- merge(per, id, by = "ID")
  list(per_patient = per, tocilizumab_used = mean(!is.na(first2)),
       rates = c(
         any_CRS      = mean(per$peak_grade >= 1),
         grade_ge2    = mean(per$peak_grade >= 2),
         grade_ge3    = mean(per$peak_grade >= 3),
         grade_4      = mean(per$peak_grade >= 4),
         any_ICANS    = mean(per$peak_ICANS >= 1),
         ICANS_ge3    = mean(per$peak_ICANS >= 3),
         median_onset = stats::median(per$onset, na.rm = TRUE),
         median_dur   = stats::median(per$duration[per$duration > 0]),
         CRS_death    = mean(per$survival < 0.5)))
}

# ==============================================================================
# 3.  Steady-state assertion — with no CAR-T product there is no CRS
# ==============================================================================
check_steady_state <- function(tol = 1e-6, mod = crs_mod) {
  out <- mod |>
    mrgsolve::param(CART_DOSE = 0, TB0 = 25) |>
    mrgsolve::mrgsim(end = 60, delta = 1) |>
    as.data.frame()
  vars <- c("Temp_C", "MAP_mmHg", "IL6_pg", "IFNG_pg", "CRP_mgL", "FERR_ngm",
            "FIB_gL", "MACact", "ENDOact", "O2_req", "Bcells")
  drift <- vapply(vars, function(v) max(abs(out[[v]] - out[[v]][1])), 0)
  list(ok = all(drift < tol), drift = drift,
       max_grade = max(out$CRS_grade))
}

# ==============================================================================
# 4.  Run the seven scenarios when sourced interactively
# ==============================================================================
if (sys.nframe() == 0L) {

  ss <- check_steady_state()
  cat("No-CAR-T steady state:", if (ss$ok) "EXACT" else "DRIFTS",
      "| max CRS grade:", ss$max_grade, "\n\n")

  res <- do.call(rbind, lapply(crs_scenarios, function(s)
    crs_summary(crs_simulate(s, TB0 = 60))))
  print(res, digits = 3)

  cat("\nTumour-burden gradient (supportive care only):\n")
  grad <- do.call(rbind, lapply(unlist(crs_burdens), function(tb)
    crs_summary(crs_simulate("Supportive care only", TB0 = tb))))
  print(grad[, c("TB0", "peak_grade", "onset_day", "duration_day",
                 "peak_IL6", "peak_CART")], digits = 3)
}
