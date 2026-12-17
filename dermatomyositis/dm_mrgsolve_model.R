## =============================================================================
##  Dermatomyositis (DM) QSP Model — mrgsolve ODE
##  피부근염 정량적 시스템 약리학 모델
##  ---------------------------------------------------------------------------
##  VERSION 2.0 — 2026-12-17 (validation rebuild)
##
##  v1 (2026-06-18) never compiled and, once the compile errors were patched,
##  diverged: the IFN → B-cell → autoantibody → IFN loop was linear with gain
##  1.6, so the untreated arm ran away to IFN 1.9e6 / CK 6.6e17 U/L / MMT-8
##  -1.8e14 by week 52.  See dm_validation_report.md for the full list.
##  v2 saturates every positive-feedback arm, so the untreated arm is a stable
##  chronic-active-disease steady state and drug effects move it.
## =============================================================================
##
##  Disease overview:
##    Dermatomyositis is an autoimmune inflammatory myopathy characterized by:
##    1. Type I IFN overproduction (pDC → IFN-α/β → IFNAR/JAK1/TYK2/STAT1/2)
##    2. Complement-mediated capillary destruction (MAC deposition →
##       perifascicular atrophy)
##    3. MSA-driven B-cell/plasma-cell activation (anti-MDA5, anti-TIF1γ, anti-Jo1)
##    4. Perifascicular muscle necrosis → CK leak, MMT-8 decline
##    5. Skin involvement (Gottron's papules, heliotrope rash; CDASI)
##    6. ILD risk (especially anti-MDA5: rapidly progressive)
##
##  Compartments (26 total):
##    PK (13): PRED_GUT PRED_C PRED_P | IVIG_C IVIG_P | MTX_GUT MTX_C MTX_POLY
##             RTX_C RTX_P CD20_BOUND | JAKI_GUT JAKI_C JAKI_P   (= 14 names;
##             JAKI_P and RTX_P below)   -- see $CMT for the authoritative list
##    PD (13): IFN_SCORE COMPLEMENT B_CELL AUTO_AB MUSCLE_INJ CK MMT8 CDASI
##             FVC TREG TH17 CD8_ACT CAPILLARY
##
##  ---------------------------------------------------------------------------
##  CALIBRATION TARGETS (untreated steady state = active, untreated adult DM)
##  ---------------------------------------------------------------------------
##    IFN_SCORE  4.0   (≈4x healthy type-I IFN signature; Huard 2017 Br J Dermatol
##                      PMID 27564228; Greenberg 2005 Ann Neurol PMID 15852401)
##    CK         2500 U/L  (active adult DM typically 1,000-10,000 U/L)
##    MMT-8      40/80 (moderate-severe; Rider 2010 PMID 20391500)
##    CDASI-a    30/100 (severe skin; Anyanwu 2015 PMID 25994337)
##    FVC        70 %pred in the ILD subset
##    CAPILLARY  0.55  (≈45% capillary loss; Emslie-Smith 1990 PMID 2353792)
##    TREG 0.5 / TH17 1.5 / CD8_ACT 1.5 (normalized to healthy = 1.0)
##
##  Drug-exposure targets (checked in dm_validation_report.md §3):
##    Prednisolone  60-70 mg PO  -> Cmax ~0.8-1.1 mg/L, t1/2 ~3 h
##    Baricitinib   4 mg PO QD   -> Cmax ~0.05 mg/L, AUC24 ~0.40 mg*h/L,
##                                  t1/2 ~12 h (Decker 2024 PMID 38532270)
##    Rituximab     1000 mg IV   -> Cmax ~300 mg/L, t1/2 ~3 wk
##                                  (Breedveld 2007 PMID 17766699)
##    IVIG          2 g/kg IV    -> peak IgG increment ~25-30 g/L, t1/2 ~3-4 wk
##                                  (Dalakas 1993 NEJM PMID 8247075)
##
##  NOTE ON TRIAL ATTRIBUTION: v1 calibrated against a "CLEAR trial of
##  baricitinib in DM" and a "Moghadam-Kia 2022 Lancet Rheumatol" report of a
##  47% IFN-score drop.  Neither exists.  The real JAK-inhibitor evidence in DM
##  is open-label: Kim 2021 Ann Rheum Dis (PMID 32843325, refractory JDM),
##  Papadopoulou 2019 Brain (PMID 30715143); the randomised BARJDM trial was
##  still in design as of Papadopoulou 2024 (PMID 39073903).  The JAK arm here
##  is therefore a plausibility model, not a fit to a controlled trial.
##
##  NOTE ON RITUXIMAB: the RIM trial (Oddis 2013, PMID 23124935) did NOT meet
##  its primary endpoint - time to DOI did not differ between early and late
##  rituximab.  83% met the DOI at some point over 44 weeks in both arms
##  combined.  The RTX arm below is calibrated to that 83%/44-week open figure
##  and must not be read as a placebo-controlled effect size.
## =============================================================================

library(mrgsolve)
library(dplyr)
library(ggplot2)
library(tidyr)

## ---------------------------------------------------------------------------
## MODEL CODE (mrgsolve inline)
## ---------------------------------------------------------------------------
dm_code <- '
$PROB Dermatomyositis QSP Model v2.0

$PARAM
// ── Prednisolone PK (oral prednisone -> prednisolone, 2-CMT) ─────────────
PRED_KA   = 1.50   // Absorption rate constant (/h)
PRED_F1   = 0.82   // Oral bioavailability
PRED_CL   = 10.0   // Clearance (L/h)
PRED_V1   = 38.0   // Central volume (L), Vd ~0.55 L/kg
PRED_Q    = 0.15   // Inter-compartmental clearance (L/h)
PRED_V2   = 6.0    // Peripheral volume (L)
PRED_KEO  = 0.050  // Biophase equilibration (/h) -> genomic GR effects track
                   // the DAILY-AVERAGE exposure, not the 3-h plasma spike
                   // (Jusko 1995, PMID 7482553)

// ── IVIG PK (IV, 2-CMT, saturable FcRn-mediated catabolism) ─────────────
IVIG_CL      = 0.0160  // Baseline clearance (L/h) -> t1/2 ~22 d at Vss 10 L
IVIG_V1      = 5.0     // Central volume (L)
IVIG_Q       = 0.010   // Inter-compartmental clearance (L/h)
IVIG_V2      = 5.0     // Peripheral volume (L)
IVIG_FCRN_AMP = 1.00   // Max fractional CL increase when FcRn is saturated
IVIG_FCRN_KM  = 20.0   // IgG concentration at half-maximal FcRn saturation (g/L)

// ── Methotrexate PK (oral, central + polyglutamate) ──────────────────────
MTX_KA    = 2.00   // /h
MTX_F1    = 0.70   // Oral bioavailability
MTX_CL    = 1.80   // L/h
MTX_V1    = 25.0   // L
MTX_KPOLY = 0.12   // Rate of polyglutamate formation (/h)
MTX_KPGOUT = 0.005 // Polyglutamate elimination (/h) -> t1/2 ~6 d

// ── Rituximab PK (IV, 2-CMT + CD20 target binding) ──────────────────────
RTX_CL    = 0.0085 // L/h -> t1/2 ~19 d at Vss 6.9 L incl. TMDD loss
RTX_V1    = 2.9    // L (central)
RTX_Q     = 0.040  // L/h
RTX_V2    = 4.0    // L (peripheral)
RTX_KON   = 0.050  // CD20 association (L/mg/h)
RTX_KOFF  = 0.0020 // CD20 dissociation (/h)
RTX_KINT  = 0.010  // Internalisation/shedding of the bound complex (/h)
CD20_TOT  = 1.0    // Total CD20 (fractional occupancy scale)
RTX_TMDD_CAP = 2.0 // mg of drug consumed per unit fractional occupancy

// ── Baricitinib (JAK1/2 inhibitor) PK (oral, 2-CMT) ─────────────────────
JAKI_KA   = 1.20   // /h
JAKI_F1   = 0.79   // Oral bioavailability
JAKI_CL   = 7.90   // L/h -> AUC24(4 mg) ~0.40 mg*h/L
JAKI_V1   = 45.0   // L
JAKI_Q    = 2.50   // L/h
JAKI_V2   = 35.0   // L

// ── Type I IFN signalling PD ─────────────────────────────────────────────
// SATURATING autoantibody drive (v1 used a LINEAR drive -> loop gain 1.6 ->
// unbounded divergence).  Steady state with AUTO_AB = 1 is IFN_SCORE = 4.0.
IFN_PROD0  = 0.053333 // Baseline IFN score production (/h)
IFN_KOUT   = 0.020    // IFN score elimination (/h), t1/2 ~35 h
IFN_AB_AMP = 1.00     // Max fractional amplification by autoantibody
IFN_AB_50  = 1.00     // AUTO_AB giving half-maximal amplification
IFN_EMAX   = 3.00     // Max JAKi suppression (fold increase in k_out) ->
                      // up to ~75% fall in IFN score, matching the near-
                      // normalisation reported by Kim 2021 (PMID 32843325)
IFN_EC50   = 0.012    // Baricitinib EC50 for IFN score (mg/L)
IFN_HILL   = 1.50
IFN_PRED_EMAX = 0.30  // Max glucocorticoid suppression of IFN score
IFN_PRED_EC50 = 0.060 // mg/L (biophase)
IFN_REF    = 4.00     // Untreated steady-state IFN score (normalisation ref)

// ── Complement / MAC PD ──────────────────────────────────────────────────
COMP_PROD0   = 0.026667 // Baseline complement activation (/h)
COMP_KOUT    = 0.040    // (/h)
COMP_AB_AMP  = 1.00     // Max autoantibody amplification (saturating)
COMP_AB_50   = 1.00
COMP_IVIG_EMAX = 0.55   // IVIG complement scavenging Emax
COMP_IVIG_EC50 = 10.0   // g/L

// ── B cell / autoantibody ────────────────────────────────────────────────
// Slow B-cell turnover so that post-rituximab repopulation takes ~6 months
BCELL_KSYN   = 0.00016667 // (/h)
BCELL_KDEG   = 0.00025    // (/h), t1/2 ~115 d
BCELL_IFN_AMP = 1.00      // Max IFN amplification of B-cell input (saturating)
BCELL_IFN_50 = 4.00
RTX_KKILL    = 0.050      // Occupancy-driven B-cell killing (/h)
MTX_B_EMAX   = 0.40       // MTX antiproliferative effect on B cells
MTX_B_EC50   = 0.20       // MTX polyglutamate units
AB_KSYN      = 0.0014     // Autoantibody production (/h)
AB_KDEG      = 0.0014     // Autoantibody catabolism (/h), IgG t1/2 ~21 d
AB_PC_FRAC   = 0.35       // Fraction from long-lived CD20-negative plasma cells
                          // (NOT depleted by rituximab)
IVIG_AB_EMAX = 0.45       // IVIG -> increased IgG catabolism (FcRn saturation)
IVIG_AB_EC50 = 8.0        // g/L
PRED_AB_EMAX = 0.35
PRED_AB_EC50 = 0.080      // mg/L (biophase)

// ── Capillary bed ────────────────────────────────────────────────────────
CAP_KREP   = 0.0020    // Capillary repair (/h)
CAP_KDAM   = 0.0016364 // MAC-mediated destruction -> steady state 0.55
IVIG_CAP_EMAX = 0.30   // IVIG capillary protection
IVIG_CAP_EC50 = 5.0    // g/L

// ── Muscle injury ────────────────────────────────────────────────────────
MINJ_KIN  = 0.0040 // Injury input at reference disease activity (/h)
MINJ_KOUT = 0.0040 // Spontaneous repair (/h), t1/2 ~7 d
// Immunosuppressants act mainly by BLOCKING myocytotoxicity (Imax on the
// input), not by accelerating regeneration.  v1 put them all on k_out with
// Emax <= 0.55, which capped the achievable CK fall at ~35%.
MINJ_PRED_IMAX = 0.80
MINJ_PRED_EC50 = 0.060 // mg/L on the biophase (daily-average) scale
MINJ_JAKI_IMAX = 0.45
MINJ_JAKI_EC50 = 0.015 // mg/L
MINJ_RTX_IMAX  = 0.40
MINJ_RTX_EC50  = 5.00  // mg/L  (v1 used 0.008 mg/L -> permanently maximal)
MINJ_REPAIR_PRED = 0.30 // modest additional effect on regeneration
CAP_REF   = 0.55       // Reference capillary density for the injury drive

// ── CK ───────────────────────────────────────────────────────────────────
// v1: dCK = 800*MUSCLE_INJ - 0.01*CK  -> steady state 80,000 U/L.
// v2 is a turnover model with an explicit normal CK.
CK_BASE   = 120.0  // Normal CK (U/L)
CK_SLOPE  = 2380.0 // CK rise per unit muscle injury (U/L)
CK_KOUT   = 0.019  // CK elimination (/h), t1/2 ~36 h

// ── MMT-8 ────────────────────────────────────────────────────────────────
MMT8_MAX  = 80.0   // Normal MMT-8
MMT8_LOSS = 40.0   // Strength lost per unit muscle injury
MMT8_KOUT = 0.0025 // (/h), t1/2 ~11.5 d

// ── CDASI (skin activity) ────────────────────────────────────────────────
CDASI_BASE = 30.0   // Untreated steady-state CDASI-activity
CDASI_KOUT = 0.0040 // (/h), t1/2 ~7 d
CDASI_PRED_EMAX = 0.55
CDASI_PRED_EC50 = 0.040 // mg/L (biophase)
CDASI_JAKI_EMAX = 0.60
CDASI_JAKI_EC50 = 0.020 // mg/L

// ── FVC (ILD subset) ─────────────────────────────────────────────────────
FVC_BASE  = 70.0     // % predicted at baseline
FVC_CEIL  = 100.0    // % predicted ceiling
FVC_KPROG = 3.26e-6  // Relative decline (/h) -> ~2 %pred/yr untreated non-MDA5
FVC_MDA5_MULT = 16.0 // anti-MDA5: ~15 %pred lost over 24 wk untreated
FVC_KREC  = 2.0e-5   // Drug-driven recovery toward ceiling (/h), ~3 %pred/yr max
FVC_MTX_EMAX  = 0.55
FVC_MTX_EC50  = 0.30
FVC_JAKI_EMAX = 0.35
FVC_JAKI_EC50 = 0.025

// ── Treg / Th17 / CD8 ────────────────────────────────────────────────────
TREG_BASE = 0.50
TREG_KREP = 0.0040
TREG_KSUP = 0.0040
TREG_PRED_EMAX = 0.60
TREG_PRED_EC50 = 0.050
TREG_JAKI_EMAX = 0.35
TREG_JAKI_EC50 = 0.030
TREG_DRUG_K    = 0.010
TH17_BASE = 1.50
TH17_KIN  = 0.0225
TH17_KOUT = 0.0100
TH17_TREG = 0.0100
CD8_BASE  = 1.50
CD8_MAX   = 3.00
CD8_KIN   = 0.0100
CD8_KOUT  = 0.0100
CD8_PRED_EMAX = 0.50
CD8_PRED_EC50 = 0.050

// ── Disease flags (0/1) ──────────────────────────────────────────────────
MDA5_FLAG = 0   // 1 = anti-MDA5 positive (rapidly progressive ILD)
CANC_FLAG = 0   // 1 = paraneoplastic DM (anti-TIF1-gamma)

$CMT
// PK compartments (15)
PRED_GUT PRED_C PRED_P PRED_EFF
IVIG_C   IVIG_P
MTX_GUT  MTX_C  MTX_POLY
RTX_C    RTX_P  CD20_BOUND
JAKI_GUT JAKI_C JAKI_P

// PD compartments (13)
IFN_SCORE COMPLEMENT B_CELL AUTO_AB MUSCLE_INJ
CK MMT8 CDASI FVC TREG TH17 CD8_ACT CAPILLARY

$MAIN
// Initial conditions = the untreated chronic-active-disease steady state.
// NOTE: in mrgsolve "<CMT>_0" is the reserved initial-condition symbol, so no
// $PARAM may share that name.  v1 declared MMT8_0 / CDASI_0 / FVC_0 / TREG_0 /
// TH17_0 as parameters, which is a hard compile error; v2 uses *_BASE.
PRED_EFF_0   = 0.0;
IFN_SCORE_0  = IFN_REF;
COMPLEMENT_0 = 1.0;
B_CELL_0     = 1.0;
AUTO_AB_0    = 1.0;
MUSCLE_INJ_0 = 1.0;
CK_0         = CK_BASE + CK_SLOPE;
MMT8_0       = MMT8_MAX - MMT8_LOSS;
CDASI_0      = CDASI_BASE;
FVC_0        = FVC_BASE;
TREG_0       = TREG_BASE;
TH17_0       = TH17_BASE;
CD8_ACT_0    = CD8_BASE;
CAPILLARY_0  = CAP_REF;

$ODE
// ═══════════════ CONCENTRATIONS (declared before first use) ══════════════
double C_PRED = PRED_C / PRED_V1;   // mg/L prednisolone (plasma)
double CE_PRED = PRED_EFF;          // mg/L prednisolone (biophase)
double C_IVIG = IVIG_C / IVIG_V1;   // g/L  IgG increment
double C_MTX  = MTX_C  / MTX_V1;    // mg/L
double C_RTX  = RTX_C  / RTX_V1;    // mg/L
double C_JAKI = JAKI_C / JAKI_V1;   // mg/L baricitinib
double C_MTX_POLY = MTX_POLY;       // normalized polyglutamate units

// ────────── PREDNISOLONE PK ──────────────────────────────────────────────
dxdt_PRED_GUT = -PRED_KA * PRED_GUT;
dxdt_PRED_C   =  PRED_KA * PRED_F1 * PRED_GUT
                - (PRED_CL / PRED_V1) * PRED_C
                - (PRED_Q  / PRED_V1) * PRED_C
                + (PRED_Q  / PRED_V2) * PRED_P;
dxdt_PRED_P   =  (PRED_Q  / PRED_V1) * PRED_C
                - (PRED_Q  / PRED_V2) * PRED_P;

// Biophase: all glucocorticoid PD below is driven by CE_PRED, not C_PRED.
dxdt_PRED_EFF = PRED_KEO * (C_PRED - PRED_EFF);

// ────────── IVIG PK (saturable FcRn-mediated catabolism) ─────────────────
// v1 computed CL_IVIG_EFF one line ABOVE the declaration of C_IVIG (a C++
// compile error) and then never used it.  v2 declares it after C_IVIG and
// actually applies it.
double CL_IVIG_EFF = IVIG_CL
     * (1.0 + IVIG_FCRN_AMP * C_IVIG / (IVIG_FCRN_KM + C_IVIG));

dxdt_IVIG_C = -(CL_IVIG_EFF / IVIG_V1) * IVIG_C
              - (IVIG_Q     / IVIG_V1) * IVIG_C
              + (IVIG_Q     / IVIG_V2) * IVIG_P;
dxdt_IVIG_P =  (IVIG_Q / IVIG_V1) * IVIG_C
              - (IVIG_Q / IVIG_V2) * IVIG_P;

// ────────── METHOTREXATE PK ──────────────────────────────────────────────
dxdt_MTX_GUT  = -MTX_KA * MTX_GUT;
dxdt_MTX_C    =  MTX_KA * MTX_F1 * MTX_GUT
                - (MTX_CL / MTX_V1) * MTX_C
                - MTX_KPOLY * MTX_C;
dxdt_MTX_POLY =  MTX_KPOLY * MTX_C - MTX_KPGOUT * MTX_POLY;

// ────────── RITUXIMAB PK + CD20 OCCUPANCY ────────────────────────────────
double FREE_CD20 = CD20_TOT - CD20_BOUND;
if (FREE_CD20 < 0.0) FREE_CD20 = 0.0;

double RTX_BIND = RTX_KON * C_RTX * FREE_CD20 - RTX_KOFF * CD20_BOUND;

dxdt_RTX_C     = -(RTX_CL / RTX_V1) * RTX_C
                 - (RTX_Q  / RTX_V1) * RTX_C
                 + (RTX_Q  / RTX_V2) * RTX_P
                 - RTX_TMDD_CAP * RTX_BIND;
dxdt_RTX_P     =  (RTX_Q / RTX_V1) * RTX_C
                 - (RTX_Q / RTX_V2) * RTX_P;
dxdt_CD20_BOUND = RTX_BIND - RTX_KINT * CD20_BOUND;

// ────────── BARICITINIB PK (proper oral 2-CMT) ───────────────────────────
// v1 wrote dxdt_JAKI_C = -JAKI_KA*JAKI_C: the central compartment was drained
// by the ABSORPTION rate constant, JAKI_CL was never used, and JAKI_P never
// returned drug.  Effective t1/2 was 0.58 h instead of ~12 h.
dxdt_JAKI_GUT = -JAKI_KA * JAKI_GUT;
dxdt_JAKI_C   =  JAKI_KA * JAKI_F1 * JAKI_GUT
                - (JAKI_CL / JAKI_V1) * JAKI_C
                - (JAKI_Q  / JAKI_V1) * JAKI_C
                + (JAKI_Q  / JAKI_V2) * JAKI_P;
dxdt_JAKI_P   =  (JAKI_Q / JAKI_V1) * JAKI_C
                - (JAKI_Q / JAKI_V2) * JAKI_P;

// ═══════════════════════════ PD ══════════════════════════════════════════

// ────────── TYPE I IFN SIGNATURE ─────────────────────────────────────────
double JAKi_IFN_eff = IFN_EMAX * pow(C_JAKI, IFN_HILL)
                    / (pow(IFN_EC50, IFN_HILL) + pow(C_JAKI, IFN_HILL));
double PRED_IFN_eff = IFN_PRED_EMAX * CE_PRED / (IFN_PRED_EC50 + CE_PRED);

// SATURATING autoantibody drive -> bounded steady state
double IFN_KIN_EFF = IFN_PROD0
     * (1.0 + IFN_AB_AMP * AUTO_AB / (IFN_AB_50 + AUTO_AB));

dxdt_IFN_SCORE = IFN_KIN_EFF
     - IFN_KOUT * (1.0 + JAKi_IFN_eff + PRED_IFN_eff) * IFN_SCORE;

double IFN_ACT = IFN_SCORE / IFN_REF;   // normalized disease activity driver

// ────────── COMPLEMENT ───────────────────────────────────────────────────
double IVIG_COMP_eff = COMP_IVIG_EMAX * C_IVIG / (COMP_IVIG_EC50 + C_IVIG);
double COMP_KIN_EFF = COMP_PROD0
     * (1.0 + COMP_AB_AMP * AUTO_AB / (COMP_AB_50 + AUTO_AB));

dxdt_COMPLEMENT = COMP_KIN_EFF - COMP_KOUT * (1.0 + IVIG_COMP_eff) * COMPLEMENT;

// ────────── B CELLS ──────────────────────────────────────────────────────
double MTX_B_eff = MTX_B_EMAX * C_MTX_POLY / (MTX_B_EC50 + C_MTX_POLY);
double BCELL_KIN_EFF = BCELL_KSYN
     * (1.0 + BCELL_IFN_AMP * IFN_SCORE / (BCELL_IFN_50 + IFN_SCORE));

dxdt_B_CELL = BCELL_KIN_EFF
     - BCELL_KDEG * (1.0 + MTX_B_eff) * B_CELL
     - RTX_KKILL * CD20_BOUND * B_CELL;

// ────────── AUTOANTIBODY ─────────────────────────────────────────────────
// AB_PC_FRAC of production comes from long-lived CD20-negative plasma cells
// and therefore survives rituximab - the reason anti-synthetase/anti-MDA5
// titres fall only partially after B-cell depletion.
double IVIG_AB_eff = IVIG_AB_EMAX * C_IVIG / (IVIG_AB_EC50 + C_IVIG);
double PRED_AB_eff = PRED_AB_EMAX * CE_PRED / (PRED_AB_EC50 + CE_PRED);

dxdt_AUTO_AB = AB_KSYN * (AB_PC_FRAC + (1.0 - AB_PC_FRAC) * B_CELL)
     - AB_KDEG * (1.0 + IVIG_AB_eff + PRED_AB_eff) * AUTO_AB;

// ────────── CAPILLARY DENSITY ────────────────────────────────────────────
// v1: damage term 0.15*COMPLEMENT*AUTO_AB = 0.36/h at baseline, driving
// capillary density to 0.014 (98.6% loss) within hours.
double IVIG_CAP_eff = IVIG_CAP_EMAX * C_IVIG / (IVIG_CAP_EC50 + C_IVIG);

dxdt_CAPILLARY = CAP_KREP * (1.0 + IVIG_CAP_eff) * (1.0 - CAPILLARY)
     - CAP_KDAM * COMPLEMENT * AUTO_AB * CAPILLARY;

// ────────── MUSCLE INJURY ────────────────────────────────────────────────
double PRED_MUSCLE_eff = MINJ_PRED_IMAX * CE_PRED / (MINJ_PRED_EC50 + CE_PRED);
double JAKi_MUSCLE_eff = MINJ_JAKI_IMAX * C_JAKI / (MINJ_JAKI_EC50 + C_JAKI);
double RTX_MUSCLE_eff  = MINJ_RTX_IMAX  * C_RTX  / (MINJ_RTX_EC50  + C_RTX);

// Fractional block of myocytotoxicity.  Combined multiplicatively (Bliss
// independence) rather than additively: an additive sum of three Imax terms
// can exceed 1 and has to be clamped, which silently turns any two-drug
// combination into complete blockade.
double MINJ_SUPP = (1.0 - PRED_MUSCLE_eff)
                 * (1.0 - JAKi_MUSCLE_eff)
                 * (1.0 - RTX_MUSCLE_eff);
if (MINJ_SUPP < 0.05) MINJ_SUPP = 0.05;

double MINJ_KIN_EFF = MINJ_KIN * IFN_ACT * COMPLEMENT
     * (2.0 - CAPILLARY) / (2.0 - CAP_REF) * MINJ_SUPP;

double MINJ_REPAIR = 1.0
     + MINJ_REPAIR_PRED * CE_PRED / (MINJ_PRED_EC50 + CE_PRED);

dxdt_MUSCLE_INJ = MINJ_KIN_EFF - MINJ_KOUT * MINJ_REPAIR * MUSCLE_INJ;

// ────────── CK ───────────────────────────────────────────────────────────
dxdt_CK = CK_KOUT * (CK_BASE + CK_SLOPE * MUSCLE_INJ - CK);

// ────────── MMT-8 ────────────────────────────────────────────────────────
dxdt_MMT8 = MMT8_KOUT * (MMT8_MAX - MMT8_LOSS * MUSCLE_INJ - MMT8);

// ────────── CDASI (skin) ─────────────────────────────────────────────────
double PRED_SKIN_eff = CDASI_PRED_EMAX * CE_PRED / (CDASI_PRED_EC50 + CE_PRED);
double JAKi_SKIN_eff = CDASI_JAKI_EMAX * C_JAKI / (CDASI_JAKI_EC50 + C_JAKI);
// Multiplicative combination (see MINJ_SUPP above): v1 summed the two Emax
// terms (0.55 + 0.60 = 1.15), so prednisone + a JAK inhibitor clamped the
// CDASI target to exactly zero regardless of dose.
double SKIN_SUPP = (1.0 - PRED_SKIN_eff) * (1.0 - JAKi_SKIN_eff);
if (SKIN_SUPP < 0.0) SKIN_SUPP = 0.0;

double CDASI_TARGET = CDASI_BASE * IFN_ACT * SKIN_SUPP;

dxdt_CDASI = CDASI_KOUT * (CDASI_TARGET - CDASI);

// ────────── FVC (ILD) ────────────────────────────────────────────────────
double FVC_PROG = FVC_KPROG * (MDA5_FLAG > 0.5 ? FVC_MDA5_MULT : 1.0)
                * IFN_ACT * AUTO_AB;
double MTX_FVC_eff  = FVC_MTX_EMAX  * C_MTX_POLY / (FVC_MTX_EC50 + C_MTX_POLY);
double JAKi_FVC_eff = FVC_JAKI_EMAX * C_JAKI     / (FVC_JAKI_EC50 + C_JAKI);

dxdt_FVC = -FVC_PROG * FVC
           + FVC_KREC * (FVC_CEIL - FVC) * (MTX_FVC_eff + JAKi_FVC_eff);

// ────────── TREG / TH17 / CD8 ────────────────────────────────────────────
double PRED_TREG_eff = TREG_PRED_EMAX * CE_PRED / (TREG_PRED_EC50 + CE_PRED);
double JAKi_TREG_eff = TREG_JAKI_EMAX * C_JAKI / (TREG_JAKI_EC50 + C_JAKI);

dxdt_TREG = TREG_KREP * (1.0 - TREG)
          + TREG_DRUG_K * (PRED_TREG_eff + JAKi_TREG_eff) * (1.0 - TREG)
          - TREG_KSUP * IFN_ACT * TREG;

dxdt_TH17 = TH17_KIN * IFN_ACT - TH17_KOUT * TH17 - TH17_TREG * TREG * TH17;

double PRED_CD8_eff = CD8_PRED_EMAX * CE_PRED / (CD8_PRED_EC50 + CE_PRED);

dxdt_CD8_ACT = CD8_KIN * IFN_ACT * (CD8_MAX - CD8_ACT)
             - CD8_KOUT * (1.0 + PRED_CD8_eff) * CD8_ACT;

$TABLE
// ── Derived concentrations ───────────────────────────────────────────────
double CONC_PRED = PRED_C / PRED_V1;   // mg/L (plasma)
double CONC_PRED_EFF = PRED_EFF;       // mg/L (biophase)
double CONC_IVIG = IVIG_C / IVIG_V1;   // g/L (IgG increment above endogenous)
double CONC_MTX  = MTX_C  / MTX_V1;    // mg/L
double CONC_RTX  = RTX_C  / RTX_V1;    // mg/L
double CONC_JAKI = JAKI_C / JAKI_V1;   // mg/L

// ── IMACS Total Improvement Score proxy ──────────────────────────────────
// IMACS/ACR-EULAR TIS (Aggarwal 2017, PMID 28385805) is built from 6 core-set
// measures with a 0-100 weighting; this is a 5-domain surrogate using the
// model baselines as the reference, NOT the published TIS algorithm.
//   >=20 minimal, >=40 moderate, >=60 major improvement.
double MMT8_BL  = MMT8_MAX - MMT8_LOSS;
double CK_BL    = CK_BASE + CK_SLOPE;

double MMT8_NORM  = (MMT8 - MMT8_BL) / (MMT8_MAX - MMT8_BL);
double CDASI_NORM = (CDASI_BASE - CDASI) / CDASI_BASE;
double FVC_NORM   = (FVC - FVC_BASE) / (FVC_CEIL - FVC_BASE);
double CK_NORM    = (CK_BL - CK) / (CK_BL - CK_BASE);
double MINJ_NORM  = 1.0 - MUSCLE_INJ;

MMT8_NORM  = MMT8_NORM  < 0 ? 0 : (MMT8_NORM  > 1 ? 1 : MMT8_NORM);
CDASI_NORM = CDASI_NORM < 0 ? 0 : (CDASI_NORM > 1 ? 1 : CDASI_NORM);
FVC_NORM   = FVC_NORM   < 0 ? 0 : (FVC_NORM   > 1 ? 1 : FVC_NORM);
CK_NORM    = CK_NORM    < 0 ? 0 : (CK_NORM    > 1 ? 1 : CK_NORM);
MINJ_NORM  = MINJ_NORM  < 0 ? 0 : (MINJ_NORM  > 1 ? 1 : MINJ_NORM);

double TIS = 100.0 * (0.35 * MMT8_NORM + 0.20 * CDASI_NORM + 0.15 * FVC_NORM
                    + 0.15 * CK_NORM   + 0.15 * MINJ_NORM);
TIS = TIS < 0 ? 0 : (TIS > 100 ? 100 : TIS);

// IFN score as fold-change over the untreated DM reference
double IFN_FC = IFN_SCORE / IFN_REF;

// CD20 receptor occupancy (%)
double CD20_OCC = 100.0 * CD20_BOUND / CD20_TOT;

$CAPTURE
// NOTE: compartments are returned automatically and MUST NOT appear here
// (v1 listed all 13 PD compartments in $CAPTURE, which mrgsolve rejects).
CONC_PRED CONC_PRED_EFF CONC_IVIG CONC_MTX CONC_RTX CONC_JAKI
IFN_FC TIS CD20_OCC
'

## ---------------------------------------------------------------------------
## COMPILE MODEL
## ---------------------------------------------------------------------------
dm_mod <- mcode("dermatomyositis_qsp", dm_code)

## ---------------------------------------------------------------------------
## DOSING REGIMENS
## ---------------------------------------------------------------------------
## Prednisone taper: 1 mg/kg/d x 4 wk, then stepwise reduction to 5 mg/d by
## month ~9 (a conventional adult DM taper).  v1 labelled scenario 2
## "1 mg/kg/d -> taper" but in fact gave a flat 1 mg/kg/d for 365 days.
pred_taper_ev <- function(wt = 70, mgkg = 1.0, taper = TRUE) {
  if (mgkg <= 0) return(NULL)
  full <- mgkg * wt
  if (!taper) return(ev(cmt = "PRED_GUT", amt = full, ii = 24, addl = 364, time = 0))
  steps <- list(
    c(0,   28,  full),          # wk 0-4   : full dose
    c(28,  56,  full * 0.75),   # wk 4-8
    c(56,  84,  full * 0.55),   # wk 8-12
    c(84,  140, full * 0.35),   # wk 12-20
    c(140, 196, full * 0.20),   # wk 20-28
    c(196, 273, full * 0.12),   # wk 28-39
    c(273, 365, max(5, full * 0.07))  # wk 39-52 : maintenance ~5-7.5 mg
  )
  evs <- lapply(steps, function(s) {
    nday <- s[2] - s[1]
    ev(cmt = "PRED_GUT", amt = s[3], ii = 24, addl = nday - 1, time = s[1] * 24)
  })
  Reduce(c, evs)
}

make_events <- function(regimen = "pred_high", wt = 70) {
  ev_list <- list()

  if (grepl("pred", regimen)) {
    mgkg <- if (grepl("high", regimen)) 1.0 else 0.5
    ev_list$pred <- pred_taper_ev(wt = wt, mgkg = mgkg, taper = TRUE)
  }
  if (grepl("ivig", regimen)) {
    # IVIG 2 g/kg q4w x 6 cycles (Dalakas 1993, PMID 8247075)
    ev_list$ivig <- ev(cmt = "IVIG_C", amt = 2 * wt, ii = 28 * 24, addl = 5, time = 0)
  }
  if (grepl("mtx", regimen)) {
    # MTX 15 mg PO weekly x 52
    ev_list$mtx <- ev(cmt = "MTX_GUT", amt = 15, ii = 168, addl = 51, time = 0)
  }
  if (grepl("rtx", regimen)) {
    # Rituximab 1 g IV x 2 (2 weeks apart), repeated at month 6 (RIM regimen)
    ev_list$rtx  <- ev(cmt = "RTX_C", amt = 1000, ii = 14 * 24, addl = 1, time = 0)
    ev_list$rtx2 <- ev(cmt = "RTX_C", amt = 1000, ii = 14 * 24, addl = 1, time = 24 * 180)
  }
  if (grepl("jaki", regimen)) {
    # Baricitinib 4 mg PO QD (dosed into the GUT compartment; F applied in $ODE)
    ev_list$jaki <- ev(cmt = "JAKI_GUT", amt = 4, ii = 24, addl = 364, time = 0)
  }

  ev_list <- Filter(Negate(is.null), ev_list)
  if (length(ev_list) == 0) return(ev(cmt = "PRED_GUT", amt = 0, time = 0))
  Reduce(c, ev_list)
}

## ---------------------------------------------------------------------------
## SCENARIO DEFINITIONS (7)
## ---------------------------------------------------------------------------
scenarios <- list(
  list(id = 1, label = "1. Untreated (natural history)",
       regimen = "none",  mda5 = 0, canc = 0),
  list(id = 2, label = "2. Prednisone 1 mg/kg/d + taper",
       regimen = "pred_high", mda5 = 0, canc = 0),
  list(id = 3, label = "3. Pred + MTX (steroid-sparing)",
       regimen = "pred_high_mtx", mda5 = 0, canc = 0),
  list(id = 4, label = "4. Pred + MTX + IVIG (refractory)",
       regimen = "pred_high_mtx_ivig", mda5 = 0, canc = 0),
  list(id = 5, label = "5. Pred + Rituximab (anti-CD20)",
       regimen = "pred_high_rtx", mda5 = 0, canc = 0),
  list(id = 6, label = "6. Pred + Baricitinib 4 mg QD (IFN-targeted)",
       regimen = "pred_high_jaki", mda5 = 0, canc = 0),
  list(id = 7, label = "7. Anti-MDA5 DM: Pred + IVIG (rapid ILD)",
       regimen = "pred_high_ivig", mda5 = 1, canc = 0)
)

## ---------------------------------------------------------------------------
## SIMULATION
## ---------------------------------------------------------------------------
sim_scenario <- function(sc, wt = 70) {
  out <- dm_mod %>%
    param(MDA5_FLAG = sc$mda5, CANC_FLAG = sc$canc) %>%
    ev(make_events(sc$regimen, wt = wt)) %>%
    mrgsim(end = 365 * 24, delta = 24) %>%
    as_tibble() %>%
    mutate(time_weeks  = time / (24 * 7),
           scenario    = sc$label,
           scenario_id = sc$id)
  out
}

if (sys.nframe() == 0L || identical(environment(), globalenv())) {

results <- lapply(scenarios, sim_scenario)
results_df <- bind_rows(results)

## ---------------------------------------------------------------------------
## FIGURE 1: IFN score & autoantibody
## ---------------------------------------------------------------------------
p1 <- results_df %>%
  select(time_weeks, scenario, IFN_SCORE, AUTO_AB) %>%
  pivot_longer(c(IFN_SCORE, AUTO_AB), names_to = "variable") %>%
  filter(time_weeks <= 52) %>%
  ggplot(aes(time_weeks, value, color = scenario)) +
  geom_line(linewidth = 1.0) +
  facet_wrap(~variable, scales = "free_y",
             labeller = labeller(variable = c(
               IFN_SCORE = "Type I IFN signature score",
               AUTO_AB   = "Autoantibody level (norm.)"))) +
  scale_color_brewer(palette = "Dark2") +
  labs(title = "Dermatomyositis QSP v2 — IFN score & autoantibody dynamics",
       x = "Time (weeks)", y = "Value", color = "Scenario") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", legend.direction = "vertical")

## ---------------------------------------------------------------------------
## FIGURE 2: muscle & skin endpoints
## ---------------------------------------------------------------------------
p2 <- results_df %>%
  select(time_weeks, scenario, MMT8, CDASI, CK, TIS) %>%
  pivot_longer(c(MMT8, CDASI, CK, TIS), names_to = "endpoint") %>%
  filter(time_weeks <= 52) %>%
  ggplot(aes(time_weeks, value, color = scenario)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~endpoint, scales = "free_y",
             labeller = labeller(endpoint = c(
               MMT8  = "MMT-8 (0-80)", CDASI = "CDASI activity (0-100)",
               CK    = "Creatine kinase (U/L)", TIS = "TIS proxy (0-100)"))) +
  geom_hline(data = data.frame(endpoint = c("MMT8", "TIS"), yint = c(72, 40)),
             aes(yintercept = yint), linetype = "dashed", color = "grey40") +
  scale_color_brewer(palette = "Dark2") +
  labs(title = "Dermatomyositis QSP v2 — muscle & skin endpoints",
       x = "Time (weeks)", y = "Value", color = "Scenario",
       caption = "Dashed: MMT-8 72/80 (normal), TIS 40 (moderate improvement)") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", legend.direction = "vertical")

## ---------------------------------------------------------------------------
## FIGURE 3: ILD, capillary & B cells
## ---------------------------------------------------------------------------
p3 <- results_df %>%
  filter(scenario_id %in% c(1, 2, 4, 5, 7)) %>%
  select(time_weeks, scenario, FVC, CAPILLARY, COMPLEMENT, B_CELL) %>%
  pivot_longer(c(FVC, CAPILLARY, COMPLEMENT, B_CELL), names_to = "variable") %>%
  filter(time_weeks <= 52) %>%
  ggplot(aes(time_weeks, value, color = scenario)) +
  geom_line(linewidth = 1.0) +
  facet_wrap(~variable, scales = "free_y",
             labeller = labeller(variable = c(
               FVC = "FVC (% predicted)", CAPILLARY = "Capillary density (norm.)",
               COMPLEMENT = "Complement activation", B_CELL = "B cells (norm.)"))) +
  scale_color_brewer(palette = "Set1") +
  labs(title = "Dermatomyositis QSP v2 — ILD, capillary & B-cell dynamics",
       x = "Time (weeks)", y = "Value", color = "Scenario") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", legend.direction = "vertical")

## ---------------------------------------------------------------------------
## 24-WEEK SUMMARY
## ---------------------------------------------------------------------------
ss24 <- results_df %>%
  filter(abs(time_weeks - 24) < 0.08) %>%
  group_by(scenario_id, scenario) %>%
  summarise(across(c(MMT8, CDASI, CK, IFN_SCORE, FVC, TIS, CAPILLARY, B_CELL),
                   ~ round(mean(.x), 2)), .groups = "drop")

cat("\n======================================================================\n")
cat("  DERMATOMYOSITIS QSP v2 — 24-WEEK SUMMARY\n")
cat("======================================================================\n")
print(as.data.frame(ss24))

## ---------------------------------------------------------------------------
## FIGURE 5: baricitinib dose-response
## ---------------------------------------------------------------------------
doses_jaki <- c(0, 1, 2, 4, 8)
dr_df <- bind_rows(lapply(doses_jaki, function(d) {
  e <- pred_taper_ev(70, 1.0, TRUE)
  if (d > 0) e <- c(e, ev(cmt = "JAKI_GUT", amt = d, ii = 24, addl = 83, time = 0))
  dm_mod %>% ev(e) %>% mrgsim(end = 12 * 7 * 24, delta = 24) %>%
    as_tibble() %>% tail(1) %>% mutate(baricitinib_dose = d)
}))

p5 <- dr_df %>%
  ggplot(aes(baricitinib_dose)) +
  geom_line(aes(y = IFN_SCORE, color = "IFN score"), linewidth = 1.2) +
  geom_point(aes(y = IFN_SCORE, color = "IFN score"), size = 3) +
  geom_line(aes(y = TIS / 25, color = "TIS / 25"), linewidth = 1.2, linetype = "dashed") +
  geom_point(aes(y = TIS / 25, color = "TIS / 25"), size = 3) +
  scale_y_continuous(name = "IFN score", sec.axis = sec_axis(~ . * 25, name = "TIS proxy")) +
  scale_x_continuous(breaks = doses_jaki) +
  scale_color_manual(values = c("IFN score" = "#1565C0", "TIS / 25" = "#E65100")) +
  labs(title = "Baricitinib dose-response in DM (12-week, on background prednisone)",
       x = "Baricitinib dose (mg QD)", color = "Endpoint") +
  theme_bw(base_size = 12)

print(p1); print(p2); print(p3); print(p5)

cat("\n-- Dermatomyositis QSP v2 — simulation complete --\n")
cat(sprintf("Scenarios: %d | Horizon: 52 weeks | Rows: %d\n",
            length(scenarios), nrow(results_df)))

}
