## =============================================================================
## COPD QSP Model — mrgsolve ODE implementation (v2, 2026-12-16)
## =============================================================================
## Disease: Chronic Obstructive Pulmonary Disease
##
## v2 rebuild. The v1 file in this directory never compiled (compartments were
## listed in $CAPTURE and every compartment was declared twice, in $CMT and
## again in $INIT), and once patched it had no disease: placebo FEV1 moved
## -0.06 % predicted per year (about -2 mL/yr) because a fast proportional
## controller pulled FEV1 back to a fixed target, and blood eosinophils drifted
## from 200 to 667 cells/uL because their baseline was not a steady state.
## See copd_validation_report.md for the full list of defects.
##
## -----------------------------------------------------------------------------
## STRUCTURE — 40 ODE states
## -----------------------------------------------------------------------------
##   Oxidant / antiprotease   SMK, ROS, A1AT
##   NF-kB and cytokines      NFKB, IL8, TNFA
##   Neutrophil / protease    NEUT, NE, MMP9
##   Type-2 axis              IL5, EOS
##   Airway / microbiology    MUC, BACT
##   Systemic inflammation    CRP, FIB
##   Structure and function   EMPH, FEV1S
##   Pulmonary circulation    PVR, RVMI
##   Exacerbations            AE_CUM
##   Tiotropium  (LAMA)       LAMA_LU, LAMA_CE, LAMA_PE, OCC_M3
##   Salmeterol  (LABA)       LABA_LU, LABA_CE, LABA_PE, OCC_B2
##   Budesonide  (ICS)        ICS_LU, ICS_ES, ICS_CE, ICS_PE, OCC_GR
##   Roflumilast (PDE4i)      PDE4_GU, PDE4_CE, PDE4_PE, NOX_CE
##   Azithromycin             AZI_GU, AZI_CE, AZI_PE
##
## Units: amount ug, volume L, concentration ug/L (= ng/mL), time h.
##
## -----------------------------------------------------------------------------
## DESIGN NOTES
## -----------------------------------------------------------------------------
## 1. The untreated network is an exact fixed point. With no drug and no
##    smoking-status change, every biochemical state (ROS, A1AT, NFKB, IL8,
##    TNFA, NEUT, NE, MMP9, IL5, EOS, MUC, BACT, CRP, FIB) is unchanged to
##    < 1e-6 relative over a simulated year. Everything that moves — FEV1S,
##    EMPH, PVR, RVMI, AE_CUM — moves because it was designed to.
##
## 2. Bronchodilators act through receptor occupancy, not through plasma or
##    lining-fluid concentration. Tiotropium's 24-hour action comes from its
##    27-hour M3 dissociation half-life, which is what the OCC_M3 state
##    encodes; a concentration-driven Emax term would wash out in hours.
##
## 3. Bronchodilators shift the LEVEL of FEV1 and do not change its SLOPE.
##    This reproduces the central negative result of UPLIFT, where four years
##    of tiotropium improved trough FEV1 by about 100 mL throughout but left
##    the rate of decline unchanged.
##
## 4. Corticosteroid effect is split. Transrepression of NF-kB requires HDAC2,
##    which oxidative stress inactivates, so the anti-neutrophil effect of ICS
##    is weak in a current smoker (HDAC2 0.42 of normal here) and roughly
##    doubles after cessation. Type-2 (IL-5 / eosinophil) suppression is
##    HDAC2-independent. This is why the model reproduces the blood-eosinophil
##    gradient in ICS response without that gradient being hard-coded.
##
## 5. ICS raises airway bacterial load (FBACT_ICS), which is the model's
##    representation of the pneumonia signal seen in TORCH, IMPACT and ETHOS,
##    and it partly offsets the exacerbation benefit at low eosinophil counts.
##
## 6. Two couplings are deliberately saturable. Elastase drive on MUC5AC uses
##    2*NE/(1+NE) and emphysema progression uses sqrt(NE): without them the
##    NE -> mucus -> bacteria -> NF-kB -> IL-8 -> neutrophil -> NE loop has
##    gain > 1 in severe antiprotease deficiency and runs away (an earlier
##    build reached NE 33x normal and 7.7 %LAA/yr at PiZZ gene dose).
##
## -----------------------------------------------------------------------------
## CALIBRATION TARGETS — every number below is reproduced by
## copd_validation_check.R, which runs the model and asserts them from R alone.
## Model values are as simulated on 2026-12-16; misses are listed as misses.
## -----------------------------------------------------------------------------
## PHARMACOKINETICS (steady state)                    target        model
##   Tiotropium 18 ug qd, plasma Cmax             ~5 pg/mL        5.0 pg/mL
##   Salmeterol 50 ug bid, plasma Cmax         100-200 pg/mL       96 pg/mL
##   Budesonide 400 ug bid, plasma Cmax         0.3-0.9 ng/mL    0.67 ng/mL
##   Roflumilast 500 ug qd, plasma Cmax         3.5-5 ng/mL      3.57 ng/mL
##   Roflumilast N-oxide AUC / parent AUC           ~8-10x          8.01x
##   Azithromycin 250 mg qd, plasma Cmax        240-400 ng/mL     281 ng/mL
##
## NATURAL HISTORY (1 year, GOLD 2-3 current smoker)
##   FEV1 decline, sustained smoker           54 mL/yr (LHS)    54.4 mL/yr
##   FEV1 decline after cessation             31 mL/yr (LHS)    29.1 mL/yr
##   Emphysema progression                  0.9-1.4 %LAA/yr     1.19 %/yr
##   Moderate/severe exacerbation rate       1.1-1.4 /yr        1.35 /yr
##   CAT score, symptomatic GOLD 2-3              18-20             19.0
##   SpO2, resting                                93-95             93.7
##   mPAP (mild PH of COPD)                       20-25             22.1
##
## TROUGH FEV1 vs placebo at 52 weeks
##   Tiotropium          UPLIFT          +87 to +103 mL         +105 mL
##   Salmeterol          TORCH                   +42 mL          +51 mL
##   ICS/LABA            TORCH                   +92 mL          +77 mL
##   LAMA + LABA         SHINE/class       +150 to +200 mL      +151 mL
##
## EXACERBATION RATE RATIOS (moderate/severe, 52 weeks)
##   Tiotropium vs placebo          UPLIFT          0.86           0.869
##   Salmeterol vs placebo          TORCH           0.85           0.847
##   Triple vs LAMA/LABA            IMPACT/ETHOS    0.75-0.76      0.771
##   + Roflumilast                  M2-124/125      0.83           0.839
##   + Azithromycin                 Albert 2011     0.83           0.834
##   Eosinophil gradient, triple vs LAMA/LABA:
##        75 / 150 / 300 / 500 cells/uL     ->   0.80 / 0.78 / 0.75 / 0.73
##        (IMPACT post hoc runs ~0.88 below 150 and ~0.70 above; the model
##         has the right direction over a narrower span — see MISSES)
##
## ACUTE EXACERBATION (3-day bacterial challenge)
##   CRP peak                               15-40 mg/L         21.3 mg/L
##   FEV1 nadir vs pre-event                -100 to -200 mL      -143 mL
##   CAT rise                                   +4 to +8           +5.8
##
## ALPHA-1 ANTITRYPSIN DEFICIENCY (A1AT_GENE 0.15 = PiZZ)
##   Emphysema progression vs PiMM              about 2x          1.9x
##   FEV1 decline, PiZZ                     80-130 mL/yr       82.3 mL/yr
##
## MISSES — recorded rather than tuned away:
##   * ICS/LABA vs placebo exacerbation RR: TORCH 0.75, model 0.653. The ICS
##     channel is calibrated to the IMPACT/ETHOS-era trials, which enrolled a
##     more exacerbation-prone, higher-eosinophil population than TORCH; the
##     model cannot match both with one ICS potency.
##   * Triple vs ICS/LABA RR: IMPACT 0.85, model 0.899. The model's LAMA
##     benefit runs through mucus output, which ICS/LABA has already lowered,
##     so adding LAMA on that background gives diminishing returns.
##   * Triple vs LAMA/LABA trough FEV1: ETHOS +44 mL, model +20 mL.
##   * The eosinophil gradient spans 0.80-0.73 rather than IMPACT's 0.88-0.70.
##
## -----------------------------------------------------------------------------
## USAGE
## -----------------------------------------------------------------------------
##   source("copd_mrgsolve_model.R")             # runs the demo scenarios
##   COPD_SOURCE_ONLY <- TRUE                    # model object only, no demo
##   source("copd_mrgsolve_model.R")
##   mod_copd ; copd_doses() ; copd_scenarios()
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
})

# =============================================================================
# MODEL SPECIFICATION
# =============================================================================
code_copd <- '
$PROB
COPD QSP model v2 — oxidant/protease/inflammation network with
receptor-level PK/PD for LAMA, LABA, ICS, PDE4 inhibitor and macrolide.
Units: amount ug, volume L, concentration ug/L (= ng/mL), time h.

$PARAM @annotated
// ---------------- Patient / phenotype ------------------------------------
SMOKE_RATE  : 1.0    : Smoking exposure (1 = ~20 cig/day sustained, 0 = never)
QUIT_DAY    : 1e7    : Day of smoking cessation (day)
FEV1_INIT   : 55.0   : Baseline post-bronchodilator FEV1 (% predicted)
FEV1_PRED_L : 3.0    : Predicted FEV1 in litres (for mL conversion)
EOS_SET     : 200.0  : Patient baseline blood eosinophils (cells/uL)
EOS_REF     : 200.0  : Reference eosinophil count for exacerbation risk
A1AT_GENE   : 1.0    : Functional alpha-1 antitrypsin gene dose (1 = MM, 0.15 = ZZ)
AE_HIST     : 1.0    : Prior-year exacerbation phenotype multiplier

// ---------------- Tiotropium (LAMA) PK + M3 occupancy ---------------------
FLUNG_LAMA  : 0.22   : Lung-deposited fraction of inhaled dose
KA_LAMA     : 0.060  : Lung -> systemic absorption rate (1/h)
CL_LAMA     : 52.0   : Systemic clearance (L/h)
VC_LAMA     : 32.0   : Central volume (L)
Q_LAMA      : 10.0   : Intercompartmental clearance (L/h)
VP_LAMA     : 100.0  : Peripheral volume (L)
KD_M3       : 0.0066 : Tiotropium M3 equilibrium KD (ng/mL)
KOFF_M3     : 0.0257 : M3 dissociation rate (1/h); t1/2 27 h
EMAX_M3     : 0.050  : Max fractional FEV1 gain from full M3 blockade
EMAX_M3_MUC : 0.21   : Max fractional mucus-output reduction from M3 blockade

// ---------------- Salmeterol (LABA) PK + beta2 occupancy ------------------
FLUNG_LABA  : 0.15   : Lung-deposited fraction
KA_LABA     : 0.35   : Lung -> systemic absorption (1/h)
CL_LABA     : 9.0    : Apparent systemic clearance (L/h), fitted to inhaled Cmax
VC_LABA     : 45.0   : Central volume (L)
Q_LABA      : 5.0    : Intercompartmental clearance (L/h)
VP_LABA     : 90.0   : Peripheral volume (L)
KD_B2       : 0.62   : Salmeterol beta2 KD (ng/mL)
KOFF_B2     : 0.10   : beta2 dissociation rate (1/h)
EMAX_B2     : 0.028  : Max fractional FEV1 gain from full beta2 occupancy
EMAX_B2_MCC : 0.50   : Max mucociliary-clearance gain from beta2 occupancy
BD_INTERACT : 0.25   : Sub-additivity of combined bronchodilation

// ---------------- Budesonide (ICS) PK + GR occupancy ----------------------
FLUNG_ICS   : 0.30   : Lung-deposited fraction
KEST_ICS    : 1.50   : Intracellular fatty-acid esterification rate (1/h)
KHYD_ICS    : 0.25   : De-esterification (hydrolysis) rate (1/h)
KA_ICS      : 5.50   : Free lung drug -> systemic absorption (1/h)
CL_ICS      : 84.0   : Systemic clearance (L/h)
VC_ICS      : 100.0  : Central volume (L)
Q_ICS       : 30.0   : Intercompartmental clearance (L/h)
VP_ICS      : 83.0   : Peripheral volume (L)
KD_GR       : 0.43   : Budesonide glucocorticoid-receptor KD (ng/mL)
KOFF_GR     : 0.30   : GR dissociation rate (1/h)
EMAX_ICS_NF : 0.18   : Max NF-kB transrepression at full GR occupancy and HDAC2
EMAX_ICS_T2 : 0.40   : Max IL-5 / type-2 suppression (HDAC2-independent)
EMAX_ICS_MU : 0.14   : Max mucus suppression
FBACT_ICS   : 0.15   : Fractional rise in bacterial load (pneumonia signal)

// ---------------- Roflumilast (PDE4i) PK + active N-oxide -----------------
F_PDE4      : 0.80   : Oral bioavailability
KA_PDE4     : 0.70   : Oral absorption rate (1/h)
CL_PDE4     : 9.6    : Parent clearance (L/h)
VC_PDE4     : 70.0   : Parent central volume (L)
Q_PDE4      : 20.0   : Parent intercompartmental clearance (L/h)
VP_PDE4     : 140.0  : Parent peripheral volume (L)
FM_NOX      : 0.75   : Fraction of parent clearance forming N-oxide
CL_NOX      : 0.90   : N-oxide clearance (L/h)
V_NOX       : 40.0   : N-oxide volume (L)
POT_NOX     : 0.38   : N-oxide PDE4 potency relative to parent
EC50_PDE4   : 4.0    : EC50 on parent-equivalent concentration (ng/mL)
EMAX_PDE4_NF: 0.30   : Max NF-kB suppression from PDE4 inhibition
EMAX_PDE4_MU: 0.15   : Max mucus suppression from PDE4 inhibition

// ---------------- Azithromycin PK + antibacterial / immunomodulation ------
F_AZI       : 0.38   : Oral bioavailability
KA_AZI      : 0.60   : Oral absorption rate (1/h)
CL_AZI      : 100.0  : Systemic clearance (L/h)
VC_AZI      : 60.0   : Central volume (L)
Q_AZI       : 25.0   : Intercompartmental clearance (L/h)
VP_AZI      : 2000.0 : Peripheral (tissue/macrophage) volume (L)
EC50_AZI    : 20.0   : Tissue-compartment EC50 (ng/mL) for bacterial suppression
EMAX_AZI_B  : 0.55   : Max bacterial-load suppression
EMAX_AZI_NF : 0.18   : Max NF-kB / IL-8 suppression (immunomodulatory)

// ---------------- Oxidative stress / HDAC2 --------------------------------
ROS_ENDO    : 0.60   : Endogenous (non-smoking) oxidant drive
KOUT_ROS    : 0.050  : Oxidant turnover (1/h)
ROS50_HDAC  : 0.80   : Oxidant level giving 50% HDAC2 loss
HILL_HDAC   : 1.50   : Hill coefficient for HDAC2 inactivation
KSMK        : 0.10   : Rate of change of smoking exposure state (1/h)

// ---------------- Alpha-1 antitrypsin -------------------------------------
KOUT_A1AT   : 0.020  : A1AT catabolism (1/h)
KOX_A1AT    : 0.010  : Oxidative inactivation of A1AT per unit ROS (1/h)

// ---------------- NF-kB / cytokines ---------------------------------------
KOUT_NF     : 0.10   : NF-kB activity turnover (1/h)
TLR_BACT    : 0.50   : Weight of bacterial TLR drive on NF-kB
IL8_SET     : 8000.0 : Baseline sputum CXCL8/IL-8 (pg/mL)
KOUT_IL8    : 0.15   : IL-8 turnover (1/h)
TNF_SET     : 22.0   : Baseline sputum TNF-alpha (pg/mL)
KOUT_TNF    : 0.20   : TNF-alpha turnover (1/h)

// ---------------- Neutrophil / protease axis ------------------------------
NEUT_SET    : 5.0    : Baseline sputum neutrophils (x10^6/mL)
KOUT_NEUT   : 0.040  : Neutrophil turnover (1/h)
HILL_NEUT   : 0.80   : IL-8 -> neutrophil recruitment exponent
KOUT_NE     : 0.10   : Free neutrophil-elastase turnover (1/h)
KOUT_MMP9   : 0.060  : MMP-9 turnover (1/h)

// ---------------- Type-2 axis ---------------------------------------------
KOUT_IL5    : 0.050  : IL-5 / ILC2 drive turnover (1/h)
KOUT_EOS    : 0.0385 : Blood eosinophil turnover (1/h); t1/2 18 h

// ---------------- Mucus / bacteria ----------------------------------------
KOUT_MUC    : 0.030  : Mucus index turnover (1/h)
KOUT_BACT   : 0.045  : Airway bacterial clearance (1/h)

// ---------------- Systemic inflammation -----------------------------------
CRP_SET     : 4.0    : Baseline serum CRP (mg/L)
KOUT_CRP    : 0.020  : CRP turnover (1/h); t1/2 ~35 h
FIB_SET     : 3.8    : Baseline plasma fibrinogen (g/L)
KOUT_FIB    : 0.0072 : Fibrinogen turnover (1/h); t1/2 ~4 d

// ---------------- Structural progression ----------------------------------
EMPH_INIT   : 20.0   : Baseline emphysema index (% LAA-950)
EMPH_MAX    : 60.0   : Asymptotic emphysema index (%)
K_EMPH      : 2.06e-4: Emphysema progression scale (%/h at unit protease load)
W_EMPH_NE   : 0.60   : Weight of elastase in emphysema progression
DECL_BASE   : 0.092  : Oxidant-independent FEV1 decline (% pred/yr)
DECL_ROS    : 0.518  : Oxidant-driven FEV1 decline (% pred/yr per unit ROS)
DECL_AE     : 0.100  : Extra FEV1 decline per exacerbation/yr (% pred/yr)
DECL_EMPH   : 0.900  : FEV1 decline (% pred/yr) per %LAA/yr of emphysema progression
K_REV_MUC   : 0.055  : Reversible FEV1 loss per unit mucus index

// ---------------- Exacerbations -------------------------------------------
LAMBDA0     : 1.33   : Reference moderate/severe exacerbation rate (events/yr)
W_NEUT      : 0.40   : Neutrophilic weight in exacerbation hazard
W_EOS       : 0.20   : Eosinophilic weight
W_BACT      : 0.25   : Bacterial weight
W_MUC       : 0.15   : Mucus weight
SEV_POW     : 1.00   : Airflow-severity exponent on hazard
FEV1_SEVREF : 55.0   : Reference FEV1 for severity scaling (% pred)

// ---------------- Gas exchange / pulmonary circulation --------------------
SPO2_MIN    : 87.0   : Lower asymptote of SpO2 (%)
SPO2_RANGE  : 10.5   : SpO2 span across airflow limitation (%)
SPO2_MID    : 42.0   : FEV1 (% pred) at midpoint of SpO2 curve
SPO2_SLOPE  : 20.0   : Steepness of SpO2-FEV1 relation
PVR_MIN     : 90.0   : Non-hypoxic PVR floor (dyn.s.cm-5)
K_HPV       : 20.0   : PVR rise per % SpO2 below HPV threshold (dyn.s.cm-5)
K_EMPHV     : 4.8    : PVR rise per % LAA above EMPH_VTHRESH (dyn.s.cm-5)
EMPH_VTHRESH: 10.0   : Emphysema index above which capillary bed is lost (%)
KOUT_PVR    : 0.0030 : PVR remodelling turnover (1/h)
HPV_THRESH  : 97.0   : SpO2 below which hypoxic vasoconstriction engages (%)
CO_REST     : 5.0    : Resting cardiac output (L/min)
PAWP        : 9.0    : Pulmonary artery wedge pressure (mmHg)
KIN_RV      : 1.0e-5 : RV mass accrual per mmHg above threshold (1/h)
KOUT_RV     : 1.5e-4 : RV mass regression rate (1/h)
MPAP_RV     : 20.0   : mPAP above which RV hypertrophy accrues (mmHg)

// ---------------- Symptom scores ------------------------------------------
CAT_INT     : 14.0   : CAT intercept
CAT_FEV1    : 0.30   : CAT points per % predicted FEV1 below 70
CAT_MUC     : 1.5    : CAT points per unit mucus index above baseline
CAT_NEUT    : 1.0    : CAT points per unit relative neutrophil burden

// ---------------- Dose switches -------------------------------------------
ON_LAMA     : 0      : LAMA on/off
ON_LABA     : 0      : LABA on/off
ON_ICS      : 0      : ICS on/off
ON_PDE4     : 0      : PDE4 inhibitor on/off
ON_AZI      : 0      : Azithromycin on/off

$INIT @annotated
SMK      : 1.0    : Smoking exposure state
ROS      : 1.0    : Airway oxidant burden (normalised)
A1AT     : 1.0    : Functional alpha-1 antitrypsin (normalised)
NFKB     : 1.0    : Epithelial/macrophage NF-kB activity (normalised)
IL8      : 8000.0 : Sputum CXCL8 (pg/mL)
TNFA     : 22.0   : Sputum TNF-alpha (pg/mL)
NEUT     : 5.0    : Sputum neutrophils (x10^6/mL)
NE       : 1.0    : Free neutrophil elastase (normalised)
MMP9     : 1.0    : Active MMP-9 (normalised)
IL5      : 1.0    : IL-5 / ILC2 type-2 drive (normalised)
EOS      : 200.0  : Blood eosinophils (cells/uL)
MUC      : 1.0    : Mucus / MUC5AC index (normalised)
BACT     : 1.0    : Airway bacterial load (normalised)
CRP      : 4.0    : Serum CRP (mg/L)
FIB      : 3.8    : Plasma fibrinogen (g/L)
EMPH     : 20.0   : Emphysema index (% LAA-950)
FEV1S    : 55.0   : Structural FEV1 (% predicted)
PVR      : 200.0  : Pulmonary vascular resistance (dyn.s.cm-5)
RVMI     : 1.0    : RV mass index (normalised)
AE_CUM   : 0.0    : Cumulative expected exacerbations
LAMA_LU  : 0.0    : Tiotropium lung lining fluid (ug)
LAMA_CE  : 0.0    : Tiotropium central (ug)
LAMA_PE  : 0.0    : Tiotropium peripheral (ug)
OCC_M3   : 0.0    : M3 receptor occupancy (fraction)
LABA_LU  : 0.0    : Salmeterol lung lining fluid (ug)
LABA_CE  : 0.0    : Salmeterol central (ug)
LABA_PE  : 0.0    : Salmeterol peripheral (ug)
OCC_B2   : 0.0    : beta2 receptor occupancy (fraction)
ICS_LU   : 0.0    : Budesonide free lung (ug)
ICS_ES   : 0.0    : Budesonide esterified lung depot (ug)
ICS_CE   : 0.0    : Budesonide central (ug)
ICS_PE   : 0.0    : Budesonide peripheral (ug)
OCC_GR   : 0.0    : Glucocorticoid receptor occupancy (fraction)
PDE4_GU  : 0.0    : Roflumilast gut depot (ug)
PDE4_CE  : 0.0    : Roflumilast central (ug)
PDE4_PE  : 0.0    : Roflumilast peripheral (ug)
NOX_CE   : 0.0    : Roflumilast N-oxide (ug)
AZI_GU   : 0.0    : Azithromycin gut depot (ug)
AZI_CE   : 0.0    : Azithromycin central (ug)
AZI_PE   : 0.0    : Azithromycin tissue/macrophage (ug)

$MAIN
// Patient-specific initial conditions.
FEV1S_0 = FEV1_INIT;
EMPH_0  = EMPH_INIT;

// Dose amounts are entered as the nominal inhaled or oral dose (ug);
// bioavailability / lung-deposition factors are applied here.
F_LAMA_LU = FLUNG_LAMA;
F_LABA_LU = FLUNG_LABA;
F_ICS_LU  = FLUNG_ICS;
F_PDE4_GU = F_PDE4;
F_AZI_GU  = F_AZI;

$GLOBAL
#define V_ELF 0.030   // lung epithelial lining fluid volume (L)

$ODE
// ============ smoking exposure and oxidant burden =========================
double smk_target = (SOLVERTIME/24.0 < QUIT_DAY) ? SMOKE_RATE : 0.0;
dxdt_SMK = KSMK * (smk_target - SMK);

double kin_ros = KOUT_ROS / (ROS_ENDO + 1.0);
dxdt_ROS = kin_ros * (ROS_ENDO + SMK) - KOUT_ROS * ROS;

// HDAC2 activity: oxidant-driven loss -> corticosteroid insensitivity
double HDAC2 = 1.0 / (1.0 + pow(ROS/ROS50_HDAC, HILL_HDAC));
double HDAC2_REF = 1.0 / (1.0 + pow(1.0/ROS50_HDAC, HILL_HDAC));

// ============ drug concentrations and receptor occupancies ================
double C_LAMA_ELF = LAMA_LU / V_ELF;
double C_LAMA_P   = LAMA_CE / VC_LAMA;
dxdt_LAMA_LU = -KA_LAMA * LAMA_LU;
dxdt_LAMA_CE =  KA_LAMA * LAMA_LU - (CL_LAMA + Q_LAMA) * C_LAMA_P
                + Q_LAMA * (LAMA_PE / VP_LAMA);
dxdt_LAMA_PE =  Q_LAMA * C_LAMA_P - Q_LAMA * (LAMA_PE / VP_LAMA);
double kon_M3 = KOFF_M3 / KD_M3;
dxdt_OCC_M3 = kon_M3 * C_LAMA_ELF * (1.0 - OCC_M3) - KOFF_M3 * OCC_M3;

double C_LABA_ELF = LABA_LU / V_ELF;
double C_LABA_P   = LABA_CE / VC_LABA;
dxdt_LABA_LU = -KA_LABA * LABA_LU;
dxdt_LABA_CE =  KA_LABA * LABA_LU - (CL_LABA + Q_LABA) * C_LABA_P
                + Q_LABA * (LABA_PE / VP_LABA);
dxdt_LABA_PE =  Q_LABA * C_LABA_P - Q_LABA * (LABA_PE / VP_LABA);
double kon_B2 = KOFF_B2 / KD_B2;
dxdt_OCC_B2 = kon_B2 * C_LABA_ELF * (1.0 - OCC_B2) - KOFF_B2 * OCC_B2;

double C_ICS_ELF = ICS_LU / V_ELF;
double C_ICS_P   = ICS_CE / VC_ICS;
dxdt_ICS_LU = -(KA_ICS + KEST_ICS) * ICS_LU + KHYD_ICS * ICS_ES;
dxdt_ICS_ES =  KEST_ICS * ICS_LU - KHYD_ICS * ICS_ES;
dxdt_ICS_CE =  KA_ICS * ICS_LU - (CL_ICS + Q_ICS) * C_ICS_P
               + Q_ICS * (ICS_PE / VP_ICS);
dxdt_ICS_PE =  Q_ICS * C_ICS_P - Q_ICS * (ICS_PE / VP_ICS);
double kon_GR = KOFF_GR / KD_GR;
dxdt_OCC_GR = kon_GR * C_ICS_ELF * (1.0 - OCC_GR) - KOFF_GR * OCC_GR;

double C_PDE4_P = PDE4_CE / VC_PDE4;
double C_NOX    = NOX_CE / V_NOX;
dxdt_PDE4_GU = -KA_PDE4 * PDE4_GU;
dxdt_PDE4_CE =  KA_PDE4 * PDE4_GU - (CL_PDE4 + Q_PDE4) * C_PDE4_P
                + Q_PDE4 * (PDE4_PE / VP_PDE4);
dxdt_PDE4_PE =  Q_PDE4 * C_PDE4_P - Q_PDE4 * (PDE4_PE / VP_PDE4);
dxdt_NOX_CE  =  FM_NOX * CL_PDE4 * C_PDE4_P - CL_NOX * C_NOX;

double C_AZI_P = AZI_CE / VC_AZI;
double C_AZI_T = AZI_PE / VP_AZI;
dxdt_AZI_GU = -KA_AZI * AZI_GU;
dxdt_AZI_CE =  KA_AZI * AZI_GU - (CL_AZI + Q_AZI) * C_AZI_P
               + Q_AZI * C_AZI_T;
dxdt_AZI_PE =  Q_AZI * C_AZI_P - Q_AZI * C_AZI_T;

// ============ pharmacodynamic effect terms ================================
double E_M3  = ON_LAMA * OCC_M3;
double E_B2  = ON_LABA * OCC_B2;
// ICS transrepression requires HDAC2; type-2 suppression does not
double E_ICS_NF = ON_ICS * EMAX_ICS_NF * OCC_GR * (HDAC2 / HDAC2_REF);
if (E_ICS_NF > 0.95) E_ICS_NF = 0.95;
double E_ICS_T2 = ON_ICS * EMAX_ICS_T2 * OCC_GR;
double E_ICS_MU = ON_ICS * EMAX_ICS_MU * OCC_GR;

double EQ_PDE4 = C_PDE4_P + POT_NOX * C_NOX;
double OCC_PDE4 = EQ_PDE4 / (EC50_PDE4 + EQ_PDE4);
double E_PDE4_NF = ON_PDE4 * EMAX_PDE4_NF * OCC_PDE4;
double E_PDE4_MU = ON_PDE4 * EMAX_PDE4_MU * OCC_PDE4;

double OCC_AZI = C_AZI_T / (EC50_AZI + C_AZI_T);
double E_AZI_B  = ON_AZI * EMAX_AZI_B * OCC_AZI;
double E_AZI_NF = ON_AZI * EMAX_AZI_NF * OCC_AZI;

// ============ alpha-1 antitrypsin =========================================
double ksyn_a1at = (KOUT_A1AT + KOX_A1AT);
dxdt_A1AT = ksyn_a1at * A1AT_GENE - (KOUT_A1AT + KOX_A1AT * ROS) * A1AT;

// ============ NF-kB and cytokines =========================================
double kin_nf = KOUT_NF / (1.0 + TLR_BACT);
double nf_drive = (ROS + TLR_BACT * BACT)
                  * (1.0 - E_ICS_NF) * (1.0 - E_PDE4_NF) * (1.0 - E_AZI_NF);
dxdt_NFKB = kin_nf * nf_drive - KOUT_NF * NFKB;

dxdt_IL8  = KOUT_IL8 * IL8_SET * NFKB - KOUT_IL8 * IL8;
dxdt_TNFA = KOUT_TNF * TNF_SET * NFKB - KOUT_TNF * TNFA;

// ============ neutrophils and proteases ===================================
dxdt_NEUT = KOUT_NEUT * NEUT_SET * pow(IL8/IL8_SET, HILL_NEUT) - KOUT_NEUT * NEUT;

double a1at_eff = (A1AT > 0.05) ? A1AT : 0.05;
dxdt_NE   = KOUT_NE * (NEUT/NEUT_SET) / a1at_eff - KOUT_NE * NE;
dxdt_MMP9 = KOUT_MMP9 * (0.5*(NEUT/NEUT_SET) + 0.5*NFKB) - KOUT_MMP9 * MMP9;

// ============ type-2 axis =================================================
dxdt_IL5 = KOUT_IL5 * (1.0 - E_ICS_T2) - KOUT_IL5 * IL5;
dxdt_EOS = KOUT_EOS * EOS_SET * IL5 - KOUT_EOS * EOS;

// ============ mucus and airway bacteria ===================================
// elastase drive on MUC5AC saturates (EGFR pathway is capacity limited);
// without it the NE -> MUC -> bacteria -> NF-kB -> IL-8 -> neutrophil -> NE
// loop has gain > 1 in severe antiprotease deficiency and runs away.
double NE_sat = 2.0 * NE / (1.0 + NE);
double muc_drive = (0.5*NFKB + 0.5*NE_sat)
                   * (1.0 - EMAX_M3_MUC * E_M3)
                   * (1.0 - E_PDE4_MU) * (1.0 - E_ICS_MU);
dxdt_MUC = KOUT_MUC * muc_drive - KOUT_MUC * MUC;

double bact_drive = MUC * (1.0 + FBACT_ICS * (E_ICS_NF/EMAX_ICS_NF))
                    * (1.0 - E_AZI_B);
double bact_clear = KOUT_BACT * (1.0 + EMAX_B2_MCC * E_B2);
dxdt_BACT = KOUT_BACT * bact_drive - bact_clear * BACT;

// ============ systemic inflammation =======================================
dxdt_CRP = KOUT_CRP * CRP_SET * (0.6*(IL8/IL8_SET) + 0.4*BACT) - KOUT_CRP * CRP;
dxdt_FIB = KOUT_FIB * FIB_SET * (0.5*(IL8/IL8_SET) + 0.5*(TNFA/TNF_SET)) - KOUT_FIB * FIB;

// ============ exacerbation hazard =========================================
double sev = pow(FEV1_SEVREF / ((FEV1S > 10.0) ? FEV1S : 10.0), SEV_POW);
double hz  = W_NEUT * (NEUT/NEUT_SET)
           + W_EOS  * (EOS/EOS_REF)
           + W_BACT * BACT
           + W_MUC  * MUC;
double lambda_AE = LAMBDA0 * AE_HIST * sev * hz;
if (lambda_AE < 0.0) lambda_AE = 0.0;
dxdt_AE_CUM = lambda_AE / 8760.0;

// ============ structural progression ======================================
// square-root dependence on free elastase: alveolar wall destruction is
// diffusion/contact limited rather than linear in protease burden
double prot_load = W_EMPH_NE * sqrt(NE) + (1.0 - W_EMPH_NE) * MMP9;
dxdt_EMPH = K_EMPH * prot_load * (1.0 - EMPH/EMPH_MAX);
double emph_rate_yr = dxdt_EMPH * 8760.0;

double decline = DECL_BASE + DECL_ROS * ROS + DECL_AE * lambda_AE
                 + DECL_EMPH * emph_rate_yr;
dxdt_FEV1S = -decline / 8760.0;

// ============ gas exchange and pulmonary circulation ======================
double em3_ode = ON_LAMA * EMAX_M3 * OCC_M3;
double eb2_ode = ON_LABA * EMAX_B2 * OCC_B2;
double ebd_ode = em3_ode + eb2_ode - BD_INTERACT * em3_ode * eb2_ode;
double fev1_obs_ode = FEV1S * (1.0 + ebd_ode - K_REV_MUC * (MUC - 1.0));
double spo2_ode = SPO2_MIN + SPO2_RANGE /
                  (1.0 + exp(-(fev1_obs_ode - SPO2_MID)/SPO2_SLOPE));
double hpv = (HPV_THRESH - spo2_ode > 0.0) ? (HPV_THRESH - spo2_ode) : 0.0;
double emphv = (EMPH - EMPH_VTHRESH > 0.0) ? (EMPH - EMPH_VTHRESH) : 0.0;
double pvr_ss = PVR_MIN + K_HPV * hpv + K_EMPHV * emphv;
dxdt_PVR = KOUT_PVR * (pvr_ss - PVR);

double mpap_ode = (PVR/80.0) * CO_REST + PAWP;
double rv_drive = (mpap_ode - MPAP_RV > 0.0) ? (mpap_ode - MPAP_RV) : 0.0;
dxdt_RVMI = KIN_RV * rv_drive - KOUT_RV * (RVMI - 1.0);

$TABLE
// ---- bronchodilation and observed lung function --------------------------
double EM3 = ON_LAMA * EMAX_M3 * OCC_M3;
double EB2 = ON_LABA * EMAX_B2 * OCC_B2;
double E_BD = EM3 + EB2 - BD_INTERACT * EM3 * EB2;
double FEV1 = FEV1S * (1.0 + E_BD - K_REV_MUC * (MUC - 1.0));
double FEV1_mL = FEV1 / 100.0 * FEV1_PRED_L * 1000.0;

double GOLD = (FEV1 >= 80.0) ? 1.0 : (FEV1 >= 50.0) ? 2.0 : (FEV1 >= 30.0) ? 3.0 : 4.0;

// ---- gas exchange / haemodynamics ----------------------------------------
double SpO2 = SPO2_MIN + SPO2_RANGE / (1.0 + exp(-(FEV1 - SPO2_MID)/SPO2_SLOPE));
double mPAP = (PVR/80.0) * CO_REST + PAWP;
double PVR_WU = PVR / 80.0;

// ---- exacerbation hazard (reported) --------------------------------------
double SEVT = pow(FEV1_SEVREF / ((FEV1S > 10.0) ? FEV1S : 10.0), SEV_POW);
double HZT  = W_NEUT*(NEUT/NEUT_SET) + W_EOS*(EOS/EOS_REF)
            + W_BACT*BACT + W_MUC*MUC;
double AE_RATE = LAMBDA0 * AE_HIST * SEVT * HZT;

// ---- symptoms ------------------------------------------------------------
double CAT = CAT_INT + CAT_FEV1 * (70.0 - FEV1)
           + CAT_MUC * (MUC - 1.0) + CAT_NEUT * (NEUT/NEUT_SET - 1.0);
if (CAT > 40.0) CAT = 40.0;
if (CAT < 0.0)  CAT = 0.0;
double mMRC = 0.5 + 0.055 * (70.0 - FEV1) + 0.6 * (MUC - 1.0);
if (mMRC > 4.0) mMRC = 4.0;
if (mMRC < 0.0) mMRC = 0.0;

// ---- plasma / lung concentrations (ng/mL) --------------------------------
double CP_LAMA = LAMA_CE / VC_LAMA;
double CP_LABA = LABA_CE / VC_LABA;
double CP_ICS  = ICS_CE  / VC_ICS;
double CP_PDE4 = PDE4_CE / VC_PDE4;
double CP_NOX  = NOX_CE  / V_NOX;
double CP_AZI  = AZI_CE  / VC_AZI;
double CT_AZI  = AZI_PE  / VP_AZI;
double CELF_LAMA = LAMA_LU / 0.030;
double CELF_LABA = LABA_LU / 0.030;
double CELF_ICS  = ICS_LU  / 0.030;

// ---- derived mechanistic readouts ----------------------------------------
double HDAC2T = 1.0 / (1.0 + pow(ROS/ROS50_HDAC, HILL_HDAC));
double EQ_PD = CP_PDE4 + POT_NOX * CP_NOX;
double OCCPDE4 = EQ_PD / (EC50_PDE4 + EQ_PD);
double OCCAZI  = CT_AZI / (EC50_AZI + CT_AZI);

$CAPTURE
FEV1 FEV1_mL GOLD E_BD EM3 EB2 SpO2 mPAP PVR_WU AE_RATE CAT mMRC
CP_LAMA CP_LABA CP_ICS CP_PDE4 CP_NOX CP_AZI CT_AZI
CELF_LAMA CELF_LABA CELF_ICS HDAC2T OCCPDE4 OCCAZI
'

mod_copd <- mcode("COPD_QSP_V2", code_copd, quiet = TRUE)

# =============================================================================
# DOSING
# =============================================================================
# Amounts are the NOMINAL inhaled or oral dose in micrograms. Lung deposition
# and oral bioavailability are applied inside the model ($MAIN F_ settings),
# so the numbers below are the ones on the inhaler or the tablet.
copd_doses <- function(days = 365) {
  list(
    LAMA = ev(cmt = "LAMA_LU", amt = 18,     ii = 24, addl = days - 1),
    LABA = ev(cmt = "LABA_LU", amt = 50,     ii = 12, addl = days * 2 - 1),
    ICS  = ev(cmt = "ICS_LU",  amt = 400,    ii = 12, addl = days * 2 - 1),
    PDE4 = ev(cmt = "PDE4_GU", amt = 500,    ii = 24, addl = days - 1),
    AZI  = ev(cmt = "AZI_GU",  amt = 250000, ii = 24, addl = days - 1)
  )
}

# =============================================================================
# TREATMENT SCENARIOS
# =============================================================================
copd_scenarios <- function(days = 365) {
  d <- copd_doses(days)
  list(
    "1. Placebo (natural history)" = list(
      par = list(), ev = NULL),
    "2. LAMA (tiotropium 18 ug qd)" = list(
      par = list(ON_LAMA = 1), ev = d$LAMA),
    "3. LABA (salmeterol 50 ug bid)" = list(
      par = list(ON_LABA = 1), ev = d$LABA),
    "4. LAMA + LABA" = list(
      par = list(ON_LAMA = 1, ON_LABA = 1), ev = c(d$LAMA, d$LABA)),
    "5. ICS + LABA (budesonide 400 ug bid)" = list(
      par = list(ON_ICS = 1, ON_LABA = 1), ev = c(d$ICS, d$LABA)),
    "6. Triple (LAMA + LABA + ICS)" = list(
      par = list(ON_LAMA = 1, ON_LABA = 1, ON_ICS = 1),
      ev = c(d$LAMA, d$LABA, d$ICS)),
    "7. Triple + roflumilast 500 ug qd" = list(
      par = list(ON_LAMA = 1, ON_LABA = 1, ON_ICS = 1, ON_PDE4 = 1),
      ev = c(d$LAMA, d$LABA, d$ICS, d$PDE4)),
    "8. Triple + azithromycin 250 mg qd" = list(
      par = list(ON_LAMA = 1, ON_LABA = 1, ON_ICS = 1, ON_AZI = 1),
      ev = c(d$LAMA, d$LABA, d$ICS, d$AZI)),
    "9. Smoking cessation alone" = list(
      par = list(QUIT_DAY = 0), ev = NULL),
    "10. Smoking cessation + triple" = list(
      par = list(QUIT_DAY = 0, ON_LAMA = 1, ON_LABA = 1, ON_ICS = 1),
      ev = c(d$LAMA, d$LABA, d$ICS))
  )
}

#' Run one scenario.
#' @param sc   element of copd_scenarios()
#' @param extra named list of parameter overrides (phenotype, etc.)
#' @param end  simulation end in hours
copd_run <- function(sc, extra = list(), end = 8760, delta = 6) {
  pl <- utils::modifyList(sc$par, extra)
  m  <- if (length(pl)) param(mod_copd, pl) else mod_copd
  out <- if (is.null(sc$ev)) mrgsim(m, end = end, delta = delta)
         else mrgsim(m, events = sc$ev, end = end, delta = delta)
  as.data.frame(out)
}

#' Acute exacerbation challenge: a bacterial/viral load delivered over 3 days.
copd_challenge <- function(day = 30, size = 36) {
  ev(cmt = "BACT", amt = size, time = day * 24, rate = size / 72)
}

# =============================================================================
# DEMONSTRATION RUN
# =============================================================================
if (!exists("COPD_SOURCE_ONLY") || !isTRUE(COPD_SOURCE_ONLY)) {

  scen <- copd_scenarios(365)
  res  <- lapply(scen, copd_run)
  pbo  <- res[[1]]
  trough <- function(o) o$FEV1[which.min(abs(o$time - 8736))]

  tab <- do.call(rbind, lapply(names(res), function(n) {
    o <- res[[n]]
    data.frame(
      Scenario       = n,
      FEV1_trough    = round(trough(o), 2),
      dFEV1_mL       = round((trough(o) - trough(pbo)) * 30, 0),
      decline_mL_yr  = round((tail(o$FEV1S, 1) - o$FEV1S[1]) * 30, 1),
      Exac_1yr       = round(tail(o$AE_CUM, 1), 3),
      Exac_RR        = round(tail(o$AE_CUM, 1) / tail(pbo$AE_CUM, 1), 3),
      IL8_ng_mL      = round(tail(o$IL8, 1) / 1000, 2),
      Eos            = round(tail(o$EOS, 1), 0),
      Bact           = round(tail(o$BACT, 1), 3),
      CRP            = round(tail(o$CRP, 1), 2),
      Emph_pct       = round(tail(o$EMPH, 1), 2),
      mPAP           = round(tail(o$mPAP, 1), 1),
      CAT            = round(tail(o$CAT, 1), 1),
      stringsAsFactors = FALSE)
  }))

  cat("\nCOPD QSP model v2 — 10 scenarios, 52 weeks\n")
  cat(strrep("=", 78), "\n")
  print(tab, row.names = FALSE)

  cat("\nBlood-eosinophil gradient in ICS benefit",
      "(triple vs LAMA/LABA exacerbation RR):\n")
  for (e in c(75, 150, 300, 500)) {
    a <- copd_run(scen[[6]], list(EOS_SET = e))
    b <- copd_run(scen[[4]], list(EOS_SET = e))
    cat(sprintf("   %4.0f cells/uL  RR %.3f\n", e,
                tail(a$AE_CUM, 1) / tail(b$AE_CUM, 1)))
  }

  cat("\nAcute exacerbation challenge on placebo (3-day bacterial load, day 30):\n")
  ch <- as.data.frame(mrgsim(mod_copd, events = copd_challenge(),
                             end = 2160, delta = 1))
  w  <- subset(ch, time >= 700)
  cat(sprintf("   CRP peak %.1f mg/L   IL-8 peak %.1f ng/mL   FEV1 nadir %+.0f mL   CAT peak %.1f\n",
              max(w$CRP), max(w$IL8) / 1000,
              (min(w$FEV1) - ch$FEV1[ch$time == 719]) * 30, max(w$CAT)))

  cat("\nAlpha-1 antitrypsin genotype, 5-year progression:\n")
  for (g in c(1.00, 0.55, 0.15)) {
    o <- copd_run(scen[[1]], list(A1AT_GENE = g), end = 8760 * 5, delta = 24)
    cat(sprintf("   gene dose %.2f  emphysema %.2f %%LAA/yr   FEV1 %.1f mL/yr\n",
                g, (tail(o$EMPH, 1) - o$EMPH[1]) / 5,
                (tail(o$FEV1S, 1) - o$FEV1S[1]) * 30 / 5))
  }

  if (requireNamespace("ggplot2", quietly = TRUE) &&
      requireNamespace("dplyr", quietly = TRUE)) {
    suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
    long <- bind_rows(lapply(names(res), function(n)
      transform(res[[n]], Scenario = n, day = time / 24)))
    p1 <- ggplot(long, aes(day, FEV1, colour = Scenario)) +
      geom_line(linewidth = 0.8) +
      labs(title = "FEV1 (% predicted) over 52 weeks",
           subtitle = "Bronchodilators shift the level; only cessation changes the slope",
           x = "Day", y = "FEV1 (% predicted)") +
      theme_bw(base_size = 11) + theme(legend.position = "bottom")
    p2 <- ggplot(long, aes(day, AE_CUM, colour = Scenario)) +
      geom_line(linewidth = 0.8) +
      labs(title = "Cumulative expected exacerbations",
           x = "Day", y = "Events") +
      theme_bw(base_size = 11) + theme(legend.position = "none")
    print(p1); print(p2)
  }

  cat("\nDone. 40 ODE states, 10 scenarios.",
      "Run copd_validation_check.R to assert the calibration targets.\n")
}
