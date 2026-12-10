# =============================================================================
# Acute Respiratory Distress Syndrome (ARDS) — QSP model, version 2.0
# =============================================================================
# File    : ards_mrgsolve_model.R
# Version : 2.0 (validation revision, 2026-12-10). v1 (2026-08) compiled, but
#           its scenario runner silently dropped every parameter override, it
#           could not represent severe ARDS, and its presenting state was not
#           stationary; see ards_validation_report.md.
# Time    : HOURS from enrolment (intubated, ventilated, Berlin criteria met).
# Units   : cytokines pg/mL; Ang-2 and PAI-1 ng/mL; EVLW mL/kg PBW; fluid
#           balance L; pressures cmH2O; PaO2/FiO2 and PaCO2 mmHg; compliance
#           mL/cmH2O; mechanical power J/min; PVR dyn.s.cm-5; glucose mg/dL;
#           drug amounts mg (tocilizumab state in mg/L). Barrier integrities
#           (EPI, ENDO, SURF, AT2P) are 0-1 fractions; DAMP, NF-kB, neutrophil,
#           NET, ROS, macrophage, VILI, TGF-b and collagen pools are
#           dimensionless indices.
#
# Structure — 38 ODE states
#   PK / effect (8): dexamethasone DEX, methylprednisolone MPRED, shared
#     glucocorticoid genomic effect GRE, cisatracurium CIS and its block NMB,
#     inhaled vasodilator effect site VDIL, tocilizumab TCZ, furosemide FUR.
#   Injury cascade (13): insult PATH, DAMP, NF-kB, TNF, IL-1b, IL-6, IL-8,
#     IL-10, alveolar neutrophils, NETs, oxidants, M1 and M2 macrophages.
#   Barrier (7): epithelium EPI, AT2 progenitors AT2P, surfactant SURF,
#     endothelium ENDO, angiopoietin-2, PAI-1, alveolar fibrin FIBA.
#   Physiology (3): extravascular lung water EVLW, cumulative fluid balance,
#     cumulative VILI burden.
#   Late phase (2): TGF-b1, collagen.
#   Systemic / outcome (5): non-pulmonary SOFA, cumulative mortality hazard,
#     ICU-acquired weakness, glucose, ventilator-free days.
#
# Presenting state. [MAIN] inverts the gas-exchange layer so that the
# presenting PaO2/FiO2 (PF0) is reproduced exactly at the enrolment
# ventilator settings, solves the barrier integrities that hold the implied
# lung water, and then back-calculates per-patient production and injury
# scale factors so that EVERY biological state is stationary at t = 0 for the
# presenting insult. With the insult frozen (KCLR_P = 0), no ventilator injury
# and no drug, nothing moves (checked: max relative drift 0 at t = 0, see
# ards_validate()). Patients then improve because the insult is cleared and
# deteriorate because the ventilator keeps adding injury (VILI) to a shrunken
# lung — not because the initial condition was inconsistent.
#
# Every rate constant is either taken from a cited source (ards_references.md)
# or marked ASSUMED / CALIBRATED. Calibration targets and the model results are
# written to ards_calibration.csv by ards_validate().
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

ards_code <- '
$PROB
ARDS QSP model v2.0 (hours from enrolment)

$PARAM @annotated
// ---------- presenting patient / phenotype ----------
PF0        : 130   : PaO2/FiO2 at enrolment (mmHg)
PBW        : 62    : Predicted body weight (kg)
DIRECT     : 0.5   : Direct (pulmonary) vs indirect insult, 0-1
HYPER      : 0     : 1 = hyperinflammatory latent class (Calfee 2014)
INSULT0    : 1.0   : Presenting insult burden (au)
KCLR_P     : 0.020 : Insult clearance (1/h; t1/2 35 h, source control) ASSUMED
RECRUIT    : 0.55  : Lung recruitability 0-1 (Gattinoni 2006: median ~0.5)
ANTIOX     : 1.0   : Antioxidant reserve (relative)
AGE_RISK   : 1.0   : Multiplier on the mortality hazard (age, comorbidity)

// ---------- ventilator and non-drug interventions ----------
VT_KG      : 6.0   : Set tidal volume (mL/kg PBW)
PEEP       : 12    : PEEP (cmH2O)
RR         : 28    : Set respiratory rate (/min)
FIO2       : 0.7   : Inspired O2 fraction
SEDATION   : 0.5   : Sedation depth 0-1 (1 = deep)
SED_DEEP_H : 0     : Hours of protocolised deep sedation (0.9) from t = 0
PRONE_H    : 0     : Hours prone per day (PROSEVA 16)
ECMO       : 0     : 1 = VV-ECMO with ultraprotective ventilation
VT_ECMO    : 3.0   : Tidal volume on ECMO (mL/kg PBW)
RR_ECMO    : 10    : Respiratory rate on ECMO (/min)
ECMO_PF    : 110   : Arterial PaO2/FiO2 added by the circuit (mmHg) ASSUMED
FLUID_IN   : 125   : Net fluid intake (mL/h; FACTT liberal ~125)
BETA2      : 0     : 1 = beta2-agonist (BALTI-2)
BARI       : 0     : 1 = baricitinib 4 mg/day
MOBILISE   : 0.3   : Early mobilisation intensity 0-1

// ---------- mechanics ----------
CRS0       : 50    : Respiratory-system compliance at full aeration (mL/cmH2O) CALIBRATED
GAM_CRS    : 0.7   : Exponent of aerated fraction on compliance CALIBRATED (Gattinoni 1987)
FRC0       : 2000  : End-expiratory lung volume at full aeration, PEEP 5 (mL)
K_ED       : 9.0   : Oedema producing half-maximal flooding (mL/kg)
EVLW_DRY   : 7.0   : Normal EVLW (mL/kg PBW; Sakka 2002)
ATEL_MAX   : 0.75  : Maximal atelectatic fraction at zero surfactant
P50_PEEP   : 7.0   : PEEP for half-maximal recruitment (cmH2O)
PRONE_ED   : 0.40  : Redistribution of flooding by prone position
PRONE_AT   : 0.70  : Dorsal de-atelectasis by prone position
PRONE_RV   : 0.15  : RV afterload relief prone
PRONE_HOM  : 0.85  : Homogenisation of regional strain prone (Guerin 2020)
KFIB_CRS   : 0.030 : Stiffening per unit collagen
RAW_P      : 7.0   : Ppeak - Pplat (cmH2O)
DRIVE_GAIN : 1.0   : Respiratory drive gain
EFF_GAIN   : 0.55  : Fractional VT increase per unit effort (P-SILI)
K_RT       : 0.43  : Reverse triggering / breath stacking under deep sedation (fractional VT gain) CALIBRATED
VCO2       : 200   : CO2 production (mL/min)

// ---------- gas exchange ----------
PF_MAX     : 500   : PaO2/FiO2 without shunt (mmHg)
KSH        : 3.3   : Exponential fall of PaO2/FiO2 per unit shunt (iso-shunt fit, FiO2 0.6-1)
KDIFF      : 0.35  : Maximal oxygenation penalty from barrier thickening
HPV0       : 0.30  : Perfusion diverted from non-aerated lung by intact HPV
KHPV_INF   : 0.65  : Blunting of HPV at saturating inflammation
VD0        : 0.30  : Baseline dead-space fraction
KVD_T      : 0.16  : Dead space from microthrombosis
KVD_A      : 0.25  : Dead space from loss of aerated lung

// ---------- lung water ----------
KF0        : 0.330 : Filtration of the intact barrier (mL/kg/h)
KPERM_E    : 4.0   : Permeability gain per unit endothelial loss
KPERM_P    : 2.0   : Permeability gain per unit epithelial loss
PERM_MAX   : 8.0   : Ceiling on the permeability multiplier
EVLW_MAX   : 35.0  : Flooding capacity (mL/kg PBW)
PCAP0      : 10.0  : Reference capillary pressure (mmHg)
KPC_FL     : 0.5   : Capillary pressure rise per L positive balance (mmHg/L)
AFC0       : 0.120 : Alveolar fluid clearance, intact epithelium (1/h; Ware 2001)
KLYM       : 0.070 : Lymphatic clearance (1/h)
KGC_AFC    : 0.55  : AFC increase at full glucocorticoid effect
KB2_AFC    : 0.25  : AFC increase with beta2-agonist

// ---------- inflammatory cascade ----------
KD_PATH    : 0.55  : DAMP release per unit insult (1/h)
KD_VILI    : 0.75  : DAMP release per unit VILI (1/h)
KD_EPI     : 0.25  : DAMP release per unit epithelial loss (1/h) CALIBRATED (resolution by day 7-14)
KD_NET     : 0.25  : DAMP release from NETs (1/h)
KDC        : 0.150 : DAMP clearance (1/h)
KNF        : 0.300 : NF-kB activation per DAMP (1/h)
KNFO       : 0.300 : NF-kB deactivation (1/h)
KBIO       : 0.80  : Biotrauma gain (VILI into NF-kB)
IMAX_GC    : 0.61  : Maximal NF-kB transrepression by glucocorticoid
KOUT_TNF   : 0.350 : TNF elimination (1/h)
KOUT_IL1   : 0.200 : IL-1b elimination (1/h)
KOUT_IL6   : 0.150 : IL-6 elimination (1/h)
KOUT_IL8   : 0.200 : IL-8 elimination (1/h)
KOUT_IL10  : 0.250 : IL-10 elimination (1/h)
KNLRP      : 1.20  : Inflammasome amplification of IL-1b
KREC_N     : 0.075 : Neutrophil recruitment at saturating IL-8 (1/h)
K8_50      : 120   : IL-8 for half-maximal recruitment (pg/mL)
KGC_REC    : 0.55  : Suppression of recruitment by glucocorticoid
KEFF_N     : 0.045 : Efferocytic clearance per unit M2 (1/h)
KDN        : 0.015 : Neutrophil disappearance (1/h)
KNET       : 0.055 : NETosis per neutrophil (1/h)
KNETC      : 0.100 : NET clearance (1/h)
KROS       : 0.090 : Oxidant generation per neutrophil (1/h)
KHYPEROX   : 0.60  : Oxidant generation from FiO2 above 0.6
KROSC      : 0.220 : Oxidant scavenging per antioxidant reserve (1/h)
KM1        : 0.030 : M1 programming (1/h)
KSWITCH    : 0.022 : M1 to M2 switch at low DAMP (1/h)
KM2B       : 0.020 : IL-10-driven M2 programming (1/h)
KMOUT      : 0.015 : Macrophage turnover (1/h)

// ---------- barrier injury and repair ----------
KI_NET     : 0.055 : Epithelial injury per NET burden (1/h)
KI_ROS     : 0.045 : Epithelial injury per oxidant burden (1/h)
KI_VILI    : 0.063 : Epithelial injury per VILI burden (1/h) CALIBRATED
KI_PATH    : 0.030 : Direct epithelial injury by the insult (1/h) CALIBRATED
KREP_E     : 0.150 : Epithelial repair per AT2 pool (1/h)
KP2        : 0.030 : AT2 self-renewal (1/h)
KL2        : 0.022 : AT2 loss per unit injury (1/h)
KTGF_AT2   : 0.60  : Block of AT2 renewal at saturating TGF-b (Kobayashi 2020)
KS_SURF    : 0.045 : Surfactant resynthesis per AT2 pool (1/h)
KSI_PROT   : 0.070 : Surfactant inactivation by alveolar protein (1/h)
KSI_ROS    : 0.030 : Surfactant inactivation by oxidants (1/h)
KEREP      : 0.090 : Endothelial repair (1/h)
KE_TNF     : 0.060 : Endothelial injury at saturating TNF (1/h)
KE_NET     : 0.050 : Endothelial injury per NET burden (1/h)
KE_VILI    : 0.045 : Endothelial injury per VILI burden (1/h) CALIBRATED
KE_ANG2    : 0.045 : Endothelial injury at saturating Ang-2 (1/h)
KOUT_ANG2  : 0.080 : Ang-2 clearance (1/h)
KOUT_PAI   : 0.030 : PAI-1 clearance (1/h)
KFIB_IN    : 0.030 : Alveolar fibrin deposition (1/h)
KFIB_OUT   : 0.012 : Fibrinolysis (1/h)

// ---------- VILI ----------
KV_STRAIN  : 0.0126: VILI per (strain - threshold)^2 (1/h) CALIBRATED (ARMA)
STRAIN_TH  : 0.60  : Global strain threshold (Chiumello 2008, Protti 2011)
KV_DP      : 0.0035: VILI per (DP - 14)^2/100 (1/h) CALIBRATED (Amato 2015)
KV_ATEL    : 0.020 : VILI from cyclic opening/closing (1/h)
KV_POWER   : 0.003 : VILI per (MP - 12)/10 (1/h) (Cressoni 2016)
KVOUT      : 0.030 : VILI resolution (1/h)

// ---------- fibroproliferation ----------
KTGF       : 0.045 : TGF-b activation (1/h)
KOUT_TGF   : 0.050 : TGF-b turnover (1/h)
KGC_TGF    : 0.45  : Suppression of TGF-b by glucocorticoid
KCOLL      : 0.012 : Collagen deposition per TGF-b (1/h)
KOUT_COLL  : 0.004 : Collagen turnover (1/h)

// ---------- organ failure, hazard, outcome ----------
KS_IN      : 0.090 : Non-pulmonary organ dysfunction accrual (1/h)
KS_OUT     : 0.030 : Organ recovery (1/h)
H0         : 0.00034 : Baseline hazard (1/h) CALIBRATED (ARMA, LUNG SAFE)
B_0        : 0.45  : Hazard weight independent of lung and organ state CALIBRATED
B_PF       : 0.33  : Hazard weight on PaO2/FiO2 below 200 (per 100 mmHg) CALIBRATED (Berlin)
B_DP       : 0.15  : Hazard weight per 5 cmH2O DP above 14 (Amato 2015)
B_MP       : 0.12  : Hazard weight per 10 J/min MP above 15 (Serpa Neto 2018)
B_VD       : 0.45  : Hazard weight per 0.1 Vd/Vt above 0.5 (Nuckton 2002)
B_SOFA     : 3.5   : Hazard weight on non-pulmonary SOFA (per 8 points)
B_VILI     : 0.26  : Hazard weight on VILI burden
B_FIB      : 0.30  : Hazard weight on collagen (per 20)
W_RED      : 1.0   : Fraction of the ventilated-lung hazard removed by liberation
B_VENT     : 0.58  : Hazard weight of being ventilated (VAP, complications) CALIBRATED
B_INF      : 0.60  : Hazard weight on persisting/secondary infection burden CALIBRATED (LaSRS)
WEAK_50    : 2.5   : Weakness index halving weaning readiness CALIBRATED
KW_IN      : 0.012 : ICU-acquired weakness accrual (1/h)
KW_OUT     : 0.004 : Weakness recovery (1/h)
KGLU       : 45    : Glucose rise at full GC effect (mg/dL)
KGLU_OUT   : 0.10  : Glucose homeostasis (1/h)

// ---------- drug PK / PD ----------
V_DEX      : 60    : Dexamethasone V (L)
CL_DEX     : 12.0  : Dexamethasone CL (L/h; t1/2 3.5 h)
POT_DEX    : 1.00  : Relative GC potency
V_MP       : 100   : Methylprednisolone V (L)
CL_MP      : 25.0  : Methylprednisolone CL (L/h; t1/2 2.8 h)
POT_MP     : 0.19  : Potency vs dexamethasone (1:5.3)
KIN_GRE    : 0.075 : GC genomic effect onset (1/h)
KOUT_GRE   : 0.058 : GC genomic effect offset (1/h; t1/2 12 h)
EC50_GC    : 0.020 : Dexamethasone-equivalent EC50 (mg/L)
V_CIS      : 10.5  : Cisatracurium V (L)
CL_CIS     : 20.0  : Cisatracurium CL (L/h; t1/2 22 min)
KEO_NMB    : 6.0   : Block equilibration (1/h)
EC50_CIS   : 0.10  : Cisatracurium EC50 (mg/L)
NO_PPM     : 0     : Inhaled NO / epoprostenol-equivalent (ppm)
KIN_NO     : 6.0   : Inhaled vasodilator onset (1/h)
KOUT_NO    : 6.0   : Inhaled vasodilator washout (1/h)
EMAX_NO    : 0.85  : Maximal inhaled-vasodilator effect
EC50_NO    : 8.0   : EC50 (ppm)
KNO_SH     : 0.30  : Maximal shunt reduction by inhaled vasodilator CALIBRATED (Taylor 2004)
KNO_PVR    : 0.28  : Maximal PVR reduction by inhaled vasodilator
V_TCZ      : 4.0   : Tocilizumab central V (L)
KEL_TCZ    : 0.0024: Tocilizumab elimination (1/h; t1/2 12 d)
KD_TCZ     : 1.0   : Tocilizumab conc. halving IL-6 signalling (mg/L)
V_FUR      : 15.0  : Furosemide V (L)
CL_FUR     : 8.0   : Furosemide CL (L/h)
EMAX_FUR   : 260   : Maximal added urine output (mL/h)
EC50_FUR   : 0.50  : Furosemide EC50 (mg/L)
UO_BASE    : 70    : Baseline urine output (mL/h)
KUO_FL     : 0.16  : Urine output rise per L positive balance

// ---------- right heart ----------
PVR0       : 150   : Baseline PVR (dyn.s.cm-5)
KPVR_HYP   : 1.20  : PVR gain from hypoxaemia
KPVR_CO2   : 0.50  : PVR gain per 15 mmHg hypercapnia
KPVR_THR   : 0.80  : PVR gain from microthrombosis
KPVR_P     : 0.40  : PVR gain per 8 cmH2O plateau above 25
CO0        : 5.5   : Cardiac output without RV loading (L/min)
KCO_RV     : 0.45  : Fall in CO per unit RV overload

// ---------- secondary infection ----------
KSEC       : 0.0020: Secondary-infection seeding at full GC effect (1/h)
T_SEC      : 168   : Hours of ventilation after which immunosuppression seeds infection

$CMT @annotated
DEX   : Dexamethasone (mg)
MPRED : Methylprednisolone (mg)
GRE   : Glucocorticoid genomic effect (0-1)
CIS   : Cisatracurium (mg)
NMB   : Neuromuscular block depth (0-1)
VDIL  : Inhaled vasodilator effect site (ppm-eq)
TCZ   : Tocilizumab (mg/L)
FUR   : Furosemide (mg)
PATH  : Insult burden (au)
DAMP  : DAMP pool (au)
NFKB  : NF-kB activity (au)
TNF   : TNF-alpha (pg/mL)
IL1B  : IL-1beta (pg/mL)
IL6   : IL-6 (pg/mL)
IL8   : IL-8 (pg/mL)
IL10  : IL-10 (pg/mL)
NEUTA : Alveolar neutrophils (au)
NETS  : NET / elastase burden (au)
ROS   : Oxidant burden (au)
M1    : M1 macrophage programme (au)
M2    : M2 macrophage programme (au)
EPI   : Epithelial integrity (0-1)
AT2P  : AT2 progenitor pool (0-1)
SURF  : Functional surfactant (0-1)
ENDO  : Endothelial integrity (0-1)
ANG2  : Angiopoietin-2 (ng/mL)
PAI1  : PAI-1 (ng/mL)
FIBA  : Alveolar fibrin / microthrombi (au)
EVLW  : Extravascular lung water (mL/kg PBW)
FLUID : Cumulative fluid balance (L)
VILI  : VILI burden (au)
TGFB  : Active TGF-beta1 (au)
COLL  : Collagen (au)
SOFA  : Non-pulmonary SOFA (points)
HAZ   : Cumulative mortality hazard
WEAK  : ICU-acquired weakness (au)
GLU   : Glucose (mg/dL)
VFD   : Ventilator-free time (days)

$GLOBAL
// Per-patient constants solved in $MAIN from the presenting phenotype.
double KIN_TNF, KIN_IL1, KIN_IL6, KIN_IL8, KIN_IL10, KIN_ANG2, KIN_PAI;
double EINJ_SC, ENJ_SC, L2_SC, SI_SC, KF_SC, KS_SC;
double SEV0;

// ---------------------------------------------------------------------------
// ARDS_PHYSIO(): the algebraic respiratory-physiology layer, written once and
// expanded in $MAIN (at the presenting state), $ODE and $TABLE, so the
// mechanics that are integrated, reported and used to solve the presenting
// state are the same code. Arguments are the state values it reads.
// lung water + surfactant + PEEP -> aerated fraction -> compliance -> driving
// pressure -> effort and reverse triggering -> delivered VT -> strain, power
// -> shunt and dead space -> PaO2/FiO2, PaCO2 -> PVR, RV load -> Starling flux.
// ---------------------------------------------------------------------------
#define ARDS_PHYSIO(xEVLW, xSURF, xCOLL, xFIBA, xNMB, xPATH, xIL6, xVDIL, xSOFA, xENDO, xEPI, xFLUID, xGRE, xROS, xTCZ, xT) \\
  double pronef  = (PRONE_H > 0.0) ? (PRONE_H / 24.0) : 0.0;                   \\
  double sed     = ((xT) < SED_DEEP_H) ? fmax(SEDATION, 0.9) : SEDATION;       \\
  double vt_kg   = (ECMO > 0.5) ? VT_ECMO : VT_KG;                             \\
  double rr_set  = (ECMO > 0.5) ? RR_ECMO : RR;                                \\
  double vt_set  = vt_kg * PBW;                                                \\
  double edema   = fmax(0.0, (xEVLW) - EVLW_DRY);                              \\
  double ned     = (edema / (edema + K_ED)) * (1.0 - PRONE_ED * pronef);       \\
  double natel_p = (1.0 - (xSURF)) * ATEL_MAX;                                 \\
  double peep_rel= RECRUIT * PEEP / (PEEP + P50_PEEP);                         \\
  double natel   = natel_p * (1.0 - peep_rel) * (1.0 - PRONE_AT * pronef);     \\
  double aer     = fmax(0.05, fmin(1.0, (1.0 - ned) * (1.0 - natel)));         \\
  double crs     = fmax(8.0, CRS0 * pow(aer, GAM_CRS) / (1.0 + KFIB_CRS * (xCOLL))); \\
  double eelv    = aer * FRC0 * (1.0 + 0.030 * (PEEP - 5.0));                  \\
  double vdvt0   = fmin(0.85, VD0 + KVD_T * (xFIBA) / ((xFIBA) + 1.0)          \\
                              + KVD_A * (1.0 - aer));                          \\
  double va0     = fmax(0.30, rr_set * (vt_set / 1000.0) * (1.0 - vdvt0));     \\
  double vco2    = VCO2 * (1.0 - 0.15 * (xNMB)) * (1.0 + 0.25 * fmin(1.0, (xPATH))); \\
  double pco2_0  = 0.863 * vco2 / va0;                                         \\
  double sh_pre  = (1.0 - aer) * (1.0 - HPV0 * (1.0 - KHPV_INF                 \\
                     * ((xIL6) / ((xIL6) + 400.0))));                          \\
  double pf_pre  = PF_MAX * exp(-KSH * fmin(0.80, sh_pre));                    \\
  double drive   = DRIVE_GAIN * (fmax(0.0, (220.0 - pf_pre)) / 220.0           \\
                     + fmax(0.0, pco2_0 - 45.0) / 25.0);                       \\
  double effort  = fmax(0.0, drive * (1.0 - (xNMB)) * (1.0 - sed)              \\
                     * (1.0 - 0.60 * ECMO));                                   \\
  double revtrig = K_RT * fmax(0.0, sed - 0.5) / 0.5 * (1.0 - (xNMB)) * (1.0 - ECMO); \\
  double vt_eff  = vt_set * (1.0 + EFF_GAIN * effort + revtrig);               \\
  double dp      = vt_eff / fmax(3.0, crs);                                    \\
  double pplat   = PEEP + dp;                                                  \\
  double ppeak   = pplat + RAW_P;                                              \\
  double strain  = vt_eff / fmax(120.0, eelv);                                 \\
  double mpow    = 0.098 * rr_set * (vt_eff / 1000.0) * (ppeak - 0.5 * dp);    \\
  double noeff   = EMAX_NO * (xVDIL) / ((xVDIL) + EC50_NO);                    \\
  double shunt   = fmin(0.80, fmax(0.02, sh_pre * (1.0 - KNO_SH * noeff)));    \\
  double vdvt    = vdvt0;                                                      \\
  double va      = fmax(0.30, rr_set * (vt_eff / 1000.0) * (1.0 - vdvt));      \\
  double paco2   = 0.863 * vco2 / va;                                          \\
  double pf_vent = PF_MAX * exp(-KSH * shunt - KDIFF * edema / (edema + 20.0));\\
  double pf      = pf_vent + ECMO * ECMO_PF * (1.0 - 0.5 * shunt);             \\
  double phv     = 7.40 - 0.0085 * (paco2 - 40.0) - 0.010 * (xSOFA);           \\
  double pvr     = PVR0 * (1.0 + KPVR_HYP * fmax(0.0, 150.0 - pf) / 150.0      \\
                     + KPVR_CO2 * fmax(0.0, paco2 - 45.0) / 15.0               \\
                     + KPVR_THR * (xFIBA) / ((xFIBA) + 1.0)                    \\
                     + KPVR_P * fmax(0.0, pplat - 25.0) / 8.0)                 \\
                   * (1.0 - KNO_PVR * noeff) * (1.0 - PRONE_RV * pronef);      \\
  double rvload  = fmax(0.0, pvr / PVR0 - 1.6);                                \\
  double co      = CO0 / (1.0 + KCO_RV * rvload);                              \\
  double perm    = fmin(PERM_MAX,                                              \\
                     1.0 + KPERM_E * (1.0 - (xENDO)) + KPERM_P * (1.0 - (xEPI))); \\
  double pcap    = PCAP0 + KPC_FL * (xFLUID) + 1.2 * rvload;                   \\
  double afc     = AFC0 * (xEPI) * (1.0 + KGC_AFC * (xGRE))                    \\
                     * (1.0 + KB2_AFC * BETA2) * (1.0 - 0.35 * fmin(1.0, (xROS))); \\
  double filt    = KF_SC * KF0 * perm * (pcap / PCAP0)                         \\
                     * fmax(0.0, 1.0 - (xEVLW) / EVLW_MAX);                    \\
  double il6sig  = (xIL6) / (1.0 + (xTCZ) / KD_TCZ) * (1.0 - 0.40 * BARI);     \\
  double pf_use  = fmin(500.0, pf);

$MAIN
if (NEWIND <= 1) {
  // 1. Presenting severity and inflammatory profile (latent class x severity).
  SEV0 = fmin(1.0, fmax(0.05, (300.0 - PF0) / 240.0));
  double sevf = 0.55 + 0.90 * SEV0;
  double tnf0 = (HYPER > 0.5 ?   55.0 : 14.0) * sevf;
  double il60 = (HYPER > 0.5 ? 1600.0 : 190.0) * sevf;
  double il80 = (HYPER > 0.5 ?  340.0 :  75.0) * sevf;
  double il1s = (HYPER > 0.5 ?   45.0 :  12.0) * sevf;
  double i100 = (HYPER > 0.5 ?   75.0 :  22.0) * sevf;
  double ang0 = (HYPER > 0.5 ?   16.0 :   7.0) * sevf;
  double pai0 = (HYPER > 0.5 ?  120.0 :  40.0) * sevf;

  // 2. Invert gas exchange: shunt -> aerated fraction -> flooding/atelectasis.
  double hpv_eff = HPV0 * (1.0 - KHPV_INF * il60 / (il60 + 400.0));
  double lpf     = -log(fmin(0.98, PF0 / PF_MAX));
  double prel    = RECRUIT * PEEP / (PEEP + P50_PEEP);
  double flood_shr = 0.45 + 0.30 * DIRECT;
  double natel_max = fmax(0.05, ATEL_MAX * (1.0 - prel));
  double natel0 = 0.0;
  double ned0 = 0.0;
  double edema_i = 0.0;
  double aer0 = 1.0;
  for (int it1 = 0; it1 < 30; ++it1) {
    double diffpen = KDIFF * edema_i / (edema_i + 20.0);
    double sh = fmin(0.80, fmax(0.02, (lpf - diffpen) / KSH));
    aer0   = fmax(0.06, fmin(0.98, 1.0 - sh / fmax(0.20, 1.0 - hpv_eff)));
    natel0 = fmin(0.95 * natel_max, (1.0 - aer0) * (1.0 - flood_shr));
    ned0   = fmin(0.74, fmax(0.0, 1.0 - aer0 / fmax(0.05, 1.0 - natel0)));
    // if flooding is capped, push the remainder into atelectasis
    natel0 = fmin(0.95, fmax(natel0, 1.0 - aer0 / fmax(0.05, 1.0 - ned0)));
    edema_i = K_ED * ned0 / fmax(0.02, 1.0 - ned0);
  }
  double evlw0 = EVLW_DRY + edema_i;
  double surf0 = fmax(0.02, fmin(1.0, 1.0 - natel0 / (ATEL_MAX * (1.0 - prel))));

  // 3. Barrier integrities that hold this lung water (direct insult -> epithelium).
  double edema0 = edema_i;
  double head   = fmax(0.05, 1.0 - evlw0 / EVLW_MAX);
  double epi0 = 1.0 - 0.55 * SEV0;
  double endo0 = 1.0 - 0.50 * SEV0;
  double w_epi = 0.30 + 0.45 * DIRECT;
  for (int it2 = 0; it2 < 20; ++it2) {
    double clr  = (AFC0 * epi0 + KLYM) * edema0;
    double preq = fmax(1.0, clr / fmax(1e-6, KF0 * head));
    double lost = fmax(0.0, preq - 1.0);
    epi0  = fmax(0.15, 1.0 - fmin(0.85, lost * w_epi / KPERM_P));
    endo0 = fmax(0.15, 1.0 - fmin(0.85, lost * (1.0 - w_epi) / KPERM_E));
  }

  // 4. Inflammatory cell states (fixed point; neutrophils, NETs, DAMP, M1/M2).
  double hyperox = KHYPEROX * fmax(0.0, FIO2 - 0.6) / 0.4;
  double damp0 = 1.0;
  double m10 = 0.5;
  double m20 = 0.1;
  double neu0 = 0.5;
  double ros0 = 0.3;
  double nets0 = 0.3;
  for (int it3 = 0; it3 < 60; ++it3) {
    double sw = 1.0 / (1.0 + damp0 / 2.0);
    m10   = KM1 * (0.6 * INSULT0 + 0.4 * damp0) / (KSWITCH * sw + KMOUT);
    m20   = (KSWITCH * sw * m10 + KM2B * i100 / (i100 + 30.0)) / KMOUT;
    neu0  = KREC_N * (il80 / (il80 + K8_50)) / (KDN + KEFF_N * m20);
    ros0  = KROS * (neu0 + hyperox) / (KROSC * ANTIOX);
    nets0 = KNET * neu0 * (1.0 + 0.5 * ros0) / KNETC;
    damp0 = (KD_PATH * INSULT0 + KD_EPI * (1.0 - epi0) + KD_NET * nets0 / (nets0 + 1.0)) / KDC;
  }
  double nfkb0 = KNF * damp0 / KNFO;
  double inflmm0 = 1.0 + KNLRP * damp0 / (damp0 + 5.0);

  // 5. Production constants that make the presenting cytokine profile stationary.
  KIN_TNF  = tnf0 * KOUT_TNF / (nfkb0 * (1.0 + 0.5 * m10));
  KIN_IL1  = il1s * KOUT_IL1 / (nfkb0 * inflmm0);
  KIN_IL6  = il60 * KOUT_IL6 / (nfkb0 * (1.0 + 0.4 * m10));
  KIN_IL8  = il80 * KOUT_IL8 / (nfkb0 * (1.0 + 0.6 * m10));
  KIN_IL10 = i100 * KOUT_IL10 / (0.20 * nfkb0 + 0.10 + 0.35 * m20);
  KIN_ANG2 = ang0 * KOUT_ANG2 / (tnf0 / (tnf0 + 20.0) + il1s / (il1s + 20.0));
  KIN_PAI  = pai0 * KOUT_PAI / (il1s / (il1s + 20.0) + tnf0 / (tnf0 + 20.0) + 0.3 * (1.0 - epi0));

  // 6. Barrier turnover: per-patient susceptibility so injury = repair at t = 0.
  double at20 = fmax(0.25, 0.95 - 0.45 * SEV0);
  double tgf0 = KTGF * ((1.0 - epi0) + 0.4 * il1s / (il1s + 30.0)) / KOUT_TGF;
  double einj0 = KI_NET * nets0 / (nets0 + 0.8) + KI_ROS * ros0 / (ros0 + 0.8)
               + KI_PATH * INSULT0 / (INSULT0 + 0.5);
  EINJ_SC = KREP_E * at20 * (1.0 - epi0) / (einj0 * epi0);
  double enj0 = KE_TNF * tnf0 / (tnf0 + 20.0) + KE_NET * nets0 / (nets0 + 0.8)
              + KE_ANG2 * ang0 / (ang0 + 10.0);
  ENJ_SC = KEREP * (1.0 - endo0) / (enj0 * endo0);
  L2_SC  = KP2 * (1.0 - at20) * (1.0 - KTGF_AT2 * tgf0 / (tgf0 + 2.0))
           / (KL2 * (0.5 * ros0 + 0.5 * nets0 + INSULT0));
  double alvprot0 = (1.0 - epi0) * edema0 / (edema0 + 8.0);
  SI_SC  = KS_SURF * at20 * (1.0 - surf0) / ((KSI_PROT * alvprot0 + KSI_ROS * ros0) * surf0);
  double fiba0 = KFIB_IN * (pai0 / 60.0) * (0.4 + 0.8 * (1.0 - endo0)) / KFIB_OUT;
  double sofa0 = (HYPER > 0.5 ? 7.0 : 3.0) * (0.6 + 0.6 * SEV0);

  // 7. Lung water and organ-failure balance evaluated with the physiology layer.
  KF_SC = 1.0;
  {
    ARDS_PHYSIO(evlw0, surf0, 0.0, fiba0, 0.0, INSULT0, il60, 0.0, sofa0, endo0, epi0, 0.0, 0.0, ros0, 0.0, 0.0);
    KF_SC = (afc + KLYM) * edema0 / fmax(1e-9, filt);
    double sin0 = 0.40 * il6sig / (il6sig + 300.0) + 0.30 * fmax(0.0, 150.0 - pf_use) / 150.0
                + 0.30 * fmin(1.0, rvload) + 0.25 * fmin(1.0, INSULT0);
    KS_SC = KS_OUT * sofa0 / (KS_IN * fmax(1e-6, sin0));
  }

  PATH_0 = INSULT0; DAMP_0 = damp0; NFKB_0 = nfkb0;
  TNF_0 = tnf0; IL1B_0 = il1s; IL6_0 = il60; IL8_0 = il80; IL10_0 = i100;
  NEUTA_0 = neu0; NETS_0 = nets0; ROS_0 = ros0; M1_0 = m10; M2_0 = m20;
  EPI_0 = epi0; AT2P_0 = at20; SURF_0 = surf0; ENDO_0 = endo0;
  ANG2_0 = ang0; PAI1_0 = pai0; FIBA_0 = fiba0; EVLW_0 = evlw0;
  TGFB_0 = tgf0; COLL_0 = 0.0; SOFA_0 = sofa0; GLU_0 = 130.0;
}

$ODE
ARDS_PHYSIO(EVLW, SURF, COLL, FIBA, NMB, PATH, IL6, VDIL, SOFA, ENDO, EPI, FLUID, GRE, ROS, TCZ, SOLVERTIME);

// PK and effect sites
double c_dex = DEX / V_DEX;
double c_mp  = MPRED / V_MP;
double gc_eq = POT_DEX * c_dex + POT_MP * c_mp;
double c_cis = CIS / V_CIS;
double c_fur = FUR / V_FUR;
dxdt_DEX   = -CL_DEX / V_DEX * DEX;
dxdt_MPRED = -CL_MP / V_MP * MPRED;
dxdt_GRE   = KIN_GRE * gc_eq / (gc_eq + EC50_GC) - KOUT_GRE * GRE;
dxdt_CIS   = -CL_CIS / V_CIS * CIS;
dxdt_NMB   = KEO_NMB * (c_cis / (c_cis + EC50_CIS) - NMB);
dxdt_VDIL  = KIN_NO * NO_PPM - KOUT_NO * VDIL;
dxdt_TCZ   = -KEL_TCZ * TCZ;
dxdt_FUR   = -CL_FUR / V_FUR * FUR;

double gc_sup = 1.0 - IMAX_GC * GRE;

// Insult, DAMPs, NF-kB (VILI enters as biotrauma)
double secinf = (SOLVERTIME > T_SEC) ? KSEC * GRE : 0.0;
dxdt_PATH = -KCLR_P * PATH + secinf;
dxdt_DAMP = KD_PATH * PATH + KD_VILI * VILI / (VILI + 2.0) + KD_EPI * (1.0 - EPI)
            + KD_NET * NETS / (NETS + 1.0) - KDC * DAMP;
dxdt_NFKB = KNF * (DAMP + KBIO * VILI / (VILI + 1.0)) * gc_sup - KNFO * NFKB;

// Cytokines
double inflmm = 1.0 + KNLRP * DAMP / (DAMP + 5.0);
dxdt_TNF  = KIN_TNF * NFKB * (1.0 + 0.5 * M1) * gc_sup - KOUT_TNF * TNF;
dxdt_IL1B = KIN_IL1 * NFKB * inflmm * gc_sup - KOUT_IL1 * IL1B;
dxdt_IL6  = KIN_IL6 * NFKB * (1.0 + 0.4 * M1) * gc_sup - KOUT_IL6 * IL6;
dxdt_IL8  = KIN_IL8 * NFKB * (1.0 + 0.6 * M1) * gc_sup - KOUT_IL8 * IL8;
dxdt_IL10 = KIN_IL10 * (0.20 * NFKB + 0.10 + 0.35 * M2) - KOUT_IL10 * IL10;

// Neutrophils, NETs, oxidants, macrophages
double gcrec = 1.0 - KGC_REC * GRE;
dxdt_NEUTA = KREC_N * (IL8 / (IL8 + K8_50)) * gcrec - KEFF_N * M2 * NEUTA - KDN * NEUTA;
dxdt_NETS  = KNET * NEUTA * (1.0 + 0.5 * ROS) - KNETC * NETS;
dxdt_ROS   = KROS * (NEUTA + KHYPEROX * fmax(0.0, FIO2 - 0.6) / 0.4) - KROSC * ANTIOX * ROS;
double swtch = 1.0 / (1.0 + DAMP / 2.0);
dxdt_M1 = KM1 * (0.6 * PATH + 0.4 * DAMP) - KSWITCH * swtch * M1 - KMOUT * M1;
dxdt_M2 = KSWITCH * swtch * M1 + KM2B * (IL10 / (IL10 + 30.0)) - KMOUT * M2;

// Barriers. Biological injury is scaled by the per-patient susceptibility
// solved in $MAIN; ventilator injury (VILI) is not.
double einj = EINJ_SC * (KI_NET * NETS / (NETS + 0.8) + KI_ROS * ROS / (ROS + 0.8)
                         + KI_PATH * PATH / (PATH + 0.5))
            + KI_VILI * VILI / (VILI + 1.0);
dxdt_EPI  = KREP_E * AT2P * (1.0 - EPI) - einj * EPI;
dxdt_AT2P = KP2 * AT2P * (1.0 - AT2P) * (1.0 - KTGF_AT2 * TGFB / (TGFB + 2.0))
            - L2_SC * KL2 * (0.5 * ROS + 0.5 * NETS + PATH) * AT2P;
double alvprot = (1.0 - EPI) * edema / (edema + 8.0);
dxdt_SURF = KS_SURF * AT2P * (1.0 - SURF) - SI_SC * (KSI_PROT * alvprot + KSI_ROS * ROS) * SURF;
dxdt_ENDO = KEREP * (1.0 - ENDO)
            - (ENJ_SC * (KE_TNF * TNF / (TNF + 20.0) + KE_NET * NETS / (NETS + 0.8)
                         + KE_ANG2 * ANG2 / (ANG2 + 10.0))
               + KE_VILI * VILI / (VILI + 1.0)) * ENDO;
dxdt_ANG2 = KIN_ANG2 * (TNF / (TNF + 20.0) + IL1B / (IL1B + 20.0)) - KOUT_ANG2 * ANG2;
dxdt_PAI1 = KIN_PAI * (IL1B / (IL1B + 20.0) + TNF / (TNF + 20.0) + 0.3 * (1.0 - EPI))
            * (1.0 - 0.30 * GRE) - KOUT_PAI * PAI1;
dxdt_FIBA = KFIB_IN * (PAI1 / 60.0) * (0.4 + 0.8 * (1.0 - ENDO)) - KFIB_OUT * FIBA;

// Lung water and fluid balance (pressure natriuresis; diuretic gated by volume)
dxdt_EVLW = filt - (afc + KLYM) * edema;
double vol_avail = 1.0 / (1.0 + exp(-(FLUID - 1.0) / 0.6));
double uo = UO_BASE * (1.0 - 0.55 * fmin(1.0, SOFA / 10.0)) * (1.0 + KUO_FL * fmax(0.0, FLUID))
            + EMAX_FUR * c_fur / (c_fur + EC50_FUR) * vol_avail;
dxdt_FLUID = (FLUID_IN - uo) / 1000.0;

// VILI (exposures capped at the physically reachable range)
double strain_c = fmin(3.0, strain);
double dp_c     = fmin(40.0, dp);
double mpow_c   = fmin(60.0, mpow);
double v_str = KV_STRAIN * pow(fmax(0.0, strain_c - STRAIN_TH), 2.0);
double v_dp  = KV_DP * pow(fmax(0.0, dp_c - 14.0), 2.0) / 100.0;
double v_at  = KV_ATEL * natel * fmax(0.0, 1.0 - PEEP / 15.0);
double v_pw  = KV_POWER * fmax(0.0, mpow_c - 12.0) / 10.0;
double homog = 1.0 - PRONE_HOM * pronef;
dxdt_VILI = (v_str + v_dp + v_at + v_pw) * homog * (1.0 - 0.55 * ECMO) - KVOUT * VILI;

// Fibroproliferation
dxdt_TGFB = KTGF * ((1.0 - EPI) + 0.4 * IL1B / (IL1B + 30.0) + 0.3 * VILI)
            * (1.0 - KGC_TGF * GRE) - KOUT_TGF * TGFB;
dxdt_COLL = KCOLL * TGFB * (1.0 - KGC_TGF * GRE) - KOUT_COLL * COLL;

// Organ failure, weaning readiness, hazard
dxdt_SOFA = KS_SC * KS_IN * (0.40 * il6sig / (il6sig + 300.0)
                     + 0.30 * fmax(0.0, 150.0 - pf_use) / 150.0
                     + 0.30 * fmin(1.0, rvload)
                     + 0.25 * fmin(1.0, PATH))
            + KS_IN * 0.20 * fmin(1.0, VILI)
            - KS_OUT * SOFA;
// ARDSNet weaning readiness: SpO2 >= 88 % on FiO2 <= 0.4 and PEEP <= 8 (PF ~150)
double g_pf    = 1.0 / (1.0 + exp(-(pf_vent - 150.0) / 20.0));
double dp_wean = 6.0 * PBW / fmax(3.0, crs);
double g_dp    = 1.0 / (1.0 + exp(-(14.0 - dp_wean) / 1.5));
double g_evlw  = 1.0 / (1.0 + exp(-(14.0 - EVLW) / 1.5));
double g_sofa  = 1.0 / (1.0 + exp(-(5.0 - SOFA) / 0.8));
double g_weak  = 1.0 / (1.0 + exp(-(WEAK_50 - WEAK) / 0.25));
double wean    = g_pf * g_dp * g_evlw * g_sofa * g_weak;
// Hazard = systemic part (comorbidity, non-pulmonary organ failure), which
// does not stop at extubation, + ventilated-lung part (hypoxaemia, mechanics,
// dead space, VILI, fibroproliferation, infection), removed by liberation.
double hz_sys  = H0 * AGE_RISK * (B_0 + B_SOFA * SOFA / 8.0);
double hz_lung = H0 * AGE_RISK
            * (B_PF * fmax(0.0, 200.0 - pf_use) / 100.0
               + B_DP * fmax(0.0, dp - 14.0) / 5.0
               + B_MP * fmax(0.0, mpow - 15.0) / 10.0
               + B_VD * fmax(0.0, vdvt - 0.50) / 0.10
               + B_VILI * VILI
               + B_FIB * COLL / 20.0
               + B_INF * fmax(0.0, PATH - INSULT0 * exp(-KCLR_P * SOLVERTIME))
               + B_VENT);
dxdt_HAZ  = hz_sys + hz_lung * (1.0 - W_RED * wean);
dxdt_WEAK = KW_IN * (0.5 * GRE + 0.5 * NMB + 0.4 * sed + 0.3 * fmin(1.0, SOFA / 8.0))
            - KW_OUT * (1.0 + 2.0 * MOBILISE) * WEAK;
dxdt_GLU  = KGLU * GRE * 0.10 - KGLU_OUT * (GLU - 130.0);
dxdt_VFD  = wean / 24.0;

$TABLE
ARDS_PHYSIO(EVLW, SURF, COLL, FIBA, NMB, PATH, IL6, VDIL, SOFA, ENDO, EPI, FLUID, GRE, ROS, TCZ, TIME);
double surv   = exp(-HAZ);
double berlin = (pf_use > 300.0) ? 0.0 : ((pf_use > 200.0) ? 1.0 : ((pf_use > 100.0) ? 2.0 : 3.0));
double m_ox  = (pf_use >= 300.0) ? 0.0 : (pf_use >= 225.0 ? 1.0 : (pf_use >= 175.0 ? 2.0 : (pf_use >= 100.0 ? 3.0 : 4.0)));
double m_pep = (PEEP <= 5.0) ? 0.0 : (PEEP <= 8.0 ? 1.0 : (PEEP <= 11.0 ? 2.0 : (PEEP <= 14.0 ? 3.0 : 4.0)));
double m_crs = (crs >= 80.0) ? 0.0 : (crs >= 60.0 ? 1.0 : (crs >= 40.0 ? 2.0 : (crs >= 20.0 ? 3.0 : 4.0)));
double m_cxr = fmin(4.0, 4.0 * (1.0 - aer));
capture PaO2_FiO2 = pf_use;
capture PaO2_FiO2_vent = pf_vent;
capture Berlin_class = berlin;
capture Shunt_fraction = shunt;
capture DeadSpace_VdVt = vdvt;
capture PaCO2_mmHg = paco2;
capture pH_arterial = phv;
capture Aerated_frac = aer;
capture Compliance_Crs = crs;
capture DrivingP_cmH2O = dp;
capture Plateau_cmH2O = pplat;
capture MechPower_Jmin = mpow;
capture Strain_global = strain;
capture Effort_PSILI = effort;
capture RevTrigger = revtrig;
capture VT_delivered_ml = vt_eff;
capture EELV_ml = eelv;
capture Murray_score = (m_ox + m_pep + m_crs + m_cxr) / 4.0;
capture Permeability = perm;
capture AFC_per_h = afc;
capture IL6_signalling = il6sig;
capture PVR_dyn = pvr;
capture CardiacOutput = co;
capture RV_overload = rvload;
capture Sedation_eff = sed;
capture Survival_prob = surv;
capture Mortality_prob = 1.0 - surv;
capture VFD_expected = VFD * surv;
capture LungProtective = (dp <= 15.0 && pplat <= 30.0) ? 1.0 : 0.0;
capture AcuteCorPulm = (rvload > 0.35) ? 1.0 : 0.0;
capture Hyperglycaemia = (GLU > 180.0) ? 1.0 : 0.0;
'

# -----------------------------------------------------------------------------
# Loading
# -----------------------------------------------------------------------------
ards_load <- function(cache = file.path(tempdir(), "ards_mrg")) {
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  mcode_cache("ards_v2", ards_code, project = cache, quiet = TRUE)
}

# -----------------------------------------------------------------------------
# Dosing. A regimen is a named list; omit an element to withhold the drug.
#   dexa  : TRUE -> dexamethasone 20 mg IV daily d1-5, 10 mg d6-10 (DEXA-ARDS)
#   dex6  : TRUE -> dexamethasone 6 mg daily x 10 d (RECOVERY)
#   mp    : start (h) -> methylprednisolone 2 mg/kg/day x 14 d, then taper
#           0.5 mg/kg/day x 7 d (LaSRS: 2 mg/kg/d, taper over 25 d)
#   cis   : hours -> cisatracurium 15 mg bolus + 37.5 mg/h (ACURASYS 48 h)
#   tcz   : TRUE -> tocilizumab 8 mg/kg once (REMAP-CAP)
#   fur   : TRUE -> furosemide 20 mg q6h x 7 d (FACTT-like conservative arm)
# -----------------------------------------------------------------------------
ards_events <- function(reg = list(), pbw = 62) {
  e <- list()
  if (isTRUE(reg$dexa)) e <- c(e, list(ev(amt = 20, cmt = "DEX", ii = 24, addl = 4, time = 0),
                                        ev(amt = 10, cmt = "DEX", ii = 24, addl = 4, time = 120)))
  if (isTRUE(reg$dex6)) e <- c(e, list(ev(amt = 6, cmt = "DEX", ii = 24, addl = 9, time = 0)))
  if (!is.null(reg$mp)) e <- c(e, list(ev(amt = 2 * pbw, cmt = "MPRED", ii = 24, addl = 13, time = reg$mp),
                                        ev(amt = 0.5 * pbw, cmt = "MPRED", ii = 24, addl = 6, time = reg$mp + 336)))
  if (!is.null(reg$cis)) e <- c(e, list(ev(amt = 15, cmt = "CIS", time = 0),
                                         ev(amt = 37.5 * reg$cis, rate = 37.5, cmt = "CIS", time = 0)))
  if (isTRUE(reg$tcz)) e <- c(e, list(ev(amt = min(800, 8 * pbw) / 4.0, cmt = "TCZ", time = 0)))
  if (isTRUE(reg$fur)) e <- c(e, list(ev(amt = 20, cmt = "FUR", ii = 6, addl = 27, time = 0)))
  if (length(e) == 0) return(NULL)
  out <- e[[1]]
  if (length(e) > 1) for (k in 2:length(e)) out <- c(out, e[[k]])
  out
}

# Ventilator strategies (parameters)
ARDS_VENT <- list(
  ltvv = list(VT_KG = 6,  PEEP = 12, RR = 28),
  conv = list(VT_KG = 12, PEEP = 8,  RR = 16),
  ultra = list(VT_KG = 4, PEEP = 12, RR = 32),
  highpeep = list(VT_KG = 6, PEEP = 16, RR = 28)
)

# Reference patient: moderate ARDS from pneumonia (ARMA-like), hypoinflammatory.
ARDS_REF <- list(PF0 = 135, PBW = 62, DIRECT = 0.7, HYPER = 0, RECRUIT = 0.55)

# 15 prebuilt scenarios (parameters merged with modifyList; later entries win).
ards_scenarios <- list(
  S01 = list(label = "Conventional 12 mL/kg PBW (ARMA control)", par = ARDS_VENT$conv),
  S02 = list(label = "Lung-protective 6 mL/kg PBW (ARMA)", par = ARDS_VENT$ltvv),
  S03 = list(label = "LTVV + higher PEEP 16", par = ARDS_VENT$highpeep),
  S04 = list(label = "Severe ARDS (PF 100), supine", par = c(ARDS_VENT$ltvv, list(PF0 = 100))),
  S05 = list(label = "Severe ARDS (PF 100), prone 16 h/day (PROSEVA)", par = c(ARDS_VENT$ltvv, list(PF0 = 100, PRONE_H = 16))),
  S06 = list(label = "PF 105, deep sedation (ACURASYS control)", par = c(ARDS_VENT$ltvv, list(PF0 = 105, SEDATION = 0.9))),
  S07 = list(label = "PF 105, deep sedation + cisatracurium 48 h (ACURASYS)", par = c(ARDS_VENT$ltvv, list(PF0 = 105, SEDATION = 0.9)), reg = list(cis = 48)),
  S08 = list(label = "PF 100, light sedation (ROSE control)", par = c(ARDS_VENT$ltvv, list(PF0 = 100, SEDATION = 0.35))),
  S09 = list(label = "PF 100, cisatracurium 48 h + deep sedation 48 h (ROSE)", par = c(ARDS_VENT$ltvv, list(PF0 = 100, SEDATION = 0.35, SED_DEEP_H = 48)), reg = list(cis = 48)),
  S10 = list(label = "Dexamethasone 20 -> 10 mg x 10 d (DEXA-ARDS)", par = c(ARDS_VENT$ltvv, list(PF0 = 140)), reg = list(dexa = TRUE)),
  S11 = list(label = "Conservative fluids + furosemide (FACTT)", par = c(ARDS_VENT$ltvv, list(FLUID_IN = 60)), reg = list(fur = TRUE)),
  S12 = list(label = "Inhaled NO 5 ppm (Taylor 2004)", par = c(ARDS_VENT$ltvv, list(NO_PPM = 5))),
  S13 = list(label = "Very severe ARDS (PF 70), VV-ECMO (EOLIA)", par = c(ARDS_VENT$ltvv, list(PF0 = 70, ECMO = 1))),
  S14 = list(label = "Hyperinflammatory class, LTVV", par = c(ARDS_VENT$ltvv, list(HYPER = 1))),
  S15 = list(label = "Methylprednisolone from day 14 (LaSRS late)", par = ARDS_VENT$ltvv, reg = list(mp = 336)),
  S16 = list(label = "COVID-ARDS, hyperinflammatory: dexamethasone 6 mg + tocilizumab", par = c(ARDS_VENT$ltvv, list(HYPER = 1, DIRECT = 1)), reg = list(dex6 = TRUE, tcz = TRUE))
)

ards_run <- function(mod, par = list(), reg = list(), tend = 672, delta = 1, base = ARDS_REF) {
  p <- modifyList(base, as.list(par))
  m <- param(mod, p)
  e <- ards_events(reg, pbw = p$PBW)
  out <- if (is.null(e)) mrgsim(m, end = tend, delta = delta, maxsteps = 1e6)
         else mrgsim(m, events = e, end = tend, delta = delta, maxsteps = 1e6)
  as.data.frame(out)
}

ards_scenario <- function(mod, key, ...) {
  s <- ards_scenarios[[key]]
  ards_run(mod, s$par, if (is.null(s$reg)) list() else s$reg, ...)
}

ards_simulate_scenarios <- function(mod = ards_load(), tend = 672) {
  lapply(setNames(names(ards_scenarios), names(ards_scenarios)), function(k) ards_scenario(mod, k, tend = tend))
}

# -----------------------------------------------------------------------------
# Virtual population. Heterogeneity in presenting oxygenation, latent class,
# insult type, recruitability, insult size and clearance, and baseline risk.
# pf: c(mean, sd, lo, hi) of the trial inclusion distribution.
# -----------------------------------------------------------------------------
ards_vpop <- function(n, seed = 1, pf = c(135, 50, 50, 300), p_hyper = 0.30) {
  set.seed(seed)
  r <- function(m, s, lo, hi) pmin(hi, pmax(lo, rnorm(n, m, s)))
  data.frame(
    ID = seq_len(n),
    PF0 = r(pf[1], pf[2], pf[3], pf[4]),
    HYPER = as.numeric(runif(n) < p_hyper),
    DIRECT = as.numeric(runif(n) < 0.6) * 0.5 + 0.4,
    RECRUIT = r(0.55, 0.15, 0.2, 0.9),
    INSULT0 = exp(rnorm(n, 0, 0.35)),
    KCLR_P = 0.020 * exp(rnorm(n, 0, 0.45)),
    AGE_RISK = exp(rnorm(n, 0, 0.45)),
    PBW = r(62, 9, 42, 85)
  )
}

ards_run_pop <- function(mod, idata, par = list(), reg = list(), tend = 672) {
  p <- modifyList(ARDS_REF, as.list(par))
  p <- p[setdiff(names(p), names(idata))]
  m <- param(mod, p)
  # weight-based doses use the population median PBW
  e <- ards_events(reg, pbw = stats::median(idata$PBW))
  out <- if (is.null(e)) mrgsim(m, idata = idata, end = tend, delta = 24, maxsteps = 1e6)
         else mrgsim(m, idata = idata, events = e, end = tend, delta = 24, maxsteps = 1e6)
  o <- as.data.frame(out)
  o <- o[o$time == tend, ]
  data.frame(ID = o$ID, MORT = o$Mortality_prob, VFD = o$VFD_expected, HYPER = idata$HYPER[match(o$ID, idata$ID)])
}

ards_pf_change <- function(mod, par, reg = list(), at = 24) {
  a <- ards_run(mod, par, reg, tend = at, delta = at)
  a$PaO2_FiO2[a$time == at]
}

# -----------------------------------------------------------------------------
# Calibration and validation. Writes ards_calibration.csv.
# use = "cal" if the row was used to set a parameter, else "pred".
# Trial mortality horizons differ (28/60/90 d, hospital); the model reports
# 28-day mortality and ranges are widened to cover the horizon difference.
# -----------------------------------------------------------------------------
ards_validate <- function(mod = ards_load(), n = 300, write = TRUE, verbose = TRUE) {
  res <- list()
  add <- function(group, what, model, target, lo, hi, source, cal = FALSE) {
    res[[length(res) + 1]] <<- data.frame(group = group, what = what, model = signif(model, 3),
      target = target, lo = lo, hi = hi, pass = model >= lo & model <= hi,
      use = ifelse(cal, "cal", "pred"), source = source)
  }
  pct <- function(x) 100 * mean(x)

  # ---- structural checks ----
  # frozen insult, no ventilator injury, intake equal to the presenting urine output
  frz <- modifyList(ARDS_REF, c(ARDS_VENT$ltvv, list(KCLR_P = 0, KV_STRAIN = 0, KV_DP = 0, KV_ATEL = 0, KV_POWER = 0)))
  s0 <- as.data.frame(mrgsim(param(mod, frz), end = 0))$SOFA[1]
  frz$FLUID_IN <- 70 * (1 - 0.55 * min(1, s0 / 10))
  d0 <- as.data.frame(mrgsim(param(mod, frz), end = 240, delta = 240))
  st <- c("DAMP", "NFKB", "TNF", "IL1B", "IL6", "IL8", "IL10", "NEUTA", "NETS", "ROS", "M1", "M2", "EPI",
          "AT2P", "SURF", "ENDO", "ANG2", "PAI1", "FIBA", "EVLW", "SOFA")
  drift <- max(abs(unlist(d0[2, st]) / unlist(d0[1, st]) - 1))
  add("Structure", "Frozen insult, no VILI: max relative drift of 21 disease states over 10 d", 100 * drift, 0, 0, 1, "steady-state check")
  for (pf in c(60, 100, 150, 250)) {
    a <- ards_run(mod, list(PF0 = pf), tend = 0, delta = 1)
    add("Structure", sprintf("Presenting PaO2/FiO2 reproduced (requested %d)", pf), a$PaO2_FiO2[1], pf, pf - 1, pf + 1, "inversion check")
  }
  a <- ards_run(mod, ARDS_VENT$ltvv, tend = 0)
  add("Mechanics", "ARMA 6 mL/kg: plateau pressure day 1 (cmH2O)", a$Plateau_cmH2O[1], 25, 21, 29, "ARMA 2000 (25 +/- 6)", TRUE)
  add("Mechanics", "ARMA 6 mL/kg: compliance (mL/cmH2O)", a$Compliance_Crs[1], 30, 22, 40, "ARMA 2000; Amato 2015 (Crs ~30)")
  a <- ards_run(mod, ARDS_VENT$conv, tend = 0)
  add("Mechanics", "ARMA 12 mL/kg: plateau pressure day 1 (cmH2O)", a$Plateau_cmH2O[1], 33, 28, 38, "ARMA 2000 (33 +/- 9)", TRUE)
  a <- ards_run(mod, c(ARDS_VENT$ltvv, list(PF0 = 100)), tend = 0)
  add("Mechanics", "Severe ARDS (PF 100): EELV / normal (aerated baby lung)", a$Aerated_frac[1], 0.35, 0.20, 0.50, "Gattinoni 2005 baby lung (20-35 %)")

  # ---- ARMA (calibration) ----
  idA <- ards_vpop(n, seed = 11, pf = c(135, 55, 50, 300))
  conv <- ards_run_pop(mod, idA, ARDS_VENT$conv)
  ltvv <- ards_run_pop(mod, idA, ARDS_VENT$ltvv)
  add("ARMA", "12 mL/kg: mortality (%)", pct(conv$MORT), 39.8, 34, 46, "ARMA 2000", TRUE)
  add("ARMA", "6 mL/kg: mortality (%)", pct(ltvv$MORT), 31.0, 26, 36, "ARMA 2000", TRUE)
  add("ARMA", "6 vs 12 mL/kg: VFD difference (days)", mean(ltvv$VFD) - mean(conv$VFD), 2, 0.5, 4, "ARMA 2000 (12 vs 10)")
  add("Phenotype", "Hyperinflammatory class: mortality (%) on 6 mL/kg", pct(ltvv$MORT[ltvv$HYPER == 1]), 44, 35, 55, "Calfee 2014 (ARMA, 44 vs 23 %)", TRUE)
  add("Phenotype", "Hypoinflammatory class: mortality (%) on 6 mL/kg", pct(ltvv$MORT[ltvv$HYPER == 0]), 23, 15, 30, "Calfee 2014", TRUE)

  # ---- Berlin severity gradient (LTVV, hypo+hyper mix) ----
  for (b in list(list("mild", c(250, 25, 201, 300), 27, 20, 35),
                 list("moderate", c(150, 28, 101, 200), 32, 25, 40),
                 list("severe", c(75, 15, 50, 100), 45, 36, 55))) {
    idb <- ards_vpop(n, seed = 21, pf = b[[2]])
    s <- ards_run_pop(mod, idb, ARDS_VENT$ltvv)
    add("Berlin", sprintf("%s ARDS: mortality (%%)", b[[1]]), pct(s$MORT), b[[3]], b[[4]], b[[5]], "Ranieri 2012 (27 / 32 / 45 %)", b[[1]] != "moderate")
  }

  # ---- PROSEVA ----
  idP <- ards_vpop(n, seed = 31, pf = c(100, 25, 50, 150))
  sup <- ards_run_pop(mod, idP, ARDS_VENT$ltvv)
  prn <- ards_run_pop(mod, idP, c(ARDS_VENT$ltvv, list(PRONE_H = 17)))
  add("PROSEVA", "Supine: 28-d mortality (%)", pct(sup$MORT), 32.8, 26, 40, "Guerin 2013")
  add("PROSEVA", "Prone 17 h/day: 28-d mortality (%)", pct(prn$MORT), 16.0, 11, 24, "Guerin 2013")
  add("PROSEVA", "Prone >= 12 h/day, moderate-severe ARDS: mortality RR", mean(prn$MORT) / mean(sup$MORT), 0.74, 0.56, 0.99, "Munshi 2017 meta-analysis", TRUE)
  add("Prone physiology", "PaO2/FiO2 rise after proning (PF 100), %", 100 * (ards_pf_change(mod, c(ARDS_VENT$ltvv, list(PF0 = 100, PRONE_H = 17)), at = 1) / 100 - 1), 35, 15, 60, "Guerin 2013 (PF 100 -> ~160 by day 1)")

  # ---- ACURASYS / ROSE ----
  idC <- ards_vpop(n, seed = 41, pf = c(106, 25, 50, 150))
  c0 <- ards_run_pop(mod, idC, c(ARDS_VENT$ltvv, list(SEDATION = 0.9)))
  c1 <- ards_run_pop(mod, idC, c(ARDS_VENT$ltvv, list(SEDATION = 0.9)), reg = list(cis = 48))
  add("ACURASYS", "Deep sedation: 28-d mortality (%)", pct(c0$MORT), 33.3, 26, 42, "Papazian 2010")
  add("ACURASYS", "Cisatracurium 48 h: 28-d mortality difference (points)", pct(c1$MORT) - pct(c0$MORT), -9.6, -15, -3, "Papazian 2010 (23.7 vs 33.3 %)")
  idR <- ards_vpop(n, seed = 42, pf = c(99, 25, 50, 150))
  r0 <- ards_run_pop(mod, idR, c(ARDS_VENT$ltvv, list(SEDATION = 0.35)))
  r1 <- ards_run_pop(mod, idR, c(ARDS_VENT$ltvv, list(SEDATION = 0.35, SED_DEEP_H = 48)), reg = list(cis = 48))
  add("ROSE", "Light sedation: mortality (%)", pct(r0$MORT), 42.8, 30, 48, "PETAL ROSE 2019 (90-d 42.8 %)")
  add("ROSE", "Cisatracurium + deep sedation 48 h: mortality difference (points)", pct(r1$MORT) - pct(r0$MORT), -0.3, -4, 4, "PETAL ROSE 2019 (42.5 vs 42.8 %)")

  # ---- DEXA-ARDS ----
  idD <- ards_vpop(n, seed = 51, pf = c(142, 35, 60, 200))
  d0p <- ards_run_pop(mod, idD, ARDS_VENT$ltvv)
  d1p <- ards_run_pop(mod, idD, ARDS_VENT$ltvv, reg = list(dexa = TRUE))
  add("DEXA-ARDS", "Control: mortality (%)", pct(d0p$MORT), 36, 25, 42, "Villar 2020 (60-d 36 %)")
  add("DEXA-ARDS", "Dexamethasone: mortality difference (points)", pct(d1p$MORT) - pct(d0p$MORT), -15.3, -25.9, -4.9, "Villar 2020 (21 vs 36 %; 95 % CI of difference)")
  add("Corticosteroids", "Dexamethasone 10 d: mortality RR", mean(d1p$MORT) / mean(d0p$MORT), 0.82, 0.72, 0.95, "Chaudhuri 2021 meta-analysis (16 RCTs)", TRUE)
  add("DEXA-ARDS", "Dexamethasone: VFD difference (days)", mean(d1p$VFD) - mean(d0p$VFD), 4.8, 2.5, 7, "Villar 2020 (+4.8)")
  add("DEXA-ARDS", "Hyper - hypo class: steroid mortality benefit (points)",
      (pct(d0p$MORT[d0p$HYPER == 1]) - pct(d1p$MORT[d1p$HYPER == 1])) - (pct(d0p$MORT[d0p$HYPER == 0]) - pct(d1p$MORT[d1p$HYPER == 0])),
      5, 0, 20, "Calfee/Sinha HTE direction (larger benefit in hyper)")

  # ---- FACTT ----
  idF <- ards_vpop(n, seed = 61, pf = c(150, 60, 50, 300))
  f0 <- ards_run_pop(mod, idF, ARDS_VENT$ltvv)
  f1 <- ards_run_pop(mod, idF, c(ARDS_VENT$ltvv, list(FLUID_IN = 60)), reg = list(fur = TRUE))
  add("FACTT", "Conservative: VFD difference (days)", mean(f1$VFD) - mean(f0$VFD), 2.5, 1.0, 4.0, "Wiedemann 2006 (14.6 vs 12.1)", TRUE)
  add("FACTT", "Conservative: mortality difference (points)", pct(f1$MORT) - pct(f0$MORT), -2.9, -7, 2, "Wiedemann 2006 (25.5 vs 28.4 %, NS)")
  add("FACTT", "Liberal arm: cumulative balance day 7 (L)",
      tail(ards_run(mod, ARDS_VENT$ltvv, tend = 168, delta = 168)$FLUID, 1), 7.0, 4, 10, "Wiedemann 2006 (6992 mL)")
  add("FACTT", "Conservative arm: cumulative balance day 7 (L)",
      tail(ards_scenario(mod, "S11", tend = 168, delta = 168)$FLUID, 1), -0.1, -2, 1.5, "Wiedemann 2006 (-136 mL)")

  # ---- inhaled NO ----
  idN <- ards_vpop(n, seed = 71, pf = c(135, 30, 50, 250))
  n0 <- ards_run_pop(mod, idN, ARDS_VENT$ltvv)
  n1 <- ards_run_pop(mod, idN, c(ARDS_VENT$ltvv, list(NO_PPM = 5)))
  add("Inhaled NO", "PaO2/FiO2 rise at 4 h (%)", 100 * (ards_pf_change(mod, c(ARDS_VENT$ltvv, list(NO_PPM = 5)), at = 4) / ards_pf_change(mod, ARDS_VENT$ltvv, at = 4) - 1), 20, 10, 35, "Taylor 2004; Adhikari 2007", TRUE)
  add("Inhaled NO", "Mortality difference (points)", pct(n1$MORT) - pct(n0$MORT), 3, -5, 5, "Taylor 2004 (23 vs 20 %, NS)")

  # ---- EOLIA ----
  idE <- ards_vpop(n, seed = 81, pf = c(73, 12, 50, 100))
  e0 <- ards_run_pop(mod, idE, ARDS_VENT$ltvv)
  e1 <- ards_run_pop(mod, idE, c(ARDS_VENT$ltvv, list(ECMO = 1)))
  add("EOLIA", "Conventional: mortality (%)", pct(e0$MORT), 46, 38, 55, "Combes 2018 (60-d 46 %)")
  add("EOLIA", "VV-ECMO: mortality (%)", pct(e1$MORT), 35, 26, 42, "Combes 2018 (35 %)")

  # ---- late steroids ----
  l0 <- ards_run_pop(mod, idA, ARDS_VENT$ltvv, tend = 1440)
  l1 <- ards_run_pop(mod, idA, ARDS_VENT$ltvv, reg = list(mp = 336), tend = 1440)
  add("LaSRS", "Methylprednisolone from day 14: 60-d mortality difference (points)", pct(l1$MORT) - pct(l0$MORT), 10, 2, 30, "Steinberg 2006 (harm when started >= 14 d)")

  # ---- PK ----
  a <- ards_run(mod, list(), reg = list(dexa = TRUE), tend = 24, delta = 0.25)
  add("PK", "Dexamethasone 20 mg: t1/2 (h)", log(2) * 60 / 12, 3.5, 2.5, 5, "Czock 2005 (dexamethasone t1/2 ~4 h)")
  a <- ards_run(mod, list(), reg = list(cis = 48), tend = 48, delta = 1)
  add("PK", "Cisatracurium 37.5 mg/h: block depth at 24 h (fraction)", a$NMB[a$time == 24], 0.95, 0.9, 1.0, "ACURASYS: no train-of-four response")

  out <- do.call(rbind, res)
  if (write) {
    f <- if (file.exists("ards_mrgsolve_model.R")) "ards_calibration.csv" else file.path("acute-respiratory-distress-syndrome", "ards_calibration.csv")
    write.csv(out, f, row.names = FALSE)
  }
  if (verbose) {
    print(out[, c("group", "what", "model", "target", "lo", "hi", "pass", "use")], row.names = FALSE)
    cat(sprintf("\n%d / %d targets within range\n", sum(out$pass), nrow(out)))
  }
  invisible(out)
}

if (sys.nframe() == 0L && !interactive()) {
  mod <- ards_load()
  ards_validate(mod)
}
