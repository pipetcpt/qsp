# =============================================================================
# Acute Myocardial Infarction (STEMI) — QSP model, version 2.0
# =============================================================================
# File    : ami_mrgsolve_model.R
# Version : 2.0 (validation rewrite, 2026-12-10). v1 (2026-06) did not compile
#           in mrgsolve and, once patched, its remodelling loop diverged under
#           guideline therapy — see ami_validation_report.md.
# Time    : HOURS from symptom onset (= coronary occlusion) throughout.
# Units   : drug amounts mg, volumes L, plasma concentrations mg/L; LV volumes
#           mL, mass g, pressures mmHg; coronary flow as a fraction of normal
#           resting flow; necrosis as a fraction of a layer; infarct size (IS)
#           and microvascular obstruction (MVO) as % of LV mass.
#
# Structure — 91 ODE states
#   Ischaemic bed (40): the area at risk (AAR) is split into 5 transmural
#     layers (1 = subendocardium … 5 = subepicardium). Each layer carries
#     energy charge E, glycogen G, acid H, Ca2+ load C, mPTP open fraction P,
#     ischaemic necrosis NI, reperfusion necrosis NR and succinate SU. The only
#     difference between layers is the collateral-flow multiplier GC and the
#     microvascular susceptibility GM, so the endocardium-to-epicardium
#     wavefront (Reimer & Jennings) is a consequence, not an input.
#   Coronary (8): culprit thrombus THR, plasmin PLN, plasminogen PLG,
#     fibrinogen FIB, PAI-1, dead capillary bed ENDO, microvascular
#     obstruction MVO, oxidant burst ROS.
#   Inflammation & repair (12): DAMP, neutrophils, beta-blocker-stunned
#     neutrophil fraction NST, M1/M2 macrophages, IL-1β, IL-6 (pg/mL),
#     CRP (mg/L), TGF-β, myofibroblasts, collagen, MMP.
#   Mechanics & neurohormones (10): structural chamber volume EDVS,
#     its expansion-accumulated base EDVB, LV mass,
#     infarct thinning, stunning, sympathetic tone, angiotensin II,
#     aldosterone, natriuretic-peptide drive, plasma volume.
#   Biomarkers (4): cTnI and CK-MB, each with a tissue (interstitial) pool
#     whose wash-out into plasma requires perfusion.
#   PK (17): tenecteplase (2 cmt), ticagrelor, metoprolol (IV + oral),
#     ramiprilat, eplerenone, empagliflozin, colchicine, anakinra (each
#     depot + central) and IV cyclosporine.
#
#   Procedures and switch-like drugs are TIME PARAMETERS (T_PCI, T_ASA, T_HEP);
#   every drug with PK is dosed with real mrgsolve event records built by
#   ami_events(). Set a time parameter to 1e6 to withhold the intervention.
#
# Key structural choices (v2)
#   * Thrombus regrowth is autocatalytic (thrombus grows on thrombus) on a
#     plaque whose thrombogenicity passivates over days and is suppressed by a
#     stent. A completely lysed artery therefore stays open under adequate
#     antithrombotic therapy instead of drifting back to occlusion (v1 had 60 %
#     24-h reocclusion with aspirin + heparin + ticagrelor).
#   * MVO forms inside necrotic, reperfused myocardium and cannot exceed the
#     infarct (v1 produced MVO after 15 min of ischaemia with no infarct).
#   * The neurohormonal sensor is stroke volume (arterial filling), not cardiac
#     output, and beta-blockade suppresses renin; v1's beta-blocker monotherapy
#     drove EF to 0.6 %.
#   * End-systolic elastance scales with mass/volume, so pure chamber scaling
#     does not change EF; filling pressure rises with ejection IMPAIRMENT
#     (ESV/EDV), not with absolute ESV. Dilation therefore restores stroke
#     volume and is self-limiting unless neurohormonal drive persists — which
#     is what makes remodelling graded by infarct size rather than an
#     all-or-none runaway.
#
# Calibration (ami_validate() writes ami_calibration.csv; see the report)
#   Wavefront & salvage: Reimer 1977/1979; Francone 2009 (CMR, IS and MVO by
#     time-to-reperfusion quartile). MVO: de Waha 2017. Patency: TIMI 10B
#     (TNK 40 mg TIMI-3 at 90 min 62.8 %, 30 mg 54.3 %); CLARITY-TIMI 28
#     (occluded IRA 21.7 vs 15.0 % with a P2Y12 inhibitor). Cardioprotection:
#     METOCARD-CNIC (IS 25.6 vs 32.0 g), EARLY-BAMI (15.3 vs 14.9 %), CIRCUS,
#     CYCLE (null), COVERT-MI (null). Inflammation: VCU-ART3 (hsCRP AUC 14 d
#     214 → 67 mg·day/L with anakinra). Remodelling: Pfeffer 1988 (ΔEDV 1 y
#     +21 placebo vs +10 mL captopril), Bolognese 2002 (30 % with >20 % EDV
#     growth after primary PCI), CAPRICORN-Echo (ESV −9.2 mL, EF +3.9 %),
#     COVERT-MI (ΔEDV 3 mo ≈ 0 %), EMMY (NT-proBNP −15 %, EF +1.5 %).
#   PK: product labels / Tanswell 2002 (tenecteplase), Teng 2010 (ticagrelor),
#     labels for metoprolol, ramipril, eplerenone, empagliflozin, colchicine,
#     anakinra and cyclosporine.
#   Parameters marked ASSUMED are not measured; they were tuned to the targets
#   above or set to physiologically plausible values.
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

ami_code <- '
$PROB
# Acute myocardial infarction (STEMI) QSP model v2.0
# 91 ODEs, time in hours from occlusion. See ami_mrgsolve_model.R header.

$PARAM @annotated
// ---- ischaemic bed --------------------------------------------------------
AAR      : 0.35   : Area at risk, fraction of LV (proximal LAD ~0.35-0.45; RCA ~0.20)
COLL     : 0.10   : Mean collateral flow, fraction of normal (ASSUMED; Rentrop 0-1 range 0.02-0.15)
W1       : 0.20   : Mass weight, layer 1 (subendocardium)
W2       : 0.20   : Mass weight, layer 2
W3       : 0.20   : Mass weight, layer 3
W4       : 0.20   : Mass weight, layer 4
W5       : 0.20   : Mass weight, layer 5 (subepicardium)
GC1      : 0.05   : Collateral multiplier, layer 1 (ASSUMED transmural gradient)
GC2      : 0.35   : Collateral multiplier, layer 2
GC3      : 0.75   : Collateral multiplier, layer 3
GC4      : 1.35   : Collateral multiplier, layer 4
GC5      : 2.50   : Collateral multiplier, layer 5
GM1      : 1.60   : Microvascular susceptibility, layer 1
GM2      : 1.30   : Microvascular susceptibility, layer 2
GM3      : 1.00   : Microvascular susceptibility, layer 3
GM4      : 0.70   : Microvascular susceptibility, layer 4
GM5      : 0.40   : Microvascular susceptibility, layer 5

// ---- energetics -------------------------------------------------------------
KE       : 30.0   : 1/h fall of energy charge per unit basal deficit (ASSUMED)
KREC     : 0.35   : Recovery of energy charge per unit surplus
EFLOOR   : 0.02   : Soft floor keeping energy charge non-negative
DEM      : 1.00   : Demand at baseline rate-pressure product
DEM_BAS  : 0.20   : Basal (non-contractile) fraction of demand (Gibbs 1978)
F_ANAERO : 0.18   : Maximum anaerobic contribution to supply
HI50     : 0.50   : Product inhibition of glycolysis by H+
KDIAST   : 1.00   : Collateral perfusion is diastolic (exponent on HR0/HR)
KGLY     : 5.00   : 1/h glycogen use per unit anaerobic flux
KGLYREP  : 0.25   : 1/h glycogen repletion with flow
KH       : 8.00   : 1/h H+ generation per unit anaerobic flux
KHW      : 4.00   : 1/h H+ wash-out per unit flow
KSUC     : 2.50   : 1/h succinate accumulation per unit anaerobic flux
KSUCO    : 6.00   : 1/h succinate oxidation per unit flow
KROS     : 4.00   : 1/h ROS per unit succinate oxidised (reverse electron transport)
KROS_N   : 0.04   : 1/h ROS per unit infarct neutrophils (NADPH oxidase)
KROSD    : 3.00   : 1/h oxidant scavenging
KCA      : 1.20   : 1/h Ca2+ gain from energy failure
NCA      : 1.50   : Exponent on energy deficit for Ca2+ gain
KCA_RP   : 2.50   : 1/h reflow Ca2+ surge per unit flow x acid (NHE1/NCX)
KCAO     : 3.00   : 1/h energy-dependent Ca2+ extrusion
KP_ON    : 8.00   : 1/h mPTP opening rate
CA50     : 0.55   : Ca2+ load for half-maximal pore opening
NP_CA    : 3.00   : Hill coefficient, Ca2+
R50      : 0.50   : Oxidant level for half-maximal pore opening
NP_R     : 2.00   : Hill coefficient, oxidant
HP50     : 0.30   : Acid gate: low pH keeps the pore shut
KP_OFF   : 2.00   : 1/h pore resealing (energy-dependent)
KNI      : 0.50   : 1/h ischaemic necrosis rate constant
NNI      : 4.00   : Power on energy deficit
KOSM     : 0.60   : Acid acceleration of contracture/osmotic necrosis
KNR      : 2.50   : 1/h mPTP-mediated necrosis rate constant
PRECOND  : 0.0    : Flag, pre-infarction angina (ischaemic preconditioning)
PRECOND_EFF : 0.35 : Fractional reduction of pore opening if preconditioned

// ---- microvascular obstruction (v2: confined to necrotic reperfused tissue) ---
KEND     : 0.03   : 1/h endothelial death in the ischaemic necrotic core (ASSUMED; tuned to Francone 2009)
KMVO_E   : 2.0    : 1/h conversion of dead capillary bed to MVO at reflow
KMVO_N   : 0.0015 : 1/h MVO from neutrophil plugging per unit (necrosis^2 x reflow x neutrophils)
KMVO_P   : 0.30   : MVO from distal embolisation per unit thrombus removed
KMVO_R   : 0.0045 : 1/h MVO resolution (t1/2 ~6 d; MVO largely gone by 1 month)
KNN      : 0.10   : 1/h neutrophil-mediated border-zone necrosis per unit neutrophils (ASSUMED; METOCARD-CNIC)
KNST     : 2.0    : 1/h onset of neutrophil stunning by beta-1 blockade
KNST_OFF : 0.08   : 1/h loss of stunned neutrophils (lifetime ~12 h)
NEU_BB   : 0.60   : Max suppression of neutrophil plugging/ROS by beta-1 blockade at reflow (Garcia-Prieto 2017; tuned to METOCARD-CNIC)

// ---- culprit thrombus and fibrinolysis ----------------------------------------
KREG     : 0.30   : 1/h autocatalytic thrombus growth (ASSUMED)
SEED     : 0.05   : Thrombus nucleation on the plaque, relative to KREG
KLYS0    : 0.040  : 1/h endogenous lysis (saturating)
KT       : 0.15   : Thrombus burden for half-saturation of endogenous lysis
KLYS_PL  : 4.00   : 1/h maximal plasmin-driven lysis (tuned: TIMI 10B 90-min TIMI-3)
KPL50    : 0.35   : Plasmin for half-maximal lysis
NPL      : 1.50   : Hill coefficient on plasmin
CLOTR    : 1.00   : Individual clot lysability (lognormal in the virtual population)
THRG     : 1.00   : Individual plaque thrombogenicity (lognormal in the virtual population)
TAU_PASS : 72.0   : h, plaque passivation time constant (ASSUMED)
PASS_MIN : 0.30   : Residual thrombogenicity of a passivated plaque
STENT_F  : 0.15   : Thrombogenicity after PCI + stent, relative (ASSUMED)
KPCI     : 60.0   : 1/h mechanical thrombus removal at PCI
PCI_RES  : 0.03   : Residual thrombus after PCI
KPLT_PLN : 1.80   : Plasmin activation of platelets (Fitzgerald 1988)
ASA_EFF  : 0.45   : Aspirin contribution to platelet inhibition
HEP_EFF  : 0.50   : Heparin reduction of thrombus regrowth
HEP_DUR  : 48.0   : h, duration of parenteral anticoagulation
TNK_V1   : 4.2    : L, tenecteplase central volume (Tanswell 2002)
TNK_CL   : 6.3    : L/h, tenecteplase clearance (label 99-119 mL/min)
TNK_Q    : 1.5    : L/h, intercompartmental clearance
TNK_V2   : 6.6    : L, peripheral volume
TNK_REF  : 5.0    : mg/L, concentration scale of plasminogen activation
KPG      : 8.00   : 1/h plasmin generation per unit tenecteplase
KPLD     : 10.0   : 1/h plasmin inhibition (alpha2-antiplasmin)
KI_PAI   : 1.20   : PAI-1 inhibition constant
KPGD     : 1.50   : 1/h plasminogen consumption
KPGS     : 0.06   : 1/h plasminogen resynthesis
KFIBD    : 0.50   : 1/h fibrinogenolysis per unit plasmin
KFIBS    : 0.02   : 1/h fibrinogen resynthesis
KPAID    : 0.35   : 1/h PAI-1 turnover
KPAI_I   : 0.03   : PAI-1 induction per pg/mL IL-6 above baseline

// ---- PK: ticagrelor (Teng 2010; label) ----------------------------------------
TIC_KA   : 1.20   : 1/h absorption
TIC_F    : 0.36   : Bioavailability
TIC_V    : 88.0   : L
TIC_CL   : 13.5   : L/h (parent; the equipotent metabolite is folded into EC50)
TIC_EC50 : 0.10   : mg/L for P2Y12 inhibition
TIC_EMAX : 0.95   : Maximal P2Y12 inhibition
// ---- PK: metoprolol tartrate (label) ----------------------------------------
MET_KA   : 1.10   : 1/h
MET_F    : 0.50   : Bioavailability
MET_V    : 290.0  : L (4.2 L/kg)
MET_CL   : 60.0   : L/h (t1/2 ~3.4 h)
MET_EC50 : 0.020  : mg/L for beta-1 blockade (ASSUMED)
BB_HR    : 0.28   : Max fractional HR reduction
BB_NE    : 0.55   : Max blockade of sympathetic effect
BB_REN   : 0.35   : Max suppression of renin release by beta-1 blockade
// ---- PK: ramipril -> ramiprilat ---------------------------------------------
RAM_KA   : 1.00   : 1/h
RAM_F    : 0.28   : Fraction appearing as ramiprilat
RAM_V    : 90.0   : L
RAM_CL   : 4.0    : L/h (effective t1/2 ~15 h)
RAM_EC50 : 0.0025 : mg/L ramiprilat for half-maximal ACE inhibition (ASSUMED)
ACEI_EMAX: 0.70   : Maximal ACE inhibition
// ---- PK: eplerenone (label) -------------------------------------------------
EPL_KA   : 1.50   : 1/h
EPL_F    : 0.69   : Bioavailability
EPL_V    : 50.0   : L
EPL_CL   : 9.0    : L/h (t1/2 ~4 h)
EPL_EC50 : 0.25   : mg/L for MR blockade (ASSUMED)
MRA_EMAX : 0.80   : Maximal MR blockade
// ---- PK: empagliflozin (label: Cmax 10 mg ~259 nmol/L, t1/2 12.4 h) ----------
EMP_KA   : 1.20   : 1/h
EMP_V    : 73.8   : L (apparent)
EMP_CL   : 10.6   : L/h (apparent)
EMP_EC50 : 0.03   : mg/L for SGLT2 effect (ASSUMED)
// ---- PK: colchicine (label: t1/2 26-31 h) -----------------------------------
COL_KA   : 1.50   : 1/h
COL_F    : 0.45   : Bioavailability
COL_V    : 500.0  : L
COL_CL   : 12.0   : L/h
COL_EC50 : 0.0015 : mg/L for NLRP3/neutrophil inhibition (ASSUMED)
COLC_EMAX: 0.40   : Maximal inhibition of IL-1b production
// ---- PK: anakinra SC (label: F 95 %, t1/2 4-6 h) ----------------------------
ANK_KA   : 0.25   : 1/h
ANK_F    : 0.95   : Bioavailability
ANK_V    : 55.0   : L (apparent)
ANK_CL   : 8.5    : L/h (label 133-171 mL/min)
ANK_EC50 : 0.05   : mg/L for IL-1 receptor blockade (ASSUMED; tuned to VCU-ART3)
ANK_EMAX : 0.97   : Maximal IL-1 signalling blockade
// ---- PK: cyclosporine IV bolus ----------------------------------------------
CSA_V    : 120.0  : L
CSA_CL   : 25.0   : L/h
CSA_EC50 : 0.8    : mg/L for mPTP inhibition (ASSUMED)
CSA_EMAX : 0.70   : Maximal mPTP inhibition

// ---- inflammation and repair -------------------------------------------------
KD1      : 1.00   : DAMP release per unit necrosis rate
KD2      : 0.35   : 1/h DAMP clearance
KN1      : 0.25   : Neutrophil influx per DAMP x perfusion
KN2      : 0.075  : 1/h neutrophil clearance
KM1      : 0.050  : M1 recruitment
KM1D     : 0.020  : 1/h M1 clearance
KSW      : 0.055  : M1 -> M2 conversion
KM2D     : 0.014  : 1/h M2 clearance
KSW50    : 1.20   : Neutrophil-clearance switch constant
KI1      : 0.10   : IL-1b production
KI1D     : 0.09   : 1/h IL-1b clearance
IL6B     : 2.0    : pg/mL baseline IL-6
KI6      : 150.0  : pg/mL/h IL-6 production per unit drive (tuned to CRP AUC)
KI6D     : 0.25   : 1/h IL-6 clearance
CRPB     : 2.0    : mg/L baseline CRP
NCRP     : 1.0    : Exponent of hepatic CRP synthesis on IL-6
KC2      : 0.0365 : 1/h CRP clearance (t1/2 19 h)
KT1      : 0.045  : TGF-b production per M2
KT2      : 0.020  : 1/h TGF-b clearance
KMY      : 0.030  : Myofibroblast activation
KMYD     : 0.012  : 1/h myofibroblast loss
KCO      : 0.090  : Collagen deposition per myofibroblast
KCOD     : 0.012  : Collagen degradation per MMP
COLMAX   : 8.00   : Saturating collagen per unit injury
KMM      : 0.050  : MMP activation
KMMD     : 0.055  : 1/h MMP inactivation
KSC      : 1.10   : Collagen for half-maximal scar strength (per unit injury)
SCARSET  : 0.60   : Scar strength at which expansion stops (reached at ~2-3 weeks)

// ---- LV mechanics -------------------------------------------------------------
EDV0     : 120.0  : mL baseline end-diastolic volume
ESV0     : 50.0   : mL baseline end-systolic volume (EF 58 %)
MASS0    : 150.0  : g baseline LV mass
V0E      : 10.0   : mL ESPVR volume intercept
PED0     : 10.0   : mmHg baseline filling pressure
NPED     : 3.0    : Diastolic PV exponent (EDV ~ Ped^(1/NPED))
KPES     : 1.40   : Filling-pressure rise per unit ejection impairment
GPV      : 2.5    : Filling-pressure gain on plasma volume
KSTIF    : 0.30   : Scar stiffening of the diastolic PV relation
KBZ      : 1.40   : Border-zone tethering: functional loss per unit lost contraction (ASSUMED)
KBZ_AC   : 0.40   : Extra border-zone dysfunction while the scar is immature (oedema, inflammation)
KINO     : 0.25   : Inotropic support per unit sympathetic tone above normal
SBP0     : 125.0  : mmHg baseline systolic pressure
HR0      : 70.0   : 1/min baseline heart rate
KREM     : 4.0e-4 : 1/h structural remodelling rate (t1/2 ~10 weeks; Pfeffer 1988 progressive dilation)
KREM_DN  : 0.30   : Relative rate of reverse remodelling / regression
GDIL     : 0.60   :
OSAT     : 0.50   : Saturation of the dilation stimulus (bounds the loop gain)
REMS     : 1.00   : Individual remodelling susceptibility (lognormal in the virtual population) Dilation target gain per unit diastolic overstress (tuned: Pfeffer 1988)
GREV     : 0.10   : Reverse-remodelling target gain below the stress set point
KDIL_A   : 0.40   : Angiotensin II amplification of dilation
KDIL_L   : 0.25   : Aldosterone amplification of dilation
KDIL_N   : 1.00   : Sympathetic amplification of dilation
AMPMIN   : 0.60   : Floor of the neurohormonal amplification (non-neurohormonal stretch)
KEXP_MVO : 0.0    : Hypothesis switch: amplification of expansion per unit MVO (fraction of AAR); 0 = off
KEXP     : 2.0e-3 : 1/h infarct expansion while the scar is immature (Hutchins 1978)
KHYP     : 1.5e-3 : 1/h hypertrophy rate (t1/2 ~3 weeks)
GHYP     : 0.35   : Mass target gain per unit overstress (surviving myocardium only)
MASSMAX  : 240.0  : g ceiling on LV mass
KTH      : 3.0e-3 : 1/h infarct thinning
THINMAX  : 0.50   : Maximal infarct thinning
KTHR     : 4.0e-4 : 1/h thickness recovery with scar
KST_ON   : 0.55   : Stunning induction by oxidant and Ca2+
KST_OFF  : 0.010  : 1/h stunning recovery (t1/2 ~3 d; Braunwald & Kloner 1982)
EDVMAX   : 400.0  : mL numerical ceiling on structural volume (not biology)

// ---- neurohormones ----------------------------------------------------------
KNE      : 0.15   : 1/h sympathetic relaxation
GNE      : 1.5    : Sympathetic gain on stroke-volume deficit
GNE_IS   : 2.0    : Sympathetic gain on infarct size (fraction of LV)
KANG     : 0.30   : 1/h angiotensin relaxation
GANG     : 2.0    : Angiotensin gain on stroke-volume deficit
GANG_IS  : 2.5    : Angiotensin gain on infarct size
GANG_NE  : 0.40   : Angiotensin gain on sympathetic tone
KALD     : 0.20   : 1/h aldosterone relaxation
GALD     : 1.0    : Aldosterone gain on angiotensin II
KBNP     : 0.06   : 1/h NT-proBNP relaxation (t1/2 ~12 h)
NBNP     : 4.0    : Exponent of wall-stress drive
GBNP_IS  : 35.0   : NT-proBNP drive from unhealed infarct (fraction of LV)
NTP0     : 60.0   : pg/mL baseline NT-proBNP
KVOL     : 0.02   : 1/h plasma-volume relaxation
GVOL_A   : 0.02   : Plasma-volume gain on aldosterone effect
GVOL_NE  : 0.03   : Plasma-volume gain on sympathetic tone (renal Na retention)
GVOL_N   : 0.02   : Natriuretic effect on plasma volume
GVOL_S   : 0.04   : SGLT2 inhibitor effect on plasma volume
SGLT_REM : 0.15   : SGLT2 inhibitor attenuation of maladaptive dilation (ASSUMED; EMMY)
ACE_BP   : 0.05   : Max SBP fall with ACE inhibition
BB_BP    : 0.06   : Max SBP fall with beta-blockade

// ---- biomarkers -----------------------------------------------------------------
KTN      : 7.0e2  : ng/mL-equivalent cTnI released per unit LV necrosis (tuned: Chia 2008)
KTNT     : 0.25   : 1/h tissue -> plasma transfer at normal perfusion
KTND     : 0.035  : 1/h cTnI plasma clearance
KCK      : 5.0e2  : CK-MB released per unit LV necrosis (ng/mL-equivalent)
KCKD     : 0.058  : 1/h CK-MB clearance (t1/2 ~12 h)
WASH_FLOOR : 0.10 : Marker transfer fraction without antegrade flow (lymph/collaterals)

// ---- procedures (hours from symptom onset; 1e6 = not given) -----------------
T_OCC    : 0.0    : Coronary occlusion
T_PCI    : 1e6    : Primary or rescue PCI
T_ASA    : 1e6    : Aspirin loading
T_HEP    : 1e6    : Start of parenteral anticoagulation

$CMT @annotated
E1  : Energy charge L1
E2  : Energy charge L2
E3  : Energy charge L3
E4  : Energy charge L4
E5  : Energy charge L5
G1  : Glycogen L1
G2  : Glycogen L2
G3  : Glycogen L3
G4  : Glycogen L4
G5  : Glycogen L5
H1  : Acid L1
H2  : Acid L2
H3  : Acid L3
H4  : Acid L4
H5  : Acid L5
C1  : Ca2+ load L1
C2  : Ca2+ load L2
C3  : Ca2+ load L3
C4  : Ca2+ load L4
C5  : Ca2+ load L5
P1  : mPTP open L1
P2  : mPTP open L2
P3  : mPTP open L3
P4  : mPTP open L4
P5  : mPTP open L5
NI1 : Ischaemic necrosis L1
NI2 : Ischaemic necrosis L2
NI3 : Ischaemic necrosis L3
NI4 : Ischaemic necrosis L4
NI5 : Ischaemic necrosis L5
NR1 : Reperfusion necrosis L1
NR2 : Reperfusion necrosis L2
NR3 : Reperfusion necrosis L3
NR4 : Reperfusion necrosis L4
NR5 : Reperfusion necrosis L5
SU1 : Succinate L1
SU2 : Succinate L2
SU3 : Succinate L3
SU4 : Succinate L4
SU5 : Succinate L5
ROS : Oxidant burst
MVO : Microvascular obstruction, fraction of AAR
ENDO : Dead capillary bed not yet reperfused, fraction of AAR
THR : Culprit thrombus burden 0-1
PLN : Plasmin activity
PLG : Plasminogen, fraction of normal
FIB : Fibrinogen, fraction of normal
PAI : PAI-1, fraction of normal
DAMP : Danger signals
NEU : Infarct neutrophils
NST : Fraction of neutrophils stunned by beta-1 blockade
M1  : M1 macrophages
M2  : M2 macrophages
IL1 : IL-1b (relative)
IL6 : IL-6 (pg/mL)
CRP : CRP (mg/L)
TGF : TGF-b
MYOF : Myofibroblasts 0-1
COL : Collagen
MMP : MMP-2/9 activity
EDVS : Structural chamber volume (mL)
EDVB : Expansion-accumulated base volume (mL)
MASS : LV mass (g)
THIN : Infarct thinning 0-1
STUN : Stunning 0-1
NE  : Sympathetic tone, 1 = normal
ANG : Angiotensin II, 1 = normal
ALD : Aldosterone, 1 = normal
BNP : NT-proBNP, multiples of baseline
VOL : Plasma volume, 1 = normal
TNIt : cTnI in infarct interstitium
TNI : Plasma cTnI (ng/mL)
CKt : CK-MB in infarct interstitium
CKMB : Plasma CK-MB (ng/mL)
TNK1 : Tenecteplase central (mg)
TNK2 : Tenecteplase peripheral (mg)
TICd : Ticagrelor depot (mg)
TICc : Ticagrelor central (mg)
METd : Metoprolol depot (mg)
METc : Metoprolol central (mg)
RAMd : Ramipril depot (mg)
RAMc : Ramiprilat central (mg)
EPLd : Eplerenone depot (mg)
EPLc : Eplerenone central (mg)
EMPd : Empagliflozin depot (mg)
EMPc : Empagliflozin central (mg)
COLd : Colchicine depot (mg)
COLc : Colchicine central (mg)
ANKd : Anakinra SC depot (mg)
ANKc : Anakinra central (mg)
CSA : Cyclosporine central (mg)

$MAIN
E1_0 = 1; E2_0 = 1; E3_0 = 1; E4_0 = 1; E5_0 = 1;
G1_0 = 1; G2_0 = 1; G3_0 = 1; G4_0 = 1; G5_0 = 1;
PLG_0 = 1; FIB_0 = 1; PAI_0 = 1;
IL6_0 = IL6B; CRP_0 = CRPB;
NE_0 = 1; ANG_0 = 1; ALD_0 = 1; BNP_0 = 1; VOL_0 = 1;
EDVS_0 = EDV0; EDVB_0 = EDV0; MASS_0 = MASS0;
// The culprit lesion is already thrombosed at t = 0 (plaque rupture is the
// initial condition). With T_OCC = 1e6 the thrombus is non-occlusive.
THR_0 = 1;

F_TICd = TIC_F;
F_METd = MET_F;
F_RAMd = RAM_F;
F_EPLd = EPL_F;
F_COLd = COL_F;
F_ANKd = ANK_F;

$GLOBAL
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#define RELU(x)      ((x) > 0.0 ? (x) : 0.0)
#define CLIP01(x)    ((x) < 0.0 ? 0.0 : ((x) > 1.0 ? 1.0 : (x)))
#define HILLF(x,k,n) ((x) <= 0.0 ? 0.0 : pow((x),(n)) / (pow((k),(n)) + pow((x),(n))))
#define SSTEP(t,t0,w) (0.5 * (1.0 + tanh(((t) - (t0)) / (w))))
double is_lv = 0, ni_lv = 0, nr_lv = 0, inj = 0, contractile = 1, cntr_eff = 1;
double EDVv = 0, ESVv = 0, SVv = 0, COv = 0, HRv = 0, SBPv = 0, Pedv = 0;
double wsn = 1, wsn_es = 1, wsn_inf = 1, pat = 1, qavg = 1, col_n = 0;
double bb = 0, acei = 0, mra = 0, sglt = 0, colc = 0, ank = 0, csa = 0, plt_inh = 0, ipa = 0;
double cTIC = 0, cMET = 0, cRAM = 0, cEPL = 0, cEMP = 0, cCOL = 0, cANK = 0, cCSA = 0, cTNK = 0;
double NIv[5], NRv[5];
double SV0 = 70, CO0 = 4.9, EES0 = 1, PES0 = 1, EJ0 = 1;

$ODE
// ===========================================================================
// A. Pharmacokinetics (all mg; concentrations mg/L)
// ===========================================================================
cTNK = RELU(TNK1) / TNK_V1;
double cTNK2 = RELU(TNK2) / TNK_V2;
dxdt_TNK1 = -TNK_CL * cTNK - TNK_Q * (cTNK - cTNK2);
dxdt_TNK2 =  TNK_Q * (cTNK - cTNK2);
dxdt_TICd = -TIC_KA * TICd;
dxdt_TICc =  TIC_KA * TICd - TIC_CL * TICc / TIC_V;
dxdt_METd = -MET_KA * METd;
dxdt_METc =  MET_KA * METd - MET_CL * METc / MET_V;
dxdt_RAMd = -RAM_KA * RAMd;
dxdt_RAMc =  RAM_KA * RAMd - RAM_CL * RAMc / RAM_V;
dxdt_EPLd = -EPL_KA * EPLd;
dxdt_EPLc =  EPL_KA * EPLd - EPL_CL * EPLc / EPL_V;
dxdt_EMPd = -EMP_KA * EMPd;
dxdt_EMPc =  EMP_KA * EMPd - EMP_CL * EMPc / EMP_V;
dxdt_COLd = -COL_KA * COLd;
dxdt_COLc =  COL_KA * COLd - COL_CL * COLc / COL_V;
dxdt_ANKd = -ANK_KA * ANKd;
dxdt_ANKc =  ANK_KA * ANKd - ANK_CL * ANKc / ANK_V;
dxdt_CSA  = -CSA_CL * CSA / CSA_V;

cTIC = RELU(TICc) / TIC_V; cMET = RELU(METc) / MET_V; cRAM = RELU(RAMc) / RAM_V;
cEPL = RELU(EPLc) / EPL_V; cEMP = RELU(EMPc) / EMP_V; cCOL = RELU(COLc) / COL_V;
cANK = RELU(ANKc) / ANK_V; cCSA = RELU(CSA) / CSA_V;

ipa  = TIC_EMAX * cTIC / (TIC_EC50 + cTIC);
double asa = ASA_EFF * SSTEP(SOLVERTIME, T_ASA, 0.1);
double hep = HEP_EFF * SSTEP(SOLVERTIME, T_HEP, 0.1) * (1.0 - SSTEP(SOLVERTIME, T_HEP + HEP_DUR, 0.5));
plt_inh = 1.0 - (1.0 - asa) * (1.0 - 0.85 * ipa);
bb   = cMET / (MET_EC50 + cMET);
acei = ACEI_EMAX * cRAM / (RAM_EC50 + cRAM);
mra  = MRA_EMAX * cEPL / (EPL_EC50 + cEPL);
sglt = cEMP / (EMP_EC50 + cEMP);
colc = COLC_EMAX * cCOL / (COL_EC50 + cCOL);
ank  = ANK_EMAX * cANK / (ANK_EC50 + cANK);
csa  = CSA_EMAX * cCSA / (CSA_EC50 + cCSA);

// ===========================================================================
// B. Haemodynamic drive of demand (needed by the ischaemia block)
// ===========================================================================
double ne_eff  = 1.0 + (RELU(NE) - 1.0) * (1.0 - BB_NE * bb);
double ald_eff = RELU(ALD) * (1.0 - mra);
HRv = HR0 * (1.0 + 0.30 * (ne_eff - 1.0)) * (1.0 - BB_HR * bb);
if (HRv < 45.0) HRv = 45.0;
if (HRv > 150.0) HRv = 150.0;

// ===========================================================================
// C. Culprit artery
// ===========================================================================
double occ  = SSTEP(SOLVERTIME, T_OCC, 0.02);
double thr  = CLIP01(THR);
pat = 1.0 - occ * (pow(0.5, 6) + 1.0) * pow(thr, 6) / (pow(0.5, 6) + pow(thr, 6));
double pcion = SSTEP(SOLVERTIME, T_PCI, 0.05);
double plaque = PASS_MIN + (1.0 - PASS_MIN) * exp(-SOLVERTIME / TAU_PASS);
double thrombo = THRG * plaque * (1.0 - (1.0 - STENT_F) * pcion);
double plt_drive = (1.0 - plt_inh) * (1.0 + KPLT_PLN * RELU(PLN)) * (1.0 - hep);
// Endogenous fibrinolysis clears a small residual thrombus efficiently but
// cannot dissolve an occlusive one (per-unit rate KLYS0/(KT+thr)); this makes
// the artery bistable: occluded stays occluded, lysed stays open unless the
// platelet drive is strong.
double lysis = KLYS0 / (KT + thr) + KLYS_PL * CLOTR * HILLF(RELU(PLN), KPL50, NPL);
double pci_rm = KPCI * pcion * (1.0 - SSTEP(SOLVERTIME, T_PCI + 0.5, 0.05)) * RELU(thr - PCI_RES);
dxdt_THR = KREG * thrombo * plt_drive * (thr + SEED) * (1.0 - thr) - lysis * thr - pci_rm;

double tnk_n = cTNK / TNK_REF;
dxdt_PLN = KPG * tnk_n * CLIP01(PLG) / (1.0 + RELU(PAI) / KI_PAI) - KPLD * RELU(PLN);
dxdt_PLG = -KPGD * tnk_n * CLIP01(PLG) + KPGS * (1.0 - CLIP01(PLG));
dxdt_FIB = -KFIBD * RELU(PLN) + KFIBS * (1.0 - RELU(FIB));
dxdt_PAI = KPAID * (1.0 + KPAI_I * RELU(IL6 - IL6B) - RELU(PAI));

// ===========================================================================
// D. The transmural wavefront (per layer)
// ===========================================================================
double basal = DEM_BAS * DEM;
double diast = pow(HR0 / HRv, KDIAST);
double rpp_prev = (HRv / HR0);   // contractile demand scales with rate (pressure term ~1)
double GCv[5] = {GC1, GC2, GC3, GC4, GC5};
double GMv[5] = {GM1, GM2, GM3, GM4, GM5};
double Wv[5]  = {W1, W2, W3, W4, W5};
double Ev[5]  = {CLIP01(E1), CLIP01(E2), CLIP01(E3), CLIP01(E4), CLIP01(E5)};
double Gv[5]  = {RELU(G1), RELU(G2), RELU(G3), RELU(G4), RELU(G5)};
double Hv[5]  = {RELU(H1), RELU(H2), RELU(H3), RELU(H4), RELU(H5)};
double Cv[5]  = {RELU(C1), RELU(C2), RELU(C3), RELU(C4), RELU(C5)};
double Pv[5]  = {CLIP01(P1), CLIP01(P2), CLIP01(P3), CLIP01(P4), CLIP01(P5)};
double SUv[5] = {RELU(SU1), RELU(SU2), RELU(SU3), RELU(SU4), RELU(SU5)};
NIv[0] = CLIP01(NI1); NIv[1] = CLIP01(NI2); NIv[2] = CLIP01(NI3); NIv[3] = CLIP01(NI4); NIv[4] = CLIP01(NI5);
NRv[0] = CLIP01(NR1); NRv[1] = CLIP01(NR2); NRv[2] = CLIP01(NR3); NRv[3] = CLIP01(NR4); NRv[4] = CLIP01(NR5);

double mvo = CLIP01(MVO);
double qa[5], qc[5], anaer[5], deficit[5], surplus[5], CF[5], VIA[5];
double dNI[5], dNR[5], dE[5], dG[5], dH[5], dC[5], dP[5], dS[5];
double dNI_tot = 0.0;
double dNR_tot = 0.0;
double reox = 0.0;
double core = 0.0;
double score = 0.0;
double contr_ar = 0.0;
double ca_avg = 0.0;
qavg = 0.0; is_lv = 0.0; ni_lv = 0.0; nr_lv = 0.0;
double neu_bb = 1.0 - NEU_BB * CLIP01(NST);   // neutrophils stunned by beta-1 blockade
double kon = KP_ON * (1.0 - csa) * (1.0 - PRECOND * PRECOND_EFF);
for (int i = 0; i < 5; i++) {
  // Viable myocytes see the antegrade flow of the artery. MVO sits inside the
  // necrotic core, so it throttles only the tissue-level flow that washes out
  // markers and delivers leukocytes (qt), not the supply of surviving cells.
  qa[i] = pat;
  double q = qa[i] + (1.0 - pat) * COLL * GCv[i] * diast;
  double qt = RELU(pat * (1.0 - GMv[i] * mvo)) + (1.0 - pat) * COLL * GCv[i] * diast;
  if (qt > 1.0) qt = 1.0;
  qc[i] = q < 1.0 ? q : 1.0;
  anaer[i] = F_ANAERO * RELU(1.0 - qc[i]) * Gv[i] / (1.0 + Hv[i] / HI50);
  double supply = q + anaer[i];
  deficit[i] = RELU(basal - supply);
  surplus[i] = RELU(supply - basal);
  double afford = CLIP01((supply / (DEM * rpp_prev) - DEM_BAS) / (1.0 - DEM_BAS));
  CF[i]  = afford * Ev[i];
  VIA[i] = RELU(1.0 - NIv[i] - NRv[i]);
  double sox = KSUCO * qc[i] * SUv[i];
  double nec_i = NIv[i] + NRv[i];
  double ph_gate = 1.0 / (1.0 + Hv[i] / HP50);
  dP[i] = kon * HILLF(Cv[i], CA50, NP_CA) * HILLF(RELU(ROS), R50, NP_R) * ph_gate * (1.0 - Pv[i])
          - KP_OFF * Pv[i] * Ev[i];
  dNI[i] = KNI * pow(RELU(1.0 - Ev[i]), NNI) * (1.0 + KOSM * Hv[i]) * VIA[i];
  // neutrophil-mediated injury of viable myocytes adjacent to necrosis after
  // reflow (blunted by beta-1 blockade present at reflow: Garcia-Prieto 2017)
  dNR[i] = KNR * Pv[i] * VIA[i] + KNN * RELU(NEU) * neu_bb * nec_i * VIA[i] * qt;
  dE[i] = KE * (-deficit[i] * Ev[i] / (Ev[i] + EFLOOR) + KREC * surplus[i] * (1.0 - Ev[i]));
  dG[i] = -KGLY * anaer[i] + KGLYREP * qc[i] * (1.0 - Gv[i]);
  dH[i] = KH * anaer[i] - KHW * qc[i] * Hv[i];
  dS[i] = KSUC * anaer[i] - sox;
  dC[i] = (KCA * pow(RELU(1.0 - Ev[i]), NCA) + KCA_RP * qc[i] * Hv[i]) * VIA[i] - KCAO * Ev[i] * Cv[i]
          - 0.5 * (1.0 - VIA[i]) * Cv[i];
  double nec = NIv[i] + NRv[i];
  dNI_tot += Wv[i] * dNI[i];
  dNR_tot += Wv[i] * dNR[i];
  reox    += Wv[i] * VIA[i] * sox;
  core    += Wv[i] * GMv[i] * nec * nec * qc[i];
  score   += Wv[i] * GMv[i] * NIv[i];
  qavg    += Wv[i] * qt;
  is_lv   += Wv[i] * nec;
  ni_lv   += Wv[i] * NIv[i];
  nr_lv   += Wv[i] * NRv[i];
  contr_ar += Wv[i] * VIA[i] * CF[i];
  ca_avg  += Wv[i] * VIA[i] * Cv[i];
}
inj = is_lv;                       // fraction of AAR infarcted
is_lv *= AAR; ni_lv *= AAR; nr_lv *= AAR;
contractile = (1.0 - AAR) + AAR * contr_ar * (1.0 - CLIP01(STUN));

dxdt_E1 = dE[0]; dxdt_E2 = dE[1]; dxdt_E3 = dE[2]; dxdt_E4 = dE[3]; dxdt_E5 = dE[4];
dxdt_G1 = dG[0]; dxdt_G2 = dG[1]; dxdt_G3 = dG[2]; dxdt_G4 = dG[3]; dxdt_G5 = dG[4];
dxdt_H1 = dH[0]; dxdt_H2 = dH[1]; dxdt_H3 = dH[2]; dxdt_H4 = dH[3]; dxdt_H5 = dH[4];
dxdt_C1 = dC[0]; dxdt_C2 = dC[1]; dxdt_C3 = dC[2]; dxdt_C4 = dC[3]; dxdt_C5 = dC[4];
dxdt_P1 = dP[0]; dxdt_P2 = dP[1]; dxdt_P3 = dP[2]; dxdt_P4 = dP[3]; dxdt_P5 = dP[4];
dxdt_NI1 = dNI[0]; dxdt_NI2 = dNI[1]; dxdt_NI3 = dNI[2]; dxdt_NI4 = dNI[3]; dxdt_NI5 = dNI[4];
dxdt_NR1 = dNR[0]; dxdt_NR2 = dNR[1]; dxdt_NR3 = dNR[2]; dxdt_NR4 = dNR[3]; dxdt_NR5 = dNR[4];
dxdt_SU1 = dS[0]; dxdt_SU2 = dS[1]; dxdt_SU3 = dS[2]; dxdt_SU4 = dS[3]; dxdt_SU5 = dS[4];

// Neutrophils exposed to metoprolol while circulating at reflow stay stunned
// for their lifetime (Garcia-Prieto 2017): NST integrates beta-1 blockade.
dxdt_NST = KNST * bb * (1.0 - CLIP01(NST)) - KNST_OFF * CLIP01(NST);
dxdt_ROS = KROS * reox + KROS_N * neu_bb * RELU(NEU) - KROSD * RELU(ROS);

// ===========================================================================
// E. Microvascular obstruction: forms in necrotic, reperfused tissue, is
//    bounded by the infarct, and resolves over days to weeks.
// ===========================================================================
double embol = KMVO_P * (1.0 - plt_inh) * RELU(-(dxdt_THR));
// Capillary endothelium dies more slowly than myocytes, inside the necrotic
// core and only while ischaemic (ENDO, fraction of AAR). Reflow converts doomed
// capillaries into MVO; neutrophil plugging and distal embolisation add to it.
double endo = RELU(ENDO);
double endo_cap = score < inj ? score : inj;   // dead capillaries + MVO cannot exceed the infarct
double reflow = HILLF(pat, 0.3, 3.0) * (pow(0.3, 3.0) + 1.0);   // needs real reflow, not a trickle
dxdt_ENDO = KEND * (1.0 - pat) * RELU(endo_cap - endo - mvo) - KMVO_E * reflow * endo;
dxdt_MVO = KMVO_E * reflow * endo + (KMVO_N * core * neu_bb * RELU(NEU) + embol * inj) * RELU(inj - mvo)
           - KMVO_R * mvo;

// ===========================================================================
// F. Inflammation and repair
// ===========================================================================
double ninj = inj < 0.02 ? 0.02 : inj;
col_n = RELU(COL) / (RELU(COL) + KSC * ninj);
double il1_sig = RELU(IL1) * (1.0 - ank);
double inv = 1.0 / (RELU(NEU) + 0.05);
double swch = inv / (KSW50 + inv);
dxdt_DAMP = KD1 * (dNI_tot + dNR_tot) * AAR / 0.35 - KD2 * RELU(DAMP);
dxdt_NEU  = KN1 * RELU(DAMP) * (0.3 + 0.7 * qavg) - KN2 * RELU(NEU);
dxdt_M1   = KM1 * (0.6 * RELU(DAMP) + 0.4 * RELU(NEU)) - KSW * RELU(M1) * swch - KM1D * RELU(M1);
dxdt_M2   = KSW * RELU(M1) * swch - KM2D * RELU(M2);
dxdt_IL1  = KI1 * (RELU(M1) + 0.5 * RELU(NEU)) * (1.0 - colc) - KI1D * RELU(IL1);
dxdt_IL6  = KI6 * (0.99 * il1_sig + 0.01 * RELU(ne_eff - 1.0)) - KI6D * (RELU(IL6) - IL6B);
dxdt_CRP  = KC2 * (CRPB * pow(RELU(IL6) / IL6B, NCRP) - RELU(CRP));
dxdt_TGF  = KT1 * RELU(M2) - KT2 * RELU(TGF);
dxdt_MYOF = KMY * RELU(TGF) * (1.0 + 0.4 * RELU(ald_eff - 1.0)) * (1.0 - CLIP01(MYOF))
            - KMYD * CLIP01(MYOF) * (1.0 + 2.0 * col_n);
dxdt_COL  = KCO * CLIP01(MYOF) * RELU(1.0 - RELU(COL) / (COLMAX * ninj)) - KCOD * RELU(MMP) * RELU(COL);
dxdt_MMP  = KMM * (0.5 * RELU(NEU) + 0.3 * RELU(M1) + 0.2 * il1_sig) - KMMD * RELU(MMP);

// ===========================================================================
// G. LV mechanics. Normalised Laplace stress ws = (P/P0)(V/V0)/(M/M0).
// ===========================================================================
double edvs = RELU(EDVS) > 40.0 ? RELU(EDVS) : 40.0;
double mass = RELU(MASS) > 60.0 ? RELU(MASS) : 60.0;
double lost = 1.0 - contractile;
double unhealed_m = RELU(1.0 - col_n / SCARSET);
cntr_eff = 1.0 - KBZ * (1.0 + KBZ_AC * unhealed_m) * lost; if (cntr_eff < 0.15) cntr_eff = 0.15;
double ino = 1.0 + KINO * (ne_eff - 1.0);
if (ino > 1.6) ino = 1.6;
SBPv = SBP0 * (1.0 + 0.06 * (RELU(ANG) - 1.0) + 0.06 * (ne_eff - 1.0) - ACE_BP * acei / ACEI_EMAX - BB_BP * bb)
       * pow(cntr_eff, 0.25);
if (SBPv < 70.0) SBPv = 70.0;
if (SBPv > 200.0) SBPv = 200.0;
double Pes = 0.9 * SBPv;
double ees = EES0 * cntr_eff * ino * (mass / MASS0) * (EDV0 / edvs);
double v0 = V0E * edvs / EDV0;
double esv_s = v0 + Pes / ees;                   // end-systolic volume
// filling pressure: volume status + a saturating rise with ejection impairment
double ej = (esv_s / edvs) / EJ0 - 1.0;
double volf = RELU(VOL) > 0.6 ? RELU(VOL) : 0.6;
Pedv = PED0 * (1.0 + GPV * (volf - 1.0)) * (1.0 + KPES * RELU(ej) / (1.0 + RELU(ej)));
if (Pedv < 3.0) Pedv = 3.0;
double stiff = 1.0 + KSTIF * col_n * inj * AAR / 0.35;
EDVv = edvs * pow(Pedv / PED0, 1.0 / NPED) / pow(stiff, 1.0 / NPED);
ESVv = esv_s;
if (ESVv > EDVv - 8.0) ESVv = EDVv - 8.0;
SVv = EDVv - ESVv;
COv = SVv * HRv / 1000.0;
double massn = mass / MASS0;
wsn     = (Pedv / PED0) * (EDVv / EDV0) / massn;
wsn_es  = (Pes / PES0) * (ESVv / ESV0) / massn;
wsn_inf = wsn / (1.0 - 0.9 * CLIP01(THIN));

// ===========================================================================
// H. Remodelling
// ===========================================================================
double over_ed  = RELU(wsn - 1.0);
double over_es  = RELU(wsn_es - 1.0);
double over_inf = RELU(wsn_inf - 1.0);
double under_ed = RELU(1.0 - wsn);
double amp = 1.0 + KDIL_A * (RELU(ANG) - 1.0) + KDIL_L * (ald_eff - 1.0) + KDIL_N * (ne_eff - 1.0);
if (amp < AMPMIN) amp = AMPMIN;
amp *= (1.0 - SGLT_REM * sglt);
double unhealed = RELU(1.0 - col_n / SCARSET);
double room = RELU(1.0 - edvs / EDVMAX);
// Structural volume relaxes towards a stress-dependent target anchored on the
// expansion-accumulated base EDVB. The loop gain dTarget/dEDVS ~ GDIL*amp*Ped/M
// stays below 1 for moderate infarcts (graded, self-limiting dilation) and can
// exceed 1 with a large infarct and strong neurohormonal amplification
// (progressive dilation).
double tgt = RELU(EDVB) * (1.0 + REMS * GDIL * amp * over_ed / (1.0 + over_ed / OSAT) - GREV * under_ed);
double krem = tgt > edvs ? KREM : KREM * KREM_DN;
dxdt_EDVS = krem * (tgt - edvs) * room;
// Infarct expansion: thinning and stretching of the immature scar, worse when
// MVO (and haemorrhage) impair healing of the core (de Waha 2017).
dxdt_EDVB = KEXP * REMS * (1.0 + KEXP_MVO * mvo) * RELU(EDVB) * over_inf * unhealed * is_lv;
double alive = RELU(1.0 - is_lv);
double mtgt = MASS0 * (1.0 + alive * GHYP * (0.5 * over_es + over_ed));
if (mtgt > MASSMAX) mtgt = MASSMAX;
double kh = mtgt > mass ? KHYP : KHYP * KREM_DN;
dxdt_MASS = kh * (mtgt - mass);
dxdt_THIN = KTH * over_inf * unhealed * (1.0 + 0.5 * RELU(MMP)) * RELU(THINMAX - CLIP01(THIN))
            - KTHR * CLIP01(THIN) * col_n;
dxdt_STUN = KST_ON * (RELU(ROS) + 0.5 * ca_avg) * (1.0 - CLIP01(STUN)) * occ - KST_OFF * CLIP01(STUN);

// ===========================================================================
// I. Neurohormones (sensor: stroke volume = arterial filling)
// ===========================================================================
double sv_def = RELU(1.0 - SVv / SV0);
// The infarct itself drives sympathetic and RAAS activity mainly while it is
// healing (injury signal); a quarter of the drive persists with the scar.
double is_drv = is_lv * (0.25 + 0.75 * unhealed);
dxdt_NE  = KNE * (1.0 + GNE * sv_def + GNE_IS * is_drv - RELU(NE));
double ang_t = (1.0 + GANG * sv_def + GANG_IS * is_drv + GANG_NE * RELU(ne_eff - 1.0))
               * (1.0 - BB_REN * bb) * (1.0 - acei);
dxdt_ANG = KANG * (ang_t - RELU(ANG));
dxdt_ALD = KALD * (1.0 + GALD * (RELU(ANG) - 1.0) - RELU(ALD));
double bnp_t = pow(wsn, NBNP) * (1.0 + GBNP_IS * is_lv * unhealed);
dxdt_BNP = KBNP * (bnp_t - RELU(BNP));
double vol_t = 1.0 + GVOL_A * (ald_eff - 1.0) + GVOL_NE * (ne_eff - 1.0)
               - GVOL_N * (RELU(BNP) > 1.0 ? log(RELU(BNP)) : 0.0) - GVOL_S * sglt;
if (vol_t < 0.8) vol_t = 0.8;
if (vol_t > 1.4) vol_t = 1.4;
dxdt_VOL = KVOL * (vol_t - RELU(VOL));

// ===========================================================================
// J. Biomarkers: released into the infarct interstitium, washed out by flow
// ===========================================================================
double wash = WASH_FLOOR + (1.0 - WASH_FLOOR) * qavg;
double ndot = (dNI_tot + dNR_tot) * AAR;
dxdt_TNIt = KTN * ndot - KTNT * wash * RELU(TNIt);
dxdt_TNI  = KTNT * wash * RELU(TNIt) - KTND * RELU(TNI);
dxdt_CKt  = KCK * ndot - KTNT * wash * RELU(CKt);
dxdt_CKMB = KTNT * wash * RELU(CKt) - KCKD * RELU(CKMB);

$PREAMBLE
// Baseline mechanics derived from geometry, so the uninjured heart is an
// exact fixed point (no typed-in set points).
PES0 = 0.9 * SBP0;
EES0 = PES0 / (ESV0 - V0E);
EJ0  = ESV0 / EDV0;
SV0  = EDV0 - ESV0;
CO0  = SV0 * HR0 / 1000.0;

$TABLE
double IS      = 100.0 * is_lv;
double IS_ISCH = 100.0 * ni_lv;
double IS_REP  = 100.0 * nr_lv;
double RPFRAC  = is_lv > 1e-6 ? 100.0 * nr_lv / is_lv : 0.0;
double MSI     = 100.0 * (1.0 - inj);
double MVO_LV  = 100.0 * CLIP01(MVO) * AAR;
double PATENCY = 100.0 * pat;
double TIMI3   = THR < 0.30 ? 1.0 : 0.0;
double EDV = EDVv; double ESV = ESVv; double SV = SVv; double CO = COv; double HR = HRv; double SBP = SBPv; double PED = Pedv;
double EF      = 100.0 * SVv / EDVv;
double WS      = wsn;
double CONTR   = cntr_eff;
double SCAR    = col_n;
double STUNPCT = 100.0 * CLIP01(STUN);
double NECRO1  = 100.0 * (NIv[0] + NRv[0]);
double NECRO3  = 100.0 * (NIv[2] + NRv[2]);
double NECRO5  = 100.0 * (NIv[4] + NRv[4]);
double CTNI    = RELU(TNI);
double CKMBP   = RELU(CKMB);
double NTPROBNP = NTP0 * RELU(BNP);
double CRPX    = RELU(CRP);
double IL6X    = RELU(IL6);
double FIBX    = 100.0 * RELU(FIB);
double C_TNK   = cTNK * 1000.0;          // ng/mL = ug/L
double C_TIC   = cTIC * 1000.0;          // ng/mL
double C_MET   = cMET * 1000.0;          // ng/mL
double C_RAM   = cRAM * 1000.0;          // ng/mL ramiprilat
double C_EPL   = cEPL * 1000.0;          // ng/mL
double C_EMP   = cEMP * 1000.0 / 450.9 * 1000.0; // nmol/L
double C_COL   = cCOL * 1000.0;          // ng/mL
double C_ANK   = cANK * 1000.0;          // ng/mL
double C_CSA   = cCSA * 1000.0;          // ng/mL
double IPA = 100.0 * ipa; double BB = 100.0 * bb; double ACEI = 100.0 * acei; double MRA = 100.0 * mra;
double SGLT = 100.0 * sglt; double IL1BLK = 100.0 * ank; double MPTPBLK = 100.0 * csa; double PLTINH = 100.0 * plt_inh;
double NEX = RELU(NE); double ANGX = RELU(ANG); double ALDX = RELU(ALD); double VOLX = RELU(VOL);

$CAPTURE @annotated
IS : Infarct size (% LV)
IS_ISCH : Ischaemic necrosis (% LV)
IS_REP : Reperfusion necrosis (% LV)
RPFRAC : Reperfusion share of infarct (%)
MSI : Myocardial salvage index (% of AAR)
MVO_LV : Microvascular obstruction (% LV)
PATENCY : Antegrade patency of culprit artery (%)
TIMI3 : Thrombus burden < 0.3 (TIMI-3 proxy, 0/1)
EDV : End-diastolic volume (mL)
ESV : End-systolic volume (mL)
SV : Stroke volume (mL)
EF : Ejection fraction (%)
CO : Cardiac output (L/min)
HR : Heart rate (1/min)
SBP : Systolic pressure (mmHg)
PED : LV filling pressure (mmHg)
WS : Diastolic wall stress (x normal)
CONTR : Effective contractile capacity (fraction)
SCAR : Scar strength 0-1
STUNPCT : Stunning (%)
NECRO1 : Necrosis, subendocardial layer (%)
NECRO3 : Necrosis, mid-wall layer (%)
NECRO5 : Necrosis, subepicardial layer (%)
CTNI : Plasma cTnI (ng/mL)
CKMBP : Plasma CK-MB (ng/mL)
NTPROBNP : NT-proBNP (pg/mL)
CRPX : CRP (mg/L)
IL6X : IL-6 (pg/mL)
FIBX : Fibrinogen (% of normal)
C_TNK : Tenecteplase (ng/mL)
C_TIC : Ticagrelor (ng/mL)
C_MET : Metoprolol (ng/mL)
C_RAM : Ramiprilat (ng/mL)
C_EPL : Eplerenone (ng/mL)
C_EMP : Empagliflozin (nmol/L)
C_COL : Colchicine (ng/mL)
C_ANK : Anakinra (ng/mL)
C_CSA : Cyclosporine (ng/mL)
IPA : P2Y12 inhibition (%)
PLTINH : Total platelet inhibition (%)
BB : Beta-1 blockade (%)
ACEI : ACE inhibition (%)
MRA : MR blockade (%)
SGLT : SGLT2 effect (%)
IL1BLK : IL-1 signalling blockade (%)
MPTPBLK : mPTP inhibition (%)
NEX : Sympathetic tone (x normal)
ANGX : Angiotensin II (x normal)
ALDX : Aldosterone (x normal)
VOLX : Plasma volume (x normal)
'

# -----------------------------------------------------------------------------
# Loading
# -----------------------------------------------------------------------------
ami_load <- function(cache = file.path(tempdir(), "ami_mrg")) {
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  mcode_cache("ami_v2", ami_code, project = cache, quiet = TRUE)
}

# -----------------------------------------------------------------------------
# Dosing. A regimen is a named list of start times (h from symptom onset);
# omit an element to withhold that drug.
#   lyt     tenecteplase IV bolus (dose tnk_mg, default 40 mg)
#   tic     ticagrelor 180 mg load then 90 mg q12h
#   met_iv  metoprolol 3 x 5 mg IV 2 min apart (METOCARD-CNIC)
#   met_po  metoprolol tartrate 50 mg q12h
#   ram     ramipril 2.5 mg q12h for 48 h then 5 mg q12h (AIRE titration)
#   epl     eplerenone 25 mg daily for 4 weeks then 50 mg (EPHESUS)
#   emp     empagliflozin 10 mg daily
#   colc    colchicine 0.5 mg daily (COLCOT)
#   ank     anakinra 100 mg SC daily for 14 days (VCU-ART3)
#   csa     cyclosporine 2.5 mg/kg IV bolus (CIRCUS)
# -----------------------------------------------------------------------------
ami_events <- function(reg = list(), tend = 24 * 180, wt = 75, tnk_mg = 40) {
  rep_ev <- function(t0, amt, cmt, ii, until = tend) {
    if (is.null(t0) || t0 >= until) return(NULL)
    n <- floor((until - t0) / ii)
    ev(time = t0, amt = amt, cmt = cmt, ii = ii, addl = max(0, n - 1))
  }
  e <- list()
  if (!is.null(reg$lyt))    e <- c(e, list(ev(time = reg$lyt, amt = tnk_mg, cmt = "TNK1")))
  if (!is.null(reg$tic))    e <- c(e, list(ev(time = reg$tic, amt = 180, cmt = "TICd")),
                                   list(rep_ev(reg$tic + 12, 90, "TICd", 12)))
  if (!is.null(reg$met_iv)) e <- c(e, list(ev(time = reg$met_iv + (seq_len(if (is.null(reg$met_iv_n)) 3 else reg$met_iv_n) - 1) * 2 / 60,
                                               amt = 5, cmt = "METc")))
  if (!is.null(reg$met_po)) e <- c(e, list(rep_ev(reg$met_po, 50, "METd", 12)))
  if (!is.null(reg$ram))    e <- c(e, list(rep_ev(reg$ram, 2.5, "RAMd", 12, min(tend, reg$ram + 48))),
                                   list(rep_ev(reg$ram + 48, 5, "RAMd", 12)))
  if (!is.null(reg$epl))    e <- c(e, list(rep_ev(reg$epl, 25, "EPLd", 24, min(tend, reg$epl + 24 * 28))),
                                   list(rep_ev(reg$epl + 24 * 28, 50, "EPLd", 24)))
  if (!is.null(reg$emp))    e <- c(e, list(rep_ev(reg$emp, 10, "EMPd", 24)))
  if (!is.null(reg$colc))   e <- c(e, list(rep_ev(reg$colc, 0.5, "COLd", 24)))
  if (!is.null(reg$ank))    e <- c(e, list(rep_ev(reg$ank, 100, "ANKd", 24, min(tend, reg$ank + 24 * 14))))
  if (!is.null(reg$csa))    e <- c(e, list(ev(time = reg$csa, amt = 2.5 * wt, cmt = "CSA")))
  e <- Filter(Negate(is.null), e)
  if (length(e) == 0) return(NULL)
  out <- e[[1]]
  if (length(e) > 1) for (k in 2:length(e)) out <- c(out, e[[k]])
  out
}

GDMT <- list(met_po = 24, ram = 24, epl = 72, emp = 24)

# Reference scenarios. Procedures (PCI, aspirin, heparin) are parameters;
# drugs with PK are events.
ami_scenarios <- list(
  S1 = list(label = "Late presenter, no reperfusion therapy (artery recanalises spontaneously in week 2)",
            par = list(), reg = list()),
  S2 = list(label = "Primary PCI at 3 h + DAPT, no GDMT",
            par = list(T_PCI = 3, T_ASA = 2.5, T_HEP = 2.5), reg = list(tic = 2.5)),
  S3 = list(label = "Primary PCI at 3 h + DAPT + full GDMT",
            par = list(T_PCI = 3, T_ASA = 2.5, T_HEP = 2.5), reg = c(list(tic = 2.5), GDMT)),
  S4 = list(label = "Pre-hospital TNK at 1.5 h + DAPT, routine PCI at 12 h, GDMT",
            par = list(T_ASA = 1.4, T_HEP = 1.4, T_PCI = 12), reg = c(list(lyt = 1.5, tic = 1.4), GDMT)),
  S5 = list(label = "PCI at 3 h + DAPT + GDMT + IV metoprolol + cyclosporine + colchicine",
            par = list(T_PCI = 3, T_ASA = 2.5, T_HEP = 2.5),
            reg = c(list(tic = 2.5, met_iv = 2.2, csa = 2.9, colc = 3.5), GDMT)),
  S6 = list(label = "Large anterior AAR 0.45, PCI at 5 h, DAPT + GDMT",
            par = list(AAR = 0.45, T_PCI = 5, T_ASA = 4.5, T_HEP = 4.5), reg = c(list(tic = 4.5), GDMT)),
  S7 = list(label = "Inferior AAR 0.20, PCI at 2 h, DAPT + GDMT",
            par = list(AAR = 0.20, T_PCI = 2, T_ASA = 1.5, T_HEP = 1.5), reg = c(list(tic = 1.5), GDMT)),
  S8 = list(label = "PCI at 3 h + DAPT + GDMT + anakinra 14 d",
            par = list(T_PCI = 3, T_ASA = 2.5, T_HEP = 2.5), reg = c(list(tic = 2.5, ank = 4), GDMT))
)

# Run one patient. `par` = parameter list, `reg` = regimen list.
ami_run <- function(mod, par = list(), reg = list(), tend = 24 * 180, delta = 0.25,
                    tgrid = NULL, wt = 75, tnk_mg = 40) {
  m <- if (length(par)) param(mod, par) else mod
  e <- ami_events(reg, tend, wt = wt, tnk_mg = tnk_mg)
  if (is.null(tgrid)) tgrid <- sort(unique(c(seq(0, min(tend, 72), by = min(delta, 0.1)),
                                             seq(0, tend, by = max(delta, 1)))))
  out <- if (is.null(e)) mrgsim(m, tgrid = tgrid, end = -1, rtol = 1e-6, atol = 1e-9, maxsteps = 1e6)
         else mrgsim(m, events = e, tgrid = tgrid, end = -1, rtol = 1e-6, atol = 1e-9, maxsteps = 1e6)
  as.data.frame(out)
}

ami_scenario <- function(mod, key, tend = 24 * 180, ...) {
  s <- ami_scenarios[[key]]
  ami_run(mod, s$par, s$reg, tend = tend, ...)
}

# Summary metrics of one simulated patient.
ami_metrics <- function(o) {
  at <- function(t, v) o[[v]][which.min(abs(o$time - t))]
  i48 <- o$time <= 24 * 14
  data.frame(
    IS = at(96, "IS"), MSI = at(96, "MSI"), MVO_d3 = at(72, "MVO_LV"),
    RPFRAC = at(96, "RPFRAC"),
    TnI_peak = max(o$CTNI), TnI_tpeak = o$time[which.max(o$CTNI)],
    CK_peak = max(o$CKMBP), CK_tpeak = o$time[which.max(o$CKMBP)],
    CRP_peak = max(o$CRPX[i48]),
    CRP_AUC14 = sum(diff(o$time[i48]) * head(o$CRPX[i48], -1)) / 24,
    EF_d3 = at(72, "EF"), EF_end = tail(o$EF, 1),
    EDV_d3 = at(72, "EDV"), EDV_end = tail(o$EDV, 1),
    ESV_end = tail(o$ESV, 1),
    BNP_d2 = at(48, "NTPROBNP"), BNP_end = tail(o$NTPROBNP, 1),
    PAT_90 = NA_real_
  )
}

# -----------------------------------------------------------------------------
# Virtual population. Between-patient variability in AAR, collateral flow,
# clot lysability, plaque thrombogenicity and time to treatment.
# -----------------------------------------------------------------------------
ami_vpop <- function(n, seed = 1, aar_mean = 0.30, aar_sd = 0.08, coll_cv = 0.6,
                     clot_sd = 1.0, thrg_sd = 0.5, rems_sd = 0.6) {
  set.seed(seed)
  data.frame(
    ID = seq_len(n),
    AAR = pmin(0.55, pmax(0.08, rnorm(n, aar_mean, aar_sd))),
    COLL = pmin(0.25, rlnorm(n, log(0.10) - coll_cv^2 / 2, coll_cv)),
    CLOTR = rlnorm(n, 0, clot_sd),
    THRG = rlnorm(n, 0, thrg_sd),
    REMS = rlnorm(n, -rems_sd^2 / 2, rems_sd)
  )
}

# Run the same regimen across a population (idata_set), returning per-patient
# metrics. `par`/`reg` apply to everyone; time parameters may be vectors in
# idata (e.g. T_PCI).
ami_run_pop <- function(mod, idata, par = list(), reg = list(), tend = 24 * 180,
                        tgrid = c(seq(0, 72, by = 0.25), seq(73, tend, by = 6)), wt = 75,
                        tnk_mg = 40) {
  m <- if (length(par)) param(mod, par) else mod
  e <- ami_events(reg, tend, wt = wt, tnk_mg = tnk_mg)
  sim <- if (is.null(e)) mrgsim(m, idata = idata, tgrid = tgrid, end = -1, maxsteps = 1e6)
         else mrgsim(m, idata = idata, events = e, tgrid = tgrid, end = -1, maxsteps = 1e6)
  as.data.frame(sim)
}

ami_pop_summary <- function(s, tend) {
  s %>% group_by(ID) %>% summarise(
    IS = IS[which.min(abs(time - 96))], MSI = MSI[which.min(abs(time - 96))],
    MVO = MVO_LV[which.min(abs(time - 72))],
    TIMI3_90 = TIMI3[which.min(abs(time - 1.5 - 1.5))],
    OCC_72 = 1 - TIMI3[which.min(abs(time - 72))],
    EDV_d3 = EDV[which.min(abs(time - 72))], EDV_end = EDV[which.min(abs(time - tend))],
    ESV_end = ESV[which.min(abs(time - tend))],
    EF_d3 = EF[which.min(abs(time - 72))], EF_end = EF[which.min(abs(time - tend))],
    BNP_end = NTPROBNP[which.min(abs(time - tend))],
    .groups = "drop")
}

# -----------------------------------------------------------------------------
# Calibration / validation. Each row: what, model value, target, range, source.
# -----------------------------------------------------------------------------
ami_validate <- function(mod = ami_load(), n = 200, write = TRUE, verbose = TRUE,
                         out = "ami_calibration.csv") {
  rows <- list()
  add <- function(group, what, model, target, lo, hi, source) {
    rows[[length(rows) + 1]] <<- data.frame(group = group, what = what, model = round(model, 3),
      target = target, lo = lo, hi = hi, pass = model >= lo & model <= hi, source = source)
  }
  at <- function(o, t, v) o[[v]][which.min(abs(o$time - t))]

  # 0. healthy steady state
  h <- ami_run(mod, list(T_OCC = 1e6), tend = 24 * 365, tgrid = seq(0, 24 * 365, 24))
  add("Steady state", "EDV drift over 1 y (%)", 100 * abs(tail(h$EDV, 1) / h$EDV[1] - 1), 0, 0, 0.5, "internal")
  add("Steady state", "EF at baseline (%)", h$EF[1], 58, 55, 62, "normal LV")

  # 1. wavefront, permanent occlusion
  p <- ami_run(mod, list(), tend = 96, tgrid = seq(0, 96, 0.1))
  add("Wavefront", "Permanent occlusion: infarct / AAR at 96 h (%)", 100 - at(p, 96, "MSI"), 80, 65, 95, "Reimer 1977/1979; Christian 1992")
  add("Wavefront", "Fraction of final infarct complete at 3 h (%)", 100 * at(p, 3, "IS") / at(p, 96, "IS"), 76, 60, 90, "Reimer 1977 (dog: 57 % of AAR at 3 h vs 75 % at 24 h)")
  add("Wavefront", "Subepicardial layer necrosis, permanent (%)", at(p, 96, "NECRO5"), 10, 0, 40, "Reimer 1979 (surviving rim)")

  # 2. salvage by time to reperfusion (single typical patient, AAR 0.20 as in Francone)
  msi <- sapply(c(1.25, 2, 4, 7), function(tp) {
    o <- ami_run(mod, list(AAR = 0.20, T_PCI = tp, T_ASA = tp - 0.5, T_HEP = tp - 0.5), list(tic = tp - 0.5),
                 tend = 96, tgrid = seq(0, 96, 0.25))
    c(at(o, 96, "MSI"), at(o, 96, "IS"), at(o, 72, "MVO_LV"))
  })
  fr_msi <- c(52, 21, 16, 10); fr_is <- c(8, 11.7, 12.7, 17.9); fr_mvo <- c(0.5, 1.5, 3.7, 6.6)
  lab <- c("<=90 min", "90-150 min", "150-360 min", ">360 min")
  for (k in 1:4) {
    add("Salvage", paste0("MSI, reperfusion ", lab[k], " (%)"), msi[1, k], fr_msi[k],
        c(30, 10, 5, 0)[k], c(75, 50, 40, 30)[k], "Francone 2009 (CMR)")
    add("Salvage", paste0("MVO, reperfusion ", lab[k], " (% LV)"), msi[3, k], fr_mvo[k],
        c(0, 0.2, 0.8, 1.5)[k], c(2.5, 4, 7, 12)[k], "Francone 2009 (CMR)")
  }

  # 3. typical primary PCI patient (S2/S3): IS, MVO, markers, EF
  s3 <- ami_scenario(mod, "S3")
  m3 <- ami_metrics(s3)
  add("Primary PCI", "IS, anterior AAR 0.35, PCI 3 h (% LV)", m3$IS, 18, 12, 26, "METOCARD-CNIC control 32 g; EARLY-BAMI 15 %")
  add("Primary PCI", "MVO day 3 (% LV)", m3$MVO_d3, 2.5, 0.4, 5, "de Waha 2017 (median 0.47, IQR 0-2.5; anterior higher)")
  add("Primary PCI", "cTnI time to peak (h from onset)", m3$TnI_tpeak, 14, 8, 24, "reperfused STEMI, Katus 1991")
  add("Primary PCI", "CK-MB time to peak (h from onset)", m3$CK_tpeak, 12, 7, 20, "reperfused STEMI")
  add("Primary PCI", "EF day 3 (%)", m3$EF_d3, 50, 43, 56, "EARLY-BAMI CMR 51 %")
  add("Primary PCI", "EF change day 3 -> 6 mo (points)", m3$EF_end - m3$EF_d3, 4, 1, 8, "stunning recovery; VCU-ART3 +2.7")
  add("Primary PCI", "EDV change day 3 -> 6 mo, GDMT (%)", 100 * (m3$EDV_end / m3$EDV_d3 - 1), 2, -6, 10, "COVERT-MI placebo -1.1 % (3 mo)")
  add("Primary PCI", "NT-proBNP day 2 (pg/mL)", m3$BNP_d2, 1200, 400, 3000, "EMMY baseline ~1300")
  add("Primary PCI", "CRP AUC 0-14 d (mg*day/L)", m3$CRP_AUC14, 214, 131, 394, "VCU-ART3 placebo median 214 (IQR 131-394)")
  s1 <- ami_scenario(mod, "S1"); m1 <- ami_metrics(s1)
  add("Biomarkers", "cTnI time to peak, no reperfusion (h)", m1$TnI_tpeak, 30, 20, 48, "non-reperfused STEMI")
  add("Biomarkers", "CK-MB time to peak, no reperfusion (h)", m1$CK_tpeak, 24, 16, 36, "non-reperfused STEMI")

  # 4. inflammation: anakinra
  s8 <- ami_scenario(mod, "S8"); m8 <- ami_metrics(s8)
  add("Inflammation", "Anakinra: CRP AUC 14 d relative to placebo (%)", 100 * (m8$CRP_AUC14 / m3$CRP_AUC14 - 1), -69, -85, -45, "VCU-ART3 67 vs 214 mg*day/L")
  add("Inflammation", "Anakinra: change in IS (%)", 100 * (m8$IS / m3$IS - 1), 0, -5, 5, "VCU-ART3 (no IS effect)")

  # 5. cardioprotection (anterior, TIMI 0-1, PCI ~3 h)
  base <- ami_run(mod, list(T_PCI = 3, T_ASA = 2.5, T_HEP = 2.5), c(list(tic = 2.5), GDMT), tend = 24 * 90)
  mb <- ami_metrics(base)
  mi <- ami_metrics(ami_run(mod, list(T_PCI = 3, T_ASA = 2.5, T_HEP = 2.5), c(list(tic = 2.5, met_iv = 2.2), GDMT), tend = 24 * 90))
  add("Cardioprotection", "IV metoprolol before PCI: change in IS (%)", 100 * (mi$IS / mb$IS - 1), -20, -30, -8, "METOCARD-CNIC 25.6 vs 32.0 g")
  add("Cardioprotection", "IV metoprolol: change in EF (points)", mi$EF_d3 - mb$EF_d3, 2.7, 0, 5, "METOCARD-CNIC +2.7")
  mlate <- ami_metrics(ami_run(mod, list(AAR = 0.25, T_PCI = 2.5, T_ASA = 2.2, T_HEP = 2.2), c(list(tic = 2.2, met_iv = 2.0, met_iv_n = 2), GDMT), tend = 24 * 30))
  mlb   <- ami_metrics(ami_run(mod, list(AAR = 0.25, T_PCI = 2.5, T_ASA = 2.2, T_HEP = 2.2), c(list(tic = 2.2), GDMT), tend = 24 * 30))
  add("Cardioprotection", "IV metoprolol 2 x 5 mg 30 min before PCI, AAR 0.25: change in IS (%)", 100 * (mlate$IS / mlb$IS - 1), 2.7, -10, 5, "EARLY-BAMI 15.3 vs 14.9 % (null)")
  mc <- ami_metrics(ami_run(mod, list(T_PCI = 3, T_ASA = 2.5, T_HEP = 2.5), c(list(tic = 2.5, csa = 2.9), GDMT), tend = 24 * 90))
  add("Cardioprotection", "Cyclosporine before PCI: change in IS (%)", 100 * (mc$IS / mb$IS - 1), 0, -12, 3, "CIRCUS/CYCLE null; Piot 2008 -20 % (n=27)")
  mcol <- ami_metrics(ami_run(mod, list(T_PCI = 3, T_ASA = 2.5, T_HEP = 2.5), c(list(tic = 2.5, colc = 3.5), GDMT), tend = 24 * 90))
  add("Cardioprotection", "Colchicine: change in IS (%)", 100 * (mcol$IS / mb$IS - 1), -8, -10, 5, "COVERT-MI 26 vs 28.4 g, P=0.87")
  add("Cardioprotection", "Colchicine: EDV change at 3 mo vs placebo (points)",
      100 * (mcol$EDV_end / mcol$EDV_d3 - mb$EDV_end / mb$EDV_d3), 3.5, -4, 6, "COVERT-MI +2.4 vs -1.1 %")

  # 6. remodelling and GDMT
  # Pfeffer 1988: anterior MI, EF <= 45 %, 50 % with occluded LAD, pre-PCI era.
  pf <- function(reg) {
    o <- ami_run(mod, list(AAR = 0.45), reg, tend = 24 * 385, tgrid = c(seq(0, 72, 0.5), seq(73, 24 * 385, 12)))
    c(at(o, 24 * 20, "EDV"), at(o, 24 * 385, "EDV"), at(o, 24 * 20, "EF"))
  }
  pp <- pf(list()); pc <- pf(list(ram = 24 * 20))
  add("Remodelling", "Pfeffer 1988 placebo: EDV change day 20 -> 1 y (mL)", pp[2] - pp[1], 21, 8, 40, "Pfeffer 1988 +21 +/- 8 mL")
  add("Remodelling", "Pfeffer 1988 ACE inhibitor: EDV change (mL)", pc[2] - pc[1], 10, -2, 18, "Pfeffer 1988 captopril +10 +/- 6 mL")
  add("Remodelling", "Pfeffer 1988 cohort EF at day 20 (%)", pp[3], 35, 25, 45, "entry EF <= 45 %")
  # CAPRICORN-Echo: on ACEi, EF <= 40 %, carvedilol vs placebo at 6 mo (metoprolol here)
  cap <- function(reg) {
    o <- ami_run(mod, list(AAR = 0.50, T_PCI = 8, T_ASA = 7.5, T_HEP = 7.5), reg, tend = 24 * 190)
    c(at(o, 24 * 190, "ESV"), at(o, 24 * 190, "EF"), at(o, 24 * 7, "EF"))
  }
  c0 <- cap(list(tic = 7.5, ram = 24)); c1 <- cap(list(tic = 7.5, ram = 24, met_po = 24 * 7))
  add("Remodelling", "CAPRICORN cohort EF at day 7 (%)", c0[3], 33, 25, 42, "entry EF <= 40 %")
  add("Remodelling", "Beta-blocker on ACEi: ESV difference at 6 mo (mL)", c1[1] - c0[1], -9.2, -20, -2, "CAPRICORN-Echo -9.2 mL")
  add("Remodelling", "Beta-blocker on ACEi: EF difference at 6 mo (points)", c1[2] - c0[2], 3.9, 1, 8, "CAPRICORN-Echo +3.9")
  # EMMY: empagliflozin within 72 h, on GDMT, 26 weeks
  em <- function(reg) {
    o <- ami_run(mod, list(T_PCI = 3, T_ASA = 2.5, T_HEP = 2.5), reg, tend = 24 * 185)
    c(at(o, 24 * 185, "NTPROBNP"), at(o, 24 * 185, "EF"))
  }
  g0 <- em(list(tic = 2.5, met_po = 24, ram = 24)); g1 <- em(list(tic = 2.5, met_po = 24, ram = 24, emp = 48))
  add("Remodelling", "Empagliflozin: NT-proBNP at 26 wk relative to placebo (%)", 100 * (g1[1] / g0[1] - 1), -15, -30, -5, "EMMY -15 %")
  add("Remodelling", "Empagliflozin: EF difference at 26 wk (points)", g1[2] - g0[2], 1.5, 0, 3.5, "EMMY +1.5")

  # 7. virtual populations: lysis patency, reocclusion, remodelling prevalence
  vp <- ami_vpop(n, seed = 11)
  tg <- c(seq(0, 72, 0.25), seq(78, 24 * 7, 6))
  ly <- function(reg, tnk = 40, p2 = list()) ami_pop_summary(ami_run_pop(mod, vp, c(list(T_ASA = 1.4, T_HEP = 1.4), p2), reg,
                                                tend = 24 * 7, tgrid = tg, tnk_mg = tnk), 24 * 7)
  lyA <- ly(list(lyt = 1.5)); lyB <- ly(list(lyt = 1.5, tic = 1.4), p2 = list(TIC_EMAX = 0.50)); ly30 <- ly(list(lyt = 1.5), tnk = 30)
  add("Fibrinolysis", "TNK 40 mg + ASA + heparin: TIMI-3 at 90 min (%)", 100 * mean(lyA$TIMI3_90), 62.8, 50, 75, "TIMI 10B 62.8 %")
  add("Fibrinolysis", "TNK 30 mg: TIMI-3 at 90 min (%)", 100 * mean(ly30$TIMI3_90), 54.3, 40, 62, "TIMI 10B 54.3 %")
  add("Fibrinolysis", "Lysis + ASA + heparin: occluded IRA at day 3 (%)", 100 * mean(lyA$OCC_72), 21.7, 12, 32, "CLARITY placebo 21.7 % (composite)")
  add("Fibrinolysis", "Lysis + clopidogrel-strength P2Y12 inhibitor (IPA ~40 %): occluded IRA at day 3 (%)", 100 * mean(lyB$OCC_72), 15.0, 6, 20, "CLARITY clopidogrel 15.0 %")
  vpr <- ami_vpop(n, seed = 12, aar_mean = 0.30, aar_sd = 0.10)
  idr <- vpr; idr$T_PCI <- pmax(1.0, rlnorm(n, log(3.2), 0.5)); idr$T_ASA <- idr$T_PCI - 0.5; idr$T_HEP <- idr$T_PCI - 0.5
  pr <- ami_pop_summary(ami_run_pop(mod, idr, list(), list(tic = 1.0, ram = 24, met_po = 24), tend = 24 * 180,
                                    tgrid = c(seq(0, 96, 0.5), seq(102, 24 * 180, 24))), 24 * 180)
  add("Remodelling", "Primary PCI cohort: LV dilation > 20 % at 6 mo (%)", 100 * mean(pr$EDV_end / pr$EDV_d3 > 1.2), 30, 15, 40, "Bolognese 2002 30 %")
  add("Remodelling", "Primary PCI cohort: mean IS (% LV)", mean(pr$IS), 18, 12, 24, "CMR trials 15-20 %")
  add("Remodelling", "Primary PCI cohort: MVO detectable (> 0.3 % LV, ~0.5 g) (%)", 100 * mean(pr$MVO > 0.3), 57, 40, 75, "de Waha 2017 56.9 %")
  add("Remodelling", "Primary PCI cohort: median MVO (% LV)", median(pr$MVO), 0.47, 0.1, 1.5, "de Waha 2017 median 0.47 (IQR 0-2.54)")

  # 8. PK
  pk <- ami_run(mod, list(T_OCC = 1e6), list(lyt = 0, tic = 0, met_iv = 0), tend = 48, tgrid = seq(0, 48, 0.05))
  add("PK", "Tenecteplase concentration at 30 min after 40 mg (ug/mL)", at(pk, 0.5, "C_TNK") / 1000, 3.5, 2, 6, "Tanswell 2002 (Cmax ~ 10 ug/mL, alpha t1/2 20-24 min)")
  add("PK", "Ticagrelor Cmax after 180 mg (ng/mL)", max(pk$C_TIC), 700, 450, 1100, "Teng 2010")
  add("PK", "Ticagrelor platelet inhibition at 2 h (%)", at(pk, 2, "IPA"), 88, 75, 95, "ONSET/OFFSET 88 %")
  ss <- ami_run(mod, list(T_OCC = 1e6), list(emp = 0, colc = 0, epl = 0, ank = 0), tend = 24 * 40, tgrid = seq(0, 24 * 40, 0.25))
  add("PK", "Empagliflozin 10 mg Cmax at steady state (nmol/L)", max(ss$C_EMP[ss$time > 24 * 10]), 259, 180, 340, "label 259 nmol/L")
  add("PK", "Colchicine 0.5 mg/day trough at steady state (ng/mL)", min(ss$C_COL[ss$time > 24 * 10 & ss$time < 24 * 13]), 0.8, 0.4, 1.5, "label ~0.5-1 ng/mL")
  add("PK", "Anakinra 100 mg SC Cmax (ug/mL)", max(ss$C_ANK[ss$time < 24]) / 1000, 0.7, 0.4, 1.2, "label 0.65-1.0 ug/mL")

  res <- do.call(rbind, rows)
  if (write) write.csv(res, out, row.names = FALSE)
  if (verbose) {
    print(res[, c("group", "what", "model", "target", "lo", "hi", "pass")], row.names = FALSE)
    cat(sprintf("\n%d / %d targets within range\n", sum(res$pass), nrow(res)))
  }
  invisible(res)
}

if (sys.nframe() == 0L && !interactive()) {
  mod <- ami_load()
  ami_validate(mod)
}
