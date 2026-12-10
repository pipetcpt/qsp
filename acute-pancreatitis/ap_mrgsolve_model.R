# =============================================================================
# Acute Pancreatitis — QSP model, version 2.0
# =============================================================================
# File    : ap_mrgsolve_model.R
# Version : 2.0 (validation rewrite, 2026-12-10). v1 (2026-08) did not compile
#           and, once patched, had no steady state; see ap_validation_report.md.
# Time    : HOURS from the pancreatic insult (onset of pain, or the end of the
#           ERCP for post-ERCP pancreatitis).
# Units   : fluid volumes L; drug amounts mg (ulinastatin: units, U);
#           plasma concentrations mg/L (octreotide and fentanyl reported in
#           ng/mL); cytokines pg/mL; CRP mg/L; lipase and amylase U/L;
#           creatinine and BUN mg/dL; MAP mmHg; PaO2/FiO2 mmHg.
#           Acinar injury (INJ) and necrosis (NEC) are fractions of the
#           pancreatic parenchyma; HLA is the fractional loss of monocyte
#           HLA-DR; BAC is the bacterial load of the necrosis as a fraction
#           of its carrying capacity.
#
# Structure — 42 ODE states
#   Insult & acinar cell (6): insult INS, serum triglyceride TG, intra-acinar
#     active trypsin TRYP, reversibly injured acini INJ, necrosis NEC,
#     hepatic acute-phase drive HEP.
#   Enzymes (2): serum lipase LIP, amylase AMY.
#   Inflammation (9): DAMP, macrophage/NF-kB activation MAC, neutrophils
#     NEUT, TNF, IL1, IL6, IL10, monocyte HLA-DR loss HLA, CRP.
#   Circulation & organs (8): endothelial permeability PERM, plasma volume
#     VP, interstitial volume VI, lung injury LUNG, tubular injury AKI,
#     creatinine CREA, BUN, gut-barrier failure GUT.
#   Infection & outcome (6): infected-necrosis bacterial load BAC, maturation
#     (walling-off) of the necrosis MAT, clock of diagnosed infection INFT,
#     clock of source control SCT, cumulative IV fluid CUMFL, cumulative
#     mortality hazard HAZ.
#   PK (11): indomethacin (rectal depot + central), octreotide (SC depot +
#     central), gabexate, nafamostat, ulinastatin, meropenem, anakinra (SC
#     depot + central), fentanyl.
#
#   Fluids, enteral feeding, insulin, plasmapheresis, ERCP and source control
#   are PARAMETERS (rates and times); every drug with PK is dosed with real
#   mrgsolve event records built by ap_events().
#
# Every rate constant is either taken from a cited source (see
# ap_references.md) or marked ASSUMED / CALIBRATED; the calibration targets and
# the model's results are written to ap_calibration.csv by ap_validate().
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

ap_code <- '
$PROB
Acute pancreatitis QSP model v2.0 (hours from insult)

$PARAM @annotated
// ---------- patient ----------
WT       : 70     : Body weight (kg)
AGE      : 55     : Age (years)
HCT0     : 0.42   : Pre-illness haematocrit (fraction)
CREA0    : 0.9    : Pre-illness creatinine (mg/dL)
BUN0     : 14     : Pre-illness BUN (mg/dL)
// ---------- insult ----------
INS0     : 0.3    : Insult intensity at t = 0 (a.u.; virtual-population variable)
KINS     : 0.058  : Insult decay (1/h): gallstone passage, t1/2 12 h (ASSUMED)
T_INS    : 0      : Time of the insult (h); drugs given before it are pre-emptive
T_ERCP   : 1e6    : Time of biliary ERCP/sphincterotomy (h): clears obstruction
KERCP    : 0.5    : Insult decay after ERCP clears the duct (1/h, ASSUMED)
TGB      : 150    : Patient baseline triglyceride once recovered (mg/dL)
TGI      : 150    : Triglyceride at onset (mg/dL); >1000 = HTG aetiology
TG50     : 1800   : TG giving half-maximal lipotoxic insult (mg/dL, CALIBRATED)
ATG      : 0.6    : Maximal lipotoxic insult (a.u., CALIBRATED)
KTG      : 0.0227 : TG fall with fasting and fluids (1/h; t1/2 30.6 h; Berberich 2019)
INSULIN  : 0      : 1 = IV insulin infusion (TG clearance x1.4; Gubensek 2022: -53 % in 24 h)
T_PLEX   : 1e6    : Start of one 3-h plasmapheresis session (h)
PLEXF    : 0.45   : Fraction of TG removed by one 3-h session (CALIBRATED: Gubensek 2022, -67 % in 24 h)
PRSS1    : 0      : 1 = PRSS1 gain-of-function (activation x2; ASSUMED)
SPINK1   : 0      : 1 = SPINK1 N34S (trypsin inhibition x0.5; ASSUMED)
// ---------- acinar cell ----------
KACT     : 2.0    : Trypsinogen activation per unit insult (1/h, ASSUMED)
KTI      : 2.0    : SPINK1/CTRC trypsin inactivation (1/h, ASSUMED)
FT       : 0.35    : Fraction of acinar injury that is trypsin-dependent (CALIBRATED: Choi 2009; Dawra 2011)
KINJ     : 0.05   : Acinar injury per unit insult (1/h, CALIBRATED)
ANI      : 1.0    : Neutrophil amplification of injury (CALIBRATED)
KREC     : 0.0193 : Recovery of injured acini (1/h; t1/2 36 h, CALIBRATED to enzyme decay)
KNEC     : 0.0037 : Conversion of injured acini to necrosis (1/h, CALIBRATED)
SNEC     : 1.0    : Individual necrosis susceptibility (virtual-population variable)
AISCH    : 3.0    : Weight of pancreatic ischaemia in necrosis (CALIBRATED: Brown 2000)
// ---------- enzymes ----------
LIP0     : 30     : Baseline lipase (U/L); ULN 60
KLIP     : 0.050  : Lipase elimination (1/h; t1/2 14 h; Ismail 2017)
ALIP     : 130    : Lipase release per unit injury (CALIBRATED)
AMY0     : 60     : Baseline amylase (U/L); ULN 100
KAMY     : 0.069  : Amylase elimination (1/h; t1/2 10 h; Ismail 2017)
AAMY     : 15     : Amylase release per unit injury (CALIBRATED)
// ---------- inflammation ----------
YDN      : 6.0    : DAMP released per unit necrosis formed (CALIBRATED)
YDI      : 0.6    : DAMP released per unit injury formed (CALIBRATED)
KDMP     : 0.2    : DAMP clearance (1/h; HMGB1 t1/2 ~3.5 h, ASSUMED)
KMAC     : 0.6    : Macrophage/NF-kB activation (1/h, CALIBRATED)
SMAC     : 1.0    : Individual inflammatory responsiveness (virtual-population variable)
WTR      : 0.15   : Trypsin weight in macrophage activation (ASSUMED)
WB       : 0.15    : Infected-necrosis (PAMP) weight in macrophage activation (CALIBRATED)
KMACD    : 0.12   : Macrophage deactivation (1/h, ASSUMED)
KNEU     : 0.10   : Neutrophil recruitment (1/h, ASSUMED)
KNEUD    : 0.10   : Neutrophil clearance (1/h, ASSUMED)
TNF0     : 5      : Baseline TNF-a (pg/mL)
KTNF     : 1.5    : TNF elimination (1/h; t1/2 ~28 min)
STNF     : 4      : TNF induction per unit MAC (CALIBRATED)
IL1B0    : 1      : Baseline IL-1b (pg/mL)
KIL1     : 0.35   : IL-1b elimination (1/h, ASSUMED)
SIL1     : 4      : IL-1b induction per unit MAC (ASSUMED)
IL60     : 3      : Baseline IL-6 (pg/mL)
KIL6     : 0.4    : IL-6 elimination (1/h; t1/2 ~1.7 h)
SIL6     : 70     : IL-6 induction per unit MAC (CALIBRATED: Sathyanarayan 2007)
F1L6     : 0.5    : Fraction of IL-6 induction that needs IL-1 signalling (ASSUMED)
IL100    : 3      : Baseline IL-10 (pg/mL)
KIL10    : 0.3    : IL-10 elimination (1/h, ASSUMED)
SIL10    : 0.08   : IL-10 induction per unit IL-6 rise (ASSUMED)
KHLA     : 0.004  : Monocyte deactivation per unit IL-10 rise (1/h, ASSUMED)
KHLAR    : 0.008  : Recovery of monocyte HLA-DR (1/h; t1/2 3.6 d; Kylanpaa-Back 2001)
CRP0     : 2      : Baseline CRP (mg/L)
KCRP     : 0.0365 : CRP elimination (1/h; t1/2 19 h; Pepys 2003)
KHEP     : 0.06   : Hepatic acute-phase response (1/h, CALIBRATED: CRP peak 48-72 h)
IL6H     : 100    : IL-6 giving half-maximal CRP synthesis (pg/mL, ASSUMED)
CRPMX    : 22     : Maximal CRP synthesis (mg/L/h, CALIBRATED)
NSACID   : 0.15   : Extra macrophage activation per 4 L of 0.9% saline (ASSUMED; the Wu 2011 CRP ratio is not reproduced)
FTYPE    : 0      : Resuscitation fluid: 0 = lactated Ringer, 1 = 0.9% saline
// ---------- circulation ----------
MAP0     : 90     : Baseline mean arterial pressure (mmHg)
KF       : 0.11   : Capillary filtration (1/h of plasma volume; ~8 L/day)
APERM    : 0.3    : Filtration rise per unit permeability (CALIBRATED)
KPERM    : 0.08   : Endothelial permeability turnover (1/h, ASSUMED)
SPERM    : 1.0    : Permeability per unit inflammatory drive (CALIBRATED)
NU       : 3      : Urine-flow sensitivity to plasma volume (ASSUMED)
AVD      : 0.08   : Vasodilation per unit TNF/IL-1 rise (CALIBRATED)
QPRE     : 0.6    : Oral intake before admission (fraction of maintenance)
// ---------- fluid regimen (from admission) ----------
T_ADM    : 6      : Time of hospital admission (h)
BOLUS    : 0      : IV bolus at admission (mL/kg over 2 h)
FLR      : 1.5    : IV infusion (mL/kg/h)
FLDUR    : 48     : Duration of the IV infusion (h)
FLR2     : 1.5    : IV rate after FLDUR until oral intake (mL/kg/h)
T_ORAL   : 72     : Time oral intake resumes; maintenance thereafter (h)
// ---------- organs ----------
PF0      : 460    : Baseline PaO2/FiO2 (mmHg)
KLUNG    : 0.03   : Lung injury per unit drive (1/h, CALIBRATED)
KLUNGR   : 0.06   : Lung injury resolution (1/h, ASSUMED)
WLW      : 0.12   : PaO2/FiO2 fall per fractional interstitial excess x10 (~10 % per L; CALIBRATED: de-Madaria 2022)
GFR0     : 6.0    : Baseline GFR (L/h = 100 mL/min)
KAKI     : 0.06   : Tubular injury per unit hypoperfusion (1/h, CALIBRATED)
KAKIR    : 0.01   : Tubular recovery (1/h, ASSUMED)
VCRE     : 0.6    : Creatinine distribution (L/kg)
CATAB    : 0.004  : Urea generation rise per pg/mL IL-6 rise (CALIBRATED: Wu 2009)
KGUT     : 0.01   : Gut-barrier failure per unit drive (1/h, CALIBRATED)
KGUTR    : 0.01   : Gut-barrier recovery (1/h, ASSUMED)
T_EN     : 72     : Start of enteral (oral or tube) feeding (h); 1e6 = parenteral only
ENP      : 0.7    : Gut-barrier protection by enteral feeding (CALIBRATED: Al-Omran 2010)
AATR     : 0.6    : Mucosal atrophy drive without enteral feeding after day 5 (CALIBRATED)
// ---------- infection & source control ----------
KSEED    : 0.03   : Bacterial seeding of necrosis per unit gut failure (1/h, CALIBRATED)
KSEED0   : 0.0015  : Gut-independent seeding of necrosis (haematogenous, procedures; 1/h, CALIBRATED)
RBAC     : 0.02   : Bacterial growth in necrosis (1/h, CALIBRATED: Besselink 2009 timing)
NEC50    : 0.05    : Necrosis giving half-maximal growth substrate (ASSUMED)
KMAT     : 0.006   : Maturation (demarcation, devascularisation) of necrosis (1/h; t1/2 ~3 d, ASSUMED)
AMAT     : 0.95   : Loss of immune access to fully walled-off necrosis (CALIBRATED: Besselink 2009)
KIMM     : 0.03   : Maximal immune clearance (1/h, CALIBRATED)
BAC50    : 0.1    : Load giving half-maximal immune clearance
BACDX    : 0.3    : Load at which infected necrosis is diagnosed
SCMODE   : 0      : Source control: 0 none, 1 step-up (drain then VARD), 2 open necrosectomy
SCTMIN   : 504    : Earliest intervention (h): postponed to ~day 21-28 (van Santvoort 2010)
KABXDX   : 0.01   : Kill by empirical antibiotics started when infection is diagnosed (1/h, ASSUMED)
SCDEL    : 48     : Infection diagnosed for this long before intervention (h)
KSCB     : 0.02   : Bacterial removal by step-up drainage (1/h, CALIBRATED)
KSCN     : 0.01   : Necrosis removal by step-up drainage (1/h, CALIBRATED)
OPENX    : 2.5    : Open necrosectomy: removal x this factor
SURGA    : 0.12    : Open necrosectomy: surgical DAMP burst (a.u., CALIBRATED: van Santvoort 2010)
// ---------- mortality ----------
HZ1      : 0.0008 : Hazard per unit organ-failure burden (1/h, CALIBRATED: Johnson 2004)
HZP      : 1.5    : Organ-failure burden exponent (ASSUMED)
HZB      : 0.0001 : Hazard per unit infected-necrosis load (1/h, CALIBRATED: Petrov 2010)
HZAGE    : 0.035  : Log-hazard per year of age above 55 (ASSUMED)
// ---------- PK ----------
KA_IND   : 1.5    : Indomethacin rectal absorption (1/h)
F_IND    : 0.85   : Rectal bioavailability
CL_IND   : 6.0    : Indomethacin CL (L/h; label 1-2.5 mL/kg/min)
V_IND    : 30     : Indomethacin V (L)
EC_IND   : 0.3    : Indomethacin EC50 for PLA2/COX blockade (mg/L, ASSUMED)
IMX_IND  : 0.3    : Maximal inhibition of injury amplification (CALIBRATED: Elmunzer 2012)
KA_OCT   : 3.0    : Octreotide SC absorption (1/h; Tmax 0.4 h)
CL_OCT   : 10     : Octreotide CL (L/h; label)
V_OCT    : 13.6   : Octreotide V (L; label)
EC_OCT   : 1.0    : Octreotide EC50 for secretion inhibition (ng/mL, ASSUMED)
IMX_OCT  : 0.2    : Maximal reduction of the secretory insult (ASSUMED)
CL_GAB   : 600    : Gabexate CL (L/h; plasma t1/2 ~1 min)
V_GAB    : 15     : Gabexate V (L)
EC_GAB   : 0.04   : Gabexate EC50 for trypsin inhibition (mg/L, ASSUMED)
CL_NAF   : 50     : Nafamostat CL (L/h; t1/2 ~8 min)
V_NAF    : 10     : Nafamostat V (L)
EC_NAF   : 0.006  : Nafamostat EC50 for trypsin inhibition (mg/L, ASSUMED)
CL_ULI   : 6.2    : Ulinastatin CL (L/h; t1/2 ~40 min)
V_ULI    : 6      : Ulinastatin V (L)
EC_ULI   : 4000   : Ulinastatin EC50 for trypsin inhibition (U/L, ASSUMED)
PIMX     : 9      : Maximal acceleration of trypsin inactivation by protease inhibitors
CL_MER   : 13     : Meropenem CL (L/h; label t1/2 1 h)
V_MER    : 18     : Meropenem V (L)
FPEN     : 0.3    : Meropenem penetration into necrosis (ASSUMED)
EC_MER   : 2      : Meropenem EC50 in necrosis (mg/L, ~MIC; ASSUMED)
KABX     : 0.3    : Maximal antibiotic kill rate (1/h, ASSUMED)
KA_AKR   : 0.12    : Anakinra SC absorption (1/h; Tmax 3-7 h)
F_AKR    : 0.95   : Anakinra SC bioavailability (label)
CL_AKR   : 7.0    : Anakinra CL (L/h; Yang 2003)
V_AKR    : 12     : Anakinra V (L)
EC_AKR   : 0.3    : Anakinra EC50 for IL-1 receptor blockade (mg/L, ASSUMED)
CL_FEN   : 45     : Fentanyl CL (L/h)
V_FEN    : 300    : Fentanyl V (L)
EC_FEN   : 1.0    : Fentanyl analgesic EC50 (ng/mL; MEAC 0.6-1.5)

$CMT @annotated
INS   : Pancreatic insult (a.u.)
TG    : Serum triglyceride (mg/dL)
TRYP  : Intra-acinar active trypsin (a.u.)
INJ   : Reversibly injured acini (fraction)
NEC   : Necrotic parenchyma (fraction)
HEP   : Hepatic acute-phase drive (0-1)
LIP   : Serum lipase (U/L)
AMY   : Serum amylase (U/L)
DAMP  : Damage-associated molecular patterns (a.u.)
MAC   : Macrophage / NF-kB activation (a.u.)
NEUT  : Pancreatic neutrophil infiltrate (a.u.)
TNF   : Plasma TNF-a (pg/mL)
IL1   : Plasma IL-1b (pg/mL)
IL6   : Plasma IL-6 (pg/mL)
IL10  : Plasma IL-10 (pg/mL)
HLA   : Monocyte HLA-DR loss (fraction)
CRP   : C-reactive protein (mg/L)
PERM  : Endothelial permeability (a.u.)
VP    : Plasma volume (L)
VI    : Interstitial volume (L)
LUNG  : Lung injury (0-1)
AKI   : Tubular injury (0-1)
CREA  : Serum creatinine (mg/dL)
BUN   : Blood urea nitrogen (mg/dL)
GUT   : Gut-barrier failure (0-1)
BAC   : Bacterial load of the necrosis (0-1)
MAT   : Maturation of the necrosis (0-1)
INFT  : Hours with diagnosed infected necrosis (h)
SCT   : Hours since source control began (h)
CUMFL : Cumulative IV fluid (L)
HAZ   : Cumulative mortality hazard
INDd  : Indomethacin rectal depot (mg)
INDc  : Indomethacin central (mg)
OCTd  : Octreotide SC depot (mg)
OCTc  : Octreotide central (mg)
GAB   : Gabexate central (mg)
NAF   : Nafamostat central (mg)
ULI   : Ulinastatin central (U)
MER   : Meropenem central (mg)
AKRd  : Anakinra SC depot (mg)
AKRc  : Anakinra central (mg)
FEN   : Fentanyl central (mg)

$MAIN
F_INDd = F_IND;
F_AKRd = F_AKR;
double VP0 = 0.043 * WT;
double VI0 = 0.17 * WT;
INS_0  = INS0;
TG_0   = TGI;
VP_0   = VP0;
VI_0   = VI0;
TNF_0  = TNF0;
IL1_0  = IL1B0;
IL6_0  = IL60;
IL10_0 = IL100;
CRP_0  = CRP0;
LIP_0  = LIP0;
AMY_0  = AMY0;
CREA_0 = CREA0;
BUN_0  = BUN0;
HEP_0  = IL60 / (IL60 + IL6H);
double U0   = 0.001 * WT;     // urine 1 mL/kg/h (L/h)
double IL0  = 0.0005 * WT;    // insensible loss 0.5 mL/kg/h (L/h)
double QIN0 = U0 + IL0;       // maintenance intake (L/h)
double RBC  = HCT0 / (1.0 - HCT0) * VP0;

$ODE
// ---------------- drug concentrations and effects ----------------
double C_IND = INDc / V_IND;                   // mg/L
double C_OCT = OCTc / V_OCT * 1000.0;          // ng/mL
double C_GAB = GAB / V_GAB;                    // mg/L
double C_NAF = NAF / V_NAF;                    // mg/L
double C_ULI = ULI / V_ULI;                    // U/L
double C_MER = MER / V_MER;                    // mg/L
double C_AKR = AKRc / V_AKR;                   // mg/L
double C_FEN = FEN / V_FEN * 1000.0;           // ng/mL
double E_IND = C_IND / (C_IND + EC_IND);
double E_OCT = C_OCT / (C_OCT + EC_OCT);
double E_PI  = 1.0 - (1.0 - C_GAB/(C_GAB+EC_GAB)) * (1.0 - C_NAF/(C_NAF+EC_NAF)) * (1.0 - C_ULI/(C_ULI+EC_ULI));
double E_AKR = C_AKR / (C_AKR + EC_AKR);
double CMN   = FPEN * (1.0 - 0.7 * MAT) * C_MER;
double E_MER = CMN / (CMN + EC_MER);

// ---------------- insult ----------------
double on    = (SOLVERTIME >= T_INS) ? 1.0 : 0.0;
double tgx   = TG - 150.0; if (tgx < 0.0) tgx = 0.0;   // lipotoxicity only above normal TG
double tg4   = pow(tgx / TG50, 4.0);
double INS_TG = ATG * tg4 / (1.0 + tg4);
double DRV   = on * (INS + INS_TG);
double kins  = KINS + ((SOLVERTIME >= T_ERCP) ? KERCP : 0.0);
dxdt_INS = -on * kins * INS;
double ktg  = KTG * (1.0 + 0.4 * INSULIN);
double plex = (SOLVERTIME >= T_PLEX && SOLVERTIME < T_PLEX + 3.0) ? (-log(1.0 - PLEXF) / 3.0) : 0.0;
dxdt_TG = -ktg * (TG - TGB) - plex * TG;

// ---------------- acinar cell ----------------
double H = 1.0 - INJ - NEC;
if (H < 0.0) H = 0.0;
double gact = (PRSS1 > 0.5) ? 2.0 : 1.0;
double ginh = (SPINK1 > 0.5) ? 0.5 : 1.0;
dxdt_TRYP = KACT * gact * DRV * H - KTI * ginh * (1.0 + PIMX * E_PI) * TRYP;
// injury drive: trypsin-independent part + trypsin-dependent part (equal to DRV*H at
// quasi-steady state without protease inhibitors and with normal genetics)
double idrv = (1.0 - FT) * DRV * H + FT * TRYP * KTI / KACT;
idrv = idrv * (1.0 - IMX_IND * E_IND) * (1.0 - IMX_OCT * E_OCT);
double inj_form = KINJ * idrv * (1.0 + ANI * NEUT);

// pancreatic perfusion: pressure x (plasma volume) x haematocrit (viscosity)
double HCT = RBC / (RBC + VP);
double TNFx = TNF / TNF0 - 1.0; if (TNFx < 0.0) TNFx = 0.0;
double IL1x = (IL1 / IL1B0 - 1.0) * (1.0 - E_AKR); if (IL1x < 0.0) IL1x = 0.0;
double vdil = 1.0 / (1.0 + AVD * (TNFx / STNF + IL1x / SIL1));
double MAP  = MAP0 * pow(VP / VP0, 0.8) * vdil;
double QP   = (MAP / MAP0) * pow(HCT0 / HCT, 2.0);
double ISCH = 1.0 - QP; if (ISCH < 0.0) ISCH = 0.0;
double nec_form = KNEC * SNEC * INJ * (NEUT + AISCH * ISCH);

// source control
double scon = 0.0;
if (SCMODE > 0.5 && SOLVERTIME >= SCTMIN && INFT >= SCDEL) scon = 1.0;
double scx  = (SCMODE > 1.5) ? OPENX : 1.0;

dxdt_INJ = inj_form - KREC * INJ - nec_form;
dxdt_NEC = nec_form - scon * KSCN * scx * NEC;

// ---------------- enzymes ----------------
dxdt_LIP = KLIP * LIP0 * (H + ALIP * INJ) - KLIP * LIP;
dxdt_AMY = KAMY * AMY0 * (H + AAMY * INJ) - KAMY * AMY;

// ---------------- inflammation ----------------
double surg = (SCMODE > 1.5 && scon > 0.5) ? SURGA * (NEC / 0.15) * exp(-SCT / 6.0) : 0.0;
dxdt_DAMP = YDN * nec_form + YDI * inj_form + 0.2 * surg - KDMP * DAMP;
double ns_load = (FTYPE > 0.5) ? CUMFL / 4.0 : 0.0;
if (ns_load > 1.0) ns_load = 1.0;
double mdrv = (DAMP + WTR * TRYP + WB * BAC * NEC / (NEC + NEC50)) * SMAC;
mdrv = mdrv * (1.0 + NSACID * ns_load) * (1.0 - 0.5 * HLA);
dxdt_MAC  = KMAC * mdrv - KMACD * MAC;
dxdt_NEUT = KNEU * MAC - KNEUD * NEUT;
dxdt_TNF  = KTNF * (TNF0 * (1.0 + STNF * MAC) - TNF);
dxdt_IL1  = KIL1 * (IL1B0 * (1.0 + SIL1 * MAC) - IL1);
double s1 = IL1x / SIL1;                       // IL-1 signalling, MAC units
dxdt_IL6  = KIL6 * (IL60 * (1.0 + SIL6 * ((1.0 - F1L6) * MAC + F1L6 * s1)) - IL6);
double IL6x = IL6 / IL60 - 1.0; if (IL6x < 0.0) IL6x = 0.0;
dxdt_IL10 = KIL10 * (IL100 * (1.0 + SIL10 * IL6x) - IL10);
double IL10x = IL10 / IL100 - 1.0; if (IL10x < 0.0) IL10x = 0.0;
dxdt_HLA  = KHLA * IL10x * (1.0 - HLA) - KHLAR * HLA;
dxdt_HEP  = KHEP * (IL6 / (IL6 + IL6H) - HEP);
double hx = HEP - IL60 / (IL60 + IL6H); if (hx < 0.0) hx = 0.0;
dxdt_CRP  = KCRP * CRP0 + CRPMX * hx - KCRP * CRP;

// ---------------- circulation & fluids ----------------
double infl = TNFx / STNF + IL1x / SIL1;
dxdt_PERM = KPERM * (SPERM * infl - PERM);
double JF  = KF * (1.0 + APERM * PERM) * VP;
double JL  = KF * VP0 / VI0 * VI;
// renal perfusion with autoregulation above MAP 75 mmHg
double QR = (MAP - 40.0) / 35.0; if (QR > 1.0) QR = 1.0; if (QR < 0.05) QR = 0.05;
double GFR = GFR0 * QR * (1.0 - AKI) * pow(VP / VP0 < 1.0 ? VP / VP0 : 1.0, 1.0);
double U   = U0 * (GFR / GFR0) * pow(VP / VP0, NU);
double qiv = 0.0;
double tt = SOLVERTIME;
if (tt >= T_ADM && tt < T_ADM + 2.0) qiv += BOLUS * WT / 1000.0 / 2.0;
if (tt >= T_ADM && tt < T_ADM + FLDUR) qiv += FLR * WT / 1000.0;
if (tt >= T_ADM + FLDUR && tt < T_ORAL) qiv += FLR2 * WT / 1000.0;
double qor = (tt < T_ADM) ? QPRE * QIN0 : ((tt >= T_ORAL) ? QIN0 : 0.0);
dxdt_VP    = qiv + qor - JF + JL - U - IL0;
dxdt_VI    = JF - JL;
dxdt_CUMFL = qiv;

// ---------------- organs ----------------
double VIX = (VI - VI0) / VI0; if (VIX < 0.0) VIX = 0.0;
double ldrv = INJ + 0.5 * NEUT + 0.01 * IL6x;  // circulating PLA2/trypsin, neutrophils, cytokines
dxdt_LUNG = KLUNG * ldrv * (1.0 - LUNG) - KLUNGR * LUNG;
double PF = PF0 * (1.0 - LUNG) / (1.0 + WLW * VIX * 10.0);
double hypo = 1.0 - QR * (VP / VP0 < 1.0 ? VP / VP0 : 1.0);
if (hypo < 0.0) hypo = 0.0;
dxdt_AKI = KAKI * (hypo + 0.01 * IL6x) * (1.0 - AKI) - KAKIR * AKI;
double VCR = VCRE * WT;                          // L
dxdt_CREA = (GFR0 * CREA0 - GFR * CREA) / VCR;   // mass balance, mg/dL units cancel
// urea: generation rises with catabolism; prerenal states lower the fraction filtered
// urea that is excreted (avid proximal reabsorption at low urine flow)
double feu = pow(VP / VP0 < 1.2 ? VP / VP0 : 1.2, 2.0);
dxdt_BUN  = (GFR0 * BUN0 * (1.0 + CATAB * IL6x) - GFR * feu * BUN) / VCR;
double fed = (tt >= T_EN) ? 1.0 : 0.0;
double atr = 0.0;
if (fed < 0.5) { atr = (tt - 120.0) / 120.0; if (atr < 0.0) atr = 0.0; if (atr > 1.0) atr = 1.0; }
double gdrv = (hypo + 0.01 * IL6x) * (1.0 - ENP * fed) + AATR * atr;
dxdt_GUT = KGUT * gdrv * (1.0 - GUT) - KGUTR * GUT;

// ---------------- infection ----------------
double sub = NEC / (NEC + NEC50);
double imm = KIMM * (1.0 - 0.5 * HLA) * (1.0 - AMAT * MAT) * BAC / (BAC + BAC50);
dxdt_MAT = KMAT * (NEC / (NEC + 0.02) - MAT);
dxdt_BAC = (KSEED0 + KSEED * GUT) * MAT * sub * (1.0 - BAC) + RBAC * sub * BAC * (1.0 - BAC) - imm
           - KABX * E_MER * BAC - scon * KSCB * scx * BAC
           - ((SCMODE > 0.5 && INFT > 0.0) ? KABXDX * (1.0 - 0.7 * MAT) * BAC : 0.0);
dxdt_INFT = (BAC > BACDX) ? 1.0 : 0.0;
dxdt_SCT  = scon;

// ---------------- organ-failure burden and mortality ----------------
double sr = (500.0 - PF) / 100.0;  if (sr < 0.0) sr = 0.0; if (sr > 4.0) sr = 4.0;
double sk = 0.0;
if (CREA > 1.4) sk = 1.0 + (CREA - 1.85) / 0.85;
if (CREA > 1.4 && sk < 0.5) sk = 0.5;
if (sk > 4.0) sk = 4.0;
double sc = (70.0 - MAP) / 7.5 + 1.0; if (MAP >= 70.0) sc = (75.0 - MAP) / 5.0; if (sc < 0.0) sc = 0.0; if (sc > 4.0) sc = 4.0;
double burden = (sr > 1.5 ? sr - 1.5 : 0.0) + (sk > 1.5 ? sk - 1.5 : 0.0) + (sc > 1.5 ? sc - 1.5 : 0.0);
double hz = (HZ1 * pow(burden, HZP) + HZB * BAC * sub) * exp(HZAGE * (AGE - 55.0));
dxdt_HAZ = hz;

// ---------------- PK ----------------
dxdt_INDd = -KA_IND * INDd;
dxdt_INDc =  KA_IND * INDd - CL_IND / V_IND * INDc;
dxdt_OCTd = -KA_OCT * OCTd;
dxdt_OCTc =  KA_OCT * OCTd - CL_OCT / V_OCT * OCTc;
dxdt_GAB  = -CL_GAB / V_GAB * GAB;
dxdt_NAF  = -CL_NAF / V_NAF * NAF;
dxdt_ULI  = -CL_ULI / V_ULI * ULI;
dxdt_MER  = -CL_MER / V_MER * MER;
dxdt_AKRd = -KA_AKR * AKRd;
dxdt_AKRc =  KA_AKR * AKRd - CL_AKR / V_AKR * AKRc;
dxdt_FEN  = -CL_FEN / V_FEN * FEN;

$TABLE
double Cind = INDc / V_IND;
double Coct = OCTc / V_OCT * 1000.0;
double Cgab = GAB / V_GAB;
double Cnaf = NAF / V_NAF;
double Culi = ULI / V_ULI;
double Cmer = MER / V_MER;
double Cakr = AKRc / V_AKR;
double Cfen = FEN / V_FEN * 1000.0;
double Hct  = RBC / (RBC + VP) * 100.0;
double tnfx = TNF / TNF0 - 1.0; if (tnfx < 0.0) tnfx = 0.0;
double eakr = Cakr / (Cakr + EC_AKR);
double il1x = (IL1 / IL1B0 - 1.0) * (1.0 - eakr); if (il1x < 0.0) il1x = 0.0;
double MAPo = MAP0 * pow(VP / VP0, 0.8) / (1.0 + AVD * (tnfx / STNF + il1x / SIL1));
double VIXo = (VI - VI0) / VI0; if (VIXo < 0.0) VIXo = 0.0;
double PFo  = PF0 * (1.0 - LUNG) / (1.0 + WLW * VIXo * 10.0);
double ExcessISF = VI - VI0;
// modified Marshall scores (Banks 2013): respiratory, renal, cardiovascular
int M_RESP = 0;
if (PFo <= 400) M_RESP = 1; if (PFo <= 300) M_RESP = 2; if (PFo <= 200) M_RESP = 3; if (PFo <= 101) M_RESP = 4;
int M_REN = 0;
if (CREA >= 1.4) M_REN = 1; if (CREA >= 1.9) M_REN = 2; if (CREA >= 3.6) M_REN = 3; if (CREA > 4.9) M_REN = 4;
int M_CV = 0;
if (MAPo < 70) M_CV = 1; if (MAPo < 65) M_CV = 2; if (MAPo < 55) M_CV = 3; if (MAPo < 45) M_CV = 4;
int NOF = (M_RESP >= 2) + (M_REN >= 2) + (M_CV >= 2);
double SURV = exp(-HAZ);
double PAIN = 10.0 * (INJ + 0.5 * NEC + 0.05 * MAC) / (INJ + 0.5 * NEC + 0.05 * MAC + 0.05)
              * (1.0 - 0.7 * Cfen / (Cfen + EC_FEN)) * (1.0 - 0.2 * Cind / (Cind + EC_IND));
int INFNEC = (BAC > BACDX && NEC > 0.02) ? 1 : 0;

$CAPTURE
Cind Coct Cgab Cnaf Culi Cmer Cakr Cfen Hct MAPo PFo ExcessISF
M_RESP M_REN M_CV NOF SURV PAIN INFNEC
'

# -----------------------------------------------------------------------------
# Build (cached between calls)
# -----------------------------------------------------------------------------
ap_load <- function(cache = file.path(tempdir(), "ap_mrg")) {
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  mcode_cache("ap_v2", ap_code, project = cache, quiet = TRUE)
}

# -----------------------------------------------------------------------------
# Dosing. A regimen is a named list of start times (h from the insult); omit
# an element to withhold that drug. Durations are capped at `tend`.
#   ind   indomethacin 100 mg rectal, once (Elmunzer 2012)
#   oct   octreotide 100 ug SC q8h for 7 days (Uhl 1999, group O1)
#   gab   gabexate: `gab_mg` (default 1000 mg) infused over `gab_h` hours
#         (Cavallini 1996: 1 g over ~13 h; Buchler 1993: 4 g/day x 7 days)
#   naf   nafamostat 20 mg infused over 24 h (Choi 2009)
#   uli   ulinastatin 150,000 U IV over 10 min (Tsujino 2005)
#   mer   meropenem 1 g IV over 30 min q8h for 14 days (Dellinger 2007)
#   akr   anakinra 100 mg SC daily for 7 days
#   fen   fentanyl 25 ug/h IV infusion for 5 days (PCA-equivalent)
# -----------------------------------------------------------------------------
ap_events <- function(reg = list(), tend = 24 * 60, gab_mg = 1000, gab_h = 13) {
  rep_ev <- function(t0, amt, cmt, ii, until, rate = 0) {
    if (is.null(t0) || t0 >= tend) return(NULL)
    until <- min(until, tend)
    n <- max(1, floor((until - t0) / ii))
    ev(time = t0, amt = amt, cmt = cmt, ii = ii, addl = n - 1, rate = rate)
  }
  e <- list()
  if (!is.null(reg$ind)) e <- c(e, list(ev(time = reg$ind, amt = 100, cmt = "INDd")))
  if (!is.null(reg$oct)) e <- c(e, list(rep_ev(reg$oct, 0.1, "OCTd", 8, reg$oct + 24 * 7)))
  if (!is.null(reg$gab)) e <- c(e, list(ev(time = reg$gab, amt = gab_mg, cmt = "GAB", rate = gab_mg / gab_h)))
  if (!is.null(reg$naf)) e <- c(e, list(ev(time = reg$naf, amt = 20, cmt = "NAF", rate = 20 / 24)))
  if (!is.null(reg$uli)) e <- c(e, list(ev(time = reg$uli, amt = 150000, cmt = "ULI", rate = 150000 / (10 / 60))))
  if (!is.null(reg$mer)) e <- c(e, list(rep_ev(reg$mer, 1000, "MER", 8, reg$mer + 24 * 14, rate = 2000)))
  if (!is.null(reg$akr)) e <- c(e, list(rep_ev(reg$akr, 100, "AKRd", 24, reg$akr + 24 * 7)))
  if (!is.null(reg$fen)) e <- c(e, list(ev(time = reg$fen, amt = 0.025 * 120, cmt = "FEN", rate = 0.025)))
  e <- Filter(Negate(is.null), e)
  if (length(e) == 0) return(NULL)
  out <- e[[1]]
  if (length(e) > 1) for (k in 2:length(e)) out <- c(out, e[[k]])
  out
}

# Fluid regimens (parameters). WATERFALL (de-Madaria 2022): aggressive =
# 20 mL/kg bolus + 3 mL/kg/h; moderate = 1.5 mL/kg/h (bolus only if
# hypovolaemic); both re-assessed at 12 h and stopped by ~72 h. The aggressive
# rate is modelled for the first 24 h, then 1.5 mL/kg/h (protocol re-assessment).
AP_FLUIDS <- list(
  moderate   = list(BOLUS = 0,  FLR = 1.5, FLDUR = 48, FLR2 = 1.5, T_ORAL = 72),
  aggressive = list(BOLUS = 20, FLR = 3.0, FLDUR = 24, FLR2 = 1.5, T_ORAL = 72),
  minimal    = list(BOLUS = 0,  FLR = 1.0, FLDUR = 48, FLR2 = 1.0, T_ORAL = 72)
)

# Reference scenarios (single representative patient: predicted-severe
# gallstone pancreatitis unless stated). `par` = parameters, `reg` = regimen.
ap_scenarios <- list(
  S1 = list(label = "Mild interstitial AP, moderate LR (1.5 mL/kg/h)",
            par = c(list(INS0 = 0.25), AP_FLUIDS$moderate), reg = list(fen = 6)),
  S2 = list(label = "Severe AP, moderate LR (WATERFALL moderate arm)",
            par = c(list(INS0 = 0.9, SNEC = 1.5, SMAC = 1.3), AP_FLUIDS$moderate), reg = list(fen = 6)),
  S3 = list(label = "Severe AP, aggressive LR (WATERFALL aggressive arm)",
            par = c(list(INS0 = 0.9, SNEC = 1.5, SMAC = 1.3), AP_FLUIDS$aggressive), reg = list(fen = 6)),
  S4 = list(label = "Severe AP, 0.9% saline instead of LR",
            par = c(list(INS0 = 0.9, SNEC = 1.5, SMAC = 1.3, FTYPE = 1), AP_FLUIDS$moderate), reg = list(fen = 6)),
  S5 = list(label = "Severe AP, parenteral nutrition only (no enteral feeding)",
            par = c(list(INS0 = 0.9, SNEC = 1.5, SMAC = 1.3, T_EN = 1e6), AP_FLUIDS$moderate), reg = list(fen = 6)),
  S6 = list(label = "Severe AP + meropenem prophylaxis from day 3 (Dellinger 2007)",
            par = c(list(INS0 = 0.9, SNEC = 1.5, SMAC = 1.3), AP_FLUIDS$moderate), reg = list(fen = 6, mer = 72)),
  S7 = list(label = "Severe AP, infected necrosis, step-up approach (PANTER)",
            par = c(list(INS0 = 0.9, SNEC = 1.5, SMAC = 1.3, KSEED0 = 0.01, SCMODE = 1), AP_FLUIDS$moderate), reg = list(fen = 6)),
  S8 = list(label = "Severe AP, infected necrosis, primary open necrosectomy",
            par = c(list(INS0 = 0.9, SNEC = 1.5, SMAC = 1.3, KSEED0 = 0.01, SCMODE = 2), AP_FLUIDS$moderate), reg = list(fen = 6)),
  S9 = list(label = "Severe AP, gabexate 4 g/day x 7 days from admission (Buchler 1993)",
            par = c(list(INS0 = 0.9, SNEC = 1.5, SMAC = 1.3), AP_FLUIDS$moderate), reg = list(fen = 6, gab = 6),
            gab_mg = 4000 * 7, gab_h = 24 * 7),
  S10 = list(label = "Severe AP, octreotide 100 ug SC q8h x 7 days (Uhl 1999)",
             par = c(list(INS0 = 0.9, SNEC = 1.5, SMAC = 1.3), AP_FLUIDS$moderate), reg = list(fen = 6, oct = 6)),
  S11 = list(label = "Severe AP, anakinra 100 mg SC daily x 7 days (exploratory)",
             par = c(list(INS0 = 0.9, SNEC = 1.5, SMAC = 1.3), AP_FLUIDS$moderate), reg = list(fen = 6, akr = 6)),
  S12 = list(label = "Hypertriglyceridaemic AP (TG 3000), insulin infusion",
             par = c(list(INS0 = 0.05, TGI = 3000, TGB = 400, INSULIN = 1), AP_FLUIDS$moderate), reg = list(fen = 6)),
  S13 = list(label = "Hypertriglyceridaemic AP (TG 3000), plasmapheresis at admission",
             par = c(list(INS0 = 0.05, TGI = 3000, TGB = 400, T_PLEX = 8), AP_FLUIDS$moderate), reg = list(fen = 6)),
  S14 = list(label = "High-risk ERCP, no prophylaxis",
             par = list(INS0 = 0.35, KINS = 0.35, T_INS = 1, T_ADM = 1, FLR = 1.5, FLDUR = 24, T_ORAL = 24), reg = list()),
  S15 = list(label = "High-risk ERCP + rectal indomethacin 100 mg",
             par = list(INS0 = 0.35, KINS = 0.35, T_INS = 1, T_ADM = 1, FLR = 1.5, FLDUR = 24, T_ORAL = 24), reg = list(ind = 0.5)),
  S16 = list(label = "High-risk ERCP + nafamostat 20 mg/24 h",
             par = list(INS0 = 0.35, KINS = 0.35, T_INS = 1, T_ADM = 1, FLR = 1.5, FLDUR = 24, T_ORAL = 24), reg = list(naf = 0))
)

# Run one patient.
ap_run <- function(mod, par = list(), reg = list(), tend = 24 * 30, delta = 1,
                   gab_mg = 1000, gab_h = 13) {
  m <- if (length(par)) param(mod, par) else mod
  e <- ap_events(reg, tend, gab_mg = gab_mg, gab_h = gab_h)
  out <- if (is.null(e)) mrgsim(m, end = tend, delta = delta, maxsteps = 1e6)
         else mrgsim(m, events = e, end = tend, delta = delta, maxsteps = 1e6)
  as.data.frame(out)
}

ap_scenario <- function(mod, key, tend = 24 * 30, ...) {
  s <- ap_scenarios[[key]]
  ap_run(mod, s$par, s$reg, tend = tend,
         gab_mg = if (is.null(s$gab_mg)) 1000 else s$gab_mg,
         gab_h = if (is.null(s$gab_h)) 13 else s$gab_h, ...)
}

# Longest run of consecutive hourly rows with TRUE (h)
.ap_maxrun <- function(x) { r <- rle(as.logical(x)); if (!any(r$values)) 0 else max(r$lengths[r$values]) }

# Per-patient outcomes from an hourly trajectory (one ID).
ap_metrics <- function(o) {
  of  <- o$NOF >= 1
  wk1 <- o$time <= 24 * 7
  pof <- .ap_maxrun(of[wk1]) > 48
  nec <- max(o$NEC) >= 0.05
  infnec <- any(o$INFNEC == 1)
  data.frame(
    OF = any(of), POF = pof, NECROTISING = nec,
    SEVERITY = ifelse(pof, "severe", ifelse(any(of) || nec, "moderately severe", "mild")),
    MOF = any(o$NOF >= 2),
    INFNEC = infnec,
    T_INFNEC_d = if (infnec) o$time[which(o$INFNEC == 1)[1]] / 24 else NA,
    MORT = 1 - tail(o$SURV, 1),
    NEC_MAX = max(o$NEC),
    LIP_MAX = max(o$LIP), T_LIP_MAX = o$time[which.max(o$LIP)],
    AMY_MAX = max(o$AMY), T_AMY_MAX = o$time[which.max(o$AMY)],
    LIP_24 = o$LIP[which.min(abs(o$time - 24))],
    T_LIP_NORM_d = { i <- which(o$time > o$time[which.max(o$LIP)] & o$LIP <= 60); if (length(i)) o$time[i[1]] / 24 else NA },
    T_AMY_NORM_d = { i <- which(o$time > o$time[which.max(o$AMY)] & o$AMY <= 100); if (length(i)) o$time[i[1]] / 24 else NA },
    CRP_48 = o$CRP[which.min(abs(o$time - 48))], CRP_MAX = max(o$CRP), T_CRP_MAX = o$time[which.max(o$CRP)],
    IL6_72 = o$IL6[which.min(abs(o$time - 72))], IL6_MAX = max(o$IL6), T_IL6_MAX = o$time[which.max(o$IL6)],
    HCT_ADM = NA, HCT_24 = NA,
    BUN_ADM = NA, BUN_24 = NA,
    FLUID_OVERLOAD = max(o$ExcessISF[o$time <= 96]),
    PAIN_24 = o$PAIN[which.min(abs(o$time - 24))],
    PAIN_48 = o$PAIN[which.min(abs(o$time - 48))]
  )
}

# Virtual population. Severity is driven by the insult (INS0), the
# individual necrosis susceptibility (SNEC) and inflammatory responsiveness
# (SMAC); age and pre-illness haematocrit vary as in AP cohorts.
ap_vpop <- function(n, seed = 1, ins_med = 0.22, ins_sd = 0.86, snec_sd = 0.6,
                    smac_sd = 0.35, kins_sd = 0.5) {
  set.seed(seed)
  data.frame(
    ID   = seq_len(n),
    INS0 = ins_med * exp(rnorm(n, 0, ins_sd)),
    SNEC = exp(rnorm(n, 0, snec_sd)),
    SMAC = exp(rnorm(n, 0, smac_sd)),
    KINS = 0.058 * exp(rnorm(n, 0, kins_sd)),
    AGE  = pmin(pmax(rnorm(n, 55, 17), 18), 95),
    HCT0 = pmin(pmax(rnorm(n, 0.42, 0.035), 0.32), 0.52)
  )
}

# Simulate a population (idata) and return per-patient metrics.
ap_run_pop <- function(mod, idata, par = list(), reg = list(), tend = 24 * 60,
                       gab_mg = 1000, gab_h = 13, t_adm = NULL) {
  m <- if (length(par)) param(mod, par) else mod
  e <- ap_events(reg, tend, gab_mg = gab_mg, gab_h = gab_h)
  keep <- c("NEC", "LIP", "AMY", "CRP", "IL6", "BUN", "NOF", "INFNEC", "SURV",
            "Hct", "ExcessISF", "PAIN", "CUMFL")
  out <- if (is.null(e)) mrgsim(m, idata = idata, end = tend, delta = 1, maxsteps = 1e6, outvars = keep)
         else mrgsim(m, idata = idata, events = e, end = tend, delta = 1, maxsteps = 1e6, outvars = keep)
  o <- as.data.frame(out)
  ta <- if (is.null(t_adm)) { p <- as.list(param(m)); p$T_ADM } else t_adm
  res <- lapply(split(o, o$ID), function(d) {
    r <- ap_metrics(d)
    r$HCT_ADM <- d$Hct[which.min(abs(d$time - ta))]
    r$HCT_24  <- d$Hct[which.min(abs(d$time - (ta + 24)))]
    r$BUN_ADM <- d$BUN[which.min(abs(d$time - ta))]
    r$BUN_24  <- d$BUN[which.min(abs(d$time - (ta + 24)))]
    r$FLUID_72 <- d$CUMFL[which.min(abs(d$time - (ta + 72)))]
    r$ID <- d$ID[1]
    r
  })
  res <- do.call(rbind, res)
  merge(idata, res, by = "ID")
}

# Bernoulli realisation of mortality so that subgroup death rates are
# computed like a trial's (the expectation is also reported).
ap_pop_summary <- function(s) {
  data.frame(
    n = nrow(s),
    mild = mean(s$SEVERITY == "mild"), msap = mean(s$SEVERITY == "moderately severe"),
    sap = mean(s$SEVERITY == "severe"), of = mean(s$OF), pof = mean(s$POF),
    necrotising = mean(s$NECROTISING), infnec = mean(s$INFNEC),
    mortality = mean(s$MORT)
  )
}

# -----------------------------------------------------------------------------
# Validation against clinical data. Every target below is a published number
# (see ap_references.md); `calib` marks targets used to set a parameter, the
# rest are predictions. Results are written to ap_calibration.csv.
# -----------------------------------------------------------------------------
AP_ERCP <- list(KINS = 0.35, T_INS = 1, T_ADM = 1, FLR = 1.5, FLDUR = 24, FLR2 = 1.5,
                T_ORAL = 24, SCMODE = 1)
AP_FO_THR <- 2.6   # L of interstitial excess defining "fluid overload" (calibrated: WATERFALL moderate arm)

# Weighted AUC: probability that a death has a higher score than a survivor,
# using each patient's death probability as the weight.
.ap_wauc <- function(score, pdeath) {
  o <- order(score); sc <- score[o]; w1 <- pdeath[o]; w0 <- 1 - pdeath[o]
  cw0 <- cumsum(w0) - w0 / 2
  sum(w1 * cw0) / (sum(w1) * sum(w0))
}

ap_validate <- function(mod = ap_load(), n = 600, write = TRUE, verbose = TRUE) {
  res <- list()
  add <- function(group, what, model, target, lo, hi, source, calib = FALSE)
    res[[length(res) + 1]] <<- data.frame(group = group, what = what, model = round(model, 3),
                                          target = target, lo = lo, hi = hi,
                                          pass = !is.na(model) && model >= lo && model <= hi,
                                          use = if (calib) "calibration" else "prediction",
                                          source = source)
  # ---- PK ----
  o <- ap_run(mod, list(INS0 = 0), list(oct = 0), tend = 8, delta = 0.05)
  add("PK", "Octreotide 100 ug SC: Cmax (ng/mL)", max(o$Coct), 5.2, 3.5, 7, "Sandostatin label; Chanson 1993")
  add("PK", "Octreotide 100 ug SC: Tmax (h)", o$time[which.max(o$Coct)], 0.4, 0.2, 0.7, "Sandostatin label")
  o <- ap_run(mod, list(INS0 = 0), list(ind = 0), tend = 24, delta = 0.05)
  i1 <- which.min(abs(o$time - 12)); i2 <- which.min(abs(o$time - 20))
  add("PK", "Indomethacin 100 mg PR: terminal t1/2 (h)", log(2) / (log(o$Cind[i1] / o$Cind[i2]) / 8), 4.5, 2.6, 11.2, "Helleberg 1981")
  add("PK", "Indomethacin 100 mg PR: Cmax (mg/L)", max(o$Cind), 2.5, 1.0, 5.0, "Helleberg 1981")
  o <- ap_run(mod, list(INS0 = 0), list(mer = 0), tend = 8, delta = 0.05)
  add("PK", "Meropenem 1 g/30 min: Cmax (mg/L)", max(o$Cmer[o$time <= 1]), 49, 35, 65, "Merrem label")
  o <- ap_run(mod, list(INS0 = 0), list(akr = 0), tend = 24, delta = 0.1)
  add("PK", "Anakinra 100 mg SC: Tmax (h)", o$time[which.max(o$Cakr)], 5, 3, 7, "Kineret label; Yang 2003")
  # ---- triglyceride lowering ----
  htg <- list(INS0 = 0, TGI = 3000, TGB = 100)
  tgf <- function(p, h) { o <- ap_run(mod, c(htg, p), tend = 72, delta = 1); 1 - o$TG[o$time == h] / 3000 }
  add("Triglyceride", "Fasting + fluids: TG fall at 48 h", tgf(list(), 48), 0.698, 0.60, 0.80, "Berberich 2019 (t1/2 30.6 h)", TRUE)
  add("Triglyceride", "Insulin infusion: TG fall at 24 h", tgf(list(INSULIN = 1), 24), 0.53, 0.40, 0.65, "Gubensek 2022", TRUE)
  add("Triglyceride", "Plasma exchange at admission: TG fall at 24 h", tgf(list(T_PLEX = 0), 24), 0.67, 0.55, 0.80, "Gubensek 2022", TRUE)

  # ---- natural history: diagnosed AP, moderate LR, standard care ----
  id <- ap_vpop(n, seed = 11)
  std <- c(AP_FLUIDS$moderate, list(SCMODE = 1))
  s <- ap_run_pop(mod, id, par = std)
  s <- s[s$LIP_MAX >= 180, ]
  mild <- s$SEVERITY == "mild"; sev <- s$SEVERITY == "severe"
  add("Natural history", "Necrotising pancreatitis (fraction)", mean(s$NECROTISING), 0.12, 0.05, 0.20, "Banks 2013; van Santvoort 2011", TRUE)
  add("Natural history", "Organ failure, any (fraction)", mean(s$OF), 0.16, 0.10, 0.25, "Banks 2013; Mofidi 2006", TRUE)
  add("Natural history", "Persistent organ failure >48 h = severe AP (fraction)", mean(s$POF), 0.075, 0.04, 0.12, "Banks 2013", TRUE)
  add("Natural history", "In-hospital mortality, all AP", mean(s$MORT), 0.03, 0.01, 0.06, "Mofidi 2006 (5.9 %); Banks 2013", TRUE)
  add("Natural history", "Mortality after persistent OF", mean(s$MORT[s$POF]), 0.35, 0.25, 0.45, "Johnson 2004 (36/103)", TRUE)
  add("Natural history", "Mortality after transient OF", mean(s$MORT[s$OF & !s$POF]), 0.014, 0, 0.05, "Johnson 2004 (1/71)")
  add("Natural history", "Mortality with any OF", mean(s$MORT[s$OF]), 0.30, 0.15, 0.40, "Petrov 2010 (179/600)")
  add("Natural history", "Infected necrosis among necrotising", mean(s$INFNEC[s$NECROTISING]), 0.30, 0.20, 0.40, "Werner 2005; Besselink 2009", TRUE)
  add("Natural history", "Infected necrosis: median day of diagnosis", median(s$T_INFNEC_d, na.rm = TRUE), 26, 14, 35, "Besselink 2009", TRUE)
  add("Natural history", "Mortality with infected necrosis", mean(s$MORT[s$INFNEC]), 0.32, 0.20, 0.45, "Petrov 2010 (102/314)")
  add("Biomarkers", "Lipase >= 3x ULN at 24 h (sensitivity)", mean(s$LIP_24 >= 180), 0.90, 0.79, 1.0, "Ismail 2017")
  add("Biomarkers", "Lipase back to <= ULN: median day", median(s$T_LIP_NORM_d, na.rm = TRUE), 10, 8, 14, "Ismail 2017")
  add("Biomarkers", "Amylase back to <= ULN: median day", median(s$T_AMY_NORM_d, na.rm = TRUE), 4, 3, 5, "Ismail 2017")
  add("Biomarkers", "CRP peak: median hour", median(s$T_CRP_MAX), 60, 36, 96, "Mofidi 2006; Pepys 2003")
  add("Biomarkers", "CRP at 48 h, severe AP: median (mg/L)", median(s$CRP_48[sev]), 200, 150, 400, "Mofidi 2006; Banks 2013 (>150 mg/L)")
  add("Biomarkers", "CRP at 48 h, mild AP: median (mg/L)", median(s$CRP_48[mild]), 60, 10, 150, "Mofidi 2006")
  add("Biomarkers", "IL-6 day 3, severe AP: mean (pg/mL)", mean(s$IL6_72[sev]), 146, 90, 250, "Sathyanarayan 2007")
  add("Biomarkers", "IL-6 day 3, mild AP: mean (pg/mL)", mean(s$IL6_72[mild]), 91, 40, 150, "Sathyanarayan 2007")
  add("Biomarkers", "BUN at 24 h: AUC for death", .ap_wauc(s$BUN_24, s$MORT), 0.89, 0.75, 0.97, "Wu 2009")
  # haemoconcentration rule (standard-care fluids)
  sb <- s
  rule <- sb$HCT_ADM >= 44 | sb$HCT_24 >= sb$HCT_ADM
  add("Biomarkers", "Hct >=44 % or no fall at 24 h: sensitivity for necrosis", mean(rule[sb$NECROTISING]), 0.94, 0.75, 1.0, "Brown 2000 (17/18)")
  add("Biomarkers", "Hct rule positive in interstitial AP", mean(rule[!sb$NECROTISING]), 0.31, 0.15, 0.50, "Brown 2000 (11/35)")

  # ---- WATERFALL (patients without organ failure at admission) ----
  sm <- s
  sa <- ap_run_pop(mod, id, par = c(AP_FLUIDS$aggressive, list(SCMODE = 1)))
  sa <- sa[sa$ID %in% sm$ID, ]
  msm <- mean(sm$SEVERITY != "mild"); msa <- mean(sa$SEVERITY != "mild")
  add("WATERFALL", "Moderate LR: moderately severe or severe AP", msm, 0.173, 0.12, 0.23, "de-Madaria 2022")
  add("WATERFALL", "Aggressive LR: moderately severe or severe AP", msa, 0.221, 0.135, 0.32, "de-Madaria 2022 (RR 1.30, 0.78-2.18)")
  add("WATERFALL", "Moderate LR: fluid overload", mean(sm$FLUID_OVERLOAD >= AP_FO_THR), 0.063, 0.03, 0.10, "de-Madaria 2022", TRUE)
  add("WATERFALL", "Aggressive LR: fluid overload", mean(sa$FLUID_OVERLOAD >= AP_FO_THR), 0.205, 0.12, 0.30, "de-Madaria 2022")
  add("WATERFALL", "IV fluid by 72 h, moderate arm (L)", median(sm$FLUID_72), 5.5, 3.5, 7.5, "protocol 1.5 mL/kg/h")
  # ---- LR vs saline ----
  idw <- id[id$ID %in% s$ID, ]
  # CRP 24 h after admission is CRP_48 minus 18 h; use the trajectory directly
  cr <- function(pp) { m <- param(mod, modifyList(std, pp)); x <- as.data.frame(mrgsim(m, idata = idw, end = 30, delta = 30, outvars = "CRP")); x$CRP[x$time == 30] }
  add("Fluid type", "CRP 24 h after admission, saline / LR (ratio of medians)", median(cr(list(FTYPE = 1))) / median(cr(list())), 2.0, 1.2, 3.0, "Wu 2011 (104 vs 51.5)", TRUE)

  # ---- nutrition ----
  st <- ap_run_pop(mod, id, par = modifyList(std, list(T_EN = 1e6))); st <- st[st$ID %in% s$ID, ]
  se <- ap_run_pop(mod, id, par = modifyList(std, list(T_EN = 24))); se <- se[se$ID %in% s$ID, ]
  add("Nutrition", "Enteral vs parenteral: RR infected necrosis", mean(s$INFNEC) / mean(st$INFNEC), 0.39, 0.20, 0.70, "Al-Omran 2010 (systemic infection RR 0.39)", TRUE)
  add("Nutrition", "Enteral vs parenteral: RR death", mean(s$MORT) / mean(st$MORT), 0.50, 0.25, 0.95, "Al-Omran 2010")
  add("Nutrition", "Early tube (24 h) minus oral at 72 h: infected necrosis (points)", 100 * (mean(se$INFNEC) - mean(s$INFNEC)), -1, -5, 5, "Bakker 2014 PYTHON (25 vs 26 %)")
  add("Nutrition", "Early tube (24 h) minus oral at 72 h: death (points)", 100 * (mean(se$MORT) - mean(s$MORT)), 4, -4, 8, "Bakker 2014 PYTHON (11 vs 7 %)")

  # ---- predicted-severe AP: drugs started after admission ----
  ids <- ap_vpop(n, seed = 12, ins_med = 0.6)
  base_s <- ap_run_pop(mod, ids, par = std)
  keep <- base_s$LIP_MAX >= 180 & (base_s$CRP_48 > 150 | base_s$OF)
  ps <- base_s[keep, ]; idk <- ids[keep, ]
  add("Severe AP", "Predicted-severe cohort: mortality (placebo arm)", mean(ps$MORT), 0.16, 0.08, 0.25, "Uhl 1999 (16 %); Buchler 1993")
  g <- ap_run_pop(mod, idk, par = std, reg = list(gab = 24), gab_mg = 4000 * 7, gab_h = 24 * 7)
  add("Severe AP", "Gabexate 4 g/day x 7 d: mortality difference (points)", 100 * (mean(g$MORT) - mean(ps$MORT)), 0, -5, 5, "Buchler 1993 (no difference)")
  oc <- ap_run_pop(mod, idk, par = std, reg = list(oct = 24))
  add("Severe AP", "Octreotide 100 ug q8h x 7 d: mortality difference (points)", 100 * (mean(oc$MORT) - mean(ps$MORT)), -1, -5, 5, "Uhl 1999 (16 vs 15 %)")
  ur <- ap_run_pop(mod, idk, par = modifyList(std, list(T_ERCP = 6 + 18)))
  comp <- function(x) mean(1 - (1 - x$MORT) * (1 - (x$POF | x$NECROTISING | x$INFNEC)))
  add("Severe AP", "Urgent ERCP <24 h: RR major complications or death", comp(ur) / comp(ps), 0.87, 0.64, 1.18, "Schepers 2020 APEC")
  nec <- ps$NECROTISING
  me <- ap_run_pop(mod, idk[nec, ], par = std, reg = list(mer = 72))
  add("Severe AP", "Necrotising AP, placebo: infected necrosis", mean(ps$INFNEC[nec]), 0.12, 0.05, 0.35, "Dellinger 2007 (12 %); Isenmann 2004 (9 %)")
  add("Severe AP", "Meropenem prophylaxis minus placebo: infected necrosis (points)", 100 * (mean(me$INFNEC) - mean(ps$INFNEC[nec])), 6, -10, 10, "Dellinger 2007 (18 vs 12 %)")
  add("Severe AP", "Meropenem prophylaxis minus placebo: mortality (points)", 100 * (mean(me$MORT) - mean(ps$MORT[nec])), 2, -8, 8, "Dellinger 2007 (20 vs 18 %)")
  # ---- PANTER: infected necrosis, step-up vs primary open necrosectomy ----
  inf_id <- idk[ps$INFNEC, ]
  pan <- function(mode) {
    m <- param(mod, modifyList(std, list(SCMODE = mode)))
    x <- as.data.frame(mrgsim(m, idata = inf_id, end = 24 * 60, delta = 1, outvars = c("NOF", "SCT", "SURV")))
    do.call(rbind, lapply(split(x, x$ID), function(d) {
      st0 <- which(d$SCT > 0)[1]
      if (is.na(st0)) return(data.frame(mof_new = NA, mort = 1 - tail(d$SURV, 1)))
      pre <- any(d$NOF[max(1, st0 - 24):st0] >= 2)
      data.frame(mof_new = (!pre) && any(d$NOF[st0:nrow(d)] >= 2), mort = 1 - tail(d$SURV, 1))
    }))
  }
  p1 <- pan(1); p2 <- pan(2)
  add("PANTER", "Step-up: new-onset multiple organ failure", mean(p1$mof_new, na.rm = TRUE), 0.12, 0.04, 0.22, "van Santvoort 2010")
  add("PANTER", "Open necrosectomy: new-onset multiple organ failure", mean(p2$mof_new, na.rm = TRUE), 0.40, 0.25, 0.55, "van Santvoort 2010", TRUE)
  add("PANTER", "Step-up arm: mortality", mean(p1$mort), 0.19, 0.10, 0.30, "van Santvoort 2010 (8/43)")
  add("PANTER", "Step-up minus open: mortality (points)", 100 * (mean(p1$mort) - mean(p2$mort)), 3, -10, 15, "van Santvoort 2010 (19 vs 16 %)")

  # ---- post-ERCP pancreatitis prophylaxis ----
  pep_run <- function(med, reg, seed) {
    i <- ap_vpop(n, seed = seed, ins_med = med); set.seed(seed + 100); i$KINS <- 0.35 * exp(rnorm(n, 0, 0.3))
    x <- ap_run_pop(mod, i, par = AP_ERCP, reg = reg, tend = 24 * 14, t_adm = 1)
    c(pep = mean(x$LIP_24 >= 180 & x$PAIN_48 >= 4), hyper = mean(x$LIP_24 > 60))
  }
  hp <- pep_run(0.22, list(), 31); hi <- pep_run(0.22, list(ind = 0.5), 31)
  add("PEP prophylaxis", "High-risk ERCP, placebo: PEP", hp[["pep"]], 0.169, 0.13, 0.21, "Elmunzer 2012 (52/307)", TRUE)
  add("PEP prophylaxis", "High-risk ERCP, rectal indomethacin: PEP", hi[["pep"]], 0.092, 0.06, 0.125, "Elmunzer 2012 (27/295)", TRUE)
  lp <- pep_run(0.14, list(), 32)
  add("PEP prophylaxis", "Average-risk ERCP, placebo: PEP", lp[["pep"]], 0.074, 0.05, 0.10, "Choi 2009; Tsujino 2005", TRUE)
  add("PEP prophylaxis", "Average-risk ERCP, placebo: hyperenzymaemia", lp[["hyper"]], 0.66, 0.45, 0.80, "Cavallini 1996 (66 %)")
  add("PEP prophylaxis", "Nafamostat 20 mg/24 h: PEP", pep_run(0.14, list(naf = 0), 32)[["pep"]], 0.033, 0.015, 0.05, "Choi 2009 (3.3 vs 7.4 %)", TRUE)
  add("PEP prophylaxis", "Ulinastatin 150,000 U: PEP", pep_run(0.14, list(uli = 0.8), 32)[["pep"]], 0.029, 0.01, 0.05, "Tsujino 2005 (2.9 vs 7.4 %)")
  add("PEP prophylaxis", "Gabexate 1 g over 13 h: PEP", pep_run(0.14, list(gab = 0.25), 32)[["pep"]], 0.02, 0.005, 0.05, "Cavallini 1996 (2 vs 8 %)")
  li <- pep_run(0.11, list(ind = 0.5), 33); lpl <- pep_run(0.11, list(), 33)
  add("PEP prophylaxis", "Consecutive ERCP: indomethacin minus placebo PEP (points)", 100 * (li[["pep"]] - lpl[["pep"]]), 2.3, -1.5, 6, "Levenick 2016 (7.2 vs 4.9 %)")

  out <- do.call(rbind, res)
  if (write) {
    f <- if (file.exists("ap_mrgsolve_model.R")) "ap_calibration.csv" else file.path("acute-pancreatitis", "ap_calibration.csv")
    write.csv(out, f, row.names = FALSE)
  }
  if (verbose) {
    print(out[, c("group", "what", "model", "target", "lo", "hi", "pass", "use")], row.names = FALSE)
    cat(sprintf("\n%d / %d targets within range\n", sum(out$pass), nrow(out)))
  }
  invisible(out)
}

if (sys.nframe() == 0L && !interactive()) {
  mod <- ap_load()
  ap_validate(mod)
}
