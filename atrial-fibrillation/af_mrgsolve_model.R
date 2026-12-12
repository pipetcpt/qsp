################################################################################
## Atrial Fibrillation (AF) — QSP model, version 2 (mrgsolve)
## -----------------------------------------------------------------------------
## Rebuilt 2026-12-12 during the scheduled validation routine (see
## af_validation_report.md). v1 could not be loaded and, once patched, had no
## stable baseline (AF burden 0.60 -> 1.00 in a month, ERP pinned at its 100 ms
## floor) and metoprolol plasma levels of ~6 ng/mL at 100 mg/day.
##
## Time unit: DAYS. Doses in mg. Concentrations in mg/L unless stated.
##
## Structure (39 ODE states)
##   Rate control PK  : metoprolol (2), diltiazem (2), digoxin (3)
##   Rhythm control PK: amiodarone (3; deep tissue = effect site), flecainide (2)
##   Antithrombotic   : apixaban (3), warfarin (S-warfarin 2 + Hamberg 2007 INR
##                      transit chains 6), aspirin + platelet COX-1 (2)
##   Atrial substrate : AF probability PAF (mean-field AF burden), electrical
##                      remodelling ER, ER of patients still in SR since the last
##                      reset ER_S, recurrence hazard HREC (SURV = exp(-HREC)), fibrosis FIB
##                      (% LGE), LA volume index LAVI, PV conduction PVC, LVEF
##   Outcomes         : cumulative hazards of ischaemic stroke/SE, intracranial
##                      haemorrhage, major bleeding and death; days in AF
##
## Rhythm module (multiple-wavelet / critical-mass idea)
##   wavelength  WL   = ERP x CV : ERP falls with remodelling ER (up to 30 %)
##                                 and rises with amiodarone / flecainide;
##                                 CV falls with fibrosis
##   AF index    Q    = (LAVI/28)^(1/3) / WL    (atrial size over wavelength)
##   initiation  lon  = trigger rate x P(run sustains | Q)
##   termination loff = KOFF / (1 + exp((Q - QO)/SO))
##   dPAF/dt = lon (1 - PAF) - loff PAF ; dER/dt is driven by PAF ("AF begets
##   AF"), so a paroxysmal (PAF << 1) and a persistent (PAF ~ 1) attractor can
##   co-exist for the same substrate. Cardioversion moves a patient between
##   them; slow fibrosis growth removes the paroxysmal attractor (progression).
##
## Usage
##   source("af_mrgsolve_model.R")   # defines af_mod and the helper functions
##   Rscript af_mrgsolve_model.R     # runs scenarios + validation and writes
##                                   # af_scenarios.csv, af_calibration.csv,
##                                   # af_validation_output.txt
################################################################################

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

af_code <- '
$PROB Atrial fibrillation QSP v2 (time in days)

$PARAM @annotated
// ---------------- patient / substrate ----------------
T0      : 0.10  : Sustain-capable trigger bursts per day (PV + non-PV)
FPV     : 0.90  : Fraction of triggers arising in the pulmonary veins
A_ER    : 0.30  : Max ERP shortening by electrical remodelling (fraction)
C_FIB   : 1.20  : Conduction-velocity loss per unit fibrosis fraction
QS      : 1.60  : AF index at which 50 % of triggered runs sustain
S_SUS   : 0.10  : Logistic width, sustain probability
KOFF    : 0.818 : Max spontaneous termination rate (1/day)
QO      : 1.60  : AF index at which termination is half-maximal
SO      : 0.06  : Logistic width, termination
KERON   : 1.0   : Electrical remodelling onset rate in AF (1/day)
KEROFF  : 0.25  : Reverse remodelling rate in SR (1/day)
RF0     : 0.30  : Fibrosis growth in SR (% LGE per year)
RF_AF   : 0.01  : Extra fibrosis growth at 100 % AF burden (% per year)
LAVI_B  : 34    : LA volume index in sinus rhythm (mL/m2)
DLA     : 10    : LA dilation at 100 % AF burden (mL/m2)
K_LA    : 0.0083: LA remodelling rate (1/day)
PVC_INF : 0.30  : Durable PV reconnection fraction after ablation
PVC_AC  : 0.03  : PV conduction immediately after ablation
K_REC   : 0.022 : PV reconnection rate after ablation (1/day)
ABL     : 0     : Ablation performed (0/1; set by af_run)
ABL_DEB : 0.109 : Fraction of effective atrial size removed by antral PVI (debulking)
SYMP    : 1     : Adrenergic state (1 = daily-life average; 2 = exercise)
VR0     : 93    : Untreated 24-h mean ventricular rate in AF (bpm)
K_SYMP  : 0.45  : Fractional VR rise per unit SYMP above 1
HRSR0   : 68    : Untreated sinus heart rate (bpm)
LVEF_INT: 55    : LVEF without AF (%)
DEF_AF  : 4     : LVEF loss from AF irregularity at 100 % burden (points)
K_TACH  : 0.15  : LVEF loss per bpm of VR above 90 (points per bpm)
K_EF    : 0.022 : LVEF remodelling rate (1/day)
NT_SR   : 125   : NT-proBNP in SR at LVEF 55 (pg/mL)
NT_AF   : 1.55  : ln fold-rise of NT-proBNP at 100 % AF
// ---------------- stroke / bleeding ----------------
R_IS    : 3.40  : Ischaemic stroke/SE rate untreated at 100 % AF (%/yr)
W_AF    : 0.50  : Burden-independent share of AF stroke risk
R_ICH   : 0.22  : Intracranial haemorrhage rate untreated (%/yr)
R_MB    : 1.462 : Major bleeding rate untreated (%/yr, includes ICH)
R_DTH   : 3.239 : Background death rate (%/yr)
CFR_IS  : 0.20  : Case fatality, ischaemic stroke/SE
CFR_ICH : 0.45  : Case fatality, ICH
CFR_MB  : 0.05  : Case fatality, other major bleeding
// ---------------- metoprolol ----------------
KA_MET  : 36    : Absorption (1/day): tartrate 36, succinate ER 3
F_MET   : 0.50  : Bioavailability
CL_MET  : 1440  : Clearance (L/day; 60 L/h)
V_MET   : 290   : Volume (L)
EC_MET  : 30    : EC50 beta-1 block (ng/mL)
EV_MET  : 0.33  : Max fractional AF-VR reduction
ES_MET  : 0.22  : Max fractional sinus-rate reduction
ET_MET  : 0.752 : Max trigger suppression (adrenergic triggers)
// ---------------- diltiazem ----------------
KA_DIL  : 2.4   : Absorption (1/day; CD formulation)
F_DIL   : 0.40  : Bioavailability
CL_DIL  : 1200  : Clearance (L/day)
V_DIL   : 350   : Volume (L)
EC_DIL  : 100   : EC50 AV-nodal effect (ng/mL)
EV_DIL  : 0.30  : Max fractional AF-VR reduction
// ---------------- digoxin ----------------
KA_DIG  : 24    : Absorption (1/day)
F_DIG   : 0.70  : Bioavailability
CL_DIG  : 192   : Clearance (L/day)
V_DIGC  : 50    : Central volume (L)
Q_DIG   : 600   : Distribution clearance (L/day)
V_DIGP  : 450   : Tissue volume (L)
EC_DIG  : 0.8   : EC50 vagal AV-nodal effect, tissue (ng/mL plasma-equiv.)
EV_DIG  : 0.30  : Max fractional AF-VR reduction at rest
KS_DIG  : 1.5   : Loss of digoxin effect per unit SYMP above 1
// ---------------- amiodarone ----------------
KA_AMI  : 7.2   : Absorption (1/day)
F_AMI   : 0.46  : Bioavailability
CL_AMI  : 96    : Clearance (L/day; 4 L/h)
V_AMIC  : 70    : Central volume (L)
Q_AMI   : 720   : Distribution clearance (L/day)
V_AMIP  : 7000  : Deep tissue volume (L)
EC_AMI  : 0.8   : EC50 on tissue concentration (mg/L plasma-equiv.)
EE_AMI  : 0.369 : Max fractional atrial ERP prolongation
ET_AMI  : 0.463 : Max trigger suppression
EV_AMI  : 0.20  : Max fractional AF-VR reduction
QT_AMI  : 60    : Max QTc prolongation (ms)
DDI_AMI : 0.60  : Max fractional CL reduction of S-warfarin and digoxin
// ---------------- flecainide ----------------
KA_FLE  : 12    : Absorption (1/day)
F_FLE   : 0.90  : Bioavailability
CL_FLE  : 480   : Clearance (L/day; 20 L/h)
V_FLE   : 600   : Volume (L)
EC_FLE  : 0.40  : EC50 (mg/L)
EE_FLE  : 0.18  : Max fractional wavelength prolongation at AF rates
ET_FLE  : 0.362 : Max trigger suppression (Na / RyR2 block)
QRS_FLE : 30    : QRS widening per mg/L (%)
// ---------------- apixaban ----------------
KA_API  : 8.4   : Absorption (1/day)
CL_API  : 72    : CL/F (L/day; 3.0 L/h, AF reference patient)
V_APIC  : 30    : Vc/F (L)
Q_API   : 96    : Q/F (L/day)
V_APIP  : 40    : Vp/F (L)
EC_API  : 52.4  : Concentration for half-maximal antithrombotic effect (ng/mL)
EM_API  : 0.97  : Max reduction of thromboembolic hazard
BI_API  : 0.656 : Major-bleeding multiplier slope per unit effect
BC_API  : 0.718 : ICH multiplier slope per unit effect
// ---------------- warfarin (Hamberg 2007) ----------------
KA_WAR  : 48    : Absorption (1/day; 2/h)
CL_SW   : 4.18  : S-warfarin CL (L/day; 0.174 L/h, CYP2C9 *1/*1, age 71)
V_SW    : 14.3  : S-warfarin volume (L)
EC_SW   : 4.61  : EC50 S-warfarin (mg/L; VKORC1 G/G)
G_SW    : 0.424 : Hill coefficient
MTT1    : 0.483 : Mean transit time chain 1 (days; 11.6 h)
MTT2    : 5.00  : Mean transit time chain 2 (days; 120 h)
INRMAX  : 20    : INRmax
LAM     : 3.61  : INR shape exponent
VKN     : 1     : Vitamin-K / adherence multiplier on EC50 (time-varying)
EI_W    : 0.780 : Max reduction of thromboembolic hazard by VKA
I50_W   : 0.62  : INR - 1 at half-maximal VKA effect
N_W     : 2.6   : Steepness of the INR-effect curve
BI_W    : 0.45  : ln major-bleeding multiplier per INR unit above 1
BC_W    : 0.743 : ln ICH multiplier per INR unit above 1
// ---------------- aspirin ----------------
KE_ASA  : 50    : Aspirin elimination (1/day; t1/2 20 min)
KIN_ASA : 1.42  : COX-1 acetylation per mg-day of aspirin in plasma
KPLT    : 0.10  : Platelet turnover (1/day)
EM_ASA  : 0.22  : Max thromboembolic hazard reduction
BM_ASA  : 0.30  : Max fractional rise in bleeding hazard
QTC0    : 420   : Baseline QTc (ms)
QRS0    : 95    : Baseline QRS (ms)

$INIT @annotated
MET_G : 0    : Metoprolol gut (mg)
MET_C : 0    : Metoprolol central (mg)
DIL_G : 0    : Diltiazem gut (mg)
DIL_C : 0    : Diltiazem central (mg)
DIG_G : 0    : Digoxin gut (mg)
DIG_C : 0    : Digoxin central (mg)
DIG_P : 0    : Digoxin tissue (mg)
AMI_G : 0    : Amiodarone gut (mg)
AMI_C : 0    : Amiodarone central (mg)
AMI_P : 0    : Amiodarone deep tissue (mg)
FLE_G : 0    : Flecainide gut (mg)
FLE_C : 0    : Flecainide central (mg)
API_G : 0    : Apixaban gut (mg)
API_C : 0    : Apixaban central (mg)
API_P : 0    : Apixaban peripheral (mg)
WAR_G : 0    : Warfarin gut, racemic (mg)
SW    : 0    : S-warfarin central (mg)
TR1   : 1    : Clotting-factor transit chain 1, cmt 1 (fraction)
TR2   : 1    : Chain 1, cmt 2
TR3   : 1    : Chain 1, cmt 3
TR4   : 1    : Chain 2, cmt 1
TR5   : 1    : Chain 2, cmt 2
TR6   : 1    : Chain 2, cmt 3
ASA   : 0    : Aspirin in plasma (mg)
COX   : 1    : Platelet COX-1 activity (fraction)
PAF   : 0.02 : Probability of being in AF (mean-field AF burden)
ER    : 0    : Electrical remodelling (0-1)
ER_S  : 0    : Electrical remodelling of patients still in SR since last reset
HREC  : 0    : Cumulative recurrence hazard since last reset (SURV = exp(-HREC))
FIB   : 12   : Atrial fibrosis (% LGE)
LAVI  : 34   : LA volume index (mL/m2)
PVC   : 1    : Pulmonary-vein conduction (1 = intact)
LVEF  : 55   : LV ejection fraction (%)
H_IS  : 0    : Cumulative ischaemic stroke/SE hazard
H_ICH : 0    : Cumulative ICH hazard
H_MB  : 0    : Cumulative major-bleeding hazard
H_DTH : 0    : Cumulative death hazard
AFD   : 0    : Cumulative days in AF

$ODE
// ---- concentrations ----
double Cmet   = MET_C / V_MET * 1000.0;          // ng/mL
double Cdil   = DIL_C / V_DIL * 1000.0;          // ng/mL
double Cdig_t = DIG_P / V_DIGP * 1000.0;         // digoxin tissue, plasma-equiv. ng/mL
double Cami_t = AMI_P / V_AMIP;                  // amiodarone tissue, plasma-equiv. mg/L
double Cfle   = FLE_C / V_FLE;                   // mg/L
double Capi   = API_C / V_APIC * 1000.0;         // ng/mL
double Csw    = SW / V_SW;                       // mg/L

// ---- drug effects ----
double fmet = Cmet / (EC_MET + Cmet);
double fami = Cami_t / (EC_AMI + Cami_t);
double ffle = Cfle / (EC_FLE + Cfle);
double fapi = Capi / (EC_API + Capi);
double symx = SYMP - 1.0; if (symx < 0) symx = 0;
double E_dig = EV_DIG * Cdig_t / (EC_DIG + Cdig_t) / (1.0 + KS_DIG * symx);
double E_dil = EV_DIL * Cdil / (EC_DIL + Cdil);
double ddi   = 1.0 - DDI_AMI * fami;             // amiodarone inhibits CYP2C9 / P-gp

// ---- warfarin (Hamberg 2007) ----
double Ew   = pow(Csw, G_SW) / (pow(EC_SW * VKN, G_SW) + pow(Csw, G_SW));
double ktr1 = 3.0 / MTT1;
double ktr2 = 3.0 / MTT2;
double pinr = 1.0 - TR3 * TR6; if (pinr < 0) pinr = 0;
double INR  = 1.0 + INRMAX * pow(pinr, LAM);
double xi   = INR - 1.0;
double E_war = EI_W * pow(xi, N_W) / (pow(I50_W, N_W) + pow(xi, N_W));
double E_asa = EM_ASA * (1.0 - COX);
double E_ac  = 1.0 - (1.0 - E_war) * (1.0 - EM_API * fapi) * (1.0 - E_asa);

// ---- rhythm module ----
double ERPm = 1.0 + EE_AMI * fami + EE_FLE * ffle;
double CV   = 1.0 - C_FIB * FIB / 100.0;
double LAf  = pow(LAVI / 28.0, 1.0 / 3.0) * (1.0 - ABL_DEB * ABL);
double TRG  = T0 * (FPV * PVC + 1.0 - FPV) * (1.0 - ET_MET * fmet) *
              (1.0 - ET_AMI * fami) * (1.0 - ET_FLE * ffle);
double Q    = LAf / ((1.0 - A_ER * ER) * ERPm * CV);
double Q_S  = LAf / ((1.0 - A_ER * ER_S) * ERPm * CV);
double lon  = TRG / (1.0 + exp(-(Q - QS) / S_SUS));
double lonS = TRG / (1.0 + exp(-(Q_S - QS) / S_SUS));
double loff = KOFF / (1.0 + exp((Q - QO) / SO));

// ---- ventricular rate in AF ----
double VR = VR0 * (1.0 + K_SYMP * symx) * (1.0 - EV_MET * fmet) * (1.0 - E_dil) *
            (1.0 - E_dig) * (1.0 - EV_AMI * fami);
double tach = VR - 90.0; if (tach < 0) tach = 0;

// ---- PK ----
dxdt_MET_G = -KA_MET * MET_G;
dxdt_MET_C =  F_MET * KA_MET * MET_G - CL_MET / V_MET * MET_C;
dxdt_DIL_G = -KA_DIL * DIL_G;
dxdt_DIL_C =  F_DIL * KA_DIL * DIL_G - CL_DIL / V_DIL * DIL_C;
dxdt_DIG_G = -KA_DIG * DIG_G;
dxdt_DIG_C =  F_DIG * KA_DIG * DIG_G - CL_DIG * ddi / V_DIGC * DIG_C - Q_DIG / V_DIGC * DIG_C + Q_DIG / V_DIGP * DIG_P;
dxdt_DIG_P =  Q_DIG / V_DIGC * DIG_C - Q_DIG / V_DIGP * DIG_P;
dxdt_AMI_G = -KA_AMI * AMI_G;
dxdt_AMI_C =  F_AMI * KA_AMI * AMI_G - CL_AMI / V_AMIC * AMI_C - Q_AMI / V_AMIC * AMI_C + Q_AMI / V_AMIP * AMI_P;
dxdt_AMI_P =  Q_AMI / V_AMIC * AMI_C - Q_AMI / V_AMIP * AMI_P;
dxdt_FLE_G = -KA_FLE * FLE_G;
dxdt_FLE_C =  F_FLE * KA_FLE * FLE_G - CL_FLE / V_FLE * FLE_C;
dxdt_API_G = -KA_API * API_G;
dxdt_API_C =  KA_API * API_G - CL_API / V_APIC * API_C - Q_API / V_APIC * API_C + Q_API / V_APIP * API_P;
dxdt_API_P =  Q_API / V_APIC * API_C - Q_API / V_APIP * API_P;
dxdt_WAR_G = -KA_WAR * WAR_G;
dxdt_SW    =  0.5 * KA_WAR * WAR_G - CL_SW * ddi / V_SW * SW;
dxdt_TR1 = ktr1 * (1.0 - Ew) - ktr1 * TR1;
dxdt_TR2 = ktr1 * (TR1 - TR2);
dxdt_TR3 = ktr1 * (TR2 - TR3);
dxdt_TR4 = ktr2 * (1.0 - Ew) - ktr2 * TR4;
dxdt_TR5 = ktr2 * (TR4 - TR5);
dxdt_TR6 = ktr2 * (TR5 - TR6);
dxdt_ASA = -KE_ASA * ASA;
dxdt_COX = KPLT * (1.0 - COX) - KIN_ASA * ASA * COX;

// ---- atrial substrate ----
dxdt_PAF  = lon * (1.0 - PAF) - loff * PAF;
dxdt_ER   = KERON * PAF * (1.0 - ER) - KEROFF * (1.0 - PAF) * ER;
dxdt_ER_S = -KEROFF * ER_S;
dxdt_HREC = lonS;
dxdt_FIB  = (RF0 + RF_AF * PAF) / 365.0;
dxdt_LAVI = K_LA * (LAVI_B + DLA * PAF - LAVI);
double PVCT = (ABL > 0.5) ? PVC_INF : 1.0;
dxdt_PVC  = K_REC * (PVCT - PVC);
dxdt_LVEF = K_EF * (LVEF_INT - PAF * (DEF_AF + K_TACH * tach) - LVEF);

// ---- outcomes (cumulative hazards; per day) ----
double m_bleed = (1.0 + BI_API * EM_API * fapi) * exp(BI_W * xi) * (1.0 + BM_ASA * (1.0 - COX));
double m_ich   = (1.0 + BC_API * EM_API * fapi) * exp(BC_W * xi) * (1.0 + BM_ASA * (1.0 - COX));
double h_is  = R_IS / 100.0 / 365.0 * (W_AF + (1.0 - W_AF) * PAF) * (1.0 - E_ac);
double h_ich = R_ICH / 100.0 / 365.0 * m_ich;
double h_mb  = R_MB / 100.0 / 365.0 * m_bleed;
double h_oth = h_mb - h_ich; if (h_oth < 0) h_oth = 0;
dxdt_H_IS  = h_is;
dxdt_H_ICH = h_ich;
dxdt_H_MB  = h_mb;
dxdt_H_DTH = R_DTH / 100.0 / 365.0 + CFR_IS * h_is + CFR_ICH * h_ich + CFR_MB * h_oth;
dxdt_AFD   = PAF;

$TABLE
double C_MET  = MET_C / V_MET * 1000.0;
double C_DIL  = DIL_C / V_DIL * 1000.0;
double C_DIG  = DIG_C / V_DIGC * 1000.0;
double C_AMI  = AMI_C / V_AMIC;
double C_AMIT = AMI_P / V_AMIP;
double C_FLE  = FLE_C / V_FLE;
double C_API  = API_C / V_APIC * 1000.0;
double C_SW   = SW / V_SW;
double pinr_t = 1.0 - TR3 * TR6; if (pinr_t < 0) pinr_t = 0;
double INR_T  = 1.0 + INRMAX * pow(pinr_t, LAM);
double fm = C_MET / (EC_MET + C_MET);
double fa = C_AMIT / (EC_AMI + C_AMIT);
double ff = C_FLE / (EC_FLE + C_FLE);
double sx = SYMP - 1.0; if (sx < 0) sx = 0;
double cdt = DIG_P / V_DIGP * 1000.0;
double VR_AF = VR0 * (1.0 + K_SYMP * sx) * (1.0 - EV_MET * fm) *
               (1.0 - EV_DIL * C_DIL / (EC_DIL + C_DIL)) *
               (1.0 - EV_DIG * cdt / (EC_DIG + cdt) / (1.0 + KS_DIG * sx)) * (1.0 - EV_AMI * fa);
double HR_SR = HRSR0 * (1.0 + 0.6 * sx) * (1.0 - ES_MET * fm) * (1.0 - 0.12 * fa);
double HR = PAF * VR_AF + (1.0 - PAF) * HR_SR;
double ERP_rel = (1.0 - A_ER * ER) * (1.0 + EE_AMI * fa + EE_FLE * ff);
double CV_rel  = 1.0 - C_FIB * FIB / 100.0;
double QIDX = pow(LAVI / 28.0, 1.0 / 3.0) * (1.0 - ABL_DEB * ABL) / (ERP_rel * CV_rel);
double QTC = QTC0 + QT_AMI * fa;
double QRS = QRS0 * (1.0 + QRS_FLE / 100.0 * C_FLE);
double NTPRO = NT_SR * exp(NT_AF * PAF) * pow(55.0 / LVEF, 1.5);
double SURV = exp(-HREC);
double P_STROKE = 1.0 - exp(-H_IS);
double P_ICH = 1.0 - exp(-H_ICH);
double P_MB  = 1.0 - exp(-H_MB);
double P_DTH = 1.0 - exp(-H_DTH);

$CAPTURE SURV C_MET C_DIL C_DIG C_AMI C_AMIT C_FLE C_API C_SW INR_T VR_AF HR_SR HR
ERP_rel CV_rel QIDX QTC QRS NTPRO P_STROKE P_ICH P_MB P_DTH
'

af_mod <- mcode("af_qsp_v2", af_code, quiet = TRUE)
af_mod <- update(af_mod, maxsteps = 200000, rtol = 1e-7, atol = 1e-10)

`%||%` <- function(a, b) if (is.null(a)) b else a

## =============================================================================
## Patient phenotypes (reference patients)
## =============================================================================
## T0/FIB/LAVI_B are the centres of the virtual-population draws; *_ref are the
## medians of the screened populations (n = 200) and define the reference patient
## used by af_init() when no individual values are given.
AF_PHENO <- list(
  paroxysmal = list(T0 = 3.53,   FIB = 12, LAVI_B = 33, start = "SR",
                    T0_ref = 0.95, FIB_ref = 9.4, LAVI_ref = 29.6),
  persistent = list(T0 = 0.0618, FIB = 20, LAVI_B = 38, start = "AF",
                    T0_ref = 0.043, FIB_ref = 20.5, LAVI_ref = 38.1),
  recent     = list(T0 = 0.6,    FIB = 9,  LAVI_B = 31, start = "AF_new",
                    T0_ref = 0.6, FIB_ref = 9, LAVI_ref = 31)
)
AF_STATES <- names(init(af_mod))

## Settle the fast states (PAF, ER, LAVI, LVEF) on the attractor that matches
## the phenotype with fibrosis growth frozen, so that t = 0 is a fixed point.
af_init <- function(pheno = "persistent", par = list()) {
  ph <- AF_PHENO[[pheno]]
  fib <- par$FIB %||% ph$FIB_ref
  start <- par$start %||% ph$start
  pp <- modifyList(list(T0 = ph$T0_ref, LAVI_B = ph$LAVI_ref), par[setdiff(names(par), c("FIB", "start"))])
  m <- param(af_mod, pp)
  if (start == "AF_new") {
    return(list(par = pp, init = list(PAF = 1, ER = 0.4, FIB = fib,
                                      LAVI = m$LAVI_B, LVEF = m$LVEF_INT)))
  }
  p0 <- if (start == "AF") 0.999 else 0.0
  er0 <- if (start == "AF") 0.99 else 0
  m0 <- param(m, RF0 = 0, RF_AF = 0)
  out <- m0 %>% init(PAF = p0, ER = er0, FIB = fib, LAVI = m$LAVI_B + m$DLA * p0,
                     LVEF = m$LVEF_INT) %>%
    mrgsim(end = 2000, delta = 2000, output = "df")
  last <- out[nrow(out), ]
  list(par = pp, init = list(PAF = last$PAF, ER = last$ER, FIB = fib,
                             LAVI = last$LAVI, LVEF = last$LVEF))
}

## =============================================================================
## Regimens
## =============================================================================
AF_CMT <- c(metoprolol = "MET_G", metoprolol_er = "MET_G", diltiazem = "DIL_G",
            digoxin = "DIG_G", amiodarone = "AMI_G", flecainide = "FLE_G",
            apixaban = "API_G", warfarin = "WAR_G", aspirin = "ASA")

af_dose <- function(drug, dose, ii, start = 0, stop = 3650) {
  list(drug = drug, dose = dose, ii = ii, start = start, stop = stop)
}

af_std <- function(name, start = 0, stop = 3650) {
  switch(name,
    none          = list(),
    metoprolol    = list(af_dose("metoprolol_er", 100, 1, start, stop)),
    metoprolol200 = list(af_dose("metoprolol_er", 200, 1, start, stop)),
    diltiazem     = list(af_dose("diltiazem", 240, 1, start, stop)),
    digoxin       = list(af_dose("digoxin", 0.25, 1, start, stop)),
    dig_met       = list(af_dose("digoxin", 0.25, 1, start, stop), af_dose("metoprolol_er", 100, 1, start, stop)),
    dig_dil       = list(af_dose("digoxin", 0.25, 1, start, stop), af_dose("diltiazem", 240, 1, start, stop)),
    amiodarone    = list(af_dose("amiodarone", 400, 0.5, start, start + 14),
                         af_dose("amiodarone", 400, 1, start + 14, start + 28),
                         af_dose("amiodarone", 200, 1, start + 28, stop)),
    amio_safet    = list(af_dose("amiodarone", 800, 1, start, start + 14),
                         af_dose("amiodarone", 600, 1, start + 14, start + 28),
                         af_dose("amiodarone", 300, 1, start + 28, start + 365),
                         af_dose("amiodarone", 200, 1, start + 365, stop)),
    flecainide    = list(af_dose("flecainide", 100, 0.5, start, stop)),
    apixaban      = list(af_dose("apixaban", 5, 0.5, start, stop)),
    apixaban2.5   = list(af_dose("apixaban", 2.5, 0.5, start, stop)),
    warfarin5     = list(af_dose("warfarin", 5, 1, start, stop)),
    aspirin       = list(af_dose("aspirin", 81, 1, start, stop)),
    stop("unknown regimen ", name))
}

af_events <- function(reg, days) {
  if (length(reg) == 0) return(NULL)
  ev_l <- lapply(reg, function(r) {
    if (r$start >= min(r$stop, days)) return(NULL)
    tt <- seq(r$start, min(r$stop, days) - 1e-9, by = r$ii)
    data.frame(time = tt, cmt = match(AF_CMT[[r$drug]], AF_STATES), amt = r$dose)
  })
  ev <- do.call(rbind, ev_l)
  if (is.null(ev)) return(NULL)
  ev[order(ev$time), ]
}

## Run one patient. Procedures split the simulation into segments; at each
## procedure the state is reset:
##   cv : cardioversion -> PAF = 0, HREC = 0, ER_S = ER
##   abl: PV isolation  -> as cv, plus PVC = PVC_AC and ABL = 1 thereafter
## SURV starts at 1 at t = 0 (for patients in SR, "freedom since baseline").
af_run <- function(pheno = "persistent", reg = list(), days = 365, par = list(),
                   proc = NULL, delta = 1, vk = NULL, ini = NULL) {
  ini <- ini %||% af_init(pheno, par)
  pp <- modifyList(ini$par, par[setdiff(names(par), c("FIB", "start"))])
  if (any(vapply(reg, function(r) r$drug == "metoprolol_er", TRUE))) pp$KA_MET <- 3
  ev <- af_events(reg, days)
  st <- modifyList(as.list(init(af_mod)), ini$init)
  st$HREC <- 0; st$ER_S <- st$ER
  cuts <- sort(unique(c(0, proc$time, days)))
  res <- NULL
  for (k in seq_len(length(cuts) - 1)) {
    t0 <- cuts[k]; t1 <- cuts[k + 1]
    if (!is.null(proc) && any(proc$time == t0)) {
      kind <- proc$kind[proc$time == t0][1]
      st$PAF <- 0; st$HREC <- 0; st$ER_S <- st$ER
      if (kind == "abl") { st$PVC <- pp$PVC_AC %||% param(af_mod)$PVC_AC; pp$ABL <- 1 }
    }
    m <- param(af_mod, pp)
    m <- init(m, st)
    d <- NULL
    if (!is.null(ev)) {
      e <- ev[ev$time >= t0 & ev$time < t1, , drop = FALSE]
      if (nrow(e)) d <- data.frame(ID = 1, time = e$time - t0, cmt = e$cmt, amt = e$amt, evid = 1)
    }
    if (!is.null(vk)) {
      v <- vk[vk$time >= t0 & vk$time < t1, , drop = FALSE]
      v0 <- vk$VKN[max(which(vk$time <= t0))]
      vrec <- data.frame(ID = 1, time = c(0, v$time - t0), cmt = 1, amt = 0, evid = 2,
                         VKN = c(v0, v$VKN))
      if (!is.null(d)) { d$VKN <- NA; d <- rbind(vrec, d) } else d <- vrec
      d <- d[order(d$time, d$evid == 1), ]
      for (i in seq_len(nrow(d))) if (is.na(d$VKN[i])) d$VKN[i] <- d$VKN[i - 1]
    }
    tg <- seq(0, t1 - t0, by = delta)
    out <- if (is.null(d)) mrgsim(m, end = t1 - t0, delta = delta, output = "df")
           else mrgsim(m, data = d, tgrid = tg, output = "df", obsonly = TRUE)
    out <- out[!duplicated(out$time), ]
    out$time <- out$time + t0
    res <- rbind(res[res$time < t0, , drop = FALSE], out)   # post-reset row wins at t0
    if (k < length(cuts) - 1) {
      # state at t1 (re-simulate exactly to t1 to carry it forward)
      fin <- if (is.null(d)) mrgsim(m, end = t1 - t0, delta = t1 - t0, output = "df")
             else mrgsim(m, data = d, tgrid = c(0, t1 - t0), output = "df", obsonly = TRUE)
      st <- as.list(fin[nrow(fin), AF_STATES])
    }
  }
  res$pheno <- pheno
  res
}

## Warfarin: individual dose that gives steady-state INR `target` (what
## INR-guided titration converges to), from the Hamberg model at steady state.
af_warf_dose <- function(par = list(), target = 2.5) {
  m <- modifyList(as.list(param(af_mod)), par)
  pinr <- ((target - 1) / m$INRMAX)^(1 / m$LAM)
  E <- 1 - sqrt(1 - pinr)
  css <- m$EC_SW * m$VKN * (E / (1 - E))^(1 / m$G_SW)   # S-warfarin mg/L
  css * m$CL_SW * 2                                      # racemic mg/day
}

## =============================================================================
## Virtual populations
## =============================================================================
AF_POP <- list(
  sd_T0 = 0.9,      # log-SD of trigger rate
  sd_FIB = 4,       # SD of fibrosis (% LGE)
  sd_LAVI = 5,      # SD of sinus LAVI (mL/m2)
  sd_VKN = 0.456,    # week-to-week log-SD of vitamin-K intake / adherence (AR(1))
  rho_VKN = 0.80,   # AR(1) weekly autocorrelation
  sd_EC_SW = 0.35,  # between-patient log-SD of warfarin sensitivity
  sd_CL_SW = 0.30,  # between-patient log-SD of S-warfarin CL
  sd_CL_API = 0.30  # between-patient log-SD of apixaban CL/F
)

## Enrolment criterion: a "persistent" patient must sit on the persistent
## attractor untreated (PAF > 0.9) and a "paroxysmal" patient on the paroxysmal
## one (PAF < 0.5); draws that do not qualify are replaced (as screening would).
af_make_pop <- function(n = 300, pheno = "persistent", seed = 2026, pop = AF_POP,
                        T0_mult = 1, FIB = NULL, screen = TRUE) {
  set.seed(seed)
  out <- NULL; k <- 0
  while (is.null(out) || nrow(out) < n) {
    cand <- af_draw(2 * n, pheno, pop, T0_mult, FIB)
    if (screen && pheno %in% c("persistent", "paroxysmal")) {
      ok <- vapply(seq_len(nrow(cand)), function(i) {
        p <- af_init(pheno, list(T0 = cand$T0[i], FIB = cand$FIB[i], LAVI_B = cand$LAVI_B[i]))$init$PAF
        if (pheno == "persistent") p > 0.9 else p < 0.5
      }, TRUE)
      cand <- cand[ok, ]
    }
    out <- rbind(out, cand)
    k <- k + 1
    if (k > 20) {
      if (!nrow(out)) stop("population screening failed")
      out <- out[sample(nrow(out), n, replace = TRUE), ]   # few qualify: resample
    }
  }
  out <- out[seq_len(n), ]
  out$id <- seq_len(n)
  rownames(out) <- NULL
  out
}

af_draw <- function(n, pheno, pop, T0_mult, FIB) {
  ph <- AF_PHENO[[pheno]]
  data.frame(
    id = seq_len(n),
    T0 = ph$T0 * T0_mult * exp(rnorm(n, -pop$sd_T0^2 / 2, pop$sd_T0)),
    FIB = if (is.null(FIB)) pmin(pmax(rnorm(n, ph$FIB, pop$sd_FIB), 2), 45) else rep_len(FIB, n),
    LAVI_B = pmax(rnorm(n, ph$LAVI_B, pop$sd_LAVI), 24),
    EC_SW = 4.61 * exp(rnorm(n, 0, pop$sd_EC_SW)),
    CL_SW = 4.18 * exp(rnorm(n, 0, pop$sd_CL_SW)),
    CL_API = 72 * exp(rnorm(n, 0, pop$sd_CL_API))
  )
}

af_vk_series <- function(days, seed, pop = AF_POP) {
  set.seed(seed)
  wk <- seq(0, days, by = 7)
  z <- numeric(length(wk)); z[1] <- rnorm(1, 0, pop$sd_VKN)
  for (i in seq_along(wk)[-1])
    z[i] <- pop$rho_VKN * z[i - 1] + sqrt(1 - pop$rho_VKN^2) * rnorm(1, 0, pop$sd_VKN)
  data.frame(time = wk, VKN = exp(z))
}

## Simulate a trial arm: one run per virtual patient, kept at `obs` days.
af_trial <- function(pop, pheno, reg = list(), days = 365, proc = NULL, obs = NULL,
                     par = list(), warf = FALSE, delta = 1) {
  obs <- obs %||% seq(0, days, by = delta)
  rows <- lapply(seq_len(nrow(pop)), function(i) {
    pi <- pop[i, ]
    pr <- modifyList(par, list(T0 = pi$T0, FIB = pi$FIB, LAVI_B = pi$LAVI_B,
                               CL_API = pi$CL_API, CL_SW = pi$CL_SW, EC_SW = pi$EC_SW))
    rg <- reg; vk <- NULL
    if (warf) {
      rg <- c(reg, list(af_dose("warfarin", af_warf_dose(pr), 1, 0, days)))
      vk <- af_vk_series(days, 10000 + pi$id)
    }
    o <- af_run(pheno, rg, days, pr, proc = proc, delta = delta, vk = vk)
    o <- o[o$time %in% obs, ]
    o$id <- pi$id
    o
  })
  do.call(rbind, rows)
}

af_mean_at <- function(tr, var, day) mean(tr[[var]][tr$time == day])
af_median_time <- function(tr) {
  s <- tr %>% group_by(time) %>% summarise(S = mean(SURV), .groups = "drop")
  i <- which(s$S <= 0.5)[1]
  if (is.na(i)) Inf else s$time[i]
}

## =============================================================================
## Scenarios (reference patients, deterministic)
## =============================================================================
af_scenario_defs <- function() {
  cv28 <- data.frame(time = 28, kind = "cv")
  list(
    "1 Persistent AF, untreated" = list(pheno = "persistent", reg = list()),
    "2 Rate control: metoprolol succinate 100 mg" = list(pheno = "persistent", reg = af_std("metoprolol")),
    "3 Rate control: diltiazem CD 240 mg" = list(pheno = "persistent", reg = af_std("diltiazem")),
    "4 Rate control: digoxin 0.25 mg + metoprolol" = list(pheno = "persistent", reg = af_std("dig_met")),
    "5 Metoprolol + apixaban 5 mg BID" = list(pheno = "persistent", reg = c(af_std("metoprolol"), af_std("apixaban"))),
    "6 Metoprolol + warfarin (INR 2.5)" = list(pheno = "persistent", reg = af_std("metoprolol"), warf = TRUE),
    "7 Cardioversion day 28, no AAD, apixaban" = list(pheno = "persistent", reg = af_std("apixaban"), proc = cv28),
    "8 Amiodarone + cardioversion day 28, apixaban" = list(pheno = "persistent", reg = c(af_std("amiodarone"), af_std("apixaban")), proc = cv28),
    "9 Flecainide + cardioversion day 28, apixaban" = list(pheno = "persistent", reg = c(af_std("flecainide", start = 28), af_std("apixaban")), proc = cv28),
    "10 PV isolation day 28, apixaban (persistent)" = list(pheno = "persistent", reg = af_std("apixaban"), proc = data.frame(time = 28, kind = "abl")),
    "11 Paroxysmal AF, untreated" = list(pheno = "paroxysmal", reg = list()),
    "12 Paroxysmal AF, flecainide 100 mg BID + metoprolol" = list(pheno = "paroxysmal", reg = c(af_std("flecainide"), af_std("metoprolol"))),
    "13 Paroxysmal AF, PV isolation day 0" = list(pheno = "paroxysmal", reg = list(), proc = data.frame(time = 0, kind = "abl"))
  )
}

af_scenarios <- function(days = 365, delta = 1) {
  defs <- af_scenario_defs()
  out <- lapply(names(defs), function(nm) {
    d <- defs[[nm]]
    reg <- d$reg
    if (isTRUE(d$warf)) reg <- c(reg, list(af_dose("warfarin", af_warf_dose(), 1, 0, days)))
    o <- af_run(d$pheno, reg, days, proc = d$proc, delta = delta)
    o$scenario <- nm
    o
  })
  out <- do.call(rbind, out)
  out$scenario <- factor(out$scenario, levels = names(defs))
  out
}

af_scenario_summary <- function(sc) {
  sc %>% group_by(scenario) %>% summarise(
    `AF burden d0 (%)` = round(100 * PAF[time == 0], 1),
    `AF burden end (%)` = round(100 * PAF[time == max(time)], 1),
    `AF-free since reset (%)` = round(100 * SURV[time == max(time)], 1),
    `VR in AF (bpm)` = round(VR_AF[time == max(time)], 0),
    `Mean HR (bpm)` = round(HR[time == max(time)], 0),
    `LAVI (mL/m2)` = round(LAVI[time == max(time)], 1),
    `LVEF (%)` = round(LVEF[time == max(time)], 1),
    `NT-proBNP` = round(NTPRO[time == max(time)], 0),
    `INR` = round(INR_T[time == max(time)], 2),
    `QTc (ms)` = round(QTC[time == max(time)], 0),
    `Stroke/SE (%)` = round(100 * P_STROKE[time == max(time)], 2),
    `Major bleed (%)` = round(100 * P_MB[time == max(time)], 2),
    .groups = "drop") %>% as.data.frame(check.names = FALSE)
}

## =============================================================================
## Trial emulations (virtual populations)
## =============================================================================
af_shift <- function(tr, t0) { x <- tr[tr$time >= t0, ]; x$time <- x$time - t0; x }
af_ratio <- function(tr, t1, t2) {
  # per-patient freedom between t1 and t2 (blanking period up to t1)
  a <- tr[tr$time == t1, c("id", "HREC")]; b <- tr[tr$time == t2, c("id", "HREC")]
  m <- merge(a, b, by = "id"); mean(exp(-(m$HREC.y - m$HREC.x)))
}
af_rate <- function(tr, var, days) 100 * mean(tr[[var]][tr$time == days]) / (days / 365)

## SAFE-T (Singh 2005): persistent AF, drug loaded 28 days, DCCV at day 28 if
## still in AF; time to first recurrence by treatment received.
af_t_safet <- function(n = 150, arm = c("placebo", "amiodarone"), horizon = 1000) {
  arm <- match.arg(arm)
  pop <- af_make_pop(n, "persistent", seed = 11)
  reg <- if (arm == "amiodarone") af_std("amio_safet") else list()
  tr <- af_trial(pop, "persistent", reg, 28 + horizon, proc = data.frame(time = 28, kind = "cv"),
                 obs = c(27, 28:(28 + horizon)))
  list(conv28 = 1 - af_mean_at(tr, "PAF", 27), median = af_median_time(af_shift(tr, 28)),
       tr = tr)
}
## Flec-SL (Kirchhof 2012): persistent AF, flecainide from cardioversion; 4 weeks.
af_t_flecsl <- function(n = 150, arm = c("flecainide", "none")) {
  arm <- match.arg(arm)
  pop <- af_make_pop(n, "persistent", seed = 12)
  reg <- if (arm == "flecainide") af_std("flecainide", start = 28) else list()
  tr <- af_trial(pop, "persistent", reg, 28 + 28, proc = data.frame(time = 28, kind = "cv"),
                 obs = c(28, 56))
  af_mean_at(af_shift(tr, 28), "SURV", 28)
}
## Kühlkamp 2000: metoprolol CR/XL after cardioversion of persistent AF; 6 months.
af_t_kuhlkamp <- function(n = 150) {
  pop <- af_make_pop(n, "persistent", seed = 13)
  cv <- data.frame(time = 28, kind = "cv")
  a <- af_trial(pop, "persistent", af_std("metoprolol"), 28 + 182, proc = cv, obs = c(28, 210))
  b <- af_trial(pop, "persistent", list(), 28 + 182, proc = cv, obs = c(28, 210))
  c(met = 1 - af_mean_at(a, "SURV", 210), pla = 1 - af_mean_at(b, "SURV", 210))
}
## CTAF (Roy 2000): amiodarone, follow-up from day 21 (cardioversion), mean 16 months.
af_t_ctaf <- function(n = 150) {
  pop <- af_make_pop(n, "persistent", seed = 14)
  tr <- af_trial(pop, "persistent", af_std("amiodarone"), 21 + 487,
                 proc = data.frame(time = 21, kind = "cv"), obs = c(21, 21 + 487))
  1 - af_mean_at(tr, "SURV", 21 + 487)
}
## EARLY-AF (Andrade 2021): paroxysmal AF, cryoablation vs AAD (flecainide as the
## representative class IC drug); recurrence between day 91 and 365.
af_t_earlyaf <- function(n = 150, arm = c("aad", "ablation")) {
  arm <- match.arg(arm)
  pop <- af_make_pop(n, "paroxysmal", seed = 15)
  tr <- if (arm == "aad") af_trial(pop, "paroxysmal", af_std("flecainide"), 365, obs = c(0, 90, 365))
        else af_trial(pop, "paroxysmal", list(), 365, proc = data.frame(time = 0, kind = "abl"),
                      obs = c(0, 90, 365))
  1 - af_ratio(tr, 90, 365)
}
## STAR AF II (Verma 2015): persistent AF, PVI alone, freedom at 18 months after
## a 3-month blanking period.
af_t_staraf <- function(n = 150) {
  pop <- af_make_pop(n, "persistent", seed = 16)
  tr <- af_trial(pop, "persistent", list(), 548, proc = data.frame(time = 0, kind = "abl"),
                 obs = c(0, 90, 548))
  af_ratio(tr, 90, 548)
}
## DECAAF (Marrouche 2014): recurrence by day 325 after ablation by Utah stage
## (fibrosis <10, 10-20, 20-30, >=30 %); 65 % paroxysmal.
af_t_decaaf <- function(n = 100) {
  fibs <- c(stage1 = 6, stage2 = 15, stage3 = 25, stage4 = 33)
  sapply(fibs, function(f) {
    rec <- sapply(c("paroxysmal", "persistent"), function(ph) {
      set.seed(170); pop <- af_make_pop(n, ph, seed = 17, FIB = pmax(rnorm(2 * n, f, 2.5), 1), screen = FALSE)
      tr <- af_trial(pop, ph, list(), 325, proc = data.frame(time = 0, kind = "abl"),
                     obs = c(0, 90, 325))
      1 - af_ratio(tr, 90, 325)
    })
    0.65 * rec[[1]] + 0.35 * rec[[2]]
  })
}
## RACE 7 ACWAS (Pluymaekers 2019): recent-onset AF; spontaneous conversion within
## 48 h with rate control only; recurrence within 4 weeks after conversion.
af_t_race7 <- function(n = 150) {
  pop <- af_make_pop(n, "recent", seed = 18)
  tr <- af_trial(pop, "recent", af_std("metoprolol"), 2.25 + 28, proc = data.frame(time = 2.25, kind = "cv"),
                 obs = c(2, 30.25), delta = 0.25)
  c(conv48 = 1 - af_mean_at(tr, "PAF", 2), rec4w = 1 - af_mean_at(tr, "SURV", 30.25))
}
## CARAF (Kerr 2005): progression of paroxysmal to chronic AF at 1 and 5 years.
af_t_caraf <- function(n = 150) {
  pop <- af_make_pop(n, "paroxysmal", seed = 19)
  tr <- af_trial(pop, "paroxysmal", list(), 5 * 365, obs = c(365, 5 * 365))
  c(y1 = mean(tr$PAF[tr$time == 365] > 0.5), y5 = mean(tr$PAF[tr$time == 1825] > 0.5))
}
## CAMERA-MRI (Prabhu 2017): persistent AF with AF-mediated LV dysfunction
## (baseline LVEF ~32 %), rate-controlled; ablation vs continued rate control.
af_t_camera <- function(n = 100, def = NULL) {
  def <- def %||% AF_CAMERA$DEF_AF
  pop <- af_make_pop(n, "persistent", seed = 20)
  pr <- list(DEF_AF = def, LVEF_INT = 33 + def)
  a <- af_trial(pop, "persistent", af_std("metoprolol"), 182, proc = data.frame(time = 0, kind = "abl"),
                par = pr, obs = c(0, 182))
  b <- af_trial(pop, "persistent", af_std("metoprolol"), 182, par = pr, obs = c(0, 182))
  c(abl = af_mean_at(a, "LVEF", 182) - af_mean_at(a, "LVEF", 0),
    rate = af_mean_at(b, "LVEF", 182) - af_mean_at(b, "LVEF", 0),
    burden = 100 * af_mean_at(a, "PAF", 182))
}
AF_CAMERA <- list(DEF_AF = 18.14)

## ARISTOTLE (Granger 2011): apixaban 5 mg BID vs warfarin (INR 2-3), mostly
## persistent/permanent AF, ~1.8 years. Rates %/yr over one simulated year.
af_t_aristotle <- function(n = 150) {
  pop <- af_make_pop(n, "persistent", seed = 21)
  ap <- af_trial(pop, "persistent", af_std("apixaban"), 365, obs = c(0, 365))
  wf <- af_trial(pop, "persistent", list(), 365, warf = TRUE, obs = 0:365)
  no <- af_trial(pop, "persistent", list(), 365, obs = c(0, 365))
  inr <- wf$INR_T[wf$time >= 30]
  list(
    is_apix = af_rate(ap, "H_IS", 365), is_warf = af_rate(wf, "H_IS", 365), is_none = af_rate(no, "H_IS", 365),
    ich_apix = af_rate(ap, "H_ICH", 365), ich_warf = af_rate(wf, "H_ICH", 365),
    mb_apix = af_rate(ap, "H_MB", 365), mb_warf = af_rate(wf, "H_MB", 365), mb_none = af_rate(no, "H_MB", 365),
    dth_apix = af_rate(ap, "H_DTH", 365), dth_warf = af_rate(wf, "H_DTH", 365),
    ttr = 100 * mean(inr >= 2 & inr <= 3), inr_lt2 = 100 * mean(inr < 2), inr_gt3 = 100 * mean(inr > 3),
    cmax = NA)
}
## AVERROES (Connolly 2011): apixaban vs aspirin in VKA-unsuitable patients.
## Base rates rescaled so the aspirin arm matches (3.7 %/yr stroke/SE; 1.2 %/yr
## major bleeding); the apixaban arm is then predicted.
af_t_averroes <- function(n = 150) {
  pop <- af_make_pop(n, "persistent", seed = 22)
  ap <- af_trial(pop, "persistent", af_std("apixaban"), 365, obs = c(0, 365))
  as <- af_trial(pop, "persistent", af_std("aspirin"), 365, obs = c(0, 365))
  c(hr_stroke = af_rate(ap, "H_IS", 365) / af_rate(as, "H_IS", 365),
    hr_mb = af_rate(ap, "H_MB", 365) / af_rate(as, "H_MB", 365),
    hr_ich = af_rate(ap, "H_ICH", 365) / af_rate(as, "H_ICH", 365))
}

## Hylek 1996: odds of stroke vs INR 2.0 (INR 1.7 -> 2.0, 1.5 -> 3.3, 1.3 -> 6.0).
af_hylek_rr <- function(inr, par = as.list(param(af_mod))) {
  x <- inr - 1
  E <- par$EI_W * x^par$N_W / (par$I50_W^par$N_W + x^par$N_W)
  (1 - E) / (1 - par$EI_W * 1^par$N_W / (par$I50_W^par$N_W + 1))
}

## Apixaban steady-state Cmax/Cmin (label, AF patients: 171 / 103 ng/mL)
af_t_apix_pk <- function() {
  o <- af_run("persistent", af_std("apixaban"), 15, delta = 1 / 48)
  x <- o[o$time >= 14 & o$time <= 14.5, ]
  c(cmax = max(x$C_API), cmin = min(x$C_API))
}

## =============================================================================
## Calibration: one parameter per named target (coordinate-wise root finding)
## =============================================================================
af_set <- function(key, val) {
  k <- strsplit(key, ":")[[1]]
  if (k[1] == "pheno") AF_PHENO[[k[2]]][[k[3]]] <<- val
  else if (k[1] == "pop") AF_POP[[k[2]]] <<- val
  else if (k[1] == "camera") AF_CAMERA[[k[2]]] <<- val
  else af_mod <<- param(af_mod, setNames(list(val), key))
}
af_get <- function(key) {
  k <- strsplit(key, ":")[[1]]
  if (k[1] == "pheno") AF_PHENO[[k[2]]][[k[3]]]
  else if (k[1] == "pop") AF_POP[[k[2]]]
  else if (k[1] == "camera") AF_CAMERA[[k[2]]]
  else as.list(param(af_mod))[[key]]
}

af_fit_targets <- function(n = 100) {
  safet_S <- function(arm, day) {
    a <- af_t_safet(n, arm, horizon = day)
    list(conv = a$conv28, S = af_mean_at(af_shift(a$tr, 28), "SURV", day))
  }
  ar <- function() af_t_aristotle(n)
  list(
    list(key = "KOFF", lo = 0.05, hi = 10, log = TRUE, target = 0.69,
         f = function() af_t_race7(n)[["conv48"]], what = "RACE 7: spontaneous conversion < 48 h"),
    list(key = "pheno:persistent:T0", lo = 0.005, hi = 5, log = TRUE, target = 0.525,
         f = function() af_t_flecsl(n, "none"), what = "Flec-SL: freedom at 4 weeks without AAD"),
    list(key = "EE_AMI", lo = 0, hi = 0.8, log = FALSE, target = 0.271,
         f = function() af_t_safet(n, "amiodarone", horizon = 1)$conv28, what = "SAFE-T amiodarone: spontaneous conversion by day 28"),
    list(key = "ET_AMI", lo = 0, hi = 0.995, log = FALSE, target = 0.5,
         f = function() safet_S("amiodarone", 809)$S, what = "SAFE-T amiodarone: median time to recurrence 809 d"),
    list(key = "ET_FLE", lo = 0, hi = 0.99, log = FALSE, target = log(0.702) / log(0.525),
         f = function() log(af_t_flecsl(n, "flecainide")) / log(af_t_flecsl(n, "none")),
         what = "Flec-SL: 4-week hazard ratio flecainide vs none (ln S ratio 0.55)"),
    list(key = "ET_MET", lo = 0, hi = 0.95, log = FALSE, target = log(1 - 0.487) / log(1 - 0.599),
         f = function() { k <- af_t_kuhlkamp(n); log(1 - k[["met"]]) / log(1 - k[["pla"]]) },
         what = "Kuhlkamp 2000: 6-month hazard ratio metoprolol vs placebo (0.73)"),
    list(key = "pheno:paroxysmal:T0", lo = 0.05, hi = 8, log = TRUE, target = 0.678,
         f = function() af_t_earlyaf(n, "aad"), what = "EARLY-AF: 1-year recurrence on AAD"),
    list(key = "ABL_DEB", lo = 0, hi = 0.4, log = FALSE, target = 0.59,
         f = function() af_t_staraf(n), what = "STAR AF II: freedom at 18 months after PVI (persistent)"),
    list(key = "RF_AF", lo = 0.01, hi = 30, log = TRUE, target = 0.247,
         f = function() af_t_caraf(n)[["y5"]], what = "CARAF: progression to chronic AF at 5 years"),
    list(key = "camera:DEF_AF", lo = 2, hi = 60, log = FALSE, target = 18,
         f = function() af_t_camera(n)[["abl"]], what = "CAMERA-MRI: LVEF change 6 months after ablation"),
    list(key = "pop:sd_VKN", lo = 0.02, hi = 1.5, log = TRUE, target = 62.2,
         f = function() ar()$ttr, what = "ARISTOTLE: warfarin time in therapeutic range (%)"),
    list(key = "EI_W", lo = 0.2, hi = 0.999, log = FALSE, target = 1.13,
         f = function() ar()$is_warf, what = "ARISTOTLE warfarin: ischaemic stroke/SE (%/yr)"),
    list(key = "EC_API", lo = 5, hi = 1000, log = TRUE, target = 1.03,
         f = function() ar()$is_apix, what = "ARISTOTLE apixaban: ischaemic stroke/SE (%/yr)"),
    list(key = "R_MB", lo = 0.1, hi = 5, log = TRUE, target = 3.09,
         f = function() ar()$mb_warf, what = "ARISTOTLE warfarin: major bleeding (%/yr)"),
    list(key = "BI_API", lo = 0, hi = 5, log = FALSE, target = 2.13,
         f = function() ar()$mb_apix, what = "ARISTOTLE apixaban: major bleeding (%/yr)"),
    list(key = "BC_W", lo = 0, hi = 3, log = FALSE, target = 0.80,
         f = function() ar()$ich_warf, what = "ARISTOTLE warfarin: intracranial haemorrhage (%/yr)"),
    list(key = "BC_API", lo = 0, hi = 3, log = FALSE, target = 0.33,
         f = function() ar()$ich_apix, what = "ARISTOTLE apixaban: intracranial haemorrhage (%/yr)"),
    list(key = "R_DTH", lo = 0.5, hi = 8, log = FALSE, target = 3.94,
         f = function() ar()$dth_warf, what = "ARISTOTLE warfarin: all-cause death (%/yr)")
  )
}

af_fit_hylek <- function() {
  # Shape only: with EI_W anchored to ARISTOTLE, odds at INR 1.3 vs 2.0 cannot exceed
  # 1/(1 - EI_W); the steepness N_W is fixed (2.6) and only I50_W is fitted.
  obs <- c(`1.3` = 6.0, `1.5` = 3.3, `1.7` = 2.0)
  ff <- function(th) {
    p <- modifyList(as.list(param(af_mod)), list(I50_W = exp(th)))
    sum((log(af_hylek_rr(as.numeric(names(obs)), p)) - log(obs))^2)
  }
  o <- optimize(ff, log(c(0.1, 3)))
  af_set("I50_W", exp(o$minimum))
}

af_fit <- function(n = 100, sweeps = 2, keys = NULL, verbose = TRUE) {
  tg <- af_fit_targets(n)
  if (!is.null(keys)) tg <- Filter(function(t) t$key %in% keys, tg)
  for (sw in seq_len(sweeps)) for (t in tg) {
    g <- function(x) { af_set(t$key, if (t$log) exp(x) else x); t$f() - t$target }
    lo <- if (t$log) log(t$lo) else t$lo; hi <- if (t$log) log(t$hi) else t$hi
    x0 <- af_get(t$key); x0 <- if (t$log) log(x0) else x0
    glo <- g(lo); ghi <- g(hi)
    if (sign(glo) == sign(ghi)) {
      x <- if (abs(glo) < abs(ghi)) lo else hi
      if (verbose) message(sprintf("  [%s] no root in bounds; set to bound", t$key))
    } else x <- uniroot(g, c(lo, hi), tol = 1e-3 * max(1, abs(hi - lo)))$root
    af_set(t$key, if (t$log) exp(x) else x)
    if (verbose) message(sprintf("sweep %d  %-22s = %8.4g   (%s -> %.3f vs %.3f)", sw, t$key,
                                 af_get(t$key), t$what, t$f() + 0, t$target))
  }
  invisible(sapply(tg, function(t) af_get(t$key)))
}

## =============================================================================
## Validation: fitted, held-out and structural checks -> af_calibration.csv
## =============================================================================
af_validate <- function(n = 200, write = TRUE) {
  rows <- list()
  add <- function(area, target, model, lo, hi, type, src) {
    rows[[length(rows) + 1]] <<- data.frame(area = area, target = target, model = signif(model, 4),
      lower = lo, upper = hi, pass = is.finite(model) && model >= lo && model <= hi, type = type, source = src)
  }
  ## --- structural ---
  for (ph in c("paroxysmal", "persistent")) {
    o <- af_run(ph, list(), 3650, list(RF0 = 0, RF_AF = 0), delta = 3650)
    d <- max(abs(unlist(o[2, c("PAF", "ER", "LAVI", "LVEF")]) - unlist(o[1, c("PAF", "ER", "LAVI", "LVEF")])))
    add("Structural", sprintf("Untreated drift over 10 y, %s reference, fibrosis growth frozen (max abs)", ph),
        d, 0, 1e-4, "structural", "fixed point by construction (af_init)")
  }
  ## same substrate, two attractors (bistability): persistent reference cardioverted with triggers off
  o <- af_run("persistent", list(), 400, list(T0 = 1e-6, RF0 = 0, RF_AF = 0), proc = data.frame(time = 10, kind = "cv"))
  add("Structural", "Bistability: persistent substrate stays in SR after cardioversion when triggers are absent (PAF day 400)",
      o$PAF[o$time == 400], 0, 0.01, "structural", "AF begets AF (Wijffels 1995): two attractors")
  o <- af_run("persistent", list(), 30, proc = data.frame(time = 0, kind = "cv"), delta = 0.5)
  add("Structural", "Reverse electrical remodelling: ER_S remaining 7 days after cardioversion (fraction of day 0)",
      o$ER_S[o$time == 7] / o$ER_S[o$time == 0], 0, 0.25, "structural", "Yu 1999: ERP recovers over ~4 days")
  o <- af_run("paroxysmal", c(af_std("apixaban"), list(af_dose("warfarin", af_warf_dose(), 1, 0, 365))), 365)
  u <- af_run("paroxysmal", list(), 365)
  add("Structural", "Anticoagulants leave rhythm unchanged (max |delta PAF| vs untreated over 1 y)", max(abs(o$PAF - u$PAF)), 0, 1e-6,
      "structural", "no rhythm effect by design")

  ## --- PK ---
  pk <- af_t_apix_pk()
  add("PK", "Apixaban 5 mg BID steady-state Cmax (ng/mL)", pk[["cmax"]], 150, 190, "fitted", "Label/ARISTOTLE: median 171")
  add("PK", "Apixaban 5 mg BID steady-state Cmin (ng/mL)", pk[["cmin"]], 90, 116, "fitted", "Label/ARISTOTLE: median 103")
  wd <- af_warf_dose()
  add("PK", "Warfarin maintenance dose for INR 2.5, CYP2C9*1/*1 VKORC1 G/G age 71 (mg/day)", wd, 4, 7, "held-out",
      "Hamberg 2007 model; Sanoski 2002 mean 5.2 mg/day")
  o <- af_run("persistent", list(af_dose("warfarin", 5, 1, 0, 30)), 30)
  add("PK", "INR after 7 days of warfarin 5 mg/day", o$INR_T[o$time == 7], 1.5, 2.6, "held-out", "Hamberg 2007 INR onset (delay MTT 120 h)")
  wa <- af_warf_dose(list(DDI_AMI = 0)); wb <- {
    o <- af_run("persistent", af_std("amiodarone"), 120); fa <- o$C_AMIT[o$time == 120] / (af_get("EC_AMI") + o$C_AMIT[o$time == 120])
    af_warf_dose(list(CL_SW = 4.18 * (1 - af_get("DDI_AMI") * fa)))
  }
  add("PK", "Warfarin dose reduction on amiodarone 200 mg/day maintenance (%)", 100 * (1 - wb / wa), 20, 44, "held-out",
      "Sanoski 2002: ~30 % at 200 mg/day, 44 % peak")
  o1 <- af_run("persistent", af_std("digoxin"), 90); o2 <- af_run("persistent", c(af_std("digoxin"), af_std("amiodarone")), 90)
  add("PK", "Serum digoxin 0.25 mg/day, trough day 90 (ng/mL)", o1$C_DIG[o1$time == 90], 0.5, 1.1, "held-out", "Rathore 2003 / DIG: 0.5-1.1")
  add("PK", "Digoxin fold-rise with amiodarone (day 90)", o2$C_DIG[o2$time == 90] / o1$C_DIG[o1$time == 90], 1.3, 2.5,
      "held-out", "Oetgen 1984: 0.6 -> 1.2 ng/mL")
  o <- af_run("persistent", af_std("amiodarone", stop = 365), 365 + 300, delta = 1)
  add("PK", "Amiodarone plasma trough at 1 year on 200 mg/day (mg/L)", o$C_AMI[o$time == 365], 0.5, 2.5, "held-out", "Latini 1984 therapeutic range")
  c1 <- o$C_AMI[o$time == 365 + 100]; c2 <- o$C_AMI[o$time == 365 + 300]
  add("PK", "Amiodarone terminal half-life after stopping (days)", 200 * log(2) / log(c1 / c2), 25, 110, "held-out",
      "Latini 1984: up to ~100 days after long-term therapy")
  o <- af_run("persistent", af_std("flecainide"), 10, delta = 1 / 24)
  x <- o[o$time >= 9 & o$time <= 9.5, ]
  add("PK", "Flecainide 100 mg BID steady-state trough (mg/L)", min(x$C_FLE), 0.2, 1.0, "held-out", "Conard 1984; therapeutic 0.2-1.0")
  add("PK", "Flecainide half-life (h)", 24 * log(2) * af_get("V_FLE") / af_get("CL_FLE"), 12, 27, "held-out", "Conard 1984: ~20 h")
  add("PK", "Metoprolol half-life (h)", 24 * log(2) * af_get("V_MET") / af_get("CL_MET"), 3, 7, "held-out", "Regardh 1980: 3-4 h")

  ## --- rate control (Farshi 1999, 24-h mean VR) ---
  vr <- function(r) { o <- af_run("persistent", af_std(r), 30, delta = 1 / 24); mean(o$VR_AF[o$time >= 20]) }
  add("Rate", "24-h mean VR on digoxin 0.25 mg (bpm)", vr("digoxin"), 76, 82, "fitted", "Farshi 1999: 78.9")
  add("Rate", "24-h mean VR on diltiazem CD 240 mg (bpm)", vr("diltiazem"), 77, 83, "fitted", "Farshi 1999: 80.0")
  add("Rate", "24-h mean VR on beta-blocker (metoprolol 100 mg ~ atenolol 50 mg) (bpm)", vr("metoprolol"), 73, 79, "fitted", "Farshi 1999: atenolol 75.9")
  add("Rate", "24-h mean VR on digoxin + diltiazem (bpm)", vr("dig_dil"), 64, 71, "held-out", "Farshi 1999: 67.3")
  add("Rate", "24-h mean VR on digoxin + beta-blocker (bpm)", vr("dig_met"), 62, 68, "held-out", "Farshi 1999: 65.0")
  o1 <- af_run("persistent", af_std("metoprolol"), 30, list(SYMP = 1.3)); o2 <- af_run("persistent", list(), 30, list(SYMP = 1.3))
  add("Rate", "VR ratio metoprolol/placebo after relapse (resting ECG)", o1$VR_AF[31] / o2$VR_AF[31], 0.85, 0.98, "held-out",
      "Kuhlkamp 2000: 98 vs 107 bpm (0.92)")

  ## --- rhythm ---
  a <- af_t_safet(n, "placebo", horizon = 13); b <- af_t_safet(n, "amiodarone", horizon = 809)
  add("Rhythm", "SAFE-T placebo: freedom at 13 d after cardioversion (median 13 d -> 50 %)", 100 * af_mean_at(af_shift(a$tr, 28), "SURV", 13), 40, 60, "held-out", "Singh 2005 (treatment received)")
  add("Rhythm", "SAFE-T placebo: spontaneous conversion by day 28 (%)", 100 * a$conv28, 0, 3, "held-out", "Singh 2005: 0.8 %")
  add("Rhythm", "SAFE-T amiodarone: spontaneous conversion by day 28 (%)", 100 * b$conv28, 22, 32, "fitted", "Singh 2005: 27.1 %")
  add("Rhythm", "SAFE-T amiodarone: freedom at 809 d (median 809 d -> 50 %)", 100 * af_mean_at(af_shift(b$tr, 28), "SURV", 809), 40, 60, "fitted", "Singh 2005 (treatment received)")
  fl <- af_t_flecsl(n, "flecainide"); fn <- af_t_flecsl(n, "none")
  add("Rhythm", "Flec-SL: 4-week hazard ratio flecainide vs none", log(fl) / log(fn), 0.45, 0.65, "fitted", "Kirchhof 2012: ln(0.702)/ln(0.525) = 0.55")
  add("Rhythm", "Flec-SL: freedom at 4 weeks without AAD (%)", 100 * fn, 47, 58, "fitted", "Kirchhof 2012: 52.5 %")
  add("Rhythm", "Flec-SL: freedom at 4 weeks on flecainide (%)", 100 * fl, 62, 78, "held-out", "Kirchhof 2012: 70.2 %")
  k <- af_t_kuhlkamp(n)
  add("Rhythm", "Kuhlkamp: 6-month hazard ratio metoprolol vs placebo", log(1 - k[["met"]]) / log(1 - k[["pla"]]), 0.6, 0.85, "fitted", "Kuhlkamp 2000: 0.73")
  add("Rhythm", "Kuhlkamp: 6-month relapse on placebo (%)", 100 * k[["pla"]], 53, 67, "held-out", "Kuhlkamp 2000: 59.9 %")
  add("Rhythm", "CTAF: recurrence on amiodarone at 16 months (%)", 100 * af_t_ctaf(n), 28, 42, "held-out", "Roy 2000: 35 %")
  r7 <- af_t_race7(n)
  add("Rhythm", "RACE 7: spontaneous conversion within 48 h (%)", 100 * r7[["conv48"]], 64, 74, "fitted", "Pluymaekers 2019: 69 %")
  add("Rhythm", "RACE 7: recurrence within 4 weeks (%)", 100 * r7[["rec4w"]], 23, 37, "held-out", "Pluymaekers 2019: 30 %")
  add("Rhythm", "EARLY-AF: 1-year recurrence on AAD (%)", 100 * af_t_earlyaf(n, "aad"), 62, 74, "fitted", "Andrade 2021: 67.8 %")
  add("Rhythm", "EARLY-AF: 1-year recurrence after cryoablation (%)", 100 * af_t_earlyaf(n, "ablation"), 37, 49, "held-out", "Andrade 2021: 42.9 %")
  add("Rhythm", "STAR AF II: freedom 18 months after PVI, persistent (%)", 100 * af_t_staraf(n), 52, 66, "fitted", "Verma 2015: 59 %")
  dc <- af_t_decaaf(max(60, n / 2))
  lims <- rbind(c(7.6, 29.6), c(24.3, 42.9), c(35.5, 57.5), c(32.8, 72.2)); obs <- c(15.3, 32.6, 45.9, 51.1)
  for (i in 1:4) add("Rhythm", sprintf("DECAAF: recurrence by day 325, Utah stage %d (%%)", i), 100 * dc[[i]], lims[i, 1], lims[i, 2],
                     "held-out", sprintf("Marrouche 2014: %.1f %% (95 %% CI)", obs[i]))
  add("Rhythm", "DECAAF: recurrence increases monotonically with fibrosis stage", as.numeric(all(diff(dc) > 0)), 1, 1, "held-out", "Marrouche 2014: HR 1.06 per 1 % fibrosis")
  cr <- af_t_caraf(n)
  add("Rhythm", "CARAF: progression to chronic AF at 5 years (%)", 100 * cr[["y5"]], 20, 30, "fitted", "Kerr 2005: 24.7 %")
  add("Rhythm", "CARAF: progression to chronic AF at 1 year (%)", 100 * cr[["y1"]], 5, 12.5, "held-out", "Kerr 2005: 8.6 % (HATCH: 15 %)")
  cm <- af_t_camera(min(n, 100))
  add("LV", "CAMERA-MRI: LVEF change 6 months after ablation (points)", cm[["abl"]], 14, 22, "fitted", "Prabhu 2017: +18 +/- 13")
  add("LV", "CAMERA-MRI: LVEF change with continued rate control (points)", cm[["rate"]], 0, 9, "held-out", "Prabhu 2017: +4.4 +/- 13")
  add("LV", "CAMERA-MRI: AF burden 6 months after ablation (%)", cm[["burden"]], 0, 7, "held-out", "Prabhu 2017: 1.6 +/- 5.0 %")
  o <- af_run("persistent", list(), 366, proc = data.frame(time = 1, kind = "abl"), par = list(T0 = 1e-4))
  add("LV", "LA volume index 12 months after successful ablation (% change)", 100 * (o$LAVI[o$time == 366] / o$LAVI[1] - 1), -25, -5, "held-out",
      "Jeevanantham 2010: LA volume falls after successful ablation")
  o <- af_run("persistent", list(), 60, proc = data.frame(time = 1, kind = "cv"), par = list(T0 = 1e-4))
  add("LV", "NT-proBNP change 60 days after successful cardioversion (%)", 100 * (o$NTPRO[o$time == 60] / o$NTPRO[1] - 1), -85, -40,
      "structural", "assumed AF fold-rise NT_AF (no calibration source)")

  ## --- anticoagulation ---
  ar <- af_t_aristotle(n)
  add("Stroke", "ARISTOTLE warfarin: time in therapeutic range (%)", ar$ttr, 58, 66, "fitted", "Granger 2011: 62.2 %")
  add("Stroke", "ARISTOTLE warfarin: ischaemic stroke/SE (%/yr)", ar$is_warf, 0.95, 1.30, "fitted", "Granger 2011: 1.60 - 0.47 haemorrhagic = 1.13")
  add("Stroke", "ARISTOTLE apixaban: ischaemic stroke/SE (%/yr)", ar$is_apix, 0.85, 1.20, "fitted", "Granger 2011: 1.27 - 0.24 = 1.03")
  add("Stroke", "ARISTOTLE warfarin: major bleeding (%/yr)", ar$mb_warf, 2.8, 3.4, "fitted", "Granger 2011: 3.09")
  add("Stroke", "ARISTOTLE apixaban: major bleeding (%/yr)", ar$mb_apix, 1.9, 2.4, "fitted", "Granger 2011: 2.13")
  add("Stroke", "ARISTOTLE warfarin: ICH (%/yr)", ar$ich_warf, 0.65, 0.95, "fitted", "Granger 2011: 0.80")
  add("Stroke", "ARISTOTLE apixaban: ICH (%/yr)", ar$ich_apix, 0.25, 0.42, "fitted", "Granger 2011: 0.33")
  add("Stroke", "ARISTOTLE warfarin: death (%/yr)", ar$dth_warf, 3.7, 4.2, "fitted", "Granger 2011: 3.94")
  add("Stroke", "ARISTOTLE apixaban: death (%/yr)", ar$dth_apix, 3.15, 3.90, "held-out", "Granger 2011: 3.52 (HR 0.89, 0.80-0.99)")
  add("Stroke", "Warfarin RRR vs no antithrombotic, trial conditions (%)", 100 * (1 - ar$is_warf / ar$is_none), 49, 74, "held-out", "Hart 2007: 64 % (49-74)")
  hy <- af_hylek_rr(c(1.3, 1.5, 1.7))
  add("Stroke", "Stroke odds INR 1.3 vs 2.0", hy[1], 3.6, 9.8, "held-out", "Hylek 1996: 6.0 (3.6-9.8)")
  add("Stroke", "Stroke odds INR 1.5 vs 2.0", hy[2], 2.4, 4.6, "held-out", "Hylek 1996: 3.3 (2.4-4.6)")
  add("Stroke", "Stroke odds INR 1.7 vs 2.0", hy[3], 1.6, 2.4, "held-out", "Hylek 1996: 2.0 (1.6-2.4)")
  av <- af_t_averroes(n)
  add("Stroke", "AVERROES: stroke/SE hazard ratio apixaban vs aspirin", av[["hr_stroke"]], 0.32, 0.62, "held-out", "Connolly 2011: 0.45 (0.32-0.62)")
  add("Stroke", "AVERROES: major-bleeding hazard ratio apixaban vs aspirin", av[["hr_mb"]], 0.74, 1.75, "held-out", "Connolly 2011: 1.13 (0.74-1.75)")
  add("Stroke", "AVERROES: ICH ratio apixaban vs aspirin", av[["hr_ich"]], 0.38, 1.90, "held-out", "Connolly 2011: 11 vs 13 events")
  pa <- af_run("paroxysmal", list(), 365); pe <- af_run("persistent", list(), 365)
  add("Stroke", "Untreated ischaemic stroke ratio persistent/permanent vs paroxysmal", pe$H_IS[366] / pa$H_IS[366], 1.3, 2.6, "held-out",
      "Vanassche 2015: adjusted HR 1.83 (permanent vs paroxysmal)")

  res <- do.call(rbind, rows)
  if (write) write.csv(res, "af_calibration.csv", row.names = FALSE)
  res
}

## =============================================================================
## Script entry point
## =============================================================================
if (sys.nframe() == 0L) {
  t0 <- Sys.time()
  sink_file <- "af_validation_output.txt"
  sc <- af_scenarios(365)
  ss <- af_scenario_summary(sc)
  write.csv(ss, "af_scenarios.csv", row.names = FALSE)
  v <- af_validate(n = 200)
  sink(sink_file)
  cat("Atrial fibrillation QSP v2 — scenario summary and validation\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "| mrgsolve", as.character(packageVersion("mrgsolve")), "|", R.version.string, "\n\n")
  cat("Fitted parameters:\n")
  fp <- c("KOFF", "EE_AMI", "ET_AMI", "ET_FLE", "ET_MET", "PVC_INF", "ABL_DEB", "RF_AF", "EI_W", "EC_API", "R_MB",
          "BI_API", "BC_W", "BC_API", "R_DTH", "EV_MET", "EV_DIL", "EV_DIG")
  print(signif(unlist(as.list(param(af_mod))[fp]), 4))
  cat(sprintf("T0 paroxysmal %.4g, persistent %.4g; sd_VKN %.4g; CAMERA DEF_AF %.4g\n\n",
              AF_PHENO$paroxysmal$T0, AF_PHENO$persistent$T0, AF_POP$sd_VKN, AF_CAMERA$DEF_AF))
  cat("Scenarios (reference patients, 1 year):\n"); print(as.data.frame(ss), row.names = FALSE)
  cat("\nValidation checks:\n"); print(v[, c("area", "target", "model", "lower", "upper", "pass", "type")], row.names = FALSE)
  cat(sprintf("\n%d/%d checks pass (fitted %d/%d, held-out %d/%d, structural %d/%d) in %.1f min\n",
              sum(v$pass), nrow(v), sum(v$pass[v$type == "fitted"]), sum(v$type == "fitted"),
              sum(v$pass[v$type == "held-out"]), sum(v$type == "held-out"),
              sum(v$pass[v$type == "structural"]), sum(v$type == "structural"),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  sink()
  cat(readLines(sink_file), sep = "\n")
}
