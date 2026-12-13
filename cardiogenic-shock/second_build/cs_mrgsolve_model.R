# =============================================================================
# Cardiogenic Shock (AMI-CS) — QSP / mrgsolve model, v2.0
# 심인성 쇼크 (급성 심근경색 동반) QSP 모델 v2.0
# -----------------------------------------------------------------------------
# v2 was rebuilt during the 2026-12-13 validation (see cs_validation_report.md).
# v1 did not parse; once patched, untreated MAP fell 62 -> 10 mmHg and every
# treatment arm (including Impella and ECMO) had 30-day survival < 1e-100.
#
# Time unit : hours.  t = 0 is coronary occlusion (onset of the infarct).
# Volumes   : mL (stressed volume).  Pressures: mmHg.  Flows: mL/min inside the
#             circulation, reported as L/min.  Drug concentrations: ng/mL
#             (vasopressin: mU/L).  Infusions: ug/kg/min (vasopressin U/min).
#
# Structure (30 ODE states)
#   PK (10)        NE, EPI, DA, DOBU, MIL, LEVO, OR-1855 pool, OR-1896, AVP,
#                  plus PRESS: a MAP-targeted vasopressor titration controller
#                  (ug/kg/min NE-equivalent) that drives NE, EPI or DA.
#   Circulation(3) stressed volumes of systemic arteries, systemic veins and
#                  the pulmonary circuit; closed loop, volume-conserving.
#                  LV and RV are time-varying-elastance pumps:
#                    SV = EDV(P_fill) - ESV,  EDV saturating in filling
#                    pressure (EDPVR), ESV = V0 + P_eject / Ees.
#                  IABP lowers LV ejection pressure and augments coronary
#                  perfusion; Impella CP moves LV->aorta flow on its H-Q curve;
#                  VA-ECMO moves venous->arterial flow (raises LV afterload).
#   Myocardium(3)  ISC (ischaemic viable), NECR (necrotic), STUN (stunned);
#                  necrosis speed scales with O2 demand/supply (HR x PVA vs
#                  coronary perfusion pressure); revascularisation converts ISC
#                  to stunned myocardium, which recovers over days.  Global
#                  hypoperfusion stuns remote myocardium (the CS spiral).
#   Neurohormonal SNS (baroreflex), ANG (RAAS)
#   Inflammation  DAMP, IL-6, NO (iNOS vasoplegia, myocardial depression)
#   Volume        VTOT stressed blood volume (fluids, urine, capillary leak),
#                 ISF leaked interstitial fluid (lymphatic return)
#   Organs        LAC (lactate), KINJ (kidney injury), CRM (creatinine mass),
#                 LINJ (liver injury)
#   Outcomes      CUMHAZ (mortality hazard: lactate, organ injury, pressor dose,
#                 post-arrest brain injury, device complications), ARRH
#                 (arrhythmia hazard), AUCNE (cumulative NE-equivalent exposure)
#
# Virtual trials: cs_vpop() draws patients, cs_screen() applies trial entry
# criteria at the start of care, cs_trial_arm() returns per-patient 30-day
# expected mortality (1 - exp(-CUMHAZ)) and post-day-30 mortality from a
# residual-EF-scaled late hazard (cs_late_mort).
#
# The healthy (AAR = 0) subject is an exact fixed point: every derived
# constant in $MAIN is computed from the normal set point so all derivatives
# are 0 at t = 0.
#
# Parameter tags: [LIT] literature/label value, [FIT] fitted to one published
# number (cs_fit.R -> cs_fit.csv), [ASM] modelling assumption, [COV] patient
# covariate / virtual-patient variable.
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
  library(tibble)
})

cs_model_dir <- local({
  f <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NA)
  if (is.na(f)) getwd() else dirname(f)
})

cs_code <- '
$PROB Cardiogenic shock after acute MI: closed-loop circulation, myocardium,
neurohormonal/inflammatory feedback, organ injury, drug PK/PD and MCS (v2.0)

$PARAM
// ---------------- patient / normal set point [LIT physiology] -------------
BW = 80, BSA = 1.95, HB = 13.5, SAO2N = 0.97
HR0 = 72, CO0 = 5.0, MAPN = 90, RAPN = 5, PCWPN = 10, EDVN = 130, V0L = 10
P50L0 = 15, P50R = 10, EESR0 = 0.8, PVR = 1.2
CSA = 1.6, CSV = 100, CP = 14
GFR0 = 90, CR0 = 1.0, UO0 = 70, LAC0 = 1.0, IL6B = 3, ALT0 = 25
// ---------------- infarct / patient variables [COV] -----------------------
AAR = 0         // ischaemic area at risk (fraction of LV) at t = 0
NEC0 = 0        // prior infarct / completed necrosis (fraction of LV)
MVD = 1         // multivessel disease (1/0): remote ischaemia threshold
RSF = 1         // individual vascular tone multiplier
INFL = 1        // individual inflammatory gain multiplier
ARREST = 0      // resuscitated cardiac arrest before randomisation (1/0)
// ---------------- myocardium [ASM unless noted] ---------------------------
KNEC = 0.16     // 1/h necrosis of ISC at demand/supply 1 (Reimer wavefront ~6 h) [ASM]
KREP = 4        // 1/h ISC -> STUN after reperfusion [ASM]
KSTUN = 0.018   // 1/h stunning recovery at adequate perfusion (t1/2 ~1.6 d) [ASM]
STUNRES = 0.15  // residual function of stunned myocardium [ASM]
KREM = 0.01     // 1/h remote stunning per unit perfusion deficit [FIT]
CPPC = 45       // coronary perfusion pressure below which remote myocardium is ischaemic (MVD) [ASM]
STIFF = 2.0     // P50 increase per unit ischaemic+stunned fraction (diastolic stiffening) [ASM]
// ---------------- neurohormonal [ASM] -------------------------------------
KSNS = 3, GSNS = 2.0, KANG = 0.5, GANG = 2.0
HR_SNS = 0.40, RS_SNS = 0.12, RS_ANG = 0.15, VS_SNS = 0.12, INO_SNS = 0.05
HRMAX = 150
// ---------------- inflammation [ASM; IL-6 scale from Geppert 2006] --------
KDAMP = 0.15, SDN = 2.0, SDH = 0.6, GIL6 = 60, KIL6 = 0.5
KNO = 0.15, NOMAX = 1.2, EC50IL = 120, NODEP = 0.15, RSNO = 0.6
KLEAK = 15      // mL/h capillary leak at maximal IL-6 drive [ASM]
KREABS = 0.02   // 1/h lymphatic return of leaked fluid [ASM]
// ---------------- oxygen delivery / lactate --------------------------------
DO2C = 640      // mL/min critical DO2 for anaerobic lactate [FIT]
MICRO = 0.05    // microcirculatory raise of critical DO2 per NO unit [ASM]
KLAC = 1.2      // 1/h lactate turnover [LIT ~ t1/2 35 min]
PAN = 9.0       // anaerobic production gain [FIT]
PEPI = 3.0      // beta2 aerobic glycolysis gain (epinephrine) [FIT Levy 2018]
SPE = 0.008     // SaO2 fall per mmHg PCWP above 20 [ASM]
// ---------------- kidney / liver [ASM] -------------------------------------
RPPA = 65, KKI = 0.05, KKR = 0.004, KLI = 0.01, KLR = 0.01
// ---------------- outcome hazards --------------------------------------------
HB0 = 0.00003   // 1/h background in-hospital hazard [ASM]
HBRAIN = 0.007  // 1/h initial hypoxic brain injury hazard after arrest, decays with TBRAIN [ASM]
TBRAIN = 30     // h decay time of brain-injury hazard (withdrawal of care ~day 3-5) [ASM]
HLAC = 0.0062   // 1/h per mmol/L lactate above 2 [FIT IABP-SHOCK II control]
HORG = 0.004    // 1/h per unit mean organ injury [ASM]
HDEP = 0.0018   // 1/h per ug/kg/min NE-equivalent (pressor toxicity) [ASM]
ARR0 = 0.00012  // 1/h arrhythmia hazard at rest [FIT SOAP II NE arm]
ARRB = 1.7      // gain of arrhythmia hazard with beta1/D1 stimulation [ASM]
// device complication hazards while running (1/h) [ASM from bleeding/limb data]
HIABP = 0.00002, HIMP = 0.0004, HECMO = 0.00065
// ---------------- therapy timing / switches --------------------------------
TADM = 4        // h from occlusion to start of standard care (pressor titration)
REVT = 6        // h from occlusion to revascularisation
REVOK = 1       // 1 = reperfusion achieved (TIMI 3), 0 = none
MAPT = 68       // MAP target of pressor titration (mmHg)
KTIT = 0.010    // titration gain (ug/kg/min per mmHg per h)
PMAX = 1.0      // ceiling of pressor dose (ug/kg/min NE-eq)
PTYPE = 1       // pressor: 1 NE, 2 epinephrine, 3 dopamine
PRESSON = 1
TINO = 4, INODUR = 72          // inotrope start (h) and duration
DOBU_INF = 0, MIL_INF = 0, LEVO_INF = 0, LEVODUR = 24   // ug/kg/min
AVP_INF = 0                    // U/min
TDEV = 5, DEVDUR = 72          // MCS start (h) and duration
IABP = 0, IMP = 0, ECMO = 0
FIABP = 0.04, AUGIABP = 2     // afterload reduction (fraction) and diastolic augmentation (mmHg)
IMPQ0 = 5200, IMPK = 26        // Impella CP H-Q: Q = IMPQ0 - IMPK*(MAP - PCWP) mL/min
ECMOQ = 3500                   // VA-ECMO flow (mL/min)
FLUID = 0, FLUIDDUR = 6        // mL/h crystalloid from TADM
// ---------------- drug PK [LIT; see cs_references.md] ----------------------
CLNE = 80, VNE = 9.5           // L/h, L: CL 1.3 L/min, t1/2 ~5 min at SAPS II ~50 (Beloeil 2005)
CLEPI = 170, VEPI = 10
CLDA = 200, VDA = 12
CLDOB = 275, VDOB = 16         // CL 2.35 L/min/m2, V 0.2 L/kg, t1/2 2.4 min (Kates & Leier 1978)
CLMIL = 0.13, VMIL = 0.38      // L/kg/h, L/kg (label); renal fraction 0.8
FRMIL = 0.8
CLLEV = 0.18, VLEV = 0.2       // L/kg/h (3 mL/kg/min), L/kg: t1/2 0.8 h (label; Puttonen 2007/2008: 0.9 h)
FMLEV = 0.05, KTRLEV = 0.08    // fraction to OR-1855 via gut; transit 1/h
CLOR = 0.0086, VOR = 1.0       // OR-1896 L/kg/h, L/kg: t1/2 81 h in heart failure (Antila 2004)
CLAVP = 50, VAVP = 14          // L/h, L (t1/2 ~12 min)
// ---------------- receptor PD (ng/mL) [ASM, calibrated where tagged] -------
EC50NEA = 60, EC50NEB = 40, EC50EPIA = 80, EC50EPIB = 1.2, EC50EPIB2 = 0.4
EC50DOBB = 140, EC50DOBB2 = 450, EC50DAB = 60, EC50DAA = 260, EC50DAD = 15
IC50MIL = 170, GPDE = 0.55     // PDE3: cAMP amplification [FIT milrinone CI]
EMB1 = 0.95                    // max fractional Ees rise via beta1-cAMP [FIT dobutamine CI]
EMLEV = 0.45, EC50LEV = 25, EC50OR = 4   // Ca sensitisation (ng/mL)
EMA1 = 1.6, EMAVP = 0.4, EC50AVP = 60    // vasoconstriction
EMB2 = 0.35, EMPDEV = 0.35, EMKATP = 0.25, EMD1 = 0.10   // vasodilation
VSA1 = 0.18                    // venoconstriction (stressed-volume recruitment) by alpha1
VPDE = 0.20, VLEVV = 0.10      // venodilation (stressed -> unstressed volume) by PDE3 inhibition / levosimendan [ASM]
HRB1 = 0.30, HRPDE = 0.08      // chronotropy
LUSI = 0.15                    // lusitropy of PDE3/levosimendan (P50 reduction)
COSTINO = 0.5                  // O2 cost of inotropy (unloaded MVO2)

$CMT NE EPI DA DOBU MIL LEVO OR55 OR96 AVP PRESS
VSA VSV VP ISC NECR STUN SNS ANG DAMP IL6 NO VTOT LAC KINJ CRM LINJ
ISF CUMHAZ ARRH AUCNE

$GLOBAL
static inline double smax(double x) { return 0.5*(x + sqrt(x*x + 1e-10)); }
static inline double pos(double x) { return x > 0 ? x : 0.0; }

$MAIN
// ---- derived normal constants: the healthy subject is a fixed point ----
double SV0   = CO0*1000.0/HR0;                      // mL
double VML   = (EDVN - V0L)*(PCWPN + P50L0)/PCWPN;  // LV EDPVR asymptote
double EESL0 = MAPN/((EDVN - V0L) - SV0);           // mmHg/mL
double PPAN  = PCWPN + PVR*CO0;
double VMR   = (SV0 + PPAN/EESR0)*(RAPN + P50R)/RAPN;
double RS0   = (MAPN - RAPN)/(CO0*1000.0);          // mmHg*min/mL
double VS0   = CSA*MAPN + CSV*RAPN + CP*PCWPN;      // stressed volume
double CAO2N = 1.34*HB*SAO2N*10.0;                  // mL O2 / L
double ESVN  = MAPN/EESL0;
double PVA0  = HR0*(MAPN*SV0 + 0.5*MAPN*ESVN);
double CPP0  = 0.8*MAPN - PCWPN;
double VCR   = 0.6*BW*10.0;                         // dL creatinine space
double GCR   = GFR0*0.6*CR0;                        // mg/h production (GFR mL/min*60/100)

VSA_0  = CSA*MAPN;  VSV_0 = CSV*RAPN;  VP_0 = CP*PCWPN;
ISC_0  = AAR;  NECR_0 = NEC0;
SNS_0  = 1;  ANG_0 = 1;  NO_0 = 1;  IL6_0 = IL6B;  VTOT_0 = VS0;
LAC_0  = LAC0;  CRM_0 = CR0*VCR;

$ODE
double t = SOLVERTIME;
// ===================== PK =====================
double press = PRESS > 0 ? PRESS : 0.0;
double ne_r  = (PTYPE == 1 ? press : 0.0);
double epi_r = (PTYPE == 2 ? press : 0.0);
double da_r  = (PTYPE == 3 ? press*100.0 : 0.0);           // 100:1 NE-equivalent (SOAP II ceilings)
double inoon = (t >= TINO && t < TINO + INODUR) ? 1.0 : 0.0;
double levon = (t >= TINO && t < TINO + LEVODUR) ? 1.0 : 0.0;
double dob_r = DOBU_INF*inoon; double mil_r = MIL_INF*inoon; double lev_r = LEVO_INF*levon;
double avp_r = AVP_INF*inoon;

double cNE  = NE/VNE; double cEPI = EPI/VEPI; double cDA = DA/VDA; double cDOB = DOBU/VDOB;
double cMIL = MIL/(VMIL*BW); double cLEV = LEVO/(VLEV*BW); double cOR = OR96/(VOR*BW);
double cAVP = AVP/VAVP*1000.0;                             // mU/L

// ===================== receptors / drug effects =====================
double sB1  = cNE/EC50NEB + cEPI/EC50EPIB + cDOB/EC50DOBB + cDA/EC50DAB;
double sA1  = cNE/EC50NEA + cEPI/EC50EPIA + pow(cDA/EC50DAA, 2);
double sB2  = cEPI/EC50EPIB2 + cDOB/EC50DOBB2;
double fB1  = sB1/(1.0 + sB1); double fA1 = sA1/(1.0 + sA1); double fB2 = sB2/(1.0 + sB2);
double fD1  = cDA/(cDA + EC50DAD);
double iPDE = cMIL/(cMIL + IC50MIL);
double fLEV = cLEV/(cLEV + EC50LEV); double fOR = cOR/(cOR + EC50OR);
double fCaS = fLEV + fOR - fLEV*fOR;                       // same target: union
double fAVP = cAVP/(cAVP + EC50AVP);
double INOd = EMB1*fB1*(1.0 + GPDE*iPDE) + EMB1*GPDE*iPDE*0.5 + EMLEV*fCaS;  // fractional Ees rise from drugs
double DIL  = 1.0 + EMB2*fB2 + EMPDEV*iPDE + EMKATP*fCaS + EMD1*fD1;
double CON  = 1.0 + EMA1*fA1 + EMAVP*fAVP;

// ===================== myocardium =====================
double fNO   = NODEP*(NO - 1.0)/(NO);                    // myocardial depression by NO
double func  = 1.0 - NECR - ISC - (1.0 - STUNRES)*STUN;
if (func < 0.05) func = 0.05;
double EESL  = EESL0*func*(1.0 + INO_SNS*(SNS - 1.0) + INOd)*(1.0 - fNO);
double P50L  = P50L0*(1.0 + STIFF*(ISC + STUN + NECR))*(1.0 - LUSI*(iPDE > fCaS ? iPDE : fCaS));
double EESR  = EESR0*(1.0 + INO_SNS*(SNS - 1.0) + INOd)*(1.0 - fNO);
double HR    = HR0*(1.0 + HR_SNS*(SNS - 1.0) + HRB1*fB1 + HRPDE*iPDE);
if (HR > HRMAX) HR = HRMAX;

// ===================== circulation (closed loop) =====================
double RS   = RS0*RSF*(1.0 + RS_SNS*(SNS - 1.0))*(1.0 + RS_ANG*(ANG - 1.0))*CON/DIL/(1.0 + RSNO*(NO - 1.0));
double Psa  = VSA/CSA; double Psv = VSV/CSV; double Pp = VP/CP;
double devon = (t >= TDEV && t < TDEV + DEVDUR) ? 1.0 : 0.0;
double fI   = FIABP*IABP*devon;
double EDVl = VML*smax(Pp)/(smax(Pp) + P50L);
double ESVl = (1.0 - fI)*smax(Psa)/EESL;
double SVl  = smax(EDVl - ESVl);
double QLV  = HR*SVl;
double Qimp = IMP*devon*smax(IMPQ0 - IMPK*(Psa - Pp));
if (Pp < 2.0) Qimp = Qimp*smax(Pp)/2.0;                    // suction limit
double Qecmo = ECMO*devon*ECMOQ;
double PVRe = PVR*(1.0 - 0.3*iPDE);                        // Wood units
double EDVr = VMR*smax(Psv)/(smax(Psv) + P50R);
// RV ejects against PA pressure = Pp + PVR*QRV: solved exactly for QRV
double QRV  = HR*smax(EDVr - Pp/EESR)/(1.0 + HR*PVRe/(1000.0*EESR));
double Ppa  = Pp + PVRe*QRV/1000.0;
double Qs   = (Psa - Psv)/RS;
dxdt_VSA = 60.0*(QLV + Qimp + Qecmo - Qs);
dxdt_VSV = 60.0*(Qs - QRV - Qecmo) + 0.0;
dxdt_VP  = 60.0*(QRV - QLV - Qimp);
// stressed volume target: VTOT (+ venoconstriction) — veins exchange with
// the unstressed reservoir with a 5-min time constant
double VSTAR = VTOT*(1.0 + VS_SNS*(SNS - 1.0) + VSA1*fA1 - VPDE*iPDE - VLEVV*fCaS);
double vexch = 12.0*(VSTAR - (VSA + VSV + VP));
dxdt_VSV += vexch;

// ===================== oxygen supply/demand of the heart =====================
double PVA   = HR*(smax(Psa)*SVl + 0.5*smax(Psa)*(ESVl > 0 ? ESVl : 0.0));
double MVO2r = (PVA/PVA0)*(1.0 + COSTINO*INOd);
double CPP   = 0.8*Psa - Pp + AUGIABP*IABP*devon;
if (CPP < 5) CPP = 5;
double remI  = MVD*pos(MVO2r*CPPC/CPP - 1.0);              // remote perfusion deficit
double dsr   = MVO2r > 0.3 ? MVO2r : 0.3;
double reper = (REVOK > 0.5 && t >= REVT) ? 1.0 : 0.0;
double necr  = KNEC*dsr*ISC*(1.0 - reper);
double healthy = 1.0 - NECR - ISC - STUN; if (healthy < 0) healthy = 0;
double perfok = remI > 0 ? 1.0/(1.0 + 3.0*remI) : 1.0;
dxdt_ISC  = -necr - KREP*reper*ISC;
dxdt_NECR = necr;
dxdt_STUN = KREP*reper*ISC + KREM*remI*healthy - KSTUN*perfok*STUN;

// ===================== neurohormonal =====================
double snsT = 1.0 + GSNS*(MAPN - Psa)/MAPN; if (snsT < 0.3) snsT = 0.3;
dxdt_SNS = KSNS*(snsT - SNS);
double rpp  = Psa - Psv;
double angT = 1.0 + GANG*(MAPN - RAPN - rpp)/(MAPN - RAPN); if (angT < 0.3) angT = 0.3;
dxdt_ANG = KANG*(angT - ANG);

// ===================== oxygen delivery, lactate =====================
double Qsys  = Qs/1000.0;                                  // L/min to tissues
double sao2l = SAO2N - SPE*pos(Pp - 20.0); if (sao2l < 0.70) sao2l = 0.70;
double QLtot = (QLV + Qimp)/1000.0;
double sao2  = (QLtot*sao2l + Qecmo/1000.0*1.0)/(QLtot + Qecmo/1000.0 + 1e-6);
double DO2   = Qsys*1.34*HB*sao2*10.0;                     // mL/min
double do2c  = DO2C*(1.0 + MICRO*(NO - 1.0));
double OXDEF = pos(1.0 - DO2/do2c);
double fEPIb2 = cEPI/(cEPI + EC50EPIB2);

// ===================== inflammation =====================
dxdt_DAMP = SDN*necr*100.0 + SDH*OXDEF*10.0 - KDAMP*DAMP;
double il6T = IL6B + INFL*GIL6*DAMP/10.0;
dxdt_IL6  = KIL6*(il6T - IL6);
double il6x = IL6 - IL6B; if (il6x < 0) il6x = 0;
double noT  = 1.0 + NOMAX*il6x/(il6x + EC50IL);
dxdt_NO   = KNO*(noT - NO);

// ===================== liver, lactate =====================
double hepflow = Qsys/CO0; if (hepflow > 1.2) hepflow = 1.2;
double lacclr  = 0.15 + 0.85*(1.0 - LINJ)*sqrt(hepflow > 0.05 ? hepflow : 0.05);  // 15 % extra-hepatic (renal/muscle) clearance
dxdt_LAC  = KLAC*(LAC0*(1.0 + PAN*OXDEF + PEPI*fEPIb2) - LAC*lacclr);
dxdt_LINJ = KLI*(OXDEF + 0.5*pos(Psv - 12.0)/10.0)*(1.0 - LINJ) - KLR*LINJ;

// ===================== kidney, volume =====================
double rppf = (rpp - 20.0)/(RPPA - 20.0); if (rppf > 1) rppf = 1; if (rppf < 0) rppf = 0;
double cong = 1.0 - 0.03*pos(Psv - 10.0); if (cong < 0.3) cong = 0.3;
double GFR  = GFR0*(1.0 - KINJ)*rppf*cong;
dxdt_KINJ = KKI*(pos(1.0 - rpp/RPPA) + 0.25*pos(LAC - 2.0)/4.0)*(1.0 - KINJ) - KKR*KINJ;
double CR   = CRM/VCR;
dxdt_CRM  = GCR - GFR*0.6*CR;
double UO   = UO0*(GFR/GFR0)/(1.0 + 0.5*(ANG - 1.0 > 0 ? ANG - 1.0 : 0.0));
double fluid = (t >= TADM && t < TADM + FLUIDDUR) ? FLUID : 0.0;
double leak = KLEAK*INFL*il6x/(il6x + EC50IL)*(VTOT > 0 ? VTOT/VS0 : 0.0);
dxdt_ISF  = leak - KREABS*ISF;
double intake = UO;   // maintenance intake matched to urine output (euvolaemic baseline)
dxdt_VTOT = fluid + intake - UO - leak + KREABS*ISF;

// ===================== PK ODEs =====================
double gfrrel = GFR/GFR0;
dxdt_NE   = ne_r*BW*60.0  - CLNE*cNE;                       // ug ; ug/L = ng/mL
dxdt_EPI  = epi_r*BW*60.0 - CLEPI*cEPI;
dxdt_DA   = da_r*BW*60.0  - CLDA*cDA;
dxdt_DOBU = dob_r*BW*60.0 - CLDOB*cDOB;
dxdt_MIL  = mil_r*BW*60.0 - CLMIL*BW*(1.0 - FRMIL + FRMIL*gfrrel)*cMIL;
dxdt_LEVO = lev_r*BW*60.0 - CLLEV*BW*cLEV;
dxdt_OR55 = FMLEV*CLLEV*BW*cLEV - KTRLEV*OR55;
dxdt_OR96 = KTRLEV*OR55 - CLOR*BW*cOR;
dxdt_AVP  = avp_r*60.0 - CLAVP*AVP/VAVP;                   // U

// pressor titration controller (integral, with anti-windup)
// smooth anti-windup: up-titration slows as the dose nears PMAX, down-titration
// slows as it nears 0, so the controller has no switching discontinuity
double err  = MAPT - Psa;
double ctrl = KTIT*err*(err > 0 ? (1.0 - press/PMAX) : press/(press + 0.01));
if (PRESSON < 0.5 || t < TADM) ctrl = -2.0*PRESS;
dxdt_PRESS = ctrl;

// ===================== hazards =====================
double orgi = 0.5*(KINJ + LINJ);
double hdev = devon*(HIABP*IABP + HIMP*IMP + HECMO*ECMO);
double neq  = press;
dxdt_CUMHAZ = HB0 + HLAC*pos(LAC - 2.0) + HORG*orgi + HDEP*neq + hdev +
              ARREST*HBRAIN*exp(-t/TBRAIN);
dxdt_ARRH   = ARR0*(1.0 + ARRB*(fB1 + 0.5*fD1) + 0.5*(SNS > 1 ? SNS - 1.0 : 0.0));
dxdt_AUCNE  = neq;

$TABLE
double cNEo = NE/VNE; double cEPIo = EPI/VEPI; double cDOBo = DOBU/VDOB; double cDAo = DA/VDA;
double cMILo = MIL/(VMIL*BW); double cLEVo = LEVO/(VLEV*BW); double cORo = OR96/(VOR*BW);
double MAP  = Psa; double RAP = Psv; double PCWP = Pp; double mPAP = Ppa;
double COL  = QLV/1000.0;                  // native LV output (L/min)
double CO   = Qs/1000.0;                   // total systemic flow (L/min)
double CI   = CO/BSA;
double SVR  = RS*80000.0;                  // dyn*s/cm^5 (mmHg*min/mL x 80000)
double CPO  = MAP*CO/451.0;                // W
double PAPI = (Ppa - Pp*0.4)/ (Psv > 1 ? Psv : 1.0);
double EF   = SVl/(EDVl + V0L);
double LVEDV = EDVl + V0L;
double SVO2 = sao2 - (250.0/(CO > 0.3 ? CO : 0.3))/(1.34*HB*10.0);
double Creat = CR;
double ALT  = ALT0 + 4000.0*LINJ;
double SURV = exp(-CUMHAZ);
double PARRH = 1.0 - exp(-ARRH);
double NEEQ = press;
double VIS  = 100.0*press + DOBU_INF*inoon + 10.0*MIL_INF*inoon + 10000.0*AVP_INF*inoon/BW;  // Gaies VIS (NE/EPI x100, DA x1)
double SCAI = 1;
if (LAC > 2 || MAP < 65 || NEEQ > 0.01) SCAI = 3;
if (SCAI == 3 && (LAC > 5 || NEEQ > 0.3)) SCAI = 4;
if (LAC > 8 || MAP < 50 || NEEQ >= PMAX*0.98) SCAI = 5;
if (LAC <= 2 && MAP >= 65 && NEEQ <= 0.01 && CI < 2.2) SCAI = 2;

$CAPTURE MAP RAP PCWP mPAP COL CO CI SVR CPO EF LVEDV HR SVO2 DO2 OXDEF
Creat GFR UO ALT SURV PARRH NEEQ VIS SCAI CPP MVO2r remI Qimp Qecmo EESL
cNEo cEPIo cDOBo cDAo cMILo cLEVo cORo cAVP sao2
'

# ---- Compile -----------------------------------------------------------------
build_cs <- function(dir = tempdir()) {
  mcode("cs_qsp_v2", cs_code, project = dir, quiet = TRUE)
}

# ---- Fitted parameters (written by cs_fit.R) ---------------------------------
cs_apply_fit <- function(mod, file = file.path(cs_model_dir, "cs_fit.csv")) {
  if (file.exists(file)) {
    f <- utils::read.csv(file, stringsAsFactors = FALSE)
    p <- stats::setNames(as.list(f$value), f$parameter)
    if (!is.null(p$HLATE)) cs_late$HLATE <<- p$HLATE
    p <- p[names(p) %in% names(param(mod))]
    if (length(p)) mod <- param(mod, p)
  }
  mod
}

# ---- Typical AMI-CS patient --------------------------------------------------
# Large anterior infarct (AAR 0.45 of LV, prior necrosis 0.10), multivessel CAD.
cs_typical <- list(AAR = 0.45, NEC0 = 0.10, MVD = 1, RSF = 1, INFL = 1)

# ---- Therapeutic scenarios ---------------------------------------------------
# All arms: occlusion at t = 0, care from TADM = 4 h, NE titrated to MAP 65.
cs_scenarios <- list(
  "1 No revascularisation, no pressor (natural history)" =
    list(REVOK = 0, PRESSON = 0),
  "2 Medical stabilisation only (NE, no revasc)" =
    list(REVOK = 0),
  "3 Early PCI + NE (standard care)" =
    list(REVT = 6),
  "4 Early PCI + NE + dobutamine 5" =
    list(REVT = 6, DOBU_INF = 5),
  "5 Early PCI + NE + milrinone 0.375" =
    list(REVT = 6, MIL_INF = 0.375),
  "6 Early PCI + NE + levosimendan 0.1 (24 h)" =
    list(REVT = 6, LEVO_INF = 0.1),
  "7 Early PCI + epinephrine titrated" =
    list(REVT = 6, PTYPE = 2),
  "8 Early PCI + dopamine titrated" =
    list(REVT = 6, PTYPE = 3),
  "9 Early PCI + NE + IABP" =
    list(REVT = 6, IABP = 1),
  "10 Early PCI + NE + Impella CP" =
    list(REVT = 6, IMP = 1),
  "11 Early PCI + NE + VA-ECMO" =
    list(REVT = 6, ECMO = 1),
  "12 Early PCI + NE + vasopressin 0.03" =
    list(REVT = 6, AVP_INF = 0.03)
)

run_cs <- function(mod, pars = list(), end = 720, delta = 0.25) {
  p <- modifyList(cs_typical, pars)
  mod %>% param(p) %>% mrgsim(end = end, delta = delta, maxsteps = 200000,
                             hmax = 0.05, rtol = 1e-6, atol = 1e-8) %>%
    as_tibble()
}

run_cs_scenarios <- function(mod = NULL, end = 720, delta = 0.25,
                             scen = cs_scenarios) {
  if (is.null(mod)) mod <- cs_apply_fit(build_cs())
  bind_rows(lapply(names(scen), function(nm) {
    run_cs(mod, scen[[nm]], end = end, delta = delta) %>% mutate(Scenario = nm)
  }))
}

# ---- Virtual population ------------------------------------------------------
# AMI-CS virtual patients.  AAR (ischaemic area at risk), NEC0 (prior/completed
# necrosis), multivessel disease, vascular tone, inflammatory gain and
# resuscitated cardiac arrest vary between patients.  `sev` shifts AAR.
cs_vpop <- function(n, seed = 1, sev = 0, arrest_p = 0.45, mvd_p = 0.70) {
  set.seed(seed)
  tibble(
    ID     = seq_len(n),
    AAR    = pmin(0.70, pmax(0.15, rnorm(n, 0.40 + sev, 0.09))),
    NEC0   = pmin(0.30, pmax(0.00, rnorm(n, 0.08, 0.06))),
    MVD    = rbinom(n, 1, mvd_p),
    RSF    = exp(rnorm(n, 0, 0.12)),
    INFL   = exp(rnorm(n, 0, 0.45)),
    ARREST = rbinom(n, 1, arrest_p)
  )
}

cs_sim_opts <- list(maxsteps = 100000, rtol = 1e-6, atol = 1e-8)

# Admission (randomisation) values at t = TADM under no therapy; used to apply
# trial inclusion criteria, e.g. crit = quote(LAC > 2 & (MAP < 70 | CI < 2.2)).
cs_screen <- function(mod, pop, tadm = 4, crit = quote(LAC >= 2 | MAP < 65)) {
  out <- mrgsim_df(param(mod, PRESSON = 0, REVOK = 0), idata = as.data.frame(pop),
                   end = tadm, delta = tadm, maxsteps = 2e6, rtol = 1e-6, atol = 1e-8,
                   outvars = c("MAP", "CI", "LAC", "PCWP", "HR", "EF"))
  adm <- as_tibble(out) %>% filter(time == tadm) %>% select(-time)
  keep <- adm %>% filter(!!crit)
  pop %>% semi_join(keep, by = "ID") %>% left_join(adm, by = "ID", suffix = c("", ".adm"))
}

# Late (post-day-30) mortality: survivors carry a hazard scaled by residual EF.
cs_late <- list(HLATE = 0.00055, BLEF = 1.0)   # 1/day; overwritten by cs_fit.csv
cs_late_mort <- function(s30, ef30, day, late = cs_late) {
  h <- late$HLATE*(1 + late$BLEF*pmax(0, 0.40 - ef30)/0.10)
  1 - s30*exp(-h*pmax(0, day - 30))
}

# One trial arm: returns per-patient outcomes
# `rev_p`: probability that revascularisation restores flow (TIMI 3) in each
# patient (drawn reproducibly per ID with `rev_seed`).
cs_trial_arm <- function(mod, pop, arm = list(), end = 720, late = cs_late,
                         rev_p = 0.88, rev_seed = 99) {
  idata <- as.data.frame(pop %>% select(ID, AAR, NEC0, MVD, RSF, INFL, ARREST))
  set.seed(rev_seed); u <- runif(nrow(idata))
  if (is.null(arm$REVOK)) idata$REVOK <- as.numeric(u < rev_p)
  m <- param(mod, arm)
  out <- mrgsim_df(m, idata = idata, end = end, delta = 1, maxsteps = 2e6,
                   rtol = 1e-6, atol = 1e-8,
                   outvars = c("CUMHAZ", "ARRH", "LAC", "MAP", "CI", "PCWP", "HR",
                               "EF", "NEEQ", "Creat", "STUN", "NECR", "SURV", "CPO"))
  out <- as_tibble(out)
  tadm <- if (!is.null(arm$TADM)) arm$TADM else 4
  out %>% group_by(ID) %>% summarise(
    S30     = SURV[time == end],
    M30     = 1 - S30,
    M180    = cs_late_mort(S30, EF[time == end], 180, late),
    M365    = cs_late_mort(S30, EF[time == end], 365, late),
    EF30    = EF[time == end],
    PARR    = 1 - exp(-ARRH[time == end]),
    LAC8    = LAC[time == tadm + 8],  LAC24 = LAC[time == tadm + 24],
    LAC0    = LAC[time == tadm],
    MAP24   = MAP[time == tadm + 24], CI24 = CI[time == tadm + 24],
    HR24    = HR[time == tadm + 24],  PCWP24 = PCWP[time == tadm + 24],
    NEmax   = max(NEEQ),
    REFR    = as.numeric(max(NEEQ) >= 0.99*ifelse(is.null(arm$PMAX), 1, arm$PMAX) |
                         any(MAP[time >= tadm + 2 & time <= tadm + 72] < 55)),
    CRmax   = max(Creat),
    .groups = "drop")
}

cs_summ <- function(res) {
  res %>% summarise(n = n(), M30 = mean(M30), M180 = mean(M180), M365 = mean(M365),
                    LAC24 = mean(LAC24), REFR = mean(REFR), PARR = mean(PARR),
                    HR24 = mean(HR24), CI24 = mean(CI24), MAP24 = mean(MAP24))
}
