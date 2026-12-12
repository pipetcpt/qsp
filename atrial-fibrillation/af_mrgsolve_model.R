## =============================================================================
## Atrial Fibrillation (AF) — QSP mrgsolve model, version 2
## 심방세동 정량적 시스템 약리학 모델 (v2, 2026-12-12 재검증 후 재구축)
##
## v1 (2026-06) never ran: 17 compartments listed in $CAPTURE stopped mcode();
## once patched, the parameter IL6_0 clashed with the IL6 initial value and
## Cp_METRO_ng was declared twice. Patched to run, the untreated arm crashed
## (no dosing records), ERP fell to its 100 ms floor and AF burden to 99.9 % in
## every rate-control arm, amiodarone drove ERP to its 320 ms ceiling and QTc
## to 505 ms, QTc of all non-amiodarone arms sat on a 380 ms floor, and
## apixaban changed stroke risk only through an unanchored 0.65 multiplier.
## See af_validation_report.md.
##
## v2 design
##   * Time in HOURS. PK per hour; long-term disease rates are written per
##     YEAR (or per DAY) and divided inside $ODE.
##   * Rhythm: each virtual patient has a probability of being in AF (PAF).
##     Sustained episodes start at rate  lambda x p_sust(SI)  and stop at rate
##     KT1 x exp(-BT (SI - 1)), where SI is a substrate index
##       SI = (LA / 40 mm) x fibrosis factor / relative wavelength
##     and wavelength = ERP x conduction velocity. AF shortens ERP through a
##     reversible electrical-remodelling state ER (hours-days: "AF begets AF");
##     fibrosis and LA size change over years. Class III drugs (amiodarone,
##     sotalol, dronedarone) lengthen ERP; pulmonary-vein isolation removes
##     a fraction of triggers. After cardioversion (event: PAF -> 0, SRF -> 1)
##     SRF is the probability of no recurrence yet.
##   * Rate: ventricular rate in AF = VR0 x prod(1 - Emax_i C_i/(EC50_i + C_i))
##     (independent action at the AV node) for metoprolol, diltiazem, digoxin,
##     dronedarone, sotalol, amiodarone.
##   * Coagulation: S-warfarin inhibits synthesis of factors II, VII, X
##     (turnover with their own half-lives); INR from factor levels; apixaban
##     inhibits thrombin generation (Emax), anti-Xa activity is linear in
##     concentration. Aspirin irreversibly acetylates platelet COX-1, which
##     recovers with platelet turnover.
##   * Outcomes are integrated hazards (per patient): thrombo-embolism (TE =
##     ischaemic stroke + systemic embolism), intracranial haemorrhage (ICH,
##     used as haemorrhagic stroke) and major bleeding. TE has a cardio-
##     embolic part that scales with AF burden and is suppressed by thrombin-
##     generation inhibition, and a non-cardioembolic part that is suppressed
##     much less. Bleeding rises with thrombin-generation suppression and,
##     separately, with factor VII depletion (warfarin only), which is how
##     the model reproduces the lower ICH on a factor-Xa inhibitor.
##
## Parameter tags: [LIT] literature value · [CAL] fitted to a target listed in
##   af_validate() · [ASSUMED] modelling assumption, not identifiable here.
##
## Usage:  source("af_mrgsolve_model.R")  -> defines the model and functions.
##         Rscript af_mrgsolve_model.R    -> scenarios + validation; writes
##         af_calibration.csv, af_scenarios.csv (and prints a summary).
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

af_code <- '
$PROB
Atrial fibrillation QSP model v2 (time unit: hour)

$PARAM
// ---- patient --------------------------------------------------------------
BW      = 75     // kg
CRCL    = 70     // mL/min, creatinine clearance
LAD0    = 45     // mm, left-atrial diameter in sinus rhythm at t = 0
FIB0    = 0.18   // LGE-MRI fibrosis fraction at t = 0 (DECAAF stage 2 = 0.10-0.20)
LAMBDA  = 0.091   // AF triggers per day that could start a sustained episode (individual)
VR0     = 95     // bpm, 24-h mean ventricular rate in AF without AV-nodal drugs [ASSUMED]
HRSR    = 70     // bpm, sinus rate without drugs [ASSUMED]
H0      = 4.0    // %/y, untreated thrombo-embolism rate at AF burden 1 (CHA2DS2-VASc based)
HB      = 1.0    // %/y, major bleeding rate without antithrombotic therapy
HI      = 0.22   // %/y, intracranial haemorrhage without antithrombotic therapy
ABL_T   = 1e9    // h, time of pulmonary-vein isolation (1e9 = never)
PAF_FIX = -1     // if >= 0, AF burden used for stroke risk is fixed at this value (trial emulation)

// ---- amiodarone (3-cmt) ---------------------------------------------------
FA_A    = 0.50   // oral bioavailability [LIT Latini 1984: 0.22-0.86]
KA_A    = 0.25   // 1/h [ASSUMED, Tmax 3-7 h]
CL_A    = 5.0    // L/h, chronic apparent clearance [CAL: Css ~1 mg/L on 200 mg/day]
V1_A    = 100    // L [ASSUMED]
Q2_A    = 30     // L/h
V2_A    = 1500   // L, well-perfused tissue
Q3_A    = 3.0    // L/h
V3_A    = 6000   // L, adipose depot -> terminal t1/2 ~ 40-60 d [LIT Holt 1983]

// ---- sotalol (1-cmt, renal) -----------------------------------------------
FA_S    = 0.95   // [LIT label 90-100 %]
KA_S    = 0.8    // 1/h
CL_S    = 7.5    // L/h at CrCl 90 mL/min (scaled linearly with CrCl) [LIT]
V_S     = 130    // L -> t1/2 ~ 12 h [LIT]

// ---- dronedarone (1-cmt) --------------------------------------------------
FA_D    = 0.15   // with food [LIT Naccarelli 2024: fasted ~2-3x lower]
KA_D    = 0.3    // 1/h, Tmax 3-6 h
CL_D    = 50     // L/h
V_D     = 1200   // L -> t1/2 ~ 17 h [LIT label 13-19 h]

// ---- metoprolol succinate (extended release) ------------------------------
FA_M    = 0.40   // [LIT Regardh 1980; ER ~77 % of IR]
KA_M    = 0.12   // 1/h, slow release
CL_M    = 60     // L/h [LIT]
V_M     = 290    // L [LIT]

// ---- diltiazem CD ----------------------------------------------------------
FA_L    = 0.40   // [LIT]
KA_L    = 0.15   // 1/h, CD formulation
CL_L    = 50     // L/h
V_L     = 300    // L

// ---- digoxin (2-cmt) -------------------------------------------------------
FA_G    = 0.70   // [LIT]
KA_G    = 1.0    // 1/h
CLNR_G  = 2.0    // L/h non-renal [ASSUMED]
CLR_G   = 0.066  // L/h per mL/min CrCl (renal) [LIT order]
V1_G    = 50     // L
Q_G     = 30     // L/h
V2_G    = 400    // L

// ---- apixaban (2-cmt, apparent oral parameters) ---------------------------
KA_X    = 0.45   // 1/h [CAL Tmax ~3 h]
CL_X    = 3.05   // L/h apparent (reference NVAF patient) [CAL ARISTOTLE Cmin/Cmax]
VC_X    = 40     // L apparent [CAL]
Q_X     = 1.0    // L/h
VP_X    = 10     // L
FREN_X  = 0.27   // renal share of CL [LIT]
ANTIXA  = 0.0159 // IU/mL anti-FXa per ng/mL [LIT Byon 2017]

// ---- S-warfarin ------------------------------------------------------------
FS_W    = 0.5    // S-enantiomer share of racemic dose (F ~ 1)
KA_W    = 1.0    // 1/h
CL_W    = 0.30   // L/h S-warfarin [LIT order; t1/2 ~ 30 h]
V_W     = 13.5   // L
IC50_W  = 0.141  // mg/L S-warfarin for 50 % factor-synthesis inhibition [CAL INR 2.5 on 5 mg/day]
DDI_AW  = 0.40   // max fractional fall of warfarin and digoxin CL with amiodarone [ASSUMED size, LIT direction]
EC50_AW = 1.0    // mg/L amiodarone for half of that DDI [ASSUMED]

// ---- aspirin ---------------------------------------------------------------
FA_P    = 0.50   // [LIT]
KA_P    = 2.0    // 1/h
CL_P    = 35     // L/h (to salicylate) -> t1/2 ~ 15 min
V_P     = 10     // L
KACET   = 2.6    // L/mg/h, irreversible acetylation of platelet COX-1 [CAL ~95 % per 81 mg dose]
KPLT    = 0.10   // 1/day, platelet turnover [LIT ~10 days lifespan]

// ---- coagulation factors ---------------------------------------------------
THF2    = 60     // h, factor II half-life [LIT]
THF7    = 6      // h, factor VII [LIT]
THF10   = 40     // h, factor X [LIT]
BINR    = 0.761  // INR = (F2 F7 F10)^(-BINR/3)  -> INR 2.5 at 30 % activity [ASSUMED]
KINR_X  = 0.0006 // INR rise per ng/mL apixaban [ASSUMED from Frost 2013 1.6x at 50 mg]
IC50_TG = 50.2     // ng/mL apixaban for 50 % thrombin-generation inhibition [CAL AVERROES]

// ---- electrophysiology / substrate ----------------------------------------
ERPSR   = 250    // ms, atrial ERP in sinus rhythm (reference) [LIT order]
DER     = 0.30   // fractional ERP shortening at full electrical remodelling [LIT Wijffels 1995 order]
KERON   = 1.0    // 1/day, onset of electrical remodelling while in AF [LIT goat: within 24 h]
KEROFF  = 0.35   // 1/day, reversal in sinus rhythm (t1/2 ~2 d) [LIT Yu 1999: gradual over 4 d]
CCV     = 0.50   // conduction slowing per unit fibrosis fraction [ASSUMED]
CFIB    = 2.0    // fibrosis anchoring factor per unit fibrosis [ASSUMED]
SI50    = 1.538   // SI with 50 % chance that a triggered episode sustains [CAL]
SW      = 0.08   // logistic width [ASSUMED]
KT1     = 70    // 1/day, termination rate of a sustained episode at SI = 1 [CAL]
BT      = 14     // steepness of termination vs SI [CAL]
KOFFMAX = 24     // 1/day, fastest termination of a sustained episode (~1 h) [ASSUMED]
EMAX_ERP= 0.35   // max fractional ERP prolongation by class III drugs [ASSUMED]
EC50_EA = 1.04    // mg/L amiodarone [CAL SAFE-T]
EC50_ES = 1.85    // mg/L sotalol [CAL SAFE-T]
EC50_ED = 0.67   // mg/L dronedarone [CAL EURIDIS/ADONIS]
ABL_EFF = 0.976  // fraction of triggers removed by pulmonary-vein isolation [CAL EARLY-AF hazard ratio]
KFIB    = 0.0298 // 1/y, fibrosis progression rate constant [CAL CARAF]
AFIB    = 2.0    // relative acceleration of fibrosis while in AF [ASSUMED]
FMAX    = 0.60   // fibrosis ceiling
DLAF    = 4.0    // mm, extra LA diameter at AF burden 1 [ASSUMED]
DLFIB   = 20     // mm LA per unit fibrosis gain [ASSUMED]
TLA     = 120    // days, LA remodelling time constant [ASSUMED]

// ---- rate control ----------------------------------------------------------
EMAX_AV = 0.50   // max fractional fall of AF ventricular rate per drug [ASSUMED]
EC50_M  = 38.6     // ng/mL metoprolol [CAL Farshi 1999]
EC50_L  = 164    // ng/mL diltiazem [CAL Farshi 1999]
EC50_G  = 2.06    // ng/mL digoxin [CAL Farshi 1999]
EC50_DV = 0.286   // mg/L dronedarone [CAL EURIDIS ventricular rate]
EC50_SV = 2.0    // mg/L sotalol [ASSUMED]
EC50_AV = 2.0    // mg/L amiodarone [ASSUMED]

// ---- QTc (illustrative; not calibrated) ------------------------------------
QTC0    = 420    // ms
SQ_A    = 15     // ms per mg/L amiodarone [ASSUMED]
SQ_S    = 15     // ms per mg/L sotalol [ASSUMED]
SQ_D    = 100    // ms per mg/L dronedarone [ASSUMED]

// ---- outcome hazards -------------------------------------------------------
WCE     = 0.75   // cardio-embolic share of TE at burden 1 [ASSUMED]
B0      = 0.0   // relative cardio-embolic risk at AF burden -> 0 [CAL ARTESiA aspirin]
BEXP    = 0.329  // burden exponent: risk ~ burden^0.33 [CAL ARTESiA aspirin arm]
GAM     = 1.263  // TE ~ (thrombin generation)^GAM [CAL ARISTOTLE ischaemic HR]
RHO     = 0.25   // anticoagulant effect on non-cardioembolic TE, relative [ASSUMED]
EASA    = 0.267   // TE reduction at full COX-1 inhibition [CAL Hart 2007 aspirin]
KMB     = 1.787    // major bleeding per unit thrombin-generation suppression [CAL ARTESiA]
KV      = 0.683    // major bleeding per unit factor VII depletion [CAL ARISTOTLE]
KI      = 0.119    // ICH per unit thrombin-generation suppression [CAL AVERROES]
KIV     = 1.373    // ICH per unit factor VII depletion [CAL ARISTOTLE]
KASA    = 0.30   // bleeding increase at full COX-1 inhibition [ASSUMED]

// ---- NT-proBNP (illustrative) ----------------------------------------------
NTP_SR  = 250    // pg/mL in sinus rhythm at 70 bpm [ASSUMED]

$CMT
AMI_GUT AMI_C AMI_P AMI_D
SOT_GUT SOT_C
DRO_GUT DRO_C
MET_GUT MET_C
DIL_GUT DIL_C
DIG_GUT DIG_C DIG_P
APX_GUT APX_C APX_P
WAR_GUT WAR_C
ASA_GUT ASA_C COX
F2 F7 F10
PAF ER FIB LAD SRF
CTE CICH CMB CAF

$MAIN
F_AMI_GUT = FA_A;
F_SOT_GUT = FA_S;
F_DRO_GUT = FA_D;
F_MET_GUT = FA_M;
F_DIL_GUT = FA_L;
F_DIG_GUT = FA_G;
F_WAR_GUT = FS_W;
F_ASA_GUT = FA_P;
// initial values of COX, F2, F7, F10, SRF (= 1), FIB (= FIB0) and the rhythm
// states are set from R (af_init) so that they can differ per patient.

$ODE
// ---------------- concentrations ----------------
double CA   = AMI_C / V1_A;                       // mg/L
double CS   = SOT_C / V_S;                        // mg/L
double CD   = DRO_C / V_D;                        // mg/L
double CM   = MET_C / V_M * 1000.0;               // ng/mL
double CL_  = DIL_C / V_L * 1000.0;               // ng/mL
double CG   = DIG_C / V1_G * 1000.0;              // ng/mL (ug/L)
double CX   = APX_C / VC_X * 1000.0;              // ng/mL
double CW   = WAR_C / V_W;                        // mg/L S-warfarin
double CP   = ASA_C / V_P;                        // mg/L aspirin

// ---------------- PK ----------------
double ddi = 1.0 - DDI_AW * CA / (EC50_AW + CA);
dxdt_AMI_GUT = -KA_A * AMI_GUT;
dxdt_AMI_C   =  KA_A * AMI_GUT - CL_A * CA - Q2_A * (CA - AMI_P / V2_A) - Q3_A * (CA - AMI_D / V3_A);
dxdt_AMI_P   =  Q2_A * (CA - AMI_P / V2_A);
dxdt_AMI_D   =  Q3_A * (CA - AMI_D / V3_A);

double CLS = CL_S * CRCL / 90.0;
dxdt_SOT_GUT = -KA_S * SOT_GUT;
dxdt_SOT_C   =  KA_S * SOT_GUT - CLS * CS;

dxdt_DRO_GUT = -KA_D * DRO_GUT;
dxdt_DRO_C   =  KA_D * DRO_GUT - CL_D * CD;

dxdt_MET_GUT = -KA_M * MET_GUT;
dxdt_MET_C   =  KA_M * MET_GUT - CL_M * MET_C / V_M;

dxdt_DIL_GUT = -KA_L * DIL_GUT;
dxdt_DIL_C   =  KA_L * DIL_GUT - CL_L * DIL_C / V_L;

double CLG = (CLNR_G + CLR_G * CRCL) * ddi;
dxdt_DIG_GUT = -KA_G * DIG_GUT;
dxdt_DIG_C   =  KA_G * DIG_GUT - CLG * DIG_C / V1_G - Q_G * (DIG_C / V1_G - DIG_P / V2_G);
dxdt_DIG_P   =  Q_G * (DIG_C / V1_G - DIG_P / V2_G);

double CLX = CL_X * ((1.0 - FREN_X) + FREN_X * CRCL / 80.0);
dxdt_APX_GUT = -KA_X * APX_GUT;
dxdt_APX_C   =  KA_X * APX_GUT - CLX * APX_C / VC_X - Q_X * (APX_C / VC_X - APX_P / VP_X);
dxdt_APX_P   =  Q_X * (APX_C / VC_X - APX_P / VP_X);

dxdt_WAR_GUT = -KA_W * WAR_GUT;
dxdt_WAR_C   =  KA_W * WAR_GUT - CL_W * ddi * CW;

dxdt_ASA_GUT = -KA_P * ASA_GUT;
dxdt_ASA_C   =  KA_P * ASA_GUT - CL_P * CP;
dxdt_COX     =  KPLT / 24.0 * (1.0 - COX) - KACET * CP * COX;

// ---------------- coagulation ----------------
double IW = CW / (IC50_W + CW);
dxdt_F2  = log(2.0) / THF2  * ((1.0 - IW) - F2);
dxdt_F7  = log(2.0) / THF7  * ((1.0 - IW) - F7);
dxdt_F10 = log(2.0) / THF10 * ((1.0 - IW) - F10);
double TGX  = 1.0 - CX / (IC50_TG + CX);                          // apixaban
double TGREL = sqrt(fmax(F2, 1e-6) * fmax(F10, 1e-6)) * TGX;       // relative thrombin generation
double SUPP = 1.0 - TGREL;
double COXI = 1.0 - COX;

// ---------------- electrophysiology / substrate ----------------
double EA = CA / (EC50_EA + CA);
double ES = CS / (EC50_ES + CS);
double ED = CD / (EC50_ED + CD);
double EERP = EMAX_ERP * (1.0 - (1.0 - EA) * (1.0 - ES) * (1.0 - ED));
double WL  = (1.0 - DER * ER) * (1.0 + EERP) * (1.0 - CCV * FIB) / (1.0 - CCV * 0.10);
double SI  = (LAD / 40.0) * (1.0 + CFIB * FIB) / (1.0 + CFIB * 0.10) / WL;
double PS  = 1.0 / (1.0 + exp(-(SI - SI50) / SW));
double ablf = (SOLVERTIME >= ABL_T) ? (1.0 - ABL_EFF) : 1.0;
double KON  = LAMBDA * ablf * PS / 24.0;                          // 1/h
double kof0 = KT1 * exp(-BT * (SI - 1.0));
double KOFF = kof0 / (1.0 + kof0 / KOFFMAX) / 24.0;               // 1/h, saturates at KOFFMAX
dxdt_PAF = KON * (1.0 - PAF) - KOFF * PAF;
dxdt_ER  = KERON / 24.0 * PAF * (1.0 - ER) - KEROFF / 24.0 * (1.0 - PAF) * ER;
dxdt_SRF = -KON * SRF;
dxdt_FIB = KFIB / 8766.0 * (1.0 + AFIB * PAF) * (FMAX - FIB);
double LADT = LAD0 + DLAF * PAF + DLFIB * (FIB - FIB0);
dxdt_LAD = (LADT - LAD) / (TLA * 24.0);
dxdt_CAF = PAF;

// ---------------- outcomes ----------------
double PB  = (PAF_FIX >= 0.0) ? PAF_FIX : PAF;
double BUR = B0 + (1.0 - B0) * pow(fmax(PB, 0.0), BEXP);
double hTE = H0 / 100.0 / 8766.0 * (WCE * BUR * pow(TGREL, GAM) + (1.0 - WCE) * pow(TGREL, GAM * RHO)) * (1.0 - EASA * COXI);
double hMB = HB / 100.0 / 8766.0 * (1.0 + KMB * SUPP) * (1.0 + KV * (1.0 - F7)) * (1.0 + KASA * COXI);
double hIC = HI / 100.0 / 8766.0 * (1.0 + KI * SUPP) * (1.0 + KIV * (1.0 - F7)) * (1.0 + KASA * COXI);
dxdt_CTE  = hTE;
dxdt_CICH = hIC;
dxdt_CMB  = hMB;

$TABLE
double CA_  = AMI_C / V1_A;
double CS_  = SOT_C / V_S;
double CD_  = DRO_C / V_D;
double EA_  = CA_ / (EC50_EA + CA_);
double ES_  = CS_ / (EC50_ES + CS_);
double ED_  = CD_ / (EC50_ED + CD_);
double EERP_ = EMAX_ERP * (1.0 - (1.0 - EA_) * (1.0 - ES_) * (1.0 - ED_));
double ERP_ms = ERPSR * (1.0 - DER * ER) * (1.0 + EERP_);
double WL_  = (1.0 - DER * ER) * (1.0 + EERP_) * (1.0 - CCV * FIB) / (1.0 - CCV * 0.10);
double SI_  = (LAD / 40.0) * (1.0 + CFIB * FIB) / (1.0 + CFIB * 0.10) / WL_;
double PSUST = 1.0 / (1.0 + exp(-(SI_ - SI50) / SW));
double AMI_mgL = CA_;
double SOT_mgL = CS_;
double DRO_ngmL = CD_ * 1000.0;
double MET_ngmL = MET_C / V_M * 1000.0;
double DIL_ngmL = DIL_C / V_L * 1000.0;
double DIG_ngmL = DIG_C / V1_G * 1000.0;
double APX_ngmL = APX_C / VC_X * 1000.0;
double SW_mgL   = WAR_C / V_W;
double ASA_mgL  = ASA_C / V_P;
double AXA = ANTIXA * APX_ngmL;
double INR = pow(fmax(F2 * F7 * F10, 1e-9), -BINR / 3.0) * (1.0 + KINR_X * APX_ngmL);
double TG  = sqrt(fmax(F2, 1e-6) * fmax(F10, 1e-6)) * (1.0 - APX_ngmL / (IC50_TG + APX_ngmL));
double TXB2 = 100.0 * COX;
double av = (1.0 - EMAX_AV * MET_ngmL / (EC50_M + MET_ngmL)) *
            (1.0 - EMAX_AV * DIL_ngmL / (EC50_L + DIL_ngmL)) *
            (1.0 - EMAX_AV * DIG_ngmL / (EC50_G + DIG_ngmL)) *
            (1.0 - EMAX_AV * CD_ / (EC50_DV + CD_)) *
            (1.0 - EMAX_AV * CS_ / (EC50_SV + CS_)) *
            (1.0 - EMAX_AV * CA_ / (EC50_AV + CA_));
double VR = VR0 * av;
double sr = (1.0 - 0.3 * MET_ngmL / (EC50_M + MET_ngmL)) * (1.0 - 0.2 * CS_ / (EC50_SV + CS_)) *
            (1.0 - 0.15 * CA_ / (EC50_AV + CA_)) * (1.0 - 0.1 * DIL_ngmL / (EC50_L + DIL_ngmL));
double HR = PAF * VR + (1.0 - PAF) * HRSR * sr;
double QTC = QTC0 + SQ_A * CA_ + SQ_S * CS_ + SQ_D * CD_;
double NTPROBNP = NTP_SR * (1.0 + 1.5 * PAF) * exp(0.008 * (HR - 70.0));
double BURDEN = PAF * 100.0;
double TE_cum  = 100.0 * (1.0 - exp(-CTE));
double ICH_cum = 100.0 * (1.0 - exp(-CICH));
double MB_cum  = 100.0 * (1.0 - exp(-CMB));

$CAPTURE
ERP_ms SI_ PSUST AMI_mgL SOT_mgL DRO_ngmL MET_ngmL DIL_ngmL DIG_ngmL APX_ngmL SW_mgL ASA_mgL
AXA INR TG TXB2 VR HR QTC NTPROBNP BURDEN TE_cum ICH_cum MB_cum
'

## Population constants from calibration (see af_validate)
AF_LAMBDA_POP <- 0.091   # median trigger rate (per day), persistent AF [CAL SAFE-T placebo]
AF_LAMBDA_PAROX <- 0.534  # median trigger rate (per day), paroxysmal/recent AF [CAL EURIDIS/ADONIS placebo]
AF_OMEGA_W    <- 0.427   # SD of log warfarin exposure at a fixed dose [CAL ARISTOTLE TTR 62 %]
AF_TRIALS <- list(H0_AR = 3.52, H0_AV = 4.83, HB_AR = 0.921, HB_ART = 0.732, HI_AR = 0.220)  # trial baselines [CAL]

af_mod <- mcode_cache("af_qsp_v2", af_code, quiet = TRUE)
af_cmt <- setNames(seq_along(names(init(af_mod))), names(init(af_mod)))

## ---------------------------------------------------------------------------
## Dosing helpers
## ---------------------------------------------------------------------------
## A regimen is a list of rows: list(drug, mg, start_day, n_days, ii_h)
af_drug_cmt <- c(amio = "AMI_GUT", sotalol = "SOT_GUT", dronedarone = "DRO_GUT",
                 metoprolol = "MET_GUT", diltiazem = "DIL_GUT", digoxin = "DIG_GUT",
                 apixaban = "APX_GUT", warfarin = "WAR_GUT", aspirin = "ASA_GUT")
af_default_ii <- c(amio = 24, sotalol = 12, dronedarone = 12, metoprolol = 24, diltiazem = 24,
                   digoxin = 24, apixaban = 12, warfarin = 24, aspirin = 24)

af_regimen <- function(...) {
  rows <- list(...)
  if (length(rows) == 1 && is.list(rows[[1]]) && is.list(rows[[1]][[1]])) rows <- rows[[1]]
  rows
}

af_events <- function(reg, cv_day = NULL) {
  ev <- NULL
  for (r in reg) {
    drug <- r[[1]]; mg <- r[[2]]; st <- r[[3]]; nd <- r[[4]]
    ii <- if (length(r) >= 5) r[[5]] else af_default_ii[[drug]]
    if (mg <= 0 || nd <= 0) next
    n <- floor(nd * 24 / ii)
    e <- data.frame(time = st * 24, cmt = af_cmt[[af_drug_cmt[[drug]]]], amt = mg, evid = 1,
                    ii = ii, addl = max(n - 1, 0))
    ev <- rbind(ev, e)
  }
  if (!is.null(cv_day)) {
    for (d in cv_day) {
      ev <- rbind(ev, data.frame(time = d * 24, cmt = af_cmt[["PAF"]], amt = 0, evid = 8, ii = 0, addl = 0),
                  data.frame(time = d * 24, cmt = af_cmt[["SRF"]], amt = 1, evid = 8, ii = 0, addl = 0))
    }
  }
  if (is.null(ev)) return(NULL)
  ev[order(ev$time), ]
}

## Equilibrium of the fast rhythm states (PAF, ER) for a patient without drugs,
## with fibrosis/LA frozen. Used to start natural-history runs at a fixed point.
af_rhythm_eq <- function(p) {
  g <- function(x) {
    PAF <- x; ER <- if (PAF <= 0) 0 else p$KERON * PAF / (p$KERON * PAF + p$KEROFF * (1 - PAF))
    LAD <- p$LAD0 + p$DLAF * PAF
    WL <- (1 - p$DER * ER) * (1 - p$CCV * p$FIB0) / (1 - p$CCV * 0.10)
    SI <- (LAD / 40) * (1 + p$CFIB * p$FIB0) / (1 + p$CFIB * 0.10) / WL
    PS <- 1 / (1 + exp(-(SI - p$SI50) / p$SW))
    kon <- p$LAMBDA * PS; k0 <- p$KT1 * exp(-p$BT * (SI - 1)); koff <- k0 / (1 + k0 / p$KOFFMAX)
    kon / (kon + koff) - PAF
  }
  ## take the highest-burden root reachable from the current state (hysteresis)
  xs <- seq(0, 1, length.out = 401); gv <- sapply(xs, g)
  roots <- c()
  for (i in seq_len(length(xs) - 1)) if (sign(gv[i]) != sign(gv[i + 1])) roots <- c(roots, uniroot(g, xs[i + 0:1])$root)
  if (!length(roots)) roots <- if (gv[1] < 0) 0 else 1
  roots
}

af_par <- function(par = list()) {
  p <- as.list(param(af_mod))
  p[names(par)] <- par
  p
}

## Single-patient run. init: list of initial states (PAF, ER, LAD ...).
af_run <- function(par = list(), reg = NULL, days = 365, delta = 24, init = list(),
                   cv_day = NULL, start = c("eq_low", "eq_high", "sr", "af")[1], obs_times = NULL) {
  p <- af_par(par)
  i0 <- list(COX = 1, F2 = 1, F7 = 1, F10 = 1, SRF = 1, FIB = p$FIB0, LAD = p$LAD0)
  if (start %in% c("eq_low", "eq_high")) {
    r <- af_rhythm_eq(p); x <- if (start == "eq_low") min(r) else max(r)
    i0$PAF <- x
    i0$ER <- if (x <= 0) 0 else p$KERON * x / (p$KERON * x + p$KEROFF * (1 - x))
    i0$LAD <- p$LAD0 + p$DLAF * x
  } else if (start == "af") { i0$PAF <- 1; i0$ER <- 1; i0$LAD <- p$LAD0 + p$DLAF
  } else { i0$PAF <- 0; i0$ER <- 0 }
  i0[names(init)] <- init
  m <- if (length(par)) param(af_mod, par) else af_mod
  m <- init(m, i0)
  ev <- af_events(reg, cv_day)
  tg <- if (is.null(obs_times)) tgrid(0, days * 24, delta) else obs_times
  out <- if (is.null(ev)) mrgsim_df(m, tgrid = tg, end = -1) else
    mrgsim_df(m, events = as.ev(ev), tgrid = tg, end = -1, recsort = 3)
  out$DAY <- out$time / 24
  out
}

## Population run: idata has one row per patient with parameter columns and
## optional initial-state columns PAF_0 ... (mrgsolve idata convention: init
## columns named like the compartment with _0 are not supported, so states are
## passed as parameters and set in a wrapper) -> we instead loop over the rows
## for states and use idata for parameters.
af_run_pop <- function(pop, reg = NULL, days = 365, delta = 24, cv_day = NULL, par = list(),
                       start = "af", obs_times = NULL) {
  p <- af_par(par)
  m <- if (length(par)) param(af_mod, par) else af_mod
  ev <- af_events(reg, cv_day)
  tg <- if (is.null(obs_times)) tgrid(0, days * 24, delta) else obs_times
  pop$ID <- seq_len(nrow(pop))
  ## initial rhythm states
  if (start == "af") { pop$PAF_i <- 1; pop$ER_i <- 1; pop$LAD_i <- pop$LAD0 + p$DLAF }
  else if (start == "sr") { pop$PAF_i <- 0; pop$ER_i <- if (is.null(pop$ER_i)) 0 else pop$ER_i; pop$LAD_i <- pop$LAD0 }
  else {
    pop$PAF_i <- NA; pop$ER_i <- NA; pop$LAD_i <- NA
    for (k in seq_len(nrow(pop))) {
      q <- p; q[intersect(names(pop), names(q))] <- pop[k, intersect(names(pop), names(q))]
      x <- min(af_rhythm_eq(q))
      pop$PAF_i[k] <- x
      pop$ER_i[k] <- if (x <= 0) 0 else q$KERON * x / (q$KERON * x + q$KEROFF * (1 - x))
      pop$LAD_i[k] <- q$LAD0 + q$DLAF * x
    }
  }
  pcols <- intersect(names(pop), names(p))
  idata <- pop[, c("ID", pcols), drop = FALSE]
  res <- lapply(seq_len(nrow(pop)), function(k) {
    pk <- as.list(idata[k, pcols, drop = FALSE])
    mk <- init(param(m, pk),
               list(COX = 1, F2 = 1, F7 = 1, F10 = 1, SRF = 1,
                    FIB = if (is.null(pk$FIB0)) p$FIB0 else pk$FIB0,
                    PAF = pop$PAF_i[k], ER = pop$ER_i[k], LAD = pop$LAD_i[k]))
    o <- if (is.null(ev)) mrgsim_df(mk, tgrid = tg, end = -1) else
      mrgsim_df(mk, events = as.ev(ev), tgrid = tg, end = -1, recsort = 3)
    o$ID <- k
    o
  })
  out <- do.call(rbind, res)
  out$DAY <- out$time / 24
  out
}

## Virtual population: lognormal trigger rate, fibrosis and LA spread
af_pop <- function(n = 200, lam_m = 1, lam_cv = 1.0, fib = 0.18, fib_sd = 0.06,
                   lad = 45, lad_sd = 4, seed = 1, extra = list()) {
  set.seed(seed)
  om <- sqrt(log(1 + lam_cv^2))
  d <- data.frame(LAMBDA = lam_m * exp(om * qnorm((seq_len(n) - 0.5) / n)[sample(n)]),
                  FIB0 = pmin(pmax(rnorm(n, fib, fib_sd), 0.02), 0.5),
                  LAD0 = pmax(rnorm(n, lad, lad_sd), 32))
  for (nm in names(extra)) d[[nm]] <- extra[[nm]]
  d
}

## survival summary: mean SRF over patients (probability of no recurrence)
af_surv <- function(o) o %>% group_by(DAY) %>% summarise(S = mean(SRF), P = mean(PAF), .groups = "drop")
af_median_day <- function(s, from_day = 0, scale = 1) {
  x <- s[s$DAY >= from_day, ]
  S <- scale * x$S / x$S[1]
  k <- which(S <= 0.5)[1]
  if (is.na(k)) return(Inf)
  if (k == 1) return(0)
  x$DAY[k - 1] - from_day + (S[k - 1] - 0.5) / (S[k - 1] - S[k]) * (x$DAY[k] - x$DAY[k - 1])
}

## ---------------------------------------------------------------------------
## Standard regimens
## ---------------------------------------------------------------------------
af_reg <- list(
  none        = list(),
  amio        = list(list("amio", 400, 0, 14, 12), list("amio", 400, 14, 14, 24), list("amio", 200, 28, 5000, 24)),
  sotalol     = list(list("sotalol", 80, 0, 3), list("sotalol", 120, 3, 5000)),
  dronedarone = list(list("dronedarone", 400, 0, 5000)),
  metoprolol  = list(list("metoprolol", 100, 0, 5000)),
  diltiazem   = list(list("diltiazem", 240, 0, 5000)),
  digoxin     = list(list("digoxin", 0.25, 0, 5000)),
  apixaban    = list(list("apixaban", 5, 0, 5000)),
  warfarin    = list(list("warfarin", 5, 0, 5000)),
  aspirin     = list(list("aspirin", 81, 0, 5000))
)

## ---------------------------------------------------------------------------
## Patient helpers
## ---------------------------------------------------------------------------
## Untreated thrombo-embolism rate (%/y) by CHA2DS2-VASc score, Lip 2010 /
## ESC 2010 table (adjusted stroke rate); used as H0 at AF burden 1.
af_h0_score <- function(score) {
  tab <- c(0, 1.3, 2.2, 3.2, 4.0, 6.7, 9.8, 9.6, 6.7, 15.2)
  s <- pmin(pmax(score, 0), 9)
  lo <- floor(s); hi <- ceiling(s)
  tab[lo + 1] + (s - lo) * (tab[hi + 1] - tab[lo + 1])
}

## Default patient: persistent AF, CHA2DS2-VASc 4, LA 44 mm (in SR), LGE 20 %
af_default_patient <- function() list(LAD0 = 44, FIB0 = 0.20, H0 = af_h0_score(4), HB = 1.0, HI = 0.22,
                                      VR0 = 95, CRCL = 70, LAMBDA = AF_LAMBDA_POP)

## ---------------------------------------------------------------------------
## Scenarios (single typical patient; PAF = probability of being in AF)
## ---------------------------------------------------------------------------
af_scenario_defs <- function() {
  D <- 5000
  apx <- list("apixaban", 5, 0, D); met <- list("metoprolol", 100, 0, D)
  list(
    "1 No therapy"                         = list(reg = list(), cv = NULL),
    "2 Aspirin 81 mg"                      = list(reg = list(list("aspirin", 81, 0, D)), cv = NULL),
    "3 Rate: metoprolol + apixaban"        = list(reg = list(met, apx), cv = NULL),
    "4 Rate: metoprolol + warfarin"        = list(reg = list(met, list("warfarin", 5, 0, D)), cv = NULL),
    "5 Rate: digoxin + diltiazem + apixaban" = list(reg = list(list("digoxin", 0.25, 0, D), list("diltiazem", 240, 0, D), apx), cv = NULL),
    "6 Rhythm: amiodarone + DCCV + apixaban" = list(reg = c(af_reg$amio, list(apx)), cv = 28),
    "7 Rhythm: sotalol + DCCV + apixaban"  = list(reg = c(af_reg$sotalol, list(apx)), cv = 5),
    "8 Rhythm: dronedarone + DCCV + apixaban" = list(reg = c(af_reg$dronedarone, list(apx)), cv = 7),
    "9 Ablation (PVI) + DCCV + apixaban"   = list(reg = list(apx), cv = 0, par = list(ABL_T = 0)),
    "10 Rate: metoprolol + apixaban 2.5 mg" = list(reg = list(met, list("apixaban", 2.5, 0, D)), cv = NULL)
  )
}

af_scenarios <- function(years = 3, delta = 24, patient = af_default_patient(), defs = af_scenario_defs()) {
  res <- lapply(names(defs), function(nm) {
    d <- defs[[nm]]
    par <- patient; if (!is.null(d$par)) par[names(d$par)] <- d$par
    o <- af_run(par, d$reg, days = 365 * years, delta = delta, cv_day = d$cv, start = "eq_high")
    o$scenario <- nm
    o
  })
  out <- do.call(rbind, res)
  out$scenario <- factor(out$scenario, levels = names(defs))
  out$YEAR <- out$DAY / 365
  out
}

af_scenario_summary <- function(sc) {
  sc %>% group_by(scenario) %>% summarise(
    `AF burden yr 1 (%)` = 100 * (CAF[which.min(abs(DAY - 365))] - CAF[which.min(abs(DAY - 0))]) / (365 * 24),
    `In AF at end (%)` = 100 * last(PAF),
    `Mean HR yr 1 (bpm)` = mean(HR[DAY > 30 & DAY <= 365]),
    `LA end (mm)` = last(LAD),
    `LGE fibrosis end (%)` = 100 * last(FIB),
    `Stroke/SE (%)` = 100 * (1 - exp(-last(CTE) - last(CICH))),
    `ICH (%)` = last(ICH_cum),
    `Major bleeding (%)` = last(MB_cum),
    `Mean INR` = mean(INR[DAY > 30]),
    `QTc max (ms)` = max(QTC),
    .groups = "drop")
}

## ---------------------------------------------------------------------------
## Trial emulations
## ---------------------------------------------------------------------------
## Virtual-trial populations (n = 80, quantile-spread trigger rates). LAMBDA in
## each population is AF_LAMBDA_POP x the individual multiplier.
af_trial_pop <- function(kind, n = 80) {
  spec <- switch(kind,
    safet  = list(fib = 0.22, lad = 44, seed = 2),   # persistent AF (SAFE-T)
    euridis = list(fib = 0.16, lad = 42, seed = 3),  # recent AF, in SR at randomisation
    caraf  = list(fib = 0.12, lad = 40, seed = 4),   # first-diagnosed paroxysmal AF
    early  = list(fib = 0.16, lad = 42, seed = 5),   # EARLY-AF: same substrate as the EURIDIS population (see report)
    stop("unknown population"))
  d <- af_pop(n, lam_m = 1, fib = spec$fib, lad = spec$lad, seed = spec$seed)
  d$LAMBDA <- d$LAMBDA * if (kind == "safet") AF_LAMBDA_POP else AF_LAMBDA_PAROX
  d
}

af_safet_reg <- list(
  placebo = list(),
  amio = list(list("amio", 800, 0, 14), list("amio", 600, 14, 14), list("amio", 300, 28, 365), list("amio", 200, 393, 2000)),
  sotalol = list(list("sotalol", 80, 0, 3), list("sotalol", 160, 3, 2000)))
af_safet_fail <- c(placebo = 0.321, amio = 0.277, sotalol = 0.265)   # DCCV failure (SAFE-T)

af_med_ext <- function(s, from, sc) {
  m <- af_median_day(s, from, sc); if (is.finite(m)) return(m)
  x <- s[s$DAY >= max(s$DAY) - 150, ]; S <- sc * x$S / s$S[s$DAY == from]
  b <- unname(coef(lm(log(S) ~ x$DAY))[2]); unname(max(s$DAY) - from + log(0.5 / tail(S, 1)) / b)
}

af_safet <- function(arm, par = list(), days = 28 + 700) {
  o <- af_run_pop(af_trial_pop("safet"), af_safet_reg[[arm]], days = days, delta = 24, cv_day = 28, par = par, start = "af")
  s <- af_surv(o); conv <- 1 - mean(o$PAF[o$DAY == 27])
  sr <- conv + (1 - conv) * (1 - af_safet_fail[[arm]])
  c(conv = conv, med_itt = af_med_ext(s, 28, sr), med_tr = af_med_ext(s, 28, 1))
}

## recurrence from a population that starts in sinus rhythm at day `from`
af_recur <- function(pop, reg, days, from = 0, par = list(), er0 = 0, cv = from) {
  pop$ER_i <- er0
  o <- af_run_pop(pop, reg, days = days, delta = 24, cv_day = cv, par = par, start = "sr")
  af_surv(o)
}

af_steady_rates <- function(reg, par, pfix, days = 200, from = 100) {
  o <- af_run(c(par, list(PAF_FIX = pfix)), reg, days = days, delta = 24, start = "af")
  a <- o[o$DAY == from, ]; b <- o[o$DAY == days, ]; yrs <- (days - from) / 365.25
  c(TE = 100 * (b$CTE - a$CTE) / yrs, ICH = 100 * (b$CICH - a$CICH) / yrs, MB = 100 * (b$CMB - a$CMB) / yrs,
    INR = b$INR)
}

## trial arm rates: mixture of persistent (burden 1, 85 %) and paroxysmal
## (burden 0.15, 15 %) patients; warfarin arm averaged over a dose-response
## spread that puts 62 % of patients in INR 2-3 (ARISTOTLE TTR)
af_arm_rates <- function(arm, par, mix = c(1, 0.15), w = c(0.85, 0.15), nw = 25) {
  reg <- switch(arm, none = list(), aspirin = af_reg$aspirin, apixaban = af_reg$apixaban,
                warfarin = af_reg$warfarin)
  one <- function(pp) Reduce(`+`, lapply(seq_along(mix), function(k) w[k] * af_steady_rates(reg, pp, mix[k])))
  if (arm != "warfarin") return(one(par))
  z <- qnorm((seq_len(nw) - 0.5) / nw)
  r <- lapply(z, function(zz) one(c(par, list(CL_W = af_par()$CL_W / exp(AF_OMEGA_W * zz)))))
  out <- Reduce(`+`, r) / nw
  inr <- sapply(r, function(x) x[["INR"]])
  out[["TTR"]] <- 100 * mean(inr >= 2 & inr <= 3)
  out
}

## ---------------------------------------------------------------------------
## Validation: every check with its source; 'fitted' targets set parameters
## ---------------------------------------------------------------------------
af_validate <- function(write = TRUE) {
  res <- list()
  add <- function(area, target, model, lo, hi, type, source) {
    res[[length(res) + 1]] <<- data.frame(area = area, target = target, model = round(model, 3), lower = lo, upper = hi,
      pass = is.finite(model) && model >= lo && model <= hi, type = type, source = source)
  }
  p <- af_par()

  ## ---- structural ----
  o <- af_run(list(KFIB = 0), NULL, days = 365, delta = 24 * 30, start = "eq_high")
  add("Structural", "Untreated persistent AF with fibrosis frozen: drift of P(AF) over 1 y", max(abs(o$PAF - o$PAF[1])), 0, 1e-3, "structural", "fixed point by construction (af_rhythm_eq)")
  add("Structural", "Untreated: INR, factor VII and COX-1 stay at 1 (max deviation)", max(abs(c(o$INR, o$F7, o$COX) - 1)), 0, 1e-9, "structural", "no drug, no change")
  ox <- af_run(list(), af_reg$apixaban, days = 12, delta = 0.1, start = "af"); w <- ox[ox$time >= 264 & ox$time <= 276, ]
  clx <- p$CL_X * ((1 - p$FREN_X) + p$FREN_X * p$CRCL / 80)
  add("Structural", "Apixaban: Cavg,ss x CL x tau / dose", mean(w$APX_ngmL) / 1000 * clx * 12 / 5, 0.98, 1.02, "structural", "mass balance at steady state")
  oa <- af_run(list(), list(list("aspirin", 81, 0, 30)), days = 40, delta = 24, start = "af")
  rec <- (oa$COX[oa$DAY == 37] - oa$COX[oa$DAY == 30])
  add("Structural", "COX-1 activity recovered 7 days after stopping aspirin (fraction)", rec, 0.45, 0.6, "structural", "platelet turnover ~10 %/day")

  ## ---- PK ----
  add("PK", "Apixaban 5 mg BID Cmax,ss (ng/mL)", max(w$APX_ngmL), 150, 190, "fitted", "ARISTOTLE label median 171 (5-95 % 91-321)")
  add("PK", "Apixaban 5 mg BID Cmin,ss (ng/mL)", min(w$APX_ngmL), 90, 115, "fitted", "ARISTOTLE label median 103 (41-230)")
  add("PK", "Apixaban Tmax (h)", w$time[which.max(w$APX_ngmL)] - 264, 1.5, 4.5, "held-out", "Frost 2013: median tmax 1.5-3.3 h")
  od <- af_run(list(), list(list("apixaban", 5, 0, 1, 12)), days = 4, delta = 0.25, start = "af"); x <- od[od$time >= 24 & od$time <= 72, ]
  add("PK", "Apixaban terminal t1/2 after a dose (h)", log(2) / -coef(lm(log(APX_ngmL) ~ time, x))[2], 8, 15, "held-out", "Frost 2013: ~11.5-12 h")
  add("PK", "Anti-FXa activity at apixaban Cmax,ss (IU/mL)", p$ANTIXA * max(w$APX_ngmL), 1.5, 4.5, "held-out", "Byon 2017 slope; reported 5 mg BID peaks ~2-4 IU/mL")
  am <- af_run(list(), af_reg$amio, days = 400, delta = 24, start = "af")
  add("PK", "Amiodarone trough on 200 mg/day after 10.8 g load, day 180 (mg/L)", am$AMI_mgL[am$DAY == 180], 0.5, 2.5, "fitted", "therapeutic range 0.5-2.5 mg/L (Latini 1984)")
  stp <- af_run(list(), list(list("amio", 400, 0, 365)), days = 365 + 200, delta = 24, start = "af"); x <- stp[stp$DAY >= 365 + 60, ]
  add("PK", "Amiodarone terminal t1/2 after 1 y of therapy (days)", log(2) / -coef(lm(log(AMI_mgL) ~ DAY, x))[2], 25, 100, "held-out", "Holt 1983: ~40 d; Latini 1984: up to 100 d")
  so <- af_run(list(), list(list("sotalol", 160, 0, 10)), days = 10, delta = 0.25, start = "af"); x <- so[so$DAY >= 9, ]
  add("PK", "Sotalol 160 mg BID Cavg,ss (mg/L)", mean(x$SOT_mgL), 1, 3.5, "held-out", "label: 1-3 mg/L at usual doses")
  dg <- af_run(list(), af_reg$digoxin, days = 21, delta = 1, start = "af")
  add("PK", "Digoxin 0.25 mg/day Cavg,ss at CrCl 70 (ng/mL)", mean(tail(dg$DIG_ngmL, 24)), 0.7, 1.5, "held-out", "usual 0.5-1.5 ng/mL")

  ## ---- coagulation ----
  ow <- af_run(list(), af_reg$warfarin, days = 60, delta = 24, start = "af")
  add("Coagulation", "INR on warfarin 5 mg/day, steady state", tail(ow$INR, 1), 2.3, 2.7, "fitted", "typical maintenance dose gives INR ~2.5")
  add("Coagulation", "INR on day 5 of warfarin 5 mg/day", ow$INR[ow$DAY == 5], 1.7, 3.0, "held-out", "Crowther 1999: 66 % in range by day 4-5 on 5 mg")
  add("Coagulation", "INR day 2 driven by factor VII (F7 / F2 on day 2)", ow$F7[ow$DAY == 2] / ow$F2[ow$DAY == 2], 0, 0.85, "structural", "FVII t1/2 6 h vs FII 60 h")
  aw <- af_run(list(), c(af_reg$warfarin, af_reg$amio), days = 120, delta = 24, start = "af")
  add("Coagulation", "INR on warfarin 5 mg + amiodarone at day 120", tail(aw$INR, 1), 2.8, 6, "held-out", "Latini 1984: amiodarone potentiates warfarin (dose cut 30-50 %)")
  add("Coagulation", "Platelet COX-1 inhibition on aspirin 81 mg, steady state (%)", 100 * (1 - mean(tail(oa$COX[oa$DAY <= 30], 5))), 90, 100, "held-out", "low-dose aspirin suppresses serum TXB2 >90 %")

  ## ---- rhythm ----
  st <- lapply(names(af_safet_reg), af_safet); names(st) <- names(af_safet_reg)
  add("Rhythm", "SAFE-T placebo: spontaneous conversion by day 28 (%)", 100 * st$placebo[["conv"]], 0, 3, "fitted", "Singh 2005: 0.8 %")
  add("Rhythm", "SAFE-T amiodarone: conversion by day 28 (%)", 100 * st$amio[["conv"]], 20, 34, "fitted", "Singh 2005: 27.1 %")
  add("Rhythm", "SAFE-T sotalol: conversion by day 28 (%)", 100 * st$sotalol[["conv"]], 17, 31, "fitted", "Singh 2005: 24.2 %")
  add("Rhythm", "SAFE-T placebo: median days to recurrence (ITT)", st$placebo[["med_itt"]], 3, 12, "fitted", "Singh 2005: 6 d")
  add("Rhythm", "SAFE-T amiodarone: median days to recurrence (ITT)", st$amio[["med_itt"]], 340, 700, "fitted", "Singh 2005: 487 d")
  add("Rhythm", "SAFE-T sotalol: median days to recurrence (ITT)", st$sotalol[["med_itt"]], 50, 110, "fitted", "Singh 2005: 74 d")
  add("Rhythm", "SAFE-T amiodarone: median days, in SR after day 28", st$amio[["med_tr"]], 500, 1200, "held-out", "Singh 2005 treatment received: 809 d")
  add("Rhythm", "SAFE-T sotalol: median days, in SR after day 28", st$sotalol[["med_tr"]], 130, 320, "held-out", "Singh 2005 treatment received: 209 d")
  add("Rhythm", "SAFE-T placebo: median days, in SR after day 28", st$placebo[["med_tr"]], 7, 25, "held-out", "Singh 2005 treatment received: 13 d")
  ## EURIDIS/ADONIS
  ep <- af_trial_pop("euridis")
  s0 <- af_recur(ep, list(), 365, er0 = 0.3); s1 <- af_recur(ep, af_reg$dronedarone, 365, er0 = 0.3)
  m0 <- af_med_ext(s0, 0, 1); m1 <- af_med_ext(s1, 0, 1)
  add("Rhythm", "EURIDIS/ADONIS placebo: median days to recurrence", m0, 41, 59, "fitted", "Singh 2007: 41 (EU) and 59 (non-EU) d")
  add("Rhythm", "EURIDIS/ADONIS: dronedarone/placebo ratio of median times", m1 / m0, 2.0, 3.0, "fitted", "Singh 2007: 96/41 = 2.3, 158/59 = 2.7")
  ## CTAF: load from day 0, cardioversion at day 21, recurrence at 16 months
  ctaf_amio <- list(list("amio", 800, 0, 14), list("amio", 300, 14, 28), list("amio", 200, 42, 2000))
  ctaf_sot <- list(list("sotalol", 80, 0, 3), list("sotalol", 160, 3, 2000))
  ca <- af_recur(ep, ctaf_amio, 21 + 487, from = 21, er0 = 0.3, cv = 21); cs <- af_recur(ep, ctaf_sot, 21 + 487, from = 21, er0 = 0.3, cv = 21)
  rA <- 100 * (1 - tail(ca$S, 1)); rS <- 100 * (1 - tail(cs$S, 1))
  add("Rhythm", "CTAF amiodarone: recurrence by 16 months (%)", rA, 28, 42, "held-out", "Roy 2000: 35 %")
  add("Rhythm", "CTAF sotalol (proxy for sotalol/propafenone): recurrence by 16 months (%)", rS, 55, 71, "held-out", "Roy 2000: 63 %")
  ## electrical remodelling reversal after cardioversion
  yu <- af_run(list(LAMBDA = 0), NULL, days = 5, delta = 24, start = "af", cv_day = 0)   # patients who stayed in SR
  yu <- yu[!duplicated(yu$time, fromLast = TRUE), ]; erp <- yu$ERP_ms
  add("Rhythm", "ERP recovery after cardioversion: share of day-4 gain present at day 1", (erp[2] - erp[1]) / (erp[5] - erp[1]), 0.2, 0.7, "held-out", "Yu 1999: ERP prolonged gradually over 4 days")
  ## CARAF progression
  cp <- af_trial_pop("caraf")
  oc <- af_run_pop(cp, list(), days = 5 * 365, delta = 24 * 30, start = "eq_low")
  base <- oc[oc$time == 0, ]; keep <- base$ID[base$PAF < 0.5]
  prog <- function(d) 100 * mean(sapply(keep, function(i) any(oc$PAF[oc$ID == i & oc$DAY <= d] > 0.5)))
  add("Rhythm", "CARAF: progression to persistent AF by 5 y (%)", prog(5 * 365), 20, 30, "fitted", "Kerr 2005: 24.7 %")
  add("Rhythm", "CARAF: progression by 1 y (%)", prog(360), 4, 13, "held-out", "Kerr 2005: 8.6 %")
  add("Rhythm", "Paroxysmal AF progression in 1 y, older population (LA 44, LGE 18 %) (%)", {
    hp <- af_trial_pop("caraf"); hp$FIB0 <- hp$FIB0 + 0.06; hp$LAD0 <- hp$LAD0 + 4
    oh <- af_run_pop(hp, list(), days = 365, delta = 24 * 30, start = "eq_low")
    b <- oh[oh$time == 0, ]; k <- b$ID[b$PAF < 0.5]
    100 * mean(sapply(k, function(i) any(oh$PAF[oh$ID == i] > 0.5)))
  }, 8, 25, "held-out", "de Vos 2010 Euro Heart Survey: 15 %")
  ## EARLY-AF: blanking 90 d, recurrence 91-365
  epop <- af_trial_pop("early")
  sab <- af_recur(epop, list(), 365, par = list(ABL_T = 0))
  sdr <- af_recur(epop, list(list("sotalol", 80, 0, 3), list("sotalol", 120, 3, 400)), 365)
  r91 <- function(s) 100 * (1 - s$S[s$DAY == 365] / s$S[s$DAY == 90])
  chz <- function(s) -log(s$S[s$DAY == 365] / s$S[s$DAY == 90])
  add("Rhythm", "EARLY-AF: ablation/drug cumulative-hazard ratio, days 91-365", chz(sab) / chz(sdr), 0.38, 0.62, "fitted", "Andrade 2021: HR 0.48 (0.35-0.66)")
  add("Rhythm", "EARLY-AF cryoablation: recurrence days 91-365 (%)", r91(sab), 36, 50, "held-out (expected miss)", "Andrade 2021: 42.9 % (implanted monitor, episodes >= 30 s)")
  add("Rhythm", "EARLY-AF drug arm (sotalol as proxy): recurrence days 91-365 (%)", r91(sdr), 58, 77, "held-out (expected miss)", "Andrade 2021: 67.8 % (mostly flecainide)")
  ## DECAAF: post-ablation recurrence by fibrosis stage
  for (stg in list(c(1, 0.05, 15.3), c(2, 0.15, 32.6), c(3, 0.25, 45.9), c(4, 0.35, 51.1))) {
    dp <- af_trial_pop("early"); dp$FIB0 <- stg[2]; dp$LAD0 <- 42
    sd <- af_recur(dp, list(), 325, par = list(ABL_T = 0))
    add("Rhythm", sprintf("DECAAF stage %d (LGE %d %%): recurrence by day 325 after 90-d blanking (%%)", stg[1], round(100 * stg[2])),
        100 * (1 - sd$S[sd$DAY == 325] / sd$S[sd$DAY == 90]), stg[3] * 0.6, stg[3] * 1.4, "held-out", sprintf("Marrouche 2014: %.1f %%", stg[3]))
  }

  ## ---- rate ----
  vr <- function(reg, par = list()) { o <- af_run(par, reg, days = 21, delta = 0.5, start = "af"); mean(o$VR[o$DAY >= 20]) }
  add("Rate", "24-h ventricular rate, digoxin 0.25 mg (bpm)", vr(af_reg$digoxin), 76, 82, "fitted", "Farshi 1999: 78.9 +/- 16.3")
  add("Rate", "24-h ventricular rate, diltiazem-CD 240 mg (bpm)", vr(af_reg$diltiazem), 77, 83, "fitted", "Farshi 1999: 80.0 +/- 15.5")
  add("Rate", "24-h ventricular rate, metoprolol succinate 100 mg (atenolol 50 mg) (bpm)", vr(af_reg$metoprolol), 73, 79, "fitted", "Farshi 1999: 75.9 +/- 11.7")
  add("Rate", "24-h ventricular rate, digoxin + diltiazem (bpm)", vr(c(af_reg$digoxin, af_reg$diltiazem)), 62.3, 72.3, "held-out", "Farshi 1999: 67.3 +/- 14.1")
  add("Rate", "24-h ventricular rate, digoxin + beta-blocker (bpm)", vr(c(af_reg$digoxin, af_reg$metoprolol)), 60, 70, "held-out", "Farshi 1999: 65.0 +/- 9.4")
  add("Rate", "Ventricular rate at AF recurrence, dronedarone vs placebo 117.5 (bpm)", vr(af_reg$dronedarone, list(VR0 = 117.5)), 99, 106, "fitted", "Singh 2007: 102.3 (EU), 104.6 (non-EU)")

  ## ---- outcomes (trial emulation at steady state) ----
  AR <- list(H0 = AF_TRIALS$H0_AR, HB = AF_TRIALS$HB_AR, HI = AF_TRIALS$HI_AR)
  AV <- list(H0 = AF_TRIALS$H0_AV, HB = AF_TRIALS$HB_AR, HI = AF_TRIALS$HI_AR)
  AT <- list(H0 = af_h0_score(3.9), HB = AF_TRIALS$HB_ART, HI = AF_TRIALS$HI_AR * AF_TRIALS$HB_ART / AF_TRIALS$HB_AR)
  ar_w <- af_arm_rates("warfarin", AR); ar_x <- af_arm_rates("apixaban", AR); ar_0 <- af_arm_rates("none", AR); ar_a <- af_arm_rates("aspirin", AR)
  av_a <- af_arm_rates("aspirin", AV); av_x <- af_arm_rates("apixaban", AV)
  at_a <- af_arm_rates("aspirin", AT, mix = 0.002, w = 1); at_x <- af_arm_rates("apixaban", AT, mix = 0.002, w = 1)
  stk <- function(r) r[["TE"]] + r[["ICH"]]
  add("Outcomes", "ARISTOTLE warfarin: share of patients with INR 2-3 (TTR proxy, %)", ar_w[["TTR"]], 56, 68, "fitted", "Granger 2011: TTR 62 %")
  add("Outcomes", "ARISTOTLE warfarin: stroke/SE (%/y)", stk(ar_w), 1.45, 1.75, "fitted", "Granger 2011: 1.60")
  add("Outcomes", "ARISTOTLE warfarin: haemorrhagic stroke (%/y)", ar_w[["ICH"]], 0.40, 0.55, "fitted", "Granger 2011: 0.47")
  add("Outcomes", "ARISTOTLE apixaban/warfarin: haemorrhagic stroke HR", ar_x[["ICH"]] / ar_w[["ICH"]], 0.45, 0.57, "fitted", "Granger 2011: 0.51 (0.35-0.75)")
  add("Outcomes", "ARISTOTLE apixaban/warfarin: ischaemic stroke/SE HR", ar_x[["TE"]] / ar_w[["TE"]], 0.85, 0.99, "fitted", "Granger 2011: 0.92 (0.74-1.13)")
  add("Outcomes", "ARISTOTLE apixaban: major bleeding (%/y)", ar_x[["MB"]], 1.9, 2.35, "fitted", "Granger 2011: 2.13")
  add("Outcomes", "ARISTOTLE apixaban/warfarin: major bleeding HR", ar_x[["MB"]] / ar_w[["MB"]], 0.63, 0.75, "fitted", "Granger 2011: 0.69 (0.60-0.80)")
  add("Outcomes", "ARISTOTLE apixaban/warfarin: stroke/SE HR", stk(ar_x) / stk(ar_w), 0.66, 0.95, "held-out", "Granger 2011: 0.79 (0.66-0.95)")
  add("Outcomes", "Warfarin vs no therapy: stroke relative risk", stk(ar_w) / stk(ar_0), 0.26, 0.51, "held-out", "Hart 2007: RRR 64 % (49-74 %)")
  add("Outcomes", "Aspirin vs no therapy: stroke relative risk", stk(ar_a) / stk(ar_0), 0.70, 0.86, "fitted", "Hart 2007: RRR 22 % (6-35 %)")
  add("Outcomes", "AVERROES aspirin: stroke/SE (%/y)", stk(av_a), 3.4, 4.0, "fitted", "Connolly 2011: 3.7")
  add("Outcomes", "AVERROES apixaban/aspirin: stroke/SE HR", stk(av_x) / stk(av_a), 0.40, 0.50, "fitted", "Connolly 2011: 0.45 (0.32-0.62)")
  add("Outcomes", "AVERROES apixaban/aspirin: ICH ratio", av_x[["ICH"]] / av_a[["ICH"]], 0.6, 1.1, "fitted", "Connolly 2011: 11 vs 13 events")
  add("Outcomes", "AVERROES apixaban/aspirin: major bleeding HR", av_x[["MB"]] / av_a[["MB"]], 0.74, 1.75, "held-out", "Connolly 2011: 1.13 (0.74-1.75)")
  add("Outcomes", "ARTESiA aspirin (burden ~0.2 %): stroke/SE (%/y)", stk(at_a), 1.1, 1.4, "fitted", "Healey 2024: 1.24")
  add("Outcomes", "ARTESiA apixaban/aspirin: major bleeding HR", at_x[["MB"]] / at_a[["MB"]], 1.6, 2.0, "fitted", "Healey 2024: 1.80 (1.26-2.57)")
  add("Outcomes", "ARTESiA aspirin: major bleeding (%/y)", at_a[["MB"]], 0.8, 1.1, "fitted", "Healey 2024: 0.94")
  add("Outcomes", "ARTESiA apixaban/aspirin: stroke/SE HR", stk(at_x) / stk(at_a), 0.45, 0.88, "held-out", "Healey 2024: 0.63 (0.45-0.88)")
  add("Outcomes", "ARTESiA apixaban: stroke/SE (%/y)", stk(at_x), 0.6, 1.0, "held-out", "Healey 2024: 0.78")
  g1 <- af_steady_rates(list(), list(H0 = 1), 1); g2 <- af_steady_rates(list(), list(H0 = 1), 0.15)
  add("Outcomes", "Thrombo-embolism, persistent (burden 1) vs paroxysmal (burden 0.15) AF, untreated", g1[["TE"]] / g2[["TE"]], 1.19, 1.61, "held-out", "Ganesan 2016: adjusted HR 1.38 (1.19-1.61)")
  i2 <- function(inr_t) { cl <- uniroot(function(c) af_steady_rates(af_reg$warfarin, c(AR, list(CL_W = c)), 1)[["INR"]] - inr_t, c(0.03, 3))$root
                          af_steady_rates(af_reg$warfarin, c(AR, list(CL_W = cl)), 1) }
  r15 <- i2(1.5); r20 <- i2(2.0); r25 <- i2(2.5); r37 <- i2(3.7)
  add("Outcomes", "Thrombo-embolism at INR 1.5 vs INR 2.0", r15[["TE"]] / r20[["TE"]], 1.3, 6, "held-out", "Hylek 1996: adjusted OR 3.3 (2.4-4.6); steep rise below 2")
  add("Outcomes", "ICH at INR 3.7 vs INR 2.5", r37[["ICH"]] / r25[["ICH"]], 2.3, 9.4, "held-out (expected miss)", "Fang 2004: adjusted OR 4.6 (2.3-9.4) for INR 3.5-3.9")

  out <- do.call(rbind, res)
  if (write) write.csv(out, "af_calibration.csv", row.names = FALSE)
  out
}

## ---------------------------------------------------------------------------
## Script entry point
## ---------------------------------------------------------------------------
if (sys.nframe() == 0L) {
  t0 <- Sys.time()
  sc <- af_scenarios(years = 3, delta = 24)
  sm <- af_scenario_summary(sc)
  write.csv(sm, "af_scenarios.csv", row.names = FALSE)
  cat("\n=== Scenario summary (3 years, default patient) ===\n"); print(as.data.frame(sm), row.names = FALSE)
  v <- af_validate()
  cat("\n=== Validation ===\n")
  print(v[, c("area", "target", "model", "lower", "upper", "pass", "type")], row.names = FALSE)
  cat(sprintf("\n%d/%d checks pass (%.1f min)\n", sum(v$pass), nrow(v), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
