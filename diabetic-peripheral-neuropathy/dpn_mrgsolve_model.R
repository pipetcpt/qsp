## =====================================================================
## Diabetic Peripheral Neuropathy (DPN) — mrgsolve QSP Model
## ---------------------------------------------------------------------
## File:    dpn_mrgsolve_model.R
## Version: v1.1 (2026-12-17) — rebuilt during scheduled validation.
##
## v1.0 (2026-06-30) is superseded. It never parsed in mrgsolve (a
## multi-line @annotated PARAM entry and a /* */ block inside
## [CAPTURE] @annotated). Once those were repaired it compiled but had
## no bounded solution: every disease compartment defaulted to 0, so
## the simulated subject started with HbA1c 0 %, IENFD 0 fibres/mm and
## NCV 0 m/s; ROS and GSH formed a positive feedback loop
## (ROS cleared as kROS_clr*ROS*GSH while GSH was consumed as
## kGSH_loss*ROS*GSH), driving ROS to 33 and GSH to 0.03 by day 150,
## NGF to -160, IENFD to -3470 fibres/mm and NCV to -128 m/s, and
## lsoda aborted at t = 155 d. See dpn_validation_report.md.
##
## ---------------------------------------------------------------------
## Scope (28 ODE compartments):
##   • Drug PK (11) — pregabalin, duloxetine, alpha-lipoic acid (ALA),
##     epalrestat (aldose-reductase inhibitor), capsaicin 8 % patch and
##     lidocaine 5 % plaster effect compartments, and an ALA
##     effect site.
##   • Disease PD (17) — HbA1c, polyol/sorbitol, AGE, ROS, GSH, NF-kB,
##     TNF-alpha, vasa nervorum perfusion, NGF, Schwann/myelin
##     integrity, IENFD, sural NCV, peripheral and central
##     sensitisation, descending inhibitory tone, latent pain drive and
##     cumulative foot-ulcer hazard.
##
## TIME IS IN DAYS. Dose intervals are therefore fractions of a day:
##   QD  -> ii = 1      BID -> ii = 0.5      TID -> ii = 1/3
## (v1.0's example scenarios used ii = 12 and ii = 24, i.e. one dose
## every 12 or 24 DAYS, so every PK scenario was 24-fold under-dosed.)
##
## The model self-initialises in [MAIN]: fast states are placed at the
## analytic steady state implied by the baseline HbA1c, and the slow
## structural states (vasa nervorum, Schwann, IENFD, NCV) are placed on
## an empirical duration-of-diabetes trajectory. No external init list
## is required; the Shiny app and the scenario script rely on this.
##
## Usage:
##   library(mrgsolve)
##   mod <- mread("dpn_mrgsolve_model.R")
##   out <- mrgsim(mod, events = ev(amt = 150, ii = 0.5, addl = 179,
##                                  cmt = "GUT_PG"),
##                 end = 90, delta = 1)
##
## Calibration anchors (see dpn_validation_report.md for achieved vs
## target, and dpn_references.md for sources):
##   A1 Untreated sural NCV decline ~0.5 m/s per year (Dyck,
##      Rochester DNS cohort).
##   A2 Untreated IENFD decline ~0.6 fibres/mm per year.
##   A3 Pregabalin 300 mg/d, 12 wk: NRS change -1.3 vs placebo
##      (Freeman 2008 pooled analysis).
##   A4 Duloxetine 60 mg/d, 12 wk: NRS change -1.2, with 120 mg/d
##      adding little (Goldstein 2005).
##   A5 Capsaicin 8 % patch, 12 wk: NRS change about -0.9 vs
##      low-dose control (Simpson 2017).
##   A6 Epalrestat 50 mg TID, 3 y: NCV decline slowed (ADCT,
##      Hotta 2006).
##   A7 Intensive glycaemic control: ~50-60 % slowing of nerve
##      function decline (DCCT 1993 / Callaghan 2012).
##   A8 Pregabalin Css,avg ~2.8 mg/L at 300 mg/d, t1/2 ~6 h.
##   A9 Duloxetine Css,avg ~0.026 mg/L at 60 mg/d, t1/2 ~12 h.
##   A10 Foot-ulcer incidence ~4-7 % per year once neuropathy is
##      established.
## =====================================================================

[ PROB ]
Diabetic Peripheral Neuropathy QSP Model — v1.1 (2026-12-17)
Glycaemic drive -> polyol / AGE / ROS -> inflammation and endoneurial
hypoxia -> Schwann, IENFD and NCV loss -> peripheral and central
sensitisation -> pain, symptom scores, QoL and foot-ulcer hazard,
with four systemic drugs and two topical agents.

[ PLUGIN ] Rcpp

[ PARAM ] @annotated
// ---------- Patient phenotype ----------
HbA1c0      :  8.5  : Baseline HbA1c (%)
HbA1c_set   : -1    : Target HbA1c (%); negative = keep HbA1c0 (untreated)
k_HbA1c     :  0.02 : HbA1c relaxation rate (1/day)
HbA1c_norm  :  5.5  : HbA1c with no glycaemic injury (%)
HbA1c_ref   :  8.0  : HbA1c defining unit glycaemic drive (%)
DM_DURATION : 10    : Diabetes duration at t=0 (years)
AGE_PT      : 60    : Patient age (years)
BMI         : 30    : BMI (kg/m2)
HTN_FLAG    :  1    : Hypertension (0/1)
SMOKE_FLAG  :  0    : Current smoker (0/1)
ACEI_FLAG   :  0    : ACE inhibitor / ARB on board (0/1)
EGFR        : 75    : eGFR (mL/min/1.73m2); scales pregabalin CL
GLUC_VAR    :  1.0  : Glycaemic variability multiplier (1 = normal)

// ---------- Polyol pathway ----------
kSORB       : 0.35  : Sorbitol pool turnover (1/day)
EP_IC50_AR  : 0.60  : Epalrestat IC50 on aldose reductase (mg/L)

// ---------- AGE / RAGE ----------
kAGE        : 0.004 : AGE pool turnover (1/day; t1/2 ~173 d)
AGE_POW     : 1.5   : Exponent of glycaemic drive on AGE formation

// ---------- ROS / glutathione ----------
kROS        : 0.5   : ROS pool turnover (1/day)
wROS_SORB   : 0.35  : ROS weight on sorbitol
wROS_AGE    : 0.35  : ROS weight on AGE
wROS_GLU    : 0.30  : ROS weight on direct mitochondrial drive
kGSH        : 0.2   : GSH turnover (1/day)
aGSH_ROS    : 0.15  : GSH depletion coefficient per ROS unit
aGSH_SORB   : 0.10  : GSH depletion per sorbitol unit (NADPH drain)
ALA_KE0     : 0.15  : ALA effect-site equilibration rate (1/day)
ALA_EC50    : 0.20  : ALA effect-site EC50 (mg/L)
ALA_GSH_AMP : 0.80  : Maximum fractional GSH rise with ALA
ALA_ROS_AMP : 0.80  : Maximum fractional rise in ROS clearance with ALA
ALA_PS_AMP  : 0.30  : Maximum fractional damping of peripheral drive with ALA

// ---------- Inflammation ----------
kNFKB       : 0.25  : NF-kB turnover (1/day)
wNF_ROS     : 0.60  : NF-kB weight on ROS
wNF_AGE     : 0.40  : NF-kB weight on AGE (RAGE)
kTNF        : 0.30  : TNF-alpha turnover (1/day)

// ---------- Microvascular (vasa nervorum) ----------
kVASA_rep   : 0.020   : Vasa nervorum repair rate (1/day)
kVASA_dmg   : 0.00667 : Vasa nervorum damage rate (1/day per injury unit)
ACEI_PROT   : 0.25    : Fractional protection from ACEi/ARB

// ---------- Nerve growth factor ----------
kNGF        : 0.05  : NGF turnover (1/day)
aNGF_ROS    : 0.20  : NGF suppression per ROS unit
aNGF_HYP    : 0.40  : NGF suppression per unit endoneurial hypoxia

// ---------- Schwann cell / myelin ----------
kSCH_rep    : 0.004  : Schwann/myelin repair rate (1/day, NGF-dependent)
kSCH_dmg    : 0.0018 : Schwann/myelin damage rate (1/day per injury unit)

// ---------- Small fibres (IENFD) ----------
IENFD0        : 12      : Age-matched normal IENFD (fibres/mm)
IENFD_min     : 0.5     : Floor IENFD (fibres/mm)
kIENFD_loss   : 1.49e-4 : IENFD loss rate (1/day per injury unit)
kIENFD_reg    : 3.05e-5 : IENFD regrowth rate (1/day, NGF-dependent)

// ---------- Large fibres (sural NCV) ----------
NCV0        : 48      : Age-matched normal sural NCV (m/s)
NCV_floor   : 28      : Floor NCV in severe DPN (m/s)
kNCV_loss   : 7.60e-5 : NCV loss rate (1/day per injury unit)
kNCV_rec    : 1.50e-5 : NCV recovery rate (1/day, myelin-dependent)

// ---------- Injury-flux weights ----------
wD_ROS      : 0.35  : General damage weight on ROS
wD_AGE      : 0.25  : General damage weight on AGE
wD_TNF      : 0.20  : General damage weight on TNF-alpha
wD_HYP      : 0.20  : General damage weight on hypoxia
wN_SORB     : 0.45  : Myelin/NCV damage weight on sorbitol
wN_AGE      : 0.25  : Myelin/NCV damage weight on AGE
wN_TNF      : 0.15  : Myelin/NCV damage weight on TNF-alpha
wN_HYP      : 0.15  : Myelin/NCV damage weight on hypoxia
HYP_REF     : 0.25  : Reference endoneurial hypoxia (1 - VASA) at anchor

// ---------- Sensitisation ----------
kPS         : 0.08  : Peripheral sensitisation turnover (1/day)
kCS         : 0.04  : Central sensitisation turnover (1/day)
PS_SCALE    : 0.930 : Scale giving PERIPH_S = 1 at the anchor patient
CS_SCALE    : 0.986 : Scale giving CENTRAL_S = 1 at the anchor patient
wPS_TNF     : 0.45  : Peripheral drive weight on TNF-alpha
wPS_ROS     : 0.35  : Peripheral drive weight on ROS
wPS_DEG     : 0.20  : Peripheral drive weight on ongoing fibre degeneration
wCS_PS      : 0.70  : Central drive weight on peripheral sensitisation
wCS_TNF     : 0.30  : Central drive weight on TNF-alpha
kDESC       : 0.10  : Descending tone turnover (1/day)
aDESC_HYP   : 0.30  : Loss of descending tone per unit hypoxia

// ---------- Pain ----------
kPAIN       : 0.20  : Latent pain-drive turnover (1/day)
PAIN_SCALE  : 0.679 : Maps (PERIPH_S + 1.2*CENTRAL_S)/DESC_TONE to drive
PD50        : 1.0   : Pain drive giving NRS 5
NRS_MAX     : 10    : Maximum NRS

// ---------- Pregabalin PK/PD (oral) ----------
PG_KA       : 72    : Absorption rate (1/day; tmax ~1 h)
PG_VD       : 40    : V/F (L)
PG_CL_base  : 105.6 : CL/F (L/day) at eGFR 90 (= 4.4 L/h)
PG_CLren    : 0.95  : Exponent of eGFR on pregabalin CL
PG_EC50     : 1.10  : Plasma EC50 (mg/L) for pain-drive reduction
PG_EMAX     : 0.48  : Maximum fractional pain-drive reduction
PG_EC50_SL  : 1.50  : EC50 for the sleep benefit (mg/L)
PG_EMAX_SL  : 0.40  : Maximum fractional sleep-interference reduction

// ---------- Duloxetine PK/PD (oral) ----------
DLX_KA      : 8     : Absorption rate (1/day)
DLX_LAG     : 0.08  : Absorption lag (day; enteric coat)
DLX_VD      : 1640  : V/F (L)
DLX_CL      : 2273  : CL/F (L/day) = 95 L/h
DLX_EC50    : 0.010 : Plasma EC50 (mg/L) on descending tone
DLX_EMAX    : 0.875 : Maximum fractional gain in descending tone
DLX_CYP2D6  : 1.0   : CYP2D6 activity multiplier (PM 0.4 / EM 1.0 / UM 2.0)

// ---------- Alpha-lipoic acid PK ----------
ALA_KA      : 33    : Absorption rate (1/day; tmax ~0.5 h)
ALA_VD      : 45    : V/F (L)
ALA_CL      : 1485  : CL/F (L/day); t1/2 ~30 min
ALA_F_ORAL  : 0.30  : Oral bioavailability (applied as F on the gut cmt)

// ---------- Epalrestat PK ----------
EP_KA       : 24    : Absorption rate (1/day)
EP_VD       : 25    : V/F (L)
EP_CL       : 180   : CL/F (L/day); t1/2 ~2.3 h

// ---------- Topical agents ----------
CAP_DEF     : 0.62  : Capsaicin 8 % defunctionalisation amplitude
CAP_TAU     : 140   : Capsaicin effect decay time constant (days)
LID_BLOCK   : 0.20  : Lidocaine 5 % peripheral block amplitude
LID_TAU     : 0.5   : Lidocaine effect decay time constant (days)

// ---------- Non-pharmacological ----------
SCS_ON      : 0     : 10 kHz spinal cord stimulation on (0/1)
SCS_EMAX    : 0.86  : Fractional pain-drive reduction with SCS

// ---------- Foot-ulcer hazard ----------
DFU_BASE    : 1.90e-5 : Baseline daily foot-ulcer hazard (intact nerve)
DFU_B_IENFD : 2.40   : Log-hazard per unit fractional IENFD loss
DFU_B_NCV   : 2.00   : Log-hazard per unit fractional NCV loss
DFU_B_VASA  : 1.20   : Log-hazard per unit endoneurial hypoxia

[ CMT ] @annotated
GUT_PG     : Pregabalin gut amount (mg)
CEN_PG     : Pregabalin central amount (mg)
GUT_DLX    : Duloxetine gut amount (mg)
CEN_DLX    : Duloxetine central amount (mg)
GUT_ALA    : Alpha-lipoic acid gut amount (mg)
CEN_ALA    : Alpha-lipoic acid central amount (mg)
GUT_EP     : Epalrestat gut amount (mg)
CEN_EP     : Epalrestat central amount (mg)
CAP_EFF    : Capsaicin patch effect (0-1)
LID_EFF    : Lidocaine plaster effect (0-1)
ALA_EFF    : Alpha-lipoic acid effect site (mg/L)
HbA1c      : Glycated haemoglobin (%)
SORB       : Polyol/sorbitol burden (relative, 1 = anchor patient)
AGE        : AGE burden (relative, 1 = anchor patient)
ROS        : ROS burden (relative)
GSH        : Glutathione (relative, 1 = non-diabetic)
NFKB       : NF-kB activity (relative)
TNFA       : TNF-alpha (relative)
VASA       : Vasa nervorum perfusion (1 = intact)
NGF        : Nerve growth factor support (1 = non-diabetic)
SCHWANN    : Schwann cell / myelin integrity (1 = intact)
IENFD      : Intra-epidermal nerve fibre density (fibres/mm)
NCV        : Sural sensory conduction velocity (m/s)
PERIPH_S   : Peripheral sensitisation (relative)
CENTRAL_S  : Central sensitisation (relative)
DESC_TONE  : Descending inhibitory tone (1 = non-diabetic)
PAIN_DRIVE : Latent pain drive (relative)
DFU_HAZ_C  : Cumulative foot-ulcer hazard

[ MAIN ]
// ---- Derived clearances -------------------------------------------
double PG_CL     = PG_CL_base * pow(EGFR / 90.0, PG_CLren);
double DLX_CL_ef = DLX_CL * DLX_CYP2D6;

F_GUT_ALA    = ALA_F_ORAL;     // oral bioavailability (v1.0 declared
                               // ALA_F_oral but never used it)
ALAG_GUT_DLX = DLX_LAG;

// ---- Vascular / lifestyle risk multiplier -------------------------
double RISK = 1.0 + 0.25 * HTN_FLAG + 0.35 * SMOKE_FLAG
            + 0.02 * (BMI - 25.0);
if (RISK < 0.8) RISK = 0.8;

// ---- Glycaemic drive at baseline ----------------------------------
double iG = (HbA1c0 - HbA1c_norm) / (HbA1c_ref - HbA1c_norm);
if (iG < 0.0) iG = 0.0;

// ---- Analytic steady state of the fast metabolic block ------------
// Fixed-point solve of (SORB, AGE, ROS, GSH) with no drug on board.
double iSORB = iG;
double iAGE  = pow(iG, AGE_POW);
double iROS = 1.0;
double iGSH = 1.0;
for (int i = 0; i < 80; i++) {
  iGSH = 1.0 / (1.0 + aGSH_ROS * iROS + aGSH_SORB * iSORB);
  iROS = (wROS_SORB * iSORB + wROS_AGE * iAGE + wROS_GLU * iG)
         * GLUC_VAR / (0.5 + 0.5 * iGSH);
}
double iNFKB = wNF_ROS * iROS + wNF_AGE * iAGE;
double iTNFA = iNFKB;

// ---- Slow structural states on a duration-of-diabetes trajectory --
double injV0 = (0.5 * iROS + 0.3 * iAGE + 0.2 * iTNFA) * RISK
             * (1.0 - ACEI_PROT * ACEI_FLAG);
double iVASA = kVASA_rep / (kVASA_rep + kVASA_dmg * injV0);
double iHYP  = 1.0 - iVASA;
double iNGF  = 1.0 / (1.0 + aNGF_ROS * iROS + aNGF_HYP * iHYP);

double iDMG  = wD_ROS * iROS + wD_AGE * iAGE + wD_TNF * iTNFA
             + wD_HYP * (iHYP / HYP_REF);
double iDMGN = wN_SORB * iSORB + wN_AGE * iAGE + wN_TNF * iTNFA
             + wN_HYP * (iHYP / HYP_REF);

double iSCH = kSCH_rep * iNGF
            / (kSCH_rep * iNGF + kSCH_dmg * iDMGN);

// Closed-form solution of the IENFD and NCV relaxations after
// DM_DURATION years at the above injury flux.
double td  = DM_DURATION * 365.0;
double aI  = kIENFD_loss * iDMG;
double bI  = kIENFD_reg  * iNGF;
double Ieq = (aI * IENFD_min + bI * IENFD0) / (aI + bI);
double iIENFD = Ieq + (IENFD0 - Ieq) * exp(-(aI + bI) * td);

double aN  = kNCV_loss * iDMGN;
double bN  = kNCV_rec  * iSCH;
double Neq = (aN * NCV_floor + bN * NCV0) / (aN + bN);
double iNCV = Neq + (NCV0 - Neq) * exp(-(aN + bN) * td);

// ---- Sensitisation and pain at baseline ---------------------------
double iDEG = iDMG * (iIENFD - IENFD_min) / 11.0;
double iPS  = PS_SCALE * (wPS_TNF * iTNFA + wPS_ROS * iROS
                          + wPS_DEG * iDEG);
double iCS  = CS_SCALE * (wCS_PS * iPS + wCS_TNF * iTNFA);
double iDT  = 1.0 - aDESC_HYP * (iHYP - HYP_REF);
if (iDT < 0.2) iDT = 0.2;
double iPDR = PAIN_SCALE * (iPS + 1.2 * iCS) / iDT;

// ---- Initial conditions -------------------------------------------
HbA1c_0      = HbA1c0;
SORB_0       = iSORB;
AGE_0        = iAGE;
ROS_0        = iROS;
GSH_0        = iGSH;
NFKB_0       = iNFKB;
TNFA_0       = iTNFA;
VASA_0       = iVASA;
NGF_0        = iNGF;
SCHWANN_0    = iSCH;
IENFD_0      = iIENFD;
NCV_0        = iNCV;
PERIPH_S_0   = iPS;
CENTRAL_S_0  = iCS;
DESC_TONE_0  = iDT;
PAIN_DRIVE_0 = iPDR;
DFU_HAZ_C_0  = 0.0;

[ ODE ]
// ===================== PK ==========================================
dxdt_GUT_PG  = -PG_KA * GUT_PG;
dxdt_CEN_PG  =  PG_KA * GUT_PG  - (PG_CL / PG_VD) * CEN_PG;
double Cp_PG = CEN_PG / PG_VD;

dxdt_GUT_DLX  = -DLX_KA * GUT_DLX;
dxdt_CEN_DLX  =  DLX_KA * GUT_DLX - (DLX_CL_ef / DLX_VD) * CEN_DLX;
double Cp_DLX = CEN_DLX / DLX_VD;

dxdt_GUT_ALA  = -ALA_KA * GUT_ALA;
dxdt_CEN_ALA  =  ALA_KA * GUT_ALA - (ALA_CL / ALA_VD) * CEN_ALA;
double Cp_ALA = CEN_ALA / ALA_VD;

dxdt_GUT_EP   = -EP_KA * GUT_EP;
dxdt_CEN_EP   =  EP_KA * GUT_EP - (EP_CL / EP_VD) * CEN_EP;
double Cp_EP  = CEN_EP / EP_VD;

dxdt_CAP_EFF  = -CAP_EFF / CAP_TAU;   // set by a bolus into CAP_EFF
dxdt_LID_EFF  = -LID_EFF / LID_TAU;   // set by a bolus into LID_EFF

// ===================== Glycaemia ===================================
double tgt = (HbA1c_set < 0.0) ? HbA1c0 : HbA1c_set;
dxdt_HbA1c = -k_HbA1c * (HbA1c - tgt);

double G = (HbA1c - HbA1c_norm) / (HbA1c_ref - HbA1c_norm);
if (G < 0.0) G = 0.0;

// ===================== Polyol pathway ==============================
double AR_inh = 1.0 / (1.0 + Cp_EP / EP_IC50_AR);   // fraction active
dxdt_SORB = kSORB * (G * AR_inh - SORB);

// ===================== AGE / RAGE ==================================
dxdt_AGE = kAGE * (pow(G, AGE_POW) - AGE);

// ===================== ROS / glutathione ===========================
dxdt_ALA_EFF = ALA_KE0 * (Cp_ALA - ALA_EFF);
double ALA_eff = ALA_EFF / (ALA_EC50 + ALA_EFF);
double gsh_tgt = (1.0 + ALA_GSH_AMP * ALA_eff)
               / (1.0 + aGSH_ROS * ROS + aGSH_SORB * SORB);
dxdt_GSH = kGSH * (gsh_tgt - GSH);

double ANTIOX = (0.5 + 0.5 * GSH) * (1.0 + ALA_ROS_AMP * ALA_eff);
double ros_tgt = (wROS_SORB * SORB + wROS_AGE * AGE + wROS_GLU * G)
               * GLUC_VAR / ANTIOX;
dxdt_ROS = kROS * (ros_tgt - ROS);

// ===================== Inflammation ================================
dxdt_NFKB = kNFKB * (wNF_ROS * ROS + wNF_AGE * AGE - NFKB);
dxdt_TNFA = kTNF  * (NFKB - TNFA);

// ===================== Vasa nervorum ===============================
double RISK_t = 1.0 + 0.25 * HTN_FLAG + 0.35 * SMOKE_FLAG
              + 0.02 * (BMI - 25.0);
if (RISK_t < 0.8) RISK_t = 0.8;
double injV = (0.5 * ROS + 0.3 * AGE + 0.2 * TNFA) * RISK_t
            * (1.0 - ACEI_PROT * ACEI_FLAG);
dxdt_VASA = kVASA_rep * (1.0 - VASA) - kVASA_dmg * injV * VASA;

double HYP = 1.0 - VASA;

// ===================== NGF =========================================
double ngf_tgt = 1.0 / (1.0 + aNGF_ROS * ROS + aNGF_HYP * HYP);
dxdt_NGF = kNGF * (ngf_tgt - NGF);

// ===================== Injury fluxes ===============================
double DMG  = wD_ROS * ROS + wD_AGE * AGE + wD_TNF * TNFA
            + wD_HYP * (HYP / HYP_REF);
double DMGN = wN_SORB * SORB + wN_AGE * AGE + wN_TNF * TNFA
            + wN_HYP * (HYP / HYP_REF);

// ===================== Schwann / myelin ============================
dxdt_SCHWANN = kSCH_rep * NGF * (1.0 - SCHWANN)
             - kSCH_dmg * DMGN * SCHWANN;

// ===================== Small fibres (IENFD) ========================
double degen = kIENFD_loss * DMG * (IENFD - IENFD_min);
dxdt_IENFD = -degen + kIENFD_reg * NGF * (IENFD0 - IENFD);

// ===================== Large fibres (NCV) ==========================
dxdt_NCV = -kNCV_loss * DMGN * (NCV - NCV_floor)
         +  kNCV_rec  * SCHWANN * (NCV0 - NCV);

// ===================== Sensitisation ===============================
double cap_block = CAP_DEF   * CAP_EFF;
double lid_block = LID_BLOCK * LID_EFF;
double block = (1.0 - cap_block) * (1.0 - lid_block);
if (block < 0.0) block = 0.0;

double DEG = DMG * (IENFD - IENFD_min) / 11.0;  // normalised degeneration
double ps_tgt = PS_SCALE * (wPS_TNF * TNFA + wPS_ROS * ROS
                            + wPS_DEG * DEG) * block
              * (1.0 - ALA_PS_AMP * ALA_eff);
dxdt_PERIPH_S = kPS * (ps_tgt - PERIPH_S);

double cs_tgt = CS_SCALE * (wCS_PS * PERIPH_S + wCS_TNF * TNFA);
dxdt_CENTRAL_S = kCS * (cs_tgt - CENTRAL_S);

// ===================== Descending inhibition =======================
double DLX_eff = Cp_DLX / (DLX_EC50 + Cp_DLX);
double dt_tgt  = (1.0 - aDESC_HYP * (HYP - HYP_REF))
               * (1.0 + DLX_EMAX * DLX_eff);
if (dt_tgt < 0.2) dt_tgt = 0.2;
dxdt_DESC_TONE = kDESC * (dt_tgt - DESC_TONE);

// ===================== Latent pain drive ===========================
double PG_eff = PG_EMAX * Cp_PG / (PG_EC50 + Cp_PG);
double pd_tgt = PAIN_SCALE * (PERIPH_S + 1.2 * CENTRAL_S) / DESC_TONE
              * (1.0 - PG_eff) * (1.0 - SCS_EMAX * SCS_ON);
if (pd_tgt < 0.0) pd_tgt = 0.0;
dxdt_PAIN_DRIVE = kPAIN * (pd_tgt - PAIN_DRIVE);

// ===================== Foot-ulcer hazard ===========================
double haz = DFU_BASE
           * exp(DFU_B_IENFD * (1.0 - IENFD / IENFD0)
               + DFU_B_NCV   * (1.0 - NCV   / NCV0)
               + DFU_B_VASA  * HYP);
dxdt_DFU_HAZ_C = haz;

[ TABLE ]
double NRS = NRS_MAX * PAIN_DRIVE / (PAIN_DRIVE + PD50);
if (NRS < 0.0)  NRS = 0.0;
if (NRS > NRS_MAX) NRS = NRS_MAX;

double hypoxia    = 1.0 - VASA;
double IENFD_loss = IENFD0 - IENFD;
double NCV_loss   = NCV0 - NCV;

// Michigan Neuropathy Screening Instrument, examination part (0-10)
double MNSI = 1.0
            + 4.0 * (1.0 - IENFD / IENFD0)
            + 3.0 * (1.0 - NCV   / NCV0)
            + 0.25 * NRS;
if (MNSI < 0.0)  MNSI = 0.0;
if (MNSI > 10.0) MNSI = 10.0;

// Toronto Clinical Neuropathy Score (0-19)
double TCNS = 10.0 * (1.0 - IENFD / IENFD0)
            +  9.0 * (1.0 - NCV   / NCV0);
if (TCNS < 0.0)  TCNS = 0.0;
if (TCNS > 19.0) TCNS = 19.0;

double BPI_INT = 0.75 * NRS + 1.5 * hypoxia;
if (BPI_INT > 10.0) BPI_INT = 10.0;

double SLEEP_INTERF = 0.75 * NRS
    * (1.0 - PG_EMAX_SL * Cp_PG / (PG_EC50_SL + Cp_PG));
if (SLEEP_INTERF < 0.0) SLEEP_INTERF = 0.0;

// Norfolk QoL-DN: higher = better quality of life (0-100)
double Norfolk_QoL = 100.0
                   - 4.5 * NRS
                   - 1.8 * IENFD_loss
                   - 0.9 * NCV_loss
                   - 2.0 * SLEEP_INTERF;
if (Norfolk_QoL < 0.0)   Norfolk_QoL = 0.0;
if (Norfolk_QoL > 100.0) Norfolk_QoL = 100.0;

double DFU_INC = 1.0 - exp(-DFU_HAZ_C);

[ CAPTURE ] @annotated
Cp_PG        : Pregabalin plasma (mg/L)
Cp_DLX       : Duloxetine plasma (mg/L)
Cp_ALA       : Alpha-lipoic acid plasma (mg/L)
Cp_EP        : Epalrestat plasma (mg/L)
NRS          : Pain numerical rating scale (0-10)
MNSI         : Michigan Neuropathy Screening Instrument exam (0-10)
TCNS         : Toronto Clinical Neuropathy Score (0-19)
BPI_INT      : Brief Pain Inventory interference (0-10)
SLEEP_INTERF : Sleep interference (0-10)
Norfolk_QoL  : Norfolk QoL-DN (0-100, higher is better)
DFU_INC      : Cumulative foot-ulcer incidence
hypoxia      : Endoneurial hypoxia (1 - VASA)
IENFD_loss   : IENFD loss vs age-matched normal (fibres/mm)
NCV_loss     : Sural NCV loss vs age-matched normal (m/s)
DMG          : General injury flux (relative)
DMGN         : Myelin/NCV injury flux (relative)
G            : Glycaemic drive (1 = HbA1c 8.0 %)
