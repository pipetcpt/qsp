## =============================================================================
## Crohn's Disease (CD) — Quantitative Systems Pharmacology model, v2
## mrgsolve implementation · rebuilt 2026-12-16 during library re-validation
## =============================================================================
##
## WHY v2
##   v1 never compiled (every compartment declared twice in $CMT and $INIT,
##   locals in $ODE re-declared as captures, captured names never declared).
##   Patched so it could run, it had no active disease in it (untreated CDAI was
##   exactly 150, i.e. the remission threshold), its baseline was not a steady
##   state (calprotectin 800 -> 1046, Hb 10.5 -> 11.4), its T-cell equations had
##   neutral equilibria (any drug drove Th17 to 1e-5 and Treg grew 26-fold),
##   and azathioprine fed its own 6-TGN compartment (6-TGN reached 5.3 million).
##   See cd_validation_report.md.
##
## STRUCTURE (28 ODE states, time unit = DAY throughout)
##   Drug PK (13): infliximab 2-cpt + anti-infliximab antibody (ATI) titre;
##     adalimumab SC depot + central; ustekinumab SC depot + central;
##     vedolizumab 2-cpt with linear + saturable (target-mediated) elimination;
##     upadacitinib (daily-average PK); prednisolone (daily-average PK);
##     azathioprine gut + RBC 6-thioguanine nucleotides (6-TGN).
##   Disease (15): luminal antigen/bacterial translocation (BAC), activated
##     lamina-propria myeloid cells (APC), TNF, IL-12/23 p40 (P40), IL-6,
##     mucosal Th1, Th17, Treg, neutrophils (NEUT), ulcer burden (ULC),
##     symptom state (SYM -> CDAI), CRP, faecal calprotectin (FC),
##     serum albumin (ALB), haemoglobin (HGB).
##
##   Every disease state except ULC/CRP/FC/ALB/HGB/SYM is normalised to 1 in
##   the patient's untreated active state, and every production term equals 1
##   when its inputs equal 1, so the untreated network is an EXACT fixed point
##   for any patient phenotype. The feedback loops (ulcer -> translocation ->
##   myeloid activation, TNF autocrine, IL-12/23 -> T cell -> TNF) were
##   down-weighted until no phenotype at the 2.5-SD extremes is bistable: a
##   drug suppresses disease, and disease returns after withdrawal.
##
## PATIENT PHENOTYPE (virtual population, see cd_vpop())
##   WT   share of mucosal injury carried by the TNF arm  (anti-TNF dependence)
##   W23  share of IL-12/23 signal that ustekinumab can remove
##   FHOME fraction of effector T cells replenished by a4b7 homing (vedolizumab)
##   CDAI0, ULC0 (-> SES-CD), CRP0, FC0, ALB_N, HGB_N, IMM (immunogenicity), TPMT
##
## CALIBRATION (cd_validation_check.R asserts every number; 61/79 checks pass)
##   PK : Fasanmade 2011 (IFX CL 0.367 L/d, V1 3.58 L, V2 1.29 L, Q 0.146 L/d,
##        t1/2 12.4 d; ATI and low albumin raise CL), Rosario 2015 (VDZ CL_L
##        0.155 L/d, Vc 3.19 L, Vp 1.66 L, Vmax 0.265 mg/d, Km 0.964 ug/mL),
##        Adedokun 2018 (UST trough q8w ~3x q12w), adalimumab label (F 0.64,
##        maintenance trough ~7 ug/mL), Dubinsky 2000 (6-TGN > 235 pmol).
##   Fitted efficacy (CDAI < 150 unless stated): Targan 1997, CLASSIC-I,
##        SONIC (remission, mucosal healing, ATI), UNITI-1/-2, GEMINI 2 w6,
##        U-EXCEL; placebo arms of the same trials.
##   Held out: ACCENT I, CHARM, IM-UNITI, GEMINI 2 maintenance, U-EXCEED,
##        U-ENDURE, SEAVUE, Munkholm 1994.
##   Recorded misses (see cd_validation_report.md): placebo remission is
##        under-predicted in trials with high placebo rates (U-EXCEL 29 %,
##        IM-UNITI maintenance 36 %) because the model has no spontaneous
##        remission; ustekinumab acts too fast at week 6 and plateaus too low
##        at week 52; endoscopic response to upadacitinib is over-predicted.
##
## USAGE
##   source("cd_mrgsolve_model.R")                 # builds model, runs demo
##   CD_SOURCE_ONLY <- TRUE; source("cd_mrgsolve_model.R")   # model only
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

cd_code <- '
$PROB Crohn disease QSP v2 (28 states, time in days)

$PARAM @annotated
// ---------------- infliximab (Fasanmade 2011, typical 68-kg adult) --------
CL_IFX  : 0.367 : IFX linear clearance (L/d)
V1_IFX  : 3.58  : IFX central volume (L)
V2_IFX  : 1.29  : IFX peripheral volume (L)
Q_IFX   : 0.146 : IFX inter-compartmental clearance (L/d)
ALBEXP  : -1.17 : albumin exponent on mAb clearance (Fasanmade 2009)
EATI    : 2.0   : max fractional CL increase from ATI (3-fold at saturation)
KATIF   : 0.020 : ATI formation rate per unit IMM (titre/d)
KATID   : 0.010 : ATI decay (1/d)
CTOL    : 8.0   : IFX conc giving 50 % high-zone suppression of ATI (ug/mL)
ITGN    : 0.97  : max suppression of ATI formation by 6-TGN
EC50_TGNI: 40   : 6-TGN giving 50 % suppression of ATI formation (pmol/8e8 RBC)
IMM     : 1.0   : patient immunogenicity multiplier [IIV]
// ---------------- adalimumab (label: F 0.64, t1/2 ~ 2 wk) ------------------
CL_ADA  : 0.24  : ADA clearance (L/d)
V_ADA   : 5.5   : ADA volume (L)
KA_ADA  : 0.28  : SC absorption (1/d)
F_ADA   : 0.64  : SC bioavailability
// ---------------- ustekinumab (Adedokun 2018 / label) ----------------------
CL_UST  : 0.19  : UST clearance (L/d)
V_UST   : 4.6   : UST volume (L)
KA_UST  : 0.35  : SC absorption (1/d)
F_UST   : 0.79  : SC bioavailability
// ---------------- vedolizumab (Rosario 2015) --------------------------------
CL_VDZ  : 0.155 : VDZ linear clearance (L/d)
V1_VDZ  : 3.19  : VDZ central volume (L)
V2_VDZ  : 1.66  : VDZ peripheral volume (L)
Q_VDZ   : 0.12  : VDZ inter-compartmental clearance (L/d) [ASSUMED]
VM_VDZ  : 0.265 : VDZ saturable elimination Vmax (mg/d)
KM_VDZ  : 0.964 : VDZ saturable elimination Km (ug/mL)
// ---------------- upadacitinib ER, daily-average PK ------------------------
CL_UPA  : 1080  : UPA CL/F (L/d) -> Cavg 45 mg = 42 ng/mL
V_UPA   : 210   : UPA V/F (L)
// ---------------- prednisolone, daily-average PK ----------------------------
CL_PRED : 240   : prednisolone CL (L/d)
V_PRED  : 50    : prednisolone V (L)
// ---------------- azathioprine -> 6-TGN -------------------------------------
KA_AZA  : 10    : AZA absorption/conversion (1/d)
FTGN    : 1.71  : 6-TGN at steady state per mg/d AZA (pmol/8e8 RBC)
K_TGN   : 0.14  : 6-TGN elimination (1/d), t1/2 5 d (RBC pool)
TPMT    : 1.0   : TPMT-dependent 6-TGN yield multiplier [IIV]
// ---------------- drug potency ----------------------------------------------
KI_IFX  : 3.5   : serum IFX giving 50 % mucosal TNF neutralisation (ug/mL)
KI_ADA  : 3.0   : serum ADA giving 50 % mucosal TNF neutralisation (ug/mL)
IMAX_TNF: 0.97  : max TNF neutralisation
KI_UST  : 0.1  : serum UST giving 50 % p40 neutralisation (ug/mL)
KD_VDZ  : 0.10  : serum VDZ giving 50 % block of a4b7-MAdCAM homing (ug/mL)
EC50_UPA: 7    : UPA conc giving 50 % JAK1 inhibition (ng/mL)
IMAX_UPA: 0.95  : max JAK1 inhibition
EC50_GC : 0.08  : prednisolone giving 50 % GR effect (mg/L)
EC50_TGN: 235   : 6-TGN giving 50 % effect (pmol/8e8 RBC; Dubinsky 2000)
// ---------------- network rate constants (1/d) -----------------------------
K_BAC   : 2.0   : antigen/translocation turnover
K_APC   : 0.5   : myeloid cell turnover
K_TNF   : 8.0   : TNF turnover
K_P40   : 5.0   : IL-12/23 turnover
K_IL6   : 8.0   : IL-6 turnover
K_TH    : 0.05  : effector T-cell turnover (t1/2 14 d)
K_REG   : 0.05  : Treg turnover
K_NEU   : 1.0   : tissue neutrophil turnover
K_ULC   : 0.03 : ulcer healing/formation (t1/2 46 d)
K_SYM   : 0.25  : symptom equilibration (t1/2 2.8 d)
K_CRP   : 0.8   : CRP turnover (t1/2 ~ 21 h)
K_FC    : 0.5   : calprotectin turnover
K_ALB   : 0.035 : albumin turnover (t1/2 20 d)
K_HGB   : 0.0083: red-cell turnover (120 d)
// ---------------- network couplings ----------------------------------------
FU      : 0.25   : share of antigen exposure from ulcer-driven translocation
WIA     : 0.05   : IFN-g (Th1) licensing of myeloid activation
WIL23   : 0.15   : IL-23 -> GM-CSF/ILC3 amplification of myeloid activation
WT      : 0.45  : TNF share of injury / myeloid amplification [IIV]
KTA     : 0.3   : fraction of WT acting as autocrine TNF -> myeloid / MAdCAM-1 feedback
W23     : 0.6   : IL-12/23 share of T-cell differentiation [IIV]
FHOME   : 0.55  : share of effector T cells replenished by homing [IIV]
AREG    : 0.5   : Treg-mediated effector death at baseline
GREG    : 0.3   : Treg expansion when TNF is neutralised
A23     : 0.4   : extra effector death when IL-23 survival signal is removed
AAPO    : 0.8   : extra effector death from mTNF reverse signalling (anti-TNF)
AGC     : 1.0   : extra effector death at full GR occupancy
ATGN    : 1.0   : extra effector death at full 6-TGN effect (Rac1 apoptosis)
JTH1    : 0.7   : JAK1 dependence of Th1 differentiation (IL-12/IFN-g)
JTH17   : 0.8   : JAK1 dependence of Th17 differentiation (IL-6/IL-23)
JAPC    : 0.7   : JAK1 dependence of myeloid activation (IFN-g, GM-CSF)
JTNF    : 0.6   : JAK1 dependence of TNF transcription (IFN-g priming)
GGC     : 0.5  : GR suppression of cytokine transcription
NULC    : 1.6   : ulcer formation exponent on inflammation
PSYM    : 1.2   : symptom exponent
WSU     : 0.35  : ulcer share of symptom drive
GGCS    : 0.15  : direct symptomatic GR effect (appetite, wellbeing)
PBO     : 0.0   : placebo (expectation) effect on symptoms, 0-1
// ---------------- patient baseline (observables) --------------------------
CDAI0   : 300   : untreated CDAI
CDAIF   : 60    : CDAI floor with no inflammation (functional symptoms)
ULC0    : 0.30  : untreated ulcer burden (SES-CD = 40*ULC)
CRP0    : 15    : untreated CRP (mg/L)
CRPN    : 1.0   : CRP with no inflammation (mg/L)
FC0     : 900   : untreated calprotectin (ug/g)
FCN     : 30    : calprotectin with no inflammation (ug/g)
ALB_N   : 4.3   : albumin with no inflammation (g/dL)
DALB    : 0.6   : albumin fall at baseline inflammation (g/dL)
HGB_N   : 14.0  : Hb with no inflammation (g/dL)
DHGB    : 2.0   : Hb fall at baseline IL-6 signalling (g/dL)

$CMT @annotated
IFX1  : infliximab central (mg)
IFX2  : infliximab peripheral (mg)
ATI   : antibodies to infliximab (titre, a.u.)
ADAD  : adalimumab SC depot (mg)
ADAC  : adalimumab central (mg)
USTD  : ustekinumab SC depot (mg)
USTC  : ustekinumab central (mg)
VDZ1  : vedolizumab central (mg)
VDZ2  : vedolizumab peripheral (mg)
UPA   : upadacitinib (mg)
PRED  : prednisolone (mg)
AZAG  : azathioprine gut (mg)
TGN   : RBC 6-TGN (pmol/8e8 RBC)
BAC   : luminal antigen / translocation (norm.)
APC   : activated myeloid cells (norm.)
TNF   : mucosal TNF, total (norm.)
P40   : IL-12/23 p40, total (norm.)
IL6   : IL-6 (norm.)
TH1   : mucosal Th1 (norm.)
TH17  : mucosal Th17 (norm.)
TREG  : mucosal Treg (norm.)
NEUT  : mucosal neutrophils (norm.)
ULC   : ulcer burden (0-1)
SYM   : symptom state (norm.)
CRP   : C-reactive protein (mg/L)
FC    : faecal calprotectin (ug/g)
ALB   : serum albumin (g/dL)
HGB   : haemoglobin (g/dL)

$MAIN
BAC_0 = 1; APC_0 = 1; TNF_0 = 1; P40_0 = 1; IL6_0 = 1;
TH1_0 = 1; TH17_0 = 1; TREG_0 = 1; NEUT_0 = 1; SYM_0 = 1;
ULC_0 = ULC0; CRP_0 = CRP0; FC_0 = FC0;
ALB_0 = ALB_N - DALB; HGB_0 = HGB_N - DHGB;

$ODE
// ---------------- concentrations --------------------------------------------
double Cifx = IFX1 / V1_IFX;                 // ug/mL
double Cada = ADAC / V_ADA;
double Cust = USTC / V_UST;
double Cvdz = VDZ1 / V1_VDZ;
double Cupa = UPA / V_UPA * 1000.0;          // ng/mL
double Cprd = PRED / V_PRED;                 // mg/L
double albf = ALB / 4.1; if (albf < 0.3) albf = 0.3;
double fATI = ATI / (ATI + 1.0);

// ---------------- drug effects ----------------------------------------------
double Iifx = Cifx / (Cifx + KI_IFX);
double Iada = Cada / (Cada + KI_ADA);
double Itnf = IMAX_TNF * (1.0 - (1.0 - Iifx) * (1.0 - Iada));
double Iust = Cust / (Cust + KI_UST);
double RO   = Cvdz / (Cvdz + KD_VDZ);
double JAK  = 1.0 - IMAX_UPA * Cupa / (Cupa + EC50_UPA);   // JAK1 signalling left
double GC   = Cprd / (Cprd + EC50_GC);
double Etgn = TGN / (TGN + EC50_TGN);

// ---------------- infliximab + ATI ------------------------------------------
double CLi = CL_IFX * pow(albf, ALBEXP) * (1.0 + EATI * fATI);
dxdt_IFX1 = -(CLi / V1_IFX) * IFX1 - (Q_IFX / V1_IFX) * IFX1 + (Q_IFX / V2_IFX) * IFX2;
dxdt_IFX2 =  (Q_IFX / V1_IFX) * IFX1 - (Q_IFX / V2_IFX) * IFX2;
double antig = Cifx / (Cifx + 0.1);                       // drug present
double tol   = 1.0 / (1.0 + Cifx / CTOL);                 // high-zone tolerance
double Etgi  = TGN / (TGN + EC50_TGNI);                 // thiopurine anti-ATI effect
dxdt_ATI = KATIF * IMM * antig * tol * (1.0 - ITGN * Etgi) - KATID * ATI;

// ---------------- adalimumab / ustekinumab ---------------------------------
dxdt_ADAD = -KA_ADA * ADAD;
dxdt_ADAC =  KA_ADA * F_ADA * ADAD - (CL_ADA * pow(albf, -1.0) / V_ADA) * ADAC;
dxdt_USTD = -KA_UST * USTD;
dxdt_USTC =  KA_UST * F_UST * USTD - (CL_UST * pow(albf, -1.0) / V_UST) * USTC;

// ---------------- vedolizumab (linear + saturable) -------------------------
dxdt_VDZ1 = -(CL_VDZ / V1_VDZ) * VDZ1 - VM_VDZ * Cvdz / (KM_VDZ + Cvdz)
            - (Q_VDZ / V1_VDZ) * VDZ1 + (Q_VDZ / V2_VDZ) * VDZ2;
dxdt_VDZ2 =  (Q_VDZ / V1_VDZ) * VDZ1 - (Q_VDZ / V2_VDZ) * VDZ2;

// ---------------- small molecules -------------------------------------------
dxdt_UPA  = -(CL_UPA / V_UPA) * UPA;
dxdt_PRED = -(CL_PRED / V_PRED) * PRED;
dxdt_AZAG = -KA_AZA * AZAG;
dxdt_TGN  =  K_TGN * FTGN * TPMT * KA_AZA * AZAG - K_TGN * TGN;

// ---------------- disease network -------------------------------------------
double TNFf = TNF * (1.0 - Itnf);                 // free, bioactive TNF
double P40f = P40 * (1.0 - Iust);
double IL6s = IL6 * JAK;                           // IL-6 -> STAT3 signal (JAK1)
double gcs  = 1.0 - GGC * GC;                      // GR transrepression

// antigen exposure: basal + ulcer-driven translocation
dxdt_BAC = K_BAC * ((1.0 - FU) + FU * ULC / ULC0 - BAC);

// activated myeloid cells: antigen x IFN-g licensing x TNF autocrine
double P40n = (1.0 - W23) + W23 * P40f;        // IL-12/23 signal reaching cells
double dA = BAC * (1.0 + WIA * (TH1 - 1.0)) * (1.0 + KTA * WT * (TNFf - 1.0))
          * (1.0 + WIL23 * (P40n - 1.0))
          * (1.0 - JAPC * (1.0 - JAK)) * gcs;
if (dA < 0.0) dA = 0.0;
dxdt_APC = K_APC * (dA - APC);

// cytokines (fast)
dxdt_TNF = K_TNF * ((0.45 * APC + 0.45 * TH1 + 0.10) * (1.0 - JTNF * (1.0 - JAK)) * gcs - TNF);
dxdt_P40 = K_P40 * (APC * gcs - P40);
dxdt_IL6 = K_IL6 * ((0.5 * APC + 0.2 * TH17 + 0.3) * (1.0 + WT * (TNFf - 1.0)) * gcs - IL6);

// effector T cells: homing (a4b7/MAdCAM-1, TNF-induced) + local differentiation
double MAd  = 1.0 + KTA * WT * (TNFf - 1.0); if (MAd < 0.2) MAd = 0.2;
double HOME = (1.0 - RO) * MAd;
double D1   = P40n * (1.0 - JTH1 * (1.0 - JAK));
double D17  = P40n * (0.6 + 0.4 * IL6s)
            * (1.0 - JTH17 * (1.0 - JAK));
double DTH  = (1.0 + AREG * (TREG - 1.0)) * (1.0 + AAPO * Itnf) * (1.0 + A23 * (1.0 - P40n))
            * (1.0 + AGC * GC) * (1.0 + ATGN * Etgn);
if (DTH < 0.2) DTH = 0.2;
dxdt_TH1  = K_TH * (FHOME * HOME + (1.0 - FHOME) * D1  - TH1  * DTH);
dxdt_TH17 = K_TH * (FHOME * HOME + (1.0 - FHOME) * D17 - TH17 * DTH);
dxdt_TREG = K_REG * (1.0 + GREG * (1.0 - TNFf) - TREG);

// neutrophils: IL-17 (Th17), TNF (CXCL8), antigen
dxdt_NEUT = K_NEU * ((0.40 * TH17 + 0.25 * P40n + 0.35 * BAC) * (1.0 + WT * (TNFf - 1.0)) * gcs - NEUT);

// mucosal inflammation index (1 = untreated)
// IL-12/23 also injures directly through innate IL-17/IL-22/GM-CSF (ILC3, NK)
double INF = WT * TNFf + (1.0 - WT) * (0.20 * NEUT + 0.25 * TH1 + 0.20 * TH17 + 0.10 * IL6s + 0.25 * P40n);
if (INF < 0.0) INF = 0.0;

// ulcers: formation ~ INF^n on intact mucosa, first-order healing
double aU = ULC0 / (1.0 - ULC0);
dxdt_ULC = K_ULC * (aU * pow(INF, NULC) * (1.0 - ULC) - ULC);

// symptoms
double dS = pow((1.0 - WSU) * INF + WSU * ULC / ULC0, PSYM) * (1.0 - GGCS * GC) * (1.0 - PBO);
dxdt_SYM = K_SYM * (dS - SYM);

// biomarkers / systemic
dxdt_CRP = K_CRP * (CRPN + (CRP0 - CRPN) * pow(IL6s, 1.3) - CRP);
dxdt_FC  = K_FC  * (FCN + (FC0 - FCN) * NEUT * ULC / ULC0 - FC);
dxdt_ALB = K_ALB * (ALB_N - DALB * INF - ALB);
dxdt_HGB = K_HGB * (HGB_N - DHGB * IL6s - HGB);

$TABLE
double C_IFX = IFX1 / V1_IFX;
double C_ADA = ADAC / V_ADA;
double C_UST = USTC / V_UST;
double C_VDZ = VDZ1 / V1_VDZ;
double C_UPA = UPA / V_UPA * 1000.0;
double C_PRED = PRED / V_PRED;
double VDZ_RO = C_VDZ / (C_VDZ + KD_VDZ);
double TNF_FREE = TNF * (1.0 - IMAX_TNF * (1.0 - (1.0 - C_IFX / (C_IFX + KI_IFX)) *
                                               (1.0 - C_ADA / (C_ADA + KI_ADA))));
double CDAI  = CDAIF + (CDAI0 - CDAIF) * SYM;
double SESCD = 40.0 * ULC;
double HBI   = CDAI / 30.0;      // approximate HBI ~ CDAI/30 (Best 2003 regression)

$CAPTURE C_IFX C_ADA C_UST C_VDZ C_UPA C_PRED VDZ_RO TNF_FREE CDAI SESCD HBI
'

mod_cd <- mcode_cache("cd_qsp_v2", cd_code, quiet = TRUE)

## =============================================================================
## Dosing regimens (events). Weight 70 kg unless given.
## =============================================================================
.sq <- function(from, to, by) if (to >= from) seq(from, to, by) else numeric(0)
.evdf <- function(time, amt, cmt, rate = 0) {
  if (!length(time)) return(NULL)
  data.frame(time = time, amt = amt, cmt = cmt, evid = 1, rate = rate)
}
## Daily oral drugs are given as 1-day zero-order inputs (daily-average PK).
cd_reg <- list(
  none = function(days = 364, ...) .evdf(0, 0, "IFX1"),
  ifx  = function(days = 364, mgkg = 5, wt = 70, start = 0, maint = TRUE) {
    t <- c(0, 14, 42); if (maint) t <- c(t, .sq(98, days, 56))
    .evdf(start + t[start + t <= days + start], mgkg * wt, "IFX1", rate = mgkg * wt * 12)
  },
  ifx_single = function(days = 364, mgkg = 5, wt = 70, ...)
    .evdf(0, mgkg * wt, "IFX1", rate = mgkg * wt * 12),
  ada  = function(days = 364, q = 14, start = 0, ...) {
    t <- c(0, 14, .sq(28, days, q)); a <- c(160, 80, rep(40, length(.sq(28, days, q))))
    .evdf(start + t, a, "ADAD")
  },
  ust  = function(days = 364, q = 56, wt = 70, ...) {
    iv <- if (wt <= 55) 260 else if (wt <= 85) 390 else 520
    rbind(.evdf(0, iv, "USTC", rate = iv * 24), .evdf(.sq(56, days, q), 90, "USTD"))
  },
  vdz  = function(days = 364, q = 56, ...) {
    t <- c(0, 14, 42, .sq(98, days, q)); .evdf(t[t <= days], 300, "VDZ1", rate = 300 * 48)
  },
  upa  = function(days = 364, ind = 45, maint = 30, ind_days = 84, ...) {
    t <- 0:(days - 1); a <- ifelse(t < ind_days, ind, maint)
    .evdf(t, a, "UPA", rate = a)
  },
  aza  = function(days = 364, mgkg = 2.5, wt = 70, ...) {
    t <- 0:(days - 1); .evdf(t, mgkg * wt, "AZAG", rate = mgkg * wt)
  },
  pred = function(days = 364, start_mg = 40, ...) {
    ## 40 mg/d x 4 wk, then -5 mg/wk to zero (11 wk course)
    sched <- c(rep(start_mg, 28), rep(seq(start_mg - 5, 5, -5), each = 7))
    sched <- sched[seq_len(min(length(sched), days))]
    t <- seq_along(sched) - 1; .evdf(t, sched, "PRED", rate = sched)
  }
)
cd_combine <- function(...) {
  d <- do.call(rbind, list(...)); d <- d[d$amt > 0 | d$time == 0, ]
  d[order(d$time, d$cmt), ]
}

## Named scenarios (>= 5 required; 10 provided)
cd_scenarios <- function(days = 364) list(
  "No treatment"              = cd_reg$none(days),
  "Prednisolone taper"        = cd_reg$pred(days),
  "Azathioprine 2.5 mg/kg"    = cd_reg$aza(days),
  "Infliximab 5 mg/kg q8w"    = cd_reg$ifx(days),
  "Infliximab + azathioprine" = cd_combine(cd_reg$ifx(days), cd_reg$aza(days)),
  "Adalimumab 160/80/40 q2w"  = cd_reg$ada(days),
  "Ustekinumab IV -> 90 mg q8w" = cd_reg$ust(days),
  "Vedolizumab 300 mg q8w"    = cd_reg$vdz(days),
  "Upadacitinib 45 -> 30 mg"  = cd_reg$upa(days),
  "Upadacitinib 45 -> 15 mg"  = cd_reg$upa(days, maint = 15)
)

## Single typical-patient run
cd_run <- function(events, par = list(), end = 364, delta = 1) {
  m <- if (length(par)) do.call(param, c(list(mod_cd), par)) else mod_cd
  ev <- events; ev$ID <- 1
  as.data.frame(mrgsim_d(m, ev, end = end, delta = delta, obsonly = TRUE,
                         rtol = 1e-8, atol = 1e-10, maxsteps = 50000))
}

## =============================================================================
## Virtual population
## =============================================================================
## type = "naive"  : biologic-naive (SONIC, CLASSIC-I, UNITI-2, SEAVUE, Targan)
##        "tnf_ir" : anti-TNF failure (UNITI-1, U-EXCEED)
##        "mixed"  : ~50 % prior biologic failure (GEMINI 2, U-EXCEL)
cd_vpop <- function(n, type = "naive", seed = 1) {
  set.seed(seed)
  lg <- function(m, s) plogis(qlogis(m) + rnorm(n, 0, s))
  tnf_ir <- switch(type, naive = rep(FALSE, n), tnf_ir = rep(TRUE, n),
                   mixed = runif(n) < 0.5)
  WT <- ifelse(tnf_ir, lg(WT_IR, 0.9), lg(WT_NAIVE, 0.9))
  data.frame(
    ID    = seq_len(n),
    TNFIR = as.integer(tnf_ir),
    WT    = WT,
    W23   = lg(0.8, 0.9),
    FHOME = lg(0.55, 0.8),
    CDAIF = exp(rnorm(n, log(CDAIF_MED * ifelse(tnf_ir, TNFIR_F, 1)), 0.35)),
    CDAI0 = pmin(pmax(rnorm(n, ifelse(tnf_ir, 320, 300), 60), 200), 480),
    ULC0  = lg(0.30, 0.6),
    CRP0  = exp(rnorm(n, log(12), 0.9)),
    FC0   = exp(rnorm(n, log(900), 0.6)),
    ALB_N = rnorm(n, 4.3, 0.25),
    DALB  = exp(rnorm(n, log(0.6), 0.4)),
    HGB_N = rnorm(n, 14, 1),
    DHGB  = exp(rnorm(n, log(1.8), 0.4)),
    CL_IFX = 0.367 * exp(rnorm(n, 0, 0.3)),
    CL_ADA = 0.24  * exp(rnorm(n, 0, 0.3)),
    CL_UST = 0.19  * exp(rnorm(n, 0, 0.3)),
    CL_VDZ = 0.155 * exp(rnorm(n, 0, 0.35)),
    CL_UPA = 1080  * exp(rnorm(n, 0, 0.3)),
    IMM   = exp(rnorm(n, log(0.25), 1.6)),
    TPMT  = exp(rnorm(n, 0, 0.35)),
    K_ULC = K_ULC_MED * exp(rnorm(n, 0, 0.8)),     # deep/fibrotic ulcers heal slower
    PBO   = rbeta(n, PBO_A, PBO_B)
  )
}

## Placebo (expectation) effect on symptoms in trial participants, Beta(a, b)
PBO_A <- 0.9; PBO_B <- 2.1
CDAIF_MED <- 85
WT_NAIVE  <- 0.40   # median TNF share of injury, biologic-naive
WT_IR     <- 0.15   # median TNF share after anti-TNF failure
K_ULC_MED <- 0.03   # median ulcer healing rate (1/d)
SES_SD    <- 2.0    # SES-CD reading variability (central reader), points
TNFIR_F   <- 1.4    # higher structural/functional floor after anti-TNF failure
DROP_H    <- 0.10 / 182   # efficacy-unrelated discontinuation hazard (1/d)  # functional (non-inflammatory) CDAI floor, median
## Global parameter overrides applied in population simulations
if (!exists("CD_PAR")) CD_PAR <- list()

## CDAI measurement: weekly diary-based score, test-retest SD ~ 40 points
CDAI_SD <- 40

## Simulate one arm for a population; returns long data at `times`
cd_sim_pop <- function(pop, events, times, par = CD_PAR) {
  m <- if (length(par)) do.call(param, c(list(mod_cd), par)) else mod_cd
  ev <- events[rep(seq_len(nrow(events)), nrow(pop)), ]
  ev$ID <- rep(pop$ID, each = nrow(events))
  ev <- ev[order(ev$ID, ev$time), ]
  out <- mrgsim(m, data = ev, idata = pop, tgrid = times, obsonly = TRUE,
                  rtol = 1e-6, atol = 1e-8, maxsteps = 50000,
                  carry_out = character(0))
  as.data.frame(out)
}

## Enrolment: screening CDAI 220-450 (measured), returns kept IDs and baseline
cd_enrol <- function(pop, seed = 11, lo = 220, hi = 450) {
  set.seed(seed)
  scr <- pop$CDAI0 + rnorm(nrow(pop), 0, CDAI_SD)
  base <- pop$CDAI0 + rnorm(nrow(pop), 0, CDAI_SD)
  keep <- scr >= lo & scr <= hi
  list(pop = pop[keep, ], base = setNames(base[keep], pop$ID[keep]))
}

## Endpoint summary at one visit
cd_endpoints <- function(sim, day, base, seed = 99, ses_mh = 2) {
  s <- sim[sim$time == day, ]
  s0 <- sim[sim$time == 0, ]
  ses0 <- s0$SESCD[match(s$ID, s0$ID)]
  set.seed(seed + day)
  obs <- s$CDAI + rnorm(nrow(s), 0, CDAI_SD)
  b <- base[as.character(s$ID)]
  ## non-responder imputation for discontinuations unrelated to efficacy
  ## (adverse events, withdrawal of consent): ~10 % by week 26
  drop <- runif(nrow(s)) > exp(-DROP_H * day)
  obs[drop] <- b[drop]
  ses  <- pmax(s$SESCD + rnorm(nrow(s), 0, SES_SD), 0)
  ses0 <- pmax(ses0 + rnorm(nrow(s), 0, SES_SD), 0)
  c(remission = mean(obs < 150), cr100 = mean(b - obs >= 100 | obs < 150),
    cr70 = mean(b - obs >= 70), mh = mean(ses <= ses_mh),
    endo_resp = mean(ses <= 0.5 * ses0))
}

## Randomised-withdrawal maintenance trial (ACCENT I, CHARM, IM-UNITI,
## GEMINI 2, U-ENDURE): open induction, responders re-randomised.
cd_withdrawal <- function(pop, base, induction, maint_drug, maint_pbo,
                          resp_day, end_day, resp = "cr70", seed = 5) {
  times <- sort(unique(c(0, resp_day, end_day)))
  a <- cd_sim_pop(pop, maint_drug, times)
  set.seed(seed)
  s <- a[a$time == resp_day, ]
  obs <- s$CDAI + rnorm(nrow(s), 0, CDAI_SD)
  b <- base[as.character(s$ID)]
  r <- switch(resp, cr70 = b - obs >= 70, cr100 = b - obs >= 100 | obs < 150)
  ids <- s$ID[r]
  pb <- cd_sim_pop(pop[pop$ID %in% ids, ], maint_pbo, times)
  dr <- a[a$ID %in% ids, ]
  c(responders = mean(r),
    drug = unname(cd_endpoints(dr, end_day, base, seed + 1)["remission"]),
    placebo = unname(cd_endpoints(pb, end_day, base, seed + 2)["remission"]))
}

## =============================================================================
## Demo (skipped when CD_SOURCE_ONLY is TRUE)
## =============================================================================
if (!exists("CD_SOURCE_ONLY") || !isTRUE(CD_SOURCE_ONLY)) {
  sc <- cd_scenarios(364)
  res <- lapply(names(sc), function(nm) transform(cd_run(sc[[nm]]), Scenario = nm))
  res <- do.call(rbind, res)
  wk <- function(d) d[d$time %in% c(0, 42, 84, 182, 364), ]
  tab <- wk(res)[, c("Scenario", "time", "CDAI", "SESCD", "CRP", "FC", "ALB",
                     "HGB", "C_IFX", "C_ADA", "C_UST", "C_VDZ", "C_UPA", "TGN")]
  cat("\n== Typical patient (CDAI0 300, SES-CD 12) ==\n")
  print(format(tab, digits = 3), row.names = FALSE)
}
