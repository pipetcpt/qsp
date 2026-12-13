# =============================================================================
# Bladder cancer (urothelial carcinoma) QSP model -- v2.0 (validated rebuild)
# =============================================================================
# Rebuilt 2026-12-13 during scheduled validation (see blca_validation_report.md).
# v1 never compiled (14 compartments in $CAPTURE); patched, its untreated SLD
# reached 1.7e46 mm in a year, GC and BCG went NaN in days, and every PK
# parameter was off by a unit (mAb clearance per hour instead of per day).
#
# Time unit: DAY.  Amounts: mg (drugs), relative units (biology).
#
# Structure (31 ODE states)
#   PK (13)    CIS (unbound cisplatin), GEM, TP (intracellular dFdCTP), DOC,
#              PEM_C/PEM_P, ATZ_C/ATZ_P, ERD_G/ERD_C, EV_C/EV_P (ADC), MMAE
#   Tumour (5) TS sensitive, TR regimen-resistant, TD1-TD3 damaged transit
#              (Simeoni-type delay); SLD = SLD0 * (TS+TR+TD1+TD2+TD3)
#   Immune (5) TEFF effector CD8, TEX exhausted CD8, TREG, IFNG, PDL1
#   Other (3)  PI serum phosphate (mg/dL), NMP22 (U/mL), CHAZ cumulative
#              hazard of death (TGI-OS joint model)
#   NMIBC (5)  BCG_L bladder lumen, BCG_W urothelium-attached BCG, SENS
#              BCG sensitisation (memory), LIMM local Th1 inflammation,
#              NMB non-muscle-invasive tumour burden (1 = visible at cystoscopy)
#
# Design rules
#  1. Exact fixed point: with KG = 0, KGN = 0 and no drug, every state stays at
#     its initial value (checked by S1).  Initial immune states are computed
#     in $MAIN from the patient's PD-L1 level P0.
#  2. Untreated tumour grows at the net rate KG; the immune kill KIMM that is
#     already present at baseline is folded into the gross growth rate, so a
#     rise in effector CD8 above baseline (checkpoint blockade, immunogenic
#     cell death) produces net kill.
#  3. Every drug acts at its target: cisplatin (unbound) and dFdCTP kill
#     dividing cells; docetaxel likewise (2L comparator); EV through ADC
#     concentration x Nectin-4 expression (EVS); erdafitinib through free-drug
#     FGFR occupancy (only in FGFR3-altered tumours, FFG > 0) and on renal
#     FGFR1/FGF23 -> serum phosphate; pembrolizumab blocks PD-1 (PD-L1 and
#     PD-L2 signal); atezolizumab blocks PD-L1 only (PD-L2 signal remains).
#  4. Survival hazard = H0 * exp(BETA_OS * SLD0) * (SLD/SLD0)^GAM_OS: baseline
#     size is prognostic (Kerioui 2022: +10 mm -> +5-12 % hazard) and tumour
#     change on treatment scales the hazard (GAM_OS fitted to GC OS).
#     PFS is read from RECIST-like scans.
#  5. Population outcomes (ORR, PFS, OS) come from a virtual population with
#     inter-individual variability (blca_vpop) -- no per-arm "ORR" constants.
#
# Parameter provenance: [S] sourced (reference in blca_references.md),
# [F#] fitted to one published number (check C# in blca_calibration.csv),
# [A] assumption.  Run blca_validation.R for the 60+ checks.
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
})

blca_code <- '
$PROB Bladder cancer (urothelial carcinoma) QSP model v2.0 -- time in days

$PARAM
// ---- patient-level (carried by the virtual population) ----
BSA   = 1.9     // m2
WT    = 75      // kg
SLD0  = 70      // mm baseline sum of longest diameters (metastatic setting)
KG    = 0.00328  // 1/d net untreated tumour growth [F2]
CHEMS = 1       // individual chemosensitivity multiplier (IIV)
EVS   = 1       // individual Nectin-4 / EV sensitivity multiplier (IIV)
FR0   = 0.05    // regimen-resistant fraction (IIV) [A: not identifiable; fit ran to bound]
KIMM  = 0.00191  // 1/d baseline immune kill (balanced in KG) [F5]
P0    = 1       // tumour PD-L1 level relative to population median (IIV)
FFG   = 0       // FGFR3 dependence of proliferation (0 = FGFR3 wild-type)
NMB0  = 0.05    // residual NMIBC burden after TURBT (1 = visible)
KGN   = 0.00898  // 1/d NMIBC regrowth [F10]
BCGS  = 1       // individual BCG responsiveness (IIV)

// ---- cisplatin, unbound platinum [S Urien 2004: CL 35.5 L/h, V1 23.4 L] ----
CL_CIS = 852    // L/d
V_CIS  = 23.4   // L
// ---- gemcitabine [S label/Abbruzzese: CL ~92 L/h/m2, V ~50 L/m2] ----
CL_GEM = 4200   // L/d (BSA 1.9)
V_GEM  = 95     // L
KF_TP  = 400    // uM/d max dFdCTP formation [A]
KM_TP  = 5      // mg/L plasma gemcitabine for half-max formation (saturation) [A]
K_TP   = 1.39   // 1/d dFdCTP elimination (t1/2 ~12 h) [A/S review]
// ---- docetaxel (2L comparator) [S Bruno 1996: CL ~22.6 L/h/m2] ----
CL_DOC = 1030   // L/d
V_DOC  = 150    // L (1-cmt; kill is AUC-driven so distribution is immaterial)
// ---- pembrolizumab [S Ahamadi 2017] ----
CL_PEM = 0.22   // L/d
V1_PEM = 3.48   // L
Q_PEM  = 0.795  // L/d
V2_PEM = 4.06   // L
EC50_PD1 = 1.0  // ug/mL effective intratumoral PD-1 blockade (flat 2-10 mg/kg) [A]
// ---- atezolizumab [S Stroh 2017: CL 0.200 L/d, Vss 6.91 L, t1/2 27 d] ----
CL_ATZ = 0.200
V1_ATZ = 3.28
Q_ATZ  = 0.546
V2_ATZ = 3.63
EC50_PL1 = 2.0  // ug/mL [A] (no exposure-response in IMvigor210 -> saturating)
// ---- erdafitinib [S label: CL/F 0.362 L/h, t1/2 ~59 h, 99.8 % bound] ----
KA_ERD = 24     // 1/d (Tmax ~2.5 h)
CL_ERD = 8.69   // L/d
V_ERD  = 29     // L
FU_ERD = 0.002  // unbound fraction
MW_ERD = 446.5  // g/mol
IC50_FGFR = 3.0 // nM free, FGFR3 [S Perera 2017]
// ---- serum phosphate (renal FGFR1/FGF23) [S Dosne 2022] ----
PI0    = 3.5    // mg/dL
K_PI   = 0.45   // 1/d phosphate turnover [A, checked: >95 % of max by day 14]
EC50_PI = 7.4   // mg/L total erdafitinib: doubling C -> 1.8x change (Dosne 2022)
EMAX_PI = 5.4   // fold max increase in (Pi - 0) [F9]
// ---- enfortumab vedotin [S US label: CL 0.11 L/h, Vss 12.8 L, t1/2 3.4 d] ----
CL_EV  = 2.64   // L/d
V1_EV  = 3.1    // L (Cmax ~28 ug/mL after 1.25 mg/kg)
Q_EV   = 8.0    // L/d
V2_EV  = 9.7    // L
FR_MMAE = 0.0154 // free MMAE mass released per mg ADC cleared [F, P-check]
CL_MMAE = 50.6  // L/d (2.11 L/h, label)
V_MMAE = 40     // L [A]
EC50_EV = 5.0   // ug/mL ADC [A]

// ---- tumour pharmacodynamics ----
KTR    = 0.143  // 1/d per damaged transit stage (mean 21 d to clearance) [A, Simeoni]
TBMAX  = 1000   // logistic ceiling (x baseline) -- numerical only
S_CIS  = 1.12   // kill per unit unbound cisplatin (L/mg/d) x CHEMS [F4]
EMAX_TP = 0.180 // 1/d max dFdCTP kill [F4 shared scale]
EC50_TP = 50    // uM dFdCTP [A]
S_DOC  = 0.396   // L/mg/d docetaxel [F3]
EMAX_EV = 0.0204 // 1/d max EV kill [F6]
KE_ERD = 0.00721  // 1/d FGFR3-addiction apoptosis at full inhibition [F7]
CROSS  = 0.05   // residual drug kill of the regimen-resistant clone [A]

// ---- immune module (relative units) ----
K_E    = 0.10   // 1/d effector supply
KD_E   = 0.10   // 1/d effector loss
K_EX   = 0.10   // 1/d exhaustion at PD-L1 = population median (P0 = 1)
KD_X   = 0.02   // 1/d exhausted-cell loss (long-lived)
K_REV  = 0.20   // 1/d reinvigoration of TEX at full checkpoint blockade [A]
F_PDL2 = 0.25   // PD-L2 share of PD-1 signal (not blocked by anti-PD-L1) [A]
K_ANT  = 0.5    // antigen half-saturation (x baseline tumour) for priming [A]
A_ICD  = 2.0    // priming gain per unit per-capita drug kill (1/d) [A]
LTOX   = 1.5    // chemo lymphotoxicity on effectors per unit raw chemo kill [A]
S_TREG = 0.5    // Treg suppression of kill [A]
K_TREG = 0.05   // 1/d
K_IFN  = 0.5    // 1/d
K_PL1  = 0.2    // 1/d
S_PL1  = 0.6    // IFN-gamma induction of PD-L1 [A]

// ---- survival (TGI-OS) ----
H0     = 0.00116 // 1/d hazard at SLD0 = 0 and no tumour change [F1]
BETA_OS = 0.0095 // per mm of baseline SLD (prognostic) [S Kerioui 2022: +10 mm -> ~+10 %]
GAM_OS = 2.0    // exponent on relative tumour size SLD/SLD0 [F12: GC OS saturates ~12 mo, set at 2]

// ---- NMIBC / BCG module ----
K_VOID = 12     // 1/d (2-h dwell, then voiding) [A]
K_ATT  = 0.6    // 1/d fibronectin-mediated attachment (~5 % of dose) [A, Ratliff 1987]
K_CLW  = 0.14   // 1/d clearance of attached BCG (t1/2 ~5 d) [A]
K_SENS = 2.0    // sensitisation gain [A]
K_DS   = 0.0039 // 1/d memory decay (t1/2 ~6 months) [A]
K_L    = 20     // local inflammation gain [A]
A_SENS = 4      // amplification by sensitisation (urinary IL-2 rises over induction) [A]
K_DL   = 0.5    // 1/d
K_BCG  = 0.135  // 1/d max BCG-driven kill [F11]
EC50_L = 1.0    // [A]
NMAX   = 50     // numerical ceiling
NMP_B  = 4.0    // U/mL NMP22 without visible tumour [A, Grossman 2006 cutoff 10]
NMP_A  = 11     // U/mL per unit NMB [A]
K_NMP  = 1.0    // 1/d

$CMT
CIS GEM TP DOC PEM_C PEM_P ATZ_C ATZ_P ERD_G ERD_C EV_C EV_P MMAE
TS TR TD1 TD2 TD3
TEFF TEX TREG IFNG PDL1
PI NMP22 CHAZ
BCG_L BCG_W SENS LIMM NMB

$MAIN
// baseline immune fixed point for this patient
double SIG0  = P0 + F_PDL2;
double TEFF0 = K_E / (KD_E + K_EX * SIG0);
double TEX0  = K_EX * SIG0 * TEFF0 / KD_X;
// baseline immune kill feeds the damaged-cell transit at steady state
double TDSS = KIMM / KTR;
double TB0  = 1.0 + 3.0 * TDSS;          // total (viable + damaged) at baseline
TS_0   = 1.0 - FR0;
TR_0   = FR0;
TD1_0  = TDSS;
TD2_0  = TDSS;
TD3_0  = TDSS;
TEFF_0 = TEFF0;
TEX_0  = TEX0;
TREG_0 = 1.0;
IFNG_0 = 1.0;
PDL1_0 = P0;
PI_0   = PI0;
NMB_0  = NMB0;
NMP22_0 = NMP_B + NMP_A * NMB0;

$ODE
// ---------------- PK ----------------
double Ccis = CIS / V_CIS;                 // mg/L unbound
double Cgem = GEM / V_GEM;                 // mg/L
double Cdoc = DOC / V_DOC;                 // mg/L
double Cpem = PEM_C / V1_PEM;              // ug/mL
double Catz = ATZ_C / V1_ATZ;              // ug/mL
double Cerd = ERD_C / V_ERD;               // mg/L total
double Cev  = EV_C / V1_EV;                // ug/mL ADC
dxdt_CIS  = -CL_CIS / V_CIS * CIS;
dxdt_GEM  = -CL_GEM / V_GEM * GEM;
dxdt_TP   = KF_TP * Cgem / (KM_TP + Cgem) - K_TP * TP;
dxdt_DOC  = -CL_DOC / V_DOC * DOC;
dxdt_PEM_C = -(CL_PEM + Q_PEM) / V1_PEM * PEM_C + Q_PEM / V2_PEM * PEM_P;
dxdt_PEM_P =  Q_PEM / V1_PEM * PEM_C - Q_PEM / V2_PEM * PEM_P;
dxdt_ATZ_C = -(CL_ATZ + Q_ATZ) / V1_ATZ * ATZ_C + Q_ATZ / V2_ATZ * ATZ_P;
dxdt_ATZ_P =  Q_ATZ / V1_ATZ * ATZ_C - Q_ATZ / V2_ATZ * ATZ_P;
dxdt_ERD_G = -KA_ERD * ERD_G;
dxdt_ERD_C =  KA_ERD * ERD_G - CL_ERD / V_ERD * ERD_C;
dxdt_EV_C  = -(CL_EV + Q_EV) / V1_EV * EV_C + Q_EV / V2_EV * EV_P;
dxdt_EV_P  =  Q_EV / V1_EV * EV_C - Q_EV / V2_EV * EV_P;
dxdt_MMAE  =  FR_MMAE * CL_EV * Cev - CL_MMAE / V_MMAE * MMAE;   // mg

// ---------------- target engagement ----------------
double RO_PD1 = Cpem / (EC50_PD1 + Cpem);
double RO_PL1 = Catz / (EC50_PL1 + Catz);
double Cerd_nM = Cerd * FU_ERD / MW_ERD * 1.0e6;
double I_FGFR = Cerd_nM / (IC50_FGFR + Cerd_nM);
double SIG = (PDL1 * (1.0 - RO_PL1) + F_PDL2) * (1.0 - RO_PD1);
double RO_EFF = 1.0 - SIG / (PDL1 + F_PDL2);   // fraction of PD-1 signal removed

// ---------------- drug kill (per capita, 1/d) ----------------
double K_CHEMO_RAW = S_CIS * Ccis + EMAX_TP * TP / (EC50_TP + TP) + S_DOC * Cdoc;
double K_CHEMO = CHEMS * K_CHEMO_RAW;
double K_EVK   = EVS * EMAX_EV * Cev / (EC50_EV + Cev);
double K_ERDK  = FFG * KE_ERD * I_FGFR;
double K_DRUG  = K_CHEMO + K_EVK + K_ERDK;

// ---------------- tumour ----------------
double TB = TS + TR + TD1 + TD2 + TD3;
double TV = TS + TR;                               // viable
double SUPP = (1.0 + S_TREG) / (1.0 + S_TREG * TREG);
double K_IM = KIMM * (TEFF / TEFF0) * SUPP;        // immune kill, = KIMM at baseline
double KGROSS = KIMM + KG * (1.0 - TB / TBMAX);
double PROLIF = 1.0 - FFG * I_FGFR;                // FGFR-dependent share of proliferation
// kill saturates below ~1e-10 of baseline (a few cells): keeps the solver
// out of the 1e-300 range in complete responders; baseline effect < 1e-9
double FS = TS / (TS + 1e-10);
double FR = TR / (TR + 1e-10);
double KILL_S = (K_DRUG + K_IM) * FS * TS;
double KILL_R = (CROSS * K_DRUG + K_IM) * FR * TR;
dxdt_TS  = KGROSS * PROLIF * TS - KILL_S;
dxdt_TR  = KGROSS * PROLIF * TR - KILL_R;
dxdt_TD1 = KILL_S + KILL_R - KTR * TD1;
dxdt_TD2 = KTR * (TD1 - TD2);
dxdt_TD3 = KTR * (TD2 - TD3);

// ---------------- immune ----------------
double ANT   = (TV / (TV + K_ANT)) * (1.0 + K_ANT);   // = 1 at baseline viable tumour 1
double KILLF = (K_DRUG * TS + CROSS * K_DRUG * TR) / (TV + 1e-12);
double PRIME = ANT * (1.0 + A_ICD * KILLF);
dxdt_TEFF = K_E * PRIME - KD_E * TEFF - K_EX * SIG * TEFF + K_REV * RO_EFF * TEX
            - LTOX * K_CHEMO_RAW * TEFF;
dxdt_TEX  = K_EX * SIG * TEFF - KD_X * TEX - K_REV * RO_EFF * TEX;
dxdt_TREG = K_TREG * ((TV / (TV + 1.0)) * 2.0 - TREG);
dxdt_IFNG = K_IFN * (TEFF / TEFF0 - IFNG);
dxdt_PDL1 = K_PL1 * (P0 * (1.0 + S_PL1 * (IFNG - 1.0)) - PDL1);

// ---------------- phosphate, survival ----------------
double CerdP = Cerd;
dxdt_PI   = K_PI * (PI0 * (1.0 + EMAX_PI * CerdP / (EC50_PI + CerdP)) - PI);
double TBREL = TB / (1.0 + 3.0 * KIMM / KTR);        // SLD / SLD0
double TBh   = (TBREL < 20.0) ? TBREL : 20.0;
dxdt_CHAZ = H0 * exp(BETA_OS * SLD0) * pow(TBh, GAM_OS);

// ---------------- NMIBC / BCG ----------------
dxdt_BCG_L = -(K_VOID + K_ATT) * BCG_L;
dxdt_BCG_W =  K_ATT * BCG_L - K_CLW * BCG_W;
dxdt_SENS  =  K_SENS * BCG_W * (1.0 - SENS) - K_DS * SENS;
dxdt_LIMM  =  K_L * BCG_W * (1.0 + A_SENS * SENS) - K_DL * LIMM;
dxdt_NMB   =  KGN * NMB * (1.0 - NMB / NMAX) - BCGS * K_BCG * LIMM / (EC50_L + LIMM) * NMB * NMB / (NMB + 1e-12);
dxdt_NMP22 =  K_NMP * (NMP_B + NMP_A * NMB - NMP22);

$TABLE
double TBt   = (TS + TR + TD1 + TD2 + TD3) / (1.0 + 3.0 * KIMM / KTR);
double SLD   = SLD0 * TBt;
double SLDchg = 100.0 * (TBt - 1.0);
double C_PEM = PEM_C / V1_PEM;
double C_ATZ = ATZ_C / V1_ATZ;
double C_ERD = ERD_C / V_ERD * 1000.0;           // ng/mL total
double C_EV  = EV_C / V1_EV;                     // ug/mL
double C_MMAE = MMAE / V_MMAE * 1000.0;          // ng/mL
double C_CIS = CIS / V_CIS;                      // mg/L
double C_GEM = GEM / V_GEM;                      // mg/L
double RO1 = C_PEM / (EC50_PD1 + C_PEM);
double ROL = C_ATZ / (EC50_PL1 + C_ATZ);
double CnM = ERD_C / V_ERD * FU_ERD / MW_ERD * 1.0e6;
double FGFR_INH = CnM / (IC50_FGFR + CnM);
double TEFF_rel = TEFF / (K_E / (KD_E + K_EX * (P0 + F_PDL2)));
double SURV = exp(-CHAZ);

$CAPTURE SLD SLDchg C_PEM C_ATZ C_ERD C_EV C_MMAE C_CIS C_GEM RO1 ROL FGFR_INH TEFF_rel SURV
'

# -----------------------------------------------------------------------------
# Compile (cached in tempdir)
# -----------------------------------------------------------------------------
blca_mod <- function() {
  if (!exists(".blca_mod_cache", envir = globalenv()))
    assign(".blca_mod_cache",
           mcode("blca_qsp_v2", blca_code, quiet = TRUE, soloc = tempdir()),
           envir = globalenv())
  get(".blca_mod_cache", envir = globalenv())
}

# -----------------------------------------------------------------------------
# Regimens (data.frame of dosing records, time in days)
# -----------------------------------------------------------------------------
.blca_dose <- function(cmt, amt, time, dur = 0) {
  data.frame(time = time, cmt = cmt, amt = amt,
             rate = if (dur > 0) amt / dur else 0, evid = 1)
}

#' Dosing records for one patient.
#' arm: "none","GC","GC_q3w","DOC","PEM","ATZ","ERD","EV","EVP","GCP","BCG_ind","BCG_maint"
blca_regimen <- function(arm, horizon = 1826, BSA = 1.9, WT = 75,
                         erd_dose = 8, pem_max = 35, gc_cycles = 6) {
  d <- NULL
  add <- function(x) d <<- rbind(d, x)
  h <- 1 / 24
  if (arm %in% c("GC", "GCP")) {           # von der Maase: gem d1,8,15 + cis d2 q28d
    st <- seq(0, by = 28, length.out = gc_cycles)
    add(.blca_dose("GEM", 1000 * BSA, c(st, st + 7, st + 14), 0.5 * h))
    add(.blca_dose("CIS", 70 * BSA, st + 1, 1 * h))
  }
  if (arm == "GC_q3w") {                    # EV-302 control: gem d1,8 + cis d1 q21d
    st <- seq(0, by = 21, length.out = gc_cycles)
    add(.blca_dose("GEM", 1000 * BSA, c(st, st + 7), 0.5 * h))
    add(.blca_dose("CIS", 70 * BSA, st, 1 * h))
  }
  if (arm == "GCP") {                       # KEYNOTE-361-like: GC + pembrolizumab q3w
    add(.blca_dose("PEM_C", 200, seq(0, by = 21, length.out = pem_max), 0.5 * h))
  }
  if (arm == "DOC")
    add(.blca_dose("DOC", 75 * BSA, seq(0, horizon, by = 21), 1 * h))
  if (arm == "PEM")
    add(.blca_dose("PEM_C", 200, seq(0, by = 21, length.out = pem_max), 0.5 * h))
  if (arm == "ATZ")
    add(.blca_dose("ATZ_C", 1200, seq(0, horizon, by = 21), 1 * h))
  if (arm == "ERD")
    add(.blca_dose("ERD_G", erd_dose, seq(0, horizon, by = 1)))
  if (arm == "EV") {                        # EV-301: 1.25 mg/kg d1,8,15 q28d
    st <- seq(0, horizon, by = 28)
    add(.blca_dose("EV_C", 1.25 * WT, sort(c(st, st + 7, st + 14)), 0.5 * h))
  }
  if (arm == "EVP") {                       # EV-302: EV d1,8 + pembro d1 q21d
    st <- seq(0, horizon, by = 21)
    add(.blca_dose("EV_C", 1.25 * WT, sort(c(st, st + 7)), 0.5 * h))
    add(.blca_dose("PEM_C", 200, st[seq_len(min(pem_max, length(st)))], 0.5 * h))
  }
  if (arm %in% c("BCG_ind", "BCG_maint")) { # SWOG 8507
    t <- (0:5) * 7
    if (arm == "BCG_maint")
      for (m in c(3, 6, 12, 18, 24, 30, 36)) t <- c(t, round(m * 30.4375) + c(0, 7, 14))
    add(.blca_dose("BCG_L", 1, t))
  }
  if (is.null(d)) d <- .blca_dose("CIS", 0, 0)
  d <- d[d$time <= horizon, ]
  d[order(d$time), ]
}

# -----------------------------------------------------------------------------
# Virtual population
# -----------------------------------------------------------------------------
#' setting: "1L" (chemo-naive mUC), "2L" (post-platinum), "FGFR" (FGFR3-altered,
#' post-IO), "NMIBC" (high-risk NMIBC after TURBT)
blca_pop <- list(           # population medians (typical values) and IIV SDs
  SLD0 = 70, KG = 0.00328, FR0 = 0.05, KIMM = 0.00191, NMB0 = 0.05, KGN = 0.00898,
  om_SLD0 = 0.5, om_KG = 0.7, om_CHEMS = 0.8, om_EVS = 0.6, om_FR0 = 1.5,
  om_KIMM = 1.2, om_P0 = 0.8, om_NMB0 = 1.5, om_KGN = 0.5, om_BCGS = 0.8,
  FFG = 0.8, om_FFG = 1.0)

blca_vpop <- function(n = 400, setting = "1L", seed = 1, fgfr = NULL,
                      pop = blca_pop) {
  set.seed(seed)
  z  <- function() pmin(pmax(rnorm(n), -2.5), 2.5)   # truncated at +-2.5 SD
  ln <- function(med, om) med * exp(om * z())
  lg <- function(med, om) plogis(qlogis(med) + om * z())
  vp <- data.frame(
    ID    = seq_len(n),
    SLD0  = pmin(pmax(ln(pop$SLD0, pop$om_SLD0), 15), 300),
    KG    = ln(pop$KG, pop$om_KG),
    CHEMS = ln(1, pop$om_CHEMS),
    EVS   = ln(1, pop$om_EVS),
    FR0   = lg(pop$FR0, pop$om_FR0),
    KIMM  = ln(pop$KIMM, pop$om_KIMM),
    P0    = ln(1, pop$om_P0),
    FFG   = 0,
    NMB0  = ln(pop$NMB0, pop$om_NMB0),
    KGN   = ln(pop$KGN, pop$om_KGN),
    BCGS  = ln(1, pop$om_BCGS)
  )
  isF <- if (!is.null(fgfr)) fgfr else (setting == "FGFR")
  if (isTRUE(isF)) vp$FFG <- lg(pop$FFG, pop$om_FFG)
  if (setting == "NMIBC") { vp$NMB0 <- pmin(vp$NMB0, 0.9); vp$KG <- 0 }
  else vp$KGN <- 0
  vp
}

# -----------------------------------------------------------------------------
# Simulation helpers
# -----------------------------------------------------------------------------
blca_sim <- function(vp, arm, horizon = 1826, delta = 1, stop_at = NULL,
                     extra_param = list(), ...) {
  mod <- blca_mod()
  if (length(extra_param)) mod <- param(mod, extra_param)
  ev <- do.call(rbind, lapply(seq_len(nrow(vp)), function(i) {
    d <- blca_regimen(arm, horizon = horizon, WT = 75, ...)
    if (!is.null(stop_at)) d <- d[d$time < stop_at[i] | d$cmt %in% "BCG_L", ]
    if (!nrow(d)) d <- .blca_dose("CIS", 0, 0)
    d$ID <- vp$ID[i]; d
  }))
  out <- mrgsim(mod, data = ev, idata = vp, end = horizon, delta = delta,
                obsonly = TRUE, recover = NULL, maxsteps = 200000)
  as.data.frame(out)
}

#' Per-patient endpoints from a simulation: best response, PFS, OS.
#' Scans q8w for 1 year then q12w.  Progression: SLD >= 1.2 x nadir and +5 mm.
#' Best overall response is read from scans up to week 52 (responses in the
#' trials occur early; later slow drifts of stable disease are not counted).
blca_endpoints <- function(sim, vp, horizon = 1826, seed = 99) {
  set.seed(seed)
  scans <- c(seq(56, 364, by = 56), seq(364 + 84, horizon, by = 84))
  E <- rexp(nrow(vp))
  res <- lapply(seq_len(nrow(vp)), function(i) {
    s <- sim[sim$ID == vp$ID[i], ]
    tdeath <- s$time[which(s$CHAZ >= E[i])[1]]
    if (is.na(tdeath)) tdeath <- Inf
    sc <- s[match(scans, s$time), ]
    sc <- sc[!is.na(sc$time) & sc$time < tdeath, ]
    base <- s$SLD[1]
    tprog <- Inf; best <- NA; nadir <- base
    for (k in seq_len(nrow(sc))) {
      v <- sc$SLD[k]
      if (v >= 1.2 * nadir && v - nadir >= 5) { tprog <- sc$time[k]; break }
      if (sc$time[k] <= 364) best <- min(best, 100 * (v / base - 1), na.rm = TRUE)
      nadir <- min(nadir, v)
    }
    data.frame(ID = vp$ID[i], best = best, resp = !is.na(best) & best <= -30,
               pfs = min(tprog, tdeath), prog = tprog, os = tdeath)
  })
  do.call(rbind, res)
}

#' Run a trial arm: pass 1 to find progression, pass 2 with treatment stopped at
#' progression (or at protocol end), so survival reflects the real exposure.
blca_trial <- function(arm, setting = "1L", n = 400, seed = 1, horizon = 1826,
                       vp = NULL, ...) {
  if (is.null(vp)) vp <- blca_vpop(n, setting, seed)
  s1 <- blca_sim(vp, arm, horizon, ...)
  e1 <- blca_endpoints(s1, vp, horizon)
  stopt <- ifelse(is.finite(e1$prog), e1$prog, horizon + 1)
  s2 <- blca_sim(vp, arm, horizon, stop_at = stopt, ...)
  e2 <- blca_endpoints(s2, vp, horizon)
  e2$best <- e1$best; e2$resp <- e1$resp; e2$prog <- e1$prog
  e2$pfs <- pmin(e1$prog, e2$os)
  list(vp = vp, sim = s2, ep = e2, arm = arm)
}

km_median <- function(t) {               # months; S(t) linear between event times
  t <- sort(t); n <- length(t)
  if (sum(is.finite(t)) < n / 2) return(Inf)
  S <- 1 - seq_len(n) / n
  k <- which(S <= 0.5)[1]
  t0 <- if (k == 1) 0 else t[k - 1]; S0 <- if (k == 1) 1 else S[k - 1]
  # interpolate from the previous distinct event time
  j <- max(which(t < t[k]), 0)
  t0 <- if (j == 0) 0 else t[j]; S0 <- if (j == 0) 1 else S[j]
  (t0 + (S0 - 0.5) / (S0 - S[k]) * (t[k] - t0)) / 30.4375
}

blca_summary <- function(tr) {
  data.frame(arm = tr$arm, ORR = mean(tr$ep$resp), mPFS = km_median(tr$ep$pfs),
             mOS = km_median(tr$ep$os))
}

#' Exponential-hazard HR approximation between two arms (ratio of event rates)
hr_approx <- function(a, b, horizon = 1826) {
  r <- function(t) sum(is.finite(t)) / sum(pmin(t, horizon))
  r(a) / r(b)
}

# -----------------------------------------------------------------------------
# NMIBC helper: SWOG 8507 design (induction; disease-free at 3 months are
# randomised to maintenance vs none; RFS from randomisation)
# -----------------------------------------------------------------------------
blca_nmibc <- function(arm, n = 400, seed = 5, horizon = 3653) {
  vp <- blca_vpop(n, "NMIBC", seed)
  s <- blca_sim(vp, arm, horizon = horizon, delta = 1)
  cysto <- c(seq(91, 730, by = 91), seq(730 + 182, horizon, by = 182))
  res <- lapply(split(s, s$ID), function(x) {
    cured <- min(x$NMB) < 1e-9
    v <- x$NMB[match(cysto, x$time)]
    rec <- if (cured) Inf else cysto[which(v >= 1)[1]]
    data.frame(ID = x$ID[1], rec = ifelse(is.na(rec), Inf, rec),
               df3 = !(x$NMB[x$time == 91] >= 1), cured = cured)
  })
  do.call(rbind, res)
}

# -----------------------------------------------------------------------------
# Script mode: a short console summary
# -----------------------------------------------------------------------------
if (sys.nframe() == 0) {
  t0 <- Sys.time()
  arms <- list(c("none", "2L"), c("DOC", "2L"), c("PEM", "2L"), c("ATZ", "2L"),
               c("EV", "2L"), c("ERD", "FGFR"), c("GC", "1L"), c("EVP", "1L"),
               c("GCP", "1L"))
  tab <- do.call(rbind, lapply(arms, function(a)
    cbind(setting = a[2], blca_summary(blca_trial(a[1], a[2], n = 300)))))
  print(tab, digits = 3, row.names = FALSE)
  nm <- lapply(c("none", "BCG_ind", "BCG_maint"), blca_nmibc, n = 300)
  cat("\nNMIBC: 1-yr recurrence (no BCG) =",
      round(mean(nm[[1]]$rec <= 365), 2), "\n")
  for (k in 2:3) {
    x <- nm[[k]][nm[[k]]$df3, ]
    cat(c("", "induction only", "maintenance")[k],
        ": median RFS from month 3 =",
        round(km_median(x$rec - 91), 1), "months\n")
  }
  cat("elapsed", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s\n")
}
