# =====================================================================
# Acromegaly (ACRO) — mrgsolve QSP model, version 2
#
#   v1 : Claude Code Routine, 2026 (did not parse or compile; see report)
#   v2 : rewritten during validation, 2026-12-09
#        (see acro_validation_report.md and ../validation.md)
#
#   Time unit : HOURS throughout. Doses in mg (cabergoline mg, octreotide,
#               lanreotide, pasireotide and pegvisomant mg). Plasma
#               concentrations: SSAs and pegvisomant ng/mL, cabergoline pg/mL.
#
#   Mechanism :
#     Somatotroph adenoma (TUMN cells, cm3 at reference cell size) secretes
#     GH in proportion to cell mass. SSTR2 and SSTR5 occupancy by
#     octreotide / lanreotide / pasireotide (competitive, free drug, receptor
#     Ki from Bruns 2002) and D2 activation by cabergoline inhibit secretion;
#     each tumour has its own maximal SSTR2, SSTR5 and D2 responses (S2, S5,
#     SD2), which is where SSA "resistance" lives. IGF-1 feeds back weakly
#     on the adenoma (exponent GFB, calibrated to the GH rise on pegvisomant).
#     GH acts through GHR (pegvisomant competes) -> hepatic JAK2-STAT5 signal
#     -> IGF-1 and IGFBP-3. Hepatic GH sensitivity scales with portal insulin
#     (Leung 2000): SSTR5/SSTR2 agonism lowers insulin secretion, so for the
#     same GH, IGF-1 is lower on pasireotide. GH also causes insulin
#     resistance (blocked by pegvisomant), which with beta-cell suppression
#     sets fasting glucose and HbA1c. IGF-1 excess drives LV mass and a
#     cumulative exposure index (arthropathy proxy).
#     Tumour: slow net growth, SSA-driven cell-size reduction (fast, plateau)
#     and slow cell loss; surgery replaces TUMN (event, evid 8); radiotherapy
#     converts a fraction of cells to a doomed pool that keeps secreting until
#     it dies (reproduces the slow GH decline after irradiation).
#
#   Compartments (24):
#     PK  OCT_DEP OCT_TR OCT_C | LAN_DEP LAN_C | PAS_DEP PAS_TR PAS_C |
#         PEG_SC PEG_C | CAB_GUT CAB_C
#     PD  TUMN TUMD CSZ GH SIG IGF1 IGFBP3 SI FPG HBA1C LVMI IGFEXP
#
#   Baseline: $MAIN computes the untreated steady state in closed form from
#   the patient inputs (GHB = untreated mean GH, TUM0 = adenoma volume), so
#   every individual starts at their own steady state. With KG = 0 all states
#   are stationary; with the default KG the adenoma grows ~5 %/y by design.
#
#   Calibration (see acro_validate(); printed when this file is run):
#     Octreotide LAR PK  Grass 1996 / label, Css ~1.2 ng/mL at 20 mg
#     Lanreotide AG PK   Troconiz 2009: CL 23.1 L/h, F 63 %
#     Pasireotide LAR    Dietrich 2012: two peaks, F ~1
#     Pegvisomant PK     label / Muto 2011: CL ~28 mL/h, V 7 L, F 57 %
#     GH t1/2            Lanzi 1995: 16-18 min
#     C2305 (Colao 2014) pasireotide 40 vs octreotide 20 mg, naive, 12 mo
#     PAOLA (Gadelha 2014) pasireotide 40/60 after SSA failure, 24 wk
#     PRIMARYS (Caron 2014) lanreotide 120 mg, tumour volume reduction
#     Trainer 2000 pegvisomant 10/15/20 mg, 12 wk; van der Lely 2001 GH rise
#     Sandret 2011 cabergoline meta-analysis (alone / add-on)
#     Starnoni 2016 surgical remission (micro / macro)
#     Jenkins 2006 conventional radiotherapy, GH over 2-20 y
#     Henry 2013 pasireotide insulin suppression in volunteers
#     Holdaway 2008 mortality vs final GH / IGF-1 (SMR read-out)
#
#   Usage:
#     Rscript acro_mrgsolve_model.R     # scenarios + calibration report
#     ACRO_NO_RUN <- TRUE; source("acro_mrgsolve_model.R")   # definitions only
# =====================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

acro_code <- '
$PROB Acromegaly QSP model v2 (hours)

$PARAM @annotated
// ---------- Patient ----------
AGE    : 45     : Age (y); sets the IGF-1 upper limit of normal
GHB    : 8.0    : Untreated mean GH (ng/mL)
TUM0   : 1.5    : Adenoma volume at time 0 (cm3)
S2     : 0.80   : Tumour maximal GH suppression via SSTR2 (0-1)
S5     : 0.35   : Tumour maximal GH suppression via SSTR5 (0-1)
SD2    : 0.40   : Tumour maximal GH suppression via D2 (0-1)
GB     : 90     : Fasting glucose with normal GH and beta-cell function (mg/dL)
LVN    : 90     : LV mass index with normal IGF-1 (g/m2)

// ---------- Octreotide LAR (amount mg; C ng/mL) ----------
FOCT   : 0.40   : Bioavailability of the LAR depot (-)
MTTO   : 864    : Inverse transit rate, depot release (h; mode of release ~36 d after 2 transits)
CLO    : 10.0   : Clearance (L/h)
VO     : 20.0   : Volume (L)
FUO    : 0.35   : Unbound fraction (-)
KI2O   : 0.38   : SSTR2 Ki (nM ~ ng/mL), Bruns 2002
KI5O   : 6.3    : SSTR5 Ki (nM), Bruns 2002

// ---------- Lanreotide Autogel ----------
FLAN   : 0.63   : Bioavailability (Troconiz 2009)
KAL    : 0.00126: Release rate from depot (1/h; apparent t1/2 23 d)
CLL    : 23.1   : Clearance (L/h), Troconiz 2009
VL     : 15.1   : Volume (L), Troconiz 2009
FUL    : 0.22   : Unbound fraction (-)
KI2L   : 0.75   : SSTR2 Ki (nM)
KI5L   : 12     : SSTR5 Ki (nM; published 5-17)

// ---------- Pasireotide LAR ----------
FPAS   : 1.0    : Bioavailability relative to SC (Dietrich 2012)
MTTP   : 432    : Inverse transit rate (h; second peak ~day 18)
CLP    : 7.6    : Clearance (L/h)
VP     : 100    : Volume (L)
FUP    : 0.12   : Unbound fraction (-)
KI2P   : 1.0    : SSTR2 Ki (nM), Bruns 2002
KI5P   : 0.16   : SSTR5 Ki (nM), Bruns 2002

// ---------- In vivo SSTR potency ----------
EF2P   : 0.90   : Intrinsic efficacy of pasireotide at SSTR2 relative to octreotide (-; partial agonist, Lesche 2009)
POT    : 15.0   : Ratio of receptor-site to plasma-free exposure (calibrated, C2305)

// ---------- Pegvisomant ----------
FPEG   : 0.57   : SC bioavailability (label)
KAPEG  : 0.035  : SC absorption (1/h; Tmax 1.5-3 d)
CLPEG  : 0.028  : Clearance (L/h)
VPEG   : 7.0    : Volume (L)
KIPEG  : 6500   : Pegvisomant conc. for (C/KIPEG)^NPEG = 1 in GHR competition (ng/mL; calibrated, Trainer 2000)
NPEG   : 3.0    : Steepness of pegvisomant competition (-; absorbs dose-dependent CL, Muto 2011)

// ---------- Cabergoline (C in pg/mL) ----------
KACAB  : 0.6    : Absorption (1/h)
CLCAB  : 230    : CL/F (L/h)
VCAB   : 21600  : V/F (L; t1/2 65 h)
EC50CAB: 10     : Plasma conc. for half-maximal D2 effect (pg/mL; assumption)

// ---------- GH ----------
KGH    : 2.5    : GH elimination (1/h; t1/2 17 min, Lanzi 1995)
GHN    : 0.5    : Mean GH of the normal pituitary at normal IGF-1 (ng/mL)
GFB    : 0.60   : IGF-1 feedback exponent on adenoma GH secretion (calibrated, van der Lely 2001)
FBMAX  : 4.0    : Cap on feedback disinhibition (-)

// ---------- GHR signal, IGF-1, IGFBP-3 ----------
KGHR   : 2.0    : GH for half-maximal GHR signal (ng/mL)
KSIG   : 0.17   : Hepatic JAK2-STAT5 signal turnover (1/h; t1/2 4 h)
GHS    : 0.35   : Exponent of hepatic GH sensitivity on portal insulin (Leung 2000; calibrated)
BI     : 0.04   : GH-independent IGF-1 (x ULN)
AI     : 2.85   : GH-dependent IGF-1 at full signal (x ULN)
KIGF   : 0.035  : IGF-1 elimination (1/h; t1/2 20 h, ternary complex)
BP0    : 2.0    : GH-independent IGFBP-3 (mg/L)
BPA    : 6.0    : GH-dependent IGFBP-3 (mg/L per unit signal)
KBP    : 0.014  : IGFBP-3 turnover (1/h; t1/2 2 d)

// ---------- Glucose ----------
AIR    : 1.5    : GH-induced insulin resistance (-)
KSI    : 0.004  : Insulin-sensitivity turnover (1/h; t1/2 7 d)
IB2    : 0.10   : Max insulin-secretion suppression via SSTR2 (-)
IB5    : 0.70   : Max insulin-secretion suppression via SSTR5 (-; Henry 2013)
ES     : 0.35   : Fasting glucose exponent on insulin sensitivity (-)
EB     : 0.18   : Fasting glucose exponent on beta-cell secretion (-)
KFPG   : 0.03   : Fasting-glucose turnover (1/h)
A1C0   : 2.6    : HbA1c intercept (%)
A1CS   : 0.03   : HbA1c per mg/dL fasting glucose (%)
KA1C   : 0.00096: HbA1c turnover (1/h; t1/2 30 d)

// ---------- LV mass ----------
ALV    : 0.22   : LV mass excess per ULN of IGF-1 above normal (-)
KLV    : 0.00024: LV mass turnover (1/h; t1/2 4 months)

// ---------- Tumour ----------
KG     : 5.7e-6 : Net adenoma cell growth (1/h; 5 %/y)
KAP    : 5.0e-6 : SSA-induced cell loss at full effect (1/h; 4 %/y)
CSMAX  : 0.35   : Max SSA reduction of cell volume (-)
KCS    : 0.0010 : Cell-volume turnover (1/h; t1/2 4 wk)
RTT    : -1     : Radiotherapy start (h); negative = none
FRT    : 0.65   : Fraction of cells doomed by radiotherapy (-; Jenkins 2006)
KD     : 1.0e-4 : Death rate of doomed cells (1/h; t1/2 0.8 y)
KRT2   : 2.0e-5 : Late radiation loss of surviving cells (1/h; 16 %/y)

$CMT @annotated
OCT_DEP : Octreotide LAR depot (mg)
OCT_TR  : Octreotide release transit (mg)
OCT_C   : Octreotide central (mg)
LAN_DEP : Lanreotide Autogel depot (mg)
LAN_C   : Lanreotide central (mg)
PAS_DEP : Pasireotide LAR depot (mg)
PAS_TR  : Pasireotide release transit (mg)
PAS_C   : Pasireotide central (mg)
PEG_SC  : Pegvisomant SC depot (mg)
PEG_C   : Pegvisomant central (mg)
CAB_GUT : Cabergoline gut (mg)
CAB_C   : Cabergoline central (mg)
TUMN    : Viable adenoma cells (cm3 at reference cell size)
TUMD    : Radiation-doomed adenoma cells (cm3)
CSZ     : Relative adenoma cell volume (-)
GH      : Plasma GH (ng/mL)
SIG     : Hepatic GHR-JAK2-STAT5 signal (-)
IGF1    : Serum IGF-1 (ng/mL)
IGFBP3  : Serum IGFBP-3 (mg/L)
SI      : Insulin sensitivity (relative to healthy)
FPG     : Fasting plasma glucose (mg/dL)
HBA1C   : HbA1c (%)
LVMI    : LV mass index (g/m2)
IGFEXP  : Cumulative IGF-1 excess (ULN-years)

$GLOBAL
double ULN, SAD, IGF1B, RH;

$MAIN
F_OCT_DEP = FOCT;
F_LAN_DEP = FLAN;
F_PAS_DEP = FPAS;
F_PEG_SC  = FPEG;

// ---- closed-form untreated steady state ----
ULN = 520.0 * exp(-0.0135 * AGE);
RH  = GHN / (GHN + KGHR);
double RB   = GHB / (GHB + KGHR);
double SIB  = (1.0 + AIR * RH) / (1.0 + AIR * RB);
double HSB  = pow(1.0 / sqrt(SIB), GHS);
double SIGB = RB * HSB;
IGF1B = ULN * (BI + AI * SIGB);
double snb = KGH * GHN * fmin(pow(0.6 * ULN / IGF1B, 2.0), 3.0);
SAD = fmax(KGH * GHB - snb, 0.0) / TUM0;
double FPGB = GB * pow(SIB, -ES);

TUMN_0   = TUM0;
CSZ_0    = 1.0;
GH_0     = GHB;
SIG_0    = SIGB;
IGF1_0   = IGF1B;
IGFBP3_0 = BP0 + BPA * SIGB;
SI_0     = SIB;
FPG_0    = FPGB;
HBA1C_0  = A1C0 + A1CS * FPGB;
LVMI_0   = LVN * (1.0 + ALV * fmax(IGF1B / ULN - 1.0, 0.0));

$ODE
// ---- PK ----
double kto = 1.0 / MTTO;
double ktp = 1.0 / MTTP;
dxdt_OCT_DEP = -kto * OCT_DEP;
dxdt_OCT_TR  =  kto * OCT_DEP - kto * OCT_TR;
dxdt_OCT_C   =  kto * OCT_TR  - CLO / VO * OCT_C;
dxdt_LAN_DEP = -KAL * LAN_DEP;
dxdt_LAN_C   =  KAL * LAN_DEP - CLL / VL * LAN_C;
dxdt_PAS_DEP = -ktp * PAS_DEP;
dxdt_PAS_TR  =  ktp * PAS_DEP - ktp * PAS_TR;
dxdt_PAS_C   =  ktp * PAS_TR  - CLP / VP * PAS_C;
dxdt_PEG_SC  = -KAPEG * PEG_SC;
dxdt_PEG_C   =  KAPEG * PEG_SC - CLPEG / VPEG * PEG_C;
dxdt_CAB_GUT = -KACAB * CAB_GUT;
dxdt_CAB_C   =  KACAB * CAB_GUT - CLCAB / VCAB * CAB_C;

double Coct = fmax(OCT_C, 0.0) / VO * 1000.0;     // ng/mL
double Clan = fmax(LAN_C, 0.0) / VL * 1000.0;
double Cpas = fmax(PAS_C, 0.0) / VP * 1000.0;
double Cpeg = fmax(PEG_C, 0.0) / VPEG * 1000.0;
double Ccab = fmax(CAB_C, 0.0) / VCAB * 1.0e6;    // pg/mL

// ---- SSTR occupancy (competitive, free drug) ----
double x2 = POT * (FUO * Coct / KI2O + FUL * Clan / KI2L + FUP * Cpas / KI2P);
double x5 = POT * (FUO * Coct / KI5O + FUL * Clan / KI5L + FUP * Cpas / KI5P);
double occ2 = x2 / (1.0 + x2);
// efficacy-weighted SSTR2 activation (pasireotide is a partial SSTR2 agonist)
double act2 = (x2 - (1.0 - EF2P) * POT * FUP * Cpas / KI2P) / (1.0 + x2);
double occ5 = x5 / (1.0 + x5);
double ESSA = 1.0 - (1.0 - S2 * act2) * (1.0 - S5 * occ5);
double ECAB = SD2 * Ccab / (Ccab + EC50CAB);

// ---- GH ----
double IGFp = fmax(IGF1, 1.0);
double FB   = fmin(pow(IGF1B / IGFp, GFB), FBMAX);
double TUMS = fmax(TUMN, 0.0) + fmax(TUMD, 0.0);
double SNORM = KGH * GHN * fmin(pow(0.6 * ULN / IGFp, 2.0), 3.0);
dxdt_GH = SAD * TUMS * (1.0 - ESSA) * (1.0 - ECAB) * FB + SNORM - KGH * GH;

// ---- GHR signal, insulin, IGF-1 ----
double R    = fmax(GH, 0.0) / (fmax(GH, 0.0) + KGHR * (1.0 + pow(Cpeg / KIPEG, NPEG)));
double SIT  = (1.0 + AIR * RH) / (1.0 + AIR * R);
double BETA = (1.0 - IB2 * occ2) * (1.0 - IB5 * occ5);
double INS  = BETA / sqrt(fmax(SI, 0.05));
double HS   = pow(INS, GHS);
dxdt_SIG    = KSIG * (R * HS - SIG);
dxdt_IGF1   = KIGF * ULN * (BI + AI * SIG) - KIGF * IGF1;
dxdt_IGFBP3 = KBP * (BP0 + BPA * SIG - IGFBP3);
dxdt_SI     = KSI * (SIT - SI);
double FPGT = GB * pow(fmax(SI, 0.05), -ES) * pow(fmax(BETA, 0.05), -EB);
dxdt_FPG    = KFPG * (FPGT - FPG);
dxdt_HBA1C  = KA1C * (A1C0 + A1CS * FPG - HBA1C);

// ---- end organs ----
double IGFX = IGF1 / ULN;
dxdt_LVMI   = KLV * (LVN * (1.0 + ALV * fmax(IGFX - 1.0, 0.0)) - LVMI);
dxdt_IGFEXP = fmax(IGFX - 1.0, 0.0) / 8766.0;

// ---- tumour ----
double rton  = (RTT >= 0 && SOLVERTIME >= RTT) ? 1.0 : 0.0;
double rtwin = (RTT >= 0 && SOLVERTIME >= RTT && SOLVERTIME < RTT + 168.0) ? 1.0 : 0.0;
double krt1  = -log(1.0 - FRT) / 168.0;
dxdt_TUMN = KG * TUMN - KAP * ESSA * TUMN - rton * KRT2 * TUMN - rtwin * krt1 * TUMN;
dxdt_TUMD = rtwin * krt1 * TUMN - KD * TUMD;
dxdt_CSZ  = KCS * (1.0 - CSMAX * ESSA - CSZ);

$TABLE
double C_OCT = Coct;
double C_LAN = Clan;
double C_PAS = Cpas;
double C_PEG = Cpeg / 1000.0;   // ug/mL
double C_CAB = Ccab;
double OCC2  = occ2;
double OCC5  = occ5;
double E_SSA = ESSA;
double E_CAB = ECAB;
double GHR_SIG = R;
double BETAC = BETA;
double INSREL = INS;
double IGF1_ULN = IGFX;
double IGF_N  = (IGFX <= 1.0) ? 1.0 : 0.0;
double GH_C   = (GH < 2.5) ? 1.0 : 0.0;
double GH_C1  = (GH < 1.0) ? 1.0 : 0.0;
double CONTROL = IGF_N * GH_C;
double TVOL  = (fmax(TUMN, 0.0) + fmax(TUMD, 0.0)) * CSZ;
double TVOL_PCT = 100.0 * (TVOL / TUM0 - 1.0);
// Holdaway 2008: SMR 1.1 at normal IGF-1 vs 2.5 when IGF-1 stays elevated
double SMR = 1.1 + 1.4 * fmin(fmax(IGFX - 1.0, 0.0) / 1.0, 1.0);
double DM  = (FPG >= 126.0 || HBA1C >= 6.5) ? 1.0 : 0.0;

$CAPTURE C_OCT C_LAN C_PAS C_PEG C_CAB OCC2 OCC5 E_SSA E_CAB GHR_SIG BETAC INSREL
         IGF1_ULN IGF_N GH_C GH_C1 CONTROL TVOL TVOL_PCT SMR DM ULN
'

acro_mod <- mcode_cache("acro_v2", acro_code, quiet = TRUE)

H_DAY <- 24; H_WK <- 168; H_MO <- 672; H_Y <- 8766

# ---------------------------------------------------------------------
# Regimen builder. Each element: list(drug, dose, start_h, end_h, ii_h)
# drug in "oct","lan","pas","peg","cab","octsc". Surgery and radiotherapy
# are handled by acro_surgery() / RTT parameter.
# ---------------------------------------------------------------------
acro_cmt <- c(oct = "OCT_DEP", lan = "LAN_DEP", pas = "PAS_DEP",
              peg = "PEG_SC", cab = "CAB_GUT", octsc = "OCT_C")
acro_ii  <- c(oct = H_MO, lan = H_MO, pas = H_MO, peg = H_DAY,
              cab = 84, octsc = 8)

acro_dose <- function(drug, dose, start = 0, end = 2 * H_Y, ii = NULL) {
  if (is.null(ii)) ii <- acro_ii[[drug]]
  n <- max(1, floor((end - start - 1e-9) / ii) + 1)
  ev(time = start, amt = dose, cmt = acro_cmt[[drug]], ii = ii, addl = n - 1)
}

# combine a list of ev objects safely (c(NULL, ev) drops the class)
acro_ev <- function(...) {
  l <- Filter(Negate(is.null), list(...))
  if (!length(l)) return(ev(time = 0, amt = 0, cmt = "OCT_DEP", evid = 2))
  Reduce(function(a, b) c(a, b), l)
}

# surgery: replace viable adenoma mass with the residual (cm3) at time t
acro_surgery <- function(residual, t = 0) {
  ev(time = t, amt = residual, cmt = "TUMN", evid = 8)
}

acro_sim <- function(events, param = list(), end = H_Y, delta = 24,
                     idata = NULL, mod = acro_mod, obsonly = TRUE) {
  m <- if (length(param)) param(mod, param) else mod
  out <- if (is.null(idata)) {
    mrgsim_e(m, events, end = end, delta = delta, obsonly = obsonly, maxsteps = 200000)
  } else {
    mrgsim_ei(m, events, idata, end = end, delta = delta, obsonly = obsonly, maxsteps = 200000)
  }
  as.data.frame(out)
}

# ---------------------------------------------------------------------
# Typical patient scenarios (macroadenoma 1.5 cm3, GH 8 ng/mL, partial
# SSTR2 responder). Returns a long data frame with column `scenario`.
# ---------------------------------------------------------------------
acro_scenarios <- function(end = 2 * H_Y, delta = 24, param = list()) {
  sc <- list(
    "S1 Untreated" =
      list(ev = acro_ev()),
    "S2 Surgery, remission" =
      list(ev = acro_surgery(0.01)),
    "S3 Surgery, residual tumour" =
      list(ev = acro_surgery(0.45)),
    "S4 Octreotide LAR 20 mg" =
      list(ev = acro_dose("oct", 20, end = end)),
    "S5 Octreotide LAR 30 mg" =
      list(ev = acro_dose("oct", 30, end = end)),
    "S6 Lanreotide AG 120 mg" =
      list(ev = acro_dose("lan", 120, end = end)),
    "S7 Pasireotide LAR 40 mg" =
      list(ev = acro_dose("pas", 40, end = end)),
    "S8 Pasireotide LAR 60 mg" =
      list(ev = acro_dose("pas", 60, end = end)),
    "S9 Pegvisomant 15 mg/d" =
      list(ev = acro_dose("peg", 15, end = end)),
    "S10 Cabergoline 1 mg twice weekly" =
      list(ev = acro_dose("cab", 1, end = end)),
    "S11 Octreotide 30 + cabergoline" =
      list(ev = acro_ev(acro_dose("oct", 30, end = end),
                        acro_dose("cab", 1, end = end))),
    "S12 Octreotide 30 + pegvisomant 10 mg/d" =
      list(ev = acro_ev(acro_dose("oct", 30, end = end),
                        acro_dose("peg", 10, end = end))),
    "S13 Residual tumour + octreotide 30" =
      list(ev = acro_ev(acro_surgery(0.45),
                        acro_dose("oct", 30, start = 3 * H_MO, end = end))),
    "S14 Residual tumour + radiotherapy" =
      list(ev = acro_surgery(0.45), par = list(RTT = 3 * H_MO))
  )
  bind_rows(lapply(names(sc), function(nm) {
    s <- sc[[nm]]
    p <- modifyList(param, if (is.null(s$par)) list() else s$par)
    acro_sim(s$ev, param = p, end = end, delta = delta) %>%
      mutate(scenario = nm)
  })) %>% mutate(scenario = factor(scenario, levels = names(sc)))
}

# ---------------------------------------------------------------------
# Virtual population. Untreated mean GH log-normal; adenoma volume by
# micro/macro; tumour SSTR2/SSTR5/D2 responses beta-distributed.
# ---------------------------------------------------------------------
acro_vpop <- function(n = 600, seed = 2026, gh_med = 9, gh_sd = 0.9,
                      macro = 0.75, gh_min = 2.5, pdense = 0.65) {
  set.seed(seed)
  nn <- n * 3
  d <- data.frame(
    ID   = seq_len(nn),
    AGE  = pmin(pmax(rnorm(nn, 46, 12), 20), 80),
    GHB  = exp(rnorm(nn, log(gh_med), gh_sd)),
    MAC  = rbinom(nn, 1, macro),
    S5   = NA,
    SD2  = rbeta(nn, 3.0, 1.0),
    GB   = rnorm(nn, 90, 7),
    CLPEG = 0.028 * exp(rnorm(nn, 0, 0.3)),
    KIPEG = 6500 * exp(rnorm(nn, 0, 0.6)),
    CSMAX = 0.70 * rbeta(nn, 1.6, 1.8)
  )
  # Two histological phenotypes: densely granulated adenomas (SSTR2-rich,
  # good SSA response) and sparsely granulated adenomas (poor SSTR2 response,
  # SSTR5 relatively preserved). Proportions and direction follow the
  # pathology literature; the beta parameters are calibrated (C2305, PAOLA).
  d$DG <- rbinom(nn, 1, pdense)
  d$S2 <- ifelse(d$DG == 1, rbeta(nn, 6, 1), rbeta(nn, 2, 3))
  d$S5 <- ifelse(d$DG == 1, 0.8 * rbeta(nn, 1.5, 1.5), rbeta(nn, 3, 1.5))
  d$TUM0 <- ifelse(d$MAC == 1, exp(rnorm(nn, log(1.6), 0.6)),
                   exp(rnorm(nn, log(0.25), 0.4)))
  d <- d[d$GHB >= gh_min & d$GHB < 100, ]
  d <- d[seq_len(min(n, nrow(d))), ]
  d$ID <- seq_len(nrow(d))
  d
}

# untreated IGF-1 (x ULN) for a vpop, closed form (same as $MAIN)
acro_igf_base <- function(d, p = as.list(param(acro_mod))) {
  RH <- p$GHN / (p$GHN + p$KGHR)
  RB <- d$GHB / (d$GHB + p$KGHR)
  SIB <- (1 + p$AIR * RH) / (1 + p$AIR * RB)
  p$BI + p$AI * RB * (1 / sqrt(SIB))^p$GHS
}

# single-measurement noise for trial read-outs (IGF-1 CV 12 %, GH CV 25 %)
acro_noisy <- function(x, cv, seed) { set.seed(seed); x * exp(rnorm(length(x), 0, cv)) }

acro_at <- function(out, t) {
  out %>% group_by(ID) %>% filter(abs(time - t) == min(abs(time - t))) %>%
    slice(1) %>% ungroup()
}

# ---------------------------------------------------------------------
# Calibration / validation against trials. Returns a data frame.
# ---------------------------------------------------------------------
acro_validate <- function(n = 500, seed = 2026) {
  res <- list()
  add <- function(study, endpoint, observed, model, note = "") {
    res[[length(res) + 1]] <<- data.frame(study = study, endpoint = endpoint,
      observed = as.character(observed), model = as.character(model), note = note)
  }
  rate <- function(x) round(100 * mean(x), 1)
  ob <- function(o, t, s) {
    a <- acro_at(o, t)
    a$IGFm <- acro_noisy(a$IGF1_ULN, 0.12, s)
    a$GHm  <- acro_noisy(a$GH, 0.25, s + 1)
    a
  }

  # ---- PK sanity (typical patient) ----
  pk <- function(drug, dose) {
    o <- acro_sim(acro_dose(drug, dose, end = 6 * H_MO), end = 6 * H_MO, delta = 4)
    col <- c(oct = "C_OCT", lan = "C_LAN", pas = "C_PAS", peg = "C_PEG", cab = "C_CAB")[[drug]]
    tail <- o[o$time > 5 * H_MO - ifelse(drug %in% c("peg"), H_DAY, ifelse(drug == "cab", 84, H_MO)), col]
    round(mean(tail), 2)
  }
  add("Octreotide LAR 20 mg (Grass 1996 / label)", "Css (ng/mL)", "~1.2", pk("oct", 20))
  add("Lanreotide AG 120 mg (Troconiz 2009)", "Cavg (ng/mL)", "~3-5", pk("lan", 120))
  add("Pasireotide LAR 60 mg", "Cavg (ng/mL)", "~10-15", pk("pas", 60))
  add("Pegvisomant 15 mg/d (label)", "Css (ug/mL)", "~10-15", pk("peg", 15))

  # ---- C2305: naive, pas 40 vs oct 20, titration at month 3 ----
  vp <- acro_vpop(n, seed, gh_med = 9)
  vp <- vp[acro_igf_base(vp) > 1.0 & (vp$GHB > 5 | TRUE), ]
  T12 <- 12 * H_MO
  arm <- function(drug, d1, d2) {
    o1 <- acro_sim(acro_dose(drug, d1, end = T12), idata = vp, end = T12, delta = 168)
    o2 <- acro_sim(acro_ev(acro_dose(drug, d1, end = 3 * H_MO - 1),
                           acro_dose(drug, d2, start = 3 * H_MO, end = T12)),
                   idata = vp, end = T12, delta = 168)
    m3 <- ob(o1, 3 * H_MO - 24, seed)
    unc <- m3$ID[!(m3$IGFm <= 1 & m3$GHm < 2.5)]
    set.seed(seed + 7); titr <- unc[runif(length(unc)) < 0.72]
    a1 <- ob(o1, T12, seed + 3); a2 <- ob(o2, T12, seed + 3)
    a <- rbind(a1[!a1$ID %in% titr, ], a2[a2$ID %in% titr, ])
    a
  }
  ao <- arm("oct", 20, 30); ap <- arm("pas", 40, 60)
  add("C2305 octreotide LAR 20->30 (Colao 2014)", "GH<2.5 & IGF-1 normal, 12 mo (%)", 19.2, rate(ao$GHm < 2.5 & ao$IGFm <= 1))
  add("C2305 octreotide LAR 20->30", "IGF-1 normal (%)", 23.6, rate(ao$IGFm <= 1))
  add("C2305 octreotide LAR 20->30", "GH<2.5 (%)", 51.6, rate(ao$GHm < 2.5))
  add("C2305 pasireotide LAR 40->60 (Colao 2014)", "GH<2.5 & IGF-1 normal, 12 mo (%)", 31.3, rate(ap$GHm < 2.5 & ap$IGFm <= 1))
  add("C2305 pasireotide LAR 40->60", "IGF-1 normal (%)", 38.6, rate(ap$IGFm <= 1))
  add("C2305 pasireotide LAR 40->60", "GH<2.5 (%)", 48.3, rate(ap$GHm < 2.5))
  add("C2305 pasireotide vs octreotide", "Diabetes-range glucose at 12 mo (%) [obs: hyperglycaemia AEs]",
      "57.3 vs 21.7", paste(rate(ap$DM == 1), "vs", rate(ao$DM == 1)))
  add("C2305 pasireotide", "HbA1c change, 12 mo (%-points)", "~+0.5 to +0.7 (rises)",
      round(mean(ap$HBA1C) - mean(acro_at(acro_sim(acro_ev(), idata = vp, end = 24, delta = 24), 0)$HBA1C), 2))

  # ---- PAOLA: inadequately controlled on oct 30 / lan 120 >= 6 mo ----
  vp2 <- acro_vpop(n * 3, seed + 11, gh_med = 9)
  pre <- acro_sim(acro_dose("oct", 30, end = 9 * H_MO), idata = vp2, end = 9 * H_MO, delta = 168)
  pa <- ob(pre, 9 * H_MO - 24, seed + 12)
  sel <- pa$ID[pa$GHm > 2.5 & pa$IGFm > 1.3]
  vps <- vp2[vp2$ID %in% sel, ]
  paola <- function(dose) {
    e <- acro_ev(acro_dose("oct", 30, end = 6 * H_MO - 1),
                 acro_dose("pas", dose, start = 6 * H_MO, end = 12 * H_MO))
    o <- acro_sim(e, idata = vps, end = 12 * H_MO, delta = 168)
    a <- ob(o, 12 * H_MO, seed + 13)
    rate(a$GHm < 2.5 & a$IGFm <= 1)
  }
  e0 <- acro_dose("oct", 30, end = 12 * H_MO)
  a0 <- ob(acro_sim(e0, idata = vps, end = 12 * H_MO, delta = 168), 12 * H_MO, seed + 13)
  add("PAOLA continued octreotide/lanreotide (Gadelha 2014)", "Control at 24 wk (%)", 0, rate(a0$GHm < 2.5 & a0$IGFm <= 1))
  add("PAOLA pasireotide 40 mg", "Control at 24 wk (%)", 15, paola(40))
  add("PAOLA pasireotide 60 mg", "Control at 24 wk (%)", 20, paola(60))

  # ---- PRIMARYS: naive macroadenoma, lanreotide 120 mg, 48 wk ----
  vp3 <- acro_vpop(n, seed + 21, macro = 1)
  o3 <- acro_sim(acro_dose("lan", 120, end = 48 * H_WK), idata = vp3, end = 48 * H_WK, delta = 168)
  tv <- function(t) { a <- acro_at(o3, t); a$TVm <- acro_noisy(1 + a$TVOL_PCT / 100, 0.10, seed + 22); rate(a$TVm <= 0.8) }
  add("PRIMARYS lanreotide 120 mg (Caron 2014)", "Tumour volume reduction >=20 %, 12 wk (%)", 54.1, tv(12 * H_WK))
  add("PRIMARYS lanreotide 120 mg", "Tumour volume reduction >=20 %, 48 wk (%)", 62.9, tv(48 * H_WK))
  add("Octreotide LAR meta-analysis (Giustina 2012)", "Mean tumour volume reduction (%)", "50.6 (LAR studies; 37.4 overall)",
      round(-mean(acro_at(acro_sim(acro_dose("oct", 30, end = H_Y), idata = vp3, end = H_Y, delta = 168), H_Y)$TVOL_PCT), 1))

  # ---- Trainer 2000: pegvisomant 12 wk, IGF-1 >= 1.3 ULN at entry ----
  vp4 <- acro_vpop(n * 2, seed + 31, gh_med = 1.6, gh_min = 0.8)
  vp4 <- vp4[acro_igf_base(vp4) >= 1.3, ][seq_len(n), ]
  vp4 <- vp4[!is.na(vp4$ID), ]
  for (d in c(10, 15, 20)) {
    o <- acro_sim(acro_dose("peg", d, end = 12 * H_WK), idata = vp4, end = 12 * H_WK, delta = 168)
    b <- acro_at(o, 0); a <- ob(o, 12 * H_WK, seed + 32)
    obs <- c(`10` = "26.7 / 54", `15` = "50.1 / 81", `20` = "62.5 / 89")[[as.character(d)]]
    add(sprintf("Trainer 2000 pegvisomant %d mg/d", d), "IGF-1 fall (%) / IGF-1 normal (%)", obs,
        paste(round(100 * mean(1 - a$IGF1 / b$IGF1), 1), "/", rate(a$IGFm <= 1)))
  }
  # GH rise on pegvisomant and return after withdrawal (van der Lely 2001)
  ep <- acro_dose("peg", 20, end = 6 * H_MO - 1)
  op <- acro_sim(ep, idata = vp, end = 7 * H_MO, delta = 24)
  g0 <- mean(acro_at(op, 0)$GH); g1 <- mean(acro_at(op, 6 * H_MO - 24)$GH); g2 <- mean(acro_at(op, 6 * H_MO + 30 * 24)$GH)
  add("van der Lely 2001 pegvisomant", "Mean GH baseline -> on drug -> 30 d off (ng/mL)", "8.0 -> 15.2 -> 8.3 (x1.9)",
      sprintf("%.1f -> %.1f -> %.1f (x%.2f)", g0, g1, g2, g1 / g0))
  # titration to 40 mg/d (lowest dose normalising IGF-1)
  ok <- rep(FALSE, nrow(vp4))
  for (d in c(10, 20, 30, 40)) {
    o <- acro_sim(acro_dose("peg", d, end = 16 * H_WK), idata = vp4, end = 16 * H_WK, delta = 168)
    ok <- ok | (acro_at(o, 16 * H_WK)$IGF1_ULN <= 1)
  }
  add("van der Lely 2001 pegvisomant titrated to 40 mg", "IGF-1 normal at >=12 mo (%)", 97, rate(ok))

  # ---- Sandret 2011 cabergoline ----
  vp5 <- acro_vpop(n, seed + 41, gh_med = 2.0, gh_sd = 0.6, gh_min = 1.0)
  vp5 <- vp5[acro_igf_base(vp5) > 1, ]
  o5 <- acro_sim(acro_dose("cab", 1, end = 6 * H_MO), idata = vp5, end = 6 * H_MO, delta = 168)
  add("Sandret 2011 cabergoline alone (~2 mg/wk)", "IGF-1 normal (%)", 34, rate(ob(o5, 6 * H_MO, seed + 42)$IGFm <= 1))
  # add-on in patients not normalised by octreotide 30 mg
  pre6 <- ob(acro_sim(acro_dose("oct", 30, end = 6 * H_MO), idata = vp2, end = 6 * H_MO, delta = 168), 6 * H_MO, seed + 43)
  vp6 <- vp2[vp2$ID %in% pre6$ID[pre6$IGFm > 1 & pre6$IGFm < 2], ]
  o6 <- acro_sim(acro_ev(acro_dose("oct", 30, end = 12 * H_MO), acro_dose("cab", 1, start = 6 * H_MO, end = 12 * H_MO)),
                 idata = vp6, end = 12 * H_MO, delta = 168)
  add("Sandret 2011 cabergoline added to SSA", "IGF-1 normal (%)", 52, rate(ob(o6, 12 * H_MO, seed + 44)$IGFm <= 1))

  # ---- Surgery, Starnoni 2016 (2010 criteria: IGF-1 normal and GH nadir <0.4 ~ mean GH <1) ----
  surg <- function(mac) {
    v <- acro_vpop(n, seed + 51 + mac, macro = mac)
    set.seed(seed + 60 + mac)
    # residual fraction: microadenoma mostly complete; macro/invasive frequently incomplete
    fr <- if (mac == 1) exp(rnorm(nrow(v), log(0.03), 1.6)) else exp(rnorm(nrow(v), log(0.010), 1.5))
    v$RES <- pmin(fr, 1) * v$TUM0
    # individual residual applied through a data set (evid 8 = replace)
    dd <- data.frame(ID = v$ID, time = 0, amt = v$RES, cmt = "TUMN", evid = 8)
    o <- as.data.frame(mrgsim_di(acro_mod, dd, v, end = 12 * H_WK, delta = 168, obsonly = TRUE))
    a <- ob(o, 12 * H_WK, seed + 61)
    rate(a$IGFm <= 1 & a$GHm < 1)
  }
  add("Surgical remission, microadenoma (Starnoni 2016)", "Remission (%)", 77.9, surg(0))
  add("Surgical remission, macroadenoma (Starnoni 2016)", "Remission (%)", 52.7, surg(1))

  # ---- Radiotherapy, Jenkins 2006 (mean GH 13.5 before RT) ----
  vp7 <- acro_vpop(n, seed + 71, gh_med = 4, gh_sd = 0.9, gh_min = 1.0)
  o7 <- acro_sim(acro_ev(), idata = vp7, param = list(RTT = 0), end = 10 * H_Y, delta = 24 * 30)
  gm <- function(t) acro_at(o7, t)
  g0 <- mean(gm(0)$GH); g2 <- mean(gm(2 * H_Y)$GH); g10 <- mean(gm(10 * H_Y)$GH)
  add("Jenkins 2006 radiotherapy", "Mean GH ratio at 2 y / 10 y vs pre-RT", "0.39 / 0.15 (13.5 -> 5.3 -> 2.0)",
      sprintf("%.2f / %.2f (%.1f -> %.1f -> %.1f)", g2 / g0, g10 / g0, g0, g2, g10))
  # Jenkins used RIA-era GH assays (~2x modern immunoassays): RIA 2.5 ~ 1.25 ng/mL here
  add("Jenkins 2006 radiotherapy", "GH<2.5 (RIA) at 2 y / 10 y (%)", "22 / 60",
      paste(rate(gm(2 * H_Y)$GH < 1.25), "/", rate(gm(10 * H_Y)$GH < 1.25)), "model GH < 1.25 ng/mL")
  add("Jenkins 2006 radiotherapy", "IGF-1 normal at 10 y (%)", 63, rate(gm(10 * H_Y)$IGF1_ULN <= 1))

  # ---- Henry 2013 pasireotide insulin suppression (healthy-like, 7 d) ----
  ep <- ev(time = 0, amt = 0.9, cmt = "PAS_C", ii = 12, addl = 13)
  oh <- acro_sim(ep, param = list(GHB = 1.0), end = 7 * 24, delta = 1)
  add("Henry 2013 pasireotide 900 ug bid, 7 d", "Insulin secretion change (%)", "-62 (OGTT) to -78 (clamp)",
      round(100 * (mean(oh$BETAC[oh$time > 6 * 24]) - 1), 1))

  bind_rows(res)
}

# ---------------------------------------------------------------------
if (!exists("ACRO_NO_RUN") || !isTRUE(ACRO_NO_RUN)) {
  sc <- acro_scenarios()
  tab <- sc %>% filter(time %in% c(0, 6 * H_MO, 12 * H_MO, 24 * H_MO)) %>%
    transmute(scenario, month = round(time / H_MO), GH = round(GH, 2),
              IGF1_xULN = round(IGF1_ULN, 2), TVOL = round(TVOL, 2),
              FPG = round(FPG), HbA1c = round(HBA1C, 2), LVMI = round(LVMI))
  cat("\n=== Typical patient (GH 8 ng/mL, 1.5 cm3 macroadenoma) ===\n")
  print(tab %>% filter(month %in% c(0, 12, 24)), row.names = FALSE)
  cat("\n=== Calibration against trials (virtual population, n = 500) ===\n")
  val <- acro_validate()
  for (i in seq_len(nrow(val)))
    cat(sprintf("%-48s | %-52s | obs %-30s | model %s %s\n", val$study[i], val$endpoint[i],
                val$observed[i], val$model[i], val$note[i]))
  # stored copy used by the Shiny "Trial validation" tab
  f <- tryCatch(file.path(dirname(sys.frame(1)$ofile), "acro_calibration.csv"),
                error = function(e) "acro_calibration.csv")
  write.csv(val, f, row.names = FALSE)
}
