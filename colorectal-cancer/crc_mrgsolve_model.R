## =============================================================================
## Metastatic colorectal cancer (mCRC) — QSP model, v2 (validated 2026-12-15)
## mrgsolve ODE implementation · time unit = DAY · doses in mg
##
## v1 (2026-06-23) did not compile (compartments declared twice, compartments
## captured), mixed hour-based PK with tumour growth that took a 35 mm lesion
## to 87 mm in 29 days, and went NaN on FOLFOX once patched. v2 is a rebuild:
## see crc_validation_report.md.
##
## Structure (32 ODE states)
##   PK   5-FU (Michaelis–Menten) + TS-inhibition effect compartment
##        oxaliplatin ultrafilterable Pt (2-cmt) + Pt-DNA adduct compartment
##        irinotecan (2-cmt) -> SN-38 + SN-38 effect compartment
##        bevacizumab (2-cmt), cetuximab (1-cmt, linear + saturable CL),
##        pembrolizumab (2-cmt), regorafenib (oral 1-cmt)
##   Tumour  chemo-sensitive S, chemo-resistant R (pre-existing + acquired),
##        anti-EGFR-resistant (RAS/EGFR-ECD-mutant) subclone X, immune-escape
##        clone I (B2M/HLA/JAK loss), two damaged-cell transit stages
##        (Simeoni 2004) -> RECIST sum of longest diameters (SLD)
##   Immune  CD8 effector pool expanded by PD-1 occupancy x antigenicity
##   Markers total plasma VEGF, CEA, ctDNA
##   Toxicity Friberg neutropenia chain (5 states), cumulative oxaliplatin
##        neuropathy
##
## Usage: source("crc_mrgsolve_model.R") defines `crc_mod`, the regimen
## builders, `crc_sim()`, `crc_vpop()`, `crc_run_vpop()` and `crc_endpoints()`. Scenario
## runs and calibration checks live in crc_validation.R.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

crc_code <- '
$PROB
Metastatic colorectal cancer QSP model v2 (days, mg, mg/L)

$PARAM
// ---------------- patient ----------------
BSA = 1.73, WT = 70
RAS_MUT = 0       // 1 = KRAS/NRAS mutant (no anti-EGFR effect)
MSI_H = 0         // 1 = MSI-H / dMMR
UGT28 = 0         // 1 = UGT1A1*28/*28
SLD0 = 80         // baseline sum of longest diameters, mm
// ---------------- 5-FU (Kaldate 2012 / Saam 2011 AUC calibration) ----------
V_FU = 35         // L (~0.5 L/kg; sets bolus t1/2 ~10 min)
VM_FU = 74400     // mg/d (3100 mg/h); assumption, fitted to AUC 46h ~ 20 mg*h/L
KM_FU = 15        // mg/L ; assumption (saturable DPD catabolism)
KE_FU = 0.5       // 1/d  TS-inhibition effect compartment (FdUMP-TS complex)
// ---------------- oxaliplatin, ultrafilterable Pt (Eloxatin label) ---------
F_PT = 0.491      // mg Pt per mg oxaliplatin
CL_OX = 360       // L/d (15 L/h; label 10-17 L/h)
V1_OX = 30.7      // L   fitted: Cmax 0.814 ug/mL, AUC0-48 4.25 ug*h/mL
Q_OX = 711        // L/d (29.6 L/h)
V2_OX = 248       // L
KE_OX = 0.1       // 1/d Pt-DNA adduct repair (assumption, t1/2 ~7 d)
// ---------------- irinotecan / SN-38 (Camptosar label, 125 mg/m2) --------
CL_IRI = 552      // L/d (23 L/h = 13.3 L/h/m2)
V1_IRI = 49.9     // L   fitted: Cmax 1.66 ug/mL, terminal t1/2 10 h
Q_IRI = 1660      // L/d
V2_IRI = 220      // L
FM_SN = 0.152     // fraction of irinotecan CL forming SN-38 (fitted)
V_SN = 95.7       // L   fitted: SN-38 Cmax 26.3 ng/mL, AUC 229 ng*h/mL
CL_SN = 2300      // L/d (95.9 L/h)
FG_SN = 0.75      // fraction of SN-38 CL via UGT1A1 glucuronidation (assump.)
UGT_RED = 0.35    // *28/*28 residual UGT1A1 activity -> AUC x1.95
KE_SN = 0.5       // 1/d effect compartment (Top1 cleavage complexes)
// ---------------- bevacizumab (Avastin label; Lu 2008) --------------------
CL_BEV = 0.23, V1_BEV = 2.9, Q_BEV = 0.47, V2_BEV = 3.2   // L/d, L (V2 set for terminal t1/2 ~20 d)
KD_BEV = 1.1      // nM VEGF-A binding (Presta 1997)
// ---------------- cetuximab (Erbitux label peak/trough fit) ---------------
CL_CTX = 0.385    // L/d linear
V_CTX = 3.07      // L
VM_CTX = 16.4     // mg/d saturable (EGFR-mediated)
KM_CTX = 5        // mg/L
EC50_CTX = 10     // mg/L serum for half-maximal tumour EGFR blockade (assump.)
// ---------------- pembrolizumab (Ahamadi 2017) ----------------------------
CL_PEM = 0.22, V1_PEM = 3.48, Q_PEM = 0.795, V2_PEM = 4.06
KD_PEM = 0.0043   // mg/L (29 pM) PD-1 binding (label)
// ---------------- regorafenib (Stivarga label: AUCss 70.4 ug*h/mL, t1/2 28 h)
KA_REG = 12       // 1/d (Tmax ~4 h)
CL_REG = 54.5     // L/d  (CL/F = 160 mg / 70.4 mg*h/L)
V_REG = 91.6      // L    (V/F from t1/2 28 h)
EC50_REG = 1.5    // mg/L (assumption)
EMAX_REG = 0.5    // max growth inhibition (fitted: CORRECT disease control 41 % vs 15 %)
// ---------------- tumour ----------------
G0 = 0.0102       // 1/d net growth of viable volume (Claret 2009 KL 0.021/wk x3 = 0.009; fitted 0.0102)
KCAP = 30         // carrying capacity, relative to baseline burden
FR0 = 0.01        // pre-existing chemo-resistant fraction (median; vpop logit-normal)
FX0 = 0.025       // pre-existing anti-EGFR-resistant (RAS/EGFR-ECD-mutant) subclone, RAS-WT tumours
KD_FU = 0.30      // 1/d per mg/L of effect-cmpt 5-FU (fitted: LV5FU2 ORR/PFS)
KD_OX = 3.0       // 1/d per mg/L of adduct-cmpt Pt (fitted: FOLFOX4 ORR/PFS)
KD_SN = 36        // 1/d per mg/L of effect-cmpt SN-38 (fitted: FOLFIRI ORR/PFS, Tournigand 2004)
FR_CHEMO = 0.08    // relative chemo kill in resistant clone R
MU = 0.14         // S->R conversion per unit chemo kill (acquired resistance; fitted)
SENS = 1          // individual chemo-sensitivity multiplier
EMAX_BEV = 0.10   // max growth inhibition at full VEGF-A neutralisation (fitted: NO16966 PFS 9.4 vs 8.0)
PHI_EGFR = 0.15   // EGFR-dependent share of net growth (RAS-WT; fitted with KK_CTX to CRYSTAL)
KK_CTX = 0.002     // 1/d max cetuximab kill (apoptosis/ADCC), RAS-WT (fitted: CRYSTAL RAS-WT)
CTXS = 1          // individual EGFR-dependence multiplier (vpop)
KTR = 0.2         // 1/d damaged-cell transit (Simeoni 2004)
// ---------------- immune ----------------
KTE = 0.0116      // 1/d effector turnover (t1/2 60 d, memory pool)
TEXP = 6          // max fold expansion of CD8 pool on full PD-1 blockade
AG_MSS = 0.03     // antigenicity, MSS (TMB ~4/Mb)
AG_MSI = 1        // antigenicity, MSI-H (TMB >30/Mb)
KI = 0.002        // 1/d extra kill per unit effector above baseline (fitted: KEYNOTE-177 ORR 43.8 %)
SUP = 0.85        // PD-L1/PD-1 suppression of effector killing
FI0 = 1e-7        // pre-existing immune-escape (B2M/HLA/JAK-loss) fraction (median; vpop w 2.5)
IMM = 1           // individual immune-kill multiplier
// ---------------- markers ----------------
VEGF0 = 100       // pg/mL total plasma VEGF-A at baseline
KF_VEGF = 34      // 1/d free VEGF elimination (t1/2 ~30 min)
KC_VEGF = 1.5     // 1/d bevacizumab-VEGF complex elimination (assumption; sets the ~20-fold total-VEGF rise)
FT_VEGF = 0.6     // tumour-derived share of baseline VEGF
CEA0 = 30         // ng/mL at baseline
CEA_N = 2         // ng/mL non-tumour
KCEA = 0.231      // 1/d (t1/2 3 d; assumption, cf. Nagai 2014)
CT0 = 1000        // ctDNA copies/mL at baseline
KCT = 8.75        // 1/d (t1/2 114 min, Diehl 2008)
WD = 0.1          // ctDNA release per unit death flux, relative to shedding (assumption)
// ---------------- neutrophils (Friberg 2002) ----------------
ANC0 = 4.5, MTT = 5.2, GAM = 0.17
SL_FU = 0.8       // per mg/L effect-cmpt 5-FU (fitted: LV5FU2 grade 3-4 neutropenia 5 %)
SL_OX = 7.5       // per mg/L adduct Pt (fitted: FOLFOX grade 3-4 neutropenia ~42 %)
SL_SN = 55        // per mg/L effect-cmpt SN-38 (fitted: FOLFIRI grade 3-4 neutropenia 24 %)
// ---------------- neuropathy ----------------
KN = 425          // mg/m2-equivalent per mg*d/L Pt
KNR = 0.0039      // 1/d recovery (t1/2 ~180 d)

$CMT
FU FUE OXC OXP ADD IRIC IRIP SN38 SNE BEVC BEVP CTX PEMC PEMP REGD REGC
S R X I K1 K2 TE VEGFT CEA CTDNA NEURO PROL TR1 TR2 TR3 CIRC

$GLOBAL
double gb, KTRN, PCEA, PCT, PVH, PVT, FXe;

$MAIN
FXe = (RAS_MUT > 0.5) ? 0.0 : FX0;
gb = G0 * (1.0 - 1.0 / KCAP);
// balanced-growth initial state (untreated tumour grows exponentially; ratios fixed)
S_0 = 1.0 - FR0 - FX0 - FI0;
R_0 = FR0 + ((RAS_MUT > 0.5) ? FX0 : 0.0);   // RAS-mutant: whole tumour EGFR-independent
X_0 = FXe;
I_0 = FI0;                                 // immune-escape (B2M/HLA/JAK-loss) clone
K1_0 = 0; K2_0 = 0;
TE_0 = 1;
VEGFT_0 = VEGF0;
CEA_0 = CEA0;
CTDNA_0 = CT0;
PROL_0 = ANC0; TR1_0 = ANC0; TR2_0 = ANC0; TR3_0 = ANC0; CIRC_0 = ANC0;
KTRN = 4.0 / MTT;
// production terms scaled so that baseline values hold and grow with the tumour
PCEA = (KCEA + gb) * (CEA0 - CEA_N);    // per unit viable burden
PCT  = (KCT + gb) * CT0;                 // per unit viable burden
PVH  = KF_VEGF * VEGF0 * (1.0 - FT_VEGF);           // host VEGF
PVT  = (KF_VEGF + gb) * VEGF0 * FT_VEGF;            // tumour VEGF per unit V

$ODE
// ---------- PK ----------
double CFU = FU / V_FU;
dxdt_FU  = -VM_FU * CFU / (KM_FU + CFU);
dxdt_FUE = KE_FU * (CFU - FUE);

double COX = OXC / V1_OX;
dxdt_OXC = -CL_OX * COX - Q_OX * COX + Q_OX * OXP / V2_OX;
dxdt_OXP =  Q_OX * COX - Q_OX * OXP / V2_OX;
dxdt_ADD = KE_OX * (COX - ADD);

double CIRI = IRIC / V1_IRI;
double CLSN = CL_SN * ((1.0 - FG_SN) + FG_SN * (UGT28 > 0.5 ? UGT_RED : 1.0));
double CSN = SN38 / V_SN;
dxdt_IRIC = -CL_IRI * CIRI - Q_IRI * CIRI + Q_IRI * IRIP / V2_IRI;
dxdt_IRIP =  Q_IRI * CIRI - Q_IRI * IRIP / V2_IRI;
dxdt_SN38 =  FM_SN * CL_IRI * CIRI * 0.6688 - CLSN * CSN;
dxdt_SNE  =  KE_SN * (CSN - SNE);

double CBEV = BEVC / V1_BEV;
dxdt_BEVC = -CL_BEV * CBEV - Q_BEV * CBEV + Q_BEV * BEVP / V2_BEV;
dxdt_BEVP =  Q_BEV * CBEV - Q_BEV * BEVP / V2_BEV;

double CCTX = CTX / V_CTX;
dxdt_CTX = -CL_CTX * CCTX - VM_CTX * CCTX / (KM_CTX + CCTX);

double CPEM = PEMC / V1_PEM;
dxdt_PEMC = -CL_PEM * CPEM - Q_PEM * CPEM + Q_PEM * PEMP / V2_PEM;
dxdt_PEMP =  Q_PEM * CPEM - Q_PEM * PEMP / V2_PEM;

double CREG = REGC / V_REG;
dxdt_REGD = -KA_REG * REGD;
dxdt_REGC =  KA_REG * REGD - CL_REG * CREG;

// ---------- PD signals ----------
double BEVnM = CBEV * 1000.0 / 149.0;              // mg/L -> nM
double FFREE = KD_BEV / (KD_BEV + BEVnM);          // free VEGF-A fraction
double ECTX = CCTX / (EC50_CTX + CCTX) * (1.0 - RAS_MUT);
double OCC = CPEM / (KD_PEM + CPEM);               // PD-1 occupancy
double EREG = EMAX_REG * CREG / (EC50_REG + CREG);
double IA = EMAX_BEV * (1.0 - FFREE) + EREG;
if (IA > 0.9) IA = 0.9;

double V = S + R + X + I;
double B = V + K1 + K2;
double gcap = 1.0 - B / KCAP;
if (gcap < 0) gcap = 0;
double g = G0 * (1.0 - IA) * gcap;
double gE = g * (1.0 - PHI_EGFR * ECTX);           // EGFR-dependent clones

double kchem = SENS * (KD_FU * FUE + KD_OX * ADD + KD_SN * SNE);
double AG = (MSI_H > 0.5) ? AG_MSI : AG_MSS;
double kimm = IMM * KI * AG * (TE * (1.0 - SUP * (1.0 - OCC)) - (1.0 - SUP));
if (kimm < 0) kimm = 0;
double kctx = CTXS * KK_CTX * ECTX;

double kS = kchem + kctx + kimm;
double kR = FR_CHEMO * kchem + kctx + kimm;
double kX = FR_CHEMO * kchem + kimm;              // X: EGFR-independent and chemo-resistant
double kI = kchem + kctx;                         // I: not recognised by CD8 cells

double ACQ = MU * kchem * S;                     // drug-induced acquired resistance
dxdt_S = gE * S - kS * S - ACQ;
dxdt_R = gE * R - kR * R + ACQ;
dxdt_X = g  * X - kX * X;
dxdt_I = gE * I - kI * I;
double KILL = kS * S + kR * R + kX * X + kI * I;
dxdt_K1 = KILL - KTR * K1;
dxdt_K2 = KTR * K1 - KTR * K2;

dxdt_TE = KTE * (1.0 + TEXP * AG * OCC) - KTE * TE;

// ---------- markers ----------
double PVt = PVH + PVT * V;
dxdt_VEGFT = PVt - KF_VEGF * FFREE * VEGFT - KC_VEGF * (1.0 - FFREE) * VEGFT;
dxdt_CEA = KCEA * CEA_N + PCEA * V - KCEA * CEA;
// ctDNA: shedding by viable cells + release from cleared (dying) cells,
// the latter expressed per unit of baseline net growth flux
dxdt_CTDNA = PCT * (V + WD * KTR * K2 / G0) - KCT * CTDNA;

// ---------- neuropathy ----------
dxdt_NEURO = KN * COX - KNR * NEURO;

// ---------- neutrophils ----------
double EDRUG = SL_FU * FUE + SL_OX * ADD + SL_SN * SNE;
if (EDRUG > 0.99) EDRUG = 0.99;
dxdt_PROL = KTRN * PROL * (1.0 - EDRUG) * pow(ANC0 / CIRC, GAM) - KTRN * PROL;
dxdt_TR1 = KTRN * (PROL - TR1);
dxdt_TR2 = KTRN * (TR1 - TR2);
dxdt_TR3 = KTRN * (TR2 - TR3);
dxdt_CIRC = KTRN * TR3 - KTRN * CIRC;

$TABLE
double BURDEN = S + R + X + I + K1 + K2;
double SLD = SLD0 * pow(BURDEN, 1.0 / 3.0);
double PCHG = (SLD / SLD0 - 1.0) * 100.0;
double C_FU = FU / V_FU;
double C_PT = OXC / V1_OX;
double C_SN38 = SN38 / V_SN * 1000.0;  // ng/mL
double C_IRI = IRIC / V1_IRI;
double C_BEV = BEVC / V1_BEV;
double C_CTX = CTX / V_CTX;
double C_PEM = PEMC / V1_PEM;
double C_REG = REGC / V_REG;
double FREEVEGF = KD_BEV / (KD_BEV + C_BEV * 1000.0 / 149.0);
double PD1OCC = C_PEM / (KD_PEM + C_PEM);
double EGFRB = C_CTX / (EC50_CTX + C_CTX) * (1.0 - RAS_MUT);
double FRES = (R + X) / (S + R + X + I);
double ANC = CIRC;

$CAPTURE BURDEN SLD PCHG C_FU C_PT C_SN38 C_IRI C_BEV C_CTX C_PEM C_REG
FREEVEGF PD1OCC EGFRB FRES ANC
'

crc_mod <- mcode_cache("crc_v2", crc_code, quiet = TRUE)
crc_mod <- update(crc_mod, atol = 1e-10, rtol = 1e-8, maxsteps = 200000, hmax = 0.25)

## -----------------------------------------------------------------------------
## Regimen builders (time in days, doses in mg). Leucovorin is not modelled:
## its 5-FU modulation is part of the fitted 5-FU kill/myelotoxicity slopes.
## -----------------------------------------------------------------------------
.inf <- function(t, cmt, amt, hours) ev(time = t, cmt = cmt, amt = amt, rate = amt / (hours / 24))

## 5-FU backbone (sLV5FU2/mFOLFOX6): 400 mg/m2 bolus + 2400 mg/m2 over 46 h, q14d
reg_5fu <- function(cycles = 26, bsa = 1.73, start = 0, dose_bolus = 400, dose_inf = 2400) {
  t <- start + 14 * (seq_len(cycles) - 1)
  as.data.frame(c(ev(time = t, cmt = "FU", amt = dose_bolus * bsa),
                  .inf(t, "FU", dose_inf * bsa, 46)))
}
## oxaliplatin 85 mg/m2 over 2 h, q14d (stopped after `cycles`); dosed as Pt
## (x F_PT = 0.491) because the PK compartment is ultrafilterable platinum
reg_ox <- function(cycles = 12, bsa = 1.73, start = 0, dose = 85, fpt = 0.491) {
  t <- start + 14 * (seq_len(cycles) - 1)
  as.data.frame(.inf(t, "OXC", dose * bsa * fpt, 2))
}
## irinotecan 180 mg/m2 over 90 min, q14d
reg_iri <- function(cycles = 26, bsa = 1.73, start = 0, dose = 180) {
  t <- start + 14 * (seq_len(cycles) - 1)
  as.data.frame(.inf(t, "IRIC", dose * bsa, 1.5))
}
## bevacizumab 5 mg/kg over 30 min, q14d
reg_bev <- function(cycles = 26, wt = 70, start = 0, dose = 5) {
  t <- start + 14 * (seq_len(cycles) - 1)
  as.data.frame(.inf(t, "BEVC", dose * wt, 0.5))
}
## cetuximab 400 mg/m2 (2 h) then 250 mg/m2 (1 h) weekly
reg_ctx <- function(weeks = 52, bsa = 1.73, start = 0) {
  t <- start + 7 * (seq_len(weeks) - 1)
  d <- ifelse(seq_len(weeks) == 1, 400, 250) * bsa
  h <- ifelse(seq_len(weeks) == 1, 2, 1)
  data.frame(time = t, cmt = "CTX", amt = d, rate = d / (h / 24), evid = 1)
}
## pembrolizumab 200 mg over 30 min q3w, max 35 doses (KEYNOTE-177)
reg_pem <- function(doses = 35, start = 0) {
  t <- start + 21 * (seq_len(doses) - 1)
  as.data.frame(.inf(t, "PEMC", 200, 0.5))
}
## regorafenib 160 mg once daily, days 1-21 of 28
reg_reg <- function(cycles = 12, start = 0, dose = 160) {
  t <- unlist(lapply(seq_len(cycles) - 1, function(c) start + 28 * c + 0:20))
  data.frame(time = t, cmt = "REGD", amt = dose, evid = 1)
}

.bind <- function(...) {
  l <- Filter(Negate(is.null), list(...))
  d <- bind_rows(lapply(l, function(x) { x <- as.data.frame(x); x$cmt <- as.character(x$cmt); x }))
  if (!"rate" %in% names(d)) d$rate <- 0
  d$rate[is.na(d$rate)] <- 0
  d$evid <- 1
  d$ID <- 1
  d[order(d$time), c("ID", "time", "cmt", "amt", "rate", "evid")]
}

## Named regimens used by the validation script and the Shiny app
crc_regimen <- function(name, bsa = 1.73, wt = 70, horizon = 730, ox_cycles = 52) {
  nc <- ceiling(horizon / 14)
  switch(name,
    "None"             = NULL,
    "5-FU/LV"          = .bind(reg_5fu(nc, bsa)),
    "FOLFOX"           = .bind(reg_5fu(nc, bsa), reg_ox(ox_cycles, bsa)),
    "FOLFIRI"          = .bind(reg_5fu(nc, bsa), reg_iri(nc, bsa)),
    "FOLFOX+BEV"       = .bind(reg_5fu(nc, bsa), reg_ox(ox_cycles, bsa), reg_bev(nc, wt)),
    "FOLFIRI+BEV"      = .bind(reg_5fu(nc, bsa), reg_iri(nc, bsa), reg_bev(nc, wt)),
    "FOLFIRI+CTX"      = .bind(reg_5fu(nc, bsa), reg_iri(nc, bsa), reg_ctx(ceiling(horizon / 7), bsa)),
    "Cetuximab"        = .bind(reg_ctx(ceiling(horizon / 7), bsa)),
    "Bevacizumab"      = .bind(reg_bev(nc, wt)),
    "Pembrolizumab"    = .bind(reg_pem(min(35, ceiling(horizon / 21)))),
    "Regorafenib"      = .bind(reg_reg(ceiling(horizon / 28))),
    stop("unknown regimen: ", name))
}
crc_regimens <- c("None", "5-FU/LV", "FOLFOX", "FOLFIRI", "FOLFOX+BEV", "FOLFIRI+BEV",
                  "FOLFIRI+CTX", "Cetuximab", "Bevacizumab", "Pembrolizumab", "Regorafenib")

## Simulate one patient (named list/vector of parameter overrides)
crc_sim <- function(regimen = "FOLFOX", par = list(), horizon = 730, delta = 1,
                    ox_cycles = 52, mod = crc_mod, add = numeric(0)) {
  bsa <- if (!is.null(par$BSA)) par$BSA else 1.73
  wt  <- if (!is.null(par$WT))  par$WT  else 70
  d <- crc_regimen(regimen, bsa, wt, horizon, ox_cycles)
  m <- if (length(par)) param(mod, par) else mod
  tg <- tgrid(0, horizon, delta, add = add)
  o <- if (is.null(d)) mrgsim(m, tgrid = tg) else mrgsim(m, data = d, tgrid = tg, obsonly = TRUE)
  as.data.frame(o)
}

## -----------------------------------------------------------------------------
## RECIST endpoints from an SLD trajectory: scans every 8 weeks.
##   PD: SLD >= 1.2 x nadir (incl. baseline) and >= +5 mm
##   PR/CR: <= -30 % confirmed at the next scan; CR: burden <= 0.1 % (SLD ~ 0)
## -----------------------------------------------------------------------------
crc_endpoints <- function(time, sld, burden, scan_every = 56, horizon = max(time)) {
  st <- seq(scan_every, horizon, by = scan_every)
  st <- st[st <= max(time)]
  s <- approx(time, sld, st)$y
  b <- approx(time, burden, st)$y
  s0 <- sld[1]
  nad <- s0; pfs <- NA; best <- 0; resp <- "SD"; cr <- FALSE; prog <- FALSE
  for (i in seq_along(st)) {
    if (s[i] >= 1.2 * nad && s[i] - nad >= 5) { pfs <- st[i]; prog <- TRUE; break }
    nad <- min(nad, s[i])
    chg <- s[i] / s0 - 1
    best <- min(best, chg)
    if (i < length(st) && chg <= -0.30 && s[i + 1] / s0 - 1 <= -0.30 &&
        !(s[i + 1] >= 1.2 * nad && s[i + 1] - nad >= 5)) {
      resp <- "PR"
      if (b[i] <= 1e-3 && b[i + 1] <= 1e-3) cr <- TRUE
    }
  }
  if (cr) resp <- "CR"
  if (resp == "SD" && prog && pfs == st[1]) resp <- "PD"
  list(pfs = ifelse(is.na(pfs), Inf, pfs), event = !is.na(pfs), best = best * 100,
       bor = resp, dc8 = !(prog && pfs == st[1]))
}

## -----------------------------------------------------------------------------
## Virtual population. Between-patient variability (log-normal unless noted):
##   G0 (w 0.45), chemo sensitivity SENS (w 0.6), resistant fraction FR0
##   (logit-normal, median `fr0`, w 1.0), SLD0 (w 0.4), ANC0 (w 0.25),
##   myelotoxicity slopes (w 0.35), 5-FU Vmax (w 0.35, Saam 2011 AUC spread),
##   immune-kill multiplier IMM (w 1.1), neuropathy grade-3 threshold
##   (median 1300 mg/m2-equivalent, w 0.5), immune-escape fraction FI0 (w 1.5).
## All omegas are assumptions tuned to response-rate spreads.
## -----------------------------------------------------------------------------
crc_vpop <- function(n = 300, seed = 1, g0 = 0.0102, fr0 = 0.01, sens = 1,
                     msi = 0, ras = 0, wg = 0.45, ws = 0.8, wc = 1.5, wi = 1.1, wf = 1.0, fi0 = 1e-7, wfi = 2.5) {
  set.seed(seed)
  lg <- function(m, w) m * exp(rnorm(n, 0, w))
  fr <- plogis(qlogis(fr0) + rnorm(n, 0, wf))
  data.frame(ID = seq_len(n), G0 = lg(g0, wg), SENS = lg(sens, ws), FR0 = fr,
             SLD0 = pmin(pmax(lg(80, 0.4), 20), 300), ANC0 = lg(4.5, 0.25),
             SLF = lg(1, 0.35), VM_FU = lg(74400, 0.35), IMM = lg(1, wi),
             NT = lg(1300, 0.5), FI0 = pmin(lg(fi0, wfi), 0.05), CTXS = lg(1, wc), MSI_H = msi, RAS_MUT = ras)
}

## Simulate a virtual population on one regimen; returns per-patient endpoints
crc_run_vpop <- function(vp, regimen, horizon = 730, ox_cycles = 52, h0 = NA, gh = NA,
                         seed = 99, par = list()) {
  base <- if (length(par)) param(crc_mod, par) else crc_mod
  bp <- as.list(param(base))
  set.seed(seed)
  u <- runif(nrow(vp))
  res <- vector("list", nrow(vp))
  d <- crc_regimen(regimen, horizon = horizon, ox_cycles = ox_cycles)
  for (i in seq_len(nrow(vp))) {
    p <- vp[i, ]
    pl <- list(G0 = p$G0, SENS = p$SENS, FR0 = p$FR0, SLD0 = p$SLD0, ANC0 = p$ANC0,
               SL_FU = bp$SL_FU * p$SLF, SL_OX = bp$SL_OX * p$SLF,
               SL_SN = bp$SL_SN * p$SLF, VM_FU = p$VM_FU, IMM = p$IMM, CTXS = p$CTXS, FI0 = p$FI0,
               MSI_H = p$MSI_H, RAS_MUT = p$RAS_MUT)
    m <- param(base, pl)
    o <- if (is.null(d)) as.data.frame(mrgsim(m, end = horizon, delta = 1))
         else as.data.frame(mrgsim(m, data = d, end = horizon, delta = 1, obsonly = TRUE))
    e <- crc_endpoints(o$time, o$SLD, o$BURDEN, horizon = horizon)
    os <- NA
    if (!is.na(h0)) {   # death hazard h = h0 * burden^gh (refractory setting)
      H <- cumsum(h0 * pmax(o$BURDEN, 1e-6)^gh)
      k <- which(H >= -log(u[i]))[1]
      os <- if (is.na(k)) Inf else o$time[k]
      if (is.finite(os) && os < e$pfs) { e$pfs <- os; e$event <- TRUE }
    }
    w <- o$time <= 182
    res[[i]] <- data.frame(ID = p$ID, pfs = e$pfs, event = e$event, best = e$best,
      bor = e$bor, dc8 = e$dc8, os = os,
      anc_nadir = min(o$ANC[w]), neuro_g3 = max(o$NEURO[o$time <= min(e$pfs, horizon)]) >= p$NT,
      ctdna_d14 = o$CTDNA[o$time == 14] / o$CTDNA[1],
      cea_d56 = o$CEA[o$time == 56] / o$CEA[1])
  }
  bind_rows(res)
}

## Kaplan-Meier median from (time, event) without extra packages
km_median <- function(t, e) {
  # Kaplan-Meier median; S(t) linearly interpolated between distinct event
  # times (the 8-weekly scan grid otherwise quantises medians to 1.84-month steps)
  t[!is.finite(t)] <- 1e9
  ut <- sort(unique(t[e & t < 1e9]))
  s <- 1; tp <- 0; sp <- 1
  for (u in ut) {
    r <- sum(t >= u); d <- sum(t == u & e)
    s <- s * (1 - d / r)
    if (s <= 0.5) return(tp + (u - tp) * (sp - 0.5) / (sp - s))
    tp <- u; sp <- s
  }
  Inf
}
km_surv <- function(t, e, at) {
  t[!is.finite(t)] <- 1e9
  o <- order(t); t <- t[o]; e <- e[o]; n <- length(t); s <- 1; r <- n
  for (i in seq_len(n)) { if (t[i] > at) break; if (e[i]) s <- s * (1 - 1 / r); r <- r - 1 }
  s
}

## Death hazard for the refractory (no further therapy) setting:
##   h(t) = CRC_H0 * burden(t)^CRC_GH, burden relative to study entry.
## Fitted to CORRECT placebo median OS 5.0 months and the regorafenib HR 0.77.
CRC_H0 <- 0.00025
CRC_GH <- 2
## Refractory (third-line+) virtual population: faster growth, fitted to
## CORRECT placebo disease control (15 %) and PFS 1.7 months
crc_vpop_refractory <- function(n = 300, seed = 7, ras = 0)
  crc_vpop(n, seed = seed, g0 = 0.0154, wg = 0.44, fr0 = 0.5, ras = ras)
