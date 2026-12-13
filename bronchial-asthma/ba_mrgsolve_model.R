## =============================================================================
##  Bronchial asthma (severe, uncontrolled, on ICS/LABA) — QSP model v2.0
##  기관지 천식 QSP 모델 v2.0 (mrgsolve)
##
##  Rebuilt 2026-12-13 in the scheduled validation routine (see ba_validation_report.md).
##  v1 never compiled (every compartment declared in both $CMT and $INIT); its scenario
##  runner could not run (rate = -2 ICS events without a duration, Vd_LABA used before
##  definition), and once patched its untreated patient was not at steady state
##  (blood eosinophils 450 -> 7 /uL, FEV1 58 -> 53 %, exacerbation hazard < 0).
##
##  TIME UNIT: day.   Concentrations: mAbs mg/L (= ug/mL); IgE / omalizumab nM;
##  blood eosinophils cells/uL; FeNO ppb; FEV1 L.  Other disease states are relative
##  to the patient's own baseline on background ICS/LABA (= 1 at baseline).
##
##  27 ODE states
##   PK (16): mepolizumab MEPD/MEPC/MEPP, benralizumab BEND/BENC/BENP,
##            dupilumab DUPD/DUPC/DUPP (linear + Michaelis-Menten target-mediated CL),
##            tezepelumab TEZD/TEZC/TEZP, omalizumab OMD + total omalizumab OT
##            (nM) with total IgE ET (nM) in rapid binding equilibrium (QSS, KD),
##            inhaled corticosteroid exposure ICSX (ug/day fluticasone-propionate eq., K-PD)
##   PD (11): TSLP (epithelial alarmin), TH2 (Th2/ILC2 activity), EOP (bone-marrow
##            eosinophil output), EOB (blood eosinophils), EOT (airway eosinophils),
##            FENO, IGEP (IgE-switched B/plasma-cell output), FCE (mast-cell FcERI),
##            MUC (goblet cell / mucus plugging), FEV1, CUMH (expected exacerbations)
##  Algebraic mediators: IL-5 signal S5 = TH2 (1-OCC_MEP)(1-OCC_BEN); IL-4/IL-13 signal
##  S13 = TH2 (1-OCC_DUP); free TSLP TSf = TSLP (1-OCC_TEZ); free IgE (QSS).
##
##  Exacerbation hazard (events/year) = LAM0 * HR(t), with
##    HR = A * [ fT2 * (1 - mE RE(EOT)) (1 - mI (1-S13)) (1 - mM (1-FCE)) + (1 - fT2) ]
##    A  = 1 - mA (1 - TSf)                          (alarmin route, T2 and non-T2)
##    fT2 = EOS0^2 / (EOS0^2 + E50^2)                (patient's type-2 share of risk)
##    RE(x) = (1+KsE)(1-x)/(KsE+|1-x|)               (saturating in airway eosinophil depletion)
##
##  Parameter tags: [LIT] label / literature value, [FIT Cn] fitted in ba_fit.R to one
##  published number (training population, seed 11), [ASSUMED] structural assumption.
##  Calibration and validation: ba_fit.R, ba_validation.R, ba_calibration.csv.
##  Educational / research model — not for clinical decisions.
## =============================================================================
suppressPackageStartupMessages(library(mrgsolve))

ba_code <- '
$PROB Bronchial asthma QSP v2.0 (time in days)

$PARAM
// ---------------- patient (overridden per virtual patient) ----------------
EOS0 = 300      // baseline blood eosinophils (cells/uL)
FENO0 = 30      // baseline FeNO (ppb)
IGE0 = 200      // baseline total serum IgE (IU/mL)
WT = 75         // body weight (kg)
FEV1P = 3.0     // predicted FEV1 (L)
FEV10 = 1.8     // baseline pre-bronchodilator FEV1 (L)
ICS0 = 1000     // background ICS dose, ug/day fluticasone propionate equivalent
DICS = 1000     // current ICS dose (scenario), same units
LAM0 = 1        // baseline exacerbation rate on background therapy (events/year)
ETAM = 0        // log-normal random effects on clearances
ETAB = 0
ETAD = 0
ETAT = 0
ETAO = 0

// ---------------- PK: mepolizumab [LIT Smith 2011; Nucala label] ----------
KAM = 0.25      // SC absorption (1/d): Tmax 4-8 d
FM = 0.75       // SC bioavailability (label 0.74-0.80)
CLM = 0.22      // clearance (L/d)
V1M = 3.6       // central volume (L)
V2M = 2.6       // peripheral volume (L)
QM = 0.6        // intercompartmental clearance (L/d)
IC50M = 0.45    // [LIT approx, Smith 2011/Pouliquen 2015] conc. for 50% IL-5 neutralisation (mg/L)
// ---------------- PK: benralizumab [LIT Wang 2017 popPK] ------------------
KAB = 0.24
FB = 0.59
CLB = 0.29
V1B = 3.2
V2B = 2.5
QB = 0.75
IC50B = 0.01    // [ASSUMED] IL-5Ra occupancy; complete depletion persists at q8w troughs
// ---------------- PK: dupilumab [LIT Kovalenko 2016; label troughs] ------
KAD = 0.307
FD = 0.643
CLD = 0.1279      // [FIT P1] linear CL tuned to 300 mg q2w trough ~70 mg/L (label)
V1D = 2.74
V2D = 1.6
QD = 0.5
VMD = 1.07      // target-mediated Vmax (mg/L/d)
KMD = 0.01      // Michaelis constant (mg/L)
IC50D = 2.0     // [ASSUMED] conc. for 50% IL-4Ra signalling blockade (mg/L)
// ---------------- PK: tezepelumab [LIT label; Zheng 2024 popPK] -----------
KAT = 0.2
FT = 0.77
CLT = 0.17
V1T = 3.9
V2T = 2.2
QT = 0.6
IC50T = 0.3     // [ASSUMED] free-TSLP 50% (mg/L); PATHWAY 70-280 mg dose-response is flat
// ---------------- PK/binding: omalizumab [LIT label; Hayashi 2007] -------
KAO = 0.35      // SC absorption (1/d): Tmax 7-8 d
FO = 0.62
CLO = 0.024     // L/d per 10 kg  -> 2.4 mL/kg/d
VO = 0.78       // L per 10 kg    -> 78 mL/kg
KD_OI = 1.0     // omalizumab:IgE dissociation constant (nM)
KEL_IGE = 0.28  // free IgE elimination (1/d), t1/2 ~2.5 d
KC_CX = 0.035   // [ASSUMED] omalizumab:IgE complex elimination (1/d), IgG-like (label total t1/2 ~26 d)
// ---------------- inhaled corticosteroid [LIT Masoli 2004] ----------------
KICS = 0.7      // onset/offset of ICS effect (1/d)
ED50ICS = 40    // ug/d FP for half-maximal effect (80-90% of max at 100-250 ug/d)
IMX_TH = 0.4    // max ICS suppression of Th2/ILC2 cytokine output
IMX_TS = 0.3    // max ICS suppression of epithelial TSLP
IMX_NO = 0.7    // max ICS suppression of iNOS (FeNO)
// ---------------- type-2 network [ASSUMED unless tagged] ------------------
KTS = 1.0       // TSLP turnover (1/d)
AF = 0.3        // share of TSLP release driven by airway inflammation (feedback, saturating: max 2x)
KTH = 0.05      // Th2/ILC2 activity turnover (1/d)
AT = 0.5        // TSLP-dependent share of Th2/ILC2 drive
A4 = 0.25       // IL-4-dependent share of Th2 polarisation (STAT6 autocrine, saturating)
// ---------------- eosinophils ----------------------------------------------
KMAT = 0.15     // bone-marrow eosinophil output turnover (1/d)
B5 = 0.0984       // [FIT C1] IL-5-independent eosinopoiesis (MENSA blood eos fall)
KB = 0.67       // blood eosinophil exit (1/d): intravascular t1/2 ~25 h [LIT Farahi 2012]
FRT = 0.5       // share of blood exit into the airway/tissue
AR = 0.6        // IL-4/IL-13 (eotaxin, VCAM-1) dependent share of tissue recruitment
KTT = 0.25      // airway eosinophil turnover (1/d)
FBL = 0.6       // share of airway eosinophils supplied by blood (rest: in situ, Th2-driven)
SIL5 = 0.3      // IL-5 dependent airway eosinophil survival
KADB = 20       // benralizumab ADCC of blood eosinophils at full occupancy (1/d)
KADT = 1.0      // ADCC of airway eosinophils (1/d)
KADP = 0.5      // ADCC of IL-5Ra+ marrow precursors (1/d)
// ---------------- FeNO, IgE, mast cells, mucus, FEV1 ----------------------
KNO = 0.4       // FeNO turnover (1/d)
ANO = 0.6       // IL-13-dependent share of iNOS expression
KP = 0.006      // IgE plasma-cell output turnover (1/d)
AE = 0.9        // IL-4/IL-13-dependent share of IgE class switching
KFC = 0.05      // mast-cell FcERI turnover (1/d)
KFE = 0.3       // free IgE (rel. to baseline) giving half-occupied FcERI
KMU = 0.05      // goblet cell / mucus plug turnover (1/d)
AMU = 0.8       // type-2 (IL-13 + eosinophil) share of mucus plugging
KFV = 0.15      // FEV1 response rate (1/d)
PHI = 0.2849      // [FIT C6] reversible share of lost FEV1 (QUEST)
// ---------------- exacerbation hazard -------------------------------------
E50 = 150       // [ASSUMED] eosinophil count at which half the risk is type-2 (GINA threshold)
KSE = 0.15      // [ASSUMED] saturation of risk in airway eosinophil depletion
ME = 0.7443       // [FIT C2] max risk reduction from airway eosinophil depletion
MI = 0          // [FIT C3] max risk reduction from IL-4/IL-13 blockade (fitted to its bound 0: dupilumab acts via eosinophil recruitment and IgE)
MM = 0.5437       // [FIT C4] max risk reduction from mast-cell FcERI loss
MA = 0.1941       // [FIT C5] max risk reduction from TSLP neutralisation

$CMT MEPD MEPC MEPP BEND BENC BENP DUPD DUPC DUPP TEZD TEZC TEZP OMD OT ET ICSX
TSLP TH2 EOP EOB EOT FENO IGEP FCE MUC FEV1 CUMH

$MAIN
F_MEPD = FM;
F_BEND = FB;
F_DUPD = FD;
F_TEZD = FT;
F_OMD = FO;
double IGEN0 = IGE0 * 0.0127;               // IU/mL -> nM
ET_0 = IGEN0;
ICSX_0 = ICS0;
TSLP_0 = 1;
TH2_0 = 1;
EOP_0 = 1;
EOB_0 = EOS0;
EOT_0 = 1;
FENO_0 = FENO0;
IGEP_0 = 1;
FCE_0 = 1;
MUC_0 = 1;
FEV1_0 = FEV10;
double clm = CLM * exp(ETAM);
double clb = CLB * exp(ETAB);
double cld = CLD * exp(ETAD);
double clt = CLT * exp(ETAT);
double clo = CLO * WT / 10 * exp(ETAO);
double vo = VO * WT / 10;
double E0ICS = ICS0 / (ICS0 + ED50ICS);
double fT2 = EOS0 * EOS0 / (EOS0 * EOS0 + E50 * E50);

$ODE
double CM = MEPC / V1M;
double CB = BENC / V1B;
double CD = DUPC / V1D;
double CT = TEZC / V1T;
double OCM = CM / (CM + IC50M);
double OCB = CB / (CB + IC50B);
double OCD = CD / (CD + IC50D);
double OCT = CT / (CT + IC50T);
// omalizumab : IgE rapid binding (quasi-steady state)
double bb = ET - OT - KD_OI;
double EF = 0.5 * (bb + sqrt(bb * bb + 4 * KD_OI * ET));
double CX = ET - EF;
double OF = OT - CX;
// ICS
double EICS = ICSX / (ICSX + ED50ICS);
double gTH = (1 - IMX_TH * EICS) / (1 - IMX_TH * E0ICS);
double gTS = (1 - IMX_TS * EICS) / (1 - IMX_TS * E0ICS);
double gNO = (1 - IMX_NO * EICS) / (1 - IMX_NO * E0ICS);
// mediators
double TSf = TSLP * (1 - OCT);
double S5 = TH2 * (1 - OCM) * (1 - OCB);
double S13 = TH2 * (1 - OCD);
double RC = (1 - AR) + AR * S13;
double AIF = 0.5 * EOT + 0.5 * S13;
double EFr = EF / IGEN0;
// ---- PK ----
dxdt_MEPD = -KAM * MEPD;
dxdt_MEPC = KAM * MEPD - clm * CM - QM * CM + QM * MEPP / V2M;
dxdt_MEPP = QM * CM - QM * MEPP / V2M;
dxdt_BEND = -KAB * BEND;
dxdt_BENC = KAB * BEND - clb * CB - QB * CB + QB * BENP / V2B;
dxdt_BENP = QB * CB - QB * BENP / V2B;
dxdt_DUPD = -KAD * DUPD;
dxdt_DUPC = KAD * DUPD - cld * CD - VMD * V1D * CD / (KMD + CD) - QD * CD + QD * DUPP / V2D;
dxdt_DUPP = QD * CD - QD * DUPP / V2D;
dxdt_TEZD = -KAT * TEZD;
dxdt_TEZC = KAT * TEZD - clt * CT - QT * CT + QT * TEZP / V2T;
dxdt_TEZP = QT * CT - QT * TEZP / V2T;
dxdt_OMD = -KAO * OMD;
dxdt_OT = KAO * OMD * 6.711 / vo - clo / vo * OF - KC_CX * CX;   // 1 mg/L omalizumab = 6.711 nM
dxdt_ET = KEL_IGE * IGEN0 * IGEP - KEL_IGE * EF - KC_CX * CX;
dxdt_ICSX = KICS * (DICS - ICSX);
// ---- PD ----
dxdt_TSLP = KTS * (gTS * ((1 - AF) + AF * 2 * AIF / (1 + AIF)) - TSLP);
dxdt_TH2 = KTH * (gTH * ((1 - AT - A4) + AT * TSf + A4 * 2 * S13 / (1 + S13)) - TH2);
dxdt_EOP = KMAT * (B5 + (1 - B5) * S5 - EOP) - KADP * OCB * EOP;
dxdt_EOB = KB * EOS0 * EOP - KB * ((1 - FRT) + FRT * RC) * EOB - KADB * OCB * EOB;
dxdt_EOT = KTT * (FBL * (EOB / EOS0) * RC + (1 - FBL) * TH2) - KTT * EOT * (1 + SIL5 * (1 - S5)) - KADT * OCB * EOT;
dxdt_FENO = KNO * (FENO0 * ((1 - ANO) + ANO * S13) * gNO - FENO);
dxdt_IGEP = KP * ((1 - AE) + AE * S13 - IGEP);
dxdt_FCE = KFC * ((EFr / (EFr + KFE)) * (1 + KFE) - FCE);
dxdt_MUC = KMU * ((1 - AMU) + AMU * (0.5 * S13 + 0.5 * EOT) - MUC);
double Q2 = (EOT + MUC + S13 + FCE) / 4.0;   // airway eosinophils, mucus, IL-13 on ASM, mast-cell mediators
double dQ = 1 - (fT2 * Q2 + (1 - fT2));
if (dQ < 0) dQ = dQ / (1 - dQ);           // worsening saturates at the reversible reserve
double FVT = FEV10 + PHI * (FEV1P - FEV10) * dQ;
dxdt_FEV1 = KFV * (FVT - FEV1);
double dE = 1 - EOT;
double RE = (1 + KSE) * dE / (KSE + fabs(dE));
double HR = (1 - MA * (1 - TSf)) * (fT2 * (1 - ME * RE) * (1 - MI * (1 - S13)) * (1 - MM * (1 - FCE)) + (1 - fT2));
dxdt_CUMH = LAM0 * HR / 365.0;

$TABLE
double cM = MEPC / V1M;
double cB = BENC / V1B;
double cD = DUPC / V1D;
double cT = TEZC / V1T;
double b2 = ET - OT - KD_OI;
double ef = 0.5 * (b2 + sqrt(b2 * b2 + 4 * KD_OI * ET));
double tsf = TSLP * (1 - cT / (cT + IC50T));
double s13 = TH2 * (1 - cD / (cD + IC50D));
double s5 = TH2 * (1 - cM / (cM + IC50M)) * (1 - cB / (cB + IC50B));
double de = 1 - EOT;
double re = (1 + KSE) * de / (KSE + fabs(de));
double hr = (1 - MA * (1 - tsf)) * (fT2 * (1 - ME * re) * (1 - MI * (1 - s13)) * (1 - MM * (1 - FCE)) + (1 - fT2));
capture CMEP = cM;
capture CBEN = cB;
capture CDUP = cD;
capture CTEZ = cT;
capture COMA = (OT - (ET - ef)) / 6.711;   // free omalizumab (mg/L)
capture IGE_FREE = ef / 0.0127;            // IU/mL
capture IGE_TOT = ET / 0.0127;             // IU/mL
capture TSLPF = tsf;
capture IL5S = s5;
capture IL13S = s13;
capture HRX = hr;
capture FT2 = fT2;
capture EOS = EOB;
capture FEV1D = FEV1 - FEV10;

'

ba <- mcode("ba_qsp_v2", ba_code, quiet = TRUE)

## -----------------------------------------------------------------------------
##  Fitted values (written by ba_fit.R; see ba_fit_output.txt)
## -----------------------------------------------------------------------------
ba_fit <- list(B5 = 0.0984, ME = 0.7443, MI = 0, MM = 0.5437, MA = 0.1941, PHI = 0.2849, CLD = 0.1279)

## -----------------------------------------------------------------------------
##  Regimens. Doses in mg; times in days. SC doses go to the depot (F applied in model).
## -----------------------------------------------------------------------------
ba_regimens <- data.frame(
  key = c("PBO", "MEPO100", "MEPO75IV", "MEPO250IV", "MEPO750IV", "BENRA_Q8", "BENRA_Q4",
          "DUPI200", "DUPI300", "TEZE210", "TEZE70", "OMAL", "ICS_DOWN", "ICS_WD"),
  label = c("Placebo (ICS/LABA)", "Mepolizumab 100 mg SC q4w", "Mepolizumab 75 mg IV q4w",
            "Mepolizumab 250 mg IV q4w", "Mepolizumab 750 mg IV q4w",
            "Benralizumab 30 mg SC q4w x3 then q8w", "Benralizumab 30 mg SC q4w",
            "Dupilumab 400 mg then 200 mg SC q2w", "Dupilumab 600 mg then 300 mg SC q2w",
            "Tezepelumab 210 mg SC q4w", "Tezepelumab 70 mg SC q4w",
            "Omalizumab SC (label dosing table, IgE x weight)",
            "ICS step-down to 250 ug/d FP", "ICS withdrawal"),
  target = c("-", "IL-5", "IL-5", "IL-5", "IL-5", "IL-5Ra (ADCC)", "IL-5Ra (ADCC)",
             "IL-4Ra", "IL-4Ra", "TSLP", "TSLP", "IgE", "GR", "GR"),
  stringsAsFactors = FALSE)

## omalizumab label rule: 0.016 mg/kg per IU/mL every 4 weeks; <= 300 mg q4w, else q2w (max 375 q2w)
ba_omal_dose <- function(ige, wt) {
  d4 <- 0.016 * wt * ige
  if (d4 <= 300) c(amt = max(75, ceiling(d4 / 75) * 75), ii = 28) else c(amt = min(375, ceiling(d4 / 2 / 75) * 75), ii = 14)
}

## event table for one patient (data frame with ID, time, amt, cmt, evid, ii, addl)
ba_events <- function(key, days = 364, ige = 200, wt = 75) {
  e <- function(cmt, amt, start, ii, n) data.frame(time = start, amt = amt, cmt = cmt, evid = 1, ii = ii,
                                                  addl = max(0, n - 1))
  nq <- function(start, ii) ceiling((days - start) / ii)
  switch(key,
    PBO = NULL, ICS_DOWN = NULL, ICS_WD = NULL,
    MEPO100 = e("MEPD", 100, 0, 28, nq(0, 28)),
    MEPO75IV = e("MEPC", 75, 0, 28, nq(0, 28)),
    MEPO250IV = e("MEPC", 250, 0, 28, nq(0, 28)),
    MEPO750IV = e("MEPC", 750, 0, 28, nq(0, 28)),
    BENRA_Q8 = rbind(e("BEND", 30, 0, 28, 3), if (days > 112) e("BEND", 30, 112, 56, nq(112, 56))),
    BENRA_Q4 = e("BEND", 30, 0, 28, nq(0, 28)),
    DUPI200 = rbind(e("DUPD", 400, 0, 0, 1), e("DUPD", 200, 14, 14, nq(14, 14))),
    DUPI300 = rbind(e("DUPD", 600, 0, 0, 1), e("DUPD", 300, 14, 14, nq(14, 14))),
    TEZE210 = e("TEZD", 210, 0, 28, nq(0, 28)),
    TEZE70 = e("TEZD", 70, 0, 28, nq(0, 28)),
    OMAL = { d <- ba_omal_dose(ige, wt); e("OMD", d[["amt"]], 0, d[["ii"]], nq(0, d[["ii"]])) },
    stop("unknown regimen ", key))
}
ba_ics_dose <- function(key, ics0) switch(key, ICS_DOWN = min(ics0, 250), ICS_WD = 0, ics0)

## -----------------------------------------------------------------------------
##  Virtual trial populations
## -----------------------------------------------------------------------------
ba_trials <- list(
  MENSA     = list(gm = 290, gsd = 2.0, lo = 100, hi = 3000, weeks = 32, ics = 1000, ige_gm = 150),
  DREAM     = list(gm = 250, gsd = 2.3, lo = 30,  hi = 3000, weeks = 52, ics = 1000, ige_gm = 150),
  SIROCCO   = list(gm = 430, gsd = 1.7, lo = 300, hi = 3000, weeks = 48, ics = 1000, ige_gm = 150),
  CALIMA    = list(gm = 430, gsd = 1.7, lo = 300, hi = 3000, weeks = 56, ics = 1000, ige_gm = 150),
  QUEST     = list(gm = 255, gsd = 2.5, lo = 10,  hi = 3000, weeks = 52, ics = 750,  ige_gm = 170),
  NAVIGATOR = list(gm = 250, gsd = 2.4, lo = 10,  hi = 3000, weeks = 52, ics = 1000, ige_gm = 170),
  PATHWAY   = list(gm = 250, gsd = 2.4, lo = 10,  hi = 3000, weeks = 52, ics = 750,  ige_gm = 170),
  INNOVATE  = list(gm = 230, gsd = 2.3, lo = 10,  hi = 3000, weeks = 28, ics = 1000, ige_gm = 180, ige_lo = 30, ige_hi = 700),
  EXTRA     = list(gm = 230, gsd = 2.3, lo = 10,  hi = 3000, weeks = 48, ics = 1000, ige_gm = 180, ige_lo = 30, ige_hi = 700),
  STRATA    = list(gm = 250, gsd = 2.6, lo = 10,  hi = 3000, weeks = 52, ics = 1000, ige_gm = 150)
)

rtrunc_ln <- function(n, gm, gsd, lo, hi) {
  x <- numeric(0)
  while (length(x) < n) { y <- exp(rnorm(2 * n, log(gm), log(gsd))); x <- c(x, y[y >= lo & y <= hi]) }
  x[seq_len(n)]
}
ba_pop <- function(n, trial = "QUEST", seed = 1) {
  s <- ba_trials[[trial]]; set.seed(seed)
  eos <- rtrunc_ln(n, s$gm, s$gsd, s$lo, s$hi)
  ige <- rtrunc_ln(n, s$ige_gm, 2.5, if (is.null(s$ige_lo)) 5 else s$ige_lo, if (is.null(s$ige_hi)) 5000 else s$ige_hi)
  wt <- pmin(pmax(rnorm(n, 76, 15), 45), 140)
  fev1p <- rnorm(n, 3.2, 0.5); fpp <- pmin(pmax(rnorm(n, 0.60, 0.12), 0.30), 0.85)
  data.frame(ID = seq_len(n), EOS0 = eos,
             FENO0 = pmin(pmax(exp(log(28) + 0.4 * log(eos / 250) + rnorm(n, 0, 0.45)), 5), 250),
             IGE0 = ige, WT = wt, FEV1P = fev1p, FEV10 = fev1p * fpp, ICS0 = s$ics, DICS = s$ics, LAM0 = 1,
             ETAM = rnorm(n, 0, 0.3), ETAB = rnorm(n, 0, 0.3), ETAD = rnorm(n, 0, 0.3),
             ETAT = rnorm(n, 0, 0.3), ETAO = rnorm(n, 0, 0.3))
}

ba_params <- function(fit = ba_fit) fit[intersect(names(fit), names(param(ba)))]

## simulate one regimen in a population; returns mrgsolve output data frame
ba_sim <- function(key, pop, days = NULL, delta = 7, fit = ba_fit, extra = list(), tgrid = NULL) {
  if (is.null(days)) days <- 364
  p <- pop; p$DICS <- sapply(seq_len(nrow(p)), function(i) ba_ics_dose(key, p$ICS0[i]))
  ev <- do.call(rbind, lapply(seq_len(nrow(p)), function(i) {
    x <- ba_events(key, days, p$IGE0[i], p$WT[i]); if (is.null(x)) NULL else cbind(ID = p$ID[i], x) }))
  m <- param(ba, modifyList(ba_params(fit), extra))
  tg <- if (is.null(tgrid)) tgrid(0, days, delta) else tgrid
  if (is.null(ev)) out <- mrgsim(m, idata = p, end = days, delta = delta, tgrid = tg, obsonly = TRUE)
  else out <- mrgsim(m, data = ev[order(ev$ID, ev$time), ], idata = p, end = days, delta = delta, tgrid = tg, obsonly = TRUE)
  as.data.frame(out)
}

## trial summary: exacerbation rate ratio vs placebo (paired counterfactual on the same
## patients), FEV1 change vs placebo, biomarker ratios
ba_trial <- function(key, pop, days = NULL, fit = ba_fit, fev1_day = NULL, extra = list(), subset = NULL) {
  if (is.null(days)) days <- 364
  a <- ba_sim(key, pop, days, delta = 7, fit = fit, extra = extra)
  b <- ba_sim("PBO", pop, days, delta = 7, fit = fit, extra = extra)
  ids <- if (is.null(subset)) pop$ID else pop$ID[subset]
  ea <- a[a$time == max(a$time) & a$ID %in% ids, ]; eb <- b[b$time == max(b$time) & b$ID %in% ids, ]
  fd <- if (is.null(fev1_day)) max(a$time) else fev1_day
  fa <- a[a$time == fd & a$ID %in% ids, ]; fb <- b[b$time == fd & b$ID %in% ids, ]
  list(RR = sum(ea$CUMH) / sum(eb$CUMH), dFEV1_mL = 1000 * (mean(fa$FEV1D) - mean(fb$FEV1D)),
       eos_ratio = exp(mean(log(pmax(ea$EOS, 0.1) / pop$EOS0[match(ea$ID, pop$ID)]))),
       a = a, b = b)
}

## single typical patient run (for Shiny and quick checks)
ba_typical <- function() data.frame(ID = 1, EOS0 = 350, FENO0 = 35, IGE0 = 200, WT = 75, FEV1P = 3.2,
                                    FEV10 = 1.9, ICS0 = 1000, DICS = 1000, LAM0 = 2, ETAM = 0, ETAB = 0,
                                    ETAD = 0, ETAT = 0, ETAO = 0)
ba_run <- function(key, patient = ba_typical(), days = 364, delta = 1, fit = ba_fit, extra = list())
  ba_sim(key, patient, days, delta, fit, extra)

if (sys.nframe() == 0) {
  pt <- ba_typical()
  for (k in ba_regimens$key) {
    o <- ba_run(k, pt, 364, 7); z <- o[nrow(o), ]
    cat(sprintf("%-10s eos %6.0f  FeNO %5.1f  freeIgE %6.1f  FEV1 %+5.0f mL  HR %.2f  events/yr %.2f\n",
                k, z$EOS, z$FENO, z$IGE_FREE, 1000 * z$FEV1D, z$HRX, z$CUMH))
  }
}
