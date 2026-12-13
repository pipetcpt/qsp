## =============================================================================
##  blca_mrgsolve_model.R — Bladder cancer (urothelial carcinoma) QSP model, v2.0
##
##  Rebuilt 2026-12-13 by the scheduled validation routine (see
##  blca_validation_report.md). v1 never compiled (14 compartments listed in
##  $CAPTURE). Once patched it had no usable dynamics: untreated SLD grew from
##  55 mm to 1.7e46 mm in a year (SLD driven by an exponential of tumour
##  "cells"), erdafitinib drove every FGFR patient to a single tumour cell
##  (a 100 % cure, not the 40 % ORR it claimed), BCG / GC / enfortumab vedotin
##  returned NaN (pow() of a negative amount), pembrolizumab clearance was
##  entered per hour (25x the published 0.22 L/day), erdafitinib had no volume
##  (mg read as ug/mL) and the "calibration" table was typed in, not computed.
##
##  Time unit: DAY. Concentrations: antibodies and ADC ug/mL (= mg/L), MMAE and
##  erdafitinib ng/mL, chemotherapy mg/L. Tumour size is modelled directly as
##  the RECIST sum of longest diameters (SLD, mm), as in the Claret / Stein
##  tumour-growth-inhibition (TGI) framework, so ORR, PFS and OS are read off
##  the same scale the trials used.
##
##  Structure (39 ODE states)
##   A. PK (15): cisplatin (unbound Pt), gemcitabine, carboplatin (CL = GFR+25,
##      Calvert), docetaxel (2L chemotherapy proxy), pembrolizumab 2-cmt,
##      atezolizumab 2-cmt, avelumab 2-cmt, erdafitinib oral 1-cmt, enfortumab
##      vedotin ADC 2-cmt -> free MMAE.
##   B. Metastatic tumour (3): chemo/ADC/FGFRi-sensitive cells TS,
##      cross-resistant cells TR, killed-but-not-yet-cleared tumour TD
##      (SLD = TS + TR + TD; TD clears with t1/2 ~10 d, which delays shrinkage).
##   C. Tumour immunity (6): tumour-infiltrating effector CD8 (TEFF), IFN-g,
##      PD-L1 (IFN-g-inducible), Treg, MDSC (depleted by gemcitabine), and
##      excess tumour antigen from drug-induced (immunogenic) cell death (ANT).
##      Effector support scales with tumour antigen load (AGF), so immune
##      control of a shrinking tumour settles into equilibrium (durable PR).
##      PD-1 signal S = PDL1*(1-RO_PD1)*(1-RO_PDL1); effector activity
##      act = 1 - thMax*S/(S+KS). Immune kill kim = KIMM*A^NI/(A50^NI+A^NI), A = TEFF*act
##      (switch-like: checkpoint blockade helps inflamed tumours, not others).
##      Untreated net growth equals KG exactly: KG is the observable net rate
##      (gross proliferation minus homeostatic loss, including the untreated
##      immune kill kim0); only immune kill above kim0 shrinks the tumour and
##      passes through TD.
##   D. Biomarkers / toxicity (7): ctDNA (relative), serum phosphate
##      (erdafitinib FGF23 axis), Friberg 5-compartment neutrophil chain.
##   E. Event hazards (2): cumulative death hazard
##      CHAZ' = LAM0*FRAIL*(viable SLD/50)^BETA and new-lesion hazard
##      CNL' = LAMNL*(viable SLD/50)^BNL.
##   F. NMIBC / intravesical BCG module (6, independent of B-E): BCG in the
##      bladder lumen, urothelium-attached BCG, local innate inflammation
##      (IL-8 index), BCG-trained Th1 memory, and cumulative recurrence hazard
##      HREC' = HR0*FIELD*exp(-QTH*TH1) with a decaying field risk (FIELD).
##
##  With no drug and growth switched off (KG = 0, BCG absent) every state is
##  constant: the initial immune state is solved in $MAIN by fixed-point
##  iteration (check S1 in blca_validation.R).
##
##  Calibration (every number and source: blca_validation.R, blca_calibration.csv)
##   fitted  (bisection on a 300-patient virtual population, seed 7; the
##            validation script re-checks them on a different seed, 2026):
##             kGEM  <- Stadler 1997 single-agent gemcitabine ORR 28 %
##             kCIS  <- von der Maase 2000 GC ORR 49 %
##             LAM0  <- von der Maase 2000 GC median OS 13.8 mo
##             kCARB <- EORTC 30986 gem-carbo confirmed ORR 36 %
##             frail_mult["1L_inel"] <- EORTC 30986 gem-carbo median OS 9.3 mo
##             kDOC  <- KEYNOTE-045 chemotherapy ORR 11.4 %
##             frail_mult["2L"] <- KEYNOTE-045 chemotherapy median OS 7.4 mo
##             frail_mult["3L"] <- EV-301 chemotherapy median OS 8.97 mo
##             KIMM  <- KEYNOTE-045 pembrolizumab ORR 21.1 %
##             KEV   <- EV-301 enfortumab vedotin ORR 40.6 %
##             KERD  <- BLC2001 erdafitinib ORR 40 %
##             slGEM <- von der Maase 2000 grade 3/4 neutropenia 71 %
##             EPH, EC50PH <- Dosne 2022 day-14 phosphate 5.65 mg/dL and
##                      "doubling free concentration -> 1.8x phosphate rise"
##             HR0   <- EORTC risk tables high-risk 1-y recurrence 61 % (no BCG)
##             QTH   <- SWOG 8507 induction-only median RFS 35.7 mo
##   structural choices made during validation (not fitted to one number):
##             immune-kill switch (NI = 5, A50) and antigen-limited effector
##             support (TE50 = 60 mm), chosen so that checkpoint blockade gives
##             OS benefit with little PFS benefit (KEYNOTE-045) and modest
##             maintenance benefit (JAVELIN); KG median 0.004/d; LAMNL.
##   held out: everything else (ORR in IMvigor210 cohorts 1/2, KEYNOTE-052,
##             IMvigor211, EV-302; OS/PFS hazard ratios of KEYNOTE-045,
##             IMvigor211, EV-301, THOR, JAVELIN Bladder 100, EV-302; medians;
##             SWOG 8507 maintenance median RFS 76.8 mo; PK).
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
})

blca_code <- '
$PROB Bladder cancer (urothelial carcinoma) QSP model v2.0 - time in days

$PARAM
// ---------------- patient (virtual-population) parameters ----------------
SLD0  = 65     // baseline sum of longest diameters (mm)
KG    = 0.004  // net untreated growth rate (1/d); doubling ~173 d (assumption, TGI range)
FR0   = 0.08   // initial cross-resistant fraction (chemo/ADC/FGFRi)
IMM   = 1.0    // immune infiltration index (1 = typical; <0.3 desert)
PDL1B = 1.0    // constitutive tumour/immune-cell PD-L1 index
FGFR  = 0      // 1 = FGFR2/3 alteration (erdafitinib-sensitive)
NEC   = 1.0    // Nectin-4 expression (relative)
SCH   = 1.0    // chemotherapy sensitivity multiplier
FRAIL = 1.0    // prognostic frailty multiplier on the death hazard
SNEU  = 1.0    // marrow sensitivity multiplier (neutropenia)
BSA   = 1.9    // m2
WT    = 75     // kg
GFR   = 75     // mL/min (creatinine clearance; carboplatin CL = GFR + 25)

// ---------------- PK ----------------
VCIS  = 40     // L, unbound platinum (assumption; t1/2 ~0.5 h)
KCIS  = 33.3   // 1/d
VGEM  = 95     // L (50 L/m2, label)
CLGEM = 1440   // L/d (60 L/h; t1/2 ~1.1 h, label 42-94 min)
VCARB = 16     // L
VDOC  = 100    // L, 1-cmt approximation
CLDOC = 1000   // L/d (21-22 L/h/m2 x 1.9 m2; Bruno 1996)
CLPEM = 0.22   // L/d   Ahamadi 2017
VPEM1 = 3.48   // L
QPEM  = 0.795  // L/d
VPEM2 = 4.06   // L
CLATZ = 0.200  // L/d   Stroh 2017 (Vss 6.91 L, t1/2 27 d)
VATZ1 = 3.28
QATZ  = 0.546
VATZ2 = 3.63
CLAVE = 0.59   // L/d   avelumab label (t1/2 6.1 d, Vss 4.72 L)
VAVE1 = 3.2
QAVE  = 0.80
VAVE2 = 1.52
KAERD = 24     // 1/d (tmax ~2.5 h)
CLERD = 6.96   // L/d  CL/F from label AUC24 29,268 ng.h/mL at 8 mg
VERD  = 29     // L    (t1/2 ~58 h)
CLEV  = 2.64   // L/d   enfortumab vedotin ADC CL 0.11 L/h (label)
VEV1  = 3.1    // L     (Cmax 28 ug/mL after 1.25 mg/kg)
QEV   = 10     // L/d (fast distribution; terminal t1/2 ~3.6-3.9 d)
VEV2  = 9.7    // L     (Vss 12.8 L)
FMMAE = 0.018  // MMAE mass fraction of ADC (DAR ~3.8)
FMREL = 0.90   // fraction of ADC catabolism releasing free MMAE
CLMM  = 50.6   // L/d   MMAE CL 2.11 L/h (label)
VMM   = 50     // L     (assumption; tuned to MMAE Cmax ~5 ng/mL)

// ---------------- receptor occupancy ----------------
FTUM  = 0.15   // tumour interstitial / plasma antibody ratio (assumption)
EC50RO = 0.05  // ug/mL, half-max PD-1 / PD-L1 occupancy (~Kd: pembrolizumab 29 pM, atezolizumab 0.4 nM)

// ---------------- tumour kill ----------------
kCIS  = 2.00    // cisplatin kill per mg/L unbound Pt per day (fitted)
kGEM  = 0.0312   // gemcitabine kill per mg/L per day (fitted)
kCARB = 0.0404  // carboplatin kill per mg/L per day (fitted)
kDOC  = 0.778    // docetaxel kill per mg/L per day (fitted)
KEV   = 0.0518  // max ADC kill rate (1/d) (fitted)
EC50EV = 5.0   // ug/mL ADC
KERD  = 0.0293  // max erdafitinib kill rate (1/d) (fitted)
EC50ERD = 400  // ng/mL total
HERD  = 2.0
KCLR  = 0.07   // 1/d clearance of killed tumour (t1/2 ~10 d)
TMAX  = 600    // mm, size cap (logistic)

// ---------------- immunity ----------------
KIMM  = 0.0211   // max immune kill rate (1/d) (fitted)
A50   = 1.5    // effector activity at half-max kill (assumption)
NI    = 5.0    // steepness of the immune kill switch (inflamed vs non-inflamed)
TE50  = 60     // mm viable SLD at half-max antigen-driven effector support
kT    = 0.07   // 1/d effector turnover / expansion
gR    = 2.0    // proliferative rescue of effectors by activity
gA    = 1.5    // priming gain from immunogenic-cell-death antigen
kA    = 0.14   // 1/d antigen clearance
yA    = 1.0    // antigen yield per unit killed SLD (per SLD0)
wC    = 0.3    // ICD weight, platinum/gemcitabine/docetaxel
wEV   = 1.0    // ICD weight, MMAE (Muller 2014)
wE    = 0.1    // ICD weight, FGFR inhibition
kI    = 2.0    // 1/d IFN-g turnover
aI    = 2.0    // IFN-g induction of PD-L1
kP    = 0.5    // 1/d PD-L1 turnover
thMax = 0.85   // max PD-1-mediated suppression of effector function
KS    = 2.0    // PD-1 signal at half-max suppression
kR    = 0.05   // 1/d Treg turnover
bT    = 1.0    // tumour-driven Treg recruitment
kM    = 0.10   // 1/d MDSC turnover
bM    = 2.0    // tumour-driven MDSC expansion
T50   = 100    // mm SLD for half-max Treg/MDSC drive
sT    = 0.3    // suppression per Treg unit
sM    = 0.3    // suppression per MDSC unit
kGM   = 3.0    // MDSC kill per mg/L gemcitabine per day (Suzuki 2005, assumption)

// ---------------- biomarkers / toxicity ----------------
KCT   = 8.0    // 1/d ctDNA clearance (t1/2 ~2 h)
PHID  = 2.0    // relative ctDNA shedding of dying tumour
PH0   = 3.5    // mg/dL baseline phosphate
KPH   = 0.5    // 1/d
EPH   = 5.9    // max fractional phosphate rise (fitted: day-14 5.65 mg/dL)
EC50PH = 9200  // ng/mL total; from doubling free conc -> 1.8x rise (Dosne 2022)
ANC0  = 4.5    // 1e9/L
MTT   = 5.2    // d (Friberg 2002, ~125 h)
GAM   = 0.17   // feedback exponent (Friberg 2002)
slGEM = 1.27   // per mg/L gemcitabine (fitted: GC grade 3/4 neutropenia 71 %)
slCIS = 0.0    // per mg/L unbound Pt (absorbed into slGEM)
slCARB = 0.035 // per mg/L carboplatin (assumption, scaled to slGEM)
slDOC = 2.0    // per mg/L docetaxel (assumption)

// ---------------- event hazards ----------------
LAM0  = 0.00136 // 1/d death hazard at 50 mm viable SLD (fitted)
BETA  = 1.0
LAMNL = 0.0002 // 1/d new-lesion hazard at 50 mm viable SLD (assumption; PFS is SLD-driven)
BNL   = 1.0

// ---------------- NMIBC / BCG ----------------
KVOID = 12     // 1/d loss of instilled BCG (2-h dwell then voiding)
KATT  = 1.0    // 1/d attachment/internalisation from lumen
KW    = 0.25   // 1/d clearance of attached BCG
KINF  = 1.0    // 1/d decay of local inflammation
KTH   = 0.5    // 1/d Th1 priming per unit inflammation (scale: TH1 ~1 after induction)
KTHD  = 0.002  // 1/d waning of BCG-trained Th1 memory (t1/2 ~1 y, assumption)
BOOST = 1.0    // anamnestic amplification of inflammation by Th1 memory
HR0   = 0.00258 // 1/d recurrence hazard, no BCG (fitted: EORTC high-risk 1-y 61 %)
KF    = 0      // 1/d decay of field risk (0: constant; see report)
QTH   = 3.10   // Th1 protection exponent (fitted: SWOG 8507 induction RFS 35.7 mo)

$CMT
CIS GEM CARB DOC
PEMC PEMP ATZC ATZP AVEC AVEP
ERDG ERDC EVC EVP MMAE
TS TR TD
TEFF IFNG PDL1 TREG MDSC ANT
CTD PHOS PROL TR1 TR2 TR3 ANC
CHAZ CNL
BCGL BCGW INFL TH1 FIELD HREC

$GLOBAL
double blca_act(double pdl1, double ro1, double ro2, double th, double ks) {
  double s = pdl1 * (1.0 - ro1) * (1.0 - ro2);
  return 1.0 - th * s / (s + ks);
}

$MAIN
// ---- initial immune state: fixed point of the untreated system ----
double TT0   = SLD0;
double TREG0 = 1.0 + bT * TT0 / (TT0 + T50);
double MDSC0 = 1.0 + bM * TT0 / (TT0 + T50);
double SUPP0 = 1.0 + sT * TREG0 + sM * MDSC0;
double act0 = 0.5;
double teff0 = IMM;
double ifn0 = 0;
double pdl0 = PDL1B;
for (int it = 0; it < 200; ++it) {
  teff0 = IMM * (1.0 + gR * act0) / SUPP0;
  ifn0  = teff0 * act0;
  pdl0  = PDL1B * (1.0 + aI * ifn0);
  act0  = blca_act(pdl0, 0.0, 0.0, thMax, KS);
}
double A0   = teff0 * act0;
double kim0 = KIMM * pow(A0, NI) / (pow(A50, NI) + pow(A0, NI));

TS_0    = SLD0 * (1.0 - FR0);
TR_0    = SLD0 * FR0;
TEFF_0  = teff0;
IFNG_0  = ifn0;
PDL1_0  = pdl0;
TREG_0  = TREG0;
MDSC_0  = MDSC0;
CTD_0   = 1.0;
PHOS_0  = PH0;
PROL_0  = ANC0; TR1_0 = ANC0; TR2_0 = ANC0; TR3_0 = ANC0; ANC_0 = ANC0;
FIELD_0 = 1.0;

double KTR = 4.0 / MTT;

$ODE
// ================= A. PK =================
double CCIS  = CIS / VCIS;                 // mg/L unbound Pt
double CGEM  = GEM / VGEM;                 // mg/L
double CLCARB = (GFR + 25.0) * 1.44;       // mL/min -> L/d
double CCARB = CARB / VCARB;
double CDOC  = DOC / VDOC;
double CPEM  = PEMC / VPEM1;               // ug/mL
double CATZ  = ATZC / VATZ1;
double CAVE  = AVEC / VAVE1;
double CERD  = ERDC / VERD * 1000.0;       // ng/mL
double CEV   = EVC / VEV1;                 // ug/mL
double CMMAE = MMAE / VMM * 1000.0;        // ng/mL

dxdt_CIS  = -KCIS * CIS;
dxdt_GEM  = -CLGEM / VGEM * GEM;
dxdt_CARB = -CLCARB / VCARB * CARB;
dxdt_DOC  = -CLDOC / VDOC * DOC;
dxdt_PEMC = -(CLPEM + QPEM) / VPEM1 * PEMC + QPEM / VPEM2 * PEMP;
dxdt_PEMP =  QPEM / VPEM1 * PEMC - QPEM / VPEM2 * PEMP;
dxdt_ATZC = -(CLATZ + QATZ) / VATZ1 * ATZC + QATZ / VATZ2 * ATZP;
dxdt_ATZP =  QATZ / VATZ1 * ATZC - QATZ / VATZ2 * ATZP;
dxdt_AVEC = -(CLAVE + QAVE) / VAVE1 * AVEC + QAVE / VAVE2 * AVEP;
dxdt_AVEP =  QAVE / VAVE1 * AVEC - QAVE / VAVE2 * AVEP;
dxdt_ERDG = -KAERD * ERDG;
dxdt_ERDC =  KAERD * ERDG - CLERD / VERD * ERDC;
dxdt_EVC  = -(CLEV + QEV) / VEV1 * EVC + QEV / VEV2 * EVP;
dxdt_EVP  =  QEV / VEV1 * EVC - QEV / VEV2 * EVP;
dxdt_MMAE =  FMREL * FMMAE * CLEV / VEV1 * EVC - CLMM / VMM * MMAE;

// ================= receptor occupancy =================
double cP = CPEM * FTUM;
double cA = CATZ * FTUM;
double cV = CAVE * FTUM;
double RO1 = cP / (cP + EC50RO);                               // PD-1
double RO2a = cA / (cA + EC50RO);
double RO2v = cV / (cV + EC50RO);
double RO2 = 1.0 - (1.0 - RO2a) * (1.0 - RO2v);                // PD-L1

// ================= B/C. tumour and immunity =================
double TTv  = TS + TR;                       // viable SLD
double SLD  = TS + TR + TD;
double G    = (1.0 - SLD / TMAX) / (1.0 - SLD0 / TMAX);   // = 1 at baseline size
double act  = blca_act(PDL1, RO1, RO2, thMax, KS);
double Aeff = TEFF * act;
double kim  = KIMM * pow(Aeff, NI) / (pow(A50, NI) + pow(Aeff, NI));

double kchemo = SCH * (kCIS * CCIS + kGEM * CGEM + kCARB * CCARB + kDOC * CDOC);
double kev    = KEV * NEC * CEV / (CEV + EC50EV);
double kerd   = FGFR * KERD * pow(CERD, HERD) / (pow(EC50ERD, HERD) + pow(CERD, HERD));
double drugk  = (kchemo + kev + kerd) * TS;
double icd    = (wC * kchemo + wEV * kev + wE * kerd) * TS;

double dkim = kim - kim0;                  // immune kill above the untreated level
dxdt_TS = KG * TS * G - drugk - dkim * TS;
dxdt_TR = KG * TR * G - dkim * TR;
dxdt_TD = drugk + (dkim > 0 ? dkim : 0.0) * TTv - KCLR * TD;

double SUPP = 1.0 + sT * TREG + sM * MDSC;
double AGF = (TTv / (TTv + TE50)) / (SLD0 / (SLD0 + TE50));   // antigen load, 1 at baseline
dxdt_TEFF = kT * (IMM * AGF * (1.0 + gA * ANT) * (1.0 + gR * act) / SUPP - TEFF);
dxdt_IFNG = kI * (TEFF * act - IFNG);
dxdt_PDL1 = kP * (PDL1B * (1.0 + aI * IFNG) - PDL1);
dxdt_TREG = kR * (1.0 + bT * TTv / (TTv + T50) - TREG);
dxdt_MDSC = kM * (1.0 + bM * TTv / (TTv + T50) - MDSC) - kGM * CGEM * MDSC;
dxdt_ANT  = yA * icd / SLD0 - kA * ANT;

// ================= D. biomarkers and toxicity =================
dxdt_CTD  = KCT * ((TTv + PHID * TD) / SLD0 - CTD);
dxdt_PHOS = KPH * (PH0 * (1.0 + EPH * CERD / (CERD + EC50PH)) - PHOS);
double EDRUG = SNEU * (slGEM * CGEM + slCIS * CCIS + slCARB * CCARB + slDOC * CDOC);
double FB = pow(ANC0 / (ANC > 1e-6 ? ANC : 1e-6), GAM);
dxdt_PROL = KTR * PROL * (1.0 - EDRUG) * FB - KTR * PROL;
dxdt_TR1  = KTR * (PROL - TR1);
dxdt_TR2  = KTR * (TR1 - TR2);
dxdt_TR3  = KTR * (TR2 - TR3);
dxdt_ANC  = KTR * (TR3 - ANC);

// ================= E. event hazards =================
double vsz = TTv > 0 ? TTv / 50.0 : 0.0;
dxdt_CHAZ = LAM0 * FRAIL * pow(vsz, BETA);
dxdt_CNL  = LAMNL * pow(vsz, BNL);

// ================= F. NMIBC / BCG =================
dxdt_BCGL  = -(KVOID + KATT) * BCGL;
dxdt_BCGW  =  KATT * BCGL - KW * BCGW;
dxdt_INFL  =  BCGW * (1.0 + BOOST * TH1) - KINF * INFL;
dxdt_TH1   =  KTH * INFL - KTHD * TH1;
dxdt_FIELD = -KF * FIELD;
dxdt_HREC  =  HR0 * FIELD * exp(-QTH * TH1);

$TABLE
double SLDm   = TS + TR + TD;
double SLDchg = 100.0 * (SLDm / SLD0 - 1.0);
double C_PEM = CPEM;
double C_ATZ = CATZ;
double C_AVE = CAVE;
double C_ERD = CERD;
double C_EV = CEV;
double C_MMAE = CMMAE;
double C_CIS = CCIS;
double C_GEM = CGEM;
double C_CARB = CCARB;
double C_DOC = CDOC;
double RO_PD1 = RO1;
double RO_PDL1 = RO2;
double ACT = act;
double KILL_IMM = kim;
double SURV = exp(-CHAZ);
double PREC = 1.0 - exp(-HREC);
double IL8  = INFL;

$CAPTURE
SLDm SLDchg C_PEM C_ATZ C_AVE C_ERD C_EV C_MMAE C_CIS C_GEM C_CARB C_DOC
RO_PD1 RO_PDL1 ACT KILL_IMM SURV PREC IL8
'

blca <- mcode_cache("blca_v2", blca_code, quiet = TRUE)

## -----------------------------------------------------------------------------
##  Dosing helpers (time in days; amounts in mg; BCG in instillation units)
## -----------------------------------------------------------------------------
.d <- function(cmt, amt, times, ID = NULL) {
  if (!length(times)) return(NULL)
  x <- data.frame(time = times, cmt = cmt, amt = amt, evid = 1)
  x
}
## cycles: number of cycles (Inf = until stop); stop = last day allowed
.cyc <- function(days_in_cycle, len, cycles, start = 0, stop = 1825) {
  n <- if (is.finite(cycles)) cycles else ceiling(stop / len) + 1
  t <- as.vector(outer(days_in_cycle - 1, start + (0:(n - 1)) * len, "+"))
  t[t <= stop]
}
dose_gc_vdm   <- function(bsa = 1.9, cycles = 6, start = 0, stop = 1825)   # von der Maase q28
  rbind(.d("GEM", 1000 * bsa, .cyc(c(1, 8, 15), 28, cycles, start, stop)),
        .d("CIS", 70 * bsa,   .cyc(2, 28, cycles, start, stop)))
dose_gc_q21   <- function(bsa = 1.9, cycles = 6, start = 0, stop = 1825)   # EV-302 / EORTC style
  rbind(.d("GEM", 1000 * bsa, .cyc(c(1, 8), 21, cycles, start, stop)),
        .d("CIS", 70 * bsa,   .cyc(1, 21, cycles, start, stop)))
dose_gcarbo   <- function(bsa = 1.9, gfr = 45, auc = 4.5, cycles = 6, start = 0, stop = 1825)
  rbind(.d("GEM",  1000 * bsa,      .cyc(c(1, 8), 21, cycles, start, stop)),
        .d("CARB", auc * (gfr + 25), .cyc(1, 21, cycles, start, stop)))
dose_doc      <- function(bsa = 1.9, cycles = Inf, start = 0, stop = 1825)
  .d("DOC", 75 * bsa, .cyc(1, 21, cycles, start, stop))
dose_pembro   <- function(cycles = 35, start = 0, stop = 1825)
  .d("PEMC", 200, .cyc(1, 21, cycles, start, stop))
dose_atezo    <- function(cycles = Inf, start = 0, stop = 1825)
  .d("ATZC", 1200, .cyc(1, 21, cycles, start, stop))
dose_avelumab <- function(cycles = Inf, start = 0, stop = 1825)
  .d("AVEC", 800, .cyc(1, 14, cycles, start, stop))
dose_erda     <- function(mg = 8, start = 0, stop = 1825)
  .d("ERDG", mg, seq(start, stop, by = 1))
dose_ev       <- function(wt = 75, days = c(1, 8, 15), len = 28, cycles = Inf,
                          start = 0, stop = 1825)
  .d("EVC", 1.25 * min(wt, 100), .cyc(days, len, cycles, start, stop))
dose_bcg      <- function(maintenance = FALSE, stop = 3650) {
  t <- (0:5) * 7
  if (maintenance) {                       # SWOG 8507: 3 weekly at 3, 6, 12, 18, 24, 30, 36 mo
    for (m in c(3, 6, 12, 18, 24, 30, 36)) t <- c(t, m * 30.44 + c(0, 7, 14))
  }
  .d("BCGL", 1, t[t <= stop])
}

## -----------------------------------------------------------------------------
##  Regimens: name -> function(patient row, stop) giving a dose data frame
## -----------------------------------------------------------------------------
blca_regimens <- list(
  none        = function(p, stop) NULL,
  gc          = function(p, stop) dose_gc_vdm(p$BSA, stop = stop),
  gem         = function(p, stop) .d("GEM", 1200 * p$BSA, .cyc(c(1, 8, 15), 28, Inf, 0, stop)),
  gc_q21      = function(p, stop) dose_gc_q21(p$BSA, stop = stop),
  gcarbo      = function(p, stop) dose_gcarbo(p$BSA, p$GFR, stop = stop),
  platinum_q21 = function(p, stop) if (p$GFR >= 60) dose_gc_q21(p$BSA, stop = stop) else
                                     dose_gcarbo(p$BSA, p$GFR, stop = stop),
  docetaxel   = function(p, stop) dose_doc(p$BSA, stop = stop),
  pembro      = function(p, stop) dose_pembro(stop = stop),
  atezo       = function(p, stop) dose_atezo(stop = stop),
  avelumab    = function(p, stop) dose_avelumab(stop = stop),
  erda        = function(p, stop) dose_erda(8, stop = stop),
  ev          = function(p, stop) dose_ev(p$WT, stop = stop),
  ev_pembro   = function(p, stop) rbind(dose_ev(p$WT, days = c(1, 8), len = 21, stop = stop),
                                        dose_pembro(stop = stop))
)
blca_regimen_labels <- c(
  none = "Untreated (best supportive care)",
  gc = "Gemcitabine + cisplatin (q28d x6)",
  gem = "Gemcitabine 1200 mg/m2 d1,8,15 q28d",
  gc_q21 = "Gemcitabine + cisplatin (q21d x6)",
  gcarbo = "Gemcitabine + carboplatin AUC 4.5 (q21d x6)",
  platinum_q21 = "Gem + cis (CrCl >= 60) or carbo (q21d x6)",
  docetaxel = "Docetaxel 75 mg/m2 q3w (2L chemotherapy proxy)",
  pembro = "Pembrolizumab 200 mg q3w",
  atezo = "Atezolizumab 1200 mg q3w",
  avelumab = "Avelumab 800 mg q2w",
  erda = "Erdafitinib 8 mg QD",
  ev = "Enfortumab vedotin 1.25 mg/kg d1,8,15 q28d",
  ev_pembro = "Enfortumab vedotin d1,8 + pembrolizumab q3w")

## -----------------------------------------------------------------------------
##  Virtual populations
##   setting: "1L"      cisplatin-eligible, untreated
##            "1L_inel" cisplatin-ineligible (frailer, CrCl 30-60)
##            "2L"      progressed after platinum
##            "3L"      progressed after platinum and PD-(L)1 inhibitor
## -----------------------------------------------------------------------------
blca_pop_pars <- list(
  sld_med = 65, sld_sd = 0.5, kg_med = 0.004, kg_sd = 0.7,
  imm_sd = 0.9, pdl_sd = 0.6, nec_sd = 0.3, sch_sd = 0.6, frail_sd = 0.5,
  fr_med = c("1L" = 0.08, "1L_inel" = 0.08, "2L" = 0.30, "3L" = 0.30), fr_sd = 1.2,
  imm_shift = c("1L" = 1, "1L_inel" = 1, "2L" = 1, "3L" = 0.6),
  frail_mult = c("1L" = 1, "1L_inel" = 1.65, "2L" = 1.48, "3L" = 1.08),
  fgfr_imm = 0.6, p_fgfr = 0.2, sneu_sd = 0.4)

blca_population <- function(n = 400, setting = "1L", fgfr = NA, seed = 1,
                            pp = blca_pop_pars) {
  set.seed(seed)
  z <- function() rnorm(n)
  fg <- if (is.na(fgfr)) as.numeric(runif(n) < pp$p_fgfr) else rep(fgfr, n)
  lfr <- qlogis(pp$fr_med[[setting]]) + pp$fr_sd * z()
  data.frame(
    ID    = seq_len(n),
    SLD0  = pmin(pmax(pp$sld_med * exp(pp$sld_sd * z()), 15), 250),
    KG    = pp$kg_med * exp(pp$kg_sd * z()),
    FR0   = plogis(lfr),
    IMM   = pp$imm_shift[[setting]] * ifelse(fg == 1, pp$fgfr_imm, 1) * exp(pp$imm_sd * z() - pp$imm_sd^2 / 2),
    PDL1B = exp(pp$pdl_sd * z()),
    FGFR  = fg,
    NEC   = exp(pp$nec_sd * z()),
    SCH   = exp(pp$sch_sd * z()),
    FRAIL = pp$frail_mult[[setting]] * exp(pp$frail_sd * z()),
    SNEU  = exp(pp$sneu_sd * z()),
    BSA   = 1.9, WT = 75,
    GFR   = if (setting == "1L_inel") runif(n, 30, 60) else runif(n, 60, 100),
    E_DTH = rexp(n), E_NL = rexp(n))
}

## PD-L1 status as it would be read on a baseline biopsy (IFN-g-inducible
## PD-L1 at the untreated fixed point). Top 30 % ~ "IC2/3"; CPS >= 10 ~ 40 %.
blca_pdl1_index <- function(pop, mod = blca) {
  ini <- mrgsim_d(mod, cbind(pop[, c("ID", setdiff(names(pop), c("ID", "E_DTH", "E_NL")))],
                             time = 0, evid = 0, cmt = 0, amt = 0),
                  end = 0, delta = 1, carry_out = "ID") |> as.data.frame()
  ini$PDL1[match(pop$ID, ini$ID)]
}

## -----------------------------------------------------------------------------
##  Trial engine
## -----------------------------------------------------------------------------
.par_names <- c("SLD0", "KG", "FR0", "IMM", "PDL1B", "FGFR", "NEC", "SCH",
                "FRAIL", "SNEU", "BSA", "WT", "GFR")

.build_data <- function(pop, regimen, stop_day, horizon) {
  f <- if (is.function(regimen)) regimen else blca_regimens[[regimen]]
  out <- vector("list", nrow(pop))
  for (i in seq_len(nrow(pop))) {
    p <- pop[i, ]
    s <- min(stop_day[i], horizon)
    d <- f(p, s)
    d <- if (is.null(d)) data.frame(time = 0, cmt = "PEMC", amt = 0, evid = 1) else d[d$time <= s, ]
    if (!nrow(d)) d <- data.frame(time = 0, cmt = "PEMC", amt = 0, evid = 1)
    d$ID <- p$ID
    for (k in .par_names) d[[k]] <- p[[k]]
    out[[i]] <- d
  }
  x <- do.call(rbind, out)
  x$cmt <- match(x$cmt, names(as.list(init(blca))))
  x[order(x$ID, x$time), ]
}

## Read RECIST / survival endpoints from a simulated cohort.
##  scans every `scan` days; PD = SLD >= 1.2 x nadir and +5 mm, or a new
##  lesion (cumulative new-lesion hazard >= E_NL); death when CHAZ >= E_DTH.
.endpoints <- function(sim, pop, scan, t0 = 0) {
  res <- lapply(split(sim, sim$ID), function(s) {
    p <- pop[pop$ID == s$ID[1], ]
    s <- s[s$time >= t0, ]
    tt <- s$time - t0
    ch <- s$CHAZ - s$CHAZ[1]; nl <- s$CNL - s$CNL[1]
    dth <- if (any(ch >= p$E_DTH)) tt[which(ch >= p$E_DTH)[1]] else Inf
    base <- s$SLDm[1]
    sc <- which(tt > 0 & (tt %% scan) == 0 & tt < dth)
    nadir <- base; pd <- Inf; resp <- character(0)
    for (j in sc) {
      v <- s$SLDm[j]
      prog <- (v >= 1.2 * nadir && v - nadir >= 5) || nl[j] >= p$E_NL
      if (prog) { pd <- tt[j]; break }
      resp <- c(resp, if (v <= 0.1 * base) "CR" else if (v <= 0.7 * base) "PR" else "SD")
      nadir <- min(nadir, v)
    }
    ## confirmed response: two consecutive scans with PR/CR
    conf <- if (length(resp) >= 2) any(resp[-1] != "SD" & resp[-length(resp)] != "SD") else FALSE
    cr <- if (length(resp) >= 2) any(resp[-1] == "CR" & resp[-length(resp)] == "CR") else FALSE
    data.frame(ID = s$ID[1], os = dth, pfs = min(pd, dth), pd = pd, orr = conf, cr = cr,
               best = min(s$SLDm[s$time >= t0 & (s$time - t0) <= min(pd, dth, max(tt))]) / base - 1)
  })
  do.call(rbind, res)
}

## Run a virtual trial arm. Treatment stops at progression (second pass).
##  t0: day from which RECIST / survival are measured (randomisation of a
##  maintenance trial); treatment is stopped at progression measured from t0.
blca_trial <- function(pop, regimen, horizon = 1095, scan = 56, t0 = 0, delta = 7) {
  d1 <- .build_data(pop, regimen, rep(horizon, nrow(pop)), horizon)
  s1 <- mrgsim_d(blca, d1, end = horizon, delta = delta, obsonly = TRUE,
                 outvars = "SLDm,CHAZ,CNL,ANC", carry_out = "ID") |> as.data.frame()
  e1 <- .endpoints(s1, pop, scan, t0)
  stopd <- t0 + pmin(e1$pd, e1$os)[match(pop$ID, e1$ID)]
  d2 <- .build_data(pop, regimen, stopd, horizon)
  s2 <- mrgsim_d(blca, d2, end = horizon, delta = delta, obsonly = TRUE,
                 outvars = "SLDm,CHAZ,CNL,ANC", carry_out = "ID") |> as.data.frame()
  e2 <- .endpoints(s2, pop, scan, t0)
  attr(e2, "sim") <- s2
  e2
}

## Median from event times with administrative censoring at `horizon`.
blca_median <- function(t, horizon) {
  if (requireNamespace("survival", quietly = TRUE)) {
    ev <- is.finite(t); tt <- ifelse(ev, t, horizon)
    f <- survival::survfit(survival::Surv(tt, ev) ~ 1)
    m <- summary(f)$table[["median"]]
    return(if (is.na(m)) Inf else m)
  }
  stats::median(t)
}
blca_hr <- function(t1, t0, horizon) {
  ev <- c(is.finite(t1), is.finite(t0))
  tt <- ifelse(ev, c(t1, t0), horizon)
  arm <- rep(c(1, 0), c(length(t1), length(t0)))
  exp(coef(survival::coxph(survival::Surv(tt, ev) ~ arm)))
}
mo <- function(d) d / 30.44

blca_summary <- function(e, horizon) {
  c(ORR = mean(e$orr), CR = mean(e$cr),
    mPFS = mo(blca_median(e$pfs, horizon)), mOS = mo(blca_median(e$os, horizon)))
}

## Single-patient time course (all outputs) for plots and the Shiny app.
blca_run <- function(regimen = "none", pars = list(), days = 365, delta = 1,
                     stop_day = Inf) {
  p <- as.data.frame(c(list(ID = 1), as.list(param(blca))[.par_names]))
  for (k in names(pars)) p[[k]] <- pars[[k]]
  d <- .build_data(p, regimen, min(stop_day, days), days)
  mrgsim_d(blca, d, end = days, delta = delta, obsonly = TRUE) |> as.data.frame()
}

## NMIBC: median recurrence-free survival (months) and cumulative recurrence
blca_bcg <- function(regimen = c("none", "induction", "maintenance"), days = 3650,
                     pars = list()) {
  regimen <- match.arg(regimen)
  d <- switch(regimen, none = NULL, induction = dose_bcg(FALSE, days),
              maintenance = dose_bcg(TRUE, days))
  m <- if (length(pars)) param(blca, pars) else blca
  if (is.null(d)) return(mrgsim(m, end = days, delta = 1) |> as.data.frame())
  d$cmt <- match(d$cmt, names(as.list(init(blca)))); d$ID <- 1
  mrgsim_d(m, d, end = days, delta = 1, obsonly = TRUE) |> as.data.frame()
}
blca_rfs_median <- function(r) {
  k <- which(r$HREC >= log(2))
  if (length(k)) mo(r$time[k[1]]) else Inf
}

## SWOG 8507 maintenance as delivered: only 16 % of patients received all 7
## maintenance courses (Lamm 2000). Courses are dropped geometrically, so the
## arm is a mixture of patients who received 0..7 courses.
dose_bcg_courses <- function(n) {
  t <- (0:5) * 7
  if (n > 0) for (m in c(3, 6, 12, 18, 24, 30, 36)[seq_len(n)]) t <- c(t, m * 30.44 + c(0, 7, 14))
  .d("BCGL", 1, t)
}
blca_bcg_cohort <- function(regimen = c("none", "induction", "maintenance", "maintenance_full"),
                            p_complete = 0.16, days = 3650, pars = list()) {
  regimen <- match.arg(regimen)
  m <- if (length(pars)) param(blca, pars) else blca
  S <- function(n) {
    if (n < 0) return(exp(-(mrgsim(m, end = days, delta = 1) |> as.data.frame())$HREC))
    d <- dose_bcg_courses(n); d$cmt <- match(d$cmt, names(as.list(init(blca)))); d$ID <- 1
    exp(-(mrgsim_d(m, d, end = days, delta = 1, obsonly = TRUE) |> as.data.frame())$HREC)
  }
  rfs <- switch(regimen,
    none = S(-1), induction = S(0), maintenance_full = S(7),
    maintenance = {
      pc <- p_complete^(1 / 7); w <- c((1 - pc) * pc^(0:6), pc^7)
      Reduce(`+`, lapply(0:7, function(n) w[n + 1] * S(n)))
    })
  data.frame(time = 0:days, RFS = rfs)
}
blca_rfs_median_cohort <- function(x) {
  k <- which(x$RFS <= 0.5)
  if (length(k)) mo(x$time[k[1]]) else Inf
}

## -----------------------------------------------------------------------------
##  Console summary when run as a script
## -----------------------------------------------------------------------------
if (sys.nframe() == 0L) {
  cat("Bladder cancer QSP v2.0 -", length(as.list(init(blca))), "ODE states\n\n")
  pop <- blca_population(300, "1L", seed = 11)
  for (k in c("none", "gc", "ev_pembro")) {
    e <- blca_trial(pop, k, horizon = 1460)
    s <- blca_summary(e, 1460)
    cat(sprintf("  1L %-10s ORR %4.1f %%  mPFS %5.1f mo  mOS %5.1f mo\n", k,
                100 * s["ORR"], s["mPFS"], s["mOS"]))
  }
  for (k in c("induction", "maintenance"))
    cat(sprintf("  NMIBC BCG %-12s median RFS %5.1f mo\n", k,
                blca_rfs_median_cohort(blca_bcg_cohort(k))))
}
