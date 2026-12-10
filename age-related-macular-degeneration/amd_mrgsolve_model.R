## =============================================================================
## Age-related macular degeneration (AMD) - QSP model v2.0
## mrgsolve ODE model, time unit = DAY
## =============================================================================
## Validated and rebuilt 2026-12-10 (see amd_validation_report.md).
##
## 19 ODE states in three linked modules
##
##  A. Intravitreal anti-VEGF / anti-Ang-2 pharmacology (nAMD)
##     1  VIT   anti-VEGF drug in vitreous (nmol)
##     2  CENT  drug in plasma (nmol)
##     3  VEGF  total intra-ocular VEGF-A, free + drug-bound (relative; 1 = free
##              VEGF of the reference untreated nAMD eye)
##     4  ANG2  total intra-ocular Ang-2, free + faricimab-bound (relative)
##  B. Neovascular disease and vision (nAMD)
##     5  ACT   lesion activity (slow re-activation, fast shut-down)
##     6  FLUID excess central subfield thickness, CST - dry CST (um)
##     7  CNV   macular neovascular lesion area (mm^2)
##     8  PR    outer-retina (photoreceptor) integrity, 1 = integrity at baseline
##     9  FIB   fibrotic scar fraction of the lesion (0-1)
##    10  MA    macular atrophy area that develops under anti-VEGF (mm^2)
##    11  VA    best-corrected visual acuity (ETDRS letters)
##  C. Complement / geographic atrophy and intermediate AMD
##    12  CINH  intravitreal complement inhibitor (nmol)
##    13  C3A   local C3 activation (relative, untreated = CDRV)
##    14  C5A   local C5 / MAC activation (relative)
##    15  ZSTR  slow complement-driven RPE border stress (relative)
##    16  SQGA  square root of geographic-atrophy area (mm)
##    17  DRUS  drusen / oxidative load in intermediate AMD (relative)
##    18  HADV  cumulative hazard of progression to late AMD
##    19  AUCV  cumulative free-VEGF exposure (relative x day), diagnostic
##
## Key structural choices (justification in amd_validation_report.md section 3):
##  * Drug and VEGF binding: drug in large molar excess, quasi-equilibrium
##    free fraction fV = KD/(KD + C). Drug-VEGF complex leaves the eye with the
##    drug (rate kv), free VEGF turns over fast (KDEGV), so total VEGF rises on
##    treatment (Hutton-Smith 2016). KD values are IN VIVO effective constants
##    calibrated to the aqueous VEGF suppression times (Muether 2012,
##    Fauser 2014/2016); because total VEGF accumulates on the complex, the
##    fitted KDs land near the Biacore range for ranibizumab (0.14 vs 0.05 nM).
##    Brolucizumab KD is fitted to HAWK q12w maintenance (see report, misses).
##  * Vitreous half-lives: ranibizumab 7.19 d (Krohne 2012), bevacizumab
##    9.82 d (Krohne 2008), aflibercept 11 d (Do 2020), faricimab 7.5 d
##    (label / Diack 2024 popPK), brolucizumab 5.0 d (assumption from the
##    hydrodynamic-radius rule of Caruso 2020).
##  * Untreated nAMD: VEGF, Ang-2 and FLUID start at their own steady state;
##    PR, FIB, CNV and VA progress (natural history). DRV = 0 and FMAX = 0 give
##    a healthy eye that stays exactly constant.
##  * Regimens are executed INSIDE the model ($TABLE + evtools) at 4-weekly
##    visits, so treat-and-extend and disease-activity rules (HAWK, TENAYA,
##    PULSAR, CATT PRN) act on noisy simulated OCT/BCVA, as in the trials.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

amd_code <- '
$PROB AMD QSP v2.0 - anti-VEGF / anti-Ang-2 PK-PD, nAMD vision, complement-GA, AREDS

$PLUGIN evtools Rcpp

$PARAM
// ---------- anti-VEGF drug selector ----------
DRUG = 2        // 1 ranibizumab 0.5 mg, 2 aflibercept 2 mg, 3 bevacizumab 1.25 mg,
                // 4 brolucizumab 6 mg, 5 faricimab 6 mg, 6 aflibercept 8 mg
VVIT = 4.5      // vitreous volume (mL)
FKV  = 1        // individual multiplier on vitreous elimination rate
// vitreous half-lives (d)
TH_RNB = 7.19, TH_AFL = 11.0, TH_BEV = 9.82, TH_BRO = 5.0, TH_FAR = 7.5
// in vivo effective KD for VEGF (nM vitreous): RNB/AFL to aqueous suppression times,
// FAR to Diack 2024 (50 % suppression 9-10 wk), BRO to HAWK q12w maintenance, BEV = RNB x 58/46
KD_RNB = 0.135, KD_AFL = 0.064, KD_BEV = 0.17, KD_BRO = 0.003, KD_FAR = 0.63
KDA_FAR = 3.0    // faricimab in vivo effective KD for Ang-2 (nM)
// systemic PK: 1-compartment, absorption = vitreous elimination
VS = 3.0        // plasma volume of distribution (L)
CL_RNB = 22, CL_AFL = 9.8, CL_BEV = 1.5  // L/d apparent free-drug CL, fitted to label Cmax and Avery 2014 AUC ratios
CL_BRO = 2.6, CL_FAR = 3.3              // L/d, assumptions (not calibrated)
// in vitro KD for plasma VEGF (pM) (Papadopoulos 2012)
KDP_RNB = 46, KDP_AFL = 0.49, KDP_BEV = 58  // Papadopoulos 2012
KDP_BRO = 28, KDP_FAR = 3000             // assumptions (plasma VEGF output not calibrated for these)

// ---------- VEGF / Ang-2 ----------
DRV   = 1       // individual VEGF production drive (1 = reference nAMD eye; 0 = healthy)
KDEGV = 2.0     // free VEGF intra-ocular loss rate (/d)
KDEGA = 0.1     // free Ang-2 loss rate (/d)
WAV   = 0.1     // fraction of Ang-2 production that is VEGF-driven
GANG  = 0.35    // weight of free Ang-2 in vascular leak
S50   = 0.25    // free VEGF (relative) for half-maximal leak
NH    = 2.0     // Hill coefficient of leak

// ---------- exudation, lesion, damage, vision ----------
FMAX  = 150     // individual baseline excess CST (um) in the untreated eye
CSTD  = 215     // individual dry-retina CST (um)
KF    = 0.35    // fluid equilibration rate (/d)
KUP   = 0.030   // lesion re-activation rate when leak exceeds activity (/d)
KDN   = 0.30    // lesion de-activation rate when leak falls (/d)
FR    = 0.10    // individual VEGF-refractory share of fluid (Ang-2 / inflammation dependent)
CNV0  = 8.0     // baseline lesion area (mm^2)
KCNV  = 0.0006  // lesion growth rate at baseline leak (/d)
KREG  = 0.0008  // lesion regression when leak suppressed (/d)
CNVMAX = 30     // maximal lesion area (mm^2)
KDAM  = 0.0014  // outer-retina damage rate per 100 um fluid (/d)
KFIB  = 0.0022  // individual fibrosis rate (/d)
CFIB  = 0.45    // VEGF-independent fraction of fibrosis
FIB0  = 0.0
KMA   = 0.00005 // individual macular-atrophy growth rate (mm^2/d)
WMA   = 4.0     // extra atrophy growth under VEGF suppression
VA0   = 55      // baseline BCVA (letters)
VAMAX = 85      // ceiling of attainable BCVA
AF    = 0.075   // letters per um excess CST (reversible)
AD    = 17      // letters per unit outer-retina loss (irreversible)
AFIB  = 5       // letters at full fibrosis
AMA   = 0.5 
VSL   = 0       // individual unexplained BCVA drift (letters/yr; cataract, unmodelled lesion features)    // letters per mm^2 macular atrophy
KVA   = 0.025   // VA recovery rate when target above VA (/d)
KVAD  = 0.10    // VA decline rate when target below VA (/d)

// ---------- regimen engine ----------
REG    = 0      // 0 none, 1 fixed, 2 PRN (CATT), 3 HAWK q12/q8, 4 TENAYA q8-q16,
                // 5 PULSAR q12/q16 with shortening, 6 generic treat-and-extend
NLOAD  = 3      // monthly loading doses
INT    = 8      // maintenance interval (weeks)
TXEND  = 728    // last day on which a dose may be given
VISIT  = 28     // visit spacing (d)
SDCST  = 12     // visit-to-visit CST variability (um)
SDFL   = 10     // fluid-detection noise on OCT (um)
SDVA   = 4.5      // visit-to-visit BCVA variability (letters)
FDET   = 30     // excess CST at which fluid is seen on OCT (um)
NOISE  = 1      // 0 = noiseless assessments

// ---------- complement / GA ----------
CDRUG = 0       // 0 none, 1 pegcetacoplan 15 mg (C3), 2 avacincaptad pegol 2 mg (C5)
TH_PEG = 10, TH_ACP = 10   // vitreous half-lives (d), assumption
IC_PEG = 3000, IC_ACP = 150 // in vivo IC50 (nM vitreous), calibrated to OAKS/DERBY, GATHER
CDRV  = 1       // individual complement activation drive
KC    = 0.5     // C3/C5 activation turnover (/d)
KZ    = 0.006   // RPE border stress equilibration (/d)
W3    = 0.15    // share of growth signal from C3 (opsonin) vs C5/MAC
FC    = 0.30    // complement-dependent share of GA growth
GA0   = 0       // baseline GA area (mm^2)
GRATE = 0.33    // sqrt-area growth rate untreated (mm/yr)
INTAMD = 0      // 1 = intermediate AMD (AREDS module active)
AREDS = 0       // 1 = AREDS antioxidant + zinc supplement
EAR   = 0.50    // AREDS reduction of oxidative drusen drive
KDRG  = 0.00040 // drusen load growth (/d)
H0    = 0.000094 // late-AMD hazard at drusen load 1 (/d)
HP    = 2.0     // hazard exponent on drusen load

$CMT VIT CENT VEGF ANG2 ACT FLUID CNV PR FIB MA VA CINH C3A C5A ZSTR SQGA DRUS HADV AUCV

$GLOBAL
double lastdose, intv, ndose, minCST, bestVA, cst12, va12, p1c, p2c, p1v, p2v;
double maintained, assign, act_last, nvis, firstact;
double leakfun(double s, double s50, double nh) {
  double sn = pow(s > 0 ? s : 0.0, nh), kn = pow(s50, nh);
  return (1.0 + kn) * sn / (kn + sn);
}

$MAIN
// drug-specific constants
double TH = TH_AFL;
double KD = KD_AFL;
double CLS = CL_AFL;
double KDP = KDP_AFL;
double MW = 115;
double DMG = 2.0;
if(DRUG==1) {TH = TH_RNB; KD = KD_RNB; CLS = CL_RNB; KDP = KDP_RNB; MW = 48;  DMG = 0.5;}
if(DRUG==3) {TH = TH_BEV; KD = KD_BEV; CLS = CL_BEV; KDP = KDP_BEV; MW = 149; DMG = 1.25;}
if(DRUG==4) {TH = TH_BRO; KD = KD_BRO; CLS = CL_BRO; KDP = KDP_BRO; MW = 26;  DMG = 6.0;}
if(DRUG==5) {TH = TH_FAR; KD = KD_FAR; CLS = CL_FAR; KDP = KDP_FAR; MW = 149; DMG = 6.0;}
if(DRUG==6) {DMG = 8.0;}
double KV = 0.693147 / TH * FKV;           // /d
double DOSE_NMOL = DMG / MW * 1000.0;       // mg / kDa = umol -> nmol
double KVC = 0.693147 / (CDRUG==1 ? TH_PEG : TH_ACP);
double CDOSE = CDRUG==1 ? 15.0/43.5*1000.0 : 2.0/52.0*1000.0;  // nmol (MW 43.5 / ~52 kDa)

// untreated steady state of this eye
double ANGSS = (1.0 - WAV) + WAV * DRV;
double LT0 = leakfun(DRV, S50, NH) * ((1.0 - GANG) + GANG * ANGSS);
if(LT0 <= 0) LT0 = 1.0;
double VAPOT = VA0 + AF * FMAX;
if(VAPOT > VAMAX) VAPOT = VAMAX;

VEGF_0 = DRV;
ANG2_0 = ANGSS;
ACT_0 = (FMAX > 0 && DRV > 0) ? 1.0 : 0.0;
FLUID_0 = FMAX;
CNV_0 = (FMAX > 0) ? CNV0 : 0.0;
PR_0 = 1.0;
FIB_0 = FIB0;
VA_0 = VAPOT - AF * FMAX - AFIB * FIB0;
C3A_0 = CDRV; C5A_0 = CDRV; ZSTR_0 = CDRV;
SQGA_0 = sqrt(GA0);
DRUS_0 = INTAMD;

if(NEWIND <= 1) {
  lastdose = -1e9; intv = INT; ndose = 0; minCST = 1e9; bestVA = -1e9;
  cst12 = 0; va12 = 0; p1c = -1; p2c = -1; p1v = -1; p2v = -1;
  maintained = 1; assign = 0; act_last = 0; nvis = 0; firstact = -1;
}

$ODE
double CV   = VIT * 1000.0 / VVIT;           // nM in vitreous
double fV   = KD / (KD + CV);
double VF   = VEGF * fV;                     // free VEGF (relative)
double fA   = (DRUG==5) ? KDA_FAR / (KDA_FAR + CV) : 1.0;
double AF2  = ANG2 * fA;                     // free Ang-2 (relative)
double LT   = leakfun(VF, S50, NH) * ((1.0 - GANG) + GANG * AF2);
double LR   = LT / LT0;                      // leak relative to own baseline
double CNVF = (CNV0 > 0 && CNV > 0) ? sqrt(CNV / CNV0) : 1.0;

dxdt_VIT  = -KV * VIT;
dxdt_CENT =  KV * VIT - CLS / VS * CENT;
dxdt_VEGF = KDEGV * DRV - KDEGV * VF - KV * (VEGF - VF);
dxdt_ANG2 = KDEGA * ((1.0 - WAV) + WAV * VF) - KDEGA * AF2 - KV * (ANG2 - AF2);

double DRVL = LR * CNVF;                   // lesion drive
dxdt_ACT  = (DRVL > ACT ? KUP : KDN) * (DRVL - ACT);
double ANGR = ((1.0 - GANG) + GANG * AF2) / ((1.0 - GANG) + GANG * ANGSS);
dxdt_FLUID = KF * (FMAX * ((1.0 - FR) * ACT + FR * ANGR * CNVF) - FLUID);
double LRc = ACT < 1.5 ? ACT : 1.5;
dxdt_CNV  = (FMAX > 0) ? (KCNV * LRc * CNV * (1.0 - CNV / CNVMAX) - KREG * (ACT < 1 ? 1 - ACT : 0) * CNV) : 0.0;
double FL  = FLUID > 0 ? FLUID : 0.0;
double FACT = FMAX * (1.0 - FR) * ACT;        // actively leaking (VEGF-driven) exudation
dxdt_PR   = -KDAM * (FACT / 100.0) * PR;
dxdt_FIB  = (FMAX > 0) ? KFIB * (CFIB + (1.0 - CFIB) * LRc) * (1.0 - FIB) : 0.0;
double SUP = (FMAX > 0 && VF < DRV) ? (1.0 - VF / DRV) : 0.0;
dxdt_MA   = (FMAX > 0) ? KMA * (1.0 + WMA * SUP) : 0.0;
double VAT = VAPOT - AF * FL - AD * (1.0 - PR) - AFIB * FIB - AMA * MA + VSL * SOLVERTIME / 365.0;
dxdt_VA   = (VAT > VA ? KVA : KVAD) * (VAT - VA);

// complement / GA
double CC = CINH * 1000.0 / VVIT;
double I3 = (CDRUG==1) ? CC / (CC + IC_PEG) : 0.0;
double I5 = (CDRUG==2) ? CC / (CC + IC_ACP) : 0.0;
dxdt_CINH = -KVC * CINH;
dxdt_C3A  = KC * (CDRV * (1.0 - I3) - C3A);
dxdt_C5A  = KC * (C3A * (1.0 - I5) - C5A);
dxdt_ZSTR = KZ * (W3 * C3A + (1.0 - W3) * C5A - ZSTR);
dxdt_SQGA = (GA0 > 0) ? GRATE / 365.0 * ((1.0 - FC) + FC * ZSTR) : 0.0;
double OXD = 1.0 - EAR * AREDS;
dxdt_DRUS = (INTAMD > 0) ? KDRG * OXD * (0.5 + 0.5 * C3A) : 0.0;
dxdt_HADV = (INTAMD > 0) ? H0 * pow(DRUS, HP) : 0.0;
dxdt_AUCV = VF;

$TABLE
double CVt  = VIT * 1000.0 / VVIT;
double fVt  = KD / (KD + CVt);
double VFt  = VEGF * fVt;
double fAt  = (DRUG==5) ? KDA_FAR / (KDA_FAR + CVt) : 1.0;
double CST  = CSTD + FLUID;
double CPL  = CENT / VS * MW;                       // ng/mL free drug in plasma
double PVEGF = KDP / (KDP + CPL / MW * 1000.0);     // plasma free VEGF / baseline

// ---------------- regimen engine (visits every VISIT days) ----------------
double dosed = 0;
double active = 0;
bool visit = (EVID == 0) && (fabs(fmod(TIME + 1e-7, VISIT)) < 1e-5) && (REG > 0) && (TIME <= TXEND + 1e-6);
if(visit) {
  double e1 = NOISE > 0 ? R::rnorm(0.0, SDCST) : 0.0;
  double e2 = NOISE > 0 ? R::rnorm(0.0, SDVA)  : 0.0;
  double e3 = NOISE > 0 ? R::rnorm(0.0, SDFL)  : 0.0;
  double cst_o = CST + e1;
  double va_o  = VA + e2;
  bool fluid_seen = (FLUID + e3) > FDET;
  double wk = TIME / 7.0;
  double since = TIME - lastdose;
  bool loading = ndose < NLOAD;
  bool dose = false;

  if(REG == 1) {                                  // fixed: loading then q INT weeks
    if(loading) dose = true; else if(since >= intv * 7.0 - 1.0) dose = true;
  }
  if(REG == 2) {                                  // CATT PRN: treat whenever fluid seen
    active = (fluid_seen || (nvis > 0 && va_o <= bestVA - 5.0 && FLUID > FDET)) ? 1 : 0;
    if(ndose == 0 || active > 0) dose = true;
  }
  if(REG == 3) {                                  // HAWK: q12w, switch to q8w on activity
    if(loading) dose = true; else {
      bool daa = fabs(wk - 16) < 0.1 || fabs(wk - 20) < 0.1 || (wk > 20.5 && since >= intv * 7.0 - 1.0);
      if(daa && maintained > 0) {                 // DAA at wk 16, 20 and each q12 dosing visit
        active = (fluid_seen || (cst_o - cst12 >= 50.0)) ? 1 : 0;
        if(active > 0) { maintained = 0; intv = 8; if(firstact < 0) firstact = wk; }
      }
      if(since >= intv * 7.0 - 1.0) dose = true;
    }
  }
  if(REG == 4) {                                  // TENAYA/LUCERNE: wk20/wk24 assignment
    double m2c = (p1c > 0 && p2c > 0) ? 0.5 * (p1c + p2c) : cst_o;
    double m2v = (p1v > -1e8 && p2v > -1e8) ? 0.5 * (p1v + p2v) : va_o;
    bool tact = (cst_o - m2c > 50.0) || (cst_o - minCST >= 75.0) ||
                (va_o <= m2v - 5.0 && FLUID > FDET) || (va_o <= bestVA - 10.0);
    if(loading) dose = true; else {
      if(fabs(wk - 20) < 0.1 && assign == 0) { if(tact) {assign = 8; intv = 8; dose = true; active = 1;} }
      else if(fabs(wk - 24) < 0.1 && assign == 0) { if(tact) {assign = 12; intv = 12; dose = true; active = 1;} else {assign = 16; intv = 16;} }
      else if(assign > 0 && since >= intv * 7.0 - 1.0) dose = true;
    }
  }
  if(REG == 5) {                                  // PULSAR: q12/q16, shorten on DRM
    if(fabs(wk - 12) < 0.1) { cst12 = cst_o; va12 = va_o; }
    if(loading) dose = true; else {
      bool dvis = fabs(wk - 16) < 0.1 || fabs(wk - 20) < 0.1 || fabs(wk - 24) < 0.1 || (wk > 24.5 && since >= intv * 7.0 - 1.0);
      if(dvis) {                                  // DRM at wk 16, 20, 24 and dosing visits
        bool drm = (va_o < va12 - 5.0) && (cst_o - cst12 > 25.0);
        if(drm) { active = 1; maintained = 0; if(firstact < 0) firstact = wk;
                  intv = (intv - 4.0) < 8.0 ? 8.0 : (intv - 4.0); }
      }
      if(since >= intv * 7.0 - 1.0) dose = true;
    }
  }
  if(REG == 6) {                                  // generic treat-and-extend (4-week steps, 4-16 wk)
    if(loading) dose = true; else if(since >= intv * 7.0 - 1.0) {
      dose = true;
      if(fluid_seen) { intv = (intv - 4.0) < 4.0 ? 4.0 : (intv - 4.0); active = 1; }
      else { intv = (intv + 4.0) > 16.0 ? 16.0 : (intv + 4.0); }
    } else if(fluid_seen && since >= 28.0 - 1.0) { dose = true; active = 1; intv = 4; }
  }
  if(REG == 3 && fabs(wk - 12) < 0.1) { cst12 = cst_o; va12 = va_o; }

  if(dose) { evt::bolus(self, DOSE_NMOL, 1); lastdose = TIME; ndose += 1; dosed = 1; }
  if(cst_o < minCST) minCST = cst_o;
  if(va_o > bestVA) bestVA = va_o;
  p2c = p1c; p1c = cst_o; p2v = p1v; p1v = va_o;
  act_last = active; nvis += 1;
}
// complement inhibitor regimens use a dose data set (fixed monthly / EOM)

capture CVIT = CVt;           // nM vitreous drug
capture CPLAS = CPL;          // ng/mL plasma drug
capture VEGFFREE = VFt;       // free VEGF relative to reference untreated eye
capture VEGFTOT = VEGF;
capture ANG2FREE = ANG2 * fAt;
capture PVEGFREL = PVEGF;
capture CSTUM = CST;
capture BCVA = VA;
capture GAAREA = SQGA * SQGA;
capture PADV = 1.0 - exp(-HADV);
capture DOSED = dosed;
capture NDOSE = ndose;
capture INTV = intv;
capture ACTIVE = act_last;
capture MAINT = maintained;
capture ASSIGN = assign;
'

## ---------------------------------------------------------------------------
## Compile
## ---------------------------------------------------------------------------
amd_dir <- if (exists("AMD_DIR")) AMD_DIR else {
  d <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL)
  if (is.null(d) || !nzchar(d)) "." else d
}
mod <- mcode("amd_qsp_v2", amd_code, quiet = TRUE)

## ---------------------------------------------------------------------------
## Drug table and helpers
## ---------------------------------------------------------------------------
AMD_DRUGS <- data.frame(
  code = 1:6,
  key  = c("rnb", "afl2", "bev", "bro", "far", "afl8"),
  name = c("Ranibizumab 0.5 mg", "Aflibercept 2 mg", "Bevacizumab 1.25 mg",
           "Brolucizumab 6 mg", "Faricimab 6 mg", "Aflibercept 8 mg"),
  stringsAsFactors = FALSE)

amd_drug_code <- function(key) AMD_DRUGS$code[match(key, AMD_DRUGS$key)]

## typical-patient simulation (no between-patient variability, noiseless visits)
amd_sim <- function(drug = "afl2", reg = 1, nload = 3, int = 8, weeks = 52,
                    par = list(), delta = 1, noise = 0, txend = NULL) {
  p <- modifyList(list(DRUG = amd_drug_code(drug), REG = reg, NLOAD = nload,
                       INT = int, NOISE = noise,
                       TXEND = if (is.null(txend)) weeks * 7 - 1 else txend), par)
  set.seed(1)
  mod %>% param(p) %>% mrgsim(end = weeks * 7, delta = delta) %>% as.data.frame()
}

## ---------------------------------------------------------------------------
## Virtual population (nAMD). Trial-specific baseline VA / CST.
## Between-patient variability (log-normal unless stated):
##   DRV   VEGF drive       CV 45 %     -> durability of suppression
##   FKV   vitreous elim.   CV 20 %     (Krohne 2012 / Fauser 2014 spread)
##   FMAX  baseline fluid   mean by trial, CV 45 %
##   KDAM  damage rate      CV 60 %
##   KFIB  fibrosis rate    CV 100 %
##   KMA   atrophy rate     CV 120 %
##   VA0   baseline BCVA    normal, trial mean, SD 12, truncated to inclusion
## ---------------------------------------------------------------------------
amd_vpop <- function(n, va_mean = 55, va_sd = 12, va_rng = c(24, 78),
                     fmax_mean = 150, seed = 1, drv_cv = 0.80) {
  set.seed(seed)
  ln <- function(n, m, cv) m * exp(rnorm(n, -0.5 * log(1 + cv^2), sqrt(log(1 + cv^2))))
  va <- rnorm(n * 3, va_mean, va_sd); va <- va[va >= va_rng[1] & va <= va_rng[2]][1:n]
  data.frame(ID = 1:n,
             DRV  = ln(n, 1, drv_cv),
             FKV  = ln(n, 1, 0.20),
             FMAX = ln(n, fmax_mean, 0.45),
             CSTD = rnorm(n, 215, 20),
             KDAM = ln(n, mod$KDAM, 0.60),
             KFIB = ln(n, mod$KFIB, 1.00),
             KMA  = ln(n, mod$KMA, 1.20),
             FR   = rbeta(n, 0.7, 3.0),
             AF   = ln(n, mod$AF, 0.80),
             VSL  = rnorm(n, 0, 8),
             VA0  = va)
}

## Trial engine: run one arm on a virtual population
amd_arm <- function(pop, drug, reg, nload = 3, int = 8, weeks = 48,
                    par = list(), seed = 11, delta = 28) {
  p <- modifyList(list(DRUG = amd_drug_code(drug), REG = reg, NLOAD = nload,
                       INT = int, NOISE = 1, TXEND = weeks * 7 - 1), par)
  set.seed(seed)
  mod %>% param(p) %>% idata_set(pop) %>%
    mrgsim(end = weeks * 7, delta = delta, obsonly = TRUE) %>% as.data.frame()
}

## summary of an arm at a given week
amd_arm_summary <- function(out, week) {
  b <- out[out$time == 0, ]
  e <- out[abs(out$time - week * 7) < 1e-6, ]
  e <- e[match(b$ID, e$ID), ]
  set.seed(week)                                   # BCVA endpoints are measured with test-retest noise
  dva <- (e$BCVA + rnorm(nrow(e), 0, 4)) - (b$BCVA + rnorm(nrow(b), 0, 4))
  data.frame(dBCVA = mean(dva), sd = sd(dva), gain15 = mean(dva >= 15) * 100,
             lose15 = mean(dva <= -15) * 100, dCST = mean(e$CSTUM - b$CSTUM),
             inj = mean(e$NDOSE + e$DOSED * 0), maint = mean(e$MAINT) * 100)
}

## ---------------------------------------------------------------------------
## Named scenarios (typical patient) used by the Shiny app and the summary
## ---------------------------------------------------------------------------
AMD_SCENARIOS <- list(
  untreated   = list(label = "Untreated nAMD (natural history)", drug = "rnb",  reg = 0, nload = 0, int = 4),
  rnb_q4      = list(label = "Ranibizumab 0.5 mg q4w",             drug = "rnb",  reg = 1, nload = 3, int = 4),
  rnb_q12     = list(label = "Ranibizumab 0.5 mg 3 x q4w then q12w (PIER)", drug = "rnb", reg = 1, nload = 3, int = 12),
  bev_q4      = list(label = "Bevacizumab 1.25 mg q4w",            drug = "bev",  reg = 1, nload = 3, int = 4),
  afl_q8      = list(label = "Aflibercept 2 mg 3 x q4w then q8w",  drug = "afl2", reg = 1, nload = 3, int = 8),
  bro_q12     = list(label = "Brolucizumab 6 mg q12w/q8w (HAWK)",  drug = "bro",  reg = 3, nload = 3, int = 12),
  far_te      = list(label = "Faricimab 6 mg up to q16w (TENAYA)", drug = "far",  reg = 4, nload = 4, int = 16),
  afl8_q16    = list(label = "Aflibercept 8 mg q16w (PULSAR)",     drug = "afl8", reg = 5, nload = 3, int = 16),
  afl_te      = list(label = "Aflibercept 2 mg treat-and-extend",  drug = "afl2", reg = 6, nload = 3, int = 8)
)

amd_run_scenario <- function(key, weeks = 52, par = list(), delta = 1) {
  s <- AMD_SCENARIOS[[key]]
  o <- amd_sim(s$drug, s$reg, s$nload, s$int, weeks = weeks, par = par, delta = delta)
  o$scenario <- s$label
  o
}

## GA (complement inhibitor) simulation, typical patient
amd_ga_sim <- function(cdrug = 0, every = 28, months = 24, ga0 = 8.2, grate = 0.33,
                       par = list(), delta = 7) {
  p <- modifyList(list(CDRUG = cdrug, GA0 = ga0, GRATE = grate, FMAX = 0, DRV = 0,
                       REG = 0), par)
  end <- round(months * 365.25 / 12)
  m <- mod %>% param(p)
  if (cdrug > 0) {
    dn <- if (cdrug == 1) 15 / 43.5 * 1000 else 2 / 52 * 1000
    e <- ev(amt = dn, cmt = "CINH", ii = every, addl = floor((end - 1) / every))
    m %>% ev(e) %>% mrgsim(end = end, delta = delta) %>% as.data.frame()
  } else m %>% mrgsim(end = end, delta = delta) %>% as.data.frame()
}

## intermediate AMD / AREDS simulation (5-year progression probability)
amd_areds_sim <- function(areds = 0, years = 5, par = list()) {
  p <- modifyList(list(INTAMD = 1, AREDS = areds, FMAX = 0, DRV = 0, REG = 0), par)
  mod %>% param(p) %>% mrgsim(end = years * 365, delta = 30) %>% as.data.frame()
}

## =============================================================================
## Calibration and virtual trials  ->  amd_calibration.csv
## =============================================================================
amd_calibrate <- function(N = 300, file = NULL) {
  rows <- list()
  add <- function(group, target, model, observed, lo, hi, use, source) {
    rows[[length(rows) + 1]] <<- data.frame(group = group, target = target,
      model = signif(model, 4), observed = observed, range_lo = lo, range_hi = hi,
      within = !is.na(model) && model >= lo && model <= hi, use = use, source = source,
      stringsAsFactors = FALSE)
  }
  dose_nmol <- function(k) c(0.5/48, 2/115, 1.25/149, 6/26, 6/149, 8/115)[amd_drug_code(k)] * 1000
  single <- function(k, par = list(), end = 250) {
    p <- modifyList(list(DRUG = amd_drug_code(k), REG = 0, FR = 0), par)
    o <- mod %>% param(p) %>% ev(amt = dose_nmol(k), cmt = 1) %>%
      mrgsim(end = end, delta = 0.25) %>% as.data.frame()
    o[o$time > 0.5, ]
  }
  first_above <- function(o, col, thr) o$time[which(o[[col]] > thr)[1]]

  ## ---- structural ----
  h <- mod %>% param(DRV = 0, FMAX = 0, REG = 0) %>% mrgsim(end = 182, delta = 7) %>% as.data.frame()
  st <- c("VEGF", "ANG2", "ACT", "FLUID", "PR", "FIB", "MA", "VA")
  drift_h <- max(abs(sapply(st, function(s) diff(range(h[[s]])))))
  add("structural", "Healthy eye (DRV = 0, FMAX = 0): max drift of nAMD states over 26 wk", drift_h,
      "0 (fixed point)", 0, 1e-8, "structural", "design")
  u <- mod %>% param(REG = 0, KCNV = 0) %>% mrgsim(end = 182, delta = 7) %>% as.data.frame()
  drift_u <- max(abs(sapply(c("VEGF", "ANG2", "ACT", "FLUID"), function(s) diff(range(u[[s]])) / max(u[[s]][1], 1e-9))))
  add("structural", "Untreated nAMD: relative drift of VEGF, Ang-2, activity, fluid (26 wk)", drift_u,
      "0 (steady state)", 0, 1e-6, "structural", "design")

  ## ---- ocular PK / PD ----
  o <- single("rnb"); a <- single("afl2"); b <- single("bro"); f <- single("far"); bv <- single("bev"); a8 <- single("afl8")
  th <- function(o) { i <- which(o$time >= 7 & o$time <= 28); -log(2) / coef(lm(log(o$CVIT[i]) ~ o$time[i]))[2] }
  add("PK", "Ranibizumab vitreous t1/2 (d)", th(o), "7.19 (aqueous)", 6.5, 8, "lit", "Krohne 2012")
  add("PK", "Aflibercept 2 mg vitreous t1/2 (d)", th(a), "11 (aqueous, median)", 9, 13, "lit", "Do 2020")
  add("PK", "Bevacizumab vitreous t1/2 (d)", th(bv), "9.82 (aqueous)", 8.5, 11, "lit", "Krohne 2008")
  add("PD", "Ranibizumab: aqueous VEGF suppression time (d)", first_above(o, "VEGFFREE", 0.044), "37.8 +/- 4.8 (26-49)", 33, 43, "cal", "Muether 2012; Fauser 2016 (34 +/- 5)")
  add("PD", "Aflibercept 2 mg: aqueous VEGF suppression time (d)", first_above(a, "VEGFFREE", 0.044), "71 +/- 18 (>55)", 60, 85, "cal", "Fauser 2014; Fauser 2016 (67 +/- 14)")
  add("PD", "Aflibercept/ranibizumab suppression-time ratio", first_above(a, "VEGFFREE", 0.044) / first_above(o, "VEGFFREE", 0.044), "~2", 1.6, 2.4, "pred", "Fauser 2016")
  add("PD", "Brolucizumab/aflibercept suppression-time ratio", first_above(b, "VEGFFREE", 0.044) / first_above(a, "VEGFFREE", 0.044), "0.72 (macaque, 4.9 vs 6.8 wk)", 0.5, 0.95, "pred", "Obata 2023")
  add("PD", "Faricimab: duration of >50 % VEGF suppression (wk)", first_above(f, "VEGFFREE", 0.5) / 7, "9-10", 8.5, 10.5, "cal", "Diack 2024")
  add("PD", "Faricimab: Ang-2 suppression at 8 wk (%)", 100 * (1 - f$ANG2FREE[f$time == 56]), "~80", 65, 95, "cal", "Diack 2024")
  add("PD", "Faricimab: Ang-2 still >50 % suppressed at 12 wk", 100 * (1 - f$ANG2FREE[f$time == 84]), ">50", 50, 100, "pred", "Diack 2024")
  o2 <- single("rnb", end = 400); tdry <- o2$time[which(o2$FLUID < 30)[1]]
  add("PD", "Ranibizumab: OCT recurrence after a single injection (d)", o2$time[o2$time > tdry & o2$FLUID > 30][1],
      "93.7 +/- 69.9 (57-368)", 57, 160, "pred", "Muether 2012")
  add("PK", "Ranibizumab plasma Cmax (ng/mL)", max(o$CPLAS), "1.5 (0.79-2.90)", 0.79, 2.9, "cal", "Lucentis label; Xu 2013")
  add("PK", "Aflibercept free plasma Cmax (ng/mL)", max(a$CPLAS), "20 (0-54)", 10, 54, "cal", "Eylea label; Do 2020")
  auc <- function(o) sum(o$CPLAS) * 0.25
  add("PK", "Plasma AUC ratio aflibercept / ranibizumab", auc(a) / auc(o), "9", 5, 14, "cal", "Avery 2014")
  add("PK", "Plasma AUC ratio bevacizumab / ranibizumab", auc(bv) / auc(o), "35", 20, 50, "cal", "Avery 2014")
  add("PD", "Plasma free VEGF, aflibercept, day 7 (fraction of baseline)", a$PVEGFREL[a$time == 7], "<LLOQ (<0.59)", 0, 0.59, "pred", "Avery 2014")
  add("PD", "Plasma free VEGF, ranibizumab, day 28 (fraction of baseline)", o$PVEGFREL[o$time == 28], "0.85 (14.4/17 pg/mL)", 0.7, 1.0, "pred", "Avery 2014")

  ## ---- virtual trials (nAMD) ----
  S <- amd_arm_summary
  pm <- amd_vpop(N, va_mean = 53.7, va_sd = 13, va_rng = c(23, 72), seed = 1)
  sh <- amd_arm(pm, "rnb", 0, 0, 4, 104); r4 <- amd_arm(pm, "rnb", 1, 3, 4, 104)
  add("MARINA", "Sham: dBCVA month 12", S(sh, 52)$dBCVA, "-10.4", -12.9, -7.9, "cal", "Rosenfeld 2006")
  add("MARINA", "Sham: dBCVA month 24", S(sh, 104)$dBCVA, "-14.9", -17.4, -12.4, "cal", "Rosenfeld 2006")
  add("MARINA", "Sham: lost <15 letters month 12 (%)", 100 - S(sh, 52)$lose15, "62.2", 52, 72, "pred", "Rosenfeld 2006")
  add("MARINA", "Ranibizumab q4w: dBCVA month 12", S(r4, 52)$dBCVA, "+7.2", 4.7, 9.7, "cal", "Rosenfeld 2006")
  add("MARINA", "Ranibizumab q4w: dBCVA month 24", S(r4, 104)$dBCVA, "+6.6", 4.1, 9.1, "pred", "Rosenfeld 2006")
  add("MARINA", "Ranibizumab q4w: gained >=15 letters month 12 (%)", S(r4, 52)$gain15, "33.8", 24, 44, "pred", "Rosenfeld 2006")
  add("MARINA", "Ranibizumab q4w: lost <15 letters month 12 (%)", 100 - S(r4, 52)$lose15, "94.6", 90, 100, "pred", "Rosenfeld 2006")
  pq <- amd_arm(pm, "rnb", 1, 3, 12, 52)
  add("PIER", "Ranibizumab 3 x q4w then q12w: dBCVA month 3", S(pq, 12)$dBCVA, "+4.3", 1.8, 6.8, "pred", "Regillo 2008")
  add("PIER", "Ranibizumab 3 x q4w then q12w: dBCVA month 12", S(pq, 52)$dBCVA, "-0.2", -2.7, 2.3, "pred", "Regillo 2008")
  pv <- amd_vpop(N, va_mean = 54, va_sd = 13, va_rng = c(23, 73), seed = 6)
  v1 <- amd_arm(pv, "rnb", 1, 3, 4, 52); v2 <- amd_arm(pv, "afl2", 1, 3, 4, 52); v3 <- amd_arm(pv, "afl2", 1, 3, 8, 52)
  add("VIEW 1/2", "Ranibizumab q4w: dBCVA week 52", S(v1, 52)$dBCVA, "+8.7 (8.1 / 9.4)", 6.2, 11.2, "pred", "Heier 2012")
  add("VIEW 1/2", "Aflibercept 2 mg q4w: dBCVA week 52", S(v2, 52)$dBCVA, "+9.3 (10.9 / 7.6)", 6.8, 11.8, "pred", "Heier 2012")
  add("VIEW 1/2", "Aflibercept 2 mg q8w: dBCVA week 52", S(v3, 52)$dBCVA, "+8.4 (7.9 / 8.9)", 5.9, 10.9, "pred", "Heier 2012")
  pc <- amd_vpop(N, va_mean = 60.5, va_sd = 14, va_rng = c(23, 78), seed = 2)
  cr4 <- amd_arm(pc, "rnb", 1, 3, 4, 104); cb4 <- amd_arm(pc, "bev", 1, 3, 4, 104)
  crp <- amd_arm(pc, "rnb", 2, 0, 4, 104); cbp <- amd_arm(pc, "bev", 2, 0, 4, 104)
  add("CATT", "Ranibizumab monthly: dBCVA year 1", S(cr4, 52)$dBCVA, "+8.5", 6, 11, "pred", "CATT 2011")
  add("CATT", "Bevacizumab monthly: dBCVA year 1", S(cb4, 52)$dBCVA, "+8.0", 5.5, 10.5, "pred", "CATT 2011")
  add("CATT", "Ranibizumab PRN: dBCVA year 1", S(crp, 52)$dBCVA, "+6.8", 4.3, 9.3, "pred", "CATT 2011")
  add("CATT", "Bevacizumab PRN: dBCVA year 1", S(cbp, 52)$dBCVA, "+5.9", 3.4, 8.4, "pred", "CATT 2011")
  inj <- function(o, wk) { e <- o[abs(o$time - wk * 7 + 7) < 1e-6 | abs(o$time - (wk - 4) * 7) < 1e-6, ]; mean(tapply(e$NDOSE, e$ID, max)) }
  add("CATT", "Ranibizumab PRN: injections in year 1", inj(crp, 52), "6.9", 5.9, 7.9, "cal", "CATT 2011")
  add("CATT", "Bevacizumab PRN: injections in year 1", inj(cbp, 52), "7.7", 6.7, 8.7, "pred", "CATT 2011")
  add("CATT", "Ranibizumab monthly: CST change year 1 (um)", S(cr4, 52)$dCST, "-196 (CRT, time-domain OCT)", -220, -120, "pred", "CATT 2011")
  e2 <- rbind(cr4, cb4, crp, cbp); e2 <- e2[e2$time == 728, ]
  add("CATT", "Scar by year 2, all arms (%)", 100 * mean(e2$FIB > 0.5), "45.3", 35, 55, "cal", "Daniel 2014")
  add("CATT", "Geographic atrophy by year 2, all arms (%)", 100 * mean(e2$MA > 0.25), "18.3", 13, 24, "cal", "Grunwald 2014")
  m4 <- rbind(cr4, cb4); pr <- rbind(crp, cbp)
  rr <- mean(m4$MA[m4$time == 728] > 0.25) / mean(pr$MA[pr$time == 728] > 0.25)
  add("CATT", "Geographic atrophy, monthly vs PRN (risk ratio)", rr, "aHR 1.59 (1.17-2.16)", 1.17, 2.16, "pred", "Grunwald 2014")

  ph <- amd_vpop(N, va_mean = 60.8, va_sd = 13, va_rng = c(23, 78), seed = 3)
  hb <- amd_arm(ph, "bro", 3, 3, 12, 48); ha <- amd_arm(ph, "afl2", 1, 3, 8, 48); hq <- amd_arm(ph, "afl2", 3, 3, 12, 48)
  add("HAWK", "Brolucizumab 6 mg: dBCVA week 48", S(hb, 48)$dBCVA, "+6.6", 4.1, 9.1, "pred", "Dugel 2020")
  add("HAWK", "Aflibercept 2 mg q8w: dBCVA week 48", S(ha, 48)$dBCVA, "+6.8", 4.3, 9.3, "pred", "Dugel 2020")
  add("HAWK", "Brolucizumab: maintained on q12w through week 48 (%)", S(hb, 48)$maint, "56 (HARRIER 51)", 46, 66, "cal", "Dugel 2020")
  add("HAWK", "Brolucizumab: disease activity at week 16 (%)", 100 * mean(hb$ACTIVE[hb$time == 112]), "24.0", 16, 32, "pred", "Dugel 2020")
  add("HAWK", "Aflibercept: disease activity at week 16 (%)", 100 * mean(hq$ACTIVE[hq$time == 112]), "34.5", 26, 43, "pred", "Dugel 2020")

  pt <- amd_vpop(N, va_mean = 61.3, va_sd = 13, va_rng = c(23, 78), seed = 4)
  tf <- amd_arm(pt, "far", 4, 4, 16, 48); ta <- amd_arm(pt, "afl2", 1, 3, 8, 48)
  asg <- table(factor(tf$ASSIGN[tf$time == 336], levels = c(8, 12, 16))) / N * 100
  add("TENAYA/LUCERNE", "Faricimab: dBCVA week 48", S(tf, 48)$dBCVA, "+6.2 (5.8 / 6.6)", 3.7, 8.7, "pred", "Heier 2022")
  add("TENAYA/LUCERNE", "Aflibercept q8w: dBCVA week 48", S(ta, 48)$dBCVA, "+5.9 (5.1 / 6.6)", 3.4, 8.4, "pred", "Heier 2022")
  add("TENAYA/LUCERNE", "Faricimab: on q16w at week 48 (%)", asg[["16"]], "45.3 (45.7 / 44.9)", 35, 55, "cal", "Heier 2022")
  add("TENAYA/LUCERNE", "Faricimab: on q12w at week 48 (%)", asg[["12"]], "33.5 (34.0 / 32.9)", 24, 44, "cal", "Heier 2022")
  add("TENAYA/LUCERNE", "Faricimab: on q8w at week 48 (%)", asg[["8"]], "21.3 (20.3 / 22.2)", 13, 30, "cal", "Heier 2022")
  add("TENAYA/LUCERNE", "Faricimab: CST change week 48 (um)", S(tf, 48)$dCST, "-137", -160, -115, "pred", "Heier 2022")
  add("TENAYA/LUCERNE", "Aflibercept: CST change week 48 (um)", S(ta, 48)$dCST, "-130", -153, -108, "pred", "Heier 2022")

  pp <- amd_vpop(N, va_mean = 59.9, va_sd = 13, va_rng = c(23, 78), seed = 5)
  p12 <- amd_arm(pp, "afl8", 5, 3, 12, 48); p16 <- amd_arm(pp, "afl8", 5, 3, 16, 48); p2 <- amd_arm(pp, "afl2", 1, 3, 8, 48)
  add("PULSAR", "Aflibercept 8 mg q12w: dBCVA week 48", S(p12, 48)$dBCVA, "+6.7", 4.2, 9.2, "pred", "Lanzetta 2024")
  add("PULSAR", "Aflibercept 8 mg q16w: dBCVA week 48", S(p16, 48)$dBCVA, "+6.2", 3.7, 8.7, "pred", "Lanzetta 2024")
  add("PULSAR", "Aflibercept 2 mg q8w: dBCVA week 48", S(p2, 48)$dBCVA, "+7.6", 5.1, 10.1, "pred", "Lanzetta 2024")
  add("PULSAR", "8 mg q12w: interval maintained through week 48 (%)", S(p12, 48)$maint, "79", 70, 88, "pred", "Lanzetta 2024")
  add("PULSAR", "8 mg q16w: interval maintained through week 48 (%)", S(p16, 48)$maint, "77", 68, 86, "pred", "Lanzetta 2024")

  ## ---- geographic atrophy ----
  red <- function(cd, every, months, grate, sq = FALSE) {
    s0 <- amd_ga_sim(0, months = months, grate = grate); t1 <- amd_ga_sim(cd, every, months, grate = grate)
    g <- function(d) if (sq) tail(d$SQGA, 1) - d$SQGA[1] else tail(d$GAAREA, 1) - d$GAAREA[1]
    c(g(s0), 100 * (1 - g(t1) / g(s0)))
  }
  add("GA", "Sham GA growth over 12 months (mm^2), baseline 8.2 mm^2", red(1, 28, 12, 0.33)[1], "~1.9-2.0", 1.6, 2.3, "cal", "Heier 2023 (OAKS/DERBY)")
  add("GA", "Pegcetacoplan monthly: growth reduction month 12 (%)", red(1, 28, 12, 0.33)[2], "21 / 12 (OAKS / DERBY)", 12, 21, "cal", "Heier 2023")
  add("GA", "Pegcetacoplan every other month: reduction month 12 (%)", red(1, 56, 12, 0.33)[2], "16 / 11", 11, 16, "cal", "Heier 2023")
  add("GA", "Pegcetacoplan monthly: reduction month 24 (%)", red(1, 28, 24, 0.33)[2], "22 / 19", 19, 23, "cal", "Heier 2023")
  add("GA", "Pegcetacoplan every other month: reduction month 24 (%)", red(1, 56, 24, 0.33)[2], "18 / 16", 15, 19, "cal", "Heier 2023")
  add("GA", "Avacincaptad pegol monthly: sqrt-area growth reduction month 12 (%)", red(2, 28, 12, 0.39, TRUE)[2], "14 (GATHER2); 27.4 (GATHER1)", 14, 27.4, "cal", "Khanani 2023; Jaffe 2021")
  add("GA", "Sham sqrt-area growth (mm/yr)", red(2, 28, 12, 0.39, TRUE)[1], "0.392", 0.33, 0.45, "cal", "Khanani 2023")

  ## ---- intermediate AMD / AREDS ----
  a0 <- tail(amd_areds_sim(0)$PADV, 1); a1 <- tail(amd_areds_sim(1)$PADV, 1)
  add("AREDS", "Placebo: 5-year progression to advanced AMD, categories 3-4 (%)", 100 * a0, "~28", 23, 33, "cal", "AREDS 2001")
  add("AREDS", "Antioxidants + zinc vs placebo, odds ratio", (a1 / (1 - a1)) / (a0 / (1 - a0)), "0.66 (99 % CI 0.47-0.91)", 0.47, 0.91, "cal", "AREDS 2001")

  res <- do.call(rbind, rows)
  if (!is.null(file)) write.csv(res, file, row.names = FALSE)
  res
}

## =============================================================================
## Script mode: Rscript amd_mrgsolve_model.R
## =============================================================================
if (sys.nframe() == 0L && !interactive()) {
  cat("AMD QSP v2.0 -", length(mod@cmtL), "ODE states\n\n")
  cat("Typical-patient scenarios (week 52):\n")
  tab <- do.call(rbind, lapply(names(AMD_SCENARIOS), function(k) {
    o <- amd_run_scenario(k, weeks = 52, delta = 7); e <- o[o$time == 364, ]; b <- o[o$time == 0, ]
    data.frame(scenario = AMD_SCENARIOS[[k]]$label, injections = e$NDOSE,
               dBCVA = round(e$BCVA - b$BCVA, 1), CST = round(e$CSTUM), freeVEGF = signif(e$VEGFFREE, 2))
  }))
  print(tab, row.names = FALSE)
  t0 <- Sys.time()
  res <- amd_calibrate(300, file = file.path(amd_dir, "amd_calibration.csv"))
  cat("\nCalibration:", sum(res$within), "/", nrow(res), "targets within range (",
      round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s )\n")
  print(res[!res$within, c("group", "target", "model", "observed")], row.names = FALSE)
}
