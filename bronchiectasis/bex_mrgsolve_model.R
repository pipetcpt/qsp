## =============================================================================
##  Bronchiectasis (non-CF) QSP model v2.0 — mrgsolve
##  기관지 확장증 QSP 모델 v2.0
##
##  Rebuilt 2026-12-13 during the scheduled validation (see bex_validation_report.md).
##  v1 never compiled; patched, its untreated patient was not at rest (bacterial load
##  x50, airway damage -> -170, FEV1 -> 3,700 % predicted) and hourly PK constants ran
##  on a day axis.
##
##  Time unit: DAY. Disease states are relative to the patient's own untreated baseline
##  (= 1), so the untreated patient is an exact fixed point; absolute read-outs
##  (log10 CFU/mL, NE ug/mL, IL-8 ng/mL, FEV1 L) are captured from baseline covariates.
##  Two cumulative states (DMG = structural FEV1 loss, CUMH = expected exacerbations)
##  integrate the hazard and are the only states that move in an untreated patient.
##
##  Parameter tags: [LIT] literature value, [FIT Cn] fitted in bex_fit.R to calibration
##  target Cn (training population), [ASSUMED] structural assumption, not identifiable
##  from the data used here.
##
##  ODE states (25)
##   PK (13): AZG AZC AZP (azithromycin oral, 2-cmt)  BRG BRC BRP (brensocatib, 2-cmt)
##            ABL (inhaled antibiotic in airway sputum)  TOBC (systemic tobramycin)
##            CPG CPC (oral ciprofloxacin)  DNL (dornase alfa, airway)  OSM (osmotic agent)
##            XT (exacerbation trigger, dosed as an event)
##   PD (12): BP (planktonic bacteria) BB (biofilm bacteria) IL8 NEU (airway neutrophils)
##            T1 T2 T3 (neutrophil serine-protease content, marrow maturation transit)
##            NE (active sputum elastase) CIL (ciliary function) MUC (mucus burden)
##            DMG (cumulative structural FEV1 loss, L) CUMH (expected exacerbations)
## =============================================================================
suppressPackageStartupMessages(library(mrgsolve))

bex_code <- '
$PROB Bronchiectasis QSP v2.0 (day time unit; relative disease states)

$SET rtol = 1e-6, atol = 1e-10, maxsteps = 100000

$PARAM @annotated
// ---- patient covariates (idata) ----
B0L   : 7.0  : baseline sputum bacterial density, log10 CFU/mL
PA    : 1    : chronic P. aeruginosa infection (1/0)
NE0   : 10   : baseline active sputum neutrophil elastase (ug/mL) [ASSUMED within Chalmers 2017 range]
IL80  : 20   : baseline sputum IL-8 (ng/mL) [ASSUMED]
LAM0  : 2    : untreated exacerbation rate (events/yr)
FEV10 : 1.80 : baseline FEV1 (L)
DECL  : 55   : untreated FEV1 decline (mL/yr) [LIT Martinez-Garcia 2007 52.7; ASPEN placebo 62]
FDNA  : 0.2  : share of sputum viscosity due to extracellular DNA (non-CF low, CF ~1) [ASSUMED]
ETAAZ : 0    : IIV azithromycin CL (log)
ETABR : 0    : IIV brensocatib CL/F (log)

// ---- bacteria (relative to baseline total load) ----
RG    : 6.0  : bacterial growth rate in sputum (1/d) [ASSUMED]
KM    : 0.8  : mucociliary bacterial clearance at baseline MCC (1/d) [ASSUMED]
KN    : 1.2  : neutrophil killing at baseline neutrophils (1/d) [ASSUMED]
KA    : 0.2  : planktonic -> biofilm attachment (1/d) [ASSUMED]
KD    : 0.1  : biofilm -> planktonic dispersal (1/d) [ASSUMED]
FBF   : 0.02 : biofilm sensitivity to antibiotic kill relative to planktonic [ASSUMED, Hoiby 2010]
KXB   : 0    : extra bacterial clearance (1/d), used only to probe the load-risk gradient (check B6)
KMU_B : 0.5  : exponent of mucus burden on bacterial carrying capacity [ASSUMED]

// ---- inflammation ----
KIL   : 4.0  : IL-8 turnover (1/d) [ASSUMED]
IL8B  : 0.2  : share of baseline IL-8 production independent of bacteria/NE [ASSUMED]
NUB   : 0.1  : share of baseline neutrophil recruitment independent of IL-8 [ASSUMED]
MUB   : 0.4  : share of baseline mucin secretion independent of NE/neutrophils [ASSUMED]
AB    : 0.1  : IL-8 sensitivity to bacterial load (power) [ASSUMED; with GB reproduces the 1.20/log gradient]
AN    : 0.3  : IL-8 induction by NE (power; epithelial feed-forward) [ASSUMED]
KNU   : 0.7  : airway neutrophil turnover (1/d) [ASSUMED]
AI    : 1.0  : neutrophil recruitment sensitivity to IL-8 (power) [ASSUMED]
MTT   : 14.5 : NSP activation-to-release mean transit time (d) [LIT Palmer 2018: 348 h]
KNE   : 3.0  : sputum NE turnover (1/d) [ASSUMED]
KCI   : 0.05 : ciliary/epithelial recovery rate (1/d) [ASSUMED]
CN    : 0.3  : NE injury to ciliary function, target (1+CN)/(1+CN*NE) [ASSUMED]
KMU   : 0.5  : mucus turnover (1/d) [ASSUMED]
MN    : 0.3  : NE-driven mucin hypersecretion (power) [ASSUMED]
MD    : 0.3  : neutrophil (DNA/NET) contribution to mucus (power) [ASSUMED]

// ---- outcomes ----
GB    : 0.0194: exacerbation hazard exponent on bacterial load [FIT C1]
GN    : 0.0168: exacerbation hazard exponent on active NE [FIT C2]
GM    : 1.444: exacerbation hazard exponent on mucus burden [FIT C3]
HV    : 0.2  : share of baseline exacerbation hazard independent of airway state (viral, other) [ASSUMED]
DAGE  : 25   : ageing FEV1 decline not modified by disease activity (mL/yr) [ASSUMED]
WN    : 0.5  : share of disease-attributable decline driven by NE (rest by exacerbations) [ASSUMED]
CMU   : 0.10 : reversible FEV1 loss per unit excess mucus (L) [ASSUMED]

// ---- azithromycin (Foulds 1990; label) ----
KAAZ  : 12   : absorption (1/d) [LIT Tmax 2-3 h]
FAZ   : 0.37 : bioavailability [LIT Foulds 1990]
CLAZ  : 907  : clearance (L/d) = 630 mL/min [LIT]
VCAZ  : 250  : central volume (L) [ASSUMED, Vss 31 L/kg]
VPAZ  : 1920 : peripheral volume (L) [LIT Vss 31 L/kg x 70 kg minus Vc]
QAZ   : 1200 : intercompartmental CL (L/d) [ASSUMED, terminal t1/2 ~68 h]
EMAZ  : 0.80 : max macrolide inhibition of IL-8 and mucin secretion [ASSUMED]
EC50AZ: 0.05 : tissue-equilibrated concentration for half effect (mg/L) [ASSUMED]

// ---- brensocatib (Chalmers 2022 popPK; Palmer 2018 PD) ----
KABR  : 60   : first-order absorption (1/d) reproducing Tmax ~1.2 h [LIT Chalmers 2022 Tmax 1.1-1.3 h]
CLBR  : 134  : CL/F in patients (L/d) = 5.6 L/h (WILLOW AUC 1760 ng.h/mL at 10 mg) [LIT]
VCBR  : 196  : Vc/F (L) [LIT]
VPBR  : 80.6 : Vp/F (L) [LIT]
QBR   : 150  : Q/F (L/d) = 6.26 L/h [LIT]
IC50BR: 394  : DPP-1 -> NE activity IC50 (nM) [LIT Palmer 2018]
HBR   : 0.697: Hill coefficient [LIT Palmer 2018]
MWBR  : 418.5: molecular weight (g/mol)

// ---- inhaled antibiotic (regimen-specific; tobramycin defaults, Geller 2002) ----
FDEP  : 0.12 : fraction of nominal dose deposited in airway sputum [LIT Geller 2002 sputum Cmax 1237 ug/g]
VSP   : 0.03 : effective sputum volume (L) [ASSUMED]
KLA   : 7.0  : airway loss (1/d), t1/2 ~2.4 h [ASSUMED]
FABS  : 0    : share of airway loss absorbed into TOBC (0: the systemic 11.7 % is dosed directly, alveolar deposition) [LIT Geller 2002 F 11.7 %]
ECI   : 60   : sputum EC50 for kill (mg/L; ~25-30 x MIC, sputum antagonism) [ASSUMED]
HI    : 1.5  : Hill coefficient [ASSUMED]
KMAX  : 8.92 : maximum kill of planktonic bacteria (1/d) [FIT C4]
VTOB  : 21   : tobramycin V (L) [LIT 0.3 L/kg]
CLTOB : 144  : tobramycin CL (L/d) = 6 L/h [LIT]

// ---- oral ciprofloxacin (Begg 2000: sputum/plasma ~1) ----
KACP  : 48   : absorption (1/d) [LIT Tmax 1-1.5 h]
FCP   : 0.70 : bioavailability [LIT]
VCP   : 140  : volume (L) [LIT t1/2 ~4 h]
CLCP  : 576  : clearance (L/d) = 24 L/h [LIT]
ECCP  : 1.0  : sputum EC50 for kill (mg/L) [ASSUMED]

// ---- exacerbation trigger (viral / acquisition event; dosed into XT) ----
KXT   : 0.15 : trigger decay (1/d), t1/2 ~4.6 d [ASSUMED]
XK    : 9.0  : rise in bacterial carrying capacity per unit trigger [ASSUMED]
XI    : 1.0  : rise in IL-8 production per unit trigger [ASSUMED]

// ---- mucoactives ----
KDN   : 8.0  : dornase airway activity loss (1/d) [ASSUMED]
ECDN  : 0.5  : dornase airway amount for half effect (mg) [ASSUMED]
EDNV  : 1.0  : max MCC gain from DNA cleavage, scaled by FDNA [ASSUMED]
DNE   : 1.0  : max release of DNA-bound NE (fold increase - 1) [LIT Shah 1996: 2-fold in vitro]
KOS   : 6.0  : osmotic agent airway loss (1/d) [ASSUMED]
ECOS  : 100  : osmotic agent amount for half effect (mg) [ASSUMED]
EMOS  : 0.30 : max MCC gain from airway hydration [ASSUMED]

$CMT @annotated
AZG  : azithromycin gut (mg)
AZC  : azithromycin central (mg)
AZP  : azithromycin peripheral (mg)
BRG  : brensocatib gut (mg)
BRC  : brensocatib central (mg)
BRP  : brensocatib peripheral (mg)
ABL  : inhaled antibiotic in airway sputum (mg)
TOBC : systemic tobramycin (mg)
CPG  : ciprofloxacin gut (mg)
CPC  : ciprofloxacin central (mg)
DNL  : dornase alfa in airway (mg)
OSM  : inhaled osmotic agent in airway (mg)
XT   : exacerbation trigger (dimensionless)
BP   : planktonic bacteria (relative)
BB   : biofilm bacteria (relative)
IL8  : sputum IL-8 (relative)
NEU  : airway neutrophils (relative)
T1   : NSP content transit 1 (relative)
T2   : NSP content transit 2 (relative)
T3   : NSP content of released neutrophils (relative)
NE   : active sputum elastase (relative)
CIL  : ciliary function (relative)
MUC  : mucus burden (relative)
DMG  : cumulative structural FEV1 loss (L)
CUMH : expected exacerbations (cumulative)

$MAIN
double FB0  = KA / (KA + KD);              // biofilm share of the baseline load
BP_0 = 1.0 - FB0;  BB_0 = FB0;
IL8_0 = 1; NEU_0 = 1; T1_0 = 1; T2_0 = 1; T3_0 = 1; NE_0 = 1; CIL_0 = 1; MUC_0 = 1;
double KCAP0 = 1.0 / (1.0 - (KM + KN) / RG);   // carrying capacity giving an exact fixed point
double KTR = 3.0 / MTT;
double CLAZi = CLAZ * exp(ETAAZ);
double CLBRi = CLBR * exp(ETABR);

$ODE
// ---------------- PK ----------------
dxdt_AZG = -KAAZ * AZG;
dxdt_AZC = FAZ * KAAZ * AZG - CLAZi / VCAZ * AZC - QAZ / VCAZ * AZC + QAZ / VPAZ * AZP;
dxdt_AZP = QAZ / VCAZ * AZC - QAZ / VPAZ * AZP;
dxdt_BRG = -KABR * BRG;
dxdt_BRC = KABR * BRG - CLBRi / VCBR * BRC - QBR / VCBR * BRC + QBR / VPBR * BRP;
dxdt_BRP = QBR / VCBR * BRC - QBR / VPBR * BRP;
dxdt_ABL = -KLA * ABL;
dxdt_TOBC = FABS * KLA * ABL - CLTOB / VTOB * TOBC;
dxdt_CPG = -KACP * CPG;
dxdt_CPC = FCP * KACP * CPG - CLCP / VCP * CPC;
dxdt_DNL = -KDN * DNL;
dxdt_OSM = -KOS * OSM;
dxdt_XT  = -KXT * XT;

// ---------------- drug effects ----------------
double CAZT = AZP / VPAZ;                                   // tissue-equilibrated azithromycin (mg/L)
double EAZ  = EMAZ * CAZT / (EC50AZ + CAZT);
double CBRn = 1e6 * BRC / VCBR / MWBR;                      // nM
if (CBRn < 0) CBRn = 0;
double IBR  = pow(CBRn, HBR) / (pow(IC50BR, HBR) + pow(CBRn, HBR));
double CAB  = ABL / VSP; if (CAB < 0) CAB = 0;              // sputum mg/L
double KILL = KMAX * pow(CAB, HI) / (pow(ECI, HI) + pow(CAB, HI));
double CCP  = CPC / VCP; if (CCP < 0) CCP = 0;              // plasma = sputum (Begg 2000)
KILL += KMAX * CCP / (ECCP + CCP);
double EDN  = DNL / (ECDN + DNL);
double EOS  = EMOS * OSM / (ECOS + OSM);

// ---------------- disease ----------------
double MCCr = CIL * (1.0 + EOS + EDNV * FDNA * EDN) / 1.0;
double BT   = BP + BB;
double KCAP = KCAP0 * pow(MUC, KMU_B) * (1.0 + XK * XT);
double QS   = EAZ * PA;                                     // macrolide quorum-sensing inhibition (P. aeruginosa)
dxdt_BP = RG * BP * (1.0 - BT / KCAP) - (KM * MCCr + KN * NEU) * BP
          - KA * (1.0 - QS) * BP + KD * BB - (KILL + KXB) * BP;
dxdt_BB = KA * (1.0 - QS) * BP - KD * BB - FBF * KILL * BB;
double BTp  = BT > 1e-12 ? BT : 1e-12;
double NEp  = NE > 1e-9 ? NE : 1e-9;
double MUp  = MUC > 1e-9 ? MUC : 1e-9;
double IL8p = IL8 > 1e-9 ? IL8 : 1e-9;
double NEUp = NEU > 1e-9 ? NEU : 1e-9;
dxdt_IL8 = KIL * ((IL8B + (1.0 - IL8B) * pow(BTp, AB) * pow(NEp, AN)) * (1.0 + XI * XT) * (1.0 - EAZ) - IL8);
dxdt_NEU = KNU * (NUB + (1.0 - NUB) * pow(IL8p, AI) - NEU);
dxdt_T1  = KTR * ((1.0 - IBR) - T1);
dxdt_T2  = KTR * (T1 - T2);
dxdt_T3  = KTR * (T2 - T3);
dxdt_NE  = KNE * (NEU * T3 * (1.0 + DNE * EDN) - NE);
dxdt_CIL = KCI * ((1.0 + CN) / (1.0 + CN * NEp) - CIL);
dxdt_MUC = KMU * ((MUB + (1.0 - MUB) * pow(NEp, MN) * pow(NEUp, MD)) * (1.0 - EAZ) - MUC * MCCr);
double HR = HV + (1.0 - HV) * pow(BTp, GB) * pow(NEp, GN) * pow(MUp, GM);
dxdt_DMG  = (DAGE + (DECL - DAGE) * (WN * NE + (1.0 - WN) * HR)) / 365000.0;
dxdt_CUMH = LAM0 / 365.0 * HR;

$TABLE
double BTt = BP + BB; if (BTt < 1e-12) BTt = 1e-12;
capture LOGCFU = B0L + log10(BTt);
capture NEA    = NE0 * NE;                 // ug/mL
capture IL8C   = IL80 * IL8;               // ng/mL
capture HRX    = HV + (1.0 - HV) * pow(BTt, GB) * pow(NE > 1e-9 ? NE : 1e-9, GN) * pow(MUC > 1e-9 ? MUC : 1e-9, GM);
capture MCC    = CIL * (1.0 + EMOS * OSM / (ECOS + OSM) + EDNV * FDNA * DNL / (ECDN + DNL));
capture FEV1   = FEV10 - DMG - CMU * (MUC - 1.0);
capture FEV1D  = -DMG - CMU * (MUC - 1.0);         // change from baseline (L), incl. ageing
capture CAZP   = AZC / VCAZ;                       // azithromycin plasma (mg/L)
capture CAZT_  = AZP / VPAZ;
capture CBR    = 1000 * BRC / VCBR;                // brensocatib plasma (ng/mL)
capture IBRX   = pow(1e6 * (BRC > 0 ? BRC : 0) / VCBR / MWBR, HBR) /
                 (pow(IC50BR, HBR) + pow(1e6 * (BRC > 0 ? BRC : 0) / VCBR / MWBR, HBR));
capture CSPU   = ABL / VSP;                        // inhaled antibiotic in sputum (mg/L)
capture CTOB   = TOBC / VTOB;                      // serum tobramycin (mg/L)
capture CCIP   = CPC / VCP;                        // ciprofloxacin plasma = sputum (mg/L)
capture EAZX   = EMAZ * (AZP / VPAZ) / (EC50AZ + AZP / VPAZ);
'

bex <- mcode("bex_v2", bex_code, quiet = TRUE)

## -----------------------------------------------------------------------------
##  Fitted parameters (bex_fit.R writes bex_fit.csv; defaults above are the fitted values)
## -----------------------------------------------------------------------------
bex_fit <- local({
  here <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) ".")
  f <- c("bex_fit.csv", file.path(here, "bex_fit.csv"))
  f <- f[file.exists(f)][1]
  if (is.na(f)) list() else { x <- read.csv(f); as.list(setNames(x$value, x$param)) }
})

## -----------------------------------------------------------------------------
##  Regimens
## -----------------------------------------------------------------------------
## inhaled antibiotic products: nominal dose (mg), deposited fraction, airway loss, sputum EC50
bex_inhaled <- list(
  TIS = list(dose = 300, FDEP = 0.12, KLA = 7.0, ECI = 60,  FABS = 0),   # tobramycin 300 mg bid (Geller 2002)
  CMS = list(dose = 80,  FDEP = 0.12, KLA = 7.0, ECI = 16,  FABS = 0),      # colistimethate 1 MIU (~80 mg) bid (PROMIS)
  CIP = list(dose = 32.5, FDEP = 0.40, KLA = 7.0, ECI = 22, FABS = 0)       # ciprofloxacin DPI 32.5 mg bid (RESPIRE)
)
bex_regimens <- data.frame(
  key = c("PBO", "AZ250QD", "AZ500TIW", "AZ250TIW", "BRN10", "BRN25", "TIS28", "CMS", "CIP14", "CIP28",
          "DNASE", "MANN", "AZ_TIS", "AZ_BRN25", "EXAC", "EXAC_CIP"),
  label = c("Placebo / usual care", "Azithromycin 250 mg daily (BAT)", "Azithromycin 500 mg 3x/week (EMBRACE)",
            "Azithromycin 250 mg 3x/week", "Brensocatib 10 mg daily", "Brensocatib 25 mg daily",
            "Tobramycin inhalation 300 mg bid, 28 d on/off", "Colistimethate 1 MIU bid inhaled (PROMIS)",
            "Ciprofloxacin DPI 32.5 mg bid, 14 d on/off", "Ciprofloxacin DPI 32.5 mg bid, 28 d on/off",
            "Dornase alfa 2.5 mg bid (non-CF)", "Mannitol 400 mg bid inhaled",
            "Azithromycin 250 mg daily + tobramycin 28 d on/off", "Azithromycin 250 mg daily + brensocatib 25 mg",
            "Acute exacerbation (trigger), no antibiotic", "Acute exacerbation + ciprofloxacin 750 mg bid x 14 d from day 2"),
  inhaled = c(NA, NA, NA, NA, NA, NA, "TIS", "CMS", "CIP", "CIP", NA, NA, "TIS", NA, NA, NA),
  stringsAsFactors = FALSE)

bex_events <- function(key, days = 364) {
  e <- function(cmt, amt, start, ii, n) data.frame(time = start, amt = amt, cmt = cmt, evid = 1, ii = ii, addl = max(0, n - 1))
  nq <- function(ii, start = 0) max(1, ceiling((days - start) / ii))
  cyc <- function(cmt, amt, on, off) {        # bid on/off cycles
    st <- seq(0, days - 1, by = on + off)
    do.call(rbind, lapply(st, function(s) e(cmt, amt, s, 0.5, 2 * min(on, days - s))))
  }
  inh <- function(prod) bex_inhaled[[prod]]$dose
  switch(key,
    PBO = NULL,
    AZ250QD  = e("AZG", 250, 0, 1, nq(1)),
    AZ500TIW = rbind(e("AZG", 500, 0, 7, nq(7)), e("AZG", 500, 2, 7, nq(7, 2)), e("AZG", 500, 4, 7, nq(7, 4))),
    AZ250TIW = rbind(e("AZG", 250, 0, 7, nq(7)), e("AZG", 250, 2, 7, nq(7, 2)), e("AZG", 250, 4, 7, nq(7, 4))),
    BRN10 = e("BRG", 10, 0, 1, nq(1)),
    BRN25 = e("BRG", 25, 0, 1, nq(1)),
    TIS28 = rbind(cyc("ABL", inh("TIS"), 28, 28), cyc("TOBC", 0.117 * inh("TIS"), 28, 28)),
    CMS   = e("ABL", inh("CMS"), 0, 0.5, nq(0.5)),
    CIP14 = cyc("ABL", inh("CIP"), 14, 14),
    CIP28 = cyc("ABL", inh("CIP"), 28, 28),
    DNASE = e("DNL", 2.5, 0, 0.5, nq(0.5)),
    MANN  = e("OSM", 400, 0, 0.5, nq(0.5)),
    AZ_TIS = rbind(e("AZG", 250, 0, 1, nq(1)), cyc("ABL", inh("TIS"), 28, 28), cyc("TOBC", 0.117 * inh("TIS"), 28, 28)),
    AZ_BRN25 = rbind(e("AZG", 250, 0, 1, nq(1)), e("BRG", 25, 0, 1, nq(1))),
    EXAC = e("XT", 1, 0, 0, 1),
    EXAC_CIP = rbind(e("XT", 1, 0, 0, 1), e("CPG", 750, 2, 0.5, 28)),
    stop("unknown regimen ", key))
}
## deposited dose: the airway compartment receives FDEP x nominal (bioavailability on ABL)
bex_reg_par <- function(key) {
  p <- bex_regimens$inhaled[bex_regimens$key == key]
  if (length(p) == 0 || is.na(p)) return(list())
  x <- bex_inhaled[[p]]; list(FDEP = x$FDEP, KLA = x$KLA, ECI = x$ECI, FABS = x$FABS)
}

## -----------------------------------------------------------------------------
##  Virtual trial populations
##  lam = placebo exacerbation rate (/yr) of the trial; pa = share with chronic P. aeruginosa
## -----------------------------------------------------------------------------
bex_trials <- list(
  EMBRACE  = list(lam = 3.1,  pa = 0.10, weeks = 26, fev1 = 1.9),  # Wong 2012: 1.57 events / 6 mo on placebo
  BAT      = list(lam = 2.1,  pa = 0.10, weeks = 52, fev1 = 2.1),  # Altenburg 2013
  IPD      = list(lam = 2.2,  pa = 0.20, weeks = 52, fev1 = 2.0),  # Chalmers 2019 (EMBRACE, BAT, BLESS)
  ASPEN    = list(lam = 1.29, pa = 0.35, weeks = 52, fev1 = 1.9),  # Chalmers 2025
  WILLOW   = list(lam = 1.6,  pa = 0.35, weeks = 24, fev1 = 1.9),  # Chalmers 2020
  PROMIS   = list(lam = 0.95, pa = 1.00, weeks = 52, fev1 = 1.7),  # Haworth 2024 (PROMIS-I)
  RESPIRE1 = list(lam = 1.1,  pa = 0.55, weeks = 48, fev1 = 1.8),  # De Soyza 2018
  RESPIRE2 = list(lam = 0.7,  pa = 0.55, weeks = 48, fev1 = 1.8),  # Aksamit 2018
  TIS      = list(lam = 1.5,  pa = 1.00, weeks = 4,  fev1 = 1.6),  # Barker 2000 / Guan 2023 microbiology
  MANNITOL = list(lam = 1.7,  pa = 0.20, weeks = 52, fev1 = 1.9),  # Bilton 2014
  RHDNASE  = list(lam = 1.3,  pa = 0.20, weeks = 24, fev1 = 1.7)   # O'Donnell 1998
)
LAM_SHAPE <- 1.5   # gamma heterogeneity of the exacerbation rate [ASSUMED; matches ASPEN 40 % event-free on placebo]

bex_pop <- function(n, trial = "ASPEN", seed = 1) {
  s <- bex_trials[[trial]]; set.seed(seed)
  pa <- rbinom(n, 1, s$pa)
  data.frame(ID = seq_len(n), PA = pa,
             B0L = ifelse(pa == 1, rnorm(n, 7.2, 0.7), rnorm(n, 6.5, 0.9)),
             NE0 = exp(rnorm(n, log(10), 1.0)), IL80 = exp(rnorm(n, log(20), 0.6)),
             LAM0 = rgamma(n, LAM_SHAPE, LAM_SHAPE / s$lam),
             FEV10 = pmax(0.6, rnorm(n, s$fev1, 0.5)), DECL = pmax(DAGE_DEFAULT, rnorm(n, 55, 15)),
             FDNA = 0.2, ETAAZ = rnorm(n, 0, 0.3), ETABR = rnorm(n, 0, 0.35))
}
DAGE_DEFAULT <- 25

bex_params <- function(fit = bex_fit) { x <- fit[intersect(names(fit), names(param(bex)))]; if (length(x)) x else setNames(list(), character(0)) }

## simulate one regimen in a population
bex_sim <- function(key, pop, days = 364, delta = 7, fit = bex_fit, extra = list(), tgrid = NULL) {
  ev <- bex_events(key, days)
  pl <- modifyList(modifyList(bex_params(fit), bex_reg_par(key)), extra)
  m  <- if (length(pl)) param(bex, pl) else bex
  if (!is.null(ev)) {
    if (!all(is.na(bex_regimens$inhaled[bex_regimens$key == key]))) {
      fd <- param(m)$FDEP; ev$amt[ev$cmt == "ABL"] <- ev$amt[ev$cmt == "ABL"] * fd
    }
    ev <- do.call(rbind, lapply(pop$ID, function(i) cbind(ID = i, ev)))
  }
  tg <- if (is.null(tgrid)) sort(unique(c(seq(0, days, by = delta), days))) else tgrid
  out <- if (is.null(ev)) mrgsim(m, idata = pop, end = days, tgrid = tg, obsonly = TRUE)
         else mrgsim(m, data = ev[order(ev$ID, ev$time), ], idata = pop, end = days, tgrid = tg, obsonly = TRUE)
  as.data.frame(out)
}

## paired virtual trial: expected-count rate ratio, event-free share, FEV1 difference
bex_trial <- function(key, pop, days = 364, fit = bex_fit, extra = list(), subset = NULL, ref = "PBO") {
  a <- bex_sim(key, pop, days, 7, fit, extra); b <- bex_sim(ref, pop, days, 7, fit, extra)
  ids <- if (is.null(subset)) pop$ID else pop$ID[subset]
  ea <- a[a$time == days & a$ID %in% ids, ]; eb <- b[b$time == days & b$ID %in% ids, ]
  list(RR = sum(ea$CUMH) / sum(eb$CUMH),
       free_a = mean(exp(-ea$CUMH)), free_b = mean(exp(-eb$CUMH)),
       dFEV1_mL = 1000 * (mean(ea$FEV1D) - mean(eb$FEV1D)),
       fev1_b_mL = 1000 * mean(eb$FEV1D),
       dlog = mean(ea$LOGCFU) - mean(eb$LOGCFU),
       ne_ratio = exp(mean(log(ea$NE))), a = a, b = b)
}

bex_typical <- function() data.frame(ID = 1, PA = 1, B0L = 7.2, NE0 = 10, IL80 = 20, LAM0 = 2, FEV10 = 1.8,
                                     DECL = 55, FDNA = 0.2, ETAAZ = 0, ETABR = 0)
bex_run <- function(key, patient = bex_typical(), days = 364, delta = 1, fit = bex_fit, extra = list())
  bex_sim(key, patient, days, delta, fit, extra)

if (sys.nframe() == 0) {
  pt <- bex_typical()
  for (k in bex_regimens$key) {
    d <- if (grepl("^EXAC", k)) 42 else 364
    o <- bex_run(k, pt, d, 7); z <- o[nrow(o), ]
    cat(sprintf("%-9s log10 CFU %5.2f  NE %6.2f ug/mL  IL-8 %5.1f  MUC %4.2f  FEV1 %+5.0f mL  HR %.2f  events %.2f\n",
                k, z$LOGCFU, z$NEA, z$IL8C, z$MUC, 1000 * z$FEV1D, z$HRX, z$CUMH))
  }
}
