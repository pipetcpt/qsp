## =============================================================================
##  Bladder cancer (urothelial carcinoma, UC) — QSP model v2.0 (mrgsolve)
##  방광암(요로상피암) QSP 모델 v2.0
##
##  Rebuilt during the 2026-12-13 validation (see blca_validation_report.md).
##  v1 (20 compartments) did not compile; once patched its untreated SLD reached
##  1.7e46 mm in a year, pembrolizumab had an hourly clearance (t1/2 ~2.5 h), and
##  BCG / GC / enfortumab vedotin runs returned NaN.
##
##  Usage
##    source("blca_mrgsolve_model.R")          # compiles `blca`, defines helpers
##    blca_run("gc_q4w")                       # typical metastatic patient
##    blca_trial("pembro", n = 300, line = 2)  # virtual trial -> ORR / PFS / OS
##    blca_nmibc_trial("bcg_maint", n = 400)   # NMIBC recurrence after TURBT
##  Calibration / validation: Rscript blca_validation.R
##
##  Structure (time unit = day; 32 ODE states)
##   PK (13): cisplatin (ultrafilterable), gemcitabine, pembrolizumab 2-cmt,
##            atezolizumab 2-cmt, erdafitinib depot+central, enfortumab vedotin
##            (ADC) 2-cmt + released MMAE, intravesical BCG lumen + bladder wall.
##   Metastatic tumour (9): drug-sensitive, drug-resistant and immune-escaped tumour volume
##            (relative to baseline), intratumoral CD8 effector activity, IFN-g,
##            PD-L1, suppressive TME (Treg/MDSC/TGF-b), RECIST nadir, progression
##            latch (treatment stops at progression).
##   Survival (1): cumulative death hazard, tumour-burden driven.
##   Toxicity (6): Friberg neutrophil chain (5) for gemcitabine/cisplatin,
##            serum phosphate for erdafitinib (FGFR1 in kidney).
##   NMIBC (3): BCG-induced innate/Th1 activity, BCG immune memory, residual
##            tumour after TURBT (1 = cystoscopically detectable recurrence).
##
##  Design principles
##   1. With no drug and KG = 0 every state is a fixed point (check S1).
##   2. Drug effects act at their targets: DNA damage (cis/gem), Nectin-4-
##      delivered MMAE (EV), FGFR (erdafitinib, FGFR-altered only), PD-1/PD-L1
##      blockade lifting the PD-L1 brake on CD8 killing. There is no per-drug
##      "ORR" term; response emerges in a virtual population.
##   3. Response heterogeneity: immune-killing potential (IMMG, heavy-tailed),
##      resistant fraction (FR), drug sensitivities (SCH, SEV, SERD) are
##      sampled per patient (blca_vpop()).
##   4. Each fitted parameter is fitted to one published number; tags in the
##      comments: [LIT] literature/label, [FIT Cx] fitted (see validation),
##      [ASSUMED] structural assumption.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
})

blca_code <- '
$PROB Bladder cancer (urothelial carcinoma) QSP v2.0 - time unit: day

$PARAM
// ---------------- patient ------------------------------------------------
TYPE  = 1      // 1 = metastatic UC, 2 = NMIBC after TURBT
WT    = 75     // kg
BSA   = 1.9    // m2
FGFR  = 0      // 1 = FGFR2/3 altered (~20% of mUC) [LIT Loriot 2019]
SLD0  = 75     // mm, baseline sum of longest diameters [ASSUMED, typical mUC]
KG    = 0.016  // 1/d, net untreated volume growth (median; vpop log-normal) [ASSUMED; checked S5, H21]
FR    = 0.0026 // drug-resistant fraction at start (median; vpop logit-normal) [FIT C7]
FE    = 0.001  // immune-escaped fraction (B2M/HLA/JAK loss; median, vpop logit-normal) [ASSUMED]
SCH   = 1      // chemo sensitivity multiplier (vpop)
SEV   = 1      // Nectin-4/MMAE sensitivity multiplier (vpop)
SERD  = 1      // FGFR dependence multiplier (vpop)
IMMG  = 1.027 // baseline immune kill / net growth (vpop, heavy tail) [FIT C1]
H0    = 0.000634 // 1/d death hazard at baseline burden (set by line) [FIT C10/C11]
BETA  = 1.0    // hazard ~ (tumour volume)^BETA [ASSUMED]
ANC0  = 4.5    // 10^9/L baseline neutrophils
PO40  = 3.5    // mg/dL baseline phosphate

// ---------------- NMIBC (TYPE 2) -----------------------------------------
TB0   = 0.02   // residual tumour after TURBT, relative to detection (=1)
KF    = 1e-4   // 1/d new-tumour seeding from the field-cancerised urothelium [ASSUMED]
KGB   = 0.0086 // 1/d residual tumour growth (median) [FIT C12]
BCGS  = 1      // individual BCG responsiveness (vpop log-normal)

// ---------------- PK: cisplatin (ultrafilterable) -------------------------
CLCIS = 576    // L/d (24 L/h); t1/2 ~35 min [LIT label: initial t1/2 20-30 min]
VCIS  = 20     // L

// ---------------- PK: gemcitabine ----------------------------------------
CLGEM = 1680   // L/d (70 L/h) [LIT label: CL 30-90 L/h/m2 depending on age/sex]
VGEM  = 95     // L (50 L/m2 short infusion) [LIT label]

// ---------------- PK: pembrolizumab [LIT Ahamadi 2017] --------------------
CLPEM = 0.22   // L/d
V1PEM = 3.48   // L
QPEM  = 0.795  // L/d
V2PEM = 4.06   // L
EC50PEM = 0.5  // ug/mL, PD-1 occupancy (saturating >= 1 mg/kg) [ASSUMED from Patnaik 2015]

// ---------------- PK: atezolizumab [LIT Stroh 2017] -----------------------
CLATZ = 0.200  // L/d
V1ATZ = 3.28   // L
QATZ  = 0.546  // L/d
V2ATZ = 3.63   // L
EC50ATZ = 0.5  // ug/mL PD-L1 occupancy [ASSUMED; >= 1 mg/kg saturating]

// ---------------- PK: erdafitinib [LIT label: t1/2 59 h, AUCss 29268 ng.h/mL @8 mg]
KAERD = 12     // 1/d (tmax 2.5 h)
CLERD = 7.44   // L/d (0.31 L/h apparent)
VERD  = 26     // L apparent

// ---------------- PK: enfortumab vedotin [LIT label] ----------------------
CLEV  = 2.64   // L/d ADC (0.11 L/h)
V1EV  = 3.1    // L (Cmax 28 ug/mL after 1.25 mg/kg)
QEV   = 12     // L/d [FIT P1: terminal t1/2 3.6 d]
V2EV  = 9.7    // L (Vss 12.8 L)
FMMAE = 0.016  // mass fraction of ADC clearance released as free MMAE (DAR ~3.8)
CLMM  = 50.6   // L/d free MMAE (2.11 L/h)
VMM   = 44     // L [FIT P2: MMAE Cmax 5.5 ng/mL]

// ---------------- PK: intravesical BCG ------------------------------------
KVOID = 8.3    // 1/d, voided after ~2 h dwell
KATT  = 0.44   // 1/d attachment to urothelium (~5% of dose) [ASSUMED]
KW    = 0.17   // 1/d loss of wall-associated BCG (t1/2 ~4 d) [ASSUMED]

// ---------------- PD: cytotoxic / targeted kill ---------------------------
SLCIS = 1.020  // 1/d per ug/mL ultrafilterable cisplatin [FIT C2, cis:gem ratio fixed 5:1]
SLGEM = 0.204  // 1/d per ug/mL gemcitabine [FIT C2]
EMAXEV = 0.06196 // 1/d maximal Nectin-4/MMAE kill [FIT C3]
EC50EV = 5     // ug/mL ADC [ASSUMED]
EMAXERD = 0.03579 // 1/d maximal kill in FGFR-altered tumour [FIT C4]
EC50ERD = 400  // ng/mL total erdafitinib [ASSUMED]

// ---------------- PD: immune / checkpoint ---------------------------------
PHI   = 0.75   // fraction of CD8 kill blocked by PD-L1 at baseline [ASSUMED]
ERO   = 1.0    // CD8 expansion at full PD-1/PD-L1 blockade (x baseline) [ASSUMED]
EICD  = 200.3  // CD8 drive per unit immunogenic kill rate (1/d) [FIT C5]
WEV   = 1.0    // ICD weight of MMAE kill [ASSUMED]
WCH   = 0.25   // ICD weight of cis/gem kill [ASSUMED]
KCTL  = 0.10   // 1/d CD8 effector turnover [ASSUMED]
KIFN  = 1.0    // 1/d IFN-g follows CD8 [ASSUMED]
KPDL  = 0.3    // 1/d PD-L1 follows IFN-g [ASSUMED]
KTR   = 0.05   // 1/d suppressive TME follows tumour burden [ASSUMED]
TRG   = 0.3    // exponent, suppression ~ V^TRG [ASSUMED]
VMAXR = 30     // carrying capacity, x baseline volume [ASSUMED]

// ---------------- toxicity -------------------------------------------------
MTT   = 5.2    // d, Friberg mean transit time [LIT Friberg 2002]
GAM   = 0.16   // Friberg feedback exponent [LIT Friberg 2002]
SLANC = 1.225  // per ug/mL gemcitabine (short exposure) [FIT C9]
RCIS  = 0.5    // cisplatin myelotoxic weight relative to gem per ug/mL [ASSUMED]
KPO4  = 0.5    // 1/d phosphate turnover [ASSUMED]
EMAXP = 1.0    // max fractional rise of phosphate [ASSUMED]
EC50P = 900    // ng/mL [ASSUMED; see H-check on hyperphosphataemia]

// ---------------- NMIBC immune ---------------------------------------------
BW50  = 0.05   // wall BCG giving half-maximal innate activation [ASSUMED]
KINN  = 1.0    // 1/d innate/Th1 cytokine turnover [ASSUMED]
KMEM  = 0.10   // 1/d memory build-up per unit innate activity [ASSUMED]
KMOUT = 0.0077 // 1/d memory decay (t1/2 90 d) [ASSUMED]
AMEM  = 1.0    // memory amplification of innate response to re-instillation [ASSUMED]
KB    = 1.499  // 1/d kill per unit (innate + memory) activity [FIT C13]
WMEM  = 1.0    // weight of memory in kill [ASSUMED]

$CMT
CIS GEM PEM1 PEM2 ATZ1 ATZ2 ERDG ERD EV1 EV2 MMAE BCGL BCGW
TS TR TE CTL IFN PDL1 TSUP NAD PRG
CUMH
PROL TR1 TR2 TR3 CIRC PO4
INN MEM TB

$MAIN
TS_0   = (TYPE == 1) ? (1.0 - FR - FE) : 0.0;
TR_0   = (TYPE == 1) ? FR : 0.0;
TE_0   = (TYPE == 1) ? FE : 0.0;
CTL_0  = 1.0; IFN_0 = 1.0; PDL1_0 = 1.0; TSUP_0 = 1.0; NAD_0 = 1.0;
PROL_0 = ANC0; TR1_0 = ANC0; TR2_0 = ANC0; TR3_0 = ANC0; CIRC_0 = ANC0;
PO4_0  = PO40;
TB_0   = (TYPE == 2) ? TB0 : 0.0;
double KGM = (TYPE == 1) ? KG : 0.0;

$ODE
// ---------- concentrations ----------
double Ccis = CIS / VCIS;                 // ug/mL
double Cgem = GEM / VGEM;                 // ug/mL
double Cpem = PEM1 / V1PEM;               // ug/mL
double Catz = ATZ1 / V1ATZ;               // ug/mL
double Cerd = 1000.0 * ERD / VERD;        // ng/mL
double Cadc = EV1 / V1EV;                 // ug/mL
double Cmm  = 1000.0 * MMAE / VMM;        // ng/mL

// ---------- PK ----------
dxdt_CIS  = -CLCIS / VCIS * CIS;
dxdt_GEM  = -CLGEM / VGEM * GEM;
dxdt_PEM1 = -(CLPEM + QPEM) / V1PEM * PEM1 + QPEM / V2PEM * PEM2;
dxdt_PEM2 =  QPEM / V1PEM * PEM1 - QPEM / V2PEM * PEM2;
dxdt_ATZ1 = -(CLATZ + QATZ) / V1ATZ * ATZ1 + QATZ / V2ATZ * ATZ2;
dxdt_ATZ2 =  QATZ / V1ATZ * ATZ1 - QATZ / V2ATZ * ATZ2;
dxdt_ERDG = -KAERD * ERDG;
dxdt_ERD  =  KAERD * ERDG - CLERD / VERD * ERD;
dxdt_EV1  = -(CLEV + QEV) / V1EV * EV1 + QEV / V2EV * EV2;
dxdt_EV2  =  QEV / V1EV * EV1 - QEV / V2EV * EV2;
dxdt_MMAE =  FMMAE * CLEV * Cadc - CLMM / VMM * MMAE;
dxdt_BCGL = -(KVOID + KATT) * BCGL;
dxdt_BCGW =  KATT * BCGL - KW * BCGW;

// ---------- target engagement ----------
double ON  = 1.0;   // dosing stops at assessed progression (handled in blca_trial); PRG is a readout
double ROp = Cpem / (EC50PEM + Cpem);
double ROa = Catz / (EC50ATZ + Catz);
double RO  = ON * ((ROp > ROa) ? ROp : ROa);
double Kcis = ON * SLCIS * SCH * Ccis;
double Kgem = ON * SLGEM * SCH * Cgem;
double Kev  = ON * EMAXEV * SEV * Cadc / (EC50EV + Cadc);
double Kerd = ON * FGFR * EMAXERD * SERD * Cerd / (EC50ERD + Cerd);
double KCYT = Kcis + Kgem + Kev + Kerd;

// ---------- immune checkpoint ----------
double PEFF = PDL1 * (1.0 - RO);                     // unblocked PD-L1
double INH  = PHI * PEFF / (PHI * PEFF + 1.0 - PHI); // = PHI at baseline
double GAIN = CTL * (1.0 - INH) / (1.0 - PHI);       // = 1 at baseline
double ICD  = WEV * Kev + WCH * (Kcis + Kgem);
double V    = TS + TR + TE;
double Vp   = (V > 1e-12) ? V : 1e-12;
double KIM0 = KGM * IMMG;                            // baseline immune kill
double LOGF = KGM * (1.0 - V / VMAXR);

// ---------- metastatic tumour ----------
dxdt_TS   = (LOGF + KIM0 - KIM0 * GAIN - KCYT) * TS;
dxdt_TR   = (LOGF + KIM0 - KIM0 * GAIN) * TR;
dxdt_TE   = (LOGF - KCYT) * TE;                 // escaped clone: net growth, no extra immune kill, drug-sensitive
dxdt_CTL  = KCTL * ((1.0 + ERO * RO + EICD * ICD) / TSUP - CTL);
dxdt_IFN  = KIFN * (CTL - IFN);
dxdt_PDL1 = KPDL * (IFN - PDL1);
dxdt_TSUP = (TYPE == 1) ? KTR * (pow(Vp, TRG) - TSUP) : 0.0;
double SLDr = pow(Vp, 1.0 / 3.0);
dxdt_NAD  = (SLDr < NAD) ? -50.0 * (NAD - SLDr) : 0.0;
double PCND = (TYPE == 1 && SLDr >= 1.2 * NAD && (SLDr - NAD) * SLD0 >= 5.0) ? 1.0 : 0.0;
dxdt_PRG  = 20.0 * PCND * (1.0 - PRG);
dxdt_CUMH = (TYPE == 1) ? H0 * pow(Vp, BETA) : 0.0;

// ---------- neutrophils (Friberg 2002) ----------
double KTRN = 4.0 / MTT;
double EDRG = SLANC * (Cgem + RCIS * Ccis);
double FB   = pow(ANC0 / ((CIRC > 1e-6) ? CIRC : 1e-6), GAM);
dxdt_PROL = KTRN * PROL * ((1.0 - EDRG) * FB - 1.0);
dxdt_TR1  = KTRN * (PROL - TR1);
dxdt_TR2  = KTRN * (TR1 - TR2);
dxdt_TR3  = KTRN * (TR2 - TR3);
dxdt_CIRC = KTRN * (TR3 - CIRC);

// ---------- phosphate (FGFR1 blockade in proximal tubule) ----------
dxdt_PO4 = KPO4 * (PO40 * (1.0 + EMAXP * Cerd / (EC50P + Cerd)) - PO4);

// ---------- NMIBC: BCG immunotherapy ----------
double ACT = BCGW / (BW50 + BCGW);
dxdt_INN = KINN * (ACT * (1.0 + AMEM * MEM) - INN);
dxdt_MEM = KMEM * INN - KMOUT * MEM;
double KBK = KB * BCGS * (INN + WMEM * MEM);
dxdt_TB  = (TYPE == 2 ? KF : 0.0) + (KGB - KBK) * TB;

$TABLE
double VT     = TS + TR + TE;
double SLD    = SLD0 * pow((VT > 1e-12) ? VT : 1e-12, 1.0 / 3.0);
double SLDCHG = 100.0 * (SLD / SLD0 - 1.0);
double VREL   = VT;
double CCIS = CIS / VCIS;
double CGEM = GEM / VGEM;
double CPEM = PEM1 / V1PEM;
double CATZ = ATZ1 / V1ATZ;
double CERD = 1000.0 * ERD / VERD;
double CADC = EV1 / V1EV;
double CMMAE = 1000.0 * MMAE / VMM;
double ROPD1 = CPEM / (EC50PEM + CPEM);
double ROPDL1 = CATZ / (EC50ATZ + CATZ);
double ANC  = CIRC;
double SURV = exp(-CUMH);
double NMP22 = 3.0 + 12.0 * TB;            // U/mL; > 10 U/mL ~ positive [ASSUMED scale]
double RECUR = (TB >= 1.0) ? 1.0 : 0.0;

$CAPTURE SLD SLDCHG VREL CCIS CGEM CPEM CATZ CERD CADC CMMAE ROPD1 ROPDL1 ANC SURV NMP22 RECUR
'

blca <- mcode("blca_qsp_v2", blca_code, quiet = TRUE)

## -----------------------------------------------------------------------------
## Regimens (doses in the units of the dosing compartment; t in days)
## -----------------------------------------------------------------------------
.blca_bsa <- 1.9; .blca_wt <- 75
.cm <- function(x) which(names(init(blca)) == x)

blca_dose <- function(cmt, amt, times, dur = 0) {
  d <- data.frame(time = times, cmt = .cm(cmt), amt = amt, evid = 1,
                  rate = if (dur > 0) amt / dur else 0)
  d
}

## gemcitabine 1000 mg/m2 d1,8,15 + cisplatin 70 mg/m2 d2, q28d x6 (von der Maase 2000)
reg_gc_q4w <- function(cycles = 6) {
  st <- (seq_len(cycles) - 1) * 28
  rbind(blca_dose("GEM", 1000 * .blca_bsa, as.vector(outer(c(0, 7, 14), st, "+")), 0.5 / 24),
        blca_dose("CIS", 70 * .blca_bsa, st + 1, 1 / 24))
}
## gemcitabine 1000 mg/m2 d1,8 + cisplatin 70 mg/m2 d1, q21d x6 (EV-302 comparator)
reg_gc_q3w <- function(cycles = 6) {
  st <- (seq_len(cycles) - 1) * 21
  rbind(blca_dose("GEM", 1000 * .blca_bsa, as.vector(outer(c(0, 7), st, "+")), 0.5 / 24),
        blca_dose("CIS", 70 * .blca_bsa, st, 1 / 24))
}
reg_pembro <- function(days = 730, dose = 200, q = 21) blca_dose("PEM1", dose, seq(0, days - 1, by = q), 0.5 / 24)
reg_atezo  <- function(days = 730, dose = 1200, q = 21) blca_dose("ATZ1", dose, seq(0, days - 1, by = q), 1 / 24)
reg_erda   <- function(days = 730, dose = 8) blca_dose("ERDG", dose, seq(0, days - 1, by = 1))
reg_ev     <- function(days = 730, mgkg = 1.25) {
  st <- seq(0, days - 1, by = 28)
  blca_dose("EV1", min(mgkg * .blca_wt, 125), as.vector(outer(c(0, 7, 14), st, "+")), 0.5 / 24)
}
reg_ev_pembro <- function(days = 1095) {
  st <- seq(0, days - 1, by = 21)
  rbind(blca_dose("EV1", 1.25 * .blca_wt, as.vector(outer(c(0, 7), st, "+")), 0.5 / 24),
        blca_dose("PEM1", 200, st[st < 735], 0.5 / 24))   # pembrolizumab max 35 cycles
}
## KEYNOTE-361-like: GC q21d x6 + pembrolizumab 200 mg q3w (max 35 cycles); added by the
## 2026-12-13 cross-check as a falsifier (the trial was negative)
reg_gc_pembro <- function(days = 1095) {
  st <- seq(0, days - 1, by = 21)
  rbind(reg_gc_q3w(), blca_dose("PEM1", 200, st[st < 735], 0.5 / 24))
}
## BCG: induction 6 weekly instillations starting 2-3 weeks after TURBT; SWOG 8507 maintenance:
## 3 weekly instillations at months 3, 6, 12, 18, 24, 30, 36 (Lamm 2000)
reg_bcg_induction <- function() blca_dose("BCGL", 1, 14 + 7 * (0:5))
reg_bcg_maint <- function() {
  m <- c(3, 6, 12, 18, 24, 30, 36) * 30.44 + 14 + 35
  rbind(reg_bcg_induction(), blca_dose("BCGL", 1, as.vector(outer(c(0, 7, 14), m, "+"))))
}

blca_regimens <- data.frame(
  key = c("none", "gc_q4w", "gc_q3w", "pembro", "pembro400q6w", "atezo", "erda", "ev",
          "ev_pembro", "turbt_only", "bcg_induction", "bcg_maint", "gc_pembro"),
  label = c("Untreated (best supportive care)",
            "Gemcitabine + cisplatin q28d x6 (von der Maase)",
            "Gemcitabine + cisplatin q21d x6",
            "Pembrolizumab 200 mg q3w",
            "Pembrolizumab 400 mg q6w",
            "Atezolizumab 1200 mg q3w",
            "Erdafitinib 8 mg QD (FGFR-altered)",
            "Enfortumab vedotin 1.25 mg/kg d1,8,15 q28d",
            "Enfortumab vedotin d1,8 + pembrolizumab q3w",
            "NMIBC: TURBT alone",
            "NMIBC: TURBT + BCG induction (6 weekly)",
            "NMIBC: TURBT + BCG induction + SWOG maintenance",
            "Gemcitabine + cisplatin q21d x6 + pembrolizumab q3w (KEYNOTE-361)"),
  type = c(1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 1),
  stringsAsFactors = FALSE)

blca_events <- function(key, days = 730) {
  d <- switch(key,
    none = , turbt_only = NULL,
    gc_q4w = reg_gc_q4w(), gc_q3w = reg_gc_q3w(),
    pembro = reg_pembro(days), pembro400q6w = reg_pembro(days, 400, 42),
    atezo = reg_atezo(days), erda = reg_erda(days), ev = reg_ev(days),
    ev_pembro = reg_ev_pembro(days), gc_pembro = reg_gc_pembro(days),
    bcg_induction = reg_bcg_induction(), bcg_maint = reg_bcg_maint(),
    stop("unknown regimen: ", key))
  if (!is.null(d)) { d <- d[d$time < days, ]; d <- d[order(d$time), ] }
  d
}

## -----------------------------------------------------------------------------
## Single typical patient
## -----------------------------------------------------------------------------
blca_run <- function(key = "none", days = 730, delta = 1, param = list(), end = days) {
  reg <- blca_regimens[blca_regimens$key == key, ]
  p <- modifyList(list(TYPE = reg$type, FGFR = as.numeric(key == "erda")), param)
  m <- param(blca, p)
  d <- blca_events(key, days)
  if (is.null(d)) {
    out <- mrgsim(m, end = end, delta = delta)
  } else {
    d$ID <- 1
    out <- mrgsim(m, data = d, end = end, delta = delta, obsonly = TRUE)
  }
  as.data.frame(out)
}

## -----------------------------------------------------------------------------
## Virtual populations
## -----------------------------------------------------------------------------
## Line of therapy sets the baseline death hazard; heterogeneity is shared.
blca_pop <- list(
  KG_med = 0.016, KG_sd = 0.6,        # log-normal; median volume doubling 43 d [ASSUMED]
  FR_med = 0.00263, FR_sd = 2.0,      # logit-normal drug-resistant fraction (x0.9) [FIT C7]
  FE_med = 0.001, FE_sd = 1.5,        # logit-normal immune-escaped fraction (x0.09) [ASSUMED]
  SCH_sd = 0.7, SEV_sd = 0.7, SERD_sd = 0.7,
  PHENO_P = c(inflamed = 0.27, excluded = 0.47, desert = 0.26),   # Mariathasan 2018 (IMvigor210)
  PHENO_F = c(inflamed = 1, excluded = 0.03, desert = 0.01),      # immune potential multiplier [ASSUMED]
  IMMG_med = 1.027, IMMG_sd = 1.0,  # immune potential of inflamed tumours [FIT C1]
  SLD_med = 75, SLD_sd = 0.5,
  H0 = c(`1` = 0.0006341, `2` = 0.0004717, `3` = 0.0004717),   # [FIT C10, C11]
  ANC_sd = 0.25, PO4_sd = 0.12,
  TB0_med = 0.02, TB0_sd = 1.5, KGB_med = 0.008616, KGB_sd = 0.5, BCGS_sd = 2.0)

blca_vpop <- function(n, line = 1, fgfr = 0, seed = 1, pop = blca_pop) {
  set.seed(seed)
  z <- matrix(rnorm(n * 9), n)
  data.frame(ID = seq_len(n), TYPE = 1, FGFR = fgfr,
    KG   = pop$KG_med * exp(pop$KG_sd * z[, 1]),
    FR   = 0.9 * plogis(qlogis(pop$FR_med) + pop$FR_sd * z[, 2]),
    FE   = 0.09 * plogis(qlogis(pop$FE_med / 0.09) + pop$FE_sd * z[, 9]),
    SCH  = exp(pop$SCH_sd * z[, 3] - pop$SCH_sd^2 / 2),
    SEV  = exp(pop$SEV_sd * z[, 4] - pop$SEV_sd^2 / 2),
    SERD = exp(pop$SERD_sd * z[, 5] - pop$SERD_sd^2 / 2),
    IMMG = pop$IMMG_med * exp(pop$IMMG_sd * z[, 6]) *
           unname(pop$PHENO_F[sample(names(pop$PHENO_P), n, TRUE, pop$PHENO_P)]),
    SLD0 = pmax(15, pop$SLD_med * exp(pop$SLD_sd * z[, 7])),
    ANC0 = 4.5 * exp(pop$ANC_sd * z[, 8]),
    PO40 = 3.5 * exp(pop$PO4_sd * rnorm(n)),
    H0   = unname(pop$H0[as.character(line)]),
    EDEATH = rexp(n))
}

blca_vpop_nmibc <- function(n, seed = 1, pop = blca_pop) {
  set.seed(seed)
  data.frame(ID = seq_len(n), TYPE = 2,
    TB0  = pop$TB0_med * exp(pop$TB0_sd * rnorm(n)),
    KGB  = pop$KGB_med * exp(pop$KGB_sd * rnorm(n)),
    BCGS = exp(pop$BCGS_sd * rnorm(n) - pop$BCGS_sd^2 / 2))
}

## -----------------------------------------------------------------------------
## Virtual trials
##   ORR  : confirmed (two consecutive assessments with SLD <= -30 %)
##   PFS  : first assessment with SLD >= 1.2 x nadir and +5 mm, or death
##   OS   : first time cumulative hazard exceeds the patient's Exp(1) draw
##   Assessments every 9 weeks in year 1, every 12 weeks thereafter.
## -----------------------------------------------------------------------------
blca_assess_times <- function(days) {
  a <- seq(63, 378, 63)
  if (days >= 462) a <- c(a, seq(462, days, 84))
  a[a <= days]
}

blca_sim_pop <- function(key, idata, days, delta = 7, mod = blca, extra_par = list(), stop_at = NULL) {
  ## stop_at: optional per-ID time after which no further doses are given
  d <- blca_events(key, days)
  m <- if (length(extra_par)) param(mod, extra_par) else mod
  tg <- sort(unique(c(seq(0, days, delta), blca_assess_times(days))))
  keep <- intersect(names(idata), names(param(m)))
  dd <- NULL
  if (!is.null(d)) {
    dd <- merge(data.frame(ID = idata$ID), d, by = NULL)
    if (!is.null(stop_at)) dd <- dd[dd$time < stop_at[match(dd$ID, idata$ID)], ]
    dd <- dd[order(dd$ID, dd$time), ]
    if (!nrow(dd)) dd <- NULL
  }
  out <- if (is.null(dd)) mrgsim(m, idata = idata[, c("ID", keep)], end = -1, add = tg)
         else mrgsim(m, data = dd, idata = idata[, c("ID", keep)], end = -1, add = tg, obsonly = TRUE)
  as.data.frame(out)
}

## assessment-based RECIST evaluation of one simulated patient
.blca_eval <- function(x, ed, at) {
  cumh <- -log(pmax(x$SURV, 1e-300))
  os <- if (any(cumh >= ed)) x$time[which(cumh >= ed)[1]] else Inf
  a <- x[x$time %in% at & x$time < os, ]
  chg <- a$SLDCHG; sl <- a$SLD
  resp <- if (length(chg) >= 2) any(chg[-1] <= -30 & chg[-length(chg)] <= -30) else FALSE
  ## CR: all target lesions below measurable size, operationalised as SLD < 10 mm (confirmed)
  cr <- if (length(sl) >= 2) any(sl[-1] < 10 & sl[-length(sl)] < 10) else FALSE
  prog <- Inf
  if (nrow(a)) {
    nadir <- cummin(c(x$SLD[1], a$SLD))[-(nrow(a) + 1)]
    pr <- which(a$SLD >= 1.2 * nadir & a$SLD - nadir >= 5)
    if (length(pr)) prog <- a$time[pr[1]]
  }
  dor <- if (resp) min(prog, os) - a$time[which(chg <= -30)[1]] else NA
  data.frame(resp = resp, cr = cr, best = if (length(chg)) min(chg) else NA,
             prog = prog, os = os, pfs = min(prog, os), dor = dor,
             anc_nadir = min(x$ANC), po4_max = max(x$PO4))
}

## Two passes: (1) full schedule to find the assessment at which each patient progresses;
## (2) re-simulate with dosing stopped at that assessment (as in the trials) for OS/toxicity.
blca_trial <- function(key, n = 300, line = 1, fgfr = 0, days = 1825, seed = 1,
                       pop = blca_pop, vp = NULL, extra_par = list(), keep_sim = FALSE) {
  if (is.null(vp)) vp <- blca_vpop(n, line, fgfr, seed, pop)
  at <- blca_assess_times(days)
  ev_of <- function(s) do.call(rbind, lapply(split(s, s$ID), function(x)
    cbind(ID = x$ID[1], .blca_eval(x, vp$EDEATH[vp$ID == x$ID[1]], at))))
  s <- blca_sim_pop(key, vp, days, extra_par = extra_par)
  r <- ev_of(s)
  if (!is.null(blca_events(key, days)) && any(is.finite(r$prog))) {
    s <- blca_sim_pop(key, vp, days, extra_par = extra_par, stop_at = r$prog[match(vp$ID, r$ID)])
    r2 <- ev_of(s)
    r$os <- r2$os; r$pfs <- pmin(r$prog, r$os)
    r$anc_nadir <- r2$anc_nadir; r$po4_max <- r2$po4_max
  }
  attr(r, "summary") <- blca_summ(r)
  if (keep_sim) attr(r, "sim") <- s
  r
}
`%||%` <- function(a, b) if (is.null(a)) b else a

blca_summ <- function(r) {
  med <- function(t) { t <- sort(t); k <- ceiling(length(t) / 2); t[k] / 30.44 }
  c(ORR = 100 * mean(r$resp), CR = 100 * mean(r$cr),
    mPFS_mo = med(r$pfs), mOS_mo = med(r$os),
    PFS12 = 100 * mean(r$pfs > 365), OS12 = 100 * mean(r$os > 365),
    G34neut = 100 * mean(r$anc_nadir < 1.0))
}

## hazard ratio from exponential-equivalent log-rank approximation (Cox via survival if present)
blca_hr <- function(a, b, col = "os", tmax = 1825) {
  if (requireNamespace("survival", quietly = TRUE)) {
    t <- c(a[[col]], b[[col]]); e <- as.numeric(is.finite(t) & t <= tmax); t[!e] <- tmax
    g <- rep(1:0, c(nrow(a), nrow(b)))
    return(unname(exp(coef(survival::coxph(survival::Surv(t, e) ~ g)))))
  }
  ra <- sum(is.finite(a[[col]])) / sum(pmin(a[[col]], tmax))
  rb <- sum(is.finite(b[[col]])) / sum(pmin(b[[col]], tmax))
  ra / rb
}

## NMIBC: recurrence after TURBT (t = 0 at TURBT)
blca_nmibc_trial <- function(key, n = 400, days = 3650, seed = 1, pop = blca_pop, vp = NULL,
                             extra_par = list()) {
  if (is.null(vp)) vp <- blca_vpop_nmibc(n, seed, pop)
  s <- blca_sim_pop(key, vp, days, delta = 7, extra_par = extra_par)
  t_rec <- tapply(seq_len(nrow(s)), s$ID, function(i) {
    k <- which(s$TB[i] >= 1); if (length(k)) s$time[i][k[1]] else Inf })
  data.frame(ID = as.numeric(names(t_rec)), t_rec = as.numeric(t_rec))
}
## median recurrence-free time (months) from a landmark (e.g. SWOG randomisation at 3 months)
blca_rfs_median <- function(t_rec, landmark = 0) {
  t <- t_rec[t_rec > landmark] - landmark
  sort(t)[ceiling(length(t) / 2)] / 30.44
}

if (sys.nframe() == 0) {
  for (k in c("none", "gc_q4w", "pembro", "ev")) {
    r <- blca_run(k, days = 365)
    cat(sprintf("%-10s SLD change d84 %6.1f %%  d365 %6.1f %%\n", k,
                r$SLDCHG[r$time == 84], r$SLDCHG[r$time == 365]))
  }
}
