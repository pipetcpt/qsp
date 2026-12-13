# =============================================================================
#  Breast Cancer QSP model, v2.0 (rebuilt during validation, 2026-12-13)
#  유방암 QSP 모델 v2.0 (검증 중 재구축)
#
#  Time unit: DAY.  Amounts: mg.  Volumes: L (so amount/volume = mg/L = ug/mL).
#
#  27 ODE states
#   PK (17): LETG LETC (letrozole) | PALG PALC (palbociclib) | RIBG RIBC (ribociclib)
#            TRA1 TRA2 (trastuzumab) | PER1 PER2 (pertuzumab) | DOC1 DOC2 (docetaxel)
#            PEM1 PEM2 (pembrolizumab) | OLAG OLAC (olaparib) | CHEMO (K-PD exposure
#            of the chemotherapy backbones that have no PK here: TPC, paclitaxel/
#            carboplatin, AC)
#   Disease (10): E2 (plasma estradiol) | TS, TR (drug-sensitive / drug-resistant tumour
#            volume, relative to baseline = 1) | PROL TN1 TN2 TN3 CIRC (Friberg neutrophil
#            chain) | CA153 (serum CA 15-3) | CHAZ (cumulative death hazard)
#
#  Tumour biology (per clone c):  d(Vc)/dt = Vc * (prolif_c - death_c)
#     prolif_c = KP * (1 - ENDO_c*ESUP) * (1 - HDEP*HB) * (1 - CDKE*OCC)
#     death_c  = PHI*KP + drug kill (sensitive clone only) + immune kill (both clones)
#     KP = KG/(1-PHI): untreated net growth = KG.  ESUP = loss of ER occupancy by E2;
#     HB = HER2-pathway block by trastuzumab +/- pertuzumab; OCC = CDK4/6 occupancy.
#     The resistant clone TR is endocrine-, cytotoxic- and PARP-resistant but still
#     HER2-, CDK4/6- and immune-sensitive.
#  Ki-67 = K670 * mean proliferation / KP.  SLD = SLD0 * V^(1/3).
#
#  Parameter tags:  [LIT] literature/label, [FIT Cn] fitted in bc_fit.R to one
#  published number (see bc_validation_report.md), [ASSUMED] modelling choice.
# =============================================================================
suppressPackageStartupMessages(library(mrgsolve))

bc_code <- '
$PROB Breast cancer QSP v2.0 (days)

$PARAM
// ---------------- PK ---------------------------------------------------------
KALET = 24     // 1/d   letrozole absorption (tmax ~1 h) [LIT label]
CLLET = 46     // L/d   letrozole CL/F (1.9 L/h; t1/2 ~2 d) [LIT label]
VLET  = 133    // L     letrozole V/F (1.9 L/kg) [LIT label]
IC50LET = 0.5  // ng/mL letrozole IC50 for aromatase in vivo (0.1 mg ~80 % suppression) [ASSUMED]
KAPAL = 8.4    // 1/d   palbociclib absorption (tmax 6-12 h) [LIT label]
CLPAL = 1514   // L/d   palbociclib CL/F 63.1 L/h [LIT label]
VPAL  = 2583   // L     palbociclib Vz/F [LIT label]
KDPAL = 298.2   // ng/mL palbociclib CDK4/6 occupancy constant [FIT C4, neutropenia]
KARIB = 24     // 1/d   ribociclib absorption (tmax 1-4 h) [LIT label]
CLRIB = 612    // L/d   ribociclib CL/F 25.5 L/h [LIT label]
VRIB  = 1090   // L     ribociclib Vss/F [LIT label]
KDRIB = 3798   // ng/mL ribociclib CDK4/6 occupancy constant [FIT C5, neutropenia]
CLTRA = 0.225  // L/d   trastuzumab [LIT Bruno 2005]
V1TRA = 2.95   // L     [LIT Bruno 2005]
QTRA  = 0.50   // L/d   [ASSUMED]
V2TRA = 3.0    // L     [ASSUMED]
KDTRA = 1.0    // ug/mL trastuzumab HER2 occupancy constant (trough target 20) [ASSUMED]
CLPER = 0.235  // L/d   pertuzumab [LIT Garg 2014]
V1PER = 3.11   // L     [LIT Garg 2014]
QPER  = 0.534  // L/d   [LIT Garg 2014]
V2PER = 2.46   // L     [LIT Garg 2014]
KDPER = 1.0    // ug/mL [ASSUMED]
CLDOC = 922    // L/d   docetaxel 22.6 L/h/m2 x 1.7 m2 [LIT Bruno 1996]
V1DOC = 12     // L     [LIT Bruno 1996, 2-cmt reduction]
QDOC  = 360    // L/d   [ASSUMED, gives terminal t1/2 ~11 h]
V2DOC = 180    // L     [ASSUMED, Vss ~190 L as in Bruno 1996]
CLPEM = 0.22   // L/d   pembrolizumab [LIT Ahamadi 2017]
V1PEM = 3.48   // L
QPEM  = 0.795  // L/d
V2PEM = 4.06   // L
KDPD1 = 0.3    // ug/mL PD-1 occupancy constant (saturation >=1 mg/kg) [ASSUMED]
KAOLA = 60     // 1/d   olaparib absorption (tmax 1.5 h) [LIT label]
CLOLA = 177.6  // L/d   olaparib CL/F 7.4 L/h [LIT label]
VOLA  = 158    // L     [LIT label]
IC50OLA = 0.5  // ug/mL olaparib concentration for half-maximal PARP-trapping kill [ASSUMED]
KELCH = 2.0    // 1/d   K-PD chemotherapy exposure elimination (t1/2 8 h) [ASSUMED]
CLMULT = 1     // individual multiplier on small-molecule CL/F [IIV]

// ---------------- Estradiol / ER ---------------------------------------------
E20   = 20     // pmol/L postmenopausal plasma E2 [LIT Geisler 2002]
KE2   = 2      // 1/d    turnover of plasma E2 [ASSUMED]
KER   = 10     // pmol/L E2 for half-maximal ER activation [ASSUMED]

// ---------------- Tumour -----------------------------------------------------
KG    = 0.0046 // 1/d   untreated net growth (volume doubling 150 d) [IIV, ASSUMED median]
PHI   = 0.7    // -     cell-loss factor: death/proliferation at baseline [ASSUMED]
ENDO  = 0      // -     endocrine dependence of the sensitive clone (HR+ only) [IIV, FIT C1]
FR    = 0.05   // -     initial resistant fraction [IIV, FIT]
HDEP  = 0      // -     HER2 dependence of proliferation (HER2+ only) [IIV, FIT C8]
AT    = 0.6    // -     fraction of HER2 drive blocked by trastuzumab [ASSUMED]
AP    = 0.3882 // -     fraction of remaining drive blocked by pertuzumab [FIT C9]
CDKE  = 0.9155 // -     tumour proliferation block per unit CDK4/6 occupancy (marrow = 1) [FIT C3]
KDOC  = 4.932 // L/mg/d docetaxel kill per mg/L [FIT C6]
SDOC  = 1      // -     individual docetaxel sensitivity [IIV]
KPARP = 0.0392 // 1/d   max olaparib kill [FIT C10]
SPARP = 1      // -     individual PARP sensitivity [IIV]
KCH   = 0.3154 // 1/d per unit  K-PD chemo kill [FIT C11]
SCH   = 1      // -     individual chemo sensitivity [IIV]
KICI  = 0.01314 // 1/d   max anti-PD-1 kill at IMM = 1 [FIT C13]
IMM   = 0      // -     individual immune potential (TNBC) [IIV]
SLD0  = 60     // mm    baseline sum of longest diameters [IIV]
K670  = 20     // %     baseline Ki-67 [IIV]
TPROG = 1e9    // d     progression time from pass 1 (OS simulations)
PPG   = 0.5    // -     growth multiplier after progression (subsequent lines) [ASSUMED]
H0    = 0.0003053 // 1/d   death hazard per unit relative tumour volume [FIT C12]
CA0   = 50     // U/mL  baseline CA 15-3 [IIV]
KCA   = 0.1    // 1/d   CA 15-3 elimination (t1/2 ~7 d) [ASSUMED]

// ---------------- Neutrophils (Friberg 2002) ---------------------------------
CIRC0 = 4.5    // 1e9/L baseline ANC [IIV]
MTT   = 3.7    // d     mean transit time (88.7 h) [LIT Friberg 2002, docetaxel]
GAM   = 0.161  // -     feedback exponent [LIT Friberg 2002]
SLDOC = 8.58   // 1/uM  docetaxel linear drug effect [LIT Friberg 2002]
ENCDK = 1.0    // -     max proliferation block in marrow by CDK4/6 occupancy [ASSUMED]
SLCH  = 0.15   // 1/unit K-PD chemo marrow effect [ASSUMED]

$CMT LETG LETC PALG PALC RIBG RIBC TRA1 TRA2 PER1 PER2 DOC1 DOC2 PEM1 PEM2 OLAG OLAC CHEMO
     E2 TS TR PROL TN1 TN2 TN3 CIRC CA153 CHAZ

$MAIN
E2_0 = E20;
TS_0 = 1.0 - FR;
TR_0 = FR;
PROL_0 = CIRC0; TN1_0 = CIRC0; TN2_0 = CIRC0; TN3_0 = CIRC0; CIRC_0 = CIRC0;
CA153_0 = CA0;
double ERA0 = E20 / (E20 + KER);
double KTRN = 4.0 / MTT;

$ODE
// ---- PK ----
double CLET = 1000.0 * LETC / VLET;                    // ng/mL
dxdt_LETG = -KALET * LETG;
dxdt_LETC =  KALET * LETG - CLLET * CLMULT / VLET * LETC;
double CPAL = 1000.0 * PALC / VPAL;                    // ng/mL
dxdt_PALG = -KAPAL * PALG;
dxdt_PALC =  KAPAL * PALG - CLPAL * CLMULT / VPAL * PALC;
double CRIB = 1000.0 * RIBC / VRIB;                    // ng/mL
dxdt_RIBG = -KARIB * RIBG;
dxdt_RIBC =  KARIB * RIBG - CLRIB * CLMULT / VRIB * RIBC;
double CTRA = TRA1 / V1TRA;                            // ug/mL
dxdt_TRA1 = -CLTRA / V1TRA * TRA1 - QTRA / V1TRA * TRA1 + QTRA / V2TRA * TRA2;
dxdt_TRA2 =  QTRA / V1TRA * TRA1 - QTRA / V2TRA * TRA2;
double CPER = PER1 / V1PER;                            // ug/mL
dxdt_PER1 = -CLPER / V1PER * PER1 - QPER / V1PER * PER1 + QPER / V2PER * PER2;
dxdt_PER2 =  QPER / V1PER * PER1 - QPER / V2PER * PER2;
double CDOC = DOC1 / V1DOC;                            // mg/L
dxdt_DOC1 = -CLDOC / V1DOC * DOC1 - QDOC / V1DOC * DOC1 + QDOC / V2DOC * DOC2;
dxdt_DOC2 =  QDOC / V1DOC * DOC1 - QDOC / V2DOC * DOC2;
double CPEM = PEM1 / V1PEM;                            // ug/mL
dxdt_PEM1 = -CLPEM / V1PEM * PEM1 - QPEM / V1PEM * PEM1 + QPEM / V2PEM * PEM2;
dxdt_PEM2 =  QPEM / V1PEM * PEM1 - QPEM / V2PEM * PEM2;
double COLA = OLAC / VOLA;                             // ug/mL
dxdt_OLAG = -KAOLA * OLAG;
dxdt_OLAC =  KAOLA * OLAG - CLOLA * CLMULT / VOLA * OLAC;
dxdt_CHEMO = -KELCH * CHEMO;

// ---- PD drivers ----
double INH  = CLET / (CLET + IC50LET);                 // aromatase inhibition
dxdt_E2 = KE2 * (E20 * (1.0 - INH) - E2);
double E2p  = E2 > 0 ? E2 : 0;
double ESUP = 1.0 - (E2p / (E2p + KER)) / ERA0;        // loss of ER activation
double OCCP = CPAL > 0 ? CPAL / (CPAL + KDPAL) : 0;
double OCCR = CRIB > 0 ? CRIB / (CRIB + KDRIB) : 0;
double OCC  = 1.0 - (1.0 - OCCP) * (1.0 - OCCR);       // CDK4/6 occupancy
double OT   = CTRA > 0 ? CTRA / (CTRA + KDTRA) : 0;
double OP   = CPER > 0 ? CPER / (CPER + KDPER) : 0;
double HB   = 1.0 - (1.0 - AT * OT) * (1.0 - AP * OP); // HER2 pathway block
double EPARP = COLA > 0 ? COLA / (COLA + IC50OLA) : 0;
double OPD1 = CPEM > 0 ? CPEM / (CPEM + KDPD1) : 0;
double CHp  = CHEMO > 0 ? CHEMO : 0;

// ---- tumour ----
double GM = SOLVERTIME > TPROG ? PPG : 1.0;
double KP = GM * KG / (1.0 - PHI);
double FCDK  = 1.0 - CDKE * OCC; if (FCDK < 0) FCDK = 0;
double PCOM  = (1.0 - HDEP * HB) * FCDK;
double PROLS = KP * (1.0 - ENDO * ESUP) * PCOM;
double PROLR = KP * PCOM;
double DBASE = PHI * KP;
double KILLD = KDOC * SDOC * CDOC + KPARP * SPARP * EPARP + KCH * SCH * CHp;
double KILLI = KICI * IMM * OPD1;
dxdt_TS = TS * (PROLS - DBASE - KILLD - KILLI);
dxdt_TR = TR * (PROLR - DBASE - KILLI);
double VT = TS + TR;
dxdt_CA153 = KCA * (CA0 * VT - CA153);
dxdt_CHAZ  = H0 * VT;

// ---- neutrophils ----
double EN = SLDOC * 1.2376 * CDOC + ENCDK * OCC + SLCH * CHp;
// linear, uncapped drug effect as in Friberg 2002 (EN > 1 depletes the proliferating pool)
double CIRCp = CIRC > 1e-6 ? CIRC : 1e-6;
dxdt_PROL = KTRN * PROL * ((1.0 - EN) * pow(CIRC0 / CIRCp, GAM) - 1.0);
dxdt_TN1  = KTRN * (PROL - TN1);
dxdt_TN2  = KTRN * (TN1 - TN2);
dxdt_TN3  = KTRN * (TN2 - TN3);
dxdt_CIRC = KTRN * (TN3 - CIRC);

$TABLE
double VTOT = TS + TR;
double SLD  = SLD0 * pow(VTOT > 0 ? VTOT : 0, 1.0 / 3.0);
double KI67 = VTOT > 0 ? K670 * (TS * PROLS + TR * PROLR) / (KP * VTOT) : 0;
double ANC  = CIRC;
double E2SUP = 100.0 * (1.0 - E2 / E20);

$CAPTURE CLET CPAL CRIB CTRA CPER CDOC CPEM COLA OCC HB EPARP OPD1 ESUP VTOT SLD KI67 ANC E2SUP
'

bc <- mcode("bc_v2", bc_code, quiet = TRUE)

# =============================================================================
#  Fitted values (bc_fit.R output; see bc_fit_output.txt). Replaced in bc_fit.R.
# =============================================================================
bc_fit <- list(                       # fitted in bc_fit.R (training population seed 11, n = 300)
  ENDO_MU = 0.8413, FRHR = 0.05527, CDKE = 0.9155,   # C1-C3 PALOMA-2
  KDPAL = 298.2, KDRIB = 3798,                       # C4, C5 grade >= 3 neutropenia
  KDOC = 4.932, FRH = 0.1512, HDEP_MU = 0.2569,      # C6-C8 M77001
  AP = 0.3882, H0H = 0.0003053,                      # C9 CLEOPATRA PFS, C12 CLEOPATRA control OS
  KPARP = 0.0392, FRT = 0.02512, KCH = 0.3154,       # C10, C11, C13 OlympiAD
  KICI = 0.01314, SCH_EARLY = 8.922                  # C14 KEYNOTE-086 B, C15 KEYNOTE-522 control
)

# =============================================================================
#  Dosing helpers (BSA 1.7 m2, weight 65 kg)
# =============================================================================
BSA <- 1.7; WT <- 65
.d <- function(cmt, amt, time, rate = 0, ii = 0, addl = 0)
  data.frame(time = time, cmt = cmt, amt = amt, evid = 1, rate = rate, ii = ii, addl = addl)
bc_dose <- function(cmt, amt, times, dur = 0) {
  rate <- if (dur > 0) amt / dur else 0
  .d(cmt, amt, times, rate)
}
# Regimen table: key -> event data.frame over the horizon (days)
# smooth = TRUE replaces repeated oral doses by the same daily amount given as a zero-order
# input into the gut depot (used for virtual trials: ~50x faster; checked against exact
# dosing in bc_validation.R, check S4).
bc_regimen <- function(key, horizon = 1825, smooth = FALSE) {
  H <- horizon
  daily  <- function(cmt, amt, ii = 1) if (smooth) .d(cmt, amt / ii * (H + 1), 0, rate = amt / ii) else
    .d(cmt, amt, 0, ii = ii, addl = floor(H / ii))
  cyc    <- function(cmt, amt, on = 21, cycle = 28) if (smooth)
    .d(cmt, amt * on, 0, rate = amt, ii = cycle, addl = floor(H / cycle)) else
    .d(cmt, amt, seq(0, H, by = cycle), ii = 1, addl = on - 1)
  weekly <- function(cmt, load, maint, dur) .d(cmt, c(load, maint), c(0, 7), rate = c(load, maint) / dur,
                                               ii = c(0, 7), addl = c(0, max(0, floor((H - 7) / 7))))
  q3w <- function(cmt, load, maint, dur, n = Inf) {
    nmax <- min(n, floor(H / 21) + 1)
    if (nmax <= 1) return(.d(cmt, load, 0, rate = load / dur))
    .d(cmt, c(load, maint), c(0, 21), rate = c(load, maint) / dur, ii = c(0, 21), addl = c(0, nmax - 2))
  }
  ev <- switch(key,
    NONE    = .d("LETG", 0, 0),
    LET     = daily("LETG", 2.5),
    PAL_LET = rbind(daily("LETG", 2.5), cyc("PALG", 125)),
    RIB_LET = rbind(daily("LETG", 2.5), cyc("RIBG", 600)),
    PAL     = cyc("PALG", 125),
    DOC100  = q3w("DOC1", 100 * BSA, 100 * BSA, 1 / 24, n = 6),                       # M77001 control
    DOC100_TW = rbind(q3w("DOC1", 100 * BSA, 100 * BSA, 1 / 24, n = 6),
                      weekly("TRA1", 4 * WT, 2 * WT, 1.5 / 24)),                        # M77001
    TW      = weekly("TRA1", 4 * WT, 2 * WT, 1.5 / 24),                                 # Vogel 2002
    T_D     = rbind(q3w("TRA1", 8 * WT, 6 * WT, 1.5 / 24), q3w("DOC1", 75 * BSA, 75 * BSA, 1 / 24, n = 8)),
    P_T_D   = rbind(q3w("PER1", 840, 420, 1 / 24), q3w("TRA1", 8 * WT, 6 * WT, 1.5 / 24),
                    q3w("DOC1", 75 * BSA, 75 * BSA, 1 / 24, n = 8)),                    # CLEOPATRA
    DOC75   = q3w("DOC1", 75 * BSA, 75 * BSA, 1 / 24, n = 8),
    OLA     = daily("OLAG", 300, ii = 0.5),                                             # OlympiAD
    TPC     = .d("CHEMO", 1, c(0, 7), ii = 21, addl = floor(H / 21)),                   # OlympiAD comparator (K-PD)
    PEM     = q3w("PEM1", 200, 200, 0.5 / 24),                                          # KEYNOTE-086
    KN522_CT  = rbind(.d("CHEMO", 1, 0, ii = 7, addl = 11), .d("CHEMO", 2, 84, ii = 21, addl = 3)),
    KN522_PCT = rbind(.d("CHEMO", 1, 0, ii = 7, addl = 11), .d("CHEMO", 2, 84, ii = 21, addl = 3),
                      .d("PEM1", 200, 0, rate = 200 / (0.5 / 24), ii = 21, addl = 7)),
    stop("unknown regimen ", key))
  ev <- ev[ev$time <= H, ]
  ev[order(ev$time), ]
}
# Truncate an event table at time tp (drop doses at or after tp, including addl doses)
ev_trunc <- function(ev, tp) {
  ev <- ev[ev$time < tp, , drop = FALSE]
  k <- ev$ii > 0
  ev$addl[k] <- pmax(0, pmin(ev$addl[k], ceiling((tp - ev$time[k]) / ev$ii[k]) - 1))
  j <- ev$ii == 0 & ev$rate > 0                   # long zero-order inputs (smooth mode)
  ev$amt[j] <- pmin(ev$amt[j], ev$rate[j] * (tp - ev$time[j]))
  ev
}
bc_regimens <- data.frame(
  key = c("NONE", "LET", "PAL_LET", "RIB_LET", "PAL", "DOC100", "DOC100_TW", "TW", "T_D", "P_T_D",
          "DOC75", "OLA", "TPC", "PEM", "KN522_CT", "KN522_PCT"),
  label = c("No treatment", "Letrozole 2.5 mg QD", "Palbociclib 125 mg 3/1 + letrozole (PALOMA-2)",
            "Ribociclib 600 mg 3/1 + letrozole (MONALEESA-2)", "Palbociclib alone",
            "Docetaxel 100 mg/m2 q3w x6 (M77001 control)", "Docetaxel x6 + trastuzumab weekly (M77001)",
            "Trastuzumab weekly alone (Vogel 2002)", "Trastuzumab + docetaxel q3w (CLEOPATRA control)",
            "Pertuzumab + trastuzumab + docetaxel (CLEOPATRA)", "Docetaxel 75 mg/m2 q3w x8",
            "Olaparib 300 mg BID (OlympiAD)", "Chemotherapy of physician's choice (OlympiAD control, K-PD)",
            "Pembrolizumab 200 mg q3w (KEYNOTE-086)", "Neoadjuvant pac/carbo -> AC (KEYNOTE-522 control)",
            "Neoadjuvant pembrolizumab + pac/carbo -> AC (KEYNOTE-522)"),
  pop = c("HR", "HR", "HR", "HR", "HR", "HER2", "HER2", "HER2", "HER2", "HER2", "HER2", "BRCA", "BRCA",
          "TNBC", "EARLY", "EARLY"),
  stringsAsFactors = FALSE)

# =============================================================================
#  Virtual populations
# =============================================================================
.ln <- function(n, med, cv) med * exp(rnorm(n, 0, sqrt(log(1 + cv^2))))
.logit <- function(p) log(p / (1 - p)); .inv <- function(x) 1 / (1 + exp(-x))
bc_pop <- function(n, pop, seed = 1, fit = bc_fit) {
  set.seed(seed)
  p <- data.frame(ID = seq_len(n), CLMULT = .ln(n, 1, 0.3), CIRC0 = .ln(n, 4.5, 0.3),
                  SLD0 = pmin(.ln(n, 60, 0.5), 250), CA0 = .ln(n, 50, 1),
                  SDOC = .ln(n, 1, 0.6), SPARP = .ln(n, 1, 0.6), SCH = .ln(n, 1, 0.6))
  if (pop == "HR") {
    p$KG   <- .ln(n, log(2) / 150, 0.7)
    p$ENDO <- .inv(rnorm(n, .logit(fit$ENDO_MU), 1.0))
    p$FR   <- pmin(.ln(n, fit$FRHR, 1.5), 0.9)
    p$K670 <- pmin(.ln(n, 20, 0.6), 80)
  } else if (pop == "HER2") {
    p$KG   <- .ln(n, log(2) / 100, 0.7)
    p$HDEP <- .inv(rnorm(n, .logit(fit$HDEP_MU), 1.0))
    p$FR   <- pmin(.ln(n, fit$FRH, 1.5), 0.9)
    p$K670 <- pmin(.ln(n, 30, 0.5), 80)
  } else if (pop %in% c("BRCA", "TNBC", "EARLY")) {
    p$KG   <- .ln(n, log(2) / 60, 0.7)
    p$FR   <- pmin(.ln(n, fit$FRT, 1.5), 0.9)
    p$K670 <- pmin(.ln(n, 50, 0.4), 90)
    # immune potential: TIL-rich ("inflamed") 40 %, others low (PD-L1+ 1L mTNBC)
    infl <- runif(n) < 0.40
    p$IMM <- ifelse(infl, .ln(n, 1, 0.6), .ln(n, 0.1, 0.6))
    if (pop == "EARLY") { p$SLD0 <- .ln(n, 30, 0.4); p$SCH <- p$SCH * fit$SCH_EARLY; p$FR <- p$FR * 0 + 1e-12 }
  }
  p
}

bc_params <- function(fit = bc_fit) list(CDKE = fit$CDKE, KDPAL = fit$KDPAL, KDRIB = fit$KDRIB,
  KDOC = fit$KDOC, AP = fit$AP, KPARP = fit$KPARP, KCH = fit$KCH, KICI = fit$KICI)

# =============================================================================
#  Simulation of one regimen in a population, read out as in the trials
# =============================================================================
bc_sim <- function(key, pop, scan = 56, horizon = 1825, fit = bc_fit, extra = list(), tprog = NULL,
                   tgrid = NULL, smooth = TRUE) {
  ev <- bc_regimen(key, horizon, smooth)
  m  <- param(bc, modifyList(bc_params(fit), extra))
  if (!is.null(tprog)) { pop$TPROG <- tprog }
  d <- do.call(rbind, lapply(pop$ID, function(i) {
    e <- ev; e$ID <- i
    if (!is.null(tprog)) e <- ev_trunc(e, tprog[i])
    e
  }))
  if (is.null(tgrid)) tgrid <- sort(unique(c(0, seq(scan, horizon, by = scan))))
  out <- mrgsim(m, data = d, idata = pop, tgrid = tgrid, end = -1, obsonly = TRUE,
                rtol = 1e-6, atol = 1e-9, maxsteps = 1e5)
  as.data.frame(out)
}

# RECIST read-out at scans: confirmed response (two consecutive scans <= -30 %),
# progression = SLD >= 1.2 x nadir and >= +5 mm.
bc_recist <- function(out) {
  sp <- split(out, out$ID)
  do.call(rbind, lapply(sp, function(x) {
    x <- x[order(x$time), ]; s <- x$SLD; b <- s[1]; t <- x$time
    nad <- cummin(s); prev_nad <- c(b, head(nad, -1))
    prog <- which(t > 0 & s >= 1.2 * prev_nad & (s - prev_nad) >= 5)
    tp <- if (length(prog)) t[prog[1]] else NA
    lim <- if (length(prog)) prog[1] - 1 else length(s)
    ch <- (s[seq_len(lim)] - b) / b
    resp <- ch <= -0.30 & t[seq_len(lim)] > 0
    conf <- any(resp[-1] & head(resp, -1))
    cr <- any((s[seq_len(lim)] < 10)[-1] & head(s[seq_len(lim)] < 10, -1))
    data.frame(ID = x$ID[1], PFS = ifelse(is.na(tp), max(t), tp), EVENT = !is.na(tp), ORR = conf, CR = cr,
               BEST = min(ch), stringsAsFactors = FALSE)
  }))
}

# Kaplan-Meier median (months) with censoring at end of follow-up. Scans make the KM a
# step function at 6-12-week intervals; the median is interpolated linearly between the
# two scan times at which S(t) crosses 0.5 (patients in a real trial are not scanned in
# lock-step).
km_median <- function(time, event) {
  o <- order(time); time <- time[o]; event <- event[o]; s <- 1; tprev <- 0; sprev <- 1
  for (u in sort(unique(time[event]))) {
    r <- sum(time >= u); d <- sum(time == u & event); s <- s * (1 - d / r)
    if (s <= 0.5) return((tprev + (u - tprev) * (sprev - 0.5) / (sprev - s)) / 30.4375)
    tprev <- u; sprev <- s
  }
  NA
}
km_at <- function(time, event, at) {
  o <- order(time); time <- time[o]; event <- event[o]; s <- 1
  for (u in sort(unique(time[event & time <= at]))) { r <- sum(time >= u); d <- sum(time == u & event); s <- s * (1 - d / r) }
  s
}
# Cox-free hazard ratio approximation: ratio of log-rank O/E (Peto)
hr_logrank <- function(t1, e1, t0, e0) {
  tt <- c(t1, t0); ee <- c(e1, e0); g <- c(rep(1, length(t1)), rep(0, length(t0)))
  ut <- sort(unique(tt[ee])); O <- 0; E <- 0; V <- 0
  for (u in ut) {
    r <- tt >= u; d <- tt == u & ee; n <- sum(r); n1 <- sum(r & g == 1); dd <- sum(d)
    O <- O + sum(d & g == 1); E <- E + dd * n1 / n; V <- V + dd * (n1 / n) * (1 - n1 / n) * (n - dd) / max(n - 1, 1)
  }
  exp((O - E) / V)
}

# Trial summary: PFS, ORR; optional OS with a second pass (dosing stops at progression)
bc_trial <- function(key, pop, scan = 56, horizon = 1825, fit = bc_fit, os = FALSE, H0 = NULL, seed_os = 99) {
  r <- bc_recist(bc_sim(key, pop, scan, horizon, fit))
  res <- list(PFS = km_median(r$PFS, r$EVENT), ORR = 100 * mean(r$ORR), CR = 100 * mean(r$CR), rec = r)
  if (os) {
    tp <- ifelse(r$EVENT, r$PFS, 1e9)
    o2 <- bc_sim(key, pop, horizon = 3650, fit = fit, extra = list(H0 = H0), tprog = tp,
                 tgrid = seq(0, 3650, by = 7))
    set.seed(seed_os); thr <- rexp(nrow(pop))
    dt <- sapply(split(o2, o2$ID), function(x) { k <- which(x$CHAZ >= thr[x$ID[1]]); if (length(k)) x$time[k[1]] else NA })
    res$OS_t <- ifelse(is.na(dt), 3650, dt); res$OS_e <- !is.na(dt)
    res$OS <- km_median(res$OS_t, res$OS_e)
  }
  res
}

# Single typical patient (Shiny / quick look)
bc_typical <- function(pop) {
  p <- bc_pop(1, pop, seed = 1)
  p$KG <- switch(pop, HR = log(2) / 150, HER2 = log(2) / 100, log(2) / 60)
  if (pop == "HR") { p$ENDO <- bc_fit$ENDO_MU; p$FR <- bc_fit$FRHR; p$K670 <- 20 }
  if (pop == "HER2") { p$HDEP <- bc_fit$HDEP_MU; p$FR <- bc_fit$FRH; p$K670 <- 30 }
  if (pop %in% c("BRCA", "TNBC", "EARLY")) { p$FR <- bc_fit$FRT; p$IMM <- 1; p$K670 <- 50 }
  p[, c("CLMULT", "SDOC", "SPARP", "SCH")] <- 1; p$SLD0 <- 60; p$CIRC0 <- 4.5; p$CA0 <- 50
  p
}
bc_run <- function(key, pop = NULL, patient = NULL, days = 730, delta = 1, extra = list(), fit = bc_fit) {
  if (is.null(patient)) patient <- bc_typical(pop)
  patient$ID <- 1
  ev <- bc_regimen(key, days); ev$ID <- 1
  m <- param(bc, modifyList(bc_params(fit), extra))
  m <- param(m, patient[, intersect(names(patient), names(param(bc))), drop = FALSE])
  as.data.frame(mrgsim(m, data = ev, end = days, delta = delta, obsonly = TRUE))
}

if (sys.nframe() == 0) {
  r <- bc_run("PAL_LET", "HR", days = 365)
  print(r[r$time %in% c(0, 28, 56, 84, 168, 365), c("time", "CPAL", "CLET", "E2SUP", "OCC", "SLD", "KI67", "ANC")])
}
