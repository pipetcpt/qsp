## =============================================================================
## Colorectal Cancer (CRC) — Quantitative Systems Pharmacology Model
## mrgsolve ODE implementation — **v2.0 (rebuilt 2026-12-15)**
##
## v1 (2026-06-23) never compiled: the same 20 compartments were declared in
## both $CMT and $INIT and five of them were also listed in $CAPTURE.  When the
## declarations were patched, scenario 1 crashed (an ev() made from an evid = 0
## row), every chemotherapy arm crashed on `rate = -2` without a modelled
## duration, and once that too was patched all five chemotherapy arms returned
## NaN from 96 h of cycle 1 onward, because oxaliplatin had no peripheral
## compartment, went negative, and was raised to a fractional power.  The
## untreated tumour reached its carrying capacity in ~60 days (35 -> 88 mm by
## day 30; doubling time 3.6 days).  See crc_validation_report.md.
##
## v2 is a rebuild.  Everything below is in **hours**.
##
## 38 ODE states
##   PK   : capecitabine depot, 5-FU central/peripheral/effect-site,
##          oxaliplatin central/peripheral/Pt-DNA adduct,
##          irinotecan central/peripheral, SN-38, SN-38G, SN-38 effect site,
##          bevacizumab central/peripheral, cetuximab central/peripheral,
##          pembrolizumab central/peripheral, regorafenib depot/central,
##          trifluridine depot/central
##   PD   : three tumour clones (chemo-sensitive, chemo-resistant,
##          anti-EGFR-resistant), free VEGF, VEGF-bevacizumab complex,
##          vascular support, CD8 effector tone
##   Bio  : CEA, ctDNA
##   Tox  : Friberg 5-state neutrophil chain, cumulative oxaliplatin neuropathy
##   Surv : cumulative death hazard
##
## Design rules that v1 broke and v2 keeps
##   * every PK compartment holds an AMOUNT in mg (or nmol for the mAb complex);
##     concentrations are formed only where they are used
##   * every fractional power is taken of a quantity that cannot go negative
##   * the untreated patient is an exact fixed point for every non-tumour state,
##     and the tumour grows at a Gompertz rate taken from measured CRC
##     metastasis doubling times, not at 0.008/h
##   * nothing is "calibrated" by a printed string: crc_calibration.csv is
##     written by the code from the simulated virtual trials, with a source and
##     an acceptance range for every row
##
## Set CRC_SOURCE_ONLY <- TRUE before source()-ing to load the model and the
## helper functions without running the scenarios (the Shiny app does this).
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
})

CRC_HAS_GGPLOT <- requireNamespace("ggplot2", quietly = TRUE)

## ─────────────────────────────────────────────────────────────────────────────
## MODEL CODE
## ─────────────────────────────────────────────────────────────────────────────
crc_code <- '
$PROB
  Colorectal Cancer QSP model v2.0 (2026-12-15).  Time in hours.

$PARAM @annotated
  BSA      : 1.73  : Body surface area (m2)
  WT       :   70  : Body weight (kg)

  // ── Capecitabine -> 5-FU (Reigner 2001; label)
  KACAP    :  1.0   : Capecitabine absorption rate (1/h)
  FCAP     :  0.082 : Fraction of a capecitabine dose appearing as systemic 5-FU
  TPGAIN   :  2.0   : Intratumoural 5-FU advantage of capecitabine (thymidine phosphorylase, Schuller 2000)

  // ── 5-FU PK, 2-CMT with Michaelis-Menten elimination (Gamelin 1998; Kaldate 2012)
  V1FU     :  11    : 5-FU central volume (L)
  V2FU     :  25    : 5-FU peripheral volume (L)
  QFU      :  40    : 5-FU intercompartmental clearance (L/h)
  VMFU     : 4000   : 5-FU maximum elimination rate (mg/h)
  KMFU     :   25   : 5-FU Michaelis constant (mg/L)
  KE0FU    :  0.05  : 5-FU effect-site equilibration rate (1/h)

  // ── 5-FU PD (thymidylate synthase inhibition)
  EC50FU   :  0.30  : 5-FU effect-site EC50 (mg/L)
  HFU      :  1.8   : 5-FU Hill coefficient
  KFU      :  0.0044: 5-FU maximum kill rate constant (1/h)

  // ── Oxaliplatin PK, ultrafilterable platinum (Graham 2000)
  V1OX     : 70     : Oxaliplatin central volume (L)
  V2OX     : 250    : Oxaliplatin peripheral volume (L)
  QOX      : 25     : Oxaliplatin intercompartmental clearance (L/h)
  CLOX     : 12     : Oxaliplatin clearance (L/h)
  KADD     :  0.045 : Pt-DNA adduct formation rate (1/h per mg/L)
  KREP     :  0.020 : Pt-DNA adduct (NER) repair rate (1/h)
  EC50OX   :  0.55  : Adduct EC50 (adduct units)
  HOX      :  1.4   : Oxaliplatin Hill coefficient
  KOX      :  0.0046: Oxaliplatin maximum kill rate constant (1/h)

  // ── Irinotecan / SN-38 PK (Mathijssen 2001; Slatter 2000)
  V1IRI    :  28    : Irinotecan central volume (L)
  V2IRI    : 120    : Irinotecan peripheral volume (L)
  QIRI     :  20    : Irinotecan intercompartmental clearance (L/h)
  CLIRI    :  26    : Irinotecan clearance (L/h, excluding conversion)
  KCONV    :  0.04  : Irinotecan -> SN-38 conversion rate (1/h)
  VSN      :  85    : SN-38 volume (L)
  CLSNO    :  10    : SN-38 non-glucuronidation clearance (L/h)
  CLSNG    :  15    : SN-38 glucuronidation clearance (L/h) at normal UGT1A1
  UGTEFF   :  1.0   : UGT1A1 activity (1 = *1/*1, 0.5 = *28/*28)
  CLSNG_EL :  2.0   : SN-38G elimination clearance (L/h)
  KE0SN    :  0.10  : SN-38 effect-site equilibration rate (1/h)
  EC50SN   :  0.0085: SN-38 effect-site EC50 (mg/L)
  HSN      :  1.3   : SN-38 Hill coefficient
  KSN      :  0.0036: SN-38 maximum kill rate constant (1/h)

  // ── Bevacizumab PK (Lu 2008 population PK)
  V1BEV    :  2.9   : Bevacizumab central volume (L)
  V2BEV    :  2.4   : Bevacizumab peripheral volume (L)
  QBEV     :  0.0092: Bevacizumab intercompartmental clearance (L/h)
  CLBEV    :  0.0082: Bevacizumab clearance (L/h)
  MWBEV    : 149    : Bevacizumab molecular weight (kDa)
  KONBEV   :  0.5   : VEGF-bevacizumab association (1/nM/h)
  KOFFBEV  :  0.05  : VEGF-bevacizumab dissociation (1/h)
  KINTBEV  :  0.004 : VEGF-bevacizumab complex clearance (1/h)

  // ── VEGF and vascular support
  VEGF0    :  1.25  : Baseline free VEGF (nM)
  KOUTV    :  0.35  : Free VEGF elimination (1/h)
  ANGT     :  1.0   : Tumour contribution to VEGF production (fraction)
  KVASC    :  0.004 : Vascular support turnover (1/h)
  HVASC    :  0.7   : VEGF -> vascular support exponent
  VASCMIN  :  0.15  : Floor on vascular support under complete VEGF blockade

  // ── Cetuximab PK (Dirks 2008; Mould 2015) and PD
  V1CTX    :  3.0   : Cetuximab central volume (L)
  V2CTX    :  2.5   : Cetuximab peripheral volume (L)
  QCTX     :  0.03  : Cetuximab intercompartmental clearance (L/h)
  CLCTX    :  0.026 : Cetuximab clearance (L/h)
  MWCTX    : 152    : Cetuximab molecular weight (kDa)
  KDCTX    :  2.0   : Cetuximab EGFR occupancy EC50 (nM)
  KCTX     :  0.00007: Anti-EGFR maximum kill rate constant (1/h)
  GICTX    :  0.08  : Anti-EGFR fractional inhibition of tumour growth
  RASWT    :  1     : 1 = RAS/BRAF wild type, 0 = mutant (no anti-EGFR effect)

  // ── Pembrolizumab PK (Elassaiss-Schaap 2017) and PD
  V1PEM    :  3.5   : Pembrolizumab central volume (L)
  V2PEM    :  4.0   : Pembrolizumab peripheral volume (L)
  QPEM     :  0.033 : Pembrolizumab intercompartmental clearance (L/h)
  CLPEM    :  0.0092: Pembrolizumab clearance (L/h)
  MWPEM    : 149    : Pembrolizumab molecular weight (kDa)
  KDPEM    :  0.027 : PD-1 occupancy EC50 (nM)
  EMAXPEM  :  5.5   : Maximum fold increase in CD8 effector input on full PD-1 blockade

  // ── Regorafenib PK (label; Mross 2012) and PD
  KAREG    :  0.30  : Regorafenib absorption rate (1/h)
  VREG     : 120    : Regorafenib apparent volume (L)
  CLREG    :  2.27  : Regorafenib apparent clearance (L/h)
  EC50REG  :  1.3   : Regorafenib EC50 (mg/L)
  KREG     :  0.00012: Regorafenib maximum kill rate constant (1/h)
  GIREG    :  0.10  : Regorafenib fractional inhibition of tumour growth

  // ── Trifluridine/tipiracil PK (label) and PD
  KAFTD    :  1.0   : Trifluridine absorption rate (1/h)
  VFTD     :  21    : Trifluridine apparent volume (L)
  CLFTD    :  10    : Trifluridine apparent clearance (L/h)
  EC50FTD  :  1.2   : Trifluridine EC50 (mg/L)
  GIFTD    :  0.30  : Trifluridine fractional inhibition of tumour growth
  KFTD     :  0.00060: Trifluridine maximum kill rate constant (1/h)

  // ── Tumour dynamics (Gompertz; Tanaka 2004 CRC metastasis doubling times)
  TS0      : 4.95e8 : Initial chemo-sensitive tumour cells
  RESFRAC  : 0.01   : Initial chemo-resistant fraction
  EGFRESF  : 0.004  : Initial anti-EGFR-resistant fraction (RAS/BRAF subclone)
  KG       : 3.8e-5 : Gompertz growth constant (1/h)
  TMAX     : 1e12   : Gompertz plateau (cells)
  KMUT     : 1.2e-4 : Sensitive -> chemo-resistant transition (1/h)
  KGRFAC   : 1.30   : Growth-rate advantage of the resistant clones
  KMUTE    : 1.5e-4 : Sensitive -> anti-EGFR-resistant transition (1/h)
  RESFOLD  : 0.30   : Residual fluoropyrimidine/platinum sensitivity of the resistant clone
  TOPOX    : 0.60   : SN-38 activity retained by the fluoropyrimidine/platinum-resistant clone
  SLD0     : 60     : Baseline sum of longest diameters (mm)

  // ── Immune module
  ANTIG    : 1.0    : Tumour antigenicity (1 = MSS reference, higher for MSI-H)
  INFILT   : 1.0    : Effector-T-cell infiltration of the tumour (relative)
  CD80     : 1.0    : Baseline CD8 effector tone (relative units)
  KCD8OUT  : 0.004  : CD8 effector tone turnover (1/h)
  KIMM     : 3.2e-5 : Immune kill rate constant (1/h per unit CD8 above baseline)
  MSIH     : 0      : MSI-high/dMMR flag; a covariate the population generator turns into ANTIG and INFILT (the ODEs read those, not this)

  // ── Biomarkers
  CEA0     : 25     : Baseline CEA (ng/mL)
  KCEAOUT  : 0.0046 : CEA elimination (1/h, t1/2 6.3 d)
  CEASEC   : 1.0    : CEA secretion phenotype (0 = non-secretor)
  CTD0     : 10     : Baseline ctDNA (mutant copies/mL)
  CTSHED   : 3.6e4  : ctDNA shed per unit fractional tumour-death flux (copies/mL)
  KCTOUT   : 0.35   : ctDNA elimination (1/h, t1/2 2 h)

  // ── Myelosuppression (Friberg 2002)
  CIRC0    : 4.0    : Baseline absolute neutrophil count (10^9/L)
  MTT      : 125    : Mean transit time (h)
  GAM      : 0.17   : Feedback exponent
  SLFU     : 0.90   : 5-FU slope on proliferating cells (L/mg)
  SLSN     : 130.0  : SN-38 slope (L/mg)
  SLOX     : 2.20   : Oxaliplatin slope (L/mg)
  SLFTD    : 0.50   : Trifluridine slope (L/mg)

  // ── Oxaliplatin neuropathy
  KNIN     : 0.0110 : Neuropathy accrual (1/h per mg/L)
  KNOUT    : 0.00032: Neuropathy resolution (1/h, t1/2 ~90 d)

  // ── Survival
  H0       : 1.5e-3 : Baseline death hazard at the reference burden (1/h)
  HEXP     : 2.6    : Tumour-burden exponent of the death hazard
  HREF     : 3.0e9  : Reference tumour burden for the hazard (cells)

$CMT @annotated
  CAPGUT  : Capecitabine in gut (mg)
  FU1     : 5-FU central (mg)
  FU2     : 5-FU peripheral (mg)
  FUE     : 5-FU effect site (mg/L)
  OX1     : Oxaliplatin central, ultrafilterable Pt (mg)
  OX2     : Oxaliplatin peripheral (mg)
  OXADD   : Pt-DNA adducts (relative units)
  IRI1    : Irinotecan central (mg)
  IRI2    : Irinotecan peripheral (mg)
  SN38    : SN-38 (mg)
  SN38G   : SN-38 glucuronide (mg)
  SNE     : SN-38 effect site (mg/L)
  BEV1    : Bevacizumab central (mg)
  BEV2    : Bevacizumab peripheral (mg)
  CPX     : VEGF-bevacizumab complex (nM)
  CTX1    : Cetuximab central (mg)
  CTX2    : Cetuximab peripheral (mg)
  PEM1    : Pembrolizumab central (mg)
  PEM2    : Pembrolizumab peripheral (mg)
  REGGUT  : Regorafenib in gut (mg)
  REG1    : Regorafenib central (mg)
  FTDGUT  : Trifluridine in gut (mg)
  FTD1    : Trifluridine central (mg)
  TS      : Chemo-sensitive tumour cells
  TR      : Chemo-resistant tumour cells
  TE      : Anti-EGFR-resistant tumour cells
  VEGF    : Free VEGF (nM)
  VASC    : Vascular support (relative, 1 = untreated)
  CD8     : CD8 effector tone (relative)
  CEA     : CEA (ng/mL)
  CTD     : ctDNA (mutant copies/mL)
  PROL    : Neutrophil progenitors (10^9/L)
  TR1     : Neutrophil transit 1 (10^9/L)
  TR2     : Neutrophil transit 2 (10^9/L)
  TR3     : Neutrophil transit 3 (10^9/L)
  CIRC    : Circulating neutrophils (10^9/L)
  NEURO   : Cumulative oxaliplatin neuropathy (relative)
  CUMHAZ  : Cumulative death hazard

$GLOBAL
  #define SAFEPOW(x, p) (((x) > 0.0) ? pow((x), (p)) : 0.0)
  #define EMAXF(x, ec50, h) (SAFEPOW((x), (h)) / (SAFEPOW((x), (h)) + pow((ec50), (h))))

$MAIN
  // exact initial conditions; every non-tumour state starts at its fixed point
  TS_0    = TS0 * (1.0 - RESFRAC - EGFRESF);
  TR_0    = TS0 * RESFRAC;
  TE_0    = TS0 * EGFRESF;
  VEGF_0  = VEGF0;
  VASC_0  = 1.0;
  CD8_0   = CD80 * ANTIG;
  CEA_0   = CEA0;
  CTD_0   = CTD0;
  PROL_0  = CIRC0;
  TR1_0   = CIRC0;
  TR2_0   = CIRC0;
  TR3_0   = CIRC0;
  CIRC_0  = CIRC0;
  NEURO_0 = 0.0;
  CUMHAZ_0= 0.0;


$ODE
  double TTOT = TS + TR + TE;
  if (TTOT < 1e-12) TTOT = 1e-12;

  // ══ PK ═════════════════════════════════════════════════════════════════════
  double CPFU = FU1 / V1FU;                              // mg/L
  double CLFU = VMFU / (KMFU + CPFU);                    // L/h, saturable
  dxdt_CAPGUT = -KACAP * CAPGUT;
  dxdt_FU1 = FCAP * KACAP * CAPGUT
             - CLFU * CPFU
             - QFU * CPFU + QFU * (FU2 / V2FU);
  dxdt_FU2 = QFU * CPFU - QFU * (FU2 / V2FU);
  // capecitabine-derived 5-FU is activated in the tumour by thymidine
  // phosphorylase, so the effect site sees more than plasma does
  double CLFU0 = VMFU / KMFU;                       // L/h at low concentration
  double CAPEXTRA = (TPGAIN - 1.0) * FCAP * KACAP * CAPGUT / CLFU0;
  dxdt_FUE = KE0FU * (CPFU + CAPEXTRA - FUE);

  double CPOX = OX1 / V1OX;
  dxdt_OX1 = -CLOX * CPOX - QOX * CPOX + QOX * (OX2 / V2OX);
  dxdt_OX2 =  QOX * CPOX - QOX * (OX2 / V2OX);
  dxdt_OXADD = KADD * CPOX - KREP * OXADD;

  double CPIRI = IRI1 / V1IRI;
  double CLSN  = CLSNO + CLSNG * UGTEFF;
  double CPSN  = SN38 / VSN;
  dxdt_IRI1 = -CLIRI * CPIRI - QIRI * CPIRI + QIRI * (IRI2 / V2IRI)
              - KCONV * IRI1;
  dxdt_IRI2 =  QIRI * CPIRI - QIRI * (IRI2 / V2IRI);
  dxdt_SN38  = KCONV * IRI1 - CLSN * CPSN;
  dxdt_SN38G = CLSNG * UGTEFF * CPSN - CLSNG_EL * (SN38G / VSN);
  dxdt_SNE   = KE0SN * (CPSN - SNE);

  // bevacizumab: binds free VEGF; the complex is a separate nmol pool
  double CPBEV   = BEV1 / V1BEV;                         // mg/L
  double BEVNM   = CPBEV / MWBEV * 1000.0;               // nM
  double BINDFLX = KONBEV * BEVNM * VEGF - KOFFBEV * CPX;   // nM/h
  dxdt_BEV1 = -CLBEV * CPBEV - QBEV * CPBEV + QBEV * (BEV2 / V2BEV)
              - BINDFLX * V1BEV * MWBEV / 1000.0;
  dxdt_BEV2 =  QBEV * CPBEV - QBEV * (BEV2 / V2BEV);
  dxdt_CPX  =  BINDFLX - KINTBEV * CPX;

  double KINV_T = KOUTV * VEGF0 * (1.0 - ANGT + ANGT * TTOT / TS0);
  dxdt_VEGF = KINV_T - KOUTV * VEGF - BINDFLX;

  // vascular support follows free VEGF with a floor
  double VSS = VASCMIN + (1.0 - VASCMIN) * SAFEPOW(VEGF / VEGF0, HVASC);
  if (VSS > 1.5) VSS = 1.5;
  dxdt_VASC = KVASC * (VSS - VASC);

  double CPCTX = CTX1 / V1CTX;
  double CTXNM = CPCTX / MWCTX * 1000.0;
  dxdt_CTX1 = -CLCTX * CPCTX - QCTX * CPCTX + QCTX * (CTX2 / V2CTX);
  dxdt_CTX2 =  QCTX * CPCTX - QCTX * (CTX2 / V2CTX);

  double CPPEM = PEM1 / V1PEM;
  double PEMNM = CPPEM / MWPEM * 1000.0;
  dxdt_PEM1 = -CLPEM * CPPEM - QPEM * CPPEM + QPEM * (PEM2 / V2PEM);
  dxdt_PEM2 =  QPEM * CPPEM - QPEM * (PEM2 / V2PEM);

  dxdt_REGGUT = -KAREG * REGGUT;
  dxdt_REG1   =  KAREG * REGGUT - CLREG * (REG1 / VREG);
  double CPREG = REG1 / VREG;

  dxdt_FTDGUT = -KAFTD * FTDGUT;
  dxdt_FTD1   =  KAFTD * FTDGUT - CLFTD * (FTD1 / VFTD);
  double CPFTD = FTD1 / VFTD;

  // ══ PD ═════════════════════════════════════════════════════════════════════
  double EFU  = EMAXF(FUE,   EC50FU,  HFU);
  double EOX  = EMAXF(OXADD, EC50OX,  HOX);
  double ESN  = EMAXF(SNE,   EC50SN,  HSN);
  double EREG = EMAXF(CPREG, EC50REG, 1.0);
  double EFTD = EMAXF(CPFTD, EC50FTD, 1.0);
  double OCTX = RASWT * (CTXNM / (KDCTX + CTXNM));
  double OPEM = PEMNM / (KDPEM + PEMNM);

  // immune tone: PD-1 blockade raises the effector input, scaled by antigenicity
  // the drug-free steady state is CD80*ANTIG for every patient, so baseline
  // immune pressure is already inside the fitted Gompertz growth rate and only
  // the PD-1-driven *increase* kills tumour
  double CD8IN = KCD8OUT * CD80 * ANTIG * (1.0 + EMAXPEM * OPEM);
  dxdt_CD8 = CD8IN - KCD8OUT * CD8;
  double KILLIMM = KIMM * INFILT * (CD8 - CD80 * ANTIG);
  if (KILLIMM < 0.0) KILLIMM = 0.0;

  double KILLCHEM = KFU * EFU + KOX * EOX + KSN * ESN
                    + KREG * EREG + KFTD * EFTD;
  // resistance is class-specific: the clone that escapes fluoropyrimidine and
  // platinum keeps most of its sensitivity to topoisomerase-I inhibition, which
  // is why irinotecan still works after oxaliplatin failure (Tournigand 2004)
  double KILLCHEM_FP = KFU * EFU + KOX * EOX + KREG * EREG + KFTD * EFTD;
  double KILLS = KILLCHEM + KCTX * OCTX + KILLIMM;
  double KILLR = RESFOLD * KILLCHEM_FP + TOPOX * KSN * ESN
                 + KCTX * OCTX + KILLIMM;
  double KILLE = KILLCHEM + KILLIMM;             // chemo-sensitive, EGFR-refractory

  // growth: Gompertz, plateau scaled by vascular support, slowed by targeted agents
  double PLAT = TMAX * VASC;
  double GLOG = log(PLAT / TTOT);
  if (GLOG < 0.0) GLOG = 0.0;
  double GINH = (1.0 - GICTX * OCTX) * (1.0 - GIREG * EREG) * (1.0 - GIFTD * EFTD);
  double GROW = KG * GLOG * GINH;

  dxdt_TS = GROW * TS - KILLS * TS - (KMUT + KMUTE) * TS;
  dxdt_TR = GROW * KGRFAC * TR - KILLR * TR + KMUT  * TS;
  dxdt_TE = GROW * KGRFAC * TE - KILLE * TE + KMUTE * TS;

  // ══ Biomarkers ═════════════════════════════════════════════════════════════
  dxdt_CEA = KCEAOUT * CEA0 * CEASEC * (TTOT / TS0) - KCEAOUT * CEA;

  double DEATHFLX = KILLS * TS + KILLR * TR + KILLE * TE;   // cells/h
  dxdt_CTD = KCTOUT * CTD0 * (TTOT / TS0)
             + CTSHED * (DEATHFLX / TS0)
             - KCTOUT * CTD;

  // ══ Myelosuppression (Friberg) ═════════════════════════════════════════════
  double KTR  = 4.0 / MTT;
  double EDRG = SLFU * CPFU + SLSN * CPSN + SLOX * CPOX + SLFTD * CPFTD;
  if (EDRG > 0.95) EDRG = 0.95;
  double FB = SAFEPOW(CIRC0 / (CIRC > 1e-4 ? CIRC : 1e-4), GAM);
  dxdt_PROL = KTR * PROL * (1.0 - EDRG) * FB - KTR * PROL;
  dxdt_TR1  = KTR * (PROL - TR1);
  dxdt_TR2  = KTR * (TR1  - TR2);
  dxdt_TR3  = KTR * (TR2  - TR3);
  dxdt_CIRC = KTR * (TR3  - CIRC);

  dxdt_NEURO = KNIN * CPOX - KNOUT * NEURO;

  dxdt_CUMHAZ = H0 * SAFEPOW(TTOT / HREF, HEXP);

$TABLE
  double TTOTAL = TS + TR + TE;
  double SLD    = SLD0 * SAFEPOW(TTOTAL / TS0, 1.0 / 3.0);
  double PCTSLD = (SLD - SLD0) / SLD0 * 100.0;
  double RESFR  = (TR + TE) / (TTOTAL + 1.0);
  double CFU    = FU1 / V1FU;
  double COX    = OX1 / V1OX;
  double CIRI   = IRI1 / V1IRI;
  double CSN    = SN38 / VSN;
  double CBEV   = BEV1 / V1BEV;
  double CCTX   = CTX1 / V1CTX;
  double CPEM   = PEM1 / V1PEM;
  double CREG   = REG1 / VREG;
  double CFTD   = FTD1 / VFTD;
  double EGFROCC= RASWT * ((CCTX / MWCTX * 1000.0) / (KDCTX + CCTX / MWCTX * 1000.0));
  double PD1OCC = (CPEM / MWPEM * 1000.0) / (KDPEM + CPEM / MWPEM * 1000.0);
  double SURV   = exp(-CUMHAZ);

$CAPTURE
  TTOTAL SLD PCTSLD RESFR CFU COX CIRI CSN CBEV CCTX CPEM CREG CFTD
  EGFROCC PD1OCC SURV
'

## ─────────────────────────────────────────────────────────────────────────────
## COMPILE
## ─────────────────────────────────────────────────────────────────────────────
crc_mod <- mcode("crc_qsp_v2", crc_code, quiet = TRUE)

CMTN <- function(name) which(names(mrgsolve::init(crc_mod)) == name)

## ─────────────────────────────────────────────────────────────────────────────
## REGIMEN BUILDERS
##   Each returns a data frame of dosing records (ID is added later).
##   cmt is the numeric compartment index, as required for a data set.
## ─────────────────────────────────────────────────────────────────────────────
.dose <- function(time, cmt, amt, dur = 0) {
  data.frame(time = time, cmt = CMTN(cmt), amt = amt, evid = 1,
             rate = if (dur > 0) amt / dur else 0, ii = 0, addl = 0)
}

reg_FOLFOX <- function(n_cycles = 12, bsa = 1.73, ox_dose = 85) {
  do.call(rbind, lapply(seq_len(n_cycles), function(i) {
    t0 <- (i - 1) * 14 * 24
    rbind(.dose(t0, "OX1", ox_dose * bsa, dur = 2),
          .dose(t0, "FU1", 400 * bsa),               # bolus
          .dose(t0, "FU1", 2400 * bsa, dur = 46))    # 46-h infusion
  }))
}

reg_FOLFIRI <- function(n_cycles = 12, bsa = 1.73, iri_dose = 180) {
  do.call(rbind, lapply(seq_len(n_cycles), function(i) {
    t0 <- (i - 1) * 14 * 24
    rbind(.dose(t0, "IRI1", iri_dose * bsa, dur = 1.5),
          .dose(t0, "FU1", 400 * bsa),
          .dose(t0, "FU1", 2400 * bsa, dur = 46))
  }))
}

## FOLFOXIRI as given in TRIBE: irinotecan 165, oxaliplatin 85, 5-FU 3200 mg/m2
## over 48 h, no bolus
reg_FOLFOXIRI <- function(n_cycles = 12, bsa = 1.73) {
  do.call(rbind, lapply(seq_len(n_cycles), function(i) {
    t0 <- (i - 1) * 14 * 24
    rbind(.dose(t0, "IRI1", 165 * bsa, dur = 1),
          .dose(t0, "OX1",   85 * bsa, dur = 2),
          .dose(t0, "FU1", 3200 * bsa, dur = 48))
  }))
}

reg_CAPOX <- function(n_cycles = 8, bsa = 1.73) {
  do.call(rbind, lapply(seq_len(n_cycles), function(i) {
    t0 <- (i - 1) * 21 * 24
    cap <- do.call(rbind, lapply(0:13, function(d)
      rbind(.dose(t0 + d * 24,      "CAPGUT", 1000 * bsa),
            .dose(t0 + d * 24 + 12, "CAPGUT", 1000 * bsa))))
    rbind(.dose(t0, "OX1", 130 * bsa, dur = 2), cap)
  }))
}

## 5-FU/LV + bevacizumab maintenance after an induction doublet/triplet
reg_5FU_MAINT <- function(start_cycle, n_cycles, bsa = 1.73) {
  if (n_cycles <= 0) return(reg_none())
  do.call(rbind, lapply(seq_len(n_cycles), function(i) {
    t0 <- (start_cycle + i - 2) * 14 * 24
    rbind(.dose(t0, "FU1", 400 * bsa),
          .dose(t0, "FU1", 2400 * bsa, dur = 46))
  }))
}

reg_BEV <- function(n_cycles = 12, wt = 70, q_days = 14, mgkg = 5) {
  do.call(rbind, lapply(seq_len(n_cycles), function(i)
    .dose((i - 1) * q_days * 24, "BEV1", mgkg * wt, dur = 0.5)))
}

reg_CTX <- function(n_weeks = 24, bsa = 1.73) {
  do.call(rbind, lapply(seq_len(n_weeks), function(i)
    .dose((i - 1) * 7 * 24, "CTX1", ifelse(i == 1, 400, 250) * bsa, dur = 2)))
}

reg_PEM <- function(n_cycles = 35) {
  do.call(rbind, lapply(seq_len(n_cycles), function(i)
    .dose((i - 1) * 21 * 24, "PEM1", 200, dur = 0.5)))
}

## regorafenib 160 mg daily, 3 weeks on / 1 week off
reg_REG <- function(n_cycles = 18) {
  do.call(rbind, lapply(seq_len(n_cycles), function(i) {
    t0 <- (i - 1) * 28 * 24
    do.call(rbind, lapply(0:20, function(d) .dose(t0 + d * 24, "REGGUT", 160)))
  }))
}

## trifluridine/tipiracil 35 mg/m2 BID days 1-5 and 8-12 of a 28-day cycle
reg_FTD <- function(n_cycles = 18, bsa = 1.73) {
  do.call(rbind, lapply(seq_len(n_cycles), function(i) {
    t0 <- (i - 1) * 28 * 24
    do.call(rbind, lapply(c(0:4, 7:11), function(d)
      rbind(.dose(t0 + d * 24,     "FTDGUT", 35 * bsa),
            .dose(t0 + d * 24 + 12, "FTDGUT", 35 * bsa))))
  }))
}

reg_none <- function() .dose(0, "FU1", 0)[0, , drop = FALSE]

combine_reg <- function(...) {
  parts <- Filter(function(x) !is.null(x) && nrow(x) > 0, list(...))
  if (!length(parts)) return(reg_none())
  do.call(rbind, parts)[order(do.call(rbind, parts)$time), ]
}

## ─────────────────────────────────────────────────────────────────────────────
## VIRTUAL POPULATION
##   Per-patient parameters.  Between-subject variability is lognormal except
##   where a fraction is drawn on the logit scale.
## ─────────────────────────────────────────────────────────────────────────────
rlnorm_cv <- function(n, mu, cv) mu * exp(rnorm(n, 0, sqrt(log(1 + cv^2))) -
                                            0.5 * log(1 + cv^2))

make_population <- function(n, msi = FALSE, line = 1L, raswt = TRUE,
                            ugt_poor_frac = 0.10, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  bsa <- rlnorm_cv(n, 1.78, 0.11)
  wt  <- rlnorm_cv(n, 74, 0.18)
  ## tumour burden at entry: SLD ~ 60 mm (RECIST target lesions), heavy tail
  ## later lines of therapy present with a larger burden
  sld_mu <- c(62, 62, 62)[min(line, 3L)]
  sld0 <- pmin(pmax(rlnorm_cv(n, sld_mu, 0.45), 15), 220)
  ts0  <- 4.95e8 * (sld0 / 60)^3
  ## growth: CRC metastasis volume doubling time, median ~95 d (Tanaka 2004)
  dt_mu <- if (msi) 85 else 95
  dt_d <- pmin(pmax(rlnorm_cv(n, dt_mu, 0.55), 20), 400)
  kg   <- log(2) / (dt_d * 24) / log(1e12 / ts0)
  ## pre-existing chemoresistance grows with the line of therapy
  res_mu <- c(0.010, 0.045, 0.120)[min(line, 3L)]
  if (msi) res_mu <- res_mu * 4.0     # MMR-deficient tumours resist 5-FU (Ribic 2003)
  resfrac <- pmin(rlnorm_cv(n, res_mu, 0.8), 0.6)
  egfresf <- pmin(rlnorm_cv(n, 0.004, 1.0), 0.25)
  ## immunology
  antig  <- if (msi) rlnorm_cv(n, 3.2, 0.35) else rlnorm_cv(n, 1.0, 0.30)
  ## a third of MSI-H tumours are immune-excluded and do not respond
  infilt <- if (msi) {
    excl <- rbinom(n, 1, 0.33)
    ifelse(excl == 1, rlnorm_cv(n, 0.03, 0.5), rlnorm_cv(n, 2.6, 0.45))
  } else rlnorm_cv(n, 0.55, 0.5)
  data.frame(
    ID       = seq_len(n),
    BSA      = bsa,
    WT       = wt,
    SLD0     = sld0,
    TS0      = ts0,
    KG       = kg,
    RESFRAC  = resfrac,
    EGFRESF  = egfresf,
    ANTIG    = antig,
    INFILT   = infilt,
    MSIH     = as.integer(msi),
    RASWT    = as.integer(raswt),
    UGTEFF   = ifelse(rbinom(n, 1, ugt_poor_frac) == 1, 0.5, 1.0),
    VMFU     = rlnorm_cv(n, 4000, 0.30),
    CLOX     = rlnorm_cv(n, 12, 0.25),
    CLIRI    = rlnorm_cv(n, 26, 0.30),
    CLBEV    = rlnorm_cv(n, 0.0086, 0.25),
    CLCTX    = rlnorm_cv(n, 0.0175, 0.25),
    CLPEM    = rlnorm_cv(n, 0.0092, 0.25),
    CLREG    = rlnorm_cv(n, 2.27, 0.35),
    CEA0     = pmin(pmax(rlnorm_cv(n, 25, 1.6), 1), 2000),
    CEASEC   = rbinom(n, 1, 0.85),
    CIRC0    = rlnorm_cv(n, 4.0, 0.25),
    MTT      = rlnorm_cv(n, 125, 0.20),
    KNIN     = rlnorm_cv(n, 0.0110, 0.45),
    RESFOLD  = pmin(rlnorm_cv(n, 0.30, 0.60), 0.85),
    TOPOX    = pmin(rlnorm_cv(n, 0.60, 0.50), 1.00)
  )
}

## ─────────────────────────────────────────────────────────────────────────────
## SIMULATION DRIVER
##   `regimen_fn(patient)` returns a dosing data frame for that patient, so the
##   dose can be scaled by that patient's BSA and weight.
## ─────────────────────────────────────────────────────────────────────────────
simulate_arm <- function(pop, regimen_fn, end_days = 1095, delta_h = 24 * 7,
                         extra_param = list(), fine = FALSE) {
  idata <- pop
  for (nm in names(extra_param)) idata[[nm]] <- extra_param[[nm]]
  dosing <- do.call(rbind, lapply(seq_len(nrow(pop)), function(i) {
    d <- regimen_fn(pop[i, ])
    if (is.null(d) || !nrow(d)) {
      data.frame(ID = pop$ID[i], time = 0, cmt = 1, amt = 0, evid = 0,
                 rate = 0, ii = 0, addl = 0)
    } else cbind(ID = pop$ID[i], d)
  }))
  tg <- if (fine) tgrid(0, end_days * 24, 1) else
    c(tgrid(0, 14 * 24, 6), tgrid(14 * 24, end_days * 24, delta_h))
  crc_mod %>%
    data_set(dosing) %>%
    idata_set(idata) %>%
    mrgsim(tgrid = tg, obsaug = TRUE, obsonly = TRUE,
           atol = 1e-8, rtol = 1e-6, maxsteps = 1e6) %>%
    as.data.frame()
}

## ─────────────────────────────────────────────────────────────────────────────
## RECIST 1.1 / PFS / OS ENGINE
##   Imaging every `assess_wk` weeks with measurement error; response confirmed
##   at the next assessment; PD = +20% over nadir AND +5 mm absolute, or death.
## ─────────────────────────────────────────────────────────────────────────────
recist_engine <- function(sim, pop, assess_wk = 8, meas_cv = 0.08,
                          max_months = 36, seed = 42) {
  set.seed(seed)
  sim <- sim[order(sim$ID, sim$time), ]
  ## death time from the cumulative hazard: first time CUMHAZ > -log(U)
  u <- stats::runif(nrow(pop))
  thr <- setNames(-log(u), as.character(pop$ID))
  res <- lapply(split(sim, sim$ID), function(d) {
    id <- d$ID[1]
    tdays <- d$time / 24
    ## death
    dth <- which(d$CUMHAZ >= thr[[as.character(id)]])
    t_death <- if (length(dth)) tdays[dth[1]] else Inf
    ## assessments
    at <- seq(0, min(max(tdays), max_months * 30.44), by = assess_wk * 7)
    if (length(at) > 1)                       # real visits slip by up to a week
      at[-1] <- pmax(at[-1] + stats::runif(length(at) - 1, -7, 7),
                     at[-length(at)] + 1)
    sld_true <- stats::approx(tdays, d$SLD, xout = at, rule = 2)$y
    sld_obs  <- sld_true * exp(stats::rnorm(length(at), 0, meas_cv))
    sld_obs[1] <- sld_true[1]               # baseline measured once
    sld_obs <- sld_obs[at <= t_death]
    at      <- at[at <= t_death]
    if (length(at) < 2) {
      return(data.frame(ID = id, BOR = "NE", t_pfs = min(t_death, at[1]),
                        pfs_event = 1, t_os = min(t_death, max_months * 30.44),
                        os_event = is.finite(t_death), best_pct = NA_real_,
                        wk8_pct = NA_real_))
    }
    base <- sld_obs[1]
    pct  <- (sld_obs - base) / base * 100
    nadir <- cummin(sld_obs)
    pd <- which(seq_along(sld_obs) > 1 &
                  sld_obs >= 1.20 * c(Inf, nadir[-length(nadir)]) &
                  sld_obs - c(Inf, nadir[-length(nadir)]) >= 5)
    t_pd <- if (length(pd)) at[pd[1]] else Inf
    ## confirmed PR: <=-30% at two consecutive assessments before PD
    pr_idx <- which(pct <= -30 & at < t_pd)
    conf_pr <- any(diff(pr_idx) == 1) ||
      (length(pr_idx) && max(at[pr_idx]) >= min(t_pd, max(at)) - 1e-9 &&
         length(pr_idx) >= 2)
    cr <- any(sld_obs[-1] <= 0.10 * base & at[-1] < t_pd)
    bor <- if (cr) "CR" else if (conf_pr) "PR" else
      if (length(pd) && pd[1] == 2) "PD" else if (is.finite(t_pd)) "SD" else "SD"
    t_pfs <- min(t_pd, t_death, na.rm = TRUE)
    pfs_event <- is.finite(t_pfs)
    if (!pfs_event) t_pfs <- max(at)
    w8 <- if (length(at) >= 2) pct[2] else NA_real_
    data.frame(ID = id, BOR = bor, t_pfs = t_pfs, pfs_event = as.integer(pfs_event),
               t_os = min(t_death, max_months * 30.44),
               os_event = as.integer(is.finite(t_death)),
               best_pct = min(pct), wk8_pct = w8)
  })
  do.call(rbind, res)
}

km_median <- function(time, event) {
  o <- order(time); time <- time[o]; event <- event[o]
  n <- length(time); s <- 1; at_risk <- n
  for (i in seq_len(n)) {
    if (event[i] == 1) s <- s * (1 - 1 / at_risk)
    at_risk <- at_risk - 1
    if (s <= 0.5) return(time[i])
  }
  NA_real_
}

km_at <- function(time, event, t) {
  o <- order(time); time <- time[o]; event <- event[o]
  n <- length(time); s <- 1; at_risk <- n
  for (i in seq_len(n)) {
    if (time[i] > t) break
    if (event[i] == 1) s <- s * (1 - 1 / at_risk)
    at_risk <- at_risk - 1
  }
  s
}

arm_summary <- function(rec, label) {
  data.frame(
    arm       = label,
    n         = nrow(rec),
    ORR       = mean(rec$BOR %in% c("CR", "PR")) * 100,
    DCR       = mean(rec$BOR %in% c("CR", "PR", "SD")) * 100,
    ETS30     = mean(rec$wk8_pct <= -20, na.rm = TRUE) * 100,
    mPFS_mo   = km_median(rec$t_pfs, rec$pfs_event) / 30.44,
    mOS_mo    = km_median(rec$t_os,  rec$os_event)  / 30.44,
    depth_med = stats::median(rec$best_pct, na.rm = TRUE)
  )
}

## Grade 3/4 neutropenia: ANC nadir < 1.0 x 10^9/L during treatment
tox_summary <- function(sim, pop, horizon_days = 180) {
  s <- sim[sim$time <= horizon_days * 24, ]
  nad <- tapply(s$CIRC, s$ID, min)
  neu <- tapply(s$NEURO, s$ID, max)
  data.frame(
    g34_neutropenia = mean(nad < 1.0) * 100,
    g4_neutropenia  = mean(nad < 0.5) * 100,
    median_nadir    = stats::median(nad),
    neuro_g2plus    = mean(neu > 1.0) * 100
  )
}

## =============================================================================
## SCENARIOS
## =============================================================================
if (!exists("CRC_SOURCE_ONLY") || !isTRUE(CRC_SOURCE_ONLY)) {

  N <- as.integer(Sys.getenv("CRC_N", "200"))
  message(sprintf("CRC QSP v2 — running virtual trials with n = %d per arm", N))

  pop1  <- make_population(N, line = 1L, seed = 2026)        # 1st line, RAS-WT, MSS
  pop1m <- pop1; pop1m$RASWT <- 0L                           # RAS-mutant comparator
  popM  <- make_population(N, msi = TRUE, line = 1L, seed = 777)
  pop3  <- make_population(N, line = 3L, seed = 31)          # refractory

  bsa_of <- function(p) p$BSA
  wt_of  <- function(p) p$WT

  scen <- list(
    "1_BSC"            = list(pop = pop1,  fn = function(p) reg_none()),
    "2_FOLFOX"         = list(pop = pop1,  fn = function(p) reg_FOLFOX(26, bsa_of(p))),
    "3_FOLFIRI"        = list(pop = pop1,  fn = function(p) reg_FOLFIRI(26, bsa_of(p))),
    "4_FOLFOX_BEV"     = list(pop = pop1,  fn = function(p)
      combine_reg(reg_FOLFOX(26, bsa_of(p)), reg_BEV(26, wt_of(p)))),
    "5_FOLFIRI_BEV"    = list(pop = pop1,  fn = function(p)
      combine_reg(reg_FOLFIRI(26, bsa_of(p)), reg_BEV(26, wt_of(p)))),
    ## TRIBE design: 12 induction cycles, then 5-FU/LV + bevacizumab maintenance
    "6_FOLFOXIRI_BEV"  = list(pop = pop1,  fn = function(p)
      combine_reg(reg_FOLFOXIRI(12, bsa_of(p)), reg_5FU_MAINT(13, 14, bsa_of(p)),
                  reg_BEV(26, wt_of(p)))),
    "7_FOLFIRI_BEV_TRIBE" = list(pop = pop1, fn = function(p)
      combine_reg(reg_FOLFIRI(12, bsa_of(p)), reg_5FU_MAINT(13, 14, bsa_of(p)),
                  reg_BEV(26, wt_of(p)))),
    "8_FOLFIRI_CTX_WT" = list(pop = pop1,  fn = function(p)
      combine_reg(reg_FOLFIRI(26, bsa_of(p)), reg_CTX(52, bsa_of(p)))),
    "9_FOLFIRI_CTX_MT" = list(pop = pop1m, fn = function(p)
      combine_reg(reg_FOLFIRI(26, bsa_of(p)), reg_CTX(52, bsa_of(p)))),
    "10_PEMBRO_MSIH"   = list(pop = popM,  fn = function(p) reg_PEM(35)),
    "11_CHEMO_MSIH"    = list(pop = popM,  fn = function(p)
      combine_reg(reg_FOLFOX(26, bsa_of(p)), reg_BEV(26, wt_of(p)))),
    "12_REGORAFENIB"   = list(pop = pop3,  fn = function(p) reg_REG(18)),
    "13_TAS102"        = list(pop = pop3,  fn = function(p) reg_FTD(18, bsa_of(p))),
    "14_BSC_REFRACTORY"= list(pop = pop3,  fn = function(p) reg_none()),
    "15_CAPOX"         = list(pop = pop1,  fn = function(p) reg_CAPOX(17, bsa_of(p))),
    "16_FOLFIRI_UGT28" = list(pop = transform(pop1, UGTEFF = 0.5),
                              fn = function(p) reg_FOLFIRI(26, bsa_of(p)))
  )

  sims <- list(); recs <- list(); summ <- list(); toxs <- list()
  for (nm in names(scen)) {
    message("  arm: ", nm)
    s <- simulate_arm(scen[[nm]]$pop, scen[[nm]]$fn, end_days = 1095)
    r <- recist_engine(s, scen[[nm]]$pop)
    sims[[nm]] <- s
    recs[[nm]] <- r
    summ[[nm]] <- arm_summary(r, nm)
    toxs[[nm]] <- cbind(arm = nm, tox_summary(s, scen[[nm]]$pop))
  }
  arm_tbl <- do.call(rbind, summ)
  tox_tbl <- do.call(rbind, toxs)
  rownames(arm_tbl) <- NULL; rownames(tox_tbl) <- NULL
  ## written here as well, so a later failure cannot lose the trial results
  write.csv(arm_tbl, "crc_virtual_trials.csv", row.names = FALSE)
  write.csv(tox_tbl, "crc_toxicity.csv", row.names = FALSE)
  saveRDS(list(arm = arm_tbl, tox = tox_tbl, recs = recs),
          file.path(tempdir(), "crc_arms.rds"))

  cat("\n================ VIRTUAL TRIAL RESULTS ================\n")
  print(within(arm_tbl, {
    ORR <- round(ORR, 1); DCR <- round(DCR, 1); ETS30 <- round(ETS30, 1)
    mPFS_mo <- round(mPFS_mo, 1); mOS_mo <- round(mOS_mo, 1)
    depth_med <- round(depth_med, 1)
  }))
  cat("\n================ TOXICITY ================\n")
  print(within(tox_tbl, {
    g34_neutropenia <- round(g34_neutropenia, 1)
    g4_neutropenia  <- round(g4_neutropenia, 1)
    median_nadir    <- round(median_nadir, 2)
    neuro_g2plus    <- round(neuro_g2plus, 1)
  }))

  ## ── PK checks on a single reference patient ───────────────────────────────
  ref <- make_population(1, seed = 1)
  ref$BSA <- 1.73; ref$WT <- 70
  for (p in c("VMFU", "CLOX", "CLIRI", "CLBEV", "CLCTX", "CLPEM", "CLREG"))
    ref[[p]] <- as.numeric(param(crc_mod)[[p]])
  pk_fx <- simulate_arm(ref, function(p) reg_FOLFOX(1, 1.73), end_days = 14,
                        fine = TRUE)
  pk_fi <- simulate_arm(ref, function(p) reg_FOLFIRI(1, 1.73), end_days = 14,
                        fine = TRUE)
  pk_bv <- simulate_arm(ref, function(p) reg_BEV(6, 70), end_days = 90, fine = TRUE)
  pk_cx <- simulate_arm(ref, function(p) reg_CTX(8, 1.73), end_days = 60, fine = TRUE)
  pk_pm <- simulate_arm(ref, function(p) reg_PEM(6), end_days = 126, fine = TRUE)
  pk_rg <- simulate_arm(ref, function(p) reg_REG(1), end_days = 21, fine = TRUE)

  trap <- function(t, y) sum(diff(t) * (head(y, -1) + tail(y, -1)) / 2)
  fu_css <- with(subset(pk_fx, time > 6 & time <= 48), mean(CFU))
  fu_auc <- with(subset(pk_fx, time <= 48), trap(time, CFU))
  ox_cmax <- max(pk_fx$COX)
  iri_cmax <- max(pk_fi$CIRI)
  sn_cmax <- max(pk_fi$CSN) * 1000                       # ng/mL
  sn_auc  <- with(subset(pk_fi, time <= 336), trap(time, CSN))
  bev_tr <- pk_bv$CBEV[which.min(abs(pk_bv$time - 6 * 14 * 24))]
  ctx_tr <- pk_cx$CCTX[which.min(abs(pk_cx$time - 8 * 7 * 24))]
  pem_tr <- pk_pm$CPEM[which.min(abs(pk_pm$time - 6 * 21 * 24))]
  reg_ss  <- subset(pk_rg, time >= 19 * 24 & time <= 20 * 24)
  reg_cmax <- max(reg_ss$CREG)
  reg_auc <- trap(reg_ss$time, reg_ss$CREG)

  ## UGT1A1 effect on SN-38 exposure
  ref28 <- ref; ref28$UGTEFF <- 0.5
  pk_fi28 <- simulate_arm(ref28, function(p) reg_FOLFIRI(1, 1.73), end_days = 14,
                          fine = TRUE)
  sn_auc28 <- with(subset(pk_fi28, time <= 336), trap(time, CSN))

  ## ── untreated fixed point ─────────────────────────────────────────────────
  ref_np <- ref; ref_np$KG <- 0
  fp <- simulate_arm(ref_np, function(p) reg_none(), end_days = 365)
  fp_states <- c("VEGF", "VASC", "CD8", "CEA", "CTD", "CIRC", "TTOTAL")
  fp_drift <- sapply(fp_states, function(s)
    max(abs(fp[[s]] - fp[[s]][1])) / max(abs(fp[[s]][1]), 1e-12))

  ## ── adjuvant FOLFOX (MOSAIC): micrometastatic disease ────────────────────
  adj_pop <- make_population(N, line = 1L, seed = 99)
  ## only a minority of resected patients harbour occult micrometastases; the
  ## rest are cured by surgery and can never relapse
  has_mrd <- stats::rbinom(N, 1, 0.38)
  adj_pop$TS0 <- ifelse(has_mrd == 1, 10^stats::runif(N, 4.0, 8.0), 1)
  adj_pop$SLD0 <- 60
  adj_pop$KG <- log(2) / (pmin(pmax(rlnorm_cv(N, 95, 0.55), 20), 400) * 24) /
    log(1e12 / adj_pop$TS0)
  adj_obs <- simulate_arm(adj_pop, function(p) reg_none(), end_days = 1825,
                          delta_h = 24 * 14)
  adj_fox <- simulate_arm(adj_pop, function(p) reg_FOLFOX(12, bsa_of(p)),
                          end_days = 1825, delta_h = 24 * 14)
  ## relapse = detectable disease, i.e. total burden back above 10^9 cells
  dfs5 <- function(sim) {
    rel <- tapply(seq_len(nrow(sim)), sim$ID, function(ix) {
      d <- sim[ix, ]
      w <- which(d$TTOTAL > 1e9 & d$time <= 1825 * 24)
      if (length(w)) d$time[w[1]] / 24 else Inf
    })
    mean(is.infinite(rel)) * 100
  }
  dfs_obs <- dfs5(adj_obs); dfs_fox <- dfs5(adj_fox)

  ## ── CALIBRATION TABLE ─────────────────────────────────────────────────────
  g <- function(arm, col) arm_tbl[[col]][arm_tbl$arm == arm]
  tx <- function(arm, col) tox_tbl[[col]][tox_tbl$arm == arm]
  cal <- function(target, source, obs, lo, hi, model)
    data.frame(target = target, source = source, observed = obs,
               lo = lo, hi = hi, model = model,
               pass = model >= lo & model <= hi)

  calib <- rbind(
    cal("5-FU Css, 2400 mg/m2 over 46 h (mg/L)", "Gamelin 1998 / Kaldate 2012",
        "0.4-0.7", 0.35, 0.75, fu_css),
    cal("5-FU AUC per 46-h infusion (mg*h/L)", "Gamelin 1998 TDM target",
        "20-30", 18, 32, fu_auc),
    cal("Ultrafilterable Pt Cmax, 85 mg/m2 (mg/L)", "Graham 2000",
        "0.8-1.5", 0.7, 1.7, ox_cmax),
    cal("Irinotecan Cmax, 180 mg/m2 (mg/L)", "Mathijssen 2001",
        "1.5-3.5", 1.2, 4.0, iri_cmax),
    cal("SN-38 Cmax (ng/mL)", "Mathijssen 2001", "20-50", 15, 60, sn_cmax),
    cal("SN-38 AUC per cycle (mg*h/L)", "Mathijssen 2001", "0.3-0.6", 0.25, 0.7,
        sn_auc),
    cal("SN-38 AUC ratio, UGT1A1*28/*28 vs *1/*1", "Innocenti 2004",
        "1.3-1.6", 1.25, 1.75, sn_auc28 / sn_auc),
    cal("Bevacizumab trough, 5 mg/kg q2w (mg/L)", "Lu 2008 popPK",
        "~40-60", 30, 80, bev_tr),
    cal("Cetuximab trough, 250 mg/m2 weekly (mg/L)", "Dirks 2008 / label",
        "40-90", 35, 100, ctx_tr),
    cal("Pembrolizumab trough, 200 mg q3w (mg/L)", "Elassaiss-Schaap 2017",
        "15-30", 12, 38, pem_tr),
    cal("Regorafenib steady-state Cmax, 160 mg (mg/L)", "label / Mross 2012",
        "2.0-4.0", 1.5, 5.5, reg_cmax),
    cal("Regorafenib steady-state AUC0-24, 160 mg (mg*h/L)", "label", "50-90",
        40, 110, reg_auc),

    cal("Untreated mCRC median OS (months)", "Scheithauer 1993 BSC arm",
        "~5-8", 4.0, 9.0, g("1_BSC", "mOS_mo")),
    cal("FOLFOX 1st line ORR (%)", "de Gramont 2000 / Tournigand 2004",
        "50-56", 38, 62, g("2_FOLFOX", "ORR")),
    cal("FOLFOX 1st line median PFS (months)", "Tournigand 2004", "8.0-8.5",
        6.5, 10.0, g("2_FOLFOX", "mPFS_mo")),
    cal("FOLFIRI 1st line ORR (%)", "Tournigand 2004", "56", 40, 65,
        g("3_FOLFIRI", "ORR")),
    cal("FOLFIRI 1st line median PFS (months)", "Tournigand 2004", "8.5",
        6.5, 10.5, g("3_FOLFIRI", "mPFS_mo")),
    cal("FOLFOX+bev median PFS (months)", "Saltz 2008 NO16966", "9.4",
        8.0, 11.0, g("4_FOLFOX_BEV", "mPFS_mo")),
    cal("FOLFOX+bev minus FOLFOX PFS (months)", "Saltz 2008 NO16966", "+1.4",
        0.3, 3.0, g("4_FOLFOX_BEV", "mPFS_mo") - g("2_FOLFOX", "mPFS_mo")),
    cal("FOLFIRI+bev ORR (%)", "Falcone 2014 TRIBE control", "53", 40, 64,
        g("7_FOLFIRI_BEV_TRIBE", "ORR")),
    cal("FOLFIRI+bev median PFS (months)", "Falcone 2014 TRIBE control", "9.7",
        8.0, 11.5, g("7_FOLFIRI_BEV_TRIBE", "mPFS_mo")),
    cal("FOLFIRI+bev median OS (months)", "Falcone 2014 TRIBE control", "25.8",
        20, 31, g("7_FOLFIRI_BEV_TRIBE", "mOS_mo")),
    cal("FOLFOXIRI+bev ORR (%)", "Falcone 2014 TRIBE", "65", 55, 76,
        g("6_FOLFOXIRI_BEV", "ORR")),
    cal("FOLFOXIRI+bev median PFS (months)", "Falcone 2014 TRIBE", "12.1",
        10, 14.5, g("6_FOLFOXIRI_BEV", "mPFS_mo")),
    cal("FOLFOXIRI+bev median OS (months)", "Falcone 2014 TRIBE", "29.8",
        24, 36, g("6_FOLFOXIRI_BEV", "mOS_mo")),
    cal("TRIBE triplet minus doublet PFS gain (months)", "Falcone 2014 TRIBE",
        "+2.4", 0.8, 4.5,
        g("6_FOLFOXIRI_BEV", "mPFS_mo") - g("7_FOLFIRI_BEV_TRIBE", "mPFS_mo")),
    cal("TRIBE triplet minus doublet ORR gain (points)", "Falcone 2014 TRIBE",
        "+12", 4, 24,
        g("6_FOLFOXIRI_BEV", "ORR") - g("7_FOLFIRI_BEV_TRIBE", "ORR")),
    cal("FOLFIRI+cetuximab ORR, RAS-WT (%)", "Van Cutsem 2011 CRYSTAL",
        "57.3", 48, 68, g("8_FOLFIRI_CTX_WT", "ORR")),
    cal("FOLFIRI+cetuximab median PFS, RAS-WT (months)", "Van Cutsem 2011",
        "9.9", 8.5, 11.5, g("8_FOLFIRI_CTX_WT", "mPFS_mo")),
    cal("Cetuximab ORR gain over FOLFIRI, RAS-WT (points)", "CRYSTAL",
        "+17.6", 6, 28, g("8_FOLFIRI_CTX_WT", "ORR") - g("3_FOLFIRI", "ORR")),
    cal("Cetuximab ORR gain, RAS-mutant (points)", "CRYSTAL KRAS-mut subgroup",
        "~0", -7, 7, g("9_FOLFIRI_CTX_MT", "ORR") - g("3_FOLFIRI", "ORR")),
    cal("Pembrolizumab ORR, MSI-H 1st line (%)", "Andre 2020 KEYNOTE-177",
        "43.8", 34, 54, g("10_PEMBRO_MSIH", "ORR")),
    cal("Pembrolizumab median PFS, MSI-H (months)", "Andre 2020 KEYNOTE-177",
        "16.5", 11, 24, g("10_PEMBRO_MSIH", "mPFS_mo")),
    cal("Chemotherapy ORR, MSI-H control (%)", "Andre 2020 KEYNOTE-177",
        "33.1", 24, 44, g("11_CHEMO_MSIH", "ORR")),
    cal("Chemotherapy median PFS, MSI-H control (months)", "KEYNOTE-177",
        "8.2", 6.0, 10.5, g("11_CHEMO_MSIH", "mPFS_mo")),
    cal("Pembrolizumab primary-progression rate, MSI-H (%)", "KEYNOTE-177",
        "29.4", 20, 40, mean(recs[["10_PEMBRO_MSIH"]]$BOR == "PD") * 100),
    cal("Regorafenib ORR, refractory (%)", "Grothey 2013 CORRECT", "1.0",
        0, 6, g("12_REGORAFENIB", "ORR")),
    cal("Regorafenib median PFS (months)", "Grothey 2013 CORRECT", "1.9",
        1.2, 3.0, g("12_REGORAFENIB", "mPFS_mo")),
    cal("Regorafenib median OS (months)", "Grothey 2013 CORRECT", "6.4",
        5.0, 8.5, g("12_REGORAFENIB", "mOS_mo")),
    cal("TAS-102 median OS (months)", "Mayer 2015 RECOURSE", "7.1",
        5.5, 9.0, g("13_TAS102", "mOS_mo")),
    cal("TAS-102 median PFS (months)", "Mayer 2015 RECOURSE", "2.0",
        1.3, 3.2, g("13_TAS102", "mPFS_mo")),
    cal("Placebo median OS, refractory (months)", "CORRECT / RECOURSE placebo",
        "5.0-5.3", 3.8, 6.5, g("14_BSC_REFRACTORY", "mOS_mo")),
    cal("CAPOX ORR 1st line (%)", "Cassidy 2008 NO16966 CAPOX arm", "~37-48",
        32, 58, g("15_CAPOX", "ORR")),

    cal("FOLFOX grade 3/4 neutropenia (%)", "de Gramont 2000 / MOSAIC",
        "~41", 28, 56, tx("2_FOLFOX", "g34_neutropenia")),
    cal("FOLFIRI grade 3/4 neutropenia (%)", "Douillard 2000 / Tournigand 2004",
        "~24-28", 15, 40, tx("3_FOLFIRI", "g34_neutropenia")),
    cal("FOLFOXIRI grade 3/4 neutropenia (%)", "Falcone 2014 TRIBE", "50",
        38, 65, tx("6_FOLFOXIRI_BEV", "g34_neutropenia")),
    cal("UGT1A1*28/*28 vs wild type, grade 3/4 neutropenia ratio",
        "Hoskins 2007 meta-analysis", "~2", 1.3, 3.5,
        tx("16_FOLFIRI_UGT28", "g34_neutropenia") /
          max(tx("3_FOLFIRI", "g34_neutropenia"), 1e-9)),
    cal("Oxaliplatin grade >=2 neuropathy after 12 cycles (%)", "MOSAIC",
        "~32", 20, 48, tx("2_FOLFOX", "neuro_g2plus")),

    cal("MOSAIC 5-year DFS, FOLFOX (%)", "Andre 2004 / 2009", "73.3",
        66, 80, dfs_fox),
    cal("MOSAIC 5-year DFS, observation (%)", "Andre 2004 / 2009", "67.4",
        60, 75, dfs_obs),
    cal("MOSAIC 5-year DFS gain (points)", "Andre 2004 / 2009", "+5.9",
        1.5, 12, dfs_fox - dfs_obs),

    cal("Untreated non-tumour state drift over 1 year (relative)",
        "model self-consistency", "0", 0, 1e-6, max(fp_drift))
  )
  calib$model <- round(calib$model, 4)
  write.csv(calib, "crc_calibration.csv", row.names = FALSE)
  write.csv(arm_tbl, "crc_virtual_trials.csv", row.names = FALSE)

  cat("\n================ CALIBRATION ================\n")
  print(calib[, c("target", "observed", "model", "pass")], row.names = FALSE)
  cat(sprintf("\nCALIBRATION: %d / %d targets within range\n",
              sum(calib$pass), nrow(calib)))
  cat(sprintf("Untreated fixed-point drift (max over states, 1 year): %.3e\n",
              max(fp_drift)))
}
