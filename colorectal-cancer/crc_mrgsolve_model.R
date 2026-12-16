## =============================================================================
## Colorectal Cancer (CRC) — Quantitative Systems Pharmacology Model
## mrgsolve ODE implementation — v2.0 (2026-12-16 validation rebuild)
##
## Scope: first- and later-line metastatic colorectal cancer (mCRC).
##
## v1.0 (2026-06-23) was discarded during validation.  It had never been run:
## the scenario block passed plain data frames to as_data_set(), used rate = -2
## with no D_ parameter, and several ODEs were dimensionally inconsistent
## (SN-38 eliminated as CL*amount, bevacizumab binding mixing nM and mg,
## monoclonal-antibody clearances entered in L/h from L/day sources, free VEGF
## 1000-fold above its physiological level, a CEA equation whose steady state
## was 1 ng/mL against an initial value of 10, and anti-VEGF entered as a
## cytotoxic kill term).  Untreated tumour reached carrying capacity in about a
## month.  See crc_validation_report.md.
##
## ─────────────────────────────────────────────────────────────────────────────
## Units
##   time          hours
##   drug amounts  mg          (compartment amounts)
##   drug conc.    mg/L = ug/mL (small molecules), nM (monoclonal antibodies)
##   tumour        cells       (1e9 cells per cm3 of tumour)
##   VEGF          nM
##   neutrophils   10^9/L
##
## 29 ODE states
##   PK  (18) 5-FU x3, oxaliplatin x3, irinotecan/SN-38 x4,
##            bevacizumab x2 + VEGF x2, cetuximab x2, pembrolizumab x2
##   PD  (11) sensitive and resistant tumour, tumour perfusion, CD8 effectors,
##            CEA, ctDNA, and a 5-compartment Friberg myelosuppression chain
##
## Design decisions that differ from v1 and are the point of the rebuild
##   * Bevacizumab is cytostatic, not cytotoxic.  It lowers the tumour growth
##     rate through a perfusion state; it does not add to the kill rate.  This
##     is what NO16966 shows: bevacizumab improved PFS (9.4 vs 8.0 mo) with no
##     improvement in response rate (47 vs 49 %).
##   * Cetuximab acts only when RAS/BRAF are wild type, and the model is
##     required to reproduce the *null* result in RAS-mutant disease.
##   * Pembrolizumab acts only through CD8 effector expansion, which requires
##     a high neoantigen load (MSI-H).  In MSS disease the model must be flat.
##   * Endpoints (ORR, median PFS) are read off a virtual population with
##     RECIST 1.1 rules and 8-weekly scans, not off one deterministic curve.
##
## Author: Claude Code Routine (CCR).  v1 2026-06-23, v2 2026-12-16.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

## ─────────────────────────────────────────────────────────────────────────────
## MODEL CODE
## ─────────────────────────────────────────────────────────────────────────────
crc_code <- '
$PROB
# Colorectal cancer QSP model v2.0

$PARAM
  // ── covariates ────────────────────────────────────────────────────────────
  BSA     = 1.73    // m2
  WT      = 70      // kg
  RASWT   = 1       // 1 = RAS/BRAF wild type (cetuximab can work), 0 = mutant
  MSI     = 0       // 1 = MSI-H / dMMR, 0 = MSS
  UGTPM   = 0       // 1 = UGT1A1*28/*28 poor glucuronidator
  DPDdef  = 0       // 1 = partial DPYD deficiency (5-FU clearance halved)

  // ── 5-FU PK (3 cmt: central, peripheral, effect site) ─────────────────────
  CL_FU   = 170     // L/h   (~98 L/h/m2; 46-h infusion Css ~0.53 mg/L)
  V1_FU   = 25      // L
  Q_FU    = 50      // L/h
  V2_FU   = 35      // L
  KE0_FU  = 0.35    // 1/h   effect-site equilibration (TS inhibition)

  // ── oxaliplatin PK (ultrafiltrable platinum) ──────────────────────────────
  CL_OX   = 15      // L/h
  V1_OX   = 60      // L
  Q_OX    = 10      // L/h
  V2_OX   = 350     // L
  KADD    = 0.045   // 1/h   Pt-DNA adduct formation per mg/L of Pt-UF
  KREP    = 0.012   // 1/h   nucleotide-excision repair

  // ── irinotecan / SN-38 PK ─────────────────────────────────────────────────
  CL_IRI  = 24      // L/h
  V1_IRI  = 60      // L
  Q_IRI   = 30      // L/h
  V2_IRI  = 150     // L
  FM_SN   = 0.035   // fraction of irinotecan converted to SN-38
  V_SN    = 280     // L
  CLG_SN  = 12      // L/h   UGT1A1 glucuronidation
  CLO_SN  = 5.5     // L/h   other (biliary) SN-38 elimination
  UGTF    = 0.45    // multiplier on CLG_SN when UGTPM = 1
  KE0_SN  = 0.30    // 1/h   effect site

  // ── bevacizumab PK + VEGF ─────────────────────────────────────────────────
  CL_BEV  = 0.0083  // L/h   (0.20 L/day; t1/2 ~20 d)  v1 used 0.197 L/h
  V1_BEV  = 2.92    // L
  Q_BEV   = 0.0092  // L/h
  V2_BEV  = 2.40    // L
  MW_BEV  = 149     // kDa
  VEGF0   = 0.0015  // nM    free plasma VEGF-A (~70 pg/mL)   v1 used 1.25 nM
  KOUTV   = 0.35    // 1/h   free VEGF elimination (t1/2 ~2 h)
  KON_BEV = 100     // 1/nM/h
  KOFF_BEV= 50      // 1/h   (Kd = 0.5 nM)
  KINT_BEV= 0.01    // 1/h   complex clearance

  // ── cetuximab PK ──────────────────────────────────────────────────────────
  CL_CTX  = 0.0200  // L/h   (0.48 L/day)                     v1 used 0.384 L/h
  V1_CTX  = 2.90    // L
  Q_CTX   = 0.020   // L/h
  V2_CTX  = 2.00    // L
  MW_CTX  = 152     // kDa
  KD_CTX  = 1.0     // nM    EGFR occupancy Kd

  // ── pembrolizumab PK ──────────────────────────────────────────────────────
  CL_PEM  = 0.0088  // L/h   (0.21 L/day; t1/2 ~22 d)         v1 used 0.214 L/h
  V1_PEM  = 3.50    // L
  Q_PEM   = 0.017   // L/h
  V2_PEM  = 3.20    // L
  MW_PEM  = 149     // kDa
  KD_PEM  = 0.027   // nM    PD-1 occupancy Kd

  // ── tumour ────────────────────────────────────────────────────────────────
  TVDT    = 110     // days  untreated tumour-volume doubling time
  TUM0    = 2.2e10  // cells at baseline (SLD 35 mm, 1e9 cells/cm3)
  SLD0    = 35      // mm    baseline sum of longest diameters
  FR0     = 2e-3    // pre-existing drug-resistant fraction
  KMUT    = 9.5e-6  // 1/h   sensitive -> resistant conversion
  RRES    = 0.15    // residual chemosensitivity of resistant cells
  KCAP    = 2.0e12  // cells carrying capacity
  KLOSS   = 0.30    // cell-loss factor (spontaneous death / growth)

  // ── cytotoxic kill ────────────────────────────────────────────────────────
  KMAX_FU = 0.00243 // 1/h
  KC50_FU = 0.25    // mg/L at the effect site
  KMAX_OX = 0.00231 // 1/h
  KC50_OX = 0.55    // adduct units
  KMAX_SN = 0.00403 // 1/h
  KC50_SN = 0.012   // mg/L at the effect site
  SENS    = 1       // individual sensitivity multiplier (ETA in $MAIN)
  EKAP    = 0.0090  // 1/h  saturation of the summed cytotoxic kill rate.
                    // Cytotoxics combined at full dose are sub-additive; a
                    // triplet is not three doublets.  Without this the model
                    // gave FOLFOXIRI an ORR of 93 % where TRIBE reports 65 %.

  // ── bevacizumab PD (cytostatic, via perfusion) ────────────────────────────
  EC50_V  = 0.0005  // nM    free VEGF for half-maximal perfusion support
  VFLOOR  = 0.88    // VEGF-independent perfusion floor
  KPERF   = 0.004   // 1/h   perfusion turnover

  // ── cetuximab PD ──────────────────────────────────────────────────────────
  EMAX_CTX = 0.80   // max EGFR-pathway inhibition (RAS wild type only)
  KMAX_CTX = 0.00010// 1/h   anti-EGFR kill at full occupancy
  CSTAT_CTX= 0.12   // fractional growth-rate inhibition at full occupancy

  // ── immune / pembrolizumab PD ─────────────────────────────────────────────
  ANTIG   = 0.04    // antigenicity of MSS tumours
  ANTIG_H = 1.00    // antigenicity of MSI-H tumours
  KPROL_T = 0.0060  // 1/h   CD8 effector recruitment
  KDTH_T  = 0.0050  // 1/h   CD8 effector loss
  TMAX_T  = 3.0     // normalised CD8 effector ceiling
  EMAX_PD1= 7.0     // fold increase in recruitment at full PD-1 blockade
  KMAX_IMM= 0.0018  // 1/h   maximum immune kill
  KC_T    = 0.60    // CD8 effector level for half-maximal immune kill

  // ── regorafenib (steady-state exposure switch, CORRECT) ───────────────────
  REG     = 0       // 1 = regorafenib on
  REG_CSS = 3.9     // mg/L  steady-state regorafenib
  EC50_REG= 2.6     // mg/L
  CSTAT_REG= 0.24   // fractional growth inhibition at Emax
  KMAX_REG= 0.00018 // 1/h   (deliberately near-null: CORRECT ORR 1 %)

  // ── biomarkers ────────────────────────────────────────────────────────────
  CEA0    = 10      // ng/mL at baseline tumour burden
  CEAN    = 2.0     // ng/mL contributed by normal tissue
  KOUT_CEA= 0.0058  // 1/h   (t1/2 ~5 d)
  KSHED   = 2.2e-12 // ng/mL per cell death event
  KOUT_CT = 0.46    // 1/h   ctDNA elimination (t1/2 ~1.5 h)

  // ── neutrophils (Friberg 2002 semi-mechanistic model) ─────────────────────
  CIRC0   = 5.0     // 10^9/L
  MTT     = 125     // h
  GAM     = 0.17
  SL_FU   = 1.10    // L/mg  slope on 5-FU plasma conc.
  SL_OX   = 6.50    // L/mg  slope on Pt-UF
  SL_SN   = 85      // L/mg  slope on SN-38
  TOXS    = 1       // individual myelosuppression sensitivity (ETA in $MAIN)

$CMT
  FU1 FU2 FUE                 // 5-FU central, peripheral, effect site
  OX1 OX2 PTDNA               // oxaliplatin central, peripheral, DNA adducts
  IRI1 IRI2 SN38 SNE          // irinotecan central/periph, SN-38, SN-38 effect
  BEV1 BEV2 VEGF BVC          // bevacizumab central/periph, free VEGF, complex
  CTX1 CTX2                   // cetuximab
  PEM1 PEM2                   // pembrolizumab
  TS TR                       // sensitive / resistant tumour cells
  PERF                        // tumour perfusion (1 = untreated baseline)
  TEFF                        // CD8 effector level (normalised)
  CEA CTDNA                   // biomarkers
  PROL TR1 TR2 TR3 CIRC       // Friberg myelosuppression chain

$GLOBAL
  // Individual constants shared between $MAIN and $ODE.  v1 duplicated the
  // growth-rate formula in two places, which is exactly how the two copies
  // drift apart; here it is derived once.
  double iKGNET, iKGROSS, iANTg, iTUM0g, iSENSg, iCLFUg, iTOXS, iCIRC0;

$MAIN
  // individual variability
  double iSENS = SENS * exp(ETA(1));
  double iTVDT = TVDT * exp(ETA(2));
  double iTUM0 = TUM0 * exp(ETA(3));
  double iFR0  = FR0  * exp(ETA(4));
  double iCLFU = CL_FU * exp(ETA(5)) * (DPDdef > 0.5 ? 0.5 : 1.0);
  double iANT  = (MSI > 0.5 ? ANTIG_H : ANTIG) * exp(ETA(6));
  iTOXS  = TOXS  * exp(ETA(7));
  iCIRC0 = CIRC0 * exp(ETA(8));

  // baseline CD8 effector level: analytic fixed point of the TEFF equation at
  // the untreated tumour burden with no PD-1 blockade.  Keeping this exact is
  // what makes the untreated arm a true baseline instead of a transient.
  double TEFF0 = KPROL_T * iANT / (KDTH_T + KPROL_T * iANT / TMAX_T);
  double KIMM0 = KMAX_IMM * iANT * TEFF0 / (TEFF0 + KC_T);

  // gross growth rate chosen so that the *net* untreated rate reproduces TVDT
  iKGNET  = log(2.0) / (iTVDT * 24.0);
  iKGROSS = iKGNET * (1.0 + KLOSS) + KIMM0;
  iANTg   = iANT;
  iTUM0g  = iTUM0;
  iSENSg  = iSENS;
  iCLFUg  = iCLFU;

  // initial conditions
  TS_0    = iTUM0 * (1.0 - iFR0);
  TR_0    = iTUM0 * iFR0;
  PERF_0  = 1.0;
  TEFF_0  = TEFF0;
  VEGF_0  = VEGF0;
  CEA_0   = CEA0;
  PROL_0  = iCIRC0;
  TR1_0   = iCIRC0;
  TR2_0   = iCIRC0;
  TR3_0   = iCIRC0;
  CIRC_0  = iCIRC0;

  // ctDNA baseline: fixed point at the baseline death flux
  double DTH0 = (KLOSS * iKGNET + KIMM0) * iTUM0;
  CTDNA_0 = KSHED * DTH0 / KOUT_CT;

  double KTR = 4.0 / MTT;

$ODE
  // ── concentrations ────────────────────────────────────────────────────────
  double Cfu  = FU1 / V1_FU;                  // mg/L
  double Cox  = OX1 / V1_OX;                  // mg/L
  double Ciri = IRI1 / V1_IRI;                // mg/L
  double Csn  = SN38 / V_SN;                  // mg/L
  double Cbev = BEV1 / V1_BEV / MW_BEV * 1000.0;   // mg/L -> nM
  double Cctx = CTX1 / V1_CTX / MW_CTX * 1000.0;   // nM
  double Cpem = PEM1 / V1_PEM / MW_PEM * 1000.0;   // nM

  // ── small-molecule PK ─────────────────────────────────────────────────────
  dxdt_FU1 = -(iCLFUg + Q_FU) / V1_FU * FU1 + Q_FU / V2_FU * FU2;
  dxdt_FU2 =  Q_FU / V1_FU * FU1 - Q_FU / V2_FU * FU2;
  dxdt_FUE =  KE0_FU * (Cfu - FUE);

  dxdt_OX1 = -(CL_OX + Q_OX) / V1_OX * OX1 + Q_OX / V2_OX * OX2;
  dxdt_OX2 =  Q_OX / V1_OX * OX1 - Q_OX / V2_OX * OX2;
  dxdt_PTDNA = KADD * Cox - KREP * PTDNA;

  double CLG = CLG_SN * (UGTPM > 0.5 ? UGTF : 1.0);
  dxdt_IRI1 = -(CL_IRI + Q_IRI) / V1_IRI * IRI1 + Q_IRI / V2_IRI * IRI2;
  dxdt_IRI2 =  Q_IRI / V1_IRI * IRI1 - Q_IRI / V2_IRI * IRI2;
  dxdt_SN38 =  FM_SN * CL_IRI / V1_IRI * IRI1 - (CLG + CLO_SN) / V_SN * SN38;
  dxdt_SNE  =  KE0_SN * (Csn - SNE);

  // ── monoclonal antibodies ─────────────────────────────────────────────────
  // VEGF binding consumes a negligible mass of antibody relative to the dose
  // (free VEGF is ~1.5 pM against ~500 nM antibody), so the antibody PK is
  // linear and the TMDD acts on the VEGF side only.
  dxdt_BEV1 = -(CL_BEV + Q_BEV) / V1_BEV * BEV1 + Q_BEV / V2_BEV * BEV2;
  dxdt_BEV2 =  Q_BEV / V1_BEV * BEV1 - Q_BEV / V2_BEV * BEV2;

  double VPROD = KOUTV * VEGF0 * (1.0 + 0.5 * ((TS + TR) / iTUM0g - 1.0));
  if (VPROD < 0) VPROD = 0;
  dxdt_VEGF = VPROD - KOUTV * VEGF - KON_BEV * Cbev * VEGF + KOFF_BEV * BVC;
  dxdt_BVC  = KON_BEV * Cbev * VEGF - (KOFF_BEV + KINT_BEV) * BVC;

  dxdt_CTX1 = -(CL_CTX + Q_CTX) / V1_CTX * CTX1 + Q_CTX / V2_CTX * CTX2;
  dxdt_CTX2 =  Q_CTX / V1_CTX * CTX1 - Q_CTX / V2_CTX * CTX2;

  dxdt_PEM1 = -(CL_PEM + Q_PEM) / V1_PEM * PEM1 + Q_PEM / V2_PEM * PEM2;
  dxdt_PEM2 =  Q_PEM / V1_PEM * PEM1 - Q_PEM / V2_PEM * PEM2;

  // ── drug effects ──────────────────────────────────────────────────────────
  double E_FU = KMAX_FU * FUE   / (KC50_FU + FUE   + 1e-12);
  double E_OX = KMAX_OX * PTDNA / (KC50_OX + PTDNA + 1e-12);
  double E_SN = KMAX_SN * SNE   / (KC50_SN + SNE   + 1e-12);

  double OCC_CTX = Cctx / (KD_CTX + Cctx + 1e-12);
  double EGFRinh = EMAX_CTX * OCC_CTX * RASWT;
  double E_CTX   = KMAX_CTX * EGFRinh;

  double OCC_PD1 = Cpem / (KD_PEM + Cpem + 1e-12);

  double E_REG   = REG * REG_CSS / (EC50_REG + REG * REG_CSS + 1e-12);

  double Esum  = E_FU + E_OX + E_SN;
  double Esat  = Esum / (1.0 + Esum / EKAP);          // sub-additive cytotoxics
  double KILLs = iSENSg * (Esat + E_CTX) + KMAX_REG * E_REG;
  double KILLr = iSENSg * RRES * Esat + KMAX_REG * E_REG;

  // ── perfusion (bevacizumab target) ────────────────────────────────────────
  double VSUP  = (VEGF / (EC50_V + VEGF + 1e-15)) /
                 (VEGF0 / (EC50_V + VEGF0));
  if (VSUP > 1.0) VSUP = 1.0;
  double PTGT  = VFLOOR + (1.0 - VFLOOR) * VSUP;
  dxdt_PERF    = KPERF * (PTGT - PERF);

  // ── CD8 effectors ─────────────────────────────────────────────────────────
  double BURD  = (TS + TR) / iTUM0g;
  if (BURD > 4.0) BURD = 4.0;
  dxdt_TEFF = KPROL_T * iANTg * BURD * (1.0 + EMAX_PD1 * OCC_PD1)
                * (1.0 - TEFF / TMAX_T)
              - KDTH_T * TEFF;
  // Killing efficiency scales with antigenicity as well as effector number:
  // the same CD8 count cannot kill an MSS tumour it does not recognise.  This
  // is what keeps pembrolizumab null in MSS disease, as KEYNOTE-177 requires.
  double KIMM = KMAX_IMM * iANTg * TEFF / (TEFF + KC_T);

  // ── tumour ────────────────────────────────────────────────────────────────
  double KGNET_O = iKGNET;
  double KGROSS  = iKGROSS;
  double CSTAT   = (1.0 - CSTAT_CTX * EGFRinh / EMAX_CTX)
                 * (1.0 - CSTAT_REG * E_REG);
  double TOT     = TS + TR;
  double LOGIS   = 1.0 - TOT / KCAP;
  if (LOGIS < 0) LOGIS = 0;

  double GROWs = KGROSS * PERF * CSTAT * LOGIS * TS;
  double GROWr = KGROSS * PERF * (1.0 - CSTAT_REG * E_REG) * LOGIS * TR;
  double DIEs  = (KLOSS * KGNET_O + KIMM + KILLs) * TS;
  double DIEr  = (KLOSS * KGNET_O + KIMM + KILLr) * TR;

  dxdt_TS = GROWs - DIEs - KMUT * TS;
  dxdt_TR = GROWr - DIEr + KMUT * TS;

  // ── biomarkers ────────────────────────────────────────────────────────────
  dxdt_CEA   = KOUT_CEA * (CEAN + (CEA0 - CEAN) * TOT / TUM0) - KOUT_CEA * CEA;
  dxdt_CTDNA = KSHED * (DIEs + DIEr) - KOUT_CT * CTDNA;

  // ── neutrophils ───────────────────────────────────────────────────────────
  double EDRUG = iTOXS * (SL_FU * Cfu + SL_OX * Cox + SL_SN * Csn);
  if (EDRUG > 0.95) EDRUG = 0.95;
  double FB = pow(iCIRC0 / (CIRC + 1e-6), GAM);
  if (FB > 5.0) FB = 5.0;
  double KTRo = 4.0 / MTT;
  dxdt_PROL = KTRo * PROL * (1.0 - EDRUG) * FB - KTRo * PROL;
  dxdt_TR1  = KTRo * (PROL - TR1);
  dxdt_TR2  = KTRo * (TR1 - TR2);
  dxdt_TR3  = KTRo * (TR2 - TR3);
  dxdt_CIRC = KTRo * (TR3 - CIRC);

$TABLE
  double CP_FU  = FU1 / V1_FU;
  double CP_OX  = OX1 / V1_OX;
  double CP_IRI = IRI1 / V1_IRI;
  double CP_SN  = SN38 / V_SN * 1000.0;                      // ng/mL
  double CP_BEV = BEV1 / V1_BEV;                             // mg/L (ug/mL)
  double CP_CTX = CTX1 / V1_CTX;                             // mg/L
  double CP_PEM = PEM1 / V1_PEM;                             // mg/L
  double TUMTOT = TS + TR;
  double SLD    = SLD0 * pow(TUMTOT / TUM0, 1.0 / 3.0);      // mm
  double PCT    = (SLD - SLD0) / SLD0 * 100.0;
  double RFRAC  = TR / (TS + TR + 1e-6);
  double VEGFpM = VEGF * 1000.0;                             // pM
  double OCCCTX = (CTX1 / V1_CTX / MW_CTX * 1000.0) /
                  (KD_CTX + CTX1 / V1_CTX / MW_CTX * 1000.0 + 1e-12);
  double OCCPD1 = (PEM1 / V1_PEM / MW_PEM * 1000.0) /
                  (KD_PEM + PEM1 / V1_PEM / MW_PEM * 1000.0 + 1e-12);
  double ANC     = CIRC;
  double CEAo   = CEA;
  double CTDNAo = CTDNA;
  double TEFFo  = TEFF;
  double PERFo  = PERF;

$OMEGA @name IIV @labels ETA_SENS ETA_TVDT ETA_TUM0 ETA_FR0 ETA_CLFU ETA_ANTIG ETA_TOXS ETA_CIRC0
  0.45 0.16 0.25 0.50 0.06 1.00 0.30 0.04

$CAPTURE
  CP_FU CP_OX CP_IRI CP_SN CP_BEV CP_CTX CP_PEM
  TUMTOT SLD PCT RFRAC VEGFpM OCCCTX OCCPD1 ANC
  CEAo CTDNAo TEFFo PERFo RASWT MSI UGTPM
'

## ─────────────────────────────────────────────────────────────────────────────
## BUILD
## ─────────────────────────────────────────────────────────────────────────────
crc_model <- function(quiet = TRUE) {
  mcode_cache("crc_qsp_v2", crc_code, quiet = quiet)
}

## ─────────────────────────────────────────────────────────────────────────────
## DOSING REGIMENS
##   All helpers return an mrgsolve data set (one ID) in hours.
##   mFOLFOX6 : oxaliplatin 85 mg/m2 2 h + 5-FU 400 mg/m2 bolus
##              + 5-FU 2400 mg/m2 over 46 h, q2w
##   FOLFIRI  : irinotecan 180 mg/m2 90 min + same 5-FU backbone, q2w
##   FOLFOXIRI: oxaliplatin 85 + irinotecan 165 + 5-FU 3200 mg/m2 / 48 h, q2w
##   bevacizumab 5 mg/kg q2w (90 min); cetuximab 400 then 250 mg/m2 weekly;
##   pembrolizumab 200 mg q3w (30 min)
## ─────────────────────────────────────────────────────────────────────────────
.ev <- function(time, cmt, amt, dur) {
  data.frame(time = time, cmt = cmt, amt = amt,
             rate = if (dur > 0) amt / dur else 0,
             evid = 1L, cmt_name = cmt, stringsAsFactors = FALSE)[,
             c("time", "cmt", "amt", "rate", "evid")]
}

crc_regimen <- function(regimen = c("none", "FOLFOX", "FOLFIRI", "FOLFOXIRI",
                                    "FOLFOX_BEV", "FOLFIRI_BEV",
                                    "FOLFOXIRI_BEV", "FOLFIRI_CTX",
                                    "PEMBRO", "REGORAFENIB"),
                        n_cycles = 12, bsa = 1.73, wt = 70,
                        cycle_h = 14 * 24) {
  regimen <- match.arg(regimen)
  ev <- list()
  add <- function(...) ev[[length(ev) + 1L]] <<- .ev(...)

  has_ox   <- regimen %in% c("FOLFOX", "FOLFOX_BEV", "FOLFOXIRI", "FOLFOXIRI_BEV")
  has_iri  <- regimen %in% c("FOLFIRI", "FOLFIRI_BEV", "FOLFIRI_CTX",
                             "FOLFOXIRI", "FOLFOXIRI_BEV")
  has_fu   <- has_ox || has_iri
  triplet  <- regimen %in% c("FOLFOXIRI", "FOLFOXIRI_BEV")
  has_bev  <- grepl("BEV", regimen)
  has_ctx  <- regimen == "FOLFIRI_CTX"

  if (has_fu) {
    for (i in seq_len(n_cycles)) {
      t0 <- (i - 1) * cycle_h
      if (has_ox)  add(t0, "OX1",  85 * bsa, 2)
      if (has_iri) add(t0, "IRI1", (if (triplet) 165 else 180) * bsa, 1.5)
      if (!triplet) add(t0, "FU1", 400 * bsa, 0)          # bolus
      add(t0, "FU1", (if (triplet) 3200 else 2400) * bsa,
          if (triplet) 48 else 46)
    }
  }
  if (has_bev) {
    for (i in seq_len(n_cycles)) add((i - 1) * cycle_h, "BEV1", 5 * wt, 1.5)
  }
  if (has_ctx) {
    n_wk <- ceiling(n_cycles * cycle_h / (7 * 24))
    for (i in seq_len(n_wk)) {
      add((i - 1) * 7 * 24, "CTX1", if (i == 1) 400 * bsa else 250 * bsa, 2)
    }
  }
  if (regimen == "PEMBRO") {
    n_c <- ceiling(n_cycles * cycle_h / (21 * 24))
    for (i in seq_len(n_c)) add((i - 1) * 21 * 24, "PEM1", 200, 0.5)
  }
  if (length(ev) == 0L) {
    # "none" and "REGORAFENIB" carry no events; a zero-amount placebo dose
    # keeps the data-set machinery happy without perturbing any compartment.
    return(data.frame(ID = 1, time = 0, cmt = "FU1", amt = 0, rate = 0,
                      evid = 1L))
  }
  out <- do.call(rbind, ev)
  out <- out[order(out$time), , drop = FALSE]
  cbind(ID = 1, out)
}

## ─────────────────────────────────────────────────────────────────────────────
## SIMULATION HELPERS
## ─────────────────────────────────────────────────────────────────────────────
crc_simulate <- function(mod, regimen = "FOLFOX", n_cycles = 12,
                         end = 24 * 540, delta = 24, params = list(),
                         nid = 1, seed = 20261216, obsonly = TRUE,
                         delta_fine = NULL) {
  data <- crc_regimen(regimen, n_cycles = n_cycles)
  if (regimen == "REGORAFENIB") params$REG <- 1
  if (nid > 1) {
    data <- do.call(rbind, lapply(seq_len(nid), function(i) {
      d <- data; d$ID <- i; d
    }))
  }
  m <- mod
  if (length(params)) m <- do.call(param, c(list(m), params))
  # A single-subject run must be the typical subject.  Leaving $OMEGA active
  # here was a v2 draft bug: every "deterministic" scenario silently drew its
  # own random effects, so the untreated arm did not start at SLD 35 mm.
  if (nid == 1) m <- zero_re(m) else set.seed(seed)
  tg <- if (is.null(delta_fine)) tgrid(0, end, delta) else
    c(tgrid(0, 24 * 7, delta_fine), tgrid(0, end, delta))
  out <- m %>%
    data_set(data) %>%
    mrgsim(tgrid = tg, obsonly = obsonly, nocb = FALSE) %>%
    as.data.frame()
  out$regimen <- regimen
  out$day <- out$time / 24
  out$month <- out$day / 30.4375
  out
}

## RECIST 1.1 endpoints from an 8-weekly scan schedule -------------------------
## Response is evaluated on SLD only (this is a lesion-sum model, so new
## lesions and non-target progression are outside its scope — a known and
## recorded limitation).
crc_recist <- function(sim, scan_weeks = 8, max_months = 30, jitter_d = 7,
                       seed = 991) {
  scan_d0 <- seq(0, max_months * 30.4375, by = scan_weeks * 7)
  set.seed(seed)
  ids <- unique(sim$ID)
  # Trials allow a window around each protocol scan date; without it every
  # subject progresses on the same 8-week grid and the KM median can only take
  # the values 1.84, 3.7, 5.5 ... months.
  off <- stats::runif(length(ids), -jitter_d, jitter_d)
  names(off) <- as.character(ids)
  out <- lapply(split(sim, sim$ID), function(d) {
    scan_d <- scan_d0
    scan_d[-1] <- pmax(scan_d0[-1] + off[[as.character(d$ID[1])]], 7)
    sld <- approx(d$day, d$SLD, xout = scan_d, rule = 2)$y
    base <- sld[1]
    nadir <- cummin(sld)
    best <- min(sld[-1]) / base - 1
    # progression: >=20 % and >=5 mm above nadir
    prog <- which(sld[-1] >= nadir[-length(nadir)] * 1.20 &
                    sld[-1] >= nadir[-length(nadir)] + 5)
    pfs_d <- if (length(prog)) scan_d[prog[1] + 1] else NA_real_
    # RECIST 1.1 best overall response: PD only when the disease progresses at
    # or before the first post-baseline assessment, so that no SD/PR/CR is ever
    # recorded.  Scoring PD on "best >= +20 %" instead (the v2 draft) reports
    # 0 % PD in every arm, because a patient who grows steadily is still under
    # +20 % at the first 8-week scan.
    first_pd <- length(prog) && prog[1] == 1L
    resp <- if (best <= -0.30) "PR/CR" else if (first_pd) "PD" else "SD"
    data.frame(ID = d$ID[1], best_pct = best * 100, response = resp,
               pfs_days = pfs_d,
               pfs_months = pfs_d / 30.4375,
               censored = is.na(pfs_d),
               nadir_anc = min(d$ANC, na.rm = TRUE),
               cea_nadir = min(d$CEAo, na.rm = TRUE))
  })
  do.call(rbind, out)
}

## Median PFS with right-censoring at the simulation horizon -------------------
crc_median_pfs <- function(rec, horizon_months = 30) {
  t <- ifelse(rec$censored, horizon_months, rec$pfs_months)
  ev <- !rec$censored
  o <- order(t)
  t <- t[o]; ev <- ev[o]
  n <- length(t); s <- 1; med <- NA_real_
  for (i in seq_len(n)) {
    if (ev[i]) {
      s <- s * (1 - 1 / (n - i + 1))
      if (s <= 0.5 && is.na(med)) med <- t[i]
    }
  }
  med
}

## ─────────────────────────────────────────────────────────────────────────────
## DEMONSTRATION — seven treatment scenarios
## Runs only when this file is executed directly (Rscript), not when sourced
## by the Shiny app or the validation script.
## ─────────────────────────────────────────────────────────────────────────────
crc_scenarios <- list(
  "1_Untreated"        = list(regimen = "none",          params = list()),
  "2_FOLFOX"           = list(regimen = "FOLFOX",        params = list()),
  "3_FOLFIRI"          = list(regimen = "FOLFIRI",       params = list()),
  "4_FOLFOX_BEV"       = list(regimen = "FOLFOX_BEV",    params = list()),
  "5_FOLFIRI_CTX_RASWT"= list(regimen = "FOLFIRI_CTX",   params = list(RASWT = 1)),
  "6_FOLFIRI_CTX_RASMT"= list(regimen = "FOLFIRI_CTX",   params = list(RASWT = 0)),
  "7_FOLFOXIRI_BEV"    = list(regimen = "FOLFOXIRI_BEV", params = list()),
  "8_PEMBRO_MSIH"      = list(regimen = "PEMBRO",        params = list(MSI = 1)),
  "9_PEMBRO_MSS"       = list(regimen = "PEMBRO",        params = list(MSI = 0)),
  "10_REGORAFENIB"     = list(regimen = "REGORAFENIB",   params = list())
)

crc_demo <- function(nid = 1) {
  mod <- crc_model()
  res <- lapply(names(crc_scenarios), function(nm) {
    s <- crc_scenarios[[nm]]
    o <- crc_simulate(mod, regimen = s$regimen, params = s$params,
                      n_cycles = 12, end = 24 * 540, nid = nid,
                      delta_fine = 1)
    o$scenario <- nm
    o
  })
  all <- do.call(rbind, res)
  cat("\n=== CRC QSP v2.0 — deterministic scenario summary ===\n")
  tab <- all %>%
    group_by(scenario) %>%
    summarise(best_pct_SLD = round(min(PCT), 1),
              SLD_12mo = round(SLD[which.min(abs(day - 365))], 1),
              CEA_nadir = round(min(CEAo), 2),
              resist_frac_end = signif(RFRAC[which.max(day)], 3),
              ANC_nadir = round(min(ANC), 2),
              .groups = "drop")
  print(as.data.frame(tab))
  invisible(all)
}

if (sys.nframe() == 0L) {
  crc_demo()
}
