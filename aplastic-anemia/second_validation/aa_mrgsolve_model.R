# =============================================================================
#  aa_mrgsolve_model.R — Acquired aplastic anaemia QSP model (v2, 2026-12-12)
#  후천성 재생불량성 빈혈 QSP 모델 (v2)
#
#  source("aa_mrgsolve_model.R") defines AA_MODEL_CODE and aa_model(), which
#  compiles the model once per R session.  Scenarios, dosing, virtual
#  populations and virtual trials live in aa_sim.R; checks in aa_validation.R.
#
#  TIME UNIT: DAYS throughout (PK rate constants are per day).
#
#  Structure (33 ODE states)
#   PK (11)   horse ATG (1-cmt IV) · rabbit ATG (2-cmt IV) · ciclosporin (oral,
#             1-cmt) · eltrombopag (oral, 1-cmt) · danazol (oral, 1-cmt) ·
#             filgrastim (SC, 1-cmt)
#   Immune (2)  TEFF autoreactive effector T cells (1 = untreated diagnosis);
#               TREG regulatory T cells (1 = healthy) — mutual-inhibition switch
#   Marrow (4)  HSPC host stem/progenitor pool, PNH (GPI-) HSPC, DONOR HSPC
#               (after transplant), COND conditioning intensity
#   Lineages (10) erythroid progenitor -> reticulocyte -> RBC, transfused RBC;
#                 myeloid progenitor -> post-mitotic pool -> blood neutrophils;
#                 megakaryocyte -> platelets, transfused platelets
#   Outcomes (6)  survival, cumulative RBC and platelet units, cumulative
#                 incidence of clonal evolution, telomere length, transplant
#                 toxicity
#
#  Core equations
#   dTEFF = rT·fTreg·(1-Icsa)·T·(1-T/Tm) - dT·T - kATG(C)·T - kC·COND·T
#   dTREG = kR·(Rset(T)·(1-aR·Icsa) - R) - fR·kATG(C)·R         (Rset falls as T rises)
#   dHSPC = rH·S·H·(1-Htot) - kK·T·H - kC·COND·H                (S = 1 - Iifn + EPAG + danazol)
#   lineage outputs = M(Htot)·(1-Iprog_L(T))·AMP_L(feedback) (+ EPAG on MK)
#   kK is solved from the diagnosis HSPC fraction H_DX, so the untreated
#   patient sits on a fixed point; aa_sim.R equilibrates the lineages and the
#   transfusion controllers once before every run (aa_equilibrate()).
#
#  Units: ATG mg/L (= ug/mL); ciclosporin ng/mL (whole blood); eltrombopag
#  ug/mL; danazol ng/mL; filgrastim ng/mL; counts in clinical units
#  (Hb g/dL, ANC and platelets 10^9/L, ARC 10^9/L).
#
#  Calibration (detail in aa_validation_report.md, sources in aa_references.md)
#   PK: ATGAM label t1/2 5.7 d; Feng 2014 (rATG binds lymphocytes ~1 month,
#       hATG ~2 weeks); Neoral label (CL 0.3 L/h/kg, t1/2 ~8 h, target trough
#       150-250 ng/mL); Promacta label / Farrell 2014 (t1/2 21-32 h, ITP AUC
#       168 ug.h/mL at 75 mg); filgrastim label (t1/2 3.5 h).
#   Response: Scheinberg 2011, Townsley 2017, RACE 2022 and its 2-year update,
#       Frickhofen 1991, Marsh 1999, Tichelli 2011, Olnes 2012 / Desmond 2014,
#       Sugimori 2006, Rosenfeld 2003, Scheinberg 2010, Townsley 2016,
#       Camitta 1976, Locasciulli 2007, Bacigalupo 2015.
#   ASSUMPTIONS that are calibrated, not emergent, are marked [CAL] below.
# =============================================================================

AA_MODEL_CODE <- '
$PROB Acquired aplastic anaemia QSP model v2 (time in days)

$PARAM
// ---------------- patient ----------------
WT      = 70     // kg
H_DX    = 0.06   // HSPC pool at diagnosis, fraction of normal (SAA ~0.04-0.08) [CAL]
PNH0    = 0.0    // GPI-negative share of the HSPC pool at diagnosis (0-1)
R_DX    = 0.50   // Treg at diagnosis vs healthy (Solomou 2007: about half)
TEL0    = 0.0    // age-adjusted telomere length at diagnosis, kb below median (negative = short)
EAS     = 0      // 1 = East Asian (eltrombopag exposure about 2x)

// ---------------- horse ATG (ATGAM) ----------------
V_HA    = 5.5    // L  (plasma + interstitial IgG space)
CL_HA   = 0.67   // L/d  -> t1/2 5.7 d (label)
EC_HA   = 250    // mg/L for half-maximal T-cell killing
FR_HA   = 0.15   // Treg kill relative to Teff (hATG spares Treg) [CAL, hypothesis]

// ---------------- rabbit ATG (Thymoglobulin) ----------------
V_RA    = 4.0    // L
CL_RA   = 1.00   // L/d
Q_RA    = 0.60   // L/d
VP_RA   = 10.0   // L
EC_RA   = 6.0    // mg/L
FR_RA   = 3.00   // Treg kill relative to Teff (deeper CD4 depletion, Feng 2014) [CAL, hypothesis]
EC_RAH  = 2.0    // mg/L for half-maximal anti-progenitor effect of rATG [CAL, hypothesis]
EM_RAH  = 1.00   // HSPC self-renewal lost at rATG saturation (cross-reactive anti-progenitor antibodies;
                 // Feng 2014: deeper early neutropenia) [CAL, hypothesis for Scheinberg 2011]
KMAX_A  = 0.15   // /d maximal ATG kill rate (hATG: ~1-log depletion; Pool 2026)

// ---------------- ciclosporin (oral, Neoral-type) ----------------
KA_CSA  = 24     // /d   (tmax ~1.5-2 h)
BIO_CSA = 0.40
V_CSA   = 80     // L    central (whole blood)
CL_CSA  = 504    // L/d  (0.30 L/h/kg)
Q_CSA   = 1100   // L/d  inter-compartmental
VP_CSA  = 220    // L    peripheral (Vss ~4.3 L/kg)
IC_CSA  = 220    // ng/mL, half-maximal inhibition of T-cell expansion
IM_CSA  = 0.95

// ---------------- eltrombopag ----------------
KA_EP   = 14     // /d
CL_EP   = 10.8   // L/d  apparent (CL/F 0.45 L/h; ITP AUC 168 ug.h/mL at 75 mg)
V_EP    = 19.5   // L    apparent  -> t1/2 ~30 h
EC_EP   = 8.0    // ug/mL
EM_EPH  = 2.00   // max added HSPC self-renewal (IFN-gamma-insensitive c-Mpl route, Alvarado 2019) [CAL]
EM_EPM  = 0.40   // max added megakaryocyte drive [CAL]

// ---------------- danazol ----------------
KA_DAN  = 12     // /d
CL_DAN  = 1440   // L/d apparent
V_DAN   = 860    // L apparent  -> t1/2 ~10 h
EC_DAN  = 300    // ng/mL
EM_DANE = 0.40   // max erythroid amplification
EM_DANH = 0.10   // max added HSPC self-renewal
EM_DANT = 0.55   // kb/y telomere elongation at Emax (Townsley 2016: +386 bp at 24 mo) [CAL]

// ---------------- filgrastim ----------------
KA_G    = 8      // /d
CL_G    = 190    // L/d apparent  (t1/2 ~3.5 h)
V_G     = 40     // L apparent
EC_G    = 2.0    // ng/mL
EM_G    = 2.0    // max fold increase in granulocyte amplification

// ---------------- T-cell switch ----------------
RT      = 0.12   // /d max expansion rate of autoreactive Teff
DT      = 0.06   // /d Teff loss
KREG    = 0.30   // Treg level that halves Teff expansion
KRT     = 0.20   // Teff level at which Treg set point is halfway down
KR      = 0.02   // /d Treg turnover
AR_CSA  = 0.30   // CsA reduction of Treg production at full inhibition

// ---------------- HSPC ----------------
RH      = 0.010  // /d max HSPC regeneration rate [CAL to time-to-response]
HCAP    = 0.45   // HSPC carrying capacity after aplasia (residual clonal capacity) [CAL]
IM_IFN  = 0.30   // max IFN-gamma inhibition of HSPC self-renewal
SP      = 0.90   // relative immune sensitivity of PNH (GPI-) HSPC (Sugimori 2006: nearly equal)
RD      = 0.15   // /d donor graft expansion
KC      = 5.0    // /d kill per unit conditioning intensity (Cy/Flu/ATG: ~10 logs-e)
KCOND   = 0.5    // /d decay of conditioning intensity

// ---------------- lineages ----------------
IP_E    = 0.0    // max immune suppression of erythroid progenitors
IP_G    = 0.15   // ... granulocytic
IP_M    = 0.25   // ... megakaryocytic (IFN-gamma blocks TPO signalling)
K_IP    = 0.5    // Teff level for half-maximal progenitor suppression
KE1     = 0.20   // /d erythroid progenitor transit (5 d)
KE2     = 1.0    // /d reticulocyte maturation (1 d)
KRBC    = 0.00833 // /d inverse native RBC lifespan (120 d; 3-stage ageing chain)
KTR     = 0.0167 // /d transfused RBC removal (mixed-age donor cells, ~60 d)
AE_MAX  = 6.0    // max erythroid amplification (EPO)
AE_D50  = 0.35   // anaemia (fractional Hb deficit) for half-maximal amplification
KG1     = 0.25   // /d myeloid progenitor transit
KG2     = 0.33   // /d post-mitotic pool transit
KANC    = 2.4    // /d blood neutrophil turnover (t1/2 ~7 h)
GAM_G   = 0.35   // G-CSF-type feedback exponent (Friberg-type)
AG_MAX  = 4.0    // cap on granulocytic amplification
KM1     = 0.20   // /d megakaryocyte maturation
KPLT    = 0.11   // /d platelet removal (~9 d)
KTP     = 0.30   // /d transfused platelet removal
AT_MAX  = 1.5    // max TPO amplification
AT_D50  = 0.40   // platelet deficit for half-maximal TPO effect

// ---------------- reference blood values ----------------
HGB0    = 14.5   // g/dL
ANC0    = 3.5    // 10^9/L
PLT0    = 250    // 10^9/L
ARC0    = 70     // 10^9/L

// ---------------- supportive care ----------------
TX_ON   = 1      // transfusion support on/off
HB_TRIG = 8.0    // g/dL red-cell trigger
PL_TRIG = 10     // 10^9/L prophylactic platelet trigger
TXR_MAX = 0.35   // max red-cell units/day
TXP_MAX = 0.60   // max platelet doses/day
HB_UNIT = 1.0    // g/dL rise per red-cell unit
PL_UNIT = 30     // 10^9/L rise per adult platelet dose

// ---------------- mortality and clonal evolution ----------------
H_INF   = 0.0012 // /d infection hazard at ANC -> 0 [CAL]
ANC50   = 0.25   // 10^9/L
N_INF   = 2.5
H_BLD   = 0.0004 // /d bleeding hazard at platelets -> 0 [CAL]
PLT50   = 12
H_TX    = 0.0016 // /d transplant toxicity hazard per unit TXTOX [CAL]
K_TXTOX = 0.012  // /d decay of transplant toxicity (GVHD, infection)
H_BG    = 0.00003 // /d background mortality
H_CE0   = 0.000011 // /d clonal evolution hazard, median telomere [CAL]
A_CE    = 2.0    // gain of regenerative stress on clonal evolution
B_TEL   = 1.4    // per kb shorter telomere (log hazard)
K_TEL   = 0.04   // kb/y normal telomere attrition
A_TEL   = 0.15   // extra kb/y attrition at maximal regenerative stress

// ---------------- switches ----------------
PNH_ESC = 1      // 0 = PNH HSPC as sensitive as normal (for steady-state tests)
IC_SET  = 0      // 1 = initial state supplied by aa_equilibrate() (skip default ICs)

$CMT HATG RATG RATGP CSAG CSA CSAP EPG EP DANG DAN GCSFS GCSF
     TEFF TREG HSPC PNHH DONOR COND
     PE RET RBC1 RBC2 RBC3 TRBC PG PM ANCB MK PLT TPLT
     SURV CRBCU CPLTU CEV TEL TXTOX

$MAIN
// --- immune set-up: Teff carrying capacity chosen so T = 1 at diagnosis
double TM    = 1.0 / (1.0 - DT/RT);
// --- HSPC kill constant solved from the diagnosis pool (q < 1)
double Iifn_dx = IM_IFN * 1.0 / (1.0 + 0.5);
double S_dx    = 1.0 - Iifn_dx;
double KK      = RH * S_dx * (1.0 - H_DX / HCAP);

if (IC_SET < 0.5) {
  TEFF_0 = 1.0;
  TREG_0 = R_DX;
  HSPC_0 = H_DX * (1.0 - PNH0);
  PNHH_0 = H_DX * PNH0;
  SURV_0 = 1.0;
  TEL_0  = TEL0;
  PE_0  = 0.3; RET_0 = 0.3; RBC1_0 = 0.3; RBC2_0 = 0.3; RBC3_0 = 0.3; TRBC_0 = 0.25;
  PG_0  = 0.1; PM_0  = 0.1; ANCB_0 = 0.1;
  MK_0  = 0.08; PLT_0 = 0.08; TPLT_0 = 0.05;
}

$ODE
// ================= PK =================
double C_HA  = HATG / V_HA;                         // mg/L
double C_RA  = RATG / V_RA;                         // mg/L
double C_CSA = CSA / V_CSA * 1000.0;                // ng/mL
double C_EP  = EP / V_EP;                           // ug/mL (mg/L)
double EPF   = (EAS > 0.5) ? 0.5 : 1.0;             // East Asian CL/F halved
double C_DAN = DAN / V_DAN * 1000.0;                // ng/mL
double C_G   = GCSF / V_G;                          // ng/mL (dose in ug)

dxdt_HATG  = -CL_HA / V_HA * HATG;
dxdt_RATG  = -CL_RA / V_RA * RATG - Q_RA / V_RA * RATG + Q_RA / VP_RA * RATGP;
dxdt_RATGP =  Q_RA / V_RA * RATG - Q_RA / VP_RA * RATGP;
dxdt_CSAG  = -KA_CSA * CSAG;
dxdt_CSA   =  BIO_CSA * KA_CSA * CSAG - (CL_CSA + Q_CSA) / V_CSA * CSA + Q_CSA / VP_CSA * CSAP;
dxdt_CSAP  =  Q_CSA / V_CSA * CSA - Q_CSA / VP_CSA * CSAP;
dxdt_EPG   = -KA_EP * EPG;
dxdt_EP    =  KA_EP * EPG - CL_EP * EPF / V_EP * EP;
dxdt_DANG  = -KA_DAN * DANG;
dxdt_DAN   =  KA_DAN * DANG - CL_DAN / V_DAN * DAN;
dxdt_GCSFS = -KA_G * GCSFS;
dxdt_GCSF  =  KA_G * GCSFS - CL_G / V_G * GCSF;

// ================= PD effects =================
double kA_h  = KMAX_A * C_HA / (EC_HA + C_HA);
double kA_r  = KMAX_A * C_RA / (EC_RA + C_RA);
double kATG_T = kA_h + kA_r;
double kATG_R = FR_HA * kA_h + FR_RA * kA_r;
double Icsa  = IM_CSA * C_CSA / (IC_CSA + C_CSA);
double E_EP  = C_EP / (EC_EP + C_EP);
double E_DAN = C_DAN / (EC_DAN + C_DAN);
double E_G   = EM_G * C_G / (EC_G + C_G);

double T  = TEFF > 0 ? TEFF : 0.0;
double R  = TREG > 0 ? TREG : 0.0;
double Hh = HSPC > 1e-12 ? HSPC : 0.0;    // proliferating pools: round-off (empty pool) must not grow
double Hq = PNHH > 1e-12 ? PNHH : 0.0;
double Hd = DONOR > 1e-12 ? DONOR : 0.0;

// ================= T-cell switch =================
double fTreg = (1.0 + R_DX / KREG) / (1.0 + R / KREG);
double K4 = pow(KRT, 4.0);
double Rset  = R_DX + (1.0 - R_DX) * (K4 / (K4 + pow(T, 4.0)) - K4 / (K4 + 1.0));
double chim = (Hd + Hh + Hq > 1e-9) ? Hd / (Hd + Hh + Hq) : 0.0;
dxdt_TEFF = RT * fTreg * (1.0 - Icsa) * (1.0 - chim) * T * (1.0 - T / TM) - DT * T - kATG_T * T - KC * COND * T;
dxdt_TREG = KR * (Rset * (1.0 - AR_CSA * Icsa) - R) - kATG_R * R - KC * COND * R;

// ================= HSPC =================
double Htot = Hh + Hq + Hd;
double Iifn = IM_IFN * T / (T + 0.5);
double S    = (1.0 - Iifn + EM_EPH * E_EP + EM_DANH * E_DAN) * (1.0 - EM_RAH * C_RA / (EC_RAH + C_RA));
double grow = RH * S * (1.0 - Htot / HCAP);
double spnh = (PNH_ESC > 0.5) ? SP : 1.0;
dxdt_HSPC  = grow * Hh - KK * T * Hh - KC * COND * Hh;
dxdt_PNHH  = grow * Hq - spnh * KK * T * Hq - KC * COND * Hq;
dxdt_DONOR = RD * S * (1.0 - Htot) * Hd - KK * T * Hd;
dxdt_COND  = -KCOND * COND;

// ================= lineages =================
double Hp   = Htot > 0 ? Htot : 0.0;
double Mout = Hp;
double RBCm = (RBC1 + RBC2 + RBC3) / 3.0;   // native red-cell mass (1 = normal)
double HBt  = HGB0 * (RBCm + TRBC);
double Dh   = 1.0 - HBt / HGB0; if (Dh < 0) Dh = 0;
double AMPE = 1.0 + (AE_MAX - 1.0) * Dh * Dh / (AE_D50 * AE_D50 + Dh * Dh);
double IE   = IP_E * T / (T + K_IP);
double IG   = IP_G * T / (T + K_IP);
double IM   = IP_M * T / (T + K_IP);
double Ab   = ANCB > 0.005 ? ANCB : 0.005;
double AMPG = pow(1.0 / Ab, GAM_G); if (AMPG > AG_MAX) AMPG = AG_MAX;
double PLtot = PLT + TPLT;
double Dp   = 1.0 - PLtot; if (Dp < 0) Dp = 0;
double AMPT = 1.0 + (AT_MAX - 1.0) * Dp * Dp / (AT_D50 * AT_D50 + Dp * Dp);

dxdt_PE  = KE1 * (Mout * (1.0 - IE) * AMPE * (1.0 + EM_DANE * E_DAN) - PE);
dxdt_RET = KE2 * (PE - RET);
dxdt_RBC1 = 3.0 * KRBC * (RET - RBC1);
dxdt_RBC2 = 3.0 * KRBC * (RBC1 - RBC2);
dxdt_RBC3 = 3.0 * KRBC * (RBC2 - RBC3);
dxdt_PG  = KG1 * (Mout * (1.0 - IG) * AMPG * (1.0 + E_G) - PG);
dxdt_PM  = KG2 * (PG - PM);
dxdt_ANCB = KANC * (PM - ANCB);
dxdt_MK  = KM1 * (Mout * ((1.0 - IM) * AMPT + EM_EPM * E_EP) - MK);
dxdt_PLT = KPLT * (MK - PLT);

// ================= supportive care =================
double txr = TX_ON * TXR_MAX / (1.0 + exp((HBt - HB_TRIG) / 0.12));
double PLc = PLT0 * PLtot;
double txp = TX_ON * TXP_MAX / (1.0 + exp((PLc - PL_TRIG) / 2.0));
dxdt_TRBC  = txr * HB_UNIT / HGB0 - KTR * TRBC;
dxdt_TPLT  = txp * PL_UNIT / PLT0 - KTP * TPLT;
dxdt_CRBCU = txr;
dxdt_CPLTU = txp;

// ================= outcomes =================
double ANCc = ANC0 * (ANCB > 0 ? ANCB : 0);
double hz = H_INF / (1.0 + pow(ANCc / ANC50, N_INF)) +
            H_BLD / (1.0 + pow(PLc / PLT50, 2.0)) + H_TX * TXTOX + H_BG;
dxdt_SURV = -hz * SURV;
double stress = S * (1.0 - Htot); if (stress < 0) stress = 0;
double hce = H_CE0 * exp(-B_TEL * TEL) * (1.0 + A_CE * stress);
dxdt_CEV = hce * (1.0 - CEV);
dxdt_TEL = (-(K_TEL + A_TEL * stress) + EM_DANT * E_DAN) / 365.25;
dxdt_TXTOX = -K_TXTOX * TXTOX;

$TABLE
double Hgb_nat = HGB0 * (RBC1 + RBC2 + RBC3) / 3.0;
double Hgb  = Hgb_nat + HGB0 * TRBC;
double ANC  = ANC0 * ANCB;
double PLT_nat = PLT0 * PLT;
double PLTc = PLT0 * (PLT + TPLT);
double ARC  = ARC0 * RET;
double CHA = HATG / V_HA;
double CRA = RATG / V_RA;
double CCSA = CSA / V_CSA * 1000.0;
double CEP = EP / V_EP;
double CDAN = DAN / V_DAN * 1000.0;
double CG = GCSF / V_G;
double HT = HSPC + PNHH + DONOR;
double PNHF = (HT > 1e-9) ? PNHH / HT : 0.0;
double CHIM = (HT > 1e-9) ? DONOR / HT : 0.0;
double nsaa = (ANC < 0.5 ? 1 : 0) + (PLT_nat < 20 ? 1 : 0) + (ARC < 60 ? 1 : 0);
double SAA  = (nsaa >= 2) ? 1 : 0;
double VSAA = (SAA > 0.5 && ANC < 0.2) ? 1 : 0;

double RESP = 1.0 - SAA;                                                 // NIH: counts no longer meet SAA criteria
double TXRBC = TX_ON * TXR_MAX / (1.0 + exp((Hgb - HB_TRIG) / 0.12));       // red-cell units/day now
double TXPLT = TX_ON * TXP_MAX / (1.0 + exp((PLTc - PL_TRIG) / 2.0));      // platelet doses/day now
double CR   = (Hgb >= 10 && TXRBC < 0.02 && ANC >= 1.0 && PLT_nat >= 100) ? 1 : 0;   // transfusion-free CR
double PRTI = (ANC >= 0.5 && PLT_nat >= 20 && TXRBC < 0.02 && TXPLT < 0.02) ? 1 : 0;  // also transfusion-free (RACE-type PR)
double TXD  = (Hgb_nat < HB_TRIG || PLT_nat < PL_TRIG) ? 1 : 0;
double CELL = 100.0 * (0.05 + 0.95 * (HT < 1 ? HT : 1)) * 0.5;      // % marrow cellularity (normal ~50%)
double IFNG = 2.0 + 28.0 * (TEFF > 0 ? TEFF : 0);     // pg/mL marrow-plasma IFN-gamma (display)
double EPO  = 15.0 * exp(0.30 * (HGB0 - Hgb));        // mU/mL (display)
double TPO  = 80.0 / (0.04 + (PLT + TPLT + MK) / 2.0) * 0.96; // pg/mL (display)

$CAPTURE TXRBC TXPLT Hgb_nat Hgb ANC PLT_nat PLTc ARC CHA CRA CCSA CEP CDAN CG HT PNHF CHIM SAA VSAA CR RESP PRTI TXD CELL IFNG EPO TPO
'

# Compile once per session (cached in a fixed tempdir sub-folder).
aa_model <- function() {
  if (!exists(".aa_mod_b", envir = .GlobalEnv)) {
    dir.create(file.path(tempdir(), "aa_build_b"), showWarnings = FALSE)
    m <- mrgsolve::mcode("aa_qsp_v2b", AA_MODEL_CODE,
                         project = file.path(tempdir(), "aa_build_b"), quiet = TRUE)
    assign(".aa_mod_b", m, envir = .GlobalEnv)
  }
  get(".aa_mod_b", envir = .GlobalEnv)
}
