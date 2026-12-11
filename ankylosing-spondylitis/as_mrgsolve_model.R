##  Ankylosing Spondylitis (AS / radiographic axial SpA) — QSP / PK-PD model
##  ============================================================================
##  Version  : v2.0 (2026-12-11 validation rebuild; v1 did not compile and,
##             once patched, had no steady state — see as_validation_report.md)
##  Engine   : mrgsolve (>= 1.5). This file is a pure mrgsolve model
##             specification. Load it with
##                 source("as_sim.R"); mod <- as_load_model()
##             or  mrgsolve::mread_file("as_mrgsolve_model.R", project = ".")
##
##  Disease  : HLA-B27 / gut-dysbiosis-driven type-3 immunity at the enthesis.
##             A patient-level drive D (HLA-B27 misfolding/UPR, ERAP1, microbial
##             translocation) raises IL-23 and macrophage TNF. IL-17A comes from
##             two sources: IL-23-dependent Th17 cells and IL-23-INDEPENDENT
##             innate producers (gamma-delta T, ILC3, MAIT) that dominate in the
##             axial enthesis — which is why IL-23 blockade fails in AS while
##             IL-17A blockade works. TNF and IL-17A act together on the
##             entheseal/osteitic lesion (multiplicative co-dependence), drive
##             IL-6 -> hepatic CRP, RANKL -> osteoclasts -> systemic bone loss,
##             and COX-2/PGE2 -> inflammatory back pain. Resolving osteitis
##             leaves fat-metaplasia "repair tissue" that ossifies under
##             Wnt/BMP and PGE2-EP4 signalling into syndesmophytes (mSASSS);
##             TNF-induced DKK1 brakes that Wnt signal ("TNF brake" hypothesis).
##
##  Time     : days.  Drug amounts mg, volumes L -> mg/L (= ug/mL); the oral
##             small molecules are reported in ng/mL.
##  Scale    : cytokine/lesion states are dimensionless "excess activity",
##             0 = healthy, 1 = typical untreated AS (D = 1). Untreated
##             patients start at an exact closed-form steady state (SSINIT = 1).
##             mSASSS (cumulative by definition) is the only drifting state.
##
##  33 ODE compartments
##    PK (15): adalimumab SC/central, etanercept SC/central, secukinumab
##             SC/central/peripheral, risankizumab SC/central, tofacitinib
##             gut/central, upadacitinib gut/central, naproxen gut/central
##    PD (18): IL23, TH17, INN (innate IL-17 producers), IL17, TNF, IL6, CRP,
##             ENT (entheseal osteitis), PGE2, SYM (symptom burden, BASDAI
##             scale), DKK1, LES (slow lesion memory), FM (fat metaplasia /
##             repair tissue), MSASSS, RANKL, OC, BMD (lumbar, fraction of
##             young-adult mean), PLB (placebo/context response)
##
##  Calibration (see as_validation.R; PMIDs in as_references.md):
##    fitted  : ATLAS (adalimumab, ASAS20/40 wk12), MEASURE 2 (secukinumab
##              150 mg SC, wk16), placebo arms, CRP t1/2 19 h, adalimumab /
##              etanercept / secukinumab / tofacitinib / upadacitinib /
##              naproxen exposure from labels and population PK.
##    held out: Davis 2003 (etanercept), Deodhar 2021 (tofacitinib),
##              SELECT-AXIS 1 (upadacitinib), Baeten 2018 (risankizumab, null),
##              BUILDER-1/ALIGN (IL-6R blockade, null), ATLAS/OASIS and SURPASS
##              2-year mSASSS, Haroon 2013 long-term TNFi effect.
##  ============================================================================

$PROB Ankylosing spondylitis QSP v2 (days)

$PARAM @annotated
// ---- patient ---------------------------------------------------------------
D      : 1.0   : disease drive (HLA-B27/UPR/dysbiosis); 1 = typical active AS (-)
CRPH   : 1.0   : CRP without AS inflammation (mg/L)
CRPA   : 11.0  : CRP rise per unit IL-6 signal (mg/L); patient-specific
BFLOOR : 1.0   : non-inflammatory symptom floor (BASDAI units)
BSPAN  : 6.5   : inflammatory symptom span at ENT = PGE2 = 1 (BASDAI units)
PROG   : 1.0   : individual structural-progression factor (baseline syndesmophytes)
MS0    : 10    : baseline mSASSS (0-72)
PMAX   : 0.17  : maximal placebo/context symptom relief (fraction)
SSINIT : 1     : 1 = start untreated states at the closed-form steady state
// ---- adalimumab (label; Css trough ~5 ug/mL at 40 mg q2w) -------------------
KA_ADA : 0.45  : absorption (1/d); tmax ~5 d
BIO_ADA  : 0.64  : SC bioavailability
CL_ADA : 0.30  : clearance (L/d)
V_ADA  : 6.0   : volume (L); t1/2 ~14 d
EC_ADA : 0.7   : conc. for 50 % TNF neutralisation (ug/mL)
// ---- etanercept (label; 50 mg qw Cmax 2.4, Cmin 1.2 ug/mL) -------------------
KA_ETA : 0.60  : absorption (1/d)
BIO_ETA  : 0.76  : SC bioavailability
CL_ETA : 3.0   : clearance (L/d)
V_ETA  : 13.0  : volume (L); t1/2 ~3 d
EC_ETA : 0.25  : (ug/mL)
// ---- secukinumab (Bruin 2017 population PK) ---------------------------------
KA_SEC : 0.18  : absorption (1/d)
BIO_SEC  : 0.73  : SC bioavailability
CL_SEC : 0.19  : clearance (L/d)
VC_SEC : 3.61  : central volume (L)
Q_SEC  : 0.39  : intercompartmental clearance (L/d)
VP_SEC : 2.87  : peripheral volume (L)
EC_SEC : 5.0   : conc. for 50 % IL-17A neutralisation (ug/mL)
// ---- risankizumab (label population PK) -------------------------------------
KA_RZB : 0.24  : absorption (1/d)
BIO_RZB  : 0.89  : SC bioavailability
CL_RZB : 0.31  : clearance (L/d)
V_RZB  : 11.2  : volume (L); t1/2 ~25 d
EC_RZB : 0.3   : conc. for 50 % IL-23 neutralisation (ug/mL)
// ---- tofacitinib (label: V 87 L, t1/2 3.2 h, F 74 %) ------------------------
KA_TOF : 40    : absorption (1/d); tmax ~1 h
BIO_TOF  : 0.74  : oral bioavailability
CL_TOF : 450   : clearance (L/d)
V_TOF  : 87    : volume (L)
IC_TOF : 14    : JAK1-pathway IC50 (ng/mL plasma, IL-6 pSTAT3 class)
// ---- upadacitinib ER (Mohamed 2019: CL/F ~40 L/h) ---------------------------
KA_UPA : 8     : absorption (1/d), extended release
BIO_UPA  : 0.79  : oral bioavailability
CL_UPA : 750   : clearance (L/d)
V_UPA  : 166   : volume (L)
IC_UPA : 6     : JAK1-pathway IC50 (ng/mL plasma)
// ---- naproxen (label: V 0.16 L/kg, t1/2 14 h) -------------------------------
KA_NAP : 24    : absorption (1/d)
BIO_NAP  : 0.95  : oral bioavailability
CL_NAP : 13.0  : clearance (L/d)
V_NAP  : 11.0  : volume (L)
EC_NAP : 12    : conc. for 50 % COX-2/PGE2 inhibition (ug/mL total)
// ---- drug Emax --------------------------------------------------------------
IMAX_TNF : 0.92 : max TNF neutralisation
IMAX_17  : 0.92 : max IL-17A neutralisation
IMAX_23  : 0.95 : max IL-23 neutralisation
IMAX_COX : 0.90 : max PGE2 suppression
IL6RB    : 0    : IL-6 receptor blockade fraction (tocilizumab/sarilumab knock-out)
// ---- JAK1 inhibition reaches several nodes ----------------------------------
FJ23  : 0.70  : share of IL-23R (JAK2/TYK2) signalling blocked at full JAK inh.
FJIN  : 0.50  : share of innate IL-17 producer drive (IL-7/IL-2 gamma-c) blocked
FJT   : 0.50  : share of TNF production (GM-CSF/IFN-g loop) blocked
FJE   : 0.75  : direct entheseal effect (OSM/IFN-g/IL-22 on stroma)
// ---- network weights --------------------------------------------------------
W23   : 0.15  : share of axial IL-17A that is IL-23-dependent (Th17)
W17T  : 0.40  : share of TNF production driven by IL-17A
W6T   : 0.75  : share of IL-6 production driven by TNF (rest IL-17A)
AT    : 0.45  : TNF exponent in the entheseal lesion drive
A17   : 0.40  : IL-17A exponent in the entheseal lesion drive
FNE   : 0.15  : PGE2 contribution to entheseal oedema (NSAID anti-inflammatory)
PGM   : 0.30  : PGE2 share from mechanical/non-inflammatory stress
WE    : 0.60  : symptom weight of lesion inflammation (rest PGE2/pain)
// ---- bone -------------------------------------------------------------------
WDK   : 0.50  : share of DKK1 driven by TNF signalling
GDK   : 0.30  : Wnt sensitivity to DKK1 (TNF-brake strength; 0 = off)
WPG   : 0.30  : PGE2-EP4 share of osteoproliferative signalling (NSAID hypothesis)
MSR   : 1.00  : untreated mSASSS progression at D = PROG = 1 (units/yr)
TLES  : 1.5   : lesion-memory time constant (yr)
TFM   : 2.0   : fat-metaplasia turnover time constant (yr)
AR    : 0.50  : RANKL rise per unit TNF/IL-17 signal
KBF   : 0.0016: BMD recovery rate toward young-adult mean (1/d)
KBR   : 0.00028: BMD resorption per unit excess osteoclast activity (1/d)
// ---- turnover (1/d) ---------------------------------------------------------
K23   : 0.7   : IL-23
KTH   : 0.15  : Th17 cells
KIN   : 0.30  : innate IL-17 producers
K17   : 1.0   : IL-17A
KTNF  : 2.0   : TNF
KIL6  : 3.0   : IL-6
KCRP  : 0.875 : CRP elimination, t1/2 19 h (Vigushin 1993)
KENT  : 0.12  : entheseal osteitis resolution (MRI t1/2 ~6 d)
KPG   : 2.0   : PGE2
KSYM  : 0.25  : symptom equilibration
KDK   : 0.10  : DKK1
KRK   : 0.20  : RANKL
KOC   : 0.05  : osteoclast pool
KPL   : 0.12  : placebo-response onset (1/d)

$CMT @annotated
ADA_SC : adalimumab SC depot (mg)
ADA_C  : adalimumab central (mg)
ETA_SC : etanercept SC depot (mg)
ETA_C  : etanercept central (mg)
SEC_SC : secukinumab SC depot (mg)
SEC_C  : secukinumab central (mg)
SEC_P  : secukinumab peripheral (mg)
RZB_SC : risankizumab SC depot (mg)
RZB_C  : risankizumab central (mg)
TOF_G  : tofacitinib gut (mg)
TOF_C  : tofacitinib central (mg)
UPA_G  : upadacitinib gut (mg)
UPA_C  : upadacitinib central (mg)
NAP_G  : naproxen gut (mg)
NAP_C  : naproxen central (mg)
IL23   : IL-23 excess activity (-)
TH17   : IL-23-dependent Th17 IL-17A output (-)
INN    : IL-23-independent innate IL-17A output (-)
IL17   : IL-17A excess (-)
TNF    : TNF excess (-)
IL6    : IL-6 excess (-)
CRP    : C-reactive protein (mg/L)
ENT    : entheseal osteitis / MRI inflammation (-)
PGE2   : COX-2/PGE2 (-)
SYM    : symptom burden, BASDAI scale before placebo (0-10)
DKK1   : DKK1 relative to untreated typical (-)
LES    : slow lesion memory (-)
FM     : fat metaplasia / repair tissue (-)
MSASSS : mSASSS (0-72)
RANKL  : RANKL relative to healthy (-)
OC     : osteoclast activity relative to healthy (-)
BMD    : lumbar BMD, fraction of young-adult mean (-)
PLB    : placebo/context response (fraction)

$MAIN
// closed-form untreated steady state for this patient
double ENT_ss = pow(D, AT + A17);
double PG_ss  = PGM + (1.0 - PGM) * ENT_ss;
double RK_ss  = 1.0 + AR * D;
if (SSINIT == 1) {
  IL23_0 = D; TH17_0 = D; INN_0 = D; IL17_0 = D; TNF_0 = D; IL6_0 = D;
  CRP_0  = CRPH + CRPA * D;
  ENT_0  = ENT_ss; PGE2_0 = PG_ss;
  SYM_0  = BFLOOR + BSPAN * (WE * ENT_ss + (1.0 - WE) * PG_ss);
  DKK1_0 = (1.0 - WDK) + WDK * D;
  LES_0  = ENT_ss; FM_0 = ENT_ss;
  MSASSS_0 = MS0;
  RANKL_0 = RK_ss; OC_0 = RK_ss;
  BMD_0  = KBF / (KBF + KBR * (RK_ss - 1.0));
  PLB_0  = 0;
}
F_ADA_SC = BIO_ADA;
F_ETA_SC = BIO_ETA;
F_SEC_SC = BIO_SEC;
F_RZB_SC = BIO_RZB;
F_TOF_G  = BIO_TOF;
F_UPA_G  = BIO_UPA;
F_NAP_G  = BIO_NAP;

$ODE
// ---- concentrations ---------------------------------------------------------
double cADA = ADA_C / V_ADA;            // ug/mL
double cETA = ETA_C / V_ETA;
double cSEC = SEC_C / VC_SEC;
double cRZB = RZB_C / V_RZB;
double cTOF = TOF_C / V_TOF * 1000.0;   // ng/mL
double cUPA = UPA_C / V_UPA * 1000.0;
double cNAP = NAP_C / V_NAP;            // ug/mL

// ---- drug effects -------------------------------------------------------------
double oT   = cADA / EC_ADA + cETA / EC_ETA;
double ITNF = IMAX_TNF * oT / (1.0 + oT);
double I17  = IMAX_17 * cSEC / (EC_SEC + cSEC);
double I23  = IMAX_23 * cRZB / (EC_RZB + cRZB);
double oJ   = cTOF / IC_TOF + cUPA / IC_UPA;
double J    = oJ / (1.0 + oJ);
double ICOX = IMAX_COX * cNAP / (EC_NAP + cNAP);

// ---- signals ------------------------------------------------------------------
double S23  = IL23 * (1.0 - I23) * (1.0 - FJ23 * J);
double S17  = IL17 * (1.0 - I17);
double STNF = TNF * (1.0 - ITNF);
double S6   = IL6 * (1.0 - J) * (1.0 - IL6RB);
double lesion = pow(STNF, AT) * pow(S17, A17) * (1.0 - FJE * J) * (1.0 - FNE * ICOX);
double Wnt  = pow(DKK1, -GDK) * ((1.0 - WPG) + WPG * PGE2);
double rel  = LES - ENT; if (rel < 0) rel = 0;

// ---- PK -----------------------------------------------------------------------
dxdt_ADA_SC = -KA_ADA * ADA_SC;
dxdt_ADA_C  =  KA_ADA * ADA_SC - CL_ADA / V_ADA * ADA_C;
dxdt_ETA_SC = -KA_ETA * ETA_SC;
dxdt_ETA_C  =  KA_ETA * ETA_SC - CL_ETA / V_ETA * ETA_C;
dxdt_SEC_SC = -KA_SEC * SEC_SC;
dxdt_SEC_C  =  KA_SEC * SEC_SC - (CL_SEC + Q_SEC) / VC_SEC * SEC_C + Q_SEC / VP_SEC * SEC_P;
dxdt_SEC_P  =  Q_SEC / VC_SEC * SEC_C - Q_SEC / VP_SEC * SEC_P;
dxdt_RZB_SC = -KA_RZB * RZB_SC;
dxdt_RZB_C  =  KA_RZB * RZB_SC - CL_RZB / V_RZB * RZB_C;
dxdt_TOF_G  = -KA_TOF * TOF_G;
dxdt_TOF_C  =  KA_TOF * TOF_G - CL_TOF / V_TOF * TOF_C;
dxdt_UPA_G  = -KA_UPA * UPA_G;
dxdt_UPA_C  =  KA_UPA * UPA_G - CL_UPA / V_UPA * UPA_C;
dxdt_NAP_G  = -KA_NAP * NAP_G;
dxdt_NAP_C  =  KA_NAP * NAP_G - CL_NAP / V_NAP * NAP_C;

// ---- type-3 immunity ------------------------------------------------------------
dxdt_IL23 = K23 * (D - IL23);
dxdt_TH17 = KTH * (S23 - TH17);
dxdt_INN  = KIN * (D * (1.0 - FJIN * J) - INN);
dxdt_IL17 = K17 * (W23 * TH17 + (1.0 - W23) * INN - IL17);
dxdt_TNF  = KTNF * (((1.0 - W17T) * D + W17T * S17) * (1.0 - FJT * J) - TNF);
dxdt_IL6  = KIL6 * (W6T * STNF + (1.0 - W6T) * S17 - IL6);
dxdt_CRP  = KCRP * (CRPH + CRPA * S6 - CRP);

// ---- lesion and symptoms ------------------------------------------------------------
dxdt_ENT  = KENT * (lesion - ENT);
dxdt_PGE2 = KPG * ((PGM + (1.0 - PGM) * ENT) * (1.0 - ICOX) - PGE2);
dxdt_SYM  = KSYM * (BFLOOR + BSPAN * (WE * ENT + (1.0 - WE) * PGE2) - SYM);
dxdt_PLB  = KPL * (PMAX - PLB);

// ---- new bone formation (TNF brake + repair-tissue hypothesis) ------------------------
dxdt_DKK1 = KDK * ((1.0 - WDK) + WDK * STNF - DKK1);
dxdt_LES  = (ENT - LES) / (TLES * 365.0);
dxdt_FM   = (rel + ENT - FM) / (TFM * 365.0);
dxdt_MSASSS = MSR / 365.0 * PROG * FM * Wnt;

// ---- systemic bone loss ---------------------------------------------------------------
dxdt_RANKL = KRK * (1.0 + AR * (0.5 * STNF + 0.5 * S17) - RANKL);
dxdt_OC    = KOC * (RANKL - OC);
dxdt_BMD   = KBF * (1.0 - BMD) - KBR * (OC - 1.0) * BMD;

$TABLE
double C_ADA = ADA_C / V_ADA;
double C_ETA = ETA_C / V_ETA;
double C_SEC = SEC_C / VC_SEC;
double C_RZB = RZB_C / V_RZB;
double C_TOF = TOF_C / V_TOF * 1000.0;
double C_UPA = UPA_C / V_UPA * 1000.0;
double C_NAP = NAP_C / V_NAP;
double oTt = C_ADA / EC_ADA + C_ETA / EC_ETA;
double INH_TNF = IMAX_TNF * oTt / (1.0 + oTt);
double INH_17  = IMAX_17 * C_SEC / (EC_SEC + C_SEC);
double INH_23  = IMAX_23 * C_RZB / (EC_RZB + C_RZB);
double oJt = C_TOF / IC_TOF + C_UPA / IC_UPA;
double INH_JAK = oJt / (1.0 + oJt);
double INH_COX = IMAX_COX * C_NAP / (EC_NAP + C_NAP);
double BASDAI = SYM * (1.0 - PLB);
if (BASDAI > 10) BASDAI = 10;
// ASDAS-CRP (Lukas 2009) with all four patient items represented by the
// symptom state: back pain, stiffness duration, PtGA ~ BASDAI; peripheral
// pain/swelling ~ 0.5 x BASDAI
double ASDAS = 0.121 * BASDAI + 0.058 * BASDAI + 0.110 * BASDAI +
               0.073 * 0.5 * BASDAI + 0.579 * log(CRP + 1.0);
double WNT = pow(DKK1, -GDK) * ((1.0 - WPG) + WPG * PGE2);
double BMD_pct = 100.0 * BMD;

$CAPTURE @annotated
C_ADA   : adalimumab (ug/mL)
C_ETA   : etanercept (ug/mL)
C_SEC   : secukinumab (ug/mL)
C_RZB   : risankizumab (ug/mL)
C_TOF   : tofacitinib (ng/mL)
C_UPA   : upadacitinib (ng/mL)
C_NAP   : naproxen (ug/mL)
INH_TNF : TNF neutralisation (fraction)
INH_17  : IL-17A neutralisation (fraction)
INH_23  : IL-23 neutralisation (fraction)
INH_JAK : JAK1-pathway inhibition (fraction)
INH_COX : PGE2 suppression (fraction)
BASDAI  : BASDAI incl. placebo/context response (0-10)
ASDAS   : ASDAS-CRP
WNT     : Wnt/BMP osteoproliferative signal (-)
BMD_pct : lumbar BMD (% young-adult mean)
