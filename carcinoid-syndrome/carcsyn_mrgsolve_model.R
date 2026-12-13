# =============================================================================
#  Carcinoid Syndrome (functional midgut NET) — QSP model v2.0 (mrgsolve)
#  카르시노이드 증후군 (기능성 중장 신경내분비종양) — QSP 모델 v2.0
#
#  v1 (2026-06-30) compiled, but its scenario runner crashed, the untreated
#  patient was not at rest (tumour x6.6 and platelet 5-HT x2,600 in one year),
#  every oral drug was dosed 1000x too low, and somatostatin analogues blocked
#  release from a store with no other outlet, so u5-HIAA did not move.
#  v2.0 is a rebuild, validated 2026-12-13 — see carcsyn_validation_report.md.
#
#  Time unit: DAY.  Doses: mg (IFN-alpha in MU, 177Lu in GBq).
#  Concentrations: ng/mL.  5-HT fluxes: mg 5-HT per day.
#
#  Parameter tags:
#    [LIT]  taken from a cited source (carcsyn_references.md)
#    [FIT]  estimated in carcsyn_fit.R against one published number
#    [ASM]  assumption, not identifiable from the data available
#    [COV]  patient covariate
#
#  States (33):
#   PK  1 OCT_SC  2 OCT_DEP 3 OCT_TR 4 OCT_C   octreotide (s.c. / LAR depot + transit / central)
#       5 LAN_DEP 6 LAN_C                      lanreotide autogel
#       7 PAS_DEP 8 PAS_TR  9 PAS_C            pasireotide LAR
#      10 TEL_GUT 11 TEL_C                     telotristat ethyl -> LP-778902
#      12 EVE_GUT 13 EVE_C                     everolimus
#      14 CAB_GUT 15 CAB_C                     cabozantinib
#      16 IFN_SC 17 IFN_C 18 IFN_E             interferon-alpha-2b (+ effect compartment)
#      19 PRRT_A                               177Lu-DOTATATE activity retained in tumour (GBq)
#      20 HAE_T                                hepatic artery embolisation pulse
#      21 TRIG                                 crisis trigger (anaesthesia, procedure, PRRT)
#  PD 22 TUM  viable tumour (g)   23 DEAD necrotic/non-viable tumour still imaged (g)
#      24 ST   tumour 5-HT store (mg)
#      25 WB   whole-blood (platelet) 5-HT (ng/mL)
#      26 HIAA 24-h urinary 5-HIAA (mg/24 h)
#      27 TK   tachykinin/kallikrein secretion (x normal)
#      28 FLUSH flushing episodes/day    29 BM  bowel movements/day
#      30 CGA  plasma chromogranin A (ng/mL)
#      31 VIC  valve interstitial-cell 5-HT2B activation (0-1)
#      32 FIB  right-heart valve fibrosis index (0-1, irreversible)
#      33 NTBNP NT-proBNP (pg/mL)
#  Free plasma 5-HT (t1/2 < 1 min) is quasi-steady: FP = (gut + tumour release) / KFP.
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

carcsyn_code <- '
$PROB Carcinoid syndrome QSP v2.0 (time = day)

$PARAM @annotated
// ---------------- patient covariates [COV]
TUM0    : 300    : Viable hepatic tumour burden at start (g) [COV]
HIAA0   : 100    : Untreated 24-h urinary 5-HIAA at start (mg/24 h) [COV]
KG      : 0.0025 : Net tumour growth rate, untreated (1/d) [COV; FIT per trial population]
SSTRX   : 1      : SSTR2 expression factor (Krenning 4 = 1, 3 = 0.7, 2 = 0.4) [COV/ASM]
BMSENS  : 1      : Gut sensitivity to 5-HT (scales EMAX_BM) [COV]
TMAX    : 3000   : Liver-limited tumour carrying capacity (g) [ASM]
// ---------------- octreotide
KA_SC   : 36     : Octreotide s.c. absorption (1/d; Tmax ~0.5 h) [LIT label]
CL_OCT  : 240    : Octreotide clearance (L/d; 10 L/h) [LIT label]
V_OCT   : 20     : Octreotide volume (L; t1/2 ~1.4 h) [LIT label]
F_LAR   : 0.60   : Octreotide LAR bioavailability vs s.c. [LIT label]
KR_OCT  : 0.10   : LAR microsphere release, 2-step chain (1/d; plateau wk 2-6, SS after 3 inj) [LIT label]
// ---------------- lanreotide autogel
KA_LAN  : 0.0275 : Lanreotide autogel absorption (1/d; apparent t1/2 ~25 d) [LIT popPK]
F_LAN   : 1.0    : Lanreotide apparent bioavailability (CL and V are apparent, /F) [LIT popPK]
CL_LAN  : 513    : Lanreotide CL/F (L/d; 74 kg) [LIT popPK]
V_LAN   : 18.3   : Lanreotide V/F (L) [LIT popPK]
// ---------------- pasireotide LAR
KR_PAS  : 0.08   : Pasireotide LAR release chain (1/d) [ASM, label t1/2 ~16 d]
F_PAS   : 1.0    : Pasireotide LAR bioavailability [ASM]
CL_PAS  : 105    : Pasireotide LAR apparent CL/F (L/d) [FIT: day-84 trough 19.7 ng/mL at 60 mg, Wolin 2013]
V_PAS   : 100    : Pasireotide volume (L) [LIT label]
// ---------------- SSTR pharmacology (in-vivo potency in nM; MW for ng/mL -> nM)
KI2_OCT : 0.4    : Octreotide sst2 Ki (nM) [LIT Bruns 2002]
KI5_OCT : 7.0    : Octreotide sst5 Ki (nM) [LIT Bruns 2002]
KI2_LAN : 0.5    : Lanreotide sst2 Ki (nM) [LIT]
KI5_LAN : 14     : Lanreotide sst5 Ki (nM) [LIT]
KI2_PAS : 1.0    : Pasireotide sst2 Ki (nM) [LIT Bruns 2002]
KI5_PAS : 0.16   : Pasireotide sst5 Ki (nM) [LIT Bruns 2002]
POT     : 1.0    : In-vivo plasma potency scale on all Ki [ASM]
E2_SEC  : 0.80   : Max inhibition of exocytosis via sst2 [FIT Rubin 1999 symptom success]
E2_SYN  : 0.45   : Max inhibition of 5-HT synthesis via sst2 (cAMP/TPH1) [ASM]
E5_SEC  : 0.20   : Max inhibition of exocytosis via sst5 [ASM]
EG2     : 0.65   : Max antiproliferative effect via sst2 [FIT PROMID]
EG5     : 0.15   : Max antiproliferative effect via sst5 [ASM]
// ---------------- telotristat (LP-778902)
KA_TEL  : 24     : Telotristat ethyl absorption/conversion (1/d; Tmax 1-3 h) [LIT]
CL_TEL  : 3880   : LP-778902 apparent clearance per mg parent, fed (L/d) [LIT label]
V_TEL   : 1165   : LP-778902 apparent volume (L; t1/2 ~5 h) [LIT label]
IC50_TEL: 200    : LP-778902 IC50 for tumour 5-HT synthesis (ng/mL) [FIT TELESTAR]
// ---------------- everolimus
KA_EVE  : 24     : Everolimus absorption (1/d) [LIT label]
CL_EVE  : 408    : Everolimus CL/F (L/d; 17 L/h) [LIT label]
V_EVE   : 736    : Everolimus V/F (L; t1/2 ~30 h) [LIT label]
EC50_EVE: 10     : Everolimus EC50 on tumour growth (ng/mL) [FIT RADIANT-4]
EMAX_EVE: 0.90   : Everolimus max antiproliferative effect [ASM]
// ---------------- cabozantinib
KA_CAB  : 12     : Cabozantinib absorption (1/d) [LIT label]
CL_CAB  : 52.8   : Cabozantinib CL/F (L/d; 2.2 L/h) [LIT label]
V_CAB   : 319    : Cabozantinib V/F (L; t1/2 ~99 h) [LIT label]
EC50_CAB: 500    : Cabozantinib EC50 on tumour growth (ng/mL) [FIT CABINET]
EMAX_CAB: 0.90   : Cabozantinib max antiproliferative effect [ASM]
// ---------------- interferon-alpha-2b
KA_IFN  : 6      : IFN s.c. absorption (1/d) [LIT]
CL_IFN  : 192    : IFN clearance (L/d) [LIT]
V_IFN   : 15     : IFN volume (L) [LIT]
KE0_IFN : 0.5    : IFN effect-compartment rate (1/d; 2-5-OAS persistence) [ASM]
EC50_IFN: 5      : IFN EC50 (IU/mL) [ASM]
EG_IFN  : 0.30   : IFN max antiproliferative effect [ASM]
ES_IFN  : 0.30   : IFN max inhibition of hormone synthesis [ASM]
// ---------------- 177Lu-DOTATATE
KEFF_LU : 0.173  : Tumour effective decay of 177Lu (1/d; t1/2 4 d) [LIT dosimetry]
GY_GBQ  : 3.0    : Tumour absorbed dose per injected GBq at Krenning 4 (Gy/GBq) [LIT dosimetry]
ALPHA_LU: 0.015  : Radiation kill coefficient (1/Gy) [FIT NETTER-1]
KDEAD   : 0.0116 : Clearance of non-viable tumour from imaging (1/d) [FIT NETTER-1 ORR]
// ---------------- embolisation / crisis triggers
KHAE    : 2.77   : HAE kill intensity (pulse x KHAE / 4 per day -> 50 % viable kill) [ASM]
KTRIG   : 20     : Release multiplier per unit trigger (store dump) [ASM]
// ---------------- serotonin system
HIAA_N  : 4.0    : Normal 24-h urinary 5-HIAA (mg/24 h; ref <10) [LIT]
FX_HIAA  : 0.90   : Fraction of 5-HT turnover excreted as urinary 5-HIAA [LIT]
MWR     : 1.085  : 5-HIAA/5-HT molecular weight ratio (191.2/176.2)
KREL    : 0.25   : Basal exocytotic release from tumour store (1/d) [ASM]
KDEG    : 0.05   : Intracellular MAO-A degradation of stored 5-HT (1/d) [ASM]
KFP     : 1440   : Free plasma 5-HT clearance, lung/liver MAO-A (1/d; t1/2 ~0.7 min) [LIT]
VPL     : 3.0    : Plasma volume (L)
KPLT    : 0.10   : Platelet 5-HT turnover (1/d; platelet life ~10 d) [LIT]
WB_N    : 150    : Normal whole-blood 5-HT (ng/mL) [LIT]
WB_MAX  : 3000   : Platelet 5-HT storage capacity (ng/mL whole blood) [ASM]
KHIAA   : 2.0    : Urinary 5-HIAA collection smoothing (1/d)
// ---------------- symptoms
BM_N    : 1.5    : Bowel movements/day without carcinoid syndrome [LIT]
EMAX_BM : 7.0    : Max added BM/day from circulating 5-HT [FIT TELESTAR]
EC50_BM : 15     : Free-5-HT fold-over-normal for half-max diarrhoea [FIT TELESTAR]
KBM     : 0.5    : Stool-frequency turnover (1/d) [ASM]
PTK     : 0.02   : Tachykinin/kallikrein secretion per g tumour (x normal) [ASM]
KTK     : 5      : Tachykinin turnover (1/d) [ASM]
EMAX_FL : 8      : Max flushing episodes/day [LIT range]
EC50_FL : 6      : Tachykinin excess for half-max flushing (x normal) [ASM]
KFL     : 0.5    : Flushing-frequency turnover (1/d) [ASM]
CGA_N   : 50     : Normal plasma chromogranin A (ng/mL) [LIT]
PCGA    : 1.0    : CgA per g viable tumour (x normal) [ASM]
E_CGA   : 0.30   : Fraction of CgA secretion suppressible by sst2 [ASM]
KCGA    : 5      : CgA turnover (1/d)
// ---------------- carcinoid heart disease
EC50_VIC: 40     : Free-5-HT fold-over-normal for half-max 5-HT2B activation, Hill 2 [ASM; anchored to Pellikka 1993 / Moller 2003 u5-HIAA]
KVIC    : 0.05   : VIC activation turnover (1/d) [ASM]
KFIB    : 0.00073: Fibrosis deposition per unit excess VIC activation (1/d) [ASM]
BNP_N   : 80     : NT-proBNP without CHD (pg/mL) [LIT]
KBNP    : 3.93   : log NT-proBNP per unit fibrosis (FIB 0.30 -> 260 pg/mL) [LIT cut-off]
KNTB    : 12     : NT-proBNP turnover (1/d) [LIT]

$CMT @annotated
OCT_SC  : Octreotide s.c. depot (mg)
OCT_DEP : Octreotide LAR depot (mg)
OCT_TR  : Octreotide LAR release transit (mg)
OCT_C   : Octreotide central (mg)
LAN_DEP : Lanreotide autogel depot (mg)
LAN_C   : Lanreotide central (mg)
PAS_DEP : Pasireotide LAR depot (mg)
PAS_TR  : Pasireotide LAR transit (mg)
PAS_C   : Pasireotide central (mg)
TEL_GUT : Telotristat ethyl gut (mg)
TEL_C   : LP-778902 central (mg-eq)
EVE_GUT : Everolimus gut (mg)
EVE_C   : Everolimus central (mg)
CAB_GUT : Cabozantinib gut (mg)
CAB_C   : Cabozantinib central (mg)
IFN_SC  : IFN-alpha s.c. depot (MU)
IFN_C   : IFN-alpha central (MU)
IFN_E   : IFN-alpha effect compartment (IU/mL)
PRRT_A  : 177Lu activity retained in tumour (GBq injected-equivalent)
HAE_T   : Embolisation pulse (-)
TRIG    : Crisis trigger (-)
TUM     : Viable tumour (g)
DEAD    : Non-viable tumour still imaged (g)
ST      : Tumour 5-HT store (mg)
WB      : Whole-blood 5-HT (ng/mL)
HIAA    : 24-h urinary 5-HIAA (mg/24 h)
TK      : Tachykinin/kallikrein secretion (x normal)
FLUSH   : Flushing episodes/day
BM      : Bowel movements/day
CGA     : Chromogranin A (ng/mL)
VIC     : Valve 5-HT2B activation (0-1)
FIB     : Valve fibrosis index (0-1)
NTBNP   : NT-proBNP (pg/mL)

$MAIN
// ---- closed-form untreated steady state for the starting tumour ----
double RGUT  = HIAA_N / (FX_HIAA * MWR);                // normal gut 5-HT turnover (mg/d)
double RTOT0 = HIAA0  / (FX_HIAA * MWR);                 // total 5-HT turnover, untreated
double PTOT0 = RTOT0 - RGUT; if (PTOT0 < 0) PTOT0 = 0;  // tumour synthesis (mg/d)
double PSYN  = 0; if (TUM0 > 0) PSYN = PTOT0 / TUM0;    // synthesis per g viable tumour
double ST_SS = PTOT0 / (KREL + KDEG);
double REL0  = KREL * ST_SS;
double FP_N  = RGUT / KFP;                              // normal free plasma 5-HT (mg)
double FP_SS = (RGUT + REL0) / KFP;
double X_SS  = FP_SS / FP_N;                            // fold-over-normal
double KUPT  = KPLT * WB_N / (1.0 * (1 - WB_N / WB_MAX));
double WB_SS = KUPT * X_SS / (KPLT + KUPT * X_SS / WB_MAX);
double TK_SS = 1 + PTK * TUM0;
double VIC_N = 1.0 / (EC50_VIC * EC50_VIC + 1.0);

TUM_0   = TUM0;
ST_0    = ST_SS;
WB_0    = WB_SS;
HIAA_0  = HIAA0;
TK_0    = TK_SS;
FLUSH_0 = EMAX_FL * (TK_SS - 1) / (EC50_FL + TK_SS - 1);
BM_0    = BM_N + BMSENS * EMAX_BM * (X_SS - 1) / (EC50_BM + X_SS - 1);
CGA_0   = CGA_N * (1 + PCGA * TUM0 / 10);
VIC_0   = X_SS * X_SS / (EC50_VIC * EC50_VIC + X_SS * X_SS);
FIB_0   = 0;
NTBNP_0 = BNP_N;

$ODE
// ---- concentrations ----
double C_OCT = OCT_C / V_OCT * 1000.0;                  // ng/mL
double C_LAN = LAN_C / V_LAN * 1000.0;
double C_PAS = PAS_C / V_PAS * 1000.0;
double C_TEL = TEL_C / V_TEL * 1000.0;
double C_EVE = EVE_C / V_EVE * 1000.0;
double C_CAB = CAB_C / V_CAB * 1000.0;
double C_IFN = IFN_C * 1000.0 / V_IFN;                  // IU/mL (MU*1e6 / (L*1000))
// nM (MW octreotide 1019, lanreotide 1096, pasireotide 1047)
double N_OCT = C_OCT / 1.019;
double N_LAN = C_LAN / 1.096;
double N_PAS = C_PAS / 1.047;

// ---- competitive SSTR occupancy ----
double S2 = N_OCT/(KI2_OCT*POT) + N_LAN/(KI2_LAN*POT) + N_PAS/(KI2_PAS*POT);
double S5 = N_OCT/(KI5_OCT*POT) + N_LAN/(KI5_LAN*POT) + N_PAS/(KI5_PAS*POT);
double OCC2 = S2 / (1 + S2);
double OCC5 = S5 / (1 + S5);
double I_SEC = 1 - (1 - E2_SEC * SSTRX * OCC2) * (1 - E5_SEC * OCC5);
double I_SYN = E2_SYN * SSTRX * OCC2;
double E_SSA = 1 - (1 - EG2 * SSTRX * OCC2) * (1 - EG5 * OCC5);

// ---- other drugs ----
double INH_TEL = C_TEL / (IC50_TEL + C_TEL);
double E_EVE = EMAX_EVE * C_EVE / (EC50_EVE + C_EVE);
double E_CAB = EMAX_CAB * C_CAB / (EC50_CAB + C_CAB);
double E_IFNg = EG_IFN * IFN_E / (EC50_IFN + IFN_E);
double E_IFNs = ES_IFN * IFN_E / (EC50_IFN + IFN_E);

// ---- tumour ----
double DOSERATE = GY_GBQ * SSTRX * KEFF_LU * PRRT_A;     // Gy/d
double GROW = KG * (1 - E_SSA) * (1 - E_EVE) * (1 - E_CAB) * (1 - E_IFNg) * TUM * (1 - TUM / TMAX);
double KILL = (ALPHA_LU * DOSERATE + KHAE * HAE_T) * TUM;

// ---- serotonin ----
double PROD = PSYN * TUM * (1 - I_SYN) * (1 - INH_TEL) * (1 - E_IFNs);
double SURGE = 1 + KTRIG * (TRIG + HAE_T);
double REL  = KREL * (1 - I_SEC) * SURGE * ST;
double DEG  = KDEG * ST;
double FP   = (RGUT + REL) / KFP;                       // quasi-steady free plasma 5-HT (mg)
double X5HT = FP / FP_N;                                 // free 5-HT, fold over normal

// ---- PK ODEs ----
dxdt_OCT_SC  = -KA_SC * OCT_SC;
dxdt_OCT_DEP = -KR_OCT * OCT_DEP;
dxdt_OCT_TR  =  KR_OCT * F_LAR * OCT_DEP - KR_OCT * OCT_TR;
dxdt_OCT_C   =  KA_SC * OCT_SC + KR_OCT * OCT_TR - CL_OCT / V_OCT * OCT_C;
dxdt_LAN_DEP = -KA_LAN * LAN_DEP;
dxdt_LAN_C   =  F_LAN * KA_LAN * LAN_DEP - CL_LAN / V_LAN * LAN_C;
dxdt_PAS_DEP = -KR_PAS * PAS_DEP;
dxdt_PAS_TR  =  F_PAS * KR_PAS * PAS_DEP - KR_PAS * PAS_TR;
dxdt_PAS_C   =  KR_PAS * PAS_TR - CL_PAS / V_PAS * PAS_C;
dxdt_TEL_GUT = -KA_TEL * TEL_GUT;
dxdt_TEL_C   =  KA_TEL * TEL_GUT - CL_TEL / V_TEL * TEL_C;
dxdt_EVE_GUT = -KA_EVE * EVE_GUT;
dxdt_EVE_C   =  KA_EVE * EVE_GUT - CL_EVE / V_EVE * EVE_C;
dxdt_CAB_GUT = -KA_CAB * CAB_GUT;
dxdt_CAB_C   =  KA_CAB * CAB_GUT - CL_CAB / V_CAB * CAB_C;
dxdt_IFN_SC  = -KA_IFN * IFN_SC;
dxdt_IFN_C   =  KA_IFN * IFN_SC - CL_IFN / V_IFN * IFN_C;
dxdt_IFN_E   =  KE0_IFN * (C_IFN - IFN_E);
dxdt_PRRT_A  = -KEFF_LU * PRRT_A;
dxdt_HAE_T   = -4.0 * HAE_T;
dxdt_TRIG    = -6.0 * TRIG;

// ---- disease ODEs ----
dxdt_TUM   = GROW - KILL;
dxdt_DEAD  = KILL - KDEAD * DEAD;
dxdt_ST    = PROD - REL - DEG;
dxdt_WB    = KUPT * X5HT * (1 - WB / WB_MAX) - KPLT * WB;
dxdt_HIAA  = KHIAA * (FX_HIAA * MWR * (RGUT + REL + DEG) - HIAA);
dxdt_TK    = KTK * (1 + PTK * TUM * (1 - I_SEC) * SURGE - TK);
double TKX = TK - 1; if (TKX < 0) TKX = 0;
dxdt_FLUSH = KFL * (EMAX_FL * TKX / (EC50_FL + TKX) - FLUSH);
double XB = X5HT - 1; if (XB < 0) XB = 0;
dxdt_BM    = KBM * (BM_N + BMSENS * EMAX_BM * XB / (EC50_BM + XB) - BM);
dxdt_CGA   = KCGA * (CGA_N * (1 + PCGA * TUM * (1 - E_CGA * SSTRX * OCC2) / 10) - CGA);
double VIC_T = X5HT * X5HT / (EC50_VIC * EC50_VIC + X5HT * X5HT);
dxdt_VIC   = KVIC * (VIC_T - VIC);
double VEX = VIC - VIC_N; if (VEX < 0) VEX = 0;
dxdt_FIB   = KFIB * VEX * (1 - FIB);
dxdt_NTBNP = KNTB * (BNP_N * exp(KBNP * FIB) - NTBNP);

$TABLE
double VRAD   = TUM + DEAD;
double FP_NG  = FP / VPL * 1000.0;                       // free plasma 5-HT (ng/mL)
double HIAA_UMOL = HIAA / 191.2 * 1000.0;               // umol/24 h
double CHD    = FIB > 0.30 ? 1 : 0;
double SURGE_T = SURGE;

$CAPTURE @annotated
C_OCT   : Octreotide (ng/mL)
C_LAN   : Lanreotide (ng/mL)
C_PAS   : Pasireotide (ng/mL)
C_TEL   : LP-778902 (ng/mL)
C_EVE   : Everolimus (ng/mL)
C_CAB   : Cabozantinib (ng/mL)
C_IFN   : IFN-alpha (IU/mL)
OCC2    : sst2 occupancy (0-1)
OCC5    : sst5 occupancy (0-1)
I_SEC   : Inhibition of exocytosis (0-1)
I_SYN   : SSA inhibition of 5-HT synthesis (0-1)
INH_TEL : TPH1 inhibition by LP-778902 (0-1)
E_SSA   : SSA antiproliferative effect (0-1)
E_EVE   : Everolimus effect (0-1)
E_CAB   : Cabozantinib effect (0-1)
DOSERATE: Tumour absorbed-dose rate (Gy/d)
PROD    : Tumour 5-HT synthesis (mg/d)
REL     : Tumour 5-HT release (mg/d)
X5HT    : Free plasma 5-HT (x normal)
FP_NG   : Free plasma 5-HT (ng/mL)
HIAA_UMOL : u5-HIAA (umol/24 h)
VRAD    : Radiological tumour volume (g)
CHD     : Carcinoid heart disease (FIB > 0.30)
SURGE_T : Release surge multiplier
'

# -----------------------------------------------------------------------------
# Compile (cached) and apply fitted parameters if carcsyn_fit.csv exists
# -----------------------------------------------------------------------------
.cs_dir <- if (file.exists("carcsyn_mrgsolve_model.R")) "." else
  tryCatch(dirname(sys.frame(1)$ofile), error = function(e) ".")
mod <- mcode_cache("carcsyn_v2", carcsyn_code, quiet = TRUE)
.fitf <- file.path(.cs_dir, "carcsyn_fit.csv")
if (file.exists(.fitf)) {
  .fit <- read.csv(.fitf, stringsAsFactors = FALSE)
  .fit <- .fit[.fit$parameter %in% names(param(mod)), ]
  if (nrow(.fit)) mod <- param(mod, as.list(setNames(.fit$value, .fit$parameter)))
}

# -----------------------------------------------------------------------------
# Regimens (time in days)
# -----------------------------------------------------------------------------
cs_regimens <- data.frame(
  key = c("NONE", "OCT30", "OCT40", "OCT60", "LAN120", "PAS60", "OCT30_TEL250", "OCT30_TEL500",
          "OCT30_EVE10", "CAB60", "OCT30_PRRT", "OCT30_IFN", "HAE_OCT", "CRISIS_NOCOVER",
          "CRISIS_OCTIV", "OCT30_TEL_PRRT_EVE"),
  label = c("No treatment (natural history)",
            "Octreotide LAR 30 mg q4w (PROMID)",
            "Octreotide LAR 40 mg q4w (pasireotide trial comparator)",
            "Octreotide LAR 60 mg q4w (NETTER-1 control)",
            "Lanreotide autogel 120 mg q4w (CLARINET, ELECT)",
            "Pasireotide LAR 60 mg q4w (Wolin 2015)",
            "Octreotide LAR 30 mg + telotristat 250 mg tid (TELESTAR)",
            "Octreotide LAR 30 mg + telotristat 500 mg tid (TELESTAR high dose)",
            "Octreotide LAR 30 mg + everolimus 10 mg qd (RADIANT-2)",
            "Cabozantinib 60 mg qd (CABINET)",
            "177Lu-DOTATATE 7.4 GBq q8w x4 + octreotide LAR 30 mg (NETTER-1)",
            "Octreotide LAR 30 mg + IFN-alpha-2b 3 MU tiw (Kolby 2003)",
            "Hepatic artery embolisation day 30 + octreotide LAR 30 mg",
            "Procedure under anaesthesia day 30, no octreotide cover",
            "Procedure day 30 with octreotide 500 ug i.v. + LAR 30 mg",
            "Octreotide + telotristat 250 + PRRT + everolimus (refractory)"),
  stringsAsFactors = FALSE)

cs_events <- function(key, days = 365, tel_start = 0) {
  e <- list()
  q4w <- function(amt, cmt) ev(time = 0, amt = amt, cmt = cmt, ii = 28, addl = max(0, floor((days - 1) / 28)))
  qd  <- function(amt, cmt) ev(time = 0, amt = amt, cmt = cmt, ii = 1, addl = max(0, days - 1))
  tid <- function(amt) ev(time = tel_start, amt = amt, cmt = "TEL_GUT", ii = 1/3, addl = max(0, 3 * (days - tel_start) - 1))
  prrt <- function() ev(time = 0, amt = 7.4, cmt = "PRRT_A", ii = 56, addl = 3)
  oct30 <- function() q4w(30, "OCT_DEP")
  if (key == "NONE") return(ev(time = 0, amt = 0, cmt = "OCT_C", evid = 2))
  if (key == "OCT30") e <- list(oct30())
  if (key == "OCT40") e <- list(q4w(40, "OCT_DEP"))
  if (key == "OCT60") e <- list(q4w(60, "OCT_DEP"))
  if (key == "LAN120") e <- list(q4w(120, "LAN_DEP"))
  if (key == "PAS60") e <- list(q4w(60, "PAS_DEP"))
  if (key == "OCT30_TEL250") e <- list(oct30(), tid(250))
  if (key == "OCT30_TEL500") e <- list(oct30(), tid(500))
  if (key == "OCT30_EVE10") e <- list(oct30(), qd(10, "EVE_GUT"))
  if (key == "CAB60") e <- list(qd(60, "CAB_GUT"))
  if (key == "OCT30_PRRT") e <- list(oct30(), prrt())
  if (key == "OCT30_IFN") e <- list(oct30(), ev(time = 0, amt = 3, cmt = "IFN_SC", ii = 7/3, addl = max(0, floor(3 * days / 7) - 1)))
  if (key == "HAE_OCT") e <- list(oct30(), ev(time = 30, amt = 1, cmt = "HAE_T"))
  if (key == "CRISIS_NOCOVER") e <- list(ev(time = 30, amt = 1, cmt = "TRIG"))
  if (key == "CRISIS_OCTIV") e <- list(oct30(), ev(time = 29.9, amt = 0.5, cmt = "OCT_C"), ev(time = 30, amt = 1, cmt = "TRIG"))
  if (key == "OCT30_TEL_PRRT_EVE") e <- list(oct30(), tid(250), prrt(), qd(10, "EVE_GUT"))
  Reduce(c, e)
}

cs_sim <- function(key, days = 365, pars = list(), delta = 1, m = mod) {
  if (length(pars)) m <- param(m, pars)
  out <- mrgsim(m, events = cs_events(key, days), end = days, delta = delta,
                maxsteps = 1e6, rtol = 1e-8, atol = 1e-10)
  as.data.frame(out)
}

# -----------------------------------------------------------------------------
# Virtual-trial layer: progression-free survival with RECIST-style read-out
#   radiological volume VRAD = viable + non-viable tumour; scans every `scan` days;
#   progression = sum of diameters +20 % over nadir  <=>  VRAD >= 1.2^3 x nadir
#   objective response = best VRAD <= 0.7^3 x baseline (-30 % diameter)
# -----------------------------------------------------------------------------
cs_population <- function(n, kg_med, omega = 0.70, seed = 1, tum = c(150, 800)) {
  set.seed(seed)
  data.frame(ID = seq_len(n),
             KG = kg_med * exp(rnorm(n, 0, omega)),
             TUM0 = exp(runif(n, log(tum[1]), log(tum[2]))))
}

cs_trial <- function(key, pop, months = 36, scan = 84, pars = list(), m = mod) {
  days <- ceiling(months * 30.4375)
  if (length(pars)) m <- param(m, pars)
  out <- mrgsim(m, idata = pop, events = cs_events(key, days), end = days, delta = scan,
                maxsteps = 1e6, obsonly = TRUE, output = "df")
  out <- out[, c("ID", "time", "VRAD")]
  sp <- split(out, out$ID)
  res <- lapply(sp, function(d) {
    d <- d[order(d$time), ]
    nad <- cummin(d$VRAD)
    prev_nad <- c(d$VRAD[1], head(nad, -1))
    prog <- which(d$VRAD >= 1.728 * prev_nad & d$time > 0)
    t_pfs <- if (length(prog)) d$time[prog[1]] else NA
    ev <- !is.na(t_pfs)
    best <- min(d$VRAD[d$time > 0 & (is.na(t_pfs) | d$time <= t_pfs)] / d$VRAD[1])
    c(t = ifelse(ev, t_pfs, max(d$time)), event = ev, orr = best <= 0.343)
  })
  res <- as.data.frame(do.call(rbind, res))
  res$t_mo <- res$t / 30.4375
  res
}

cs_km_median <- function(r) {
  # Kaplan-Meier median (months); NA if not reached
  o <- order(r$t_mo, -r$event); t <- r$t_mo[o]; e <- r$event[o]   # events before censorings at ties
  s <- 1; n <- length(t)
  for (i in seq_along(t)) { if (e[i] == 1) { s <- s * (1 - 1 / (n - i + 1)); if (s <= 0.5) return(t[i]) } }
  NA
}
cs_km_at <- function(r, month) {
  o <- order(r$t_mo, -r$event); t <- r$t_mo[o]; e <- r$event[o]   # events before censorings at ties
  s <- 1; n <- length(t)
  for (i in seq_along(t)) { if (t[i] > month) break; if (e[i] == 1) s <- s * (1 - 1 / (n - i + 1)) }
  s
}
