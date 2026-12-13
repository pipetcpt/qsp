## =============================================================================
## Carcinoid Syndrome (functional well-differentiated midgut NET with liver
## metastases) — mrgsolve QSP model v2.0
## 카르시노이드 증후군 (간전이 동반 기능성 중장 신경내분비종양) QSP 모델 v2.0
##
## v1 (2026-06-30, CCR) compiled but: untreated tumour grew 300 -> 1,989 g in
## one year (doubling ~2 months; midgut NETs double over years), platelet 5-HT
## climbed to 262,000 ng/mL (linear, unsaturable uptake), somatostatin
## analogues (SSA) occupied 54-77 % of SSTR2 yet changed neither 5-HIAA nor
## bowel movements (blocked release simply accumulated in a store with no
## other exit), telotristat, everolimus and the TKI were 1000x under-exposed
## (mg/L read as ng/mL), PRRT killed ~4 g of tumour, the 500 ug octreotide
## crisis bolus was dosed as 500 mg, and the scenario runner crashed on
## unsorted event tables. v2 (2026-12-13) is a rebuild; see
## carcsyn_validation_report.md.
##
## TIME UNIT: hour.  Drug amounts in mg (PRRT in GBq), concentrations in ng/mL.
## 5-HT pathway amounts in umol; read-outs: urinary 5-HIAA (mg/24 h), plasma
## free 5-HT (nmol/L), whole-blood 5-HT (ng/mL), plasma 5-HIAA (nmol/L),
## tryptophan (umol/L), neurokinin A (pg/mL), chromogranin A (ng/mL),
## NT-proBNP (pg/mL).  VALVE is a 0-1 right-heart valve fibrosis score
## (0.3 ~ moderate TR, 0.6 ~ severe TR).
##
## Parameter tags: [LIT] literature value · [FIT Cn] fitted in carcsyn_trials.R
## to calibration target Cn · [ASSUMED] structural assumption, not calibrated.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

carcsyn_code <- '
$PROB
Carcinoid syndrome QSP model v2.0 (hours). 19 PK/effect + 15 disease ODE states.

$PARAM @annotated
// ---- patient ------------------------------------------------------------------
TUM0   : 300     : viable tumour mass at t = 0 (g) [ASSUMED typical liver-dominant midgut NET]
FHEP   : 0.90    : share of secretion bypassing hepatic first pass (liver/extra-portal mets) [ASSUMED]
KS     : 0.0727  : tumour 5-HT synthesis (umol/h/g at reference Trp; u5-HIAA ~105 mg/d at 300 g) [ASSUMED pop]
G      : 3.96e-5 : net tumour growth rate (1/h; 3.96e-5 = volume doubling 2 y) [FIT per trial, pop]
TMAX   : 5000    : tumour carrying capacity (g) [ASSUMED]
VALVE0 : 0       : valve fibrosis score at t = 0 (0-1)
RF     : 1       : renal function multiplier on 5-HIAA clearance
PLAC   : 0       : 1 = enrolled in a blinded trial (placebo/expectation response on)

// ---- serotonin synthesis, storage, release ------------------------------------
PEC    : 1.09    : gut enterochromaffin 5-HT synthesis (umol/h; u5-HIAA 5 mg/d) [LIT ref range 2-9 mg/d]
FEC    : 0.10    : share of EC 5-HT escaping portal/hepatic first pass [ASSUMED]
KREL   : 0.030   : tumour 5-HT exocytotic release (1/h) [ASSUMED; store ~1 d of synthesis]
KDEG   : 0.013   : intracellular MAO-A degradation of tumour 5-HT (1/h) [ASSUMED]
CLM    : 200     : MAO-A clearance of free plasma 5-HT, lung + liver (L/h) [ASSUMED ~65 % lung extraction]
VP     : 3       : plasma volume (L) [LIT]
CLUP   : 49      : platelet SERT uptake clearance at empty storage (L/h) [ASSUMED; WB 5-HT 1 umol/L healthy]
PMAX   : 50      : platelet 5-HT storage ceiling (umol in 5 L blood; 10x normal) [ASSUMED; Meijer 2000 range]
KPLT   : 0.0044  : platelet turnover (1/h; lifespan 9.5 d) [LIT]
VH     : 40      : 5-HIAA distribution volume (L) [ASSUMED]
CLR    : 18      : renal 5-HIAA clearance (L/h) [ASSUMED; healthy plasma 5-HIAA ~60 nmol/L]
ITRP   : 204     : dietary tryptophan intake (umol/h; 1 g/d) [LIT]
KKYN   : 0.0738  : tryptophan clearance to kynurenine/protein (1/h) [ASSUMED; Trp 55 umol/L healthy]
VT     : 50      : tryptophan distribution volume (L) [ASSUMED]
KMT    : 50      : TPH1 Km for tryptophan (umol/L) [ASSUMED]
TREF   : 55      : reference plasma tryptophan (umol/L) [LIT]

// ---- tachykinin and chromogranin A --------------------------------------------
NKB    : 10      : baseline plasma neurokinin A (pg/mL) [LIT <50 normal]
KNK    : 0.33    : NKA per g tumour (pg/mL per g) [ASSUMED]
KNKE   : 2.0     : NKA turnover (1/h) [ASSUMED]
CGB    : 50      : baseline chromogranin A (ng/mL) [LIT <100]
KCG    : 3.2     : CgA per g viable tumour (ng/mL per g) [ASSUMED]
KCGE   : 0.5     : CgA turnover (1/h) [ASSUMED]

// ---- somatostatin analogue pharmacology ---------------------------------------
F_OCTSC: 1.0     : octreotide s.c. bioavailability [LIT ~100 %]
KA_OSC : 3.0     : octreotide s.c. absorption (1/h; Tmax ~0.5 h) [LIT]
F_LAR  : 0.50    : octreotide LAR bioavailability [ASSUMED; gives Css ~2 ng/mL at 30 mg]
KA_LAR : 0.0010  : octreotide LAR release (1/h) [FIT trough ~2.2 ng/mL at 30 mg, Woltering 2008]
LAG_LAR: 96      : octreotide LAR release lag (h) [LIT lag days 2-6, Astruc 2005]
CL_OCT : 10      : octreotide clearance (L/h) [LIT 160 mL/min]
V1_OCT : 10      : octreotide central volume (L) [LIT]
Q_OCT  : 6       : octreotide distributional clearance (L/h) [ASSUMED]
V2_OCT : 9       : octreotide peripheral volume (L; Vss 19 L) [LIT 0.27 L/kg]
F_LAN  : 0.73    : lanreotide autogel bioavailability [LIT 69-78 %]
KA_LAN : 0.00111 : lanreotide autogel release (1/h; apparent t1/2 26 d) [LIT 23-30 d]
CL_LAN : 23.1    : lanreotide clearance (L/h) [LIT]
V_LAN  : 15.1    : lanreotide volume (L) [LIT]
F_PAS  : 1.0     : pasireotide LAR bioavailability (CL is CL/F) [ASSUMED]
KA_PAS : 0.0012  : pasireotide LAR release (1/h; apparent t1/2 24 d) [FIT day-84 trough, Wolin 2013]
CL_PAS : 2.8     : pasireotide LAR apparent CL/F (L/h) [FIT day-84 trough 19.7 ng/mL at 60 mg, Wolin 2013]
V_PAS  : 100     : pasireotide V/F (L) [LIT >100 L]
K2_OCT : 0.0735  : in vivo SSTR2 EC50, total octreotide (ng/mL) [FIT C1 Kvols 1986]
K2_LAN : 0.147   : in vivo SSTR2 EC50, total lanreotide (ng/mL) [2 x K2_OCT: affinity 1.3x, fu 0.22 vs 0.35]
K2_PAS : 0.368   : in vivo SSTR2 EC50, total pasireotide (ng/mL) [5 x K2_OCT: affinity 1.7x, fu 0.12 vs 0.35]
K5_OCT : 0.588   : in vivo SSTR5 EC50, octreotide (ng/mL) [8 x K2_OCT, ASSUMED]
K5_LAN : 0.735   : in vivo SSTR5 EC50, lanreotide (ng/mL) [10 x K2_OCT, ASSUMED]
K5_PAS : 0.0735  : in vivo SSTR5 EC50, pasireotide (ng/mL) [1 x K2_OCT; ~40x octreotide SSTR5 affinity, Bruns 2002]
W2     : 0.80    : SSTR2 share of SSA signalling in midgut NET [ASSUMED; Reubi]
IREL   : 0.85    : max inhibition of hormone exocytosis by SSTR signalling [ASSUMED]
ISYN   : 0.80    : max inhibition of 5-HT synthesis by SSTR signalling [ASSUMED; with K2_OCT fitted to C1]
EAP    : 0.757   : max antiproliferative effect of SSTR signalling [FIT C4 PROMID]
KDES   : 1.58e-4 : SSA tachyphylaxis onset (1/h; t1/2 6 months) [ASSUMED]
DESMAX : 0.35    : max loss of SSA effect from tachyphylaxis [ASSUMED]

// ---- telotristat ethyl -> telotristat (LP-778902) -----------------------------
KA_TE  : 0.80    : absorption + ester hydrolysis (1/h; Tmax 1-3 h) [LIT]
F_TE   : 0.951   : molar mass ratio telotristat/telotristat ethyl [LIT]
CL_TEL : 205     : telotristat CL/F (L/h) [ASSUMED from US label AUC 2320 ng.h/mL after 500 mg; no PubMed PK source]
V_TEL  : 1480    : telotristat V/F (L; t1/2 5 h) [ASSUMED from label t1/2]
IC50_TEL: 144     : telotristat total plasma IC50 for TPH1 in vivo (ng/mL) [FIT C2 TELECAST 250 mg]

// ---- everolimus ---------------------------------------------------------------
KA_EVE : 1.9     : everolimus absorption (1/h) [LIT]
CL_EVE : 17      : everolimus CL/F (L/h) [LIT]
V2_EVE : 110     : central V/F (L) [ASSUMED]
Q_EVE  : 26      : distributional CL/F (L/h) [ASSUMED]
V3_EVE : 400     : peripheral V/F (L; terminal t1/2 ~30 h) [ASSUMED]
EC50_EVE: 3      : everolimus EC50 on tumour growth (ng/mL) [ASSUMED; below the 10 mg trough so that RADIANT-4 is reachable]
EMX_EVE: 0.781   : everolimus max growth inhibition [FIT C6 RADIANT-4]
FRAC_EVE: -1     : if >= 0, fixed time-averaged C/(EC50+C) used instead of PK (fast tumour trials)

// ---- cabozantinib -------------------------------------------------------------
KA_CAB : 0.50    : cabozantinib absorption (1/h) [LIT]
CL_CAB : 2.2     : CL/F (L/h) [LIT]
V_CAB  : 319     : V/F (L; t1/2 ~100 h) [LIT]
EC50_CAB: 500    : EC50 on tumour growth (ng/mL) [ASSUMED]
EMX_CAB: 0.828   : max growth inhibition [FIT C7 CABINET]
FRAC_CAB: -1     : if >= 0, fixed time-averaged C/(EC50+C) used instead of PK (fast tumour trials)

// ---- 177Lu-DOTATATE and liver-directed therapy --------------------------------
KLU    : 0.0077  : effective tumour 177Lu decay (1/h; t1/2 90 h) [LIT 60-110 h]
DGBQ   : 2.5     : tumour absorbed dose per injected GBq (Gy/GBq) [LIT 0.5-5]
ALPHA  : 0.0173  : radiosensitivity of viable NET cells (1/Gy) [FIT C5 NETTER-1 ORR]
KCLR   : 4.8e-4  : clearance of lethally damaged tumour (1/h; t1/2 60 d) [ASSUMED]
KEMB   : 0.916   : log-kill per hepatic embolisation (60 % of tumour) [ASSUMED]
KEE    : 1.0     : embolisation/trigger pulse decay (1/h) [ASSUMED]
TRIGAMP: 20      : fold rise in exocytosis during a surgical/anaesthetic trigger [ASSUMED]

// ---- symptoms -----------------------------------------------------------------
BMB    : 1.2     : bowel movements/day without disease [LIT]
BMMX   : 9       : max added BM/day [ASSUMED]
EC50BM : 267     : plasma free 5-HT for half-max diarrhoea (nmol/L, population median) [FIT C3b TELESTAR 250 mg]
HBM    : 1.5     : Hill coefficient, diarrhoea [ASSUMED]
KEBM   : 0.012   : BM effect compartment rate (1/h; t1/2 2.4 d) [ASSUMED]
FLMX   : 10      : max flushes/day [ASSUMED]
EC50FL : 80      : excess NKA for half-max flushing (pg/mL) [ASSUMED]
HFL    : 2       : Hill coefficient, flushing [ASSUMED]
KEFL   : 0.03    : flushing effect compartment rate (1/h) [ASSUMED]
PLMX   : 0.253   : median placebo/expectation reduction of reported BM (fraction) [FIT C3a TELESTAR placebo]
KPL    : 0.0021  : placebo onset (1/h; t1/2 2 weeks) [ASSUMED]

// ---- carcinoid heart disease --------------------------------------------------
KVIC   : 0.0029  : valve interstitial cell activation rate (1/h; t1/2 10 d) [ASSUMED]
EC50V  : 150     : plasma free 5-HT for half-max 5-HT2B activation (nmol/L) [ASSUMED]
HV     : 2       : Hill coefficient, 5-HT2B [ASSUMED]
KVAL   : 2.09e-5 : valve fibrosis rate at full activation (1/h) [FIT C9 CHD prevalence 19.5 %]
NT0    : 80      : NT-proBNP without CHD (pg/mL) [LIT]
KNT    : 3.5     : log-fold NT-proBNP per unit valve score [ASSUMED; Bhattacharyya 2008]
KNTE   : 0.35    : NT-proBNP turnover (1/h) [LIT t1/2 ~2 h]

$CMT @annotated
OCT_SC : octreotide s.c. depot (mg)
OCT_LAR: octreotide LAR depot (mg)
OCT_C  : octreotide central (mg)
OCT_P  : octreotide peripheral (mg)
LAN_D  : lanreotide autogel depot (mg)
LAN_C  : lanreotide central (mg)
PAS_D  : pasireotide LAR depot (mg)
PAS_C  : pasireotide central (mg)
TE_GUT : telotristat ethyl gut (mg)
TEL_C  : telotristat central (mg)
EVE_GUT: everolimus gut (mg)
EVE_C  : everolimus central (mg)
EVE_P  : everolimus peripheral (mg)
CAB_GUT: cabozantinib gut (mg)
CAB_C  : cabozantinib central (mg)
LU_T   : 177Lu activity resident in tumour (GBq injected-equivalent)
EMB    : embolisation pulse (unit)
TRIG   : surgical/anaesthetic secretagogue trigger (unit)
DES    : SSA tachyphylaxis (0-DESMAX)
TUM_V  : viable tumour (g)
TUM_D  : lethally damaged tumour awaiting clearance (g)
SER_T  : tumour 5-HT store (umol)
SER_P  : free plasma 5-HT (umol)
SER_PLT: platelet 5-HT (umol)
HIAA   : body 5-HIAA (umol)
TRP    : plasma tryptophan (umol/L)
NKA    : plasma neurokinin A (pg/mL)
CGA    : chromogranin A (ng/mL)
BM     : bowel movements/day (effect compartment)
FLUSH  : flushes/day (effect compartment)
PLR    : placebo response (0-1)
VIC    : valve interstitial cell activation (0-1)
VALVE  : valve fibrosis score (0-1)
NTPRO  : NT-proBNP (pg/mL)

$MAIN
if (NEWIND <= 1) {
  // closed-form quasi-steady state of the fast states for the tumour present at t = 0,
  // no drug on board. With G = 0 the whole system is then exactly stationary.
  double qG  = (PEC + KS*TUM0) * (KMT + TREF) / TREF / VT;
  double qI  = ITRP / VT;
  double qb  = qI - KKYN*KMT - qG;
  double qT  = (qb + sqrt(qb*qb + 4.0*KKYN*qI*KMT)) / (2.0*KKYN);
  double qfT = qT/(KMT + qT) * (KMT + TREF)/TREF;
  double qFec = PEC*qfT;
  double qFtu = KS*TUM0*qfT;
  double qST  = qFtu/(KREL + KDEG);
  double qR   = KREL*qST;
  double qIn  = FHEP*qR + FEC*qFec;
  double qa   = CLUP/PMAX;
  double qA2  = CLM*qa;
  double qB2  = CLM*KPLT + KPLT*CLUP - qIn*qa;
  double qC   = (-qB2 + sqrt(qB2*qB2 + 4.0*qA2*qIn*KPLT)) / (2.0*qA2);   // umol/L
  double qP   = CLUP*qC/(KPLT + CLUP*qC/PMAX);
  double qH   = (qFtu + qFec) / (CLR*RF) * VH;
  double qnm  = qC*1000.0;
  double qNK  = NKB + KNK*TUM0*FHEP;
  double qEx  = qNK - NKB;
  TRP_0   = qT;
  SER_T_0 = qST;
  SER_P_0 = qC*VP;
  SER_PLT_0 = qP;
  HIAA_0  = qH;
  NKA_0   = qNK;
  CGA_0   = CGB + KCG*TUM0;
  BM_0    = BMB + BMMX*pow(qnm,HBM)/(pow(EC50BM,HBM) + pow(qnm,HBM));
  FLUSH_0 = FLMX*pow(qEx,HFL)/(pow(EC50FL,HFL) + pow(qEx,HFL));
  VIC_0   = pow(qnm,HV)/(pow(EC50V,HV) + pow(qnm,HV));
  VALVE_0 = VALVE0;
  NTPRO_0 = NT0*exp(KNT*VALVE0);
  TUM_V_0 = TUM0;
}
ALAG_OCT_LAR = LAG_LAR;
F_OCT_SC  = F_OCTSC;
F_OCT_LAR = F_LAR;
F_LAN_D   = F_LAN;
F_PAS_D   = F_PAS;
F_TE_GUT  = F_TE;

$ODE
// ---- drug concentrations (ng/mL) ----
double cOCT = OCT_C/V1_OCT*1000.0;
double cLAN = LAN_C/V_LAN*1000.0;
double cPAS = PAS_C/V_PAS*1000.0;
double cTEL = TEL_C/V_TEL*1000.0;
double cEVE = EVE_C/V2_EVE*1000.0;
double cCAB = CAB_C/V_CAB*1000.0;

// ---- competitive SSTR2 / SSTR5 occupancy ----
double x2 = cOCT/K2_OCT + cLAN/K2_LAN + cPAS/K2_PAS;
double x5 = cOCT/K5_OCT + cLAN/K5_LAN + cPAS/K5_PAS;
double sstr = W2*x2/(1.0 + x2) + (1.0 - W2)*x5/(1.0 + x5);
double sEff = sstr*(1.0 - DES);

// ---- TPH1 inhibition (telotristat, tumour and gut EC alike) ----
double iTPH = cTEL/(IC50_TEL + cTEL);
double fTrp = TRP/(KMT + TRP)*(KMT + TREF)/TREF;

// ---- tumour ----
double eEVE = EMX_EVE*(FRAC_EVE >= 0 ? FRAC_EVE : cEVE/(EC50_EVE + cEVE));
double eCAB = EMX_CAB*(FRAC_CAB >= 0 ? FRAC_CAB : cCAB/(EC50_CAB + cCAB));
double doseRate = DGBQ*KLU*LU_T;                 // Gy/h
double kRad = ALPHA*doseRate;                     // 1/h
double kEmb = KEMB*KEE*EMB;                       // 1/h
double grow = G*TUM_V*(1.0 - (TUM_V + TUM_D)/TMAX)*(1.0 - EAP*sEff)*(1.0 - eEVE)*(1.0 - eCAB);

// ---- serotonin fluxes (umol/h) ----
double synT  = KS*TUM_V*fTrp*(1.0 - iTPH)*(1.0 - ISYN*sEff);
double synE  = PEC*fTrp*(1.0 - iTPH);
double kRelE = KREL*(1.0 - IREL*sEff)*(1.0 + TRIGAMP*TRIG);
double rel   = kRelE*SER_T;
double lysis = (kRad + kEmb)*SER_T;               // store of killed cells spills
double cP    = SER_P/VP;                          // umol/L
double upt   = CLUP*cP*(1.0 - SER_PLT/PMAX);
double toP   = FHEP*(rel + lysis) + FEC*synE;
double toH   = KDEG*SER_T + (1.0 - FHEP)*(rel + lysis) + (1.0 - FEC)*synE + CLM*cP + KPLT*SER_PLT;

// ---- secreted peptides ----
double secr = (1.0 - IREL*sEff)*(1.0 + TRIGAMP*TRIG);
double nkaT = NKB + KNK*FHEP*TUM_V*secr;

// ---- symptom drivers ----
double nm5  = cP*1000.0;
double nkEx = NKA - NKB; if (nkEx < 0) nkEx = 0;
double bmT  = BMB + BMMX*pow(nm5,HBM)/(pow(EC50BM,HBM) + pow(nm5,HBM));
double flT  = FLMX*pow(nkEx,HFL)/(pow(EC50FL,HFL) + pow(nkEx,HFL));
double vStim = pow(nm5,HV)/(pow(EC50V,HV) + pow(nm5,HV));

dxdt_OCT_SC  = -KA_OSC*OCT_SC;
dxdt_OCT_LAR = -KA_LAR*OCT_LAR;
dxdt_OCT_C   =  KA_OSC*OCT_SC + KA_LAR*OCT_LAR - CL_OCT/V1_OCT*OCT_C - Q_OCT/V1_OCT*OCT_C + Q_OCT/V2_OCT*OCT_P;
dxdt_OCT_P   =  Q_OCT/V1_OCT*OCT_C - Q_OCT/V2_OCT*OCT_P;
dxdt_LAN_D   = -KA_LAN*LAN_D;
dxdt_LAN_C   =  KA_LAN*LAN_D - CL_LAN/V_LAN*LAN_C;
dxdt_PAS_D   = -KA_PAS*PAS_D;
dxdt_PAS_C   =  KA_PAS*PAS_D - CL_PAS/V_PAS*PAS_C;
dxdt_TE_GUT  = -KA_TE*TE_GUT;
dxdt_TEL_C   =  KA_TE*TE_GUT - CL_TEL/V_TEL*TEL_C;
dxdt_EVE_GUT = -KA_EVE*EVE_GUT;
dxdt_EVE_C   =  KA_EVE*EVE_GUT - CL_EVE/V2_EVE*EVE_C - Q_EVE/V2_EVE*EVE_C + Q_EVE/V3_EVE*EVE_P;
dxdt_EVE_P   =  Q_EVE/V2_EVE*EVE_C - Q_EVE/V3_EVE*EVE_P;
dxdt_CAB_GUT = -KA_CAB*CAB_GUT;
dxdt_CAB_C   =  KA_CAB*CAB_GUT - CL_CAB/V_CAB*CAB_C;
dxdt_LU_T    = -KLU*LU_T;
dxdt_EMB     = -KEE*EMB;
dxdt_TRIG    = -KEE*TRIG;
dxdt_DES     =  KDES*(DESMAX*sstr - DES);

dxdt_TUM_V   =  grow - (kRad + kEmb)*TUM_V;
dxdt_TUM_D   =  (kRad + kEmb)*TUM_V - KCLR*TUM_D;

dxdt_SER_T   =  synT - rel - KDEG*SER_T - lysis;
dxdt_SER_P   =  toP - CLM*cP - upt;
dxdt_SER_PLT =  upt - KPLT*SER_PLT;
dxdt_HIAA    =  toH - CLR*RF*HIAA/VH;
dxdt_TRP     =  (ITRP - synT - synE)/VT - KKYN*TRP;
dxdt_NKA     =  KNKE*(nkaT - NKA);
dxdt_CGA     =  KCGE*(CGB + KCG*TUM_V*(1.0 - 0.3*sEff) - CGA);
dxdt_BM      =  KEBM*(bmT - BM);
dxdt_FLUSH   =  KEFL*(flT - FLUSH);
dxdt_PLR     =  KPL*(PLAC*PLMX - PLR);
dxdt_VIC     =  KVIC*(vStim - VIC);
dxdt_VALVE   =  KVAL*VIC*(1.0 - VALVE);
dxdt_NTPRO   =  KNTE*(NT0*exp(KNT*VALVE) - NTPRO);

$TABLE
double tcP = SER_P/VP;
capture C_OCT = OCT_C/V1_OCT*1000.0;
capture C_LAN = LAN_C/V_LAN*1000.0;
capture C_PAS = PAS_C/V_PAS*1000.0;
capture C_TEL = TEL_C/V_TEL*1000.0;
capture C_EVE = EVE_C/V2_EVE*1000.0;
capture C_CAB = CAB_C/V_CAB*1000.0;
double tx2 = C_OCT/K2_OCT + C_LAN/K2_LAN + C_PAS/K2_PAS;
double tx5 = C_OCT/K5_OCT + C_LAN/K5_LAN + C_PAS/K5_PAS;
capture SSTR  = W2*tx2/(1.0 + tx2) + (1.0 - W2)*tx5/(1.0 + tx5);
capture TPHI  = C_TEL/(IC50_TEL + C_TEL);
capture P5HT  = tcP*1000.0;                       // nmol/L
capture WB5HT = SER_PLT/5.0*176.2;                // ng/mL whole blood
capture U5HIAA = CLR*RF*HIAA/VH*24.0*0.19119;      // mg/24 h
capture P5HIAA = HIAA/VH*1000.0;                  // nmol/L
capture BMOBS = BM*(1.0 - PLR);
capture TUMTOT = TUM_V + TUM_D;
capture SLDREL = pow((TUM_V + TUM_D)/TUM0, 1.0/3.0);
capture TRGRADE = VALVE < 0.15 ? 0 : (VALVE < 0.3 ? 1 : (VALVE < 0.6 ? 2 : 3));
capture DOSERATE = DGBQ*KLU*LU_T;
'

## ---------------------------------------------------------------------------
## Compile (cached in tempdir; set CARCSYN_QUIET=FALSE to see the build)
## ---------------------------------------------------------------------------
carcsyn_model <- function() mcode_cache("carcsyn_v2", carcsyn_code, quiet = TRUE)
mod <- carcsyn_model()

## ---------------------------------------------------------------------------
## Dosing helpers (time in h).  Each returns an ev object.
## ---------------------------------------------------------------------------
H_DAY <- 24; H_WK <- 168; H_4WK <- 672
n_doses <- function(days, ii_h) max(1, floor(days*24/ii_h))
oct_sc_ev  <- function(days, mcg = 150, ii = 8, start = 0) ev(time = start, amt = mcg/1000, cmt = "OCT_SC", ii = ii, addl = n_doses(days, ii) - 1)
oct_lar_ev <- function(days, mg = 30, ii = H_4WK, start = 0) ev(time = start, amt = mg, cmt = "OCT_LAR", ii = ii, addl = n_doses(days, ii) - 1)
lan_ev     <- function(days, mg = 120, ii = H_4WK, start = 0) ev(time = start, amt = mg, cmt = "LAN_D", ii = ii, addl = n_doses(days, ii) - 1)
pas_ev     <- function(days, mg = 60, ii = H_4WK, start = 0) ev(time = start, amt = mg, cmt = "PAS_D", ii = ii, addl = n_doses(days, ii) - 1)
tel_ev     <- function(days, mg = 250, ii = 8, start = 0) ev(time = start, amt = mg, cmt = "TE_GUT", ii = ii, addl = n_doses(days, ii) - 1)
eve_ev     <- function(days, mg = 10, start = 0) ev(time = start, amt = mg, cmt = "EVE_GUT", ii = 24, addl = n_doses(days, 24) - 1)
cab_ev     <- function(days, mg = 60, start = 0) ev(time = start, amt = mg, cmt = "CAB_GUT", ii = 24, addl = n_doses(days, 24) - 1)
prrt_ev    <- function(cycles = 4, gbq = 7.4, ii_wk = 8, start = 0) ev(time = start, amt = gbq, cmt = "LU_T", ii = ii_wk*H_WK, addl = cycles - 1)
hae_ev     <- function(time = 0) ev(time = time, amt = 1, cmt = "EMB")
trigger_ev <- function(time = 0) ev(time = time, amt = 1, cmt = "TRIG")
oct_iv_ev  <- function(time = 0, mcg = 500) ev(time = time, amt = mcg/1000, cmt = "OCT_C")
ev_none    <- function() ev(time = 0, amt = 0, cmt = "OCT_SC", evid = 2)

## ---------------------------------------------------------------------------
## Treatment scenarios (12-month horizon unless noted)
## ---------------------------------------------------------------------------
build_scenarios <- function(days = 365) {
  list(
    "S01 Untreated"                         = ev_none(),
    "S02 Octreotide s.c. 150 ug tid"        = oct_sc_ev(days),
    "S03 Octreotide LAR 30 mg q4w"          = oct_lar_ev(days),
    "S04 Lanreotide autogel 120 mg q4w"     = lan_ev(days),
    "S05 Pasireotide LAR 60 mg q4w"         = pas_ev(days),
    "S06 Octreotide LAR + telotristat 250 mg tid" = oct_lar_ev(days) + tel_ev(days),
    "S07 Octreotide LAR + telotristat 500 mg tid" = oct_lar_ev(days) + tel_ev(days, mg = 500),
    "S08 Octreotide LAR + everolimus 10 mg" = oct_lar_ev(days) + eve_ev(days),
    "S09 Octreotide LAR + cabozantinib 60 mg" = oct_lar_ev(days) + cab_ev(days),
    "S10 Octreotide LAR + 177Lu-DOTATATE x4" = oct_lar_ev(days) + prrt_ev(),
    "S11 Hepatic embolisation + octreotide LAR" = oct_lar_ev(days) + hae_ev(24*14),
    "S12 Lanreotide + telotristat + PRRT"   = lan_ev(days) + tel_ev(days) + prrt_ev()
  )
}

run_scenario <- function(e, days = 365, delta = 24, params = list(), m = mod) {
  if (length(params)) m <- param(m, params)
  m %>% ev(e) %>% mrgsim(end = days*24, delta = delta, maxsteps = 1e6) %>% as.data.frame()
}

run_scenarios <- function(days = 365, params = list(), m = mod) {
  sc <- build_scenarios(days)
  bind_rows(lapply(names(sc), function(nm) run_scenario(sc[[nm]], days, 24, params, m) %>% mutate(scenario = nm)))
}

summarise_scenarios <- function(sim) {
  sim %>% group_by(scenario) %>% summarise(
    tumour_g = last(TUMTOT), SLD_rel = last(SLDREL),
    u5HIAA = last(U5HIAA), P5HT = last(P5HT), WB5HT = last(WB5HT),
    BM = last(BM), flush = last(FLUSH), CgA = last(CGA), NKA = last(NKA),
    Trp = last(TRP), valve = last(VALVE), NTproBNP = last(NTPRO),
    peak_P5HT = max(P5HT), .groups = "drop")
}

if (sys.nframe() == 0) {
  print(summarise_scenarios(run_scenarios()), width = 200)
}
