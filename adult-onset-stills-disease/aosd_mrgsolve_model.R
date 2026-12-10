## =============================================================================
## Adult-onset Still's disease (AOSD) — QSP model v2, mrgsolve
## -----------------------------------------------------------------------------
## Validated 2026-12-10 (see aosd_validation_report.md). Time unit: HOURS.
## t = 0 is the start of treatment. One week = 168 h.
##
## 31 ODE states in 6 blocks (13 PK, 18 disease)
##   A  Drug PK (amounts in mg)
##      prednisolone, oral or IV, 1-cpt + genomic effect cpt   GUT_P CEN_P GCE
##      anakinra (IL-1Ra), SC, 1-cpt                            SC_A  CEN_A
##      canakinumab (anti-IL-1beta IgG1), SC or IV, 2-cpt       SC_C  CEN_C PER_C
##      tocilizumab (anti-IL-6R), IV, 2-cpt, linear + target-mediated (MM) CL
##                                                              CEN_T PER_T
##      tofacitinib (JAK1/3), oral, 1-cpt                       GUT_J CEN_J
##      emapalumab (anti-IFN-gamma), IV, 1-cpt                  CEN_E
##   B  Innate core (relative to the untreated active state of this patient = 1)
##      MAC   monocyte/macrophage/neutrophil inflammasome activation
##      IL1   total IL-1beta (free + canakinumab-bound); free = IL1 * fu(canakinumab)
##      S1    IL-1R signalling (free IL-1beta x (1 - anakinra occupancy)), lagged
##      IL18  total IL-18;  BP  IL-18 binding protein (IFN-gamma inducible)
##      IFNG  IFN-gamma production (NK / CD8 T cells, driven by free IL-18)
##      CX9   CXCL9 (IFN-gamma activity biomarker)
##      H     haemophagocytic hyperactivation fraction (0-1); bistable switch = MAS
##   C  IL-6 axis: IL6 serum IL-6 (receptor-mediated clearance blocked by
##      tocilizumab -> serum IL-6 rises, Nishimoto 2008), S6 IL-6R/STAT3 signalling
##   D  Laboratory states (absolute units): CRP mg/L, FER ferritin ng/mL,
##      WBC 10^9/L, PLT 10^9/L, FIB fibrinogen g/L, AST U/L
##   E  Clinical states: SYN synovitis (relative), RASH (relative)
##   F  Glucocorticoid genomic effect GCE (ng/mL, effect compartment)
##
## Untreated AOSD with constant disease drive (DRV = 1) is an exact fixed point:
## every driver is written as healthy floor + (1 - floor) x normalised input, and
## the MAS switch enters only through (H - H0), where H0 is its own fixed point.
##
## Every parameter is tagged [LIT] literature value, [CAL] calibrated to a target
## in aosd_validate(), or [ASSUMED] structural assumption.
## Educational / research use only — not for clinical decision making.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
})

aosd_code <- '
$PROB AOSD QSP model v2 (hours) — IL-1 / IL-18 / IFN-gamma / IL-6 network, MAS switch, 6 drugs

$PARAM
// ---- patient (absolute values in the untreated active state) -------------
WT     = 70     // kg
CRP0   = 120    // mg/L  [LIT: AOSD cohorts, median ~100-150]
FER0   = 4000   // ng/mL [LIT: AOSD cohorts; Di Benedetto 2020]
IL18A  = 20000  // pg/mL total IL-18, display only [LIT: Kawashima 2001, Priori 2014: >10^4 in active AOSD]
IL6A   = 40     // pg/mL serum IL-6, display only [ASSUMED]
CX9A   = 4000   // pg/mL CXCL9, display only [ASSUMED; MAS 8400 in Brossard 2025]
WBC0   = 17     // 10^9/L [LIT: Pouchot 1991 leukocytosis >=15 in 81 %]
PLT0   = 380    // 10^9/L reactive thrombocytosis [ASSUMED]
FIB0   = 6.5    // g/L [ASSUMED]
AST0   = 45     // U/L [LIT: abnormal LFT in 76 %, Pouchot 1991]
TMAX0  = 39.6   // deg C daily peak temperature [LIT: quotidian fever >39]
TJC0   = 10     // tender joints (28) [ASSUMED; CONSIDER inclusion >=4]
SJC0   = 6      // swollen joints (28)
SYSX0  = 3      // other Pouchot items present (sore throat, myalgia, lymph nodes, spleen, serositis, abdominal pain)
DRVINF = 1      // long-run disease drive (1 = chronic; <1 = self-limiting course)
KDEC   = 0      // 1/h rate of spontaneous decline of the drive (0 = none)
AMPF   = 0      // amplitude of slow fluctuation of the drive (polycyclic course; vpop) [ASSUMED]
PERF   = 1008   // h period of the fluctuation (6 weeks)
PHF    = 0      // phase (rad)
TRIGT  = -1     // h start of a MAS trigger (infection, drug); -1 = none
TRIGD  = 120    // h duration of the trigger
TRIGM  = 2.5    // multiplier on the disease drive during the trigger [ASSUMED]

// ---- network structure (patient phenotype) --------------------------------
C1     = 0.70   // share of innate activation sustained by IL-1 autoamplification (systemic phenotype) [CAL; vpop 0.1-0.8]
CG     = 0.10   // share sustained by IFN-gamma [ASSUMED]
A6     = 0.80   // share of IL-6 production driven by IL-1 signalling (rest by MAC/TNF) [CAL: CRP normalises on IL-1 blockade]
PA     = 0.40   // share of synovitis driven by IL-1 signalling [CAL; vpop, Vercruysse 2019 phenotypes]
PB     = 0.40   // share of synovitis driven by IL-6 signalling (rest by MAC/TNF)

// ---- healthy floors (healthy level / active-AOSD level) -------------------
HM     = 0.10   // MAC [ASSUMED]
H1     = 0.05   // IL-1beta [ASSUMED]
H18    = 0.02   // IL-18 (~300 / 20000 pg/mL) [LIT: Priori 2014 cut-off 149 pg/mL]
HG     = 0.03   // IFN-gamma [ASSUMED]
HX     = 0.05   // CXCL9 [ASSUMED]
H6     = 0.05   // IL-6 (~2 / 40 pg/mL)
HBP    = 0.40   // IL-18BP [ASSUMED; IL-18BP 2-3x raised in active disease]
CRPH   = 1.0    // mg/L
FERH   = 100    // ng/mL
WBCH   = 6.5    // 10^9/L
PLTH   = 250
FIBH   = 3.0    // g/L
ASTH   = 22     // U/L
TG0    = 150    // mg/dL fasting triglycerides in active AOSD [ASSUMED]

// ---- rate constants (1/h) -------------------------------------------------
KMAC   = 0.0193 // MAC t1/2 36 h [ASSUMED]
K1     = 0.016  // effective turnover of the systemic free IL-1beta pool (t1/2 43 h) [CAL: canakinumab suppresses free IL-1beta ~85-90 % at trough while total IL-1beta rises ~10x, Chakraborty 2012, Sun 2016]
KS1    = 0.0866 // IL-1R downstream signalling t1/2 8 h [ASSUMED]
K18    = 0.0144 // total IL-18 t1/2 48 h [ASSUMED]
KBP    = 0.0173 // IL-18BP t1/2 40 h [ASSUMED]
QBP    = 4      // IL-18BP binding capacity (free fraction = (1+QBP)/(1+QBP*BP)) [ASSUMED]
KG     = 0.173  // IFN-gamma production state t1/2 4 h
KX     = 0.0578 // CXCL9 t1/2 12 h [ASSUMED]
K6     = 0.231  // serum IL-6 t1/2 3 h
FR6    = 0.75   // receptor-mediated share of IL-6 clearance [CAL: Nishimoto 2008 IL-6 rise on TCZ]
KS6    = 0.116  // STAT3 signalling t1/2 6 h
KCRP   = 0.0365 // CRP t1/2 19 h [LIT: Vigushin 1993]
KFER   = 0.0144 // ferritin t1/2 48 h [ASSUMED]
KWBC   = 0.0144 // neutrophil count t1/2 48 h [ASSUMED]
KPLT   = 0.0072 // platelets t1/2 4 d
KFIB   = 0.0072 // fibrinogen t1/2 4 d
KAST   = 0.0289 // AST t1/2 24 h
KSYN   = 0.0041 // synovitis t1/2 7 d [CAL: ACR response by week 4-12]
KRASH  = 0.0289 // rash t1/2 24 h
GSG    = 0.35   // direct glucocorticoid suppression of synovitis [CAL]
SYNR   = 0      // cytokine-independent residual synovitis (T cell / damage) [vpop]

// ---- MAS switch -------------------------------------------------------------
KHON   = 0.02   // 1/h maximal recruitment into hyperactivation [CAL: De Benedetti 2023 timing]
KHOFF  = 0.006  // 1/h resolution of hyperactivation (t1/2 4.8 d) [CAL: median MAS remission 25 d]
KH     = 3.5    // IFN-gamma signalling (x baseline) giving half-maximal recruitment [CAL]
NH     = 4      // Hill coefficient [ASSUMED]
GHG    = 8      // gain of H on IFN-gamma production [CAL: bistability]
GHM    = 1      // gain of H on macrophage activation
KSAT   = 2      // saturation constant of IFN-gamma inputs (max 3x baseline effect) [ASSUMED]
KSAT6  = 1      // saturation constant of IL-6 inputs to platelets/fibrinogen/ferritin (max 2x) [ASSUMED]
GHF    = 3      // gain of H on ferritin (MAS ferritin >10^4) [CAL: Brossard 2025 15300 ng/mL]
GHP    = 6      // gain of H on platelet consumption [CAL: MAS PLT <181]
GHFB   = 4      // gain of H on fibrinogen consumption
GHA    = 8      // gain of H on AST
GHT    = 2      // gain of H on triglycerides
GHW    = 2      // gain of H on leukocyte consumption

// ---- prednisolone PK/PD ---------------------------------------------------
KA_P   = 1.5    // 1/h [LIT: Bergmann 2012]
F_P    = 0.85   // [LIT: Bergmann 2012]
CL_P   = 10     // L/h [LIT: Bergmann 2012, t1/2 ~3 h]
V_P    = 45     // L
KE_GC  = 0.0693 // 1/h genomic effect delay (t1/2 10 h) [ASSUMED]
EC50GC = 90     // ng/mL total prednisolone (effect cpt) [CAL: GC response / dependence]
GCMAX  = 0.70   // maximal suppression of cytokine transcription [CAL]
GCPYR  = 0.5    // antipyretic share (COX-2 / PGE2) [ASSUMED]
GCWBC  = 3      // 10^9/L glucocorticoid neutrophilia (demargination) [ASSUMED]

// ---- anakinra PK/PD ---------------------------------------------------------
KA_A   = 0.20   // 1/h SC absorption [CAL: Chang 2004 Tmax 2-6 h, t1/2 3.8 h]
F_A    = 0.80   // [LIT: Yang 2003, CL IV 137 vs CL/F 170 mL/min]
CL_A   = 8.2    // L/h [LIT: Yang 2003, 137 mL/min]
V_A    = 14     // L [CAL: Chang 2004 Cmax 687 ng/mL at 1 mg/kg]
EC50A  = 0.05   // mg/L for 50 % IL-1R occupancy-equivalent block [CAL: Quartier 2011, Nordstrom 2012]

// ---- canakinumab PK/binding ------------------------------------------------
KA_C   = 0.015  // 1/h SC (Tmax ~7 d) [CAL: Chakraborty 2012]
F_C    = 0.70   // [LIT: Chakraborty 2012]
CL_C   = 0.00725// L/h (0.174 L/day) [LIT: Chakraborty 2012]
VC_C   = 3.0    // L
Q_C    = 0.03   // L/h
VP_C   = 3.0    // L (Vss 6.0 L) [LIT: Chakraborty 2012]
KD_C   = 1.07   // nM apparent in vivo KD for IL-1beta [LIT: Chakraborty 2012]
MW_C   = 145    // kDa
KCX    = 0.0012 // 1/h elimination of IL-1beta:canakinumab complex (~mAb) [ASSUMED]

// ---- tocilizumab PK/PD ------------------------------------------------------
CL_T   = 0.0125 // L/h linear [CAL: Frey 2010; label 8 mg/kg q4w Cmax 183, Cmin 9.7 ug/mL]
VC_T   = 3.7    // L
Q_T    = 0.0075 // L/h
VP_T   = 3.0    // L
VM_T   = 0.22   // mg/h target-mediated Vmax
KM_T   = 0.4    // mg/L
EC50T  = 0.5    // mg/L for IL-6R blockade [CAL: Nishimoto 2008, full block while TCZ >~1 ug/mL]

// ---- tofacitinib PK/PD ------------------------------------------------------
KA_J   = 3.0    // 1/h
F_J    = 0.74   // [LIT: label]
CL_J   = 17     // L/h (t1/2 ~3.5 h) [LIT-approx]
V_J    = 87     // L
EC50J  = 20     // ng/mL JAK1-dependent STAT signalling [LIT-approx: Dowty 2019 whole blood]
J6     = 0.90   // max block of IL-6/STAT3 signalling
JG     = 0.90   // max block of IFN-gamma/STAT1 signalling
JGP    = 0.40   // max block of IFN-gamma production (IL-12/IL-15 -> JAK) [ASSUMED]

// ---- emapalumab PK/PD -------------------------------------------------------
CL_E   = 0.0094 // L/h [CAL: Brossard 2024, allometric 70 kg; t1/2 ~24 d]
V_E    = 7.8    // L
EC50E  = 0.3    // mg/L for IFN-gamma neutralisation [CAL: Brossard 2025 CXCL9 synthesis -98 %]

$CMT GUT_P CEN_P GCE SC_A CEN_A SC_C CEN_C PER_C CEN_T PER_T GUT_J CEN_J CEN_E
MAC IL1 S1 IL18 BP IFNG CX9 H IL6 S6 CRP FER WBC PLT FIB AST SYN RASH

$GLOBAL
// activation in excess of the healthy level, normalised so the untreated
// active state = 1 and the healthy state = 0
inline double EXC(double x, double h) { double r = (x - h) / (1.0 - h); return r > 0.0 ? r : 0.0; }
inline double SAT(double x, double k) { return x * (1.0 + k) / (x + k); }

$MAIN
double HILL1 = 1.0 / (1.0 + pow(KH, NH));
double H0 = KHON * HILL1 / (KHON * HILL1 + KHOFF);
// allometric scaling of PK to body weight (CL exponent 0.75, V exponent 1)
double WS  = WT / 70.0;
double WCL = pow(WS, 0.75);
double CLP = CL_P * WCL;  double VP  = V_P * WS;
double CLA = CL_A * WCL;  double VA  = V_A * WS;
double CLC = CL_C * WCL;  double VCC = VC_C * WS;  double QC = Q_C * WCL;  double VPC = VP_C * WS;
double CLT = CL_T * WCL;  double VCT = VC_T * WS;  double QT = Q_T * WCL;  double VPT = VP_T * WS;  double VMT = VM_T * WCL;
double CLJ = CL_J * WCL;  double VJ  = V_J * WS;
double CLE = CL_E * WCL;  double VE  = V_E * WS;
MAC_0 = 1; IL1_0 = 1; S1_0 = 1; IL18_0 = 1; BP_0 = 1; IFNG_0 = 1; CX9_0 = 1;
H_0 = H0; IL6_0 = 1; S6_0 = 1;
CRP_0 = CRP0; FER_0 = FER0; WBC_0 = WBC0; PLT_0 = PLT0; FIB_0 = FIB0; AST_0 = AST0;
SYN_0 = 1; RASH_0 = 1;
F_GUT_P = F_P;
F_SC_A = F_A;
F_SC_C = F_C;
F_GUT_J = F_J;

$ODE
// ---------------- PK ----------------
double CP_P  = CEN_P / VP * 1000.0;            // ng/mL
double CP_A  = CEN_A / VA;                      // mg/L
double CP_C  = CEN_C / VCC;                     // mg/L
double CP_T  = CEN_T / VCT;                     // mg/L
double CP_J  = CEN_J / VJ * 1000.0;             // ng/mL
double CP_E  = CEN_E / VE;                      // mg/L

dxdt_GUT_P = -KA_P * GUT_P;
dxdt_CEN_P =  KA_P * GUT_P - CLP / VP * CEN_P;
dxdt_GCE   =  KE_GC * (CP_P - GCE);
dxdt_SC_A  = -KA_A * SC_A;
dxdt_CEN_A =  KA_A * SC_A - CLA / VA * CEN_A;
dxdt_SC_C  = -KA_C * SC_C;
dxdt_CEN_C =  KA_C * SC_C - CLC / VCC * CEN_C - QC / VCC * CEN_C + QC / VPC * PER_C;
dxdt_PER_C =  QC / VCC * CEN_C - QC / VPC * PER_C;
dxdt_CEN_T = -CLT / VCT * CEN_T - VMT * CP_T / (KM_T + CP_T) - QT / VCT * CEN_T + QT / VPT * PER_T;
dxdt_PER_T =  QT / VCT * CEN_T - QT / VPT * PER_T;
dxdt_GUT_J = -KA_J * GUT_J;
dxdt_CEN_J =  KA_J * GUT_J - CLJ / VJ * CEN_J;
dxdt_CEN_E = -CLE / VE * CEN_E;

// ---------------- drug effects ----------------
double EGC  = GCMAX * GCE / (EC50GC + GCE);
double OCCA = CP_A / (EC50A + CP_A);
double FU1  = 1.0 / (1.0 + CP_C / MW_C * 1000.0 / KD_C);   // free fraction of IL-1beta
double OCCT = CP_T / (EC50T + CP_T);
double EJ   = CP_J / (EC50J + CP_J);
double EEMA = CP_E / (EC50E + CP_E);

// ---------------- disease drive ----------------
double tt   = SOLVERTIME;
double DRV  = (DRVINF + (1.0 - DRVINF) * exp(-KDEC * tt)) * (1.0 + AMPF * sin(2.0 * M_PI * tt / PERF + PHF));
if (TRIGT >= 0 && tt >= TRIGT && tt < TRIGT + TRIGD) DRV = DRV * TRIGM;

double DH    = H - H0;   // H0 (fixed point of the MAS switch) computed in $MAIN

// ---------------- innate core ----------------
double FREE1 = IL1 * FU1;
double BPF   = (1.0 + QBP) / (1.0 + QBP * BP);
double FR18  = IL18 * BPF;                       // free IL-18 (relative)
double FREEG = IFNG * (1.0 - EEMA);
double SG    = FREEG * (1.0 - JG * EJ);          // IFN-gamma/STAT1 signalling

double MACX = EXC(MAC, HM);
double S1X  = EXC(S1, H1);
double S6X  = EXC(S6, H6);
double SGX  = EXC(SG, HG);
double SGS  = SAT(SGX, KSAT);                    // saturating IFN-gamma input (max 1 + KSAT)
double S6S  = SAT(S6X, KSAT6);                   // saturating IL-6 input (max 1 + KSAT6)

double C0    = 1.0 - C1 - CG;
double AIN   = DRV * (C0 + C1 * S1X + CG * SGS);
double MACT  = (HM + (1.0 - HM) * AIN * (1.0 - EGC)) * (1.0 + GHM * DH);
dxdt_MAC = KMAC * (MACT - MAC);

double P1 = (H1 + (1.0 - H1) * MACX) * (1.0 - 0.8 * EGC);
dxdt_IL1 = K1 * P1 - K1 * FREE1 - KCX * (IL1 - FREE1);
dxdt_S1  = KS1 * (FREE1 * (1.0 - OCCA) - S1);

double P18 = H18 + (1.0 - H18) * DRV * (0.5 + 0.5 * MACX) * (1.0 - 0.3 * EGC);
dxdt_IL18 = K18 * (P18 - IL18);
dxdt_BP   = KBP * (HBP + (1.0 - HBP) * SGX - BP);

double PG = (HG + (1.0 - HG) * pow(FR18, 0.5) * pow(MACX, 0.5)) * (1.0 - JGP * EJ) * (1.0 - 0.5 * EGC) * (1.0 + GHG * DH);
dxdt_IFNG = KG * (PG - IFNG);
dxdt_CX9  = KX * (HX + (1.0 - HX) * SGX - CX9);

double HSG = pow(SG, NH) / (pow(SG, NH) + pow(KH, NH));
dxdt_H = KHON * HSG * (1.0 - H) - KHOFF * H;

// ---------------- IL-6 axis ----------------
double P6 = (H6 + (1.0 - H6) * (A6 * S1X + (1.0 - A6) * MACX)) * (1.0 - 0.8 * EGC);
dxdt_IL6 = K6 * (P6 - IL6 * (FR6 * (1.0 - OCCT) + (1.0 - FR6)));
dxdt_S6  = KS6 * (IL6 * (1.0 - OCCT) * (1.0 - J6 * EJ) - S6);

// ---------------- laboratory ----------------
dxdt_CRP = KCRP * (CRPH + (CRP0 - CRPH) * S6X - CRP);
double FDRV = (0.45 * MACX + 0.30 * S6S + 0.25 * SGS) * (1.0 + GHF * DH);
dxdt_FER = KFER * (FERH + (FER0 - FERH) * FDRV - FER);
dxdt_WBC = KWBC * ((WBCH + (WBC0 - WBCH) * (0.6 * S1X + 0.4 * S6X) + GCWBC * EGC / GCMAX) / (1.0 + GHW * DH) - WBC);
dxdt_PLT = KPLT * ((PLTH + (PLT0 - PLTH) * S6S) - PLT * (1.0 + GHP * DH));   // haemophagocytic consumption
dxdt_FIB = KFIB * ((FIBH + (FIB0 - FIBH) * S6S) - FIB * (1.0 + GHFB * DH));   // consumption
dxdt_AST = KAST * (ASTH + (AST0 - ASTH) * (0.6 * MACX + 0.4 * SGS) * (1.0 + GHA * DH) - AST);

// ---------------- clinical ----------------
// synovitis needs IL-1, IL-6 and macrophage/TNF signals together (geometric weighting),
// so blocking either IL-1 or IL-6 can control arthritis (Kedor 2020, Kaneko 2018)
double SYNT = SYNR + (1.0 - SYNR) * pow(S1X, PA) * pow(S6X, PB) * pow(MACX, 1.0 - PA - PB) * (1.0 - GSG * EGC / GCMAX);
dxdt_SYN  = KSYN * (SYNT - SYN);
dxdt_RASH = KRASH * (S1X * (1.0 + DH) - RASH);

$TABLE
double CPRED = CEN_P / VP * 1000.0;
double CANA  = CEN_A / VA;
double CCAN  = CEN_C / VCC;
double CTCZ  = CEN_T / VCT;
double CTOF  = CEN_J / VJ * 1000.0;
double CEMA  = CEN_E / VE;
double E_GC  = GCMAX * GCE / (EC50GC + GCE);
double OCC_A = CANA / (EC50A + CANA);
double FU_IL1 = 1.0 / (1.0 + CCAN / MW_C * 1000.0 / KD_C);
double OCC_T = CTCZ / (EC50T + CTCZ);
double E_JAK = CTOF / (EC50J + CTOF);
double E_EMA = CEMA / (EC50E + CEMA);
double SGt   = IFNG * (1.0 - E_EMA) * (1.0 - JG * E_JAK);
double S1Xt  = EXC(S1, H1);
double S6Xt  = EXC(S6, H6);
double SGXt  = EXC(SGt, HG);

double IL18_pg = IL18 * IL18A;
double FREE18  = IL18 * (1.0 + QBP) / (1.0 + QBP * BP);
double IL6_pg  = IL6 * IL6A;
double CXCL9_pg = CX9 * CX9A;
double IL1_total = IL1;
double IL1_free  = IL1 * FU_IL1;
double TG = TG0 * (1.0 + GHT * (H - H0));

// fever: IL-1 fever is largely mediated by IL-6 (hypothalamic PGE2), so IL-6 blockade
// resolves fever in Still disease (Yokota 2008) as IL-1 blockade does (via A6)
double PYR  = (0.10 * S1Xt + 0.75 * S6Xt + 0.15 * SGXt) * (1.0 + 2.0 * (H - H0)) * (1.0 - GCPYR * E_GC / GCMAX);
double PYRH = pow(PYR, 3) / (pow(PYR, 3) + 0.064) * 1.064;
double TMAX = 36.9 + (TMAX0 - 36.9) * PYRH;
double FEVER = TMAX >= 38.0 ? 1.0 : 0.0;
double RASHON = RASH > 0.4 ? 1.0 : 0.0;
double SINF = 0.10 * S1Xt + 0.70 * S6Xt + 0.20 * SGXt;
double SINFH = pow(SINF, 3) / (pow(SINF, 3) + 0.064) * 1.064;
double SYSSCORE = FEVER + RASHON + (WBC >= 15 ? 1.0 : 0.0) + (AST > 40 ? 1.0 : 0.0) + SYSX0 * (SINFH > 1 ? 1 : SINFH);
double TJC = TJC0 * SYN;
double SJC = SJC0 * SYN;
double MAS16 = (FER > 684 && FEVER > 0 && ((PLT <= 181) + (AST > 48) + (TG > 156) + (FIB <= 3.6)) >= 2) ? 1.0 : 0.0;

$CAPTURE CPRED CANA CCAN CTCZ CTOF CEMA E_GC OCC_A FU_IL1 OCC_T E_JAK E_EMA SGt
IL18_pg FREE18 IL6_pg CXCL9_pg IL1_total IL1_free TG TMAX FEVER RASHON SINF SYSSCORE TJC SJC MAS16
'

HPW <- 168  # hours per week

## ---------------------------------------------------------------------------
## Model loading (compiled once per R session, cached on disk)
## ---------------------------------------------------------------------------
aosd_load <- function(cache = file.path(tempdir(), "aosd_mrg")) {
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  m <- mcode_cache("aosd_v2", aosd_code, project = cache, quiet = TRUE)
  update(m, atol = 1e-10, rtol = 1e-8, maxsteps = 50000)
}

## ---------------------------------------------------------------------------
## Dosing. reg is a named list; every element is optional.
##   pred      : prednisolone mg/day, constant;   or
##   pred_taper: list(start = mg/day, full = weeks at full dose, step = fraction
##               cut per 2 weeks, floor = mg/day)  — classic 1 mg/kg taper
##   mp_pulse  : methylprednisolone IV mg/day x 3 days (prednisolone-equivalent x1.25)
##   ana       : anakinra mg per SC dose; ana_ii (h, default 24)
##   ana_iv    : anakinra mg/day IV (MAS regimens), split q6h
##   can       : canakinumab mg/kg SC (max 300 mg); can_ii (weeks, default 4)
##   tcz       : tocilizumab mg/kg IV; tcz_ii (weeks, default 2)
##   tof       : tofacitinib mg bid
##   ema       : emapalumab TRUE = 6 mg/kg then 3 mg/kg q3d to d15, twice weekly to d28
##   start     : named list of start times (h) per drug (default 0)
## ---------------------------------------------------------------------------
aosd_events <- function(reg = list(), weeks = 12, wt = 70) {
  end <- weeks * HPW
  st <- function(k) if (!is.null(reg[["start"]][[k]])) reg[["start"]][[k]] else 0
  ev_list <- list()
  add <- function(time, amt, cmt, ii = 0, addl = 0, rate = 0) {
    ev_list[[length(ev_list) + 1]] <<- data.frame(time = time, amt = amt, cmt = cmt, ii = ii,
                                                  addl = addl, rate = rate, evid = 1)
  }
  if (!is.null(reg[["pred"]]) && reg[["pred"]] > 0) {
    t0 <- st("pred"); n <- floor((end - t0) / 24)
    if (n >= 0) add(t0, reg[["pred"]], "GUT_P", 24, n)
  }
  if (!is.null(reg[["pred_taper"]])) {
    p <- reg[["pred_taper"]]; t <- st("pred"); dose <- p$start
    full_end <- t + p$full * HPW
    if (full_end > t) add(t, dose, "GUT_P", 24, max(0, round((min(full_end, end) - t) / 24) - 1))
    t <- full_end
    while (t < end) {
      dose <- max(p$floor, round(dose * (1 - p$step) / 2.5) * 2.5)
      seg_end <- min(end, t + 2 * HPW)
      if (dose > 0) add(t, dose, "GUT_P", 24, max(0, round((seg_end - t) / 24) - 1))
      t <- seg_end
      if (dose <= p$floor && p$floor == 0) break
    }
  }
  if (!is.null(reg[["mp_pulse"]]) && reg[["mp_pulse"]] > 0) add(st("mp"), reg[["mp_pulse"]] * 1.25, "CEN_P", 24, 2)
  if (!is.null(reg[["ana"]]) && reg[["ana"]] > 0) {
    ii <- if (is.null(reg[["ana_ii"]])) 24 else reg[["ana_ii"]]
    t0 <- st("ana"); add(t0, reg[["ana"]], "SC_A", ii, floor((end - t0) / ii))
  }
  if (!is.null(reg[["ana_iv"]]) && reg[["ana_iv"]] > 0) {
    t0 <- st("ana"); add(t0, reg[["ana_iv"]] / 4, "CEN_A", 6, floor((end - t0) / 6))
  }
  if (!is.null(reg[["can"]]) && reg[["can"]] > 0) {
    ii <- (if (is.null(reg[["can_ii"]])) 4 else reg[["can_ii"]]) * HPW
    t0 <- st("can"); add(t0, min(300, reg[["can"]] * wt), "SC_C", ii, floor((end - t0 - 1) / ii))
  }
  if (!is.null(reg[["tcz"]]) && reg[["tcz"]] > 0) {
    ii <- (if (is.null(reg[["tcz_ii"]])) 2 else reg[["tcz_ii"]]) * HPW
    t0 <- st("tcz"); amt <- min(800, reg[["tcz"]] * wt)
    add(t0, amt, "CEN_T", ii, floor((end - t0 - 1) / ii), rate = amt)  # 1-h infusion
  }
  if (!is.null(reg[["tof"]]) && reg[["tof"]] > 0) {
    t0 <- st("tof"); add(t0, reg[["tof"]], "GUT_J", 12, floor((end - t0) / 12))
  }
  if (isTRUE(reg[["ema"]])) {
    t0 <- st("ema")
    add(t0, 6 * wt, "CEN_E")
    for (d in c(3, 6, 9, 12, 15, 18.5, 22, 25.5)) if (t0 + d * 24 < end) add(t0 + d * 24, 3 * wt, "CEN_E")
  }
  if (!length(ev_list)) return(NULL)
  out <- do.call(rbind, ev_list)
  out <- out[out$time <= end, ]
  out[order(out$time), ]
}

## The untreated state is an exact fixed point, so LSODA takes very long internal
## steps; a step change in the drive (MAS trigger) would be stepped over. evid = 2
## records restart the solver at the trigger edges.
trigger_resets <- function(m, weeks) {
  p <- param(m)
  if (p$TRIGT < 0 || p$TRIGT > weeks * HPW) return(NULL)
  data.frame(time = c(p$TRIGT, p$TRIGT + p$TRIGD), amt = 0, cmt = "MAC", ii = 0, addl = 0, rate = 0, evid = 2)
}

aosd_run <- function(mod, par = list(), reg = list(), weeks = 12, delta = 6, add = numeric(0)) {
  wt <- if (!is.null(par$WT)) par$WT else 70
  e <- aosd_events(reg, weeks, wt)
  m <- if (length(par)) param(mod, par) else mod
  tg <- sort(unique(c(seq(0, weeks * HPW, by = delta), add)))
  e <- rbind(e, trigger_resets(m, weeks))
  out <- if (is.null(e)) mrgsim_df(m, end = -1, add = tg)
         else mrgsim_df(m, data = cbind(ID = 1, e[order(e$time), ]), end = -1, add = tg, obsonly = TRUE)
  out$week <- out$time / HPW
  out
}

## ---------------------------------------------------------------------------
## Patient archetypes and treatment scenarios
## ---------------------------------------------------------------------------
AOSD_PATIENTS <- list(
  systemic  = list(),                                                    # systemic, IL-1-driven
  articular = list(C1 = 0.20, A6 = 0.50, PA = 0.15, PB = 0.60, TJC0 = 14, SJC0 = 9,
                   CRP0 = 70, FER0 = 1500, TMAX0 = 38.6, SYSX0 = 1),       # chronic articular
  mas_risk  = list(FER0 = 9000, CRP0 = 150, CG = 0.25, C1 = 0.55, QBP = 2, SYSX0 = 5,
                   EC50GC = 400,                                          # glucocorticoid-refractory
                   TRIGT = 7 * 24, TRIGD = 5 * 24, TRIGM = 2.5)           # high free IL-18 + infection
)

AOSD_SCENARIOS <- list(
  untreated   = list(label = "No treatment", reg = list()),
  gc          = list(label = "Prednisolone 1 mg/kg/day, tapered",
                     reg = list(pred_taper = list(start = 70, full = 4, step = 0.25, floor = 7.5))),
  anakinra    = list(label = "Anakinra 100 mg SC daily + prednisolone 0.5 mg/kg taper",
                     reg = list(ana = 100, pred_taper = list(start = 35, full = 2, step = 0.25, floor = 0))),
  canakinumab = list(label = "Canakinumab 4 mg/kg SC q4w (max 300 mg)", reg = list(can = 4)),
  tocilizumab = list(label = "Tocilizumab 8 mg/kg IV q2w + prednisolone 0.5 mg/kg taper",
                     reg = list(tcz = 8, pred_taper = list(start = 35, full = 2, step = 0.25, floor = 0))),
  tofacitinib = list(label = "Tofacitinib 5 mg bid + prednisolone 0.5 mg/kg taper",
                     reg = list(tof = 5, pred_taper = list(start = 35, full = 2, step = 0.25, floor = 0))),
  mas_gc      = list(label = "MAS: methylprednisolone 1 g x3 then prednisolone 1 mg/kg",
                     reg = list(mp_pulse = 1000, pred = 70, start = list(mp = 14 * 24, pred = 17 * 24))),
  mas_ana     = list(label = "MAS: methylprednisolone pulse + high-dose IV anakinra 400 mg/day",
                     reg = list(mp_pulse = 1000, pred = 70, ana_iv = 400,
                                start = list(mp = 14 * 24, pred = 17 * 24, ana = 14 * 24))),
  mas_ema     = list(label = "MAS: methylprednisolone pulse + emapalumab",
                     reg = list(mp_pulse = 1000, pred = 70, ema = TRUE,
                                start = list(mp = 14 * 24, pred = 17 * 24, ema = 14 * 24)))
)

aosd_scenario <- function(mod, key, patient = NULL, weeks = 12, delta = 6, par = list()) {
  sc <- AOSD_SCENARIOS[[key]]
  if (is.null(patient)) patient <- if (grepl("^mas", key)) "mas_risk" else "systemic"
  p <- modifyList(AOSD_PATIENTS[[patient]], par)
  out <- aosd_run(mod, p, sc$reg, weeks, delta)
  out$scenario <- key; out$label <- sc$label
  out
}

aosd_scenario_summary <- function(mod = aosd_load(), weeks = 12) {
  rows <- lapply(names(AOSD_SCENARIOS), function(k) {
    o <- aosd_scenario(mod, k, weeks = weeks)
    at <- function(w) o[which.min(abs(o$week - w)), ]
    w2 <- at(2); wE <- at(weeks)
    data.frame(scenario = k, Tmax_w2 = round(w2$TMAX, 1), CRP_w2 = round(w2$CRP),
               CRP_end = round(wE$CRP, 1), ferritin_end = round(wE$FER), SJC_end = round(wE$SJC, 1),
               sys_score_end = round(wE$SYSSCORE, 1), MAS_peak_H = round(max(o$H), 2),
               MAS16_days = round(sum(o$MAS16) * (o$time[2] - o$time[1]) / 24))
  })
  do.call(rbind, rows)
}

## ---------------------------------------------------------------------------
## Virtual populations. Each trial draws baseline severity and phenotype from
## its inclusion criteria. Variability (all [CAL] unless stated):
##   C1  IL-1 dependence of innate activation  ~ logit-normal (drives IL-1 blocker response)
##   PA/PB  IL-1 vs IL-6 share of synovitis      (articular vs systemic phenotype)
##   EC50GC log-normal CV ~70 %                  (glucocorticoid sensitivity)
##   KDEC   spontaneous decline (30 % of patients self-limiting; Pouchot 1991, Gerfaud-Valentin 2014)
##   PK clearances log-normal CV 30 %
## Assessment noise (joint counts, globals, CRP) is added at each visit when
## computing response criteria, which is what produces placebo responses.
## ---------------------------------------------------------------------------
aosd_vpop <- function(n, trial = "consider", seed = 7) {
  set.seed(seed)
  ilogit <- function(x) 1 / (1 + exp(-x))
  lnr <- function(med, sd) med * exp(rnorm(n, 0, sd))
  art <- switch(trial, consider = 0.7, kaneko = 0.5, nordstrom = 0.5, ruperto = 0.4,
                quartier = 0.4, yokota = 0.5, gc = 0.4, tth = 0.2, 0.5)
  is_art <- runif(n) < art
  C1 <- ifelse(is_art, ilogit(rnorm(n, qlogis(0.35), 0.9)), ilogit(rnorm(n, qlogis(0.65), 0.9)))
  C1 <- pmin(C1, 0.80)
  PA <- ifelse(is_art, ilogit(rnorm(n, qlogis(0.30), 0.6)), ilogit(rnorm(n, qlogis(0.45), 0.6)))
  PB <- (1 - PA) * ifelse(is_art, 0.75, 0.65)
  vp <- data.frame(
    ID = seq_len(n), C1 = C1, PA = PA, PB = PB,
    A6 = ilogit(rnorm(n, qlogis(ifelse(is_art, 0.6, 0.8)), 0.5)),
    CRP0 = pmax(15, lnr(ifelse(is_art, 60, 110), 0.5)),
    FER0 = pmax(300, lnr(ifelse(is_art, 1200, 3500), 0.9)),
    TJC0 = pmax(1, round(lnr(ifelse(is_art, 11, 6), 0.45))),
    SJC0 = pmax(1, round(lnr(ifelse(is_art, 7, 4), 0.5))),
    TMAX0 = pmin(40.5, pmax(37.2, rnorm(n, ifelse(is_art, 38.4, 39.4), 0.5))),
    SYSX0 = pmax(0, pmin(8, round(rnorm(n, ifelse(is_art, 1.5, 3), 1.2)))),
    SYNR = ifelse(is_art, runif(n, 0, 0.6), runif(n, 0, 0.08)),
    EC50GC = lnr(90, 0.9),
    KDEC = ifelse(runif(n) < ifelse(trial %in% c("gc", "tth"), 0.3, 0.1), log(2) / (lnr(10, 0.5) * HPW), 0),
    DRVINF = 0.15,
    AMPF = runif(n, 0, 0.35), PERF = lnr(6 * HPW, 0.3), PHF = runif(n, 0, 2 * pi),
    CL_A = lnr(8.2, 0.3), CL_C = lnr(0.00725, 0.3), CL_T = lnr(0.0125, 0.3), CL_J = lnr(17, 0.3),
    WT = pmax(40, rnorm(n, 68, 13)),
    GLOB = pmin(95, pmax(30, rnorm(n, 65, 12)))   # baseline patient/physician global (0-100)
  )
  if (trial %in% c("consider")) {               # TJC and SJC >= 4 each
    vp$TJC0 <- pmax(4, vp$TJC0); vp$SJC0 <- pmax(4, vp$SJC0)
  }
  if (trial %in% c("ruperto", "quartier", "tth", "yokota")) vp$WT <- pmax(12, rnorm(n, 30, 12))
  if (trial %in% c("ruperto")) {                 # fever + CRP > 30 mg/L required
    vp$CRP0 <- pmax(35, vp$CRP0); vp$TMAX0 <- pmax(38.6, vp$TMAX0)
  }
  vp
}

## Simulate a virtual trial arm; returns per-ID output at the requested hours
aosd_trial <- function(mod, vp, reg = list(), weeks = 12, obs_h = NULL, par = list()) {
  if (is.null(obs_h)) obs_h <- seq(0, weeks * HPW, by = 24)
  m <- if (length(par)) param(mod, par) else mod
  idata <- vp[, intersect(names(vp), names(param(m))), drop = FALSE]
  idata$ID <- vp$ID
  evs <- lapply(seq_len(nrow(vp)), function(i) {
    e <- aosd_events(reg, weeks, vp$WT[i]); if (is.null(e)) return(NULL); cbind(ID = vp$ID[i], e)
  })
  evs <- do.call(rbind, evs)
  out <- if (is.null(evs)) mrgsim_df(m, idata = idata, end = -1, add = obs_h)
         else mrgsim_df(m, data = evs, idata = idata, end = -1, add = obs_h, obsonly = TRUE)
  out[out$time %in% obs_h, ]
}

## ---------------------------------------------------------------------------
## Response criteria (computed per patient from baseline b and visit v rows)
## Noise: each assessment multiplied by exp(N(0, sd)) independently at each visit.
## ---------------------------------------------------------------------------
aosd_assess <- function(o, vp, seed = 1, sd_joint = 0.25, sd_glob = 0.20, sd_crp = 0.15, sd_visit = 0.30) {
  set.seed(seed)
  n <- nrow(o)
  z <- rnorm(n, 0, sd_visit)          # shared visit-level fluctuation (joints, globals, pain, HAQ)
  g <- vp$GLOB[match(o$ID, vp$ID)]
  syn_part <- pmin(1.5, o$SYN); sys_part <- pmin(1.5, o$SINF)
  base_mix <- 0.55 * syn_part + 0.45 * sys_part
  data.frame(ID = o$ID, time = o$time,
             TJC = o$TJC * exp(z + rnorm(n, 0, sd_joint)),
             SJC = o$SJC * exp(z + rnorm(n, 0, sd_joint)),
             PtGA = pmin(100, g * base_mix * exp(z + rnorm(n, 0, sd_glob))),
             PhGA = pmin(100, g * base_mix * exp(0.6 * z + rnorm(n, 0, sd_glob))),
             Pain = pmin(100, g * (0.7 * syn_part + 0.3 * sys_part) * exp(z + rnorm(n, 0, sd_glob))),
             HAQ = pmin(3, 1.2 * (0.4 + 0.6 * syn_part) * exp(0.5 * z + rnorm(n, 0, 0.15))),
             CRP = o$CRP * exp(rnorm(n, 0, sd_crp)),
             TMAX = o$TMAX + rnorm(n, 0, 0.25),
             SYS = o$SYSSCORE)
}

acr_resp <- function(b, v, lvl, fever = FALSE) {
  imp <- function(x0, x1) ifelse(x0 <= 0, 1, (x0 - x1) / x0)
  core <- imp(b$TJC, v$TJC) >= lvl & imp(b$SJC, v$SJC) >= lvl
  others <- (imp(b$PtGA, v$PtGA) >= lvl) + (imp(b$PhGA, v$PhGA) >= lvl) + (imp(b$Pain, v$Pain) >= lvl) +
            (imp(b$HAQ, v$HAQ) >= lvl) + (imp(b$CRP, v$CRP) >= lvl)
  r <- core & others >= 3
  if (fever) r <- r & v$TMAX < 37.5
  r
}

## adapted JIA ACR (Ruperto 2012): >= lvl improvement in >= 3 of 6 core variables,
## worsening > 30 % in no more than one, and resolution of fever
jia_acr <- function(b, v, lvl) {
  imp <- function(x0, x1) ifelse(x0 <= 0, 0, (x0 - x1) / x0)
  m <- cbind(imp(b$PhGA, v$PhGA), imp(b$PtGA, v$PtGA), imp(b$HAQ, v$HAQ),
             imp(b$SJC, v$SJC), imp(b$TJC, v$TJC), imp(b$CRP, v$CRP))
  rowSums(m >= lvl) >= 3 & rowSums(m <= -0.3) <= 1 & v$TMAX < 37.5
}

das28crp <- function(a) 0.56 * sqrt(pmin(28, a$TJC)) + 0.28 * sqrt(pmin(28, a$SJC)) +
  0.36 * log(a$CRP + 1) + 0.014 * a$PtGA + 0.96

## ---------------------------------------------------------------------------
## Validation: structural checks, PK, biomarkers and virtual trials
## ---------------------------------------------------------------------------
aosd_validate <- function(mod = aosd_load(), write = TRUE, verbose = TRUE, n_vp = 300,
                          file = "aosd_calibration.csv") {
  R <- list()
  add <- function(group, target, model, observed, lo, hi, use, source) {
    R[[length(R) + 1]] <<- data.frame(group = group, target = target, model = signif(model, 3),
                                      observed = observed, range_lo = lo, range_hi = hi,
                                      within = model >= lo & model <= hi, use = use, source = source)
  }
  base <- AOSD_PATIENTS$systemic

  ## ---- structural ----
  u <- aosd_run(mod, base, list(), weeks = 26, delta = 24)
  st <- c("MAC", "IL1", "S1", "IL18", "BP", "IFNG", "CX9", "IL6", "S6", "SYN", "RASH")
  drift <- max(abs(unlist(u[nrow(u), st]) - 1))
  drift_lab <- max(abs(u$CRP[nrow(u)] / u$CRP[1] - 1), abs(u$FER[nrow(u)] / u$FER[1] - 1),
                   abs(u$WBC[nrow(u)] / u$WBC[1] - 1), abs(u$H[nrow(u)] / u$H[1] - 1))
  add("structural", "Untreated: max relative drift of signalling states over 26 weeks", drift, "0 (fixed point)", 0, 1e-4, "structural", "design")
  add("structural", "Untreated: max relative drift of CRP, ferritin, WBC, H over 26 weeks", drift_lab, "0 (fixed point)", 0, 1e-4, "structural", "design")
  hl <- aosd_run(mod, modifyList(base, list(DRVINF = 0, KDEC = log(2) / 24)), list(), weeks = 26, delta = 24)
  hE <- hl[nrow(hl), ]
  add("structural", "Disease drive removed: CRP at 26 weeks (mg/L)", hE$CRP, "<5 (normal)", 0, 5, "structural", "design")
  add("structural", "Disease drive removed: ferritin at 26 weeks (ng/mL)", hE$FER, "<300 (normal)", 20, 300, "structural", "design")
  add("structural", "Disease drive removed: peak temperature (deg C)", hE$TMAX, "<37.5", 36, 37.5, "structural", "design")

  ## ---- PK ----
  a <- aosd_run(mod, base, list(ana = 70), weeks = 1, delta = 0.25)   # 1 mg/kg in 70 kg
  a1 <- a[a$time <= 24, ]
  add("PK", "Anakinra 1 mg/kg SC: Cmax (ng/mL)", max(a1$CANA) * 1000, "687 (SD 197)", 450, 950, "cal", "Chang 2004")
  add("PK", "Anakinra 1 mg/kg SC: Tmax (h)", a1$time[which.max(a1$CANA)], "2-6", 2, 6, "cal", "Chang 2004")
  tl <- a1[a1$time >= 8 & a1$time <= 20, ]
  add("PK", "Anakinra SC: apparent terminal t1/2 (h)", log(2) / -coef(lm(log(CANA) ~ time, tl))[2], "3.76 (SD 1)", 2.8, 5, "cal", "Chang 2004")
  add("PK", "Anakinra SC: CL/F (L/h)", 8.2 / 0.8, "10.2 (170 mL/min)", 8, 12, "lit", "Yang 2003")
  cn <- aosd_run(mod, modifyList(base, list(WT = 70)), list(can = 150 / 70, can_ii = 52), weeks = 20, delta = 6)
  add("PK", "Canakinumab 150 mg SC: Tmax (days)", cn$time[which.max(cn$CCAN)] / 24, "~7", 4, 10, "cal", "Chakraborty 2012")
  tl <- cn[cn$time > 60 * 24, ]
  add("PK", "Canakinumab: terminal t1/2 (days)", log(2) / -coef(lm(log(CCAN) ~ time, tl))[2] / 24, "26", 21, 31, "lit", "Chakraborty 2012")
  tz <- aosd_run(mod, base, list(tcz = 8, tcz_ii = 4), weeks = 24, delta = 1)
  last <- tz[tz$time >= 20 * HPW & tz$time < 24 * HPW, ]
  add("PK", "Tocilizumab 8 mg/kg q4w steady state: Cmax (ug/mL)", max(last$CTCZ), "183 (SD 86)", 120, 250, "cal", "Frey 2010; label")
  add("PK", "Tocilizumab 8 mg/kg q4w steady state: Ctrough (ug/mL)", min(last$CTCZ[last$time > 20.5 * HPW]), "9.7 (SD 10.5)", 4, 20, "cal", "Frey 2010; label")
  tf <- aosd_run(mod, base, list(tof = 5), weeks = 1, delta = 0.1)
  tf1 <- tf[tf$time <= 12, ]
  add("PK", "Tofacitinib 5 mg: Cmax (ng/mL)", max(tf1$CTOF), "~40", 28, 60, "cal", "label / Dowty 2019")
  em <- aosd_run(mod, base, list(ema = TRUE), weeks = 16, delta = 6)
  tl <- em[em$time > 50 * 24, ]
  add("PK", "Emapalumab: terminal t1/2 (days)", log(2) / -coef(lm(log(CEMA) ~ time, tl))[2] / 24, "24 (6-32)", 15, 32, "cal", "Brossard 2024")
  pr <- aosd_run(mod, base, list(pred = 60), weeks = 1, delta = 0.1)
  pr1 <- pr[pr$time >= 6 & pr$time <= 20, ]
  add("PK", "Prednisolone: elimination t1/2 (h)", log(2) / -coef(lm(log(CPRED) ~ time, pr1))[2], "2.5-3.5", 2.5, 3.6, "lit", "Bergmann 2012")

  ## ---- biomarkers / mechanism ----
  tc <- aosd_run(mod, base, list(tcz = 8), weeks = 4, delta = 6)
  add("biomarker", "Tocilizumab: serum IL-6 rise at week 2 (x baseline)", tc$IL6[which.min(abs(tc$week - 2))], ">1 (marked rise)", 2, 10, "cal", "Nishimoto 2008")
  add("biomarker", "Tocilizumab: CRP at week 2 (mg/L)", tc$CRP[which.min(abs(tc$week - 2))], "normalised", 0, 10, "pred", "Nishimoto 2008; Yokota 2008")
  cr <- tc[tc$time >= 24 & tc$time <= 96, ]
  add("biomarker", "CRP fall after IL-6R blockade: apparent t1/2 (h)", log(2) / -coef(lm(log(CRP - 1) ~ time, cr))[2], "19 (CRP catabolism)", 17, 32, "pred", "Vigushin 1993")
  ck <- aosd_run(mod, base, list(can = 4), weeks = 8, delta = 6)
  add("biomarker", "Canakinumab: total IL-1beta at week 8 (x baseline)", ck$IL1_total[nrow(ck)], "rises (complex accumulates)", 2, 500, "pred", "Chakraborty 2012; Sun 2016")
  an <- aosd_run(mod, base, list(ana = 100), weeks = 12, delta = 24)
  add("biomarker", "Anakinra 12 weeks: total IL-18 still > 10x healthy (fraction of baseline)", an$IL18[nrow(an)], "persistently raised", 10 * 0.02, 1, "pred", "Weiss 2018; Priori 2014")
  add("biomarker", "Anakinra 12 weeks: ferritin (ng/mL) from 4000", an$FER[nrow(an)], "falls toward normal", 100, 1500, "pred", "Lequerre 2008; Vastert 2019")

  ## ---- MAS ----
  ms <- aosd_scenario(mod, "mas_gc", weeks = 10, delta = 6)
  mu <- aosd_run(mod, AOSD_PATIENTS$mas_risk, list(), weeks = 10, delta = 6)
  me <- aosd_scenario(mod, "mas_ema", weeks = 10, delta = 6)
  pk_at <- function(o, h) o[which.min(abs(o$time - h)), ]
  d9 <- pk_at(mu, 9 * 24)
  add("MAS", "Infection trigger (untreated): ferritin at MAS onset (ng/mL)", d9$FER, "15300 (MAS cohort)", 8000, 40000, "cal", "Brossard 2025; Ravelli 2016")
  add("MAS", "Infection trigger: 2016 MAS criteria met at day 9", d9$MAS16, "1", 1, 1, "cal", "Ravelli 2016")
  add("MAS", "Untreated MAS persists after trigger ends (H at week 8)", mu$H[which.min(abs(mu$week - 8))], "self-sustaining", 0.3, 1, "structural", "Schulert 2015 (feed-forward loop)")
  rem_t <- function(o, t0) {
    ok <- o$time > t0 & o$TMAX < 38 & o$FER < 0.2 * max(o$FER) & o$PLT >= 100 & o$FIB >= 1.5 & o$AST < 1.5 * 40
    if (any(ok)) (o$time[ok][1] - t0) / 24 else NA
  }
  rt <- rem_t(me, 14 * 24)
  add("MAS", "Emapalumab + GC: days to MAS remission", ifelse(is.na(rt), 99, rt), "median 25", 12, 40, "cal", "De Benedetti 2023")
  cx <- me$CX9[which.min(abs(me$time - 17 * 24))] / me$CX9[which.min(abs(me$time - 14 * 24))]
  add("MAS", "Emapalumab: CXCL9 at 72 h (fraction of pre-dose)", cx, "prompt fall (synthesis -98 %)", 0, 0.25, "pred", "De Benedetti 2023; Brossard 2025")
  rg <- rem_t(ms, 14 * 24)
  add("MAS", "GC pulse alone: days to MAS remission", ifelse(is.na(rg), 99, rg), "slower / incomplete than emapalumab", 20, 99, "pred", "Baldo 2025 (GC-refractory MAS)")

  ## ---- virtual trials ----
  ## background therapy runs in for PRE weeks so it is at steady state at randomisation;
  ## the study drug starts at PRE; visit times below are relative to randomisation
  PRE <- 8
  ## Enrolment: candidates are simulated and kept only if their (noisy) assessment
  ## at randomisation meets the trial inclusion criteria, which reproduces
  ## selection of refractory patients and regression to the mean.
  incl <- list(
    ruperto  = function(a) a$TMAX >= 38 & a$CRP > 30 & a$SJC >= 2,
    quartier = function(a) (a$TMAX >= 38 | a$CRP > 20) & a$SJC >= 1,
    consider = function(a) a$TJC >= 4 & a$SJC >= 4,
    kaneko   = function(a) (a$TMAX >= 38 | a$CRP >= 20) & a$SYS >= 2 & a$TJC >= 2,
    yokota   = function(a) a$CRP >= 20 & a$SJC >= 1,
    nordstrom = function(a) (a$TMAX >= 38 | a$CRP >= 20 | a$SJC >= 2))
  vt <- function(trial, reg, weeks, seed, bg = list(), n = n_vp, over = 3) {
    vp <- aosd_vpop(n * over, trial, seed)
    keymap <- c(pred = "pred", pred_taper = "pred", ana = "ana", ana_iv = "ana", can = "can",
                tcz = "tcz", tof = "tof", ema = "ema", mp_pulse = "mp")
    pre <- if (length(bg)) PRE else 0
    st <- list(); for (k in intersect(names(reg), names(keymap))) st[[keymap[[k]]]] <- pre * HPW
    full <- modifyList(bg, reg); if (length(st)) full$start <- st
    o <- aosd_trial(mod, vp, full, weeks + pre, obs_h = pre * HPW + c(0, (1:weeks) * HPW, 15 * 24))
    o$time <- o$time - pre * HPW
    b <- aosd_assess(o[o$time == 0, ], vp, seed + 1000)
    keep <- b$ID[incl[[trial]](b)][seq_len(n)]
    keep <- keep[!is.na(keep)]
    list(vp = vp[vp$ID %in% keep, ], o = o[o$ID %in% keep, ], base = b[b$ID %in% keep, ],
         frac_eligible = mean(incl[[trial]](b)))
  }
  at <- function(x, h, seed) {
    if (h == 0) return(x$base)
    s <- x$o[x$o$time == h, ]; aosd_assess(s, x$vp, seed) }

  # Ruperto 2012 trial 1: single canakinumab 4 mg/kg, adapted JIA ACR30 at day 15
  bg <- list(pred = 0.3 * 30)
  can <- vt("ruperto", list(can = 4, can_ii = 52), 3, 11, bg); pla <- vt("ruperto", list(), 3, 11, bg)
  r_c <- mean(jia_acr(at(can, 0, 1), at(can, 360, 2), 0.3)); r_p <- mean(jia_acr(at(pla, 0, 1), at(pla, 360, 2), 0.3))
  add("trial", "Ruperto 2012 (sJIA): canakinumab aACR30 day 15 (%)", 100 * r_c, "84 (36/43)", 70, 95, "cal", "Ruperto 2012")
  add("trial", "Ruperto 2012 (sJIA): placebo aACR30 day 15 (%)", 100 * r_p, "10 (4/41)", 0, 22, "cal", "Ruperto 2012")

  # Quartier 2011: anakinra 2 mg/kg (max 100) daily, month 1; ACR30 + no systemic signs + CRP -50 %
  qa <- function(x) { b <- at(x, 0, 3); v <- at(x, 4 * HPW, 4)
    jia_acr(b, v, 0.3) & v$CRP <= 0.5 * b$CRP }
  ana <- vt("quartier", list(ana = 2 * 30), 4, 12, bg); pla <- vt("quartier", list(), 4, 12, bg)
  add("trial", "Quartier 2011 (sJIA): anakinra responders month 1 (%)", 100 * mean(qa(ana)), "67 (8/12)", 45, 85, "cal", "Quartier 2011")
  add("trial", "Quartier 2011 (sJIA): placebo responders month 1 (%)", 100 * mean(qa(pla)), "8 (1/12)", 0, 25, "cal", "Quartier 2011")

  # CONSIDER: canakinumab 4 mg/kg q4w vs placebo, week 12, background GC <= 10 mg
  bg <- list(pred = 7.5)
  can <- vt("consider", list(can = 4), 12, 13, bg); pla <- vt("consider", list(), 12, 13, bg)
  for (lv in c(0.3, 0.5, 0.7)) {
    obs <- c("0.3" = "61 vs 20", "0.5" = "50 vs 6.7", "0.7" = "28 vs 0")[as.character(lv)]
    rc <- mean(acr_resp(at(can, 0, 5), at(can, 12 * HPW, 6), lv)); rp <- mean(acr_resp(at(pla, 0, 5), at(pla, 12 * HPW, 6), lv))
    rng <- list("0.3" = c(45, 78, 5, 35), "0.5" = c(33, 67, 0, 20), "0.7" = c(14, 45, 0, 12))[[as.character(lv)]]
    add("trial", sprintf("CONSIDER: canakinumab ACR%d week 12 (%%)", lv * 100), 100 * rc, strsplit(obs, " vs ")[[1]][1], rng[1], rng[2], "cal", "Kedor 2020")
    add("trial", sprintf("CONSIDER: placebo ACR%d week 12 (%%)", lv * 100), 100 * rp, strsplit(obs, " vs ")[[1]][2], rng[3], rng[4], "cal", "Kedor 2020")
  }
  dd <- function(x) { b <- at(x, 0, 5); v <- at(x, 12 * HPW, 6); mean(das28crp(b) - das28crp(v) > 1.2) }
  add("trial", "CONSIDER: canakinumab delta-DAS28 > 1.2 week 12 (%)", 100 * dd(can), "67 (12/18; DAS28-ESR)", 45, 85, "pred", "Kedor 2020")
  add("trial", "CONSIDER: placebo delta-DAS28 > 1.2 week 12 (%)", 100 * dd(pla), "41 (7/17; DAS28-ESR)", 15, 65, "pred", "Kedor 2020")

  # Kaneko 2018: tocilizumab 8 mg/kg q2w in GC-refractory AOSD, ACR50 at week 4
  bg <- list(pred = 25)
  tcz <- vt("kaneko", list(tcz = 8), 12, 14, bg); pla <- vt("kaneko", list(), 12, 14, bg)
  rk <- function(x) mean(acr_resp(at(x, 0, 7), at(x, 4 * HPW, 8), 0.5))
  add("trial", "Kaneko 2018: tocilizumab ACR50 week 4 (%)", 100 * rk(tcz), "61.5 (32-86)", 35, 86, "cal", "Kaneko 2018")
  add("trial", "Kaneko 2018: placebo ACR50 week 4 (%)", 100 * rk(pla), "30.8 (9-61)", 5, 61, "pred", "Kaneko 2018")
  ds <- function(x) mean(at(x, 12 * HPW, 9)$SYS - at(x, 0, 9)$SYS)
  add("trial", "Kaneko 2018: change in systemic feature score week 12, tocilizumab", ds(tcz), "-4.1 (LS mean)", -5.5, -2.5, "pred", "Kaneko 2018")
  add("trial", "Kaneko 2018: change in systemic feature score week 12, placebo", ds(pla), "-2.3 (LS mean)", -3.7, -0.5, "pred", "Kaneko 2018")

  # Yokota 2008: tocilizumab 8 mg/kg q2w x3 (open-label lead-in), ACR Pedi 30/50/70 at week 6
  ty <- vt("yokota", list(tcz = 8), 6, 15, list(pred = 0.3 * 30))
  b <- at(ty, 0, 11); v <- at(ty, 6 * HPW, 12)
  add("trial", "Yokota 2008 (sJIA): tocilizumab ACR Pedi 30 week 6 (%)", 100 * mean(jia_acr(b, v, 0.3)), "91", 78, 98, "pred", "Yokota 2008")
  add("trial", "Yokota 2008 (sJIA): tocilizumab ACR Pedi 70 week 6 (%)", 100 * mean(jia_acr(b, v, 0.7)), "68", 50, 85, "pred", "Yokota 2008")

  # Nordstrom 2012: anakinra 100 mg in AOSD on prednisolone >= 10 mg; remission at weeks 8 and 24
  na <- vt("nordstrom", list(ana = 100), 24, 16, list(pred = 12.5))
  remis <- function(h, s) { v <- at(na, h, s); mean(v$TMAX < 37.5 & v$CRP < 10 & v$SJC <= 1 & v$TJC <= 2) }
  add("trial", "Nordstrom 2012: anakinra remission week 8 (%)", 100 * remis(8 * HPW, 17), "58 (7/12)", 30, 80, "pred", "Nordstrom 2012")
  add("trial", "Nordstrom 2012: anakinra remission week 24 (%)", 100 * remis(24 * HPW, 18), "50 (6/12)", 25, 75, "pred", "Nordstrom 2012")

  # Glucocorticoid dependence: 1 mg/kg/day for 4 weeks, tapered to 7.5 mg; flare during taper by week 26
  gv <- aosd_vpop(n_vp, "gc", 19)
  go <- aosd_trial(mod, gv, list(pred_taper = list(start = 70, full = 4, step = 0.25, floor = 7.5)), 26,
                   obs_h = seq(0, 26 * HPW, by = 24))
  resp4 <- tapply(go$TMAX[go$time == 4 * HPW] < 37.5 & go$CRP[go$time == 4 * HPW] < 10, go$ID[go$time == 4 * HPW], all)
  flare <- tapply(seq_len(nrow(go)), go$ID, function(i) {
    x <- go[i, ]; x <- x[x$time > 6 * HPW, ]; any(x$TMAX >= 38 | x$CRP > 30) })
  add("trial", "Prednisolone 1 mg/kg: systemic response at week 4 (%)", 100 * mean(resp4), "~60-70 initial GC response", 55, 85, "cal", "Gerfaud-Valentin 2014; Fautrel 2024")
  add("trial", "Prednisolone taper: flare by week 26 among week-4 responders (%) (GC dependence)", 100 * mean(flare[resp4]), "45 (23/51 GC-dependent)", 30, 65, "cal", "Gerfaud-Valentin 2014")

  # ter Haar 2019 / Vastert: first-line anakinra monotherapy in new-onset sJIA; median days to inactive disease
  th <- aosd_vpop(n_vp, "tth", 21)
  to <- aosd_trial(mod, th, list(ana = 2 * 30), 12, obs_h = seq(0, 12 * HPW, by = 24))
  ttin <- tapply(seq_len(nrow(to)), to$ID, function(i) { x <- to[i, ]
    ok <- x$TMAX < 37.5 & x$CRP < 10 & x$SJC < 0.5 & x$RASHON == 0; if (any(ok)) x$time[ok][1] / 24 else Inf })
  add("trial", "ter Haar 2019 (sJIA): anakinra monotherapy, median days to inactive disease (non-achievers = Inf)", median(ttin), "33", 18, 50, "pred", "ter Haar 2019")
  add("trial", "ter Haar 2019 (sJIA): inactive disease by week 12 (%)", 100 * mean(is.finite(ttin)), ">=50 (median 33 d)", 50, 95, "pred", "ter Haar 2019")

  res <- do.call(rbind, R)
  if (write) write.csv(res, file, row.names = FALSE)
  if (verbose) {
    cat(sprintf("\nAOSD v2 calibration: %d / %d targets within range\n", sum(res$within), nrow(res)))
    print(res[, c("group", "target", "model", "observed", "within", "use")], row.names = FALSE, right = FALSE)
  }
  invisible(res)
}

## ---------------------------------------------------------------------------
## Script entry point: Rscript aosd_mrgsolve_model.R
## ---------------------------------------------------------------------------
if (sys.nframe() == 0L && !interactive()) {
  options(width = 200)
  mod <- aosd_load()
  cat("Scenario summary (12 weeks):\n")
  print(aosd_scenario_summary(mod, weeks = 12), row.names = FALSE)
  aosd_validate(mod)
}
