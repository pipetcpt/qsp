# =============================================================================
# Acute Myeloid Leukemia (AML) — QSP model, version 2.0
# =============================================================================
# File    : aml_mrgsolve_model.R
# Version : 2.0 (validation rewrite, 2026-12-10; v1.0/“2.0” header of 2026-06-23
#           did not compile — see aml_validation_report.md)
# Time    : DAYS everywhere. PK constants are entered per hour (as published)
#           and multiplied by 24 inside $MAIN.
# Amounts : mg. Volumes: L. Plasma concentrations in the state equations are
#           mg/L (= µg/mL); outputs are converted to the units the literature
#           reports (ng/mL, µM, µg/mL).
# Cells   : "marrow units" — 1 = the nucleated cell mass of a normal marrow
#           (~1e12 cells). One leukaemic cell = 1e-12 marrow units.
#
# Structure (35 ODE states)
#   PK (20): venetoclax (depot, central, peripheral), azacitidine (depot,
#            central) + DNMT1 activity, cytarabine (central) + intracellular
#            ara-CTP, daunorubicin (central, peripheral), gilteritinib (depot,
#            central, peripheral), enasidenib (depot, central) + plasma 2-HG,
#            ATRA (depot, central) + CYP26 auto-induction, arsenic trioxide.
#   Disease (5): two competing leukaemic clones (S = drug-sensitive dominant
#            clone, R = resistant subclone), each a self-renewing
#            stem/progenitor pool L and a non-self-renewing blast pool B,
#            sharing one marrow niche with normal haematopoiesis N
#            (Stiehl & Marciniak-Czochra self-renewal competition), plus
#            circulating leukaemia-derived differentiated cells (Dleuk).
#   Host (11): normal stem/progenitor mass N; Friberg neutrophil chain
#            (proliferating, 3 transits, blood); platelet chain (proliferating,
#            2 transits — blood platelets are the last transit outflow pool);
#            haemoglobin.
#
#   Niche signal  s = 1 / (1 + ks * X),  X = N + L_S + B_S + L_R + B_R
#   Normal        dN/dt = pN N (2 aN s − 1) − kill_N N
#   Clone j       dL/dt = pL L (2 a_j s − 1)·ext(L) − kill_L L
#                 dB/dt = 2 pL (1 − a_j s) L − (lamB + kill_B + kdiff) B
#   With ks = 2 aN − 1 the healthy state (N = 1, no leukaemia, no drug) is an
#   exact steady state; a clone with a_j > aN invades and displaces N.
#
# Calibration targets (aml_validate(), written to aml_calibration.csv):
#   PK  — venetoclax label (Cmax 2.1 µg/mL, AUC24 32.8 µg·h/mL, t½ 26 h);
#         posaconazole DDI (Agarwal 2017: Cmax ×7.1, AUC ×8.8);
#         azacitidine SC (Marcucci 2005: F 0.89, t½ SC 0.69 h, IV 0.36 h);
#         gilteritinib label (Css Cmax 374 ng/mL, t½ 113 h);
#         enasidenib label (Css Cmax 13.1 µg/mL, AUC 299 µg·h/mL, t½ 137 h);
#         ara-CTP saturation (Plunkett 1987); ATRA auto-induction (Muindi 1992).
#   Trials — Löwenberg 2009 (cycle-1 CR 35 vs 52 % for daunorubicin 45 vs 90);
#         Fernandez 2009 / E1900 (CR 57.3 vs 70.6 %); VIALE-A (CR 17.9/36.7 %,
#         CR+CRi 28.3/66.4 %); VIALE-C (CR+CRi 13/48 %); Konopleva 2016
#         (venetoclax monotherapy ORR 19 %); ADMIRAL (gilteritinib CR/CRh 34 %,
#         CR 21 %); Stein 2017 (enasidenib ORR 40.3 %, CR 19.3 %, slow
#         differentiation response); Lo-Coco 2013 (ATRA + ATO CR 100 %).
# Parameters marked ASSUMED are not measured; they were tuned to the trial
# endpoints above, not to individual patient data.
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

aml_code <- '
[PROB]
AML QSP model v2.0 — time in days, see header of aml_mrgsolve_model.R

[PARAM]
// ---------------- patient ----------------
BSA = 1.8          // m2
WT  = 70           // kg

// ---------------- venetoclax (oral, 2-cmt; label/popPK) ----------------
VEN_KA  = 0.13     // 1/h   absorption (Tmax ~6 h)
VEN_CL  = 12.2     // L/h   CL/F (400 mg: AUC24 32.8 ug*h/mL, label)
VEN_V2  = 150      // L     Vc/F
VEN_Q   = 9.0      // L/h   Q/F
VEN_V3  = 220      // L     Vp/F  (terminal t1/2 ~26 h)
CYP3A_FOLD = 1     // fold reduction of CL/F by a strong CYP3A inhibitor (posaconazole 8.8)
VEN_F_INH  = 1     // fold increase of F by the inhibitor (Cmax/AUC ratio from Agarwal 2017)

// ---------------- azacitidine (SC, 1-cmt; Marcucci 2005) ----------------
AZA_KA  = 1.8      // 1/h   SC absorption (apparent SC t1/2 0.69 h)
AZA_CL  = 147      // L/h
AZA_V   = 76       // L     (IV t1/2 0.36 h)
AZA_F   = 0.89
DNMT_KREC = 0.1   // 1/day recovery of DNMT1 activity (cell turnover)      ASSUMED
DNMT_KINC = 4    // L/mg/day incorporation-driven DNMT1 trapping         ASSUMED

// ---------------- cytarabine + intracellular ara-CTP ----------------
ARAC_CL = 170      // L/h   (CI 100-200 mg/m2/day -> Css 0.1-0.4 uM)
ARAC_V  = 40       // L
TP_VMAX = 115      // uM/h  ara-CTP formation capacity                       ASSUMED
TP_KM   = 3.0      // uM    plasma ara-C for half-maximal ara-CTP formation (Plunkett 1987: saturation ~10 uM)
TP_KEL  = 0.198    // 1/h   ara-CTP elimination (t1/2 3.5 h)

// ---------------- daunorubicin (IV, 2-cmt) ----------------
DNR_CL  = 84       // L/h
DNR_V1  = 40       // L
DNR_Q   = 120      // L/h
DNR_V2  = 1700     // L     (terminal t1/2 ~18 h)

// ---------------- gilteritinib (oral, 2-cmt; label) ----------------
GIL_KA  = 0.30     // 1/h
GIL_CL  = 15.6     // L/h   CL/F
GIL_V2  = 700      // L
GIL_Q   = 30       // L/h
GIL_V3  = 1600     // L     (terminal t1/2 ~110 h)

// ---------------- enasidenib (oral, 1-cmt; label exposure) ----------------
ENA_KA  = 0.30     // 1/h
ENA_CL  = 0.334    // L/h   CL/F = 100 mg / AUC24,ss 299 ug*h/mL
ENA_V   = 55.8     // L     V/F (t1/2 ~116 h)

// ---------------- ATRA (oral, 1-cmt + CYP26 auto-induction) ----------------
ATRA_KA  = 1.0     // 1/h
ATRA_CL  = 40      // L/h   day-1 CL/F
ATRA_V   = 46      // L     (t1/2 0.8 h)
IND_MAX  = 6     // max fold increase of CL above baseline (Muindi 1992)   ASSUMED
IND_EC50 = 0.01    // mg/L ATRA for half-max induction                       ASSUMED
IND_K    = 0.08    // 1/day induction turnover                               ASSUMED

// ---------------- arsenic trioxide (IV, 1-cmt) ----------------
ATO_CL  = 40       // L/h
ATO_V   = 600      // L     (t1/2 ~10 h)

// ---------------- haematopoiesis ----------------
aN    = 0.70       // self-renewal probability, normal stem/progenitors      ASSUMED
pN    = 0.45       // 1/day proliferation of normal stem/progenitors        ASSUMED
ANC0  = 3.5        // 1e9/L
PLT0  = 220        // 1e9/L
HB0   = 14.0       // g/dL
MTT_N = 5.6        // day  neutrophil mean transit time (Friberg 2002 ~125 h)
MTT_P = 6        // day  platelet transit                                  ASSUMED (literature 7-10)
GAM_N = 0.17       // Friberg feedback exponent
GAM_P = 0.25
K_RBC = 0.0083     // 1/day RBC loss (lifespan 120 day)
RES   = 1.0        // marrow reserve: scales normal blood-cell output (older/MDS-background marrow < 1) ASSUMED

// ---------------- leukaemia ----------------
aL    = 0.87       // self-renewal probability of leukaemic stem/progenitors ASSUMED
pL    = 0.1       // 1/day proliferation of leukaemic stem/progenitors     ASSUMED
lamB  = 0.02       // 1/day net loss of non-self-renewing blasts             ASSUMED
LMIN  = 1e-12      // one leukaemic cell (extinction scale)
kDL   = 0.7        // 1/day clearance of leukaemia-derived mature cells
yDL   = 60         // 1e9/L blood per marrow unit/day of differentiated output ASSUMED
KSUP  = 3.0        // suppression of normal progenitor output per marrow unit of leukaemia (cytokine/exosome-mediated) ASSUMED
DS_THR = 5        // 1e9/L leukaemia-derived mature cells flagged as differentiation-syndrome risk ASSUMED
cWBC  = 20         // 1e9/L circulating blasts per marrow unit of blasts       ASSUMED

// patient sensitivities (1 = typical); clone R multipliers
sC = 1   // cytotoxic chemotherapy (cytarabine, anthracycline)
sV = 1   // BCL-2 dependence (venetoclax)
sH = 1   // epigenetic differentiation capacity (azacitidine, IDH2 inhibition)
rC = 0.1  // R clone relative chemo sensitivity
rV = 0.10  // R clone relative venetoclax sensitivity
rH = 0.30  // R clone relative HMA sensitivity
FLT3 = 0   // 1 = dominant clone FLT3-mutated (R clone FLT3 if FLT3_R = 1)
FLT3_R = 0
IDH2 = 0   // 1 = IDH2-mutated (both clones)
APL  = 0   // 1 = PML-RARA (both clones)

// ---------------- drug effects ----------------
// cytarabine (ara-CTP)
TP_EC50   = 40     // uM                                                       ASSUMED
KARA_B    = 6   // 1/day max kill of blasts                                 ASSUMED
FCYC_L    = 0.8   // relative cycling of leukaemic stem/progenitors vs blasts ASSUMED
KARA_N    = 1.0   // 1/day max kill of normal stem/progenitors                ASSUMED
KARA_P    = 10    // 1/day max kill of proliferating neutrophil/platelet precursors ASSUMED
// daunorubicin
DNR_EC50  = 0.5  // mg/L                                                     ASSUMED
KDNR_B    = 60   // 1/day max kill                                           ASSUMED
KDNR_N    = 1.1
KDNR_P    = 11
// venetoclax (total plasma)
VEN_EC50  = 0.9    // ug/mL                                                    ASSUMED
VEN_HILL  = 1.5
KVEN      = 0.08   // 1/day max apoptosis rate                                 ASSUMED
SYN_HMA   = 2.0    // potentiation of venetoclax by HMA (MCL-1/OXPHOS)          ASSUMED
SYN_ARA   = 3    // potentiation by ara-CTP (LDAC)                            ASSUMED
KVEN_P    = 0.3   // 1/day neutrophil-precursor apoptosis                     ASSUMED
// HMA
KHMA      = 0.035  // 1/day cytotoxicity at full DNMT1 depletion               ASSUMED
THETA_HMA = 0.9  // fractional reduction of leukaemic self-renewal           ASSUMED
KHMA_P    = 0.25   // 1/day precursor toxicity                                 ASSUMED
// gilteritinib (FLT3-mutant cells only)
GIL_IC50  = 0.025  // mg/L (25 ng/mL; >90 % pFLT3 inhibition at >=80 mg/day)   ASSUMED
KGIL      = 0.045   // 1/day apoptosis at full inhibition                       ASSUMED
THETA_GIL = 0.035  // reduction of self-renewal (FLT3 signalling)              ASSUMED
// enasidenib / 2-HG (IDH2-mutant cells only)
HG0       = 100    // ng/mL normal plasma 2-HG
HG_L      = 2500   // ng/mL per marrow unit of IDH2-mutant leukaemia           ASSUMED
K_HG      = 1.5    // 1/day 2-HG turnover                                       ASSUMED
ENA_IC50  = 0.5    // mg/L enasidenib for half-max 2-HG suppression            ASSUMED
ENA_IMAX  = 0.92
THETA_IDH = 0.06  // fractional self-renewal reduction at full 2-HG removal    ASSUMED
KDIFF_IDH = 0.1   // 1/day forced blast maturation at full 2-HG removal        ASSUMED
// ATRA / ATO (PML-RARA cells only)
ATRA_EC50 = 0.03   // mg/L                                                      ASSUMED
THETA_ATRA= 0.6   // self-renewal reduction                                    ASSUMED
KDIFF_ATRA= 0.25   // 1/day forced maturation of APL blasts                     ASSUMED
FDIFF_L   = 0.3    // forced maturation of stem/progenitors relative to blasts   ASSUMED
ATO_EC50  = 0.005  // mg/L                                                      ASSUMED
KATO      = 0.12   // 1/day PML-RARA degradation-driven loss of APL stem cells  ASSUMED
KATO_B    = 0.1   // 1/day apoptosis of APL blasts                             ASSUMED

[INIT]
// healthy steady state (numbers must match ANC0, PLT0, HB0, HG0 if those are changed)
VEN_GUT = 0, VEN_C = 0, VEN_P = 0, AZA_SC = 0, AZA_C = 0, DNMT = 1
ARAC_C = 0, ARACTP = 0, DNR_C = 0, DNR_P = 0, GIL_GUT = 0, GIL_C = 0, GIL_P = 0
ENA_GUT = 0, ENA_C = 0, HG2 = 100, ATRA_GUT = 0, ATRA_C = 0, CYP26 = 0, ATO_C = 0
L_S = 0, B_S = 0, L_R = 0, B_R = 0, DLEUK = 0
N = 1, PRO_N = 3.5, T1_N = 3.5, T2_N = 3.5, T3_N = 3.5, ANC_N = 3.5
PRO_P = 220, T1_P = 220, PLT = 220, HB = 14

[GLOBAL]
double ks, ktrN, ktrP, kaV, clV, qV, kaA, clA, clC, clD, qD, kaG, clG, qG, kaE, clE, kaR, clR, clO;

[MAIN]
ks   = 2.0*aN - 1.0;
ktrN = 5.0/MTT_N;      // 5 compartments in series (PRO, T1-T3, ANC)
ktrP = 3.0/MTT_P;      // PRO, T1, PLT
// per-hour to per-day
kaV = VEN_KA*24.0, clV = VEN_CL*24.0/CYP3A_FOLD, qV = VEN_Q*24.0;
kaA = AZA_KA*24.0, clA = AZA_CL*24.0;
clC = ARAC_CL*24.0;
clD = DNR_CL*24.0, qD = DNR_Q*24.0;
kaG = GIL_KA*24.0, clG = GIL_CL*24.0, qG = GIL_Q*24.0;
kaE = ENA_KA*24.0, clE = ENA_CL*24.0;
kaR = ATRA_KA*24.0, clR = ATRA_CL*24.0;
clO = ATO_CL*24.0;
F_VEN_GUT = VEN_F_INH;
F_AZA_SC  = AZA_F;

[ODE]
// ===================== PK =====================
double Cven = VEN_C/VEN_V2;                       // mg/L
dxdt_VEN_GUT = -kaV*VEN_GUT;
dxdt_VEN_C   =  kaV*VEN_GUT - clV*Cven - qV*Cven + qV*VEN_P/VEN_V3;
dxdt_VEN_P   =  qV*Cven - qV*VEN_P/VEN_V3;

double Caza = AZA_C/AZA_V;                         // mg/L
dxdt_AZA_SC = -kaA*AZA_SC;
dxdt_AZA_C  =  kaA*AZA_SC - clA*Caza;
dxdt_DNMT   =  DNMT_KREC*(1.0 - DNMT) - DNMT_KINC*Caza*DNMT;

double Carac  = ARAC_C/ARAC_V;                     // mg/L
double CaracM = Carac/243.2*1000.0;                // uM
dxdt_ARAC_C  = -clC*Carac;
dxdt_ARACTP  = 24.0*(TP_VMAX*CaracM/(TP_KM + CaracM) - TP_KEL*ARACTP);

double Cdnr = DNR_C/DNR_V1;
dxdt_DNR_C = -clD*Cdnr - qD*Cdnr + qD*DNR_P/DNR_V2;
dxdt_DNR_P =  qD*Cdnr - qD*DNR_P/DNR_V2;

double Cgil = GIL_C/GIL_V2;
dxdt_GIL_GUT = -kaG*GIL_GUT;
dxdt_GIL_C   =  kaG*GIL_GUT - clG*Cgil - qG*Cgil + qG*GIL_P/GIL_V3;
dxdt_GIL_P   =  qG*Cgil - qG*GIL_P/GIL_V3;

double Cena = ENA_C/ENA_V;
dxdt_ENA_GUT = -kaE*ENA_GUT;
dxdt_ENA_C   =  kaE*ENA_GUT - clE*Cena;

double Catra = ATRA_C/ATRA_V;
dxdt_ATRA_GUT = -kaR*ATRA_GUT;
dxdt_ATRA_C   =  kaR*ATRA_GUT - clR*(1.0 + CYP26)*Catra;
dxdt_CYP26    =  IND_K*(IND_MAX*Catra/(IND_EC50 + Catra) - CYP26);

double Cato = ATO_C/ATO_V;
dxdt_ATO_C = -clO*Cato;

// ===================== drug effects =====================
double Eara = ARACTP/(TP_EC50 + ARACTP);
double Ednr = Cdnr/(DNR_EC50 + Cdnr);
double Ehma = 1.0 - DNMT;
double Ev0  = pow(Cven, VEN_HILL)/(pow(VEN_EC50, VEN_HILL) + pow(Cven, VEN_HILL));
double Ev   = Ev0*(1.0 + SYN_HMA*Ehma + SYN_ARA*Eara);
double Egil = Cgil/(GIL_IC50 + Cgil);
double Eena = ENA_IMAX*Cena/(ENA_IC50 + Cena);
double Eatra= Catra/(ATRA_EC50 + Catra);
double Eato = Cato/(ATO_EC50 + Cato);

// 2-HG (IDH2-mutant leukaemic mass drives plasma 2-HG)
double Lk_all = L_S + B_S + L_R + B_R;
dxdt_HG2 = K_HG*(HG0 + IDH2*HG_L*Lk_all*(1.0 - Eena) - HG2);
double relHG = 0.0;
if(IDH2 > 0.5) relHG = 1.0 - Eena;               // fraction of mutant 2-HG output left
double Didh = IDH2*(1.0 - relHG);                 // differentiation pressure from 2-HG removal

// ===================== marrow niche =====================
double X   = N + Lk_all;
double s   = 1.0/(1.0 + ks*X);

// self-renewal of each clone
double redS = THETA_HMA*sH*Ehma + THETA_GIL*FLT3*Egil + THETA_IDH*sH*Didh + THETA_ATRA*sH*APL*Eatra;
double redR = THETA_HMA*sH*rH*Ehma + THETA_GIL*FLT3_R*Egil + THETA_IDH*sH*rH*Didh + THETA_ATRA*sH*APL*Eatra;
double aS = aL*(1.0 - redS);
double aR = aL*(1.0 - redR);

// kill rates (1/day)
double chemoB  = KARA_B*Eara + KDNR_B*Ednr;
double killB_S = sC*chemoB    + sV*KVEN*Ev    + sH*KHMA*Ehma    + KGIL*FLT3*Egil   + APL*KATO_B*Eato;
double killB_R = sC*rC*chemoB + sV*rV*KVEN*Ev + sH*rH*KHMA*Ehma + KGIL*FLT3_R*Egil + APL*KATO_B*Eato;
double killL_S = sC*FCYC_L*chemoB    + sV*KVEN*Ev    + sH*KHMA*Ehma    + KGIL*FLT3*Egil   + APL*KATO*Eato;
double killL_R = sC*rC*FCYC_L*chemoB + sV*rV*KVEN*Ev + sH*rH*KHMA*Ehma + KGIL*FLT3_R*Egil + APL*KATO*Eato;
double kdiff0  = KDIFF_IDH*Didh + KDIFF_ATRA*APL*Eatra;   // forced maturation pressure
double kdiffS  = sH*kdiff0;
double kdiffR  = sH*rH*kdiff0;

double extS = L_S/(L_S + LMIN);
double extR = L_R/(L_R + LMIN);
double grS  = pL*(2.0*aS*s - 1.0);
double grR  = pL*(2.0*aR*s - 1.0);
if(grS > 0.0) grS = grS*extS;                    // a clone below ~1 cell cannot regrow
if(grR > 0.0) grR = grR*extR;

dxdt_L_S = grS*L_S - (killL_S + FDIFF_L*kdiffS)*L_S;
dxdt_B_S = 2.0*pL*(1.0 - aS*s)*L_S - (lamB + killB_S + kdiffS)*B_S;
dxdt_L_R = grR*L_R - (killL_R + FDIFF_L*kdiffR)*L_R;
dxdt_B_R = 2.0*pL*(1.0 - aR*s)*L_R - (lamB + killB_R + kdiffR)*B_R;
dxdt_DLEUK = yDL*(kdiffS*B_S + kdiffR*B_R) - kDL*DLEUK;

// normal haematopoiesis
double killN = KARA_N*Eara + KDNR_N*Ednr;
dxdt_N = pN*N*(2.0*aN*s - 1.0) - killN*N;

double sup   = 1.0/(1.0 + KSUP*Lk_all);         // leukaemia-mediated suppression of normal output
double killP = KARA_P*Eara + KDNR_P*Ednr + KHMA_P*Ehma + KVEN_P*Ev0;
double ANCs  = ANC_N > 0.01 ? ANC_N : 0.01;
double FBN   = pow(ANC0/ANCs, GAM_N);
dxdt_PRO_N = ktrN*ANC0*RES*N*sup*FBN - (ktrN + killP)*PRO_N;
dxdt_T1_N  = ktrN*(PRO_N - T1_N);
dxdt_T2_N  = ktrN*(T1_N - T2_N);
dxdt_T3_N  = ktrN*(T2_N - T3_N);
dxdt_ANC_N = ktrN*(T3_N - ANC_N);

double PLTs = PLT > 1.0 ? PLT : 1.0;
double FBP  = pow(PLT0/PLTs, GAM_P);
dxdt_PRO_P = ktrP*PLT0*RES*N*sup*FBP - (ktrP + killP)*PRO_P;
dxdt_T1_P  = ktrP*(PRO_P - T1_P);
dxdt_PLT   = ktrP*(T1_P - PLT);

double HBs = HB > 3.0 ? HB : 3.0;
dxdt_HB = K_RBC*HB0*sqrt(RES)*N*sup*pow(HB0/HBs, 0.5) - K_RBC*HB;

[TABLE]
double Lk   = L_S + B_S + L_R + B_R;
double BLAST = 100.0*Lk/(N + Lk);                     // marrow blast % (leukaemic share of nucleated marrow)
double MRD  = Lk/(N + Lk);                            // leukaemic fraction (flow MRD scale)
double logMRD = log10(MRD + 1e-12);
double ANC  = ANC_N + DLEUK;                          // differentiated leukaemic cells are counted as neutrophils
double WBC  = ANC + 1.5 + cWBC*(B_S + B_R);
double FRAC_R = Lk > 0 ? (L_R + B_R)/Lk : 0.0;
double VEN_ugmL = VEN_C/VEN_V2;
double AZA_ngmL = 1000.0*AZA_C/AZA_V;
double ARAC_uM  = ARAC_C/ARAC_V/243.2*1000.0;
double DNR_ngmL = 1000.0*DNR_C/DNR_V1;
double GIL_ngmL = 1000.0*GIL_C/GIL_V2;
double ENA_ugmL = ENA_C/ENA_V;
double ATRA_ngmL= 1000.0*ATRA_C/ATRA_V;
double ATO_ngmL = 1000.0*ATO_C/ATO_V;
double FLT3_INH = 100.0*(GIL_C/GIL_V2)/(GIL_IC50 + GIL_C/GIL_V2);
double HMA_EFF  = 100.0*(1.0 - DNMT);
double CR   = (BLAST < 5.0 && ANC >= 1.0 && PLT >= 100.0) ? 1.0 : 0.0;
double CRh  = (BLAST < 5.0 && ANC >= 0.5 && PLT >= 50.0) ? 1.0 : 0.0;
double CRc  = (BLAST < 5.0) ? 1.0 : 0.0;          // CR + CRi (+ MLFS): marrow criterion
double DS   = (DLEUK > DS_THR) ? 1.0 : 0.0;   // differentiation-syndrome risk flag: leukocytosis of leukaemia-derived mature cells

[CAPTURE]
BLAST MRD logMRD ANC WBC FRAC_R
VEN_ugmL AZA_ngmL ARAC_uM DNR_ngmL GIL_ngmL ENA_ugmL ATRA_ngmL ATO_ngmL
FLT3_INH HMA_EFF CR CRh CRc DS
'

aml_dir <- local({
  f <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NULL)
  if (is.null(f)) getwd() else dirname(f)
})

aml_load <- function(cache = file.path(tempdir(), "aml_mrg")) {
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  mcode_cache("aml_qsp_v2", aml_code, project = cache, quiet = TRUE)
}

# -----------------------------------------------------------------------------
# Dosing helpers (time in days; doses in mg)
# -----------------------------------------------------------------------------
ev_days <- function(days, amt, cmt, dur = 0, ii = NULL) {
  days <- as.numeric(days)
  if (!length(days) || all(amt == 0)) return(NULL)
  if (dur > 0) ev(time = days, amt = amt, cmt = cmt, rate = amt / dur)
  else ev(time = days, amt = amt, cmt = cmt)
}
ev_bind <- function(...) {
  l <- Filter(Negate(is.null), list(...))
  if (!length(l)) return(NULL)
  Reduce(`+`, l)
}

# venetoclax: ramp-up in cycle 1 (100/200/400 mg; LDAC regimen ramps to 600),
# 28 days in cycle 1, `ven_days` per later cycle (label allows shortening for count recovery)
dose_ven <- function(ncyc, target = 400, ven_days = 28, cyc_len = 28, ven_days_c1 = 28,
                     start = 0) {
  out <- list()
  for (c in seq_len(ncyc)) {
    t0 <- start + (c - 1) * cyc_len
    nd <- if (c == 1) ven_days_c1 else ven_days
    d  <- t0 + 0:(nd - 1)
    a  <- rep(target, nd)
    if (c == 1) {
      ramp <- if (target >= 600) c(100, 200, 400) else if (target >= 400) c(100, 200) else numeric(0)
      if (length(ramp)) a[seq_along(ramp)] <- ramp
    }
    out[[c]] <- data.frame(time = d, amt = a)
  }
  df <- bind_rows(out)
  ev(time = df$time, amt = df$amt, cmt = "VEN_GUT")
}
dose_aza <- function(ncyc, bsa = 1.8, cyc_len = 28, start = 0)
  ev_days(as.vector(outer(0:6, start + (seq_len(ncyc) - 1) * cyc_len, `+`)), 75 * bsa, "AZA_SC")
dose_ldac <- function(ncyc, cyc_len = 28, start = 0)             # 20 mg SC BID d1-10
  ev_days(as.vector(outer(seq(0, 9.5, 0.5), start + (seq_len(ncyc) - 1) * cyc_len, `+`)), 20, "ARAC_C")
dose_73 <- function(ara_mgm2 = 100, dnr_mgm2 = 60, bsa = 1.8, start = 0) {
  ev_bind(ev_days(start, ara_mgm2 * bsa * 7, "ARAC_C", dur = 7),          # 7-day continuous infusion
          ev_days(start + 0:2, dnr_mgm2 * bsa, "DNR_C", dur = 0.5 / 24))  # 30-min infusions d1-3
}
dose_hidac <- function(g_m2 = 3, bsa = 1.8, start = 0)                  # q12h d1,3,5, 3-h infusions
  ev_days(start + c(0, 0.5, 2, 2.5, 4, 4.5), g_m2 * 1000 * bsa, "ARAC_C", dur = 3 / 24)
dose_daily <- function(cmt, amt, ndays, start = 0, every = 1)
  ev_days(start + seq(0, ndays - 1, by = every), amt, cmt)
dose_apl <- function(bsa = 1.8, wt = 70) {
  # APL0406 (Lo-Coco 2013): ATRA 45 mg/m2/day (two doses) until CR (max 60 d),
  # ATO 0.15 mg/kg/day until CR; consolidation ATO 5 d/wk 4 wk on 4 off x4,
  # ATRA 2 wk on 2 off x7. Here induction 60 days + consolidation to day 238.
  atra_ind <- seq(0, 59.5, 0.5)
  ato_ind  <- 0:59
  cons0 <- 60 + 14
  ato_con  <- unlist(lapply(0:3, function(k) cons0 + k * 56 + as.vector(outer(0:4, 7 * 0:3, `+`))))
  atra_con <- unlist(lapply(0:6, function(k) cons0 + k * 28 + seq(0, 13.5, 0.5)))
  ev_bind(ev_days(c(atra_ind, atra_con), 22.5 * bsa, "ATRA_GUT"),
          ev_days(c(ato_ind, ato_con), 0.15 * wt, "ATO_C", dur = 2 / 24))
}

# -----------------------------------------------------------------------------
# Regimens. Each returns list(ev, end, assess = days at which response is read)
# -----------------------------------------------------------------------------
aml_regimens <- c(
  none          = "No treatment (natural history)",
  ia_45         = "7+3: cytarabine 200 CI + daunorubicin 45 (Löwenberg 2009)",
  ia_90         = "7+3: cytarabine 200 CI + daunorubicin 90 (Löwenberg 2009)",
  ia_e1900_45   = "7+3: cytarabine 100 CI + daunorubicin 45, ±re-induction (E1900)",
  ia_e1900_90   = "7+3: cytarabine 100 CI + daunorubicin 90, ±re-induction (E1900)",
  aza           = "Azacitidine 75 mg/m2 d1-7 q28d (VIALE-A control)",
  ven_aza       = "Venetoclax 400 + azacitidine (VIALE-A)",
  ldac          = "Low-dose cytarabine 20 mg BID d1-10 (VIALE-C control)",
  ven_ldac      = "Venetoclax 600 + LDAC (VIALE-C)",
  ven_mono      = "Venetoclax 800 mg monotherapy (Konopleva 2016)",
  ven_aza_posa  = "Venetoclax 70 mg + posaconazole + azacitidine (label DDI)",
  ven_aza_posa_full = "Venetoclax 400 mg + posaconazole, no dose cut (DDI error)",
  gilt          = "Gilteritinib 120 mg/day (ADMIRAL)",
  hidac         = "High-dose cytarabine 3 g/m2 salvage (ADMIRAL chemo-like)",
  enasidenib    = "Enasidenib 100 mg/day (IDH2, Stein 2017)",
  atra_ato      = "ATRA + arsenic trioxide (APL0406)",
  atra_mono     = "ATRA monotherapy (APL, historical)"
)

aml_regimen <- function(reg, ncyc = 6, bsa = 1.8, wt = 70) {
  cy <- 28
  switch(reg,
    none        = list(ev = NULL, end = 120, assess = c(28, 56)),
    ia_45       = list(ev = dose_73(200, 45, bsa), end = 60, assess = seq(21, 49, 1)),
    ia_90       = list(ev = dose_73(200, 90, bsa), end = 60, assess = seq(21, 49, 1)),
    ia_e1900_45 = list(ev = dose_73(100, 45, bsa), end = 100, assess = seq(21, 90, 1), reinduce = TRUE),
    ia_e1900_90 = list(ev = dose_73(100, 90, bsa), end = 100, assess = seq(21, 90, 1), reinduce = TRUE),
    aza         = list(ev = dose_aza(ncyc, bsa), end = ncyc * cy, assess = cy * seq_len(ncyc)),
    ven_aza     = list(ev = ev_bind(dose_ven(ncyc, 400, ven_days = 21), dose_aza(ncyc, bsa)),
                       end = ncyc * cy, assess = cy * seq_len(ncyc)),
    ldac        = list(ev = dose_ldac(ncyc), end = ncyc * cy, assess = cy * seq_len(ncyc)),
    ven_ldac    = list(ev = ev_bind(dose_ven(ncyc, 600, ven_days = 21), dose_ldac(ncyc)),
                       end = ncyc * cy, assess = cy * seq_len(ncyc)),
    ven_mono    = list(ev = dose_ven(ncyc, 800, ven_days = 28), end = ncyc * cy, assess = cy * seq_len(ncyc)),
    ven_aza_posa= list(ev = ev_bind(dose_ven(ncyc, 70, ven_days = 21), dose_aza(ncyc, bsa)),
                       end = ncyc * cy, assess = cy * seq_len(ncyc), posa = TRUE),
    ven_aza_posa_full = list(ev = ev_bind(dose_ven(ncyc, 400, ven_days = 21), dose_aza(ncyc, bsa)),
                       end = ncyc * cy, assess = cy * seq_len(ncyc), posa = TRUE),
    gilt        = list(ev = dose_daily("GIL_GUT", 120, ncyc * cy), end = ncyc * cy, assess = cy * seq_len(ncyc)),
    hidac       = list(ev = dose_hidac(3, bsa), end = 56, assess = seq(21, 56, 1)),
    enasidenib  = list(ev = dose_daily("ENA_GUT", 100, 12 * cy), end = 12 * cy, assess = cy * seq_len(12)),
    atra_ato    = list(ev = dose_apl(bsa, wt), end = 240, assess = seq(14, 60, 1)),
    atra_mono   = list(ev = dose_daily("ATRA_GUT", 22.5 * bsa, 240, every = 0.5), end = 240, assess = seq(14, 90, 1)),
    stop("unknown regimen ", reg))
}

# strong CYP3A inhibitor (posaconazole 300 mg): Agarwal 2017 — AUC x8.8, Cmax x7.1
POSA <- list(CYP3A_FOLD = 5.0, VEN_F_INH = 1.76)

# -----------------------------------------------------------------------------
# Patient at diagnosis: grow the leukaemia from a few cells in an otherwise
# healthy (steady-state) host until the marrow blast % reaches `blast0`.
# -----------------------------------------------------------------------------
aml_diagnosis <- function(mod, blast0 = 60, fR = 0.02, pars = list(), tmax = 2000) {
  m <- param(mod, pars)
  seed <- 1e-8
  m <- init(m, L_S = seed * (1 - fR), L_R = seed * fR)
  out <- mrgsim_df(m, end = tmax, delta = 1, obsonly = TRUE)
  i <- which(out$BLAST >= blast0)[1]
  if (is.na(i)) i <- nrow(out)
  st <- out[i, names(init(mod))]
  as.list(st)
}

# -----------------------------------------------------------------------------
# Population presets — sensitivity distributions and subclone prevalence
# (ASSUMED; tuned so that the population response rates match the trials)
# -----------------------------------------------------------------------------
aml_pop_presets <- list(
  # fit adults, newly diagnosed (E1900 17-60 y; Löwenberg 60-83 y uses 'fit_older')
  fit_young = list(blast = c(30, 90), sC = c(-1.8, 0.45), sV = c(0, 0.5), sH = c(0, 0.5),
                   pR = 0.35, fR = c(-1.5, 1.0), aL = c(0.87, 0.015), RES = c(0, 0.15)),
  fit_older = list(blast = c(30, 90), sC = c(-1.85, 0.45), sV = c(0, 0.5), sH = c(0, 0.5),
                   pR = 0.40, fR = c(-1.5, 1.0), aL = c(0.87, 0.015), RES = c(-0.1, 0.2)),
  # unfit / >= 75 y newly diagnosed (VIALE-A, VIALE-C)
  unfit = list(blast = c(30, 90), sC = c(-1.8, 0.6), sV = c(-0.2, 0.9), sH = c(0.2, 0.6),
               pR = 0.65, fR = c(-1.25, 1.0), aL = c(0.87, 0.015), RES = c(-0.6, 0.5)),
  # relapsed / refractory (Konopleva 2016, ADMIRAL, Stein 2017)
  rr = list(blast = c(30, 90), sC = c(-1.8, 0.6), sV = c(-1.0, 0.9), sH = c(0.0, 0.6),
            pR = 0.65, fR = c(-1.25, 1.0), aL = c(0.87, 0.015), RES = c(-0.6, 0.5)),
  apl = list(blast = c(50, 90), sC = c(0.2, 0.4), sV = c(0, 0.5), sH = c(0.3, 0.35),
             pR = 0.0, fR = c(-6, 0.5), aL = c(0.87, 0.01), RES = c(0, 0.15))
)

aml_vpop <- function(n, preset = "unfit", seed = 1, flags = list()) {
  p <- aml_pop_presets[[preset]]
  set.seed(seed)
  hasR <- runif(n) < p$pR
  data.frame(
    ID = seq_len(n),
    blast0 = runif(n, p$blast[1], p$blast[2]),
    sC = exp(rnorm(n, p$sC[1], p$sC[2])),
    sV = exp(rnorm(n, p$sV[1], p$sV[2])),
    sH = exp(rnorm(n, p$sH[1], p$sH[2])),
    aL = pmin(0.95, pmax(0.80, rnorm(n, p$aL[1], p$aL[2]))),
    RES = exp(rnorm(n, p$RES[1], p$RES[2])),
    fR = ifelse(hasR, pmin(0.9, 10^rnorm(n, p$fR[1], p$fR[2])), 1e-9)
  ) %>% mutate(!!!flags)
}

# initial state for every virtual patient (diagnosis), cheap closed loop:
aml_vpop_init <- function(mod, vp) {
  # growth shape depends only on aL (sensitivities do not act without drug);
  # simulate once per patient on a coarse grid
  rows <- lapply(seq_len(nrow(vp)), function(i) {
    st <- aml_diagnosis(mod, blast0 = vp$blast0[i], fR = vp$fR[i],
                        pars = list(aL = vp$aL[i], RES = vp$RES[i]))
    as.data.frame(st)
  })
  ini <- bind_rows(rows)
  names(ini) <- paste0(names(ini), "_0")
  bind_cols(vp, ini)
}

# -----------------------------------------------------------------------------
# Simulate one regimen in a virtual population and classify response
# -----------------------------------------------------------------------------
aml_run_pop <- function(mod, vpi, reg, ncyc = 6, delta = 1, keep_profiles = FALSE) {
  R <- aml_regimen(reg, ncyc)
  m <- mod
  if (isTRUE(R$posa)) m <- param(m, POSA)
  pcols <- intersect(names(vpi), c(names(param(mod)), paste0(names(init(mod)), "_0")))
  idat  <- vpi[, c("ID", pcols)]
  tg <- tgrid(0, R$end, delta)
  out <- if (is.null(R$ev)) mrgsim_df(m, idata = idat, tgrid = tg, obsonly = TRUE)
         else mrgsim_df(m, idata = idat, events = R$ev, tgrid = tg, obsonly = TRUE)
  if (isTRUE(R$reinduce)) {
    # E1900 / standard practice: a second identical course for patients with
    # residual leukaemia (blasts >= 5 %) on the day-14 marrow
    res <- out %>% filter(time == 14, BLAST >= 5) %>% pull(ID)
    if (length(res)) {
      ev2 <- aml_regimen(sub("ia_e1900_", "ia_e1900_", reg))$ev
      ev2 <- ev_bind(dose_73(100, ifelse(grepl("90", reg), 90, 45), start = 21))
      o2 <- mrgsim_df(m, idata = idat[idat$ID %in% res, ], events = ev_bind(R$ev, ev2),
                      tgrid = tg, obsonly = TRUE)
      out <- bind_rows(out %>% filter(!ID %in% res), o2) %>% arrange(ID, time)
    }
  }
  a <- out %>% filter(time %in% R$assess)
  resp <- a %>% group_by(ID) %>% summarise(
    t_CR   = suppressWarnings(min(time[CR > 0.5])),
    t_CRc  = suppressWarnings(min(time[CRc > 0.5])),
    MRDneg = any(CRc > 0.5 & MRD < 1e-3),
    CRh = any(CRh > 0.5), CRc = any(CRc > 0.5), CR = any(CR > 0.5), .groups = "drop")
  tox <- out %>% group_by(ID) %>% summarise(
    ANC_nadir = min(ANC), PLT_nadir = min(PLT), DS = any(DS > 0.5),
    t_ANC05 = { k <- which(time > 7 & ANC >= 0.5 & cummax(ANC < 0.5)); if (length(k)) time[k[1]] else NA },
    .groups = "drop")
  r <- left_join(resp, tox, by = "ID")
  if (keep_profiles) attr(r, "profiles") <- out
  r
}

aml_summarise <- function(r) {
  with(r, c(n = length(CR), CR = mean(CR), CRh = mean(CRh), CRc = mean(CRc),
            MRDneg = mean(MRDneg), DS = mean(DS),
            t_CR_med = suppressWarnings(median(t_CR[is.finite(t_CR)])),
            t_CRc_med = suppressWarnings(median(t_CRc[is.finite(t_CRc)]))))
}

# -----------------------------------------------------------------------------
# Single typical-patient scenario (used by the Shiny app and the figures)
# -----------------------------------------------------------------------------
aml_patient_presets <- list(
  # medians of the virtual-population presets (sC etc. are multipliers of the
  # population-level kill constants, so a "typical" fit patient has sC ~ exp(-1.8))
  fit        = list(sC = 0.20, sV = 1.0, sH = 1.0, fR = 0.005, blast0 = 60, RES = 0.95),
  unfit      = list(sC = 0.17, sV = 0.8, sH = 1.2, fR = 0.02,  blast0 = 60, RES = 0.55),
  refractory = list(sC = 0.15, sV = 0.4, sH = 1.0, fR = 0.06,  blast0 = 60, RES = 0.55),
  apl        = list(sC = 1.20, sV = 1.0, sH = 1.35, fR = 1e-9, blast0 = 70, RES = 1.0)
)

aml_scenario <- function(mod, reg, sC = 1, sV = 1, sH = 1, fR = 0.002, blast0 = 60,
                         aL = 0.87, RES = 1, flags = list(), ncyc = 6, delta = 0.25, end = NULL) {
  ini <- aml_diagnosis(mod, blast0 = blast0, fR = fR, pars = list(aL = aL, RES = RES))
  R <- aml_regimen(reg, ncyc)
  m <- param(mod, c(list(sC = sC, sV = sV, sH = sH, aL = aL, RES = RES), flags))
  if (isTRUE(R$posa)) m <- param(m, POSA)
  m <- init(m, ini)
  e <- if (is.null(end)) R$end else end
  out <- if (is.null(R$ev)) mrgsim_df(m, end = e, delta = delta)
         else mrgsim_df(m, events = R$ev, end = e, delta = delta)
  out$regimen <- reg
  out
}

# -----------------------------------------------------------------------------
# Calibration suite — writes aml_calibration.csv
# -----------------------------------------------------------------------------
aml_validate <- function(mod = aml_load(), n = 300, write = TRUE, verbose = TRUE) {
  rows <- list()
  add <- function(group, target, observed, model, unit = "", lo = NA, hi = NA, source = "") {
    pass <- if (!is.na(lo) && !is.na(hi)) model >= lo && model <= hi else NA
    rows[[length(rows) + 1]] <<- data.frame(group, target, observed, model = signif(model, 3),
                                            unit, lo, hi, pass, source)
  }
  # --- 0. self-consistency: healthy host is an exact steady state ---
  h <- mrgsim_df(mod, end = 365, delta = 365)
  drift <- max(abs(h$ANC[2] / 3.5 - 1), abs(h$PLT[2] / 220 - 1), abs(h$HB[2] / 14 - 1), abs(h$N[2] - 1))
  add("steady state", "max relative drift of N, ANC, PLT, Hb over 365 d (no disease, no drug)",
      "0", drift, "", 0, 1e-6, "self-consistency")

  # --- 1. PK ---
  v <- mrgsim_df(mod, events = ev(amt = 400, cmt = "VEN_GUT", ii = 1, addl = 20), end = 21, delta = 1 / 48)
  ss <- v %>% filter(time >= 20, time <= 21)
  add("PK venetoclax", "400 mg QD steady-state Cmax", "2.1 (SD 1.1)", max(ss$VEN_ugmL), "ug/mL", 1.6, 2.6, "Venclexta label")
  add("PK venetoclax", "400 mg QD steady-state AUC24", "32.8 (SD 16.9)", 24 * mean(ss$VEN_ugmL), "ug*h/mL", 26, 40, "Venclexta label")
  add("PK venetoclax", "Tmax", "5-8", 24 * (ss$time[which.max(ss$VEN_ugmL)] - 20), "h", 4, 9, "Venclexta label")
  vt <- v %>% filter(time >= 20.5)
  k  <- -coef(lm(log(VEN_ugmL) ~ time, data = vt))[2]
  add("PK venetoclax", "apparent terminal half-life (post-dose decline 12-24 h)", "26", 24 * log(2) / k, "h", 14, 30, "Venclexta label")
  vp <- mrgsim_df(param(mod, POSA), events = ev(amt = 400, cmt = "VEN_GUT", ii = 1, addl = 20), end = 21, delta = 1 / 48) %>%
    filter(time >= 20, time <= 21)
  add("PK venetoclax", "posaconazole: Cmax ratio (dose-normalised)", "7.1", max(vp$VEN_ugmL) / max(ss$VEN_ugmL), "x", 5.5, 8.5, "Agarwal 2017")
  add("PK venetoclax", "posaconazole: AUC24 ratio (dose-normalised)", "8.8", mean(vp$VEN_ugmL) / mean(ss$VEN_ugmL), "x", 7.0, 10.5, "Agarwal 2017")
  vp70 <- mrgsim_df(param(mod, POSA), events = ev(amt = 70, cmt = "VEN_GUT", ii = 1, addl = 20), end = 21, delta = 1 / 48) %>%
    filter(time >= 20, time <= 21)
  add("PK venetoclax", "70 mg + posaconazole AUC vs 400 mg alone", "~1 (label dose cut)", mean(vp70$VEN_ugmL) / mean(ss$VEN_ugmL), "x", 0.8, 1.8, "Venclexta label; Agarwal 2017")

  a <- mrgsim_df(mod, events = ev(amt = 135, cmt = "AZA_SC"), end = 0.5, delta = 1 / 480)
  add("PK azacitidine", "75 mg/m2 SC Cmax", "750 (SD 403)", max(a$AZA_ngmL), "ng/mL", 500, 1000, "Marcucci 2005")
  add("PK azacitidine", "SC Tmax", "0.5", 24 * a$time[which.max(a$AZA_ngmL)], "h", 0.25, 0.75, "Marcucci 2005")
  at <- a %>% filter(time > 2 / 24, time < 6 / 24)
  add("PK azacitidine", "SC apparent half-life", "0.69", 24 * log(2) / -coef(lm(log(AZA_ngmL) ~ time, at))[2], "h", 0.5, 0.9, "Marcucci 2005")
  aiv <- mrgsim_df(param(mod, AZA_KA = 1e4), events = ev(amt = 135 / 0.89, cmt = "AZA_C"), end = 0.2, delta = 1 / 480) %>%
    filter(time > 0.02, time < 0.1)
  add("PK azacitidine", "IV half-life", "0.36", 24 * log(2) / -coef(lm(log(AZA_ngmL) ~ time, aiv))[2], "h", 0.3, 0.42, "Marcucci 2005")
  az <- mrgsim_df(mod, events = dose_aza(1), end = 28, delta = 0.25)
  add("PD azacitidine", "DNMT1 depletion at end of 7-day course", "~50-70 % (global hypomethylation peaks d8-15)",
      max(az$HMA_EFF), "%", 40, 80, "Laille 2015 (PD); ASSUMED target")

  c1 <- mrgsim_df(mod, events = dose_73(100, 60), end = 8, delta = 0.25) %>% filter(time > 2, time < 6.5)
  add("PK cytarabine", "100 mg/m2/day CI steady-state plasma ara-C", "0.1-0.4", mean(c1$ARAC_uM), "uM", 0.1, 0.4, "Plunkett 1987")
  add("PK cytarabine", "ara-CTP during CI 100 mg/m2/day", "~10-50 (non-saturating)", mean(c1$ARACTP), "uM", 8, 60, "Plunkett 1987")
  hd <- mrgsim_df(mod, events = dose_hidac(3), end = 1, delta = 1 / 96)
  add("PK cytarabine", "HiDAC 3 g/m2 end-of-infusion plasma ara-C", "50-150", max(hd$ARAC_uM), "uM", 40, 200, "Plunkett 1987")
  add("PK cytarabine", "ara-CTP saturation: HiDAC peak / CI mean", ">3 but << plasma ratio (~300)", max(hd$ARACTP) / mean(c1$ARACTP), "x", 3, 30, "Plunkett 1987")
  dn <- mrgsim_df(mod, events = ev_days(0, 108, "DNR_C", dur = 0.5 / 24), end = 4, delta = 1 / 96)
  dt <- dn %>% filter(time > 1.5)
  add("PK daunorubicin", "terminal half-life", "18.5 (15-27)", 24 * log(2) / -coef(lm(log(DNR_ngmL) ~ time, dt))[2], "h", 14, 30, "daunorubicin label")

  g <- mrgsim_df(mod, events = ev(amt = 120, cmt = "GIL_GUT", ii = 1, addl = 59), end = 60, delta = 1 / 24) %>%
    filter(time >= 59)
  add("PK gilteritinib", "120 mg QD steady-state Cmax", "374", max(g$GIL_ngmL), "ng/mL", 300, 450, "Xospata label")
  add("PK gilteritinib", "120 mg QD steady-state AUC24", "6943", 24 * mean(g$GIL_ngmL), "ng*h/mL", 5800, 8500, "Xospata label")
  gw <- mrgsim_df(mod, events = ev(amt = 120, cmt = "GIL_GUT", ii = 1, addl = 59), end = 80, delta = 0.5) %>% filter(time > 63)
  add("PK gilteritinib", "terminal half-life after stopping", "113", 24 * log(2) / -coef(lm(log(GIL_ngmL) ~ time, gw))[2], "h", 90, 140, "Xospata label")
  add("PD gilteritinib", "FLT3 phosphorylation inhibition at trough", ">90 % at >= 80 mg", min(g$FLT3_INH), "%", 90, 100, "Perl 2017")
  en <- mrgsim_df(mod, events = ev(amt = 100, cmt = "ENA_GUT", ii = 1, addl = 39), end = 40, delta = 1 / 24) %>% filter(time >= 39)
  add("PK enasidenib", "100 mg QD steady-state Cmax", "13.1", max(en$ENA_ugmL), "ug/mL", 10, 16, "Idhifa label")
  add("PK enasidenib", "100 mg QD steady-state AUC24", "299", 24 * mean(en$ENA_ugmL), "ug*h/mL", 250, 350, "Idhifa label")
  ra <- mrgsim_df(mod, events = dose_daily("ATRA_GUT", 40.5, 30, every = 0.5), end = 30, delta = 1 / 48)
  c_d1 <- max(ra$ATRA_ngmL[ra$time < 0.5])
  auc1 <- mean(ra$ATRA_ngmL[ra$time < 1]); auc28 <- mean(ra$ATRA_ngmL[ra$time >= 28 & ra$time < 29])
  add("PK ATRA", "day-1 Cmax, 45 mg/m2/day", "~350", c_d1, "ng/mL", 200, 500, "Muindi 1992")
  add("PK ATRA", "AUC on day 28 / day 1 (CYP26 auto-induction)", "progressive decline", auc28 / auc1, "x", 0.2, 0.6, "Muindi 1992")

  # --- 2. disease presentation and natural history ---
  dx <- aml_scenario(mod, "none", blast0 = 60, fR = 0.01)
  d0 <- dx[1, ]
  add("presentation", "ANC at diagnosis (60 % blasts)", "median ~1 (0.1-5)", d0$ANC, "1e9/L", 0.4, 2.0, "Döhner 2015")
  add("presentation", "platelets at diagnosis", "median ~50-60", d0$PLT, "1e9/L", 30, 90, "Döhner 2015")
  add("presentation", "haemoglobin at diagnosis", "~8-10", d0$HB, "g/dL", 7.5, 10.5, "Döhner 2015")
  add("natural history", "untreated marrow blasts 8 weeks after diagnosis", "progression (death median ~2-3 months)",
      dx$BLAST[dx$time == 56][1], "%", 70, 100, "Oran & Weisdorf 2012")
  add("natural history", "untreated ANC 8 weeks after diagnosis", "falling",
      dx$ANC[dx$time == 56][1], "1e9/L", 0, d0$ANC, "Oran & Weisdorf 2012")

  # --- 3. count recovery after 7+3 in a responding patient ---
  ia <- aml_scenario(mod, "ia_90", sC = 1, fR = 1e-6)
  t05 <- ia$time[which(ia$time > 10 & ia$ANC >= 0.5)[1]]
  t100 <- ia$time[which(ia$time > 10 & ia$PLT >= 100)[1]]
  add("7+3 toxicity", "days to ANC >= 0.5 from start (responder)", "~24-30", t05, "day", 20, 32, "Fernandez 2009; Löwenberg 2009")
  add("7+3 toxicity", "days to platelets >= 100 from start", "~24-32", t100, "day", 20, 34, "Löwenberg 2009")
  add("7+3 toxicity", "ANC nadir", "<0.1", min(ia$ANC), "1e9/L", 0, 0.1, "Löwenberg 2009")

  # --- 4. trials (virtual populations) ---
  trial <- function(preset, regs, seed, flags = list()) {
    vp <- aml_vpop_init(mod, aml_vpop(n, preset, seed, flags))
    lapply(setNames(regs, regs), function(r) aml_summarise(aml_run_pop(mod, vp, r)))
  }
  if (verbose) message("trial: Löwenberg 2009")
  t1 <- trial("fit_older", c("ia_45", "ia_90"), 13)
  add("Löwenberg 2009", "cycle-1 CR, daunorubicin 45", "35 %", 100 * t1$ia_45["CR"], "%", 28, 42, "Löwenberg 2009")
  add("Löwenberg 2009", "cycle-1 CR, daunorubicin 90", "52 %", 100 * t1$ia_90["CR"], "%", 45, 59, "Löwenberg 2009")
  if (verbose) message("trial: E1900")
  t2 <- trial("fit_young", c("ia_e1900_45", "ia_e1900_90"), 12)
  add("E1900", "CR, daunorubicin 45 (+re-induction)", "57.3 %", 100 * t2$ia_e1900_45["CR"], "%", 50, 65, "Fernandez 2009")
  add("E1900", "CR, daunorubicin 90 (+re-induction)", "70.6 %", 100 * t2$ia_e1900_90["CR"], "%", 63, 78, "Fernandez 2009")
  add("ELN MRD", "flow MRD-negative among CR (E1900-like, dauno 90)", "~60-70 % (ELN 2021 MRD; Ivey 2016 NPM1)",
      100 * t2$ia_e1900_90["MRDneg"] / max(t2$ia_e1900_90["CRc"], 1e-9), "%", 50, 85, "Heuser 2021; Ivey 2016")
  if (verbose) message("trial: VIALE-A")
  t3 <- trial("unfit", c("aza", "ven_aza"), 13)
  add("VIALE-A", "CR, azacitidine + placebo", "17.9 %", 100 * t3$aza["CR"], "%", 12, 24, "DiNardo 2020")
  add("VIALE-A", "CR + CRi, azacitidine + placebo", "28.3 %", 100 * t3$aza["CRc"], "%", 21, 36, "DiNardo 2020")
  add("VIALE-A", "CR, venetoclax + azacitidine", "36.7 %", 100 * t3$ven_aza["CR"], "%", 30, 44, "DiNardo 2020")
  add("VIALE-A", "CR + CRi, venetoclax + azacitidine", "66.4 %", 100 * t3$ven_aza["CRc"], "%", 59, 74, "DiNardo 2020")
  add("VIALE-A", "median time to first CR/CRi response (ven+aza)", "1.3 months (~cycle 1-2)",
      t3$ven_aza["t_CR_med"] / 30.4, "months", 0.9, 3.5, "DiNardo 2020")
  if (verbose) message("trial: VIALE-C")
  t4 <- trial("unfit", c("ldac", "ven_ldac"), 14)
  add("VIALE-C", "CR + CRi, LDAC + placebo", "13 %", 100 * t4$ldac["CRc"], "%", 7, 20, "Wei 2020")
  add("VIALE-C", "CR + CRi, venetoclax + LDAC", "48 %", 100 * t4$ven_ldac["CRc"], "%", 40, 56, "Wei 2020")
  if (verbose) message("trial: posaconazole DDI")
  t5 <- trial("unfit", c("ven_aza_posa", "ven_aza_posa_full"), 13)
  add("DDI", "CR + CRi, venetoclax 70 mg + posaconazole (label dose cut)", "~ven+aza 400 (66 %)",
      100 * t5$ven_aza_posa["CRc"], "%", 55, 77, "label; Agarwal 2017")
  if (verbose) message("trial: R/R")
  t6 <- trial("rr", c("ven_mono"), 15)
  add("Konopleva 2016", "ORR (CR+CRi), venetoclax 800 mg monotherapy, R/R", "19 %", 100 * t6$ven_mono["CRc"], "%", 11, 27, "Konopleva 2016")
  t7 <- trial("rr", c("gilt", "hidac"), 16, list(FLT3 = 1))
  add("ADMIRAL", "CR/CRh, gilteritinib (FLT3-mutated R/R)", "34.0 %", 100 * t7$gilt["CRh"], "%", 27, 41, "Perl 2019")
  add("ADMIRAL", "CR, gilteritinib", "21.1 %", 100 * t7$gilt["CR"], "%", 15, 28, "Perl 2019")
  add("ADMIRAL", "CR/CRh, salvage chemotherapy (HiDAC-type)", "15.3 %", 100 * t7$hidac["CRh"], "%", 9, 22, "Perl 2019")
  t8 <- trial("rr", c("enasidenib"), 17, list(IDH2 = 1))
  add("Stein 2017", "CR, enasidenib (IDH2 R/R)", "19.3 %", 100 * t8$enasidenib["CR"], "%", 13, 26, "Stein 2017")
  add("Stein 2017", "ORR (CR + CRi/MLFS), enasidenib", "40.3 %", 100 * t8$enasidenib["CRc"], "%", 33, 48, "Stein 2017")
  add("Stein 2017", "median time to CR, enasidenib", "3.7 months", t8$enasidenib["t_CR_med"] / 30.4, "months", 2.0, 5.5, "Stein 2017")
  add("Stein 2017", "differentiation-syndrome flag, enasidenib", "7 % grade 3-4; ~12 % any grade", 100 * t8$enasidenib["DS"], "%", 3, 20, "Stein 2017; Montesinos 2024")
  t9 <- trial("rr", c("gilt"), 18, list(FLT3 = 0))
  add("mechanism", "CR/CRh, gilteritinib in FLT3-wild-type R/R", "~0 (no target)", 100 * t9$gilt["CRh"], "%", 0, 8, "mechanism check")
  vpa <- aml_vpop_init(mod, aml_vpop(n, "apl", 19, list(APL = 1)))
  ra1 <- aml_run_pop(mod, vpa, "atra_ato", keep_profiles = TRUE)
  ra2 <- aml_run_pop(mod, vpa, "atra_mono", keep_profiles = TRUE)
  s1 <- aml_summarise(ra1); s2 <- aml_summarise(ra2)
  endmrd <- attr(ra1, "profiles") %>% filter(time == 238) %>% pull(MRD)
  add("APL0406", "CR, ATRA + arsenic trioxide", "100 %", 100 * s1["CR"], "%", 95, 100, "Lo-Coco 2013")
  add("APL0406", "median time to CR, ATRA + ATO", "~32 days", s1["t_CR_med"], "day", 25, 45, "Lo-Coco 2013")
  add("APL0406", "molecular remission (MRD < 1e-4) at end of consolidation", "100 %", 100 * mean(endmrd < 1e-4), "%", 95, 100, "Lo-Coco 2013")
  add("APL0406", "differentiation-syndrome flag, ATRA + ATO", "19 %", 100 * s1["DS"], "%", 8, 35, "Lo-Coco 2013")
  mono_rel <- attr(ra2, "profiles") %>% group_by(ID) %>%
    summarise(rel = any(CR[time <= 90] > 0.5) & BLAST[time == 240] >= 5, cr = any(CR[time <= 90] > 0.5), .groups = "drop")
  add("ATRA alone", "CR with continuous ATRA monotherapy (historical)", "~85-90 %", 100 * s2["CR"], "%", 75, 95, "Warrell 1991; Muindi 1992")
  add("ATRA alone", "relapse by day 240 among ATRA-alone responders", "most relapse within months (auto-induction)",
      100 * sum(mono_rel$rel) / max(1, sum(mono_rel$cr)), "%", 30, 100, "Muindi 1992")

  cal <- bind_rows(rows)
  if (write) write.csv(cal, file.path(aml_dir, "aml_calibration.csv"), row.names = FALSE)
  if (verbose) print(cal[, c("group", "target", "observed", "model", "unit", "pass")], right = FALSE)
  invisible(cal)
}

# -----------------------------------------------------------------------------
# Script entry point
# -----------------------------------------------------------------------------
if (sys.nframe() == 0L) {
  mod <- aml_load()
  cat("Model compiled:", length(names(init(mod))), "ODE states,", length(param(mod)), "parameters\n")
  runs <- list(none = "unfit", ia_90 = "fit", aza = "unfit", ven_aza = "unfit", ven_ldac = "unfit",
               gilt = "refractory", enasidenib = "refractory", atra_ato = "apl")
  for (r in names(runs)) {
    fl <- switch(r, gilt = list(FLT3 = 1), enasidenib = list(IDH2 = 1), atra_ato = list(APL = 1), list())
    s  <- do.call(aml_scenario, c(list(mod, r, flags = fl), aml_patient_presets[[runs[[r]]]]))
    cat(sprintf("%-11s (%-10s) min blasts %7.3f %% | ANC nadir %5.2f | first CR day %s\n", r, runs[[r]],
                min(s$BLAST[s$time >= 14]), min(s$ANC), s$time[which(s$CR > 0.5 & s$time >= 14)[1]]))
  }
  cal <- aml_validate(mod)
  cat(sprintf("\nCalibration: %d/%d targets within range\n", sum(cal$pass, na.rm = TRUE), sum(!is.na(cal$pass))))
}
