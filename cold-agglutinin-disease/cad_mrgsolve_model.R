# =============================================================================
# Cold Agglutinin Disease (CAD) — QSP model, v2 (rebuilt 2026-12-15 during validation)
# mrgsolve, time unit = DAYS throughout
#
# Why v2 (details in cad_validation_report.md): v1 compiled but simulated no
# disease. Its initial conditions were not a fixed point and its hemolysis
# signal (~0.5) sat far below its half-saturation constant (18), so the
# untreated patient's Hb rose 9.0 -> 14.4 g/dL in 30 days with LDH, bilirubin
# and haptoglobin normal. Agglutination was capped at 1 (IgM 3x above the cap),
# so falling IgM changed nothing until it had fallen by 70 %. Rituximab x4 drove
# the clone to the hard floor for ever (cure in every patient, CR rate 4 % in
# reality), sutimlimab and pegcetacoplan were indistinguishable from no drug,
# drug doses were unitless "au", and the Shiny app loaded a model file that
# does not exist (mread_cache("cad")).
#
# Structure (25 ODE states)
#   PK (8):  rituximab IV 2-cmt (mg); bendamustine IV 1-cmt (mg);
#            sutimlimab IV 2-cmt with parallel linear + saturable (target-
#            mediated) clearance (Frank 2023 JPET structure, label CL/Vss/t1/2);
#            pegcetacoplan SC depot + central (EMPAVELI label CL, V, Tmax).
#   Clone (4): CD20-bright (CB) and CD20-dim rituximab-resistant (CBR, 3 %)
#            clonal B cells share one logistic niche (= 1 at diagnosis) and feed a
#            CD20-low IgM-secreting lymphoplasmacytic pool CP (t1/2 ~9 d);
#            serum monoclonal IgM (g/L, t1/2 5 d).
#   Complement (3): cold-pulse driver; serum C4 and C3 (g/L) with synthesis,
#            catabolism and consumption by the classical pathway.
#   Erythron (5): two marrow precursor transits, circulating reticulocytes,
#            mature RBC (all in g/dL Hb), serum EPO (mU/mL).
#   Markers (4): unconjugated bilirubin (saturable hepatic uptake), LDH,
#            haptoglobin (consumed by free Hb), FACIT-Fatigue.
#   Bookkeeping: cumulative transfused units are given as RBC doses (1 unit
#            = +1 g/dL into RBC).
#
# Disease chain
#   ACT  = cold exposure x thermal-amplitude IgM binding (Hill in IgM), =1 at Dx
#   CVF  = ACT x (1 - C1s block by sutimlimab) x C4/C4N   (classical convertase)
#   OPS  = CVF x (1 - C3 block by pegcetacoplan) x C3/C3N, normalised to 1 at Dx
#   hemolysis  kEV = KEV*OPS (C3b -> Kupffer, extravascular, dominant)
#              kIV = KIV*OPS^2 (MAC when C3b density overwhelms CD55/CD59;
#                    grows during exacerbations)
#              kAG = KAG*ACT (complement-independent agglutination/sludging;
#                    not blocked by sutimlimab or pegcetacoplan)
#   C4 is consumed by CVF, so chronic CAD is a C4-depleted state (Ulvestad
#   1999) and an acute-phase rise in C3/C4 synthesis (febrile illness, APR
#   input) exacerbates hemolysis (Berentsen 2006: 74 % of patients).
#
# The presenting Hb (HB0) is an input: $MAIN solves for the hemolysis rate that
# makes HB0 the steady state, so every untreated patient starts at a true fixed
# point (checked to < 1e-6 drift over 1 year in cad_validation.R).
#
# Calibration anchors (cad_references.md; numbers in cad_validation_report.md)
#   Berentsen 2020 Blood (n=232: mean Hb 9.3 g/dL, 27 % < 8; BR long-term
#   78 % ORR, 5-y sustained remission 77 %); Berentsen 2006 Haematologica
#   (median M-protein 4.0 g/L); Berentsen 2004 Blood (rituximab ORR 54 %, 1 CR
#   in 37 courses, +4.0 g/dL in responders, TTR 1.5 mo, duration 11 mo);
#   Berentsen 2017 Blood (BR: ORR 71 %, CR 40 %, +3.7 g/dL cohort median,
#   10th percentile of response duration not reached at 32 mo);
#   CARDINAL (Roth 2021 NEJM: LS-mean Hb +2.6 g/dL, Hb > 11 from wk 3,
#   bilirubin normal by wk 3, 54 % composite); CADENZA (Roth 2022 Blood: 73 %
#   vs 15 %, CP activity 2.3 % at wk 1, bilirubin normal by wk 1);
#   CADENZA Part B (Roth 2024 eClinMed: LDH 420 -> 295 U/L on drug, bilirubin
#   35 -> <=20 umol/L, recurrence after 9-wk washout); ENJAYMO label (>90 % CP
#   inhibition at >= 100 ug/mL, C4 normal (0.2 g/L) within 1 wk, CL 0.14 L/d,
#   Vss 5.8 L); pegcetacoplan phase 2 (Roman 2025 Blood: 270/360 mg/d SC,
#   median Hb +2.4 g/dL at wk 48 in CAD).
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

cad_code <- '
$PROB Cold agglutinin disease QSP v2 - clone/IgM, classical complement, erythron, drugs (days)

$PARAM @annotated
// ---------------- patient
HB0      : 9.3    : presenting Hb at steady state (g/dL)
IGM0     : 4.0    : presenting monoclonal IgM (g/L)
BW       : 70     : body weight (kg)
HBN      : 13.5   : Hb with no hemolysis (g/dL; elderly, mostly female cohort)
// ---------------- rituximab IV (Rituxan label; Ng 2005 popPK)
CL_RTX   : 0.26   : linear clearance (L/d)
V1_RTX   : 3.1    : central volume (L)
Q_RTX    : 0.6    : intercompartmental clearance (L/d)
V2_RTX   : 3.4    : peripheral volume (L)
EC50_RTX : 10     : concentration for half-maximal clonal B-cell kill (mg/L)
KR_MAX   : 0.022   : maximal rituximab kill rate of CD20+ clone CB (1/d)
FR_CP    : 0.15    : fraction of KR acting on CD20-low IgM-secreting cells CP
// ---------------- bendamustine IV (label: CL 700 mL/min, Vss 20-25 L)
CL_BEN   : 1008   : clearance (L/d)
V_BEN    : 25     : volume (L)
K_BEN    : 2.0    : cytotoxic kill per unit concentration on CB (L/mg/d)
FB_CP    : 0.55   : relative bendamustine sensitivity of CP
// ---------------- sutimlimab IV (ENJAYMO label; Frank 2023 2-cmt, linear + saturable CL)
CL_SUT   : 0.14   : linear clearance (L/d; label ~0.14 at approved dose)
VC_SUT   : 3.1    : central volume (L)
Q_SUT    : 0.5    : intercompartmental clearance (L/d)
VP_SUT   : 2.7    : peripheral volume (L); Vss = 5.8 L
VMAX_SUT : 400     : maximal saturable (target-mediated) elimination (mg/d); fitted to accumulation < 2 and 9-wk washout
KM_SUT   : 300     : concentration at half-maximal target-mediated elimination (mg/L)
IC50_SUT : 30     : concentration for 50 % C1s (CP) inhibition (mg/L); IC90 ~ 90-100
G_SUT    : 2      : Hill coefficient of CP inhibition
IMAX_SUT : 0.99   : maximal CP inhibition
// ---------------- pegcetacoplan SC (EMPAVELI label: CL 0.36 L/d, V 3.98 L, Tmax 4.5-6 d)
KA_PEG   : 0.30   : SC absorption rate (1/d)
FB_PEG    : 0.76   : SC bioavailability (-)
CL_PEG   : 0.36   : clearance (L/d)
V_PEG    : 3.98   : volume (L)
KI_PEG   : 100    : concentration halving C3 cleavage/deposition (mg/L), competitive with C3 (~1.2 g/L)
// ---------------- clone and IgM
RG_CB     : 0.0065 : logistic regrowth rate of CD20+ clone (1/d)
K_CP     : 0.080  : turnover of IgM-secreting lymphoplasmacytic cells (1/d, t1/2 9 d)
K_IGM    : 0.139  : IgM elimination (1/d, t1/2 5 d)
KIG      : 2.4    : IgM giving half-maximal cold-agglutinin RBC binding (g/L)
N_IG     : 2      : Hill coefficient (thermal amplitude rises steeply with titre)
CB_MIN   : 1e-7   : residual clone floor (fraction of diagnosis burden)
F_RES    : 0.03   : CD20-dim rituximab-resistant share of the clone at Dx
K_ALLEE  : 0.10    : clone size at which regrowth is halved (low-density immune control; assumption)
// ---------------- cold exposure
COLD_AMB : 1.0    : habitual ambient cold exposure (1 = typical Nordic patient at Dx)
AVOID    : 0      : 1 = cold-avoidance counselling in effect
F_AVOID  : 0.30   : fractional reduction of exposure by avoidance
SEAS     : 0      : seasonal amplitude of cold exposure (0 = none; 0.3 = +/-30 %)
T_WINTER : 0      : day of peak winter cold
K_COLD   : 2.0    : decay of an acute cold-exposure pulse (1/d)
// ---------------- complement
C4N      : 0.20   : normal serum C4 (g/L; ENJAYMO label)
C4REL0   : 0.27   : C4 at diagnosis as fraction of normal (CP activity ~25 %, CADENZA)
KD4      : 0.45   : C4 catabolism (1/d); normalises within 1 wk of C1s block
C3N      : 1.20   : normal serum C3 (g/L)
C3REL0   : 0.80   : C3 at diagnosis as fraction of normal
KD3      : 0.40   : C3 catabolism (1/d)
K_APR    : 0.15   : decay of an acute-phase stimulus (1/d)
APR_GAIN : 1.0    : fold-increase of C3/C4 synthesis per unit acute-phase state
// ---------------- hemolysis partition at diagnosis
F_IV     : 0.10   : intravascular (MAC) share of hemolysis at Dx
F_AG     : 0.30   : complement-independent agglutination share of hemolysis at Dx
F_LEAK   : 0.20   : share of extravascular hemolysis releasing free Hb
// ---------------- erythron
K_SEN    : 0.00833: senescent RBC removal (1/d, 120-d lifespan)
K_RET    : 0.667  : reticulocyte maturation in blood (1/d, 1.5 d)
MTT_PRE  : 6      : marrow precursor transit time (d)
EPON     : 10     : EPO at HBN (mU/mL)
K_EPO_HB : 0.30   : ln-EPO rise per g/dL Hb deficit
K_EPO    : 2.5    : EPO equilibration (1/d)
SMAX     : 3.0    : maximal fold-increase of erythropoiesis above normal
EC50_EPO : 40     : EPO increment for half-maximal stimulation (mU/mL)
// ---------------- markers
UCB_N    : 0.5    : normal unconjugated bilirubin (mg/dL)
CONJ     : 0.2    : conjugated bilirubin (mg/dL), constant
KM_BIL   : 0.9    : hepatic uptake half-saturation (mg/dL)
K_BIL    : 4.0    : linearised bilirubin clearance at normal (1/d)
F_NE     : 0.20   : non-erythroid share of normal bilirubin production
LDH_N    : 180    : normal LDH (U/L)
L_IV     : 11500   : LDH (U/L) per g/dL/d of intravascular hemolysis
L_EV     : 130    : LDH per g/dL/d of extravascular hemolysis
L_AG     : 1870   : LDH per g/dL/d of agglutination-associated hemolysis
K_LDH    : 0.6    : LDH elimination (1/d)
HP_N     : 1.0    : normal haptoglobin (g/L)
K_HP     : 0.17   : haptoglobin catabolism (1/d, t1/2 4 d)
KM_HP    : 0.05   : haptoglobin half-saturation for Hb binding (g/L)
F_BASAL  : 0.02   : free-Hb share of senescent removal
BV_PV    : 1.667  : blood volume / plasma volume
FAC_MAX  : 43.5   : FACIT-Fatigue with normal Hb and no complement activity
FAC_HB   : 1.6    : FACIT points per g/dL below HBN
FAC_CP   : 4.0    : FACIT points lost at diagnosis-level classical-pathway activity
K_FAC    : 0.15   : FACIT equilibration (1/d)

$CMT @annotated
RTX1  : rituximab central (mg)
RTX2  : rituximab peripheral (mg)
BEN   : bendamustine (mg)
SUT1  : sutimlimab central (mg)
SUT2  : sutimlimab peripheral (mg)
PEGSC : pegcetacoplan SC depot (mg)
PEG   : pegcetacoplan central (mg)
CB    : rituximab-sensitive CD20-bright clonal B cells (fraction of Dx burden)
CBR   : rituximab-resistant CD20-dim clonal B cells (fraction of Dx burden)
CP    : IgM-secreting lymphoplasmacytic cells (fraction of Dx)
IGM   : serum monoclonal IgM (g/L)
COLD  : acute cold-exposure pulse (units of habitual exposure)
APR   : acute-phase stimulus (fold over normal synthesis - 1)
C4    : serum C4 (g/L)
C3    : serum C3 (g/L)
PRE1  : marrow erythroid precursors 1 (g/dL Hb equivalent)
PRE2  : marrow erythroid precursors 2 (g/dL Hb equivalent)
RET   : circulating reticulocytes (g/dL Hb)
RBC   : mature red cells (g/dL Hb)
EPO   : serum erythropoietin (mU/mL)
UCB   : unconjugated bilirubin (mg/dL)
LDH   : lactate dehydrogenase (U/L)
HP    : haptoglobin (g/L)
FAC   : FACIT-Fatigue score
TXU   : cumulative transfused units (bookkeeping, dose into RBC as well)

$GLOBAL
double hb_of_kh(double kh, double prod, double kret, double ksen) {
  return prod/(kret + kh) * (1.0 + kret/(ksen + kh));
}

$MAIN
double KTR = 2.0/MTT_PRE;
double P0  = HBN / ((1.0/K_RET) * (1.0 + K_RET/K_SEN));      // normal production (g/dL/d)
double EPO_0  = EPON*exp(K_EPO_HB*(HBN - HB0));
double dE0    = EPO_0 - EPON; if (dE0 < 0) dE0 = 0;
double STIM0  = 1.0 + SMAX*dE0/(EC50_EPO + dE0);
double PROD0  = P0*STIM0;
// total hemolysis rate that makes HB0 the steady state (bisection; Hb falls with kh)
double lo = 0.0;
double hi = 2.0;
for (int it = 0; it < 80; ++it) {
  double mid = 0.5*(lo + hi);
  if (hb_of_kh(mid, PROD0, K_RET, K_SEN) > HB0) lo = mid; else hi = mid;
}
double KH0 = 0.5*(lo + hi);
double KAG = F_AG*KH0;
double KEV = (1.0 - F_AG)*(1.0 - F_IV)*KH0;
double KIV = (1.0 - F_AG)*F_IV*KH0;
// cold-agglutinin binding and classical-pathway activation at Dx
double BND0 = pow(IGM0, N_IG)/(pow(IGM0, N_IG) + pow(KIG, N_IG));
double KS4  = KD4*C4N;                     // synthesis gives C4N with no consumption
double KC4  = KD4*(1.0/C4REL0 - 1.0);      // consumption per unit ACT at Dx
double KS3  = KD3*C3N;
double KC3  = KD3*(1.0/C3REL0 - 1.0);
double CVF0 = 1.0*C4REL0;
double OPS0 = CVF0*C3REL0;
// diagnosis steady state
CB_0   = 1.0 - F_RES;
CBR_0  = F_RES;
CP_0   = 1.0;
IGM_0  = IGM0;
C4_0   = C4REL0*C4N;
C3_0   = C3REL0*C3N;
PRE1_0 = PROD0/KTR;
PRE2_0 = PROD0/KTR;
RET_0  = PROD0/(K_RET + KH0);
RBC_0  = K_RET*RET_0/(K_SEN + KH0);
EPO_0  = EPO_0;
// bilirubin: Michaelis-Menten uptake with linearised rate K_BIL at UCB_N
double VM_BIL = K_BIL*pow(KM_BIL + UCB_N, 2)/KM_BIL;
double BP_N   = VM_BIL*UCB_N/(KM_BIL + UCB_N);                // normal production (mg/dL/d)
double RBC_N  = K_RET*(P0/K_RET)/K_SEN;
double JCAT_N = K_SEN*RBC_N;
double BSC    = BP_N*(1.0 - F_NE)/JCAT_N;                      // mg/dL bilirubin per g/dL Hb catabolised
double JCAT0  = K_SEN*RBC_0 + KH0*(RBC_0 + RET_0);
double BP0    = BSC*JCAT0 + BP_N*F_NE;
UCB_0  = BP0*KM_BIL/(VM_BIL - BP0);
double HB_0v = RBC_0 + RET_0;
double JEV0 = KEV*HB_0v;
double JIV0 = KIV*HB_0v;
double JAG0 = KAG*HB_0v;
LDH_0  = LDH_N + L_IV*JIV0 + L_EV*JEV0 + L_AG*JAG0;
double KSHP  = K_HP*HP_N + BV_PV*F_BASAL*JCAT_N*HP_N/(KM_HP + HP_N);
double JFREE0 = BV_PV*(F_BASAL*K_SEN*RBC_0 + JIV0 + JAG0 + F_LEAK*JEV0);
// haptoglobin steady state: KSHP = K_HP*h + JFREE0*h/(KM_HP+h)  (quadratic)
double qa = K_HP;
double qb = K_HP*KM_HP + JFREE0 - KSHP;
double qc = -KSHP*KM_HP;
HP_0   = (-qb + sqrt(qb*qb - 4*qa*qc))/(2*qa);
FAC_0  = FAC_MAX - FAC_HB*(HBN - HB_0v) - FAC_CP;

$ODE
// ---------------- PK
double C_RTX = RTX1/V1_RTX;
double C_BEN = BEN/V_BEN;
double C_SUT = SUT1/VC_SUT;
double C_PEG = PEG/V_PEG;
dxdt_RTX1 = -CL_RTX*C_RTX - Q_RTX*C_RTX + Q_RTX*RTX2/V2_RTX;
dxdt_RTX2 =  Q_RTX*C_RTX - Q_RTX*RTX2/V2_RTX;
dxdt_BEN  = -CL_BEN*C_BEN;
dxdt_SUT1 = -CL_SUT*C_SUT - VMAX_SUT*C_SUT/(KM_SUT + C_SUT) - Q_SUT*C_SUT + Q_SUT*SUT2/VP_SUT;
dxdt_SUT2 =  Q_SUT*C_SUT - Q_SUT*SUT2/VP_SUT;
dxdt_PEGSC = -KA_PEG*PEGSC;
dxdt_PEG   =  FB_PEG*KA_PEG*PEGSC - CL_PEG*C_PEG;

// ---------------- clone and IgM
double kR  = KR_MAX*C_RTX/(EC50_RTX + C_RTX);
double kB  = K_BEN*C_BEN;
double CBT = CB + CBR;
double cbk = (CB > CB_MIN) ? 1.0 : 0.0;
double cbr = (CBR > CB_MIN) ? 1.0 : 0.0;
double grow = RG_CB*(1.0 + K_ALLEE)*CBT/(CBT + K_ALLEE)*(1.0 - CBT);   // = RG_CB*(1-CBT) when K_ALLEE = 0
dxdt_CB  = grow*CB - cbk*(kR + kB)*CB;
dxdt_CBR = grow*CBR - cbr*kB*CBR;
dxdt_CP  = K_CP*CBT - K_CP*CP - (FR_CP*kR + FB_CP*kB)*CP;
dxdt_IGM = K_IGM*IGM0*CP - K_IGM*IGM;

// ---------------- cold, acute phase, complement
dxdt_COLD = -K_COLD*COLD;
dxdt_APR  = -K_APR*APR;
double season = 1.0 + SEAS*cos(2.0*3.14159265*(SOLVERTIME - T_WINTER)/365.0);
double expo   = COLD_AMB*(1.0 - F_AVOID*AVOID)*season + COLD;
double BND    = pow(IGM, N_IG)/(pow(IGM, N_IG) + pow(KIG, N_IG));
double ACT    = expo*BND/BND0;
double fC1s   = 1.0 - IMAX_SUT*pow(C_SUT, G_SUT)/(pow(IC50_SUT, G_SUT) + pow(C_SUT, G_SUT));
double fC3    = 1.0/(1.0 + C_PEG/KI_PEG);
double synth  = 1.0 + APR_GAIN*APR;
double CVF    = ACT*fC1s*C4/C4N;
dxdt_C4 = KS4*synth - KD4*C4 - KC4*ACT*fC1s*C4;
dxdt_C3 = KS3*synth - KD3*C3 - KC3*(CVF/CVF0)*fC3*C3;
double OPS = CVF*fC3*(C3/C3N)/OPS0;

// ---------------- hemolysis and erythron
double kEV = KEV*OPS;
double kIV = KIV*OPS*OPS;
double kAG = KAG*ACT;
double kH  = kEV + kIV + kAG;
double HB  = RBC + RET;
double dE  = EPO - EPON; if (dE < 0) dE = 0;
double STIM = 1.0 + SMAX*dE/(EC50_EPO + dE);
dxdt_PRE1 = P0*STIM - KTR*PRE1;
dxdt_PRE2 = KTR*PRE1 - KTR*PRE2;
dxdt_RET  = KTR*PRE2 - K_RET*RET - kH*RET;
dxdt_RBC  = K_RET*RET - K_SEN*RBC - kH*RBC;
double HBc = HB; if (HBc > HBN + 3) HBc = HBN + 3;
dxdt_EPO  = K_EPO*(EPON*exp(K_EPO_HB*(HBN - HBc)) - EPO);
dxdt_TXU  = 0;

// ---------------- markers
double JEV = kEV*HB;
double JIV = kIV*HB;
double JAG = kAG*HB;
double JCAT = K_SEN*RBC + kH*HB;
double BP   = BSC*JCAT + BP_N*F_NE;
dxdt_UCB = BP - VM_BIL*UCB/(KM_BIL + UCB);
dxdt_LDH = K_LDH*(LDH_N + L_IV*JIV + L_EV*JEV + L_AG*JAG - LDH);
double JFREE = BV_PV*(F_BASAL*K_SEN*RBC + JIV + JAG + F_LEAK*JEV);
dxdt_HP  = KSHP*synth - K_HP*HP - JFREE*HP/(KM_HP + HP);
double CPA = 100.0*fC1s*C4/C4N;
double hbdef = HBN - HB; if (hbdef < 0) hbdef = 0;
dxdt_FAC = K_FAC*(FAC_MAX - FAC_HB*hbdef - FAC_CP*(CVF/CVF0) - FAC);

$TABLE
double Hb = RBC + RET;
double dEt = EPO - EPON; if (dEt < 0) dEt = 0;
capture Hb_gdL     = Hb;
capture Retic_pct  = 100.0*RET/Hb;
capture Retic_abs  = RET*336.0;                       // 10^9/L (1 g/dL Hb ~ 0.336e12 RBC/L)
capture Bili_mgdL  = UCB + CONJ;
capture Bili_umolL = (UCB + CONJ)*17.1;
capture LDH_UL     = LDH;
capture Hapto_gL   = HP;
capture C4_gL      = C4;
capture C3_gL      = C3;
capture CP_activity_pct = 100.0*(1.0 - IMAX_SUT*pow(SUT1/VC_SUT, G_SUT)/(pow(IC50_SUT, G_SUT) + pow(SUT1/VC_SUT, G_SUT)))*C4/C4N;
capture IgM_gL     = IGM;
capture Clone_pct  = 100.0*(CB + CBR);
capture LPC_pct    = 100.0*CP;
capture Conc_RTX   = RTX1/V1_RTX;
capture Conc_SUT   = SUT1/VC_SUT;
capture Conc_PEG   = PEG/V_PEG;
capture Conc_BEN   = BEN/V_BEN;
capture C3_block_pct = 100.0*(1.0 - 1.0/(1.0 + (PEG/V_PEG)/KI_PEG));
capture FACIT      = FAC;
capture KH0_d      = KH0;
'

cad_mod <- mcode_cache("cad_qsp_v2", cad_code, quiet = TRUE) %>%
  update(end = 182, delta = 1, rtol = 1e-8, atol = 1e-10, maxsteps = 200000)

# ---------------------------------------------------------------------------
# Dosing helpers (doses in mg; BSA in m2)
# ---------------------------------------------------------------------------
bsa_of <- function(bw) 0.0235 * bw^0.51456 * 168^0.42246        # Gehan-George, 168 cm
sut_dose <- function(bw) ifelse(bw >= 75, 7500, 6500)

rtx_weekly4 <- function(bsa = 1.85, start = 0)
  ev(time = start, amt = 375 * bsa, cmt = "RTX1", ii = 7, addl = 3)

br_4cycles <- function(bsa = 1.85, start = 0, ben_mg_m2 = 90) {
  r <- ev(time = start, amt = 375 * bsa, cmt = "RTX1", ii = 28, addl = 3)
  b1 <- ev(time = start, amt = ben_mg_m2 * bsa, cmt = "BEN", ii = 28, addl = 3)
  b2 <- ev(time = start + 1, amt = ben_mg_m2 * bsa, cmt = "BEN", ii = 28, addl = 3)
  c(r, b1, b2)
}

sutimlimab <- function(bw = 70, start = 0, stop = 182) {
  d <- sut_dose(bw)
  n_maint <- max(floor((stop - start - 14) / 14), 0)
  ev(time = start, amt = d, cmt = "SUT1", ii = 7, addl = 1) +
    ev(time = start + 14, amt = d, cmt = "SUT1", ii = 14, addl = n_maint)
}

pegcetacoplan <- function(mg_day = 360, start = 0, stop = 336)
  ev(time = start, amt = mg_day, cmt = "PEGSC", ii = 1, addl = stop - start - 1)

cold_pulse <- function(time, size = 1.5) ev(time = time, amt = size, cmt = "COLD")
febrile    <- function(time, size = 1.5) ev(time = time, amt = size, cmt = "APR")
transfuse  <- function(time, units = 2) c(ev(time = time, amt = units, cmt = "RBC"),
                                          ev(time = time, amt = units, cmt = "TXU"))

# ---------------------------------------------------------------------------
# Scenarios (10)
# ---------------------------------------------------------------------------
scenario_list <- function(bw = 70) {
  bsa <- bsa_of(bw)
  list(
    "S1 Untreated (steady state)"                  = list(ev = NULL, p = list()),
    "S2 Untreated, seasonal cold +/-30% (winter at d0)" = list(ev = NULL, p = list(SEAS = 0.3)),
    "S3 Cold avoidance counselling"                = list(ev = NULL, p = list(AVOID = 1)),
    "S4 Febrile illness d30 (acute-phase C3/C4)"   = list(ev = febrile(30), p = list()),
    "S5 Rituximab 375 mg/m2 weekly x4"             = list(ev = rtx_weekly4(bsa), p = list()),
    "S6 Bendamustine-rituximab x4 cycles"          = list(ev = br_4cycles(bsa), p = list()),
    "S7 Sutimlimab 6.5/7.5 g d0, d7, q2w"          = list(ev = sutimlimab(bw, 0, 365), p = list()),
    "S8 Sutimlimab 1 y, stop (9-wk washout)"       = list(ev = sutimlimab(bw, 0, 351), p = list()),
    "S9 Pegcetacoplan 360 mg/d SC"                 = list(ev = pegcetacoplan(360, 0, 365), p = list()),
    "S10 Cold pulse d60, untreated"  = list(ev = cold_pulse(60), p = list()),
    "S11 Cold pulse d60 on sutimlimab"             = list(ev = sutimlimab(bw, 0, 365) + cold_pulse(60), p = list()),
    "S12 Sutimlimab bridge 6 mo + BR"              = list(ev = c(sutimlimab(bw, 0, 182), br_4cycles(bsa)), p = list())
  )
}

run_scenario <- function(sc, days = 365, delta = 1, mod = cad_mod, extra = list()) {
  pp <- modifyList(sc$p, extra)
  m <- if (length(pp)) param(mod, pp) else mod
  if (is.null(sc$ev)) out <- mrgsim(m, end = days, delta = delta)
  else out <- mrgsim(m, events = sc$ev, end = days, delta = delta)
  as.data.frame(out)
}

simulate_all <- function(days = 365, delta = 1, extra = list(), bw = 70) {
  sl <- scenario_list(bw)
  bind_rows(lapply(names(sl), function(n) run_scenario(sl[[n]], days, delta, extra = extra) %>%
                     mutate(scenario = n)))
}

# ---------------------------------------------------------------------------
# Virtual population (between-patient variability) for response rates
# ---------------------------------------------------------------------------
VPOP_OMEGA <- list(IGM0 = 0.6, KIG = 0.5, KR_MAX = 1.0, K_BEN = 0.6, SMAX = 0.4, F_AG = 0.6, F_RES = 1.0)
make_vpop <- function(n = 400, seed = 20261215, mod = cad_mod, om = VPOP_OMEGA) {
  set.seed(seed)
  p <- as.list(param(mod))
  hb <- pmin(pmax(rnorm(n, 9.3, 1.6), 5.5), 12.3)      # Berentsen 2020: mean 9.3, 27 % < 8
  data.frame(
    ID     = seq_len(n),
    HB0    = hb,
    IGM0   = p$IGM0 * exp(rnorm(n, 0, om$IGM0)),
    KIG    = p$KIG * exp(rnorm(n, 0, om$KIG)),
    KR_MAX = p$KR_MAX * exp(rnorm(n, 0, om$KR_MAX)),
    K_BEN  = p$K_BEN * exp(rnorm(n, 0, om$K_BEN)),
    SMAX   = p$SMAX * exp(rnorm(n, 0, om$SMAX)),
    F_AG   = pmin(pmax(p$F_AG * exp(rnorm(n, 0, om$F_AG)), 0.03), 0.6),
    F_RES  = pmin(p$F_RES * exp(rnorm(n, 0, om$F_RES)), 0.5),
    BW     = pmin(pmax(rnorm(n, 72, 13), 42), 120)
  )
}

vpop_events <- function(vp, regimen, days) {
  bind_rows(lapply(seq_len(nrow(vp)), function(i) {
    bw <- vp$BW[i]; bsa <- bsa_of(bw)
    e <- switch(regimen,
                RTX = rtx_weekly4(bsa),
                BR  = br_4cycles(bsa),
                SUT = sutimlimab(bw, 0, days),
                PEG = pegcetacoplan(sample(c(270, 360), 1), 0, days),
                NONE = ev(amt = 0, cmt = "TXU"))
    as.data.frame(e) %>% mutate(ID = vp$ID[i])
  }))
}

simulate_vpop <- function(vp, regimen, days, delta = 7, mod = cad_mod) {
  e <- vpop_events(vp, regimen, days)
  mod %>% idata_set(vp) %>% data_set(e) %>%
    mrgsim(end = days, delta = delta, obsonly = TRUE,
           carry_out = character(0), recover = character(0)) %>% as.data.frame()
}
