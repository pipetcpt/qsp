## =============================================================================
## Autoimmune polyendocrine syndrome type 1 (APS-1 / APECED) — QSP model v2.0
## 자가면역 다발성 내분비병증 1형 (APECED) 정량적 시스템 약리학 모델 (mrgsolve)
##
## v1.0 (2026-06) never ran: an apostrophe inside the single-quoted model string
## ended the string (R parse error), all 23 compartments were declared in both
## $CMT and $INIT, the scenario list used a field name that did not exist
## (sc$AIRE_sev), and the doses used rate = -2. Patched until it ran, the
## "healthy" initial state collapsed within a week (calcium 3.0 mg/dL, glucose
## 9 mg/dL, free T4 19 ng/dL) and no gland was ever destroyed in any arm
## (adrenal, parathyroid and thyroid function stayed at 100 % for 5 years).
## v2 is a rebuild; see aps_validation_report.md.
##
## Time unit: DAY, from birth (age in years = time / 365.25).
## Cortisol ug/dL (daily mean), ACTH pg/mL, plasma renin activity ng/mL/h,
## intact PTH pg/mL, total serum calcium and phosphate mg/dL, 1,25(OH)2D pg/mL,
## free T4 ng/dL, TSH mIU/L, HbA1c %, B cells % of normal. Gland masses,
## autoreactive effector pools and Candida burden are fractions (0-1);
## autoantibodies are assay indices (positive > 10).
##
## ODE states (44)
##   Drugs : HCG (hydrocortisone gut) · FCC (fludrocortisone) · CTG (calcitriol
##           gut) · PTHS (rhPTH(1-84) SC depot) · PALO (palopegteriparatide depot)
##           · P34 (released PTH(1-34), PTH(1-84)-equivalent pg/mL) · LTG
##           (levothyroxine gut) · RXG RXC (ruxolitinib) · FLC (fluconazole) ·
##           RTX (rituximab)
##   Hormones / minerals : COR ACTH REN · PTH CA PHO D3 · FT4 TSH · HBA
##   Immune : EA EP EB ET (autoreactive effector pools against adrenal cortex,
##           parathyroid, beta cells, thyroid) · EM (mucosal type-1 / IFN-gamma
##           response) · EIF (anti-cytokine humoral response) · BC (B cells)
##   Glands : ADR PTG BET THY · CAN (oral Candida burden)
##   Autoantibodies : A21 (21-hydroxylase) ANL (NALP5) AGD (GAD65) ATPO (TPO)
##                    AIFN (IFN-omega) AI22 (IL-22)
##   Diagnosis latches : DXA DXP DXT DXB DXC (time since diagnosis; drive
##           standard-of-care replacement when SOC = 1)
##
## Key sources: Ahonen 1990, Perheentupa 2006, Bruserud 2016 (natural history);
## Oikonomou 2024, Break 2021, Kisand 2010 (IFN-gamma, CMC); Alimohammadi 2008,
## Soderbergh 2004 (autoantibodies); Bornstein 2016, Brandi 2016, Mannstadt 2013,
## Khan 2023, Jonklaas 2014 (replacement). Full list: aps_references.md.
##
## Run `Rscript aps_mrgsolve_model.R` to compile, run the scenarios and the
## calibration suite, and write aps_calibration.csv / aps_scenarios.csv /
## aps_validation_output.txt.
## =============================================================================

suppressPackageStartupMessages(library(mrgsolve))

aps_code <- '
$PROB APS-1 / APECED QSP v2.0 (time = days from birth)

$PARAM
// ---- patient ----------------------------------------------------------------
WT = 70, AIRE = 0, GEN = 1,
GA = 1, GP = 1, GB = 1, GT = 1, GM = 1, GI = 1,
PA21 = 1, PNL = 1, PGD = 1, PTPO = 1, PIFN = 1, P22 = 1, WBC = 0.15,
// ---- autoimmunity: logistic expansion of escaped autoreactive clones ---------
G0A = 0.00105, G0P = 0.0021, G0B = 0.00026, G0T = 0.00034, G0M = 0.0042, G0I = 0.02,
KDA = 0.010, KRA = 0.0004, KDP = 0.010, KRP = 0.0002,
KDB = 0.006, KRB = 0.0002, KDT = 0.0005, KRT = 0.0006, TINF = 0.7,
KAB = 0.033, ABE = 0.02,
// ---- Candida ----------------------------------------------------------------
RC = 0.30, CIN = 0.0005, BARH = 0.5, WIL22 = 0.25,
// ---- HPA axis / renin -------------------------------------------------------
COR0 = 9, KC0 = 2, CSAT = 6, VCOR = 30, ACTH0 = 20, ECA = 60, GACTH = 2, KACTH = 100, ACTHMAX = 1500,
REN0 = 1.5, KREN = 1, RENMAX = 30, FCE = 1.6, FC50 = 0.2, VFC = 80, KFC = 4.75,
KAHC = 40, FHC = 0.96,
// ---- PTH / calcium / phosphate / calcitriol ---------------------------------
PTH0 = 40, KPTH = 250, CASP = 9.4, CAH = 30, VPTH = 5.9, KAPTH = 5.5, FPTH = 0.53,
KPAL = 0.277, FPAL = 1, P34EQ = 2.3, KP34 = 16.6, VP34 = 89,
DIET = 1000, GPAS = 0.08, GACT = 600, GKM = 600, D50 = 40, FSEC = 100,
BONE = 120, GFR = 1440, UFCA = 0.55, FEC = 0.05626, FEPTH = 0.75, FEP50 = 0.25, CAN6 = 6, VCA = 250,
D30 = 40, KD3 = 2.77, VD3 = 7.2, FCT = 0.7, KACT = 12,
PHO0 = 3.5, KPHO = 1,
// ---- thyroid ----------------------------------------------------------------
FT40 = 1.2, KT4 = 0.099, TSH0 = 2, TSLOPE = 7.7, TSHMAX = 150, KTSH = 0.7, TSHEC = 10,
FLT4 = 0.75, KALT4 = 12, T4UG = 0.0014,
// ---- glucose ----------------------------------------------------------------
G0 = 103, GEXP = 1.3, INSEFF = 0.5, KHBA = 0.0231,
// ---- drugs --------------------------------------------------------------------
KARX = 48, FRX = 0.95, VRX = 72, KRX = 5.9, RXIC50 = 30, RXMAX = 1,
VFL = 0.7, KFL = 0.554, FFL = 0.9, FLK = 1, FL50 = 1,
VRTX = 5, KRTX = 0.035, RTX50 = 1, KBK = 2, KBR = 0.0116,
// ---- regimens: zero-order daily inputs between start and stop (days) ---------
HC = 0, HC_ON = 0, HC_OFF = 1e9,
FC = 0, FC_ON = 0, FC_OFF = 1e9,
CTR = 0, CASUP = 0, CT_ON = 0, CT_OFF = 1e9,
RHPTH = 0, RH_ON = 0, RH_OFF = 1e9,
PALD = 0, PAL_ON = 0, PAL_OFF = 1e9,
LT4 = 0, LT_ON = 0, LT_OFF = 1e9,
INS = 0, INS_ON = 0, INS_OFF = 1e9,
RXD = 0, RX_ON = 0, RX_OFF = 1e9,
FLD = 0, FL_ON = 0, FL_OFF = 1e9,
// ---- standard of care on diagnosis (1 = on); PTHMODE 0 conventional, 1 rhPTH(1-84) 100 ug, 2 palopegteriparatide 18 ug
SOC = 0, PTHMODE = 0, SOC_HC = 20, SOC_FC = 0.1, SOC_CTR = 0.5, SOC_CA = 1500, SOC_LT4 = 1.6, SOC_INS = 0.6,
DXCOR = 5, DXCA = 8.4, DXTSH = 10, DXHBA = 6.5, DXCAN = 0.5

$INIT
HCG = 0, FCC = 0, CTG = 0, PTHS = 0, PALO = 0, P34 = 0, LTG = 0, RXG = 0, RXC = 0, FLC = 0, RTX = 0,
COR = 9, ACTH = 20, REN = 1.5, PTH = 40, CA = 9.4, PHO = 3.5, D3 = 40, FT4 = 1.2, TSH = 2, HBA = 5.2,
EA = 1e-4, EP = 1e-4, EB = 1e-4, ET = 1e-4, EM = 1e-4, EIF = 1e-4, BC = 100,
ADR = 1, PTG = 1, BET = 1, THY = 1, CAN = 0.001,
A21 = 0, ANL = 0, AGD = 0, ATPO = 0, AIFN = 0, AI22 = 0,
DXA = 0, DXP = 0, DXT = 0, DXB = 0, DXC = 0

$ODE
double t = SOLVERTIME;
// ---- drug effects --------------------------------------------------------------
double CRX  = RXC / VRX * 1000.0;                          // ng/mL
double IRX  = RXMAX * CRX / (RXIC50 + CRX);                // JAK1/2 block of IFN-gamma signalling
double CFL  = FLC / (VFL * WT);                            // mg/L
double EFL  = FLK * CFL / (FL50 + CFL);
double CRTX = RTX / VRTX;                                  // mg/L
double ERTX = CRTX / (RTX50 + CRTX);

// ---- autoreactive effector pools ----------------------------------------------
double DEF  = 1.0 - AIRE;
double BF   = 1.0 - WBC * (1.0 - BC / 100.0);              // B-cell help (small: T-cell disease)
double XP   = DEF * GEN * BF * (1.0 - IRX);
dxdt_EA  = G0A * GA * XP * EA * (1 - EA);
dxdt_EP  = G0P * GP * XP * EP * (1 - EP);
dxdt_EB  = G0B * GB * XP * EB * (1 - EB);
dxdt_ET  = G0T * GT * XP * ET * (1 - ET);
dxdt_EM  = G0M * GM * XP * EM * (1 - EM);
dxdt_EIF = G0I * GI * DEF * EIF * (1 - EIF);
double actA = EA * (1 - IRX);
double actP = EP * (1 - IRX);
double actB = EB * (1 - IRX);
double actT = ET * (1 - IRX);
double actM = EM * (1 - IRX);
dxdt_BC  = KBR * (100 - BC) - KBK * ERTX * BC;

// ---- glands (IFN-gamma-dependent T-cell injury; slow regeneration) -------------
dxdt_ADR = -KDA * actA * ADR + KRA * ADR * (1 - ADR);
dxdt_PTG = -KDP * actP * PTG + KRP * PTG * (1 - PTG);
dxdt_BET = -KDB * actB * BET + KRB * BET * (1 - BET);
dxdt_THY = -KDT * actT * THY + KRT * THY * (1 - THY);

// ---- autoantibodies (B-cell / plasma-cell output; markers, not effectors) -----
double BPL = 0.4 * BC / 100.0 + 0.6;
double BPI = 0.15 * BC / 100.0 + 0.85;                     // anti-cytokine: long-lived plasma cells
dxdt_A21  = KAB * (100 * PA21 * BPL * EA / (EA + ABE) - A21);
double DMP = (0.5 - PTG) / 0.4; if (DMP > 1) DMP = 1; if (DMP < 0) DMP = 0;  // NALP5 is intracellular: exposed once > 50 % of chief cells are destroyed
dxdt_ANL  = KAB * (100 * PNL  * BPL * EP / (EP + ABE) * DMP - ANL);
double EG = 0.3 * EB + 0.7 * EM;                              // GAD65: beta cells + enteroendocrine (mucosal) target
dxdt_AGD  = KAB * (100 * PGD  * BPL * EG / (EG + ABE) - AGD);
dxdt_ATPO = KAB * (100 * PTPO * BPL * ET / (ET + ABE) - ATPO);
dxdt_AIFN = KAB * (100 * PIFN * BPI * EIF / (EIF + ABE) - AIFN);
dxdt_AI22 = KAB * (100 * P22  * BPI * EIF / (EIF + ABE) - AI22);

// ---- chronic mucocutaneous candidiasis -----------------------------------------
double BAR = pow(actM, 3) / (pow(actM, 3) + pow(BARH, 3));   // IFN-gamma barrier damage
double N22 = AI22 / (AI22 + 20.0);                            // IL-22 neutralisation
double SUS = 0.05 + 0.65 * BAR + WIL22 * N22;
dxdt_CAN = RC * CAN * (1 - CAN) * SUS - RC * (1 - SUS) * CAN - EFL * CAN + CIN * (1 - CAN);

// ---- standard-of-care switches -------------------------------------------------
// latch: once DX > 1e-8 it keeps counting; treatment starts 15 min after diagnosis and ramps in
// over one day, so it cannot push the trigger variable back across its threshold before the latch holds
double sA = SOC > 0 ? (DXA < 0.01 ? 0.0 : (DXA > 1.01 ? 1.0 : DXA - 0.01)) : 0.0;
double sP = SOC > 0 ? (DXP < 0.01 ? 0.0 : (DXP > 1.01 ? 1.0 : DXP - 0.01)) : 0.0;
double sT = SOC > 0 ? (DXT < 0.01 ? 0.0 : (DXT > 1.01 ? 1.0 : DXT - 0.01)) : 0.0;
double sB = SOC > 0 ? (DXB < 0.01 ? 0.0 : (DXB > 1.01 ? 1.0 : DXB - 0.01)) : 0.0;
double onHC = (t >= HC_ON && t < HC_OFF) ? 1.0 : 0.0;
double onFC = (t >= FC_ON && t < FC_OFF) ? 1.0 : 0.0;
double onCT = (t >= CT_ON && t < CT_OFF) ? 1.0 : 0.0;
double onRH = (t >= RH_ON && t < RH_OFF) ? 1.0 : 0.0;
double onPL = (t >= PAL_ON && t < PAL_OFF) ? 1.0 : 0.0;
double onLT = (t >= LT_ON && t < LT_OFF) ? 1.0 : 0.0;
double onIN = (t >= INS_ON && t < INS_OFF) ? 1.0 : 0.0;
double onRX = (t >= RX_ON && t < RX_OFF) ? 1.0 : 0.0;
double onFL = (t >= FL_ON && t < FL_OFF) ? 1.0 : 0.0;
double inHC  = HC * onHC + SOC_HC * sA;                                  // mg/day
double inFC  = (FC * onFC + SOC_FC * sA) * 1000.0;                       // ug/day
double inCT  = CTR * onCT + (PTHMODE == 0 ? SOC_CTR * sP : 0.0);         // ug/day calcitriol
double inCA  = CASUP * onCT + (PTHMODE == 0 ? SOC_CA * sP : 0.0);        // mg/day elemental Ca
double inRH  = RHPTH * onRH + (PTHMODE == 1 ? 100.0 * sP : 0.0);         // ug/day rhPTH(1-84)
double inPL  = PALD * onPL + (PTHMODE == 2 ? 18.0 * sP : 0.0);           // ug/day PTH(1-34) as palopegteriparatide
double inLT  = LT4 * onLT + SOC_LT4 * WT * sT;                           // ug/day
double insU  = INS * onIN + SOC_INS * WT * sB;                           // U/day

// ---- drug depots ---------------------------------------------------------------
dxdt_HCG  = inHC - KAHC * HCG;
dxdt_FCC  = inFC - KFC * FCC;
dxdt_CTG  = inCT - KACT * CTG;
dxdt_PTHS = inRH - KAPTH * PTHS;
dxdt_PALO = inPL - KPAL * PALO;
dxdt_P34  = KPAL * PALO * FPAL * P34EQ * 1000.0 / VP34 - KP34 * P34;
dxdt_LTG  = inLT - KALT4 * LTG;
dxdt_RXG  = RXD * onRX - KARX * RXG;
dxdt_RXC  = KARX * RXG * FRX - KRX * RXC;
dxdt_FLC  = FLD * onFL * FFL - KFL * FLC;
dxdt_RTX  = -KRTX * RTX;

// ---- HPA axis and mineralocorticoid ---------------------------------------------
double SA   = ACTH / (ACTH + ECA);
double SA0  = ACTH0 / (ACTH0 + ECA);
// clearance rises with concentration as CBG saturates: CL = KC0 * VCOR * (1 + COR / CSAT)
double CORp = COR > 0 ? COR : 0;
dxdt_COR  = KC0 * (1 + COR0 / CSAT) * COR0 * ADR * SA / SA0 + KAHC * HCG * FHC / VCOR * 100.0 - KC0 * (1 + CORp / CSAT) * COR;
double CORc = COR > 0.3 ? COR : 0.3;
double AT   = ACTH0 * pow(COR0 / CORc, GACTH);
if (AT > ACTHMAX) AT = ACTHMAX;
dxdt_ACTH = KACTH * (AT - ACTH);
double RR   = REN / REN0; if (RR > 5) RR = 5;
double ALD  = ADR * pow(RR, 0.7);                              // aldosterone, fraction of normal
double CFC  = FCC / VFC;                                       // ng/mL
double MCA  = ALD + FCE * CFC / (FC50 + CFC);
double MCc  = MCA > 0.01 ? MCA : 0.01;
double RT   = REN0 * pow(MCc, -1.5); if (RT > RENMAX) RT = RENMAX;
dxdt_REN  = KREN * (RT - REN);

// ---- parathyroid, calcium, phosphate, calcitriol --------------------------------
double FCA  = 0.1 + 4.9 / (1 + pow(CA / CASP, CAH));
double FCA0 = 0.1 + 4.9 / 2.0;
dxdt_PTH  = KPTH * PTH0 * PTG * FCA / FCA0 + KAPTH * PTHS * FPTH * 1000.0 / VPTH - KPTH * PTH;
double PAR  = (PTH + P34) / PTH0;                              // PTH receptor activity, fraction of normal
double LOAD = DIET + inCA;
double GUT  = GPAS * LOAD + GACT * D3 / (D3 + D50) * LOAD / (LOAD + GKM) - FSEC;
double NB   = BONE * (0.6 + 0.8 * PAR / (1 + PAR) - 1.0);
double FE   = FEC * (1 - FEPTH * PAR / (FEP50 + PAR)) * pow(CA / CASP, CAN6);
double UCA  = GFR * UFCA * CA * FE;                            // mg/day
dxdt_CA   = (GUT + NB - UCA) / VCA;
double PHc  = PHO > 0.5 ? PHO : 0.5;
double GD   = (0.5 + 0.5 * 2 * PAR / (1 + PAR)) * sqrt(PHO0 / PHc);
dxdt_D3   = KD3 * (D30 * GD - D3) + KACT * CTG * FCT * 1000.0 / VD3;
double PHT  = PHO0 * pow(1.3 / (PAR + 0.3), 0.35) * pow((D3 > 1 ? D3 : 1) / D30, 0.1);
dxdt_PHO  = KPHO * (PHT - PHO);

// ---- thyroid ---------------------------------------------------------------------
double ST   = TSH / (TSH + TSHEC);
double ST0  = TSH0 / (TSH0 + TSHEC);
double TOUT = THY * (1 - TINF * actT);                          // reversible inflammatory hypofunction
dxdt_FT4  = KT4 * FT40 * TOUT * ST / ST0 + KALT4 * LTG * FLT4 * T4UG - KT4 * FT4;
double TT   = TSH0 * exp(-TSLOPE * (FT4 - FT40));
if (TT > TSHMAX) TT = TSHMAX;
dxdt_TSH  = KTSH * (TT - TSH);

// ---- glucose / HbA1c ----------------------------------------------------------------
double SUP  = 1.1 * BET / (BET + 0.1) + INSEFF * insU / (0.6 * WT);
double DEM  = 1 + 0.2 * (COR / COR0 - 1); if (DEM < 0.7) DEM = 0.7;
double SUPc = SUP > 0.05 ? SUP : 0.05;
double GLU  = G0 * pow(DEM / SUPc, GEXP); if (GLU > 400) GLU = 400;
dxdt_HBA  = KHBA * ((GLU + 46.7) / 28.7 - HBA);

// ---- diagnosis latches (time since diagnosis) -------------------------------------------
dxdt_DXA = (DXA > 1e-8 || (COR < DXCOR && HC == 0)) ? 1.0 : 0.0;
dxdt_DXP = (DXP > 1e-8 || (CA < DXCA && CTR == 0 && RHPTH == 0 && PALD == 0)) ? 1.0 : 0.0;
dxdt_DXT = (DXT > 1e-8 || (TSH > DXTSH && LT4 == 0)) ? 1.0 : 0.0;
dxdt_DXB = (DXB > 1e-8 || (HBA >= DXHBA && INS == 0)) ? 1.0 : 0.0;
dxdt_DXC = (DXC > 1e-8 || CAN > DXCAN) ? 1.0 : 0.0;

$TABLE
double CRXo = RXC / VRX * 1000.0;
double PARo = (PTH + P34) / PTH0;
double FEo  = FEC * (1 - FEPTH * PARo / (FEP50 + PARo)) * pow(CA / CASP, CAN6);
double SUPo = 1.1 * BET / (BET + 0.1);
capture AGE   = TIME / 365.25;
capture RUXC  = CRXo;
capture FLUC  = FLC / (VFL * WT);
capture RTXC  = RTX / VRTX;
capture PTHACT = PARo * 100;
capture UCA24 = GFR * UFCA * CA * FEo;
capture ALDO  = ADR * pow((REN / REN0 > 5 ? 5 : REN / REN0), 0.7) * 100;
capture IFNG  = (EM + EA + EP + ET + EB) / 5 * (1 - RXMAX * CRXo / (RXIC50 + CRXo)) * 100;
capture CMC   = CAN > DXCAN ? 1 : 0;
capture PAI   = DXA > 0.001 ? 1 : 0;
capture HPT   = DXP > 0.001 ? 1 : 0;
capture HYPOT = DXT > 0.001 ? 1 : 0;
capture T1D   = DXB > 0.001 ? 1 : 0;
capture NCOMP = CMC + PAI + HPT + HYPOT + T1D;
'

.aps_cache <- new.env()
aps_model <- function() {
  if (is.null(.aps_cache$mod)) .aps_cache$mod <- mrgsolve::mcode("aps_v2", aps_code, quiet = TRUE)
  .aps_cache$mod
}
STATE_NAMES <- c("HCG","FCC","CTG","PTHS","PALO","P34","LTG","RXG","RXC","FLC","RTX",
                 "COR","ACTH","REN","PTH","CA","PHO","D3","FT4","TSH","HBA",
                 "EA","EP","EB","ET","EM","EIF","BC","ADR","PTG","BET","THY","CAN",
                 "A21","ANL","AGD","ATPO","AIFN","AI22","DXA","DXP","DXT","DXB","DXC")
YR <- 365.25

## -----------------------------------------------------------------------------
## Simulation helpers
## -----------------------------------------------------------------------------
aps_run <- function(par = list(), events = NULL, init = NULL, end = 40 * YR, delta = 30, add = numeric(0)) {
  m <- aps_model()
  par <- par[!duplicated(names(par), fromLast = TRUE)]
  par <- par[names(par) %in% names(mrgsolve::param(m))]
  if (length(par)) m <- mrgsolve::param(m, par)
  if (!is.null(init)) m <- mrgsolve::init(m, as.list(init))
  sw <- unlist(par[grepl("_(ON|OFF)$", names(par))]); sw <- sw[sw > 0 & sw < end]
  tg <- sort(unique(c(seq(0, end, by = delta), end, add, sw)))
  out <- if (is.null(events)) mrgsolve::mrgsim(m, tgrid = tg, end = -1, obsonly = TRUE, maxsteps = 1e6)
         else mrgsolve::mrgsim(m, events = events, tgrid = tg, end = -1, obsonly = TRUE, maxsteps = 1e6)
  as.data.frame(out)
}
## state at time t of a run, as a named vector usable as init
aps_state <- function(sim, t = max(sim$time)) {
  r <- sim[which.min(abs(sim$time - t)), ]
  setNames(as.numeric(r[STATE_NAMES]), STATE_NAMES)
}
## parameters of the reference patient (all expansion multipliers 1)
aps_ref_par <- function() list(WT = 70, AIRE = 0, GEN = 1, GA = 1, GP = 1, GB = 1, GT = 1, GM = 1, GI = 1)

## -----------------------------------------------------------------------------
## Virtual population: patients with biallelic AIRE loss, followed from birth.
##   GEN   shared severity (genotype / background), lognormal sd 0.35
##   GA..GM organ-specific expansion rates (HLA, antigen dose), lognormal
##   PA21 PNL PGD PTPO PIFN P22 antibody propensities (NALP5 positive in
##   ~ half of hypoparathyroid patients; IFN-omega antibody in ~ 97 %)
## Calibrated to Ahonen 1990, Perheentupa 2006 and Bruserud 2016 (see aps_validate).
## -----------------------------------------------------------------------------
aps_vpop <- function(n = 500, seed = 1990) {
  set.seed(seed)
  ln <- function(med, sd) med * exp(rnorm(n, 0, sd))
  data.frame(ID = seq_len(n), WT = 70, AIRE = 0,
             GEN = ln(1, 0.35),
             GA = ln(1, 0.85), GP = ln(1, 1.25), GB = ln(1, 0.75), GT = ln(1, 1.0),
             GM = ln(1, 1.0), GI = ln(1, 0.5),
             PA21 = ln(0.35, 1.2), PNL = ln(0.10, 1.5), PGD = ln(0.07, 1.3), PTPO = ln(0.3, 1.2),
             PIFN = ifelse(runif(n) < 0.03, 0.02, ln(1, 0.3)), P22 = ifelse(runif(n) < 0.09, 0.02, ln(1, 0.4)))
}
aps_sim_pop <- function(id, par = list(), end = 40 * YR, delta = 30, events = NULL) {
  m <- aps_model()
  par <- par[names(par) %in% names(mrgsolve::param(m))]
  if (length(par)) m <- mrgsolve::param(m, par)
  tg <- sort(unique(c(seq(0, end, by = delta), end)))
  if (is.null(events))
    as.data.frame(mrgsolve::mrgsim(m, idata = id, tgrid = tg, end = -1, obsonly = TRUE, maxsteps = 1e6))
  else
    as.data.frame(mrgsolve::mrgsim(m, idata = id, events = events, tgrid = tg, end = -1, obsonly = TRUE, maxsteps = 1e6))
}
## onset ages (years) from the diagnosis latches at the end of a run; Inf if never
aps_onsets <- function(sim) {
  e <- sim[sim$time == max(sim$time), ]
  e <- e[order(e$ID), ]
  T <- max(sim$time)
  f <- function(v) ifelse(v > 0.001, (T - v) / YR, Inf)
  data.frame(ID = e$ID, CMC = f(e$DXC), HPT = f(e$DXP), PAI = f(e$DXA), HYPOT = f(e$DXT), T1D = f(e$DXB),
             A21 = e$A21, ANL = e$ANL, AGD = e$AGD, ATPO = e$ATPO, AIFN = e$AIFN, AI22 = e$AI22)
}

## -----------------------------------------------------------------------------
## Regimens (adult, mg or ug per day unless stated)
##   Hydrocortisone 15-25 mg/day + fludrocortisone 0.05-0.2 mg (Bornstein 2016)
##   Conventional hypoparathyroidism therapy: calcitriol 0.25-1 ug + calcium
##   1-2 g/day (Brandi 2016); rhPTH(1-84) 50-100 ug SC daily (REPLACE,
##   Mannstadt 2013); palopegteriparatide 18 ug/day start, titrated 6-60 ug
##   (PaTHway, Khan 2023); levothyroxine 1.6 ug/kg; insulin ~ 0.6 U/kg/day;
##   ruxolitinib 5-20 mg BID (Oikonomou 2024); fluconazole 100 mg/day;
##   rituximab 1 g x 2.
## Oral and SC drugs enter as zero-order daily input in the long simulations;
## aps_pk_events() gives discrete doses for the PK tab.
## -----------------------------------------------------------------------------
aps_rtx <- function(t0, mg = 1000, n = 2, interval = 14)
  mrgsolve::ev(time = t0 + (seq_len(n) - 1) * interval, amt = mg, cmt = "RTX")
aps_pk_events <- function(drug, days = 7, t0 = 0) {
  n <- days
  switch(drug,
    hc   = c(mrgsolve::ev(time = t0, amt = 10, cmt = "HCG", ii = 1, addl = n - 1),
             mrgsolve::ev(time = t0 + 0.25, amt = 5, cmt = "HCG", ii = 1, addl = n - 1),
             mrgsolve::ev(time = t0 + 0.42, amt = 5, cmt = "HCG", ii = 1, addl = n - 1)),
    rhpth = mrgsolve::ev(time = t0, amt = 100, cmt = "PTHS", ii = 1, addl = n - 1),
    palo = mrgsolve::ev(time = t0, amt = 18, cmt = "PALO", ii = 1, addl = n - 1),
    rux  = mrgsolve::ev(time = t0, amt = 10, cmt = "RXG", ii = 0.5, addl = 2 * n - 1),
    fluc = mrgsolve::ev(time = t0, amt = 100 * 0.9, cmt = "FLC", ii = 1, addl = n - 1),
    lt4  = mrgsolve::ev(time = t0, amt = 112, cmt = "LTG", ii = 1, addl = n - 1),
    rtx  = aps_rtx(t0))
}

## -----------------------------------------------------------------------------
## run from an adult state for `days` with a regimen list (no automatic SOC)
aps_adult_run <- function(init, reg = list(), days = 365, delta = 1, par = list(), events = NULL) {
  base <- c(aps_ref_par(), GA = 3, GP = 3, GB = 3, GT = 3, GM = 2, SOC = 0)
  ini <- init; ini[c("DXA","DXP","DXT","DXB","DXC")] <- 0
  o <- aps_run(par = c(base, par, reg), init = ini, end = days, delta = delta, events = events)
  o
}

## -----------------------------------------------------------------------------
## Scenarios (reference patient followed from birth to age 40)
## -----------------------------------------------------------------------------
aps_scenario_defs <- function() data.frame(
  id = c("untreated", "soc_conv", "soc_rhpth", "soc_palo", "rux_early", "rux_late", "rtx", "fluc", "healthy"),
  label = c("No treatment (natural history)",
            "Standard of care on diagnosis (HC+FC, calcitriol+Ca, LT4, insulin)",
            "Standard of care with rhPTH(1-84) 100 ug for hypoparathyroidism",
            "Standard of care with palopegteriparatide 18 ug for hypoparathyroidism",
            "Standard of care + ruxolitinib 10 mg BID from age 6 (pre-emptive)",
            "Standard of care + ruxolitinib 10 mg BID from age 20",
            "Standard of care + rituximab 1 g x2 at age 6 and every 6 months to age 10",
            "Standard of care + fluconazole 100 mg/day from age 5 to 10",
            "AIRE-sufficient control"),
  stringsAsFactors = FALSE)
aps_scenario_par <- function(sid) {
  base <- c(aps_ref_par(), SOC = 1)
  switch(sid,
    untreated = c(aps_ref_par(), SOC = 0),
    soc_conv  = base,
    soc_rhpth = c(base, PTHMODE = 1),
    soc_palo  = c(base, PTHMODE = 2),
    rux_early = c(base, RXD = 20, RX_ON = 6 * YR),
    rux_late  = c(base, RXD = 20, RX_ON = 20 * YR),
    rtx       = base,
    fluc      = c(base, FLD = 100, FL_ON = 5 * YR, FL_OFF = 10 * YR),
    healthy   = c(aps_ref_par(), AIRE = 1, SOC = 1))
}
aps_scenario_events <- function(sid) {
  if (sid != "rtx") return(NULL)
  Reduce(c, lapply(seq(6, 9.5, by = 0.5), function(a) aps_rtx(a * YR)))
}
aps_scenario_run <- function(sid, end = 40 * YR, delta = 30) {
  o <- aps_run(par = aps_scenario_par(sid), events = aps_scenario_events(sid), end = end, delta = delta)
  o$scenario <- sid
  o
}
aps_scenarios <- function(end = 40 * YR, delta = 30)
  do.call(rbind, lapply(aps_scenario_defs()$id, aps_scenario_run, end = end, delta = delta))
aps_scenario_summary <- function(sc = aps_scenarios()) {
  defs <- aps_scenario_defs()
  do.call(rbind, lapply(defs$id, function(s) {
    d <- sc[sc$scenario == s, ]; e <- d[d$time == max(d$time), ]
    on <- function(v) if (e[[v]] > 0.001) round((max(d$time) - e[[v]]) / YR, 1) else NA
    data.frame(scenario = s, label = defs$label[defs$id == s],
               CMC_onset_y = on("DXC"), HPT_onset_y = on("DXP"), PAI_onset_y = on("DXA"),
               HYPOT_onset_y = on("DXT"), T1D_onset_y = on("DXB"),
               CMC_active_age40 = e$CMC, components_age40 = e$NCOMP,
               ADR_40 = round(e$ADR, 3), PTG_40 = round(e$PTG, 3), BET_40 = round(e$BET, 3), THY_40 = round(e$THY, 3),
               cortisol_40 = round(e$COR, 1), Ca_40 = round(e$CA, 2), uCa_40 = round(e$UCA24), phos_40 = round(e$PHO, 2),
               FT4_40 = round(e$FT4, 2), TSH_40 = round(e$TSH, 2), HbA1c_40 = round(e$HBA, 2),
               stringsAsFactors = FALSE)
  }))
}

## =============================================================================
## Calibration and validation suite
##   type: structural · fitted (population tuned to it) · held-out (not used in
##   tuning) · revised (failed on the first full run and led to a model change,
##   so no longer independent) · falsifier (a result the model must NOT produce) · pk
## =============================================================================
.chk <- function(id, type, target, source, value, lo, hi, unit = "") {
  data.frame(id = id, type = type, target = target, source = source,
             model = signif(value, 4), low = lo, high = hi, unit = unit,
             pass = is.finite(value) && value >= lo && value <= hi, stringsAsFactors = FALSE)
}
## adult (age 25) with destroyed adrenal and parathyroid glands, taken from a severe natural history
aps_adult_state <- function(age = 25, extra = list()) {
  p <- c(aps_ref_par(), GA = 3, GP = 3, GB = 3, GT = 3, GM = 2, SOC = 1, extra)
  aps_state(aps_run(par = p, end = age * YR, delta = YR))
}
aps_validate <- function(write = TRUE, path = NULL, n = 500) {
  if (is.null(path)) path <- if (exists(".aps_dir")) .aps_dir else "."
  R <- list(); add <- function(x) R[[length(R) + 1]] <<- x

  ## ---- structural ---------------------------------------------------------------
  h <- aps_run(par = c(aps_ref_par(), AIRE = 1, SOC = 1), end = 40 * YR, delta = 10 * YR)
  e <- h[nrow(h), ]
  drift <- max(abs(c(e$COR / 9, e$CA / 9.4, e$FT4 / 1.2, e$PTH / 40, e$HBA / 5.2) - 1)) * 100
  add(.chk("S1", "structural", "AIRE-sufficient control: hormone drift over 40 y", "steady state by construction", drift, 0, 1, "%"))
  add(.chk("S2", "structural", "AIRE-sufficient control: components by age 40", "AIRE loss is required for disease", e$NCOMP, 0, 0, "n"))
  bal <- with(e, { L <- 1000; G <- 0.08 * L + 600 * D3 / (D3 + 40) * L / (L + 600) - 100
                   NB <- 120 * (0.6 + 0.8 * PTHACT / 100 / (1 + PTHACT / 100) - 1); (G + NB - UCA24) / UCA24 * 100 })
  add(.chk("S3", "structural", "Calcium balance (gut + bone - urine) at steady state", "mass balance", abs(bal), 0, 1, "%"))
  add(.chk("S4", "structural", "Endogenous cortisol production rate", "Esteban 1991 (9.9 +/- 2.7 mg/day)",
           2 * (1 + 9 / 6) * 9 * 300 / 1000, 7, 15, "mg/day"))

  ## ---- natural history (population followed from birth with standard of care) ----
  pop <- aps_vpop(n)
  sim <- aps_sim_pop(pop, par = list(SOC = 1), delta = 365)
  on <- aps_onsets(sim)
  stopifnot(all(is.finite(as.matrix(sim[, STATE_NAMES]))))
  prev <- function(k) mean(is.finite(on[[k]])) * 100
  med  <- function(k) median(on[[k]][is.finite(on[[k]])])
  add(.chk("F1", "fitted", "CMC by age 40", "Ahonen 1990 (100 %); Bruserud 2016 (77 %)", prev("CMC"), 77, 100, "%"))
  add(.chk("F2", "fitted", "CMC median onset age", "Bruserud 2016 (7.5 y); Perheentupa 2006", med("CMC"), 2, 10, "y"))
  add(.chk("F3", "fitted", "Hypoparathyroidism by age 40", "Ahonen 1990 (79 %); Bruserud 2016 (73 %)", prev("HPT"), 70, 90, "%"))
  add(.chk("F4", "fitted", "Hypoparathyroidism median onset age", "Bruserud 2016 (9 y)", med("HPT"), 6, 12, "y"))
  add(.chk("F5", "fitted", "Primary adrenal insufficiency by age 40", "Ahonen 1990 (72 %); Bruserud 2016 (63 %)", prev("PAI"), 60, 85, "%"))
  add(.chk("F6", "fitted", "Adrenal insufficiency median onset age", "Bruserud 2016 (13 y)", med("PAI"), 10, 18, "y"))
  add(.chk("F7", "fitted", "Hypothyroidism by age 40", "Bruserud 2016 (19 %)", prev("HYPOT"), 10, 30, "%"))
  add(.chk("F8", "fitted", "Hypothyroidism median onset age", "Bruserud 2016 (22 y, range 13-51)", med("HYPOT"), 15, 32, "y"))
  add(.chk("F9", "fitted", "Type 1 diabetes by age 40", "Bruserud 2016 (8 %); Perheentupa 2006 (common toward middle age)", prev("T1D"), 4, 25, "%"))
  add(.chk("F10", "fitted", "Type 1 diabetes median onset age", "Bruserud 2016 (33 y, range 23-54)", med("T1D"), 20, 40, "y"))

  first <- apply(on[, c("CMC","HPT","PAI","HYPOT","T1D")], 1, function(r) if (all(!is.finite(r))) "none" else names(r)[which.min(r)])
  add(.chk("H1", "held-out", "First manifestation is CMC", "Perheentupa 2006 (60 %); Ahonen 1990 (60 %)", mean(first == "CMC") * 100, 45, 70, "%"))
  add(.chk("H2", "held-out", "First manifestation is hypoparathyroidism", "Perheentupa 2006 (32 %); Bruserud 2016 (32 %)", mean(first == "HPT") * 100, 20, 40, "%"))
  add(.chk("H3", "held-out", "First manifestation is adrenal insufficiency", "Perheentupa 2006 (5 %)", mean(first == "PAI") * 100, 2, 15, "%"))
  nendo <- rowSums(is.finite(as.matrix(on[, c("HPT","PAI","HYPOT","T1D")])))
  add(.chk("H4", "held-out", "Two or more endocrine deficiencies by age 40", "Ahonen 1990 (multiple deficiencies in half)", mean(nendo >= 2) * 100, 40, 80, "%"))
  add(.chk("H5", "held-out", "Anti-IFN-omega antibody positive", "Bruserud 2016 (49/52); Orlova 2017 (111/112); Meager 2006", mean(on$AIFN > 10) * 100, 90, 100, "%"))
  add(.chk("H6", "held-out", "Anti-IL-22 antibody positive", "Kisand 2010 (91 %)", mean(on$AI22 > 10) * 100, 80, 97, "%"))
  hp <- is.finite(on$HPT)
  add(.chk("H7", "held-out", "NALP5 antibody among hypoparathyroid patients", "Alimohammadi 2008 (49 %); Bruserud 2016 (49 %)", mean(on$ANL[hp] > 10) * 100, 35, 65, "%"))
  add(.chk("H8", "revised", "NALP5 antibody among patients without hypoparathyroidism", "Alimohammadi 2008 (0 %)", if (any(!hp)) mean(on$ANL[!hp] > 10) * 100 else 0, 0, 10, "%"))
  a21 <- on$A21 > 10; pai <- is.finite(on$PAI)
  or21 <- (sum(a21 & pai) + 0.5) * (sum(!a21 & !pai) + 0.5) / ((sum(a21 & !pai) + 0.5) * (sum(!a21 & pai) + 0.5))
  add(.chk("H9", "held-out", "Odds ratio of 21-hydroxylase antibody for adrenal insufficiency", "Soderbergh 2004 (OR 7.8)", or21, 3, 30, "OR"))
  add(.chk("H10", "held-out", "GAD65 antibody positive", "Bruserud 2016 (22/52 = 42 %)", mean(on$AGD > 10) * 100, 30, 55, "%"))
  add(.chk("H11", "held-out", "GAD65-positive / type 1 diabetes ratio", "Bruserud 2016 (22 vs 4); Soderbergh 2004 (GAD65 tracks intestinal disease)",
           mean(on$AGD > 10) / max(mean(is.finite(on$T1D)), 1e-6), 1.8, 8, "ratio"))

  ## ---- endocrine physiology and replacement (adult, glands destroyed) ----------------
  ini <- aps_adult_state(25)
  u <- aps_adult_run(ini, list(LT4 = 112, INS = 42, CTR = 0.5, CASUP = 1500), days = 120, delta = 5)
  ue <- u[nrow(u), ]
  add(.chk("H12", "held-out", "Untreated adrenal failure: cortisol", "Bornstein 2016 (morning cortisol < 5 ug/dL)", ue$COR, 0, 5, "ug/dL"))
  add(.chk("H13", "held-out", "Untreated adrenal failure: ACTH", "Bornstein 2016 (> 2 x ULN, > 100 pg/mL)", ue$ACTH, 100, 2000, "pg/mL"))
  add(.chk("H14", "held-out", "Untreated adrenal failure: plasma renin activity / normal", "Bornstein 2016 (raised renin)", ue$REN / 1.5, 3, 30, "x"))
  stage <- function(a) { r <- aps_run(par = c(aps_ref_par(), SOC = 0, AIRE = 1), init = c(ADR = a), end = 30, delta = 30); r[nrow(r), ] }
  s2 <- stage(0.40); s3 <- stage(0.25)
  add(.chk("H15", "held-out", "Stage 2 (40 % cortex left): renin raised (> 1.5 x) while ACTH is still normal (< 46)", "Betterle 2002 (zona glomerulosa fails first)",
           (s2$REN / 1.5 > 1.5) * (s2$ACTH < 46), 1, 1, "yes"))
  add(.chk("H16", "held-out", "Stage 3 (25 % cortex left): ACTH raised (> 46) while cortisol >= 5", "Betterle 2002 (raised ACTH, normal basal cortisol)",
           (s3$ACTH > 46) * (s3$COR >= 5), 1, 1, "yes"))
  pk <- aps_adult_run(ini, list(FC = 0.1, CTR = 0.5, CASUP = 1500, LT4 = 112, INS = 42), days = 7, delta = 1 / 96, events = aps_pk_events("hc", 7))
  d <- pk[pk$time >= 6 & pk$time < 7, ]
  add(.chk("P1", "pk", "Hydrocortisone 10 mg: peak cortisol", "Mah 2004 (weight-adjusted dosing, peaks ~ 15-30 ug/dL)", max(d$COR), 15, 32, "ug/dL"))
  add(.chk("P2", "pk", "Hydrocortisone tmax", "Mah 2004 (~ 1 h)", (d$time[which.max(d$COR)] - 6) * 24, 0.5, 2, "h"))
  hc <- aps_adult_run(ini, list(HC = 20, FC = 0.1, CTR = 0.5, CASUP = 1500, LT4 = 112, INS = 42), days = 120, delta = 5)
  he <- hc[nrow(hc), ]
  add(.chk("H17", "held-out", "Hydrocortisone 20 mg/day: daily mean cortisol / healthy", "Bornstein 2016 (15-25 mg/day approximates production)", he$COR / 9 * 100, 70, 140, "%"))
  add(.chk("H18", "held-out", "Hydrocortisone 10/5/5 mg: daily mean cortisol / healthy", "Mah 2004; Bornstein 2016", mean(d$COR) / 9 * 100, 70, 140, "%"))
  add(.chk("H19", "held-out", "Fludrocortisone 0.1 mg: renin / normal", "Bornstein 2016 (titrate renin to upper normal)", he$REN / 1.5, 0.5, 2.5, "x"))
  hp0 <- u[nrow(u), ]
  un <- aps_adult_run(ini, list(HC = 20, FC = 0.1, LT4 = 112, INS = 42), days = 120, delta = 5); un <- un[nrow(un), ]
  add(.chk("H20", "held-out", "Untreated hypoparathyroidism: serum calcium", "Brandi 2016; Mitchell 2012", un$CA, 6, 7.5, "mg/dL"))
  add(.chk("H21", "held-out", "Untreated hypoparathyroidism: phosphate", "Brandi 2016 (hyperphosphataemia)", un$PHO, 4.6, 7, "mg/dL"))
  add(.chk("H22", "held-out", "Conventional therapy (calcitriol 0.5 ug + Ca 1.5 g): calcium", "Brandi 2016 (target low-normal); Mitchell 2012 (7.5-9.5 in 88 %)", he$CA, 8, 9.5, "mg/dL"))
  add(.chk("H23", "held-out", "Conventional therapy: 24-h urine calcium", "Mitchell 2012 (38 % > 300 mg/day)", he$UCA24, 220, 380, "mg/day"))
  add(.chk("H24", "held-out", "Conventional therapy: phosphate stays high", "Mannstadt 2013; Khan 2023 (baseline phosphate upper-normal)", he$PHO, 4.3, 6.5, "mg/dL"))
  rh <- aps_adult_run(ini, list(HC = 20, FC = 0.1, RHPTH = 100, CTR = 0.25, CASUP = 750, LT4 = 112, INS = 42), days = 168, delta = 7)
  re <- rh[nrow(rh), ]
  add(.chk("H25", "held-out", "rhPTH(1-84) 100 ug with calcitriol and calcium halved: calcium >= conventional baseline and <= ULN", "Mannstadt 2013 REPLACE (primary endpoint criterion)",
           (re$CA >= he$CA - 0.05) * (re$CA <= 10.6), 1, 1, "yes"))
  add(.chk("H26", "held-out", "rhPTH(1-84): urine calcium not higher than conventional", "Mannstadt 2013", re$UCA24 / he$UCA24, 0.5, 1.1, "ratio"))
  pl <- aps_adult_run(ini, list(HC = 20, FC = 0.1, PALD = 18, LT4 = 112, INS = 42), days = 182, delta = 7)
  pe <- pl[nrow(pl), ]
  add(.chk("H27", "held-out", "Palopegteriparatide 18 ug without calcitriol, Ca <= 600 mg: calcium", "Khan 2023 PaTHway (8.3-10.6 mg/dL in 79 %)", pe$CA, 8.3, 10.6, "mg/dL"))
  add(.chk("H28", "held-out", "Palopegteriparatide: urine calcium normalised (< 250 mg/day)", "Khan 2023 (mean 24-h urine calcium normalised)", pe$UCA24, 50, 250, "mg/day"))
  add(.chk("H29", "held-out", "Palopegteriparatide: phosphate normalised", "Khan 2023", pe$PHO, 2.5, 4.5, "mg/dL"))
  lt <- aps_adult_run(replace(ini, "THY", 0), list(HC = 20, FC = 0.1, CTR = 0.5, CASUP = 1500, LT4 = 112, INS = 42), days = 120, delta = 5)
  le <- lt[nrow(lt), ]
  add(.chk("H30", "revised", "Levothyroxine 1.6 ug/kg after thyroid loss: free T4", "Jonklaas 2014", le$FT4, 0.9, 1.7, "ng/dL"))
  add(.chk("H31", "revised", "Levothyroxine 1.6 ug/kg after thyroid loss: TSH", "Jonklaas 2014 (0.4-4.5)", le$TSH, 0.4, 4.5, "mIU/L"))
  ib <- replace(ini, "BET", 0.02)
  ins <- aps_adult_run(ib, list(HC = 20, FC = 0.1, CTR = 0.5, CASUP = 1500, LT4 = 112, INS = 42), days = 240, delta = 10)
  add(.chk("H32", "held-out", "Insulin 0.6 U/kg/day in type 1 diabetes: HbA1c", "Foster 2019 T1D Exchange (adults 7.5-8 %)", ins$HBA[nrow(ins)], 7, 8.5, "%"))
  noins <- aps_adult_run(ib, list(HC = 20, FC = 0.1, CTR = 0.5, CASUP = 1500, LT4 = 112), days = 240, delta = 10)
  add(.chk("X1", "falsifier", "Type 1 diabetes without insulin is not controlled (HbA1c > 9 %)", "physiology", noins$HBA[nrow(noins)], 9, 16, "%"))

  ## ---- PK -----------------------------------------------------------------------------
  rp <- aps_adult_run(ini, list(HC = 20, FC = 0.1, CTR = 0.25, CASUP = 750, LT4 = 112, INS = 42), days = 2, delta = 1 / 96, events = aps_pk_events("rhpth", 2))
  r1 <- rp[rp$time >= 1 & rp$time < 2, ]; pm <- which.max(r1$PTH)
  tl <- r1[pm:nrow(r1), ]; thalf <- (tl$time[which(tl$PTH <= max(r1$PTH) / 2)[1]] - r1$time[pm]) * 24
  add(.chk("P3", "pk", "rhPTH(1-84) 100 ug SC: apparent half-life", "Mannstadt 2013 / product label (~ 3 h)", thalf, 2, 4.5, "h"))
  add(.chk("P4", "pk", "rhPTH(1-84) 100 ug SC: peak intact PTH", "product label (~ 100-300 pg/mL)", max(r1$PTH), 100, 350, "pg/mL"))
  rx <- aps_adult_run(ini, list(HC = 20, FC = 0.1, CTR = 0.5, CASUP = 1500, LT4 = 112, INS = 42), days = 3, delta = 1 / 96, events = aps_pk_events("rux", 3))
  x2 <- rx[rx$time >= 2.5 & rx$time < 3, ]; xm <- which.max(x2$RUXC); xl <- x2[xm:nrow(x2), ]
  add(.chk("P5", "pk", "Ruxolitinib 10 mg: half-life", "Shi 2011 (~ 3 h)", (xl$time[which(xl$RUXC <= max(x2$RUXC) / 2)[1]] - x2$time[xm]) * 24, 2, 4, "h"))
  fl <- aps_adult_run(ini, list(HC = 20, FC = 0.1, CTR = 0.5, CASUP = 1500, LT4 = 112, INS = 42, FLD = 100, FL_ON = 0), days = 30, delta = 1)
  add(.chk("P6", "pk", "Fluconazole 100 mg/day: steady-state concentration", "Debruyne 1993 (t1/2 ~ 30 h; ~ 2-5 mg/L)", fl$FLUC[nrow(fl)], 2, 6, "mg/L"))
  rt <- aps_adult_run(ini, list(HC = 20, FC = 0.1, CTR = 0.5, CASUP = 1500, LT4 = 112, INS = 42), days = 400, delta = 1, events = aps_rtx(0))
  add(.chk("P7", "pk", "Rituximab 1 g x2: B cells at day 28", "Ng 2005 (> 95 % depletion)", rt$BC[rt$time == 28], 0, 5, "% normal"))
  rec <- rt$time[rt$time > 60 & rt$BC > 50][1]
  add(.chk("P8", "pk", "Rituximab: B cells back above 50 % of normal", "Ng 2005 (recovery 6-12 months)", rec / 30.4, 5, 13, "months"))

  ## ---- CMC and immunomodulation ---------------------------------------------------------
  a25 <- sim[sim$time == max(sim$time[sim$time <= 25 * YR]), ]
  a25 <- a25[order(a25$ID), ]
  act <- a25$CAN > 0.5
  idc <- pop[act, ]
  for (s in STATE_NAMES) idc[[paste0(s, "_0")]] <- a25[[s]][act]
  idc$SOC <- 1
  rxp <- aps_sim_pop(idc, par = list(RXD = 20, RX_ON = 0, RX_OFF = 365), end = 730, delta = 7)
  w12 <- rxp[rxp$time == 84, ]
  add(.chk("H33", "held-out", "Ruxolitinib 10 mg BID: oral candidiasis in remission by week 12", "Oikonomou 2024 (remission in all treated patients)", mean(w12$CAN < 0.5) * 100, 70, 100, "%"))
  y2 <- rxp[rxp$time == 728, ]
  add(.chk("X2", "falsifier", "Candidiasis stays in remission 1 y after ruxolitinib is stopped", "prediction: IFN-gamma memory persists (not observed)", mean(y2$CAN < 0.5) * 100, 0, 30, "%"))
  flp <- aps_sim_pop(idc, par = list(FLD = 100, FL_ON = 0, FL_OFF = 182), end = 730, delta = 7)
  add(.chk("H34", "held-out", "Fluconazole 100 mg/day: CMC cleared by week 4", "Perheentupa 2006; Rautemaa 2007 (azoles control CMC)", mean(flp$CAN[flp$time == 28] < 0.5) * 100, 70, 100, "%"))
  add(.chk("H35", "held-out", "CMC recurs within 1 y of stopping fluconazole", "Perheentupa 2006; Rautemaa 2007 (chronic recurrent course)", mean(flp$CAN[flp$time == 546] > 0.5) * 100, 60, 100, "%"))

  ## thyroiditis: patients diagnosed with hypothyroidism < 2 y before age 30, ruxolitinib without levothyroxine
  a30 <- sim[sim$time == max(sim$time[sim$time <= 30 * YR]), ]; a30 <- a30[order(a30$ID), ]
  rec2 <- a30$DXT > 0.001 & a30$DXT < 2 * YR
  if (sum(rec2) >= 3) {
    idt <- pop[rec2, ]
    for (s in STATE_NAMES) idt[[paste0(s, "_0")]] <- a30[[s]][rec2]
    idt$SOC <- 1; idt$SOC_LT4 <- 0
    thr <- aps_sim_pop(idt, par = list(RXD = 30, RX_ON = 0), end = 182, delta = 7)
    add(.chk("H36", "revised", "Recent hypothyroidism: TSH normal off levothyroxine after 6 months of ruxolitinib 15 mg BID", "Oikonomou 2024 (one patient stopped levothyroxine; TSH stayed normal)",
             mean(thr$TSH[thr$time == 182] < 4.5) * 100, 30, 100, "%"))
  }
  ## falsifier: ruxolitinib cannot regrow a destroyed adrenal cortex
  rxa <- aps_adult_run(ini, list(HC = 20, FC = 0.1, CTR = 0.5, CASUP = 1500, LT4 = 112, INS = 42, RXD = 20, RX_ON = 0), days = 730, delta = 30)
  add(.chk("X3", "falsifier", "Ruxolitinib for 2 y after adrenal destruction: adrenal mass recovers", "must not happen (no endocrine recovery reported)", max(rxa$ADR), -0.01, 0.05, "fraction"))
  ## falsifier: B-cell depletion lowers organ autoantibodies but does not prevent T-cell-mediated gland loss
  sc_soc <- aps_scenario_run("soc_conv"); sc_rtx <- aps_scenario_run("rtx")
  t6 <- function(s, v) s[[v]][which.min(abs(s$time - 6.5 * YR))]
  add(.chk("X4", "falsifier", "Rituximab: 21-hydroxylase antibody fall at 6 months", "B-cell depletion lowers organ autoantibodies", (1 - t6(sc_rtx, "A21") / t6(sc_soc, "A21")) * 100, 30, 100, "%"))
  add(.chk("X5", "falsifier", "Rituximab: anti-IFN-omega fall at 6 months", "long-lived plasma cells (Meager 2006: persistent)", (1 - t6(sc_rtx, "AIFN") / t6(sc_soc, "AIFN")) * 100, 0, 30, "%"))
  dly <- function(s, v) { e <- s[nrow(s), ]; if (e[[v]] > 0.001) (max(s$time) - e[[v]]) / YR else 40 }
  add(.chk("X6", "falsifier", "Rituximab: delay of hypoparathyroidism onset", "T-cell-mediated disease (Oikonomou 2024)", dly(sc_rtx, "DXP") - dly(sc_soc, "DXP"), -0.5, 2, "y"))
  sc_un <- aps_scenario_run("untreated")
  add(.chk("X7", "falsifier", "Hormone replacement changes gland destruction (max difference)", "replacement is not immunomodulatory",
           max(abs(sc_un$ADR - sc_soc$ADR), abs(sc_un$PTG - sc_soc$PTG), abs(sc_un$THY - sc_soc$THY)), 0, 0.01, "fraction"))

  res <- do.call(rbind, R)
  if (write) {
    utils::write.csv(res, file.path(path, "aps_calibration.csv"), row.names = FALSE)
    utils::write.csv(aps_scenario_summary(), file.path(path, "aps_scenarios.csv"), row.names = FALSE)
  }
  attr(res, "onsets") <- on
  res
}

## =============================================================================
## Main
## =============================================================================
if (sys.nframe() == 0L || identical(environment(), globalenv()) && !interactive() && is.null(getOption("aps.no_main"))) {
  .aps_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) {
    a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd() })
  if (isTRUE(getOption("aps.no_main"))) invisible(NULL) else {
    t0 <- Sys.time()
    sink(file.path(.aps_dir, "aps_validation_output.txt"), split = TRUE)
    cat("APS-1 / APECED QSP model v2.0 — validation run", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n")
    cat("mrgsolve", as.character(packageVersion("mrgsolve")), "·", R.version.string, "\n\n")
    v <- aps_validate()
    options(width = 200)
    print(v[, c("id","type","target","model","low","high","unit","pass")], row.names = FALSE)
    cat(sprintf("\n%d/%d checks pass\n", sum(v$pass), nrow(v)))
    for (ty in unique(v$type)) cat(sprintf("  %-10s %d/%d\n", ty, sum(v$pass[v$type == ty]), sum(v$type == ty)))
    cat("\nReference-patient scenarios (birth to age 40):\n")
    print(utils::read.csv(file.path(.aps_dir, "aps_scenarios.csv"))[, c(1, 3:9, 14:20)], row.names = FALSE)
    cat("\nRun time:", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "s\n")
    sink()
  }
}
