## =============================================================================
## Cholelithiasis (cholesterol gallstone disease) — QSP model, v2
## mrgsolve ODE model: UDCA / simvastatin / ezetimibe PK + bile-acid pool,
## hepatic cholesterol, biliary saturation, gallbladder motility, crystals,
## stone dissolution/formation, inflammation and biliary pain.
##
## v2 (2026-12-14) replaces v1, which never compiled (see
## chol_validation_report.md). Time unit: DAY throughout. Amounts: mg (drugs,
## crystals, stone), mmol (bile acids, cholesterol), concentrations as noted.
##
## Every untreated patient starts at a steady state of the host subsystem
## (bile-acid pool, hepatic cholesterol, LDL receptor, LDL-C): hepatic
## cholesterol synthesis is solved per patient in $MAIN so that the fluxes
## balance. Biliary saturation, gallbladder wall load, mucin, crystals and
## inflammation start at their quasi-steady values for the given stone.
##
## Calibration (fitted, chol_calibrate.R)            Test anchors (not fitted)
##   Erlinger 1984 UDCA 4.2 / 8.4 mg/kg 1-y complete    Erlinger 2.1 mg/kg; May 1993 meta
##   dissolution (18.9 / 28.9 %)                        (high 37.3 %, low 20.6 %);
##   Shiffman 1995 placebo new stones on VLCD (28 %)     Petroni 2001; Shiffman UDCA
##   Villanova 1989 recurrence year 1 (12.5 %)          300/600/1200; Sugerman 1995;
##   Gracie 1982 biliary pain 15 y (18 %)               Villanova 11 y; Pauletzki 1996;
##   Sudhop 2002 ezetimibe absorption −54 %             Tomida 1999; Sudhop LDL/synthesis;
##   simvastatin 40 mg LDL-C −41 % (label)              Smith 2000; Miettinen 1998;
##   Tint 1982 biliary UDCA 50–60 % at 10–12 mg/kg      Sackmann 1995; Bodmer 2009
## Results: chol_validation_output.txt (Rscript chol_validate.R).
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

chol_code <- '
$PROB Cholelithiasis QSP v2 (time = day)

$GLOBAL
static inline double posp(double x) { return 0.5 * (x + sqrt(x * x + 1e-6)); }

$PARAM
// ---- patient -------------------------------------------------------------
BW      = 70     // body weight (kg)
LITH    = 1.0    // lithogenic phenotype: biliary cholesterol hypersecretion factor (1 = typical stone former)
MUCS    = 1.0    // mucin / pro-nucleating propensity factor
EFMAX   = 0.75   // maximal postprandial gallbladder ejection fraction (no wall cholesterol load)
D0      = 0      // initial stone diameter (mm); 0 = stone-free
CAL0    = 0      // initial calcified fraction of stone surface (0-1)
FUNC    = 1      // 1 = functioning (opacifying) gallbladder, patent cystic duct
UABS    = 1      // individual UDCA absorption factor (multiplies U_VMA)
// ---- UDCA PK -------------------------------------------------------------
U_VMA   = 1520   // max intestinal UDCA absorption rate (mg/d), solubility-limited (fitted: Tint 1982)
U_KMA   = 150    // gut amount at half-max absorption (mg)
U_KTR   = 4      // small-intestinal transit loss of unabsorbed UDCA (1/d)
U_EH    = 0.6    // hepatic extraction of portal UDCA (first pass and each cycle)
U_V     = 15     // distribution volume of systemic UDCA (L)
U_KH    = 67     // hepatic re-uptake rate of systemic UDCA (1/d; ~1000 L/d)
U_FRE   = 0.97   // fraction of secreted UDCA reabsorbed per enterohepatic cycle
U_MW    = 392.6  // UDCA molecular weight (g/mol)
// ---- simvastatin (active acid) PK --------------------------------------
S_KA    = 36     // absorption rate (1/d; tmax ~1.4 h)
S_F     = 0.05   // oral bioavailability as simvastatin acid
S_V     = 250    // apparent volume (L)
S_K     = 8.3    // elimination rate (1/d; t1/2 ~2 h)
S_KE0   = 0.5    // effect-compartment rate (1/d): HMGCR inhibition integrates daily exposure
S_EMAX  = 0.70   // max inhibition of hepatic cholesterol synthesis (flat 20-80 mg LDL response)
S_EC50  = 0.000307 // effect-site EC50 (mg/L), fitted to LDL-C -41 % at 40 mg
// ---- ezetimibe (total) PK -----------------------------------------------
E_KA    = 24     // absorption (1/d)
E_V     = 250    // apparent volume (L)
E_K     = 0.756  // elimination (1/d; t1/2 22 h)
E_EMAX  = 0.614   // max inhibition of fractional cholesterol absorption (fitted: Sudhop 2002)
E_EC50  = 0.005  // EC50 (mg/L)
// ---- bile-acid pool ------------------------------------------------------
BAE0    = 7.5    // endogenous bile-acid pool (mmol, ~3 g)
BAS0    = 1.25   // bile-acid synthesis = faecal loss (mmol/d, ~0.5 g/d)
NF      = 1.0    // FXR feedback exponent on CYP7A1
U_CMP   = 0.2    // ileal competition of UDCA with endogenous bile acids
NCYC    = 6      // enterohepatic cycles per day
// ---- hepatic cholesterol / LDL ------------------------------------------
CHH0    = 10     // hepatic free cholesterol pool (mmol)
DIET    = 0.78   // dietary cholesterol (mmol/d, 300 mg)
FA0     = 0.50   // fractional cholesterol absorption
BCH0    = 2.6    // biliary cholesterol secretion at LITH = 1 (mmol/d)
VS0     = 3.57   // VLDL/LDL cholesterol output (mmol/d)
LDL0    = 3.4    // baseline LDL-C (mmol/L)
VP      = 3.0    // plasma volume (L)
NS      = 3.0    // SREBP2 feedback exponent on synthesis
NR      = 2.0    // SREBP2 feedback exponent on LDL receptor
KR      = 0.5    // LDL-receptor turnover (1/d)
NC      = 1.0    // biliary cholesterol secretion vs hepatic free cholesterol (LXR-ABCG5/8); between Smith 2000 and Miettinen 1998
NV      = 0.5    // VLDL output vs hepatic free cholesterol
// ---- UDCA pharmacodynamics ---------------------------------------------
UA_EMAX = 0.50   // max reduction of cholesterol absorption (Hardison 1984; Miettinen 1998 -35 %)
UA_EC50 = 0.30   // biliary UDCA fraction for half effect
US_EMAX = 0.55   // max reduction of biliary cholesterol secretion (assumed; Hofmann 1994, Miettinen 1998)
US_EC50 = 0.30
U_PHI   = 0.25   // lower micellar cholesterol-solubilising capacity of UDCA conjugates
LCU     = 0.358   // liquid-crystalline dissolution term per unit biliary UDCA fraction (fitted: Erlinger 1984)
// ---- bile composition ----------------------------------------------------
BPL0    = 13     // biliary phospholipid secretion (mmol/d)
PL_EXP  = 0.7    // PL coupling to bile-acid secretion
BA_EXP  = 0.3    // cholesterol coupling to bile-acid secretion
RP      = 0.25   // PL/(PL+BA) ratio of maximal cholesterol solubility
CSI_REF = 1.30   // CSI of the reference stone former (LITH = 1, no drug)
// ---- gallbladder ---------------------------------------------------------
MEALS   = 3      // meal-driven emptying episodes per day
EDYS    = 0.45   // max loss of ejection fraction from wall cholesterol load
W50     = 1.15   // wall load (CSI units) for half dysmotility
HW      = 4
KW      = 0.033  // wall cholesterol equilibration (1/d; Guarino 2007: weeks)
// ---- crystals and stones -------------------------------------------------
KN      = 0.05   // nucleation (mg/d per SS^2)
KF      = 0.0638    // de-novo stone hazard per mg of aggregating crystals, fitted: Villanova 1989 year 1
KGC     = 0.2    // crystal growth (1/d per unit SS)
KDC     = 1.0    // crystal dissolution (1/d per unit undersaturation)
FEV     = 0.5    // fraction of crystals evacuated per emptying
KAGG    = 0.05   // aggregation of crystals into stones (1/d per mucin unit)
KMUC    = 0.1    // mucin gel turnover (1/d)
AMS     = 2.0    // mucin response to supersaturation
AMI     = 0.5    // mucin response to wall inflammation
RHO     = 1.05   // stone density (mg/mm3)
KS      = 0.009  // stone surface growth (mm diameter/d per unit SS)
KSD     = 0.0414  // stone dissolution velocity (mm diameter/d per unit drive), fitted: Erlinger 1984
CALC    = 0.20   // calcified fraction blocking half of dissolution
KCAL    = 0.00014// surface calcification rate while a stone is present (1/d)
DDET    = 2.0    // ultrasound detection limit (mm)
KEV     = 0.01   // microlith expulsion velocity per unit bile turnover (mm/d per 1/d)
DEV     = 1.0    // diameter (mm) above which stones are no longer expelled
// ---- inflammation, biomarkers, symptoms ---------------------------------
KI      = 0.1    // wall inflammation turnover (1/d)
AIS     = 0.5    // inflammation per 10 mm stone
AIC     = 0.5    // inflammation per CRYREF crystals
CRYREF  = 5      // mg
IL6B    = 2.0    // baseline IL-6 (pg/mL)
KIL6    = 2.0
CRPB    = 1.0    // baseline CRP (mg/L)
KCRP    = 0.87   // CRP turnover (1/d; t1/2 19 h)
NCRP    = 1.5
HPAIN   = 2.04e-5 // biliary-pain hazard per day with a stone at INF = 1, fitted: Gracie 1982
// ---- rapid weight loss (VLCD / bariatric) -------------------------------
VL      = 0      // 1 = very-low-calorie diet or post-bariatric weight loss
VL_T0   = 0
VL_DUR  = 112    // days
VL_LITH = 0.288   // fractional increase of biliary cholesterol secretion (adipose mobilisation), fitted: Shiffman 1995 placebo
VL_NCYC = 0.15   // fractional fall in enterohepatic cycling (fasting-like liquid diet)
VL_CCK  = 0.75   // meal-emptying factor during low-fat VLCD (assumed)
VL_KWL  = 0.0017 // weight-loss rate (1/d)

$CMT
UGUT UPL UPOOL
SGUT SPL SCE
EGUT EPL
BAE CHH LDLR LDL
CSIG GBW MUC CRY STN CAL INF IL6 CRP CUMP CUMF BWT

$MAIN
// ---- baseline (drug-free) host fluxes: synthesis solved for steady state ----
double BCHb  = BCH0 * LITH;
double ABSb  = FA0 * (DIET + BCHb);
double LUb   = VS0;
double HS0   = BCHb + BAS0 + VS0 - ABSb - LUb;
double KLU   = VS0 / (LDL0 * VP);
double BASb  = BAE0 * NCYC;
double rb    = BPL0 / (BPL0 + BASb);
double Sb    = (rb / RP) * exp(1.0 - rb / RP);
double XREF  = BCH0 / (BCH0 + BPL0 + BASb) / Sb;   // reference x_ch / S(r)
double CSIh0 = (BCHb / (BCHb + BPL0 + BASb)) / Sb / XREF * CSI_REF;   // = CSI_REF at LITH = 1

// ---- quasi-steady initial gallbladder state for the given stone ----------
double ssb   = posp(CSIh0 - 1.0);
double efb   = EFMAX * (1.0 - EDYS * pow(CSIh0, HW) / (pow(CSIh0, HW) + pow(W50, HW)));
double kgbb  = MEALS * efb;
double infb = 1.0;
double mucb = 1.0;
double cryb = 0.0;
double ipb  = pow(D0, 4) / (pow(D0, 4) + 1.0);
for (int it = 0; it < 30; ++it) {
  mucb = MUCS * (1.0 + AMS * ssb + AMI * (infb - 1.0));
  double den = kgbb * FEV + KAGG * mucb + KDC * posp(1.0 - CSIh0) - KGC * ssb;
  cryb = KN * mucb * ssb * ssb / den;
  infb = 1.0 + AIS * (D0 / 10.0) * ipb + AIC * cryb / CRYREF;
}

UGUT_0 = 0; UPL_0 = 0; UPOOL_0 = 0;
BAE_0  = BAE0; CHH_0 = CHH0; LDLR_0 = 1.0; LDL_0 = LDL0;
CSIG_0 = CSIh0; GBW_0 = CSIh0; MUC_0 = mucb; CRY_0 = cryb;
STN_0  = RHO * 3.14159265 / 6.0 * pow(D0, 3);
CAL_0  = CAL0; INF_0 = infb;
IL6_0  = IL6B * infb; CRP_0 = CRPB * pow(infb, NCRP);
CUMP_0 = 0; CUMF_0 = 0; BWT_0 = BW;

$ODE
// ---------------- rapid-weight-loss window (smooth, 1-day ramps) ----------
double vlon = VL / (1.0 + exp(-(SOLVERTIME - VL_T0) * 4.0)) /
                   (1.0 + exp((SOLVERTIME - VL_T0 - VL_DUR) * 4.0));

// ---------------- UDCA ----------------------------------------------------
double uabs   = UABS * U_VMA * UGUT / (U_KMA + UGUT);
double ncyc   = NCYC * (1.0 - VL_NCYC * vlon);
double usec   = UPOOL * ncyc;                     // mg/d secreted in bile
double uret   = usec * U_FRE;                     // returned to portal blood
double uspill = (1.0 - U_EH) * (uabs + uret);     // escapes hepatic extraction
dxdt_UGUT  = -uabs - U_KTR * UGUT;
dxdt_UPL   = uspill - U_KH * UPL;
dxdt_UPOOL = uabs + uret - uspill + U_KH * UPL - usec;   // net loss usec*(1-U_FRE)
double UMM = UPOOL / U_MW;                        // mmol
double ENR = UMM / (UMM + BAE);                   // biliary UDCA fraction

// ---------------- simvastatin -------------------------------------------
dxdt_SGUT = -S_KA * SGUT;
dxdt_SPL  = S_KA * S_F * SGUT - S_K * SPL;
double CS = SPL / S_V;                            // mg/L
dxdt_SCE  = S_KE0 * (CS - SCE);
double EST = S_EMAX * SCE / (S_EC50 + SCE);

// ---------------- ezetimibe ---------------------------------------------
dxdt_EGUT = -E_KA * EGUT;
dxdt_EPL  = E_KA * EGUT - E_K * EPL;
double CE  = EPL / E_V;
double EEZ = E_EMAX * CE / (E_EC50 + CE);

// ---------------- bile-acid pool -----------------------------------------
double BAS = BAS0 * pow(BAE / BAE0, -NF);
double kfe = (BAS0 / BAE0) * (1.0 + U_CMP * UMM / BAE0);
dxdt_BAE = BAS - kfe * BAE;
double BASEC = (BAE + UMM) * ncyc;                // mmol/d

// ---------------- hepatic cholesterol, LDL -------------------------------
double rch  = CHH / CHH0;
double EUA  = UA_EMAX * ENR / (UA_EC50 + ENR);
double EUS  = US_EMAX * ENR / (US_EC50 + ENR);
double HS   = HS0 * (1.0 - EST) * pow(rch, -NS);
double BCH  = BCH0 * LITH * (1.0 + VL_LITH * vlon) * pow(rch, NC) *
              pow(BASEC / BASb, BA_EXP) * (1.0 - EUS);
double FA   = FA0 * (1.0 - EEZ) * (1.0 - EUA);
double ABSC = FA * (DIET + BCH);
double LU   = KLU * LDLR * LDL * VP;
double VS   = VS0 * pow(rch, NV);
dxdt_CHH  = HS + ABSC + LU - BAS - BCH - VS;
dxdt_LDLR = KR * (pow(rch, -NR) - LDLR);
dxdt_LDL  = (VS - LU) / VP;

// ---------------- hepatic bile saturation --------------------------------
double BPL  = BPL0 * pow(BASEC / BASb, PL_EXP);
double xch  = BCH / (BCH + BPL + BASEC);
double rr   = BPL / (BPL + BASEC);
double Sr   = (rr / RP) * exp(1.0 - rr / RP) * (1.0 - U_PHI * ENR);
double CSIH = xch / Sr / XREF * CSI_REF;

// ---------------- gallbladder motility -----------------------------------
double EF  = EFMAX * (1.0 - EDYS * pow(GBW, HW) / (pow(GBW, HW) + pow(W50, HW))) *
             (1.0 - (1.0 - VL_CCK) * vlon);
double KGB = MEALS * EF;                          // bile turnover (1/d)
dxdt_CSIG  = KGB * (CSIH - CSIG);
dxdt_GBW   = KW * (CSIG - GBW);

// ---------------- crystals and stone -------------------------------------
double SS   = posp(CSIG - 1.0);
double US   = posp(1.0 - CSIG);
double STP  = STN > 0.0 ? STN : 0.0;
double D    = pow(6.0 * STP / (RHO * 3.14159265), 1.0 / 3.0);
double IP   = pow(D, 4) / (pow(D, 4) + 1.0);
dxdt_MUC = KMUC * (MUCS * (1.0 + AMS * SS + AMI * (INF - 1.0)) - MUC);
double JN   = KN * MUC * SS * SS;
double AGG  = KAGG * MUC * CRY;
dxdt_CRY = JN + KGC * SS * CRY - KDC * US * CRY - KGB * FEV * CRY - AGG;
double BLK  = 1.0 / (1.0 + pow(CAL / CALC, 4));
double VGR  = KS * SS;
double VDS  = KSD * (US + LCU * ENR) * BLK * FUNC;
double AREA = RHO * 3.14159265 / 2.0 * D * D;     // dM/dD
double VEV  = KEV * KGB / (1.0 + pow(D / DEV, 4));  // microlith expulsion with emptying
// existing stones accrete aggregating crystals; de-novo formation is a
// stochastic event whose hazard is proportional to the aggregation flux
dxdt_STN = AGG * IP + AREA * (VGR - (VDS + VEV) * STP / (STP + 0.001));
dxdt_CUMF = KF * AGG * (1.0 - IP);
dxdt_CAL = KCAL * IP * (1.0 - CAL);

// ---------------- inflammation, biomarkers, symptoms ---------------------
dxdt_INF  = KI * (1.0 + AIS * (D / 10.0) * IP + AIC * CRY / CRYREF - INF);
dxdt_IL6  = KIL6 * (IL6B * INF - IL6);
dxdt_CRP  = KCRP * (CRPB * pow(IL6 / IL6B, NCRP) - CRP);
dxdt_CUMP = HPAIN * IP * INF;
dxdt_BWT  = -VL_KWL * vlon * BWT;

$TABLE
double D_MM   = pow(6.0 * (STN > 0.0 ? STN : 0.0) / (RHO * 3.14159265), 1.0 / 3.0);
double VIS    = D_MM >= DDET ? 1.0 : 0.0;
double U_PLASMA = UPL / U_V / U_MW * 1000.0;     // umol/L
double UDCA_PCT = 100.0 * ENR;
double STAT_NGML = CS * 1000.0;
double EZE_NGML  = CE * 1000.0;
double EF_PCT = 100.0 * EF;
double PFREE  = exp(-CUMP);
double PNEW   = 1.0 - exp(-CUMF);                // probability a new stone has formed
double BCH_MG = BCH * 386.65;                      // mg/d
double FA_PCT = 100.0 * FA;
double HS_MG  = HS * 386.65;
double BAS_MG = BAS * 400.0;
double LDL_MGDL = LDL * 38.67;

$CAPTURE D_MM VIS PNEW U_PLASMA UDCA_PCT STAT_NGML EZE_NGML EF_PCT PFREE BCH_MG FA_PCT
HS_MG BAS_MG LDL_MGDL CSIH SS EST EEZ BASEC
'

## ---------------------------------------------------------------------------
## Model loader (compiled once per session)
## ---------------------------------------------------------------------------
.chol_env <- new.env()
chol_model <- function() {
  if (is.null(.chol_env$mod)) {
    .chol_env$mod <- mcode("chol_qsp_v2", chol_code, quiet = TRUE,
                           soloc = file.path(tempdir(), "chol_v2_build"))
  }
  .chol_env$mod
}

## ---------------------------------------------------------------------------
## Dosing.  udca: mg/kg/d (split TID unless bid = TRUE); stat, ezet: mg qd.
## start/stop in days.
## ---------------------------------------------------------------------------
chol_events <- function(udca_mgkg = 0, stat = 0, ezet = 0, bw = 70,
                        start = 0, days = 365, udca_mg = NULL,
                        udca_mode = c("infusion", "tid")) {
  udca_mode <- match.arg(udca_mode)
  ev_list <- list()
  udose <- if (!is.null(udca_mg)) udca_mg else udca_mgkg * bw
  n <- max(1, round(days))
  ## Chronic UDCA is given as an equivalent zero-order input by default: the
  ## UDCA pool turns over in ~4 d, so TID doses (8 h apart) are smoothed; the
  ## TID form is kept for the PK display (difference reported in chol_validate.R).
  if (udose > 0 && udca_mode == "infusion")
    ev_list[["u"]] <- ev(time = start, amt = udose * n, rate = udose, cmt = "UGUT")
  if (udose > 0 && udca_mode == "tid")
    ev_list[["u"]] <- ev(time = start, amt = udose / 3, cmt = "UGUT", ii = 1 / 3, addl = 3 * n - 1)
  if (stat > 0)
    ev_list[["s"]] <- ev(time = start + 0.9, amt = stat, cmt = "SGUT", ii = 1, addl = n - 1)
  if (ezet > 0)
    ev_list[["e"]] <- ev(time = start, amt = ezet, cmt = "EGUT", ii = 1, addl = n - 1)
  if (length(ev_list) == 0) return(NULL)
  as.data.frame(Reduce(c, ev_list))
}

## ---------------------------------------------------------------------------
## Virtual population.  Covariates are independent (seeded RNG).
##   type = "dissolution": radiolucent stones in functioning gallbladders
##   type = "stonefree"  : stone-free subjects at risk (D0 = 0)
## ---------------------------------------------------------------------------
chol_vpop <- function(n = 300, seed = 1, type = c("dissolution", "stonefree"),
                      d_med = 8, d_cv = 0.6, d_min = 2.5, d_max = 25,
                      lith_med = 1.0, lith_cv = 0.35, uabs_cv = 0.4,
                      p_resist = 0.30, cal_mean = 0.05,
                      ef_mean = 0.75, ef_sd = 0.10, bw = 70) {
  ## lith_cv   : between-patient spread of biliary cholesterol secretion
  ## uabs_cv   : between-patient spread of UDCA absorption (biliary enrichment)
  ## p_resist  : fraction of radiolucent stones that resist dissolution
  ##             (dense / laminated / rimmed on CT; Petroni 1995): calcified
  ##             surface fraction 0.3-0.9; the rest have a thin random rim.
  type <- match.arg(type)
  set.seed(seed)
  lnorm <- function(cv) exp(rnorm(n, 0, sqrt(log(1 + cv^2))))
  LITH <- lith_med * lnorm(lith_cv)
  UABS <- lnorm(uabs_cv)
  MUCS <- lnorm(0.3)
  EFMAX <- pmin(0.95, pmax(0.35, rnorm(n, ef_mean, ef_sd)))
  if (type == "dissolution") {
    sdd <- sqrt(log(1 + d_cv^2))
    D0 <- d_med * exp(rnorm(n, 0, sdd))
    while (any(bad <- D0 < d_min | D0 > d_max)) D0[bad] <- d_med * exp(rnorm(sum(bad), 0, sdd))
    resist <- runif(n) < p_resist
    CAL0 <- ifelse(resist, runif(n, 0.3, 0.9), rexp(n, 1 / cal_mean))
  } else {
    D0 <- rep(0, n); CAL0 <- rep(0, n)
  }
  data.frame(ID = seq_len(n), LITH = LITH, UABS = UABS, MUCS = MUCS, EFMAX = EFMAX,
             D0 = D0, CAL0 = pmin(CAL0, 0.95), BW = bw)
}

## ---------------------------------------------------------------------------
## Population simulation: returns one row per ID per output time.
## ---------------------------------------------------------------------------
chol_sim <- function(pop, udca_mgkg = 0, stat = 0, ezet = 0, days = 365,
                     treat_days = days, times = NULL, param = list(), udca_mg = NULL,
                     udca_mode = "infusion", mod = chol_model()) {
  if (is.null(times)) times <- sort(unique(c(0, seq(30, days, by = 30), days)))
  e <- chol_events(udca_mgkg, stat, ezet, bw = pop$BW[1], days = treat_days,
                   udca_mg = udca_mg, udca_mode = udca_mode)
  m <- mod
  if (length(param)) m <- param(m, param)
  if (!is.null(e)) {
    data <- do.call(rbind, lapply(pop$ID, function(i) transform(e, ID = i)))
    data <- data[order(data$ID, data$time), ]
    out <- mrgsim(m, data = data, idata = pop, tgrid = times, obsonly = TRUE,
                  maxsteps = 1e6, end = days)
  } else {
    out <- mrgsim(m, idata = pop, tgrid = times, obsonly = TRUE,
                  maxsteps = 1e6, end = days)
  }
  as.data.frame(out)
}

## complete dissolution = stone no longer detectable (< DDET) at time t
chol_dissolved <- function(out, t) mean(out$D_MM[out$time == t] < 2)
## new-stone incidence by time t in a stone-free population: mean probability
## of de-novo formation (hazard model) or a detectable stone
chol_newstone <- function(out, t) {
  o <- out[out$time == t, ]
  mean(pmax(o$PNEW, as.numeric(o$D_MM >= 2)))
}

## ---------------------------------------------------------------------------
## Treatment scenarios (dissolution population, 24 months)
## ---------------------------------------------------------------------------
chol_scenarios <- list(
  S1_natural      = list(label = "No treatment (natural history)", udca = 0,  stat = 0,  ezet = 0),
  S2_udca_low     = list(label = "UDCA 5 mg/kg/d",                  udca = 5,  stat = 0,  ezet = 0),
  S3_udca_std     = list(label = "UDCA 10 mg/kg/d (standard)",      udca = 10, stat = 0,  ezet = 0),
  S4_udca_high    = list(label = "UDCA 15 mg/kg/d",                 udca = 15, stat = 0,  ezet = 0),
  S5_udca_simva   = list(label = "UDCA 10 mg/kg + simvastatin 40 mg", udca = 10, stat = 40, ezet = 0),
  S6_udca_ezet    = list(label = "UDCA 10 mg/kg + ezetimibe 10 mg", udca = 10, stat = 0,  ezet = 10),
  S7_simva        = list(label = "Simvastatin 40 mg alone",         udca = 0,  stat = 40, ezet = 0),
  S8_ezet         = list(label = "Ezetimibe 10 mg alone",           udca = 0,  stat = 0,  ezet = 10)
)

chol_run_scenarios <- function(n = 200, days = 730, seed = 11) {
  pop <- chol_vpop(n, seed = seed, type = "dissolution")
  times <- c(0, 90, 180, 365, 545, 730)
  res <- lapply(names(chol_scenarios), function(k) {
    s <- chol_scenarios[[k]]
    o <- chol_sim(pop, s$udca, s$stat, s$ezet, days = days, times = times)
    data.frame(scenario = k, label = s$label,
               complete_6m = chol_dissolved(o, 180),
               complete_12m = chol_dissolved(o, 365),
               complete_24m = chol_dissolved(o, 730),
               vol_red_12m = 1 - mean((o$D_MM[o$time == 365] / o$D_MM[o$time == 0])^3),
               CSI_12m = median(o$CSIG[o$time == 365]),
               EF_12m = median(o$EF_PCT[o$time == 365]),
               LDL_12m = median(o$LDL_MGDL[o$time == 365]),
               UDCA_pct = median(o$UDCA_PCT[o$time == 365]))
  })
  do.call(rbind, res)
}

## ---------------------------------------------------------------------------
## Prevention scenario: VLCD 16 weeks (Shiffman 1995 design)
## ---------------------------------------------------------------------------
chol_run_vlcd <- function(udca_mg = 0, n = 300, seed = 21, days = 112) {
  pop <- chol_vpop(n, seed = seed, type = "stonefree", bw = 128)
  o <- chol_sim(pop, udca_mg = udca_mg, days = days, times = c(0, 56, 112),
                param = list(VL = 1, VL_DUR = days))
  chol_newstone(o, days)
}

if (sys.nframe() == 0L) {
  t0 <- Sys.time()
  sc <- chol_run_scenarios(n = 150)
  print(sc, digits = 3)
  cat("\nVLCD 16 wk new gallstones: placebo",
      round(100 * chol_run_vlcd(0)), "%, UDCA 600 mg",
      round(100 * chol_run_vlcd(600)), "%\n")
  cat("Elapsed", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "s\n")
}
