## =============================================================================
##  CHRONIC HYPOTHYROIDISM -- QSP / PK-PD MODEL  (mrgsolve)            v2
##  Hypothalamic-pituitary-thyroid axis, peripheral deiodination, levothyroxine
##  (LT4) and liothyronine (LT3) replacement, and the tissue read-outs.
## =============================================================================
##
##  FILE          hypo_mrgsolve_model.R      (an mrgsolve model file; mread() it)
##  COMPANIONS    hypo_validate.R            calibration / validation harness
##                hypo_shiny_app.R           dashboard (sources THIS file)
##                hypo_shiny_test.R          every Shiny output under testServer
##                hypo_references.md         sources (PubMed-verified)
##                hypo_validation_report.md  what was wrong with v1 and what v2 does
##
##  RUN
##      library(mrgsolve); library(dplyr)
##      mod <- mread("hypo_mrgsolve_model.R")
##      out <- scenario_all(mod)            # every scenario at the bottom
##
##  TIME UNIT: HOURS.  Every biological rate below is entered per DAY (as it is
##  quoted in the kinetic literature) and converted once in $MAIN, so that the
##  LT3 absorption peak (hours) and BMD drift (years) live on one clock.
##
## -----------------------------------------------------------------------------
##  STRUCTURE (24 ODE states)
## -----------------------------------------------------------------------------
##   Axis        TRH (relative), PSIG (intrapituitary/hypothalamic T3 signal,
##               relative), TSH (mIU/L), CAPT (thyrotroph secretory capacity:
##               hyperplasia in hypothyroidism, atrophy under suppression --
##               why TSH needs 2-3 weeks to pass 30 after LT4 withdrawal and
##               stays low for weeks after over-replacement)
##   Gland       HTHY  functional thyrocyte mass (1 = normal)
##               GHYP  TSH-driven hypertrophy factor (1 = none)
##               TPOAB anti-TPO antibody titre (IU/mL), drives HTHY loss
##   Hormones    T4C   T4 in the fast pool (plasma + liver/kidney), nmol
##               T4P   T4 in the slow pool (muscle/skin), nmol
##               T3C   T3 in the fast pool, nmol
##               T3T   T3 in the slow tissue pool, nmol
##               RT3   reverse T3, nmol
##               D2    peripheral type-2 deiodinase activity (relative)
##   Drugs       GUT4  levothyroxine in gut (nmol T4)
##               GUT3  liothyronine in gut (nmol T3)
##   Read-outs   HR (bpm), LDL (mmol/L), REE (relative), SYM (0-100 ThyPRO-like
##               hypothyroid symptom score), CTX (relative bone resorption),
##               BMD (% change), AFCUM (cumulative AF hazard), WT (kg change),
##               TSHAUC (TSH-time above 4.5 mIU/L, d) -- a titration tracker
##
##  Exogenous T4 and T3 are the SAME molecules as the endogenous hormones, so
##  the absorbed drug enters T4C / T3C directly; there is no separate "drug
##  compartment" that could double-count the hormone (v1 had two).
##
## -----------------------------------------------------------------------------
##  WHERE THE NUMBERS COME FROM  (see hypo_references.md and the report)
## -----------------------------------------------------------------------------
##  DERIVED (not fitted)
##    T4: distribution space 10 L/70 kg, t1/2 6.7 d   -> production 103 nmol/d
##        (80 ug/d)                                    Nicoloff 1972, Larsen 1981
##    T3: kT3 0.68/d, distribution space 38.4 L, TT3 1.8 nmol/L -> 47 nmol/d
##        (30.6 ug/d, cf. 27.6 ug/d measured)           Nicoloff 1972
##    thyroidal share of T3 production 20.6 %          Pilo 1990 (3.3 / 16.0)
##    T4 -> T3 = 36 % of T4 disposal, T4 -> rT3 = 40 %  Bianco 2002, Gereben 2008
##    D2 share of T4->T3 conversion 0.6                Maia 2005 (assumption)
##    LT4 oral absorption 81 %                         Fish 1987
##    LT3 absorption ~95 %; LT3 Tmax 2.5 h              Jonklaas 2015
##    thyroid secretion saturates in TSH, EC50 2.75 mIU/L  Dietrich 2016 (SPINA)
##    salt -> base: levothyroxine sodium x 0.9725, liothyronine sodium x 0.967
##  FITTED (hypo_fit.R reproduces them; hypo_validate.R section 2 checks them)
##    KUB  0.882  T4-induced D2 ubiquitination <- Jonklaas 2008: after thyroidectomy,
##                                               LT4 that raised FT4 x1.34 left T3 x0.98
##    AT4  0.126  T4 weight in central signal  <- Fish 1987: TT4 x1.29 once TSH normal
##    NP   10.47  pituitary Hill               <- Biondi 1993: 163 ug/d (2.3 ug/kg),
##                                               athyreotic -> TSH undetectable
##    GT3  0.632  T3 self-induced clearance    <- Nicoloff 1972: kT3 0.50/d hypothyroid
##    KCAP 0.035  thyrotroph capacity (1/d)    <- Leboeuf 2007: TSH > 30 at 17 d off LT4
##    FCA  0.958  calcium absorption multiplier<- Singh 2000: TSH 1.6 -> 2.7 mIU/L
##    GHR  0.829  heart-rate gain              <- Biondi 1993: HR 84 vs 70 bpm
##    GREE 0.639  REE gain                     <- al-Adsani 1997: REE -15 % for TSH 0.1 -> 10
##    BAF  4.60   AF hazard gain               <- Sawin 1994: TSH <= 0.1, RR 3.1
##    GLDL 0.590  LDL-receptor T3 gain         <- Danese 2000: LDL -0.26 mmol/L
##    KA3  0.605  LT3 absorption (1/h)         <- Jonklaas 2015: TT3 Tmax 2.5 h
##    KDES 0.061  autoimmune destruction (1/y) <- Vanderpump 1995: 4.3 %/y progression
##  Everything else that the harness compares with data is HELD OUT.
##  Parameters with no human anchor are labelled ASSUMPTION in $PARAM.
## =============================================================================

$PROB Chronic hypothyroidism QSP v2 -- HPT axis, deiodinases, LT4/LT3, tissue read-outs

$PARAM @annotated
// ---- patient --------------------------------------------------------------
BW      : 70     : body weight (kg); volumes and clearances scale linearly
HTHY0   : 1      : functional thyroid mass used to seed the state (1 normal, 0 athyreotic)
TPO_SET : 0      : anti-TPO titre set point (IU/mL); 0 = no autoimmunity
TBG_REL : 1      : TBG relative to normal (estrogen ~1.5-2, androgens <1)
FABS    : 1      : multiplier on LT4 absorption (calcium, PPI, gastritis, coeliac)
CLMULT  : 1      : multiplier on T4 conjugation (enzyme inducers: rifampicin, carbamazepine)
D2CAP   : 1      : peripheral D2 capacity (Thr92Ala / selenium deficiency < 1)
SEED_IC : 1      : 1 = seed the euthyroid state in $MAIN; 0 = honour init()

// ---- euthyroid reference values (70-kg adult) ----------------------------
TT4_0   : 100    : total T4 (nmol/L)
FT4_0   : 16     : free T4 (pmol/L)
TT3_0   : 1.8    : total T3 (nmol/L)
FT3_0   : 4.9    : free T3 (pmol/L)
RT3_REF : 0.35   : reverse T3 (nmol/L)
TSH_REF : 1.5    : TSH (mIU/L)

// ---- T4 kinetics (Nicoloff 1972; Larsen 1981) ----------------------------
V4C     : 7      : T4 fast-pool volume (L/70 kg)
V4TOT   : 10     : T4 distribution space (L/70 kg)
T4HALF  : 6.7    : T4 half-life (d)
KPC4    : 1.2    : slow->fast T4 return (1/d)  ASSUMPTION (equilibrates in ~1 d)
FD3     : 0.40   : fraction of T4 disposal by D3 -> rT3
FD2     : 0.60   : D2 share of T4->T3 conversion (Maia 2005)  ASSUMPTION
KUB     : 0.8822  : T4-induced D2 ubiquitination sensitivity (FITTED, Jonklaas 2008)
KD2     : 2.4    : D2 activity turnover (1/d)  ASSUMPTION (protein t1/2 ~7 h)

// ---- T3 kinetics (Nicoloff 1972; Pilo 1990) ------------------------------
V3C     : 12     : T3 fast-pool volume (L)
V3TOT   : 38.4   : T3 distribution space (L)
KT3     : 0.68   : T3 fractional turnover (1/d)
KTC3    : 2.4    : tissue->fast T3 return (1/d)  ASSUMPTION (equilibration ~22 h)
FTHY3   : 0.206  : thyroidal share of T3 production (Pilo 1990)
GD1     : 0.5    : T3 induction of D1 (exponent on FT3 rel)  ASSUMPTION
GT3     : 0.6323  : T3 induction of its own clearance (FITTED, Nicoloff 1972: kT3 0.50/d hypothyroid)
VRT3    : 30     : rT3 distribution volume (L)  ASSUMPTION (t1/2 ~4 h)

// ---- thyroid gland --------------------------------------------------------
DT      : 2.75   : TSH EC50 for secretion (mIU/L; Dietrich 2016)
KGHYP   : 0.0167 : hypertrophy turnover (1/d, t1/2 ~6 wk)  ASSUMPTION
GMAX    : 1.0    : maximal extra hypertrophy (x)  ASSUMPTION
GK      : 10     : TSH excess (x baseline) for half-maximal hypertrophy  ASSUMPTION
KTPO    : 0.01   : TPOAb turnover (1/d)  ASSUMPTION
TPO50   : 200    : TPOAb for half-maximal destruction (IU/mL)  ASSUMPTION
KDES    : 0.0613 : max autoimmune destruction rate (1/y)  (FITTED, Vanderpump 1995)

// ---- central feedback -----------------------------------------------------
AT4     : 0.1261  : weight of FT4 in the central T3 signal (FITTED, Fish 1987)
KPSIG   : 1.9    : central T3 signal equilibration (1/d; TSH nadir ~12 h after LT3)
NP      : 10.467  : pituitary Hill exponent on the central signal (FITTED, Biondi 1993)
RP      : 4      : acute pituitary reserve (max/basal secretion per unit capacity)
RC      : 5.2    : chronic thyrotroph reserve (max/basal capacity); (1+RP)(1+RC)*3 ~ 93x basal TSH
KCAP    : 0.0351  : thyrotroph capacity adaptation (1/d) (FITTED, Leboeuf 2007)
CTRH    : 0.5    : TRH ceiling (max = (1+CTRH)/CTRH = 3x)
KTRH    : 4.8    : TRH turnover (1/d)  ASSUMPTION
KTSH    : 16.6   : TSH elimination (1/d; plasma t1/2 ~1 h)

// ---- drugs ----------------------------------------------------------------
F4      : 0.81   : LT4 absorption (Fish 1987)
KA4     : 1.2    : LT4 absorption rate (1/h)  ASSUMPTION (absorbed mostly within 3 h, Wenzel 1977)
F3      : 0.95   : LT3 absorption
KA3     : 0.6054   : LT3 absorption rate (1/h) (FITTED, Jonklaas 2015: TT3 Tmax 2.5 h)
FCA     : 0.9575  : absorption multiplier with calcium carbonate 1200 mg (FITTED, Singh 2000)

// ---- read-outs ------------------------------------------------------------
WT4     : 0.3    : T4 agonism relative to T3 at the receptor (affinity ~1/10, [FT4]/[FT3] ~3)
HR0     : 70     : euthyroid heart rate (bpm)
HRMIN   : 48     : heart rate at zero occupancy (bpm)  ASSUMPTION
GHR     : 0.8291  : heart-rate gain (FITTED, Biondi 1993)
KHR     : 3.6    : HR equilibration (1/d; HR rises ~5 h after LT3, Jonklaas 2015)
LDL0    : 3.2    : euthyroid LDL-C (mmol/L)
KLDL    : 0.35   : LDL fractional catabolic rate (1/d)
GLDL    : 0.590   : LDL-receptor T3 gain (FITTED, Danese 2000)
LDLFMIN : 0.35   : T3-independent share of LDL clearance  ASSUMPTION
REEMIN  : 0.60   : REE at zero occupancy (myxoedema, -40 %)  ASSUMPTION
GREE    : 0.6394  : REE gain (FITTED, al-Adsani 1997)
SYMBG   : 15     : background symptom score in euthyroid adults  ASSUMPTION
SYMMAX  : 70     : symptom range  ASSUMPTION
SYMEC   : 0.60   : tissue T3 (rel) at half-maximal symptoms  ASSUMPTION
SYMN    : 4      : symptom Hill  ASSUMPTION
KSYM    : 0.05   : symptom equilibration (1/d, weeks)  ASSUMPTION
GCTX    : 1.5    : bone resorption gain  ASSUMPTION
KCTX    : 0.05   : CTX equilibration (1/d)  ASSUMPTION
KBMD    : 2.0    : BMD loss per unit excess CTX (%/y)  ASSUMPTION
AF0     : 0.010  : baseline AF incidence (1/y; Sawin 1994, age >= 60)
BAF     : 4.604    : AF hazard gain on cardiac occupancy (FITTED, Sawin 1994)
WGAIN   : 25     : kg per unit REE deficit at equilibrium  ASSUMPTION (illustrative)
KWT     : 0.012  : weight equilibration (1/d)  ASSUMPTION

$CMT @annotated
TRH    : hypothalamic TRH drive (relative)
PSIG   : central (hypothalamic/pituitary) T3 signal (relative)
TSH    : serum TSH (mIU/L)
CAPT   : thyrotroph secretory capacity (relative; hyperplasia / suppression)
HTHY   : functional thyrocyte mass (relative)
GHYP   : TSH-driven hypertrophy (x)
TPOAB  : anti-TPO antibody (IU/mL)
T4C    : T4 fast pool (nmol)
T4P    : T4 slow pool (nmol)
T3C    : T3 fast pool (nmol)
T3T    : T3 tissue pool (nmol)
RT3    : reverse T3 (nmol)
D2     : peripheral D2 activity (relative)
GUT4   : levothyroxine in gut (nmol)
GUT3   : liothyronine in gut (nmol)
HR     : heart rate (bpm)
LDL    : LDL cholesterol (mmol/L)
REE    : resting energy expenditure (relative)
SYM    : hypothyroid symptom score (0-100)
CTX    : bone resorption marker (relative)
BMD    : bone mineral density change (%)
AFCUM  : cumulative AF hazard
WT     : body-weight change (kg)
TSHAUC : days with TSH > 4.5 mIU/L

$GLOBAL
#define POS(x) ((x) > 0.0 ? (x) : 0.0)

$MAIN
// ---------------- scale & back-solve the euthyroid steady state ------------
double sc   = BW / 70.0;
double v4c   = V4C * sc;
double v3c   = V3C * sc;
double v3tot = V3TOT * sc;
double vrt3  = VRT3 * sc;
double a4c0 = TT4_0 * v4c;                       // nmol in fast pool
double a4p0 = TT4_0 * (V4TOT * sc - v4c);        // nmol in slow pool
double k4   = log(2.0) / T4HALF;                 // 1/d
double P4   = k4 * (a4c0 + a4p0);                // T4 production, nmol/d
double P3   = KT3 * TT3_0 * v3tot;               // T3 production, nmol/d
double sec3_0 = FTHY3 * P3;
double conv0  = P3 - sec3_0;                     // T4->T3, nmol/d
double d3f0   = FD3 * P4;                        // T4->rT3, nmol/d
double conj0  = P4 - conv0 - d3f0;               // conjugation/biliary, nmol/d
double kconv  = conv0 / a4c0;
double kconj  = conj0 / a4c0;
double kd3    = d3f0 / a4p0;
double kcp4   = (KPC4 + kd3) * a4p0 / a4c0;
double a3c0   = TT3_0 * v3c;
double a3t0   = TT3_0 * v3tot - a3c0;
double kel3   = P3 / a3t0;
double kct3   = (KTC3 + kel3) * a3t0 / a3c0;
double krt3   = d3f0 / (RT3_REF * vrt3);
double fsec0  = TSH_REF / (TSH_REF + DT);
double S4max  = P4 / fsec0;                      // nmol/d at HTHY = GHYP = 1
double S3max  = sec3_0 / fsec0;

if (SEED_IC > 0.5) {
  TRH_0 = 1; PSIG_0 = 1; TSH_0 = TSH_REF; CAPT_0 = 1;
  HTHY_0 = HTHY0; GHYP_0 = 1; TPOAB_0 = TPO_SET;
  T4C_0 = a4c0; T4P_0 = a4p0; T3C_0 = a3c0; T3T_0 = a3t0;
  RT3_0 = RT3_REF * vrt3; D2_0 = 1;
  HR_0 = HR0; LDL_0 = LDL0; REE_0 = 1; SYM_0 = SYMBG; CTX_0 = 1;
  BMD_0 = 0; AFCUM_0 = 0; WT_0 = 0; TSHAUC_0 = 0;
}

F_GUT4 = F4 * FABS;
F_GUT3 = F3;

$ODE
// ---------------- free hormone (TBG binding limits the free fraction) ------
double tt4  = T4C / v4c;                         // nmol/L
double tt3  = T3C / v3c;
double fr4  = (tt4 / TT4_0) / TBG_REL;           // FT4 relative to euthyroid
double fr3  = (tt3 / TT3_0) / TBG_REL;
if (fr4 < 0) fr4 = 0;
if (fr3 < 0) fr3 = 0;
double fr3t = T3T / a3t0;                        // tissue T3 relative

// ---------------- deiodinases -----------------------------------------------
double d1rel   = pow(fr3 + 1e-9, GD1);
double d2targ  = D2CAP * (1.0 + KUB) / (1.0 + KUB * fr4);
double conv    = kconv * a4c0 * fr4 * ((1.0 - FD2) * d1rel + FD2 * D2);
double conj    = kconj * CLMULT * a4c0 * fr4;
double d3flux  = kd3 * T4P;

// ---------------- thyroid gland --------------------------------------------
double tsh    = POS(TSH);
double fsec   = tsh / (tsh + DT);
double gland  = POS(HTHY) * GHYP;
double sec4   = S4max * gland * fsec;
double sec3   = S3max * gland * fsec;
double xs     = POS(tsh / TSH_REF - 1.0);
double gtarg  = 1.0 + GMAX * xs / (xs + GK);
double dest   = (KDES / 365.0) * TPOAB / (TPOAB + TPO50);   // 1/d

// ---------------- central feedback -----------------------------------------
double sig     = AT4 * fr4 + (1.0 - AT4) * fr3;  // central D2 is ubiquitination-resistant
double psig    = POS(PSIG);
double trhtarg = (1.0 + CTRH) / (CTRH + psig);
double inh     = (1.0 + RP) / (1.0 + RP * pow(psig, NP));      // acute (minutes-hours)
double captarg = (1.0 + RC) / (1.0 + RC * pow(psig, NP));      // chronic (weeks)
double tshsec  = KTSH * TSH_REF * TRH * inh * POS(CAPT);

// ---------------- receptor occupancies driving read-outs -------------------
double occc = (fr3 + WT4 * fr4) / (1.0 + WT4);         // heart/liver (plasma T3 + T4 agonism)
double occt = (fr3t + WT4 * fr4) / (1.0 + WT4);        // brain/muscle tissue pool
// heart rate: power law above euthyroid, saturating towards HRMIN below
double hrt  = occc > 1.0 ? HR0 * pow(occc, GHR)
                         : HRMIN + (HR0 - HRMIN) * pow(occc + 1e-9, GHR * HR0 / (HR0 - HRMIN));
double reet = occt > 1.0 ? pow(occt, GREE)
                         : REEMIN + (1.0 - REEMIN) * pow(occt + 1e-9, GREE / (1.0 - REEMIN));
double symt = SYMBG + SYMMAX * (pow(SYMEC, SYMN) / (pow(SYMEC, SYMN) + pow(occt + 1e-9, SYMN))
                               - pow(SYMEC, SYMN) / (pow(SYMEC, SYMN) + 1.0));
if (symt < 0) symt = 0;
if (symt > 100) symt = 100;
double ctxt = pow(occt + 1e-9, GCTX);
double ldlclr = KLDL * (LDLFMIN + (1.0 - LDLFMIN) * pow(occc + 1e-9, GLDL / (1.0 - LDLFMIN)));

// ---------------- ODEs (per hour = per day / 24) -----------------------------
dxdt_TRH   = (KTRH / 24.0) * (trhtarg - TRH);
dxdt_PSIG  = (KPSIG / 24.0) * (sig - PSIG);
dxdt_TSH   = (tshsec - KTSH * TSH) / 24.0;
dxdt_CAPT  = (KCAP / 24.0) * (captarg - CAPT);
dxdt_HTHY  = -dest * HTHY / 24.0;
dxdt_GHYP  = (KGHYP / 24.0) * (gtarg - GHYP);
dxdt_TPOAB = (KTPO / 24.0) * (TPO_SET - TPOAB);

dxdt_T4C = (sec4 + KPC4 * T4P - kcp4 * a4c0 * fr4 - conv - conj) / 24.0 + KA4 * GUT4;
dxdt_T4P = (kcp4 * a4c0 * fr4 - KPC4 * T4P - d3flux) / 24.0;
dxdt_T3C = (sec3 + conv + KTC3 * T3T - kct3 * a3c0 * fr3) / 24.0 + KA3 * GUT3;
dxdt_T3T = (kct3 * a3c0 * fr3 - KTC3 * T3T - kel3 * pow(fr3t + 1e-9, GT3) * T3T) / 24.0;
dxdt_RT3 = (d3flux - krt3 * RT3) / 24.0;
dxdt_D2  = (KD2 / 24.0) * (d2targ - D2);
dxdt_GUT4 = -KA4 * GUT4;
dxdt_GUT3 = -KA3 * GUT3;

dxdt_HR    = (KHR / 24.0) * (hrt - HR);
dxdt_LDL   = (KLDL * LDL0 - ldlclr * LDL) / 24.0;
dxdt_REE   = (0.1 / 24.0) * (reet - REE);
dxdt_SYM   = (KSYM / 24.0) * (symt - SYM);
dxdt_CTX   = (KCTX / 24.0) * (ctxt - CTX);
dxdt_BMD   = -(KBMD / 8766.0) * (CTX - 1.0);
dxdt_AFCUM = (AF0 / 8766.0) * exp(BAF * (occc - 1.0));
dxdt_WT    = (KWT / 24.0) * (WGAIN * (1.0 - REE) * sc - WT);
dxdt_TSHAUC = (1.0 / (1.0 + exp(-20.0 * (TSH - 4.5)))) / 24.0;   // smooth step

$TABLE
double TT4n   = T4C / v4c;
double TT3n   = T3C / v3c;
double FT4    = FT4_0 * (TT4n / TT4_0) / TBG_REL;
double FT3    = FT3_0 * (TT3n / TT3_0) / TBG_REL;
double RT3n   = RT3 / vrt3;
double TT4ug  = TT4n * 0.0777;                   // ug/dL
double TT3ng  = TT3n * 65.1;                     // ng/dL
double FT4ng  = FT4 * 0.0777;                    // ng/dL
double FT3pg  = FT3 * 0.651;                     // pg/mL
double T3T4   = FT4 > 0.5 ? FT3 / FT4 : 0.0;          // undefined when FT4 ~ 0
double OCCT   = ((T3T / a3t0) + WT4 * (FT4 / FT4_0)) / (1.0 + WT4);
double OCCC   = ((FT3 / FT3_0) + WT4 * (FT4 / FT4_0)) / (1.0 + WT4);
double AFRISK = 1.0 - exp(-AFCUM);
double SECT4  = S4max * POS(HTHY) * GHYP * POS(TSH) / (POS(TSH) + DT) / 1.287;  // ug/d
double TSHlog = log10(POS(TSH) + 1e-4);

$CAPTURE @annotated
TT4n   : total T4 (nmol/L)
TT3n   : total T3 (nmol/L)
FT4    : free T4 (pmol/L)
FT3    : free T3 (pmol/L)
RT3n   : reverse T3 (nmol/L)
TT4ug  : total T4 (ug/dL)
TT3ng  : total T3 (ng/dL)
FT4ng  : free T4 (ng/dL)
FT3pg  : free T3 (pg/mL)
T3T4   : FT3/FT4 molar ratio
OCCT   : tissue receptor occupancy (relative)
OCCC   : cardiac/hepatic occupancy (relative)
AFRISK : cumulative AF risk
SECT4  : thyroidal T4 secretion (ug/d)
TSHlog : log10 TSH

$ENV
## ---------------------------------------------------------------------------
## unit helpers
## ---------------------------------------------------------------------------
LT4_NMOL <- function(ug) ug * 0.9725 / 0.77687   # levothyroxine sodium -> nmol T4
LT3_NMOL <- function(ug) ug * 0.967  / 0.65097   # liothyronine sodium  -> nmol T3

CMT_NAMES <- c("TRH","PSIG","TSH","CAPT","HTHY","GHYP","TPOAB","T4C","T4P","T3C","T3T",
               "RT3","D2","GUT4","GUT3","HR","LDL","REE","SYM","CTX","BMD",
               "AFCUM","WT","TSHAUC")

## state_of(): the complete state vector from one simulated row.  Use it with
## SEED_IC = 0 to start a scenario from a converged patient, not from the
## euthyroid seed (an assignment in $MAIN would otherwise overwrite init()).
state_of <- function(row) as.list(row[1, CMT_NAMES])

## reset_trackers(): zero the cumulative read-outs at the start of a scenario
reset_trackers <- function(st) {
  st$BMD <- 0; st$AFCUM <- 0; st$TSHAUC <- 0; st$WT <- st$WT; st
}

## dosing: daily LT4 (06:00) and LT3 (06:00 or split 06:00/18:00) for n days
dose_ev <- function(lt4 = 0, lt3 = 0, days = 365, lt3_split = FALSE,
                    weekly = FALSE, start = 0) {
  e <- NULL
  if (lt4 > 0) {
    e <- if (weekly) ev(time = start, amt = LT4_NMOL(7 * lt4), cmt = "GUT4",
                        ii = 168, addl = floor(days / 7) - 1)
         else ev(time = start, amt = LT4_NMOL(lt4), cmt = "GUT4",
                 ii = 24, addl = days - 1)
  }
  if (lt3 > 0) {
    if (lt3_split) {
      e3 <- ev(time = start, amt = LT3_NMOL(lt3 / 2), cmt = "GUT3", ii = 24, addl = days - 1) +
            ev(time = start + 12, amt = LT3_NMOL(lt3 / 2), cmt = "GUT3", ii = 24, addl = days - 1)
    } else {
      e3 <- ev(time = start, amt = LT3_NMOL(lt3), cmt = "GUT3", ii = 24, addl = days - 1)
    }
    e <- if (is.null(e)) e3 else e + e3
  }
  e
}

## sim_patient(): converge an UNTREATED patient (given HTHY etc.) and return the
## last row; the run-in is long enough for the 6-week hypertrophy constant.
sim_patient <- function(mod, pars = list(), years = 4) {
  m <- param(mod, c(pars, list(SEED_IC = 1)))
  if (!is.null(pars$HTHY0)) m <- param(m, HTHY0 = pars$HTHY0)
  as.data.frame(mrgsim(m, end = years * 8766, delta = 24 * 30,
                       atol = 1e-10, rtol = 1e-8)) |>
    (\(d) d[nrow(d), , drop = FALSE])()
}

## run_regimen(): start from a converged state and run a regimen.
run_regimen <- function(mod, state, pars = list(), lt4 = 0, lt3 = 0,
                        days = 365, delta = 6, lt3_split = FALSE,
                        weekly = FALSE, label = NULL) {
  m  <- param(mod, c(pars, list(SEED_IC = 0))) |> init(reset_trackers(state))
  e  <- dose_ev(lt4, lt3, days, lt3_split, weekly)
  o  <- if (is.null(e)) mrgsim(m, end = days * 24, delta = delta)
        else mrgsim(m, events = e, end = days * 24, delta = delta)
  d  <- as.data.frame(o)
  d$day <- d$time / 24
  if (!is.null(label)) d$arm <- label
  d
}

## dose_average(): mean of the last dosing day (removes the LT3/LT4 sawtooth)
day_mean <- function(d, day_from) {
  x <- d[d$day > day_from & d$day <= day_from + 1, ]
  as.data.frame(lapply(x[, sapply(x, is.numeric)], mean))
}

## steady_on(): mean over the last day after `days` of a regimen
steady_on <- function(mod, state, pars = list(), lt4 = 0, lt3 = 0,
                      days = 200, ...) {
  d <- run_regimen(mod, state, pars, lt4, lt3, days, delta = 1, ...)
  day_mean(d, days - 1)
}

## titrate(): clinician loop -- check TSH every `every` days, adjust LT4 by
## 12.5/25 ug towards a TSH target window.  Returns the whole trajectory.
titrate <- function(mod, state, pars = list(), start = 50, lo = 0.5, hi = 2.5,
                    every = 42, visits = 8, step = 25) {
  dose <- start; st <- state; out <- list()
  for (v in seq_len(visits)) {
    d <- run_regimen(mod, st, pars, lt4 = dose, days = every, delta = 6)
    d$day <- d$day + (v - 1) * every; d$dose <- dose; d$visit <- v
    out[[v]] <- d
    last <- d[nrow(d), ]
    st <- state_of(last)
    tsh <- last$TSH
    if (tsh > hi) dose <- dose + (if (tsh > 10) 2 * step else step)
    else if (tsh < lo) dose <- max(0, dose - step / 2)
  }
  do.call(rbind, out)
}

## h_for_tsh(): functional thyroid mass that gives an untreated steady TSH
h_for_tsh <- function(mod, tsh, pars = list())
  uniroot(function(h) log(sim_patient(mod, c(list(HTHY0 = h), pars), years = 3)$TSH) - log(tsh),
          c(0.01, 1), tol = 1e-5)$root

## dose_for_tsh(): LT4 dose (ug/d) that gives a target steady TSH
dose_for_tsh <- function(mod, state, tsh, pars = list(), lo = 0, hi = 400)
  uniroot(function(d) log(steady_on(mod, state, pars, lt4 = d, days = 400)$TSH) - log(tsh),
          c(lo, hi), tol = 0.02)$root

## ---------------------------------------------------------------------------
## Patients used by the scenarios
## ---------------------------------------------------------------------------
patients <- function(mod) {
  list(
    euthyroid    = sim_patient(mod, list(HTHY0 = 1)),
    athyreotic   = sim_patient(mod, list(HTHY0 = 0)),
    hashimoto    = sim_patient(mod, list(HTHY0 = 0.08)),   # overt: TSH ~60, FT4 ~6
    subclinical  = sim_patient(mod, list(HTHY0 = 0.375)))  # TSH ~6.4 (TRUST)
}

## ---------------------------------------------------------------------------
## SCENARIOS (each returns a long data frame with an `arm` column)
## ---------------------------------------------------------------------------
## 1. LT4 dose-response in an athyreotic adult (steady state)
scenario_dose_response <- function(mod, doses = seq(0, 200, 12.5), pars = list()) {
  pt <- sim_patient(mod, c(list(HTHY0 = 0), pars))
  do.call(rbind, lapply(doses, function(dd) {
    r <- steady_on(mod, state_of(pt), pars, lt4 = dd, days = 400)
    data.frame(dose = dd, ugkg = dd / (if (is.null(pars$BW)) 70 else pars$BW),
               TSH = r$TSH, FT4 = r$FT4, FT3 = r$FT3, TT4 = r$TT4n, TT3 = r$TT3n,
               RT3 = r$RT3n, HR = r$HR, LDL = r$LDL, REE = r$REE, SYM = r$SYM)
  }))
}

## 2. Overt Hashimoto: full-dose start vs low-dose titration
scenario_overt <- function(mod, days = 365) {
  pt <- state_of(sim_patient(mod, list(HTHY0 = 0.08)))
  full <- run_regimen(mod, pt, lt4 = 112.5, days = days, label = "full dose 1.6 ug/kg")
  low  <- titrate(mod, pt, start = 25, visits = ceiling(days / 42))
  low$arm <- "start 25 ug, titrate q6wk"
  none <- run_regimen(mod, pt, days = days, label = "untreated")
  rbind(full[, intersect(names(full), names(low))],
        low[,  intersect(names(full), names(low))],
        none[, intersect(names(full), names(low))])
}

## 3. TRUST-like subclinical hypothyroidism: LT4 50 ug vs placebo
scenario_trust <- function(mod, days = 365) {
  pt <- state_of(sim_patient(mod, list(HTHY0 = 0.375)))
  rbind(run_regimen(mod, pt, lt4 = 50, days = days, label = "LT4 50 ug"),
        run_regimen(mod, pt, days = days, label = "placebo"))
}

## stable_on(): the converged state of a patient kept on an LT4 dose for `days`
## (scenarios that SWITCH a stable patient must start here, not from untreated)
stable_on <- function(mod, pt, lt4, pars = list(), days = 400) {
  d <- run_regimen(mod, pt, pars, lt4 = lt4, days = days, delta = 24)
  state_of(d[nrow(d), ])
}

## 4. LT4 vs LT4+LT3 (Bunevicius 1999: stable patients, 50 ug of the usual
##    T4 dose replaced by 12.5 ug T3 for 5 weeks)
scenario_combo <- function(mod, base_dose = 125, days = 35) {
  st <- stable_on(mod, state_of(sim_patient(mod, list(HTHY0 = 0))), base_dose)
  rbind(run_regimen(mod, st, lt4 = base_dose, days = days, delta = 1, label = "LT4 alone"),
        run_regimen(mod, st, lt4 = base_dose - 50, lt3 = 12.5, days = days, delta = 1,
                    label = "LT4-50 + LT3 12.5 once"),
        run_regimen(mod, st, lt4 = base_dose - 50, lt3 = 12.5, days = days, delta = 1,
                    lt3_split = TRUE, label = "LT4-50 + LT3 6.25 bid"))
}

## 5. Absorption (stable athyreotic patient): calcium, gastritis, weekly dosing
scenario_absorption <- function(mod, dose = 125, days = 120) {
  st <- stable_on(mod, state_of(sim_patient(mod, list(HTHY0 = 0))), dose)
  rbind(run_regimen(mod, st, lt4 = dose, days = days, label = "LT4 alone"),
        run_regimen(mod, st, list(FABS = param(mod)$FCA), lt4 = dose, days = days,
                    label = "with calcium carbonate"),
        run_regimen(mod, st, list(FABS = 0.78), lt4 = dose, days = days,
                    label = "atrophic gastritis / PPI (F x0.78)"),
        run_regimen(mod, st, lt4 = dose, days = days, weekly = TRUE,
                    label = "same dose once weekly"))
}

## 6. TSH suppression (thyroid cancer): 1.8 vs 2.3 ug/kg, 10 years
scenario_suppression <- function(mod, years = 10) {
  pt <- state_of(sim_patient(mod, list(HTHY0 = 0)))
  rbind(run_regimen(mod, pt, lt4 = 125, days = years * 365, delta = 24 * 7,
                    label = "replacement 1.8 ug/kg"),
        run_regimen(mod, pt, lt4 = 162.5, days = years * 365, delta = 24 * 7,
                    label = "suppressive 2.3 ug/kg"))
}

## 7. LT4 withdrawal (pre-radioiodine) and the 4-6 week TSH rise
scenario_withdrawal <- function(mod, dose = 150, days = 49) {
  pt  <- state_of(sim_patient(mod, list(HTHY0 = 0)))
  on  <- run_regimen(mod, pt, lt4 = dose, days = 400, delta = 24)
  st  <- state_of(on[nrow(on), ])
  rbind(run_regimen(mod, st, days = days, delta = 6, label = "LT4 stopped"),
        run_regimen(mod, st, lt3 = 50, days = 21, delta = 6, label = "LT3 50 ug x 3 wk") |>
          (\(a) rbind(a, transform(run_regimen(mod, state_of(a[nrow(a), ]), days = days - 21,
                                                delta = 6, label = "LT3 50 ug x 3 wk")[-1, ],
                                    day = day + 21, time = time + 21 * 24)))())
}

## 8. Hashimoto natural history (TPOAb+, untreated), 20 years.
## natural_history() starts from the CONVERGED patient (thyroid mass h0, no
## autoimmunity) and then switches the anti-TPO titre on; starting from the
## euthyroid seed would add a spurious first-week FT4 dip.
natural_history <- function(mod, h0, tpo = 600, years = 20, delta = 24 * 30) {
  st <- state_of(sim_patient(mod, list(HTHY0 = h0)))
  st$TPOAB <- tpo
  m <- param(mod, TPO_SET = tpo, SEED_IC = 0) |> init(reset_trackers(st))
  d <- as.data.frame(mrgsim(m, end = years * 8766, delta = delta))
  d$day <- d$time / 24; d
}
## time to overt hypothyroidism (FT4 < 12 pmol/L), years (cap = years)
time_to_overt <- function(mod, h0, tpo = 600, years = 30, ft4 = 12) {
  d <- natural_history(mod, h0, tpo, years, delta = 24 * 7)
  i <- which(d$FT4 < ft4)[1]; if (is.na(i)) years else d$time[i] / 8766
}
scenario_natural <- function(mod, years = 20, tpo = 600, h0 = 0.6) {
  d <- natural_history(mod, h0, tpo, years); d$arm <- "TPOAb+ untreated"; d
}

## 9. Estrogen (TBG x1.7) in an LT4-dependent woman
scenario_estrogen <- function(mod, dose = 100, days = 180) {
  pt <- state_of(sim_patient(mod, list(HTHY0 = 0, BW = 62)))
  on <- run_regimen(mod, pt, list(BW = 62), lt4 = dose, days = 400, delta = 24)
  st <- state_of(on[nrow(on), ])
  rbind(run_regimen(mod, st, list(BW = 62), lt4 = dose, days = days, label = "no estrogen"),
        run_regimen(mod, st, list(BW = 62, TBG_REL = 1.7), lt4 = dose, days = days,
                    label = "oral estrogen (TBG x1.7)"))
}

scenario_all <- function(mod) {
  list(dose_response = scenario_dose_response(mod),
       overt         = scenario_overt(mod),
       trust         = scenario_trust(mod),
       combo         = scenario_combo(mod),
       absorption    = scenario_absorption(mod),
       suppression   = scenario_suppression(mod),
       withdrawal    = scenario_withdrawal(mod),
       natural       = scenario_natural(mod),
       estrogen      = scenario_estrogen(mod))
}
