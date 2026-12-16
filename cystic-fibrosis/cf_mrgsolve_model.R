## ============================================================================
## Cystic Fibrosis (CF) QSP Model — mrgsolve implementation  (v2, 2026-12-16)
## ============================================================================
## v1 (2026-07) never compiled.  It carried four independent classes of C++
## errors ($CAPTURE names redeclared by `capture` in $TABLE, a $PARAM named
## FEV1_0 colliding with the init alias of compartment FEV1, $TABLE reading
## $ODE/$MAIN locals, and a `param()` call passing the init `Damage_0`), so no
## number it printed had ever been produced by a solver.  Its PK was also wrong
## by 3- to 12-fold against the FDA labels, its CFTR trafficking compartments
## were dead states that fed nothing, and its P. aeruginosa carrying capacity
## was 1e8 in units of 1e-6 CFU/mL.  This file is a rebuild.
##
## DESIGN
##   * Time unit is HOURS throughout (PK fidelity); plots convert to days.
##   * 25 ODE states: 10 PK + 15 disease.
##   * CFTR function is READ FROM the trafficking compartments, not recomputed
##     algebraically, so band-B/band-C are live states.
##   * The untreated patient starts at its own steady state: inits are solved
##     in $MAIN from the parameters (see cf_validation_check.R section A).
##
## CALIBRATION POLICY (see cf_validation_report.md)
##   IN SAMPLE  — drug PK (fitted to the four FDA labels by cf_calibration.R)
##                and CFTR function (fitted to five sweat-chloride anchors).
##   OUT OF SAMPLE — everything downstream of CFTR function: ppFEV1, pulmonary
##                exacerbation rate ratios, BMI, CFQ-R, sputum P. aeruginosa
##                density.  Only ONE ppFEV1 anchor (ETI, Middleton 2019) is
##                used to set the mucus->obstruction gain; the other three
##                modulator regimens are predictions.
##
## PK TARGETS (steady state, patients with CF, fed; FDA prescribing info)
##   TRIKAFTA USPI Table 7 (rev 3/2026) ELX 200 qd / TEZ 100 qd / IVA 150 q12h
##     ELX  AUC0-24 162 ug*h/mL   Cmax 9.2   tmax 6 h   t1/2eff 27.4 h  V/F 53.7 L
##     TEZ  AUC0-24 89.3          Cmax 7.7   tmax 3 h   t1/2eff 25.1 h  V/F 82.0 L
##     IVA  AUC0-12 11.7          Cmax 1.2   tmax 4 h   t1/2eff 15.0 h  V/F 293 L
##   SYMDEKO USPI Table 7  TEZ 100 qd / IVA 150 q12h
##     TEZ  AUC0-24 84.5  Cmax 5.95  t1/2eff 15.0 h ;  IVA AUC0-12 11.3  Cmax 1.17
##   ORKAMBI USPI Table 4  LUM 400 q12h / IVA 250 q12h
##     LUM  AUC0-12 198   Cmax 25.0  t1/2 25.2 h
##     IVA  AUC0-12 3.66  Cmax 0.602 t1/2 9.34 h   <- CYP3A induction by LUM
##   KALYDECO USPI  IVA 150 mg single dose fed: AUC 10.6 ug*h/mL, Cmax 0.768,
##     tmax 4 h, t1/2 12 h, V/F 353 L
##   The labels are internally inconsistent (TRIKAFTA quotes CL/F 0.79 L/h for
##   tezacaftor but AUC 89.3 for a 100 mg dose, which implies 1.12 L/h).  This
##   model fits CL/F to the reported AUC, because AUC is what drives the PD.
##
## CLINICAL TARGETS
##   STRIVE   Ramsey 2011 NEJM 365:1663  IVA, G551D, 48 wk:
##            ppFEV1 +10.6 pp, sweat Cl -48.1 mmol/L, exacerbation HR 0.46
##   TRAFFIC/TRANSPORT Wainwright 2015 NEJM 373:220  LUM/IVA, F508del/F508del:
##            ppFEV1 +2.6 to +3.0 pp, sweat Cl ~ -8 mmol/L, exac RR 0.61-0.70
##   EVOLVE   Taylor-Cousar 2017 NEJM 377:2013  TEZ/IVA, F508del/F508del, 24 wk:
##            ppFEV1 +4.0 pp, sweat Cl -10.1 mmol/L, exac RR 0.65
##   VX-445-102 Middleton 2019 NEJM 381:1809  ETI, F508del/MF, 24 wk:
##            ppFEV1 +14.3 pp, sweat Cl -41.8 mmol/L, exac RR 0.37,
##            BMI +1.04 kg/m2, CFQ-R respiratory +20.2 points
##   VX-445-103 Heijerman 2019 Lancet 394:1940  ETI vs TEZ/IVA, F508del/F508del,
##            4 wk: ppFEV1 +10.0 pp, sweat Cl -45.1 mmol/L
##   (v1 attributed VX-445-103 to a trial called "AURORA".  No such CF trial
##   exists; the acronym was invented.  v1 also called EVOLVE "EVOLENT".)
##
## Run the demonstration scenarios with:   CF_RUN=1 Rscript cf_mrgsolve_model.R
## Sourcing this file without CF_RUN defines `cf_mod` and the helpers only.
## ============================================================================

suppressPackageStartupMessages(library(mrgsolve))

cf_code <- '
$PROB
Cystic Fibrosis QSP model v2 - CFTR modulator PK/PD, ASL, infection,
neutrophilic inflammation, structural damage and ppFEV1.

$PARAM @annotated
// ---- regimen switches ---------------------------------------------------
MUT      : 2    : mutation class (0 none/WT, 1 classI, 2 F508del, 3 G551D, 4 classIV residual)
LUM_ON   : 0    : 1 = lumacaftor co-administered (drives CYP3A induction of ivacaftor)
TOB_ON   : 0    : 1 = inhaled tobramycin 300 mg bid on/off cycling
PERT_ON  : 1    : 1 = pancreatic enzyme replacement therapy
DNASE_ON : 0    : 1 = dornase alfa
HTS_ON   : 0    : 1 = hypertonic saline 7%

// ---- ivacaftor PK (2-cmt oral, mg and L -> ug/mL) ------------------------
IVA_KA   : 0.2454  : ivacaftor absorption rate (1/h)
IVA_CL   : 12.821 : ivacaftor apparent clearance CL/F (L/h)
IVA_V1   : 161.72  : ivacaftor central volume V1/F (L)
IVA_V2   : 115.72 : ivacaftor peripheral volume V2/F (L)
IVA_Q    : 8.461   : ivacaftor intercompartmental clearance (L/h)
IVA_IND  : 5.328  : fold increase in ivacaftor CL/F when lumacaftor is co-dosed

// ---- tezacaftor PK (1-cmt oral) -----------------------------------------
TEZ_KA   : 0.9748  : tezacaftor absorption rate (1/h)
TEZ_CL   : 1.1198  : tezacaftor CL/F (L/h)
TEZ_V    : 40.551  : tezacaftor V/F (L)

// ---- elexacaftor PK (1-cmt oral) ----------------------------------------
ELX_KA   : 0.3139  : elexacaftor absorption rate (1/h)
ELX_CL   : 1.2346  : elexacaftor CL/F (L/h)
ELX_V    : 48.802  : elexacaftor V/F (L)

// ---- lumacaftor PK (1-cmt oral) -----------------------------------------
LUM_KA   : 0.3500  : lumacaftor absorption rate (1/h)
LUM_CL   : 2.0202  : lumacaftor CL/F (L/h)
LUM_V    : 73.446  : lumacaftor V/F (L)

// ---- inhaled tobramycin --------------------------------------------------
TOB_KE   : 0.35  : tobramycin sputum elimination rate (1/h)
TOB_VS   : 0.25  : effective sputum distribution volume (L) giving ug/mL
// Sputum tobramycin reaches ~1200 ug/mL, 50x the planktonic EC50, so without
// a well-protected reservoir a 28-day cycle sterilises the airway: the first
// version of this model predicted a 6.9 log10 fall where TOBI delivers ~1.1.
// Aminoglycoside penetration into P. aeruginosa biofilm is reported below 1%,
// and with TOB_BIOF at 0.002 the biofilm pool can only drain at its own
// detachment rate, which reproduces the observed ~1 log10.
TOB_EMAX : 0.55  : maximal tobramycin kill rate on planktonic Pa (1/h)
TOB_EC50 : 25.0  : tobramycin sputum EC50 (ug/mL)
TOB_BIOF : 0.002 : fraction of tobramycin kill reaching biofilm Pa

// ---- CFTR biosynthesis / trafficking ------------------------------------
KSYN     : 100.0 : CFTR nascent synthesis rate (arb units/h)
KTRAF    : 0.75  : band B -> band C trafficking rate (1/h)
KERAD_WT : 0.25  : ERAD rate for correctly folding CFTR (1/h)
KERAD_MT : 99.2  : ERAD rate for F508del band B without corrector (1/h)
KINT     : 0.058 : apical membrane CFTR internalisation rate (1/h), t1/2 12 h
KINT_MT  : 0.232 : F508del membrane CFTR internalisation rate (1/h), t1/2 3 h
ERAD_FLD : 18758.0: fold reduction in F508del ERAD rate at full corrector effect
STAB_FLD : 3.8319  : fold reduction in F508del membrane turnover at full correction
TRAF_GN  : 0.620 : maximal fractional gain in trafficking by a full corrector

// ---- corrector pharmacodynamics (fitted, cf_calibration.R) ---------------
ELX_EMAX : 0.7489 : elexacaftor maximal correction
ELX_EC50 : 11.409  : elexacaftor EC50 on correction (ug/mL)
TEZ_EMAX : 0.3495 : tezacaftor maximal correction
TEZ_EC50 : 0.3545  : tezacaftor EC50 on correction (ug/mL)
LUM_EMAX : 0.3771 : lumacaftor maximal correction
LUM_EC50 : 2.0175  : lumacaftor EC50 on correction (ug/mL)

// ---- potentiator pharmacodynamics ---------------------------------------
PO_WT    : 0.40  : wild-type CFTR open probability
PO_F508  : 0.052 : F508del open probability at the membrane without potentiator
PO_G551  : 0.004 : G551D open probability without potentiator
PO_CL4   : 0.120 : class IV (residual conductance) open probability
IVA_EMAX : 1.00  : ivacaftor maximal occupancy of the potentiation effect
IVA_EC50 : 0.085 : ivacaftor EC50 for potentiation (ug/mL, total plasma)
IVA_HILL : 1.30  : ivacaftor Hill coefficient
POTMX_F5 : 0.95  : fraction of PO_WT reachable by ivacaftor on F508del channels
POTMX_G5 : 0.3032 : fraction of PO_WT reachable by ivacaftor on G551D channels
POTMX_C4 : 0.800 : fraction of PO_WT reachable by ivacaftor on class IV channels

// ---- sweat chloride readout ---------------------------------------------
SW_MAX   : 100.0 : sweat chloride at zero CFTR function (mmol/L)
SW_SPAN  : 90.764  : maximal fall in sweat chloride (mmol/L)
SW_F50   : 26.031  : CFTR function giving half-maximal sweat chloride fall (%)
SW_HILL  : 1.4904   : Hill coefficient of the sweat chloride readout

// ---- airway surface liquid ----------------------------------------------
ASL_KSEC : 0.4667 : CFTR-driven ASL secretion coefficient (um/h)
ASL_BAS  : 0.50   : CFTR-independent basal secretion (fraction)
ASL_KABS : 0.10   : ASL absorption rate (1/h)
ASL_ENAC : 0.167  : extra ENaC-driven absorption when CFTR is absent
HTS_GAIN : 0.55   : extra ASL from 7% hypertonic saline (um)

// ---- mucociliary clearance and mucus ------------------------------------
MCC_MAX  : 0.085 : maximal mucociliary clearance rate (1/h)
MCC_ASL50: 3.60  : ASL height giving half-maximal MCC (um)
MCC_HILL : 4.0   : steepness of the ASL -> MCC relation
MUC_KSEC : 0.020 : baseline mucin secretion (arb units/h)
MUC_KINF : 1.7967  : fold increase in mucin secretion per unit inflammation
MUC_COUGH: 0.012 : cough/physiotherapy clearance of mucus (1/h)
DNASE_GN : 0.30  : fractional gain in mucus clearance from dornase alfa

// ---- P. aeruginosa -------------------------------------------------------
PA_MU    : 0.052 : Pa net growth rate (1/h)
PA_KMAX  : 10.0  : Pa carrying capacity (units of 1e8 CFU/mL)
PA_KIMM  : 0.0020: innate/neutrophil killing coefficient (1/h per NEU unit)
PA_KATT  : 0.020 : planktonic -> biofilm attachment (1/h)
PA_KDET  : 0.004 : biofilm -> planktonic detachment (1/h)
PA_BMCC  : 0.15  : fraction of MCC that removes biofilm Pa
PA_SEED  : 1e-7  : environmental acquisition (units/h)

// ---- inflammation --------------------------------------------------------
IL8_BAS  : 12.0  : CFTR-independent IL-8 production (pg/mL/h)
IL8_CFTR : 26.0  : extra IL-8 production when CFTR function is absent (pg/mL/h)
IL8_PA   : 34.0  : IL-8 production per log10 Pa above 1e4 CFU/mL (pg/mL/h)
IL8_KDEG : 0.060 : IL-8 elimination (1/h)
NEU_KIN  : 0.65  : neutrophil recruitment rate constant (1/h)
NEU_IL50 : 900.0 : IL-8 giving half-maximal recruitment (pg/mL)
NEU_KOUT : 0.058 : neutrophil clearance (1/h), airway half-life 12 h
NE_K     : 0.42  : elastase release per neutrophil unit (1/h)
NE_KDEG  : 0.55  : elastase inactivation by antiproteases (1/h)

// ---- structural damage and lung function --------------------------------
DAM_K    : 4.17e-5: damage accrual per unit free elastase (1/h)
DAM_REP  : 0.00028: damage repair/remodelling (1/h)
DAM_EXAC : 0.65   : extra damage per unit exacerbation hazard
FEV1_MAX : 109.12  : ppFEV1 of a structurally intact CF lung (%)
DAM_50   : 2.70   : damage giving half-maximal structural ppFEV1 loss
OBS_MAX  : 31.987   : maximal reversible (mucus obstruction) ppFEV1 loss
OBS_MUC50: 11.262   : mucus load giving half-maximal obstruction
OBS_HILL : 1.5969    : steepness of the mucus -> obstruction relation
FEV1_KEQ : 0.0041 : rate at which ppFEV1 tracks its target (1/h), t1/2 1 week
AGE_DECL : 0.0    : additional age-related ppFEV1 decline (pp/h)

// ---- exacerbations, nutrition, quality of life ---------------------------
EX_H0    : 8.281e-6 : baseline exacerbation hazard (events/h)
EX_BPA   : 0.33   : log-hazard per log10 sputum Pa
EX_BNE   : 0.22   : log-hazard per unit free elastase
EX_BFEV  : 0.030  : log-hazard per ppFEV1 point below 70
BMI_MIN  : 20.0   : BMI with no CFTR function and no PERT (kg/m2)
BMI_PERT : 2.60   : BMI gained from pancreatic enzyme replacement
BMI_CFTR : 2.20   : BMI gained at full CFTR function
BMI_INFL : 0.18   : BMI lost per unit chronic inflammation
BMI_KEQ  : 0.0018 : rate at which BMI tracks its target (1/h)
CFQ_BAS  : 105.0  : CFQ-R respiratory score with no obstruction, no exacerbation
CFQ_BOBS : 1.42   : CFQ-R points lost per ppFEV1 point of reversible obstruction
CFQ_BEX  : 3.70e4 : CFQ-R points lost per unit exacerbation hazard
CFQ_KEQ  : 0.0060 : rate at which CFQ-R tracks its target (1/h)

$CMT @annotated
IVAG  : ivacaftor gut (mg)
IVAC  : ivacaftor central (mg)
IVAP  : ivacaftor peripheral (mg)
TEZG  : tezacaftor gut (mg)
TEZC  : tezacaftor central (mg)
ELXG  : elexacaftor gut (mg)
ELXC  : elexacaftor central (mg)
LUMG  : lumacaftor gut (mg)
LUMC  : lumacaftor central (mg)
TOBS  : tobramycin sputum (mg)
CFB   : CFTR band B, immature (arb)
CFC   : CFTR band C at apical membrane (arb)
ASL   : airway surface liquid height (um)
MUC   : airway mucus load (arb)
PAP   : planktonic P. aeruginosa (1e8 CFU/mL)
PAB   : biofilm P. aeruginosa (1e8 CFU/mL)
IL8   : airway IL-8 (pg/mL)
NEU   : airway neutrophils (arb, 1 = 1e6/mL)
NE    : free neutrophil elastase (arb)
DAM   : cumulative structural damage (arb)
FEV1  : ppFEV1 (% predicted)
EXAC  : cumulative pulmonary exacerbations
BMIC  : body mass index (kg/m2)
CFQR  : CFQ-R respiratory domain score
PATOT : cumulative Pa exposure (AUC of log10 density, bookkeeping)

$GLOBAL
#define EMAXF(E,C,K) ((C) > 0 ? (E)*(C)/((K)+(C)) : 0.0)

// Values set once per individual in $MAIN and read by $ODE and $TABLE.
// mrgsolve gives every block its own scope, so anything shared has to live
// here; v1 tried to read $MAIN/$ODE locals from $TABLE and would not compile.
namespace {
  double g_syn;      // relative CFTR synthesis for this mutation class
  double g_kerad;    // ERAD rate for this mutation class (1/h)
  double g_kint;     // apical internalisation rate for this class (1/h)
  double g_pomut;    // open probability without potentiator
  double g_potmax;   // reachable fraction of PO_WT with full potentiation
  double g_cfcwt;    // wild-type apical CFTR, the normalising denominator
}

$MAIN
// ---------------------------------------------------------------- mutation
// Processing and gating defects are set per mutation class.  Class III/IV
// channels process normally and fail at the gate; class II (F508del) is
// degraded by ERAD and ALSO gates poorly and turns over faster at the
// membrane.  Class I makes no protein at all.
if (MUT < 0.5) {               // wild type reference
  g_syn = 1.0; g_kerad = KERAD_WT; g_kint = KINT;    g_pomut = PO_WT;   g_potmax = 1.0;
} else if (MUT < 1.5) {        // class I - no protein
  g_syn = 0.0; g_kerad = KERAD_WT; g_kint = KINT;    g_pomut = 0.0;     g_potmax = 0.0;
} else if (MUT < 2.5) {        // class II - F508del
  g_syn = 1.0; g_kerad = KERAD_MT; g_kint = KINT_MT; g_pomut = PO_F508; g_potmax = POTMX_F5;
} else if (MUT < 3.5) {        // class III - G551D gating
  g_syn = 1.0; g_kerad = KERAD_WT; g_kint = KINT;    g_pomut = PO_G551; g_potmax = POTMX_G5;
} else {                       // class IV - residual conductance
  g_syn = 1.0; g_kerad = KERAD_WT; g_kint = KINT;    g_pomut = PO_CL4;  g_potmax = POTMX_C4;
}

g_cfcwt = KTRAF*(KSYN/(KTRAF + KERAD_WT))/KINT;

// ---------------------------------------------- drug-free initial condition
// The untreated patient must START at steady state, otherwise every scenario
// mixes the treatment effect with an equilibration transient.
double cfb0 = KSYN*g_syn/(KTRAF + g_kerad);
double cfc0 = KTRAF*cfb0/g_kint;
double fcf0 = (g_cfcwt > 0) ? 100.0*(cfc0/g_cfcwt)*(g_pomut/PO_WT) : 0.0;
if (fcf0 > 100.0) fcf0 = 100.0;
double act0 = fcf0/100.0;

double asl0 = ASL_KSEC*(act0 + ASL_BAS)
              / (ASL_KABS*(1.0 + ASL_ENAC*(1.0 - act0)));
double mcc0 = MCC_MAX*pow(asl0, MCC_HILL)
              /(pow(MCC_ASL50, MCC_HILL) + pow(asl0, MCC_HILL));

CFB_0 = cfb0;
CFC_0 = cfc0;
ASL_0 = asl0;

// Pa, IL-8, neutrophils, elastase and mucus are solved jointly by a damped
// fixed-point sweep over the same algebraic steady state the ODEs encode.
// The residual is checked in section A of cf_validation_check.R.
double s_pap = 1.0;
double s_pab = 1.0;
double s_il8 = 500.0;
double s_neu = 2.0;
double s_ne  = 1.0;
double s_muc = 10.0;
double s_bfr = PA_KATT/(PA_KDET + mcc0*PA_BMCC);
int    s_i   = 0;
for (s_i = 0; s_i < 4000; ++s_i) {
  double q_grow = PA_MU*(1.0 - (s_pap + s_pab)/PA_KMAX);
  double q_clr  = mcc0 + PA_KIMM*s_neu;
  double q_pap  = s_pap + 0.05*(s_pap*(q_grow - q_clr - PA_KATT)
                                + PA_KDET*s_pab + PA_SEED);
  if (q_pap < 0.0) q_pap = 0.0;
  double q_pab  = s_bfr*q_pap;
  double q_lpa  = log10(fmax(q_pap + q_pab, 1e-10)*1e8);
  double q_il8  = (IL8_BAS + IL8_CFTR*(1.0 - act0)
                   + IL8_PA*fmax(0.0, q_lpa - 4.0)) / IL8_KDEG;
  double q_neu  = (NEU_KIN*q_il8/(q_il8 + NEU_IL50))/NEU_KOUT;
  double q_ne   = NE_K*q_neu/NE_KDEG;
  s_pap = q_pap; s_pab = q_pab; s_il8 = q_il8; s_neu = q_neu; s_ne = q_ne;
  s_muc = MUC_KSEC*(1.0 + MUC_KINF*s_ne)/(mcc0 + MUC_COUGH);
}
PAP_0 = s_pap; PAB_0 = s_pab; IL8_0 = s_il8;
NEU_0 = s_neu; NE_0  = s_ne;  MUC_0 = s_muc;

double dam0 = DAM_K*s_ne/DAM_REP;
DAM_0 = dam0;

double fvs0 = FEV1_MAX*(1.0 - dam0/(dam0 + DAM_50));
double obs0 = OBS_MAX*pow(s_muc, OBS_HILL)
              /(pow(OBS_MUC50, OBS_HILL) + pow(s_muc, OBS_HILL));
double fev0 = fvs0 - obs0;
if (fev0 < 15.0) fev0 = 15.0;
FEV1_0 = fev0;

double lpa0 = log10(fmax(s_pap + s_pab, 1e-10)*1e8);
double haz0 = EX_H0*exp(EX_BPA*fmax(0.0, lpa0 - 4.0) + EX_BNE*s_ne
                        + EX_BFEV*fmax(0.0, 70.0 - fev0));
BMIC_0  = BMI_MIN + BMI_PERT*PERT_ON + BMI_CFTR*act0 - BMI_INFL*s_ne;
CFQR_0  = CFQ_BAS - CFQ_BOBS*obs0 - CFQ_BEX*haz0;
EXAC_0  = 0.0;
PATOT_0 = 0.0;

$ODE
// ======================= drug pharmacokinetics ============================
double iva_cl = IVA_CL*(LUM_ON > 0.5 ? IVA_IND : 1.0);
dxdt_IVAG = -IVA_KA*IVAG;
dxdt_IVAC =  IVA_KA*IVAG - (iva_cl/IVA_V1)*IVAC
             - (IVA_Q/IVA_V1)*IVAC + (IVA_Q/IVA_V2)*IVAP;
dxdt_IVAP =  (IVA_Q/IVA_V1)*IVAC - (IVA_Q/IVA_V2)*IVAP;

dxdt_TEZG = -TEZ_KA*TEZG;
dxdt_TEZC =  TEZ_KA*TEZG - (TEZ_CL/TEZ_V)*TEZC;
dxdt_ELXG = -ELX_KA*ELXG;
dxdt_ELXC =  ELX_KA*ELXG - (ELX_CL/ELX_V)*ELXC;
dxdt_LUMG = -LUM_KA*LUMG;
dxdt_LUMC =  LUM_KA*LUMG - (LUM_CL/LUM_V)*LUMC;
dxdt_TOBS = -TOB_KE*TOBS;

double cIVA = IVAC/IVA_V1;
double cTEZ = TEZC/TEZ_V;
double cELX = ELXC/ELX_V;
double cLUM = LUMC/LUM_V;
double cTOB = TOBS/TOB_VS;

// ======================= CFTR trafficking and gating ======================
double eELX = EMAXF(ELX_EMAX, cELX, ELX_EC50);
double eTEZ = EMAXF(TEZ_EMAX, cTEZ, TEZ_EC50);
double eLUM = EMAXF(LUM_EMAX, cLUM, LUM_EC50);
double corr = 1.0 - (1.0 - eELX)*(1.0 - eTEZ)*(1.0 - eLUM);   // Bliss independence
if (corr > 0.999) corr = 0.999;

// correctors only rescue a protein that is being degraded for misfolding
// Correctors rescue a misfolded protein.  Applying their trafficking gain to
// a channel that already folds normally (G551D, class IV, wild type) pushed
// apical CFTR above the wild-type level and gave tezacaftor a spurious +2.7%
// effect on G551D, which traffics normally.  Gate it on class II.
double ktraf_e = (MUT > 1.5 && MUT < 2.5)
                 ? KTRAF*(1.0 + corr*TRAF_GN) : KTRAF;
// Rescue of a misfolded protein shifts a branching ratio by orders of
// magnitude, so the corrector acts on log(rate): a linear block cannot take
// F508del processing from 1% to ~50% of wild type at any effect size <= 1.
double kerad_e = (MUT > 1.5 && MUT < 2.5)
                 ? KERAD_WT + (g_kerad - KERAD_WT)*pow(ERAD_FLD, -corr)
                 : g_kerad;
double kint_e  = (MUT > 1.5 && MUT < 2.5)
                 ? KINT + (g_kint - KINT)*pow(STAB_FLD, -corr)
                 : g_kint;

dxdt_CFB = KSYN*g_syn - ktraf_e*CFB - kerad_e*CFB;
dxdt_CFC = ktraf_e*CFB - kint_e*CFC;

double pot = (cIVA > 0)
   ? IVA_EMAX*pow(cIVA, IVA_HILL)/(pow(IVA_EC50, IVA_HILL) + pow(cIVA, IVA_HILL))
   : 0.0;
double po  = g_pomut + pot*(g_potmax*PO_WT - g_pomut);
if (po < g_pomut) po = g_pomut;

double fcftr = (g_cfcwt > 0) ? 100.0*(CFC/g_cfcwt)*(po/PO_WT) : 0.0;
if (fcftr > 100.0) fcftr = 100.0;
double act = fcftr/100.0;

// ======================= airway surface liquid and mucus ==================
dxdt_ASL = ASL_KSEC*(act + ASL_BAS)
           - ASL_KABS*ASL*(1.0 + ASL_ENAC*(1.0 - act))
           + HTS_ON*HTS_GAIN*ASL_KABS;

double aslp = fmax(ASL, 0.05);
double mcc  = MCC_MAX*pow(aslp, MCC_HILL)/(pow(MCC_ASL50, MCC_HILL) + pow(aslp, MCC_HILL));
double mucclr = mcc*(1.0 + DNASE_ON*DNASE_GN) + MUC_COUGH;

dxdt_MUC = MUC_KSEC*(1.0 + MUC_KINF*NE) - mucclr*MUC;

// ======================= P. aeruginosa ====================================
double patot = fmax(PAP + PAB, 1e-10);
double logpa = log10(patot*1e8);
double tobkill = EMAXF(TOB_EMAX, cTOB, TOB_EC50);
double grow = PA_MU*(1.0 - (PAP + PAB)/PA_KMAX);

dxdt_PAP = PAP*(grow - mcc - PA_KIMM*NEU - tobkill - PA_KATT)
           + PA_KDET*PAB + PA_SEED;
dxdt_PAB = PA_KATT*PAP - PA_KDET*PAB
           - PAB*(mcc*PA_BMCC + tobkill*TOB_BIOF);

// ======================= inflammation =====================================
dxdt_IL8 = IL8_BAS + IL8_CFTR*(1.0 - act) + IL8_PA*fmax(0.0, logpa - 4.0)
           - IL8_KDEG*IL8;
dxdt_NEU = NEU_KIN*IL8/(IL8 + NEU_IL50) - NEU_KOUT*NEU;
dxdt_NE  = NE_K*NEU - NE_KDEG*NE;

// ======================= damage, ppFEV1, endpoints ========================
double haz = EX_H0*exp(EX_BPA*fmax(0.0, logpa - 4.0) + EX_BNE*NE
                       + EX_BFEV*fmax(0.0, 70.0 - FEV1));

dxdt_DAM = DAM_K*NE*(1.0 + DAM_EXAC*haz/EX_H0*1e-4) - DAM_REP*DAM;

double fev1s = FEV1_MAX*(1.0 - DAM/(DAM + DAM_50));
double obs   = OBS_MAX*pow(fmax(MUC, 0.0), OBS_HILL)
               /(pow(OBS_MUC50, OBS_HILL) + pow(fmax(MUC, 0.0), OBS_HILL));
double fev_t = fev1s - obs;
dxdt_FEV1 = FEV1_KEQ*(fev_t - FEV1) - AGE_DECL;

dxdt_EXAC  = haz;
dxdt_PATOT = logpa;

double bmi_t = BMI_MIN + BMI_PERT*PERT_ON + BMI_CFTR*act - BMI_INFL*NE;
dxdt_BMIC = BMI_KEQ*(bmi_t - BMIC);

double cfq_t = CFQ_BAS - CFQ_BOBS*obs - CFQ_BEX*haz;
dxdt_CFQR = CFQ_KEQ*(cfq_t - CFQR);

$TABLE
// Everything reported is recomputed here from compartments and parameters
// only; v1 tried to read $ODE locals from $TABLE and would not compile.
double c_IVA = IVAC/IVA_V1;
double c_TEZ = TEZC/TEZ_V;
double c_ELX = ELXC/ELX_V;
double c_LUM = LUMC/LUM_V;
double c_TOB = TOBS/TOB_VS;

double e_ELX = EMAXF(ELX_EMAX, c_ELX, ELX_EC50);
double e_TEZ = EMAXF(TEZ_EMAX, c_TEZ, TEZ_EC50);
double e_LUM = EMAXF(LUM_EMAX, c_LUM, LUM_EC50);
double corr_t = 1.0 - (1.0 - e_ELX)*(1.0 - e_TEZ)*(1.0 - e_LUM);
if (corr_t > 0.999) corr_t = 0.999;

double pot_t = (c_IVA > 0)
   ? IVA_EMAX*pow(c_IVA, IVA_HILL)/(pow(IVA_EC50, IVA_HILL) + pow(c_IVA, IVA_HILL))
   : 0.0;
double po_t  = g_pomut + pot_t*(g_potmax*PO_WT - g_pomut);
if (po_t < g_pomut) po_t = g_pomut;

double CFTRFN = (g_cfcwt > 0) ? 100.0*(CFC/g_cfcwt)*(po_t/PO_WT) : 0.0;
if (CFTRFN > 100.0) CFTRFN = 100.0;

double SWCL = SW_MAX - SW_SPAN*pow(CFTRFN, SW_HILL)
              /(pow(SW_F50, SW_HILL) + pow(CFTRFN, SW_HILL));

double aslt   = fmax(ASL, 0.05);
double MCCR   = MCC_MAX*pow(aslt, MCC_HILL)/(pow(MCC_ASL50, MCC_HILL) + pow(aslt, MCC_HILL));
double LOGPA  = log10(fmax(PAP + PAB, 1e-10)*1e8);
double LOGPAP = log10(fmax(PAP, 1e-10)*1e8);
double LOGPAB = log10(fmax(PAB, 1e-10)*1e8);
double OBSTR  = OBS_MAX*pow(fmax(MUC, 0.0), OBS_HILL)
                /(pow(OBS_MUC50, OBS_HILL) + pow(fmax(MUC, 0.0), OBS_HILL));
double FEV1S  = FEV1_MAX*(1.0 - DAM/(DAM + DAM_50));
double HAZ    = EX_H0*exp(EX_BPA*fmax(0.0, LOGPA - 4.0) + EX_BNE*NE
                          + EX_BFEV*fmax(0.0, 70.0 - FEV1));
double EXYR   = HAZ*8760.0;

$CAPTURE @annotated
c_IVA : ivacaftor plasma concentration (ug/mL)
c_TEZ : tezacaftor plasma concentration (ug/mL)
c_ELX : elexacaftor plasma concentration (ug/mL)
c_LUM : lumacaftor plasma concentration (ug/mL)
c_TOB : tobramycin sputum concentration (ug/mL)
CFTRFN : CFTR function (% of wild type)
corr_t : corrector effect (fraction)
pot_t  : potentiator effect (fraction)
SWCL   : sweat chloride (mmol/L)
MCCR   : mucociliary clearance rate (1/h)
LOGPA  : log10 total sputum Pa (CFU/mL)
LOGPAP : log10 planktonic Pa (CFU/mL)
LOGPAB : log10 biofilm Pa (CFU/mL)
OBSTR  : reversible ppFEV1 loss from mucus obstruction (pp)
FEV1S  : structural ppFEV1 ceiling (%)
HAZ    : instantaneous exacerbation hazard (1/h)
EXYR   : annualised exacerbation rate (events/yr)
'

cf_mod <- mrgsolve::mcode_cache("CF_QSP_v2", cf_code)

## ============================================================================
## Dosing
## ============================================================================
## Doses are given as the labelled amount; bioavailability is folded into the
## apparent clearance and volume (CL/F, V/F), which is what the labels report.
## v1 multiplied the dose by F *and* used CL/F, double-counting absorption.
## ============================================================================

cf_events <- function(regimen, days = 365, start = 0) {
  n12 <- days * 2L
  n24 <- days
  e <- NULL
  add <- function(x) if (is.null(e)) x else c(e, x)

  if (regimen %in% c("IVA", "ETI", "TEZ_IVA", "ETI_TOB", "ETI_EARLY", "ETI_ADJ")) {
    e <- add(ev(amt = 150, cmt = "IVAG", time = start, ii = 12, addl = n12 - 1L))
  }
  if (regimen == "LUM_IVA") {
    e <- add(ev(amt = 250, cmt = "IVAG", time = start, ii = 12, addl = n12 - 1L))
    e <- add(ev(amt = 400, cmt = "LUMG", time = start, ii = 12, addl = n12 - 1L))
  }
  if (regimen %in% c("TEZ_IVA", "ETI", "ETI_TOB", "ETI_EARLY", "ETI_ADJ")) {
    e <- add(ev(amt = 100, cmt = "TEZG", time = start, ii = 24, addl = n24 - 1L))
  }
  if (regimen %in% c("ETI", "ETI_TOB", "ETI_EARLY", "ETI_ADJ")) {
    e <- add(ev(amt = 200, cmt = "ELXG", time = start, ii = 24, addl = n24 - 1L))
  }
  if (regimen %in% c("TOB", "ETI_TOB")) {
    # TOBI 300 mg bid, 28 days on / 28 days off
    cyc <- seq(0, days - 1, by = 56)
    for (d0 in cyc) {
      nd <- min(28L, as.integer(days - d0))
      if (nd <= 0) next
      e <- add(ev(amt = 300, cmt = "TOBS", time = start + d0 * 24,
                  ii = 12, addl = nd * 2L - 1L))
    }
  }
  e
}

## regimen -> parameter overrides that are not dosing events
cf_params <- function(regimen, mut = 2) {
  p <- list(MUT = mut, LUM_ON = 0, TOB_ON = 0,
            PERT_ON = 1, DNASE_ON = 0, HTS_ON = 0)
  if (regimen == "LUM_IVA") p$LUM_ON <- 1
  if (regimen %in% c("TOB", "ETI_TOB")) p$TOB_ON <- 1
  if (regimen == "ETI_ADJ") { p$DNASE_ON <- 1; p$HTS_ON <- 1 }
  p
}

cf_simulate <- function(regimen, mut = 2, days = 365, delta = 24, extra = list()) {
  p <- modifyList(cf_params(regimen, mut), extra)
  m <- mrgsolve::param(cf_mod, p)
  ev <- cf_events(regimen, days = days)
  end <- days * 24
  out <- if (is.null(ev)) mrgsolve::mrgsim(m, end = end, delta = delta, hmax = 1)
         else mrgsolve::mrgsim(m, events = ev, end = end, delta = delta, hmax = 1)
  d <- as.data.frame(out)
  d$regimen <- regimen
  d$day <- d$time / 24
  d
}

CF_SCENARIOS <- list(
  list(id = "NONE",      mut = 2, label = "Untreated (F508del/F508del)",       colour = "#B00020"),
  list(id = "IVA",       mut = 3, label = "Ivacaftor (G551D)",                 colour = "#0B6FC2"),
  list(id = "LUM_IVA",   mut = 2, label = "Lumacaftor/ivacaftor (Orkambi)",    colour = "#E8700A"),
  list(id = "TEZ_IVA",   mut = 2, label = "Tezacaftor/ivacaftor (Symdeko)",    colour = "#7B3FA0"),
  list(id = "ETI",       mut = 2, label = "ELX/TEZ/IVA (Trikafta)",            colour = "#00913F"),
  list(id = "TOB",       mut = 2, label = "Inhaled tobramycin alone",          colour = "#8C6D3F"),
  list(id = "ETI_TOB",   mut = 2, label = "ETI + inhaled tobramycin",          colour = "#00A6D6"),
  list(id = "ETI_ADJ",   mut = 2, label = "ETI + dornase alfa + 7% saline",    colour = "#15998A")
)

cf_run_all <- function(days = 365, delta = 24) {
  do.call(rbind, lapply(CF_SCENARIOS, function(s) {
    d <- cf_simulate(s$id, mut = s$mut, days = days, delta = delta)
    d$label <- s$label
    d
  }))
}

## ============================================================================
## Demonstration run
## ============================================================================
if (nzchar(Sys.getenv("CF_RUN"))) {

  cat("\nCystic Fibrosis QSP model v2 - running", length(CF_SCENARIOS),
      "scenarios over 52 weeks\n\n")

  res <- cf_run_all(days = 365, delta = 24)

  wk0  <- subset(res, day == 0)
  wk24 <- subset(res, day >= 167 & day <= 169)
  wk52 <- subset(res, day >= 363)

  tab <- do.call(rbind, lapply(CF_SCENARIOS, function(s) {
    b <- subset(wk0,  regimen == s$id)
    m <- subset(wk24, regimen == s$id)
    e <- subset(wk52, regimen == s$id)
    data.frame(
      Scenario      = s$label,
      CFTR_pct      = round(mean(e$CFTRFN), 1),
      SweatCl       = round(mean(e$SWCL), 1),
      d_SweatCl_24w = round(mean(m$SWCL) - b$SWCL[1], 1),
      ppFEV1_0      = round(b$FEV1[1], 1),
      d_ppFEV1_24w  = round(mean(m$FEV1) - b$FEV1[1], 1),
      d_ppFEV1_52w  = round(mean(e$FEV1) - b$FEV1[1], 1),
      ExacRate_yr   = round(mean(e$EXYR), 2),
      logPa         = round(mean(e$LOGPA), 2),
      ASL_um        = round(mean(e$ASL), 2),
      d_BMI_24w     = round(mean(m$BMIC) - b$BMIC[1], 2),
      d_CFQR_24w    = round(mean(m$CFQR) - b$CFQR[1], 1),
      stringsAsFactors = FALSE
    )
  }))
  rownames(tab) <- NULL
  cat("=== 24- and 52-week endpoints ===\n")
  print(tab, row.names = FALSE)

  cat("\n=== steady-state PK against the FDA labels ===\n")
  pk <- cf_simulate("ETI", mut = 2, days = 28, delta = 0.25)
  pk <- subset(pk, day >= 20 & day <= 21)
  cat(sprintf("  ELX  Cmax %.2f (label 9.2)   AUC0-24 %.1f (label 162)\n",
              max(pk$c_ELX), sum(pk$c_ELX[-1]) * 0.25))
  cat(sprintf("  TEZ  Cmax %.2f (label 7.7)   AUC0-24 %.1f (label 89.3)\n",
              max(pk$c_TEZ), sum(pk$c_TEZ[-1]) * 0.25))
  pk12 <- subset(pk, day >= 20 & day <= 20.5)
  cat(sprintf("  IVA  Cmax %.2f (label 1.2)   AUC0-12 %.1f (label 11.7)\n",
              max(pk$c_IVA), sum(pk12$c_IVA[-1]) * 0.25))

  cat("\nFull validation: Rscript cf_validation_check.R\n")
  cat("Recalibration:   Rscript cf_calibration.R\n\n")
}
