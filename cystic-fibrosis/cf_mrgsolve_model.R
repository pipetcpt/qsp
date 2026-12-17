## ============================================================
## Cystic Fibrosis (CF) QSP Model — mrgsolve implementation
## ============================================================
## Version : v2 (2026-12-17 validation rebuild)
## Disease : Cystic fibrosis (CFTR-related multisystem disease)
## Time unit: DAYS throughout (PK rate constants are 1/day)
##
## Why v2 ----------------------------------------------------
## v1 (2026-07) never compiled: a $PARAM named FEV1_0 collided
## with the FEV1 compartment's initial-condition alias, $MAIN
## declared fold_eff / gating_eff as block-local doubles that
## $ODE and $TABLE then referenced, $TABLE both `capture`d and
## $CAPTURE-listed the same four names, and the surviving
## initialisation line was the self-assignment
## `FEV1_0 = FEV1_0;`.  Patched past those four defects it
## lost 50 ppFEV1 per year untreated (real: 1-2), counted 24
## exacerbations per year (real: ~1), and put ETI 54.6 ppFEV1
## above placebo (trial: +14.3).  See cf_validation_report.md.
##
## Structure (26 ODE states) ---------------------------------
##   PK (11)      IVA gut/central/peripheral, ELX gut/central,
##                TEZ gut/central, LUM gut/central, CYP3A4
##                induction state, inhaled-tobramycin airway
##   CFTR (2)     immature (band B) and mature (band C) pools
##   Airway (2)   airway surface liquid height, mucus % solids
##   Infection(2) planktonic and biofilm P. aeruginosa
##   Inflam. (3)  IL-8, airway neutrophils, free elastase
##   Damage  (1)  structural / bronchiectatic damage
##   Lung    (3)  structural ppFEV1 loss, ppFEV1, cumulative
##                exacerbations
##   Systemic(2)  BMI, CFQ-R respiratory domain
##
## Calibration anchors (see cf_references.md §10) ------------
##   Middleton 2019 NEJM  (VX-445-102, ETI, F/MF, 24 wk)
##   Heijerman 2019 Lancet(VX-445-103, ETI vs TEZ/IVA, F/F)
##   Ramsey 2011 NEJM     (STRIVE, ivacaftor, G551D, 48 wk)
##   Taylor-Cousar 2017   (EVOLVE, TEZ/IVA, F/F, 24 wk)
##   Wainwright 2015 NEJM (TRAFFIC/TRANSPORT, LUM/IVA, F/F)
##   Flume 2012 Chest     (ivacaftor monotherapy in F/F: null)
##   Ramsey 1999 NEJM     (inhaled tobramycin)
##   Fuchs 1994 NEJM      (dornase alfa)
##   Elkins 2006 NEJM     (hypertonic saline)
##   Konstan 2012 J Pediatr (ppFEV1 natural-history decline)
##
## Running this file prints the calibration table and the
## scenario summary; it writes nothing unless OUTDIR is set.
## ============================================================

suppressPackageStartupMessages(library(mrgsolve))

cf_code <- '
$PROB
Cystic Fibrosis QSP model v2 - CFTR modulator PK/PD, airway
surface liquid, mucus, infection, inflammation, ppFEV1.
Time unit: days.

$PARAM @annotated
// ---- mutation genotype ------------------------------------
geno      : 2    : 1=class I (no protein), 2=F508del/F508del, 3=F508del/MF, 4=G551D/F508del, 5=residual function
// ---- dosing switches (events carry the actual doses) ------
TOBRA_on  : 0    : inhaled tobramycin cycle on (0/1)
DORN_on   : 0    : dornase alfa daily (0/1)
HTS_on    : 0    : 7% hypertonic saline twice daily (0/1)

// ---- ivacaftor PK (apparent, oral, fed) -------------------
IVA_KA    : 12.0 : ivacaftor absorption rate (1/day)
IVA_VC    : 97.1 : ivacaftor apparent central volume (L)
IVA_VP    : 255.9: ivacaftor apparent peripheral volume (L)
IVA_CL    : 340.0: ivacaftor apparent clearance (L/day)
IVA_Q     : 124.8: ivacaftor intercompartmental clearance (L/day)
// ---- elexacaftor PK ---------------------------------------
ELX_KA    : 4.5  : elexacaftor absorption rate (1/day)
ELX_VC    : 45.0 : elexacaftor apparent volume (L)
ELX_CL    : 30.0 : elexacaftor apparent clearance (L/day)
// ---- tezacaftor PK ----------------------------------------
TEZ_KA    : 5.5  : tezacaftor absorption rate (1/day)
TEZ_VC    : 22.8 : tezacaftor apparent volume (L)
TEZ_CL    : 26.9 : tezacaftor apparent clearance (L/day)
// ---- lumacaftor PK ----------------------------------------
LUM_KA    : 6.0  : lumacaftor absorption rate (1/day)
LUM_VC    : 55.0 : lumacaftor apparent volume (L)
LUM_CL    : 48.5 : lumacaftor apparent clearance (L/day)
// ---- CYP3A4 induction by lumacaftor -----------------------
IND_KOUT  : 0.23 : CYP3A4 induction turnover (1/day, t1/2 3 d)
IND_EMAX  : 4.2  : maximal fold increase in ivacaftor CL
IND_EC50  : 8.0  : lumacaftor concentration for half induction (ug/mL)
// ---- inhaled tobramycin airway kinetics -------------------
TOB_KE    : 6.9  : tobramycin airway elimination (1/day, t1/2 2.4 h)
TOB_VLUNG : 0.30 : effective airway lining volume (L)
TOB_FDEP  : 0.11 : fraction of nebulised dose deposited in airway

// ---- CFTR protein turnover --------------------------------
CFTR_KSYN : 100.0: band-B synthesis rate (arbitrary units/day)
CFTR_KEXIT: 2.0  : band-B exit rate from the ER (1/day)
CFTR_KEND : 0.7  : band-C membrane turnover (1/day, t1/2 24 h)
// ---- processing efficiency (fraction of WT) ---------------
PHI_WT    : 1.00 : wild-type processing efficiency
PHI_F508  : 0.031: F508del/F508del baseline processing (calibrated)
PHI_G551  : 0.50 : G551D/F508del processing (one normally processed allele)
PHI_RF    : 0.22 : residual-function genotype processing
DPHI_TEZ  : 0.0223: tezacaftor increment in processing
DPHI_LUM  : 0.0209: lumacaftor increment in processing
DPHI_ELX  : 0.251 : elexacaftor increment, requires tezacaftor (synergy)
// ---- channel gating (open probability, fraction of WT) ----
PO_WT     : 1.00 : wild-type relative open probability
PO_F508   : 0.25 : F508del relative open probability at the membrane
PO_G551   : 0.0198: G551D relative open probability
PO_RF     : 0.55 : residual-function relative open probability
POT_F508  : 0.40 : maximal fold potentiation of F508del by ivacaftor
POT_G551  : 10.56: maximal fold potentiation of G551D by ivacaftor
// ---- modulator potency ------------------------------------
IVA_EC50  : 0.25 : ivacaftor EC50 for potentiation (ug/mL)
IVA_HILL  : 1.4  : ivacaftor Hill coefficient
ELX_EC50  : 2.00 : elexacaftor EC50 for correction (ug/mL)
TEZ_EC50  : 1.10 : tezacaftor EC50 for correction (ug/mL)
LUM_EC50  : 5.00 : lumacaftor EC50 for correction (ug/mL)

// ---- organ-level CFTR response ----------------------------
KM_SWEAT  : 5.60 : CFTR activity giving half-maximal sweat Cl fall (% of WT)
CL_HI     : 115.0: sweat chloride with no CFTR activity (mmol/L)
CL_LO     : 15.0 : sweat chloride at full CFTR activity (mmol/L)
KM_LUNG   : 3.60 : CFTR activity giving half-maximal airway response (% of WT)

// ---- airway surface liquid --------------------------------
ASL_JC0   : 4.63 : CFTR-independent ASL secretion (um/day)
ASL_JCMAX : 2.71 : CFTR-dependent ASL secretion (um/day)
ASL_KABS  : 1.00 : ENaC-mediated absorption rate (1/day)
ASL_ENAC  : 1.00 : extra ENaC activity when CFTR is absent (fold)
HTS_JSEC  : 0.85 : osmotic ASL gain from hypertonic saline (um/day)
// ---- mucus concentration ----------------------------------
MUC_WT    : 2.0  : wild-type mucus solids (%)
MUC_MAX   : 9.0  : maximal mucus solids (%)
MUC_K     : 0.50 : mucus concentration turnover (1/day)
MUC_HREF  : 7.0  : reference ASL height (um)
MUC_N     : 1.30 : steepness of mucus concentration vs ASL
DORN_FRAC : 0.14 : fractional fall in effective mucus solids on dornase alfa
// ---- mucociliary clearance --------------------------------
MCC_MAX   : 4.00 : maximal mucociliary clearance of bacteria (1/day)
MCC_H50   : 3.20 : ASL height for half-maximal clearance (um)
MCC_HILL  : 3.0  : ASL Hill coefficient for clearance
MCC_M50   : 5.20 : mucus solids for half-maximal clearance loss (%)
MCC_MHILL : 4.0  : mucus Hill coefficient

// ---- P. aeruginosa ----------------------------------------
PA_MU     : 1.60 : planktonic growth rate (1/day)
PA_KCAP   : 1000.0: carrying capacity (units of 1e6 CFU/mL)
PA_KON    : 0.55 : planktonic to biofilm transfer (1/day)
PA_KOFF   : 0.22 : biofilm dispersal (1/day)
PA_KNEU   : 0.045: neutrophil-dependent killing (1/day per unit NE)
PA_SEED   : 0.02 : environmental seeding (1e6 CFU/mL/day)
TOB_EMAX  : 2.00 : maximal tobramycin killing rate (1/day)
TOB_EC50  : 12.0 : tobramycin airway EC50 (ug/mL)
TOB_BIOF  : 0.115: fraction of tobramycin effect reaching biofilm
PA_KCAP_B : 300.0: biofilm carrying capacity (units of 1e6 CFU/mL)
PA_MUB    : 0.35 : biofilm self-renewal rate (1/day)

// ---- inflammation -----------------------------------------
IL8_K0    : 150.0: CFTR-independent IL-8 production (pg/mL/day)
IL8_KCFTR : 5200.0: CFTR-dependent IL-8 production (pg/mL/day)
IL8_KPA   : 180.0: bacteria-driven IL-8 production (pg/mL/day per log10)
IL8_KDEG  : 1.40 : IL-8 elimination (1/day)
NEU_KIN   : 15.0 : neutrophil recruitment (1e6 cells/mL/day)
NEU_IL850 : 4000.0: IL-8 for half-maximal recruitment (pg/mL)
NEU_KOUT  : 1.20 : neutrophil clearance (1/day)
NE_KIN    : 0.85 : elastase release per neutrophil (ug/mL/day per 1e6/mL)
NE_KA1AT  : 2.10 : alpha-1-antitrypsin inactivation of elastase (1/day)

// ---- structural damage and lung function ------------------
DAM_K     : 0.001688: damage accrual coefficient (1/day)
DAM_NEH   : 3.0  : power of elastase in damage accrual
DAM_REP   : 0.0022: damage repair (1/day)
FEV1_CEIL : 100.0: attainable ppFEV1 with no CF lung disease
LSTR_K    : 0.145: structural ppFEV1 loss per unit damage per day
LREV_MAX  : 46.0 : maximal reversible ppFEV1 loss (percentage points)
LREV_WM   : 0.45 : weight of mucus obstruction in reversible loss
LREV_WI   : 0.55 : weight of inflammation in reversible loss
LREV_NE50 : 2.50 : elastase giving half-maximal inflammatory loss (ug/mL)
LREV_NEH  : 2.0  : Hill coefficient of the elastase-driven loss
FEV1_KEQ  : 0.085: rate at which ppFEV1 approaches its target (1/day)
// ---- exacerbations ----------------------------------------
EXA_H0    : 0.0000317: baseline exacerbation hazard (1/day)
EXA_BUR   : 2.70 : hazard sensitivity to reversible-burden index
EXA_PA    : 0.33 : hazard sensitivity to log10 bacterial burden
// ---- systemic ---------------------------------------------
BMI_BASE  : 21.5 : BMI with no CF nutritional penalty (kg/m2)
BMI_PEN   : 3.73 : BMI penalty at full disease burden (kg/m2)
BMI_KEQ   : 0.013: BMI equilibration rate (1/day)
CFQ_CEIL  : 92.0 : CFQ-R respiratory score with no symptoms
CFQ_PEN   : 64.5 : CFQ-R penalty at full disease burden (points)
CFQ_KEQ   : 0.10 : CFQ-R equilibration rate (1/day)

$CMT @annotated
IVA_G  : ivacaftor gut (mg)
IVA_C  : ivacaftor central (mg)
IVA_P  : ivacaftor peripheral (mg)
ELX_G  : elexacaftor gut (mg)
ELX_C  : elexacaftor central (mg)
TEZ_G  : tezacaftor gut (mg)
TEZ_C  : tezacaftor central (mg)
LUM_G  : lumacaftor gut (mg)
LUM_C  : lumacaftor central (mg)
IND    : CYP3A4 induction state (fraction of maximum)
TOB_L  : tobramycin in airway lining fluid (mg)
CFTRB  : immature band-B CFTR (arbitrary units)
CFTRC  : mature band-C CFTR at the apical membrane (arbitrary units)
ASL    : airway surface liquid height (um)
MUC    : mucus solids (%)
PA     : planktonic P. aeruginosa (1e6 CFU/mL)
PAB    : biofilm P. aeruginosa (1e6 CFU/mL)
IL8    : airway IL-8 (pg/mL)
NEU    : airway neutrophils (1e6 cells/mL)
NE     : free neutrophil elastase (ug/mL)
DAM    : structural damage index (0-10)
LSTR   : structural ppFEV1 loss (percentage points)
FEV1   : ppFEV1 (% predicted)
EXAC   : cumulative pulmonary exacerbations
BMI    : body mass index (kg/m2)
CFQR   : CFQ-R respiratory domain score (0-100)

$GLOBAL
// Emax / Hill helper used identically by $ODE and $TABLE.
double hill_e(double C, double EC50, double h) {
  if (C <= 0.0) return 0.0;
  double cn = pow(C, h), en = pow(EC50, h);
  return cn / (en + cn);
}

// Genotype-specific baseline processing efficiency.
double phi_base(double geno, double pF, double pG, double pR) {
  if (geno < 1.5) return 0.0;           // class I: no protein
  if (geno < 3.5) return pF;            // F508del/F508del and F508del/MF
  if (geno < 4.5) return pG;            // G551D/F508del
  return pR;                            // residual function
}

// Genotype-specific relative open probability.
double po_base(double geno, double oF, double oG, double oR) {
  if (geno < 1.5) return 0.0;
  if (geno < 3.5) return oF;
  if (geno < 4.5) return oG;
  return oR;
}

// Genotype-specific maximal fold potentiation by ivacaftor.
double pot_max(double geno, double tF, double tG) {
  if (geno < 1.5) return 0.0;
  if (geno < 3.5) return tF;
  if (geno < 4.5) return tG;
  return tG * 0.25;                     // residual function: intermediate
}

// In-vivo CFTR activity as a percentage of wild type, given the
// mature-CFTR pool, its wild-type value and relative gating.
double cftr_pct(double CFTRC, double CFTRC_WT, double po_rel) {
  if (CFTRC_WT <= 0.0) return 0.0;
  double f = 100.0 * (CFTRC / CFTRC_WT) * po_rel;
  return (f < 0.0) ? 0.0 : f;
}

$MAIN
// ---- wild-type reference pools (steady state) -------------
double CFTRB_WT = CFTR_KSYN / CFTR_KEXIT;
double CFTRC_WT = PHI_WT * CFTR_KEXIT * CFTRB_WT / CFTR_KEND;

// ---- untreated genotype constants -------------------------
double phi0 = phi_base(geno, PHI_F508, PHI_G551, PHI_RF);
double po0  = po_base(geno, PO_F508, PO_G551, PO_RF);

// ---- initial conditions -----------------------------------
// The airway/inflammation block is initialised at the untreated
// steady state computed in cf_steady_state() (see below); mrgsolve
// receives those values through the init list, so $MAIN only sets
// the drug and CFTR compartments, which are genotype-driven.
IVA_G_0 = 0; IVA_C_0 = 0; IVA_P_0 = 0;
ELX_G_0 = 0; ELX_C_0 = 0;
TEZ_G_0 = 0; TEZ_C_0 = 0;
LUM_G_0 = 0; LUM_C_0 = 0;
IND_0   = 0; TOB_L_0 = 0;
CFTRB_0 = CFTRB_WT;
CFTRC_0 = phi0 * CFTR_KEXIT * CFTRB_WT / CFTR_KEND;

$ODE
// ===========================================================
// 1. DRUG PHARMACOKINETICS  (amounts in mg, time in days)
// ===========================================================
double LUM_Cp = LUM_C / LUM_VC;
double ind_drive = IND_EC50 > 0 ? LUM_Cp / (IND_EC50 + LUM_Cp) : 0.0;
dxdt_IND = IND_KOUT * (ind_drive - IND);

double IVA_CL_eff = IVA_CL * (1.0 + IND_EMAX * IND);

dxdt_IVA_G = -IVA_KA * IVA_G;
dxdt_IVA_C =  IVA_KA * IVA_G
            - (IVA_CL_eff / IVA_VC) * IVA_C
            - (IVA_Q / IVA_VC) * IVA_C
            + (IVA_Q / IVA_VP) * IVA_P;
dxdt_IVA_P =  (IVA_Q / IVA_VC) * IVA_C - (IVA_Q / IVA_VP) * IVA_P;

dxdt_ELX_G = -ELX_KA * ELX_G;
dxdt_ELX_C =  ELX_KA * ELX_G - (ELX_CL / ELX_VC) * ELX_C;

dxdt_TEZ_G = -TEZ_KA * TEZ_G;
dxdt_TEZ_C =  TEZ_KA * TEZ_G - (TEZ_CL / TEZ_VC) * TEZ_C;

dxdt_LUM_G = -LUM_KA * LUM_G;
dxdt_LUM_C =  LUM_KA * LUM_G - (LUM_CL / LUM_VC) * LUM_C;

dxdt_TOB_L = -TOB_KE * TOB_L;

double IVA_Cp = IVA_C / IVA_VC;
double ELX_Cp = ELX_C / ELX_VC;
double TEZ_Cp = TEZ_C / TEZ_VC;
double TOB_Cp = TOB_L / TOB_VLUNG;

// ===========================================================
// 2. CFTR PROCESSING AND GATING
// ===========================================================
double e_tez = hill_e(TEZ_Cp, TEZ_EC50, 1.0);
double e_lum = hill_e(LUM_Cp, LUM_EC50, 1.0);
double e_elx = hill_e(ELX_Cp, ELX_EC50, 1.0);
double e_iva = hill_e(IVA_Cp, IVA_EC50, IVA_HILL);

// Correctors act only on misprocessed (class II) alleles; the
// elexacaftor increment requires tezacaftor to be present.
double corr_ok = (geno > 1.5 && geno < 4.5) ? 1.0 : 0.0;
double phi = phi0 + corr_ok * (DPHI_TEZ * e_tez + DPHI_LUM * e_lum
                               + DPHI_ELX * e_elx * e_tez);
if (phi > PHI_WT) phi = PHI_WT;

double po_rel = po0 * (1.0 + pot_max(geno, POT_F508, POT_G551) * e_iva);
if (po_rel > 1.0) po_rel = 1.0;

dxdt_CFTRB = CFTR_KSYN - CFTR_KEXIT * CFTRB;
dxdt_CFTRC = phi * CFTR_KEXIT * CFTRB - CFTR_KEND * CFTRC;

double f_cftr = cftr_pct(CFTRC, CFTRC_WT, po_rel);
double A_lung = f_cftr / (f_cftr + KM_LUNG);

// ===========================================================
// 3. AIRWAY SURFACE LIQUID AND MUCUS
// ===========================================================
double J_sec = ASL_JC0 + ASL_JCMAX * A_lung + HTS_on * HTS_JSEC;
double J_abs = ASL_KABS * (1.0 + ASL_ENAC * (1.0 - A_lung)) * ASL;
dxdt_ASL = J_sec - J_abs;

double muc_target = MUC_WT * pow(MUC_HREF / (ASL > 0.2 ? ASL : 0.2), MUC_N);
if (muc_target > MUC_MAX) muc_target = MUC_MAX;
dxdt_MUC = MUC_K * (muc_target - MUC);

double MUC_eff = MUC * (1.0 - DORN_FRAC * DORN_on);

// Mucociliary clearance: needs a hydrated periciliary layer and a
// transportable (dilute) mucus gel.
double mcc = MCC_MAX
             * hill_e(ASL, MCC_H50, MCC_HILL)
             * (1.0 - hill_e(MUC_eff, MCC_M50, MCC_MHILL));

// ===========================================================
// 4. P. AERUGINOSA (planktonic + biofilm)
// ===========================================================
double tob_kill = TOB_EMAX * hill_e(TOB_Cp, TOB_EC50, 1.0);
double host_kill = PA_KNEU * NE;

dxdt_PA  = PA_SEED
         + PA_MU * PA * (1.0 - (PA + PAB) / PA_KCAP)
         - mcc * PA
         - host_kill * PA
         - tob_kill * PA
         - PA_KON * PA
         + PA_KOFF * PAB;

// Established biofilm microcolonies are adherent: mucociliary
// clearance does not remove them and they renew themselves, which
// is why chronic infection persists through modulator therapy.
dxdt_PAB = PA_KON * PA * (1.0 - PAB / PA_KCAP_B)
         + PA_MUB * PAB * (1.0 - PAB / PA_KCAP_B)
         - PA_KOFF * PAB
         - TOB_BIOF * tob_kill * PAB;

double pa_tot = PA + PAB;
double pa_log = log10(1.0 + pa_tot * 1.0e6);   // log10 CFU/mL

// ===========================================================
// 5. NEUTROPHILIC INFLAMMATION
// ===========================================================
dxdt_IL8 = IL8_K0 + IL8_KCFTR * (1.0 - A_lung) + IL8_KPA * pa_log
           - IL8_KDEG * IL8;
dxdt_NEU = NEU_KIN * hill_e(IL8, NEU_IL850, 1.0) - NEU_KOUT * NEU;
dxdt_NE  = NE_KIN * NEU - NE_KA1AT * NE;

// ===========================================================
// 6. STRUCTURAL DAMAGE AND LUNG FUNCTION
// ===========================================================
// Airway wall destruction is strongly supra-linear in free
// elastase: below the alpha-1-antitrypsin inhibitory capacity
// almost nothing is destroyed, above it destruction accelerates.
// This is what makes modulator therapy slow the decline far more
// than it lowers elastase.
double dam_in = DAM_K * pow(NE, DAM_NEH);
dxdt_DAM  = dam_in - DAM_REP * DAM;
dxdt_LSTR = LSTR_K * dam_in;         // damage accrual is irreversible

// Reversible obstruction: mucus plugging plus active inflammation.
double muc_idx = (MUC_eff - MUC_WT) / (MUC_MAX - MUC_WT);
if (muc_idx < 0.0) muc_idx = 0.0;
if (muc_idx > 1.0) muc_idx = 1.0;
double inf_idx = hill_e(NE, LREV_NE50, LREV_NEH);
double burden  = LREV_WM * muc_idx + LREV_WI * inf_idx;

double L_rev = LREV_MAX * burden;
double fev1_target = FEV1_CEIL - LSTR - L_rev;
if (fev1_target < 15.0) fev1_target = 15.0;
dxdt_FEV1 = FEV1_KEQ * (fev1_target - FEV1);

dxdt_EXAC = EXA_H0 * exp(EXA_BUR * burden + EXA_PA * pa_log);

// ===========================================================
// 7. SYSTEMIC
// ===========================================================
dxdt_BMI  = BMI_KEQ * ((BMI_BASE - BMI_PEN * burden) - BMI);
dxdt_CFQR = CFQ_KEQ * ((CFQ_CEIL - CFQ_PEN * burden) - CFQR);

$TABLE
// Everything here is recomputed from states and parameters so
// that reported values never depend on the solver step that
// happened to run last (a defect found in earlier models).
double CFTRB_WTt = CFTR_KSYN / CFTR_KEXIT;
double CFTRC_WTt = PHI_WT * CFTR_KEXIT * CFTRB_WTt / CFTR_KEND;
double phi0t = phi_base(geno, PHI_F508, PHI_G551, PHI_RF);
double po0t  = po_base(geno, PO_F508, PO_G551, PO_RF);

double iva_cp = IVA_C / IVA_VC;
double elx_cp = ELX_C / ELX_VC;
double tez_cp = TEZ_C / TEZ_VC;
double lum_cp = LUM_C / LUM_VC;
double tob_cp = TOB_L / TOB_VLUNG;

double et = hill_e(tez_cp, TEZ_EC50, 1.0);
double el = hill_e(lum_cp, LUM_EC50, 1.0);
double ee = hill_e(elx_cp, ELX_EC50, 1.0);
double ei = hill_e(iva_cp, IVA_EC50, IVA_HILL);
double corr_okt = (geno > 1.5 && geno < 4.5) ? 1.0 : 0.0;
double phit = phi0t + corr_okt * (DPHI_TEZ * et + DPHI_LUM * el
                                  + DPHI_ELX * ee * et);
if (phit > PHI_WT) phit = PHI_WT;
double po_relt = po0t * (1.0 + pot_max(geno, POT_F508, POT_G551) * ei);
if (po_relt > 1.0) po_relt = 1.0;

double f_pct = cftr_pct(CFTRC, CFTRC_WTt, po_relt);
double a_lung = f_pct / (f_pct + KM_LUNG);
double muc_e = MUC * (1.0 - DORN_FRAC * DORN_on);
double mcc_t = MCC_MAX * hill_e(ASL, MCC_H50, MCC_HILL)
               * (1.0 - hill_e(muc_e, MCC_M50, MCC_MHILL));
double mi = (muc_e - MUC_WT) / (MUC_MAX - MUC_WT);
if (mi < 0.0) mi = 0.0;
if (mi > 1.0) mi = 1.0;
double ii = hill_e(NE, LREV_NE50, LREV_NEH);
double bur = LREV_WM * mi + LREV_WI * ii;

capture IVA_conc  = iva_cp;                       // ug/mL
capture ELX_conc  = elx_cp;
capture TEZ_conc  = tez_cp;
capture LUM_conc  = lum_cp;
capture TOB_conc  = tob_cp;
capture CFTR_pct  = f_pct;                        // % of wild type
capture phi_proc  = phit * 100.0;                 // % processing
capture Po_rel    = po_relt;
capture sweat_Cl  = CL_HI - (CL_HI - CL_LO) * f_pct / (f_pct + KM_SWEAT);
capture ASL_um    = ASL;
capture mucus_pct = muc_e;
capture MCC_rate  = mcc_t;
capture logPa     = log10(1.0 + (PA + PAB) * 1.0e6);
capture IL8_pg    = IL8;
capture NE_ug     = NE;
capture ppFEV1    = FEV1;
capture exac_n    = EXAC;
capture BMI_val   = BMI;
capture CFQR_val  = CFQR;
capture burden_ix = bur;
capture damage_ix = DAM;
'

cf_mod <- mrgsolve::mcode_cache("cf_qsp_v2", cf_code)

## ============================================================
## Untreated steady state
## ============================================================
## The airway/inflammation/lung block has a genuine fixed point for
## every genotype: ASL, mucus, bacteria, IL-8, neutrophils and
## elastase all settle, and ppFEV1 then sits at its target.  The
## only state that keeps moving is LSTR (structural loss), which is
## by construction irreversible - that is what makes ppFEV1 decline
## at 1-2 points per year.  cf_steady_state() finds the fixed point
## by simulating a drug-free patient to 30 years with LSTR frozen,
## then returns the state vector used as the initial condition.
## ============================================================
cf_steady_state <- function(mod = cf_mod, geno = 2, lstr = 0) {
  m <- mrgsolve::param(mod, geno = geno, LSTR_K = 0)
  m <- mrgsolve::init(m, ASL = 3, MUC = 6, PA = 1, PAB = 1, IL8 = 1500,
                      NEU = 5, NE = 2, DAM = 1, LSTR = 0, FEV1 = 70,
                      EXAC = 0, BMI = 20, CFQR = 60)
  out <- as.data.frame(mrgsolve::mrgsim(m, end = 30 * 365, delta = 365,
                                        hmax = 1))
  s <- out[nrow(out), ]
  list(ASL = s$ASL, MUC = s$MUC, PA = s$PA, PAB = s$PAB, IL8 = s$IL8,
       NEU = s$NEU, NE = s$NE, DAM = s$DAM, LSTR = lstr,
       FEV1 = s$FEV1 - lstr, EXAC = 0, BMI = s$BMI, CFQR = s$CFQR)
}

## ============================================================
## Dosing regimens
## ============================================================
## Doses are the labelled oral doses; the PK parameters above are
## apparent (CL/F, V/F), so no bioavailability factor is applied.
## ============================================================
cf_events <- function(regimen, days) {
  n12 <- max(0, days * 2 - 1)
  n24 <- max(0, days - 1)
  e <- NULL
  add <- function(e, x) if (is.null(e)) x else c(e, x)
  if (regimen %in% c("IVA", "LUMIVA", "TEZIVA", "ETI")) {
    amt <- if (regimen == "LUMIVA") 250 else 150      # Orkambi uses 250 mg
    e <- add(e, ev(amt = amt, cmt = "IVA_G", time = 0, ii = 0.5, addl = n12))
  }
  if (regimen %in% c("TEZIVA", "ETI")) {
    e <- add(e, ev(amt = 100, cmt = "TEZ_G", time = 0, ii = 1, addl = n24))
  }
  if (regimen == "ETI") {
    e <- add(e, ev(amt = 200, cmt = "ELX_G", time = 0, ii = 1, addl = n24))
  }
  if (regimen == "LUMIVA") {
    e <- add(e, ev(amt = 400, cmt = "LUM_G", time = 0, ii = 0.5, addl = n12))
  }
  e
}

## Inhaled tobramycin, 300 mg twice daily, 28 days on / 28 days off.
cf_tobra_events <- function(days) {
  e <- NULL
  cycle <- 0
  while (cycle * 56 < days) {
    start <- cycle * 56
    n <- min(28, ceiling((days - start))) * 2 - 1
    if (n < 0) break
    x <- ev(amt = 300 * 0.11, cmt = "TOB_L", time = start,
            ii = 0.5, addl = n)
    e <- if (is.null(e)) x else c(e, x)
    cycle <- cycle + 1
  }
  e
}

## ============================================================
## Scenario runner
## ============================================================
cf_simulate <- function(regimen = "none", geno = 2, days = 365,
                        lstr = NULL, tobra = FALSE, dornase = FALSE,
                        hts = FALSE, delta = 1, mod = cf_mod,
                        ss = NULL) {
  if (is.null(ss)) ss <- cf_steady_state(mod, geno = geno, lstr = 0)
  if (is.null(lstr)) lstr <- ss$LSTR
  init_list <- ss
  init_list$LSTR <- lstr
  init_list$FEV1 <- ss$FEV1 - (lstr - ss$LSTR)

  m <- mrgsolve::param(mod, geno = geno,
                       TOBRA_on = as.numeric(tobra),
                       DORN_on = as.numeric(dornase),
                       HTS_on = as.numeric(hts))
  m <- do.call(mrgsolve::init, c(list(m), init_list))

  e <- cf_events(regimen, days)
  if (tobra) {
    te <- cf_tobra_events(days)
    e <- if (is.null(e)) te else c(e, te)
  }
  out <- if (is.null(e)) {
    mrgsolve::mrgsim(m, end = days, delta = delta, hmax = 0.25)
  } else {
    mrgsolve::mrgsim(m, events = e, end = days, delta = delta, hmax = 0.25)
  }
  d <- as.data.frame(out)
  d$regimen <- regimen
  d$geno <- geno
  d
}

## Daily-average concentrations are what the PD layer responds to;
## for reporting PK we also want peak and trough.
cf_pk_summary <- function(d, from = NULL) {
  if (is.null(from)) from <- max(d$time) - 1
  w <- d[d$time >= from, ]
  if (nrow(w) < 20)
    warning("cf_pk_summary: fewer than 20 samples in the window; ",
            "re-run the simulation with a small delta before reading Cmax")
  data.frame(
    drug = c("ivacaftor", "elexacaftor", "tezacaftor", "lumacaftor"),
    Cmax = c(max(w$IVA_conc), max(w$ELX_conc), max(w$TEZ_conc), max(w$LUM_conc)),
    Cmin = c(min(w$IVA_conc), min(w$ELX_conc), min(w$TEZ_conc), min(w$LUM_conc)),
    Cavg = c(mean(w$IVA_conc), mean(w$ELX_conc), mean(w$TEZ_conc), mean(w$LUM_conc))
  )
}

## ============================================================
## Scenario definitions
## ============================================================
cf_scenarios <- list(
  list(id = 1, name = "Untreated F508del/F508del",
       regimen = "none", geno = 2, lstr = 18, days = 365,
       colour = "#B22222"),
  list(id = 2, name = "Ivacaftor monotherapy, F508del/F508del",
       regimen = "IVA", geno = 2, lstr = 18, days = 365,
       colour = "#8B6914"),
  list(id = 3, name = "Ivacaftor, G551D/F508del (STRIVE)",
       regimen = "IVA", geno = 4, lstr = 17, days = 365,
       colour = "#1F78B4"),
  list(id = 4, name = "Lumacaftor/ivacaftor, F508del/F508del (TRAFFIC/TRANSPORT)",
       regimen = "LUMIVA", geno = 2, lstr = 18, days = 365,
       colour = "#FF7F00"),
  list(id = 5, name = "Tezacaftor/ivacaftor, F508del/F508del (EVOLVE)",
       regimen = "TEZIVA", geno = 2, lstr = 18, days = 365,
       colour = "#6A3D9A"),
  list(id = 6, name = "Elexacaftor/tezacaftor/ivacaftor (Middleton 2019)",
       regimen = "ETI", geno = 3, lstr = 18, days = 365,
       colour = "#2E8B57"),
  list(id = 7, name = "ETI plus cycled inhaled tobramycin",
       regimen = "ETI", geno = 3, lstr = 18, days = 365, tobra = TRUE,
       colour = "#00B0F0"),
  list(id = 8, name = "Airway clearance only (dornase alfa + hypertonic saline)",
       regimen = "none", geno = 2, lstr = 18, days = 365,
       dornase = TRUE, hts = TRUE, colour = "#777777"),
  list(id = 9, name = "Early ETI, minimal structural damage (10 years)",
       regimen = "ETI", geno = 3, lstr = 2, days = 3650,
       colour = "#33CC99"),
  list(id = 10, name = "Untreated, minimal structural damage (10 years)",
       regimen = "none", geno = 2, lstr = 2, days = 3650,
       colour = "#CC6677")
)

cf_run_all <- function(scenarios = cf_scenarios, mod = cf_mod) {
  ss_cache <- list()
  out <- lapply(scenarios, function(s) {
    key <- as.character(s$geno)
    if (is.null(ss_cache[[key]])) {
      ss_cache[[key]] <<- cf_steady_state(mod, geno = s$geno)
    }
    d <- cf_simulate(regimen = s$regimen, geno = s$geno, days = s$days,
                     lstr = s$lstr,
                     tobra = isTRUE(s$tobra), dornase = isTRUE(s$dornase),
                     hts = isTRUE(s$hts),
                     delta = if (s$days > 1000) 7 else 1,
                     mod = mod, ss = ss_cache[[key]])
    d$scenario <- s$name
    d$sc_id <- s$id
    d$colour <- s$colour
    d
  })
  do.call(rbind, out)
}

## ============================================================
## Calibration
## ============================================================
## Each target is a published trial or natural-history result.
## Treatment effects are read as the change from the arm's own
## baseline minus the change in the matched untreated arm, which
## is how the placebo-controlled trials report them.
## ============================================================
cf_calibration <- function(mod = cf_mod, verbose = TRUE) {
  ss2 <- cf_steady_state(mod, geno = 2)
  ss3 <- cf_steady_state(mod, geno = 3)
  ss4 <- cf_steady_state(mod, geno = 4)

  wk  <- function(d, w) d[which.min(abs(d$time - w * 7)), ]
  sim <- function(reg, geno, ss, lstr, days = 365, ...) {
    cf_simulate(regimen = reg, geno = geno, days = days, lstr = lstr,
                mod = mod, ss = ss, ...)
  }

  pbo2 <- sim("none",   2, ss2, 18)
  pbo3 <- sim("none",   3, ss3, 18)
  pbo4 <- sim("none",   4, ss4, 17)
  iva2 <- sim("IVA",    2, ss2, 18)
  iva4 <- sim("IVA",    4, ss4, 17)
  lum2 <- sim("LUMIVA", 2, ss2, 18)
  tez2 <- sim("TEZIVA", 2, ss2, 18)
  eti3 <- sim("ETI",    3, ss3, 18)
  tob2 <- sim("none",   2, ss2, 18, tobra = TRUE)
  dor2 <- sim("none",   2, ss2, 18, dornase = TRUE)
  hts2 <- sim("none",   2, ss2, 18, hts = TRUE)

  d_eff <- function(act, pbo, col, w) {
    (wk(act, w)[[col]] - act[[col]][1]) - (wk(pbo, w)[[col]] - pbo[[col]][1])
  }

  tg <- function(label, model, target, lo, hi, source) {
    data.frame(target = label, model = round(model, 2), published = target,
               lo = lo, hi = hi,
               pass = (model >= lo && model <= hi),
               source = source, stringsAsFactors = FALSE)
  }

  ## Steady-state PK needs dense sampling: a one-sample-per-day run
  ## reports the trough as Cmax.  These three runs are short and fine.
  pk_run <- function(reg, geno, ss, lstr)
    cf_simulate(regimen = reg, geno = geno, days = 28, lstr = lstr,
                mod = mod, ss = ss, delta = 0.01)
  pk_eti <- cf_pk_summary(pk_run("ETI", 3, ss3, 18))
  pk_iva <- cf_pk_summary(pk_run("IVA", 4, ss4, 17))
  pk_lum <- cf_pk_summary(pk_run("LUMIVA", 2, ss2, 18))

  r <- rbind(
    ## ---- pharmacokinetics -----------------------------------
    tg("Ivacaftor Cmax, 150 mg q12h steady state (ug/mL)",
       pk_iva$Cmax[1], "0.77-1.3", 0.6, 1.5, "FDA label NDA 203188"),
    tg("Ivacaftor Cavg, 150 mg q12h steady state (ug/mL)",
       pk_iva$Cavg[1], "~0.72", 0.55, 0.95, "FDA label NDA 203188"),
    tg("Elexacaftor Cmax, 200 mg qd steady state (ug/mL)",
       pk_eti$Cmax[2], "~9.2", 6.5, 12.0, "FDA label NDA 212273"),
    tg("Elexacaftor Cavg, 200 mg qd steady state (ug/mL)",
       pk_eti$Cavg[2], "~6.8", 5.0, 8.5, "FDA label NDA 212273"),
    tg("Tezacaftor Cmax, 100 mg qd steady state (ug/mL)",
       pk_eti$Cmax[3], "~6.2", 4.0, 8.0, "FDA label NDA 210491"),
    tg("Tezacaftor Cavg, 100 mg qd steady state (ug/mL)",
       pk_eti$Cavg[3], "~3.7", 2.8, 5.0, "FDA label NDA 210491"),
    tg("Lumacaftor Cmax, 400 mg q12h steady state (ug/mL)",
       pk_lum$Cmax[4], "~25", 16.0, 33.0, "FDA label NDA 206038"),
    tg("Ivacaftor exposure on lumacaftor vs alone (ratio)",
       pk_lum$Cavg[1] / (pk_iva$Cavg[1] * 250 / 150),
       "~0.2 (CYP3A induction)", 0.12, 0.33, "Wainwright 2015; FDA label"),

    ## ---- sweat chloride -------------------------------------
    tg("Baseline sweat chloride, F508del/F508del (mmol/L)",
       pbo2$sweat_Cl[1], "~102", 95, 110, "Middleton 2019; Accurso 2010"),
    tg("Sweat chloride change, ETI vs placebo at 24 wk (mmol/L)",
       d_eff(eti3, pbo3, "sweat_Cl", 24), "-41.8", -48, -36,
       "Middleton 2019 NEJM"),
    tg("Sweat chloride change, ivacaftor G551D at 24 wk (mmol/L)",
       d_eff(iva4, pbo4, "sweat_Cl", 24), "-48.1", -55, -41,
       "Ramsey 2011 NEJM (STRIVE)"),
    tg("Sweat chloride change, TEZ/IVA at 24 wk (mmol/L)",
       d_eff(tez2, pbo2, "sweat_Cl", 24), "-10.1", -14, -6.5,
       "Taylor-Cousar 2017 NEJM (EVOLVE)"),
    tg("Sweat chloride change, LUM/IVA at 24 wk (mmol/L)",
       d_eff(lum2, pbo2, "sweat_Cl", 24), "-8.6", -13, -4.5,
       "Wainwright 2015 NEJM"),
    tg("Sweat chloride change, ivacaftor in F508del/F508del (mmol/L)",
       d_eff(iva2, pbo2, "sweat_Cl", 16), "-2.9", -8, 0,
       "Flume 2012 Chest"),

    ## ---- lung function --------------------------------------
    tg("ppFEV1 change, ETI vs placebo at 24 wk (points)",
       d_eff(eti3, pbo3, "ppFEV1", 24), "+14.3", 12.0, 16.5,
       "Middleton 2019 NEJM"),
    tg("ppFEV1 change, ETI vs placebo at 4 wk (points)",
       d_eff(eti3, pbo3, "ppFEV1", 4), "+13.8", 10.5, 16.5,
       "Middleton 2019 NEJM"),
    tg("ppFEV1 change, ivacaftor G551D at 24 wk (points)",
       d_eff(iva4, pbo4, "ppFEV1", 24), "+10.6", 8.0, 13.5,
       "Ramsey 2011 NEJM (STRIVE)"),
    tg("ppFEV1 change, TEZ/IVA at 24 wk (points)",
       d_eff(tez2, pbo2, "ppFEV1", 24), "+4.0", 2.5, 5.5,
       "Taylor-Cousar 2017 NEJM (EVOLVE)"),
    tg("ppFEV1 change, LUM/IVA at 24 wk (points)",
       d_eff(lum2, pbo2, "ppFEV1", 24), "+2.6 to +4.0", 1.5, 4.5,
       "Wainwright 2015 NEJM"),
    tg("ppFEV1 change, ivacaftor in F508del/F508del (points)",
       d_eff(iva2, pbo2, "ppFEV1", 16), "-0.3 (no effect)", -2.0, 2.0,
       "Flume 2012 Chest"),
    tg("ppFEV1 change, dornase alfa at 24 wk (points)",
       d_eff(dor2, pbo2, "ppFEV1", 24), "+5.8% relative (~3.3 points)",
       1.5, 5.5, "Fuchs 1994 NEJM"),
    tg("ppFEV1 change, hypertonic saline at 24 wk (points)",
       d_eff(hts2, pbo2, "ppFEV1", 24), "+3.2% relative (~1.8 points)",
       0.5, 4.0, "Elkins 2006 NEJM"),
    tg("ppFEV1 decline on ETI (points per year)",
       (sim("ETI", 3, ss3, 18, days = 3 * 365)$ppFEV1[1096] -
        sim("ETI", 3, ss3, 18, days = 3 * 365)$ppFEV1[366]) / 2,
       "-0.3 to -0.8 (real world)", -1.0, -0.1,
       "Bacalhau 2023; Lee 2023 real-world ETI cohorts"),
    tg("Untreated ppFEV1 decline (points per year)",
       (wk(pbo2, 52)$ppFEV1 - pbo2$ppFEV1[1]), "-1.5 to -2.0", -2.6, -1.1,
       "Konstan 2012 J Pediatr"),

    ## ---- airway biology -------------------------------------
    tg("Untreated ASL height, F508del/F508del (um)",
       pbo2$ASL_um[1], "2-4 (normal 7)", 1.8, 4.2,
       "Matsui 1998 Cell; Tarran 2001"),
    tg("Untreated mucus solids, F508del/F508del (%)",
       pbo2$mucus_pct[1], "5-8 (normal ~2)", 4.5, 8.5,
       "Henderson 2014 JCI; Hill 2014 PLoS One"),
    tg("Untreated sputum P. aeruginosa (log10 CFU/mL)",
       pbo2$logPa[1], "7-9", 6.8, 9.0,
       "Stressmann 2011; Bjarnsholt 2009 APMIS"),
    tg("Sputum P. aeruginosa fall on inhaled tobramycin (log10)",
       wk(tob2, 4)$logPa - tob2$logPa[1], "-0.8", -1.6, -0.4,
       "Ramsey 1999 NEJM"),
    tg("Untreated sputum IL-8 (ng/mL)",
       pbo2$IL8_pg[1] / 1000, "2-20", 1.5, 25.0,
       "Bonfield 1995 AJRCCM; Sagel 2012"),
    tg("Untreated free sputum elastase (ug/mL)",
       pbo2$NE_ug[1], "1-10", 0.8, 10.0,
       "Sly 2013 NEJM; Sagel 2012"),
    tg("ASL height on ETI at 24 wk (um)",
       wk(eti3, 24)$ASL_um, "partial restoration, 4-7", 4.0, 7.2,
       "Birket 2020; mechanistic expectation"),

    ## ---- exacerbations, nutrition, quality of life ----------
    tg("Untreated exacerbation rate (per year)",
       wk(pbo3, 52)$exac_n, "~1.0", 0.6, 1.6,
       "Middleton 2019 placebo arm"),
    tg("Exacerbation rate ratio, ETI vs placebo",
       (wk(eti3, 48)$exac_n - wk(eti3, 0)$exac_n) /
       (wk(pbo3, 48)$exac_n - wk(pbo3, 0)$exac_n), "0.37", 0.25, 0.50,
       "Middleton 2019 NEJM"),
    tg("Exacerbation rate ratio, ivacaftor G551D vs placebo",
       (wk(iva4, 48)$exac_n - wk(iva4, 0)$exac_n) /
       (wk(pbo4, 48)$exac_n - wk(pbo4, 0)$exac_n), "0.45", 0.30, 0.62,
       "Ramsey 2011 NEJM"),
    tg("Exacerbation rate ratio, LUM/IVA vs placebo",
       (wk(lum2, 24)$exac_n - wk(lum2, 0)$exac_n) /
       (wk(pbo2, 24)$exac_n - wk(pbo2, 0)$exac_n), "0.61-0.70", 0.50, 0.85,
       "Wainwright 2015 NEJM"),
    tg("Exacerbation rate ratio, hypertonic saline vs control",
       (wk(hts2, 48)$exac_n - wk(hts2, 0)$exac_n) /
       (wk(pbo2, 48)$exac_n - wk(pbo2, 0)$exac_n), "0.44", 0.35, 0.90,
       "Elkins 2006 NEJM"),
    tg("BMI change, ETI vs placebo at 24 wk (kg/m2)",
       d_eff(eti3, pbo3, "BMI_val", 24), "+1.04", 0.6, 1.5,
       "Middleton 2019 NEJM"),
    tg("BMI change, ivacaftor G551D at 48 wk (kg/m2)",
       d_eff(iva4, pbo4, "BMI_val", 48), "~+0.9 (2.7 kg)", 0.5, 1.4,
       "Ramsey 2011 NEJM"),
    tg("CFQ-R respiratory change, ETI vs placebo at 24 wk (points)",
       d_eff(eti3, pbo3, "CFQR_val", 24), "+20.2", 15.0, 25.0,
       "Middleton 2019 NEJM"),
    tg("CFQ-R respiratory change, ivacaftor G551D at 24 wk (points)",
       d_eff(iva4, pbo4, "CFQR_val", 24), "+8.6", 5.0, 14.0,
       "Ramsey 2011 NEJM"),
    tg("CFQ-R respiratory change, TEZ/IVA at 24 wk (points)",
       d_eff(tez2, pbo2, "CFQR_val", 24), "+5.1", 2.0, 9.0,
       "Taylor-Cousar 2017 NEJM")
  )
  if (verbose) {
    cat("\n=== CF QSP v2 calibration ===\n")
    print(r[, c("target", "model", "published", "pass")], row.names = FALSE)
    cat(sprintf("\n%d/%d targets within range\n", sum(r$pass), nrow(r)))
  }
  invisible(r)
}

## ============================================================
## Steady-state and mass-balance checks
## ============================================================
cf_check_steady_state <- function(mod = cf_mod, geno = 2, tol = 1e-3) {
  ss <- cf_steady_state(mod, geno = geno)
  d  <- cf_simulate("none", geno = geno, days = 365, lstr = 18,
                    mod = mod, ss = ss)
  drift <- c(
    ASL   = diff(range(d$ASL_um)),
    mucus = diff(range(d$mucus_pct)),
    logPa = diff(range(d$logPa)),
    IL8   = diff(range(d$IL8_pg)) / mean(d$IL8_pg),
    NE    = diff(range(d$NE_ug)) / mean(d$NE_ug)
  )
  list(drift = drift, ok = all(drift < c(0.05, 0.05, 0.02, 0.02, 0.02)))
}

## ============================================================
## Main
## ============================================================
if (sys.nframe() == 0L) {
  cat("Cystic fibrosis QSP model v2 - running scenarios\n")
  res <- cf_run_all()

  wk52 <- do.call(rbind, lapply(split(res, res$sc_id), function(d) {
    last <- d[which.min(abs(d$time - min(365, max(d$time)))), ]
    data.frame(scenario = last$scenario,
               ppFEV1 = round(last$ppFEV1, 1),
               d_ppFEV1 = round(last$ppFEV1 - d$ppFEV1[1], 1),
               sweat_Cl = round(last$sweat_Cl, 1),
               CFTR_pct = round(last$CFTR_pct, 2),
               ASL_um = round(last$ASL_um, 2),
               mucus = round(last$mucus_pct, 2),
               logPa = round(last$logPa, 2),
               NE = round(last$NE_ug, 2),
               exac_yr = round(last$exac_n, 2),
               BMI = round(last$BMI_val, 1),
               CFQR = round(last$CFQR_val, 1))
  }))
  cat("\n=== 52-week scenario summary ===\n")
  print(wk52, row.names = FALSE)

  cat("\n=== Steady-state check (untreated F508del/F508del) ===\n")
  print(cf_check_steady_state())

  cal <- cf_calibration()

  outdir <- Sys.getenv("CF_OUTDIR", "")
  if (nzchar(outdir)) {
    dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
    write.csv(cal, file.path(outdir, "cf_calibration.csv"), row.names = FALSE)
    write.csv(wk52, file.path(outdir, "cf_scenarios.csv"), row.names = FALSE)
    cat("\nWrote calibration and scenario tables to ", outdir, "\n", sep = "")
  }
}
