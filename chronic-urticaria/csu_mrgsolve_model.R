## ============================================================
## Chronic Spontaneous Urticaria (CSU) — mrgsolve QSP Model
## IgE / FcεRI arming · mast-cell activation · type-2 network
## UAS7 (ISS7 + HSS7) clinical endpoint
##
## Version 2.0 (2026-12-15) — full rebuild during routine validation.
##   v1 (2026-06-24) never compiled (`capture a b c` is not valid
##   mrgsolve syntax) and, once patched, was mechanistically wrong:
##   free IgE was initialised 1000x above its own steady state and
##   collapsed on its own, baseline UAS7 was 15 instead of the stated
##   30, omalizumab changed UAS7 by 0.01 points, dupilumab was not
##   wired to anything, and the IgE-binding term subtracted nM/h from
##   a mg compartment.  See ../validation.md record #99.
##
## 30 ODE compartments · 8 treatment scenarios
##
## Calibration targets (all UAS7, 0-42, higher = worse).  Every PMID
## below was verified against PubMed on 2026-12-15:
##   ASTERIA II  (Maurer 2013 NEJM, PMID 23432142)  baseline 31, wk12
##                 omalizumab 300 mg q4w  -21.7 ; 150 mg  -14.6 ;
##                 placebo (background antihistamine) -8.0
##   ASTERIA I   (Saini 2015 J Invest Dermatol, PMID 25046337)
##                 wk12 300 mg -19.0 ; wk24 sustained
##   GLACIAL     (Kaplan 2013 JACI, PMID 23810097)  wk12 300 mg -19.0
##   CUPID A/B   (Maurer 2024 JACI, PMID 38431226)  wk24 dupilumab
##                 300 mg q2w -20.5 vs placebo -12.0
##   REMIX-1/2   (Metz 2025 NEJM, PMID 40043237)    wk12 remibrutinib
##                 25 mg bid -20.0 vs placebo -13.8
##   Ciclosporin (Kulthanan 2018 JACI Pract, PMID 28916431)
##   Omalizumab PK/PD — Lowe 2009 Br J Clin Pharmacol (PMID 19660004)
##                 and Hayashi 2007 (PMID 17096680): CL 0.18 L/day,
##                 t1/2 ~25 d, free-IgE suppression > 90%, total IgE 3-5x
##   H1-antihistamine PK/PD — Simons 2008 WAO J (PMID 23282578);
##                 updosing meta-analysis (PMID 27237730)
## ============================================================

library(mrgsolve)
library(dplyr)
library(tidyr)
library(purrr)

## ----------------------------------------------------------
## 1. Model code
## ----------------------------------------------------------

csu_code <- '
$PROB
  Chronic Spontaneous Urticaria (CSU) QSP model, v2.0
  IgE / FcepsilonRI arming -> mast-cell activation -> histamine +
  type-2 cytokines -> wheal (ISS) and itch (HSS) -> UAS7.
  30 ODE compartments, 5 drug classes.

$PARAM @annotated
  // ================= H1-antihistamine PK (cetirizine) =================
  ka_AH    : 1.50    : 1/h   Absorption rate constant
  CL_AH    : 2.40    : L/h   Clearance
  V_AH     : 22.0    : L     Volume of distribution
  F_AH     : 0.70    : -     Oral bioavailability

  // ================= Omalizumab PK (2-cpt SC) =========================
  ka_OMA   : 0.0110  : 1/h   SC absorption rate constant (tmax ~7 d)
  CL_OMA   : 0.0075  : L/h   Clearance (0.18 L/day, Lowe 2009)
  V1_OMA   : 3.50    : L     Central volume
  V2_OMA   : 3.10    : L     Peripheral volume
  Q_OMA    : 0.0120  : L/h   Inter-compartmental clearance
  F_OMA    : 0.62    : -     SC bioavailability
  MW_OMA   : 149000  : g/mol Molecular weight (IgG1 kappa)

  // ================= Dupilumab PK (2-cpt SC) ==========================
  ka_DUP   : 0.0087  : 1/h   SC absorption rate constant
  CL_DUP   : 0.0098  : L/h   Linear clearance
  V1_DUP   : 3.00    : L     Central volume
  V2_DUP   : 1.80    : L     Peripheral volume
  Q_DUP    : 0.0090  : L/h   Inter-compartmental clearance
  F_DUP    : 0.64    : -     SC bioavailability

  // ================= BTK inhibitor PK (remibrutinib) ==================
  ka_BTK   : 2.00    : 1/h   Absorption rate constant
  CL_BTK   : 150.0   : L/h   Apparent clearance (high first pass)
  V_BTK    : 300.0   : L     Apparent volume of distribution
  F_BTK    : 0.40    : -     Oral bioavailability
  kinact_B : 1.80    : 1/h   Maximum rate of covalent BTK inactivation
  KI_BTK   : 0.0150  : mg/L  Concentration for half-maximal inactivation
  kres_BTK : 0.0289  : 1/h   BTK protein resynthesis (t1/2 24 h)

  // ================= Ciclosporin PK ===================================
  ka_CSA   : 1.20    : 1/h   Absorption rate constant
  CL_CSA   : 25.0    : L/h   Apparent clearance
  V_CSA    : 250.0   : L     Apparent volume of distribution
  F_CSA    : 0.30    : -     Oral bioavailability

  // ================= IgE biology ======================================
  IgE0     : 1.30    : nM    Baseline free IgE (= 103 IU/mL, 1 IU/mL = 0.0126 nM)
  kdeg_IgE : 0.0116  : 1/h   Free IgE elimination (serum t1/2 2.5 d)
  kon_OMA  : 0.50    : 1/(nM*h) Omalizumab-IgE association rate
  KD_OMA   : 3.00    : nM    Omalizumab-IgE dissociation constant
  kdeg_CPX : 0.00289 : 1/h   IgE:omalizumab complex clearance (t1/2 10 d)
  fT2_IgE  : 0.45    : -     Fraction of IgE synthesis that is IL-4/IL-13 driven

  // ================= FcepsilonRI receptor turnover ====================
  karm     : 0.0500  : 1/(nM*h) IgE binding to free FcepsilonRI
  kdearm   : 0.00300 : 1/h   IgE dissociation from FcepsilonRI
  kdeg_R   : 0.100   : 1/h   Unoccupied FcepsilonRI internalisation (t1/2 7 h)
  kdeg_RA  : 0.00150 : 1/h   Armed FcepsilonRI turnover (IgE-stabilised, t1/2 19 d)

  // ================= Mast cell activation =============================
  kact_MC  : 0.300   : 1/h   Mast-cell activation rate
  kdeact_MC: 0.300   : 1/h   Mast-cell deactivation rate
  f_ind    : 0.300   : -     IgE-independent share of MC activation via MRGPRX2 and type IIb autoantibody
  w_prime  : 0.800   : -     Weight of type-2 priming on the IgE-dependent arm

  // ================= Histamine ========================================
  krel_H   : 5.00    : nM/h  Histamine release per unit MC activation
  kdeg_Hs  : 0.800   : 1/h   Skin histamine degradation (DAO/HNMT)
  ktr_H    : 0.200   : 1/h   Skin-to-plasma transfer
  fv_H     : 0.150   : -     Skin-to-plasma distribution factor
  kdeg_Hp  : 1.500   : 1/h   Plasma histamine degradation

  // ================= Type-2 cytokines (relative units, baseline 1) ====
  k_IL4    : 0.100   : 1/h   IL-4 turnover rate
  k_IL13   : 0.080   : 1/h   IL-13 turnover rate
  k_IL31   : 0.150   : 1/h   IL-31 turnover rate
  k_IL33   : 0.050   : 1/h   IL-33 turnover rate
  a_MC_IL4 : 0.500   : -     MC-derived share of IL-4/IL-13 production
  a_T2_IL31: 0.500   : -     Type-2-signalling share of IL-31 production

  // ================= Cellular biomarkers ==============================
  ksyn_B   : 0.0300  : 1/h   Basophil release from marrow
  kout_B   : 0.0100  : 1/h   Basophil basal turnover
  krec_B   : 0.0200  : 1/h   Basophil recruitment to lesional skin
  krec_E   : 0.0200  : 1/h   Eosinophil recruitment to skin
  kout_E   : 0.0200  : 1/h   Eosinophil clearance from skin
  kprod_D  : 0.0870  : 1/h   D-dimer generation (MC-driven coagulation)
  kel_D    : 0.0870  : 1/h   D-dimer elimination (t1/2 8 h)
  f_D_base : 0.300   : -     MC-independent share of D-dimer generation

  // ================= Disease drive / spontaneous remission ============
  kremit   : 0.00016 : 1/h   Decay of autoreactive disease drive
  Drive_inf: 0.450   : -     Asymptotic drive (chronic plateau)
  t_rand   : 672     : h     Randomisation time (end of antihistamine lead-in)

  // ================= Symptom scores ===================================
  k_score  : 2.700   : -     Untreated daily score per unit signal
  kt_score : 0.0200  : 1/h   Score equilibration rate (t1/2 35 h)
  wH_HSS   : 0.550   : -     Histamine/H1 weight on hives (HSS)
  wO_HSS   : 0.450   : -     H1-independent MC mediator weight on hives (PGD2, LTC4, PAF)
  iH_ISS   : 0.450   : -     Histamine/H1 weight on itch (ISS)
  iO_ISS   : 0.350   : -     H1-independent MC mediator weight on itch
  i31_ISS  : 0.200   : -     IL-31 weight on itch

  // ================= Drug effect (PD) =================================
  Emax_AH  : 0.850   : -     Maximum H1-receptor blockade
  EC50_AH  : 0.130   : mg/L  Antihistamine EC50
  hill_AH  : 1.00    : -     Antihistamine Hill coefficient
  Emax_DUP : 0.950   : -     Maximum IL-4Ralpha signalling blockade
  EC50_DUP : 2.000   : mg/L  Dupilumab EC50
  Emax_BTK : 0.550   : -     Maximum degranulation block at full BTK occupancy
  Emax_CSA : 0.650   : -     Maximum calcineurin-mediated block
  EC50_CSA : 0.060   : mg/L  Ciclosporin EC50 (whole blood ~ 60 ng/mL)

$CMT @annotated
  // --- PK ---
  AH_gut   : Antihistamine gut depot (mg)
  AH_c     : Antihistamine central (mg)
  OMA_sc   : Omalizumab SC depot (mg)
  OMA_c    : Omalizumab central (mg)
  OMA_p    : Omalizumab peripheral (mg)
  DUP_sc   : Dupilumab SC depot (mg)
  DUP_c    : Dupilumab central (mg)
  DUP_p    : Dupilumab peripheral (mg)
  BTK_gut  : BTK inhibitor gut depot (mg)
  BTK_c    : BTK inhibitor central (mg)
  CSA_gut  : Ciclosporin gut depot (mg)
  CSA_c    : Ciclosporin central (mg)
  // --- IgE / receptor ---
  IgEf     : Free serum IgE (nM)
  IgEc     : IgE:omalizumab complex (nM)
  Rfree    : Unoccupied FcepsilonRI on skin mast cells (rel)
  Rarm     : IgE-armed FcepsilonRI on skin mast cells (rel)
  BTKocc   : Fraction of mast-cell BTK covalently inactivated (0-1)
  // --- Effector ---
  MCact    : Mast-cell activation index (rel)
  Hskin    : Lesional skin histamine (nM)
  Hplas    : Plasma histamine (nM)
  IL4      : IL-4 (rel)
  IL13     : IL-13 (rel)
  IL31     : IL-31 (rel)
  IL33     : IL-33 alarmin (rel)
  Baso     : Blood basophil count (rel to healthy)
  Eos      : Lesional skin eosinophils (rel)
  Ddim     : Plasma D-dimer (rel)
  // --- Clinical scores ---
  ISS      : Itch severity score (ISS), daily 0-3
  HSS      : Hive severity score (HSS), daily 0-3
  Drive    : Autoreactive disease drive (rel)

$GLOBAL
  #define IU_PER_NM 79.365   // 1 nM IgE = 79.4 IU/mL  (1 IU/mL = 0.0126 nM)

$MAIN
  // ---- derived rate constants that make the untreated state a true
  //      steady state (everything below is solved analytically) ----
  double ksyn_IgE = kdeg_IgE * IgE0;                 // nM/h
  double koff_OMA = kon_OMA * KD_OMA;                // 1/h

  // FcepsilonRI: choose ksyn_R so that armed receptor = 1.0 at baseline
  double Aratio  = karm * IgE0 / (kdearm + kdeg_RA); // Rarm / Rfree at ss
  double Rfree_0ss = 1.0 / Aratio;
  double ksyn_R  = (kdeg_R + karm * IgE0) * Rfree_0ss - kdearm * 1.0;

  // ---- initial conditions (untreated steady state) ----
  IgEf_0  = IgE0;
  IgEc_0  = 0.0;
  Rfree_0 = Rfree_0ss;
  Rarm_0  = 1.0;
  BTKocc_0= 0.0;
  MCact_0 = 1.0;
  Hskin_0 = krel_H / (kdeg_Hs + ktr_H);
  Hplas_0 = ktr_H * fv_H * Hskin_0 / kdeg_Hp;
  IL4_0   = 1.0;
  IL13_0  = 1.0;
  IL31_0  = 1.0;
  IL33_0  = 1.0;
  Baso_0  = ksyn_B / (kout_B + krec_B);
  Eos_0   = krec_E / kout_E;
  Ddim_0  = kprod_D / kel_D;
  ISS_0   = k_score;      // signal = 1 at baseline
  HSS_0   = k_score;
  Drive_0 = 1.0;

  // references used by $ODE and $TABLE
  double Hskin_ref = krel_H / (kdeg_Hs + ktr_H);
  double Baso_hlth = ksyn_B / kout_B;   // healthy basophil count
  double Rtot_ref  = Rfree_0ss + 1.0;

$ODE
  // ================= PK ===============================================
  double C_AH  = AH_c  / V_AH;     // mg/L
  double C_OMA = OMA_c / V1_OMA;   // mg/L
  double C_DUP = DUP_c / V1_DUP;   // mg/L
  double C_BTK = BTK_c / V_BTK;    // mg/L
  double C_CSA = CSA_c / V_CSA;    // mg/L

  dxdt_AH_gut = -ka_AH * AH_gut;
  dxdt_AH_c   =  ka_AH * F_AH * AH_gut - CL_AH / V_AH * AH_c;

  dxdt_OMA_sc = -ka_OMA * OMA_sc;
  dxdt_OMA_c  =  ka_OMA * F_OMA * OMA_sc
                 - (CL_OMA + Q_OMA) / V1_OMA * OMA_c + Q_OMA / V2_OMA * OMA_p;
  dxdt_OMA_p  =  Q_OMA / V1_OMA * OMA_c - Q_OMA / V2_OMA * OMA_p;

  dxdt_DUP_sc = -ka_DUP * DUP_sc;
  dxdt_DUP_c  =  ka_DUP * F_DUP * DUP_sc
                 - (CL_DUP + Q_DUP) / V1_DUP * DUP_c + Q_DUP / V2_DUP * DUP_p;
  dxdt_DUP_p  =  Q_DUP / V1_DUP * DUP_c - Q_DUP / V2_DUP * DUP_p;

  dxdt_BTK_gut = -ka_BTK * BTK_gut;
  dxdt_BTK_c   =  ka_BTK * F_BTK * BTK_gut - CL_BTK / V_BTK * BTK_c;

  dxdt_CSA_gut = -ka_CSA * CSA_gut;
  dxdt_CSA_c   =  ka_CSA * F_CSA * CSA_gut - CL_CSA / V_CSA * CSA_c;

  // Omalizumab in molar units.  Binding to IgE consumes a negligible
  // amount of drug (total IgE ~1.3 nM = 0.7 mg vs a 300 mg dose), so the
  // PK is written without target-mediated disposition.
  double OMA_nM = C_OMA / MW_OMA * 1.0e6;

  // ================= drug effects =====================================
  double E_AH  = Emax_AH * pow(C_AH, hill_AH)
                 / (pow(EC50_AH, hill_AH) + pow(C_AH, hill_AH));
  double E_DUP = Emax_DUP * C_DUP / (EC50_DUP + C_DUP);
  double E_BTK = Emax_BTK * BTKocc;
  double E_CSA = Emax_CSA * C_CSA / (EC50_CSA + C_CSA);

  // covalent BTK occupancy (PD outlasts PK; recovery = protein resynthesis)
  dxdt_BTKocc = kinact_B * C_BTK / (KI_BTK + C_BTK) * (1.0 - BTKocc)
                - kres_BTK * BTKocc;

  // ================= IgE and FcepsilonRI ==============================
  double S_T2 = 0.5 * (IL4 + IL13) * (1.0 - E_DUP);   // IL-4Ralpha signalling

  dxdt_IgEf = ksyn_IgE * ((1.0 - fT2_IgE) + fT2_IgE * S_T2)
              - kdeg_IgE * IgEf
              - kon_OMA * OMA_nM * IgEf + koff_OMA * IgEc;
  dxdt_IgEc = kon_OMA * OMA_nM * IgEf - koff_OMA * IgEc - kdeg_CPX * IgEc;

  dxdt_Rfree = ksyn_R - kdeg_R * Rfree - karm * IgEf * Rfree + kdearm * Rarm;
  dxdt_Rarm  = karm * IgEf * Rfree - kdearm * Rarm - kdeg_RA * Rarm;

  // ================= mast-cell activation =============================
  // IgE-dependent arm scales with armed receptor and is primed by type-2
  // signalling and the IL-33 alarmin; the IgE-independent arm (MRGPRX2,
  // type IIb autoantibody, complement) is not.
  double prime = (1.0 - w_prime) + w_prime * 0.5 * (S_T2 + IL33);
  double S_MC  = Drive * ((1.0 - f_ind) * Rarm * prime + f_ind)
                 * (1.0 - E_BTK) * (1.0 - E_CSA);

  dxdt_MCact = kact_MC * S_MC - kdeact_MC * MCact;

  // ================= histamine ========================================
  dxdt_Hskin = krel_H * MCact - (kdeg_Hs + ktr_H) * Hskin;
  dxdt_Hplas = ktr_H * fv_H * Hskin - kdeg_Hp * Hplas;

  // ================= type-2 cytokine network ==========================
  double MCn = MCact;   // baseline MCact = 1, so MCact is already normalised

  dxdt_IL4  = k_IL4  * Drive * ((1.0 - a_MC_IL4) + a_MC_IL4 * MCn) - k_IL4  * IL4;
  dxdt_IL13 = k_IL13 * Drive * ((1.0 - a_MC_IL4) + a_MC_IL4 * MCn) - k_IL13 * IL13;
  dxdt_IL31 = k_IL31 * (a_T2_IL31 * S_T2 + (1.0 - a_T2_IL31) * MCn) - k_IL31 * IL31;
  dxdt_IL33 = k_IL33 * Drive - k_IL33 * IL33;

  // ================= cellular biomarkers ==============================
  dxdt_Baso = ksyn_B - (kout_B + krec_B * MCn) * Baso;
  dxdt_Eos  = krec_E * 0.5 * (S_T2 + IL33) - kout_E * Eos;
  dxdt_Ddim = kprod_D * (f_D_base + (1.0 - f_D_base) * MCn) - kel_D * Ddim;

  // ================= symptom scores ===================================
  double Hn = Hskin / Hskin_ref;
  // Hives (HSS) are driven by histamine acting on H1 plus the H1-independent
  // mast-cell mediators; itch (ISS) additionally carries the IL-31 axis, which
  // is why antihistamines relieve wheals better than they relieve itch.
  double W_sig = wH_HSS * Hn * (1.0 - E_AH) + wO_HSS * MCn;
  double I_sig = iH_ISS * Hn * (1.0 - E_AH) + iO_ISS * MCn + i31_ISS * IL31;

  double HSS_t = k_score * W_sig;  if (HSS_t > 3.0) HSS_t = 3.0;
  double ISS_t = k_score * I_sig;  if (ISS_t > 3.0) ISS_t = 3.0;

  dxdt_ISS = kt_score * (ISS_t - ISS);
  dxdt_HSS = kt_score * (HSS_t - HSS);

  // ================= disease drive ====================================
  // The chronic state is held stationary during the antihistamine lead-in;
  // spontaneous remission / regression-to-the-mean starts at randomisation,
  // which is what the placebo arms of the pivotal trials actually measure.
  dxdt_Drive = (SOLVERTIME < t_rand) ? 0.0 : -kremit * (Drive - Drive_inf);

$TABLE
  double CONC_AH  = AH_c  / V_AH;
  double CONC_OMA = OMA_c / V1_OMA;
  double CONC_DUP = DUP_c / V1_DUP;
  double CONC_BTK = BTK_c / V_BTK;
  double CONC_CSA = CSA_c / V_CSA;

  double IgE_free_IU  = IgEf * IU_PER_NM;
  double IgE_total_IU = (IgEf + IgEc) * IU_PER_NM;
  double IgE_supp_pct = (1.0 - IgEf / IgE0) * 100.0;
  double FcER_pct     = (Rfree + Rarm) / Rtot_ref * 100.0;
  double Rarm_pct     = Rarm * 100.0;
  double Baso_pct     = Baso / Baso_hlth * 100.0;

  double UAS7 = 7.0 * (ISS + HSS);
  if (UAS7 > 42.0) UAS7 = 42.0;
  if (UAS7 <  0.0) UAS7 =  0.0;
  double ISS7 = 7.0 * ISS;   // weekly itch severity score, 0-21
  double HSS7 = 7.0 * HSS;   // weekly hive severity score, 0-21

  double WCU = (UAS7 <= 6.0) ? 1.0 : 0.0;    // well-controlled urticaria
  double CR  = (UAS7 <= 1.0) ? 1.0 : 0.0;    // complete response (UAS7 0-1)

$CAPTURE
  CONC_AH CONC_OMA CONC_DUP CONC_BTK CONC_CSA
  IgE_free_IU IgE_total_IU IgE_supp_pct FcER_pct Rarm_pct Baso_pct
  UAS7 ISS7 HSS7 WCU CR
'

## ----------------------------------------------------------
## 2. Compile
## ----------------------------------------------------------

mod <- mcode("csu_qsp_v2", csu_code)

## ----------------------------------------------------------
## 3. Dosing regimens
## ----------------------------------------------------------

WK <- 168          # hours per week
HORIZON <- 28 * WK # 28-week simulation horizon

# Antihistamine runs from t = 0 (4-week lead-in) through the trial period.
# Investigational drugs start at randomisation (t = LEADIN = 4 weeks).
LEADIN_H <- 4 * WK

# Standard-dose H1-antihistamine: cetirizine 10 mg QD
ev_AH_std  <- ev(amt = 10, cmt = "AH_gut", ii = 24, addl = 32 * 7 - 1)
# Updosed (4x) H1-antihistamine: cetirizine 10 mg QID, started at randomisation
ev_AH_up   <- c(ev(amt = 10, cmt = "AH_gut", ii = 24, addl = 4 * 7 - 1),
                ev(time = LEADIN_H, amt = 10, cmt = "AH_gut", ii = 6, addl = 28 * 28 - 1))
# Omalizumab 300 / 150 mg q4w SC
ev_OMA_300 <- ev(time = LEADIN_H, amt = 300, cmt = "OMA_sc", ii = 4 * WK, addl = 6)
ev_OMA_150 <- ev(time = LEADIN_H, amt = 150, cmt = "OMA_sc", ii = 4 * WK, addl = 6)
# Dupilumab 600 mg load then 300 mg q2w SC
ev_DUP     <- c(ev(time = LEADIN_H, amt = 600, cmt = "DUP_sc"),
                ev(time = LEADIN_H + 2 * WK, amt = 300, cmt = "DUP_sc",
                   ii = 2 * WK, addl = 12))
# Remibrutinib 25 mg BID oral
ev_BTK     <- ev(time = LEADIN_H, amt = 25, cmt = "BTK_gut", ii = 12, addl = 28 * 14 - 1)
# Ciclosporin 100 mg BID oral (~3 mg/kg/day)
ev_CSA     <- ev(time = LEADIN_H, amt = 100, cmt = "CSA_gut", ii = 12, addl = 28 * 14 - 1)

## ----------------------------------------------------------
## 4. Treatment scenarios
##    Scenarios 2-8 all carry standard-dose antihistamine, so that the
##    week-0 state matches the entry severity of the pivotal trials
##    (UAS7 ~ 31 on background H1-antihistamine).
## ----------------------------------------------------------

scenarios <- list(
  list(id = 1, name = "No treatment",                        ev = ev(amt = 0, cmt = "AH_gut")),
  list(id = 2, name = "Cetirizine 10 mg QD",                 ev = ev_AH_std),
  list(id = 3, name = "Updosed antihistamine 40 mg/day",     ev = ev_AH_up),
  list(id = 4, name = "AH + omalizumab 150 mg q4w",          ev = c(ev_AH_std, ev_OMA_150)),
  list(id = 5, name = "AH + omalizumab 300 mg q4w",          ev = c(ev_AH_std, ev_OMA_300)),
  list(id = 6, name = "AH + dupilumab 300 mg q2w",           ev = c(ev_AH_std, ev_DUP)),
  list(id = 7, name = "AH + remibrutinib 25 mg BID",         ev = c(ev_AH_std, ev_BTK)),
  list(id = 8, name = "AH + ciclosporin 100 mg BID",         ev = c(ev_AH_std, ev_CSA))
)

## ----------------------------------------------------------
## 5. Simulation
##    Scenarios 2-8 are pre-treated with antihistamine for 4 weeks so
##    that t = 0 of the comparison is the randomisation visit.  The
##    helper below runs the lead-in, then restarts from that state.
## ----------------------------------------------------------

LEADIN <- 4 * WK   # antihistamine lead-in before randomisation (t = 0 of the trial)

sim_scenario <- function(sc, end_h = LEADIN + HORIZON, delta = 12) {
  mod %>%
    mrgsim(events = sc$ev, end = end_h, delta = delta, obsonly = TRUE) %>%
    as.data.frame() %>%
    mutate(scenario = sc$name, id = sc$id, week = (time - LEADIN) / WK)
}

results <- map_dfr(scenarios, sim_scenario)

## ----------------------------------------------------------
## 6. Endpoint table against the calibration targets
## ----------------------------------------------------------

at_week <- function(df, w) df[which.min(abs(df$week - w)), ]

endpoint_table <- results %>%
  group_by(scenario, id) %>%
  group_modify(~ tibble(
    UAS7_wk0  = at_week(.x, 0)$UAS7,
    UAS7_wk4  = at_week(.x, 4)$UAS7,
    UAS7_wk12 = at_week(.x, 12)$UAS7,
    UAS7_wk24 = at_week(.x, 24)$UAS7,
    dUAS7_wk12 = at_week(.x, 12)$UAS7 - at_week(.x, 0)$UAS7,
    dUAS7_wk24 = at_week(.x, 24)$UAS7 - at_week(.x, 0)$UAS7,
    WCU_wk12  = at_week(.x, 12)$WCU,
    IgE_supp_wk12 = at_week(.x, 12)$IgE_supp_pct,
    FcER_wk12 = at_week(.x, 12)$FcER_pct
  )) %>%
  ungroup() %>%
  arrange(id) %>%
  mutate(across(where(is.numeric), ~ round(.x, 1)))

if (interactive() || !length(sys.calls())) print(as.data.frame(endpoint_table))

## ----------------------------------------------------------
## 7. Plots (only when run interactively)
## ----------------------------------------------------------

if (interactive() && requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  print(
    ggplot(results, aes(week, UAS7, colour = scenario)) +
      geom_line(linewidth = 0.9) +
      geom_hline(yintercept = 6, linetype = "dashed", colour = "grey40") +
      scale_x_continuous(breaks = seq(0, 28, 4)) +
      scale_y_continuous(limits = c(0, 42), breaks = seq(0, 42, 7)) +
      labs(title = "CSU QSP model — UAS7 by treatment scenario",
           x = "Weeks", y = "UAS7 (0-42)", colour = NULL) +
      theme_classic(base_size = 12) + theme(legend.position = "bottom")
  )
  print(
    ggplot(results, aes(week, IgE_free_IU, colour = scenario)) +
      geom_line(linewidth = 0.9) + scale_y_log10() +
      labs(title = "Free serum IgE", x = "Weeks", y = "Free IgE (IU/mL)") +
      theme_classic(base_size = 12)
  )
  print(
    ggplot(results, aes(week, FcER_pct, colour = scenario)) +
      geom_line(linewidth = 0.9) +
      labs(title = "Mast-cell FcepsilonRI expression",
           x = "Weeks", y = "% of untreated baseline") +
      theme_classic(base_size = 12)
  )
}
