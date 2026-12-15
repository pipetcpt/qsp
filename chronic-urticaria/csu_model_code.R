## ============================================================
## Chronic Spontaneous Urticaria (CSU) - QSP model code (v2)
## ------------------------------------------------------------
## This file holds the ONE copy of the equations used by
##   csu_mrgsolve_model.R  (scenario runner / reference output)
##   csu_shiny_app.R       (dashboard)
## so the directory can never again drift into two different models.
##
##   26 ODE compartments = 12 drug PK + 14 disease / physiology
##   Time unit: HOURS throughout (doses, rates and ii are all /h).
##
## Structure of the disease model
## ------------------------------------------------------------
##   type I autoallergy   IgE against autoantigens (IL-24, TPO) loads
##                        FceRI; the autoantigen cross-links it.
##   type IIb autoimmune  IgG anti-FceRI / anti-IgE cross-links the
##                        receptor WITHOUT needing IgE on it, which is
##                        why these patients respond to omalizumab only
##                        slowly and partially (via receptor loss) and
##                        why they are over-represented among
##                        omalizumab non-responders.
##   Both converge on FceRI -> BTK -> mast-cell degranulation.
##   Degranulation empties a granule pool that has to be refilled, so
##   release is self-limiting rather than unbounded.
##   Mediators (histamine, cysLT/PAF, IL-31) drive two symptom states,
##   wheal and itch, which are mapped onto ISS7 / HSS7 / UAS7.
##
## Where the four drug classes act - this is the main conceptual
## correction over v1, which had the ANTIHISTAMINE blocking mast-cell
## degranulation:
##   H1-antihistamine  competitive H1-receptor blockade on the SYMPTOM
##                     readout only. It does not touch the mast cell,
##                     which is why it cannot abolish the non-
##                     histaminergic (cysLT / IL-31) component and why
##                     updosing gives diminishing returns.
##   Omalizumab        binds free IgE -> free IgE collapses in days;
##                     FceRI then decays with its own slow turnover
##                     (fast and slow responder phenotypes).
##   Remibrutinib      covalent BTK inhibition: short plasma half-life,
##                     long occupancy, so the symptom response is fast.
##   Dupilumab         IL-4Ra blockade lowers type-2 tone -> less IgE
##                     synthesis and less IL-31, both slow.
##   Ciclosporin       calcineurin blockade: direct suppression of
##                     mediator release and of type-2 tone.
##
## Baseline is an exact fixed point: every initial condition is solved
## in closed form in $MAIN from the parameters, so with k_remit = 0 and
## no drug the untreated model does not drift (checked to < 1e-6 over
## 52 weeks in csu_mrgsolve_model.R).  k_remit > 0 is the spontaneous
## remission / waxing-and-waning hazard that carries the placebo arm.
## ============================================================

suppressMessages(library(mrgsolve))

csu_code <- '
$PROB
  Chronic Spontaneous Urticaria QSP model v2
  26 ODEs - IgE/FceRI/BTK mast-cell axis, mediators, wheal and itch

$PARAM
  // ================= H1-antihistamine PK (cetirizine) =============
  // Urien 1999 (PMID 10543317): 10 mg oral gives Cmax > 500 ng/mL at
  // 1 h, ka 1.0-1.4 /h, terminal t1/2 13.2-13.6 h, CL 1.4-1.5 L/h;
  // >= 80 % flare inhibition still present at trough.
  ka_AH    = 1.4       // /h
  CL_AH    = 1.45      // L/h
  V_AH     = 28.0      // L
  F_AH     = 0.70      // -

  // ================= Omalizumab PK (2-cpt SC) =====================
  // label / popPK: SC F 62 %, tmax 7-8 d, terminal t1/2 ~ 26 d,
  // CL ~ 2.4 mL/kg/day, V ~ 78 mL/kg (70 kg subject).
  // Hayashi 2007 (PMID 17096680): omalizumab CL 7.32 mL/h, V 5900 mL,
  // IgE CL 71.0 mL/h, complex V 3630 mL, Kd 1.07 nM, IgE t1/2 2.4 d.
  ka_OMA   = 0.0045    // /h   -> tmax ~ 7.5 d
  CL_OMA   = 0.00732   // L/h
  V1_OMA   = 5.9       // L
  V2_OMA   = 3.0       // L
  Q_OMA    = 0.012     // L/h
  F_OMA    = 0.62      // -
  MW_OMA   = 149000.0  // g/mol
  MW_IgE   = 190000.0  // g/mol

  // ================= Dupilumab PK (2-cpt SC) ======================
  // label: F ~ 0.64, tmax ~ 7 d, Css,trough ~ 70 mg/L at 300 mg q2w
  ka_DUP   = 0.0050    // /h
  CL_DUP   = 0.0090    // L/h
  V1_DUP   = 4.8       // L
  V2_DUP   = 2.9       // L
  Q_DUP    = 0.010     // L/h
  F_DUP    = 0.64      // -

  // ================= Remibrutinib PK (1-cpt oral) =================
  // covalent BTK inhibitor: fast absorption, plasma t1/2 ~ 2 h
  ka_REM   = 2.0       // /h
  CL_REM   = 90.0      // L/h
  V_REM    = 260.0     // L
  F_REM    = 0.35      // -

  // ================= Ciclosporin PK (1-cpt oral) ==================
  ka_CSA   = 0.60      // /h
  CL_CSA   = 24.0      // L/h
  V_CSA    = 230.0     // L
  F_CSA    = 0.35      // -

  // ================= IgE biology ==================================
  IgE0     = 1.60      // nM   free serum IgE at baseline (~127 IU/mL)
  IgE_ref  = 1.60      // nM   free IgE of the reference patient (normalisation)
  kdeg_IgE = 0.0116    // /h   serum IgE t1/2 ~ 2.5 d
  kon_OMA  = 1.20      // /nM/h  omalizumab-IgE association
  koff_OMA = 1.2       // /h     dissociation; KD = koff/kon = 1.0 nM,
                       //        the reported omalizumab-IgE affinity
  kcl_CPX  = 0.0025    // /h     IgE:omalizumab complex clearance (t1/2 ~ 11.5 d)

  // ================= FceRI on skin mast cells =====================
  // Receptor density is stabilised by surface IgE; when free IgE
  // collapses the receptor decays with its own slow turnover, which
  // is the SLOW arm of the omalizumab response.
  kdeg_R   = 0.0043    // /h   FceRI turnover t1/2 ~ 6.7 d
  Emax_R   = 4.0       // -    maximal IgE-driven receptor up-regulation
  KR_IgE   = 0.55      // nM   IgE for half-maximal receptor stabilisation
  KD_R     = 0.35      // nM   IgE-FceRI surface occupancy constant

  // ================= BTK (covalent inhibition) ====================
  kdeg_BTK = 0.029     // /h   BTK resynthesis/turnover t1/2 ~ 24 h
  kinact   = 0.95      // /h   max rate of covalent inactivation
  KI_REM   = 0.012     // mg/L remibrutinib conc for half-max inactivation
  h_BTK    = 1.6       // -    Hill slope, BTK signal -> degranulation
  f_BTKind = 0.42      // -    BTK-independent share of degranulation.
                       //      MRGPRX2, C3a/C5a and PAR-1 signal largely
                       //      without BTK, which sets the clinical ceiling
                       //      of a BTK inhibitor; calibrated so that
                       //      remibrutinib lands just below omalizumab,
                       //      as REMIX vs ASTERIA show.

  // ================= Disease drive ================================
  AutoDrive0 = 1.64    // -    strength of the autoreactive stimulus
                       //      (1.64 = UAS7 30 on background antihistamine,
                       //       the ASTERIA / GLACIAL entry severity)
  typeIIb    = 0.0     // 0/1  IgG anti-FceRI endotype flag
  f_IIb      = 0.55    // -    IgE-independent share of the drive in type IIb
  cR_IIb     = 0.50    // -    share of the type IIb arm that still needs FceRI.
                       //      The rest is IgG/complement-mediated and is
                       //      receptor-independent, so anti-IgE cannot reach
                       //      it at all - this is what makes type IIb the
                       //      omalizumab non-responder endotype.
  f_IgEind   = 0.15    // -    IgE-independent share of the drive in type I
                       //      (MRGPRX2, complement, neuropeptide routes).
                       //      This is why even complete free-IgE removal
                       //      does not abolish disease in every patient.
  k_remit    = 0.00100 // /h   spontaneous remission / waning hazard
  AD_floor   = 0.46    // -    residual drive that does not remit (fitted
                       //      with k_remit to the ASTERIA placebo arm)

  // ================= Mast-cell degranulation ======================
  kdeg_max = 0.020     // /h   maximal degranulation rate constant
  kregran  = 0.045     // /h   granule resynthesis (t1/2 ~ 15 h)
  Sig50    = 2.50      // -    cross-linking signal for half-max release

  // ================= Mediators ====================================
  fH       = 4000.0    // nM per unit degranulation flux (histamine)
  kdeg_Hs  = 1.60      // /h   skin histamine inactivation
  ktr_H    = 0.22      // /h   skin -> plasma transfer
  kdeg_Hp  = 3.20      // /h   plasma histamine clearance
  fL       = 34.0      // nM per unit flux (cysLT / PAF pool)
  kdeg_LT  = 0.30      // /h
  ksyn_I31 = 0.030     // nM/h basal IL-31 synthesis
  aI31     = 1.8       // -    degranulation-driven IL-31 amplification
  kdeg_I31 = 0.085     // /h   IL-31 turnover (t1/2 ~ 8 h)

  // ================= Type-2 tone ==================================
  kT2      = 0.0040    // /h   type-2 tone turnover (t1/2 ~ 7 d)

  // ================= Symptom states ===============================
  kW_on    = 0.50      // /h   wheal signal uptake (lag ~2 h)
  kW_off   = 0.50      // /h   wheal resolution (individual hives < 24 h)
  kI_on    = 0.70      // /h   itch signal uptake
  kI_off   = 0.70      // /h   itch resolution
  W50      = 0.887     // -    wheal burden giving half the maximal hive score
  I50      = 0.930     // -    itch burden giving half the maximal itch score
  hScore   = 1.5       // -    Hill slope of the burden -> daily score map
  cLT_W    = 0.55      // -    cysLT/PAF contribution to the wheal signal
  cI31_I   = 0.70      // -    IL-31 contribution to the itch signal
  f_nonH   = 0.38      // -    non-histaminergic share of the itch signal

  // ================= Drug effect parameters =======================
  Emax_AH  = 0.85      // -    maximal H1 blockade
  EC50_AH  = 0.025     // mg/L cetirizine EC50 at H1 (Urien: 13 ng/mL
                       //      for flare, 40 ng/mL for wheal)
  hAH      = 1.0       // -
  Emax_DUP = 0.45      // -    maximal IL-4Ra effect on type-2 tone
  EC50_DUP = 2.0       // mg/L
  Emax_CSA = 0.75      // -    maximal calcineurin effect on release
  EC50_CSA = 0.35      // mg/L

  // ================= Basophils ====================================
  Baso0    = 40.0      // /uL  blood basophil count in health
  kout_B   = 0.012     // /h   basophil turnover
  gamma_B  = 0.62      // -    maximal activation-driven basopenia

  // ================= Score mapping ================================
  ISS_max  = 3.0       // daily hive score ceiling
  HSS_max  = 3.0       // daily itch score ceiling
  placebo_Emax = 0.0   // -    optional explicit placebo effect on the score
  placebo_t50  = 336.0 // h

$CMT
  AH_gut AH_c
  OMA_sc OMA_c OMA_p
  DUP_sc DUP_c DUP_p
  REM_gut REM_c
  CSA_gut CSA_c
  IgE_f IgE_cpx FceRI BTKa Gran
  Hskin Hplas LTskin IL31 T2 AutoD
  Wheal Itch Baso

$MAIN
  // ---- reference (population-typical) patient ---------------------
  // The mediators are normalised to THIS patient, not to each
  // the individual baseline, so that disease severity scales with
  // AutoDrive0 / IgE0 / endotype across a virtual population.
  double Occ_ref   = IgE_ref / (KD_R + IgE_ref);
  double Sig_ref   = (1.0 - f_IgEind) * Occ_ref + f_IgEind;  // AutoDrive = 1, type I
  double Ssat_ref  = Sig_ref / (Sig50 + Sig_ref);
  double Gran_ref  = kregran / (kregran + kdeg_max * Ssat_ref);
  double Jref      = kdeg_max * Ssat_ref * Gran_ref;
  double Href      = fH * Jref / (kdeg_Hs + ktr_H);
  double Lref      = fL * Jref / kdeg_LT;
  // Healthy skin carries a basal IL-31 level and no itch, so only the
  // EXCESS over that level drives symptoms.  Using the absolute level
  // left an irreducible itch floor that pinned HSS7 at 1 and made a
  // true UAS7 = 0 unreachable for every patient.
  double I_base    = ksyn_I31 / kdeg_I31;
  double Iref      = ksyn_I31 * (1.0 + aI31) / kdeg_I31 - I_base;

  // ---- closed-form baseline for THIS patient ----------------------
  double R0     = 1.0;                              // normalised FceRI
  double Occ0   = IgE0 / (KD_R + IgE0);             // surface IgE occupancy
  // In type I the IgE-independent route (MRGPRX2, C5a, neuropeptides)
  // does not use FceRI at all, so removing the receptor cannot remove
  // it.  In type IIb the IgG autoantibody targets FceRI itself, so
  // that arm DOES scale with receptor density - which is exactly why
  // those patients improve on omalizumab slowly and only partly.
  double find0  = typeIIb > 0.5 ? f_IIb : f_IgEind;
  double fR0    = typeIIb > 0.5 ? (cR_IIb * R0 + (1.0 - cR_IIb)) : 1.0;
  double Sig0   = AutoDrive0 * ((1.0 - find0) * R0 * Occ0 + find0 * fR0);
  double S0     = Sig0 / (Sig50 + Sig0);
  double G0     = kregran / (kregran + kdeg_max * S0);
  double J0     = kdeg_max * S0 * G0;

  double Hs0 = fH * J0 / (kdeg_Hs + ktr_H);
  double Hp0 = ktr_H * Hs0 / kdeg_Hp;
  double L0  = fL * J0 / kdeg_LT;
  double I0  = ksyn_I31 * (1.0 + aI31 * (J0 / Jref)) / kdeg_I31;

  double Hn0 = Hs0 / Href;
  double Ln0 = L0  / Lref;
  double In0 = (I0 - I_base) / Iref;
  double SW0 = Hn0 + cLT_W * Ln0;
  double SI0 = Hn0 + 0.5 * (cI31_I * In0 + cLT_W * Ln0);


  IgE_f_0   = IgE0;
  IgE_cpx_0 = 0.0;
  FceRI_0   = R0;
  BTKa_0    = 1.0;
  Gran_0    = G0;
  Hskin_0   = Hs0;
  Hplas_0   = Hp0;
  LTskin_0  = L0;
  IL31_0    = I0;
  T2_0      = 1.0;
  AutoD_0   = AutoDrive0;
  Wheal_0   = (kW_on / kW_off) * SW0;
  Itch_0    = (kI_on / kI_off) * SI0;
  Baso_0    = Baso0 * (1.0 - gamma_B * (J0 / (J0 + Jref)));

$ODE
  // ================= PK ===========================================
  double C_AH  = AH_c  / V_AH;     // mg/L
  double C_OMA = OMA_c / V1_OMA;   // mg/L
  double C_DUP = DUP_c / V1_DUP;   // mg/L
  double C_REM = REM_c / V_REM;    // mg/L
  double C_CSA = CSA_c / V_CSA;    // mg/L

  // omalizumab in nM, for 1:1 binding to IgE
  double OMA_nM = C_OMA * 1.0e6 / MW_OMA;   // (mg/L -> nmol/L)

  dxdt_AH_gut = -ka_AH * AH_gut;
  dxdt_AH_c   =  ka_AH * F_AH * AH_gut - (CL_AH / V_AH) * AH_c;

  // free-IgE binding removes omalizumab from the central compartment
  double bind = kon_OMA * OMA_nM * IgE_f - koff_OMA * IgE_cpx;   // nM/h
  double bind_mg = bind * V1_OMA * MW_OMA / 1.0e6;               // mg/h

  dxdt_OMA_sc = -ka_OMA * OMA_sc;
  dxdt_OMA_c  =  ka_OMA * F_OMA * OMA_sc
                 - (CL_OMA / V1_OMA) * OMA_c
                 - (Q_OMA / V1_OMA) * OMA_c + (Q_OMA / V2_OMA) * OMA_p
                 - bind_mg;
  dxdt_OMA_p  =  (Q_OMA / V1_OMA) * OMA_c - (Q_OMA / V2_OMA) * OMA_p;

  dxdt_DUP_sc = -ka_DUP * DUP_sc;
  dxdt_DUP_c  =  ka_DUP * F_DUP * DUP_sc
                 - (CL_DUP / V1_DUP) * DUP_c
                 - (Q_DUP / V1_DUP) * DUP_c + (Q_DUP / V2_DUP) * DUP_p;
  dxdt_DUP_p  =  (Q_DUP / V1_DUP) * DUP_c - (Q_DUP / V2_DUP) * DUP_p;

  dxdt_REM_gut = -ka_REM * REM_gut;
  dxdt_REM_c   =  ka_REM * F_REM * REM_gut - (CL_REM / V_REM) * REM_c;

  dxdt_CSA_gut = -ka_CSA * CSA_gut;
  dxdt_CSA_c   =  ka_CSA * F_CSA * CSA_gut - (CL_CSA / V_CSA) * CSA_c;

  // ================= drug effects =================================
  double E_AH  = Emax_AH * pow(C_AH  > 0 ? C_AH : 0.0, hAH)
                 / (pow(EC50_AH, hAH) + pow(C_AH > 0 ? C_AH : 0.0, hAH));
  double E_DUP = Emax_DUP * C_DUP / (EC50_DUP + C_DUP);
  double E_CSA = Emax_CSA * C_CSA / (EC50_CSA + C_CSA);

  // ================= IgE / omalizumab =============================
  dxdt_IgE_f   = kdeg_IgE * IgE0 * T2 - kdeg_IgE * IgE_f - bind;
  dxdt_IgE_cpx = bind - kcl_CPX * IgE_cpx;

  // ================= FceRI ========================================
  // ksyn chosen so that FceRI = 1 when free IgE = IgE0
  double sat0   = Emax_R * IgE0  / (KR_IgE + IgE0);
  double sat    = Emax_R * IgE_f / (KR_IgE + IgE_f);
  double ksyn_R = kdeg_R / (1.0 + sat0);
  dxdt_FceRI = ksyn_R * (1.0 + sat) - kdeg_R * FceRI;

  // ================= BTK ==========================================
  double inact = kinact * C_REM / (KI_REM + C_REM);
  dxdt_BTKa = kdeg_BTK * (1.0 - BTKa) - inact * BTKa;

  // ================= cross-linking signal =========================
  double Occ   = IgE_f / (KD_R + IgE_f);
  double find  = typeIIb > 0.5 ? f_IIb : f_IgEind;
  double fR    = typeIIb > 0.5 ? (cR_IIb * FceRI + (1.0 - cR_IIb)) : 1.0;
  double Sig   = AutoD * ((1.0 - find) * FceRI * Occ + find * fR);
  double Ssat  = Sig / (Sig50 + Sig);
  double btkf  = f_BTKind + (1.0 - f_BTKind) * pow(BTKa, h_BTK);
  double rel   = kdeg_max * Ssat * btkf * (1.0 - E_CSA);

  dxdt_Gran = kregran * (1.0 - Gran) - rel * Gran;
  double J  = rel * Gran;                       // degranulation flux

  // ================= mediators ====================================
  dxdt_Hskin  = fH * J - (kdeg_Hs + ktr_H) * Hskin;
  dxdt_Hplas  = ktr_H * Hskin - kdeg_Hp * Hplas;
  dxdt_LTskin = fL * J - kdeg_LT * LTskin;
  dxdt_IL31   = ksyn_I31 * (1.0 + aI31 * (J / Jref)) * T2 * (1.0 - 0.6 * E_DUP)
                - kdeg_I31 * IL31;   // Jref / Href / Lref / Iref are set in $MAIN

  // ================= type-2 tone and disease drive ================
  dxdt_T2    = kT2 * ((1.0 - E_DUP) - T2);
  dxdt_AutoD = -k_remit * (AutoD - AD_floor * AutoDrive0);

  // ================= symptoms =====================================
  // H1-antihistamine blocks the histamine-dependent part of BOTH
  // signals; the cysLT/PAF and IL-31 parts are untouched.
  double Hn = Hskin  / Href;
  double Ln = LTskin / Lref;
  double In = (IL31 - I_base) / Iref;      // excess over healthy skin
  if (In < 0.0) In = 0.0;

  double SW = Hn * (1.0 - E_AH) + cLT_W * Ln;
  double SI = (1.0 - f_nonH) * Hn * (1.0 - E_AH)
              + f_nonH * Hn
              + cI31_I * In * 0.5 + cLT_W * Ln * 0.5;

  // Wheal / Itch are first-order lags on their driving signals; the
  // saturation that bounds the clinical score is applied in $TABLE,
  // which keeps the dynamic range of the burden states intact.
  dxdt_Wheal = kW_on * SW - kW_off * Wheal;
  dxdt_Itch  = kI_on * SI - kI_off * Itch;

  // ================= basophils ====================================
  dxdt_Baso = kout_B * Baso0 * (1.0 - gamma_B * (J / (J + Jref)))
              - kout_B * Baso;

$TABLE
  double CONC_AH  = AH_c  / V_AH;
  double CONC_OMA = OMA_c / V1_OMA;
  double CONC_DUP = DUP_c / V1_DUP;
  double CONC_REM = REM_c / V_REM;
  double CONC_CSA = CSA_c / V_CSA;

  double IgE_IU  = IgE_f * 1.0e-9 * MW_IgE * 1.0e6 / 2.4;  // nM -> IU/mL (1 IU = 2.4 ng)
  double IgE_sup = (1.0 - IgE_f / IgE0) * 100.0;

  // placebo / expectation effect on the reported score (0 by default)
  double pb = placebo_Emax * TIME / (placebo_t50 + TIME);

  double Wp = Wheal > 0.0 ? pow(Wheal, hScore) : 0.0;
  double Ip = Itch  > 0.0 ? pow(Itch,  hScore) : 0.0;
  double ISSd = ISS_max * Wp / (pow(W50, hScore) + Wp) * (1.0 - pb);
  double HSSd = HSS_max * Ip / (pow(I50, hScore) + Ip) * (1.0 - pb);
  if (ISSd < 0.0) ISSd = 0.0;
  if (HSSd < 0.0) HSSd = 0.0;

  // UAS7 as it is actually recorded: the daily hive and itch scores are
  // integers 0-3, so the weekly sums are integers 0-21 and UAS7 is their
  // sum, 0-42.  Rounding matters - it is what makes a true UAS7 = 0
  // (complete response) an attainable category rather than a measure-zero
  // event, and the UAS7 = 0 rate is a primary endpoint in these trials.
  double ISS7 = floor(7.0 * ISSd + 0.5);
  double HSS7 = floor(7.0 * HSSd + 0.5);
  if (ISS7 > 21.0) ISS7 = 21.0;
  if (HSS7 > 21.0) HSS7 = 21.0;
  double UAS7 = ISS7 + HSS7;

  // UCT (0-16, higher = better control); linear surrogate of UAS7
  double UCT = 16.0 * (1.0 - UAS7 / 42.0);

  double WCU = (UAS7 <= 6.0)  ? 1.0 : 0.0;   // well-controlled
  double CRS = (UAS7 <  0.5)  ? 1.0 : 0.0;   // complete response (UAS7 = 0)
  double MID = (UAS7 <= 16.0) ? 1.0 : 0.0;   // at most mild disease

$CAPTURE
  CONC_AH CONC_OMA CONC_DUP CONC_REM CONC_CSA
  IgE_IU IgE_sup ISSd HSSd ISS7 HSS7 UAS7 UCT WCU CRS MID
'

csu_mod <- mcode_cache("csu_qsp_v2", csu_code, quiet = TRUE)

## ------------------------------------------------------------
## Dosing helpers.  All times in hours.
## ------------------------------------------------------------
WK <- 168

csu_regimen <- function(weeks = 24,
                        ah_mg      = 0,    # cetirizine mg/day (10 = standard, 40 = 4x)
                        oma_mg     = 0,    # omalizumab mg q4w SC
                        oma_stop_wk = NA,  # stop omalizumab after this week
                        dup_mg     = 0,    # dupilumab mg q2w SC (600 mg load)
                        rem_mg     = 0,    # remibrutinib mg BID oral
                        csa_mg     = 0) {  # ciclosporin mg BID oral
  e <- NULL
  add <- function(x) e <<- if (is.null(e)) x else c(e, x)

  if (ah_mg > 0) {
    # cetirizine is given once daily up to 10 mg and split QID when updosed
    n   <- max(1, round(ah_mg / 10))
    per <- ah_mg / n
    ii  <- 24 / n
    add(ev(amt = per, cmt = "AH_gut", ii = ii, addl = ceiling(weeks * WK / ii) - 1))
  }
  if (oma_mg > 0) {
    last <- if (is.na(oma_stop_wk)) weeks else min(weeks, oma_stop_wk)
    n    <- max(1, floor(last / 4))
    add(ev(amt = oma_mg, cmt = "OMA_sc", ii = 4 * WK, addl = n - 1))
  }
  if (dup_mg > 0) {
    add(ev(time = 0, amt = 2 * dup_mg, cmt = "DUP_sc"))
    n <- max(1, floor((weeks - 2) / 2))
    add(ev(time = 2 * WK, amt = dup_mg, cmt = "DUP_sc", ii = 2 * WK, addl = n - 1))
  }
  if (rem_mg > 0) {
    add(ev(amt = rem_mg, cmt = "REM_gut", ii = 12, addl = ceiling(weeks * WK / 12) - 1))
  }
  if (csa_mg > 0) {
    add(ev(amt = csa_mg, cmt = "CSA_gut", ii = 12, addl = ceiling(weeks * WK / 12) - 1))
  }
  if (is.null(e)) e <- ev(amt = 0, cmt = "AH_gut", time = 0)
  e
}

## ------------------------------------------------------------
## Simulate one (deterministic) patient.
## Returns a data frame with a `week` column.
## ------------------------------------------------------------
csu_simulate <- function(mod = csu_mod, weeks = 24, delta = 6, par = list(),
                         atol = 1e-10, rtol = 1e-8, ...) {
  e <- csu_regimen(weeks = weeks, ...)
  m <- mod
  if (length(par)) m <- param(m, par)
  out <- mrgsim(m, events = e, end = weeks * WK, delta = delta,
                obsonly = TRUE, atol = atol, rtol = rtol) |> as.data.frame()
  out$week <- out$time / WK
  out
}

## ------------------------------------------------------------
## Virtual population.
## Severity, endotype, total IgE, the non-histaminergic itch share and
## the remission hazard all vary between patients; type IIb patients
## carry a lower total IgE, as they do in the clinic.
## ------------------------------------------------------------
csu_vpop <- function(n = 300, seed = 20261215, p_IIb = 0.35, sd = NULL) {
  ## `sd` is the fitted population spread (csu_vpop_sd from
  ## csu_calibrated_params.R); without it the literature defaults are used.
  d <- list(sdAD = 0.518, muF = 0.0901, sdF = 0.1283,
            muL = 0.306, sdL = 0.315, muK = 2.95e-4, sdK = 1.50e-3)
  if (!is.null(sd)) d[names(sd)] <- sd
  ADm <- if (exists("csu_fitted", inherits = TRUE)) get("csu_fitted")$AutoDrive0 else 1.524
  set.seed(seed)
  iib <- rbinom(n, 1, p_IIb)
  data.frame(
    ID         = seq_len(n),
    typeIIb    = iib,
    AutoDrive0 = round(exp(rnorm(n, log(ADm), d$sdAD)), 4),
    # type IIb patients carry a lower total IgE, as they do in the clinic
    IgE0       = round(exp(rnorm(n, log(1.6), 0.80)) * ifelse(iib == 1, 0.45, 1), 4),
    # how much of the drive is IgE-independent: the main determinant of
    # who does not respond to omalizumab
    f_IgEind   = round(pmin(0.80, pmax(0.01, rnorm(n, d$muF, d$sdF))), 4),
    # how far the disease can remit, and how fast
    AD_floor   = round(pmin(0.95, pmax(0.02, rnorm(n, d$muL, d$sdL))), 4),
    k_remit    = round(pmax(0, rnorm(n, d$muK, d$sdK)), 7),
    f_nonH     = round(pmin(0.85, pmax(0.05, rnorm(n, 0.38, 0.12))), 4),
    CL_OMA     = round(exp(rnorm(n, log(0.00732), 0.25)), 6),
    CL_AH      = round(exp(rnorm(n, log(1.45), 0.25)), 4)
  )
}

## Keep only patients who would have entered an ASTERIA/GLACIAL-type
## trial: moderate-to-severe disease (UAS7 >= 16) despite background
## H1-antihistamine.
csu_screen <- function(vpop, mod = csu_mod, uas7_min = 16, weeks = 2) {
  d <- csu_sim_pop(vpop, mod = mod, weeks = weeks, delta = 24, ah_mg = 10)
  d <- d[abs(d$week - weeks) < 1e-6, c("ID", "UAS7")]
  names(d)[2] <- "UAS7_entry"
  v <- merge(vpop, d, by = "ID")
  v[v$UAS7_entry >= uas7_min, ]
}

## Simulate a whole virtual population under one regimen.
csu_sim_pop <- function(vpop, mod = csu_mod, weeks = 24, delta = 24,
                        atol = 1e-10, rtol = 1e-8, ...) {
  e <- csu_regimen(weeks = weeks, ...)
  idata <- vpop
  mrgsim_ei(mod, e, idata, end = weeks * WK, delta = delta,
            obsonly = TRUE, atol = atol, rtol = rtol) |>
    as.data.frame() |>
    transform(week = time / WK)
}
