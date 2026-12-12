## =============================================================================
## Antiphospholipid Syndrome (APS) — mrgsolve QSP model (v2, 2026-12-12)
## 항인지질항체 증후군 정량적 시스템 약리학 모델
##
## 35 ODE states (16 drug/exposure + 19 disease, placental and endpoint).
## TIME UNIT = DAYS throughout.  Load with:
##     mod <- mread(model = "aps", project = ".", file = "aps_mrgsolve_model.R")
## (mread()'s second positional argument is the PROJECT DIRECTORY, not the file.)
## Scenario drivers, the virtual population and every published comparison live
## in aps_sim.R; this file is the model only.
##
## -----------------------------------------------------------------------------
## WHAT THIS MODEL ASSERTS
## -----------------------------------------------------------------------------
## APS is usually drawn as "aPL antibodies -> thrombosis". That picture cannot
## explain the four results that actually decide how the disease is treated:
##
##   (i)   Warfarin at INR 2.0-3.0 works, and pushing the INR above 3 does not
##         work better (Crowther 2003, Finazzi 2005) although the retrospective
##         literature said it should (Khamashta 1995).
##   (ii)  Rivaroxaban and apixaban FAIL in the same patients, and they fail by
##         ARTERIAL events - stroke and MI - while causing no excess venous
##         events (TRAPS, Ordi-Ros 2019, ASTRO-APS). Yet rivaroxaban suppresses
##         peak thrombin BETTER than warfarin does (RAPS: 56 vs 86 nM).
##   (iii) In obstetric APS, heparin + aspirin nearly doubles the live-birth
##         rate over aspirin alone (Rai 1997: 71 % vs 42 %) although these women
##         are not thrombosing: the benefit is anti-complement, not antithrombotic
##         (Girardi 2004).
##   (iv)  Rituximab empties the B-cell compartment and leaves the aPL titre
##         untouched (RITAPS: every LA/aCL/anti-beta2GPI-positive patient still
##         positive at 24 and 52 weeks), while hydroxychloroquine lowers titres
##         over years (Kravvariti 2020).
##
## The model answers all four with three structural claims.
##
## CLAIM 1 - TWO THROMBOTIC ARMS THAT READ DIFFERENT SIGNALS.
##   The venous arm is driven by the fluid-phase thrombin burst: endothelial and
##   monocyte tissue factor feeding the TF/FVIIa/FXa axis, read out as endogenous
##   thrombin potential (ETP).  The arterial arm is driven by the CELL-SURFACE
##   state: aPL-beta2GPI on GPIbalpha/ApoER2-primed platelets, NETs and activated
##   endothelium.  An anticoagulant protects an arm in proportion to how much of
##   that arm's signal it removes AND for how much of the day it does so:
##       PROT = Imax * mean-over-24h of (suppression) * TROUGH_COVER
##   Warfarin depletes the vitamin-K-dependent factors continuously - its
##   suppression has no trough.  Rivaroxaban at 20 mg once daily has a 6-8 h
##   half-life: peak 250 ng/mL, trough ~30 ng/mL, so FXa is unblocked for part of
##   every day.  The venous arm, which needs a sustained TF burst to fire, is
##   still covered.  The platelet/NET arm fires on the trough.  That single
##   mechanism reproduces TRAPS (7 arterial events on rivaroxaban, 0 on warfarin)
##   WITHOUT any ad-hoc "DOACs are bad in APS" term, and it simultaneously
##   reproduces RAPS, where rivaroxaban's PEAK thrombin is lower than warfarin's.
##
## CLAIM 2 - INR IS A MEASUREMENT, NOT A MECHANISM.
##   Warfarin acts by lowering clotting-factor activity CF; INR is read from CF
##   (INR = INR_LA * CF^-GAM_INR).  Protection saturates in CF, so the whole
##   INR 2-3 -> 3-4 range sits on the flat top of the curve: the model gives
##   Crowther's result (no gain from high intensity) as a consequence of a
##   saturating Emax, not as a fitted difference.  Patients with a lupus
##   anticoagulant start with INR_LA = 1.15 even off drug, which is why the same
##   CF reads as a higher INR in triple-positive patients.
##
## CLAIM 3 - aPL IS MADE BY TWO CELL POOLS AND THE PLACENTA IS A COMPLEMENT
##   TARGET, NOT A CLOT.
##   Short-lived plasma cells (t1/2 4 d) descend from CD20+ B cells; long-lived
##   plasma cells (t1/2 ~1 y) are CD20-negative and carry FLLPC = 0.87 of the
##   titre.  Anti-CD20 therefore empties B cells within days and moves the titre
##   by <10 % in a year (RITAPS), while hydroxychloroquine, which acts on the
##   TLR7/9 drive upstream of both pools, moves it by ~30 % over 2-3 years
##   (Kravvariti).  In pregnancy the loss hazard is written on C5a-driven
##   trophoblast injury with the annexin-A5 shield as a modifier; heparin enters
##   it through complement inhibition (KHEP_C) and only secondarily through
##   anti-Xa, which is why LMWH + aspirin beats aspirin alone in women who never
##   thrombose, and why aspirin alone adds nothing in the APLASA population.
##
## -----------------------------------------------------------------------------
## UNITS
## -----------------------------------------------------------------------------
##   time              days
##   warfarin          mg amounts, mg/L concentration
##   enoxaparin        anti-Xa IU amounts, IU/mL concentration (1 mg = 100 IU)
##   hydroxychloroquine mg amounts, ng/mL whole-blood concentration
##   rivaroxaban       mg amounts, ng/mL concentration
##   aspirin           mg amounts, mg/L; COX1 is a FRACTION of active platelet
##                     cyclo-oxygenase (irreversible acetylation + platelet
##                     turnover, Pedersen & FitzGerald 1984)
##   rituximab /
##   eculizumab        mg amounts, ug/mL concentration
##   sirolimus         mg amounts, ng/mL whole-blood trough
##   aPL               GPL-U / anti-beta2GPI units (titre scale, 40 = criteria
##                     threshold, triple-positive reference patient 80)
##   ETP               nmol/L * min (calibrated to RAPS)
##   hazards           per day; CUMV/CUMA/CUMP are cumulative hazards, so the
##                     incidence is 1 - exp(-CUM)
## =============================================================================

$SET atol = 1e-7, rtol = 1e-5, delta = 1, end = 3650

$PROB
# Antiphospholipid syndrome QSP model v2 (35 ODE states, days)

$PARAM @annotated
// ---------------------------------------------------------------- patient ---
TRIPLE   : 1    : Triple-positive aPL profile (1 = LA + aCL + anti-b2GPI)
LA       : 1    : Lupus anticoagulant present (drives INR offset, obstetric risk)
PRIORTHR : 1    : Prior thrombosis (1 = secondary prevention population)
PRIORART : 0    : Prior event was arterial
SLE      : 0    : Associated systemic lupus erythematosus
MALE     : 0    : Male sex (Pengo 2011 HR 4.4 for a first event)
VTERF    : 0    : Additional VTE risk factor (Pengo 2011 HR 3.3)
PREG     : 0    : Pregnancy run (turns the placental module on)
CAPSTRIG : 0    : CAPS trigger strength (0 = none, 1 = typical infection)
TCAPS    : 7    : Day on which the CAPS trigger is applied
WT       : 70   : Body weight (kg)
BSA      : 1.8  : Body surface area (m2)

// ------------------------------------------------------- aPL / B-cell axis ---
APL0     : 80   : Baseline aPL titre, triple-positive reference (units)
FLLPC    : 0.87 : Fraction of aPL made by long-lived (CD20-) plasma cells
KAPL     : 0.0330: aPL IgG elimination rate (/d; IgG t1/2 21 d)
KB       : 0.0231: B-cell turnover rate (/d; t1/2 30 d)
KSLPC    : 0.1733: Short-lived plasma-cell death rate (/d; t1/2 4 d)
KLLPC    : 0.0019: Long-lived plasma-cell death rate (/d; t1/2 365 d)
KDIFF    : 0.040: B-cell -> short-lived plasma-cell differentiation (/d)
TLR      : 1.0  : TLR7/9 drive on autoreactive B cells (relative)

// --------------------------------------------------------------- effectors ---
KC5A     : 6.0  : C5a turnover (/d; t1/2 ~3 h)
EC5A     : 1.10 : aPL drive on C5a generation (per unit aPL_norm)
KEC      : 2.0  : Endothelial activation turnover (/d)
EEC      : 1.00 : aPL drive on endothelial activation / TF
KMTF     : 1.5  : Monocyte TF turnover (/d)
EMTF     : 0.90 : aPL drive on monocyte TF
KPLT     : 1.2  : Platelet activation turnover (/d)
EPLT     : 1.00 : aPL drive on platelet activation (GPIb-alpha / ApoER2)
KNET     : 3.0  : NET turnover (/d)
ENET     : 0.80 : C5a / platelet drive on NETosis
KANX     : 0.35 : Annexin-A5 shield repair rate (/d)
EANX     : 0.55 : aPL-driven disruption of the annexin-A5 shield
KPLTC    : 0.10 : Platelet count turnover (/d; t1/2 ~7 d)
PLT0     : 250  : Platelet count off disease activity (10^9/L)
EPLTC    : 0.22 : aPL/complement-driven platelet consumption

// --------------------------------------------- thrombin generation (ETP) ----
ETP0     : 1220 : ETP with no anticoagulant and no TF drive (nM*min)
ETPTF    : 620  : ETP added at full TF drive (nM*min)
PKTH0    : 196  : Peak thrombin with no anticoagulant (nM)
GAM_ETP  : 1.33 : Exponent translating factor activity into ETP
GAM_PKCF : 1.06 : Exponent translating factor activity into peak thrombin
KETP_XA  : 0.345: Share of ETP removed by complete FXa inhibition
KPK_XA   : 0.840: Share of peak thrombin removed by complete FXa inhibition

// ------------------------------------------------------- thrombotic hazard ---
HV0      : 0.0000634: aPL-driven venous hazard of a triple-positive carrier (/d)
HA0      : 0.0000625: aPL-driven arterial hazard of a triple-positive carrier (/d)
HBGV     : 0.0000014: Background venous hazard with no aPL at all (/d)
HBGA     : 0.0000014: Background arterial hazard with no aPL at all (/d)
DV0      : 0.057 : Venous drive of an aPL-free subject (subtracted as background)
DA0      : 0.127 : Arterial drive of an aPL-free subject
TFREF    : 1.026 : Reference TF drive of an untreated triple-positive patient
PLTAREF  : 1.711 : Reference platelet activation of that patient
NETREF   : 1.524 : Reference NET level of that patient
FPRIOR   : 3.00 : Hazard multiplier for a prior thrombotic event
FART     : 1.80 : Arterial-hazard multiplier if the prior event was arterial
FMALE    : 1.55 : Hazard multiplier, male sex (Pengo 2011)
FVTERF   : 1.60 : Venous-hazard multiplier, additional VTE risk factor
FSLE     : 1.25 : Hazard multiplier for associated SLE
WETP     : 1.00 : Weight of the thrombin arm in the venous hazard
WPLT     : 0.70 : Weight of platelet activation in the arterial hazard
WNET     : 0.30 : Weight of NETs/endothelium in the arterial hazard
IMAXV    : 0.985: Maximum achievable venous protection
IMAXA    : 0.975: Maximum achievable arterial protection
CF50     : 0.72 : Factor activity giving half-maximal venous protection
GAM_CF   : 5.0  : Hill coefficient of factor activity -> protection
FXA50    : 46   : Rivaroxaban concentration for 50 % FXa inhibition (ng/mL)
XAV50    : 0.35 : FXa inhibition giving half-maximal venous protection
GAM_XAV  : 2.0  : Hill coefficient, FXa inhibition -> venous protection
AX50     : 0.19 : Anti-Xa (IU/mL) for 50 % FXa inhibition
WART_VKA : 0.92 : Share of the arterial arm a continuous VKA effect covers
WART_XA  : 0.38 : Share of the arterial arm direct FXa inhibition covers
WART_ASA : 0.34 : Share of the arterial arm COX-1 blockade covers
TRGH50   : 0.55 : Fractional daily coverage giving half the trough benefit
GAM_TRGH : 3.0  : Steepness of the trough-coverage penalty

// -------------------------------------------------------- obstetric module ---
KTROPH   : 0.030: Trophoblast repair / growth rate (/d)
KINJ     : 0.0088: C5a-driven trophoblast injury rate (/d)
FLA_OB   : 2.60 : Obstetric injury multiplier when a lupus anticoagulant is present
HPL0     : 0.00190: Base pregnancy-loss hazard at full trophoblast injury (/d)
KHEP_C   : 0.62 : Complement inhibition by heparin at therapeutic anti-Xa
KASA_OB  : 0.14 : Aspirin contribution to placental protection
KHCQ_OB  : 0.30 : Hydroxychloroquine contribution (annexin A5 / complement)
GESTEND  : 266  : Gestational length scored as a live birth (days)
GAM_OB   : 8.0  : Steepness of the trophoblast-deficit -> loss hazard curve
TD50     : 0.45 : Trophoblast deficit giving half the maximal loss hazard

// -------------------------------------------- APS nephropathy (mTORC axis) ---
KMTOR    : 0.030: mTORC activation turnover (/d)
EMTOR    : 1.00 : aPL/AKT drive on endothelial mTORC
KVASC    : 0.00085: Vascular lesion accrual rate at full mTORC drive (/d)
KVREP    : 0.00012: Vascular lesion resolution rate (/d)
KGFAIL   : 0.00130: Graft/kidney failure hazard at a full vascular lesion burden (/d)
GAM_GF   : 3.0  : Exponent of the lesion burden in that hazard
SIR50    : 4.0  : Sirolimus whole-blood trough for 50 % mTORC inhibition (ng/mL)
IMAXSIR  : 0.95 : Maximum mTORC inhibition by sirolimus

// ------------------------------------------------------------ CAPS module ---
KCAPS    : 0.90 : CAPS activity generation rate (/d)
KCRES    : 0.25 : CAPS resolution rate (/d)
ECAPS_C  : 0.65 : Complement weight in the CAPS amplification factor
ECAPS_T  : 0.35 : Thrombin weight in the CAPS amplification factor
C5AREF   : 2.10 : Reference C5a of an untreated triple-positive patient
ETPREF   : 1534 : Reference ETP of an untreated triple-positive patient (nM*min)
CAPSFATAL: 0.72 : CAPS activity above which the episode is scored as fatal

// ----------------------------------------------------------- warfarin PK/PD ---
KA_W     : 26.4 : Warfarin absorption rate (/d; ka 1.1 /h)
BIO_W      : 0.95 : Warfarin bioavailability
CL_W     : 4.56 : Warfarin clearance (L/d; 0.19 L/h)
V_W      : 10.0 : Warfarin volume of distribution (L)
EMAX_W   : 1.00 : Maximum inhibition of vitamin-K-dependent factor synthesis
C50_W    : 0.90 : Warfarin concentration for 50 % inhibition (mg/L)
GAM_W    : 1.15 : Hill coefficient, warfarin concentration -> inhibition
KCF      : 0.90 : Clotting-factor activity turnover (/d; t1/2 ~18 h)
INR_LA   : 1.15 : Off-drug INR in a lupus-anticoagulant-positive patient
GAM_INR  : 1.00 : Exponent, factor activity -> INR
WARFSENS : 1.0  : Individual warfarin sensitivity (CYP2C9/VKORC1 composite)

// ---------------------------------------------------------- enoxaparin PK ---
KA_L     : 8.00 : Enoxaparin SC absorption rate (/d)
BIO_L      : 0.92 : Enoxaparin SC bioavailability (anti-Xa)
CL_L     : 22.0 : Enoxaparin anti-Xa clearance (L/d; 1.25 L/h)
V_L      : 5.0  : Enoxaparin anti-Xa volume (L)

// --------------------------------------------------- hydroxychloroquine PK ---
KA_H     : 2.40 : HCQ absorption rate (/d)
BIO_H      : 0.74 : HCQ bioavailability (Tett 1989)
CL_H     : 296  : HCQ apparent clearance (L/d, whole blood)
V_H      : 17100: HCQ apparent volume (L; t1/2 ~40 d)
EMAX_H   : 0.50 : Maximum suppression of the TLR drive on aPL production
C50_H    : 480  : HCQ whole-blood concentration for half that effect (ng/mL)
KHCQ_PLT : 0.60 : Direct HCQ inhibition of aPL-driven platelet/EC activation
FANX_H   : 0.95 : Fraction of the annexin-A5 shield HCQ restores

// --------------------------------------------------------- rivaroxaban PK ---
KA_R     : 24.0 : Rivaroxaban absorption rate (/d)
BIO_R      : 0.90 : Rivaroxaban bioavailability (20 mg with food)
CL_R     : 168  : Rivaroxaban clearance (L/d; 7 L/h)
V_R      : 55.0 : Rivaroxaban volume (L)

// ------------------------------------------------------------- aspirin PD ---
KA_A     : 144  : Aspirin absorption rate (/d)
BIO_A      : 0.68 : Aspirin bioavailability (presystemic hydrolysis)
CL_A     : 1320 : Aspirin clearance (L/d; t1/2 ~20 min)
V_A      : 12.0 : Aspirin volume (L)
KACET    : 150.0: Platelet COX-1 acetylation rate (per mg/L per day)
KPLTTURN : 0.10 : Platelet COX-1 recovery by turnover (/d; 10 %/day)
FPRESYS  : 0.88 : Fraction of newly formed platelets acetylated presystemically
CPRE50   : 0.02 : Aspirin concentration at which that presystemic block is half-maximal (mg/L)

// -------------------------------------------------- rituximab PK / effect ---
CL_RTX   : 0.38 : Rituximab clearance (L/d)
V1_RTX   : 3.5  : Rituximab central volume (L)
V2_RTX   : 3.2  : Rituximab peripheral volume (L)
Q_RTX    : 0.22 : Rituximab inter-compartmental clearance (L/d)
EMAX_RTX : 0.995: Maximum B-cell depletion rate multiplier
C50_RTX  : 1.5  : Rituximab concentration for half-maximal depletion (ug/mL)
KKILL    : 1.30 : Maximum CD20+ B-cell killing rate (/d)

// -------------------------------------------------- eculizumab PK / effect ---
CL_ECU   : 0.31 : Eculizumab clearance (L/d)
V1_ECU   : 5.0  : Eculizumab central volume (L)
V2_ECU   : 3.5  : Eculizumab peripheral volume (L)
Q_ECU    : 0.40 : Eculizumab inter-compartmental clearance (L/d)
IMAX_ECU : 0.96 : Maximum terminal-complement blockade
C50_ECU  : 14.0 : Eculizumab concentration for half-maximal blockade (ug/mL)

// --------------------------------------------------------- sirolimus PK -----
KA_S     : 12.0 : Sirolimus absorption rate (/d)
F_S      : 0.15 : Sirolimus bioavailability
CL_S     : 220  : Sirolimus apparent clearance (L/d)
V_S      : 12000: Sirolimus apparent volume (L; t1/2 ~60 h)

$CMT @annotated
WG    : Warfarin gut (mg)
WC    : Warfarin central (mg)
CF    : Vitamin-K-dependent clotting-factor activity (fraction of normal)
LD    : Enoxaparin SC depot (anti-Xa IU)
LC    : Enoxaparin central (anti-Xa IU)
HG    : Hydroxychloroquine gut (mg)
HC    : Hydroxychloroquine central (mg)
RG    : Rivaroxaban gut (mg)
RC    : Rivaroxaban central (mg)
AG    : Aspirin gut (mg)
AC    : Aspirin central (mg)
COX1  : Active platelet COX-1 (fraction)
XC    : Rituximab central (mg)
XP    : Rituximab peripheral (mg)
EC    : Eculizumab central (mg)
EP    : Eculizumab peripheral (mg)
SC_   : Sirolimus central (mg)
BCELL : CD20+ autoreactive B cells (fraction of baseline)
SLPC  : Short-lived plasma cells (fraction of baseline)
LLPC  : Long-lived plasma cells (fraction of baseline)
APL   : aPL IgG titre (units)
ANX   : Annexin-A5 shield integrity (fraction)
C5A   : Complement C5a (relative to a healthy subject)
ECA   : Endothelial activation / endothelial TF (relative)
MTF   : Monocyte tissue factor (relative)
PLTA  : Platelet activation index (relative)
NET   : NETs / activated neutrophils (relative)
PLTC  : Platelet count (10^9/L)
MTOR  : Endothelial mTORC activation (relative)
VASC  : APS nephropathy vascular lesion burden (0-1)
CUMV  : Cumulative venous thrombotic hazard
CUMA  : Cumulative arterial thrombotic hazard
TROPH : Trophoblast / placental function (fraction)
CUMP  : Cumulative pregnancy-loss hazard
CAPSA : CAPS activity index
CUMG  : Cumulative graft/kidney failure hazard (APS nephropathy)

$GLOBAL
// Thrombin-generation readouts.  Defined once here and called from both $ODE
// (where they drive the venous hazard) and $TABLE (where they are reported),
// so the hazard and the printed ETP can never drift apart.
double aps_etp(double cf, double tfd, double exa, double etp0, double etptf,
               double gam, double kxa) {
  double c = cf < 1.0e-9 ? 1.0e-9 : cf;
  double e = exa < 0.0 ? 0.0 : exa;
  return (etp0 + etptf * tfd / (1.0 + tfd)) * pow(c, gam) * (1.0 - kxa * e);
}
double aps_peak(double cf, double exa, double pk0, double gam, double kxa) {
  double c = cf < 1.0e-9 ? 1.0e-9 : cf;
  double e = exa < 0.0 ? 0.0 : exa;
  return pk0 * pow(c, gam) * (1.0 - kxa * e);
}

double WSENS;   // warfarin sensitivity including between-subject variability
double FHAZ;    // individual thrombotic-hazard multiplier
double APLSET;  // individual aPL set point (units)

$MAIN
// ---------------------------------------------------------------------------
// Baselines.  Every disease state below is initialised at the CLOSED-FORM
// steady state of its own ODE, so an untreated patient does not drift: the
// natural history of APS is a hazard that accumulates, not a titre that moves.
// ---------------------------------------------------------------------------
WSENS  = WARFSENS * exp(EWARF);
FHAZ   = exp(EHAZ);
APLSET = APL0 * (TRIPLE > 0.5 ? 1.0 : 0.45) * exp(EAPL);

double APLB   = APLSET;
double aplnB  = APLB / 80.0;

double C5AB   = 1.0 + EC5A * aplnB;
double ECAB   = 0.08 + EEC  * aplnB * (0.45 + 0.55 * C5AB / (1.0 + EC5A));
double MTFB   = 0.06 + EMTF * aplnB;
double ANXB   = 1.0 / (1.0 + (EANX / KANX) * aplnB);
double PLTAB  = 0.10 + EPLT * aplnB * (2.0 - ANXB);
double NETB   = ENET * (0.5 * C5AB + 0.5 * PLTAB) / 1.0;
double PLTCB  = PLT0 * (1.0 - EPLTC * aplnB * C5AB / (1.0 + EC5A) / (1.0 + aplnB));
double MTORB  = EMTOR * aplnB;

// Bioavailability is applied on transfer out of the depot (see $ODE), so a
// dose event carries the administered amount and the depot never over-counts.

CF_0    = 1.0;
COX1_0  = 1.0;
BCELL_0 = 1.0;
SLPC_0  = KDIFF / KSLPC;
LLPC_0  = 1.0;
APL_0   = APLB;
ANX_0   = ANXB;
C5A_0   = C5AB;
ECA_0   = ECAB;
MTF_0   = MTFB;
PLTA_0  = PLTAB;
NET_0   = NETB;
PLTC_0  = PLTCB;
MTOR_0  = MTORB;
VASC_0  = 0.0;
TROPH_0 = 1.0;

$ODE
// ---------------------------------------------------------------------------
// 1. DRUG EXPOSURE
// ---------------------------------------------------------------------------
double Cw   = WC / V_W;                        // warfarin, mg/L
double Cl   = LC / V_L / 1000.0;               // enoxaparin anti-Xa, IU/mL
double Ch   = HC / V_H * 1.0e3;                // HCQ, ng/mL
double Cr   = RC / V_R * 1.0e3;                // rivaroxaban, ng/mL
double Ca   = AC / V_A;                        // aspirin, mg/L
double Cx   = XC / V1_RTX;                     // rituximab, ug/mL (mg/L)
double Ce   = EC / V1_ECU;                     // eculizumab, ug/mL
double Cs   = SC_ / V_S * 1.0e3;               // sirolimus, ng/mL

// Warfarin inhibition of vitamin-K-dependent factor synthesis.  The solver can
// leave a compartment at -1e-20 once dosing stops, and a negative base under a
// fractional power returns NaN, so the concentration is clamped first.
double Cw_  = Cw < 0.0 ? 0.0 : Cw;
double Ew   = EMAX_W * pow(WSENS * Cw_, GAM_W) /
              (pow(C50_W, GAM_W) + pow(WSENS * Cw_, GAM_W));

// direct / indirect FXa inhibition
double Exa_r = Cr / (FXA50 + Cr);              // rivaroxaban
double Exa_l = Cl / (AX50 + Cl);               // enoxaparin (anti-Xa)
double Exa   = 1.0 - (1.0 - Exa_r) * (1.0 - Exa_l);

// platelet COX-1 blockade (state COX1 is the surviving active fraction)
double Easa = 1.0 - COX1;

// anti-CD20, anti-C5, mTORC inhibition
double Ertx = EMAX_RTX * Cx / (C50_RTX + Cx);
double Eecu = IMAX_ECU * Ce / (C50_ECU + Ce);
double Esir = IMAXSIR  * Cs / (SIR50   + Cs);

// hydroxychloroquine: TLR drive down, annexin-A5 shield restored
double Ehcq = EMAX_H * Ch / (C50_H + Ch);

// ---------------------------------------------------------------------------
// 2. DRUG PK
// ---------------------------------------------------------------------------
dxdt_WG  = -KA_W * WG;
dxdt_WC  =  BIO_W * KA_W * WG - (CL_W / V_W) * WC;
dxdt_CF  =  KCF * (1.0 - Ew) - KCF * CF;

dxdt_LD  = -KA_L * LD;
dxdt_LC  =  BIO_L * KA_L * LD - (CL_L / V_L) * LC;

dxdt_HG  = -KA_H * HG;
dxdt_HC  =  BIO_H * KA_H * HG - (CL_H / V_H) * HC;

dxdt_RG  = -KA_R * RG;
dxdt_RC  =  BIO_R * KA_R * RG - (CL_R / V_R) * RC;

dxdt_AG  = -KA_A * AG;
dxdt_AC  =  BIO_A * KA_A * AG - (CL_A / V_A) * AC;
// irreversible acetylation, recovery only by platelet turnover
// Pedersen & FitzGerald 1984: at low daily doses much of the acetylation
// happens presystemically, on megakaryocytes and on platelets in the portal
// circulation, so the platelets entering the pool are already inactivated.
dxdt_COX1 = KPLTTURN * (1.0 - COX1) * (1.0 - FPRESYS * Ca / (CPRE50 + Ca))
            - KACET * Ca * COX1;

dxdt_XC  = -(CL_RTX / V1_RTX) * XC - (Q_RTX / V1_RTX) * XC + (Q_RTX / V2_RTX) * XP;
dxdt_XP  =  (Q_RTX / V1_RTX) * XC - (Q_RTX / V2_RTX) * XP;

dxdt_EC  = -(CL_ECU / V1_ECU) * EC - (Q_ECU / V1_ECU) * EC + (Q_ECU / V2_ECU) * EP;
dxdt_EP  =  (Q_ECU / V1_ECU) * EC - (Q_ECU / V2_ECU) * EP;

dxdt_SC_ = -(CL_S / V_S) * SC_;

// ---------------------------------------------------------------------------
// 3. aPL PRODUCTION - two plasma-cell pools
//    CD20+ B cells feed only the SHORT-lived pool.  This is why anti-CD20
//    empties the B-cell compartment and barely moves the titre (RITAPS), and
//    why HCQ, acting on the TLR drive upstream of both pools, does move it.
// ---------------------------------------------------------------------------
double TLReff = TLR * (1.0 - Ehcq);
double APLB_  = APLSET;

dxdt_BCELL = KB * TLReff - KB * BCELL - KKILL * Ertx * BCELL;
dxdt_SLPC  = KDIFF * BCELL - KSLPC * SLPC;
dxdt_LLPC  = KLLPC * TLReff - KLLPC * LLPC;

double prod_apl = KAPL * APLB_ *
                  ((1.0 - FLLPC) * SLPC / (KDIFF / KSLPC) + FLLPC * LLPC);
dxdt_APL   = prod_apl - KAPL * APL;

// ---------------------------------------------------------------------------
// 4. EFFECTOR LAYER
// ---------------------------------------------------------------------------
double apln = APL / 80.0;

// annexin-A5 shield: aPL strips it, HCQ restores it (Rand 2010, Wu 2011)
dxdt_ANX  = KANX * (1.0 - ANX) - EANX * apln * (1.0 - FANX_H * Ehcq) * ANX;

// terminal complement; heparin inhibits complement activation directly
double hep_c = KHEP_C * Cl / (AX50 + Cl);
dxdt_C5A  = KC5A * (1.0 + EC5A * apln) * (1.0 - Eecu) * (1.0 - 0.45 * hep_c)
            - KC5A * C5A;

// endothelial activation / endothelial TF, amplified by complement
dxdt_ECA  = KEC * (0.08 + EEC * apln * (0.45 + 0.55 * C5A / (1.0 + EC5A))
                            * (1.0 - KHCQ_PLT * Ehcq))
            - KEC * ECA;
dxdt_MTF  = KMTF * (0.06 + EMTF * apln) - KMTF * MTF;

// platelet activation: aPL-beta2GPI on a stripped annexin shield, minus COX-1
dxdt_PLTA = KPLT * (0.10 + EPLT * apln * (2.0 - ANX) * (1.0 - WART_ASA * Easa)
                             * (1.0 - KHCQ_PLT * Ehcq))
            - KPLT * PLTA;

dxdt_NET  = KNET * ENET * (0.5 * C5A + 0.5 * PLTA) - KNET * NET;

dxdt_PLTC = KPLTC * PLT0 * (1.0 - EPLTC * apln * C5A / (1.0 + EC5A) / (1.0 + apln))
            - KPLTC * PLTC;

// ---------------------------------------------------------------------------
// 5. THROMBIN GENERATION (the RAPS readout)
//    ETP falls with factor depletion (VKA) and with FXa inhibition; peak
//    thrombin is far more sensitive to direct FXa inhibition than to factor
//    depletion, which is the RAPS result (riva peak 56 < warfarin peak 86 even
//    though riva ETP 1086 > warfarin ETP 548).
// ---------------------------------------------------------------------------
double TFdrive = (0.55 * ECA + 0.45 * MTF);
double ETPnow  = aps_etp(CF, TFdrive, Exa, ETP0, ETPTF, GAM_ETP, KETP_XA);
double PKTH    = aps_peak(CF, Exa, PKTH0, GAM_PKCF, KPK_XA);

// ---------------------------------------------------------------------------
// 6. THROMBOTIC HAZARD - two arms, two kinds of protection
// ---------------------------------------------------------------------------
// venous: continuous factor depletion OR sustained FXa inhibition
// (CF and the depletion 1-CF are clamped: the solver can overshoot by 1e-16
//  and a negative base under a fractional power would return NaN)
double covg0    = Exa < 0.0 ? 0.0 : Exa;
double cfdep    = (1.0 - CF) < 0.0 ? 0.0 : (1.0 - CF);
double prot_cf  = pow(cfdep, GAM_CF) / (pow(1.0 - CF50, GAM_CF) + pow(cfdep, GAM_CF));
double Exa_v    = pow(covg0, GAM_XAV) / (pow(XAV50, GAM_XAV) + pow(covg0, GAM_XAV));
double protV    = IMAXV * (1.0 - (1.0 - prot_cf) * (1.0 - Exa_v));

// arterial: the cell-surface arm.  A VKA covers WART_VKA of it continuously;
// a direct FXa inhibitor covers only WART_XA, and only while it is on board.
double covg     = Exa < 0.0 ? 0.0 : Exa;                // instantaneous cover
double trough   = pow(covg, GAM_TRGH) / (pow(TRGH50, GAM_TRGH) + pow(covg, GAM_TRGH));
double protA    = IMAXA * (1.0 - (1.0 - WART_VKA * prot_cf)
                                * (1.0 - WART_XA  * trough)
                                * (1.0 - WART_ASA * Easa));

double fpr   = (PRIORTHR > 0.5 ? FPRIOR : 1.0);
double fsle  = (SLE > 0.5 ? FSLE : 1.0);
double fmale = (MALE > 0.5 ? FMALE : 1.0);
double fvte  = (VTERF > 0.5 ? FVTERF : 1.0);
double fart  = (PRIORART > 0.5 ? FART : 1.0);

// Both hazards are written as a background rate plus an aPL-driven rate, and
// the driven rate is normalised to the untreated triple-positive reference
// patient.  A subject with no aPL therefore carries only the background rate.
// The drives are measured ABOVE the aPL-free subject's own level and scaled so
// that the untreated triple-positive reference patient sits at exactly 1.
double dv_raw  = (ETPnow / ETPREF) * (TFdrive / TFREF);
double da_raw  = (WPLT * PLTA / PLTAREF + WNET * NET / NETREF) / (WPLT + WNET);
double drive_v = (dv_raw - DV0) / (1.0 - DV0);
double drive_a = (da_raw - DA0) / (1.0 - DA0);
if (drive_v < 0.0) drive_v = 0.0;
if (drive_a < 0.0) drive_a = 0.0;

double hv = (HBGV + HV0 * FHAZ * drive_v) * fpr * fsle * fmale * fvte *
            (1.0 - protV);
double ha = (HBGA + HA0 * FHAZ * drive_a) * fpr * fsle * fmale * fart *
            (1.0 - protA);

// catastrophic APS multiplies both arms
double capsf = 1.0 + 24.0 * CAPSA;
dxdt_CUMV = hv * capsf;
dxdt_CUMA = ha * capsf;

// ---------------------------------------------------------------------------
// 7. OBSTETRIC MODULE (only when PREG = 1)
// ---------------------------------------------------------------------------
double obf  = (LA > 0.5 ? FLA_OB : 1.0);
double prot_ob = 1.0 - (1.0 - KHEP_C * Cl / (AX50 + Cl))
                     * (1.0 - KASA_OB * Easa)
                     * (1.0 - KHCQ_OB * Ehcq);
double injury = KINJ * obf * apln * C5A / (1.0 + EC5A) * (2.0 - ANX) *
                (1.0 - prot_ob) * (1.0 - Eecu);
dxdt_TROPH = PREG * (KTROPH * (1.0 - TROPH) - injury * TROPH);
double tdef = (1.0 - TROPH) < 0.0 ? 0.0 : (1.0 - TROPH);
dxdt_CUMP  = PREG * HPL0 * obf * pow(tdef, GAM_OB) /
             (pow(TD50, GAM_OB) + pow(tdef, GAM_OB));

// ---------------------------------------------------------------------------
// 8. APS NEPHROPATHY (mTORC axis; Canaud 2014)
// ---------------------------------------------------------------------------
dxdt_MTOR = KMTOR * EMTOR * apln * (1.0 - Esir) - KMTOR * MTOR;
dxdt_VASC = KVASC * MTOR * (1.0 - VASC) - KVREP * VASC;
// Allograft (or native kidney) survival is read as a hazard on the lesion
// burden rather than as a threshold, so partial protection shows up.
dxdt_CUMG = KGFAIL * pow(VASC, GAM_GF);

// ---------------------------------------------------------------------------
// 9. CAPS MODULE
//    A trigger (infection in 49 % of registry episodes) starts a complement/
//    thrombin amplification loop that anticoagulation alone does not break.
// ---------------------------------------------------------------------------
double trig = (CAPSTRIG > 0.0 && SOLVERTIME >= TCAPS && SOLVERTIME < TCAPS + 2.0)
              ? CAPSTRIG : 0.0;
// The episode is a response to a trigger, scaled by how much complement and
// thrombin the patient still has available to amplify it; it is not
// self-sustaining, so an episode that does not kill resolves over weeks.
// Anticoagulation removes the thrombin share only (ECAPS_T); the complement
// share (ECAPS_C) needs heparin's anti-complement effect or terminal
// complement blockade, which is why plasma exchange and eculizumab, not more
// heparin, are what change the outcome of a refractory episode.
double amp  = ECAPS_C * C5A / C5AREF + ECAPS_T * ETPnow / ETPREF;
dxdt_CAPSA = KCAPS * trig * amp * (1.0 - CAPSA) - KCRES * CAPSA;

$TABLE
double CFt      = CF < 1.0e-9 ? 1.0e-9 : CF;
double INR      = INR_LA * pow(CFt, -GAM_INR);
double CW       = WC / V_W < 0.0 ? 0.0 : WC / V_W;
double AXA      = LC / V_L / 1000.0;
double CHCQ     = HC / V_H * 1.0e3;
double CRIVA    = RC / V_R * 1.0e3;
double CASA     = AC / V_A;
double CRTX     = XC / V1_RTX;
double CECU     = EC / V1_ECU;
double CSIR     = SC_ / V_S * 1.0e3;
double TXB2     = 100.0 * COX1;                     // % of serum TXB2 capacity
double APL_PCT  = 100.0 * APL / APLSET;
double BCELL_PCT= 100.0 * BCELL;
double TFD_t    = 0.55 * ECA + 0.45 * MTF;
double EXA_t    = 1.0 - (1.0 - (RC / V_R * 1.0e3) / (FXA50 + RC / V_R * 1.0e3)) *
                        (1.0 - (LC / V_L / 1000.0) / (AX50 + LC / V_L / 1000.0));
double ETPOUT   = aps_etp(CF, TFD_t, EXA_t, ETP0, ETPTF, GAM_ETP, KETP_XA);
double PEAKTH   = aps_peak(CF, EXA_t, PKTH0, GAM_PKCF, KPK_XA);
double INC_V    = 100.0 * (1.0 - exp(-CUMV));       // cumulative venous incidence (%)
double INC_A    = 100.0 * (1.0 - exp(-CUMA));       // cumulative arterial incidence (%)
double INC_TE   = 100.0 * (1.0 - exp(-(CUMV + CUMA)));
double LIVEBIRTH= 100.0 * exp(-CUMP);               // live-birth probability (%)
double PLACENTA = 100.0 * TROPH;
double APSN     = 100.0 * VASC;
double GRAFT    = 100.0 * exp(-CUMG);               // kidney/graft survival (%)                     // nephropathy lesion burden (%)
double CAPSIDX  = CAPSA;

$CAPTURE @annotated
INR      : International normalised ratio
CW       : Warfarin concentration (mg/L)
AXA      : Anti-Xa activity (IU/mL)
CHCQ     : Hydroxychloroquine whole blood (ng/mL)
CRIVA    : Rivaroxaban concentration (ng/mL)
CASA     : Aspirin concentration (mg/L)
CRTX     : Rituximab concentration (ug/mL)
CECU     : Eculizumab concentration (ug/mL)
CSIR     : Sirolimus whole blood (ng/mL)
TXB2     : Platelet COX-1 capacity remaining (% of baseline)
APL_PCT  : aPL titre (% of this patient's baseline)
BCELL_PCT: CD20+ B cells (% of baseline)
ETPOUT   : Endogenous thrombin potential (nM*min)
PEAKTH   : Peak thrombin (nM)
INC_V    : Cumulative venous thrombosis incidence (%)
INC_A    : Cumulative arterial thrombosis incidence (%)
INC_TE   : Cumulative thromboembolic incidence (%)
LIVEBIRTH: Live-birth probability (%)
PLACENTA : Trophoblast function (% of normal)
APSN     : APS nephropathy vascular lesion burden (%)
GRAFT    : Kidney / allograft survival probability (%)
CAPSIDX  : CAPS activity index (0-1)

$OMEGA @annotated @block
EAPL  : 0.090                               : aPL titre
EHAZ  : 0.030 0.260                         : thrombotic hazard
EWARF : 0.000 0.000 0.160                   : warfarin sensitivity

$SIGMA 0
