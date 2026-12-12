################################################################################
# Antiphospholipid Syndrome (APS) — QSP model, v2 (2026-12-12)
#
# This file contains the mrgsolve model code ONLY.  It is loaded with
#
#     mod <- mread(model = "aps", file = "aps_mrgsolve_model.R", project = ".")
#
# (mread()'s second positional argument is the PROJECT DIRECTORY; passing the
#  file there was the v1 bug that kept the Shiny app from ever starting).
#
# Every scenario, analysis and README number lives in `aps_sim.R`, which is the
# single source of the numbers quoted in README.md and in the validation report.
# `aps_validation.R` runs the check suite.
#
# ── Time unit: DAYS.  All PK rate constants are expressed per day. ────────────
#
# 38 compartments
#   PK (14)  warfarin gut/central, enoxaparin SC/central, HCQ gut/central,
#            rivaroxaban gut/central, aspirin central, rituximab central/
#            peripheral, eculizumab central, sirolimus gut/central
#   Coagulation (4)  FII, FVII, FX, protein C  (fractional activity, 1 = normal)
#   Immune (7)  CD20+ memory B, short-lived plasmablasts, long-lived plasma
#            cells, aPL IgG titre, C5a, NET/neutrophil activation, endothelial
#            tissue factor
#   Platelets (3)  activation index, COX-1 active fraction, platelet count
#   Organ (4)  mTOR, APS-nephropathy lesion, GFR, microthrombosis index
#   Inflammation (1)  CAPS cytokine index
#   Hazards (3)  cumulative venous, arterial, major-bleeding hazard
#   Obstetric (2)  placental function, cumulative fetal-loss hazard
#
# ── Design principles fixed in v2 ────────────────────────────────────────────
# 1. ONE time unit.  v1 mixed /hour PK with /day disease rates on an hour grid,
#    so every disease process ran 24x too fast.
# 2. The untreated triple-positive patient is an exact fixed point of the
#    signalling core (aPL, B cells, C5a, NETs, TF, platelets, factors, platelet
#    count, mTOR).  Setting aPL drive to zero moves the same system to the
#    healthy reference state (every node = 1).  Only the deliberate
#    accumulators (cumulative hazards, nephropathy lesion, GFR) move with time.
# 3. Clinical events are HAZARDS, not state variables.  dH/dt = h(t) and
#    P(event by t) = 1 - exp(-H).  This is what lets the model be compared with
#    trial event rates per 100 patient-years instead of with an index.
# 4. Drugs are given as DOSE EVENTS into real compartments.  v1 had rituximab
#    and eculizumab switched "on" with no dose reaching any compartment, and
#    eculizumab re-used the rituximab peripheral compartment, so both drugs did
#    exactly nothing.
#
# ── The two structural claims the model is built to test ─────────────────────
# A. TRAPS vs RAPS.  Rivaroxaban inhibits FXa only, with a 9-h half-life, so
#    protection oscillates over the dosing interval; warfarin lowers FII and FX
#    together and holds them flat.  Because the thrombotic hazard is convex in
#    residual thrombin generation, a fluctuating exposure carries a higher mean
#    hazard than its own time-average (Jensen).  Peak-sampled ETP (RAPS
#    endpoint) therefore looks non-inferior while clinical events (TRAPS) do
#    not.  Nothing in the event equations was fitted to TRAPS.
# B. CAPS as a loss of stability.  C5a and NET/neutrophil activation form a
#    positive loop with gain g = a2*b2.  In stable APS g < 1 and the loop damps;
#    a trigger (infection) raises b2, and when g >= 1 the fixed point is lost
#    and the model runs away — catastrophic APS is then a bifurcation, not a
#    larger number.  The critical trigger strength is computable in closed form.
#
# ── Calibration anchors (all PMIDs verified in aps_references.md) ─────────────
#   Khamashta 1995 NEJM 7700285   recurrence 0.19/patient-yr off anticoagulation
#   Pengo 2011 (triple positivity), Pengo 2018 Blood 30002145  TRAPS
#   Cohen 2016 Lancet Haematol 27570089  RAPS (peak ETP endpoint)
#   Crowther 2003 NEJM 12930926 / Finazzi 2005 JTH 16102040  high- vs standard-
#     intensity warfarin: no benefit, more bleeding
#   Erkan 2007 Arthritis Rheum 17665430  APLASA (aspirin primary prophylaxis)
#   Rai 1997 BMJ 9022487  aspirin+heparin 71% vs aspirin 42% live birth
#   Girardi 2004 Nat Med 15489858  heparin prevents fetal loss by inhibiting
#     complement, not by anticoagulation
#   Erkan 2013 Arthritis Rheum 23740368  RITAPS: rituximab does not lower aPL
#   Canaud 2014 NEJM 25054716  mTOR in APS vasculopathy (sirolimus)
#   Cervera 2009 / CAPS Registry  CAPS mortality ~37%, triple therapy better
################################################################################

$PROB APS QSP model v2 — 39 compartments, time in days

// Solver settings.  The default tolerance (1e-8) leaves ~1e-4 of drift in the
// platelet-activation index over a ten-year untreated run; that residual is
// integrator noise, not a moving fixed point, and falls to 2e-10 when
// atol/rtol are tightened to 3e-10 (validation check S3b runs exactly that
// comparison).  The default is kept here because tightening it makes the
// fine-grid PK runs an order of magnitude slower for no change in any result.
$SET atol = 1e-8, rtol = 1e-8, maxsteps = 50000

$PARAM @annotated
// ---------------- disease drive ------------------------------------------
APLDRV   : 1.0  : pathogenicity of a unit aPL titre (1 = triple positive, 0.45 = single positive, 0 = non-pathogenic carrier)
aPL_base : 80.0 : baseline aPL IgG titre (GPL-U)
LA_titre : 1.0  : lupus anticoagulant strength (0-1.5), INR assay interference

// ---------------- aPL / B cell compartment --------------------------------
kapl_deg : 0.033 : aPL IgG elimination rate (1/day, t1/2 21 d)
kapl_sl  : 0.396 : aPL produced per unit short-lived plasmablast (GPL-U/day; 15% of baseline titre)
kapl_ll  : 2.244 : aPL produced per unit long-lived plasma cell (GPL-U/day; 85% of baseline titre, CD20-negative and therefore rituximab-resistant)
kb_in    : 0.030 : memory B-cell influx (1/day)
kb_prol  : 0.020 : aPL-driven autoreactive B-cell proliferation (1/day)
kb_out   : 0.050 : memory B-cell turnover (1/day)
kdiff    : 0.200 : B cell to plasmablast differentiation (1/day)
ksl_out  : 0.200 : plasmablast death (1/day, t1/2 3.5 d)
kll_in   : 0.00038 : long-lived plasma-cell recruitment (1/day)
kll_out  : 0.00038 : long-lived plasma-cell loss (1/day, t1/2 5 years)

// ---------------- complement / neutrophil loop ----------------------------
kc5a_out : 12.0 : C5a elimination (1/day, t1/2 1.4 h)
C5a_cap  : 12.0 : ceiling on C5a generation (finite C5 pool)
a1_c5a   : 0.90 : aPL drive on C5a generation
a2_c5a   : 0.40 : NET drive on C5a generation
knet_out : 2.00 : NET/neutrophil activation decay (1/day)
b1_net   : 0.80 : aPL drive on neutrophil activation
b2_net   : 0.50 : C5a drive on neutrophil activation (loop gain = a2_c5a*b2_net)
trig_net : 0.00 : infection/trigger increment to b2_net (CAPS bifurcation knob)
b3_net   : 2.00 : microthrombosis feedback on neutrophil activation (the CAPS loop)

// ---------------- endothelial tissue factor -------------------------------
ktf_out  : 1.40 : endothelial TF turnover (1/day, t1/2 12 h)
t1_tf    : 0.60 : aPL drive on TF
t2_tf    : 0.50 : C5a drive on TF
t3_tf    : 0.30 : NET drive on TF

// ---------------- platelets -----------------------------------------------
kplt_out : 4.00 : platelet activation index turnover (1/day)
p1_plt   : 0.70 : aPL drive on platelet activation (COX-1 dependent)
p2_plt   : 0.25 : C5a drive on platelet activation
kcox_new : 0.10 : platelet renewal, recovery of COX-1 (1/day)
kacet    : 90.0 : aspirin acetylation of platelet COX-1 (L/mg/day)
kpc_in   : 25.0 : platelet production (10^9/L/day)
kpc_out  : 0.10 : platelet senescence (1/day)
kpc_clr  : 0.04 : aPL-mediated platelet clearance (1/day per unit drive)

// ---------------- vitamin K dependent factors -----------------------------
kdeg_II  : 0.277 : prothrombin elimination (1/day, t1/2 60 h)
kdeg_VII : 2.770 : factor VII elimination (1/day, t1/2 6 h)
kdeg_X   : 0.416 : factor X elimination (1/day, t1/2 40 h)
kdeg_PC  : 2.080 : protein C elimination (1/day, t1/2 8 h)
PC_aPL   : 0.25 : acquired APC resistance in APS (fractional loss of PC effect)

// ---------------- thrombin generation (ETP) exponents ---------------------
// The laboratory ETP (what RAPS measured in plasma) and the two vascular beds
// are NOT the same function of the same factors.  In the stasis-driven venous
// bed the amplification loop is factor-Xa limited; on a ruptured plaque the
// burst happens on an activated platelet surface, so prothrombin availability
// and platelet activation dominate and local FXa inhibition buys much less.
// This is what makes rivaroxaban fail arterially in TRAPS and Ordi-Ros while
// still preventing venous events.
q_tf     : 0.25 : TF exponent in the laboratory ETP
q_II     : 0.90 : prothrombin exponent in the laboratory ETP
q_X      : 0.50 : factor X / anti-Xa exponent in the laboratory ETP
q_plt    : 0.15 : platelet exponent in the laboratory ETP
q_pc     : 0.40 : protein C exponent in the laboratory ETP
qv_II    : 0.45 : prothrombin exponent, venous bed
qv_X     : 1.35 : factor Xa exponent, venous bed (stasis: Xa-limited)
qv_plt   : 0.05 : platelet exponent, venous bed
qa_II    : 1.30 : prothrombin exponent, arterial bed
qa_X     : 0.12 : factor Xa exponent, arterial bed (burst on the platelet surface)
qa_plt   : 0.55 : platelet exponent, arterial bed
p3_plt   : 0.45 : thrombin (PAR-1) feedback on platelet activation

// ---------------- event hazards -------------------------------------------
hv_bg    : 0.0020 : background venous event rate without aPL (1/patient-year)
hv_aps   : 0.1025 : aPL-attributable venous initiation rate (1/patient-year)
ha_bg    : 0.0010 : background arterial event rate without aPL (1/patient-year)
ha_aps   : 0.0845 : aPL-attributable arterial initiation rate (1/patient-year)
n_etp    : 1.50 : hazard exponent on relative ETP
n_plt    : 1.00 : arterial hazard exponent on platelet activation
hb_base  : 0.0045 : background major-bleeding rate (1/patient-year)
hb_inr   : 0.0048 : warfarin bleeding coefficient (per INR unit^2 per year)
hb_xa    : 0.0170 : anti-Xa bleeding coefficient (per unit inhibition per year)
hb_asa   : 0.0035 : aspirin bleeding increment (1/patient-year)

// ---------------- APS nephropathy / mTOR ----------------------------------
kmtor_out : 0.50 : mTOR signal turnover (1/day)
m1_mtor   : 0.70 : aPL drive on endothelial mTOR
m2_mtor   : 0.40 : TF/injury drive on endothelial mTOR
kles      : 0.0020 : vascular lesion formation (1/day per unit mTOR excess)
krep      : 0.0010 : lesion repair (1/day)
kgfr      : 0.00009 : GFR loss per unit lesion (fraction of current GFR/day)
GFR0      : 95.0 : baseline GFR (mL/min/1.73m2)

// ---------------- microthrombosis / CAPS ----------------------------------
kcons_plt : 0.030 : platelet consumption per unit microthrombosis (1/day)
kaki_on   : 0.60 : acute kidney injury onset per unit microthrombotic excess (1/day)
kaki_off  : 0.08 : recovery from acute kidney injury (1/day)
K_aki     : 4.00 : microthrombotic excess giving half-maximal acute injury
kmort_caps : 0.0007 : CAPS death hazard per unit severity (1/day)
kthr_form : 0.50 : microthrombus formation rate (1/day)
kthr_off : 0.50 : fibrinolytic clearance of microthrombi (1/day)
Mmax_thr : 8.00 : maximum microthrombotic burden (relative)
K_thr    : 8.00 : injury signal at half-maximal microthrombus formation
h_thr    : 4.00 : cooperativity of microthrombus formation (sets the CAPS threshold)
etp_floor : 0.30 : share of microthrombus formation that anticoagulation cannot remove
kinf_on  : 0.80 : cytokine generation from microthrombosis + NETs (1/day)
kinf_off : 0.60 : cytokine clearance (1/day)
kpex     : 0.00 : plasma exchange aPL removal rate (1/day; 0.35 when running)
ster_eff : 0.00 : corticosteroid damping of cytokine generation (0-0.8)

// ---------------- obstetric -----------------------------------------------
kplac_rec : 0.040 : placental functional recovery (1/day)
kplac_inj : 0.0370 : complement-mediated trophoblast injury (1/day per unit C5a x drive)
hep_plac  : 0.70 : maximum heparin inhibition of placental complement (fraction)
EC50_hepc : 0.030 : anti-Xa (IU/mL) for half-maximal placental complement inhibition
asa_plac  : 0.18 : aspirin-driven increase in placental perfusion/recovery (fraction)
kfetal    : 0.00765 : fetal loss hazard coefficient (1/day)
preg      : 0.0  : pregnancy switch (1 = gestation running, 0 = not pregnant)

// ---------------- WARFARIN PK/PD ------------------------------------------
ka_warf  : 26.4 : warfarin absorption (1/day)
CL_warf  : 4.80 : warfarin clearance (L/day)
V_warf   : 10.0 : warfarin volume (L)
IC50_wf  : 0.70 : warfarin conc for 50% inhibition of factor synthesis (mg/L)
Imax_wf  : 1.00 : maximum inhibition of vitamin-K-dependent synthesis
hill_wf  : 1.60 : warfarin PD Hill coefficient
inr_gam  : 0.873 : exponent converting factor activity to INR
w_VII    : 0.40 : FVII weight in the prothrombin-time composite
w_X      : 0.35 : FX weight in the prothrombin-time composite
w_II     : 0.25 : FII weight in the prothrombin-time composite
la_int   : 0.15 : LA interference, fractional INR overestimate per unit LA

// ---------------- ENOXAPARIN PK -------------------------------------------
ka_lmwh  : 7.20 : enoxaparin SC absorption (1/day)
CL_lmwh  : 17.8 : enoxaparin clearance (L/day)
V_lmwh   : 5.00 : enoxaparin volume (L)
IU_mg    : 100.0 : anti-Xa IU per mg enoxaparin
EC50_hep : 0.42 : anti-Xa (IU/mL) for 50% FXa inhibition
hep_IIa  : 0.30 : fraction of heparin effect that is direct anti-IIa

// ---------------- HYDROXYCHLOROQUINE PK/PD --------------------------------
ka_hcq   : 7.20 : HCQ absorption (1/day)
CL_hcq   : 380.0 : HCQ apparent clearance (L/day)
V_hcq    : 24700.0 : HCQ apparent volume (L, t1/2 45 d)
EC50_hcq : 600.0 : HCQ blood conc for half effect (ng/mL)
Emax_hcq_d : 0.40 : maximum reduction of aPL pathogenic drive (annexin A5 shield)
Emax_hcq_p : 0.35 : maximum reduction of plasmablast aPL production

// ---------------- RIVAROXABAN PK/PD ---------------------------------------
ka_riva  : 36.0 : rivaroxaban absorption (1/day)
CL_riva  : 150.0 : rivaroxaban apparent clearance (L/day)
V_riva   : 81.0 : rivaroxaban apparent volume (L, t1/2 9 h)
IC50_riva : 110.0 : rivaroxaban conc for 50% FXa inhibition in ETP (ng/mL)
Imax_riva : 0.95 : maximum FXa inhibition

// ---------------- ASPIRIN PK ----------------------------------------------
CL_asa   : 840.0 : aspirin (ASA) clearance (L/day, t1/2 ~20 min)
V_asa    : 12.0 : aspirin volume (L)

// ---------------- RITUXIMAB PK/PD -----------------------------------------
CL_rtx   : 0.26 : rituximab clearance (L/day)
V1_rtx   : 3.20 : rituximab central volume (L)
V2_rtx   : 2.70 : rituximab peripheral volume (L)
Q_rtx    : 0.30 : rituximab intercompartmental clearance (L/day)
kkill_rtx : 0.35 : B-cell killing rate at saturating rituximab (1/day)
EC50_rtx : 1.00 : rituximab conc for half-maximal B-cell killing (ug/mL)

// ---------------- ECULIZUMAB PK/PD ----------------------------------------
CL_ecu   : 0.31 : eculizumab clearance (L/day)
V_ecu    : 7.70 : eculizumab volume (L)
IC50_ecu : 25.0 : eculizumab conc for 50% C5 blockade (ug/mL)
Imax_ecu : 0.98 : maximum C5 blockade

// ---------------- SIROLIMUS PK/PD -----------------------------------------
ka_siro  : 12.0 : sirolimus absorption (1/day)
CL_siro  : 200.0 : sirolimus apparent clearance (L/day)
V_siro   : 1700.0 : sirolimus apparent volume (L, t1/2 60 h)
IC50_sir : 6.00 : sirolimus whole-blood conc for 50% mTOR inhibition (ng/mL)
Imax_sir : 0.90 : maximum mTOR inhibition

$CMT @annotated
WARF_GUT : warfarin gut (mg)
WARF_CEN : warfarin central (mg)
LMWH_SC  : enoxaparin SC depot (mg)
LMWH_CEN : enoxaparin central (mg)
HCQ_GUT  : hydroxychloroquine gut (mg)
HCQ_CEN  : hydroxychloroquine central (mg)
RIVA_GUT : rivaroxaban gut (mg)
RIVA_CEN : rivaroxaban central (mg)
ASA_CEN  : acetylsalicylic acid central (mg)
RTX_CEN  : rituximab central (mg)
RTX_PER  : rituximab peripheral (mg)
ECU_CEN  : eculizumab central (mg)
SIRO_GUT : sirolimus gut (mg)
SIRO_CEN : sirolimus central (mg)
FII      : prothrombin activity (fraction of normal)
FVII     : factor VII activity (fraction of normal)
FX       : factor X activity (fraction of normal)
PROTC    : protein C activity (fraction of normal)
BMEM     : CD20+ autoreactive memory B cells (relative)
SLPB     : short-lived plasmablasts (relative)
LLPC     : long-lived plasma cells (relative)
APL      : aPL IgG titre (GPL-U)
C5A      : complement C5a (relative to healthy)
NETS     : neutrophil activation / NETs (relative to healthy)
ECTF     : endothelial + monocyte tissue factor (relative to healthy)
PLTACT   : platelet activation index (relative to healthy)
COX1     : platelet COX-1 active fraction
PLTCT    : platelet count (10^9/L)
MTOR     : endothelial mTORC1 signal (relative to healthy)
LESION   : APS nephropathy vascular lesion burden (0-1)
GFR      : chronic GFR, nephropathy only (mL/min/1.73m2)
AKI      : acute kidney injury, fraction of GFR lost acutely (0-1)
MICROTHR : microthrombosis index (relative)
INFLAM   : CAPS cytokine index (relative)
HVEN     : cumulative venous thrombosis hazard
HART     : cumulative arterial thrombosis hazard
HBLEED   : cumulative major bleeding hazard
HCAPS    : cumulative CAPS death hazard
PLAC     : placental function (0-1)
HFETAL   : cumulative fetal loss hazard

$GLOBAL
double _pow_safe(double x, double p) { return pow(x < 1e-9 ? 1e-9 : x, p); }

// Fixed point of the C5a <-> neutrophil loop:
//   n = b1*A + b2*c ,  drive = a1*A + a2*n ,  c = drive/(1 + drive/cap)
// Returns the C5a excess c.  Saturation of C5a generation means there is no
// closed form, so the loop is iterated to convergence.
// Two coupled loops: C5a <-> neutrophil activation, and neutrophil activation
// <-> microthrombosis (cooperative, which is what makes CAPS a switch).  The
// pair is iterated from the quiescent corner, so the LOW state is returned.
// want = 1 returns the C5a excess, want = 2 the microthrombotic excess.
double _aps_fixed(double A, double a1, double a2, double b1, double b2,
                  double b3, double cap, double kform, double koff,
                  double Mmax, double K, double hh, int want) {
  double c = 0.0;
  double m = 0.0;
  double n = 0.0;
  double dr = 0.0;
  double x = 0.0;
  double f = 0.0;
  int itn = 0;
  while (itn < 8000) {
    n  = b1*A + b2*c + b3*m;
    dr = a1*A + a2*n;
    if (dr < 0.0) dr = 0.0;
    dr = dr / (1.0 + dr/cap);
    c  = c + 0.02*(dr - c);
    x  = n + 0.5*c;
    if (x < 0.0) x = 0.0;
    f  = kform * Mmax * pow(x, hh) / (pow(K, hh) + pow(x, hh));
    m  = m + 0.02*(f/koff - m);
    itn = itn + 1;
  }
  return (want == 1) ? c : m;
}
// reference (untreated) state, recomputed per individual in $MAIN
double ETP_REF;
double ETPV_REF;
double ETPA_REF;
double PLT_REF;
double C5A_REF;
double NET_REF;
double TF_REF;
double NET_BASE;
double MIC_BASE;

$MAIN
// ---- initial conditions: the untreated triple-positive fixed point --------
// The C5a <-> neutrophil loop is solved to its fixed point by iteration (the
// generation term saturates, so there is no closed form):
//     n = b1*A + b2*c ,  drive = a1*A + a2*n ,  c = drive/(1 + drive/C5a_cap)
// The same iteration is run with APLDRV = 1 to obtain the REFERENCE untreated
// triple-positive state that normalises the event hazards.
double A0   = APLDRV;
// Initial conditions are ALWAYS the pre-trigger (stable) state: a patient does
// not start a simulation already in the catastrophic state, they are driven
// into it.  The trigger enters the dynamics in $ODE, not here.
double b2e0 = b2_net;

double c0 = _aps_fixed(A0, a1_c5a, a2_c5a, b1_net, b2e0, b3_net, C5a_cap,
                       kthr_form, kthr_off, Mmax_thr, K_thr, h_thr, 1);
double m0 = _aps_fixed(A0, a1_c5a, a2_c5a, b1_net, b2e0, b3_net, C5a_cap,
                       kthr_form, kthr_off, Mmax_thr, K_thr, h_thr, 2);
double n0 = b1_net*A0 + b2e0*c0 + b3_net*m0;
double tf0  = 1.0 + t1_tf*A0 + t2_tf*c0 + t3_tf*n0;
double plt0 = 1.0 + p1_plt*A0 + p2_plt*c0;
double etp0 = 1.0;
for (int itq = 0; itq < 200; itq = itq + 1) {
  etp0 = _pow_safe(tf0, q_tf) * _pow_safe(plt0, q_plt) / _pow_safe(1.0 - PC_aPL*A0, q_pc);
  plt0 = 1.0 + p1_plt*A0 + p2_plt*c0 + p3_plt*(etp0 - 1.0 > 0.0 ? etp0 - 1.0 : 0.0);
}

double cR = _aps_fixed(1.0, a1_c5a, a2_c5a, b1_net, b2_net, b3_net, C5a_cap,
                       kthr_form, kthr_off, Mmax_thr, K_thr, h_thr, 1);
double mR = _aps_fixed(1.0, a1_c5a, a2_c5a, b1_net, b2_net, b3_net, C5a_cap,
                       kthr_form, kthr_off, Mmax_thr, K_thr, h_thr, 2);
double nR = b1_net + b2_net*cR + b3_net*mR;
double tfR  = 1.0 + t1_tf + t2_tf*cR + t3_tf*nR;
// platelet activation and ETP are mutually dependent through PAR-1: iterate
double pltR = 1.0 + p1_plt + p2_plt*cR;
double etpR = 1.0;
for (int itp = 0; itp < 200; itp = itp + 1) {
  etpR = _pow_safe(tfR, q_tf) * _pow_safe(pltR, q_plt) / _pow_safe(1.0 - PC_aPL, q_pc);
  pltR = 1.0 + p1_plt + p2_plt*cR + p3_plt*(etpR - 1.0 > 0.0 ? etpR - 1.0 : 0.0);
}

FII_0 = 1.0; FVII_0 = 1.0; FX_0 = 1.0; PROTC_0 = 1.0;
BMEM_0 = 1.0; SLPB_0 = 1.0; LLPC_0 = 1.0;
APL_0  = aPL_base;   // titre is the same; APLDRV sets how pathogenic it is
C5A_0  = 1.0 + c0;
NETS_0 = 1.0 + n0;
ECTF_0 = tf0;
PLTACT_0 = plt0;
COX1_0 = 1.0;
PLTCT_0 = kpc_in / (kpc_out + kpc_clr*A0);
MTOR_0 = 1.0 + m1_mtor*A0 + m2_mtor*(tf0 - 1.0);
LESION_0 = 0.0;
GFR_0 = GFR0; AKI_0 = 0.0;
MICROTHR_0 = 1.0 + m0;
INFLAM_0 = 1.0;
HVEN_0 = 0.0; HART_0 = 0.0; HBLEED_0 = 0.0; HCAPS_0 = 0.0;
PLAC_0 = 1.0; HFETAL_0 = 0.0;

// this individual's own untreated baseline (CAPS severity is measured as the
// excess over it, so a stable APS patient carries no CAPS hazard)
NET_BASE = 1.0 + n0;
MIC_BASE = 1.0 + m0;

// Reference state = UNTREATED TRIPLE-POSITIVE patient (APLDRV = 1, no
// trigger), independent of this individual's own drive, so that a patient with
// weaker aPL (or none) carries a proportionally lower hazard.
C5A_REF = 1.0 + cR;
NET_REF = 1.0 + nR;
TF_REF = tfR;
PLT_REF = pltR;
ETP_REF = _pow_safe(tfR, q_tf) * _pow_safe(pltR, q_plt)
          / _pow_safe(1.0 - PC_aPL, q_pc);
ETPV_REF = _pow_safe(tfR, q_tf) * _pow_safe(pltR, qv_plt) / _pow_safe(1.0 - PC_aPL, q_pc);
ETPA_REF = _pow_safe(tfR, q_tf) * _pow_safe(pltR, qa_plt) / _pow_safe(1.0 - PC_aPL, q_pc);

$ODE
// ======================= PHARMACOKINETICS ==================================
double Cwarf = WARF_CEN / V_warf;                       // mg/L
double Clmwh = LMWH_CEN * IU_mg / (V_lmwh * 1000.0);    // anti-Xa IU/mL
double Chcq  = HCQ_CEN  / V_hcq  * 1e6 / 1000.0;        // ng/mL
double Criva = RIVA_CEN / V_riva * 1e6 / 1000.0;        // ng/mL
double Casa  = ASA_CEN  / V_asa;                        // mg/L
double Crtx  = RTX_CEN  / V1_rtx;                       // mg/L = ug/mL
double Cecu  = ECU_CEN  / V_ecu;                        // ug/mL
double Csiro = SIRO_CEN / V_siro * 1e6 / 1000.0;        // ng/mL

dxdt_WARF_GUT = -ka_warf * WARF_GUT;
dxdt_WARF_CEN =  ka_warf * WARF_GUT - (CL_warf/V_warf) * WARF_CEN;
dxdt_LMWH_SC  = -ka_lmwh * LMWH_SC;
dxdt_LMWH_CEN =  ka_lmwh * LMWH_SC - (CL_lmwh/V_lmwh) * LMWH_CEN;
dxdt_HCQ_GUT  = -ka_hcq * HCQ_GUT;
dxdt_HCQ_CEN  =  ka_hcq * HCQ_GUT - (CL_hcq/V_hcq) * HCQ_CEN;
dxdt_RIVA_GUT = -ka_riva * RIVA_GUT;
dxdt_RIVA_CEN =  ka_riva * RIVA_GUT - (CL_riva/V_riva) * RIVA_CEN;
dxdt_ASA_CEN  = -(CL_asa/V_asa) * ASA_CEN;
dxdt_RTX_CEN  = -(CL_rtx/V1_rtx)*RTX_CEN - (Q_rtx/V1_rtx)*RTX_CEN + (Q_rtx/V2_rtx)*RTX_PER;
dxdt_RTX_PER  =  (Q_rtx/V1_rtx)*RTX_CEN - (Q_rtx/V2_rtx)*RTX_PER;
dxdt_ECU_CEN  = -(CL_ecu/V_ecu) * ECU_CEN;
dxdt_SIRO_GUT = -ka_siro * SIRO_GUT;
dxdt_SIRO_CEN =  ka_siro * SIRO_GUT - (CL_siro/V_siro) * SIRO_CEN;

// ======================= DRUG EFFECTS ======================================
double E_warf = Imax_wf * _pow_safe(Cwarf, hill_wf) /
                (_pow_safe(IC50_wf, hill_wf) + _pow_safe(Cwarf, hill_wf));
double E_hepX = Clmwh / (EC50_hep + Clmwh);              // anti-Xa
double E_riva = Imax_riva * Criva / (IC50_riva + Criva); // anti-Xa
double E_hcqD = Emax_hcq_d * Chcq / (EC50_hcq + Chcq);   // aPL drive
double E_hcqP = Emax_hcq_p * Chcq / (EC50_hcq + Chcq);   // aPL production
double E_rtx  = kkill_rtx * Crtx / (EC50_rtx + Crtx);
double E_ecu  = Imax_ecu * Cecu / (IC50_ecu + Cecu);
double E_sir  = Imax_sir * Csiro / (IC50_sir + Csiro);

// aPL pathogenic drive actually seen by the endothelium.  HCQ does not only
// lower the titre: it restores the annexin A5 anticoagulant shield, so it
// lowers the drive per unit titre as well (Rand 2008, 2010).
double Atit = APL / aPL_base;                       // titre, relative to baseline
double A    = Atit * APLDRV * (1.0 - E_hcqD);       // pathogenic drive seen by vessel wall

// ======================= COAGULATION FACTORS ===============================
dxdt_FII  = kdeg_II  * (1.0 - E_warf) - kdeg_II  * FII;
dxdt_FVII = kdeg_VII * (1.0 - E_warf) - kdeg_VII * FVII;
dxdt_FX   = kdeg_X   * (1.0 - E_warf) - kdeg_X   * FX;
dxdt_PROTC= kdeg_PC  * (1.0 - E_warf) - kdeg_PC  * PROTC;

// ======================= B CELLS / aPL =====================================
dxdt_BMEM = kb_in + kb_prol*Atit*BMEM - kb_out*BMEM - E_rtx*BMEM;
// plasmablasts are CD20-negative: rituximab removes their precursor, not them
dxdt_SLPB = kdiff*BMEM*(1.0 - E_hcqP) - ksl_out*SLPB;
dxdt_LLPC = kll_in*SLPB - kll_out*LLPC;
dxdt_APL  = kapl_sl*SLPB + kapl_ll*LLPC - kapl_deg*APL - kpex*APL;

// ======================= COMPLEMENT / NEUTROPHIL LOOP ======================
double b2e = b2_net + trig_net;
double c5a_drive = a1_c5a*A + a2_c5a*(NETS-1.0);
if (c5a_drive < 0.0) c5a_drive = 0.0;
// finite C5 pool: generation saturates, so a runaway loop settles on a high
// state instead of diverging
double c5a_sat = c5a_drive / (1.0 + c5a_drive/C5a_cap);
dxdt_C5A  = kc5a_out*(1.0 + c5a_sat)*(1.0 - E_ecu) - kc5a_out*C5A;
double net_drive = (b1_net*A + b2e*(C5A-1.0) + b3_net*(MICROTHR-1.0))*(1.0 - ster_eff);
if (net_drive < 0.0) net_drive = 0.0;
dxdt_NETS = knet_out*(1.0 + net_drive) - knet_out*NETS;

// ======================= ENDOTHELIUM / PLATELETS ===========================
dxdt_ECTF = ktf_out*(1.0 + t1_tf*A + t2_tf*(C5A-1.0) + t3_tf*(NETS-1.0))
            - ktf_out*ECTF;
// thrombin activates platelets through PAR-1/PAR-4, so lowering prothrombin
// lowers platelet activation as well; inhibiting factor Xa does so much less
dxdt_PLTACT = kplt_out*(1.0 + p1_plt*A*COX1 + p2_plt*(C5A-1.0)
                        + p3_plt*(ETP - 1.0 > 0.0 ? ETP - 1.0 : 0.0))
              - kplt_out*PLTACT;
dxdt_COX1   = kcox_new*(1.0 - COX1) - kacet*Casa*COX1;
double mthr_exc = (MICROTHR > MIC_BASE) ? (MICROTHR - MIC_BASE) : 0.0;
dxdt_PLTCT  = kpc_in - (kpc_out + kpc_clr*A + kcons_plt*mthr_exc)*PLTCT;

// ======================= THROMBIN GENERATION (ETP) =========================
double FXeff  = FX * (1.0 - E_riva) * (1.0 - E_hepX);
double PCeff  = PROTC * (1.0 - PC_aPL*A);
double IIaeff = FII * (1.0 - hep_IIa*E_hepX);
double ETP = _pow_safe(ECTF, q_tf) * _pow_safe(IIaeff, q_II) * _pow_safe(FXeff, q_X)
           * _pow_safe(PLTACT, q_plt) / _pow_safe(PCeff, q_pc);
// bed-specific propagation
double ETPv = _pow_safe(ECTF, q_tf) * _pow_safe(IIaeff, qv_II) * _pow_safe(FXeff, qv_X)
            * _pow_safe(PLTACT, qv_plt) / _pow_safe(PCeff, q_pc);
double ETPa = _pow_safe(ECTF, q_tf) * _pow_safe(IIaeff, qa_II) * _pow_safe(FXeff, qa_X)
            * _pow_safe(PLTACT, qa_plt) / _pow_safe(PCeff, q_pc);

// ======================= EVENT HAZARDS (per day) ===========================
// Reference state = untreated triple-positive patient (ETP_ref, PLT_ref)
// Thrombosis is written as INITIATION x PROPAGATION.
//   initiation  = vessel-wall/complement drive (endothelial-monocyte TF),
//                 normalised to 0 in a person without pathogenic aPL and to 1
//                 in the untreated triple-positive patient.  Anticoagulants do
//                 not touch it; HCQ, rituximab, eculizumab and plasma exchange
//                 do.
//   propagation = relative thrombin generation (ETP), which is what warfarin,
//                 rivaroxaban and heparin act on, raised to n_etp.
double initn = (ECTF - 1.0) / (TF_REF - 1.0);
if (initn < 0.0) initn = 0.0;
double hv = ((hv_bg + hv_aps*initn)/365.0) * _pow_safe(ETPv/ETPV_REF, n_etp);
double ha = ((ha_bg + ha_aps*initn)/365.0) * _pow_safe(ETPa/ETPA_REF, n_etp);
dxdt_HVEN = hv;
dxdt_HART = ha;

double INRtrue = _pow_safe(_pow_safe(FVII,w_VII)*_pow_safe(FX,w_X)*_pow_safe(FII,w_II),
                           -inr_gam);
double bleed = hb_base
             + hb_inr*(INRtrue-1.0)*(INRtrue-1.0)
             + hb_xa*(E_riva + E_hepX)
             + hb_asa*(1.0 - COX1);
dxdt_HBLEED = bleed/365.0;
// CAPS death hazard: microthrombotic burden plus the cytokine storm
dxdt_HCAPS = kmort_caps*(mthr_exc + 0.5*((INFLAM-1.0) > 0.0 ? (INFLAM-1.0) : 0.0)
                         + 4.0*AKI);

// ======================= mTOR / NEPHROPATHY ================================
dxdt_MTOR = kmtor_out*(1.0 + m1_mtor*A + m2_mtor*(ECTF-1.0))*(1.0 - E_sir)
            - kmtor_out*MTOR;
double mtor_exc = (MTOR > 1.0) ? (MTOR - 1.0) : 0.0;
dxdt_LESION = kles*mtor_exc*(1.0 - LESION) - krep*LESION;
dxdt_GFR    = -kgfr*LESION*GFR;
// acute, potentially reversible renal failure of the thrombotic storm
double msat = mthr_exc / (K_aki + mthr_exc);
dxdt_AKI    = kaki_on*msat*(1.0 - AKI) - kaki_off*AKI;

// ======================= MICROTHROMBOSIS / CAPS ============================
double injury = (NETS - 1.0) + 0.5*(C5A - 1.0);
if (injury < 0.0) injury = 0.0;
double thr_form = kthr_form * (etp_floor + (1.0-etp_floor)*ETP/ETP_REF) * Mmax_thr
                  * _pow_safe(injury, h_thr) /
                  (_pow_safe(K_thr, h_thr) + _pow_safe(injury, h_thr));
dxdt_MICROTHR = thr_form - kthr_off*(MICROTHR-1.0);
double net_exc = (NETS - NET_BASE > 0.0) ? (NETS - NET_BASE) : 0.0;
dxdt_INFLAM   = kinf_on*(mthr_exc + 0.5*net_exc)*(1.0 - ster_eff)
                - kinf_off*(INFLAM-1.0);

// ======================= OBSTETRIC =========================================
// Heparin protects the placenta by inhibiting complement activation on the
// trophoblast surface, not by anticoagulating the intervillous space
// (Girardi 2004): the effect saturates at prophylactic anti-Xa levels.
double E_hep_c = hep_plac * Clmwh / (EC50_hepc + Clmwh);
double plac_inj = kplac_inj * C5A * A * (1.0 - E_hep_c);
double plac_rec = kplac_rec * (1.0 + asa_plac*(1.0 - COX1));
dxdt_PLAC = preg*(plac_rec*(1.0 - PLAC) - plac_inj*PLAC);
double pdef = 1.0 - PLAC;
dxdt_HFETAL = preg*kfetal*pdef*pdef;

$TABLE
double Cwarf_o = WARF_CEN / V_warf;
double Clmwh_o = LMWH_CEN * IU_mg / (V_lmwh * 1000.0);
double Chcq_o  = HCQ_CEN  / V_hcq  * 1000.0;
double Criva_o = RIVA_CEN / V_riva * 1000.0;
double Crtx_o  = RTX_CEN  / V1_rtx;
double Cecu_o  = ECU_CEN  / V_ecu;
double Csiro_o = SIRO_CEN / V_siro * 1000.0;
double Casa_o  = ASA_CEN  / V_asa;

double Ew  = Imax_wf * _pow_safe(Cwarf_o, hill_wf) /
             (_pow_safe(IC50_wf, hill_wf) + _pow_safe(Cwarf_o, hill_wf));
double EhX = Clmwh_o / (EC50_hep + Clmwh_o);
double ErX = Imax_riva * Criva_o / (IC50_riva + Criva_o);
double EhD = Emax_hcq_d * Chcq_o / (EC50_hcq + Chcq_o);
double Eec = Imax_ecu * Cecu_o / (IC50_ecu + Cecu_o);

double Adrv = (APL / aPL_base) * APLDRV * (1.0 - EhD);
double FXe  = FX * (1.0 - ErX) * (1.0 - EhX);
double PCe  = PROTC * (1.0 - PC_aPL*Adrv);
double IIae = FII * (1.0 - hep_IIa*EhX);
double ETPrel = _pow_safe(ECTF, q_tf) * _pow_safe(IIae, q_II) * _pow_safe(FXe, q_X)
              * _pow_safe(PLTACT, q_plt) / _pow_safe(PCe, q_pc);

double ETPv_rel = _pow_safe(ECTF, q_tf) * _pow_safe(IIae, qv_II) * _pow_safe(FXe, qv_X)
                * _pow_safe(PLTACT, qv_plt) / _pow_safe(PCe, q_pc);
double ETPa_rel = _pow_safe(ECTF, q_tf) * _pow_safe(IIae, qa_II) * _pow_safe(FXe, qa_X)
                * _pow_safe(PLTACT, qa_plt) / _pow_safe(PCe, q_pc);

double INR_true = _pow_safe(_pow_safe(FVII,w_VII)*_pow_safe(FX,w_X)*_pow_safe(FII,w_II),
                            -inr_gam);
double INR_meas = INR_true * (1.0 + la_int*LA_titre);

double P_ven  = 1.0 - exp(-HVEN);
double P_art  = 1.0 - exp(-HART);
double P_thr  = 1.0 - exp(-(HVEN+HART));
double P_bleed= 1.0 - exp(-HBLEED);
double P_loss = 1.0 - exp(-HFETAL);
double P_caps_death = 1.0 - exp(-HCAPS);
double eGFR = GFR * (1.0 - AKI);
double anti_Xa = EhX + ErX;

$CAPTURE
Cwarf_o Clmwh_o Chcq_o Criva_o Crtx_o Cecu_o Csiro_o Casa_o
ETPrel ETPv_rel ETPa_rel INR_true INR_meas anti_Xa Adrv
P_ven P_art P_thr P_bleed P_loss P_caps_death eGFR
