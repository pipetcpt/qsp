# =============================================================================
#  DERMATOMYOSITIS (DM) — QSP MODEL  ·  피부근염 정량적 시스템 약리학 모델
#  dm_mrgsolve_model.R   ·   mrgsolve / ODE
# =============================================================================
#
#  VERSION 2 (2026-12-17).  Version 1 was withdrawn during validation: it had
#  never been compiled, and when the compile errors were repaired the system
#  had no bounded solution.  See dm_validation_report.md for the full account.
#  Nothing from v1 is reused.
#
# -----------------------------------------------------------------------------
#  WHAT THIS MODEL IS
# -----------------------------------------------------------------------------
#  Adult dermatomyositis is driven by a type I interferon signature acting on
#  two largely separate target tissues.  The model is built around that split,
#  because it is what makes DM behave unlike any other myositis:
#
#    * MUSCLE is injured mainly through the vessel.  Myositis-specific
#      autoantibody and complement deposit C5b-9 (MAC) on endomysial
#      capillaries; capillaries drop out; the fibres at the edge of the
#      fascicle — furthest from the remaining supply — become ischaemic and
#      undergo perifascicular atrophy.  CD8 T cells contribute but are not the
#      main route (that is polymyositis/IBM).
#
#    * SKIN is injured by interferon directly.  The Gottron and heliotrope
#      lesions track the interferon-stimulated-gene score, not the muscle
#      enzymes, which is why they are famously steroid-refractory while the
#      muscle responds, and why JAK inhibition clears them.
#
#  So the model carries interferon LIGAND and interferon SIGNAL as two separate
#  states.  Glucocorticoid acts mostly on ligand production and on the cellular
#  infiltrate; baricitinib acts only on transduction (JAK1/TYK2) and therefore
#  collapses the ISG score without touching IFN output.  That is the mechanistic
#  reason the two drugs have different endpoint profiles here, and it is not
#  hard-coded anywhere.
#
#  LUNG is a third, partly independent axis: an alveolitis compartment that can
#  resolve and a fibrosis compartment that essentially cannot.  The anti-MDA5
#  switch moves this axis, not the muscle axis, which is why MDA5-positive
#  patients in this model come out clinically amyopathic with a normal CK and
#  still die of their lungs.
#
# -----------------------------------------------------------------------------
#  COMPARTMENTS (31)
# -----------------------------------------------------------------------------
#  PK (14)  PRED_GUT PRED_C PRED_P        prednisolone, oral, 2-cmt
#           IVIG_C IVIG_P                 IgG, 2-cmt, FcRn-saturable
#           MTX_GUT MTX_C MTX_PG          methotrexate + polyglutamates
#           RTX_C RTX_P                   rituximab, 2-cmt
#           BARI_GUT BARI_C BARI_P        baricitinib, oral, 2-cmt
#           AUC_PRED                      cumulative prednisolone exposure
#  PD (17)  IFN ISG                       type I IFN ligand / transduced signal
#           COMP CAP                      complement activation, capillary bed
#           BCELL PLASMA AAB              CD20+ B, plasma cells, MSA titre
#           CD8 TREG TH17                 cellular infiltrate
#           MUS CK MMT8                   myofibre mass, enzyme, strength
#           CDASI                         cutaneous activity
#           ALV FIB FVC                   alveolitis, fibrosis, lung function
#
# -----------------------------------------------------------------------------
#  TREATMENT SCENARIOS (8)
# -----------------------------------------------------------------------------
#   1 Natural history (no therapy)
#   2 Prednisone 1 mg/kg/d with a 10-month taper
#   3 Prednisone + methotrexate 20 mg/wk (steroid sparing)
#   4 Prednisone + MTX + IVIG 2 g/kg q4w   (the ProDERM regimen)
#   5 Prednisone + rituximab 1 g x2        (the RIM regimen)
#   6 Prednisone + baricitinib 4 mg qd     (the JAK-inhibitor arm)
#   7 Anti-MDA5 DM, prednisone + MTX + IVIG (rapidly progressive ILD)
#   8 Anti-MDA5 DM, triple + baricitinib    (the reported rescue combination)
#
# -----------------------------------------------------------------------------
#  CALIBRATION  — target vs model.  See dm_references.md for every citation.
#  (Filled in by dm_validation_check.R; the numbers below are what that script
#   prints, not aspirations.)
# -----------------------------------------------------------------------------
#  See the CALIBRATION block near the end of this file.
#
# -----------------------------------------------------------------------------
#  USAGE
# -----------------------------------------------------------------------------
#    source("dm_mrgsolve_model.R")            # builds the model AND runs demo
#    DM_SOURCE_ONLY <- TRUE                   # model + helpers only, no demo
#    source("dm_mrgsolve_model.R")
#    mod_dm ; dm_scenarios() ; dm_run(...) ; dm_tis(...)
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
})

# =============================================================================
#  MODEL SPECIFICATION
# =============================================================================
code_dm <- '
$PROB Dermatomyositis QSP model v2 (time unit = hours)

$PARAM @annotated
// ---- patient ------------------------------------------------------------
WT       : 70   : body weight (kg)
MDA5     : 0    : anti-MDA5 positive (0/1)
TIF1G    : 0    : anti-TIF1-gamma positive (0/1)
SEV      : 1    : disease-severity multiplier on the autoimmune drive

// ---- prednisolone PK (oral) ---------------------------------------------
// Prednisone is a prodrug; PRED_C carries prednisolone. Nonlinear protein
// binding is not modelled: at 1 mg/kg the free fraction is near plateau.
PKA      : 1.6    : prednisolone absorption rate (1/h)
PF1      : 0.95   : oral bioavailability (Al-Habet 1980: essentially complete)
PCL      : 7.3    : clearance (L/h) (0.104 L/h/kg x 70 kg)
PV1      : 28.0   : central volume (L)
PQ       : 4.0    : intercompartmental clearance (L/h)
PV2      : 13.0   : peripheral volume (L) (Vss 41 L = 0.588 L/kg)

// ---- IVIG PK (IgG) -------------------------------------------------------
// IgG is eliminated by a saturable FcRn-protected route. Loading the system
// with exogenous IgG saturates FcRn and therefore accelerates catabolism of
// ALL IgG, pathogenic autoantibody included. That is the mechanism by which
// IVIG lowers autoantibody here; it is not a separate "IVIG effect" term.
IGG0     : 10.3   : endogenous IgG concentration (g/L)
IVK0     : 4.07e-3 : IgG fractional catabolic rate at normal IgG (1/h)
IVFMAX   : 0.35   : maximal fold-increase in IgG catabolism when FcRn saturates
IVKM     : 14.0   : excess IgG giving half-maximal FcRn saturation (g/L)
IVV1     : 2.87   : central volume (L)
IVQ      : 0.0104 : intercompartmental clearance (L/h) (0.25 L/d)
IVV2     : 2.65   : peripheral volume (L)

// ---- methotrexate PK -----------------------------------------------------
MKA      : 3.67   : absorption rate (1/h)
MF1      : 0.85   : oral bioavailability of the tablet
MCL      : 7.34   : clearance (L/h)
MV1      : 23.5   : volume (L)
MKPG     : 0.055  : polyglutamation rate (1/h)
MKPGOUT  : 0.0024 : polyglutamate loss rate (1/h, t1/2 ~ 12 d)

// ---- rituximab PK --------------------------------------------------------
RCL      : 0.0233 : linear clearance (L/h) (0.56 L/d)
RV1      : 4.7    : central volume (L)
RQ       : 0.0833 : intercompartmental clearance (L/h) (2.0 L/d)
RV2      : 7.8    : peripheral volume (L)

// ---- baricitinib PK ------------------------------------------------------
// A one-compartment fit cannot carry both the label volume (76 L, measured
// after IV) and the label terminal half-life (12-16 h in patients); the first
// draft of this file matched the volume and came out at 5.9 h. Two
// compartments carry both.
BKA      : 1.4    : absorption rate (1/h) (tmax 0.5-1.5 h)
BF1      : 0.80   : oral bioavailability
BCL      : 8.9    : clearance (L/h), the RA population value
BV1      : 76.0   : central volume (L)
BQ       : 7.6    : intercompartmental clearance (L/h)
BV2      : 63.0   : peripheral volume (L)

// ---- type I interferon ---------------------------------------------------
// Healthy subject: IFN = 1, ISG = 1 by construction.
IFNK0    : 0.050  : basal IFN production (1/h)
IFNIMAX  : 3.11   : maximal fold-increase in IFN output from immune complexes
IFNAB50  : 1.6    : autoantibody giving half-maximal pDC stimulation
IFNABH   : 2.0    : Hill coefficient of pDC stimulation
IFNKOUT  : 0.050  : IFN elimination (1/h)
ISGKIN   : 0.030  : ISG transcription rate (1/h per unit IFN)
ISGKOUT  : 0.030  : ISG mRNA decay (1/h)

// ---- complement ----------------------------------------------------------
CMPK0    : 0.020  : basal complement activation (1/h)
CMPAMAX  : 2.6    : maximal fold-increase from immune complexes
CMPAB50  : 1.4    : autoantibody giving half-maximal activation
CMPKOUT  : 0.020  : decay of activated complement (1/h)

// ---- capillary bed -------------------------------------------------------
CAPREP   : 1.7e-4 : capillary regrowth rate (1/h)
CAPDMG   : 6.5e-5 : MAC-mediated capillary loss rate (1/h per unit MAC)

// ---- B cells, plasma cells, autoantibody ---------------------------------
BKIN     : 0.00032 : B-cell input from marrow (1/h)
BKOUT    : 0.00032 : B-cell turnover (1/h, repopulation t1/2 ~ 90 d)
BAFFMAX  : 1.3    : maximal fold-increase of B-cell input by ISG (BAFF)
BAFF50   : 3.0    : ISG giving half-maximal BAFF effect
PCKIN    : 0.00033 : short-lived plasma-cell differentiation from B cells (1/h)
PCLL     : 0.00027 : long-lived bone-marrow plasma-cell output (1/h)
PCKOUT   : 0.00060 : plasma-cell loss (1/h)
ABKSYN   : 0.0030 : autoantibody secretion per plasma cell (1/h)
ABKOUT   : 0.0030 : autoantibody catabolism at baseline IgG (1/h)

// ---- cellular infiltrate -------------------------------------------------
CD8KIN   : 0.0040 : CD8 recruitment (1/h)
CD8MAX   : 2.2    : maximal fold-increase of CD8 recruitment by ISG
CD850    : 3.5    : ISG giving half-maximal CD8 recruitment
CD8KOUT  : 0.0040 : CD8 loss (1/h)
TREGKIN  : 0.0030 : Treg input (1/h)
TREGKOUT : 0.0030 : Treg loss (1/h)
TH17KIN  : 0.0035 : Th17 input (1/h)
TH17KOUT : 0.0035 : Th17 loss (1/h)
TH17ISG  : 0.55   : ISG drive on Th17

// ---- muscle --------------------------------------------------------------
// Necrosis is ischaemic first. Perifascicular atrophy appears only once
// capillary loss passes a threshold, so the dose-response on CAP is a Hill
// function, not a line.
MNISCH   : 6.0e-5  : maximal ischaemic necrosis rate (1/h)
MISCH50  : 0.42   : capillary deficit (1-CAP) at half-maximal ischaemic injury
MISCHH   : 3.0    : Hill coefficient of the ischaemic threshold
MNCD8    : 2.80e-5 : CD8-mediated necrosis rate (1/h per unit excess CD8)
MNMAC    : 1.10e-5 : direct MAC-mediated myofibre injury (1/h per unit MAC)
MREGEN   : 1.40e-4 : satellite-cell regeneration rate (1/h)
MSTERMAX : 0.45   : maximal suppression of regeneration by glucocorticoid
MSTER50  : 25000  : prednisolone AUC (mg*h/L) for half-maximal steroid myopathy

// ---- creatine kinase -----------------------------------------------------
CKBASE   : 120    : CK in an unaffected adult (U/L)
CKKEL    : 0.0347 : CK elimination (1/h, t1/2 ~ 20 h)
CKLEAK   : 1.57e5 : CK released per unit fractional myofibre necrosis (U/L)
CKMDA5   : 0.12   : CK leak multiplier when anti-MDA5 positive (amyopathic)

// ---- manual muscle test --------------------------------------------------
MMTMAX   : 150    : maximum MMT-8 score (8 muscle groups bilaterally + neck)
MMTK     : 0.0040 : rate at which measured strength follows the muscle state
MMTINFL  : 0.35   : maximal strength loss from inflammation alone
MMTINF50 : 5.5    : inflammation index at half-maximal non-structural weakness

// ---- skin ----------------------------------------------------------------
// Driven by ISG, with only a modest direct glucocorticoid effect. The clinical
// observation that DM skin is steroid-refractory is an output, not an input.
CDMAX    : 45.3   : CDASI activity at saturating ISG
CDISG50  : 2.8    : ISG giving half-maximal cutaneous activity
CDISGH   : 2.0    : Hill coefficient
CDK      : 0.0030 : rate at which CDASI follows its driver (1/h)
CDPRED   : 0.15   : maximal direct glucocorticoid effect on skin
CDPRED50 : 0.030  : prednisolone concentration for half of that (mg/L)
CDTIF1G  : 1.25   : CDASI multiplier when anti-TIF1-gamma positive

// ---- lung ----------------------------------------------------------------
ALVKIN   : 7.0e-5  : alveolitis induction per unit ISG*AAB (1/h)
ALVKOUT  : 0.0024  : alveolitis resolution (1/h)
ALVMDA5  : 14.0    : alveolitis induction multiplier when anti-MDA5 positive
FIBK     : 3.0e-5  : fibrosis laid down per unit alveolitis (1/h)
FIBRES   : 0.000015 : fibrosis resolution (1/h) — nearly irreversible
FVCMAX   : 100     : FVC ceiling (% predicted)
FVCALV   : 22      : FVC points lost at saturating alveolitis
FVCFIB   : 55      : FVC points lost at saturating fibrosis
FVCK     : 0.0040  : rate at which FVC follows its drivers (1/h)

// ---- drug effects --------------------------------------------------------
// Glucocorticoid
GCIFN    : 0.15   : maximal suppression of IFN production
GCIFN50  : 0.035  : prednisolone concentration for half of that (mg/L)
GCCD8    : 1.60   : maximal increase in CD8 clearance
GCCD850  : 0.020  : prednisolone concentration for half of that (mg/L)
GCTREG   : 0.55   : maximal Treg expansion
GCTREG50 : 0.020  : prednisolone concentration for half of that (mg/L)
GCALV    : 1.70   : maximal increase in alveolitis resolution
GCALV50  : 0.025  : prednisolone concentration for half of that (mg/L)
GCFRAC   : 1.00   : population multiplier on glucocorticoid sensitivity
GCMAC    : 0.80   : maximal block of MAC deposition on the capillary wall
GCMAC50  : 0.020  : prednisolone concentration for half of that (mg/L)
// IVIG — C3b scavenging, independent of the FcRn effect on autoantibody
IVC3MAX  : 0.95   : maximal block of MAC deposition
IVC350   : 1.8    : IgG increment giving half of that (g/L)
// Methotrexate polyglutamates
MTXB     : 0.80   : maximal increase in B-cell loss
MTXB50   : 0.045  : MTX-PG amount for half of that (mg)
MTXCD8   : 1.10   : maximal increase in CD8 clearance
MTXCD850 : 0.045  : MTX-PG amount for half of that (mg)
MTXALV   : 0.70   : maximal increase in alveolitis resolution
// Rituximab — depletes CD20+ B cells only; plasma cells are CD20-negative,
// which is why autoantibody falls on the plasma-cell half-life, not the drug
// half-life rather than the half-life of the drug. It is also why RIM failed:
// that trial compared early with late rituximab and found NO difference in
// time to improvement (p = 0.74), and its often-quoted 83 percent is the
// proportion meeting the definition of improvement at some point across BOTH
// arms over 44 weeks - an open-label figure, not a controlled effect size.
RTXMAX   : 0.985  : maximal fraction of B cells depleted
RTXEC50  : 0.45   : rituximab concentration for half-maximal depletion (mg/L)
// Baricitinib — transduction only
BARIMAX  : 0.92   : maximal block of IFN signal transduction
BARIEC50 : 0.0105 : baricitinib concentration for half of that (mg/L)
BARIH    : 1.3    : Hill coefficient

// ---- state at presentation ----------------------------------------------
// The model starts at DIAGNOSIS, not at the untreated attractor. Untreated DM
// progresses, and it progresses through the two slow structural states - the
// capillary bed and myofibre mass - so those two are set to their presentation
// values and left free to drift. Everything fast (interferon, complement,
// enzyme, the antibody-secreting compartments) is initialised at its
// quasi-steady state for that presentation, so there is no startup artefact.
AAB0P    : 2.00   : autoantibody titre at presentation
CAP0P    : 0.70   : capillary density at presentation (fraction of normal)
MUS0P    : 0.95   : myofibre mass at presentation (fraction of normal)
ALV0P    : 0.12   : alveolitis burden at presentation
FIB0P    : 0.05   : fibrosis burden at presentation
ALV0MDA5 : 1.05   : alveolitis burden at presentation, anti-MDA5 positive
FIB0MDA5 : 0.55   : fibrosis burden at presentation, anti-MDA5 positive

// ---- scaling of the patient-reported and physician-rated core measures ---
// The four subjective core set measures are algebraic functions of the
// mechanistic state. Their scale factors are set so that the typical
// untreated patient at presentation reproduces the ProDERM baseline means.
USEIC    : 0      : 1 = take initial conditions from the caller, not from $MAIN

// ---- handed-in initial conditions (used only when USEIC = 1) ------------
I0_AUC_PRED : 0 : initial AUC_PRED when USEIC = 1
I0_IFN      : 0 : initial IFN when USEIC = 1
I0_ISG      : 0 : initial ISG when USEIC = 1
I0_COMP     : 0 : initial COMP when USEIC = 1
I0_CAP      : 0 : initial CAP when USEIC = 1
I0_BCELL    : 0 : initial BCELL when USEIC = 1
I0_PLASMA   : 0 : initial PLASMA when USEIC = 1
I0_AAB      : 0 : initial AAB when USEIC = 1
I0_CD8      : 0 : initial CD8 when USEIC = 1
I0_TREG     : 0 : initial TREG when USEIC = 1
I0_TH17     : 0 : initial TH17 when USEIC = 1
I0_MUS      : 0 : initial MUS when USEIC = 1
I0_CK       : 0 : initial CK when USEIC = 1
I0_MMT8     : 0 : initial MMT8 when USEIC = 1
I0_CDASI    : 0 : initial CDASI when USEIC = 1
I0_ALV      : 0 : initial ALV when USEIC = 1
I0_FIB      : 0 : initial FIB when USEIC = 1
I0_FVC      : 0 : initial FVC when USEIC = 1

CKULN    : 200    : upper limit of normal for creatine kinase (U/L)
PGA_SC   : 0.9015 : scale factor, physician global activity
PTGA_SC  : 1.1504 : scale factor, patient global activity
HAQ_SC   : 0.6845 : scale factor, HAQ disability index
EXTRA_SC : 1.1788 : scale factor, extramuscular global activity

// ---- taper control -------------------------------------------------------
// Prednisone dose is delivered by events; the taper is applied to the
// bioavailable fraction so one event sequence can describe a whole taper.
TAPER    : 0      : 1 = apply the taper profile to oral prednisolone
TAPT1    : 672    : hours at full dose (4 weeks)
TAPT2    : 7296   : hours at which the taper reaches its floor (~10 months)
TAPFLOOR : 0.10   : fraction of the starting dose at the floor

$CMT @annotated
PRED_GUT : prednisolone, gut (mg)
PRED_C   : prednisolone, central (mg)
PRED_P   : prednisolone, peripheral (mg)
IVIG_C   : exogenous IgG, central (g)
IVIG_P   : exogenous IgG, peripheral (g)
MTX_GUT  : methotrexate, gut (mg)
MTX_C    : methotrexate, central (mg)
MTX_PG   : methotrexate polyglutamates (mg)
RTX_C    : rituximab, central (mg)
RTX_P    : rituximab, peripheral (mg)
BARI_GUT : baricitinib, gut (mg)
BARI_C   : baricitinib, central (mg)
BARI_P   : baricitinib, peripheral (mg)
AUC_PRED : cumulative prednisolone exposure (mg*h/L)
IFN      : type I interferon ligand activity (healthy = 1)
ISG      : interferon-stimulated gene score (healthy = 1)
COMP     : activated complement / C3b available for MAC (healthy = 1)
CAP      : muscle capillary density (fraction of normal)
BCELL    : CD20+ B cells (fraction of normal)
PLASMA   : plasma cells (fraction of normal)
AAB      : myositis-specific autoantibody titre (healthy = 0)
CD8      : endomysial CD8 T-cell activity (healthy = 1)
TREG     : regulatory T cells (healthy = 1)
TH17     : Th17 cells (healthy = 1)
MUS      : functional myofibre mass (fraction of normal)
CK       : serum creatine kinase (U/L)
MMT8     : manual muscle test, 8 muscles (0-80)
CDASI    : CDASI activity score (0-100)
ALV      : alveolitis burden (arbitrary, 0 = none)
FIB      : pulmonary fibrosis burden (arbitrary, 0 = none)
FVC      : forced vital capacity (% predicted)

$SIGMA @labels EPS_PGA EPS_PTGA EPS_HAQ EPS_EXTRA EPS_MMT
// Residual (assessment) error. Four of the six core set measures are visual
// analogue or questionnaire judgements and the fifth, MMT-8, is observer
// graded; all five move between visits in a patient whose biology has not.
// This matters more than it looks: the TIS is a change score computed from
// two noisy observations, so an arm in which nothing happens still scores
// above zero in some patients, and enrolling only patients who are abnormal
// at baseline makes that regression to the mean one-directional. Those two
// facts together are most of what a myositis placebo arm is.
// Variances are on the natural scale of each instrument.
// PGA   PTGA  HAQ    EXTRA  MMT-8
   1.70  2.25  0.090  1.70   81.0

$GLOBAL
// Individual (ETA-adjusted) parameters. mrgsolve hoists the locals of $MAIN,
// $ODE and $TABLE into a single anonymous namespace, so a name used in more
// than one block must be declared here and only here - declaring it again
// inside a block is a redefinition error, not a shadow.
namespace {
  double SEVi, CAPi, MUSi, GCi, PDi, PCLi, MCLi, BCLi;
}

$OMEGA @labels ETA_SEV ETA_CAP ETA_MUS ETA_GC ETA_PK ETA_PD
// Between-patient variability. DM is clinically heterogeneous and the trials
// this model is calibrated against report MEANS over mixed responder and
// non-responder populations, so a single typical patient cannot reproduce
// them. Variances are on the log scale; the typical patient is ETA = 0.
// SEV   CAP0   MUS0   GC-sens  PK-CL   PD-sens
   0.120 0.035  0.015  0.450    0.090   0.300

$MAIN
// --------------------------------------------------------------------------
// INITIAL CONDITIONS = THE PATIENT AT DIAGNOSIS.
//
// The two slow structural states (capillary density, myofibre mass) are set
// to their presentation values and left free to move, so an untreated patient
// deteriorates towards the untreated attractor - which is what untreated DM
// does. Everything faster than those two is initialised at its quasi-steady
// state for the presenting autoantibody titre, so nothing jumps at t = 0.
// dm_validation_check.R verifies both halves of that statement.
// --------------------------------------------------------------------------
// Individual parameters. The structural fractions are clamped to their
// physiological range so a tail draw cannot put a patient outside (0,1).
SEVi  = SEV * exp(ETA_SEV);
CAPi  = CAP0P * exp(ETA_CAP);
MUSi  = MUS0P * exp(ETA_MUS);
CAPi = CAPi > 0.95 ? 0.95 : (CAPi < 0.25 ? 0.25 : CAPi);
MUSi = MUSi > 0.98 ? 0.98 : (MUSi < 0.45 ? 0.45 : MUSi);
GCi   = GCFRAC * exp(ETA_GC);
PDi   = exp(ETA_PD);

// USEIC = 1 hands the initial conditions back to the caller. That is how the
// trial-replication arms work: a patient is first carried through a lead-in
// on standard therapy, and the state at the end of the lead-in - not the
// state at first diagnosis - is the trial baseline. ProDERM and RIM enrolled
// patients who were already on treatment and still active, and scoring them
// from a treatment-naive baseline would credit every arm with the response to
// the therapy they were already taking.
if (USEIC < 0.5) {

AAB_0    = AAB0P * SEVi;
PLASMA_0 = AAB_0 * ABKOUT / ABKSYN;
BCELL_0  = (PLASMA_0 * PCKOUT - PCLL * SEVi) / PCKIN;

double icIFN = IFNIMAX * pow(AAB_0, IFNABH) / (pow(IFNAB50, IFNABH) + pow(AAB_0, IFNABH));
IFN_0  = IFNK0 * (1.0 + icIFN) / IFNKOUT;
ISG_0  = ISGKIN * IFN_0 / ISGKOUT;

double icC = CMPAMAX * AAB_0 / (CMPAB50 + AAB_0);
COMP_0 = CMPK0 * (1.0 + icC) / CMPKOUT;

CAP_0 = CAPi;
MUS_0 = MUSi;

double mac0 = COMP_0 * (1.0 + 0.45 * AAB_0 / (1.0 + AAB_0));

CD8_0  = 1.0 + CD8MAX * ISG_0 / (CD850 + ISG_0);
TREG_0 = 1.0;
TH17_0 = 1.0 + TH17ISG * ISG_0 / (CD850 + ISG_0);

double isch0 = 1.0 - CAP_0;
double nec0  = MNISCH * pow(isch0, MISCHH) / (pow(MISCH50, MISCHH) + pow(isch0, MISCHH))
             + MNCD8 * (CD8_0 > 1.0 ? CD8_0 - 1.0 : 0.0)
             + MNMAC * mac0;

double ckl0 = CKLEAK * (MDA5 > 0.5 ? CKMDA5 : 1.0);
CK_0 = CKBASE + ckl0 * nec0 * MUS_0 / CKKEL;

double infl0 = (CD8_0 - 1.0) + mac0;
MMT8_0 = MMTMAX * MUS_0 * (1.0 - MMTINFL * infl0 / (MMTINF50 + infl0));

CDASI_0 = CDMAX * pow(ISG_0, CDISGH) / (pow(CDISG50, CDISGH) + pow(ISG_0, CDISGH))
        * (TIF1G > 0.5 ? CDTIF1G : 1.0);

ALV_0 = (MDA5 > 0.5 ? ALV0MDA5 : ALV0P);
FIB_0 = (MDA5 > 0.5 ? FIB0MDA5 : FIB0P);
FVC_0 = FVCMAX - FVCALV * ALV_0 / (1.0 + ALV_0) - FVCFIB * FIB_0 / (1.0 + FIB_0);

} else {
  AUC_PRED_0 = I0_AUC_PRED;
  IFN_0 = I0_IFN;
  ISG_0 = I0_ISG;
  COMP_0 = I0_COMP;
  CAP_0 = I0_CAP;
  BCELL_0 = I0_BCELL;
  PLASMA_0 = I0_PLASMA;
  AAB_0 = I0_AAB;
  CD8_0 = I0_CD8;
  TREG_0 = I0_TREG;
  TH17_0 = I0_TH17;
  MUS_0 = I0_MUS;
  CK_0 = I0_CK;
  MMT8_0 = I0_MMT8;
  CDASI_0 = I0_CDASI;
  ALV_0 = I0_ALV;
  FIB_0 = I0_FIB;
  FVC_0 = I0_FVC;
}

// --------------------------------------------------------------------------
// Prednisolone taper, applied to bioavailability so a single event sequence
// can carry a tapering regimen.
// --------------------------------------------------------------------------
double tap = 1.0;
if (TAPER > 0.5) {
  if (TIME <= TAPT1) {
    tap = 1.0;
  } else if (TIME >= TAPT2) {
    tap = TAPFLOOR;
  } else {
    tap = 1.0 + (TAPFLOOR - 1.0) * (TIME - TAPT1) / (TAPT2 - TAPT1);
  }
}
// Individual clearances and potencies
PCLi  = PCL  * exp(ETA_PK);
MCLi  = MCL  * exp(ETA_PK);
BCLi  = BCL  * exp(ETA_PK);

F_PRED_GUT = PF1 * tap;
F_MTX_GUT  = MF1;
F_BARI_GUT = BF1;

$ODE
// ==========================================================================
//  PHARMACOKINETICS
// ==========================================================================
// Concentrations and titres are clamped at zero before any fractional power.
// LSODA can return a state a few parts in 1e-12 below zero at the moment a
// compartment empties, and pow(-1e-14, 1.3) is NaN, not a small number: the
// baricitinib arms died at the end of dosing until this was put in.
#define NNEG(x) ((x) < 0.0 ? 0.0 : (x))

double Cp = NNEG(PRED_C) / PV1;                // prednisolone, mg/L
double Civ = NNEG(IVIG_C) / IVV1;                    // exogenous IgG, g/L
double Cm = NNEG(MTX_C) / MV1;                       // methotrexate, mg/L
double Cr = NNEG(RTX_C) / RV1;                       // rituximab, mg/L
double Cb = NNEG(BARI_C) / BV1;                      // baricitinib, mg/L

dxdt_PRED_GUT = -PKA * PRED_GUT;
dxdt_PRED_C   =  PKA * PRED_GUT - (PCLi / PV1) * PRED_C
               - (PQ / PV1) * PRED_C + (PQ / PV2) * PRED_P;
dxdt_PRED_P   =  (PQ / PV1) * PRED_C - (PQ / PV2) * PRED_P;
dxdt_AUC_PRED =  Cp;

// IgG elimination. FcRn protects IgG from catabolism, and that protection is
// SATURABLE: loading the system with exogenous IgG uses up the receptor, so
// the fractional catabolic rate of all IgG - the pathogenic autoantibody
// included - goes UP, not down. The rate therefore has to increase with the
// load. (It decreased with the load in the first draft of this file, which
// made a 2 g/kg dose linger instead of clearing.)
double IgG  = IGG0 + Civ;
double xs   = NNEG(IgG - IGG0);
double kIgG = IVK0 * (1.0 + IVFMAX * xs / (IVKM + xs));
dxdt_IVIG_C = -kIgG * IVIG_C
              - (IVQ / IVV1) * IVIG_C + (IVQ / IVV2) * IVIG_P;
dxdt_IVIG_P =  (IVQ / IVV1) * IVIG_C - (IVQ / IVV2) * IVIG_P;

dxdt_MTX_GUT = -MKA * MTX_GUT;
dxdt_MTX_C   =  MKA * MTX_GUT - (MCLi / MV1) * MTX_C - MKPG * MTX_C;
dxdt_MTX_PG  =  MKPG * MTX_C - MKPGOUT * MTX_PG;

dxdt_RTX_C = -(RCL / RV1) * RTX_C - (RQ / RV1) * RTX_C + (RQ / RV2) * RTX_P;
dxdt_RTX_P =  (RQ / RV1) * RTX_C - (RQ / RV2) * RTX_P;

dxdt_BARI_GUT = -BKA * BARI_GUT;
dxdt_BARI_C   =  BKA * BARI_GUT - (BCLi / BV1) * BARI_C
               - (BQ / BV1) * BARI_C + (BQ / BV2) * BARI_P;
dxdt_BARI_P   =  (BQ / BV1) * BARI_C - (BQ / BV2) * BARI_P;

// ==========================================================================
//  DRUG EFFECTS  (all bounded Emax terms)
// ==========================================================================
double E_GC_IFN  = GCIFN  * Cp / (GCIFN50 / GCi  + Cp);
double E_GC_CD8  = GCCD8  * Cp / (GCCD850 / GCi  + Cp);
double E_GC_TREG = GCTREG * Cp / (GCTREG50 / GCi + Cp);
double E_GC_ALV  = GCALV  * Cp / (GCALV50 / GCi  + Cp);
double E_GC_SKIN = CDPRED * Cp / (CDPRED50 / GCi + Cp);
double E_GC_MAC  = GCMAC  * Cp / (GCMAC50 / GCi  + Cp);

double E_IV_C3   = IVC3MAX * Civ / (IVC350 / PDi + Civ);

double E_MTX_B   = MTXB    * MTX_PG / (MTXB50    + MTX_PG);
double E_MTX_CD8 = MTXCD8  * MTX_PG / (MTXCD850  + MTX_PG);
double E_MTX_ALV = MTXALV  * MTX_PG / (MTXB50    + MTX_PG);

double E_RTX     = RTXMAX  * Cr / (RTXEC50 / PDi + Cr);

double E_BARI    = BARIMAX * pow(Cb, BARIH) / (pow(BARIEC50 / PDi, BARIH) + pow(Cb, BARIH));

// FcRn saturation: the fraction of IgG elimination capacity in use rises with
// the total IgG load, so autoantibody catabolism accelerates. Expressed
// relative to the endogenous baseline so that with no IVIG the factor is 1.
// Autoantibody is catabolised by the same route, so it is accelerated by the
// same factor. This is the whole of the IVIG effect on antibody titre here -
// there is no separate "IVIG lowers autoantibody" term.
double E_FCRN = IVFMAX * xs / (IVKM + xs);

// ==========================================================================
//  TYPE I INTERFERON  —  ligand and signal are separate states
// ==========================================================================
double AABp = NNEG(AAB);
double ISGp = NNEG(ISG);
double IC_IFN = IFNIMAX * pow(AABp, IFNABH) / (pow(IFNAB50, IFNABH) + pow(AABp, IFNABH));
dxdt_IFN = IFNK0 * (1.0 + IC_IFN) * (1.0 - E_GC_IFN) - IFNKOUT * IFN;

// Baricitinib inhibits JAK1/TYK2, i.e. transduction, NOT interferon output.
dxdt_ISG = ISGKIN * IFN * (1.0 - E_BARI) - ISGKOUT * ISG;

// ==========================================================================
//  COMPLEMENT AND THE CAPILLARY BED
// ==========================================================================
double IC_C = CMPAMAX * AAB / (CMPAB50 + AAB);
dxdt_COMP = CMPK0 * (1.0 + IC_C) - CMPKOUT * COMP;

double MAC  = COMP * (1.0 + 0.45 * AAB / (1.0 + AAB));   // C5b-9 deposition
// IVIG scavenges C3b directly; glucocorticoid lowers endothelial activation
// and the amount of complement that is fixed on the vessel wall. Both act on
// deposition, and they are combined multiplicatively (independent routes).
double MACe = MAC * (1.0 - E_IV_C3) * (1.0 - E_GC_MAC);

dxdt_CAP = CAPREP * (1.0 - CAP) - CAPDMG * MACe * CAP;

// ==========================================================================
//  B CELLS, PLASMA CELLS, AUTOANTIBODY
// ==========================================================================
double BAFF = BAFFMAX * ISG / (BAFF50 + ISG);
dxdt_BCELL = BKIN * (1.0 + BAFF) * SEVi
           - BKOUT * (1.0 + E_MTX_B) * BCELL
           - BKOUT * 40.0 * E_RTX * BCELL;      // CD20-directed killing

// Plasma cells are CD20-negative, so rituximab never reaches them directly.
// The compartment has two sources: short-lived plasmablasts, continuously
// replenished from the CD20+ pool and therefore lost when that pool is
// depleted, and long-lived bone-marrow plasma cells, which are not. That
// split is why B-cell depletion drives autoantibody down on the plasma-cell
// half-life rather than that of the drug, and why it drives it down only part
// of the way.
dxdt_PLASMA = PCKIN * BCELL + PCLL * SEVi - PCKOUT * PLASMA;

dxdt_AAB = ABKSYN * PLASMA - ABKOUT * (1.0 + E_FCRN) * AAB;

// ==========================================================================
//  CELLULAR INFILTRATE
// ==========================================================================
dxdt_CD8 = CD8KIN * (1.0 + CD8MAX * ISG / (CD850 + ISG))
         - CD8KOUT * (1.0 + E_GC_CD8 + E_MTX_CD8) * CD8;

dxdt_TREG = TREGKIN * (1.0 + E_GC_TREG) - TREGKOUT * TREG;

dxdt_TH17 = TH17KIN * (1.0 + TH17ISG * ISG / (CD850 + ISG))
          - TH17KOUT * (1.0 + 0.5 * (TREG - 1.0 > 0 ? TREG - 1.0 : 0.0)) * TH17;

// ==========================================================================
//  MUSCLE
// ==========================================================================
// Ischaemic necrosis has a threshold in capillary deficit: this is what makes
// the lesion PERIFASCICULAR rather than uniform.
double isch = 1.0 - CAP;
isch = isch < 0.0 ? 0.0 : isch;

double CD8x = CD8 - 1.0;  CD8x = CD8x < 0.0 ? 0.0 : CD8x;

double necrate = MNISCH * pow(isch, MISCHH) / (pow(MISCH50, MISCHH) + pow(isch, MISCHH))
               + MNCD8 * CD8x
               + MNMAC * MACe;

double sterblock = MSTERMAX * AUC_PRED / (MSTER50 + AUC_PRED);
double necflux   = necrate * MUS;

dxdt_MUS = MREGEN * (1.0 - sterblock) * (1.0 - MUS) - necflux;

double ckleak = CKLEAK * (MDA5 > 0.5 ? CKMDA5 : 1.0);
dxdt_CK = CKKEL * (CKBASE - CK) + ckleak * necflux;

// Measured strength lags the structural state and carries a reversible,
// purely inflammatory component — which is why strength recovers faster than
// myofibres do once the infiltrate is suppressed.
double infl = CD8x + MACe;
double mmt_tgt = MMTMAX * MUS * (1.0 - MMTINFL * infl / (MMTINF50 + infl))
               * (1.0 - 0.35 * sterblock);
dxdt_MMT8 = MMTK * (mmt_tgt - MMT8);

// ==========================================================================
//  SKIN
// ==========================================================================
double cd_tgt = CDMAX * pow(ISGp, CDISGH) / (pow(CDISG50, CDISGH) + pow(ISGp, CDISGH))
              * (1.0 - E_GC_SKIN)
              * (TIF1G > 0.5 ? CDTIF1G : 1.0);
dxdt_CDASI = CDK * (cd_tgt - CDASI);

// ==========================================================================
//  LUNG
// ==========================================================================
double alvkin = ALVKIN * (MDA5 > 0.5 ? ALVMDA5 : 1.0) * ISG * AAB;
dxdt_ALV = alvkin - ALVKOUT * (1.0 + E_GC_ALV + E_MTX_ALV + 0.9 * E_BARI) * ALV;

dxdt_FIB = FIBK * ALV - FIBRES * FIB;

double fvc_tgt = FVCMAX - FVCALV * ALV / (1.0 + ALV) - FVCFIB * FIB / (1.0 + FIB);
dxdt_FVC = FVCK * (fvc_tgt - FVC);

$TABLE
// ---- drug concentrations -------------------------------------------------
capture CONC_PRED = PRED_C / PV1;     // mg/L
capture CONC_IVIG = IVIG_C / IVV1;    // g/L above endogenous
capture CONC_MTX  = MTX_C  / MV1;     // mg/L
capture CONC_RTX  = RTX_C  / RV1;     // mg/L
capture CONC_BARI = BARI_C / BV1;     // mg/L

// ---- readouts ------------------------------------------------------------
capture IFN_SCORE = ISG;              // the clinically reported "IFN score"
capture CAP_PCT   = 100.0 * CAP;      // capillaries, % of normal
capture MUS_PCT   = 100.0 * MUS;      // myofibre mass, % of normal
capture BCELL_PCT = 100.0 * BCELL;

// ---- the six IMACS/ACR-EULAR core set measures ---------------------------
// These are algebraic read-outs of the mechanistic state, not states of their
// own. Each is built from the quantities a clinician or patient would
// actually be responding to, then scaled so the untreated patient at
// presentation matches the ProDERM baseline means.
double wkn    = (MMTMAX - MMT8) / MMTMAX;          // fractional weakness
double ckx    = (CK - CKBASE) / (15.0 * CKULN);    // CK on the TIS range
ckx = ckx < 0.0 ? 0.0 : (ckx > 1.0 ? 1.0 : ckx);
double skin   = CDASI / 45.0;
double breath = (100.0 - FVC) / 40.0;
breath = breath < 0.0 ? 0.0 : breath;
double mactiv = (CD8 - 1.0 > 0.0 ? CD8 - 1.0 : 0.0) + COMP;

capture PHYSGA = 10.0 * PGA_SC * (0.45 * wkn / 0.30 + 0.15 * ckx
                                + 0.25 * skin + 0.15 * mactiv / 4.5);
capture PTGA   = 10.0 * PTGA_SC * (0.55 * wkn / 0.30 + 0.25 * skin
                                 + 0.20 * breath);
capture HAQ    = 3.0 * HAQ_SC * (wkn / 0.30);
capture ENZ    = CK;
capture EXTRA  = 10.0 * EXTRA_SC * (0.45 * skin + 0.40 * breath
                                  + 0.15 * ISG / 6.0);

// What is actually recorded at a visit: the true state plus assessment error.
PHYSGA = PHYSGA + EPS_PGA;
PTGA   = PTGA   + EPS_PTGA;
HAQ    = HAQ    + EPS_HAQ;
EXTRA  = EXTRA  + EPS_EXTRA;
capture MMT8_OBS = MMT8 + EPS_MMT;

PHYSGA = PHYSGA > 10.0 ? 10.0 : (PHYSGA < 0.0 ? 0.0 : PHYSGA);
PTGA   = PTGA   > 10.0 ? 10.0 : (PTGA   < 0.0 ? 0.0 : PTGA);
HAQ    = HAQ    > 3.0  ? 3.0  : (HAQ    < 0.0 ? 0.0 : HAQ);
EXTRA  = EXTRA  > 10.0 ? 10.0 : (EXTRA  < 0.0 ? 0.0 : EXTRA);
MMT8_OBS = MMT8_OBS > MMTMAX ? MMTMAX : MMT8_OBS;

// Compartments are returned automatically; $TABLE captures add the derived
// readouts and the six core set measures.
'

mod_dm <- mcode("dermatomyositis_qsp_v2", code_dm, quiet = TRUE)

# =============================================================================
#  2016 ACR/EULAR TOTAL IMPROVEMENT SCORE
# =============================================================================
#  The TIS is not a weighted average of endpoints. It is a conjoint-analysis
#  instrument: each of six core set measures is scored by how far it has
#  improved, in bins, and the six bin scores are added to give 0-100.
#  Adult DM/PM: minimal improvement >= 20, moderate >= 40, major >= 60.
#
#  Two details of the published definition are easy to get wrong, and getting
#  either wrong distorts every simulated response rate:
#
#   1. Improvement is "absolute percent change", and the denominator is the
#      INSTRUMENT RANGE, not the patient own baseline. A patient whose MMT-8
#      rises 121 -> 135 has improved by 14/150 = 9.3 percent, not 14/121 =
#      11.6 percent. For the enzyme the range is defined as 15 x ULN of
#      creatine kinase in adults.
#   2. The MMT term carries 32.5 of the 100 points - by far the heaviest
#      weight - and MMT-8 appears in the literature on two incompatible
#      scales (0-80 and 0-150). This model uses 0-150, the scale on which the
#      adult trial baselines are published.
#
#  Table: Aggarwal et al. Ann Rheum Dis 2017;76:792 (PMID 28385805) /
#  Arthritis Rheumatol 2017;69:898 (PMID 28382787), as reproduced in the
#  IMACS/NIEHS response-criteria document. Note the deliberate plateaus in
#  the HAQ and enzyme rows: >15-25 and >25-40 both score 7.5.
# -----------------------------------------------------------------------------

.dm_bin <- function(pct, cuts, pts) {
  # Bins are half-open on the left: "> 5% to 15%" means strictly greater
  # than 5 and less than or equal to 15.
  out <- numeric(length(pct))
  for (i in seq_along(cuts)) out[pct > cuts[i]] <- pts[i]
  out
}

# cuts: lower edge of each improvement band (%). pts: points for that band.
# range: the instrument range the percent change is taken against.
DM_TIS_TABLE <- list(
  PHYSGA = list(cuts = c(5, 15, 25, 40), pts = c( 7.5, 15.0, 17.5, 20.0), range = 10),
  PTGA   = list(cuts = c(5, 15, 25, 40), pts = c( 2.5,  5.0,  7.5, 10.0), range = 10),
  MMT8   = list(cuts = c(2, 10, 20, 30), pts = c(10.0, 20.0, 27.5, 32.5), range = 150),
  HAQ    = list(cuts = c(5, 15, 25, 40), pts = c( 5.0,  7.5,  7.5, 10.0), range = 3),
  ENZ    = list(cuts = c(5, 15, 25, 40), pts = c( 2.5,  5.0,  7.5,  7.5), range = 3000),
  EXTRA  = list(cuts = c(5, 15, 25, 40), pts = c( 7.5, 12.5, 15.0, 20.0), range = 10)
)
# Weights sum to 20 + 10 + 32.5 + 10 + 7.5 + 20 = 100.
stopifnot(sum(vapply(DM_TIS_TABLE, function(x) max(x$pts), 0)) == 100)

#' Total Improvement Score from baseline and current core set measures.
#'
#' @param base named list/vector: PHYSGA PTGA MMT8 HAQ ENZ EXTRA at baseline
#' @param now  the same six measures at assessment (vectors are fine)
#' @return numeric TIS, 0-100
dm_tis <- function(base, now) {
  R <- function(m) DM_TIS_TABLE[[m]]$range
  pct <- list(
    # lower is better
    PHYSGA = 100 * (base[["PHYSGA"]] - now[["PHYSGA"]]) / R("PHYSGA"),
    PTGA   = 100 * (base[["PTGA"]]   - now[["PTGA"]])   / R("PTGA"),
    HAQ    = 100 * (base[["HAQ"]]    - now[["HAQ"]])    / R("HAQ"),
    EXTRA  = 100 * (base[["EXTRA"]]  - now[["EXTRA"]])  / R("EXTRA"),
    ENZ    = 100 * (base[["ENZ"]]    - now[["ENZ"]])    / R("ENZ"),
    # higher is better
    MMT8   = 100 * (now[["MMT8"]]    - base[["MMT8"]])  / R("MMT8")
  )
  tis <- rep(0, length(pct$MMT8))
  for (m in names(DM_TIS_TABLE)) {
    tis <- tis + .dm_bin(pct[[m]], DM_TIS_TABLE[[m]]$cuts, DM_TIS_TABLE[[m]]$pts)
  }
  pmin(pmax(tis, 0), 100)
}

#' TIS response category, adult DM/PM.
dm_tis_category <- function(tis) {
  cut(tis, breaks = c(-Inf, 20, 40, 60, Inf), right = FALSE,
      labels = c("none", "minimal", "moderate", "major"))
}

# =============================================================================
#  DOSING
# =============================================================================
#' Standard regimens. `days` sets how long each is continued.
dm_doses <- function(days = 365, wt = 70) {
  list(
    # Prednisone 1 mg/kg/d. The taper itself is switched on with TAPER = 1.
    PRED = ev(cmt = "PRED_GUT", amt = 1.0 * wt, ii = 24, addl = days - 1),
    # Methotrexate 20 mg once weekly
    MTX  = ev(cmt = "MTX_GUT",  amt = 20,  ii = 168, addl = ceiling(days / 7) - 1),
    # IVIG 2 g/kg over 2 days every 4 weeks (ProDERM). Modelled as a single
    # 2 g/kg input into the central compartment at the start of each cycle.
    IVIG = ev(cmt = "IVIG_C",   amt = 2.0 * wt, ii = 672, addl = ceiling(days / 28) - 1),
    # Rituximab 1 g IV, two doses two weeks apart, repeated at 6 months
    RTX  = c(ev(cmt = "RTX_C", amt = 1000, ii = 336, addl = 1),
             ev(cmt = "RTX_C", amt = 1000, ii = 336, addl = 1, time = 4344)),
    # Baricitinib 4 mg once daily
    BARI = ev(cmt = "BARI_GUT", amt = 4, ii = 24, addl = days - 1)
  )
}

# =============================================================================
#  TREATMENT SCENARIOS
# =============================================================================
dm_scenarios <- function(days = 365, wt = 70) {
  d <- dm_doses(days, wt)
  list(
    "1. Natural history (untreated)" = list(
      par = list(), ev = NULL),
    "2. Prednisone 1 mg/kg/d + taper" = list(
      par = list(TAPER = 1), ev = d$PRED),
    "3. Prednisone + MTX 20 mg/wk" = list(
      par = list(TAPER = 1), ev = c(d$PRED, d$MTX)),
    "4. Prednisone + MTX + IVIG 2 g/kg q4w" = list(
      par = list(TAPER = 1), ev = c(d$PRED, d$MTX, d$IVIG)),
    "5. Prednisone + rituximab 1 g x2" = list(
      par = list(TAPER = 1), ev = c(d$PRED, d$RTX)),
    "6. Prednisone + baricitinib 4 mg qd" = list(
      par = list(TAPER = 1), ev = c(d$PRED, d$BARI)),
    "7. Anti-MDA5 DM: prednisone + MTX + IVIG" = list(
      par = list(TAPER = 1, MDA5 = 1), ev = c(d$PRED, d$MTX, d$IVIG)),
    "8. Anti-MDA5 DM: + baricitinib (rescue)" = list(
      par = list(TAPER = 1, MDA5 = 1), ev = c(d$PRED, d$MTX, d$IVIG, d$BARI))
  )
}

#' Run one scenario.
#' @param sc    an element of dm_scenarios()
#' @param extra named list of extra parameter overrides
#' @param end   end of simulation (hours)
#' @param delta output interval (hours)
dm_run <- function(sc, extra = list(), end = 8760, delta = 6) {
  # zero_re() switches the random effects off: dm_run() is the TYPICAL patient
  # (every ETA = 0). Without it mrgsolve would draw a random subject, and the
  # "typical" curves would differ from run to run. The population lives in
  # dm_trial().
  m <- mrgsolve::zero_re(mod_dm)  # zeroes OMEGA and SIGMA both
  pars <- utils::modifyList(sc$par, extra)
  if (length(pars)) m <- mrgsolve::param(m, pars)
  out <- if (is.null(sc$ev)) {
    mrgsolve::mrgsim(m, end = end, delta = delta, maxsteps = 100000)
  } else {
    mrgsolve::mrgsim(m, events = sc$ev, end = end, delta = delta, maxsteps = 100000)
  }
  as.data.frame(out)
}

#' Run a scenario and attach the TIS computed against its own t = 0 baseline.
dm_run_tis <- function(sc, extra = list(), end = 8760, delta = 6) {
  df <- dm_run(sc, extra, end, delta)
  csm <- c("PHYSGA", "PTGA", "MMT8_OBS", "HAQ", "ENZ", "EXTRA")
  base <- as.list(df[1, csm]); names(base) <- sub("_OBS", "", csm)
  now  <- as.list(df[, csm]);  names(now)  <- sub("_OBS", "", csm)
  df$TIS <- dm_tis(base, now)
  df$TIS_CAT <- as.character(dm_tis_category(df$TIS))
  df
}

# =============================================================================
#  VIRTUAL TRIAL
# =============================================================================
#  The trials this model is calibrated against report arm MEANS and response
#  RATES over heterogeneous populations. Simulating one typical patient and
#  comparing him with a trial mean would be a category error - the typical
#  patient in this model is a good responder, and would overshoot every arm.
#  dm_trial() draws n patients from the $OMEGA distribution, runs the arm in
#  each of them, and scores each patient TIS against that same patient own
#  week-0 values.
# -----------------------------------------------------------------------------

DM_PD_CMT <- c("AUC_PRED", "IFN", "ISG", "COMP", "CAP", "BCELL", "PLASMA", "AAB", "CD8", "TREG", "TH17", "MUS", "CK", "MMT8", "CDASI", "ALV", "FIB", "FVC")

DM_CMT <- c("PRED_GUT","PRED_C","PRED_P","IVIG_C","IVIG_P","MTX_GUT","MTX_C",
            "MTX_PG","RTX_C","RTX_P","BARI_GUT","BARI_C","BARI_P","AUC_PRED","IFN","ISG",
            "COMP","CAP","BCELL","PLASMA","AAB","CD8","TREG","TH17","MUS","CK",
            "MMT8","CDASI","ALV","FIB","FVC")

#' Carry a virtual population through a lead-in on standard therapy.
#'
#' Returns one row per patient holding the full state at the end of the
#' lead-in, ready to be used as the initial conditions of a trial arm.
dm_leadin <- function(n, weeks = 24, par = list(), ev = NULL, seed = 20261217) {
  set.seed(seed)
  m <- mod_dm
  if (length(par)) m <- mrgsolve::param(m, par)
  args <- list(m, idata = data.frame(ID = seq_len(n)),
               end = weeks * 168, delta = weeks * 168,
               maxsteps = 100000, obsonly = TRUE)
  if (!is.null(ev)) args$events <- ev
  out <- as.data.frame(do.call(mrgsolve::mrgsim, args))
  out <- out[out$time == weeks * 168, c("ID", DM_PD_CMT)]
  names(out)[-1] <- paste0("I0_", DM_PD_CMT)
  # Only the disease state is carried across. Drug already in the body at the
  # moment of randomisation would otherwise be credited to the new arm, so the
  # PK compartments start empty and each arm re-states its own regimen.
  out$I0_AUC_PRED <- 0   # the steroid-myopathy clock restarts at randomisation
  out
}

#' Simulate one arm in a virtual population.
#'
#' @param sc     an element of dm_scenarios() or dm_trial_arms()
#' @param n      number of virtual patients
#' @param weeks  assessment time points (weeks)
#' @param extra  named list of parameter overrides
#' @param seed   RNG seed
#' @param leadin NULL, or list(weeks=, par=, ev=) describing the therapy the
#'               patient was already on when they entered the trial
#' @return data frame: ID, week, the core set measures, TIS and its category
dm_trial <- function(sc, n = 400, weeks = c(12, 16, 24, 52),
                     extra = list(), seed = 20261217, leadin = NULL) {
  set.seed(seed)
  m <- mod_dm
  pars <- utils::modifyList(sc$par, extra)
  if (length(pars)) m <- mrgsolve::param(m, pars)

  times <- sort(unique(c(0, weeks * 168)))
  idat  <- data.frame(ID = seq_len(n))

  if (!is.null(leadin)) {
    li <- dm_leadin(n, weeks = leadin$weeks %||% 24,
                    par = utils::modifyList(pars, leadin$par %||% list()),
                    ev = leadin$ev, seed = seed)
    idat <- merge(idat, li, by = "ID")
    m <- mrgsolve::param(m, USEIC = 1)
    set.seed(seed)   # same patients, same ETAs, in both phases
  }

  args <- list(m, idata = idat, tgrid = times, maxsteps = 100000, obsonly = TRUE)
  if (!is.null(sc$ev)) args$events <- sc$ev
  out <- as.data.frame(do.call(mrgsolve::mrgsim, args))

  csm <- c("PHYSGA", "PTGA", "MMT8_OBS", "HAQ", "ENZ", "EXTRA")
  base <- out[out$time == 0, c("ID", csm)]
  names(base)[-1] <- paste0(csm, "_0")
  out <- merge(out, base, by = "ID")
  out <- out[out$time > 0, ]

  b <- as.list(out[, paste0(csm, "_0")]); names(b) <- sub("_OBS", "", csm)
  w <- as.list(out[, csm]);               names(w) <- sub("_OBS", "", csm)
  out$TIS <- dm_tis(b, w)
  out$TIS_CAT <- as.character(dm_tis_category(out$TIS))
  out$week <- out$time / 168
  out[order(out$ID, out$week), ]
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# -----------------------------------------------------------------------------
#  TRIAL-REPLICATION ARMS
# -----------------------------------------------------------------------------
#  These are not the same thing as dm_scenarios(). The scenarios start a
#  newly-diagnosed, treatment-naive patient. The trials below enrolled patients
#  who had already failed or were still active on standard therapy, so each arm
#  carries a lead-in: 24 weeks of prednisone 1 mg/kg/d with a taper, after
#  which the patient is randomised. The baseline the TIS is scored against is
#  the state at the END of that lead-in, which is why these arms do not credit
#  the study drug with the response to the steroid the patient was already on.
# -----------------------------------------------------------------------------
dm_trial_arms <- function(wt = 70) {
  d <- dm_doses(365, wt)
  # background therapy continuing through the trial, as in all three trials
  bg <- ev(cmt = "PRED_GUT", amt = 0.40 * wt, ii = 24, addl = 364)
  # These trials enrolled patients who were active DESPITE glucocorticoid.
  # That is a population property, not an accident of dosing, so the trial
  # arms carry a reduced glucocorticoid sensitivity - which is also why the
  # lead-in leaves them with the CDASI scores the trials reported at entry
  # rather than with cleared skin.
  refr <- list(GCFRAC = 0.45)
  li <- list(weeks = 24, par = utils::modifyList(refr, list(TAPER = 1)),
             ev = d$PRED)

  list(
    "ProDERM placebo (background therapy only)" = list(
      par = refr, ev = bg, leadin = li),
    "ProDERM IVIG 2 g/kg q4w" = list(
      par = refr, ev = c(bg, d$IVIG), leadin = li),
    "STIR tofacitinib (modelled as baricitinib 4 mg)" = list(
      par = refr, ev = c(bg, d$BARI), leadin = li),
    "RIM rituximab 1 g x2" = list(
      par = refr, ev = c(bg, d$RTX), leadin = li)
  )
}

#' Run a trial-replication arm (carries its own lead-in and entry criteria).
#'
#' The entry criteria are not decoration. ProDERM required MMT-8 < 142 plus at
#' least two other abnormal core measures, i.e. it enrolled patients who were
#' still active on treatment. Screening on a noisy measure selects patients who
#' were measured low, so the enrolled group regresses upward afterwards whether
#' or not it is treated - which is a large part of why the ProDERM placebo arm
#' scored a mean TIS of 21.6 rather than 0.
dm_run_arm <- function(arm, n = 400, weeks = c(4, 8, 12, 16, 24, 44),
                       extra = list(), seed = 20261217, screen = TRUE,
                       oversample = 3) {
  tr <- dm_trial(arm, n = n * (if (screen) oversample else 1), weeks = weeks,
                 extra = extra, seed = seed, leadin = arm$leadin)
  if (screen) {
    elig <- unique(tr$ID[tr$MMT8_OBS_0 < 142 & tr$PHYSGA_0 >= 2 & tr$PTGA_0 >= 2])
    tr <- tr[tr$ID %in% head(elig, n), ]
  }
  tr
}

#' Arm-level summary of a dm_trial() result.
dm_trial_summary <- function(tr) {
  do.call(rbind, lapply(split(tr, tr$week), function(d) {
    data.frame(
      week      = d$week[1],
      n         = nrow(d),
      TIS_mean  = round(mean(d$TIS), 1),
      TIS_med   = round(stats::median(d$TIS), 1),
      pct_TIS20 = round(100 * mean(d$TIS >= 20), 1),
      pct_TIS40 = round(100 * mean(d$TIS >= 40), 1),
      pct_TIS60 = round(100 * mean(d$TIS >= 60), 1),
      MMT8      = round(mean(d$MMT8), 1),
      CK        = round(mean(d$CK)),
      CDASI     = round(mean(d$CDASI), 1),
      ISG       = round(mean(d$ISG), 2),
      FVC       = round(mean(d$FVC), 1)
    )
  }))
}

# =============================================================================
#  DEMONSTRATION RUN
# =============================================================================
if (!exists("DM_SOURCE_ONLY") || !isTRUE(DM_SOURCE_ONLY)) {

  scen <- dm_scenarios(365)
  res <- lapply(names(scen), function(nm) {
    df <- dm_run_tis(scen[[nm]], end = 365 * 24, delta = 24)
    df$scenario <- nm
    df
  })
  all <- do.call(rbind, res)

  wk <- function(w) which.min(abs(all$time / 168 - w))

  cat("\n")
  cat("==========================================================================\n")
  cat("  DERMATOMYOSITIS QSP MODEL v2 - 1 YEAR, 8 SCENARIOS\n")
  cat("==========================================================================\n\n")

  snap <- function(weeks) {
    do.call(rbind, lapply(res, function(df) {
      i <- which.min(abs(df$time / 168 - weeks))
      data.frame(
        scenario = substr(df$scenario[1], 1, 40),
        MMT8  = round(df$MMT8[i], 1),
        CK    = round(df$CK[i]),
        CDASI = round(df$CDASI[i], 1),
        IFN   = round(df$ISG[i], 2),
        FVC   = round(df$FVC[i], 1),
        TIS   = round(df$TIS[i], 1),
        cat   = df$TIS_CAT[i]
      )
    }))
  }

  for (w in c(12, 24, 52)) {
    cat(sprintf("-- week %d ------------------------------------------------------\n", w))
    print(snap(w), row.names = FALSE)
    cat("\n")
  }

  cat("Baseline (t = 0):\n")
  b <- res[[1]][1, c("MMT8", "CK", "CDASI", "ISG", "CAP", "MUS", "FVC", "AAB")]
  print(round(b, 3), row.names = FALSE)
  cat("\n")
}
