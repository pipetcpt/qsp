# =============================================================================
#  cca_mrgsolve_model.R   (v1.1 — validated 2026-12-14, see cca_validation_report.md)
#  Cholangiocarcinoma (biliary tract cancer) — QSP model for mrgsolve
# =============================================================================
#
#  54 ODE compartments.  TIME IS DAYS FROM THE START OF SYSTEMIC THERAPY.
#  Requires mrgsolve >= 1.5 (the $EVENT block and the evtools plugin).
#
#  ---------------------------------------------------------------------------
#  WHAT THIS MODEL IS FOR
#  ---------------------------------------------------------------------------
#  Cholangiocarcinoma is usually written as a linear cascade — risk factor,
#  biliary mutation, tumour grows, chemotherapy shrinks it, patient lives
#  longer or does not.  That cascade cannot survive seven observations:
#
#   (A) Response and survival are only loosely coupled.  ABC-02 gemcitabine/
#       cisplatin: mPFS 8.0 mo, mOS 11.7 mo.  [Valle 2010 PMID 20375404]
#   (B) The commonest terminal event is biliary, not bulk.  Cholangitis and
#       obstructive liver failure arrive long before tumour volume alone would
#       be lethal, especially in perihilar and distal disease.
#   (C) Biliary drainage has ZERO antitumour activity and is nonetheless the
#       intervention without which nothing else can be given at dose — both
#       gemcitabine and cisplatin are held or reduced on bilirubin.
#   (D) FGFR2-fusion tumours progress on pemigatinib through POLYCLONAL
#       kinase-domain mutations (V564F, N550K, E566A, K660M) that are
#       detectable in ctDNA.  [Goyal 2017 PMID 28034880; Goyal 2019 PMID 31109923]
#   (E) TOPAZ-1 moved median OS from 11.5 to 12.8 months — barely — while
#       moving 24-month OS from 10.4% to 24.9%.  A model that tracks a mean
#       tumour size cannot separate tails.  [Oh 2022 PMID 38319896]
#   (F) Ivosidenib in IDH1-mutant iCCA: ORR ~2%, yet mPFS 2.7 vs 1.4 mo,
#       HR 0.37.  Benefit with essentially no shrinkage.
#       [Abou-Alfa 2020 PMID 32416072; Zhu 2021 PMID 34554208]
#   (G) Anatomic subtype reorders the failure mode.  FGFR2 fusions and IDH1
#       mutations are essentially confined to intrahepatic disease; hilar
#       disease fails by obstruction.
#
#  ---------------------------------------------------------------------------
#  THREE STRUCTURAL COMMITMENTS
#  ---------------------------------------------------------------------------
#  1. THE DELIVERED DOSE IS AN OUTPUT, NOT AN INPUT.
#     The prescribed dose enters as an intention.  At the moment of
#     administration ($EVENT block) it is multiplied by four gates computed
#     from the current state, and only the gated amount is infused:
#        RULE 1  bilirubin      GATE = 1 / (1 + (BILI/2.6)^6)
#        RULE 2  neutrophils    GATE = 1 / (1 + (1.0/ANC)^8)
#        RULE 3  creat. clear.  GATE = 1 / (1 + (45/CRCL)^8)   [cisplatin only]
#        RULE 4  performance    GATE = 1 / (1 + (PS/2.6)^8)
#     growth -> obstruction -> bilirubin -> held dose -> growth is a closed
#     positive-feedback loop that only biliary drainage cuts.
#     FALSIFIER: GATE_ON = 0 removes all four rules.
#
#  2. RESISTANCE IS SELECTED, NOT INDUCED.
#     The FGFR2 kinase-domain-mutant clone T_R is seeded at t = 0 at frequency
#     MU_RES * ln(N_cells) (Goldie-Coldman); nothing converts a sensitive cell
#     into a mutant one.  At ~2.5e-5 the clone cannot dominate inside a
#     7-month PFS, so median PFS on an FGFR inhibitor is carried by the
#     drug-tolerant persister pool T_P, and MU_RES = 0 changes almost nothing
#     in the first year.  This negative result is reported, not hidden.
#
#  3. SURVIVAL IS TWO COMPETING HAZARDS ON DIFFERENT CLOCKS.
#        h_tumour  slow, burden-driven:  volume/liver + reserve loss + cachexia
#        h_biliary fast, recurrent:      cholangitis burden + ALBI
#     S(t) = exp(-INT(h_tumour + h_biliary)).  Population survival is the MEAN
#     of individual S(t), so one run gives a median and a 24-month tail.
#     Immunotherapy acts on a MIXTURE fraction PI_IMMUNE of tumours.
#
#  ---------------------------------------------------------------------------
#  WHAT WAS FITTED (v1, kept in v1.1)
#  ---------------------------------------------------------------------------
#     K_GEM, K_CIS      cytotoxic potency
#     KSP0, ALPHA_P     drug-tolerant persister entry and residual killing
#     KFGF_K            FGFR-inhibitor cytotoxic component
#     KIMM              immune kill scale
#     HT_T, HB_CH       the two hazard slopes
#  Fitted (in v1, by the Python twin) to ABC-02 OS/PFS and to the TOPAZ-1
#  control arm; FIGHT-202, FOENIX-CCA2, ClarIDHy and BILCAP were not fitted.
#
#  ---------------------------------------------------------------------------
#  v1 -> v1.1 (2026-12-14 validation)
#  ---------------------------------------------------------------------------
#  * v1 never compiled (comma-separated double declarations are rewritten by
#    mrgsolve into undeclared globals; `ph` declared twice).  Every README
#    number came from cca_reference_impl.py.
#  * v1 drivers called init(PATN = 0) and init(TS = 0.01), which $MAIN
#    silently overwrote: the delayed-drainage arm started drained and the
#    "resected" arms started with the full 100 cm3 tumour.  Initial patency
#    and resection are now parameters (PATN0, RESECT) read by $MAIN.
#  * v1 scheduled stent exchanges every 240/90 d and never set the
#    progression time, so second-line therapy (K_2L) never started in R.
#    v1.1 does both from state, as the twin does: $EVENT re-stents when
#    patency < 0.25 and latches RECIST progression, which opens second line.
#  * v1 delivered chemotherapy as 30-min rectangular pulses inside $ODE;
#    LSODA can step over such a pulse.  v1.1 pushes gated infusions from
#    $EVENT (evtools) at the scheduled days.
#  * Ivosidenib CL/F was entered in L/h but used as L/d (6.5 vs ~146 L/d),
#    a 22-fold over-exposure.  Corrected to the label (CL/F 6.1 L/h,
#    V/F 234 L) with IC50_IVO 0.15 mg/L (total plasma, ~96% bound).
#  * Futibatinib was simulated with pemigatinib PK.  Its own label PK is used
#    (CL/F 20 L/h, V/F 66 L, ka 24 /d).
#
#  Render / run:
#     source("cca_mrgsolve_model.R")
#     run_population(SCENARIOS$S2$over, SCENARIOS$S2$reg)   # virtual trial
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

code <- '
$PROB
# Cholangiocarcinoma QSP model v1.1
# 54 ODEs. Delivered dose is an output; resistance is a pre-existing clone;
# survival is two competing hazards on different clocks.

$PLUGIN evtools N_CMT

$PARAM @annotated
// ---------------- patient / anatomy ----------------
BSA      : 1.72   : Body surface area (m2)
LIVVOL   : 1500   : Liver parenchymal volume (mL)
FHILAR   : 0.72   : Hilar-position fraction (pCCA/dCCA high, iCCA low)
IMMENG   : 0      : Immune-engaged tumour indicator (mixture member, 0/1)
FGFR2    : 0      : FGFR2 fusion present (0/1)
IDH1     : 0      : IDH1 R132 mutation present (0/1)
TT0      : 100    : Tumour volume at diagnosis and RECIST reference (cm3)
RESECT   : 0      : Fraction of the tumour removed at t = 0 (R0 = 0.9999)

// ---------------- gemcitabine PK ----------------
CL_GEM   : 3800   : Gemcitabine clearance (L/d)
V1_GEM   : 22     : Gemcitabine central volume (L)
Q_GEM    : 40     : Gemcitabine intercompartmental clearance (L/d)
V2_GEM   : 35     : Gemcitabine peripheral volume (L)
VMAX_TP  : 95     : Maximal dFdCTP formation rate (AU/d)
KM_TP    : 6      : dCK half-saturating gemcitabine concentration (mg/L)
KOUT_TP  : 2.08   : dFdCTP elimination (1/d)

// ---------------- cisplatin PK (free platinum) ----------------
CL_CIS   : 430    : Free platinum clearance (L/d)
V1_CIS   : 18     : Free platinum central volume (L)
Q_CIS    : 25     : Platinum intercompartmental clearance (L/d)
V2_CIS   : 45     : Platinum peripheral volume (L)
KFORM_PT : 9      : Pt-DNA adduct formation (AU per mg/L per d)
KREP_PT  : 0.85   : ERCC1 nucleotide excision repair (1/d)

// ---------------- durvalumab PK ----------------
CL_DUR   : 0.232  : Durvalumab clearance (L/d)
V1_DUR   : 5.6    : Durvalumab central volume (L)
Q_DUR    : 0.68   : Durvalumab intercompartmental clearance (L/d)
V2_DUR   : 3.9    : Durvalumab peripheral volume (L)
IC50_DUR : 0.35   : PD-L1 occupancy EC50 (mg/L)

// ---------------- FGFR inhibitor PK (defaults = pemigatinib label) ----------
KA_FGI   : 12     : Oral absorption rate (1/d)
CL_FGI   : 254    : Apparent clearance CL/F (L/d)
V_FGI    : 235    : Apparent volume V/F (L)
IC50_FGI : 0.008  : FGFR pathway IC50 in plasma units (mg/L)
KCOV     : 2.2    : Covalent inactivation rate, futibatinib (1/d)
KCOV_OFF : 0.10   : FGFR2 receptor resynthesis (1/d)
RHO      : 0.05   : Residual activity vs gatekeeper (0.05 reversible 0.45 covalent)
COVAL    : 0      : Inhibitor is covalent (0/1)

// ---------------- ivosidenib (label) ----------------
CL_IVO   : 146    : Ivosidenib apparent clearance CL/F (L/d; 6.1 L/h)
V_IVO    : 234    : Ivosidenib apparent volume V/F (L)
IC50_IVO : 0.15   : 2-HG suppression EC50, total plasma (mg/L)
EMAX_IDH : 0.62   : Fractional growth-rate reduction at full 2-HG block

// ---------------- capecitabine / 5-FU ----------------
CL_FU    : 600    : 5-FU surrogate clearance (L/d)
V_FU     : 60     : 5-FU surrogate volume (L)
FCONV    : 0.030  : Capecitabine to systemic 5-FU conversion fraction

// ---------------- tumour ----------------
LAM0     : 0.0100 : Exponential growth rate (1/d)
LAM1     : 2.4    : Linear-phase growth ceiling (cm3/d)
PSI      : 20     : Simeoni exponential-to-linear switch sharpness
GP       : 0.55   : Persister growth rate relative to sensitive
KSP0     : 3.50   : Drug-driven entry into persistence [FIT]
KPS0     : 0.008  : Reversion out of persistence (1/d)
ALPHA_P  : 0.45   : Persister fraction of cytotoxic kill [FIT]
K_GEM    : 0.168  : Kill per AU dFdCTP per d [FIT]
K_CIS    : 0.192  : Kill per AU Pt-DNA adduct per d [FIT]
K_FU     : 0.100  : Kill per mg/L 5-FU per d
K_SYN    : 0.55   : Gemcitabine interference with platinum adduct repair
EFGFR    : 0.88   : Growth suppression at full FGFR block
KFGF_K   : 0.018  : Direct kill at full FGFR block (1/d) [FIT]
KIMM     : 0.055  : Immune kill scale (1/d) [FIT]
KIMM50   : 180    : Immune kill saturation volume (cm3)
KTR_D    : 0.55   : Damaged-cell transit rate (1/d)
MU_RES   : 1e-6   : Per-division rate to any FGFR2 kinase-domain mutation
KMET     : 8e-5   : Extrahepatic seeding rate (1/d per cm3)
LAMMET   : 0.020  : Metastatic growth rate (1/d)
TMET_NEW : 15     : Extrahepatic burden counted as a new lesion (cm3)
RELAPSE_VOL : 1.0 : Detectable recurrence after resection (cm3)
K_2L     : 0      : Second-line cytotoxic kill after progression (1/d)
SL_LAG   : 21     : Days from progression to second line
SL_DUR   : 168    : Duration of second line (d)

// ---------------- stroma ----------------
KCAF     : 0.05   : CAF activation (1/d)
KCAF_OFF : 0.03   : CAF turnover (1/d)
KECM     : 0.030  : Matrix deposition (1/d)
KECM_OFF : 0.012  : Matrix turnover (1/d)
FPEN_MIN : 0.30   : Drug penetration floor at maximal desmoplasia
ECM50    : 1.0    : Matrix density halving penetration

// ---------------- immune ----------------
KREC     : 0.13   : CD8 recruitment (1/d)
KDEC     : 0.075  : CD8 decay (1/d)
KSUP     : 0.030  : Suppressor-mediated CD8 loss (1/d)
KICD     : 0.55   : Immunogenic-cell-death amplification
KSUPP_ON : 0.05   : Suppressor accumulation (1/d)
KSUPP_OF : 0.04   : Suppressor turnover (1/d)
PDL1EXP  : 1.0    : Tumour PD-L1 expression scale
KPD      : 0.06   : PD-L1 suppression half-effect
KIL6     : 1.0    : IL-6 half-effect on albumin
KIL6_ON  : 0.020  : IL-6 production (1/d)
KIL6_OFF : 0.09   : IL-6 clearance (1/d)

// ---------------- biliary ----------------
KOBS_EQ  : 0.30   : Obstruction equilibration (1/d)
KOBS     : 110    : Tumour volume for half-maximal duct occlusion (cm3)
DR_EFF   : 0.88   : Fraction of obstruction relieved by a patent stent
KOCC     : 0.0029 : Stent patency loss (1/d; 0.0029 SEMS 0.0077 plastic)
KING     : 0.9    : Tumour ingrowth acceleration of stent occlusion
PATN0    : 1      : Stent patency at t = 0 (1 = drained before enrolment)
STENT_DAY : 0     : Day the first stent is placed when PATN0 = 0 (-1 = never)
REVISE   : 1      : Exchange an occluded stent (patency < 0.25) (0/1)
KIN_BIL  : 0.15   : Bilirubin equilibration (1/d)
BILI0    : 0.6    : Unobstructed bilirubin (mg/dL)
EMAX_BIL : 24     : Maximal obstruction-driven bilirubin (mg/dL)
OBS50    : 0.55   : Obstruction fraction for half-maximal bilirubin
HBIL     : 3      : Hill coefficient obstruction to bilirubin
BIL_LIV  : 8      : Hepatocellular contribution to bilirubin (mg/dL)
KALP     : 0.10   : ALP equilibration (1/d)
ALP0     : 90     : Baseline ALP (U/L)
EMAX_ALP : 520    : Maximal obstruction-driven ALP (U/L)
KCH_ON   : 0.055  : Cholangitis generation (1/d)
KCH_OFF  : 0.16   : Cholangitis resolution (1/d)
INF_STEN : 1.4    : Occluded-stent amplification of cholangitis

// ---------------- liver ----------------
KFLR     : 0.06   : Functional reserve equilibration (1/d)
FOBS_FLR : 0.55   : Obstruction penalty on functional reserve
FLR_MIN  : 0.03   : Functional reserve floor
KALB     : 0.035  : Albumin turnover (1/d)
ALB_MAX  : 4.3    : Maximal albumin (g/dL)
ALB_FLR  : 0.35   : Obstruction-independent albumin floor fraction

// ---------------- myelosuppression (Friberg) ----------------
CIRC0    : 4.2    : Baseline ANC (10^9/L)
MTT      : 125    : Mean maturation time (h)
GAMMA    : 0.16   : Rebound feedback exponent
SLOPE_GE : 1.40   : Gemcitabine myelosuppression slope (per AU dFdCTP)
SLOPE_CI : 0.90   : Cisplatin myelosuppression slope (per AU Pt-DNA)
PLT0     : 250    : Baseline platelets (10^9/L)
KPLT     : 0.09   : Platelet turnover (1/d)
SLOPE_PL : 0.90   : Gemcitabine thrombocytopenia slope

// ---------------- renal / neuro / host ----------------
CRCL0    : 88     : Baseline creatinine clearance (mL/min)
KNEPH    : 0.055  : Platinum nephrotoxicity (per mg/L per d)
KCRCL_RE : 0.0016 : Renal recovery (1/d)
KNEURO   : 0.075  : Platinum neuropathy accumulation (per mg/L per d)
KNEURO_O : 0.0022 : Neuropathy resolution (1/d)
LBM0     : 42     : Baseline lean body mass (kg)
KCACH    : 0.0060 : Cachexia rate (1/d)
KLBM_REC : 0.0016 : Lean mass recovery (1/d)
KIL6C    : 1.4    : IL-6 half-effect on cachexia
KPS      : 0.10   : Performance-status equilibration (1/d)

// ---------------- biomarkers ----------------
KCA      : 0.20   : CA 19-9 equilibration (1/d)
CA_TUM   : 6.2    : CA 19-9 per cm3 tumour (U/mL)
CA_BILI  : 140    : CA 19-9 from cholestasis (U/mL), the confound
CA0      : 22     : Baseline CA 19-9 (U/mL)
KCT      : 1.6    : ctDNA equilibration (1/d)
CT_SHED  : 0.020  : ctDNA shedding per cm3
KHG      : 1.1    : 2-HG equilibration (1/d)
HG0      : 1.0    : Baseline 2-HG (AU)
PHOS0    : 3.4    : Baseline serum phosphate (mg/dL)
KPHOS    : 0.28   : Phosphate equilibration (1/d)
EMAX_PHO : 3.0    : Maximal FGFR-inhibitor phosphate rise (mg/dL)
KIRAE_ON : 0.0016 : Immune-related AE accumulation (1/d)
KIRAE_OF : 0.020  : Immune-related AE resolution (1/d)

// ---------------- hazards ----------------
HT0      : 9.6e-5 : Baseline tumour hazard (1/d)
HT_T     : 0.0202 : Hazard per unit tumour/liver volume fraction (1/d) [FIT]
HT_FLR   : 0.0053 : Hazard per unit reserve deficit (1/d)
FLRCRIT  : 0.55   : Functional reserve below which hazard rises
HT_CACH  : 0.0038 : Hazard per unit fractional lean-mass loss (1/d)
HB0      : 6.4e-5 : Baseline biliary hazard (1/d)
HB_CH    : 0.0132 : Hazard per unit cholangitis burden (1/d) [FIT]
HB_ALBI  : 0.00053 : Hazard per unit ALBI excess (1/d)
ALBI_REF : -2.60  : ALBI grade 1 upper bound

// ---------------- THE GATE ----------------
GATE_ON  : 1      : Master switch for dose-modification rules 1-4 (FALSIFIER)
BILI50   : 2.6    : Bilirubin at which half the dose is held (mg/dL)
HB_GATE  : 6      : Steepness of the bilirubin rule
ANC50    : 1.0    : ANC at which half the dose is held (10^9/L)
HA_GATE  : 8      : Steepness of the neutrophil rule
PS50     : 2.60   : ECOG at which half the dose is held
HP_GATE  : 8      : Steepness of the performance rule
CRCL50   : 45     : CrCl at which cisplatin is half omitted (mL/min)
HC_GATE  : 8      : Steepness of the renal rule

// ---------------- prescribed regimen (INTENTION, not delivery) ----------
GEM_MGM2 : 0      : Prescribed gemcitabine (mg/m2, days 1 and 8 of 21)
CIS_MGM2 : 0      : Prescribed cisplatin (mg/m2, days 1 and 8 of 21)
NCYCLE   : 0      : Number of 21-day gemcitabine/cisplatin cycles
DUR_MG   : 0      : Durvalumab dose (mg; q21d during chemo then q28d)
DUR_DAYS : 1460   : Durvalumab treatment duration (d)
FGI_MG   : 0      : Oral FGFR inhibitor daily dose (mg)
FGI_ON   : 14     : FGFR inhibitor days on
FGI_OFF  : 7      : FGFR inhibitor days off
FGI_ST   : 0      : FGFR inhibitor start day
IVO_MG   : 0      : Ivosidenib daily dose (mg)
CAP_MGM2 : 0      : Capecitabine dose (mg/m2 BID, 14 of 21)
CAP_DAYS : 0      : Capecitabine treatment duration (d)

$CMT @annotated
// --- PK ---
GEM_C   : Gemcitabine central (mg)
GEM_P   : Gemcitabine peripheral (mg)
DFDCTP  : Intracellular dFdCTP (AU)
CIS_C   : Free platinum central (mg)
CIS_P   : Free platinum peripheral (mg)
PTDNA   : Pt-DNA adducts (AU)
DUR_C   : Durvalumab central (mg)
DUR_P   : Durvalumab peripheral (mg)
FGI_A   : FGFR inhibitor depot (mg)
FGI_C   : FGFR inhibitor central (mg)
COV     : Covalently inactivated FGFR2 fraction
IVO_C   : Ivosidenib central (mg)
FU_C    : 5-FU surrogate central (mg)
// --- tumour ---
TS      : Drug-sensitive tumour clone (cm3)
TP      : Drug-tolerant persister clone (cm3)
TR      : FGFR2 kinase-domain-mutant clone (cm3)
TD1     : Damaged cells transit 1 (cm3)
TD2     : Damaged cells transit 2 (cm3)
TD3     : Damaged cells transit 3 (cm3)
TMET    : Extrahepatic metastatic burden (cm3)
NADIR   : RECIST nadir tracker (relative diameter)
// --- microenvironment ---
CAF     : Activated cancer-associated fibroblasts (AU)
ECM     : Desmoplastic matrix density (AU)
TEFF    : Intratumoural CD8 effectors (AU)
SUPP    : Suppressor compartment Treg/MDSC/TAM (AU)
IL6     : Tumour and stromal IL-6 (AU)
// --- biliary / hepatic ---
OBSR    : Biliary obstruction fraction
PATN    : Stent patency fraction
BILI    : Total bilirubin (mg/dL)
ALP     : Alkaline phosphatase (U/L)
ALB     : Serum albumin (g/dL)
FLR     : Functional liver reserve fraction
CHOLI   : Cholangitis burden (AU)
// --- host / toxicity ---
PROL    : Proliferating myeloid pool (10^9/L)
TRN1    : Neutrophil transit 1 (10^9/L)
TRN2    : Neutrophil transit 2 (10^9/L)
TRN3    : Neutrophil transit 3 (10^9/L)
ANC     : Circulating neutrophils (10^9/L)
PLT     : Platelets (10^9/L)
CRCL    : Creatinine clearance (mL/min)
NEURO   : Cumulative sensory neuropathy (AU)
LBM     : Lean body mass (kg)
PS      : ECOG performance status (continuous)
// --- biomarkers ---
CA199   : CA 19-9 (U/mL)
CTDNA   : ctDNA variant allele fraction (AU)
HG2     : Plasma 2-hydroxyglutarate (AU)
PHOS    : Serum phosphate (mg/dL)
IRAE    : Immune-related adverse event burden (AU)
// --- survival / bookkeeping ---
CUMHT   : Cumulative tumour hazard
CUMHB   : Cumulative biliary hazard
SURV    : Survival probability
CUMCIS  : Cumulative delivered cisplatin (mg)
RDI     : Delivered dose accumulator (gated administrations)
NDOSE   : Prescribed dose accumulator (scheduled administrations)

$GLOBAL
#define INFW  (0.5/24.0)      // 30-minute chemotherapy infusion
#define DURW  (1.0/24.0)      // 1-hour durvalumab infusion
double _pos(double x){ return x > 0.0 ? x : 0.0; }
double _flr(double x, double lo){ return x < lo ? lo : x; }
// per-individual latches, reset at the first record of each ID
double best_g  = 1.0;     // best (lowest) relative SLD so far
double tprog_g = -1.0;    // RECIST progression / relapse time (-1 = none)
int    stent_in = 0;      // a stent is in place
int    nrev_g   = 0;      // number of stent exchanges
// the gate, as one function, used by $EVENT and $TABLE alike
double gate_chem(double on, double bili, double anc, double ps,
                 double b50, double hb, double a50, double ha,
                 double p50, double hp) {
  if (on < 0.5) return 1.0;
  double gb = 1.0 / (1.0 + pow(_flr(bili, 0.10) / b50, hb));
  double ga = 1.0 / (1.0 + pow(a50 / _flr(anc, 0.02), ha));
  double gp = 1.0 / (1.0 + pow(_pos(ps) / p50, hp));
  return gb * ga * gp;
}
double gate_ps(double on, double ps, double p50, double hp) {
  if (on < 0.5) return 1.0;
  return 1.0 / (1.0 + pow(_pos(ps) / p50, hp));
}
double gate_cr(double on, double crcl, double c50, double hc) {
  if (on < 0.5) return 1.0;
  return 1.0 / (1.0 + pow(c50 / _flr(crcl, 3.0), hc));
}

$MAIN
// Goldie-Coldman seeding.  The resistant clone is PRESENT AT DIAGNOSIS.
double frac_R = MU_RES * log((TT0 > 1.0 ? TT0 : 1.0) * 1e9);
double tr0    = TT0 * frac_R;
double keep   = 1.0 - RESECT;
TS_0    = (TT0 - tr0) * keep;
TR_0    = tr0 * keep;
NADIR_0 = pow((TS_0 + TR_0) / TT0, 1.0 / 3.0);
CAF_0   = 0.9;
ECM_0   = 2.2;
// A patient enrolled on a systemic-therapy trial has ALREADY been drained
// (PATN0 = 1).  PATN0 = 0 starts the patient jaundiced (delayed drainage).
double obs0 = FHILAR * TT0 / (KOBS + TT0);
if (PATN0 > 0.5) obs0 = obs0 * (1.0 - DR_EFF);
PATN_0  = PATN0;
OBSR_0  = obs0;
BILI_0  = BILI0 + EMAX_BIL * pow(obs0, HBIL) / (pow(OBS50, HBIL) + pow(obs0, HBIL));
ALP_0   = ALP0 + EMAX_ALP * obs0;
FLR_0   = _flr((1.0 - TT0 / LIVVOL) * (1.0 - FOBS_FLR * obs0), FLR_MIN);
ALB_0   = ALB_MAX * (ALB_FLR + (1.0 - ALB_FLR) * FLR_0);
PROL_0  = CIRC0;  TRN1_0 = CIRC0;  TRN2_0 = CIRC0;  TRN3_0 = CIRC0;
ANC_0   = CIRC0;  PLT_0  = PLT0;   CRCL_0 = CRCL0;  LBM_0  = LBM0;
PS_0    = 1.0;
CA199_0 = CA0 + CA_TUM * TT0 + CA_BILI * obs0 * obs0;
CTDNA_0 = CT_SHED * TT0;
HG2_0   = HG0 * (1.0 + 9.0 * IDH1);
PHOS_0  = PHOS0;
SURV_0  = 1.0;
if (NEWIND <= 1) {
  best_g   = NADIR_0;
  tprog_g  = -1.0;
  stent_in = (PATN0 > 0.5) ? 1 : 0;
  nrev_g   = 0;
}

$EVENT
// Runs at every record, with the state advanced to TIME.  Simulate on an
// integer-day grid (delta = 1) so that every administration day is a record.
double ev_tt  = _pos(TS) + _pos(TP) + _pos(TR);
double ev_sld = pow((ev_tt > 1e-9 ? ev_tt : 1e-9) / TT0, 1.0 / 3.0);

// ---- drainage: first placement, then state-triggered exchange ------------
if (stent_in == 0 && STENT_DAY >= 0.0 && TIME >= STENT_DAY - 1e-9) {
  self.push(evt::replace(1.0, N_PATN));
  stent_in = 1;
} else if (stent_in == 1 && REVISE > 0.5 && PATN < 0.25 && PS < 3.0 && SURV > 0.02) {
  self.push(evt::replace(1.0, N_PATN));
  nrev_g = nrev_g + 1;
}

// ---- RECIST progression / relapse latch (opens second line) --------------
// best overall response is assessed only until progression (RECIST 1.1);
// v1 (and the twin) kept updating it after progression.
if (tprog_g < 0.0 && ev_sld < best_g) best_g = ev_sld;
if (tprog_g < 0.0 && TIME > 0.0) {
  if (RESECT > 0.5) {
    if (ev_tt + _pos(TMET) > RELAPSE_VOL) tprog_g = TIME;
  } else if ((ev_sld >= 1.20 * NADIR && ev_sld > 1.05 * best_g) || TMET > TMET_NEW) {
    tprog_g = TIME;
  }
}

// ---- gated administrations ------------------------------------------------
double g_c = gate_chem(GATE_ON, BILI, ANC, PS, BILI50, HB_GATE, ANC50, HA_GATE, PS50, HP_GATE);
double g_r = gate_cr(GATE_ON, CRCL, CRCL50, HC_GATE);
double g_p = gate_ps(GATE_ON, PS, PS50, HP_GATE);
if (NCYCLE > 0.0 && TIME < NCYCLE * 21.0 - 1e-6) {
  double phc = fmod(TIME + 1e-7, 21.0);
  if (phc < 1e-6 || fabs(phc - 8.0) < 1e-6) {
    double agem = GEM_MGM2 * BSA * g_c;
    double acis = CIS_MGM2 * BSA * g_c * g_r;
    if (agem > 1e-9) self.push(evt::infuse(agem, N_GEM_C, agem / INFW));
    if (acis > 1e-9) self.push(evt::infuse(acis, N_CIS_C, acis / INFW));
    self.push(evt::bolus(g_c * ((CIS_MGM2 > 0.0) ? g_r : 1.0), N_RDI));
    self.push(evt::bolus(1.0, N_NDOSE));
  }
}
if (DUR_MG > 0.0 && TIME < DUR_DAYS - 1e-6) {
  double chend = NCYCLE * 21.0;
  double phd = (TIME < chend - 1e-6 || NCYCLE <= 0.0) ? fmod(TIME + 1e-7, 21.0)
                                                    : fmod(TIME - chend + 1e-7, 28.0);
  double adur = DUR_MG * g_p;
  if (phd < 1e-6 && adur > 1e-9) self.push(evt::infuse(adur, N_DUR_C, adur / DURW));
}

$ODE
double t   = SOLVERTIME;
double vTS = _pos(TS);
double vTP = _pos(TP);
double vTR = _pos(TR);
double TT  = vTS + vTP + vTR;
double TTs = TT > 1e-9 ? TT : 1e-9;
double vTM = _pos(TMET);

double vECM  = _pos(ECM);
double fpen  = FPEN_MIN + (1.0 - FPEN_MIN) / (1.0 + vECM / ECM50);
double vBILI = _flr(BILI, 0.10);
double vALB  = _flr(ALB, 1.0);
double vANC  = _flr(ANC, 0.02);
double vFLR  = _flr(FLR, FLR_MIN);
double vPATN = _pos(PATN);
double vCHOL = _pos(CHOLI);
double vCAF  = _pos(CAF);
double vIL6  = _pos(IL6);
double vSUPP = _pos(SUPP);
double vTEFF = _pos(TEFF);
double albi  = 0.66 * log10(vBILI * 17.1) - 0.085 * (vALB * 10.0);
// continuous gate, used only by second-line therapy (a kill rate, not a dose)
double g_chem = gate_chem(GATE_ON, BILI, ANC, PS, BILI50, HB_GATE, ANC50, HA_GATE, PS50, HP_GATE);

// ================= oral / continuous inputs =================================
double fgi_in = 0.0;
if (FGI_MG > 0.0 && t >= FGI_ST) {
  if (fmod(t - FGI_ST, FGI_ON + FGI_OFF) < FGI_ON) fgi_in = FGI_MG;
}
double fu_in = 0.0;
if (CAP_MGM2 > 0.0 && t < CAP_DAYS && fmod(t, 21.0) < 14.0)
  fu_in = CAP_MGM2 * BSA * 2.0 * FCONV;

// ================= PK =======================================================
double Cg  = GEM_C / V1_GEM;
double Cgp = GEM_P / V2_GEM;
dxdt_GEM_C = - (CL_GEM / V1_GEM) * GEM_C - Q_GEM * (Cg - Cgp);
dxdt_GEM_P = Q_GEM * (Cg - Cgp);
double Cgv = _pos(Cg);
dxdt_DFDCTP = VMAX_TP * fpen * Cgv / (KM_TP + Cgv) - KOUT_TP * DFDCTP;

double Cc  = CIS_C / V1_CIS;
double Ccp = CIS_P / V2_CIS;
dxdt_CIS_C = - (CL_CIS / V1_CIS) * CIS_C - Q_CIS * (Cc - Ccp);
dxdt_CIS_P = Q_CIS * (Cc - Ccp);
double tp_c = _pos(DFDCTP);
double krep = KREP_PT / (1.0 + K_SYN * tp_c / (1.0 + tp_c));   // gem blocks NER
dxdt_PTDNA = KFORM_PT * fpen * Cc - krep * PTDNA;

double Cd  = DUR_C / V1_DUR;
double Cdp = DUR_P / V2_DUR;
dxdt_DUR_C = - (CL_DUR / V1_DUR) * DUR_C - Q_DUR * (Cd - Cdp);
dxdt_DUR_P = Q_DUR * (Cd - Cdp);
double Cdv = _pos(Cd);
double durocc = Cdv / (Cdv + IC50_DUR);

dxdt_FGI_A = fgi_in - KA_FGI * FGI_A;
double Cf = _pos(FGI_C / V_FGI);
dxdt_FGI_C = KA_FGI * FGI_A - (CL_FGI / V_FGI) * FGI_C;
double occ_rev = Cf / (Cf + IC50_FGI);
dxdt_COV = KCOV * occ_rev * (1.0 - COV) - KCOV_OFF * COV;
double occ_S = (COVAL > 0.5) ? _pos(COV) : occ_rev;
double occ_R = occ_S * RHO;                 // the gatekeeper mutation lives here

double Ci = _pos(IVO_C / V_IVO);
dxdt_IVO_C = IVO_MG - (CL_IVO / V_IVO) * IVO_C;
double occ_ivo = Ci / (Ci + IC50_IVO);

double Cu = _pos(FU_C / V_FU);
dxdt_FU_C = fu_in - (CL_FU / V_FU) * FU_C;

// ================= tumour ===================================================
double lam_mod  = 1.0;
double lam_modR = 1.0;
if (FGFR2 > 0.5) { lam_mod *= (1.0 - EFGFR * occ_S); lam_modR *= (1.0 - EFGFR * occ_R); }
if (IDH1  > 0.5) { lam_mod *= (1.0 - EMAX_IDH * occ_ivo);
                   lam_modR *= (1.0 - EMAX_IDH * occ_ivo); }

double rr    = LAM0 * TTs / LAM1;
double denom = (rr > 4.0) ? rr : pow(1.0 + pow(rr, PSI), 1.0 / PSI);
double gS = LAM0 * lam_mod  * vTS / denom;
double gP = LAM0 * GP       * vTP / denom;
double gR = LAM0 * lam_modR * vTR / denom;

double chemo_hit = K_GEM * tp_c + K_CIS * _pos(PTDNA) + K_FU * Cu;
// Second line is not a scheduled input: it starts SL_LAG days after the
// progression that $EVENT latched, and passes through the same gate.
if (K_2L > 0.0 && tprog_g >= 0.0 && t >= tprog_g + SL_LAG && t < tprog_g + SL_LAG + SL_DUR)
  chemo_hit += K_2L * g_chem;

double fg_S = (FGFR2 > 0.5) ? KFGF_K * occ_S : 0.0;
double fg_R = (FGFR2 > 0.5) ? KFGF_K * occ_R : 0.0;
double imm_hit = KIMM * vTEFF * KIMM50 / (KIMM50 + TT);

double killS = (chemo_hit + fg_S + imm_hit) * vTS;
double killP = (ALPHA_P * (chemo_hit + fg_S) + imm_hit) * vTP;
double killR = (chemo_hit + fg_R + imm_hit) * vTR;
double e_sp  = KSP0 * (chemo_hit + fg_S);

dxdt_TS = gS - killS - e_sp * vTS + KPS0 * vTP;
dxdt_TP = gP - killP + e_sp * vTS - KPS0 * vTP;
dxdt_TR = gR - killR;
dxdt_TD1 = killS + killP + killR - KTR_D * TD1;
dxdt_TD2 = KTR_D * (TD1 - TD2);
dxdt_TD3 = KTR_D * (TD2 - TD3);
// v1.1: metastatic growth has the same Simeoni linear-phase ceiling (LAM1) as
// the primary; v1 grew it exponentially without bound (5e14 cm3 by day 2300).
double rm     = LAMMET * vTM / LAM1;
double denomM = (rm > 4.0) ? rm : pow(1.0 + pow(rm, PSI), 1.0 / PSI);
dxdt_TMET = KMET * TT + LAMMET * vTM / denomM - (chemo_hit + imm_hit) * vTM;

double sld = pow(TTs / TT0, 1.0 / 3.0);
dxdt_NADIR = (NADIR > sld) ? -4.0 * (NADIR - sld) : 0.0;

// ================= stroma ===================================================
dxdt_CAF = KCAF * TT / (TT + 60.0) - KCAF_OFF * vCAF;
dxdt_ECM = KECM * vCAF - KECM_OFF * vECM;
dxdt_IL6 = KIL6_ON * (vCAF + TT / 60.0 + 3.0 * vCHOL) - KIL6_OFF * vIL6;

// ================= immune ===================================================
double icd = KICD * (killS + killP + killR) / (5.0 + TT);
double supp_frac = (1.0 - durocc) * PDL1EXP / (PDL1EXP + KPD);
dxdt_TEFF = KREC * IMMENG * (1.0 + icd) * (1.0 - supp_frac)
            - KDEC * vTEFF - KSUP * vTEFF * vSUPP;
dxdt_SUPP = KSUPP_ON * (vCAF + vIL6) - KSUPP_OF * vSUPP;

// ================= biliary ==================================================
double obs_raw = FHILAR * TT / (KOBS + TT);
double obs_tgt = obs_raw * (1.0 - DR_EFF * vPATN);
double obsr = OBSR;
if (obsr < 0.0) obsr = 0.0;
if (obsr > 0.999) obsr = 0.999;
dxdt_OBSR = KOBS_EQ * (obs_tgt - OBSR);
dxdt_PATN = -KOCC * vPATN * (1.0 + KING * TT / (KOBS + TT));

double ob3 = pow(obsr, HBIL);
double bil_tgt = BILI0 + EMAX_BIL * ob3 / (pow(OBS50, HBIL) + ob3)
                 + BIL_LIV * ((vFLR > 0.45) ? 0.0 : (0.45 - vFLR) / 0.45);
dxdt_BILI = KIN_BIL * (bil_tgt - BILI);
dxdt_ALP  = KALP * (ALP0 + EMAX_ALP * obsr - ALP);

double neutropenic = 1.0 / (1.0 + pow(vANC / 0.5, 6.0));
dxdt_CHOLI = KCH_ON * obsr * obsr * (1.0 + INF_STEN * (1.0 - vPATN))
             * (1.0 + 0.6 * neutropenic) - KCH_OFF * vCHOL;

// ================= liver reserve (a FRACTION that is chased) =================
double flr_tgt = (1.0 - TT / LIVVOL) * (1.0 - FOBS_FLR * obsr);
if (flr_tgt < FLR_MIN) flr_tgt = FLR_MIN;
dxdt_FLR = KFLR * (flr_tgt - FLR);
dxdt_ALB = KALB * (ALB_MAX * (ALB_FLR + (1.0 - ALB_FLR) * vFLR)
                   * (1.0 - 0.32 * vIL6 / (vIL6 + KIL6)) - ALB);

// ================= myelosuppression (Friberg) ===============================
double ktr = 4.0 / (MTT / 24.0);
double edrug = SLOPE_GE * tp_c + SLOPE_CI * _pos(PTDNA);
if (edrug > 0.95) edrug = 0.95;
double fb = pow(CIRC0 / vANC, GAMMA);
if (fb > 3.0) fb = 3.0;
dxdt_PROL = ktr * PROL * ((1.0 - edrug) * fb - 1.0);
dxdt_TRN1 = ktr * (PROL - TRN1);
dxdt_TRN2 = ktr * (TRN1 - TRN2);
dxdt_TRN3 = ktr * (TRN2 - TRN3);
dxdt_ANC  = ktr * (TRN3 - ANC);
double plt_sup = SLOPE_PL * tp_c;
if (plt_sup > 0.9) plt_sup = 0.9;
dxdt_PLT = KPLT * (PLT0 * (1.0 - plt_sup) - PLT);

// ================= renal / neuro / host =====================================
dxdt_CRCL   = -KNEPH * _pos(Cc) * CRCL0 + KCRCL_RE * (CRCL0 - CRCL);
dxdt_NEURO  = KNEURO * _pos(Cc) - KNEURO_O * NEURO;
dxdt_CUMCIS = (CL_CIS / V1_CIS) * CIS_C;          // eliminated = delivered, in the limit
dxdt_LBM    = -KCACH * vIL6 / (vIL6 + KIL6C) * LBM + KLBM_REC * (LBM0 - LBM);

double bx = _pos(vBILI - 1.2);
double lbm_loss = _pos(1.0 - LBM / LBM0);
double ps_tgt = 0.6 + 1.7 * bx / (bx + 5.0) + 1.8 * vCHOL / (vCHOL + 0.8)
                + 3.3 * lbm_loss + 1.2 * (TT + vTM) / (TT + vTM + 900.0)
                + 0.9 * _pos(IRAE) + 0.5 * NEURO / (NEURO + 2.0);
if (ps_tgt > 4.0) ps_tgt = 4.0;
dxdt_PS = KPS * (ps_tgt - PS);

// ================= biomarkers ===============================================
dxdt_CA199 = KCA * (CA0 + CA_TUM * (TT + vTM) + CA_BILI * obsr * obsr - CA199);
dxdt_CTDNA = KCT * (CT_SHED * (TT + vTM) * (1.0 + 3.0 * vTR / TTs) - CTDNA);
dxdt_HG2   = KHG * (HG0 * (1.0 + 9.0 * IDH1 * (1.0 - 0.96 * occ_ivo)) - HG2);
dxdt_PHOS  = KPHOS * (PHOS0 + ((FGI_MG > 0.0) ? EMAX_PHO * occ_S : 0.0) - PHOS);
dxdt_IRAE  = ((DUR_MG > 0.0) ? KIRAE_ON * durocc : 0.0) - KIRAE_OF * IRAE;

// ================= the two hazards ==========================================
double ht = HT0 + HT_T * (TT + vTM) / LIVVOL + HT_FLR * _pos(FLRCRIT - vFLR)
            + HT_CACH * lbm_loss;
double hb = HB0 + HB_CH * vCHOL + HB_ALBI * _pos(albi - ALBI_REF);
dxdt_CUMHT = ht;
dxdt_CUMHB = hb;
dxdt_SURV  = -(ht + hb) * _pos(SURV);

dxdt_RDI   = 0.0;     // filled by $EVENT boluses
dxdt_NDOSE = 0.0;

$TABLE
double TTOT   = _pos(TS) + _pos(TP) + _pos(TR);
double SLD    = pow((TTOT > 1e-9 ? TTOT : 1e-9) / TT0, 1.0 / 3.0);
double PERSFR = TTOT > 1e-9 ? _pos(TP) / TTOT : 0.0;
double RESFR  = TTOT > 1e-9 ? _pos(TR) / TTOT : 0.0;
double ALBI   = 0.66 * log10(_flr(BILI, 0.10) * 17.1) - 0.085 * (_flr(ALB, 1.0) * 10.0);
double ALBIG  = (ALBI <= -2.60) ? 1.0 : ((ALBI <= -1.39) ? 2.0 : 3.0);
double HAZT   = HT0 + HT_T * (TTOT + _pos(TMET)) / LIVVOL
                + HT_FLR * _pos(FLRCRIT - _flr(FLR, FLR_MIN))
                + HT_CACH * _pos(1.0 - LBM / LBM0);
double HAZB   = HB0 + HB_CH * _pos(CHOLI) + HB_ALBI * _pos(ALBI - ALBI_REF);
double HAZFR  = (HAZT + HAZB) > 0 ? HAZB / (HAZT + HAZB) : 0.0;
double GBILI  = (GATE_ON > 0.5) ? 1.0 / (1.0 + pow(_flr(BILI,0.10) / BILI50, HB_GATE)) : 1.0;
double GANC   = (GATE_ON > 0.5) ? 1.0 / (1.0 + pow(ANC50 / _flr(ANC,0.02), HA_GATE)) : 1.0;
double GPS    = gate_ps(GATE_ON, PS, PS50, HP_GATE);
double GCRCL  = gate_cr(GATE_ON, CRCL, CRCL50, HC_GATE);
double GATE   = GBILI * GANC * GPS;
double RDI_PC = (NDOSE > 1e-9) ? 100.0 * RDI / NDOSE : 100.0;
double TPROG  = tprog_g;
double BEST   = best_g;
double NREV   = nrev_g;
double CIVO   = IVO_C / V_IVO;
double CFGI   = FGI_C / V_FGI;

$CAPTURE @annotated
TTOT   : Total tumour volume (cm3)
SLD    : RECIST relative sum of diameters
PERSFR : Persister fraction of the tumour
RESFR  : FGFR2-mutant clone fraction of the tumour
ALBI   : ALBI score
ALBIG  : ALBI grade
HAZT   : Instantaneous tumour hazard (1/d)
HAZB   : Instantaneous biliary hazard (1/d)
HAZFR  : Fraction of the total hazard that is biliary
GBILI  : Rule 1 gate (bilirubin)
GANC   : Rule 2 gate (neutrophils)
GPS    : Rule 4 gate (performance status)
GCRCL  : Rule 3 gate (renal, cisplatin only)
GATE   : Combined chemotherapy gate
RDI_PC : Delivered relative dose intensity (%)
TPROG  : Progression or relapse day (-1 = none yet)
BEST   : Best relative SLD so far
NREV   : Number of stent exchanges
CIVO   : Ivosidenib plasma concentration (mg/L)
CFGI   : FGFR inhibitor plasma concentration (mg/L)
'

mod <- mcode_cache("cca_qsp_v11", code)

# =============================================================================
#  REGIMENS AND SCENARIOS
#  Every administration is scheduled and gated inside the model ($EVENT), so a
#  scenario is only a parameter list.  Simulate on an integer-day grid.
# =============================================================================
STENT_SEMS    <- list(KOCC = 0.0029)          # uncovered SEMS, t1/2 ~ 240 d
STENT_PLASTIC <- list(KOCC = 0.0077)          # plastic,        t1/2 ~  90 d
GEMCIS        <- list(GEM_MGM2 = 1000, CIS_MGM2 = 25, NCYCLE = 8, K_2L = 0.010)
PEMIGATINIB   <- list(FGI_MG = 13.5, FGI_ON = 14, FGI_OFF = 7, COVAL = 0, RHO = 0.05,
                      KA_FGI = 12, CL_FGI = 254, V_FGI = 235)
PEMI_CONT     <- modifyList(PEMIGATINIB, list(FGI_ON = 1, FGI_OFF = 0))
# futibatinib label: CL/F 20 L/h, V/F 66 L, tmax ~1-1.2 h, t1/2 ~2.9 h
FUTIBATINIB   <- list(FGI_MG = 20, FGI_ON = 1, FGI_OFF = 0, COVAL = 1, RHO = 0.45,
                      KA_FGI = 24, CL_FGI = 480, V_FGI = 66)
ADV           <- list(FHILAR = 0.72)
ICCA_FGFR     <- list(FHILAR = 0.16, FGFR2 = 1)
ICCA_IDH      <- list(FHILAR = 0.16, IDH1 = 1)

sc <- function(...) do.call(c, list(...))
SCENARIOS <- list(
  S1  = list(name = "S1  Best supportive care + biliary drainage",
             over = ADV, reg = STENT_SEMS),
  S2  = list(name = "S2  Gemcitabine/cisplatin (ABC-02)",
             over = ADV, reg = sc(STENT_SEMS, GEMCIS)),
  S3  = list(name = "S3  Gem/cis + durvalumab (TOPAZ-1)",
             over = ADV, reg = sc(STENT_SEMS, GEMCIS, list(DUR_MG = 1500))),
  S4  = list(name = "S4  Gem/cis + durva, drainage delayed 60 d, no exchange",
             over = ADV, reg = sc(STENT_SEMS, GEMCIS, list(DUR_MG = 1500, PATN0 = 0,
                                                     STENT_DAY = 60, REVISE = 0))),
  S5  = list(name = "S5  Gem/cis, plastic stent instead of metal",
             over = ADV, reg = sc(STENT_PLASTIC, GEMCIS)),
  S6  = list(name = "S6  Pemigatinib 13.5 mg 14/7 (FGFR2 fusion)",
             over = ICCA_FGFR, reg = sc(STENT_SEMS, PEMIGATINIB)),
  S7  = list(name = "S7  Futibatinib 20 mg continuous (FGFR2 fusion)",
             over = ICCA_FGFR, reg = sc(STENT_SEMS, FUTIBATINIB)),
  S8  = list(name = "S8  Ivosidenib 500 mg (IDH1 mutant)",
             over = ICCA_IDH, reg = sc(STENT_SEMS, list(IVO_MG = 500))),
  S8P = list(name = "S8P Placebo (IDH1 mutant, ClarIDHy control)",
             over = ICCA_IDH, reg = STENT_SEMS),
  S11 = list(name = "S11 Pemigatinib continuous (no 1-week break), a prediction",
             over = ICCA_FGFR, reg = sc(STENT_SEMS, PEMI_CONT)),
  S9  = list(name = "S9  R0 resection + adjuvant capecitabine (BILCAP)",
             over = ADV, reg = sc(STENT_SEMS, list(RESECT = 0.9999, CAP_MGM2 = 1250,
                                                  CAP_DAYS = 180)), tend = 2400),
  S10 = list(name = "S10 R0 resection, observation (BILCAP control)",
             over = ADV, reg = sc(STENT_SEMS, list(RESECT = 0.9999)), tend = 2400)
)
FALSIFIERS <- list(
  F1 = list(name = "F1  GATE_ON = 0 on S4",
            over = c(ADV, list(GATE_ON = 0)), reg = SCENARIOS$S4$reg),
  F2 = list(name = "F2  MU_RES = 0 on S6",
            over = c(ICCA_FGFR, list(MU_RES = 0)), reg = SCENARIOS$S6$reg),
  F3 = list(name = "F3  PI_IMMUNE = 1 on S3",
            over = ADV, reg = SCENARIOS$S3$reg, pi_immune = 1),
  F4 = list(name = "F4  FPEN_MIN = 1 on S2",
            over = c(ADV, list(FPEN_MIN = 1)), reg = SCENARIOS$S2$reg)
)

# single representative patient
sim_patient <- function(par = list(), tend = 1100, delta = 1, ...) {
  m <- param(mod, par)
  as.data.frame(mrgsim(m, end = tend, delta = delta, ...))
}

# =============================================================================
#  VIRTUAL POPULATION
#  Deterministic quasi-random (Halton) covariates, as in the Python twin.
#  layout = "v1"   reproduces the twin exactly, including its re-use of the
#                  same Halton dimension for unrelated covariates
#                  (CIRC0 with FHILAR, CRCL0 with KOBS, TT0 with HT_T).
#  layout = "v1.1" gives every covariate its own dimension (default).
#  Population survival is the MEAN of individual S(t); median OS is where the
#  mean curve crosses 0.5.  PFS is the mean of S(t) x 1(t < progression).
#  ORR: best relative SLD <= 0.70 among patients alive (S > 0.5) at day 42.
# =============================================================================
halton <- function(i, b) {
  vapply(i, function(k) { f <- 1; r <- 0
    while (k > 0) { f <- f / b; r <- r + f * (k %% b); k <- k %/% b }
    r }, numeric(1))
}
lnf <- function(z, cv) { s <- sqrt(log(1 + cv^2)); exp(-0.5 * s^2 + s * z) }

make_idata <- function(n = 120, over = list(), pi_immune = 0.22, layout = "v1.1") {
  i <- seq_len(n)
  z <- function(b) qnorm(halton(i, b))
  P <- modifyList(as.list(param(mod)), over)
  if (layout == "v1") {
    z1 <- z(2); z2 <- z(3); z3 <- z(5); z4 <- z(7); z5 <- z(11); z6 <- z(13)
    zc <- z2; zr <- z3; zt <- z4; uim <- halton(i, 17)
  } else {
    z1 <- z(2); z2 <- z(3); z3 <- z(5); z4 <- z(7); z5 <- z(11); z6 <- z(13)
    zc <- z(19); zr <- z(23); zt <- z(29); uim <- halton(i, 17)
  }
  data.frame(
    ID     = i,
    LAM0   = P$LAM0 * lnf(z1, 0.30),
    FHILAR = pmin(0.97, pmax(0.04, P$FHILAR * lnf(z2, 0.22))),
    KOBS   = P$KOBS * lnf(z3, 0.30),
    HT_T   = P$HT_T * lnf(z4, 0.35),
    HB_CH  = P$HB_CH * lnf(z5, 0.40),
    K_GEM  = P$K_GEM * lnf(z6, 0.42),
    K_CIS  = P$K_CIS * lnf(z6, 0.42),
    KFGF_K = P$KFGF_K * lnf(z6, 0.42),
    CIRC0  = P$CIRC0 * lnf(zc, 0.20),
    CRCL0  = P$CRCL0 * lnf(zr, 0.22),
    IMMENG = as.numeric(uim < pi_immune),
    TT0    = 100 * lnf(zt, 0.55)
  )
}

curve_cross <- function(time, y, level = 0.5) {
  k <- which(y <= level)[1]
  if (is.na(k) || k == 1) return(NA_real_)
  time[k - 1] + (y[k - 1] - level) / (y[k - 1] - y[k]) * (time[k] - time[k - 1])
}

run_population <- function(over = list(), reg = list(), n = 120, pi_immune = 0.22,
                           tend = 1100, layout = "v1.1", par = list(),
                           keep_curves = FALSE) {
  idata <- make_idata(n, over, pi_immune, layout)
  m <- param(mod, modifyList(modifyList(over[setdiff(names(over), names(idata))], reg), par))
  out <- mrgsim(m, idata = idata, end = tend, delta = 1,
                Req = c("SURV", "TPROG", "BEST", "RDI_PC", "ANC", "NREV"),
                output = "df")
  per <- out %>% group_by(ID) %>%
    summarise(tprog = { tp <- TPROG[TPROG >= 0]; if (length(tp)) min(tp) else Inf },
              best = min(BEST), s42 = SURV[time == 42], rdi = last(RDI_PC),
              nrev = max(NREV), .groups = "drop")
  out <- left_join(out, per[, c("ID", "tprog")], by = "ID")
  cur <- out %>% group_by(time) %>%
    summarise(OS = mean(SURV), PFS = mean(SURV * (time < tprog)), .groups = "drop")
  resected <- isTRUE((reg$RESECT %||% 0) > 0.5)
  ev <- per$s42 > 0.5
  res <- list(
    mOS  = curve_cross(cur$time, cur$OS) / 30.44,
    mPFS = curve_cross(cur$time, cur$PFS) / 30.44,
    ORR  = if (!resected && any(ev)) 100 * mean(per$best[ev] <= 0.70) else NA_real_,
    OS6  = 100 * cur$OS[cur$time == 183],
    OS12 = 100 * cur$OS[cur$time == 365],
    OS24 = 100 * cur$OS[cur$time == 730],
    RDI  = if (!is.null(reg$NCYCLE) && reg$NCYCLE > 0) mean(per$rdi) else NA_real_,
    NREV = mean(per$nrev))
  if (keep_curves) res$curves <- cur
  res
}
`%||%` <- function(a, b) if (is.null(a)) b else a

run_scenario <- function(s, n = 120, layout = "v1.1", par = list(), ...)
  run_population(s$over, s$reg, n = n, pi_immune = s$pi_immune %||% 0.22,
                 tend = s$tend %||% 1100, layout = layout, par = par, ...)

fmt_row <- function(name, r)
  sprintf("%-60s mOS %5.1f | mPFS %5.1f | ORR %5.1f%% | 12m %5.1f%% | 24m %5.1f%% | RDI %s",
          name, r$mOS, r$mPFS, r$ORR, r$OS12, r$OS24,
          ifelse(is.na(r$RDI), "  --", sprintf("%3.0f%%", r$RDI)))

if (interactive() && !exists("CCA_NO_DEMO")) {
  message("Cholangiocarcinoma QSP model v1.1 — 54 ODEs")
  message(fmt_row(SCENARIOS$S2$name, run_scenario(SCENARIOS$S2)))
}
