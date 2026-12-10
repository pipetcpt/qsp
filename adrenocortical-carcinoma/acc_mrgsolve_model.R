## ===========================================================================
##  acc_mrgsolve_model.R
##  Adrenocortical Carcinoma (ACC) — QSP model
##  부신피질암 정량적 시스템 약리학 모델
##
##  ORGANISING THESIS
##  -----------------
##  Plasma mitotane is not a dose. It is the OVERFLOW of a slowly filling
##  lipid depot. For a constant intake the trough obeys
##
##      Cp(t) = (D*F/CL) * [1 - exp(-t*CL/Vss)]
##               \______/   \____________________/
##                WHERE            WHEN
##
##  with Vss ~ 6,000 L (CV 81.5%, Arshad 2018) — overwhelmingly ADIPOSE.
##  Efficacy is a threshold on Cp (>= 14 mg/L). Neurotoxicity is a SECOND
##  threshold on the SAME Cp (> 20 mg/L). And the same exposure induces
##  CYP3A4 four-fold, which destroys (a) etoposide, (b) hydrocortisone and
##  (c) mitotane's own clearance.
##
##  ONE state variable (mitotane in fat), THREE opposed reads. Six results
##  follow arithmetically rather than by assertion — see README.md and the
##  scenario block at the bottom of this file:
##
##    A. Fat sets WHEN, not WHERE. Doubling adipose mass leaves
##       Css = D*F/CL untouched and roughly doubles tau = Vss/CL.
##    B. The dose-regimen RCT randomised the SMALLER variable: one SD of
##       body composition moves time-to-target more than doubling the dose.
##    C. Hypercortisolism grows fat, so the disease lengthens its own
##       treatment delay (a feedback on the CLOCK, not the set-point).
##    D. EDP-M is weakest where mitotane is strongest (shared state var).
##    E. Total cortisol lies: CBG doubles, so free falls while total reads
##       reassuringly normal — and hydrocortisone CL doubles at the same
##       time. Two independent errors, same direction.
##    F. Cortisol is an immunosuppressant the tumour makes itself, so
##       PD-1 blockade fails in the secreting subset.
##
##  MODEL SIZE
##  ----------
##    52 ODE compartments · 148 parameters · 18 therapy scenarios ·
##    virtual-population layer · closed-form cross-check
##
##  UNITS
##  -----
##    time            days
##    mitotane        mg (amount) / mg/L (concentration)
##    cortisol        ug/dL (clinical units); volumes in dL
##    tumour          mL (1 mL ~ 1 g)
##    etoposide etc.  mg / mg/L
##    ACTH, DHEAS, ALDO, IGF2, immune states, organ states: relative to
##                    healthy baseline = 1 unless noted
##
##  CALIBRATION TARGETS (see acc_references.md for the numbered sources)
##  --------------------------------------------------------------------
##    Mitotane apparent Vss ~ 6,086 L, CV 81.5%; 1-cmt popPK with linear
##      enzyme autoinduction; first TDM advised day 16          [Arshad 2018]
##    Therapeutic window 14-20 mg/L; >20 mg/L neurotoxicity     [Terzolo 2013]
##    Terminal t1/2 18-160 d (median ~50-60 d)                  [Corso 2021]
##    High-dose vs low-dose start: popPK favours high dose, RCT
##      found no significant difference (n small, IIV huge)      [Kerkhofs 2013]
##    FIRM-ACT EDP-M: ORR 23.2%, PFS 5.0 mo; Sz-M ORR 9.2%,
##      PFS 2.1 mo; OS 14.8 vs 12.0 mo (NS)                     [Fassnacht 2012]
##    Mitotane induces CYP3A4 strongly and durably              [Kroiss 2011]
##    Hydrocortisone requirement roughly doubles                 [Chortis 2013]
##    CBG and SHBG roughly double (oestrogenic action)          [Nader 2006]
##    SOAT1 inhibition -> free cholesterol/oxysterol -> ER
##      stress -> apoptosis (the adrenolytic mechanism)          [Sbiera 2015]
##    Linsitinib phase 3 negative despite IGF2 in ~90%          [Fassnacht 2015]
##    Pembrolizumab ORR ~14-23%                                 [Habra 2019, Raj 2020]
##    Glucocorticoid excess depletes tumour-infiltrating
##      lymphocytes and worsens prognosis                        [Landwehr 2020]
##
##  IMPORTANT: this is an educational / research QSP model. Several
##  couplings (notably the etoposide induction factor, which is inferred
##  from the CYP3A4 induction magnitude and etoposide's CYP3A4-metabolised
##  fraction rather than measured directly in a mitotane-etoposide
##  interaction study) are stated assumptions, flagged inline as ASSUMED.
##  Do not use for clinical decisions.
## ===========================================================================

library(mrgsolve)
suppressMessages(library(dplyr))

acc_code <- '
$PARAM @annotated
// ---------------- patient / body composition -----------------------------
WT0      :  80   : Body weight (kg)
FATKG0   :  22   : Baseline adipose mass (kg) - reference BMI ~27
BSA      : 1.85  : Body surface area (m2)
ALBU     : 4.0   : Serum albumin (g/dL)
SECRETOR :  0    : Cortisol-secreting phenotype (1 yes / 0 no) - v2 default 0; v1 default 1 made every unlabelled scenario a secretor

// ---------------- mitotane PK --------------------------------------------
MITF     : 0.35  : Mitotane bioavailability - fasting
FMEALMAX : 0.55  : Bioavailability with high-fat meal
MEALFAT  :  1    : Taken with fatty meal (1) or fasting (0)
KAMIT    : 4.0   : Mitotane absorption rate (1/day)
V1MIT    : 400   : Mitotane central volume - blood + rapidly-equilibrating lean tissue (L)
CLMIT0   :  60   : Mitotane baseline (uninduced) apparent clearance (L/day) - CAL to Kerkhofs 2013 12-week AUC and max levels (v1 48 gave ~20% too much exposure)
QADI     : 900   : Mitotane central<->depot intercompartmental clearance (L/day)
VLEANTIS : 1100  : Non-adipose tissue distribution volume (L)
KPFAT    : 203   : Adipose partition volume per kg fat (L/kg)
FMIND    : 0.35  : Fraction of mitotane CL that is autoinducible
KE0ADR   : 0.50  : Adrenal/tumour effect-site equilibration (1/day)
KE0CNS   : 1.00  : CNS effect-site equilibration (1/day)

// ---------------- CYP3A4 induction ---------------------------------------
KENZ     : 0.15  : CYP3A4 activity turnover (1/day) - t1/2 ~4.6 d
EMAXIND  : 4.5   : Maximum fold-induction above baseline
EC50IND  : 8.0   : Mitotane conc for half-maximal induction (mg/L)
INDON    :  1    : Global induction switch (1 on / 0 off)
INDVIC   :  1    : Victim-drug induction switch - gates the etoposide/cortisol clearance effect only, leaving mitotane autoinduction intact

// ---------------- binding proteins ---------------------------------------
BMAXCBG0 :  22   : CBG binding capacity at baseline (ug/dL)
KDCBG    : 0.90  : CBG dissociation constant (ug/dL)
FALB     : 1.60  : Albumin linear binding coefficient
KCBG     : 0.05  : CBG turnover (1/day)
EMAXCBG  : 1.30  : Max fractional rise in CBG (-> ~2.3x)
EC50CBG  : 10.0  : Mitotane conc for half-maximal CBG rise (mg/L)
KSHBG    : 0.05  : SHBG turnover (1/day)
EMAXSHBG : 1.20  : Max fractional rise in SHBG

// ---------------- steroidogenesis / HPA ----------------------------------
VCORT    : 340   : Cortisol distribution volume (dL)
SYNNORM  : 10000 : Normal adrenal cortisol production (ug/day)
SYNTUM   : 60000 : Max autonomous tumour cortisol production (ug/day)
CLCORT0  : 44440 : Cortisol clearance on FREE conc basis (dL/day)
FMHC     : 0.45  : Fraction of cortisol CL that is CYP3A4-inducible
IC50ENZ  : 10.0  : Mitotane conc for 50% steroidogenic enzyme block (mg/L)
HENZ     : 1.50  : Hill coefficient - enzyme block
KACTH    : 6.0   : ACTH turnover (1/day)
IC50FB   : 0.225 : Free cortisol for 50% ACTH suppression (ug/dL)
HFB      : 2.0   : Hill coefficient - ACTH feedback
KADRREG  : 0.002 : Normal adrenal regrowth rate (1/day) - near-permanent loss
KLYS     : 0.035 : Max adrenolytic rate (1/day)
EC50LYS  : 14.0  : Mitotane effect-site conc for half-max adrenolysis (mg/L)
HLYS     : 3.0   : Hill coefficient - adrenolysis (threshold-like)
KSTCAP   : 0.02  : Tumour steroidogenic capacity turnover (1/day)
KGR      : 0.50  : GR occupancy equilibration (1/day)
EC50GR   : 0.60  : Free cortisol for half-max GR occupancy (ug/dL)
KDHEAS   : 0.08  : DHEAS turnover (1/day)
KOHP     : 0.50  : 17-OH-progesterone turnover (1/day)
KALDO    : 0.20  : Aldosterone turnover (1/day)
FGLOM    : 0.35  : Fraction of glomerulosa spared from adrenolysis

// ---------------- hydrocortisone replacement -----------------------------
FHC      : 0.95  : Hydrocortisone oral bioavailability
KAHC     :  30   : Hydrocortisone absorption rate (1/day)

// ---------------- body composition / GC end-organ ------------------------
KFAT     : 0.012 : Adipose mass turnover (1/day) - t1/2 ~58 d
AFAT     : 0.35  : Max fractional fat gain from GC excess
KMUSC    : 0.02  : Muscle mass turnover (1/day)
AMUSC    : 0.35  : Max fractional muscle loss from GC excess
KBMD     : 0.002 : BMD turnover (1/day)
ABMD     : 0.25  : Max fractional BMD loss from GC excess

// ---------------- tumour --------------------------------------------------
KGROW    : 0.0036 : Gompertz growth rate constant (1/day) - CAL jointly with the kill slopes: Sz-M PFS 2.1 mo, GALACTIC linsitinib = placebo; v1 0.0047
TVMAX    : 20000 : Carrying capacity (mL)
TUM0     : 120   : Initial sensitive tumour volume (mL)
TUMREF   : 122   : Reference tumour volume for secretory output and IGF2 release (mL) - the typical presenting burden; TFRAC = 1 here
TUMR0    : 2.0   : Initial resistant clone volume (mL)
KRES     : 2e-4  : Selection flux into the resistant clone (1/day)
FRESK    : 0.12  : Residual chemo sensitivity of the resistant clone
SLPMIT   : 0.011 : Mitotane cytotoxic slope (1/day per unit Hill effect) - CAL with IIV (log-SD 1.4): Megerle 2018 ORR 20.5 %, PFS 4.1 mo
EC50MITK : 16.0  : Mitotane effect-site conc for half-max tumour kill (mg/L)
HMITK    : 3.0   : Hill coefficient - mitotane tumour kill
SLPETO   : 0.042 : Etoposide kill slope (1/day per mg/L) - CAL (EDP-M ORR 23.2 %, PFS 5.0 mo; v1 0.35 gave ORR ~88 %)
SLPDOX   : 0.066 : Doxorubicin kill slope (1/day per mg/L) - CAL with etoposide/cisplatin
SLPCIS   : 0.053 : Cisplatin kill slope (1/day per mg/L) - CAL with etoposide/doxorubicin
SLPSZ    : 0.004 : Streptozotocin kill slope (1/day per mg/L) - CAL: Sz-M ORR 9.2 %, PFS 2.1 mo
SLPIMM   : 0.010 : Immune kill slope (1/day per unit effector activity)
MDR1     : 1.6   : Constitutive ABCB1 efflux factor in ACC (P-gp highly expressed, Bates 1991)
PGPMIT   : 0.0   : Signed tumour P-gp modulation by mitotane at saturation: < 0 inhibition (Bates 1991, ACC cells), > 0 induction (Theile 2015, ABCB1 3.4x via PXR, no inhibition of P-gp function). Default 0 because the evidence conflicts; v1 hard-wired induction
IC50PGP  : 10.0  : Mitotane effect-site conc for half-max P-gp modulation (mg/L) - ASSUMED
CHEMS    : 1.0   : Patient-level cytotoxic sensitivity multiplier (IIV in virtual trials)

// ---------------- etoposide ----------------------------------------------
CLETO0   :  67   : Etoposide clearance (L/day at BSA 1.85)
V1ETO    :  10   : Etoposide central volume (L)
QETO     :  60   : Etoposide intercompartmental clearance (L/day)
V2ETO    :  12   : Etoposide peripheral volume (L)
FM3A4ETO : 0.35  : ASSUMED CYP3A4-metabolised fraction of etoposide

// ---------------- doxorubicin --------------------------------------------
CLDOX    : 1300  : Doxorubicin clearance (L/day)
V1DOX    :  25   : Doxorubicin central volume (L)
QDOX     : 900   : Doxorubicin intercompartmental clearance (L/day)
V2DOX    : 1600  : Doxorubicin peripheral volume (L)

// ---------------- cisplatin ----------------------------------------------
CLCIS    : 500   : Free cisplatin clearance (L/day)
V1CIS    :  20   : Free cisplatin volume (L)
KBIND    :  35   : Irreversible protein binding rate (1/day)

// ---------------- streptozotocin ----------------------------------------
CLSZ     : 700   : Streptozotocin clearance (L/day)
V1SZ     :  25   : Streptozotocin volume (L)

// ---------------- pembrolizumab -----------------------------------------
CLPEM    : 0.22  : Pembrolizumab clearance (L/day)
V1PEM    : 7.4   : Pembrolizumab volume (L)
KDPEM    : 0.05  : Apparent PD-1 binding constant (mg/L)
EMAXPD1  : 0.2   : Max increase in effector drive from PD-1 blockade at TMBFAC = 1 - CAL with heavy-tailed TMBFAC (log-SD 2.0): ORR 14-23 %

// ---------------- linsitinib / IGF axis ---------------------------------
CLLIN    : 150   : Linsitinib clearance (L/day) - Css ~0.9 mg/L on 150 mg BID
V1LIN    : 400   : Linsitinib volume (L)
KALIN    :  12   : Linsitinib absorption rate (1/day)
FLIN     : 0.45  : Linsitinib bioavailability
IC50R1   : 0.25  : Linsitinib IC50 at IGF1R (mg/L)
IC50RA   : 1.50  : Linsitinib IC50 at tumour IR-A (mitogenic, IGF2-avid)
IC50RB   : 0.35  : Linsitinib IC50 at metabolic IR-B - more sensitive than tumour IR-A, so hyperglycaemia arrives before antitumour effect
KIGF2    : 0.20  : IGF2 turnover (1/day)
KSIG     : 0.80  : IGF/AKT/mTOR signalling turnover (1/day)
WIGF     : 0.50  : Weight of IGF2-IGF1R input to proliferation drive
WINS     : 0.50  : Weight of insulin-IRA input to proliferation drive
APROLIF  : 0.30  : Fractional change in growth rate per unit IGF signalling - ACC growth is NOT IGF-limited, which is half the reason GALACTIC failed

// ---------------- glucose / insulin -------------------------------------
VGLU     : 100   : Glucose distribution volume (dL)
GPROD    : 11000 : Hepatic glucose production (mg/day)
AGLUGR   : 0.55  : Max fractional rise in glucose production from GC excess
GUPT     : 64.6  : Glucose disposal coefficient (dL/day) - set so GLU 92 mg/dL is a fixed point at INS 1
SIINS    : 0.85  : Insulin sensitivity coefficient
VINS     : 50    : Insulin distribution volume (dL)
KINS     :  75   : Beta-cell secretory gain - set so INS = 1 at GLU = 92
GTHR     : 80    : Glucose threshold for insulin secretion (mg/dL)
CLINS    : 900   : Insulin clearance (dL/day)
KBCELL   : 0.030 : Streptozotocin beta-cell toxicity slope (1/day per mg/L)

// ---------------- immune -------------------------------------------------
KTEFF    : 0.10  : Effector T-cell turnover (1/day)
KTREG    : 0.08  : Treg / MDSC turnover (1/day)
GCIC50   : 1.0   : GR occupancy for 50 % T-cell suppression - v2 1.0 (v1 0.55 abolished every response in secretors; Habra 2019 saw a PR in a cortisol-producing ACC)
HGC      : 2.0   : Hill coefficient - GC immunosuppression
ATREG    : 0.40  : Max fractional Treg expansion from GC excess - ASSUMED (v1 0.80)
TMBFAC   : 1.0   : Patient immunogenicity (neoantigen/TMB/MMR) - scales the PD-1 increment only; heavy-tailed IIV in virtual trials

// ---------------- neutrophils (Friberg) ---------------------------------
CIRC0    : 4.5   : Baseline neutrophil count (10^9/L)
MTTN     : 5.4   : Mean transit time (days)
GAMN     : 0.17  : Feedback exponent
SLPNETO  : 0.90  : Etoposide myelosuppression slope (per mg/L)
SLPNDOX  : 1.40  : Doxorubicin myelosuppression slope (per mg/L)

// ---------------- toxicity ------------------------------------------------
KNTOX    : 0.10  : CNS injury turnover (1/day)
CNSTHR   : 24.0  : CNS injury EC50 (mg/L) - above the clinical 20 mg/L alert level so 20 sits on the rising limb
HNTOX    : 8.0   : Hill coefficient - CNS threshold steepness
KALT     : 0.10  : ALT turnover (1/day)
ALT0     : 25    : Baseline ALT (U/L)
AALT     : 2.2   : Max fold rise in ALT
EC50ALT  : 14.0  : Mitotane conc for half-max hepatic effect (mg/L)
KFT4     : 0.06  : Free T4 turnover (1/day)
FT40     : 1.20  : Baseline free T4 (ng/dL)
AFT4     : 0.45  : Max fractional free T4 suppression
EC50FT4  : 12.0  : Mitotane conc for half-max FT4 suppression (mg/L)
LT4SUP   :  0    : Levothyroxine replacement (0-1 fractional restoration)
KLVREC   : 0.004 : LVEF recovery rate (1/day)
LVEF0    : 62    : Baseline LVEF (%)
KLVDOX   : 8.00  : Doxorubicin LVEF slope (per mg/L per day)
DOXTHR   : 400   : Cumulative anthracycline inflection (mg/m2)
KGFRREC  : 0.010 : eGFR recovery rate (1/day)
GFR0     : 92    : Baseline eGFR (mL/min/1.73m2)
AGFRCIS  : 0.30  : Max fractional eGFR loss from cumulative platinum
CIS50    : 900   : Cumulative bound platinum for half-max eGFR loss (mg)
HAZAI    : 0.030 : Adrenal crisis hazard scale (1/day)
CFADQ    : 0.16  : Free cortisol considered adequate (ug/dL)

$CMT @annotated
MITG   : Mitotane gut depot (mg)
MITC   : Mitotane central (mg)
MITA   : Mitotane ADIPOSE DEPOT (mg)
MITE   : Mitotane adrenal/tumour effect site (mg/L)
MITN   : Mitotane CNS effect site (mg/L)
ENZ    : CYP3A4 relative activity (baseline 1)
CBG    : CBG relative abundance (baseline 1)
SHBG   : SHBG relative abundance (baseline 1)
ETOC   : Etoposide central (mg)
ETOP   : Etoposide peripheral (mg)
DOXC   : Doxorubicin central (mg)
DOXP   : Doxorubicin peripheral (mg)
DOXCUM : Cumulative anthracycline (mg/m2)
CISC   : Free cisplatin (mg)
CISP   : Bound platinum (mg)
SZC    : Streptozotocin (mg)
HCG    : Hydrocortisone gut depot (ug)
PEMC   : Pembrolizumab central (mg)
LING   : Linsitinib gut depot (mg)
LINC   : Linsitinib central (mg)
TUMS   : Sensitive tumour volume (mL)
TUMR   : Resistant clone volume (mL)
STCAP  : Tumour steroidogenic capacity (relative)
ADRN   : Normal adrenal cortex mass (relative)
CORT   : Total plasma cortisol (ug/dL)
ACTH   : Plasma ACTH (relative)
GRO    : Glucocorticoid receptor occupancy (0-1)
DHEAS  : DHEA-S (relative)
OHP17  : 17-OH-progesterone (relative)
ALDO   : Aldosterone (relative)
FATKG  : Adipose mass (kg)
MUSC   : Muscle mass (relative)
BMD    : Bone mineral density (relative)
IGF2   : IGF2 (relative)
IGFSIG : IGF/AKT/mTOR signalling (relative)
GLU    : Plasma glucose (mg/dL)
INS    : Plasma insulin (relative)
TEFF   : Effector CD8 T-cell activity (relative)
TREG   : Treg / MDSC activity (relative)
PROLN  : Neutrophil progenitors (10^9/L)
TR1N   : Neutrophil transit 1 (10^9/L)
TR2N   : Neutrophil transit 2 (10^9/L)
TR3N   : Neutrophil transit 3 (10^9/L)
CIRCN  : Circulating neutrophils (10^9/L)
NTOX   : Cumulative CNS injury score (0-1)
ALT    : ALT (U/L)
FT4    : Free T4 (ng/dL)
LVEF   : LVEF (%)
GFR    : eGFR (mL/min/1.73m2)
AIHAZ  : Cumulative adrenal crisis hazard
AUCMIT : Cumulative mitotane AUC (mg/L*day)
TIW    : Cumulative time in therapeutic window (days)

$MAIN
// ---- initial conditions -------------------------------------------------
ENZ_0    = 1.0;
CBG_0    = 1.0;
SHBG_0   = 1.0;
TUMS_0   = TUM0;
TUMR_0   = TUMR0;
STCAP_0  = 1.0;
if (ADRN_0 <= 0.0) ADRN_0 = 1.0;   // init() override kept (presenting state)
if (ACTH_0 <= 0.0) ACTH_0 = 1.0;   // init() override kept (presenting state)
if (DHEAS_0 <= 0.0) DHEAS_0 = 1.0;   // init() override kept (presenting state)
if (OHP17_0 <= 0.0) OHP17_0 = 1.0;   // init() override kept (presenting state)
if (ALDO_0 <= 0.0) ALDO_0 = 1.0;   // init() override kept (presenting state)
if (FATKG_0 <= 0.0) FATKG_0 = FATKG0;   // init() override kept (presenting state)
if (MUSC_0 <= 0.0) MUSC_0 = 1.0;   // init() override kept (presenting state)
if (BMD_0 <= 0.0) BMD_0 = 1.0;   // init() override kept (presenting state)
IGF2_0   = 1.0;
if (IGFSIG_0 <= 0.0) IGFSIG_0 = 1.0;   // init() override kept (presenting state)
if (GLU_0 <= 0.0) GLU_0 = 92.0;   // init() override kept (presenting state)
if (INS_0 <= 0.0) INS_0 = 1.0;   // init() override kept (presenting state)
if (TEFF_0 <= 0.0) TEFF_0 = 1.0;   // init() override kept (presenting state)
if (TREG_0 <= 0.0) TREG_0 = 1.0;   // init() override kept (presenting state)
PROLN_0  = CIRC0;
TR1N_0   = CIRC0;
TR2N_0   = CIRC0;
TR3N_0   = CIRC0;
CIRCN_0  = CIRC0;
ALT_0    = ALT0;
FT4_0    = FT40;
LVEF_0   = LVEF0;
GFR_0    = GFR0;

// Baseline total cortisol: the healthy fixed point (~5 ug/dL daily mean).
// The presenting value of a secretor comes from presenting_init() in R.
if (CORT_0 <= 0.0) CORT_0 = 5.0;
if (GRO_0 <= 0.0) GRO_0 = IC50FB / (EC50GR + IC50FB);   // healthy axis must start AT its fixed point
// v2: states assigned with "if (X_0 <= 0)" keep a value passed by init(),
// which is how run() starts a secretor at its presenting (Cushingoid) state.

// ---- mitotane bioavailability (meal-dependent) --------------------------
double FMIT = MEALFAT > 0.5 ? FMEALMAX : MITF;

// ---- the DEPOT VOLUME: this is where body composition enters ------------
// Vss = V1 + VLEANTIS + KPFAT * FATKG.  At FATKG 22 kg this is
// 400 + 1100 + 4466 = 5966 L, matching the reported apparent Vss ~6,086 L.
double VDEPOT = VLEANTIS + KPFAT * FATKG;

$ODE
// =======================================================================
//  MITOTANE PK — the depot that sets the clock
// =======================================================================
double CMIT   = MITC / V1MIT;                      // plasma mg/L
double CDEP   = MITA / VDEPOT;                     // depot pseudo-conc mg/L
double CLMITt = CLMIT0 * (1.0 + FMIND * (ENZ - 1.0));   // AUTOINDUCTION

dxdt_MITG = -KAMIT * MITG;
dxdt_MITC =  KAMIT * MITG * FMIT
             - CLMITt * CMIT
             - QADI * (CMIT - CDEP);
dxdt_MITA =  QADI * (CMIT - CDEP);

// effect sites
dxdt_MITE = KE0ADR * (CMIT - MITE);
dxdt_MITN = KE0CNS * (CMIT - MITN);

// cumulative exposure and time-in-window bookkeeping
dxdt_AUCMIT = CMIT;
dxdt_TIW    = (CMIT >= 14.0 && CMIT <= 20.0) ? 1.0 : 0.0;

// =======================================================================
//  READ 2 — CYP3A4 INDUCTION (harm #1): one state, four victims
// =======================================================================
double INDDRIVE = INDON * EMAXIND * CMIT / (EC50IND + CMIT);
// ENZV is the induction level SEEN BY VICTIM DRUGS. Gating it separately
// from ENZ lets scenario 08 remove the etoposide interaction WITHOUT also
// removing the mitotane autoinduction (which would change mitotane exposure
// and confound the comparison).
dxdt_ENZ = KENZ * (1.0 + INDDRIVE - ENZ);

// =======================================================================
//  BINDING PROTEINS and the free-cortisol solve (result E)
// =======================================================================
dxdt_CBG  = KCBG  * (1.0 + EMAXCBG  * CMIT / (EC50CBG + CMIT) - CBG);
dxdt_SHBG = KSHBG * (1.0 + EMAXSHBG * CMIT / (EC50CBG + CMIT) - SHBG);

// Free cortisol: CORT = CF*(1+FALB) + Bmax*CF/(Kd+CF)  ->  quadratic in CF
double BMAXC = BMAXCBG0 * CBG;
double aq    = 1.0 + FALB;
double bq    = aq * KDCBG + BMAXC - CORT;
double disc  = bq * bq + 4.0 * aq * CORT * KDCBG;
if (disc < 0.0) disc = 0.0;
double CFREE = (-bq + sqrt(disc)) / (2.0 * aq);
if (CFREE < 1e-8) CFREE = 1e-8;

// =======================================================================
//  READ 1 — MITOTANE PD: fast reversible enzyme block + slow adrenolysis
// =======================================================================
// (a) FAST, REVERSIBLE: steroidogenic enzyme inhibition
double ENZBLK = 1.0 / (1.0 + pow(MITE / IC50ENZ, HENZ));

// (b) SLOW, IRREVERSIBLE: adrenolysis (SOAT1 -> ER stress -> apoptosis)
double LYSD = pow(MITE, HLYS) / (pow(EC50LYS, HLYS) + pow(MITE, HLYS));

dxdt_ADRN  = KADRREG * (ACTH - ADRN) - KLYS * LYSD * ADRN;
dxdt_STCAP = KSTCAP * (1.0 - STCAP)  - KLYS * LYSD * STCAP;

// =======================================================================
//  CORTISOL: two inputs (adrenal + tumour + oral HC), one INDUCED clearance
// =======================================================================
double TUMTOT  = TUMS + TUMR;
// Saturating burden term, = 1 at the REFERENCE tumour volume (TUMREF) and -> 2
// as the burden grows. Secretory output and IGF2 release per unit volume FALL
// as the tumour enlarges (dedifferentiation, necrosis), so neither may scale
// linearly. v2: normalised to a FIXED reference volume, not to each patient
// own TUM0 - with TUM0 in the denominator a 50 mL and a 1,500 mL tumour
// secreted identically at baseline, and in a virtual population with variable
// baseline burden that is wrong.
double TFRAC   = 2.0 * TUMTOT / (TUMTOT + TUMREF);
double SYNADR  = SYNNORM * ADRN * ACTH * ENZBLK;
double SYNTUMf = SYNTUM * SECRETOR * STCAP * TFRAC * ENZBLK;
double ENZV    = 1.0 + INDVIC * (ENZ - 1.0);
double CLCORTt = CLCORT0 * (1.0 - FMHC + FMHC * ENZV);   // INDUCED clearance

dxdt_HCG  = -KAHC * HCG;
dxdt_CORT = (SYNADR + SYNTUMf + KAHC * HCG * FHC - CLCORTt * CFREE) / VCORT;

// ACTH negative feedback (fast)
// Normalised so that ACTH = 1 when free cortisol sits at IC50FB (its normal
// value): a healthy axis must be a FIXED POINT of this equation, not drift.
double ACTHT = 2.0 / (1.0 + pow(CFREE / IC50FB, HFB));
dxdt_ACTH = KACTH * (ACTHT - ACTH);

// GR occupancy -> the effect variable everything downstream reads
dxdt_GRO = KGR * (CFREE / (EC50GR + CFREE) - GRO);
double GRO0 = IC50FB / (EC50GR + IC50FB);       // occupancy at normal free
double GREX = (GRO - GRO0) / GRO0;              // fractional GC excess
if (GREX < -1.0) GREX = -1.0;

// other steroid readouts
dxdt_DHEAS = KDHEAS * (ADRN * ACTH * ENZBLK
                       + SECRETOR * STCAP * TFRAC * ENZBLK - DHEAS);
dxdt_OHP17 = KOHP   * (ADRN * ACTH + SECRETOR * STCAP * TFRAC
                       * (1.0 + 1.8 * (1.0 - ENZBLK)) - OHP17);   // substrate piles up
double GLOMSPARE = FGLOM + (1.0 - FGLOM) * ADRN;
dxdt_ALDO  = KALDO * (GLOMSPARE - ALDO);

// =======================================================================
//  RESULT C — the feedback on the CLOCK: cortisol builds the depot
// =======================================================================
double FATT = FATKG0 * (1.0 + AFAT * (GREX > 0 ? GREX/(1.0+GREX) : 0.0));
dxdt_FATKG = KFAT * (FATT - FATKG);

dxdt_MUSC = KMUSC * (1.0 - AMUSC * (GREX > 0 ? GREX/(1.0+GREX) : 0.0) - MUSC);
dxdt_BMD  = KBMD  * (1.0 - ABMD  * (GREX > 0 ? GREX/(1.0+GREX) : 0.0) - BMD);

// =======================================================================
//  CYTOTOXIC PK
// =======================================================================
double CETO = ETOC / V1ETO;
double CDOX = DOXC / V1DOX;
double CCIS = CISC / V1CIS;
double CSZ  = SZC  / V1SZ;
double CPEM = PEMC / V1PEM;
double CLIN = LINC / V1LIN;

// RESULT D — HARM #1 lands here: induction doubles etoposide clearance
double CLETOt = CLETO0 * (BSA/1.85) * (1.0 - FM3A4ETO + FM3A4ETO * ENZV);

dxdt_ETOC = -CLETOt * CETO - QETO * (CETO - ETOP/V2ETO);
dxdt_ETOP =  QETO * (CETO - ETOP/V2ETO);

dxdt_DOXC = -CLDOX * CDOX - QDOX * (CDOX - DOXP/V2DOX);
dxdt_DOXP =  QDOX * (CDOX - DOXP/V2DOX);
dxdt_DOXCUM = 0.0;                              // incremented by dosing events

double CLCISt = CLCIS * (GFR / GFR0);           // nephrotoxicity feeds back
dxdt_CISC = -CLCISt * CCIS - KBIND * CISC;
dxdt_CISP =  KBIND * CISC;

dxdt_SZC = -CLSZ * CSZ;

dxdt_PEMC = -CLPEM * CPEM;

dxdt_LING = -KALIN * LING;
dxdt_LINC =  KALIN * LING * FLIN - CLLIN * CLIN;

// =======================================================================
//  IGF AXIS — why a target present in 90% of tumours did not deliver
// =======================================================================
double R1FREE = 1.0 / (1.0 + CLIN / IC50R1);    // IGF1R left unblocked
double RAFREE = 1.0 / (1.0 + CLIN / IC50RA);    // tumour IR-A left unblocked (escape)
double RBFREE = 1.0 / (1.0 + CLIN / IC50RB);    // metabolic IR-B left unblocked

dxdt_IGF2 = KIGF2 * (TFRAC - IGF2);

double SIGT = WIGF * IGF2 * R1FREE + WINS * INS * RAFREE;
dxdt_IGFSIG = KSIG * (SIGT / (WIGF + WINS) - IGFSIG);

// glucose / insulin: linsitinib blocks peripheral IR -> glucose up ->
// insulin up -> insulin re-drives the partially-blocked IR-A on the tumour
double GPRODt = GPROD * (1.0 + AGLUGR * (GREX > 0 ? GREX/(1.0+GREX) : 0.0));
double BCELL  = 1.0 - KBCELL * CSZ; if (BCELL < 0.15) BCELL = 0.15;
dxdt_GLU = (GPRODt - GUPT * GLU * (1.0 + SIINS * INS * RBFREE)) / VGLU;
dxdt_INS = (KINS * BCELL * (GLU > GTHR ? GLU - GTHR : 0.0) - CLINS * INS) / VINS;

// =======================================================================
//  READ 3 / RESULT F — IMMUNE COMPARTMENT
//  cortisol is an immunosuppressant the tumour administers to itself
// =======================================================================
// normalised so that IMMSUP = 1 at normal free cortisol: what matters is
// the DEVIATION in glucocorticoid tone, not its absolute level
double IMMRAW = 1.0 / (1.0 + pow(GRO  / GCIC50, HGC));
double IMMREF = 1.0 / (1.0 + pow(GRO0 / GCIC50, HGC));
double IMMSUP = IMMRAW / IMMREF;
// v2: capped at 1. Glucocorticoid DEFICIENCY (under-replaced adrenolysis) must
// not boost anti-tumour immunity above normal; in v1 it did, so a lower
// hydrocortisone dose shrank the tumour.
if (IMMSUP > 1.0) IMMSUP = 1.0;
double OCCPD1 = CPEM / (KDPEM + CPEM);
double TEFFT  = (1.0 + EMAXPD1 * TMBFAC * OCCPD1) * IMMSUP;

dxdt_TEFF = KTEFF * (TEFFT - TEFF);
dxdt_TREG = KTREG * (1.0 + ATREG * (GREX > 0 ? GREX/(1.0+GREX) : 0.0) - TREG);

double TREGF = 1.0 + 0.6 * (TREG - 1.0);
if (TREGF < 0.2) TREGF = 0.2;
double TEFFNET = TEFF / TREGF;

// =======================================================================
//  TUMOUR — Gompertz growth with five kill terms
// =======================================================================
// v2: signed, default neutral. Bates 1991 (mitotane reverses mdr-1 efflux in
// ACC cells) and Theile 2015 (mitotane induces ABCB1 via PXR and does not
// inhibit P-gp function) disagree; v1 encoded induction only.
double PGPMOD = PGPMIT * MITE / (IC50PGP + MITE);
double PGP    = MDR1 * (1.0 + PGPMOD);
if (PGP < 0.2) PGP = 0.2;
double DELIV  = 1.0 / PGP;                       // intratumoural availability

double KMITK  = SLPMIT * pow(MITE, HMITK) / (pow(EC50MITK, HMITK) + pow(MITE, HMITK));
double KCHEM  = CHEMS * ((SLPETO * CETO + SLPDOX * CDOX) * DELIV + SLPCIS * CCIS);
double KSZK   = CHEMS * SLPSZ * CSZ;
double KIMMK  = SLPIMM * TEFFNET;

double GRWTH  = KGROW * (1.0 + APROLIF * (IGFSIG - 1.0));
if (GRWTH < 0.0) GRWTH = 0.0;
double LOGB   = log(TVMAX / (TUMTOT > 1e-6 ? TUMTOT : 1e-6));
if (LOGB < 0.0) LOGB = 0.0;

dxdt_TUMS = GRWTH * TUMS * LOGB
            - (KMITK + KCHEM + KSZK + KIMMK) * TUMS
            - KRES * TUMS;
dxdt_TUMR = GRWTH * TUMR * LOGB
            - (FRESK * (KMITK + KCHEM + KSZK) + KIMMK) * TUMR
            + KRES * TUMS;

// =======================================================================
//  MYELOSUPPRESSION (Friberg 4-transit)
// =======================================================================
double KTRN  = 4.0 / MTTN;
double EDRUG = SLPNETO * CETO + SLPNDOX * CDOX;
if (EDRUG > 0.95) EDRUG = 0.95;
double FBK   = pow(CIRC0 / (CIRCN > 0.05 ? CIRCN : 0.05), GAMN);

dxdt_PROLN = KTRN * PROLN * (1.0 - EDRUG) * FBK - KTRN * PROLN;
dxdt_TR1N  = KTRN * (PROLN - TR1N);
dxdt_TR2N  = KTRN * (TR1N  - TR2N);
dxdt_TR3N  = KTRN * (TR2N  - TR3N);
dxdt_CIRCN = KTRN * TR3N - KTRN * CIRCN;

// =======================================================================
//  TOXICITY
// =======================================================================
double NTD = pow(MITN / CNSTHR, HNTOX) / (1.0 + pow(MITN / CNSTHR, HNTOX));
dxdt_NTOX = KNTOX * (NTD - NTOX);

dxdt_ALT = KALT * (ALT0 * (1.0 + AALT * CMIT / (EC50ALT + CMIT)) - ALT);

dxdt_FT4 = KFT4 * (FT40 * (1.0 - AFT4 * CMIT / (EC50FT4 + CMIT))
                   + LT4SUP * FT40 * AFT4 * CMIT / (EC50FT4 + CMIT) - FT4);

double DOXVULN = 1.0 + DOXCUM / DOXTHR;
dxdt_LVEF = KLVREC * (LVEF0 - LVEF) - KLVDOX * CDOX * DOXVULN;

// Nephrotoxicity tracks CUMULATIVE platinum (CISP, which never clears in
// this model and therefore IS the cumulative dose), not the 40-minute free
// cisplatin spike.
dxdt_GFR = KGFRREC * (GFR0 * (1.0 - AGFRCIS * CISP / (CISP + CIS50)) - GFR);

// adrenal crisis hazard accumulates whenever free cortisol is inadequate
dxdt_AIHAZ = HAZAI * exp(-CFREE / CFADQ);

$TABLE
double CMITo   = MITC / V1MIT;
double VDEPOTo = VLEANTIS + KPFAT * FATKG;
double VSSo    = V1MIT + VDEPOTo;
double TAUo    = VSSo / (CLMIT0 * (1.0 + FMIND * (ENZ - 1.0)));
double CSSo    = 0.0;   // filled in by the driver script per regimen

double BMAXCo  = BMAXCBG0 * CBG;
double aqo     = 1.0 + FALB;
double bqo     = aqo * KDCBG + BMAXCo - CORT;
double disco   = bqo*bqo + 4.0*aqo*CORT*KDCBG;
if (disco < 0.0) disco = 0.0;
double CFREEo  = (-bqo + sqrt(disco)) / (2.0*aqo);
double FFRAC   = (CORT > 1e-6) ? CFREEo / CORT : 0.0;

double TUMTOTo = TUMS + TUMR;
if (TUMTOTo < 1e-6) TUMTOTo = 1e-6;   // solver undershoot guard (complete response)
double SLDo    = 20.0 * pow(3.0*TUMTOTo/(4.0*3.14159265), 1.0/3.0);  // mm
double RESPo   = 100.0 * (TUMTOTo - (TUM0 + TUMR0)) / (TUM0 + TUMR0);

double GRO0o   = IC50FB / (EC50GR + IC50FB);
double CETOo   = ETOC / V1ETO;
double ENZVo   = 1.0 + INDVIC * (ENZ - 1.0);
double CLETOo  = CLETO0 * (BSA/1.85) * (1.0 - FM3A4ETO + FM3A4ETO * ENZVo);
double INDFOLD = CLETOo / (CLETO0 * (BSA/1.85));
double OCCPD1o = (PEMC/V1PEM) / (KDPEM + PEMC/V1PEM);
double INWIN   = (CMITo >= 14.0 && CMITo <= 20.0) ? 1.0 : 0.0;
double ABOVE20 = (CMITo > 20.0) ? 1.0 : 0.0;
double DEPFRAC = (MITC + MITA > 1e-9) ? MITA/(MITC+MITA) : 0.0;

$CAPTURE @annotated
CMITo   : Plasma mitotane (mg/L)
VSSo    : Apparent steady-state volume (L)
TAUo    : Mitotane time constant Vss/CL (days)
CFREEo  : FREE cortisol (ug/dL) - the biologically active one
FFRAC   : Free cortisol fraction
TUMTOTo : Total tumour volume (mL)
SLDo    : RECIST-like sum of diameters (mm)
RESPo   : Change from baseline tumour burden (%)
GRO0o   : Reference GR occupancy
CETOo   : Etoposide concentration (mg/L)
CLETOo  : Etoposide clearance (L/day)
INDFOLD : Fold increase in etoposide clearance
OCCPD1o : PD-1 receptor occupancy
INWIN   : Currently in 14-20 mg/L window (0/1)
ABOVE20 : Currently above 20 mg/L (0/1)
DEPFRAC : Fraction of body mitotane sitting in the depot
'

mod <- mcode("acc", acc_code, soloc = tempdir())

## ===========================================================================
##  DOSING HELPERS
## ===========================================================================

## Mitotane: divided daily oral dose, given as one daily amount for the
## purposes of the depot model (absorption t1/2 ~4 h makes intra-day
## structure irrelevant on a 50-110 day time constant).
ev_mit <- function(g_per_day, start = 0, dur_days = 365) {
  if (g_per_day <= 0) return(NULL)
  ev(amt = g_per_day * 1000, cmt = "MITG", ii = 1, addl = dur_days - 1,
     time = start)
}

## Mitotane with a loading/taper schedule: named vector of g/day by segment
ev_mit_sched <- function(sched) {
  out <- NULL
  t <- 0
  for (i in seq_len(nrow(sched))) {
    seg <- sched[i, ]
    if (seg$g > 0) {
      e <- ev(amt = seg$g * 1000, cmt = "MITG", ii = 1,
              addl = seg$days - 1, time = t)
      out <- if (is.null(out)) e else c(out, e)
    }
    t <- t + seg$days
  }
  out
}

## Hydrocortisone tid (ug) - the saturable CBG binding makes the PEAKINESS
## of this input matter, so it is dosed three times daily on purpose.
ev_hc <- function(mg_per_day, dur_days = 365, start = 0) {
  if (mg_per_day <= 0) return(NULL)
  per <- mg_per_day * 1000 / 3
  e1 <- ev(amt = per, cmt = "HCG", ii = 1, addl = dur_days - 1, time = start)
  e2 <- ev(amt = per, cmt = "HCG", ii = 1, addl = dur_days - 1, time = start + 0.25)
  e3 <- ev(amt = per, cmt = "HCG", ii = 1, addl = dur_days - 1, time = start + 0.5)
  c(e1, e2, e3)
}

## EDP q28d: etoposide 100 mg/m2 d2-4, doxorubicin 40 mg/m2 d1,
## cisplatin 40 mg/m2 d3-4   (FIRM-ACT arm A schedule)
ev_edp <- function(bsa = 1.85, cycles = 8, start = 0) {
  out <- NULL
  add <- function(e) out <<- if (is.null(out)) e else c(out, e)
  for (k in 0:(cycles - 1)) {
    t0 <- start + k * 28
    add(ev(amt = 40 * bsa,  cmt = "DOXC",   time = t0 + 0))
    add(ev(amt = 40,        cmt = "DOXCUM", time = t0 + 0))  # mg/m2, not mg
    for (d in 1:3) add(ev(amt = 100 * bsa, cmt = "ETOC", time = t0 + d))
    for (d in 2:3) add(ev(amt = 40 * bsa,  cmt = "CISC", time = t0 + d))
  }
  out
}

## Streptozotocin: 1 g d1-5 induction, then 2 g q21d (FIRM-ACT arm B)
ev_sz <- function(cycles = 8, start = 0) {
  out <- ev(amt = 1000, cmt = "SZC", ii = 1, addl = 4, time = start)
  for (k in 1:cycles) out <- c(out, ev(amt = 2000, cmt = "SZC",
                                       time = start + 21 * k))
  out
}

ev_pem <- function(cycles = 12, start = 0) {
  ev(amt = 200, cmt = "PEMC", ii = 21, addl = cycles - 1, time = start)
}

ev_lin <- function(dur_days = 180, start = 0) {
  ## linsitinib 150 mg BID
  e1 <- ev(amt = 150, cmt = "LING", ii = 1, addl = dur_days - 1, time = start)
  e2 <- ev(amt = 150, cmt = "LING", ii = 1, addl = dur_days - 1, time = start + 0.5)
  c(e1, e2)
}

comb <- function(...) {
  parts <- Filter(Negate(is.null), list(...))
  if (!length(parts)) return(ev(amt = 0, cmt = "MITG", time = 0))
  Reduce(function(a, b) c(a, b), parts)
}

## ---------------------------------------------------------------------------
## PRESENTING STATE (v2). v1 started every patient, secretors included, at the
## healthy hormonal fixed point, so a "cortisol-secreting" patient had normal
## cortisol on day 0 and only became Cushingoid during treatment. A patient
## presents AFTER months of autonomous secretion: ACTH suppressed, contralateral
## adrenal partly atrophied, fat already gained. presenting_init() runs the
## untreated secretor for PRE_DAYS with the tumour volume frozen and returns
## those states as the day-0 initial condition.
## ---------------------------------------------------------------------------
PRESENT_STATES <- c("CORT", "ACTH", "GRO", "DHEAS", "OHP17", "ALDO", "ADRN",
                    "FATKG", "MUSC", "BMD", "GLU", "INS", "IGFSIG", "TEFF",
                    "TREG")
presenting_init <- function(m, pre_days = 180) {
  pm <- as.list(param(m))
  if (pm$SECRETOR < 0.5 || pre_days <= 0) return(list())
  m0 <- param(m, KGROW = 0, KRES = 0, SLPIMM = 0)
  s <- mrgsim(m0, end = pre_days, delta = pre_days, atol = 1e-8,
              rtol = 1e-6, maxsteps = 500000)
  last <- as.data.frame(s)[nrow(s), PRESENT_STATES]
  as.list(last)
}

run <- function(events, end = 365, delta = 0.25, pre_days = 180, ...) {
  p <- list(...)
  m <- mod
  if (length(p)) m <- param(m, p)
  ini <- presenting_init(m, pre_days)
  if (length(ini)) m <- init(m, ini)
  out <- mrgsim(m, events = events, end = end, delta = delta,
                atol = 1e-8, rtol = 1e-6, maxsteps = 500000) %>% as_tibble()
  ## dosing records duplicate their time stamp; keep the post-dose row
  out[!duplicated(out$time, fromLast = TRUE), ]
}

## Daily mean of a column (free cortisol oscillates with TID hydrocortisone;
## a single sample at an integer day is the nocturnal trough).
daily_mean <- function(out, col, from, to) {
  x <- out[out$time >= from & out$time <= to, ]
  mean(x[[col]])
}

## Standard high-dose start then TDM-guided maintenance
## v2: both follow the Kerkhofs 2013 protocols. High dose: 1.5 -> 3 -> 4.5 ->
## 6 g/day over 4 days, 6 g to week 6, then TDM-style step-down (cumulative
## 411 g by day 84; trial mean 440 g). Low dose: 1 g x3 d, 2 g x3 d, then
## 3 g/day (cumulative 243 g; trial mean 272 g). v1's low-dose arm took 4 weeks
## to reach 3 g, which is not the regimen the trial tested.
sched_highdose <- data.frame(g = c(1.5, 3, 4.5, 6, 4.5, 3.5),
                             days = c(1, 1, 1, 39, 42, 400))
sched_lowdose  <- data.frame(g = c(1, 2, 3, 3.5), days = c(3, 3, 78, 400))

## ===========================================================================
##  SCENARIOS (18)
## ===========================================================================
scenarios <- list(

  ## ---- A. the depot: same regimen, three body compositions -------------
  s01 = list(
    label = "01 High-dose start · reference fat (22 kg)",
    ev    = comb(ev_mit_sched(sched_highdose), ev_hc(50, 480, start = 21)),
    par   = list(FATKG0 = 22),
    end   = 480),

  s02 = list(
    label = "02 High-dose start · LEAN (10 kg fat)",
    ev    = comb(ev_mit_sched(sched_highdose), ev_hc(50, 480, start = 21)),
    par   = list(FATKG0 = 10),
    end   = 480),

  s03 = list(
    label = "03 High-dose start · OBESE (45 kg fat)",
    ev    = comb(ev_mit_sched(sched_highdose), ev_hc(50, 480, start = 21)),
    par   = list(FATKG0 = 45),
    end   = 480),

  s04 = list(
    label = "04 Low-dose start · reference fat",
    ev    = comb(ev_mit_sched(sched_lowdose), ev_hc(50, 480, start = 21)),
    par   = list(FATKG0 = 22),
    end   = 480),

  ## ---- B. secreting tumour, hormone control ----------------------------
  s05 = list(
    label = "05 Secreting ACC · mitotane monotherapy",
    ev    = comb(ev_mit_sched(sched_highdose), ev_hc(20, 480)),
    par   = list(SECRETOR = 1),
    end   = 480),

  s06 = list(
    label = "06 Secreting ACC · NO mitotane (natural history)",
    ev    = ev_hc(0),
    par   = list(SECRETOR = 1),
    end   = 480),

  ## ---- C. EDP-M and the induction counterfactual (result D) ------------
  s07 = list(
    label = "07 EDP-M (FIRM-ACT arm A) · induction ON",
    ev    = comb(ev_mit_sched(sched_highdose), ev_edp(cycles = 10),
                 ev_hc(50, 480)),
    par   = list(INDON = 1),
    end   = 400),

  s08 = list(
    label = "08 EDP-M · victim-drug induction OFF (counterfactual)",
    ev    = comb(ev_mit_sched(sched_highdose), ev_edp(cycles = 10),
                 ev_hc(50, 480)),
    par   = list(INDVIC = 0),
    end   = 400),

  s09 = list(
    label = "09 EDP alone (no mitotane)",
    ev    = ev_edp(cycles = 10),
    par   = list(),
    end   = 400),

  s10 = list(
    label = "10 Sz-M (FIRM-ACT arm B)",
    ev    = comb(ev_mit_sched(sched_highdose), ev_sz(cycles = 10),
                 ev_hc(50, 480)),
    par   = list(),
    end   = 400),

  ## ---- D. the replacement trap (result E) -----------------------------
  s11 = list(
    label = "11 Mitotane + hydrocortisone 20 mg/day (standard dose)",
    ev    = comb(ev_mit_sched(sched_highdose), ev_hc(20, 480)),
    par   = list(SECRETOR = 0),
    end   = 400),

  s12 = list(
    label = "12 Mitotane + hydrocortisone 50 mg/day (doubled)",
    ev    = comb(ev_mit_sched(sched_highdose), ev_hc(50, 480)),
    par   = list(SECRETOR = 0),
    end   = 400),

  s13 = list(
    label = "13 Hydrocortisone 20 mg/day, NO mitotane (control)",
    ev    = ev_hc(20, 480),
    par   = list(SECRETOR = 0),
    end   = 400),

  ## ---- E. immunotherapy and the steroid it meets (result F) -----------
  s14 = list(
    label = "14 Pembrolizumab · cortisol-SECRETING ACC",
    ev    = ev_pem(cycles = 16),
    par   = list(SECRETOR = 1),
    end   = 360),

  s15 = list(
    label = "15 Pembrolizumab · NON-secreting ACC",
    ev    = ev_pem(cycles = 16),
    par   = list(SECRETOR = 0),
    end   = 360),

  s16 = list(
    label = "16 Pembrolizumab + mitotane (steroid controlled)",
    ev    = comb(ev_pem(cycles = 16), ev_mit_sched(sched_highdose),
                 ev_hc(50, 400)),
    par   = list(SECRETOR = 1),
    end   = 360),

  ## ---- F. the IGF target that did not deliver -------------------------
  s17 = list(
    label = "17 Linsitinib monotherapy (GALACTIC)",
    ev    = ev_lin(dur_days = 300),
    par   = list(),
    end   = 300),

  ## ---- G. withdrawal: the long tail -----------------------------------
  s18 = list(
    label = "18 Mitotane stopped at day 240 (washout)",
    ev    = comb(ev_mit_sched(data.frame(g = c(1.5, 3, 4.5, 6, 4.5, 3.5),
                                         days = c(1, 1, 1, 39, 42, 156))),
                 ev_hc(50, 600, start = 21)),
    par   = list(),
    end   = 600)
)

run_scenario <- function(s) {
  args <- c(list(events = s$ev, end = s$end %||% 365), s$par)
  do.call(run, args)
}
`%||%` <- function(a, b) if (is.null(a)) b else a

## ===========================================================================
##  VIRTUAL POPULATION — RESULT B
##  Does randomising the STARTING DOSE move time-to-target more than
##  the body-composition variability the trial did not stratify on?
## ===========================================================================
vpop_time_to_target <- function(n = 400, seed = 20260805) {
  set.seed(seed)
  CL_TYP <- as.list(param(mod))$CLMIT0   # v1 hard-coded 48 here
  ## Arshad 2018: IIV on V = 81.5% CV. Put that variability where it
  ## physically lives - adipose mass and partition - plus CL variability.
  fat <- pmax(4, rlnorm(n, log(22), IIV$fat))    # kg adipose
  clf <- rlnorm(n, 0, IIV$cl)                    # clearance multiplier (v2: shared IIV list)
  out <- lapply(c("high", "low"), function(reg) {
    sched <- if (reg == "high") sched_highdose else sched_lowdose
    ## Return BOTH the censored endpoint (time to target, NA if never
     ## reached) and an always-defined continuous one (Cp at day 90). The
     ## censored endpoint cannot be used to compare the size of the dose
     ## effect against the fat effect, because conditioning on "reached
     ## target" preferentially DROPS the high-fat patients - exactly the
     ## ones the fat effect acts on. Cp90 has no such selection.
    res <- lapply(seq_len(n), function(i) {
      s <- run(ev_mit_sched(sched), end = 400, delta = 1, SECRETOR = 0,
               FATKG0 = fat[i], CLMIT0 = CL_TYP * clf[i])
      hit <- s$CMITo >= 14
      data.frame(regimen = reg, fat = fat[i], clmult = clf[i],
                 ttt  = if (any(hit)) s$time[which(hit)[1]] else NA_real_,
                 cp90 = s$CMITo[s$time == 90],
                 hit30 = as.integer(any(s$CMITo[s$time <= 30] >= 14)),
                 hit84 = as.integer(any(s$CMITo[s$time <= 84] >= 14)),
                 hit90 = as.integer(any(s$CMITo[s$time <= 90] >= 14)),
                 max84 = max(s$CMITo[s$time <= 84]),
                 auc84 = s$AUCMIT[s$time == 84],
                 above20 = as.integer(any(s$CMITo > 20)))
    })
    bind_rows(res)
  })
  bind_rows(out)
}

## ===========================================================================
##  VIRTUAL TRIALS (v2) — tumour calibration against the clinical trials
##  v1 judged efficacy on ONE deterministic patient (a "PR" label on a single
##  curve), which cannot be compared with an objective response rate. v2
##  draws patients with between-patient variability and scores them the way
##  the trials did: best overall response by RECIST 1.1 sum of diameters
##  (PR <= -30 %), and progression = +20 % AND +5 mm above the nadir. Tumour
##  size is assessed continuously (daily); trials scanned every 6-8 weeks, so
##  observed medians are coarser than these.
## ===========================================================================
RECIST_score <- function(s, horizon) {
  s <- s[s$time <= horizon, ]
  sld <- s$SLDo; b <- sld[1]
  nad <- cummin(sld)
  prog <- which(sld >= nad * 1.20 & sld - nad >= 5)
  pfs <- if (length(prog)) s$time[prog[1]] else NA_real_
  ## best response counts only before progression
  upto <- if (length(prog)) seq_len(prog[1]) else seq_along(sld)
  best <- 100 * (min(sld[upto]) - b) / b
  c(best = best, pfs = pfs, resp = as.numeric(best <= -30))
}

## Trial populations. tum0: median baseline tumour volume (mL); psec: share of
## cortisol-secreting tumours; prior_mit: share progressing on prior mitotane
## (their mitotane kill is scaled by 0.25, ASSUMED). FIRM-ACT allowed prior
## mitotane; GALACTIC and both pembrolizumab trials enrolled pre-treated
## patients; Megerle 2018 is the mitotane-monotherapy cohort. kg scales the
## typical growth rate: Megerle's cohort was enriched for low tumour burden and
## late recurrence (its own predictors of benefit), FIRM-ACT for aggressive
## first-line disease needing chemotherapy (ASSUMED multipliers).
VPOPS <- list(
  megerle   = list(tum0 = 100, psec = 0.40, prior_mit = 0.0, kg = 1.0),
  firmact   = list(tum0 = 150, psec = 0.40, prior_mit = 0.7, kg = 1.2),
  galactic  = list(tum0 = 150, psec = 0.40, prior_mit = 0.7, kg = 1.0),
  pembro    = list(tum0 = 150, psec = 0.40, prior_mit = 0.7, kg = 1.0)
)

## IIV magnitudes (log-normal SD). PK: adipose mass and clearance reproduce
## the ~80 % CV on apparent volume (Arshad 2018).
IIV <- list(kgrow = 0.45, slpmit = 1.4, chems = 0.9, tmb = 2.0, tum0 = 0.6,
            fat = 0.55, cl = 0.50)

draw_patients <- function(n, pop, seed) {
  set.seed(seed)
  P <- VPOPS[[pop]]
  data.frame(
    id      = seq_len(n),
    KGROW   = KGROW_TYP * P$kg * exp(rnorm(n, 0, IIV$kgrow)),
    SLPMIT  = SLPMIT_TYP * exp(rnorm(n, 0, IIV$slpmit)) *
              ifelse(runif(n) < P$prior_mit, 0.25, 1),
    CHEMS   = exp(rnorm(n, 0, IIV$chems)),
    TMBFAC  = pmin(20, exp(rnorm(n, 0, IIV$tmb))),   # capped: log-SD 2 has absurd tails
    TUM0    = P$tum0 * exp(rnorm(n, 0, IIV$tum0)),
    FATKG0  = pmax(4, 22 * exp(rnorm(n, 0, IIV$fat))),
    CLMIT0  = 60 * exp(rnorm(n, 0, IIV$cl)),
    SECRETOR = as.numeric(runif(n) < P$psec))
}
SLPMIT_TYP <- as.list(param(mod))$SLPMIT   # typical values from $PARAM
KGROW_TYP  <- as.list(param(mod))$KGROW

arm_events <- function(arm, horizon) {
  hc <- ev_hc(50, horizon, start = 21)  # replacement once adrenolysis starts
  switch(arm,
    placebo    = ev(amt = 0, cmt = "MITG", time = 0),
    mitotane   = comb(ev_mit_sched(sched_highdose), hc),
    edpm       = comb(ev_mit_sched(sched_highdose), ev_edp(cycles = 12), hc),
    edp        = ev_edp(cycles = 12),
    szm        = comb(ev_mit_sched(sched_highdose),
                      ev_sz(cycles = 16), hc),
    pembro     = ev_pem(cycles = ceiling(horizon / 21)),
    linsitinib = ev_lin(dur_days = horizon),
    stop("unknown arm"))
}

vtrial <- function(arm, pop, n = 200, seed = 1, horizon = 365) {
  pts <- draw_patients(n, pop, seed)
  evs <- arm_events(arm, horizon)
  res <- lapply(seq_len(n), function(i) {
    pr <- as.list(pts[i, -1])
    pr$TUMR0 <- pr$TUM0 * 2 / 120   # same resistant fraction as the typical patient
    s <- do.call(run, c(list(events = evs, end = horizon, delta = 1), pr))
    sc <- RECIST_score(s, horizon)
    data.frame(id = i, arm = arm, pop = pop, secretor = pr$SECRETOR,
               best = sc[["best"]], pfs = sc[["pfs"]], resp = sc[["resp"]],
               cmit84 = s$CMITo[s$time == 84])
  })
  do.call(rbind, res)
}

## Kaplan-Meier median (no package needed): progression = event, else
## censored at the horizon.
km_median <- function(t, horizon) {
  ev <- !is.na(t); tt <- ifelse(ev, t, horizon)
  o <- order(tt); tt <- tt[o]; ev <- ev[o]
  S <- 1; n <- length(tt)
  for (i in seq_along(tt)) {
    if (ev[i]) S <- S * (1 - 1 / (n - i + 1))
    if (S <= 0.5) return(tt[i])
  }
  NA_real_
}

summarise_trial <- function(v, horizon = 365) {
  data.frame(arm = v$arm[1], pop = v$pop[1], n = nrow(v),
             ORR = 100 * mean(v$resp),
             ORR_sec = 100 * mean(v$resp[v$secretor == 1]),
             ORR_nonsec = 100 * mean(v$resp[v$secretor == 0]),
             PFS_med_d = km_median(v$pfs, horizon),
             PFS_med_mo = km_median(v$pfs, horizon) / 30.44)
}

## ===========================================================================
##  ANALYTIC CHECK — the two-factor decomposition, in closed form
##  Cp(t) = Css * (1 - exp(-t/tau));  Css = D*F/CL;  tau = Vss/CL
## ===========================================================================
analytic_depot <- function(g_per_day, fat_kg, F_ = 0.55, CL = 121.5,
                           V1 = 400, VLEAN = 1100, KP = 203) {
  Vss <- V1 + VLEAN + KP * fat_kg
  Css <- g_per_day * 1000 * F_ / CL
  tau <- Vss / CL
  ttt <- if (Css <= 14) NA_real_ else -tau * log(1 - 14 / Css)
  list(Vss = Vss, Css = Css, tau_days = tau, t_half_days = log(2) * tau,
       time_to_14 = ttt)
}

## ===========================================================================
##  acc_validate() (v2) — every calibration target, model vs literature
##  Writes acc_calibration.csv. use: cal = parameter fitted to this target;
##  pred = not used in fitting; struct = structural property.
##  Runtime ~6-8 min (7 virtual trials of n = 300 + PK virtual population).
## ===========================================================================
acc_validate <- function(n = 300, file = "acc_calibration.csv") {
  rows <- list()
  add <- function(group, target, model, observed, lo, hi, use, source) {
    rows[[length(rows) + 1]] <<- data.frame(
      group = group, target = target, model = round(model, 3),
      observed = observed, lo = lo, hi = hi,
      pass = !is.na(model) && model >= lo && model <= hi,
      use = use, source = source)
  }
  pm <- as.list(param(mod))

  ## ---- steady state -----------------------------------------------------
  s0 <- run(ev(amt = 0, cmt = "MITG"), end = 365, delta = 1, SECRETOR = 0,
            KGROW = 0, SLPIMM = 0, KRES = 0)
  st <- c("CORT", "ACTH", "GRO", "FATKG", "GLU", "INS", "TEFF", "TREG", "CIRCN")
  drift <- max(abs(unlist(s0[nrow(s0), st]) / unlist(s0[1, st]) - 1)) * 100
  add("Steady state", "Max drift of hormonal/metabolic/immune states, untreated non-secretor, 1 y (%)",
      drift, "0", 0, 1, "struct", "fixed-point requirement")
  sp <- run(ev(amt = 0, cmt = "MITG"), end = 30, delta = 1, SECRETOR = 1,
            KGROW = 0, SLPIMM = 0, KRES = 0)
  add("Steady state", "Secretor presents Cushingoid: free cortisol day 0 vs day 30 (ratio)",
      sp$CFREEo[31] / sp$CFREEo[1], "1", 0.95, 1.05, "struct",
      "v1 started secretors at normal cortisol")

  ## Secretory output must scale with tumour burden, not with the patient own
  ## baseline: v1 normalised TFRAC to TUM0, so a 50 mL and a 1,500 mL secretor
  ## produced the same cortisol on day 0.
  sm <- run(ev(amt = 0, cmt = "MITG"), end = 1, delta = 1, SECRETOR = 1,
            TUM0 = 50, KGROW = 0)
  sb <- run(ev(amt = 0, cmt = "MITG"), end = 1, delta = 1, SECRETOR = 1,
            TUM0 = 1500, KGROW = 0)
  add("Steady state", "Presenting free cortisol, 1500 mL vs 50 mL secreting tumour (ratio)",
      sb$CFREEo[1] / sm$CFREEo[1], "> 1 (larger tumour secretes more)", 1.2, 10,
      "struct", "v1 normalised secretion to the patient own baseline volume")

  ## ---- mitotane PK -------------------------------------------------------
  hd <- run(ev_mit_sched(sched_highdose), end = 600, delta = 1, SECRETOR = 0)
  ld <- run(ev_mit_sched(sched_lowdose), end = 84, delta = 1, SECRETOR = 0)
  add("Mitotane PK", "Apparent Vss, reference patient (L)", hd$VSSo[1],
      "6086 (IIV 81.5 %)", 4500, 7500, "cal", "Arshad 2018")
  add("Mitotane PK", "Typical max plasma level by week 12, high-dose start (mg/L)",
      max(hd$CMITo[hd$time <= 84]), "median 14.3 (6.3-29.7)", 11, 18, "cal",
      "Kerkhofs 2013")
  add("Mitotane PK", "Typical max plasma level by week 12, low-dose start (mg/L)",
      max(ld$CMITo), "median 11.3 (5.5-20.0)", 8.5, 14.5, "cal", "Kerkhofs 2013")
  add("Mitotane PK", "AUC0-84 d, high-dose start, typical (mg/L*d)",
      hd$AUCMIT[hd$time == 84], "1013 +/- 494 (monotherapy)", 519, 1507, "cal",
      "Kerkhofs 2013")
  add("Mitotane PK", "AUC0-84 d, low-dose start, typical (mg/L*d)",
      ld$AUCMIT[ld$time == 84], "555 +/- 168 (monotherapy)", 387, 723, "cal",
      "Kerkhofs 2013")
  CLu <- pm$CLMIT0
  ENZss <- max(hd$ENZ)
  CLi <- CLu * (1 + pm$FMIND * (ENZss - 1))
  add("Mitotane PK", "Terminal t1/2, uninduced (d)", log(2) * hd$VSSo[1] / CLu,
      "18-160", 18, 160, "struct", "Corso 2021")
  add("Mitotane PK", "Terminal t1/2, fully induced (d)", log(2) * hd$VSSo[1] / CLi,
      "18-160", 18, 160, "struct", "Corso 2021")
  add("Mitotane PK", "Typical trough on 3.5 g/day maintenance, day 365 (mg/L)",
      hd$CMITo[hd$time == 365], "target window 14-20", 14, 20, "struct",
      "Terzolo 2013 window")

  vp <- vpop_time_to_target(n = 200)
  vh <- vp[vp$regimen == "high", ]; vl <- vp[vp$regimen == "low", ]
  add("Mitotane PK (vpop)", "High-dose: reached >= 14 mg/L within 12 weeks (%)",
      100 * mean(vh$hit84), "50 (10/20; 95% CI 27-73)", 27, 73, "pred", "Kerkhofs 2013")
  add("Mitotane PK (vpop)", "Low-dose: reached >= 14 mg/L within 12 weeks (%)",
      100 * mean(vl$hit84), "33 (4/12; 95% CI 10-65)", 10, 65, "pred", "Kerkhofs 2013")
  add("Mitotane PK (vpop)", "High-dose: median day of reaching 14 mg/L among those who did by week 12",
      median(vh$ttt[vh$hit84 == 1]), "46 (18-81)", 30, 62, "pred", "Kerkhofs 2013")
  add("Mitotane PK (vpop)", "High-dose: >= 14 mg/L within 1 month (%)",
      100 * mean(vh$hit30), "27 (6/22; 95% CI 11-50)", 11, 50, "pred",
      "Mauclere-Denost 2012")
  add("Mitotane PK (vpop)", "High-dose: median max level by week 12 (mg/L)",
      median(vh$max84), "14.3", 11, 18, "pred", "Kerkhofs 2013")

  ## ---- steroids / induction ---------------------------------------------
  c11 <- run(comb(ev_mit_sched(sched_highdose), ev_hc(20, 400)), end = 360,
             delta = 0.02, SECRETOR = 0)
  c12 <- run(comb(ev_mit_sched(sched_highdose), ev_hc(50, 400)), end = 360,
             delta = 0.02, SECRETOR = 0)
  c13 <- run(ev_hc(20, 400), end = 360, delta = 0.02, SECRETOR = 0)
  hcfold <- 1 - pm$FMHC + pm$FMHC * c11$ENZ[nrow(c11)]
  add("Steroids", "Share of hydrocortisone inactivated by the induced pathway on mitotane (%)",
      100 * (1 - 1 / hcfold), "> 50", 50, 80, "cal", "Chortis 2013")
  add("Steroids", "CBG fold rise on mitotane", max(c11$CBG),
      "above normal limits in most patients", 1.3, 2.5, "cal", "Nader 2006")
  f11 <- daily_mean(c11, "CFREEo", 300, 360); f12 <- daily_mean(c12, "CFREEo", 300, 360)
  f13 <- daily_mean(c13, "CFREEo", 300, 360)
  add("Steroids", "Free cortisol on HC 20 mg + mitotane, % of HC 20 mg without mitotane",
      100 * f11 / f13, "deficient (dose must rise)", 0, 70, "pred", "Chortis 2013")
  add("Steroids", "Free cortisol on HC 50 mg + mitotane, % of HC 20 mg without mitotane",
      100 * f12 / f13, "restored by ~doubling", 70, 130, "pred",
      "Chortis 2013; Fassnacht 2018 guideline")
  add("Induction", "CYP3A4 activity fold at steady state", max(hd$ENZ),
      "strong, durable (midazolam AUC ~5 % of control)", 3, 6, "cal",
      "van Erp 2011; Kroiss 2011")
  add("Induction", "CYP3A4 still > 1.5-fold 120 d after stopping (1 = yes)",
      as.numeric({w <- run(ev_mit_sched(data.frame(g = c(1.5, 3, 4.5, 6, 4.5, 3.5),
                    days = c(1, 1, 1, 39, 42, 156))), end = 360, delta = 1,
                    SECRETOR = 0); w$ENZ[w$time == 360] > 1.5}),
      "induction persists months after stopping", 1, 1, "pred", "van Erp 2011")

  ## ---- virtual trials --------------------------------------------------
  tr <- function(arm, pop, seed) vtrial(arm, pop, n = n, seed = seed)
  pl <- tr("placebo", "galactic", 11); li <- tr("linsitinib", "galactic", 11)
  mi <- tr("mitotane", "megerle", 12)
  ea <- tr("edpm", "firmact", 13);     sz <- tr("szm", "firmact", 13)
  pe <- tr("pembro", "pembro", 14)
  S <- lapply(list(pl = pl, li = li, mi = mi, ea = ea, sz = sz, pe = pe),
              summarise_trial)
  add("Mitotane monotherapy", "ORR (%)", S$mi$ORR, "20.5", 12, 30, "cal", "Megerle 2018")
  add("Mitotane monotherapy", "Median PFS (mo)", S$mi$PFS_med_mo, "4.1", 2.9, 5.3, "cal", "Megerle 2018")
  reach <- mi$cmit84 >= 14
  add("Mitotane monotherapy", "Median PFS reaching vs not reaching 14 mg/L by week 12 (ratio)",
      km_median(mi$pfs[reach], 365) / km_median(mi$pfs[!reach], 365),
      "levels > 14 mg/L: longer OS (HR 0.42)", 1.0, 10, "pred", "Megerle 2018")
  add("FIRM-ACT", "EDP-M ORR (%)", S$ea$ORR, "23.2", 15, 32, "cal", "Fassnacht 2012")
  add("FIRM-ACT", "EDP-M median PFS (mo)", S$ea$PFS_med_mo, "5.0", 3.5, 6.5, "cal", "Fassnacht 2012")
  add("FIRM-ACT", "Sz-M ORR (%)", S$sz$ORR, "9.2", 4, 15, "cal", "Fassnacht 2012")
  add("FIRM-ACT", "Sz-M median PFS (mo)", S$sz$PFS_med_mo, "2.1", 1.5, 2.9, "cal", "Fassnacht 2012")
  add("FIRM-ACT", "PFS median ratio EDP-M / Sz-M", S$ea$PFS_med_mo / S$sz$PFS_med_mo,
      "2.4 (HR 0.55)", 1.5, 3.5, "pred", "Fassnacht 2012")
  add("Pembrolizumab", "ORR (%)", S$pe$ORR, "14 (Habra) - 23 (Raj)", 10, 30, "cal",
      "Habra 2019; Raj 2020")
  add("Pembrolizumab", "Median PFS (mo)", S$pe$PFS_med_mo, "2.1 (95% CI 2.0-10.7)",
      2.0, 10.7, "pred", "Raj 2020")
  add("Pembrolizumab", "Progression-free at 27 weeks (%)",
      100 * mean(is.na(pe$pfs) | pe$pfs > 189), "36 (95% CI 13-65)", 13, 65,
      "pred", "Habra 2019")
  add("Pembrolizumab", "ORR in cortisol-secreting tumours (%)", S$pe$ORR_sec,
      "> 0 (PR in a cortisol-producing ACC), lower than non-secreting", 0.1,
      S$pe$ORR_nonsec, "pred", "Habra 2019; Landwehr 2020")
  add("GALACTIC", "Median PFS ratio linsitinib / placebo", S$li$PFS_med_mo / S$pl$PFS_med_mo,
      "no PFS benefit", 0.8, 1.25, "pred", "Fassnacht 2015")
  add("GALACTIC", "Placebo median PFS (mo)", S$pl$PFS_med_mo, "short (rapid progression)",
      1.0, 3.0, "cal", "Fassnacht 2015")

  tab <- do.call(rbind, rows)
  if (!is.null(file)) write.csv(tab, file, row.names = FALSE)
  attr(tab, "trials") <- do.call(rbind, S)
  tab
}

## ===========================================================================
##  If sourced interactively, print a short self-test.
## ===========================================================================
if (identical(environment(), globalenv()) && !interactive()) {
  message("acc_mrgsolve_model.R loaded: ", length(scenarios), " scenarios, ",
          length(mrgsolve::init(mod)), " compartments.")
}
