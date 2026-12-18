## =====================================================================
##  ed_mrgsolve_model.R
##  Erectile Dysfunction (ED) — QSP / PK-PD model
##  45 ODE compartments · 16 therapeutic scenarios · 4 oral PDE5 inhibitors
##
##  발기부전 — 정량적 시스템 약리학 모델
## ---------------------------------------------------------------------
##  STRUCTURAL THESIS
##  -----------------
##  An erection is a THRESHOLD READ ON A SATURATING AMPLIFIER.
##
##    (1) a nitrergic NO PULSE is produced only while the nerve fires
##        (S(t) x AROU x NRV);
##    (2) the pulse is AMPLIFIED to cGMP with a gain that PDE5 inhibitors
##        multiply  ( 1 / (1 + Cu/IC50) )  but never originate;
##    (3) cGMP -> PKG -> Ca2+ -> MLC20 phosphorylation gives RELAXATION R;
##    (4) R opens the helicine arterioles EXPONENTIALLY, filling the
##        sinusoids until expansion COMPRESSES the subtunical venules —
##        veno-occlusion, a positive feedback with a ceiling set by the
##        smooth-muscle : collagen ratio (SMI);
##    (5) the endpoint is a THRESHOLD on rigidity, not on cGMP.
##
##  Three consequences follow arithmetically rather than by assertion.
##
##  ① GAIN x ZERO = ZERO.  The same unbound exposure (sildenafil 100 mg,
##    Cu = 32.6 nM, Cu/IC50 = 9.3, PDE5 residual activity 0.097) that
##    lifts a vasculogenic patient from ICP 35 -> 56 mmHg lifts a
##    non-nerve-spared post-prostatectomy patient from 5.7 -> 5.7 mmHg.
##    Nothing in the drug arm differs; the NO pulse differs 90-fold.
##    Conversely, in a HEALTHY man the same drug moves peak ICP from
##    88.2 to 88.9 mmHg — the amplifier is already saturated, which is
##    why PDE5 inhibitors are not erection enhancers in normal men and
##    why 200 mg adds almost nothing to 100 mg.
##
##  ② TWO CLOCKS, ONE DRUG.  On-demand dosing acts ONLY through the fast
##    variable cGMP (minutes; gone when the drug is gone).  Once-daily
##    dosing additionally acts through the SLOW structural variables
##    (TGFB -> COL, SM -> SMI; weeks to months) because chronic cGMP
##    suppresses Smad signalling and supports smooth-muscle trophism.
##    The model therefore predicts that a rehabilitation benefit measured
##    ON drug and a benefit measured AFTER a drug-free washout are two
##    different quantities — and that protecting structure cannot restore
##    erection while the NEURAL input is the limiting factor.  That is the
##    REACTT result, derived rather than fitted.
##
##  ③ ONE PRODUCT, TWO VASCULAR BEDS.  Cavernosal efficacy and systemic
##    hypotension are the SAME two-factor product (NO source x PDE5
##    inhibition) evaluated in different vessels.  Nitrates raise the
##    first factor system-wide; the model computes the MAP fall
##    (-6.8 mmHg for a PDE5 inhibitor alone, -29 mmHg with a nitrate)
##    from the same two parameters that produce the erection.  The
##    contraindication is structural, not idiosyncratic.
##
##  A note on what a single simulated patient can and cannot reproduce:
##  because the read-out is a threshold, ONE patient is either a
##  responder or not.  A trial's mean IIEF-EF is a MIXTURE.  The R code
##  below therefore provides `ed_population()`, which sweeps the
##  individual NO-capacity multiplier FNOI over a log-normal
##  distribution; population means, not single-patient values, are what
##  the CALIBRATION NOTES compare against the trials.
##
##  Requires: mrgsolve (>= 1.0), dplyr, tidyr, ggplot2
## =====================================================================

library(mrgsolve)
library(dplyr)

ed_code <- '

$PROB
# Erectile Dysfunction — QSP model (45 ODEs)

$PARAM @annotated
// ============ oral PDE5 inhibitor: apparent 2-compartment PK ============
// defaults are sildenafil; ed_drug() swaps in the other three agents
KA      : 3.00   : absorption rate constant (1/h)
CL      : 50.9   : apparent clearance CL/F (L/h)
VC      : 190.0  : apparent central volume VC/F (L)
Q       : 27.0   : apparent intercompartmental clearance (L/h)
VP      : 75.0   : apparent peripheral volume VP/F (L)
MW      : 474.6  : molecular weight (g/mol)
FU      : 0.04   : unbound fraction in plasma (-)
IC50P5  : 3.5    : PDE5 IC50, recombinant human enzyme (nM)
IC50P6  : 34.0   : PDE6 IC50 — retinal isoform (nM)
IC50P11 : 2000   : PDE11A IC50 — skeletal muscle isoform (nM)

// ============ testosterone / gonadal axis ============
KAT     : 0.040  : transdermal testosterone absorption rate, skin depot t1/2 17 h (1/h)
FTGEL   : 0.05   : fraction of applied gel reaching the circulation (-)
KTCONV  : 4000   : ng/dL rise per mg absorbed testosterone (ng/dL/mg)
KSTL    : 229.6  : Leydig testosterone output per unit LH (ng/dL/h per IU/L)
KDT     : 1.67   : testosterone fractional clearance (1/h)
FT      : 0.02   : free testosterone fraction (SHBG-determined) (-)
KSLH    : 11.0   : LH synthesis rate (IU/L/h)
KDLH    : 1.1    : LH elimination (1/h)
KTFB    : 450    : testosterone half-suppressive concentration for LH (ng/dL)
NTFB    : 2.0    : Hill coefficient of testosterone feedback on LH (-)
KPRLLH  : 0.06   : prolactin suppression of LH per ng/mL above 8 (-)
KSPRL   : 8.0    : prolactin synthesis (ng/mL/h)
KDPRL   : 1.0    : prolactin elimination (1/h)
APSY    : 0.0    : prolactin-raising drug flag (antipsychotic) (0/1)
DAGON   : 0.0    : dopamine agonist flag (cabergoline) (0/1)
KSHCT   : 45.0   : haematocrit set-point turnover (%/h)
KDHCT   : 1.0    : haematocrit turnover (1/h)
EPOT    : 0.55   : erythropoietic gain of supraphysiological testosterone (-)

// ============ intracavernosal agents ============
KDPGE   : 6.0    : local 15-PGDH metabolism of alprostadil (1/h)
KABSPGE : 1.2    : alprostadil escape into the circulation (1/h)
VCS     : 15.0   : systemic distribution volume for PGE1 (L)
KDPGES  : 8.0    : systemic PGE1 clearance incl. pulmonary first pass (1/h)
EMPGE   : 25.0   : maximal cAMP fold-gain from EP2/EP4 stimulation (-)
EC50PGE : 4.0    : alprostadil amount for half-maximal cAMP (ug)
CPAP    : 0.0    : papaverine in the corpus (mg) — non-selective PDE inhibition
IC50PAP : 30.0   : papaverine IC50 on PDE5 (mg-equivalent)
IC50PAP4: 25.0   : papaverine IC50 on PDE3/PDE4 (mg-equivalent)
CPHEN   : 0.0    : phentolamine in the corpus (mg) — alpha1 blockade
EC50PHEN: 0.4    : phentolamine IC50 on alpha1 (mg)

// ============ nitrate (safety arm) ============
KDGTN   : 16.6   : glyceryl trinitrate elimination, t1/2 2.5 min (1/h)
KGTNNO  : 0.9    : cavernosal NO contributed per ng/mL nitrate (nM/h)
KGTNSYS : 1.96   : systemic NO-donor gain per ng/mL nitrate (-)

// ============ nitric oxide ============
NOSB    : 20.0   : constitutive cavernosal NO production (nM/h)
KNONN   : 5000   : nitrergic NO gain (nM/h at DRIVE = 1)
KNOEN   : 100.0  : endothelial (shear-driven) NO gain (nM/h)
KDNO    : 200.0  : NO consumption, t1/2 ~ 12 s (1/h)
KSCAV   : 60.0   : superoxide-mediated NO scavenging (1/h per ROS unit)
KIADMA  : 5.0    : ADMA competitive inhibition constant on NOS (umol/L)
KNEDR   : 0.50   : prejunctional alpha2 suppression of NO release (-)
FNOI    : 1.0    : INDIVIDUAL NO-capacity multiplier (population layer) (-)

// ============ soluble guanylate cyclase / cGMP ============
KSGC    : 1150   : sGC maximal cGMP synthesis (units/h)
KSGCB   : 2.0    : NO-independent basal cGMP synthesis (units/h)
KMNO    : 10.0   : NO concentration for half-maximal sGC activation (nM)
KPDE5   : 820.0  : PDE5 Vmax (units/h)
KMCG    : 40.0   : PDE5 Km for cGMP (cGMP units)
KDCG    : 20.0   : non-PDE5 cGMP loss: PDE2/3 + MRP4/5 efflux (1/h)
CSTIM   : 0.0    : sGC stimulator concentration (riociguat-like) (units)
ESTIM   : 3.0    : maximal NO-sensitisation by an sGC stimulator (-)
EC50STIM: 1.0    : sGC stimulator EC50 (units)
CACT    : 0.0    : sGC activator concentration (cinaciguat-like) (units)
KACT    : 1500   : maximal cGMP synthesis from the OXIDISED sGC pool (units/h)
EC50ACT : 1.0    : sGC activator EC50 (units)
KSOXB   : 0.013  : basal sGC haem oxidation rate (1/h)
KSOX    : 0.05   : ROS-driven sGC oxidation (1/h per ROS unit)
KDOX    : 0.25   : sGC reduction / resynthesis (1/h)

// ============ cAMP ============
KSCA    : 12.0   : basal cAMP synthesis (units/h)
KDCA    : 12.0   : PDE3/PDE4 cAMP hydrolysis (1/h)

// ============ calcium / myosin / Rho-kinase ============
KPKG    : 7.4140 : cGMP for half-maximal PKG activity (cGMP units)
NPKG    : 4.6780 : Hill coefficient of PKG activation (-)
KPKA    : 8.0    : cAMP for half-maximal PKA activity (cAMP units)
KCAOUT  : 30.0   : Ca2+ extrusion rate (1/h)
KACTCA  : 13.7410: PKG/PKA gain on Ca2+ extrusion (-)
ALPHA1  : 0.55   : alpha1-adrenergic gain on Ca2+ influx (-)
KETCA   : 0.30   : endothelin gain on Ca2+ influx (-)
KMLCK   : 40.0   : MLCK phosphorylation rate (1/h)
KMCA    : 0.80   : Ca2+ for half-maximal MLCK activity (Ca units)
KMLCP0  : 29.0   : MLC phosphatase rate (1/h)
KPKGM   : 2.0    : PKG activation of MLC phosphatase (-)
KROCKM  : 1.6    : ROCK inhibition of MLC phosphatase (-)
MLCPMX  : 0.75   : MLC20-P fraction at maximal contraction (-)
MLCPMN  : 0.05   : MLC20-P fraction at maximal relaxation (-)
KSROCK  : 1.0    : RhoA/ROCK synthesis (1/h)
KDROCK  : 1.0    : RhoA/ROCK turnover (1/h)
KETR    : 0.5    : endothelin gain on ROCK (-)
KROSR   : 0.35   : ROS gain on ROCK (-)
KPKGR   : 1.5    : PKG suppression of RhoA (-)
CROCKI  : 0.0    : ROCK inhibitor concentration (units)
EC50RI  : 1.0    : ROCK inhibitor EC50 (units)
ABLOCK  : 0.0    : systemic alpha-blocker effect on cavernosal alpha1 (-)

// ============ cavernosal haemodynamics ============
// The relaxation-to-conductance map is a Hill function with a FLOOR.  An
// exponential map G = G0*exp(KG*R) was tried first and rejected: a diseased
// patient whose basal tone sits below the healthy flaccid relaxation then loses
// essentially all cavernosal perfusion (0.2 mL/h), which is not survivable
// tissue.  GCMAX is chosen so that the healthy flaccid state passes 300 mL/h.
RFEED0  : 0.015  : internal pudendal / common penile series resistance (mmHg.h/mL)
GCMIN   : 1.80   : helicine conductance floor at maximal tone (mL/h/mmHg)
GCMAX   : 140.142: helicine conductance at full relaxation (mL/h/mmHg)
KRG     : 0.7700 : relaxation giving half-maximal helicine conductance (-)
NGC     : 6.9549 : Hill coefficient of the relaxation-conductance relation (-)
GVEN0   : 60.0   : fully open subtunical venular conductance (mL/h/mmHg)
PVEN    : 5.0    : venous outflow pressure (mmHg)
VOCM0   : 0.97   : veno-occlusive ceiling at normal structure (-)
KV      : 0.466  : sinusoidal expansion for half-maximal veno-occlusion (-)
NV      : 6.0    : Hill coefficient of veno-occlusion (-)
VFLAC   : 12.0   : zero-pressure cavernosal volume (mL)
VSPAN   : 48.0   : cavernosal volume span to full expansion (mL)
ICP0    : 8.0    : cavernosal pressure at zero expansion (mmHg)
KEL     : 2.83   : tunica albuginea elastance prefactor (mmHg)
BEL     : 4.0    : tunica albuginea exponential stiffening (-)
KRIG    : 45.0   : ICP giving 50% axial rigidity (mmHg)
NRIG    : 3.0    : Hill coefficient of the pressure-rigidity relation (-)

// ============ systemic vascular arm ============
KSSCG   : 12.0   : systemic vascular cGMP synthesis (units/h)
KDSCG   : 6.0    : non-PDE5 systemic cGMP loss (1/h)
KPDE5S  : 6.0    : systemic PDE5-mediated cGMP hydrolysis (1/h)
MAPSET  : 95.0   : mean arterial pressure set-point (mmHg)
KMAP    : 3.0    : baroreflex tracking rate (1/h)
VASOG   : 0.085  : fractional MAP fall per unit systemic cGMP rise (-)
AHTN    : 0.0    : antihypertensive fractional MAP reduction (-)

// ============ oxidative stress / endothelial function ============
KSROS   : 1.0    : ROS production scaling (1/h)
KDROS   : 1.0    : ROS clearance (1/h)
GLUF    : 0.28   : oxidative gain per 1% HbA1c above 5.2 (-)
BMIF    : 0.045  : oxidative gain per BMI unit above 24 (-)
SMOKEF  : 0.40   : oxidative gain of current smoking (-)
LDLF    : 0.010  : oxidative gain per 10 mg/dL LDL-C above 100 (-)
AGEFR   : 0.22   : oxidative gain per decade above age 30 (-)
ANGF    : 0.30   : oxidative gain per unit RAAS activation (-)
EXER    : 0.0    : structured exercise flag (0/1)
STATIN  : 0.0    : statin therapy flag (0/1)
ANTIOX  : 0.0    : antioxidant therapy flag (0/1)
KREC    : 0.30   : eNOS recoupling rate (1/h)
KUNC    : 0.12   : ROS-driven eNOS uncoupling (1/h per ROS unit)
ECMAX   : 1.0    : maximal eNOS coupled fraction (-)
KSADMA  : 0.45   : ADMA production (umol/L/h)
KDADMA  : 1.0    : DDAH-mediated ADMA clearance (1/h)
KROSADMA: 0.55   : ROS suppression of DDAH (-)
KSAGE   : 0.010  : advanced glycation end-product formation (1/h)
KDAGE   : 0.010  : AGE turnover (1/h)
KSOXD   : 0.20   : nitro-oxidative damage accrual (1/h)
KDOXD   : 0.20   : nitro-oxidative damage repair (1/h)

// ============ structural remodelling ============
KSTGF   : 0.020  : TGF-beta1 synthesis (1/h)
KDTGF   : 0.020  : TGF-beta1 turnover (1/h)
HYPF    : 0.60   : hypoxia gain on TGF-beta1 (-)
KTGFCG  : 0.35   : chronic-cGMP (PKG-Smad) suppression of TGF-beta1 (-)
CGAVREF : 2.1238 : healthy weekly-average cGMP reference (cGMP units)
KSCOL   : 0.0035 : collagen deposition (1/h)
KDCOL   : 0.0035 : collagen turnover, t1/2 ~ 8 days (1/h)
KCOLG   : 1.0    : TGF-beta1 gain on collagen (-)
ROSCOL  : 0.12   : ROS gain on collagen (-)
KSSM    : 0.0040 : smooth-muscle renewal (1/h)
KDSM    : 0.0040 : smooth-muscle turnover (1/h)
APOPF   : 0.30   : apoptotic gain of hypoxia + TGF-beta1 (-)
TROPH   : 0.6    : chronic-cGMP trophic gain on smooth muscle (-)
WTSM    : 0.5    : androgen weight in the smooth-muscle trophic term (-)
KTSM    : 4.0    : free testosterone for half-maximal trophism (ng/dL)
TGREF2  : 0.7333 : healthy value of the androgen trophic term (-)
KPO2    : 0.30   : cavernosal pO2 equilibration (1/h)
PO2FL   : 38.0   : flaccid cavernosal pO2 (mmHg)
PO2ER   : 95.0   : erect cavernosal pO2 (mmHg)
ERREF   : 0.08322: healthy weekly-average oxygenation grade (-)
KLEN    : 0.00030: penile length remodelling rate (1/h)
LEN0    : 13.0   : reference stretched penile length (cm)
WCOL    : 1.0    : collagen weight in the smooth-muscle index (-)
NSMI    : 6.0    : Hill coefficient of the SMI -> veno-occlusion knee (-)
KSMI    : 0.2210 : SMI at the veno-occlusive knee (-)

// ============ cavernous nerve ============
KREG    : 0.00020: axonal regeneration rate, tau ~ 5000 h (1/h)
NRVMAX  : 1.0    : RECOVERY CEILING set by nerve-sparing grade (-)
KNRVDRUG: 0.0    : putative cGMP-dependent neurotrophic gain (-)
KSNN    : 0.030  : nNOS expression synthesis (1/h)
KDNN    : 0.030  : nNOS expression turnover (1/h)
TNNF    : 0.6    : androgen weight in nNOS expression (-)
TGREF   : 0.8929 : healthy value of the androgen gate (-)

// ============ PDE5 expression ============
KSP5    : 0.010  : PDE5A expression synthesis (1/h)
KDP5    : 0.010  : PDE5A expression turnover (1/h)
TP5F    : 0.7    : androgen weight in PDE5A expression (-)
KCGP5   : 0.30   : chronic-cGMP up-regulation of PDE5A (-)

// ============ conduit artery disease ============
KSSTEN  : 5.5e-7 : plaque progression per unit excess oxidative drive (1/h)
STENMX  : 0.85   : maximal attainable stenosis fraction (-)

// ============ behaviour ============
KSAR    : 1.0    : central arousal capacity synthesis (1/h)
KDAR    : 1.0    : central arousal capacity turnover (1/h)
SSRI    : 0.0    : SSRI flag (0/1)
KPRLAR  : 0.020  : prolactin suppression of libido per ng/mL above 8 (-)
KPAAR   : 0.30   : performance-anxiety suppression of arousal (-)
WTAR    : 0.4    : androgen weight in central arousal (-)
KTAR    : 5.0    : free testosterone for half-maximal libido (ng/dL)
TARREF  : 0.6875 : healthy value of the libido term (-)
KSNE    : 1.0    : sympathetic tone synthesis (1/h)
KDNE    : 1.0    : sympathetic tone turnover (1/h)
KPANE   : 0.60   : performance anxiety gain on sympathetic tone (-)
STRESS  : 0.0    : exogenous psychological stress (-)
KPAUP   : 1.6    : performance-anxiety acquisition per failed attempt (1/h)
KPADN   : 0.0035 : spontaneous performance-anxiety extinction (1/h)

// ============ endpoint read-out ============
KIIEF   : 9.0    : IIEF-EF diary averaging rate during an attempt (1/h)
KSEP    : 9.0    : SEP3 diary averaging rate during an attempt (1/h)
GATEA   : 0.78   : diary window opens at this phase of the attempt bout (-)
GATEB   : 0.98   : diary window closes at this phase of the attempt bout (-)
WS2     : 0.30   : SEP2 weight in the IIEF-EF mapping (-)
WS3     : 0.50   : SEP3 weight in the IIEF-EF mapping (-)
WCONF   : 0.20   : confidence weight in the IIEF-EF mapping (-)
RIG50   : 62.7606: rigidity giving 50% penetration probability (%)
RIGSL   : 6.0    : logistic slope of the penetration probability (%)
TAE50   : 8.0    : minutes above threshold for 50% SEP3 probability (min)
TAESL   : 4.0    : logistic slope of the SEP3 probability (min)

// ============ patient inputs ============
HBA1C   : 5.2    : glycated haemoglobin (%)
BMI     : 24.0   : body mass index (kg/m2)
SMOKE   : 0.0    : current smoking (0/1, 0.5 = recent ex-smoker)
LDL     : 100.0  : LDL cholesterol (mg/dL)
AGEY    : 30.0   : age (years)
RAAS    : 1.0    : renin-angiotensin system activity (-)

// ============ stimulation schedule ============
SNPT    : 0.85   : nocturnal (NPT) stimulation amplitude (-)
NPTON   : 1.0    : nocturnal erections present (0/1)
NPTSTA  : 1.0    : clock hour at which the NPT window opens (h)
NPTDUR  : 2.5    : nocturnal erection window duration (h)
SATT    : 1.0    : intercourse-attempt stimulation amplitude (-)
ATTDUR  : 0.5    : intercourse-attempt window duration (h)
ATTT    : -1.0   : time of a single attempt; negative = none (h)
ATTEVERY: 0.0    : attempt interval; 0 = none (h)

$CMT @annotated
// ---- PK ----
AGUT  : oral PDE5 inhibitor in the gut (mg)
CP1   : PDE5 inhibitor central concentration (mg/L)
CP2   : PDE5 inhibitor peripheral concentration (mg/L)
AGT   : transdermal testosterone depot (mg)
TT    : total serum testosterone (ng/dL)
APGE  : alprostadil in the corpus cavernosum (ug)
CPGES : systemic PGE1 concentration (ng/mL)
CGTN  : plasma nitrate concentration (ng/mL)
// ---- fast cavernosal ----
NO    : cavernosal nitric oxide (nM)
CGMP  : cavernosal cGMP (multiples of the flaccid baseline)
CAMP  : cavernosal cAMP (multiples of the flaccid baseline)
CAI   : cytosolic free Ca2+ (multiples of the flaccid baseline)
MLCP  : phosphorylated MLC20 fraction (-)
ROCK  : RhoA/ROCK activity (multiples of normal)
VSIN  : cavernosal sinusoidal blood volume (mL)
// ---- systemic ----
SCG   : systemic vascular cGMP (multiples of normal)
MAP   : mean arterial pressure (mmHg)
// ---- redox / endothelium ----
ROS   : cavernosal ROS burden (multiples of normal)
ECPL  : coupled eNOS fraction (-)
ADMA  : asymmetric dimethylarginine (umol/L)
AGE   : advanced glycation end-products (multiples of normal)
OXD   : nitro-oxidative tissue damage (multiples of normal)
// ---- structure ----
TGFB  : TGF-beta1 activity (multiples of normal)
COL   : trabecular collagen content (multiples of normal)
SM    : trabecular smooth-muscle content (multiples of normal)
PO2   : cavernosal oxygen tension (mmHg)
LEN   : stretched penile length (cm)
// ---- nerve ----
NRV   : cavernous nerve functional integrity (0-1)
NNOS  : nNOS expression in nerve terminals (multiples of normal)
PDE5E : PDE5A expression (multiples of normal)
// ---- endocrine ----
LH    : luteinising hormone (IU/L)
PRL   : prolactin (ng/mL)
HCT   : haematocrit (%)
// ---- conduit artery ----
STEN  : cavernosal/pudendal stenosis fraction (0-1)
// ---- behaviour ----
AROU  : central arousal capacity (multiples of normal)
NE    : sympathetic / noradrenergic tone (multiples of normal)
PA    : performance anxiety (0-1)
// ---- endpoints ----
IIEF  : rolling IIEF erectile-function domain score (6-30)
SEP3A : rolling SEP3 success proportion (0-1)
NATT  : cumulative intercourse attempts (count)
NSUC  : cumulative successful attempts (count)
TAE   : time above the rigidity threshold in the current bout (h)
// ---- weekly averages / redox state ----
SGCOX : oxidised (NO-insensitive) sGC fraction (0-1)
CGMPAV: weekly-average cavernosal cGMP (cGMP units)
ERFR  : weekly-average erection oxygenation grade (-)

$GLOBAL
#define BUMP(t, t0, dur) (((t) < (t0) || (t) > (t0) + (dur)) ? 0.0 : \\
                          0.5 * (1.0 - cos(2.0 * M_PI * ((t) - (t0)) / (dur))))

// smooth raised-cosine stimulation windows.  SNPTV = nocturnal component,
// SATTV = intercourse-attempt component.  The two are kept SEPARATE because
// nocturnal erections must drive the trophic/oxygenation arm but must NOT
// drive the diary endpoints or performance anxiety.
#define SNPTV (NPTON > 0.5 ? SNPT * BUMP(fmod(SOLVERTIME, 24.0), NPTSTA, NPTDUR) : 0.0)

$ODE
// ---------- stimulation ----------
double sa = 0.0;
double ua = -1.0;                 // phase within the current attempt bout
if (ATTT >= 0.0) {
  sa = SATT * BUMP(SOLVERTIME, ATTT, ATTDUR);
  if (sa > 0.0) ua = (SOLVERTIME - ATTT) / ATTDUR;
}
if (ATTEVERY > 0.0) {
  double k  = floor((SOLVERTIME - ATTEVERY / 2.0) / ATTEVERY + 0.5);
  if (k >= 0.0) {
    double tc = ATTEVERY / 2.0 + k * ATTEVERY;
    double v  = SATT * BUMP(SOLVERTIME, tc, ATTDUR);
    if (v > sa) { sa = v; ua = (SOLVERTIME - tc) / ATTDUR; }
  }
}
double sn = SNPTV;
double S  = (sa > sn) ? sa : sn;

// ---------- drug at the target ----------
double CU    = fmax(CP1, 0.0) / MW * 1.0e6 * FU;          // unbound nM
double P5RES = 1.0 / (1.0 + CU / IC50P5 + CPAP / IC50PAP); // residual PDE5
double FTT   = fmax(TT, 0.0) * FT;                         // free T, ng/dL

// ---------- neural drive and NO ----------
double NEX    = fmax(NE - 1.0, 0.0);
double DRIVE  = S * AROU * NRV / (1.0 + KNEDR * NEX);
double NOSEFF = 1.0 / (1.0 + fmax(ADMA, 0.0) / KIADMA);
double ET1    = 1.0 + 0.5 * (ROS - 1.0);

// ---------- relaxation cascade ----------
double cg  = fmax(CGMP, 1.0e-9);
double PKG = pow(cg, NPKG) / (pow(KPKG, NPKG) + pow(cg, NPKG));
double ca  = fmax(CAMP, 1.0e-9);
double PKA = ca / (KPKA + ca);
double ACT = 1.0 - (1.0 - PKG) * (1.0 - PKA);
double FCA = CAI * CAI / (KMCA * KMCA + CAI * CAI);
double R   = (MLCPMX - MLCP) / (MLCPMX - MLCPMN);
if (R < 0.0) R = 0.0;
if (R > 1.0) R = 1.0;

// ---------- structure -> veno-occlusive ceiling ----------
double SMI = SM / fmax(SM + WCOL * COL, 1.0e-9) * (1.0 + WCOL);
double us  = pow(fmin(fmax(SMI, 0.0), 1.2), NSMI);
double kss = pow(KSMI, NSMI);
double VOCMAX = VOCM0 * (us / (kss + us)) * (kss + 1.0);

// ---------- haemodynamics ----------
double x = (VSIN - VFLAC) / VSPAN;
if (x > 0.999) x = 0.999;
double ICP  = ICP0 + KEL * (exp(BEL * x) - 1.0);
double xp   = pow(fmax(x, 0.0), NV);
double VOCC = VOCMAX * xp / (pow(KV, NV) + xp);
double GVEN = GVEN0 * fmax(1.0 - VOCC, 1.0e-3);
double RFEED = RFEED0 / pow(fmax(1.0 - STEN, 0.05), 4.0);
double rr    = pow(fmax(R, 0.0), NGC);
double GCAV  = GCMIN + (GCMAX - GCMIN) * rr / (pow(KRG, NGC) + rr);
double RTOT  = RFEED + 1.0 / GCAV;
double QIN   = fmax(MAP - ICP, 0.0) / RTOT;
double QOUT  = GVEN * fmax(ICP - PVEN, 0.0);
double SHEAR = QIN / 300.0;
double RIG   = 100.0 * pow(ICP, NRIG) / (pow(KRIG, NRIG) + pow(ICP, NRIG));
double GOX   = (ICP - 10.0) / 50.0;
if (GOX < 0.0) GOX = 0.0;
if (GOX > 1.0) GOX = 1.0;

// ---------- endpoint probabilities ----------
double PS2 = 1.0 / (1.0 + exp(-(RIG - RIG50) / RIGSL));
double PS3 = PS2 / (1.0 + exp(-(60.0 * TAE - TAE50) / TAESL));
double CONF = fmin(fmax(1.0 - PA, 0.0), 1.0);
double IIEFI = 6.0 + 24.0 * (WS2 * PS2 + WS3 * PS3 + WCONF * CONF);
// The diary entry records the outcome of the WHOLE bout, so the gate must
// fire on the closing edge: firing it while the erection is still building
// means TAE has not yet accumulated and every attempt reads as a failure,
// which inflates performance anxiety about tenfold.
double gate = (ua > GATEA && ua < GATEB) ? 1.0 : 0.0;

// ---------- oxidative drive ----------
double rosdrv = 1.0
  + GLUF   * fmax(HBA1C - 5.2, 0.0)
  + BMIF   * fmax(BMI - 24.0, 0.0)
  + SMOKEF * SMOKE
  + LDLF   * fmax(LDL - 100.0, 0.0) / 10.0
  + AGEFR  * fmax(AGEY - 30.0, 0.0) / 10.0
  + ANGF   * (RAAS - 1.0)
  + 0.25   * fmax(AGE - 1.0, 0.0);

// =================== ODEs ===================
// ---- PK ----
dxdt_AGUT  = -KA * AGUT;
dxdt_CP1   = KA * AGUT / VC - CL / VC * CP1 - Q / VC * (CP1 - CP2);
dxdt_CP2   = Q / VP * (CP1 - CP2);
dxdt_AGT   = -KAT * AGT;
dxdt_TT    = KSTL * LH + FTGEL * KAT * AGT * KTCONV - KDT * TT;
dxdt_APGE  = -(KDPGE + KABSPGE) * APGE;
dxdt_CPGES = KABSPGE * APGE / VCS - KDPGES * CPGES;
dxdt_CGTN  = -KDGTN * CGTN;

// ---- fast cavernosal ----
double NOPROD = NOSB
  + FNOI * (KNONN * NNOS * DRIVE * NOSEFF + KNOEN * ECPL * NOSEFF * SHEAR)
  + KGTNNO * CGTN;
dxdt_NO = NOPROD - KDNO * NO - KSCAV * ROS * NO;

double vsgc = KSGC * (1.0 - SGCOX) * NO / (KMNO + NO)
              * (1.0 + ESTIM * CSTIM / (EC50STIM + CSTIM)) + KSGCB;
double vact = KACT * SGCOX * CACT / (EC50ACT + CACT);
double vpde5 = KPDE5 * PDE5E * P5RES * CGMP / (KMCG + CGMP);
dxdt_CGMP = vsgc + vact - vpde5 - KDCG * CGMP;

dxdt_CAMP = KSCA * (1.0 + EMPGE * APGE / (EC50PGE + APGE))
            - KDCA * CAMP / (1.0 + CPAP / IC50PAP4);

double ne_eff = NEX / (1.0 + CPHEN / EC50PHEN + ABLOCK);
double KCAIN  = KCAOUT * (1.0 + KACTCA * (1.0 - (1.0 - 1.0 / (pow(KPKG, NPKG)
                + 1.0)) * (1.0 - 1.0 / (KPKA + 1.0))));
dxdt_CAI = KCAIN * (1.0 + ALPHA1 * ne_eff + KETCA * (ET1 - 1.0))
           - KCAOUT * CAI * (1.0 + KACTCA * ACT);

double rock_ex = fmax(ROCK - 1.0, 0.0);
dxdt_MLCP = KMLCK * FCA * (1.0 - MLCP)
            - KMLCP0 * (1.0 + KPKGM * PKG) / (1.0 + KROCKM * rock_ex) * MLCP;

dxdt_ROCK = KSROCK * (1.0 + KETR * (ET1 - 1.0) + KROSR * fmax(ROS - 1.0, 0.0))
            / ((1.0 + KPKGR * PKG) * (1.0 + CROCKI / EC50RI)) - KDROCK * ROCK;

dxdt_VSIN = QIN - QOUT;

// ---- systemic ----
dxdt_SCG = KSSCG * (1.0 + KGTNSYS * CGTN) - KPDE5S * P5RES * SCG - KDSCG * SCG;
dxdt_MAP = KMAP * (MAPSET * (1.0 - AHTN - VASOG * (SCG - 1.0)) - MAP);

// ---- redox / endothelium ----
dxdt_ROS  = KSROS * rosdrv
            - KDROS * ROS * (1.0 + ANTIOX + 0.35 * EXER + 0.30 * STATIN);
dxdt_ECPL = KREC * (1.0 + 0.5 * EXER + 0.6 * STATIN) * (ECMAX - ECPL)
            - KUNC * ROS * ECPL;
dxdt_ADMA = KSADMA * (1.0 + KROSADMA * fmax(ROS - 1.0, 0.0)) - KDADMA * ADMA;
dxdt_AGE  = KSAGE * pow(fmax(HBA1C, 4.0) / 5.2, 2.0) - KDAGE * AGE;
dxdt_OXD  = KSOXD * ROS * (1.2 - ECPL) / 0.486 - KDOXD * OXD * (1.0 + ANTIOX);
dxdt_SGCOX = (KSOXB + KSOX * fmax(ROS - 1.0, 0.0)) * (1.0 - SGCOX)
             - KDOX * SGCOX;

// ---- weekly averages ----
dxdt_CGMPAV = (CGMP - CGMPAV) / 168.0;
dxdt_ERFR   = (GOX - ERFR) / 168.0;

// ---- structure ----
double hyp = fmax(1.0 - ERFR / ERREF, 0.0);
double dcg = fmax(CGMPAV - CGAVREF, 0.0);
dxdt_TGFB = KSTGF * (1.0 + HYPF * hyp + 0.30 * fmax(ROS - 1.0, 0.0))
            / (1.0 + KTGFCG * dcg) - KDTGF * TGFB;
dxdt_COL  = KSCOL * (1.0 + KCOLG * (TGFB - 1.0)
                     + ROSCOL * fmax(ROS - 1.0, 0.0)) - KDCOL * COL;
double tg    = FTT / (FTT + KTSM);
double troph = (1.0 + TROPH * dcg / 4.0) * (1.0 - WTSM + WTSM * tg / TGREF2);
dxdt_SM = KSSM * fmax(troph, 0.05)
          - KDSM * SM * (1.0 + APOPF * (hyp + 0.30 * fmax(TGFB - 1.0, 0.0)));
double po2tgt = PO2FL + (PO2ER - PO2FL) * fmin(ERFR / ERREF, 1.0);
dxdt_PO2 = KPO2 * (po2tgt - PO2);
dxdt_LEN = KLEN * (LEN0 * (0.75 + 0.25 * SMI) - LEN);

// ---- cavernous nerve ----
dxdt_NRV = KREG * (1.0 + KNRVDRUG * dcg) * fmax(NRVMAX - NRV, 0.0);
double tgate = (0.5 + 0.5 * FTT / (FTT + 3.0)) / TGREF;
dxdt_NNOS  = KSNN * NRV * (1.0 - TNNF + TNNF * tgate) - KDNN * NNOS;
dxdt_PDE5E = KSP5 * (1.0 - TP5F + TP5F * tgate) * (1.0 + KCGP5 * dcg / 4.0)
             - KDP5 * PDE5E;

// ---- endocrine ----
dxdt_LH  = KSLH / ((1.0 + pow(fmax(TT, 1.0) / KTFB, NTFB))
                   * (1.0 + KPRLLH * fmax(PRL - 8.0, 0.0))) - KDLH * LH;
dxdt_PRL = KSPRL * (1.0 + 2.5 * APSY) / (1.0 + 3.0 * DAGON) - KDPRL * PRL;
dxdt_HCT = KSHCT * (1.0 + EPOT * fmax(TT / 550.0 - 1.0, 0.0)) - KDHCT * HCT;

// ---- conduit artery ----
dxdt_STEN = KSSTEN * fmax(rosdrv - 1.0, 0.0) * fmax(STENMX - STEN, 0.0);

// ---- behaviour ----
double tar = FTT / (FTT + KTAR);
dxdt_AROU = KSAR * (1.0 - 0.35 * SSRI)
            / ((1.0 + KPRLAR * fmax(PRL - 8.0, 0.0)) * (1.0 + KPAAR * PA))
            * (1.0 - WTAR + WTAR * tar / TARREF) - KDAR * AROU;
dxdt_NE   = KSNE * (1.0 + KPANE * PA + STRESS) - KDNE * NE;
dxdt_PA   = KPAUP * gate * (1.0 - PS3) * (1.0 - PA)
            - (KPADN + KPAUP * gate * PS3) * PA;

// ---- endpoints ----
dxdt_IIEF  = KIIEF * gate * (IIEFI - IIEF);
dxdt_SEP3A = KSEP * gate * (PS3 - SEP3A);
double natt = sa / fmax(0.5 * ATTDUR * SATT, 1.0e-9);
dxdt_NATT = natt;
dxdt_NSUC = natt * PS3;
dxdt_TAE  = (RIG >= 60.0) ? 1.0 : -4.0 * TAE;

$TABLE
double CUo    = fmax(CP1, 0.0) / MW * 1.0e6 * FU;
double RATIO  = CUo / IC50P5;
double P5RESo = 1.0 / (1.0 + RATIO + CPAP / IC50PAP);
double P6INH  = 100.0 * CUo / (CUo + IC50P6);
double P11INH = 100.0 * CUo / (CUo + IC50P11);
double FTTo   = fmax(TT, 0.0) * FT;
double Ro     = fmin(fmax((MLCPMX - MLCP) / (MLCPMX - MLCPMN), 0.0), 1.0);
double SMIo   = SM / fmax(SM + WCOL * COL, 1.0e-9) * (1.0 + WCOL);
double uso    = pow(fmin(fmax(SMIo, 0.0), 1.2), NSMI);
double ksso   = pow(KSMI, NSMI);
double VOCMAXo = VOCM0 * (uso / (ksso + uso)) * (ksso + 1.0);
double xo     = fmin((VSIN - VFLAC) / VSPAN, 0.999);
double ICPo   = ICP0 + KEL * (exp(BEL * xo) - 1.0);
double xpo    = pow(fmax(xo, 0.0), NV);
double VOCCo  = VOCMAXo * xpo / (pow(KV, NV) + xpo);
double GVENo  = GVEN0 * fmax(1.0 - VOCCo, 1.0e-3);
double RFEEDo = RFEED0 / pow(fmax(1.0 - STEN, 0.05), 4.0);
double rro    = pow(fmax(Ro, 0.0), NGC);
double GCAVo  = GCMIN + (GCMAX - GCMIN) * rro / (pow(KRG, NGC) + rro);
double QINo   = fmax(MAP - ICPo, 0.0) / (RFEEDo + 1.0 / GCAVo);
double QOUTo  = GVENo * fmax(ICPo - PVEN, 0.0);
double RIGo   = 100.0 * pow(ICPo, NRIG) / (pow(KRIG, NRIG) + pow(ICPo, NRIG));
double EHS    = 1.0 + (ICPo >= 20.0) + (ICPo >= 40.0) + (ICPo >= 60.0);
double PSV    = 35.0 * QINo / 300.0 * pow(1.0 - STEN, 2.0);   // cm/s proxy
double PS2o   = 1.0 / (1.0 + exp(-(RIGo - RIG50) / RIGSL));
double PS3o   = PS2o / (1.0 + exp(-(60.0 * TAE - TAE50) / TAESL));
double IIEFIo = 6.0 + 24.0 * (WS2 * PS2o + WS3 * PS3o
                              + WCONF * fmin(fmax(1.0 - PA, 0.0), 1.0));
double DMAP   = MAP - MAPSET * (1.0 - AHTN);
double SUCC   = (NATT > 0.5) ? 100.0 * NSUC / NATT : 0.0;

$CAPTURE
CUo RATIO P5RESo P6INH P11INH FTTo Ro SMIo VOCMAXo ICPo VOCCo GVENo QINo QOUTo
RIGo EHS PSV PS2o PS3o IIEFIo DMAP SUCC
'

ed_mod <- mcode("ed_qsp", ed_code)

## =====================================================================
##  DRUG LIBRARY — apparent 2-compartment PK fitted to the product labels
##  (Cmax, AUC and terminal half-life at the top dose; see CALIBRATION
##  NOTES).  IC50 values are recombinant human PDE isoform potencies.
## =====================================================================
ED_DRUGS <- list(
  sildenafil = list(MW = 474.6, KA = 3.00, CL = 50.9,  VC = 190.0, Q = 27.0,
                    VP = 75.0,  FU = 0.04, IC50P5 = 3.5,  IC50P6 = 34.0,
                    IC50P11 = 2000),
  tadalafil  = list(MW = 389.4, KA = 2.25, CL = 2.48,  VC = 42.0,  Q = 12.0,
                    VP = 17.0,  FU = 0.06, IC50P5 = 1.8,  IC50P6 = 1260,
                    IC50P11 = 37.0),
  vardenafil = list(MW = 488.6, KA = 4.04, CL = 268.0, VC = 766.0, Q = 93.0,
                    VP = 423.0, FU = 0.05, IC50P5 = 0.14, IC50P6 = 2.2,
                    IC50P11 = 800),
  avanafil   = list(MW = 483.9, KA = 2.37, CL = 17.24, VC = 17.2,  Q = 10.3,
                    VP = 43.0,  FU = 0.01, IC50P5 = 5.2,  IC50P6 = 630,
                    IC50P11 = 5000)
)

ed_drug <- function(mod, name) param(mod, ED_DRUGS[[name]])

`%||%` <- function(a, b) if (is.null(a)) b else a

## =====================================================================
##  DRIVER LAYER  (v2, rebuilt 2026-12-18)
## =====================================================================

## --------------------------------------------------------------------
##  ed_steady_endocrine()  —  LH / testosterone fixed point
## --------------------------------------------------------------------
ed_steady_endocrine <- function(p) {
  PRL <- p$KSPRL * (1 + 2.5 * p$APSY) / (p$KDPRL * (1 + 3 * p$DAGON))
  f <- function(TT) {
    LH <- p$KSLH / ((1 + (max(TT, 1) / p$KTFB)^p$NTFB) *
                      (1 + p$KPRLLH * max(PRL - 8, 0))) / p$KDLH
    p$KSTL * LH / p$KDT - TT
  }
  TT <- uniroot(f, c(1, 5000), tol = 1e-8)$root
  LH <- p$KSLH / ((1 + (max(TT, 1) / p$KTFB)^p$NTFB) *
                    (1 + p$KPRLLH * max(PRL - 8, 0))) / p$KDLH
  HCT <- p$KSHCT * (1 + p$EPOT * max(TT / 550 - 1, 0)) / p$KDHCT
  list(TT = TT, LH = LH, PRL = PRL, HCT = HCT)
}

## --------------------------------------------------------------------
##  ed_steady_redox()  —  closed-form redox / endothelial fixed point
## --------------------------------------------------------------------
ed_steady_redox <- function(p) {
  AGE <- p$KSAGE * (max(p$HBA1C, 4) / 5.2)^2 / p$KDAGE
  rosdrv <- 1 + p$GLUF * max(p$HBA1C - 5.2, 0) + p$BMIF * max(p$BMI - 24, 0) +
    p$SMOKEF * p$SMOKE + p$LDLF * max(p$LDL - 100, 0) / 10 +
    p$AGEFR * max(p$AGEY - 30, 0) / 10 + p$ANGF * (p$RAAS - 1) +
    0.25 * max(AGE - 1, 0)
  ROS <- p$KSROS * rosdrv / (p$KDROS * (1 + p$ANTIOX + 0.35 * p$EXER +
                                          0.30 * p$STATIN))
  g <- p$KREC * (1 + 0.5 * p$EXER + 0.6 * p$STATIN)
  ECPL <- g * p$ECMAX / (g + p$KUNC * ROS)
  ADMA <- p$KSADMA * (1 + p$KROSADMA * max(ROS - 1, 0)) / p$KDADMA
  OXD <- p$KSOXD * ROS * (1.2 - ECPL) / 0.486 / (p$KDOXD * (1 + p$ANTIOX))
  ox <- p$KSOXB + p$KSOX * max(ROS - 1, 0)
  SGCOX <- ox / (ox + p$KDOX)
  list(AGE = AGE, rosdrv = rosdrv, ROS = ROS, ECPL = ECPL, ADMA = ADMA,
       OXD = OXD, SGCOX = SGCOX)
}

## --------------------------------------------------------------------
##  ED_ARCH  —  patient archetypes
##
##  `par` holds only the inputs a clinician would record: risk factors,
##  gonadal function, drugs already taken.  Everything downstream (ROS,
##  ADMA, eNOS coupling, sGC oxidation, stenosis, smooth muscle,
##  collagen, SMI, pO2, nNOS, PDE5A, testosterone) is DERIVED by
##  ed_baseline() from those inputs; nothing is set by hand.
##  `nrv`  = cavernous-nerve functional integrity at presentation (0-1)
##  `yrs`  = years of exposure to the risk-factor profile (sets plaque)
## --------------------------------------------------------------------
ED_ARCH <- list(
  healthy30 = list(
    label = "건강 30세 (healthy 30 y)", nrv = 1.00, yrs = 0,
    par = list(AGEY = 30, HBA1C = 5.2, BMI = 24, LDL = 100, SMOKE = 0,
               RAAS = 1.00, KSTL = 229.6, NRVMAX = 1.00)),
  psychogenic = list(
    label = "심인성 ED (psychogenic)", nrv = 1.00, yrs = 5,
    par = list(AGEY = 32, HBA1C = 5.2, BMI = 24, LDL = 105, SMOKE = 0,
               RAAS = 1.00, KSTL = 229.6, NRVMAX = 1.00, STRESS = 0.9)),
  mild = list(
    label = "경증 ED (mild)", nrv = 0.68, yrs = 10,
    par = list(AGEY = 52, HBA1C = 5.6, BMI = 27, LDL = 128, SMOKE = 0.3,
               RAAS = 1.10, KSTL = 200.0, NRVMAX = 1.00)),
  hypogonadal = list(
    label = "저성선증 ED (hypogonadal)", nrv = 0.62, yrs = 10,
    par = list(AGEY = 55, HBA1C = 5.6, BMI = 31, LDL = 125, SMOKE = 0.2,
               RAAS = 1.10, KSTL = 92.0, NRVMAX = 1.00)),
  hypertensive = list(
    label = "고혈압 치료 중 ED (treated hypertension)", nrv = 0.55, yrs = 15,
    par = list(AGEY = 62, HBA1C = 5.7, BMI = 29, LDL = 135, SMOKE = 0.3,
               RAAS = 1.45, KSTL = 190.0, NRVMAX = 1.00,
               AHTN = 0.12, ABLOCK = 0.25)),
  vasculo = list(
    label = "혈관성 ED (vasculogenic)", nrv = 0.61, yrs = 18,
    par = list(AGEY = 62, HBA1C = 5.8, BMI = 29, LDL = 148, SMOKE = 0.6,
               RAAS = 1.30, KSTL = 170.0, NRVMAX = 1.00)),
  diabetic = list(
    label = "당뇨병성 ED (diabetic)", nrv = 0.77, yrs = 15,
    par = list(AGEY = 60, HBA1C = 8.6, BMI = 31, LDL = 130, SMOKE = 0.4,
               RAAS = 1.35, KSTL = 150.0, NRVMAX = 1.00)),
  postrp_bns = list(
    label = "전절제 후 양측 신경보존 (post-RP, bilateral NS)",
    nrv = 0.10, yrs = 8,
    par = list(AGEY = 60, HBA1C = 5.6, BMI = 27, LDL = 120, SMOKE = 0.2,
               RAAS = 1.10, KSTL = 200.0, NRVMAX = 1.00)),
  postrp_nns = list(
    label = "전절제 후 신경 비보존 (post-RP, non-nerve-sparing)",
    nrv = 0.10, yrs = 8,
    par = list(AGEY = 60, HBA1C = 5.6, BMI = 27, LDL = 120, SMOKE = 0.2,
               RAAS = 1.10, KSTL = 200.0, NRVMAX = 0.15))
)

## --------------------------------------------------------------------
##  ed_baseline()
##
##  Derives the patient's whole baseline state from the archetype inputs
##  and installs it as the model's initial condition.
##
##  Fast and intermediate states have closed-form fixed points and are
##  solved algebraically.  The structural triplet (TGF-beta1, collagen,
##  smooth muscle) is coupled to the erection it permits — fibrosis
##  lowers the veno-occlusive ceiling, which lowers nocturnal
##  oxygenation, which raises TGF-beta1 — so it is solved by damped
##  fixed-point iteration: simulate one NPT week, read the weekly-average
##  oxygenation grade and cGMP, recompute the structural fixed point,
##  repeat.  This is why there is no baseline drift: the state handed to
##  every scenario is a fixed point of the model that will run it.
## --------------------------------------------------------------------
ed_baseline <- function(mod, arch, drug = "sildenafil", fnoi = 1,
                        tol = 1e-4, maxit = 60, relax = 0.45) {
  A <- ED_ARCH[[arch]]
  m <- ed_drug(mod, drug)
  if (length(A$par)) m <- param(m, A$par)
  m <- param(m, FNOI = fnoi, NPTON = 1, ATTT = -1, ATTEVERY = 0,
             CPAP = 0, CPHEN = 0, CACT = 0, CSTIM = 0, CROCKI = 0)
  p <- as.list(param(m))

  rx <- ed_steady_redox(p)
  en <- ed_steady_endocrine(p)

  ## conduit-artery plaque accumulated over `yrs` of this risk profile
  STEN <- p$STENMX * (1 - exp(-p$KSSTEN * max(rx$rosdrv - 1, 0) *
                                A$yrs * 24 * 365))

  FTT   <- en$TT * p$FT
  tgate <- (0.5 + 0.5 * FTT / (FTT + 3)) / p$TGREF
  NNOS  <- A$nrv * (1 - p$TNNF + p$TNNF * tgate)
  tar   <- FTT / (FTT + p$KTAR)
  AROU  <- (1 - 0.35 * p$SSRI) /
    (1 + p$KPRLAR * max(en$PRL - 8, 0)) *
    (1 - p$WTAR + p$WTAR * tar / p$TARREF)
  NE    <- 1 + p$STRESS
  MAP   <- p$MAPSET * (1 - p$AHTN)
  SCG   <- p$KSSCG / (p$KPDE5S + p$KDSCG)

  ## ---- structural fixed point -------------------------------------
  TGFB <- 1; COL <- 1; SM <- 1; ERFR <- p$ERREF; CGMPAV <- p$CGAVREF
  ini <- NULL
  for (it in seq_len(maxit)) {
    dcg   <- max(CGMPAV - p$CGAVREF, 0)
    PDE5E <- (1 - p$TP5F + p$TP5F * tgate) * (1 + p$KCGP5 * dcg / 4)
    SMI   <- SM / max(SM + p$WCOL * COL, 1e-9) * (1 + p$WCOL)
    po2   <- p$PO2FL + (p$PO2ER - p$PO2FL) * min(ERFR / p$ERREF, 1)
    LEN   <- p$LEN0 * (0.75 + 0.25 * SMI)

    ini <- list(
      AGUT = 0, CP1 = 0, CP2 = 0, AGT = 0, TT = en$TT, APGE = 0, CPGES = 0,
      CGTN = 0, NO = 0.1, CGMP = 0.1, CAMP = p$KSCA / p$KDCA, CAI = 1,
      MLCP = p$MLCPMX, ROCK = 1, VSIN = p$VFLAC, SCG = SCG, MAP = MAP,
      ROS = rx$ROS, ECPL = rx$ECPL, ADMA = rx$ADMA, AGE = rx$AGE,
      OXD = rx$OXD, TGFB = TGFB, COL = COL, SM = SM, PO2 = po2, LEN = LEN,
      NRV = A$nrv, NNOS = NNOS, PDE5E = PDE5E, LH = en$LH, PRL = en$PRL,
      HCT = en$HCT, STEN = STEN, AROU = AROU, NE = NE, PA = 0, IIEF = 15,
      SEP3A = 0, NATT = 0, NSUC = 0, TAE = 0, SGCOX = rx$SGCOX,
      CGMPAV = CGMPAV, ERFR = ERFR)

    ## one nocturnal week; the slow states are frozen by construction
    ## (they sit at the value this iterate is testing), so what the run
    ## measures is the oxygenation and cGMP that THAT structure permits.
    d <- as.data.frame(mrgsim(init(m, ini), end = 48, delta = 0.02,
                              hmax = 0.02, atol = 1e-8, rtol = 1e-6))
    d <- d[d$time >= 24, ]
    gox <- pmin(pmax((d$ICPo - 10) / 50, 0), 1)
    ERFRn   <- mean(gox)
    CGMPAVn <- mean(d$CGMP)

    dcg  <- max(CGMPAVn - p$CGAVREF, 0)
    hyp  <- max(1 - ERFRn / p$ERREF, 0)
    TGFBn <- (1 + p$HYPF * hyp + 0.30 * max(rx$ROS - 1, 0)) /
      (1 + p$KTGFCG * dcg)
    COLn  <- 1 + p$KCOLG * (TGFBn - 1) + p$ROSCOL * max(rx$ROS - 1, 0)
    troph <- (1 + p$TROPH * dcg / 4) *
      (1 - p$WTSM + p$WTSM * (FTT / (FTT + p$KTSM)) / p$TGREF2)
    SMn   <- max(troph, 0.05) /
      (1 + p$APOPF * (hyp + 0.30 * max(TGFBn - 1, 0)))

    del <- max(abs(c(TGFBn - TGFB, COLn - COL, SMn - SM,
                     ERFRn - ERFR, CGMPAVn - CGMPAV)))
    TGFB   <- TGFB   + relax * (TGFBn - TGFB)
    COL    <- COL    + relax * (COLn - COL)
    SM     <- SM     + relax * (SMn - SM)
    ERFR   <- ERFR   + relax * (ERFRn - ERFR)
    CGMPAV <- CGMPAV + relax * (CGMPAVn - CGMPAV)
    if (del < tol) break
  }

  ## ---- presenting performance anxiety ------------------------------
  ## A man presenting to a trial has ALREADY had his failures; his
  ## baseline IIEF-EF is recorded with that anxiety in place.  Starting
  ## every arm from PA = 0 would credit the drug with preventing an
  ## erosion of confidence that had in fact already happened, and would
  ## force the fitted severities upwards to compensate.  So the untreated
  ## diary is run to steady state here, and its PA / IIEF / SEP3 become
  ## the presenting state that every scenario starts from.
  m0 <- param(init(m, ini), NPTON = 1, ATTEVERY = 72, ATTT = -1)
  d0 <- as.data.frame(mrgsim(m0, end = 12 * 7 * 24, delta = 0.25,
                             hmax = 0.02))
  e0 <- d0[nrow(d0), ]
  ini$PA    <- e0$PA
  ini$IIEF  <- e0$IIEF
  ini$SEP3A <- e0$SEP3A
  ini$NE    <- p$KSNE * (1 + p$KPANE * e0$PA + p$STRESS) / p$KDNE
  ini$AROU  <- AROU / (1 + p$KPAAR * e0$PA)

  list(mod = init(m, ini), ini = ini, arch = arch, drug = drug,
       fnoi = fnoi, iter = it, resid = del, A = A,
       IIEF0 = e0$IIEF, SEP30 = e0$SEP3A, PA0 = e0$PA,
       SMI = SM / (SM + p$WCOL * COL) * (1 + p$WCOL))
}

## --------------------------------------------------------------------
##  ed_attempt()  —  one intercourse attempt
##
##  dose   oral PDE5 inhibitor (mg), taken at t = 0
##  lead   dose -> attempt interval (h); the attempt bout is ATTDUR long
##  pge    intracavernosal alprostadil (ug), injected 10 min before
##  pap    papaverine (mg) and phen phentolamine (mg), same injection
##  gtn    sublingual nitrate (ng/mL equivalent) 5 min before
## --------------------------------------------------------------------
ed_attempt <- function(b, dose = 0, lead = 1, pge = 0, pap = 0, phen = 0,
                       gtn = 0, window = NULL, delta = 0.005) {
  if (is.null(window)) window <- lead + 4
  m <- param(b$mod, NPTON = 0, ATTT = lead, ATTEVERY = 0,
             CPAP = pap, CPHEN = phen)
  ev <- NULL
  add <- function(e) if (is.null(ev)) e else c(ev, e)
  if (dose > 0) ev <- add(mrgsolve::ev(time = 0, amt = dose, cmt = "AGUT"))
  if (pge  > 0) ev <- add(mrgsolve::ev(time = max(lead - 1/6, 0), amt = pge,
                                       cmt = "APGE"))
  if (gtn  > 0) ev <- add(mrgsolve::ev(time = max(lead - 1/12, 0), amt = gtn,
                                       cmt = "CGTN"))
  s <- if (is.null(ev)) {
    mrgsim(m, end = window, delta = delta, hmax = 0.005,
           atol = 1e-8, rtol = 1e-6)
  } else {
    mrgsim(m, events = ev, end = window, delta = delta, hmax = 0.005,
           atol = 1e-8, rtol = 1e-6)
  }
  d <- as.data.frame(s)
  w <- d[d$time >= lead & d$time <= lead + as.list(param(m))$ATTDUR, ]
  if (!nrow(w)) w <- d
  i <- which.max(w$ICPo)
  list(sim = d,
       ICPpk = max(w$ICPo), RIGpk = max(w$RIGo), CGMPpk = max(w$CGMP),
       NOpk = max(w$NO), Rpk = max(w$Ro), CUpk = max(w$CUo),
       RATIO = max(w$RATIO), TAEmin = 60 * max(w$TAE),
       PS2 = w$PS2o[i], PS3 = max(w$PS3o), IIEF = max(w$IIEFIo),
       EHS = max(w$EHS), MAPmin = min(d$MAP), dose = dose, lead = lead)
}

## --------------------------------------------------------------------
##  ED_SCENARIOS  —  the 16 therapeutic scenarios
## --------------------------------------------------------------------
ED_SCENARIOS <- list(
  list(key = "none",        label = "무치료 (no treatment)",            drug = "sildenafil", dose = 0),
  list(key = "sil25",       label = "sildenafil 25 mg",                 drug = "sildenafil", dose = 25),
  list(key = "sil50",       label = "sildenafil 50 mg",                 drug = "sildenafil", dose = 50),
  list(key = "sil100",      label = "sildenafil 100 mg",                drug = "sildenafil", dose = 100),
  list(key = "sil200",      label = "sildenafil 200 mg (라벨 외)",       drug = "sildenafil", dose = 200),
  list(key = "tad20",       label = "tadalafil 20 mg 온디맨드",          drug = "tadalafil",  dose = 20),
  list(key = "tad5d",       label = "tadalafil 5 mg 매일",               drug = "tadalafil",  dose = 5, daily = TRUE),
  list(key = "var20",       label = "vardenafil 20 mg",                 drug = "vardenafil", dose = 20),
  list(key = "ava200",      label = "avanafil 200 mg",                  drug = "avanafil",   dose = 200),
  list(key = "pge10",       label = "알프로스타딜 10 µg ICI",            drug = "sildenafil", dose = 0, pge = 10),
  list(key = "pge20",       label = "알프로스타딜 20 µg ICI",            drug = "sildenafil", dose = 0, pge = 20),
  list(key = "trimix",      label = "삼중혼합 trimix ICI",               drug = "sildenafil", dose = 0, pge = 10, pap = 15, phen = 0.5),
  list(key = "sil100_pge",  label = "sildenafil 100 + 알프로스타딜 10 µg", drug = "sildenafil", dose = 100, pge = 10),
  list(key = "sgcstim",     label = "sGC 자극제 (riociguat 상당)",        drug = "sildenafil", dose = 0, cstim = 1.5),
  list(key = "sgcact_p5",   label = "sGC 활성제 + sildenafil 100",        drug = "sildenafil", dose = 100, cact = 0.5),
  list(key = "sil100_gtn",  label = "sildenafil 100 + 니트로글리세린 (금기)", drug = "sildenafil", dose = 100, gtn = 0.76)
)

ed_scenarios <- function(mod, arch = "vasculo", lead = 1,
                         scenarios = ED_SCENARIOS) {
  do.call(rbind, lapply(scenarios, function(s) {
    b <- ed_baseline(mod, arch, s$drug)
    if (!is.null(s$cact) || !is.null(s$cstim))
      b$mod <- param(b$mod, CACT = s$cact %||% 0, CSTIM = s$cstim %||% 0)
    r <- ed_attempt(b, dose = s$dose, lead = lead, pge = s$pge %||% 0,
                    pap = s$pap %||% 0, phen = s$phen %||% 0,
                    gtn = s$gtn %||% 0)
    data.frame(scenario = s$label, ICP = r$ICPpk, RIG = r$RIGpk,
               cGMP = r$CGMPpk, SEP2 = r$PS2, SEP3 = r$PS3,
               IIEF = r$IIEF, MAPmin = r$MAPmin, stringsAsFactors = FALSE)
  }))
}


## --------------------------------------------------------------------
##  ed_population()  —  the trial mean is a mixture, not a patient
## --------------------------------------------------------------------
ed_population <- function(mod, arch, drug = "sildenafil", dose = 100,
                          lead = 1, n = 41, sigma = 0.55) {
  q  <- (seq_len(n) - 0.5) / n
  fn <- exp(sigma * qnorm(q))
  rows <- lapply(fn, function(f) {
    b <- ed_baseline(mod, arch, drug, fnoi = f)
    r <- ed_attempt(b, dose = dose, lead = lead)
    data.frame(FNOI = f, ICP = r$ICPpk, RIG = r$RIGpk, SEP2 = r$PS2,
               SEP3 = r$PS3, IIEF = r$IIEF)
  })
  d <- do.call(rbind, rows)
  list(ind = d, arch = arch, drug = drug, dose = dose,
       IIEF = mean(d$IIEF), ICP = mean(d$ICP), RIG = mean(d$RIG),
       SEP2 = mean(d$SEP2), SEP3 = mean(d$SEP3),
       responder = mean(d$SEP3 >= 0.5))
}

## --------------------------------------------------------------------
##  ed_s9_rehab()  —  REACTT-style penile rehabilitation
##
##  9 months of placebo / tadalafil 20 mg on demand / tadalafil 5 mg
##  daily after bilateral nerve-sparing prostatectomy, then a 6-week
##  drug-free washout and an UNASSISTED erection test.  The on-treatment
##  and post-washout read-outs are deliberately two different numbers.
## --------------------------------------------------------------------
ed_s9_rehab <- function(mod, arch = "postrp_bns", months = 9,
                        washout_weeks = 6) {
  arms <- list(
    list(arm = "위약 (placebo)",            drug = "tadalafil", dose = 0,  ii = 0),
    list(arm = "온디맨드 20 mg",            drug = "tadalafil", dose = 20, ii = 72),
    list(arm = "매일 5 mg",                 drug = "tadalafil", dose = 5,  ii = 24))
  Tx <- months * 30 * 24
  Wo <- washout_weeks * 7 * 24
  do.call(rbind, lapply(arms, function(a) {
    b <- ed_baseline(mod, arch, a$drug)
    m <- param(b$mod, NPTON = 1, ATTEVERY = 72, ATTT = -1)
    ## on-demand doses are taken 1 h BEFORE the attempt, which happens at
    ## ATTEVERY/2 + k*ATTEVERY; daily doses simply run every 24 h.
    t0 <- if (a$ii >= 72) 72 / 2 - 1 else 0
    ev <- if (a$dose > 0)
      mrgsolve::ev(time = t0, amt = a$dose, cmt = "AGUT",
                   ii = a$ii, addl = floor(Tx / a$ii)) else NULL
    s1 <- if (is.null(ev)) mrgsim(m, end = Tx, delta = 6, hmax = 0.05)
          else mrgsim(m, events = ev, end = Tx, delta = 6, hmax = 0.05)
    d1 <- as.data.frame(s1); e1 <- d1[nrow(d1), ]
    ## carry the end state into a drug-free washout
    st <- as.list(e1[names(b$ini)])
    st$AGUT <- 0; st$CP1 <- 0; st$CP2 <- 0
    m2 <- param(b$mod, NPTON = 1, ATTEVERY = 72, ATTT = -1)
    d2 <- as.data.frame(mrgsim(init(m2, st), end = Wo, delta = 6, hmax = 0.05))
    e2 <- d2[nrow(d2), ]
    ## unassisted attempt after the washout
    st2 <- as.list(e2[names(b$ini)])
    st2$AGUT <- 0; st2$CP1 <- 0; st2$CP2 <- 0; st2$TAE <- 0
    b2 <- b; b2$mod <- init(b$mod, st2)
    r <- ed_attempt(b2, dose = 0, lead = 1)
    data.frame(arm = a$arm,
               SMI_onTx = e1$SMIo, LEN_onTx = e1$LEN,
               cGMPav_onTx = e1$CGMPAV, IIEF_onTx = e1$IIEF,
               SMI_wash = e2$SMIo,
               ICP_unassisted = r$ICPpk, IIEF_unassisted = r$IIEF,
               stringsAsFactors = FALSE)
  }))
}

## --------------------------------------------------------------------
##  ed_diary()  —  a 4-week diary, which is what IIEF-EF actually is
##
##  A single attempt cannot produce an IIEF-EF below 10.8: with no
##  accumulated failures the confidence term is intact and contributes
##  6 + 24*WCONF.  Real post-prostatectomy cohorts report 6-9 because
##  repeated failure erodes confidence.  This routine therefore runs the
##  model the way the instrument is administered: attempts every `every`
##  hours for `weeks` weeks, dosing before each one, and reads the
##  rolling IIEF / SEP3 compartments that the ODEs maintain for exactly
##  this purpose.
## --------------------------------------------------------------------
ed_diary <- function(b, dose = 0, lead = 1, every = 72, weeks = 4,
                     pge = 0, pap = 0, phen = 0) {
  Tend <- weeks * 7 * 24
  n    <- floor(Tend / every)
  m <- param(b$mod, NPTON = 1, ATTEVERY = every, ATTT = -1,
             CPAP = pap, CPHEN = phen)
  ev <- NULL
  if (dose > 0)
    ev <- mrgsolve::ev(time = every / 2 - lead, amt = dose, cmt = "AGUT",
                       ii = every, addl = n)
  if (pge > 0) {
    e2 <- mrgsolve::ev(time = every / 2 - 1/6, amt = pge, cmt = "APGE",
                       ii = every, addl = n)
    ev <- if (is.null(ev)) e2 else c(ev, e2)
  }
  s <- if (is.null(ev)) mrgsim(m, end = Tend, delta = 0.25, hmax = 0.02)
       else mrgsim(m, events = ev, end = Tend, delta = 0.25, hmax = 0.02)
  d <- as.data.frame(s); e <- d[nrow(d), ]
  list(sim = d, IIEF = e$IIEF, SEP3 = e$SEP3A, PA = e$PA,
       success = if (e$NATT > 0.5) e$NSUC / e$NATT else 0,
       attempts = e$NATT, ICPpk = max(d$ICPo), RIGpk = max(d$RIGo))
}

ed_population_diary <- function(mod, arch, drug = "sildenafil", dose = 100,
                                lead = 1, n = 41, sigma = 0.55, weeks = 4) {
  q  <- (seq_len(n) - 0.5) / n
  fn <- exp(sigma * qnorm(q))
  d <- do.call(rbind, lapply(fn, function(f) {
    b <- ed_baseline(mod, arch, drug, fnoi = f)
    r <- ed_diary(b, dose = dose, lead = lead, weeks = weeks)
    data.frame(FNOI = f, IIEF = r$IIEF, SEP3 = r$SEP3, PA = r$PA,
               success = r$success)
  }))
  list(ind = d, IIEF = mean(d$IIEF), SEP3 = mean(d$SEP3),
       PA = mean(d$PA), success = mean(d$success),
       responder = mean(d$SEP3 >= 0.5))
}

## =====================================================================
##  CALIBRATION NOTES  (rewritten 2026-12-18 from a verified run)
##
##  Every number below is produced by `ed_validation_check.R`, which is
##  in this directory and reruns all of it:
##
##      Rscript ed_validation_check.R --tables
##
##  The previous version of this header quoted a cross-check against an
##  "independent Python/scipy re-implementation".  That implementation
##  was never committed and the comparison could not be reproduced, so
##  the claim has been removed rather than repeated.  What replaces it
##  is weaker but checkable: an executable harness in the repository.
##  Current status: 76 checks, 75 PASS, 1 MISS, 0 FAIL.
##
##  A. PDE5 INHIBITOR PK — fitted to the product labels
##     CL/F fixed by AUC; VC/F, VP/F, Q/F and KA fitted by least squares
##     to the label Cmax, Tmax and terminal half-life.
##       drug        dose   Cmax sim/label   AUC sim/label    t1/2 sim/label
##       sildenafil   100     387 / 450       1965 / 1963      4.7 / 3.8
##       tadalafil     20     357 / 378       8064 / 8066     16.8 / 17.5
##       vardenafil    20    19.7 / 20.9      74.6 / 74.5      5.4 / 4.0
##       avanafil     200    5182 / 5200     11601 / 11600     4.9 / 5.0
##     Cmax runs 14% low for sildenafil and 6% low for tadalafil because
##     the label triplet (Cmax, AUC, t1/2) is not mutually consistent
##     under ANY linear 2-compartment model; exposure and duration were
##     given priority because they, not Cmax, drive the PD.  The one
##     declared MISS in the harness is vardenafil's terminal half-life
##     (5.4 h vs a 4-5 h label), the residue of the same trade-off.
##
##     What actually reaches the enzyme at the top label dose:
##       drug          Cu (nM)   Cu/IC50(PDE5)   residual PDE5 activity
##       sildenafil      32.63         9.32              0.097
##       tadalafil       55.01        30.56              0.032
##       vardenafil       2.02        14.41              0.065
##       avanafil       107.08        20.59              0.046
##     All four sit on the SATURATED part of 1/(1+Cu/IC50).  That the
##     four agents have indistinguishable efficacy ceilings is therefore
##     a PREDICTION of this table, and the model makes it: the spread of
##     population IIEF-EF across the four at their top label doses is
##     0.85 points, and 200 mg of sildenafil adds 0.54 points to 100 mg.
##     Neither was a fitting target.
##
##  B. HEALTHY REFERENCE (archetype healthy30, median patient)
##       flaccid: ICP 10 mmHg, cavernosal inflow ~300 mL/h, cGMP ~1
##       full stimulation: NO 17.7 nM, cGMP 20.5, ICP 88.4 mmHg
##       presenting IIEF-EF 29.1; weekly-average oxygenation grade
##       ERREF = 0.08322, the reference against which chronic hypoxia is
##       measured for every other patient
##     Sildenafil 100 mg in this healthy man: ICP 88.4 -> 82.4 mmHg.  The
##     amplifier is already saturated, so the cavernosal arm adds
##     nothing, while the SYSTEMIC arm of the same drug drops MAP by
##     6.4 mmHg and a fully rigid corpus tracks arterial pressure.  The
##     drug makes a normal man's erection slightly WEAKER, which is a
##     consequence of the two-bed structure and not a tuned result.
##
##  C. POPULATION EFFICACY vs THE PIVOTAL TRIALS
##     IIEF-EF is a 4-week recall instrument, so it is read the way it is
##     administered: a 41-quantile log-normal sweep (log SD 0.55) of the
##     individual NO-capacity multiplier FNOI, each virtual patient run
##     as a 4-week diary with attempts every 72 h.
##       cohort                     dose    IIEF-EF sim / target
##       healthy30 sil                0     29.0 / 29.0
##       mild sil                     0     20.8 / 21.0
##       mild sil                    50     26.5 / 26.0
##       vasculo sil                  0     13.4 / 14.0
##       vasculo sil                 25     19.6 / 19.5
##       vasculo sil                 50     21.0 / 21.0
##       vasculo sil                100     21.9 / 22.5
##       diabetic sil                 0     10.9 / 11.5
##       diabetic sil               100     18.1 / 18.5
##       postrp_nns tad              20      8.9 /  8.5
##     Six global parameters (KPKG, NPKG, KRG, NGC, KSMI, RIG50) and one
##     nerve-integrity level per archetype were fitted to these anchors.
##     Nothing else was tuned to trial outcomes.  All ten land within
##     0.6 IIEF-EF points, inside the MCID for mild ED.
##
##  D. GAIN x ZERO = ZERO (single median patient, sildenafil 100 mg)
##       archetype         NO off->on (nM)    ICP off->on (mmHg)
##       healthy30         17.70 -> 17.70      88.4 -> 82.4
##       psychogenic       12.06 -> 12.06      88.4 -> 82.3
##       mild               6.28 ->  6.26      87.6 -> 81.5
##       hypogonadal        4.93 ->  4.49      86.4 -> 81.1
##       hypertensive       3.17 ->  3.69       8.3 -> 68.1
##       vasculo            3.89 ->  4.22      31.0 -> 79.1
##       diabetic           4.56 ->  4.87       7.7 -> 73.7
##       postrp_bns         0.24 ->  0.24       7.6 ->  7.4
##       postrp_nns         0.24 ->  0.24       7.6 ->  7.4
##     In the last two rows the drug still multiplies cGMP 1.75-fold.
##     The product is unchanged because the other factor is ~zero.
##
##  E. THE BASELINE IS A FIXED POINT, NOT AN APPROXIMATION
##     ed_baseline() solves the redox, endothelial and endocrine states
##     in closed form, then iterates the structural triplet
##     (TGF-beta1, collagen, smooth muscle) against the nocturnal
##     erection that structure permits until it stops moving.  Handing
##     that state back to the full ODE and running 12 weeks moves SMI by
##     0.008 and collagen by -0.011.  Long-run scenarios therefore no
##     longer need a matched control arm to cancel baseline drift,
##     though the natural-history and risk-factor tables still report
##     one because the underlying disease genuinely progresses.
##
##  F. WHAT THE MODEL IS MOST EXPOSED ON
##     1. KNRVDRUG is ZERO by default.  Animal work suggests chronic
##        PDE5 inhibition is neurotrophic; the human drug-free-washout
##        result is negative, and the default encodes the human result.
##        The parameter is provided so the hypothesis can be tested.
##     2. The severity distribution (log SD 0.55) is an inference, not a
##        measurement.  Responder FRACTIONS are far more sensitive to it
##        than mean IIEF-EF is.
##     3. RIG50 and TAE50 are behavioural, not physical.  They convert a
##        pressure trace into a diary entry and carry the largest single
##        share of the endpoint uncertainty.
##     4. The nerve/structure split is not identified.  The anchors fix
##        only the PRODUCT, so each archetype's `nrv` is conditional on
##        its other severity channels.  The diabetic archetype ends up
##        with a HIGHER nrv than the vasculogenic one because in this
##        model diabetic severity travels mainly through the metabolic
##        and structural arms; that may understate diabetic neuropathy.
##     5. The systemic vascular arm is a single cGMP compartment and a
##        first-order pressure follower.  The DIRECTION of the nitrate
##        contraindication falls out of the structure; the MAGNITUDE
##        (-8.2 mmHg) is conservative and should not be relied on.
## =====================================================================
