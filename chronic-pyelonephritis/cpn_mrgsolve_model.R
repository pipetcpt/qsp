## ============================================================================
##  Chronic Pyelonephritis / Reflux Nephropathy (CPN) QSP model
##  mrgsolve implementation, v2
##  v1: 2026-06-20 (Claude Code Routine) · v2 rebuild: 2026-12-15 (validation)
##
##  Time unit: DAYS throughout (PK rate constants converted from /h).
##  Bacterial states are log10 CFU; their derivatives are the exact log10
##  transform of the underlying count equation, (mu - kill)/ln(10).
##
##  Why a rebuild (see cpn_validation_report.md):
##    v1 never compiled (12 compartments in $CAPTURE). Patched to run, a
##    kidney that was never infected still scarred to the 90 % cap and ended
##    with exactly the same scar as the infected one; the untreated infection
##    self-cleared in 3 h (immune kill ~9 log10/h); complete scarring cost
##    4.5 mL/min of GFR, so no arm could ever leave CKD G1; biofilm rose
##    monotonically to 1; the "fAUC/MIC" index was an instantaneous
##    concentration ratio; nitrofurantoin urinary amounts (mg) were compared
##    with an EC50 in ug/mL; and nothing in the model could generate a
##    recurrence, although recurrence prevention was its main claim.
##
##  Structure (28 ODEs)
##    PK (9)       ciprofloxacin gut / central / peripheral and bladder urine;
##                 trimethoprim gut / central and bladder urine;
##                 nitrofurantoin gut and bladder urine
##    Infection(3) BB bladder bacteriuria (log10 CFU/mL),
##                 BK renal parenchymal burden (log10 CFU/g),
##                 BIO intracellular / biofilm reservoir fraction
##    Host (6)     NEU renal neutrophils, MAC macrophages, IL6, CRP,
##                 RES resistant fraction of the colonising population,
##                 IMM mucosal / trained immunity
##    Fibrosis (4) TGFB, MYO myofibroblasts, COL interstitial collagen,
##                 SCAR irreversible cortical scar fraction (DMSA defect)
##    Kidney (4)   FM functional nephron mass, UPR proteinuria,
##                 MAP mean arterial pressure, CUMAKI cumulative AKI-days
##    Risk (3)     SURV recurrence-free probability, CUMEP expected episodes,
##                 IMM mucosal / trained immunity
##
##  The uninfected kidney is an exact fixed point of every state except the
##  two risk accumulators (SURV decays at the colonisation hazard by
##  construction). Scar and nephron loss are irreversible: collagen
##  degradation is MMP-limited and SCAR has a non-negative derivative.
##
##  Fitted parameters (3; one anchor each, everything else is held out):
##    H0     colonisation / recurrence hazard   <- RIVUR 2014 placebo arm
##    EPPX   max. prophylactic efficacy         <- RIVUR 2014 TMP-SMX arm
##    KSEL   resistance selection rate          <- RIVUR 2014 isolate resistance
##    KSA    acute scar formation coefficient   <- Shaikh 2010 DMSA meta-analysis
##  Fits live in cpn_vp.R; the values below are the fitted values.
## ============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

cpn_code <- '
$PROB Chronic pyelonephritis / reflux nephropathy QSP model v2 (days)

$PARAM @annotated
// ----------------------- host and risk factors -----------------------------
VURG   : 0     : vesicoureteral reflux grade (0-5, Int. Reflux Study) (.)
RESID  : 0     : post-void residual / bladder emptying defect (0-1) (.)
OBSTR  : 0     : obstructive uropathy or stone (0-1) (.)
DIAB   : 0     : diabetes mellitus (0/1) (.)
RISK   : 1     : other host susceptibility multiplier on colonisation (.)
SCARS  : 1     : individual susceptibility to scarring (.)
IMMC   : 1     : individual efficiency of parenchymal bacterial clearance (.)
TSURG  : 1e9   : day of antireflux surgery / relief of obstruction (d)
GFR0   : 100   : GFR of the intact nephron mass (mL/min/1.73m2)
MAP0   : 93    : baseline mean arterial pressure (mmHg)
AGEDEC : 0     : age-related GFR decline (mL/min/1.73m2 per year)
ACEI   : 0     : ACE inhibitor / ARB at full dose (0/1) (.)
TACEI  : 0     : day ACE inhibition starts (d)

// ----------------------- organism -----------------------------------------
MICC   : 0.016 : ciprofloxacin MIC of the wild-type strain (mg/L)
MICT   : 0.5   : trimethoprim MIC of the wild-type strain (mg/L)
MICN   : 16    : nitrofurantoin MIC of the wild-type strain (mg/L)
RFC    : 64    : MIC fold-rise in the ciprofloxacin-resistant subpopulation (.)
RFT    : 64    : MIC fold-rise in the trimethoprim-resistant subpopulation (.)
RFN    : 4     : MIC fold-rise in the nitrofurantoin-resistant subpopulation (.)
RES0   : 0.02  : resistant fraction maintained without antibiotic pressure (.)
KSEL   : 0.0214 : resistance selection rate under drug pressure (1/d) [fitted]
KREV   : 0.004 : reversion of resistance after pressure stops (1/d)

// ----------------------- ciprofloxacin PK ----------------------------------
KACIP  : 24    : absorption rate constant (1/d)
FCIP   : 0.70  : oral bioavailability (.)
VCCIP  : 95    : central volume (L)
VPCIP  : 120   : peripheral volume (L)
QCIP   : 450   : intercompartmental clearance (L/d)
CLCIP  : 720   : plasma clearance (L/d)
FUCIP  : 0.70  : unbound fraction in plasma (.)
FECIP  : 0.45  : fraction of systemic clearance that is renal and unchanged (.)
KPCIP  : 3.0   : kidney tissue-to-plasma partition coefficient (.)

// ----------------------- trimethoprim PK (TMP of TMP-SMX) ------------------
KATMP  : 16.8  : absorption rate constant (1/d)
FTMP   : 0.95  : oral bioavailability (.)
VCTMP  : 110   : volume of distribution (L)
CLTMP  : 180   : plasma clearance (L/d)
FUTMP  : 0.55  : unbound fraction in plasma (.)
FETMP  : 0.60  : renal fraction of clearance, unchanged drug (.)
KPTMP  : 2.0   : kidney tissue-to-plasma partition coefficient (.)

// ----------------------- nitrofurantoin PK (urinary only) ------------------
KANIT  : 36    : absorption rate constant (1/d)
FNIT   : 0.80  : oral bioavailability (.)
FENIT  : 0.40  : fraction of the absorbed dose excreted unchanged in urine (.)

// ----------------------- urine handling ------------------------------------
QURINE : 1.5   : urine output (L/d)
VBL    : 0.25  : mean bladder volume between voids (L)

// ----------------------- bacterial dynamics --------------------------------
MUB    : 20    : max. growth rate in urine (1/d)
MUK    : 9     : max. growth rate in renal parenchyma (1/d)
BBMAX  : 9     : carrying capacity in urine (log10 CFU/mL)
BKMAX  : 9     : carrying capacity in parenchyma (log10 CFU/g)
KWASH  : 10    : washout of planktonic bacteria by voiding (1/d)
KURO   : 6     : urothelial innate clearance, intact immunity (1/d)
KADU   : 14    : adaptive immune clearance of bacteriuria, fully primed (1/d)
KADK   : 16    : adaptive immune clearance in the parenchyma, fully primed (1/d)
IMPO   : 0.5   : impairment of parenchymal clearance by obstruction (.)
IMPDRG : 0.75  : loss of antibiotic delivery behind an obstruction (.)
IMPD   : 0.4   : impairment of parenchymal clearance by diabetes (.)
IMPV   : 0.09  : impairment of parenchymal clearance per VUR grade (.)
KINN   : 2.5   : constitutive innate clearance in parenchyma (1/d)
KASC   : 1.2   : rate at which the kidney is seeded from the bladder (1/d)
DLT0   : 4     : log10 gap between bladder and kidney burden without reflux (.)
VURA   : 1.1   : narrowing of that gap per VUR grade (log10) (.)
EPSB   : 0.08  : width of the extinction boundary of the bacterial states (log10)
KNK    : 9     : max. neutrophil-mediated kill in parenchyma (1/d)
KN50   : 1.2   : neutrophil level at half-maximal kill (.)
KMK    : 1.5   : max. macrophage-mediated kill (1/d)
BFLOOR : -2    : eradication floor of the bacterial states (log10 CFU)
BTHR   : 0     : parenchymal burden that starts the host response (log10 CFU/g)
KSIG   : 1.5   : burden above threshold at half-maximal host response (log10)
KBIO   : 0.30  : entry into the intracellular / biofilm reservoir (1/d)
KOUT   : 0.15  : exit from the reservoir back to the replicating pool (1/d)
KREL   : 0.9   : re-seeding of the parenchyma from the reservoir (1/d)
BRESL  : 2.5   : burden the reservoir can sustain (log10 CFU/g)
PROTB  : 0.93  : fraction of antibiotic kill the reservoir is protected from (.)
BIOMAX : 0.9   : maximum reservoir fraction (.)

// ----------------------- antibiotic PD -------------------------------------
EMAXC  : 12.5  : ciprofloxacin max. kill rate (1/d)
EC50C  : 1.6   : free concentration / MIC at half-maximal cipro kill (.)
HC     : 1.4   : Hill coefficient, ciprofloxacin (.)
EMAXT  : 9.0   : trimethoprim-sulfamethoxazole max. kill rate (1/d)
EC50T  : 1.5   : free concentration / MIC at half-maximal TMP-SMX kill (.)
HT     : 1.6   : Hill coefficient, trimethoprim (.)
EMAXN  : 7.0   : nitrofurantoin max. kill rate in urine (1/d)
EC50N  : 1.5   : urinary concentration / MIC at half-maximal kill (.)
HN     : 2.0   : Hill coefficient, nitrofurantoin (.)

// ----------------------- inflammation --------------------------------------
KNIN   : 4.5   : neutrophil recruitment to the infected parenchyma (1/d)
KNOUT  : 1.1   : neutrophil resolution (1/d)
KMIN   : 0.9   : macrophage recruitment (1/d)
KNM    : 0.25  : neutrophil-driven macrophage recruitment (1/d)
KMOUT  : 0.12  : macrophage resolution (1/d)
IL6B   : 2     : baseline serum IL-6 (pg/mL)
KDIL6  : 12    : IL-6 turnover (1/d)
EIL6N  : 70    : IL-6 produced per unit renal neutrophil infiltrate (pg/mL)
EIL6M  : 5     : IL-6 produced per unit macrophage infiltrate (pg/mL)
CRPB   : 1     : baseline C-reactive protein (mg/L)
KDCRP  : 0.88  : CRP elimination, t1/2 19 h (1/d)
CRPMAX : 230   : maximum IL-6-driven CRP (mg/L)
KCRP50 : 62    : IL-6 above baseline at half-maximal CRP (pg/mL)

// ----------------------- fibrosis and scarring ------------------------------
KDTGF  : 0.6   : TGF-beta1 turnover (1/d)
ETGN   : 0.30  : TGF-beta1 induction per unit neutrophil infiltrate (.)
ETGM   : 0.55  : TGF-beta1 induction per unit macrophage infiltrate (.)
ETGP   : 0.45  : TGF-beta1 induction per g/d of proteinuria above normal (.)
KMYO   : 0.08  : myofibroblast activation by TGF-beta1 (1/d)
KDMYO  : 0.10  : myofibroblast deactivation / apoptosis (1/d)
VDEG   : 0.012 : maximum (MMP-limited) collagen degradation (1/d)
COLMX  : 6     : maximum interstitial collagen (.)
KMC    : 1.4   : collagen at half-maximal degradation (.)
KSA    : 0.0209: acute scar formation per unit neutrophil burst (1/d) [fitted]
KSA50  : 1.8   : neutrophil infiltrate at half-maximal acute scarring (.)
KSC    : 6e-5  : chronic scar formation per unit excess collagen (1/d)
SCARMX : 0.95  : maximum scarred fraction of the cortex (.)
PSCAR  : 0     : protective effect of immediate antibiotic therapy (0-1) (.)

// ----------------------- kidney function ------------------------------------
KCKD   : 0.00035 : nephron loss driven by proteinuria (1/d)
KU50   : 1.2     : proteinuria at half-maximal nephron loss (g/d)
EACEIP : 0.40    : ACE inhibitor effect on proteinuria (.)
EACEIN : 0.45    : ACE inhibitor effect on the nephron-loss rate (.)
HFMAX  : 0.55    : maximum single-nephron hyperfiltration (.)
KHF    : 0.35    : nephron loss at half-maximal hyperfiltration (.)
UPRB   : 0.08    : normal urinary protein (g/d)
UPRMAX : 3.0     : maximum proteinuria from nephron loss (g/d)
KUP50  : 0.60    : nephron loss at half-maximal proteinuria (.)
UPRTH  : 0.30    : proteinuria above which nephrons are progressively lost (g/d)
KUPR   : 0.03    : proteinuria turnover (1/d)
KMAP   : 0.02    : blood-pressure turnover (1/d)
DMAPMX : 26      : maximum rise in MAP from scarred kidney (mmHg)
KMAP50 : 0.45    : nephron loss at half-maximal hypertension (.)
EACEIB : 12      : MAP lowered by ACE inhibition (mmHg)
EAKI   : 0.45    : maximum acute GFR loss during acute pyelonephritis (.)
KAKI50 : 2.0     : neutrophil infiltrate at half-maximal acute GFR loss (.)

// ----------------------- recurrence hazard ----------------------------------
H0     : 0.000178: baseline colonisation hazard (1/d) [fitted]
VURH   : 0.42    : extra hazard per VUR grade (.)
RESH   : 1.3     : extra hazard from incomplete bladder emptying (.)
OBSH   : 1.5     : extra hazard from obstruction (.)
DIABH  : 0.6     : extra hazard from diabetes (.)
EPPX   : 0.95    : maximum efficacy of antibiotic prophylaxis while the urine is inhibitory (.)
EPPX50 : 1.0     : urinary concentration / MIC at half-maximal prophylaxis (.)
EIMM   : 0.45    : protection from mucosal immunity after an episode (.)
KIMM   : 0.12    : acquisition of adaptive / mucosal immunity during infection (1/d)
KDIMM  : 0.0035  : loss of mucosal immunity (1/d)

$MAIN
// Initial conditions live in $INIT (literals), never here, so that an
// explicit init() from R is honoured. set_baseline() in this file keeps
// MAP, RES and the bacterial floor consistent with MAP0, RES0 and BFLOOR.
F_CGUT = FCIP;
F_TGUT = FTMP;
F_NGUT = FNIT;

$INIT @annotated
CGUT  : 0     : ciprofloxacin in the gut (mg)
CCEN  : 0     : ciprofloxacin, central (mg)
CPER  : 0     : ciprofloxacin, peripheral (mg)
CURI  : 0     : ciprofloxacin in bladder urine (mg)
TGUT  : 0     : trimethoprim in the gut (mg)
TCEN  : 0     : trimethoprim, central (mg)
TURI  : 0     : trimethoprim in bladder urine (mg)
NGUT  : 0     : nitrofurantoin in the gut (mg)
NURI  : 0     : nitrofurantoin in bladder urine (mg)
BB    : -2    : bladder bacteriuria, sterile floor (log10 CFU/mL)
BK    : -2    : renal parenchymal burden, sterile floor (log10 CFU/g)
BIO   : 0     : intracellular / biofilm reservoir (.)
NEU   : 0     : renal neutrophil infiltrate (.)
MAC   : 0     : renal macrophage infiltrate (.)
IL6   : 2     : serum IL-6 (pg/mL)
CRP   : 1     : serum CRP (mg/L)
TGFB  : 1     : renal TGF-beta1 (.)
MYO   : 1     : myofibroblasts (.)
COL   : 1     : interstitial collagen (.)
SCAR  : 0     : cortical scar fraction (.)
FM    : 1     : functional nephron mass (.)
UPR   : 0.08  : urinary protein (g/d)
MAP   : 93    : mean arterial pressure (mmHg)
CUMAKI: 0     : cumulative AKI burden (GFR-fraction-days)
SURV  : 1     : probability of no new episode (.)
CUMEP : 0     : expected number of new episodes (.)
RES   : 0.02  : resistant fraction of the colonising population (.)
IMM   : 0     : adaptive / mucosal immunity (.)

$ODE
// ======================= concentrations ====================================
// concentrations are floored at zero: lsoda can return a small negative
// amount at the end of a dosing interval, and pow(negative, Hill) is NaN
double CPC  = (CCEN > 0.0) ? CCEN / VCCIP : 0.0;  // cipro plasma (mg/L)
double CPT  = (TCEN > 0.0) ? TCEN / VCTMP : 0.0;  // TMP plasma (mg/L)
double CUC  = (CURI > 0.0) ? CURI / VBL : 0.0;    // cipro urine (mg/L)
double CUT  = (TURI > 0.0) ? TURI / VBL : 0.0;    // TMP urine (mg/L)
double CUN  = (NURI > 0.0) ? NURI / VBL : 0.0;    // nitrofurantoin urine (mg/L)
double CKC  = KPCIP * FUCIP * CPC;                // free cipro, kidney tissue
double CKT  = KPTMP * FUTMP * CPT;                // free TMP, kidney tissue
double KVOID = QURINE / VBL;                      // urine turnover (1/d)

// ======================= PK ================================================
dxdt_CGUT = -KACIP * CGUT;
dxdt_CCEN =  KACIP * CGUT - (CLCIP / VCCIP + QCIP / VCCIP) * CCEN
             + QCIP / VPCIP * CPER;
dxdt_CPER =  QCIP / VCCIP * CCEN - QCIP / VPCIP * CPER;
dxdt_CURI =  FECIP * CLCIP * CPC - KVOID * CURI;

dxdt_TGUT = -KATMP * TGUT;
dxdt_TCEN =  KATMP * TGUT - CLTMP / VCTMP * TCEN;
dxdt_TURI =  FETMP * CLTMP * CPT - KVOID * TURI;

dxdt_NGUT = -KANIT * NGUT;
dxdt_NURI =  FENIT * KANIT * NGUT - KVOID * NURI;

// ======================= resistance-adjusted MICs ==========================
double MCE = MICC * (1.0 + (RFC - 1.0) * RES);
double MTE = MICT * (1.0 + (RFT - 1.0) * RES);
double MNE = MICN * (1.0 + (RFN - 1.0) * RES);

double RC  = CKC / MCE;                           // tissue exposure indices
double RT  = CKT / MTE;
double RCU = CUC / MCE;                           // urinary exposure indices
double RTU = CUT / MTE;
double RNU = CUN / MNE;

// an obstructed, poorly perfused segment sees far less drug (pyonephrosis
// needs drainage, not a longer course)
double DRGK  = 1.0 - IMPDRG * OBSTR;
double KILLK = (EMAXC * pow(RC,  HC) / (pow(EC50C, HC) + pow(RC,  HC))
             +  EMAXT * pow(RT,  HT) / (pow(EC50T, HT) + pow(RT,  HT))) * DRGK;
double KILLU = EMAXC * pow(RCU, HC) / (pow(EC50C, HC) + pow(RCU, HC))
             + EMAXT * pow(RTU, HT) / (pow(EC50T, HT) + pow(RTU, HT))
             + EMAXN * pow(RNU, HN) / (pow(EC50N, HN) + pow(RNU, HN));

// ======================= host response signal ==============================
double EXC = (BK > BTHR) ? BK - BTHR : 0.0;
double SIG = (EXC > 0.0) ? EXC / (KSIG + EXC) : 0.0;   // 0 in the clean kidney

// ======================= bladder bacteriuria ===============================
double NB  = pow(10.0, BB);
double SURGN = (SOLVERTIME >= TSURG) ? 0.0 : 1.0;      // reflux corrected
double VUReff = VURG * SURGN;
// smooth extinction boundary: the derivative vanishes as a state reaches
// BFLOOR, so a sterile compartment is an absorbing state and lsoda does not
// chatter on a hard clamp
double PRB = (BB > BFLOOR) ? 1.0 - exp(-(BB - BFLOOR) / EPSB) : 0.0;
double muB = MUB * (1.0 - pow(10.0, BB - BBMAX));
double clrB = KWASH * (1.0 - 0.6 * RESID)
              + (KURO + KADU * IMM) * (1.0 - 0.5 * OBSTR) * (1.0 - 0.45 * DIAB)
              + KILLU * (1.0 - BIO * PROTB);
double dBB = (PRB * muB - clrB) / log(10.0);
if (dBB < 0.0) dBB = PRB * dBB;
dxdt_BB = dBB;

// ======================= renal parenchymal burden ==========================
// ascension: the kidney is seeded toward BB minus a reflux-dependent gap
double DLT = DLT0 - VURA * VUReff;
if (DLT < 0.0) DLT = 0.0;
double BKT = BB - DLT;
double ASC = (BKT > BK) ? KASC * PRB * (BKT - BK) : 0.0;   // log10/d
// relapse from the intracellular / biofilm reservoir
double REL = (BRESL > BK) ? KREL * BIO * (BRESL - BK) : 0.0;
double PRK = (BK > BFLOOR) ? 1.0 - exp(-(BK - BFLOOR) / EPSB) : 0.0;
double muK = MUK * (1.0 - pow(10.0, BK - BKMAX));
double IMK = (KINN + KADK * IMM + KNK * NEU / (KN50 + NEU) + KMK * MAC / (1.0 + MAC))
             * IMMC * (1.0 - IMPO * OBSTR) * (1.0 - IMPD * DIAB) * (1.0 - IMPV * VUReff);
double KFREE = KILLK * (1.0 - BIO * PROTB);            // reservoir protection
double dBK = (PRK * muK - IMK - KFREE) / log(10.0);
if (dBK < 0.0) dBK = PRK * dBK;
dxdt_BK = dBK + ASC + REL;

// reservoir: formed while bacteria replicate, protected from antibiotic
double dBIO = KBIO * SIG * (BIOMAX - BIO) - KOUT * BIO - 0.05 * KILLK * BIO;
if (BIO <= 0.0 && dBIO < 0.0) dBIO = 0.0;
dxdt_BIO = dBIO;

// ======================= inflammation ======================================
dxdt_NEU = KNIN * SIG - KNOUT * NEU;
dxdt_MAC = KMIN * SIG + KNM * NEU - KMOUT * MAC;
double IL6T = IL6B + EIL6N * NEU + EIL6M * MAC;
dxdt_IL6 = KDIL6 * (IL6T - IL6);
double DIL = (IL6 > IL6B) ? IL6 - IL6B : 0.0;
double CRPT = CRPB + CRPMAX * DIL / (KCRP50 + DIL);
dxdt_CRP = KDCRP * (CRPT - CRP);

// ======================= resistance selection ==============================
double PRESS = RCU / (1.0 + RCU) + RTU / (1.0 + RTU) + RNU / (1.0 + RNU);
dxdt_RES = KSEL * PRESS * RES * (1.0 - RES) - KREV * (RES - RES0);

// ======================= fibrosis ==========================================
double DUP = (UPR > UPRB) ? UPR - UPRB : 0.0;
double TGFT = 1.0 + ETGN * NEU + ETGM * MAC + ETGP * DUP;
dxdt_TGFB = KDTGF * (TGFT - TGFB);
dxdt_MYO  = KMYO * (TGFB - 1.0) - KDMYO * (MYO - 1.0);
dxdt_COL  = VDEG / (KMC + 1.0) * MYO * (COLMX - COL) / (COLMX - 1.0)
            - VDEG * COL / (KMC + COL);

double ACNOW = (SOLVERTIME >= TACEI) ? ACEI : 0.0;
double DCOL = (COL > 1.0) ? COL - 1.0 : 0.0;
double SCARD = (SCARS * KSA * (1.0 - PSCAR) * NEU * NEU / (KSA50 * KSA50 + NEU * NEU)
                + KSC * DCOL) * (1.0 - SCAR / SCARMX);
if (SCARD < 0.0) SCARD = 0.0;
dxdt_SCAR = SCARD;

// ======================= nephron mass, proteinuria, BP =====================
double LOSS = 1.0 - FM;
double UPRT = UPRB + UPRMAX * LOSS * LOSS / (KUP50 * KUP50 + LOSS * LOSS)
              * (1.0 - EACEIP * ACNOW);
dxdt_UPR = KUPR * (UPRT - UPR);

double PUP  = (UPR > UPRTH) ? UPR - UPRTH : 0.0;   // progression needs overt proteinuria
double CKDR = KCKD * PUP / (KU50 + PUP) * (1.0 - EACEIN * ACNOW);
dxdt_FM = -SCARD - CKDR * FM - AGEDEC / (GFR0 * 365.0);
if (FM <= 0.02 && dxdt_FM < 0.0) dxdt_FM = 0.0;

double MAPT = MAP0 + DMAPMX * LOSS / (KMAP50 + LOSS) - EACEIB * ACNOW;
dxdt_MAP = KMAP * (MAPT - MAP);

double AKI = EAKI * NEU * NEU / (KAKI50 * KAKI50 + NEU * NEU);
dxdt_CUMAKI = AKI;

// ======================= recurrence hazard =================================
double PPX = EPPX * (RCU + RTU + RNU) / (EPPX50 + RCU + RTU + RNU);
double HAZ = H0 * RISK * (1.0 + VURH * VUReff) * (1.0 + RESH * RESID)
             * (1.0 + OBSH * OBSTR) * (1.0 + DIABH * DIAB)
             * (1.0 - PPX) * (1.0 - EIMM * IMM);
dxdt_IMM   = KIMM * SIG * (1.0 - IMM) - KDIMM * IMM;
dxdt_SURV  = -HAZ * SURV;
dxdt_CUMEP =  HAZ;

$TABLE
double GFR  = GFR0 * FM * (1.0 + HFMAX * (1.0 - FM) / (KHF + (1.0 - FM)))
              * (1.0 - EAKI * NEU * NEU / (KAKI50 * KAKI50 + NEU * NEU));
double SCRN = 100.0 / ((GFR > 1.0) ? GFR : 1.0) * 0.9;   // serum creatinine proxy
double CKD  = (GFR >= 90) ? 1 : (GFR >= 60) ? 2 : (GFR >= 45) ? 3 :
              (GFR >= 30) ? 3.5 : (GFR >= 15) ? 4 : 5;
double DMSA = 100.0 * SCAR;                       // DMSA cortical defect (%)
double TEMP = 36.7 + 3.0 * (IL6 - IL6B) / (70.0 + (IL6 - IL6B));
double PYU  = 5.0 + 320.0 * NEU / (1.5 + NEU);    // urine WBC / HPF
double FEVER = (TEMP >= 38.0) ? 1.0 : 0.0;
double UCFU  = BB;                                // log10 CFU/mL urine
double BACT  = (BB >= 5.0) ? 1.0 : 0.0;           // significant bacteriuria
double ERAD  = (BK <= 0.0 && BB <= 0.0) ? 1.0 : 0.0;
double SEPR  = 100.0 * (1.0 - exp(-0.0025 * pow(10.0, (BK > 6.0) ? BK - 6.0 : 0.0) * 1.0))
               * ((BK > 6.0) ? 1.0 : 0.0);        // urosepsis risk index (%)
double RECUR = 100.0 * (1.0 - SURV);              // cumulative recurrence (%)
double AUCMIC = 24.0 * FUCIP * ((CCEN > 0.0) ? CCEN / VCCIP : 0.0) / MICC;        // instantaneous fAUC24/MIC rate
double PLASC  = (CCEN > 0.0) ? CCEN / VCCIP : 0.0;
double PLAST  = (TCEN > 0.0) ? TCEN / VCTMP : 0.0;
double URINC  = CURI / VBL;
double URINT  = TURI / VBL;
double URINN  = NURI / VBL;
double TISSC  = KPCIP * FUCIP * ((CCEN > 0.0) ? CCEN / VCCIP : 0.0);

$CAPTURE GFR SCRN CKD DMSA TEMP PYU FEVER UCFU BACT ERAD SEPR RECUR AUCMIC
         PLASC PLAST URINC URINT URINN TISSC
'

mod <- mcode("cpn_qsp_v2", cpn_code, atol = 1e-10, rtol = 1e-8,
             maxsteps = 500000, hmax = 0.25, quiet = TRUE)

## ---------------------------------------------------------------------------
## Helpers
## ---------------------------------------------------------------------------
## param() with no arguments returns the parameter list, not the model
setp <- function(m, ...) {
  a <- list(...)
  if (length(a)) m <- param(m, a)
  set_baseline(m)
}

## $INIT holds literals, so when MAP0 / RES0 / BFLOOR are changed the matching
## initial conditions are updated here instead of in $MAIN (where they would
## silently override an explicit init()).
set_baseline <- function(m) {
  p <- as.list(param(m))
  init(m, MAP = p$MAP0, RES = p$RES0, BB = p$BFLOOR, BK = p$BFLOOR)
}

## times at which a switch inside $ODE changes value
disc_times <- function(m) {
  p <- as.list(param(m))
  tt <- c(p$TSURG, p$TACEI)
  tt <- tt[is.finite(tt) & tt > 0 & tt < 1e8]
  sort(unique(c(tt, tt + 1e-6)))
}

## ---- dosing (times in days) ----
dose_cipro <- function(mg = 500, per_day = 2, start = 0, days = 7)
  ev(cmt = "CGUT", amt = mg, ii = 1 / per_day, addl = days * per_day - 1, time = start)
dose_tmp <- function(mg = 160, per_day = 2, start = 0, days = 14)
  ev(cmt = "TGUT", amt = mg, ii = 1 / per_day, addl = days * per_day - 1, time = start)
## prophylaxis: nitrofurantoin 50-100 mg or TMP-SMX 2 mg/kg TMP once at night
ppx_nitro <- function(mg = 100, start = 0, days = 180)
  ev(cmt = "NGUT", amt = mg, ii = 1, addl = days - 1, time = start)
ppx_tmp <- function(mg = 40, start = 0, days = 365)
  ev(cmt = "TGUT", amt = mg, ii = 1, addl = days - 1, time = start)
ev_none <- function() ev(cmt = "CGUT", amt = 0, time = 0)

## inoculation of the bladder (a new episode): sets BB to `logcfu`
inoculate <- function(time = 0, logcfu = 5)
  ev(cmt = "BB", amt = logcfu, evid = 8, time = time)

run_scn <- function(m, events = ev_none(), end = 60, delta = 0.25,
                    init_state = NULL) {
  if (!is.null(init_state)) m <- init(m, as.list(init_state))
  mrgsim(m, events = events, end = end, delta = delta, add = disc_times(m),
         obsonly = TRUE)
}

## State of a patient presenting with acute pyelonephritis: bladder colonised
## `lead` days earlier, no treatment yet.
presenting_state <- function(m = mod, lead = 4, logcfu = 5, ...) {
  m2 <- setp(m, ...)
  o <- as.data.frame(mrgsim(init(m2, BB = logcfu), end = lead, delta = lead,
                            obsonly = TRUE))
  unlist(o[nrow(o), names(init(m2))])
}

## ---------------------------------------------------------------------------
## Treatment scenarios
## ---------------------------------------------------------------------------
scenario_list <- function() list(
  "1 Untreated acute pyelonephritis"      = list(p = list(), e = NULL),
  "2 Ciprofloxacin 500 mg bid x 7 d"      = list(p = list(), e = "cip7"),
  "3 Ciprofloxacin 500 mg bid x 14 d"     = list(p = list(), e = "cip14"),
  "4 TMP-SMX 160/800 bid x 14 d"          = list(p = list(), e = "tmp14"),
  "5 TMP-SMX x 14 d, resistant strain"    = list(p = list(RES0 = 0.9), e = "tmp14"),
  "6 Cipro 7 d, delayed by 4 days"        = list(p = list(), e = "cip7late"),
  "7 Cipro 7 d + nitrofurantoin ppx 6 mo" = list(p = list(), e = "cip7+nppx"),
  "8 Cipro 7 d + TMP-SMX ppx 12 mo"       = list(p = list(), e = "cip7+tppx"),
  "9 VUR grade IV, cipro 7 d only"        = list(p = list(VURG = 4), e = "cip7"),
  "10 VUR grade IV + TMP-SMX ppx 12 mo"   = list(p = list(VURG = 4), e = "cip7+tppx"),
  "11 VUR grade IV, ureteric reimplant"   = list(p = list(VURG = 4, TSURG = 30), e = "cip7"),
  "12 Cipro 7 d + ACE inhibitor"          = list(p = list(ACEI = 1), e = "cip7")
)

make_events <- function(code, days = 730) {
  if (is.null(code)) return(ev_none())
  parts <- strsplit(code, "+", fixed = TRUE)[[1]]
  evs <- lapply(parts, function(x) switch(x,
    cip7     = dose_cipro(500, 2, 0, 7),
    cip14    = dose_cipro(500, 2, 0, 14),
    cip7late = dose_cipro(500, 2, 4, 7),
    tmp14    = dose_tmp(160, 2, 0, 14),
    nppx     = ppx_nitro(100, 7, 180),
    tppx     = ppx_tmp(40, 7, 365)))
  Reduce(c, evs)
}

run_all <- function(lead = 2, end = 730, delta = 1, ...) {
  sl <- scenario_list()
  bind_rows(lapply(names(sl), function(nm) {
    s  <- sl[[nm]]
    m  <- do.call(setp, c(list(mod), s$p, list(...)))
    st <- presenting_state(m, lead = lead)
    as.data.frame(run_scn(m, make_events(s$e), end = end, delta = delta,
                          init_state = st)) %>% mutate(scenario = nm)
  }))
}

summarise_scenarios <- function(df) {
  df %>% group_by(scenario) %>%
    summarise(
      CRP_peak    = round(max(CRP)),
      Fever_days  = round(sum(FEVER) * (time[2] - time[1]), 1),
      BK_day7     = round(BK[which.min(abs(time - 7))], 2),
      Eradicated  = ifelse(any(ERAD > 0.5), "yes", "no"),
      Scar_pct    = round(100 * SCAR[which.max(time)], 1),
      GFR_end     = round(GFR[which.max(time)], 1),
      Prot_end    = round(UPR[which.max(time)], 2),
      MAP_end     = round(MAP[which.max(time)], 1),
      Recur_pct   = round(RECUR[which.max(time)], 1),
      Resist_pct  = round(100 * RES[which.max(time)], 1),
      .groups = "drop")
}

## ---------------------------------------------------------------------------
## Established reflux nephropathy: long-term progression with and without
## ACE inhibition, started from a sterile kidney that already carries `scar`.
## ---------------------------------------------------------------------------
nephropathy_state <- function(m = mod, scar = 0.5) {
  st <- as.list(init(set_baseline(m)))
  st$SCAR <- scar; st$FM <- 1 - scar
  p <- as.list(param(m))
  loss <- scar
  st$UPR <- p$UPRB + p$UPRMAX * loss^2 / (p$KUP50^2 + loss^2)
  st$MAP <- p$MAP0 + p$DMAPMX * loss / (p$KMAP50 + loss)
  unlist(st)
}

run_progression <- function(scar = 0.5, years = 10, acei = c(0, 1), delta = 30,
                            agedec = 0.9) {
  bind_rows(lapply(acei, function(a) {
    m <- setp(mod, ACEI = a, AGEDEC = agedec)
    as.data.frame(run_scn(m, ev_none(), end = years * 365, delta = delta,
                          init_state = nephropathy_state(m, scar))) %>%
      mutate(arm = ifelse(a > 0, "ACE inhibitor", "no RAAS blockade"))
  }))
}

if (isTRUE(getOption("cpn.autorun", FALSE))) {
  print(as.data.frame(summarise_scenarios(run_all())), width = 160)
}
