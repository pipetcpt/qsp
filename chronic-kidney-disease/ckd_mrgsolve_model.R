################################################################################
##  Chronic Kidney Disease (CKD) — QSP / PK-PD model, v2
##  ============================================================================
##  v2 replaces v1, which never compiled (10 compartments listed in $CAPTURE)
##  and, once patched, could not be integrated past t = 8.8 h of the untreated
##  run (a 1/(1 + 0.02*(FGF23-100)) term went singular because every
##  production rate was 100x too small for its stated steady state). See
##  ckd_validation_report.md for the full audit.
##
##  Organising idea
##  ---------------
##  CKD progression is modelled as the classic hyperfiltration loop:
##
##      fewer nephrons N  ->  each survivor hyperfiltrates (SNGFR ~ N^-a)
##        -> glomerular stress G = SNGFR x pressure transmission
##        -> nephron loss ~ (G - 1)^nG, amplified by inflammation and fibrosis
##        -> fewer nephrons ...
##
##  Diabetes enters where it does physiologically: enhanced proximal
##  SGLT2-mediated Na-glucose reabsorption lowers macula-densa NaCl delivery,
##  tubuloglomerular feedback (TGF) dilates the afferent arteriole, and SNGFR
##  rises. Each drug class acts on a different arm of the loop:
##
##      ACEi / ARB   efferent Ang II tone (H), systemic BP, MR-independent
##                   inflammation; reactive renin rise and Ang II escape
##      SGLT2i       restores TGF (afferent constriction) + tubular O2 demand
##      finerenone   MR-driven inflammation/fibrosis; small hemodynamic share;
##                   raises potassium
##
##  The acute eGFR dip and the slower chronic slope are therefore the SAME
##  mechanism seen twice, which is the model's main falsifiable claim: every
##  drug that lowers glomerular stress dips eGFR in week 1-2 and flattens the
##  chronic slope afterwards.
##
##  Fixed points
##  ------------
##  * Healthy kidney (N = 1, DM = 0, SBP 120, no drug): every derivative is
##    exactly zero (G = 1, injury = 0, UACR 10, MAC/TGF 1, fibrosis 0, Hb 14,
##    EPO 10, PTH 40, FGF23 60, phosphate 3.5, calcitriol 40). Age-related
##    nephron loss (kAge) defaults to 0 so that this is a true fixed point.
##  * CKD patient: ckd_patient() solves N0 analytically for the requested
##    baseline eGFR, then ckd_equilibrate() runs the model with progression
##    frozen (FREEZE = 1) so that every fast and intermediate state starts at
##    its equilibrium for that nephron mass. Only N, VC and the cumulative
##    counters then move; progression is the disease, not a transient.
##
##  Time  : DAYS. PK rates converted from per-hour literature values (x24).
##  Units : drug amounts mg (epoetin IU), concentrations mg/L; eGFR
##          mL/min/1.73 m2; UACR mg/g; SBP mmHg; K mmol/L; phosphate mg/dL;
##          PTH pg/mL; FGF23 RU/mL (C-terminal); calcitriol pg/mL; EPO mIU/mL;
##          hepcidin ng/mL; Hb g/dL; LVMI g/m2; CAC Agatston units.
##
##  ODE states (34)
##  ---------------
##  PK (12): RAM_gut, RAMT (ramiprilat), LOS_gut, EXP (EXP3174), FIN_gut, FIN,
##           FINe (MR effect site), DAPA_gut, DAPA, ESA_sc, ROX_gut, ROX;
##           ramiprilat and finerenone CL scale with eGFR
##  RAAS/BP (4): PRA (renin activity), ALDO, SBP, K
##  Kidney (6): N (nephron fraction), H (single-nephron GFR, relative),
##           UACR, MAC (macrophage/inflammation), TGFB, FIB (interstitial
##           fibrosis fraction)
##  CKD-MBD (6): PHOS, FGF23, PTH, CALC (calcitriol), KL (renal klotho), VC
##  Anemia (4): EPO, HEPC, RET (marrow/reticulocyte Hb pipeline), HB
##  Heart (1): LVMI
##  Counter (1): TESKD (days spent with eGFR < 15)
##
##  Calibration (see ckd_validate.R; tolerances in ckd_validation_anchors.csv)
##  -----------------------------------------------------------------------
##  Fitted   : DAPA-CKD T2D (acute dip -2.61, chronic slope +2.26 /y;
##             Heerspink 2021 PMID 34619108); FIDELIO-DKD (acute month-4
##             -2.45 vs placebo, chronic +1.31 /y, UACR -31 %, K +0.23;
##             Bakris 2020 PMID 33264825); ARTS-DN UACR ratios 0.79/0.76/
##             0.67/0.62 at 7.5/10/15/20 mg (Bakris 2015 PMID 26325557);
##             RENAAL UACR -35 % (Brenner 2001 PMID 11565518); roxadustat NDD
##             Hb +1.9 vs -0.4 g/dL at week 8 (Chen 2019 PMID 31340089).
##  Held out : CKD-MBD and Hb gradients across eGFR (Levin 2007 PMID 17021266;
##             Isakova 2011 PMID 21346724; Astor 2002 PMID 11853544), the
##             RENAAL risk reduction, natural-history slope, PK half-lives.
##  ============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

ckd_code <- '
$PROB CKD QSP v2 - hyperfiltration loop, RAAS/MR, SGLT2-TGF, CKD-MBD, anemia (time = days)

$SET rtol = 1e-7, atol = 1e-10, maxsteps = 1000000

$PARAM @annotated
// ---- patient ------------------------------------------------------------
N0      : 0.30  : initial nephron fraction (set by ckd_patient)
DM      : 1     : type 2 diabetes (1) or not (0)
SBP0    : 145   : untreated systolic BP set point (mmHg)
Us      : 10    : UACR scale (mg/g at N=1, G=1; set by ckd_patient)
EPOcap  : 1     : renal EPO-producing capacity multiplier (fibroblast health)
PLOAD   : 1     : dietary phosphate load (relative)
PB      : 0     : phosphate binder: fraction of absorbed phosphate removed
FREEZE  : 0     : 1 = freeze nephron loss (used only to equilibrate)
kAge    : 0     : age-related nephron loss (/day); 0 keeps healthy fixed point

// ---- glomerular hemodynamics -------------------------------------------
GFRn    : 100   : GFR of a full nephron complement at G = 1 (mL/min/1.73m2)
a_hf    : 0.30  : compensatory hyperfiltration exponent, SNGFR ~ N^-a
dDM     : 0.15  : diabetic SNGFR rise via SGLT2 / TGF (fraction)
gP      : 0.35  : pressure transmission to SNGFR (impaired autoregulation)
gE      : 0.05  : efferent Ang II exponent on SNGFR
dTGF    : 0.0806 : [fit] SGLT2i: maximal SNGFR fall by restored TGF
gMh     : 0.1589 : [fit] MR blockade: SNGFR fall at full blockade
kH      : 0.30  : SNGFR adaptation rate (/day)
Hmax    : 4.0   : ceiling on SNGFR (x normal); reached only below eGFR ~10

// ---- nephron loss -------------------------------------------------------
kN      : 3.905e-05: [fit] nephron loss rate at (G-1)=1 (/day)
nG      : 1.00  : stress exponent
wI      : 0.1583  : [fit] inflammation amplification of injury (MAC^wI)
wD      : 5.103   : [fit] metabolic (hyperglycaemic) tubular injury in diabetes
wF      : 1.00  : fibrosis amplification of injury
dHyp    : 0.7916  : [fit] SGLT2i relief of tubular O2 demand (fraction)

// ---- albuminuria --------------------------------------------------------
bU      : 0.80  : UACR rise with nephron loss (N^-bU)
nUG     : 3.00  : UACR sensitivity to glomerular stress G
uA      : 0.1173  : [fit] direct AT1 effect on permselectivity
uS      : 0.242   : [fit] SGLT2i direct UACR effect
uM      : 0.6892  : [fit] MR blockade direct UACR effect
kU      : 0.10  : UACR equilibration (/day)

// ---- RAAS / BP / K ------------------------------------------------------
kR      : 4.0   : renin equilibration (/day)
gR      : 0.70  : AT1 negative feedback on renin
fchy    : 0.15  : non-ACE (chymase) Ang II generation
kAl     : 4.0   : aldosterone equilibration (/day)
gAA     : 0.25  : AT1 drive of aldosterone (weak: aldosterone escape on chronic ACEi/ARB)
gAK     : 1.00  : potassium drive of aldosterone
mrDM    : 0.30  : MR over-activation in diabetes (Rac1 etc.)
gA      : 15.0  : SBP change per unit AT1 signal (mmHg)
gMRb    : 5.0   : SBP fall at full MR blockade (mmHg)
dS      : 3.8   : SBP fall at full SGLT2 inhibition (mmHg)
kBP     : 0.20  : SBP equilibration (/day)
Kn      : 4.20  : normal serum potassium (mmol/L)
gKG     : 0.40  : K rise from 100 to 0 eGFR (per (60-eGFR)/60)
gKm     : 0.8324  : [fit] K rise per unit loss of tubular MR signal
gKS     : 0.05  : SGLT2i K-lowering
kK      : 1.0   : K equilibration (/day)

// ---- inflammation / fibrosis -------------------------------------------
kM      : 0.10  : macrophage equilibration (/day)
cDMi    : 0.20  : diabetic inflammatory drive
mMR     : 2.1355  : [fit] MR drive of macrophage recruitment
kT      : 0.20  : TGF-b equilibration (/day)
kF      : 0.0010: fibrogenesis per unit excess TGF-b (/day)
kFd     : 0.0020: fibrosis resolution (/day)

// ---- CKD-MBD ------------------------------------------------------------
kP      : 1.0   : phosphate equilibration (/day)
fF      : 0.80  : FGF23 x per-nephron klotho phosphaturic exponent
fP      : 0.30  : PTH phosphaturic exponent
Fn      : 60    : normal FGF23 (RU/mL)
gFL     : 1.10  : FGF23 response to phosphate load per filtered volume
gFP     : 2.20  : FGF23 response to serum phosphate
gFC     : 0.30  : FGF23 response to calcitriol
kFG     : 0.5   : FGF23 equilibration (/day)
Pn      : 40    : normal intact PTH (pg/mL)
gPP     : 2.0   : PTH response to phosphate
gPC     : 1.0   : PTH suppression by calcitriol
kPT     : 1.0   : PTH equilibration (/day)
Cn      : 40    : normal calcitriol (pg/mL)
gCN     : 0.2   : 1a-hydroxylase mass ~ N^gCN
gCF     : 0.2   : FGF23 suppression of 1a-hydroxylase
gCP     : 0.30  : PTH stimulation of 1a-hydroxylase
kC      : 0.5   : calcitriol equilibration (/day)
gKL     : 1.15  : total renal klotho ~ N^gKL (per nephron ~ N^(gKL-1))
kKL     : 0.05  : klotho equilibration (/day)
kVC     : 0.05  : CAC accrual at normal mineral milieu (AU/day)
cVP     : 3.0   : phosphate exponent on CAC accrual

// ---- anemia -------------------------------------------------------------
EPOn    : 10    : normal EPO (mIU/mL)
kE      : 2.4   : EPO elimination (/day; t1/2 ~7 h)
gO      : 3.5   : O2-sensing gain (EPO ~ (14/Hb)^gO)
fHepE   : 0.10  : hepatic share of EPO production
gEN     : 0.20  : renal EPO capacity ~ N^gEN
EC50E   : 60    : EPO EC50 for erythroid production (mIU/mL)
LS0     : 120   : RBC lifespan, normal (day)
dLS     : 0.15  : lifespan shortening at maximal uremia
tauR    : 5     : marrow + reticulocyte maturation (day)
Hn      : 15    : normal hepcidin (ng/mL)
H50     : 100   : hepcidin for half-maximal iron restriction (ng/mL)
gHM     : 0.50  : inflammation drive of hepcidin
gHG     : 0.40  : reduced renal hepcidin clearance
gHE     : 0.30  : erythroferrone suppression of hepcidin by EPO
kHe     : 1.0   : hepcidin equilibration (/day)

// ---- heart --------------------------------------------------------------
LVn     : 85    : normal LV mass index (g/m2)
kLV     : 0.008 : LVMI equilibration (/day)

// ---- PK: ramipril -> ramiprilat ----------------------------------------
kaRAM   : 12    : absorption + conversion (/day)
FRAM    : 0.44  : fraction of dose appearing as ramiprilat
VRAM    : 150   : ramiprilat apparent volume (L)
CLRAM   : 166   : ramiprilat CL at eGFR 100 (L/day; t1/2 ~15 h)
fRenRAM : 0.80  : renal share of ramiprilat CL
IC50RAM : 0.0015: ramiprilat IC50 for ACE (mg/L = 1.5 ng/mL)
// ---- PK: losartan -> EXP3174 -------------------------------------------
kaLOS   : 24    : absorption + conversion (/day)
FLOS    : 0.14  : fraction of dose appearing as EXP3174
VEXP    : 12    : EXP3174 volume (L)
CLEXP   : 29    : EXP3174 CL (L/day; t1/2 ~6.9 h)
IC50EXP : 0.05  : EXP3174 IC50 for AT1 (mg/L, total)
// ---- PK: finerenone -----------------------------------------------------
kaFIN   : 48    : absorption (/day)
FFIN    : 0.44  : bioavailability
VFIN    : 52.6  : volume (L)
CLFIN   : 432   : CL (L/day; t1/2 ~2.0 h)
IC50FIN : 0.03854 : [fit] MR blockade IC50 at the effect site (mg/L, total)
ke0FIN  : 2.4   : MR effect-site equilibration (/day; t1/2 ~7 h, receptor/gene-expression lag)
// ---- PK: dapagliflozin --------------------------------------------------
kaDAPA  : 36    : absorption (/day)
FDAPA   : 0.78  : bioavailability
VDAPA   : 118   : volume (L)
CLDAPA  : 374   : CL (L/day; 15.6 L/h)
EC50DAPA: 0.005 : SGLT2 inhibition EC50 (mg/L)
// ---- PK: epoetin alfa SC -------------------------------------------------
kaESA   : 0.72  : SC absorption (/day; flip-flop t1/2 ~24 h)
FESA    : 0.30  : SC bioavailability
VEPO    : 3.5   : EPO distribution volume (L)
// ---- PK: roxadustat -------------------------------------------------------
kaROX   : 12    : absorption (/day)
VROX    : 22    : volume (L)
CLROX   : 28    : CL (L/day; t1/2 ~13 h)
EmaxROX : 9.0   : maximal fold-stimulation of HIF-driven EPO production
EC50ROX : 3.0   : roxadustat EC50 (mg/L)

$CMT @annotated
RAM_gut  : ramipril gut (mg)
RAMT     : ramiprilat (mg)
LOS_gut  : losartan gut (mg)
EXP      : EXP3174 (mg)
FIN_gut  : finerenone gut (mg)
FIN      : finerenone central (mg)
FINe     : finerenone MR effect-site concentration (mg/L)
DAPA_gut : dapagliflozin gut (mg)
DAPA     : dapagliflozin central (mg)
ESA_sc   : epoetin SC depot (IU)
ROX_gut  : roxadustat gut (mg)
ROX      : roxadustat central (mg)
PRA      : plasma renin activity (relative)
ALDO     : aldosterone (relative)
SBP      : systolic BP (mmHg)
K        : serum potassium (mmol/L)
N        : functional nephron fraction
H        : single-nephron GFR (relative)
UACR     : urine albumin/creatinine (mg/g)
MAC      : renal macrophage / inflammation index (relative)
TGFB     : TGF-beta1 activity (relative)
FIB      : interstitial fibrosis fraction
PHOS     : serum phosphate (mg/dL)
FGF23    : FGF23 (RU/mL)
PTH      : intact PTH (pg/mL)
CALC     : calcitriol (pg/mL)
KL       : renal alpha-klotho (relative)
VC       : coronary artery calcium (AU)
EPO      : plasma EPO (mIU/mL)
HEPC     : hepcidin (ng/mL)
RET      : erythroid pipeline (g/dL Hb in maturation)
HB       : hemoglobin (g/dL)
LVMI     : LV mass index (g/m2)
TESKD    : days with eGFR < 15

$MAIN
F_RAM_gut = FRAM;
F_LOS_gut = FLOS;
F_FIN_gut = FFIN;
F_DAPA_gut = FDAPA;
F_ESA_sc  = FESA;

$ODE
// ---- drug concentrations and effects -----------------------------------
double eGFR = GFRn * N * H;
double gfrR = eGFR / 100.0; if (gfrR < 0.02) gfrR = 0.02;
double Cram = RAMT / VRAM;
double Cexp = EXP / VEXP;
double Cfin = FIN / VFIN;
double Cdap = DAPA / VDAPA;
double Crox = ROX / VROX;
double I_ACE = Cram / (IC50RAM + Cram);
double B_AT1 = Cexp / (IC50EXP + Cexp);
double B_MR  = FINe / (IC50FIN + FINe);
double E_S   = Cdap / (EC50DAPA + Cdap);
double HIF   = 1.0 + EmaxROX * Crox / (EC50ROX + Crox);

dxdt_RAM_gut = -kaRAM * RAM_gut;
dxdt_RAMT    =  kaRAM * RAM_gut - CLRAM * (1.0 - fRenRAM + fRenRAM * gfrR) * Cram;
dxdt_LOS_gut = -kaLOS * LOS_gut;
dxdt_EXP     =  kaLOS * LOS_gut - CLEXP * Cexp;
dxdt_FIN_gut = -kaFIN * FIN_gut;
dxdt_FIN     =  kaFIN * FIN_gut - CLFIN * (0.75 + 0.25 * gfrR) * Cfin;
dxdt_FINe    =  ke0FIN * (Cfin - FINe);
dxdt_DAPA_gut= -kaDAPA * DAPA_gut;
dxdt_DAPA    =  kaDAPA * DAPA_gut - CLDAPA * Cdap;
dxdt_ESA_sc  = -kaESA * ESA_sc;
dxdt_ROX_gut = -kaROX * ROX_gut;
dxdt_ROX     =  kaROX * ROX_gut - CLROX * Crox;

// ---- RAAS ---------------------------------------------------------------
double ANG2 = PRA * ((1.0 - fchy) * (1.0 - I_ACE) + fchy);
double AT1  = ANG2 * (1.0 - B_AT1);
dxdt_PRA  = kR * (pow(AT1 + 1e-6, -gR) - PRA);
dxdt_ALDO = kAl * (pow(AT1 + 1e-6, gAA) * pow(K / Kn, gAK) - ALDO);
double MRtub = ALDO * (1.0 - B_MR);
double MRact = MRtub * (1.0 + mrDM * DM);
double SBPt = SBP0 + gA * (AT1 - 1.0) - gMRb * B_MR - dS * E_S;
dxdt_SBP = kBP * (SBPt - SBP);
double Kt = Kn + gKG * fmax(0.0, (60.0 - eGFR) / 60.0) + gKm * (1.0 - MRtub) - gKS * E_S;
dxdt_K = kK * (Kt - K);

// ---- glomerular hemodynamics and nephron loss ---------------------------
double Nf = fmax(N, 1e-4);
double Ht = pow(Nf, -a_hf) * (1.0 + dDM * DM) * (1.0 - dTGF * E_S)
          * pow(AT1 + 1e-6, gE) * (1.0 - gMh * B_MR) * pow(SBP / 120.0, gP);
if (Ht > Hmax) Ht = Hmax;   // structural ceiling on single-nephron hyperfiltration
dxdt_H = kH * (Ht - H);
double G = H;
double stress = fmax(G - 1.0, 0.0);
double J = (pow(stress, nG) + wD * DM) * pow(MAC, wI) * (1.0 + wF * FIB) * (1.0 - dHyp * E_S);
dxdt_N = -(1.0 - FREEZE) * N * (kN * J + kAge);

double UACRt = Us * pow(Nf, -bU) * pow(G, nUG) * pow(AT1 + 1e-6, uA)
             * (1.0 - uS * E_S) * (1.0 - uM * B_MR);
dxdt_UACR = kU * (UACRt - UACR);

// ---- inflammation / fibrosis ---------------------------------------------
double MACt = pow(UACR / 10.0, 0.25) * pow(AT1 + 1e-6, 0.1) * pow(MRact, mMR) * (1.0 + cDMi * DM);
dxdt_MAC = kM * (MACt - MAC);
double TGFt = pow(MAC, 0.5) * pow(AT1 + 1e-6, 0.15) * pow(MRact, 0.3);
dxdt_TGFB = kT * (TGFt - TGFB);
dxdt_FIB = kF * fmax(TGFB - 1.0, 0.0) * (1.0 - FIB) - kFd * FIB;

// ---- CKD-MBD -------------------------------------------------------------
double load = PLOAD * (1.0 - PB);
double FE = pow(FGF23 / Fn * KL / Nf, fF) * pow(PTH / Pn, fP);
dxdt_PHOS = kP * 3.5 * (load - gfrR * (PHOS / 3.5) * FE);
double FGFt = Fn * pow(load / gfrR, gFL) * pow(PHOS / 3.5, gFP) * pow(CALC / Cn, gFC);
dxdt_FGF23 = kFG * (FGFt - FGF23);
double PTHt = Pn * pow(PHOS / 3.5, gPP) * pow(CALC / Cn, -gPC);
dxdt_PTH = kPT * (PTHt - PTH);
double CALCt = Cn * pow(Nf, gCN) * pow(FGF23 / Fn, -gCF) * pow(PTH / Pn, gCP);
dxdt_CALC = kC * (CALCt - CALC);
dxdt_KL = kKL * (pow(Nf, gKL) - KL);
dxdt_VC = kVC * pow(PHOS / 3.5, cVP) * (1.0 + 0.5 * DM);

// ---- anemia ---------------------------------------------------------------
double Pend = kE * EPOn * ((1.0 - fHepE) * EPOcap * pow(Nf, gEN) + fHepE)
            * pow(14.0 / HB, gO) * HIF;
dxdt_EPO = Pend - kE * EPO + kaESA * ESA_sc / VEPO;
double HEPt = Hn * pow(MAC, gHM) * pow(1.0 / gfrR, gHG) * pow(EPO / EPOn, -gHE);
dxdt_HEPC = kHe * (HEPt - HEPC);
double FeF = (1.0 + Hn / H50) / (1.0 + HEPC / H50);
double S   = (EPO / (EC50E + EPO)) / (EPOn / (EC50E + EPOn));
double U   = fmax(0.0, 1.0 - eGFR / 90.0);
double LS  = LS0 * (1.0 - dLS * U);
double Pr0 = 14.0 / LS0;
dxdt_RET = Pr0 * S * FeF - RET / tauR;
dxdt_HB  = RET / tauR - HB / LS;

// ---- heart / counters -------------------------------------------------------
double LVt = LVn * pow(SBP / 120.0, 1.2) * pow(14.0 / HB, 0.4) * pow(FGF23 / Fn, 0.05);
dxdt_LVMI = kLV * (LVt - LVMI);
dxdt_TESKD = (eGFR < 15.0) ? 1.0 : 0.0;

$TABLE
double eGFRo = GFRn * N * H;
double Cram_ngmL = RAMT / VRAM * 1000.0;
double Cexp_ngmL = EXP  / VEXP * 1000.0;
double Cfin_ngmL = FIN  / VFIN * 1000.0;
double Cdap_ngmL = DAPA / VDAPA * 1000.0;
double Crox_ugmL = ROX  / VROX;
double ACEinh = (RAMT / VRAM) / (IC50RAM + RAMT / VRAM);
double AT1blk = (EXP / VEXP) / (IC50EXP + EXP / VEXP);
double MRblk  = FINe / (IC50FIN + FINe);
double SGLT2inh = (DAPA / VDAPA) / (EC50DAPA + DAPA / VDAPA);
double ANG2o = PRA * ((1.0 - fchy) * (1.0 - ACEinh) + fchy);
double AT1sig = ANG2o * (1.0 - AT1blk);
double stage = eGFRo >= 90 ? 1 : (eGFRo >= 60 ? 2 : (eGFRo >= 45 ? 3.1 : (eGFRo >= 30 ? 3.2 : (eGFRo >= 15 ? 4 : 5))));

$CAPTURE eGFRo Cram_ngmL Cexp_ngmL Cfin_ngmL Cdap_ngmL Crox_ugmL ACEinh AT1blk MRblk SGLT2inh ANG2o AT1sig stage
'

# ---------------------------------------------------------------------------
# build (cached in a per-user temp dir so the Shiny app can source this file)
# ---------------------------------------------------------------------------
ckd_build <- function() {
  mrgsolve::mcode_cache("ckd_qsp_v2", ckd_code, quiet = TRUE)
}

# ---------------------------------------------------------------------------
# patient: solve N0 and the UACR scale for a requested untreated baseline
# ---------------------------------------------------------------------------
ckd_patient <- function(mod, egfr = 50, uacr = 1700, sbp = 145, dm = 1,
                        epocap = 1, pload = 1) {
  p <- as.list(mrgsolve::param(mod))
  # untreated equilibrium: AT1 = 1 (PRA = 1), H = N^-a (1+dDM DM) (SBP/120)^gP
  hfac <- (1 + p$dDM * dm) * (sbp / 120)^p$gP
  N0 <- (egfr / (p$GFRn * hfac))^(1 / (1 - p$a_hf))
  H0 <- N0^(-p$a_hf) * hfac
  Us <- uacr / (N0^(-p$bU) * H0^p$nUG)
  mrgsolve::param(mod, N0 = N0, DM = dm, SBP0 = sbp, Us = Us,
                  EPOcap = epocap, PLOAD = pload)
}

ckd_healthy <- function(mod) {
  mrgsolve::param(mod, N0 = 1, DM = 0, SBP0 = 120, Us = 10, EPOcap = 1, PLOAD = 1)
}

# naive initial state (healthy values scaled by N0); refined by equilibration
ckd_init_naive <- function(mod) {
  p <- as.list(mrgsolve::param(mod))
  list(FINe = 0, PRA = 1, ALDO = 1, SBP = p$SBP0, K = p$Kn, N = p$N0,
       H = p$N0^(-p$a_hf), UACR = p$Us, MAC = 1, TGFB = 1, FIB = 0,
       PHOS = 3.5, FGF23 = p$Fn, PTH = p$Pn, CALC = p$Cn, KL = p$N0^p$gKL,
       VC = 0, EPO = p$EPOn, HEPC = p$Hn, RET = 14 / p$LS0 * p$tauR, HB = 14,
       LVMI = p$LVn, TESKD = 0)
}

# run with nephron loss frozen until every other state sits at equilibrium
ckd_equilibrate <- function(mod, days = 6000) {
  m0 <- mrgsolve::init(mod, ckd_init_naive(mod))
  out <- mrgsolve::mrgsim(mrgsolve::param(m0, FREEZE = 1), end = days, delta = days,
                          maxsteps = 1e6)
  last <- as.data.frame(out)[2, ]
  st <- names(mrgsolve::init(mod))
  ini <- as.list(last[st])
  ini$VC <- 0; ini$TESKD <- 0
  mrgsolve::init(mrgsolve::param(mod, FREEZE = 0), ini)
}

# ---------------------------------------------------------------------------
# regimens (time in days; all doses once daily unless stated)
# ---------------------------------------------------------------------------
ckd_dose <- function(drug, amt, start = 0, end = 3 * 365, ii = 1) {
  cmt <- c(ramipril = "RAM_gut", losartan = "LOS_gut", finerenone = "FIN_gut",
           dapagliflozin = "DAPA_gut", epoetin = "ESA_sc", roxadustat = "ROX_gut")[[drug]]
  n <- max(0, floor((end - start) / ii) - 1)
  mrgsolve::ev(time = start, amt = amt, cmt = cmt, ii = ii, addl = n)
}

ckd_regimen <- function(drugs = list(), start = 0, end = 3 * 365) {
  evs <- list()
  for (d in names(drugs)) {
    x <- drugs[[d]]
    if (is.null(x) || x$amt <= 0) next
    evs[[length(evs) + 1]] <- ckd_dose(d, x$amt, start = x$start %||% start,
                                       end = end, ii = x$ii %||% 1)
  }
  if (!length(evs)) return(NULL)
  as.data.frame(do.call(c, evs)) %>% mutate(ID = 1) %>% arrange(time)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

ckd_sim <- function(mod, drugs = list(), end = 3 * 365, delta = 1, PB = 0) {
  reg <- ckd_regimen(drugs, end = end)
  m <- mrgsolve::param(mod, PB = PB)
  out <- if (is.null(reg)) mrgsolve::mrgsim(m, end = end, delta = delta, maxsteps = 1e6)
         else mrgsolve::mrgsim_d(m, reg, end = end, delta = delta, maxsteps = 1e6)
  as.data.frame(out)
}

# ---------------------------------------------------------------------------
# scenarios (virtual DKD patient, untreated baseline eGFR 50, UACR 1700 mg/g,
# SBP 145; on ramipril the patient settles near DAPA-CKD/FIDELIO baseline:
# eGFR ~44, UACR ~950)
# ---------------------------------------------------------------------------
ckd_scenarios <- list(
  "Natural history (no therapy)"             = list(),
  "Ramipril 10 mg"                           = list(ramipril = list(amt = 10)),
  "Losartan 100 mg"                          = list(losartan = list(amt = 100)),
  "Ramipril + dapagliflozin 10 mg"           = list(ramipril = list(amt = 10), dapagliflozin = list(amt = 10)),
  "Ramipril + finerenone 20 mg"              = list(ramipril = list(amt = 10), finerenone = list(amt = 20)),
  "Ramipril + dapagliflozin + finerenone"    = list(ramipril = list(amt = 10), dapagliflozin = list(amt = 10),
                                                    finerenone = list(amt = 20))
)

ckd_run_all <- function(mod = NULL, years = 5) {
  if (is.null(mod)) mod <- ckd_equilibrate(ckd_patient(ckd_build()))
  bind_rows(lapply(names(ckd_scenarios), function(s) {
    ckd_sim(mod, ckd_scenarios[[s]], end = years * 365, delta = 7) %>% mutate(scenario = s)
  }))
}

ckd_summary <- function(res) {
  res %>% distinct(scenario, time, .keep_all = TRUE) %>% group_by(scenario) %>%
    summarise(eGFR_0 = round(eGFRo[time == 0], 1),
              eGFR_2wk = round(eGFRo[time == 14], 1),
              eGFR_1y = round(eGFRo[which.min(abs(time - 364))], 1),
              eGFR_end = round(eGFRo[which.max(time)], 1),
              slope_chronic = round((eGFRo[which.max(time)] - eGFRo[which.min(abs(time - 112))]) /
                                      ((max(time) - 112) / 365), 2),
              UACR_4mo = round(UACR[which.min(abs(time - 119))]),
              SBP_4mo = round(SBP[which.min(abs(time - 119))], 1),
              K_4mo = round(K[which.min(abs(time - 119))], 2),
              ESKD_year = ifelse(any(eGFRo < 15), round(min(time[eGFRo < 15]) / 365, 1), NA),
              .groups = "drop")
}

if (sys.nframe() == 0) {
  mod <- ckd_equilibrate(ckd_patient(ckd_build()))
  res <- ckd_run_all(mod)
  print(as.data.frame(ckd_summary(res)))
}
