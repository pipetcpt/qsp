## =============================================================================
##  ckdmbd_mrgsolve_model.R
##  CKD-Mineral and Bone Disorder (CKD-MBD) — mrgsolve QSP model, version 2
##  만성신장병-미네랄골질환 QSP 모델 (v2, 2026-12-15 재구축)
##
##  22 ODE states · 10 treatment scenarios · virtual population
##
##  TIME UNIT IS HOURS throughout (PK, haemodialysis sessions, bone turnover).
##  Concentrations are clinical units: mg/dL (Pi, Ca), pg/mL (PTH, 1,25D,
##  FGF23), ng/mL (25D), mg/L (drugs, = ug/mL).
##
##  ---------------------------------------------------------------------------
##  WHY v2 EXISTS (v1 post-mortem, see ckdmbd_validation_report.md)
##  ---------------------------------------------------------------------------
##  v1 compiled but had never been run. `init(mod, init_ckd)` silently did
##  nothing ("found nothing to update: init"), so all seven scenarios started
##  from zero, and lsoda aborted at t = 144 with repeated convergence failures.
##  With the initial conditions forced in by hand, v1 reached serum phosphate
##  132 mg/dL by day 20 and serum calcium 124 mg/dL by day 120, FGF23 fell
##  800 -> 1.3 pg/mL and PTH 420 -> 0.15 pg/mL (both synthesis terms were
##  ~100-fold too small for their first-order loss terms), and soluble Klotho
##  rose to 4x normal in CKD G5 before going negative. PK rate constants were
##  per hour while the simulation grid and the disease equations were per day,
##  and dosing events used ii = 24 on a day grid (one dose every 24 days).
##
##  ---------------------------------------------------------------------------
##  DESIGN RULES OF v2
##  ---------------------------------------------------------------------------
##  1. Every regulatory term is written as a RATIO to its value in the normal
##     reference subject (GFR 90, Pi 3.5 mg/dL, Ca 9.5 mg/dL, iPTH 40 pg/mL,
##     25D 30 ng/mL, 1,25D 45 pg/mL, FGF23 45 pg/mL, Klotho 1.0). Synthesis
##     constants are DERIVED inside the ODE block from the loss constants and those
##     set points, so the healthy subject is an EXACT fixed point: run it for
##     ten years and nothing moves. CKD is then a perturbation of GFR alone.
##  2. Phosphate and calcium are mass balances in mg/h over a 14 L extracellular
##     volume (1 mg/dL = 140 mg of solute), with gut, kidney, bone and
##     (when HD = 1) dialyser fluxes. They are not relaxation equations to a
##     target.
##  3. FGF23 acts only through the product FGF23 x Klotho, so the loss of renal
##     Klotho in CKD creates FGF23 resistance. The 20-100-fold elevation seen in
##     dialysis patients is emergent, not an input - but the falsifier in
##     ckdmbd_validation.R shows that in THIS model it comes from the phosphate
##     drive on synthesis and from the loss of renal FGF23 clearance (removing
##     either takes out 50-95 % of it), while holding Klotho normal changes it
##     by only ~11 %, because by CKD G5 tubular phosphate reabsorption is
##     already switched off and extra FGF23 signal has nothing left to do.
##  4. PTH secretion is the classical four-parameter sigmoid in ionised calcium
##     with a set point that calcimimetics shift LEFT, multiplied by VDR and
##     phosphate terms and by parathyroid gland mass, which grows under the
##     same stimuli (hyperplasia) on a timescale of months.
##  5. Bone is a coupled OC -> OB remodelling unit, so OVER-suppression of PTH
##     collapses both arms (adynamic bone). Measured BMD is the product of bone
##     mass and mineralisation degree, which rises when turnover falls - this is
##     how an antiresorptive gains 5-9 %/yr without building new bone.
##  6. Vascular calcification is irreversible and is driven by the Ca x Pi
##     product AND by the absorbed calcium load from calcium-based binders,
##     which is what separated the two arms of Treat-to-Goal.
##
##  ---------------------------------------------------------------------------
##  CALIBRATION ANCHORS (fitted) — see ckdmbd_references.md
##  ---------------------------------------------------------------------------
##    Block 2004 NEJM 350:1516       cinacalcet: mean iPTH -43 %, Ca -6.8 %
##    Block 2017 JAMA 317:146/156    etelcalcetide: >30 % iPTH drop in 74-75 %
##                                   of patients vs 8.3 % placebo; 68.2 % vs
##                                   57.7 % for cinacalcet (head to head)
##    Chertow 2002 Kidney Int 62:245 Treat-to-Goal: coronary calcium +25 %/yr
##                                   on calcium binders, no change on sevelamer
##    Sprague 2003 Kidney Int 63:1483 paricalcitol: iPTH -40 to -50 %
##    Isakova 2011 Kidney Int 79:1370 FGF23 rises before Pi across CKD stages
##    Tentori 2008 AJKD 52:519       DOPPS mortality vs PTH / Pi / Ca
##
##  Held-out checks (NOT fitted) are listed in the validation report.
##
##  Run standalone:   Rscript ckdmbd_mrgsolve_model.R
##  Source from app:  source("ckdmbd_mrgsolve_model.R")   # scenarios only run
##                                                        # when run standalone
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
})

## ============================================================================
##  MODEL CODE
## ============================================================================
ckdmbd_code <- '
$PARAM @annotated
// ---- patient -------------------------------------------------------------
GFR      :  90    : Glomerular filtration rate (mL/min/1.73m2)
GFRN     :  90    : Normal reference GFR (mL/min/1.73m2)
VEC      :  14    : Extracellular fluid volume (L)
ALB      :   4.0  : Serum albumin (g/dL) for calcium correction

// ---- haemodialysis -------------------------------------------------------
HD       :   0    : On thrice-weekly haemodialysis (0/1)
HD_DUR   :   4    : Session length (h)
KD_PI    :   3.5  : Dialyser phosphate clearance (L/h)
KD_CA    :  10.0  : Dialyser calcium clearance (L/h)
KD_ETEL  :   3.0  : Dialyser etelcalcetide clearance (L/h)
CA_DIAL  :   1.25 : Dialysate calcium (mmol/L)
HDS      : 150    : Steepness of the smoothed session window (1/day)

// ---- diet ----------------------------------------------------------------
PI_IN    : 1000   : Dietary phosphorus (mg/day)
PI_IN_N  : 1000   : Reference dietary phosphorus (mg/day)
CA_IN    :  800   : Dietary calcium (mg/day)
CA_IN_N  :  800   : Reference dietary calcium (mg/day)
FABS_PI  :    0.65: Net fractional intestinal Pi absorption at normal 1,25D
FABS_CA  :    0.25: Net fractional intestinal Ca absorption at normal 1,25D
APID     :    0.25: Calcitriol sensitivity of NaPi-2b Pi absorption
ACAD     :    0.90: Calcitriol sensitivity of TRPV6 Ca absorption

// ---- normal set points ---------------------------------------------------
PI_N     :    3.5 : Normal serum phosphate (mg/dL)
CA_N     :    9.5 : Normal serum total calcium (mg/dL)
PTH_N    :   40   : Normal intact PTH (pg/mL)
D25_N    :   30   : Normal 25(OH)D (ng/mL)
D125_N   :   45   : Normal 1,25(OH)2D (pg/mL)
F23_N    :   45   : Normal intact FGF23 (pg/mL)
CAION_K  :    0.1242 : Total Ca (mg/dL) -> ionised Ca (mmol/L)
FUF_CA   :    0.60: Ultrafilterable fraction of total calcium

// ---- renal phosphate handling -------------------------------------------
IMF_TRP  :    0.55: Max FGF23 inhibition of tubular Pi reabsorption
EC50F_TRP:  120   : FGF23 signal for half-maximal TRP inhibition (pg/mL)
IMP_TRP  :    0.35: Max PTH inhibition of tubular Pi reabsorption
EC50P_TRP:  200   : PTH for half-maximal TRP inhibition (pg/mL)
KPIEX    :    0.50: Exchange rate with the slow phosphate pool (1/h)
RVC      :    6.0 : Slow phosphate pool volume relative to ECF
KB_PI    :    0.5 : Bone phosphate flux per unit (OC-OB) imbalance (mg/h)

// ---- renal calcium handling ---------------------------------------------
KCAEX    :    0.40: Exchange rate with the rapidly miscible calcium pool (1/h)
RVCA     :    8.0 : Miscible calcium pool volume relative to ECF
ARP_TCA  :    0.08: PTH stimulation of distal Ca reabsorption (fractional)
KMP_TCA  :   80   : PTH for half-maximal Ca reabsorption effect (pg/mL)
ASCE_TCA :   12.0 : CaSR drive on fractional calcium EXCRETION
GAM_CA   :    0.55: Exponent of nephron loss on fractional calcium excretion
KB_CA    :    0.7 : Bone calcium flux per unit (OC-OB) imbalance (mg/h)

// ---- parathyroid ---------------------------------------------------------
KDEG_PTH :   10.4 : PTH elimination rate (1/h), t1/2 = 4 min
SET0     :    1.15: CaSR set point for ionised calcium (mmol/L)
NH_PTH   :    6.0 : Hill coefficient of the Ca-PTH curve
PTHMIN   :    0.05: Non-suppressible fraction of PTH secretion
IC50_DPTH:   60   : 1,25D for half-maximal PTH gene suppression (pg/mL)
KPI_PTH  :    0.50: Direct phosphate stimulation of PTH secretion
KPROL    :    1.5e-4 : Parathyroid hyperplasia rate (1/h per unit drive)
KINV     :    1.5e-4 : Parathyroid involution rate (1/h per unit drive)
PTGMAX   :    5.0 : Maximum parathyroid mass (x normal)
WPI_PTG  :    0.6 : Weight of phosphate on gland growth
WD_PTG   :    0.8 : Weight of calcitriol deficit on gland growth
WCA_PTG  :    1.6 : Weight of CaSR under-activation on gland growth

// ---- vitamin D -----------------------------------------------------------
K25DEG   :    0.001925 : 25(OH)D elimination (1/h), t1/2 = 15 d
D25_SUN  :    1.0 : Cutaneous + dietary vitamin D input (x normal)
A24_25   :    0.35: Calcitriol induction of 25(OH)D catabolism
KIU_D25  :    4.62e-4 : 25(OH)D rise per IU/h of cholecalciferol released
KA_CHOL  :    0.01: Cholecalciferol depot release (1/h)
K125DEG  :    0.1155 : 1,25D elimination (1/h), t1/2 = 6 h
EXTRA_1A :    0.20: Extrarenal fraction of 1-alpha-hydroxylase capacity
PKID_1A  :    0.80: Exponent on GFR for renal 1-alpha-hydroxylase mass
KM_PTH1A :   40   : PTH for half-maximal CYP27B1 stimulation (pg/mL)
IC50_F1A : 2000   : FGF23 signal for half-maximal CYP27B1 inhibition
A24_125  :    0.01: FGF23 induction of CYP24A1
A24_SELF :    0.40: Calcitriol auto-induction of CYP24A1

// ---- FGF23 / Klotho ------------------------------------------------------
K_F23    :    0.693: FGF23 elimination rate at normal GFR (1/h), t1/2 = 1 h
EMAXF    :   18.0 : Maximum fold rise of FGF23 synthesis on phosphate drive
KPI_F23  :    0.55: Phosphate excess (x normal - 1) at half-maximal drive
HPI_F23  :    2.0 : Hill coefficient of the phosphate drive on FGF23
AFD_F23  :    0.55: Calcitriol stimulation of FGF23 synthesis
AFP_F23  :    0.05: PTH stimulation of FGF23 synthesis
CLF_MIN  :    0.30: Residual FGF23 clearance at zero GFR (fraction)
PCLF     :    1.0 : Exponent on GFR for FGF23 clearance
K_KL     :    0.03: Soluble Klotho turnover (1/h)
PKL      :    0.30: Exponent on GFR for Klotho expression

// ---- bone ----------------------------------------------------------------
KOCD     :    1.5e-3 : Osteoclast removal rate (1/h)
KOBD     :    8.0e-4 : Osteoblast removal rate (1/h)
HPTH_B   :    0.80: Exponent of PTH on RANKL below the normal set point
RMAX_B   :    3.5 : Maximum fold rise of osteoclastogenesis above normal PTH
KR_B     :    4.0 : PTH excess (x normal - 1) at half-maximal RANKL drive
HR_B     :    1.5 : Hill coefficient of the PTH drive on RANKL
CPL_B    :    0.45: Osteoclast -> osteoblast coupling exponent
AOBD     :    0.20: Calcitriol support of osteoblast function
ASC_B    :    0.35: Sclerostin (CKD) inhibition of osteoblasts
KBR      :    1.2e-6 : Bone matrix resorption per osteoclast unit (1/h)
AMIN_D   :    0.50: Mineralisation defect per unit calcitriol deficit
KMIN     :    2.3e-4 : Mineralisation-degree turnover (1/h), t1/2 ~ 4 months
AMD      :    0.14: Maximum mineralisation gain at zero bone turnover

// ---- vascular calcification ---------------------------------------------
VC_THR   :   45   : Ca x Pi product threshold (mg2/dL2)
KVC      :    1.60e-5 : Calcification propagation rate (1/h)
PVC      :    1.0 : Exponent on the Ca x Pi drive
BCA_VC   :    1.60: Weight of absorbed calcium load on calcification
VC_SEED  :   20   : De-novo calcification seed (Agatston units)

// ---- drugs: dose inputs --------------------------------------------------
DOSE_SEV :    0   : Sevelamer carbonate (mg/day)
DOSE_CAB :    0   : Calcium carbonate, elemental Ca (mg/day)
DOSE_CHOL:    0   : Cholecalciferol (IU/day) -- given into CHOL_D by event
SEV_EMAX :    0.52: Maximum fraction of dietary Pi bound by sevelamer
SEV_ED50 : 2900   : Sevelamer dose for half-maximal binding (mg/day)
CAB_EMAX :    0.46: Maximum fraction of dietary Pi bound by calcium carbonate
CAB_ED50 :  900   : Calcium-carbonate elemental-Ca dose for half-max binding
CAB_FABS :    0.12: Fraction of binder calcium absorbed

// ---- drugs: PK -----------------------------------------------------------
KA_CIN   :    0.35: Cinacalcet absorption (1/h)
V_CIN    : 6000   : Cinacalcet apparent volume V/F (L)
CL_CIN   :  170   : Cinacalcet apparent clearance CL/F (L/h)
V_ETEL   :   50   : Etelcalcetide volume (L)
CL_ETEL  :    0.15: Etelcalcetide non-dialytic clearance (L/h)
V_PAR    :    6.0 : Paricalcitol volume (L)
CL_PAR   :    0.30: Paricalcitol clearance (L/h)
KA_DEN   :    0.008 : Denosumab absorption from SC depot (1/h)
F_DEN    :    0.60: Denosumab bioavailability
V_DEN    :    5.0 : Denosumab volume (L)
CL_DEN   :    0.006: Denosumab clearance (L/h)

// ---- drugs: PD -----------------------------------------------------------
EMAX_CIN :    0.38: Max fractional CaSR set-point shift, cinacalcet
EC50_CIN :   12   : Cinacalcet concentration for half-max effect (ng/mL)
EMAX_ETE :    0.28: Max fractional CaSR set-point shift, etelcalcetide
EC50_ETE :   20   : Etelcalcetide concentration for half-max effect (ng/mL)
PPOT_PTH :    0.25: Paricalcitol potency on PTH vs calcitriol
PPOT_GUT :    0.08: Paricalcitol potency on gut/bone VDR vs calcitriol
IMAX_DEN :    0.95: Max RANKL inhibition by denosumab
IC50_DEN :    0.05: Denosumab concentration for half-max effect (mg/L)

// ---- inter-individual variability (set per subject) ----------------------
ETA_PTG  :    0   : log-scale IIV on baseline parathyroid mass
ETA_PI   :    0   : log-scale IIV on intestinal phosphate absorption
ETA_CL   :    0   : log-scale IIV on calcimimetic clearance
ETA_SET  :    0   : log-scale IIV on the CaSR set point
ETA_BONE :    0   : log-scale IIV on osteoclast responsiveness

$CMT @annotated
Pi       : Serum phosphate (mg/dL)
PiC      : Slowly exchangeable phosphate pool (mg/dL equivalent)
CaC      : Rapidly miscible bone/ECF calcium pool (mg/dL equivalent)
Ca       : Serum total calcium (mg/dL)
PTH      : Intact PTH (pg/mL)
PTG      : Parathyroid gland mass (x normal)
D25      : 25-hydroxyvitamin D (ng/mL)
D125     : 1,25-dihydroxyvitamin D - calcitriol (pg/mL)
F23      : Intact FGF23 (pg/mL)
KL       : Soluble alpha-Klotho (x normal)
OC       : Osteoclast population (x normal)
OB       : Osteoblast population (x normal)
BMD      : Bone matrix mass (x normal)
MINZ     : Degree of mineralisation (x normal)
VC       : Vascular calcification, Agatston-like (AU)
CHOL_D   : Cholecalciferol depot (IU)
CIN_D    : Cinacalcet gut depot (mg)
CIN_C    : Cinacalcet central (mg)
ETEL_C   : Etelcalcetide central (mg)
PAR_C    : Paricalcitol central (mcg)
DEN_D    : Denosumab SC depot (mg)
DEN_C    : Denosumab central (mg)

$ODE
// ===========================================================================
//  0. basic conversions
// ===========================================================================
double PTG0  = exp(ETA_PTG);
double fabsPi= FABS_PI*exp(ETA_PI);
double clcin = CL_CIN*exp(ETA_CL);
double setpt = SET0*exp(ETA_SET);
double kocd  = KOCD*exp(ETA_BONE);

double gfrLh  = GFR *0.06;          // mL/min -> L/h
double gfrnLh = GFRN*0.06;
double VdL    = VEC*10.0;           // mg per (mg/dL)
double gfrrel = fmax(GFR,0.0)/GFRN;

// smoothed thrice-weekly dialysis window (sessions start on days 0, 2, 4)
double tday = SOLVERTIME/24.0;
double wk   = tday - 7.0*floor(tday/7.0);
double dur  = HD_DUR/24.0;
double hdw  = 0.0;
if(HD > 0.5){
  hdw = 0.5*(tanh(HDS*(wk-0.0)) - tanh(HDS*(wk-0.0-dur)))
      + 0.5*(tanh(HDS*(wk-2.0)) - tanh(HDS*(wk-2.0-dur)))
      + 0.5*(tanh(HDS*(wk-4.0)) - tanh(HDS*(wk-4.0-dur)));
  hdw = fmin(fmax(hdw,0.0),1.0);
}

// ===========================================================================
//  1. drug concentrations and their pharmacodynamic signals
// ===========================================================================
double Ccin  = 1000.0*CIN_C /V_CIN;    // ng/mL
double Cetel = 1000.0*ETEL_C/V_ETEL;   // ng/mL
double Cpar  =        PAR_C /V_PAR;    // mcg/L = ng/mL
double Cden  =        DEN_C /V_DEN;    // mg/L

// calcimimetic set-point shift (additive on the fractional scale, capped)
double calmim = EMAX_CIN*Ccin/(EC50_CIN+Ccin) + EMAX_ETE*Cetel/(EC50_ETE+Cetel);
calmim = fmin(calmim, 0.45);
double SETe = setpt*(1.0 - calmim);

// VDR activation expressed as calcitriol equivalents (pg/mL)
double Dpth = D125 + 1000.0*PPOT_PTH*Cpar;   // parathyroid / FGF23 / bone
double Dgut = D125 + 1000.0*PPOT_GUT*Cpar;   // intestine (selectivity)

// phosphate binders
double sevb = SEV_EMAX*DOSE_SEV/(DOSE_SEV + SEV_ED50);
double cabb = CAB_EMAX*DOSE_CAB/(DOSE_CAB + CAB_ED50);
double bind = fmin(sevb + cabb, 0.85);

// denosumab
double denI = IMAX_DEN*Cden/(Cden + IC50_DEN);

// ===========================================================================
//  2. phosphate mass balance (mg/h)
// ===========================================================================
double Fsig  = F23*KL;                 // FGF23 needs Klotho to signal
double FsigN = F23_N*1.0;

double fF    = 1.0 - IMF_TRP*Fsig /(Fsig +EC50F_TRP);
double fFn   = 1.0 - IMF_TRP*FsigN/(FsigN+EC50F_TRP);
double fP    = 1.0 - IMP_TRP*PTH  /(PTH  +EC50P_TRP);
double fPn   = 1.0 - IMP_TRP*PTH_N/(PTH_N+EC50P_TRP);

double absPiN = FABS_PI*PI_IN_N/24.0;                   // mg/h, normal subject
double filtN  = gfrnLh*PI_N*10.0;                       // mg/h, normal subject
double TRPn   = 1.0 - absPiN/filtN;                     // = 0.857
double TRP    = TRPn*(fF/fFn)*(fP/fPn);
TRP = fmin(fmax(TRP, 0.0), 0.995);

double fCalPi = fmin(fmax(1.0 + APID*(Dgut/D125_N - 1.0), 0.30), 2.00);
double absPi  = fabsPi*fCalPi*(1.0-bind)*PI_IN/24.0;
double urPi   = gfrLh*Pi*10.0*(1.0-TRP);
double hdPi   = hdw*KD_PI*Pi*10.0;
double bonePi = KB_PI*(OC - OB);

dxdt_Pi  = (absPi + bonePi - urPi - hdPi)/VdL - KPIEX*(Pi - PiC);
dxdt_PiC = KPIEX*(Pi - PiC)/RVC;

// ===========================================================================
//  3. calcium mass balance (mg/h)
// ===========================================================================
double Caion = CAION_K*Ca;
double CaionN= CAION_K*CA_N;

double hP   = 1.0 + ARP_TCA*PTH  /(PTH  +KMP_TCA);
double hPn  = 1.0 + ARP_TCA*PTH_N/(PTH_N+KMP_TCA);
double casr = (Caion/SETe)/(CaionN/SET0);          // 1.0 in the normal subject

double fCalCa = fmin(fmax(1.0 + ACAD*(Dgut/D125_N - 1.0), 0.20), 2.50);
// Fractional calcium excretion. FE_Ca is written directly (rather than as
// 1 - reabsorbed fraction) because reabsorption is ~97 % and a multiplicative
// term on reabsorption saturates against 1.0 and abolishes excretion.
// FE rises as nephron mass falls (per-nephron adaptation), falls with PTH and
// rises when the CaSR is over-activated by calcium or by a calcimimetic.
double absCaN = FABS_CA*CA_IN_N/24.0;
double filtCaN= gfrnLh*FUF_CA*CA_N*10.0;
double FEn    = absCaN/filtCaN;                       // 0.027 in health
double adCa   = pow(fmax(GFRN/fmax(GFR,0.5), 1.0), GAM_CA);
double FECa   = FEn*adCa*(hPn/hP)*(1.0 + ASCE_TCA*(casr - 1.0));
FECa = fmin(fmax(FECa, 0.1*FEn), 0.70);

double absCa  = FABS_CA*fCalCa*CA_IN/24.0 + CAB_FABS*fCalCa*DOSE_CAB/24.0;
double urCa   = gfrLh*FUF_CA*Ca*10.0*FECa;
double hdCa   = hdw*KD_CA*(CA_DIAL*4.008 - FUF_CA*Ca)*10.0;   // + = gain
double boneCa = KB_CA*(OC - OB);

dxdt_Ca  = (absCa + boneCa - urCa + hdCa)/VdL - KCAEX*(Ca - CaC);
dxdt_CaC = KCAEX*(Ca - CaC)/RVCA;

// ===========================================================================
//  4. parathyroid hormone and gland mass
// ===========================================================================
double gCa  = PTHMIN + (1.0-PTHMIN)/(1.0 + pow(Caion/SETe, NH_PTH));
double gCan = PTHMIN + (1.0-PTHMIN)/(1.0 + pow(CaionN/SET0, NH_PTH));
double gD   = 1.0/(1.0 + Dpth  /IC50_DPTH);
double gDn  = 1.0/(1.0 + D125_N/IC50_DPTH);
double gPi  = fmax(0.20, 1.0 + KPI_PTH*(Pi/PI_N - 1.0));

double Smax = PTH_N*KDEG_PTH/(gCan*gDn*PTG0);
dxdt_PTH = PTG*Smax*gCa*gD*gPi - KDEG_PTH*PTH;

double drive = WPI_PTG*(Pi/PI_N - 1.0)
             + WD_PTG *(1.0 - Dpth/D125_N)
             + WCA_PTG*(1.0 - casr);
dxdt_PTG = KPROL*PTG*(1.0 - PTG/PTGMAX)*fmax(drive,0.0)
         - KINV *(PTG - PTG0)*fmax(-drive,0.0);

// ===========================================================================
//  5. vitamin D axis
// ===========================================================================
double in25 = K25DEG*D25_N*D25_SUN + KIU_D25*KA_CHOL*CHOL_D;
double ca24 = fmax(0.20, 1.0 + A24_25*(Dpth/D125_N - 1.0));
dxdt_D25 = in25 - K25DEG*D25*ca24;

double kid  = EXTRA_1A + (1.0-EXTRA_1A)*pow(gfrrel, PKID_1A);
double sP   = PTH  /(PTH  +KM_PTH1A);
double sPn  = PTH_N/(PTH_N+KM_PTH1A);
double iF   = 1.0/(1.0 + Fsig /IC50_F1A);
double iFn  = 1.0/(1.0 + FsigN/IC50_F1A);
double K1A  = K125DEG*D125_N/D25_N;
double prod125 = K1A*D25*kid*(sP/sPn)*(iF/iFn);
double deg125m = fmax(0.20, 1.0 + A24_125*(Fsig/FsigN - 1.0)
                                + A24_SELF*(D125/D125_N - 1.0));
dxdt_D125 = prod125 - K125DEG*D125*deg125m;

// ===========================================================================
//  6. FGF23 and Klotho
// ===========================================================================
double xPi = fmax(Pi/PI_N - 1.0, 0.0);
double pPi = 1.0 + EMAXF*pow(xPi,HPI_F23)/(pow(KPI_F23,HPI_F23)+pow(xPi,HPI_F23));
double pD  = fmax(0.20, 1.0 + AFD_F23*(Dpth/D125_N - 1.0));
double pP  = fmax(0.20, 1.0 + AFP_F23*(PTH /PTH_N  - 1.0));
double clF = K_F23*(CLF_MIN + (1.0-CLF_MIN)*pow(gfrrel, PCLF));
dxdt_F23 = K_F23*F23_N*pPi*pD*pP - clF*F23;

dxdt_KL = K_KL*pow(gfrrel, PKL) - K_KL*KL;

// ===========================================================================
//  7. bone remodelling
// ===========================================================================
double rPTH  = fmax(PTH,0.0)/PTH_N;
double rankl = (rPTH < 1.0)
             ? pow(rPTH, HPTH_B)
             : 1.0 + RMAX_B*pow(rPTH-1.0,HR_B)/(pow(KR_B,HR_B)+pow(rPTH-1.0,HR_B));
rankl = rankl*(1.0 - denI);
double scler = 1.0 + ASC_B*(1.0 - pow(gfrrel, 0.5));
double fvdr  = fmax(0.20, 1.0 + AOBD*(Dpth/D125_N - 1.0));

dxdt_OC = kocd*rankl - kocd*OC;
dxdt_OB = KOBD*pow(fmax(OC,1e-6), CPL_B)*fvdr/scler - KOBD*OB;

double minq = 1.0/(1.0 + AMIN_D*fmax(0.0, 1.0 - Dpth/D125_N));
dxdt_BMD = KBR*(OB*minq - OC*BMD);

double mtar = 1.0 + AMD*fmax(0.0, 1.0 - OC);
dxdt_MINZ = KMIN*(mtar - MINZ);

// ===========================================================================
//  8. vascular calcification (irreversible)
// ===========================================================================
double caxp  = Ca*Pi;
double prom  = fmin(fmax(0.0, caxp - VC_THR)/VC_THR, 2.0);
double caload= CAB_FABS*DOSE_CAB/200.0;
dxdt_VC = (VC + VC_SEED)*KVC*(pow(prom, PVC) + BCA_VC*caload);

// ===========================================================================
//  9. drug pharmacokinetics
// ===========================================================================
dxdt_CHOL_D = -KA_CHOL*CHOL_D;
dxdt_CIN_D  = -KA_CIN*CIN_D;
dxdt_CIN_C  =  KA_CIN*CIN_D - clcin/V_CIN*CIN_C;
dxdt_ETEL_C = -(CL_ETEL + hdw*KD_ETEL)/V_ETEL*ETEL_C;
dxdt_PAR_C  = -CL_PAR/V_PAR*PAR_C;
dxdt_DEN_D  = -KA_DEN*DEN_D;
dxdt_DEN_C  =  KA_DEN*DEN_D*F_DEN - CL_DEN/V_DEN*DEN_C;

$TABLE
// ---- laboratory read-outs -------------------------------------------------
double iPTH   = PTH;
double sPi    = Pi;
double sCa    = Ca;
double sCaCor = Ca + 0.8*(4.0 - ALB);
double sCaion = CAION_K*Ca;
double CaxP   = Ca*Pi;
double s25D   = D25;
double s125D  = D125;
double sFGF23 = F23;
double sKL    = KL;
double PTGm   = PTG;

// bone turnover markers, scaled to the normal subject
double BSAP   = 20.0*OB;      // U/L
double CTX    = 0.30*OC;      // ng/mL
double BMDobs = BMD*MINZ;     // measured areal BMD (x normal)
double Tscore = (BMDobs - 1.0)/0.12;
double VCsc   = VC;

// ---- drug concentrations --------------------------------------------------
double C_CIN  = 1000.0*CIN_C /V_CIN;
double C_ETEL = 1000.0*ETEL_C/V_ETEL;
double C_PAR  =        PAR_C /V_PAR;
double C_DEN  =        DEN_C /V_DEN;

// ---- KDIGO 2017 target attainment (dialysis population) -------------------
double OK_PTH = (iPTH >= 2.0*65.0 && iPTH <= 9.0*65.0) ? 1.0 : 0.0;
double OK_PI  = (sPi  <= 5.5) ? 1.0 : 0.0;
double OK_CA  = (sCaCor >= 8.4 && sCaCor <= 10.2) ? 1.0 : 0.0;
double OK_25D = (s25D >= 20.0) ? 1.0 : 0.0;

// ---- relative hazards (DOPPS-style associations, illustrative) ------------
double RH_PTH = 1.0 + 0.00035*fmax(0.0, iPTH-600.0) + 0.0020*fmax(0.0, 150.0-iPTH);
double RH_PI  = 1.0 + 0.18*fmax(0.0, sPi-5.5) + 0.10*fmax(0.0, 3.5-sPi);
double RH_CA  = 1.0 + 0.25*fmax(0.0, sCaCor-10.2);
double RH_VC  = 1.0 + 0.0012*VC;
double RH_CV  = RH_PTH*RH_PI*RH_CA*RH_VC;
double RH_FX  = pow(fmax(BMDobs,0.3), -1.8)
              * (1.0 + 0.25*fmax(0.0, 0.35-CTX/0.30) + 0.15*fmax(0.0, CTX/0.30-2.5));

$CAPTURE iPTH sPi sCa sCaCor sCaion CaxP s25D s125D sFGF23 sKL PTGm
BSAP CTX BMDobs Tscore VCsc C_CIN C_ETEL C_PAR C_DEN
OK_PTH OK_PI OK_CA OK_25D RH_PTH RH_PI RH_CA RH_VC RH_CV RH_FX
'

## ============================================================================
##  BUILD
## ============================================================================
ckdmbd_build <- function(quiet = TRUE) mcode("ckdmbd_v2", ckdmbd_code, quiet = quiet)

if (!exists("mod", inherits = FALSE)) mod <- ckdmbd_build()

## ----------------------------------------------------------------------------
##  Normal (healthy) steady state.
##  This is an EXACT fixed point by construction: see the design note above.
## ----------------------------------------------------------------------------
NORMAL_INIT <- c(
  Pi = 3.5, PiC = 3.5, Ca = 9.5, CaC = 9.5, PTH = 40, PTG = 1,
  D25 = 30, D125 = 45, F23 = 45, KL = 1,
  OC = 1, OB = 1, BMD = 1, MINZ = 1, VC = 0,
  CHOL_D = 0, CIN_D = 0, CIN_C = 0, ETEL_C = 0, PAR_C = 0, DEN_D = 0, DEN_C = 0
)

## The baseline dialysis patient used by every scenario. Nothing about the
## CKD-MBD phenotype is typed in: a normal subject is given a residual GFR of
## 2 mL/min/1.73m2 and thrice-weekly haemodialysis, reduced sun/dietary vitamin
## D, and a background of sevelamer 2400 mg/day, and the model is run for six
## years. Phosphate retention, secondary hyperparathyroidism, parathyroid
## hyperplasia, calcitriol deficiency, the 40-fold FGF23 rise, high-turnover
## bone disease and progressive calcification all emerge from that.
CKD5D_COVS <- list(GFR = 2, HD = 1, PI_IN = 1000, D25_SUN = 0.5,
                   DOSE_SEV = 2400)
CKD4_COVS  <- list(GFR = 20, HD = 0, PI_IN = 1200, D25_SUN = 0.6)

#' Pre-dialysis samples.
#'
#' Clinical laboratories draw CKD-MBD chemistry immediately before the first
#' dialysis session of the week, i.e. after the long two-day interval. Sampling
#' the simulation anywhere else gives a systematically different phosphate.
#' @param o a simulation data frame with a `time` column in hours
#' @param last keep only the final pre-dialysis sample
ckdmbd_predialysis <- function(o, last = FALSE) {
  wk <- (o$time/24) %% 7
  sel <- o[abs(wk - 6.9) < 0.1, , drop = FALSE]
  if (nrow(sel) == 0) sel <- o[nrow(o), , drop = FALSE]
  if (last) sel[nrow(sel), , drop = FALSE] else sel
}

#' Create a patient phenotype by running a normal subject forward under a set
#' of covariates. Returns the full state vector.
ckdmbd_runin <- function(model = mod, covs = CKD5D_COVS, years = 6, vc0 = 120,
                         etas = NULL, delta = 4) {
  m <- update(model, init = as.list(NORMAL_INIT))
  m <- do.call(param, c(list(m), covs))
  if (!is.null(etas)) m <- do.call(param, c(list(m), as.list(etas)))
  init0 <- list(VC = vc0)
  if (!is.null(etas) && "ETA_PTG" %in% names(etas))
    init0$PTG <- exp(as.numeric(etas[["ETA_PTG"]]))
  m <- update(m, init = init0)
  out <- mrgsim_df(m, end = years*8760, delta = delta, atol = 1e-8,
                   rtol = 1e-8, maxsteps = 500000, hmax = 1)
  last <- out[nrow(out), ]
  st <- NORMAL_INIT
  for (n in names(st)) if (n %in% names(last)) st[n] <- last[[n]]
  st
}

#' Build a dosing regimen.
#'
#' Cinacalcet and cholecalciferol are oral once daily. Paricalcitol and
#' etelcalcetide are IV boluses given after each dialysis session, i.e. every
#' 48 h on the model clock starting 4 h into the first session. Denosumab is
#' 60 mg subcutaneously every six months.
ckdmbd_events <- function(days, cin = 0, etel = 0, par = 0, den = 0, chol = 0) {
  e <- NULL
  add <- function(e, new) {
    new <- as.data.frame(new)
    if (is.null(e)) new else dplyr::bind_rows(e, new)
  }
  if (cin  > 0) e <- add(e, ev(cmt = "CIN_D",  amt = cin,  ii = 24,
                               addl = days - 1, time = 0))
  if (chol > 0) e <- add(e, ev(cmt = "CHOL_D", amt = chol, ii = 24,
                               addl = days - 1, time = 0))
  if (etel > 0) e <- add(e, ev(cmt = "ETEL_C", amt = etel, ii = 48,
                               addl = floor(days/2) - 1, time = 4))
  if (par  > 0) e <- add(e, ev(cmt = "PAR_C",  amt = par,  ii = 48,
                               addl = floor(days/2) - 1, time = 4))
  if (den  > 0) e <- add(e, ev(cmt = "DEN_D",  amt = den,  ii = 180*24,
                               addl = max(0, ceiling(days/180) - 1), time = 0))
  if (is.null(e)) return(NULL)
  as.ev(e[order(e$time), , drop = FALSE])
}

#' Pre-dialysis laboratory panel for a state, i.e. what the clinic would
#' measure on this patient today. One week is simulated so that the sample is
#' taken at the usual point in the dialysis week.
ckdmbd_labs <- function(state, covs = CKD5D_COVS, model = mod) {
  o <- ckdmbd_run(state, days = 7, delta = 2, model = model, covs = covs)
  ckdmbd_predialysis(o, last = TRUE)
}

#' Run one scenario from a given starting state.
ckdmbd_run <- function(state, days = 365, delta = 4, model = mod,
                       cin = 0, etel = 0, par = 0, den = 0, chol = 0,
                       covs = CKD5D_COVS, ...) {
  m <- update(model, init = as.list(state))
  m <- do.call(param, c(list(m), covs))
  extra <- list(...)
  if (length(extra)) m <- do.call(param, c(list(m), extra))
  e <- ckdmbd_events(days, cin = cin, etel = etel, par = par, den = den,
                     chol = chol)
  args <- list(m, end = days*24, delta = delta, atol = 1e-8, rtol = 1e-8,
               maxsteps = 500000, hmax = 1)
  if (!is.null(e)) args$events <- e
  do.call(mrgsim_df, args)
}

## ============================================================================
##  SCENARIO LIBRARY (10 scenarios)
## ============================================================================
CKDMBD_SCENARIOS <- list(
  "S1  Healthy control (GFR 90)" = list(
    covs = list(GFR = 90, HD = 0, PI_IN = 1000, D25_SUN = 1, DOSE_SEV = 0),
    base = "normal"),
  "S2  CKD G5D, binders stopped" = list(
    covs = modifyList(CKD5D_COVS, list(DOSE_SEV = 0))),
  "S3  Sevelamer 4800 mg/d" = list(
    covs = modifyList(CKD5D_COVS, list(DOSE_SEV = 4800))),
  "S4  Calcium carbonate 1200 mg Ca/d" = list(
    covs = modifyList(CKD5D_COVS, list(DOSE_SEV = 0, DOSE_CAB = 1200))),
  "S5  Sevelamer + cinacalcet 90 mg/d" = list(
    covs = modifyList(CKD5D_COVS, list(DOSE_SEV = 4800)), cin = 90),
  "S6  Sevelamer + etelcalcetide 5 mg 3x/wk" = list(
    covs = modifyList(CKD5D_COVS, list(DOSE_SEV = 4800)), etel = 5),
  "S7  Sevelamer + paricalcitol 4 mcg 3x/wk" = list(
    covs = modifyList(CKD5D_COVS, list(DOSE_SEV = 4800)), par = 4),
  "S8  Sevelamer + etelcalcetide + cholecalciferol" = list(
    covs = modifyList(CKD5D_COVS, list(DOSE_SEV = 4800)), etel = 5,
    chol = 2000),
  "S9  S8 + denosumab 60 mg SC q6mo" = list(
    covs = modifyList(CKD5D_COVS, list(DOSE_SEV = 4800)), etel = 5,
    chol = 2000, den = 60),
  "S10 CKD G4 non-dialysis, untreated" = list(
    covs = CKD4_COVS, base = "g4")
)

ckdmbd_scenarios <- function(days = 365, verbose = TRUE, which = NULL) {
  if (verbose) message("run-in: building the CKD G5D phenotype from GFR alone ...")
  st_ckd <- ckdmbd_runin(covs = CKD5D_COVS, years = 6, vc0 = 120)
  st_g4  <- ckdmbd_runin(covs = CKD4_COVS,  years = 6, vc0 = 40)
  bases  <- list(normal = NORMAL_INIT, ckd = st_ckd, g4 = st_g4)

  nms <- if (is.null(which)) names(CKDMBD_SCENARIOS) else which
  out <- lapply(nms, function(nm) {
    s <- CKDMBD_SCENARIOS[[nm]]
    if (verbose) message("  scenario: ", nm)
    state <- bases[[ if (is.null(s$base)) "ckd" else s$base ]]
    df <- ckdmbd_run(state, days = days, covs = s$covs,
                     cin  = if (is.null(s$cin))  0 else s$cin,
                     etel = if (is.null(s$etel)) 0 else s$etel,
                     par  = if (is.null(s$par))  0 else s$par,
                     den  = if (is.null(s$den))  0 else s$den,
                     chol = if (is.null(s$chol)) 0 else s$chol)
    df$Scenario <- nm
    df
  })
  structure(bind_rows(out), baseline = st_ckd, baseline_g4 = st_g4)
}

## ============================================================================
##  VIRTUAL POPULATION
##  IIV on parathyroid mass, intestinal phosphate absorption, calcimimetic
##  clearance, the CaSR set point and osteoclast responsiveness.
## ============================================================================
ckdmbd_vpop <- function(n = 120, seed = 20261215) {
  set.seed(seed)
  data.frame(
    ID       = seq_len(n),
    ETA_PTG  = rnorm(n, 0, 0.45),
    ETA_PI   = rnorm(n, 0, 0.12),
    ETA_CL   = rnorm(n, 0, 0.30),
    ETA_SET  = rnorm(n, 0, 0.035),
    ETA_BONE = rnorm(n, 0, 0.25)
  )
}

## ============================================================================
##  STANDALONE EXECUTION
## ============================================================================
if (sys.nframe() == 0L) {

  sims <- ckdmbd_scenarios(days = 365)
  b_ckd <- ckdmbd_labs(attr(sims, "baseline"), CKD5D_COVS)
  b_g4  <- ckdmbd_labs(attr(sims, "baseline_g4"), CKD4_COVS)
  b_hl  <- ckdmbd_labs(NORMAL_INIT,
                       list(GFR = 90, HD = 0, PI_IN = 1000, D25_SUN = 1,
                            DOSE_SEV = 0))
  cat("\n=========== baseline pre-dialysis labs of the three phenotypes =========\n")
  bb <- rbind(healthy = b_hl, `CKD G4` = b_g4, `CKD G5D` = b_ckd)
  print(round(bb[, c("iPTH","sPi","sCaCor","s125D","s25D","sFGF23","sKL",
                     "BSAP","CTX","BMDobs","VCsc")], 2))

  cat("\n=========== CKD-MBD v2 - pre-dialysis values, day 0 and 1 year ==========\n")
  summ <- sims %>%
    group_by(Scenario) %>%
    group_modify(function(d, k) {
      p <- ckdmbd_predialysis(as.data.frame(d))
      data.frame(Day = round(c(p$time[1], p$time[nrow(p)])/24),
                 iPTH = round(c(p$iPTH[1], p$iPTH[nrow(p)])),
                 Pi   = round(c(p$sPi[1], p$sPi[nrow(p)]), 2),
                 Ca   = round(c(p$sCaCor[1], p$sCaCor[nrow(p)]), 2),
                 CaxP = round(c(p$CaxP[1], p$CaxP[nrow(p)]), 1),
                 D125 = round(c(p$s125D[1], p$s125D[nrow(p)]), 1),
                 D25  = round(c(p$s25D[1], p$s25D[nrow(p)]), 1),
                 FGF23= round(c(p$sFGF23[1], p$sFGF23[nrow(p)])),
                 BSAP = round(c(p$BSAP[1], p$BSAP[nrow(p)]), 1),
                 CTX  = round(c(p$CTX[1], p$CTX[nrow(p)]), 2),
                 BMD  = round(c(p$BMDobs[1], p$BMDobs[nrow(p)]), 3),
                 VC   = round(c(p$VCsc[1], p$VCsc[nrow(p)])))
    }) %>% ungroup()
  print(as.data.frame(summ), row.names = FALSE)

  cat("\n=================== change over one year (pre-dialysis) =================\n")
  chg <- sims %>%
    group_by(Scenario) %>%
    group_modify(function(d, k) {
      p <- ckdmbd_predialysis(as.data.frame(d))
      a <- if (grepl("^S1 ", k$Scenario)) b_hl else
           if (grepl("^S10", k$Scenario)) b_g4 else b_ckd
      b <- p[nrow(p), ]
      data.frame(iPTH_pct = round(100*(b$iPTH/a$iPTH - 1), 1),
                 Pi_delta = round(b$sPi - a$sPi, 2),
                 Ca_delta = round(b$sCaCor - a$sCaCor, 2),
                 D25_delta= round(b$s25D - a$s25D, 1),
                 BMD_pct  = round(100*(b$BMDobs/a$BMDobs - 1), 1),
                 VC_pct   = if (a$VCsc > 0) round(100*(b$VCsc/a$VCsc - 1), 1)
                            else 0)
    }) %>% ungroup()
  print(as.data.frame(chg), row.names = FALSE)

  invisible(sims)
}
