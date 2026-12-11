## ============================================================================
## Alport syndrome (COL4A3/A4/A5-related disease) — QSP model
## ============================================================================
## Version : 2.0 (2026-12-11) — rebuilt during scheduled validation.
##           v1.0 (2026-06) was raw mrgsolve code in a .R file (source() failed),
##           did not compile, and once patched sent every genotype to ESRD within
##           0.4-0.8 years; see alp_validation_report.md.
## Units   : time in days from birth (age = AGE0 + time/365.25); disease rates
##           are written per year and divided by 365.25 inside $ODE; drug amounts
##           in mg, concentrations in mg/L (bardoxolone in ug/L); eGFR in
##           mL/min/1.73 m2; UACR in mg/g; hearing as pure-tone average (dB HL).
##
## Structure (31 ODE states)
##   PK       RAM_D, RAM_C        ramipril depot -> ramiprilat (ACE inhibition)
##            LOS_D, LOS_C        losartan depot -> E-3174 (AT1 blockade)
##            SPA_D, SPA_C        sparsentan (dual ETA + AT1 antagonist)
##            DAP_D, DAP_C, DAP_P dapagliflozin (SGLT2 -> tubuloglomerular feedback)
##            FIN_D, FIN_C        finerenone (mineralocorticoid receptor)
##            BAR_D, BAR_C, BEFF  bardoxolone methyl + Nrf2 effect compartment
##            LAD_SC, LAD_P, LAD_K lademirsen SC depot / plasma / kidney tissue
##   Kidney   GBM                 GBM damage (thinning/splitting, 0-1)
##            MMP                 glomerular MMP-2/9/12 activity (normalised)
##            POD                 podocyte number (fraction of normal)
##            NEPH                functioning nephron fraction
##            ANG, ET1            intrarenal angiotensin II, endothelin-1
##            ROS, TGF, MIR21     oxidative stress, TGF-beta1, miR-21
##            FIB                 interstitial fibrosis / tubular atrophy (0-1)
##            UACR, GFR           urine albumin:creatinine, eGFR
##   Extra-   COCH                cochlear (stria vascularis/BM) damage (0-1)
##   renal    LENS                lens capsule / retinal BM damage (0-1)
##
## Genotype enters through COL, the functional alpha3-alpha4-alpha5(IV) network
## fraction in the GBM (1 = normal). Default COL values per genotype class are
## in ALP_GENOTYPES and were fitted to the natural-history cohorts below.
##
## Calibration anchors (all PMIDs verified against PubMed, see alp_references.md)
##   Jais 2000 JASN 10752524     XLAS males: ESRD < 30 y in 90 % (truncating),
##                               70 % (splice), 50 % (missense); deafness < 30 y
##                               90 % vs 60 % (missense)
##   Gross 2002 NDT 12105244     XLAS male ESRD 19.8 +/- 5.7 y (truncating),
##                               25.7 y (non-Gly/3' Gly), 30.1 y (5' Gly)
##   Bekheirnia 2010 JASN 20378821 XLAS male ESRD 25 / 28 / 37 y (trunc/splice/missense)
##   Jais 2003 JASN 14514738     XLAS females: ESRD < 40 y 12 %, deafness < 40 y 10 %
##   Yamamura 2017 KIR 29270492  XLAS females: median kidney survival 65 y
##   Storey 2013 JASN 24052634   ARAS: median ESRD age 22.5 y
##   Furlano 2021 AJKD 33838161  ADAS: median kidney survival 67 y, slope -1.46
##   Kamiyoshi 2016 CJASN 27281700 ADAS: median kidney survival 70 y
##   Gross 2012 KI 22166847      ACEi: untreated ESRD 22 y; treated from
##                               proteinuria 40 y; from impaired function 25 y
##   Proesmans 2004 PN 14745635  enalapril: UPCR 1.58 -> 0.98 g/g at 1 year
##   Gross 2020 KI 32299679      EARLY PRO-TECT: ramipril HR 0.51 for progression
##   Warady 2022 CJASN 36411058  CARDINAL bardoxolone: dEGFR +9.2 (wk 48),
##                               +7.4 (wk 100); off-drug +5.4 (wk 52), +4.4 (wk 104)
##   Gale 2024 CJASN 38829703    HERA lademirsen: slope -5 vs -5 mL/min/yr
##   Heerspink 2021 LDE 34619108 DAPA-CKD (no T2D): acute dip 2.01, chronic
##                               slope benefit 1.29 mL/min/1.73 m2/yr
##   Rheault 2023 NEJM 37921461  DUPLEX: sparsentan vs irbesartan, more
##                               proteinuria remission, 2-y slope difference 0.3
##   Kasichayanula 2014 CPK 24105299 dapagliflozin F 0.78, V 118 L, t1/2 12.9 h
##   Wada 2023 CPT-PSP 37221817  sparsentan population PK
## ============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

YR <- 365.25

## Genotype classes -> functional alpha345(IV) network fraction (COL) and
## between-patient SD on the logit scale used by alp_pop().
ALP_GENOTYPES <- data.frame(
  key   = c("xl_male_trunc", "xl_male_splice", "xl_male_missense",
            "aras", "xl_female", "adas"),
  label = c("XLAS male, truncating", "XLAS male, splice-site",
            "XLAS male, missense", "ARAS (biallelic)",
            "XLAS female (heterozygous)", "ADAS (heterozygous COL4A3/4)"),
  COL   = c(0.00, 0.27, 0.41, 0.06, 0.70, 0.79),
  COCH_K = c(1.00, 1.60, 1.70, 0.85, 2.00, 0.30),   # cochlear rate multiplier
  stringsAsFactors = FALSE)

code <- '
$PROB Alport syndrome QSP model v2.0 (time in days from birth)

$PARAM @annotated
// ---- patient --------------------------------------------------------------
AGE0     : 0     : Age at time 0 (y)
COL      : 0     : Functional alpha345(IV) network fraction (1 normal, 0 absent)
COCH_K   : 1     : Genotype multiplier on cochlear damage rate (-)
ETA_PRO  : 0     : Individual random effect on progression (log scale)
ETA_COCH : 0     : Individual random effect on cochlear rate (log scale)

// ---- ramipril -> ramiprilat (adult reference 70 kg) ----------------------
RAM_KA   : 12    : Ramiprilat formation/absorption (1/d)
RAM_F    : 0.44  : Fraction of ramipril appearing as ramiprilat (-)
RAM_CL   : 220   : Ramiprilat CL/F (L/d), effective t1/2 ~15 h
RAM_V    : 200   : Ramiprilat V/F (L)
RAM_IC50 : 0.0015 : Ramiprilat conc for half-maximal ACE inhibition (mg/L)
ACE_EMAX : 0.70  : Maximal suppression of intrarenal Ang II generation (-)

// ---- losartan -> E-3174 ------------------------------------------------------
LOS_KA   : 10    : Absorption/formation (1/d)
LOS_F    : 0.15  : Fraction of losartan dose appearing as E-3174 (-)
LOS_CL   : 72    : E-3174 CL (L/d)
LOS_V    : 32    : E-3174 V (L)
LOS_IC50 : 0.030  : E-3174 conc for half-maximal AT1 blockade (mg/L)
AT1_EMAX : 0.70   : Maximal effective intrarenal AT1 blockade (escape) (-)

// ---- sparsentan --------------------------------------------------------------
SPA_KA   : 24    : Absorption (1/d)
SPA_CL   : 115   : CL/F at steady state (L/d)
SPA_V    : 61    : V/F (L)
SPA_IC50A: 0.60  : Total conc for half-maximal AT1 blockade (mg/L)
SPA_IC50E: 2.50  : Total conc for half-maximal ETA blockade (mg/L)

// ---- dapagliflozin -------------------------------------------------------
DAP_KA   : 36    : Absorption (1/d)
DAP_F    : 0.78  : Oral bioavailability (-)
DAP_CL   : 298   : CL (L/d)
DAP_V    : 30    : Central V (L)
DAP_Q    : 150   : Intercompartmental clearance (L/d)
DAP_VP   : 75    : Peripheral V (L)
DAP_IC50 : 0.010 : Conc for half-maximal SGLT2 effect on TGF (mg/L)
SGLT_EMAX: 0.00   : Extra SNGFR reduction beyond the PGC term (0: folded into SGLT_PGC) (-)
SGLT_PGC : 0.33   : Fractional PGC reduction at full SGLT2 occupancy (TGF) (-)
SGLT_TUB : 0.30   : Tubular (hypoxia/workload) protection of fibrosis-driven nephron loss (-)
SGLT_POD : 0.40   : Non-haemodynamic reduction of podocyte injury (lipotoxicity; Ge 2023) (-)

// ---- finerenone ------------------------------------------------------------
FIN_KA   : 30    : Absorption (1/d)
FIN_F    : 0.44  : Oral bioavailability (-)
FIN_CL   : 880   : CL (L/d)
FIN_V    : 52    : V (L)
FIN_IC50 : 0.005 : Total conc for half-maximal MR blockade (mg/L)

// ---- bardoxolone methyl ----------------------------------------------------
BAR_KA   : 6     : Absorption (1/d)
BAR_CL   : 2400  : CL/F (L/d)  [assumption, ng/mL exposure]
BAR_V    : 4000  : V/F (L)     [assumption]
BAR_EC50 : 4.0   : Conc for half-maximal Nrf2 induction (ug/L)
BAR_KEO  : 0.045 : Nrf2 effect onset/offset rate (1/d), t1/2 ~15 d
BAR_HEMO : 0.20  : Max fractional rise of filtration (Nrf2, hemodynamic) (-)
BAR_ROS  : 0.50  : Max fractional reduction of ROS (-)

// ---- lademirsen ----------------------------------------------------------
LAD_KA   : 3.0   : SC absorption (1/d)
LAD_F    : 0.80  : SC bioavailability (-)
LAD_CLP  : 60    : Plasma clearance other than kidney uptake (L/d)
LAD_VP   : 20    : Plasma volume (L)
LAD_KUP  : 1.5   : Kidney uptake from plasma (1/d)
LAD_KOUT : 0.033 : Kidney tissue elimination (1/d), t1/2 ~21 d
LAD_EC50 : 2.0   : Kidney amount for half-maximal miR-21 inhibition (mg)
LAD_EMAX : 0.80  : Max miR-21 knockdown (-)

// ---- GBM and podocytes (rates per year) -------------------------------------
KG       : 0.0634 : GBM damage rate at COL 0 and normal pressure (1/y)
GEXP     : 3.0   : Exponent of network deficit on GBM damage (-)
KG_DEV   : 3.0   : Age constant for loss of fetal alpha1/alpha2 compensation (y)
MMP_G    : 2.0   : MMP induction per unit GBM damage (-)
MMP_W    : 0.5   : Weight of MMP on GBM damage (-)
KMMP     : 12    : MMP turnover (1/y)
KP       : 0.0338 : Podocyte detachment per unit GBM damage (1/y)
KPR      : 0.02  : Podocyte replacement from parietal progenitors (1/y)
W_AT1P   : 0.858  : Direct AT1 (TRPC6/calcium) contribution to podocyte injury (-)
G_PEXP   : 1.5    : Exponent of glomerular pressure on GBM strain damage (-)
P_EXP    : 1.5   : Exponent of glomerular pressure on mechanical injury (-)

// ---- nephrons and hemodynamics ---------------------------------------------
KN       : 0.211  : Max nephron sclerosis rate (1/y)
PL50     : 0.35   : Podocyte loss giving half-maximal sclerosis (Wiggins) (-)
PL_H     : 2.0     : Hill coefficient of podocyte-loss threshold (-)
KNF      : 0.12  : Nephron loss per unit fibrosis (1/y)
HF       : 0.80  : Single-nephron hyperfiltration per unit nephron loss (-)
A_SN     : 0.60  : Pressure gain from hyperfiltration (-)
A_ANG    : 0.563  : Pressure gain from AT1 signalling (efferent tone) (-)
A_ET     : 0.15  : Pressure gain from ETA signalling (-)
G_HEMO   : 0.25  : GFR sensitivity to glomerular pressure change (-)

// ---- mediators (normalised to 1 in health) -----------------------------------
KANG     : 52    : Ang II turnover (1/y)
G_ANGN   : 1.18   : Ang II rise per unit nephron loss (-)
KET      : 52    : ET-1 turnover (1/y)
G_ETP    : 2.0   : ET-1 rise per unit podocyte loss (-)
KROS     : 52    : ROS turnover (1/y)
G_ROSU   : 0.40  : ROS rise per g/g albuminuria (-)
G_ROSA   : 0.30  : ROS rise per unit excess AT1 signalling (-)
W_ROS    : 0.40  : Weight of ROS on podocyte injury (-)
KTGF     : 26    : TGF-beta1 turnover (1/y)
G_TA     : 0.6   : TGF from AT1 signalling (-)
G_TE     : 0.6   : TGF from ETA signalling (-)
G_TU     : 0.8   : TGF from tubular albumin load (per g/g) (-)
G_TR     : 0.5   : TGF from ROS (-)
W_MR     : 0.25  : Mineralocorticoid-receptor share of TGF drive (-)
KMIR     : 26    : miR-21 turnover (1/y)
G_MT     : 2.0   : Max miR-21 rise with TGF excess (saturating) (-)
W_MIR    : 0.10  : miR-21 amplification of TGF signalling (-)
KF       : 0.133  : Fibrosis accrual per unit TGF excess (1/y)
KFR      : 0.00  : Fibrosis regression (1/y)

// ---- proteinuria and GFR --------------------------------------------------
U0       : 8     : Normal UACR (mg/g)
UMAX     : 3500  : Maximal UACR (mg/g)
U_K      : 0.5   : Leak-to-UACR gain before saturation (-)
U_G      : 0.12  : Albumin leak from GBM damage alone (-)
U_P50    : 0.20  : Podocyte loss giving half-maximal leak (-)
U_PEXP   : 2.5   : Exponent of pressure on albumin leak (-)
U_MR     : 0.45  : MR-dependent share of albumin leak (-)
U_ET     : 0.25  : ETA-dependent podocyte leak share (-)
KU       : 26    : UACR equilibration (1/y)
GFR_ADULT: 115   : Healthy young-adult eGFR (mL/min/1.73 m2)
GFR_AGE  : 0.8   : Physiological eGFR decline after 35 y (mL/min/1.73 m2/y)
KGFR     : 26    : eGFR equilibration to filtration target (1/y)

// ---- extrarenal -------------------------------------------------------------
KC       : 0.30  : Cochlear damage logistic rate at COL 0 (1/y)
CEXP     : 2.0    : Exponent of network deficit on cochlear damage (-)
C0       : 0.004 : Seed of cochlear damage (-)
C_ETA    : 0.30  : ETA share of strial capillary damage (-)
KL       : 0.18  : Lens/retina damage logistic rate at COL 0 (1/y)
L0       : 0.004 : Seed of lens damage (-)

$CMT @annotated
RAM_D  : Ramipril depot (mg)
RAM_C  : Ramiprilat central (mg)
LOS_D  : Losartan depot (mg)
LOS_C  : E-3174 central (mg)
SPA_D  : Sparsentan depot (mg)
SPA_C  : Sparsentan central (mg)
DAP_D  : Dapagliflozin depot (mg)
DAP_C  : Dapagliflozin central (mg)
DAP_P  : Dapagliflozin peripheral (mg)
FIN_D  : Finerenone depot (mg)
FIN_C  : Finerenone central (mg)
BAR_D  : Bardoxolone depot (mg)
BAR_C  : Bardoxolone central (mg)
BEFF   : Bardoxolone Nrf2 effect (0-1)
LAD_SC : Lademirsen SC depot (mg)
LAD_P  : Lademirsen plasma (mg)
LAD_K  : Lademirsen kidney tissue (mg)
GBM    : GBM damage (0-1)
MMP    : Glomerular MMP activity (normalised)
POD    : Podocyte fraction (0-1)
NEPH   : Functioning nephron fraction (0-1)
ANG    : Intrarenal angiotensin II (normalised)
ET1    : Endothelin-1 (normalised)
ROS    : Oxidative stress (normalised)
TGF    : TGF-beta1 activity (normalised)
MIR21  : miR-21 (normalised)
FIB    : Interstitial fibrosis (0-1)
UACR   : Urine albumin:creatinine ratio (mg/g)
GFR    : eGFR (mL/min/1.73 m2)
COCH   : Cochlear damage (0-1)
LENS   : Lens/retinal damage (0-1)

$MAIN
MMP_0 = 1; POD_0 = 1; NEPH_0 = 1; ANG_0 = 1; ET1_0 = 1; ROS_0 = 1;
TGF_0 = 1; MIR21_0 = 1; UACR_0 = U0;
double age0 = AGE0;
double gfr_age0 = GFR_ADULT * (1.0 - exp(-(age0 + 0.05) / 0.6));
if (age0 > 35) gfr_age0 -= GFR_AGE * (age0 - 35);
GFR_0 = gfr_age0;
COCH_0 = C0; LENS_0 = L0;

$ODE
double age = AGE0 + SOLVERTIME / 365.25;
if (age < 0) age = 0;
double WT = 70.0;
if (age < 18) WT = 3.5 + 66.5 * pow(age / 18.0, 1.3);
double fw = WT / 70.0;
double fcl = pow(fw, 0.75);

// ---------------- concentrations and receptor effects ----------------
double Cram = RAM_C / (RAM_V * fw);
double Clos = LOS_C / (LOS_V * fw);
double Cspa = SPA_C / (SPA_V * fw);
double Cdap = DAP_C / (DAP_V * fw);
double Cfin = FIN_C / (FIN_V * fw);
double Cbar = 1000.0 * BAR_C / (BAR_V * fw);

double ace   = ACE_EMAX * Cram / (RAM_IC50 + Cram);
double at1_l = AT1_EMAX * Clos / (LOS_IC50 + Clos);
double at1_s = AT1_EMAX * Cspa / (SPA_IC50A + Cspa);
double at1b  = 1.0 - (1.0 - at1_l) * (1.0 - at1_s);
double etab  = Cspa / (SPA_IC50E + Cspa);
double sgln  = Cdap / (DAP_IC50 + Cdap);   // SGLT2 occupancy (0-1)
double sglt  = SGLT_EMAX * sgln;
double mrb   = Cfin / (FIN_IC50 + Cfin);
double nrf2  = BEFF;
double ladm  = LAD_EMAX * LAD_K / (LAD_EC50 + LAD_K);

// ---------------- hemodynamics ----------------
double D    = 1.0 - COL;
if (D < 0) D = 0;
double pro  = exp(ETA_PRO);
double sng0 = 1.0 + HF * (1.0 - NEPH);
double sng  = 1.0 + HF * (1.0 - NEPH) * (1.0 - sglt);
double at1  = ANG * (1.0 - at1b);
double eta  = ET1 * (1.0 - etab);
double ang0 = ANG / (1.0 - ace);  // Ang II that would be present without ACE inhibition
double pgc0 = 1.0 + A_SN * (sng0 - 1.0) + A_ANG * (ang0 - 1.0) + A_ET * (ET1 - 1.0);
double pgc  = (1.0 + A_SN * (sng - 1.0)  + A_ANG * (at1 - 1.0) + A_ET * (eta - 1.0))
              * (1.0 - SGLT_PGC * sgln);   // TGF-mediated afferent constriction
if (pgc < 0.3) pgc = 0.3;
if (pgc0 < 0.3) pgc0 = 0.3;
double ppow = pow(pgc, P_EXP);

// ---------------- GBM, MMP, podocytes ----------------
double dev  = 1.0 - exp(-age / KG_DEV);
double ros_n = ROS * (1.0 - BAR_ROS * nrf2);
dxdt_GBM  = KG * pro * pow(D, GEXP) * dev * pow(pgc, G_PEXP) * (1.0 + MMP_W * (MMP - 1.0)) * (1.0 - GBM) / 365.25;
dxdt_MMP  = KMMP * (1.0 + MMP_G * GBM - MMP) / 365.25;
double pl  = 1.0 - POD;
if (pl < 0) pl = 0;
double at1p = 1.0 + W_AT1P * (at1 - 1.0);
if (at1p < 0.1) at1p = 0.1;
dxdt_POD  = (-KP * pro * GBM * ppow * at1p * (1.0 + W_ROS * (ros_n - 1.0)) * (1.0 - SGLT_POD * sgln) * POD
             + KPR * pl * POD) / 365.25;

// ---------------- nephron loss ----------------
double scl = pow(pl, PL_H) / (pow(PL50, PL_H) + pow(pl, PL_H));
dxdt_NEPH = -(KN * scl * pgc + KNF * FIB * (1.0 - SGLT_TUB * sgln)) * NEPH / 365.25;

// ---------------- mediators ----------------
dxdt_ANG  = KANG * ((1.0 + G_ANGN * (1.0 - NEPH)) * (1.0 - ace) - ANG) / 365.25;
dxdt_ET1  = KET * (1.0 + G_ETP * pl - ET1) / 365.25;
double ug = (UACR - U0) / 1000.0;
if (ug < 0) ug = 0;
double ex_at1 = at1 - 1.0;
if (ex_at1 < 0) ex_at1 = 0;
dxdt_ROS  = KROS * (1.0 + G_ROSU * ug + G_ROSA * ex_at1 - ROS) / 365.25;
double tgf_t = (1.0 + G_TA * (at1 - 1.0) + G_TE * (eta - 1.0) + G_TU * ug + G_TR * (ros_n - 1.0))
               * (1.0 - W_MR * mrb) * (1.0 + W_MIR * (MIR21 - 1.0));
if (tgf_t < 0.2) tgf_t = 0.2;
dxdt_TGF  = KTGF * (tgf_t - TGF) / 365.25;
double tgx = TGF - 1.0;
if (tgx < 0) tgx = 0;
double mir_t = (1.0 + G_MT * tgx / (1.0 + tgx)) * (1.0 - ladm);
if (mir_t < 0.05) mir_t = 0.05;
dxdt_MIR21 = KMIR * (mir_t - MIR21) / 365.25;
double tex = TGF - 1.0;
if (tex < 0) tex = 0;
dxdt_FIB  = (KF * pro * tex * (1.0 - FIB) - KFR * FIB) / 365.25;

// ---------------- albuminuria and eGFR ----------------
// GBM size-selectivity defect (structural, pressure-insensitive) plus
// podocyte-loss leak that scales with glomerular pressure
double leak_p = pl * pl / (U_P50 * U_P50 + pl * pl);
double ux = U_K * (U_G * GBM + leak_p * pow(pgc, U_PEXP)) * (1.0 - U_MR * mrb) * (1.0 - U_ET * etab);
double uacr_t = U0 + UMAX * ux / (1.0 + ux);
dxdt_UACR = KU * (uacr_t - UACR) / 365.25;

double gfr_n = GFR_ADULT * (1.0 - exp(-(age + 0.05) / 0.6));
if (age > 35) gfr_n -= GFR_AGE * (age - 35);
double hemo = pow(pgc / pgc0, G_HEMO) * (1.0 + BAR_HEMO * nrf2);
double gfr_t = gfr_n * NEPH * sng * hemo;
dxdt_GFR  = KGFR * (gfr_t - GFR) / 365.25;

// ---------------- cochlea and eye ----------------
double cdrv = KC * COCH_K * exp(ETA_COCH) * pow(D, CEXP) * dev * (1.0 + C_ETA * (eta - 1.0));
if (cdrv < 0) cdrv = 0;
dxdt_COCH = cdrv * COCH * (1.0 - COCH) / 365.25;
dxdt_LENS = KL * D * D * dev * LENS * (1.0 - LENS) / 365.25;

// ---------------- pharmacokinetics (per day) ----------------
dxdt_RAM_D = -RAM_KA * RAM_D;
dxdt_RAM_C =  RAM_KA * RAM_F * RAM_D - RAM_CL * fcl / (RAM_V * fw) * RAM_C;
dxdt_LOS_D = -LOS_KA * LOS_D;
dxdt_LOS_C =  LOS_KA * LOS_F * LOS_D - LOS_CL * fcl / (LOS_V * fw) * LOS_C;
dxdt_SPA_D = -SPA_KA * SPA_D;
dxdt_SPA_C =  SPA_KA * SPA_D - SPA_CL * fcl / (SPA_V * fw) * SPA_C;
dxdt_DAP_D = -DAP_KA * DAP_D;
dxdt_DAP_C =  DAP_KA * DAP_F * DAP_D - (DAP_CL + DAP_Q) * fcl / (DAP_V * fw) * DAP_C
              + DAP_Q * fcl / (DAP_VP * fw) * DAP_P;
dxdt_DAP_P =  DAP_Q * fcl / (DAP_V * fw) * DAP_C - DAP_Q * fcl / (DAP_VP * fw) * DAP_P;
dxdt_FIN_D = -FIN_KA * FIN_D;
dxdt_FIN_C =  FIN_KA * FIN_F * FIN_D - FIN_CL * fcl / (FIN_V * fw) * FIN_C;
dxdt_BAR_D = -BAR_KA * BAR_D;
dxdt_BAR_C =  BAR_KA * BAR_D - BAR_CL * fcl / (BAR_V * fw) * BAR_C;
double bstim = Cbar / (BAR_EC50 + Cbar);
dxdt_BEFF  =  BAR_KEO * (bstim - BEFF);
dxdt_LAD_SC = -LAD_KA * LAD_SC;
dxdt_LAD_P  =  LAD_KA * LAD_F * LAD_SC - (LAD_CLP * fcl / (LAD_VP * fw) + LAD_KUP) * LAD_P;
dxdt_LAD_K  =  LAD_KUP * LAD_P - LAD_KOUT * LAD_K;

$TABLE
double AGE = AGE0 + TIME / 365.25;
double WT_T = 70.0;
if (AGE < 18) WT_T = 3.5 + 66.5 * pow(AGE / 18.0, 1.3);
double fwt = WT_T / 70.0;
double C_RAMIPRILAT = 1000.0 * RAM_C / (RAM_V * fwt);
double C_E3174      = 1000.0 * LOS_C / (LOS_V * fwt);
double C_SPARSENTAN = 1000.0 * SPA_C / (SPA_V * fwt);
double C_DAPA       = 1000.0 * DAP_C / (DAP_V * fwt);
double C_FIN        = 1000.0 * FIN_C / (FIN_V * fwt);
double C_BARD       = 1000.0 * BAR_C / (BAR_V * fwt);
double ACE_INH  = 100.0 * (RAM_C / (RAM_V * fwt)) / (RAM_IC50 + RAM_C / (RAM_V * fwt));
double AT1_BLOCK = 100.0 * (1.0 - (1.0 - (LOS_C / (LOS_V * fwt)) / (LOS_IC50 + LOS_C / (LOS_V * fwt)))
                   * (1.0 - (SPA_C / (SPA_V * fwt)) / (SPA_IC50A + SPA_C / (SPA_V * fwt))));
double ETA_BLOCK = 100.0 * (SPA_C / (SPA_V * fwt)) / (SPA_IC50E + SPA_C / (SPA_V * fwt));
double MIR21_KD  = 100.0 * LAD_EMAX * LAD_K / (LAD_EC50 + LAD_K);
double PODO_LOSS = 100.0 * (1.0 - POD);
double NEPHRON_PCT = 100.0 * NEPH;
double PTA = 5.0 + 75.0 * COCH;
double CKD_STAGE = 1;
if (GFR < 90) CKD_STAGE = 2;
if (GFR < 60) CKD_STAGE = 3;
if (GFR < 30) CKD_STAGE = 4;
if (GFR < 15) CKD_STAGE = 5;
double ESKD = GFR < 15 ? 1 : 0;
double HEARING_LOSS = PTA > 25 ? 1 : 0;
double LENTICONUS = LENS > 0.5 ? 1 : 0;

$CAPTURE AGE WT_T C_RAMIPRILAT C_E3174 C_SPARSENTAN C_DAPA C_FIN C_BARD ACE_INH
  AT1_BLOCK ETA_BLOCK MIR21_KD PODO_LOSS NEPHRON_PCT PTA CKD_STAGE ESKD
  HEARING_LOSS LENTICONUS
'

alp_mod <- function() mcode_cache("alport_v2", code, quiet = TRUE)

## ---------------------------------------------------------------------------
## Dosing helpers. Doses are mg; start/stop are ages (y). mode = "daily" gives
## explicit once-daily (or weekly) doses; mode = "cont" gives the same mean
## input as a zero-order feed into the depot (fast, for decades-long runs).
## Paediatric doses scale with body-surface area relative to 1.73 m2 when
## bsa_scale = TRUE (ramipril 6 mg/m2 in EARLY PRO-TECT; adult cap 10 mg).
## ---------------------------------------------------------------------------

alp_wt  <- function(age) ifelse(age < 18, 3.5 + 66.5 * (pmax(age, 0) / 18)^1.3, 70)
alp_bsa <- function(age) 1.73 * (alp_wt(age) / 70)^0.7

ALP_DRUGS <- list(
  ramipril      = list(cmt = "RAM_D", dose = 10,  ii = 1),
  losartan      = list(cmt = "LOS_D", dose = 100, ii = 1),
  sparsentan    = list(cmt = "SPA_D", dose = 400, ii = 1),
  dapagliflozin = list(cmt = "DAP_D", dose = 10,  ii = 1),
  finerenone    = list(cmt = "FIN_D", dose = 20,  ii = 1),
  bardoxolone   = list(cmt = "BAR_D", dose = 20,  ii = 1),
  lademirsen    = list(cmt = "LAD_SC", dose = 110, ii = 7)
)

alp_dose <- function(drug, from, to, age0 = 0, dose = NULL, mode = "cont",
                     bsa_scale = FALSE) {
  d <- ALP_DRUGS[[drug]]
  if (is.null(dose)) dose <- d$dose
  t0 <- (from - age0) * YR
  t1 <- (to - age0) * YR
  if (t1 <= t0) return(NULL)
  if (mode == "daily") {
    n <- floor((t1 - t0) / d$ii)
    return(as.ev(data.frame(time = t0, amt = dose, cmt = d$cmt, ii = d$ii,
                            addl = max(n - 1, 0), evid = 1)))
  }
  ## continuous: piecewise yearly segments so that BSA-scaled paediatric
  ## doses track growth
  brks <- unique(c(seq(t0, t1, by = YR), t1))
  segs <- lapply(seq_len(length(brks) - 1), function(i) {
    a <- age0 + brks[i] / YR
    dd <- if (bsa_scale) min(dose, dose * alp_bsa(a) / 1.73) else dose
    dur <- brks[i + 1] - brks[i]
    data.frame(time = brks[i], amt = dd / d$ii * dur, rate = dd / d$ii,
               cmt = d$cmt, evid = 1)
  })
  as.ev(do.call(rbind, segs))
}

## Combine a list of ev objects (NULLs dropped)
alp_events <- function(...) {
  l <- Filter(Negate(is.null), list(...))
  if (!length(l)) return(NULL)
  df <- do.call(rbind, lapply(l, function(e) {
    x <- as.data.frame(e)
    for (nm in c("rate", "ii", "addl")) if (is.null(x[[nm]])) x[[nm]] <- 0
    x[, c("time", "amt", "rate", "cmt", "ii", "addl", "evid")]
  }))
  as.ev(df[order(df$time), ])
}

## Single run. genotype is a key of ALP_GENOTYPES (or give COL directly)
alp_run <- function(genotype = "xl_male_trunc", events = NULL, end_age = 60,
                    delta = 30, age0 = 0, param = list(), init = list(),
                    mod = NULL) {
  if (is.null(mod)) mod <- alp_mod()
  g <- ALP_GENOTYPES[ALP_GENOTYPES$key == genotype, ]
  p <- modifyList(list(COL = g$COL, COCH_K = g$COCH_K, AGE0 = age0), param)
  mod <- param(mod, p)
  if (length(init)) mod <- init(mod, init)
  end <- (end_age - age0) * YR
  out <- if (is.null(events)) mrgsim(mod, end = end, delta = delta, maxsteps = 1e6)
         else mrgsim(mod, events = events, end = end, delta = delta, maxsteps = 1e6)
  as.data.frame(out)
}

## first age at which a condition holds (NA if never)
alp_first_age <- function(df, cond) {
  i <- which(cond)[1]
  if (is.na(i)) NA_real_ else df$AGE[i]
}
alp_eskd_age <- function(df) alp_first_age(df, df$GFR < 15 & df$AGE > 2)

## eGFR slope (mL/min/1.73 m2/y) between two ages, by least squares
alp_slope <- function(df, from, to, col = "GFR") {
  s <- df[df$AGE >= from - 1e-9 & df$AGE <= to + 1e-9, ]
  unname(coef(lm(s[[col]] ~ s$AGE))[2])
}
alp_at <- function(df, age, col) {
  df <- df[!duplicated(df$AGE, fromLast = TRUE), ]
  approx(df$AGE, df[[col]], xout = age, rule = 2)$y
}

## ---------------------------------------------------------------------------
## Virtual population: between-patient variability in progression and
## cochlear rate; X-inactivation drives a wide COL spread in females.
## ---------------------------------------------------------------------------

BETA_F <- c(7.0, 2.3)   # X-inactivation: Beta distribution of COL in XLAS females

alp_pop <- function(genotype, n = 200, seed = 20261211, om_pro = 0.30,
                    om_coch = 0.60) {
  set.seed(seed)
  g <- ALP_GENOTYPES[ALP_GENOTYPES$key == genotype, ]
  col <- if (genotype == "xl_female") {
    ## skewed X-inactivation: fraction of podocytes expressing the normal allele
    rbeta(n, BETA_F[1], BETA_F[2])
  } else if (genotype == "adas") {
    plogis(qlogis(g$COL) + rnorm(n, 0, 0.55))
  } else if (g$COL > 0) {
    plogis(qlogis(g$COL) + rnorm(n, 0, 0.45))
  } else rep(0, n)
  data.frame(ID = seq_len(n), COL = col, COCH_K = g$COCH_K,
             ETA_PRO = rnorm(n, 0, om_pro), ETA_COCH = rnorm(n, 0, om_coch))
}

## Run a population; events_fun(id_row) returns an ev (or NULL)
alp_trial <- function(pop, events = NULL, end_age = 60, age0 = 0, delta = 91,
                      mod = NULL, param = list()) {
  if (is.null(mod)) mod <- alp_mod()
  mod <- param(mod, c(list(AGE0 = age0), param))
  end <- (end_age - age0) * YR
  idata <- pop
  out <- if (is.null(events))
    mrgsim(mod, idata = idata, end = end, delta = delta, maxsteps = 1e6)
  else mrgsim(mod, idata = idata, events = events, end = end, delta = delta,
              maxsteps = 1e6)
  as.data.frame(out)
}

## Per-ID first age of an event; NA = not reached
alp_event_ages <- function(sim, expr) {
  sim$flag <- eval(substitute(expr), sim)
  sapply(split(sim, sim$ID), function(d) {
    i <- which(d$flag)[1]; if (is.na(i)) NA_real_ else d$AGE[i] })
}
## Kaplan-Meier style: median age (no censoring other than end of follow-up)
alp_km_median <- function(ages, end_age) {
  a <- sort(ifelse(is.na(ages), Inf, ages))
  n <- length(a)
  if (sum(is.finite(a)) < n / 2) return(NA_real_)
  a[ceiling(n / 2)]
}

## ---------------------------------------------------------------------------
## Scenarios (typical XLAS male with a truncating variant unless stated)
## ---------------------------------------------------------------------------

alp_scenarios <- function() {
  list(
    "1. Natural history - XLAS male (truncating)" =
      list(genotype = "xl_male_trunc", events = NULL),
    "2. Natural history - XLAS male (missense)" =
      list(genotype = "xl_male_missense", events = NULL),
    "3. Natural history - ARAS" =
      list(genotype = "aras", events = NULL),
    "4. Natural history - XLAS female (typical)" =
      list(genotype = "xl_female", events = NULL),
    "5. Natural history - ADAS" =
      list(genotype = "adas", events = NULL),
    "6. Ramipril from overt proteinuria (age 11)" =
      list(genotype = "xl_male_trunc",
           events = alp_dose("ramipril", 11, 60, bsa_scale = TRUE)),
    "7. Ramipril pre-emptive from age 4 (EARLY PRO-TECT)" =
      list(genotype = "xl_male_trunc",
           events = alp_dose("ramipril", 4, 60, bsa_scale = TRUE)),
    "8. Ramipril from impaired function (age 17)" =
      list(genotype = "xl_male_trunc",
           events = alp_dose("ramipril", 17, 60, bsa_scale = TRUE)),
    "9. Losartan from age 11" =
      list(genotype = "xl_male_trunc",
           events = alp_dose("losartan", 11, 60, bsa_scale = TRUE)),
    "10. Ramipril + dapagliflozin (from 11 / 14)" =
      list(genotype = "xl_male_trunc",
           events = alp_events(alp_dose("ramipril", 11, 60, bsa_scale = TRUE),
                               alp_dose("dapagliflozin", 14, 60, bsa_scale = TRUE))),
    "11. Sparsentan instead of ACEi from age 11" =
      list(genotype = "xl_male_trunc",
           events = alp_dose("sparsentan", 11, 60, bsa_scale = TRUE)),
    "12. Ramipril + finerenone (from 11 / 14)" =
      list(genotype = "xl_male_trunc",
           events = alp_events(alp_dose("ramipril", 11, 60, bsa_scale = TRUE),
                               alp_dose("finerenone", 14, 60, bsa_scale = TRUE))),
    "13. Ramipril + bardoxolone from 14" =
      list(genotype = "xl_male_trunc",
           events = alp_events(alp_dose("ramipril", 11, 60, bsa_scale = TRUE),
                               alp_dose("bardoxolone", 14, 60))),
    "14. Ramipril + lademirsen from 14" =
      list(genotype = "xl_male_trunc",
           events = alp_events(alp_dose("ramipril", 11, 60, bsa_scale = TRUE),
                               alp_dose("lademirsen", 14, 60))),
    "15. Pre-emptive ramipril + dapagliflozin + finerenone" =
      list(genotype = "xl_male_trunc",
           events = alp_events(alp_dose("ramipril", 4, 60, bsa_scale = TRUE),
                               alp_dose("dapagliflozin", 10, 60, bsa_scale = TRUE),
                               alp_dose("finerenone", 12, 60, bsa_scale = TRUE)))
  )
}

alp_run_scenarios <- function(end_age = 60, delta = 91, which = NULL) {
  sc <- alp_scenarios()
  if (!is.null(which)) sc <- sc[which]
  mod <- alp_mod()
  do.call(rbind, lapply(names(sc), function(nm) {
    s <- sc[[nm]]
    d <- alp_run(s$genotype, s$events, end_age = end_age, delta = delta, mod = mod)
    d$Scenario <- nm
    d
  }))
}

alp_scenario_summary <- function(sim) {
  do.call(rbind, lapply(split(sim, sim$Scenario), function(d) {
    data.frame(Scenario = d$Scenario[1],
               microalb_age = round(alp_first_age(d, d$UACR > 30), 1),
               proteinuria_age = round(alp_first_age(d, d$UACR > 300), 1),
               eGFR_lt90_age = round(alp_first_age(d, d$GFR < 90 & d$AGE > 2), 1),
               eskd_age = round(alp_eskd_age(d), 1),
               hearing_loss_age = round(alp_first_age(d, d$PTA > 25), 1),
               lenticonus_age = round(alp_first_age(d, d$LENS > 0.5), 1),
               eGFR_age30 = round(alp_at(d, 30, "GFR"), 1),
               UACR_age15 = round(alp_at(d, 15, "UACR"), 0))
  })) %>% arrange(as.numeric(sub("\\..*", "", Scenario)))
}

## ---------------------------------------------------------------------------
## Virtual EARLY PRO-TECT: children with stage 0 (UACR < 30) or stage I
## (30-300 mg/g) at entry, ramipril 6 mg/m2 vs placebo for 3.5 years.
## Progression = moving up one stage (0 -> I, I -> II (UACR > 300)).
## ---------------------------------------------------------------------------

alp_early_protect <- function(n_per = 120, seed = 2020, years = 3.5, mod = NULL,
                              uacr_cv = 0.5) {
  if (is.null(mod)) mod <- alp_mod()
  set.seed(seed)
  gens <- c("xl_male_trunc", "xl_male_splice", "xl_male_missense", "aras")
  pop <- do.call(rbind, lapply(seq_along(gens), function(i)
    transform(alp_pop(gens[i], n = n_per, seed = seed + i), genotype = gens[i])))
  pop$ID <- seq_len(nrow(pop))
  pop$entry <- runif(nrow(pop), 3, 12)
  idv <- c("ID", "COL", "COCH_K", "ETA_PRO", "ETA_COCH")
  base <- alp_trial(pop[, idv], mod = mod, end_age = 20, delta = 30)
  stage <- function(u) ifelse(u < 30, 0, ifelse(u <= 300, 1, 2))
  ent <- sapply(pop$ID, function(i) alp_at(base[base$ID == i, ], pop$entry[i], "UACR"))
  keep <- pop[stage(ent) < 2, ]
  keep$st0 <- stage(ent[keep$ID])
  ## ramipril titrated to 6 mg/m2 (BSA-scaled 10 mg adult dose, capped)
  ev_df <- do.call(rbind, lapply(seq_len(nrow(keep)), function(j) {
    e <- as.data.frame(alp_dose("ramipril", keep$entry[j], keep$entry[j] + years,
                                bsa_scale = TRUE))
    e$ID <- keep$ID[j]; e }))
  idat <- keep[, idv]
  pl <- as.data.frame(mrgsim(mod, idata = idat, end = 20 * YR, delta = 30, maxsteps = 1e6))
  tr <- as.data.frame(mrgsim(mod, data = ev_df, idata = idat, end = 20 * YR,
                             delta = 30, maxsteps = 1e6))
  ## quarterly spot UACR with day-to-day variability (log-normal CV), progression
  ## = two consecutive visits in a higher stage than at entry
  noise <- matrix(rnorm(nrow(keep) * 15, 0, sqrt(log(1 + uacr_cv^2))), nrow(keep))
  prog <- function(sim) sapply(seq_len(nrow(keep)), function(j) {
    d <- sim[sim$ID == keep$ID[j], ]
    v <- keep$entry[j] + seq(0.25, years, by = 0.25)
    u <- sapply(v, function(a) alp_at(d, a, "UACR")) * exp(noise[j, seq_along(v)])
    up <- stage(u) > keep$st0[j]
    any(head(up, -1) & tail(up, -1)) })
  p0 <- mean(prog(pl)); p1 <- mean(prog(tr))
  list(n = nrow(keep), p_placebo = p0, p_ramipril = p1,
       hr = log(1 - p1) / log(1 - p0))
}

## ---------------------------------------------------------------------------
## Validation suite: every calibration target and held-out check.
## ---------------------------------------------------------------------------

alp_validate <- function(verbose = TRUE) {
  suppressWarnings({
  mod <- alp_mod()
  W <- 7 / YR
  chk <- list()
  add <- function(name, observed, model, lo, hi, source, kind) {
    chk[[length(chk) + 1]] <<- data.frame(check = name, observed = observed,
      model = model, lower = lo, upper = hi, pass = !is.na(model) && model >= lo && model <= hi,
      source = source, kind = kind, stringsAsFactors = FALSE)
  }

  ## ---- structural -----------------------------------------------------------
  h <- alp_run("xl_male_trunc", mod = mod, param = list(COL = 1), end_age = 80, delta = 365)
  drift <- max(abs(c(h$GBM, 1 - h$POD, 1 - h$NEPH, h$FIB, h$TGF - 1, h$UACR - 8)))
  add("Healthy (COL 1): disease states stay at baseline to 80 y (max drift)", 0, drift,
      0, 1e-6, "structural", "structural")
  add("Healthy eGFR at 30 y (mL/min/1.73 m2)", 115, alp_at(h, 30, "GFR"), 100, 125,
      "physiology", "structural")
  t <- alp_run("xl_male_trunc", mod = mod, end_age = 80, delta = 91)
  st <- c("GBM", "MMP", "POD", "NEPH", "ANG", "ET1", "ROS", "TGF", "MIR21", "FIB", "UACR", "GFR", "COCH", "LENS")
  add("All disease states non-negative and bounded (truncating, 80 y)", 1,
      as.numeric(all(t[, st] >= -1e-6) && all(t[, c("GBM", "POD", "NEPH", "FIB", "COCH", "LENS")] <= 1 + 1e-9)),
      1, 1, "structural", "structural")
  ## PK mass balance: ramiprilat AUC x CL = F x dose (adult)
  e <- alp_dose("ramipril", 30, 30 + 1 / YR, age0 = 30, mode = "daily", dose = 10)
  p <- alp_run("xl_male_trunc", events = e, mod = mod, age0 = 30, end_age = 30 + 20 / YR,
               delta = 1 / 96)
  auc <- sum(diff(p$time) * (head(p$C_RAMIPRILAT, -1) + tail(p$C_RAMIPRILAT, -1)) / 2) / 1000
  add("Ramiprilat mass balance AUC*CL/(F*dose)", 1, auc * 220 / (0.44 * 10), 0.98, 1.02,
      "structural", "structural")

  ## ---- PK ----------------------------------------------------------------------
  e <- alp_dose("dapagliflozin", 30, 30 + 1 / YR, age0 = 30, mode = "daily", dose = 10)
  p <- alp_run("xl_male_trunc", events = e, mod = mod, age0 = 30, end_age = 30 + 3, delta = 1 / 96)
  add("Dapagliflozin 10 mg Cmax (ng/mL)", 158, max(p$C_DAPA), 110, 210,
      "Kasichayanula 2014", "fitted")
  p2 <- p[p$time > 0.5 & p$time < 2.5 & p$C_DAPA > 0, ]
  add("Dapagliflozin terminal t1/2 (h)", 12.9,
      -24 * log(2) / coef(lm(log(p2$C_DAPA) ~ p2$time))[2], 10, 16, "Kasichayanula 2014", "fitted")
  e <- alp_dose("ramipril", 30, 30 + 20 / YR, age0 = 30, mode = "daily", dose = 10)
  p <- alp_run("xl_male_trunc", events = e, mod = mod, age0 = 30, end_age = 30 + 20 / YR, delta = 1 / 24)
  tr <- p$ACE_INH[which.min(abs(p$time - 19))]
  add("Ramipril 10 mg/d trough plasma ACE inhibition (%)", 85, tr, 70, 95,
      "ramipril label (assumption)", "fitted")
  e <- alp_dose("sparsentan", 30, 30 + 20 / YR, age0 = 30, mode = "daily", dose = 400)
  p <- alp_run("xl_male_trunc", events = e, mod = mod, age0 = 30, end_age = 30 + 20 / YR, delta = 1 / 24)
  add("Sparsentan 400 mg/d steady-state mean conc (ug/mL)", 3.5,
      mean(p$C_SPARSENTAN[p$time > 15]) / 1000, 2.5, 5, "Wada 2023", "fitted")

  ## ---- natural history: typical patients -------------------------------------
  for (g in list(c("xl_male_trunc", 19.8, 16, 25, "Gross 2002 (19.8 +/- 5.7); Gross 2012 untreated 22"),
                 c("xl_male_splice", 27, 23, 31, "Bekheirnia 2010 (28); Gross 2002 (25.7)"),
                 c("xl_male_missense", 33, 29, 38, "Bekheirnia 2010 (37); Gross 2002 (30.1); Jais 2000 (50 % < 30)"),
                 c("aras", 22.5, 19, 26, "Storey 2013"))) {
    d <- alp_run(g[1], mod = mod, end_age = 80, delta = 60)
    add(sprintf("Typical %s: ESKD age (y)", g[1]), as.numeric(g[2]), alp_eskd_age(d),
        as.numeric(g[3]), as.numeric(g[4]), g[5], "fitted")
  }
  d <- alp_run("xl_male_trunc", mod = mod, end_age = 40, delta = 30)
  add("Typical truncating: overt proteinuria (UACR > 300) age (y)", 11, alp_first_age(d, d$UACR > 300),
      8, 14, "Gross 2012 stage II before ESKD 22; Proesmans 2004 median 10 y at UPCR 1.6", "fitted")
  add("Typical truncating: eGFR still > 90 at age 15", 1, as.numeric(alp_at(d, 15, "GFR") > 90), 1, 1,
      "Jais 2000; Gross 2012", "held-out")

  ## ---- natural history: populations -------------------------------------------
  pstat <- function(g, n = 300) {
    s <- alp_trial(alp_pop(g, n = n), mod = mod, end_age = 85, delta = 91)
    list(ek = alp_event_ages(s, GFR < 15 & AGE > 2), hl = alp_event_ages(s, PTA > 25))
  }
  fr <- function(a, x) mean(!is.na(a) & a < x)
  pt <- pstat("xl_male_trunc"); pm <- pstat("xl_male_missense"); ps <- pstat("xl_male_splice")
  pf <- pstat("xl_female");     pa <- pstat("adas")
  add("XLAS male truncating: P(ESKD < 30 y)", 0.90, fr(pt$ek, 30), 0.80, 0.98, "Jais 2000", "fitted")
  add("XLAS male splice: P(ESKD < 30 y)", 0.70, fr(ps$ek, 30), 0.55, 0.85, "Jais 2000", "fitted")
  add("XLAS male missense: P(ESKD < 30 y)", 0.50, fr(pm$ek, 30), 0.30, 0.65, "Jais 2000", "fitted")
  add("XLAS male truncating: P(hearing loss < 30 y)", 0.90, fr(pt$hl, 30), 0.80, 0.98, "Jais 2000", "fitted")
  add("XLAS male missense: P(hearing loss < 30 y)", 0.60, fr(pm$hl, 30), 0.45, 0.75, "Jais 2000", "fitted")
  add("XLAS female: P(ESKD < 40 y)", 0.12, fr(pf$ek, 40), 0.05, 0.20, "Jais 2003", "fitted")
  add("XLAS female: median kidney survival (y)", 65, alp_km_median(pf$ek, 85), 58, 72, "Yamamura 2017", "fitted")
  add("XLAS female: P(hearing loss < 40 y)", 0.10, fr(pf$hl, 40), 0.04, 0.18, "Jais 2003", "fitted")
  add("ADAS: median kidney survival (y)", 67, alp_km_median(pa$ek, 85), 60, 75,
      "Furlano 2021 (67); Kamiyoshi 2016 (70)", "fitted")
  add("ADAS: hearing loss by 60 y rare (fraction)", 0.05, fr(pa$hl, 60), 0, 0.15,
      "Kamiyoshi 2016; Furlano 2021", "held-out")
  sa <- alp_trial(alp_pop("adas", n = 300), mod = mod, end_age = 85, delta = 365)
  sl <- sapply(split(sa, sa$ID), function(x) alp_slope(x, 30, 60))
  add("ADAS: median eGFR slope 30-60 y (mL/min/1.73 m2/y)", -1.46, median(sl), -2.6, -0.8,
      "Furlano 2021", "held-out")

  ## ---- RAAS blockade --------------------------------------------------------
  d0 <- alp_run("xl_male_trunc", mod = mod, end_age = 75, delta = 30)
  pa_ <- alp_first_age(d0, d0$UACR > 300)
  g90 <- alp_first_age(d0, d0$GFR < 90 & d0$AGE > 5)
  r_p <- alp_run("xl_male_trunc", events = alp_dose("ramipril", pa_, 75, bsa_scale = TRUE),
                 mod = mod, end_age = 75, delta = 30)
  r_g <- alp_run("xl_male_trunc", events = alp_dose("ramipril", g90, 75, bsa_scale = TRUE),
                 mod = mod, end_age = 75, delta = 30)
  r_0 <- alp_run("xl_male_trunc", events = alp_dose("ramipril", 4, 75, bsa_scale = TRUE),
                 mod = mod, end_age = 75, delta = 30)
  add("Untreated (Gross 2012 cohort) ESKD age (y)", 22, alp_eskd_age(d0), 20, 24, "Gross 2012", "fitted")
  add("ACEi from proteinuria: ESKD delay vs untreated (y)", 13, alp_eskd_age(r_p) - alp_eskd_age(d0),
      10, 18, "Gross 2012 sibling pairs (13 y); cohort medians 22 -> 40 y", "fitted")
  add("ACEi from impaired function: ESKD age (y)", 25, alp_eskd_age(r_g), 23, 28, "Gross 2012", "fitted")
  e0 <- alp_eskd_age(r_0); if (is.na(e0)) e0 <- 75
  add("ACEi from microalbuminuria/hematuria: no ESKD within ~20 y follow-up (ESKD age)", 45, e0,
      40, 75, "Gross 2012 (none reached ESKD)", "held-out")
  add("ACEi: UACR change at 1 y from overt proteinuria (%)", -38,
      100 * (alp_at(r_p, pa_ + 1, "UACR") / alp_at(d0, pa_, "UACR") - 1), -50, -25,
      "Proesmans 2004 (UPCR 1.58 -> 0.98)", "fitted")
  add("ACEi: initial eGFR dip (% at 4 wk)", -7,
      100 * (alp_at(r_p, pa_ + 4 * W, "GFR") / alp_at(d0, pa_ + 4 * W, "GFR") - 1), -15, -2,
      "class effect (assumption)", "held-out")
  ep <- alp_early_protect(mod = mod)
  add("EARLY PRO-TECT: hazard ratio for stage progression (ramipril)", 0.51, ep$hr, 0.19, 1.0,
      "Gross 2020 (0.51; Bayesian 0.52, 0.19-1.39)", "held-out")

  ## ---- adult add-on trials (missense male on ACEi from proteinuria) -----------
  g <- "xl_male_missense"
  m0 <- alp_run(g, mod = mod, end_age = 70, delta = 30)
  bg <- alp_dose("ramipril", alp_first_age(m0, m0$UACR > 300), 80, bsa_scale = TRUE)
  mb <- alp_run(g, events = bg, mod = mod, end_age = 70, delta = 30)
  run <- function(ev, end, gg = g, b = bg) alp_run(gg, events = alp_events(b, ev), mod = mod,
                                                   end_age = end, delta = 1)
  ## DAPA-CKD (no diabetes)
  a <- alp_first_age(mb, mb$GFR < 50 & mb$AGE > 10)
  pl <- run(NULL, a + 2.5); dp <- run(alp_dose("dapagliflozin", a, a + 3), a + 2.5)
  add("Dapagliflozin acute eGFR dip vs placebo at wk 2", -2.01,
      (alp_at(dp, a + 2 * W, "GFR") - alp_at(dp, a, "GFR")) - (alp_at(pl, a + 2 * W, "GFR") - alp_at(pl, a, "GFR")),
      -2.66, -1.36, "Heerspink 2021 (no T2D: 2.01, 1.36-2.66)", "fitted")
  add("Dapagliflozin chronic eGFR slope benefit (mL/min/1.73 m2/y)", 1.29,
      alp_slope(dp, a + 2 * W, a + 2.3) - alp_slope(pl, a + 2 * W, a + 2.3), 0.73, 1.85,
      "Heerspink 2021 (no T2D: 1.29, 0.73-1.85)", "fitted")
  ## CARDINAL
  a <- alp_first_age(mb, mb$GFR < 62 & mb$AGE > 10)
  on <- function(x, y) alp_dose("bardoxolone", a + x * W, a + y * W, dose = 20)
  pl <- run(NULL, a + 2.2); bd <- run(alp_events(on(0, 48), on(52, 100)), a + 2.2)
  dd <- function(w) alp_at(bd, a + w * W, "GFR") - alp_at(pl, a + w * W, "GFR")
  add("CARDINAL: eGFR difference on treatment, wk 48", 9.2, dd(48), 5.1, 13.4, "Warady 2022", "fitted")
  add("CARDINAL: eGFR difference on treatment, wk 100", 7.4, dd(100), 3.1, 11.7, "Warady 2022", "fitted")
  add("CARDINAL: eGFR difference 4 wk off drug, wk 52", 5.4, dd(52), 1.8, 9.1, "Warady 2022", "fitted")
  add("CARDINAL: eGFR difference 4 wk off drug, wk 104", 4.4, dd(104), 0.7, 8.1, "Warady 2022", "held-out")
  ## HERA (rapid progressor: truncating male on ACEi)
  t0 <- alp_run("xl_male_trunc", mod = mod, end_age = 60, delta = 30)
  bt <- alp_dose("ramipril", alp_first_age(t0, t0$UACR > 300), 80, bsa_scale = TRUE)
  tb <- alp_run("xl_male_trunc", events = bt, mod = mod, end_age = 60, delta = 30)
  a <- alp_first_age(tb, tb$GFR < 65 & tb$AGE > 10)
  pl <- run(NULL, a + 1.1, "xl_male_trunc", bt)
  ld <- run(alp_dose("lademirsen", a, a + 48 * W), a + 1.1, "xl_male_trunc", bt)
  add("HERA placebo eGFR slope over 48 wk (mL/min/1.73 m2/y)", -5, alp_slope(pl, a, a + 48 * W),
      -10.2, -2, "Gale 2024", "held-out")
  add("HERA lademirsen minus placebo slope (mL/min/1.73 m2/y)", 0,
      alp_slope(ld, a, a + 48 * W) - alp_slope(pl, a, a + 48 * W), -1.5, 1.5, "Gale 2024 (-5 vs -5)", "held-out")
  ## DUPLEX bridging (adult, UACR > 1000, monotherapy)
  a <- alp_first_age(m0, m0$UACR > 1000)
  r2 <- function(ev) alp_run(g, events = ev, mod = mod, end_age = a + 2.3, delta = 1)
  ar <- r2(alp_dose("losartan", a, a + 3)); sp <- r2(alp_dose("sparsentan", a, a + 3))
  u0 <- alp_at(m0, a, "UACR")
  du_a <- 100 * (alp_at(ar, a + 36 * W, "UACR") / u0 - 1)
  du_s <- 100 * (alp_at(sp, a + 36 * W, "UACR") / u0 - 1)
  add("Sparsentan minus ARB UACR change at wk 36 (percentage points)", -18, du_s - du_a, -30, -8,
      "Rheault 2023 / Trachtman 2018 (greater proteinuria reduction)", "held-out")
  add("Sparsentan minus ARB total eGFR slope over 108 wk", 0.3,
      alp_slope(sp, a, a + 108 * W) - alp_slope(ar, a, a + 108 * W), -1.7, 2.4, "Rheault 2023", "held-out")
  ## finerenone (FIDELIO, extrapolated)
  a <- alp_first_age(mb, mb$GFR < 60 & mb$AGE > 10)
  pl <- run(NULL, a + 1.1); fn <- run(alp_dose("finerenone", a, a + 2), a + 1.1)
  add("Finerenone UACR change at 4 mo vs placebo (%)", -31,
      100 * (alp_at(fn, a + 0.33, "UACR") / alp_at(pl, a + 0.33, "UACR") - 1), -40, -20,
      "Bakris 2020 (diabetic CKD; extrapolated)", "fitted")
  })
  res <- do.call(rbind, chk)
  if (verbose) {
    cat(sprintf("%-72s %8s %8s  %s\n", "check", "observed", "model", "pass"))
    for (i in seq_len(nrow(res)))
      cat(sprintf("%-72s %8.3f %8.3f  %s\n", substr(res$check[i], 1, 72), res$observed[i],
                  res$model[i], ifelse(res$pass[i], "PASS", "FAIL")))
    cat(sprintf("\n%d/%d checks pass\n", sum(res$pass), nrow(res)))
  }
  invisible(res)
}

## ---------------------------------------------------------------------------
## Entry point: run the suite and write the artefacts
## ---------------------------------------------------------------------------

main_alp <- function(dir = ".") {
  con <- file(file.path(dir, "alp_validation_output.txt"), open = "wt")
  sink(con, split = TRUE)
  on.exit({ sink(); close(con) }, add = TRUE)
  cat("Alport syndrome QSP model v2.0 - validation run\n")
  cat(format(Sys.time(), "%Y-%m-%d %H:%M %Z"), "|", R.version.string, "| mrgsolve",
      as.character(utils::packageVersion("mrgsolve")), "\n\n")
  res <- alp_validate(verbose = TRUE)
  write.csv(res, file.path(dir, "alp_calibration.csv"), row.names = FALSE)
  sc <- suppressWarnings(alp_run_scenarios(end_age = 60, delta = 91))
  cat("\nScenario outcomes (typical patients; ages in years, NA = not reached by 60)\n")
  print(alp_scenario_summary(sc), row.names = FALSE)
  invisible(list(checks = res, scenarios = sc))
}

## Run with:  Rscript -e 'source("alp_mrgsolve_model.R"); main_alp(".")'
if (identical(Sys.getenv("ALP_MAIN"), "1")) main_alp(".")
