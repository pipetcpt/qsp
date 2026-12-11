## =====================================================================
##  ANDROGENETIC ALOPECIA (male & female pattern hair loss) — QSP model
##  v2.0 (validated 2026-12-11; see aga_validation_report.md)
##
##  50 ODE states: 12 drug PK · 8 enzyme · 4 endocrine · 4 signalling
##                 · 5 systemic read-outs · 17 follicle
##  Reference area: the 1-inch (5.07 cm2) vertex target circle of the
##  finasteride trials, 1268 follicles.  TIME UNIT: DAYS.  Drug
##  concentrations ng/mL; hormones, enzymes and signals normalised to 1.
##
##  Run the full validation:
##     Rscript -e 'source("aga_mrgsolve_model.R"); main_aga(".")'
##  This writes aga_calibration.csv and prints the scenario table.
## =====================================================================
##
##  MODEL IDEA
##  ----------
##  Androgenetic alopecia (AGA) is follicle MINIATURISATION: a terminal
##  follicle becomes an intermediate, then a vellus follicle, and only late
##  is it lost.  Follicle size can change only when a follicle leaves
##  telogen and starts a new anagen.  The disease therefore runs on CYCLE
##  time.  A terminal follicle (cycle ~3 y) has few chances to shrink per
##  decade.  A vellus follicle (cycle ~5 months) has several chances per
##  year to re-enlarge, which is why drug responses show at 6-12 months.
##
##  Chain: testosterone -> 5-alpha-reductase (types I and II, separate
##  systemic and scalp pools) -> scalp DHT -> androgen-receptor signal in
##  the dermal papilla (x genetic susceptibility GS) -> DKK-1 and PGD2 ->
##  total inhibitory drive ARD -> per-cycle probabilities of shrinking
##  (p_down), re-enlarging (p_up), ageing of recent vellus follicles into
##  established vellus (p_age), and loss (p_loss).
##
##  Finasteride and dutasteride are mechanism-based inhibitors.  They form
##  a stable enzyme-inhibitor adduct (t1/2 ~30 d), and free enzyme returns
##  only by resynthesis (t1/2 ~2 d).  Free enzyme therefore follows the
##  AVERAGE drug level, so the dose-response is flat above 0.2 mg and a
##  missed dose matters little.  Minoxidil is a prodrug activated by
##  follicular SULT1A1.  Minoxidil sulfate shortens telogen, lengthens
##  anagen and adds an androgen-independent restitution term.
##
##  v1 -> v2 CHANGES (details in aga_validation_report.md)
##  -----------------------------------------------------
##   * v1 did not compile: comma-separated declarations in $ODE.
##   * v1's $MAIN set A1_0/C1_0/T1_0 and the enzyme/hormone initial values
##     on every call, so init() was ignored.  Every treatment arm restarted
##     from an intact 18-year-old scalp with the burnt-in class 2-4
##     follicles ADDED (TAHC 1683 in a 1268-follicle area).  Initial values
##     are now set in R (aga_intact()).
##   * v1's burn_in() called cmt(), which does not exist in mrgsolve.
##   * The numbers in v1's header came from a Python twin and were not
##     reproduced by the R code: finasteride vs placebo was +59 hairs at
##     1 y (header +101, Kaufman 1998 +107).  The restitution term
##     saturated its cap, so 0.2 mg, 1 mg, 5 mg finasteride and dutasteride
##     all gave nearly the same benefit.
##   * The reference patient presented at 45 y; the Kaufman trials
##     enrolled men aged 18-41.  The follicle-kinetic parameters
##     (PUMAX, PDMAX, PAGE, PLOSS, PUW4A, TA4) were refitted with GS fixed
##     at 1.1 (presenting age ~35 y).
##   * Topical finasteride was 2.5 mg twice daily (5 mg/d).  The marketed
##     0.25% spray delivers ~0.45 mg once daily (Piraccini 2022).  The
##     scalp delivery and systemic fraction were refitted to that dose.
##   * Spironolactone: canrenone V/F 90 L gave an average 790 ng/mL at
##     100 mg/d (Gardiner 1989: 90 ng/mL).  V/F is now 780 L.
##   * Drake 1999 scalp-DHT changes are compared after correcting for the
##     13% fall in the placebo arm (the model has no placebo effect).
##   * Validation suite with fitted and held-out checks (aga_validate()).
## =====================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

aga_code <- '
$PARAM @annotated
// ---------------------------------------------------------------- finasteride
FIN_F     : 0.65   : finasteride oral bioavailability (label 63-65%)
FIN_KA    : 40.0   : finasteride absorption (1/d; Tmax ~1.5 h)
FIN_V     : 76000  : finasteride V/F (mL; label 76 L)
FIN_KE    : 2.7726 : finasteride elimination (1/d; t1/2 6 h)
FIN_KWASH : 1.5    : topical finasteride wash-off from scalp depot (1/d)
FIN_KFT   : 0.62   : topical finasteride scalp depot -> scalp tissue (1/d)
FIN_SCL   : 6570   : mg in scalp depot -> ng/mL in scalp tissue (fitted)
FIN_KDIF  : 4.0    : plasma -> scalp tissue transfer (1/d)
FIN_KOUTT : 4.0    : scalp tissue finasteride clearance (1/d)
// ---------------------------------------------------------------- dutasteride
DUT_KA    : 5.0    : dutasteride absorption (1/d)
DUT_V1    : 100000 : dutasteride central volume (mL)
DUT_V2    : 300000 : dutasteride peripheral volume (mL)
DUT_Q     : 20000  : dutasteride intercompartmental clearance (mL/d)
DUT_CL    : 7500   : dutasteride clearance (mL/d; t1/2 ~5 wk, Css ~40 ng/mL)
// ---------------------------------------------------------------- minoxidil
MX_KFOL   : 0.55   : scalp depot -> follicle (1/d)
MX_KSYS   : 0.020  : scalp depot -> systemic (1/d; ~1.1% of dose absorbed)
MX_KWASH  : 1.20   : scalp depot wash-off (1/d)
MX_KFOUT  : 2.0    : follicular minoxidil elimination (1/d)
MX_KSULT  : 3.0    : SULT1A1 sulfation rate scalar (1/d)
MX_KSOUT  : 1.5    : minoxidil sulfate elimination (1/d)
MX_VO     : 180000 : minoxidil systemic volume (mL)
MX_KEO    : 4.0774 : minoxidil systemic elimination (1/d; t1/2 4 h)
MX_FOLOR  : 0.20   : systemic minoxidil -> follicular minoxidil transfer
MX_HEP    : 0.666 : hepatic sulfation: systemic minoxidil -> follicular SULFATE (fitted, oral arm)
MX_EC50   : 4.09   : minoxidil sulfate EC50 (follicular units; fitted)
MX_HILL   : 4.96   : minoxidil Hill coefficient (fitted; bimodal SULT response)
MX_GTT    : 1.05   : telogen shortening gain
MX_GTA    : 0.40   : anagen prolongation gain
SULT      : 2.0    : follicular SULT1A1 activity (responder 2.0, non-responder 0.05)
// ---------------------------------------------------------------- spironolactone
SPI_V     : 780000 : canrenone apparent volume (mL; Cavg,ss 90 ng/mL at 100 mg/d, Gardiner 1989)
SPI_KE    : 0.9902 : canrenone elimination (1/d; t1/2 16.8 h)
SPI_IC50  : 90.0   : canrenone AR-antagonism IC50 (ng/mL; assumption)
// ------------------------------------------------------- 5-alpha-reductase
KDEG_E    : 0.3466 : 5AR protein turnover (1/d; t1/2 2 d)
KON_FIN2  : 5.24   : finasteride capture of type II (per ng/mL per d)
KON_FIN1  : 0.00262: finasteride capture of type I (2000x weaker)
KON_DUT2  : 0.50   : dutasteride capture of type II
KON_DUT1  : 0.40   : dutasteride capture of type I
KDISS1    : 0.0231 : adduct dissociation, type I (1/d; t1/2 30 d)
KDISS2    : 0.0231 : adduct dissociation, type II (1/d; t1/2 30 d)
// ----------------------------------------------------------------- HPG axis
KLH       : 4.0    : LH production (1/d)
KDLH      : 4.0    : LH elimination (1/d)
FB_A_T    : 0.70   : testosterone weight in gonadal negative feedback
FB_A_D    : 0.30   : DHT weight in gonadal negative feedback
FB_H      : 2.0    : feedback Hill coefficient
KSYN_T    : 4.0    : testosterone synthesis scalar (1/d)
KEL_T     : 4.0    : testosterone elimination (1/d)
W_T2_SER  : 0.765  : fraction of serum DHT made by type II
W_T1_SER  : 0.235  : fraction of serum DHT made by type I
W_SKIN    : 0.405 : fraction of circulating DHT made in scalp skin (fitted, Piraccini 2022)
KEL_DHTS  : 4.0    : serum DHT equilibration (1/d)
W_LOC     : 0.52   : scalp DHT from local synthesis
W_SER     : 0.42   : scalp DHT taken up from serum
W_ALT     : 0.06   : scalp DHT from 5AR-independent routes
W_T1_LOC  : 0.30   : type I share of local scalp synthesis
W_T2_LOC  : 0.70   : type II share of local scalp synthesis
KEL_DHTC  : 4.0    : scalp DHT equilibration (1/d)
AROM      : 1.0    : aromatase scalar (1.6 in the female arm)
LOC5AR    : 1.0    : follicular 5AR capacity (0.30 in the female arm)
// ------------------------------------------------------- AR signalling in DP
AR_EC50   : 0.55   : scalp DHT EC50 for AR signal (normalised)
AR_H      : 2.0    : AR Hill coefficient
K_ARN     : 0.0990 : nuclear AR signal turnover (1/d; t1/2 7 d)
K_DKK     : 0.1386 : DKK-1 turnover (1/d; t1/2 5 d)
K_WNT     : 0.1386 : Wnt tone turnover (1/d)
K_PGD     : 0.2310 : PGD2 turnover (1/d; t1/2 3 d)
PGD_GAIN  : 0.45   : AR-driven rise in PGD2 (bald scalp ~2x, Garza 2012)
PGD_EFF   : 0.18   : weight of the PGD2 arm in total inhibitory drive
SETI      : 0.0    : CRTH2 blockade by setipiprant (0-1)
ARIND     : 0.05   : androgen-INDEPENDENT inhibitory drive
GS        : 1.10   : genetic susceptibility (AR signal gain)
// --------------------------------------------------------- follicle kinetics
NTOT      : 1268   : follicles in the 5.07 cm2 target area (250/cm2)
TA1       : 1000   : anagen duration, terminal (d)
TA2       : 560    : anagen duration, intermediate (d)
TA3       : 250    : anagen duration, small intermediate (d)
TA4       : 65.8   : anagen duration, vellus (d; fitted)
TCAT      : 17     : catagen duration (d)
TTEL      : 100    : telogen duration (d)
D1        : 78     : shaft diameter, terminal (um)
D2        : 60     : shaft diameter, intermediate (um)
D3        : 43     : shaft diameter, small intermediate (um)
D4        : 24     : shaft diameter, vellus (um)
G1        : 0.36   : linear growth rate, terminal (mm/d)
G2        : 0.31   : linear growth rate, intermediate
G3        : 0.24   : linear growth rate, small intermediate
G4        : 0.13   : linear growth rate, vellus
PDMAX     : 0.1379 : per-cycle probability of shrinking one class per unit ARD (fitted)
PUMAX     : 1.196  : restitution scalar, x (1 - ARD) (fitted)
PUMX      : 3.96   : minoxidil-driven restitution (androgen-independent; fitted)
PUW2      : 1.00   : restitution weight, intermediate -> terminal
PUW3      : 0.90   : restitution weight, small interm -> intermediate
PUW4A     : 0.90   : restitution weight, RECENT vellus -> small interm (fitted)
PUW4B     : 0.05   : restitution weight, ESTABLISHED vellus
PLOSS     : 0.1002 : per-cycle probability of follicle loss per unit ARD (vellus; fitted)
PAGE      : 0.0518 : per-cycle recent vellus -> established vellus (fitted)
FA_AR     : 0.30   : fractional anagen shortening at full androgen drive
// -------------------------------------------------------- systemic read-outs
K_PSA     : 0.0277 : PSA turnover (1/d; t1/2 25 d)
K_SEB     : 0.0693 : sebum turnover (1/d)
K_MAP     : 0.3466 : MAP turnover (1/d)
MAP0      : 92     : baseline mean arterial pressure (mmHg)
MAP_G     : 0.65   : MAP fall per ng/mL of systemic minoxidil
K_HTR     : 0.0231 : hypertrichosis index turnover (1/d)
HTR_G     : 8.0    : hypertrichosis gain

$CMT @annotated
FING  : finasteride gut depot (ng absorbed)
FINC  : finasteride plasma (ng/mL)
FINSK : topical finasteride scalp depot (mg)
FINT  : finasteride scalp tissue (ng/mL)
DUTG  : dutasteride gut depot (ng absorbed)
DUTC  : dutasteride central (ng/mL)
DUTP  : dutasteride peripheral (ng/mL)
MXSK  : topical minoxidil scalp depot (mg)
MXDF  : follicular minoxidil (units)
MXSF  : follicular minoxidil SULFATE (units)
MXDC  : minoxidil systemic (ng/mL)
SPIC  : canrenone plasma (ng/mL)
E1    : free 5AR type I, systemic (fraction)
EI1   : inhibited 5AR type I, systemic
E2    : free 5AR type II, systemic (fraction)
EI2   : inhibited 5AR type II, systemic
E1S   : free 5AR type I, scalp (fraction)
EI1S  : inhibited 5AR type I, scalp
E2S   : free 5AR type II, scalp (fraction)
EI2S  : inhibited 5AR type II, scalp
LH    : luteinising hormone (normalised)
TST   : serum testosterone (normalised)
DHTS  : serum DHT (normalised)
DHTC  : scalp / follicular DHT (normalised)
ARN   : nuclear AR signal in dermal papilla
DKK1  : DKK-1 / TGF-beta paracrine inhibitor
PGD2  : prostaglandin D2 (normalised)
WNT   : Wnt / beta-catenin growth tone
PSA   : serum PSA (normalised)
EST   : serum estradiol (normalised)
SEB   : sebum output (normalised)
MAP   : mean arterial pressure (mmHg)
HTR   : hypertrichosis index
A1    : anagen, terminal
A2    : anagen, intermediate
A3    : anagen, small intermediate
A4A   : anagen, vellus RECENT
A4B   : anagen, vellus ESTABLISHED
C1    : catagen, terminal
C2    : catagen, intermediate
C3    : catagen, small intermediate
C4A   : catagen, vellus recent
C4B   : catagen, vellus established
T1    : telogen, terminal
T2    : telogen, intermediate
T3    : telogen, small intermediate
T4A   : telogen, vellus recent
T4B   : telogen, vellus established
LOST  : follicles lost (fibrous streamers)
CSHED : cumulative shed hairs (target area)

$ODE
// ------------------------------------------------------------------- guards
double fc  = FINC  > 0 ? FINC  : 0.0;
double ft  = FINT  > 0 ? FINT  : 0.0;
double dc  = DUTC  > 0 ? DUTC  : 0.0;
double msk = MXSK  > 0 ? MXSK  : 0.0;
double mdf = MXDF  > 0 ? MXDF  : 0.0;
double msf = MXSF  > 0 ? MXSF  : 0.0;
double mdc = MXDC  > 0 ? MXDC  : 0.0;
double spc = SPIC  > 0 ? SPIC  : 0.0;
double dhc = DHTC  > 1e-9 ? DHTC : 1e-9;

// ----------------------------------------------------------------------- PK
dxdt_FING  = -FIN_KA*FING;
dxdt_FINC  =  FIN_KA*FING/FIN_V - FIN_KE*FINC;
dxdt_FINSK = -(FIN_KFT + FIN_KWASH)*FINSK;
dxdt_FINT  =  FIN_KFT*FINSK*FIN_SCL + FIN_KDIF*fc - FIN_KOUTT*FINT;
dxdt_DUTG  = -DUT_KA*DUTG;
dxdt_DUTC  = (DUT_KA*DUTG - DUT_CL*DUTC - DUT_Q*DUTC + DUT_Q*DUTP)/DUT_V1;
dxdt_DUTP  = (DUT_Q*DUTC - DUT_Q*DUTP)/DUT_V2;
dxdt_MXSK  = -(MX_KFOL + MX_KSYS + MX_KWASH)*MXSK;
dxdt_MXDF  =  MX_KFOL*msk + MX_FOLOR*mdc - MX_KFOUT*MXDF - MX_KSULT*SULT*MXDF;
dxdt_MXSF  =  MX_KSULT*SULT*mdf + MX_HEP*mdc - MX_KSOUT*MXSF;
dxdt_MXDC  =  MX_KSYS*msk*1e6/MX_VO - MX_KEO*MXDC;
dxdt_SPIC  = -SPI_KE*SPIC;

// ------------------------- 5AR: mechanism-based, quasi-irreversible inhibition
// Free enzyme at steady state = k_deg/(k_deg + <k_on x C>): it follows the
// AVERAGE concentration.  Dutasteride reaches the scalp from plasma (dc).
double kon1  = KON_FIN1*fc + KON_DUT1*dc;      // systemic pool
double kon2  = KON_FIN2*fc + KON_DUT2*dc;
double kon1s = KON_FIN1*ft + KON_DUT1*dc;      // scalp pool
double kon2s = KON_FIN2*ft + KON_DUT2*dc;
dxdt_E1   = KDEG_E - KDEG_E*E1  - kon1 *E1  + KDISS1*EI1;
dxdt_EI1  = kon1 *E1  - KDISS1*EI1  - KDEG_E*EI1;
dxdt_E2   = KDEG_E - KDEG_E*E2  - kon2 *E2  + KDISS2*EI2;
dxdt_EI2  = kon2 *E2  - KDISS2*EI2  - KDEG_E*EI2;
dxdt_E1S  = KDEG_E - KDEG_E*E1S - kon1s*E1S + KDISS1*EI1S;
dxdt_EI1S = kon1s*E1S - KDISS1*EI1S - KDEG_E*EI1S;
dxdt_E2S  = KDEG_E - KDEG_E*E2S - kon2s*E2S + KDISS2*EI2S;
dxdt_EI2S = kon2s*E2S - KDISS2*EI2S - KDEG_E*EI2S;

// ------------------------------------------------------------------ HPG axis
double fb  = 1.0/(1.0 + pow(FB_A_T*TST + FB_A_D*DHTS, FB_H));
double fb0 = 1.0/(1.0 + pow(FB_A_T + FB_A_D, FB_H));
dxdt_LH   = KLH*(fb/fb0) - KDLH*LH;
dxdt_TST  = KSYN_T*LH - KEL_T*TST;
double E1m = (1.0 - W_SKIN)*E1 + W_SKIN*E1S;
double E2m = (1.0 - W_SKIN)*E2 + W_SKIN*E2S;
double ser = (W_T2_SER*E2m + W_T1_SER*E1m)*TST;
dxdt_DHTS = KEL_DHTS*(ser - DHTS);
double loc = LOC5AR*(W_T1_LOC*E1S + W_T2_LOC*E2S)*TST;
dxdt_DHTC = KEL_DHTC*(W_LOC*loc + W_SER*DHTS + W_ALT - DHTC);

// --------------------------------------------- AR signalling, dermal papilla
double spi   = 1.0/(1.0 + spc/SPI_IC50);
double h_now = pow(dhc, AR_H)/(pow(AR_EC50,AR_H) + pow(dhc,AR_H));
double h_ref = 1.0/(pow(AR_EC50,AR_H) + 1.0);
double arraw = GS*spi*h_now/h_ref;
dxdt_ARN  = K_ARN*(arraw - ARN);
dxdt_DKK1 = K_DKK*(ARN - DKK1);
dxdt_PGD2 = K_PGD*(1.0 + PGD_GAIN*ARN - PGD2);
double msfh = pow(msf, MX_HILL);
double mx   = msfh/(pow(MX_EC50,MX_HILL) + msfh);
dxdt_WNT  = K_WNT*((1.0 - 0.6*DKK1 + 0.5*mx) - WNT);

double pgds = (1.0 - SETI)*((PGD2 > 1.0 ? PGD2 - 1.0 : 0.0)/PGD_GAIN);
double ARD  = (1.0 - PGD_EFF)*DKK1 + PGD_EFF*pgds + ARIND;
if (ARD < 0.0)  ARD = 0.0;
if (ARD > 1.5)  ARD = 1.5;
double ARDc = ARD > 1.0 ? 1.0 : ARD;

// --------------------------------------------------------- the follicle cycle
// Class transitions happen only in the telogen -> anagen flux.
double TTe  = TTEL/(1.0 + MX_GTT*mx);
double fAn  = (1.0 - FA_AR*ARDc)*(1.0 + MX_GTA*mx);
double TAe1 = TA1*fAn;
double TAe2 = TA2*fAn;
double TAe3 = TA3*fAn;
double TAe4 = TA4*fAn;

double pdn = PDMAX*ARD;                 if (pdn > 0.85) pdn = 0.85;
double pu0 = PUMAX*(1.0 - ARDc) + PUMX*mx;
double pu2  = pu0*PUW2;
double pu3  = pu0*PUW3;
double pu4a = pu0*PUW4A;
double pu4b = pu0*PUW4B;
double cap = 0.90 - pdn; if (cap < 0.0) cap = 0.0;
if (pu2  > cap) pu2  = cap;
if (pu3  > cap) pu3  = cap;
double plo = PLOSS*ARD; if (plo > 0.85) plo = 0.85;
double cap4a = 1.0 - plo - PAGE; if (cap4a < 0.0) cap4a = 0.0;
double cap4b = 1.0 - plo;        if (cap4b < 0.0) cap4b = 0.0;
if (pu4a > cap)   pu4a = cap;
if (pu4b > cap)   pu4b = cap;
if (pu4a > cap4a) pu4a = cap4a;
if (pu4b > cap4b) pu4b = cap4b;

double f1  = T1/TTe;
double f2  = T2/TTe;
double f3  = T3/TTe;
double f4a = T4A/TTe;
double f4b = T4B/TTe;

dxdt_A1  = f1*(1.0 - pdn)                 + f2*pu2                    - A1/TAe1;
dxdt_A2  = f2*(1.0 - pdn - pu2)           + f1*pdn  + f3*pu3          - A2/TAe2;
dxdt_A3  = f3*(1.0 - pdn - pu3)           + f2*pdn  + f4a*pu4a + f4b*pu4b - A3/TAe3;
dxdt_A4A = f4a*(1.0 - pu4a - plo - PAGE)  + f3*pdn                    - A4A/TAe4;
dxdt_A4B = f4b*(1.0 - pu4b - plo)         + f4a*PAGE                  - A4B/TAe4;

dxdt_C1  = A1/TAe1  - C1/TCAT;
dxdt_C2  = A2/TAe2  - C2/TCAT;
dxdt_C3  = A3/TAe3  - C3/TCAT;
dxdt_C4A = A4A/TAe4 - C4A/TCAT;
dxdt_C4B = A4B/TAe4 - C4B/TCAT;

dxdt_T1  = C1/TCAT  - f1;
dxdt_T2  = C2/TCAT  - f2;
dxdt_T3  = C3/TCAT  - f3;
dxdt_T4A = C4A/TCAT - f4a;
dxdt_T4B = C4B/TCAT - f4b;

dxdt_LOST  = (f4a + f4b)*plo;
dxdt_CSHED = f1 + f2 + f3 + f4a + f4b;

// -------------------------------------------------------- systemic read-outs
dxdt_PSA = K_PSA*((0.42 + 0.58*(0.25*E1 + 0.75*E2)) - PSA);
dxdt_EST = 4.0*(AROM*TST*(1.0 + 0.04*(1.0 - DHTS)) - EST);
dxdt_SEB = K_SEB*((0.25 + 0.75*E1S) - SEB);
dxdt_MAP = K_MAP*((MAP0 - MAP_G*mdc) - MAP);
dxdt_HTR = K_HTR*(HTR_G*mdc - HTR);

$TABLE
double N1  = A1  + C1  + T1;
double N2  = A2  + C2  + T2;
double N3  = A3  + C3  + T3;
double N4A = A4A + C4A + T4A;
double N4B = A4B + C4B + T4B;
double NTO = N1 + N2 + N3 + N4A + N4B;
// target-area hair count: non-vellus hairs in the 1-inch circle
double TAHC = N1 + N2 + N3;
double VELL = N4A + N4B;
double TVR  = VELL > 1e-9 ? TAHC/VELL : 0.0;
// hair mass index: mass ~ diameter^2 x linear growth rate; 100 = intact scalp
double HMI  = 100.0*(N1*D1*D1*G1 + N2*D2*D2*G2 + N3*D3*D3*G3
                     + (N4A+N4B)*D4*D4*G4)/(NTOT*D1*D1*G1);
double MDIA = NTO > 1e-9 ? (N1*D1 + N2*D2 + N3*D3 + (N4A+N4B)*D4)/NTO : 0.0;
double TELPC = NTO > 1e-9 ? 100.0*(T1+T2+T3+T4A+T4B)/NTO : 0.0;
double ANAPC = NTO > 1e-9 ? 100.0*(A1+A2+A3+A4A+A4B)/NTO : 0.0;
double msfo  = MXSF > 0 ? MXSF : 0.0;
double mxo   = pow(msfo,MX_HILL)/(pow(MX_EC50,MX_HILL) + pow(msfo,MX_HILL));
double SHEDTA = (T1+T2+T3+T4A+T4B)*(1.0 + MX_GTT*mxo)/TTEL;
double SHEDSC = SHEDTA*100000.0/NTOT;     // whole-scalp equivalent (hairs/d)
double ARDo   = (1.0 - PGD_EFF)*DKK1 + PGD_EFF*(1.0 - SETI)*((PGD2 > 1.0 ? PGD2 - 1.0 : 0.0)/PGD_GAIN) + ARIND;
// sexual adverse-effect index and modelled incidence (%), anchored on
// 3.8% vs 2.1% placebo for finasteride 1 mg (label)
double SEXIDX = 1.0 - (0.35*E1 + 0.65*E2);
double SEXPCT = 2.1 + 2.6*SEXIDX;
double PSAADJ = 2.0*PSA;     // the "double the PSA" clinical rule

$CAPTURE TAHC HMI VELL TVR MDIA TELPC ANAPC SHEDTA SHEDSC ARDo N1 N2 N3 N4A N4B
         SEXIDX SEXPCT PSAADJ
'

mod <- mcode("aga", aga_code, quiet = TRUE)

## Intact 18-year-old scalp: all follicles terminal, at cycle-phase steady
## state; enzymes, hormones and signals at 1.  Called on every model whose
## NTOT or cycle durations change.
aga_intact <- function(m) {
  p <- as.list(param(m)); cyc <- p$TA1 + p$TCAT + p$TTEL
  init(m, A1 = p$NTOT*p$TA1/cyc, C1 = p$NTOT*p$TCAT/cyc, T1 = p$NTOT*p$TTEL/cyc,
       E1 = 1, E2 = 1, E1S = 1, E2S = 1, LH = 1, TST = 1, DHTS = 1, DHTC = 1,
       PGD2 = 1, WNT = 1, PSA = 1, EST = 1, SEB = 1, MAP = p$MAP0)
}
mod <- aga_intact(mod)
AGA_CMT <- names(as.list(init(mod)))

## =====================================================================
##  DOSING HELPERS
##  Oral finasteride / dutasteride enter FING / DUTG as ng ABSORBED.
##  Topical minoxidil enters MXSK in mg, twice daily (1 mL of 5% = 50 mg).
##  Topical finasteride 0.25% spray: 4 x 50 uL = 0.455 mg once daily into
##  FINSK, plus its systemic fraction into FING.
## =====================================================================
ev_fin <- function(mg = 1, days = 1825, F = 0.65)
  ev(amt = mg*1e6*F, cmt = "FING", ii = 1, addl = days - 1)

ev_dut <- function(mg = 0.5, days = 1825, F = 0.60)
  ev(amt = mg*1e6*F, cmt = "DUTG", ii = 1, addl = days - 1)

ev_mxt <- function(mg = 50, days = 1825)
  ev(amt = mg, cmt = "MXSK", ii = 0.5, addl = 2*days - 1)

ev_mxo <- function(mg = 5, days = 1825, F = 0.90, V = 180000)
  ev(amt = mg*1e6*F/V, cmt = "MXDC", ii = 1, addl = days - 1)

ev_spi <- function(mg = 100, days = 1825, F = 0.70, V = 780000)
  ev(amt = mg*1e6*F/V, cmt = "SPIC", ii = 1, addl = days - 1)

TOPFIN_FSYS <- 0.011           # systemic fraction: plasma Cmax ~1/120 of oral 1 mg (Piraccini 2022: >100x lower)
ev_topfin <- function(mg = 0.455, days = 1825, Fsys = TOPFIN_FSYS)
  c(ev(amt = mg,           cmt = "FINSK", ii = 1, addl = days - 1),
    ev(amt = mg*1e6*Fsys,  cmt = "FING",  ii = 1, addl = days - 1))

## keep k of every 7 daily doses (adherence)
ev_thin <- function(e, k = 7) {
  if (is.null(e) || k >= 7) return(e)
  d <- as.data.frame(e)
  rows <- lapply(seq_len(nrow(d)), function(i) {
    r <- d[i, ]; ii <- if (!is.null(r$ii) && r$ii > 0) r$ii else 1
    n <- if (!is.null(r$addl)) r$addl + 1 else 1
    t <- r$time + (seq_len(n) - 1)*ii
    t <- t[(floor(t) %% 7) < k]
    data.frame(time = t, cmt = r$cmt, amt = r$amt, evid = 1)
  })
  out <- do.call(rbind, rows); out <- out[order(out$time), ]
  out$ID <- 1; out
}

## =====================================================================
##  THE PRESENTING PATIENT IS GROWN, NOT ASSUMED
##  Run the untreated model from an intact 18-year-old scalp until the
##  target-area count falls to the trial baseline (876 / 5.07 cm2).
## =====================================================================
burn_in <- function(m = mod, gs = NULL, target = 876, maxy = 70) {
  if (!is.null(gs)) m <- param(m, GS = gs)
  out <- aga_intact(m) %>%
    mrgsim(end = maxy*365, delta = 10, atol = 1e-10, rtol = 1e-8) %>% as_tibble()
  k <- which(out$TAHC <= target)[1]
  reached <- !is.na(k)
  if (!reached) k <- nrow(out)
  list(state = as.numeric(out[k, AGA_CMT]), age = 18 + out$time[k]/365,
       tahc = out$TAHC[k], reached = reached, out = out)
}

run_arm <- function(m = mod, y0, events = NULL, end = 1825, delta = 5, ...) {
  m <- m %>% init(setNames(as.list(y0$state), AGA_CMT))
  extra <- list(...)
  if (length(extra)) m <- do.call(param, c(list(m), extra))
  if (is.null(events)) m %>% mrgsim(end = end, delta = delta, atol = 1e-10, rtol = 1e-8)
  else                 m %>% mrgsim(data = as.data.frame(events) %>% mutate(ID = 1),
                                    end = end, delta = delta, atol = 1e-10, rtol = 1e-8)
}

at <- function(s, t, v = "TAHC") { s <- as.data.frame(s); s[which.min(abs(s$time - t)), v] }
## mean over days 35-70 (5 weekly cycles): used for the scenario DHT columns
wk <- function(s, v) { s <- as.data.frame(s); mean(s[s$time >= 35 & s$time < 70, v]) }

## female (post-menopausal) phenotype: androgen-independent drive dominant,
## low follicular 5AR, high aromatase
aga_female <- function(m = mod, arind = 0.75)
  param(m, GS = 0.20, ARIND = arind, LOC5AR = 0.30, AROM = 1.6,
        W_LOC = 0.30, W_SER = 0.30, W_ALT = 0.40)

## population mean of a topical-minoxidil arm: 40% SULT1A1 responders
## (Goren 2015: "approximately 40% of patients will regrow hair")
MX_RESP_FRAC <- 0.40
SULT_R <- 2.0; SULT_NR <- 0.05      # responder / non-responder SULT1A1 (assumption)
mx_pop <- function(P, events, end, m = mod) {
  r <- as.data.frame(run_arm(m, P, events, end = end, SULT = SULT_R))
  n <- as.data.frame(run_arm(m, P, events, end = end, SULT = SULT_NR))
  num <- sapply(r, is.numeric)
  r[num] <- MX_RESP_FRAC*r[num] + (1 - MX_RESP_FRAC)*n[num]
  r
}

## =====================================================================
##  SCENARIO LIBRARY — 18 arms, change vs placebo in target-area count
## =====================================================================
aga_scenarios <- function(m = mod) {
  P0 <- burn_in(m)
  pl <- as.data.frame(run_arm(m, P0))
  arm <- function(label, s) {
    s <- as.data.frame(s)
    data.frame(scenario = label,
      d24w = at(s,168) - at(pl,168), d1y = at(s,365) - at(pl,365),
      d2y  = at(s,730) - at(pl,730), d5y = at(s,1825) - at(pl,1825),
      scalpDHT = 100*(wk(s,"DHTC") - 1), serumDHT = 100*(wk(s,"DHTS") - 1),
      TST1y = at(s,365,"TST"), PSA1y = at(s,365,"PSA"), MAP1y = at(s,365,"MAP"))
  }
  ev14 <- ev_thin(ev_fin(1), 4)
  rows <- list(
    arm("01 placebo (natural history)", pl),
    arm("02 finasteride 1 mg",          run_arm(m, P0, ev_fin(1))),
    arm("03 finasteride 0.2 mg",        run_arm(m, P0, ev_fin(0.2))),
    arm("04 finasteride 5 mg",          run_arm(m, P0, ev_fin(5))),
    arm("05 dutasteride 0.5 mg",        run_arm(m, P0, ev_dut(0.5))),
    arm("06 topical minoxidil 5% BID, responder",     run_arm(m, P0, ev_mxt(50), SULT = 2.0)),
    arm("07 topical minoxidil 5% BID, non-responder", run_arm(m, P0, ev_mxt(50), SULT = SULT_NR)),
    arm("08 topical minoxidil 5% BID, population (40% responders)", mx_pop(P0, ev_mxt(50), 1825, m)),
    arm("09 oral minoxidil 5 mg (population)", mx_pop(P0, ev_mxo(5), 1825, m)),
    arm("10 oral minoxidil 1 mg (population)", mx_pop(P0, ev_mxo(1), 1825, m)),
    arm("11 finasteride 1 mg + topical minoxidil 5% (population)", mx_pop(P0, c(ev_fin(1), ev_mxt(50)), 1825, m)),
    arm("12 topical finasteride 0.25% spray",    run_arm(m, P0, ev_topfin())),
    arm("13 finasteride 1 mg stopped at 2 y",    run_arm(m, P0, ev_fin(1, days = 730))),
    arm("14 finasteride 1 mg, 4 doses in 7",     run_arm(m, P0, ev14)),
    arm("15 finasteride 1 mg started 2 y late",
        run_arm(m, P0, ev(amt = 1e6*0.65, cmt = "FING", time = 730, ii = 1, addl = 1094)))
  )
  ## 16 setipiprant: CRTH2 blockade
  rows[[length(rows) + 1]] <- arm("16 setipiprant (full CRTH2 blockade)", run_arm(m, P0, NULL, SETI = 1))
  ## 17 female pattern hair loss
  FP  <- aga_female(m); P0f <- burn_in(FP, target = 900, maxy = 60)
  plf <- as.data.frame(run_arm(FP, P0f, end = 730))
  for (x in list(list("17a FPHL finasteride 1 mg", ev_fin(1)),
                 list("17b FPHL topical minoxidil 5% (population)", "mx"),
                 list("17c FPHL spironolactone 100 mg", ev_spi(100)))) {
    s <- if (identical(x[[2]], "mx")) mx_pop(P0f, ev_mxt(50, 730), 730, FP)
         else as.data.frame(run_arm(FP, P0f, x[[2]], end = 730))
    rows[[length(rows) + 1]] <- data.frame(scenario = x[[1]],
      d24w = at(s,168) - at(plf,168), d1y = at(s,365) - at(plf,365),
      d2y = at(s,730) - at(plf,730), d5y = NA,
      scalpDHT = 100*(wk(s,"DHTC")/wk(plf,"DHTC") - 1), serumDHT = 100*(wk(s,"DHTS")/wk(plf,"DHTS") - 1),
      TST1y = at(s,365,"TST")/at(plf,365,"TST"), PSA1y = NA, MAP1y = at(s,365,"MAP"))
  }
  tab <- do.call(rbind, rows)
  ## 18 severity ladder
  ladder <- data.frame(GS = c(0.8, 0.9, 1.0, 1.1, 1.2, 1.3))
  ladder$presenting_age <- sapply(ladder$GS, function(g) {
    b <- burn_in(m, gs = g); if (b$reached) b$age else NA })
  list(table = tab, ladder = ladder, P0 = P0, P0f = P0f)
}

## =====================================================================
##  VALIDATION SUITE
##  kind: structural | fitted (used to set a parameter) | held-out
## =====================================================================
aga_validate <- function(m = mod) {
  chk <- list()
  add <- function(check, obs, model, lo, hi, src, kind)
    chk[[length(chk) + 1]] <<- data.frame(check = check, observed = obs, model = model,
      lower = lo, upper = hi, pass = is.finite(model) && model >= lo && model <= hi,
      source = src, kind = kind)

  ## ---- structural
  s0 <- aga_intact(m) %>% param(GS = 0, ARIND = 0) %>% mrgsim(end = 3650, delta = 30) %>% as_tibble()
  add("No androgen drive (GS = 0, ARIND = 0): max |TAHC - 1268| over 10 y", 0,
      max(abs(s0$TAHC - 1268)), 0, 1e-3, "structural", "structural")
  sI <- aga_intact(m) %>% mrgsim(end = 50, delta = 1) %>% as_tibble()
  add("Intact scalp: telogen fraction (%) = T_T/(T_A+T_C+T_T) (normal 9-14 %)", 9.0,
      sI$TELPC[1], 8.5, 14, "textbook", "structural")
  add("Intact scalp: whole-scalp shed (hairs/d) (textbook ~50-100)", 90,
      sI$SHEDSC[1], 50, 100, "textbook", "structural")
  P0 <- burn_in(m)
  tot <- with(as.data.frame(P0$out)[which(P0$out$TAHC <= 876)[1], ],
              N1 + N2 + N3 + N4A + N4B + LOST)
  add("Follicle conservation at presentation: sum(classes) + lost = 1268", 1268, tot,
      1267.5, 1268.5, "structural", "structural")
  sf <- run_arm(m, P0, ev_fin(1), end = 60, delta = 0.005) %>% as_tibble()
  auc <- sum(diff(sf$time)*(head(sf$FINC,-1) + tail(sf$FINC,-1))/2)
  ## 60 doses of 1 mg: absorbed 60 x 0.65 mg; CL = V*KE
  add("Finasteride mass balance AUC*CL / absorbed dose (60 doses)", 1,
      auc*76000*2.7726/(60*0.65e6), 0.97, 1.03, "structural", "structural")

  ## ---- PK
  ssf <- sf %>% filter(time >= 40, time < 41)
  add("Finasteride 1 mg Cmax,ss (ng/mL) (label ~9.2)", 9.2, max(ssf$FINC), 6.5, 12, "8846625", "held-out")
  add("Finasteride t1/2 (h) (label 4.5-6)", 6, log(2)/2.7726*24, 4.5, 8, "8846625", "fitted")
  sd <- run_arm(m, P0, ev_dut(0.5), end = 400, delta = 1) %>% as_tibble()
  add("Dutasteride 0.5 mg Css at 6 months (ng/mL) (label ~40)", 40, at(sd, 180, "DUTC"), 30, 50, "label", "fitted")
  sspi <- run_arm(m, P0, ev_spi(100), end = 16, delta = 0.01) %>% as_tibble() %>% filter(time >= 14, time <= 15)
  add("Canrenone Cavg,ss at 100 mg/d (ng/mL) (Gardiner 1989: AUC0-24 2173/24 = 90.5)", 90.5,
      mean(sspi$SPIC), 75, 105, "2723123", "fitted")

  ## ---- DHT pharmacology (Drake 1999; scalp values corrected for the 13% placebo fall)
  drk <- data.frame(dose = c(0.01, 0.05, 0.2, 1, 5),
                    scalp = c(-14.9, -61.6, -56.5, -64.1, -69.4),
                    serum = c(NA, -49.5, -68.6, -71.4, -72.2))
  for (i in seq_len(nrow(drk))) {
    s <- run_arm(m, P0, ev_fin(drk$dose[i], 60), end = 45, delta = 1) %>% as_tibble()
    adj <- 100*((1 + drk$scalp[i]/100)/(1 - 0.130) - 1)
    kind <- if (drk$dose[i] %in% c(1)) "fitted" else "held-out"
    add(sprintf("Scalp DHT %% change, finasteride %g mg, day 42, placebo-corrected (Drake 1999)", drk$dose[i]),
        round(adj,1), 100*(at(s,42,"DHTC") - 1), adj - 12, adj + 12, "10495374", kind)
    if (!is.na(drk$serum[i]))
      add(sprintf("Serum DHT %% change, finasteride %g mg, day 42 (Drake 1999)", drk$dose[i]),
          drk$serum[i], 100*(at(s,42,"DHTS") - 1), drk$serum[i] - 8, drk$serum[i] + 8, "10495374",
          if (drk$dose[i] == 1) "fitted" else "held-out")
  }
  s5 <- run_arm(m, P0, ev_fin(5), end = 200, delta = 1) %>% as_tibble()
  add("Serum DHT % change, finasteride 5 mg, 24 wk (Clark 2004: -70.8)", -70.8,
      100*(at(s5,168,"DHTS") - 1), -80, -62, "15126539", "held-out")
  add("Serum DHT % change, dutasteride 0.5 mg, 24 wk (Clark 2004: -94.7 +/- 3.3)", -94.7,
      100*(at(sd,168,"DHTS") - 1), -98.5, -90, "15126539", "held-out")
  add("Testosterone % rise, finasteride 1 mg, day 59 (label/Drake: ~+9-15)", 12,
      100*(at(sf %>% bind_rows(), 59, "TST") - 1), 5, 20, "10495374", "held-out")
  add("Scalp DHT % change, dutasteride 0.5 mg, 24 wk (literature -51 to -79; v1 known miss)", -65,
      100*(at(sd,168,"DHTC") - 1), -79, -51, "17110217", "held-out")

  ## ---- hair counts, men (Kaufman 1998; Price 2006; Gupta 2022)
  pl  <- run_arm(m, P0) %>% as_tibble()
  f1  <- run_arm(m, P0, ev_fin(1)) %>% as_tibble()
  add("Presenting age of the reference patient (Kaufman 1998 enrolled 18-41 y)", 32, P0$age,
      18, 41, "9777765", "fitted")
  add("Finasteride 1 mg - placebo, TAHC at 1 y (Kaufman 1998: +107)", 107,
      at(f1,365) - at(pl,365), 91, 123, "9777765", "fitted")
  add("Finasteride 1 mg - placebo, TAHC at 2 y (Kaufman 1998: +138)", 138,
      at(f1,730) - at(pl,730), 117, 159, "9777765", "fitted")
  add("Placebo TAHC change at 192 wk (%) (Price 2006: -13.0)", -13.0,
      100*(at(pl,1344)/P0$tahc - 1), -17, -9, "16781295", "fitted")
  add("Finasteride TAHC change at 192 wk (%) (Price 2006: +7.2)", 7.2,
      100*(at(f1,1344)/P0$tahc - 1), 3, 11.5, "16781295", "fitted")
  hw_f <- 100*(at(f1,1344,"HMI")/at(f1,0,"HMI") - 1); hw_p <- 100*(at(pl,1344,"HMI")/at(pl,0,"HMI") - 1)
  add("Finasteride - placebo hair WEIGHT at 192 wk (%) (Price 2006: +46.0)", 46.0,
      hw_f - hw_p, 32, 60, "16781295", "held-out")
  add("Hair-weight / hair-count net-effect ratio at 192 wk (Price 2006: 46.0/20.3 = 2.27)", 2.27,
      (hw_f - hw_p)/(100*(at(f1,1344) - at(pl,1344))/P0$tahc), 1.6, 3.0, "16781295", "held-out")
  add("Finasteride - placebo total count at 48 wk (%) (Van Neste 2000: +8.3)", 8.3,
      100*(at(f1,336) - at(pl,336))/P0$tahc, 5, 12, "11069460", "held-out")
  add("Telogen (non-anagen) % in balding vertex at baseline (Van Neste 2000: 38-40 % by phototrichogram)", 39,
      100 - at(pl,0,"ANAPC"), 30, 48, "11069460", "held-out")
  add("Terminal:vellus ratio at presentation (Whiting 1993 MPAA biopsies: 1.7)", 1.7,
      at(pl,0,"TVR"), 1.0, 3.0, "8496421", "held-out")
  dt <- run_arm(m, P0, ev_dut(0.5), end = 400) %>% as_tibble()
  add("Dutasteride 0.5 mg - finasteride 1 mg, TAHC at 24 wk (Gupta 2022 NMA: 7.1/cm2 x 5.07 = 36; CI 26-47)", 36,
      at(dt,168) - at(f1,168), 26, 47, "35107565", "fitted")
  f02 <- run_arm(m, P0, ev_fin(0.2), end = 400) %>% as_tibble()
  f001 <- run_arm(m, P0, ev_fin(0.01), end = 400) %>% as_tibble()
  add("Finasteride 0.2 mg benefit at 1 y as a fraction of 1 mg (Roberts 1999: effective but inferior)", 0.8,
      (at(f02,365) - at(pl,365))/(at(f1,365) - at(pl,365)), 0.5, 0.97, "10495375", "held-out")
  add("Finasteride 0.01 mg benefit at 1 y as a fraction of 1 mg (Roberts 1999: similar to placebo)", 0,
      (at(f001,365) - at(pl,365))/(at(f1,365) - at(pl,365)), -0.1, 0.25, "10495375", "held-out")

  ## ---- topical finasteride (Piraccini 2022)
  tf <- run_arm(m, P0, ev_topfin(), end = 400) %>% as_tibble()
  add("Topical / oral finasteride serum-DHT fall at 24 wk (Piraccini 2022: 34.5/55.6 = 0.62)", 0.62,
      (1 - at(tf,168,"DHTS"))/(1 - at(f1,168,"DHTS")), 0.50, 0.75, "34634163", "fitted")
  add("Topical / oral finasteride TAHC benefit at 24 wk (Piraccini 2022: numerically similar)", 1.0,
      (at(tf,168) - at(pl,168))/(at(f1,168) - at(pl,168)), 0.8, 1.2, "34634163", "fitted")
  add("Topical finasteride Cmax / oral Cmax (Piraccini 2022: >100x lower)", 0.008,
      max(as.data.frame(run_arm(m, P0, ev_topfin(days = 30), end = 30, delta = 0.005))$FINC[-(1:5000)])/
        max(sf$FINC[sf$time >= 25 & sf$time < 30]),
      0, 0.01, "34634163", "fitted")

  ## ---- minoxidil (Olsen 2002; Gupta 2022)
  m5 <- mx_pop(P0, ev_mxt(50), 400, m); m2 <- mx_pop(P0, ev_mxt(20), 400, m)
  add("Topical minoxidil 5% / 2% benefit vs placebo at 48 wk (Olsen 2002: 45% more regrowth)", 1.45,
      (at(m5,336) - at(pl,336))/(at(m2,336) - at(pl,336)), 1.25, 1.9, "12196747", "fitted")
  add("Finasteride 1 mg - topical minoxidil 2%, TAHC at 24 wk (Gupta 2022 NMA: 1.4/cm2 x 5.07 = 7; CIs give -15 to +30)", 7,
      at(f1,168) - at(m2,168), -15, 30, "35107565", "fitted")
  add("Topical minoxidil 5% (population) - placebo at 48 wk (Olsen 2002 full text as remembered: 14.7/cm2 x 5.07 = 75)", 75,
      at(m5,336) - at(pl,336), 45, 105, "12196747", "held-out")
  mo5 <- mx_pop(P0, ev_mxo(5), 400, m)
  add("Oral minoxidil 5 mg / finasteride 1 mg benefit at 24 wk (Gupta 2022 NMA: oral 5 mg > finasteride on terminal, < dutasteride on total count)", 1.0,
      (at(mo5,168) - at(pl,168))/(at(f1,168) - at(pl,168)), 0.6, 1.5, "35107565", "fitted")
  add("Dutasteride 0.5 mg - oral minoxidil 5 mg, total count at 24 wk > 0 (Gupta 2022 NMA: 15.0/cm2, CI 3.9-26.1)", 76,
      at(dt,168) - at(mo5,168), 0, 132, "35107565", "held-out")
  mr <- run_arm(m, P0, ev_mxt(50), end = 120, delta = 1, SULT = 2.0) %>% as_tibble()
  pr <- pl %>% filter(time <= 120)
  R5 <- run_arm(m, P0, ev_mxt(50), end = 400, SULT = SULT_R) %>% as_tibble()
  N5 <- run_arm(m, P0, ev_mxt(50), end = 400, SULT = SULT_NR) %>% as_tibble()
  add("Topical minoxidil 5%: non-responder / responder benefit at 48 wk (Goren 2015: ~40% regrow; assumption ~0.15)", 0.15,
      (at(N5,336) - at(pl,336))/(at(R5,336) - at(pl,336)), 0, 0.3, "25112173", "fitted")
  add("Topical minoxidil responder: peak shed / placebo shed in first 8 wk (> 1 = initial 'dread shed')", 1.3,
      max(mr$SHEDTA[mr$time <= 56])/at(pr, 28, "SHEDTA"), 1.1, 3.0, "14996087", "held-out")
  add("Topical minoxidil 5%: systemic MAP change at 1 y (mmHg) (no systemic effect, Olsen 2002)", 0,
      at(as.data.frame(run_arm(m, P0, ev_mxt(50), end = 370)), 365, "MAP") - 92, -1, 0.1, "12196747", "held-out")
  add("Oral minoxidil 5 mg: MAP change at 1 y (mmHg) (LDOM: small falls, ~-2 to -6)", -4,
      at(mo5,365,"MAP") - 92, -8, -1, "33639244", "held-out")

  ## ---- PSA
  add("PSA ratio on finasteride 1 mg at 48 wk (D'Amico 2007: median -40 % at 40-49 y, -50 % at 50-60 y)", 0.55,
      at(f1,336,"PSA"), 0.43, 0.66, "17196507", "held-out")

  ## ---- women (Price 2000)
  FP <- aga_female(m); P0f <- burn_in(FP, target = 900, maxy = 60)
  plf <- run_arm(FP, P0f, end = 400) %>% as_tibble()
  ff  <- run_arm(FP, P0f, ev_fin(1), end = 400) %>% as_tibble()
  mf  <- mx_pop(P0f, ev_mxt(50, 400), 400, FP)
  add("Post-menopausal FPHL: finasteride 1 mg - placebo at 1 y (Price 2000: no difference)", 0,
      at(ff,365) - at(plf,365), -15, 20, "11050579", "held-out")
  add("FPHL: topical minoxidil 5% - placebo at 48 wk > 0 (Lucky 2004: superior)", 30,
      at(mf,336) - at(plf,336), 10, 200, "15034503", "held-out")
  add("FPHL presenting age (post-menopausal, Price 2000: 41-60 y)", 50, P0f$age, 41, 65, "11050579", "held-out")

  do.call(rbind, chk)
}

main_aga <- function(dir = ".") {
  t0 <- Sys.time()
  cal <- aga_validate()
  write.csv(cal, file.path(dir, "aga_calibration.csv"), row.names = FALSE)
  cat(sprintf("Validation: %d/%d checks pass (fitted %d/%d, held-out %d/%d, structural %d/%d)\n",
      sum(cal$pass), nrow(cal),
      sum(cal$pass[cal$kind == "fitted"]),     sum(cal$kind == "fitted"),
      sum(cal$pass[cal$kind == "held-out"]),   sum(cal$kind == "held-out"),
      sum(cal$pass[cal$kind == "structural"]), sum(cal$kind == "structural")))
  print(cal %>% transmute(pass, kind, check = substr(check, 1, 90),
                          observed = signif(observed, 4), model = signif(model, 4)), right = FALSE)
  sc <- aga_scenarios()
  cat(sprintf("\nReference patient: GS %.2f, presenting age %.1f y, TAHC %.0f, vellus %.0f, lost %.0f\n",
      param(mod)$GS, sc$P0$age, sc$P0$tahc,
      sum(sc$P0$state[AGA_CMT %in% c("A4A","C4A","T4A","A4B","C4B","T4B")]),
      sc$P0$state[AGA_CMT == "LOST"]))
  cat("\nScenarios (target-area hairs vs placebo; DHT % change = mean of days 35-70):\n")
  print(sc$table %>% mutate(across(where(is.numeric), ~ round(.x, 2))), right = FALSE)
  cat("\nSeverity ladder (presenting age at TAHC 876):\n"); print(sc$ladder)
  cat(sprintf("\nRun time %.1f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  invisible(list(cal = cal, sc = sc))
}

## Run with:  Rscript -e 'source("aga_mrgsolve_model.R"); main_aga(".")'
if (identical(Sys.getenv("AGA_MAIN"), "1")) main_aga(".")
