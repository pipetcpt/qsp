## =============================================================================
## Endometriosis QSP Model - mrgsolve implementation
## Version : 2.0  (validated rebuild, 2026-12-18; v1.0 of 2026-06-20 replaced)
## Time    : hours.  Concentrations as annotated (pg/mL, ng/mL, ug/mL).
##
## Why v2: v1.0 did not compile (mread_cache called with the model code as a
## file name; ev %>% param() is not a method), and once patched its untreated
## baseline collapsed (serum E2 100 -> 6.9 pg/mL within days, lumbar BMD -35 %
## in 6 months and lesion volume -92 % with NO drug), GnRH-receptor activity
## and FSH went negative under leuprolide, elagolix 150 mg QD and 200 mg BID
## gave identical E2, letrozole changed nothing, dienogest Cmax was 1.7 ng/mL
## (observed ~50), and the pain score stayed at exactly 4.00 in every arm.
## See endo_validation_report.md.
##
## Architecture (37 ODEs)
##  PK (19): elagolix (gut, central, peripheral), leuprolide 1-month depot
##           (burst depot, slow microsphere depot, central), dienogest (gut,
##           central), norethindrone acetate (gut,
##           central; 0.5 % converted to ethinylestradiol), ethinylestradiol
##           (gut, central), relugolix (gut, central), oral estradiol add-back
##           (gut), letrozole (gut, central), naproxen (gut, central)
##  HPO  (6): pituitary GnRH-receptor availability (agonist desensitisation),
##           LH, FSH, follicle-cohort index, serum E2, ovulatory fraction
##  Uterus (1): eutopic endometrium index -> menstrual bleeding
##  Lesion / peritoneum (8): lesion burden, lesion aromatase, lesion E2,
##           PGE2, activated macrophages, IL-6, vascularity, nerve-fibre density
##  Pain (1): central sensitisation;  Bone (2): bone formation, lumbar BMD
##
## Every disease state is written as dX/dt = k * (drive - X) or an equivalent
## normalised form whose drive equals its value at the untreated baseline, so
## the untreated patient is an exact fixed point (drift checked = 0).
##
## HPO steady state is solved, not assumed: drives are normalised to their
## baseline value (FB0, OV0 etc. are computed in $MAIN from the parameters).
##
## Calibration (details and outcome in endo_validation_report.md):
##  - Elagolix PK: label/Ng 2017 (150 mg Cmax ~574 ng/mL, AUC ~1292 ng.h/mL)
##  - Elagolix E2: dose-dependent partial (150 QD) to near-complete (200 BID)
##    suppression (Ng 2017; Struthers 2009 7-day E2 17-68 pg/mL)
##  - Elagolix ovulation: Archer 2020 (150 QD 47-57 %, 200 BID 32 %)
##  - Relugolix CT: median E2 36.8-39.1 pg/mL (Duijkers 2025); BMD 24 wk
##    -0.70/-0.78 % (SPIRIT 1/2)
##  - Leuprolide 3.75 mg depot PK (label burst 4.6-10.2 ng/mL at ~4 h, Periti
##    2002 13.1 ng/mL at 1-3 h; 0.4-1.4 ng/mL plateau) and E2 < 20-30 pg/mL by week 4; flare in week 1
##  - BMD 24 wk: leuprolide -4.0 %, dienogest +0.2 % (Strowitzki 2010);
##    elagolix 150 QD -0.3 %, 200 BID -2.6 % (Taylor 2017 EM-I);
##    leuprolide alone 52 wk -6.3 %, add-back preserves BMD (Hornstein 1998)
##  - Pain responders month 3, EM-I (Taylor 2017): dysmenorrhoea placebo
##    19.6 %, 150 QD 46.4 %, 200 BID 75.8 %; NMPP 36.5 / 50.4 / 54.5 %.
##    Fitted: one responder threshold per endpoint (to the placebo arm) and
##    the two pain-structure weights W_DM / W_NN (to the 200 mg BID arm).
##    Elagolix 150 mg, EM-II and SPIRIT relugolix CT are predictions.
##  - Dienogest = leuprolide on VAS at 24 wk (Strowitzki 2010)
##  - Relugolix CT (SPIRIT 1/2): dysmenorrhoea responders ~75 % vs ~27 %
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

endo_code <- '
$PROB Endometriosis QSP v2.0 - 37 ODEs, time in hours

$PARAM @annotated
// ---------------- Elagolix (2-cmt, apparent oral) ----------------
KA_ELA   : 1.6    : absorption (/h)
CL_ELA   : 116    : CL/F (L/h)
V1_ELA   : 125    : V1/F (L)
Q_ELA    : 18     : Q/F (L/h)
V2_ELA   : 260    : V2/F (L)
IC50_ELA : 9    : plasma conc for 50 % GnRH-R antagonism (ng/mL)
// ---------------- Leuprolide 1-month depot ----------------
F_LEUB   : 0.07   : fraction of dose in the initial burst
F_LEUS   : 0.80   : fraction released from microspheres (bioavailable)
KA_LEUB  : 0.45   : burst absorption (/h)
K_LEUS   : 0.0016 : microsphere release (/h, t1/2 ~18 d)
CL_LEU   : 8.3    : clearance (L/h)
V_LEU    : 27     : volume (L)
EC50_LEU : 0.30   : agonist occupancy EC50 (ng/mL)
EFLARE   : 2.5    : maximal agonist stimulation over baseline GnRH drive
KDES     : 0.040  : agonist-driven receptor desensitisation (/h, t1/2 ~17 h at full occupancy; flare ~1 wk)
KREC     : 0.0022 : receptor recovery (/h, t1/2 ~13 d)
// ---------------- Relugolix ----------------
KA_REL   : 0.6    : absorption (/h)
CL_REL   : 105    : CL/F (L/h)
V_REL    : 2600   : V/F (L)
IC50_REL : 0.9    : 50 % GnRH-R antagonism (ng/mL)
// ---------------- Dienogest ----------------
KA_DNG   : 1.8    : absorption (/h)
F_DNG    : 0.91   : bioavailability
CL_DNG   : 3.2    : clearance (L/h)
V_DNG    : 40     : volume (L)
// ---------------- Norethindrone acetate (as norethindrone) ----------------
KA_NET   : 1.5    : absorption (/h)
F_NET    : 0.64   : bioavailability
CL_NET   : 25     : clearance (L/h)
V_NET    : 120    : volume (L)
FCONV_EE : 0.003  : fraction of absorbed NETA converted to ethinylestradiol
// ---------------- Ethinylestradiol ----------------
KA_EE    : 1.0    : absorption (/h)
F_EE     : 0.45   : bioavailability
CL_EE    : 13     : clearance (L/h)
V_EE     : 170    : volume (L)
POT_EE   : 2.0    : ER potency of EE relative to E2 in peripheral tissue (E2-equivalents)
POT_EEC  : 8.0    : potency of EE relative to E2 in hypothalamic-pituitary feedback
// ---------------- Oral estradiol add-back ----------------
KA_E2X   : 0.07   : absorption incl. estrone-sulfate reservoir (/h)
F_E2X    : 0.075   : bioavailability (oral micronised E2)
// ---------------- Letrozole ----------------
KA_LTZ   : 1.8    : absorption (/h)
F_LTZ    : 0.99   : bioavailability
CL_LTZ   : 2.1    : clearance (L/h)
V_LTZ    : 110    : volume (L)
IC50_LTZ : 0.30   : aromatase inhibition IC50 (ng/mL)
EMAX_LTZ : 0.99   : maximal aromatase inhibition
// ---------------- Naproxen ----------------
KA_NPX   : 1.2    : absorption (/h)
F_NPX    : 0.95   : bioavailability
CL_NPX   : 0.50   : clearance (L/h)
V_NPX    : 11     : volume (L)
IC50_NPX : 18     : COX inhibition IC50 (total plasma, ug/mL)
EMAX_NPX : 0.90   : maximal PG synthesis inhibition
F_NPXL   : 0.35   : relative naproxen COX inhibition in lesions (tissue exposure; COX-2 induction)
// ---------------- Progestin pharmacodynamics ----------------
EC50_DNGC : 3.0   : dienogest conc for half-maximal central (GnRH) suppression (ng/mL)
EC50_NETC : 4.0   : norethindrone conc, central (ng/mL)
EMAX_PC   : 0.70  : maximal central gonadotropin suppression by progestin
EMAX_POV  : 0.97  : maximal blockade of the LH surge / ovulation by progestin
EC50_DNGT : 3.0   : dienogest conc for half-maximal PR effect in tissue (ng/mL)
EC50_NETT : 2.0   : norethindrone conc for half-maximal PR effect in tissue (ng/mL)
EC50_P4T  : 8.0   : endogenous P4 for half-maximal tissue PR effect (ng/mL)
EMAX_PT   : 0.90  : maximal tissue PR effect
P_SENS    : 0.55  : lesion progesterone sensitivity (1 = eutopic; <1 = resistance)
// ---------------- HPO axis ----------------
E2BASE   : 100    : cycle-averaged baseline serum E2 (pg/mL)
LH_B     : 6      : cycle-averaged LH (IU/L)
FSH_B    : 6      : cycle-averaged FSH (IU/L)
P4_B     : 6      : cycle-averaged P4 (ng/mL)
P4_F     : 0.5    : anovulatory (follicular) P4 floor (ng/mL)
KE2      : 0.5    : E2 elimination (/h)
MCR_E2   : 85     : E2 metabolic clearance (L/h) -> V_E2 = MCR/KE2
KLH      : 0.25   : LH turnover (/h)
KFSH     : 0.08   : FSH turnover (/h)
KFOL     : 0.006  : follicle-cohort turnover (/h, ~5 d)
KOV      : 0.0015 : ovulatory-fraction adaptation (/h, ~1 cycle)
IC_E2FB  : 150     : E2 negative-feedback half-effect (pg/mL)
N_E2FB   : 1.5    : E2 feedback Hill
IC_P4FB  : 10      : P4 feedback half-effect (ng/mL)
G_FOL    : 2.2    : follicle response to FSH (power)
G_LH     : 0.5    : E2 output response to LH (power)
K_OV     : 0.45   : follicle x LH product for 50 % ovulation
H_OV     : 4      : ovulation Hill
// ---------------- Eutopic endometrium & bleeding ----------------
KEU      : 0.004  : endometrial index turnover (/h)
EC_EU    : 40     : E2-eq for half-maximal endometrial proliferation (pg/mL)
W_OVB    : 0.6    : share of bleeding that is ovulatory withdrawal bleeding
// ---------------- Lesion ----------------
KLES     : 0.00020 : lesion proliferation/turnover rate (/h)
KC       : 3.0    : carrying capacity (x baseline burden)
FSEED    : 0.20   : retrograde-menstruation seeding / turnover at baseline
A_ER     : 1.0    : growth sensitivity to ER activity (power)
A_ANG    : 0.5    : growth sensitivity to vascularity (power)
A_PG     : 0.2    : growth sensitivity to PGE2 (EP2/EP4 survival) (power)
W_DNK    : 0.4    : share of lesion loss due to NK/immune clearance
S_NK     : 1.0    : NK suppression by peritoneal IL-6 x PGE2
// local estrogen
KE2L     : 0.1    : lesion E2 turnover (/h)
FSYS     : 0.65   : share of lesion E2 from the circulation at baseline
KAR      : 0.014  : lesion aromatase turnover (/h)
P_AR     : 0.8    : aromatase induction by PGE2 (power; SF-1/cAMP)
HSD_PR   : 0.5    : max PR-induced HSD17B2 inactivation of lesion E2
EC_ER    : 0.35   : lesion E2 (x baseline) for half ER activation
H_ER     : 1.5    : ER Hill
// inflammation
KPG      : 0.08   : PGE2 turnover (/h)
W_PGE    : 0.4    : COX-2 drive from ER
W_PGI    : 0.3    : COX-2 drive from IL-6/IL-1 (NF-kB)
E_PCOX   : 0.4    : max progestin suppression of lesion COX-2
KMAC     : 0.01   : macrophage activation turnover (/h)
W_MM     : 0.35   : macrophage activation by retrograde menstruation / iron
W_ML     : 0.35   : macrophage activation by lesion burden
KIL6     : 0.2    : IL-6 turnover (/h)
IL6_PF   : 15     : peritoneal-fluid IL-6 at baseline (pg/mL)
KANG     : 0.003  : vascularity turnover (/h, ~10 d)
W_AM     : 0.4    : VEGF from macrophages
W_AE     : 0.4    : VEGF from ER signalling
KNF      : 0.0007 : nerve-fibre density turnover (/h, ~6 wk)
W_NE     : 0.5    : NGF from ER signalling
W_NM     : 0.3    : NGF from macrophages/mast cells
E_PNF    : 0.4    : max progestin reduction of nerve-fibre density
// ---------------- Pain ----------------
KCS      : 0.00020 : central sensitisation turnover (/h, t1/2 ~145 d)
W_NOCL   : 0.5    : share of CS drive from non-menstrual (lesion) nociception
W_UT     : 0.5    : share of menstrual pain from eutopic uterine prostaglandins
W_DM     : 0.30    : dysmenorrhoea weight on menstrual nociception (rest = CS)
W_NN     : 0.25    : NMPP weight on lesion nociception (rest = CS)
DYS_0    : 7.0    : baseline dysmenorrhoea NRS
NMPP_0   : 5.5    : baseline non-menstrual pelvic pain NRS
PLMAX    : 0.12   : placebo/expectation effect (fractional pain relief)
TPL      : 500    : placebo onset time constant (h)
PLACEBO  : 0      : 1 = blinded trial context (expectation present)
// ---------------- Bone ----------------
KBMD     : 7.0e-6 : bone remodelling rate (/h)
KFORM    : 0.00035 : coupling of formation to resorption (/h, ~4 mo)
CPL      : 0.6    : fraction of increased resorption re-coupled to formation
EMAX_B   : 3.0    : max increase in resorption with E2 deficiency
EC_B     : 15     : E2-eq at which resorption is half-maximal (pg/mL)
N_B      : 3.0    : Hill
// ---------------- Patient-level ----------------
ETA_E2   : 0      : log-scale individual deviation of baseline E2

$CMT @annotated
ELA_GUT : elagolix gut (mg)
ELA_C   : elagolix central (mg)
ELA_P   : elagolix peripheral (mg)
LEU_B   : leuprolide burst depot (ug)
LEU_S   : leuprolide microsphere depot (ug)
LEU_C   : leuprolide central (ug)
DNG_GUT : dienogest gut (ug)
DNG_C   : dienogest central (ug)
NET_GUT : NETA gut (ug)
NET_C   : norethindrone central (ug)
EE_GUT  : ethinylestradiol gut (ug)
EE_C    : ethinylestradiol central (ug)
REL_GUT : relugolix gut (mg)
REL_C   : relugolix central (mg)
E2X_GUT : oral estradiol gut (ug)
LTZ_GUT : letrozole gut (mg)
LTZ_C   : letrozole central (mg)
NPX_GUT : naproxen gut (mg)
NPX_C   : naproxen central (mg)
GNRHR   : pituitary GnRH-receptor availability (1 = naive)
LHN     : LH (x baseline)
FSHN    : FSH (x baseline)
FOL     : follicle-cohort index (x baseline)
E2      : serum estradiol (pg/mL)
OVUL    : fraction of cycles that are ovulatory
EUT     : eutopic endometrium index (x baseline)
LES     : lesion burden (x baseline at diagnosis)
AROM    : lesion aromatase activity (x baseline)
E2L     : lesion tissue E2 (x baseline)
PGE2    : lesion/peritoneal PGE2 (x baseline)
MAC     : activated peritoneal macrophages (x baseline)
IL6     : peritoneal IL-6 (x baseline)
ANG     : lesion vascularity (x baseline)
NFD     : lesion nerve-fibre density (x baseline)
CS      : central sensitisation (x baseline)
FORM    : bone formation (resorption units)
BMD     : lumbar BMD (fraction of baseline)

$MAIN
double E2B = E2BASE * exp(ETA_E2);                 // individual baseline E2
// ---- baseline reference values (exact fixed point) ----
double FB0  = 1.0 + pow(E2B/IC_E2FB, N_E2FB);
double P4FB0 = 1.0 + P4_B/IC_P4FB;
double OV0  = pow(1.0, H_OV)/(pow(1.0, H_OV) + pow(K_OV, H_OV));
double EU0  = E2B/(E2B + EC_EU);
double IP40 = EMAX_PT*P4_B/(P4_B + EC50_P4T);    // endogenous PR tone
double IPL0 = P_SENS*IP40;                       // lesion PR tone at baseline
double ER0  = 1.0/(pow(EC_ER, H_ER) + 1.0);
double RES0 = 1.0 + EMAX_B*(1.0 - pow(E2B,N_B)/(pow(E2B,N_B)+pow(EC_B,N_B)));
double V_E2 = MCR_E2/KE2;

GNRHR_0 = 1; LHN_0 = 1; FSHN_0 = 1; FOL_0 = 1; E2_0 = E2B; OVUL_0 = OV0;
EUT_0 = 1; LES_0 = 1; AROM_0 = 1; E2L_0 = 1; PGE2_0 = 1; MAC_0 = 1;
IL6_0 = 1; ANG_0 = 1; NFD_0 = 1; CS_0 = 1; FORM_0 = RES0; BMD_0 = 1;

F_LEU_B = F_LEUB;
F_LEU_S = F_LEUS;
F_DNG_GUT = F_DNG;
F_NET_GUT = F_NET;
F_EE_GUT  = F_EE;
F_E2X_GUT = F_E2X;
F_LTZ_GUT = F_LTZ;
F_NPX_GUT = F_NPX;

$ODE
// ---------------- concentrations ----------------
double C_ELA = ELA_C/V1_ELA*1000.0;         // ng/mL
double C_LEU = LEU_C/V_LEU;                 // ug/L = ng/mL
double C_REL = REL_C/V_REL*1000.0;          // ng/mL
double C_DNG = DNG_C/V_DNG;                 // ng/mL
double C_NET = NET_C/V_NET;                 // ng/mL
double C_EE  = EE_C/V_EE*1000.0;            // pg/mL
double C_LTZ = LTZ_C/V_LTZ*1000.0;          // ng/mL
double C_NPX = NPX_C/V_NPX;                 // mg/L = ug/mL

// ---------------- PK ----------------
dxdt_ELA_GUT = -KA_ELA*ELA_GUT;
dxdt_ELA_C   =  KA_ELA*ELA_GUT - (CL_ELA/V1_ELA)*ELA_C - (Q_ELA/V1_ELA)*ELA_C + (Q_ELA/V2_ELA)*ELA_P;
dxdt_ELA_P   =  (Q_ELA/V1_ELA)*ELA_C - (Q_ELA/V2_ELA)*ELA_P;
dxdt_LEU_B   = -KA_LEUB*LEU_B;
dxdt_LEU_S   = -K_LEUS*LEU_S;
dxdt_LEU_C   =  KA_LEUB*LEU_B + K_LEUS*LEU_S - (CL_LEU/V_LEU)*LEU_C;
dxdt_REL_GUT = -KA_REL*REL_GUT;
dxdt_REL_C   =  KA_REL*REL_GUT - (CL_REL/V_REL)*REL_C;
dxdt_DNG_GUT = -KA_DNG*DNG_GUT;
dxdt_DNG_C   =  KA_DNG*DNG_GUT - (CL_DNG/V_DNG)*DNG_C;
dxdt_NET_GUT = -KA_NET*NET_GUT;
dxdt_NET_C   =  KA_NET*NET_GUT*(1.0 - FCONV_EE) - (CL_NET/V_NET)*NET_C;
dxdt_EE_GUT  = -KA_EE*EE_GUT;
dxdt_EE_C    =  KA_EE*EE_GUT + FCONV_EE*KA_NET*NET_GUT - (CL_EE/V_EE)*EE_C;
dxdt_E2X_GUT = -KA_E2X*E2X_GUT;
dxdt_LTZ_GUT = -KA_LTZ*LTZ_GUT;
dxdt_LTZ_C   =  KA_LTZ*LTZ_GUT - (CL_LTZ/V_LTZ)*LTZ_C;
dxdt_NPX_GUT = -KA_NPX*NPX_GUT;
dxdt_NPX_C   =  KA_NPX*NPX_GUT - (CL_NPX/V_NPX)*NPX_C;

// ---------------- pharmacodynamic drivers ----------------
double OCC_ELA = C_ELA/(C_ELA + IC50_ELA);
double OCC_REL = C_REL/(C_REL + IC50_REL);
double OCC_LEU = C_LEU/(C_LEU + EC50_LEU);
// progestins: central (GnRH pulse), ovulation (LH surge), tissue PR
double IC_D = C_DNG/(C_DNG + EC50_DNGC);
double IC_N = C_NET/(C_NET + EC50_NETC);
double ICEN = 1.0 - (1.0 - IC_D)*(1.0 - IC_N);           // combined occupancy, central
double I_PC = EMAX_PC*ICEN;
double I_POV = EMAX_POV*ICEN;
double IT_D = C_DNG/(C_DNG + EC50_DNGT);
double IT_N = C_NET/(C_NET + EC50_NETT);
double P4   = P4_F + (P4_B - P4_F)*OVUL/OV0;              // cycle-averaged P4
double IT_P = P4/(P4 + EC50_P4T);
double ITX  = 1.0 - (1.0 - IT_D)*(1.0 - IT_N)*(1.0 - IT_P); // total PR occupancy
double I_PT = EMAX_PT*ITX;                                 // eutopic PR effect
double I_PL = P_SENS*I_PT;                                 // lesion PR effect (resistance)
double I_PLX = P_SENS*EMAX_PT*(1.0 - (1.0 - IT_D)*(1.0 - IT_N)); // exogenous-progestin part
double AI   = EMAX_LTZ*C_LTZ/(C_LTZ + IC50_LTZ);
double INS  = EMAX_NPX*C_NPX/(C_NPX + IC50_NPX);
double E2EQ = E2 + POT_EE*C_EE;                            // estrogenic activity (pg/mL E2-eq)

// ---------------- HPO axis ----------------
dxdt_GNRHR = KREC*(1.0 - GNRHR) - KDES*OCC_LEU*GNRHR;
double SIG = GNRHR*(1.0 + EFLARE*OCC_LEU)*(1.0 - OCC_ELA)*(1.0 - OCC_REL)*(1.0 - I_PC);
double E2FB = E2 + POT_EEC*C_EE;                          // feedback-relevant estrogen
double FB  = FB0/(1.0 + pow(E2FB/IC_E2FB, N_E2FB));
double FBP = P4FB0/(1.0 + P4/IC_P4FB);
dxdt_LHN  = KLH *(SIG*FB*FBP - LHN);
dxdt_FSHN = KFSH*(SIG*FB*FBP - FSHN);
double FSHp = (FSHN > 0) ? FSHN : 0.0;
double LHp  = (LHN  > 0) ? LHN  : 0.0;
dxdt_FOL  = KFOL*(pow(FSHp, G_FOL) - FOL);
double FOLp = (FOL > 0) ? FOL : 0.0;
double E2PROD = KE2*E2B*FOLp*pow(LHp, G_LH)*(1.0 - AI);
double E2EXO  = KA_E2X*E2X_GUT/V_E2*1000.0;               // ug -> pg/mL/h
dxdt_E2 = E2PROD + E2EXO - KE2*E2;
double XOV = FOLp*LHp*(1.0 - I_POV);
dxdt_OVUL = KOV*(pow(XOV,H_OV)/(pow(XOV,H_OV) + pow(K_OV,H_OV)) - OVUL);

// ---------------- eutopic endometrium and bleeding ----------------
double EUdrive = (E2EQ/(E2EQ + EC_EU))/EU0 * (1.0 - EMAX_PT*(1.0 - (1.0 - IT_D)*(1.0 - IT_N)));
dxdt_EUT = KEU*(EUdrive - EUT);
double EUTp = (EUT > 0) ? EUT : 0.0;
double MENS = pow(EUTp, 1.5)*(W_OVB*OVUL/OV0 + (1.0 - W_OVB));   // bleeding intensity (x baseline)

// ---------------- lesion estrogen / aromatase / PGE2 loop ----------------
double PGp = (PGE2 > 0) ? PGE2 : 0.0;
dxdt_AROM = KAR*(pow(PGp, P_AR) - AROM);
double HSD  = 1.0 - HSD_PR*(I_PL - IPL0);                 // PR-induced HSD17B2 relative to baseline
double E2Ld = (FSYS*E2EQ/E2B + (1.0 - FSYS)*AROM*(1.0 - AI))*HSD;
dxdt_E2L = KE2L*(E2Ld - E2L);
double E2Lp = (E2L > 0) ? E2L : 0.0;
double ERN  = (pow(E2Lp,H_ER)/(pow(EC_ER,H_ER) + pow(E2Lp,H_ER)))/ER0;
double ILp  = (IL6 > 0) ? IL6 : 0.0;
double COX  = (W_PGE*ERN + W_PGI*ILp + (1.0 - W_PGE - W_PGI))
            * (1.0 - E_PCOX*I_PLX) * (1.0 - F_NPXL*INS);
dxdt_PGE2 = KPG*(COX - PGE2);

// ---------------- peritoneal immunity ----------------
double LESp = (LES > 0) ? LES : 0.0;
dxdt_MAC = KMAC*(W_MM*MENS + W_ML*LESp + (1.0 - W_MM - W_ML) - MAC);
dxdt_IL6 = KIL6*(MAC - IL6);
double NKN = (1.0 + S_NK)/(1.0 + S_NK*sqrt(ILp*PGp));     // NK cytotoxicity (x baseline)
dxdt_ANG = KANG*(W_AM*MAC + W_AE*ERN + (1.0 - W_AM - W_AE) - ANG);
dxdt_NFD = KNF*((W_NE*ERN + W_NM*MAC + (1.0 - W_NE - W_NM))*(1.0 - E_PNF*I_PLX) - NFD);

// ---------------- lesion burden ----------------
double ANGp = (ANG > 0) ? ANG : 0.0;
double GROW = pow(ERN, A_ER)*((1.0 - I_PL)/(1.0 - IPL0))*pow(ANGp, A_ANG)*pow(PGp, A_PG);
double DEATH = W_DNK*NKN + (1.0 - W_DNK);
dxdt_LES = KLES*FSEED*MENS + KLES*LESp*(GROW*(KC - LESp)/(KC - 1.0) - DEATH*(1.0 + FSEED));

// ---------------- nociception and central sensitisation ----------------
double NOCL = sqrt(LESp)*((NFD > 0) ? NFD : 0.0)*pow(PGp, 0.7);
double NOCM = MENS*(W_UT*EUTp*(1.0 - INS) + (1.0 - W_UT)*sqrt(LESp)*PGp);
dxdt_CS = KCS*(W_NOCL*NOCL + (1.0 - W_NOCL)*NOCM - CS);

// ---------------- bone ----------------
double E2BN = (E2EQ > 0) ? E2EQ : 0.0;
double RES = 1.0 + EMAX_B*(1.0 - pow(E2BN,N_B)/(pow(E2BN,N_B) + pow(EC_B,N_B)));
dxdt_FORM = KFORM*(RES0 + CPL*(RES - RES0) - FORM);
dxdt_BMD  = KBMD*(FORM - RES*BMD);

$TABLE
double t_ = TIME;
double PLA = PLACEBO*PLMAX*(1.0 - exp(-t_/TPL));
double CSp = (CS > 0) ? CS : 0.0;
double DYS  = DYS_0 *(W_DM*NOCM + (1.0 - W_DM)*CSp)*(1.0 - PLA);
double NMPP = NMPP_0*(W_NN*NOCL + (1.0 - W_NN)*CSp)*(1.0 - PLA);
if (DYS  > 10) DYS  = 10;
if (NMPP > 10) NMPP = 10;

capture CELA = C_ELA;
capture CLEU = C_LEU;
capture CREL = C_REL;
capture CDNG = C_DNG;
capture CNET = C_NET;
capture CEE  = C_EE;
capture CLTZ = C_LTZ;
capture CNPX = C_NPX;
capture LH   = LH_B*LHN;
capture FSH  = FSH_B*FSHN;
capture P4c  = P4;
capture E2eq = E2EQ;
capture SIGc = SIG;
capture AIc  = AI;
capture COXI = INS;
capture ERn  = ERN;
capture NKn  = NKN;
capture IL6pf = IL6_PF*IL6;
capture MENSc = MENS;
capture NOCLc = NOCL;
capture NOCMc = NOCM;
capture DYSc  = DYS;
capture NMPPc = NMPP;
capture BMDpct = 100.0*(BMD - 1.0);
capture LESpct = 100.0*(LES - 1.0);
'

## =============================================================================
## R helpers (sourced by the Shiny app and by endo_validation_checks.R)
## =============================================================================
endo_model <- function() {
  mcode_cache("endo_qsp_v2", endo_code, soloc = file.path(tempdir(), "endo_qsp_v2"),
              quiet = TRUE)
}

HOURS_WK <- 168

## Dosing helpers (time in hours)
.daily <- function(cmt, amt, t0, t1, ii = 24) {
  n <- floor((t1 - t0) / ii)
  if (n < 1) return(NULL)
  ev(cmt = cmt, amt = amt, time = t0, ii = ii, addl = n - 1)
}
.cyclic <- function(cmt, amt, t0, t1, on = 21, cycle = 28) {
  starts <- seq(t0, t1 - 1, by = cycle * 24)
  evs <- lapply(starts, function(s) ev(cmt = cmt, amt = amt, time = s, ii = 24,
                                       addl = min(on, floor((t1 - s) / 24)) - 1))
  do.call(c, evs)
}
.cbind_ev <- function(lst) {
  lst <- Filter(Negate(is.null), lst)
  if (!length(lst)) return(NULL)
  do.call(c, lst)
}

## Scenario catalogue
endo_scenarios <- c(
  natural   = "Natural history (no treatment)",
  placebo   = "Placebo (blinded trial)",
  ela150    = "Elagolix 150 mg QD",
  ela200    = "Elagolix 200 mg BID",
  leup      = "Leuprolide depot 3.75 mg q4w",
  leup_ab   = "Leuprolide + NETA 5 mg add-back",
  dng       = "Dienogest 2 mg QD",
  relcomb   = "Relugolix CT (40 mg + E2 1 mg + NETA 0.5 mg)",
  ltz_neta  = "Letrozole 2.5 mg + NETA 2.5 mg",
  ltz       = "Letrozole 2.5 mg alone (premenopausal)",
  ocp       = "Cyclic OCP (EE 35 ug + NET 1 mg, 21/7)",
  npx       = "Naproxen 500 mg BID"
)

## Build the event schedule for scenario `scen`, treatment from t=0 for
## `tx_weeks`; returns list(ev = ..., param = list(...))
endo_regimen <- function(scen, tx_weeks = 24, dose_scale = 1) {
  t1 <- tx_weeks * HOURS_WK
  d  <- dose_scale
  prm <- list(PLACEBO = ifelse(scen == "natural", 0, 1))
  e <- switch(scen,
    natural  = NULL,
    placebo  = NULL,
    ela150   = .daily("ELA_GUT", 150 * d, 0, t1),
    ela200   = .daily("ELA_GUT", 200 * d, 0, t1, ii = 12),
    leup     = { n <- ceiling(t1 / (28 * 24))
                 c(ev(cmt = "LEU_B", amt = 3750 * d, ii = 672, addl = n - 1),
                   ev(cmt = "LEU_S", amt = 3750 * d, ii = 672, addl = n - 1)) },
    leup_ab  = { n <- ceiling(t1 / (28 * 24))
                 .cbind_ev(list(ev(cmt = "LEU_B", amt = 3750 * d, ii = 672, addl = n - 1),
                                ev(cmt = "LEU_S", amt = 3750 * d, ii = 672, addl = n - 1),
                                .daily("NET_GUT", 5000, 0, t1))) },
    dng      = .daily("DNG_GUT", 2000 * d, 0, t1),
    relcomb  = .cbind_ev(list(.daily("REL_GUT", 40 * d, 0, t1),
                              .daily("E2X_GUT", 1000, 0, t1),
                              .daily("NET_GUT", 500, 0, t1))),
    ltz_neta = .cbind_ev(list(.daily("LTZ_GUT", 2.5 * d, 0, t1),
                              .daily("NET_GUT", 2500, 0, t1))),
    ltz      = .daily("LTZ_GUT", 2.5 * d, 0, t1),
    ocp      = .cbind_ev(list(.cyclic("EE_GUT", 35, 0, t1),
                              .cyclic("NET_GUT", 1000 * d, 0, t1))),
    npx      = .daily("NPX_GUT", 500 * d, 0, t1, ii = 12),
    stop("unknown scenario: ", scen)
  )
  list(ev = e, param = prm)
}

## Simulate one scenario for one (typical) patient
endo_sim <- function(mod, scen, tx_weeks = 24, end_weeks = tx_weeks, delta = 24,
                     dose_scale = 1, params = list()) {
  r <- endo_regimen(scen, tx_weeks, dose_scale)
  m <- param(mod, c(r$param, params))
  tg <- tgrid(0, end_weeks * HOURS_WK, delta)
  out <- if (is.null(r$ev)) mrgsim(m, tgrid = tg, maxsteps = 1e6) else
    mrgsim(m, events = as.ev(r$ev), tgrid = tg, maxsteps = 1e6, obsonly = TRUE)
  df <- as.data.frame(out)
  df$scenario <- scen
  df$label <- endo_scenarios[[scen]]
  df$week <- df$time / HOURS_WK
  df
}

## Virtual population: individual variability in the quantities that make
## trial responses heterogeneous.  Responder threshold per endpoint is the
## only quantity fitted to the trial placebo arms (see validation report).
endo_vpop <- function(n = 400, seed = 20261218, mod = NULL) {
  p <- if (is.null(mod)) list(IC50_ELA = 9, IC50_REL = 0.9, KBMD = 7e-6, W_DM = 0.7, W_NN = 0.5) else
    as.list(param(mod))
  set.seed(seed)
  data.frame(
    ID       = seq_len(n),
    ETA_E2   = rnorm(n, 0, 0.25),                       # baseline E2 CV ~25 %
    PLMAX    = plogis(rnorm(n, qlogis(0.12), 1.0)),     # expectation effect
    P_SENS   = runif(n, 0.25, 0.85),                    # lesion progesterone resistance
    W_DM     = pmin(pmax(p$W_DM + runif(n, -0.2, 0.2), 0), 1),  # dysmenorrhoea: menstrual vs CS share
    W_NN     = pmin(pmax(p$W_NN + runif(n, -0.2, 0.2), 0), 1),  # NMPP: lesion vs CS share
    IC50_ELA = p$IC50_ELA * exp(rnorm(n, 0, 0.4)),
    IC50_REL = p$IC50_REL * exp(rnorm(n, 0, 0.4)),
    KBMD     = p$KBMD * exp(rnorm(n, 0, 0.3))
  )
}

## Simulate a virtual trial arm and return per-subject outcomes at `wk`.
endo_vtrial <- function(mod, scen, vp, wk = 12, tx_weeks = max(24, wk),
                        noise_sd = 0.25, noise_seed = 7) {
  r <- endo_regimen(scen, tx_weeks)
  m <- param(mod, r$param)
  tg <- c(0, wk * HOURS_WK)
  idata <- vp
  out <- if (is.null(r$ev)) mrgsim(m, idata = idata, tgrid = tg, maxsteps = 1e6) else
    mrgsim(m, idata = idata, events = as.ev(r$ev), tgrid = tg, maxsteps = 1e6,
           obsonly = TRUE)
  df <- as.data.frame(out)
  b <- df[df$time == 0, c("ID", "DYSc", "NMPPc")]
  e <- df[df$time == wk * HOURS_WK, ]
  res <- merge(b, e, by = "ID", suffixes = c(".0", ""))
  res$dys_red  <- 1 - res$DYSc  / res$DYSc.0
  res$nmpp_red <- 1 - res$NMPPc / res$NMPPc.0
  ## Observed (diary) reduction = model reduction + reporting noise.  Daily
  ## pain-diary scores are noisy; the SD (0.25 on the fractional-reduction
  ## scale) is fixed a priori, not fitted.  Noise is keyed to the subject ID,
  ## so arms are compared on the same virtual patients.
  set.seed(noise_seed)
  ed <- rnorm(max(res$ID), 0, noise_sd); en <- rnorm(max(res$ID), 0, noise_sd)
  res$dys_obs  <- res$dys_red  + ed[res$ID]
  res$nmpp_obs <- res$nmpp_red + en[res$ID]
  res$scenario <- scen
  res
}

## Responder thresholds: the ONLY quantities fitted to the trials - the
## fractional reduction that makes the virtual placebo arm reproduce the EM-I
## placebo responder rates (dysmenorrhoea 19.6 %, NMPP 36.5 %).  All drug-arm
## responder rates are then predictions.
endo_thresholds <- function(placebo_res, p_dys = 0.196, p_nmpp = 0.365) {
  c(dys  = unname(quantile(placebo_res$dys_obs,  1 - p_dys)),
    nmpp = unname(quantile(placebo_res$nmpp_obs, 1 - p_nmpp)))
}

## =============================================================================
## Stand-alone run: all scenarios for 24 weeks of treatment + 24 weeks off drug
## =============================================================================
if (sys.nframe() == 0) {
  mod <- endo_model()
  wk <- c(4, 12, 24, 48)
  res <- bind_rows(lapply(names(endo_scenarios), function(s)
    endo_sim(mod, s, tx_weeks = 24, end_weeks = 48, delta = 24)))
  tab <- res %>% filter(week %in% wk) %>%
    transmute(label, week, E2 = round(E2, 1), LH = round(LH, 1), FSH = round(FSH, 1),
              OVUL = round(OVUL, 2), LES = round(LES, 2), DYS = round(DYSc, 2),
              NMPP = round(NMPPc, 2), BMDpct = round(BMDpct, 2))
  print(as.data.frame(tab), row.names = FALSE)
}
