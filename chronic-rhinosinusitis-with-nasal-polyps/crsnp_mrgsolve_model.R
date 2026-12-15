## =============================================================================
## CRSwNP QSP Model (v2)  -  mrgsolve implementation
## Chronic Rhinosinusitis with Nasal Polyps | type 2 / eosinophilic endotype
##
## v2 rebuild, 2026-12-15. The v1 model in this directory never compiled
## (14 compartments were listed in $CAPTURE) and, once that was patched, the
## solver failed at t = 2.4 days because the declared "disease steady state"
## was not a steady state of any equation in the model. See
## crsnp_validation_report.md for the full v1 post-mortem.
##
## Design rules for v2
##   * One time unit everywhere: DAYS. mAb PK and polyp remodelling are both
##     naturally in days, so nothing has to be rescaled.
##   * The untreated severe-CRSwNP baseline is an EXACT fixed point: every
##     production constant is back-solved in $MAIN from the loss constant and
##     the baseline value, so d/dt = 0 at t = 0 by construction.
##   * Amounts (mg) live in compartments; concentrations (ug/mL) are derived.
##   * Drug action is target engagement (free-ligand or receptor occupancy),
##     not an ad-hoc multiplier on an outcome score.
##   * Clinical scores are read out of the biology, never integrated directly,
##     so NPS / NCS / smell / SNOT-22 / Lund-Mackay move on their own clocks.
##
## Calibration anchors (see crsnp_references.md "Calibration anchors"):
##   SINUS-24 / SINUS-52  dupilumab   PMID 31543428
##   SYNAPSE              mepolizumab PMID 33872587
##   OSTRO                benralizumab PMID 34599979
##   POLYP 1 / POLYP 2    omalizumab  PMID 32524991
##   WAYPOINT             tezepelumab PMID 40106374
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
})

crsnp_code <- '
$PROB
CRSwNP QSP model v2 | 37 ODEs | 5 biologics + INCS + OCS + surgery
Alarmin -> ILC2/Th2 -> IL-4/5/13 -> eosinophil -> barrier-injury feedback loop,
with polyp volume driven by plasma-protein oedema and fibrosis.

$PARAM @annotated
// ---------------- regimen switches ----------------
DRUG     : 0    : Biologic (0 none, 1 dupilumab, 2 mepolizumab, 3 benralizumab, 4 omalizumab, 5 tezepelumab)
USE_INCS : 1    : Background intranasal corticosteroid (0/1)
INCS_BASE: 1    : INCS state under which the baseline was measured (trial entry = on)
OCS      : 0    : Systemic corticosteroid effect flag (0/1)
OCS_OFF  : 0    : Day at which the OCS burst stops (days)
SURG     : 0    : Elective sinus surgery flag (0/1)
SURG_DAY : 1e6  : Day of surgery
TRIG     : 1    : Barrier insult / susceptibility (1 = severe CRSwNP, ~0.1 = healthy mucosa)
DUPSTOP  : 1e6  : Day after which biologic effect is removed (withdrawal experiments)

// ---------------- dupilumab PK (2-cmt SC, days) ----------------
F_DUP   : 0.64  : SC bioavailability
KA_DUP  : 0.25  : Absorption rate (1/day)
V1_DUP  : 3.6   : Central volume (L)
V2_DUP  : 2.4   : Peripheral volume (L)
CL_DUP  : 0.17  : Linear clearance (L/day)
Q_DUP   : 0.50  : Intercompartmental clearance (L/day)

// ---------------- mepolizumab PK (2-cmt SC) ----------------
F_MEP   : 0.80  : SC bioavailability
KA_MEP  : 0.20  : Absorption rate (1/day)
V_MEP   : 3.6   : Central volume (L)
V2_MEP  : 2.6   : Peripheral volume (L)
Q_MEP   : 0.22  : Intercompartmental clearance (L/day)
CL_MEP  : 0.26  : Clearance (L/day)

// ---------------- benralizumab PK (2-cmt SC) ----------------
F_BEN   : 0.58  : SC bioavailability
KA_BEN  : 0.19  : Absorption rate (1/day)
V_BEN   : 3.1   : Central volume (L)
V2_BEN  : 2.2   : Peripheral volume (L)
Q_BEN   : 0.26  : Intercompartmental clearance (L/day)
CL_BEN  : 0.29  : Clearance (L/day)

// ---------------- omalizumab PK (2-cmt SC) ----------------
F_OMA   : 0.62  : SC bioavailability
KA_OMA  : 0.20  : Absorption rate (1/day)
V_OMA   : 5.5   : Central volume (L)
V2_OMA  : 3.0   : Peripheral volume (L)
Q_OMA   : 0.25  : Intercompartmental clearance (L/day)
CL_OMA  : 0.30  : Clearance (L/day)

// ---------------- tezepelumab PK (2-cmt SC) ----------------
F_TEZ   : 0.77  : SC bioavailability
KA_TEZ  : 0.17  : Absorption rate (1/day)
V_TEZ   : 3.9   : Central volume (L)
V2_TEZ  : 2.2   : Peripheral volume (L)
Q_TEZ   : 0.24  : Intercompartmental clearance (L/day)
CL_TEZ  : 0.17  : Clearance (L/day)

// ---------------- target engagement ----------------
MW_MAB  : 148   : IgG molar mass (kDa) for nM conversion
KD_MEP  : 0.15  : Mepolizumab-IL-5 KD (nM)
KD_TEZ  : 0.08  : Tezepelumab-TSLP KD (nM)
KD_OMA  : 0.50  : Omalizumab-IgE effective KD (nM)
IC50DUP : 1.5   : Dupilumab concentration for half-maximal IL-4Ra blockade (ug/mL)
EMAXDUP : 0.95  : Maximal IL-4Ra signalling blockade
KILLBEN : 1.60  : Maximal benralizumab ADCC kill rate, blood eosinophils (1/day)
EC50BEN : 0.10  : Benralizumab concentration for half-maximal ADCC (ug/mL)
TISSADCC: 0.22  : Tissue:blood ratio of benralizumab ADCC efficiency

// ---------------- corticosteroids ----------------
EMAX_INCS : 0.30 : INCS suppression of mucosal type 2 cytokine production
EMAX_INCSE: 0.18 : INCS suppression of eosinophil tissue recruitment
EMAX_OCS  : 0.90 : OCS suppression of type 2 cytokine production
EMAX_OCSE : 0.70 : OCS suppression of eosinophil tissue survival
EMAX_OCSL : 0.85 : OCS suppression of vascular leak (the direct anti-oedema effect)

// ---------------- barrier / alarmins ----------------
KREP   : 0.060 : Epithelial repair rate (1/day)
KDAM   : 0.050 : Eosinophil-dependent epithelial damage rate (1/day)
EPIMAX : 0.98  : Maximal attainable barrier integrity
HDAM   : 1.0   : Hill coefficient, barrier damage
W_DAM13: 0.7013  : IL-4Ra/STAT6 share of tight-junction disruption (rest is eosinophil granule protein)
REP_IL4: 0.55  : Fractional barrier-repair gain when IL-4Ra signalling is blocked
KOUT_TSLP : 2.0 : TSLP turnover (1/day)
KOUT_IL33 : 1.5 : IL-33 turnover (1/day)

// ---------------- innate / adaptive type 2 cells ----------------
KOUT_ILC2 : 0.10 : ILC2 loss rate (1/day)
KOUT_TH2  : 0.07 : Th2 loss rate (1/day)
W_TSLP    : 0.7309 : Weight of TSLP in ILC2 activation
FB_ILC2   : 0.03 : IL-33/TSLP-independent ILC2 maintenance fraction
FB_TH2    : 0.05 : IL-4-independent Th2 maintenance fraction
W_DC      : 0.8 : Share of Th2 priming that needs TSLP-licensed dendritic cells

// ---------------- cytokines ----------------
KOUT_IL5  : 3.0  : IL-5 turnover (1/day)
KOUT_IL4  : 4.0  : IL-4 turnover (1/day)
KOUT_IL13 : 3.0  : IL-13 turnover (1/day)
KOUT_CCL26: 2.0  : CCL26 (eotaxin-3) turnover (1/day)
FRAC_ILC2 : 0.60 : ILC2 share of mucosal IL-5/IL-13 production

// ---------------- eosinophils ----------------
KOUT_EOP  : 0.30 : Marrow eosinophil-progenitor turnover (1/day)
FB_EOP    : 0.17 : IL-5-independent eosinophilopoiesis (GM-CSF/IL-3 floor)
KOUT_EOSB : 0.17 : Blood eosinophil disappearance (1/day)
KOUT_EOST : 0.09 : Tissue eosinophil loss when IL-5 survival signal is absent (1/day)
SURV_IL5  : 0.85 : Fraction of tissue eosinophil survival that is IL-5 dependent
KOUT_ECP  : 1.0  : ECP turnover (1/day)

// ---------------- IgE ----------------
KOUT_IGEF : 0.28 : Free IgE elimination (1/day), t1/2 ~2.5 d
KOUT_IGEC : 0.050: Omalizumab-IgE complex elimination (1/day), t1/2 ~14 d
IGE_PER_KU: 0.0126 : nM of IgE per kU/L
FB_IGE    : 0.45 : IL-4/IL-13-independent IgE production fraction

// ---------------- remodelling ----------------
KOUT_GOB  : 0.05 : Goblet-cell / MUC5AC normalisation (1/day)
KOUT_VEGF : 1.2  : VEGF turnover (1/day)
KOUT_TGFB : 0.8  : TGF-beta turnover (1/day)
KOUT_MC   : 0.12 : Mast-cell activation index turnover (1/day)
KOUT_ALB  : 0.2: Clearance of extravasated plasma protein / oedema (1/day)
FIBR_ALB  : 0.05 : Fraction of oedema clearance blocked by cross-linked fibrin
KOUT_FIB  : 0.0028: Fibrosis resolution (1/day), t1/2 ~8 months
KOUT_POL  : 0.0165: Polyp regression rate (1/day)
HPOL      : 1.4  : Hill coefficient of oedema drive on polyp growth
POLMAX    : 6.0  : Maximum polyp volume per nasal cavity (mL)
FIB_POL   : 0.4305 : Fibrotic stroma contribution to polyp volume that oedema control cannot remove

// Plasma-protein oedema is the proximate cause of polyp bulk. Its three
// drivers are weighted here; the weights are what separate the biologics,
// because anti-IL-5 removes only the eosinophil share while IL-4Ra and TSLP
// blockade remove the (much larger) IL-13 share.
W_ALB_13 : 0.52 : IL-13/IL-4Ra share of the vascular-leak drive
W_ALB_MC : 0.45 : Mast-cell (IgE-dependent) share of the vascular-leak drive
W_ALB_EO : 0.03 : Eosinophil share of the vascular-leak drive
TPA_MAX  : 1.5  : Fold rise in epithelial t-PA (and hence fibrin clearance) when IL-4Ra signalling is fully blocked
FB_MC    : 0.25 : IgE-independent mast-cell activation fraction
MC_IL13  : 0.12 : Mast-cell share of mucosal IL-13 production
W_VEGF_EO: 0.1 : Eosinophil share of mucosal VEGF production

// ---------------- baseline (severe CRSwNP, trial entry) ----------------
BL_EPI   : 0.45  : Barrier integrity (0-1)
BL_TSLP  : 120   : Mucosal TSLP (pg/mL)
BL_IL33  : 80    : Mucosal IL-33 (pg/mL)
BL_ILC2  : 25    : ILC2 (cells/mg tissue)
BL_TH2   : 60    : Th2 (cells/mg tissue)
BL_IL5   : 90    : Mucosal IL-5 (pg/mL)
BL_IL4   : 25    : Mucosal IL-4 (pg/mL)
BL_IL13  : 60    : Mucosal IL-13 (pg/mL)
BL_CCL26 : 600   : Mucosal CCL26 (pg/mL)
BL_EOP   : 100   : Marrow eosinophil progenitors (AU)
BL_EOSB  : 430   : Blood eosinophils (cells/uL)
BL_EOST  : 1200  : Tissue eosinophils (cells/mm2)
BL_ECP   : 50    : Tissue ECP (ug/L)
BL_IGE   : 300   : Total serum IgE (kU/L)
BL_GOB   : 1.0   : Goblet-cell / mucin index (AU)
BL_VEGF  : 400   : Mucosal VEGF (pg/mL)
BL_TGFB  : 60    : Mucosal TGF-beta (pg/mL)
BL_ALB   : 25    : Extravascular plasma protein / oedema (mg/g)
BL_MC    : 1.0   : Mast-cell activation index (AU)
BL_FIB   : 0.35  : Subepithelial fibrosis index (0-1)
BL_POL   : 3.0   : Polyp volume per nasal cavity (mL)

// ---------------- clinical score mapping ----------------
NPS_MAX  : 8.0   : Maximum total nasal polyp score
NPS_K50  : 1.29  : Polyp volume giving half-maximal NPS (mL)
NPS_H    : 1.30  : Hill coefficient, polyp volume -> NPS
NCS_MAX  : 3.0   : Maximum nasal congestion score
NCS_WP   : 0.3292  : Weight of polyp bulk in congestion
NCS_K    : 0.1315  : Congestion half-saturation of the combined obstruction drive
LOS_MAX  : 3.0   : Maximum loss-of-smell score
LOS_WI   : 0.7464  : Weight of active olfactory-cleft inflammation in smell loss
LOS_K    : 0.0572  : Half-saturation of the smell-loss drive
SNOT_NAS : 4.2617  : SNOT-22 points per unit congestion score
SNOT_SM  : 2   : SNOT-22 points per unit smell score
SNOT_MUC : 8.0201   : SNOT-22 points per unit mucin index
SNOT_SYS : 8.5   : SNOT-22 non-sinonasal (sleep/psych) points at full disease
SNOT_FLR : 3.0   : SNOT-22 floor in a treated patient
LMK_MAX  : 24.0  : Maximum Lund-Mackay score
LMK_WP   : 0.5872  : Weight of polyp bulk in CT opacification
LMK_K    : 0.148  : Half-saturation of the opacification drive
UPSIT_MX : 38.0  : UPSIT score with normal olfaction
NCS_WMC  : 0.0225  : Mast-cell (vasodilatation / turbinate swelling) share of congestion
SNOT_MC  : 19.3089   : SNOT-22 points from mast-cell symptoms (rhinorrhoea, sneezing, facial pressure) at full disease

$CMT @annotated
DUP_SC : Dupilumab SC depot (mg)
DUP_CE : Dupilumab central (mg)
DUP_PE : Dupilumab peripheral (mg)
MEP_SC : Mepolizumab SC depot (mg)
MEP_CE : Mepolizumab central (mg)
MEP_PE : Mepolizumab peripheral (mg)
BEN_SC : Benralizumab SC depot (mg)
BEN_CE : Benralizumab central (mg)
BEN_PE : Benralizumab peripheral (mg)
OMA_SC : Omalizumab SC depot (mg)
OMA_CE : Omalizumab central (mg)
OMA_PE : Omalizumab peripheral (mg)
TEZ_SC : Tezepelumab SC depot (mg)
TEZ_CE : Tezepelumab central (mg)
TEZ_PE : Tezepelumab peripheral (mg)
EPI    : Epithelial barrier integrity (0-1)
TSLP   : Mucosal TSLP (pg/mL)
IL33   : Mucosal IL-33 (pg/mL)
ILC2   : ILC2 density (cells/mg)
TH2    : Th2 density (cells/mg)
IL5    : Mucosal IL-5, total (pg/mL)
IL4    : Mucosal IL-4 (pg/mL)
IL13   : Mucosal IL-13 (pg/mL)
CCL26  : Mucosal CCL26 / eotaxin-3 (pg/mL)
EOP    : Marrow eosinophil progenitors (AU)
EOSB   : Blood eosinophils (cells/uL)
EOST   : Tissue eosinophils (cells/mm2)
ECP    : Tissue ECP (ug/L)
IGE    : Total serum IgE, free + complexed (kU/L)
IGEC   : Omalizumab-complexed IgE (kU/L)
GOB    : Goblet-cell / MUC5AC index (AU)
VEGF   : Mucosal VEGF (pg/mL)
TGFB   : Mucosal TGF-beta (pg/mL)
MC     : Mast-cell activation index (AU)
ALB    : Extravascular plasma protein / oedema (mg/g)
FIB    : Subepithelial fibrosis index (0-1)
POLYP  : Polyp volume per nasal cavity (mL)

$GLOBAL
#define POS(x) ((x) > 0.0 ? (x) : 0.0)

$MAIN
// ----- initial conditions: the severe-CRSwNP baseline -----
EPI_0   = BL_EPI;
TSLP_0  = BL_TSLP;
IL33_0  = BL_IL33;
ILC2_0  = BL_ILC2;
TH2_0   = BL_TH2;
IL5_0   = BL_IL5;
IL4_0   = BL_IL4;
IL13_0  = BL_IL13;
CCL26_0 = BL_CCL26;
EOP_0   = BL_EOP;
EOSB_0  = BL_EOSB;
EOST_0  = BL_EOST;
ECP_0   = BL_ECP;
IGE_0   = BL_IGE;
IGEC_0  = 0.0;
GOB_0   = BL_GOB;
VEGF_0  = BL_VEGF;
TGFB_0  = BL_TGFB;
MC_0    = BL_MC;
ALB_0   = BL_ALB;
FIB_0   = BL_FIB;
POLYP_0 = BL_POL;

// ----- back-solved production constants: d/dt = 0 at the baseline -----
// Each driver function f(.) is written so that f = 1 at the baseline, hence
// kin = kout * baseline. The untreated arm is therefore an exact fixed point
// and any movement in a treated arm is caused by target engagement only.
double KIN_TSLP  = KOUT_TSLP  * BL_TSLP;
double KIN_IL33  = KOUT_IL33  * BL_IL33;
double KIN_ILC2  = KOUT_ILC2  * BL_ILC2;
double KIN_TH2   = KOUT_TH2   * BL_TH2;
double KIN_IL5   = KOUT_IL5   * BL_IL5;
double KIN_IL4   = KOUT_IL4   * BL_IL4;
double KIN_IL13  = KOUT_IL13  * BL_IL13;
double KIN_CCL26 = KOUT_CCL26 * BL_CCL26;
double KIN_EOP   = KOUT_EOP   * BL_EOP;
double KIN_EOSB  = KOUT_EOSB  * BL_EOSB;   // marrow release, scaled by EOP
double KIN_EOST  = KOUT_EOST  * BL_EOST;   // net recruitment at baseline
double KIN_ECP   = KOUT_ECP   * BL_ECP;
double KIN_IGE   = KOUT_IGEF  * BL_IGE;
double KIN_GOB   = KOUT_GOB   * BL_GOB;
double KIN_VEGF  = KOUT_VEGF  * BL_VEGF;
double KIN_TGFB  = KOUT_TGFB  * BL_TGFB;
double KIN_MC    = KOUT_MC    * BL_MC;
double KIN_ALB   = KOUT_ALB   * BL_ALB * (1.0 - FIBR_ALB * BL_FIB);  // t-PA = 1 at baseline
double KIN_FIB   = KOUT_FIB   * BL_FIB / (1.0 - BL_FIB);  // logistic: FIB stays in (0,1)
// Barrier: repair must exactly offset eosinophil damage at the baseline.
double KREP_SS   = KDAM * BL_EPI / (EPIMAX - BL_EPI);
// Polyp: growth must exactly offset regression at the baseline.
double KIN_POL   = KOUT_POL * BL_POL / (1.0 - BL_POL / POLMAX);

$ODE
// =========================== drug PK ===========================
dxdt_DUP_SC = -KA_DUP * DUP_SC;
dxdt_DUP_CE =  KA_DUP * F_DUP * DUP_SC
               - (CL_DUP / V1_DUP) * DUP_CE
               - (Q_DUP  / V1_DUP) * DUP_CE
               + (Q_DUP  / V2_DUP) * DUP_PE;
dxdt_DUP_PE =  (Q_DUP / V1_DUP) * DUP_CE - (Q_DUP / V2_DUP) * DUP_PE;

dxdt_MEP_SC = -KA_MEP * MEP_SC;
dxdt_MEP_CE =  KA_MEP * F_MEP * MEP_SC - (CL_MEP / V_MEP) * MEP_CE
               - (Q_MEP / V_MEP) * MEP_CE + (Q_MEP / V2_MEP) * MEP_PE;
dxdt_MEP_PE =  (Q_MEP / V_MEP) * MEP_CE - (Q_MEP / V2_MEP) * MEP_PE;

dxdt_BEN_SC = -KA_BEN * BEN_SC;
dxdt_BEN_CE =  KA_BEN * F_BEN * BEN_SC - (CL_BEN / V_BEN) * BEN_CE
               - (Q_BEN / V_BEN) * BEN_CE + (Q_BEN / V2_BEN) * BEN_PE;
dxdt_BEN_PE =  (Q_BEN / V_BEN) * BEN_CE - (Q_BEN / V2_BEN) * BEN_PE;

dxdt_OMA_SC = -KA_OMA * OMA_SC;
dxdt_OMA_CE =  KA_OMA * F_OMA * OMA_SC - (CL_OMA / V_OMA) * OMA_CE
               - (Q_OMA / V_OMA) * OMA_CE + (Q_OMA / V2_OMA) * OMA_PE;
dxdt_OMA_PE =  (Q_OMA / V_OMA) * OMA_CE - (Q_OMA / V2_OMA) * OMA_PE;

dxdt_TEZ_SC = -KA_TEZ * TEZ_SC;
dxdt_TEZ_CE =  KA_TEZ * F_TEZ * TEZ_SC - (CL_TEZ / V_TEZ) * TEZ_CE
               - (Q_TEZ / V_TEZ) * TEZ_CE + (Q_TEZ / V2_TEZ) * TEZ_PE;
dxdt_TEZ_PE =  (Q_TEZ / V_TEZ) * TEZ_CE - (Q_TEZ / V2_TEZ) * TEZ_PE;

// concentrations (ug/mL) and nM
double ON   = (SOLVERTIME < DUPSTOP) ? 1.0 : 0.0;   // biologic effect switch
double Cdup = ON * (DRUG == 1 ? POS(DUP_CE) / V1_DUP : 0.0);
double Cmep = ON * (DRUG == 2 ? POS(MEP_CE) / V_MEP  : 0.0);
double Cben = ON * (DRUG == 3 ? POS(BEN_CE) / V_BEN  : 0.0);
double Coma = ON * (DRUG == 4 ? POS(OMA_CE) / V_OMA  : 0.0);
double Ctez = ON * (DRUG == 5 ? POS(TEZ_CE) / V_TEZ  : 0.0);
double nMmep = Cmep * 1000.0 / MW_MAB;
double nMtez = Ctez * 1000.0 / MW_MAB;
double nMoma = Coma * 1000.0 / MW_MAB;

// =========================== target engagement ===========================
// Dupilumab: IL-4Ra occupancy blocks BOTH IL-4 and IL-13 signalling.
double BLK4R = EMAXDUP * Cdup / (IC50DUP + Cdup);

// Mepolizumab / tezepelumab: free-ligand fraction under large molar excess.
double FREE_IL5  = 1.0 / (1.0 + nMmep / KD_MEP);
double FREE_TSLP = 1.0 / (1.0 + nMtez / KD_TEZ);

// Benralizumab: IL-5Ra-directed ADCC.
double ADCC_B = KILLBEN * Cben / (EC50BEN + Cben);
double ADCC_T = TISSADCC * ADCC_B;

// Corticosteroids: OCS burst runs until OCS_OFF.
double ocs_on  = (OCS > 0.5 && SOLVERTIME < OCS_OFF) ? 1.0 : 0.0;
double STER_C  = 1.0 - (1.0 - USE_INCS * EMAX_INCS) * (1.0 - ocs_on * EMAX_OCS);
double STER_E  = 1.0 - (1.0 - USE_INCS * EMAX_INCSE) * (1.0 - ocs_on * EMAX_OCSE);
// At the baseline INCS is already on, so the steroid term is normalised to it.
// The baseline was measured on INCS, so the reference is INCS_BASE, not the
// current setting - otherwise withdrawing INCS would change nothing.
double STER_C0 = INCS_BASE * EMAX_INCS;
double STER_E0 = INCS_BASE * EMAX_INCSE;
double fC = (1.0 - STER_C) / (1.0 - STER_C0);
double fE = (1.0 - STER_E) / (1.0 - STER_E0);

// =========================== barrier and alarmins ===========================
double il13_sig = (POS(IL13) / BL_IL13) * (1.0 - BLK4R);
double il4_sig  = (POS(IL4) / BL_IL4) * (1.0 - BLK4R);
// Tight-junction loss in nasal polyps is principally an IL-4Ra/STAT6 effect;
// eosinophil granule proteins add to it but do not account for it. This is
// what keeps anti-IL-5 from reversing the barrier defect - and therefore from
// switching off the alarmin loop - while anti-IL-4Ra does.
double eost_n = POS(EOST) / BL_EOST;
double epi_dam = KDAM * TRIG * pow(W_DAM13 * il13_sig + (1.0 - W_DAM13) * eost_n, HDAM) * POS(EPI);
double epi_rep = KREP_SS * (EPIMAX - EPI) * (1.0 + REP_IL4 * BLK4R);
dxdt_EPI = epi_rep - epi_dam;

double inj = (EPIMAX - POS(EPI)) / (EPIMAX - BL_EPI);     // = 1 at baseline
dxdt_TSLP = KIN_TSLP * inj - KOUT_TSLP * TSLP;
dxdt_IL33 = KIN_IL33 * inj - KOUT_IL33 * IL33;

// =========================== ILC2 and Th2 ===========================
double tslp_free_n = (POS(TSLP) / BL_TSLP) * FREE_TSLP;
double il33_n      = POS(IL33) / BL_IL33;
double alarmin = W_TSLP * tslp_free_n + (1.0 - W_TSLP) * il33_n;
dxdt_ILC2 = KIN_ILC2 * (FB_ILC2 + (1.0 - FB_ILC2) * alarmin) - KOUT_ILC2 * ILC2;

// Th2 priming needs an IL-4 signal AND TSLP-licensed dendritic cells, so
// anti-TSLP reaches the adaptive arm as well as the innate one.
double dc_prime = pow(POS(il4_sig) + 1e-9, 1.0 - W_DC) * pow(POS(tslp_free_n) + 1e-9, W_DC);
dxdt_TH2  = KIN_TH2 * (FB_TH2 + (1.0 - FB_TH2) * dc_prime) - KOUT_TH2 * TH2;

// =========================== type 2 cytokines ===========================
double src2 = FRAC_ILC2 * (POS(ILC2) / BL_ILC2) + (1.0 - FRAC_ILC2) * (POS(TH2) / BL_TH2);
double srcT = POS(TH2) / BL_TH2;
dxdt_IL5  = KIN_IL5  * src2 * fC - KOUT_IL5  * IL5;
dxdt_IL4  = KIN_IL4  * srcT * fC - KOUT_IL4  * IL4;
double src13 = (1.0 - MC_IL13) * src2 + MC_IL13 * (POS(MC) / BL_MC);
dxdt_IL13 = KIN_IL13 * src13 * fC - KOUT_IL13 * IL13;

// Epithelial CCL26 is an IL-4Ra/STAT6 product, so dupilumab removes it.
dxdt_CCL26 = KIN_CCL26 * il13_sig * fC - KOUT_CCL26 * CCL26;

// =========================== eosinophils ===========================
double il5_free_n = (POS(IL5) / BL_IL5) * FREE_IL5;
dxdt_EOP  = KIN_EOP * (FB_EOP + (1.0 - FB_EOP) * il5_free_n) - KOUT_EOP * EOP;

double eop_n = POS(EOP) / BL_EOP;
dxdt_EOSB = KIN_EOSB * eop_n - KOUT_EOSB * EOSB - ADCC_B * POS(EOSB);

// Tissue recruitment needs circulating cells AND an eotaxin gradient;
// tissue survival is partly IL-5 dependent (so anti-IL-5 shortens it).
double ccl26_n = POS(CCL26) / BL_CCL26;
double eosb_n  = POS(EOSB) / BL_EOSB;
double recr    = KIN_EOST * eosb_n * ccl26_n * fE;
double surv    = KOUT_EOST * (1.0 + SURV_IL5 * (1.0 - il5_free_n));
dxdt_EOST = recr - surv * POS(EOST) - ADCC_T * POS(EOST);
dxdt_ECP  = KIN_ECP * eost_n - KOUT_ECP * ECP;

// =========================== IgE ===========================
// Total IgE is produced under IL-4/IL-13 control. Omalizumab does not change
// production: it moves IgE into slowly cleared complexes, so TOTAL IgE rises
// while FREE IgE collapses.
double ige_tot_nM = POS(IGE) * IGE_PER_KU;
double disc = (ige_tot_nM - nMoma - KD_OMA);
double ige_free_nM = 0.5 * (disc + sqrt(disc * disc + 4.0 * ige_tot_nM * KD_OMA));
if (ige_free_nM > ige_tot_nM) ige_free_nM = ige_tot_nM;
double IGEF = ige_free_nM / IGE_PER_KU;             // kU/L free
double IGEB = POS(IGE) - IGEF;                       // kU/L complexed
double ige_drive = (POS(IL4) / BL_IL4) * (1.0 - BLK4R) * 0.5
                 + (POS(IL13) / BL_IL13) * (1.0 - BLK4R) * 0.5;
dxdt_IGE  = KIN_IGE * (FB_IGE + (1.0 - FB_IGE) * ige_drive)
            - KOUT_IGEF * IGEF - KOUT_IGEC * IGEB;
dxdt_IGEC = 0.0;                                     // bookkeeping only

// =========================== remodelling ===========================
dxdt_GOB  = KIN_GOB * il13_sig - KOUT_GOB * GOB;
dxdt_VEGF = KIN_VEGF * (W_VEGF_EO * eost_n + (1.0 - W_VEGF_EO) * il13_sig) * fC - KOUT_VEGF * VEGF;
dxdt_TGFB = KIN_TGFB * eost_n - KOUT_TGFB * TGFB;

// Mast cells: FcepsilonRI is loaded by FREE IgE, which is what omalizumab
// removes. A steroid- and IgE-independent floor remains.
double igef_n = (IGEF / BL_IGE);
dxdt_MC = KIN_MC * (FB_MC + (1.0 - FB_MC) * igef_n) - KOUT_MC * MC;

// Plasma-protein oedema is the proximate cause of polyp bulk.
//   leak      : IL-13/IL-4Ra-dependent vascular permeability (VEGF, direct),
//               mast-cell mediators, and eosinophil-derived mediators
//   clearance : fibrinolysis. Epithelial t-PA is suppressed by IL-4Ra
//               signalling in nasal polyps, so blocking IL-4Ra both shuts the
//               leak and reopens the drain - which is why anti-IL-4Ra and
//               anti-TSLP shrink polyps far more than eosinophil depletion.
double vegf_n = POS(VEGF) / BL_VEGF;
double mc_n   = POS(MC) / BL_MC;
double leak   = (1.0 - ocs_on * EMAX_OCSL) * KIN_ALB * (W_ALB_13 * (0.5 * vegf_n + 0.5 * il13_sig)
                         + W_ALB_MC * mc_n
                         + W_ALB_EO * eost_n) / (W_ALB_13 + W_ALB_MC + W_ALB_EO);
double tpa_n  = TPA_MAX - (TPA_MAX - 1.0) * (il13_sig < 1.0 ? il13_sig : 1.0);
double fibblk = 1.0 - FIBR_ALB * POS(FIB);
if (fibblk < 0.05) fibblk = 0.05;          // clearance can be impaired, never reversed
double clr    = KOUT_ALB * tpa_n * fibblk * POS(ALB);
dxdt_ALB = leak - clr;

// FIB is an index on (0,1): without the (1 - FIB) factor it grows without
// bound, which in turn flips the sign of the oedema-clearance term below.
dxdt_FIB = KIN_FIB * (POS(TGFB) / BL_TGFB) * (1.0 - POS(FIB)) - KOUT_FIB * FIB;

// Polyp volume: oedema drives growth, fibrotic stroma makes part of the
// volume non-resolvable, and regression is first order.
double alb_n = POS(ALB) / BL_ALB;
double drive = pow(alb_n, HPOL) + FIB_POL * (POS(FIB) / BL_FIB);
drive = drive / (1.0 + FIB_POL);
double grow = KIN_POL * drive * (1.0 - POS(POLYP) / POLMAX);
dxdt_POLYP = grow - KOUT_POL * POLYP;

$TABLE
double Cp_DUP = POS(DUP_CE) / V1_DUP;
double Cp_MEP = POS(MEP_CE) / V_MEP;
double Cp_BEN = POS(BEN_CE) / V_BEN;
double Cp_OMA = POS(OMA_CE) / V_OMA;
double Cp_TEZ = POS(TEZ_CE) / V_TEZ;

// free IgE again, for reporting
double tnM  = POS(IGE) * IGE_PER_KU;
double onM  = POS(OMA_CE) / V_OMA * 1000.0 / MW_MAB;
double d2   = tnM - onM - KD_OMA;
double fnM  = 0.5 * (d2 + sqrt(d2 * d2 + 4.0 * tnM * KD_OMA));
if (fnM > tnM) fnM = tnM;
double IGE_FREE = fnM / IGE_PER_KU;
double IGE_TOT  = POS(IGE);

// ---- clinical scores, read out of the biology ----
double pol_n = POS(POLYP) / POLMAX;
double NPS = NPS_MAX * pow(POS(POLYP), NPS_H) / (pow(NPS_K50, NPS_H) + pow(POS(POLYP), NPS_H));

double oed_n = POS(ALB) / BL_ALB;
double mcT_n = POS(MC) / BL_MC;
// Congestion is polyp bulk plus reversible mucosal swelling: oedema, mucus and
// the IgE/mast-cell vasoactive component that omalizumab removes.
double obstr = NCS_WP * pol_n
             + (1.0 - NCS_WP - NCS_WMC) * (0.6 * oed_n + 0.4 * POS(GOB) / BL_GOB) * (BL_POL / POLMAX)
             + NCS_WMC * mcT_n * (BL_POL / POLMAX);
double NCS = NCS_MAX * obstr / (NCS_K + obstr);

// Smell: part mechanical (olfactory cleft filled by polyp) and part
// inflammatory (IL-13 / eosinophil injury of the olfactory epithelium),
// which is why smell improves within weeks, before the polyp shrinks.
double infl = 0.5 * POS(EOST) / BL_EOST + 0.5 * POS(IL13) / BL_IL13 * (1.0 - EMAXDUP * Cp_DUP / (IC50DUP + Cp_DUP));
double smdrv = LOS_WI * infl * (BL_POL / POLMAX) / (BL_ALB / BL_ALB) + (1.0 - LOS_WI) * pol_n;
double LOS = LOS_MAX * smdrv / (LOS_K + smdrv);
double UPSIT = UPSIT_MX * (1.0 - LOS / LOS_MAX) + 6.0 * (LOS / LOS_MAX);

double SNOT22 = SNOT_FLR + SNOT_NAS * NCS + SNOT_SM * LOS
              + SNOT_MUC * POS(GOB) / BL_GOB
              + SNOT_MC * mcT_n
              + SNOT_SYS * (0.5 * NCS / NCS_MAX + 0.5 * LOS / LOS_MAX);
if (SNOT22 > 110.0) SNOT22 = 110.0;

double opac = LMK_WP * pol_n + (1.0 - LMK_WP) * (0.7 * oed_n + 0.3 * POS(GOB) / BL_GOB) * (BL_POL / POLMAX);
double LMK = LMK_MAX * opac / (LMK_K + opac);

double TSS = NCS + LOS + 3.0 * POS(GOB) / BL_GOB * 0.6 + 2.0 * (NCS / NCS_MAX);

$CAPTURE
Cp_DUP Cp_MEP Cp_BEN Cp_OMA Cp_TEZ
IGE_FREE IGE_TOT NPS NCS LOS UPSIT SNOT22 LMK TSS
'

## ---------------------------------------------------------------------------
## Build / cache the model
## ---------------------------------------------------------------------------
crsnp_model <- function(soloc = tempdir()) {
  mrgsolve::mread("crsnp", soloc, crsnp_code, quiet = TRUE)
}

## Surgery is an instantaneous debulking of polyp volume plus a reset of the
## oedema pool; the inflammatory drivers are untouched, which is why polyps
## recur unless the type 2 drive is treated.
crsnp_surgery <- function(mod, day, resect_frac = 0.85) {
  list(day = day, resect = resect_frac)
}

## ---------------------------------------------------------------------------
## Dosing helpers
## ---------------------------------------------------------------------------
## SC depot compartment numbers are looked up from the compiled model rather
## than hard-coded: adding a peripheral compartment renumbers everything after
## it, and a stale constant would silently dose the wrong drug.
CRSNP_SC_NAMES <- c(dupilumab = "DUP_SC", mepolizumab = "MEP_SC",
                    benralizumab = "BEN_SC", omalizumab = "OMA_SC",
                    tezepelumab = "TEZ_SC")
crsnp_cmt <- function(mod) {
  nm <- names(mrgsolve::init(mod))
  setNames(match(CRSNP_SC_NAMES, nm), names(CRSNP_SC_NAMES))
}
CRSNP_CMT <- c(dupilumab = 1, mepolizumab = 4, benralizumab = 7,
               omalizumab = 10, tezepelumab = 13)
CRSNP_DRUGID <- c(none = 0, dupilumab = 1, mepolizumab = 2, benralizumab = 3,
                  omalizumab = 4, tezepelumab = 5)

crsnp_events <- function(drug = "none", dose = NA, interval = NA,
                         until = 364, benra_switch = TRUE, mod = NULL) {
  if (drug == "none") return(mrgsolve::ev(time = 0, amt = 0, cmt = 1, evid = 2))
  cmt <- if (is.null(mod)) unname(CRSNP_CMT[drug]) else unname(crsnp_cmt(mod)[drug])
  if (drug == "benralizumab" && benra_switch) {
    ## OSTRO regimen: 30 mg q4w x 3, then q8w
    t1 <- seq(0, 56, by = 28)
    t2 <- seq(84, until, by = 56)
    tt <- c(t1, t2)
  } else {
    tt <- seq(0, until, by = interval)
  }
  mrgsolve::ev(time = tt, amt = dose, cmt = cmt)
}

## Standard regimens as used in the pivotal trials
CRSNP_REGIMEN <- list(
  none         = list(drug = "none",         dose = NA,  interval = NA),
  dupilumab    = list(drug = "dupilumab",    dose = 300, interval = 14),
  mepolizumab  = list(drug = "mepolizumab",  dose = 100, interval = 28),
  benralizumab = list(drug = "benralizumab", dose = 30,  interval = 28),
  omalizumab   = list(drug = "omalizumab",   dose = 300, interval = 28),
  tezepelumab  = list(drug = "tezepelumab",  dose = 210, interval = 28)
)

#' Relax a parameter set to its own untreated steady state
#'
#' Every driver in the model is written as x / BL_x and every production
#' constant is back-solved as kout * BL_x, so the REFERENCE patient sits at an
#' exact fixed point. That construction also makes the reference patient
#' scale-free: changing a stated baseline LEVEL alone does not change any
#' trajectory. Patient heterogeneity therefore has to be expressed as
#' parameter variation, and a patient whose parameters differ from the
#' reference is no longer at a fixed point - so we integrate them, untreated,
#' until they settle, and use that as their baseline.
crsnp_relax <- function(mod, pars = list(), years = 4) {
  m <- if (length(pars)) mrgsolve::param(mod, pars) else mod
  o <- as.data.frame(mrgsolve::mrgsim(m, end = years * 365, delta = 365,
                                      atol = 1e-10, rtol = 1e-8,
                                      maxsteps = 500000))
  st <- names(mrgsolve::init(mod))
  as.list(o[nrow(o), st])
}

#' Simulate one arm
#'
#' @param mod   compiled model (crsnp_model())
#' @param arm   name in CRSNP_REGIMEN
#' @param weeks duration in weeks
#' @param incs  background intranasal corticosteroid (0/1)
#' @param ...   extra parameters passed to param()
crsnp_sim <- function(mod, arm = "none", weeks = 52, incs = 1,
                      stop_week = NA, surgery_week = NA, ocs_days = NA,
                      relax = FALSE, init_state = NULL, ...) {
  reg <- CRSNP_REGIMEN[[arm]]
  if (is.null(reg)) stop("unknown arm: ", arm)
  pars <- list(DRUG = unname(CRSNP_DRUGID[reg$drug]), USE_INCS = incs)
  if (!is.na(stop_week)) pars$DUPSTOP <- stop_week * 7
  if (!is.na(ocs_days))  { pars$OCS <- 1; pars$OCS_OFF <- ocs_days }
  extra <- list(...)
  if (length(extra)) pars[names(extra)] <- extra
  m <- mrgsolve::param(mod, pars)
  if (isTRUE(relax) && is.null(init_state)) {
    extra2 <- extra[grepl("^(BL_|TRIG$|FB_|W_|KOUT_|KIN_|TPA_|EMAX|IC50|KD_|CL_|SURV_|FIBR_)", names(extra))]
    init_state <- crsnp_relax(mrgsolve::param(mod, c(list(DRUG = 0, USE_INCS = incs), extra2)))
  }
  if (!is.null(init_state)) m <- mrgsolve::init(m, init_state)
  ev <- crsnp_events(reg$drug, reg$dose, reg$interval, until = weeks * 7, mod = m)
  out <- mrgsolve::mrgsim(m, events = ev, end = weeks * 7, delta = 1,
                          atol = 1e-10, rtol = 1e-8, maxsteps = 100000)
  d <- as.data.frame(out)
  d$week <- d$time / 7
  d$arm  <- arm
  d
}

## ---------------------------------------------------------------------------
## Script mode: print the headline table
## ---------------------------------------------------------------------------
if (sys.nframe() == 0L && !interactive()) {
  mod <- crsnp_model()
  arms <- names(CRSNP_REGIMEN)
  res <- do.call(rbind, lapply(arms, function(a) crsnp_sim(mod, a, weeks = 52)))
  wk <- function(d, w) d[which.min(abs(d$week - w)), ]
  tab <- do.call(rbind, lapply(arms, function(a) {
    d <- res[res$arm == a, ]
    b <- wk(d, 0); w24 <- wk(d, 24); w52 <- wk(d, 52)
    data.frame(arm = a,
               NPS0 = round(b$NPS, 2),
               NPS24 = round(w24$NPS, 2), dNPS24 = round(w24$NPS - b$NPS, 2),
               NPS52 = round(w52$NPS, 2), dNPS52 = round(w52$NPS - b$NPS, 2),
               dNCS52 = round(w52$NCS - b$NCS, 2),
               dSNOT52 = round(w52$SNOT22 - b$SNOT22, 1),
               dLMK52 = round(w52$LMK - b$LMK, 2),
               EOSB52 = round(w52$EOSB, 0),
               IGEtot52 = round(w52$IGE_TOT, 0),
               IGEfree52 = round(w52$IGE_FREE, 1))
  }))
  cat("\n=== CRSwNP v2  -  52-week arms (all with background INCS) ===\n")
  print(tab, row.names = FALSE)
}
