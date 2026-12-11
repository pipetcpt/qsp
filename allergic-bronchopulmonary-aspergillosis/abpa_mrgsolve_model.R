## ===========================================================================
##  Allergic Bronchopulmonary Aspergillosis (ABPA) — mrgsolve QSP model, v2
##  ---------------------------------------------------------------------------
##  43 ODE states, time in days.  Run end to end with
##      Rscript abpa_mrgsolve_model.R
##  which compiles the model, derives the untreated fixed point, runs the
##  threshold analysis, the CYP3A4 interaction under the published study
##  designs, 17 arms, the DDI decomposition, the omalizumab ladder, lavage,
##  5-year arms and 17 clinical checks, and writes abpa_calibration.csv (~5 s).
##  From R:  source("abpa_mrgsolve_model.R"); out <- abpa_run("dupi_itra")
##
##  v2 (validation 2026-12-11, see abpa_validation_report.md) is the single
##  source of truth.  v1 shipped a pure-Python twin whose output all README
##  numbers came from; the R file itself had never compiled (malformed
##  @annotated lines, compartments in $CAPTURE, mread() pointed at a .cpp that
##  did not exist) and its $MAIN overrode every init() call.  v2 changes:
##   * CYP3A4: v1 fitted the steroid interactions at itraconazole 200 mg BID
##     steady state (I = 0.29), but every cited study gave 200 mg ONCE daily for
##     4-5 days; under those designs v1 gave 1.05x / 1.34x / 1.74x against the
##     observed 1.24x / 2.6x / 4.2x.  It also compared oral methylprednisolone
##     with the IV figure (2.6x; oral is 3.9x).  v2 fits the inhibitor constants
##     to IV midazolam (Olkkola 1996) and each steroid's CYP3A4 share to its own
##     study design; inhaled budesonide now has a lung (no first-pass) route.
##   * IgE: plasma-cell turnover t1/2 35 -> 14 d and a 30 % steroid-insensitive
##     floor, fitted to the 6-week IgE fall on prednisolone (Agarwal 2022, 47.6 %);
##     v1 gave 21 %.
##   * Bone: trabecular BMD loss and recovery fitted to Laan 1993 (v1 recovered
##     with a 9.5-year half-life, so loss on 10 mg/d ran linearly to 25 % at 5 y).
##   * Methylprednisolone t1/2 3.6 -> 2.1 h (Varis 1999); CUMO now counts doses.
##   * Initial conditions moved to $INIT at the exact untreated fixed point.
##
##  THE STRUCTURAL CLAIM THE MODEL EXISTS TO TEST
##  ---------------------------------------------
##  The Aspergillus population is partitioned into two compartments:
##       FLUM   luminal / mucosa-adherent  -> sees unbound plasma drug
##       FPLG   embedded in a mucus plug   -> sees f_pen x unbound plasma drug
##  coupled by entrapment k_in*PLUG*FLUM and release k_out(PLUG)*FPLG.
##  Linearising at zero burden gives a 2x2 Jacobian whose sanctuary row contains
##  the antifungal only through f_pen*E, so if g_p > k_out the luminal kill rate
##  needed is at least (g_p - k_out)/f_pen, and k_out belongs to the type-2
##  mucin axis.  (erad_threshold() solves it exactly.)
##
##  Two further structural points are implemented explicitly:
##   * TOTAL IgE RISES on omalizumab while free IgE falls (complex cleared more
##     slowly than free IgE), so the "total IgE falls 35-50 %" response
##     criterion moves opposite to the pharmacology.
##   * ITRACONAZOLE INHIBITS CYP3A4 at first pass and at hepatic clearance, so
##     part of its apparent steroid-sparing effect is a drug interaction whose
##     size depends on which steroid the protocol used.
##
##  Parameters with no human measurement (g_p, f_pen, the hazard weights) are
##  flagged in README.md; the clinical checks are in abpa_validate().
## ===========================================================================

ABPA_CODE <- '
$PROB
# ABPA QSP v2 -- sanctuary partition, IgE TMDD, CYP3A4 interaction

$PARAM @annotated
// ---- antigen / immune drive ------------------------------------------------
kag     : 1.00    : antigen release per unit fungal burden (1/d)
kagd    : 0.49    : antigen clearance (1/d)
ag_plug : 0.80    : relative antigen release from plug-embedded hyphae (-)
kin2    : 0.2937  : Th2 recruitment rate (1/d)
Kag2    : 0.35    : antigen EC50 for Th2 drive (-)
kout2   : 0.12    : Th2 loss rate (1/d)
th2_base: 0.45    : antigen-independent memory Th2 drive (-)
s13     : 0.90    : IL-13 secretion per Th2 (1/d)
kd13    : 1.20    : IL-13 clearance (1/d)
s5      : 0.90    : IL-5 secretion per Th2 (1/d)
kd5     : 1.20    : IL-5 clearance (1/d)

// ---- plasma cell / IgE -----------------------------------------------------
spc     : 0.12484 : antigen-driven plasma-cell recruitment (1/d); v2: 70 % of baseline production
pc0     : 0.08427 : antigen- and steroid-independent plasma-cell input (1/d); v2: 30 % of baseline production
Kagpc   : 0.40    : antigen EC50 for plasma-cell drive (-)
a4      : 0.85    : IL-4/IL-13 amplification of class switching (-)
kpc     : 0.050   : plasma-cell loss rate, t1/2 14 d (1/d); v2: fitted to the 6-week IgE fall (Agarwal 2022)
kige    : 1.30    : IgE secretion per plasma-cell unit (nM/d)
kdegE   : 0.277   : free IgE elimination, t1/2 2.5 d (1/d)
kelCX   : 0.0866  : omalizumab:IgE complex elimination, t1/2 8 d (1/d)
Kd_oma  : 1.0     : omalizumab:IgE dissociation constant (nM)
eta_oma : 0.50    : IgE neutralised per omalizumab, 2:1 average (-)
ka_oma  : 0.55    : omalizumab SC absorption (1/d)
F_oma   : 0.62    : omalizumab SC bioavailability (-)
kel_oma : 0.0267  : omalizumab elimination, t1/2 26 d (1/d)
Kd_fcer : 0.10    : FcepsilonRI affinity for IgE (nM)
ksyn_fcer : 0.050 : FcepsilonRI synthesis (1/d)
kdeg_fcer : 0.050 : FcepsilonRI turnover (1/d)
b_fcer  : 6.0     : IgE-driven FcepsilonRI up-regulation (-)
Kup_fcer: 0.35    : free IgE EC50 for receptor up-regulation (nM)

// ---- eosinophils -----------------------------------------------------------
kin_e   : 120.0   : marrow eosinophil output (cells/uL/d)
a5      : 1.20    : IL-5 amplification of eosinophilopoiesis (-)
kout_e  : 0.42    : blood eosinophil loss (1/d)
cs_eos  : 1.60    : corticosteroid enhancement of eosinophil loss (-)
kADCC   : 0.90    : benralizumab ADCC-mediated depletion (1/d)
EC50_benr : 0.30  : benralizumab EC50 for ADCC (mg/L)
ktr_e   : 0.170   : blood-to-airway eosinophil egress (1/d per 1000/uL)
aeot    : 0.80    : IL-13/eotaxin amplification of egress (-)
kout_ea : 0.30    : airway eosinophil loss (1/d)
cs_apop : 1.30    : corticosteroid enhancement of eosinophil apoptosis (-)
dup_egress : 0.55 : fraction of egress blocked by IL-4Ra blockade (-)
sepx    : 1.00    : EPX release per airway eosinophil (1/d)
kepx    : 0.625   : EPX clearance (1/d)

// ---- mucus plug ------------------------------------------------------------
smuc    : 0.352   : IL-13-driven mucin secretion (1/d)
Kmuc    : 1.50    : IL-13 EC50 for mucin secretion (-)
muc0    : 0.030   : IL-13-independent mucin secretion (1/d)
smuc_ige: 0.060   : mast-cell/IgE-driven mucin secretion (1/d)
cs_muc  : 0.55    : corticosteroid suppression of mucin secretion (-)
kout0   : 0.550   : baseline plug clearance (1/d)
cs_plug : 1.90    : corticosteroid enhancement of plug clearance (-)
g_epx   : 0.55    : EPX cross-linking penalty on plug clearance (-)
g_br    : 0.60    : bronchiectasis penalty on plug clearance (-)

// ---- THE SANCTUARY PARTITION ----------------------------------------------
gl      : 0.85    : luminal fungal growth rate (1/d)
gp      : 0.350   : INTRA-PLUG fungal growth rate (1/d), never measured in a human airway
kin_f   : 0.063   : entrapment rate per unit plug (1/d)
seed    : 0.0020  : inhaled conidial deposition (1/d), makes sterilisation impossible by construction
k_host  : 1.265   : host (phagocyte) killing of luminal fungus (1/d)
cs_imm  : 0.55    : corticosteroid suppression of host killing (-)
f_pen   : 0.10    : azole penetration into a plug, unbound-fraction-equivalent
f_pen_amb : 0.03  : liposomal amphotericin penetration into a plug (-)
Emax_af : 1.55    : maximum azole kill rate = the WHOLE CLASS ceiling (1/d)
EC50_af : 0.0038  : unbound itraconazole-equivalent EC50 (mg/L)
Emax_amb: 1.20    : maximum amphotericin kill rate (1/d)
EC50_amb: 0.90    : amphotericin EC50 in epithelial lining fluid (mg/L)

// ---- itraconazole PK (nonlinear, autoinhibiting) --------------------------
ka_itra : 6.0     : absorption (1/d)
F_itra  : 0.55    : bioavailability, capsule with food (-)
V_itra  : 700.0   : volume of distribution (L)
kel_itra: 0.79    : elimination at low concentration (1/d)
Ki_auto : 0.55    : autoinhibition constant (mg/L)
fm_oh   : 1.85    : fraction of cleared parent appearing as OH-itraconazole (-)
kel_oh  : 0.26    : OH-itraconazole elimination (1/d)
fu_itra : 0.0020  : itraconazole unbound fraction (99.8% bound)
fu_oh   : 0.0016  : OH-itraconazole unbound fraction (-)
pot_oh  : 1.00    : OH-itraconazole antifungal potency vs parent (-)
Ki3A4_itra : 0.000244 : apparent unbound CYP3A4 Ki, itraconazole (mg/L); fitted v2 to Olkkola 1996 IV midazolam
Ki3A4_oh   : 0.000814 : apparent unbound CYP3A4 Ki, OH-itraconazole (mg/L); same scale factor 0.163

// ---- voriconazole PK (mixed saturable + linear) ---------------------------
ka_vori : 8.0     : absorption (1/d)
F_vori  : 0.90    : bioavailability (-)
V_vori  : 280.0   : volume of distribution (L)
Vmax_vori : 400.0 : saturable clearance capacity (mg/d)
Km_vori : 1.60    : Michaelis constant (mg/L)
CLlin_vori : 60.0 : non-saturable clearance (L/d)
cyp2c19 : 1.0     : CYP2C19 activity scalar; 1.0 NM, 0.40 PM, 1.6 UM (-)
fu_vori : 0.42    : unbound fraction (-)
pot_vori: 0.0066  : potency vs unbound itraconazole (-)
Ki3A4_vori : 0.35 : unbound CYP3A4 Ki, voriconazole (mg/L)
kel_amb : 0.14    : nebulised liposomal amphotericin airway decay (1/d)

// ---- corticosteroid PK, SEQUENTIAL gut + hepatic CYP3A4 -------------------
// Interaction acts at first pass (gut wall) and at hepatic clearance.  v2 fits
// the shares under the trial designs (itraconazole 200 mg once daily, steroid
// on day 4-5), not at 200 mg BID steady state as v1 did.
ka_pred : 8.0     : prednisolone absorption (1/d)
F_pred  : 0.80    : prednisolone bioavailability (-)
V_pred  : 45.0    : prednisolone volume (L)
kel_pred: 5.55    : prednisolone elimination, t1/2 3 h (1/d)
s3A4g_pred : 0.00 : prednisolone gut-wall CYP3A4 share (-)
s3A4h_pred : 0.26 : prednisolone hepatic CYP3A4 share (fitted to 1.24x, Varis 2000)
ka_mpred: 8.0     : methylprednisolone absorption (1/d)
F_mpred : 0.85    : methylprednisolone bioavailability (-)
V_mpred : 90.0    : methylprednisolone volume (L)
kel_mpred : 7.90  : methylprednisolone elimination, t1/2 2.1 h (Varis 1999 IV) (1/d)
s3A4g_mpred : 0.25 : methylprednisolone first-pass CYP3A4 share (-); F reaches its cap of 1
s3A4h_mpred : 0.833 : methylprednisolone hepatic CYP3A4 share (fitted to IV 2.6x, Varis 1999)
ka_bud  : 8.0     : inhaled budesonide absorption (lung + swallowed) (1/d)
f_lung  : 0.28    : lung-deposited fraction of an inhaled budesonide dose, absorbed without first pass (-)
F_bud   : 0.11    : oral (swallowed) budesonide bioavailability (-)
V_bud   : 210.0   : budesonide volume (L)
kel_bud : 9.20    : budesonide elimination (1/d)
s3A4g_bud : 0.53  : budesonide gut-wall CYP3A4 share (fitted to 4.2x, Raaska 2002)
s3A4h_bud : 0.95  : budesonide hepatic CYP3A4 share (fm,CYP3A4 > 0.9)
fu_pred : 0.25    : prednisolone unbound fraction (-)
fu_mpred: 0.23    : methylprednisolone unbound fraction (-)
fu_bud  : 0.12    : budesonide unbound fraction (-)
pot_mpred : 1.25  : methylprednisolone GR potency vs prednisolone (-)
pot_bud : 40.0    : budesonide GR potency vs prednisolone (-)
Emax_cs : 1.00    : maximum GR effect (-)
EC50_cs : 0.0090  : unbound prednisolone-equivalent EC50 (mg/L)
w_t2    : 0.85    : GR weight on Th2 recruitment (-)
w_cyt   : 0.80    : GR weight on cytokine secretion (-)
w_csr   : 0.60    : GR weight on class switching (-)

// ---- HPA axis and toxicity ------------------------------------------------
kin_c   : 2.10    : cortisol production (ug/dL/d)
kout_c  : 0.150   : cortisol elimination (1/d)
Imax_c  : 0.96    : maximum HPA suppression (-)
kbmd    : 0.00275 : GR-driven trabecular bone loss (1/d); v2: fitted to Laan 1993 (-8.2 % at wk 20)
krep_bmd: 0.00619 : bone recovery toward baseline, t1/2 112 d (1/d); v2: fitted to Laan 1993 (+5.3 % wk 20-44)
tau_a1c : 45.0    : HbA1c turnover time (d)
a1c0    : 5.40    : baseline HbA1c (%)
a1c_gain: 2.00    : maximum steroid-driven HbA1c rise (%)

// ---- biologics PK/PD ------------------------------------------------------
ka_mep  : 0.28    : mepolizumab SC absorption (1/d)
F_mep   : 0.80    : mepolizumab bioavailability (-)
V_mep   : 3.60    : mepolizumab volume (L)
kel_mep : 0.0347  : mepolizumab elimination, t1/2 20 d (1/d)
Emax_mep: 0.90    : maximum IL-5 neutralisation (-)
EC50_mep: 0.55    : mepolizumab EC50 (mg/L)
ka_ben  : 0.25    : benralizumab SC absorption (1/d)
F_ben   : 0.58    : benralizumab bioavailability (-)
V_ben   : 3.10    : benralizumab volume (L)
kel_ben : 0.0462  : benralizumab elimination, t1/2 15 d (1/d)
Emax_ben_block : 0.85 : maximum IL-5Ra blockade (-)
EC50_ben: 0.30    : benralizumab EC50 (mg/L)
ka_dup  : 0.26    : dupilumab SC absorption (1/d)
F_dup   : 0.64    : dupilumab bioavailability (-)
V_dup   : 4.80    : dupilumab volume (L)
kel_dup : 0.0630  : dupilumab elimination (1/d)
Emax_dup: 0.82    : maximum IL-4Ra blockade (-)
EC50_dup: 1.90    : dupilumab EC50 (mg/L)
ka_tez  : 0.20    : tezepelumab SC absorption (1/d)
F_tez   : 0.77    : tezepelumab bioavailability (-)
V_tez   : 3.90    : tezepelumab volume (L)
kel_tez : 0.0315  : tezepelumab elimination (1/d)
Emax_tez: 0.50    : maximum TSLP-driven alarmin blockade (-)
EC50_tez: 2.00    : tezepelumab EC50 (mg/L)

// ---- structure and physiology --------------------------------------------
kb1     : 0.00060 : plug-driven bronchiectasis accrual (score/d)
Pthr    : 0.35    : plug threshold below which no structural damage accrues (-)
kb2     : 0.340   : exacerbation-driven bronchiectasis accrual (score/event)
BRONmax : 18.0    : maximum bronchiectasis score (-)
FEV1_0  : 100.0   : FEV1 in the absence of all disease terms (% predicted)
cp_fev  : 0.34    : plug contribution to airflow obstruction (-)
Kp_fev  : 0.85    : plug EC50 for obstruction (-)
cb_fev  : 0.42    : bronchiectasis contribution to fixed obstruction (-)
ca_fev  : 0.14    : hyper-responsiveness contribution (-)
Ka_fev  : 1.00    : IL-13 EC50 for hyper-responsiveness (-)
w_ahr_il13 : 0.60 : IL-13 weight in the AHR term (-)
w_ahr_ige  : 0.40 : mast-cell/IgE weight in the AHR term (-)
h0      : 0.00021 : baseline exacerbation hazard (1/d)
b1_eos  : 0.85    : airway eosinophil weight in the hazard (-)
b2_plug : 1.15    : mucus plug weight in the hazard (-)
b3_fun  : 0.55    : fungal burden weight in the hazard (-)
b4_ige  : 0.55    : IgE effector weight in the hazard (-)

// ---- switches used for counterfactual arms -------------------------------
DDI_OFF : 0       : set to 1 to abolish the CYP3A4 interaction (counterfactual)
AF_OFF  : 0       : set to 1 to abolish antifungal killing (counterfactual)

$INIT @annotated
// untreated fixed point at BRON = 3 (abpa_baseline(); re-derive after any parameter change)
AG    : 0.65804   : airway antigen / allergen load (-)
TH2   : 1.98011   : Af-specific Th2 pool (-)
IL13  : 1.48509   : IL-13 (-)
IL5   : 1.48509   : IL-5 (-)
PC    : 5.19848   : IgE-secreting plasma-cell pool (-)
TI    : 24.3972   : TOTAL IgE, free + complexed (nM)
TO    : 0.0       : TOTAL omalizumab, free + complexed (nM)
OMAD  : 0         : omalizumab SC depot (mg)
FCER  : 0.987877  : FcepsilonRI density on mast cells / basophils (relative)
EOSB  : 794.886   : blood eosinophils (cells/uL)
EOSA  : 0.985584  : airway eosinophils (-)
EPX   : 1.57693   : eosinophil peroxidase cross-linking capacity (-)
PLUG  : 0.986507  : mucus plug mass (-)
FLUM  : 0.098486  : luminal fungal burden -- DRUG-ACCESSIBLE (-)
FPLG  : 0.279942  : plug-embedded fungal burden -- DRUG-SANCTUARY (-)
AITR  : 0         : itraconazole gut depot (mg)
ITRA  : 0         : itraconazole plasma (mg/L)
OHIT  : 0         : OH-itraconazole plasma (mg/L)
AVOR  : 0         : voriconazole gut depot (mg)
VORI  : 0         : voriconazole plasma (mg/L)
AMB   : 0         : nebulised amphotericin in epithelial lining fluid (mg/L)
APRD  : 0         : prednisolone gut depot (mg)
PRED  : 0         : prednisolone plasma (mg/L)
AMPD  : 0         : methylprednisolone gut depot (mg)
MPRD  : 0         : methylprednisolone plasma (mg/L)
ABUD  : 0         : inhaled budesonide depot, lung + swallowed (mg)
BUD   : 0         : budesonide plasma (mg/L)
CORT  : 14        : endogenous cortisol (ug/dL)
BMD   : 1.00      : lumbar TRABECULAR bone mineral density, QCT (fraction of baseline)
HBA1C : 5.40      : HbA1c (%)
CUMO  : 0         : cumulative prednisolone-equivalent dose (mg)
MEPD  : 0         : mepolizumab SC depot (mg)
MEPO  : 0         : mepolizumab plasma (mg/L)
BEND  : 0         : benralizumab SC depot (mg)
BENR  : 0         : benralizumab plasma (mg/L)
DUPD  : 0         : dupilumab SC depot (mg)
DUPI  : 0         : dupilumab plasma (mg/L)
TEZD  : 0         : tezepelumab SC depot (mg)
TEZE  : 0         : tezepelumab plasma (mg/L)
BRON  : 3.00      : bronchiectasis extent, 0-18 -- AN INTEGRATOR, never falls
CHAZ  : 0         : cumulative exacerbation hazard (expected events)
AUCP  : 0         : integral of unbound prednisolone-equivalent (mg/L.d)
AUCCS : 0         : integral of the GR effect actually delivered (d)

$GLOBAL
#define IGE_IU_TO_NM  (0.01263)     // 1 IU/mL = 2.4 ng/mL, MW 190 kDa
#define IGE_NM_TO_IU  (79.1765)
#define IGE_NM_TO_NGML (190.024)    // nM -> ng/mL
#define OMA_MG_TO_NM  (1.22930)     // 1 mg absorbed -> nM in 5.46 L

// rapid-equilibrium 1:1 binding; returns the complex concentration
double bind11(double B, double L, double Kd) {
  if (B <= 0.0 || L <= 0.0) return 0.0;
  double s = B + L + Kd;
  double disc = s*s - 4.0*B*L;
  if (disc < 0.0) disc = 0.0;
  return 0.5*(s - sqrt(disc));
}
double pos(double x) { return x > 0.0 ? x : 0.0; }

$MAIN
// initial conditions are in $INIT (v1 set them here, which silently overrode init())

$ODE
// ===========================================================================
//  algebra shared by the whole system
// ===========================================================================
double ige_c   = bind11(eta_oma*pos(TO), pos(TI), Kd_oma);   // complexed IgE
double ige_f   = pos(TI) - ige_c;                            // FREE IgE (nM)
double oma_f   = pos(TO) - ige_c/eta_oma;                    // free omalizumab

// unbound prednisolone-equivalent, and the GR effect it delivers
double peq = fu_pred*pos(PRED)
           + fu_mpred*pos(MPRD)*pot_mpred
           + fu_bud*pos(BUD)*pot_bud;
double CS  = (peq > 0.0) ? Emax_cs*peq/(peq + EC50_cs) : 0.0;

// fractional CYP3A4 activity remaining (the drug interaction, in one line)
double I3A4 = 1.0/(1.0 + fu_itra*pos(ITRA)/Ki3A4_itra
                       + fu_oh  *pos(OHIT)/Ki3A4_oh
                       + fu_vori*pos(VORI)/Ki3A4_vori);
if (DDI_OFF > 0.5) I3A4 = 1.0;

// biologic occupancies
double E_dup = Emax_dup       *pos(DUPI)/(pos(DUPI) + EC50_dup);
double E_mep = Emax_mep       *pos(MEPO)/(pos(MEPO) + EC50_mep);
double E_ben = Emax_ben_block *pos(BENR)/(pos(BENR) + EC50_ben);
double E_tez = Emax_tez       *pos(TEZE)/(pos(TEZE) + EC50_tez);
double IL13e = pos(IL13)*(1.0 - E_dup);
double IL5e  = pos(IL5) *(1.0 - (E_mep > E_ben ? E_mep : E_ben));

// mast-cell / basophil effector activation: occupancy x receptor density
double EFF = (ige_f/(ige_f + Kd_fcer))*pos(FCER);

// plug clearance -- the parameter the biologic moves and the azole cannot
double kout_plug = kout0*(1.0 + cs_plug*CS)
                   / ((1.0 + g_epx*pos(EPX))*(1.0 + g_br*pos(BRON)/BRONmax));

// ===========================================================================
//  antigen, Th2, cytokines
// ===========================================================================
dxdt_AG = kag*(pos(FLUM) + ag_plug*pos(FPLG)) - kagd*AG;

double drive = th2_base + (1.0 - th2_base)*pos(AG)/(pos(AG) + Kag2)*(1.0 - E_tez);
dxdt_TH2  = kin2*drive*(1.0 - w_t2*CS) - kout2*TH2;
dxdt_IL13 = s13*pos(TH2)*(1.0 - w_cyt*CS) - kd13*IL13;
dxdt_IL5  = s5 *pos(TH2)*(1.0 - w_cyt*CS) - kd5 *IL5;

// ===========================================================================
//  plasma cells and the IgE / omalizumab TMDD (rapid-equilibrium form)
// ===========================================================================
dxdt_PC = spc*pos(AG)/(pos(AG) + Kagpc)*(1.0 + a4*IL13e)*(1.0 - w_csr*CS)
          + pc0 - kpc*PC;

// TI and TO are TOTALS; the two elimination routes differ, which is the whole
// reason total IgE rises while free IgE falls.
dxdt_TI   = kige*pos(PC) - kdegE*ige_f - kelCX*ige_c;
dxdt_OMAD = -ka_oma*OMAD;
dxdt_TO   = ka_oma*OMAD*F_oma*OMA_MG_TO_NM - kel_oma*pos(oma_f)
            - kelCX*(ige_c/eta_oma);

dxdt_FCER = ksyn_fcer*(1.0 + b_fcer*ige_f/(ige_f + Kup_fcer))
            - kdeg_fcer*(1.0 + b_fcer)*pos(FCER);

// ===========================================================================
//  eosinophils and granule chemistry
// ===========================================================================
dxdt_EOSB = kin_e*(1.0 + a5*IL5e)
            - kout_e*pos(EOSB)*(1.0 + cs_eos*CS)
            - kADCC*pos(BENR)/(pos(BENR) + EC50_benr)*pos(EOSB);
double egress = ktr_e*(pos(EOSB)/1000.0)*(1.0 + aeot*IL13e)*(1.0 - dup_egress*E_dup);
dxdt_EOSA = egress - kout_ea*pos(EOSA)*(1.0 + cs_apop*CS);
dxdt_EPX  = sepx*pos(EOSA) - kepx*EPX;

// ===========================================================================
//  the mucus plug
// ===========================================================================
double mdrive = muc0 + smuc*IL13e/(IL13e + Kmuc) + smuc_ige*EFF;
dxdt_PLUG = mdrive*(1.0 - cs_muc*CS) - kout_plug*PLUG;

// ===========================================================================
//  THE SANCTUARY PARTITION -- the structural core
// ===========================================================================
double cu_az = fu_itra*pos(ITRA) + fu_oh*pos(OHIT)*pot_oh + fu_vori*pos(VORI)*pot_vori;
double E_az  = (AF_OFF > 0.5) ? 0.0 : Emax_af *cu_az   /(cu_az   + EC50_af);
double E_amb = (AF_OFF > 0.5) ? 0.0 : Emax_amb*pos(AMB)/(pos(AMB) + EC50_amb);
double E_lum = E_az + E_amb;
double E_plg = f_pen*E_az + f_pen_amb*E_amb;        // the sanctuary discount
double host  = k_host*(1.0 - cs_imm*CS);           // steroids REDUCE this
double entrap = kin_f*pos(PLUG)*pos(FLUM)*pos(1.0 - pos(FPLG));

dxdt_FLUM = gl*pos(FLUM)*pos(1.0 - pos(FLUM) - pos(FPLG))
            + kout_plug*pos(FPLG) - entrap - host*pos(FLUM) - E_lum*pos(FLUM) + seed;
dxdt_FPLG = gp*pos(FPLG)*pos(1.0 - pos(FPLG)) + entrap
            - kout_plug*pos(FPLG) - E_plg*pos(FPLG);

// ===========================================================================
//  antifungal PK
// ===========================================================================
dxdt_AITR = -ka_itra*AITR;
double cl_itra = kel_itra/(1.0 + pos(ITRA)/Ki_auto);      // autoinhibition
dxdt_ITRA = ka_itra*AITR*F_itra/V_itra - cl_itra*pos(ITRA);
dxdt_OHIT = fm_oh*cl_itra*pos(ITRA) - kel_oh*pos(OHIT);

dxdt_AVOR = -ka_vori*AVOR;
dxdt_VORI = ka_vori*AVOR*F_vori/V_vori
            - (Vmax_vori*cyp2c19*pos(VORI)/(Km_vori + pos(VORI))
               + CLlin_vori*pos(VORI))/V_vori;

dxdt_AMB  = -kel_amb*pos(AMB);

// ===========================================================================
//  corticosteroid PK with the SEQUENTIAL gut + hepatic interaction
// ===========================================================================
double gutP = (1.0 - s3A4g_pred)  + s3A4g_pred *I3A4;
double hepP = (1.0 - s3A4h_pred)  + s3A4h_pred *I3A4;
double gutM = (1.0 - s3A4g_mpred) + s3A4g_mpred*I3A4;
double hepM = (1.0 - s3A4h_mpred) + s3A4h_mpred*I3A4;
double gutB = (1.0 - s3A4g_bud)   + s3A4g_bud  *I3A4;
double hepB = (1.0 - s3A4h_bud)   + s3A4h_bud  *I3A4;
double FP = F_pred /gutP;  if (FP > 1.0) FP = 1.0;
double FM = F_mpred/gutM;  if (FM > 1.0) FM = 1.0;
double FB = F_bud  /gutB;  if (FB > 1.0) FB = 1.0;
double FBinh = f_lung + (1.0 - f_lung)*FB;      // inhaled: lung share bypasses first pass

dxdt_APRD = -ka_pred*APRD;
dxdt_PRED = ka_pred*APRD*FP/V_pred - kel_pred*hepP*pos(PRED);
dxdt_AMPD = -ka_mpred*AMPD;
dxdt_MPRD = ka_mpred*AMPD*FM/V_mpred - kel_mpred*hepM*pos(MPRD);
dxdt_ABUD = -ka_bud*ABUD;
dxdt_BUD  = ka_bud*ABUD*FBinh/V_bud - kel_bud*hepB*pos(BUD);

// ===========================================================================
//  HPA axis, bone, glucose, cumulative steroid
// ===========================================================================
dxdt_CORT  = kin_c*(1.0 - Imax_c*CS) - kout_c*pos(CORT);
dxdt_BMD   = -kbmd*CS + krep_bmd*(1.0 - BMD);
dxdt_HBA1C = ((a1c0 + a1c_gain*CS) - HBA1C)/tau_a1c;
dxdt_CUMO  = ka_pred*APRD + pot_mpred*ka_mpred*AMPD;   // oral prednisolone-equivalent dose taken (mg)

// ===========================================================================
//  biologic PK
// ===========================================================================
dxdt_MEPD = -ka_mep*MEPD;  dxdt_MEPO = ka_mep*MEPD*F_mep/V_mep - kel_mep*pos(MEPO);
dxdt_BEND = -ka_ben*BEND;  dxdt_BENR = ka_ben*BEND*F_ben/V_ben - kel_ben*pos(BENR);
dxdt_DUPD = -ka_dup*DUPD;  dxdt_DUPI = ka_dup*DUPD*F_dup/V_dup - kel_dup*pos(DUPI);
dxdt_TEZD = -ka_tez*TEZD;  dxdt_TEZE = ka_tez*TEZD*F_tez/V_tez - kel_tez*pos(TEZE);

// ===========================================================================
//  structure, hazard, exposure integrals
// ===========================================================================
double haz = h0*exp(b1_eos*pos(EOSA) + b2_plug*pos(PLUG)
                    + b3_fun*(pos(FLUM) + pos(FPLG)) + b4_ige*EFF);
dxdt_CHAZ  = haz;
dxdt_AUCP  = peq;
dxdt_AUCCS = CS;
dxdt_BRON  = (BRON < BRONmax) ? (kb1*pos(pos(PLUG) - Pthr) + kb2*haz) : 0.0;

$TABLE
double ige_c_o = bind11(eta_oma*pos(TO), pos(TI), Kd_oma);
double ige_f_o = pos(TI) - ige_c_o;
double peq_o = fu_pred*pos(PRED) + fu_mpred*pos(MPRD)*pot_mpred
             + fu_bud*pos(BUD)*pot_bud;
double CS_o  = (peq_o > 0.0) ? Emax_cs*peq_o/(peq_o + EC50_cs) : 0.0;
double EFF_o = (ige_f_o/(ige_f_o + Kd_fcer))*pos(FCER);
double IL13e_o = pos(IL13)*(1.0 - Emax_dup*pos(DUPI)/(pos(DUPI) + EC50_dup));
double ahr = w_ahr_il13*IL13e_o/(IL13e_o + Ka_fev) + w_ahr_ige*EFF_o;

capture IGE_TOTAL  = pos(TI)*IGE_NM_TO_IU;                  // IU/mL -- RISES on omalizumab
capture IGE_FREE   = ige_f_o*IGE_NM_TO_IU;                  // IU/mL -- FALLS on omalizumab
capture IGE_FREE_NG = ige_f_o*IGE_NM_TO_NGML;               // ng/mL, the 25 ng/mL target
capture IGE_CPLX   = ige_c_o*IGE_NM_TO_IU;
capture FCER_OCC   = ige_f_o/(ige_f_o + Kd_fcer);
capture EFFECTOR   = EFF_o;
capture PLUG_SCORE = (6.0*pos(PLUG) < 18.0) ? 6.0*pos(PLUG) : 18.0;
capture FTOT       = pos(FLUM) + pos(FPLG);
capture SANCT_FRAC = (FTOT > 1e-12) ? pos(FPLG)/FTOT : 0.0;  // sanctuary share
capture KOUT_PLUG  = kout0*(1.0 + cs_plug*CS_o)
                     /((1.0 + g_epx*pos(EPX))*(1.0 + g_br*pos(BRON)/BRONmax));
capture E_LUM_CAP  = Emax_af*(fu_itra*pos(ITRA) + fu_oh*pos(OHIT)*pot_oh
                              + fu_vori*pos(VORI)*pot_vori)
                     /((fu_itra*pos(ITRA) + fu_oh*pos(OHIT)*pot_oh
                        + fu_vori*pos(VORI)*pot_vori) + EC50_af);
// the analytic sanctuary floor: the luminal kill rate below which the plug
// population sustains itself no matter what the drug does
capture E_FLOOR    = (gp - KOUT_PLUG > 0.0) ? (gp - KOUT_PLUG)/f_pen : 0.0;
capture SANCT_OK   = (E_LUM_CAP > E_FLOOR) ? 1.0 : 0.0;
capture I3A4_CAP   = 1.0/(1.0 + fu_itra*pos(ITRA)/Ki3A4_itra
                              + fu_oh*pos(OHIT)/Ki3A4_oh
                              + fu_vori*pos(VORI)/Ki3A4_vori);
capture CS_CAP     = CS_o;
capture FEV1       = FEV1_0*(1.0 - cp_fev*pos(PLUG)/(pos(PLUG) + Kp_fev))
                          *(1.0 - cb_fev*pos(BRON)/BRONmax)
                          *(1.0 - ca_fev*ahr);
capture HAZ_YR     = 365.0*h0*exp(b1_eos*pos(EOSA) + b2_plug*pos(PLUG)
                                  + b3_fun*FTOT + b4_ige*EFF_o);

'

## ===========================================================================
##  R DRIVER  (everything below runs in R; the model code above is compiled
##  by abpa_model())
## ===========================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

ABPA_IGE_IU_TO_NM <- 0.01263
ABPA_ACCUM <- c("CUMO", "CHAZ", "AUCP", "AUCCS")

## compile (cached per R session)
abpa_model <- function() {
  if (is.null(.abpa_env$mod)) .abpa_env$mod <- mcode("abpa_v2", ABPA_CODE, quiet = TRUE)
  .abpa_env$mod
}
.abpa_env <- new.env()

## The untreated steady state.  Bronchiectasis is a monotone integrator and has
## no steady state, so it is pinned at its presentation value (3/18) between
## relaxation passes; BMD, HbA1c and the accumulators are reset.
## Relaxation runs with structural accrual switched off (kb1 = kb2 = 0), so the
## result is the true fixed point at BRON = bron0 (v1 relaxed with accrual on,
## which left the fast states ~4 % away from their fixed point).
abpa_baseline <- function(mod = abpa_model(), passes = 4, bron0 = 3.0) {
  m <- init(param(mod, kb1 = 0, kb2 = 0), BRON = bron0)
  for (k in seq_len(passes)) {
    o <- mrgsim(m, end = 730, delta = 730, rtol = 1e-9, atol = 1e-12)
    st <- as.list(as.data.frame(o)[2, names(as.list(init(m)))])
    st$BRON <- bron0; st$BMD <- 1; st$HBA1C <- param(m)$a1c0
    for (a in ABPA_ACCUM) st[[a]] <- 0
    m <- do.call(init, c(list(m), st))
  }
  do.call(init, c(list(mod), as.list(init(m))))
}

## re-scale IgE secretion so the untreated steady state has a chosen total IgE
abpa_with_ige <- function(target_iu, mod = abpa_model()) {
  k <- param(mod)$kige
  m <- mod
  for (i in 1:4) {
    m <- abpa_baseline(param(mod, kige = k))
    got <- init(m)$TI / ABPA_IGE_IU_TO_NM
    k <- k * target_iu / got
  }
  abpa_baseline(param(mod, kige = k))
}

## ---------------------------------------------------------------------------
##  dosing
## ---------------------------------------------------------------------------
## ISHAM medium-dose prednisolone: 0.5 mg/kg/d x 2 wk, 0.5 mg/kg alternate days
## x 8 wk, then -5 mg every 2 wk to zero (about 5 months in all)
isham_taper <- function(days = 364, wt = 70, start = 0) {
  d0 <- 0.5 * wt; tt <- c(); aa <- c()
  for (day in 0:(days - 1)) {
    dose <- if (day < 14) d0
            else if (day < 70) { if ((day - 14) %% 2 == 0) d0 else 0 }
            else if (day < 154) max(d0 - 5 * ((day - 70) %/% 14 + 1), 0)
            else 0
    if (dose > 0) { tt <- c(tt, start + day); aa <- c(aa, dose) }
  }
  if (!length(tt)) return(NULL)
  as.ev(data.frame(time = tt, amt = aa, cmt = "APRD", evid = 1))
}
rep_ev <- function(amt, cmt, ii, from, to) {
  n <- floor((to - from - 1e-9) / ii)
  ev(time = from, amt = amt, cmt = cmt, ii = ii, addl = max(n, 0))
}
itra_ev <- function(from = 0, to = 364, mg = 200) rep_ev(mg, "AITR", 0.5, from, to)  # q12h
bind_ev <- function(...) {
  l <- Filter(Negate(is.null), list(...))
  if (!length(l)) return(ev(time = 0, amt = 0, cmt = "AITR", evid = 2))
  Reduce(c, l)
}

## 18 named arms (v1 list) + the two Agarwal trial designs
abpa_scenario <- function(name, days = 364, wt = 70) {
  switch(name,
    untreated        = bind_ev(),
    pred_isham       = isham_taper(days, wt),
    pred_maint       = rep_ev(10, "APRD", 1, 0, days),
    itraconazole     = itra_ev(0, days),
    pred_itra        = bind_ev(isham_taper(days, wt), itra_ev(0, days)),
    pred_itra_6m     = bind_ev(isham_taper(days, wt), itra_ev(0, min(days, 182))),
    itra_4m          = itra_ev(0, min(days, 122)),
    voriconazole     = rep_ev(200, "AVOR", 0.5, 0, days),
    neb_amb          = rep_ev(10, "AMB", 2, 0, days),
    omalizumab       = rep_ev(375, "OMAD", 14, 0, days),
    omalizumab_750   = rep_ev(750, "OMAD", 28, 0, days),
    omalizumab_flux  = rep_ev(1200, "OMAD", 14, 0, days),
    mepolizumab      = rep_ev(100, "MEPD", 28, 0, days),
    benralizumab     = bind_ev(ev(time = 0, amt = 30, cmt = "BEND", ii = 28, addl = 2),
                               if (days > 84) rep_ev(30, "BEND", 56, 84, days)),
    dupilumab        = bind_ev(ev(time = 0, amt = 600, cmt = "DUPD"),
                               rep_ev(300, "DUPD", 14, 14, days)),
    tezepelumab      = rep_ev(210, "TEZD", 28, 0, days),
    dupi_itra        = bind_ev(abpa_scenario("dupilumab", days), itra_ev(0, days)),
    bud_itra         = bind_ev(rep_ev(1.6, "ABUD", 1, 0, days), itra_ev(0, days)),
    bud_alone        = rep_ev(1.6, "ABUD", 1, 0, days),
    lavage_itra      = itra_ev(0, days),
    triple           = bind_ev(isham_taper(days, wt), itra_ev(0, days),
                               abpa_scenario("dupilumab", days)),
    stop("unknown scenario: ", name))
}

## run one arm from the untreated steady state.  `lavage` empties 95 % of the
## plug and its fungus at day 0 (a state reset, not a dose).
abpa_run <- function(name, days = 364, mod = NULL, delta = 1, lavage = NULL,
                     events = NULL, ...) {
  if (is.null(mod)) mod <- abpa_base()
  if (length(list(...))) mod <- param(mod, ...)
  if (is.null(lavage)) lavage <- name %in% c("lavage_itra", "lavage")
  if (isTRUE(lavage)) {
    i0 <- init(mod)
    mod <- init(mod, PLUG = 0.05 * i0$PLUG, FPLG = 0.05 * i0$FPLG)
  }
  e <- if (!is.null(events)) events else if (name == "lavage") bind_ev() else abpa_scenario(name, days)
  as.data.frame(mrgsim(mod, events = e, end = days, delta = delta,
                       rtol = 1e-7, atol = 1e-10, maxsteps = 1e6))
}
abpa_base <- function() {
  if (is.null(.abpa_env$base)) .abpa_env$base <- abpa_baseline(abpa_model())
  .abpa_env$base
}
at <- function(o, t, v) o[[v]][which.min(abs(o$time - t))]

## ---------------------------------------------------------------------------
##  the closed-form sanctuary threshold (linearisation at zero fungal burden)
## ---------------------------------------------------------------------------
erad_threshold <- function(p, plug, kout, gp = p$gp, f_pen = p$f_pen) {
  kin <- p$kin_f * plug
  stable <- function(E) {
    j11 <- p$gl - kin - p$k_host - E
    j22 <- gp - kout - f_pen * E
    (j11 + j22 < 0) && (j11 * j22 - kout * kin > 0)
  }
  if (stable(0)) return(0)
  hi <- 1; while (hi < 1e7 && !stable(hi)) hi <- hi * 2
  if (!stable(hi)) return(NA_real_)
  lo <- 0
  for (i in 1:100) { mid <- (lo + hi) / 2; if (stable(mid)) hi <- mid else lo <- mid }
  hi
}

## ---------------------------------------------------------------------------
##  CYP3A4 interaction under the published study designs
##  (itraconazole 200 mg once daily; victim dosed on the last day)
## ---------------------------------------------------------------------------
ddi_fold <- function(mod, itdays, amt, cmt, outv) {
  tdose <- itdays - 1
  est <- ev(time = tdose, amt = amt, cmt = cmt)
  r <- lapply(c(TRUE, FALSE), function(w) {
    e <- if (w) c(ev(time = 0, amt = 200, cmt = "AITR", ii = 1, addl = itdays - 1), est) else est
    o <- as.data.frame(mrgsim(mod, events = e, start = tdose, end = tdose + 2,
                              delta = 0.001, rtol = 1e-8, atol = 1e-14, obsonly = TRUE))
    y <- o[[outv]]; t <- o$time
    i1 <- which.min(abs(t - (tdose + 0.5))); i2 <- which.min(abs(t - (tdose + 0.75)))
    c(sum(diff(t) * (head(y, -1) + tail(y, -1)) / 2),
      (t[i2] - t[i1]) * log(2) / log(y[i1] / y[i2]))
  })
  c(fold = r[[1]][1] / r[[2]][1], t12 = r[[1]][2] / r[[2]][2])
}
abpa_ddi_trials <- function(mod = abpa_base()) {
  ## midazolam IV probe: fm,CYP3A4 0.94, t1/2 2.5 h, routed through the MPRD slot
  mdz <- param(mod, kel_mpred = log(2) / (2.5 / 24), s3A4h_mpred = 0.94)
  rows <- list(
    list("midazolam IV (index substrate)", ddi_fold(mdz, 4, 0.05 * 70 / 90, "MPRD", "MPRD"), 3.23, "fold", "calibration", "Olkkola 1996 PMID 8623953: IV midazolam CL -69 % on itraconazole"),
    list("methylprednisolone 16 mg IV", ddi_fold(mod, 4, 16 / 90, "MPRD", "MPRD"), 2.6, "fold", "calibration", "Varis 1999 PMID 10426160"),
    list("prednisolone 20 mg oral", ddi_fold(mod, 4, 20, "APRD", "PRED"), 1.24, "fold", "calibration", "Varis 2000 PMID 10853878"),
    list("budesonide 1 mg inhaled", ddi_fold(mod, 5, 1, "ABUD", "BUD"), 4.2, "fold", "calibration", "Raaska 2002 PMID 12386638"),
    list("methylprednisolone 16 mg oral", ddi_fold(mod, 4, 16, "AMPD", "MPRD"), 3.9, "fold", "held-out", "Varis 1998 PMID 9797792"))
  out <- do.call(rbind, lapply(rows, function(r) data.frame(
    victim = r[[1]], model_fold = unname(r[[2]]["fold"]), obs_fold = r[[3]],
    model_t12_ratio = unname(r[[2]]["t12"]), role = r[[5]], source = r[[6]])))
  out$obs_t12_ratio <- c(NA, 4.8 / 2.1, 1.29, 6.2 / 1.6, 4.4 / 1.9)
  out
}

## ---------------------------------------------------------------------------
##  52-week scenario table
## ---------------------------------------------------------------------------
abpa_summary <- function(o, name) {
  e <- nrow(o)
  data.frame(arm = name,
             IgE_total_wk6 = at(o, 42, "IGE_TOTAL"), IgE_total_wk52 = o$IGE_TOTAL[e],
             IgE_free_wk52 = o$IGE_FREE[e], EOSB = o$EOSB[e], PLUG_SCORE = o$PLUG_SCORE[e],
             FTOT = o$FTOT[e], SANCT_FRAC = o$SANCT_FRAC[e], FEV1 = o$FEV1[e],
             BRON = o$BRON[e], exac_1y = o$CHAZ[e], CORT = o$CORT[e], BMD = o$BMD[e],
             HBA1C = o$HBA1C[e], CUM_PRED_mg = o$CUMO[e])
}
ABPA_ARMS <- c("untreated", "pred_isham", "pred_maint", "itraconazole", "pred_itra",
               "voriconazole", "neb_amb", "omalizumab", "mepolizumab", "benralizumab",
               "dupilumab", "tezepelumab", "dupi_itra", "bud_alone", "bud_itra",
               "lavage_itra", "triple")
abpa_scenarios <- function(days = 364) {
  do.call(rbind, lapply(ABPA_ARMS, function(a) abpa_summary(abpa_run(a, days), a)))
}

## ---------------------------------------------------------------------------
##  validation against clinical data (held-out unless marked calibration)
## ---------------------------------------------------------------------------
abpa_validate <- function() {
  b  <- abpa_base(); i0 <- init(b)
  u  <- abpa_run("untreated", 364)
  pr <- abpa_run("pred_isham", 364)
  pi <- abpa_run("pred_itra_6m", 364)
  it <- abpa_run("itra_4m", 364)
  ss <- abpa_run("itraconazole", 56, delta = 0.25)
  om <- abpa_run("omalizumab", 364)
  dec <- function(o, t) 100 * (1 - at(o, t, "IGE_TOTAL") / o$IGE_TOTAL[1])
  pex <- function(o, t0, t1) 1 - exp(-(at(o, t1, "CHAZ") - at(o, t0, "CHAZ")))
  ## Voskamp 2015: omalizumab 750 mg q4w x 4 months vs placebo, on background
  ## therapy (here: prednisolone 10 mg/d maintenance in both arms)
  bg <- rep_ev(10, "APRD", 1, 0, 120)
  vo1 <- abpa_run("x", 120, events = bind_ev(bg, rep_ev(750, "OMAD", 28, 0, 120)))
  vo0 <- abpa_run("x", 120, events = bg)
  ## NEBULAMB: controlled after a 4-month attack treatment (ISHAM taper +
  ## itraconazole), then nebulised L-AmB or placebo
  ## (attack 4 months; L-AmB for 6 months; outcome over 24 months after randomisation)
  ind <- bind_ev(isham_taper(852), itra_ev(0, 122))
  nb1 <- abpa_run("x", 852, events = bind_ev(ind, rep_ev(10, "AMB", 2, 122, 304)))
  nb0 <- abpa_run("x", 852, events = ind)
  ## steroid-dependent patient (Stevens 2000): prednisolone 10 mg/d +/- itraconazole 16 wk
  sd0 <- abpa_run("pred_maint", 112)
  sd1 <- abpa_run("x", 112, events = bind_ev(rep_ev(10, "APRD", 1, 0, 112), itra_ev(0, 112)))
  ## Laan 1993: prednisone 10 mg/d x 12 wk, tapered to zero by wk 20
  laan <- Reduce(c, list(rep_ev(10, "APRD", 1, 0, 84), rep_ev(7.5, "APRD", 1, 84, 103),
                         rep_ev(5, "APRD", 1, 103, 122), rep_ev(2.5, "APRD", 1, 122, 140)))
  la <- abpa_run("x", 308, events = laan)
  ss_tr <- min(ss$ITRA[ss$time >= 49])
  ss_oh <- min(ss$OHIT[ss$time >= 49])
  ## Stevens' composite also required a >=50 % steroid reduction, which a fixed
  ## dose cannot show; only its IgE limb (>=25 % fall) is checked.
  rows <- list(
    c("Untreated total IgE (IU/mL)", i0$TI / ABPA_IGE_IU_TO_NM, 1000, 5000, "calibration", "ISHAM 2024 PMID 38423624; Agarwal 2014 PMID 24963741 (diagnostic >1000; typical 2000-5000)"),
    c("Untreated blood eosinophils (/uL)", i0$EOSB, 500, 1500, "calibration", "ISHAM 2024 PMID 38423624 (>500/uL criterion)"),
    c("Untreated FEV1 (% predicted)", u$FEV1[1], 55, 80, "calibration", "Agarwal 2018 PMID 29331473 / 2022 PMID 34503983 baseline spirometry"),
    c("Itraconazole 200 mg BID trough, parent (mg/L)", ss_tr, 0.5, 2.0, "held-out", "Ashbee 2014 PMID 24379304; Poirier 1998 PMID 9884817 (trough >0.5 mg/L)"),
    c("OH-itraconazole / itraconazole trough ratio", ss_oh / ss_tr, 1.3, 2.5, "held-out", "itraconazole PK references (section 5)"),
    c("ISHAM prednisolone: total IgE fall at 6 wk (%)", dec(pr, 42), 35, 60, "held-out", "Agarwal 2022 PMID 34503983: mean 47.6 %"),
    c("Prednisolone + itraconazole: total IgE fall at 6 wk (%)", dec(pi, 42), 33, 58, "held-out", "Agarwal 2022 PMID 34503983: mean 45.5 %"),
    c("Itraconazole alone: total IgE fall at 6 wk (%)", dec(it, 42), 25, 60, "held-out", "Agarwal 2018 PMID 29331473: decline similar to prednisolone; 88 % composite response"),
    c("ISHAM prednisolone: P(exacerbation) months 1.5-12", pex(pr, 42, 365), 0.20, 0.45, "held-out", "Agarwal 2022 PMID 34503983: 33 % at 12 months"),
    c("Pred+itra vs pred: 12-month exacerbation risk ratio", pex(pi, 42, 365) / pex(pr, 42, 365), 0.40, 0.95, "held-out", "Agarwal 2022 PMID 34503983: 20.6 % vs 33 % (RR 0.62, p=0.054)"),
    c("Omalizumab 750 mg q4w: exacerbation rate ratio (4 mo)", at(vo1, 120, "CHAZ") / at(vo0, 120, "CHAZ"), 0.10, 0.80, "held-out", "Voskamp 2015 PMID 25640470: 2 vs 12 events"),
    c("Omalizumab 375 mg q2w: free IgE fall at 52 wk (%)", 100 * (1 - om$IGE_FREE[nrow(om)] / om$IGE_FREE[1]), 80, 99, "held-out", "Lowe 2009 PMID 19660004 (free IgE suppression on omalizumab)"),
    c("Omalizumab 375 mg q2w: total IgE fold at 52 wk", om$IGE_TOTAL[nrow(om)] / om$IGE_TOTAL[1], 1.5, 5, "calibration", "Lowe 2009 PMID 19660004 (total IgE rises 2-5x)"),
    c("NEBULAMB: L-AmB maintenance, 24-mo severe exacerbation risk ratio", pex(nb1, 122, 852) / pex(nb0, 122, 852), 0.70, 1.30, "held-out", "Godet 2022 PMID 34764182: 50.8 % vs 51.3 % (OR 0.98)"),
    c("Prednisone 10 mg/d: trabecular lumbar BMD change at wk 20 (%)", 100 * (at(la, 140, "BMD") - 1), -9.5, -7.0, "calibration", "Laan 1993 PMID 8105737: -8.2 % (95 % CI -12.7 to -3.7)"),
    c("After withdrawal: BMD recovery wk 20-44 (% points)", 100 * (at(la, 308, "BMD") - at(la, 140, "BMD")), 4.5, 6.0, "calibration", "Laan 1993 PMID 8105737: +5.3 % (95 % CI 0.7 to 9.9)"),
    c("Steroid-dependent: itraconazole adds total IgE fall at 16 wk (%)", 100 * (1 - at(sd1, 112, "IGE_TOTAL") / at(sd0, 112, "IGE_TOTAL")), 2, 50, "held-out (direction)", "Stevens 2000 PMID 10717010: 46 % vs 19 % responders; a single patient can only show the direction")
  )
  df <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(df) <- c("check", "model", "low", "high", "role", "source")
  df$model <- as.numeric(df$model); df$low <- as.numeric(df$low); df$high <- as.numeric(df$high)
  df$pass <- df$model >= df$low & df$model <= df$high
  df
}

## ---------------------------------------------------------------------------
##  steady state, threshold, omalizumab, DDI decomposition, long-term
## ---------------------------------------------------------------------------
abpa_steady_check <- function() {
  b <- abpa_base()
  o <- mrgsim(param(b, kb1 = 0, kb2 = 0), end = 365, delta = 365, rtol = 1e-9, atol = 1e-12)
  o <- as.data.frame(o)
  fast <- c("AG", "TH2", "IL13", "IL5", "PC", "TI", "FCER", "EOSB", "EOSA", "EPX", "PLUG", "FLUM", "FPLG", "CORT")
  max(abs(unlist(o[2, fast]) / unlist(o[1, fast]) - 1))
}

abpa_threshold <- function() {
  b <- abpa_base(); p <- as.list(param(b)); i0 <- init(b)
  u <- abpa_run("untreated", 1, delta = 1)
  it <- abpa_run("itraconazole", 56, delta = 0.25)
  kout <- u$KOUT_PLUG[1]
  data.frame(kout_untreated = kout, plug = i0$PLUG,
             Estar_fpen_0.05 = erad_threshold(p, i0$PLUG, kout, f_pen = 0.05),
             Estar_fpen_0.10 = erad_threshold(p, i0$PLUG, kout),
             Estar_fpen_0.20 = erad_threshold(p, i0$PLUG, kout, f_pen = 0.20),
             E_lum_itra_ss = mean(it$E_LUM_CAP[it$time >= 49]),
             Emax_class = p$Emax_af)
}

abpa_omalizumab_ladder <- function(ige = c(500, 1000, 2000, 3000, 5000)) {
  do.call(rbind, lapply(ige, function(x) {
    m <- abpa_with_ige(x)
    o <- abpa_run("omalizumab", 364, mod = m, delta = 7)
    e <- nrow(o)
    data.frame(baseline_IgE = x, free_IgE_fall_pct = 100 * (1 - o$IGE_FREE[e] / o$IGE_FREE[1]),
               free_IgE_ngmL = o$IGE_FREE_NG[e], effector_fall_pct = 100 * (1 - o$EFFECTOR[e] / o$EFFECTOR[1]),
               total_IgE_fold = o$IGE_TOTAL[e] / o$IGE_TOTAL[1])
  }))
}

## fixed steroid backbone +/- itraconazole; DDI and antifungal switched separately
abpa_ddi_decomposition <- function(days = 364) {
  bb <- list(prednisolone_10mg = rep_ev(10, "APRD", 1, 0, days),
             methylpred_8mg = rep_ev(8, "AMPD", 1, 0, days),
             budesonide_inh_1600ug = rep_ev(1.6, "ABUD", 1, 0, days))
  do.call(rbind, lapply(names(bb), function(n) {
    s0 <- abpa_run("x", days, events = bb[[n]])
    s1 <- abpa_run("x", days, events = bind_ev(bb[[n]], itra_ev(0, days)))
    sD <- abpa_run("x", days, events = bind_ev(bb[[n]], itra_ev(0, days)), DDI_OFF = 1)
    sA <- abpa_run("x", days, events = bind_ev(bb[[n]], itra_ev(0, days)), AF_OFF = 1)
    e <- nrow(s0)
    data.frame(backbone = n, AUC_peq_fold = s1$AUCP[e] / s0$AUCP[e],
               AUC_GR_fold = s1$AUCCS[e] / s0$AUCCS[e],
               dFEV1_total = s1$FEV1[e] - s0$FEV1[e],
               dFEV1_antifungal_only = sD$FEV1[e] - s0$FEV1[e],
               dFEV1_DDI_only = sA$FEV1[e] - s0$FEV1[e],
               cortisol_with_itra = s1$CORT[e], cortisol_without = s0$CORT[e])
  }))
}

abpa_lavage <- function(days = 364) {
  u <- abpa_base(); f0 <- init(u)$FPLG
  do.call(rbind, lapply(list(c("lavage", "lavage alone"), c("lavage_itra", "lavage + itraconazole"),
                             c("lavage_dupi_itra", "lavage + itraconazole + dupilumab")), function(a) {
    o <- if (a[1] == "lavage_dupi_itra") abpa_run("x", days, events = abpa_scenario("dupi_itra", days), lavage = TRUE)
         else abpa_run(a[1], days)
    t50 <- o$time[which(o$FPLG >= 0.5 * f0)[1]]
    data.frame(arm = a[2], day_sanctuary_half_refilled = ifelse(is.na(t50), NA, t50),
               FPLG_wk52 = o$FPLG[nrow(o)])
  }))
}

abpa_longterm <- function(years = 5) {
  d <- round(365 * years)
  ## rescue prednisolone: 2-week 0.5 mg/kg burst every time a further expected
  ## exacerbation accrues is not expressible as a fixed schedule; v1 used
  ## bursts every 6 months, kept here
  rescue <- Reduce(c, lapply(seq(0, d - 1, by = 182), function(t0) rep_ev(35, "APRD", 1, t0, t0 + 14)))
  arms <- list(untreated = bind_ev(), intermittent_pred = rescue,
               itraconazole = itra_ev(0, d), dupilumab = abpa_scenario("dupilumab", d),
               dupi_itra = abpa_scenario("dupi_itra", d), pred_10mg = rep_ev(10, "APRD", 1, 0, d))
  do.call(rbind, lapply(names(arms), function(n) {
    o <- abpa_run("x", d, events = arms[[n]], delta = 7); e <- nrow(o)
    data.frame(arm = n, BRON = o$BRON[e], dBRON = o$BRON[e] - o$BRON[1], FEV1 = o$FEV1[e],
               exacerbations = o$CHAZ[e], cum_pred_mg = o$CUMO[e], BMD = o$BMD[e])
  }))
}

## ---------------------------------------------------------------------------
##  main
## ---------------------------------------------------------------------------
main_abpa <- function(write_csv = TRUE, dir = ".") {
  t0 <- Sys.time()
  op <- options(width = 200, digits = 4); on.exit(options(op))
  cat("== ABPA QSP v2 ==\n")
  cat("\n[1] steady state: max relative drift of 14 fast states over 1 y (structure frozen):",
      signif(abpa_steady_check(), 3), "\n")
  b <- abpa_base(); i0 <- init(b)
  cat("    untreated: total IgE", round(i0$TI / ABPA_IGE_IU_TO_NM), "IU/mL, eos", round(i0$EOSB),
      "/uL, plug", round(i0$PLUG, 3), ", FLUM", signif(i0$FLUM, 3), ", FPLG", signif(i0$FPLG, 3), "\n")
  cat("\n[2] sanctuary threshold\n"); print(abpa_threshold())
  cat("\n[3] CYP3A4 interaction under the published designs\n"); ddi <- abpa_ddi_trials(); print(ddi)
  cat("\n[4] 52-week scenarios\n"); sc <- abpa_scenarios(); print(sc, row.names = FALSE)
  cat("\n[5] DDI decomposition on a fixed steroid backbone (52 wk)\n"); print(abpa_ddi_decomposition(), row.names = FALSE)
  cat("\n[6] omalizumab ladder (375 mg q2w)\n"); print(abpa_omalizumab_ladder(), row.names = FALSE)
  cat("\n[7] lavage\n"); print(abpa_lavage(), row.names = FALSE)
  cat("\n[8] 5-year arms\n"); print(abpa_longterm(), row.names = FALSE)
  cat("\n[9] clinical validation\n"); v <- abpa_validate(); print(v[, c("check", "model", "low", "high", "role", "pass")], row.names = FALSE)
  cat("\n    passed", sum(v$pass), "/", nrow(v), "\n")
  if (write_csv) {
    cal <- rbind(
      data.frame(check = paste0("DDI fold: ", ddi$victim), model = ddi$model_fold, low = ddi$obs_fold * 0.8,
                 high = ddi$obs_fold * 1.25, role = ddi$role, source = ddi$source,
                 pass = ddi$model_fold >= ddi$obs_fold * 0.8 & ddi$model_fold <= ddi$obs_fold * 1.25),
      data.frame(check = paste0("DDI t1/2 ratio: ", ddi$victim[-1]), model = ddi$model_t12_ratio[-1],
                 low = ddi$obs_t12_ratio[-1] * 0.8, high = ddi$obs_t12_ratio[-1] * 1.25, role = "held-out",
                 source = ddi$source[-1],
                 pass = ddi$model_t12_ratio[-1] >= ddi$obs_t12_ratio[-1] * 0.8 & ddi$model_t12_ratio[-1] <= ddi$obs_t12_ratio[-1] * 1.25),
      v)
    write.csv(cal, file.path(dir, "abpa_calibration.csv"), row.names = FALSE)
  }
  cat("\nrun time", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s\n")
  invisible(list(ddi = ddi, scenarios = sc, validation = v))
}

if (sys.nframe() == 0L && !interactive()) main_abpa()
