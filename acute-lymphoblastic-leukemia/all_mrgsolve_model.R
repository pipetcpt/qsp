# =============================================================================
# Acute Lymphoblastic Leukemia (ALL) — QSP / mrgsolve model
# =============================================================================
# File    : all_mrgsolve_model.R
# Version : 2.0  (2026-12-10)   [v1.0 2026-07-01 — see all_validation_report.md]
# Model    : 31 ODEs, time in DAYS.
#
# v2 was written during the scheduled re-validation of the library. v1 ran but
# (i) normal haematopoiesis had no steady state (ANC drifted +21 %, platelets
# +60 % with no disease and no drug), (ii) PEG-asparaginase activity was a
# factor of 1000 too high (IU/L read as IU/mL) and plasma asparagine could not
# fall below 3.2 uM, (iii) an intrathecal methotrexate dose in mg was written
# straight into a compartment read as mg/L, (iv) there was a single leukaemic
# clone, so every treated scenario was cured and no relapse was possible, and
# (v) the Shiny app needed packages that are not in the library stack. The
# defects and what was done about them are listed in all_validation_report.md.
#
# Structure
#   PK      vincristine (3-cmt IV), dexamethasone (1-cmt oral), PEG-
#           asparaginase (activity + asparagine depletion), methotrexate
#           (3-cmt + a mass-balanced CSF compartment, IV or intrathecal),
#           6-mercaptopurine -> TGN (TPMT/NUDT15 scaled), dasatinib or
#           ponatinib (1-cmt oral), inotuzumab ozogamicin, blinatumomab
#           (continuous infusion), CD19 CAR-T cellular kinetics.
#   Disease two competing clones (drug-sensitive S and resistant R) in one
#           logistic marrow niche + a CNS sanctuary compartment, with an
#           extinction floor at one leukaemic cell, so MRD, molecular
#           remission, cure and relapse are all emergent.
#   Host    Friberg transit chains for neutrophils and platelets whose set
#           point is the marrow space left by the blasts; IL-6 and IL-6
#           receptor signalling for CRS (tocilizumab blocks the receptor and
#           therefore raises IL-6 while lowering the grade).
#
# Units: days; mg and ug for amounts; mg/L, ug/L and pg/mL for concentrations;
#        blast burden in % of marrow nucleated cells; ANC and platelets in
#        10^9/L; asparagine in uM; TGN in pmol/8x10^8 RBC.
#
# Calibration sources (full list and PMIDs in all_references.md):
#   Crom 1994 (vincristine PK), Yang 2008 / Balis 1983 (dexamethasone),
#   Avramis 2002 / 2007 (PEG-asparaginase activity and asparagine depletion),
#   Bleyer 1978, Evans 1983, Shapiro 1975 (methotrexate plasma and CSF),
#   Relling 2019 CPIC, Lennard 1990, Moriyama 2016 (thiopurines),
#   Brave 2008 / Dasatinib label (dasatinib), Cortes 2012 (ponatinib),
#   Zhu 2016 (blinatumomab), Kantarjian 2016 INO-VATE (inotuzumab),
#   Maude 2018 ELIANA and Stein 2019 (CD19 CAR-T), Friberg 2002
#   (myelosuppression), Silverman 2010 DFCI, Larson 1995 CALGB 8811,
#   Foa 2020 GIMEMA LAL1509, Jabbour 2015 hyper-CVAD + ponatinib,
#   Kantarjian 2017 TOWER, Berry 2017 (MRD and outcome).
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

# =============================================================================
# MODEL CODE
# =============================================================================

all_model_code <- '
[PROB]
Acute lymphoblastic leukaemia QSP model, v2. Two-clone marrow burden with a
CNS sanctuary, nine agents, Friberg myelosuppression and CRS. Time in days.

[PARAM] @annotated
// ---------------- vincristine, 3-compartment IV (Crom 1994) --------------
VCR_CL   : 480  : clearance (L/day)
VCR_V1   : 30   : central volume (L)
VCR_Q2   : 300  : fast intercompartmental clearance (L/day)
VCR_V2   : 120  : fast peripheral volume (L)
VCR_Q3   : 60   : slow intercompartmental clearance (L/day)
VCR_V3   : 110  : slow peripheral (tubulin-bound) volume (L)
VCR_EC50 : 0.0015 : kill EC50 (mg/L) ASSUMED, calibrated
VCR_Emax : 0.80 : maximum kill (1/day) ASSUMED, calibrated
VCR_hill : 1.2  : Hill coefficient ASSUMED

// ---------------- dexamethasone, 1-compartment oral ----------------------
DEX_ka   : 20   : absorption rate (1/day)
DEX_CL   : 350  : clearance (L/day)
DEX_V    : 100  : volume (L)
DEX_F    : 0.85 : oral bioavailability
DEX_EC50 : 0.008 : kill EC50 (mg/L) ASSUMED, calibrated
DEX_Emax : 0.75 : maximum kill (1/day) ASSUMED, calibrated
GR_resist: 0    : fraction of the sensitive clone that is steroid refractory

// ---------------- PEG-asparaginase + asparagine --------------------------
ASP_kel   : 0.0495 : activity decay (1/day), t1/2 14 d (Avramis 2002)
ASP_V     : 1.6    : volume of distribution of enzyme activity (L)
ASP_immunog : 0    : silent inactivation, extra clearance fraction (0-1)
ASN_kin   : 25   : asparagine appearance (uM/day)
ASN_kout  : 0.5  : asparagine turnover (1/day); baseline 50 uM
ASN_Vmax  : 150  : maximum deamidation rate (uM/day)
ASN_Km_E  : 0.10 : enzyme activity for half-maximum deamidation (IU/mL)
ASN_Km_S  : 2    : asparagine Km of asparaginase (uM)
ASP_Emax  : 0.45 : maximum kill from asparagine depletion (1/day) ASSUMED
ASN_EC50  : 10   : asparagine below which kill is half-maximal (uM) ASSUMED

// ---------------- methotrexate, 3-compartment + CSF ----------------------
MTX_CL   : 260  : clearance (L/day)
MTX_V1   : 20   : central volume (L)
MTX_Q2   : 100  : fast intercompartmental clearance (L/day)
MTX_V2   : 20   : fast peripheral volume (L)
MTX_Q3   : 1.5  : slow intercompartmental clearance (L/day)
MTX_V3   : 10   : slow peripheral volume (L)
MTX_QCSF : 0.016 : plasma-to-CSF clearance (L/day), gives 3 % CSF/plasma
MTX_CLCSF: 0.5  : CSF bulk-flow clearance (L/day)
MTX_VCSF : 0.13 : CSF volume (L)
MTX_EC50 : 0.45 : systemic kill EC50 (mg/L) = 1 uM ASSUMED, calibrated
MTX_Emax : 0.55 : maximum systemic kill (1/day) ASSUMED
MTX_CSF_EC50 : 0.05 : CNS kill EC50 (mg/L) ASSUMED
MTX_CSF_Emax : 0.50 : maximum CNS kill (1/day) ASSUMED

// ---------------- 6-mercaptopurine -> TGN --------------------------------
MP_ka   : 15   : absorption rate (1/day)
MP_CL   : 2000 : apparent clearance (L/day)
MP_V    : 100  : apparent volume (L)
MP_F    : 0.16 : bioavailability (high first-pass, xanthine oxidase)
TPMT_mult   : 1 : TPMT activity (1 normal, 0.3 intermediate, 0.05 poor)
NUDT15_mult : 1 : NUDT15 activity (1 normal, 0.3 intermediate, 0.05 poor)
TGN_kform : 5900 : TGN formation constant (pmol/8e8 RBC per (mg/L) per day)
TGN_kel   : 0.14 : TGN elimination (1/day), t1/2 5 d
TGN_EC50  : 400 : antileukaemic EC50 (pmol/8e8 RBC) ASSUMED, calibrated
TGN_Emax  : 0.30 : maximum antileukaemic kill (1/day) ASSUMED
TGN_myelo_EC50 : 600 : myelosuppression EC50 (pmol/8e8 RBC), calibrated to CPIC
TGN_myelo_Emax : 0.90 : maximum myelosuppressive effect (fraction)

// ---------------- TKI (dasatinib by default; ponatinib by override) ------
TKI_ka   : 10   : absorption rate (1/day)
TKI_CL   : 3500 : apparent clearance (L/day)
TKI_V    : 700  : apparent volume (L)
TKI_F    : 0.75 : bioavailability
TKI_EC50 : 0.012 : kill EC50 (mg/L) ASSUMED, calibrated
TKI_Emax : 0.90 : maximum kill of the Ph+ clone (1/day) ASSUMED
TKI_CNS  : 0.10 : CSF-to-plasma ratio of the TKI (dasatinib 5-28 %)
Ph_pos   : 0    : 1 if BCR-ABL1 positive (TKI has a target)
T315I    : 0    : gatekeeper mutation in the resistant clone
Ponatinib_active : 0 : 1 if the TKI given is ponatinib (active against T315I)

// ---------------- inotuzumab ozogamicin ----------------------------------
INO_CL   : 0.38 : clearance (L/day)
INO_V    : 5    : volume (L)
INO_EC50 : 0.04 : kill EC50 (mg/L) ASSUMED, calibrated
INO_Emax : 0.85 : maximum kill (1/day) ASSUMED
CD22_expr : 1   : CD22 expression of the sensitive clone (0-1)
CD22_expr_R : 0.25 : CD22 expression of the resistant clone (0-1)

// ---------------- blinatumomab -------------------------------------------
BLIN_kel : 8.3  : elimination (1/day), t1/2 2 h (Zhu 2016)
BLIN_V   : 4.5  : volume (L)
BLIN_EC50 : 0.2 : T-cell engagement EC50 (ug/L = 200 pg/mL) ASSUMED
BLIN_Emax : 0.85 : maximum kill (1/day) ASSUMED
Tcell_fit : 1   : T-cell fitness multiplier (0-1), lower after heavy pretreatment
CD19_expr : 1   : CD19 expression of the sensitive clone (0-1)
CD19_expr_R : 0 : CD19 expression of the resistant clone (antigen escape)

// ---------------- CD19 CAR-T ---------------------------------------------
CART_kexp  : 0.85 : maximum antigen-driven expansion (1/day)
CART_max   : 1500 : maximum CAR-T density, homeostatic ceiling (cells/uL)
CART_kcon  : 0.03 : contraction/exhaustion (1/day)
CART_Km_Ag : 3    : blast % for half-maximum antigen drive
CART_kbt   : 1.2  : blood-to-marrow trafficking (1/day)
CART_ktb   : 0.6  : marrow-to-blood trafficking (1/day)
CART_kkill : 0.010 : kill per (CAR-T cell/uL) per day ASSUMED, calibrated
CART_sat   : 150  : CAR-T density at half-maximum kill (cells/uL) ASSUMED
CART_persist : 0.004 : long-term persistence floor rate (1/day)

// ---------------- CRS / IL-6 ---------------------------------------------
IL6_base    : 5    : baseline IL-6 (pg/mL)
IL6_kprod_CART : 12000 : maximum IL-6 production during CAR-T expansion (pg/mL/day)
IL6_Km_CART : 120 : CAR-T density at half-maximum IL-6 production (cells/uL)
IL6_kprod_BLIN : 900 : maximum IL-6 production from BiTE engagement (pg/mL/day)
IL6_kel     : 2.77 : IL-6 elimination (1/day), t1/2 6 h
IL6_EC50    : 2000 : IL-6 for half-maximum IL-6R signalling (pg/mL)
Toci_on     : 0    : tocilizumab given (blocks IL-6R, raises measured IL-6)
Toci_eff    : 0.80 : fraction of IL-6R signalling blocked by tocilizumab
Toci_clr    : 0.55 : fraction of IL-6 clearance that is receptor mediated

// ---------------- leukaemia ----------------------------------------------
k_grow     : 0.085 : net proliferation of the blast population (1/day)
BM_max     : 100  : marrow carrying capacity (% nucleated cells)
blast_init : 85   : blast burden at the start of the simulation (%)
f_R_init   : 1e-4 : fraction of the burden that is resistant at diagnosis
mu_res     : 0    : de novo sensitive-to-resistant mutation flux (1/day); 0 by default, see the report
res_chemo  : 0.25 : chemotherapy sensitivity of the resistant clone (0-1)
res_steroid: 0.10 : steroid sensitivity of the resistant clone (0-1)
res_tki    : 0.12 : TKI sensitivity of the resistant clone (kinase-domain or BCR-ABL1-independent resistance)
k_sanctuary: 0.004 : seeding of the CNS compartment from marrow (1/day)
CNS_max    : 100  : CNS carrying capacity (index)
k_CNS_death: 0.01 : baseline CNS blast loss (1/day)
CNS_init   : 0    : CNS burden at the start (index)
cell_floor : 1e-10 : one leukaemic cell, as % of marrow (extinction threshold)
kill_cap   : 0.97 : maximum total kill from all agents (1/day)

// ---------------- normal haematopoiesis (Friberg 2002) -------------------
ANC_base  : 3    : neutrophil set point with an empty marrow (10^9/L)
ANC_MTT   : 5    : mean maturation time (days)
ANC_gamma : 0.17 : feedback exponent
PLT_base  : 250  : platelet set point with an empty marrow (10^9/L)
PLT_MTT   : 7    : mean maturation time (days)
PLT_gamma : 0.19 : feedback exponent
f_crowd   : 0.92 : marrow space taken by a full blast infiltrate (0-1)
DEX_demarg : 1.5 : maximal demargination rise in measured ANC on steroid

// ---------------- treatment switches -------------------------------------
use_VCR : 0 : vincristine on
use_DEX : 0 : dexamethasone on
use_ASP : 0 : asparaginase on
use_MTX : 0 : methotrexate on
use_MP  : 0 : 6-mercaptopurine on
use_TKI : 0 : TKI on
use_INO : 0 : inotuzumab on
use_BLIN: 0 : blinatumomab on
use_CART: 0 : CAR-T on

[CMT] @annotated
VCR_c   : vincristine, central (mg)
VCR_p1  : vincristine, fast peripheral (mg)
VCR_p2  : vincristine, slow peripheral (mg)
DEX_g   : dexamethasone, gut (mg)
DEX_c   : dexamethasone, central (mg)
ASP_c   : asparaginase activity, central (IU)
ASN     : plasma asparagine (uM)
MTX_c   : methotrexate, central (mg)
MTX_p1  : methotrexate, fast peripheral (mg)
MTX_p2  : methotrexate, slow peripheral (mg)
MTX_csf : methotrexate, CSF (mg)
MP_g    : 6-mercaptopurine, gut (mg)
MP_c    : 6-mercaptopurine, central (mg)
TGN     : thioguanine nucleotides (pmol/8e8 RBC)
TKI_g   : TKI, gut (mg)
TKI_c   : TKI, central (mg)
INO_c   : inotuzumab ozogamicin, central (mg)
BLIN_c  : blinatumomab, central (ug)
CART_b  : CAR-T cells, blood (cells/uL)
CART_t  : CAR-T cells, marrow (cells/uL)
IL6     : interleukin-6 (pg/mL)
BL_S    : drug-sensitive blasts (% of marrow)
BL_R    : resistant blasts (% of marrow)
CNS     : CNS sanctuary blasts (index)
ANC_p   : neutrophil proliferative pool (10^9/L)
ANC_t1  : neutrophil transit 1 (10^9/L)
ANC_t2  : neutrophil transit 2 (10^9/L)
ANC_c   : circulating neutrophils (10^9/L)
PLT_p   : megakaryocyte proliferative pool (10^9/L)
PLT_t1  : platelet transit (10^9/L)
PLT_c   : circulating platelets (10^9/L)

[GLOBAL]
#define C_VCR  (VCR_c/VCR_V1)
#define C_DEX  (DEX_c/DEX_V)
#define A_ASP  (ASP_c/(ASP_V*1000.0))      // IU/mL
#define C_MTX  (MTX_c/MTX_V1)
#define C_CSF  (MTX_csf/MTX_VCSF)
#define C_MP   (MP_c/MP_V)
#define C_TKI  (TKI_c/TKI_V)
#define C_INO  (INO_c/INO_V)
#define C_BLIN (BLIN_c/BLIN_V)             // ug/L

double emax_fn(double emax, double c, double ec50, double h) {
  if (c <= 0.0) return 0.0;
  double cn = pow(c, h), en = pow(ec50, h);
  return emax * cn / (en + cn);
}

[MAIN]
// --- individual (virtual population) ---
double KG   = k_grow   * exp(ETA(1));
double SENS = exp(ETA(2));                 // overall drug sensitivity
double FR0  = f_R_init * exp(ETA(3));      // resistant fraction at diagnosis
double BL0  = blast_init * exp(ETA(4));
if (BL0 > 99.0) BL0 = 99.0;
double TFIT = Tcell_fit * exp(ETA(5));     // T-cell fitness (BiTE/CAR-T)
double IL6F = exp(ETA(6));                 // inflammatory response

// --- marrow space left for normal haematopoiesis at t = 0 ---
double niche0 = 1.0 - f_crowd * (BL0 / 100.0);
if (niche0 < 0.02) niche0 = 0.02;

VCR_c_0 = 0; VCR_p1_0 = 0; VCR_p2_0 = 0;
DEX_g_0 = 0; DEX_c_0 = 0;
ASP_c_0 = 0;
ASN_0   = ASN_kin / ASN_kout;              // 50 uM
MTX_c_0 = 0; MTX_p1_0 = 0; MTX_p2_0 = 0; MTX_csf_0 = 0;
MP_g_0 = 0; MP_c_0 = 0; TGN_0 = 0;
TKI_g_0 = 0; TKI_c_0 = 0;
INO_c_0 = 0; BLIN_c_0 = 0;
CART_b_0 = 0; CART_t_0 = 0;
IL6_0 = IL6_base;

BL_S_0 = BL0 * (1.0 - FR0);
BL_R_0 = BL0 * FR0;
CNS_0  = CNS_init;

ANC_p_0 = ANC_base * niche0; ANC_t1_0 = ANC_p_0; ANC_t2_0 = ANC_p_0; ANC_c_0 = ANC_p_0;
PLT_p_0 = PLT_base * niche0; PLT_t1_0 = PLT_p_0; PLT_c_0 = PLT_p_0;

[ODE]
// =========================== PHARMACOKINETICS ============================
dxdt_VCR_c  = -(VCR_CL/VCR_V1)*VCR_c
              - (VCR_Q2/VCR_V1)*VCR_c + (VCR_Q2/VCR_V2)*VCR_p1
              - (VCR_Q3/VCR_V1)*VCR_c + (VCR_Q3/VCR_V3)*VCR_p2;
dxdt_VCR_p1 =  (VCR_Q2/VCR_V1)*VCR_c - (VCR_Q2/VCR_V2)*VCR_p1;
dxdt_VCR_p2 =  (VCR_Q3/VCR_V1)*VCR_c - (VCR_Q3/VCR_V3)*VCR_p2;

dxdt_DEX_g = -DEX_ka*DEX_g;
dxdt_DEX_c =  DEX_F*DEX_ka*DEX_g - (DEX_CL/DEX_V)*DEX_c;

dxdt_ASP_c = -(ASP_kel + 0.35*ASP_immunog)*ASP_c;
double ASNs = (ASN > 0.0) ? ASN : 0.0;
double deamid = ASN_Vmax * (A_ASP/(ASN_Km_E + A_ASP + 1e-12)) * (ASNs/(ASN_Km_S + ASNs));
dxdt_ASN = ASN_kin - ASN_kout*ASNs - use_ASP*deamid;

double J_csf = MTX_QCSF*(C_MTX - C_CSF);
dxdt_MTX_c  = -(MTX_CL/MTX_V1)*MTX_c
              - (MTX_Q2/MTX_V1)*MTX_c + (MTX_Q2/MTX_V2)*MTX_p1
              - (MTX_Q3/MTX_V1)*MTX_c + (MTX_Q3/MTX_V3)*MTX_p2 - J_csf;
dxdt_MTX_p1 =  (MTX_Q2/MTX_V1)*MTX_c - (MTX_Q2/MTX_V2)*MTX_p1;
dxdt_MTX_p2 =  (MTX_Q3/MTX_V1)*MTX_c - (MTX_Q3/MTX_V3)*MTX_p2;
dxdt_MTX_csf = J_csf - MTX_CLCSF*C_CSF;

dxdt_MP_g = -MP_ka*MP_g;
dxdt_MP_c =  MP_F*MP_ka*MP_g - (MP_CL/MP_V)*MP_c;
// low TPMT/NUDT15 activity shunts substrate into, and keeps, thioguanine
// nucleotides; CPIC: poor metabolisers need a ~90 % dose reduction
double shunt = 1.0 / (TPMT_mult*NUDT15_mult + 0.08);
dxdt_TGN = TGN_kform * C_MP * shunt - TGN_kel*TGN;

dxdt_TKI_g = -TKI_ka*TKI_g;
dxdt_TKI_c =  TKI_F*TKI_ka*TKI_g - (TKI_CL/TKI_V)*TKI_c;

dxdt_INO_c  = -(INO_CL/INO_V)*INO_c;
dxdt_BLIN_c = -BLIN_kel*BLIN_c;

// =========================== DISEASE BURDEN ==============================
double S = (BL_S > 0.0) ? BL_S : 0.0;
double R = (BL_R > 0.0) ? BL_R : 0.0;
double BT = S + R;
double Ag = BT/(BT + CART_Km_Ag);

// =========================== CELLULAR KINETICS ===========================
double Cb = (CART_b > 0.0) ? CART_b : 0.0;
double Ct = (CART_t > 0.0) ? CART_t : 0.0;
// CAR-T expand only against CD19 they can see; antigen-negative escape
// therefore removes the stimulus as well as the target
double Ag19 = (CD19_expr*S + CD19_expr_R*R);
Ag19 = Ag19/(Ag19 + CART_Km_Ag);
double cart_space = 1.0 - (Cb + Ct)/CART_max;
if (cart_space < 0.0) cart_space = 0.0;
double cart_net = CART_kexp*Ag19*TFIT*cart_space - CART_kcon - CART_persist*(1.0-Ag19);
dxdt_CART_b = use_CART*cart_net*Cb - CART_kbt*Cb + CART_ktb*Ct;
dxdt_CART_t = use_CART*cart_net*Ct + CART_kbt*Cb - CART_ktb*Ct;

// =========================== IL-6 / CRS ==================================
double blin_eng = use_BLIN*TFIT*(C_BLIN/(BLIN_EC50 + C_BLIN + 1e-12))
                  * (CD19_expr*S + CD19_expr_R*R)/(BT + CART_Km_Ag);
double il6_prod = IL6F*(use_CART*IL6_kprod_CART*(Ct/(Ct + IL6_Km_CART))*Ag19
                  + IL6_kprod_BLIN*blin_eng);
double il6_cl   = IL6_kel*(1.0 - Toci_clr*Toci_on);
dxdt_IL6 = il6_prod - il6_cl*(IL6 - IL6_base);

// =========================== PD: KILL TERMS ==============================
double E_VCR = use_VCR*SENS*emax_fn(VCR_Emax, C_VCR, VCR_EC50, VCR_hill);
double E_DEX = use_DEX*SENS*(1.0-GR_resist)*emax_fn(DEX_Emax, C_DEX, DEX_EC50, 1.0);
double asn_dep = ASP_Emax * (ASN_EC50/(ASN_EC50 + ASNs));
double E_ASP = use_ASP*SENS*asn_dep;
double E_MTX = use_MTX*SENS*emax_fn(MTX_Emax, C_MTX, MTX_EC50, 1.0);
double E_MTXC= use_MTX*emax_fn(MTX_CSF_Emax, C_CSF, MTX_CSF_EC50, 1.0);
double E_TGN = use_MP*SENS*emax_fn(TGN_Emax, TGN, TGN_EC50, 1.0);
double tki_eff = use_TKI*Ph_pos*emax_fn(TKI_Emax, C_TKI, TKI_EC50, 1.0);
double E_TKI_S = tki_eff;
// the resistant clone either carries T315I -- which abolishes dasatinib and
// imatinib activity but not ponatinib -- or is resistant for other reasons
double E_TKI_R = tki_eff * ((T315I > 0.5)
                 ? ((Ponatinib_active > 0.5) ? 1.0 : 0.02)
                 : res_tki);
double ino_c  = use_INO*SENS*emax_fn(INO_Emax, C_INO, INO_EC50, 1.0);
double E_INO_S = ino_c*CD22_expr;
double E_INO_R = ino_c*CD22_expr_R;
double blin_c = use_BLIN*TFIT*emax_fn(BLIN_Emax, C_BLIN, BLIN_EC50, 1.0);
double E_BLIN_S = blin_c*CD19_expr;
double E_BLIN_R = blin_c*CD19_expr_R;
double cart_c = use_CART*SENS*CART_kkill*Ct/(1.0 + Ct/CART_sat);
double E_CART_S = cart_c*CD19_expr;
double E_CART_R = cart_c*CD19_expr_R;

double chemo_S = E_VCR + E_ASP + E_MTX + E_TGN;
double chemo_R = res_chemo*(E_VCR + E_ASP + E_MTX + E_TGN);
double kill_S = chemo_S + E_DEX + E_TKI_S + E_INO_S + E_BLIN_S + E_CART_S;
double kill_R = chemo_R + res_steroid*E_DEX + E_TKI_R + E_INO_R + E_BLIN_R + E_CART_R;
if (kill_S > kill_cap) kill_S = kill_cap;
if (kill_R > kill_cap) kill_R = kill_cap;

// extinction: a clone below one cell cannot regrow
double aliveS = (S > cell_floor) ? 1.0 : 0.0;
double aliveR = (R > cell_floor) ? 1.0 : 0.0;
double logi = 1.0 - BT/BM_max;
if (logi < 0.0) logi = 0.0;

dxdt_BL_S = aliveS*KG*S*logi - kill_S*S - mu_res*S;
dxdt_BL_R = aliveR*KG*R*logi - kill_R*R + aliveS*mu_res*S;

double CNSs = (CNS > 0.0) ? CNS : 0.0;
double cns_kill = E_MTXC + TKI_CNS*E_TKI_S;
dxdt_CNS = k_sanctuary*BT*(1.0 - CNSs/CNS_max) - (cns_kill + k_CNS_death)*CNSs;

// =========================== MYELOSUPPRESSION ============================
double niche = 1.0 - f_crowd*(BT/100.0);
if (niche < 0.02) niche = 0.02;

double myelo = 0.30*E_VCR + 0.45*E_MTX + 0.10*E_INO_S + 0.10*E_BLIN_S
               + 0.25*E_CART_S
               + use_MP*emax_fn(TGN_myelo_Emax, TGN, TGN_myelo_EC50, 1.0);
if (myelo > 0.95) myelo = 0.95;

double ANCc = (ANC_c > 0.001) ? ANC_c : 0.001;
double fb_a = pow((ANC_base*niche)/ANCc, ANC_gamma);
if (fb_a > 20.0) fb_a = 20.0;
double ktrA = 4.0/ANC_MTT;
dxdt_ANC_p  = ktrA*ANC_p*(1.0 - myelo)*fb_a - ktrA*ANC_p;
dxdt_ANC_t1 = ktrA*(ANC_p  - ANC_t1);
dxdt_ANC_t2 = ktrA*(ANC_t1 - ANC_t2);
dxdt_ANC_c  = ktrA*(ANC_t2 - ANC_c);

double PLTc = (PLT_c > 0.1) ? PLT_c : 0.1;
double fb_p = pow((PLT_base*niche)/PLTc, PLT_gamma);
if (fb_p > 20.0) fb_p = 20.0;
double ktrP = 3.0/PLT_MTT;
dxdt_PLT_p  = ktrP*PLT_p*(1.0 - 0.85*myelo)*fb_p - ktrP*PLT_p;
dxdt_PLT_t1 = ktrP*(PLT_p  - PLT_t1);
dxdt_PLT_c  = ktrP*(PLT_t1 - PLT_c);

[TABLE]
double Sx = (BL_S > 0.0) ? BL_S : 0.0;
double Rx = (BL_R > 0.0) ? BL_R : 0.0;
double BLAST = Sx + Rx;
double MRD_pct = BLAST;
double MRD_log10 = log10((BLAST > 1e-12 ? BLAST : 1e-12)/100.0);
int CR_flag     = (BLAST < 5.0) ? 1 : 0;
int MRDneg_flag = (BLAST < 0.01) ? 1 : 0;
double res_frac = (BLAST > 0.0) ? Rx/BLAST : 0.0;

double VCR_ngmL = 1000.0*C_VCR;
double DEX_ngmL = 1000.0*C_DEX;
double ASP_IUmL = A_ASP;
double MTX_uM   = C_MTX/0.4544;
double MTX_CSF_uM = C_CSF/0.4544;
double TKI_ngmL = 1000.0*C_TKI;
double INO_ngmL = 1000.0*C_INO;
double BLIN_pgmL = 1000.0*C_BLIN;
double MP_ngmL  = 1000.0*C_MP;

// measured ANC includes steroid demargination
double demarg = 1.0 + DEX_demarg*(C_DEX/(DEX_EC50 + C_DEX + 1e-12));
double ANC_out = ((ANC_c > 0.0) ? ANC_c : 0.0)*demarg;
double PLT_out = (PLT_c > 0.0) ? PLT_c : 0.0;
int FN_flag = (ANC_out < 0.5) ? 1 : 0;
int Thrombocytopenia_G4 = (PLT_out < 25.0) ? 1 : 0;

double IL6_out = (IL6 > 0.0) ? IL6 : 0.0;
double IL6R_sig = (IL6_out/(IL6_EC50 + IL6_out))*(1.0 - Toci_eff*Toci_on);
int CRS_grade = 0;
if (IL6R_sig > 0.22) CRS_grade = 1;
if (IL6R_sig > 0.25) CRS_grade = 2;
if (IL6R_sig > 0.58) CRS_grade = 3;
if (IL6R_sig > 0.75) CRS_grade = 4;
double CART_b_out = (CART_b > 0.0) ? CART_b : 0.0;
double CART_t_out = (CART_t > 0.0) ? CART_t : 0.0;
double CNS_out = (CNS > 0.0) ? CNS : 0.0;
double ASN_out = (ASN > 0.0) ? ASN : 0.0;
double TGN_out = (TGN > 0.0) ? TGN : 0.0;
double niche_out = 1.0 - f_crowd*(BLAST/100.0);

[OMEGA] @annotated
e_kgrow : 0.09 : growth rate
e_sens  : 0.25 : drug sensitivity
e_fR    : 0 : resistant fraction (set per patient through idata)
e_blast : 0.04 : blast burden at diagnosis
e_tfit  : 0.70 : T-cell fitness
e_il6   : 0.60 : inflammatory response (IL-6 production)

[CAPTURE] @annotated
BLAST : total marrow blasts (%)
MRD_pct : MRD (% marrow)
MRD_log10 : log10 blast fraction
CR_flag : morphological CR (<5 % blasts)
MRDneg_flag : MRD negative (<0.01 %)
res_frac : resistant fraction of the burden
VCR_ngmL : vincristine (ng/mL)
DEX_ngmL : dexamethasone (ng/mL)
ASP_IUmL : asparaginase activity (IU/mL)
ASN_out : plasma asparagine (uM)
MTX_uM : methotrexate plasma (uM)
MTX_CSF_uM : methotrexate CSF (uM)
MP_ngmL : 6-mercaptopurine (ng/mL)
TGN_out : TGN (pmol/8e8 RBC)
TKI_ngmL : TKI (ng/mL)
INO_ngmL : inotuzumab (ng/mL)
BLIN_pgmL : blinatumomab (pg/mL)
CART_b_out : CAR-T in blood (cells/uL)
CART_t_out : CAR-T in marrow (cells/uL)
IL6_out : IL-6 (pg/mL)
IL6R_sig : IL-6 receptor signalling (0-1)
CRS_grade : CRS grade
ANC_out : ANC (10^9/L)
PLT_out : platelets (10^9/L)
FN_flag : ANC < 0.5
Thrombocytopenia_G4 : platelets < 25
CNS_out : CNS sanctuary burden (index)
niche_out : marrow space free for haematopoiesis
'

# =============================================================================
# BUILD
# =============================================================================
all_model <- function() {
  if (!exists(".ALL_MOD", envir = globalenv()) || is.null(get0(".ALL_MOD", envir = globalenv()))) {
    assign(".ALL_MOD", mcode("all_qsp_v2", all_model_code, atol = 1e-10, rtol = 1e-8),
           envir = globalenv())
  }
  get(".ALL_MOD", envir = globalenv())
}

# =============================================================================
# DOSING HELPERS
# =============================================================================
# Body surface area is passed explicitly; the model itself is not scaled by
# BSA, so a dose is always the absolute amount actually given.

ev_vcr  <- function(times, bsa = 0.9, cap = 2.0)
  ev(time = times, amt = min(1.5 * bsa, cap), cmt = "VCR_c")
ev_dex  <- function(times, bsa = 0.9, mgm2 = 6)
  ev(time = times, amt = mgm2 * bsa, cmt = "DEX_g")
ev_pred <- function(times, bsa = 0.9, mgm2 = 60)   # prednisone, dexamethasone-equivalent /6.67
  ev(time = times, amt = mgm2 * bsa / 6.67, cmt = "DEX_g")
ev_asp  <- function(times, bsa = 0.9, ium2 = 2500)
  ev(time = times, amt = ium2 * bsa, cmt = "ASP_c")
ev_itmtx<- function(times, mg = 12)
  ev(time = times, amt = mg, cmt = "MTX_csf")
ev_hdmtx<- function(times, bsa = 0.9, gm2 = 5, hours = 24)
  ev(time = times, amt = gm2 * 1000 * bsa, cmt = "MTX_c", rate = gm2 * 1000 * bsa / (hours / 24))
ev_mp   <- function(times, bsa = 0.9, mgm2 = 75)
  ev(time = times, amt = mgm2 * bsa, cmt = "MP_g")
ev_tki  <- function(times, mg = 140)
  ev(time = times, amt = mg, cmt = "TKI_g")
ev_ino  <- function(times, bsa = 1.73, mgm2 = c(0.8, 0.5, 0.5))
  ev(time = times, amt = mgm2 * bsa, cmt = "INO_c")
# a continuous blinatumomab infusion, written as 6-hourly micro-doses
ev_blin <- function(start, end, ug_day)
  ev(time = seq(start, end - 0.25, by = 0.25), amt = ug_day / 4, cmt = "BLIN_c")
ev_cart <- function(time = 0, cells_per_kg = 2.5e6, weight = 50, blood_L = 3.0)
  ev(time = time, amt = cells_per_kg * weight / (blood_L * 1e6), cmt = "CART_b")

# Dasatinib is the default TKI; these are the ponatinib overrides
# (Cortes 2012: 45 mg once daily, Cmax ~73 ng/mL, t1/2 ~24 h).
ponatinib_param <- list(TKI_CL = 760, TKI_V = 500, TKI_F = 0.7, TKI_ka = 8,
                        TKI_EC50 = 0.018, TKI_CNS = 0.05, Ponatinib_active = 1)

# =============================================================================
# SIMULATION HELPERS
# =============================================================================
all_sim <- function(events = NULL, par = list(), end = 90, delta = 0.25,
                    nid = 1, seed = 20261210, mod = all_model(), idata = NULL, ...) {
  m <- mod
  if (length(par)) m <- do.call(param, c(list(m), par))
  if (nid <= 1 && is.null(idata)) m <- zero_re(m) else set.seed(seed)
  if (is.null(events)) events <- ev(time = 0, amt = 0, cmt = "VCR_c")
  if (is.null(idata)) idata <- data.frame(ID = seq_len(nid))
  keep <- c("ID", names(as.list(param(m))))
  idata <- idata[, intersect(names(idata), keep), drop = FALSE]
  out <- mrgsim(m, events = events, idata = idata, end = end, delta = delta,
                maxsteps = 1e6, obsonly = TRUE, ...)
  as.data.frame(out)
}

# Virtual population. A resistant (antigen-low or refractory) subclone is
# present in only a fraction of patients -- p_res -- and when it is present it
# already makes up a sizeable part of the burden. That mixture, rather than one
# lognormal, is what lets the model reproduce both the response rate and the
# depth of response of the relapsed/refractory trials: patients without the
# subclone clear to MRD negativity, patients with it do not respond.
all_vpop <- function(n, p_res = 0.1, fR_med = 0.01, fR_sd = 2.5,
                     fR_absent = 1e-13, seed = 20261210) {
  set.seed(seed)
  has <- runif(n) < p_res
  fR <- ifelse(has, fR_med * exp(rnorm(n, 0, fR_sd)), fR_absent)
  fR[fR > 0.95] <- 0.95
  data.frame(ID = seq_len(n), f_R_init = fR, res_clone = as.integer(has))
}

at_time <- function(d, t) d[which.min(abs(d$time - t)), , drop = FALSE]

# per-patient endpoint table
endpoints <- function(d, t_resp, t_end = max(d$time)) {
  d %>%
    group_by(ID) %>%
    summarise(
      blast_resp = BLAST[which.min(abs(time - t_resp))],
      mrd_resp   = MRD_pct[which.min(abs(time - t_resp))],
      blast_end  = BLAST[which.min(abs(time - t_end))],
      CR         = as.integer(BLAST[which.min(abs(time - t_resp))] < 5),
      MRDneg     = as.integer(MRD_pct[which.min(abs(time - t_resp))] < 0.01),
      relapse    = as.integer(any(BLAST[time > t_resp] > 5) &&
                              BLAST[which.min(abs(time - t_resp))] < 5),
      ANC_nadir  = min(ANC_out), PLT_nadir = min(PLT_out),
      FN         = as.integer(any(FN_flag == 1)),
      CRSmax     = max(CRS_grade), IL6max = max(IL6_out),
      CARTpeak   = max(CART_b_out),
      .groups = "drop"
    )
}

# =============================================================================
# TREATMENT SCENARIOS
# =============================================================================
# Each scenario returns events, parameter overrides, a horizon and the day on
# which the trial assessed response.

all_scenario_defs <- function() list(

  "1. Untreated natural history" = list(
    ev = NULL,
    par = list(blast_init = 85),
    end = 60, t_resp = 29),

  "2. Paediatric SR B-ALL induction (DFCI/COG)" = list(
    ev = ev_vcr(c(0, 7, 14, 21)) + ev_dex(0:27) + ev_asp(c(3, 17)) + ev_itmtx(c(1, 15)),
    par = list(use_VCR = 1, use_DEX = 1, use_ASP = 1, use_MTX = 1,
               blast_init = 85, k_grow = 0.085, f_R_init = 1e-4),
    p_res = 0.03, fR_med = 0.10,
    end = 180, t_resp = 29),

  "3. Paediatric HR B-ALL: induction + HD-MTX consolidation" = list(
    ev = ev_vcr(c(0, 7, 14, 21)) + ev_dex(0:27) + ev_asp(c(3, 17)) + ev_itmtx(c(1, 15)) +
         ev_hdmtx(c(35, 49, 63, 77)) + ev_itmtx(c(35, 49, 63, 77)),
    par = list(use_VCR = 1, use_DEX = 1, use_ASP = 1, use_MTX = 1,
               blast_init = 90, k_grow = 0.11, f_R_init = 1e-3),
    p_res = 0.10, fR_med = 0.10,
    end = 180, t_resp = 29),

  "4. Adult Ph-negative B-ALL induction (CALGB 8811-like)" = list(
    ev = ev_vcr(c(0, 7, 14, 21), bsa = 1.73) + ev_pred(0:20, bsa = 1.73) +
         ev_asp(c(4, 11, 18), bsa = 1.73, ium2 = 2000) + ev_itmtx(c(1, 15)),
    par = list(use_VCR = 1, use_DEX = 1, use_ASP = 1, use_MTX = 1,
               blast_init = 85, k_grow = 0.10, f_R_init = 0.03),
    p_res = 0.30, fR_med = 0.15,
    end = 120, t_resp = 29),

  "5. Ph+ ALL: dasatinib + steroid (GIMEMA LAL1509-like)" = list(
    ev = ev_tki(0:84, mg = 140) + ev_dex(0:41, bsa = 1.73, mgm2 = 10) + ev_itmtx(c(1, 15, 29, 43)),
    par = list(use_TKI = 1, use_DEX = 1, use_MTX = 1, Ph_pos = 1,
               blast_init = 85, k_grow = 0.12, f_R_init = 3e-5),
    p_res = 0.05, fR_med = 0.10,
    end = 180, t_resp = 85),

  "6. Ph+ ALL with T315I: ponatinib (hyper-CVAD + ponatinib-like)" = list(
    ev = ev_tki(0:168, mg = 45) + ev_dex(0:41, bsa = 1.73, mgm2 = 10) + ev_itmtx(c(1, 15, 29, 43)),
    par = c(list(use_TKI = 1, use_DEX = 1, use_MTX = 1, Ph_pos = 1, T315I = 1,
                 blast_init = 85, k_grow = 0.12, f_R_init = 0.02), ponatinib_param),
    end = 180, t_resp = 85),

  "7. R/R B-ALL: blinatumomab (TOWER-like)" = list(
    ev = ev_blin(0, 7, 9) + ev_blin(7, 28, 28) + ev_blin(42, 70, 28),
    par = list(use_BLIN = 1, blast_init = 70, k_grow = 0.09,
               f_R_init = 1e-13, CD19_expr_R = 0, Tcell_fit = 0.75),
    p_res = 0.80, fR_med = 0.02, fR_sd = 2.5,
    end = 180, t_resp = 28),

  "8. R/R B-ALL: inotuzumab ozogamicin (INO-VATE-like)" = list(
    ev = ev_ino(c(0, 7, 14)) + ev_ino(c(28, 35, 42), mgm2 = rep(0.5, 3)),
    par = list(use_INO = 1, blast_init = 70, k_grow = 0.09,
               f_R_init = 1e-13, CD22_expr_R = 0.05),
    p_res = 0.45, fR_med = 0.002, fR_sd = 3.0,
    end = 180, t_resp = 28),

  "9. R/R B-ALL: CD19 CAR-T (ELIANA-like)" = list(
    ev = ev_cart(),
    par = list(use_CART = 1, blast_init = 70, k_grow = 0.09,
               f_R_init = 1e-13, CD19_expr_R = 0, Tcell_fit = 0.9),
    p_res = 0.55, fR_med = 0.004, fR_sd = 2.5,
    end = 365, t_resp = 28),

  "10. CAR-T with CD19-negative escape" = list(
    ev = ev_cart(),
    par = list(use_CART = 1, blast_init = 70, k_grow = 0.09,
               f_R_init = 0.02, CD19_expr_R = 0, Tcell_fit = 0.9),
    end = 365, t_resp = 28),

  "11. Maintenance 6-MP/MTX, TPMT normal" = list(
    ev = ev_mp(0:167) + ev_hdmtx(seq(0, 161, by = 7), gm2 = 0.02, hours = 1),
    par = list(use_MP = 1, use_MTX = 1, blast_init = 0.005, k_grow = 0.05,
               TPMT_mult = 1),
    end = 168, t_resp = 168),

  "12. Maintenance 6-MP/MTX, TPMT poor metaboliser (full dose)" = list(
    ev = ev_mp(0:167) + ev_hdmtx(seq(0, 161, by = 7), gm2 = 0.02, hours = 1),
    par = list(use_MP = 1, use_MTX = 1, blast_init = 0.005, k_grow = 0.05,
               TPMT_mult = 0.05),
    end = 168, t_resp = 168),

  "13. TPMT poor metaboliser at 10 % of the dose (CPIC)" = list(
    ev = ev_mp(0:167, mgm2 = 7.5) + ev_hdmtx(seq(0, 161, by = 7), gm2 = 0.02, hours = 1),
    par = list(use_MP = 1, use_MTX = 1, blast_init = 0.005, k_grow = 0.05,
               TPMT_mult = 0.05),
    end = 168, t_resp = 168),

  "14. CNS-positive ALL: induction with and without IT methotrexate" = list(
    ev = ev_vcr(c(0, 7, 14, 21)) + ev_dex(0:27) + ev_asp(c(3, 17)) +
         ev_itmtx(c(1, 8, 15, 22, 29)),
    par = list(use_VCR = 1, use_DEX = 1, use_ASP = 1, use_MTX = 1,
               blast_init = 85, CNS_init = 20),
    end = 120, t_resp = 29),

  "15. Blinatumomab after CD19-negative relapse (antigen escape)" = list(
    ev = ev_blin(0, 7, 9) + ev_blin(7, 28, 28),
    par = list(use_BLIN = 1, blast_init = 70, k_grow = 0.09,
               f_R_init = 0.9, CD19_expr_R = 0, Tcell_fit = 0.8),
    end = 120, t_resp = 28)
)

run_scenario <- function(name, nid = 1, defs = all_scenario_defs(), seed = 20261210, ...) {
  s <- defs[[name]]
  if (is.null(s)) stop("unknown scenario: ", name)
  idata <- NULL
  if (nid > 1) {
    idata <- all_vpop(nid, p_res = s$p_res %||% 0.05, fR_med = s$fR_med %||% 0.01,
                      fR_sd = s$fR_sd %||% 2.5, seed = seed)
    if (!is.null(s$par$f_R_init)) s$par$f_R_init <- NULL
  }
  d <- all_sim(events = s$ev, par = s$par, end = s$end, nid = nid, idata = idata,
               seed = seed, ...)
  d$Scenario <- name
  attr(d, "t_resp") <- s$t_resp
  d
}

`%||%` <- function(a, b) if (is.null(a)) b else a

all_scenarios <- function(nid = 1, ...) {
  defs <- all_scenario_defs()
  bind_rows(lapply(names(defs), function(n) run_scenario(n, nid = nid, defs = defs, ...)))
}

# =============================================================================
# CALIBRATION
# =============================================================================
# all_validate() compares the model with the PK, pharmacogenetic, trial and
# self-consistency targets collected in all_references.md and writes
# all_calibration.csv.

all_validate <- function(n = 200, file = "all_calibration.csv", quiet = FALSE) {
  mod <- all_model()
  defs <- all_scenario_defs()
  rows <- list()
  add <- function(target, observed, model, source)
    rows[[length(rows) + 1]] <<- data.frame(Target = target, Observed = observed,
                                            Model = model, Source = source)
  f <- function(x, d = 2) formatC(x, format = "f", digits = d)

  ## ---- self-consistency -------------------------------------------------
  d <- all_sim(par = list(blast_init = 1e-9, k_grow = 0), end = 365, delta = 5)
  add("Haematopoiesis with no leukaemia and no drug: ANC drift over 1 year",
      "0 (steady state)", paste0(f(max(abs(d$ANC_out - 3)) / 3 * 100, 3), " %"),
      "model self-consistency")
  add("Haematopoiesis with no leukaemia and no drug: platelet drift over 1 year",
      "0 (steady state)", paste0(f(max(abs(d$PLT_out - 250)) / 250 * 100, 3), " %"),
      "model self-consistency")

  ## ---- PK ---------------------------------------------------------------
  d <- all_sim(ev(amt = 2, cmt = "VCR_c"), list(use_VCR = 1), end = 7, delta = 0.01)
  lam <- (log(d$VCR_ngmL[which.min(abs(d$time - 2))]) -
          log(d$VCR_ngmL[which.min(abs(d$time - 5))])) / 3
  add("Vincristine 2 mg IV: peak plasma (ng/mL)", "20-80", f(max(d$VCR_ngmL), 1), "Crom 1994")
  add("Vincristine: terminal half-life (h)", "24-85", f(log(2) / lam * 24, 1), "Crom 1994; Lopez-Lopez 2016")

  d <- all_sim(ev(amt = 10, cmt = "DEX_g"), list(use_DEX = 1), end = 2, delta = 0.01)
  add("Dexamethasone 10 mg oral: Cmax (ng/mL)", "60-120", f(max(d$DEX_ngmL), 1), "Yang 2008")
  add("Dexamethasone 10 mg oral: Tmax (h)", "1-3", f(d$time[which.max(d$DEX_ngmL)] * 24, 1), "Yang 2008")

  d <- all_sim(ev(amt = 2500, cmt = "ASP_c"), list(use_ASP = 1), end = 28, delta = 0.25)
  add("PEG-asparaginase 2500 IU/m2: peak activity (IU/mL)", "1.0-2.0", f(max(d$ASP_IUmL), 2), "Avramis 2002")
  add("PEG-asparaginase: activity on day 14 (IU/mL)", ">=0.1", f(d$ASP_IUmL[d$time == 14], 2), "Avramis 2002; Rizzari 2013")
  add("Plasma asparagine nadir during asparaginase (uM)", "<1 (undetectable)", f(min(d$ASN_out), 2), "Avramis 2002")
  add("Plasma asparagine without asparaginase (uM)", "40-60", f(d$ASN_out[1], 1), "Avramis 2007")

  d <- all_sim(ev(amt = 5000, cmt = "MTX_c", rate = 5000), list(use_MTX = 1), end = 7, delta = 0.02)
  add("HD-MTX 5 g/m2 over 24 h: end-of-infusion plasma (uM)", "50-100", f(d$MTX_uM[d$time == 1], 1), "Evans 1983")
  add("HD-MTX: plasma at 48 h (uM)", "<1 (leucovorin rescue target)", f(d$MTX_uM[d$time == 2], 2), "Evans 1983")
  add("HD-MTX: peak CSF concentration (uM)", "1-3", f(max(d$MTX_CSF_uM), 2), "Shapiro 1975; Evans 1983")
  d <- all_sim(ev(amt = 12, cmt = "MTX_csf"), list(use_MTX = 1), end = 3, delta = 0.01)
  add("Intrathecal MTX 12 mg: peak CSF concentration (uM)", "100-400", f(max(d$MTX_CSF_uM), 0), "Bleyer 1978")
  add("Intrathecal MTX: CSF concentration at 24 h (uM)", "1-10", f(d$MTX_CSF_uM[d$time == 1], 1), "Bleyer 1978; Ettinger 1982")

  d <- all_sim(ev(amt = 140, cmt = "TKI_g"), list(use_TKI = 1), end = 2, delta = 0.01)
  add("Dasatinib 140 mg: Cmax (ng/mL)", "60-130", f(max(d$TKI_ngmL), 1), "Brave 2008")
  add("Dasatinib 140 mg: Tmax (h)", "0.5-6", f(d$time[which.max(d$TKI_ngmL)] * 24, 1), "Brave 2008")
  d <- all_sim(ev(time = 0:13, amt = 45, cmt = "TKI_g"), c(list(use_TKI = 1), ponatinib_param), end = 14, delta = 0.01)
  add("Ponatinib 45 mg daily: steady-state Cmax (ng/mL)", "50-90", f(max(d$TKI_ngmL[d$time > 10]), 1), "Cortes 2012")
  i1 <- which.min(abs(d$time - 13.2)); i2 <- which.min(abs(d$time - 13.9))
  lam <- (log(d$TKI_ngmL[i1]) - log(d$TKI_ngmL[i2])) / (d$time[i2] - d$time[i1])
  add("Ponatinib: terminal half-life (h)", "~24", f(log(2)/lam*24, 1), "Cortes 2012")

  d <- all_sim(ev(amt = 0.8 * 1.73, cmt = "INO_c"), list(use_INO = 1), end = 28, delta = 0.25)
  add("Inotuzumab 0.8 mg/m2: Cmax (ng/mL)", "200-400", f(max(d$INO_ngmL), 0), "Kantarjian 2016")

  d <- all_sim(ev_blin(0, 28, 28), list(use_BLIN = 1), end = 28, delta = 0.25)
  add("Blinatumomab 28 ug/day: steady-state plasma (pg/mL)", "200-600", f(tail(d$BLIN_pgmL, 1), 0), "Zhu 2016")

  ## ---- thiopurine pharmacogenetics --------------------------------------
  mp <- function(mgm2, tpmt) {
    all_sim(ev_mp(0:120, bsa = 1, mgm2 = mgm2) , list(use_MP = 1, TPMT_mult = tpmt,
            blast_init = 0.005, k_grow = 0.05), end = 121, delta = 1)
  }
  wt <- mp(75, 1); pm <- mp(75, 0.05); pm10 <- mp(7.5, 0.05)
  add("Steady-state TGN on 75 mg/m2/day, TPMT normal (pmol/8e8 RBC)", "150-300",
      f(tail(wt$TGN_out, 1), 0), "Lennard 1990")
  add("TGN in a TPMT poor metaboliser at the same dose (fold)", "~10x",
      paste0(f(tail(pm$TGN_out, 1) / tail(wt$TGN_out, 1), 1), "x"), "Relling 2019 (CPIC)")
  add("TPMT poor metaboliser at full dose: ANC nadir (10^9/L)", "profound (<0.5)",
      f(min(pm$ANC_out), 2), "Relling 2019; Lennard 1990")
  add("TPMT poor metaboliser at 10 % of the dose: TGN vs normal metaboliser at full dose",
      "comparable", paste0(f(tail(pm10$TGN_out, 1) / tail(wt$TGN_out, 1), 2), "x"), "Relling 2019 (CPIC)")
  add("TPMT poor metaboliser at 10 % of the dose: ANC nadir (10^9/L)", ">0.5",
      f(min(pm10$ANC_out), 2), "Relling 2019 (CPIC)")
  add("Maintenance 6-MP/MTX, TPMT normal: ANC (10^9/L)", "0.5-1.5 (dose target)",
      f(median(wt$ANC_out[wt$time > 60]), 2), "Silverman 2010; Relling 2019")

  ## ---- disease natural history ------------------------------------------
  d <- all_sim(par = list(blast_init = 1), end = 120, delta = 1)
  t25 <- d$time[which(d$BLAST > 25)[1]]
  add("Untreated: time from 1 % to 25 % marrow blasts (days)", "weeks (doubling 4-20 d)",
      f(t25, 0), "Rubnitz 2008 natural history")
  d0 <- all_sim(par = list(blast_init = 85), end = 30, delta = 1)
  add("ANC at diagnosis with an 85 % blast infiltrate (10^9/L)", "0.5-1.5 (median ~1)",
      f(d0$ANC_out[1], 2), "Silverman 2010; marrow replacement")
  add("Platelets at diagnosis with an 85 % blast infiltrate (10^9/L)", "30-80 (median ~50)",
      f(d0$PLT_out[1], 0), "Silverman 2010")

  ## ---- trials ------------------------------------------------------------
  tr <- function(i, n_i = n) {
    s <- defs[[i]]
    d <- run_scenario(names(defs)[i], nid = n_i, defs = defs)
    endpoints(d, s$t_resp)
  }
  pc <- function(x) paste0(f(100 * x, 1), " %")

  e <- tr(2)
  add("Paediatric SR B-ALL: CR at the end of induction", "96-99 %", pc(mean(e$CR)), "Silverman 2010 (DFCI); Hunger 2012 (COG)")
  add("Paediatric SR B-ALL: MRD <0.01 % at the end of induction", "75-85 %",
      pc(mean(e$MRDneg)), "Borowitz 2008; Berry 2017")
  add("Paediatric induction: febrile neutropenia", "20-40 %", pc(mean(e$FN)), "Silverman 2010")
  e <- tr(4)
  add("Adult Ph-negative B-ALL: CR after induction", "80-90 %", pc(mean(e$CR)), "Larson 1995 (CALGB 8811)")
  e <- tr(5)
  add("Ph+ ALL, dasatinib + steroid: CR at day 85", "97-100 %", pc(mean(e$CR)), "Foa 2020 (GIMEMA LAL1509)")
  add("Ph+ ALL, dasatinib + steroid: molecular response at day 85", "~19 % complete molecular response",
      pc(mean(e$MRDneg)), "Foa 2020 (GIMEMA LAL1509)")
  e <- tr(7)
  add("R/R B-ALL, blinatumomab: CR/CRh in cycles 1-2", "44 %", pc(mean(e$CR)), "Kantarjian 2017 (TOWER)")
  add("R/R B-ALL, blinatumomab: MRD response among responders", "76 %",
      pc(mean(e$MRDneg[e$CR == 1])), "Kantarjian 2017 (TOWER)")
  add("Blinatumomab: any-grade CRS", "14 %", pc(mean(e$CRSmax >= 1)), "Kantarjian 2017 (TOWER)")
  add("Blinatumomab: grade >=3 CRS", "5 %", pc(mean(e$CRSmax >= 3)), "Kantarjian 2017 (TOWER)")
  e <- tr(8)
  add("R/R B-ALL, inotuzumab: CR/CRi", "81 %", pc(mean(e$CR)), "Kantarjian 2016 (INO-VATE)")
  add("Inotuzumab: MRD negativity among responders", "78 %", pc(mean(e$MRDneg[e$CR == 1])), "Kantarjian 2016 (INO-VATE)")
  e <- tr(9, min(n, 120))
  add("R/R B-ALL, CD19 CAR-T: overall remission rate within 3 months", "81 %", pc(mean(e$CR)), "Maude 2018 (ELIANA)")
  add("CD19 CAR-T: MRD negativity among responders", "100 %", pc(mean(e$MRDneg[e$CR == 1])), "Maude 2018 (ELIANA)")
  add("CD19 CAR-T: any-grade CRS", "77 %", pc(mean(e$CRSmax >= 1)), "Maude 2018 (ELIANA)")
  add("CD19 CAR-T: grade >=3 CRS", "47 %", pc(mean(e$CRSmax >= 3)), "Maude 2018 (ELIANA)")
  add("CD19 CAR-T: relapse within 12 months among responders", "~41 % (12-month RFS 59 %)",
      pc(mean(e$relapse)), "Maude 2018 (ELIANA)")
  d <- run_scenario(names(defs)[9], nid = 1, defs = defs)
  add("CD19 CAR-T: time to peak expansion in blood (days)", "~10",
      f(d$time[which.max(d$CART_b_out)], 1), "Maude 2018; Stein 2019")
  add("CD19 CAR-T: CAR-T still detectable in blood at 6 months",
      "yes (persistence with B-cell aplasia)",
      ifelse(d$CART_b_out[which.min(abs(d$time - 180))] > 0.1, "yes", "no"), "Maude 2018")
  add("CD19 CAR-T: peak IL-6 (pg/mL)", "hundreds to >10,000 in severe CRS",
      f(max(d$IL6_out), 0), "Maude 2018; Teachey 2016")

  d <- run_scenario(names(defs)[10], nid = 1, defs = defs)
  add("CAR-T against a CD19-negative clone: marrow blasts at day 28 (%)",
      "progression (antigen-negative escape)", f(d$BLAST[which.min(abs(d$time - 28))], 1),
      "Sotillo 2015; Maude 2018")
  d <- run_scenario(names(defs)[15], nid = 1, defs = defs)
  add("Blinatumomab after CD19-negative relapse: marrow blasts at day 28 (%)",
      "no response", f(d$BLAST[which.min(abs(d$time - 28))], 1), "Braig 2017")

  d <- run_scenario(names(defs)[14], nid = 1, defs = defs)
  dn <- all_sim(ev_vcr(c(0, 7, 14, 21)) + ev_dex(0:27) + ev_asp(c(3, 17)),
                list(use_VCR = 1, use_DEX = 1, use_ASP = 1, CNS_init = 20), end = 120, delta = 1)
  add("CNS-positive ALL: CNS burden at day 60, with vs without intrathecal MTX",
      "intrathecal therapy clears the sanctuary",
      paste0(f(d$CNS_out[which.min(abs(d$time - 60))], 2), " vs ",
             f(dn$CNS_out[which.min(abs(dn$time - 60))], 2)), "Bleyer 1978; Pui 2009")

  d <- run_scenario(names(defs)[6], nid = 1, defs = defs)
  dd <- all_sim(ev_tki(0:168, mg = 140) + ev_dex(0:41, bsa = 1.73, mgm2 = 10),
                list(use_TKI = 1, use_DEX = 1, Ph_pos = 1, T315I = 1, blast_init = 85,
                     k_grow = 0.12, f_R_init = 0.02), end = 180, delta = 1)
  add("Ph+ ALL with T315I: marrow blasts at day 85, ponatinib vs dasatinib (%)",
      "ponatinib active, dasatinib not",
      paste0(f(d$BLAST[which.min(abs(d$time - 85))], 2), " vs ",
             f(dd$BLAST[which.min(abs(dd$time - 85))], 1)), "Cortes 2012; Jabbour 2015")

  out <- bind_rows(rows)
  if (!is.null(file)) utils::write.csv(out, file, row.names = FALSE)
  if (!quiet) print(out, right = FALSE)
  invisible(out)
}

# =============================================================================
# SCRIPT ENTRY POINT  (not executed when the file is sourced by the Shiny app)
# =============================================================================
if (sys.nframe() == 0) {
  mod <- all_model()
  cat("ALL QSP model v2:", length(mod@cmtL), "compartments,",
      length(as.list(param(mod))), "parameters\n\n")

  defs <- all_scenario_defs()
  cat("--- scenarios (typical patient) ---\n")
  for (nm in names(defs)) {
    d <- run_scenario(nm, nid = 1, defs = defs)
    e <- endpoints(d, defs[[nm]]$t_resp)
    cat(sprintf("%-58s blast@d%-3d %9.3g  end %9.3g  ANC %4.2f  PLT %3.0f  CRS %d\n",
                substr(nm, 1, 58), defs[[nm]]$t_resp, e$blast_resp, e$blast_end,
                e$ANC_nadir, e$PLT_nadir, e$CRSmax))
  }
  cat("\n--- calibration ---\n")
  all_validate(n = 200)
  cat("\nWrote all_calibration.csv\n")
}
