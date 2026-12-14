## =============================================================================
## cgd_mrgsolve_model.R
## Chronic Granulomatous Disease (만성 육아종병) - QSP model, mrgsolve, v1.1
##
## v1.1 (2026-12-14 validation, see cgd_validation_report.md)
## ---------------------------------------------------------
## v1 was a bare mrgsolve spec with R helper code commented out inside the
## $CAPTURE block, so it never compiled ("improper annotation format"), and its
## header said it had never been run.  v1.1 is a sourceable R script:
##
##   source("cgd_mrgsolve_model.R")
##   mod  <- cgd_load()                       # 53-ODE patient model
##   out  <- mod %>% param(f_normal = 0, phi_res = 0) %>%
##           ev(cgd_regimen(mod, tmpsmx = TRUE, itra = TRUE, ifng = TRUE)) %>%
##           mrgsim(end = 365, delta = 1)
##   cgd_ncrit_b(f_normal = 0, phi_res = 0)   # log10 critical inoculum (Layer 2)
##   cgd_rates(f_normal = 0, phi_res = 0)     # infections / patient-year
##
## Layer 2 (the bacterial and fungal infection FOCUS, which yields the critical
## inoculum and hence every infection rate and trial prediction) was Python-only
## in v1.  It is now implemented here as two small mrgsolve models, so the R
## toolchain reproduces the clinical numbers on its own.  cgd_validate.R checks
## R against the Python reference (cgd_python_reference.py) equation by
## equation.
##
## Model fixes in v1.1 (applied identically to cgd_python_reference.py):
##   * Healthy baseline is an exact steady state (constitutive rates derived in
##     $MAIN; G-CSF input and monocyte production normalised; APOP/TRP/KYN start
##     at their healthy values).  v1 drifted: healthy granuloma 0.079, colitis 0.45.
##   * Colitis index bounded on 0-10 (v1 reached 45 with an abscess).
##   * k_gran / k_COL re-solved so untreated X-CGD null at 1 y -> 1.0 / 5.0.
##   * Itraconazole dosed ONCE daily, 100 mg (<50 kg) or 200 mg (Gallin 2003);
##     v1 gave 100 mg every 12 h.
##   * Python patient model: ingested-but-unkilled conidia germinate (as in the
##     fungal focus model and in this file); v1 Python discarded them.
##
## THE ONE IDEA
## CGD is a disease of one number: the electron flux phi through NOX2.  The
## phagosomal chemistry (cgd_kernel.py, Layer 1) is summarised by K(phi), the
## log10 kill of one ingested organism in 60 min, fitted as a Hill curve.
##   s(phi)  = 10^-K(phi)                  survival of one ingested organism
##   s_enc   = f*s(1) + (1-f)*s(r)         f = fraction oxidase-competent,
##                                         r = residual activity of the rest
## Averaged in SURVIVAL space, not log-kill space: an X-linked carrier and a
## hypomorph with the same DHR mean are different patients.
##
## Units: time d; drug amounts mg (IFN-gamma ug); volumes L; concentrations
## mg/L (IFN-gamma ng/mL); cells/uL; cytokines pg/mL; CRP mg/L.
## =============================================================================

suppressPackageStartupMessages({ library(mrgsolve) })

cgd_code <- r"--(
$PROB
Chronic Granulomatous Disease QSP model v1.1 - 53 ODEs (time in days)
Layer 1 (phagosome chemistry) enters only as the Hill parameters K0/Kmax/
phi50/hill.  Layers 2 and 3 are here in full.

$PARAM @annotated
// ---- BEGIN AUTO-SYNC (written by sync_r_params.py) ------------------------
K0      : 0.22185 : log10 kill at phi=0, from the phagosome kernel
Kmax    : 1.30103 : log10 kill at phi=1, from the phagosome kernel
phi50   : 0.54482 : Hill midpoint of K(phi)
hillK   : 2.73506 : Hill coefficient of K(phi)
amp_IL1 : 4.00000 : fold amplification of IL-1b per unit lost oxidase
k_gran  : 0.14370 : granuloma gain (solved: X-CGD null 1 y -> 1.0)
k_COL   : 0.60755 : colitis gain (solved: X-CGD null 1 y -> 5.0 of 10)
// ---- END AUTO-SYNC ---------------------------------------------------------

// ---- patient descriptors ---------------------------------------------------
f_normal : 0.0  : fraction of neutrophils with a fully competent oxidase
phi_res  : 0.0  : residual oxidase activity of the remaining neutrophils
chim_tgt : 0.0  : donor myeloid chimerism target (0-1) after HSCT
vcn_tgt  : 0.0  : gene-corrected myeloid fraction target (0-1)
WT       : 30   : kg
extra_hz : 0.0  : additional per-year hazard (e.g. transplant TRM)
ido_nox  : 0    : 1 = IDO requires NADPH oxidase (Romani 2008; did not replicate)

// ---- granulopoiesis and neutrophil traffic ---------------------------------
tau_prog   : 6.0    : d, marrow mitotic pool transit
tau_res    : 5.0    : d, marrow post-mitotic reserve transit
kout_ANC   : 2.3765 : /d, log(2)/(7 h)
ANC0       : 4000   : cells/uL
GCSF0      : 0.025  : ng/mL
kout_GCSF  : 24.0   : /d
GCSF_EC50  : 0.20   : ng/mL
GCSF_Emax  : 6.0    : -
kcl_GCSF_N : 0.004  : /d per cell/uL, receptor-mediated G-CSF clearance
MONO0      : 400    : cells/uL
kout_MONO  : 1.0    : /d
k_rec      : 40.0   : /d, maximal neutrophil recruitment
Krec       : 50.0   : CFU, half-maximal recruitment
kout_NEUT  : 1.2    : /d
k_rec_mono : 4.0    : /d
kout_MAC   : 0.10   : /d

// ---- bacterial focus --------------------------------------------------------
mu_b       : 4.0    : /d, S. aureus net growth in tissue
Bmax       : 1e10   : CFU
k_up       : 0.03   : /d per cell/uL, phagocytic uptake
k_release  : 0.50   : /d, release when the host phagocyte dies
mu_bi      : 0.10   : /d, replication inside a failed phagosome
Km_up      : 1e7    : CFU, uptake saturation
N_resident : 200    : cells/uL-equivalent, resident phagocytes
k_nec      : 3.0    : /d
Knec       : 1e5    : CFU
kout_nec   : 0.15   : /d

// ---- fungal focus ------------------------------------------------------------
k_germ     : 0.35   : /d, conidium -> hypha
mu_h       : 2.2    : /d, hyphal extension
Hmax       : 1e9    : hyphal units
k_up_c     : 0.25   : /d per cell/uL, macrophage conidial uptake
k_dam_h    : 0.03   : /d per cell/uL, neutrophil hyphal damage
k_GM       : 3e-8   : galactomannan index per hypha per day
kout_GM    : 1.4    : /d

// ---- cytokines ---------------------------------------------------------------
IL1B0 : 2.0 : pg/mL
IL180 : 60  : pg/mL
TNF0  : 5.0 : pg/mL
IL60  : 2.0 : pg/mL
IL170 : 5.0 : pg/mL
IL100 : 4.0 : pg/mL
IFNg0 : 3.0 : pg/mL
CRP0  : 1.0 : mg/L
kout_IL1B : 24 : /d
kout_IL18 : 12 : /d
kout_TNF  : 40 : /d
kout_IL6  : 24 : /d
kout_IL17 : 6  : /d
kout_IL10 : 24 : /d
kout_IFNg : 30 : /d
kout_CRP  : 0.37 : /d
k_CRP_IL6 : 0.185 : mg/L per pg/mL per d
k_IL1_stim : 0.030 : -
k_IL1_apop : 0.60  : -
k_TNF_stim : 0.020 : -
k_IL6_TNF  : 0.35  : -
k_IL6_IL1  : 0.55  : -
k_IL17_IL1 : 0.020 : -
k_IL10_eff : 0.40  : -
k_IFNg_IL18 : 0.010 : -

// ---- resolution failure --------------------------------------------------------
k_apop     : 0.55 : /d
k_effero   : 3.0  : /d at full oxidase competence
effero_min : 0.25 : residual efferocytosis at phi = 0
N_tissue0  : 50   : resident tissue phagocytes turning over everywhere
gut_stim   : 1.0  : constant translocated microbial stimulus (everyone has it)
k_NET      : 0.30 : /d
kout_NET   : 1.0  : /d

// ---- granuloma / colitis --------------------------------------------------------
kout_GRAN     : 0.020 : /d
IL1_gran_EC50 : 30    : pg/mL above baseline
k_fib         : 0.010 : /d
kout_FIB      : 0.0015 : /d
kout_COL      : 0.10  : /d

// ---- tryptophan / kynurenine ------------------------------------------------------
TRP0 : 55 : uM
kin_TRP : 55 : uM/d
kout_TRP : 1.0 : /d
k_IDO : 0.35 : /d
IDO_IFNg_EC50 : 20 : pg/mL
kout_KYN : 3.0 : /d

// ---- pharmacokinetics.  amounts mg, volumes L, so concentrations mg/L. -------------
// Interferon gamma-1b alone is ug and L, so its concentration is ug/L = ng/mL.
TMP_F : 0.90 : -
TMP_ka : 12 : /d
TMP_Vc : 30 : L
TMP_Vp : 18 : L
TMP_Q  : 30 : L/d
TMP_CL : 82 : L/d
TMP_fu : 0.55 : -
SMX_F : 0.85 : -
SMX_ka : 10 : /d
SMX_V : 6.3 : L
SMX_CL : 10.5 : L/d
ITZ_F : 0.55 : -
ITZ_ka : 4 : /d
ITZ_Vc : 120 : L
ITZ_Vp : 250 : L
ITZ_Q : 150 : L/d
ITZ_CL : 220 : L/d
OHITZ_fm : 0.75 : -
OHITZ_V : 300 : L
OHITZ_CL : 150 : L/d
VOR_F : 0.95 : -
VOR_ka : 12 : /d
VOR_V : 138 : L
VOR_Vmax : 1400 : mg/d
VOR_Km : 3.0 : mg/L
IFN_F : 0.90 : -
IFN_ka : 6.0 : /d
IFN_V : 30 : L
IFN_CL : 100 : L/d
PRED_F : 0.85 : -
PRED_ka : 20 : /d
PRED_V : 18 : L
PRED_CL : 100 : L/d
PRED_fu : 0.25 : -
ANA_F : 0.95 : -
ANA_ka : 6.0 : /d
ANA_V : 18 : L
ANA_CL : 60 : L/d

// ---- pharmacodynamics ---------------------------------------------------------------
TMP_Emax : 6.0 : /d
TMP_EC50 : 0.50 : mg/L free trimethoprim
ITZ_Emax : 2.4 : /d
ITZ_EC50 : 0.25 : mg/L
VOR_Emax : 3.4 : /d
VOR_EC50 : 0.50 : mg/L
IFN_Emax_nonox : 1.9 : fold boost of the OXIDASE-INDEPENDENT arm
IFN_EC50 : 0.30 : ng/mL
IFN_Emax_rec : 0.7 : -
PRED_Emax_cyt : 0.85 : -
PRED_EC50 : 12 : ng/mL free prednisolone
PRED_Emax_mig : 0.45 : -
ANA_Imax : 0.92 : -
ANA_IC50 : 250 : ng/mL

// ---- engraftment and mortality -------------------------------------------------------
k_engraft : 0.12 : /d
k_vcn_loss : 0.0011 : /d
k_h_bact : 2e-5 : /d per log10 CFU above 4
k_h_fung : 1e-4 : /d per log10 hyphae above 3
h_base : 0.0008 : /yr
kout_ALT : 0.35 : /d
ALT0 : 25 : U/L

$CMT @annotated
PROG    : marrow mitotic pool (cells/uL/d equivalent)
RES     : marrow post-mitotic reserve
ANC     : blood neutrophils (cells/uL)
GCSF    : G-CSF (ng/mL)
MONO    : blood monocytes (cells/uL)
NEUT_T  : neutrophils at the focus
MAC     : lesion macrophages
EPI     : epithelioid / giant cells
BACT    : extracellular bacteria at the focus (CFU)
BACTi   : bacteria sheltering inside failed phagocytes (CFU)
NEC     : necrotic / walled-off tissue
CONID   : Aspergillus conidia
HYPH    : Aspergillus hyphae
GM      : galactomannan index
IL1B    : IL-1 beta (pg/mL)
IL18    : IL-18 (pg/mL)
TNF     : TNF-alpha (pg/mL)
IL6     : IL-6 (pg/mL)
IL17    : IL-17 (pg/mL)
IL10    : IL-10 (pg/mL)
IFNg    : endogenous IFN-gamma (pg/mL)
CRP     : C-reactive protein (mg/L)
APOP    : uncleared apoptotic neutrophils
NET     : NET material
GRAN    : granuloma burden
FIB     : fibrosis / stricture index
COL     : colitis activity index (0-10)
TRP     : tryptophan (uM)
KYN     : kynurenine (uM)
TMP_g   : trimethoprim gut (mg)
TMP_c   : trimethoprim central (mg)
TMP_p   : trimethoprim peripheral (mg)
SMX_g   : sulfamethoxazole gut (mg)
SMX_c   : sulfamethoxazole central (mg)
ITZ_g   : itraconazole gut (mg)
ITZ_c   : itraconazole central (mg)
ITZ_p   : itraconazole peripheral (mg)
OHITZ   : hydroxy-itraconazole (mg)
VOR_g   : voriconazole gut (mg)
VOR_c   : voriconazole central (mg)
IFN_sc  : interferon gamma-1b SC depot (ug)
IFN_c   : interferon gamma-1b central (ug)
PRED_g  : prednisolone gut (mg)
PRED_c  : prednisolone central (mg)
ANA_sc  : anakinra SC depot (mg)
ANA_c   : anakinra central (mg)
CHIM    : donor myeloid chimerism (0-1)
VCN     : gene-corrected myeloid fraction (0-1)
CUMBACT : cumulative bacterial burden-days
CUMFUNG : cumulative fungal burden-days
SURV    : survival probability
STEROID : cumulative prednisolone exposure (mg.d)
ALT     : alanine aminotransferase (U/L)

$GLOBAL
#define SAT(x, k) ((x) / ((x) + (k)))
// Below one organism there is nothing left to divide.  Without this factor an
// integrator round-off of 1e-30 grows to 1e10 CFU over a year at mu_b = 4/d,
// and the model reports an abscess in a patient who was never inoculated.
#define ALIVE(x) ((x) / ((x) + 1.0))
#define POS(x) ((x) > 0.0 ? (x) : 0.0)

$MAIN
double rel0 = 1.0 + GCSF_Emax * GCSF0 / (GCSF_EC50 + GCSF0);
double prod0 = ANC0 * kout_ANC;

// v1.1: constitutive production rates are DERIVED so that the healthy,
// uninfected, untreated person is an exact steady state at the stated
// baselines (v1 added the healthy drive on top of the baseline, so a healthy
// control drifted to IL-1b 2.35, granuloma 0.079 and colitis 0.45).
double APOP_h = k_apop * N_tissue0 / k_effero;
double b_IL1B = IL1B0 * kout_IL1B - (k_IL1_stim * gut_stim * 100.0 + k_IL1_apop * APOP_h);
double b_IL18 = IL180 * kout_IL18 - k_IL1_stim * gut_stim * 120.0;
double b_TNF  = TNF0 * kout_TNF - k_TNF_stim * gut_stim * 100.0;
double b_IL6  = IL60 * kout_IL6 - (k_IL6_TNF * TNF0 + k_IL6_IL1 * IL1B0);
double b_IL17 = IL170 * kout_IL17 - k_IL17_IL1 * IL1B0 * 100.0;
double b_IL10 = IL100 * kout_IL10 - k_IL10_eff * k_effero * APOP_h;
double b_IFNg = IFNg0 * kout_IFNg - k_IFNg_IL18 * IL180 * 10.0;
double kinG   = GCSF0 * (kout_GCSF + kcl_GCSF_N * ANC0) / (1.0 + 3.0 * SAT(IL1B0 + TNF0, 40.0));
double MONOn  = 1.0 + 1.5 * SAT(IL60, 50.0);
double ido_h  = k_IDO * SAT(IFNg0, IDO_IFNg_EC50);
double TRP_h  = kin_TRP / (kout_TRP + ido_h);

PROG_0 = prod0 * tau_prog;
RES_0  = prod0 * tau_res;
ANC_0  = ANC0;
GCSF_0 = GCSF0;
MONO_0 = MONO0;
IL1B_0 = IL1B0;
IL18_0 = IL180;
TNF_0  = TNF0;
IL6_0  = IL60;
IL17_0 = IL170;
IL10_0 = IL100;
IFNg_0 = IFNg0;
CRP_0  = CRP0;
TRP_0  = TRP_h;
KYN_0  = ido_h * TRP_h / kout_KYN;
APOP_0 = APOP_h;
SURV_0 = 1.0;
ALT_0  = ALT0;

$ODE
// ---------------------------------------------------------------- drug levels
double CTMP  = POS(TMP_c) / TMP_Vc;
double CTMPf = CTMP * TMP_fu;
double CTMPp = POS(TMP_p) / TMP_Vp;
double CSMX  = POS(SMX_c) / SMX_V;
double CITZ  = POS(ITZ_c) / ITZ_Vc;
double CITZp = POS(ITZ_p) / ITZ_Vp;
double COHI  = POS(OHITZ) / OHITZ_V;
double CVOR  = POS(VOR_c) / VOR_V;
double CIFN  = POS(IFN_c) / IFN_V;                       // ng/mL
double CPREDf = POS(PRED_c) / PRED_V * 1000.0 * PRED_fu; // ng/mL free
double CANA  = POS(ANA_c) / ANA_V * 1000.0;              // ng/mL

double E_TMP  = TMP_Emax * CTMPf / (TMP_EC50 + CTMPf);
double azol   = CITZ + 0.6 * COHI;
double E_AZOL = ITZ_Emax * azol / (ITZ_EC50 + azol)
              + VOR_Emax * CVOR / (VOR_EC50 + CVOR);
double E_IFNn = 1.0 + IFN_Emax_nonox * CIFN / (IFN_EC50 + CIFN);
double E_IFNr = 1.0 + IFN_Emax_rec   * CIFN / (IFN_EC50 + CIFN);
double I_PRED = PRED_Emax_cyt * CPREDf / (PRED_EC50 + CPREDf);
double I_PMIG = PRED_Emax_mig * CPREDf / (PRED_EC50 + CPREDf);
double I_ANA  = ANA_Imax * CANA / (ANA_IC50 + CANA);

// ------------------------------------------------- the oxidase state of the marrow
// Three sources of oxidase-competent neutrophils, and as far as the phagosome
// is concerned they are the same variable: what you were born with, what a
// donor gave you, and what a vector put back.
double f_norm = f_normal + POS(CHIM) + POS(VCN);
if (f_norm > 1.0) f_norm = 1.0;

// K(phi) from the phagosome kernel, and the interferon boost.  K0 is by
// construction the whole NON-OXIDATIVE log-kill (at phi = 0 no HOCl exists),
// so boosting that arm by E_IFNn adds (E_IFNn - 1) * K0 log to EVERY cell,
// competent or not.  Additive, and identical in both subpopulations: that is
// precisely the claim the 1991 interferon trial forces, since it found no
// reproducible restoration of superoxide.
double extra = (E_IFNn - 1.0) * K0;
double K_one = K0 + (Kmax - K0) * pow(1.0, hillK)
             / (pow(phi50, hillK) + pow(1.0, hillK));
double pr    = POS(phi_res);
double K_res = K0 + (Kmax - K0) * pow(pr, hillK)
             / (pow(phi50, hillK) + pow(pr, hillK) + 1e-30);
double s1 = pow(10.0, -(K_one + extra));
double sr = pow(10.0, -(K_res + extra));

// THE MIXTURE.  Averaged in SURVIVAL space, never in log-kill space.
double s_enc = f_norm * s1 + (1.0 - f_norm) * sr;
if (s_enc < 1e-12) s_enc = 1e-12;
if (s_enc > 1.0)   s_enc = 1.0;

// phi_eff is the population MEAN, and it is used only by the arms that
// genuinely answer to a mean — efferocytosis and inflammasome restraint —
// as opposed to killing, which answers to the distribution.
double phi_eff = f_norm + (1.0 - f_norm) * pr;

// ----------------------------------------------------------- granulopoiesis
double relx = 1.0 + GCSF_Emax * POS(GCSF) / (GCSF_EC50 + POS(GCSF));
double rel0b = 1.0 + GCSF_Emax * GCSF0 / (GCSF_EC50 + GCSF0);
double burden = POS(BACT) + POS(BACTi) + POS(HYPH);
double recruit = k_rec * E_IFNr * (1.0 - I_PMIG) * SAT(burden, Krec)
               * POS(ANC) / ANC0 * 20.0;

dxdt_PROG = ANC0 * kout_ANC - PROG / tau_prog;
dxdt_RES  = PROG / tau_prog - RES / tau_res * relx / rel0b;
dxdt_ANC  = RES / tau_res * relx / rel0b - kout_ANC * ANC - recruit;
dxdt_GCSF = kinG * (1.0 + 3.0 * SAT(POS(IL1B) + POS(TNF), 40.0))
          - kout_GCSF * GCSF - kcl_GCSF_N * GCSF * POS(ANC);
dxdt_MONO = MONO0 * kout_MONO * (1.0 + 1.5 * SAT(POS(IL6), 50.0)) / MONOn
          - kout_MONO * MONO;

// --------------------------------------------------------------- the focus
double pen = 1.0 / (1.0 + POS(NEC));
double NT  = (POS(NEUT_T) + N_resident) * pen;
double uptake = k_up * NT * POS(BACT) / (1.0 + POS(BACT) / Km_up);

dxdt_BACT  = mu_b * POS(BACT) * ALIVE(POS(BACT)) * (1.0 - POS(BACT) / Bmax)
           - uptake + k_release * POS(BACTi) - E_TMP * pen * POS(BACT);
dxdt_BACTi = uptake * s_enc + mu_bi * POS(BACTi) * ALIVE(POS(BACTi))
           - k_release * POS(BACTi);
dxdt_NEC   = k_nec * SAT(burden, Knec) - kout_nec * NEC;

// Conidia are ingestible and see s_enc directly; hyphae are far too large to
// swallow and can only be attacked from outside.  That asymmetry, and not any
// fitted constant, is why Aspergillus is the leading cause of death in CGD.
double hyph_comp = (f_norm + (1.0 - f_norm) * (0.10 + 0.90 * pr)) * E_IFNn;
double ingest = k_up_c * POS(MAC) * pen;
dxdt_CONID = -(ingest + k_germ) * POS(CONID);
dxdt_HYPH  = (ingest * s_enc + k_germ) * POS(CONID)
           + mu_h * POS(HYPH) * ALIVE(POS(HYPH)) * (1.0 - POS(HYPH) / Hmax)
           - k_dam_h * NT * POS(HYPH) * hyph_comp - E_AZOL * pen * POS(HYPH);
dxdt_GM    = k_GM * POS(HYPH) - kout_GM * GM;

dxdt_NEUT_T = recruit - kout_NEUT * NEUT_T;
dxdt_MAC = k_rec_mono * SAT(POS(CONID) + POS(HYPH) + POS(BACT), Krec)
         * POS(MONO) / MONO0 * 20.0 - kout_MAC * MAC;

// ---------------------------------------------- efferocytosis: the resolution defect
// Phosphatidylserine externalisation on the dying neutrophil is itself an
// oxidation event, so the CGD neutrophil dies without being recognised.  The
// uncleared corpse is BOTH an IL-1beta stimulus AND the missing source of the
// IL-10 that would have switched the lesion off.
double eff = effero_min + (1.0 - effero_min) * phi_eff;
dxdt_APOP = k_apop * (POS(NEUT_T) + POS(MAC) + N_tissue0) - k_effero * eff * POS(APOP);
dxdt_NET  = k_NET * POS(NEUT_T) * (0.25 + 0.75 * phi_eff) - kout_NET * NET;

// ------------------------------------------------------------------ cytokines
double amp = 1.0 + amp_IL1 * (1.0 - phi_eff);
double stim = log10(1.0 + burden + POS(CONID)) + gut_stim;
dxdt_IL1B = b_IL1B
          + amp * (k_IL1_stim * stim * 100.0 + k_IL1_apop * POS(APOP)) * (1.0 - I_PRED)
          - kout_IL1B * IL1B;
dxdt_IL18 = b_IL18
          + amp * k_IL1_stim * stim * 120.0 * (1.0 - I_PRED) - kout_IL18 * IL18;
dxdt_TNF  = b_TNF + k_TNF_stim * stim * 100.0 * (1.0 - I_PRED)
          - kout_TNF * TNF;
double IL1free = POS(IL1B) * (1.0 - I_ANA);
dxdt_IL6  = b_IL6
          + (k_IL6_TNF * POS(TNF) + k_IL6_IL1 * IL1free) * (1.0 - I_PRED)
          - kout_IL6 * IL6;
dxdt_IL17 = b_IL17 + k_IL17_IL1 * IL1free * 100.0 * (1.0 - I_PRED)
          - kout_IL17 * IL17;
dxdt_IL10 = b_IL10 + k_IL10_eff * k_effero * eff * POS(APOP)
          - kout_IL10 * IL10;
dxdt_IFNg = b_IFNg + k_IFNg_IL18 * POS(IL18) * 10.0 - kout_IFNg * IFNg;
dxdt_CRP  = k_CRP_IL6 * POS(IL6) - kout_CRP * CRP;

// ------------------------------------------------------- granuloma and colitis
// These answer to the INCREMENT above the healthy baseline, not to the absolute
// level.  Driving them from the absolute level gives a healthy control a
// granuloma, which an earlier draft duly reported.
double dIL1 = POS(IL1free - IL1B0);
double dIL17x = POS(POS(IL17) - IL170);
dxdt_EPI  = 0.35 * SAT(dIL1 + dIL17x, 60.0) * POS(MAC) - 0.02 * EPI;
dxdt_GRAN = k_gran * SAT(dIL1, IL1_gran_EC50) * (1.0 + 0.01 * POS(EPI))
          - kout_GRAN * GRAN * (1.0 + 2.0 * I_PRED + 2.0 * I_ANA);
dxdt_FIB  = k_fib * POS(GRAN) - kout_FIB * FIB;
// v1.1: the colitis index is bounded on its 0-10 scale (v1 reached 45).
dxdt_COL  = k_COL * (SAT(dIL1, 25.0) * 10.0 + 0.02 * POS(GRAN)) * POS(1.0 - COL / 10.0)
          - kout_COL * COL * (1.0 + 3.0 * I_PRED + 3.5 * I_ANA);

// ------------------------------------------------ tryptophan (switchable arm)
double ido = k_IDO * SAT(POS(IFNg), IDO_IFNg_EC50) * (ido_nox > 0.5 ? phi_eff : 1.0);
dxdt_TRP = kin_TRP - kout_TRP * TRP - ido * POS(TRP);
dxdt_KYN = ido * POS(TRP) - kout_KYN * KYN;

// -------------------------------------------------------------------------- PK
dxdt_TMP_g = -TMP_ka * TMP_g;
dxdt_TMP_c = TMP_F * TMP_ka * TMP_g - TMP_CL * CTMP - TMP_Q * (CTMP - CTMPp);
dxdt_TMP_p = TMP_Q * (CTMP - CTMPp);
dxdt_SMX_g = -SMX_ka * SMX_g;
dxdt_SMX_c = SMX_F * SMX_ka * SMX_g - SMX_CL * CSMX;
dxdt_ITZ_g = -ITZ_ka * ITZ_g;
dxdt_ITZ_c = ITZ_F * ITZ_ka * ITZ_g - ITZ_CL * CITZ - ITZ_Q * (CITZ - CITZp);
dxdt_ITZ_p = ITZ_Q * (CITZ - CITZp);
dxdt_OHITZ = OHITZ_fm * ITZ_CL * CITZ - OHITZ_CL * COHI;
dxdt_VOR_g = -VOR_ka * VOR_g;
dxdt_VOR_c = VOR_F * VOR_ka * VOR_g - VOR_Vmax * CVOR / (VOR_Km + CVOR);
dxdt_IFN_sc = -IFN_ka * IFN_sc;
dxdt_IFN_c  = IFN_F * IFN_ka * IFN_sc - IFN_CL * CIFN;
dxdt_PRED_g = -PRED_ka * PRED_g;
dxdt_PRED_c = PRED_F * PRED_ka * PRED_g - PRED_CL * POS(PRED_c) / PRED_V;
dxdt_ANA_sc = -ANA_ka * ANA_sc;
dxdt_ANA_c  = ANA_F * ANA_ka * ANA_sc - ANA_CL * POS(ANA_c) / ANA_V;

// ------------------------------------------------------ corrected myelopoiesis
dxdt_CHIM = k_engraft * (chim_tgt - CHIM);
dxdt_VCN  = k_engraft * (vcn_tgt - VCN) - k_vcn_loss * VCN;

// -------------------------------------------------------------------- outcomes
double lb = log10(1.0 + POS(BACT) + POS(BACTi));
double lh = log10(1.0 + POS(HYPH));
double haz = h_base / 365.0 + k_h_bact * POS(lb - 4.0) + k_h_fung * POS(lh - 3.0)
           + 0.00002 * POS(FIB) + extra_hz / 365.0;
dxdt_CUMBACT = POS(lb - 4.0);
dxdt_CUMFUNG = POS(lh - 3.0);
dxdt_SURV    = -haz * SURV;
dxdt_STEROID = POS(PRED_c);
double tox = 0.30 * (CITZ + COHI) + 0.25 * CVOR + 0.002 * (CTMP + CSMX);
dxdt_ALT = kout_ALT * ALT0 * (1.0 + tox) - kout_ALT * ALT;

$TABLE
double DHRmean = f_normal + POS(CHIM) + POS(VCN)
               + (1.0 - (f_normal + POS(CHIM) + POS(VCN))) * POS(phi_res);
if (DHRmean > 1.0) DHRmean = 1.0;
double logB = log10(1.0 + POS(BACT) + POS(BACTi));
double logH = log10(1.0 + POS(HYPH));
double CTMPo = POS(TMP_c) / TMP_Vc;
double CITZo = POS(ITZ_c) / ITZ_Vc;
double COHIo = POS(OHITZ) / OHITZ_V;
double CVORo = POS(VOR_c) / VOR_V;
double CIFNo = POS(IFN_c) / IFN_V;
double CANAo = POS(ANA_c) / ANA_V * 1000.0;
double CPREDo = POS(PRED_c) / PRED_V * 1000.0;

$CAPTURE @annotated
DHRmean : DHR-123 mean, i.e. the single number the flow lab reports
logB    : log10 total bacterial burden at the focus
logH    : log10 hyphal burden
CTMPo   : trimethoprim (mg/L)
CITZo   : itraconazole (mg/L)
COHIo   : hydroxy-itraconazole (mg/L)
CVORo   : voriconazole (mg/L)
CIFNo   : interferon gamma-1b (ng/mL)
CANAo   : anakinra (ng/mL)
CPREDo  : prednisolone (ng/mL)
)--"

## -----------------------------------------------------------------------------
## Layer 2: one bacterial focus (B, Bi, N, NEC) - mirror of focus_rhs()
## -----------------------------------------------------------------------------
cgd_focus_code <- r"--(
$PARAM s_enc = 0.6, drug = 0, rec_gain = 1, ANCr = 1,
       mu_b = 4.0, Bmax = 1e10, k_up = 0.03, Km_up = 1e7, k_release = 0.5,
       mu_bi = 0.10, N_resident = 200, k_rec = 40, Krec = 50, kout_NEUT = 1.2,
       k_nec = 3.0, Knec = 1e5, kout_nec = 0.15
$CMT B Bi N NEC
$GLOBAL
#define POS(x) ((x) > 0.0 ? (x) : 0.0)
$ODE
double b = POS(B);
double bi = POS(Bi);
double nec = POS(NEC);
double pen = 1.0 / (1.0 + nec);
double NT = (POS(N) + N_resident) * pen;
double upt = k_up * NT * b / (1.0 + b / Km_up);
dxdt_B   = mu_b * b * (b / (b + 1.0)) * (1.0 - b / Bmax) - upt + k_release * bi - drug * pen * b;
dxdt_Bi  = upt * s_enc + mu_bi * bi * (bi / (bi + 1.0)) - k_release * bi;
dxdt_N   = k_rec * rec_gain * (b + bi) / (b + bi + Krec) * ANCr * 20.0 - kout_NEUT * N;
dxdt_NEC = k_nec * (b + bi) / (b + bi + Knec) - kout_nec * NEC;
$TABLE
double tot = B + Bi;
$CAPTURE tot
)--"

## Layer 2: one fungal focus (C, H, N, M, NEC) - mirror of fungal_focus_rhs()
cgd_ffocus_code <- r"--(
$PARAM s_conid = 0.6, hyph = 0.1, drug = 0, rec_gain = 1, ANCr = 1, MONOr = 1,
       k_germ = 0.35, mu_h = 2.2, Hmax = 1e9, k_up_c = 0.25, k_dam_h = 0.03,
       N_resident = 200, k_rec = 40, Krec = 50, kout_NEUT = 1.2,
       k_rec_mono = 4.0, kout_MAC = 0.10, k_nec = 3.0, Knec = 1e5, kout_nec = 0.15
$CMT C H N M NEC
$GLOBAL
#define POS(x) ((x) > 0.0 ? (x) : 0.0)
$ODE
double c = POS(C);
double h = POS(H);
double m = POS(M);
double pen = 1.0 / (1.0 + POS(NEC));
double NT = (POS(N) + N_resident) * pen;
double ing = k_up_c * m * pen;
dxdt_C = -(ing + k_germ) * c;
dxdt_H = (ing * s_conid + k_germ) * c + mu_h * h * (h / (h + 1.0)) * (1.0 - h / Hmax)
         - k_dam_h * NT * h * hyph - drug * pen * h;
dxdt_N = k_rec * rec_gain * (h + c) / (h + c + Krec) * ANCr * 20.0 - kout_NEUT * N;
dxdt_M = k_rec_mono * (c + h) / (c + h + Krec) * MONOr * 20.0 - kout_MAC * m;
dxdt_NEC = k_nec * h / (h + Knec) - kout_nec * NEC;
)--"

## -----------------------------------------------------------------------------
## Loaders (compiled once per session and cached)
## -----------------------------------------------------------------------------
.cgd_env <- new.env()
cgd_load <- function() {
  if (is.null(.cgd_env$mod)) .cgd_env$mod <- mcode_cache("cgd_patient_v11", cgd_code, quiet = TRUE)
  .cgd_env$mod
}
cgd_load_focus <- function() {
  if (is.null(.cgd_env$foc)) {
    .cgd_env$foc  <- mcode_cache("cgd_focus_v11", cgd_focus_code, quiet = TRUE)
    .cgd_env$ffoc <- mcode_cache("cgd_ffocus_v11", cgd_ffocus_code, quiet = TRUE)
  }
  list(b = .cgd_env$foc, f = .cgd_env$ffoc)
}

## -----------------------------------------------------------------------------
## Genotypes: every one of them is a way of writing (f_normal, phi_res)
## Rows 4 and 8 have the SAME DHR mean (0.20) and are different patients.
## -----------------------------------------------------------------------------
CGD_GENOTYPES <- data.frame(
  name     = c("healthy", "X-CGD null", "X-CGD hypomorph 5%", "X-CGD hypomorph 20%",
               "p47phox AR", "p67phox AR", "X-CGD carrier 50%", "X-CGD carrier 20%",
               "X-CGD carrier 5%"),
  f_normal = c(1.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.50, 0.20, 0.05),
  phi_res  = c(1.00, 0.00, 0.05, 0.20, 0.12, 0.03, 0.00, 0.00, 0.00),
  stringsAsFactors = FALSE)

## Dosing events (data.frame -> ev).  Doses: TMP-SMX 5/25 mg/kg/d split q12h;
## itraconazole 100 mg (<50 kg) or 200 mg ONCE daily (Gallin 2003);
## voriconazole 9 mg/kg q12h; IFN-gamma-1b 50 ug/m2 SC Mon/Wed/Fri;
## prednisolone pred_dose mg/kg/d; anakinra 2 mg/kg/d SC.
cgd_regimen <- function(mod, days = 365, wt = 30, bsa = 1.1,
                        tmpsmx = FALSE, itra = FALSE, vori = FALSE, ifng = FALSE,
                        pred = FALSE, pred_dose = 1.0, anakinra = FALSE) {
  cm <- names(init(mod))
  rows <- list()
  add <- function(cmt, amt, times) rows[[length(rows) + 1]] <<-
    data.frame(time = times, cmt = match(cmt, cm), amt = amt, evid = 1)
  q12 <- seq(0, days - 0.5, by = 0.5); q24 <- seq(0, days - 1, by = 1)
  if (tmpsmx) { add("TMP_g", 5 * wt / 2, q12); add("SMX_g", 25 * wt / 2, q12) }
  if (itra)   add("ITZ_g", if (wt < 50) 100 else 200, q24)
  if (vori)   add("VOR_g", 9 * wt, q12)
  if (ifng) { tt <- sort(c(outer(c(0, 2, 4), 7 * (0:floor(days / 7)), "+")))
              add("IFN_sc", 50 * bsa, tt[tt <= days]) }
  if (pred)     add("PRED_g", pred_dose * wt, q24)
  if (anakinra) add("ANA_sc", 2 * wt, q24)
  if (!length(rows)) return(NULL)
  df <- do.call(rbind, rows); df <- df[order(df$time), ]
  as.ev(df)
}

## Run one patient: genotype or (f, r), regimen list, optional seeds
cgd_run <- function(f_normal = 0, phi_res = 0, days = 365, regimen = list(),
                    seed_bact = 0, seed_conid = 0, chim_tgt = 0, vcn_tgt = 0,
                    extra_hz = 0, delta = 1, ...) {
  mod <- cgd_load()
  mod <- param(mod, f_normal = f_normal, phi_res = phi_res, chim_tgt = chim_tgt,
               vcn_tgt = vcn_tgt, extra_hz = extra_hz, ...)
  mod <- init(mod, BACT = seed_bact, CONID = seed_conid)
  e <- do.call(cgd_regimen, c(list(mod = mod, days = days), regimen))
  out <- if (is.null(e)) mrgsim(mod, end = days, delta = delta)
         else mrgsim(mod, events = e, end = days, delta = delta)
  as.data.frame(out)
}

## -----------------------------------------------------------------------------
## Layer 2 helpers: kill curve, survival mixture, critical inoculum, rates
## -----------------------------------------------------------------------------
cgd_K <- function(phi, p = param(cgd_load())) {
  p <- as.list(p)
  p$K0 + (p$Kmax - p$K0) * phi^p$hillK / (p$phi50^p$hillK + phi^p$hillK)
}
cgd_s_enc <- function(f_normal, phi_res, nonox = 1) {
  p <- as.list(param(cgd_load())); extra <- (max(nonox, 0) - 1) * p$K0
  s1 <- min(max(10^-(cgd_K(1, p) + extra), 1e-12), 1)
  sr <- min(max(10^-(cgd_K(phi_res, p) + extra), 1e-12), 1)
  min(max(f_normal * s1 + (1 - f_normal) * sr, 1e-12), 1)
}
cgd_dhr <- function(f_normal, phi_res) f_normal + (1 - f_normal) * phi_res

.serious_B <- 1e7; .serious_H <- 1e6
.bisect <- function(cleared, lo = 1, hi = 1e9) {
  if (cleared(hi)) return(Inf)
  if (!cleared(lo)) return(-Inf)
  a <- log10(lo); b <- log10(hi)
  for (i in 1:40) { m <- (a + b) / 2; if (cleared(10^m)) a <- m else b <- m; if (b - a < 1e-3) break }
  (a + b) / 2
}
cgd_ncrit_b <- function(f_normal, phi_res, drug = 0, nonox = 1, rec_gain = 1, days = 45) {
  foc <- param(cgd_load_focus()$b, s_enc = cgd_s_enc(f_normal, phi_res, nonox),
               drug = drug, rec_gain = rec_gain)
  cleared <- function(N0) {
    o <- mrgsim(init(foc, B = N0, Bi = 0, N = 0, NEC = 0), end = days, delta = days / 180,
                rtol = 1e-7, atol = 1e-6, maxsteps = 1e6)
    max(o$tot) < .serious_B
  }
  .bisect(cleared)
}
cgd_ncrit_f <- function(f_normal, phi_res, drug = 0, nonox = 1, rec_gain = 1, days = 45) {
  hy <- (f_normal + (1 - f_normal) * (0.10 + 0.90 * phi_res)) * nonox
  foc <- param(cgd_load_focus()$f, s_conid = cgd_s_enc(f_normal, phi_res, nonox),
               hyph = hy, drug = drug, rec_gain = rec_gain)
  cleared <- function(N0) {
    o <- mrgsim(init(foc, C = N0, H = 0, N = 0, M = 20, NEC = 0), end = days,
                delta = days / 180, rtol = 1e-7, atol = 1e-6, maxsteps = 1e6)
    max(o$H) < .serious_H
  }
  .bisect(cleared)
}
cgd_rate <- function(logNcrit, lam, muN, sdn = 1) {
  if (!is.finite(logNcrit)) return(if (logNcrit > 0) 0 else lam)
  lam * pnorm((logNcrit - muN) / sdn, lower.tail = FALSE)
}
## Exposure calibration: two targets (untreated X-CGD null, healthy) per arm
cgd_calibrate_exposure <- function(nc_cgd, nc_hlt, rate_cgd, rate_hlt, sdn = 1) {
  lamf <- function(mu) rate_cgd / pnorm((nc_cgd - mu) / sdn, lower.tail = FALSE)
  mu <- uniroot(function(mu) lamf(mu) * pnorm((nc_hlt - mu) / sdn, lower.tail = FALSE) - rate_hlt,
                c(-2, nc_hlt - 0.1), tol = 1e-10)$root
  c(lambda = lamf(mu), muN = mu)
}
