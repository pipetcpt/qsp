# =============================================================================
# Crohn's Disease (CD) — QSP model, v2 mrgsolve specification
#
# This file holds ONLY the model code string, so that the simulation script
# (cd_mrgsolve_model.R), the Shiny app (cd_shiny_app.R) and the validation
# battery (cd_validation_check.R) all build the SAME model.  v1 kept three
# divergent copies of the equations, none of which compiled.
#
# -----------------------------------------------------------------------------
# Structure — 30 ODE states
#
#   Drug PK (15)   IFX central/peripheral + anti-infliximab antibody (ATI),
#                  ADA depot/central, UST depot/central/peripheral,
#                  VDZ central, AZA depot -> 6-TGN (RBC),
#                  prednisone depot/central, upadacitinib depot/central
#   Disease PD (15) epithelial barrier, TNF, IL-12/23 (p40), IL-17A, IL-6,
#                  Th1, Th17, Treg, mucosal neutrophils, mucosal inflammation
#                  (MI), CRP, faecal calprotectin, haemoglobin, BMD,
#                  and a decaying placebo/regression term
#
# -----------------------------------------------------------------------------
# Design rules that v1 violated and this version enforces
#
#  1. THE DISEASE IS ONE PARAMETER.  `AGL` (luminal antigenic load, 1 = healthy
#     gut) is the only thing separating a healthy mucosa from severe Crohn's.
#     Every baseline — MI, CRP, calprotectin, CDAI, haemoglobin — is the
#     *solved* steady state of the network at that AGL, not a prescribed
#     number.  v1 hard-coded MI = 65 and CDAI = 150 as initial conditions, so
#     "no treatment" was flat by assertion and the patient started exactly on
#     the remission threshold.
#
#  2. NO STATE IS CLAMPED.  MI is bounded in [0,100) by a logistic production
#     term, not by `if(MI > 100) MI = 100;` inside $ODE — which does not even
#     compile, because mrgsolve passes states as read-only references.
#
#  3. NO COMPARTMENT FEEDS ITSELF.  v1's 6-TGN equation was
#     `dxdt_A_TGN = ka*F*A_TGN - (CL/V)*A_TGN`, a net +1.18 %/day exponential;
#     6-TGN reached 5.3e6 pmol/8e8 RBC (therapeutic range 235-450).  Here every
#     orally/subcutaneously dosed drug has a real depot compartment.
#
#  4. ANTI-TNF AND ANTI-p40 NEUTRALISE, THEY DO NOT SWITCH OFF TRANSCRIPTION.
#     Free TNF is the bound/free partition of the TNF state given infliximab
#     and adalimumab concentrations; likewise free p40 given ustekinumab.
#
#  5. EVERY PARAMETER IN $PARAM IS USED.  v1 declared kATI, kATI_cl,
#     EC50_ATI, ka_UST, F_UST, ka_PRED, F_PRED, F_UPA and then never used
#     them (`double ATI_eff = 0;  // placeholder`).
#
# -----------------------------------------------------------------------------
# Units:  time = days, mAb concentrations = mcg/mL, small molecules = mg/L,
#         6-TGN = pmol/8e8 RBC, cytokines = pg/mL, CRP = mg/L, FC = mcg/g,
#         Hgb = g/dL, BMD = fraction of young-adult peak, MI = 0-100.
# =============================================================================

cd_code <- '
$PROB Crohn Disease QSP model v2 — 30-state PK/PD

$PARAM @annotated
// ---------------------------------------------------------------- disease
AGL      : 5.0   : Luminal antigenic drive (1 = healthy gut, 5.0 = moderate-severe CD)
gBar     : 1.80  : Gain of barrier loss on effective antigen exposure
kb_rep   : 0.120 : Epithelial restitution rate (1/day)
kb_dam   : 0.0105: TNF-driven barrier damage rate (1/day)

// ---------------------------------------------------- physiologic references
// Healthy-mucosa reference levels; the network is written against these, not
// against the individual patient, so a patient baseline is never asserted.
TNFref    : 12.0  : Reference free mucosal TNF-alpha (pg/mL)
P40ref    : 22.0  : Reference free IL-12/23 p40 (pg/mL)
IL17ref   : 15.0  : Reference mucosal IL-17A (pg/mL)
IL6ref    : 3.0   : Reference IL-6 (pg/mL)
Th1ref    : 1.0   : Reference lamina propria Th1 (normalised)
Th17ref   : 1.0   : Reference lamina propria Th17 (normalised)
Tregref   : 1.0   : Reference lamina propria Treg (normalised)
Neutref   : 1.0   : Reference mucosal neutrophil infiltrate (normalised)

// ------------------------------------------------------------ cytokine kinetics
kout_TNF  : 24.0  : TNF-alpha elimination (1/day, t1/2 ~ 42 min)
kout_P40  : 8.0   : IL-12/23 p40 elimination (1/day)
kout_IL17 : 12.0  : IL-17A elimination (1/day)
kout_IL6  : 24.0  : IL-6 elimination (1/day)
aTNF_Th1  : 0.55  : Th1 contribution to TNF production
// Saturation constants.  Every feed-forward arm in the cytokine network is
// receptor-mediated and therefore saturable: SATN(x,K) = x(1+K)/(x+K) equals
// 1 at the healthy reference and (1+K) at infinite drive.  Without these the
// Th1 -> p40 -> Th1 loop has a pole (gain 1 at AGL ~ 3.5) and the model
// diverges to 1e46 instead of describing a sick bowel.
Ksat_p40T : 6.00  : Saturation of p40 drive on T-cell commitment
Ksat_Th1p : 2.00  : Saturation of Th1/IFN-gamma feed-forward on p40
Ksat_TNFT : 3.00  : Saturation of Th1 drive on TNF production
Ksat_IL21 : 2.00  : Saturation of the IL-21 autocrine loop
Ksat_Neut : 14.0  : Saturation of chemokine drive on neutrophil influx
Ksat_IL6  : 20.0  : Saturation of the drives on IL-6 production
aTNF_inn  : 0.45  : Innate (macrophage) contribution to TNF production
aP40_IFNg : 0.40  : Th1/IFN-gamma feed-forward on p40 production
aIL6_TNF  : 0.45  : TNF drive on IL-6 production
aIL6_IL17 : 0.25  : IL-17 drive on IL-6 production
aIL6_inn  : 0.30  : Innate drive on IL-6 production

// ------------------------------------------------------------- T-cell kinetics
kout_Th1  : 0.045 : Th1 loss from the lamina propria (1/day, t1/2 ~ 15 d)
kout_Th17 : 0.045 : Th17 loss from the lamina propria (1/day, t1/2 ~ 15 d)
kout_Treg : 0.070 : Treg loss from the lamina propria (1/day)
aTh1_p40  : 1.00  : IL-12 (p40) drive on Th1 commitment
aTh17_p40 : 1.00  : IL-23 (p40) drive on Th17 commitment
aIL21     : 0.45  : IL-21 autocrine amplification of Th17 (JAK1-dependent)
aTregsupp : 0.55  : Treg suppression of effector T-cell commitment
aTreg_bar : 0.80  : Barrier/SCFA-dependent Treg induction

// --------------------------------------------------------------- effector arm
kout_Neut : 0.50  : Mucosal neutrophil turnover (1/day)
cNeut_17  : 0.62  : IL-17/CXCL8 drive on neutrophil recruitment
cNeut_TNF : 0.38  : TNF drive on neutrophil recruitment

// ------------------------------------------------- mucosal inflammation (MI)
MI_h0     : 6.00  : Mucosal inflammation score of a healthy mucosa
hMI       : 2.20  : Hill exponent, MI response to the inflammatory drive
kout_MI   : 0.085 : MI resolution rate constant (1/day)
wMI_TNF   : 0.34  : TNF weight in the MI drive
wMI_IL17  : 0.26  : IL-17A weight in the MI drive
wMI_Neut  : 0.22  : Neutrophil weight in the MI drive
wMI_Bar   : 0.18  : Barrier-loss weight in the MI drive
wMI_Treg  : 0.45  : Treg damping of the MI drive

// -------------------------------------------------------------- biomarkers
kout_CRP  : 0.875 : CRP elimination (1/day, t1/2 ~ 19 h)
CRP_h     : 1.50  : CRP of a healthy subject (mg/L)
hCRP      : 1.80  : Hill exponent, CRP response to IL-6
kout_FC   : 0.55  : Faecal calprotectin turnover (1/day)
FC_h      : 45.0  : Faecal calprotectin of a healthy subject (mcg/g)
FCbase    : 12.0  : Calprotectin floor, neutrophil-independent (mcg/g)
Hgb_h     : 14.5  : Haemoglobin of a healthy subject (g/dL)
kout_Hgb  : 0.00724 : Red-cell loss (1/day, ~ 96-day lifespan)
Emax_Hep  : 0.400 : Maximum IL-6/hepcidin suppression of erythropoiesis
EC50_Hep  : 2.20  : IL-6 fold-elevation at half-maximal suppression
hHep      : 1.60  : Hill coefficient, hepcidin suppression
kform_BMD : 0.00031 : Bone formation (1/day)
kres_BMD  : 0.00031 : Bone resorption (1/day)
aBMD_TNF  : 0.034 : TNF drive on RANKL/OPG
aBMD_IL6  : 0.020 : IL-6 drive on RANKL/OPG
Ksat_BMD  : 6.00  : Saturation of the cytokine drive on bone resorption
aBMD_PRED : 2.40  : Glucocorticoid suppression of osteoblasts (per mg/L)

// ----------------------------------------------------------------- placebo
// PBO is not a short-lived suggestion effect.  The placebo arms of ACCENT I,
// CHARM, IM-UNITI, GEMINI 2 and U-ENDURE hold 12-36 % remission at a year,
// because a real share of Crohn patients enter durable spontaneous remission
// and because the maintenance trials re-randomised induction responders --
// exactly the patients in whom that was happening.  So PBO is a slowly waning
// per-patient trait, not a decaying transient.
kpbo      : 0.0008: Waning of the placebo/natural-history effect (1/day, t1/2 ~ 2.4 y)
apbo      : 1.00  : Scale of the placebo effect on antigenic drive

// =========================================================================
//                                 DRUG PK
// =========================================================================
// Infliximab, 2-compartment IV (Fasanmade 2009; Xu 2008; Ordas 2012)
Vc_IFX   : 3.00   : IFX central volume (L)
Vp_IFX   : 4.50   : IFX peripheral volume (L)
CL_IFX   : 0.370  : IFX linear clearance (L/day)
Q_IFX    : 0.800  : IFX intercompartmental clearance (L/day)
// Anti-infliximab antibody (immunogenicity)
kATI     : 0.0040 : ATI formation rate (AU/day) in the absence of drug cover
IC50_ATI : 1.00   : IFX concentration halving ATI formation (mcg/mL)
kATI_cl  : 0.025  : ATI elimination (1/day)
aATI_CL  : 2.00   : Maximum fold increase in IFX clearance from ATI
ATI50    : 0.50   : ATI level at half-maximal clearance enhancement (AU)
IMM      : 1.0    : Patient immunogenicity multiplier (0 = none, 3 = high risk)

// Adalimumab, SC depot + 1 compartment (Ternant 2015)
V_ADA    : 6.50   : ADA apparent volume (L)
CL_ADA   : 0.260  : ADA apparent clearance (L/day)
ka_ADA   : 0.280  : ADA SC absorption (1/day)
F_ADA    : 0.640  : ADA SC bioavailability

// Ustekinumab, SC depot + 2 compartments (Adedokun 2018, IM-UNITI)
Vc_UST   : 3.00   : UST central volume (L)
Vp_UST   : 1.60   : UST peripheral volume (L)
CL_UST   : 0.190  : UST clearance (L/day)
Q_UST    : 0.450  : UST intercompartmental clearance (L/day)
ka_UST   : 0.190  : UST SC absorption (1/day)
F_UST    : 0.780  : UST SC bioavailability

// Vedolizumab, 1 compartment IV (Rosario 2015)
V_VDZ    : 5.00   : VDZ volume (L)
CL_VDZ   : 0.157  : VDZ clearance (L/day)

// Azathioprine -> 6-TGN in erythrocytes
ka_AZA   : 1.20   : AZA absorption/conversion (1/day)
Y_TGN    : 0.211  : 6-TGN formed per mg AZA (pmol/8e8 RBC per mg, TPMT normal)
kout_TGN : 0.1155 : 6-TGN elimination (1/day, t1/2 ~ 6 days)
TPMT     : 1.0    : TPMT activity multiplier on 6-TGN (1 normal, 1.6 IM, 4 PM)

// Prednisone -> prednisolone, oral depot + 1 compartment
ka_PRED  : 6.00   : Prednisone absorption (1/day)
F_PRED   : 0.800  : Prednisone bioavailability
V_PRED   : 32.0   : Prednisolone volume (L)
CL_PRED  : 150.0  : Prednisolone clearance (L/day, t1/2 ~ 4 h)

// Upadacitinib (JAK1), extended release, oral depot + 1 compartment
ka_UPA   : 2.00   : UPA absorption (1/day, ER formulation)
F_UPA    : 0.790  : UPA bioavailability
V_UPA    : 300.0  : UPA apparent volume (L)
CL_UPA   : 1200.0 : UPA apparent clearance (L/day)

// =========================================================================
//                              DRUG PHARMACODYNAMICS
//
// The four Kd_* constants below are APPARENT, population-level constants
// fitted to trial remission rates, not in-vitro affinities (infliximab binds
// soluble TNF with Kd ~ 0.1 nM).  They absorb three things the model does not
// resolve: how much drug reaches the inflamed mucosa, the large local pool of
// membrane-bound and matrix-sequestered target, and the fraction of a given
// patient disease that the mechanism cannot reach at all.  Together with
// their between-subject spread in cd_population(), they are what makes the
// model produce primary non-responders.  They must not be quoted as binding
// affinities.
// =========================================================================
Kd_IFX    : 10.48 : Apparent IFX conc. neutralising half the TNF-dependent disease (mcg/mL)
Kd_ADA    : 7.95  : Apparent ADA conc. neutralising half the TNF-dependent disease (mcg/mL)
Kd_UST    : 1.87  : Apparent UST conc. neutralising half the p40-dependent disease (mcg/mL)
Kd_VDZ    : 14.94 : Apparent VDZ conc. at 50 % functional alpha4beta7 blockade (mcg/mL)
KdB_VDZ   : 0.093 : VDZ binding Kd for alpha4beta7 on circulating lymphocytes (mcg/mL)
fgut_VDZ  : 0.85  : Fraction of gut T-cell recruitment that is alpha4beta7-dependent
Emax_TGN  : 0.700 : Maximum thiopurine suppression of T-cell commitment
EC50_TGN  : 235.0 : 6-TGN for half-maximal effect (pmol/8e8 RBC)
aTGN_apop : 0.164 : Thiopurine (Rac1 blockade) acceleration of effector T-cell apoptosis
Emax_PRED : 0.80  : Maximum glucocorticoid suppression of innate activation
EC50_PRED : 0.012 : Prednisolone for half-maximal effect (mg/L)
Emax_UPA  : 0.688 : Maximum functional JAK1 pathway inhibition
EC50_UPA  : 0.012 : Upadacitinib for half-maximal JAK1 inhibition (mg/L)
fUPA_IL6  : 1.00  : Fraction of IL-6 signalling that is JAK1-dependent
fUPA_g    : 0.80  : Fraction of IL-21/gamma-c signalling that is JAK1-dependent
fUPA_IFN  : 0.75  : Fraction of IFN-gamma signalling that is JAK1-dependent

// --------------------------------------------------------------- scoring
CDAI_int  : 50.0  : CDAI intercept
CDAI_MI   : 3.90  : CDAI per unit MI
CDAI_Hgb  : 7.00  : CDAI per g/dL of haemoglobin deficit
Hgb_norm  : 14.5  : Reference haemoglobin (g/dL)
SES_MI    : 0.300 : SES-CD per unit MI
HBI_int   : 1.00  : HBI intercept
HBI_MI    : 0.170 : HBI per unit MI
CDAI_base : 300.0 : Patient baseline CDAI, for response/remission scoring
SES_base  : 18.0  : Patient baseline SES-CD, for endoscopic response scoring

$GLOBAL
// Normalised saturable drive: SATN(1,K) = 1, SATN(inf,K) = 1+K.
#define SATN(x, K) ( fmax((x), 0.0) * (1.0 + (K)) / (fmax((x), 0.0) + (K)) )

$SET atol = 1E-8, rtol = 1E-8, maxsteps = 500000

$CMT @annotated
IFX_C  : Infliximab central (mg)
IFX_P  : Infliximab peripheral (mg)
ATI    : Anti-infliximab antibody (AU)
ADA_D  : Adalimumab SC depot (mg)
ADA_C  : Adalimumab central (mg)
UST_D  : Ustekinumab SC depot (mg)
UST_C  : Ustekinumab central (mg)
UST_P  : Ustekinumab peripheral (mg)
VDZ_C  : Vedolizumab central (mg)
AZA_D  : Azathioprine depot (mg)
TGN    : 6-thioguanine nucleotides (pmol/8e8 RBC)
PRED_D : Prednisone oral depot (mg)
PRED_C : Prednisolone central (mg)
UPA_D  : Upadacitinib oral depot (mg)
UPA_C  : Upadacitinib central (mg)
Barrier: Epithelial barrier integrity (0-1)
TNF    : Total mucosal TNF-alpha (pg/mL)
P40    : Total IL-12/23 p40 (pg/mL)
IL17   : Mucosal IL-17A (pg/mL)
IL6    : IL-6 (pg/mL)
Th1    : Lamina propria Th1 (normalised)
Th17   : Lamina propria Th17 (normalised)
Treg   : Lamina propria Treg (normalised)
Neut   : Mucosal neutrophil infiltrate (normalised)
MI     : Mucosal inflammation score (0-100)
CRP    : C-reactive protein (mg/L)
FC     : Faecal calprotectin (mcg/g)
Hgb    : Haemoglobin (g/dL)
BMD    : Bone mineral density (fraction of peak)
PBO    : Placebo / regression-to-the-mean effect (0-1)

$MAIN
// -------------------------------------------------------------------------
// Production rate constants are DERIVED so that the healthy reference state
// (AGL = 1, no drug) is an exact fixed point of the whole network.  A patient
// baseline is then whatever steady state AGL produces; it is never asserted.
// -------------------------------------------------------------------------
double Bar_h  = kb_rep / (kb_rep + kb_dam);          // healthy barrier integrity
double inn_h  = 1.0;                                 // healthy innate activation
double kin_TNF  = kout_TNF  * TNFref  / (aTNF_inn * inn_h + aTNF_Th1 * 1.0);
double kin_P40  = kout_P40  * P40ref  / (inn_h * (1.0 + aP40_IFNg * 1.0));
double kin_IL17 = kout_IL17 * IL17ref / 1.0;
double kin_IL6  = kout_IL6  * IL6ref  /
                  (aIL6_inn * inn_h + aIL6_TNF * 1.0 + aIL6_IL17 * 1.0);
double Teff_h   = 1.0 / (1.0 + aTregsupp * 1.0);
double kin_Th1  = kout_Th1  * Th1ref  / (aTh1_p40 * 1.0 * Teff_h);
double kin_Th17 = kout_Th17 * Th17ref /
                  ((aTh17_p40 * 1.0 + aIL21 * 1.0) * Teff_h);
double kin_Treg = kout_Treg * Tregref / (1.0 + aTreg_bar * Bar_h);
double kin_Neut = kout_Neut * Neutref / (cNeut_17 * 1.0 + cNeut_TNF * 1.0);

// The healthy inflammatory drive, and the production scale that makes the
// healthy MI exactly MI_h0 -- so MI, like every other state, is a solved
// fixed point rather than an asserted initial condition.
double d_h    = (wMI_TNF + wMI_IL17 + wMI_Neut + wMI_Bar * (1.0 - Bar_h)) /
                (1.0 + wMI_Treg * 1.0);
double dh_p   = pow(d_h, hMI);
double kin_MI = kout_MI * MI_h0 / (dh_p * (1.0 - MI_h0 / 100.0));
double MI_h   = MI_h0;
double kin_CRP = kout_CRP * CRP_h;
double kin_FC  = (FC_h - FCbase) * kout_FC;
double kin_Hgb = kout_Hgb * Hgb_h;

$ODE
// =========================================================================
//  DRUG PHARMACOKINETICS
// =========================================================================
double C_IFX  = IFX_C / Vc_IFX;                       // mcg/mL  (mg/L)
double C_ADA  = ADA_C / V_ADA;
double C_UST  = UST_C / Vc_UST;
double C_VDZ  = VDZ_C / V_VDZ;
double C_PRED = PRED_C / V_PRED;                      // mg/L
double C_UPA  = UPA_C  / V_UPA;                       // mg/L

// Infliximab: ATI accelerates clearance (Vande Casteele 2013)
double CLIFX = CL_IFX * (1.0 + aATI_CL * ATI / (ATI50 + ATI));
dxdt_IFX_C = -(CLIFX / Vc_IFX) * IFX_C
             - (Q_IFX / Vc_IFX) * IFX_C + (Q_IFX / Vp_IFX) * IFX_P;
dxdt_IFX_P =  (Q_IFX / Vc_IFX) * IFX_C - (Q_IFX / Vp_IFX) * IFX_P;
// ATI forms only when drug cover is lost ("low trough begets antibodies")
dxdt_ATI   = kATI * IMM * IC50_ATI / (IC50_ATI + C_IFX) - kATI_cl * ATI;

dxdt_ADA_D = -ka_ADA * ADA_D;
dxdt_ADA_C =  ka_ADA * F_ADA * ADA_D - (CL_ADA / V_ADA) * ADA_C;

dxdt_UST_D = -ka_UST * UST_D;
dxdt_UST_C =  ka_UST * F_UST * UST_D - (CL_UST / Vc_UST) * UST_C
             - (Q_UST / Vc_UST) * UST_C + (Q_UST / Vp_UST) * UST_P;
dxdt_UST_P =  (Q_UST / Vc_UST) * UST_C - (Q_UST / Vp_UST) * UST_P;

dxdt_VDZ_C = -(CL_VDZ / V_VDZ) * VDZ_C;

dxdt_AZA_D = -ka_AZA * AZA_D;
dxdt_TGN   =  ka_AZA * Y_TGN * TPMT * AZA_D - kout_TGN * TGN;

dxdt_PRED_D = -ka_PRED * PRED_D;
dxdt_PRED_C =  ka_PRED * F_PRED * PRED_D - (CL_PRED / V_PRED) * PRED_C;

dxdt_UPA_D = -ka_UPA * UPA_D;
dxdt_UPA_C =  ka_UPA * F_UPA * UPA_D - (CL_UPA / V_UPA) * UPA_C;

// =========================================================================
//  TARGET ENGAGEMENT
// =========================================================================
// Anti-TNF agents neutralise circulating/mucosal TNF; they do not switch off
// its transcription.  Free fraction from competitive binding of both mAbs.
double f_freeTNF = 1.0 / (1.0 + C_IFX / Kd_IFX + C_ADA / Kd_ADA);
double TNFfree   = TNF * f_freeTNF;
// Ustekinumab neutralises the shared p40 subunit of IL-12 and IL-23.
double f_freeP40 = 1.0 / (1.0 + C_UST / Kd_UST);
double P40free   = P40 * f_freeP40;
// Vedolizumab: alpha4beta7 receptor occupancy blocks gut-selective homing.
double RO_VDZ    = C_VDZ / (Kd_VDZ + C_VDZ);
double homing    = 1.0 - fgut_VDZ * RO_VDZ;
// Thiopurine: antiproliferative on committed effector T cells.
double E_TGN     = Emax_TGN * TGN / (EC50_TGN + TGN);
// Glucocorticoid: NF-kB blockade of innate activation.
double E_PRED    = Emax_PRED * C_PRED / (EC50_PRED + C_PRED);
// JAK1 inhibition, split by the pathways upadacitinib actually blocks.
double E_JAK     = Emax_UPA * C_UPA / (EC50_UPA + C_UPA);
double E_UPA_IL6 = E_JAK * fUPA_IL6;
double E_UPA_g   = E_JAK * fUPA_g;
double E_UPA_IFN = E_JAK * fUPA_IFN;

// =========================================================================
//  DISEASE BIOLOGY
// =========================================================================
// Antigenic exposure: the luminal drive amplified by barrier failure and
// transiently damped by the placebo/regression term.
double AG   = AGL * (1.0 + gBar * (1.0 - Barrier)) / (1.0 + gBar * (1.0 - Bar_h));
double AGp  = AG * (1.0 - apbo * PBO);
if(AGp < 0.05) AGp = 0.05;

// Innate (macrophage / dendritic cell) activation
double INN  = AGp * (1.0 - E_PRED) * (1.0 - 0.45 * E_UPA_IFN * (Th1 / Th1ref));
if(INN < 0.01) INN = 0.01;

// --- epithelial barrier ---------------------------------------------------
dxdt_Barrier = kb_rep * (1.0 - Barrier) - kb_dam * (TNFfree / TNFref) * Barrier;

// --- cytokines ------------------------------------------------------------
dxdt_TNF = kin_TNF * (aTNF_inn * INN + aTNF_Th1 * SATN(Th1 / Th1ref, Ksat_TNFT))
           - kout_TNF * TNF;
dxdt_P40 = kin_P40 * INN * (1.0 + aP40_IFNg * SATN(Th1 / Th1ref, Ksat_Th1p)
                                           * (1.0 - E_UPA_IFN))
           - kout_P40 * P40;
dxdt_IL17 = kin_IL17 * (Th17 / Th17ref) - kout_IL17 * IL17;
dxdt_IL6  = kin_IL6 * (aIL6_inn * INN
                       + aIL6_TNF  * SATN(TNFfree / TNFref, Ksat_IL6)
                       + aIL6_IL17 * SATN(IL17 / IL17ref,  Ksat_IL6))
            - kout_IL6 * IL6;

// --- lamina propria T cells ----------------------------------------------
double Tsupp = 1.0 / (1.0 + aTregsupp * (Treg / Tregref));
// 6-TGN acts twice: it blocks de-novo purine synthesis in committing T cells
// and, through Rac1 blockade, accelerates apoptosis of the cells already in
// the lamina propria (Tiede 2003, J Clin Invest).
double tgn_death = 1.0 + aTGN_apop * E_TGN;
dxdt_Th1  = kin_Th1 * aTh1_p40 * SATN(P40free / P40ref, Ksat_p40T) * Tsupp * homing
            * (1.0 - E_TGN) - kout_Th1 * tgn_death * Th1;
dxdt_Th17 = kin_Th17 * (aTh17_p40 * SATN(P40free / P40ref, Ksat_p40T)
                        + aIL21 * SATN(Th17 / Th17ref, Ksat_IL21)
                                * (1.0 - E_UPA_g))
            * Tsupp * homing * (1.0 - E_TGN) - kout_Th17 * tgn_death * Th17;
dxdt_Treg = kin_Treg * (1.0 + aTreg_bar * Barrier) * homing - kout_Treg * Treg;

// --- effector arm ---------------------------------------------------------
dxdt_Neut = kin_Neut * (cNeut_17  * SATN(IL17 / IL17ref,    Ksat_Neut)
                        + cNeut_TNF * SATN(TNFfree / TNFref, Ksat_Neut))
            - kout_Neut * Neut;

// --- mucosal inflammation -------------------------------------------------
// Logistic production bounds MI in [0, 100) with no clamping anywhere.
double MIdrive = (wMI_TNF * (TNFfree / TNFref) + wMI_IL17 * (IL17 / IL17ref)
                  + wMI_Neut * (Neut / Neutref) + wMI_Bar * (1.0 - Barrier))
                 / (1.0 + wMI_Treg * (Treg / Tregref));
dxdt_MI = kin_MI * pow(fmax(MIdrive, 0.0), hMI) * (1.0 - MI / 100.0)
          - kout_MI * MI;

// --- biomarkers -----------------------------------------------------------
dxdt_CRP = kin_CRP * pow(fmax(IL6 / IL6ref, 0.0), hCRP) * (1.0 - E_UPA_IL6)
           - kout_CRP * CRP;
// Calprotectin reaches the stool only where neutrophils meet a breached
// epithelium, so release scales with infiltrate x mucosal breach.
dxdt_FC  = FCbase * kout_FC
           + kin_FC * (Neut / Neutref) * (MI / MI_h) - kout_FC * FC;

double r6  = fmax(IL6 / IL6ref, 0.0);
double hep = pow(r6, hHep);
double hep0 = pow(1.0, hHep);
double EC_h = pow(EC50_Hep, hHep);
double sup  = Emax_Hep * (hep - hep0) / (EC_h + fmax(hep - hep0, 0.0));
if(sup < 0.0) sup = 0.0;
dxdt_Hgb = kin_Hgb * (1.0 - sup * (1.0 - E_UPA_IL6)) - kout_Hgb * Hgb;

double rank = 1.0 + aBMD_TNF * (SATN(TNFfree / TNFref, Ksat_BMD) - 1.0)
                  + aBMD_IL6 * (SATN(IL6 / IL6ref,     Ksat_BMD) - 1.0);
if(rank < 0.3) rank = 0.3;
dxdt_BMD = kform_BMD * (1.0 - aBMD_PRED * C_PRED / (0.05 + C_PRED))
           - kres_BMD * rank * BMD;

dxdt_PBO = -kpbo * PBO;

$TABLE
double cIFX  = IFX_C / Vc_IFX;
double cADA  = ADA_C / V_ADA;
double cUST  = UST_C / Vc_UST;
double cVDZ  = VDZ_C / V_VDZ;
double cPRED = PRED_C / V_PRED;
double cUPA  = UPA_C  / V_UPA;
// Two different quantities, and they must not be confused: receptor occupancy
// on circulating lymphocytes (which Rosario 2015 measured, and which is
// saturated at any clinical dose) and the FUNCTIONAL reduction in gut homing,
// which is far from complete because not all gut T-cell traffic is
// alpha4beta7-dependent.  Only the second one drives the disease model.
double roVDZ  = cVDZ / (KdB_VDZ + cVDZ);
double fblock = fgut_VDZ * cVDZ / (Kd_VDZ + cVDZ);
double tnfFree = TNF / (1.0 + cIFX / Kd_IFX + cADA / Kd_ADA);
double p40Free = P40 / (1.0 + cUST / Kd_UST);

double cdai = CDAI_int + CDAI_MI * MI + CDAI_Hgb * (Hgb_norm - Hgb);
if(cdai < 0.0) cdai = 0.0;
double ses  = SES_MI * MI;
double hbi  = HBI_int + HBI_MI * MI;

double remis   = (cdai < 150.0) ? 1.0 : 0.0;
double resp100 = ((CDAI_base - cdai) >= 100.0) ? 1.0 : 0.0;
double resp70  = ((CDAI_base - cdai) >=  70.0) ? 1.0 : 0.0;
double muchea  = (ses <= 2.0) ? 1.0 : 0.0;
double endresp = ((SES_base - ses) >= 0.5 * SES_base) ? 1.0 : 0.0;
double deeprem = (remis > 0.5 && muchea > 0.5) ? 1.0 : 0.0;
double normCRP = (CRP < 5.0) ? 1.0 : 0.0;
double normFC  = (FC < 250.0) ? 1.0 : 0.0;

$CAPTURE @annotated
cIFX    : Infliximab concentration (mcg/mL)
cADA    : Adalimumab concentration (mcg/mL)
cUST    : Ustekinumab concentration (mcg/mL)
cVDZ    : Vedolizumab concentration (mcg/mL)
cPRED   : Prednisolone concentration (mg/L)
cUPA    : Upadacitinib concentration (mg/L)
roVDZ   : alpha4beta7 receptor occupancy on circulating lymphocytes (fraction)
fblock  : Functional reduction in alpha4beta7-dependent gut homing (fraction)
tnfFree : Free mucosal TNF-alpha (pg/mL)
p40Free : Free IL-12/23 p40 (pg/mL)
cdai    : Crohn Disease Activity Index
ses     : SES-CD endoscopic score
hbi     : Harvey-Bradshaw Index
remis   : Clinical remission (CDAI < 150)
resp100 : Clinical response (CDAI fall >= 100)
resp70  : Clinical response (CDAI fall >= 70, the ACCENT I / CHARM criterion)
muchea  : Mucosal healing (SES-CD <= 2)
endresp : Endoscopic response (SES-CD fall >= 50 %)
deeprem : Deep remission (clinical + mucosal)
normCRP : CRP normalised (< 5 mg/L)
normFC  : Calprotectin normalised (< 250 mcg/g)
'
