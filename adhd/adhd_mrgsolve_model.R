## =============================================================================
## ADHD (attention-deficit/hyperactivity disorder) — QSP model v2, mrgsolve
## -----------------------------------------------------------------------------
## Validated 2026-12-10 (see adhd_validation_report.md). Time unit: HOURS.
## t = 0 is 08:00 on day 1 (morning dose time); clock = fmod(t, 24).
## Waking hours (rated behaviour) are 08:00-22:00, i.e. clock 0-14 h.
##
## 25 ODE states in 6 blocks
##   A  Drug PK (oral depot + central; apparent CL/F and V/F, allometric WT)
##      methylphenidate (d,l-MPH; IR or OROS)   GUT_MPH  C_MPH
##      lisdexamfetamine -> d-amphetamine       GUT_LDX  C_LDX  C_AMP
##      atomoxetine (CYP2D6-dependent)          GUT_ATX  C_ATX
##      guanfacine extended release             GUT_GXR  C_GXR
##      viloxazine extended release             GUT_VLX  C_VLX
##   B  Effect-site (brain) concentrations      CE_MPH CE_AMP CE_ATX CE_GXR CE_VLX
##   C  Synaptic catecholamines (relative to the untreated reference = 1)
##      DA_S  striatal dopamine  (cleared by DAT; D2 autoreceptor feedback)
##      DA_P  prefrontal dopamine (cleared mainly by NET and COMT; Moron 2002)
##      NE_P  prefrontal norepinephrine (NET; alpha2 autoreceptor feedback)
##   D  Adaptation: TOL acute (within-day) stimulant tolerance (Swanson 1999);
##      ADP slow alpha2A/PFC network adaptation (delayed onset of NE drugs)
##   E  Clinical: PBO expectation/placebo response, RS rated ADHD-RS total
##      (0-54; a running clinician/parent rating of waking-hours behaviour)
##   F  Cardiovascular: HR (bpm), SBP (mmHg)
##
## Pharmacology. MPH blocks DAT and NET (Volkow 1998, Hannestad 2010).
## d-Amphetamine is a DAT/NET substrate: it competes for uptake and causes
## transporter-mediated efflux. Atomoxetine and viloxazine block NET; because
## PFC dopamine is cleared by NET, they raise PFC DA but not striatal DA
## (Bymaster 2002). Guanfacine is a postsynaptic alpha2A agonist (Wang 2007)
## and a presynaptic/brain-stem sympatholytic.
## PFC function follows an inverted U in D1 and alpha2A stimulation
## (Arnsten 2011); the untreated ADHD state lies on the low side.
##
## Every parameter is tagged [LIT] literature value, [CAL] calibrated to the
## target named in adhd_validate(), or [ASSUMED] structural assumption.
## Educational / research use only — not for clinical decision making.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
})

adhd_code <- '
$PROB ADHD QSP model v2 (hours) — catecholamine transporter PK/PD

$PARAM
// ---- patient ----------------------------------------------------------------
WT     = 35     // kg body weight
BASE   = 40     // untreated ADHD-RS total (0-54)
SENS   = 1      // individual drug-response multiplier [ASSUMED, vpop]
PBOMAX = 0.21   // max fractional placebo/expectation improvement [CAL: Biederman 2008, Adler 2008]
PBO_ON = 1      // 1 = trial/expectation context present
AS2D6  = 1      // CYP2D6 activity: 0 PM, 0.5 IM, 1 EM [LIT Sauer 2005]
COMT   = 1      // COMT activity: 1 Val/Val, 0.75 Val/Met, 0.5 Met/Met [ASSUMED]
HR0    = 88     // bpm, untreated resting HR (child ~88, adult ~74)
SBP0   = 106    // mmHg, untreated SBP (child ~106, adult ~120)

// ---- methylphenidate (racemic) ------------------------------------------------
KA_MPH = 0.9    // 1/h IR absorption; Tmax ~1.9 h [CAL: Kimko 1999 Tmax ~2 h]
CL_MPH = 550    // L/h CL/F at 70 kg [CAL: Modi 2000 OROS 18 mg AUC 32.9 ng.h/mL]
V_MPH  = 2000   // L V/F at 70 kg; t1/2 2.5 h [LIT: Kimko 1999 t1/2 2-3 h]
KE0_MPH = 2.0   // 1/h brain equilibration; brain peak 60 min [LIT: Volkow 1998]
EC50_DATM = 3.5 // ng/mL plasma-equivalent EC50 for DAT block [CAL: Volkow 1998]
EMAX_DATM = 0.80 // max DAT occupancy (PET plateau 72-74 %) [CAL: Volkow 1998]
EC50_NETM = 2.0 // ng/mL EC50 for NET block [CAL: Hannestad 2010 ED50 0.14 vs 0.25 mg/kg]

// ---- lisdexamfetamine -> d-amphetamine -------------------------------------
KA_LDX = 1.5    // 1/h PEPT1 absorption of intact LDX [CAL: intact LDX Tmax ~1 h]
KH_LDX = 1.1    // 1/h RBC hydrolysis [CAL: d-amph Tmax ~3.5 h, Boellner 2010]
V_LDX  = 25     // L intact LDX V/F at 70 kg [ASSUMED]
FAMP   = 0.2948 // mg d-amphetamine base per mg LDX dimesylate [LIT: label]
CL_AMP = 15.5   // L/h d-amph CL/F at 70 kg [CAL: Boellner 2010 Cmax 53/93/134]
V_AMP  = 210    // L d-amph V/F at 70 kg (3 L/kg) [CAL: Boellner 2010]
KE0_AMP = 1.0   // 1/h [ASSUMED]
EC50_AMPD = 12  // ng/mL d-amph EC50 at DAT (uptake + efflux) [CAL: LDX efficacy]
EC50_AMPN = 12  // ng/mL d-amph EC50 at NET (in vivo taken equal to DAT) [ASSUMED]
EMAX_A = 0.70   // max fractional uptake block by d-amph (substrate) [ASSUMED]
EFF_A  = 1.0    // max relative increase in release by transporter efflux [CAL]

// ---- atomoxetine ------------------------------------------------------------
KA_ATX = 1.5    // 1/h; Tmax 1-2 h [LIT: Sauer 2005]
CLK_PM = 0.03   // L/h/kg CL/F poor metaboliser [LIT: Sauer 2005]
CLK_2D6 = 0.32  // L/h/kg additional CYP2D6 CL/F in EM (0.35 total) [LIT: Sauer 2005]
VK_PM  = 0.935  // L/kg V/F PM (t1/2 21.6 h) [LIT-derived: Sauer 2005]
VK_2D6 = 1.69   // L/kg extra V/F in EM (t1/2 5.2 h) [LIT-derived: Sauer 2005]
KE0_ATX = 0.5   // 1/h [ASSUMED]
EC50_ATX = 31   // ng/mL NET IC50 [LIT: Ding 2014, rhesus PET]

// ---- guanfacine ER -----------------------------------------------------------
KA_GXR = 0.42   // 1/h ER absorption [CAL: Boellner 2007 Cmax 2.55 ng/mL]
CL_GXR = 50     // L/h CL/F at 70 kg [CAL: Boellner 2007 AUC 65.2 (2 mg, children)]
VK_GXR = 18.2   // L/kg V/F [CAL: t1/2 14.4 h children / 17.9 h adolescents]
KE0_GXR = 0.3   // 1/h [ASSUMED]
EC50_GXR = 2.5  // ng/mL alpha2A EC50 [CAL: Biederman 2008 / Sallee 2009 dose-response]
IPRE   = 0.35   // max presynaptic suppression of NE release [ASSUMED]

// ---- viloxazine ER -----------------------------------------------------------
KA_VLX = 0.45   // 1/h; Tmax ~4-5 h [CAL: Nasser 2021 Cmax/AUC]
CL_VLX = 10.5   // L/h CL/F at 70 kg [CAL: Nasser 2021 popPK AUC]
VK_VLX = 1.60   // L/kg V/F [CAL: Nasser 2021 popPK Cmax]
KE0_VLX = 0.5   // 1/h [ASSUMED]
EC50_VLX = 2200 // ng/mL NET EC50 (total plasma) [CAL: Nasser 2022 adult effect]

// ---- synapse ------------------------------------------------------------------
KNT    = 6      // 1/h synaptic equilibration (fast vs PK) [ASSUMED]
F_DATS = 0.95   // fraction of striatal DA clearance by DAT [ASSUMED]
F_NETP = 0.60   // fraction of PFC DA clearance by NET [LIT: Moron 2002]
F_COMP = 0.30   // fraction of PFC DA clearance by COMT (Val/Val) [ASSUMED]
F_DATP = 0.10   // fraction of PFC DA clearance by DAT [ASSUMED]
F_NETN = 0.90   // fraction of NE clearance by NET [ASSUMED]
G_D2   = 0.30   // D2 autoreceptor feedback exponent [ASSUMED]
G_A2   = 0.30   // alpha2 autoreceptor feedback exponent [ASSUMED]

// ---- PFC inverted U and clinical response ------------------------------------
OPT_D1 = 3.0    // PFC DA (x untreated) at optimum D1 stimulation [CAL]
K_A2   = 1.0    // NE (x untreated) for half alpha2A activation (high affinity) [ASSUMED: Arnsten 2011]
K_A1   = 5.0    // NE for half alpha1/beta activation (low affinity) [ASSUMED: Arnsten 2011]
PEN_A1 = 1.05   // impairment per unit alpha1 gain [CAL: ATX vs GXR efficacy]
EG_GXR = 0.85   // max fractional alpha2A activation by guanfacine [CAL: Biederman 2008]
W_U    = 0.50   // width of the inverted U (log units) [CAL: Michelson 2001 dose-response]
EC_ST  = 1.0    // striatal DA rise for half-maximal striatal benefit [CAL]
W_D1   = 0.10   // weight of PFC D1 component [CAL: ATX efficacy]
W_A2   = 0.50   // weight of PFC alpha2A component [CAL: GXR efficacy]
W_ST   = 0.46   // weight of striatal component [CAL: OROS/LDX efficacy]
EMAX_C = 1.12   // scale of the fractional symptom improvement [CAL: Cortese 2018 / Newcorn 2008 / Biederman 2008, 400-patient vpop]
K_TOL  = 0.30   // 1/h acute tolerance turnover [CAL: Swanson 1999]
Z_TOL  = 3.00   // tolerance strength [CAL: Swanson 1999]
K_ADP  = 0.0030 // 1/h use-dependent PFC network consolidation (t1/2 9.6 d) [CAL: ATX onset]
K_M    = 0.03   // PFC gain for half-maximal consolidation drive [ASSUMED]
PHI    = 0.20   // fraction of PFC gain expressed before consolidation [CAL: ATX wk-1]
K_PBO  = 0.006  // 1/h placebo onset (t1/2 4.8 d) [CAL]
K_RS   = 0.035  // 1/h rating update during waking hours [ASSUMED]

// ---- cardiovascular ---------------------------------------------------------------
E_HR   = 0.040  // fractional HR rise per unit ln sympathetic index [CAL: Hennissen 2017 ATX]
E_SBP  = 0.010  // fractional SBP rise per unit ln index [CAL: Hennissen 2017 ATX]
G_HR   = 0.09   // fractional HR fall at full guanfacine alpha2A activation [CAL]
G_SBP  = 0.045  // fractional SBP fall at full guanfacine activation [CAL]
K_CV   = 0.5    // 1/h [ASSUMED]

$CMT
GUT_MPH C_MPH GUT_LDX C_LDX C_AMP GUT_ATX C_ATX GUT_GXR C_GXR GUT_VLX C_VLX
CE_MPH CE_AMP CE_ATX CE_GXR CE_VLX
DA_S DA_P NE_P TOL ADP PBO RS HR SBP

$MAIN
double S70  = pow(WT / 70.0, 0.75);
double W70  = WT / 70.0;
double clM  = CL_MPH * S70;
double vM   = V_MPH * W70;
double vL   = V_LDX * W70;
double clA  = CL_AMP * S70;
double vA   = V_AMP * W70;
double AS   = AS2D6 > 1.0 ? 1.0 : AS2D6;
double clX  = (CLK_PM + CLK_2D6 * AS2D6) * WT;
double vX   = (VK_PM + VK_2D6 * AS) * WT;
double clG  = CL_GXR * S70;
double vG   = VK_GXR * WT;
double clV  = CL_VLX * S70;
double vV   = VK_VLX * WT;

// untreated PFC DA depends on COMT genotype (reference Val/Val = 1)
double RP0  = F_NETP + F_COMP + F_DATP;
double DAP0 = RP0 / (F_NETP + F_COMP * COMT + F_DATP);
DA_S_0 = 1.0;
DA_P_0 = DAP0;
NE_P_0 = 1.0;
RS_0   = BASE;
HR_0   = HR0;
SBP_0  = SBP0;

$GLOBAL
double neP, PFCG, ceM, ceA, ceX, ceG, ceV, oM_D, oM_N, oA_D, oA_N, oX_N, oV_N, fG, bDAT, bNET, tf, daS, daP, fD1, fD10, GD1, sA2, fA2, fA20, GA2, xS, GST, PFCF, EINST, SYMP, CGI, cpM, cpA, cpX, cpV, pA, bNp, SYMI, tod, WAKE;
double fU(double x, double opt, double w) {
  double l = log(x / opt);
  return exp(-l * l / (2.0 * w * w));
}

$ODE
// ---- concentrations (ng/mL) --------------------------------------------------
double CpM = C_MPH / vM * 1000.0;
double CpL = C_LDX / vL * 1000.0;
double CpA = C_AMP / vA * 1000.0;
double CpX = C_ATX / vX * 1000.0;
double CpG = C_GXR / vG * 1000.0;
double CpV = C_VLX / vV * 1000.0;

// ---- PK ------------------------------------------------------------------------
dxdt_GUT_MPH = -KA_MPH * GUT_MPH;
dxdt_C_MPH   =  KA_MPH * GUT_MPH - clM / vM * C_MPH;
dxdt_GUT_LDX = -KA_LDX * GUT_LDX;
dxdt_C_LDX   =  KA_LDX * GUT_LDX - KH_LDX * C_LDX;
dxdt_C_AMP   =  FAMP * KH_LDX * C_LDX - clA / vA * C_AMP;
dxdt_GUT_ATX = -KA_ATX * GUT_ATX;
dxdt_C_ATX   =  KA_ATX * GUT_ATX - clX / vX * C_ATX;
dxdt_GUT_GXR = -KA_GXR * GUT_GXR;
dxdt_C_GXR   =  KA_GXR * GUT_GXR - clG / vG * C_GXR;
dxdt_GUT_VLX = -KA_VLX * GUT_VLX;
dxdt_C_VLX   =  KA_VLX * GUT_VLX - clV / vV * C_VLX;

dxdt_CE_MPH = KE0_MPH * (CpM - CE_MPH);
dxdt_CE_AMP = KE0_AMP * (CpA - CE_AMP);
dxdt_CE_ATX = KE0_ATX * (CpX - CE_ATX);
dxdt_CE_GXR = KE0_GXR * (CpG - CE_GXR);
dxdt_CE_VLX = KE0_VLX * (CpV - CE_VLX);

ADHD_SYN

// ---- synapse -----------------------------------------------------------------------
double relS = pow(fmax(DA_S, 1e-3), -G_D2) * (1.0 + EFF_A * oA_D);
double clrS = F_DATS * (1.0 - bDAT) + (1.0 - F_DATS);
dxdt_DA_S = KNT * (relS - clrS * DA_S);

double relP = RP0 * (1.0 + EFF_A * oA_N);
double clrP = F_NETP * (1.0 - bNET) + F_COMP * COMT + F_DATP * (1.0 - bDAT);
dxdt_DA_P = KNT * (relP - clrP * DA_P);

double relN = pow(fmax(NE_P, 1e-3), -G_A2) * (1.0 - IPRE * fG) * (1.0 + EFF_A * oA_N);
double clrN = F_NETN * (1.0 - bNET) + (1.0 - F_NETN);
dxdt_NE_P = KNT * (relN - clrN * NE_P);

// ---- adaptation, placebo, rating ------------------------------------------------
double dS = DA_S - 1.0; if (dS < 0) dS = 0;
dxdt_TOL = K_TOL * (dS / (dS + 1.0) - TOL);
dxdt_ADP = K_ADP * (PFCG / (PFCG + K_M) * (PFCG > 0) - ADP);
dxdt_PBO = K_PBO * (PBOMAX * PBO_ON - PBO);
dxdt_RS  = K_RS * WAKE * (SYMP - RS);

// ---- cardiovascular --------------------------------------------------------------
dxdt_HR  = K_CV * (HR0  * (1.0 + E_HR  * SYMI - G_HR  * fG) - HR);
dxdt_SBP = K_CV * (SBP0 * (1.0 + E_SBP * SYMI - G_SBP * fG) - SBP);

$TABLE
double CpM_t = C_MPH / vM * 1000.0;
double CpA_t = C_AMP / vA * 1000.0;
double CpX_t = C_ATX / vX * 1000.0;
double CpG_t = C_GXR / vG * 1000.0;
double CpV_t = C_VLX / vV * 1000.0;
ADHD_SYN
capture MPH_ngmL = CpM_t;
capture DAMP_ngmL = CpA_t;
capture ATX_ngmL = CpX_t;
capture GXR_ngmL = CpG_t;
capture VLX_ugmL = CpV_t / 1000.0;
capture DAT_occ = bDAT;
capture NET_occ = bNET;
capture A2A_occ = fG;
capture PFC_DA = DA_P;
capture PFC_NE = NE_P;
capture STR_DA = DA_S;
capture PFC_fun = PFCF;
capture E_drug = EINST;
capture SYMPT = SYMP;
capture ADHDRS = RS;
capture CGIS = CGI;
capture HR_bpm = HR;
capture SBP_mmHg = SBP;
capture AWAKE = WAKE;
capture G_D1 = GD1;
capture G_A2 = GA2;
capture G_PFC = PFCG;
capture G_ST = GST;
capture ADAPT = ADP;
capture TOLER = TOL;
'

## Algebra shared by $ODE and $TABLE (transporter occupancy, inverted U,
## instantaneous drug effect, sympathetic index, waking-hours weight).
adhd_syn <- '
ceM = CE_MPH > 0 ? CE_MPH : 0;
ceA = CE_AMP > 0 ? CE_AMP : 0;
ceX = CE_ATX > 0 ? CE_ATX : 0;
ceG = CE_GXR > 0 ? CE_GXR : 0;
ceV = CE_VLX > 0 ? CE_VLX : 0;
oM_D = EMAX_DATM * ceM / (ceM + EC50_DATM);
oM_N = ceM / (ceM + EC50_NETM);
oA_D = EMAX_A * ceA / (ceA + EC50_AMPD);
oA_N = EMAX_A * ceA / (ceA + EC50_AMPN);
oX_N = ceX / (ceX + EC50_ATX);
oV_N = ceV / (ceV + EC50_VLX);
fG   = ceG / (ceG + EC50_GXR);
bDAT = 1.0 - (1.0 - oM_D) * (1.0 - oA_D);
bNET = 1.0 - (1.0 - oM_N) * (1.0 - oA_N) * (1.0 - oX_N) * (1.0 - oV_N);

tf   = 1.0 / (1.0 + Z_TOL * TOL);
daS  = 1.0 + (DA_S - 1.0) * tf;
daP  = DAP0 + (DA_P - DAP0) * tf;
fD1  = fU(daP, OPT_D1, W_U);
fD10 = fU(DAP0, OPT_D1, W_U);
GD1  = (fD1 - fD10) / (1.0 - fD10);
neP  = NE_P > 1.0 ? 1.0 + (NE_P - 1.0) * tf : NE_P;
sA2  = 1.0 - (1.0 - neP / (neP + K_A2)) * (1.0 - EG_GXR * fG);
fA20 = 1.0 / (1.0 + K_A2);
fA2  = neP / (neP + K_A1);
GA2  = (sA2 - fA20) / (1.0 - fA20) - PEN_A1 * (fA2 - 1.0 / (1.0 + K_A1)) / (1.0 - 1.0 / (1.0 + K_A1));
xS   = daS - 1.0; if (xS < 0) xS = 0;
GST  = xS / (xS + EC_ST);
PFCF = 0.5 * (fD1 + sA2);
PFCG = W_D1 * GD1 + W_A2 * GA2;
EINST = EMAX_C * SENS * (PFCG * (PHI + (1.0 - PHI) * ADP) + W_ST * GST);
if (EINST > 0.95) EINST = 0.95;
if (EINST < -0.5) EINST = -0.5;
SYMP = BASE * (1.0 - PBO) * (1.0 - EINST);
CGI  = 1.5 + 0.09 * RS;
if (CGI > 7) CGI = 7;
if (CGI < 1) CGI = 1;

// peripheral sympathetic index (plasma, no effect delay for NET; central GXR)
cpM = C_MPH / vM * 1000.0;
cpA = C_AMP / vA * 1000.0;
cpX = C_ATX / vX * 1000.0;
cpV = C_VLX / vV * 1000.0;
if (cpM < 0) cpM = 0; if (cpA < 0) cpA = 0; if (cpX < 0) cpX = 0; if (cpV < 0) cpV = 0;
pA   = EMAX_A * cpA / (cpA + EC50_AMPN);
bNp  = 1.0 - (1.0 - cpM / (cpM + EC50_NETM)) * (1.0 - pA) *
              (1.0 - cpX / (cpX + EC50_ATX)) * (1.0 - cpV / (cpV + EC50_VLX));
SYMI = log((1.0 + EFF_A * pA) / (F_NETN * (1.0 - bNp) + 1.0 - F_NETN));

tod  = fmod(TNOW, 24.0);
WAKE = 1.0 / (1.0 + exp((tod - 14.0) / 0.2));
'
adhd_code <- sub("ADHD_SYN", gsub("TNOW", "SOLVERTIME", adhd_syn, fixed = TRUE), adhd_code, fixed = TRUE)
adhd_code <- sub("ADHD_SYN", gsub("TNOW", "TIME", adhd_syn, fixed = TRUE), adhd_code, fixed = TRUE)

# -----------------------------------------------------------------------------
# Loading
# -----------------------------------------------------------------------------
adhd_load <- function(cache = file.path(tempdir(), "adhd_mrg")) {
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  mcode_cache("adhd_v2", adhd_code, project = cache, quiet = TRUE)
}

# -----------------------------------------------------------------------------
# Dosing. A regimen is a named list; each element switches on one drug.
#   mph_ir : list(mg = 10, times = c(0, 4, 8))   IR methylphenidate, clock h after 08:00
#   oros   : list(mg = 36)                       OROS-MPH once daily (22 % overcoat
#                                                + 78 % zero-order over T_rel = 6 h)
#   ldx    : list(mg = 50)                       lisdexamfetamine once daily
#   atx    : list(mg = 40) or list(mgkg = 1.2)   atomoxetine once daily (bid = TRUE: split)
#   gxr    : list(mg = 4)                        guanfacine ER once daily
#   vlx    : list(mg = 400)                      viloxazine ER once daily
# `mg` may be a vector: one value per week (forced titration; last value held).
# `start` (day) and `days` (duration) are optional per drug.
# -----------------------------------------------------------------------------
adhd_dose_by_day <- function(mg, ndays) {
  w <- pmin(floor((seq_len(ndays) - 1) / 7) + 1, length(mg))
  mg[w]
}
adhd_events <- function(reg = list(), days = 28, wt = 35) {
  e <- list()
  add <- function(x) e[[length(e) + 1]] <<- x
  rng <- function(x) {
    s <- if (is.null(x$start)) 0 else x$start
    d <- if (is.null(x$days)) days - s else x$days
    list(s = s, d = max(0, floor(d)))
  }
  daily <- function(x, cmt, def, fun = NULL, offset = 0) {
    r <- rng(x); if (r$d == 0) return(invisible())
    mg <- if (!is.null(x$mgkg)) x$mgkg * wt else if (is.null(x$mg)) def else x$mg
    amt <- adhd_dose_by_day(mg, r$d)
    tt <- 24 * (r$s + seq_len(r$d) - 1) + offset
    keep <- amt > 0
    if (!any(keep)) return(invisible())
    if (is.null(fun)) add(ev(time = tt[keep], amt = amt[keep], cmt = cmt))
    else fun(tt[keep], amt[keep])
  }
  if (!is.null(x <- reg$mph_ir)) {
    ti <- if (is.null(x$times)) c(0, 4, 8) else x$times
    for (o in ti) daily(x, "GUT_MPH", 10, offset = o)
  }
  if (!is.null(x <- reg$oros)) {
    trel <- if (is.null(x$trel)) 6 else x$trel
    daily(x, "GUT_MPH", 36, fun = function(tt, amt) {
      add(ev(time = tt, amt = 0.22 * amt, cmt = "GUT_MPH"))
      add(ev(time = tt, amt = 0.78 * amt, rate = 0.78 * amt / trel, cmt = "GUT_MPH"))
    })
  }
  if (!is.null(x <- reg$ldx)) daily(x, "GUT_LDX", 50)
  if (!is.null(x <- reg$atx)) {
    if (isTRUE(x$bid)) {
      x2 <- x; if (!is.null(x2$mgkg)) x2$mgkg <- x2$mgkg / 2 else x2$mg <- x2$mg / 2
      daily(x2, "GUT_ATX", 20); daily(x2, "GUT_ATX", 20, offset = 10)
    } else daily(x, "GUT_ATX", 40)
  }
  if (!is.null(x <- reg$gxr)) daily(x, "GUT_GXR", 4)
  if (!is.null(x <- reg$vlx)) daily(x, "GUT_VLX", 400)
  if (length(e) == 0) return(NULL)
  out <- e[[1]]
  if (length(e) > 1) for (k in 2:length(e)) out <- c(out, e[[k]])
  adhd_sort_ev(out)
}
adhd_sort_ev <- function(e) {
  d <- as.data.frame(e)
  as.ev(d[order(d$time, -d$amt), , drop = FALSE])
}

# run one patient
adhd_run <- function(mod, par = list(), reg = list(), days = 28, delta = 1, end = NULL,
                     hmax = 0.25, tgrid = NULL) {
  m <- if (length(par)) param(mod, par) else mod
  wt <- if (!is.null(par$WT)) par$WT else param(mod)$WT
  e <- adhd_events(reg, days, wt)
  args <- list(m, end = if (is.null(end)) days * 24 else end, delta = delta,
               maxsteps = 5e6, hmax = hmax, obsonly = TRUE)
  if (!is.null(tgrid)) args$tgrid <- tgrid
  if (!is.null(e)) args$events <- e
  as.data.frame(do.call(mrgsim, args))
}

# -----------------------------------------------------------------------------
# Patient archetypes
# -----------------------------------------------------------------------------
adhd_patients <- list(
  child  = list(label = "Child, 9 y, 32 kg (combined type)", par = list(WT = 32, BASE = 40, HR0 = 88, SBP0 = 105)),
  teen   = list(label = "Adolescent, 14 y, 55 kg", par = list(WT = 55, BASE = 36, HR0 = 80, SBP0 = 114)),
  adult  = list(label = "Adult, 32 y, 78 kg", par = list(WT = 78, BASE = 38, HR0 = 74, SBP0 = 120)),
  pm     = list(label = "Child, CYP2D6 poor metaboliser", par = list(WT = 32, BASE = 40, HR0 = 88, SBP0 = 105, AS2D6 = 0)),
  metmet = list(label = "Child, COMT Met/Met", par = list(WT = 32, BASE = 40, HR0 = 88, SBP0 = 105, COMT = 0.5))
)

# -----------------------------------------------------------------------------
# Treatment scenarios (child archetype unless stated; 8 weeks)
# -----------------------------------------------------------------------------
adhd_scenarios <- list(
  untreated  = list(label = "Untreated (no expectation effect)", reg = list(), par = list(PBO_ON = 0)),
  placebo    = list(label = "Placebo", reg = list()),
  mph_ir     = list(label = "MPH IR 10 mg TID (08-12-16 h)", reg = list(mph_ir = list(mg = 10))),
  oros       = list(label = "OROS-MPH 18 -> 36 -> 54 mg", reg = list(oros = list(mg = c(18, 36, 54)))),
  ldx        = list(label = "Lisdexamfetamine 30 -> 50 -> 70 mg", reg = list(ldx = list(mg = c(30, 50, 70)))),
  atx        = list(label = "Atomoxetine 0.5 -> 1.2 mg/kg", reg = list(atx = list(mgkg = c(0.5, 1.2)))),
  atx_pm     = list(label = "Atomoxetine 1.2 mg/kg, CYP2D6 PM", reg = list(atx = list(mgkg = c(0.5, 1.2))), par = list(AS2D6 = 0)),
  gxr        = list(label = "Guanfacine ER 1 -> 4 mg", reg = list(gxr = list(mg = 1:4))),
  vlx        = list(label = "Viloxazine ER 100 -> 200 -> 400 mg", reg = list(vlx = list(mg = c(100, 200, 400)))),
  oros_gxr   = list(label = "OROS-MPH 36 mg + guanfacine ER 2 mg", reg = list(oros = list(mg = 36), gxr = list(mg = c(1, 2)))),
  ldx_stop   = list(label = "LDX 50 mg for 6 wk, then stopped", reg = list(ldx = list(mg = c(30, 50), days = 42))),
  mph_comt   = list(label = "OROS-MPH 36 mg, COMT Met/Met", reg = list(oros = list(mg = c(18, 36))), par = list(COMT = 0.5))
)

adhd_scenario <- function(mod, key, days = 56, patient = "child", delta = 1) {
  s <- adhd_scenarios[[key]]
  par <- modifyList(adhd_patients[[patient]]$par, if (is.null(s$par)) list() else s$par)
  o <- adhd_run(mod, par, s$reg, days, delta = delta)
  o$scenario <- key; o$label <- s$label
  o
}

adhd_simulate_scenarios <- function(mod = adhd_load(), days = 56, patient = "child") {
  do.call(rbind, lapply(names(adhd_scenarios), function(k) adhd_scenario(mod, k, days, patient)))
}

# value at the start of a day (08:00, before dosing) — the weekly rating
adhd_at_day <- function(o, day, col = "ADHDRS") {
  i <- which.min(abs(o$time - 24 * day)); o[[col]][i]
}

adhd_scenario_summary <- function(mod = adhd_load(), days = 56) {
  do.call(rbind, lapply(names(adhd_scenarios), function(k) {
    o <- adhd_scenario(mod, k, days, delta = 0.5)
    d <- o[o$time >= 24 * (days - 1) & o$time <= 24 * days, ]
    data.frame(scenario = k, label = adhd_scenarios[[k]]$label,
               RS_w1 = round(adhd_at_day(o, 7), 1), RS_w4 = round(adhd_at_day(o, 28), 1),
               RS_end = round(adhd_at_day(o, days), 1),
               pct = round(100 * (1 - adhd_at_day(o, days) / o$ADHDRS[1])),
               CGIS = round(adhd_at_day(o, days, "CGIS"), 1),
               DATpk = round(100 * max(d$DAT_occ)), NETpk = round(100 * max(d$NET_occ)),
               dHR = round(mean(d$HR_bpm) - o$HR_bpm[1], 1), dSBP = round(mean(d$SBP_mmHg) - o$SBP_mmHg[1], 1))
  }))
}

# -----------------------------------------------------------------------------
# Virtual population and virtual trials
# -----------------------------------------------------------------------------
adhd_vpop <- function(n, pop = c("child", "adult"), seed = 7, base_mean = NULL) {
  pop <- match.arg(pop)
  set.seed(seed)
  if (pop == "child") {
    age <- runif(n, 6, 17)
    wt  <- pmax(18, 7 + 3.1 * age + rnorm(n, 0, 6))
    bm  <- if (is.null(base_mean)) 40 else base_mean
    hr0 <- 95 - 1.2 * age + rnorm(n, 0, 6); sbp0 <- 95 + 1.3 * age + rnorm(n, 0, 6)
  } else {
    age <- runif(n, 18, 55); wt <- rnorm(n, 80, 14)
    bm  <- if (is.null(base_mean)) 38 else base_mean
    hr0 <- rnorm(n, 74, 8); sbp0 <- rnorm(n, 120, 9)
  }
  u <- runif(n)
  data.frame(ID = seq_len(n), AGE = age, WT = wt,
             BASE = pmin(54, pmax(24, rnorm(n, bm, 6.5))),
             SENS = exp(rnorm(n, -0.15, 0.55)),
             PBOMAX = pmin(0.85, pmax(-0.25, rnorm(n, 0.21, 0.20))),
             AS2D6 = ifelse(u < 0.07, 0, ifelse(u < 0.17, 0.5, 1)),
             COMT = sample(c(1, 0.75, 0.5), n, TRUE, c(0.3, 0.5, 0.2)),
             HR0 = hr0, SBP0 = sbp0, RESID = rnorm(n, 0, 7))
}

# run a regimen in every virtual patient; returns one row per patient
adhd_trial <- function(mod, vp, reg, days, obs = days, weeks = NULL) {
  do.call(rbind, lapply(seq_len(nrow(vp)), function(i) {
    p <- vp[i, ]
    par <- list(WT = p$WT, BASE = p$BASE, SENS = p$SENS, PBOMAX = p$PBOMAX, AS2D6 = p$AS2D6,
                COMT = p$COMT, HR0 = p$HR0, SBP0 = p$SBP0)
    tg <- sort(unique(c(0, 24 * obs, if (!is.null(weeks)) 24 * 7 * weeks, 24 * (obs - 1) + seq(0, 24, 1))))
    o <- adhd_run(mod, par, reg, days, tgrid = tg, end = 24 * obs)
    last <- o[o$time >= 24 * (obs - 1), ]
    rs <- min(54, max(0, o$ADHDRS[which.min(abs(o$time - 24 * obs))] + p$RESID))
    r <- data.frame(ID = p$ID, base = p$BASE, rs = rs, chg = rs - p$BASE, pct = 100 * (p$BASE - rs) / p$BASE,
                    dHR = mean(last$HR_bpm) - p$HR0, dSBP = mean(last$SBP_mmHg) - p$SBP0,
                    AS2D6 = p$AS2D6, WT = p$WT)
    if (!is.null(weeks)) for (w in weeks)
      r[[paste0("chg_w", w)]] <- o$ADHDRS[which.min(abs(o$time - 24 * 7 * w))] - p$BASE
    r
  }))
}

# -----------------------------------------------------------------------------
# Validation against the calibration / prediction targets
# -----------------------------------------------------------------------------
adhd_validate <- function(mod = adhd_load(), write = TRUE, verbose = TRUE, n_vp = 400,
                          file = "adhd_calibration.csv") {
  T <- list()
  tgt <- function(group, name, model, lo, hi, obs, source, use = "prediction") {
    T[[length(T) + 1]] <<- data.frame(group = group, target = name, model = signif(model, 3),
      lo = lo, hi = hi, observed = obs, pass = model >= lo & model <= hi, use = use, source = source)
  }
  child <- adhd_patients$child$par
  adult <- adhd_patients$adult$par
  pk <- function(par, reg, days = 1, delta = 0.05, end = NULL) adhd_run(mod, modifyList(par, list(PBO_ON = 0)), reg, days, delta = delta, end = end)
  hl <- function(o, col, t1, t2) { a <- o[[col]][which.min(abs(o$time - t1))]; b <- o[[col]][which.min(abs(o$time - t2))]; log(2) * (t2 - t1) / log(a / b) }
  auc <- function(o, col) sum(diff(o$time) * (head(o[[col]], -1) + tail(o[[col]], -1)) / 2)

  ## ---------------- 1. structure --------------------------------------------------
  o <- adhd_run(mod, modifyList(child, list(PBO_ON = 0)), list(), 60, delta = 6)
  drift <- max(abs(c(o$ADHDRS - o$ADHDRS[1], o$PFC_DA - o$PFC_DA[1], o$PFC_NE - 1, o$STR_DA - 1, o$HR_bpm - o$HR_bpm[1])))
  tgt("Structure", "Untreated drift over 60 d (max abs, any output)", drift, 0, 1e-6, "0 (steady state)", "—", "structural")
  o <- adhd_run(mod, list(WT = 32, COMT = 0.5, PBO_ON = 0), list(), 30, delta = 6)
  tgt("Structure", "COMT Met/Met untreated PFC DA (x Val/Val)", o$PFC_DA[1], 1.05, 1.25, "higher PFC DA (slower COMT)", "Arnsten 2011", "structural")

  ## ---------------- 2. PK -------------------------------------------------------------
  o <- pk(list(WT = 70), list(mph_ir = list(mg = 20, times = 0)), end = 36)
  tgt("PK", "MPH IR Tmax (h)", o$time[which.max(o$MPH_ngmL)], 1.5, 2.5, "~2 h", "Kimko 1999", "calibration")
  tgt("PK", "MPH IR terminal t1/2 (h)", hl(o, "MPH_ngmL", 12, 24), 2, 3.2, "2-3 h", "Kimko 1999", "calibration")
  o <- pk(list(WT = 70), list(oros = list(mg = 18)), end = 48)
  tgt("PK", "OROS-MPH 18 mg AUC (ng.h/mL)", auc(o, "MPH_ngmL"), 28, 38, "32.9", "Modi 2000", "calibration")
  tgt("PK", "OROS-MPH 18 mg Tmax (h)", o$time[which.max(o$MPH_ngmL)], 6, 8.5, "6-8 h", "Modi 2000")
  for (d in list(c(5, 12), c(10, 40), c(20, 54), c(40, 72), c(60, 74))) {
    o <- pk(list(WT = 70), list(mph_ir = list(mg = d[1], times = 0)), end = 3)
    tgt("PK/PET", sprintf("DAT occupancy 120 min after MPH %g mg (%%)", d[1]), 100 * o$DAT_occ[which.min(abs(o$time - 2))],
        d[2] - 12, d[2] + 12, paste0(d[2], " %"), "Volkow 1998", "calibration")
  }
  ed50 <- function(col, target_t) {
    f <- function(mgkg) { o <- pk(list(WT = 70), list(mph_ir = list(mg = mgkg * 70, times = 0)), end = 3)
      o[[col]][which.min(abs(o$time - target_t))] / (if (col == "DAT_occ") mod@param$EMAX_DATM else 1) - 0.5 }
    uniroot(f, c(0.01, 2))$root
  }
  tgt("PK/PET", "MPH NET ED50 (mg/kg, 75-195 min)", ed50("NET_occ", 2.25), 0.10, 0.18, "0.14 mg/kg", "Hannestad 2010", "calibration")
  for (d in list(c(30, 53.2), c(50, 93.3), c(70, 134))) {
    o <- pk(list(WT = 36), list(ldx = list(mg = d[1])), end = 48)
    tgt("PK", sprintf("LDX %g mg child d-amph Cmax (ng/mL)", d[1]), max(o$DAMP_ngmL), 0.8 * d[2], 1.2 * d[2], d[2], "Boellner 2010", "calibration")
    if (d[1] == 50) tgt("PK", "LDX d-amph Tmax (h)", o$time[which.max(o$DAMP_ngmL)], 3, 4.5, "~3.5 h", "Boellner 2010", "calibration")
  }
  oe <- pk(list(WT = 70, AS2D6 = 1), list(atx = list(mg = 40)), days = 10, delta = 0.25)
  op <- pk(list(WT = 70, AS2D6 = 0), list(atx = list(mg = 40)), days = 10, delta = 0.25)
  o1 <- pk(list(WT = 70, AS2D6 = 1), list(atx = list(mg = 40, days = 1)), end = 48)
  o2 <- pk(list(WT = 70, AS2D6 = 0), list(atx = list(mg = 40, days = 1)), end = 120)
  tgt("PK", "ATX EM t1/2 (h)", hl(o1, "ATX_ngmL", 12, 24), 4.5, 6, "5.2 h", "Sauer 2005", "calibration")
  tgt("PK", "ATX PM t1/2 (h)", hl(o2, "ATX_ngmL", 48, 96), 19, 24, "21.6 h", "Sauer 2005", "calibration")
  tgt("PK", "ATX Tmax (h)", o1$time[which.max(o1$ATX_ngmL)], 1, 2.2, "1-2 h", "Sauer 2005")
  ce <- mean(oe$ATX_ngmL[oe$time >= 216]); cp <- mean(op$ATX_ngmL[op$time >= 216])
  tgt("PK", "ATX steady-state Cavg PM/EM ratio", cp / ce, 8, 13, "~10-fold", "Sauer 2005")
  o <- pk(list(WT = 32, AS2D6 = 1), list(atx = list(mgkg = 1.2)), days = 7, delta = 0.25)
  tgt("PK/PET", "ATX 1.2 mg/kg NET occupancy at Cmax (%)", 100 * max(o$NET_occ[o$time > 144]), 85, 100, ">90 %", "Ding 2014")
  tgt("PK", "ATX 1.2 mg/kg EM Cmax,ss (ng/mL)", max(o$ATX_ngmL[o$time > 144]), 300, 700, "300-600 (clinical)", "Ding 2014")
  o <- pk(list(WT = 33), list(gxr = list(mg = 2, days = 1)), end = 96)
  tgt("PK", "GXR 2 mg child single-dose Cmax (ng/mL)", max(o$GXR_ngmL), 2.0, 3.1, "2.55", "Boellner 2007", "calibration")
  tgt("PK", "GXR 2 mg child AUCinf (ng.h/mL)", auc(o, "GXR_ngmL") + o$GXR_ngmL[nrow(o)] / (log(2) / 14.4), 52, 78, "65.2", "Boellner 2007", "calibration")
  tgt("PK", "GXR child t1/2 (h)", hl(o, "GXR_ngmL", 48, 96), 12, 17, "14.4 h", "Boellner 2007", "calibration")
  tgt("PK", "GXR Tmax (h)", o$time[which.max(o$GXR_ngmL)], 4, 7, "~5 h", "Boellner 2007")
  o <- pk(list(WT = 33), list(gxr = list(mg = 4)), days = 8, delta = 0.25)
  tgt("PK", "GXR 4 mg child Cmax,ss (ng/mL)", max(o$GXR_ngmL[o$time > 168]), 6, 11, "10.1 (SD 7.1)", "Boellner 2007")
  o <- pk(list(WT = 60), list(gxr = list(mg = 2, days = 1)), end = 120)
  tgt("PK", "GXR adolescent t1/2 (h)", hl(o, "GXR_ngmL", 48, 96), 14, 20, "17.9 h", "Boellner 2007")
  for (d in list(c(100, 1.60, 19.3), c(200, 2.83, 34.7), c(400, 5.61, 68.0))) {
    o <- pk(list(WT = 30), list(vlx = list(mg = d[1])), days = 6, delta = 0.25)
    l <- o[o$time >= 120, ]
    tgt("PK", sprintf("VLX %g mg child Cmax,ss (ug/mL)", d[1]), max(l$VLX_ugmL), 0.8 * d[2], 1.2 * d[2], d[2], "Nasser 2021 popPK", "calibration")
    tgt("PK", sprintf("VLX %g mg child AUC0-24,ss (ug.h/mL)", d[1]), auc(l, "VLX_ugmL"), 0.8 * d[3], 1.2 * d[3], d[3], "Nasser 2021 popPK", "calibration")
  }
  o <- pk(list(WT = 55), list(vlx = list(mg = 400)), days = 6, delta = 0.25); l <- o[o$time >= 120, ]
  tgt("PK", "VLX 400 mg adolescent Cmax,ss (ug/mL)", max(l$VLX_ugmL), 3.3, 4.9, "4.08", "Nasser 2021 popPK")

  ## ---------------- 3. within-day PD ---------------------------------------------------
  pdrun <- function(reg, par = child, days = 14) adhd_run(mod, modifyList(par, list(PBO_ON = 0)), reg, days, delta = 0.25)
  lastday <- function(o, days = 14) { d <- o[o$time >= 24 * (days - 1) & o$time <= 24 * days, ]; d$h <- d$time - 24 * (days - 1); d }
  # Swanson 1999: flat vs ascending delivery (IR boluses 4 x 5 mg hourly vs constant)
  runev <- function(e) { d <- as.data.frame(mrgsim(param(mod, modifyList(child, list(PBO_ON = 0))), events = adhd_sort_ev(e), end = 24 * 14, delta = 0.25, hmax = 0.25, obsonly = TRUE)); lastday(d) }
  ef <- function(d, h) d$E_drug[which.min(abs(d$h - h))]
  cf <- function(d, h) d$MPH_ngmL[which.min(abs(d$h - h))]
  # build a flat-concentration profile: loading bolus + infusion matching elimination
  # flat: loading bolus B + constant input R for 8 h; (B, R) chosen to minimise the
  # variation of plasma MPH between 2 and 8 h around ~8 ng/mL (Swanson's flat profile)
  mk_flat <- function(B, R) ev(time = 24 * (0:13), amt = B, cmt = "GUT_MPH") + ev(time = 24 * (0:13) + 1, amt = 7 * R, rate = R, cmt = "GUT_MPH")
  obj <- function(x) { d <- runev(mk_flat(x[1], x[2])); cc <- sapply(2:8, function(h) cf(d, h)); sum((cc - 8)^2) }
  fit <- optim(c(8, 2.5), obj, method = "L-BFGS-B", lower = c(0, 0.5), upper = c(30, 6))
  e_flat <- mk_flat(fit$par[1], fit$par[2])
  e_bid  <- ev(time = c(24 * (0:13), 24 * (0:13) + 4), amt = 10, cmt = "GUT_MPH")
  e_asc  <- ev(time = 24 * (0:13), amt = 4, cmt = "GUT_MPH") + ev(time = 24 * (0:13), amt = 24, rate = 24 / 8, cmt = "GUT_MPH")
  dF <- runev(e_flat); dB <- runev(e_bid); dA <- runev(e_asc)
  tgt("PD (lab school)", "Flat MPH profile: effect at 8 h / effect at 2 h", ef(dF, 8) / ef(dF, 2), 0.5, 0.88,
      "declines across the day (tolerance)", "Swanson 1999", "calibration")
  tgt("PD (lab school)", "Flat profile: plasma MPH at 8 h / 2 h", cf(dF, 8) / cf(dF, 2), 0.85, 1.3, "flat (by design)", "Swanson 1999", "structural")
  tgt("PD (lab school)", "Ascending profile / BID: afternoon (6-8 h) effect ratio", mean(dA$E_drug[dA$h >= 6 & dA$h <= 8]) / mean(dB$E_drug[dB$h >= 6 & dB$h <= 8]),
      0.9, 1.6, "ascending = BID in afternoon", "Swanson 1999")
  dL <- lastday(pdrun(list(ldx = list(mg = 50))))
  pkE <- max(dL$E_drug)
  tgt("PD (lab school)", "LDX 50 mg effect at 1.5 h (% of peak)", 100 * ef(dL, 1.5) / pkE, 30, 90, "significant vs placebo", "Wigal 2009")
  tgt("PD (lab school)", "LDX 50 mg effect at 13 h (% of peak)", 100 * ef(dL, 13) / pkE, 35, 95, "significant vs placebo at 13 h", "Wigal 2009")
  dO <- lastday(pdrun(list(oros = list(mg = 36))))
  dI <- lastday(pdrun(list(mph_ir = list(mg = 10))))
  tgt("PD (lab school)", "OROS 36 mg effect at 12 h (% of peak)", 100 * ef(dO, 12) / max(dO$E_drug), 30, 90, "effective to ~12 h", "Swanson 2004")
  tgt("PD (lab school)", "OROS 36 vs IR 10 mg TID: waking-hours mean effect ratio", mean(dO$E_drug[dO$h < 14]) / mean(dI$E_drug[dI$h < 14]), 0.8, 1.25,
      "IR TID = OROS QD", "Wolraich 2001")
  tgt("PD (lab school)", "Untreated (drug-free) effect at 22 h after OROS 36 mg (% of peak)", 100 * ef(dO, 22) / max(dO$E_drug), 0, 20, "worn off by night", "Swanson 2004")

  ## ---------------- 4. virtual trials ----------------------------------------------------
  vpc <- adhd_vpop(n_vp, "child", seed = 11)
  vpa <- adhd_vpop(n_vp, "adult", seed = 12)
  run <- function(vp, reg, days, weeks = NULL) adhd_trial(mod, vp, reg, days, weeks = weeks)
  pl6 <- run(vpc, list(), 56, weeks = c(1, 2, 4, 6, 8))
  # Biederman 2008 (GXR forced titration 1 mg/wk to 2, 3, 4 mg; 8 wk endpoint)
  g2 <- run(vpc, list(gxr = list(mg = c(1, 2))), 56); g3 <- run(vpc, list(gxr = list(mg = c(1, 2, 3))), 56)
  g4 <- run(vpc, list(gxr = list(mg = 1:4)), 56, weeks = c(1, 2, 4, 8))
  pc8 <- mean(pl6$chg_w8)
  tgt("Trial: GXR (Biederman 2008)", "Placebo change wk 8", pc8, -11, -6, "-8.48", "Biederman 2008", "calibration")
  tgt("Trial: GXR (Biederman 2008)", "GXR 2 mg change", mean(g2$chg), -19.5, -13, "-16.18", "Biederman 2008", "calibration")
  tgt("Trial: GXR (Biederman 2008)", "GXR 3 mg change", mean(g3$chg), -20, -13.5, "-16.43", "Biederman 2008")
  tgt("Trial: GXR (Biederman 2008)", "GXR 4 mg change", mean(g4$chg), -22, -15.5, "-18.87", "Biederman 2008", "calibration")
  sdp <- function(a, b) sqrt((var(a) + var(b)) / 2)
  # Newcorn 2008 (6 wk; ATX 0.8 -> 1.2 -> 1.4 mg/kg; OROS 18 -> 36 -> 54 mg)
  at <- run(vpc, list(atx = list(mgkg = c(0.8, 1.2, 1.4))), 42)
  or <- run(vpc, list(oros = list(mg = c(18, 36, 54))), 42)
  pl <- data.frame(pct = 100 * (vpc$BASE - pmin(54, pmax(0, vpc$BASE + pl6$chg_w6 + vpc$RESID))) / vpc$BASE)
  tgt("Trial: Newcorn 2008", "Responders (>=40 % reduction) placebo, wk 6 (%)", 100 * mean(pl$pct >= 40), 16, 32, "24 %", "Newcorn 2008", "calibration")
  tgt("Trial: Newcorn 2008", "Responders OROS-MPH (%)", 100 * mean(or$pct >= 40), 48, 64, "56 %", "Newcorn 2008", "calibration")
  tgt("Trial: Newcorn 2008", "Responders atomoxetine (%)", 100 * mean(at$pct >= 40), 37, 53, "45 %", "Newcorn 2008")
  # Cortese 2018 NMA (children; clinician ratings, SMD vs placebo ~12 wk)
  ld <- run(vpc, list(ldx = list(mg = c(30, 50, 70))), 56)
  orc <- run(vpc, list(oros = list(mg = c(18, 36, 54))), 56)
  atc <- run(vpc, list(atx = list(mgkg = c(0.5, 1.2))), 56)
  plc <- pl6$chg_w8 + vpc$RESID
  smd <- function(x) (mean(plc) - mean(x$chg)) / sdp(plc, x$chg)
  tgt("Trial: Cortese 2018 NMA", "SMD amphetamine (LDX 30-70 mg) vs placebo", smd(ld), 0.85, 1.19, "1.02 (0.85-1.19)", "Cortese 2018")
  tgt("Trial: Cortese 2018 NMA", "SMD methylphenidate (OROS) vs placebo", smd(orc), 0.62, 0.93, "0.78 (0.62-0.93)", "Cortese 2018", "calibration")
  tgt("Trial: Cortese 2018 NMA", "SMD atomoxetine 1.2 mg/kg vs placebo", smd(atc), 0.45, 0.71, "0.56 (0.45-0.66); 0.71 Michelson 2002", "Cortese 2018 / Michelson 2002")
  # Michelson 2001 dose-response (8 wk)
  a05 <- run(vpc, list(atx = list(mgkg = 0.5)), 56); a18 <- run(vpc, list(atx = list(mgkg = c(0.5, 1.2, 1.8))), 56)
  tgt("Trial: Michelson 2001", "ATX 0.5 mg/kg effect / 1.2 mg/kg effect (placebo-adjusted)", (mean(a05$chg) - mean(plc)) / (mean(atc$chg) - mean(plc)), 0.35, 0.85, "intermediate", "Michelson 2001")
  tgt("Trial: Michelson 2001", "ATX 1.8 vs 1.2 mg/kg change difference (points)", mean(a18$chg) - mean(atc$chg), -2.5, 0.5, "not different", "Michelson 2001")
  # Onset: atomoxetine slower than stimulants
  atw <- run(vpc, list(atx = list(mgkg = c(0.5, 1.2))), 56, weeks = c(1, 2, 4, 8))
  ldw <- run(vpc, list(ldx = list(mg = c(30, 50))), 56, weeks = c(1, 2, 4, 8))
  frac <- function(x, w) (mean(x[[paste0("chg_w", w)]]) - mean(pl6[[paste0("chg_w", w)]])) / (mean(x$chg_w8) - mean(pl6$chg_w8))
  tgt("Onset", "ATX placebo-adjusted effect at wk 1 (% of wk 8)", 100 * frac(atw, 1), 15, 55, "separates at wk 1, grows to wk 6-8", "Michelson 2002 / Bushe 2014")
  tgt("Onset", "LDX placebo-adjusted effect at wk 1 (% of wk 8)", 100 * frac(ldw, 1), 60, 110, "efficacy by first week", "Biederman 2007")
  # Michelson 2007 CYP2D6 PM greater efficacy and HR rise
  pm <- vpc; pm$AS2D6 <- 0; em <- vpc; em$AS2D6 <- 1
  apm <- run(pm, list(atx = list(mgkg = c(0.5, 1.2))), 56); aem <- run(em, list(atx = list(mgkg = c(0.5, 1.2))), 56)
  tgt("Trial: Michelson 2007", "ATX PM minus EM change (points)", mean(apm$chg) - mean(aem$chg), -8, -0.5, "PM greater reduction", "Michelson 2007")
  tgt("Trial: Michelson 2007", "ATX PM minus EM HR change (bpm)", mean(apm$dHR) - mean(aem$dHR), 1, 10, "PM greater HR rise", "Michelson 2007")
  # Adler 2008 adults LDX (4 wk forced titration)
  ap <- run(vpa, list(), 28)
  a30 <- run(vpa, list(ldx = list(mg = 30)), 28); a50 <- run(vpa, list(ldx = list(mg = c(30, 50))), 28)
  a70 <- run(vpa, list(ldx = list(mg = c(30, 50, 70))), 28)
  tgt("Trial: Adler 2008 (adults)", "Placebo change wk 4", mean(ap$chg), -11, -5.5, "-8.2", "Adler 2008")
  tgt("Trial: Adler 2008 (adults)", "LDX 30 mg change", mean(a30$chg), -19.5, -13, "-16.2", "Adler 2008")
  tgt("Trial: Adler 2008 (adults)", "LDX 50 mg change", mean(a50$chg), -20.5, -14, "-17.4", "Adler 2008")
  tgt("Trial: Adler 2008 (adults)", "LDX 70 mg change", mean(a70$chg), -22, -15, "-18.6", "Adler 2008")
  tgt("Trial: Adler 2008 (adults)", "CGI-I <=2 proxy (>=30 % reduction) placebo (%)", 100 * mean(ap$pct >= 30), 18, 40, "29 %", "Adler 2008")
  tgt("Trial: Adler 2008 (adults)", "CGI-I <=2 proxy LDX 50 mg (%)", 100 * mean(a50$pct >= 30), 50, 74, "62 %", "Adler 2008")
  # Nasser 2022 adults viloxazine (flexible 200-600 mg, mean 504 mg, 6 wk)
  apl6 <- run(vpa, list(), 42); av <- run(vpa, list(vlx = list(mg = c(200, 400, 500))), 42)
  tgt("Trial: Nasser 2022 (adults)", "VLX change minus placebo change (points)", mean(av$chg) - mean(apl6$chg), -6.5, -1.5, "-3.8 (-15.5 vs -11.7)", "Nasser 2022")
  # Cardiovascular (Hennissen 2017 pre-post SMD; SD HR 12 bpm, SBP 10 mmHg)
  tgt("CV (Hennissen 2017)", "Atomoxetine HR change (bpm)", mean(atc$dHR), 2.5, 8, "SMD 0.43 (~+5 bpm)", "Hennissen 2017", "calibration")
  tgt("CV (Hennissen 2017)", "Amphetamine (LDX 30-70) HR change (bpm)", mean(ld$dHR), 1.5, 7.5, "SMD 0.37 (~+4.4 bpm)", "Hennissen 2017")
  tgt("CV (Hennissen 2017)", "Methylphenidate (OROS) HR change (bpm)", mean(orc$dHR), -1, 4, "SMD n.s.", "Hennissen 2017")
  tgt("CV (Hennissen 2017)", "Atomoxetine SBP change (mmHg)", mean(atc$dSBP), 0.5, 3, "SMD 0.16 (~+1.6)", "Hennissen 2017", "calibration")
  tgt("CV (Hennissen 2017)", "Methylphenidate SBP change (mmHg)", mean(orc$dSBP), 0.8, 4.2, "SMD 0.25 (~+2.5)", "Hennissen 2017")
  tgt("CV (Hennissen 2017)", "Amphetamine SBP change (mmHg)", mean(ld$dSBP), 0, 1.5, "SMD 0.09 (~+0.9)", "Hennissen 2017")
  tgt("CV (Sallee 2009)", "Guanfacine 4 mg HR change (bpm)", mean(g4$dHR), -9, -2, "dose-related decrease", "Sallee 2009")
  tgt("CV (Sallee 2009)", "Guanfacine 4 mg SBP change (mmHg)", mean(g4$dSBP), -6, -1, "dose-related decrease", "Sallee 2009")
  # Wilens 2006 adolescents OROS (CGI-I proxy)
  vpt <- vpc[vpc$AGE >= 13, ]
  tp <- run(vpt, list(), 28); to <- run(vpt, list(oros = list(mg = c(18, 36, 54, 72))), 28)
  tgt("Trial: Wilens 2006 (adolescents)", "CGI-I <=2 proxy (>=30 %) OROS vs placebo (pp)", 100 * (mean(to$pct >= 30) - mean(tp$pct >= 30)), 10, 35, "52 vs 31 % (+21 pp)", "Wilens 2006")

  res <- do.call(rbind, T)
  if (verbose) {
    op <- options(width = 200); on.exit(options(op))
    print(res[, c("group", "target", "model", "lo", "hi", "observed", "pass", "use")], right = FALSE, row.names = FALSE)
    cat(sprintf("\n%d / %d targets within range\n", sum(res$pass), nrow(res)))
  }
  if (write) write.csv(res, file, row.names = FALSE)
  invisible(res)
}

if (sys.nframe() == 0L && !interactive()) {
  mod <- adhd_load()
  t0 <- Sys.time()
  adhd_validate(mod)
  op <- options(width = 200)
  print(adhd_scenario_summary(mod), right = FALSE, row.names = FALSE)
  options(op)
  cat("elapsed:", format(Sys.time() - t0), "\n")
}
