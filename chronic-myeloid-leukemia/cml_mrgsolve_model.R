##############################################################################
# Chronic myeloid leukaemia (CML-CP) QSP model — v2 (validated 2026-12-15)
#
# Time unit: DAY.  Drug amounts: mg.  Concentrations: mg/L (= ug/mL).
# Cell states are dimensionless:
#   stem cells      relative to the healthy HSC niche (healthy H = 1)
#   progenitors/mature granulocytes relative to the healthy steady state
#                   (healthy mature granulocyte mass M_N = 1  <->  WBC 7 x10^9/L)
#
# 20 ODEs
#   PK (8)      : depot + central for imatinib (IM), nilotinib (NIL),
#                 dasatinib (DAS), asciminib (ASC)          [1-cmt, 1st-order ka]
#   Normal (3)  : H (HSC), PN (progenitors), MN (mature granulocytes)
#   CML (4)     : LQ (quiescent LSC), LA (cycling LSC), LP (progenitors), LM (mature)
#   T315I (4)   : RQ, RA, RP, RM (same kinetics, insensitive to IM/NIL/DAS)
#   Immune (1)  : Z  (CML-specific effector, Hahnel 2020 "immune window")
#
# Structure (see cml_validation_report.md for derivations and sources)
#   * TKIs kill cycling LSC (kT*I) and leukaemic progenitors (kTP*I); quiescent
#     LSC are not touched and re-enter cycle at pQA (Roeder 2006, Fassoni 2018).
#     This yields the bi-phasic BCR-ABL decline (Michor 2005, Tang 2011).
#   * Stem cells share the niche Lotka-Volterra style; the untreated chronic
#     phase is an EXACT fixed point (derived in $MAIN from the diagnosis state:
#     WBC0, Ph-negative HSC fraction H0, quiescent fraction FQ0).
#   * Healthy haematopoiesis (H=1, no CML) is also an exact fixed point.
#   * Normal granulopoiesis has G-CSF-like feedback on total granulocyte mass.
#   * Inhibition I_d = C/(C+EC50_d*SENS) (Hill 1); combination = Bliss.
#   * BCR-ABL IS% = 100 * leukaemic / total mature granulocytes.
#
# Calibration: cml_calibrate.R (fitted values in cml_calibrated_params.rds)
# Validation : cml_validate.R  (checks in cml_validation_results.csv)
##############################################################################

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

cml_code <- '
$PROB CML chronic phase: LSC hierarchy + 4 TKIs + T315I + immune window (days)

$PARAM @annotated
// ---------- PK (per-hour literature values converted to /day in $MAIN) ----------
KA_IM   : 0.61   : imatinib ka (1/h), Widmer 2006
CL_IM   : 14.3   : imatinib CL/F (L/h), Widmer 2006
V_IM    : 347    : imatinib V/F (L), Widmer 2006
KA_NIL  : 0.35   : nilotinib ka (1/h), tmax ~3 h (assumption)
CL_NIL  : 27.3   : nilotinib CL/F at 400 mg BID (L/h) = 0.39 L/h/kg x 70 kg
V_NIL   : 670    : nilotinib V/F (L), t1/2 ~17 h
FEXP_NIL: -0.63  : nilotinib relative F ~ (dose/400)^FEXP (300 BID = 0.885 x exposure of 400 BID, Larson 2012)
KA_DAS  : 1.5    : dasatinib ka (1/h), tmax 0.5-1 h
CL_DAS  : 250    : dasatinib CL/F (L/h), AUC ~400 ng.h/mL at 100 mg
V_DAS   : 1260   : dasatinib V/F (L), t1/2 3.5 h
KA_ASC  : 0.6    : asciminib ka (1/h), tmax 2-3 h
CL_ASC  : 8.6    : asciminib CL/F (L/h) = 6.31 L/h / F 0.73 (Hoch 2024)
V_ASC   : 152    : asciminib V/F (L) = 111 L / 0.73, t1/2 ~12 h
ETA_CL  : 0      : individual log-deviation of CL (all drugs)

// ---------- Pharmacodynamics (total plasma EC50, mg/L; fitted) ----------
EC50_IM  : 0.30   : imatinib in-vivo EC50 (fitted, ENESTnd imatinib MMR12)
EC50_NIL : 0.10   : nilotinib in-vivo EC50 (fitted, ENESTnd nilotinib MMR12)
EC50_DAS : 0.002  : dasatinib in-vivo EC50 (fitted, DASISION MMR12)
EC50_ASC : 0.03   : asciminib in-vivo EC50 (fitted, ASC4FIRST MMR wk48)
ASC_T315I: 15     : asciminib EC50 fold-shift for T315I (assumption; 200 mg BID needed)
SENS     : 1      : patient EC50 multiplier (log-normal in virtual population)

// ---------- CML stem / progenitor kinetics (1/day) ----------
RL    : 0.035  : cycling LSC proliferation (regrowth after TKI stop; assumption checked vs STIM)
KT    : 1.0    : max TKI kill of cycling LSC
KTP   : 0.035  : max TKI kill of leukaemic progenitors (fitted to Tang 2011 1st slope)
EP    : 1.0    : max TKI block of progenitor output from cycling LSC (Michor 2005 mechanism)
KP    : 0.02   : leukaemic progenitor maturation / turnover
KPN   : 0.10   : normal progenitor maturation / turnover (~10 d myeloid transit)
KM    : 1.0    : mature granulocyte turnover (Michor 2005 d3)
PQA   : 0.006  : quiescent -> cycling LSC at diagnosis burden (fitted to Tang 2011 2nd slope)
FD    : 0.15   : activation floor at minimal residual burden (third, slower phase; assumption)
KQ    : 1e-3   : LSC burden at which activation is half-way to the floor (niche units)
RH    : 0.08   : normal HSC effective self-renewal (assumption)
BETA  : 1.0    : niche weight of normal HSC on LSC
GAM   : 3.0    : G-CSF-like feedback exponent on normal progenitor output
RFIT  : 1.0    : T315I relative fitness (proliferation multiplier)

// ---------- Diagnosis state (defines the exact CP fixed point) ----------
WBC0  : 80     : WBC at diagnosis (10^9/L)
WBCN  : 7      : healthy WBC (10^9/L)
H0    : 0.2    : residual (mostly dormant) Ph-negative HSC at diagnosis (fraction of healthy niche)
FQ0   : 0.5    : quiescent fraction of LSC at diagnosis (assumption)
FR0   : 0      : T315I fraction of LSC at diagnosis (0 = non-carrier)

// ---------- Immune window (Hahnel 2020) ----------
DZ    : 0.05   : effector turnover (1/day)
RZ    : 0.30   : max antigen-driven effector expansion (1/day; fitted, EURO-SKI)
KZ    : 1e-4   : LSC level of optimal stimulation (relative to niche)
ZMAX  : 100    : effector ceiling (x baseline)
MZ    : 0.001  : kill of cycling LSC per unit effector (1/day)

// ---------- Mutation ----------
MU    : 0      : T315I acquisition per LSC division (set e.g. 1e-7 to enable)

$CMT GUT_IM CEN_IM GUT_NIL CEN_NIL GUT_DAS CEN_DAS GUT_ASC CEN_ASC
     H PN MN LQ LA LP LM RQ RA RP RM Z

$MAIN
// unit conversion to /day and L/day, with shared CL variability
double eCL   = exp(ETA_CL);
double ka_im  = KA_IM*24.0;
double k_im   = CL_IM*24.0*eCL/V_IM;
double ka_nil = KA_NIL*24.0;
double k_nil  = CL_NIL*24.0*eCL/V_NIL;
double ka_das = KA_DAS*24.0;
double k_das  = CL_DAS*24.0*eCL/V_DAS;
double ka_asc = KA_ASC*24.0;
double k_asc  = CL_ASC*24.0*eCL/V_ASC;

// ---- exact untreated chronic-phase fixed point --------------------------
double L0   = 1.0;                        // total LSC at diagnosis (niche units)
double R0f  = FR0;
double LQ0  = FQ0*L0*(1.0-R0f);
double LA0  = (1.0-FQ0)*L0*(1.0-R0f);
double RQ0  = FQ0*L0*R0f;
double RA0  = (1.0-FQ0)*L0*R0f;
double PAQ  = PQA*FQ0/(1.0-FQ0);          // A->Q so that Q/A is stationary
double Atot0= LA0+RA0;
double u0   = (Atot0/KZ)/(1.0+(Atot0/KZ)*(Atot0/KZ));
double c0   = RZ*u0;
double Z0   = 1.0;
if (c0 > 1e-12) {
  double qa = c0/ZMAX;
  double qb = DZ-c0;
  double qc = -DZ;
  Z0 = (-qb + sqrt(qb*qb - 4.0*qa*qc))/(2.0*qa);
}
double KL   = (L0 + BETA*H0)/(1.0 - MZ*Z0/RL);   // leukaemic niche capacity
double ALPHA= (1.0 - H0)/L0;                     // LSC weight on normal niche
double MT0  = WBC0/WBCN;                         // total granulocytes (x healthy)
double G0   = pow(MT0, -GAM);
double MN0  = H0*G0;
double ML0  = MT0 - MN0;
double PL0  = KM*ML0/KP;
double KLP  = KP*PL0/L0/(1.0-FQ0);               // progenitor output per cycling LSC

H_0  = H0;     PN_0 = KM*MN0/KPN;  MN_0 = MN0;
LQ_0 = LQ0;    LA_0 = LA0;  LP_0 = PL0*(1.0-R0f);  LM_0 = ML0*(1.0-R0f);
RQ_0 = RQ0;    RA_0 = RA0;  RP_0 = PL0*R0f;        RM_0 = ML0*R0f;
Z_0  = Z0;

// dose-dependent relative bioavailability of nilotinib (solubility-limited)
double FNIL = 1.0;
if (self.amt > 0 && self.cmt == 3) FNIL = pow(self.amt/400.0, FEXP_NIL);
F_GUT_NIL = FNIL;

$ODE
// ---------------- PK ----------------
dxdt_GUT_IM  = -ka_im*GUT_IM;
dxdt_CEN_IM  =  ka_im*GUT_IM  - k_im*CEN_IM;
dxdt_GUT_NIL = -ka_nil*GUT_NIL;
dxdt_CEN_NIL =  ka_nil*GUT_NIL - k_nil*CEN_NIL;
dxdt_GUT_DAS = -ka_das*GUT_DAS;
dxdt_CEN_DAS =  ka_das*GUT_DAS - k_das*CEN_DAS;
dxdt_GUT_ASC = -ka_asc*GUT_ASC;
dxdt_CEN_ASC =  ka_asc*GUT_ASC - k_asc*CEN_ASC;

double C_IM  = fmax(CEN_IM,0.0)/V_IM;
double C_NIL = fmax(CEN_NIL,0.0)/V_NIL;
double C_DAS = fmax(CEN_DAS,0.0)/V_DAS;
double C_ASC = fmax(CEN_ASC,0.0)/V_ASC;

double I_IM  = C_IM /(C_IM  + EC50_IM*SENS);
double I_NIL = C_NIL/(C_NIL + EC50_NIL*SENS);
double I_DAS = C_DAS/(C_DAS + EC50_DAS*SENS);
double I_ASC = C_ASC/(C_ASC + EC50_ASC*SENS);
double I_S   = 1.0 - (1.0-I_IM)*(1.0-I_NIL)*(1.0-I_DAS)*(1.0-I_ASC);   // WT BCR-ABL
double I_R   = C_ASC/(C_ASC + EC50_ASC*SENS*ASC_T315I);                // T315I

// ---------------- niche ----------------
double LST  = LQ + LA + RQ + RA;
double SN   = H + ALPHA*LST;
double SL   = LST + BETA*H;
double grow = RL*(1.0 - SL/KL);
double fq   = (FD + (1.0-FD)*LST/(LST+KQ))/(FD + (1.0-FD)*1.0/(1.0+KQ));   // =1 at diagnosis burden
double pqa  = PQA*fq;
double paq  = PAQ*fq;

// ---------------- immune window ----------------
double Aall = LA + RA;
double u    = (Aall/KZ)/(1.0 + (Aall/KZ)*(Aall/KZ));
dxdt_Z = DZ*(1.0 - Z) + RZ*u*Z*(1.0 - Z/ZMAX);

// ---------------- normal haematopoiesis ----------------
double MT = MN + LM + RM;
double G  = pow(fmax(MT,1e-6), -GAM);
dxdt_H  = RH*H*(1.0 - SN);
dxdt_PN = KM*H*G - KPN*PN;                 // healthy: KM*1*1 = KPN*PN_ss
dxdt_MN = KPN*PN - KM*MN;

// ---------------- CML (TKI-sensitive) ----------------
double div_LA = RL*LA;                       // divisions (for mutation)
dxdt_LQ = paq*LA - pqa*LQ;
dxdt_LA = pqa*LQ - paq*LA + grow*LA - KT*I_S*LA - MZ*Z*LA - MU*div_LA;
dxdt_LP = KLP*LA*(1.0 - EP*I_S) - KP*LP - KTP*I_S*LP;
dxdt_LM = KP*LP - KM*LM;

// ---------------- T315I subclone ----------------
dxdt_RQ = paq*RA - pqa*RQ;
dxdt_RA = pqa*RQ - paq*RA + (grow + RL*(RFIT-1.0))*RA - KT*I_R*RA - MZ*Z*RA + MU*div_LA;
dxdt_RP = KLP*RA*(1.0 - EP*I_R) - KP*RP - KTP*I_R*RP;
dxdt_RM = KP*RP - KM*RM;

$TABLE
double CIM  = fmax(CEN_IM,0.0)/V_IM;
double CNIL = fmax(CEN_NIL,0.0)/V_NIL;
double CDAS = fmax(CEN_DAS,0.0)/V_DAS;
double CASC = fmax(CEN_ASC,0.0)/V_ASC;
double iIM  = CIM /(CIM  + EC50_IM*SENS);
double iNIL = CNIL/(CNIL + EC50_NIL*SENS);
double iDAS = CDAS/(CDAS + EC50_DAS*SENS);
double iASC = CASC/(CASC + EC50_ASC*SENS);
double INH  = 1.0 - (1.0-iIM)*(1.0-iNIL)*(1.0-iDAS)*(1.0-iASC);
double LEUK = LM + RM;
double IS   = 100.0*LEUK/fmax(LEUK + MN, 1e-30);
double LOGIS= log10(fmax(IS, 1e-8));
double PHPOS= 100.0*(LP+RP)/fmax(LP+RP+PN, 1e-30);   // marrow Ph+ metaphases (%)
double WBC  = WBCN*(MN + LM + RM);
double ANC  = 0.57*WBC;
double LSC  = LQ + LA + RQ + RA;
double RFRAC= (RQ+RA)/fmax(LSC, 1e-30);
double QFRAC= (LQ+RQ)/fmax(LSC, 1e-30);

$CAPTURE CIM CNIL CDAS CASC INH IS LOGIS PHPOS WBC ANC LSC RFRAC QFRAC

$SET end = 365, delta = 1, rtol = 1e-8, atol = 1e-14, maxsteps = 200000
'

cml_model <- function(name = "cml_v2") {
  mcode(name, cml_code, quiet = TRUE)
}

## ---------------------------------------------------------------------------
## Dosing helper.  drug: "IM","NIL","DAS","ASC".  dose in mg per administration.
## ii in days (1 = QD, 0.5 = BID).  start/stop in days.
## ---------------------------------------------------------------------------
cml_cmt <- c(IM = 1, NIL = 3, DAS = 5, ASC = 7)
tki <- function(drug, dose, ii = 1, start = 0, stop = 365) {
  n <- floor((stop - start) / ii)
  if (n < 1 || dose <= 0) return(NULL)
  ev(cmt = cml_cmt[[drug]], amt = dose, ii = ii, addl = n - 1, time = start)
}
combine_ev <- function(...) {
  l <- Filter(Negate(is.null), list(...))
  if (length(l) == 0) return(NULL)
  Reduce(function(a, b) c(a, b), l)
}

## Standard regimens (first-line doses unless stated)
cml_regimens <- list(
  "Untreated"                      = function(T) NULL,
  "Imatinib 400 mg QD"             = function(T) tki("IM", 400, 1, 0, T),
  "Imatinib 800 mg/d (400 BID)"    = function(T) tki("IM", 400, 0.5, 0, T),
  "Nilotinib 300 mg BID"           = function(T) tki("NIL", 300, 0.5, 0, T),
  "Dasatinib 100 mg QD"            = function(T) tki("DAS", 100, 1, 0, T),
  "Asciminib 80 mg QD"             = function(T) tki("ASC", 80, 1, 0, T),
  "Asciminib 200 mg BID (T315I)"   = function(T) tki("ASC", 200, 0.5, 0, T),
  "Imatinib 5 y then stop (TFR)"   = function(T) tki("IM", 400, 1, 0, min(T, 5 * 365)),
  "Imatinib 4 y, half dose 1 y (DESTINY)" = function(T) combine_ev(
      tki("IM", 400, 1, 0, min(T, 4 * 365)), tki("IM", 200, 1, 4 * 365, min(T, 5 * 365)))
)

## Run one regimen for one (typical or individual) patient
run_cml <- function(mod, regimen = "Imatinib 400 mg QD", years = 5, pars = list(),
                    delta = 1, events = NULL) {
  T <- years * 365
  e <- if (!is.null(events)) events else cml_regimens[[regimen]](T)
  m <- if (length(pars)) param(mod, pars) else mod
  out <- if (is.null(e)) mrgsim(m, end = T, delta = delta) else
    mrgsim(m, events = e, end = T, delta = delta)
  out <- as.data.frame(out)
  out$regimen <- regimen
  out
}

## Load calibrated parameters when available
cml_load_params <- function(mod, file = NULL) {
  if (is.null(file)) {
    cand <- c("cml_calibrated_params.rds",
              file.path("chronic-myeloid-leukemia", "cml_calibrated_params.rds"))
    file <- cand[file.exists(cand)][1]
  }
  if (!is.na(file) && file.exists(file)) {
    cp <- readRDS(file)
    mod <- param(mod, cp$typical)
    attr(mod, "vp_omega") <- cp$omega
  }
  mod
}

## ---------------------------------------------------------------------------
## Demo: run only when executed as a script (not when sourced by the app)
## ---------------------------------------------------------------------------
if (sys.nframe() == 0) {
  mod <- cml_load_params(cml_model())
  cat("Compartments:", length(init(mod)), " | parameters:", length(param(mod)), "\n")
  regs <- names(cml_regimens)
  summ <- lapply(regs, function(r) {
    o <- run_cml(mod, r, years = 6, pars = if (grepl("T315I", r)) list(FR0 = 1e-3) else list())
    at <- function(d) o$IS[which.min(abs(o$time - d))]
    data.frame(regimen = r, IS_3mo = at(91), IS_12mo = at(365), IS_5y = at(1825),
               IS_6y = at(2190), WBC_1mo = o$WBC[which.min(abs(o$time - 30))])
  })
  print(do.call(rbind, summ), digits = 3, row.names = FALSE)
}
