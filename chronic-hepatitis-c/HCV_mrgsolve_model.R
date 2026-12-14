## ============================================================================
## Chronic Hepatitis C — QSP model, mrgsolve  (v2, validated 2026-12-14)
## ----------------------------------------------------------------------------
## v1 (2026-06-23) did not compile (20 compartments declared in both $CMT and
## $INIT). Patched, its viral rates (c = 22, delta = 0.08) were per-day values
## run on an hourly clock, so the UNTREATED patient lost 99.97 % of target cells
## in 24 h, reached ALT 7.7 million U/L and cleared HCV in 48 h; four of six DAA
## arms ended in NaN (pow() of a negative SOF-TP state). Doses were added
## straight into concentration states (no PK). v2 is a rebuild; see
## HCV_validation_report.md.
##
## Time unit: DAYS everywhere. Doses in mg (Peg-IFN in ug).
##
## 24 ODE states
##   PK (15) : SOF depot -> GS-331007 plasma -> SOF-TP effect site;
##             LDV, VEL, GLE, PIB (depot + central, 1-cpt, label-fitted);
##             RBV (depot + central); Peg-IFN-a2a (SC depot + central).
##   Virus (3): T  susceptible hepatocytes (fraction of the liver)
##              I  productively infected hepatocytes (absolute cells, N = 2e11)
##              V  serum HCV RNA (IU/mL, distribution volume 15 L)
##   Liver (6): ALT (U/L), HSC activation (A, 1 = untreated), Metavir fibrosis F,
##              cumulative HCC and decompensation hazards, haemoglobin (g/dL).
##
## Structure
##   * Target-cell-limited model with a refractory hepatocyte majority
##     (Neumann 1998; Dahari 2007 critical efficacy): T at baseline is
##     Tmax/R0, so treatment only clears virus if production efficacy
##     exceeds eps_c = 1 - 1/R0 (IFN era) or blocks replication (DAA era).
##   * Drug effect as additive log10 blocks of intracellular replication
##     (Bliss independence): L = sum Lmax_i * C_i/(C_i + EC50_i);
##     eps = 1 - 10^-min(L, LPMAX = 3) reduces virion release (first phase).
##   * Non-cytolytic cure of infected cells (intracellular RNA loss; Guedj
##     2013 multiscale model) at rate RHO * L^4/(L^4 + L50^4): needs a deep
##     replication block, so it dominates the DAA second phase but is small
##     for Peg-IFN (L ~ 1). Cured cells return to T.
##   * Extinction: new infections are multiplied by I^2/(I^2 + 1), so the
##     mean-field model cannot regrow from < 1 infected cell in the whole
##     liver. SVR12 = serum RNA < 15 IU/mL 12 weeks after the last dose.
##   * Untreated T, I, V, ALT, A and Hb are an exact steady state (beta, s
##     and p are solved per patient); only F and the two hazards evolve.
## ============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

hcv_code <- '
$PROB HCV QSP v2 (days)

$PARAM @annotated
// ---- individual / baseline ------------------------------------------------
LV0    : 6.4    : Baseline log10 HCV RNA (IU/mL)
FI0    : 0.10   : Infected fraction of hepatocytes at baseline (scales with LV0 in hcv_pop)
DELTA  : 0.14   : Infected-cell loss (/d; Neumann 1998 median)
R0     : 6      : Basic reproductive number (Tmax/T0; assumption)
RHO    : 0.55   : Max non-cytolytic cure rate of infected cells (/d; fitted ION-3)
RHOM   : 1      : Individual/genotype/disease multiplier on RHO
GT     : 1      : Genotype (1, 2 or 3)
RAS    : 0      : Baseline NS5A resistance-associated substitution (0/1)
DECOMP : 0      : Decompensated cirrhosis (CTP B) flag
F0     : 1.0    : Baseline Metavir fibrosis
KFI    : 1      : Individual multiplier on fibrogenesis
KRI    : 1      : Individual multiplier on fibrosis regression
LIFNI  : 1      : Individual multiplier on Peg-IFN log block (IFN sensitivity)
ALTB   : 80     : Baseline ALT (U/L)
HB0    : 14.5   : Baseline haemoglobin (g/dL)
// ---- virology -------------------------------------------------------------
NHEP   : 2e11   : Hepatocytes in the liver
VD     : 15000  : HCV RNA distribution volume (mL; extracellular fluid)
CV     : 6.2    : Virion clearance (/d; t1/2 2.7 h, Neumann 1998)
DT     : 0.02   : Susceptible-hepatocyte replacement rate (/d; assumption)
KEXT   : 1      : Extinction scale (cells)
LPMAX  : 3      : Max log10 block of virion release (Guedj 2013: 99-99.9 %; assumption)
L50    : 3      : Replication log-block giving half-maximal cure (assumption)
HCURE  : 4      : Steepness of cure vs log-block (assumption)
G3SOF  : 0.5625  : SOF log-block multiplier in genotype 3 (fitted FISSION GT3)
CRHO   : 0.3766  : RHO multiplier in decompensated cirrhosis (fitted ASTRAL-4)
// ---- drug PD (log10 block of replication) ----------------------------------
LSOF   : 3.625   : SOF max log block (fitted FISSION GT2)
ECSOF  : 60     : SOF effect-site EC50 (ng/mL GS-331007 units)
LNS5A  : 3.5    : NS5A inhibitor max log block (LDV, VEL, PIB; assumption)
LGLE   : 3.5    : Glecaprevir max log block (assumption)
ECLDV  : 15     : LDV EC50 (ng/mL total plasma)
ECVEL  : 6      : VEL EC50 (ng/mL)
ECGLE  : 10     : GLE EC50 (ng/mL)
ECPIB  : 3      : PIB EC50 (ng/mL)
LDVG3  : 1000   : LDV EC50 fold-shift in genotype 3 (replicon data)
RASF   : 100    : NS5A EC50 fold-shift with a baseline NS5A RAS
LRBV   : 0.5    : RBV max log block (assumption; Pawlotsky 2004)
ECRBV  : 1.0    : RBV EC50 (ug/mL)
LIFN1  : 0.7641   : Peg-IFN max log block, genotype 1 (fitted Fried 2002 GT1)
LIFN23 : 1.882   : Peg-IFN max log block, genotype 2/3 (fitted FISSION PR GT2)
ECIFN  : 5      : Peg-IFN EC50 (ng/mL)
// ---- PK (label-fitted, apparent oral parameters) ---------------------------
SKA    : 12     : SOF absorption + conversion to GS-331007 (/d)
SCL    : 738    : GS-331007 CL/F (L/d, per mg SOF)
SVV    : 1200   : GS-331007 V/F (L)
KE0S   : 0.924  : SOF-TP effect-site equilibration (/d; t1/2 18 h, assumption)
LKA    : 6      : LDV absorption (/d)
LCL    : 296    : LDV CL/F (L/d)
LVV    : 836    : LDV V/F (L)
VKA    : 24     : VEL absorption (/d)
VCL    : 808    : VEL CL/F (L/d)
VVV    : 729    : VEL V/F (L)
GKA    : 30     : GLE absorption (/d)
GCL    : 1500   : GLE CL/F (L/d)
GVV    : 541    : GLE V/F (L)
PKA    : 24     : PIB absorption (/d)
PCL    : 2014   : PIB CL/F (L/d)
PVV    : 1574   : PIB V/F (L)
RKA    : 30     : RBV absorption (/d)
RCL    : 440    : RBV CL/F (L/d)
RVV    : 7870   : RBV V/F (L; multiple-dose t1/2 12.4 d)
IKA    : 0.455  : Peg-IFN SC absorption (/d; as CHB model)
ICL    : 1.198  : Peg-IFN CL/F (L/d)
IV     : 7.156  : Peg-IFN V/F (L)
// ---- liver -----------------------------------------------------------------
ALTN   : 25     : ALT with no infection (U/L)
KALT   : 0.354  : ALT turnover (/d; t1/2 47 h)
KHSC   : 0.023  : HSC activation turnover (/d; t1/2 30 d, assumption)
KF     : 0.000364 : Fibrogenesis (Metavir/d at A = 1; 0.133/y, Poynard 1997)
KR     : 0.0001083 : Fibrosis regression (/d at A = 0; fitted D Ambrosio 2012)
HHCC   : 0.02753 : HCC hazard at F = 4, untreated (/y; fitted van der Meer 2012)
HDEC   : 0.04138 : Decompensation hazard at F = 4, untreated (/y; fitted van der Meer 2012)
BFH    : 1.10   : log HCC hazard per Metavir unit (assumption, ~3x per stage)
BFD    : 1.61   : log decompensation hazard per Metavir unit (assumption, ~5x per stage)
RESH   : 0.30   : Residual HCC hazard with no inflammation (assumption)
RESD   : 0.10   : Residual decompensation hazard with no inflammation (assumption)
HBK    : 0.025  : Effective Hb turnover (/d; assumption, incl. EPO compensation)
HBE    : 0.30   : Max RBV haemolysis (fractional increase in Hb loss; assumption)
HBEC   : 2.0    : RBV EC50 for haemolysis (ug/mL)

$CMT @annotated
SOFD : SOF depot (mg)
SOFC : GS-331007 plasma (mg SOF-equivalent)
SOFE : SOF-TP effect site (ng/mL GS-331007 units)
LDVD : LDV depot (mg)
LDVC : LDV central (mg)
VELD : VEL depot (mg)
VELC : VEL central (mg)
GLED : GLE depot (mg)
GLEC : GLE central (mg)
PIBD : PIB depot (mg)
PIBC : PIB central (mg)
RBVD : RBV depot (mg)
RBVC : RBV central (mg)
IFNSC : Peg-IFN SC depot (ug)
IFNC : Peg-IFN central (ug)
T    : Susceptible hepatocytes (fraction of NHEP)
I    : Infected hepatocytes (cells)
V    : Serum HCV RNA (IU/mL)
ALT  : ALT (U/L)
A    : HSC activation (1 = untreated)
F    : Metavir fibrosis (0-4)
CHCC : Cumulative HCC hazard
CDEC : Cumulative decompensation hazard
HB   : Haemoglobin (g/dL)

$GLOBAL
double rho_i, BETA, SS, PROD, LIFN, ECL, ECV, ECP;

$MAIN
double I0  = FI0 * NHEP;
double V0  = pow(10.0, LV0);
rho_i = RHO * RHOM * (DECOMP > 0 ? CRHO : 1.0);
double T0  = (1.0 - FI0) / R0;          // susceptible fraction; Tmax = 1 - FI0
double g0  = I0 * I0 / (I0 * I0 + KEXT * KEXT);
BETA = DELTA * I0 / (V0 * T0 * NHEP * g0);   // per (IU/mL) per day
SS   = DT * T0 + DELTA * I0 / NHEP;          // susceptible supply (/d)
PROD = CV * V0 * VD / I0;                     // IU per infected cell per day
LIFN = (GT == 1 ? LIFN1 : LIFN23) * LIFNI;
ECL  = ECLDV * (GT == 3 ? LDVG3 : 1.0) * (RAS > 0 ? RASF : 1.0);
ECV  = ECVEL * (RAS > 0 ? RASF : 1.0);
ECP  = ECPIB * (RAS > 0 ? RASF : 1.0);
T_0   = T0;
I_0   = I0;
V_0   = V0;
ALT_0 = ALTB;
A_0   = 1.0;
F_0   = F0;
HB_0  = HB0;

$ODE
double Cs = SOFC / SVV * 1000.0;   // ng/mL
double Cl = LDVC / LVV * 1000.0;
double Cv = VELC / VVV * 1000.0;
double Cg = GLEC / GVV * 1000.0;
double Cp = PIBC / PVV * 1000.0;
double Cr = RBVC / RVV;            // ug/mL
double Ci = IFNC / IV;             // ng/mL
double Ce = SOFE > 0 ? SOFE : 0;
double cl = Cl > 0 ? Cl : 0;
double cv = Cv > 0 ? Cv : 0;
double cg = Cg > 0 ? Cg : 0;
double cp = Cp > 0 ? Cp : 0;
double cr = Cr > 0 ? Cr : 0;
double ci = Ci > 0 ? Ci : 0;
double Lsof = LSOF * (GT == 3 ? G3SOF : 1.0) * Ce / (Ce + ECSOF);
double Lns5a = LNS5A * (cl / (cl + ECL) + cv / (cv + ECV) + cp / (cp + ECP));
if (Lns5a > LNS5A) Lns5a = LNS5A;        // one NS5A target: no stacking of two NS5A drugs
double Lgle = LGLE * cg / (cg + ECGLE);
double Lrbv = LRBV * cr / (cr + ECRBV);
double Lifn = LIFN * ci / (ci + ECIFN);
double Ltot = Lsof + Lns5a + Lgle + Lrbv + Lifn;
double eps  = 1.0 - pow(10.0, -(Ltot < LPMAX ? Ltot : LPMAX));
double cure = rho_i * pow(Ltot, HCURE) / (pow(Ltot, HCURE) + pow(L50, HCURE));
double Ip = I > 0 ? I : 0;
double Vp = V > 0 ? V : 0;
double Tp = T > 0 ? T : 0;
double g  = Ip * Ip / (Ip * Ip + KEXT * KEXT);
double inf_flux = BETA * Vp * Tp * NHEP * g;     // cells/d

dxdt_SOFD = -SKA * SOFD;
dxdt_SOFC =  SKA * SOFD - SCL / SVV * SOFC;
dxdt_SOFE =  KE0S * (Cs - SOFE);
dxdt_LDVD = -LKA * LDVD;
dxdt_LDVC =  LKA * LDVD - LCL / LVV * LDVC;
dxdt_VELD = -VKA * VELD;
dxdt_VELC =  VKA * VELD - VCL / VVV * VELC;
dxdt_GLED = -GKA * GLED;
dxdt_GLEC =  GKA * GLED - GCL / GVV * GLEC;
dxdt_PIBD = -PKA * PIBD;
dxdt_PIBC =  PKA * PIBD - PCL / PVV * PIBC;
dxdt_RBVD = -RKA * RBVD;
dxdt_RBVC =  RKA * RBVD - RCL / RVV * RBVC;
dxdt_IFNSC = -IKA * IFNSC;
dxdt_IFNC  =  IKA * IFNSC - ICL / IV * IFNC;

dxdt_T = SS - DT * Tp - inf_flux / NHEP + cure * Ip / NHEP;
dxdt_I = inf_flux - (DELTA + cure) * Ip;
dxdt_V = PROD * (1.0 - eps) * Ip / VD - CV * Vp;

double infl = Ip / (FI0 * NHEP);
dxdt_ALT = KALT * (ALTN + (ALTB - ALTN) * infl - ALT);
dxdt_A   = KHSC * (infl - A);
double Ap = A > 0 ? A : 0;
double cap = 1.0 - pow(F / 4.0, 20.0);
dxdt_F   = KF * KFI * Ap * cap - KR * KRI * (1.0 - (Ap < 1 ? Ap : 1)) * F;
double resH = RESH + (1.0 - RESH) * (Ap < 1 ? Ap : 1);
double resD = RESD + (1.0 - RESD) * (Ap < 1 ? Ap : 1);
dxdt_CHCC = HHCC / 365.0 * exp(BFH * (F - 4.0)) * resH;
dxdt_CDEC = HDEC / 365.0 * exp(BFD * (F - 4.0)) * resD * (DECOMP > 0 ? 0 : 1);
dxdt_HB   = HBK * HB0 - HBK * HB * (1.0 + HBE * cr / (cr + HBEC));

$TABLE
double Vt = V > 0 ? V : 0;
capture LOGV  = log10(Vt + 1e-3);
capture DETECT = Vt >= 15 ? 1.0 : 0.0;
capture LOGI  = log10((I > 0 ? I : 0) + 1e-3);
capture C_GS7 = SOFC / SVV * 1000.0;
capture C_LDV = LDVC / LVV * 1000.0;
capture C_VEL = VELC / VVV * 1000.0;
capture C_GLE = GLEC / GVV * 1000.0;
capture C_PIB = PIBC / PVV * 1000.0;
capture C_RBV = RBVC / RVV;
capture C_IFN = IFNC / IV;
capture P_HCC = 1.0 - exp(-CHCC);
capture P_DEC = 1.0 - exp(-CDEC);
'

hcv_mod <- mcode("hcv_qsp_v2", hcv_code, quiet = TRUE,
                 atol = 1e-30, rtol = 1e-9, maxsteps = 200000, hmax = 0.5)

## ----------------------------------------------------------------------------
## Regimens (doses in mg; Peg-IFN in ug)
## ----------------------------------------------------------------------------
HCV_DRUGS <- list(
  SOF = list(cmt = "SOFD", amt = 400, ii = 1),
  LDV = list(cmt = "LDVD", amt = 90,  ii = 1),
  VEL = list(cmt = "VELD", amt = 100, ii = 1),
  GLE = list(cmt = "GLED", amt = 300, ii = 1),
  PIB = list(cmt = "PIBD", amt = 120, ii = 1),
  RBV = list(cmt = "RBVD", amt = 1100, ii = 1),   # 1000-1200 mg/d weight-based (BID in practice;
  RBV800 = list(cmt = "RBVD", amt = 800, ii = 1),  #  t1/2 12 d, so daily dosing gives the same exposure)
  PEG = list(cmt = "IFNSC", amt = 180, ii = 7)
)

#' Build an event object for a list of drug names over `weeks` of therapy.
hcv_regimen <- function(drugs, weeks, start = 0) {
  if (length(drugs) == 0 || weeks <= 0) return(NULL)
  evs <- lapply(drugs, function(d) {
    x <- HCV_DRUGS[[d]]
    n <- round(weeks * 7 / x$ii)
    ev(cmt = x$cmt, amt = x$amt, ii = x$ii, addl = n - 1, time = start)
  })
  Reduce(`+`, evs)
}

HCV_SCENARIOS <- list(
  "Untreated"                       = list(drugs = character(0), weeks = 0),
  "SOF/LDV 12 wk (GT1)"             = list(drugs = c("SOF", "LDV"), weeks = 12),
  "SOF/LDV 8 wk (GT1, VL < 6M)"     = list(drugs = c("SOF", "LDV"), weeks = 8),
  "SOF/VEL 12 wk (pangenotypic)"    = list(drugs = c("SOF", "VEL"), weeks = 12),
  "GLE/PIB 8 wk (pangenotypic)"     = list(drugs = c("GLE", "PIB"), weeks = 8),
  "SOF/VEL + RBV 12 wk (decomp.)"   = list(drugs = c("SOF", "VEL", "RBV"), weeks = 12),
  "SOF + RBV 24 wk (GT3, historic)" = list(drugs = c("SOF", "RBV"), weeks = 24),
  "Peg-IFN/RBV 48 wk (GT1, historic)" = list(drugs = c("PEG", "RBV"), weeks = 48),
  "Peg-IFN/RBV 24 wk (GT2/3, historic)" = list(drugs = c("PEG", "RBV800"), weeks = 24)
)

## ----------------------------------------------------------------------------
## Virtual population
## ----------------------------------------------------------------------------
HCV_POP <- list(LV_MEAN = 6.4, LV_SD = 0.6, FI_REF = 0.10, FI_SLOPE = 0.5,
                W_DELTA = 0.6, W_RHO = 0.5, W_IFN = 0.45, W_KF = 0.270, W_KR = 1.0,
                RAS_PREV = 0.12)

#' Virtual cohort. gt = genotype; cirr = fraction with compensated cirrhosis;
#' decomp = decompensated (CTP B) cohort; lv_mean = mean baseline log10 RNA.
hcv_pop <- function(n, gt = 1, cirr = 0.15, decomp = FALSE, lv_mean = HCV_POP$LV_MEAN,
                    lv_sd = HCV_POP$LV_SD, ras_prev = HCV_POP$RAS_PREV, seed = 1) {
  set.seed(seed)
  P <- HCV_POP
  lv <- rnorm(n, lv_mean, lv_sd)
  fi <- pmin(0.5, P$FI_REF * 10^(P$FI_SLOPE * (lv - 6.4)))
  cz <- runif(n) < cirr | decomp
  f0 <- ifelse(cz, 4, sample(c(0, 1, 2, 3), n, TRUE, c(0.15, 0.4, 0.3, 0.15)))
  data.frame(ID = seq_len(n), LV0 = lv, FI0 = fi, GT = gt,
             DELTA = 0.14 * exp(rnorm(n, 0, P$W_DELTA)),
             RHOM = exp(rnorm(n, 0, P$W_RHO)),
             LIFNI = exp(rnorm(n, 0, P$W_IFN)),
             RAS = as.numeric(runif(n) < ras_prev),
             DECOMP = as.numeric(decomp), F0 = f0,
             KFI = exp(rnorm(n, 0, P$W_KF)), KRI = exp(rnorm(n, 0, P$W_KR)),
             ALTB = pmin(300, 80 * exp(rnorm(n, 0, 0.5))))
}

#' Run a regimen for a data frame of patients; returns the simulation output.
hcv_run <- function(pat, drugs, weeks, follow_wk = 12, delta = 1, end = NULL, mod = hcv_mod) {
  if (is.null(end)) end <- (weeks + follow_wk) * 7
  reg <- hcv_regimen(drugs, weeks)
  if (is.null(reg)) {
    out <- mrgsim(mod, idata = pat, end = end, delta = delta, obsonly = TRUE)
  } else {
    out <- mrgsim(mod, idata = pat, events = reg, end = end, delta = delta, obsonly = TRUE)
  }
  as.data.frame(out)
}

#' SVR12 per patient: serum RNA < 15 IU/mL 12 weeks after the last dose.
hcv_svr <- function(pat, drugs, weeks, mod = hcv_mod, cores = getOption("hcv.cores", 1)) {
  tend <- (weeks + 12) * 7
  if (cores > 1 && nrow(pat) >= 40) {
    sp <- split(pat, cut(seq_len(nrow(pat)), cores, labels = FALSE))
    return(do.call(rbind, parallel::mclapply(sp, hcv_svr, drugs = drugs, weeks = weeks, mod = mod,
                                             cores = 1, mc.cores = cores)))
  }
  out <- hcv_run(pat, drugs, weeks, end = tend, delta = tend / 4, mod = mod)
  last <- out[out$time == tend, ]
  last <- last[!duplicated(last$ID, fromLast = TRUE), ]
  data.frame(ID = last$ID, SVR = as.numeric(last$V < 15), LOGV = last$LOGV)
}

hcv_untreated_drift <- function(years = 10, mod = hcv_mod) {
  p <- hcv_pop(20, cirr = 0.2)
  out <- hcv_run(p, character(0), 0, end = 365 * years, delta = 365 * years / 2, mod = mod)
  ini <- out[out$time == 0, ]; fin <- out[out$time == 365 * years, ]
  rel <- function(a, b) max(abs(a - b) / pmax(abs(a), 1e-12))
  c(T = rel(ini$T, fin$T), I = rel(ini$I, fin$I), V = rel(ini$V, fin$V),
    ALT = rel(ini$ALT, fin$ALT), A = rel(ini$A, fin$A), HB = rel(ini$HB, fin$HB))
}

if (sys.nframe() == 0) {
  cat("HCV QSP v2 compiled:", length(names(init(hcv_mod))), "ODE states\n")
  print(signif(hcv_untreated_drift(), 3))
  p1 <- data.frame(ID = 1, LV0 = 6.4, FI0 = 0.1)
  for (nm in names(HCV_SCENARIOS)[-1]) {
    s <- HCV_SCENARIOS[[nm]]
    p1$GT <- if (grepl("GT3", nm)) 3 else if (grepl("GT2/3", nm)) 2 else 1
    p1$DECOMP <- as.numeric(grepl("decomp", nm))
    r <- hcv_svr(p1, s$drugs, s$weeks)
    cat(sprintf("%-38s typical patient (GT%g): log10 RNA at SVR12 visit %6.2f  SVR=%d\n", nm, p1$GT, r$LOGV, r$SVR))
  }
}
