##############################################################################
# Chronic myeloid leukaemia (CML) QSP model — v2 (validated 2026-12-15)
#
# Time unit: DAY. Doses in mg, concentrations in mg/L (= ug/mL).
# Cell states are relative: total LSC at diagnosis = 1, L1/L2 at diagnosis = 1,
# mature cells (L3, Y3, R3) in 10^9/L of blood.
#
# 22 ODE states
#   PK (8)        IMG/IMC imatinib, NIG/NIC nilotinib, DAG/DAC dasatinib,
#                 ASG/ASC asciminib (oral depot + central, 1-compartment)
#   Normal (3)    Y0 stem/progenitor pool, Y1 progenitors, Y3 mature (10^9/L)
#   CML WT (5)    Q quiescent LSC, P cycling LSC, L1 progenitors,
#                 L2 differentiated precursors, L3 mature (10^9/L)
#   T315I (4)     R0 LSC, R1, R2, R3 (insensitive to ATP-site TKIs)
#   Immune (1)    E  anti-leukaemic effector activity (1 = diagnosis)
#   Hazard (1)    CH cumulative hazard of transformation to AP/BC
#
# Structure
#   * Leukaemic hierarchy and turnover rates d0..d3 from Michor 2005 (Nature,
#     PMID 15988530): d1 = 0.008/d (progenitors), d2 = 0.05/d (differentiated),
#     d3 = 1/d (mature). TKIs block BCR-ABL-driven production (a_x, b_x scaled
#     by 1 - INH), so BCR-ABL falls biphasically at slopes ~d2 then ~d1.
#   * LSCs split into cycling (P) and quiescent (Q) pools (Holyoake 1999,
#     Roeder 2006). Only cycling LSCs are killed by TKI (kIP*INH): this gives
#     the slow third slope of Tang 2011 and LSC persistence (Corbin 2011).
#   * Every untreated rate that closes the diagnosis steady state is DERIVED in
#     $MAIN (kPQ, niche feedback pX, production a_x b_x c_x, normal suppression
#     sX, immune production pE), so t = 0 is an exact fixed point of the
#     untreated wild-type system.
#   * Normal haematopoiesis is suppressed by the leukaemic precursor mass
#     (L2 + R2) and recovers when TKI clears it.
#   * BCR-ABL1 (IS %) = 100 * (L3 + R3) / (L3 + R3 + 2*Y3): leukaemic cells
#     carry one BCR-ABL1 and one ABL1 allele, normal cells two ABL1 alleles.
#   * Immune window (Hahnel 2020, PMID 32041835): effector expansion is
#     maximal when BCR-ABL is near KE (around MR4) and is suppressed at high
#     load. Effectors kill LSCs. This is what makes TFR possible.
#   * Progression to AP/BC: hazard proportional to the leukaemic progenitor
#     mass (L1 + R1), i.e. to the number of BCR-ABL-active dividing cells.
#   * Kinase inhibition INH: Emax=1 Hill(n=1) on total plasma concentration,
#     drug-specific EC50 x patient potency multiplier POT (log-normal in the
#     virtual population: OCT1, adherence, clone sensitivity). Combinations
#     are Bliss-independent. T315I is hit by asciminib only (EC50 x FT315).
#
# Calibration: cml_calibrate.R (writes cml_calibrated_params.rds); checks:
# cml_validate.R. Fitted values are written back into $PARAM below.
##############################################################################

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

CML_DIR <- if (file.exists("cml_mrgsolve_model.R")) "." else
  if (file.exists("chronic-myeloid-leukemia/second_build/cml_mrgsolve_model.R")) "chronic-myeloid-leukemia/second_build" else "."

cml_code <- '
$PROB CML QSP v2 — Michor hierarchy + quiescent LSC + T315I + immune window + 4 TKIs (time: day)

$PARAM @annotated
// ---- Leukaemic hierarchy (Michor 2005) ----
D0    : 0.003  : LSC death (1/d), Michor 2005
D1    : 0.0173   : progenitor turnover (1/d) (fitted; Michor 2005: 0.008)
D2    : 0.05   : differentiated-cell turnover (1/d), Michor 2005 first slope
D3    : 1.0    : mature-cell turnover (1/d), Michor 2005
RX    : 0.02   : LSC self-renewal at an empty niche (1/d) (assumption; LSC doubling ~60 d when the niche is empty)
ERX   : 0.6    : BCR-ABL-dependent share of LSC self-renewal (assumption: on full TKI RX -> 0.008/d, Michor 2005)
FC    : 0.5    : cycling fraction of LSCs at diagnosis (assumption)
KQP   : 0.005  : quiescent -> cycling activation (1/d) (assumption, Roeder 2006 order)
KIP   : 0.000408 : max TKI kill of cycling LSCs (1/d) (fitted)
KD2   : 0.0637     : max TKI-induced apoptosis of BCR-ABL+ precursors L2 (1/d) (fitted)
WBC0  : 100    : WBC at diagnosis (10^9/L)
// ---- Normal haematopoiesis ----
WBCN  : 6.5    : healthy mature WBC (10^9/L)
FN0   : 0.30   : normal (Ph-) output at diagnosis, fraction of healthy (assumption; IS0 ~96 %)
RN    : 0.15   : normal pool regeneration rate (1/d) (assumption)
DN1   : 0.10   : normal progenitor turnover (1/d) (assumption)
DN3   : 1.0    : normal mature turnover (1/d)
// ---- Immune window (Hahnel 2020 structure) ----
KE    : 1e-4   : BCR-ABL fraction at which effector stimulation peaks (MR4)
ME    : 0.10   : max effector expansion rate (1/d) (assumption)
DE    : 0.02   : effector turnover (1/d) (assumption)
EMAX  : 30     : effector ceiling, x baseline (assumption)
KEK   : 0.00155 : LSC kill per unit effector above baseline (1/d) (fitted)
IMM   : 1      : patient immune-strength multiplier (virtual population)
// ---- Progression ----
HBC   : 4.30e-4 : AP/BC hazard per unit progenitor mass (1/d) (fitted)
// ---- T315I clone ----
FR0   : 0      : T315I fraction of LSCs at diagnosis
FT315 : 22.3           : asciminib EC50 shift for T315I (fitted)
// ---- Pharmacokinetics (1/d, L/d, L) ----
KA_IM : 16.8   : imatinib ka (0.7/h; tmax 2-4 h)
CL_IM : 264    : imatinib CL/F (11 L/h)
V_IM  : 290    : imatinib V/F (t1/2 18 h)
KA_NI : 9.6    : nilotinib ka (0.4/h; tmax 3 h)
CL_NI : 504    : nilotinib CL/F (21 L/h)
V_NI  : 515    : nilotinib V/F (t1/2 17 h)
KA_DA : 28.8   : dasatinib ka (1.2/h; tmax 0.5-1 h)
CL_DA : 6000   : dasatinib CL/F (250 L/h)
V_DA  : 1300   : dasatinib V/F (t1/2 3.6 h)
KA_AS : 19.2   : asciminib ka (0.8/h)
CL_AS : 158    : asciminib CL/F (6.6 L/h; popPK 6.84)
V_AS  : 60     : asciminib V/F (t1/2 6.3 h)
// ---- Pharmacodynamics (total plasma mg/L) ----
EC_IM : 0.0876   : imatinib EC50 (fitted)
EC_NI : 0.0334   : nilotinib EC50 (fitted)
EC_DA : 1.13e-04 : dasatinib EC50 (fitted)
EC_AS : 0.00549 : asciminib EC50 (fitted)
POT   : 1      : patient EC50 multiplier (virtual population)
// ---- Optional precomputed inhibition (virtual-population runs) ----
// INHA < 0: inhibition from the PK states. INHA >= 0: dosing-interval-averaged
// inhibition INHA (WT) / INHRA (T315I) before TSW, INHB / INHRB from TSW to
// TOFF, none after TOFF.
INHA  : -1     : averaged WT inhibition, phase A
INHRA : 0      : averaged T315I inhibition, phase A
INHB  : 0      : averaged WT inhibition, phase B
INHRB : 0      : averaged T315I inhibition, phase B
TSW   : 1e9    : switch time A -> B (d)
TOFF  : 1e9    : stop time (d)

$CMT @annotated
IMG : imatinib gut (mg)
IMC : imatinib central (mg)
NIG : nilotinib gut (mg)
NIC : nilotinib central (mg)
DAG : dasatinib gut (mg)
DAC : dasatinib central (mg)
ASG : asciminib gut (mg)
ASC : asciminib central (mg)
Y0  : normal stem/progenitor pool (1 = healthy)
Y1  : normal progenitors (1 = healthy)
Y3  : normal mature cells (10^9/L)
Q   : quiescent CML LSC
P   : cycling CML LSC
L1  : CML progenitors
L2  : CML differentiated precursors
L3  : CML mature cells (10^9/L)
R0  : T315I LSC
R1  : T315I progenitors
R2  : T315I precursors
R3  : T315I mature cells (10^9/L)
E   : immune effector activity
CH  : cumulative AP/BC hazard

$MAIN
// ---- diagnosis steady state (derived) ----
double Pdx = FC;
double Qdx = 1.0 - FC;
double KPQ = (KQP + D0) * Qdx / Pdx;
double PHIdx = (D0 + KPQ - KQP * Qdx / Pdx) / RX;
double PX = (1.0 / PHIdx - 1.0);
double Y3dx = WBCN * FN0;
double L3dx = WBC0 - Y3dx;
double AX = D1 / Pdx;
double BX = D2;
double CX = D3 * L3dx;
double SX = 1.0 / FN0 - 1.0;
double AN = DN1;
double CN = DN3 * WBCN;
double Bdx = L3dx / (L3dx + 2.0 * Y3dx);
double Gdx = 2.0 * KE * Bdx / (KE * KE + Bdx * Bdx);
double PE = DE - ME * IMM * Gdx * (1.0 - 1.0 / EMAX);
double KRL = RX * PHIdx - D0;   // T315I LSC: neutral fitness at diagnosis

Q_0  = Qdx * (1.0 - FR0);
P_0  = Pdx * (1.0 - FR0);
L1_0 = 1.0 * (1.0 - FR0);
L2_0 = 1.0 * (1.0 - FR0);
L3_0 = L3dx * (1.0 - FR0);
R0_0 = FR0;
R1_0 = FR0;
R2_0 = FR0;
R3_0 = L3dx * FR0;
Y0_0 = FN0;
Y1_0 = FN0;
Y3_0 = Y3dx;
E_0  = 1.0;

$ODE
double Cim = IMC / V_IM;
double Cni = NIC / V_NI;
double Cda = DAC / V_DA;
double Cas = ASC / V_AS;
double Iim = Cim / (Cim + EC_IM * POT);
double Ini = Cni / (Cni + EC_NI * POT);
double Ida = Cda / (Cda + EC_DA * POT);
double Ias = Cas / (Cas + EC_AS * POT);
double INH  = 1.0 - (1.0 - Iim) * (1.0 - Ini) * (1.0 - Ida) * (1.0 - Ias);
double INHR = Cas / (Cas + EC_AS * POT * FT315);
if (INHA >= 0) {
  if (SOLVERTIME >= TOFF) { INH = 0; INHR = 0; }
  else if (SOLVERTIME < TSW) { INH = INHA; INHR = INHRA; }
  else { INH = INHB; INHR = INHRB; }
}

dxdt_IMG = -KA_IM * IMG;
dxdt_IMC =  KA_IM * IMG - CL_IM / V_IM * IMC;
dxdt_NIG = -KA_NI * NIG;
dxdt_NIC =  KA_NI * NIG - CL_NI / V_NI * NIC;
dxdt_DAG = -KA_DA * DAG;
dxdt_DAC =  KA_DA * DAG - CL_DA / V_DA * DAC;
dxdt_ASG = -KA_AS * ASG;
dxdt_ASC =  KA_AS * ASG - CL_AS / V_AS * ASC;

double PHI  = 1.0 / (1.0 + PX * (P + Q + R0));
double KILL = KEK * fmax(E - 1.0, 0.0);   // only effector activity above the diagnosis level kills

dxdt_Q  = KPQ * P - KQP * Q - D0 * Q - KILL * Q;
dxdt_P  = RX * (1.0 - ERX * INH) * PHI * P - D0 * P - KPQ * P + KQP * Q - KILL * P - KIP * INH * P;
dxdt_L1 = AX * (1.0 - INH) * P - D1 * L1;
dxdt_L2 = BX * (1.0 - INH) * L1 - D2 * L2 - KD2 * INH * L2;
dxdt_L3 = CX * L2 - D3 * L3;

dxdt_R0 = RX * (1.0 - ERX * INHR) * PHI * R0 - D0 * R0 - KRL * R0 - KILL * R0 - KIP * INHR * R0;
dxdt_R1 = AX * FC * (1.0 - INHR) * R0 - D1 * R1;
dxdt_R2 = BX * (1.0 - INHR) * R1 - D2 * R2 - KD2 * INHR * R2;
dxdt_R3 = CX * R2 - D3 * R3;

double SUP = 1.0 + SX * (L2 + R2);
dxdt_Y0 = RN * Y0 * (1.0 - Y0 * SUP);
dxdt_Y1 = AN * Y0 - DN1 * Y1;
dxdt_Y3 = CN * Y1 - DN3 * Y3;

double LEUK = L3 + R3;
double B    = LEUK / (LEUK + 2.0 * Y3 + 1e-12);
double G    = 2.0 * KE * B / (KE * KE + B * B);
dxdt_E  = PE - DE * E + ME * IMM * G * E * (1.0 - E / EMAX);

dxdt_CH = HBC * (L1 + R1);

$TABLE
double LEUKt = L3 + R3;
capture IS    = 100.0 * LEUKt / (LEUKt + 2.0 * Y3 + 1e-12);
capture LOGIS = log10(fmax(IS, 1e-6));
capture WBC   = LEUKt + Y3;
capture LSC   = P + Q + R0;
capture QFRAC = Q / fmax(P + Q, 1e-30);
capture RFRAC = R3 / fmax(LEUKt, 1e-30);
capture PFS   = exp(-CH);
capture C_IM  = IMC / V_IM * 1000.0;   // ng/mL
capture C_NI  = NIC / V_NI * 1000.0;
capture C_DA  = DAC / V_DA * 1000.0;
capture C_AS  = ASC / V_AS * 1000.0;
double cim = IMC / V_IM;
double cni = NIC / V_NI;
double cda = DAC / V_DA;
double cas = ASC / V_AS;
double i1 = cim / (cim + EC_IM * POT);
double i2 = cni / (cni + EC_NI * POT);
double i3 = cda / (cda + EC_DA * POT);
double i4 = cas / (cas + EC_AS * POT);
capture INHIB  = 1.0 - (1.0 - i1) * (1.0 - i2) * (1.0 - i3) * (1.0 - i4);
capture INHIBR = cas / (cas + EC_AS * POT * FT315);
if (INHA >= 0) {
  if (TIME >= TOFF) { INHIB = 0; INHIBR = 0; }
  else if (TIME < TSW) { INHIB = INHA; INHIBR = INHRA; }
  else { INHIB = INHB; INHIBR = INHRB; }
}
'

cml_mod <- function() {
  mcode_cache <- file.path(tempdir(), "cml_v2")
  dir.create(mcode_cache, showWarnings = FALSE)
  mcode("cml_v2", cml_code, project = mcode_cache, quiet = TRUE) %>%
    update(atol = 1e-12, rtol = 1e-7, maxsteps = 1e6)
}

# Apply calibrated parameters (if the calibration file exists)
cml_load <- function(mod = cml_mod()) {
  f <- file.path(CML_DIR, "cml_calibrated_params.rds")
  if (file.exists(f)) {
    cal <- readRDS(f)
    mod <- param(mod, cal$typical)
  }
  mod
}

# ---- Dosing --------------------------------------------------------------
# regimen: list of drug blocks list(drug, mg, ii (days), start, end (days))
CML_CMT <- c(imatinib = "IMG", nilotinib = "NIG", dasatinib = "DAG", asciminib = "ASG")
cml_events <- function(blocks) {
  evs <- NULL
  for (b in blocks) {
    if (is.null(b) || b$end <= b$start) next
    n <- floor((b$end - b$start) / b$ii - 1e-9)
    e <- ev(time = b$start, amt = b$mg, cmt = CML_CMT[[b$drug]], ii = b$ii, addl = max(n, 0))
    evs <- if (is.null(evs)) e else c(evs, e)
  }
  evs
}
blk <- function(drug, mg, ii, start = 0, end = 3650) list(drug = drug, mg = mg, ii = ii, start = start, end = end)

# ---- Scenarios (>= 5) -----------------------------------------------------
CML_SCENARIOS <- list(
  "Untreated (natural history)"         = list(blocks = list(), par = list()),
  "Imatinib 400 mg QD"                  = list(blocks = list(blk("imatinib", 400, 1)), par = list()),
  "Imatinib 400 mg BID (800 mg/d)"      = list(blocks = list(blk("imatinib", 400, 0.5)), par = list()),
  "Nilotinib 300 mg BID"                = list(blocks = list(blk("nilotinib", 300, 0.5)), par = list()),
  "Dasatinib 100 mg QD"                 = list(blocks = list(blk("dasatinib", 100, 1)), par = list()),
  "Asciminib 40 mg BID"                 = list(blocks = list(blk("asciminib", 40, 0.5)), par = list()),
  "Imatinib, T315I subclone -> asciminib 200 mg BID at 2 y" =
    list(blocks = list(blk("imatinib", 400, 1, 0, 730), blk("asciminib", 200, 0.5, 730, 3650)),
         par = list(FR0 = 1e-4)),
  "Imatinib 6 y then stop (TFR attempt)" =
    list(blocks = list(blk("imatinib", 400, 1, 0, 6 * 365)), par = list(POT = 0.5))
)

cml_sim <- function(mod, scen, end = 3650, delta = 1, par = list(), blocks = NULL) {
  s <- if (is.character(scen) || is.numeric(scen)) CML_SCENARIOS[[scen]] else scen
  bl <- if (is.null(blocks)) s$blocks else blocks
  bl <- lapply(bl, function(b) { b$end <- min(b$end, end); b })
  pp <- modifyList(s$par, par)
  m <- if (length(pp)) param(mod, pp) else mod
  e <- cml_events(bl)
  out <- if (is.null(e)) mrgsim(m, end = end, delta = delta) else
    mrgsim(m, events = e, end = end, delta = delta)
  as.data.frame(out)
}

# ---- Virtual population ---------------------------------------------------
# Cell kinetics (days-months) are much slower than PK (hours), so a virtual
# patient is run with the dosing-interval-averaged inhibition (INHA/INHB),
# computed from the steady-state concentration profile of the regimen and the
# patient's POT. cml_validate.R (S7) checks this against the full-PK run.
CML_PROFILE_CACHE <- new.env()
cml_profile <- function(mod, drug, mg, ii) {
  key <- paste(drug, mg, ii)
  if (!is.null(CML_PROFILE_CACHE[[key]])) return(CML_PROFILE_CACHE[[key]])
  cn <- c(imatinib = "C_IM", nilotinib = "C_NI", dasatinib = "C_DA", asciminib = "C_AS")[[drug]]
  o <- mrgsim(mod, events = cml_events(list(blk(drug, mg, ii, 0, 30))), end = 30, delta = 1 / 288) %>% as.data.frame()
  w <- o$time >= 30 - ii - 1e-9 & o$time < 30 - 1e-9
  CML_PROFILE_CACHE[[key]] <- o[[cn]][w] / 1000      # mg/L over one interval
  CML_PROFILE_CACHE[[key]]
}
# mean WT and T315I inhibition over a dosing interval for a vector of POT
cml_inh <- function(mod, drug, mg, ii, pot) {
  if (is.null(drug) || mg <= 0) return(list(wt = rep(0, length(pot)), r = rep(0, length(pot))))
  p <- as.list(param(mod))
  ec <- c(imatinib = p$EC_IM, nilotinib = p$EC_NI, dasatinib = p$EC_DA, asciminib = p$EC_AS)[[drug]]
  C <- cml_profile(mod, drug, mg, ii)
  wt <- sapply(pot, function(m) mean(C / (C + ec * m)))
  r  <- if (drug == "asciminib") sapply(pot, function(m) mean(C / (C + ec * m * p$FT315))) else rep(0, length(pot))
  list(wt = wt, r = r)
}
# POT ~ logN(0, OMEGA); IMM ~ logN(0, OMEGA_IMM). Same seed -> same patients
# across arms (paired comparison).
cml_vp_idata <- function(n, omega, omega_imm = 1, seed = 2026) {
  set.seed(seed)
  data.frame(ID = seq_len(n), POT = exp(rnorm(n, 0, omega)), IMM = exp(rnorm(n, 0, omega_imm)))
}
# A: first regimen list(drug, mg, ii); B: optional second regimen from tsw;
# treatment stops at toff.
cml_vp <- function(mod, idata, A, end, B = NULL, tsw = 1e9, toff = 1e9, delta = 7, par = list()) {
  m <- if (length(par)) param(mod, par) else mod
  ia <- cml_inh(m, A$drug, A$mg, A$ii, idata$POT)
  ib <- if (is.null(B)) list(wt = 0, r = 0) else cml_inh(m, B$drug, B$mg, B$ii, idata$POT)
  id <- idata
  id$INHA <- ia$wt; id$INHRA <- ia$r; id$INHB <- ib$wt; id$INHRB <- ib$r
  id$TSW <- tsw; id$TOFF <- toff
  brk <- c(tsw, toff); brk <- brk[brk < end]
  e <- if (length(brk)) ev(time = brk, amt = 0, evid = 2, cmt = 1) else NULL
  tg <- sort(unique(c(seq(0, end, by = delta), brk)))
  out <- if (is.null(e)) mrgsim(m, idata = id, tgrid = tg, end = -1) else
    mrgsim(m, idata = id, events = e, tgrid = tg, end = -1)
  as.data.frame(out) %>% filter(!duplicated(paste(ID, time)))
}
# fraction of patients with IS <= thr AT time t (nearest grid point)
frac_at <- function(o, t, thr) {
  g <- o %>% group_by(ID) %>% slice(which.min(abs(time - t))) %>% ungroup()
  mean(g$IS <= thr)
}
# fraction with IS <= thr at ANY time up to t (cumulative "by t")
frac_by <- function(o, t, thr) {
  g <- o %>% filter(time <= t + 1e-9) %>% group_by(ID) %>% summarise(m = min(IS), .groups = "drop")
  mean(g$m <= thr)
}

# TFR virtual trial (EURO-SKI design): TKI for `years`, eligible if IS <= 0.01 %
# (MR4) throughout the final year; molecular relapse = loss of MMR (IS > 0.1 %).
cml_tfr <- function(mod, idata, A = list(drug = "imatinib", mg = 400, ii = 1), years = 7.5,
                    follow = 36 * 30.44, par = list()) {
  stop_t <- round(years * 365)
  o <- cml_vp(mod, idata, A, end = stop_t + follow, toff = stop_t, delta = 7, par = par)
  elig <- o %>% filter(time >= stop_t - 365, time <= stop_t) %>% group_by(ID) %>%
    summarise(ok = all(IS <= 0.01), .groups = "drop") %>% filter(ok) %>% pull(ID)
  rel <- o %>% filter(ID %in% elig, time > stop_t) %>% group_by(ID) %>%
    summarise(trel = { k <- which(IS > 0.1); if (length(k)) time[k[1]] - stop_t else Inf }, .groups = "drop")
  list(n_elig = length(elig), frac_elig = length(elig) / nrow(idata), trel = rel$trel,
       mrfs = function(mo) mean(rel$trel > mo * 30.44), out = o, stop_t = stop_t, elig = elig)
}

# ---- Run the scenarios when executed directly ----------------------------
if (sys.nframe() == 0) {
  mod <- cml_load()
  cat("CML QSP v2:", length(init(mod)), "ODE states\n\n")
  tab <- lapply(names(CML_SCENARIOS), function(nm) {
    o <- cml_sim(mod, nm, end = 3650, delta = 1)
    at <- function(t, v) o[[v]][which.min(abs(o$time - t))]
    data.frame(scenario = nm,
               IS_3mo = signif(at(91, "IS"), 3), IS_12mo = signif(at(365, "IS"), 3),
               IS_5y = signif(at(1826, "IS"), 3), IS_10y = signif(at(3650, "IS"), 3),
               WBC_1mo = round(at(30, "WBC"), 1), LSC_5y = signif(at(1826, "LSC"), 3),
               PFS_5y = round(at(1826, "PFS"), 3))
  })
  print(do.call(rbind, tab), row.names = FALSE)
}
