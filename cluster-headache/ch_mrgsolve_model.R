# =============================================================================
# Cluster Headache (CH) — QSP model, v2 (rebuilt 2026-12-15 during validation)
# mrgsolve, time unit = HOURS throughout
#
# Why v2: v1 never parsed (unannotated @annotated parameters), and patched to
# run it had (i) no bout structure (BOUT_LEN/REMISSION/BOUT_TIMER were never
# used, so an "episodic" bout never ended), (ii) acute abortives (O2, triptans)
# acting by suppressing the *generation* of new attacks rather than ending the
# attack in progress, so pain-free-at-15-min could not be computed, (iii)
# lithium in mg read as mEq/L (≈7x error), (iv) galcanezumab equally effective
# in chronic CH although the phase-3 CCH trial failed, and (v) a baseline that
# started from zero and took ~1 week to reach its own bout state.
#
# Structure (26 ODE states)
#   PK (20): sumatriptan SC 2-cmt (3), zolmitriptan IN dual nasal/GI absorption
#            (3), verapamil + effect site (3), lithium + effect site (3, mmol),
#            topiramate (2), galcanezumab SC (2), prednisone->prednisolone +
#            effect site (3), suboccipital steroid (GON) local depot (1)
#   Disease (6): hypothalamic generator GEN, trigeminal CGRP release, PACAP
#            release, O2 effect site, attack survival ATK_S, cumulative attacks
#
# Two layers, deliberately separated
#   1. ATTACK FREQUENCY (preventive layer, days-weeks)
#      lambda(t) [attacks/day] = LAM * circ(t) * (1 - E_GON) * placebo(t) *
#                 [ W_CGRP * S_cgrp * f_free(galcanezumab) + (1 - W_CGRP) * S_pacap ]
#      GEN relaxes to G(t) * (1 - I_hyp), where G(t) is the bout gate (logistic
#      on/off for episodic CH, 1 for chronic CH) and I_hyp combines verapamil,
#      lithium, prednisolone and topiramate effect-site actions.
#   2. ATTACK TERMINATION (acute layer, minutes)
#      An attack starts with ATK_S = 1 (bolus). dATK_S/dt = -h(t) * ATK_S with
#      h = H0 + HMAX_TRIP * E_triptan(C) + HMAX_O2 * O2_E. "Relief" (pain
#      reduced to none/mild, the endpoint of the acute trials) by time t is
#      1 - ATK_S(t). H0 is the spontaneous end of an untreated attack.
#
# Calibration anchors (see ch_references.md and ch_validation_report.md)
#   Cohen 2009 JAMA (O2 78% vs air 20% @15 min); Sumatriptan CH Study Group
#   1991 NEJM (6 mg SC relief 74% vs 26% @15 min); Cittadini 2006 / Rapoport
#   2007 (zolmitriptan IN 5/10 mg relief @30 min 40-50% / 62-63% vs 21-30%);
#   Goadsby 2019 NEJM (galcanezumab ECH: -8.7 vs -5.2 attacks/wk, wk 1-3);
#   Dodick 2020 Cephalalgia (galcanezumab CCH: -5.4 vs -4.6, failed);
#   Obermann 2021 Lancet Neurol (prednisone + verapamil, wk-1 attacks 7.1 vs
#   9.5); Leroux 2011 Lancet Neurol (suboccipital cortivazol x3, attacks in
#   15 d 10.6 vs 30.3); Steiner 1997 (lithium ECH 1 wk, no effect);
#   Leone 2000 Neurology (verapamil 120 mg tid, 14 d, effective).
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

ch_code <- '
$PROB Cluster headache QSP v2 - bout gate, hypothalamic generator, CGRP/PACAP, attack termination

$PARAM @annotated
// ---------------- sumatriptan SC (Fowler 1991; Dixon 1993)
KA_SUMA   : 8.0    : SC absorption (1/h); tmax ~10-12 min
F_SUMA    : 0.97   : SC bioavailability (-)
CL_SUMA   : 70     : clearance (L/h; ~1160 mL/min)
VC_SUMA   : 40     : central volume (L)
Q_SUMA    : 90     : intercompartmental CL (L/h)
VP_SUMA   : 100    : peripheral volume (L); Vss ~140 L
EC50_SUMA : 40     : plasma conc for 50% 5-HT1B/1D effect (ng/mL), calibrated
// ---------------- zolmitriptan IN (Yates 2002)
FN_ZOL    : 0.30   : fraction absorbed across nasal mucosa (-)
KAN_ZOL   : 3.0    : nasal absorption (1/h)
KAG_ZOL   : 0.8    : swallowed fraction GI absorption (1/h)
CL_ZOL    : 180    : CL/F (L/h)
V_ZOL     : 700    : V/F (L); t1/2 ~2.7 h
EC50_ZOL  : 25     : ng/mL incl. N-desmethyl metabolite potency, calibrated
// ---------------- triptan / O2 attack-termination PD
H0        : 0.80   : spontaneous attack-termination hazard (1/h); median attack 52 min
HMAX_TRIP : 9.0    : max added termination hazard at full 5-HT1B/1D effect (1/h)
HMAX_O2   : 6.5    : added termination hazard at full O2 effect (1/h)
KE0_O2    : 20     : O2 effect-site rate (1/h); t1/2 ~2 min
O2_START  : -1     : O2 start time (h); <0 = not given
O2_DUR    : 0.25   : O2 duration (h); 15 min at 12 L/min
// ---------------- verapamil (IR, chronic dosing; Maeda 2011)
KA_VERA   : 1.0    : absorption (1/h)
CL_VERA   : 120    : CL/F at steady state (L/h)
V_VERA    : 1100   : V/F (L); t1/2 ~6.4 h
KE0_VERA  : 0.0096 : effect-site rate (1/h); t1/2 3 d (clinical onset 1-2 wk)
EC50_VERA : 70     : effect-site conc (ng/mL)
EMAX_VERA : 0.85   : max generator suppression (-)
// ---------------- lithium (mmol; Li2CO3 mg x 0.02707 = mmol Li)
F_LI      : 0.02707 : mg Li2CO3 -> mmol Li (bioavailability ~1)
KA_LI     : 0.8    : absorption (1/h)
CL_LI     : 1.5    : renal CL at CrCL 100 (L/h; ~25 mL/min)
VKG_LI    : 0.7    : V (L/kg)
KE0_LI    : 0.0041 : effect-site rate (1/h); t1/2 7 d
EC50_LI   : 0.5    : mmol/L
EMAX_LI   : 0.65   : max generator suppression (-)
// ---------------- topiramate (Doose 2003)
KA_TOPI   : 1.5    : absorption (1/h)
CL_TOPI   : 1.4    : CL/F (L/h)
VKG_TOPI  : 0.7    : V/F (L/kg)
EC50_TOPI : 6      : mg/L
EMAX_TOPI : 0.40   : max generator suppression (open-label evidence only)
// ---------------- galcanezumab (Kielbasa 2020 popPK)
KA_GAL    : 0.020  : SC absorption (1/h); tmax ~6 d
CL_GAL    : 0.008  : CL/F (L/h)
V_GAL     : 7.3    : V/F (L)
KD_GAL    : 0.05   : apparent in-vivo KD for CGRP neutralisation (ug/mL)
// ---------------- prednisone -> prednisolone
F_PRED    : 0.80   : prednisone -> prednisolone conversion x F (-)
KA_PRED   : 1.5    : absorption (1/h)
CL_PRED   : 10     : CL (L/h)
V_PRED    : 50     : V (L); t1/2 ~3.5 h
KE0_PRED  : 0.058  : genomic effect-site rate (1/h); t1/2 12 h
EC50_PRED : 150    : effect-site conc (ng/mL)
EMAX_PRED : 0.70   : max generator suppression (-)
// ---------------- suboccipital steroid (GON) injection, local depot
K_GON     : 0.0041 : local steroid effect decay (1/h); t1/2 7 d
ED50_GON  : 0.4    : depot (injection units) for 50% effect
EMAX_GON  : 0.85   : max suppression of trigeminocervical attack generation
// ---------------- generator, neuropeptides, attack rate
LAM       : 2.55   : in-bout attack rate at GEN = 1 (attacks/day; ECH ~17.5/wk)
LAM_CCH   : 2.7    : chronic CH in-bout rate (attacks/day; ~19/wk)
KGEN      : 0.025  : generator relaxation (1/h); t1/2 28 h
KCG       : 0.10   : CGRP release turnover (1/h)
KPA       : 0.10   : PACAP release turnover (1/h)
CG_REM    : 0.40   : CGRP release in remission (fraction of in-bout)
PA_REM    : 0.40   : PACAP release in remission (fraction of in-bout)
W_CGRP_E  : 0.30   : CGRP-dependent fraction of attack generation, episodic
W_CGRP_C  : 0.06   : CGRP-dependent fraction, chronic (calibrated to CCH failure)
CIRC_AMP  : 0.50   : 24-h amplitude of attack propensity
CIRC_PEAK : 2      : clock hour of peak propensity (02:00)
// ---------------- bout gate (days from t = 0)
T_ON      : -60    : bout onset midpoint (d); <0 = already in bout at t = 0
S_ON      : 2      : onset steepness (d)
T_REM     : 24     : bout end midpoint (d)
S_REM     : 7      : remission steepness (d)
CHRONIC   : 0      : 1 = chronic CH (no remission gate)
// ---------------- trial context
PLAC      : 0      : placebo/regression-to-mean fraction (trial simulations)
T_PLAC    : 72     : placebo onset (h)
// ---------------- covariates
WT        : 78     : body weight (kg)
CrCL      : 100    : creatinine clearance (mL/min)

$CMT @annotated
SUMA_SC   : sumatriptan SC depot (mg)
SUMA_C    : sumatriptan central (mg)
SUMA_P    : sumatriptan peripheral (mg)
ZOL_N     : zolmitriptan nasal depot (mg)
ZOL_G     : zolmitriptan swallowed/GI depot (mg)
ZOL_C     : zolmitriptan central (mg)
VERA_G    : verapamil gut (mg)
VERA_C    : verapamil central (mg)
VERA_E    : verapamil effect site (ng/mL)
LI_G      : lithium gut (mmol)
LI_C      : lithium central (mmol)
LI_E      : lithium effect site (mmol/L)
TOPI_G    : topiramate gut (mg)
TOPI_C    : topiramate central (mg)
GAL_SC    : galcanezumab SC depot (mg)
GAL_C     : galcanezumab central (mg)
PRED_G    : prednisone gut (mg)
PRED_C    : prednisolone central (mg)
PRED_E    : prednisolone effect site (ng/mL)
GON_D     : suboccipital steroid depot (injection units)
GEN       : hypothalamic generator activity (0-1)
CGRP      : trigeminal CGRP release (in-bout = 1)
PACAP     : PACAP/VIP release (in-bout = 1)
O2_E      : O2 effect site (0-1)
ATK_S     : probability the index attack is still moderate/severe
CUM_ATK   : cumulative attacks

$GLOBAL
double gate(double tday, double ton, double son, double trem, double srem, double chronic) {
  if (chronic > 0.5) return 1.0;
  double on  = 1.0 / (1.0 + exp(-(tday - ton) / son));
  double off = 1.0 / (1.0 + exp( (tday - trem) / srem));
  return on * off;
}

$MAIN
F_SUMA_SC = F_SUMA;
F_ZOL_N   = FN_ZOL;
F_ZOL_G   = 1.0 - FN_ZOL;
F_LI_G    = F_LI;
F_PRED_G  = F_PRED;

double V_LI   = VKG_LI * WT;
double V_TOPI = VKG_TOPI * WT;
double cl_li  = CL_LI * CrCL / 100.0;
double W_CGRP = (CHRONIC > 0.5) ? W_CGRP_C : W_CGRP_E;
double LAMx   = (CHRONIC > 0.5) ? LAM_CCH  : LAM;

// exact in-bout state at t = 0 (no drug)
double G0 = gate(0.0, T_ON, S_ON, T_REM, S_REM, CHRONIC);
GEN_0   = G0;
CGRP_0  = CG_REM + (1.0 - CG_REM) * G0;
PACAP_0 = PA_REM + (1.0 - PA_REM) * G0;

$ODE
double tday = SOLVERTIME / 24.0;

// ---------- concentrations
double C_SUMA = SUMA_C / VC_SUMA * 1000.0;   // ng/mL
double C_ZOL  = ZOL_C  / V_ZOL   * 1000.0;   // ng/mL
double C_VERA = VERA_C / V_VERA  * 1000.0;   // ng/mL
double C_LI   = LI_C   / V_LI;               // mmol/L
double C_TOPI = TOPI_C / V_TOPI;             // mg/L
double C_GAL  = GAL_C  / V_GAL;              // ug/mL (mg/L)
double C_PRED = PRED_C / V_PRED  * 1000.0;   // ng/mL

// ---------- PK
dxdt_SUMA_SC = -KA_SUMA * SUMA_SC;
dxdt_SUMA_C  =  KA_SUMA * SUMA_SC - (CL_SUMA + Q_SUMA) / VC_SUMA * SUMA_C + Q_SUMA / VP_SUMA * SUMA_P;
dxdt_SUMA_P  =  Q_SUMA / VC_SUMA * SUMA_C - Q_SUMA / VP_SUMA * SUMA_P;

dxdt_ZOL_N = -KAN_ZOL * ZOL_N;
dxdt_ZOL_G = -KAG_ZOL * ZOL_G;
dxdt_ZOL_C =  KAN_ZOL * ZOL_N + KAG_ZOL * ZOL_G - CL_ZOL / V_ZOL * ZOL_C;

dxdt_VERA_G = -KA_VERA * VERA_G;
dxdt_VERA_C =  KA_VERA * VERA_G - CL_VERA / V_VERA * VERA_C;
dxdt_VERA_E =  KE0_VERA * (C_VERA - VERA_E);

dxdt_LI_G = -KA_LI * LI_G;
dxdt_LI_C =  KA_LI * LI_G - cl_li / V_LI * LI_C;
dxdt_LI_E =  KE0_LI * (C_LI - LI_E);

dxdt_TOPI_G = -KA_TOPI * TOPI_G;
dxdt_TOPI_C =  KA_TOPI * TOPI_G - CL_TOPI / V_TOPI * TOPI_C;

dxdt_GAL_SC = -KA_GAL * GAL_SC;
dxdt_GAL_C  =  KA_GAL * GAL_SC - CL_GAL / V_GAL * GAL_C;

dxdt_PRED_G = -KA_PRED * PRED_G;
dxdt_PRED_C =  KA_PRED * PRED_G - CL_PRED / V_PRED * PRED_C;
dxdt_PRED_E =  KE0_PRED * (C_PRED - PRED_E);

dxdt_GON_D = -K_GON * GON_D;

// ---------- preventive pharmacodynamics
double E_VERA = EMAX_VERA * VERA_E / (VERA_E + EC50_VERA);
double E_LI   = EMAX_LI   * LI_E   / (LI_E   + EC50_LI);
double E_TOPI = EMAX_TOPI * C_TOPI / (C_TOPI + EC50_TOPI);
double E_PRED = EMAX_PRED * PRED_E / (PRED_E + EC50_PRED);
double I_HYP  = 1.0 - (1.0 - E_VERA) * (1.0 - E_LI) * (1.0 - E_TOPI) * (1.0 - E_PRED);
double E_GON  = EMAX_GON * GON_D / (GON_D + ED50_GON);
double F_FREE = 1.0 / (1.0 + C_GAL / KD_GAL);           // free CGRP fraction

// ---------- hypothalamic generator & neuropeptides
double G = gate(tday, T_ON, S_ON, T_REM, S_REM, CHRONIC);
dxdt_GEN   = KGEN * (G * (1.0 - I_HYP) - GEN);
dxdt_CGRP  = KCG  * (CG_REM + (1.0 - CG_REM) * GEN - CGRP);
dxdt_PACAP = KPA  * (PA_REM + (1.0 - PA_REM) * GEN - PACAP);

double S_CGRP  = (CGRP  - CG_REM) / (1.0 - CG_REM);
double S_PACAP = (PACAP - PA_REM) / (1.0 - PA_REM);
if (S_CGRP  < 0) S_CGRP  = 0;
if (S_PACAP < 0) S_PACAP = 0;

double hr    = fmod(SOLVERTIME, 24.0);
double circ  = 1.0 + CIRC_AMP * cos(2.0 * M_PI * (hr - CIRC_PEAK) / 24.0);
double plac  = 1.0 - PLAC * (1.0 - exp(-SOLVERTIME / T_PLAC));
double drive = W_CGRP * S_CGRP * F_FREE + (1.0 - W_CGRP) * S_PACAP;
double LAMBDA = LAMx * drive * (1.0 - E_GON) * plac;   // attacks/day, daily mean
dxdt_CUM_ATK = LAMBDA * circ / 24.0;

// ---------- acute attack termination
double O2ON = (O2_START >= 0 && SOLVERTIME >= O2_START && SOLVERTIME < O2_START + O2_DUR) ? 1.0 : 0.0;
dxdt_O2_E = KE0_O2 * (O2ON - O2_E);
double occ_t  = C_SUMA / EC50_SUMA + C_ZOL / EC50_ZOL;
double E_TRIP = occ_t / (1.0 + occ_t);
double HZ_END = H0 + HMAX_TRIP * E_TRIP + HMAX_O2 * O2_E;
dxdt_ATK_S = -HZ_END * ATK_S;

$TABLE
double Gt = gate(TIME / 24.0, T_ON, S_ON, T_REM, S_REM, CHRONIC);
capture Gate = Gt;
capture ConcSuma = C_SUMA;
capture ConcZol  = C_ZOL;
capture ConcVera = C_VERA;
capture ConcLi   = C_LI;
capture ConcTopi = C_TOPI;
capture ConcGal  = C_GAL;
capture ConcPred = C_PRED;
capture EVera = E_VERA;
capture ELi   = E_LI;
capture ETopi = E_TOPI;
capture EPred = E_PRED;
capture EGon  = E_GON;
capture IHyp  = I_HYP;
capture FreeCGRP = CGRP * F_FREE;
capture AttacksDay  = LAMBDA;
capture AttacksWeek = LAMBDA * 7.0;
capture ETrip  = E_TRIP;
capture HzEnd  = HZ_END;
capture Relief = 1.0 - ATK_S;
'

ch_mod <- mcode_cache("ch_qsp_v2", ch_code, quiet = TRUE) %>%
  update(maxsteps = 1e6, hmax = 0.05)

# =============================================================================
# Scenario builders
# =============================================================================
d2h <- function(d) d * 24

# Verapamil tid regimen with optional titration (list of c(start_day, mg_per_dose))
vera_tid <- function(steps = list(c(0, 120)), days = 84) {
  evs <- NULL
  for (i in seq_along(steps)) {
    s0 <- steps[[i]][1]; mg <- steps[[i]][2]
    s1 <- if (i < length(steps)) steps[[i + 1]][1] else days
    n  <- round((s1 - s0) * 3)
    if (n > 0) {
      e <- ev(time = d2h(s0), amt = mg, cmt = "VERA_G", ii = 8, addl = n - 1)
      evs <- if (is.null(evs)) e else c(evs, e)
    }
  }
  evs
}
pred_taper <- function(start = 0, d100 = 5, step = 3, levels = c(80, 60, 40, 20), first = 100) {
  e <- ev(time = d2h(start), amt = first, cmt = "PRED_G", ii = 24, addl = d100 - 1)
  t <- start + d100
  for (l in levels) { e <- c(e, ev(time = d2h(t), amt = l, cmt = "PRED_G", ii = 24, addl = step - 1)); t <- t + step }
  e
}
gal_monthly <- function(n = 3, mg = 300) ev(time = 0, amt = mg, cmt = "GAL_SC", ii = d2h(30), addl = n - 1)
gon_inj     <- function(times_d = c(0, 2.5, 5)) {
  e <- NULL
  for (t in times_d) { x <- ev(time = d2h(t), amt = 1, cmt = "GON_D"); e <- if (is.null(e)) x else c(e, x) }
  e
}
attack_at <- function(t_h) ev(time = t_h, amt = 1, cmt = "ATK_S")

# Preventive scenarios (12-week horizon). Each returns list(ev, param).
scenario_list <- function() list(
  S0 = list(lab = "S0: Untreated episodic bout",              ev = NULL, p = list()),
  S1 = list(lab = "S1: Verapamil 120 mg tid",                 ev = vera_tid(list(c(0, 120))), p = list()),
  S2 = list(lab = "S2: Prednisone 100 mg taper + verapamil",  ev = c(pred_taper(), vera_tid(list(c(0, 40), c(7, 80), c(14, 120)))), p = list()),
  S3 = list(lab = "S3: Galcanezumab 300 mg q30d (ECH)",       ev = gal_monthly(), p = list()),
  S4 = list(lab = "S4: Suboccipital steroid x3 + verapamil",  ev = c(gon_inj(), vera_tid(list(c(0, 120)))), p = list()),
  S5 = list(lab = "S5: Lithium 300 mg tid (CCH)",             ev = ev(amt = 300, cmt = "LI_G", ii = 8, addl = 251), p = list(CHRONIC = 1)),
  S6 = list(lab = "S6: Galcanezumab 300 mg q30d (CCH)",       ev = gal_monthly(), p = list(CHRONIC = 1)),
  S7 = list(lab = "S7: Topiramate 50 mg bid",                 ev = ev(amt = 50, cmt = "TOPI_G", ii = 12, addl = 167), p = list()),
  S8 = list(lab = "S8: Untreated chronic CH",                 ev = NULL, p = list(CHRONIC = 1))
)

run_scenario <- function(sc, weeks = 12, delta = 1, mod = ch_mod, extra = list()) {
  pp <- c(sc$p, extra)
  m <- if (length(pp)) mod %>% param(pp) else mod
  if (!is.null(sc$ev)) m <- m %>% ev(sc$ev)
  m %>% mrgsim(end = d2h(7 * weeks), delta = delta, obsonly = TRUE) %>% as.data.frame()
}

simulate_all <- function(weeks = 12, delta = 1, extra = list()) {
  sl <- scenario_list()
  bind_rows(lapply(names(sl), function(k) {
    out <- run_scenario(sl[[k]], weeks, delta, extra = extra)
    out$scenario <- k; out$label <- sl[[k]]$lab; out
  }))
}

# Weekly attack counts from cumulative attacks
weekly_attacks <- function(out, weeks = 12) {
  sapply(seq_len(weeks), function(w) {
    a <- approx(out$time, out$CUM_ATK, xout = d2h(7 * w), ties = "ordered")$y
    b <- approx(out$time, out$CUM_ATK, xout = d2h(7 * (w - 1)), ties = "ordered")$y
    a - b
  })
}

# Acute attack: relief probability curve after treatment at attack onset (t = 0)
acute_attack <- function(treat = c("placebo", "O2", "suma6", "zol5", "zol10", "suma6+O2"),
                         horizon_min = 60, mod = ch_mod) {
  treat <- match.arg(treat)
  e <- attack_at(0)
  p <- list(O2_START = -1)
  if (treat %in% c("O2", "suma6+O2")) p$O2_START <- 0
  if (treat %in% c("suma6", "suma6+O2")) e <- c(e, ev(time = 0, amt = 6, cmt = "SUMA_SC"))
  if (treat == "zol5")  e <- c(e, ev(time = 0, amt = 5,  cmt = "ZOL_N"), ev(time = 0, amt = 5,  cmt = "ZOL_G"))
  if (treat == "zol10") e <- c(e, ev(time = 0, amt = 10, cmt = "ZOL_N"), ev(time = 0, amt = 10, cmt = "ZOL_G"))
  # F_ZOL_N / F_ZOL_G split the same nominal dose between nasal and GI routes
  out <- mod %>% param(p) %>% ev(e) %>%
    mrgsim(end = horizon_min / 60, delta = 1 / 60, obsonly = TRUE, hmax = 0.005, recsort = 3) %>% as.data.frame()
  out$minute <- round(out$time * 60)
  out$treat <- treat
  out
}

if (sys.nframe() == 0) {
  s <- simulate_all()
  print(s %>% group_by(scenario) %>%
          summarise(wk1 = sum(AttacksDay[time < 168]) / 24, wk12 = sum(AttacksDay[time >= 168 * 11]) / 24,
                    total = max(CUM_ATK)))
  for (tr in c("placebo", "O2", "suma6", "zol5", "zol10")) {
    a <- acute_attack(tr)
    cat(sprintf("%-8s relief @15 min %.0f%%  @30 min %.0f%%\n", tr,
                100 * a$Relief[a$minute == 15], 100 * a$Relief[a$minute == 30]))
  }
}
