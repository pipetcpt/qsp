## =============================================================================
## bpd_trials.R — virtual-trial library shared by bpd_fit.R, bpd_validation.R
## and the Shiny app. Each entry gives the trial population, the two arms, an
## optional enrolment rule, the model read-out and the published value.
## Published values are from the trial abstracts (PMIDs in bpd_references.md).
## =============================================================================

## Usual care after 2006 (CAP): caffeine from day 3 in every infant.
.uc <- function(extra = list()) {
  a <- list(ev = bpd_ev$caffeine(3))
  if (!is.null(extra$ev)) a$ev <- a$ev + extra$ev
  a$par <- extra$par
  a
}
.or <- function(p1, p0) (p1 / (1 - p1)) / (p0 / (1 - p0))

## population presets (arguments to bpd_vpop)
bpd_pops <- list(
  ga24    = list(ga_mean = 24.4, ga_sd = 0.3, ga_min = 24, ga_max = 24.86),
  ga23    = list(ga_mean = 23.4, ga_sd = 0.3, ga_min = 23, ga_max = 23.86),
  ga26    = list(ga_mean = 26.4, ga_sd = 0.3, ga_min = 26, ga_max = 26.86),
  ga28    = list(ga_mean = 28.4, ga_sd = 0.3, ga_min = 28, ga_max = 28.86),
  nichd   = list(ga_mean = 25.6, ga_sd = 1.6, ga_min = 23, ga_max = 28.86),
  cap     = list(ga_mean = 27.4, ga_sd = 1.8, ga_min = 24, ga_max = 31.86, bw_max = 1.25),
  vtv     = list(ga_mean = 27.5, ga_sd = 2.0, ga_min = 24, ga_max = 32),
  premil  = list(ga_mean = 25.9, ga_sd = 1.0, ga_min = 24, ga_max = 27.86),
  support = list(ga_mean = 26.0, ga_sd = 1.1, ga_min = 24, ga_max = 27.86),
  tyson   = list(ga_mean = 26.0, ga_sd = 1.4, ga_min = 23, ga_max = 30, bw_max = 1.0),
  oscar   = list(ga_mean = 26.0, ga_sd = 1.3, ga_min = 23, ga_max = 28.86, p_pda = 1),
  neurosis= list(ga_mean = 25.9, ga_sd = 1.1, ga_min = 23, ga_max = 27.86),
  yeh     = list(ga_mean = 26.5, ga_sd = 2.0, ga_min = 23, ga_max = 32, bw_max = 1.5),
  pluss   = list(ga_mean = 25.6, ga_sd = 1.3, ga_min = 23, ga_max = 27.86),
  dart    = list(ga_mean = 25.0, ga_sd = 1.0, ga_min = 23, ga_max = 27.86),
  wat22   = list(ga_mean = 24.9, ga_sd = 1.5, ga_min = 23, ga_max = 29.86),
  stop    = list(ga_mean = 26.0, ga_sd = 1.4, ga_min = 23, ga_max = 29.86),
  lisa    = list(ga_mean = 28.0, ga_sd = 2.0, ga_min = 24, ga_max = 33),
  aztec   = list(ga_mean = 26.5, ga_sd = 1.4, ga_min = 23, ga_max = 29.86),
  ballard = list(ga_mean = 25.8, ga_sd = 1.4, ga_min = 23, ga_max = 28.86, bw_max = 1.25, p_urea = 1),
  nocld   = list(ga_mean = 26.0, ga_sd = 1.4, ga_min = 23, ga_max = 31.86, bw_max = 1.25),
  benedu  = list(ga_mean = 26.0, ga_sd = 1.2, ga_min = 24, ga_max = 27.86, p_pda = 1)
)

.mk_pop <- function(key, n, seed) do.call(bpd_vpop, c(list(n = n, seed = seed), bpd_pops[[key]]))

## median PMA at which positive pressure is permanently discontinued
.ppv_end <- function(sim, pop) {
  th <- mod@param$THPP
  pmas <- sapply(split(sim, sim$ID), function(d) {
    on <- which(d$PPDRV > th)
    if (!length(on)) return(d$PMAo[1])
    d$PMAo[min(max(on) + 1, nrow(d))]
  })
  w <- sapply(split(sim, sim$ID), function(d) tail(d$PSURV, 1))
  ## survival-weighted median
  o <- order(pmas); cw <- cumsum(w[o]) / sum(w)
  pmas[o][which(cw >= 0.5)[1]]
}

## ----------------------------------------------------------------------------
## Calibration targets (fitted in bpd_fit.R)
## ----------------------------------------------------------------------------
bpd_cal <- list(
  C1 = list(pop = "ga24", ctl = .uc(), trt = NULL, obs = 0.65,
            stat = function(r) 1 - r$ctl[["death"]], label = "Survival at 24 wk GA (Stoll 2015)"),
  C2 = list(pop = "ga28", ctl = .uc(), trt = NULL, obs = 0.94,
            stat = function(r) 1 - r$ctl[["death"]], label = "Survival at 28 wk GA (Bell 2022)"),
  C3 = list(pop = "ga26", ctl = .uc(), trt = NULL, obs = 0.55,
            stat = function(r) r$ctl[["bpd_surv"]], label = "BPD among survivors at 26 wk GA (Stoll 2015)"),
  C4 = list(pop = "cap", ctl = list(), trt = list(ev = bpd_ev$caffeine(3)), obs = 0.63,
            stat = function(r) .or(r$trt[["bpd_surv"]], r$ctl[["bpd_surv"]]), label = "CAP: OR for BPD, caffeine vs placebo (Schmidt 2006)"),
  C5 = list(pop = "vtv", ctl = list(), trt = list(par = list(VTV = 1)), obs = 0.73,
            stat = function(r) r$trt[["death_or_bpd"]] / r$ctl[["death_or_bpd"]], label = "VTV vs pressure-limited: RR death or BPD (Klingenberg 2017)"),
  C6 = list(pop = "premil", ctl = .uc(), trt = .uc(list(ev = bpd_ev$hc_premiloc())), obs = 1.48,
            stat = function(r) .or(r$trt[["surv_no_bpd"]], r$ctl[["surv_no_bpd"]]), label = "PREMILOC: OR survival without BPD (Baud 2016)"),
  C7 = list(pop = "support", ctl = .uc(), trt = .uc(list(par = list(SPO2LO = 1))), obs = 1.27,
            stat = function(r) r$trt[["death"]] / r$ctl[["death"]], label = "SUPPORT: RR death, SpO2 85-89 vs 91-95 % (Carlo 2010)"),
  C8 = list(pop = "tyson", ctl = list(), trt = list(ev = bpd_ev$vitA(2)), obs = 0.89,
            stat = function(r) r$trt[["death_or_bpd"]] / r$ctl[["death_or_bpd"]], label = "Tyson: RR death or BPD, vitamin A (Tyson 1999)"),
  C9 = list(pop = "oscar", ctl = .uc(), trt = NULL, obs = 0.593,
            stat = function(r) r$ctl[["modsev_surv"]], label = "Moderate/severe BPD among survivors, Baby-OSCAR placebo (Gupta 2024)")
)

## run one target; returns the model statistic
bpd_run_target <- function(tg, n = 150, seed = 11, m = mod) {
  pop <- .mk_pop(tg$pop, n, seed)
  if (is.null(tg$trt)) {
    sc <- bpd_sim_pop(pop, tg$ctl, m = m)
    r <- list(ctl = bpd_endpoints(bpd_at(sc, pop)))
  } else {
    r <- bpd_trial(pop, tg$ctl, tg$trt, enrol = tg$enrol, enrol_day = tg$enrol_day, m = m)
  }
  tg$stat(r)
}
