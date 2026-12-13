## =============================================================================
## Cancer cachexia QSP v1.1 — virtual-trial layer
## 암 악액질 QSP v1.1 — 가상 임상시험 계층
##
## v1 started every "trial" patient at the tumour-free steady state with a small
## tumour seed, so the trial began in a weight-stable patient: ROMANA's entry
## criterion (>= 5 % weight loss in 6 months) and the ponsegromab phase 2 entry
## criterion (serum GDF-15 >= 1.5 ng/mL) were never met at randomisation.
##
## Here each archetype is simulated untreated from day 0 until it meets the
## trial's entry criterion (run-in). Randomisation happens on that day: every arm
## starts from the identical state, background anticancer therapy starts for all
## arms and holds the tumour at its randomisation size (stable disease: kill rate
## = Gompertz growth rate at that size; defined, not fitted), and the study drug
## starts in the active arm. Changes are measured from the randomisation day.
##
## Mixed-histology trials are weighted by their published case mix:
##   ponsegromab phase 2: NSCLC 40 %, pancreatic 32 %, colorectal 29 %
##   (colorectal is represented by the NSCLC archetype).
## Run from cancer-cachexia/: source("cacs_trials.R")
## =============================================================================
options(cacs.no_main = TRUE)
suppressPackageStartupMessages(source("cacs_mrgsolve_model.R"))

## Fitted values (cacs_fit.R writes cacs_fit.csv); defaults used before a fit.
FIT <- list(EMXANAG = 0.90, SLNW = 2.8, KDAPP = 20, EMXESPU = 0.40)
if (file.exists("cacs_fit.csv")) {
  .f <- read.csv("cacs_fit.csv")
  FIT[.f$parameter] <- as.list(.f$value)
}
fit_pars <- function() FIT[c("EMXANAG", "SLNW", "KDAPP", "EMXESPU")]

## ---- entry criteria --------------------------------------------------------
crit_cachexia <- function(d) d$PCTWL >= 5 | (d$BMI < 20 & d$PCTWL > 2)  # Fearon 2011
crit_romana   <- function(d) d$PCTWL >= 5 | d$BMI < 20                   # Temel 2016
crit_dobs     <- function(d) d$PCTWL >= 2                                # Dobs 2013
crit_pons     <- function(d) crit_cachexia(d) & d$GDFTOT >= 1.5          # Groarke 2024
crit_newdx    <- function(d) d$PCTWL >= 2                                # Sandhya 2023 (new diagnosis)

## Day on which an untreated archetype first meets an entry criterion, and the
## stable-disease kill rate for its tumour on that day.
enrol <- function(patient, crit, pars = list(), maxd = 900) {
  p <- modifyList(modifyList(patient, fit_pars()), pars)
  o <- mrgsim_df(param(mod, p), end = maxd, delta = 1)
  i <- which(crit(o))
  if (!length(i)) return(list(t0 = NA_real_, bg = NA_real_))
  T0 <- o$TUMOR[i[1]]
  kg <- if (is.null(p$KGROW)) as.list(param(mod))$KGROW else p$KGROW
  list(t0 = o$time[i[1]], bg = kg * log(as.list(param(mod))$TMAX / T0), T0 = T0)
}
## The run-in has no drug, so it does not depend on the fitted drug parameters:
## memoise it.
.enrol_cache <- new.env()
enrol_raw <- enrol
enrol <- function(patient, crit, pars = list(), maxd = 900) {
  key <- paste(deparse(list(patient, body(crit), pars, maxd)), collapse = "")
  if (is.null(.enrol_cache[[key]])) .enrol_cache[[key]] <- enrol_raw(patient, crit, pars, maxd)
  .enrol_cache[[key]]
}
enrol_day <- function(patient, crit, ...) enrol(patient, crit, ...)$t0

## Shift an event object (or NULL) so that it starts on day t0.
shift_ev <- function(e, t0) {
  if (is.null(e)) return(NULL)
  x <- as.data.frame(e); x$time <- x$time + t0
  as.ev(x)
}

## Simulate one arm from the randomisation day t0 for `weeks` weeks.
## `bg` = background anticancer therapy kill rate (1/d) from t0 onwards.
arm <- function(patient, t0, events = NULL, pars = list(), weeks = 12,
                bg = 0, extra_days = c()) {
  p <- modifyList(modifyList(patient, fit_pars()),
                  modifyList(list(ONCEFF = bg, ONCSTART = t0), pars))
  m <- param(mod, p)
  end <- t0 + 7 * weeks
  tg <- sort(unique(c(t0 + c(0, 7 * (0:weeks), extra_days), end)))
  e <- shift_ev(events, t0)
  o <- if (is.null(e)) mrgsim_df(m, end = end, add = tg, delta = 7)
       else mrgsim_df(m, events = e, end = end, add = tg, delta = 7)
  o <- o[!duplicated(o$time), ]
  o$day <- o$time - t0
  o
}
at <- function(o, day) o[which.min(abs(o$day - day)), ]
chg <- function(o, v, day) at(o, day)[[v]] - at(o, 0)[[v]]

## Placebo-corrected change of variable(s) v at `day` for one archetype.
trial_diff <- function(patient, crit, events, pars = list(), weeks = 12,
                       v = c("BW", "LBM", "GRIP", "FATM"), day = 7 * weeks) {
  en <- enrol(patient, crit); t0 <- en$t0
  pl <- arm(patient, t0, NULL, list(), weeks, bg = en$bg)
  ac <- arm(patient, t0, events, pars, weeks, bg = en$bg)
  c(sapply(v, function(x) chg(ac, x, day) - chg(pl, x, day)),
    setNames(sapply(v, function(x) chg(pl, x, day)), paste0("pl_", v)),
    setNames(sapply(v, function(x) chg(ac, x, day)), paste0("ac_", v)),
    t0 = t0)
}

## Case-mix weighted version (list of list(patient, weight)).
trial_mix <- function(mix, crit, events, ...) {
  r <- lapply(mix, function(z) trial_diff(z$p, crit, events, ...) * z$w)
  Reduce(`+`, r) / sum(sapply(mix, `[[`, "w"))
}
MIX_PONS <- list(list(p = pat_trial, w = 0.69), list(p = pat_panc, w = 0.32))

## Ponsegromab phase 2 regimen: SC q4w x 3 doses (days 0, 28, 56).
ev_pons_p2 <- function(mg) ev(amt = mg / 147000 * 1e6 * 0.65, cmt = CMT("POND"), ii = 28, addl = 2)
## Ponsegromab phase 1b: 200 mg SC q3w x 4 doses.
ev_pons_p1 <- function() ev(amt = 200 / 147000 * 1e6 * 0.65, cmt = CMT("POND"), ii = 21, addl = 3)
