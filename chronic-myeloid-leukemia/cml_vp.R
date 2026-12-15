##############################################################################
# Virtual-population helpers for the CML v2 model (sourced by calibrate,
# validate and the Shiny app).  Requires cml_mrgsolve_model.R to be sourced.
##############################################################################

## Between-patient variability (log-normal SD unless stated).  Fitted values
## in cml_calibrated_params.rds override these defaults.
cml_omega_default <- list(
  SENS   = 1.0,   # patient EC50 multiplier (fitted: ENESTnd imatinib MMR by 5 y)
  ETA_CL = 0.30,  # PK clearance (Widmer 2006: 36 % CV imatinib; Dai 2008 dasatinib)
  RZ     = 1.0,   # immune responsiveness (fitted: EURO-SKI 6/24-month MRFS)
  WBC0   = 0.6,   # diagnosis WBC (median 80, ENESTnd/DASISION range 4-400)
  KTP    = 0.35,  # 1st-slope CV, Tang 2011 imatinib: 0.052 +/- 0.018 /day  [input]
  PQA    = 0.67   # 2nd-slope CV, Tang 2011 imatinib: 0.0057 +/- 0.0038 /day [input]
)

make_vp <- function(mod, n = 400, seed = 20261215, omega = NULL) {
  om <- if (is.null(omega)) cml_omega_default else modifyList(cml_omega_default, omega)
  p <- as.list(param(mod))
  set.seed(seed)
  z <- matrix(rnorm(6 * n), ncol = 6)
  data.frame(
    ID     = seq_len(n),
    SENS   = p$SENS * exp(om$SENS * z[, 1]),
    ETA_CL = om$ETA_CL * z[, 2],
    RZ     = p$RZ * exp(om$RZ * z[, 3]),
    WBC0   = pmin(400, pmax(12, p$WBC0 * exp(om$WBC0 * z[, 4]))),
    KTP    = p$KTP * exp(om$KTP * z[, 5]),
    PQA    = p$PQA * exp(om$PQA * z[, 6]),
    UDISC  = runif(n)          # used for treatment discontinuation (ITT endpoints)
  )
}

## Discontinuation of study drug (any reason) as a constant hazard fitted to the
## fraction still on treatment at 5 y in each trial (ENESTnd 5-y update:
## imatinib ~50 %, nilotinib 300 ~60 %; DASISION 5-y: imatinib 63 %, dasatinib 61 %).
on_tx_5y <- c(IM = 0.50, NIL = 0.60, DAS = 0.61, IM_DAS = 0.63, ASC = 0.75)
disc_time <- function(u, drug = "IM") {
  lam <- -log(on_tx_5y[[drug]]) / 1825
  -log(1 - u) / lam
}

## Simulate a regimen in a VP.  Returns the long data frame (time, ID, IS, WBC).
vp_run <- function(mod, idata, events, years, delta = 7, add = c(30, 91, 182, 336, 365),
                   cores = getOption("cml.cores", max(1, min(4, parallel::detectCores())))) {
  T <- years * 365
  m <- update(mod, rtol = 1e-6)
  one <- function(id) {
    out <- if (is.null(events)) mrgsim_i(m, id, end = T, delta = delta, add = add) else
      mrgsim_ei(m, events, id, end = T, delta = delta, add = add)
    as.data.frame(out)[, c("ID", "time", "IS", "WBC", "ANC", "PHPOS", "LSC", "RFRAC")]
  }
  chunks <- split(idata, cut(seq_len(nrow(idata)), min(cores, nrow(idata)), labels = FALSE))
  res <- if (cores > 1 && .Platform$OS.type == "unix")
    parallel::mclapply(chunks, one, mc.cores = cores) else lapply(chunks, one)
  do.call(rbind, res)
}

## Per-patient response summary.  If `tdisc` (named by ID) is given, the
## endpoints are intention-to-treat: a patient off study drug at time t is a
## non-responder at t, and 'by t' responses count only while on treatment.
vp_metrics <- function(d, tdisc = NULL) {
  d <- d[order(d$ID, d$time), ]
  sp <- split(d, d$ID)
  td <- function(x) if (is.null(tdisc)) Inf else tdisc[[as.character(x$ID[1])]]
  at <- function(x, t) if (td(x) < t) Inf else x$IS[which.min(abs(x$time - t))]
  by <- function(x, t, thr) any(x$IS[x$time <= min(t, td(x)) + 0.5 & x$time > 0] <= thr)
  do.call(rbind, lapply(sp, function(x) data.frame(
    ID = x$ID[1],
    IS3 = at(x, 91), IS6 = at(x, 182), IS12 = at(x, 365), IS48w = at(x, 336),
    EMR3 = at(x, 91) <= 10,
    CCyR12 = at(x, 365) <= 1,           # IS <= 1 % ~ complete cytogenetic response
    MMR12 = at(x, 365) <= 0.1,
    MMR48w = at(x, 336) <= 0.1,
    MMRby5 = by(x, 1825, 0.1),
    MR45by5 = by(x, 1825, 0.0032),
    MMRby42m = by(x, 1278, 0.1),
    WBC1 = x$WBC[which.min(abs(x$time - 30))],
    ANCmin = min(x$ANC[x$time <= 182])
  )))
}

## Treatment-free remission experiment (EURO-SKI design).
##   TKI for `years_on`, eligibility = IS <= 0.01 % (MR4) at every assessment in
##   the final year (DMR >= 1 y), then stop and follow `years_off`.
##   Relapse = IS > 0.1 % (loss of MMR).  Returns MRFS at 6, 12, 24 months.
vp_tfr <- function(mod, idata, drug = "IM", dose = 400, ii = 1, years_on = 7,
                   years_off = 2, half_dose_years = 0, elig_thr = 0.01, elig_years = 1) {
  Ton <- years_on * 365
  e <- if (half_dose_years > 0)
    combine_ev(tki(drug, dose, ii, 0, Ton - half_dose_years * 365),
               tki(drug, dose / 2, ii, Ton - half_dose_years * 365, Ton)) else
    tki(drug, dose, ii, 0, Ton)
  d <- vp_run(mod, idata, e, years_on + years_off, delta = 14)
  sp <- split(d, d$ID)
  res <- do.call(rbind, lapply(sp, function(x) {
    pre <- x$IS[x$time > Ton - elig_years * 365 & x$time <= Ton]
    post <- x[x$time > Ton, ]
    rel <- post$time[post$IS > 0.1]
    tr <- if (length(rel)) min(rel) - Ton else Inf
    data.frame(ID = x$ID[1], eligible = all(pre <= elig_thr), t_relapse = tr,
               IS_stop = x$IS[which.min(abs(x$time - Ton))])
  }))
  el <- res[res$eligible, ]
  mrfs <- function(m) mean(el$t_relapse > m * 30.4)
  list(n_eligible = nrow(el), frac_eligible = mean(res$eligible),
       MRFS6 = mrfs(6), MRFS12 = mrfs(12), MRFS24 = mrfs(24),
       frac_relapse_by6_of_24 = if (mean(el$t_relapse <= 24 * 30.4) > 0)
         mean(el$t_relapse <= 6 * 30.4) / mean(el$t_relapse <= 24 * 30.4) else NA,
       per_patient = res)
}

## DESTINY design: full dose for `years_full`, then half dose for 1 y.
## Cohorts by the last 12 months on full dose: MR4 throughout, or MMR throughout
## but not MR4.  Recurrence = IS > 0.1 % during the half-dose year.
vp_destiny <- function(mod, idata, drug = "IM", dose = 400, ii = 1, years_full = 4) {
  Tf <- years_full * 365
  e <- combine_ev(tki(drug, dose, ii, 0, Tf), tki(drug, dose / 2, ii, Tf, Tf + 365))
  d <- vp_run(mod, idata, e, years_full + 1, delta = 14)
  res <- do.call(rbind, lapply(split(d, d$ID), function(x) {
    pre <- x$IS[x$time > Tf - 365 & x$time <= Tf]
    post <- x$IS[x$time > Tf]
    data.frame(ID = x$ID[1],
               cohort = if (all(pre <= 0.01)) "MR4" else if (all(pre <= 0.1)) "MMR" else "none",
               recur = any(post > 0.1))
  }))
  list(MR4 = mean(res$recur[res$cohort == "MR4"]), MMR = mean(res$recur[res$cohort == "MMR"]),
       n = table(res$cohort))
}
