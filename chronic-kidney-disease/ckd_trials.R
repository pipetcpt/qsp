## Trial emulation helpers for the CKD QSP model (sourced by ckd_validate.R)
## Virtual DKD patient: untreated eGFR 48, UACR 1500 mg/g, SBP 145, T2D.
## Every trial starts with a 180-day ramipril 10 mg run-in (all of DAPA-CKD's
## T2D stratum and all of FIDELIO-DKD were on maximal RAS blockade), then
## randomises at day 180 = trial day 0.
if (!exists("ckd_code")) source("ckd_mrgsolve_model.R")

RUNIN <- 180
ckd_trial_patient <- function(mod = ckd_build(), ...) ckd_equilibrate(ckd_patient(mod, ...))

trial_arm <- function(mod, add = list(), years = 3, background = list(ramipril = list(amt = 10)),
                      delta = 1) {
  drugs <- background
  for (d in names(add)) drugs[[d]] <- modifyList(add[[d]], list(start = RUNIN))
  o <- ckd_sim(mod, drugs, end = RUNIN + years * 365, delta = delta)
  o$tday <- o$time - RUNIN
  o
}

at <- function(o, day, var = "eGFRo") o[[var]][which.min(abs(o$tday - day))]
slope <- function(o, d1, d2) (at(o, d2) - at(o, d1)) / ((d2 - d1) / 365)

trial_metrics <- function(mod, drug, amt, years = 2.6, acute_day = 14, chronic_from = 14) {
  pl <- trial_arm(mod, years = years)
  tx <- trial_arm(mod, setNames(list(list(amt = amt)), drug), years = years)
  end <- years * 365
  list(
    acute = (at(tx, acute_day) - at(tx, 0)) - (at(pl, acute_day) - at(pl, 0)),
    slope_pl = slope(pl, chronic_from, end), slope_tx = slope(tx, chronic_from, end),
    slope_diff = slope(tx, chronic_from, end) - slope(pl, chronic_from, end),
    uacr_ratio = (at(tx, 120, "UACR") / at(tx, 0, "UACR")) / (at(pl, 120, "UACR") / at(pl, 0, "UACR")),
    dK = (at(tx, 120, "K") - at(tx, 0, "K")) - (at(pl, 120, "K") - at(pl, 0, "K")),
    dSBP = (at(tx, 30, "SBP") - at(tx, 0, "SBP")) - (at(pl, 30, "SBP") - at(pl, 0, "SBP")),
    base_egfr = at(pl, 0), base_uacr = at(pl, 0, "UACR"),
    pl = pl, tx = tx)
}
