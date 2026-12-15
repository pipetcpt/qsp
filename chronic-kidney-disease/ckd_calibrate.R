## Calibration record for the CKD QSP model v2.
## Re-running this script reproduces the fitted values written into
## ckd_mrgsolve_model.R (it prints them; it does not edit the model file).
##   Stage 1 - acute / short-term targets, one parameter per target (root finding)
##   Stage 2 - chronic eGFR slopes, 5 parameters (kN, mMR, dHyp, wI, wD) against 4 targets
##     (one degree of freedom is left to the optimiser's start point; see report) (Nelder-Mead)
source("ckd_trials.R")
PATIENT <- list(egfr = 50, uacr = 1700, sbp = 145, dm = 1)
base <- ckd_build()
pt <- function(p) do.call(ckd_trial_patient, c(list(mod = param(base, p)), PATIENT))

short <- function(p, drug, amt, days = 120, background = list(ramipril = list(amt = 10))) {
  m <- pt(p)
  pl <- trial_arm(m, years = days / 365, background = background)
  tx <- trial_arm(m, setNames(list(list(amt = amt)), drug), years = days / 365, background = background)
  r <- function(v, d) (at(tx, d, v) / at(tx, 0, v)) / (at(pl, d, v) / at(pl, 0, v))
  dd <- function(v, d) (at(tx, d, v) - at(tx, 0, v)) - (at(pl, d, v) - at(pl, 0, v))
  list(dip14 = dd("eGFRo", 14), dip120 = dd("eGFRo", 120), u90 = r("UACR", 90), u120 = r("UACR", 120),
       dK = dd("K", 120), dSBP = dd("SBP", 30))
}

## targets (sources in ckd_validation_anchors.csv)
stage1 <- list(
  list(par = "dTGF",  lo = 0.0, hi = 0.3, f = function(p) short(p, "dapagliflozin", 10, 20)$dip14 + 2.61),
  list(par = "gMh",   lo = 0.0, hi = 0.8, f = function(p) short(p, "finerenone", 20, 120)$dip120 + 2.45),
  list(par = "uS",    lo = 0.0, hi = 0.6, f = function(p) short(p, "dapagliflozin", 10, 120)$u120 - 0.649),
  list(par = "uA",    lo = 0.0, hi = 1.5, f = function(p) short(p, "losartan", 100, 120, background = list())$u120 - 0.65),
  list(par = "gKm",   lo = 0.1, hi = 2.0, f = function(p) short(p, "finerenone", 20, 120)$dK - 0.23)
)

## ARTS-DN: two-parameter fit (IC50FIN, uM) to the four day-90 UACR ratios
arts <- c(`7.5` = 0.79, `10` = 0.76, `15` = 0.67, `20` = 0.62)
arts_obj <- function(x, prm) {
  p <- prm
  p$IC50FIN <- exp(x[1]); p$uM <- 0.8 * plogis(x[2])
  sum(sapply(names(arts), function(d) (short(p, "finerenone", as.numeric(d), 90)$u90 - arts[[d]])^2))
}

## chronic targets (DAPA-CKD T2D stratum, FIDELIO-DKD, RENAAL-scale RAS effect)
chronic <- function(p, verbose = FALSE) {
  m <- pt(p)
  yrs <- 2.6; end <- yrs * 365
  none <- trial_arm(m, years = yrs, background = list(), delta = 7)
  pl   <- trial_arm(m, years = yrs, delta = 7)
  dapa <- trial_arm(m, list(dapagliflozin = list(amt = 10)), years = yrs, delta = 7)
  fin  <- trial_arm(m, list(finerenone = list(amt = 20)), years = yrs, delta = 7)
  out <- c(untreated = slope(none, 120, end),
           placebo = slope(pl, 120, end),
           dapa_diff = slope(dapa, 14, end) - slope(pl, 14, end),
           fin_diff = slope(fin, 120, end) - slope(pl, 120, end))
  if (verbose) print(round(out, 3))
  out
}
chronic_target <- c(untreated = -5.0, placebo = -3.97, dapa_diff = 2.26, fin_diff = 1.31)
chronic_obj <- function(x, prm) {
  p <- prm
  p$kN <- exp(x[1]); p$mMR <- exp(x[2]); p$dHyp <- plogis(x[3]); p$wI <- exp(x[4]); p$wD <- exp(x[5])
  sum((chronic(p) - chronic_target)^2)
}

if (sys.nframe() == 0) {
  p <- as.list(param(base))
  p[c("kN", "wD", "mMR", "dHyp", "wI")] <- list(1e-4, 1, 0.6, 0.55, 0.4)
  for (pass in 1:2) {
    o <- optim(c(log(p$IC50FIN), qlogis(p$uM / 0.8)), arts_obj, prm = p, control = list(reltol = 1e-6))
    p$IC50FIN <- exp(o$par[1]); p$uM <- 0.8 * plogis(o$par[2])
    cat(sprintf("pass %d  IC50FIN = %.4f  uM = %.4f  (SSE %.5f)\n", pass, p$IC50FIN, p$uM, o$value))
    for (s in stage1) {
      p[[s$par]] <- uniroot(function(v) { q <- p; q[[s$par]] <- v; s$f(q) }, c(s$lo, s$hi), tol = 1e-4)$root
      cat(sprintf("pass %d  %-7s = %.4f\n", pass, s$par, p[[s$par]]))
    }
    o <- optim(c(log(p$kN), log(p$mMR), qlogis(p$dHyp), log(p$wI), log(p$wD)), chronic_obj, prm = p,
               control = list(reltol = 1e-6, maxit = 250))
    p$kN <- exp(o$par[1]); p$mMR <- exp(o$par[2]); p$dHyp <- plogis(o$par[3]); p$wI <- exp(o$par[4]); p$wD <- exp(o$par[5])
    cat(sprintf("pass %d  kN = %.6f  mMR = %.4f  dHyp = %.4f  wI = %.4f  wD = %.4f  (SSE %.5f)\n",
                pass, p$kN, p$mMR, p$dHyp, p$wI, p$wD, o$value))
  }
  chronic(p, verbose = TRUE)
  fit <- p[c("dTGF", "gMh", "uS", "uA", "gKm", "IC50FIN", "uM", "kN", "mMR", "dHyp", "wI", "wD")]
  print(signif(unlist(fit), 4))
  saveRDS(fit, "ckd_calibrated_params.rds")
}
