## =============================================================================
##  cinv_fit.R  (v1.1, 2026-12-14 validation)
##  Reproducible re-fit of the 9 FITTED parameters of cinv_mrgsolve_model.R.
##  v1 shipped "FITTED" values with no fitting code, and its two calibration
##  arms dosed ondansetron 8 mg IV although Hesketh 2003 (PMID 14559886) gave
##  32 mg IV on day 1 in BOTH arms.  This script re-fits against the same 9
##  anchors with the trial's real doses.
##    Rscript cinv_fit.R        (~3-5 min; prints the new parameter values)
##  OMEGA is not fitted: it is the solution of frailty_CR(6, OMEGA) = 0.02
##  (untreated cisplatin: ~6 episodes in 24 h and CR ~2 %), see README.
## =============================================================================
suppressMessages(source("cinv_mrgsolve_model.R"))

FIT_PARS <- c("EPPT", "WNKC", "WAP", "WAPD", "THR", "HMAX", "NAP", "NK50", "NN50")

ANCHORS <- data.frame(
  scen   = c(rep("S03_ond_dex", 3), rep("S04_ond_dex_apr", 3),
             "S00_natural_history", "S00_natural_history", "S13c_navari_control"),
  metric = c("CR_acute", "CR_delayed", "CR_overall",
             "CR_acute", "CR_delayed", "CR_overall",
             "emesis_24", "NN_overall", "NN_overall"),
  obs    = c(0.781, 0.558, 0.523, 0.892, 0.754, 0.727, 6.0, 0.02, 0.22),
  weight = c(1, 1, 1, 1, 1, 1, 1, 0.5, 1),
  source = c(rep("Hesketh 2003 control (ond 32 mg IV + dex 20/8 bid)", 3),
             rep("Hesketh 2003 aprepitant (ond 32 mg IV + dex 12/8 + apr)", 3),
             "untreated cisplatin natural history (Cubeddu 1996, PMID 8692546)",
             "untreated cisplatin natural history (Cubeddu 1996)",
             "Navari 2016 control arm"),
  stringsAsFactors = FALSE)

predict_anchors <- function(m = mod) {
  sc <- unique(ANCHORS$scen)
  ep <- lapply(sc, function(n) endpoints(run_scenario(n, m = m)))
  names(ep) <- sc
  mapply(function(n, k) ep[[n]][[k]], ANCHORS$scen, ANCHORS$metric)
}

fit_objective <- function(lp, base) {
  m <- do.call(param, c(list(mod), as.list(setNames(exp(lp), FIT_PARS))))
  pr <- tryCatch(predict_anchors(m), error = function(e) rep(NA, nrow(ANCHORS)))
  if (any(!is.finite(pr))) return(1e6)
  r <- log(pmax(pr, 1e-6) / ANCHORS$obs)
  sum(ANCHORS$weight * r^2) + 0.01 * sum((lp - base)^2)   # weak ridge to v1
}

if (sys.nframe() == 0L && !interactive()) {
  p0 <- unlist(as.list(param(mod))[FIT_PARS])
  base <- log(p0)
  cat("objective at v1 values:", fit_objective(base, base), "\n")
  f <- optim(base, fit_objective, base = base, method = "Nelder-Mead",
             control = list(maxit = 900, reltol = 1e-7))
  f <- optim(f$par, fit_objective, base = base, method = "Nelder-Mead",
             control = list(maxit = 600, reltol = 1e-8))
  est <- setNames(exp(f$par), FIT_PARS)
  cat("objective at fit:", f$value, " convergence:", f$convergence, "\n")
  print(signif(cbind(v1 = p0, v1.1 = est), 6))
  m <- do.call(param, c(list(mod), as.list(est)))
  out <- cbind(ANCHORS[, c("scen", "metric", "obs")], pred = predict_anchors(m))
  out$ratio <- out$pred / out$obs
  print(out, digits = 3, row.names = FALSE)
}
