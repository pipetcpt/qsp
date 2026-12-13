## =============================================================================
## bpd_fit.R — fit 9 parameters of the BPD QSP model v2 to 9 published numbers
## Run from bronchopulmonary-dysplasia/:  Rscript bpd_fit.R > bpd_fit_output.txt
## Training population: seed 11, n = 150 per target. Writes bpd_fit.csv, which
## bpd_mrgsolve_model.R reads. Held-out checks (bpd_validation.R) use seed 2026.
## Method: cyclic coordinate descent, one parameter per target (1-D Brent search
## on the log scale), three passes; targets are nearly separable by design.
## =============================================================================
suppressMessages({
  if (file.exists("bpd_fit.csv")) file.remove("bpd_fit.csv")   # start from the file defaults
  source("bpd_mrgsolve_model.R"); source("bpd_trials.R")
})
fit_map <- list(
  list(par = "H0",       tg = "C1", lo = 0.002, hi = 0.5),
  list(par = "BGA",      tg = "C2", lo = 0.05,  hi = 2.0),
  list(par = "RES",      tg = "C3", lo = 0.10,  hi = 1.0),
  list(par = "KFIO",     tg = "C9", lo = 0.2,   hi = 8.0),
  list(par = "CAF_EMAX", tg = "C4", lo = 0.05,  hi = 1.0),
  list(par = "EFF_VTV",  tg = "C5", lo = 0.02,  hi = 0.95),
  list(par = "GR_ECOMP", tg = "C6", lo = 0.02,  hi = 0.9),
  list(par = "HHX",      tg = "C7", lo = 1e-5,  hi = 0.02),
  list(par = "WR",       tg = "C8", lo = 0.01,  hi = 1.5)
)
N <- 150; SEED <- 11
cur <- mod
obj1 <- function(lv, fm) {
  m2 <- param(cur, setNames(list(exp(lv)), fm$par))
  v <- bpd_run_target(bpd_cal[[fm$tg]], n = N, seed = SEED, m = m2)
  (log(v) - log(bpd_cal[[fm$tg]]$obs))^2
}
t0 <- Sys.time()
for (pass in 1:3) {
  for (f in fit_map) {
    o <- optimize(obj1, c(log(f$lo), log(f$hi)), fm = f, tol = 0.01)
    cur <- param(cur, setNames(list(exp(o$minimum)), f$par))
    cat(sprintf("pass %d  %-9s = %.5g   (%s, log-error^2 %.2e)\n", pass, f$par, exp(o$minimum), f$tg, o$objective))
  }
}
cat("\nFinal fit on the training population:\n")
res <- data.frame(param = sapply(fit_map, `[[`, "par"), target = sapply(fit_map, `[[`, "tg"),
                  value = signif(sapply(fit_map, function(f) cur@param[[f$par]]), 5))
res$label <- sapply(res$target, function(k) bpd_cal[[k]]$label)
res$observed <- sapply(res$target, function(k) bpd_cal[[k]]$obs)
res$model <- round(sapply(res$target, function(k) bpd_run_target(bpd_cal[[k]], n = N, seed = SEED, m = cur)), 3)
print(res, row.names = FALSE)
write.csv(res[, c("param", "value", "target")], "bpd_fit.csv", row.names = FALSE)
cat("run time:", format(Sys.time() - t0), "\n")
