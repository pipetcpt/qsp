## =============================================================================
##  bex_fit.R — fits 4 parameters of bex_mrgsolve_model.R (v2.0) to 4 published numbers
##  Run from bronchiectasis/:  Rscript bex_fit.R > bex_fit_output.txt   (writes bex_fit.csv)
##  TRAINING population: seed 11, n = 80 per trial. Validation (bex_validation.R) uses an
##  independent population (seed 2026, n = 200) and never refits.
##
##   C1 GB   load-risk gradient: exacerbation odds ratio 1.20 per log10 CFU/mL (Chalmers 2012),
##           computed in the typical patient from a sustained small change in bacterial clearance
##   C2 GN   ASPEN: brensocatib 10 mg rate ratio 0.79 (Chalmers 2025)
##   C3 GM   EMBRACE: azithromycin 500 mg 3x/wk, 6 mo, rate ratio 0.38 (Wong 2012); EMAZ fixed 0.8
##   C4 KMAX tobramycin inhalation 28 d: P. aeruginosa density -3.0 log10 vs placebo
##           (geometric middle of Barker 2000 -4.54 and Guan 2023 -1.74)
## =============================================================================
if (file.exists("bex_fit.csv")) file.remove("bex_fit.csv")
source("bex_mrgsolve_model.R")
bex_fit <- list()
t0 <- Sys.time(); N <- 80; SEED <- 11
pops <- lapply(c(ASPEN = "ASPEN", EMBRACE = "EMBRACE", TIS = "TIS"), function(t) bex_pop(N, t, SEED))

## C4 first: microbiology depends on KMAX only (GB/GN/GM do not feed back on bacteria)
f4 <- function(lk) bex_trial("TIS28", pops$TIS, 28, fit = list(KMAX = exp(lk)))$dlog
r4 <- uniroot(function(lk) f4(lk) + 3.0, c(log(6), log(60)), tol = 1e-3)
KMAX <- exp(r4$root); cat(sprintf("C4 KMAX = %.3f /d  (TIS day-28 dlog10 = %.3f)\n", KMAX, f4(r4$root)))

grad <- function(fit) {
  pt <- bex_typical(); g <- bex_run("PBO", pt, 600, 600, fit = fit, extra = list(KXB = 0.3)); g <- g[g$time == 600, ]
  g$HRX^(1 / (g$LOGCFU - pt$B0L))
}
obj <- function(x, verbose = FALSE) {
  fit <- list(KMAX = KMAX, GB = exp(x[1]), GN = exp(x[2]), GM = exp(x[3]))
  r <- parallel::mclapply(list(list("BRN10", pops$ASPEN, 364), list("AZ500TIW", pops$EMBRACE, 182)),
                          function(a) bex_trial(a[[1]], a[[2]], a[[3]], fit = fit)$RR, mc.cores = 2)
  r1 <- grad(fit); r2 <- r[[1]]; r3 <- r[[2]]
  if (verbose) cat(sprintf("  GB %.4f GN %.4f GM %.4f -> gradient %.3f ASPEN %.3f EMBRACE %.3f\n",
                           fit$GB, fit$GN, fit$GM, r1, r2, r3))
  (log(r1 / 1.20))^2 + (log(r2 / 0.79))^2 + (log(r3 / 0.38))^2
}
op <- optim(c(log(0.08), log(0.1), log(1)), obj, method = "Nelder-Mead",
            control = list(maxit = 150, reltol = 1e-7))
obj(op$par, TRUE)
fit <- data.frame(param = c("KMAX", "GB", "GN", "GM"),
                  value = c(KMAX, exp(op$par)),
                  target = c("TIS 28 d dlog10 -3.0", "OR 1.20 per log10 CFU", "ASPEN 10 mg RR 0.79", "EMBRACE RR 0.38"))
print(fit); cat(sprintf("objective %.2e, convergence %d, %d evaluations, %.1f min\n", op$value, op$convergence,
                        op$counts[1], as.numeric(difftime(Sys.time(), t0, units = "mins"))))
write.csv(fit, "bex_fit.csv", row.names = FALSE)
