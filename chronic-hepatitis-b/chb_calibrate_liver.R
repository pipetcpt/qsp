## CHB QSP v2 — calibration of the liver-outcome parameters (run after chb_calibrate.R).
## KFP  : REVEAL >=1e6 copies 11-y cirrhosis 36.2 % (Iloeje 2006)
## BF   : advanced-fibrosis placebo HCC 7.4 % by 32.4 mo (Liaw 2004)
## KFR  : ETV ~6 y, >=1 Ishak point (>=0.67 Metavir) improvement in 88 % (Chang 2010),
##        scored among patients with baseline fibrosis F >= 1
## H0HCC, AV, LV50, SV are set directly from the REVEAL HCC incidence strata (Chen 2006).
source("chb_mrgsolve_model.R")
last <- function(o) o[!duplicated(o[, c("ID", "time")], fromLast = TRUE), ]
at <- function(o, t) o[abs(o$time - t) < 1e-6, ]
cur <- list(KFP = 0.0012, BF = 0.60, KFR = 0.00021)   # start values
po <- function() cur
fit1 <- function(name, lo, hi, f, target) {
  g <- function(x) { cur[[name]] <<- exp(x); f() - target }
  r <- uniroot(g, log(c(lo, hi)), tol = 1e-3)
  cur[[name]] <<- exp(r$root); cat(sprintf("  %-4s = %.4g (residual %.4f)\n", name, cur[[name]], r$f.root))
}
p_rv <- chb_pop(200, "eminus", seed = 31); p_rv$LV0 <- 6.5 - 0.765; p_rv$LS0 <- 3.3
set.seed(31); p_rv$F0 <- pmax(rnorm(200, 1.0, 0.6), 0)
f_cirr <- function() mean(at(last(chb_run(p_rv, chb_regimen("none"), end = 4015, delta = 4015, param_over = po())), 4015)$FIB >= 3.5)
p_lz <- chb_pop(300, "cirrhosis", seed = 36)
f_liaw <- function() mean(at(last(chb_run(p_lz, chb_regimen("none"), end = 985, delta = 985, param_over = po())), 985)$CUMHCC)
p_ch <- rbind(chb_pop(105, "eplus", seed = 33), chb_pop(45, "eminus", seed = 34)); p_ch$ID <- seq_len(150)
f_chang <- function() { o <- last(chb_run(p_ch, chb_regimen("ETV"), end = 2190, delta = 2190, param_over = po()))
  b <- at(o, 0); e <- at(o, 2190); k <- b$FIB >= 1   # a 1-point Ishak fall needs baseline fibrosis
  mean(b$FIB[k] - e$FIB[k] >= 0.67) }
sink("chb_calibration_output.txt", append = TRUE, split = TRUE)
cat("\nLiver outcomes (chb_calibrate_liver.R) —", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n")
## KFP and KFR are not jointly identifiable from these two targets: repeated sweeps
## scale both up by ~3x per round at a near-constant ratio (~330). One sweep
## (KFP -> KFR -> KFP) is therefore used; Chang 2010 is re-scored in chb_validate.R.
fit1("KFP", 1e-5, 5, f_cirr, 0.362)
fit1("KFR", 1e-6, 0.05, f_chang, 0.88)
fit1("KFP", 1e-5, 5, f_cirr, 0.362)
fit1("BF", 0.05, 3, f_liaw, 0.074)
cat("FITTED:", paste(names(cur), signif(unlist(cur), 4), sep = "=", collapse = ", "), "\n")
sink()
