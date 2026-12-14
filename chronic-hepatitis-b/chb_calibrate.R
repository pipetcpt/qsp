## CHB QSP v2 — calibration of the fitted parameters (writes chb_calibration_output.txt)
## Fixed assumptions: KC 0.0005/d, DH 0.001/d, KAPOM 1.5 (see report).
## Each fitted parameter is matched to ONE calibration target, with common random
## numbers (fixed seeds). Two coordinate-descent rounds; fitted values are then
## hard-coded in chb_mrgsolve_model.R (CHB_POP and $PARAM) by hand.
## Run: Rscript chb_calibrate.R      (~10 min)
source("chb_mrgsolve_model.R")
N <- 250
last <- function(o) o[!duplicated(o[, c("ID", "time")], fromLast = TRUE), ]
at <- function(o, t) { o <- last(o); o[abs(o$time - t) < 1e-6, ] }

## Start values = round-1 results of a cold start (KAPMED 5e-4, FC 0.30, LSMU 5.6, THE 1.5, GIFN 1.6),
## see report; this run is the second coordinate-descent round.
cur <- list(KAPMED = 0.00058133, FC = 0.22303, LSMU = 8.0351, THE = 0.8474, GIFN = 2.3527)
popfor <- function(cohort, seed = 11) {
  pp <- CHB_POP; pp$KAPMED <- cur$KAPMED; pp$LSMU <- cur$LSMU; pp$KAPOM <- 1.5
  chb_pop(N, cohort, seed = seed, pop = pp, fc_pos = cur$FC)
}
po <- function() list(GIFN = cur$GIFN)
sim_etv <- function() last(chb_run(popfor("eplus"), chb_regimen("ETV"), end = 364, delta = 28, param_over = po()))
sim_peg <- function() last(chb_run(popfor("eplus"), chb_regimen("PEG"), end = 504, delta = 504, param_over = po()))

f_ccc  <- function(o) mean(o$LOGCCC[o$time == 364])                 # Wong 2013: -1.0
f_eloss<- function(o) mean(o$DLOGE[o$time == 336] < -cur$THE)      # Chang 2006: 0.21
f_hbs  <- function(o) mean(o$LOGS[o$time == 364] - o$LOGS[o$time == 0])  # Wong 2013: -0.2
f_und  <- function(o) mean(o$V[o$time == 336] < LLOQ_300c)         # Chang 2006: 0.67
f_peg  <- function(o) mean(o$DLOGE[o$time == 504] < -cur$THE)      # Lau 2005: 0.32

fit1 <- function(name, lo, hi, simf, metric, target, log = FALSE) {
  g <- function(x) { cur[[name]] <<- if (log) exp(x) else x; metric(simf()) - target }
  a <- if (log) log(lo) else lo; b <- if (log) log(hi) else hi
  r <- uniroot(g, c(a, b), tol = 1e-3, maxiter = 30)
  cur[[name]] <<- if (log) exp(r$root) else r$root
  cat(sprintf("  %-7s = %.5g  (residual %.4f)\n", name, cur[[name]], r$f.root))
}

sink("chb_calibration_output.txt", split = TRUE)
cat("CHB QSP v2 calibration —", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n")
cat("N =", N, "virtual HBeAg+ patients per evaluation, common random numbers\n\n")
for (round in 1:1) {
  cat("Round", round, "\n")
  fit1("KAPMED", 2e-5, 0.01, sim_etv, f_ccc, -1.0, log = TRUE)
  fit1("FC", 0.02, 0.95, sim_etv, f_hbs, -0.2)
  fit1("LSMU", 3, 9, sim_etv, f_und, 0.67)
  o <- sim_etv(); cur$THE <- -unname(quantile(o$DLOGE[o$time == 336], 0.21))
  cat(sprintf("  THE     = %.4g  (21st percentile of HBeAg log-change at wk 48)\n", cur$THE))
  fit1("GIFN", 0, 20, sim_peg, f_peg, 0.32)
}
o <- sim_etv(); p <- sim_peg()
cat("\nCheck at fitted values (ETV HBeAg+):\n")
cat(sprintf("  cccDNA 52 wk %.3f (target -1.0) | HBsAg 52 wk %.3f (-0.2) | <300 c 48 wk %.3f (0.67) | HBeAg loss 48 wk %.3f (0.21)\n",
            f_ccc(o), f_hbs(o), f_und(o), f_eloss(o)))
cat(sprintf("  Peg-IFN HBeAg loss wk 72 %.3f (0.32)\n", f_peg(p)))
cat("\nFITTED:", paste(names(cur), signif(unlist(cur), 4), sep = "=", collapse = ", "), "\n")
sink()
