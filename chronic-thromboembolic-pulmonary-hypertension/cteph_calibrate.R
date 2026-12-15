## ============================================================
## CTEPH QSP model v2 - parameter calibration
## ------------------------------------------------------------
## Seven parameters are fitted; everything else (all PK, all turnover
## rates, the Poiseuille resistance law, the RV-arterial coupling
## curve, the baseline fixed point) is literature-fixed or follows
## from the back-solve in $MAIN.
##
## The fit decomposes exactly, which is why no general optimiser is
## needed.  NT-proBNP and 6MWD are pure read-outs: nothing in the
## haemodynamics or the RV depends on them, so their four shape
## parameters can be solved in closed form once the three drug EC50s
## are known.  Each EC50 in turn controls one PVR anchor and is found
## by one-dimensional root finding.
##
##   EC50_RIO        <- CHEST-1 week-16 change in PVR          (uniroot)
##   EC50_ERA        <- MERIT-1 week-16 PVR ratio to baseline  (uniroot)
##   EC50_TRE        <- CTREPH  week-24 change in PVR          (uniroot)
##   K6_MAX, K6_DO2  <- CHEST-1 baseline 6MWD and its wk-16 change
##   BNP_MIN, KB_BNP <- CHEST-1 baseline NT-proBNP and its wk-16 change
##
## Run:  Rscript cteph_calibrate.R   (writes cteph_calibrated_params.R)
## ============================================================
suppressMessages({library(mrgsolve); library(dplyr)})
source("cteph_model_code.R")
at <- function(d, w) d[which.min(abs(d$week - w)), ]

## ---- Observed anchors ---------------------------------------
## CHEST-1   Ghofrani 2013 NEJM 369:319-29      PMID 23883377
OBS_PVR_D16  <- -226 ; OBS_6MWD_BL <- 342 ; OBS_6MWD_D16 <- 39
OBS_BNP_BL   <- 1508 ; OBS_BNP_D16 <- -291
## MERIT-1   Ghofrani 2024 Lancet Respir Med    PMID 38548406 (republished)
OBS_MAC_R16  <- 0.73
## CTREPH    Sadushi-Kolici 2019 Lancet Respir Med 7:239-48  PMID 30477763
OBS_TRE_D24  <- -206

run  <- function(p, ...) cteph_simulate(cteph_mod, params = as.list(p), ...)
base <- at(run(list(), weeks = 1), 0)
cat(sprintf("baseline PVR %.1f  mPAP %.2f  CI %.2f  DO2 %.3f  stress/RVF %.4f\n",
            base$PVRo, base$mPAPo, base$CIo, base$DO2o, base$STRESSo / base$RVF))

## ---- 1. the three drug EC50s --------------------------------
solve_ec50 <- function(name, lo, hi, target, sim_args, metric) {
  f <- function(x) {
    p <- setNames(list(x), name)
    v <- at(do.call(run, c(list(p), sim_args)), sim_args$weeks)
    metric(v) - target
  }
  r <- uniroot(f, lower = lo, upper = hi, tol = 1e-4)
  cat(sprintf("  %-9s = %9.4f   (residual %+.4f, %d iterations)\n",
              name, r$root, r$f.root, r$iter))
  r$root
}
cat("fitting drug potencies:\n")
EC50_RIO <- solve_ec50("EC50_RIO", 5, 2000, OBS_PVR_D16,
                       list(weeks = 16, rio_mg = 2.5), function(v) v$PVRo - base$PVRo)
EC50_ERA <- solve_ec50("EC50_ERA", 5, 5000, OBS_MAC_R16,
                       list(weeks = 16, mac_mg = 10),  function(v) v$PVRo / base$PVRo)
EC50_TRE <- solve_ec50("EC50_TRE", 0.05, 200, OBS_TRE_D24,
                       list(weeks = 24, tre_ng = 30),  function(v) v$PVRo - base$PVRo)

fit <- list(EC50_RIO = EC50_RIO, EC50_ERA = EC50_ERA, EC50_TRE = EC50_TRE)

## ---- 2. the 6MWD and NT-proBNP read-out curves ---------------
## Both are pure outputs, so with the EC50s fixed their drivers (DO2
## and wall stress x dilatation) are already determined and the shape
## parameters follow in closed form from the two CHEST-1 anchors.
b16 <- at(run(fit, weeks = 16, rio_mg = 2.5), 16)
b0  <- at(run(fit, weeks = 1), 0)

## 6MWD = K6_MAX * DO2 / (DO2 + K6_DO2), at DO2 = d0 -> y0 and d1 -> y1
d0 <- b0$DO2o ; d1 <- b16$DO2o
y0 <- OBS_6MWD_BL ; y1 <- OBS_6MWD_BL + OBS_6MWD_D16
K6_DO2 <- d0 * d1 * (y1 - y0) / (y0 * d1 - y1 * d0)
K6_MAX <- y0 * (d0 + K6_DO2) / d0
cat(sprintf("  K6_DO2    = %9.4f   K6_MAX = %9.2f   (DO2 %.3f -> %.3f)\n",
            K6_DO2, K6_MAX, d0, d1))

## NT-proBNP = BNP_MIN * (wall stress / RVF) ^ KB_BNP
s0 <- (b0$STRESSo  / b0$RVF)
s1 <- (b16$STRESSo / b16$RVF)
z0 <- OBS_BNP_BL ; z1 <- OBS_BNP_BL + OBS_BNP_D16
KB_BNP  <- log(z1 / z0) / log(s1 / s0)
BNP_MIN <- z0 / s0 ^ KB_BNP
cat(sprintf("  KB_BNP    = %9.4f   BNP_MIN = %9.2f  (driver %.4f -> %.4f)\n",
            KB_BNP, BNP_MIN, s0, s1))

fit <- c(fit, list(K6_MAX = K6_MAX, K6_DO2 = K6_DO2,
                   BNP_MIN = BNP_MIN, KB_BNP = KB_BNP))

## ---- 3. report ----------------------------------------------
base2 <- at(run(fit, weeks = 1), 0)
rio   <- at(run(fit, weeks = 16, rio_mg = 2.5), 16)
mac   <- at(run(fit, weeks = 16, mac_mg = 10 ), 16)
tre   <- at(run(fit, weeks = 24, tre_ng = 30 ), 24)
tab <- data.frame(
  anchor = c("CHEST-1 dPVR wk16", "MERIT-1 PVR ratio wk16", "CTREPH dPVR wk24",
             "CHEST-1 6MWD baseline", "CHEST-1 d6MWD wk16",
             "CHEST-1 NT-proBNP baseline", "CHEST-1 dNT-proBNP wk16"),
  observed = c(OBS_PVR_D16, OBS_MAC_R16, OBS_TRE_D24, OBS_6MWD_BL,
               OBS_6MWD_D16, OBS_BNP_BL, OBS_BNP_D16),
  model = round(c(rio$PVRo - base2$PVRo, mac$PVRo / base2$PVRo, tre$PVRo - base2$PVRo,
                  base2$SMWD, rio$SMWD - base2$SMWD, base2$NTBNP,
                  rio$NTBNP - base2$NTBNP), 3))
cat("\n"); print(tab, row.names = FALSE)

writeLines(c(
  "## Generated by cteph_calibrate.R - do not edit by hand.",
  "## Seven parameters fitted to CHEST-1 (PMID 23883377), MERIT-1",
  "## (PMID 38548406) and CTREPH (PMID 30477763).  See the header of",
  "## cteph_calibrate.R for which anchor determines which parameter.",
  "cteph_fitted <- list(",
  paste0("  ", names(fit), " = ", signif(unlist(fit), 7), collapse = ",\n"),
  ")"), "cteph_calibrated_params.R")
cat("\nwrote cteph_calibrated_params.R\n")
