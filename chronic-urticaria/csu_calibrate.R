## ============================================================
## CSU QSP model - calibration of the symptom map and of the
## responder / non-responder split to the pivotal trials.
##
## Method
## ------------------------------------------------------------
## The six fitted quantities split into two groups:
##
##   hScore, W50, I50   affect ONLY the $TABLE score map, i.e. how a
##                      wheal/itch burden becomes ISS7 and HSS7.  They
##                      do not enter the ODEs at all.
##   AD, sdAD, muF, sdF describe the virtual population (median and
##                      spread of the autoreactive drive, and the
##                      mean/SD of f_IgEind, the IgE-independent share
##                      of the drive that anti-IgE cannot reach).
##
## So the expensive ODE solve is done ONCE, over a wide "design"
## population, and both groups are then fitted on the stored
## trajectories:
##   - the score map is applied in closed form to the stored Wheal and
##     Itch states;
##   - the population parameters are handled by importance weighting
##     the design population towards the target distributions.
## A full objective evaluation is then arithmetic, so the fit takes
## seconds instead of hours.
##
## Targets (all week 12, all from verified sources in csu_references.md):
##   PEARL-1/2 (PMID 38008109)   baseline UAS7 29.4-31.1   -> 30.3
##   ASTERIA I (PMID 25046337)   placebo    UAS7<=6 11.3 %, UAS7=0  8.8 %
##                               oma 300 mg UAS7<=6 51.9 %, UAS7=0 35.8 %
##   REMIX-1/2 (PMID 40043237)   remibrutinib UAS7<=6 48.3 %, UAS7=0 29.5 %
##                               dUAS7 -19.7 vs placebo -12.8
##
## Run:  Rscript csu_calibrate.R      (writes csu_calibrated_params.R)
## ============================================================
suppressMessages({
  library(mrgsolve); library(dplyr); library(parallel)
})
source("csu_model_code.R")

NDES  <- 900                      # design population size
NCORE <- max(1, min(3, detectCores()))

TARGET <- list(
  base_uas7 = 30.3,
  pbo_d12   = -12.8, pbo_wcu = 11.3, pbo_crs =  8.8,
  oma_wcu   = 51.9,  oma_crs = 35.8,
  rem_d12   = -19.7, rem_wcu = 48.3, rem_crs = 29.5
)

## ---- 1. design population: deliberately WIDER than the target -----
AD_MU <- log(1.64); AD_SD <- 0.65      # proposal for AutoDrive0
F_LO  <- 0.01;      F_HI  <- 0.65      # proposal for f_IgEind (uniform)
L_LO  <- 0.02;      L_HI  <- 0.90      # proposal for AD_floor (uniform)
K_LO  <- 0.0;       K_HI  <- 3.5e-3     # proposal for k_remit (uniform)
## AD_floor is how FAR a patient can remit: a low floor means the
## autoreactive drive can fall almost to nothing (true spontaneous
## remission, which the placebo arms of these trials do show), a high
## floor means the disease plateaus.  Making it a per-patient property
## is what lets any patient reach UAS7 = 0.

set.seed(20261215)
iib <- rbinom(NDES, 1, 0.35)
design <- data.frame(
  ID         = seq_len(NDES),
  typeIIb    = iib,
  AutoDrive0 = exp(rnorm(NDES, AD_MU, AD_SD)),
  IgE0       = exp(rnorm(NDES, log(1.6), 0.80)) * ifelse(iib == 1, 0.45, 1),
  f_IgEind   = runif(NDES, F_LO, F_HI),
  AD_floor   = runif(NDES, L_LO, L_HI),
  f_nonH     = pmin(0.85, pmax(0.05, rnorm(NDES, 0.38, 0.12))),
  k_remit    = runif(NDES, K_LO, K_HI),
  CL_OMA     = exp(rnorm(NDES, log(0.00732), 0.25)),
  CL_AH      = exp(rnorm(NDES, log(1.45), 0.25))
)

## ---- 2. one ODE solve per arm, keeping the burden states ----------
ARMS <- list(pbo = list(ah_mg = 10),
             oma = list(ah_mg = 10, oma_mg = 300),
             rem = list(ah_mg = 10, rem_mg = 25))

message("solving ", length(ARMS), " arms x ", NDES, " patients ...")
raw <- mclapply(ARMS, function(a) {
  d <- do.call(csu_sim_pop,
               c(list(vpop = design, weeks = 12, delta = 12 * 168,
                      atol = 1e-7, rtol = 1e-6), a))
  b <- d[d$week == 0,  c("ID", "Wheal", "Itch")]
  w <- d[d$week >= 12, c("ID", "Wheal", "Itch")]
  names(b)[-1] <- paste0(names(b)[-1], "_0")
  names(w)[-1] <- paste0(names(w)[-1], "_12")
  merge(b, w, by = "ID")
}, mc.cores = NCORE)
stopifnot(all(sapply(raw, is.data.frame)))
message("done")

## ---- 3. the score map, applied in closed form ---------------------
score7 <- function(burden, k50, h) {
  b <- pmax(burden, 0)^h
  s <- 3 * b / (k50^h + b)          # daily score, 0-3
  pmin(21, floor(7 * s + 0.5))      # weekly integer sum, 0-21
}
uas7 <- function(W, I, W50, I50, h) score7(W, W50, h) + score7(I, I50, h)

## ---- 4. importance weights towards the target population ----------
wts <- function(AD, sdAD, muF, sdF, muL, sdL, muK, sdK) {
  wA <- dlnorm(design$AutoDrive0, log(AD), sdAD) /
        dlnorm(design$AutoDrive0, AD_MU,   AD_SD)
  wF <- dnorm(design$f_IgEind, muF, sdF) / (1 / (F_HI - F_LO))
  wL <- dnorm(design$AD_floor,  muL, sdL) / (1 / (L_HI - L_LO))
  wK <- dnorm(design$k_remit,   muK, sdK) / (1 / (K_HI - K_LO))
  w  <- wA * wF * wL * wK
  w[!is.finite(w)] <- 0
  w
}

obj <- function(x, report = FALSE) {
  x <- unname(x)
  AD <- x[1]; sdAD <- x[2]; h <- x[3]; W50 <- x[4]; muF <- x[5]; sdF <- x[6]
  muL <- x[7]; sdL <- x[8]; muK <- x[9]; sdK <- x[10]
  ## Keep every spread inside a range a real population could have, and
  ## inside what the design population can support: an unconstrained fit
  ## drives the spreads to zero, the importance weights collapse onto a
  ## handful of patients and the responder rates become noise.
  if (AD <= 0.2 || sdAD < 0.15 || sdAD > 0.55 || h <= 0.3 || W50 <= 0.02 ||
      muF < 0.01 || muF > 0.40 || sdF < 0.05 || sdF > 0.25 ||
      muL < 0.05 || muL > 0.80 || sdL < 0.10 || sdL > 0.40 ||
      muK < 2e-4 || muK > 2.5e-3 || sdK < 3e-4 || sdK > 1.5e-3) return(1e6)
  I50 <- 1.05 * W50
  w0  <- wts(AD, sdAD, muF, sdF, muL, sdL, muK, sdK)
  if (sum(w0) <= 0) return(1e6)

  ## entry criterion: UAS7 >= 16 on background antihistamine
  entry <- uas7(raw$pbo$Wheal_0, raw$pbo$Itch_0, W50, I50, h)
  keep  <- entry >= 16
  w     <- w0 * keep
  if (sum(w) <= 0) return(1e6)
  ess <- sum(w)^2 / sum(w^2)

  ep <- function(a) {
    u0 <- uas7(a$Wheal_0,  a$Itch_0,  W50, I50, h)
    u1 <- uas7(a$Wheal_12, a$Itch_12, W50, I50, h)
    c(base = weighted.mean(u0, w), d12 = weighted.mean(u1 - u0, w),
      wcu = 100 * weighted.mean(u1 <= 6, w),
      crs = 100 * weighted.mean(u1 < 0.5, w))
  }
  pbo <- ep(raw$pbo); oma <- ep(raw$oma); rem <- ep(raw$rem)

  r <- c((pbo["base"] - TARGET$base_uas7) / 1.2,
         (pbo["d12"]  - TARGET$pbo_d12)   / 2,
         (pbo["wcu"]  - TARGET$pbo_wcu)   / 5,
         (pbo["crs"]  - TARGET$pbo_crs)   / 5,
         (oma["wcu"]  - TARGET$oma_wcu)   / 5,
         (oma["crs"]  - TARGET$oma_crs)   / 5,
         (rem["d12"]  - TARGET$rem_d12)   / 2,
         (rem["wcu"]  - TARGET$rem_wcu)   / 5,
         (rem["crs"]  - TARGET$rem_crs)   / 5)
  ## hard floor on the effective sample size: below it the endpoint
  ## estimates are noise, whatever the SSE says
  if (ess < 120) return(1e6)
  sse <- sum(r^2)
  if (report) return(list(pbo = pbo, oma = oma, rem = rem,
                          sse = sse, ess = ess, n = sum(keep)))
  sse
}

## ---- 5. fit (cheap: restart from several starting points) ---------
starts <- list(
  c(1.64, 0.26, 2.4, 0.95, 0.15, 0.11, 0.45, 0.20, 1.0e-3, 6e-4),
  c(1.50, 0.22, 2.0, 0.80, 0.12, 0.14, 0.30, 0.22, 1.4e-3, 9e-4),
  c(1.75, 0.32, 2.8, 1.00, 0.08, 0.09, 0.40, 0.30, 1.6e-3, 1.0e-3),
  c(1.20, 0.40, 2.6, 1.60, 0.10, 0.12, 0.30, 0.25, 1.3e-3, 9e-4),
  c(1.00, 0.45, 3.0, 2.00, 0.09, 0.10, 0.25, 0.28, 1.5e-3, 1.1e-3),
  c(0.90, 0.50, 3.6, 2.40, 0.07, 0.12, 0.20, 0.30, 1.8e-3, 1.2e-3),
  c(1.35, 0.35, 2.2, 1.30, 0.11, 0.13, 0.35, 0.26, 1.2e-3, 8e-4),
  c(0.80, 0.52, 4.2, 2.80, 0.06, 0.11, 0.18, 0.32, 2.0e-3, 1.3e-3)
)
best <- NULL
for (s0 in starts) {
  f <- optim(s0, obj, method = "Nelder-Mead",
             control = list(maxit = 3000, reltol = 1e-10))
  f <- optim(f$par, obj, method = "Nelder-Mead",
             control = list(maxit = 3000, reltol = 1e-12))
  cat(sprintf("  start %-34s -> SSE %8.3f\n",
              paste(round(s0, 2), collapse = ","), f$value))
  if (is.null(best) || f$value < best$value) best <- f
}
p <- unname(best$par)
cat(sprintf("\nfitted: AutoDrive0 %.3f  sdAD %.3f  hScore %.3f  W50 %.3f\n        muF %.4f  sdF %.4f  muFloor %.3f  sdFloor %.3f  muRemit %.2e  sdRemit %.2e\n",
            p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], p[9], p[10]))
cat("SSE:", round(best$value, 3), "\n\n")

rep <- obj(best$par, report = TRUE)
cat(sprintf("virtual trial n = %d screened in, effective sample size %.0f\n\n",
            rep$n, rep$ess))
cat(sprintf("%-16s %9s %9s %9s %9s\n", "arm", "baseUAS7", "dUAS7", "UAS7<=6", "UAS7=0"))
row <- function(lbl, r) cat(sprintf("%-16s %9.1f %9.1f %9.1f %9.1f\n",
                                    lbl, r["base"], r["d12"], r["wcu"], r["crs"]))
row("placebo+AH", rep$pbo);  cat(sprintf("%-16s %9.1f %9.1f %9.1f %9.1f\n", "  target",
    TARGET$base_uas7, TARGET$pbo_d12, TARGET$pbo_wcu, TARGET$pbo_crs))
row("omalizumab300", rep$oma); cat(sprintf("%-16s %9s %9s %9.1f %9.1f\n", "  target",
    "-", "-", TARGET$oma_wcu, TARGET$oma_crs))
row("remibrutinib", rep$rem);  cat(sprintf("%-16s %9s %9.1f %9.1f %9.1f\n", "  target",
    "-", TARGET$rem_d12, TARGET$rem_wcu, TARGET$rem_crs))

writeLines(c(
  "## Auto-generated by csu_calibrate.R - do not edit by hand.",
  "## Symptom-map and population parameters fitted to ASTERIA I",
  "## (PMID 25046337), REMIX-1/2 (PMID 40043237) and the PEARL",
  "## baseline severity (PMID 38008109).  See csu_calibrate.R.",
  sprintf("csu_fitted <- list(AutoDrive0 = %.4f, hScore = %.4f, W50 = %.4f, I50 = %.4f)",
          p[1], p[3], p[4], 1.05 * p[4]),
  sprintf("csu_vpop_sd <- list(sdAD = %.4f, muF = %.4f, sdF = %.4f, muL = %.4f, sdL = %.4f, muK = %.3e, sdK = %.3e)",
          p[2], p[5], p[6], p[7], p[8], p[9], p[10])
), "csu_calibrated_params.R")
cat("\nwrote csu_calibrated_params.R\n")
