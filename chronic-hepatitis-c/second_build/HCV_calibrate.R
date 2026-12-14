## CHC QSP v2 — calibration. Each fitted parameter is matched to ONE target by
## bisection with common random numbers (fixed seeds); coordinate descent over
## the virology block is repeated until no value moves by more than 2 %.
## Run from the model directory: Rscript HCV_calibrate.R  (~10 min)
## Writes HCV_calibration_output.txt. The fitted values are then copied into
## HCV_mrgsolve_model.R ($PARAM and HCV_POP), which is what validation uses.
source("HCV_mrgsolve_model.R")
N <- 300
sink("HCV_calibration_output.txt", split = TRUE)
cat("CHC QSP v2 calibration —", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "| N =", N, "\n\n")

svr_of <- function(arm, wk, cohort, pop = HCV_POP, par = list(), seed = 101) {
  p <- hcv_pop(N, cohort, seed = seed, pop = pop)
  e <- wk * 7 + 84
  hcv_svr(hcv_run(p, hcv_regimen(arm, wk), end = e, delta = e, param_over = par), wk * 7)
}
## bisection on a monotone function f(x) - target, on log scale when lg = TRUE
bisect <- function(f, target, lo, hi, lg = TRUE, it = 14, incr = TRUE) {
  tr <- function(x) if (lg) log(x) else x
  inv <- function(y) if (lg) exp(y) else y
  a <- tr(lo); b <- tr(hi)
  for (k in seq_len(it)) {
    mid <- (a + b) / 2; v <- f(inv(mid))
    if ((v < target) == incr) a <- mid else b <- mid
  }
  inv((a + b) / 2)
}

PAR <- list(TPEC50 = param(hcv_mod)$TPEC50, SGT3 = param(hcv_mod)$SGT3, ERBV = param(hcv_mod)$ERBV)
POP <- HCV_POP
for (round in 1:3) {
  old <- c(unlist(PAR), MUMED = POP$MUMED, EMU = POP$EMU, EGT23 = POP$EGT23)
  cat(sprintf("== Virology round %d\n", round))
  # C1 ION-3 LDV/SOF 8 wk 94 %  -> MU median
  POP$MUMED <- bisect(function(x) { q <- POP; q$MUMED <- x; svr_of("LDV/SOF", 8, "ion3", q, PAR) }, 0.94, 0.1, 3)
  # MU IIV is NOT fitted: a first attempt to fit it to ELECTRON 6 wk (68 %, n = 25) ran to the
  # upper bound (log-SD 2) because post-EOT cure under long-lived ledipasvir keeps 6-wk SVR >= 66 %
  # at any spread. MUOM is fixed at 0.3 (assumption) and ELECTRON 6 wk is a held-out test (T).
  # C3 FISSION GT2 SOF+RBV 12 wk 97 % -> SOF-TP EC50 (higher EC50 lowers SVR)
  PAR$TPEC50 <- bisect(function(x) { r <- PAR; r$TPEC50 <- x; svr_of("SOF+RBV", 12, "gt2", POP, r) }, 0.97, 0.05, 2, incr = FALSE)
  # C4 FISSION GT3 SOF+RBV 12 wk 56 % -> GT3 SOF shift
  PAR$SGT3 <- bisect(function(x) { r <- PAR; r$SGT3 <- x; svr_of("SOF+RBV", 12, "gt3", POP, r) }, 0.56, 0.5, 5, incr = FALSE)
  # C5 Fried PR 48 wk GT1 46 % -> IFN Emax logit mean
  POP$EMU <- bisect(function(x) { q <- POP; q$EMU <- x; svr_of("PEG+RBV", 48, "gt1_pr", q, PAR) }, 0.46, -6, 6, lg = FALSE)
  # C6 Fried PEG alone 48 wk GT1 21 % -> RBV max replication block (larger ERBV raises PR, not PEG mono:
  #    fit on the PR-minus-PEG difference 46 - 21 = 25 points, holding EMU)
  PAR$ERBV <- bisect(function(x) { r <- PAR; r$ERBV <- x; svr_of("PEG+RBV", 48, "gt1_pr", POP, r) - svr_of("PEG", 48, "gt1_pr", POP, r) },
                     0.25, 0.01, 0.95, lg = FALSE)
  # C7 Manns 2001 PR 48 wk GT2/3 ~80 % -> GT2/3 IFN logit shift
  POP$EGT23 <- bisect(function(x) { q <- POP; q$EGT23 <- x; svr_of("PEG+RBV", 48, "gt23_pr", q, PAR) }, 0.80, -4, 8, lg = FALSE)
  new <- c(unlist(PAR), MUMED = POP$MUMED, EMU = POP$EMU, EGT23 = POP$EGT23)
  print(signif(new, 4))
  chg <- max(abs(new - old) / pmax(abs(old), 0.05))
  cat(sprintf("max relative change %.3f\n\n", chg))
  if (chg < 0.02) break
}
cat("Check at fitted values:\n")
cat(sprintf("  C1 ION-3 8 wk %.3f (0.94) | [T] ELECTRON 6 wk %.3f (0.68) | C3 GT2 SOF+RBV %.3f (0.97) | C4 GT3 SOF+RBV %.3f (0.56)\n",
            svr_of("LDV/SOF", 8, "ion3", POP, PAR), svr_of("LDV/SOF+RBV", 6, "electron", POP, PAR),
            svr_of("SOF+RBV", 12, "gt2", POP, PAR), svr_of("SOF+RBV", 12, "gt3", POP, PAR)))
cat(sprintf("  C5 PR GT1 %.3f (0.46) | C6 PEG mono GT1 %.3f (0.21) | C7 PR GT2/3 %.3f (0.80)\n\n",
            svr_of("PEG+RBV", 48, "gt1_pr", POP, PAR), svr_of("PEG", 48, "gt1_pr", POP, PAR),
            svr_of("PEG+RBV", 48, "gt23_pr", POP, PAR)))

## ---------------- Liver block ----------------
cat("== Liver round\n")
nat <- function(kfp) {   # Poynard 1997: median fibrosis progression 0.133 Metavir units / y from F0
  p <- hcv_pop(N, "natural", seed = 201, pop = POP)
  o <- hcv_at(hcv_run(p, hcv_regimen("none"), end = 7300, delta = 7300, param_over = c(PAR, list(KFP = kfp))), 7300)
  median(o$FIB / 20)
}
KFP <- bisect(nat, 0.133, 1e-6, 1e-2)
reg <- function(kfr) {   # D'Ambrosio 2012: cirrhosis regression in 61 % at 61 months after SVR
  p <- hcv_pop(N, "gt2", seed = 202, pop = POP); p$F0 <- 4; p$CIRR <- 1
  o <- hcv_run(p, hcv_regimen("SOF/VEL", 12), end = 84 + 1855, delta = 84 + 1855,
               param_over = c(PAR, list(KFP = KFP, KFR = kfr)))
  d <- hcv_at(o, 84 + 1855); d <- d[d$CURED > 0.5, ]
  mean(d$FIB < 3.5)
}
KFR <- bisect(reg, 0.61, 1e-6, 1e-2)
hcc <- function(h0) {    # van der Meer 2012: 10-y HCC 21.8 % without SVR, advanced fibrosis
  p <- hcv_pop(N, "advanced", seed = 203, pop = POP)
  o <- hcv_at(hcv_run(p, hcv_regimen("none"), end = 3650, delta = 3650,
                      param_over = c(PAR, list(KFP = KFP, KFR = KFR, H0 = h0))), 3650)
  mean(o$PHCC)
}
H0 <- bisect(hcc, 0.218, 1e-7, 1e-2)
cat(sprintf("KFP %.4g /d (median progression %.3f /y) | KFR %.4g /d (regression %.3f) | H0 %.4g /d (10-y HCC %.3f)\n\n",
            KFP, nat(KFP), KFR, reg(KFR), H0, hcc(H0)))
cat("FITTED (copy into HCV_mrgsolve_model.R):\n")
print(signif(c(unlist(PAR), MUMED = POP$MUMED, EMU = POP$EMU, EGT23 = POP$EGT23,
               KFP = KFP, KFR = KFR, H0 = H0), 4))
sink()
