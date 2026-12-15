##############################################################################
# CML v2 calibration: one target per parameter, coordinate-wise root finding
# on a fixed virtual population (common random numbers).   Rscript cml_calibrate.R
#
#  parameter   target (all intention-to-treat, first-line CML-CP)
#  KTP         ENESTnd imatinib  BCR-ABL <= 10 % at 3 mo  = 67 %   (PMID 26837842 / 20525993)
#  EC50_IM     ENESTnd imatinib  MMR at 12 mo             = 22 %   (20525993)
#  KQ          ENESTnd imatinib  MR4.5 by 5 y             = 31 %   (26837842)
#  omega SENS  ENESTnd imatinib  CCyR by 12 mo (IS<=1 %)  = 65 %   (20525993)
#  EC50_NIL    ENESTnd nilotinib 300 BID MMR at 12 mo     = 44 %   (20525993)
#  EC50_DAS    DASISION dasatinib MMR by 12 mo            = 46 %   (20525995)
#  EC50_ASC    ASC4FIRST asciminib 80 QD MMR at wk 48     = 67.7 % (38820078)
#  RZ (median) EURO-SKI MRFS at 6 mo                      = 61 %   (29735299)
#  omega RZ    EURO-SKI MRFS at 24 mo                     = 50 %   (29735299)
##############################################################################
suppressPackageStartupMessages({ library(mrgsolve); library(dplyr) })
source("cml_mrgsolve_model.R"); source("cml_vp.R")

N <- 400
mod0 <- cml_model()
theta <- list(KTP = 0.0958, EC50_IM = 1.57, KQ = 0.0365, EC50_NIL = 0.77, EC50_DAS = 0.0035,
              EC50_ASC = 0.1, RZ = 0.3)   # start = pass-1 values of the first run
omega <- list(SENS = 1.0, RZ = 1.0)
if (file.exists("cml_calibrated_params.rds")) {          # warm start
  cp <- readRDS("cml_calibrated_params.rds")
  theta <- modifyList(theta, cp$typical[names(theta)]); omega <- modifyList(omega, cp$omega)
}

cur_mod <- function() param(mod0, theta)
cur_vp  <- function(m) make_vp(m, N, omega = omega)
tdisc_for <- function(vp, drug) setNames(disc_time(vp$UDISC, drug), vp$ID)

arm <- function(drug, dose, ii, years) {
  m <- cur_mod(); vp <- cur_vp(m)
  d <- vp_run(m, vp, tki(drug, dose, ii, 0, years * 365), years)
  vp_metrics(d, tdisc_for(vp, drug))
}
imat <- function() arm("IM", 400, 1, 5)

## generic 1-D log-scale root finder on a (noisy, monotone) rate
fit1 <- function(name, target, f, lo, hi, is_omega = FALSE) {
  g <- function(lx) {
    if (is_omega) omega[[name]] <<- exp(lx) else theta[[name]] <<- exp(lx)
    v <- f(); cat(sprintf("   %-9s = %.5g -> %.3f (target %.3f)\n", name, exp(lx), v, target)); v - target
  }
  old <- if (is_omega) omega[[name]] else theta[[name]]
  r <- tryCatch(uniroot(g, log(c(lo, hi)), tol = 0.03, maxiter = 12)$root,
                error = function(e) { cat("   uniroot:", conditionMessage(e), "- kept", old, "\n"); log(old) })
  if (!is.na(r)) { if (is_omega) omega[[name]] <<- exp(r) else theta[[name]] <<- exp(r) }
}

tfr <- function() {
  m <- cur_mod(); vp <- cur_vp(m)
  vp_tfr(m, vp, "IM", 400, 1, years_on = 7, years_off = 2)
}

for (pass in 1:2) {
  cat("==== pass", pass, "====\n")
  fit1("KTP",     0.67, function() mean(arm("IM", 400, 1, 0.26)$EMR3), 0.01, 0.5)
  fit1("EC50_IM", 0.22, function() mean(arm("IM", 400, 1, 1.01)$MMR12), 0.05, 10)
  fit1("KQ",      0.31, function() mean(imat()$MR45by5), 1e-4, 0.5)
  fit1("SENS",    0.65, function() mean(arm("IM", 400, 1, 1.01)$CCyR12), 0.1, 3, is_omega = TRUE)
  fit1("EC50_NIL", 0.44, function() mean(arm("NIL", 300, 0.5, 1)$MMR12), 0.02, 10)
  fit1("EC50_DAS", 0.46, function() mean(arm("DAS", 100, 1, 1)$MMR12), 1e-4, 0.5)
  fit1("EC50_ASC", 0.677, function() mean(arm("ASC", 80, 1, 1)$MMR48w), 0.002, 10)
  fit1("RZ",      0.61, function() tfr()$MRFS6,  0.01, 5)
  fit1("RZ",      0.50, function() tfr()$MRFS24, 0.05, 4, is_omega = TRUE)
  saveRDS(list(typical = theta, omega = omega, N = N, date = Sys.Date()),
          "cml_calibrated_params.rds")
  print(unlist(theta)); print(unlist(omega))
}
cat("saved cml_calibrated_params.rds\n")
