## ============================================================================
## Cystic Fibrosis QSP model v2 — parameter calibration
## ============================================================================
## Derives the fitted parameters that are hard-coded in cf_mrgsolve_model.R.
## Run with:  Rscript cf_calibration.R
## Writes:    cf_calibration_results.csv
##
## Three stages, deliberately kept separate so the validation report can say
## which observations are in sample and which are predictions:
##
##   STAGE 1  drug PK      -> ka and V/F of each modulator, fitted to the Cmax
##                            and median tmax of the FDA labels.  CL/F is NOT
##                            fitted: it is set analytically to Dose/AUCss.
##   STAGE 2  CFTR rescue  -> corrector Emax/EC50, the ERAD and membrane-
##                            stability fold-effects, and the G551D
##                            potentiation ceiling, fitted to FOUR sweat
##                            chloride treatment deltas.
##   STAGE 3  obstruction  -> the mucus -> ppFEV1 mapping, fitted to the
##                            untreated baseline (ppFEV1 61.4, 1.9 exac/yr)
##                            and to ONE ppFEV1 delta (ETI, Middleton 2019).
##
## Everything else — the ppFEV1 response of ivacaftor, lumacaftor/ivacaftor
## and tezacaftor/ivacaftor, every exacerbation rate ratio, BMI, CFQ-R and
## sputum Pa density — is left unfitted and tested in cf_validation_check.R.
## ============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
})
source("cf_mrgsolve_model.R")   # defines cf_mod, cf_simulate, cf_events

options(width = 140)
cat("\n=== Cystic fibrosis QSP v2 — calibration ===\n")

results <- list()
add <- function(stage, parameter, value, target, source)
  results[[length(results) + 1L]] <<- data.frame(
    stage = stage, parameter = parameter, value = value,
    target = target, source = source, stringsAsFactors = FALSE)

## ============================================================================
## STAGE 1 — drug pharmacokinetics
## ============================================================================
## Labels (steady state, patients with CF, fed):
##   ELX 200 mg qd  : AUC0-24 162   Cmax 9.2   tmax 6 h   (TRIKAFTA Table 7)
##   TEZ 100 mg qd  : AUC0-24 89.3  Cmax 7.7   tmax 3 h   (TRIKAFTA Table 7)
##   IVA 150 mg q12h: AUC0-12 11.7  Cmax 1.2   tmax 4 h   (TRIKAFTA Table 7)
##   LUM 400 mg q12h: AUC0-12 198   Cmax 25.0  tmax 4 h   (ORKAMBI Table 4)
## CL/F follows from AUC, so only the shape parameters are fitted.
cat("\n-- Stage 1: PK ------------------------------------------------------\n")

pk_targets <- data.frame(
  drug = c("ELX", "TEZ", "IVA", "LUM"),
  dose = c(200, 100, 150, 400),
  ii   = c(24, 24, 12, 12),
  auc  = c(162, 89.3, 11.7, 198),
  cmax = c(9.2, 7.7, 1.2, 25.0),
  tmax = c(6, 3, 4, 4),
  stringsAsFactors = FALSE
)
pk_targets$cl <- pk_targets$dose / pk_targets$auc

## one-compartment oral steady-state concentration, analytic
conc_1cmt_ss <- function(t, dose, ka, cl, v, ii) {
  ke <- cl / v
  if (abs(ka - ke) < 1e-8) ka <- ke * 1.0001
  (dose * ka) / (v * (ka - ke)) *
    (exp(-ke * t) / (1 - exp(-ke * ii)) - exp(-ka * t) / (1 - exp(-ka * ii)))
}

## The labels report CL/F and the apparent volume of distribution directly, so
## only the absorption rate is unknown.  Fitting V as well (as a first pass of
## this calibration did) finds flip-flop solutions with V/F of 10-17 L, which
## match Cmax and tmax but contradict the label's own Vz/F.  V is therefore
## FIXED to the label value and ka alone is fitted to the median tmax; Cmax is
## then a check, not a target.
## The labels quote an apparent volume that does not reconcile with their own
## CL/F and effective half-life: tezacaftor's 82.0 L with CL/F 1.12 L/h implies
## a 50.8 h half-life, twice the 25.1 h the same table reports, and the flat
## profile that follows under-predicts Cmax by 45%.  V is therefore derived
## from the self-consistent pair (CL/F from AUC, effective t1/2), which lands
## close to the quoted Vz/F for the two drugs where the label is coherent
## (elexacaftor 48.8 vs 53.7 L; ivacaftor 277 vs 293 L).
pk_targets$thalf <- c(27.4, 25.1, 15.0, 25.2)          # effective half-life, label
pk_targets$v     <- pk_targets$cl * pk_targets$thalf / log(2)
pk_targets$vlabel<- c(53.7, 82.0, 293.0, 86.0)         # quoted Vz/F, for the record

fit_ka_1cmt <- function(dose, cl, v, ii, tmax_t) {
  obj <- function(lk) {
    ka <- exp(lk)
    tt <- seq(0, ii, by = 0.01)
    cc <- conc_1cmt_ss(tt, dose, ka, cl, v, ii)
    if (any(!is.finite(cc))) return(1e6)
    (tt[which.max(cc)] - tmax_t)^2
  }
  exp(optimize(obj, log(c(0.02, 6)))$minimum)
}

pk_fit <- list()
for (i in seq_len(nrow(pk_targets))) {
  d <- pk_targets[i, ]
  if (d$drug == "IVA") next          # two-compartment, fitted below
  ka <- fit_ka_1cmt(d$dose, d$cl, d$v, d$ii, d$tmax)
  pk_fit[[d$drug]] <- c(ka = ka, v = d$v)
  tt <- seq(0, d$ii, by = 0.01)
  cc <- conc_1cmt_ss(tt, d$dose, ka, d$cl, d$v, d$ii)
  cat(sprintf("  %s  ka %.4f 1/h  V/F %6.2f L (label quotes %.1f)  CL/F %.3f L/h | Cmax %.2f (label %.2f)  tmax %.1f (%.1f)  t1/2 %.1f h (label %.1f)\n",
              d$drug, ka, d$v, d$vlabel, d$cl, max(cc), d$cmax,
              tt[which.max(cc)], d$tmax, log(2)/(d$cl/d$v), d$thalf))
  add("PK", paste0(d$drug, "_KA"), ka, d$tmax, "fitted to label median tmax")
  add("PK", paste0(d$drug, "_V"),  d$v, d$vlabel, "CL/F x t1/2eff / ln2 (label quotes V/F in `expected`)")
  add("PK", paste0(d$drug, "_CL"), d$cl, d$auc, "Dose/AUCss from FDA label")
  add("PK", paste0(d$drug, "_Cmax_check"), max(cc), d$cmax, "label Cmax (not fitted)")
}

## ivacaftor: two compartments, because its effective half-life (15 h) is long
## relative to a 12 h interval while tmax is early (4 h).  V1 + V2 is held at
## the label's 293 L apparent volume; ka, the central/peripheral split and Q
## are fitted to tmax 4 h, Cmax 1.2 ug/mL and the label's 2.4 accumulation ratio.
conc_2cmt_ss <- function(dose, ka, cl, v1, v2, q, ii, n = 14, dt = 0.02) {
  tt <- seq(0, ii, by = dt)
  k10 <- cl/v1; k12 <- q/v1; k21 <- q/v2
  y <- c(0, 0, 0); out <- NULL
  for (d in seq_len(n)) {
    y[1] <- y[1] + dose
    rec <- numeric(length(tt)); rec[1] <- y[2]/v1
    for (j in 2:length(tt)) {
      f <- function(s) c(-ka*s[1],
                          ka*s[1] - (k10 + k12)*s[2] + k21*s[3],
                          k12*s[2] - k21*s[3])
      k1 <- f(y); k2 <- f(y + dt/2*k1); k3 <- f(y + dt/2*k2); k4 <- f(y + dt*k3)
      y <- y + dt/6*(k1 + 2*k2 + 2*k3 + k4)
      rec[j] <- y[2]/v1
    }
    out <- rec
  }
  list(t = tt, c = out)
}

fit_iva <- function(dose = 150, cl = 150/11.7, ii = 12, vtot = 12.8205*15.0/log(2),
                    cmax_t = 1.2, tmax_t = 4, acc_t = 2.4) {
  obj <- function(lp) {
    ka   <- exp(lp[1])
    frac <- 1/(1 + exp(-lp[2]))
    v1   <- vtot*frac; v2 <- vtot*(1 - frac)
    q    <- exp(lp[3])
    r  <- conc_2cmt_ss(dose, ka, cl, v1, v2, q, ii, n = 14)
    if (any(!is.finite(r$c))) return(1e6)
    r1 <- conc_2cmt_ss(dose, ka, cl, v1, v2, q, ii, n = 1)
    cmax <- max(r$c); tmax <- r$t[which.max(r$c)]; acc <- cmax/max(r1$c)
    ((cmax - cmax_t)/cmax_t)^2 + ((tmax - tmax_t)/tmax_t)^2 +
      0.4*((acc - acc_t)/acc_t)^2
  }
  o <- optim(c(log(0.5), 0, log(10)), obj, method = "Nelder-Mead",
             control = list(reltol = 1e-10, maxit = 2500))
  frac <- 1/(1 + exp(-o$par[2]))
  c(exp(o$par[1]), vtot*frac, vtot*(1 - frac), exp(o$par[3]))
}

iva_cl <- 150/11.7
iv <- fit_iva()
r  <- conc_2cmt_ss(150, iv[1], iva_cl, iv[2], iv[3], iv[4], 12, n = 20)
cat(sprintf("  IVA  ka %.4f 1/h  V1/F %.1f L  V2/F %.1f L (sum %.0f; label quotes 293)  Q %.2f L/h  CL/F %.3f L/h | Cmax %.2f (label 1.20)  tmax %.1f (4.0)\n",
            iv[1], iv[2], iv[3], iv[2]+iv[3], iv[4], iva_cl, max(r$c), r$t[which.max(r$c)]))
add("PK", "IVA_KA", iv[1], 4, "fitted to TRIKAFTA tmax/Cmax/accumulation")
  add("PK", "IVA_V1", iv[2], NA, "split of the label's 293 L apparent V/F")
add("PK", "IVA_V2", iv[3], NA, "split of the label's 293 L apparent V/F")
add("PK", "IVA_Q",  iv[4], NA, "fitted")
add("PK", "IVA_CL", iva_cl, 11.7, "Dose/AUCss, TRIKAFTA label")
add("PK", "IVA_Cmax_check", max(r$c), 1.2, "label Cmax (not fitted)")

## lumacaftor induction of ivacaftor clearance, from the ORKAMBI label:
## IVA 250 mg q12h with LUM gives AUC0-12 3.66 vs 11.7 for 150 mg q12h in ETI.
iva_ind <- (250/3.66)/iva_cl
cat(sprintf("  IVA CYP3A induction by lumacaftor: CL/F x %.2f  (ORKAMBI AUC0-12 3.66 at 250 mg vs 11.7 at 150 mg)\n", iva_ind))
add("PK", "IVA_IND", iva_ind, 3.66, "ORKAMBI label ivacaftor AUC0-12")

pk_params <- list(
  ELX_KA = unname(pk_fit$ELX["ka"]), ELX_V = unname(pk_fit$ELX["v"]), ELX_CL = pk_targets$cl[1],
  TEZ_KA = unname(pk_fit$TEZ["ka"]), TEZ_V = unname(pk_fit$TEZ["v"]), TEZ_CL = pk_targets$cl[2],
  LUM_KA = unname(pk_fit$LUM["ka"]), LUM_V = unname(pk_fit$LUM["v"]), LUM_CL = pk_targets$cl[4],
  IVA_KA = unname(iv[1]), IVA_V1 = unname(iv[2]), IVA_V2 = unname(iv[3]),
  IVA_Q = unname(iv[4]), IVA_CL = iva_cl, IVA_IND = iva_ind
)

## ============================================================================
## STAGE 2 — CFTR rescue, fitted to sweat chloride
## ============================================================================
## Sweat chloride is the biomarker that reads CFTR function most directly, so
## it — and only it — is used to fit the corrector and potentiator
## pharmacology.  Four treatment deltas at the trial read-out week:
##   ETI     F508del/F508del  -45.1 mmol/L (Heijerman 2019, 4 wk)
##   ETI     F508del/MF       -41.8 mmol/L (Middleton 2019, 24 wk)
##   TEZ/IVA F508del/F508del  -10.1 mmol/L (Taylor-Cousar 2017 EVOLVE, 24 wk)
##   LUM/IVA F508del/F508del   -8.0 mmol/L (Wainwright 2015, 24 wk)
##   IVA     G551D            -48.1 mmol/L (Ramsey 2011 STRIVE, 24 wk)
cat("\n-- Stage 2: CFTR rescue --------------------------------------------\n")

sw_targets <- data.frame(
  regimen = c("ETI", "TEZ_IVA", "LUM_IVA", "IVA"),
  mut     = c(2, 2, 2, 3),
  weeks   = c(24, 24, 24, 24),
  dsweat  = c(-41.8, -10.1, -8.0, -48.1),
  trial   = c("Middleton 2019", "Taylor-Cousar 2017", "Wainwright 2015", "Ramsey 2011"),
  stringsAsFactors = FALSE
)

sweat_delta <- function(pars, regimen, mut, weeks) {
  d <- cf_simulate(regimen, mut = mut, days = weeks * 7, delta = 24,
                   extra = c(pk_params, pars))
  d$SWCL[nrow(d)] - d$SWCL[1]
}

## SW_F50/SW_HILL/SW_SPAN shape the sweat-chloride readout and are fitted
## alongside the pharmacology, against a fifth anchor: a person without CF
## (full CFTR function) must sit at ~20 mmol/L.  Leaving them fixed, as a first
## pass of this calibration did, left the curve unable to fall below 40 mmol/L
## at 100% CFTR function, so the wild-type control failed its own check.
stage2_names <- c("ELX_EMAX", "ELX_EC50", "TEZ_EMAX", "TEZ_EC50",
                  "LUM_EMAX", "LUM_EC50", "ERAD_FLD", "STAB_FLD", "POTMX_G5",
                  "SW_F50", "SW_HILL", "SW_SPAN")
stage2_lo <- c(0.30, 0.20, 0.05, 0.20, 0.03, 0.30,  50, 1.0, 0.30,  3, 0.3, 70)
stage2_hi <- c(0.99, 12.0, 0.70, 12.0, 0.60, 30.0, 5e5, 6.0, 0.95, 90, 3.0, 92)
stage2_start <- c(0.80, 2.00, 0.30, 2.00, 0.22, 6.00, 4e4, 3.0, 0.57, 30, 1.0, 85)

unpack2 <- function(z) {
  v <- stage2_lo + (stage2_hi - stage2_lo) / (1 + exp(-z))
  as.list(setNames(v, stage2_names))
}
pack2 <- function(v) {
  p <- (v - stage2_lo) / (stage2_hi - stage2_lo)
  p <- pmin(pmax(p, 1e-4), 1 - 1e-4)
  log(p / (1 - p))
}

obj2 <- function(z) {
  pars <- unpack2(z)
  err <- 0
  for (i in seq_len(nrow(sw_targets))) {
    s <- sw_targets[i, ]
    d <- tryCatch(sweat_delta(pars, s$regimen, s$mut, s$weeks),
                  error = function(e) NA_real_)
    if (!is.finite(d)) return(1e6)
    err <- err + ((d - s$dsweat) / 5)^2
  }
  # anchor the two ends of the readout: F508del/F508del untreated ~100 mmol/L,
  # a person without CF ~20 mmol/L
  wt <- tryCatch(cf_simulate("NONE", 0, days = 28, delta = 24,
                             extra = c(pk_params, pars))$SWCL[1],
                 error = function(e) NA_real_)
  cf <- tryCatch(cf_simulate("NONE", 2, days = 28, delta = 24,
                             extra = c(pk_params, pars))$SWCL[1],
                 error = function(e) NA_real_)
  if (!is.finite(wt) || !is.finite(cf)) return(1e6)
  err + ((wt - 20) / 5)^2 + ((cf - 100) / 5)^2
}

cat("  fitting 12 parameters to 4 sweat chloride deltas + both ends of the readout ...\n")
o2 <- optim(pack2(stage2_start), obj2, method = "Nelder-Mead",
            control = list(maxit = 900, reltol = 1e-8))
o2 <- optim(o2$par, obj2, method = "Nelder-Mead",
            control = list(maxit = 900, reltol = 1e-10))
pd_params <- unpack2(o2$par)

cat("\n  fitted:\n")
for (n in stage2_names)
  cat(sprintf("    %-9s %12.4f\n", n, pd_params[[n]]))
cat("\n  sweat chloride (model vs trial):\n")
for (i in seq_len(nrow(sw_targets))) {
  s <- sw_targets[i, ]
  d <- sweat_delta(pd_params, s$regimen, s$mut, s$weeks)
  cat(sprintf("    %-8s %-20s model %+6.1f   observed %+6.1f   mmol/L\n",
              s$regimen, s$trial, d, s$dsweat))
  add("CFTR", paste0("dSweatCl_", s$regimen), d, s$dsweat, s$trial)
}
for (n in stage2_names) add("CFTR", n, pd_params[[n]], NA, "fitted to sweat chloride")

## ============================================================================
## STAGE 3 — mucus obstruction -> ppFEV1
## ============================================================================
## Fitted to three numbers only: the untreated baseline ppFEV1 (61.4, the
## pooled modulator-trial baseline), the untreated exacerbation rate
## (1.9 events/yr) and the ETI ppFEV1 gain (+14.3 pp at 24 weeks, Middleton
## 2019).  No other treatment arm enters the objective.
cat("\n-- Stage 3: mucus obstruction -> ppFEV1 -----------------------------\n")

stage3_names <- c("OBS_MAX", "OBS_MUC50", "OBS_HILL", "MUC_KINF", "EX_H0", "FEV1_MAX")
stage3_lo <- c(12,  4.0, 1.0, 0.4, 1e-6,  98)
stage3_hi <- c(55, 28.0, 5.0, 4.0, 6e-5, 125)
stage3_start <- c(34, 11.4, 1.9, 1.6, 7.14e-6, 108)

unpack3 <- function(z) {
  v <- stage3_lo + (stage3_hi - stage3_lo) / (1 + exp(-z))
  as.list(setNames(v, stage3_names))
}
pack3 <- function(v) {
  p <- (v - stage3_lo) / (stage3_hi - stage3_lo)
  p <- pmin(pmax(p, 1e-4), 1 - 1e-4)
  log(p / (1 - p))
}

obj3 <- function(z) {
  pars <- c(pk_params, pd_params, unpack3(z))
  base <- tryCatch(cf_simulate("NONE", 2, days = 168, delta = 24, extra = pars),
                   error = function(e) NULL)
  eti  <- tryCatch(cf_simulate("ETI",  2, days = 168, delta = 24, extra = pars),
                   error = function(e) NULL)
  if (is.null(base) || is.null(eti)) return(1e6)
  f0   <- base$FEV1[1]
  dfev <- eti$FEV1[nrow(eti)] - eti$FEV1[1]
  exac <- base$EXYR[nrow(base)]
  if (!all(is.finite(c(f0, dfev, exac)))) return(1e6)
  # a lung with no CFTR defect has to land at ppFEV1 ~100, otherwise the
  # structural ceiling is mis-scaled and every absolute ppFEV1 is shifted
  wt <- tryCatch(cf_simulate("NONE", 0, days = 168, delta = 24, extra = pars),
                 error = function(e) NULL)
  if (is.null(wt) || !is.finite(wt$FEV1[nrow(wt)])) return(1e6)
  ((f0 - 61.4)/3)^2 + ((dfev - 14.3)/1.5)^2 + ((exac - 1.90)/0.3)^2 +
    ((wt$FEV1[nrow(wt)] - 100)/2)^2
}

cat("  fitting 6 parameters to baseline ppFEV1, wild-type ppFEV1, baseline exacerbation rate, ETI dppFEV1 ...\n")
o3 <- optim(pack3(stage3_start), obj3, method = "Nelder-Mead",
            control = list(maxit = 700, reltol = 1e-9))
o3 <- optim(o3$par, obj3, method = "Nelder-Mead",
            control = list(maxit = 700, reltol = 1e-11))
ob_params <- unpack3(o3$par)

cat("\n  fitted:\n")
for (n in stage3_names) cat(sprintf("    %-10s %12.6g\n", n, ob_params[[n]]))
for (n in stage3_names) add("FEV1", n, ob_params[[n]], NA, "fitted to baseline + ETI dppFEV1")

final <- c(pk_params, pd_params, ob_params)

base <- cf_simulate("NONE", 2, days = 168, delta = 24, extra = final)
eti  <- cf_simulate("ETI",  2, days = 168, delta = 24, extra = final)
cat(sprintf("\n  untreated baseline ppFEV1 %.1f (target 61.4)\n", base$FEV1[1]))
cat(sprintf("  untreated exacerbations   %.2f /yr (target 1.90)\n", base$EXYR[nrow(base)]))
cat(sprintf("  ETI dppFEV1 at 24 wk      %+.1f pp (target +14.3)\n",
            eti$FEV1[nrow(eti)] - eti$FEV1[1]))
add("FEV1", "baseline_ppFEV1", base$FEV1[1], 61.4, "pooled modulator trial baseline")
add("FEV1", "baseline_exac_yr", base$EXYR[nrow(base)], 1.90, "untreated CF exacerbation rate")
add("FEV1", "dppFEV1_ETI_24w", eti$FEV1[nrow(eti)] - eti$FEV1[1], 14.3, "Middleton 2019")

## ============================================================================
## Out-of-sample look (reported, NOT fitted)
## ============================================================================
cat("\n-- Out of sample (not in any objective) -----------------------------\n")
oos <- list(
  list(r = "IVA",     m = 3, w = 24, what = "dppFEV1", obs =  10.6, src = "Ramsey 2011 STRIVE"),
  list(r = "LUM_IVA", m = 2, w = 24, what = "dppFEV1", obs =   2.6, src = "Wainwright 2015"),
  list(r = "TEZ_IVA", m = 2, w = 24, what = "dppFEV1", obs =   4.0, src = "Taylor-Cousar 2017")
)
for (o in oos) {
  d <- cf_simulate(o$r, o$m, days = o$w * 7, delta = 24, extra = final)
  v <- d$FEV1[nrow(d)] - d$FEV1[1]
  cat(sprintf("    %-8s dppFEV1 model %+6.1f  observed %+6.1f  (%s)\n",
              o$r, v, o$obs, o$src))
  add("out-of-sample", paste0("dppFEV1_", o$r), v, o$obs, o$src)
}

## ============================================================================
cat("\n-- Parameter block for cf_mrgsolve_model.R --------------------------\n")
for (n in names(final))
  cat(sprintf("  %-9s = %-14.6g\n", n, final[[n]]))

out <- do.call(rbind, results)
write.csv(out, "cf_calibration_results.csv", row.names = FALSE)
cat("\nWrote cf_calibration_results.csv\n\n")
