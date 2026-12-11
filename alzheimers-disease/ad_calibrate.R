## ============================================================================
## Alzheimer's disease QSP model v2.0 — calibration script (2026-12-11)
## Re-runs the sequential fits used to set the parameters in ad_mrgsolve_model.R.
## It prints the fitted values; they were copied into $PARAM by hand.
##   Stage A  amyloid kinetics, typical patient (Villemagne 2013, Jack 2013,
##            Gueorguieva 2025 re-accumulation)
##   Stage B  tau / neurodegeneration timeline (Villemagne 2013) with tau growth
##            in early AD mostly amyloid-independent (Mintun 2021 tau PET)
##   Stage C  trial-level parameters on virtual cohorts: KN (CLARITY placebo),
##            KMAX_LEC (CLARITY amyloid), WA (CLARITY CDR-SB), KMAX_DNM
##            (majority cleared by 52 wk, Gueorguieva 2023), TSC (tau-PET scale), ARIA (KAR, CAR_LEC),
##            FD (Birks 2018 MMSE), FM (DOMINO memantine)
## Run: Rscript ad_calibrate.R   (from the alzheimers-disease directory; ~15 min)
## ============================================================================
source("ad_mrgsolve_model.R")
mod0 <- ad_mod()
P <- list()
M <- function() if (length(P)) do.call(param, c(list(mod0), P)) else mod0
ETA_TYP <- -0.42

typ <- function(pp = list()) {
  d <- do.call(ad_natural, c(list(M(), end_age = 100, delta = AD_Y / 24, ETA_CLR = ETA_TYP), pp))
  f <- function(v, x) { i <- which(v >= x)[1]; if (is.na(i)) 200 else d$AGE[i] }
  # accumulation rate vs amyloid level (run extended to 125 y so the plateau is reached)
  de <- do.call(ad_natural, c(list(M(), end_age = 125, delta = AD_Y / 24, ETA_CLR = ETA_TYP), pp))
  r <- function(x) { i <- which(de$CL >= x)[1]; if (is.na(i) || i + 24 > nrow(de)) 0 else de$CL[i + 24] - de$CL[i] }
  st <- ad_state_at(d, 78); st$I_PLQ <- 5; st$I_ABO <- -1; st$I_VASC <- 0.05
  rg <- do.call(ad_treat, c(list(character(0), start_age = 78, weeks = 104, mod = M(), state = st,
                                 ETA_CLR = ETA_TYP), pp))
  i32 <- which(d$CDRSB >= 3.2)[1]
  tau_dep <- NA
  if (!is.na(i32)) {
    pr <- modifyList(as.list(param(M())), pp)
    tt <- d$TAU[i32]; aex <- max(d$CL[i32] - pr$ATHR, 0); amyd <- aex / (aex + pr$A50)
    g <- pr$KT0 * amyd + pr$KT * (amyd + pr$FT) * tt * (1 - tt / pr$TMAX)
    tau_dep <- 1 - pr$KT * pr$FT * tt * (1 - tt / pr$TMAX) / g
  }
  j <- which(d$AGE >= d$AGE[i32] + 1.5)[1]
  list(cl40 = d$CL[which.min(abs(d$AGE - 40))], a18 = f(d$CL, 18), a46 = f(d$CL, 46), a118 = f(d$CL, 118), r10 = r(10), r60 = r(60), r140 = r(140),
       regrow = (rg$CL[nrow(rg)] - 5) / 2, dem = f(d$CDRSB, 4.5) - f(d$CL, 46),
       mci = f(d$CDRSB, 4.5) - f(d$CDRSB, 1), rate = if (is.na(j)) 0 else (d$CDRSB[j] - d$CDRSB[i32]) / 1.5,
       tau = if (is.na(i32)) 0 else d$TAU_SUVR[i32], tau_dep = tau_dep)
}
fitp <- function(nm, objf, maxit = 400, restarts = 2) {
  p0 <- log(sapply(nm, function(n) if (!is.null(P[[n]])) P[[n]] else param(mod0)[[n]]))
  best <- NULL
  for (k in seq_len(restarts)) {
    o <- optim(p0 + (k > 1) * rnorm(length(p0), 0, 0.15), function(lp) {
      pp <- as.list(exp(lp)); names(pp) <- nm
      r <- tryCatch(typ(pp), error = function(e) NULL); if (is.null(r)) 1e6 else objf(r) },
      control = list(maxit = maxit))
    if (is.null(best) || o$value < best$value) best <- o
  }
  pp <- as.list(exp(best$par)); names(pp) <- nm
  P[names(pp)] <<- pp
  cat("objective", best$value, "\n"); print(unlist(pp), digits = 4)
}
## ---- Stage A ----
set.seed(11)
if (Sys.getenv("AD_SKIP_A") != "1") fitp(c("G0", "A0", "PREF", "VCLR", "KCLR", "PMAX"), restarts = 3, function(r)
  ((r$a46 - r$a18 - 12) / 1.2)^2 + ((r$a118 - r$a46 - 19.2) / 1.5)^2 + ((r$regrow - 2.8) / 0.3)^2 +
  10 * max(0, r$r140 - 0.6 * r$r60)^2 + 10 * max(0, r$r10 - 0.8 * r$r60)^2 + 5 * (r$r140 <= 0) +
  2 * max(0, r$cl40 - 3)^2 + ((r$a46 - 62) / 4)^2)
print(unlist(typ()[1:8]))
## ---- Stage B ----
if (Sys.getenv("AD_SKIP_B") != "1") fitp(c("KT0", "KT", "FT", "KN", "ATHR", "A50"), function(r)
  ((r$dem - 17) / 1)^2 + ((r$mci - 3.3) / 0.4)^2 + ((r$rate - 1.1) / 0.1)^2 + ((r$tau - 1.35) / 0.04)^2 +
  ((min(r$tau_dep, 1) - 0.25) / 0.05)^2)
print(unlist(typ()[9:13]))
## ---- Stage C ----
# tau-PET scale: low/medium-tau share of the TRAILBLAZER-ALZ 2 cohort = 68 % (Sims 2023)
P$TSC <- uniroot(function(k) { P$TSC <<- k; tb <- ad_enroll(ad_pop_sim(ad_pop(), M()), ad_pop(), n = 300,
  cdr = c(1.4, 6.9), cl_min = 37, tau = c(1.15, Inf), age = c(50, 85), seed = 2)
  mean(1.10 + k * tb$I_TAU <= 1.46) - 0.68 }, c(0.3, 3), tol = 1e-3)$root
co <- ad_cohorts(M()); cl <- co$clarity; tb <- co$tb
chg <- function(co, drugs, wk, v, ...) ad_change(ad_trial(co, drugs, wk, M(), ...), v, wk)
P$KN <- uniroot(function(k) { P$KN <<- k; co2 <- ad_cohorts(M()); cl <<- co2$clarity
  chg(cl, character(0), 78, "CDRSB") - 1.66 }, c(0.03, 3), tol = 1e-3)$root
co <- ad_cohorts(M()); cl <- co$clarity; tb <- co$tb
low <- tb[1.10 + P$TSC * tb$I_TAU <= 1.46, ]
P$KMAX_LEC <- uniroot(function(k) { P$KMAX_LEC <<- k
  chg(cl, "lecanemab", 78, "CL") - chg(cl, character(0), 78, "CL") + 59.1 }, c(0.1, 5), tol = 1e-3)$root
P$WA <- uniroot(function(w) { P$WA <<- w
  chg(cl, "lecanemab", 78, "CDRSB") - chg(cl, character(0), 78, "CDRSB") + 0.45 }, c(0, 20), tol = 1e-3)$root
P$KMAX_DNM <- uniroot(function(k) { P$KMAX_DNM <<- k
  o <- ad_trial(tb, "donanemab", 76, M()); mean(o$CL[abs(o$time - 364) < 3.6] < 24.1) - 0.6 }, c(0.5, 10), tol = 1e-3)$root
aria <- function(co, drug, wk) { o <- ad_trial(co, drug, wk, M(), stop_rule = FALSE)
  mean(o$P_ARIA[abs(o$time - wk * 7) < 3.6]) }
P$KAR <- uniroot(function(k) { P$KAR <<- k; aria(tb, "donanemab", 24) - 0.237 }, c(1e-5, 1), tol = 1e-7)$root
P$CAR_LEC <- uniroot(function(c) { P$CAR_LEC <<- c; aria(cl, "lecanemab", 78) - 0.126 }, c(0.1, 1e3), tol = 1e-3)$root
dif <- function(co, drug, wk, v) chg(co, drug, wk, v) - chg(co, character(0), wk, v)
P$FD <- uniroot(function(f) { P$FD <<- f; dif(co$mildmod, "donepezil", 26, "MMSE") - 1.05 }, c(0.05, 2))$root
P$FM <- uniroot(function(f) { P$FM <<- f; dif(co$severe, "memantine", 52, "MMSE") - 1.2 }, c(0.01, 3))$root
cat("\nFitted parameters\n"); print(unlist(P), digits = 5)
saveRDS(P, "ad_calibrate_fit.rds")
