## =============================================================================
##  hypo_fit.R -- reproduces every FITTED parameter of hypo_mrgsolve_model.R
##
##      Rscript hypo_fit.R          (~1-2 min; prints the values to paste)
##
##  One parameter per anchor, fitted in dependency order.  The axis block
##  (KUB, AT4, NP) is fitted jointly because the three anchors share them; GT3
##  is alternated with that block until both stop moving.  Every steady state
##  is a 400-day run on the regimen, long enough for the thyrotroph-capacity
##  state (t1/2 ~20 d) to settle from either extreme.
## =============================================================================
suppressMessages(library(mrgsolve))
mod <- mread("hypo_mrgsolve_model.R"); e <- mod@envir
DAYS <- 400
ath  <- function(m) e$state_of(e$sim_patient(m, list(HTHY0 = 0), years = 1))
ss   <- function(m, st, dose, pars = list()) e$steady_on(m, st, pars, lt4 = dose, days = DAYS)
dose_for <- function(m, st, f, target, pars = list(), lo = 20, hi = 500)
  uniroot(function(d) f(ss(m, st, d, pars)) - target, c(lo, hi), tol = 0.02)$root
a3t0 <- 1.8 * (38.4 - 12); kel3 <- 0.68 * 1.8 * 38.4 / a3t0

fit_gt3 <- function(m) uniroot(function(G) {
  r <- e$sim_patient(param(m, GT3 = G), list(HTHY0 = 0.08), years = 4)
  kel3 * (r$T3T / a3t0)^G * r$T3T / (r$T3C + r$T3T) - 0.50 }, c(0, 3), tol = 1e-4)$root

fit_axis <- function(m) {
  obj <- function(x) {
    mm <- param(m, KUB = exp(x[1]), AT4 = plogis(x[2]), NP = exp(x[3])); st <- ath(mm)
    dJ <- tryCatch(dose_for(mm, st, function(r) r$FT4, 16 * 1.34), error = function(e) NA)
    dF <- tryCatch(dose_for(mm, st, function(r) log(r$TSH), log(1.5)), error = function(e) NA)
    if (is.na(dJ) || is.na(dF)) return(1e3)
    rJ <- ss(mm, st, dJ); rF <- ss(mm, st, dF); rB <- ss(mm, st, 163)
    sum(c(log(rJ$TT3n / 1.8 / 0.98),            # Jonklaas 2008
          log(rF$TT4n / 100 / 1.29),            # Fish 1987
          (log10(rB$TSH) - log10(0.05)) / 2)^2) # Biondi 1993
  }
  p <- as.list(param(m))
  o <- optim(c(log(p$KUB), qlogis(p$AT4), log(p$NP)), obj, control = list(reltol = 1e-8, maxit = 200))
  param(m, KUB = exp(o$par[1]), AT4 = plogis(o$par[2]), NP = exp(o$par[3]))
}

m <- mod
SKIP_AXIS <- "--skip-axis" %in% commandArgs(TRUE)   # reuse the values already in the model file
for (it in seq_len(if (SKIP_AXIS) 0 else 2)) {
  m <- param(m, GT3 = fit_gt3(m))
  m <- fit_axis(m)
  p <- as.list(param(m)); cat(sprintf("iter %d: GT3 %.4f KUB %.4f AT4 %.4f NP %.3f\n", it, p$GT3, p$KUB, p$AT4, p$NP))
}
st <- ath(m)

## KCAP: Leboeuf 2007, LT4 withdrawal -> TSH > 30 at 17 d
t30 <- function(k) { w <- e$scenario_withdrawal(param(m, KCAP = k), 150, 49)
  w <- w[w$arm == "LT4 stopped", ]; w$day[which(w$TSH > 30)[1]] }
kcap <- uniroot(function(k) t30(k) - 17, c(0.01, 0.2), tol = 1e-4)$root
m <- param(m, KCAP = kcap); cat('KCAP', kcap, '\n')

## FCA: Singh 2000, TSH 1.6 -> 2.7
d16 <- dose_for(m, st, function(r) log(r$TSH), log(1.6))
fca <- uniroot(function(f) log(ss(m, st, d16, list(FABS = f))$TSH) - log(2.7), c(0.6, 1), tol = 1e-5)$root; cat('FCA', fca, '\n')

## GHR: Biondi 1993, HR 84 on 163 ug
ghr <- uniroot(function(G) ss(param(m, GHR = G), st, 163)$HR - 84, c(0.1, 5), tol = 1e-5)$root
m <- param(m, GHR = ghr); cat('GHR', ghr, '\n')

## GREE: al-Adsani 1997, REE(TSH 10)/REE(TSH 0.1) = 0.85
dA <- dose_for(m, st, function(r) log(r$TSH), log(0.1))
dB <- dose_for(m, st, function(r) log(r$TSH), log(10))
gree <- uniroot(function(G) { mm <- param(m, GREE = G); ss(mm, st, dB)$REE / ss(mm, st, dA)$REE - 0.85 },
                c(0.05, 3), tol = 1e-5)$root
m <- param(m, GREE = gree); cat('GREE', gree, '\n')

## BAF: Sawin 1994, RR 3.1 at TSH <= 0.1 (modelled at 0.05)
d05 <- dose_for(m, st, function(r) log(r$TSH), log(0.05))
baf <- log(3.1) / (ss(m, st, d05)$OCCC - 1); cat('BAF', baf, '\n')

## GLDL: Danese 2000, -0.26 mmol/L when TSH 8 -> 1.5
h8 <- e$h_for_tsh(m, 8)
gldl <- uniroot(function(G) { mm <- param(m, GLDL = G)
  s0 <- e$state_of(e$sim_patient(mm, list(HTHY0 = h8)))
  d  <- uniroot(function(d) log(e$steady_on(mm, s0, lt4 = d, days = DAYS)$TSH) - log(1.5), c(1, 200), tol = 0.02)$root
  e$steady_on(mm, s0, lt4 = d, days = DAYS)$LDL - s0$LDL + 0.26 }, c(0.1, 5), tol = 1e-4)$root

## KA3: Jonklaas 2015, TT3 Tmax 2.5 h after 50 ug
ka3 <- uniroot(function(k) {
  d <- as.data.frame(mrgsim(param(m, KA3 = k), events = ev(amt = e$LT3_NMOL(50), cmt = "GUT3"), end = 12, delta = 0.01))
  d$time[which.max(d$TT3n)] - 2.5 }, c(0.2, 3), tol = 1e-3)$root

## KDES: Vanderpump 1995, 4.3 %/y in TPOAb+ women with raised TSH
## (cohort: TSH evenly spread over 4.6-9.9; overt = FT4 < 12 pmol/L)
hs <- sapply(seq(4.6, 9.9, length.out = 12), function(t) e$h_for_tsh(m, t))
tte <- function(k, h) e$time_to_overt(param(m, KDES = k), h)
# fraction overt by 10 y matched to 4.3 %/y (1 - 0.957^10 = 0.356); the indicator is
# smoothed over +/- 0.3 y so that the root finder sees a continuous function
target <- 1 - (1 - 0.043)^10
kdes <- uniroot(function(k) { t <- sapply(hs, function(h) tte(k, h))
  mean(plogis((10 - t) / 0.3)) - target }, c(0.01, 1), tol = 1e-4)$root

cat("\n---- fitted values ----\n")
p <- as.list(param(m))
print(round(c(KUB = p$KUB, AT4 = p$AT4, NP = p$NP, GT3 = p$GT3, KCAP = kcap, FCA = fca, GHR = ghr,
              GREE = gree, BAF = baf, GLDL = gldl, KA3 = ka3, KDES = kdes), 4))
