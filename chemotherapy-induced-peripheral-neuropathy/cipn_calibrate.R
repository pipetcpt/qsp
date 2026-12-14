## =============================================================================
## cipn_calibrate.R  (v1.1, 2026-12-14 validation)
## Re-derives the 7 fitted parameters of cipn_mrgsolve_model.R IN R.
##
## v1 was calibrated with the Python twin, whose operator-split PK integrator
## is ~4-5 % off the exact solution (oxaliplatin deep compartment at day 14:
## Python 6.34 mg vs exact 6.07 mg; R/lsoda matches the matrix exponential to
## 7 digits). With v1.1's corrected oxaliplatin and bortezomib PK the fits had
## to be redone anyway, so they are redone here on the model of record.
##
## Method. The susceptibility multiplier S enters every damage chain only as
## the product KDAM_x * S. Hence for each arm there is a threshold product
## P_g (peak severity index = G_g at S = 1 and KDAM_x = P_g), and
##     P(grade >= g) = 1 - Phi( log(P_g / KDAM_x) / SIGMA_S ).
## Platinum: three targets -> (KDAM_PT, SIGMA_S, PHI_RELIEF). Given PHI the
##   first two give SIGMA and KDAM in closed form; PHI is a 1-D root.
## Bortezomib: IV and SC targets -> (KDAM_BTZ, BTZ_JH); BTZ_JH is a 1-D root.
## Taxane: one target -> KDAM_TAX. Duloxetine: KCS_DUL by bisection.
##
## Run:  Rscript cipn_calibrate.R      (about 2-4 minutes)
## =============================================================================
suppressMessages(source("cipn_mrgsolve_model.R"))

peak_cs <- function(m, evnt, end) max(mrgsim(m, events = evnt, end = end,
                                              delta = 1)$CS)

## KDAM value (with S = 1) at which peak CS hits threshold `thr`
threshold_product <- function(m, par, evnt, end, thr) {
  lo <- 1e-3; hi <- 1e4
  f <- function(v) peak_cs(param(m, setNames(list(v), par)), evnt, end) - thr
  for (i in 1:60) {
    mid <- sqrt(lo * hi)
    if (f(mid) < 0) lo <- mid else hi <- mid
    if (hi / lo < 1 + 1e-6) break
  }
  sqrt(lo * hi)
}

G2 <- unname(param(mod)$G2); G3 <- unname(param(mod)$G3)
z  <- function(p) qnorm(1 - p)

## ---------------------------------------------------------------- platinum
m0 <- param(mod, S = 1)
plat <- function(phi) {
  m <- param(m0, PHI_RELIEF = phi)
  P26 <- threshold_product(m, "KDAM_PT", ev_oxa(12), 500, G2)
  P36 <- threshold_product(m, "KDAM_PT", ev_oxa(12), 500, G3)
  P23 <- threshold_product(m, "KDAM_PT", ev_oxa(6), 400, G2)
  sig <- log(P36 / P26) / (z(0.124) - z(0.477))
  k   <- P26 / exp(sig * z(0.477))
  inc3 <- 1 - pnorm(log(P23 / k) / sig)
  list(phi = phi, sigma = sig, k = k, inc3 = inc3)
}
r <- uniroot(function(phi) plat(phi)$inc3 - 0.166, c(0.05, 0.95),
             tol = 1e-4)
pl <- plat(r$root)
cat(sprintf("PLATINUM  PHI_RELIEF = %.4f  SIGMA_S = %.4f  KDAM_PT = %.4f  (3-mo g>=2 %.2f%%)\n",
            pl$phi, pl$sigma, pl$k, 100 * pl$inc3))

m1 <- param(m0, PHI_RELIEF = pl$phi, SIGMA_S = pl$sigma, KDAM_PT = pl$k)

## ---------------------------------------------------------------- taxane
Ptax <- threshold_product(m1, "KDAM_TAX", ev_pac(12), 400, G2)
ktax <- Ptax / exp(pl$sigma * z(0.27))
cat(sprintf("TAXANE    KDAM_TAX = %.4f\n", ktax))

## ------------------------------------------------------------ bortezomib
btz <- function(jh) {
  m <- param(m1, BTZ_JH = jh)
  Piv <- threshold_product(m, "KDAM_BTZ", ev_btz(8, "IV"), 500, G2)
  Psc <- threshold_product(m, "KDAM_BTZ", ev_btz(8, "SC"), 500, G2)
  k <- Piv / exp(pl$sigma * z(0.41))
  list(jh = jh, k = k, sc = 1 - pnorm(log(Psc / k) / pl$sigma))
}
rb <- uniroot(function(h) btz(h)$sc - 0.24, c(0.6, 4), tol = 1e-4)
bz <- btz(rb$root)
cat(sprintf("BORTEZOMIB BTZ_JH = %.4f  KDAM_BTZ = %.4f  (SC g>=2 %.2f%%)\n",
            bz$jh, bz$k, 100 * bz$sc))

m2 <- param(m1, KDAM_TAX = ktax, BTZ_JH = bz$jh, KDAM_BTZ = bz$k)

## ------------------------------------------------------------ duloxetine
net_bpi <- function(kcs) {
  m <- param(m2, KCS_DUL = kcs)
  pl_ <- mrgsim(m, events = ev_oxa(12), end = 285, delta = 1, obsonly = TRUE) %>% as.data.frame()
  du_ <- mrgsim(m, events = c(ev_oxa(12), ev_duloxetine(250, 285)),
                end = 285, delta = 1, obsonly = TRUE) %>% as.data.frame()
  d <- function(o) o$BPI[o$time == 285] - o$BPI[o$time == 250]
  d(du_) - d(pl_)
}
rd <- uniroot(function(k) net_bpi(k) + 0.73, c(0.01, 10), tol = 1e-5)
cat(sprintf("DULOXETINE KCS_DUL = %.4f  (net %.3f BPI)\n", rd$root,
            net_bpi(rd$root)))
