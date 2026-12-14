## =============================================================================
## cc_fit.R — stage-wise calibration of the cervical cancer QSP v2 population
## Writes cc_fit.csv (read automatically by cc_mrgsolve_model.R) and
## cc_fit_output.txt (console log).  Common random numbers (fixed seeds).
##   Stage 1  joint: GOG-240 cisplatin-paclitaxel (ORR 36 %, median PFS 5.9 mo),
##            GOG-240 + bevacizumab (ORR 48 %, 8.2 mo) and KEYNOTE-826 placebo arm
##            (confirmed ORR 50.2 %, 8.2 mo) -> G_med, R1L, chemo potency (K_PT and
##            K_PAC scaled together), I_BEV, KCLR_med
##   Stage 2  innovaTV 301 investigator-choice chemo: ORR 5.2 %, PFS 2.9 mo -> R2L, K_ICXK
##   Stage 4  KEYNOTE-826 pembrolizumab + chemo (+/- bev 63 %), CPS>=1:
##            confirmed ORR 68.1 %, PFS 10.4 mo -> KICI_med
##   Stage 5  innovaTV 301 tisotumab vedotin: confirmed ORR 17.8 %, PFS 4.2 mo -> K_TV
##   Stage 6  GOG-240 chemo-alone median OS 13.3 mo (final) -> FDEATH
##   Stage 7  KEYNOTE-A18 placebo-CCRT 24-mo PFS 57 %, EMBRACE-I 5-y local
##            control 92 % -> ALPHA_mu, OB_med
## Medians enter the loss as the fraction event-free at the published median.
## Runtime ~ 1.5-2 h (Nelder-Mead, N = 300 per arm).
## =============================================================================
CC_DIR <- "."
if (file.exists("cc_fit.csv")) file.remove("cc_fit.csv")   # always start from priors
source("cc_mrgsolve_model.R")
m2d <- 30.4375
N <- 300
log_ <- function(...) { cat(sprintf(...), "\n"); flush.console() }

pars <- FIXED
pop  <- cc_pop

rm_stats <- function(vp, arm, q = 42, confirm = FALSE, bev = NULL, pars) {
  scans <- seq(q, 3 * 365, q)
  s <- run_arm(vp, arm, 3 * 365, bev = bev, extra_times = scans, pars = pars, delta = 7)
  r <- recist_rm(s, vp, q, confirm)
  m <- km_median(r$pfs, r$pfs_ev) / m2d
  c(ORR = 100 * mean(r$resp), PFS = ifelse(is.na(m), 36, m))
}
sq <- function(x, t, tol) ((x - t) / tol)^2

## PFS/OS are fitted as the fraction event-free at the published median
## (smooth in the parameters; KM medians jump between scan visits).
Sat <- function(r, t_mo, v = "pfs") km_at(r[[v]], r[[paste0(v, "_ev")]], t_mo * m2d)
rm_fit <- function(vp, arm, q = 42, confirm = FALSE, bev = NULL, pars) {
  scans <- seq(q, 3 * 365, q)
  s <- run_arm(vp, arm, 3 * 365, bev = bev, extra_times = scans, pars = pars, delta = 7)
  recist_rm(s, vp, q, confirm)
}
set.seed(14); bevflag <- runif(N) < 0.63

## ---- Stage 1: joint GOG-240 (chemo, chemo+bev) + KEYNOTE-826 placebo arm ---
f1 <- function(th) {
  p <- pop; p$G_med <- exp(th[1]); p$R1L <- plogis(th[2])
  pr <- pars; pr$K_PT <- 0.35 * exp(th[3]); pr$K_PAC <- 0.20 * exp(th[3]); pr$I_BEV <- plogis(th[4])
  p$KCLR_med <- 0.02 + 0.28 * plogis(th[5])          # dying-cell clearance 0.02-0.30 /d
  vp <- make_vpop(N, "RM1L", seed = 101, pop = p)
  a <- rm_fit(vp, "chemo", pars = pr); b <- rm_fit(vp, "chemo_bev", pars = pr)
  k <- rm_fit(vp, "chemo_placebo", q = 63, confirm = TRUE, bev = bevflag, pars = pr)
  o <- c(100 * mean(a$resp), Sat(a, 5.9), 100 * mean(b$resp), Sat(b, 8.2), 100 * mean(k$resp), Sat(k, 8.2))
  l <- sq(o[1], 36, 5) + sq(o[2], 0.5, 0.04) + sq(o[3], 48, 5) + sq(o[4], 0.5, 0.04) + sq(o[5], 50.2, 5) + sq(o[6], 0.5, 0.04)
  log_("S1 G=%.4f R1L=%.3f chemo=%.3f Ibev=%.3f kclr=%.3f | ORR %.1f S %.2f | bev ORR %.1f S %.2f | K826c ORR %.1f S %.2f | loss %.2f",
       exp(th[1]), plogis(th[2]), exp(th[3]), plogis(th[4]), p$KCLR_med, o[1], o[2], o[3], o[4], o[5], o[6], l)
  l
}
## start: best point of an earlier 150-iteration exploratory run (same seeds)
o1 <- optim(c(log(0.0122), qlogis(0.16), log(0.55), qlogis(0.37), qlogis((0.058 - 0.02) / 0.28)), f1,
            control = list(maxit = 45, reltol = 1e-3, parscale = c(0.3, 0.5, 0.3, 0.5, 0.5)))
pop$G_med <- exp(o1$par[1]); pop$R1L <- plogis(o1$par[2])
pars$K_PT <- 0.35 * exp(o1$par[3]); pars$K_PAC <- 0.20 * exp(o1$par[3]); pars$I_BEV <- plogis(o1$par[4])
pop$KCLR_med <- 0.02 + 0.28 * plogis(o1$par[5])

## ---- Stage 2: innovaTV 301 investigator-choice chemotherapy ---------------
f2 <- function(th) {
  p <- pop; p$R2L <- plogis(th[1]); pr <- pars; pr$K_ICXK <- exp(th[2])
  vp <- make_vpop(N, "RM2L", seed = 102, pop = p)
  r <- rm_fit(vp, "ic_chemo", confirm = TRUE, pars = pr)
  o <- c(100 * mean(r$resp), Sat(r, 2.9))
  l <- sq(o[1], 5.2, 3) + sq(o[2], 0.5, 0.04)
  log_("S2 R2L=%.3f K_ICXK=%.4f | ORR %.1f S(2.9) %.2f | loss %.3f", plogis(th[1]), exp(th[2]), o[1], o[2], l)
  l
}
o2 <- optim(c(qlogis(0.55), log(0.55)), f2, control = list(maxit = 40, reltol = 1e-3))
pop$R2L <- plogis(o2$par[1]); pars$K_ICXK <- exp(o2$par[2])

## ---- Stage 4 ---------------------------------------------------------------
f4 <- function(lx) {
  p <- pop; p$KICI_med <- exp(lx)
  vp <- make_vpop(N, "RM1L", seed = 101, pop = p)
  r <- rm_fit(vp, "chemo_pembro", q = 63, confirm = TRUE, bev = bevflag, pars = pars)
  o <- c(100 * mean(r$resp), Sat(r, 10.4))
  l <- sq(o[1], 68.1, 5) + sq(o[2], 0.5, 0.04)
  log_("S4 KICI=%.4f | ORR %.1f S(10.4) %.2f | loss %.3f", exp(lx), o[1], o[2], l); l
}
pop$KICI_med <- exp(optimize(f4, c(log(0.001), log(0.5)), tol = 0.03)$minimum)

## ---- Stage 5 ---------------------------------------------------------------
vp2 <- make_vpop(N, "RM2L", seed = 102, pop = pop)
f5 <- function(lx) {
  pr <- pars; pr$K_TV <- exp(lx)
  r <- rm_fit(vp2, "tv", confirm = TRUE, pars = pr)
  o <- c(100 * mean(r$resp), Sat(r, 4.2))
  l <- sq(o[1], 17.8, 3) + sq(o[2], 0.5, 0.04)
  log_("S5 K_TV=%.4f | ORR %.1f S(4.2) %.2f | loss %.3f", exp(lx), o[1], o[2], l); l
}
pars$K_TV <- exp(optimize(f5, c(log(0.005), log(1)), tol = 0.03)$minimum)

## ---- Stage 6 ---------------------------------------------------------------
f6 <- function(lx) {
  p <- pop; p$FDEATH <- exp(lx)
  vp <- make_vpop(N, "RM1L", seed = 101, pop = p)
  r <- trial_rm(vp, "chemo", pars = pars)
  m <- Sat(r, 13.3, "os")
  log_("S6 FDEATH=%.2f | S_os(13.3) %.3f", exp(lx), m); sq(m, 0.5, 0.03)
}
pop$FDEATH <- exp(optimize(f6, c(log(2), log(200)), tol = 0.03)$minimum)

## ---- Stage 7 (sequential: local control depends on alpha only; PFS then sets
## the occult burden). A joint Nelder-Mead run drifted to alpha ~0.57 with
## local control 100 % (see cc_fit_output.txt), so the two are fitted in turn.
lc_of <- function(a) {
  p <- pop; p$ALPHA_mu <- a; p$OB_med <- 1e-9
  r <- trial_lacc(make_vpop(N, "LACC", seed = 103, pop = p), "ccrt", pars = pars)
  v <- 100 * km_at(r$t_local, r$local, 5 * 365 - 1)
  log_("S7a alpha=%.3f | LC5 %.1f", a, v); sq(v, 92, 1.5)
}
pop$ALPHA_mu <- optimize(lc_of, c(0.2, 0.5), tol = 0.004)$minimum
pf_of <- function(lob) {
  p <- pop; p$OB_med <- 10^lob
  r <- trial_lacc(make_vpop(N, "LACC", seed = 103, pop = p), "ccrt", pars = pars)
  v <- 100 * km_at(r$pfs, r$pfs_ev, 730)
  log_("S7b OB=%.2e | PFS24 %.1f", 10^lob, v); sq(v, 57, 1.5)
}
pop$OB_med <- 10^optimize(pf_of, c(-6, -0.5), tol = 0.03)$minimum

fit <- data.frame(par = c("G_med", "R1L", "R2L", "KICI_med", "FDEATH", "ALPHA_mu", "OB_med", "KCLR_med",
                          "K_PT", "K_PAC", "K_ICXK", "I_BEV", "K_TV"),
                  value = c(pop$G_med, pop$R1L, pop$R2L, pop$KICI_med, pop$FDEATH, pop$ALPHA_mu,
                            pop$OB_med, pop$KCLR_med, pars$K_PT, pars$K_PAC, pars$K_ICXK, pars$I_BEV, pars$K_TV))
write.csv(fit, "cc_fit.csv", row.names = FALSE)
print(fit)
