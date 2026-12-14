## cgast_calibrate.R -- fits the 11 calibrated parameters of the v2 model, one
## block at a time, each to one named source. Output: cgast_calibration_output.txt
## NH = 3 is fixed a priori (see block 1).
## Rscript cgast_calibrate.R > cgast_calibration_output.txt   (~10 min)
source("cgast_mrgsolve_model.R")
options(width = 160)
mod <- cgast_model()
J <- c(EM = 0.35, IM = 0.47, PM = 0.18)          # Japanese CYP2C19 mix
cat("mrgsolve", as.character(packageVersion("mrgsolve")), "\n\n")

SKIP15 <- Sys.getenv("CGAST_SKIP15") == "1"   # development only: reuse blocks 1-5 from $PARAM
if (!SKIP15) {
## ---- 1. Acid block: KINACT, IC50V, NH <- Kagami 2016 (Hp-negative Japanese, day 7) ----
htr_day7 <- function(m, reg, agent = "esomeprazole", what = "HTR4") {
  sum(sapply(names(J), function(g) {
    o <- mrgsim(param(m, INF = 0, CYPM = cyp_mult(agent, g)), ev = reg,
                end = 168, delta = 0.25, output = "df")
    J[[g]] * mean(o[[what]][o$time > 144])
  }))
}
reg_eb <- regimen(ppi = "esomeprazole", ppi_dose = 20, ppi_freq = 2, days = 7)
reg_eq <- regimen(ppi = "esomeprazole", ppi_dose = 20, ppi_freq = 1, days = 7)
reg_vq <- regimen(vpz = c(20, 1), days = 7)
reg_vb <- regimen(vpz = c(20, 2), days = 7)
## NH (steepness of pH vs suppressed acid) is not identifiable together with the
## two potencies, so it is fixed a priori at 3; esomeprazole qd and vonoprazan
## bid (and all pH>=5 values) are held out as tests.
obj1 <- function(lp) {
  m <- param(mod, KINACT = exp(lp[1]), IC50V = exp(lp[2]))
  (htr_day7(m, reg_eb) - 0.91)^2 + (htr_day7(m, reg_vq) - 0.95)^2
}
f1 <- optim(log(c(6.4, 2.6)), obj1, control = list(reltol = 1e-12, maxit = 400))
p1 <- exp(f1$par); names(p1) <- c("KINACT", "IC50V")
mod <- param(mod, as.list(p1))
cat("1. Acid block (Kagami 2016):", paste(names(p1), signif(p1, 4), collapse = "  "), "\n")
cat(sprintf("   pH4 HTR esomeprazole bid / vonoprazan qd: %.3f / %.3f (targets 0.91 / 0.95)\n",
            htr_day7(mod, reg_eb), htr_day7(mod, reg_vq)))

## ---- 2. GI <- el-Omar 1993: gastrin Hp+ 129 vs Hp- 60 pg/mL (ratio 2.15) ----
g_ratio <- function(gi) {
  m <- param(mod, GI = gi)
  pp <- data.frame(ID = 1:3, INF = c(0, 1, 1), CAGA = c(1, 1, 0))
  o <- mrgsim_i(m, pp, end = 0, output = "df")
  (0.6 * o$GAS[2] + 0.4 * o$GAS[3]) / o$GAS[1]
}
GI <- uniroot(function(x) g_ratio(x) - 129 / 60, c(0.05, 10), tol = 1e-8)$root
mod <- param(mod, GI = GI)
cat(sprintf("2. GI = %.4f (gastrin ratio %.3f; target 2.15)\n", GI, g_ratio(GI)))

## ---- 3. KMA, PHREP <- Furuta 1998: OME 20 qd + AMX 500 qid x 14 d; RM 28.6 %, IM 60 % ----
reg_f98 <- regimen(ppi = "omeprazole", ppi_dose = 20, ppi_freq = 1, amx = c(500, 4), days = 14)
N <- 400
pop_f98 <- function(g) cgast_vpop(N, "japan", clr_r = 0, mtz_r = 0, geno = g, seed = 98)
f98 <- function(m, g) cgast_erad(m, pop_f98(g), reg_f98, days = 14, ploss = 0)
fit_kma <- function(phrep, target = 0.286) {
  m0 <- param(mod, PHREP = phrep)
  uniroot(function(k) f98(param(m0, KMA = k), "EM") - target, c(0.01, 4), tol = 1e-4)$root
}
obj3 <- function(phrep) { k <- fit_kma(phrep); f98(param(mod, PHREP = phrep, KMA = k), "IM") - 0.60 }
grid3 <- sapply(c(4, 4.5, 5, 5.5, 6, 6.5), obj3)
cat("   IM residual (model - 0.60) over PHREP grid 4..6.5:", round(grid3, 3), "\n")
## the IM target is not reachable exactly with SREP = 0.5; take the least-squares PHREP
PHREP <- optimize(function(x) obj3(x)^2, c(4.5, 6.5), tol = 0.02)$minimum
KMA <- fit_kma(PHREP)
mod <- param(mod, PHREP = PHREP, KMA = KMA, KMT = KMA)
cat(sprintf("3. PHREP = %.3f, KMA = KMT = %.4f /h  -> RM %.1f %%, IM %.1f %% (targets 28.6 / 60)\n",
            PHREP, KMA, 100 * f98(mod, "EM"), 100 * f98(mod, "IM")))

## ---- 4. KMC <- PHALCON-HP lansoprazole triple, non-resistant strains, 78.8 % (mITT) ----
reg_lt <- regimen(ppi = "lansoprazole", ppi_dose = 30, ppi_freq = 2, amx = c(1000, 2), clr = c(500, 2), days = 14)
pop_ph <- cgast_vpop(N, "west", clr_r = 0, ppi = "lansoprazole", seed = 22)
KMC <- uniroot(function(k) cgast_erad(param(mod, KMC = k), pop_ph, reg_lt, ploss = 0.05) - 0.788,
               c(0.005, 4), tol = 1e-4)$root
mod <- param(mod, KMC = KMC)
cat(sprintf("4. KMC = %.4f /h -> %.1f %% (target 78.8)\n", KMC, 100 * cgast_erad(mod, pop_ph, reg_lt, ploss = 0.05)))

## ---- 5. KMM <- Malfertheiner 2011 Pylera + omeprazole 10 d, per protocol 93 % ----
reg_py <- regimen(ppi = "omeprazole", ppi_dose = 20, ppi_freq = 2, bis = c(420, 4), mtz = c(375, 4), tet = c(375, 4), days = 10)
pop_py <- cgast_vpop(N, "west", p_mtz = 0.349, seed = 11)
KMM <- uniroot(function(k) cgast_erad(param(mod, KMM = k), pop_py, reg_py, days = 10, ploss = 0) - 0.93,
               c(0.001, 4), tol = 1e-4)$root
mod <- param(mod, KMM = KMM)
cat(sprintf("5. KMM = %.4f /h -> %.1f %% (target 93)\n", KMM, 100 * cgast_erad(mod, pop_py, reg_py, days = 10, ploss = 0)))

} else {
  pp0 <- param(mod); p1 <- c(KINACT = pp0$KINACT, IC50V = pp0$IC50V)
  GI <- pp0$GI; PHREP <- pp0$PHREP; KMA <- pp0$KMA; KMC <- pp0$KMC; KMM <- pp0$KMM
  cat("Blocks 1-5 skipped (CGAST_SKIP15=1); values taken from $PARAM\n")
}
## ---- 6/7. KATR <- Kuipers 1995; KREG <- Kodama 2012 (coupled; fixed-point, 6 iterations) ----
NH_N <- 300
nh <- cgast_nhpop(NH_N, "west", seed = 7)
kuipers <- function(m) {
  h <- cgast_history(m, nh, years = 40, step = 40)              # age 5 -> 45
  p <- cgast_restart(h, nh, 45)
  p <- p[p$ATR0 < 1 / 6, ]                                    # no atrophy at entry
  if (nrow(p) < 10) return(1)                                   # (almost) all atrophic already
  o <- mrgsim_i(m, p, end = 11.5 * 8766, delta = 11.5 * 8766, output = "df")
  mean(o$ATR[o$time > 0] >= 1 / 6)
}
nj <- cgast_nhpop(NH_N, "japan", seed = 8)
kodama <- function(m) {
  h <- cgast_history(m, nj, years = 55, step = 55)              # age 5 -> 60
  p <- cgast_restart(h, nj, 60)
  p <- p[p$ATR0 >= 1 / 3, ]                                   # atrophy at entry (score >= 1)
  if (nrow(p) < 10) return(c(ratio = NA, base_score = NA, n = nrow(p)))
  p$INF <- 0                                                    # successfully eradicated at t = 0
  o <- mrgsim_i(m, p, end = 8.6 * 8766, delta = 8.6 * 8766, output = "df")
  c(ratio = mean(o$ATR[o$time > 0]) / mean(p$ATR0), base_score = 3 * mean(p$ATR0), n = nrow(p))
}
for (it in 1:6) {
  KATR <- uniroot(function(k) kuipers(param(mod, KATR = k)) - 0.28, c(1e-7, 2e-5), tol = 1e-10)$root
  mod <- param(mod, KATR = KATR)
  KREG <- uniroot(function(k) kodama(param(mod, KREG = k))[["ratio"]] - 1.02 / 1.60, c(1e-8, 1e-4), tol = 1e-10)$root
  mod <- param(mod, KREG = KREG)
  cat(sprintf("   iteration %d: KATR %.3e, KREG %.3e\n", it, KATR, KREG))
}
kd <- kodama(mod)
cat(sprintf("6. KATR = %.3e /h -> Kuipers new atrophy %.1f %% at 11.5 y (target 28)\n", KATR, 100 * kuipers(mod)))
cat(sprintf("7. KREG = %.3e /h -> Kodama antrum score ratio %.3f (target %.3f); model baseline score %.2f (obs 1.60), n = %d\n",
            KREG, kd[["ratio"]], 1.02 / 1.60, kd[["base_score"]], kd[["n"]]))

## ---- 8. HGC, RIM <- de Vries 2008: GC 0.10 %/y (atrophic gastritis), 0.25 %/y (IM) ----
## Lesion-defined patients, age 65; half H. pylori-positive. Atrophic gastritis
## patients: ATR 0.40, IM 0; IM patients: ATR 0.50, IM 0.25.
dv <- function(m, atr, im) {
  pp <- data.frame(ID = 1:2, INF = c(1, 0), CAGA = 1, AGE0 = 65, ATR0 = atr, IM0 = im)
  o <- mrgsim_i(m, pp, end = 5 * 8766, delta = 5 * 8766, output = "df")
  p5 <- mean(o$PGC[o$time > 0]); 100 * (1 - (1 - p5)^(1 / 5))
}
obj8 <- function(lp) {
  m <- param(mod, HGC = exp(lp[1]), RIM = exp(lp[2]))
  (log(dv(m, 0.40, 0) / 0.10))^2 + (log(dv(m, 0.50, 0.25) / 0.25))^2
}
f8 <- optim(log(c(4.4e-7, 2.9)), obj8, control = list(reltol = 1e-12))
HGC <- exp(f8$par[1]); RIM <- exp(f8$par[2])
mod <- param(mod, HGC = HGC, RIM = RIM)
cat(sprintf("8. HGC = %.3e /h, RIM = %.3f -> AG %.3f %%/y, IM %.3f %%/y (targets 0.10 / 0.25)\n",
            HGC, RIM, dv(mod, 0.40, 0), dv(mod, 0.50, 0.25)))

fit <- c(p1, GI = GI, PHREP = PHREP, KMA = KMA, KMC = KMC, KMM = KMM, KATR = KATR, KREG = KREG, HGC = HGC, RIM = RIM)
cat("\nFitted parameter vector (paste into $PARAM):\n"); print(signif(fit, 4))
