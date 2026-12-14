## chol_calibrate.R — fits the v2 calibration parameters, one block at a time.
## Rscript chol_calibrate.R > chol_calibration_output.txt   (~2-4 min)
## Each block fits 1-2 parameters to the anchors named in the model header;
## everything not listed here is fixed a priori. Paste the printed values into
## the $PARAM block of chol_mrgsolve_model.R (already done for v2).
source("chol_mrgsolve_model.R")
mod0 <- chol_model()
one <- data.frame(ID = 1, LITH = 1, UABS = 1, MUCS = 1, EFMAX = 0.75, D0 = 0, CAL0 = 0, BW = 70)
fit <- list()

## 1. UDCA absorption capacity: biliary UDCA 50 % at 11 mg/kg/d (Tint 1982: 50-60 % plateau at 10-12)
f1 <- function(v) {
  o <- chol_sim(one, udca_mgkg = 11, days = 60, times = 60, mod = param(mod0, U_VMA = v))
  o$UDCA_PCT - 50
}
fit$U_VMA <- uniroot(f1, c(300, 5000))$root
mod <- param(mod0, U_VMA = fit$U_VMA)

## 2. Simvastatin effect-site EC50: LDL-C -41 % at 40 mg (label)
f2 <- function(lec) {
  o <- chol_sim(one, stat = 40, days = 120, times = 120, mod = param(mod, S_EC50 = exp(lec)))
  o$LDL / 3.4 - 1 + 0.41
}
fit$S_EC50 <- exp(uniroot(f2, log(c(1e-6, 1)))$root)
mod <- param(mod, S_EC50 = fit$S_EC50)

## 3. Ezetimibe Emax: fractional cholesterol absorption -54 % at 10 mg (Sudhop 2002)
f3 <- function(e) {
  o <- chol_sim(one, ezet = 10, days = 28, times = 28, mod = param(mod, E_EMAX = e))
  o$FA_PCT / 50 - 1 + 0.54
}
fit$E_EMAX <- uniroot(f3, c(0.3, 0.99))$root
mod <- param(mod, E_EMAX = fit$E_EMAX)

## 4. New-stone formation: KF (de-novo hazard per aggregating crystal mass) and VL_LITH (biliary cholesterol mobilisation on VLCD;
##    VL_CCK = 0.75 and VL_NCYC = 0.15 are fixed assumptions)
##    targets: recurrence after dissolution 12.5 % at 1 y (Villanova 1989),
##             new stones on 16-wk VLCD with placebo 28 % (Shiffman 1995)
pop_sf <- chol_vpop(300, seed = 101, type = "stonefree")
pop_vl <- chol_vpop(300, seed = 102, type = "stonefree", bw = 128)
f4 <- function(lkf) {
  o <- chol_sim(pop_sf, days = 365, times = c(0, 365), mod = param(mod, KF = exp(lkf)))
  chol_newstone(o, 365) - 0.125
}
fit$KF <- exp(uniroot(f4, log(c(1e-4, 1e3)), tol = 1e-4)$root)
mod <- param(mod, KF = fit$KF)
f5 <- function(vl) {
  o <- chol_sim(pop_vl, days = 112, times = c(0, 56, 112),
                mod = param(mod, VL = 1, VL_DUR = 112, VL_LITH = vl))
  chol_newstone(o, 112) - 0.28
}
fit$VL_LITH <- uniroot(f5, c(0, 1), tol = 1e-3)$root
mod <- param(mod, VL_LITH = fit$VL_LITH)

## 5. Dissolution: KSD and LCU to Erlinger 1984 complete dissolution at 1 y
##    (4.2 mg/kg 18.9 %, 8.4 mg/kg 28.9 %)
pop_d <- chol_vpop(300, seed = 201, type = "dissolution")
obj <- function(p) {
  m <- param(mod, KSD = exp(p[1]), LCU = exp(p[2]))
  a <- chol_dissolved(chol_sim(pop_d, udca_mgkg = 4.2, days = 365, times = c(0, 365), mod = m), 365)
  b <- chol_dissolved(chol_sim(pop_d, udca_mgkg = 8.4, days = 365, times = c(0, 365), mod = m), 365)
  (a - 0.189)^2 + (b - 0.289)^2
}
grid <- expand.grid(k = log(c(0.01, 0.02, 0.04, 0.08)), l = log(c(0.1, 0.3, 1, 3)))
grid$obj <- apply(grid, 1, function(r) obj(c(r[1], r[2])))
st <- unlist(grid[which.min(grid$obj), 1:2])
op <- optim(st, obj, method = "Nelder-Mead", control = list(maxit = 60, reltol = 1e-6))
fit$KSD <- exp(op$par[1]); fit$LCU <- exp(op$par[2]); fit$dissolution_sse <- op$value
mod <- param(mod, KSD = fit$KSD, LCU = fit$LCU)

## 6. Biliary pain hazard: 18 % at 15 y in silent gallstones (Gracie & Ransohoff 1982)
pop_g <- chol_vpop(300, seed = 301, type = "dissolution", d_min = 2.5, d_max = 30)
f6 <- function(lh) {
  o <- chol_sim(pop_g, days = 5475, times = c(0, 5475), mod = param(mod, HPAIN = exp(lh)))
  1 - mean(o$PFREE[o$time == 5475]) - 0.18
}
fit$HPAIN <- exp(uniroot(f6, log(c(1e-7, 1e-2)))$root)

cat("Fitted v2 calibration parameters\n")
for (k in names(fit)) cat(sprintf("  %-16s %.6g\n", k, fit[[k]]))
