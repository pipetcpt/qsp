# =============================================================================
# Cardiogenic shock QSP v2 — parameter fitting (training population, seed 11)
#   Rscript cs_fit.R > cs_fit_output.txt     (~10 min)
# Fits four parameters, each to one published number, and writes cs_fit.csv.
#   m_INF_ref : reference (IABP-SHOCK II-like) population severity -> median
#               baseline lactate 4.0 mmol/L  [assumed typical of IABP-SHOCK II /
#               CULPRIT-SHOCK; trial table values ~3.7-4.4]
#   hS        : shock hazard scale -> IABP-SHOCK II control 30-day mortality 41.3 %
#   hL        : late pump-failure hazard -> IABP-SHOCK II control 12-month 51.4 %
#               (152/296)
#   m_INF_ecls: ECLS-SHOCK population severity -> median baseline lactate 6.8 mmol/L
# Everything else in cs_validation.R is held out.
# =============================================================================
suppressPackageStartupMessages({
  source("cs_mrgsolve_model.R"); source("cs_trials.R")
})
mod0 <- build_cs() %>% update(maxsteps = 50000)
N <- 300; SEED <- 11

med_lac <- function(mod, m, pCA) {
  pop <- make_pop(N, SEED, m_INF = m, pCA = pCA)
  o <- run_arm(mod, pop, ARM_STD, times = c(0))
  median(o$LAC[o$time == 0])
}

cat("== 1. reference severity (median baseline lactate 4.0)\n")
f1 <- uniroot(function(m) med_lac(mod0, m, 0.45) - 4.0, c(0.33, 0.42), tol = 1e-4)
m_ref <- f1$root; cat(sprintf("m_INF_ref = %.4f\n", m_ref))

pop_ref <- make_pop(N, SEED, m_INF = m_ref, pCA = 0.45)
mort <- function(mod, pop, arm, col = "S30") 1 - mean(trial_arm(mod, pop, arm)[[col]])

hS <- param(mod0)$hS; hL <- param(mod0)$hL
for (it in 1:2) {
  cat(sprintf("== 2.%d shock hazard hS (IABP-SHOCK II control 30-d 41.3 %%), hL = %.3g\n", it, hL))
  f2 <- uniroot(function(h) mort(param(mod0, hS = h, hL = hL), pop_ref, ARM_STD) - 0.413,
                c(0.0003, 0.02), tol = 1e-6)
  hS <- f2$root; cat(sprintf("hS = %.5g\n", hS))
  cat(sprintf("== 3.%d late hazard hL (IABP-SHOCK II control 12-mo 51.4 %%)\n", it))
  f3 <- uniroot(function(h) mort(param(mod0, hS = hS, hL = h), pop_ref, ARM_STD, "S365") - 0.514,
                c(1e-6, 2e-3), tol = 1e-8)
  hL <- f3$root; cat(sprintf("hL = %.5g\n", hL))
}
mod <- param(mod0, hS = hS, hL = hL)
s <- trial_arm(mod, pop_ref, ARM_STD)
cat(sprintf("check: 30-d %.1f %%, 12-mo %.1f %%\n", 100 * (1 - mean(s$S30)), 100 * (1 - mean(s$S365))))

cat("== 4. ECLS-SHOCK severity (median baseline lactate 6.8, 77.7 % CPR)\n")
f4 <- uniroot(function(m) med_lac(mod, m, 0.78) - 6.8, c(0.36, 0.50), tol = 1e-4)
m_ecls <- f4$root; cat(sprintf("m_INF_ecls = %.4f\n", m_ecls))

fit <- tibble::tibble(
  parameter = c("m_INF_ref", "hS", "hL", "m_INF_ecls"),
  value = c(m_ref, hS, hL, m_ecls),
  target = c("median baseline lactate 4.0 mmol/L (reference population)",
             "IABP-SHOCK II control 30-day mortality 41.3 %",
             "IABP-SHOCK II control 12-month mortality 51.4 %",
             "ECLS-SHOCK median baseline lactate 6.8 mmol/L"))
write.csv(fit, "cs_fit.csv", row.names = FALSE)
print(fit)
