# =============================================================================
# cs_fit.R — fits the [FIT] parameters of the cardiogenic-shock QSP model v2
# Each parameter is fitted to ONE published number on a TRAINING virtual
# population (seed 11).  Validation (cs_validation.R) uses seed 2026.
# Run from cardiogenic-shock/:  Rscript cs_fit.R > cs_fit_output.txt
# =============================================================================
source("cs_mrgsolve_model.R")
if (file.exists("cs_fit.csv")) file.remove("cs_fit.csv")
mod <- build_cs()
N_TRAIN <- 300

fit <- list()
setp <- function(m) param(m, fit)

# ---- 1. EMB1: dobutamine 5 ug/kg/min raises CI by 30 % ---------------------
# Karlsberg 1996 (post-MI heart failure): dobutamine titrated to >= 30 % CI rise;
# all patients met it.  Test: typical patient 30 h after occlusion (after PCI),
# dobutamine started at 30 h, CI at 31 h vs no-drug control.
ci_rise <- function(m, drug) {
  base <- run_cs(m, list(REVT = 6), end = 32, delta = 1)
  trt  <- run_cs(m, c(list(REVT = 6, TINO = 30, INODUR = 100), drug), end = 36, delta = 1)
  t_eval <- if (!is.null(drug$MIL_INF)) 36 else 31
  base2 <- run_cs(m, list(REVT = 6), end = 36, delta = 1)
  trt$CI[trt$time == t_eval]/base2$CI[base2$time == t_eval] - 1
}
f1 <- function(x) ci_rise(param(mod, EMB1 = x), list(DOBU_INF = 5)) - 0.30
fit$EMB1 <- uniroot(f1, c(0.2, 3), tol = 1e-3)$root
cat(sprintf("EMB1 = %.3f  (dobutamine 5: CI %+.1f %%)\n", fit$EMB1,
            100*ci_rise(setp(mod), list(DOBU_INF = 5))))

# ---- 2. GPDE: milrinone 0.5 ug/kg/min (no bolus) raises CI by 30 % at 6 h ----
f2 <- function(x) ci_rise(param(setp(mod), GPDE = x), list(MIL_INF = 0.5)) - 0.30
fit$GPDE <- uniroot(f2, c(0.0, 4), tol = 1e-3)$root
cat(sprintf("GPDE = %.3f  (milrinone 0.5: CI %+.1f %% at 6 h)\n", fit$GPDE,
            100*ci_rise(setp(mod), list(MIL_INF = 0.5))))

# ---- training population: IABP-SHOCK II-like -------------------------------
# AMI-CS, early PCI planned, ~45 % resuscitated before randomisation,
# shock = hypotension or lactate > 2 at start of care.
pop_tr <- cs_screen(setp(mod), cs_vpop(1200, seed = 11, arrest_p = 0.45),
                    crit = quote(LAC > 2 & (MAP < 70 | CI < 2.2))) %>% head(N_TRAIN)
cat("training population n =", nrow(pop_tr), " admission medians: lactate",
    round(median(pop_tr$LAC), 2), "MAP", round(median(pop_tr$MAP)), "CI",
    round(median(pop_tr$CI), 2), "PCWP", round(median(pop_tr$PCWP)), "\n")
arm_std <- list(REVT = 6)

# ---- 3. HLAC: IABP-SHOCK II control 30-day mortality 41.3 % -----------------
f3 <- function(x) mean(cs_trial_arm(param(setp(mod), HLAC = x), pop_tr, arm_std)$M30) - 0.413
fit$HLAC <- uniroot(f3, c(0.0005, 0.05), tol = 1e-5)$root
r_std <- cs_trial_arm(setp(mod), pop_tr, arm_std)
cat(sprintf("HLAC = %.5f /h per mmol/L  (control M30 %.1f %%)\n", fit$HLAC, 100*mean(r_std$M30)))

# ---- 4. HLATE: IABP-SHOCK II control 12-month mortality 51.4 % (152/296) ----
f4 <- function(x) mean(cs_late_mort(r_std$S30, r_std$EF30, 365, list(HLATE = x, BLEF = 1))) - 0.514
fit$HLATE <- uniroot(f4, c(1e-6, 0.01), tol = 1e-7)$root
cat(sprintf("HLATE = %.6f /day  (control 12-mo %.1f %%)\n", fit$HLATE,
            100*mean(cs_late_mort(r_std$S30, r_std$EF30, 365, list(HLATE = fit$HLATE, BLEF = 1)))))

# ---- 5. ARR0: SOAP II norepinephrine arm, arrhythmia 12.4 % ------------------
f5 <- function(x) mean(cs_trial_arm(param(setp(mod), ARR0 = x), pop_tr, arm_std)$PARR) - 0.124
fit$ARR0 <- uniroot(f5, c(1e-6, 0.005), tol = 1e-7)$root
cat(sprintf("ARR0 = %.6f /h  (NE arm arrhythmia %.1f %%)\n", fit$ARR0,
            100*mean(cs_trial_arm(setp(mod), pop_tr, arm_std)$PARR)))

out <- data.frame(parameter = names(fit), value = unlist(fit),
                  target = c("Karlsberg 1996: dobutamine CI +30 %",
                             "Karlsberg 1996: milrinone CI +30 %",
                             "IABP-SHOCK II control 30-d mortality 41.3 %",
                             "IABP-SHOCK II control 12-mo mortality 51.4 %",
                             "SOAP II norepinephrine arrhythmia 12.4 %"))
write.csv(out, "cs_fit.csv", row.names = FALSE)
print(out)
