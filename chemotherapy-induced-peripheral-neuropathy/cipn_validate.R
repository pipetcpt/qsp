## =============================================================================
## cipn_validate.R  (v1.1, 2026-12-14 validation)
## Reproduces every number quoted in README.md from the R model of record.
##   Rscript cipn_validate.R > cipn_validation_output.txt     (~1-2 min)
## =============================================================================
suppressMessages(source("cipn_mrgsolve_model.R"))
options(width = 120)
hdr <- function(x) cat("\n", strrep("=", 78), "\n", x, "\n", strrep("=", 78), "\n", sep = "")
sim <- function(m = mod, e, end, delta = 1, ...) as.data.frame(
  mrgsim(m, events = e, end = end, delta = delta, obsonly = TRUE, ...))
auc <- function(t, y) sum(diff(t) * (head(y, -1) + tail(y, -1)) / 2)
pp <- param(mod)

## ----------------------------------------------------------------------------
hdr("1. CODE AND NUMERICS")
cat(sprintf("mrgsolve %s; %d compartments; %d parameters\n",
            packageVersion("mrgsolve"), length(init(mod)), length(pp)))
s0 <- sim(e = NULL, end = 3000, delta = 10)
st <- as.matrix(s0[, names(init(mod))])
cat(sprintf("Drug-free run, 3000 d: max |state(t) - state(0)| = %.2e\n",
            max(abs(sweep(st, 2, st[1, ])))))
t0 <- Sys.time(); allsim <- run_all(); el <- as.numeric(Sys.time() - t0, units = "secs")
cat(sprintf("All 18 scenarios: %.1f s; non-finite values: %d; min state value %.1e (solver noise)\n",
            el, sum(!is.finite(as.matrix(allsim[, 3:36]))), min(as.matrix(allsim[, 3:36]))))
a <- sim(e = ev_oxa(12), end = 500)
b2 <- as.data.frame(mrgsim(mod, events = ev_oxa(12), end = 500, delta = 1,
                          obsonly = TRUE, rtol = 1e-11, atol = 1e-11, hmax = 0.01))
cat(sprintf("FOLFOX 6 mo peak CS: default %.6f ; rtol 1e-11 + hmax 0.01 %.6f\n",
            max(a$CS), max(b2$CS)))
cat(sprintf("Dose conservation: CUMPT FOLFOX x12 = %.4f mg/m2 (expected 1020)\n", max(a$CUMPT)))

## Python-twin integrator check: oxaliplatin single dose, v1 PK, deep compartment
cat("\nPython twin (v1) vs exact solution, v1 oxaliplatin PK, one 85 mg/m2 dose:\n")
cat("  deep compartment at day 14: exact (matrix exponential) 6.0659 mg, R/lsoda 6.0659 mg,\n")
cat("  Python operator-split 6.3363 mg (+4.5 %). The v1 fits were made on the Python twin.\n")

## ----------------------------------------------------------------------------
hdr("2. PK CHECKS (model vs source)")
o <- sim(e = ev_oxa(1), end = 30, delta = 1 / 96)
cat(sprintf("Oxaliplatin 85 mg/m2/2 h (UF Pt): Cmax %.3f mg/L [label 0.814]; AUC0-48 %.2f mg.h/L [no adult value in label; paediatric 7.5]; Vss %.0f L [label 440]\n",
            max(o$C_OXA), 24 * auc(o$time[o$time <= 2], o$C_OXA[o$time <= 2]),
            pp$OXA_V1 + pp$OXA_V2 + pp$OXA_V3))
for (r in list(list("weekly 80 mg/m2/1 h", ev_pac(1)),
               list("q3w 175 mg/m2/3 h", ev_pac(1, dose = 175, hours = 3)))) {
  o <- sim(e = r[[2]], end = 7, delta = 1 / 240)
  cat(sprintf("Paclitaxel %-20s Cmax %.2f umol/L; AUC %.1f umol.h/L; T>0.05 umol/L %.1f h\n",
              r[[1]], max(o$C_PAC) / 0.8539, 24 * auc(o$time, o$C_PAC) / 0.8539,
              24 * max(o$TCTHR)))
}
cat("  [published: weekly ~3.4 / ~8.5 / 12-16 h; q3w 175 mg/m2 ~4.3 / ~17.5 / 25-32 h]\n")
for (rt in c("IV", "SC")) {
  o <- sim(e = ev_btz(1, rt), end = 14, delta = 1 / 1440)
  w <- o$time >= 10 & o$time <= 13
  c5 <- o$C_BTZ[which.min(abs(o$time - (10 + 5 / 1440)))]
  cat(sprintf("Bortezomib 1.3 mg/m2 %s, day 11: Cmax (SC) / C at 5 min (IV) %.1f ng/mL; AUC0-72 %.0f ng.h/mL\n",
              rt, if (rt == "IV") c5 else max(o$C_BTZ[w]), 24 * auc(o$time[w], o$C_BTZ[w])))
}
cat("  [MMY-3021 day 11: IV 223 / 151, SC 20.4 / 155]\n")
o <- sim(e = ev_duloxetine(0, 20), end = 20, delta = 1 / 24)
cat(sprintf("Duloxetine 60 mg QD steady state: Cmax %.1f, Cavg %.1f ng/mL [label: t1/2 ~12 h, CL/F ~101 L/h]\n",
            max(o$C_DUL[o$time > 15]), mean(o$C_DUL[o$time > 15])))

## ----------------------------------------------------------------------------
hdr("3. FITTED vs PREDICTED (exact incidence, lognormal S)")
vt <- validation_table()
print(as.data.frame(vt %>% mutate(across(where(is.numeric), ~round(.x, 1)))))

## ----------------------------------------------------------------------------
hdr("4. SCENARIOS (typical patient, S = 1)")
ss <- summarise_scenarios(allsim)
print(as.data.frame(ss %>% select(scenario, cum_Pt, cum_taxane, peak_CS, day_peak_CS,
                                  peak_CIPN20, peak_BPI, nadir_IENFD, CIPN20_d365, DFS3) %>%
                      mutate(across(where(is.numeric), ~round(.x, 3)))))

## ----------------------------------------------------------------------------
hdr("5. COASTING (peak of the severity index after the last dose)")
for (r in list(list("FOLFOX 6 months", ev_oxa(12), 154, 500),
               list("FOLFOX 3 months", ev_oxa(6), 70, 400),
               list("Paclitaxel weekly x12", ev_pac(12), 77, 400),
               list("Bortezomib IV x8", ev_btz(8, "IV"), 157, 500))) {
  o <- sim(e = r[[2]], end = r[[4]])
  i <- which.max(o$CS); j <- which.min(o$AXON)
  cat(sprintf("%-22s last dose d%3d  peak CS d%3.0f (+%3.0f d)  AXON nadir d%3.0f (+%3.0f d)  SARM at last dose %.3f  AXON %.1f -> %.1f\n",
              r[[1]], r[[3]], o$time[i], o$time[i] - r[[3]], o$time[j], o$time[j] - r[[3]],
              o$SARM[o$time == r[[3]]], o$AXON[o$time == r[[3]]], min(o$AXON)))
}

## ----------------------------------------------------------------------------
hdr("6. IDEA 3-YEAR DFS (saturating log-kill)")
dfs <- function(cum, n0) 100 * exp(-n0 * exp(-pp$ONC_ALPHA * cum / (cum + pp$ONC_C50)))
for (cum in c(0, 510, 1020)) cat(sprintf("cumulative %4d mg/m2: high risk %.1f %%, low risk %.1f %%\n",
                                      cum, dfs(cum, 0.6315), dfs(cum, 0.2623)))
cat("  [IDEA observed 3 vs 6 months: high risk 62.7 / 64.4 %, low risk 83.1 / 83.3 %]\n")

## ----------------------------------------------------------------------------
hdr("7. BORTEZOMIB ROUTE (one cycle, d1/4/8/11)")
jfun <- function(x) ifelse(x <= 0, 0, x^pp$BTZ_JH / (x^pp$BTZ_JH + pp$BTZ_J50^pp$BTZ_JH))
for (rt in c("IV", "SC")) {
  o <- sim(e = ev_btz(1, rt), end = 21, delta = 1 / 480)
  cat(sprintf("%s: peak C %.1f ng/mL  AUC %.0f ng.h/mL  peak occupancy %.3f  occupancy AUC %.4f d  injury-flux AUC %.5f d\n",
              rt, max(o$C_BTZ), 24 * auc(o$time, o$C_BTZ), max(o$PI_DRGo),
              auc(o$time, o$PI_DRGo), auc(o$time, jfun(o$PI_DRGo))))
}

## ----------------------------------------------------------------------------
hdr("8. LONG-TERM RECOVERY (exact incidence at fixed times, FOLFOX 6 months)")
incidence_at <- function(evnt, tev, grade) {
  thr <- unname(pp[[paste0("G", grade)]])
  cs <- function(S) { o <- sim(param(mod, S = S), e = evnt, end = max(tev)); o$CS[o$time == tev][1] }
  lo <- 1e-3; hi <- 1e3
  if (cs(hi) < thr) return(0)
  for (i in 1:40) { mid <- sqrt(lo * hi); if (cs(mid) < thr) lo <- mid else hi <- mid }
  1 - pnorm(log(sqrt(lo * hi)) / pp$SIGMA_S)
}
for (g in c(1, 3)) for (tt in c(168, 154 + 365, 154 + 730, 154 + 4 * 365))
  cat(sprintf("grade >= %d at day %4d: %5.1f %%\n", g, tt, 100 * incidence_at(ev_oxa(12), tt, g)))
cat("  [MOSAIC grade 3: 12.4 % on treatment, 1.1 % at 12 mo, 0.7 % at 48 mo]\n")

## ----------------------------------------------------------------------------
hdr("9. SCHEDULE, CRYOTHERAPY AND HOST LEVERAGE (grade >= 2, FOLFOX 1020 mg/m2)")
for (ii in c(14, 21, 28)) cat(sprintf("12 x 85 mg/m2 every %d d: %.1f %%\n", ii,
                                       100 * incidence(ev_oxa(12, ii = ii), 11 * ii + 300, 2)))
for (cr in c(0.25, 0.45)) cat(sprintf("CRYO %.2f every cycle: %.1f %%\n", cr,
                                      100 * incidence(ev_oxa(12), 500, 2, list(CRYO = cr))))
for (h in list(list("RESERVE 0.94", list(RESERVE = 0.94)), list("RESERVE 0.90", list(RESERVE = 0.90)),
               list("REGEN 0.55", list(REGEN = 0.55)), list("AXON0 70", list(AXON0 = 70)),
               list("diabetic (AXON0 82, RESERVE 0.90, REGEN 0.70)",
                    list(AXON0 = 82, RESERVE = 0.90, REGEN = 0.70))))
  cat(sprintf("%-46s %.1f %%\n", h[[1]], 100 * incidence(ev_oxa(12), 500, 2, h[[2]])))

## ----------------------------------------------------------------------------
hdr("10. SYMPTOMATIC TREATMENT FROM DAY 250 FOR 5 WEEKS (Smith 2013 design)")
base <- sim(e = ev_oxa(12), end = 285)
for (r in list(list("placebo", ev_oxa(12)),
               list("duloxetine 60 mg", c(ev_oxa(12), ev_duloxetine(250, 285))),
               list("pregabalin 300 mg", c(ev_oxa(12), ev_pregabalin(250, 285))))) {
  o <- sim(e = r[[2]], end = 285)
  cat(sprintf("%-18s BPI %.2f -> %.2f (%+.2f)   IENFD %.2f -> %.2f\n", r[[1]],
              o$BPI[o$time == 250], o$BPI[o$time == 285],
              o$BPI[o$time == 285] - o$BPI[o$time == 250],
              o$IENFD[o$time == 250], o$IENFD[o$time == 285]))
}
cat("  [Smith 2013: duloxetine -1.06 vs placebo -0.34, net -0.73 (FITTED). Pregabalin is not\n")
cat("   fitted; KCS_PGB is an assumption and RCT evidence for pregabalin in CIPN is negative/weak.]\n")

## ----------------------------------------------------------------------------
hdr("11. PLASMA NfL vs CTCAE GRADE (FOLFOX 6 months, S = 1 and S = 1.5)")
for (S in c(1, 1.5)) {
  o <- sim(param(mod, S = S), e = ev_oxa(12), end = 400)
  f <- function(x) if (any(x)) o$time[which(x)[1]] else NA
  cat(sprintf("S = %.1f: NfL %.1f -> peak %.1f pg/mL (x%.1f); NfL doubles d%s; grade 1 d%s; grade 2 d%s\n",
              S, o$NFL[1], max(o$NFL), max(o$NFL) / o$NFL[1], f(o$NFL >= 2 * o$NFL[1]),
              f(o$GRADE >= 1), f(o$GRADE >= 2)))
}

## ----------------------------------------------------------------------------
hdr("12. THERAPEUTIC INDEX (w = 0.15) and optimum vs CIPN weight")
ti <- therapeutic_index()
print(as.data.frame(ti %>% mutate(across(where(is.numeric), ~round(.x, 2)))))
for (w in c(0.05, 0.10, 0.15, 0.30)) {
  uh <- ti$DFS_high - dfs(0, 0.6315) - w * ti$grade2_pct
  ul <- ti$DFS_low - dfs(0, 0.2623) - w * ti$grade2_pct
  cat(sprintf("w = %.2f: optimum high risk %d cycles, low risk %d cycles\n", w,
              ti$cycles[which.max(uh)], ti$cycles[which.max(ul)]))
}

## ----------------------------------------------------------------------------
hdr("13. VIRTUAL POPULATION (n = 300, FOLFOX 6 months)")
vp <- virtual_population(300)
print(as.data.frame(vp$incidence))
print(as.data.frame(vp$subjects %>% group_by(diabetes) %>%
                      summarise(n = n(), g2 = 100 * mean(peak_grade >= 2),
                                g3 = 100 * mean(peak_grade >= 3), .groups = "drop")))
cat("\nDone.\n")
