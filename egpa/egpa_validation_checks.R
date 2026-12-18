# =============================================================================
# EGPA QSP v2.0 - validation / calibration suite
#
#   Rscript egpa_validation_checks.R        (from the egpa/ folder)
#
# Writes egpa_calibration_results.csv. Exit status 1 if any check that is not
# listed in KNOWN_MISSES fails.
#   structural  - property of the equations (steady state, positivity, ...)
#   input       - reproduces the published PK parameter set it was built from
#   fit         - the target was used to estimate a parameter
#   independent - the target was NOT used in fitting (out-of-sample test)
# Targets are quoted from the PubMed abstracts listed in egpa_references.md.
# =============================================================================

suppressPackageStartupMessages(library(mrgsolve))
source("egpa_mrgsolve_model.R")
mod <- egpa_model()

KNOWN_MISSES <- c("M6", "M8", "M9", "B2")   # documented in egpa_validation_report.md

RES <- list()
chk <- function(id, kind, what, value, target, lo, hi, source) {
  pass <- is.finite(value) && value >= lo && value <= hi
  RES[[length(RES) + 1]] <<- data.frame(id = id, kind = kind, check = what,
    model = signif(value, 4), target = target, accept = sprintf("[%g, %g]", lo, hi),
    pass = pass, source = source)
  cat(sprintf("%-4s %-11s %-64s %10.4g  target %-12s %s\n", id, kind, what, value,
              target, if (pass) "PASS" else if (id %in% KNOWN_MISSES) "MISS" else "FAIL"))
}

# ------------------------------------------------------------------ structural
pd_states <- c("TH2", "IL5T", "E1", "E2", "EOSB", "EOST", "VASC", "AIRW", "BPRE", "BC",
               "PB", "ANCA", "IGE", "NEUR", "MYO", "RENAL", "PHASE")
drift <- 0
for (ph in PHENOTYPES) {
  m <- do.call(param, c(list(mod), ph, list(P_ENTRY = 0, ADAPT = 0)))
  o <- mrgsim_df(m, end = 1825, delta = 1825)
  d <- max(abs(unlist(o[2, pd_states]) - unlist(o[1, pd_states])) / pmax(abs(unlist(o[1, pd_states])), 1e-9))
  drift <- max(drift, d)
}
chk("S1", "structural", "Untreated 5-y max relative drift, 17 PD states x 5 phenotypes", drift, "0", 0, 1e-6,
    "steady state solved in $MAIN")
neg <- 0
for (nm in names(SCENARIOS)) for (ph in PHENOTYPES) {
  o <- run_scenario(mod, SCENARIOS[[nm]], 728, pheno = ph, delta = 7)
  neg <- neg + sum(o[, c(pd_states, "PDOSE", "MEPO_C", "BENRA_C", "RTX_C")] < -1e-6)
}
chk("S2", "structural", "Negative state values, 12 scenarios x 5 phenotypes", neg, "0", 0, 0, "-")
o <- mrgsim_df(mod, events = as.ev(ev(cmt = "MEPO_SC", amt = 300)), end = 1500, delta = 0.05)
auc <- sum(diff(o$time) * (head(o$CM_ugmL, -1) + tail(o$CM_ugmL, -1)) / 2)
chk("S3", "structural", "Mepolizumab mass balance: CL x AUC / (F x dose)", 0.22 * auc / (0.74 * 300), "1", 0.999, 1.001, "-")
h <- mrgsim_df(param(mod, DZ = 1, ADAPT = 0), end = 1)
chk("S4", "structural", "Healthy (DZ = 1) blood eosinophils (cells/uL)", h$EOSB[1], "150", 100, 300, "normal range")
r <- mrgsim_df(param(mod, ADAPT = 0), end = 1)
chk("S5", "structural", "Untreated active EGPA blood eosinophils (cells/uL)", r$EOSB[1], ">1500", 1500, 10000,
    "EGPA hypereosinophilia (Comarmond 2013; ACR/EULAR 2022)")

# ------------------------------------------------------------------ PK
o <- mrgsim_df(mod, events = as.ev(ev(cmt = "MEPO_C", amt = 100)), end = 200, delta = 0.5)
lt <- o[o$time >= 100, ]
chk("P1", "input", "Mepolizumab terminal half-life (d)", log(2) / -coef(lm(log(CM_ugmL) ~ time, lt))[[2]],
    "~20", 15, 25, "Smith 2011")
o <- mrgsim_df(mod, events = as.ev(ev(cmt = "BENRA_C", amt = 30)), end = 200, delta = 0.5)
lt <- o[o$time >= 100, ]
chk("P2", "input", "Benralizumab terminal half-life (d)", log(2) / -coef(lm(log(CB_ugmL) ~ time, lt))[[2]],
    "15.5", 13, 18, "Yan 2019")
o <- mrgsim_df(mod, events = as.ev(dose_benra_asthma(0, 14)), end = 700, delta = 0.25)
chk("P3", "independent", "Benralizumab 30 mg Q8W steady-state Cavg (ug/mL)",
    mean(o$CB_ugmL[o$time > 532 & o$time <= 588]), "1.066", 0.80, 1.35, "Chia 2019")
o <- mrgsim_df(param(mod, P_ENTRY = 20, ADAPT = 0), end = 1)
chk("P4", "input", "Prednisolone elimination half-life (h)", 24 * log(2) / (240 / 45), "2.5-3.5", 2, 4, "Rose 1981")

# ------------------------------------------------------------------ biologic PD
asth <- param(mod, DZ = 1.6, P_ENTRY = 0, ADAPT = 0)          # asthma-like patient
b0 <- mrgsim_df(asth, end = 1)$EOSB[1]
red <- function(C) {
  e <- c(ev(cmt = "MEPO_C", amt = C * 5.3, time = 0), ev(cmt = "MEPO_C", amt = 0.22 * C * 400, rate = 0.22 * C))
  oo <- mrgsim_df(asth, events = as.ev(e), end = 300, delta = 300, obsonly = TRUE)
  100 * (1 - oo$EOSB[oo$time == 300] / b0)
}
imax <- red(300)
ic50 <- uniroot(function(lc) red(exp(lc)) - imax / 2, c(log(0.01), log(10)))$root
chk("D1", "fit", "Mepolizumab maximal blood eosinophil reduction (%)", imax, "~85", 78, 90, "Smith 2011")
chk("D2", "fit", "Mepolizumab IC50 for blood eosinophils (ug/mL)", exp(ic50), "0.45", 0.2, 0.8, "Smith 2011")
ob <- mrgsim_df(asth, events = as.ev(dose_benra(100, 0, 3)), end = 84, delta = 1)
chk("D3", "independent", "Benralizumab 100 mg SC q4w: blood eosinophils day 28 (% change)",
    100 * (ob$EOSB[ob$time == 28] / b0 - 1), "-100", -100, -95, "Laviolette 2013")
chk("D4", "independent", "Benralizumab: IL-5Ra+ marrow eosinophils day 28 (% change)",
    100 * (ob$E2[ob$time == 28] / ob$E2[1] - 1), "undetectable", -100, -90, "Laviolette 2013")
chk("D5", "independent", "Benralizumab 100 mg q4w x3: tissue eosinophils day 84 (% change)",
    100 * (ob$EOST[ob$time == 84] / ob$EOST[1] - 1), "-95.8", -100, -85, "Laviolette 2013 (airway mucosa)")

# ------------------------------------------------------------------ trials (virtual population)
pop <- egpa_vpop(1000)
arms <- c("placebo", "mepo300", "mepo100", "benra")
TR <- lapply(setNames(arms, arms), function(a) trial_endpoints(sim_trial(mod, pop, a)))
S <- sapply(TR, summarise_trial)
cat(sprintf("  virtual MIRRA population: %d of %d source patients eligible\n", nrow(TR$placebo), nrow(pop)))
chk("M1", "fit", "MIRRA placebo: remission at weeks 36 and 48 (%)", S["rem36_48", "placebo"], "3", 0, 7, "Wechsler 2017")
chk("M2", "fit", "MIRRA mepolizumab 300: remission at weeks 36 and 48 (%)", S["rem36_48", "mepo300"], "32", 25, 39, "Wechsler 2017")
chk("M3", "independent", "MIRRA placebo: >=24 weeks accrued remission (%)", S["accrued24", "placebo"], "3", 0, 9, "Wechsler 2017")
chk("M4", "independent", "MIRRA mepolizumab: >=24 weeks accrued remission (%)", S["accrued24", "mepo300"], "28", 20, 38, "Wechsler 2017")
chk("M5", "independent", "MIRRA placebo: no remission at any time (%)", S["no_rem", "placebo"], "81", 70, 90, "Wechsler 2017")
chk("M6", "independent", "MIRRA mepolizumab: no remission at any time (%)", S["no_rem", "mepo300"], "47", 37, 57, "Wechsler 2017")
chk("M7", "independent", "MIRRA annualised relapse rate ratio, mepolizumab/placebo", S["arr", "mepo300"] / S["arr", "placebo"],
    "0.50", 0.36, 0.70, "Wechsler 2017 (95% CI)")
chk("M8", "independent", "MIRRA placebo annualised relapse rate", S["arr", "placebo"], "2.27", 1.6, 3.0, "Wechsler 2017")
chk("M9", "independent", "MIRRA mepolizumab annualised relapse rate", S["arr", "mepo300"], "1.14", 0.8, 1.5, "Wechsler 2017")
chk("M10", "independent", "MIRRA placebo: prednisone <=4 mg/d, weeks 48-52 (%)", S["gc_le4", "placebo"], "7", 2, 14, "Wechsler 2017")
chk("M11", "independent", "MIRRA mepolizumab: prednisone <=4 mg/d, weeks 48-52 (%)", S["gc_le4", "mepo300"], "44", 34, 54, "Wechsler 2017")
chk("B1", "independent", "MANDARA: remission benralizumab - mepolizumab (points)",
    S["rem36_48", "benra"] - S["rem36_48", "mepo300"], "+3 (-13,18)", -13, 18, "Wechsler 2024")
chk("B2", "independent", "MANDARA: GC withdrawal benralizumab - mepolizumab (points)",
    S["gc_zero", "benra"] - S["gc_zero", "mepo300"], "+15", 3, 30, "Wechsler 2024 (41 vs 26 %)")
chk("B3", "independent", "MANDARA: week-52 blood eosinophils, benralizumab (cells/uL)", S["eos52", "benra"], "32", 0, 60, "Wechsler 2024")
chk("B4", "independent", "MANDARA: week-52 eosinophils, mepolizumab / benralizumab", S["eos52", "mepo300"] / max(S["eos52", "benra"], 1),
    "2.2", 1.5, 50, "Wechsler 2024 (71.8 vs 32.4)")
chk("B5", "independent", "Mepolizumab 300 - 100 mg: remission difference (points)", S["rem36_48", "mepo300"] - S["rem36_48", "mepo100"],
    "~0", -10, 10, "Bettiol 2022 (comparable)")

IND <- lapply(c(gc = "gc", rtx = "rtx"), function(a) induction_endpoints(sim_induction(mod, pop, a)))
chk("I1", "fit", "Newly diagnosed, GC alone: remission (BVAS 0) by day 180 (%)", 100 * mean(IND$gc$anyrem), "93", 85, 100, "Ribi 2008 (CHUSPAN)")
chk("I2", "independent", "Newly diagnosed, GC alone: relapse in first year (%)", 100 * mean(IND$gc$relapse), "35 (mostly yr 1)", 15, 40, "Ribi 2008 (CHUSPAN)")
chk("I3", "independent", "Conventional arm: BVAS 0 and prednisone <=7.5 mg at day 180 (%)", 100 * mean(IND$gc$rem180), "60.4", 48, 72, "Terrier 2025 (REOVAS)")
chk("I4", "independent", "Rituximab - conventional: day-180 remission (points)", 100 * (mean(IND$rtx$rem180) - mean(IND$gc$rem180)),
    "+3.1", -15, 20, "Terrier 2025 (RR 1.05, 0.78-1.42)")
chk("I5", "independent", "Rituximab - conventional: day-360 remission (points)", 100 * (mean(IND$rtx$rem360) - mean(IND$gc$rem360)),
    "similar", -15, 20, "Terrier 2025")

# ------------------------------------------------------------------ B cells, withdrawal
o <- run_scenario(mod, SCENARIOS[["7. Prednisone + rituximab 1 g x2"]], 1460, pheno = PHENOTYPES[[1]], delta = 1)
t_rep <- o$time[which(o$time > 30 & o$BC > 10)[1]] / 30.4
chk("R1", "fit", "Rituximab 1 g x2: months to B-cell repopulation (>10/uL)", t_rep, "21 (median)", 15, 27, "Thiel 2017 (EGPA)")
chk("R2", "independent", "Rituximab: B cells at month 6 (cells/uL)", o$BC[o$time == 182], "<10 (depleted)", 0, 10, "Thiel 2017")
o <- run_scenario(mod, SCENARIOS[["11. Mepolizumab stopped at week 52"]], 728, pheno = PHENOTYPES[[1]],
                  extra = list(FCHR = 0.5), delta = 1)
before <- max(o$PDOSE_mg[o$time > 300 & o$time <= 364])
after <- max(o$PDOSE_mg[o$time > 400 & o$time <= 728])
chk("W1", "independent", "Mepolizumab stopped: rise of required prednisone (mg/d)", after - before, "recurrence", 1, 60, "Kim 2010")

res <- do.call(rbind, RES)
write.csv(res, "egpa_calibration_results.csv", row.names = FALSE)
cnt <- table(res$kind, res$pass)
cat(sprintf("\n%d/%d checks pass (%s)\n", sum(res$pass), nrow(res),
            paste(sprintf("%s %d/%d", rownames(cnt), cnt[, "TRUE"], rowSums(cnt)), collapse = ", ")))
bad <- res$id[!res$pass & !(res$id %in% KNOWN_MISSES)]
if (length(bad)) { cat("UNEXPECTED FAILURES:", bad, "\n"); quit(status = 1) }
