## =====================================================================
##  Validation harness -- HIV-associated Cryptococcal Meningitis QSP model
##  Run:  Rscript cm_validation_check.R
##  Writes: cm_validation_results.csv
## ---------------------------------------------------------------------
##  Every check is a pass/fail assertion with the observed value recorded,
##  so the table can be regenerated and compared between validation passes.
##  2026-12-16 validation (Claude Opus 5.5).
## =====================================================================

suppressMessages({library(mrgsolve); library(dplyr)})

HERE <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) normalizePath(dirname(f)) else getwd()
}, error = function(e) getwd())
setwd(HERE)

source("cm_mrgsolve_model.R")

RES <- list()
chk <- function(group, name, value, pass, target = NA_character_) {
  RES[[length(RES) + 1]] <<- data.frame(
    group = group, check = name,
    value = if (is.numeric(value)) sprintf("%.4g", value) else as.character(value),
    target = as.character(target), pass = isTRUE(pass), stringsAsFactors = FALSE)
  cat(sprintf("[%s] %-52s %-14s %s\n", if (isTRUE(pass)) "PASS" else "FAIL",
              name, if (is.numeric(value)) sprintf("%.4g", value) else value,
              if (is.na(target)) "" else paste("target", target)))
  invisible(NULL)
}

## ---------------------------------------------------------------- 1. build
chk("structure", "model compiles and loads", "yes", TRUE)
chk("structure", "ODE compartments", length(init(mod)), length(init(mod)) == 53, "53")
chk("structure", "parameters", length(param(mod)), length(param(mod)) == 204, "204")
chk("structure", "treatment scenarios", length(cm_scenarios),
    length(cm_scenarios) >= 5, ">= 5")

## ------------------------------------------------- 2. presenting state
y0   <- cm_burnin()
keep <- intersect(names(y0), names(init(mod)))
chk("baseline", "presenting CSF GXM (ug/mL)", y0$GXM, abs(y0$GXM - 91.8) < 1.0, "91.8 (python)")
chk("baseline", "presenting opening pressure (mmH2O)", y0$ICP_o,
    abs(y0$ICP_o - 250.1) < 1.0, "250.1 (python)")
chk("baseline", "presenting CSF leucocytes (/uL)", y0$WBC, abs(y0$WBC - 7.7) < 0.3, "7.7 (python)")
chk("baseline", "presenting outflow resistance (cmH2O/(mL/min))", y0$Rout * 1440,
    abs(y0$Rout * 1440 - 62.4) < 1.0, "62.4 (python)")

RUN <- function(p, end = 70, d = 0.25, hmax = 0.02)
  mod %>% init(as.list(y0[keep])) %>%
  param(c(p, list(INITMODE = 0, CLAMPF = 0))) %>%
  mrgsim(end = end, delta = d, hmax = hmax) %>% as_tibble()

## -------------------------------------- 3. SOLVER INDEPENDENCE (the 2026-12-16 defect)
## The therapeutic lumbar puncture is a 0.0208-day drainage window.  Before
## the self.mtime() registration added in $MAIN, LSODA stepped over it and
## the answer depended on hmax: 138 mL drained at hmax = 0.02, 66 mL at
## hmax = 0.05, 68 mL at the mrgsolve default.  This check is the regression
## test for that; it must hold for EVERY scenario, not only the LP arm.
nbad <- 0
for (nm in names(cm_scenarios)) {
  v <- sapply(c(0, 0.1, 0.05, 0.02, 0.005), function(h) {
    s <- RUN(cm_scenarios[[nm]]$par, hmax = h)
    c(cm_efa(s), s$Mortality[which.min(abs(s$time - 70))], tail(s$CLPV, 1))
  })
  spread <- max(apply(v, 1, function(x) diff(range(x))))
  if (spread > 1e-6) nbad <- nbad + 1
}
chk("solver", "scenarios whose result depends on hmax", nbad, nbad == 0, "0")

## -------------------------------------------------- 4. no negative or non-finite states
negs <- 0
for (nm in names(cm_scenarios)) {
  s  <- RUN(cm_scenarios[[nm]]$par, end = 182)
  st <- intersect(names(init(mod)), names(s))
  ## Vex is a DEVIATION variable (0 = the healthy CSF volume), so it is
  ## allowed to go negative; everything else is a true amount or level.
  st <- setdiff(st, "Vex")
  if (any(vapply(st, function(v) min(s[[v]]), 0) < -1e-6)) negs <- negs + 1
  if (any(!is.finite(as.matrix(s[vapply(s, is.numeric, TRUE)])))) negs <- negs + 1
}
chk("states", "scenarios with a negative or non-finite state (182 d)", negs, negs == 0, "0")

## ------------------------------------------------------------- 5. mass balance
s <- RUN(cm_scenarios$ambd_5fc$par, end = 70, d = 0.01, hmax = 0.005)
Cd  <- s$Ad / 30
bal <- 14 * 1.0 * 60 -
  sum(diff(s$time) * head(34.6 * Cd, -1)) -
  sum(diff(s$time) * head(0.160 * s$Abr, -1)) -
  sum(diff(s$time) * head(0.055 * s$Akid, -1)) -
  tail(s$Ad + s$Ad2 + s$Abr + s$Akid, 1)
chk("mass", "AmB-d mass-balance residual over 840 mg (mg)", bal, abs(bal) < 0.5, "< 0.5")

## --------------------------------------------------------- 6. PK vs literature
pk <- function(p, end, f) f(RUN(p, end = end, d = 0.02))
chk("PK", "L-AmB 10 mg/kg Cmax (ug/mL)", max(RUN(cm_scenarios$ambition$par, 70, 0.02)$Al / 5),
    abs(max(RUN(cm_scenarios$ambition$par, 70, 0.02)$Al / 5) - 120) < 20, "~120 (Stone 2016)")
d <- RUN(cm_scenarios$ambd_5fc$par, 20, 0.02)
chk("PK", "AmB-d 1 mg/kg Cmax (ug/mL)", max(d$Ad / 30),
    max(d$Ad / 30) > 1.5 && max(d$Ad / 30) < 3.0, "1.5-3.0")
f <- RUN(cm_scenarios$flu1200$par, 28, 0.02)
chk("PK", "fluconazole 1200 mg steady-state plasma (ug/mL)", f$Cfl_o[which.min(abs(f$time - 13))],
    f$Cfl_o[which.min(abs(f$time - 13))] > 25 && f$Cfl_o[which.min(abs(f$time - 13))] < 50, "25-50")
chk("PK", "fluconazole CSF:plasma ratio", f$FLcsf[which.min(abs(f$time - 13))] /
      f$Cfl_o[which.min(abs(f$time - 13))],
    abs(f$FLcsf[which.min(abs(f$time - 13))] / f$Cfl_o[which.min(abs(f$time - 13))] - 0.8) < 0.05, "0.8")
oa <- RUN(cm_scenarios$oral_acta$par, 14, 0.02)
chk("PK", "5FC daily-average plasma, normal GFR (ug/mL)", max(oa$Cfc_o),
    max(oa$Cfc_o) > 25 && max(oa$Cfc_o) < 50, "25-50 (daily average, not q6h peak)")

## ------------------------------------------- 7. calibration against the trials
ct <- cm_calibration()
for (i in seq_len(nrow(ct))) {
  chk("EFA", paste0("EFA ", ct$scenario[i], " (log10 CFU/mL/d)"), ct$efa_model[i],
      abs(ct$efa_model[i] - ct$efa_pub[i]) <= 0.07, sprintf("%.2f +/- 0.07", ct$efa_pub[i]))
}
for (i in which(!is.na(ct$m10_pub))) {
  chk("mortality", paste0("10-week mortality ", ct$scenario[i], " (%)"), 100 * ct$m10_model[i],
      abs(100 * (ct$m10_model[i] - ct$m10_pub[i])) <= 5,
      sprintf("%.1f +/- 5 pp", 100 * ct$m10_pub[i]))
}
chk("EFA", "mean |EFA residual| over 9 arms", mean(abs(ct$efa_model - ct$efa_pub)),
    mean(abs(ct$efa_model - ct$efa_pub)) < 0.04, "< 0.04")
chk("mortality", "mean |10-week residual| over 8 arms (pp)",
    100 * mean(abs(ct$m10_model - ct$m10_pub), na.rm = TRUE),
    100 * mean(abs(ct$m10_model - ct$m10_pub), na.rm = TRUE) < 4, "< 4 pp")

## ------------------------------------------------- 8. held-out structural results
a  <- RUN(cm_scenarios$ambition$par)
st <- a$time[which(a$Sterile == 1)[1]]
chk("two clocks", "AMBITION day of first negative culture", st, abs(st - 13.5) < 1, "13.5")
chk("two clocks", "CSF GXM on that day as % of presenting",
    100 * approx(a$time, a$GXM, st)$y / a$GXM[1],
    abs(100 * approx(a$time, a$GXM, st)$y / a$GXM[1] - 85) < 4, "~85%")
chk("two clocks", "last day ICP >= 250 mmH2O (AMBITION)", max(a$time[a$ICP_o >= 250]),
    abs(max(a$time[a$ICP_o >= 250]) - 17.8) < 1, "17.8")

lp <- RUN(cm_scenarios$ambition_lp$par)
chk("lumbar puncture", "CSF volume drained over 7 LPs (mL)", tail(lp$CLPV, 1),
    abs(tail(lp$CLPV, 1) - 137.8) < 2, "137.8")
chk("lumbar puncture", "GXM removed over 7 LPs (mg)", tail(lp$CLPG, 1) / 1000,
    abs(tail(lp$CLPG, 1) / 1000 - 10.7) < 0.5, "10.7")
chk("lumbar puncture", "10-week mortality with 7 LPs (%)",
    100 * lp$Mortality[which.min(abs(lp$time - 70))],
    abs(100 * lp$Mortality[which.min(abs(lp$time - 70))] - 19.7) < 1, "19.7")
chk("lumbar puncture", "pressure-time integral above 250 with LPs (mmH2O.d)", tail(lp$AICP, 1),
    tail(lp$AICP, 1) < 5, "< 5 (172 without)")

sr <- RUN(cm_scenarios$ambition_sert$par)
chk("sertraline", "peak free brain sertraline (ng/mL)", 1000 * max(sr$SrFree),
    abs(1000 * max(sr$SrFree) - 33.8) < 1.5, "33.8 (0.56% of EC50)")
chk("sertraline", "EFA change from sertraline (log10/day)", cm_efa(sr) - cm_efa(a),
    abs(cm_efa(sr) - cm_efa(a)) < 0.002, "0.000 (ASTRO-CM was negative)")

e5 <- RUN(cm_scenarios$ambd_5fc$par, 14, 0.02)
ef <- RUN(cm_scenarios$ambd_flu$par, 14, 0.02)
chk("ergosterol", "effective AmB EC50 day 7 with 5FC (ug/mL)", e5$EC50Aeff[which.min(abs(e5$time - 7))],
    abs(e5$EC50Aeff[which.min(abs(e5$time - 7))] - 3.16) < 0.1, "3.16")
chk("ergosterol", "effective AmB EC50 day 7 with fluconazole (ug/mL)",
    ef$EC50Aeff[which.min(abs(ef$time - 7))],
    abs(ef$EC50Aeff[which.min(abs(ef$time - 7))] - 5.05) < 0.1, "5.05 (azole antagonism)")

e7 <- RUN(cm_scenarios$coat_early$par, 182, 1)
e35 <- RUN(cm_scenarios$coat_deferred$par, 182, 1)
gap <- 100 * (tail(e7$Mortality, 1) - tail(e35$Mortality, 1))
chk("ART timing", "26-week mortality gap, ART day 7 vs 35 (pp)", gap,
    gap > 10 && gap < 22, "COAT 15 pp")

hb <- mod %>% init(as.list(cm_burnin(logCFU = 5.9)[keep])) %>%
  param(c(cm_scenarios$ambition$par, list(INITMODE = 0, CLAMPF = 0))) %>%
  mrgsim(end = 70, delta = 0.25, hmax = 0.02) %>% as_tibble()
chk("phenotype", "high-burden presenting GXM (ug/mL)", hb$GXM[1],
    abs(hb$GXM[1] - 956) < 30, "956 (python 958)")
chk("phenotype", "high-burden 10-week mortality (%)",
    100 * hb$Mortality[which.min(abs(hb$time - 70))],
    abs(100 * hb$Mortality[which.min(abs(hb$time - 70))] - 69.9) < 2, "69.9")

## ------------------------------------------------------------------ write
out <- bind_rows(RES)
write.csv(out, file.path(HERE, "cm_validation_results.csv"), row.names = FALSE)
cat(sprintf("\n%d/%d checks pass.  Written to cm_validation_results.csv\n",
            sum(out$pass), nrow(out)))
if (!all(out$pass)) {
  cat("\nFailing checks:\n"); print(out[!out$pass, c("group", "check", "value", "target")])
}
