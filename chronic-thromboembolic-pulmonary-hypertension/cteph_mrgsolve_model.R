## ============================================================
## CTEPH QSP Model - scenario analysis (v2)
## Chronic Thromboembolic Pulmonary Hypertension
## ------------------------------------------------------------
## The model itself lives in cteph_model_code.R, which this script
## and cteph_shiny_app.R both source, so there is exactly one set of
## equations in the directory.
##
##   24 ODE compartments: 10 drug PK + 14 disease / physiology
##   8 treatment scenarios
##   7 parameters fitted to CHEST-1, MERIT-1 and CTREPH
##     (cteph_calibrate.R); everything else is literature-fixed.
##
## Run:  Rscript cteph_mrgsolve_model.R
## Writes cteph_reference_output.txt and, if ggplot2 is available,
## cteph_scenarios.png.
## ============================================================
suppressMessages({
  library(mrgsolve); library(dplyr); library(tidyr)
})
source("cteph_model_code.R")
if (file.exists("cteph_calibrated_params.R")) {
  source("cteph_calibrated_params.R")
  cteph_mod <- param(cteph_mod, cteph_fitted)
}

at   <- function(d, w) d[which.min(abs(d$week - w)), ]
sim  <- function(...) cteph_simulate(cteph_mod, ...)

## ============================================================
## Treatment scenarios
## ============================================================
SCEN <- list(
  list(id = "1. Anticoagulation only",
       args = list(weeks = 104)),
  list(id = "2. No anticoagulation",
       args = list(weeks = 104, ac = 0)),
  list(id = "3. Riociguat 2.5 mg TID",
       args = list(weeks = 104, rio_mg = 2.5)),
  list(id = "4. Macitentan 10 mg QD",
       args = list(weeks = 104, mac_mg = 10)),
  list(id = "5. Riociguat + macitentan",
       args = list(weeks = 104, rio_mg = 2.5, mac_mg = 10)),
  list(id = "6. SC treprostinil 30 ng/kg/min",
       args = list(weeks = 104, tre_ng = 30)),
  list(id = "7. BPA x6 + riociguat",
       args = list(weeks = 104, rio_mg = 2.5, bpa_n = 6, bpa_frac = 0.18)),
  list(id = "8. PEA + riociguat",
       args = list(weeks = 104, rio_mg = 2.5, pea_frac = 0.85))
)

runs <- lapply(SCEN, function(s) {
  d <- do.call(sim, s$args); d$scenario <- s$id; d
})
names(runs) <- sapply(SCEN, `[[`, "id")
results <- bind_rows(runs)

base <- at(runs[[1]], 0)

out <- file("cteph_reference_output.txt", "w")
say <- function(...) { cat(..., "\n", sep = "", file = out); cat(..., "\n", sep = "") }

say("================================================================")
say("CTEPH QSP model v2 - reference output")
say("================================================================")
say("")
say("Baseline patient (an exact fixed point of the system):")
say(sprintf("  obstructed fraction of the bed  %.3f", base$occlO))
say(sprintf("  small-vessel narrowing          %.3f", base$narrowO))
say(sprintf("  PVR                             %.1f dyn.s/cm5 (%.2f WU)", base$PVRo, base$PVRwu))
say(sprintf("  mPAP                            %.1f mmHg", base$mPAPo))
say(sprintf("  PCWP / mRAP                     %.1f / %.1f mmHg", param(cteph_mod)$PCWP, base$mRAPo))
say(sprintf("  cardiac output / index          %.2f L/min / %.2f L/min/m2", base$COo, base$CIo))
say(sprintf("  arterial saturation             %.1f %%", base$SAO2))
say(sprintf("  NT-proBNP                       %.0f pg/mL", base$NTBNP))
say(sprintf("  6-minute walk distance          %.0f m", base$SMWD))
say(sprintf("  WHO FC / ESC-ERS risk score     %.0f / %.2f", base$WHOFC, base$RISK))
say("")

## ---- fixed-point check --------------------------------------
drift <- sim(weeks = 520)
d0 <- at(drift, 0); d10 <- at(drift, 520)
say("Fixed-point check (10 years, untreated, anticoagulated):")
say(sprintf("  |dPVR| %.2e   |dmPAP| %.2e   |d6MWD| %.2e   |dNT-proBNP| %.2e",
            abs(d10$PVRo - d0$PVRo), abs(d10$mPAPo - d0$mPAPo),
            abs(d10$SMWD - d0$SMWD), abs(d10$NTBNP - d0$NTBNP)))
say("")

## ---- scenario table -----------------------------------------
say("================================================================")
say("Scenario summary")
say("================================================================")
hdr <- sprintf("%-32s %6s %7s %6s %6s %6s %7s %6s %5s",
               "scenario", "wk", "PVR", "dPVR", "mPAP", "CI", "NTBNP", "6MWD", "risk")
say(hdr); say(strrep("-", nchar(hdr)))
for (s in SCEN) {
  d <- runs[[s$id]]
  for (w in c(16, 52, 104)) {
    x <- at(d, w)
    say(sprintf("%-32s %6d %7.1f %6.0f %6.1f %6.2f %7.0f %6.0f %5.2f",
                if (w == 16) s$id else "", w, x$PVRo, x$PVRo - base$PVRo,
                x$mPAPo, x$CIo, x$NTBNP, x$SMWD, x$RISK))
  }
}
say("")

## ---- steady-state PK ----------------------------------------
say("================================================================")
say("Steady-state pharmacokinetics (week 4)")
say("================================================================")
pkwin <- function(d, t0, t1, col) {
  w <- d[d$time >= t0 & d$time <= t1, ]
  c(cmax = max(w[[col]]), cmin = min(w[[col]]), cavg = mean(w[[col]]))
}
dr <- cteph_simulate(cteph_mod, weeks = 4, rio_mg = 2.5, delta = 0.1)
dm <- cteph_simulate(cteph_mod, weeks = 4, mac_mg = 10,  delta = 0.1)
dt <- cteph_simulate(cteph_mod, weeks = 4, tre_ng = 30,  delta = 0.05)
r <- pkwin(dr, 664, 672, "CpRIO"); rm1 <- pkwin(dr, 664, 672, "CmRIO")
m <- pkwin(dm, 648, 672, "CpMAC"); ma  <- pkwin(dm, 648, 672, "CmACT")
tt <- pkwin(dt, 671, 672, "CpTRE")
say(sprintf("  riociguat 2.5 mg TID    Cmax %6.1f  Cmin %6.1f  Cavg %6.1f ng/mL  AUCtau %6.0f ng.h/mL",
            r["cmax"], r["cmin"], r["cavg"], r["cavg"] * 8))
say(sprintf("  M-1 metabolite          Cmax %6.1f  Cmin %6.1f  Cavg %6.1f ng/mL  (%.2f x parent)",
            rm1["cmax"], rm1["cmin"], rm1["cavg"], rm1["cavg"] / r["cavg"]))
say(sprintf("  macitentan 10 mg QD     Cmax %6.1f  Cmin %6.1f  Cavg %6.1f ng/mL  AUCtau %6.0f ng.h/mL",
            m["cmax"], m["cmin"], m["cavg"], m["cavg"] * 24))
say(sprintf("  ACT-132577              Cmax %6.1f  Cmin %6.1f  Cavg %6.1f ng/mL  (%.2f x parent)",
            ma["cmax"], ma["cmin"], ma["cavg"], ma["cavg"] / m["cavg"]))
say(sprintf("  treprostinil 30 ng/kg/min  Cavg %5.2f ng/mL", tt["cavg"]))
say("")

## ---- calibration anchors ------------------------------------
say("================================================================")
say("Calibration anchors (fitted) and held-out comparisons")
say("================================================================")
rio16 <- at(sim(weeks = 16, rio_mg = 2.5), 16)
mac16 <- at(sim(weeks = 16, mac_mg = 10 ), 16)
mac24 <- at(sim(weeks = 24, mac_mg = 10 ), 24)
tre24 <- at(sim(weeks = 24, tre_ng = 30 ), 24)
rio52 <- at(sim(weeks = 52, rio_mg = 2.5), 52)
pea   <- sim(weeks = 104, pea_frac = 0.85)
bpa   <- sim(weeks = 104, bpa_n = 6, bpa_frac = 0.18)
race_b <- at(sim(weeks = 26, bpa_n = 5, bpa_frac = 0.18), 26)
race_r <- at(sim(weeks = 26, rio_mg = 2.5), 26)

NFIT <- 0
chk <- function(label, obs, mod, fitted, tol = 1.5) {
  if (fitted) NFIT <<- NFIT + 1
  ok <- if (is.na(obs)) NA else {
    if (obs == 0) abs(mod) < 0.1 else (abs(mod / obs) <= tol && abs(obs / mod) <= tol) ||
      abs(mod - obs) <= 0.1 * abs(obs)
  }
  say(sprintf("  %-46s obs %9.2f  model %9.2f  %-7s %s",
              label, obs, mod, if (fitted) "FITTED" else "", ifelse(isTRUE(ok), "ok", "MISS")))
  isTRUE(ok)
}
res <- c(
  chk("CHEST-1 dPVR wk16 (dyn.s/cm5)",        -226,  rio16$PVRo - base$PVRo, TRUE),
  chk("CHEST-1 d6MWD wk16 (m)",                  39,  rio16$SMWD - base$SMWD, TRUE),
  chk("CHEST-1 dNT-proBNP wk16 (pg/mL)",       -291,  rio16$NTBNP - base$NTBNP, TRUE),
  chk("CHEST-1 baseline 6MWD (m)",              342,  base$SMWD, TRUE),
  chk("CHEST-1 baseline NT-proBNP (pg/mL)",    1508,  base$NTBNP, TRUE),
  chk("MERIT-1 PVR ratio wk16",                0.73,  mac16$PVRo / base$PVRo, TRUE),
  chk("CTREPH dPVR wk24 (dyn.s/cm5)",          -206,  tre24$PVRo - base$PVRo, TRUE),
  chk("CHEST-1 dmPAP wk16 (mmHg)  [held out]",   -4,  rio16$mPAPo - base$mPAPo, FALSE),
  chk("CHEST-1 dCI wk16 (L/min/m2) [held out]", 0.5,  rio16$CIo - base$CIo, FALSE),
  chk("CHEST-2 d6MWD wk52 (m)      [held out]",  50,  rio52$SMWD - base$SMWD, FALSE),
  chk("MERIT-1 d6MWD wk24 (m)      [held out]",  34,  mac24$SMWD - base$SMWD, FALSE),
  chk("CTREPH d6MWD wk24 (m)       [held out]",  45,  tre24$SMWD - base$SMWD, FALSE),
  chk("Madani PEA PVR ratio        [held out]", 0.35, at(pea, 1)$PVRo / base$PVRo, FALSE),
  chk("Madani PEA mPAP (mmHg)      [held out]",   26, at(pea, 1)$mPAPo, FALSE),
  chk("Mizoguchi BPA mPAP (mmHg)   [held out]",   24, at(bpa, 26)$mPAPo, FALSE),
  chk("Mizoguchi BPA PVR ratio     [held out]", 0.35, at(bpa, 26)$PVRo / base$PVRo, FALSE),
  chk("RACE BPA PVR ratio wk26     [held out]", 0.60, race_b$PVRo / base$PVRo, FALSE),
  chk("RACE riociguat PVR ratio wk26 [held out]",0.76, race_r$PVRo / base$PVRo, FALSE)
)
say("")
say(sprintf("  %d of %d checks within 1.5x (%d fitted anchors, %d held out)",
            sum(res), length(res), NFIT, length(res) - NFIT))
say("")

## ---- structural checks --------------------------------------
say("================================================================")
say("Structural checks")
say("================================================================")
allst <- results[, intersect(names(results), names(as.list(init(cteph_mod))))]
say(sprintf("  no negative states                    %s",
            if (min(unlist(allst)) >= -1e-9) "PASS" else "FAIL"))
say(sprintf("  obstruction never exceeds OCC_MAX     %s",
            if (max(results$occlO) <= param(cteph_mod)$OCC_MAX + 1e-9) "PASS" else "FAIL"))
say(sprintf("  SaO2 within 60-99 %%                   %s",
            if (min(results$SAO2) >= 60 && max(results$SAO2) <= 99.0001) "PASS" else "FAIL"))
noac <- runs[["2. No anticoagulation"]]
say(sprintf("  untreated disease progresses off AC   %s  (PVR %.0f -> %.0f, 6MWD %.0f -> %.0f)",
            if (at(noac, 104)$PVRo > base$PVRo * 1.2) "PASS" else "FAIL",
            base$PVRo, at(noac, 104)$PVRo, base$SMWD, at(noac, 104)$SMWD))
say(sprintf("  PEA benefit is durable to 2 years     %s  (PVR ratio wk1 %.2f, wk104 %.2f)",
            if (at(pea, 104)$PVRo <= at(pea, 1)$PVRo * 1.05) "PASS" else "FAIL",
            at(pea, 1)$PVRo / base$PVRo, at(pea, 104)$PVRo / base$PVRo))
say(sprintf("  plasma ET-1 rises on an ERA           %s  (%.2f -> %.2f pg/mL)",
            if (mac16$ET1 > base$ET1) "PASS" else "FAIL", base$ET1, mac16$ET1))
cmb <- at(sim(weeks = 16, rio_mg = 2.5, mac_mg = 10), 16)
say(sprintf("  combination beats either monotherapy  %s  (PVR %.0f vs %.0f / %.0f)",
            if (cmb$PVRo < min(rio16$PVRo, mac16$PVRo)) "PASS" else "FAIL",
            cmb$PVRo, rio16$PVRo, mac16$PVRo))
dose <- sapply(c(0.5, 1.0, 1.5, 2.0, 2.5), function(d) at(sim(weeks = 16, rio_mg = d), 16)$PVRo)
say(sprintf("  riociguat dose-response is monotone   %s  (%s)",
            if (all(diff(dose) < 0)) "PASS" else "FAIL",
            paste(round(dose), collapse = " > ")))
close(out)

## ---- figure --------------------------------------------------
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  long <- results %>%
    select(week, scenario, PVRo, mPAPo, CIo, SMWD, NTBNP, SAO2) %>%
    pivot_longer(-c(week, scenario)) %>%
    mutate(name = recode(name,
      PVRo = "PVR (dyn.s/cm5)", mPAPo = "mPAP (mmHg)", CIo = "Cardiac index (L/min/m2)",
      SMWD = "6MWD (m)", NTBNP = "NT-proBNP (pg/mL)", SAO2 = "SaO2 (%)"))
  p <- ggplot(long, aes(week, value, colour = scenario)) +
    geom_line(linewidth = 0.8) +
    facet_wrap(~name, scales = "free_y") +
    labs(title = "CTEPH QSP model v2 - treatment scenarios",
         x = "Week", y = NULL, colour = NULL) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom") +
    guides(colour = guide_legend(nrow = 3))
  ggsave("cteph_scenarios.png", p, width = 11, height = 7.5, dpi = 150)
  message("wrote cteph_scenarios.png")
}
message("wrote cteph_reference_output.txt")
