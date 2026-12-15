## ============================================================
## Chronic Spontaneous Urticaria (CSU) QSP model - scenario analysis (v2)
## ------------------------------------------------------------
## The equations live in csu_model_code.R, which this script and
## csu_shiny_app.R both source, so there is exactly one set of
## equations in the directory.
##
##   26 ODE compartments: 12 drug PK + 14 disease / physiology
##   9 treatment scenarios
##   4 symptom-map parameters and 3 population-spread parameters
##     fitted to ASTERIA I, REMIX-1/2 and the PEARL baseline
##     (csu_calibrate.R); everything else is literature-fixed.
##
## Run:  Rscript csu_mrgsolve_model.R
## Writes csu_reference_output.txt and, if ggplot2 is available,
## csu_scenarios.png.
## ============================================================
suppressMessages({
  library(mrgsolve); library(dplyr); library(tidyr)
})
source("csu_model_code.R")
if (file.exists("csu_calibrated_params.R")) {
  source("csu_calibrated_params.R")
  csu_mod <- param(csu_mod, csu_fitted)
}

at  <- function(d, w) d[which.min(abs(d$week - w)), ]
sim <- function(...) csu_simulate(csu_mod, ...)

## ============================================================
## Treatment scenarios
## ============================================================
SCEN <- list(
  list(id = "1. No treatment",                 args = list(weeks = 52)),
  list(id = "2. Cetirizine 10 mg QD",          args = list(weeks = 52, ah_mg = 10)),
  list(id = "3. Cetirizine 40 mg/day (4x)",    args = list(weeks = 52, ah_mg = 40)),
  list(id = "4. Omalizumab 150 mg q4w + AH",   args = list(weeks = 52, ah_mg = 10, oma_mg = 150)),
  list(id = "5. Omalizumab 300 mg q4w + AH",   args = list(weeks = 52, ah_mg = 10, oma_mg = 300)),
  list(id = "6. Omalizumab 300 mg, stop wk24", args = list(weeks = 52, ah_mg = 10, oma_mg = 300,
                                                           oma_stop_wk = 24)),
  list(id = "7. Remibrutinib 25 mg BID + AH",  args = list(weeks = 52, ah_mg = 10, rem_mg = 25)),
  list(id = "8. Dupilumab 300 mg q2w + AH",    args = list(weeks = 52, ah_mg = 10, dup_mg = 300)),
  list(id = "9. Ciclosporin 150 mg BID + AH",  args = list(weeks = 52, ah_mg = 10, csa_mg = 150))
)

runs <- lapply(SCEN, function(s) {
  d <- do.call(sim, c(list(delta = 6), s$args)); d$scenario <- s$id; d
})
names(runs) <- sapply(SCEN, `[[`, "id")
results <- bind_rows(runs)

none <- runs[["1. No treatment"]]
pbo  <- runs[["2. Cetirizine 10 mg QD"]]
o150 <- runs[["4. Omalizumab 150 mg q4w + AH"]]
o300 <- runs[["5. Omalizumab 300 mg q4w + AH"]]
ostp <- runs[["6. Omalizumab 300 mg, stop wk24"]]
rem  <- runs[["7. Remibrutinib 25 mg BID + AH"]]
dup  <- runs[["8. Dupilumab 300 mg q2w + AH"]]
csa  <- runs[["9. Ciclosporin 150 mg BID + AH"]]
base <- at(none, 0)

out <- file("csu_reference_output.txt", "w")
say <- function(...) { s <- sprintf(...); cat(s, "\n"); writeLines(s, out) }

say("================================================================")
say("CSU QSP model v2 - reference output     %s", format(Sys.Date()))
say("================================================================")
say("")
say("Structure: %d compartments, %d parameters",
    length(mrgsolve::outvars(csu_mod)$cmt), length(as.list(mrgsolve::param(csu_mod))))
say("")

## ---- 1. scenario summary -------------------------------------
say("---- Scenario summary (typical patient) ------------------------")
say("%-32s %7s %7s %7s %7s", "scenario", "UAS7_0", "wk12", "wk24", "wk52")
for (s in names(runs)) {
  d <- runs[[s]]
  say("%-32s %7.0f %7.0f %7.0f %7.0f", s, at(d, 0)$UAS7, at(d, 12)$UAS7,
      at(d, 24)$UAS7, at(d, 52)$UAS7)
}
say("")

## ---- 2. steady state -----------------------------------------
say("---- Untreated steady state (k_remit = 0) ----------------------")
ss <- sim(weeks = 52, delta = 168, par = list(k_remit = 0))
states <- c("IgE_f", "FceRI", "BTKa", "Gran", "Hskin", "Hplas",
            "LTskin", "IL31", "T2", "Wheal", "Itch", "Baso")
drift <- sapply(states, function(v)
  abs(tail(ss[[v]], 1) - ss[[v]][1]) / max(1e-12, abs(ss[[v]][1])))
say("  maximum relative drift over 52 weeks: %.2e (%s)",
    max(drift), names(which.max(drift)))
say("  baseline UAS7 %.0f, free IgE %.0f IU/mL, basophils %.1f /uL",
    ss$UAS7[1], ss$IgE_IU[1], ss$Baso[1])
say("")

## ---- 3. PK ----------------------------------------------------
say("---- Pharmacokinetics -----------------------------------------")
ah <- sim(weeks = 2, delta = 0.25, ah_mg = 10)
say("  cetirizine 10 mg QD      Cmax %.3f mg/L at %.1f h, trough %.3f mg/L",
    max(ah$CONC_AH[ah$time <= 24]), ah$time[which.max(ah$CONC_AH[ah$time <= 24])],
    at(ah, 1)$CONC_AH)
say("  omalizumab 300 mg q4w    wk1 %.1f, wk12 %.1f, wk24 %.1f mg/L",
    at(o300, 1)$CONC_OMA, at(o300, 12)$CONC_OMA, at(o300, 24)$CONC_OMA)
say("  dupilumab 300 mg q2w     wk12 trough %.1f mg/L", at(dup, 12)$CONC_DUP)
rm2 <- sim(weeks = 2, delta = 0.25, rem_mg = 25)
say("  remibrutinib 25 mg BID   Cmax %.4f mg/L, active BTK at wk2 %.3f",
    max(rm2$CONC_REM), at(rm2, 2)$BTKa)
say("")

## ---- 4. virtual trial -----------------------------------------
say("---- Virtual trial, week 12 (n screened to UAS7 >= 16 on AH) ---")
vp <- csu_vpop(400, sd = if (exists("csu_vpop_sd")) csu_vpop_sd else NULL)
vs <- csu_screen(vp, mod = csu_mod)
arm <- function(lbl, ...) {
  d <- csu_sim_pop(vs, mod = csu_mod, weeks = 12, delta = 84, ...)
  b <- d[d$week == 0, c("ID", "UAS7")]
  w <- d[abs(d$week - 12) < 1e-6, c("ID", "UAS7", "WCU", "CRS")]
  m <- merge(b, w, by = "ID", suffixes = c("_0", "_12"))
  r <- c(base = mean(m$UAS7_0), d12 = mean(m$UAS7_12 - m$UAS7_0),
         wcu = 100 * mean(m$WCU), crs = 100 * mean(m$CRS))
  say("  %-26s base %4.1f  dUAS7 %6.1f  UAS7<=6 %5.1f %%  UAS7=0 %5.1f %%",
      lbl, r["base"], r["d12"], r["wcu"], r["crs"])
  r
}
say("  n = %d of %d screened in (%.0f %% type IIb)", nrow(vs), nrow(vp),
    100 * mean(vs$typeIIb))
A_pbo <- arm("placebo + AH",       ah_mg = 10)
A_ah4 <- arm("AH 4x updosing",     ah_mg = 40)
A_150 <- arm("omalizumab 150 mg",  ah_mg = 10, oma_mg = 150)
A_300 <- arm("omalizumab 300 mg",  ah_mg = 10, oma_mg = 300)
A_rem <- arm("remibrutinib 25 BID", ah_mg = 10, rem_mg = 25)
A_dup <- arm("dupilumab 300 q2w",  ah_mg = 10, dup_mg = 300)
A_csa <- arm("ciclosporin",        ah_mg = 10, csa_mg = 150)
say("")

## ---- 5. checks against the published trials -------------------
say("---- Checks against the published trials -----------------------")
chk <- function(lbl, ok, fmt, ...) say("  %-46s %s  (%s)", lbl,
                                       if (ok) "PASS" else "FAIL", sprintf(fmt, ...))

chk("baseline severity 29.4-31.1 (PEARL)",
    A_pbo["base"] >= 29.4 && A_pbo["base"] <= 31.1, "%.1f", A_pbo["base"])
chk("untreated baseline is a steady state",
    max(drift) < 1e-6, "max drift %.1e", max(drift))
chk("placebo UAS7<=6 ~11.3 % (ASTERIA I)",
    abs(A_pbo["wcu"] - 11.3) < 5, "%.1f %%", A_pbo["wcu"])
chk("placebo UAS7=0 ~8.8 % (ASTERIA I)",
    abs(A_pbo["crs"] - 8.8) < 4, "%.1f %%", A_pbo["crs"])
chk("omalizumab 300 UAS7<=6 ~51.9 % (ASTERIA I)",
    abs(A_300["wcu"] - 51.9) < 7, "%.1f %%", A_300["wcu"])
chk("omalizumab 300 UAS7=0 ~35.8 % (ASTERIA I)",
    abs(A_300["crs"] - 35.8) < 7, "%.1f %%", A_300["crs"])
chk("omalizumab 150 is worse than 300 (ASTERIA II)",
    A_150["d12"] > A_300["d12"], "dUAS7 %.1f vs %.1f", A_150["d12"], A_300["d12"])
chk("omalizumab 150 beats placebo (ASTERIA II)",
    A_150["d12"] < A_pbo["d12"] - 2, "dUAS7 %.1f vs %.1f", A_150["d12"], A_pbo["d12"])
chk("remibrutinib dUAS7 ~-19.7 (REMIX-1/2)",
    abs(A_rem["d12"] + 19.7) < 4, "%.1f", A_rem["d12"])
chk("remibrutinib UAS7<=6 ~48.3 % (REMIX-1/2)",
    abs(A_rem["wcu"] - 48.3) < 7, "%.1f %%", A_rem["wcu"])
chk("remibrutinib UAS7=0 ~29.5 % (REMIX-1/2)",
    abs(A_rem["crs"] - 29.5) < 7, "%.1f %%", A_rem["crs"])
chk("dupilumab beats placebo by ~8.5 (CUPID A)",
    abs((A_dup["d12"] - A_pbo["d12"]) + 8.5) < 3, "%.1f",
    A_dup["d12"] - A_pbo["d12"])
chk("AH updosing beats standard dose (EAACI)",
    A_ah4["d12"] < A_pbo["d12"] - 1, "dUAS7 %.1f vs %.1f", A_ah4["d12"], A_pbo["d12"])
chk("ciclosporin beats placebo",
    A_csa["d12"] < A_pbo["d12"] - 2, "dUAS7 %.1f vs %.1f", A_csa["d12"], A_pbo["d12"])

## free IgE and receptor behaviour
chk("free IgE suppressed >90 % on omalizumab 300",
    at(o300, 12)$IgE_sup > 90, "%.1f %%", at(o300, 12)$IgE_sup)
chk("FceRI falls on omalizumab, slower than free IgE",
    at(o300, 1)$IgE_sup > 80 && at(o300, 1)$FceRI > at(o300, 8)$FceRI,
    "IgE wk1 %.0f %%, FceRI wk1 %.2f -> wk8 %.2f",
    at(o300, 1)$IgE_sup, at(o300, 1)$FceRI, at(o300, 8)$FceRI)
chk("relapse after stopping omalizumab at wk24",
    at(ostp, 52)$UAS7 > at(ostp, 24)$UAS7 + 5, "UAS7 %.0f -> %.0f",
    at(ostp, 24)$UAS7, at(ostp, 52)$UAS7)
## REMIX-1/2 report separation from placebo at week 1; that, not a
## head-to-head onset race with omalizumab, is the published claim.
chk("remibrutinib separates from placebo by week 1",
    at(rem, 1)$UAS7 < at(pbo, 1)$UAS7 - 3, "wk1 UAS7 %.0f vs %.0f",
    at(rem, 1)$UAS7, at(pbo, 1)$UAS7)
chk("covalent BTK block outlasts the plasma drug",
    at(rm2, 2)$BTKa < 0.4 && max(rm2$CONC_REM) < 0.1,
    "BTK %.2f at Cmax %.3f mg/L", at(rm2, 2)$BTKa, max(rm2$CONC_REM))
chk("basopenia at baseline, resolving on treatment",
    base$Baso < 0.85 * 40 && at(o300, 12)$Baso > base$Baso,
    "%.1f -> %.1f /uL", base$Baso, at(o300, 12)$Baso)
chk("antihistamine does not stop degranulation",
    abs(at(pbo, 4)$Hskin - at(none, 4)$Hskin) / at(none, 4)$Hskin < 0.02,
    "skin histamine %.2f vs %.2f nM", at(pbo, 4)$Hskin, at(none, 4)$Hskin)
chk("type IIb responds to omalizumab less than type I",
    at(sim(weeks = 12, ah_mg = 10, oma_mg = 300,
           par = list(typeIIb = 1, IgE0 = 0.7)), 12)$UAS7 >
    at(sim(weeks = 12, ah_mg = 10, oma_mg = 300,
           par = list(typeIIb = 0, IgE0 = 0.7)), 12)$UAS7,
    "UAS7 %.0f vs %.0f",
    at(sim(weeks = 12, ah_mg = 10, oma_mg = 300,
           par = list(typeIIb = 1, IgE0 = 0.7)), 12)$UAS7,
    at(sim(weeks = 12, ah_mg = 10, oma_mg = 300,
           par = list(typeIIb = 0, IgE0 = 0.7)), 12)$UAS7)
chk("high baseline IgE needs the 300 mg dose",
    at(sim(weeks = 12, ah_mg = 10, oma_mg = 150, par = list(IgE0 = 8)), 12)$UAS7 >
    at(sim(weeks = 12, ah_mg = 10, oma_mg = 300, par = list(IgE0 = 8)), 12)$UAS7 + 3,
    "UAS7 %.0f (150 mg) vs %.0f (300 mg)",
    at(sim(weeks = 12, ah_mg = 10, oma_mg = 150, par = list(IgE0 = 8)), 12)$UAS7,
    at(sim(weeks = 12, ah_mg = 10, oma_mg = 300, par = list(IgE0 = 8)), 12)$UAS7)
dose <- sapply(c(0, 75, 150, 300), function(m)
  at(sim(weeks = 12, ah_mg = 10, oma_mg = m), 12)$UAS7)
chk("omalizumab dose-response is monotone",
    all(diff(dose) <= 0), "%s", paste(round(dose), collapse = " >= "))
chk("UAS7 stays inside its 0-42 range everywhere",
    min(results$UAS7) >= 0 && max(results$UAS7) <= 42,
    "%.0f to %.0f", min(results$UAS7), max(results$UAS7))
chk("no NaN anywhere in any scenario",
    !any(is.na(results)), "%d rows", nrow(results))
close(out)

## ---- figure ---------------------------------------------------
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  long <- results %>%
    select(week, scenario, UAS7, IgE_IU, FceRI, Hskin, BTKa, Baso) %>%
    pivot_longer(-c(week, scenario)) %>%
    mutate(name = recode(name,
      UAS7 = "UAS7", IgE_IU = "Free IgE (IU/mL)", FceRI = "FceRI (rel.)",
      Hskin = "Skin histamine (nM)", BTKa = "Active BTK (fraction)",
      Baso = "Blood basophils (/uL)"))
  p <- ggplot(long, aes(week, value, colour = scenario)) +
    geom_line(linewidth = 0.8) +
    facet_wrap(~name, scales = "free_y") +
    labs(title = "CSU QSP model v2 - treatment scenarios",
         x = "Week", y = NULL, colour = NULL) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom") +
    guides(colour = guide_legend(nrow = 3))
  ggsave("csu_scenarios.png", p, width = 11, height = 7.5, dpi = 150)
  message("wrote csu_scenarios.png")
}
message("wrote csu_reference_output.txt")
