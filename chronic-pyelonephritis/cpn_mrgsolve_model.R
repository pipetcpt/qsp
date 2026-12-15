###############################################################################
# Chronic Pyelonephritis / Reflux Nephropathy (CPN) — QSP analysis script (v2)
# 만성 신우신염 · 역류성 신병증 QSP 분석 스크립트
#
# The equations live in `cpn_model_code.R`, which this script and the Shiny app
# both source, so there is exactly one copy of the model in the repository.
#
# Run from this directory:   Rscript cpn_mrgsolve_model.R
# Prints the scenario table, the PK checks and the calibration checks, and
# writes cpn_scenarios.png when ggplot2 is available.
#
# v2 rebuild, 2026-12-15 validation.  See validation.md for what v1 got wrong.
###############################################################################

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
})

has_gg <- requireNamespace("ggplot2", quietly = TRUE)

source("cpn_model_code.R")

mod_full <- cpn_model()
# Every deterministic run uses zero_re(): with the $OMEGA block active mrgsim
# draws a fresh set of etas on each call, so the "same" patient came out with a
# different baseline GFR in every scenario and the structural checks below
# failed for a reason that had nothing to do with the equations.  The virtual
# population at the end deliberately uses the full model.
mod <- zero_re(mod_full)
message("Model compiled: ", length(init(mod)), " ODE compartments.")

# --------------------------------------------------------------------------- #
# Simulation helper
# --------------------------------------------------------------------------- #
run <- function(pars = list(), events = NULL, end = 8760, delta = 6) {
  m <- if (length(pars)) param(mod, pars) else mod
  out <- if (is.null(events)) mrgsim(m, end = end, delta = delta)
             else mrgsim(m, events = events, end = end, delta = delta)
  as.data.frame(out)
}
at <- function(d, t) d[which.min(abs(d$time - t)), ]

###############################################################################
# TREATMENT SCENARIOS
#
# The index patient is an adult presenting with acute pyelonephritis on a
# background of grade-3 vesicoureteric reflux: 1e6 CFU/g renal parenchyma,
# 1e6 CFU/mL bacteriuria, GFR 100 mL/min/1.73m2, no pre-existing scar.
###############################################################################
scenarios <- list(
  S1 = list(label = "S1 Untreated",
            desc  = "No antibiotic. Acute attack settles into chronic bacteriuria.",
            pars  = list(), ev = NULL, col = "#b2182b"),

  S2 = list(label = "S2 Ciprofloxacin 500 mg BID x 7 d",
            desc  = "Short course (Sandberg 2012 arm).",
            pars  = list(ON_CIP = 1), ev = ev_cipro(500, 7), col = "#2166ac"),

  S3 = list(label = "S3 Ciprofloxacin 500 mg BID x 14 d",
            desc  = "Standard course (Sandberg 2012 comparator).",
            pars  = list(ON_CIP = 1), ev = ev_cipro(500, 14), col = "#4393c3"),

  S4 = list(label = "S4 TMP-SMX 160/800 BID x 14 d, susceptible",
            desc  = "Talan 2000 comparator arm, susceptible strain.",
            pars  = list(ON_TMP = 1), ev = ev_tmp(160, 14), col = "#1b7837"),

  S5 = list(label = "S5 TMP-SMX 160/800 BID x 14 d, resistant (MIC x16)",
            desc  = "Talan 2000 resistant subgroup: clinical failure.",
            pars  = list(ON_TMP = 1, RES_TMP = 16), ev = ev_tmp(160, 14),
            col = "#762a83"),

  S6 = list(label = "S6 Ciprofloxacin 14 d, started on day 4",
            desc  = "Delayed therapy. Tests the scarring-versus-delay relation.",
            pars  = list(ON_CIP = 1), ev = ev_cipro(500, 14, start_day = 4),
            col = "#e08214"),

  S7 = list(label = "S7 Nitrofurantoin 100 mg QD x 14 d as treatment",
            desc  = "Negative control: no therapeutic renal tissue level.",
            pars  = list(ON_NIT = 1), ev = ev_nitro(100, 14, start_day = 0),
            col = "#8c510a"),

  S8 = list(label = "S8 Cipro 14 d, re-exposure every 60 d, NO prophylaxis",
            desc  = "Recurrent reflux nephropathy.",
            pars  = list(ON_CIP = 1),
            ev = c(ev_cipro(500, 14), ev_reinfect(seq(60, 720, by = 60), 1e2)),
            col = "#d6604d"),

  S9 = list(label = "S9 Cipro 14 d then nitrofurantoin 50 mg nocte prophylaxis",
            desc  = "Same re-exposure as S8, with continuous prophylaxis.",
            pars  = list(ON_CIP = 1, ON_NIT = 1),
            ev = c(ev_cipro(500, 14), ev_reinfect(seq(60, 720, by = 60), 1e2),
                   ev_nitro(50, 730, start_day = 14)),
            col = "#5aae61")
)

END <- 17520   # 2 years
res <- lapply(names(scenarios), function(k) {
  s <- scenarios[[k]]
  run(s$pars, s$ev, end = END) |> mutate(Scenario = s$label, Key = k)
})
all_res <- bind_rows(res)

summary_tbl <- lapply(names(scenarios), function(k) {
  s <- scenarios[[k]]; d <- res[[match(k, names(scenarios))]]
  data.frame(
    Scenario        = s$label,
    kidney_d7       = round(at(d, 168)$LOG10_KIDNEY, 2),
    kidney_d14      = round(at(d, 336)$LOG10_KIDNEY, 2),
    kidney_d30      = round(at(d, 720)$LOG10_KIDNEY, 2),
    kidney_d365     = round(at(d, 8760)$LOG10_KIDNEY, 2),
    cure_d30        = at(d, 720)$CURED == 1,
    days_infected   = round(sum(d$LOG10_KIDNEY > 5) * 6 / 24),
    febrile_episodes = sum(diff(as.integer(d$NEU > 4)) > 0),
    scar_pct_2y     = round(d$SCAR_PCT[nrow(d)], 2),
    GFR_2y          = round(d$GFR[nrow(d)], 1),
    SBP_2y          = round(d$SBP[nrow(d)], 1)
  )
}) |> bind_rows()

cat("\n=== Chronic pyelonephritis QSP v2 — 2-year scenario summary ===\n")
cat("    (bacterial burdens are log10 CFU/g renal parenchyma)\n\n")
print(summary_tbl, row.names = FALSE)

###############################################################################
# PHARMACOKINETIC CHECKS
###############################################################################
pk_free <- list(B0_KIDNEY = 0, B0_RES = 0, B0_URINE = 0)   # PK without PD feedback

cat("\n=== Pharmacokinetic checks at steady state ===\n")
o <- run(c(pk_free, list(ON_CIP = 1)), ev_cipro(500, 14), end = 336, delta = 0.25)
ss <- o[o$time >= 240, ]
a1 <- o$AUCCIP[o$time == 312]; a2 <- o$AUCCIP[o$time == 336]
cat(sprintf("Ciprofloxacin 500 mg PO BID\n"))
cat(sprintf("  Cmax (total plasma) %6.2f mg/L    [published 2.4-2.9]\n", max(ss$CIP_PLASMA)))
cat(sprintf("  Cmin (total plasma) %6.2f mg/L    [published 0.1-0.4]\n", min(ss$CIP_PLASMA)))
cat(sprintf("  renal interstitium  %6.2f mg/L    [4x free plasma by assumption]\n", max(ss$CIP_TISSUE)))
cat(sprintf("  urine (mean)        %6.0f mg/L    [published 100-400]\n", mean(ss$CIP_URINE)))
cat(sprintf("  on-therapy fAUC24/MIC %6.0f       [target >125]\n", (a2 - a1) / o$MIC_CIPi[1]))

o <- run(c(pk_free, list(ON_TMP = 1)), ev_tmp(160, 14), end = 336, delta = 0.25)
ss <- o[o$time >= 240, ]
cat(sprintf("\nTrimethoprim 160 mg PO BID (TMP-SMX 160/800)\n"))
cat(sprintf("  Cmax plasma         %6.2f mg/L    [published 1.5-2.0]\n", max(ss$TMP_PLASMA)))
cat(sprintf("  %%T>MIC              %6.1f %%\n", tail(o$PCT_TgtMIC, 1)))

o <- run(c(pk_free, list(ON_NIT = 1)), ev_nitro(100, 14), end = 336, delta = 0.25)
ss <- o[o$time >= 240, ]
cat(sprintf("\nNitrofurantoin 100 mg PO QD\n"))
cat(sprintf("  Cmax plasma         %6.2f mg/L    [published <1]\n", max(ss$NIT_PLASMA)))
cat(sprintf("  Cmax urine          %6.0f mg/L    [published 50-250]\n", max(ss$NIT_URINE)))

###############################################################################
# STRUCTURAL AND CALIBRATION CHECKS
#
# Each prints PASS/FAIL.  The first two are the structural defects that made
# v1 of this model meaningless; the rest are published clinical endpoints.
###############################################################################
chk <- function(name, ok, detail = "") {
  cat(sprintf("  [%s] %-56s %s\n", if (ok) "PASS" else "FAIL", name, detail))
  invisible(ok)
}
cat("\n=== Structural and calibration checks ===\n")

# 1. A sterile, never-infected kidney must be an exact fixed point.
d <- run(list(B0_KIDNEY = 0, B0_RES = 0, B0_URINE = 0), NULL, end = 43800, delta = 240)
e <- d[nrow(d), ]
chk("sterile kidney is an exact fixed point over 5 years",
    abs(e$GFR - 100) < 1e-3 && e$SCAR_PCT < 1e-6 && abs(e$NEU - 1) < 1e-6,
    sprintf("GFR %.4f, scar %.6f%%", e$GFR, e$SCAR_PCT))

# 2. Mass balance of the ciprofloxacin PK model with clearance switched off.
# A SINGLE 500 mg dose: ev_cipro(ndays = 1) would give two (addl = 1).
d <- run(c(pk_free, list(CL_CIP = 0)), ev(amt = 500, cmt = "CIP_gut"),
         end = 240, delta = 1)
# Drop the pre-dose record that mrgsolve emits at t = 0.
tot <- (d$CIP_gut + d$CIP_cen + d$CIP_per)[-1]
chk("ciprofloxacin mass balance holds with CL = 0",
    max(abs(tot - 500)) < 1e-6,
    sprintf("max drift %.3g mg of 500 mg", max(abs(tot - 500))))

# 3. Untreated acute pyelonephritis must NOT self-cure.
d <- res[[1]]
chk("untreated infection persists (does not self-sterilise)",
    at(d, 8760)$LOG10_KIDNEY > 4, sprintf("%.2f log10 CFU/g at 1 year", at(d, 8760)$LOG10_KIDNEY))

# 4. Sandberg 2012 Lancet: ciprofloxacin 7 d is non-inferior to 14 d.
chk("ciprofloxacin 7 d == 14 d (Sandberg 2012, Lancet)",
    at(res[[2]], 720)$CURED == 1 && at(res[[3]], 720)$CURED == 1,
    "both bacteriologically cured by day 30")

# 5. Talan 2000 JAMA: TMP-SMX needs the full 14 days, and fails if resistant.
d7 <- run(list(ON_TMP = 1), ev_tmp(160, 7), end = 8760)
chk("TMP-SMX requires 14 d; 7 d relapses (Talan 2000, JAMA)",
    at(d7, 2160)$LOG10_KIDNEY > 3 && at(res[[4]], 2160)$LOG10_KIDNEY < 3,
    sprintf("7 d %.2f vs 14 d %.2f log10 at day 90",
            at(d7, 2160)$LOG10_KIDNEY, at(res[[4]], 2160)$LOG10_KIDNEY))
chk("TMP-SMX fails against a resistant strain (Talan 2000)",
    at(res[[5]], 720)$CURED == 0, "not cured at day 30")

# 6. Nitrofurantoin reaches no therapeutic renal tissue level, so it must fail
#    as treatment for pyelonephritis while working as bladder prophylaxis.
chk("nitrofurantoin fails as pyelonephritis treatment",
    at(res[[7]], 720)$CURED == 0,
    sprintf("%.2f log10 CFU/g at day 30", at(res[[7]], 720)$LOG10_KIDNEY))
chk("nitrofurantoin prophylaxis prevents recurrence (S9 vs S8)",
    summary_tbl$days_infected[9] < summary_tbl$days_infected[8] / 4,
    sprintf("%d vs %d days infected over 2 years",
            summary_tbl$days_infected[9], summary_tbl$days_infected[8]))

# 7. Coulthard: delay to treatment increases renal scarring.
chk("delayed therapy scars more than prompt therapy (Coulthard 2014)",
    summary_tbl$scar_pct_2y[6] > 3 * summary_tbl$scar_pct_2y[3],
    sprintf("day-4 start %.2f%% vs day-0 start %.2f%%",
            summary_tbl$scar_pct_2y[6], summary_tbl$scar_pct_2y[3]))

# 8. Promptly treated pyelonephritis leaves only a focal scar and GFR recovers.
chk("promptly treated episode: focal scar, GFR recovers",
    summary_tbl$scar_pct_2y[3] < 2 && summary_tbl$GFR_2y[3] > 97,
    sprintf("scar %.2f%%, GFR %.1f", summary_tbl$scar_pct_2y[3], summary_tbl$GFR_2y[3]))

# 9. Untreated reflux nephropathy progresses slowly, over years, with
#    secondary hypertension -- not within weeks.
d <- run(list(), NULL, end = 43800, delta = 24)
chk("untreated reflux nephropathy progresses over years, not weeks",
    at(d, 8760)$GFR > 75 && d$GFR[nrow(d)] < 85 && d$SBP[nrow(d)] > 122,
    sprintf("GFR %.0f at 1 y -> %.0f at 5 y; SBP %.0f at 5 y",
            at(d, 8760)$GFR, d$GFR[nrow(d)], d$SBP[nrow(d)]))

###############################################################################
# VIRTUAL POPULATION
###############################################################################
cat("\n=== Virtual population (n = 400), ciprofloxacin 500 mg BID x 14 d ===\n")
set.seed(20261215)
N <- 400
# 15 % of community E. coli carry fluoroquinolone resistance in many regions.
idata <- data.frame(ID = 1:N,
                    RES_CIP = ifelse(runif(N) < 0.15, 10 ^ runif(N, 1, 2.3), 1),
                    VUR     = sample(0:4, N, replace = TRUE,
                                     prob = c(.45, .18, .15, .12, .10)))
vp <- as.data.frame(mrgsim(param(mod_full, ON_CIP = 1), events = ev_cipro(500, 14),
                           idata = idata, end = 2160, delta = 24, obsonly = TRUE))
last <- vp[vp$time == 2160, ]
cat(sprintf("  bacteriological cure at day 90 : %.1f %%  [trials report 96-97 %%]\n",
            100 * mean(last$CURED)))
cat(sprintf("  cure among susceptible strains : %.1f %%\n",
            100 * mean(last$CURED[idata$RES_CIP == 1])))
cat(sprintf("  cure among resistant strains   : %.1f %%\n",
            100 * mean(last$CURED[idata$RES_CIP > 1])))
cat(sprintf("  scarred parenchyma, median     : %.2f %% (IQR %.2f-%.2f)\n",
            median(last$SCAR_PCT), quantile(last$SCAR_PCT, .25),
            quantile(last$SCAR_PCT, .75)))
cat(sprintf("  proportion with >1 %% scarring  : %.1f %%  [Shaikh 2014: 15 %% of children scar]\n",
            100 * mean(last$SCAR_PCT > 1)))
cat(sprintf("  GFR at day 90, median          : %.1f mL/min/1.73m2\n", median(last$GFR)))

###############################################################################
# PLOTS
###############################################################################
if (has_gg) {
  library(ggplot2)
  cols <- setNames(vapply(scenarios, `[[`, "", "col"),
                   vapply(scenarios, `[[`, "", "label"))
  long <- all_res |>
    mutate(Day = time / 24) |>
    select(Day, Scenario, `Renal burden (log10 CFU/g)` = LOG10_KIDNEY,
           `Urine (log10 CFU/mL)` = LOG10_URINE,
           `Neutrophil infiltrate` = NEU,
           `Scarred parenchyma (%)` = SCAR_PCT,
           `GFR (mL/min/1.73m2)` = GFR,
           `Systolic BP (mmHg)` = SBP) |>
    pivot_longer(-c(Day, Scenario), names_to = "Variable", values_to = "Value")

  p <- ggplot(long, aes(Day, Value, colour = Scenario)) +
    geom_line(linewidth = 0.6) +
    facet_wrap(~Variable, scales = "free_y", ncol = 2) +
    scale_colour_manual(values = cols) +
    guides(colour = guide_legend(ncol = 1)) +
    labs(title = "Chronic pyelonephritis QSP model v2 — treatment scenarios",
         subtitle = "Adult presenting with acute pyelonephritis, grade-3 vesicoureteric reflux",
         x = "Time (days)", y = NULL, colour = NULL) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom", legend.text = element_text(size = 8),
          strip.background = element_rect(fill = "#eef3f8"),
          panel.grid.minor = element_blank())
  ggsave("cpn_scenarios.png", p, width = 11, height = 12, dpi = 150)
  message("Wrote cpn_scenarios.png")
} else {
  message("ggplot2 not installed; skipping plots.")
}
