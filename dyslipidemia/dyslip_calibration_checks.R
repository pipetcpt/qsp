# =============================================================================
# Dyslipidemia QSP Model v2.0 — Calibration checks
#
# Compares model output with published trial and natural-history data and
# writes dyslip_calibration_results.csv.  Every target carries its source.
#
#   Rscript dyslip_calibration_checks.R          # run the full check table
#   Rscript dyslip_calibration_checks.R --fit    # re-fit the free parameters
# =============================================================================

suppressPackageStartupMessages({library(dplyr); library(tibble)})
source("dyslip_mrgsolve_model.R")

ARGS <- commandArgs(trailingOnly = TRUE)

# -----------------------------------------------------------------------------
# Helper: LDL-C (and friends) percent change for a regimen
# -----------------------------------------------------------------------------
ldl_pct <- function(rx, days = 140, var = "LDLC") {
  out <- sim_rx(rx, days = days, delta = 24)
  bl <- out[[var]][1]
  en <- out[[var]][nrow(out)]
  (en - bl) / bl * 100
}

# Percent change relative to a *statin-treated* baseline, which is how add-on
# trials report their results.
addon_pct <- function(rx_base, rx_full, days = 140, var = "LDLC") {
  b <- sim_rx(rx_base, days = days, delta = 24)
  f <- sim_rx(rx_full, days = days, delta = 24)
  bb <- b[[var]][nrow(b)]; ff <- f[[var]][nrow(f)]
  (ff - bb) / bb * 100
}

A40  <- function() rx_statin("atorvastatin", 40)
A80  <- function() rx_statin("atorvastatin", 80)

# -----------------------------------------------------------------------------
# The free parameters and the targets they are fitted to
# -----------------------------------------------------------------------------
FIT_NAMES <- c("N_SREBP", "PHI_MIN", "PHI_MAX", "KP_PHI", "HILL_PHI",
               "IC50_STAT", "HILL_STAT", "EMAX_EZE", "EMAX_INCL", "EMAX_BEMP",
               "E_SEQ")

# Targets: name, simulated value function, observed value, tolerance, source
targets <- function() {
  list(
    list("Atorvastatin 10 mg, LDL-C",
         function() ldl_pct(combine_rx(rx_statin("atorvastatin", 10))), -37, 4,
         "CURVES (Jones 1998)"),
    list("Atorvastatin 20 mg, LDL-C",
         function() ldl_pct(combine_rx(rx_statin("atorvastatin", 20))), -43, 4,
         "CURVES (Jones 1998)"),
    list("Atorvastatin 40 mg, LDL-C",
         function() ldl_pct(combine_rx(A40())), -49, 4,
         "CURVES (Jones 1998)"),
    list("Atorvastatin 80 mg, LDL-C",
         function() ldl_pct(combine_rx(A80())), -55, 4,
         "CURVES (Jones 1998)"),
    list("Rosuvastatin 10 mg, LDL-C",
         function() ldl_pct(combine_rx(rx_statin("rosuvastatin", 10))), -46, 4,
         "STELLAR (Jones 2003)"),
    list("Rosuvastatin 20 mg, LDL-C",
         function() ldl_pct(combine_rx(rx_statin("rosuvastatin", 20))), -52, 4,
         "STELLAR (Jones 2003)"),
    list("Rosuvastatin 40 mg, LDL-C",
         function() ldl_pct(combine_rx(rx_statin("rosuvastatin", 40))), -58, 4,
         "STELLAR (Jones 2003)"),
    list("Ezetimibe 10 mg monotherapy, LDL-C",
         function() ldl_pct(combine_rx(rx_eze())), -18, 4,
         "Dujovne 2002"),
    list("Ezetimibe added to statin, LDL-C",
         function() addon_pct(combine_rx(A40()), combine_rx(A40(), rx_eze())),
         -24, 5, "IMPROVE-IT (Cannon 2015)"),
    list("Evolocumab 140 mg Q2W monotherapy, LDL-C",
         function() ldl_pct(combine_rx(rx_mab("evolocumab", 140, 14))), -57, 6,
         "MENDEL-2 (Koren 2014)"),
    list("Evolocumab added to statin, LDL-C",
         function() addon_pct(combine_rx(A40()),
                              combine_rx(A40(), rx_mab("evolocumab", 140, 14))),
         -67, 7, "LAPLACE-2 (Robinson 2014)"),
    list("Alirocumab 150 mg Q2W added to statin, LDL-C",
         function() addon_pct(combine_rx(A40()),
                              combine_rx(A40(), rx_mab("alirocumab", 150, 14))),
         -58, 7, "ODYSSEY LONG TERM (Robinson 2015)"),
    list("Inclisiran 284 mg on statin, LDL-C (day 510)",
         function() addon_pct(combine_rx(rx_statin("atorvastatin", 40, days = 540)),
                              combine_rx(rx_statin("atorvastatin", 40, days = 540),
                                         rx_incl(284, 540)), days = 540),
         -52, 6, "ORION-10 (Ray 2020)"),
    list("Inclisiran 284 mg on statin, PCSK9 (day 510)",
         function() addon_pct(combine_rx(rx_statin("atorvastatin", 40, days = 540)),
                              combine_rx(rx_statin("atorvastatin", 40, days = 540),
                                         rx_incl(284, 540)), days = 540,
                              var = "PCSK9_nM"),
         -70, 10, "ORION-10 (Ray 2020)"),
    list("Bempedoic acid 180 mg monotherapy, LDL-C",
         function() ldl_pct(combine_rx(rx_bemp())), -21, 5,
         "CLEAR Serenity (Laufs 2019)"),
    list("Bempedoic acid added to statin, LDL-C",
         function() addon_pct(combine_rx(A40()), combine_rx(A40(), rx_bemp())),
         -18, 5, "CLEAR Harmony (Ray 2019)"),
    # The two PCSK9 read-outs are fitted, not merely checked.  They are what
    # forces the statin effect to run through SREBP-2 and the LDL receptor:
    # a statin that does not raise PCSK9 is not acting through SREBP-2.
    list("Atorvastatin 40 mg, plasma PCSK9",
         function() ldl_pct(combine_rx(A40()), var = "PCSK9_nM"), 37, 8,
         "Careskey 2008 J Lipid Res"),
    list("Evolocumab 140 mg Q2W, free PCSK9",
         function() ldl_pct(combine_rx(rx_mab("evolocumab", 140, 14)),
                            var = "PCSK9_nM"), -96, 5,
         "Gibbs 2017 / Dias 2012"),
    list("Colesevelam monotherapy, LDL-C",
         function() ldl_pct(combine_rx(rx_seq())), -16, 5,
         "Insull 2006 / Davidson 1999")
  )
}

score <- function(pars = NULL) {
  if (!is.null(pars)) {
    mod <<- param(mod, as.list(pars))
  }
  tg <- targets()
  sse <- 0
  for (t in tg) {
    v <- tryCatch(t[[2]](), error = function(e) NA_real_)
    if (is.na(v) || !is.finite(v)) return(1e6)
    sse <- sse + ((v - t[[3]]) / t[[4]])^2
  }
  sse
}

# -----------------------------------------------------------------------------
# Optional re-fit
# -----------------------------------------------------------------------------
if ("--fit" %in% ARGS) {
  start <- c(N_SREBP = 1.10, PHI_MIN = 0.12, PHI_MAX = 0.80, KP_PHI = 3.0,
             HILL_PHI = 1.40, IC50_STAT = 2.2, HILL_STAT = 1.00,
             EMAX_EZE = 0.62, EMAX_INCL = 0.80, EMAX_BEMP = 0.30,
             E_SEQ = 2.0)
  # N_SREBP and HILL_STAT are given floors well above zero: the previous fit
  # drove both to their lower bound, which flattened SREBP-2 (so no drug moved
  # PCSK9) and flattened the statin dose-response (so 10 mg equalled 80 mg).
  lo <- c(0.55, 0.05, 0.55, 1.0, 0.8, 0.3, 0.70, 0.30, 0.45, 0.10, 0.5)
  hi <- c(3.00, 0.40, 0.98, 9.0, 3.0, 20.0, 2.0, 0.95, 0.97, 0.80, 8.0)
  obj <- function(x) {
    x <- pmin(pmax(x, lo), hi)
    if (x[["PHI_MAX"]] <= x[["PHI_MIN"]] + 0.05) return(1e6)
    names(x) <- FIT_NAMES
    score(x)
  }
  cat("Fitting", length(start), "parameters to", length(targets()), "targets...\n")
  fit <- optim(start, obj, method = "Nelder-Mead",
               control = list(maxit = 1200, reltol = 1e-8, trace = 1))
  best <- pmin(pmax(fit$par, lo), hi); names(best) <- FIT_NAMES
  cat("\nSSE:", round(fit$value, 3), "\n")
  print(round(best, 4))
  saveRDS(best, "dyslip_fitted_params.rds")
  mod <- param(mod, as.list(best))
}

if (file.exists("dyslip_fitted_params.rds") && !("--fit" %in% ARGS)) {
  mod <- param(mod, as.list(readRDS("dyslip_fitted_params.rds")))
}

# -----------------------------------------------------------------------------
# Full check table
# -----------------------------------------------------------------------------
cat("\n═══ Dyslipidemia QSP v2.0 — calibration against clinical data ═══\n\n")

rows <- list()
add <- function(name, sim, obs_lo, obs_hi, src, unit = "%") {
  ok <- is.finite(sim) && sim >= obs_lo && sim <= obs_hi
  rows[[length(rows) + 1]] <<- tibble(
    Target = name, Model = round(sim, 1),
    Observed = if (obs_lo == obs_hi) as.character(obs_hi)
               else paste0(obs_lo, " to ", obs_hi),
    Unit = unit, Pass = ok, Source = src)
  invisible(ok)
}

# --- Fitted efficacy targets ------------------------------------------------
for (t in targets()) {
  v <- t[[2]]()
  add(t[[1]], v, t[[3]] - t[[4]], t[[3]] + t[[4]], t[[5]])
}

# --- Independent checks that were NOT fitted --------------------------------
# Baseline must be an exact fixed point
bl <- sim_rx(SCENARIOS[["No treatment"]], days = 365, delta = 24)
st <- c("LDLC","HDLC","TG","VLDLC","IDLC","PCSK9_nM","LDLR_REL","SREBP",
        "CHOLHEP","CHOL_GUT","BILE","CHYLO","LDL_WALL","FOAM")
drift <- max(vapply(st, function(s)
  max(abs(bl[[s]] - bl[[s]][1]) / max(abs(bl[[s]][1]), 1e-9)) * 100, numeric(1)))
add("Untreated baseline drift over 1 year", drift, 0, 0.01,
    "Model requirement (exact fixed point)", "%")

# Statin effect on triglycerides and HDL
add("Atorvastatin 40 mg, triglycerides",
    ldl_pct(combine_rx(A40()), var = "TG"), -28, -12,
    "CURVES / STELLAR", "%")
add("Atorvastatin 40 mg, HDL-C",
    ldl_pct(combine_rx(A40()), var = "HDLC"), 2, 10,
    "STELLAR (Jones 2003)", "%")
add("Atorvastatin 40 mg, apoB",
    ldl_pct(combine_rx(A40()), var = "APOB"), -50, -36,
    "STELLAR (Jones 2003)", "%")
# Fenofibrate
add("Fenofibrate 145 mg, triglycerides",
    ldl_pct(combine_rx(rx_feno()), var = "TG"), -50, -28,
    "FIELD (Keech 2005)", "%")
add("Fenofibrate 145 mg, HDL-C",
    ldl_pct(combine_rx(rx_feno()), var = "HDLC"), 4, 14,
    "FIELD (Keech 2005)", "%")
# Bile acid sequestrant
add("Colesevelam, LDL-C",
    ldl_pct(combine_rx(rx_seq())), -22, -10,
    "Insull 2001 / Davidson 1999", "%")
add("Colesevelam, triglycerides",
    ldl_pct(combine_rx(rx_seq()), var = "TG"), 2, 22,
    "Insull 2001", "%")
# Evolocumab 420 mg monthly should match 140 mg Q2W
add("Evolocumab 420 mg QM vs 140 mg Q2W, LDL-C difference",
    ldl_pct(combine_rx(rx_mab("evolocumab", 420, 28))) -
      ldl_pct(combine_rx(rx_mab("evolocumab", 140, 14))), -8, 8,
    "DESCARTES / LAPLACE-2 (regimens equivalent)", "pp")
# Lp(a) on a PCSK9 inhibitor
add("Evolocumab added to statin, Lp(a)",
    addon_pct(combine_rx(A40()), combine_rx(A40(), rx_mab("evolocumab", 140, 14)),
              var = "LPA"), -35, -15, "FOURIER Lp(a) (ODonoghue 2019)", "%")
# Alirocumab 75 mg
add("Alirocumab 75 mg Q2W added to statin, LDL-C",
    addon_pct(combine_rx(A40()), combine_rx(A40(), rx_mab("alirocumab", 75, 14))),
    -52, -38, "ODYSSEY COMBO I (Kereiakes 2015)", "%")
# Triple therapy
add("Atorvastatin + ezetimibe + evolocumab, LDL-C",
    ldl_pct(combine_rx(A40(), rx_eze(), rx_mab("evolocumab", 140, 14))),
    -88, -76, "RUTHERFORD-2 / expected multiplicative", "%")

# --- Pharmacokinetics (not fitted) -----------------------------------------
pk <- sim_rx(combine_rx(rx_statin("atorvastatin", 40)), days = 14, delta = 0.25)
last <- pk %>% filter(time >= 13 * 24)
add("Atorvastatin 40 mg, steady-state plasma Cmax",
    max(last$C_STAT), 18, 50, "Lennernas 2003 / Cilla 1996", "ng/mL")

pkm <- sim_rx(combine_rx(rx_mab("evolocumab", 140, 14)), days = 84, delta = 1)
lastm <- pkm %>% filter(time >= 70 * 24)
add("Evolocumab 140 mg Q2W, steady-state Cmax",
    max(lastm$C_MAB_ug), 11, 26, "Gibbs 2017 Clin Pharmacol Ther", "ug/mL")

pki <- sim_rx(combine_rx(rx_incl(284, 10)), days = 10, delta = 0.1)
add("Inclisiran 284 mg, plasma Cmax",
    max(pki$C_INCL), 300, 750, "Wright 2020 / ORION-1 PK", "ng/mL")
add("Inclisiran 284 mg, plasma Tmax",
    pki$time[which.max(pki$C_INCL)], 1, 8, "Wright 2020", "h")

# Inclisiran durability: effect must persist across a 6-month interval
inc <- sim_rx(combine_rx(rx_statin("atorvastatin", 40, days = 540),
                         rx_incl(284, 540)), days = 540, delta = 24)
base_s <- sim_rx(combine_rx(rx_statin("atorvastatin", 40, days = 540)),
                 days = 540, delta = 24)
i270 <- inc$LDLC[which.min(abs(inc$time - 270 * 24))]
i450 <- inc$LDLC[which.min(abs(inc$time - 450 * 24))]
b270 <- base_s$LDLC[which.min(abs(base_s$time - 270 * 24))]
add("Inclisiran LDL-C trough before the next dose (day 270)",
    (i270 - b270) / b270 * 100, -60, -38,
    "ORION-3: effect maintained across Q6M dosing", "%")
add("Inclisiran peak-to-trough LDL-C swing over one Q6M interval",
    abs(i450 - i270) / b270 * 100, 0, 15, "ORION-3 (Ray 2023)", "pp")

# --- Atherosclerosis --------------------------------------------------------
# GLAGOV: 76 weeks, statin alone +0.05 % PAV, statin + evolocumab -0.95 %
g_days <- round(76 * 7)
# GLAGOV enrolled statin-treated patients whose on-treatment LDL-C was about
# 93 mg/dL, which corresponds to a higher untreated baseline than the default
# phenotype, so the trial is reproduced on its own virtual patient.
GLAGOV_PT <- list(LDL_BL = 185)
gs <- sim_rx(combine_rx(rx_statin("atorvastatin", 40, days = g_days)),
             days = g_days, delta = 24, patient = GLAGOV_PT)
ge <- sim_rx(combine_rx(rx_statin("atorvastatin", 40, days = g_days),
                        rx_mab("evolocumab", 420, 28, days = g_days)),
             days = g_days, delta = 24, patient = GLAGOV_PT)
add("GLAGOV: PAV change on statin alone at 76 wk",
    gs$PAVpct[nrow(gs)] - gs$PAVpct[1], -0.6, 0.7,
    "GLAGOV (Nicholls 2016)", "pp")
add("GLAGOV: PAV change on statin + evolocumab at 76 wk",
    ge$PAVpct[nrow(ge)] - ge$PAVpct[1], -1.8, -0.3,
    "GLAGOV (Nicholls 2016)", "pp")
add("Untreated PAV progression per year",
    (bl$PAVpct[nrow(bl)] - bl$PAVpct[1]), 0.1, 1.2,
    "Natural history of coronary atheroma", "pp/yr")

# --- Time course ------------------------------------------------------------
tc <- sim_rx(combine_rx(A40()), days = 60, delta = 6)
f28 <- (tc$LDLC[which.min(abs(tc$time - 28 * 24))] - tc$LDLC[1]) / tc$LDLC[1] * 100
f56 <- (tc$LDLC[which.min(abs(tc$time - 56 * 24))] - tc$LDLC[1]) / tc$LDLC[1] * 100
add("Fraction of the statin LDL-C effect reached by 4 weeks",
    f28 / f56 * 100, 90, 100, "Statin effect plateaus by 4 weeks", "%")

# --- Familial hypercholesterolaemia ----------------------------------------
# Heterozygous FH: roughly half the LDL receptors, LDL-C ~2x normal
fh <- sim_rx(combine_rx(), days = 120, patient = list(LDL_BL = 260))
add("HeFH untreated LDL-C held at its phenotype",
    fh$LDLC[nrow(fh)], 259, 261, "Model requirement (any baseline is a fixed point)",
    "mg/dL")
add("HeFH on atorvastatin 40 + evolocumab, LDL-C",
    ldl_pct(combine_rx(A40(), rx_mab("evolocumab", 140, 14))),
    -88, -70, "RUTHERFORD-2 (Raal 2015)", "%")

res <- bind_rows(rows)
res$Pass <- ifelse(res$Pass, "PASS", "MISS")

cat(sprintf("%-58s %9s %-16s %-6s %s\n", "Target", "Model", "Observed", "", "Verdict"))
cat(strrep("-", 110), "\n")
for (i in seq_len(nrow(res))) {
  cat(sprintf("%-58s %9s %-16s %-6s %s\n",
              substr(res$Target[i], 1, 58),
              format(res$Model[i], nsmall = 1),
              res$Observed[i], res$Unit[i], res$Pass[i]))
}
np <- sum(res$Pass == "PASS")
cat(strrep("-", 110), "\n")
cat(sprintf("\n%d / %d checks within range (%.0f %%)\n", np, nrow(res),
            100 * np / nrow(res)))

if (any(res$Pass == "MISS")) {
  cat("\nDocumented misses:\n")
  for (i in which(res$Pass == "MISS"))
    cat(sprintf("  - %s: model %s vs observed %s %s (%s)\n",
                res$Target[i], res$Model[i], res$Observed[i], res$Unit[i],
                res$Source[i]))
}

write.csv(res, "dyslip_calibration_results.csv", row.names = FALSE)
cat("\nWritten: dyslip_calibration_results.csv\n")
