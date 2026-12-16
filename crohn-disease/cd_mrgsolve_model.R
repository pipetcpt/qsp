# =============================================================================
# Crohn's Disease (CD) — QSP model, simulation driver
#
# The model specification itself lives in cd_model_code.R, which this script,
# the Shiny app and the validation battery all source, so the three can never
# drift apart (in v1 they held three divergent, non-compiling copies).
#
# Usage:
#   Rscript cd_mrgsolve_model.R            # run every scenario, write figures
#   source("cd_mrgsolve_model.R")          # load mod / helpers interactively
#
# The equations, the compartment list and the design rules are documented at
# the top of cd_model_code.R.  Calibration provenance is in
# cd_validation_report.md; the check battery is cd_validation_check.R.
# =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
})
HAS_GG <- requireNamespace("ggplot2", quietly = TRUE)

here <- function(f) file.path(
  if (nzchar(Sys.getenv("CD_DIR"))) Sys.getenv("CD_DIR") else ".", f)

source(here("cd_model_code.R"))          # defines cd_code

mod <- mcode("cd_qsp", cd_code, quiet = TRUE)

# ---------------------------------------------------------------------------
# PATIENT CONSTRUCTION
#
# A patient is ONE parameter: AGL, the luminal antigenic drive.  Everything
# else -- mucosal inflammation, CRP, calprotectin, haemoglobin, CDAI -- is the
# steady state the network settles into at that drive.  No baseline is typed
# in by hand, so "no treatment" is flat because the model says so, not because
# the initial conditions assert it.
# ---------------------------------------------------------------------------
PD_STATES <- c("Barrier","TNF","P40","IL17","IL6","Th1","Th17","Treg",
               "Neut","MI","CRP","FC","Hgb","BMD")

SEED <- list(Barrier = 0.92, TNF = 12, P40 = 22, IL17 = 15, IL6 = 3,
             Th1 = 1, Th17 = 1, Treg = 1, Neut = 1, MI = 6,
             CRP = 1.5, FC = 45, Hgb = 14.5, BMD = 1)

#' Solve the untreated steady state at a given antigenic drive.
cd_baseline <- function(agl = 5.0, m = mod){
  o <- as.data.frame(mrgsim(m |> init(SEED), param = list(AGL = agl),
                            end = 8000, delta = 8000))
  o[nrow(o), ]
}

#' Build a model object seeded at that patient's own untreated steady state,
#' with the response/remission thresholds referenced to their own baseline.
cd_patient <- function(agl = 5.0, m = mod, ...){
  bl <- cd_baseline(agl, m)
  m |>
    init(as.list(bl[, PD_STATES])) |>
    param(AGL = agl, CDAI_base = bl$cdai, SES_base = bl$ses, ...)
}

# ---------------------------------------------------------------------------
# DOSING REGIMENS (labelled doses, 70 kg reference patient)
# ---------------------------------------------------------------------------
cd_regimens <- function(weeks = 52){
  W <- weeks * 7
  list(
    "No treatment" = ev(amt = 0, cmt = "IFX_C", time = 0),

    # Prednisone 40 mg/day with a 10-week taper (ACG/ECCO conventional therapy)
    "Prednisone taper" =
      ev(amt = c(rep(40, 28), rep(30, 14), rep(20, 14), rep(10, 14)),
         cmt = "PRED_D", time = 0:69),

    # Infliximab 5 mg/kg IV at weeks 0, 2, 6 then every 8 weeks (ACCENT I)
    "Infliximab" =
      ev(amt = 350, cmt = "IFX_C", time = c(0, 14, 42, seq(98, W, by = 56))),

    # Adalimumab 160/80 mg then 40 mg every other week (CLASSIC-I, CHARM)
    "Adalimumab" =
      ev(amt  = c(160, 80, rep(40, length(seq(28, W, by = 14)))),
         cmt  = "ADA_D",
         time = c(0, 14, seq(28, W, by = 14))),

    # Ustekinumab ~6 mg/kg IV induction then 90 mg SC q8w (UNITI, IM-UNITI)
    "Ustekinumab" =
      c(ev(amt = 390, cmt = "UST_C", time = 0),
        ev(amt = 90,  cmt = "UST_D", time = seq(56, W, by = 56))),

    # Vedolizumab 300 mg IV at weeks 0, 2, 6 then q8w (GEMINI 2)
    "Vedolizumab" =
      ev(amt = 300, cmt = "VDZ_C", time = c(0, 14, 42, seq(98, W, by = 56))),

    # Upadacitinib 45 mg/day x 12 weeks then 30 mg/day (U-EXCEL, U-ENDURE)
    "Upadacitinib" =
      c(ev(amt = 45, cmt = "UPA_D", ii = 1, addl = 83,     time = 0),
        ev(amt = 30, cmt = "UPA_D", ii = 1, addl = W - 85, time = 84)),

    # Azathioprine 2.5 mg/kg/day (SONIC monotherapy arm)
    "Azathioprine" = ev(amt = 175, cmt = "AZA_D", ii = 1, addl = W, time = 0),

    # Infliximab + azathioprine combination (SONIC combination arm)
    "Infliximab + AZA" =
      c(ev(amt = 350, cmt = "IFX_C", time = c(0, 14, 42, seq(98, W, by = 56))),
        ev(amt = 175, cmt = "AZA_D", ii = 1, addl = W, time = 0))
  )
}

#' Run one regimen on one patient.
cd_run <- function(regimen, agl = 5.0, weeks = 52, pbo = 0.2584, m = mod,
                   delta = 1, ...){
  p <- cd_patient(agl, m, ...) |> init(PBO = pbo)
  as.data.frame(mrgsim(p, events = regimen, end = weeks * 7, delta = delta,
                       obsonly = TRUE))
}

#' Run every regimen and return one long data frame.
cd_run_all <- function(agl = 5.0, weeks = 52, pbo = 0.2584, m = mod, ...){
  regs <- cd_regimens(weeks)
  bind_rows(lapply(names(regs), function(n)
    cd_run(regs[[n]], agl, weeks, pbo, m, ...) |> mutate(Scenario = n)))
}

# ---------------------------------------------------------------------------
# VIRTUAL POPULATION
#
# A deterministic patient yields one trajectory; a trial reports the fraction
# of patients crossing a threshold.  The two are only comparable through a
# population, so remission rates in the README and the report come from here.
# ---------------------------------------------------------------------------
cd_population <- function(n = 500, seed = 20261216, m = mod){
  set.seed(seed)
  agl <- pmin(pmax(rlnorm(n, log(5.0), 0.26), 2.6), 12.0)
  grid <- sort(unique(round(agl, 2)))
  bg   <- do.call(rbind, lapply(grid, function(a) cbind(AGL = a, cd_baseline(a, m))))
  idx  <- match(round(agl, 2), bg$AGL)

  p <- as.list(param(m))
  id <- data.frame(
    ID        = seq_len(n),
    AGL       = round(agl, 2),
    # Pharmacokinetic between-subject variability
    CL_IFX    = rlnorm(n, log(p$CL_IFX), 0.36),
    CL_ADA    = rlnorm(n, log(p$CL_ADA), 0.35),
    CL_UST    = rlnorm(n, log(p$CL_UST), 0.33),
    CL_VDZ    = rlnorm(n, log(p$CL_VDZ), 0.31),
    CL_UPA    = rlnorm(n, log(p$CL_UPA), 0.30),
    IMM       = rlnorm(n, log(1.0), 0.80),
    TPMT      = rlnorm(n, log(1.0), 0.30),
    # Target-engagement variability: how much of a given patient's disease
    # each mechanism can actually reach.  This is what separates primary
    # responders from primary non-responders, and it is why the model
    # produces a remission RATE rather than an all-or-nothing answer.
    Kd_IFX    = rlnorm(n, log(p$Kd_IFX), 0.62),
    Kd_ADA    = rlnorm(n, log(p$Kd_ADA), 0.62),
    Kd_UST    = rlnorm(n, log(p$Kd_UST), 0.60),
    Kd_VDZ    = rlnorm(n, log(p$Kd_VDZ), 0.58),
    aTGN_apop = rlnorm(n, log(p$aTGN_apop), 0.40),
    Emax_UPA  = pmin(0.97, rlnorm(n, log(p$Emax_UPA), 0.38))
  )
  for (v in PD_STATES) id[[paste0(v, "_0")]] <- bg[[v]][idx]
  id$CDAI_base <- bg$cdai[idx]
  id$SES_base  <- bg$ses[idx]
  # Placebo / regression-to-the-mean, widely dispersed across subjects
  id$PBO_0 <- pmin(0.95, 0.2584 * pmax(0, rnorm(n, 1, 0.95)))
  id
}

cd_run_pop <- function(regimen, idata = NULL, weeks = 52, m = mod, delta = 7){
  if (is.null(idata)) idata <- cd_population(m = m)
  as.data.frame(mrgsim(m, events = regimen, idata = idata,
                       end = weeks * 7, delta = delta, obsonly = TRUE))
}

#' Fraction of a population arm meeting an endpoint at a visit week.
cd_rate <- function(d, week, what = "remis"){
  x <- d[abs(d$time - week * 7) < 3.5, ]
  if (!nrow(x)) return(0)          # an enriched arm with no responders
  mean(x[[what]], na.rm = TRUE)
}


# Small helper so the script works with either patchwork or gridExtra.
gridExtra_or_patchwork <- function(plots){
  if (requireNamespace("patchwork", quietly = TRUE))
    Reduce(`+`, plots) + patchwork::plot_layout(ncol = 2, guides = "collect") &
      ggplot2::theme(legend.position = "bottom")
  else if (requireNamespace("gridExtra", quietly = TRUE))
    gridExtra::arrangeGrob(grobs = plots, ncol = 2)
  else plots[[1]]
}

#' Responder enrichment, as the maintenance trials did it.
#'
#' ACCENT I, CHARM, IM-UNITI, GEMINI 2 and U-ENDURE all re-randomised only the
#' patients who had responded to induction, so their maintenance rates are not
#' comparable to an unenriched arm.  Subsetting a continued-treatment arm on
#' the response flag at the enrichment visit is exactly equivalent.
cd_enrich <- function(d, week, drop = 70){
  flag <- if (drop >= 100) "resp100" else "resp70"
  v <- d[abs(d$time - week * 7) < 3.5, ]
  keep <- v$ID[v[[flag]] > 0.5]
  structure(d[d$ID %in% keep, ], n_enrolled = length(unique(d$ID)),
            n_kept = length(keep))
}

# ===========================================================================
# SCRIPT MODE
# ===========================================================================
if (identical(Sys.getenv("CD_SCRIPT"), "1")) {
  if (TRUE) {

    bl <- cd_baseline(5.0)
    cat("=== Reference patient (AGL = 5.0), untreated steady state ===\n")
    cat(sprintf("  CDAI %.0f   SES-CD %.1f   HBI %.1f\n", bl$cdai, bl$ses, bl$hbi))
    cat(sprintf("  MI %.1f   CRP %.1f mg/L   calprotectin %.0f mcg/g\n",
                bl$MI, bl$CRP, bl$FC))
    cat(sprintf("  Hgb %.2f g/dL   BMD %.3f   free TNF %.1f pg/mL\n\n",
                bl$Hgb, bl$BMD, bl$tnfFree))

    res <- cd_run_all(5.0, weeks = 52)

    cat("=== Week 52, single reference patient ===\n")
    w52 <- res |>
      filter(abs(time - 364) < 0.5) |>
      transmute(Scenario, CDAI = round(cdai), `SES-CD` = round(ses, 1),
                CRP = round(CRP, 1), FC = round(FC), Hgb = round(Hgb, 2),
                BMD = round(BMD, 3))
    print(as.data.frame(w52), row.names = FALSE)

    cat("\n=== Virtual population (N = 500): remission rate by week ===\n")
    pop  <- cd_population(500)
    regs <- cd_regimens(52)
    cat(sprintf("%-18s %7s %7s %7s %7s\n", "arm", "w8", "w12", "w26", "w52"))
    for (n in names(regs)) {
      d <- cd_run_pop(regs[[n]], pop, 52)
      cat(sprintf("%-18s %6.1f%% %6.1f%% %6.1f%% %6.1f%%\n", n,
                  100 * cd_rate(d, 8),  100 * cd_rate(d, 12),
                  100 * cd_rate(d, 26), 100 * cd_rate(d, 52)))
    }

    if (HAS_GG) {
      library(ggplot2)
      res$week <- res$time / 7
      pal <- c("No treatment" = "#757575", "Prednisone taper" = "#FB8C00",
               "Infliximab" = "#E53935", "Adalimumab" = "#8E24AA",
               "Ustekinumab" = "#1E88E5", "Vedolizumab" = "#00897B",
               "Upadacitinib" = "#F4511E", "Azathioprine" = "#43A047",
               "Infliximab + AZA" = "#3949AB")
      pv <- function(y, lab, ttl, hline = NA){
        p <- ggplot(res, aes(week, .data[[y]], colour = Scenario)) +
          geom_line(linewidth = 0.75) +
          scale_colour_manual(values = pal) +
          labs(x = "Week", y = lab, title = ttl) +
          theme_bw(base_size = 10) +
          theme(legend.position = "bottom", legend.title = element_blank())
        if (!is.na(hline))
          p <- p + geom_hline(yintercept = hline, linetype = "dashed",
                              colour = "grey40")
        p
      }
      figs <- list(pv("cdai", "CDAI", "Crohn's Disease Activity Index", 150),
                   pv("ses",  "SES-CD", "Endoscopic severity", 2),
                   pv("CRP",  "CRP (mg/L)", "C-reactive protein", 5),
                   pv("FC",   "Calprotectin (mcg/g)", "Faecal calprotectin", 250),
                   pv("tnfFree", "Free TNF-a (pg/mL)", "Free mucosal TNF-alpha"),
                   pv("Hgb",  "Hgb (g/dL)", "Haemoglobin"),
                   pv("BMD",  "BMD (fraction of peak)", "Bone mineral density"),
                   pv("Barrier", "Barrier integrity", "Epithelial barrier"))
      ggsave(here("cd_scenarios.png"),
             gridExtra_or_patchwork(figs), width = 13, height = 15, dpi = 150)
      cat("\nWrote cd_scenarios.png\n")
    }
  }
}
