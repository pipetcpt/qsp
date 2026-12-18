## =====================================================================
##  emc_scenarios.R
##  Endometrial Carcinoma QSP — executable therapeutic scenarios
##  2026-12-18 · Claude Code · claude-opus-5-5
## ---------------------------------------------------------------------
##  emc_mrgsolve_model.R is an mrgsolve MODEL SPECIFICATION file, read
##  with mread().  In v1 its scenario helpers existed only as `##`
##  comments at the bottom of that file: nothing in the repository could
##  actually run a regimen, and the commented helpers silently left
##  MOLCLASS at the function default, so the "carboplatin-paclitaxel
##  reference doublet" arm was an MMRd arm while the arms it was meant to
##  be compared with were NSMP arms.  This file replaces them with real,
##  callable functions in which every scenario states its own molecular
##  class.
##
##  Chemotherapy is given as INFUSIONS (carboplatin 30 min, paclitaxel
##  3 h), not as instantaneous boluses.
##
##  Usage:
##     source("emc_scenarios.R")
##     d  <- EMC_simulate_scenarios()          # all 10, typical patient
##     p  <- EMC_population("3. Dostarlimab + chemo, dMMR (RUBY)", n = 400)
##     sw <- EMC_tmb_sweep()
## =====================================================================
suppressPackageStartupMessages({
  library(mrgsolve); library(dplyr)
})

## Population variances for the five etas declared in the model's $OMEGA
## block. They live here, not in the model file, because mrgsolve draws etas
## for every simulation including a single-subject one: a non-zero $OMEGA in
## the model would make the deterministic "typical patient" a random draw.
EMC_OMEGA <- c(ETA_GROW = 0.160, ETA_CHEMO = 0.230, ETA_IMM = 0.360,
               ETA_ENDO = 0.300, ETA_BURD = 0.090)

EMC_model <- function(path = "emc_mrgsolve_model.R") {
  if (!exists(".EMC_MOD_SC", envir = .GlobalEnv))
    assign(".EMC_MOD_SC", mread(path), envir = .GlobalEnv)
  .GlobalEnv$.EMC_MOD_SC
}

## ---------- dosing building blocks ----------
## Infusion durations: carboplatin 30 min, paclitaxel 3 h (0.125 day).
ev_chemo <- function(cycles = 6, carb_mg = 625, ptx_mg = 300) {
  ev(amt = carb_mg, cmt = "CARB_C", ii = 21, addl = cycles - 1,
     rate = carb_mg / (0.5 / 24)) +
  ev(amt = ptx_mg,  cmt = "PTX_C",  ii = 21, addl = cycles - 1,
     rate = ptx_mg / 0.125)
}
ev_dostarlimab <- function(end_d = 730)
  ev(amt = 500, cmt = "IO_C", ii = 21, addl = 3) +
  ev(amt = 1000, cmt = "IO_C", time = 84, ii = 42,
     addl = max(floor((end_d - 84) / 42), 0))
ev_pembro <- function(end_d = 730)
  ev(amt = 200, cmt = "IO_C", ii = 21, addl = max(floor(end_d / 21) - 1, 0))
ev_lenva  <- function(end_d = 730, dose = 20)
  ev(amt = dose, cmt = "LEN_G", ii = 1, addl = max(end_d - 1, 0))
ev_megace <- function(end_d = 540, dose = 160)
  ev(amt = dose, cmt = "PRG_G", ii = 1, addl = max(end_d - 1, 0))
ev_ius    <- function(end_d = 360)                 # 52 mg IUS ~ 20 ug/day
  ev(amt = 0.020, cmt = "PRG_G", ii = 1, addl = max(end_d - 1, 0))
ev_letro  <- function(end_d = 540)
  ev(amt = 2.5, cmt = "LTZ_G", ii = 1, addl = max(end_d - 1, 0))
ev_evero  <- function(end_d = 540)
  ev(amt = 10, cmt = "EVE_G", ii = 1, addl = max(end_d - 1, 0))
ev_none   <- ev(amt = 0, cmt = "CARB_C", time = 0)

## ---------- the scenario set ----------
## Class codes: 1 = POLEmut, 2 = MMRd/MSI-H, 3 = NSMP, 4 = p53abn.
## EVERY scenario fixes its own MOLCLASS: these arms are meant to be
## plotted against each other.
EMC_scenarios <- function(end_d = 730) list(
  "1. Untreated natural history (NSMP)" =
    list(ev = ev_none, p = list(MOLCLASS = 3), end = end_d),
  "2. Carboplatin-paclitaxel x6, NSMP (GOG-0209)" =
    list(ev = ev_chemo(6), p = list(MOLCLASS = 3), end = end_d),
  "3. Dostarlimab + chemo, dMMR (RUBY)" =
    list(ev = ev_chemo(6) + ev_dostarlimab(end_d), p = list(MOLCLASS = 2), end = end_d),
  "4. Dostarlimab + chemo, pMMR/NSMP (RUBY pMMR subgroup)" =
    list(ev = ev_chemo(6) + ev_dostarlimab(end_d), p = list(MOLCLASS = 3), end = end_d),
  "5. Pembrolizumab + chemo, pMMR (NRG-GY018)" =
    list(ev = ev_chemo(6) + ev_pembro(end_d), p = list(MOLCLASS = 3), end = end_d),
  "6. Pembrolizumab + lenvatinib, pMMR (KEYNOTE-775)" =
    list(ev = ev_pembro(end_d) + ev_lenva(end_d), p = list(MOLCLASS = 3), end = end_d),
  "7. Dostarlimab monotherapy, dMMR (GARNET)" =
    list(ev = ev_dostarlimab(end_d), p = list(MOLCLASS = 2), end = end_d),
  "8. Fertility-sparing LNG-IUS, grade 1 ER+/PR+ (feMMe)" =
    list(ev = ev_ius(360),
         p = list(MOLCLASS = 3, GRADE = 1, TUM0 = 12, POSTMENO = 0,
                  LOCAL_IUS = 1, ERPR_POS = 1), end = min(end_d, 540)),
  "9. Letrozole + everolimus, ER+ (Slomovitz 2015)" =
    list(ev = ev_letro(540) + ev_evero(540),
         p = list(MOLCLASS = 3, ERPR_POS = 1), end = min(end_d, 540)),
  "10. Megestrol + tamoxifen alternation (GOG-153)" =
    list(ev = ev_megace(540),
         p = list(MOLCLASS = 3, ERPR_POS = 1, TAM_PULSE = 1), end = min(end_d, 540)),
  "11. Adjuvant p53abn, chemotherapy vs observation (PORTEC-3)" =
    list(ev = ev_chemo(6), p = list(MOLCLASS = 4, TUM0 = 8), end = max(end_d, 1095)),
  "12. Trastuzumab + chemo, HER2-amplified serous (Fader 2018)" =
    list(ev = ev_chemo(6),
         p = list(MOLCLASS = 4, HER2_AMP = 1, HER2_TX = 1), end = end_d)
)

EMC_simulate_scenarios <- function(end_d = 730, mod = EMC_model()) {
  sc <- EMC_scenarios(end_d)
  bind_rows(lapply(names(sc), function(lab) {
    s <- sc[[lab]]
    m <- if (length(s$p)) do.call(param, c(list(mod), s$p)) else mod
    mrgsim_df(m, events = s$ev, end = s$end, delta = 1) %>% mutate(scenario = lab)
  }))
}

## ---------- response / endpoint summaries ----------
## Best change and a trial-like RECIST PFS: assessed every `scan` days,
## progression = >=20% AND >=5 mm above the nadir of the assessments.
EMC_response <- function(d, scan = 42) {
  d %>% group_by(scenario) %>% group_modify(function(x, ...) {
    t <- seq(0, max(x$time), by = scan)
    y <- x$Tumor_total_mm[match(t, x$time)]
    n <- cummin(y); k <- which(y >= 1.2 * n & y >= n + 5)
    tibble(
      baseline_mm   = x$Tumor_total_mm[1],
      nadir_mm      = min(x$Tumor_total_mm),
      best_change   = 100 * (min(x$Tumor_total_mm) / x$Tumor_total_mm[1] - 1),
      pfs_days      = if (length(k)) t[k[1]] else NA_real_,
      anc_nadir     = min(x$ANC_10e9L),
      sbp_max       = max(x$SBP_mmHg),
      surv_at_end   = tail(x$Survival_fraction, 1))
  }) %>% ungroup()
}

## ---------- virtual population ----------
## The $OMEGA block gives five log-normal etas (growth, chemosensitivity,
## immune competence, endocrine apoptosis, baseline burden). ORR is a
## POPULATION quantity, so this is what the trial ORR anchors are
## compared against; mrgsim() without idata draws no etas and returns the
## deterministic typical patient.
EMC_population <- function(scenario, n = 400, end_d = 730, seed = 20261218,
                           mod = EMC_model(), p_extra = list()) {
  sc <- EMC_scenarios(end_d)
  stopifnot(scenario %in% names(sc))
  s <- sc[[scenario]]
  set.seed(seed)
  pp <- modifyList(s$p, p_extra)
  m  <- omat(if (length(pp)) do.call(param, c(list(mod), pp)) else mod,
             dmat(EMC_OMEGA))
  d <- mrgsim_df(m, events = s$ev, idata = data.frame(ID = seq_len(n)),
                 end = s$end, delta = 7)
  d %>% group_by(ID) %>%
    summarise(best_change = 100 * (min(Tumor_total_mm) / first(Tumor_total_mm) - 1),
              .groups = "drop")
}
EMC_orr <- function(pop, cut = -30) 100 * mean(pop$best_change <= cut)

## ---------- the continuous-TMB sweep (the model's central claim) ----------
## Holds the drug fixed and moves only the mutational burden: the
## dMMR/pMMR dichotomy appears as a steep but perfectly smooth stretch of
## one curve, not as a biological edge.
EMC_tmb_sweep <- function(tmb_grid = c(1, 2, 3, 5, 8, 13, 20, 30, 50, 100, 200),
                          end_d = 365, mod = EMC_model()) {
  bind_rows(lapply(tmb_grid, function(tt) {
    mrgsim_df(param(mod, TMB_OVR = tt, MOLCLASS = 3),
              events = ev_dostarlimab(end_d) + ev_chemo(6),
              end = end_d, delta = 5) %>% mutate(TMB = tt)
  }))
}

if (sys.nframe() == 0L) {
  d <- EMC_simulate_scenarios()
  print(as.data.frame(EMC_response(d)), digits = 3)
}
