## =============================================================================
##  blca_shiny_test.R — server-side smoke test of blca_shiny_app.R
##
##  Renders every output of the dashboard with shiny::testServer under several
##  input sets (both virtual-trial buttons pressed) and counts the renders that
##  complete without error. Run from the repository root or bladder-cancer/third_build/:
##    LANG=C.UTF-8 Rscript bladder-cancer/third_build/blca_shiny_test.R
##  Optional: BLCA_TEST_N=<patients per trial arm> (default 40, to stay quick).
## =============================================================================

suppressPackageStartupMessages(library(shiny))
app_dir <- Sys.getenv("BLCA_APP_DIR", "")
if (!nzchar(app_dir))
  app_dir <- if (file.exists("blca_shiny_app.R")) "." else "bladder-cancer/third_build"
app_dir <- normalizePath(app_dir)
Sys.setenv(BLCA_APP_DIR = app_dir)
owd <- setwd(app_dir)
app <- source("blca_shiny_app.R", local = globalenv())$value
setwd(owd)

n_trial <- as.integer(Sys.getenv("BLCA_TEST_N", "40"))
outputs <- c("profile_table", "profile_plot", "profile_text", "pk_plot", "ro_plot", "pk_table",
             "pd_kpi", "sld_plot", "immune_plot", "trial_table", "waterfall_plot", "trial_km_plot",
             "scen_table", "scen_km_plot", "bio_plot", "bio_table", "bcg_rfs_plot", "bcg_table",
             "bcg_immune_plot", "about_table")

defaults <- list(
  setting = "1L", regimen = "gc", days = 365, pk_days = 42,
  sld0 = 65, kg = 0.010, fr0 = 0.08, imm = 1, pdl1b = 1, fgfr = "0", nec = 1,
  sch = 1, frail = 1, sneu = 1, gfr = 75, wt = 75, bsa = 1.9,
  trial_n = n_trial, trial_h = 36, trial_fgfr = "mixed", trial_seed = 1,
  scen_regs = c("platinum_q21", "pembro", "ev_pembro"), scen_ref = "platinum_q21",
  scen_n = n_trial, scen_h = 36, scen_seed = 7,
  bcg_pc = 0.16, bcg_years = 10, bcg_course = "maintenance")

input_sets <- list(
  "1L GC, typical patient" = list(),
  "FGFR+ 2L on erdafitinib" = list(setting = "2L", regimen = "erda", fgfr = "1", imm = 0.6,
                                   fr0 = 0.3, trial_fgfr = "pos", days = 540,
                                   scen_regs = c("erda", "docetaxel", "pembro"), scen_ref = "docetaxel"),
  "2L on pembrolizumab" = list(setting = "2L", regimen = "pembro", fr0 = 0.3, frail = 1.2,
                               pdl1b = 2, scen_regs = c("pembro", "atezo", "docetaxel", "ev"),
                               scen_ref = "docetaxel", bcg_course = "induction"),
  "Extreme (huge, fast, cold, frail, low GFR)" = list(
    setting = "1L_inel", regimen = "platinum_q21", days = 1095, pk_days = 180, sld0 = 250,
    kg = 0.05, fr0 = 0.9, imm = 0.05, pdl1b = 5, nec = 0.1, sch = 0.1, frail = 4, sneu = 3,
    gfr = 15, wt = 35, bsa = 1.2, trial_h = 12, trial_fgfr = "neg", scen_h = 12,
    scen_regs = c("none", "gcarbo", "avelumab", "ev_pembro"), scen_ref = "none",
    bcg_pc = 1, bcg_years = 2, bcg_course = "none"),
  "Extreme (tiny, slow, hot, robust) on EV + pembro" = list(
    setting = "3L", regimen = "ev_pembro", days = 28, pk_days = 7, sld0 = 15, kg = 0.001,
    fr0 = 0, imm = 3, pdl1b = 0.1, nec = 3, sch = 3, frail = 0.3, gfr = 140, wt = 150,
    bsa = 2.6, trial_h = 60, scen_regs = character(0), scen_ref = "ev_pembro", bcg_pc = 0.05))

total_ok <- 0; total <- 0
for (nm in names(input_sets)) {
  inp <- modifyList(defaults, input_sets[[nm]])
  errs <- character(0); ok <- 0
  t0 <- Sys.time()
  testServer(app, {
    do.call(session$setInputs, inp)
    session$setInputs(run_trial = 1, run_scen = 1)
    for (o in outputs) {
      r <- tryCatch({ v <- output[[o]]; if (is.null(v)) stop("NULL output"); TRUE },
                    error = function(e) { errs <<- c(errs, sprintf("%s: %s", o, conditionMessage(e))); FALSE })
      ok <<- ok + r
    }
  })
  cat(sprintf("[%s] %d/%d renders  (%.1f s)\n", nm, ok, length(outputs),
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  if (length(errs)) cat(paste0("   ERROR ", errs, "\n"), sep = "")
  total_ok <- total_ok + ok; total <- total + length(outputs)
}
cat(sprintf("TOTAL %d/%d renders without error\n", total_ok, total))
if (total_ok < total) quit(status = 1)
