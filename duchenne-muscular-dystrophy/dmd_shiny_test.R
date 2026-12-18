## ============================================================
## Headless test harness for dmd_shiny_app.R
##
## Forces every output of the Shiny app to render under several input
## states and reports any that error. Run:  Rscript dmd_shiny_test.R
## Exit status 0 if every forced render succeeds.
## ============================================================

suppressPackageStartupMessages({ library(shiny) })

app_dir <- dirname(sub("--file=", "",
  grep("--file=", commandArgs(FALSE), value = TRUE)[1]))
setwd(app_dir)

Sys.setenv(DMD_QUIET = "1")
env <- new.env()
suppressPackageStartupMessages(sys.source("dmd_shiny_app.R", envir = env))
srv <- get("server", envir = env)

## Output ids and the tab each belongs to.
OUTS <- c("kpi_loa", "kpi_swd", "kpi_fvc", "kpi_lvef", "kpi_dys", "kpi_fat",
          "kpi_ck", "kpi_bw", "regimen_txt", "p_muscle",
          "p_pk_gc", "p_pk_other", "t_pk",
          "p_dys", "p_memb", "p_infl", "p_fibfat", "p_sc",
          "p_endp", "t_endp", "p_cmp", "t_cmp", "model_txt", "t_cal")

STATES <- list(
  "default DMD + deflazacort" = list(
    genotype = 0.1, age_end = 25, gc_drug = "deflazacort", gc_dose = 0.9,
    gc_start = 5, gc_reg = "daily", aso_drug = "none", aso_start = 6,
    aav_on = FALSE, aav_age = 5, aav_dose = 1.33, giv_on = FALSE, idb_on = FALSE,
    cmp_var = "SWD"),
  "untreated, no drugs at all" = list(
    genotype = 0.1, age_end = 20, gc_drug = "none", gc_dose = 0,
    gc_start = 5, gc_reg = "daily", aso_drug = "none", aso_start = 6,
    aav_on = FALSE, aav_age = 5, aav_dose = 1.33, giv_on = FALSE, idb_on = FALSE,
    cmp_var = "SWD"),
  "every therapy at once" = list(
    genotype = 0.1, age_end = 25, gc_drug = "prednisone", gc_dose = 0.75,
    gc_start = 4, gc_reg = "intermittent", aso_drug = "viltolarsen", aso_start = 6,
    aav_on = TRUE, aav_age = 5, aav_dose = 2.0, giv_on = TRUE, idb_on = TRUE,
    cmp_var = "FVCpp"),
  "Becker-range genotype, vamorolone" = list(
    genotype = 25, age_end = 30, gc_drug = "vamorolone", gc_dose = 6,
    gc_start = 6, gc_reg = "daily", aso_drug = "eteplirsen", aso_start = 8,
    aav_on = FALSE, aav_age = 5, aav_dose = 1.33, giv_on = TRUE, idb_on = FALSE,
    cmp_var = "NSAA")
)

fails <- list(); n_ok <- 0L

for (nm in names(STATES)) {
  cat("\n---", nm, "---\n")
  st <- STATES[[nm]]
  testServer(srv, {
    do.call(session$setInputs, st)
    session$setInputs(run = 1, run_all = 1)
    for (o in OUTS) {
      r <- tryCatch({ invisible(output[[o]]); "ok" },
                    error = function(e) paste("ERROR:", conditionMessage(e)))
      if (identical(r, "ok")) {
        n_ok <<- n_ok + 1L
      } else {
        fails[[length(fails) + 1]] <<- sprintf("[%s] %s -> %s", nm, o, r)
        cat(sprintf("  %-14s %s\n", o, r))
      }
    }
    cat(sprintf("  %d outputs forced\n", length(OUTS)))
  })
}

cat("\n=====================================================\n")
cat(sprintf("Shiny render test: %d / %d forced renders succeeded\n",
            n_ok, length(OUTS) * length(STATES)))
cat("=====================================================\n")
if (length(fails)) { cat("\nFAILURES:\n"); cat(paste(unlist(fails), collapse = "\n"), "\n") }
quit(status = if (length(fails) == 0) 0 else 1)
