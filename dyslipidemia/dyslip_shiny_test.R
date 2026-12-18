# =============================================================================
# Dyslipidemia Shiny app — automated test
#
#   Rscript dyslip_shiny_test.R
#
# Exercises every output of dyslip_shiny_app.R inside shiny::testServer, with
# several input combinations, and checks that each one renders without error
# and returns a sane object.  A separate headless-Chromium screenshot run is
# documented in dyslip_validation_report.md.
# =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
})

app <- shiny::shinyAppFile("dyslip_shiny_app.R")

OUTPUTS <- c("profile_box", "profile_tbl", "pk_plot", "lipid_plot",
             "endpoint_plot", "endpoint_tbl", "compare_plot", "compare_tbl",
             "biomarker_plot", "dr_plot", "calib_tbl")

# testServer does not apply the UI defaults, so they are restated here and
# each case overrides only the inputs it cares about.
DEFAULTS <- list(
  ldl_bl = 130, tg_bl = 150, hdl_bl = 48, pcsk9_bl = 4.03, pav_bl = 36,
  regs = c("No treatment", "Statin", "Statin + ezetimibe", "Statin + PCSK9 mAb"),
  statin = "Atorvastatin", statin_dose = 40, eze_dose = 10,
  mab = "Evolocumab", mab_dose = 140, mab_int = "14", incl_dose = 284,
  bemp_dose = 180, feno_dose = 145, cole_dose = 3750, weeks = 52)

CASES <- list(
  list(name = "default patient, four regimens",
       inp = list()),
  list(name = "FH patient, every regimen, rosuvastatin, alirocumab",
       inp = list(ldl_bl = 230, tg_bl = 110, hdl_bl = 38, pcsk9_bl = 6.5,
                  pav_bl = 45, statin = "Rosuvastatin", statin_dose = 40,
                  mab = "Alirocumab", mab_dose = 150, mab_int = "28",
                  regs = c("No treatment", "Statin", "Statin + ezetimibe",
                           "Statin + PCSK9 mAb", "Statin + eze + mAb",
                           "Statin + inclisiran", "Bempedoic + ezetimibe",
                           "Fenofibrate", "Colesevelam"),
                  weeks = 104)),
  list(name = "hypertriglyceridaemia, fibrate only",
       inp = list(ldl_bl = 110, tg_bl = 520, hdl_bl = 28,
                  regs = c("No treatment", "Fenofibrate"), weeks = 24)),
  list(name = "no regimen selected (must fall back to untreated)",
       inp = list(regs = character(0), weeks = 12)),
  list(name = "zero non-statin doses",
       inp = list(eze_dose = 0, bemp_dose = 0, feno_dose = 0, cole_dose = 0,
                  regs = c("Statin", "Bempedoic + ezetimibe", "Fenofibrate",
                           "Colesevelam")))
)

fail <- 0; pass <- 0
for (cs in CASES) {
  cat("\n== ", cs$name, " ==\n", sep = "")
  testServer(app, {
    inp <- modifyList(DEFAULTS, cs$inp)
    do.call(session$setInputs, inp)
    session$setInputs(go = 1)
    d <- sim()
    stopifnot(is.data.frame(d), nrow(d) > 0, all(is.finite(d$LDLC)),
              all(d$LDLC > 0), all(d$HDLC > 0), all(d$TG > 0))
    cat(sprintf("   sim(): %d rows, %d regimens, LDL-C %.1f to %.1f mg/dL\n",
                nrow(d), length(unique(d$regimen)), min(d$LDLC), max(d$LDLC)))
    for (o in OUTPUTS) {
      r <- tryCatch({
        v <- output[[o]]
        if (is.null(v)) stop("NULL output")
        "ok"
      }, error = function(e) paste("ERROR:", conditionMessage(e)))
      if (identical(r, "ok")) {
        pass <<- pass + 1
        cat(sprintf("   ok   %s\n", o))
      } else {
        fail <<- fail + 1
        cat(sprintf("   FAIL %s  %s\n", o, r))
      }
    }
  })
}

cat(sprintf("\n%d outputs rendered, %d failed, across %d input cases\n",
            pass, fail, length(CASES)))
if (fail > 0) quit(status = 1)
