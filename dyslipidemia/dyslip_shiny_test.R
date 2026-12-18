# =============================================================================
# Dyslipidemia Shiny app — automated test
#
# Forces every reactive output across a range of input combinations using
# shiny::testServer, so a broken panel fails here instead of silently
# rendering an error box in the browser.
#
#   Rscript dyslip_shiny_test.R
# =============================================================================

suppressPackageStartupMessages({library(shiny)})

app <- shiny::shinyAppFile("dyslip_shiny_app.R")

# Every output the server defines
OUTPUTS <- c(
  "statin_dose_ui",
  "kpi_profile", "p_profile", "t_profile",
  "kpi_pk", "p_pk", "t_pk",
  "kpi_pd", "p_pd",
  "kpi_mech", "p_mech",
  "kpi_clin", "p_goal", "p_risk",
  "t_scen", "p_scen",
  "kpi_ather", "p_ather",
  "calib_note", "t_calib"
)

# testServer does not populate inputs from the UI definition, so every input
# the server reads must be supplied here.  These mirror the UI defaults.
DEFAULTS <- list(
  age = 58, sex = "Male", ldl_bl = 130, hdl_bl = 48, tg_bl = 130,
  sbp = 135, bp_tx = FALSE, dm = FALSE, smoke = FALSE, risk_cat = "High",
  statin = "atorvastatin", statin_dose = 40, eze = FALSE, mab = "none",
  incl = FALSE, bemp = FALSE, feno = FALSE, seq = FALSE, days = 365
)

# Input sets chosen to exercise each drug, both sexes, FH-level baselines,
# the no-drug path and the long horizon inclisiran needs.
INPUT_SETS <- list(
  "default (atorvastatin 40)" = list(),
  "no drug at all" = list(statin = "none"),
  "statin + ezetimibe" = list(eze = TRUE),
  "statin + evolocumab" = list(mab = "evo140"),
  "evolocumab monotherapy" = list(statin = "none", mab = "evo140"),
  "alirocumab 150 Q2W" = list(mab = "ali150"),
  "evolocumab 420 monthly" = list(mab = "evo420"),
  "triple therapy" = list(eze = TRUE, mab = "evo140"),
  "inclisiran, 600-day horizon" = list(incl = TRUE, days = 600),
  "statin + inclisiran" = list(incl = TRUE, days = 600, statin = "rosuvastatin",
                               statin_dose = 20),
  "bempedoic acid alone" = list(statin = "none", bemp = TRUE),
  "fenofibrate, high TG" = list(statin = "none", feno = TRUE, tg_bl = 400),
  "bile acid sequestrant" = list(statin = "none", seq = TRUE),
  "everything at once" = list(eze = TRUE, mab = "evo140", bemp = TRUE,
                              feno = TRUE, seq = TRUE, days = 600),
  "female, low risk" = list(sex = "Female", age = 45, ldl_bl = 95,
                            risk_cat = "Moderate"),
  "heterozygous FH" = list(ldl_bl = 260, risk_cat = "Very high",
                           statin = "atorvastatin", statin_dose = 80,
                           mab = "evo140", eze = TRUE),
  "rosuvastatin 40, diabetes, smoker" = list(statin = "rosuvastatin",
                                             statin_dose = 40, dm = TRUE,
                                             smoke = TRUE),
  "pravastatin 40, low HDL" = list(statin = "pravastatin", statin_dose = 40,
                                   hdl_bl = 28),
  "simvastatin 40, short horizon" = list(statin = "simvastatin",
                                         statin_dose = 40, days = 90),
  "elderly female, very high risk" = list(sex = "Female", age = 78,
                                          risk_cat = "Very high", bp_tx = TRUE,
                                          mab = "ali75")
)

n_ok <- 0L; n_fail <- 0L; failures <- character(0)
validations <- character(0)

for (nm in names(INPUT_SETS)) {
  cat(sprintf("\n── %-40s ", nm))
  testServer(app, {
    # Start from the UI defaults and override with this case.
    args <- modifyList(DEFAULTS, INPUT_SETS[[nm]])
    if (identical(args$statin, "none")) args$statin_dose <- NULL
    do.call(session$setInputs, args)

    for (o in OUTPUTS) {
      r <- tryCatch({
        v <- output[[o]]
        if (is.null(v)) "NULL" else "ok"
      }, error = function(e) {
        # A validate(need(...)) message is a deliberate, user-facing notice
        # (for example the PK tab when the only drug selected has no PK
        # compartment, or the calibration tab before the CSV is generated).
        # It is a shiny.silent.error, not a failure of the panel.
        if (inherits(e, "shiny.silent.error") || inherits(e, "validation"))
          paste("VALIDATE:", conditionMessage(e))
        else paste("ERROR:", conditionMessage(e))
      })
      if (grepl("^(ok|NULL|VALIDATE)", r)) {
        n_ok <<- n_ok + 1L
        if (startsWith(r, "VALIDATE"))
          validations <<- c(validations, sprintf("%s / %s -> %s", nm, o, r))
      } else {
        n_fail <<- n_fail + 1L
        failures <<- c(failures, sprintf("%s / %s -> %s", nm, o, r))
      }
    }
  })
  cat(sprintf("%d outputs forced", length(OUTPUTS)))
}

cat("\n\n═══════════════════════════════════════════════\n")
cat(sprintf("%d input sets x %d outputs = %d renders\n",
            length(INPUT_SETS), length(OUTPUTS), n_ok + n_fail))
cat(sprintf("%d succeeded, %d failed\n", n_ok, n_fail))
if (length(validations)) {
  cat(sprintf("\n%d deliberate validate() notices (not failures):\n",
              length(validations)))
  for (v in unique(sub("^[^/]+/ ", "", validations))) cat("  -", v, "\n")
}
if (n_fail) {
  cat("\nFailures:\n")
  for (f in failures) cat("  -", f, "\n")
  quit(status = 1)
}
cat("All Shiny outputs rendered without error.\n")
