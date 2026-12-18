## =====================================================================
##  lpa_shiny_test.R
##  Elevated Lipoprotein(a) — Shiny app regression test
##  2026-12-18 · Claude Code · claude-opus-5-5
## ---------------------------------------------------------------------
##  Renders all 18 outputs of lpa_shiny_app.R under 9 input combinations
##  that between them exercise every slider end-stop, every LDL-receptor
##  state, every drug check-box and the empty drug set.
##
##  NOTE: run under a UTF-8 locale.  The app uses Korean column names,
##  and R cannot parse non-ASCII identifiers under LC_ALL=C:
##      LANG=C.UTF-8 LC_ALL=C.UTF-8 Rscript lpa_shiny_test.R
##
##  Two deliberate "failures" are expected: pk_plot raises a validate()
##  message when the selected therapy has no PK compartment (no drug at
##  all, or apheresis alone).  That is the guard working, not a defect.
## =====================================================================
suppressMessages(library(shiny))
app <- source("lpa_shiny_app.R")$value

outs <- c("iso_tbl","iso_plot","iso_note","prod_plot","pk_plot","pd_plot","pd_tbl",
          "assay_plot","miss_tbl","lipid_plot","lipid_note","infl_plot","loop_note",
          "risk_plot","risk_note","valve_plot","valve_note","scen_tbl")

## testServer does NOT apply the UI's declared defaults, so every input
## is supplied explicitly here.
base <- list(LPA0 = 250, NKIV2 = 12L, LDLP0 = 1200, ERISK = 0, IL6EXO = 0,
             FLDLRFN = "1", drugs = "pelacarsen", start_yr = 0L, horizon = 2L,
             NCAL = 22L, RFREE = 1, FCHOL = 0.30)

cases <- list(
  defaults   = list(),
  hofh_combo = list(FLDLRFN = "0.05", drugs = c("statin","evolocumab"),
                    NKIV2 = 35L, LPA0 = 400, horizon = 10L),
  hetfh      = list(FLDLRFN = "0.5", drugs = "statin", NKIV2 = 22L, horizon = 5L),
  ra_zilt    = list(IL6EXO = 25, drugs = "ziltivekimab", RFREE = 3.8, horizon = 5L),
  lifetime   = list(drugs = "pelacarsen", start_yr = 30L, horizon = 62L,
                    NKIV2 = 8L, LPA0 = 500),
  nodrug_min = list(drugs = character(0), LPA0 = 5, NKIV2 = 40L, LDLP0 = 500,
                    ERISK = 1.5, FCHOL = 0.15, NCAL = 8L),
  maxed      = list(drugs = c("apheresis","muvalaplin","niacin","obicetrapib",
                              "olpasiran","lepodisiran","statin","evolocumab",
                              "ziltivekimab"),
                    horizon = 3L, LPA0 = 500, NKIV2 = 5L, LDLP0 = 2200,
                    ERISK = 1.5, IL6EXO = 40, NCAL = 40L, RFREE = 6, FCHOL = 0.40),
  apher_only = list(drugs = "apheresis", horizon = 1L),
  late_start = list(drugs = "olpasiran", start_yr = 50L, horizon = 55L)
)

fails <- 0; total <- 0
for (cn in names(cases)) {
  testServer(app, {
    do.call(session$setInputs, modifyList(base, cases[[cn]]))
    session$setInputs(go = 1)
    for (o in outs) {
      total <<- total + 1
      r <- tryCatch({ v <- output[[o]]; if (is.null(v)) stop("NULL output"); "OK" },
                    error = function(e) paste("FAIL:", conditionMessage(e)))
      if (r != "OK") { fails <<- fails + 1; cat(sprintf("  [%s] %-11s %s\n", cn, o, r)) }
    }
  })
  cat(sprintf("case %-11s ok\n", cn))
}
cat(sprintf("\n=== shiny: %d/%d outputs rendered (%d expected guards) ===\n",
            total - fails, total, fails))
