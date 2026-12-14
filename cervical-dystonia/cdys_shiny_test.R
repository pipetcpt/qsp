## cdys_shiny_test.R -- render every output of cdys_shiny_app.R over several
## input sets with shiny::testServer.  Run:  Rscript cdys_shiny_test.R
suppressMessages({library(shiny); library(mrgsolve)})

OUTS <- c("plan","plansummary","wplot","boundtext","boundplot","phicurve",
          "levers","pk","pktext","pkspread","pd","safety","pdtext","tw","dtw",
          "endtable","dr","drtext","drlog","ae","aetext","dilution","chronic",
          "dcen","cyctable","imm","immtext","loadtable","scen")

## testServer does not initialise UI defaults, so every set starts from the
## UI's own default values and overrides only what it needs.
DEFAULTS <- list(product = "incobotulinumtoxinA", dose_mult = 1, upermL = 50,
                 d1 = 50, d2 = 90, d3 = 60, d4 = 40,
                 d5 = 0, d6 = 0, d7 = 0, d8 = 0,
                 rho = 0.5463, bound = FALSE, interval = 84, n_inj = 1,
                 end = 260, thp = 0, bac = 0, clz = 0, dbs = FALSE,
                 denerv = 0)

SETS <- list(
  "default (240 U standard plan)" = list(),
  "bound overlay on"   = list(bound = TRUE),
  "double dose, dilute, long-acting product, 3 cycles" =
      list(dose_mult = 2, upermL = 12.5, product = "daxibotulinumtoxinA",
           n_inj = 3, interval = 84, end = 400),
  "serotype B, perfect placement, DBS + denervation" =
      list(product = "rimabotulinumtoxinB", rho = 0.9, dbs = TRUE, denerv = 0.4),
  "no injection at all" =
      list(d1 = 0, d2 = 0, d3 = 0, d4 = 0, d5 = 0, d6 = 0, d7 = 0, d8 = 0),
  "all three oral adjuncts, short interval, 6 cycles" =
      list(thp = 6, bac = 60, clz = 2, n_inj = 6, interval = 56, end = 600,
           product = "onabotulinumtoxinA"),
  "deep muscles added, concentrated, poor placement" =
      list(d5 = 40, d7 = 20, upermL = 100, rho = 0.30, end = 260)
)

APP <- source("cdys_shiny_app.R")$value

tot <- 0; bad <- 0
for (nm in names(SETS)) {
  cat("\n--- input set:", nm, "---\n")
  testServer(APP, {
    ins <- modifyList(DEFAULTS, SETS[[nm]])
    do.call(session$setInputs, ins)
    for (o in OUTS) {
      tot <<- tot + 1
      r <- tryCatch({ v <- output[[o]]; if (is.null(v)) "NULL" else "ok" },
                    error = function(e) paste("ERROR:", conditionMessage(e)))
      if (!identical(r, "ok")) { bad <<- bad + 1; cat("  !!", o, r, "\n") }
    }
  })
  cat("  ", length(OUTS) - 0, "outputs attempted\n")
}
cat(sprintf("\nTOTAL %d outputs, %d failures\n", tot, bad))
if (bad > 0) quit(status = 1)
