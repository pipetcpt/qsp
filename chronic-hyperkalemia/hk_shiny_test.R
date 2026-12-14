## =============================================================================
##  hk_shiny_test.R -- exercise every output of hk_shiny_app.R under testServer
##
##      Rscript hk_shiny_test.R
##
##  Each output is forced (printed / rendered) so that a lazily-evaluated
##  renderPlot cannot pass by never running.  Three input states are tested:
##  the defaults, an advanced-CKD patient on a binder with a prescribed
##  bicarbonate, and a preserved-eGFR patient with no drugs at all.
## =============================================================================
suppressMessages({
  library(shiny); library(mrgsolve); library(dplyr); library(tidyr)
  library(ggplot2); library(DT); library(gridExtra)
})


OUTPUTS <- c("tbl_ss", "p_runin", "p_pool", "p_buffer", "tbl_two",
             "p_fek", "p_thresh", "tbl_thresh", "p_pk", "p_occ",
             "p_binder_dr", "p_acute", "p_removed", "p_dilemma",
             "tbl_dilemma", "p_scen", "dt_scen", "p_pop", "tbl_pop",
             "dt_valid")

DEFAULTS <- list(gfr = 25, intake = 80, hco3 = 0, bw = 70, ace = 20, mra = 25,
                 binder = "none", pat = 16.8, szc = 10, fur = 0, bic = 0,
                 sglt2i = FALSE, titrate = TRUE, progress = TRUE, years = 5,
                 acuteK = 6.8, insU = 10, dex = 25, salb = 20, pop_n = 8,
                 scen = c("no binder", "patiromer 16.8 g", "low-K diet 50",
                          "no MRA"))

STATES <- list(
  default = DEFAULTS,
  ckd5_binder = modifyList(DEFAULTS, list(
    gfr = 14, intake = 110, hco3 = 18, bw = 82, binder = "patiromer",
    fur = 40, bic = 70, sglt2i = TRUE, acuteK = 7.2, years = 3, pop_n = 4)),
  preserved_nodrug = modifyList(DEFAULTS, list(
    gfr = 85, intake = 50, bw = 55, ace = 0, mra = 0, binder = "SZC",
    titrate = FALSE, progress = FALSE, years = 1, insU = 0, dex = 0,
    salb = 0, pop_n = 4, scen = "SZC 10 g")))

force_output <- function(x) {
  if (inherits(x, "ggplot")) print(x)
  invisible(utils::capture.output(print(utils::head(x, 3))))
  TRUE
}

results <- list()
for (nm in names(STATES)) {
  cat("\n== input state:", nm, "==\n")
  testServer(shiny::shinyAppFile("hk_shiny_app.R"), {
    if (length(STATES[[nm]])) do.call(session$setInputs, STATES[[nm]])
    session$setInputs(tabs = "7. 시나리오 비교 Scenarios")
    for (o in OUTPUTS) {
      t0 <- Sys.time()
      res <- tryCatch({
        val <- output[[o]]
        force_output(val)
        "OK"
      }, error = function(e) paste("FAIL:", conditionMessage(e)))
      el <- round(as.numeric(Sys.time() - t0, units = "secs"), 1)
      cat(sprintf("  %-14s %-5s %5.1fs\n", o, substr(res, 1, 60), el))
      results[[length(results) + 1]] <<- data.frame(state = nm, output = o,
                                                    result = res, secs = el)
    }
    # the dilemma tab takes a different branch of long_run()
    session$setInputs(tabs = "6. RAASi 딜레마")
    for (o in c("p_dilemma", "tbl_dilemma")) {
      res <- tryCatch({ force_output(output[[o]]); "OK" },
                      error = function(e) paste("FAIL:", conditionMessage(e)))
      cat(sprintf("  %-14s %-5s (dilemma tab)\n", o, substr(res, 1, 60)))
      results[[length(results) + 1]] <<- data.frame(state = nm,
                                                    output = paste0(o, "@6"),
                                                    result = res, secs = NA)
    }
  })
}

r <- do.call(rbind, results)
cat(sprintf("\n%d/%d outputs rendered\n", sum(r$result == "OK"), nrow(r)))
bad <- subset(r, result != "OK")
if (nrow(bad)) { print(bad); quit(status = 1) }
