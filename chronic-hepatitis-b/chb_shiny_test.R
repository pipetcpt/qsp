## Render every output of chb_shiny_app.R under shiny::testServer for several input cases.
## Run from the model directory: Rscript chb_shiny_test.R  (writes chb_shiny_test_output.txt)
suppressPackageStartupMessages(library(shiny))
app <- shinyAppFile("chb_shiny_app.R")
outs <- c("profile", "p_overview", "p_pk", "pk_tab", "p_viro", "p_clin", "clin_tab",
          "p_pop", "pop_tab", "p_bio", "p_fib", "anch")
cases <- list(
  list(epos = "1", lv0 = 8.9, ls0 = 4.2, kap = 5.7, lsmax = 8.0, f0 = 1.8, scen = "Entecavir 0.5 mg QD", years = 2),
  list(epos = "0", lv0 = 6.5, ls0 = 3.4, kap = 5.7, lsmax = 8.0, f0 = 2.5, scen = "Tenofovir DF 300 mg QD", years = 2),
  list(epos = "1", lv0 = 9.5, ls0 = 4.5, kap = 40, lsmax = 8.0, f0 = 1.0, scen = "Peg-IFN-a2a 180 ug QW x48", years = 2),
  list(epos = "0", lv0 = 6.0, ls0 = 3.0, kap = 5.7, lsmax = 8.0, f0 = 3.8, scen = "ETV + bepirovirsen 24 wk", years = 2),
  list(epos = "1", lv0 = 8.0, ls0 = 4.0, kap = 5.7, lsmax = 8.0, f0 = 1.8, scen = "Untreated", years = 1),
  list(epos = "1", lv0 = 8.9, ls0 = 4.2, kap = 5.7, lsmax = 8.0, f0 = 1.8, scen = "ETV 48 wk then stop", years = 2)
)
sink("chb_shiny_test_output.txt", split = TRUE)
cat("CHB Shiny testServer —", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n")
ok <- 0; tot <- 0
for (i in seq_along(cases)) {
  testServer(app, {
    do.call(session$setInputs, c(cases[[i]], list(cohort = "eplus", npop = 30,
      scens = c("Untreated", "Entecavir 0.5 mg QD"), go = 0)))
    for (o in outs) {
      tot <<- tot + 1
      r <- tryCatch({ v <- output[[o]]; if (is.null(v)) stop("NULL"); "ok" }, error = function(e) conditionMessage(e))
      if (r == "ok") ok <<- ok + 1 else cat(sprintf("  case %d  %-11s FAIL: %s\n", i, o, r))
    }
  })
  cat(sprintf("case %d (%s, HBeAg %s): done\n", i, cases[[i]]$scen, cases[[i]]$epos))
}
cat(sprintf("\n%d/%d outputs rendered without error\n", ok, tot))
sink()
