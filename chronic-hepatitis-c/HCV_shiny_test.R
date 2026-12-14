## Render every output of HCV_shiny_app.R under shiny::testServer for several input cases.
## Run from the model directory: Rscript HCV_shiny_test.R  (writes HCV_shiny_test_output.txt)
suppressPackageStartupMessages(library(shiny))
app <- shinyAppFile("HCV_shiny_app.R")
outs <- c("profile", "p_overview", "p_pk", "pk_tab", "p_vk", "p_clin", "clin_tab",
          "p_pop", "pop_tab", "p_bio", "p_fib", "fib_tab", "anch")
cases <- list(
  list(gt = "1", lv0 = 6.4, delta = 0.14, rhom = 1, lifni = 1, f0 = 1, ras = FALSE, decomp = FALSE, scen = "SOF/LDV 8 wk (GT1, VL < 6M)"),
  list(gt = "3", lv0 = 6.8, delta = 0.10, rhom = 0.6, lifni = 1, f0 = 4, ras = TRUE, decomp = FALSE, scen = "SOF/VEL 12 wk (pangenotypic)"),
  list(gt = "1", lv0 = 6.0, delta = 0.14, rhom = 1, lifni = 1, f0 = 2, ras = FALSE, decomp = FALSE, scen = "GLE/PIB 8 wk (pangenotypic)"),
  list(gt = "1", lv0 = 6.4, delta = 0.14, rhom = 1, lifni = 1.5, f0 = 1, ras = FALSE, decomp = FALSE, scen = "Peg-IFN/RBV 48 wk (GT1, historic)"),
  list(gt = "1", lv0 = 6.4, delta = 0.14, rhom = 1, lifni = 1, f0 = 4, ras = FALSE, decomp = TRUE, scen = "SOF/VEL + RBV 12 wk (decomp.)"),
  list(gt = "2", lv0 = 6.4, delta = 0.14, rhom = 1, lifni = 1, f0 = 2, ras = FALSE, decomp = FALSE, scen = "Untreated")
)
sink("HCV_shiny_test_output.txt", split = TRUE)
cat("HCV Shiny testServer —", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n")
ok <- 0; tot <- 0
for (i in seq_along(cases)) {
  testServer(app, {
    do.call(session$setInputs, c(cases[[i]], list(years = 10, pgt = "1", pcirr = 0.2, pdecomp = FALSE, npop = 30,
      scens = c("SOF/VEL 12 wk (pangenotypic)", "GLE/PIB 8 wk (pangenotypic)"), go = 0)))
    for (o in outs) {
      tot <<- tot + 1
      r <- tryCatch({ v <- output[[o]]; if (is.null(v)) stop("NULL"); "ok" }, error = function(e) conditionMessage(e))
      if (r == "ok") ok <<- ok + 1 else cat(sprintf("  case %d  %-11s FAIL: %s\n", i, o, r))
    }
  })
  cat(sprintf("case %d (%s, GT%s): done\n", i, cases[[i]]$scen, cases[[i]]$gt))
}
cat(sprintf("\n%d/%d outputs rendered without error\n", ok, tot))
sink()
