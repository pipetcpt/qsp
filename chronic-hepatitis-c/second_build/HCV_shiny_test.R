## Render every output of HCV_shiny_app.R under shiny::testServer for several input cases.
## Run from the model directory: Rscript HCV_shiny_test.R  (writes HCV_shiny_test_output.txt)
suppressPackageStartupMessages(library(shiny))
app <- shinyAppFile("HCV_shiny_app.R")
outs <- c("profile", "p_overview", "p_pk", "pk_tab", "p_viro", "clin_tab", "p_clin",
          "p_pop", "pop_tab", "p_bio", "p_fib", "anch")
base <- list(gt = "GT1a", ras = FALSE, lv0 = 6.4, i0f = 15, mu = 0.45, del = 0.14, elog = 1, alt0 = 65,
             f0 = 1.5, arm = "LDV/SOF", weeks = 12, years = 5, cohort = "ion3", npop = 20,
             scens = c("LDV/SOF", "GLE/PIB"), go = 0)
mod <- function(...) modifyList(base, list(...))
cases <- list(
  mod(),
  mod(arm = "LDV/SOF", weeks = 8, mu = 0.2, lv0 = 7.2),
  mod(gt = "GT3", arm = "SOF/VEL", ras = TRUE, f0 = 4, cohort = "gt3"),
  mod(gt = "GT3", arm = "SOF+RBV", weeks = 24),
  mod(arm = "PEG+RBV", weeks = 48, elog = 2.5, years = 10, cohort = "gt1_pr", scens = c("PEG+RBV", "PEG")),
  mod(arm = "none", years = 20),
  mod(arm = "GLE/PIB", weeks = 8, gt = "GT2", cohort = "endurance1")
)
sink("HCV_shiny_test_output.txt", split = TRUE)
cat("CHC Shiny testServer —", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n")
ok <- 0; tot <- 0
for (i in seq_along(cases)) {
  testServer(app, {
    do.call(session$setInputs, cases[[i]])
    for (o in outs) {
      tot <<- tot + 1
      r <- tryCatch({ v <- output[[o]]; if (is.null(v)) stop("NULL"); "ok" }, error = function(e) conditionMessage(e))
      if (r == "ok") ok <<- ok + 1 else cat(sprintf("  case %d  %-11s FAIL: %s\n", i, o, r))
    }
  })
  cat(sprintf("case %d (%s %d wk, %s): done\n", i, cases[[i]]$arm, cases[[i]]$weeks, cases[[i]]$gt))
}
cat(sprintf("\n%d/%d outputs rendered without error\n", ok, tot))
sink()
