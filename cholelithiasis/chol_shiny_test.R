## chol_shiny_test.R — renders every output of chol_shiny_app.R with
## shiny::testServer under several input configurations (a validate()/need()
## message such as "No drug selected" counts as a rendered output).
## Rscript chol_shiny_test.R > chol_shiny_test_output.txt
suppressMessages(library(shiny))
app <- shinyAppFile("chol_shiny_app.R")
outs <- c("summary_txt", "p_profile", "p_pk", "p_enr", "p_csi", "p_gb", "p_stone", "p_pain",
          "endpoint_txt", "p_lipid", "p_inflam", "t_valid")
base <- list(lith = 1, efmax = 0.75, d0 = 8, cal0 = 0.02, bw = 70, func = TRUE, udca = 10,
             stat = "0", ezet = "0", vlcd = FALSE, days = 730, stop = 0, n_pop = 40,
             run_scen = 0, run_prev = 0)
cfgs <- list(
  default      = list(),
  untreated    = list(udca = 0),
  combo        = list(stat = "40", ezet = "10"),
  calcified    = list(cal0 = 0.6, d0 = 15),
  nonfunction  = list(func = FALSE),
  vlcd_free    = list(d0 = 0, vlcd = TRUE, udca = 600 / 128, bw = 128, days = 112),
  stop_6mo     = list(stop = 180, days = 1460, lith = 1.4),
  healthy      = list(lith = 0.7, d0 = 0, udca = 0),
  scenarios    = list(run_scen = 1),
  prevention   = list(run_prev = 1))
tot <- 0; err <- 0
for (nm in names(cfgs)) {
  inp <- modifyList(base, cfgs[[nm]])
  testServer(app, {
    do.call(session$setInputs, inp)
    oo <- outs
    if (nm == "scenarios") oo <- c(oo, "p_scen", "t_scen")
    if (nm == "prevention") oo <- c(oo, "p_prev", "t_prev")
    for (o in oo) {
      tot <<- tot + 1
      r <- tryCatch({ output[[o]]; "ok" }, error = function(e)
        if (inherits(e, "shiny.silent.error") || inherits(e, "validation")) "ok" else conditionMessage(e))
      if (r != "ok") { err <<- err + 1; cat(nm, o, "ERROR:", r, "\n") }
    }
    cat(sprintf("%-12s | %s\n", nm, gsub("\n", " | ", output$endpoint_txt)))
  })
}
cat(sprintf("Shiny testServer: %d/%d outputs rendered, %d errors\n", tot - err, tot, err))
