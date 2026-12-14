## cgast_shiny_test.R -- renders every output of cgast_shiny_app.R with
## shiny::testServer under several input configurations (a validate()/need()
## message such as "No drug selected." counts as a rendered output).
## Rscript cgast_shiny_test.R > cgast_shiny_test_output.txt
suppressMessages(library(shiny))
app <- shinyAppFile("cgast_shiny_app.R")
outs <- c("summary_txt", "p_profile", "p_pk", "p_pump", "p_hp", "p_ph", "p_infl", "endpoint_txt",
          "p_correa", "p_cancer", "p_pg", "p_gas", "bio_txt", "t_valid")
base <- list(age = 50, inf = TRUE, geno = "EM", caga = TRUE, il1 = FALSE, clrr = FALSE, mtzr = FALSE,
             atr0 = 0.1, im0 = 0, sus = 1, reg = "triple", ppi = "omeprazole", days = 14, years = 10,
             region = "west", pclr = 0.18, pmtz = 0.35, run_scen = 0)
cfgs <- list(
  default      = list(),
  untreated    = list(reg = "none"),
  ppi_only     = list(reg = "ppi", ppi = "esomeprazole"),
  clr_resist   = list(clrr = TRUE, geno = "PM", ppi = "lansoprazole"),
  bismuth_quad = list(reg = "bquad", mtzr = TRUE, days = 10),
  vpz_dual     = list(reg = "vdual", il1 = TRUE, caga = FALSE),
  uninfected   = list(inf = FALSE, reg = "vtriple", atr0 = 0),
  advanced     = list(atr0 = 0.6, im0 = 0.3, age = 70, years = 20, reg = "conc", sus = 0.3),
  hd_dual      = list(reg = "hddual", days = 7, years = 1),
  scenarios    = list(run_scen = 1, region = "japan", pclr = 0.35))
tot <- 0; err <- 0
for (nm in names(cfgs)) {
  inp <- modifyList(base, cfgs[[nm]])
  testServer(app, {
    do.call(session$setInputs, inp)
    oo <- outs
    if (nm == "scenarios") oo <- c(oo, "p_scen", "t_scen")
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
