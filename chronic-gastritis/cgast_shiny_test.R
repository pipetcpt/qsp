## cgast_shiny_test.R — renders every output of cgast_shiny_app.R with shiny::testServer under several
## input configurations (a validate()/need() message counts as a rendered output).
## Rscript cgast_shiny_test.R > cgast_shiny_test_output.txt
suppressMessages(library(shiny))
app <- shinyAppFile("cgast_shiny_app.R")
outs <- c("summary_txt", "p_profile", "p_pk", "p_acid", "p_load", "p_inflam", "endpoint_txt", "p_cancer", "p_bio", "t_valid")
base <- list(age = 50, ainf = 5, etaa = 1, geno = "1", resc = FALSE, resm = FALSE, etak = 1, hrisk = 1,
             preset = "PPI triple 14 d (LPZ30+AMX1g+CLR500 bid)", acid = "none", ppi_dose = 20, abx = c("amx", "clr"),
             amx_tid = FALSE, days = "14", region = "western", pclr = 20, pmtz = 35, run_scen = 0, run_prev = 0)
cfgs <- list(
  default    = list(),
  clr_res    = list(resc = TRUE),
  bismuth    = list(preset = "Bismuth quadruple 10 d (OME20 bid + Bi/MTZ/TET qid)", resm = TRUE),
  vpz_dual   = list(preset = "Vonoprazan dual 14 d (VPZ20 bid + AMX1g tid)", geno = "3"),
  ppi_mono   = list(preset = "PPI monotherapy 8 wk (OME20 bid)"),
  custom     = list(preset = "custom", acid = "esomeprazole", ppi_dose = 40, abx = c("amx", "mtz", "bis"), amx_tid = TRUE, days = "10"),
  no_drug    = list(preset = "custom", acid = "none", abx = character(0)),
  elderly    = list(age = 75, etaa = 3, hrisk = 2, region = "eastasian"),
  bad_age    = list(age = 20, ainf = 25),
  scenarios  = list(run_scen = 1),
  prevention = list(run_prev = 1))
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
    et <- tryCatch(output$endpoint_txt, error = function(e) conditionMessage(e))
    cat(sprintf("%-10s | %s\n", nm, gsub("\n", " | ", et)))
  })
}
cat(sprintf("Shiny testServer: %d/%d outputs rendered, %d errors\n", tot - err, tot, err))
