## cca_shiny_test.R (v1.1) — renders every output of cca_shiny_app.R with
## shiny::testServer under several input configurations.
## Rscript cca_shiny_test.R > cca_shiny_test_output.txt
suppressMessages({library(shiny)})
app <- shinyAppFile("cca_shiny_app.R")
outs <- c("summary_txt", "p_overview", "p_pk", "p_clone", "p_clonefrac", "p_gate",
          "p_rdi", "rdi_txt", "p_biliary", "p_liver", "t_albi", "p_heme", "p_immune",
          "p_bio", "p_recist", "endpoint_txt", "p_hazard", "p_surv", "p_scen",
          "t_scen", "t_fals")
base <- list(tt0 = 100, fhilar = 0.72, fgfr2 = FALSE, idh1 = FALSE, immeng = FALSE,
             lam0 = 0.010, stent = "sems", stent_delay = 0, gemcis = TRUE, ncycle = 8,
             durva = FALSE, fgi = "none", ivo = FALSE, cape = FALSE, k2l = 0.010,
             f1 = FALSE, f2 = FALSE, f4 = FALSE, tend = 1100, run_scen = 0)
cfgs <- list(
  default    = list(),
  topaz_hot  = list(durva = TRUE, immeng = TRUE),
  delayed_F1 = list(durva = TRUE, stent_delay = 60, f1 = TRUE),
  no_stent   = list(stent = "none", gemcis = FALSE),
  plastic    = list(stent = "plastic", f4 = TRUE, tend = 600),
  pemi       = list(fhilar = 0.16, fgfr2 = TRUE, gemcis = FALSE, fgi = "pem", f2 = TRUE),
  futi       = list(fhilar = 0.16, fgfr2 = TRUE, gemcis = FALSE, fgi = "fut"),
  ivo        = list(fhilar = 0.16, idh1 = TRUE, gemcis = FALSE, ivo = TRUE),
  adjuvant   = list(gemcis = FALSE, cape = TRUE, tt0 = 20, tend = 2400),
  scenarios  = list(run_scen = 1))
tot <- 0; err <- 0
for (nm in names(cfgs)) {
  inp <- modifyList(base, cfgs[[nm]])
  testServer(app, {
    do.call(session$setInputs, inp)
    for (o in outs) {
      if (o %in% c("p_scen", "t_scen") && nm != "scenarios") next
      tot <<- tot + 1
      r <- tryCatch({ output[[o]]; "ok" }, error = function(e) conditionMessage(e))
      if (r != "ok") { err <<- err + 1; cat(nm, o, "ERROR:", r, "\n") }
    }
    if (nm %in% c("delayed_F1", "pemi", "ivo")) cat(nm, "|", gsub("\n", " | ", output$endpoint_txt), "\n")
  })
}
cat(sprintf("Shiny testServer: %d/%d outputs rendered, %d errors\n", tot - err, tot, err))
