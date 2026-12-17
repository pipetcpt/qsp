## div_shiny_test.R — renders every Shiny output in three input states (shiny::testServer)
suppressPackageStartupMessages(library(shiny))
app <- shinyAppFile("div_shiny_app.R")
outs <- c("baseline","lifetime","pk_lum","pk_abx","pd_panel","ep_summary","ep_panel",
          "risk_plot","sym_plot","risk_table","scen_plot","scen_table","bm_plot","calib")
states <- list(
  default = list(age = 60, fiber = 15, nsaid = FALSE, scar0 = 0, susd = 3, frail = 1,
                 rx_on = TRUE, rx_dose = 400, rx_days = 7, mes_on = FALSE, mes_dose = 1.6, mes_cyclic = FALSE,
                 pk_days = 40, pd_years = 1, inoc = 0.85, tpres = 2, abx_days = 7, ce_years = 10,
                 scen = c("S1  Natural history, Western diet (15 g/d)", "S7  Acute episode, cipro + metro 7 d"),
                 scen_var = "PDIV", bm_case = "ep"),
  complicated = list(age = 75, fiber = 8, nsaid = TRUE, scar0 = 1, susd = 15, frail = 3,
                 rx_on = TRUE, rx_dose = 800, rx_days = 10, mes_on = TRUE, mes_dose = 2.4, mes_cyclic = TRUE,
                 pk_days = 120, pd_years = 5, inoc = 4, tpres = 3, abx_days = 0, ce_years = 20,
                 scen = c("S8  Large inoculum (complicated), observation", "S9  Large inoculum (complicated), cipro + metro 7 d",
                          "S12 Combination: fibre + rifaximin + mesalamine"),
                 scen_var = "CRP", bm_case = "chr"),
  minimal = list(age = 35, fiber = 40, nsaid = FALSE, scar0 = 0, susd = 0.1, frail = 0.2,
                 rx_on = FALSE, rx_dose = 200, rx_days = 1, mes_on = FALSE, mes_dose = 0.8, mes_cyclic = FALSE,
                 pk_days = 7, pd_years = 0.5, inoc = 0.1, tpres = 0.5, abx_days = 14, ce_years = 1,
                 scen = c("S2  High-fibre diet (30 g/d)"), scen_var = "SYM", bm_case = "ep"))
n_ok <- 0; n_all <- 0
for (nm in names(states)) {
  testServer(app, {
    do.call(session$setInputs, states[[nm]])
    for (o in outs) {
      n_all <<- n_all + 1
      r <- tryCatch({ v <- output[[o]]; !is.null(v) }, error = function(e) { message(nm, " / ", o, ": ", conditionMessage(e)); FALSE })
      if (r) n_ok <<- n_ok + 1
    }
  })
}
cat(sprintf("Shiny testServer: %d/%d outputs rendered\n", n_ok, n_all))
