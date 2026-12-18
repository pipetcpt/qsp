## ded_shiny_test.R — renders every Shiny output in three input states (shiny::testServer)
suppressPackageStartupMessages(library(shiny))
app <- shinyAppFile("ded_shiny_app.R")
outs <- c("profile", "balance", "pk_tissue", "pk_occ", "pk_var", "pd_panel", "ce_panel", "ce_table",
          "scen_plot", "scen_table", "bm_mmp", "bm_osm", "bm_iop", "calib")
states <- list(
  default = list(mgd = 0.40, adde = 0.28, auto = FALSE, refr = FALSE, humid = 1, reg = "csa05", days = 84, trial = TRUE,
                 pk_days = 3, scen = c("S1  Untreated natural history", "S3  Cyclosporine 0.05% BID (Restasis)"), scen_var = "EDS"),
  sjogren = list(mgd = 0.30, adde = 0.60, auto = TRUE, refr = TRUE, humid = 1.4, reg = "le_csa", days = 182, trial = FALSE,
                 pk_days = 14, scen = character(0), scen_var = "Schirmer"),
  healthy = list(mgd = 0, adde = 0, auto = FALSE, refr = FALSE, humid = 0.8, reg = "var", days = 14, trial = TRUE,
                 pk_days = 1, scen = c("S9  Varenicline nasal spray BID (Tyrvaya)"), scen_var = "OSM"))
states$sjogren$scen <- c("S1  Untreated natural history", "S6  Loteprednol 0.25% QID x 2 wk (Eysuvis)",
                         "S12 Loteprednol 2 wk induction + cyclosporine 0.05%", "S10 Diquafosol 3% 6x/day")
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
