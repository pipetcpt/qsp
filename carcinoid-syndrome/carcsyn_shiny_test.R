## carcsyn_shiny_test.R — renders every output of carcsyn_shiny_app.R under several input sets (shiny::testServer)
## Run from carcinoid-syndrome/:  Rscript carcsyn_shiny_test.R
suppressPackageStartupMessages(library(shiny))
app <- shinyAppFile("carcsyn_shiny_app.R")
outs <- c("ptab", "p_base", "p_pk", "p_occ", "pk_tab", "p_pd", "p_clin", "clin_tab", "p_tum", "p_km", "trial_tab",
          "p_chd", "chd_tab", "p_cmp", "cmp_tab", "p_bio", "bio_tab", "p_crisis", "crisis_tab", "fit_tab", "cal_tab")
sets <- list(
  list(reg = "OCT30_TEL250", months = 12, tum0 = 300, hiaa0 = 100, dt = 9,  kren = "1",   bmsens = 1,   trial = "PROMID"),
  list(reg = "NONE",         months = 36, tum0 = 1500, hiaa0 = 600, dt = 3, kren = "1",   bmsens = 3,   trial = "CLARINET"),
  list(reg = "OCT30_PRRT",   months = 24, tum0 = 500, hiaa0 = 150, dt = 12, kren = "0.7", bmsens = 1,   trial = "NETTER1"),
  list(reg = "OCT30_EVE10",  months = 18, tum0 = 200, hiaa0 = 50,  dt = 24, kren = "0.4", bmsens = 0.5, trial = "RADIANT2"),
  list(reg = "PAS60",        months = 6,  tum0 = 20,  hiaa0 = 10,  dt = 120, kren = "1",  bmsens = 0.3, trial = "PASIR"),
  list(reg = "HAE_OCT",      months = 1,  tum0 = 800, hiaa0 = 300, dt = 6, kren = "1",    bmsens = 1.5, trial = "PROMID"))
ok <- 0; fail <- 0
testServer(app, {
  for (s in sets) {
    do.call(session$setInputs, c(s, list(ntr = 30, seed = 1, go = 1)))
    for (o in outs) {
      r <- tryCatch({ v <- output[[o]]; !is.null(v) }, error = function(e) { message(o, ": ", conditionMessage(e)); FALSE })
      if (isTRUE(r)) ok <<- ok + 1 else { fail <<- fail + 1; message("FAIL ", s$reg, " ", o) }
    }
  }
})
cat(sprintf("Shiny testServer: %d/%d outputs rendered\n", ok, ok + fail))
