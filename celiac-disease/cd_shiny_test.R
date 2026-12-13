## cd_shiny_test.R — renders every output of cd_shiny_app.R under several input sets (shiny::testServer)
## Run from celiac-disease/:  Rscript cd_shiny_test.R
suppressPackageStartupMessages(library(shiny))
app <- shinyAppFile("cd_shiny_app.R")
outs <- c("ptab", "p_base", "p_pk", "p_eff", "pk_tab", "p_pd", "p_clin", "clin_tab", "p_cmp", "cmp_tab",
          "p_bio", "bio_tab", "p_trial", "trial_tab", "fit_tab", "cal_tab")
sets <- list(
  list(attg0 = 15, diet0 = 10, years_gfd = 5, plan = "strict",    leak = 10,  ch_g = 3,   ch_d = 14, drug = "none",       mg = 0,   months = 24),
  list(attg0 = 40, diet0 = 20, years_gfd = 2, plan = "leak",      leak = 150, ch_g = 3,   ch_d = 14, drug = "none",       mg = 0,   months = 60),
  list(attg0 = 5,  diet0 = 5,  years_gfd = 5, plan = "challenge", leak = 10,  ch_g = 3,   ch_d = 42, drug = "zed1227",    mg = 100, months = 2),
  list(attg0 = 15, diet0 = 10, years_gfd = 8, plan = "challenge", leak = 10,  ch_g = 3,   ch_d = 70, drug = "amg714",     mg = 300, months = 3),
  list(attg0 = 10, diet0 = 10, years_gfd = 3, plan = "challenge", leak = 0,   ch_g = 2.7, ch_d = 42, drug = "larazotide", mg = 1,   months = 2),
  list(attg0 = 2,  diet0 = 2,  years_gfd = 1, plan = "none",      leak = 0,   ch_g = 0.01, ch_d = 3, drug = "none",       mg = 0,   months = 1))
ok <- 0; fail <- 0
testServer(app, {
  for (s in sets) {
    do.call(session$setInputs, c(s, list(go = ok + fail + 1)))
    for (o in outs) {
      r <- tryCatch({ v <- output[[o]]; !is.null(v) }, error = function(e) { message(o, ": ", conditionMessage(e)); FALSE })
      if (isTRUE(r)) ok <<- ok + 1 else { fail <<- fail + 1; message("FAIL ", s$plan, " ", o) }
    }
  }
})
cat(sprintf("Shiny testServer: %d/%d outputs rendered\n", ok, ok + fail))
