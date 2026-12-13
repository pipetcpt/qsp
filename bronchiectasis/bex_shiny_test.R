## bex_shiny_test.R — renders every output of bex_shiny_app.R under several input sets (shiny::testServer)
## Run from bronchiectasis/:  Rscript bex_shiny_test.R
suppressPackageStartupMessages(library(shiny))
app <- shinyAppFile("bex_shiny_app.R")
outs <- c("ptab", "p_cycle", "p_pk", "pk_tab", "p_pd", "p_clin", "clin_tab", "p_trial", "trial_tab", "p_cmp", "cmp_tab",
          "p_bio", "p_exac", "cal_tab")
sets <- list(
  list(reg = "AZ250QD", weeks = 52, pa = TRUE,  b0l = 7.2, ne0 = 10, lam0 = 2, fev10 = 1.8, decl = 55, fdna = 0.2, trial = "IPD"),
  list(reg = "BRN25",   weeks = 52, pa = FALSE, b0l = 6,   ne0 = 40, lam0 = 3, fev10 = 1.2, decl = 80, fdna = 0.2, trial = "ASPEN"),
  list(reg = "TIS28",   weeks = 24, pa = TRUE,  b0l = 8.5, ne0 = 5,  lam0 = 1, fev10 = 2.5, decl = 40, fdna = 0.2, trial = "PROMIS"),
  list(reg = "DNASE",   weeks = 24, pa = FALSE, b0l = 5,   ne0 = 2,  lam0 = 1.3, fev10 = 2.0, decl = 50, fdna = 1, trial = "RHDNASE"),
  list(reg = "EXAC_CIP", weeks = 8, pa = TRUE,  b0l = 7,   ne0 = 10, lam0 = 2, fev10 = 1.8, decl = 55, fdna = 0.2, trial = "EMBRACE"),
  list(reg = "PBO",     weeks = 104, pa = TRUE, b0l = 7,   ne0 = 10, lam0 = 6, fev10 = 0.8, decl = 120, fdna = 0.2, trial = "MANNITOL"))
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
