## bpd_shiny_test.R — renders every output of bpd_shiny_app.R under several input sets (shiny::testServer)
## Run from bronchopulmonary-dysplasia/:  Rscript bpd_shiny_test.R
suppressPackageStartupMessages(library(shiny))
app <- shinyAppFile("bpd_shiny_app.R")
outs <- c("ptab", "p_window", "p_pk", "pk_tab", "p_pd", "p_clin", "clin_tab", "p_cmp", "cmp_tab",
          "p_bio", "trial_tab", "p_trial", "cal_tab")
base <- list(ga = 25, bw = 0.75, chorio = TRUE, ans = TRUE, urea = FALSE, pda = TRUE, pdatc = 21, etal = 0,
             lisa = FALSE, vtv = FALSE, spo2lo = FALSE, caf = TRUE, caft0 = 3, hcp = FALSE, dart = FALSE,
             dartt0 = 23, dexe = FALSE, budit = FALSE, budinh = FALSE, vita = FALSE, azi = FALSE,
             pdatx = 999, ino = 0, furo = FALSE, endpma = 40, trial = "C4", ntr = 30, seed = 1)
sets <- list(
  base,
  modifyList(base, list(ga = 23, bw = 0.5, etal = 1.5, dart = TRUE, vita = TRUE, trial = "C6")),
  modifyList(base, list(ga = 28, bw = 1.1, chorio = FALSE, lisa = TRUE, vtv = TRUE, hcp = TRUE, budit = TRUE, trial = "C5")),
  modifyList(base, list(urea = TRUE, azi = TRUE, budinh = TRUE, spo2lo = TRUE, ino = 20, trial = "C7")),
  modifyList(base, list(ga = 30, bw = 1.4, caf = FALSE, dexe = TRUE, furo = TRUE, pdatx = 3, endpma = 52, trial = "C8")),
  modifyList(base, list(ga = 24, bw = 0.6, pda = FALSE, etal = -1.5, trial = "C9")))
ok <- 0; fail <- 0
testServer(app, {
  for (s in sets) {
    do.call(session$setInputs, c(s, list(go = ok + fail + 1, go_tr = ok + fail + 1)))
    for (o in outs) {
      r <- tryCatch({ v <- output[[o]]; !is.null(v) }, error = function(e) { message(o, ": ", conditionMessage(e)); FALSE })
      if (isTRUE(r)) ok <<- ok + 1 else { fail <<- fail + 1; message("FAIL ga=", s$ga, " ", o) }
    }
  }
})
cat(sprintf("Shiny testServer: %d/%d outputs rendered\n", ok, ok + fail))
