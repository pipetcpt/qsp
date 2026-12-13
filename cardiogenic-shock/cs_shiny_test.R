## cs_shiny_test.R — renders every output of cs_shiny_app.R under several input sets (shiny::testServer)
## Run from cardiogenic-shock/:  Rscript cs_shiny_test.R
suppressPackageStartupMessages(library(shiny))
app <- shinyAppFile("cs_shiny_app.R")
outs <- c("ptab", "p_scai", "p_pk", "pk_tab", "p_hemo", "p_pv", "p_clin", "clin_tab", "p_myo",
          "p_cmp", "cmp_tab", "p_bio", "bio_tab", "p_trial", "trial_tab", "fit_tab", "cal_tab")
defaults <- list(inf = 0.36, iscc = 0.12, dv = 0.8, cfr = 2, rvinf = 0, hb = 12, ca = FALSE, pci = TRUE, tpci = 1,
             press = "1", maptgt = 65, ino = "dob", dob = 5, mil = 0.375, lev = 0.1, tino = 72, avp = FALSE,
             dev = "none", tdev = 72, fctrl = TRUE, days = 7, trial = "iabp", ntr = 20)
sets <- list(
  list(),
  list(inf = 0.48, dev = "ECMO", press = "2", ino = "none", days = 3, trial = "ecmo"),
  list(inf = 0.30, pci = FALSE, press = "0", ino = "none", fctrl = FALSE, days = 2, trial = "imp"),
  list(ino = "mil", dev = "IMP", ca = TRUE, rvinf = 0.3, days = 10, trial = "doremi"),
  list(ino = "lev", dev = "IABP", avp = TRUE, press = "3", hb = 9, days = 5),
  list(inf = 0.22, iscc = 0, dv = 0, cfr = 3.5, days = 1))
ok <- 0; fail <- 0
testServer(app, {
  for (k in seq_along(sets)) {
    s <- modifyList(defaults, sets[[k]])
    do.call(session$setInputs, c(s, list(go = k)))
    for (o in outs) {
      r <- tryCatch({ v <- output[[o]]; !is.null(v) }, error = function(e) { message(o, ": ", conditionMessage(e)); FALSE })
      if (isTRUE(r)) ok <<- ok + 1 else { fail <<- fail + 1; message("FAIL set ", k, " ", o) }
    }
  }
})
cat(sprintf("Shiny testServer: %d/%d outputs rendered\n", ok, ok + fail))
