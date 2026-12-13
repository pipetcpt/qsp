## cs_shiny_test.R — renders every output of cs_shiny_app.R under several input sets (shiny::testServer)
## Run from cardiogenic-shock/:  Rscript cs_shiny_test.R
suppressPackageStartupMessages(library(shiny))
app <- shinyAppFile("cs_shiny_app.R")
outs <- c("ptab", "p_myo", "p_pk", "pk_tab", "p_hemo", "p_clin", "clin_tab", "p_cmp", "cmp_tab", "p_bio",
          "p_trial", "trial_tab", "cal_tab")
base <- list(AAR = 0.45, NEC0 = 0.1, MVD = TRUE, ARREST = FALSE, INFL = 1, RSF = 1, BW = 80, TADM = 4, REVT = 6,
             REVOK = TRUE, PTYPE = "1", MAPT = 68, AVP = 0, INO = "None", INODOSE = 5, DEV = "None", TDEV = 5,
             DEVDUR = 72, END = 7, trial = "IABP-SHOCK II", ntr = 20)
sets <- list(
  list(),
  list(INO = "Dobutamine", INODOSE = 7.5, DEV = "IABP", trial = "DanGer Shock"),
  list(INO = "Milrinone", INODOSE = 0.5, DEV = "Impella CP", PTYPE = "2", trial = "ECLS-SHOCK", END = 3),
  list(INO = "Levosimendan", INODOSE = 0.1, DEV = "VA-ECMO", PTYPE = "3", ARREST = TRUE, trial = "DOREMI"),
  list(REVOK = FALSE, AAR = 0.65, NEC0 = 0.25, INFL = 3, AVP = 0.04, trial = "SHOCK", END = 30),
  list(AAR = 0.15, NEC0 = 0, MVD = FALSE, RSF = 0.7, END = 2))
ok <- 0; fail <- 0
testServer(app, {
  for (s in sets) {
    do.call(session$setInputs, modifyList(base, s))
    session$setInputs(go = ok + fail + 1)
    for (o in outs) {
      r <- tryCatch({ v <- output[[o]]; !is.null(v) }, error = function(e) { message(o, ": ", conditionMessage(e)); FALSE })
      if (isTRUE(r)) ok <<- ok + 1 else { fail <<- fail + 1; message("FAIL ", o) }
    }
  }
})
cat(sprintf("Shiny testServer: %d/%d outputs rendered\n", ok, ok + fail))
