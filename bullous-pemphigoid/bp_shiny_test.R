## Renders every Shiny output under several input sets with shiny::testServer.
## Run from bullous-pemphigoid/:  Rscript bp_shiny_test.R
library(shiny)
app <- shinyAppFile("bp_shiny_app.R")
outs <- c("profile", "p_drive", "p_pk", "p_immune", "p_clin", "t_clin", "p_cmp", "t_cmp",
          "p_bio", "bio_note", "p_safe", "t_calib")
sets <- list(
  list(reg = "Oral prednisone (Joly taper)", A0 = 1, mgkg = 0.5),
  list(reg = "Clobetasol 40 g/d (Joly standard)", A0 = 1.8, topg = 40),
  list(reg = "Doxycycline 200 mg/d", A0 = 0.6),
  list(reg = "Dupilumab + OCS taper", WE = 1.2, horizon = 252),
  list(reg = "Omalizumab + OCS taper", WE = 1.5, horizon = 365),
  list(reg = "Rituximab 1 g x2 + OCS", A0 = 2, horizon = 730),
  list(reg = "Untreated", KAM = 3, GCS = 0.4))
base <- list(A0 = 1, G0 = 110, WE = 0.5, KAM = 1, GCS = 1, AGE = 78, WT = 65, reg = "Untreated",
             mgkg = 0.5, topg = 40, horizon = 365, cmp = c("Untreated", "Oral prednisone (Joly taper)",
             "Doxycycline 200 mg/d", "Dupilumab + OCS taper"), trial = "BLISTER (doxycycline vs prednisolone)")
n_ok <- 0; n_fail <- 0
for (i in seq_along(sets)) {
  inp <- modifyList(base, sets[[i]])
  testServer(app, {
    do.call(session$setInputs, inp)
    for (o in outs) {
      r <- tryCatch({ output[[o]]; TRUE }, error = function(e) { cat("FAIL set", i, o, conditionMessage(e), "\n"); FALSE })
      if (r) n_ok <<- n_ok + 1 else n_fail <<- n_fail + 1
    }
    if (i == 1) {
      session$setInputs(run_trial = 1)
      r <- tryCatch({ output$t_trial; TRUE }, error = function(e) { cat("FAIL trial", conditionMessage(e), "\n"); FALSE })
      if (r) n_ok <<- n_ok + 1 else n_fail <<- n_fail + 1
    }
  })
}
cat(sprintf("Shiny testServer: %d/%d outputs rendered (%d input sets)\n", n_ok, n_ok + n_fail, length(sets)))
