## Renders every Shiny output under several input sets with shiny::testServer.
## Run from c3-glomerulopathy/:  Rscript c3g_shiny_test.R
library(shiny)
app <- shinyAppFile("c3g_shiny_app.R")
outs <- c("profile", "p_drive", "p_pk", "t_pk", "p_comp", "p_clin", "t_clin", "p_cmp", "t_cmp",
          "p_bio", "bio_note", "t_calib")
sets <- list(
  list(reg = "Iptacopan 200 mg bid"),
  list(reg = "Pegcetacoplan 1080 mg twice weekly", FCP = 0.5),
  list(reg = "Eculizumab (aHUS regimen)", WTRM = 1.5),
  list(reg = "Ravulizumab q8w", WTKG = 110),
  list(reg = "Danicopan 150 mg tid", EGFR0 = 40),
  list(reg = "Avacopan 30 mg bid", bg = TRUE),
  list(reg = "MMF 1 g bid + prednisone taper", KWY = 2, years = 10),
  list(reg = "Supportive care (RAASi)", NEF0 = 0, GGEN = 0, raas = FALSE),
  list(reg = "Iptacopan, stopped at 2 years", years = 4, GGEN = 8, NEF0 = 0))
base <- list(NEF0 = 6, GGEN = 0, KWY = 50, WTRM = 0.3, FCP = 0.1, BS = 1, EGFR0 = 80, WTKG = 70,
             reg = "Iptacopan 200 mg bid", bg = FALSE, raas = TRUE, years = 5,
             cmp = c("Supportive care (RAASi)", "Iptacopan 200 mg bid", "Pegcetacoplan 1080 mg twice weekly"),
             trial = "APPEAR-C3G (iptacopan vs placebo)")
n_ok <- 0; n_fail <- 0
for (i in seq_along(sets)) {
  inp <- modifyList(base, sets[[i]])
  testServer(app, {
    do.call(session$setInputs, inp)
    for (o in outs) {
      r <- tryCatch({ output[[o]]; TRUE }, error = function(e) { cat("FAIL set", i, o, conditionMessage(e), "\n"); FALSE })
      if (r) n_ok <<- n_ok + 1 else n_fail <<- n_fail + 1
    }
    if (i <= 4) {
      session$setInputs(trial = c("APPEAR-C3G (iptacopan vs placebo)", "VALIANT (pegcetacoplan vs placebo)",
                                  "ACCOLADE (avacopan vs placebo)", "Danicopan vs iptacopan (phase 2 logic)")[i])
      session$setInputs(run_trial = i)
      r <- tryCatch({ output$t_trial; TRUE }, error = function(e) { cat("FAIL trial", conditionMessage(e), "\n"); FALSE })
      if (r) n_ok <<- n_ok + 1 else n_fail <<- n_fail + 1
    }
  })
}
cat(sprintf("Shiny testServer: %d/%d outputs rendered (%d input sets)\n", n_ok, n_ok + n_fail, length(sets)))
