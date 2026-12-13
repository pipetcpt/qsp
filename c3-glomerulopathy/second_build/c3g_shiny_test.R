## Renders every Shiny output under several input sets with shiny::testServer.
## Run from c3-glomerulopathy/second_build/:  Rscript c3g_shiny_test.R
library(shiny)
app <- shinyAppFile("c3g_shiny_app.R")
outs <- c("profile", "p_drive", "p_pk", "p_comp", "p_kid", "p_clin", "t_clin", "p_cmp", "t_cmp",
          "p_bio", "t_bio", "t_calib")
regs <- c("Supportive care (RAASi)", "Iptacopan 200 mg BID", "Pegcetacoplan 1080 mg twice weekly",
          "Eculizumab (900 mg qw x4, 1200 mg q2w)", "Ravulizumab (weight-based q8w)", "Avacopan 30 mg BID",
          "MMF 1 g BID + prednisone taper", "Iptacopan + MMF/prednisone")
base <- list(preset = "C3GN, C3NeF-positive (typical trial patient)", reg = regs[2], horizon = 730, start = 0,
             stopat = 0, egfr0 = 0.65, knm = 1, bgis = FALSE, tx = FALSE, wt = 70,
             cmp = regs[1:4], trial = "APPEAR-C3G (iptacopan vs placebo)", ntrial = 20)
sets <- list(list(), list(reg = regs[3], preset = "DDD-like, high-titre C3NeF, very low C3"),
             list(reg = regs[4], preset = "C3GN with high terminal activity (C5NeF)", horizon = 365),
             list(reg = regs[5], wt = 110, horizon = 900), list(reg = regs[6], bgis = TRUE),
             list(reg = regs[7], preset = "C3GN, CFH/CFHR genetic, normal C3", stopat = 365),
             list(reg = regs[8], preset = "Primary IC-MPGN", start = 90),
             list(reg = regs[1], tx = TRUE, horizon = 2555, knm = 2, cmp = regs))
n_ok <- 0; n_fail <- 0
for (i in seq_along(sets)) {
  inp <- modifyList(base, sets[[i]])
  testServer(app, {
    do.call(session$setInputs, inp)
    for (o in outs) {
      r <- tryCatch({ output[[o]]; TRUE }, error = function(e) { cat("FAIL set", i, o, conditionMessage(e), "\n"); FALSE })
      if (r) n_ok <<- n_ok + 1 else n_fail <<- n_fail + 1
    }
    if (i <= 3) {
      session$setInputs(trial = c("APPEAR-C3G (iptacopan vs placebo)", "VALIANT (pegcetacoplan vs placebo)",
                                  "ACCOLADE (avacopan vs placebo)")[i], run_trial = 1)
      r <- tryCatch({ output$t_trial; TRUE }, error = function(e) { cat("FAIL trial", conditionMessage(e), "\n"); FALSE })
      if (r) n_ok <<- n_ok + 1 else n_fail <<- n_fail + 1
    }
  })
}
cat(sprintf("Shiny testServer: %d/%d outputs rendered (%d input sets)\n", n_ok, n_ok + n_fail, length(sets)))
