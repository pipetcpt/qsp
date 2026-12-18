## testServer check: renders every output for 8 input sets.  Run: Rscript epi_shiny_testserver.R
suppressPackageStartupMessages(library(shiny))
app <- shinyAppFile("epi_shiny_app.R")
outs <- c("profile", "profile_tab", "pk_plot", "pk_tab", "te_plot", "sz_plot", "end_tab", "cmp_plot", "cmp_tab",
          "bio_plot", "bio_tab", "vt_plot", "vt_tab", "se_plot", "se_tab", "about")
sets <- list(list(),                                                     # CBZ 600, typical patient
             list(cbz = 0, ltg = 200),                                   # LTG monotherapy
             list(cbz = 0, vpa = 1000, ltg = 100, trial = "matsuo"),     # VPA + LTG
             list(cbz = 800, lev = 3000, sig = 4, lam0 = 15, pgp0 = 2),  # refractory add-on
             list(cbz = 800, eve = 5, tsc = TRUE, fmt = 0.6, trial = "exist3"),
             list(cbz = 0, lev = 2000, crcl = 30, days = 120),           # renal impairment
             list(cbz = 0, lzp = 0, levse = 0),                          # nothing selected (guards)
             list(cbz = 1200, ltg = 400, tlzp = 120, tlev = 150, nvt = 40))
n_ok <- 0; n_val <- 0; n_err <- 0
testServer(app, {
  base <- list(lam0 = 4, sig = 1, mnav = 1, msv = 1, mgaba = 1, pgp0 = 1, crcl = 100, tsc = FALSE, fmt = 0.4,
               cbz = 600, ltg = 0, lev = 0, vpa = 0, eve = 0, days = 365, trial = "cereghino", nvt = 60,
               lzp = 4, tlzp = 30, levse = 60, tlev = 60, runvt = 0)
  for (k in seq_along(sets)) {
    inp <- modifyList(base, sets[[k]]); inp$runvt <- k
    do.call(session$setInputs, inp)
    for (o in outs) {
      r <- tryCatch({ output[[o]]; "ok" }, shiny.silent.error = function(e) "validate",
                    error = function(e) if (inherits(e, "validation")) "validate" else conditionMessage(e))
      if (r == "ok") n_ok <<- n_ok + 1
      else if (r == "validate" || grepl("No oral|Select lorazepam", r)) { n_val <<- n_val + 1; cat("set", k, o, ": validate() message\n") }
      else { n_err <<- n_err + 1; cat("set", k, o, ":", r, "\n") }
    }
  }
})
cat(sprintf("outputs rendered: %d, intended validate() messages: %d, errors: %d (of %d)\n", n_ok, n_val, n_err, length(outs) * length(sets)))
