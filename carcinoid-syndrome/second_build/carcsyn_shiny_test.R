## Renders every Shiny output under several input sets with shiny::testServer.
## Run from carcinoid-syndrome/:  Rscript carcsyn_shiny_test.R
suppressPackageStartupMessages(library(shiny))
app <- shinyAppFile("carcsyn_shiny_app.R")
outs <- c("profile", "p_base", "p_pk", "t_pk", "p_ser", "p_sym", "t_sym", "p_tum", "t_tum",
          "p_chd", "t_chd", "p_cmp", "t_cmp", "p_bio", "t_bio", "p_cri", "t_cri", "t_calib")
base <- list(tum0 = 300, ks = 1, tvdt = 24, fhep = 0.9, valve0 = 0, rf = 1,
             reg = "Octreotide LAR + telotristat 250 mg tid", months = 12, plac = FALSE,
             cmp = c("Untreated", "Octreotide LAR 30 mg q4w"))
sets <- list(
  list(),
  list(reg = "Untreated", tum0 = 10, ks = 0.1),
  list(reg = "Octreotide LAR + 177Lu-DOTATATE 7.4 GBq x4", months = 24, tvdt = 6),
  list(reg = "Hepatic embolisation (day 14) + octreotide LAR", tum0 = 2000, ks = 5, valve0 = 0.5),
  list(reg = "Pasireotide LAR 60 mg q4w", fhep = 0.05, rf = 0.2, plac = TRUE),
  list(reg = "Lanreotide + telotristat + 177Lu-DOTATATE", months = 48,
       cmp = c("Octreotide s.c. 150 ug tid", "Octreotide LAR + everolimus 10 mg", "Octreotide LAR + cabozantinib 60 mg")))
n_ok <- 0; n_fail <- 0
for (i in seq_along(sets)) {
  inp <- modifyList(base, sets[[i]])
  testServer(app, {
    do.call(session$setInputs, inp)
    for (o in outs) {
      r <- tryCatch({ output[[o]]; TRUE }, error = function(e) { cat("FAIL set", i, o, conditionMessage(e), "\n"); FALSE })
      if (r) n_ok <<- n_ok + 1 else n_fail <<- n_fail + 1
    }
  })
}
cat(sprintf("Shiny testServer: %d/%d outputs rendered (%d input sets)\n", n_ok, n_ok + n_fail, length(sets)))
