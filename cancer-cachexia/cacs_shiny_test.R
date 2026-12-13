## Renders every Shiny output under several input sets with shiny::testServer.
## Run from cancer-cachexia/:  Rscript cacs_shiny_test.R
library(shiny)
app <- shinyAppFile("cacs_shiny_app.R")
outs <- c("summary_box", "p_driver", "t_stage", "p_pk", "p_armA", "p_armB", "p_axisC", "qual_note",
          "p_body", "dxa_note", "p_end", "t_end", "p_cmp", "t_cmp", "p_bio", "tcz_note",
          "p_dissoc", "t_dissoc", "p_hyst", "val_note", "t_val")
base <- list(patient = "nsclc", days = 168, tvol = 25, kgrow = 0.006, fcach = 1, cxsens = 1,
             onceff = 0, oncstart = 14, myotox = 0, drugs = character(0), pons = "0",
             tcz = FALSE, bim = FALSE, ons = 0, prot = 1, exres = 0, exaer = 0, leu = FALSE,
             gibar = 0, cmp = c("none", "nut", "ana", "pons", "multi"))
sets <- list(
  list(),
  list(drugs = c("anamorelin", "olanzapine"), pons = "100"),
  list(patient = "panc", tvol = 40, fcach = 1.6, cxsens = 1.15, pons = "400", tcz = TRUE, days = 84),
  list(patient = "healthy", tvol = 0, drugs = c("megestrol", "dexamethasone")),
  list(patient = "refr", tvol = 320, drugs = c("enobosarm", "espindolol", "epa", "celecoxib"), bim = TRUE,
       ons = 600, prot = 1.5, exres = 1, exaer = 0.8, leu = TRUE, cmp = c("meg", "eno", "tcz", "esp")),
  list(onceff = 0.03, oncstart = 28, myotox = 0.35, days = 364, gibar = 0.3, pons = "200"))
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
