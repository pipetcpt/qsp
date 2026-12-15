##  Shiny smoke test for cml_shiny_app.R: renders every output under several
##  input states with shiny::testServer.      Rscript cml_shiny_test.R
suppressPackageStartupMessages({ library(shiny); library(ggplot2) })
options(cml.cores = 2)
app <- shiny::as.shiny.appobj(source("cml_shiny_app.R", local = new.env())$value)
defaults <- list(reg = "Nilotinib 300 mg BID", years = 5, wbc0 = 80, sens = "1", fr0 = "0", rzm = 1,
                 cmp = c("Imatinib 400 mg QD", "Nilotinib 300 mg BID"),
                 nvp = 40, vpdrug = "IM", yon = 6, halfy = 0, go = 0)
states <- list(
  list(label = "default nilotinib", set = list()),
  list(label = "untreated, high WBC", set = list(reg = "Untreated", wbc0 = 300, years = 2)),
  list(label = "T315I carrier on imatinib, low sensitivity", set = list(reg = "Imatinib 400 mg QD", fr0 = "1e-4", sens = "3", years = 8)),
  list(label = "asciminib 200 BID, all regimens compared", set = list(reg = "Asciminib 200 mg BID (T315I)",
       cmp = c("Untreated", "Imatinib 400 mg QD", "Imatinib 800 mg/d (400 BID)",
             "Nilotinib 300 mg BID", "Dasatinib 100 mg QD", "Asciminib 80 mg QD", "Asciminib 200 mg BID (T315I)",
             "Imatinib 5 y then stop (TFR)", "Imatinib 4 y, half dose 1 y (DESTINY)"))),
  list(label = "TFR scenario, weak immunity, VP nilotinib half-dose", set = list(reg = "Imatinib 5 y then stop (TFR)",
       rzm = 0.2, years = 8, vpdrug = "NIL", halfy = 1, sens = "0.3"))
)
outs <- c("t_profile", "p_untreated", "p_pk", "t_pk", "p_inh", "p_er", "p_is", "t_endpoint", "p_scen", "t_scen",
          "p_wbc", "p_ph", "p_lsc", "p_imm", "p_vp_is", "p_vp_tfr", "t_vp", "p_valid", "t_valid")
ok <- 0; bad <- 0
for (st in states) {
  shiny::testServer(app, {
    do.call(session$setInputs, modifyList(defaults, st$set))
    for (o in outs) {
      r <- tryCatch({ v <- output[[o]]; if (is.null(v)) stop("NULL output"); "ok" },
                    error = function(e) conditionMessage(e))
      if (identical(r, "ok")) ok <<- ok + 1 else { bad <<- bad + 1; cat("FAIL", st$label, o, ":", r, "\n") }
    }
  })
  cat("state done:", st$label, "\n")
}
cat(sprintf("\n%d/%d outputs rendered\n", ok, ok + bad))
if (bad > 0) quit(status = 1)
