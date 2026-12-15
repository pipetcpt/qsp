##  Shiny smoke-test for ckd_shiny_app.R
##  Renders every output of the dashboard under several input states with
##  shiny::testServer, so a broken plot or table fails here, not in the browser.
##      Rscript ckd_shiny_test.R
suppressPackageStartupMessages({library(shiny); library(ggplot2)})
app <- shiny::as.shiny.appobj(source("ckd_shiny_app.R", local = new.env())$value)

defaults <- list(egfr = 50, uacr = 1700, sbp = 145, dm = TRUE, years = 3, go = 0,
                 ram = "10", los = "0", dap = "10", fin = "0", pb = 0, epocap = 1,
                 anemia_tx = "None", epo_dose = 4000, rox_dose = 70, an_weeks = 12)
states <- list(
  list(label = "default: ramipril + dapagliflozin", set = list()),
  list(label = "untreated non-diabetic G4", set = list(egfr = 25, uacr = 600, dm = FALSE, ram = "0", dap = "0",
                                                       anemia_tx = "Epoetin alfa SC")),
  list(label = "triple therapy + binder + roxadustat", set = list(fin = "20", pb = 0.3, epocap = 0.5,
                                                                  anemia_tx = "Roxadustat")),
  list(label = "losartan + finerenone, 10 y", set = list(ram = "0", los = "100", dap = "0", fin = "10",
                                                         years = 10))
)
plots <- c("p_kdigo", "p_pk", "p_occ", "p_egfr", "p_uacr", "p_hemo", "p_infl", "p_endpoint", "p_bp", "p_k",
           "p_scen", "p_mbd", "p_xs", "p_cac", "p_lvmi", "p_hb", "p_epo", "p_trial")
tables <- c("t_profile", "t_endpoint", "t_scen", "t_trial")

ok <- 0; bad <- 0
for (st in states) {
  shiny::testServer(app, {
    do.call(session$setInputs, modifyList(defaults, st$set))
    for (o in c(plots, tables)) {
      if (o == "t_trial" || o == "p_trial") if (st$label != states[[1]]$label) next
      r <- tryCatch({ v <- output[[o]]; if (is.null(v)) stop("NULL output"); "ok" },
                    error = function(e) conditionMessage(e))
      if (identical(r, "ok")) ok <<- ok + 1 else { bad <<- bad + 1; cat("FAIL", st$label, o, ":", r, "\n") }
    }
  })
  cat("state done:", st$label, "\n")
}
cat(sprintf("\n%d/%d outputs rendered\n", ok, ok + bad))
if (bad > 0) quit(status = 1)
