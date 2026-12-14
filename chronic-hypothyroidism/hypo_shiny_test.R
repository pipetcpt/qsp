## =============================================================================
##  hypo_shiny_test.R -- exercise every output of hypo_shiny_app.R under testServer
##
##      Rscript hypo_shiny_test.R
##
##  Each output is forced (rendered) so that a lazily evaluated renderPlot cannot
##  pass by never running.  Four input states are tested.
## =============================================================================
suppressMessages({library(shiny)})
app <- source("hypo_shiny_app.R", chdir = TRUE)$value

OUTPUTS <- c("tbl_profile", "tbl_ontx", "p_pk", "p_axis", "p_pd", "p_clin", "p_scen",
             "dt_scen", "p_dr", "p_tshft4", "p_titr", "dt_valid")

DEFAULTS <- list(etio = "ath", sch_tsh = 6.4, bw = 70, fabs = "1", tbg = 1, clm = 1, d2cap = 1,
                 lt4 = 112.5, lt3 = 0, lt3split = FALSE, weekly = FALSE, days = 120,
                 scen = c("LT4 1.6 ug/kg", "LT4 -50 + LT3 12.5 once", "untreated"),
                 t_start = 50, t_win = c(0.5, 2.5), t_every = 42, t_visits = 4)
STATES <- list(
  default    = DEFAULTS,
  sch_trust  = modifyList(DEFAULTS, list(etio = "sch", sch_tsh = 6.4, lt4 = 50, days = 365, bw = 78)),
  overt_cal  = modifyList(DEFAULTS, list(etio = "overt", fabs = "0.9575", lt4 = 100, lt3 = 10,
                                         lt3split = TRUE, tbg = 1.6, days = 90,
                                         scen = "LT4 1.2 ug kg")),
  euthyroid  = modifyList(DEFAULTS, list(etio = "eu", lt4 = 0, weekly = TRUE, days = 60,
                                         clm = 2, d2cap = 0.6,
                                         scen = c("LT4 1.6 ug/kg once weekly", "LT4 2.3 ug/kg (suppressive)"))))
STATES$overt_cal$scen <- c("LT4 1.2 ug/kg", "LT4 -50 + LT3 6.25 bid")

n_ok <- 0; n_all <- 0
for (nm in names(STATES)) {
  st <- STATES[[nm]]
  testServer(app, {
    do.call(session$setInputs, st)
    for (o in OUTPUTS) {
      n_all <<- n_all + 1
      res <- tryCatch({ x <- output[[o]]; if (is.null(x)) stop("NULL output"); "ok" },
                      error = function(e) paste("ERROR:", conditionMessage(e)))
      if (identical(res, "ok")) n_ok <<- n_ok + 1
      cat(sprintf("  [%-10s] %-12s %s\n", nm, o, res))
    }
  })
}
cat(sprintf("\n%d / %d outputs rendered\n", n_ok, n_all))
if (n_ok < n_all) quit(status = 1)
