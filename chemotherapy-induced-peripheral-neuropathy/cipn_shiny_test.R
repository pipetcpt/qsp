## cipn_shiny_test.R (v1.1) — renders every output of cipn_shiny_app.R with
## shiny::testServer under several input configurations.
suppressMessages({library(shiny)})
app <- shinyAppFile("cipn_shiny_app.R")
outs <- c("summary_tbl","overview_plot","pk_plot","pk_tbl","mech_plot","coast_plot",
          "coast_tbl","endpoint_plot","endpoint_tbl","biomarker_plot","nfl_tbl",
          "acute_plot","acute_tbl","scen_tbl","scen_plot","route_plot","sched_plot",
          "calib_tbl","valid_tbl","pop_tbl","pop_plot","ti_plot","ti_tbl")
base <- list(drug="OXA", oxa_dose=85, oxa_n=12, oxa_ii=14, pac_dose=80, pac_n=12, pac_ii=7,
             pac_hr=1, btz_dose=1.3, btz_cyc=8, btz_route="IV", btz_weekly=FALSE, cryo=0,
             dul=FALSE, pgb=FALSE, tx_start=250, tx_dur=35, S=1, axon0=100, reserve=1,
             regen=1, oct2=1, repair=1, preset="ref", end=500, w_cipn=0.15,
             run_pop=0, run_ti=0)
cfgs <- list(
  default   = list(),
  paclitaxel= list(drug="PAC", pac_dose=175, pac_n=4, pac_ii=21, pac_hr=3, dul=TRUE),
  btz_sc    = list(drug="BTZ", btz_route="SC", btz_weekly=TRUE, end=700),
  oxa_cryo  = list(cryo=0.45, pgb=TRUE, S=2, preset="dm", reserve=0.9, axon0=82, regen=0.7),
  run_heavy = list(run_pop=1, run_ti=1, oxa_n=6))
tot <- 0; err <- 0
for (nm in names(cfgs)) {
  inp <- modifyList(base, cfgs[[nm]])
  testServer(app, {
    do.call(session$setInputs, inp)
    for (o in outs) {
      if (o %in% c("pop_tbl","pop_plot","ti_plot","ti_tbl") && nm != "run_heavy") next
      tot <<- tot + 1
      r <- tryCatch({ output[[o]]; "ok" }, error = function(e) conditionMessage(e))
      if (r != "ok") { err <<- err + 1; cat(nm, o, "ERROR:", r, "\n") }
    }
  })
}
cat(sprintf("Shiny testServer: %d/%d outputs rendered, %d errors\n", tot - err, tot, err))
