## cmv_shiny_test.R — render every output of cmv_shiny_app.R in shiny::testServer
## Run from this directory: Rscript cmv_shiny_test.R
suppressMessages(library(shiny))
env <- new.env()
app <- local({ sys.source("cmv_shiny_app.R", envir = env); env })
server <- env$server
outs <- c("kpi_eps","kpi_margin","kpi_trigger","kpi_imm","tbl_profile","txt_init",
  "p_pk","p_gtp","tbl_free","p_species","p_rates","p_eps","p_e8","tbl_eps_table",
  "p_imm","p_isi","p_strain","p_selwin","tbl_xres","p_anc","p_kidney","txt_log",
  "tbl_renal","tbl_clock","p_hz","tbl_end","p_biomk","tbl_biomk","p_sens",
  "txt_thesis","tbl_ledger","txt_gaps","txt_defects")
configs <- list(
  default    = list(strategy = "prophylaxis", proph_drug = "VGCV"),
  letermovir = list(strategy = "prophylaxis", proph_drug = "LTV", crcl = 40),
  preemptive = list(strategy = "preemptive", resist_seed = 0.2, tx_drug2 = "FOS",
                    sero = "D+/R+", induction = "alemtuzumab"))
base <- list(sero = "D+/R-", induction = "ATG", crcl = 95, mpa = TRUE, mtor = FALSE,
  proph_days = 200, adhere = 1, post_monitor = TRUE, tac_cut_ltv = TRUE,
  monitor_int = 7, trigger = 1000, tx_drug = "VGCV", tx_drug2 = "MBV",
  resist_seed = 0, tx_min_days = 0, renal_adjust = TRUE, gcsf = TRUE,
  tend = 365, sens_par = "KAG", go = 0, run_arms = 0, run_ucurve = 0)
ok <- 0; n <- 0; fails <- character(0)
for (cn in names(configs)) {
  inp <- modifyList(base, configs[[cn]])
  testServer(server, {
    do.call(session$setInputs, inp)
    for (o in outs) {
      n <<- n + 1
      r <- tryCatch({ v <- output[[o]]; !is.null(v) }, error = function(e) {
        fails <<- c(fails, paste(cn, o, conditionMessage(e))); FALSE })
      if (isTRUE(r)) ok <<- ok + 1
    }
    if (cn == "default") {   # the slow button-driven outputs, once
      session$setInputs(run_arms = 1)
      for (o in c("tbl_arms", "p_arms")) { n <<- n + 1
        r <- tryCatch(!is.null(output[[o]]), error = function(e) {
          fails <<- c(fails, paste(cn, o, conditionMessage(e))); FALSE })
        if (isTRUE(r)) ok <<- ok + 1 }
    }
  })
  cat(cn, "done\n")
}
cat(sprintf("Shiny testServer: %d/%d outputs rendered\n", ok, n))
if (length(fails)) cat(fails, sep = "\n")
