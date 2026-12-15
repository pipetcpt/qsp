## cad_shiny_test.R — render every output of cad_shiny_app.R in shiny::testServer
## Run from this directory: Rscript cad_shiny_test.R
suppressMessages(library(shiny))
env <- new.env()
sys.source("cad_shiny_app.R", envir = env)
server <- env$server
outs <- c("tbl_profile", "p_partition", "txt_note", "p_pk", "tbl_pk", "p_comp", "p_cp", "p_clone", "p_igm",
          "p_hb", "tbl_end", "p_facit", "txt_resp", "p_scen", "tbl_scen", "p_bili", "p_ldh", "p_hp", "p_retic",
          "p_exac", "txt_exac", "p_vt", "tbl_vt", "refs")
base <- list(hb0 = 9.3, igm0 = 4, kig = 2.4, bw = 70, f_ag = 0.3, smax = 3, avoid = FALSE, seas = 0,
             reg = "sut", horizon = 365, sut_stop = 1825, peg_mg = "360", cold_day = 60, cold_size = 1.5,
             fever_day = 0, fever_size = 1.5, tx_day = 0, tx_units = 2, vt_reg = "SUT", vt_n = 50, vt_go = 0)
configs <- list(
  sutimlimab = list(),
  br_long    = list(reg = "br", horizon = 1095, hb0 = 7.5, vt_reg = "BR", fever_day = 100, tx_day = 20),
  untreated  = list(reg = "none", seas = 0.3, avoid = TRUE, vt_reg = "RTX", cold_day = 0),
  pegceta    = list(reg = "peg", peg_mg = "270", horizon = 200, vt_reg = "PEG", sut_stop = 90),
  bridge     = list(reg = "sutbr", bw = 85, horizon = 730, f_ag = 0.5))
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
  })
  cat(cn, "done\n")
}
cat(sprintf("Shiny testServer: %d/%d outputs rendered\n", ok, n))
if (length(fails)) cat(fails, sep = "\n")
