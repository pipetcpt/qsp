## crc_shiny_test.R — render every output of crc_shiny_app.R in shiny::testServer
## Run from this directory: Rscript crc_shiny_test.R
suppressMessages(library(shiny))
env <- new.env()
sys.source("crc_shiny_app.R", envir = env)
server <- env$server
outs <- c("tbl_profile", "p_clones0", "txt_note", "p_pk", "tbl_pk", "p_clones", "p_exposure", "p_immune",
          "p_target", "p_sld", "tbl_end", "txt_resp", "p_scen", "tbl_scen", "p_cea", "p_ctdna", "p_vegf",
          "p_fres", "p_anc", "p_neuro", "tbl_tox", "p_vt", "tbl_vt", "refs")
base <- list(reg = "FOLFOX", horizon = 365, oxc = 52, ras = "wt", msi = "mss", ugt = FALSE, bsa = 1.73,
             wt = 70, sld0 = 80, g0 = 0.0102, fr0 = 0.01, sens = 1, ctxs = 1, imm = 1, anc0 = 4.5, cea0 = 30,
             scen = c("None", "FOLFOX", "FOLFIRI+CTX"), vt_reg = "FOLFOX", vt_pop = "mss", vt_ras = "wt",
             vt_n = 20, vt_go = 0)
configs <- list(
  folfox    = list(),
  cetux_wt  = list(reg = "FOLFIRI+CTX", vt_reg = "FOLFIRI+CTX", horizon = 730),
  pembro    = list(reg = "Pembrolizumab", msi = "msih", vt_pop = "msi", vt_reg = "Pembrolizumab", scen = c("Pembrolizumab", "FOLFOX")),
  refract   = list(reg = "Regorafenib", g0 = 0.0154, fr0 = 0.5, vt_pop = "ref", vt_reg = "Regorafenib", horizon = 182),
  untreated = list(reg = "None", ugt = TRUE, ras = "mut", oxc = 6, scen = c("None"), vt_reg = "None"))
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
