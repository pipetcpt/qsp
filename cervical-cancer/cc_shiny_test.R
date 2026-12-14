## cc_shiny_test.R — render every output of cc_shiny_app.R under shiny::testServer
## for several input sets. Usage (from cervical-cancer/): Rscript cc_shiny_test.R
suppressPackageStartupMessages({ library(shiny) })
app <- shinyAppFile("cc_shiny_app.R")
outs <- c("vb_setting", "vb_v0", "vb_tcp", "tbl_patient", "tbl_doses", "pk_cis", "pk_pac", "pk_mab", "pk_rt",
          "pd_tumor", "pd_frac", "pd_immune", "tbl_pd", "cl_recist", "tbl_endpoints", "cl_volume",
          "sc_pfs", "sc_os", "tbl_scenario", "bm_scc", "bm_ct", "bm_vegf", "tbl_bm", "tbl_valid")
sets <- list(
  list(arm = "ccrt", V0 = 40, G = 0.012, RFR = 0.11, ALPHA = 0.36, KICI = 0.008, CPS = "1", OB0 = -7, days = 730),
  list(arm = "ccrt_pembro", V0 = 120, G = 0.02, RFR = 0.3, ALPHA = 0.2, KICI = 0.03, CPS = "1", OB0 = -4, days = 1095),
  list(arm = "rt_alone", V0 = 10, G = 0.005, RFR = 0, ALPHA = 0.5, KICI = 0, CPS = "0.35", OB0 = -9, days = 365),
  list(arm = "chemo_bev", V0 = 60, G = 0.015, RFR = 0.2, ALPHA = 0.36, KICI = 0.008, CPS = "1", OB0 = -7, days = 730),
  list(arm = "chemo_pembro", V0 = 30, G = 0.01, RFR = 0.05, ALPHA = 0.36, KICI = 0.02, CPS = "0.35", OB0 = -7, days = 1460),
  list(arm = "tv", V0 = 80, G = 0.02, RFR = 0.6, ALPHA = 0.36, KICI = 0.008, CPS = "1", OB0 = -7, days = 365),
  list(arm = "ic_chemo", V0 = 50, G = 0.012, RFR = 0.55, ALPHA = 0.36, KICI = 0.008, CPS = "1", OB0 = -7, days = 365),
  list(arm = "pembro", V0 = 20, G = 0.008, RFR = 0.5, ALPHA = 0.36, KICI = 0.05, CPS = "1", OB0 = -7, days = 730),
  list(arm = "untreated", V0 = 40, G = 0.012, RFR = 0.1, ALPHA = 0.36, KICI = 0.008, CPS = "1", OB0 = -7, days = 365))
ok <- 0; fail <- 0
for (k in seq_along(sets)) {
  testServer(app, {
    s <- sets[[k]]
    do.call(session$setInputs, c(s, list(sc_arms = if (k == 1) c("ccrt", "ccrt_pembro") else c("chemo", "tv"), sc_n = 50, sc_run = 1)))
    for (o in outs) {
      r <- tryCatch({ v <- output[[o]]; !is.null(v) }, error = function(e) { message("  ", o, ": ", conditionMessage(e)); FALSE })
      if (r) ok <<- ok + 1 else fail <<- fail + 1
    }
  })
  cat(sprintf("input set %d (%s): cumulative %d ok, %d failed\n", k, sets[[k]]$arm, ok, fail))
}
cat(sprintf("\nShiny: %d/%d outputs rendered over %d input sets\n", ok, ok + fail, length(sets)))
