## shiny::testServer check: every output renders over several input sets
## Rscript cc_shiny_test.R
suppressPackageStartupMessages(library(shiny))
Sys.setlocale("LC_ALL", "C.UTF-8")
app <- shinyAppFile("cc_shiny_app.R")
outs <- c("tbl_patient", "tbl_baseline", "tbl_events", "pk_cyto", "pk_mab", "pk_mmae", "tbl_pk",
          "pd_rt", "pd_pta", "pd_imm", "pd_vasc", "cl_vol", "cl_clon", "tbl_endpoints",
          "sc_vol", "tbl_scen", "bm_scc", "bm_hpv", "bm_vegf", "bm_anc", "tbl_valid")
sets <- list(
  list(setting = "LACC", scenario = "ccrt"),
  list(setting = "LACC", scenario = "untreated"),
  list(setting = "LACC", scenario = "ccrt_pembro", gap = 14, ncis = 3, alpha = 0.2, mlog = -3),
  list(setting = "LACC", scenario = "interlace", v0 = 120, p0 = 0.1),
  list(setting = "RM1", scenario = "tp_bev", td = 40, v0 = 30),
  list(setting = "RM1", scenario = "tp_bev_pem", td = 40, v0 = 30, p0 = 3),
  list(setting = "RM2", scenario = "tv_2l", td = 40, v0 = 30, tf = 3),
  list(setting = "RM2", scenario = "icc_2l", td = 40, v0 = 60)
)
defaults <- list(setting = "LACC", scenario = "ccrt", v0 = 40, td = 60, alpha = 0.33, p0 = 1.5,
                 kim = 1, tf = 1, mlog = -5, gap = 0, ncis = 6, days = 730, nvp = 20,
                 arms = c("rt_alone", "ccrt"), run_trial = 0)
n_ok <- 0; n_all <- 0; fails <- character(0)
for (i in seq_along(sets)) {
  inp <- modifyList(defaults, sets[[i]])
  testServer(app, {
    do.call(session$setInputs, inp)
    for (o in outs) {
      n_all <<- n_all + 1
      r <- tryCatch({ output[[o]]; TRUE }, error = function(e) { fails <<- c(fails, paste(i, o, conditionMessage(e))); FALSE })
      if (r) n_ok <<- n_ok + 1
    }
  })
}
## virtual trial tab (button), one small run per setting
for (st in list(list("LACC", c("rt_alone", "ccrt")), list("RM2", c("tv_2l", "icc_2l")))) {
  testServer(app, {
    do.call(session$setInputs, modifyList(defaults, list(setting = st[[1]], scenario = st[[2]][1], arms = st[[2]], nvp = 20)))
    session$setInputs(run_trial = 1)
    for (o in c("tr_km", "tbl_trial")) {
      n_all <<- n_all + 1
      r <- tryCatch({ output[[o]]; TRUE }, error = function(e) { fails <<- c(fails, paste(st[[1]], o, conditionMessage(e))); FALSE })
      if (r) n_ok <<- n_ok + 1
    }
  })
}
cat(sprintf("Shiny outputs rendered: %d/%d\n", n_ok, n_all))
if (length(fails)) cat(fails, sep = "\n")
