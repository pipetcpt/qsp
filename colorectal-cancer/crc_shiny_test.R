## Headless test of crc_shiny_app.R: every output is forced to render under
## several input sets with shiny::testServer.  Run with:
##     Rscript crc_shiny_test.R
if (file.exists("crc_shiny_app.R")) {
  app_dir <- "."
} else if (file.exists("colorectal-cancer/crc_shiny_app.R")) {
  app_dir <- "colorectal-cancer"
} else stop("run this from the repository root or from colorectal-cancer/")
setwd(app_dir)
library(shiny); library(testthat)
CRC_APP_NO_RUN <- TRUE
source("crc_shiny_app.R", local = FALSE)
outs <- c("profile_tbl","dose_tbl","pk_chemo","pk_bio","pk_tbl","pd_sld","pd_clones",
          "pd_tbl","ce_spider","ce_tbl","ce_surv","bm_cea","bm_ctdna","bm_target",
          "tox_anc","tox_neuro","tox_tbl","cmp_sld","cmp_tbl","cal_tbl","model_txt")
base <- list(bsa=1.78, wt=74, sld0=62, dt=95, cea0=25, ras="1", msi="0",
             resfrac=0.01, infilt=0.55, ugt="1", reg="folfox_bev", ncyc=12,
             horizon=540, npop=20, arms=c("folfox","folfox_bev"))
mk <- function(...) modifyList(base, list(...))
sets <- list(
 mk(reg="folfox_bev", arms=c("folfox","folfox_bev")),
 mk(reg="bsc", sld0=90, ncyc=1, horizon=360, arms=c("bsc","folfiri")),
 mk(reg="folfiri_ctx", ras="0", ugt="0.5", sld0=45, ncyc=20, horizon=720,
    arms=c("folfiri","folfiri_ctx")),
 mk(reg="pembro", msi="1", sld0=70, ncyc=20, horizon=900, infilt=2.6,
    arms=c("pembro","folfox")),
 mk(reg="rego", ras="0", sld0=120, dt=60, ncyc=8, horizon=400,
    arms=c("rego","tas102")),
 mk(reg="tas102", ncyc=10, horizon=400, arms=c("tas102")),
 mk(reg="capox", ncyc=17, horizon=600, arms=c("capox","folfox")),
 mk(reg="folfoxiri_bev", cea0=400, resfrac=0.2, ncyc=26, horizon=1095,
    arms=c("folfoxiri_bev","folfiri_bev","bsc"))
)
nrend <- 0; nfail <- 0
for (i in seq_along(sets)) {
  s <- sets[[i]]
  testServer(crc_app, {
    do.call(session$setInputs, s)
    for (o in outs) {
      r <- tryCatch({ invisible(output[[o]]); "ok" },
                    error=function(e) paste("FAIL:", conditionMessage(e)))
      if (identical(r,"ok")) nrend <<- nrend + 1 else {
        nfail <<- nfail + 1; cat(sprintf("set %d output %s -> %s\n", i, o, r))
      }
    }
    # virtual trial button
    session$setInputs(npop = 20, run_trial = 1)
    for (o in c("vt_tbl","vt_waterfall","vt_km")) {
      r <- tryCatch({ invisible(output[[o]]); "ok" },
                    error=function(e) paste("FAIL:", conditionMessage(e)))
      if (identical(r,"ok")) nrend <<- nrend + 1 else {
        nfail <<- nfail + 1; cat(sprintf("set %d output %s -> %s\n", i, o, r))
      }
    }
  })
  cat("input set", i, "done\n")
}
cat(sprintf("\nTESTSERVER: %d renders OK, %d failures\n", nrend, nfail))
if (nfail > 0) quit(status = 1)
