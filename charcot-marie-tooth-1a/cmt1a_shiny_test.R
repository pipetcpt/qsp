## v1.1 headless test (2026-12-14): every output of cmt1a_shiny_app.R must
## render without error under several input sets that exercise every
## therapy branch. Run from this directory:  Rscript cmt1a_shiny_test.R
suppressPackageStartupMessages(library(shiny))
app <- shiny::shinyAppFile("cmt1a_shiny_app.R")
outs <- c("summary","snap","p_dose","p_sc","p_marg","p_res","p_clin","p_bio",
          "p_win","p_pk","tbl_trial","p_trial")
base <- list(cn = 3, htf = 1, modf = 1, drug = "none", olidose = 20, aadose = 4000,
             pxtlev = 2, hdidose = 30, tstart = 30, tstop = 80, preg = FALSE, maxage = 70)
mk <- function(...) modifyList(base, list(...))
sets <- list(
  default = base,
  oli     = mk(drug = "oli", olidose = 40, tstart = 10),
  aa      = mk(drug = "aa", aadose = 1500, tstart = 25, maxage = 50),
  pxt     = mk(drug = "pxt", pxtlev = 1, tstart = 40, tstop = 45),
  hdi     = mk(drug = "hdi", cn = 2, htf = 1.15),
  nt3     = mk(drug = "nt3", cn = 4, modf = 1.6, tstart = 5),
  ex      = mk(drug = "ex", cn = 1, preg = TRUE, maxage = 40),
  vcr     = mk(drug = "vcr", tstart = 20, htf = 0.88, modf = 0.7))
res <- list()
for (nm in names(sets)) {
  testServer(app, {
    do.call(session$setInputs, sets[[nm]])
    session$setInputs(go = 1)
    for (o in outs) {
      r <- tryCatch({ v <- output[[o]]; if (is.null(v)) "NULL" else "ok" },
                    error = function(e) paste("ERROR:", conditionMessage(e)))
      res[[length(res) + 1]] <<- data.frame(set = nm, output = o, status = r)
    }
  })
}
res <- do.call(rbind, res)
print(res[res$status != "ok", ], row.names = FALSE)
cat(sprintf("\n%d/%d outputs rendered (%d input sets x %d outputs)\n",
            sum(res$status == "ok"), nrow(res), length(sets), length(outs)))
