## cpp_shiny_test.R — renders every output of cpp_shiny_app.R under several input sets (shiny::testServer)
## Run from central-precocious-puberty/:  Rscript cpp_shiny_test.R
suppressPackageStartupMessages(library(shiny))
app <- shinyAppFile("cpp_shiny_app.R")
outs <- c("tbl_profile", "plt_mk_sweep", "plt_pk", "plt_hpg", "plt_growth", "tbl_endpoints",
          "plt_height", "plt_signflip", "tbl_signflip", "plt_monitor", "tbl_monitor",
          "plt_forms", "tbl_forms", "plt_biomarker", "plt_safety")
base <- list(sex = "F", mk0 = 0.40, ht0 = 108, ba0 = 5, mas = FALSE, lesion = FALSE,
             drug = "leup3m", start = 7.4, dur = 5, late = 1, ai = FALSE, ai_potent = FALSE,
             gh = FALSE, tam = FALSE, cavd = FALSE, years = 16.5)
mod <- function(...) modifyList(base, list(...))
sets <- list(
  base,
  mod(drug = "none"),
  mod(drug = "hist", dur = 3),
  mod(drug = "naf", late = 1.5, gh = TRUE, cavd = TRUE),
  mod(drug = "antag", start = 9.5, dur = 2),
  mod(sex = "M", drug = "leup1m", start = 8, ai = TRUE, years = 18),
  mod(mas = TRUE, drug = "trip6m", ai = TRUE, ai_potent = TRUE, tam = TRUE, start = 6),
  mod(lesion = TRUE, mk0 = 1.0, drug = "leup3mH", ht0 = 100, ba0 = 6.5, years = 10))
ok <- 0; fail <- 0
testServer(app, {
  for (k in seq_along(sets)) {
    do.call(session$setInputs, c(sets[[k]], list(go = k)))
    for (o in outs) {
      r <- tryCatch({ v <- output[[o]]; !is.null(v) },
                    error = function(e) { message("set ", k, " ", o, ": ", conditionMessage(e)); FALSE })
      if (isTRUE(r)) ok <<- ok + 1 else { fail <<- fail + 1; message("FAIL set ", k, " ", o) }
    }
  }
})
cat(sprintf("Shiny testServer: %d/%d outputs rendered\n", ok, ok + fail))
