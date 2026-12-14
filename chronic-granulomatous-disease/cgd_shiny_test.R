## cgd_shiny_test.R - render every output of cgd_shiny_app.R under shiny::testServer
##   Rscript cgd_shiny_test.R > cgd_shiny_test_output.txt
suppressPackageStartupMessages(library(shiny))
app <- shinyAppFile("cgd_shiny_app.R")
outs <- c("dhr_note", "profile", "profile_plot", "profile_text", "dhr_hist", "mosaic_vs_uniform",
          "dhr_text", "kphi", "kphi_text", "pk_neut", "pk_drug", "pk_summary", "focus_b",
          "focus_b_text", "focus_f", "focus_f_text", "ncrit", "ncrit_tbl", "rates_tbl", "trials",
          "trials_text", "inflam", "inflam_text", "threshold", "threshold_text", "scen_tbl", "scen_plot")
cases <- list(
  base     = list(geno = "X-CGD null (gp91phox-)", f_normal = 0, phi_res = 0, chim = 0, vcn = 0,
                  tmpsmx = FALSE, itra = FALSE, vori = FALSE, ifng = FALSE, pred = FALSE, anak = FALSE,
                  seedB = 0, seedC = 0, days = 180, ido_nox = FALSE),
  triple   = list(tmpsmx = TRUE, itra = TRUE, ifng = TRUE),
  abscess  = list(seedB = 1e4, tmpsmx = TRUE, days = 90),
  asperg   = list(seedC = 1e4, vori = TRUE, ifng = TRUE, seedB = 0, tmpsmx = FALSE, itra = FALSE),
  carrier  = list(f_normal = 0.2, phi_res = 0, vori = FALSE, ifng = FALSE, seedC = 0, pred = TRUE, anak = TRUE),
  hsct     = list(f_normal = 0, chim = 0.6, pred = FALSE, anak = FALSE, ido_nox = TRUE))
ok <- 0; tot <- 0
testServer(app, {
  for (cn in names(cases)) {
    do.call(session$setInputs, cases[[cn]])
    for (o in outs) {
      tot <<- tot + 1
      r <- tryCatch({ v <- output[[o]]; !is.null(v) }, error = function(e) { cat("FAIL", cn, o, conditionMessage(e), "\n"); FALSE })
      if (r) ok <<- ok + 1
    }
    cat(sprintf("case %-8s rates: %s\n", cn, paste(rate_tbl()$Value, collapse = " / ")))
  }
})
cat(sprintf("%d/%d outputs rendered without error\n", ok, tot))
