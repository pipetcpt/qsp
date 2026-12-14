##  cin_shiny_test.R — renders every output of cin_shiny_app.R in shiny::testServer
##  Run from this directory:  Rscript cin_shiny_test.R > cin_shiny_test_output.txt
suppressMessages({library(shiny)})
app_env <- new.env()
src <- readLines("cin_shiny_app.R"); src <- src[!grepl("^shinyApp\\(", src)]
suppressMessages(eval(parse(text = src), envir = app_env))
outs <- c("cyc_tbl","course_tbl","pk_plot","tmdd_plot","anc_plot","dsn_plot","chain_plot",
          "pool_plot","output_plot","func_plot","infect_plot","lineage_plot","lineage_tbl",
          "rdi_plot","rdi_tbl","cmp_plot","cmp_tbl")
cases <- list(
  default = list(),
  peg_3cyc = list(regimen = "docetaxel100", n_cycles = 3, gcsf = "pegfilgrastim"),
  EP_tril  = list(regimen = "EP", tril = TRUE, dex = TRUE, abx = TRUE,
                  cmp = c("no support","trilaciclib","filgrastim d2-11","dose 60%")),
  ddAC_eflapeg = list(regimen = "ddAC", n_cycles = 6, gcsf = "eflapegrastim", reserve = 0.6),
  GCb_filg = list(regimen = "GCb", gcsf = "filgrastim", gcsf_days = 14, gfr = 40))
base <- list(regimen = "CAE", n_cycles = 1, dose_mult = 1, gcsf = "none", gcsf_start = 24,
             gcsf_days = 10, tril = FALSE, dex = FALSE, abx = FALSE, bsa = 1.75, wt = 70,
             gfr = 90, anc0 = 5, plt0 = 250, hb0 = 13.5, reserve = 1, sens = 1, mttmult = 1,
             gammult = 1, cmp = c("no support", "pegfilgrastim d2", "dose 80%"))
nerr <- 0
for (nm in names(cases)) {
  inp <- modifyList(base, cases[[nm]])
  testServer(app_env$server, {
    do.call(session$setInputs, inp)
    for (o in outs) {
      r <- tryCatch({ v <- output[[o]]; "ok" }, error = function(e) paste("ERROR:", conditionMessage(e)))
      if (r != "ok") { nerr <<- nerr + 1; cat(nm, o, r, "\n") }
    }
    df <- sim()
    cat(sprintf("%-13s %d outputs rendered; nadir ANC %.3f, DSN %.2f d, P(FN) %.3f, min PLT %.0f\n",
                nm, length(outs), min(df$ANC), max(df$DSN_D), max(df$P_FN), min(df$PLT)))
  })
}
cat("output errors:", nerr, "\n")
