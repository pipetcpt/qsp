## v1.1 headless test: every output of chg_shiny_app.R must render without error
## under the default inputs and under a second, non-default input set.
## Run from this directory:  Rscript chg_shiny_test.R
suppressPackageStartupMessages(library(shiny))
app <- shiny::shinyAppFile("chg_shiny_app.R")
outs <- c("p_profile","t_profile","p_pk","v_pk","p_para","h_para","p_cure","h_cure",
          "p_pcr","h_pcr","p_imm","p_myo","p_arr","h_arr","p_end","t_end","p_trial",
          "t_trial","p_paf","h_paf","p_age","t_age","p_safe","h_safe","p_gi")
sets <- list(
  default = list(susc=0.55, age0=30, horizon=40, strain="1", gitrop=1, drug="benznidazole",
                 tstart=25, dose=300, ddays=60, weekly=FALSE, sterile=TRUE, acei=FALSE,
                 mra=FALSE, carv=FALSE, amio=FALSE, icd=FALSE, oac=FALSE, afib=FALSE),
  alt     = list(susc=1.0, age0=10, horizon=30, strain="8", gitrop=3, drug="posaconazole",
                 tstart=5, dose=800, ddays=90, weekly=FALSE, sterile=FALSE, acei=TRUE,
                 mra=TRUE, carv=TRUE, amio=TRUE, icd=TRUE, oac=TRUE, afib=TRUE))
res <- list()
for (nm in names(sets)) {
  testServer(app, {
    do.call(session$setInputs, sets[[nm]])
    for (o in outs) {
      r <- tryCatch({ v <- output[[o]]; if (is.null(v)) "NULL" else "ok" },
                    error = function(e) paste("ERROR:", conditionMessage(e)))
      res[[length(res)+1]] <<- data.frame(set = nm, output = o, status = r)
    }
  })
}
res <- do.call(rbind, res)
print(res, row.names = FALSE)
cat(sprintf("\n%d/%d outputs rendered\n", sum(res$status == "ok"), nrow(res)))
