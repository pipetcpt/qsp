## testServer check: renders every output for 8 input sets.  Run: Rscript eoe_shiny_testserver.R
suppressPackageStartupMessages(library(shiny))
app <- shinyAppFile("eoe_shiny_app.R")
outs <- c("profile","pk_plot","pk_tab","path_plot","eos_plot","dsq_plot","end_tab","cmp_plot","cmp_tab","bio_plot","vt_plot","vt_tab","nh_plot","nh_tab")
sets <- list(list(scen="dupqw"), list(scen="bot1", txwk=12, fuwk=24), list(scen="mepo300", dose=2, eos0=200),
             list(scen="fed1", milk=0.9), list(scen="ppi", ppir=1), list(scen="cen360", wt=120, dur=20),
             list(scen="natural", txwk=4, fuwk=0), list(scen="dup_bot", cmp=c("dupqw","dup_bot","elemental")))
n_ok <- 0; n_err <- 0
testServer(app, {
  base <- list(scen="dupqw", txwk=24, fuwk=12, dose=1, eos0=90, eosb0=400, dsq0=35, dur=6, find=0.1, grs=1, ppir=0.6, milk=0.6, wt=75,
               cmp=c("placebo","bot1","dupqw","dupq2w","mepo300","cen360"), nvp=50, vtwk=12, runvt=0)
  for (k in seq_along(sets)) {
    inp <- modifyList(base, sets[[k]]); inp$runvt <- k
    do.call(session$setInputs, inp)
    for (o in outs) {
      r <- tryCatch({ output[[o]]; "ok" }, error = function(e) conditionMessage(e))
      if (r == "ok") n_ok <<- n_ok + 1 else { n_err <<- n_err + 1; cat("set", k, o, ":", r, "\n") }
    }
  }
})
cat("renders ok:", n_ok, " errors:", n_err, "\n")
