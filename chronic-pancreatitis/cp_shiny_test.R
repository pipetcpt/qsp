##  Shiny smoke test for cp_shiny_app.R (added at the v2 validation, 2026-12-15).
##  Renders every output under several input states with shiny::testServer.
##      Rscript cp_shiny_test.R
suppressPackageStartupMessages(library(shiny))
app <- shiny::as.shiny.appobj(source("cp_shiny_app.R", local = new.env())$value)

defaults <- list(aet = "as", ydx = 10, drv = 1, aox0 = 1, tend = 24, qalc = FALSE, qsmk = FALSE,
                 pert = 0, ppi = TRUE, pgb = "0", tra = "0", aox = FALSE, ins = 0,
                 proc = "none", eaf = 0, runscn = 0)
states <- list(
  list(label = "default untreated alcoholic smoker", set = list()),
  list(label = "cessation + PERT + pregabalin + surgery + insulin",
       set = list(qalc = TRUE, qsmk = TRUE, pert = 50000, pgb = "300", ins = 0.3, proc = "surg")),
  list(label = "idiopathic, AOX-deficient, antioxidants + tramadol + endoscopy, scenarios",
       set = list(aet = "g", aox0 = 0.6, aox = TRUE, tra = "100", proc = "endo", ydx = 4,
                  runscn = 1)),
  list(label = "alcohol only, late, distal pancreatectomy + antifibrotic, 60 months",
       set = list(aet = "a", ydx = 20, proc = "dp", eaf = 0.5, tend = 60, drv = 1.6))
)
outs <- c("nh", "nhtxt", "pk", "pktab", "pd", "vb_nrs", "vb_cfa", "vb_a1c", "vb_wt",
          "clin", "scntab", "scnplot", "bio", "valtab")

ok <- 0; bad <- 0
for (cs in states) {
  shiny::testServer(app, {
    do.call(session$setInputs, modifyList(defaults, cs$set))
    for (o in outs) {
      if (o %in% c("scntab", "scnplot") && !identical(cs$set$runscn, 1)) next
      r <- tryCatch({ v <- output[[o]]; if (is.null(v)) stop("NULL output"); "ok" },
                    error = function(e) conditionMessage(e))
      if (identical(r, "ok")) ok <<- ok + 1 else { bad <<- bad + 1; cat("FAIL", cs$label, o, ":", r, "\n") }
    }
  })
  cat("state done:", cs$label, "\n")
}
cat(sprintf("\n%d/%d outputs rendered\n", ok, ok + bad))
if (bad > 0) quit(status = 1)
