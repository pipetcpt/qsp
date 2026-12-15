## Shiny smoke test for cpn_shiny_app.R (v2 validation, 2026-12-15).
## Renders every output under several input states with shiny::testServer.
##     Rscript cpn_shiny_test.R
suppressPackageStartupMessages(library(shiny))
app <- shiny::as.shiny.appobj(source("cpn_shiny_app.R", local = new.env())$value)

defaults <- list(vurg = 0, delay = 2, abx = "cip7", ppx = "none", ppxm = 12,
                 resist = FALSE, obstr = FALSE, diab = FALSE, acei = FALSE,
                 scar0 = 0, tend = 24, runscn = 0)
states <- list(
  list(label = "adult, cipro 7 d, no reflux", set = list()),
  list(label = "VUR IV child, TMP-SMX prophylaxis, delayed therapy",
       set = list(vurg = 4, delay = 6, ppx = "tmp", ppxm = 24)),
  list(label = "resistant strain, obstruction, diabetes, untreated",
       set = list(abx = "none", resist = TRUE, obstr = TRUE, diab = TRUE, tend = 6)),
  list(label = "established scar on an ACE inhibitor, 10 years, scenarios",
       set = list(scar0 = 50, acei = TRUE, tend = 120, abx = "tmp14",
                  ppx = "nitro", runscn = 1))
)
outs <- c("nh", "nhtab", "vb_gfr", "vb_scar", "vb_crp", "vb_rec", "pk", "pktab",
          "pd", "pdtab", "clin", "prog", "bio", "rec", "vptab", "valtab",
          "scntab", "scnplot")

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
