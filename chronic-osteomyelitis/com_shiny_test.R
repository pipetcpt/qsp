##  Shiny smoke-test for com_shiny_app.R (added at v1.1 validation)
##  Renders every output of the dashboard under several input states with
##  shiny::testServer, so a broken plot or table fails here, not in the browser.
##      Rscript com_shiny_test.R
suppressPackageStartupMessages(library(shiny))
app <- shiny::as.shiny.appobj(source("com_shiny_app.R", local = new.env())$value)

defaults <- list(seq0 = 1.5, aimp0 = 30, perf0 = 0.61, padsev = 0, hostf = 1, egfr0 = 90,
                 drugA = "vancomycin", doseA = 1250, iiA = "0.5", ivA = TRUE,
                 drugB = "rifampicin", doseB = 450, iiB = "0.5", weeks = 6,
                 surg = TRUE, tsurg = 2, deblog = 5.5, seqf = 0.95, imprem = TRUE,
                 flap = 0.2, revasc = FALSE, aloc = 0, tend = 400, go = 0,
                 runscn = 0, runsweep = 0)
states <- list(
  list(label = "default: debridement + vancomycin/rifampicin", set = list()),
  list(label = "no surgery, local beads, no partner", set = list(surg = FALSE, aloc = 2000,
                                                                drugB = "none", doseB = 0)),
  list(label = "DAIR + oral levofloxacin/rif, PAD + revasc", set = list(drugA = "levofloxacin",
        doseA = 750, iiA = "1", ivA = FALSE, imprem = FALSE, deblog = 3, padsev = 0.55,
        revasc = TRUE, weeks = 12, hostf = 0.65)),
  list(label = "linezolid 26 wk, implant-free, scenario+sweep buttons",
       set = list(drugA = "linezolid", doseA = 600, ivA = FALSE, aimp0 = 0, weeks = 26,
                  tend = 600, runscn = 1, runsweep = 1))
)
outs <- c("verdict", "summ", "ovw", "interp", "penexp", "pen", "pk", "pkexp", "bact",
          "bactexp", "kill", "killexp", "bone", "boneexp", "clin", "clinexp", "tox",
          "toxexp", "scntab", "scnplot", "swtab", "swplot", "swexp")

ok <- 0; bad <- 0
for (st in states) {
  shiny::testServer(app, {
    do.call(session$setInputs, modifyList(defaults, st$set))
    for (o in outs) {
      if (o %in% c("scntab", "scnplot", "swtab", "swplot") && !identical(st$set$runscn, 1)) next
      r <- tryCatch({ v <- output[[o]]; if (is.null(v)) stop("NULL output"); "ok" },
                    error = function(e) conditionMessage(e))
      if (identical(r, "ok")) ok <<- ok + 1 else { bad <<- bad + 1; cat("FAIL", st$label, o, ":", r, "\n") }
    }
  })
  cat("state done:", st$label, "\n")
}
cat(sprintf("\n%d/%d outputs rendered\n", ok, ok + bad))
if (bad > 0) quit(status = 1)
