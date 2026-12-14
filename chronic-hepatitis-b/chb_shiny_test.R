## =====================================================================
## CHB Shiny app — headless check
## Rscript chb_shiny_test.R  ->  chb_shiny_test_output.txt
## Exercises every output in shiny::testServer under several regimens.
## =====================================================================
setwd(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))))
suppressPackageStartupMessages({ library(shiny); library(testthat) })

LOG <- file("chb_shiny_test_output.txt", open = "wt")
say <- function(...) { cat(..., "\n", file = LOG); cat(..., "\n"); flush(LOG) }
say("CHB Shiny app test —", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"))
say("shiny", as.character(packageVersion("shiny")), "| R", as.character(getRversion()))

app <- "chb_shiny_app.R"
## names of the population scenarios, taken from the app source
SCEN <- local({ e <- new.env(); source("chb_shiny_app.R", local = e, chdir = TRUE); names(e$scenario_defs) })
outputs <- c("setpoint", "regimen_txt", "pk_plot", "pk_table", "viral_plot", "immune_plot",
             "clin_plot", "clin_table", "scen_plot", "scen_table", "bio_plot", "bio_pred", "anchors")

regimens <- list(
  list(name = "HBeAg+ on entecavir",        set = list(pheno = "eplus", nuc = "ETV", peg = FALSE, kd = "None", years = 5)),
  list(name = "HBeAg+ on Peg-IFN only",     set = list(pheno = "eplus", nuc = "None", peg = TRUE, kd = "None", years = 3)),
  list(name = "HBeAg- NUC + siRNA",         set = list(pheno = "eneg", nuc = "TDF", peg = FALSE, kd = "GalNAc-siRNA 100 mg q4w", years = 6)),
  list(name = "HBeAg- NUC + ASO + Peg-IFN", set = list(pheno = "eneg", nuc = "TAF", peg = TRUE, kd = "ASO 300 mg weekly", years = 5)),
  list(name = "No treatment",               set = list(pheno = "eneg", nuc = "None", peg = FALSE, kd = "None", years = 10))
)

ok <- 0; bad <- 0
for (r in regimens) {
  say("\n--", r$name, "--")
  testServer(app, {
    do.call(session$setInputs, r$set)
    session$setInputs(npop = 60, scen = SCEN[c(1, 4, 7)], run_pop = 1)
    session$flushReact()
    for (o in outputs) {
      v <- tryCatch({ x <- output[[o]]; if (is.null(x)) "NULL" else "ok" },
                    error = function(e) paste("ERROR:", conditionMessage(e)))
      ## a validate() message is a deliberate user-facing note, not a failure
      if (identical(v, "ok")) { ok <<- ok + 1
      } else if (grepl("chb_validate.R|Select at least one", v)) { ok <<- ok + 1; v <- paste("ok (note)", sub("^ERROR: ", "", v))
      } else { bad <<- bad + 1 }
      say(sprintf("   %-14s %s", o, v))
    }
  })
}
say(sprintf("\n%d/%d outputs rendered, %d failures", ok, ok + bad, bad))
if (bad > 0) say("FAIL") else say("PASS")
close(LOG)
if (bad > 0) quit(status = 1)
