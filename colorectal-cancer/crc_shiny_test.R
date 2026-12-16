## =============================================================================
## Headless test of the CRC QSP Shiny app.
##
##   Rscript crc_shiny_test.R
##
## Exercises every output in shiny::testServer (so a broken renderer fails
## here rather than silently showing an empty box), then launches the real app
## and checks that it serves HTML.
## =============================================================================

suppressPackageStartupMessages({ library(shiny) })

HERE <- dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
if (is.na(HERE) || !nzchar(HERE)) HERE <- "."
APP <- file.path(HERE, "crc_shiny_app.R")

ok <- 0L; bad <- 0L
report <- function(name, expr) {
  v <- tryCatch({ force(expr); "PASS" },
                error = function(e) paste("FAIL:", conditionMessage(e)))
  if (identical(v, "PASS")) ok <<- ok + 1L else bad <<- bad + 1L
  cat(sprintf("  %-26s %s\n", name, v))
}

cat("=== CRC Shiny app test ===\n")
app <- shiny::as.shiny.appobj(source(APP, local = new.env())$value)

OUTPUTS <- c("eligibility", "pk_fu", "pk_ox", "pk_mab", "pk_occ", "pk_tbl",
             "pd_sld", "pd_cells", "pd_rfrac", "pd_teff", "pd_perf",
             "vb_bor", "vb_best", "vb_pfs", "vb_nadir", "clin_pct", "trial_tbl",
             "cmp_sld", "cmp_cea", "cmp_tbl",
             "bm_cea", "bm_ct", "bm_vegf", "bm_tbl",
             "tox_anc", "tox_tbl",
             "pop_wf", "pop_spag", "pop_tbl")

cat("\n-- every output renders (testServer) --\n")
testServer(app, {
  session$setInputs(bsa = 1.73, wt = 70, sld0 = 35, tvdt = 110,
                    ras = "1", msi = "0", ugt = FALSE, dpd = FALSE,
                    regimen = "FOLFOX", ncyc = 12, months = 18,
                    cmp = c("none", "FOLFOX", "FOLFOX_BEV"),
                    npop = 25, vmonths = 18,
                    run = 1, runcmp = 1, runpop = 1)
  for (o in OUTPUTS) {
    local({
      nm <- o
      report(nm, {
        val <- output[[nm]]
        if (is.null(val)) stop("output is NULL")
        val
      })
    })
  }
})

cat("\n-- molecular gates behave as the model requires --\n")
testServer(app, {
  session$setInputs(bsa = 1.73, wt = 70, sld0 = 35, tvdt = 110,
                    ras = "0", msi = "0", ugt = FALSE, dpd = FALSE,
                    regimen = "FOLFIRI_CTX", ncyc = 12, months = 18, run = 1)
  mt <- min(sim()$SLD)
  session$setInputs(ras = "1", run = 2)
  wt <- min(sim()$SLD)
  report("cetuximab inert if RAS mut", if (wt < mt) TRUE else
         stop(sprintf("wild type %.2f not below mutant %.2f", wt, mt)))

  session$setInputs(regimen = "PEMBRO", msi = "0", run = 3)
  mss <- min(sim()$SLD)
  session$setInputs(msi = "1", run = 4)
  msih <- min(sim()$SLD)
  report("pembrolizumab needs MSI-H", if (msih < mss * 0.9) TRUE else
         stop(sprintf("MSI-H %.2f vs MSS %.2f", msih, mss)))
})

cat("\n-- app starts and serves HTML --\n")
report("runApp serves a page", {
  p <- 7788
  pid <- parallel::mcparallel(
    shiny::runApp(APP, port = p, host = "127.0.0.1", launch.browser = FALSE,
                  quiet = TRUE))
  on.exit(tools::pskill(pid$pid), add = TRUE)
  html <- NULL
  for (i in 1:40) {
    Sys.sleep(1.5)
    html <- tryCatch(paste(readLines(sprintf("http://127.0.0.1:%d/", p),
                                     warn = FALSE), collapse = "\n"),
                     error = function(e) NULL)
    if (!is.null(html) && nzchar(html)) break
  }
  if (is.null(html) || !grepl("CRC QSP", html, fixed = TRUE))
    stop("app did not serve the dashboard")
  cat(sprintf("     served %d bytes of HTML\n", nchar(html)))
  TRUE
})

cat(sprintf("\n=== %d passed, %d failed ===\n", ok, bad))
quit(status = if (bad > 0) 1 else 0)
