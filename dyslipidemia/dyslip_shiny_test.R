# =============================================================================
# Headless check of dyslip_shiny_app.R
#
# Starts the dashboard on a local port, drives it with Playwright/Chromium,
# visits every tab under three regimens (default, everything on, nothing on),
# and fails if any output renders a Shiny error, any page JavaScript error is
# raised, or any HTTP response is 400 or worse.
#
# Run:  Rscript dyslip_shiny_test.R
# Needs: node with playwright, chromium (both present in the CCR container).
#
# The v1 app never reached this stage: shinyAppFile() threw
# "could not find function icon_text" because the UI called that helper 328
# lines before it was defined.
# =============================================================================

PORT <- as.integer(Sys.getenv("DYSLIP_TEST_PORT", "7788"))
here <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)),
                 error = function(e) getwd())
app  <- file.path(here, "dyslip_shiny_app.R")
shots <- file.path(tempdir(), "dyslip_shots")
dir.create(shots, showWarnings = FALSE, recursive = TRUE)

stopifnot(file.exists(app))

cat("1. Does the app object build at all?\n")
suppressPackageStartupMessages(library(shiny))
obj <- try(shiny::shinyAppFile(app), silent = TRUE)
if (inherits(obj, "try-error")) {
  cat("FAIL: the app does not load.\n"); cat(as.character(obj)); quit(status = 1)
}
cat("   ok, shinyAppFile() returned a shiny.appobj\n\n")

cat("2. Starting the app on port", PORT, "\n")
log <- file.path(tempdir(), "dyslip_shiny.log")
srv <- processx::process$new(
  "Rscript",
  c("-e", sprintf('shiny::runApp("%s", port=%d, host="127.0.0.1", launch.browser=FALSE)',
                  app, PORT)),
  stdout = log, stderr = "2>&1")
on.exit(try(srv$kill(), silent = TRUE), add = TRUE)

ok <- FALSE
for (i in 1:60) {
  Sys.sleep(2)
  r <- try(suppressWarnings(
    readLines(sprintf("http://127.0.0.1:%d/", PORT), n = 1, warn = FALSE)),
    silent = TRUE)
  if (!inherits(r, "try-error")) { ok <- TRUE; break }
}
if (!ok) { cat("FAIL: the app never started.\n"); cat(readLines(log), sep = "\n")
           quit(status = 1) }
cat("   ok, the app answers on port", PORT, "\n\n")

cat("3. Driving the dashboard in headless Chromium\n")
js <- file.path(tempdir(), "dyslip_drive.js")
writeLines(readLines(file.path(here, "dyslip_shiny_test.js")), js)
res <- system2("node", js, stdout = TRUE, stderr = TRUE,
               env = c(sprintf("APP_URL=http://127.0.0.1:%d", PORT),
                       sprintf("SHOT_DIR=%s", shots)))
cat(paste(res, collapse = "\n"), "\n")
status <- attr(res, "status")
if (is.null(status)) status <- 0
cat("\nScreenshots in", shots, "\n")
cat(if (status == 0) "SHINY CHECK: PASS\n" else "SHINY CHECK: FAIL\n")
quit(status = status)
