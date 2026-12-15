## =============================================================================
## CRSwNP Shiny app  -  headless test
##
##   Rscript crsnp_shiny_test.R
##
## Exercises every output of crsnp_shiny_app.R in shiny::testServer across
## several input combinations, then (if a Chromium binary is available) starts
## the real app and screenshots every tab. Exits non-zero if anything fails.
## =============================================================================

suppressPackageStartupMessages({library(shiny); library(ggplot2)})

here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}, error = function(e) getwd())

options(crsnp.no_run = TRUE)
source(file.path(here, "crsnp_shiny_app.R"), local = FALSE)

OUTPUTS <- c("tbl_profile", "p_profile", "p_pk", "p_engage", "p_biology",
             "p_eos", "p_ige", "p_clin", "p_compare", "tbl_compare",
             "tbl_calib", "p_calib", "p_surg", "txt_surg", "p_bio")

CASES <- list(
  list(name = "dupilumab, default phenotype",
       inp = list(arm = "dupilumab", incs = TRUE, weeks = 52,
                  bl_pol = 3.0, bl_eosb = 430, bl_ige = 300, bl_il13 = 60,
                  bl_fib = 0.35, do_stop = FALSE, do_ocs = FALSE, stop_week = 52)),
  list(name = "no treatment, INCS off",
       inp = list(arm = "none", incs = FALSE, weeks = 52,
                  bl_pol = 3.0, bl_eosb = 430, bl_ige = 300, bl_il13 = 60,
                  bl_fib = 0.35, do_stop = FALSE, do_ocs = FALSE, stop_week = 52)),
  list(name = "omalizumab, very high IgE",
       inp = list(arm = "omalizumab", incs = TRUE, weeks = 52,
                  bl_pol = 3.0, bl_eosb = 430, bl_ige = 1400, bl_il13 = 60,
                  bl_fib = 0.35, do_stop = FALSE, do_ocs = FALSE, stop_week = 52)),
  list(name = "benralizumab, withdrawal + OCS burst",
       inp = list(arm = "benralizumab", incs = TRUE, weeks = 78,
                  bl_pol = 4.2, bl_eosb = 900, bl_ige = 120, bl_il13 = 95,
                  bl_fib = 0.70, do_stop = TRUE, stop_week = 40, do_ocs = TRUE)),
  list(name = "tezepelumab, mild phenotype, short follow-up",
       inp = list(arm = "tezepelumab", incs = TRUE, weeks = 12,
                  bl_pol = 1.2, bl_eosb = 110, bl_ige = 25, bl_il13 = 12,
                  bl_fib = 0.05, do_stop = FALSE, do_ocs = FALSE, stop_week = 52)),
  list(name = "mepolizumab, extreme phenotype, 104 weeks",
       inp = list(arm = "mepolizumab", incs = TRUE, weeks = 104,
                  bl_pol = 5.0, bl_eosb = 1200, bl_ige = 1500, bl_il13 = 150,
                  bl_fib = 0.90, do_stop = FALSE, do_ocs = FALSE, stop_week = 52))
)

fails <- character(0); n_ok <- 0L
for (cs in CASES) {
  cat("\n--- case:", cs$name, "---\n")
  testServer(server, {
    do.call(session$setInputs, cs$inp)
    for (o in OUTPUTS) {
      r <- try({
        v <- output[[o]]
        if (is.null(v)) stop("NULL output")
        if (is.character(v) && grepl("error", v, ignore.case = TRUE) &&
            grepl("shiny-output-error", v)) stop("error payload: ", substr(v, 1, 200))
        TRUE
      }, silent = TRUE)
      if (inherits(r, "try-error")) {
        fails <<- c(fails, paste0(cs$name, " / ", o, ": ",
                                  conditionMessage(attr(r, "condition"))))
        cat("  FAIL ", o, "\n")
      } else {
        n_ok <<- n_ok + 1L
        cat("  ok   ", o, "\n")
      }
    }
  })
}

cat("\n==========================================================\n")
cat(sprintf("testServer: %d / %d outputs rendered\n", n_ok,
            length(CASES) * length(OUTPUTS)))
if (length(fails)) {
  cat("FAILURES:\n"); cat(paste0("  ", fails, collapse = "\n"), "\n")
} else {
  cat("All outputs rendered in every case.\n")
}

## ---------------------------------------------------------------------------
## Launch the real app and screenshot each tab, when Chromium is present
## ---------------------------------------------------------------------------
chrome <- Sys.getenv("CHROMIUM_BIN", "/opt/pw-browsers/chromium")
if (file.exists(chrome) && nzchar(Sys.which("node"))) {
  cat("\nLaunching the app for a headless browser check ...\n")
  port <- 7731L
  p <- parallel::mcparallel({
    options(crsnp.no_run = TRUE)
    source(file.path(here, "crsnp_shiny_app.R"), local = FALSE)
    shiny::runApp(shiny::shinyApp(ui, server), port = port, host = "127.0.0.1",
                  launch.browser = FALSE, quiet = TRUE)
  })
  Sys.sleep(25)
  js <- file.path(tempdir(), "shot.js")
  writeLines(sprintf('
const {chromium} = require("playwright");
(async () => {
  const b = await chromium.launch({executablePath: "%s", args: ["--no-sandbox"]});
  const pg = await b.newPage({viewport: {width: 1500, height: 1000}});
  const errs = [];
  pg.on("console", m => { if (m.type() === "error") errs.push(m.text()); });
  await pg.goto("http://127.0.0.1:%d", {waitUntil: "networkidle", timeout: 90000});
  const tabs = await pg.$$("ul.nav-tabs li a");
  for (let i = 0; i < tabs.length; i++) {
    await tabs[i].click();
    await pg.waitForTimeout(5000);
    await pg.screenshot({path: `%s/crsnp_tab_${i+1}.png`});
    console.log("TAB " + (i+1) + " ok");
  }
  console.log("CONSOLE_ERRORS " + errs.length);
  errs.forEach(e => console.log("  " + e));
  await b.close();
})();', chrome, port, tempdir()), js)
  out <- suppressWarnings(system2("node", js, stdout = TRUE, stderr = TRUE))
  cat(paste(out, collapse = "\n"), "\n")
  tools::pskill(p$pid)
  parallel::mccollect(p, wait = FALSE)
} else {
  cat("\n(no Chromium at ", chrome, "  -  browser check skipped)\n", sep = "")
}

quit(status = if (length(fails)) 1L else 0L)
