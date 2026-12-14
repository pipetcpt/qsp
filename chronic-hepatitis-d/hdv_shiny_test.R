## Exercise every output of hdv_shiny_app.R under shiny::testServer.
## Run:  Rscript hdv_shiny_test.R
suppressMessages({library(shiny); library(mrgsolve); library(ggplot2)
                  library(dplyr); library(tidyr)})

app <- shiny::shinyAppFile("hdv_shiny_app.R")
OUTS <- c("about","ba_dose","ba_tab","ba_time","ceiling","cmp_plot","cmp_tab",
          "dec_scatter","dec_time","dec_txt","ep_plot","ep_tab","floorbar",
          "occ_txt","out_alt","out_fib","out_hcc","out_plt","patient_txt",
          "pk_blv","pk_ifn","pk_lnf","pk_occ","pools","sens_tab","vir_intra",
          "vir_serum")

## testServer does not initialise inputs from the UI, so every input is given
## its UI default here and each case then overrides what it needs.
DEFAULTS <- list(
  lgvd0 = 5.5, lgsag0 = 3.85, id0 = 0.10, alt0 = 110, altbase = 42,
  fib0 = 2, nuc = TRUE, dimm = 0.02636, dhep = 0.004, ccmult = 1.0,
  phint = 0.5, kcure = 0.002, blv = 2, ifn = 0, lam = FALSE, lnf = 0,
  rtv = 100, sir = 0, txwk = 48, horiz = 96, perfect = TRUE,
  cmp = c("none", "blv2", "blv10", "ifn", "blvifn", "lnf"), cmp_y = "dlog")

CASES <- list(
  list(name = "default", set = list()),
  list(name = "BLV 10 mg + peg-IFN, stop at 48 wk",
       set = list(blv = 10, ifn = 180, txwk = 48, horiz = 72)),
  list(name = "lonafarnib/ritonavir + siRNA, severe patient",
       set = list(blv = 0, lnf = 50, rtv = 100, sir = 200,
                  lgvd0 = 7.0, alt0 = 250, fib0 = 5, id0 = 0.25)),
  list(name = "peg-IFN lambda, perfect entry block, no NUC",
       set = list(lam = TRUE, perfect = TRUE, nuc = FALSE, ifn = 180))
)

ok <- 0; bad <- 0
for (cs in CASES) {
  testServer(app, {
    inp <- modifyList(DEFAULTS, cs$set)
    do.call(session$setInputs, inp)
    session$flushReact()
    for (o in OUTS) {
      r <- try(output[[o]], silent = TRUE)
      if (inherits(r, "try-error") || is.null(r)) {
        cat(sprintf("  FAIL  %-28s %s\n", o, cs$name)); bad <<- bad + 1
      } else ok <<- ok + 1
    }
  })
  cat(sprintf("  case OK: %s\n", cs$name))
}
cat(sprintf("\n%d outputs rendered, %d failures over %d cases\n",
            ok, bad, length(CASES)))
if (bad > 0) quit(status = 1)
