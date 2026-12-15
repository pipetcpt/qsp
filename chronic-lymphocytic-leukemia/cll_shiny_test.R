##  Shiny smoke test for cll_shiny_app.R: renders every output under several
##  input states with shiny::testServer.      Rscript cll_shiny_test.R
suppressPackageStartupMessages({library(shiny); library(ggplot2)})
app <- shiny::as.shiny.appobj(source("cll_shiny_app.R", local = new.env())$value)
defaults <- list(alc0 = 50, fln = 2.4, fbm = 1.6, ldt = 365, kvm = 1, fr0 = "0",
                 reg = "Venetoclax + obinutuzumab (12 cycles)", years = 4,
                 cmp = c("Ibrutinib continuous", "Venetoclax + obinutuzumab (12 cycles)"))
states <- list(
  list(label = "default VenO", set = list()),
  list(label = "ibrutinib, resistant clone 1e-2, 8 y", set = list(reg = "Ibrutinib continuous", fr0 = "1e-2", years = 8)),
  list(label = "bulky low-ALC, ven no ramp", set = list(alc0 = 10, fln = 8, reg = "Venetoclax 400 mg, no ramp", years = 1)),
  list(label = "watch & wait, all regimens compared", set = list(reg = "Watch & wait", cmp = c(
    "Watch & wait", "Ibrutinib continuous", "Venetoclax continuous", "Obinutuzumab x6",
    "Venetoclax + obinutuzumab (12 cycles)", "Ibrutinib + venetoclax (CAPTIVATE)", "Venetoclax 400 mg, no ramp"))),
  list(label = "insensitive (kV x0.25), I+V", set = list(kvm = 0.25, reg = "Ibrutinib + venetoclax (CAPTIVATE)"))
)
outs <- c("t_profile", "p_burden0", "p_pk", "p_pd", "p_alc", "p_ln", "p_mrd", "t_endpoint", "p_scen", "t_scen",
          "p_anc", "p_ua", "p_nb", "p_bm", "p_vp_mrd", "p_vp_pfs", "t_vp", "p_valid", "t_valid")
ok <- 0; bad <- 0
for (st in states) {
  shiny::testServer(app, {
    do.call(session$setInputs, modifyList(defaults, st$set))
    for (o in outs) {
      r <- tryCatch({ v <- output[[o]]; if (is.null(v)) stop("NULL output"); "ok" },
                    error = function(e) conditionMessage(e))
      if (identical(r, "ok")) ok <<- ok + 1 else { bad <<- bad + 1; cat("FAIL", st$label, o, ":", r, "\n") }
    }
  })
  cat("state done:", st$label, "\n")
}
cat(sprintf("\n%d/%d outputs rendered\n", ok, ok + bad))
if (bad > 0) quit(status = 1)
