##  Shiny smoke test for cml_shiny_app.R: renders every output under several
##  input states with shiny::testServer.      Rscript cml_shiny_test.R
suppressPackageStartupMessages({library(shiny); library(ggplot2)})
source("cml_mrgsolve_model.R", local = TRUE)   # for CML_SCENARIOS names below
app <- shiny::as.shiny.appobj(source("cml_shiny_app.R", local = new.env())$value)
defaults <- list(wbc0 = 100, pot = 1, imm = 1, fr0 = "0", scn = "Imatinib 400 mg QD", years = 6,
                 cmp = c("Imatinib 400 mg QD", "Nilotinib 300 mg BID"),
                 vpreg = "Imatinib 400 mg QD", vpn = 100, tfrreg = "Imatinib 400 mg QD", tfry = 7.5, tfrn = 100)
states <- list(
  list(label = "default imatinib", set = list()),
  list(label = "untreated, high WBC, 12 y", set = list(scn = "Untreated (natural history)", wbc0 = 300, years = 12)),
  list(label = "T315I 1e-2, switch scenario", set = list(fr0 = "1e-2",
       scn = "Imatinib, T315I subclone -> asciminib 200 mg BID at 2 y")),
  list(label = "insensitive patient, all scenarios, dasatinib VP", set = list(pot = 15, imm = 0.2,
       cmp = names(CML_SCENARIOS), vpreg = "Dasatinib 100 mg QD", tfrreg = "Nilotinib 300 mg BID", tfry = 4)),
  list(label = "TFR scenario, asciminib VP", set = list(scn = "Imatinib 6 y then stop (TFR attempt)", years = 10,
       vpreg = "Asciminib 200 mg BID", tfrreg = "Asciminib 40 mg BID", tfry = 3))
)
outs <- c("t_profile", "p_untreated", "p_pk", "p_pd", "p_is", "t_endpoint", "p_wbc", "p_pfs", "p_scen", "t_scen",
          "p_lsc", "p_imm", "p_res", "p_norm", "p_vp_is", "p_vp_cum", "t_vp", "p_tfr_km", "p_tfr_is", "t_tfr",
          "p_valid", "t_valid")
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
