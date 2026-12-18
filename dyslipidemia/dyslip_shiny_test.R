## Headless test harness for dyslip_shiny_app.R
## Forces every output to render under several input states.
## Run from dyslipidemia/:  Rscript dyslip_shiny_test.R   (exit 0 = all render)
suppressPackageStartupMessages(library(shiny))
env <- new.env()
suppressPackageStartupMessages(sys.source("dyslip_shiny_app.R", envir = env))
srv <- get("server", envir = env)

OUTS <- c("kpis", "t_profile", "p_ldl_main", "p_pk_oral", "p_pk_bio", "t_pk",
          "p_lipids", "t_lipids", "p_risk", "p_pav", "t_endp", "p_cmp", "t_cmp",
          "p_pcsk9", "p_hep", "p_flux", "model_txt", "t_cal")
base <- list(pheno = "Primary hypercholesterolaemia (reference)", ldlr_cap = 1, pcsk9_gof = 1,
             vldl_mult = 1, lpa_mult = 1, h0 = 0.045, statin = "Atorvastatin", atv_dose = "40",
             ros_dose = "20", eze = FALSE, bemp = FALSE, feno = FALSE, pcsk9 = "None",
             years = 1, cmp_var = "LDL")
STATES <- list(
  "default atorvastatin 40" = base,
  "untreated" = modifyList(base, list(statin = "None")),
  "HeFH rosuva 40 + eze + evolocumab Q2W" = modifyList(base, list(ldlr_cap = 0.5, statin = "Rosuvastatin", ros_dose = "40", eze = TRUE, pcsk9 = "Evolocumab 140 mg Q2W", cmp_var = "PAV")),
  "statin intolerant, bempedoic + eze + inclisiran, high Lp(a)" = modifyList(base, list(statin = "None", bemp = TRUE, eze = TRUE, lpa_mult = 4, pcsk9 = "Inclisiran 284 mg (d1, d90, q6m)", years = 3, cmp_var = "LPA")),
  "mixed dyslipidaemia, fenofibrate + alirocumab 75" = modifyList(base, list(vldl_mult = 2, feno = TRUE, pcsk9 = "Alirocumab 75 mg Q2W", cmp_var = "RISK")))
fails <- 0; ok <- 0
for (nm in names(STATES)) {
  cat("---", nm, "\n")
  testServer(srv, {
    do.call(session$setInputs, STATES[[nm]])
    session$setInputs(run = 1, run_all = 1)
    for (o in OUTS) {
      r <- tryCatch({ invisible(output[[o]]); "ok" }, error = function(e) paste("ERROR:", conditionMessage(e)))
      if (r == "ok") ok <<- ok + 1 else { fails <<- fails + 1; cat("  ", o, r, "\n") }
    }
  })
}
cat(sprintf("\n%d/%d outputs rendered\n", ok, ok + fails))
quit(status = if (fails == 0) 0 else 1)
