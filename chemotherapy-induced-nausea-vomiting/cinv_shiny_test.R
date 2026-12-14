## v1.1 headless test (2026-12-14): every output of cinv_shiny_app.R must render
## without error under input sets that exercise every drug, regimen and covariate
## branch.  Run from this directory:  Rscript cinv_shiny_test.R
suppressPackageStartupMessages(library(shiny))
app <- shiny::shinyAppFile("cinv_shiny_app.R")
outs <- c("kpis", "p_endpoints", "t_endpoints", "risknote", "p_pk", "p_occ",
          "p_terms", "p_drive", "p_phase", "p_nausea", "p_ctxbar", "p_bio",
          "p_ddi", "t_ddi", "p_logadd", "t_logadd", "p_fourth", "t_fourth",
          "p_scen", "t_scen", "p_antic", "p_safety", "p_sys", "t_prov",
          "v_tonic", "t_par")
base <- list(chemo = "cisplatin", drugs = c("ond", "dexF"), sex = "1", age = 52,
             alcohol = FALSE, motion = FALSE, prior = FALSE, cyp2d6 = "1",
             cycles = 1, omega = 0.59,
             scens = c("S03_ond_dex", "S04_ond_dex_apr", "S12_quadruplet"))
mk <- function(...) modifyList(base, list(...))
sets <- list(
  default = base,
  none    = mk(drugs = character(0)),
  quad    = mk(drugs = c("pal", "dexC", "apr", "ola10"), chemo = "AC"),
  nepa    = mk(drugs = c("pal", "net", "dexC", "ola5"), sex = "0", age = 70, alcohol = TRUE),
  rol     = mk(drugs = c("gra", "rol", "dexF"), cyp2d6 = "2.5", chemo = "carboplatin"),
  misc    = mk(drugs = c("ond32", "graER", "fos", "mcp", "lor", "dro", "dexF"),
               chemo = "oxaliplatin", motion = TRUE, prior = TRUE),
  cycles  = mk(drugs = c("ond", "dexF"), cycles = 3, chemo = "MEC", omega = 1.2),
  lec     = mk(drugs = c("dexF"), chemo = "LEC", cyp2d6 = "0.1"))
res <- list()
for (nm in names(sets)) {
  testServer(app, {
    do.call(session$setInputs, sets[[nm]])
    session$setInputs(go_scen = 1)
    for (o in outs) {
      r <- tryCatch({ v <- output[[o]]; if (is.null(v)) "NULL" else "ok" },
                    error = function(e) paste("ERROR:", conditionMessage(e)))
      res[[length(res) + 1]] <<- data.frame(set = nm, output = o, status = r)
    }
  })
}
res <- do.call(rbind, res)
print(res[res$status != "ok", ], row.names = FALSE)
cat(sprintf("\n%d/%d outputs rendered (%d input sets x %d outputs)\n",
            sum(res$status == "ok"), nrow(res), length(sets), length(outs)))
