## Headless test harness for egpa_shiny_app.R
## Forces every output to render under several input states.
## Run from egpa/:  Rscript egpa_shiny_test.R   (exit 0 = all render)
suppressPackageStartupMessages(library(shiny))
env <- new.env()
suppressPackageStartupMessages(sys.source("egpa_shiny_app.R", envir = env))
srv <- get("server", envir = env)

OUTS <- c("kpis", "t_profile", "p_bvas_main", "p_pk_gc", "p_pk_bio", "t_pk", "p_eos", "t_eos",
          "p_endp", "t_endp", "p_cmp", "t_cmp", "p_bio1", "p_bio2", "t_trial", "p_trial",
          "model_txt", "t_cal")
base <- list(pheno = names(env$PHENOTYPES)[1], dz = 6, fchr = 0.3, anca = FALSE, da = 1, card = 0,
             a13 = 0.45, ec50 = 40, pred0 = 60, taper = "BVAS-driven (taper + rescue)", floor = 5,
             bio = "None", rtx = FALSE, cyc = FALSE, years = 2, cmp_var = "BVAS", vp_n = 200)
STATES <- list(
  "default: prednisone 60 mg adaptive" = base,
  "untreated" = modifyList(base, list(pred0 = 0, taper = "Fixed exponential taper", floor = 0)),
  "mepolizumab 300 + prednisone" = modifyList(base, list(bio = "Mepolizumab 300 mg q4w", cmp_var = "EOSB")),
  "ANCA+ rituximab + cyclophosphamide, 4 y" = modifyList(base, list(anca = TRUE, rtx = TRUE, cyc = TRUE, years = 4, cmp_var = "ANCA")),
  "cardiac, benralizumab, fixed taper" = modifyList(base, list(card = 1, dz = 9, bio = "Benralizumab 30 mg q4w",
                                                               taper = "Fixed exponential taper", cmp_var = "NIS")))
fails <- 0; ok <- 0
for (nm in names(STATES)) {
  cat("---", nm, "\n")
  testServer(srv, {
    do.call(session$setInputs, STATES[[nm]])
    session$setInputs(run = 1, run_all = 1, run_trial = 1)
    for (o in OUTS) {
      r <- tryCatch({ invisible(output[[o]]); "ok" }, error = function(e) paste("ERROR:", conditionMessage(e)))
      if (r == "ok") ok <<- ok + 1 else { fails <<- fails + 1; cat("  ", o, r, "\n") }
    }
  })
}
cat(sprintf("\n%d/%d outputs rendered\n", ok, ok + fails))
quit(status = if (fails == 0) 0 else 1)
