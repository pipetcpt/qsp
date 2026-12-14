##  Shiny smoke-test for ins_shiny_app.R
##  Renders every output of the chronic-insomnia dashboard under several input
##  states with shiny::testServer, so that a broken plot or table fails here
##  instead of in the browser.
##      Rscript ins_shiny_test.R
suppressPackageStartupMessages({library(shiny); library(ggplot2)})

app <- shiny::as.shiny.appobj(source("ins_shiny_app.R", local = new.env())$value)

## In the browser every input has a value; testServer leaves unset inputs NULL,
## so each state starts from the full default set.
defaults <- list(pheno = "chronic_insomnia", A0 = 0.85, TIB0 = 8.8, WAKET = 7,
                 TSTNEED = 450, PAIN = 0, VMS = 0, STR0 = 0,
                 drug = "없음 (none)", dose = 0, txweeks = 12, bedhour = 22,
                 CYP3A = 1, cbti = FALSE, cbtiday = 1, blt = FALSE, caf = 0,
                 etoh = 0, luxeve = 120, weeks = 4)

states <- list(
  list(label = "default chronic insomnia",
       set = list(pheno = "chronic_insomnia", drug = "없음 (none)", weeks = 4)),
  list(label = "daridorexant 50 mg",
       set = list(pheno = "chronic_insomnia", drug = "다리도렉산트 Daridorexant",
                  dose = 50, weeks = 4)),
  list(label = "CBT-I, elderly, bright light",
       set = list(pheno = "elderly", drug = "멜라토닌 Melatonin", dose = 2,
                  cbti = TRUE, blt = TRUE, weeks = 4)),
  list(label = "caffeine + alcohol, delayed phase",
       set = list(pheno = "delayed_phase", drug = "없음 (none)", caf = 200,
                  etoh = 40, weeks = 3))
)

plots <- c("p_arousal","p_hpa","p_night","p_switch","p_drivecomp","p_phi","p_mel",
           "p_temp","p_light","p_pk","p_occ","p_metrics","p_stage","p_stagepct",
           "p_naw","p_loop","p_tib","p_isi","p_subj","p_safety","p_conseq")
tables <- c("t_profile","t_weekly","t_endpoint")

ok <- 0; bad <- 0
for (st in states) {
  shiny::testServer(app, {
    do.call(session$setInputs, modifyList(defaults, st$set))
    session$setInputs(run = 1)
    for (o in c(plots, tables)) {
      r <- try(output[[o]], silent = TRUE)
      if (inherits(r, "try-error")) {
        bad <<- bad + 1; cat("FAIL", st$label, o, "\n", as.character(r))
      } else ok <<- ok + 1
    }
  })
  cat(sprintf("  %-34s ok so far %d, failed %d\n", st$label, ok, bad))
}

## scenario-comparison tab (tab 9) once
shiny::testServer(app, {
  session$setInputs(pheno = "chronic_insomnia", weeks = 2,
                    scen = names(ins_scenarios())[c(1, 13)])
  session$setInputs(runscen = 1)
  for (o in c("p_scen", "t_scen")) {
    r <- try(output[[o]], silent = TRUE)
    if (inherits(r, "try-error")) { bad <<- bad + 1; cat("FAIL tab9", o, "\n") } else ok <<- ok + 1
  }
})

cat(sprintf("\n%d/%d outputs rendered, %d failed\n", ok, ok + bad, bad))
if (bad > 0) quit(status = 1)
