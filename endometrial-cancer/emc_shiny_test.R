## =====================================================================
##  emc_shiny_test.R — Shiny app regression test
##  2026-12-18 · Claude Code · claude-opus-5-5
## ---------------------------------------------------------------------
##  Renders every output of emc_shiny_app.R under 9 input combinations
##  that between them exercise all 8 regimens, all 4 molecular classes,
##  the TMB override, B2M loss, HER2 amplification +/- trastuzumab, the
##  all-class comparison mode and the slider end-stops.
##
##  v1 failed 32/342 here: mrgsolve exports its own req() and is attached
##  AFTER shiny, so the bare req() guarding the comparison tab dispatched
##  to mrgsolve::req and errored on a logical, taking out all four
##  outputs of that tab in every case that did not use all-class mode.
##
##  Run with:  Rscript emc_shiny_test.R
## =====================================================================
suppressMessages(library(shiny))
app <- source("emc_shiny_app.R")$value
outs <- c("vb_class","vb_tmb","vb_immun","vb_excl","vb_nadir","vb_best","vb_surv","vb_anc",
 "p_hill","t_classes","t_baseline","p_pk_chemo","p_pk_io","p_pk_len","p_pk_endo",
 "p_e2","p_er","p_pr","p_pi3k","p_pd1","p_neo","p_sbp","p_tum","t_response","p_clones",
 "p_angio","p_tcell","p_supp","p_surv","p_bio","p_anc","p_cmp_tum","p_cmp_surv","p_cmp_teff",
 "t_cmp","p_sweep_resp","p_sweep_surv","t_sweep")
base <- list(molclass="2", bmi=34, tum0=60, grade=2, erpr="1", postmeno="1", her2amp="0",
 her2tx="0", b2m="0", tam="0", tmbovr=0, scenario="3. Dostarlimab + chemo (RUBY)",
 horizon=730, cycles=6, lendose=20, cmp_sc=c("1. Untreated natural history","3. Dostarlimab + chemo (RUBY)"),
 cmp_allclass=FALSE, tmb_lo=1, tmb_hi=200, run_sweep=1)
cases <- list(
 ruby=list(),
 untreated=list(scenario="1. Untreated natural history", molclass="4"),
 k775=list(scenario="5. Pembrolizumab + lenvatinib (KEYNOTE-775)", molclass="3", lendose=14),
 femme=list(scenario="6. Fertility-sparing LNG-IUS (feMMe)", molclass="3", postmeno="0", grade=1, tum0=12, horizon=360),
 slomo=list(scenario="7. Letrozole + everolimus (Slomovitz 2015)", molclass="3"),
 gog153=list(scenario="8. Megestrol +/- tamoxifen alternation (GOG-153)", molclass="3", tam="1"),
 her2=list(scenario="2. Carboplatin-paclitaxel x6 (GOG-0209)", molclass="4", her2amp="1", her2tx="1"),
 b2mloss=list(molclass="2", b2m="1", tmbovr=60, bmi=45, cmp_allclass=TRUE),
 edge=list(scenario="4. Pembrolizumab + chemo (NRG-GY018)", molclass="1", tum0=5, grade=3, erpr="0", cycles=1, horizon=90))
tot<-0; fail<-0
for (cn in names(cases)) {
  inp <- modifyList(base, cases[[cn]])
  testServer(app$serverFuncSource(), args=list(), {
    session$setInputs(!!!inp)
    for (o in outs) { tot <<- tot+1
      r <- tryCatch({ invisible(output[[o]]); "ok" }, error=function(e) paste("ERR:", conditionMessage(e)))
      if (r != "ok") { fail <<- fail+1; cat(sprintf("FAIL %-12s %-14s %s\n", cn, o, r)) } }
  })
}
cat(sprintf("\nShiny testServer: %d/%d outputs rendered (%d failures)\n", tot-fail, tot, fail))
