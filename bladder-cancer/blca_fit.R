## blca_fit.R — fits each [FIT Cx] parameter of blca_mrgsolve_model.R to one published
## number on a TRAINING virtual population (seed 11). Validation (blca_validation.R)
## uses a different population (seed 2026). Run: Rscript blca_fit.R > blca_fit_output.txt
source("blca_mrgsolve_model.R")
## Rscript blca_fit.R           : fit everything from the v2 starting values
## Rscript blca_fit.R from=C3 to=C11 : refit only blocks C3..C11 (others as written in the model)
FROM <- sub("from=", "", grep("^from=", commandArgs(TRUE), value = TRUE)); if (!length(FROM)) FROM <- "C1"
TO <- sub("to=", "", grep("^to=", commandArgs(TRUE), value = TRUE)); if (!length(TO)) TO <- "C99"
run_ <- function(id) { k <- as.numeric(sub("C", "", id)); k >= as.numeric(sub("C", "", FROM)) && k <= as.numeric(sub("C", "", TO)) }
N <- 300; SEED <- 11
bis <- function(f, target, lo, hi, it = 14, inc = TRUE) {   # bisection on log scale
  for (i in 1:it) { m <- sqrt(lo * hi); v <- f(m)
    if ((v < target) == inc) lo <- m else hi <- m }
  sqrt(lo * hi)
}
setp <- function(...) { a <- list(...); blca <<- param(blca, a); invisible() }
pop <- blca_pop
S <- function(key, line, fgfr = 0, days = 1095, n = N) attr(blca_trial(key, n, line, fgfr, days, SEED, pop), "summary")

if (run_("C1")) {
## C1 immune potential median -> KEYNOTE-045 pembrolizumab ORR 21.1 %
pop$IMMG_med <- bis(function(x) { pop$IMMG_med <<- x; S("pembro", 2)["ORR"] }, 21.1, 0.05, 5)
cat("C1 IMMG_med", signif(pop$IMMG_med, 4), "\n")

}
if (run_("C2")) {
## C2 + C7: cis/gem kill scale -> GC ORR 49.4 %; resistant fraction -> median TTP 7.4 mo (iterate)
s0 <- c(cis = 0.30, gem = 0.060)
for (rep in 1:3) {
  sc <- bis(function(x) { setp(SLCIS = s0[["cis"]] * x, SLGEM = s0[["gem"]] * x); S("gc_q4w", 1)["ORR"] }, 49.4, 0.05, 50)
  setp(SLCIS = s0[["cis"]] * sc, SLGEM = s0[["gem"]] * sc)
  pop$FR_med <- bis(function(x) { pop$FR_med <<- x; S("gc_q4w", 1)["mPFS_mo"] }, 7.4, 0.002, 0.6, inc = FALSE)
  cat("iter", rep, "scale", signif(sc, 4), "FR_med", signif(pop$FR_med, 4), "\n")
}
SLCIS <- s0[["cis"]] * sc; SLGEM <- s0[["gem"]] * sc
cat("C2 SLCIS", signif(SLCIS, 4), "SLGEM", signif(SLGEM, 4), "\nC7 FR_med", signif(pop$FR_med, 4), "\n")

}
if (run_("C3")) {
## C3 EV kill -> EV-301 ORR 40.6 % (post-platinum, post-ICI)
EMAXEV <- bis(function(x) { setp(EMAXEV = x); S("ev", 3)["ORR"] }, 40.6, 0.001, 1); setp(EMAXEV = EMAXEV)
cat("C3 EMAXEV", signif(EMAXEV, 4), "\n")
## C4 erdafitinib kill -> BLC2001 ORR 40 % (FGFR-altered)
EMAXERD <- bis(function(x) { setp(EMAXERD = x); S("erda", 2, 1)["ORR"] }, 40, 0.001, 1); setp(EMAXERD = EMAXERD)
cat("C4 EMAXERD", signif(EMAXERD, 4), "\n")
## C5 immunogenic-cell-death coupling -> EV-302 EV + pembrolizumab ORR 67.7 %
EICD <- bis(function(x) { setp(EICD = x); S("ev_pembro", 1)["ORR"] }, 67.7, 0.01, 500); setp(EICD = EICD)
cat("C5 EICD", signif(EICD, 4), "\n")
}
if (run_("C9")) {
## C9 neutrophil slope -> GC grade 3/4 neutropenia 71 %
SLANC <- bis(function(x) { setp(SLANC = x); S("gc_q4w", 1, days = 200)["G34neut"] }, 71, 0.01, 20); setp(SLANC = SLANC)
cat("C9 SLANC", signif(SLANC, 4), "\n")
## C10 / C11 baseline hazard by line -> GC mOS 13.8 mo (1L), pembrolizumab mOS 10.3 mo (2L)
pop$H0[["1"]] <- bis(function(x) { pop$H0[["1"]] <<- x; S("gc_q4w", 1, days = 1825)["mOS_mo"] }, 13.8, 1e-4, 0.05, inc = FALSE)
pop$H0[["2"]] <- bis(function(x) { pop$H0[["2"]] <<- x; S("pembro", 2, days = 1825)["mOS_mo"] }, 10.3, 1e-4, 0.05, inc = FALSE)
pop$H0[["3"]] <- pop$H0[["2"]]
cat("C10 H0_1L", signif(pop$H0[["1"]], 4), "\nC11 H0_2L", signif(pop$H0[["2"]], 4), "\n")

}
if (run_("C12")) {
## C12 NMIBC residual growth -> TURBT alone 1-y recurrence 50 % (EORTC intermediate/high risk midpoint)
NB <- 400
pop$KGB_med <- bis(function(x) { pop$KGB_med <<- x
  100 * mean(blca_nmibc_trial("turbt_only", NB, 730, SEED, pop)$t_rec <= 365) }, 50, 1e-3, 0.2)
cat("C12 KGB_med", signif(pop$KGB_med, 4), "\n")
## C13 BCG kill -> SWOG 8507 induction-only median RFS 35.7 mo from the 3-month randomisation
KB <- bis(function(x) { setp(KB = x)
  blca_rfs_median(blca_nmibc_trial("bcg_induction", NB, 3650 * 1.5, SEED, pop)$t_rec, 91) }, 35.7, 1e-3, 5)
setp(KB = KB); cat("C13 KB", signif(KB, 4), "\n")
}
cat("\nfitted pop:\n"); str(pop[c("IMMG_med", "FR_med", "H0", "KGB_med")])
