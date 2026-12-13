## =============================================================================
## Carcinoid syndrome QSP v2 — calibration (one parameter per target, uniroot)
## Run from carcinoid-syndrome/:  Rscript carcsyn_fit.R > carcsyn_fit_output.txt
## Writes carcsyn_fit.csv. Fitted values are then hard-coded in the model file.
##
## Targets (all from PubMed abstracts, see carcsyn_references.md):
##  C1 Kvols 1986: octreotide 150 ug s.c. tid, >=50 % u5-HIAA fall in 72 %   -> K2_OCT (SSA potency)
##  C2 TELECAST: u5-HIAA HL difference vs placebo -54 % at 250 mg tid       -> IC50_TEL
##  C3a TELESTAR: placebo BM change -0.9/day at week 12                       -> PLMX
##  C3b TELESTAR: 250 mg BM change -1.7/day at week 12                        -> EC50BM
##  C4 PROMID: placebo median TTP 6.0 mo -> growth; octreotide LAR 14.3 mo    -> EAP
##  C5 NETTER-1: octreotide 60 mg PFS20 10.8 % -> growth; PRRT ORR 18 %       -> ALPHA
##  C6 RADIANT-4: placebo 3.9 mo -> growth; everolimus 11.0 mo                -> EMX_EVE
##  C7 CABINET epNET: placebo 3.9 mo -> growth; cabozantinib 8.4 mo           -> EMX_CAB
##  C8 CLARINET / RADIANT-2 / NETTER-2 control arms                           -> growth only
##  C9 Bhattacharyya 2008: CHD prevalence 19.5 %                              -> KVAL
## =============================================================================
## Usage: Rscript carcsyn_fit.R <part>   part = ssa | tel | bm | tum | chd | all
## Each part appends its results to carcsyn_fit.csv and reads earlier parts from it,
## so tel/tum/chd can run in parallel once ssa is done.
source("carcsyn_trials.R")
part <- commandArgs(TRUE); if (!length(part)) part <- "all"
do <- function(x) part == "all" || part == x
fit <- list(); gm <- c()
if (file.exists("carcsyn_fit.csv")) {
  prev <- read.csv("carcsyn_fit.csv")
  for (i in seq_len(nrow(prev))) if (!grepl("^gmed_", prev$name[i])) fit[[prev$name[i]]] <- prev$value[i]
}
save_fit <- function(newfit, newgm = c()) {
  d <- data.frame(name = c(names(newfit), if (length(newgm)) paste0("gmed_", names(newgm))),
                  value = c(unlist(newfit), if (length(newgm)) signif(newgm, 3)))
  if (file.exists("carcsyn_fit.csv")) { old <- read.csv("carcsyn_fit.csv"); old <- old[!old$name %in% d$name, ]; d <- rbind(old, d) }
  write.csv(d, "carcsyn_fit.csv", row.names = FALSE)
}
root <- function(f, lo, hi, log = TRUE, tol = 0.01) {
  if (log) { r <- uniroot(function(x) f(exp(x)), log(c(lo, hi)), tol = tol)$root; exp(r) }
  else uniroot(f, c(lo, hi), tol = tol)$root
}
cur <- function() c(fit, list())
say <- function(...) { cat(sprintf(...), "\n"); flush.console() }

## ---- C1 SSA potency --------------------------------------------------------------
if (do("ssa")) {
ssa_set <- function(k) list(K2_OCT = k, K2_LAN = 2.0*k, K2_PAS = 5.0*k, K5_OCT = 8*k, K5_LAN = 10*k, K5_PAS = 1.0*k)
k2 <- root(function(k) kvols_trial(params = c(cur(), ssa_set(k)))$resp50 - 0.72 + 1e-3, 0.02, 2)
fit$K2_OCT <- signif(k2, 3)
fit$K2_LAN <- signif(2.0*k2, 3); fit$K2_PAS <- signif(5.0*k2, 3)
fit$K5_OCT <- signif(8*k2, 3);   fit$K5_LAN <- signif(10*k2, 3); fit$K5_PAS <- signif(1.0*k2, 3)
say("C1  K2_OCT = %.3g ng/mL (Kvols resp50 = %.2f)", k2, kvols_trial(params = cur())$resp50)
save_fit(fit[c("K2_OCT", "K2_LAN", "K2_PAS", "K5_OCT", "K5_LAN", "K5_PAS")])
}

## ---- C2 telotristat potency --------------------------------------------------------
if (do("tel")) {
## u5-HIAA does not depend on EC50BM or PLMX, so a fixed-seed simulation per IC50 guess
ic <- root(function(x) telestar_summary(telestar_sim(n = 300, params = c(cur(), list(IC50_TEL = x))))$u5_hl_250 + 54, 20, 2000)
fit$IC50_TEL <- signif(ic, 3)
say("C2  IC50_TEL = %.3g ng/mL", ic)
save_fit(fit["IC50_TEL"])
}
if (do("bm")) {

## ---- C3 placebo and diarrhoea sensitivity -------------------------------------------
## one simulation; EC50BM (population median) and PLMX re-scored post hoc
ts <- telestar_sim(n = 600, params = cur())
ec0 <- ts$p$EC50BM
for (pass in 1:3) {
  sc <- if (is.null(fit$EC50BM)) 1 else fit$EC50BM/ec0
  pl <- root(function(x) telestar_summary(ts, plmx = x, ec50_scale = sc, rebm = TRUE)$arms$placebo$dBM + 0.9, 0.01, 0.6)
  fit$PLMX <- signif(pl, 3)
  scl <- root(function(x) telestar_summary(ts, plmx = pl, ec50_scale = x, rebm = TRUE)$arms$t250$dBM + 1.7, 0.1, 5)
  fit$EC50BM <- signif(ec0*scl, 3)
  say("C3  pass %d: PLMX = %.3g, EC50BM = %.3g nmol/L", pass, pl, ec0*scl)
}
save_fit(fit[c("PLMX", "EC50BM")])
}

## ---- C4 PROMID ---------------------------------------------------------------------
if (do("tum")) {
## (C4 result from the first tum run: gmed 0.000146 /h, EAP 0.757; re-run if the model changes)
if (is.null(fit$EAP) || part == "all") {
g_promid <- root(function(g) pfs_trial("none", gmed = g, params = cur())$median - 6.0, 1e-5, 1e-3)
eap <- root(function(x) pfs_trial("oct30", gmed = g_promid, params = c(cur(), list(EAP = x)))$median - 14.3, 0.05, 0.99, log = FALSE)
fit$EAP <- signif(eap, 3)
} else g_promid <- 0.000146
say("C4  PROMID gmed = %.3g /h, EAP = %.3g", g_promid, fit$EAP)

## ---- C6 RADIANT-4 ------------------------------------------------------------------
g_r4 <- root(function(g) pfs_trial("none", gmed = g, params = cur())$median - 3.9, 1e-5, 2e-3)
emx <- root(function(x) pfs_trial("eve", gmed = g_r4, params = c(cur(), list(EMX_EVE = x)))$median - 11.0, 0.05, 1.0, log = FALSE)
fit$EMX_EVE <- signif(emx, 3)
say("C6  RADIANT-4 gmed = %.3g /h, EMX_EVE = %.3g", g_r4, emx)

## ---- C7 CABINET (epNET) -------------------------------------------------------------
g_cab <- g_r4   # same placebo median (3.9 mo)
emc <- root(function(x) pfs_trial("cab", gmed = g_cab, params = c(cur(), list(EMX_CAB = x)))$median - 8.4, 0.05, 0.99, log = FALSE)
fit$EMX_CAB <- signif(emc, 3)
say("C7  CABINET gmed = %.3g /h, EMX_CAB = %.3g", g_cab, emc)

## ---- C5 NETTER-1 -------------------------------------------------------------------
g_n1 <- root(function(g) pfs_trial("oct60", gmed = g, params = cur())$landmark[["PFS20"]] - 0.108, 1e-5, 2e-3)
al <- root(function(x) pfs_trial("oct30_prrt", gmed = g_n1, params = c(cur(), list(ALPHA = x)))$orr - 0.18, 0.002, 0.2)
fit$ALPHA <- signif(al, 3)
say("C5  NETTER-1 gmed = %.3g /h, ALPHA = %.3g /Gy", g_n1, al)

## ---- C8 control arms of held-out trials ------------------------------------------------
g_cl <- root(function(g) pfs_trial("none", gmed = g, months = 30, scan_wk = 12, params = cur())$median - 18.0, 3e-6, 5e-4)
g_r2 <- root(function(g) pfs_trial("oct30", gmed = g, params = cur())$median - 11.3, 1e-5, 2e-3)
g_n2 <- root(function(g) pfs_trial("oct60", gmed = g, params = cur())$median - 8.5, 1e-5, 2e-3)
say("C8  gmed CLARINET %.3g, RADIANT-2 %.3g, NETTER-2 %.3g /h", g_cl, g_r2, g_n2)
save_fit(fit[c("EAP", "EMX_EVE", "EMX_CAB", "ALPHA")],
         c(PROMID = g_promid, RADIANT4 = g_r4, CABINET = g_cab, NETTER1 = g_n1,
           CLARINET = g_cl, RADIANT2 = g_r2, NETTER2 = g_n2))
}

## ---- C9 carcinoid heart disease -------------------------------------------------------
if (do("chd")) {
kv <- root(function(x) chd_cohort(params = c(cur(), list(KVAL = x)))$prev - 0.195, 1e-6, 1e-3)
fit$KVAL <- signif(kv, 3)
say("C9  KVAL = %.3g /h", kv)
save_fit(fit["KVAL"])
}
print(read.csv("carcsyn_fit.csv"))
