## =============================================================================
##  bc_validation.R — calibration and validation checks for bc_mrgsolve_model.R (v2.0)
##  Run from breast-cancer/:  Rscript bc_validation.R > bc_validation_output.txt
##  Writes bc_calibration.csv (one row per check).
##
##  Fitted parameters were fitted in bc_fit.R on a TRAINING population (seed 11, n = 300).
##  All checks below use an independent VALIDATION population (seed 2026, n = 400).
##  Check types: structural | pk | fitted | held-out | falsifier
## =============================================================================
if (!exists("bc")) source("bc_mrgsolve_model.R")
t_start <- Sys.time()
res <- list()
add <- function(id, type, check, model, lo, hi, source) {
  ok <- is.finite(model) && model >= lo && model <= hi
  res[[length(res) + 1]] <<- data.frame(id = id, type = type, check = check, model = signif(model, 4),
    lo = lo, hi = hi, pass = ok, source = source, stringsAsFactors = FALSE)
  cat(sprintf("%-4s %-10s %-82s %10.4g [%g, %g] %s\n", id, type, substr(check, 1, 82), model, lo, hi,
              ifelse(ok, "PASS", "MISS")))
}
N <- 400; SEED <- 2026
half_life <- function(t, c, from, to) { k <- t >= from & t <= to & c > 0; -log(2) / coef(lm(log(c[k]) ~ t[k]))[2] }
one <- function(ev, end, delta, par = list(), pat = list()) {
  ev$ID <- 1; m <- param(bc, modifyList(bc_params(), c(par, pat)))
  as.data.frame(mrgsim(m, data = ev[order(ev$time), ], end = end, delta = delta, obsonly = TRUE))
}
neut <- function(key, pop, thr, days = 365) {
  o <- bc_sim(key, pop, horizon = days, tgrid = seq(0, days, by = 1)); 100 * mean(tapply(o$ANC, o$ID, min) < thr)
}
pcr <- function(key, pop) {
  o <- bc_sim(key, pop, horizon = 175, tgrid = c(0, 175)); o <- o[o$time == 175, ]
  100 * mean(o$VTOT * 1e9 * (pi / 6) * (pop$SLD0[o$ID] / 10)^3 < 1)
}
hr_of <- function(a, b) hr_logrank(a$rec$PFS, a$rec$EVENT, b$rec$PFS, b$rec$EVENT)

## ------------------------------------------------------------------ structural
r <- bc_run("NONE", "HR", days = 730)
st <- c("E2", "PROL", "TN1", "TN2", "TN3", "CIRC")
add("S1", "structural", "No drug: max relative drift of E2 and the 5 neutrophil states over 2 y",
    max(abs(unlist(r[nrow(r), st]) / unlist(r[1, st]) - 1)), 0, 1e-9, "internal")
add("S2", "structural", "No drug: tumour volume at 1 y vs exp(KG x 365), relative error",
    abs(r$VTOT[r$time == 365] / exp(log(2) / 150 * 365) - 1), 0, 1e-4, "internal")
nas <- 0; neg <- 0
for (k in bc_regimens$key) {
  pp <- bc_regimens$pop[bc_regimens$key == k]; pt <- bc_typical(ifelse(pp == "EARLY", "EARLY", pp))
  pt$KG <- log(2) / 20; pt$FR <- 0.5; pt$SLD0 <- 200; pt$CIRC0 <- 1.5
  x <- bc_run(k, patient = pt, days = 730, delta = 1)
  m <- as.matrix(x[, names(init(bc))]); nas <- nas + sum(!is.finite(m)); neg <- min(neg, min(m))
}
add("S3", "structural", "16 regimens, extreme patient (doubling 20 d, FR 0.5, SLD 200, ANC 1.5), 2 y: non-finite values", nas, 0, 0, "internal")
add("S4", "structural", "Same runs: most negative state value", neg, -1e-6, 0, "internal")
pp <- bc_pop(60, "HR", 7)
a <- bc_sim("PAL_LET", pp, scan = 84); b <- bc_sim("PAL_LET", pp, scan = 84, smooth = FALSE)
add("S5", "structural", "Smooth vs exact oral dosing (palbociclib + letrozole, 60 pts, 5 y): max relative SLD difference at scans (%)",
    100 * max(abs(a$SLD - b$SLD) / b$SLD), 0, 2, "internal (justifies smooth mode in virtual trials)")
add("S5b", "structural", "Same runs: patients whose RECIST outcome (PFS time or response) differs", sum(bc_recist(a)$PFS != bc_recist(b)$PFS | bc_recist(a)$ORR != bc_recist(b)$ORR), 0, 1, "internal")
r <- one(bc_dose("TRA1", 8 * WT, 0, 1.5 / 24), 1500, 0.1)
add("S6", "structural", "Trastuzumab 8 mg/kg: AUC x CL / dose (mass balance)", sum(r$CTRA) * 0.1 * 0.225 / (8 * WT), 0.98, 1.02, "internal")

## ------------------------------------------------------------------ PK / PD drivers
r <- one(bc_dose("LETG", 2.5, 0), 20, 1 / 24)
add("P1", "pk", "Letrozole terminal half-life (d)", half_life(r$time, r$CLET, 3, 15), 1.5, 4, "letrozole label: ~2 d")
r <- one(.d("PALG", 125, 0, ii = 1, addl = 20), 28, 1 / 24)
add("P2", "pk", "Palbociclib terminal half-life after the last (day-21) dose (h)", 24 * half_life(r$time, r$CPAL, 22, 27), 24, 34, "palbociclib label: 29 +/- 5 h")
add("P3", "pk", "Palbociclib Cmax at steady state, day 20-21 (ng/mL)", max(r$CPAL[r$time >= 20 & r$time <= 21]), 90, 145, "palbociclib label: 116 ng/mL")
r <- one(.d("RIBG", 600, 0, ii = 1, addl = 20), 21, 1 / 48); w <- r$time >= 20 & r$time < 21
add("P4", "pk", "Ribociclib AUC0-24 at steady state (ng.h/mL)", sum(r$CRIB[w]) * 0.5, 19000, 28600, "ribociclib label: 23,800 (Lu 2021 popPK)")
r <- one(bc_regimen("T_D", 400)[bc_regimen("T_D", 400)$cmt == "TRA1", ], 400, 0.25)
add("P5", "pk", "Trastuzumab 8 -> 6 mg/kg q3w: trough before cycle 18 (ug/mL)", r$CTRA[r$time == 357], 35, 80,
    "Quartino 2019 / label: Cmin,ss ~ 45-60 ug/mL")
r1 <- one(bc_dose("TRA1", 8 * WT, 0, 1.5 / 24), 150, 0.25)
add("P6", "pk", "Trastuzumab terminal half-life (d)", half_life(r1$time, r1$CTRA, 60, 150), 18, 32, "Bruno 2005: 28.5 d")
r <- one(bc_dose("PER1", 840, 0, 1 / 24), 150, 0.25)
add("P7", "pk", "Pertuzumab terminal half-life (d)", half_life(r$time, r$CPER, 60, 150), 15, 22, "Garg 2014: 18 d")
r <- one(bc_regimen("P_T_D", 400)[bc_regimen("P_T_D", 400)$cmt == "PER1", ], 400, 0.25)
add("P8", "pk", "Pertuzumab 840 -> 420 mg q3w: steady-state trough (ug/mL)", r$CPER[r$time == 357], 40, 90, "Garg 2014: Cmin,ss ~ 60 ug/mL")
r <- one(bc_dose("DOC1", 75 * BSA, 0, 1 / 24), 2, 1 / 288)
add("P9", "pk", "Docetaxel terminal half-life, 6-36 h (h)", 24 * half_life(r$time, r$CDOC, 0.25, 1.5), 8, 14, "docetaxel label: 11.1 h")
r <- one(.d("OLAG", 300, 0, ii = 0.5, addl = 20), 10.5, 1 / 48); w <- r$time >= 10 & r$time < 10.5
add("P10", "pk", "Olaparib 300 mg BID AUC0-12 at steady state (ug.h/mL)", sum(r$COLA[w]) * 0.5, 35, 60, "olaparib label: 49.2 (Zhou 2019)")
r <- one(bc_dose("PEM1", 200, 0, 0.5 / 24), 150, 0.25)
add("P11", "pk", "Pembrolizumab terminal half-life (d)", half_life(r$time, r$CPEM, 60, 150), 20, 28, "Ahamadi 2017: ~22-26 d")
r <- one(.d("LETG", 2.5, 0, ii = 1, addl = 40), 42, 0.25)
add("P12", "pk", "Letrozole 2.5 mg: plasma E2 suppression at 4 weeks (%)", r$E2SUP[r$time == 28], 90, 100, "Geisler 2002: E2 -95 %, aromatisation -99 %")
pH <- bc_pop(N, "HER2", SEED)
add("P13", "pk", "Docetaxel 75 mg/m2 cycle 1: grade 4 neutropenia (ANC < 0.5) (%)", neut("DOC75", pH, 0.5, 21), 40, 85,
    "Friberg 2002 model / docetaxel label (65 % grade 4 at 75 mg/m2)")

## ------------------------------------------------------------------ virtual trials (validation population)
pR <- bc_pop(N, "HR", SEED); pB <- bc_pop(N, "BRCA", SEED); pT <- bc_pop(N, "TNBC", SEED); pE <- bc_pop(N, "EARLY", SEED)
let84 <- bc_trial("LET", pR, scan = 84); pal84 <- bc_trial("PAL_LET", pR, scan = 84)
let56 <- bc_trial("LET", pR, scan = 56); rib56 <- bc_trial("RIB_LET", pR, scan = 56)
d100 <- bc_trial("DOC100", pH, scan = 63); dt100 <- bc_trial("DOC100_TW", pH, scan = 63)
td <- bc_trial("T_D", pH, scan = 63, os = TRUE, H0 = bc_fit$H0H); ptd <- bc_trial("P_T_D", pH, scan = 63, os = TRUE, H0 = bc_fit$H0H)
tw <- bc_trial("TW", pH, scan = 56)
ola <- bc_trial("OLA", pB, scan = 42); tpc <- bc_trial("TPC", pB, scan = 42)
pem <- bc_trial("PEM", pT, scan = 63)

add("C1", "fitted", "PALOMA-2 letrozole arm: median PFS (mo)", let84$PFS, 12.3, 16.7, "Finn 2016 (PMID 27959613): 14.5")
add("C2", "fitted", "PALOMA-2 letrozole arm: ORR, measurable disease (%)", let84$ORR, 38, 51, "Finn 2016: 44.4 %")
add("C3", "fitted", "PALOMA-2 palbociclib + letrozole: median PFS (mo)", pal84$PFS, 21.1, 28.5, "Finn 2016: 24.8")
add("C4", "fitted", "PALOMA-2 palbociclib + letrozole: grade >= 3 neutropenia, year 1 (%)", neut("PAL_LET", pR, 1.0), 60, 73, "Finn 2016: 66.4 %")
add("C5", "fitted", "MONALEESA-2 ribociclib + letrozole: grade >= 3 neutropenia, year 1 (%)", neut("RIB_LET", pR, 1.0), 53, 66, "Hortobagyi 2016 (PMID 27717303): 59.3 %")
add("C6", "fitted", "M77001 docetaxel 100 mg/m2 x6: ORR (%)", d100$ORR, 27, 41, "Marty 2005 (PMID 15911866): 34 %")
add("C7", "fitted", "M77001 docetaxel alone: median TTP (mo)", d100$PFS, 5.2, 7.0, "Marty 2005: 6.1")
add("C8", "fitted", "M77001 docetaxel + trastuzumab: median TTP (mo)", dt100$PFS, 9.9, 13.5, "Marty 2005: 11.7")
add("C9", "fitted", "CLEOPATRA pertuzumab + trastuzumab + docetaxel: median PFS (mo)", ptd$PFS, 15.7, 21.3, "Baselga 2012 (PMID 22149875): 18.5")
add("C10", "fitted", "OlympiAD olaparib: ORR (%)", ola$ORR, 53, 67, "Robson 2017 (PMID 28578601): 59.9 %")
add("C11", "fitted", "OlympiAD olaparib: median PFS (mo)", ola$PFS, 6.0, 8.0, "Robson 2017: 7.0")
add("C12", "fitted", "CLEOPATRA placebo + trastuzumab + docetaxel: median OS (mo)", td$OS, 34.7, 46.9, "Swain 2015 (PMID 25693012): 40.8")
add("C13", "fitted", "OlympiAD chemotherapy of physician's choice: ORR (%)", tpc$ORR, 22, 36, "Robson 2017: 28.8 %")
add("C14", "fitted", "KEYNOTE-086 cohort B pembrolizumab: ORR (%)", pem$ORR, 15, 28, "Adams 2019 (PMID 30475947): 21.4 %")
add("C15", "fitted", "KEYNOTE-522 chemotherapy arm: pCR (%)", pcr("KN522_CT", pE), 45, 57, "Schmid 2020 (PMID 32101663): 51.2 %")

add("H1", "held-out", "PALOMA-2 palbociclib + letrozole: ORR, measurable disease (%)", pal84$ORR, 48, 62, "Finn 2016: 55.3 %")
add("H2", "held-out", "PALOMA-2 PFS hazard ratio (palbociclib vs placebo)", hr_of(pal84, let84), 0.46, 0.72, "Finn 2016: 0.58 (0.46-0.72)")
add("H3", "held-out", "MONALEESA-2 ribociclib + letrozole: median PFS (mo), 8-weekly scans", rib56$PFS, 21.5, 29.1, "Hortobagyi 2018 (PMID 29718092): 25.3")
add("H4", "held-out", "MONALEESA-2 letrozole arm: median PFS (mo), 8-weekly scans", let56$PFS, 13.6, 18.4, "Hortobagyi 2018: 16.0")
add("H5", "held-out", "MONALEESA-2 PFS hazard ratio", hr_of(rib56, let56), 0.46, 0.70, "Hortobagyi 2018: 0.568 (0.457-0.704)")
add("H6", "held-out", "MONALEESA-2 ribociclib + letrozole: ORR, measurable disease (%)", rib56$ORR, 46, 60, "Hortobagyi 2018: 52.7 %")
add("H7", "held-out", "MONALEESA-2 letrozole arm: ORR, measurable disease (%)", let56$ORR, 30, 44, "Hortobagyi 2018: 37.1 %")
add("H8", "held-out", "M77001 docetaxel + trastuzumab: ORR (%)", dt100$ORR, 54, 68, "Marty 2005: 61 %")
add("H9", "held-out", "Trastuzumab monotherapy, first line: ORR (%)", tw$ORR, 18.2, 34.4, "Vogel 2002 (PMID 11821453): 26 % (18.2-34.4)")
add("H10", "held-out", "CLEOPATRA placebo + trastuzumab + docetaxel (75 mg/m2): median PFS (mo)", td$PFS, 10.5, 14.3, "Baselga 2012: 12.4")
add("H11", "held-out", "CLEOPATRA placebo arm: ORR (%)", td$ORR, 62, 76, "Baselga 2012: 69.3 %")
add("H12", "held-out", "CLEOPATRA pertuzumab arm: ORR (%)", ptd$ORR, 74, 86, "Baselga 2012: 80.2 %")
add("H13", "held-out", "CLEOPATRA PFS hazard ratio", hr_of(ptd, td), 0.51, 0.75, "Baselga 2012: 0.62 (0.51-0.75)")
add("H14", "held-out", "CLEOPATRA pertuzumab arm: median OS (mo)", ptd$OS, 48, 65, "Swain 2015: 56.5")
add("H15", "held-out", "CLEOPATRA OS hazard ratio", hr_logrank(ptd$OS_t, ptd$OS_e, td$OS_t, td$OS_e), 0.56, 0.84, "Swain 2015: 0.68 (0.56-0.84)")

# Ki-67 (early ER+ disease; same HR+ population, smaller tumours irrelevant to Ki-67)
k <- bc_sim("LET", pR, horizon = 98, tgrid = c(0, 14, 98)); kp <- bc_sim("PAL_LET", pR, horizon = 98, tgrid = c(0, 14, 98))
g14 <- exp(mean(log(k$KI67[k$time == 14] / k$KI67[k$time == 0])))
add("H16", "held-out", "Aromatase inhibitor: geometric-mean Ki-67 fall at 2 weeks (%)", 100 * (1 - g14), 65, 85, "Dowsett 2005 (PMID 15701892): 76 % (anastrozole)")
add("H17", "held-out", "PALLET letrozole: complete cell-cycle arrest (Ki-67 <= 2.7 %) at 14 weeks (%)", 100 * mean(k$KI67[k$time == 98] <= 2.7), 49, 69, "Johnston 2019 (PMID 30523750): 59 %")
add("H18", "held-out", "PALLET palbociclib + letrozole: complete cell-cycle arrest at 14 weeks (%)", 100 * mean(kp$KI67[kp$time == 98] <= 2.7), 80, 97, "Johnston 2019: 90 %")
add("H19", "held-out", "OlympiAD chemotherapy of physician's choice: median PFS (mo)", tpc$PFS, 3.4, 5.0, "Robson 2017: 4.2")
add("H20", "held-out", "OlympiAD PFS hazard ratio", hr_of(ola, tpc), 0.43, 0.80, "Robson 2017: 0.58 (0.43-0.80)")
add("H21", "held-out", "KEYNOTE-086 cohort B: median PFS (mo)", pem$PFS, 1.8, 2.6, "Adams 2019: 2.1")
add("H22", "held-out", "KEYNOTE-522 pembrolizumab + chemotherapy: pCR (%)", pcr("KN522_PCT", pE), 59.9, 69.5, "Schmid 2020: 64.8 % (59.9-69.5)")

## ------------------------------------------------------------------ falsifiers
pR0 <- pR; pR0$ENDO <- 0
add("F1", "falsifier", "Letrozole when ENDO = 0 (endocrine-independent tumours): ORR (%)", bc_trial("LET", pR0, scan = 84)$ORR, 0, 0, "letrozole has no non-ER target")
pB0 <- pB; pB0$SPARP <- 0
add("F2", "falsifier", "Olaparib when SPARP = 0 (no HR deficiency): ORR (%)", bc_trial("OLA", pB0, scan = 42)$ORR, 0, 0, "synthetic lethality requires HRD")
pT0 <- pT; pT0$IMM <- 0
add("F3", "falsifier", "Pembrolizumab when IMM = 0 (immune desert): ORR (%)", bc_trial("PEM", pT0, scan = 63)$ORR, 0, 0, "no T-cell infiltrate, no PD-1 benefit")
add("F4", "falsifier", "Untreated HR+ population: ORR (%)", bc_trial("NONE", pR, scan = 84)$ORR, 0, 0, "no spontaneous regression")
add("F5", "falsifier", "Letrozole does not cause neutropenia: grade >= 3 (%)", neut("LET", pR, 1.0), 0, 0, "letrozole label")

out <- do.call(rbind, res)
write.csv(out, "bc_calibration.csv", row.names = FALSE)
cat("\nSummary by type:\n"); print(table(out$type, out$pass))
cat(sprintf("\nTOTAL %d/%d checks pass. Runtime %s\n", sum(out$pass), nrow(out), format(Sys.time() - t_start)))
