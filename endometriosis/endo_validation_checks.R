## =============================================================================
## Endometriosis QSP v2.0 - validation checks
## Run from this directory:  Rscript endo_validation_checks.R
## Writes endo_validation_results.txt.  Each check prints the model value, the
## target, its source, and PASS / MISS.  "fit" marks the few quantities fitted
## to a target (they cannot count as independent evidence).
## =============================================================================
suppressPackageStartupMessages(source("endo_mrgsolve_model.R"))
mod <- endo_model()

res <- list()
chk <- function(id, what, value, lo, hi, target, src, kind = "pred") {
  ok <- is.finite(value) && value >= lo && value <= hi
  res[[length(res) + 1]] <<- data.frame(id = id, check = what, value = signif(value, 4),
    range = sprintf("[%g, %g]", lo, hi), target = target, source = src, kind = kind,
    status = ifelse(ok, "PASS", "MISS"))
}
win <- function(d, a, b, v) mean(d[[v]][d$week >= a & d$week < b])
at  <- function(d, wk, v) d[[v]][which.min(abs(d$week - wk))]
sim <- function(s, tx = 24, end = tx, dt = 1, ...) endo_sim(mod, s, tx_weeks = tx, end_weeks = end, delta = dt, ...)

## ---------------------------------------------------------------- structure
nat <- sim("natural", tx = 1, end = 260, dt = 24)
st <- c("GNRHR","LHN","FSHN","FOL","E2","OVUL","EUT","LES","AROM","E2L","PGE2",
        "MAC","IL6","ANG","NFD","CS","FORM","BMD")
drift <- max(sapply(st, function(s) max(abs(nat[[s]] - nat[[s]][1]) / abs(nat[[s]][1]))))
chk("S1", "Untreated baseline: max relative drift of 18 disease/HPO states over 5 y", drift,
    0, 1e-6, "0 (exact fixed point)", "structural")
negmin <- min(sapply(names(endo_scenarios), function(s) {
  d <- sim(s, tx = 24, end = 52, dt = 6); min(as.matrix(d[, st]))
}))
chk("S2", "Minimum of any state across all 12 scenarios, 52 wk", negmin, -1e-9, Inf,
    ">= 0 (no negative states)", "structural")
d <- sim("ela150", tx = 26, end = 1, dt = 0.05)
auc <- sum(diff(d$time) * (head(d$CELA, -1) + tail(d$CELA, -1)) / 2)
d2 <- sim("ela150", tx = 26, end = 6, dt = 0.25); d2 <- d2[d2$time >= 0, ]
chk("S3", "Elagolix mass balance: AUC0-inf(single dose) x CL/F / dose", {
  m1 <- param(mod); r <- endo_regimen("ela150", 1/7 * 1.01)  # one dose
  o <- as.data.frame(mrgsim(mod, events = ev(cmt = "ELA_GUT", amt = 150), end = 240, delta = 0.05))
  sum(diff(o$time) * (head(o$CELA, -1) + tail(o$CELA, -1)) / 2) * m1$CL_ELA / 150 / 1000 },
  0.98, 1.02, "1.00", "structural")

## ---------------------------------------------------------------- PK
d <- sim("ela150", tx = 26, end = 1, dt = 0.05); x <- d[d$time <= 24, ]
chk("P1", "Elagolix 150 mg Cmax (ng/mL)", max(x$CELA), 574 * 0.75, 574 * 1.25, "574", "Orilissa label")
chk("P2", "Elagolix 150 mg AUC0-24 (ng.h/mL)", sum(diff(x$time) * head(x$CELA, -1)), 1292 * 0.8, 1292 * 1.2, "1292", "Orilissa label")
chk("P3", "Elagolix Tmax (h)", x$time[which.max(x$CELA)], 0.5, 1.5, "1.0-1.5", "Ng 2017 [39]")
d <- sim("ela200", tx = 26, end = 1, dt = 0.05); x <- d[d$time <= 12, ]
chk("P4", "Elagolix 200 mg Cmax (ng/mL)", max(x$CELA), 774 * 0.75, 774 * 1.25, "774", "Orilissa label")
d <- sim("leup", tx = 26, end = 5, dt = 0.25)
chk("P5", "Leuprolide depot burst Cmax (ng/mL)", max(d$CLEU), 4.6, 13.1, "4.6-13.1", "label; Periti 2002 [41]")
chk("P6", "Leuprolide plateau, mean day 7-28 (ng/mL)", win(d, 1, 4, "CLEU"), 0.2, 1.4, "0.3-1.4", "label; Periti 2002 [41]")
d <- sim("dng", tx = 26, end = 3, dt = 0.1); x <- d[d$time >= 14 * 24 & d$time <= 15 * 24, ]
chk("P7", "Dienogest 2 mg steady-state Cmax (ng/mL)", max(x$CDNG), 56.6 * 0.75, 56.6 * 1.25, "56.6", "Shin 2013 [45]")
chk("P8", "Dienogest 2 mg steady-state AUC0-24 (ng.h/mL)", sum(diff(x$time) * head(x$CDNG, -1)), 613 * 0.75, 613 * 1.25, "613", "Shin 2013 [45]")
d <- sim("ltz_neta", tx = 26, end = 8, dt = 2)
chk("P9", "Letrozole aromatase inhibition at steady state (%)", 100 * at(d, 7, "AIc"), 97, 100, ">98", "Sioufi 1997 [42]; label")
d <- sim("npx", tx = 26, end = 3, dt = 0.5)
chk("P10", "Naproxen 500 mg BID steady-state mean (ug/mL)", win(d, 2, 3, "CNPX"), 40, 100, "40-100", "Davies 1997 [48]")

## ---------------------------------------------------------------- HPO axis
dl <- sim("leup", tx = 24, end = 48, dt = 2)
chk("H1", "Leuprolide flare: peak E2 in week 1 / baseline", max(dl$E2[dl$week <= 1]) / 100, 1.3, 4, ">1 (flare)", "label; Dlugi 1990 [56]")
chk("H2", "Leuprolide E2, mean weeks 4-24 (pg/mL)", win(dl, 4, 24, "E2"), 0, 30, "<20-30 (menopausal)", "Dlugi 1990 [56]")
de1 <- sim("ela150", tx = 24, end = 24, dt = 1); de2 <- sim("ela200", tx = 24, end = 24, dt = 1)
chk("H3", "Elagolix 150 mg QD E2, mean weeks 8-12 (pg/mL)", win(de1, 8, 12, "E2"), 30, 70, "partial (30-70)", "Ng 2017 [39]; Struthers 2009 [38]")
chk("H4", "Elagolix 200 mg BID E2, mean weeks 8-12 (pg/mL)", win(de2, 8, 12, "E2"), 0, 20, "near-complete (<20)", "Ng 2017 [39]")
chk("H5", "Elagolix ovulatory fraction, 150 mg QD (wk 12)", at(de1, 12, "OVUL"), 0.37, 0.67, "0.47-0.57", "Archer 2020 [51]")
chk("H6", "Elagolix ovulatory fraction, 200 mg BID (wk 12)", at(de2, 12, "OVUL"), 0.20, 0.45, "0.32", "Archer 2020 [51]")
dr <- sim("relcomb", tx = 24, end = 36, dt = 1)
chk("H7", "Relugolix CT E2, mean weeks 8-24 (pg/mL)", win(dr, 8, 24, "E2"), 30, 46, "36.8-39.1 (median)", "Duijkers 2025 [53]")
chk("H8", "Relugolix CT ovulatory fraction (wk 12)", at(dr, 12, "OVUL"), 0, 0.10, "0 (100 % inhibition)", "Duijkers 2025 [53]")
first <- dr$week[dr$week > 24 & dr$OVUL > 0.5][1] - 24
chk("H9", "Relugolix CT: weeks to >50 % ovulatory after stopping", first, 1.5, 6, "23.5 days (3.4 wk)", "Duijkers 2025 [53]")
dd <- sim("dng", tx = 24, end = 24, dt = 1)
chk("H10", "Dienogest E2, mean weeks 8-24 (pg/mL)", win(dd, 8, 24, "E2"), 20, 60, "moderate suppression (30-60)", "Ruan 2012 [44]")
chk("H11", "Dienogest ovulatory fraction (wk 12)", at(dd, 12, "OVUL"), 0, 0.1, "ovulation inhibited", "Ruan 2012 [44]")
dz <- sim("ltz", tx = 24, end = 24, dt = 2)
chk("H12", "Letrozole alone, premenopausal: FSH rise (x baseline, wk 8-12)", win(dz, 8, 12, "FSH") / 6, 1.5, 5,
    ">1 (ovarian stimulation; why it is combined with a progestin)", "Ferrero 2009 [57]")
chk("H13", "Leuprolide: E2 recovered >50 pg/mL by 16 wk after the last injection", at(dl, 36, "E2"), 50, 200,
    ">50", "Dlugi 1990 [56]")

## ---------------------------------------------------------------- bone
bmd <- function(s, wk, tx = wk) at(sim(s, tx = tx, end = wk, dt = 24), wk, "BMDpct")
chk("B1", "Lumbar BMD 24 wk, leuprolide (%)", bmd("leup", 24), -5.04, -3.04, "-4.04", "Strowitzki 2010 [54]")
chk("B2", "Lumbar BMD 24 wk, dienogest (%)", bmd("dng", 24), -0.35, 0.85, "+0.25", "Strowitzki 2010 [54]")
chk("B3", "Lumbar BMD 24 wk, elagolix 150 mg QD (%)", bmd("ela150", 24), -0.82, 0.18, "-0.32", "Taylor 2017 [49] full text")
chk("B4", "Lumbar BMD 24 wk, elagolix 200 mg BID (%)", bmd("ela200", 24), -3.61, -1.61, "-2.61", "Taylor 2017 [49] full text")
chk("B5", "Lumbar BMD 24 wk, relugolix CT (%)", bmd("relcomb", 24), -1.24, -0.24, "-0.70/-0.78", "SPIRIT 1/2 [52]")
chk("B6", "Lumbar BMD 52 wk, leuprolide alone (%)", bmd("leup", 52), -7.8, -4.8, "-6.3", "Hornstein 1998 [62]")
chk("B7", "Lumbar BMD 52 wk, leuprolide + NETA 5 mg (%)", bmd("leup_ab", 52), -1.5, 1, "preserved", "Hornstein 1998 [62]")
chk("B8", "Leuprolide alone: BMD still below baseline 1 y after a 52-wk course (%)", bmd("leup", 104, tx = 52), -6, -0.1,
    "not fully recovered", "Surrey 2002 [63]")
chk("B9", "Elagolix 150 mg QD lumbar BMD at 24 months (%)", bmd("ela150", 104), -2.5, -0.5, "-0.91 to -1.45 (model-predicted)", "Suleiman 2020 [64]; Stodtmann 2021 [65]")

## ---------------------------------------------------------------- pain (virtual trials)
vp <- endo_vpop(400, mod = mod)
v12 <- setNames(lapply(c("placebo", "ela150", "ela200", "dng", "npx", "leup"),
                       function(s) endo_vtrial(mod, s, vp, wk = 12)),
                c("placebo", "ela150", "ela200", "dng", "npx", "leup"))
th <- endo_thresholds(v12$placebo)
rate <- function(r, ep) 100 * mean(r[[paste0(ep, "_obs")]] >= th[[ep]])
chk("R1", "Placebo dysmenorrhoea responders, wk 12 (%)", rate(v12$placebo, "dys"), 17.6, 21.6, "19.6", "EM-I [49]", "fit")
chk("R2", "Placebo NMPP responders, wk 12 (%)", rate(v12$placebo, "nmpp"), 34.5, 38.5, "36.5", "EM-I [49]", "fit")
chk("R3", "Elagolix 200 mg BID dysmenorrhoea responders, wk 12 (%)", rate(v12$ela200, "dys"), 65.8, 85.8, "75.8", "EM-I [49]", "fit")
chk("R4", "Elagolix 150 mg QD dysmenorrhoea responders, wk 12 (%)", rate(v12$ela150, "dys"), 36.4, 56.4, "46.4 (EM-II 43.4)", "EM-I/II [49]")
chk("R5", "Elagolix 150 mg QD NMPP responders, wk 12 (%)", rate(v12$ela150, "nmpp"), 40.4, 60.4, "50.4 (EM-II 49.8)", "EM-I/II [49]")
chk("R6", "Elagolix 200 mg BID NMPP responders, wk 12 (%)", rate(v12$ela200, "nmpp"), 44.5, 64.5, "54.5 (EM-II 57.8)", "EM-I/II [49]")
v24p <- endo_vtrial(mod, "placebo", vp, wk = 24); v24r <- endo_vtrial(mod, "relcomb", vp, wk = 24)
chk("R7", "Relugolix CT dysmenorrhoea responders, wk 24 (%)", rate(v24r, "dys"), 65, 85, "75", "SPIRIT 1/2 [52]")
chk("R8", "Relugolix CT NMPP responders, wk 24 (%)", rate(v24r, "nmpp"), 48, 76, "58/66", "SPIRIT 1/2 [52]")
chk("R9", "Placebo dysmenorrhoea responders, wk 24 (%)", rate(v24p, "dys"), 17, 37, "27/30", "SPIRIT 1/2 [52]")
v24d <- endo_vtrial(mod, "dng", vp, wk = 24); v24l <- endo_vtrial(mod, "leup", vp, wk = 24)
tot <- function(r) mean((r$dys_red + r$nmpp_red) / 2) * 100
chk("R10", "Dienogest minus leuprolide, mean pain reduction at 24 wk (points)", tot(v24d) - tot(v24l), -10, 10,
    "~0 (-47.5 vs -46.0 mm VAS)", "Strowitzki 2010 [54]")
chk("R11", "Dienogest / placebo mean pain reduction ratio, wk 12", tot(v12$dng) / tot(v12$placebo), 1.3, 2.5,
    "1.8 (27.4 vs 15.1 mm)", "Strowitzki 2010 [55]")
chk("R12", "Naproxen dysmenorrhoea responders, wk 12 (%)", rate(v12$npx, "dys"), 40, 60,
    "45-53 vs 18 placebo (primary dysmenorrhoea)", "Marjoribanks 2015 [60]")

## ---------------------------------------------------------------- disease course
chk("L1", "Leuprolide: peritoneal IL-6 at 24 wk (x baseline)", at(dl, 24, "IL6pf") / 15, 0.3, 0.95, "falls with suppression", "Harada 1997 [25] (direction)")
chk("L2", "Leuprolide: dysmenorrhoea back to >=70 % of baseline 24 wk after stopping",
    at(dl, 48, "DYSc") / dl$DYSc[1], 0.7, 1.2, "symptoms recur after GnRH therapy", "Guo 2009 [70]")
chk("L3", "Leuprolide: lesion burden at 24 wk (x baseline)", at(dl, 24, "LES"), 0.4, 0.85, "partial regression (rAFS falls)", "Harrison 2000 [66]; Dlugi 1990 [56]")
chk("L4", "Naproxen: lesion burden at 24 wk (x baseline)", at(sim("npx", tx = 24, end = 24, dt = 24), 24, "LES"), 0.85, 1.05,
    "no disease modification", "Brown 2017 [59]")
dl76 <- sim("leup", tx = 24, end = 76, dt = 24)
chk("L5", "Leuprolide: lesions suppressed, not eradicated - regrowth 1 y after stopping (LES wk 76 / wk 24)",
    at(dl76, 76, "LES") / at(dl76, 24, "LES"), 1.05, 2, ">1 (disease recurs off therapy)", "Guo 2009 [70]")

## ---------------------------------------------------------------- report
tab <- do.call(rbind, res)
sink("endo_validation_results.txt")
cat("Endometriosis QSP v2.0 - validation results\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"),
    "| R", as.character(getRversion()), "| mrgsolve", as.character(packageVersion("mrgsolve")), "\n")
cat(sprintf("Responder thresholds (fitted to EM-I placebo): dysmenorrhoea %.3f, NMPP %.3f (fractional reduction)\n\n",
            th[["dys"]], th[["nmpp"]]))
for (i in seq_len(nrow(tab))) with(tab[i, ], cat(sprintf("%-4s %-4s %-5s %-82s model %-10s target %-28s %s\n",
  id, status, kind, check, value, target, source)))
cat(sprintf("\nTotal: %d checks, %d PASS, %d MISS (of which fitted: %d)\n", nrow(tab), sum(tab$status == "PASS"),
            sum(tab$status == "MISS"), sum(tab$kind == "fit")))
sink()
cat(readLines("endo_validation_results.txt"), sep = "\n")
