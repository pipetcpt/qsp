## =============================================================================
## BPH QSP v2 - validation and calibration checks
## Run from this directory:  Rscript bph_validation.R
## Writes bph_calibration.csv; console output is saved as bph_validation_output.txt
## Type: S = structural, P = PK, F = fitted target, H = held-out (not used in fitting),
##       X = falsifier (the model must NOT show an effect the trials did not show)
## "abstract" = number is in the PubMed abstract; "full text" = reported in the paper body
## =============================================================================
suppressPackageStartupMessages({ source("bph_mrgsolve_model.R") })
options(width = 160)

res <- list()
chk <- function(id, type, what, source, target, model, lo, hi, note = "") {
  pass <- is.finite(model) && model >= lo && model <= hi
  res[[length(res) + 1]] <<- data.frame(id = id, type = type, check = what, source = source,
    target = as.character(target), model = signif(model, 4), accept = sprintf("[%g, %g]", lo, hi),
    pass = pass, note = note, stringsAsFactors = FALSE)
  cat(sprintf("%-4s %-2s %-5s %-62s target %-14s model %10.4g\n", id, type,
              ifelse(pass, "PASS", "MISS"), substr(what, 1, 62), target, model))
}
at  <- function(d, t, col) d[[col]][which.min(abs(d$time - t))]
pct <- function(x, x0) 100 * (x / x0 - 1)

## ---------------------------------------------------------------- structural
cat("\n== Structural ==\n")
ninit <- length(init(bph_mod))
chk("S1", "S", "Model compiles; number of ODE states", "-", ">= 15", ninit, 15, 100)
u <- bph_sim(list(), days = 3650, delta = 365, param = list(PLAC = 0))
drift <- max(abs(c(diff(u$EPI / u$HYP), diff(u$STR / u$HYP), u$DHTS - 1.5, u$DHTP - 10.3,
                   u$TS - 15, u$ARS - 1, u$E1 - 1, u$E2 - 1, u$TONE - 1)))
chk("S2", "S", "Untreated: hormones, AR, enzyme and tissue ratios constant (10 y)", "-", "0", drift, 0, 1e-6)
gr <- 100 * ((u$VOL[11] / u$VOL[1])^(1 / 10) - 1)
chk("S3", "S", "Untreated prostate growth (%/y)", "Rhodes 1999 (abstract)", "1.6", gr, 1.5, 1.7)
w <- bph_sim(list(fin = 5), days = 365, delta = 1, param = list(PLAC = 0))
w2 <- mrgsim_df(bph_mod %>% param(PLAC = 0), events = ev(amt = 5, cmt = "FIN_G", ii = 1, addl = 364),
                end = 379, delta = 1)
chk("S4", "S", "Finasteride stop: serum DHT recovered 14 d after last dose (% of baseline)",
    "Steiner 1996 / label", ">= 90 %", 100 * at(w2, 379, "DHTS") / 1.5, 90, 110)
allsc <- bind_rows(lapply(names(bph_scenarios), function(nm)
  bph_sim(bph_scenarios[[nm]], days = 1460, delta = 7) %>% mutate(sc = nm)))
stv <- setdiff(names(init(bph_mod)), character(0))
chk("S5", "S", "No negative state in any of 9 scenarios over 4 y (min state value)", "-", ">= 0",
    min(as.matrix(allsc[, stv])), -1e-9, Inf)
chk("S6", "S", "IPSS stays in 0-35 in all scenarios (max)", "-", "<= 35", max(allsc$IPSS), 0, 35)
t1 <- bph_sim(list(tad = 5), days = 20, delta = 0.02); t2 <- bph_sim(list(tad = 10), days = 20, delta = 0.02)
chk("S7", "S", "Tadalafil exposure dose-proportional (AUC ratio 10/5 mg)", "Forgue 2006 (abstract)", "2.0",
    sum(t2$CTAD) / sum(t1$CTAD), 1.98, 2.02)

## ---------------------------------------------------------------- PK
cat("\n== PK ==\n")
f1 <- bph_sim(list(fin = 5), days = 1, delta = 0.002)
chk("P1", "P", "Finasteride 5 mg single dose Cmax (ng/mL)", "Steiner 1996; label 37 (27-49)", "37", max(f1$CFIN), 27, 49)
hl <- function(d, col, t1, t2) log(2) * (t2 - t1) / log(at(d, t1, col) / at(d, t2, col))
chk("P2", "P", "Finasteride terminal t1/2 (h)", "Steiner 1996 (abstract)", "4.7-7.1", 24 * hl(f1, "CFIN", 0.4, 0.9), 4.7, 7.1)
d1 <- bph_sim(list(dut = 0.5), days = 1, delta = 0.002)
chk("P3", "P", "Dutasteride 0.5 mg single-dose Cmax (ng/mL)", "Avodart label", "~2.5", max(d1$CDUT), 2.0, 3.0, "V1 fitted")
d6 <- bph_sim(list(dut = 0.5), days = 365, delta = 1)
chk("P4", "P", "Dutasteride 0.5 mg serum conc. at 6 months (ng/mL)", "Avodart label", "~40", at(d6, 182, "CDUT"), 32, 48, "CL fitted")
dstop <- mrgsim_df(bph_mod, events = ev(amt = 0.5, cmt = "DUT_G", ii = 1, addl = 364), end = 365 + 120, delta = 1)
chk("P5", "P", "Dutasteride t1/2 after stopping at steady state (weeks)", "Gisleskog 1999 (abstract): up to 5 wk",
    "3-5", hl(dstop, "CDUT", 372, 386) / 7, 3, 5.5)
chk("P6", "P", "Dutasteride t1/2 at low concentration, <1 ng/mL (days)", "Gisleskog 1999 (abstract): ~3 d",
    "~3", { dd <- bph_sim(list(dut = 0.05), days = 1, delta = 0.01);
            dl <- mrgsim_df(bph_mod, events = ev(amt = 0.05, cmt = "DUT_G"), end = 40, delta = 0.25); hl(dl, "CDUT", 10, 20) },
    2, 5, "nonlinear pathway fixed from Gisleskog")
t20 <- bph_sim(list(tad = 20), days = 1, delta = 0.002)
chk("P7", "P", "Tadalafil 20 mg single-dose Cmax (ng/mL)", "Forgue 2006 (abstract)", "378", max(t20$CTAD), 280, 470)
chk("P8", "P", "Tadalafil tmax (h)", "Forgue 2006 (abstract)", "2", 24 * t20$time[which.max(t20$CTAD)], 1, 3)
t5 <- bph_sim(list(tad = 5), days = 10, delta = 0.01)
acc <- sum(t5$CTAD[t5$time >= 9 & t5$time < 10]) / sum(t5$CTAD[t5$time >= 0 & t5$time < 1])
chk("P9", "P", "Tadalafil accumulation (AUC day 10 / day 1)", "Forgue 2006 (abstract)", "1.6", acc, 1.45, 1.8)
tm <- mrgsim_df(bph_mod, events = ev(amt = 0.4, cmt = "TAM_G", ii = 1, addl = 13), end = 18, delta = 0.01)
chk("P10", "P", "Tamsulosin apparent t1/2 after last dose (h)", "label: 14-15 h in BPH patients", "14-15",
    24 * hl(tm, "CTAM", 15, 17), 12, 17)
dx <- mrgsim_df(bph_mod, events = ev(amt = 8, cmt = "DOX_G", ii = 1, addl = 13), end = 18, delta = 0.01)
chk("P11", "P", "Doxazosin t1/2 (h)", "label: ~22 h", "22", 24 * hl(dx, "CDOX", 15, 17), 18, 26)

## ---------------------------------------------------------------- androgens
cat("\n== Androgens ==\n")
sd <- function(reg, t) { d <- bph_sim(reg, days = t, delta = 1, param = list(PLAC = 0)); d }
fin24 <- sd(list(fin = 5), 168); dut24 <- sd(list(dut = 0.5), 168); d524 <- sd(list(dut = 5), 168)
chk("H1", "F", "Finasteride 5 mg serum DHT change at 24 wk (%)", "Clark 2004 (abstract)", "-70.8",
    pct(at(fin24, 168, "DHTS"), 1.5), -75.8, -65.8)
chk("H2", "F", "Dutasteride 0.5 mg serum DHT change at 24 wk (%)", "Clark 2004 (abstract)", "-94.7",
    pct(at(dut24, 168, "DHTS"), 1.5), -96.7, -92.7)
chk("H3", "F", "Dutasteride 5 mg serum DHT change at 24 wk (%)", "Clark 2004 (abstract)", "-98.4",
    pct(at(d524, 168, "DHTS"), 1.5), -99.2, -97.4)
dl <- sd(list(dut = 0.5), 730)
chk("H4", "H", "Dutasteride serum DHT change at 24 months (%)", "Roehrborn 2002 ARIA (abstract): mean -90.2, median -93.7",
    "-90.2", pct(at(dl, 730, "DHTS"), 1.5), -95.2, -88)
chk("H5", "H", "Dutasteride serum DHT change at 2 weeks (%)", "Rittmaster 2008 (abstract)", "-84", pct(at(dl, 14, "DHTS"), 1.5), -90, -78)
chk("H6", "H", "Dutasteride serum DHT change at 1 month (%)", "Rittmaster 2008 (abstract)", "~-90", pct(at(dl, 30, "DHTS"), 1.5), -95, -85)
chk("H7", "H", "Finasteride serum DHT change at 6 months (%)", "Marks 1997 (abstract)", "-74", pct(at(fin24, 168, "DHTS"), 1.5), -80, -68)
f7 <- sd(list(fin = 5), 7)
chk("H8", "F", "Finasteride 7 d: intraprostatic DHT (% of control)", "McConnell 1992 (abstract): <= 15 %", "<= 15",
    100 * at(f7, 7, "DHTP") / 10.3, 10, 15.5)
chk("H9", "F", "Dutasteride 3 mo: intraprostatic DHT change (%)", "Wurzel 2007 (abstract)", "-94", pct(at(dl, 91, "DHTP"), 10.3), -99, -90)
chk("H10", "H", "Dutasteride 2 wk: intraprostatic DHT change (%)", "Rittmaster 2008 (abstract)", "-83", pct(at(dl, 14, "DHTP"), 10.3), -89, -77)
chk("H11", "H", "Dutasteride 1 mo: intraprostatic DHT change (%)", "Rittmaster 2008 (abstract)", "-90", pct(at(dl, 30, "DHTP"), 10.3), -96, -84)
chk("H12", "H", "Dutasteride 3 mo: intraprostatic T below control DHT (nmol/kg)", "Wurzel 2007 (abstract): < 11.1",
    "< 11.1", at(dl, 91, "TPR"), 0.7, 11.1)
chk("H13", "H", "Dutasteride serum T change at 24 wk (%)", "Clark 2004: rises, stays in normal range", "+5..+30",
    pct(at(dut24, 168, "TS"), 15), 5, 30)
fs <- mrgsim_df(bph_mod %>% param(PLAC = 0), events = ev(amt = 5, cmt = "FIN_G"), end = 6, delta = 0.25)
chk("H14", "H", "Single finasteride dose: serum DHT suppression at 72 h (%)", "Steiner 1996 (abstract): up to 4 d",
    "> 20", -pct(at(fs, 3, "DHTS"), 1.5), 20, 70)

## ---------------------------------------------------------------- volume and PSA
cat("\n== Prostate volume and PSA ==\n")
mk <- function(reg, days, v0, psa0 = 2.8, n = 200, vmin = 25) bph_trial(reg, days = days, vmean = v0, psa0 = psa0, n = n, vmin = vmin)
mfin <- mk(list(fin = 5), 365, 45); mpl <- mk(list(), 365, 45)
fe <- bph_sim(list(fin = 5), days = 182, delta = 1, param = list(V0 = 45))
chk("V1", "F", "Finasteride 6 mo: total prostate volume change (%)", "Marks 1997 (abstract)", "-21", at(mfin, 182, "dVOLpct"), -24, -18)
chk("V2", "F", "Finasteride 6 mo: epithelial volume change (%)", "Marks 1997 (abstract): inner gland -55", "-55",
    pct(at(fe, 182, "EPI"), fe$EPI[1]), -60, -50)
chk("V3", "F", "Finasteride 6 mo: PSA change (%)", "Marks 1997 (abstract)", "-48", at(mfin, 182, "dPSApct"), -53, -43)
aria <- mk(list(dut = 0.5), 730, 54, 4.0, vmin = 30); ariap <- mk(list(), 730, 54, 4.0, vmin = 30)
chk("V4", "H", "Dutasteride 24 mo: total prostate volume change (%)", "Roehrborn 2002 ARIA (abstract)", "-25.7",
    at(aria, 730, "dVOLpct"), -30.7, -20.7)
gfin <- mk(list(fin = 5), 365, 60); gpl <- mk(list(), 365, 60)
chk("V5", "H", "Finasteride 12 mo: volume change minus placebo (pct points)", "Gormley 1992 (abstract): -19 vs -3",
    "-16", at(gfin, 365, "dVOLpct") - at(gpl, 365, "dVOLpct"), -21, -11)
edut <- mk(list(dut = 0.5), 365, 54); efin <- mk(list(fin = 5), 365, 54)
chk("V6", "H", "EPICS 12 mo: dutasteride minus finasteride volume change (pct points)", "Nickel 2011 (abstract): no difference",
    "~0 (-26.7 vs -26.3)", at(edut, 365, "dVOLpct") - at(efin, 365, "dVOLpct"), -3, 3)
cb <- list(tam = list(tam = 0.4), dut = list(dut = 0.5), combo = list(dut = 0.5, tam = 0.4))
comb <- lapply(cb, function(r) bph_trial(r, days = 1460, vmean = 55, ipss0 = 16.5, qmax0 = 10.7, psa0 = 4.0, n = 200, vmin = 30))
chk("V6b", "H", "EPICS 12 mo: dutasteride volume change (%)", "Nickel 2011 (full text)", "-26.7", at(edut, 365, "dVOLpct"), -31.7, -21.7)
chk("V6c", "H", "EPICS 12 mo: finasteride volume change (%)", "Nickel 2011 (full text)", "-26.3", at(efin, 365, "dVOLpct"), -31.3, -21.3)
chk("V7", "H", "CombAT 4 y volume change: dutasteride (%)", "Roehrborn 2010 (full text)", "-28.0", at(comb$dut, 1460, "dVOLpct"), -33, -23)
chk("V8", "H", "CombAT 4 y volume change: combination (%)", "Roehrborn 2010 (full text)", "-27.3", at(comb$combo, 1460, "dVOLpct"), -32.3, -22.3)
chk("V9", "H", "CombAT 4 y volume change: tamsulosin (%)", "Roehrborn 2010 (full text)", "+4.6", at(comb$tam, 1460, "dVOLpct"), 1.6, 9.6)
chk("V10", "H", "Dutasteride 12 mo PSA change (%)", "Steiner 1996 / label: 5ARI halve PSA", "~-50", at(aria, 365, "dPSApct"), -60, -40)
chk("V11", "H", "Finasteride 12 mo PSA change (%)", "Steiner 1996 (abstract): halve PSA", "~-50", at(gfin, 365, "dPSApct"), -60, -40)

## ---------------------------------------------------------------- symptoms and flow
cat("\n== Symptoms and flow ==\n")
va <- function(r) bph_trial(r, days = 365, vmean = 37.5, ipss0 = 16, qmax0 = 10.5, n = 200, vmin = 15)
vap <- va(list()); vad <- va(list(dox = 8)); vaf <- va(list(fin = 5))
chk("F1", "F", "VA 1 y: alpha-blocker (doxazosin 8 mg for terazosin 10 mg) IPSS minus placebo", "Lepor 1996 (abstract): -6.1 vs -2.6",
    "-3.5", at(vad, 365, "dIPSS") - at(vap, 365, "dIPSS"), -4.0, -3.0)
chk("F2", "F", "VA 1 y: alpha-blocker Qmax minus placebo (mL/s)", "Lepor 1996 (abstract): +2.7 vs +1.4", "+1.3",
    at(vad, 365, "dQMAX") - at(vap, 365, "dQMAX"), 1.0, 1.6)
chk("F3", "H", "VA 1 y: placebo IPSS change", "Lepor 1996 (abstract)", "-2.6", at(vap, 365, "dIPSS"), -3.6, -1.6)
chk("F4", "H", "VA 1 y: placebo Qmax change (mL/s)", "Lepor 1996 (abstract)", "+1.4", at(vap, 365, "dQMAX"), 0.4, 2.0)
chk("X1", "X", "VA 1 y (37.5 mL): finasteride IPSS minus placebo (must be small)", "Lepor 1996 (abstract): -3.2 vs -2.6",
    "-0.6", at(vaf, 365, "dIPSS") - at(vap, 365, "dIPSS"), -1.5, 0.3)
chk("X2", "X", "VA 1 y: finasteride Qmax minus placebo (must be small)", "Lepor 1996 (abstract): +1.6 vs +1.4", "+0.2",
    at(vaf, 365, "dQMAX") - at(vap, 365, "dQMAX"), -0.3, 0.9)
chk("F5", "H", "Gormley 12 mo (60 mL): finasteride Qmax minus placebo (mL/s)", "Gormley 1992 (abstract): +1.6 vs +0.2", "+1.4",
    at(gfin, 365, "dQMAX") - at(gpl, 365, "dQMAX"), 0.8, 2.0)
pl <- function(r) bph_trial(r, days = 1460, vmean = 55, ipss0 = 15, qmax0 = 11, psa0 = 2.8, n = 300, vmin = 25)
plp <- pl(list()); plf <- pl(list(fin = 5))
chk("F6", "F", "PLESS 4 y: placebo symptom change", "McConnell 1998 (abstract)", "-1.3", at(plp, 1460, "dIPSS"), -1.8, -0.8)
chk("F7", "H", "PLESS 4 y: finasteride symptom change", "McConnell 1998 (abstract)", "-3.3", at(plf, 1460, "dIPSS"), -4.3, -2.3)
chk("F8", "H", "ARIA 24 mo: dutasteride IPSS change (absolute)", "Roehrborn 2002 (abstract)", "-4.5", at(aria, 730, "dIPSS"), -5.5, -3.5)
chk("F9", "H", "ARIA 24 mo: dutasteride Qmax change (absolute, mL/s)", "Roehrborn 2002 (abstract)", "+2.2", at(aria, 730, "dQMAX"), 1.6, 2.8)
td <- function(dose) bph_trial(if (dose > 0) list(tad = dose) else list(), days = 84, vmean = 40, ipss0 = 18, qmax0 = 10, n = 100)
tdp <- td(0); td25 <- td(2.5); td5 <- td(5); td10 <- td(10); td20 <- td(20)
chk("F10", "F", "Tadalafil dose-finding 12 wk: placebo IPSS change", "Roehrborn 2008 (abstract)", "-2.3", at(tdp, 84, "dIPSS"), -2.8, -1.8)
chk("F11", "F", "Tadalafil 5 mg 12 wk IPSS change", "Roehrborn 2008 (abstract)", "-4.9", at(td5, 84, "dIPSS"), -5.4, -4.4)
chk("F12", "F", "Tadalafil 2.5 mg 12 wk IPSS change", "Roehrborn 2008 (abstract)", "-3.9", at(td25, 84, "dIPSS"), -4.6, -3.2)
chk("F13", "F", "Tadalafil 10 mg 12 wk IPSS change", "Roehrborn 2008 (abstract)", "-5.2", at(td10, 84, "dIPSS"), -5.9, -4.5)
chk("F14", "F", "Tadalafil 20 mg 12 wk IPSS change", "Roehrborn 2008 (abstract)", "-5.2", at(td20, 84, "dIPSS"), -5.9, -4.5)
chk("X3", "X", "Tadalafil 5 mg 12 wk Qmax minus placebo (no significant effect)", "Roehrborn 2008 (abstract)", "~0",
    at(td5, 84, "dQMAX") - at(tdp, 84, "dQMAX"), -0.5, 0.8)
oe <- function(r) bph_trial(r, days = 84, vmean = 45, ipss0 = 17, qmax0 = 10, n = 100)
oep <- oe(list()); oet <- oe(list(tad = 5)); oem <- oe(list(tam = 0.4))
chk("F15", "F", "Oelke 2012 12 wk: tadalafil IPSS minus placebo", "Oelke 2012 (abstract)", "-2.1", at(oet, 84, "dIPSS") - at(oep, 84, "dIPSS"), -2.8, -1.4)
chk("F16", "F", "Oelke 2012 12 wk: tamsulosin IPSS minus placebo", "Oelke 2012 (abstract)", "-1.5", at(oem, 84, "dIPSS") - at(oep, 84, "dIPSS"), -2.2, -0.8)
chk("F17", "H", "Oelke 2012 week 1: tamsulosin IPSS minus placebo", "Oelke 2012 (abstract)", "-1.5", at(oem, 7, "dIPSS") - at(oep, 7, "dIPSS"), -2.2, -0.8)
chk("F18", "F", "Oelke 2012 week 1: tadalafil IPSS minus placebo", "Oelke 2012 (abstract)", "-1.5", at(oet, 7, "dIPSS") - at(oep, 7, "dIPSS"), -2.2, -0.8)
tgt <- data.frame(arm = c("combo", "dut", "tam"), i2 = c(-6.2, -4.9, -4.3), i4 = c(-6.3, -5.3, -3.8),
                  q2 = c(2.4, 1.9, 0.9), q4 = c(2.4, 2.0, 0.7))
k <- 19
for (i in seq_len(nrow(tgt))) {
  a <- tgt$arm[i]
  chk(paste0("F", k), "H", sprintf("CombAT 2 y IPSS change: %s", a), "Roehrborn 2008 (full text)", tgt$i2[i], at(comb[[a]], 730, "dIPSS"), tgt$i2[i] - 1, tgt$i2[i] + 1); k <- k + 1
  chk(paste0("F", k), "H", sprintf("CombAT 4 y IPSS change: %s", a), "Roehrborn 2010 (full text)", tgt$i4[i], at(comb[[a]], 1460, "dIPSS"), tgt$i4[i] - 1, tgt$i4[i] + 1); k <- k + 1
  chk(paste0("F", k), "H", sprintf("CombAT 2 y Qmax change: %s", a), "Roehrborn 2008 (full text)", tgt$q2[i], at(comb[[a]], 730, "dQMAX"), tgt$q2[i] - 0.6, tgt$q2[i] + 0.6); k <- k + 1
  chk(paste0("F", k), "H", sprintf("CombAT 4 y Qmax change: %s", a), "Roehrborn 2010 (full text)", tgt$q4[i], at(comb[[a]], 1460, "dQMAX"), tgt$q4[i] - 0.6, tgt$q4[i] + 0.6); k <- k + 1
}
chk(paste0("F", k), "H", "CombAT: combination better than dutasteride at 3 mo (IPSS difference)", "Roehrborn 2008 (abstract)", "< 0",
    at(comb$combo, 91, "dIPSS") - at(comb$dut, 91, "dIPSS"), -10, -0.3); k <- k + 1
chk(paste0("F", k), "H", "CombAT: combination better than tamsulosin at 9 mo (IPSS difference)", "Roehrborn 2008 (abstract)", "< 0",
    at(comb$combo, 273, "dIPSS") - at(comb$tam, 273, "dIPSS"), -10, -0.3); k <- k + 1

## ---------------------------------------------------------------- events
cat("\n== AUR and surgery ==\n")
chk("E1", "F", "PLESS 4 y placebo: acute urinary retention (%)", "McConnell 1998 (abstract)", "7", 100 * at(plp, 1460, "AUR"), 6, 8)
chk("E2", "F", "PLESS 4 y placebo: BPH surgery (%)", "McConnell 1998 (abstract)", "10", 100 * at(plp, 1460, "SURG"), 9, 11)
rr <- function(a, b, col, t) 100 * (1 - at(a, t, col) / at(b, t, col))
chk("E3", "F", "PLESS 4 y finasteride: AUR risk reduction (%)", "McConnell 1998 (abstract)", "57 (40-69)", rr(plf, plp, "AUR", 1460), 50, 64)
chk("E4", "F", "PLESS 4 y finasteride: surgery risk reduction (%)", "McConnell 1998 (abstract)", "55 (41-65)", rr(plf, plp, "SURG", 1460), 48, 62)
mb <- function(lo, hi) { v <- bph_vpop(2000, 43, cv = 0.45, vmin = 15, vmax = 150, seed = 3); v <- v[v >= lo & v < hi]
  d <- mrgsim_df(bph_mod, idata = data.frame(ID = seq_along(v), V0 = v), end = 730, delta = 730, obsonly = TRUE)
  100 * mean(d$AUR[d$time == 730]) }
chk("E5", "H", "Marberger 2000: 2-y placebo AUR, volume >= 40 mL (%)", "Marberger 2000 (abstract)", "4.2", mb(40, 999), 2.7, 5.7)
chk("E6", "H", "Marberger 2000: 2-y placebo AUR, volume < 40 mL (%)", "Marberger 2000 (abstract)", "1.6", mb(0, 40), 0.8, 2.4)
chk("E7", "H", "ARIA 24 mo dutasteride: AUR risk reduction (%)", "Roehrborn 2002 (abstract)", "57", rr(aria, ariap, "AUR", 730), 42, 72)
chk("E8", "H", "ARIA 24 mo dutasteride: surgery risk reduction (%)", "Roehrborn 2002 (abstract)", "48", rr(aria, ariap, "SURG", 730), 33, 63)
mt <- function(r) bph_trial(r, days = 1642, vmean = 36.3, ipss0 = 17, qmax0 = 10.5, psa0 = 2.4, n = 300, vmin = 15)
mtp <- mt(list()); mtd <- mt(list(dox = 8)); mtf <- mt(list(fin = 5)); mtc <- mt(list(fin = 5, dox = 8))
chk("X4", "X", "MTOPS: doxazosin AUR risk reduction (not significant)", "McConnell 2003 (abstract)", "n.s.", rr(mtd, mtp, "AUR", 1642), -15, 40, "few events: a non-significant estimate can be sizeable")
chk("X5", "X", "MTOPS: doxazosin invasive-therapy risk reduction (not significant)", "McConnell 2003 (abstract)", "n.s.", rr(mtd, mtp, "SURG", 1642), -15, 15)
chk("E9", "H", "MTOPS: finasteride AUR risk reduction (%)", "McConnell 2003 (full text)", "68", rr(mtf, mtp, "AUR", 1642), 53, 83)
chk("E10", "H", "MTOPS: combination AUR risk reduction (%)", "McConnell 2003 (full text)", "81", rr(mtc, mtp, "AUR", 1642), 66, 96)
chk("E11", "H", "MTOPS: finasteride invasive-therapy risk reduction (%)", "McConnell 2003 (full text)", "64", rr(mtf, mtp, "SURG", 1642), 49, 79)
chk("E12", "H", "MTOPS: combination invasive-therapy risk reduction (%)", "McConnell 2003 (full text)", "67", rr(mtc, mtp, "SURG", 1642), 52, 82)
chk("E13", "H", "CombAT 4 y AUR or surgery: tamsulosin (%)", "Roehrborn 2010 (full text)", "11.9", 100 * at(comb$tam, 1460, "AUR_SURG"), 8.9, 14.9)
chk("E14", "H", "CombAT 4 y AUR or surgery: dutasteride (%)", "Roehrborn 2010 (full text)", "5.2", 100 * at(comb$dut, 1460, "AUR_SURG"), 3.2, 7.2)
chk("E15", "H", "CombAT 4 y AUR or surgery: combination (%)", "Roehrborn 2010 (full text)", "4.2", 100 * at(comb$combo, 1460, "AUR_SURG"), 2.2, 6.2)
chk("X6", "X", "Tadalafil 1 y: prostate volume change vs untreated (pct points)", "Roehrborn 2008: no structural effect", "0",
    { a <- bph_sim(list(tad = 5), days = 365, delta = 365); b <- bph_sim(list(), days = 365, delta = 365); pct(at(a, 365, "VOL"), at(b, 365, "VOL")) }, -0.5, 0.5)

## ---------------------------------------------------------------- cross-check
## Added 2026-12-13 by a second session that validated this disease in parallel
## and built an independent v2 (see bph_validation_report.md, section 8). These
## held-out data were used by that build but not by this one.
cat("\n== Cross-check (parallel session) ==\n")
cast <- function(v0 = 50) {
  m  <- mrgsolve::param(bph_mod, list(V0 = v0, PLAC = 0, CASTF = 0.05))
  o1 <- as.data.frame(mrgsim(m, end = 182, delta = 1))
  st <- as.list(o1[nrow(o1), names(as.list(init(bph_mod)))])
  o2 <- mrgsim_df(init(mrgsolve::param(m, list(CASTF = 1)), st), end = 182, delta = 1)
  list(on = o1, off = o2, v0 = v0)
}
cs <- cast(50)
chk("C1", "H", "LHRH agonist 6 mo: volume (% of initial)", "Peters 1987 (abstract)", "75.8",
    100 * at(cs$on, 182, "VOL") / cs$v0, 70, 82)
chk("C2", "H", "LHRH agonist: volume change month 4 -> 6 (points; plateau)", "Peters 1987 (abstract)", "plateau",
    100 * (at(cs$on, 182, "VOL") - at(cs$on, 122, "VOL")) / cs$v0, -3, 0)
chk("C3", "H", "6 mo after LHRH stop: volume (% of initial)", "Peters 1987 (abstract)", "99",
    100 * at(cs$off, 182, "VOL") / cs$v0, 93, 104)
cf  <- bph_trial(list(fin = 5, tad = 5), days = 182, vmean = 50, ipss0 = 17, n = 100, times = c(0, 28, 84, 182))
cf0 <- bph_trial(list(fin = 5), days = 182, vmean = 50, ipss0 = 17, n = 100, times = c(0, 28, 84, 182))
chk("C4", "H", "Casabe wk 4: tadalafil+finasteride minus finasteride IPSS", "Casabe 2014 (abstract)", "-1.7",
    at(cf, 28, "dIPSS") - at(cf0, 28, "dIPSS"), -2.7, -0.7)
chk("C5", "H", "Casabe wk 12: tadalafil+finasteride minus finasteride IPSS", "Casabe 2014 (abstract)", "-1.4",
    at(cf, 84, "dIPSS") - at(cf0, 84, "dIPSS"), -2.4, -0.4)
chk("C6", "H", "Casabe wk 26: tadalafil+finasteride minus finasteride IPSS", "Casabe 2014 (abstract)", "-1.0",
    at(cf, 182, "dIPSS") - at(cf0, 182, "dIPSS"), -2.0, 0)

## ---------------------------------------------------------------- summary
tab <- bind_rows(res)
write.csv(tab, "bph_calibration.csv", row.names = FALSE)
cat("\n== Summary ==\n")
print(table(tab$type, tab$pass))
cat(sprintf("\n%d / %d checks pass\n", sum(tab$pass), nrow(tab)))
if (any(!tab$pass)) { cat("\nMisses:\n"); print(tab[!tab$pass, c("id", "check", "target", "model", "accept")], row.names = FALSE) }

cat("\n== Scenario table (CombAT-like patients, mean 55 mL, IPSS 16.5, Qmax 10.7, PSA 4.0; VP n = 100) ==\n")
sct <- bph_scenario_table()
print(sct %>% transmute(scenario, year = time / 365, dIPSS = round(dIPSS, 2), dQMAX = round(dQMAX, 2),
                        dVOL = round(dVOLpct, 1), dPSA = round(dPSApct, 1), AUR = round(100 * AUR, 2),
                        SURG = round(100 * SURG, 2)) %>% as.data.frame(), row.names = FALSE)
