## =============================================================================
## Beta-thalassaemia QSP v2 - validation and calibration checks
## Run from this directory:  Rscript bth_validation.R
## Writes bth_calibration.csv; console output is saved as bth_validation_output.txt
## Type: S = structural, P = PK, F = fitted target, H = held-out (not used in fitting),
##       X = falsifier (the model must NOT show an effect the trials did not show)
## =============================================================================
suppressPackageStartupMessages({ source("bth_mrgsolve_model.R") })
options(width = 170)
set.seed(20261213)

res <- list()
chk <- function(id, type, what, source, target, model, lo, hi, note = "") {
  pass <- is.finite(model) && model >= lo && model <= hi
  res[[length(res) + 1]] <<- data.frame(id = id, type = type, check = what, source = source,
    target = as.character(target), model = signif(model, 4), accept = sprintf("[%g, %g]", lo, hi),
    pass = pass, note = note, stringsAsFactors = FALSE)
  cat(sprintf("%-4s %-2s %-5s %-66s target %-16s model %10.4g\n", id, type,
              ifelse(pass, "PASS", "MISS"), substr(what, 1, 66), target, model))
}
at <- function(d, t, col) d[[col]][which.min(abs(d$time - t))]

## Reference patients -----------------------------------------------------------
SEV_NTDT <- 0.61     # non-transfusion-dependent reference (baseline Hb ~8.2, BEYOND)
SEV_TDT  <- 0.86     # transfusion-dependent reference (BELIEVE)

## untreated (no transfusion) steady state
b_healthy <- bth_baseline(list(SEV = 0))
b_ntdt    <- bth_baseline(list(SEV = SEV_NTDT))
b_tdt     <- bth_baseline(list(SEV = SEV_TDT))

## a patient already on a chronic transfusion programme, at a given LIC / T2*
on_programme <- function(sev = SEV_TDT, wt = 70, lic = 6, t2 = 25, years = 1) {
  s <- bth_set_iron(bth_baseline(list(SEV = sev), wt = wt), lic, t2, wt)
  r <- bth_run(list(), days = 365 * years, delta = 365 * years,
               pars = list(SEV = sev, TXMODE = 1), wt = wt, init_state = s)
  s2 <- as.list(r[nrow(r), names(init(bth_mod))])
  s2$CTX <- 0
  bth_set_iron(s2, lic, t2, wt)
}

## ------------------------------------------------------------------ structural
cat("\n== Structural ==\n")
chk("S1", "S", "Model compiles; number of ODE states", "-", ">= 15", length(init(bth_mod)), 15, 100)

h <- bth_sim(list(), days = 3650, delta = 365, pars = list(SEV = 0))
drift <- max(abs(c(h$HB - 14.5, h$EPO - 10, h$HEP - 25, (h$LIC - h$LIC[1]) * 10,
                   h$TSATP - 30, h$RETPCT - h$RETPCT[1], h$SFERR - h$SFERR[1])))
chk("S2", "S", "Healthy parameterisation is an exact fixed point (max drift, 10 y)",
    "-", "0", drift, 0, 1e-2)

## iron mass balance over a year of transfusion + chelation
mb <- bth_run(list(dfx = 30), days = 365, delta = 0.05, pars = list(SEV = SEV_TDT, TXMODE = 1),
              init_state = on_programme(lic = 10, t2 = 20))
trap <- function(x) sum((head(x, -1) + tail(x, -1)) / 2 * diff(mb$time))
dFe   <- at(mb, 365, "BODYFE") - at(mb, 0, "BODYFE")
inFe  <- sum(diff(mb$UNITS)) * 208 + trap(mb$ABSFE)       # transfused + absorbed
outFe <- 365 * 1.0 + trap(mb$CHELFE) + trap(mb$CHELCAR)                      # basal loss + chelated
bal   <- (dFe - (inFe - outFe)) / max(1, abs(inFe))
chk("S3", "S", "Iron mass balance closes: d(body iron) = transfused + absorbed - loss - chelated",
    "-", "0", abs(bal), 0, 0.02)

allsc <- do.call(rbind, lapply(names(bth_scenarios), function(nm) bth_scenario(nm, days = 1460, delta = 14)))
stv <- names(init(bth_mod))
chk("S4", "S", "No negative state in any of 11 scenarios over 4 y (min state)", "-", ">= 0",
    min(as.matrix(allsc[, stv])), -1e-6, Inf)

u <- bth_run(list(), days = 730, delta = 30, pars = list(SEV = SEV_TDT), init_state = b_tdt)
chk("S5", "S", "Untreated erythron is at steady state while iron keeps loading (% Hb drift, 2 y)",
    "-", "0", 100 * abs(u$HB[nrow(u)] / u$HB[1] - 1), 0, 1,
    sprintf("LIC %.1f -> %.1f over the same 2 y", u$LIC[1], u$LIC[nrow(u)]))

hbsev <- sapply(c(0.2, 0.4, 0.6, 0.8, 1.0), function(s)
  bth_run(list(), days = 1, delta = 1, pars = list(SEV = s), init_state = bth_baseline(list(SEV = s)))$HB[1])
chk("S6", "S", "Haemoglobin falls monotonically with severity (max positive step)", "-", "< 0",
    max(diff(hbsev)), -Inf, 0)

tx <- bth_run(list(), days = 365, delta = 7, pars = list(SEV = SEV_TDT, TXMODE = 1),
              init_state = on_programme())
chk("S7", "S", "Transfusion programme holds the pre-transfusion Hb at its 9.8 g/dL target",
    "Cappellini 2014 TIF guideline 9-10.5", "9.8", mean(tx$HB), 9.3, 10.5)

l1 <- bth_sim(list(lus = 0.25), days = 63, delta = 0.5, pars = list(SEV = SEV_NTDT))
l2 <- bth_sim(list(lus = 1.25), days = 63, delta = 0.5, pars = list(SEV = SEV_NTDT))
chk("S8", "S", "Luspatercept exposure dose-proportional (AUC ratio 1.25/0.25 mg/kg)",
    "Chen 2021 (abstract): linear PK", "5.0", sum(l2$CLUSP) / sum(l1$CLUSP), 4.95, 5.05)

## -------------------------------------------------------------------------- PK
cat("\n== PK ==\n")
p <- bth_sim(list(lus = 1.0), days = 21, delta = 0.25, pars = list(SEV = SEV_NTDT))
hl <- function(d, col, t1, t2) log(2) * (t2 - t1) / log(at(d, t1, col) / at(d, t2, col))
chk("P1", "P", "Luspatercept terminal half-life (d)", "Reblozyl label ~11 d", "11",
    hl(p, "CLUSP", 15, 21), 9, 14)
chk("P2", "P", "Luspatercept 1 mg/kg: time to peak concentration (d)",
    "Reblozyl label: tmax ~7 d", "7", p$time[which.max(p$CLUSP)], 5, 9)

d <- bth_sim(list(dfx = 20), days = 30, delta = 0.02, pars = list(SEV = SEV_TDT))
chk("P3", "P", "Deferasirox terminal half-life (h)", "Piga 2006 (abstract): 8-16 h", "8-16",
    24 * hl(d, "CDFXC", 0.4, 1.0), 8, 16)
chk("P4", "P", "Deferasirox 20 mg/kg single dose Cmax (umol/L)",
    "Piga 2006 / Exjade label: ~20-40 uM", "20-40", max(d$CDFXC[d$time < 1]) / 0.3734, 18, 45)
d30 <- bth_sim(list(dfx = 30), days = 30, delta = 0.02, pars = list(SEV = SEV_TDT))
chk("P5", "P", "Deferasirox exposure dose-proportional (AUCss ratio 30/20 mg/kg)",
    "Sechaud 2009 (abstract): dose-proportional", "1.5",
    mean(d30$CDFXC[d30$time > 28]) / mean(d$CDFXC[d$time > 28]), 1.45, 1.55)

f <- bth_sim(list(dfp = 75), days = 3, delta = 0.002, pars = list(SEV = SEV_TDT))
day3 <- f[f$time >= 2 & f$time < 3, ]
chk("P6", "P", "Deferiprone 75 mg/kg/d: AUC0-24 at steady state (mg.h/L)",
    "Fassos 1994 (abstract): 6763 mg.min/L = 112.7 mg.h/L", "112.7", 24 * mean(day3$CDFPC), 95, 130,
    "CL/F fitted to this value")
chk("P7", "P", "Deferiprone terminal half-life (h)", "Fassos 1996 / label ~1.9 h", "1.9",
    24 * hl(f, "CDFPC", 2.28, 2.32), 1.5, 2.5)

o <- bth_sim(list(dfo = 40), days = 3, delta = 0.002, pars = list(SEV = SEV_TDT))
chk("P8", "P", "Deferoxamine 40 mg/kg over 8 h: steady-state plasma concentration (mg/L)",
    "Porter 2001 (review): ~3-10 mg/L", "3-10", max(o$CDFOC), 3, 10)
chk("P9", "P", "Deferoxamine half-life (min)", "Porter 2001: ~20 min", "20",
    24 * 60 * hl(o, "CDFOC", 0.3400, 0.3500), 10, 35)

hu <- bth_sim(list(hu = 20), days = 2, delta = 0.002, pars = list(SEV = SEV_NTDT))
chk("P10", "P", "Hydroxyurea 20 mg/kg Cmax (mg/L)", "label / Charache: ~15-30", "15-30",
    max(hu$CHUC), 12, 32)
chk("P11", "P", "Hydroxyurea half-life (h)", "label ~3-4 h", "3-4",
    24 * hl(hu, "CHUC", 0.3, 0.5), 2.5, 5)

## ------------------------------------------------------------- healthy physiology
cat("\n== Healthy and untreated physiology ==\n")
hb0 <- bth_run(list(), days = 1, delta = 1, pars = list(SEV = 0), init_state = b_healthy)
chk("F1", "F", "Healthy haemoglobin (g/dL)", "reference physiology", "14.5", hb0$HB[1], 14.4, 14.6)
chk("F2", "F", "Healthy serum EPO (IU/L)", "reference physiology", "10", hb0$EPO[1], 9, 11)
chk("F3", "F", "Healthy serum hepcidin (nM)", "Ganz 2008 (abstract): 1-100 nM, mean ~25", "25",
    hb0$HEP[1], 20, 30)
chk("F4", "F", "Healthy transferrin saturation (%)", "reference physiology", "30", hb0$TSATP[1], 25, 35)
chk("F5", "F", "Healthy LIC (mg Fe/g dw)", "Angelucci 2000 (abstract): normal <1.8", "~1.2",
    hb0$LIC[1], 0.5, 1.8)
chk("H1", "H", "Healthy cardiac T2* (ms)", "Anderson 2001 (abstract): normal 52 +/- 16; >20 normal",
    ">20", hb0$T2STAR[1], 20, 70)
chk("H2", "H", "Healthy reticulocytes (%)", "reference physiology 0.5-2.0", "0.5-2", hb0$RETPCT[1], 0.5, 2.0)

n0 <- bth_run(list(), days = 1, delta = 1, pars = list(SEV = SEV_NTDT), init_state = b_ntdt)
chk("F6", "F", "NTDT reference patient baseline Hb (g/dL)",
    "Taher 2022 BEYOND (abstract): mean 8.2", "8.2", n0$HB[1], 7.8, 8.6, "SEV chosen to match")
t0 <- bth_run(list(), days = 1, delta = 1, pars = list(SEV = SEV_TDT), init_state = b_tdt)
chk("H3", "H", "Untransfused TDT patient: haemoglobin (g/dL)",
    "untreated beta-thalassaemia major 3-7 g/dL", "3-7", t0$HB[1], 3, 7)
chk("H4", "H", "Untransfused TDT: erythroid marrow expansion (x normal)",
    "Centis 2000 / Rund 2005: 5-10x", "5-10", t0$MARROW[1], 4, 10)
chk("H5", "H", "Untransfused TDT: ineffective erythropoiesis (fraction of precursors lost)",
    "Centis 2000 (abstract): apoptosis of ~80 % of polychromatophilic precursors", "0.7-0.95",
    t0$IEFRAC[1], 0.7, 0.95)
chk("H6", "H", "Untransfused TDT: serum EPO (IU/L)",
    "O'Donnell 2007 / Nathan: hundreds to thousands at Hb < 7", "300-3000", t0$EPO[1], 300, 3000)
chk("H7", "H", "Untransfused thalassaemia: hepcidin as a fraction of normal",
    "Origa 2007 (abstract): hepcidin low in NTDT despite iron loading", "< 0.35",
    n0$HEP[1] / 25, 0, 0.35)
chk("H8", "H", "Untransfused thalassaemia: erythroferrone (x normal)",
    "Kautz 2014 / Ganz 2017: markedly raised", "> 3", n0$ERFEX[1], 3, 200)
chk("H9", "H", "NTDT transferrin saturation (%)", "Taher 2010 (abstract): TSAT > 70 % usual", "> 70",
    n0$TSATP[1], 70, 101)
chk("H10", "H", "NTDT reticulocytes (%)", "thalassaemia intermedia 2-8 %", "2-8", n0$RETPCT[1], 1.5, 8)

## NTDT iron loading without transfusion
nt <- bth_run(list(), days = 365 * 10, delta = 365, pars = list(SEV = SEV_NTDT), init_state = b_ntdt)
chk("H11", "H", "NTDT: LIC increase per year without transfusion (mg Fe/g dw per y)",
    "Musallam 2011 (abstract): LIC rises with age, ~0.38/y", "0.2-0.8",
    (nt$LIC[nrow(nt)] - nt$LIC[1]) / 10, 0.2, 0.8)
chk("H12", "H", "NTDT after 10 y: cardiac T2* stays normal although the liver is loaded (ms)",
    "Origa 2008 / Taher 2010: myocardial iron rare in NTDT", "> 20", nt$T2STAR[nrow(nt)], 20, 70,
    sprintf("LIC reaches %.1f mg/g dw", nt$LIC[nrow(nt)]))

## ------------------------------------------------------------------ transfusion
cat("\n== Transfusion ==\n")
s_tx <- on_programme()
txr <- bth_run(list(), days = 168, delta = 7, pars = list(SEV = SEV_TDT, TXMODE = 1), init_state = s_tx)
chk("H13", "H", "Transfusion burden on a standard programme (units/12 weeks)",
    "Cappellini 2020 BELIEVE (abstract): median 6.1", "6.1", at(txr, 84, "UNITS"), 4.5, 9.0)
one <- bth_run(list(), days = 2, delta = 0.5, pars = list(SEV = SEV_TDT, TXMODE = 1, KTX = 1e5),
               init_state = b_tdt)
chk("H14", "H", "Haemoglobin rise per transfused unit (g/dL per unit)",
    "60 g Hb per unit in 5 L of blood", "1.2",
    (one$HB[3] - one$HB[1]) / (one$UNITS[3] - one$UNITS[1]), 1.0, 1.4)
nochel <- bth_run(list(), days = 365, delta = 30, pars = list(SEV = SEV_TDT, TXMODE = 1),
                  init_state = on_programme(lic = 3, t2 = 35))
chk("H15", "H", "Transfusion without chelation: LIC gain per year (mg Fe/g dw)",
    "0.3-0.5 mg Fe/kg/d transfusional loading", "6-14",
    nochel$LIC[nrow(nochel)] - nochel$LIC[1], 6, 14)
stop_tx <- bth_run(list(), days = 180, delta = 7, pars = list(SEV = SEV_TDT, TXMODE = 0),
                   init_state = s_tx)
chk("X1", "X", "Stopping transfusion returns Hb to the untransfused baseline (g/dL at 6 months)",
    "transfusion does not cure ineffective erythropoiesis", "~4.9",
    stop_tx$HB[nrow(stop_tx)], t0$HB[1] - 0.6, t0$HB[1] + 0.6)

## ------------------------------------------------------------------- chelation
cat("\n== Chelation ==\n")
chel1y <- function(reg, lic, t2 = 13, pars = list()) {
  r <- bth_run(reg, days = 365, delta = 7, pars = c(list(SEV = SEV_TDT, TXMODE = 1), pars),
               init_state = on_programme(lic = lic, t2 = t2))
  c(dLIC = r$LIC[nrow(r)] - r$LIC[1], dT2 = 100 * (r$T2STAR[nrow(r)] / r$T2STAR[1] - 1),
    dSF = r$SFERR[nrow(r)] - r$SFERR[1], Hb0 = r$HB[1], Hb1 = r$HB[nrow(r)])
}
c_dfx20 <- chel1y(list(dfx = 20), 8.5)
chk("F7", "F", "Deferasirox 20 mg/kg for 1 y: change in LIC (mg Fe/g dw)",
    "Piga 2006 (abstract): 8.5 -> 6.6", "-1.9", c_dfx20["dLIC"], -2.6, -1.2, "KCHD fitted here")
c_dfo40 <- chel1y(list(dfo = 40, dfo_days = 5), 7.9)
chk("F8", "F", "Deferoxamine 40 mg/kg 5 nights/wk for 1 y: change in LIC",
    "Piga 2006 (abstract): 7.9 -> 5.9", "-2.0", c_dfo40["dLIC"], -2.8, -1.2, "KCHO fitted here")
c_dfp92 <- chel1y(list(dfp = 92), 6.5)
chk("F9", "F", "Deferiprone 92 mg/kg for 1 y: change in LIC",
    "Pennell 2006 (abstract): -0.93", "-0.93", c_dfp92["dLIC"], -1.6, -0.3, "KCHP fitted here")
chk("F10", "F", "Deferiprone 92 mg/kg for 1 y: change in myocardial T2* (%)",
    "Pennell 2006 (abstract): +27 %", "+27", c_dfp92["dT2"], 20, 34, "KCARP fitted here")
c_dfo43 <- chel1y(list(dfo = 43, dfo_days = 6), 6.5)
chk("F11", "F", "Deferoxamine 43 mg/kg 5.7 nights/wk: change in myocardial T2* (%)",
    "Pennell 2006 (abstract): +13 %", "+13", c_dfo43["dT2"], 9, 18, "KCARO fitted here")
chk("H16", "H", "Pennell 2006 comparator: deferoxamine arm change in LIC",
    "Pennell 2006 (abstract): -1.54", "-1.54", c_dfo43["dLIC"], -2.4, -0.9)
chk("H17", "H", "Pennell 2006: deferiprone changes ferritin less than deferoxamine (ug/L)",
    "Pennell 2006: -181 vs -466", "ratio ~0.4", c_dfp92["dSF"] / c_dfo43["dSF"], 0.15, 0.75)
c_dfx30 <- chel1y(list(dfx = 30), 14, t2 = 20)
chk("H18", "H", "Deferasirox 30 mg/kg at high LIC for 1 y: change in LIC",
    "Cappellini 2006 (abstract): dose-dependent fall at LIC >= 7", "-8.9",
    c_dfx30["dLIC"], -12, -6)
c_dfx10 <- chel1y(list(dfx = 10), 8.5)
chk("X2", "X", "Deferasirox 10 mg/kg does NOT produce negative iron balance (change in LIC)",
    "Cappellini 2006: LIC rose at low doses", "> 0", c_dfx10["dLIC"], 0.2, Inf)
chk("X3", "X", "Iron chelation alone does NOT raise haemoglobin (g/dL at 1 y)",
    "chelators are not erythropoietic", "< 0.3",
    abs(c_dfx20["Hb1"] - c_dfx20["Hb0"]), 0, 0.3)
lus_only <- bth_run(list(lus = 1.25), days = 365, delta = 30,
                    pars = list(SEV = SEV_TDT, TXMODE = 1), init_state = on_programme(lic = 10, t2 = 20))
chk("X4", "X", "Luspatercept removes no iron by itself (chelator-bound iron, mg/d)",
    "luspatercept is not a chelator", "0", max(lus_only$CHELFE), 0, 1e-6,
    sprintf("it lowers the transfusion burden, so LIC rises %.1f instead of %.1f mg/g dw in a year",
            lus_only$LIC[nrow(lus_only)] - lus_only$LIC[1],
            nochel$LIC[nrow(nochel)] - nochel$LIC[1]))

## -------------------------------------------------------- erythroid maturation
cat("\n== Luspatercept and hydroxyurea ==\n")
NP <- 60
popN <- bth_population(NP, sev_mean = SEV_NTDT, sev_sd = 0.07, seed = 11, wt_mean = 60)
beyond <- t(sapply(seq_len(NP), function(i) {
  pr <- list(SEV = popN$SEV[i], EMAX_L = popN$EMAX_L[i])
  st <- bth_baseline(list(SEV = popN$SEV[i]), wt = popN$WT[i])
  r1 <- bth_run(list(lus = 1.25), days = 168, delta = 7, pars = pr, wt = popN$WT[i], init_state = st)
  r0 <- bth_run(list(),           days = 168, delta = 7, pars = pr, wt = popN$WT[i], init_state = st)
  c(hb0 = r1$HB[1],
    dl = mean(r1$HB[r1$time >= 91]) - r1$HB[1],
    dp = mean(r0$HB[r0$time >= 91]) - r0$HB[1])
}))
dl <- beyond[, "dl"] + rnorm(NP, 0, 0.25)      # measurement / week-to-week variation
dp <- beyond[, "dp"] + rnorm(NP, 0, 0.25)
chk("F12", "F", "BEYOND: mean Hb increase over weeks 13-24, luspatercept (g/dL)",
    "Taher 2022 (abstract)", "+1.3", mean(dl), 1.0, 1.6, "EMAX_L fitted here")
chk("F13", "F", "BEYOND: patients with a >= 1.0 g/dL mean Hb increase (%)",
    "Taher 2022 (abstract): 77.1 %", "77", 100 * mean(dl >= 1), 60, 88)
chk("H19", "H", "BEYOND placebo arm: mean Hb increase (g/dL)",
    "Taher 2022: 0 % reached +1 g/dL", "0", mean(dp), -0.2, 0.2)
chk("H20", "H", "BEYOND placebo arm: patients with >= 1.0 g/dL (%)",
    "Taher 2022: 0 %", "0", 100 * mean(dp >= 1), 0, 8)

popT <- bth_population(NP, sev_mean = SEV_TDT, sev_sd = 0.08, seed = 7, wt_mean = 65)
believe <- t(sapply(seq_len(NP), function(i) {
  st <- on_programme(popT$SEV[i], popT$WT[i])
  pr <- list(SEV = popT$SEV[i], TXMODE = 1, EMAX_L = popT$EMAX_L[i])
  r0 <- bth_run(list(),            days = 168, delta = 7, pars = pr, wt = popT$WT[i], init_state = st)
  r1 <- bth_run(list(lus = 1.25),  days = 168, delta = 7, pars = pr, wt = popT$WT[i], init_state = st)
  c(b0 = at(r0, 84, "UNITS"),
    p  = at(r0, 168, "UNITS") - at(r0, 84, "UNITS"),
    l  = at(r1, 168, "UNITS") - at(r1, 84, "UNITS"))
}))
nz <- function(x) x * exp(rnorm(length(x), 0, 0.13))
red_l <- 1 - nz(believe[, "l"]) / nz(believe[, "b0"])
red_p <- 1 - nz(believe[, "p"]) / nz(believe[, "b0"])
chk("F14", "F", "BELIEVE: >= 33 % reduction in transfusion burden, weeks 13-24 (%)",
    "Cappellini 2020 (abstract): 21.4 %", "21.4", 100 * mean(red_l >= 0.33), 14, 32)
chk("H21", "H", "BELIEVE: >= 50 % reduction in transfusion burden (%)",
    "Cappellini 2020 (abstract): 7.6 %", "7.6", 100 * mean(red_l >= 0.5), 2, 16)
chk("H22", "H", "BELIEVE placebo arm: >= 33 % reduction (%)",
    "Cappellini 2020 (abstract): 4.5 %", "4.5", 100 * mean(red_p >= 0.33), 0, 10)
chk("H23", "H", "BELIEVE: mean reduction in units transfused (%)",
    "Cappellini 2020: -1.35 units from 6.2 per 12 wk", "~20 %", 100 * mean(red_l), 10, 32)

huN <- bth_run(list(hu = 20), days = 365, delta = 7, pars = list(SEV = SEV_NTDT), init_state = b_ntdt)
chk("H24", "H", "Hydroxyurea 20 mg/kg in NTDT responders: Hb increase at 1 y (g/dL)",
    "Karimi 2010 / Italian NTDT series: ~+1", "+0.6 to +1.6",
    huN$HB[nrow(huN)] - huN$HB[1], 0.6, 1.6)
chk("H25", "H", "Hydroxyurea: HbF fraction reached in a responder (%)",
    "HbF induction in thalassaemia intermedia", "20-60", huN$HBFPCT[nrow(huN)], 20, 60)
huNR <- bth_run(list(hu = 20), days = 365, delta = 30,
                pars = list(SEV = SEV_NTDT, RESP_H = 0), init_state = b_ntdt)
chk("X5", "X", "Hydroxyurea does nothing in a non-responder (Hb change, g/dL)",
    "40-60 % of NTDT patients do not respond", "0",
    abs(huNR$HB[nrow(huNR)] - huNR$HB[1]), 0, 0.05)
huT <- bth_run(list(hu = 20), days = 365, delta = 30,
               pars = list(SEV = 0.95, TXMODE = 1), init_state = on_programme(0.95))
huT0 <- bth_run(list(), days = 365, delta = 30,
                pars = list(SEV = 0.95, TXMODE = 1), init_state = on_programme(0.95))
chk("X6", "X", "Hydroxyurea does NOT make a severe TDT patient transfusion-independent (% fall in units)",
    "no RCT shows transfusion independence on hydroxyurea in TDT", "< 25 %",
    100 * (1 - huT$UNITS[nrow(huT)] / huT0$UNITS[nrow(huT0)]), -5, 25)

## --------------------------------------------------------------- other therapy
cat("\n== Splenectomy and gene therapy ==\n")
spl <- bth_run(list(), days = 365, delta = 30, pars = list(SEV = SEV_NTDT, SPLX = 1), init_state = b_ntdt)
chk("H26", "H", "Splenectomy in NTDT: Hb increase (g/dL)",
    "Taher 2010 OPTIMAL CARE / Graziadei 2012: ~+1", "+0.5 to +2",
    spl$HB[nrow(spl)] - spl$HB[1], 0.5, 2.0)
gt <- bth_run(list(), days = 365, delta = 30, pars = list(SEV = 0.05), init_state = bth_baseline(list(SEV = 0.05)))
chk("H27", "H", "Gene therapy (effective severity 0.05): haemoglobin (g/dL)",
    "Thompson 2018 HGB-207 (abstract): transfusion independence, median total Hb 11.9", "> 11",
    gt$HB[1], 11, 15)
chk("H28", "H", "Gene therapy: transfusion requirement at Hb target 9.8 (units/y)",
    "transfusion independence", "0",
    bth_run(list(), days = 365, delta = 30, pars = list(SEV = 0.05, TXMODE = 1),
            init_state = bth_baseline(list(SEV = 0.05)))$UNITS[13], 0, 0.5)

## --------------------------------------------------------------------- summary
df <- do.call(rbind, res)
write.csv(df, "bth_calibration.csv", row.names = FALSE)
cat(sprintf("\n==== %d/%d checks pass ====\n", sum(df$pass), nrow(df)))
for (ty in c("S", "P", "F", "H", "X"))
  cat(sprintf("  %s: %d/%d\n", ty, sum(df$pass[df$type == ty]), sum(df$type == ty)))
if (any(!df$pass)) {
  cat("\nMisses:\n")
  print(df[!df$pass, c("id", "type", "check", "target", "model", "accept")], row.names = FALSE)
}

## ---------------------------------------------------------- scenario summary
cat("\n== Scenario summary at 2 years ==\n")
sc2 <- do.call(rbind, lapply(names(bth_scenarios), function(nm) {
  d <- bth_scenario(nm, days = 730, delta = 30)
  data.frame(scenario = nm, Hb = round(d$HB[nrow(d)], 2), units_per_y = round(d$UNITS[nrow(d)] / 2, 1),
             LIC = round(d$LIC[nrow(d)], 2), ferritin = round(d$SFERR[nrow(d)]),
             T2star = round(d$T2STAR[nrow(d)], 1), hepcidin = round(d$HEP[nrow(d)], 2),
             EPO = round(d$EPO[nrow(d)]), retic_pct = round(d$RETPCT[nrow(d)], 1))
}))
print(sc2, row.names = FALSE)
