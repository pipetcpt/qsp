## =============================================================================
##  ba_validation.R — calibration and validation checks for ba_mrgsolve_model.R (v2.0)
##  Run from bronchial-asthma/:  Rscript ba_validation.R > ba_validation_output.txt
##  Writes ba_calibration.csv (one row per check).
##  Fitted parameters come from ba_fit.R (TRAINING population seed 11, n = 300).
##  All population checks below use an independent VALIDATION population (seed 2026, n = 400).
##  Check types: structural | pk | fitted | held-out | falsifier
## =============================================================================
if (!exists("ba")) source("ba_mrgsolve_model.R")
t_start <- Sys.time()
res <- list()
add <- function(id, type, check, model, lo, hi, source) {
  ok <- is.finite(model) && model >= lo && model <= hi
  res[[length(res) + 1]] <<- data.frame(id = id, type = type, check = check, model = signif(model, 4),
    lo = lo, hi = hi, pass = ok, source = source, stringsAsFactors = FALSE)
  cat(sprintf("%-4s %-10s %-86s %9.4g [%g, %g] %s\n", id, type, substr(check, 1, 86), model, lo, hi,
              ifelse(ok, "PASS", "MISS")))
}
N <- 400; SEED <- 2026
pt <- ba_typical()
half_life <- function(t, c, a, b) { k <- t >= a & t <= b & c > 0; as.numeric(-log(2) / coef(lm(log(c[k]) ~ t[k]))[2]) }
one <- function(ev, end, delta = 0.5, pat = pt, extra = list())
  as.data.frame(mrgsim(param(ba, modifyList(ba_params(), extra)), data = cbind(ID = 1, ev), idata = pat,
                       end = end, delta = delta, obsonly = TRUE))
dose <- function(cmt, amt) data.frame(time = 0, amt = amt, cmt = cmt, evid = 1, ii = 0, addl = 0)
pops <- list()
P <- function(trial) { if (is.null(pops[[trial]])) pops[[trial]] <<- ba_pop(N, trial, SEED); pops[[trial]] }
st <- setdiff(names(init(ba)), "CUMH")

## ------------------------------------------------------------------ structural
o <- ba_run("PBO", pt, 730, 1)
add("S1", "structural", "No drug (typical patient), 2 y: max relative drift of the 26 non-cumulative states",
    max(abs(unlist(o[nrow(o), st]) - unlist(o[1, st])) / pmax(abs(unlist(o[1, st])), 1)), 0, 1e-8, "internal")
xp <- ba_pop(50, "QUEST", 7); xo <- ba_sim("PBO", xp, 730, 365)
d0 <- xo[xo$time == 0, st]; d1 <- xo[xo$time == 730, st]
add("S2", "structural", "No drug, 50 heterogeneous patients, 2 y: max relative drift",
    max(abs(as.matrix(d1) - as.matrix(d0)) / pmax(abs(as.matrix(d0)), 1)), 0, 1e-8, "internal")
add("S3", "structural", "No drug: expected exacerbations over 1 y equal LAM0 (relative error)",
    abs(o$CUMH[o$time == 365] / pt$LAM0 - 1), 0, 1e-6, "internal")
ext <- data.frame(ID = 1:3, EOS0 = c(2500, 20, 800), FENO0 = c(200, 8, 60), IGE0 = c(1500, 10, 700),
                  WT = c(140, 45, 90), FEV1P = c(3.5, 2.2, 4), FEV10 = c(0.9, 1.9, 1.2), ICS0 = c(0, 2000, 250),
                  DICS = c(0, 2000, 250), LAM0 = 3, ETAM = c(1, -1, 0), ETAB = c(1, -1, 0), ETAD = c(1, -1, 0),
                  ETAT = c(1, -1, 0), ETAO = c(1, -1, 0))
nas <- 0; neg <- 0
for (k in ba_regimens$key) {
  x <- ba_sim(k, ext, 730, 1); m <- as.matrix(x[, names(init(ba))])
  nas <- nas + sum(!is.finite(m)); neg <- min(neg, min(m))
}
add("S4", "structural", "14 regimens x 3 extreme patients (eos 20-2500, IgE 10-1500, no/2000 ug ICS), 2 y: non-finite values", nas, 0, 0, "internal")
add("S5", "structural", "Same runs: most negative state value", neg, -1e-6, 0, "internal")
o <- one(dose("OMD", 375), 400, 0.05)
of <- o$COMA * 6.711; cx <- o$OT - of
elim <- sum((0.024 / 0.78 * of + 0.035 * cx) * 0.05)
add("S6", "structural", "Omalizumab 375 mg: (eliminated + remaining) / absorbed, total drug (nM)",
    (elim + o$OT[nrow(o)]) / (375 * 0.62 * 6.711 / (0.78 * pt$WT / 10)), 0.99, 1.01, "internal")
o <- ba_run("DUPI300", pt, 364, 1)
hr <- o$HRX; add("S7", "structural", "Dupilumab run: ODE-integrated exacerbations vs trapezoid of captured HR (relative difference)",
    abs(o$CUMH[nrow(o)] / (pt$LAM0 / 365 * sum(diff(o$time) * (head(hr, -1) + tail(hr, -1)) / 2)) - 1), 0, 0.005, "internal")

## ------------------------------------------------------------------ PK
o <- one(dose("MEPD", 100), 300)
add("P1", "pk", "Mepolizumab 100 mg SC terminal half-life (d)", half_life(o$time, o$CMEP, 60, 200), 16, 22, "Nucala label: 16-22 d")
add("P2", "pk", "Mepolizumab 100 mg SC Tmax (d)", o$time[which.max(o$CMEP)], 4, 8, "Nucala label: 4-8 d")
o <- one(dose("BEND", 30), 300)
add("P3", "pk", "Benralizumab 30 mg SC terminal half-life (d)", half_life(o$time, o$CBEN, 60, 200), 13, 18.5, "Wang 2017: 15.5 d")
o <- ba_run("DUPI300", pt, 364, 1)
add("P4", "fitted", "Dupilumab 600/300 mg q2w trough at steady state, day 350 (mg/L) [FIT P1]", o$CDUP[o$time == 350], 60, 80, "Dupixent label: ~70 mg/L")
o <- ba_run("DUPI200", pt, 364, 1)
add("P5", "pk", "Dupilumab 400/200 mg q2w trough at steady state (mg/L): nonlinearity held out", o$CDUP[o$time == 350], 20, 45, "Dupixent label: ~30 mg/L")
o <- one(dose("TEZD", 210), 300)
add("P6", "pk", "Tezepelumab 210 mg SC terminal half-life (d)", half_life(o$time, o$CTEZ, 60, 200), 22, 30, "Tezspire label: ~26 d")
o <- one(dose("OMD", 300), 300)
add("P7", "pk", "Omalizumab 300 mg SC terminal half-life, total drug (d)", half_life(o$time, o$OT, 60, 200), 18, 30, "Xolair label: 26 d (range 20-30)")
add("P8", "pk", "Omalizumab 300 mg SC Tmax (d)", o$time[which.max(o$OT)], 5, 10, "Xolair label: 7-8 d")
pi <- P("INNOVATE"); oi <- ba_sim("OMAL", pi, 112, 7)
add("P9", "pk", "Omalizumab label dosing: median free-IgE suppression at week 16 (%)",
    100 * median(1 - oi$IGE_FREE[oi$time == 112] / pi$IGE0), 96, 100, "Xolair label: free IgE reduced > 96 %")

## ------------------------------------------------------------------ fitted
tm <- ba_trial("MEPO100", P("MENSA"), 224, fev1_day = 224)
add("C1", "fitted", "MENSA: mepolizumab SC blood eosinophil ratio vs baseline at week 32", tm$eos_ratio, 0.10, 0.18, "Ortega 2014: -86 %")
add("C2", "fitted", "MENSA: mepolizumab 100 mg SC exacerbation rate ratio (32 w)", tm$RR, 0.40, 0.55, "Ortega 2014: 0.47")
tq <- ba_trial("DUPI300", P("QUEST"), 364, fev1_day = 84)
add("C3", "fitted", "QUEST: dupilumab 300 mg exacerbation rate ratio (52 w)", tq$RR, 0.47, 0.61, "Castro 2018: 0.54")
tn <- ba_trial("TEZE210", P("NAVIGATOR"), 364)
add("C4", "fitted", "NAVIGATOR: tezepelumab exacerbation rate ratio (52 w)", tn$RR, 0.38, 0.50, "Menzies-Gow 2021: 0.44")
to <- ba_trial("OMAL", P("INNOVATE"), 196)
add("C5", "fitted", "INNOVATE: omalizumab clinically significant exacerbation rate ratio (28 w)", to$RR, 0.66, 0.82, "Humbert 2005: 0.74")
add("C6", "fitted", "QUEST: dupilumab 300 mg FEV1 vs placebo at week 12 (mL)", tq$dFEV1_mL, 110, 150, "Castro 2018: +130 mL")

## ------------------------------------------------------------------ held-out: exacerbations
t <- ba_trial("MEPO75IV", P("MENSA"), 224, fev1_day = 224)
add("H1", "held-out", "MENSA: mepolizumab 75 mg IV rate ratio", t$RR, 0.40, 0.72, "Ortega 2014: 0.53")
d75 <- ba_trial("MEPO75IV", P("DREAM"), 364)$RR; d750 <- ba_trial("MEPO750IV", P("DREAM"), 364)$RR
add("H2", "held-out", "DREAM: mepolizumab 75 mg IV rate ratio", d75, 0.39, 0.69, "Pavord 2012: 0.52")
add("H3", "held-out", "DREAM: flat dose-response, rate ratio 750 mg / 75 mg IV", d750 / d75, 0.80, 1.15, "Pavord 2012: 0.48 / 0.52 = 0.92")
ts8 <- ba_trial("BENRA_Q8", P("SIROCCO"), 336, fev1_day = 336); ts4 <- ba_trial("BENRA_Q4", P("SIROCCO"), 336, fev1_day = 336)
add("H4", "held-out", "SIROCCO: benralizumab q8w rate ratio (eos >= 300)", ts8$RR, 0.37, 0.64, "Bleecker 2016: 0.49")
add("H5", "held-out", "SIROCCO: benralizumab q4w rate ratio", ts4$RR, 0.42, 0.71, "Bleecker 2016: 0.55")
tc8 <- ba_trial("BENRA_Q8", P("CALIMA"), 392, fev1_day = 392); tc4 <- ba_trial("BENRA_Q4", P("CALIMA"), 392, fev1_day = 392)
add("H6", "held-out", "CALIMA: benralizumab q8w rate ratio (eos >= 300)", tc8$RR, 0.54, 0.95, "FitzGerald 2016: 0.72")
add("H7", "held-out", "CALIMA: benralizumab q4w rate ratio", tc4$RR, 0.49, 0.85, "FitzGerald 2016: 0.64")
ps <- P("STRATA"); tsm <- ba_trial("MEPO100", ps, 364)
rr_sub <- function(tt, pop, sel) { ids <- pop$ID[sel]
  a <- tt$a[tt$a$time == max(tt$a$time) & tt$a$ID %in% ids, ]; b <- tt$b[tt$b$time == max(tt$b$time) & tt$b$ID %in% ids, ]
  sum(a$CUMH) / sum(b$CUMH) }
add("H8", "held-out", "DREAM+MENSA pooled: mepolizumab rate ratio, baseline eos >= 500", rr_sub(tsm, ps, ps$EOS0 >= 500), 0.20, 0.45, "Ortega 2016: ~0.30")
add("H9", "held-out", "DREAM+MENSA pooled: mepolizumab rate ratio, baseline eos < 150", rr_sub(tsm, ps, ps$EOS0 < 150), 0.60, 1.10, "Ortega 2016: no significant benefit < 150")
pq <- P("QUEST")
add("H10", "held-out", "QUEST: dupilumab 300 mg rate ratio, eos >= 300", rr_sub(tq, pq, pq$EOS0 >= 300), 0.23, 0.45, "Castro 2018: 0.33")
add("H11", "held-out", "QUEST: dupilumab 300 mg rate ratio, eos < 150", rr_sub(tq, pq, pq$EOS0 < 150), 0.65, 1.30, "Castro 2018: not significant (< 150)")
pn <- P("NAVIGATOR")
add("H12", "held-out", "NAVIGATOR: tezepelumab rate ratio, eos < 300", rr_sub(tn, pn, pn$EOS0 < 300), 0.46, 0.75, "Menzies-Gow 2021: 0.59")
add("H13", "held-out", "NAVIGATOR: tezepelumab rate ratio, eos >= 300", rr_sub(tn, pn, pn$EOS0 >= 300), 0.22, 0.40, "Menzies-Gow 2021: 0.30")
add("H14", "held-out", "NAVIGATOR: tezepelumab rate ratio, eos < 150", rr_sub(tn, pn, pn$EOS0 < 150), 0.42, 0.88, "Menzies-Gow 2021: 0.61")
pp <- P("PATHWAY")
add("H15", "held-out", "PATHWAY: flat dose-response, rate ratio 70 mg / 210 mg q4w",
    ba_trial("TEZE70", pp, 364)$RR / ba_trial("TEZE210", pp, 364)$RR, 0.95, 1.60, "Corren 2017: 0.38 / 0.29 = 1.31")
pe <- P("EXTRA"); te <- ba_trial("OMAL", pe, 336)
add("H16", "held-out", "EXTRA: omalizumab rate ratio, FeNO >= 19.5 ppb", rr_sub(te, pe, pe$FENO0 >= 19.5), 0.30, 0.70, "Hanania 2013: 0.47")
add("H17", "held-out", "EXTRA: omalizumab rate ratio, eos < 260 minus eos >= 260",
    rr_sub(te, pe, pe$EOS0 < 260) - rr_sub(te, pe, pe$EOS0 >= 260), 0.05, 0.45, "Hanania 2013: 0.91 - 0.68 = 0.23")

## ------------------------------------------------------------------ held-out: lung function
add("H18", "held-out", "MENSA: mepolizumab SC FEV1 vs placebo at week 32 (mL)", tm$dFEV1_mL, 40, 160, "Ortega 2014: +98 mL")
add("H19", "held-out", "SIROCCO: benralizumab q8w FEV1 vs placebo at week 48 (mL)", ts8$dFEV1_mL, 70, 250, "Bleecker 2016: +159 mL")
add("H20", "held-out", "CALIMA: benralizumab q8w FEV1 vs placebo at week 56 (mL)", tc8$dFEV1_mL, 30, 200, "FitzGerald 2016: +116 mL")
add("H21", "held-out", "NAVIGATOR: tezepelumab FEV1 vs placebo at week 52 (mL)", tn$dFEV1_mL, 80, 180, "Menzies-Gow 2021: +130 mL")
add("H22", "held-out", "QUEST: dupilumab 200 mg FEV1 vs placebo at week 12 (mL)", ba_trial("DUPI200", pq, 84, fev1_day = 84)$dFEV1_mL, 70, 210, "Castro 2018: +140 mL")

## ------------------------------------------------------------------ held-out: biomarkers
gm_ratio <- function(x, base) exp(mean(log(pmax(x, 1e-3) / base)))
bq <- ba_sim("BENRA_Q8", pq, 28, 1)
add("B1", "held-out", "Benralizumab: median blood eosinophils at day 28 (% of baseline)",
    100 * median(bq$EOS[bq$time == 28] / pq$EOS0), 0, 5, "Laviolette 2013; Bleecker 2016: near-complete depletion")
r <- ba_run("MEPO100", pt, 112, 1)
add("B2", "held-out", "Mepolizumab: airway (mucosal) eosinophil reduction at week 16 (%)", 100 * (1 - r$EOT[r$time == 112]), 40, 70, "Flood-Page 2003: ~55 %")
r <- ba_run("BENRA_Q8", pt, 84, 1)
add("B3", "held-out", "Benralizumab: airway eosinophil reduction at week 12 (%)", 100 * (1 - r$EOT[r$time == 84]), 85, 100, "Laviolette 2013: 96 % mucosal")
dq <- ba_sim("DUPI300", pq, 364, 7)
eos_t <- tapply(dq$EOS, dq$time, function(x) gm_ratio(x, pq$EOS0))
add("B4", "held-out", "Dupilumab: peak blood eosinophil ratio vs baseline (geometric mean)", max(eos_t), 1.10, 2.00, "Castro 2018: transient increase")
add("B5", "held-out", "Dupilumab: blood eosinophil ratio at week 52", eos_t[["364"]], 0.70, 1.30, "Castro 2018; Pavord 2026: returns toward baseline")
fq <- dq[dq$time == 84, ]
add("B6", "held-out", "Dupilumab: FeNO change at week 12 (%)", 100 * (gm_ratio(fq$FENO, pq$FENO0) - 1), -60, -30, "Castro 2018 / Wenzel 2013")
iq <- dq[dq$time == 364, ]
add("B7", "held-out", "Dupilumab: total IgE change at week 52 (%)", 100 * (gm_ratio(iq$IGE_TOT, pq$IGE0) - 1), -85, -55, "Castro 2018: ~ -70 %")
mq <- ba_sim("MEPO100", P("MENSA"), 224, 7); mq <- mq[mq$time == 224, ]
add("B8", "held-out", "Mepolizumab: FeNO change at week 32 (%)", 100 * (gm_ratio(mq$FENO, P("MENSA")$FENO0) - 1), -15, 15, "Haldar 2009; Ortega 2014: FeNO unchanged")
bf <- ba_sim("BENRA_Q8", P("SIROCCO"), 336, 7); bf <- bf[bf$time == 336, ]
add("B9", "held-out", "Benralizumab: FeNO change at week 48 (%)", 100 * (gm_ratio(bf$FENO, P("SIROCCO")$FENO0) - 1), -15, 15, "FitzGerald 2018: FeNO not reduced")
tz <- ba_sim("TEZE210", pn, 364, 7); tz <- tz[tz$time == 364, ]
add("B10", "held-out", "Tezepelumab: blood eosinophil change at week 52 (%)", 100 * (gm_ratio(tz$EOS, pn$EOS0) - 1), -70, -30, "Menzies-Gow 2021; Corren 2022")
add("B11", "held-out", "Tezepelumab: FeNO change at week 52 (%)", 100 * (gm_ratio(tz$FENO, pn$FENO0) - 1), -50, -20, "Menzies-Gow 2021; Corren 2022")
r <- ba_run("TEZE210", pt, 84, 1)
add("B12", "held-out", "Tezepelumab: airway submucosal eosinophil reduction at week 12 (%)", 100 * (1 - r$EOT[r$time == 84]), 60, 98, "Diver 2021 (CASCADE): ~85-90 %")
nv <- pt; nv$ICS0 <- 0; nv$DICS <- 200; nv$FENO0 <- 60
r <- one(data.frame(time = 0, amt = 0, cmt = "MEPD", evid = 2, ii = 0, addl = 0), 21, 1, pat = nv)
add("B13", "held-out", "Steroid-naive: budesonide 400 ug/d (FP 200) FeNO change at day 21 (%)", 100 * (r$FENO[r$time == 21] / 60 - 1), -70, -40, "Kharitonov 2002; Jatakanon 1999")

## ------------------------------------------------------------------ falsifiers
lo <- ba_pop(100, "QUEST", 3); lo$EOS0 <- 15
add("F1", "falsifier", "Mepolizumab in patients with blood eos 15/uL: rate ratio", ba_trial("MEPO100", lo, 364)$RR, 0.95, 1.0001, "no type-2 share -> no anti-IL-5 benefit")
add("F2", "falsifier", "Omalizumab with mast-cell weight MM = 0: rate ratio", ba_trial("OMAL", P("INNOVATE"), 196, extra = list(MM = 0))$RR, 0.999, 1.0001, "internal")
add("F3", "falsifier", "Placebo arm: FEV1 change (mL)", 1000 * mean(tq$b$FEV1D[tq$b$time == 84]), -1e-6, 1e-6, "internal")
r <- ba_run("ICS_WD", pt, 84, 1)
add("F4", "falsifier", "ICS withdrawal raises exacerbation hazard (HR at week 12)", r$HRX[r$time == 84], 1.2, 5, "GINA: ICS withdrawal causes loss of control")

cal <- do.call(rbind, res)
write.csv(cal, "ba_calibration.csv", row.names = FALSE)
cat("\nSummary by type:\n"); print(table(cal$type, cal$pass))
cat(sprintf("\nTOTAL %d/%d checks pass   (elapsed %.1f min)\n", sum(cal$pass), nrow(cal),
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
