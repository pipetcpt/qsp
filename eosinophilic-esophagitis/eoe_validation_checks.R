## =============================================================================
## EoE QSP v2.0 - validation checks
## Run from this directory:  Rscript eoe_validation_checks.R
## Writes eoe_validation_results.txt.  Each check prints the model value, the
## acceptance window, the target, its source, and PASS / MISS.  kind = "fit"
## marks quantities used to set a parameter (they are not independent
## evidence); kind = "pred" marks everything else.  Trial-rate windows are
## the binomial 95 % CI of the reported proportion unless stated otherwise.
## =============================================================================
suppressPackageStartupMessages(source("eoe_mrgsolve_model.R"))
options(width = 220)
mod <- eoe_model()
P <- param(mod)

res <- list()
chk <- function(id, what, value, lo, hi, target, src, kind = "pred") {
  ok <- is.finite(value) && value >= lo && value <= hi
  res[[length(res) + 1]] <<- data.frame(id = id, check = what, value = signif(value, 4),
    window = sprintf("[%g, %g]", signif(lo, 4), signif(hi, 4)), target = target, source = src,
    kind = kind, status = ifelse(ok, "PASS", "MISS"))
}
bci <- function(p, n) { se <- sqrt(p * (1 - p) / n); c(max(0, p - 1.96 * se), min(1, p + 1.96 * se)) }
auc <- function(t, y) sum(diff(t) * (head(y, -1) + tail(y, -1)) / 2)

## ------------------------------------------------------------- structure
nat <- eoe_sim(mod, "natural", tx_days = 1, end_days = 5 * 365, delta = 30)
st <- c("ANT","TSLP","TH2","IL13","IL5","EOT","BAR","EBM","EOSB","EOST","MAST","TGFB","PLA")
drift <- max(sapply(st, function(s) max(abs(nat[[s]] - nat[[s]][1])) / max(abs(nat[[s]][1]), 1)))
chk("S1", "Untreated: max relative drift of 13 inflammatory states over 5 y (SYM tracks fibrosis by design)", drift, 0, 1e-6,
    "0 (exact fixed point)", "structural")
fa <- with(as.list(P), kf_fib / (kf_fib + kr_fib) * (1 - exp(-(kf_fib + kr_fib) * (DUR * 365.25 + tail(nat$time, 1)))))
chk("S2", "Untreated fibrosis at +5 y equals the analytic progression curve (abs. error)",
    abs(tail(nat$FIB, 1) - fa), 0, 1e-5, "0", "structural")
negmin <- min(sapply(names(eoe_scenarios), function(s) {
  d <- eoe_sim(mod, s, 168, 336, 3); min(as.matrix(d[, c(st, "FIB", "BUD", "DUP_C", "MEP_C", "CEN_C")]))
}))
chk("S3", "Minimum of any state, all 15 scenarios, 24 wk on + 24 wk off", negmin, -1e-8, Inf, ">= 0", "structural")
d <- as.data.frame(mrgsim(mod, events = ev(cmt = "MEP_C", amt = 250), end = 400, delta = 0.25))
chk("S4", "Mepolizumab IV mass balance: AUC x CL / dose", auc(d$time, d$CMEP) * P$CL_mep / 250, 0.97, 1.01,
    "1.00 (residual beyond day 400 < 3 %)", "structural")

## ------------------------------------------------------------- PK
d <- as.data.frame(mrgsim(mod, events = ev(cmt = "DUP_SC", amt = 300), end = 140, delta = 0.25))
chk("P1", "Dupilumab 300 mg single SC: Cmax (mg/L)", max(d$CDUP), 30.5 * 0.75, 30.5 * 1.25, "30.5 +/- 9.4", "Dupixent label 12.3")
chk("P2", "Dupilumab 300 mg single SC: Tmax (days)", d$time[which.max(d$CDUP)], 4, 10, "~7 (approx. 1 week)", "Dupixent label 12.3")
d6 <- as.data.frame(mrgsim(mod, events = ev(cmt = "DUP_SC", amt = 600), end = 200, delta = 0.25))
chk("P3", "Dupilumab 600 mg single SC: Cmax (mg/L)", max(d6$CDUP), 70.1 * 0.75, 70.1 * 1.25, "70.1 +/- 24.1", "Dupixent label 12.3")
d75 <- as.data.frame(mrgsim(mod, events = ev(cmt = "DUP_SC", amt = 75), end = 200, delta = 0.25))
chk("P4", "Dupilumab AUC ratio 600 mg / 75 mg (8-fold dose)", auc(d6$time, d6$CDUP) / auc(d75$time, d75$CDUP),
    20, 40, "~30-fold (target-mediated)", "Dupixent label 12.3")
q2 <- eoe_sim(mod, "dupq2w", 168, 168, 0.5)
chk("P5", "Dupilumab 300 mg Q2W (600 mg load) trough at wk 24 (mg/L)", q2$CDUP[q2$time == 168], 55.3 * 0.85, 80.2 * 1.15,
    "55.3-80.2 (means across trials)", "Dupixent label 12.3")
qw <- eoe_sim(mod, "dupqw", 168, 168, 0.5)
chk("P6", "Dupilumab 300 mg QW trough at wk 24 (mg/L)", qw$CDUP[qw$time == 168], 173 * 0.85, 227 * 1.15,
    "173-195 (adults); 227 (EoE adolescents)", "Dupixent label 12.3")
qwo <- as.data.frame(mrgsim(mod, events = ev(cmt = "DUP_SC", amt = 300, ii = 7, addl = 23), end = 161 + 200, delta = 0.5))
tnd <- (min(qwo$time[qwo$time > 161 & qwo$CDUP < 0.078]) - 161) / 7
chk("P7", "Dupilumab: weeks from last QW dose to < 0.078 mg/L", tnd, 9, 13, "9-13 (median range)", "Dupixent label 12.3")
dm <- as.data.frame(mrgsim(mod, events = ev(cmt = "MEP_C", amt = 250), end = 400, delta = 0.1))
chk("P8", "Mepolizumab 250 mg IV: Cmax (mg/L)", max(dm$CMEP), 109 * 0.8, 109 * 1.2, "109 +/- 17", "Ortega 2014 PK [60]")
chk("P9", "Mepolizumab 250 mg IV: AUC0-inf (mg.d/L)", auc(dm$time, dm$CMEP), 1557 * 0.8, 1557 * 1.2, "1557 +/- 250", "Ortega 2014 PK [60]")
ds <- as.data.frame(mrgsim(mod, events = ev(cmt = "MEP_SC", amt = 250), end = 400, delta = 0.1))
chk("P10", "Mepolizumab 250 mg SC: Cmax (mg/L)", max(ds$CMEP), 34.1 * 0.8, 38.2 * 1.2, "34.1-38.2", "Ortega 2014 PK [60]")
chk("P11", "Mepolizumab 250 mg SC: AUC0-inf (mg.d/L)", auc(ds$time, ds$CMEP), 1110 * 0.8, 1238 * 1.2, "1110-1238", "Ortega 2014 PK [60]")
x <- dm[dm$time >= 60 & dm$time <= 120, ]
thalf <- log(2) / -coef(lm(log(CMEP) ~ time, x))[2]
chk("P12", "Mepolizumab terminal half-life (days)", thalf, 16, 24, "~20 (16-22)", "Smith 2011 [61]; label")

## ------------------------------------------------------------- virtual trials
vp <- eoe_vpop(400)
vt <- function(s, day, ...) eoe_vtrial(mod, s, vp, tx_days = day, end_days = day, times = c(0, day), ...)
mchg <- function(v, day, var = "EOST") mean(v[[var]][v$time == day]) / mean(v[[var]][v$time == 0]) - 1
dsq <- function(v, day) mean(v$DSQ[v$time == day] - v$DSQ[v$time == 0])

pl  <- vt("placebo", 168); dq <- vt("dupqw", 168); d2 <- vt("dupq2w", 168)
b <- bci(0.595, 122); chk("H1", "Dupilumab 300 mg QW: <=6 eos/hpf at wk 24 (%)", 100 * eoe_rate(dq, 168, 6), 100 * b[1], 100 * b[2],
    "60 (Part A) / 59 (Part B)", "TREET, Dellon 2022 [47]", "fit")
b <- bci(0.60, 81); chk("H2", "Dupilumab 300 mg Q2W: <=6 eos/hpf at wk 24 (%)", 100 * eoe_rate(d2, 168, 6), 100 * b[1], 100 * b[2],
    "60 (Part B)", "TREET, Dellon 2022 [47]")
chk("H3", "Placebo: <=6 eos/hpf at wk 24 (%)", 100 * eoe_rate(pl, 168, 6), 0, 12, "0-6 across trials",
    "TREET [47]; EOS-1 [43]; ORBIT1 [45]; MERLyN [52]")
v <- vt("bot1", 42); b <- bci(0.93, 59)
chk("H4", "Budesonide ODT 1 mg BID: <5 eos/hpf at wk 6 (%)", 100 * eoe_rate(v, 42, 5, TRUE), 100 * b[1], 100 * b[2], "93",
    "EOS-1, Lucendo 2019 [43]")
v <- vt("bos2", 84); b <- bci(0.531, 213)
chk("H5", "Budesonide oral suspension 2 mg BID: <=6 eos/hpf at wk 12 (%)", 100 * eoe_rate(v, 84, 6), 100 * b[1], 100 * b[2],
    "53.1", "ORBIT1, Hirano 2022 [45]", "fit")
bos <- v
mp <- vt("mepo300", 84); b <- bci(0.42, 33)
chk("H6", "Mepolizumab 300 mg Q4W: <15 eos/hpf at month 3 (%)", 100 * eoe_rate(mp, 84, 15, TRUE), 100 * b[1], 100 * b[2], "42",
    "MERLyN, Dellon 2023 [52]", "fit")
b <- bci(0.34, 33)
chk("H7", "Mepolizumab 300 mg Q4W: <=6 eos/hpf at month 3 (%)", 100 * eoe_rate(mp, 84, 6), 100 * b[1], 100 * b[2], "34",
    "MERLyN, Dellon 2023 [52]")
chk("H8", "Mepolizumab: mean change in peak eos at month 3 (%)", 100 * mchg(mp, 84), -78, -58, "-68 (113 -> 36)",
    "MERLyN, Dellon 2023 [52]", "fit")
## Straumann 2010: 750 mg IV on day 0 and day 7, eosinophils by week 4
ivd <- ev(cmt = "MEP_C", amt = 750, time = 0) + ev(cmt = "MEP_C", amt = 750, time = 7)
idv <- vp[, intersect(names(vp), names(P))]; idv$ID <- vp$ID; idv$TRIAL <- 1; idv$PPIR <- 0
sv <- as.data.frame(mrgsim(mod, idata = idv, events = as.ev(merge(as.data.frame(ivd), data.frame(ID = vp$ID))),
                           end = 28, delta = 28, obsonly = TRUE))
chk("H9", "Mepolizumab 750 mg IV x2: mean change in tissue eos at wk 4 (%)",
    100 * (mean(sv$EOST[sv$time == 28]) / mean(sv$EOST[sv$time == 0]) - 1), -75, -35, "-54 (n = 5)",
    "Straumann 2010 [53]")
c3 <- vt("cen360", 168); b <- bci(0.286, 286)
chk("H10", "Cendakimab 360 mg QW: <=6 eos/hpf at wk 24 (%)", 100 * eoe_rate(c3, 168, 6), 100 * b[1], 100 * b[2], "28.6",
    "Dellon 2025 phase 3 [50]", "fit")
c1 <- vt("cen180", 112); c36 <- vt("cen360", 112)
chk("H11", "Cendakimab 360 vs 180 mg QW: ratio of mean eos reduction at wk 16",
    mchg(c36, 112) / mchg(c1, 112), 1.0, 1.15, "1.05 (99.9 vs 94.8 eos/hpf)", "Hirano 2019 phase 2 [49]")
pp <- vt("ppi", 56); b <- bci(0.505, 619)
chk("H12", "PPI 8 wk: <15 eos/hpf (%)", 100 * eoe_rate(pp, 56, 15, TRUE), 42.2, 58.7, "50.5 (42.2-58.7)",
    "Lucendo 2016 meta-analysis [40]", "fit")
f1 <- vt("fed1", 42); f6 <- vt("fed6", 42); el <- vt("elemental", 42)
b <- bci(0.34, 67); chk("H13", "1-food (milk) elimination 6 wk: <15 eos/hpf (%)", 100 * eoe_rate(f1, 42, 15, TRUE), 100 * b[1], 100 * b[2],
    "34", "Kliewer 2023 [36]", "fit")
b <- bci(0.40, 62); chk("H14", "6-food elimination 6 wk: <15 eos/hpf (%)", 100 * eoe_rate(f6, 42, 15, TRUE), 100 * b[1], 100 * b[2],
    "40", "Kliewer 2023 [36]", "fit")
chk("H15", "Elemental diet 6 wk: <15 eos/hpf (%)", 100 * eoe_rate(el, 42, 15, TRUE), 84.7, 95.5, "90.8 (84.7-95.5)",
    "Arias 2014 meta-analysis [35]")
chk("H16", "6-food elimination (pooled, mostly paediatric, uncontrolled): <15 eos/hpf (%)", 100 * eoe_rate(f6, 42, 15, TRUE),
    65.8, 78.1, "72.1 (65.8-78.1)", "Arias 2014 meta-analysis [35]")

## Kliewer step-up: 1FED non-responders -> 6FED; 6FED non-responders -> swallowed steroid
seqdat <- function(ids, steps) {          # steps: list of (time, ANTD)
  do.call(rbind, lapply(ids, function(i) do.call(rbind, lapply(steps, function(s)
    data.frame(ID = i, time = s[1], evid = 2, cmt = 1, amt = 0, ANTD = s[2], ii = 0, addl = 0)))))
}
idk <- vp[, intersect(names(vp), names(P))]; idk$ID <- vp$ID; idk$PPIR <- 0; idk$TRIAL <- 0
idk$CL_dup <- NULL
nr1 <- f1$ID[f1$time == 42 & f1$EOSTobs >= 15]
milk <- setNames(vp$MILK, vp$ID); cov6 <- setNames(vp$COV6, vp$ID)
dat <- do.call(rbind, lapply(nr1, function(i) rbind(
  data.frame(ID = i, time = 0, evid = 2, cmt = 1, amt = 0, ANTD = 1 - milk[as.character(i)], ii = 0, addl = 0),
  data.frame(ID = i, time = 42, evid = 2, cmt = 1, amt = 0, ANTD = 1 - cov6[as.character(i)], ii = 0, addl = 0))))
s1 <- as.data.frame(mrgsim(mod, data = dat, idata = idk[idk$ID %in% nr1, setdiff(names(idk), "ANTD")],
                           end = 84, delta = 42, obsonly = TRUE))
set.seed(11); s1$obs <- s1$EOST * exp(rnorm(nrow(s1), 0, 0.45))
b <- bci(9 / 21, 21)
chk("H17", "1FED non-responders switched to 6FED: <15 eos/hpf after 6 wk (%)", 100 * mean(s1$obs[s1$time == 84] < 15),
    100 * b[1], 100 * b[2], "43 (9/21)", "Kliewer 2023 [36]")
nr6 <- f6$ID[f6$time == 42 & f6$EOSTobs >= 15]
dat <- do.call(rbind, lapply(nr6, function(i) rbind(
  data.frame(ID = i, time = 0, evid = 2, cmt = 1, amt = 0, ANTD = 1 - cov6[as.character(i)], ii = 0, addl = 0),
  data.frame(ID = i, time = 42, evid = 2, cmt = 1, amt = 0, ANTD = 1, ii = 0, addl = 0),
  data.frame(ID = i, time = 42, evid = 1, cmt = 1, amt = 1, ANTD = 1, ii = 0.5, addl = 83))))
s2 <- as.data.frame(mrgsim(mod, data = dat, idata = idk[idk$ID %in% nr6, setdiff(names(idk), "ANTD")],
                           end = 84, delta = 42, obsonly = TRUE))
set.seed(12); s2$obs <- s2$EOST * exp(rnorm(nrow(s2), 0, 0.45))
b <- bci(9 / 11, 11)
chk("H18", "6FED non-responders switched to swallowed steroid: <15 eos/hpf after 6 wk (%)",
    100 * mean(s2$obs[s2$time == 84] < 15), 100 * b[1], 100 * b[2],
    "82 (9/11; fluticasone 880 ug BID, ODT used as proxy)", "Kliewer 2023 [36]")

## EOS-2: remission after 6-wk ODT induction, then 48 wk of placebo / 0.5 / 1 mg BID
ind <- vt("bot1", 42); rem <- ind$ID[ind$time == 42 & ind$EOSTobs < 5]
eos2 <- function(mdose) {
  e <- ev(cmt = "BUD", amt = 1, ii = 0.5, addl = 83, time = 0)
  if (mdose > 0) e <- e + ev(cmt = "BUD", amt = mdose, ii = 0.5, addl = 671, time = 42)
  idd <- idk[idk$ID %in% rem, ]; idd$TRIAL <- 1
  o <- as.data.frame(mrgsim(mod, idata = idd, events = as.ev(merge(as.data.frame(e), data.frame(ID = rem))),
                            end = 42 + 336, delta = 1, obsonly = TRUE))
  o <- o[o$time >= 42, ]
  rel <- tapply(seq_len(nrow(o)), o$ID, function(ix) { j <- ix[o$EOST[ix] >= 15]; if (length(j)) o$time[j[1]] - 42 else Inf })
  rel
}
r0 <- eos2(0); r05 <- eos2(0.5); r1 <- eos2(1)
chk("H19", "EOS-2 placebo: median time to histologic relapse (days)", median(r0), 60, 120, "87", "EOS-2, Straumann 2020 [44]", "fit")
chk("H20", "EOS-2 placebo: persistent remission at 48 wk (%)", 100 * mean(is.infinite(r0)), 0, 12, "4.4", "EOS-2, Straumann 2020 [44]")
b <- bci(0.735, 68)
chk("H21", "EOS-2 ODT 0.5 mg BID: persistent remission at 48 wk (%)", 100 * mean(is.infinite(r05)), 100 * b[1], 100 * b[2], "73.5",
    "EOS-2, Straumann 2020 [44]")
b <- bci(0.75, 68)
chk("H22", "EOS-2 ODT 1 mg BID: persistent remission at 48 wk (%)", 100 * mean(is.infinite(r1)), 100 * b[1], 100 * b[2], "75.0",
    "EOS-2, Straumann 2020 [44]")

## ------------------------------------------------------------- symptoms (DSQ)
chk("D1", "Placebo: DSQ change at wk 24", dsq(pl, 168), -14.5, -9.0, "-9.60 (Part A), -13.86 (Part B)",
    "TREET, Dellon 2022 [47]", "fit")
chk("D2", "Dupilumab QW minus placebo: DSQ change at wk 24", dsq(dq, 168) - dsq(pl, 168), -14.8, -7.5,
    "-12.32 (A), -9.92 (B)", "TREET, Dellon 2022 [47]", "fit")
chk("D3", "Dupilumab Q2W minus placebo: DSQ change at wk 24", dsq(d2, 168) - dsq(pl, 168), -5.42, 4.41,
    "-0.51 (95% CI -5.42 to 4.41)", "TREET, Dellon 2022 [47]", "fit")
pl12 <- vt("placebo", 84)
chk("D4", "Budesonide oral suspension minus placebo: DSQ change at wk 12", dsq(bos, 84) - dsq(pl12, 84), -7.1, -0.8,
    "-3.9 (95% CI -7.1 to -0.8)", "ORBIT1, Hirano 2022 [45]")
chk("D5", "Mepolizumab minus placebo: DSQ change at month 3 (no significant benefit)", dsq(mp, 84) - dsq(pl12, 84), -5, 0,
    "not significant (EEsAI -15.4 vs -8.3, p = 0.14)", "MERLyN, Dellon 2023 [52]")
chk("D6", "Cendakimab: ratio of symptom improvement drug / placebo at wk 24", dsq(c3, 168) / dsq(pl, 168), 1.15, 1.8,
    "1.45 (dysphagia days -6.1 vs -4.2)", "Dellon 2025 phase 3 [50]")

## ------------------------------------------------------------- biomarkers
chk("B1", "Mepolizumab: blood eosinophil reduction at month 3 (%)", -100 * mchg(mp, 84, "EOSB"), 75, 90,
    "~85 maximal", "Smith 2011 [61]")
chk("B2", "Dupilumab QW: blood eosinophils wk 24 / baseline", 1 + mchg(dq, 168, "EOSB"), 0.8, 1.6,
    "transient rise, near baseline", "Castro 2018 QUEST [62]; TREET [47]")
pl12t <- eoe_sim(mod, "placebo", 84, 84, 1); dq12t <- eoe_sim(mod, "dupqw", 84, 84, 1)
chk("B3", "Dupilumab QW vs placebo: distensibility plateau at wk 12 (% difference)",
    100 * (tail(dq12t$DIST, 1) / tail(pl12t$DIST, 1) - 1), 10, 26, "+18", "Hirano 2020 phase 2 [46]")
mp13 <- eoe_sim(mod, "mepo300", 91, 91, 1)
chk("B4", "Mepolizumab: epithelial TGF-beta1 at wk 13 / baseline", tail(mp13$TGFB, 1), 0, 0.8, "reduced (p = 0.05)",
    "Straumann 2010 [53]")
chk("B5", "Dupilumab QW: eotaxin-3 reduction at wk 12 (%)", 100 * (1 - dq12t$EOT[dq12t$time == 84]), 80, 100,
    "type 2 signature normalised", "Hirano 2020 phase 2 [46]; Lim 2026 [48]")

## ------------------------------------------------------------- natural history (Schoepfer 2013)
z <- qnorm((1:20000 - 0.5) / 20000)
kfi <- vp_kf <- 2.87e-4 * exp(2.0 * z)
fibt <- function(kf, yrs) kf / (kf + P$kr_fib) * (1 - exp(-(kf + P$kr_fib) * yrs * 365.25))
chk("N1", "Stricture prevalence (FIB > 0.5) after 1 y untreated (%)", 100 * mean(fibt(kfi, 1) > 0.5), 12, 23,
    "17.2 (delay 0-2 y)", "Schoepfer 2013 [31]", "fit")
chk("N2", "Stricture prevalence after 25 y untreated (%)", 100 * mean(fibt(kfi, 25) > 0.5), 60, 80,
    "70.8 (delay > 20 y)", "Schoepfer 2013 [31]", "fit")
chk("N3", "Fibrotic features (FIB > 0.117) after 1 y untreated (%)", 100 * mean(fibt(kfi, 1) > 0.117), 40, 53,
    "46.5 (delay 0-2 y)", "Schoepfer 2013 [31]", "fit")
chk("N4", "Fibrotic features after 25 y untreated (%)", 100 * mean(fibt(kfi, 25) > 0.117), 75, 97,
    "87.5 (delay > 20 y)", "Schoepfer 2013 [31]")
set.seed(3); dly <- exp(rnorm(20000, log(6), log(12 / 2) / 1.349)); kfs <- 2.87e-4 * exp(rnorm(20000, 0, 2))
or <- exp(coef(suppressWarnings(glm(I(fibt(kfs, dly) > 0.5) ~ dly, family = binomial)))[2])
chk("N5", "Odds ratio for stricture per year of diagnostic delay", or, 1.04, 1.122, "1.08 (1.04-1.12)",
    "Schoepfer 2013 [31]")

## ------------------------------------------------------------- report
R <- do.call(rbind, res)
sink("eoe_validation_results.txt")
cat("EoE QSP v2.0 validation checks -", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n")
cat(R.version.string, "| mrgsolve", as.character(packageVersion("mrgsolve")), "| virtual population n = 400\n\n")
print(R, row.names = FALSE, right = FALSE)
cat("\nTotal:", sum(R$status == "PASS"), "/", nrow(R), "PASS;",
    "predictions:", sum(R$status == "PASS" & R$kind == "pred"), "/", sum(R$kind == "pred"), "PASS;",
    "fitted:", sum(R$status == "PASS" & R$kind == "fit"), "/", sum(R$kind == "fit"), "PASS\n")
if (any(R$status == "MISS")) { cat("\nMisses:\n"); print(R[R$status == "MISS", c("id", "check", "value", "target")], row.names = FALSE) }
sink()
cat(readLines("eoe_validation_results.txt"), sep = "\n")
