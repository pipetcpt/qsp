################################################################################
## Epilepsy QSP model v2.0 — quantitative validation checks
## Run from this directory:  Rscript epi_validation_checks.R
## Writes epi_validation_results.txt. Type: FIT = used to set a parameter,
## PRED = not used in fitting. Runtime ~5–8 min.
################################################################################
suppressPackageStartupMessages(source("epi_mrgsolve_model.R"))

R <- list()
chk <- function(id, what, model, obs, lo, hi, type = "PRED", fmt = "%.1f") {
  pass <- !is.na(model) && model >= lo && model <= hi
  R[[length(R) + 1]] <<- data.frame(id = id, what = what, model = sprintf(fmt, model), observed = obs,
                                    accept = sprintf(paste0("[", fmt, ", ", fmt, "]"), lo, hi), type = type,
                                    result = ifelse(pass, "PASS", "MISS"))
  cat(sprintf("%-4s %-4s %-5s %-70s model %s | obs %s\n", id, type, ifelse(pass, "PASS", "MISS"), what, sprintf(fmt, model), obs))
}
hl <- function(o, col, t1, t2) {
  a <- o[[col]][which.min(abs(o$time - t1))]; b <- o[[col]][which.min(abs(o$time - t2))]
  log(2) * (t2 - t1) / log(a / b)
}
auc <- function(o, col) sum(diff(o$time) * (head(o[[col]], -1) + tail(o[[col]], -1)) / 2)
t_start <- Sys.time()

## ── S: structure ──────────────────────────────────────────────────────────────
cmts <- names(init(mod))
o <- sim1(NULL, days = 730, delta = 24, param = list(LAM0 = 5))
drift <- max(sapply(setdiff(cmts, c("CUMSZ", "CUMSUDEP")), function(k) max(abs(o[[k]] - o[[k]][1]))))
chk("S1", "Untreated: max drift of 23 non-cumulative states over 2 years", drift, "0", 0, 1e-9, "STRUCT", "%.1e")
chk("S2", "Untreated: seizure rate stays at LAM0 = 5/28 d (max abs error)", max(abs(o$SZ28 - 5)), "0", 0, 1e-9, "STRUCT", "%.1e")
o2 <- sim1(NULL, days = 730, delta = 24, param = list(LAM0 = 12, FMT = 0.6, PGP0 = 1.4))
drift2 <- max(sapply(setdiff(cmts, c("CUMSZ", "CUMSUDEP")), function(k) max(abs(o2[[k]] - o2[[k]][1]))))
chk("S3", "Untreated TSC patient (FMT 0.6, PGP0 1.4): max state drift", drift2, "0", 0, 1e-9, "STRUCT", "%.1e")
sc <- epi_scenarios(days = 365)
negs <- min(unlist(sc[, intersect(cmts, names(sc))]))
chk("S4", "No negative state in the 10 scenarios (minimum value)", negs, ">= 0", -1e-6, Inf, "STRUCT", "%.1e")
o <- sim1(regimen(iv("LEV", 1500, 0, 0.25)), end = 240, delta = 0.05)
elim <- (3.8 / 26) * auc(o, "LEV_C")
mb <- (elim + tail(o$LEV_C, 1) + tail(o$LEV_P, 1)) / 1500
chk("S5", "LEV mass balance: (eliminated + remaining) / dose", mb, "1", 0.995, 1.005, "STRUCT", "%.4f")
ev <- regimen(cbz_titration(600, days = 365))
o <- sim1(ev, days = 730, delta = 24, param = list(LAM0 = 5))
chk("S6", "CBZ 1 year then stopped: rate at 2 years / LAM0 (no disease modification, MESS)",
    tail(o$SZ28, 1) / 5, "1 (Marson 2005)", 0.99, 1.01, "STRUCT", "%.3f")

## ── P: pharmacokinetics ───────────────────────────────────────────────────────
o <- sim1(regimen(oral("VPA", 1000, days = 20)), days = 20, delta = 0.25)
d <- o[o$time >= 24 * 18 & o$time < 24 * 18 + 12, ]
chk("P1", "VPA 500 mg BID: total trough (mg/L)", min(d$C_VPA), "TDM range 50-100", 50, 100)
chk("P2", "VPA 500 mg BID: total peak (mg/L)", max(d$C_VPA), "TDM range 50-100", 50, 100)
fu1 <- with(as.list(param(mod)), { C <- 70.5; b <- KD_VPA + BMAX_VPA - C; 0.5 * (-b + sqrt(b^2 + 4 * C * KD_VPA)) })
fu2 <- with(as.list(param(mod)), { C <- 106.8; b <- KD_VPA + BMAX_VPA - C; 0.5 * (-b + sqrt(b^2 + 4 * C * KD_VPA)) })
chk("P3", "VPA free at total 70.5 mg/L (binding)", fu1, "9.8 (Cramer 1986)", 9.3, 10.3, "FIT")
chk("P4", "VPA free at total 106.8 mg/L (binding)", fu2, "18.9 (Cramer 1986)", 18.0, 19.8, "FIT")
o2 <- sim1(regimen(oral("VPA", 1000, days = 10)), days = 14, delta = 0.5)
chk("P5", "VPA terminal half-life (h)", hl(o2, "C_VPA", 24 * 11, 24 * 12), "9-16 (Zaccara 1988)", 9, 16.5)
o <- sim1(regimen(oral("VPA", 1000, days = 40), cbz_titration(800, days = 40)), days = 40, delta = 0.25)
d2 <- o[o$time >= 24 * 38 & o$time < 24 * 38 + 12, ]
chk("P6", "VPA trough with CBZ / without (enzyme induction)", min(d2$C_VPA) / min(d$C_VPA), "0.71 (Cramer MULTI/SOLE)", 0.6, 0.85, "FIT", "%.2f")
o <- sim1(regimen(iv("LEV", 4000, 0, 0.25)), end = 48, delta = 1/12)
chk("P7", "LEV 4000 mg IV over 15 min: Cmax (mg/L)", max(o$C_LEV), "145 (Ramael 2006)", 116, 174)
chk("P8", "LEV 4000 mg IV: AUC0-48 (mg*h/L)", auc(o, "C_LEV"), "1239 (Ramael 2006)", 991, 1487)
chk("P9", "LEV terminal half-life (h)", hl(o, "C_LEV", 24, 36), "7-8 (Ramael 2006, Patsalos 2000)", 6, 9)
o <- sim1(regimen(iv("LEV", 2500, 0, 5/60)), end = 48, delta = 1/12)
chk("P10", "LEV 2500 mg IV over 5 min: Cmax (mg/L)", max(o$C_LEV), "94.3 (Ramael 2006)", 75, 113)
o <- sim1(regimen(iv("LEV", 1500, 0, 5/60)), end = 6, delta = 1/12)
chk("P11", "LEV 1500 mg IV: SV2A occupancy at 4 h", o$E_SV2A[which.min(abs(o$time - 4))], "0.78-0.84 (Finnema 2019)", 0.73, 0.89, "PRED", "%.2f")
o <- sim1(regimen(oral("LEV", 2000, days = 7)), days = 7, delta = 0.25); d <- o[o$time >= 144, ]
chk("P12", "LEV 1000 mg BID: steady-state trough (mg/L)", min(d$C_LEV), "TDM range 12-46", 12, 46)
o <- sim1(regimen(oral("CBZ", 400, days = 0.5)), end = 240, delta = 1)
chk("P13", "CBZ single dose 200 mg: half-life (h)", hl(o, "C_CBZ", 72, 144), "25-65 (Bertilsson 1986)", 25, 65)
o <- sim1(regimen(cbz_titration(600, days = 60)), days = 62, delta = 0.5)
chk("P14", "CBZ 600 mg/d after 60 days: half-life (h)", hl(o, "C_CBZ", 24 * 61, 24 * 62), "12-17 (Bertilsson 1986)", 12, 17)
mc <- mean(o$C_CBZ[o$day > 50 & o$day < 60])
chk("P15", "CBZ 600 mg/d steady state (mg/L)", mc, "TDM range 4-12", 4, 12)
chk("P16", "CBZ-E / CBZ ratio at steady state", mean(o$C_CBZE[o$day > 50 & o$day < 60]) / mc, "0.1-0.3 (Bertilsson 1986)", 0.1, 0.3, "PRED", "%.2f")
e <- o$ENZ[o$day <= 60]; d95 <- o$day[which(e >= 1 + 0.95 * (max(e) - 1))[1]]
chk("P17", "CBZ autoinduction 95% complete (days)", d95, "21-35 (3-5 weeks)", 21, 35, "PRED", "%.0f")
lhl <- function(ev) { o <- sim1(ev, days = 70, delta = 1); hl(o, "C_LTG", 24 * 61, 24 * 63) }
chk("P18", "LTG monotherapy half-life (h)", lhl(regimen(oral("LTG", 100, days = 60))), "~29 (24-35, Rambeck 1993)", 24, 35, "FIT")
chk("P19", "LTG half-life with CBZ (h)", lhl(regimen(oral("LTG", 100, days = 60), cbz_titration(800, days = 70))), "~14 (Rambeck 1993)", 11, 17)
chk("P20", "LTG half-life with VPA 1000 mg/d (h)", lhl(regimen(oral("LTG", 100, days = 60), oral("VPA", 1000, days = 70))), "~59 (30-89, Rambeck 1993)", 30, 89)
o <- sim1(regimen(ltg_titration(200, "mono", days = 120)), days = 120, delta = 1)
chk("P21", "LTG 200 mg/d monotherapy steady state (mg/L)", mean(o$C_LTG[o$day > 100]), "TDM range 2.5-15", 2.5, 15)
o <- sim1(regimen(oral("VPA", 250, days = 20)), days = 20, delta = 0.5)
chk("P22", "VPA 250 mg/d: LTG clearance inhibition (%)", 100 * (1 - mean(o$CLLTG[o$day > 18]) / 1.84), "51.5 (Gidal 2003)", 40, 63)
o <- sim1(regimen(oral("EVE", 2, days = 20, per_day = 1)), days = 20, delta = 1)
chk("P23", "Everolimus 2 mg/d trough (ug/L) = EXIST-3 low exposure", min(o$C_EVE[o$day > 18]), "3-7 (French 2016)", 3, 7)
o <- sim1(regimen(oral("EVE", 5, days = 20, per_day = 1)), days = 20, delta = 1)
chk("P24", "Everolimus 5 mg/d trough (ug/L) = EXIST-3 high exposure", min(o$C_EVE[o$day > 18]), "9-15 (French 2016)", 9, 15)
o <- sim1(regimen(iv("LZP", 4, 0)), end = 72, delta = 1/12)
chk("P25", "Lorazepam half-life (h)", hl(o, "C_LZP", 24, 48), "12-15 (Greenblatt 1979)", 11, 16)

## ── E: efficacy, newly diagnosed epilepsy ─────────────────────────────────────
k <- epi_newdx(function(s, d) regimen(cbz_titration(600, start = s, days = d)),
               function(s, d) regimen(oral("LEV", 2000, start = s, days = d)), n = 1000)
chk("E1", "Newly diagnosed: seizure-free >=1 y on 1st drug (CBZ 600) (%)", 100 * k$sf1, "47 (Kwan 2000)", 43, 51, "FIT")
chk("E2", "1st-drug failures seizure-free on 2nd drug (LEV 2000) (%)", 100 * k$sf2_among_fail, "11 (Kwan 2000)", 7, 15, "FIT")
cat(sprintf("     seizure-free on 1st or 2nd drug: %.1f%% (not a check: Kwan's 47+14%% includes switches for intolerance, which the model has no term for)\n", 100 * k$sf_cum))
det <- k$detail; hi <- det$LAM0 * 3 > 20
chk("E3", "Not seizure-free: >20 vs <=20 pre-treatment seizures (3 mo) (ratio)",
    mean(!det$sf1[hi]) / mean(!det$sf1[!hi]), "51/29 = 1.76 (Kwan 2000)", 1.4, 2.2, "PRED", "%.2f")
vp <- epi_vpop(1000, seed = 41)
sfw <- function(ev, d1, d2) { o <- sim_pop(vp, ev, end_days = d2); set.seed(42); mean(rnb(win_count(o, d1, d2)) == 0) }
s_ltg <- sfw(regimen(ltg_titration(150, "mono", days = 336)), 168, 336)
s_cbz <- sfw(regimen(cbz_titration(600, days = 336)), 168, 336)
chk("E4", "LTG 150 vs CBZ 600, seizure-free last 24 of 48 wk: difference (pts)", 100 * (s_ltg - s_cbz),
    "39 vs 38 = +1 (Brodie 1995)", -5, 5, "FIT")
cat(sprintf("     absolute: LTG %.0f%%, CBZ %.0f%% (trial 39/38%% counted withdrawals as failures)\n", 100 * s_ltg, 100 * s_cbz))
s_lev <- sfw(regimen(oral("LEV", 1000, days = 220)), 30, 213)
s_cbz4 <- sfw(regimen(cbz_titration(400, days = 220)), 30, 213)
chk("E5", "LEV 1000 vs CBZ 400, 6-month seizure freedom at lowest dose: difference (pts)", 100 * (s_lev - s_cbz4),
    "58.5 vs 62.2 = -3.7 (Brodie 2007)", -10, 10)
cat(sprintf("     absolute: LEV %.0f%%, CBZ %.0f%% (trial 58.5/62.2%% per protocol)\n", 100 * s_lev, 100 * s_cbz4))
o_c <- sim_pop(vp, regimen(cbz_titration(800, days = 365)), end_days = 365)
o_v <- sim_pop(vp, regimen(oral("VPA", 1250, days = 365)), end_days = 365)
rr <- median(win_count(o_v, 30, 365)) / median(win_count(o_c, 30, 365))
chk("E6", "VPA 1250 vs CBZ 800 in focal seizures: median seizure-rate ratio", rr, "2.2/0.9 = 2.4 (Mattson 1992)", 2.0, 2.8, "FIT", "%.2f")

## ── T: adjunctive RCTs in refractory focal epilepsy ──────────────────────────
A <- function(ev) list(events = ev, param = list())
tr <- epi_trial(list(placebo = A(function(t) NULL), lev1000 = A(function(t) oral("LEV", 1000, start = t, days = 130)),
                     lev3000 = A(function(t) oral("LEV", 3000, start = t, days = 130))), n_max = 400, treat_days = 126)
ts <- trial_summary(tr); g <- function(a, c) ts[[c]][ts$arm == a]
chk("T1", "Cereghino 2000: placebo responders (%)", g("placebo", "responder"), "10.8", 6.8, 14.8, "FIT")
chk("T2", "Cereghino 2000: LEV 1000 mg responders (%)", g("lev1000", "responder"), "33.0", 28, 38, "FIT")
chk("T3", "Cereghino 2000: LEV 3000 mg responders (%)", g("lev3000", "responder"), "39.8", 34.8, 44.8)
chk("T4", "Cereghino 2000: seizure-free on LEV (%)", mean(c(g("lev1000", "seizure_free"), g("lev3000", "seizure_free"))), "11/199 = 5.5", 2, 10)
chk("T5", "Cereghino 2000: seizure-free on placebo (%)", g("placebo", "seizure_free"), "0/95", 0, 2)
tr2 <- epi_trial(list(placebo = A(function(t) NULL), lev1000 = A(function(t) oral("LEV", 1000, start = t, days = 120)),
                      lev2000 = A(function(t) oral("LEV", 2000, start = t, days = 120))), n_max = 400, treat_days = 112, seed = 12)
ts2 <- trial_summary(tr2); g2 <- function(a) ts2$responder[ts2$arm == a]
chk("T6", "Shorvon 2000: placebo responders (%)", g2("placebo"), "10.4", 6.4, 14.4)
chk("T7", "Shorvon 2000: LEV 1000 mg responders (%)", g2("lev1000"), "22.8", 17.8, 27.8)
chk("T8", "Shorvon 2000: LEV 2000 mg responders (%)", g2("lev2000"), "31.6", 26.6, 36.6)
tr3 <- epi_trial(list(placebo = A(function(t) NULL), lev3000 = A(function(t) oral("LEV", 3000, start = t, days = 90))),
                 n_max = 400, treat_days = 84, seed = 13)
ts3 <- trial_summary(tr3)
chk("T9", "Ben-Menachem 2000: LEV 3000 mg add-on responders (%)", ts3$responder[ts3$arm == "lev3000"], "42.1", 37.1, 47.1)
chk("T10", "Ben-Menachem 2000: placebo responders (%)", ts3$responder[ts3$arm == "placebo"], "16.7", 11.7, 21.7)
L <- function(dose) A(function(t) ltg_titration(dose, "ind", start = t, days = 170))
tr4 <- epi_trial(list(placebo = A(function(t) NULL), ltg300 = L(300), ltg500 = L(500)), n_max = 400, treat_days = 168, seed = 14)
ts4 <- trial_summary(tr4); g4 <- function(a, c) ts4[[c]][ts4$arm == a]
chk("T11", "Matsuo 1993: placebo median reduction (%)", g4("placebo", "median_red"), "8", 3, 13)
chk("T12", "Matsuo 1993: LTG 300 mg (on inducer) median reduction (%)", g4("ltg300", "median_red"), "20", 15, 25)
chk("T13", "Matsuo 1993: LTG 500 mg (on inducer) median reduction (%)", g4("ltg500", "median_red"), "36", 31, 41)
chk("T14", "Matsuo 1993: LTG 300 mg responders (%)", g4("ltg300", "responder"), "~20 (one-fifth)", 15, 25)
chk("T15", "Matsuo 1993: LTG 500 mg responders (%)", g4("ltg500", "responder"), "~33 (one-third)", 28, 38)
Ev <- function(dose) A(function(t) oral("EVE", dose, start = t, days = 130, per_day = 1))
tr5 <- epi_trial(list(placebo = A(function(t) NULL), low = Ev(2), high = Ev(5)), n_max = 400, base_wk = 8, min_base = 16,
                 treat_days = 126, eval_from = 42, tsc = TRUE, seed = 15)
ts5 <- trial_summary(tr5); g5 <- function(a, c) ts5[[c]][ts5$arm == a]
chk("T16", "EXIST-3: placebo responders (%)", g5("placebo", "responder"), "15.1 (9.2-22.8)", 9.2, 22.8)
chk("T17", "EXIST-3: low-exposure everolimus responders (%)", g5("low", "responder"), "28.2 (20.3-37.3)", 23.2, 33.2, "FIT")
chk("T18", "EXIST-3: high-exposure everolimus responders (%)", g5("high", "responder"), "40.0 (31.5-49.0)", 31.5, 49.0)
chk("T19", "EXIST-3: placebo median reduction (%)", g5("placebo", "median_red"), "14.9 (0.1-21.7)", 0.1, 21.7)
chk("T20", "EXIST-3: low-exposure median reduction (%)", g5("low", "median_red"), "29.3 (18.8-41.9)", 18.8, 41.9)
chk("T21", "EXIST-3: high-exposure median reduction (%)", g5("high", "median_red"), "39.6 (35.0-48.7)", 35.0, 48.7)

## ── SE: status epilepticus ────────────────────────────────────────────────────
tt <- 0.6; te <- 1.1
s0 <- epi_se(NULL, n = 400, end_h = 1.2)
chk("SE1", "Alldredge 2001: SE stopped on ED arrival, placebo (%)", 100 * se_cond(s0, tt, te), "21.1", 17, 25, "FIT")
s1 <- epi_se(regimen(iv("LZP", 2, tt), iv("LZP", 2, tt + 4/60)), n = 400, end_h = 1.2)
chk("SE2", "Alldredge 2001: lorazepam 2+2 mg IV (%)", 100 * se_cond(s1, tt, te), "59.1", 54, 64, "FIT")
ses <- epi_se(regimen(iv("LZP", 4, 0.5), iv("LEV", 4200, 1.0, 10/60)), n = 400, end_h = 2.2, param = list(A_SV2A_SE = 1.72))
chk("SE3", "ESETT, common-currency hypothesis (A_SV2A_SE = A_SV2A): LEV 60 mg/kg (%)", 100 * se_cond(ses, 1.0, 2.0), "47 (39-55)", 39, 55)
ses2 <- epi_se(regimen(iv("LZP", 4, 0.5), iv("LEV", 4200, 1.0, 10/60)), n = 400, end_h = 2.2)
chk("SE4", "ESETT with fitted A_SV2A_SE: LEV 60 mg/kg (%)", 100 * se_cond(ses2, 1.0, 2.0), "47 (39-55)", 39, 55, "FIT")
early <- se_cond(epi_se(regimen(iv("LZP", 4, 0.25)), n = 400, end_h = 0.8), 0.25, 0.75)
late  <- se_cond(epi_se(regimen(iv("LZP", 4, 2.0)), n = 400, end_h = 2.6), 2.0, 2.5)
chk("SE5", "Lorazepam at 15 min vs 2 h: termination ratio (time-dependent BZD resistance)", early / late,
    "> 1 (Kapur 1997; Naylor 2005; Gainza-Lein 2018)", 1.2, Inf, "PRED", "%.2f")
s_lz7 <- epi_se(regimen(iv("LZP", 7, 0.6)), n = 400, end_h = 1.0)
chk("SE6", "Treiman 1998: lorazepam 0.1 mg/kg, stopped within 20 min (%)", 100 * se_cond(s_lz7, 0.6, 0.6 + 1/3),
    "64.9 (timing assumed 36 min)", 55, 75)

res <- do.call(rbind, R)
n_pass <- sum(res$result == "PASS")
sink("epi_validation_results.txt")
cat("Epilepsy QSP model v2.0 — validation results\n")
cat(sprintf("Run: %s UTC | R %s | mrgsolve %s\n", format(Sys.time(), tz = "UTC"), getRversion(), packageVersion("mrgsolve")))
cat(sprintf("Checks passed: %d/%d (STRUCT %d/%d, FIT %d/%d, PRED %d/%d)\n\n", n_pass, nrow(res),
            sum(res$result == "PASS" & res$type == "STRUCT"), sum(res$type == "STRUCT"),
            sum(res$result == "PASS" & res$type == "FIT"), sum(res$type == "FIT"),
            sum(res$result == "PASS" & res$type == "PRED"), sum(res$type == "PRED")))
print(res, right = FALSE, row.names = FALSE)
cat("\nTrial summaries\n"); for (x in list(ts, ts2, ts3, ts4, ts5)) print(as.data.frame(x), digits = 3)
cat(sprintf("\nRuntime %.1f min\n", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
sink()
cat(sprintf("\n%d/%d checks passed\n", n_pass, nrow(res)))
