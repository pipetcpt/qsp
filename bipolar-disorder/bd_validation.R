## =============================================================================
##  bd_validation.R — calibration and validation checks for bd_mrgsolve_model.R
##  (bipolar disorder QSP v2.0)
##
##  Run from the bipolar-disorder/ directory:
##    Rscript bd_validation.R > bd_validation_output.txt
##  Writes bd_calibration.csv (one row per check).
##
##  Check types
##    structural : steady state, non-negativity, mass balance, rhythm
##    pk         : PK / target engagement against the cited study
##    fitted     : a parameter was tuned to this number
##    held-out   : not used in fitting
##    falsifier  : a published negative or null result the model must reproduce
## =============================================================================

if (!exists("bp")) source("bd_mrgsolve_model.R")

res <- list()
add <- function(id, type, check, model, lo, hi, source) {
  res[[length(res) + 1]] <<- data.frame(id = id, type = type, check = check,
    model = signif(model, 4), lo = lo, hi = hi,
    pass = is.finite(model) && model >= lo && model <= hi,
    source = source, stringsAsFactors = FALSE)
}
DIS <- c("EPIM", "EPID", "DA", "PKC", "GSK", "BDNF", "HT", "GLU", "IL6", "CORT",
         "YMRS", "MADRS", "GAF")
half_life <- function(r, col, from, to) {
  k <- r$time >= from & r$time <= to & r[[col]] > 0
  -log(2) / coef(lm(log(r[[col]][k]) ~ r$time[k]))[2]
}

## ---------------------------------------------------------------- structural
r <- bp_run("none", "euthymic", days = 730)
drift <- max(abs(unlist(r[nrow(r), DIS[-(1:2)]]) / unlist(r[1, DIS[-(1:2)]]) - 1))
add("S1", "structural", "Euthymic, untreated: max relative drift of 11 mediator/clinical states over 2 y",
    drift, 0, 1e-9, "internal")
add("S2", "structural", "Euthymic, untreated: YMRS / MADRS / GAF at 2 y = 2 / 4 / 90 (sum of abs error)",
    abs(r$YMRS[nrow(r)] - 2) + abs(r$MADRS[nrow(r)] - 4) + abs(r$GAF[nrow(r)] - 90), 0, 1e-6, "internal")
neg <- 0; nas <- 0
for (pt in c("mania", "depression", "euthymic")) for (k in bp_regimens$key) {
  x <- bp_run(k, pt, days = 365, delta = 12)
  st <- as.matrix(x[, setdiff(bp_cmt_names(), c("CLKX", "CLKY"))])   # oscillator states are signed
  neg <- min(neg, min(st)); nas <- nas + sum(!is.finite(st))
}
add("S3", "structural", "17 regimens x 3 patient types, 1 y: non-finite values", nas, 0, 0, "internal")
add("S4", "structural", "17 regimens x 3 patient types, 1 y: most negative state (26 non-oscillator states)", neg, -1e-6, 0, "internal")
r <- bp_run(ev(cmt = .cm("LIG"), amt = 10), "euthymic", end = 24 * 30, delta = 0.25)
add("S5", "structural", "Lithium 10 mmol: AUC x CL / dose (mass balance)",
    sum(r$C_LI) * 0.25 * 0.25 * 100 * 0.06 / 10, 0.98, 1.01, "internal")
r <- bp_run(ev(cmt = .cm("QTPG"), amt = 300), "euthymic", end = 24 * 4, delta = 0.05)
add("S6", "structural", "Quetiapine 300 mg: AUC x CL/F / dose (mass balance)",
    sum(r$C_QTP) * 0.05 / 1000 * 81 / 300, 0.98, 1.01, "internal")
r <- bp_run("none", "euthymic", days = 20, delta = 0.1)
pk <- r$time[which(diff(sign(diff(r$CLKX))) < 0) + 1]
add("S7", "structural", "Circadian oscillator, untreated: period (h)", mean(diff(tail(pk, 6))), 23.95, 24.05, "internal")
r2 <- bp_run(dose_lithium(900, 2, days = 30), "euthymic", days = 30, delta = 0.1)
pk2 <- r2$time[which(diff(sign(diff(r2$CLKX))) < 0) + 1]
add("S8", "structural", "Lithium 900 mg/d: period lengthening (h) (Li lengthens period; McCarthy 2013 in vitro)",
    mean(diff(tail(pk2, 6))) - 24, 0.1, 1.0, "assumption, direction from PMID 24150227")
rm_ <- bp_run("none", "mania", days = 1, delta = 1); rd_ <- bp_run("none", "depression", days = 1, delta = 1)
add("S9", "structural", "Untreated full episodes start at YMRS 32 (mania) and MADRS 30 (depression): abs error",
    abs(rm_$YMRS[1] - 32) + abs(rd_$MADRS[1] - 30), 0, 0.5, "internal")

## ---------------------------------------------------------------- PK
r <- bp_run(dose_lithium(900, 2, days = 14), "euthymic", days = 21, delta = 0.25)
trough <- r$C_LI[r$time == 24 * 13]
add("P1", "pk", "Lithium carbonate 900 mg/d (bid), CrCl 100: 12-h trough at day 13 (mmol/L)", trough, 0.5, 0.8,
    "Grandjean 2009 (PMID 19374461): usual maintenance 0.6-0.8")
add("P2", "pk", "Lithium terminal t1/2 after stopping (h)", half_life(r, "C_LI", 24 * 16, 24 * 21), 18, 36,
    "Grandjean 2009: 18-36 h")
r40 <- bp_run(dose_lithium(1200, 2, days = 14), "euthymic", days = 14, delta = 1, pars = list(CRCL = 40))
add("P3", "pk", "Lithium 1200 mg/d at CrCl 40 mL/min: day-14 trough (toxic > 1.5)", r40$C_LI[r40$time == 24 * 13 + 12], 1.5, 4,
    "Grandjean 2009: renal clearance tracks GFR")
r <- bp_run(dose_valproate(1000, 2, days = 14), "euthymic", days = 20, delta = 0.25)
v1000 <- r$C_VPA[r$time == 24 * 13]
add("P4", "pk", "Divalproex 1000 mg/d: total VPA trough day 13 (ug/mL)", v1000, 50, 100, "Perucca 2002 (PMID 12269862): therapeutic 50-100")
add("P5", "pk", "Valproate t1/2 over the first 24 h after the last dose (therapeutic range) (h)",
    half_life(r, "C_VPA", 24 * 14 + 6, 24 * 15 + 6), 9, 18, "Perucca 2002: 9-16 h")
r15 <- bp_run(dose_valproate(1500, 2, days = 14), "euthymic", days = 14, delta = 0.25)
v1500 <- r15$C_VPA[r15$time == 24 * 13]
add("P6", "pk", "Divalproex 1500 vs 1000 mg/d: total trough ratio (<1.5 = saturable binding)", v1500 / v1000, 1.1, 1.4,
    "Perucca 2002: total concentration rises less than dose-proportionally")
add("P7", "pk", "Unbound fraction at total VPA ~100 ug/mL (%)",
    100 * r15$FU_VPA[which.min(abs(r15$C_VPA - 100))], 7, 15, "Perucca 2002: ~10 %, higher above 100")
r <- bp_run(ev(cmt = .cm("QTPG"), amt = 300), "euthymic", end = 48, delta = 0.05)
add("P8", "pk", "Quetiapine IR: terminal t1/2 (h)", half_life(r, "C_QTP", 12, 36), 5, 8, "DeVane 2001 (PMID 11510628): ~6-7 h")
add("P9", "pk", "Quetiapine IR: tmax (h)", r$time[which.max(r$C_QTP)], 1, 2, "DeVane 2001: 1-2 h")
r <- bp_run(dose_quetiapine(450, 2, days = 21, titration = c()), "euthymic", days = 21, delta = 0.25)
t0 <- 24 * 20
occ_pk <- r$OCC_D2[r$time == t0 + 2.5]
add("P10", "pk", "Quetiapine 450 mg/d (bid) steady state: D2 occupancy 2.5 h post dose (%)", occ_pk, 50, 70,
    "Kapur 2000 (PMID 10839333): 58-64 % at 2-3 h")
r1 <- bp_run(dose_quetiapine(300, 2, days = 21, titration = c()), "euthymic", days = 21, delta = 0.25)
occ_tr <- r1$OCC_D2[r1$time == t0 + 11.75]
add("P11", "pk", "Quetiapine 300 mg/d (bid) steady state: D2 occupancy 12 h post dose (%)", occ_tr, 0, 27,
    "Kapur 2000: 0-27 % at 12-14 h (held out)")
r <- bp_run(dose_lamotrigine(200, days = 28, titration = list()), "euthymic", days = 35, delta = 0.5)
l200 <- mean(r$C_LTG[r$time >= 24 * 20 & r$time < 24 * 21])
add("P12", "pk", "Lamotrigine 200 mg/d monotherapy: average Css (ug/mL)", l200, 2, 5, "Rambeck 1993 (PMID 8119045)")
add("P13", "pk", "Lamotrigine monotherapy terminal t1/2 (h)", half_life(r, "C_LTG", 24 * 29, 24 * 35), 22, 37, "Rambeck 1993: ~24-35 h")
r <- bp_run(bp_regimen("ltg_vpa_maint", 35), "euthymic", days = 35, delta = 0.5)
add("P14", "pk", "Lamotrigine + divalproex 1000: LTG Css ratio vs monotherapy", mean(r$C_LTG[r$time >= 24 * 20 & r$time < 24 * 21]) / l200, 1.7, 2.6,
    "Yuen 1992 (PMID 1524964); Rambeck 1993: t1/2 48-59 h with VPA")

## ---------------------------------------------------------------- fitted
tm <- function(k, d = 21) bp_trial(k, "mania", d)[["change"]]
td <- function(k, d = 56) bp_trial(k, "depression", d)[["change"]]
pm21 <- tm("none")
add("C1", "fitted", "Mania, placebo: YMRS change day 21", pm21, -7.2, -6.2, "Bowden 2005 (PMID 15669897): -6.7")
add("C2", "fitted", "Mania, quetiapine ~600 mg/d: YMRS change day 21", tm("qtp_mania"), -15.1, -14.1, "Bowden 2005: -14.6")
li21 <- tm("li_mania")
add("C3", "fitted", "Mania, lithium 1200 mg/d: YMRS change day 21", li21, -15.6, -13.6, "Bowden 2005: lithium similar to quetiapine")
add("C4", "fitted", "Mania, divalproex 1500 mg/d vs lithium: YMRS change difference day 21", tm("vpa_mania") - li21, -1, 1,
    "Bowden 1994 (PMID 8120960): divalproex 48 % vs lithium 49 % responders")
pd56 <- td("none")
add("C5", "fitted", "Depression, placebo: MADRS change week 8", pd56, -11.8, -10.3, "BOLDER I -10.3 (PMID 15994719); EMBOLDEN I -11.8 (PMID 20122369)")
q300 <- td("qtp_dep300")
add("C6", "fitted", "Depression, quetiapine 300 vs placebo: MADRS difference week 8", q300 - pd56, -6.1, -3.6,
    "BOLDER I -6.1; EMBOLDEN I -3.6")
add("C7", "fitted", "Depression, lithium vs placebo: MADRS difference week 8", td("li_dep") - pd56, -2.5, -1.1, "EMBOLDEN I: -13.6 vs -11.8 (n.s.)")
pd49 <- td("none", 49)
add("C8", "fitted", "Depression, lamotrigine 25->200 vs placebo: MADRS difference week 7", td("ltg_dep", 49) - pd49, -4, -2,
    "Geddes 2009 IPD meta (PMID 19118318): modest effect (RR response 1.22)")
add("C9", "fitted", "Maintenance, lithium vs placebo: manic recurrence HR (1 y)", bp_hr("li_maint", which = "mania"), 0.57, 0.67,
    "Geddes 2004 (PMID 14754766): RR 0.62")
add("C10", "fitted", "Maintenance, lithium vs placebo: depressive recurrence HR (1 y)", bp_hr("li_maint", which = "depression"), 0.67, 0.77,
    "Geddes 2004: RR 0.72")
r <- bp_run("none", "euthymic", days = 270, delta = 24)
add("C11", "fitted", "Maintenance, placebo: P(depressive episode) at 270 d", r$P_DEPR[nrow(r)], 0.45, 0.55,
    "Goodwin 2004 (PMID 15096085): placebo median 270 d")

## ---------------------------------------------------------------- held out
add("H1", "held-out", "Mania, placebo: YMRS change day 7", tm("none", 7), -6.5, -3.5, "Bowden 2005: -4.89")
add("H2", "held-out", "Mania, quetiapine: YMRS change day 7", tm("qtp_mania", 7), -10, -6.5, "Bowden 2005: -8.03")
add("H3", "held-out", "Mania, quetiapine: YMRS change day 84", tm("qtp_mania", 84), -24, -17, "Bowden 2005: -20.3")
add("H4", "held-out", "Mania, placebo: YMRS change day 84 (LOCF, 64 % placebo dropout)", tm("none", 84), -12, -6, "Bowden 2005: -9.0")
add("H5", "held-out", "Mania, quetiapine added to lithium vs lithium alone: YMRS difference day 21",
    tm("li_qtp_mania") - li21, -6.3, -1.3, "Sachs 2004 (PMID 15117400): -13.76 vs -9.93")
add("H6", "held-out", "Depression, quetiapine 600 vs 300 mg: MADRS difference week 8", td("qtp_dep600") - q300, -1.5, 0.5,
    "EMBOLDEN I -16.1 vs -15.4; BOLDER I -16.7 vs -16.4")
r <- bp_run("none", "mania", days = 365, delta = 24)
tY <- r$time[which(r$YMRS <= 12)[1]] / 24 / 7
add("H7", "held-out", "Untreated mania: weeks to YMRS <= 12", tY, 6, 20, "Solomon 2010 (PMID 20368510): median episode 13 weeks")
r <- bp_run("none", "depression", days = 365, delta = 24)
tM <- r$time[which(r$MADRS <= 12)[1]] / 24 / 7
add("H8", "held-out", "Untreated depression / mania recovery time ratio", tM / tY, 1.1, 2.5,
    "Solomon 2010: recovery HR mania vs MDE 1.71")
add("H9", "held-out", "Untreated depression: recovered (MADRS <= 12) within 52 weeks (weeks)", tM, 0, 52,
    "Solomon 2010: >75 % recover within 1 year")
hli <- bp_hr("li_maint"); hv <- bp_hr("vpa_maint"); hlv <- bp_hr("li_vpa_maint")
add("H10", "held-out", "Lithium vs placebo: any recurrence HR", hli, 0.50, 0.84, "Geddes 2004: RR 0.65 (0.50-0.84)")
add("H11", "held-out", "BALANCE: lithium vs valproate HR", hli / hv, 0.51, 1.00, "BALANCE 2010 (PMID 20092882): 0.71 (0.51-1.00)")
add("H12", "held-out", "BALANCE: combination vs valproate HR", hlv / hv, 0.42, 0.83, "BALANCE 2010: 0.59 (0.42-0.83)")
add("H13", "held-out", "BALANCE: combination vs lithium HR", hlv / hli, 0.58, 1.17, "BALANCE 2010: 0.82 (0.58-1.17)")
for (w in c("any", "mania", "depression")) {
  tgt <- c(any = 0.28, mania = 0.30, depression = 0.26)[w]
  add(paste0("H14", substr(w, 1, 1)), "held-out", paste0("Trial 126: quetiapine added to lithium vs lithium, ", w, " recurrence HR"),
      bp_hr("li_qtp_maint", which = w) / bp_hr("li_maint", which = w), tgt * 0.65, tgt * 1.5, sprintf("Vieta 2008 (PMID 18579216): %.2f", tgt))
}
t144q <- list(any = c(0.29, 0.23, 0.38), mania = c(0.29, 0.21, 0.40), depression = c(0.30, 0.20, 0.44))
t144l <- list(any = c(0.46, 0.36, 0.59), mania = c(0.37, 0.27, 0.53), depression = c(0.59, 0.42, 0.84))
for (w in names(t144q)) {
  q <- t144q[[w]]; l <- t144l[[w]]
  add(paste0("H15", substr(w, 1, 1)), "held-out", paste0("Trial 144: quetiapine vs placebo, ", w, " recurrence HR"),
      bp_hr("qtp_maint", which = w), q[2], q[3], sprintf("Weisler 2011 (PMID 22054050): %.2f (%.2f-%.2f)", q[1], q[2], q[3]))
  add(paste0("H16", substr(w, 1, 1)), "held-out", paste0("Trial 144: lithium vs placebo, ", w, " recurrence HR"),
      bp_hr("li_maint", which = w), l[2], l[3], sprintf("Weisler 2011: %.2f (%.2f-%.2f)", l[1], l[2], l[3]))
}
## Within-trial ratios cancel the randomised-withdrawal design effect (abrupt
## quetiapine discontinuation in the placebo arm inflates its hazard).
for (w in names(t144q)) {
  tr <- t144q[[w]][1] / t144l[[w]][1]
  add(paste0("H22", substr(w, 1, 1)), "held-out", paste0("Trial 144 within-trial ratio: quetiapine HR / lithium HR, ", w),
      bp_hr("qtp_maint", which = w) / bp_hr("li_maint", which = w), tr * 0.7, tr * 1.4,
      sprintf("Weisler 2011: %.2f / %.2f = %.2f", t144q[[w]][1], t144l[[w]][1], tr))
}
add("H17", "held-out", "Lamotrigine maintenance: depressive HR minus manic HR (< 0 = depression-predominant)",
    bp_hr("ltg_maint", which = "depression") - bp_hr("ltg_maint", which = "mania"), -1, -0.05,
    "Goodwin 2004: lamotrigine more robust against depression; lithium against mania")
r <- bp_run("none", "euthymic", days = 548, delta = 24)
add("H18", "held-out", "Placebo: P(manic episode) at 18 months", r$P_MANIA[nrow(r)], 0, 0.5, "Goodwin 2004: placebo median for mania not reached")
## Allen 2006: efficacy rises linearly with VPA level; 71-85 ug/mL ~60 % and >94 ~120 % better than placebo
tm_vpa <- function(mg) bp_trial(dose_valproate(mg, 2, days = 21), "mania", 21)[["change"]] - pm21
r_lo <- bp_run(dose_valproate(1250, 2, days = 21), "euthymic", days = 21, delta = 1)
r_hi <- bp_run(dose_valproate(2500, 2, days = 21), "euthymic", days = 21, delta = 1)
add("H19", "held-out", sprintf("Allen 2006: placebo-adjusted VPA effect, day-21 level %.0f vs %.0f ug/mL (ratio)",
                               r_lo$C_VPA[nrow(r_lo)], r_hi$C_VPA[nrow(r_hi)]),
    tm_vpa(1250) / tm_vpa(2500), 0.3, 0.75, "Allen 2006 (PMID 16449481): 60 % vs 120 % more effective than placebo")
## BDNF state marker (Fernandes 2015): reduced in mania and more in depression, normal in euthymia
rb_m <- bp_run("none", "mania", days = 1); rb_d <- bp_run("none", "depression", days = 1)
add("H20", "held-out", "BDNF deficit, mania / depression ratio", (1 - rb_m$BDNF[1]) / (1 - rb_d$BDNF[1]), 0.4, 0.9,
    "Fernandes 2015 (PMID 26621529): g -0.57 mania vs -0.93 depression (ratio 0.61)")
## Vieta 2008 weight: after stabilisation on Li + QTP, continuing QTP vs stopping (+0.5 vs -1.9 kg)
ev_c <- bp_combine(dose_lithium(900, 2, days = 532), dose_quetiapine(400, 2, days = 532, titration = c()))
ev_s <- bp_combine(dose_lithium(900, 2, days = 532), dose_quetiapine(400, 2, days = 168, titration = c()))
wc <- bp_run(ev_c, "euthymic", days = 532); ws <- bp_run(ev_s, "euthymic", days = 532)
add("H21", "held-out", "Trial 126 design: weight, continuing vs stopping quetiapine after 24 wk (kg difference at +52 wk)",
    wc$WTG[nrow(wc)] - ws$WTG[nrow(ws)], 1.2, 3.6, "Vieta 2008: +0.5 vs -1.9 kg (2.4)")

## ---------------------------------------------------------------- falsifiers
r <- bp_run("ltg_maint", "euthymic", days = 365)
add("F1", "falsifier", "Lamotrigine 1 y: weight change (kg) (weight-neutral)", r$WTG[nrow(r)], -0.1, 0.5, "Goodwin 2004 / label: weight-neutral")
mx <- 0
for (k in c("qtp_dep300", "qtp_dep600", "ltg_dep", "li_dep", "li_qtp_dep")) mx <- max(mx, max(bp_run(k, "depression", days = 56)$YMRS))
add("F2", "falsifier", "Depression arms: peak YMRS (no treatment-emergent mania)", mx, 0, 8, "BOLDER I: emergent mania 3.2 % vs 3.9 % placebo")
mx <- 0
for (k in c("li_mania", "vpa_mania", "qtp_mania", "li_qtp_mania")) {
  x <- bp_run(k, "mania", days = 84); mx <- max(mx, max(x$MADRS) - x$MADRS[1])
}
add("F3", "falsifier", "Mania arms: rise in MADRS above baseline (antimanic drugs do not induce depression)", mx, -100, 0.5,
    "Goodwin 2004: no evidence of affective switch")
r <- bp_run("li_maint", "euthymic", days = 365)
add("F4", "falsifier", "Euthymic patient on lithium 1 y: YMRS / MADRS stay at euthymic floor (max deviation)",
    max(abs(r$YMRS - 2), abs(r$MADRS - 4)), 0, 0.5, "internal: drugs cannot push scores below the floor or above it")

## ---------------------------------------------------------------- report
tab <- do.call(rbind, res)
write.csv(tab, "bd_calibration.csv", row.names = FALSE)
options(width = 200)
for (ty in c("structural", "pk", "fitted", "held-out", "falsifier")) {
  s <- tab[tab$type == ty, ]
  cat(sprintf("\n== %s: %d/%d pass\n", ty, sum(s$pass), nrow(s)))
  for (i in seq_len(nrow(s)))
    cat(sprintf("  [%s] %-4s %-95s model=%-10s [%s, %s]  %s\n", ifelse(s$pass[i], "PASS", "MISS"), s$id[i],
                substr(s$check[i], 1, 95), format(s$model[i]), s$lo[i], s$hi[i], s$source[i]))
}
cat(sprintf("\nTOTAL: %d/%d checks pass\n", sum(tab$pass), nrow(tab)))
