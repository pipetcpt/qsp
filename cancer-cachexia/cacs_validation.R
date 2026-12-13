## =============================================================================
## Cancer cachexia QSP v1.1 — validation
## Run from cancer-cachexia/:  Rscript cacs_validation.R > cacs_validation_output.txt
## Writes cacs_calibration.csv. Requires cacs_fit.csv (Rscript cacs_fit.R).
## Groups: structural, PK, fitted (re-check), held-out (not used in the fit).
## =============================================================================
source("cacs_trials.R")
rows <- list()
add <- function(group, check, observed, model, pass, source = "") {
  rows[[length(rows) + 1]] <<- data.frame(group = group, check = check, observed = observed,
                                          model = model, pass = pass, source = source)
  cat(sprintf("[%-10s] %-4s %-66s obs %-26s model %s\n", group, if (pass) "PASS" else "MISS",
              check, observed, model))
}
inr <- function(x, lo, hi) is.finite(x) && x >= lo && x <= hi
f2 <- function(x) sprintf("%+.2f", x)
simp <- function(patient, pars = list(), events = NULL, end = 168, delta = 1, add = numeric()) {
  m <- param(mod, modifyList(modifyList(patient, fit_pars()), pars))
  o <- if (is.null(events)) mrgsim_df(m, end = end, delta = delta, add = add)
       else mrgsim_df(m, events = events, end = end, delta = delta, add = add)
  o[!duplicated(o$time), ]
}

## ------------------------------------------------------------------ structural
b <- check_baseline()
add("structural", "Tumour-free host is a steady state (365 d, 10 states)", "drift < 0.01 %",
    sprintf("max %.2e %%", max(abs(b$drift_pct[b$state != "ECOG"]))), max(abs(b$drift_pct[b$state != "ECOG"])) < 0.01)
h <- simp(pat_healthy, end = 182)
add("structural", "Tumour-free host: 6-month survival (v1: 88 %)", ">= 98 %",
    sprintf("%.1f %%", 100 * tail(h$SURV, 1)), tail(h$SURV, 1) >= 0.98)
o <- simp(pat_nsclc, end = 168, delta = 0.25)
dt <- diff(o$time); E <- sum((head(o$EBALO, -1) + tail(o$EBALO, -1)) / 2 * dt)
st <- (tail(o$FATM, 1) - o$FATM[1]) * 9440 + (tail(o$MUSC, 1) - o$MUSC[1]) * 1050
add("structural", "Energy closure, untreated NSCLC 168 d (v1 gap 27 %)", "gap < 0.5 %",
    sprintf("%.3f %%", 100 * abs(E - st) / abs(E)), abs(E - st) / abs(E) < 0.005)
## (first draft compared the dex-induced AgRP rise at day 60 vs day 0; that mixes in
## the different disease state on those days, so the tolerance state is compared
## directly. v1 used exp(-(t - 3)/16) on the simulation clock: a course started on
## day 60 kept 2 % of its appetite effect on its own day 7.)
dexw <- function(t0) {
  a <- simp(pat_nsclc, events = shift_ev(ev_dexamethasone(30), t0), end = t0 + 8)
  a$DXTOL[a$time == t0 + 7]
}
r <- dexw(60) / dexw(0)
add("structural", "Dexamethasone tolerance follows exposure, not clock (start d60 vs d0)", "ratio 1 (v1: ~0.02)",
    sprintf("%.3f", r), abs(r - 1) < 0.05)
pw <- sapply(c(100, 200, 400), function(mg) trial_mix(MIX_PONS, crit_pons, ev_pons_p2(mg))[["BW"]])
add("structural", "Ponsegromab dose-response is monotone (v1: 100 mg = 400 mg)", "100 < 200 < 400 mg",
    paste(sprintf("%.2f", pw), collapse = " / "), all(diff(pw) > 0))
hy <- check_hysteresis(c(0, 120, 240))
add("structural", "Later curative therapy leaves a larger permanent muscle deficit", "monotone",
    paste(hy$permanent_deficit_kg, collapse = " / "), all(diff(hy$permanent_deficit_kg) > 0))
n24 <- simp(pat_nsclc, end = 168); p24 <- simp(pat_panc, end = 168)
add("structural", "Pancreatic archetype wastes faster than NSCLC (24 wk)", "panc > NSCLC",
    sprintf("%.1f vs %.1f %%", tail(p24$PCTWL, 1), tail(n24$PCTWL, 1)), tail(p24$PCTWL, 1) > tail(n24$PCTWL, 1))

## ------------------------------------------------------------------ PK
thalf <- function(e, v, t1, t2, end = 3) {
  o <- simp(pat_trial, events = e, end = end, delta = 1 / 96)
  y1 <- o[[v]][which.min(abs(o$time - t1))]; y2 <- o[[v]][which.min(abs(o$time - t2))]
  24 * log(2) * (t2 - t1) / log(y1 / y2)
}
pk <- list(
  list("Anamorelin terminal t1/2 (Leese 2015)", ev(amt = 35, cmt = CMT("ANAD")), "CANA", 0.5, 1, "6-7 h", 5, 8),
  list("Megestrol t1/2 (label; mean ~34 h)", ev(amt = 240, cmt = CMT("MEGD")), "CMEG", 1, 3, "20-50 h", 20, 50),
  list("Olanzapine t1/2 (label 21-54 h)", ev(amt = 1.5, cmt = CMT("OLZD")), "COLZ", 1, 3, "21-54 h", 21, 54),
  list("Dexamethasone t1/2 (~3-5 h)", ev(amt = 3.2, cmt = CMT("DEXD")), "CDEX", 0.5, 1, "3-5 h", 3, 5),
  list("Celecoxib t1/2 (label ~11 h)", ev(amt = 80, cmt = CMT("CELD")), "CCEL", 0.5, 1.5, "8-15 h", 8, 15))
for (x in pk) {
  if (x[[3]] == "CCEL") {
    o <- simp(pat_trial, events = x[[2]], end = 3, delta = 1 / 96)
    cc <- o$CELC; t <- o$time
    y1 <- cc[which.min(abs(t - x[[4]]))]; y2 <- cc[which.min(abs(t - x[[5]]))]
    th <- 24 * log(2) * (x[[5]] - x[[4]]) / log(y1 / y2)
  } else th <- thalf(x[[2]], x[[3]], x[[4]], x[[5]])
  add("PK", x[[1]], x[[6]], sprintf("%.1f h (v1: days)", th), inr(th, x[[7]], x[[8]]))
}
en <- enrol(pat_trial, crit_pons)
o1 <- arm(pat_trial, en$t0, ev_pons_p1(), weeks = 15, bg = en$bg, extra_days = c(0.125, 1:105))
fr <- max(o1$GDFFREE[o1$day >= 0.125 & o1$day <= 105])
add("PK", "Ponsegromab 200 mg q3w: free serum GDF-15 below LLOQ d1-wk15 (Crawford 2024)",
    "< 0.0424 ng/mL", sprintf("max %.4f", fr), fr < 0.0424)
tcz <- arm(pat_nsclc, enrol_day(pat_nsclc, crit_cachexia), ev_tocilizumab(84), weeks = 12)
tpl <- arm(pat_nsclc, enrol_day(pat_nsclc, crit_cachexia), NULL, weeks = 12)
il6r <- at(tcz, 84)$IL6 / at(tpl, 84)$IL6
add("PK", "Tocilizumab: serum IL-6 rises while CRP normalises (Nishimoto 2008)", "IL-6 >= 2x, CRP < 5",
    sprintf("IL-6 x%.1f, CRP %.1f", il6r, at(tcz, 84)$CRP), il6r >= 2 && at(tcz, 84)$CRP < 5)

## ------------------------------------------------------------------ fitted
ro <- trial_diff(pat_trial, crit_romana, ev_anamorelin(84))
add("fitted", "ROMANA 1/2: anamorelin BW vs placebo, 12 wk (C1)", "+1.79 (2.06 / 1.52)", f2(ro[["BW"]]), inr(ro[["BW"]], 1.52, 2.06))
add("fitted", "ROMANA 1/2: anamorelin LBM vs placebo, 12 wk (C2)", "+1.55 (1.46 / 1.63)", f2(ro[["LBM"]]), inr(ro[["LBM"]], 1.46, 1.63))
add("fitted", "Ponsegromab 100 mg q4w BW vs placebo, 12 wk (C3)", "+1.22 (0.37-2.25)", f2(pw[1]), inr(pw[1], 0.37, 2.25))
es <- trial_diff(pat_trial, crit_cachexia, ev_espindolol(112), weeks = 16)
add("fitted", "ACT-ONE espindolol 10 mg bid BW vs placebo, 16 wk (C4; bound hit)", "+3.0 (2.4-3.6)", f2(es[["BW"]]), inr(es[["BW"]], 2.4, 3.6))

## ------------------------------------------------------------------ held-out
add("held-out", "ROMANA 1/2: handgrip vs placebo (co-primary, missed)", "+0.48 / -0.54", f2(ro[["GRIP"]]), inr(ro[["GRIP"]], -0.6, 0.6), "Temel 2016")
add("held-out", "ROMANA placebo arm: BW change, 12 wk", "+0.14 / -0.57", f2(ro[["pl_BW"]]), inr(ro[["pl_BW"]], -0.8, 0.3), "Temel 2016")
add("held-out", "ROMANA placebo arm: LBM change, 12 wk", "-0.47 / -0.98", f2(ro[["pl_LBM"]]), inr(ro[["pl_LBM"]], -1.2, -0.3), "Temel 2016")
add("held-out", "ROMANA placebo arm: handgrip change, 12 wk", "-1.58 / -0.95", f2(ro[["pl_GRIP"]]), inr(ro[["pl_GRIP"]], -2.0, -0.7), "Temel 2016")
add("held-out", "Ponsegromab 200 mg q4w BW vs placebo, 12 wk", "+1.92 (0.92-2.97)", f2(pw[2]), inr(pw[2], 0.92, 2.97), "Groarke 2024")
add("held-out", "Ponsegromab 400 mg q4w BW vs placebo, 12 wk", "+2.81 (1.55-4.08)", f2(pw[3]), inr(pw[3], 1.55, 4.08), "Groarke 2024")
p4 <- trial_mix(MIX_PONS, crit_pons, ev_pons_p2(400), v = c("FAACT", "INTK"))
add("held-out", "Ponsegromab 400 mg improves appetite (FAACT) vs placebo", "improved", sprintf("FAACT %+.1f", p4[["FAACT"]]), p4[["FAACT"]] > 0, "Groarke 2024")
p1 <- chg(o1, "BW", 84)
add("held-out", "Ponsegromab phase 1b 200 mg q3w: absolute BW change, 12 wk", "+4.63 (SE 1.98)", f2(p1), inr(p1, 4.63 - 2 * 1.98, 4.63 + 2 * 1.98), "Crawford 2024")
eno <- trial_diff(pat_trial, crit_dobs, ev_enobosarm(113), weeks = 17, day = 113)
add("held-out", "Enobosarm 3 mg: LBM vs placebo at day 113", "+1.0 vs +0.02 (diff ~1.0)", f2(eno[["LBM"]]), inr(eno[["LBM"]], 0.5, 1.5), "Dobs 2013")
add("held-out", "ACT-ONE: LBM up, fat neutral, grip better than placebo", "LBM>0, |fat|<1, grip>0",
    sprintf("LBM %s, fat %s, grip %s", f2(es[["LBM"]]), f2(es[["FATM"]]), f2(es[["GRIP"]])),
    es[["LBM"]] > 0 && abs(es[["FATM"]]) < 1 && es[["GRIP"]] > 0, "Stewart Coats 2016")
me <- trial_diff(pat_trial, crit_cachexia, ev_megestrol(84))
add("held-out", "Megestrol 800 mg/d: weight up, lean mass not up", "BW>0, LBM<=0",
    sprintf("BW %s, LBM %s", f2(me[["BW"]]), f2(me[["LBM"]])), me[["BW"]] > 0 && me[["LBM"]] <= 0, "Ruiz Garcia 2013")
ol <- trial_diff(pat_trial, crit_newdx, ev_olanzapine(84))
add("held-out", "Olanzapine 2.5 mg: BW vs placebo, 12 wk (from 60 % vs 9 % gaining >5 %)", ">= +3 kg (SD 2-3 kg assumed)",
    f2(ol[["BW"]]), ol[["BW"]] >= 3, "Sandhya 2023")
dx <- function(days) trial_diff(pat_trial, crit_cachexia, ev_dexamethasone(days), weeks = ceiling(days / 7), v = c("INTK", "LBM"), day = days)
d1 <- dx(7); d8 <- dx(56); d12 <- dx(84)
add("held-out", "Dexamethasone 4 mg: intake gain wanes (wk 8 < 1/3 of wk 1)", "transient (2-4 wk)",
    sprintf("%+.0f -> %+.0f kcal/d", d1[["INTK"]], d8[["INTK"]]), d1[["INTK"]] > 0 && d8[["INTK"]] < d1[["INTK"]] / 3, "Yennurajalingam 2013; Loprinzi 1999")
add("held-out", "Dexamethasone 4 mg: LBM below placebo at 12 wk (myopathy)", "< 0", f2(d12[["LBM"]]), d12[["LBM"]] < 0, "Loprinzi 1999")

res <- do.call(rbind, rows)
write.csv(res, "cacs_calibration.csv", row.names = FALSE)
cat("\nSummary by group:\n")
print(aggregate(pass ~ group, res, function(x) sprintf("%d/%d", sum(x), length(x))))
cat(sprintf("TOTAL %d/%d\n", sum(res$pass), nrow(res)))
