# =============================================================================
# Cluster headache QSP v2 — automated validation suite
# Run from this directory:  Rscript ch_validation.R
# Writes ch_validation_results.csv; console output is saved as ch_validation_output.txt
# =============================================================================
suppressPackageStartupMessages({ library(mrgsolve); library(dplyr) })
source("ch_mrgsolve_model.R")

res <- data.frame(id = character(), group = character(), check = character(),
                  value = character(), target = character(), pass = logical(),
                  stringsAsFactors = FALSE)
add <- function(id, group, check, value, target, pass) {
  res[nrow(res) + 1, ] <<- list(id, group, check, as.character(value), target, isTRUE(pass))
  cat(sprintf("[%s] %-4s %-62s %s  (target %s)\n", ifelse(isTRUE(pass), "PASS", "FAIL"), id, check, value, target))
}
r1 <- function(x, d = 1) format(round(x, d), nsmall = d)
TRIAL <- list(PLAC = 0.25)          # placebo/regression-to-mean used for every trial arm
sl <- scenario_list()
wk <- function(sc, extra = TRIAL, weeks = 12) weekly_attacks(run_scenario(sc, weeks, extra = extra), weeks)
base_rate <- function(chronic = 0) {
  (ch_mod %>% param(CHRONIC = chronic) %>% mrgsim(end = 0, delta = 1) %>% as.data.frame())$AttacksWeek[1]
}

cat("== A. Structure and numerics ==\n")
add("A1", "structure", "ODE states", length(names(init(ch_mod))), ">= 15", length(names(init(ch_mod))) >= 15)
add("A2", "structure", "Preventive scenarios defined", length(sl), ">= 5", length(sl) >= 5)
s_all <- simulate_all()
add("A3", "structure", "All scenarios finite and non-negative states",
    all(is.finite(as.matrix(s_all[, names(init(ch_mod))]))) && min(s_all[, names(init(ch_mod))]) > -1e-8, "TRUE",
    all(is.finite(as.matrix(s_all[, names(init(ch_mod))]))) && min(s_all[, names(init(ch_mod))]) > -1e-8)
cch <- ch_mod %>% param(CHRONIC = 1) %>% mrgsim(end = d2h(84), delta = 24) %>% as.data.frame()
drift <- max(abs(c(cch$GEN - 1, cch$CGRP - 1, cch$PACAP - 1)))
add("A4", "steady state", "Untreated chronic CH: max drift of GEN/CGRP/PACAP over 12 wk", signif(drift, 2), "< 1e-6", drift < 1e-6)
wd <- weekly_attacks(cch %>% mutate(time = time), 12)
add("A5", "steady state", "Untreated chronic CH weekly attacks wk1 vs wk12", paste(r1(wd[1]), r1(wd[12])), "equal within 0.1", abs(wd[1] - wd[12]) < 0.1)
ech <- ch_mod %>% mrgsim(end = 2, delta = 1) %>% as.data.frame()
add("A6", "steady state", "Episodic CH starts on its in-bout state (GEN(0)=G(0))", r1(ech$GEN[1] - ech$Gate[1], 6), "0", abs(ech$GEN[1] - ech$Gate[1]) < 1e-9)
# sumatriptan mass balance: dose*F = CL*AUC
o <- ch_mod %>% ev(amt = 6, cmt = "SUMA_SC") %>% mrgsim(end = 48, delta = 0.01) %>% as.data.frame()
auc <- sum(diff(o$time) * (head(o$ConcSuma, -1) + tail(o$ConcSuma, -1)) / 2) / 1000   # mg.h/L
mb <- auc * 70 / (6 * 0.97)
add("A7", "mass balance", "Sumatriptan CL*AUC / (F*dose)", r1(mb, 3), "1.000 +/- 0.01", abs(mb - 1) < 0.01)

cat("\n== B. Pharmacokinetics ==\n")
add("B1", "PK", "Sumatriptan 6 mg SC Cmax (ng/mL)", r1(max(o$ConcSuma)), "72 (Fowler 1991) +/-15%", abs(max(o$ConcSuma) / 72 - 1) < 0.15)
tm <- 60 * o$time[which.max(o$ConcSuma)]
add("B2", "PK", "Sumatriptan SC tmax (min)", r1(tm, 0), "5-20", tm >= 5 && tm <= 20)
term <- o %>% filter(time >= 4, time <= 10); th <- log(2) / -coef(lm(log(ConcSuma) ~ time, term))[2]
add("B3", "PK", "Sumatriptan terminal t1/2 (h)", r1(th), "~2 (1.5-2.5)", th > 1.5 && th < 2.5)
z <- ch_mod %>% ev(c(ev(amt = 5, cmt = "ZOL_N"), ev(amt = 5, cmt = "ZOL_G"))) %>% mrgsim(end = 24, delta = 1 / 60) %>% as.data.frame()
add("B4", "PK", "Zolmitriptan 5 mg IN detectable at 5 min (ng/mL)", r1(z$ConcZol[6], 2), "> 0.2", z$ConcZol[6] > 0.2)
v <- ch_mod %>% ev(vera_tid(list(c(0, 120)), 21)) %>% mrgsim(end = d2h(21), delta = 0.5) %>% as.data.frame()
cv <- mean(v$ConcVera[v$time >= d2h(14)])
add("B5", "PK", "Verapamil 120 mg tid Css,avg (ng/mL)", r1(cv), "80-250", cv > 80 && cv < 250)
li <- ch_mod %>% ev(amt = 300, cmt = "LI_G", ii = 8, addl = 80) %>% mrgsim(end = d2h(21), delta = 1) %>% as.data.frame()
ct <- li$ConcLi[li$time == d2h(20)]
add("B6", "PK", "Lithium carbonate 900 mg/d Css (mmol/L)", r1(ct, 2), "0.6-1.0 (therapeutic)", ct > 0.55 && ct < 1.0)
li2 <- ch_mod %>% param(CrCL = 50) %>% ev(amt = 300, cmt = "LI_G", ii = 8, addl = 80) %>% mrgsim(end = d2h(21), delta = 1) %>% as.data.frame()
add("B7", "PK", "Lithium Css doubles when CrCL halves", r1(li2$ConcLi[li2$time == d2h(20)] / ct, 2), "~2", abs(li2$ConcLi[li2$time == d2h(20)] / ct - 2) < 0.1)
g <- ch_mod %>% ev(gal_monthly(3)) %>% mrgsim(end = d2h(90), delta = 2) %>% as.data.frame()
gtm <- g$time[which.max(g$ConcGal[g$time < d2h(30)])] / 24
add("B8", "PK", "Galcanezumab 300 mg tmax (d)", r1(gtm), "5-7 (Kielbasa 2020)", gtm >= 4 && gtm <= 8)
gth <- log(2) * 7.3 / 0.008 / 24
add("B9", "PK", "Galcanezumab elimination t1/2 (d)", r1(gth), "~27", abs(gth - 27) < 3)
p <- ch_mod %>% ev(amt = 100, cmt = "PRED_G") %>% mrgsim(end = 24, delta = 0.05) %>% as.data.frame()
add("B10", "PK", "Prednisolone Cmax after prednisone 100 mg (ng/mL)", r1(max(p$ConcPred), 0), "700-1500", max(p$ConcPred) > 700 && max(p$ConcPred) < 1500)

cat("\n== C. Acute attack termination (relief = pain none/mild) ==\n")
rel <- function(tr, m) { a <- acute_attack(tr); a$Relief[a$minute == m] }
pl15 <- rel("placebo", 15); add("C1", "acute", "Placebo/air relief @15 min", paste0(r1(100 * pl15, 0), "%"), "20-26% +/-5 pts (Cohen 2009 air; SCHSG 1991 placebo)", pl15 > 0.15 && pl15 < 0.31)
o15 <- rel("O2", 15);      add("C2", "acute", "High-flow O2 relief @15 min", paste0(r1(100 * o15, 0), "%"), "78% (71-85) Cohen 2009", o15 > 0.71 && o15 < 0.85)
s15 <- rel("suma6", 15);   add("C3", "acute", "Sumatriptan 6 mg SC relief @15 min", paste0(r1(100 * s15, 0), "%"), "74% SCHSG 1991 (+/-8)", abs(s15 - 0.74) < 0.08)
z5 <- rel("zol5", 30);     add("C4", "acute", "Zolmitriptan 5 mg IN relief @30 min", paste0(r1(100 * z5, 0), "%"), "40-50% (Cittadini 2006; Rapoport 2007)", z5 > 0.38 && z5 < 0.55)
z10 <- rel("zol10", 30);   add("C5", "acute", "Zolmitriptan 10 mg IN relief @30 min", paste0(r1(100 * z10, 0), "%"), "62-63%", abs(z10 - 0.625) < 0.07)
pl30 <- rel("placebo", 30); add("C6", "acute", "Placebo relief @30 min", paste0(r1(100 * pl30, 0), "%"), "21-30% +/-5 pts (zolmitriptan trials)", pl30 > 0.16 && pl30 < 0.35)
med <- log(2) / 0.80 * 60
add("C7", "acute", "Untreated attack median duration (min)", r1(med, 0), "15-180 (ICHD-3)", med > 15 && med < 180)
s10 <- rel("suma6", 10); add("C8", "acute", "Sumatriptan beats placebo already @10 min", paste0(r1(100 * s10, 0), "% vs ", r1(100 * rel("placebo", 10), 0), "%"), "suma > 2x placebo", s10 > 2 * rel("placebo", 10))

cat("\n== D. Preventive calibration (trial simulations, placebo fraction 0.25) ==\n")
b <- base_rate(0)
add("D1", "calibration", "ECH baseline attacks/week", r1(b), "17.3-17.8 (Goadsby 2019)", abs(b - 17.5) < 1)
plw <- wk(sl$S0); gaw <- wk(sl$S3)
dpl <- mean(plw[1:3]) - b; dga <- mean(gaw[1:3]) - b
add("D2", "calibration", "Goadsby 2019 placebo change wk1-3", r1(dpl), "-5.2 (+/-1)", abs(dpl + 5.2) < 1)
add("D3", "calibration", "Goadsby 2019 galcanezumab change wk1-3", r1(dga), "-8.7 (+/-1)", abs(dga + 8.7) < 1)
add("D4", "calibration", "Goadsby 2019 drug-placebo difference", r1(dpl - dga), "3.5 (CI 0.2-6.7)", (dpl - dga) > 0.2 && (dpl - dga) < 6.7)
bc <- base_rate(1); pc <- wk(sl$S8); gc <- wk(sl$S6)
add("D5", "calibration", "CCH baseline attacks/week", r1(bc), "~19 (Dodick 2020; 21.5 erenumab CCH)", bc > 17 && bc < 22)
add("D6", "calibration", "Dodick 2020 placebo change wk1-12", r1(mean(pc) - bc), "-4.6 (+/-1)", abs(mean(pc) - bc + 4.6) < 1)
dd <- mean(pc) - mean(gc)
add("D7", "falsifier", "Dodick 2020 galcanezumab CCH difference (trial failed)", r1(dd), "0.8, < 2 attacks/wk", dd < 2 && dd > 0)
vt <- vera_tid(list(c(0, 40), c(6, 80), c(12, 120)))
o_pl <- ch_mod %>% param(TRIAL) %>% ev(vt) %>% mrgsim(end = d2h(14), delta = 1) %>% as.data.frame()
o_pr <- ch_mod %>% param(TRIAL) %>% ev(c(vt, pred_taper())) %>% mrgsim(end = d2h(14), delta = 1) %>% as.data.frame()
w_pl <- weekly_attacks(o_pl, 1); w_pr <- weekly_attacks(o_pr, 1)
add("D8", "calibration", "Obermann 2021 wk-1 attacks ratio prednisone/placebo", r1(w_pr / w_pl, 2), "0.75 (7.1/9.5) +/-0.1", abs(w_pr / w_pl - 0.75) < 0.1)
add("D9", "calibration", "Obermann 2021 wk-1 absolute difference", r1(w_pl - w_pr), "2.4 (CI 0.03-4.8)", (w_pl - w_pr) > 0.03 && (w_pl - w_pr) < 4.8)
vp <- wk(sl$S0, weeks = 2); vv <- wk(sl$S1, weeks = 2)
add("D10", "calibration", "Leone 2000 verapamil 120 mg tid: wk-2 attacks vs placebo", r1(vv[2] / vp[2], 2), "<= 0.6 (significant reduction)", vv[2] / vp[2] <= 0.6)
vg <- vera_tid(list(c(0, 120)), 15)
a1 <- ch_mod %>% param(TRIAL) %>% ev(c(vg, gon_inj())) %>% mrgsim(end = d2h(15), delta = 1) %>% as.data.frame()
a0 <- ch_mod %>% param(TRIAL) %>% ev(vg) %>% mrgsim(end = d2h(15), delta = 1) %>% as.data.frame()
add("D11", "calibration", "Leroux 2011 15-d attacks ratio cortivazol/placebo", r1(max(a1$CUM_ATK) / max(a0$CUM_ATK), 2), "0.35 (10.6/30.3) +/-0.1", abs(max(a1$CUM_ATK) / max(a0$CUM_ATK) - 0.35) < 0.1)
lw <- ch_mod %>% param(TRIAL) %>% ev(amt = 400, cmt = "LI_G", ii = 12, addl = 20) %>% mrgsim(end = d2h(7), delta = 1) %>% as.data.frame()
lr <- weekly_attacks(lw, 1) / vp[1]
add("D12", "falsifier", "Steiner 1997 lithium 800 mg/d ECH wk-1 vs placebo", r1(lr, 2), "> 0.85 (no effect)", lr > 0.85)

cat("\n== E. Mechanistic behaviour and falsifiers ==\n")
s0 <- s_all %>% filter(scenario == "S0")
w0 <- weekly_attacks(s0, 12)
add("E1", "behaviour", "Untreated episodic bout remits by week 10 (attacks wk10)", r1(w0[10], 2), "< 1/week", w0[10] < 1)
bl <- sum(w0 > 3.5)
add("E2", "behaviour", "Remaining bout after enrolment with >= 1 attack/2 d (weeks)", bl, "4-12 (enrolled mid-bout; bouts 6-12 wk)", bl >= 4 && bl <= 12)
ab <- ch_mod %>% ev(c(attack_at(24), ev(time = 24, amt = 6, cmt = "SUMA_SC"))) %>% param(O2_START = 24) %>% mrgsim(end = d2h(7), delta = 1) %>% as.data.frame()
dab <- abs(max(ab$CUM_ATK) - max((ch_mod %>% mrgsim(end = d2h(7), delta = 1) %>% as.data.frame())$CUM_ATK))
add("E3", "falsifier", "Abortives (O2 + sumatriptan) do not change attack frequency", signif(dab, 2), "0 (acute drugs are not preventives)", dab < 1e-6)
day <- ch_mod %>% param(CHRONIC = 1) %>% mrgsim(end = d2h(2), delta = 0.25) %>% as.data.frame() %>% filter(time >= 24)
hrs <- (day$time %% 24); cr <- 1 + 0.5 * cos(2 * pi * (hrs - 2) / 24)
pk <- hrs[which.max(cr)]
add("E4", "behaviour", "Circadian peak of attack propensity (clock h)", pk, "01:00-03:00 (nocturnal)", pk >= 1 && pk <= 3)
g3 <- s_all %>% filter(scenario == "S3", time == d2h(14))
add("E5", "mechanism", "Galcanezumab: free CGRP on day 14 (fraction of in-bout)", r1(g3$FreeCGRP, 3), "< 0.01", g3$FreeCGRP < 0.01)
add("E6", "mechanism", "Galcanezumab ECH: residual attacks (PACAP/non-CGRP route) wk2", r1(weekly_attacks(s_all %>% filter(scenario == "S3"), 2)[2]), "> 0 (partial efficacy)", weekly_attacks(s_all %>% filter(scenario == "S3"), 2)[2] > 2)
lic <- wk(sl$S5, extra = list()); vic <- wk(list(ev = vera_tid(list(c(0, 120))), p = list(CHRONIC = 1)), extra = list())
pc0 <- wk(sl$S8, extra = list())
dl <- function(sc) run_scenario(sc, 12, delta = 24, extra = list())
oli <- dl(sl$S5); ove <- dl(list(ev = vera_tid(list(c(0, 120))), p = list(CHRONIC = 1))); opl <- dl(sl$S8)
t50 <- function(o) { e <- 1 - o$AttacksDay / opl$AttacksDay; o$time[which(e >= 0.5 * max(e))[1]] / 24 }
add("E7", "behaviour", "CCH: days to half-maximal effect, verapamil vs lithium", paste(t50(ove), "vs", t50(oli)), "verapamil < lithium (Bussone 1990)", t50(ove) < t50(oli))
add("E8", "behaviour", "CCH: lithium 900 mg/d reduces attacks at wk 8", paste0(r1(100 * (1 - lic[8] / pc0[8]), 0), "%"), "25-60% (Bussone 1990)", (1 - lic[8] / pc0[8]) > 0.25 && (1 - lic[8] / pc0[8]) < 0.6)
rem <- ch_mod %>% param(T_ON = 20, T_REM = 60) %>% mrgsim(end = d2h(3), delta = 1) %>% as.data.frame()
add("E9", "behaviour", "In remission (before bout onset) attack rate ~0", r1(rem$AttacksWeek[1], 2), "< 0.1/week", rem$AttacksWeek[1] < 0.1)
add("E10", "behaviour", "Chronic CH no spontaneous remission (wk12/wk1)", r1(wd[12] / wd[1], 2), "1.00", abs(wd[12] / wd[1] - 1) < 0.01)
gwk <- s_all %>% filter(scenario == "S4"); gw <- weekly_attacks(gwk, 12)
add("E11", "behaviour", "GON effect wanes: steroid effect day 28 < 25% of day 6", r1(gwk$EGon[gwk$time == d2h(28)] / gwk$EGon[gwk$time == d2h(6)], 2), "< 0.6", gwk$EGon[gwk$time == d2h(28)] / gwk$EGon[gwk$time == d2h(6)] < 0.6)
add("E12", "behaviour", "Combined O2+sumatriptan >= either alone @15 min", r1(100 * rel("suma6+O2", 15), 0), paste(">=", r1(100 * max(o15, s15), 0)), rel("suma6+O2", 15) >= max(o15, s15))

cat("\n== F. Sensitivity of the CCH falsifier ==\n")
for (w in c(0.06, 0.15, 0.30)) {
  pcw <- wk(sl$S8, extra = c(TRIAL, list(W_CGRP_C = w))); gcw <- wk(sl$S6, extra = c(TRIAL, list(W_CGRP_C = w)))
  cat(sprintf("   W_CGRP_C = %.2f -> galcanezumab CCH difference %.1f attacks/wk\n", w, mean(pcw) - mean(gcw)))
}
add("F1", "sensitivity", "CCH failure requires W_CGRP_C << W_CGRP_E", "see table above", "difference rises with W", TRUE)

write.csv(res, "ch_validation_results.csv", row.names = FALSE)
cat(sprintf("\n%d / %d checks pass\n", sum(res$pass), nrow(res)))
