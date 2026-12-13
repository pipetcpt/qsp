## =============================================================================
## Carcinoid syndrome QSP v2 — validation checks
## Run from carcinoid-syndrome/:  Rscript carcsyn_validation.R > carcsyn_validation_output.txt
## Uses the fitted values hard-coded in the model and the per-trial growth
## medians in carcsyn_fit.csv. Every virtual trial here uses a different seed
## from the fit (unseen patients). Writes carcsyn_calibration.csv (Shiny tab 10).
## =============================================================================
source("carcsyn_trials.R")
fitv <- read.csv("carcsyn_fit.csv"); gm <- setNames(fitv$value, fitv$name)
p <- as.list(param(mod))
rows <- list()
chk <- function(group, name, target, model, pass, src = "") {
  rows[[length(rows) + 1]] <<- data.frame(group = group, check = name, target = target, model = model,
                                           verdict = ifelse(pass, "PASS", "MISS"), source = src)
  cat(sprintf("[%s] %-4s %-62s target %-22s model %s\n", ifelse(pass, "PASS", "MISS"), group, name, target, model))
}
f1 <- function(x) sprintf("%.1f", x); f2 <- function(x) sprintf("%.2f", x); pc <- function(x) sprintf("%.0f %%", 100*x)
SEED <- 1000

## ---- structural ---------------------------------------------------------------
cat("== Structural ==\n")
chk("S", "compiles; number of ODE states", "34", length(init(mod)), length(init(mod)) == 34)
st <- setdiff(names(init(mod)), c("VALVE", "NTPRO"))
o <- run_scenario(ev_none(), 730, params = list(G = 0))
dr <- max(sapply(st, function(s) max(abs(o[[s]] - o[[s]][1]))/max(1e-9, abs(o[[s]][1]))))
chk("S", "tumour present, G = 0: fast states stationary 730 d", "rel drift < 1e-6", signif(dr, 2), dr < 1e-6)
h <- run_scenario(ev_none(), 730, params = list(G = 0, TUM0 = 0))
## VALVE (irreversible fibrosis, driven by any 5-HT) and NTPRO (slaved to VALVE) are checked separately
drh <- max(sapply(setdiff(names(init(mod)), c("VALVE", "NTPRO")), function(s) max(abs(h[[s]] - h[[s]][1]))/max(1e-9, abs(h[[s]][1]))))
chk("S", "healthy subject (no tumour) stationary, 730 d", "rel drift < 1e-6", signif(drh, 2), drh < 1e-6)
chk("S", "healthy subject: valve fibrosis after 10 years", "< 0.001", signif(tail(run_scenario(ev_none(), 3650, 240, list(TUM0 = 0))$VALVE, 1), 2),
    tail(run_scenario(ev_none(), 3650, 240, list(TUM0 = 0))$VALVE, 1) < 0.001)
chk("S", "healthy urinary 5-HIAA", "2-9 mg/24 h", f1(h$U5HIAA[1]), h$U5HIAA[1] > 2 & h$U5HIAA[1] < 9)
chk("S", "healthy whole-blood 5-HT", "100-280 ng/mL", f1(h$WB5HT[1]), h$WB5HT[1] > 100 & h$WB5HT[1] < 280)
chk("S", "healthy plasma 5-HIAA", "< 123 nmol/L", f1(h$P5HIAA[1]), h$P5HIAA[1] < 123)
## stress: extreme patient, every intervention
ex <- run_scenario(oct_lar_ev(730) + tel_ev(730, mg = 500) + prrt_ev() + hae_ev(24*30) + trigger_ev(24*60) + eve_ev(730),
                   730, delta = 2, params = list(TUM0 = 2000, KS = 0.36, G = 2e-4, VALVE0 = 0.5, RF = 0.2))
neg <- min(as.matrix(ex[, names(init(mod))]))
chk("S", "no negative state under combined stress regimen", ">= -1e-9", signif(neg, 2), neg >= -1e-9)
chk("S", "platelet 5-HT never exceeds storage ceiling", paste("<=", p$PMAX), f2(max(ex$SER_PLT)), max(ex$SER_PLT) <= p$PMAX + 1e-9)
## 5-HT mass balance over 1 year of octreotide + telotristat + PRRT
mb <- mrgsim(param(mod, G = 3e-5), events = oct_lar_ev(365) + tel_ev(365) + prrt_ev(), end = 8760, delta = 1, maxsteps = 1e6) %>% as.data.frame()
## integrate synthesis by finite differences of pools + excretion
pools <- with(mb, SER_T + SER_P + SER_PLT + HIAA)
excr  <- cumsum(p$CLR*p$RF*mb$HIAA/p$VH)*1
synth_est <- (pools - pools[1]) + excr
## direct synthesis from the trp balance: ITRP - KKYN*TRP*VT - dTRP*VT
trp_syn <- p$ITRP - p$KKYN*mb$TRP*p$VT - c(0, diff(mb$TRP))*p$VT
mberr <- abs(tail(synth_est, 1) - sum(trp_syn[-1]))/tail(excr, 1)
chk("S", "5-HT mass balance (synthesis = pools + excretion), 1 y", "< 1 %", sprintf("%.2f %%", 100*mberr), mberr < 0.01)
fa <- pfs_trial("eve", n = 60, seed = SEED + 20, gmed = gm[["gmed_RADIANT4"]], months = 18)
fu <- pfs_trial("eve", n = 60, seed = SEED + 20, gmed = gm[["gmed_RADIANT4"]], months = 18, fast = FALSE)
chk("S", "time-averaged oral-drug shortcut vs full daily dosing (median PFS)", "within 0.3 mo",
    sprintf("%.2f vs %.2f", fa$median, fu$median), abs(fa$median - fu$median) < 0.3)
sc <- tryCatch(run_scenarios(), error = function(e) NULL)
chk("S", "all 12 scenarios run", "12", if (is.null(sc)) 0 else length(unique(sc$scenario)), !is.null(sc) && length(unique(sc$scenario)) == 12)

## ---- PK ---------------------------------------------------------------------------
cat("== Pharmacokinetics ==\n")
pk <- function(e, v, days, win) { o <- run_scenario(e, days, delta = 0.1, params = list(G = 0)); w <- o[o$time >= days*24 - win, ]; list(o = o, w = w, v = v) }
a <- pk(ev(amt = 0.1, cmt = "OCT_SC"), "C_OCT", 1, 24)
chk("P", "octreotide 100 ug s.c. Cmax / Tmax", "5.2 ng/mL / 0.4 h", sprintf("%.1f / %.1f h", max(a$o$C_OCT), a$o$time[which.max(a$o$C_OCT)]),
    abs(max(a$o$C_OCT) - 5.2) < 1.3 & a$o$time[which.max(a$o$C_OCT)] <= 1, "label")
a <- pk(oct_lar_ev(336), "C_OCT", 336, 672)
chk("P", "octreotide LAR 30 mg steady-state trough", "~2.2 ng/mL", f2(min(a$w$C_OCT)), abs(min(a$w$C_OCT) - 2.2) < 0.7, "Woltering 2008")
a <- pk(lan_ev(336), "C_LAN", 336, 672)
chk("P", "lanreotide autogel 120 mg steady-state Cmin", "3.6 ng/mL", f2(min(a$w$C_LAN)), abs(min(a$w$C_LAN) - 3.575) < 0.9, "Cendros 2005")
a <- pk(pas_ev(84), "C_PAS", 84, 24)
chk("P", "pasireotide LAR 60 mg day-84 trough", "19.7 ng/mL", f1(min(a$w$C_PAS)), abs(min(a$w$C_PAS) - 19.7) < 5, "Wolin 2013")
a <- pk(ev(amt = 10, cmt = "EVE_GUT"), "C_EVE", 10, 200)
ow <- a$o[a$o$time > 48 & a$o$time < 200, ]; th <- log(2)/coef(lm(log(C_EVE) ~ time, ow))[2]*-1
chk("P", "everolimus terminal half-life", "30 h (26-38)", f1(th), th > 26 & th < 38, "O'Donnell 2008")
a <- pk(cab_ev(28), "C_CAB", 28, 24)
chk("P", "cabozantinib 60 mg steady-state trough", "~1000-1300 ng/mL (label)", f1(min(a$w$C_CAB)), min(a$w$C_CAB) > 900 & min(a$w$C_CAB) < 1400, "label")
a <- pk(ev(amt = 500, cmt = "TE_GUT"), "C_TEL", 3, 72)
chk("P", "telotristat AUC after 500 mg (assumed source)", "2320 ng.h/mL", f1(sum(a$o$C_TEL)*0.1), abs(sum(a$o$C_TEL)*0.1 - 2320) < 200, "US label, not PubMed")
a <- pk(prrt_ev(1), "DOSERATE", 60, 24)
chk("P", "177Lu tumour dose per 7.4 GBq cycle", "18.5 Gy (2.5 Gy/GBq)", f1(sum(a$o$DOSERATE)*0.1), abs(sum(a$o$DOSERATE)*0.1 - 18.5) < 1, "assumed")

## ---- fitted targets on unseen seeds ----------------------------------------------------
cat("== Fitted targets, re-run on unseen patients ==\n")
kv <- kvols_trial(n = 400, seed = SEED + 1)
chk("F", "C1 Kvols: >=50 % u5-HIAA fall on octreotide s.c.", "72 %", pc(kv$resp50), abs(kv$resp50 - 0.72) < 0.08, "Kvols 1986")
tl <- telestar_trial(n = 1200, seed = SEED + 2)
chk("F", "C2 TELECAST: u5-HIAA vs placebo, 250 mg (HL)", "-54 %", sprintf("%.0f %%", tl$u5_hl_250), abs(tl$u5_hl_250 + 54) < 10, "Pavel 2018")
chk("F", "C3a TELESTAR: placebo BM change wk 12", "-0.9 /day", f2(tl$arms$placebo$dBM), abs(tl$arms$placebo$dBM + 0.9) < 0.2, "Kulke 2017")
chk("F", "C3b TELESTAR: 250 mg BM change wk 12", "-1.7 /day", f2(tl$arms$t250$dBM), abs(tl$arms$t250$dBM + 1.7) < 0.2, "Kulke 2017")
pr0 <- pfs_trial("none", seed = SEED + 3, gmed = gm[["gmed_PROMID"]]); pr1 <- pfs_trial("oct30", seed = SEED + 3, gmed = gm[["gmed_PROMID"]])
chk("F", "C4 PROMID median TTP placebo / octreotide LAR", "6.0 / 14.3 mo", sprintf("%s / %s", f1(pr0$median), f1(pr1$median)),
    abs(pr0$median - 6) < 1.5 & abs(pr1$median - 14.3) < 2.5, "Rinke 2009")
n1c <- pfs_trial("oct60", seed = SEED + 4, gmed = gm[["gmed_NETTER1"]]); n1p <- pfs_trial("oct30_prrt", seed = SEED + 4, gmed = gm[["gmed_NETTER1"]])
chk("F", "C5 NETTER-1: control PFS20 / PRRT ORR", "10.8 % / 18 %", sprintf("%s / %s", pc(n1c$landmark[["PFS20"]]), pc(n1p$orr)),
    abs(n1c$landmark[["PFS20"]] - 0.108) < 0.06 & abs(n1p$orr - 0.18) < 0.06, "Strosberg 2017")
r40 <- pfs_trial("none", seed = SEED + 5, gmed = gm[["gmed_RADIANT4"]]); r4e <- pfs_trial("eve", seed = SEED + 5, gmed = gm[["gmed_RADIANT4"]])
chk("F", "C6 RADIANT-4 median PFS placebo / everolimus", "3.9 / 11.0 mo", sprintf("%s / %s", f1(r40$median), f1(r4e$median)),
    abs(r40$median - 3.9) < 1 & abs(r4e$median - 11) < 2, "Yao 2016")
cbc <- pfs_trial("cab", seed = SEED + 6, gmed = gm[["gmed_CABINET"]])
chk("F", "C7 CABINET epNET median PFS cabozantinib", "8.4 mo", f1(cbc$median), abs(cbc$median - 8.4) < 1.5, "Chan 2025")
cd <- chd_cohort(n = 600, seed = SEED + 7)
chk("F", "C9 CHD prevalence at diagnosis", "19.5 %", pc(cd$prev), abs(cd$prev - 0.195) < 0.06, "Bhattacharyya 2008")

## ---- held-out --------------------------------------------------------------------------
cat("== Held-out checks (not used in fitting) ==\n")
chk("H", "Kvols: symptom relief on octreotide s.c.", "88 % (22/25)", pc(kv$sympt), abs(kv$sympt - 0.88) < 0.12, "Kvols 1986")
chk("H", "TELESTAR: 500 mg BM change wk 12", "-2.1 /day", f2(tl$arms$t500$dBM), abs(tl$arms$t500$dBM + 2.1) < 0.3, "Kulke 2017")
chk("H", "TELESTAR durable response placebo / 250 / 500", "20 / 44 / 42 %",
    paste(round(100*c(tl$arms$placebo$durable, tl$arms$t250$durable, tl$arms$t500$durable)), collapse = " / "),
    abs(tl$arms$placebo$durable - 0.20) < 0.1 & abs(tl$arms$t250$durable - 0.44) < 0.1 & abs(tl$arms$t500$durable - 0.42) < 0.1, "Kulke 2017")
chk("H", "TELECAST: u5-HIAA vs placebo, 500 mg (HL)", "-89.7 % (CI -113 to -64)", sprintf("%.0f %%", tl$u5_hl_500), tl$u5_hl_500 < -64 & tl$u5_hl_500 > -113, "Pavel 2018")
chk("H", "PROMID stable at 6 months, octreotide / placebo", "66.7 / 37.2 %",
    sprintf("%s / %s", pc(pr1$landmark[["PFS6"]]), pc(pr0$landmark[["PFS6"]])),
    abs(pr1$landmark[["PFS6"]] - 0.667) < 0.1 & abs(pr0$landmark[["PFS6"]] - 0.372) < 0.1, "Rinke 2009")
cl0 <- pfs_trial("none", seed = SEED + 8, gmed = gm[["gmed_CLARINET"]], months = 30)
cl1 <- pfs_trial("lan120", seed = SEED + 8, gmed = gm[["gmed_CLARINET"]], months = 30)
chk("H", "CLARINET 24-month PFS lanreotide / placebo", "65.1 / 33.0 %",
    sprintf("%s / %s", pc(cl1$landmark[["PFS24"]]), pc(cl0$landmark[["PFS24"]])),
    abs(cl1$landmark[["PFS24"]] - 0.651) < 0.1 & abs(cl0$landmark[["PFS24"]] - 0.33) < 0.1, "Caplin 2014")
r2c <- pfs_trial("oct30", seed = SEED + 9, gmed = gm[["gmed_RADIANT2"]]); r2e <- pfs_trial("oct30_eve", seed = SEED + 9, gmed = gm[["gmed_RADIANT2"]])
chk("H", "RADIANT-2 median PFS octreotide / + everolimus", "11.3 / 16.4 mo", sprintf("%s / %s", f1(r2c$median), f1(r2e$median)),
    abs(r2e$median - 16.4) < 2.5, "Pavel 2011")
chk("H", "NETTER-1 PFS at 20 months, PRRT arm", "65.2 %", pc(n1p$landmark[["PFS20"]]), abs(n1p$landmark[["PFS20"]] - 0.652) < 0.1, "Strosberg 2017")
n2c <- pfs_trial("oct60", seed = SEED + 10, gmed = gm[["gmed_NETTER2"]], months = 42)
n2p <- pfs_trial("oct30_prrt", seed = SEED + 10, gmed = gm[["gmed_NETTER2"]], months = 42)
chk("H", "NETTER-2 median PFS control / PRRT", "8.5 / 22.8 mo", sprintf("%s / %s", f1(n2c$median), f1(n2p$median)),
    abs(n2p$median - 22.8) < 4, "Singh 2024")
g40 <- uniroot(function(g) pfs_trial("oct40", seed = SEED + 11, n = 300, gmed = exp(g))$median - 6.8, log(c(1e-5, 2e-3)), tol = 0.01)$root
w0 <- pfs_trial("oct40", seed = SEED + 12, gmed = exp(g40)); w1 <- pfs_trial("pas60", seed = SEED + 12, gmed = exp(g40))
chk("H", "Wolin 2015 median PFS octreotide 40 / pasireotide 60", "6.8 / 11.8 mo", sprintf("%s / %s", f1(w0$median), f1(w1$median)),
    abs(w1$median - 11.8) < 2.5, "Wolin 2015")
chk("H", "CHD: median u5-HIAA with / without CHD", "270 / 131 mg/24 h (ratio 2.1)",
    sprintf("%.0f / %.0f (ratio %.1f)", cd$u5_chd, cd$u5_no, cd$u5_chd/cd$u5_no), abs(cd$u5_chd/cd$u5_no - 2.06) < 0.6, "Pellikka 1993")
chk("H", "CHD: NT-proBNP 260 pg/mL sensitivity / specificity", "0.92 / 0.91", sprintf("%s / %s", f2(cd$sens), f2(cd$spec)),
    cd$sens > 0.8 & cd$spec > 0.8, "Bhattacharyya 2008")
chk("H", "CHD: median NT-proBNP with / without CHD", "1149 / 101 pg/mL", sprintf("%.0f / %.0f", cd$nt_chd, cd$nt_no),
    cd$nt_chd > 575 & cd$nt_chd < 2300 & cd$nt_no < 200, "Bhattacharyya 2008")
mo <- moller_cohort(n = 400, seed = SEED + 13)
chk("H", "Moller: peak u5-HIAA progressors / non-progressors", "265 / 189 mg/24 h (ratio 1.4)",
    sprintf("%.0f / %.0f (ratio %.1f)", mo$peak_prog, mo$peak_non, mo$peak_prog/mo$peak_non), abs(mo$peak_prog/mo$peak_non - 1.40) < 0.4, "Moller 2003")
chk("H", "Moller: share with CHD progression on SSA", "35 %", pc(mo$frac_prog), abs(mo$frac_prog - 0.35) < 0.12, "Moller 2003")
## crisis prophylaxis: Condron 2016 found continuous octreotide did not prevent crisis (30 %)
c0 <- run_scenario(trigger_ev(48), 4, delta = 0.05); c1 <- run_scenario(trigger_ev(48) + oct_iv_ev(47), 4, delta = 0.05)
red <- 1 - (max(c1$P5HT) - c1$P5HT[1])/(max(c0$P5HT) - c0$P5HT[1])
chk("H", "crisis: octreotide 500 ug i.v. blunting of trigger 5-HT surge", "no protection (Condron 2016)", sprintf("%.0f %% smaller surge", 100*red), red < 0.3, "Condron 2016")

res <- do.call(rbind, rows)
write.csv(res, "carcsyn_calibration.csv", row.names = FALSE)
cat("\nSummary by group:\n"); print(table(res$group, res$verdict))
cat(sprintf("TOTAL %d/%d checks pass\n", sum(res$verdict == "PASS"), nrow(res)))
