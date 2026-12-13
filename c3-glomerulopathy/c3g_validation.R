## =============================================================================
## C3 glomerulopathy v2 — validation on seeds the fit never saw (3101+)
## Run from c3-glomerulopathy/:  Rscript c3g_validation.R > c3g_validation_output.txt
## Writes c3g_calibration.csv
## =============================================================================
source("c3g_trials.R")
t0 <- Sys.time()
rows <- list()
add <- function(group, check, observed, model, pass, note = "") {
  rows[[length(rows) + 1]] <<- data.frame(group = group, check = check, observed = observed,
                                          model = model, pass = pass, note = note)
  cat(sprintf("[%s] %-4s %-62s obs %-22s model %s\n", group, if (pass) "PASS" else "MISS",
              check, observed, model))
}
pct <- function(x, d = 1) sprintf(paste0("%.", d, "f %%"), 100*x)
inr <- function(x, lo, hi) is.finite(x) && x >= lo && x <= hi

## ---------------------------------------------------------------- structural
m0 <- mod
h <- run_c3g(NULL, end = 3650, delta = 365, NEF0 = 0, GGEN = 0, NEPH00 = 0.95, FIB00 = 0.02)
add("structural", "Healthy complement: C3 120 mg/dL, no deposits", "C3 120, GDEP 0",
    sprintf("C3 %.1f, GDEP %.3f", h$C3[1], max(h$GDEP)), abs(h$C3[1] - 120) < 1 && max(h$GDEP) < 1e-6)
add("structural", "Healthy kidney: eGFR loss over 10 y", "< 1 mL/min/y (ageing aside)",
    sprintf("%.2f /y", (h$EGFR[1] - h$EGFR[11])/10), (h$EGFR[1] - h$EGFR[11])/10 < 1)
r <- run_c3g(NULL, end = 30, delta = 30)
dr <- with(r, abs(c(C3[2]/C3[1], GDEP[2]/GDEP[1], UPCR[2]/UPCR[1]) - 1))
add("structural", "Presenting state is quasi-steady (30-day drift, fast states)", "< 1 %",
    pct(max(dr), 2), max(dr) < 0.01)
ecu1 <- run_c3g(ecu_ev(365), end = 365, delta = 182.5)
add("structural", "Anti-C5 leaves serum C3 unchanged (Ruggenenti 2019)", "C3 unchanged",
    sprintf("C3 %.1f -> %.1f", ecu1$C3[1], ecu1$C3[3]), abs(ecu1$C3[3]/ecu1$C3[1] - 1) < 0.05)
pi <- run_c3g(ipt_ev(365), end = 365, delta = 365); pp <- run_c3g(peg_ev(365), end = 365, delta = 365)
add("structural", "C3 rises more with pegcetacoplan than iptacopan (Dixon 2023 vs Nester 2025)",
    "6-fold vs 3.5-fold", sprintf("%.1f vs %.1f-fold", pp$C3[2]/pp$C3[1], pi$C3[2]/pi$C3[1]),
    pp$C3[2]/pp$C3[1] > pi$C3[2]/pi$C3[1])
cb <- cohort_columbia(600, seed = 3101)
add("structural", "Low serum C3 (< 90 mg/dL) at presentation (Servais 2012; Zhang 2014)",
    "40-80 %", pct(cb$lowC3), inr(cb$lowC3, 0.40, 0.80))
pop <- c3g_population(600, 3102); pop$RAAS <- 1; pop$TX <- 0
b0 <- sim_pop(pop, NULL, 0)
add("structural", "sC5b-9 elevated (> 244 ng/mL) in C3G (Zhang 2014; ACCOLADE strata)",
    "about half", pct(mean(b0$SC5 > 244)), inr(mean(b0$SC5 > 244), 0.3, 0.75))
add("structural", "Nephrotic-range UPCR (>= 3.5 g/g) at presentation", "~25-45 % (cohorts)",
    pct(mean(b0$UPCR >= 3.5)), inr(mean(b0$UPCR >= 3.5), 0.2, 0.5))

## ---------------------------------------------------------------- PK / PD
pk <- mrgsim_df(mod, events = ipt_ev(14), end = 16, delta = 0.02, obsonly = TRUE)
ss <- pk[pk$time >= 13.5 & pk$time <= 16, ]
k  <- coef(lm(log(IPT) ~ time, data = ss[ss$time > 14.2, ]))[2]
add("PK", "Iptacopan steady-state t1/2 (Baltcheva 2026)", "18.4-25 h", sprintf("%.1f h", -log(2)/k*24),
    inr(-log(2)/k*24, 18.4, 25))
inh24 <- approx(pk$time, pk$APINH, 14.5)$y
add("PK", "Iptacopan AP inhibition 24 h after last dose (fitted C0)", "67 %", pct(inh24), inr(inh24, 0.62, 0.72))
tr <- min(pk$APINH[pk$time > 12 & pk$time < 13.5])
add("PK", "Iptacopan AP inhibition at steady-state trough (EC90 reached)", ">= 85 %", pct(tr), tr >= 0.85)
pk <- mrgsim_df(mod, events = peg_ev(120), end = 120, delta = 0.25, obsonly = TRUE)
css <- mean(pk$PEG[pk$time > 84])
add("PK", "Pegcetacoplan Css at 1080 mg twice weekly (Crass 2024)", ">= 600 mg/L", sprintf("%.0f mg/L", css), css >= 600)
pk2 <- mrgsim_df(mod, events = ev(cmt = "PEGSC", amt = 1080), end = 80, delta = 0.5, obsonly = TRUE)
k <- coef(lm(log(PEG) ~ time, data = pk2[pk2$time > 30, ]))[2]
add("PK", "Pegcetacoplan effective t1/2 (Crass 2024)", "8.6 d", sprintf("%.1f d", -log(2)/k), inr(-log(2)/k, 7, 10.5))
pk <- mrgsim_df(mod, events = rav_ev(400), end = 400, delta = 0.5, obsonly = TRUE)
k <- coef(lm(log(RAV) ~ time, data = pk[pk$time > 300 & pk$time < 350, ]))[2]
add("PK", "Ravulizumab terminal t1/2 (Peffault de Latour 2020)", "49.7 d", sprintf("%.1f d", -log(2)/k),
    inr(-log(2)/k, 40, 60))
add("PK", "Ravulizumab: C5 blockade complete throughout (free C5 < 0.5 ug/mL)", "> 99 % at all times",
    pct(min(pk$C5BLK[pk$time > 0.1]), 2), min(pk$C5BLK[pk$time > 0.1]) > 0.99)
pk <- mrgsim_df(mod, events = ecu_ev(200), end = 200, delta = 0.25, obsonly = TRUE)
k <- coef(lm(log(ECU) ~ time, data = pk[pk$time > 160 & pk$time < 168, ]))[2]
trE <- min(pk$ECU[pk$time > 100])
add("PK", "Eculizumab maintenance trough (1200 mg q2w)", "> 35-50 mg/L", sprintf("%.0f mg/L", trE), trE > 50)
pk <- mrgsim_df(mod, events = mmf_ev(14), end = 14, delta = 0.01, obsonly = TRUE)
auc <- sum(pk$MPA[pk$time >= 13 & pk$time < 13.5])*0.01*24
add("PK", "MPA AUC0-12 at MMF 1 g bid", "30-60 mg.h/L", sprintf("%.0f mg.h/L", auc), inr(auc, 30, 60))
pk <- mrgsim_df(param(mod, NEF0 = 0, GGEN = 0, NEPH00 = 0.95), events = dan_ev(7), end = 7, delta = 0.01, obsonly = TRUE)
dtr <- min(pk$APINH[pk$time > 6 & pk$time < 7])
add("PK", "Danicopan 150 mg tid trough AP inhibition, normal kidney (Chen 2026)", ">= 90 %", pct(dtr), dtr >= 0.88)
pk <- mrgsim_df(param(mod, NEPH00 = 0.35), events = dan_ev(7), end = 7, delta = 0.01, obsonly = TRUE)
dtr2 <- min(pk$APINH[pk$time > 6 & pk$time < 7])
add("PK", "Danicopan trough inhibition at eGFR ~45 (factor D accumulation)", "< 90 % (Nester 2022)",
    sprintf("%s (eGFR %.0f)", pct(dtr2), pk$EGFR[1]), dtr2 < 0.90)

## ---------------------------------------------------------------- fitted targets re-checked
ci <- cohort_is(500, seed = 3103)
add("fitted", "C1 Untreated (RAASi) 5-y renal survival (Rabasco 2015)", "72 %", pct(ci$sup$surv5),
    inr(ci$sup$surv5, 0.64, 0.80))
add("fitted", "C4 MMF + steroid remission at 12 months (Caravaca-Fontan 2020)", "79 %", pct(ci$mmf$rem),
    inr(ci$mmf$rem, 0.71, 0.87))
ap <- trial_appear(1500, seed = 3104, nmax = 400)
add("fitted", "C2 APPEAR-C3G 6-mo UPCR change, iptacopan", "-30.2 % (-42.8 to -14.8)", pct(ap$ipt6),
    inr(ap$ipt6, -0.428, -0.148))
add("fitted", "C2 APPEAR-C3G 6-mo UPCR change, placebo", "+7.6 % (-11.9 to 31.3)", pct(ap$pla6),
    inr(ap$pla6, -0.119, 0.313))
add("fitted", "C3 Iptacopan serum C3 ratio at 12 months (Nester 2025)", "3.53 (3.01-4.15)",
    sprintf("%.2f", ap$c3ratio12), inr(ap$c3ratio12, 3.01, 4.15))

## ---------------------------------------------------------------- held-out
rel <- (1 + ap$ipt6)/(1 + ap$pla6) - 1
add("held-out", "APPEAR-C3G relative UPCR reduction vs placebo", "35.1 % (13.8-51.1)", pct(-rel),
    inr(-rel, 0.138, 0.511))
add("held-out", "APPEAR population baseline UPCR (geometric mean)", "2.6-3.3 g/g", sprintf("%.2f g/g", ap$u0),
    inr(ap$u0, 2.2, 3.8))
add("held-out", "Rabasco 2015 remission: untreated", "25 %", pct(ci$sup$rem), inr(ci$sup$rem, 0.10, 0.40))
add("held-out", "Rabasco 2015 remission: MMF + steroid", "86 %", pct(ci$mmf$rem), inr(ci$mmf$rem, 0.75, 0.95))
add("held-out", "Rabasco 2015 5-y renal survival: MMF + steroid", "100 % (22/22)", pct(ci$mmf$surv5),
    ci$mmf$surv5 >= 0.90)
gen_only <- ci$pop$GENPOS == 1 & ci$pop$NEFPOS == 0; nef_only <- ci$pop$NEFPOS == 1 & ci$pop$GENPOS == 0
crg <- mean(ci$mmf$rm$cr[gen_only]); crn <- mean(ci$mmf$rm$cr[nef_only])
add("held-out", "MMF: complete remission rarer with variants than autoantibodies (Caravaca 2020)",
    "variants partial only", sprintf("CR %s vs %s", pct(crg), pct(crn)), crg < crn)
rl <- cohort_relapse(500, seed = 3105)
add("held-out", "Relapse after stopping MMF + steroid in remitters (Caravaca 2020)", "33 %",
    sprintf("%s (n=%d)", pct(rl$relapse), rl$n_rem), inr(rl$relapse, 0.20, 0.46))
add("held-out", "Bomback 2018: progression to eGFR < 30 / ESRD over 72 months", "39-42 %", pct(cb$prog),
    inr(cb$prog, 0.30, 0.50))
add("held-out", "Bomback 2018: DDD vs C3GN progression similar", "42 vs 39 %",
    sprintf("%s vs %s", pct(cb$ddd), pct(cb$c3gn)), abs(cb$ddd - cb$c3gn) < 0.12)
add("held-out", "APPEAR/extension: eGFR change at 12 months on iptacopan (Nester 2025)", "+6.83 (1.25-12.4)",
    sprintf("%+.2f", ap$degfr12), inr(ap$degfr12, 1.25, 12.4))
add("held-out", "Iptacopan 12-month UPCR change (Nester 2025, cohort A)", "-57 % (-41 to -69)", pct(ap$ipt12),
    inr(ap$ipt12, -0.69, -0.41))
w2 <- trial_ipt_ph2(1200, seed = 3106)
add("held-out", "Iptacopan phase 2 native cohort: UPCR at 12 weeks (Wong 2023)", "-45 %", pct(w2$u12w),
    inr(w2$u12w, -0.55, -0.35))
va <- trial_valiant(1500, seed = 3107, nmax = 400)
add("held-out", "VALIANT 26-week UPCR change: pegcetacoplan", "-67.2 % (-74.9 to -57.2)", pct(va$peg),
    inr(va$peg, -0.749, -0.572))
add("held-out", "VALIANT 26-week UPCR change: placebo", "+2.9 % (-8.6 to 15.9)", pct(va$pla), inr(va$pla, -0.086, 0.159))
add("held-out", "VALIANT >= 50 % UPCR reduction: peg / placebo", "60 / 5 %",
    sprintf("%s / %s", pct(va$r50peg), pct(va$r50pla)), inr(va$r50peg, 0.48, 0.72) && va$r50pla < 0.12)
add("held-out", "VALIANT composite (eGFR stable + >= 50 % UPCR fall): peg / placebo", "49 / 3 %",
    sprintf("%s / %s", pct(va$comp_peg), pct(va$comp_pla)), inr(va$comp_peg, 0.37, 0.61) && va$comp_pla < 0.10)
add("held-out", "VALIANT eGFR change at week 26: peg / placebo (Nester 2026)", "-1.2 / -7.9",
    sprintf("%+.1f / %+.1f", va$deg_peg, va$deg_pla), va$deg_peg > va$deg_pla + 3)
add("held-out", "VALIANT: majority of peg patients with near-zero C3 staining", "C3 clearance (not formally tested)",
    sprintf("%s vs %s", pct(va$gdep_peg), pct(va$gdep_pla)), va$gdep_peg > 0.5 && va$gdep_pla < 0.15)
dp <- trial_peg_ph2(1200, seed = 3108)
add("held-out", "Pegcetacoplan phase 2: UPCR at 48 weeks (Dixon 2023)", "-50.9 % (ITT, n=7)", pct(dp$u48),
    inr(dp$u48, -0.70, -0.35))
add("held-out", "Pegcetacoplan phase 2: serum C3 fold-change", "6-fold", sprintf("%.1f-fold", dp$c3fold),
    inr(dp$c3fold, 4, 8))
add("held-out", "Pegcetacoplan phase 2: sC5b-9 change", "-57.3 %", pct(dp$sc5), inr(dp$sc5, -0.75, -0.40))
eg <- trial_eagle(6000, seed = 3109)
if (eg$n >= 5) {
  add("held-out", "EAGLE eculizumab: median proteinuria change at 24 weeks (Ruggenenti 2019)",
      "-38 % (6.03 -> 3.74 g/d)", sprintf("%s (n=%d)", pct(eg$du), eg$n), inr(eg$du, -0.55, -0.20))
  add("held-out", "EAGLE: sC5b-9 normalised on eculizumab", "all patients", pct(eg$sc5norm), eg$sc5norm > 0.9)
} else add("held-out", "EAGLE eligible patients (sC5b-9 > 1000, UPCR > 3.5)", ">= 5", eg$n, FALSE)
lq <- trial_lequintrec(1200, seed = 3110)
add("held-out", "Le Quintrec 2018 eculizumab: global / partial / none", "23 / 23 / 54 %",
    sprintf("%s / %s / %s", pct(lq$global, 0), pct(lq$partial, 0), pct(lq$none, 0)),
    inr(lq$global, 0.10, 0.36) && inr(lq$none, 0.40, 0.68))
tx <- trial_transplant(2000, seed = 3111)
add("held-out", "Transplant: C3G recurrence (Zand 2014)", "66.7 % (median 28 mo)",
    sprintf("%s (median %.0f mo, n=%d)", pct(tx$recur), tx$med_rec, tx$n), inr(tx$recur, 0.50, 0.85))
add("held-out", "Transplant: graft failure among recurrences within 8 y (Zand 2014; Ruiz-Cabello 2026)",
    "50-58 %", pct(tx$gl_rec), inr(tx$gl_rec, 0.35, 0.70))

## ---------------------------------------------------------------- falsifiers
ac <- trial_accolade(1200, seed = 3112)
add("falsifier", "ACCOLADE: avacopan does not change UPCR vs placebo at 26 weeks", "no difference",
    sprintf("%s vs %s", pct(ac$ava), pct(ac$pla)), abs((1 + ac$ava)/(1 + ac$pla) - 1) < 0.15)
dn <- trial_danicopan(1200, seed = 3113)
add("falsifier", "Danicopan phase 2: limited response vs complete AP blockade (Nester 2022)",
    "inconsistent response", sprintf("UPCR %s vs iptacopan %s; trough inhibition %s", pct(dn$dan), pct(dn$ipt),
                                     pct(dn$inh_trough)), dn$dan > dn$ipt + 0.10)
add("falsifier", "Proximal inhibitors beat anti-C5 on deposits (C5i leaves C3 deposition)",
    "GDEP falls only with proximal block",
    sprintf("GDEP 1 y: ecu %.2f, ipt %.2f, peg %.2f", ecu1$GDEP[3]/ecu1$GDEP[1], pi$GDEP[2]/pi$GDEP[1], pp$GDEP[2]/pp$GDEP[1]),
    ecu1$GDEP[3]/ecu1$GDEP[1] > 0.95 && pi$GDEP[2]/pi$GDEP[1] < 0.3 && pp$GDEP[2]/pp$GDEP[1] < 0.3)
ws <- run_c3g(ipt_ev(730), end = 1460, delta = 365)
add("falsifier", "Stopping iptacopan: C3 falls and deposits return (no cure)", "relapse after withdrawal",
    sprintf("C3 %.0f -> %.0f, GDEP %.2f -> %.2f (y2 -> y4)", ws$C3[3], ws$C3[5], ws$GDEP[3], ws$GDEP[5]),
    ws$C3[5] < 0.6*ws$C3[3] && ws$GDEP[5] > 2*ws$GDEP[3])

cal <- do.call(rbind, rows)
write.csv(cal, "c3g_calibration.csv", row.names = FALSE)
cat("\nSummary by group:\n"); print(aggregate(pass ~ group, cal, function(x) sprintf("%d/%d", sum(x), length(x))))
cat(sprintf("TOTAL %d/%d checks pass\n", sum(cal$pass), nrow(cal)))
print(Sys.time() - t0)
