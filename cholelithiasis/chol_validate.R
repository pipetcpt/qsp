## chol_validate.R — v2 verification and validation.
## Rscript chol_validate.R > chol_validation_output.txt   (~2 min)
source("chol_mrgsolve_model.R")
options(width = 200)
mod <- chol_model()
t_start <- Sys.time()
N <- 300
hits <- data.frame()
anchor <- function(name, obs, model, lo = NA, hi = NA, fitted = FALSE, src = "") {
  if (fitted) v <- "fitted"
  else if (!is.na(lo)) v <- if (model >= lo && model <= hi) "HIT (in CI)" else "MISS"
  else v <- if (model / obs <= 1.5 && model / obs >= 1 / 1.5) "HIT" else "MISS"   # same-sign ratio
  hits <<- rbind(hits, data.frame(anchor = name, observed = obs, model = round(model, 1),
                                  verdict = v, source = src))
}
pct <- function(x) round(100 * x, 1)
one <- function(...) data.frame(ID = 1, LITH = 1, UABS = 1, MUCS = 1, EFMAX = 0.75, D0 = 0, CAL0 = 0, BW = 70, ...)

cat("=== 1. Code and numerics ===\n")
cat("mrgsolve", as.character(packageVersion("mrgsolve")), "| compartments:", length(names(init(mod))),
    "| parameters:", length(param(mod)), "\n")
pp <- data.frame(ID = 1:4, LITH = c(0.7, 1, 1.3, 1.6), UABS = 1, MUCS = 1, EFMAX = 0.75,
                 D0 = 0, CAL0 = 0, BW = 70)
o <- chol_sim(pp, days = 3650, times = c(0, 3650))
host <- c("BAE", "CHH", "LDLR", "LDL", "CSIG", "GBW")
drift <- sapply(host, function(h) max(abs(o[o$time == 3650, h] - o[o$time == 0, h])))
cat("Untreated stone-free host drift over 10 y (max abs):\n"); print(signif(drift, 3))
cat("Baseline CSI for LITH 0.7/1/1.3/1.6:", round(o$CSIG[o$time == 0], 3), "\n")
cat("Baseline EF (%):", round(o$EF_PCT[o$time == 0], 1), "\n")
pd <- chol_vpop(60, seed = 5)
a <- chol_sim(pd, udca_mgkg = 10, days = 365, times = c(0, 180, 365))
b <- chol_sim(pd, udca_mgkg = 10, days = 365, times = c(0, 180, 365), param = list(), mod = update(mod, rtol = 1e-10, atol = 1e-12))
cat("rtol 1e-10 vs default, max |dD| at 1 y (mm):", signif(max(abs(a$D_MM - b$D_MM)), 3), "\n")
cat("Minimum state value (UDCA run):", signif(min(a[, names(init(mod))]), 3), "\n")
tid <- chol_sim(pd[1:20, ], udca_mgkg = 10, days = 90, times = 90, udca_mode = "tid")
inf <- chol_sim(pd[1:20, ], udca_mgkg = 10, days = 90, times = 90)
cat("Biliary UDCA %, TID boluses vs zero-order input:", round(median(tid$UDCA_PCT), 1), "vs",
    round(median(inf$UDCA_PCT), 1), "| complete-dissolution agreement",
    mean((tid$D_MM < 2) == (inf$D_MM < 2)), "\n")

cat("\n=== 2. PK ===\n")
for (d in c(2.1, 4.2, 8.4, 10, 12, 16.2)) {
  r <- chol_sim(one(), udca_mgkg = d, days = 60, times = 60)
  cat(sprintf("UDCA %5.1f mg/kg/d: biliary UDCA %4.1f %% | plasma UDCA %5.1f umol/L | CSI %.2f\n",
              d, r$UDCA_PCT, r$U_PLASMA, r$CSIH))
}
e8 <- chol_sim(one(), udca_mgkg = 8, days = 60, times = 60)$UDCA_PCT
e10 <- chol_sim(one(), udca_mgkg = 10, days = 60, times = 60)$UDCA_PCT
anchor("Biliary UDCA % at 11 mg/kg (Tint plateau 50-60 %)", 50,
       chol_sim(one(), udca_mgkg = 11, days = 60, times = 60)$UDCA_PCT, fitted = TRUE, src = "Tint 1982")
anchor("Biliary UDCA % at 8-10 mg/kg (Hofmann 30-60 %)", 45, mean(c(e8, e10)), lo = 30, hi = 60, src = "Hofmann 1994")
w <- chol_sim(one(), udca_mgkg = 10, days = 80, times = c(60, 67, 74, 80), treat_days = 60)
k <- -coef(lm(log(UDCA_PCT) ~ time, data = w[w$time >= 67, ]))[2]
cat(sprintf("UDCA pool elimination t1/2 after stopping: %.1f d\n", log(2) / k))
pk <- mrgsim(mod, events = ev(amt = 40, cmt = "SGUT", ii = 1, addl = 9) + ev(amt = 10, cmt = "EGUT", ii = 1, addl = 9),
             end = 10, delta = 0.01)
pk <- as.data.frame(pk); d10 <- pk[pk$time >= 9 & pk$time <= 10, ]
cat(sprintf("Simvastatin 40 mg day 10: acid Cmax %.2f ng/mL, Tmax %.1f h | Ezetimibe 10 mg total Cmax %.0f, Cavg %.0f ng/mL\n",
            max(d10$STAT_NGML), 24 * (d10$time[which.max(d10$STAT_NGML)] - 9),
            max(d10$EZE_NGML), mean(d10$EZE_NGML)))

cat("\n=== 3. Cholesterol and lipid pharmacology (single typical patient) ===\n")
b0 <- chol_sim(one(), days = 1, times = 0)
lip <- function(...) chol_sim(one(), days = 120, times = 120, ...)
s40 <- lip(stat = 40); s20 <- lip(stat = 20); ez <- lip(ezet = 10); u24 <- lip(udca_mgkg = 24)
u10 <- lip(udca_mgkg = 10)
chg <- function(x, y) 100 * (x / y - 1)
cat(sprintf("Simvastatin 40: LDL %+.0f %%, synthesis %+.0f %%, biliary Ch output %+.0f %%, CSI %.2f -> %.2f\n",
            chg(s40$LDL, 3.4), chg(s40$HS_MG, b0$HS_MG), chg(s40$BCH_MG, b0$BCH_MG), b0$CSIH, s40$CSIH))
cat(sprintf("Simvastatin 20: LDL %+.0f %%, biliary Ch output %+.0f %%\n", chg(s20$LDL, 3.4), chg(s20$BCH_MG, b0$BCH_MG)))
cat(sprintf("Ezetimibe 10: absorption %.1f -> %.1f %%, LDL %+.0f %%, synthesis %+.0f %%, BA synthesis %+.0f %%, CSI %.2f\n",
            b0$FA_PCT, ez$FA_PCT, chg(ez$LDL, 3.4), chg(ez$HS_MG, b0$HS_MG), chg(ez$BAS_MG, b0$BAS_MG), ez$CSIH))
cat(sprintf("UDCA 24 mg/kg: absorption %+.0f %%, LDL %+.0f %%, biliary Ch output %+.0f %%, synthesis %+.0f %%\n",
            chg(u24$FA_PCT, b0$FA_PCT), chg(u24$LDL, 3.4), chg(u24$BCH_MG, b0$BCH_MG), chg(u24$HS_MG, b0$HS_MG)))
cat(sprintf("UDCA 10 mg/kg: CSI %.2f -> %.2f, BA synthesis %+.0f %%\n", b0$CSIH, u10$CSIH, chg(u10$BAS_MG, b0$BAS_MG)))
anchor("Simvastatin 40 mg LDL-C change (%)", -41, chg(s40$LDL, 3.4), fitted = TRUE, src = "label")
anchor("Simvastatin 20 mg LDL-C change (%)", -42, chg(s20$LDL, 3.4), src = "Smith 2000")
anchor("Simvastatin 40 mg LDL-C change at 1 y (%)", -55, chg(chol_sim(one(), stat = 40, days = 365, times = 365)$LDL, 3.4), src = "Miettinen 1998")
anchor("Simvastatin 20 mg gallbladder-bile cholesterol (%)", -41, chg(s20$BCH_MG, b0$BCH_MG), src = "Smith 2000")
anchor("Ezetimibe absorption change (%)", -54, chg(ez$FA_PCT, b0$FA_PCT), fitted = TRUE, src = "Sudhop 2002")
anchor("Ezetimibe LDL-C change (%)", -20.4, chg(ez$LDL, 3.4), src = "Sudhop 2002")
anchor("Ezetimibe cholesterol synthesis change (%)", 89, chg(ez$HS_MG, b0$HS_MG), src = "Sudhop 2002")
anchor("UDCA 23-25 mg/kg absorption change (%)", -35, chg(u24$FA_PCT, b0$FA_PCT), src = "Miettinen 1998")
anchor("UDCA 23-25 mg/kg LDL-C change (%)", -9, chg(u24$LDL, 3.4), src = "Miettinen 1998")

cat("\n=== 4. Dissolution (radiolucent stones, functioning gallbladder) ===\n")
pop_d <- chol_vpop(N, seed = 201, type = "dissolution")      # calibration population
pop_t <- chol_vpop(N, seed = 202, type = "dissolution")      # independent test population
diss <- function(pop, dose, t = 365, ...) chol_sim(pop, udca_mgkg = dose, days = max(t), times = c(0, 180, 365, max(t)), ...)
for (d in c(0, 2.1, 4.2, 8.4, 16.2)) {
  r <- diss(pop_d, d)
  cat(sprintf("Erlinger arm %4.1f mg/kg: complete 1 y %4.1f %% | >50 %% volume or complete %4.1f %%\n",
              d, pct(chol_dissolved(r, 365)),
              pct(mean(((r$D_MM[r$time == 365] / r$D_MM[r$time == 0])^3 < 0.5) | r$D_MM[r$time == 365] < 2))))
  if (d == 2.1) anchor("Erlinger 2.1 mg/kg complete 1 y (%)", 5.9, pct(chol_dissolved(r, 365)), src = "Erlinger 1984")
  if (d == 4.2) anchor("Erlinger 4.2 mg/kg complete 1 y (%)", 18.9, pct(chol_dissolved(r, 365)), fitted = TRUE, src = "Erlinger 1984")
  if (d == 8.4) {
    anchor("Erlinger 8.4 mg/kg complete 1 y (%)", 28.9, pct(chol_dissolved(r, 365)), fitted = TRUE, src = "Erlinger 1984")
    anchor("Erlinger 8.4 mg/kg >50 % or complete (%)", 55.2,
           pct(mean(((r$D_MM[r$time == 365] / r$D_MM[r$time == 0])^3 < 0.5) | r$D_MM[r$time == 365] < 2)), src = "Erlinger 1984")
    d0 <- r$D_MM[r$time == 0]; d1 <- r$D_MM[r$time == 365]
    cat(sprintf("  by size: <5 mm %4.1f %%, 5-15 mm %4.1f %%, >15 mm %4.1f %% (Erlinger: small stones dissolve more)\n",
                pct(mean(d1[d0 < 5] < 2)), pct(mean(d1[d0 >= 5 & d0 <= 15] < 2)), pct(mean(d1[d0 > 15] < 2))))
  }
  if (d == 16.2) anchor("Erlinger 16.2 mg/kg complete 1 y (%)", 14.6, pct(chol_dissolved(r, 365)), src = "Erlinger 1984")
}
rh <- diss(pop_t, 10); rl <- diss(pop_t, 5)
anchor("May meta-analysis high-dose UDCA complete (%)", 37.3, pct(chol_dissolved(rh, 365)), lo = 33, hi = 42, src = "May 1993")
anchor("May meta-analysis low-dose UDCA complete (%)", 20.6, pct(chol_dissolved(rl, 365)), src = "May 1993")
d0 <- rh$D_MM[rh$time == 0]; d1 <- rh$D_MM[rh$time == 365]
cat(sprintf("May: <10 mm %4.1f %% vs >=10 mm %4.1f %% complete (May: smaller stones dissolve more)\n",
            pct(mean(d1[d0 < 10] < 2)), pct(mean(d1[d0 >= 10] < 2))))
pop_p <- chol_vpop(N, seed = 203, type = "dissolution", d_max = 15)
rp <- chol_sim(pop_p, udca_mgkg = 10, days = 730, times = c(0, 180, 365, 730))
vr <- function(t) 1 - mean(pmin(1, (rp$D_MM[rp$time == t] / rp$D_MM[rp$time == 0])^3))
anchor("Petroni UDCA 10 mg/kg complete 24 mo, ITT (%)", 28, pct(chol_dissolved(rp, 730)), src = "Petroni 2001")
anchor("Petroni mean volume reduction 6 mo (%)", 47, pct(vr(180)), src = "Petroni 2001")
anchor("Petroni mean volume reduction 12 mo (%)", 59, pct(vr(365)), src = "Petroni 2001")
c0 <- rp$CAL[rp$time == 0]; c2 <- rp$D_MM[rp$time == 730] < 2
cat(sprintf("Calcified rim (CAL0 > 0.3): complete at 24 mo %4.1f %% (n = %d) vs %4.1f %% otherwise (Petroni 1995 CT: rimmed 0 %%)\n",
            pct(mean(c2[c0 > 0.3])), sum(c0 > 0.3), pct(mean(c2[c0 <= 0.3]))))
rs <- chol_sim(pop_t, udca_mgkg = 10.7, stat = 20, days = 365, times = c(0, 180, 365))
ru <- chol_sim(pop_t, udca_mgkg = 10.7, days = 365, times = c(0, 180, 365))
cat(sprintf("UDCA 750 mg +/- simvastatin 20 mg: complete 6 mo %4.1f vs %4.1f %% (Sackmann 1995: 4/9 vs 4/9, no added benefit)\n",
            pct(chol_dissolved(rs, 180)), pct(chol_dissolved(ru, 180))))
for (s in c("simva40", "ezet10")) {
  r <- if (s == "simva40") chol_sim(pop_t, stat = 40, days = 365, times = c(0, 365)) else chol_sim(pop_t, ezet = 10, days = 365, times = c(0, 365))
  cat(sprintf("%s alone: complete 1 y %4.1f %%, median CSI %.2f -> %.2f\n", s, pct(chol_dissolved(r, 365)),
              median(r$CSIG[r$time == 0]), median(r$CSIG[r$time == 365])))
}

cat("\n=== 5. Prevention during rapid weight loss ===\n")
pop_vl <- chol_vpop(N, seed = 102, type = "stonefree", bw = 128)
pop_vt <- chol_vpop(N, seed = 103, type = "stonefree", bw = 128)
vl <- function(pop, mg, days) {
  r <- chol_sim(pop, udca_mg = mg, days = days, times = seq(0, days, length.out = 4),
                param = list(VL = 1, VL_DUR = days))
  chol_newstone(r, days)
}
anchor("Shiffman placebo new stones 16 wk (%)", 28, pct(vl(pop_vl, 0, 112)), fitted = TRUE, src = "Shiffman 1995")
anchor("Shiffman placebo, independent population (%)", 28, pct(vl(pop_vt, 0, 112)), lo = 22, hi = 35, src = "Shiffman 1995")
anchor("Shiffman UDCA 300 mg/d (%)", 8, pct(vl(pop_vt, 300, 112)), lo = 5, hi = 13, src = "Shiffman 1995")
anchor("Shiffman UDCA 600 mg/d (%)", 3, pct(vl(pop_vt, 600, 112)), lo = 1, hi = 7, src = "Shiffman 1995")
anchor("Shiffman UDCA 1200 mg/d (%)", 2, pct(vl(pop_vt, 1200, 112)), lo = 0.5, hi = 5, src = "Shiffman 1995")
pop_gb <- chol_vpop(N, seed = 104, type = "stonefree", bw = 140)
for (mg in c(0, 300, 600, 1200)) {
  obs <- c(`0` = 32, `300` = 13, `600` = 2, `1200` = 6)[as.character(mg)]
  anchor(sprintf("Sugerman gastric bypass 6 mo, UDCA %d mg (%%)", mg), obs, pct(vl(pop_gb, mg, 182)), src = "Sugerman 1995")
}

cat("\n=== 6. Recurrence after dissolution (no maintenance therapy) ===\n")
pop_sf <- chol_vpop(N, seed = 101, type = "stonefree")
pop_st <- chol_vpop(N, seed = 105, type = "stonefree")
rr <- chol_sim(pop_st, days = 4015, times = c(0, 365, 1095, 4015))
pn <- function(t) pmax(rr$PNEW[rr$time == t], rr$D_MM[rr$time == t] >= 2)
anchor("Villanova recurrence 1 y (%)", 12.5, pct(chol_newstone(chol_sim(pop_sf, days = 365, times = c(0, 365)), 365)), fitted = TRUE, src = "Villanova 1989")
anchor("Villanova recurrence 1 y, independent population (%)", 12.5, pct(mean(pn(365))), src = "Villanova 1989")
anchor("Villanova recurrence 11 y (%)", 61, pct(mean(pn(4015))), src = "Villanova 1989")
ef0 <- rr$EF_PCT[rr$time == 0]
r3 <- pn(1095)
anchor("Pauletzki 3-y recurrence, EF < 60 % (%)", 53, pct(mean(r3[ef0 < 60])), src = "Pauletzki 1996")
anchor("Pauletzki 3-y recurrence, EF >= 60 % (%)", 13, pct(mean(r3[ef0 >= 60])), src = "Pauletzki 1996")
cat(sprintf("Expected EF in later recurrers vs non-recurrers: %.0f vs %.0f %% (Pauletzki: 47 vs 63 %%)\n",
            sum(ef0 * r3) / sum(r3), sum(ef0 * (1 - r3)) / sum(1 - r3)))
r300 <- chol_sim(pop_st, udca_mg = 300, days = 1095, times = c(0, 1095))
cat(sprintf("Maintenance UDCA 300 mg/d: 3-y recurrence %4.1f %% vs %4.1f %% untreated (Villanova: maintenance reduced recurrence)\n",
            pct(chol_newstone(r300, 1095)), pct(mean(r3))))

cat("\n=== 7. Natural history and symptoms ===\n")
pop_g <- chol_vpop(N, seed = 301, type = "dissolution", d_min = 2.5, d_max = 30)
pop_h <- chol_vpop(N, seed = 302, type = "dissolution", d_min = 2.5, d_max = 30)
g <- chol_sim(pop_g, days = 5475, times = c(0, 1825, 3650, 5475))
pain <- function(r, t) 1 - mean(r$PFREE[r$time == t])
anchor("Gracie biliary pain 15 y (%)", 18, pct(pain(g, 5475)), fitted = TRUE, src = "Gracie 1982")
h0 <- chol_sim(pop_h, days = 3650, times = c(0, 3650))
h1 <- chol_sim(pop_h, udca_mg = 600, days = 3650, times = c(0, 3650))
anchor("Tomida asymptomatic, untreated, biliary pain 10 y (%)", 12, pct(pain(h0, 3650)), src = "Tomida 1999")
anchor("Tomida asymptomatic, UDCA 600 mg, biliary pain 10 y (%)", 6, pct(pain(h1, 3650)), src = "Tomida 1999")
cat(sprintf("Untreated stone growth: median diameter %.1f -> %.1f mm over 15 y\n",
            median(g$D_MM[g$time == 0]), median(g$D_MM[g$time == 5475])))
pop_b <- chol_vpop(N, seed = 106, type = "stonefree")
b_n <- chol_newstone(chol_sim(pop_b, days = 1825, times = c(0, 1825)), 1825)
b_s <- chol_newstone(chol_sim(pop_b, stat = 40, days = 1825, times = c(0, 1825)), 1825)
anchor("Long-term statin: relative risk of new gallstones (x100)", 64, 100 * b_s / b_n, lo = 59, hi = 70, src = "Bodmer 2009 (AOR 0.64)")
cat(sprintf("5-y new stones in stone formers: %4.1f %% untreated vs %4.1f %% on simvastatin 40 mg\n", pct(b_n), pct(b_s)))

cat("\n=== 8. Treatment scenarios (dissolution population, n = 200, 24 mo) ===\n")
print(chol_run_scenarios(n = 200), digits = 3, row.names = FALSE)

cat("\n=== 9. Anchor summary ===\n")
print(hits, row.names = FALSE, right = FALSE)
write.csv(hits, "chol_validation_anchors.csv", row.names = FALSE)
nt <- sum(hits$verdict != "fitted"); nh <- sum(grepl("HIT", hits$verdict))
cat(sprintf("\nFitted anchors: %d | test anchors hit: %d/%d\n", sum(hits$verdict == "fitted"), nh, nt))
cat("Elapsed", round(as.numeric(difftime(Sys.time(), t_start, units = "secs"))), "s\n")
