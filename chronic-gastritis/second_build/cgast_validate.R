## cgast_validate.R -- v2 verification and validation against held-out anchors.
## Rscript cgast_validate.R > cgast_validation_output.txt   (~5 min)
## Anchors used for fitting (cgast_calibrate.R) are listed as "fitted" and are
## not counted as hits.
source("cgast_mrgsolve_model.R")
options(width = 200)
mod <- cgast_model()
t_start <- Sys.time()
N <- 400
hits <- data.frame()
anchor <- function(name, obs, model, lo = NA, hi = NA, fitted = FALSE, src = "", qual = NA) {
  v <- if (fitted) "fitted"
  else if (!is.na(qual)) (if (qual) "HIT (qualitative)" else "MISS (qualitative)")
  else if (!is.na(lo)) (if (model >= lo && model <= hi) "HIT (in CI)" else "MISS")
  else if (obs == 0) (if (abs(model) < 1) "HIT" else "MISS")
  else (if (model / obs <= 1.5 && model / obs >= 1 / 1.5) "HIT" else "MISS")
  hits <<- rbind(hits, data.frame(anchor = name, observed = obs, model = round(model, 2),
                                  verdict = v, source = src))
  cat(sprintf("  %-72s obs %7.2f  model %7.2f  %s\n", name, obs, model, v))
}
pct <- function(x) 100 * x

## =========================================================================
cat("=== 1. Code and numerics ===\n")
cat("mrgsolve", as.character(packageVersion("mrgsolve")), "| compartments:", length(names(init(mod))),
    "| parameters:", length(param(mod)), "\n")
pp <- data.frame(ID = 1:6, INF = c(0, 1, 1, 1, 1, 1), CAGA = c(1, 1, 0, 1, 1, 1),
                 IL1G = c(1, 1, 1, 2, 1, 1), ATR0 = c(0, 0, 0, 0, 0.4, 0.6), IM0 = c(0, 0, 0, 0, 0.1, 0.3))
fastst <- c("PUMP", "HPL", "IL8", "ACT", "IL1B", "TREG", "TH1", "MNC", "GAS", "PGI", "PGII", "ATR", "IM")
o <- mrgsim_i(param(mod, KATR = 0, KIM = 0, KREG = 0, KIMR = 0), pp, end = 5 * 8766,
              delta = 5 * 8766, output = "df")
drift <- sapply(fastst, function(s) max(abs(o[o$time > 0, s] - o[o$time == 0, s]) / pmax(1e-9, abs(o[o$time == 0, s]))))
cat("Max relative drift over 5 y with the Correa block frozen (6 phenotypes):\n"); print(signif(drift, 3))
b <- o[o$time == 0, ]
cat("Baseline (Hp-, Hp+ cagA+, Hp+ cagA-, Hp+ IL1B-high, Hp+ ATR 0.4/IM 0.1, Hp+ ATR 0.6/IM 0.3):\n")
print(round(b[, c("ID", "IL8", "ACT", "IL1B", "MNC", "GAS", "ACID", "PHM", "HTR4", "PGI", "PGII", "PGR")], 3))
r1 <- mrgsim(param(mod, KATR = 0, KIM = 0, KREG = 0, KIMR = 0), ev = regimen(ppi = "omeprazole", amx = c(1000, 2), clr = c(500, 2), days = 14),
             end = 30 * 24, delta = 24, output = "df")
r2 <- mrgsim(update(param(mod, KATR = 0, KIM = 0, KREG = 0, KIMR = 0), rtol = 1e-11, atol = 1e-13),
             ev = regimen(ppi = "omeprazole", amx = c(1000, 2), clr = c(500, 2), days = 14),
             end = 30 * 24, delta = 24, output = "df")
cat("rtol 1e-8 vs 1e-11, max |dHPL| (log10):", signif(max(abs(r1$HPL - r2$HPL)), 3),
    " max |dGAS| (pg/mL):", signif(max(abs(r1$GAS - r2$GAS)), 3), "\n")

## =========================================================================
cat("\n=== 2. Pharmacokinetics (typical adult) ===\n")
o <- mrgsim(mod, ev = ev(cmt = "AGUT", amt = 1000), end = 24, delta = 0.05, output = "df")
cmax <- max(o$CAMX); tmax <- o$time[which.max(o$CAMX)]; auc <- sum(diff(o$time) * head(o$CAMX, -1))
anchor("Amoxicillin 1 g Cmax (mg/L)", 13.0, cmax, src = "AlGaai 2006")
anchor("Amoxicillin 1 g Tmax (h)", 2.0, tmax, src = "AlGaai 2006")
anchor("Amoxicillin 1 g AUC (mg.h/L)", 46, auc, src = "AlGaai 2006")
anchor("Amoxicillin t1/2 (h)", 1.5, log(2) * param(mod)$VA / param(mod)$CLA, src = "AlGaai 2006")
o <- mrgsim(mod, ev = regimen(vpz = c(20, 1), days = 7), end = 168, delta = 0.1, output = "df")
d7 <- o[o$time >= 144, ]
anchor("Vonoprazan Tmax (h), <= 2", 2, d7$time[which.max(d7$CVPZ)] - 144, lo = 0, hi = 2, src = "Jenkins 2015")
anchor("Vonoprazan t1/2 (h), 'up to 9'", 9, log(2) * param(mod)$VV / param(mod)$CLV, lo = 6, hi = 9.5, src = "Jenkins 2015")
cat(sprintf("  (vonoprazan 20 mg qd day 7: Cmax %.1f ng/mL, AUC24 %.0f ng.h/mL; clarithromycin 500 bid Css,max %.2f mg/L)\n",
            max(d7$CVPZ), sum(diff(d7$time) * head(d7$CVPZ, -1)),
            max(mrgsim(mod, ev = regimen(clr = c(500, 2), days = 5), end = 120, delta = 0.25, output = "df")$CCLR)))

## =========================================================================
cat("\n=== 3. Acid suppression, Hp-negative Japanese, day 7 (Kagami 2016; Jenkins 2015) ===\n")
J <- c(EM = 0.35, IM = 0.47, PM = 0.18)
htr <- function(reg, agent = "esomeprazole", what = "HTR4", w = J) {
  sum(sapply(names(w), function(g) {
    o <- mrgsim(param(mod, INF = 0, CYPM = cyp_mult(agent, g)), ev = reg, end = 168, delta = 0.25, output = "df")
    w[[g]] * mean(o[[what]][o$time > 144])
  }))
}
eb <- regimen(ppi = "esomeprazole", ppi_dose = 20, ppi_freq = 2, days = 7)
eq <- regimen(ppi = "esomeprazole", ppi_dose = 20, ppi_freq = 1, days = 7)
vb <- regimen(vpz = c(20, 2), days = 7); vq <- regimen(vpz = c(20, 1), days = 7)
anchor("pH>=4 HTR esomeprazole 20 bid (%)", 91, pct(htr(eb)), fitted = TRUE, src = "Kagami 2016")
anchor("pH>=4 HTR vonoprazan 20 qd (%)", 95, pct(htr(vq)), fitted = TRUE, src = "Kagami 2016")
anchor("pH>=4 HTR esomeprazole 20 qd (%)", 68, pct(htr(eq)), src = "Kagami 2016")
anchor("pH>=4 HTR vonoprazan 20 bid (%)", 100, pct(htr(vb)), src = "Kagami 2016")
anchor("pH>=5 HTR vonoprazan 20 bid (%)", 99, pct(htr(vb, what = "HTR5")), src = "Kagami 2016")
anchor("pH>=5 HTR vonoprazan 20 qd (%)", 91, pct(htr(vq, what = "HTR5")), src = "Kagami 2016")
anchor("pH>=5 HTR esomeprazole 20 bid (%)", 84, pct(htr(eb, what = "HTR5")), src = "Kagami 2016")
anchor("pH>=5 HTR esomeprazole 20 qd (%)", 54, pct(htr(eq, what = "HTR5")), src = "Kagami 2016")
anchor("pH>4 HTR vonoprazan 40 qd, Japan (%)", 100, pct(htr(regimen(vpz = c(40, 1), days = 7))), src = "Jenkins 2015")
eg <- sapply(c("EM", "IM", "PM"), function(g) htr(eq, w = setNames(1, g)))
cat(sprintf("  esomeprazole qd by genotype EM/IM/PM: %.0f / %.0f / %.0f %%;  ", 100 * eg[1], 100 * eg[2], 100 * eg[3]))
vg <- sapply(c("EM", "PM"), function(g) htr(vq, w = setNames(1, g)))
cat(sprintf("vonoprazan qd EM/PM: %.0f / %.0f %%\n", 100 * vg[1], 100 * vg[2]))
anchor("Esomeprazole qd genotype-dependent, vonoprazan not", NA, NA,
       qual = (eg[3] - eg[1] > 0.10) && (abs(vg[2] - vg[1]) < 0.02), src = "Kagami 2016")
o0 <- mrgsim(param(mod, INF = 0), end = 0, output = "df")
cat(sprintf("  untreated Hp-negative: mean pH %.2f, pH>=4 HTR %.1f %%\n", o0$PHM, 100 * o0$HTR4))

## =========================================================================
cat("\n=== 4. Gastrin and acid (el-Omar 1993) ===\n")
pp <- data.frame(ID = 1:3, INF = c(0, 1, 1), CAGA = c(1, 1, 0))
o <- mrgsim_i(mod, pp, end = 0, output = "df")
gr <- (0.6 * o$GAS[2] + 0.4 * o$GAS[3]) / o$GAS[1]
ar <- (0.6 * o$ACID[2] + 0.4 * o$ACID[3]) / o$ACID[1]
anchor("Gastrin Hp+ / Hp- ratio", 129 / 60, gr, fitted = TRUE, src = "el-Omar 1993")
anchor("Acid output Hp+ / Hp- ratio (15.1 / 5.5 mmol/h)", 15.1 / 5.5, ar, src = "el-Omar 1993")
anchor("Acid output Hp- (mmol/h)", 5.5, o$ACID[1], src = "el-Omar 1993")
o <- mrgsim(mod, ev = regimen(ppi = "omeprazole", amx = c(1000, 2), clr = c(500, 2), days = 14),
            end = (14 + 30) * 24, delta = 24, output = "df")
anchor("Gastrin 1 month after eradication / Hp- level", 1.0, tail(o$GAS, 1) / 60, src = "el-Omar 1993")
o2 <- lapply(c(10, 20, 40), function(d) mrgsim(param(mod, INF = 0), ev = regimen(vpz = c(d, 1), days = 7),
                                             end = 168, delta = 24, output = "df"))
gv <- sapply(o2, function(x) tail(x$GAS, 1))
cat(sprintf("  gastrin day 7, vonoprazan 10/20/40 mg qd: %.0f / %.0f / %.0f pg/mL\n", gv[1], gv[2], gv[3]))
anchor("Gastrin rises with vonoprazan dose", NA, NA, qual = all(diff(gv) > 0) && gv[1] > 60, src = "Jenkins 2015")

## =========================================================================
cat("\n=== 5. Eradication (virtual trials, n =", N, "per arm) ===\n")
E <- function(reg, region, days, ploss = 0, ppi = "omeprazole", ...)
  pct(cgast_erad(mod, cgast_vpop(N, region, ppi = ppi, ...), reg, days = days, ploss = ploss))
f98 <- regimen(ppi = "omeprazole", ppi_dose = 20, ppi_freq = 1, amx = c(500, 4), days = 14)
anchor("Furuta 1998 OME+AMX dual, RM (%)", 28.6, E(f98, "japan", 14, geno = "EM", clr_r = 0, seed = 98), fitted = TRUE, src = "Furuta 1998")
anchor("Furuta 1998 OME+AMX dual, IM (%)", 60, E(f98, "japan", 14, geno = "IM", clr_r = 0, seed = 98), fitted = TRUE, src = "Furuta 1998")
anchor("Furuta 1998 OME+AMX dual, PM (%) [95% CI 66.4-100]", 100, E(f98, "japan", 14, geno = "PM", clr_r = 0, seed = 98),
       lo = 66.4, hi = 100, src = "Furuta 1998")
f01 <- regimen(ppi = "omeprazole", ppi_dose = 20, ppi_freq = 2, amx = c(500, 3), clr = c(200, 3), days = 7)
ci01 <- list(EM = c(72.7, 64.4, 81.8), IM = c(92.1, 86.4, 97.3), PM = c(97.8, 88.5, 99.9))
for (g in names(ci01)) anchor(sprintf("Furuta 2001 1-wk triple, %s (%%) [CLR-R 12 %% assumed]", c(EM = "HomEM", IM = "HetEM", PM = "PM")[g]),
                              ci01[[g]][1], E(f01, "japan", 7, geno = g, p_clr = 0.12, seed = 1), lo = ci01[[g]][2], hi = ci01[[g]][3], src = "Furuta 2001")
lt <- regimen(ppi = "lansoprazole", ppi_dose = 30, ppi_freq = 2, amx = c(1000, 2), clr = c(500, 2), days = 14)
vt <- regimen(vpz = c(20, 2), amx = c(1000, 2), clr = c(500, 2), days = 14)
vd <- regimen(vpz = c(20, 2), amx = c(1000, 3), days = 14)
anchor("PHALCON-HP LPZ triple, non-resistant (%)", 78.8, E(lt, "west", 14, 0.05, "lansoprazole", clr_r = 0, seed = 22), fitted = TRUE, src = "Chey 2022")
anchor("PHALCON-HP VPZ triple, non-resistant (%)", 84.7, E(vt, "west", 14, 0.05, clr_r = 0, seed = 22), src = "Chey 2022")
anchor("PHALCON-HP VPZ dual, non-resistant (%)", 78.5, E(vd, "west", 14, 0.05, clr_r = 0, seed = 22), src = "Chey 2022")
anchor("PHALCON-HP LPZ triple, CLR-resistant (%)", 31.9, E(lt, "west", 14, 0.05, "lansoprazole", clr_r = 1, seed = 23), src = "Chey 2022")
anchor("PHALCON-HP VPZ triple, CLR-resistant (%)", 65.8, E(vt, "west", 14, 0.05, clr_r = 1, seed = 23), src = "Chey 2022")
anchor("PHALCON-HP VPZ dual, CLR-resistant (%)", 69.6, E(vd, "west", 14, 0.05, clr_r = 1, seed = 23), src = "Chey 2022")
ml <- regimen(ppi = "lansoprazole", ppi_dose = 30, ppi_freq = 2, amx = c(750, 2), clr = c(400, 2), days = 7)
mv <- regimen(vpz = c(20, 2), amx = c(750, 2), clr = c(400, 2), days = 7)
anchor("Murakami 2016 LPZ triple 7 d, CLR-resistant (%)", 40.0, E(ml, "japan", 7, 0.03, "lansoprazole", clr_r = 1, seed = 16), src = "Murakami 2016")
anchor("Murakami 2016 VPZ triple 7 d, CLR-resistant (%)", 82.0, E(mv, "japan", 7, 0.03, clr_r = 1, seed = 16), src = "Murakami 2016")
py <- regimen(ppi = "omeprazole", bis = c(420, 4), mtz = c(375, 4), tet = c(375, 4), days = 10)
oac <- regimen(ppi = "omeprazole", amx = c(1000, 2), clr = c(500, 2), days = 7)
py_pp <- E(py, "west", 10, 0, p_mtz = 0.349, seed = 11)
anchor("Malfertheiner 2011 Pylera 10 d, per protocol (%)", 93, py_pp, fitted = TRUE, src = "Malfertheiner 2011")
itt_f <- 80 / 93     # trial ITT/PP ratio of the quadruple arm, applied to both arms
anchor("Malfertheiner 2011 OAC 7 d, ITT (%) [PP x 80/93]", 55, itt_f * E(oac, "west", 7, 0, p_clr = 0.175, seed = 11), src = "Malfertheiner 2011")
d_mtz <- E(py, "west", 10, 0, mtz_r = 0, seed = 12) - E(py, "west", 10, 0, mtz_r = 1, seed = 12)
anchor("Fischbach 2007: MTZ-R lowers PPI+bismuth+MTZ+TET by (points)", 14, d_mtz, src = "Fischbach 2007")
anchor("Kawano 1996: lansoprazole monotherapy (%)", 0,
       E(regimen(ppi = "lansoprazole", ppi_dose = 30, ppi_freq = 1, days = 14), "japan", 14), src = "Kawano 1996")
st_s <- E(regimen(ppi = "omeprazole", amx = c(1000, 2), clr = c(500, 2), days = 14), "west", 14, clr_r = 0, seed = 3)
st_r <- E(regimen(ppi = "omeprazole", amx = c(1000, 2), clr = c(500, 2), days = 14), "west", 14, clr_r = 1, seed = 3)
st_m <- E(regimen(ppi = "omeprazole", clr = c(500, 2), mtz = c(500, 2), days = 14), "west", 14, mtz_r = 1, clr_r = 0, seed = 3)
st_ms <- E(regimen(ppi = "omeprazole", clr = c(500, 2), mtz = c(500, 2), days = 14), "west", 14, mtz_r = 0, clr_r = 0, seed = 3)
cat(sprintf("  OME-AMX-CLR 14 d: CLR-S %.1f %%, CLR-R %.1f %%;  OME-CLR-MTZ 14 d: MTZ-S %.1f %%, MTZ-R %.1f %%\n", st_s, st_r, st_ms, st_m))
anchor("Fischbach 2007: CLR resistance hurts triple more than MTZ resistance", NA, NA,
       qual = (st_s - st_r) > (st_ms - st_m), src = "Fischbach 2007")

## =========================================================================
cat("\n=== 6. Natural history, regression and cancer ===\n")
nhw <- cgast_nhpop(300, "west", seed = 7)
hw <- cgast_history(mod, nhw, years = 40, step = 40)
pk <- cgast_restart(hw, nhw, 45); pk <- pk[pk$ATR0 < 1 / 6, ]
o <- mrgsim_i(mod, pk, end = 11.5 * 8766, delta = 11.5 * 8766, output = "df"); o <- o[o$time > 0, ]
anchor("Kuipers 1995: new atrophy/IM in infected over 11.5 y (%)", 28, pct(mean(o$ATR >= 1 / 6)), fitted = TRUE, src = "Kuipers 1995")
pu <- pk; pu$INF <- 0; pu$ATR0 <- 0; pu$IM0 <- 0
ou <- mrgsim_i(mod, pu, end = 11.5 * 8766, delta = 11.5 * 8766, output = "df"); ou <- ou[ou$time > 0, ]
anchor("Kuipers 1995: new atrophy/IM in uninfected over 11.5 y (%)", 4, pct(mean(ou$ATR >= 1 / 6)), src = "Kuipers 1995")
pa <- cgast_restart(hw, nhw, 45); pa <- pa[pa$ATR0 >= 1 / 6, ]
oa <- mrgsim_i(mod, pa, end = 11.5 * 8766, delta = 11.5 * 8766, output = "df"); oa <- oa[oa$time > 0, ]
anchor("Kuipers 1995: spontaneous regression of atrophy in infected (%)", 7,
       pct(sum(oa$ATR < 1 / 6) / nrow(cgast_restart(hw, nhw, 45))), src = "Kuipers 1995")
h65 <- cgast_history(mod, nhw, years = 60, step = 20)
for (a in c(25, 45, 65)) { x <- h65[abs(h65$AGEY - a) < 1e-6, ]
  cat(sprintf("  West infected, age %d: mean ATR %.3f (OLGA %.2f), atrophy (>=1/6) %.0f %%, mean IM %.3f, IM>=0.05 %.0f %%, PG I/II %.2f\n",
              a, mean(x$ATR), mean(x$OLGA), 100 * mean(x$ATR >= 1 / 6), mean(x$IM), 100 * mean(x$IM >= 0.05), mean(x$PGR))) }

nhj <- cgast_nhpop(400, "japan", seed = 8)
hj <- cgast_history(mod, nhj, years = 55, step = 1)
pu52 <- cgast_restart(hj, nhj, 52)
ou52 <- mrgsim_i(mod, pu52, end = 7.8 * 8766, delta = 7.8 * 8766, output = "df"); ou52 <- ou52[ou52$time > 0, ]
anchor("Uemura 2001: gastric cancer in infected over 7.8 y (%)", 2.9, pct(mean(ou52$PGC)), src = "Uemura 2001")
pn <- pu52; pn$INF <- 0; pn$ATR0 <- 0; pn$IM0 <- 0
on <- mrgsim_i(mod, pn, end = 7.8 * 8766, delta = 7.8 * 8766, output = "df"); on <- on[on$time > 0, ]
anchor("Uemura 2001: gastric cancer in uninfected (%)", 0, pct(mean(on$PGC)), src = "Uemura 2001")

## Ford 2014 / Rokkas 2017 / Wong 2004: healthy infected East Asians age 45, eradication
## success 80 % in the treatment arm, 10-year follow-up.
p45 <- cgast_restart(hj, nhj, 45)
set.seed(45); er <- runif(nrow(p45)) < 0.80
ptx <- p45; ptx$INF <- ifelse(er, 0, 1)
oc <- mrgsim_i(mod, p45, end = 10 * 8766, delta = 10 * 8766, output = "df"); oc <- oc[oc$time > 0, ]
ot <- mrgsim_i(mod, ptx, end = 10 * 8766, delta = 10 * 8766, output = "df"); ot <- ot[ot$time > 0, ]
rr <- mean(ot$PGC) / mean(oc$PGC)
anchor("Ford 2014: gastric cancer RR with eradication therapy [0.46-0.95]", 0.66, rr, lo = 0.46, hi = 0.95, src = "Ford 2014")
grp <- ifelse(p45$IM0 >= 0.05, "IM", ifelse(p45$ATR0 >= 1 / 6, "atrophy", "none"))
rr_g <- sapply(c("none", "atrophy", "IM"), function(g) if (any(grp == g)) mean(ot$PGC[grp == g]) / mean(oc$PGC[grp == g]) else NA)
cat(sprintf("  RR by baseline lesion: none %.2f (n=%d), atrophy %.2f (n=%d), IM %.2f (n=%d)\n",
            rr_g[1], sum(grp == "none"), rr_g[2], sum(grp == "atrophy"), rr_g[3], sum(grp == "IM")))
anchor("Rokkas 2017 / Wong 2004: benefit larger without IM than with IM", NA, NA,
       qual = isTRUE(rr_g[["none"]] < rr_g[["IM"]]), src = "Rokkas 2017; Wong 2004")
## Rokkas pooled RR 0.56 for successful eradication vs controls (eradicated subjects only)
rr_s <- mean(ot$PGC[er]) / mean(oc$PGC[er])
anchor("Rokkas 2017: RR successfully eradicated vs controls [0.48-0.66]", 0.56, rr_s, lo = 0.48, hi = 0.66, src = "Rokkas 2017")

## Regression after eradication, East Asians age 60 with atrophy (score >= 1), as in calibration
p60 <- cgast_restart(hj, nhj, 60)
p60 <- p60[p60$ATR0 >= 1 / 3, ]
pe <- p60; pe$INF <- 0
oe <- mrgsim_i(mod, pe, tgrid = c(0, 3, 8.6) * 8766, end = -1, output = "df")
s0 <- 3 * mean(p60$ATR0)
anchor("Kodama 2012: atrophy score ratio at 8.6 y (1.02/1.60)", 1.02 / 1.60,
       3 * mean(oe$ATR[abs(oe$time - 8.6 * 8766) < 1e-3]) / s0, fitted = TRUE, src = "Kodama 2012")
im0 <- 3 * mean(p60$IM0); im86 <- 3 * mean(oe$IM[abs(oe$time - 8.6 * 8766) < 1e-3])
cat(sprintf("  baseline atrophy score %.2f (Kodama antrum 1.60), IM score %.2f (Kodama antrum 0.60), n = %d\n", s0, im0, nrow(p60)))
anchor("Kodama 2012: IM score change at 8.6 y (0.60 -> 0.43, NS)", -0.17, im86 - im0, src = "Kodama 2012")
s3 <- 3 * mean(oe$ATR[abs(oe$time - 3 * 8766) < 1e-3])
anchor("Wang 2011 / Liang 2024: atrophy score decrease after eradication (~3 y)", 0.35, s0 - s3, src = "Liang 2024; Wang 2011")
i3 <- 3 * mean(oe$IM[abs(oe$time - 3 * 8766) < 1e-3])
anchor("Liang 2024: IM score decrease after eradication (~3 y)", 0.18, im0 - i3, src = "Liang 2024")
## Choi 2018: corpus atrophy grade improved in 48.4 % (treated, ~80 % eradicated) vs 15.0 % (placebo) at 3 y
set.seed(18); erc <- runif(nrow(p60)) < 0.80
pc <- p60; pc$INF <- ifelse(erc, 0, 1)
oc3 <- mrgsim_i(mod, pc, end = 3 * 8766, delta = 3 * 8766, output = "df"); oc3 <- oc3[oc3$time > 0, ]
op3 <- mrgsim_i(mod, p60, end = 3 * 8766, delta = 3 * 8766, output = "df"); op3 <- op3[op3$time > 0, ]
impr <- function(a0, a1) mean(round(3 * a1) < round(3 * a0))
anchor("Choi 2018: atrophy grade improved at 3 y, treatment arm (%)", 48.4, pct(impr(p60$ATR0, oc3$ATR)), src = "Choi 2018")
anchor("Choi 2018: atrophy grade improved at 3 y, placebo arm (%)", 15.0, pct(impr(p60$ATR0, op3$ATR)), src = "Choi 2018")
anchor("de Vries 2008: GC incidence, atrophic gastritis (%/y)", 0.10, NA, fitted = TRUE, src = "de Vries 2008")
anchor("de Vries 2008: GC incidence, intestinal metaplasia (%/y)", 0.25, NA, fitted = TRUE, src = "de Vries 2008")

## =========================================================================
cat("\n=== 7. Serum biomarkers after eradication ===\n")
pp <- data.frame(ID = 1:2, INF = 1, CAGA = 1, SUS = c(5, 0.05))   # success / failure
o <- mrgsim_ei(mod, regimen(ppi = "omeprazole", amx = c(1000, 2), clr = c(500, 2), days = 14), pp,
               end = (14 + 365) * 24, delta = 24, output = "df", obsonly = TRUE)
v <- function(id, d, s) o[[s]][o$ID == id & abs(o$time - (14 + d) * 24) < 1]
b <- function(id, s) o[[s]][o$ID == id & o$time == 0]
cat(sprintf("  success: PG I/II %.2f -> %.2f (1 mo); PG II %.1f -> %.1f / %.1f / %.1f (1/6/12 mo); PG I %.1f -> %.1f / %.1f / %.1f; gastrin %.0f -> %.0f / %.0f\n",
            b(1, "PGR"), v(1, 30, "PGR"), b(1, "PGII"), v(1, 30, "PGII"), v(1, 180, "PGII"), v(1, 365, "PGII"),
            b(1, "PGI"), v(1, 30, "PGI"), v(1, 180, "PGI"), v(1, 365, "PGI"), b(1, "GAS"), v(1, 30, "GAS"), v(1, 365, "GAS")))
chg_s <- 100 * (v(1, 30, "PGR") / b(1, "PGR") - 1); chg_f <- 100 * (v(2, 30, "PGR") / b(2, "PGR") - 1)
anchor("Furuta 1997: PG I/II rise 1 mo after success, baseline 3-5 (> +25 %)", 25, chg_s, lo = 25, hi = 1000, src = "Furuta 1997")
anchor("Furuta 1997: PG I/II change after failure (< +10 %)", 0, chg_f, lo = -1000, hi = 10, src = "Furuta 1997")
fr <- function(s, d) (b(1, s) - v(1, d, s)) / (b(1, s) - v(1, 365, s))
cat(sprintf("  fraction of 12-month fall reached at 1 mo: PG II %.2f, gastrin %.2f, PG I %.2f; at 6 mo: PG I %.2f\n",
            fr("PGII", 30), fr("GAS", 30), fr("PGI", 30), fr("PGI", 180)))
anchor("Gisbert 1999: gastrin and PG II fall by 1 mo then flat; PG I progressive to 6 mo", NA, NA,
       qual = fr("PGII", 30) > 0.8 && fr("GAS", 30) > 0.8 && fr("PGI", 30) < 0.6 && fr("PGI", 180) > 0.75, src = "Gisbert 1999")
anchor("Gisbert 1999: histology improves by 1 mo (activity index falls > 80 %)", NA, NA,
       qual = v(1, 30, "ACT") < 0.2 * b(1, "ACT"), src = "Gisbert 1999")

## =========================================================================
cat("\n=== 8. Scenario table (typical patient + West population) ===\n")
pop <- cgast_vpop(N, "west", seed = 99)
for (nm in names(cgast_scenarios)) {
  s <- cgast_scenarios[[nm]]
  e <- if (is.null(s)) 0 else pct(cgast_erad(mod, pop, eval(s$reg), days = s$days, ploss = 0))
  cat(sprintf("  %-55s eradication (per protocol, CLR-R 18 %%, MTZ-R 35 %%): %5.1f %%\n", nm, e))
}

## =========================================================================
cat("\n=== Summary ===\n")
tst <- hits[hits$verdict != "fitted", ]
cat(sprintf("Test anchors: %d/%d HIT (%d fitted anchors not counted)\n",
            sum(grepl("^HIT", tst$verdict)), nrow(tst), sum(hits$verdict == "fitted")))
print(hits[, c("anchor", "observed", "model", "verdict")], row.names = FALSE, right = FALSE)
write.csv(hits, "cgast_validation_anchors.csv", row.names = FALSE)
cat("Run time:", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), "min\n")
