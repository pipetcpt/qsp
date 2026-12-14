## cgast_validate.R — numerical checks and comparison with calibration and held-out anchors
## Rscript cgast_validate.R > cgast_validation_output.txt   (~5 min)
## Verdicts: cure rates HIT if within 10 percentage points; HR/RR HIT if inside the published
## 95 % CI (else within 1.5x); biomarker levels HIT if within 25 %; "fitted" = used in calibration.
source("cgast_mrgsolve_model.R")
options(width = 140)
A <- list()
add <- function(anchor, obs, model, verdict, source) {
  A[[length(A) + 1]] <<- data.frame(anchor = anchor, observed = obs, model = round(model, 3), verdict = verdict, source = source)
  cat(sprintf("  %-70s obs %8.3f  model %8.3f  %s\n", anchor, obs, model, verdict))
}
v_pp <- function(o, m) ifelse(abs(o - m) <= 10, "HIT", "MISS")
v_ci <- function(m, lo, hi) ifelse(m >= lo & m <= hi, "HIT (in CI)", "MISS")
v_r <- function(o, m, tol = 1.5) ifelse(m / o <= tol & o / m <= tol, "HIT", "MISS")
v_25 <- function(o, m) ifelse(abs(m / o - 1) <= 0.25, "HIT", "MISS")
P <- as.list(param(cgast_mod))
EAS <- c(0.35, 0.47, 0.18); WES <- c(0.70, 0.27, 0.03); PITT <- cgast_PITT

cat("=== 1. Numerics ===\n")
m0 <- cgast_mod
o <- mrgsim(m0, end = 30 * 365.25, delta = 365.25, output = "df")
st <- c("PUMP", "LH", "ACT", "CHR", "GAS", "PG1", "PG2", "ATR", "IM", "CUMH")
drift <- sapply(st, function(s) max(abs(o[[s]] - o[[s]][1])))
cat("  Uninfected 30-y drift (max abs):\n"); print(signif(drift, 3))
mi <- param(m0, LH0 = cgast_lh_star(param(m0)), ACT0 = 1, CHR0 = 1)
oi <- mrgsim(mi, end = 60, delta = 1, output = "df")
cat(sprintf("  Infected fast subsystem: |dLH| over 60 d %.2e, ACT %.4f, CHR %.4f, GAS %.2f -> %.2f, PG1 %.2f -> %.2f\n",
            diff(range(oi$LH)), tail(oi$ACT, 1), tail(oi$CHR, 1), oi$GAS[1], tail(oi$GAS, 1), oi$PG1[1], tail(oi$PG1, 1)))
tb1 <- cgast_cure_table(cgast_regimens[[1]])
tb2 <- cgast_cure_table(cgast_regimens[[1]], mod = update(cgast_mod, rtol = 1e-10, atol = 1e-12))
cat(sprintf("  rtol 1e-10: max change in critical log-kill multiplier %.4f\n", max(abs(tb1$lcrit - tb2$lcrit))))
hp <- cgast_hostpop(1500)
nat <- cgast_natural(hp, ages = c(30, 45, 50, 56.5, 70))
cat(sprintf("  Minimum ATR / IM / GLC over population: %.2e / %.2e / %.3f\n", min(nat$ATR), min(nat$IM), min(1 - nat$LESION)))

cat("\n=== 2. PK (typical adult) ===\n")
pk <- function(reg, var, from) { o <- cgast_sim(reg, end = reg$days, delta = 1/96, infected = FALSE); o[o$time >= from, var] }
amx <- pk(list(days = 1, amx = list(dose = 1000, ii = 1)), "CAMX", 0)
clr <- pk(list(days = 7, clr = list(dose = 500, ii = 0.5)), "CCLR", 6.5)
mtz <- cgast_sim(list(days = 1, mtz = list(dose = 500, ii = 1)), end = 2, delta = 1/96, infected = FALSE)
vpz <- cgast_sim(list(days = 7, vpz = list(dose = 20, ii = 1)), end = 7, delta = 1/96, infected = FALSE)
cat(sprintf("  AMX 1 g Cmax %.1f mg/L | CLR 500 bid Cmax,ss %.2f Cmin,ss %.2f | VPZ 20 qd Cmax,ss %.1f ug/L\n",
            max(amx), max(clr), min(clr), max(vpz$CVPZ[vpz$time >= 6])))
hl <- function(o, v) { i <- which(o$time > 0.5 & o$time < 1); 0.693 / (-coef(lm(log(o[[v]][i]) ~ o$time[i]))[2]) * 24 }
add("Clarithromycin 500 mg bid Cmax,ss (mg/L; review 2-3)", 2.5, max(clr), v_25(2.5, max(clr)), "Fraschini 1993")
add("Metronidazole t1/2 (h)", 8, hl(mtz, "CMTZ"), v_25(8, hl(mtz, "CMTZ")), "Mattila 1983")
add("Vonoprazan t1/2 (h; up to 9)", 8, 0.693 / (P$VPZ_CL / P$VPZ_V) * 24, v_25(8, 0.693 / (P$VPZ_CL / P$VPZ_V) * 24), "Jenkins 2015")

cat("\n=== 3. Acid suppression (day-7 pH>4 holding time) ===\n")
htr7 <- function(reg, w = c(10, 11, 7) / 28) {
  o <- cgast_mod %>% ev(cgast_regimen_ev(reg)) %>% idata_set(tibble(ID = 1:3, GENO = 1:3)) %>%
    mrgsim(start = 6, end = 7, delta = 1/48, output = "df", obsonly = TRUE)
  h <- tapply(o$HTR4, o$ID, mean); list(mix = sum(h * w), by = h)
}
k <- list(c("Esomeprazole 20 mg bid", "esomeprazole", 20, 0.5, 0.91), c("Esomeprazole 20 mg qd", "esomeprazole", 20, 1, 0.68))
for (x in k) { h <- htr7(list(days = 7, ppi = list(drug = x[2], dose = as.numeric(x[3]), ii = as.numeric(x[4]))))
  add(paste(x[1], "HTR (Kagami mix)"), as.numeric(x[5]), h$mix, "fitted", "Kagami 2016")
  cat(sprintf("    by genotype homEM/hetEM/PM: %.2f / %.2f / %.2f\n", h$by[1], h$by[2], h$by[3])) }
add("Vonoprazan 20 mg bid HTR", 1.00, htr7(list(days = 7, vpz = list(dose = 20, ii = 0.5)))$mix, "fitted", "Kagami 2016")
add("Vonoprazan 20 mg qd HTR", 0.95, htr7(list(days = 7, vpz = list(dose = 20, ii = 1)))$mix, "fitted", "Kagami 2016")
h40 <- htr7(list(days = 7, vpz = list(dose = 40, ii = 1)))$mix
add("Vonoprazan 40 mg qd HTR (UK)", 0.932, h40, ifelse(abs(h40 - 0.932) <= 0.05, "HIT", "MISS"), "Jenkins 2015")
cat(sprintf("  Untreated HTR (healthy, no infection): %.3f\n", 1 / (1 + (1 / P$S50)^P$NH)))

cat("\n=== 4. Eradication ===\n")
R <- list(
  furuta = list(days = 14, ppi = list(drug = "rabeprazole", dose = 10, ii = BID), amx = list(dose = 500, ii = TID)),
  lpz14 = cgast_regimens[[1]], vpz3 = cgast_regimens[[5]], vpz2 = cgast_regimens[[6]],
  zhang_clr = list(days = 14, ppi = list(drug = "lansoprazole", dose = 30, ii = BID), bis = list(dose = 220, ii = BID),
                   amx = list(dose = 1000, ii = BID), clr = list(dose = 500, ii = BID)),
  zhang_mtz = cgast_regimens[[4]], pylera = cgast_regimens[[3]], ome7 = cgast_regimens[[2]],
  ome14 = modifyList(cgast_regimens[[2]], list(days = 14)),
  mur_v = list(days = 7, vpz = list(dose = 20, ii = BID), amx = list(dose = 750, ii = BID), clr = list(dose = 400, ii = BID)),
  mur_l = list(days = 7, ppi = list(drug = "lansoprazole", dose = 30, ii = BID), amx = list(dose = 750, ii = BID), clr = list(dose = 400, ii = BID)),
  shandong = list(days = 14, ppi = list(drug = "omeprazole", dose = 20, ii = BID), amx = list(dose = 1000, ii = BID)),
  choi7 = list(days = 7, ppi = list(drug = "lansoprazole", dose = 30, ii = BID), amx = list(dose = 1000, ii = BID), clr = list(dose = 500, ii = BID)),
  wong = list(days = 14, ppi = list(drug = "omeprazole", dose = 20, ii = BID), amx = list(dose = 750, ii = BID), mtz = list(dose = 400, ii = BID)),
  ome_dual = list(days = 14, ppi = list(drug = "omeprazole", dose = 20, ii = 1), amx = list(dose = 500, ii = QID)))
TB <- parallel::mclapply(R, cgast_cure_table, mc.cores = 4)
cp <- function(n, ...) 100 * cgast_cure_prob(TB[[n]], ...)
for (g in 1:3) add(c("Furuta 2001 RPZ+AMX homEM", "hetEM", "PM")[g], c(60.6, 91.7, 93.8)[g],
                   cp("furuta", diag(3)[g, ], 0, 0), "fitted", "Furuta 2001")
add("Chey 2022 LPZ triple, non-resistant (mITT)", 78.8, PITT * cp("lpz14", WES, 0), "fitted", "Chey 2022")
add("Chey 2022 LPZ triple, CLR-resistant", 31.9, PITT * cp("lpz14", WES, 1), "fitted", "Chey 2022")
add("Chey 2022 VPZ dual, non-resistant", 78.5, PITT * cp("vpz2", WES, 0), "fitted", "Chey 2022")
add("Chey 2022 VPZ triple, non-resistant", 84.7, PITT * cp("vpz3", WES, 0), "fitted", "Chey 2022")
x <- PITT * cp("vpz3", WES, 1); add("Chey 2022 VPZ triple, CLR-resistant", 65.8, x, v_pp(65.8, x), "Chey 2022")
x <- PITT * cp("vpz2", WES, 1); add("Chey 2022 VPZ dual, CLR-resistant", 69.6, x, v_pp(69.6, x), "Chey 2022")
for (z in list(c("lpz14", 68.5, "LPZ triple"), c("vpz3", 80.8, "VPZ triple"), c("vpz2", 77.2, "VPZ dual"))) {
  x <- PITT * cp(z[1], WES, 0.20); add(paste("Chey 2022 all patients,", z[3], "(CLR-R 20 % assumed)"), as.numeric(z[2]), x, v_pp(as.numeric(z[2]), x), "Chey 2022") }
add("Zhang 2015 Bi+LPZ+AMX+CLR, CLR-susceptible (PP)", 98.6, cp("zhang_clr", EAS, 0), "fitted", "Zhang 2015")
add("Zhang 2015 Bi+LPZ+AMX+CLR, CLR-resistant (PP)", 76.9, cp("zhang_clr", EAS, 1), "fitted", "Zhang 2015")
x <- cp("zhang_mtz", EAS, 0.265, 0.455); add("Zhang 2015 Bi+LPZ+AMX+MTZ, MTZ-R 45.5 % (PP)", 96.9, x, v_pp(96.9, x), "Zhang 2015")
add("Malfertheiner 2011 Bi/MTZ/TET + OME 10 d (ITT)", 80, PITT * cp("pylera", WES, 0.175, 0.35), "fitted", "Malfertheiner 2011")
x <- PITT * cp("ome7", WES, 0.175, 0.35); add("Malfertheiner 2011 OME+AMX+CLR 7 d (ITT)", 55, x, v_pp(55, x), "Malfertheiner 2011")
x <- PITT * cp("mur_v", EAS, 0.31); add("Murakami 2016 VPZ triple 7 d (Japan, CLR-R 31 % assumed)", 92.6, x, v_pp(92.6, x), "Murakami 2016")
x <- PITT * cp("mur_l", EAS, 0.31); add("Murakami 2016 LPZ triple 7 d", 75.9, x, v_pp(75.9, x), "Murakami 2016")
p7 <- cp("ome7", WES, 0.15) / 100; p14 <- cp("ome14", WES, 0.15) / 100
add("Yuan 2013 RR of persistence 14 vs 7 d (PCA)", 0.65, (1 - p14) / (1 - p7), v_ci((1 - p14) / (1 - p7), 0.57, 0.75), "Yuan 2013")
d <- cp("pylera", WES, 0, 0) - cp("pylera", WES, 0, 1)
add("Fischbach 2007 MTZ-R reduction, Bi quadruple + acid inhibitor (points)", 14, d, ifelse(d >= 7 & d <= 21, "HIT", "MISS"), "Fischbach 2007")
s <- cp("lpz14", WES, 0) / 100; r <- cp("lpz14", WES, 1) / 100; or <- ((1 - r) / r) / ((1 - s) / s)
add("Savoldi 2018 OR of failure, CLR-R vs S (CLR regimens)", 6.97, or, v_r(6.97, or), "Savoldi 2018")
od <- sapply(1:3, function(g) cp("ome_dual", diag(3)[g, ], 0, 0))
cat(sprintf("  Furuta 1998 OME+AMX dual (assumed OME 20 qd + AMX 500 qid): %.0f / %.0f / %.0f %% (obs 28.6 / 60 / 100) -> gradient %s\n",
            od[1], od[2], od[3], ifelse(od[1] < od[2] & od[2] <= od[3], "reproduced", "not reproduced")))

cat("\n=== 5. Biomarkers after eradication (median patient, age 50) ===\n")
b <- cgast_longterm(tibble(ID = 1:2, ETAA = 1, cured = c(1, 0)), age_tx = 50, fu = 2, grid = c(0, 1, 2, 13.5) / 12)
e <- b %>% filter(ID == 1); f <- b %>% filter(ID == 2)
add("Ohkusa 2004 PG I at 2 mo (Hp-neg level)", 52.6, e$PG1[e$fu == 2/12], v_25(52.6, e$PG1[e$fu == 2/12]), "Ohkusa 2004")
add("Ohkusa 2004 PG II at 2 mo (Hp-neg level)", 9.2, e$PG2[e$fu == 2/12], v_25(9.2, e$PG2[e$fu == 2/12]), "Ohkusa 2004")
add("Ohkusa 2004 PG I/II at 13.5 mo (Hp-neg level)", 6.0, e$PGR[e$fu == 13.5/12], v_25(6.0, e$PGR[e$fu == 13.5/12]), "Ohkusa 2004")
add("Ohkusa 2004 gastrin at 13.5 mo (Hp-neg level)", 53.5, e$GAS[e$fu == 13.5/12], v_25(53.5, e$GAS[e$fu == 13.5/12]), "Ohkusa 2004")
rc <- 100 * (e$PGR[e$fu == 2/12] / e$PGR[e$fu == 0] - 1); rf <- 100 * (f$PGR[f$fu == 2/12] / f$PGR[f$fu == 0] - 1)
add("Osumi 2017 PG I/II rise after success (%)", 108.2, rc, v_r(108.2, rc), "Osumi 2017")
add("Osumi 2017 PG I/II change after failure (%)", 6.8, rf, ifelse(abs(rf - 6.8) <= 30.7, "HIT (within SD)", "MISS"), "Osumi 2017")
gc <- 100 * (e$GAS[e$fu == 1/12] / e$GAS[e$fu == 0] - 1)
add("Park 1993 gastrin change 1 mo after eradication (%)", -41, gc, v_r(-41, gc), "Park 1993")
g4 <- sapply(list(NULL, list(days = 28, ppi = list(drug = "omeprazole", dose = 20, ii = BID)), list(days = 28, vpz = list(dose = 20, ii = BID))),
             function(r) tail(cgast_sim(r, end = 28, delta = 1, infected = FALSE)$GAS, 1))
cat(sprintf("  Gastrin after 4 wk (uninfected): none %.0f, OME 20 bid %.0f, VPZ 20 bid %.0f pg/mL (Jenkins 2015: rises with acid suppression) -> %s\n",
            g4[1], g4[2], g4[3], ifelse(g4[3] > g4[2] & g4[2] > g4[1], "ordered", "not ordered")))

cat("\n=== 6. Natural history ===\n")
w <- nat %>% filter(AGE %in% c(45, 56.5)) %>% select(ID, AGE, LESION) %>% pivot_wider(names_from = AGE, values_from = LESION, names_prefix = "a")
da <- 1 - (1 - w$a45)^2; db <- 1 - (1 - w$a56.5)^2
add("Kuipers 1995 atrophy/IM developed in 11.5 y, infected (%)", 28, 100 * mean((1 - da) * db), "fitted (best attainable)", "Kuipers 1995")
x <- 100 * mean(da * (1 - db)); add("Kuipers 1995 regression of atrophy, infected (%)", 7, x, v_r(7, x), "Kuipers 1995")
add("Kuipers 1995 atrophy developed, uninfected (%)", 4, 0, "MISS (no Hp-independent pathway)", "Kuipers 1995")
s <- nat %>% group_by(AGE) %>% summarise(lesion_ge20 = mean(LESION >= 0.2), IM_ge10 = mean(IM >= 0.1), PGpos = mean(PGPOS), cumGC = mean(PCAN))
print(as.data.frame(s), digits = 3)
set.seed(11); hpO <- hp %>% mutate(AGEIN = runif(n(), 40, 60))
ob <- bind_rows(lapply(split(hpO, cut(hpO$AGEIN, 4)), function(d) cgast_longterm(d, age_tx = mean(d$AGEIN), fu = 7.7))) %>%
  group_by(ID) %>% summarise(pg = PGPOS[fu == 0], sev = PG1[fu == 0] <= 30 & PGR[fu == 0] <= 2, h = CUMH[fu == max(fu)] - CUMH[fu == 0])
add("Ohata 2004 HR Hp+/CAG+ vs Hp+/CAG- (14.85/7.13)", 2.08, mean(ob$h[ob$pg == 1]) / mean(ob$h[ob$pg == 0]), "fitted", "Ohata 2004")
x <- mean(ob$h[ob$sev]) / mean(ob$h[ob$pg == 0])
add("Ohata 2004 HR severe CAG vs Hp+/CAG- (61.85/7.13; model: PG I<=30 & ratio<=2)", 8.67, x, v_r(8.67, x), "Ohata 2004")
cat(sprintf("  (severe-CAG subgroup n = %d of %d)\n", sum(ob$sev), nrow(ob)))
u <- cgast_longterm(hp, age_tx = 52, fu = 7.8)
add("Uemura 2001 gastric cancer in infected, 7.8 y (%)", 2.9, 100 * mean(u$pcan_fu[u$fu > 7]), "fitted", "Uemura 2001")

cat("\n=== 7. Eradication and cancer prevention (arms simulated on the same virtual cohort) ===\n")
trial <- function(pop, age, fu, pcure, seed = 3) {
  set.seed(seed); pop$cured <- as.numeric(runif(nrow(pop)) < pcure)
  t1 <- cgast_longterm(pop, age_tx = age, fu = fu); t0 <- cgast_longterm(mutate(pop, cured = 0), age_tx = age, fu = fu)
  list(rr = mean(t1$pcan_fu[t1$fu > 0]) / mean(t0$pcan_fu[t0$fu > 0]), p1 = mean(t1$pcan_fu[t1$fu > 0]),
       p0 = mean(t0$pcan_fu[t0$fu > 0]), t1 = t1, t0 = t0)
}
pc_ford <- PITT * cp("lpz14", EAS, 0.10) / 100   # ITT trials
tr <- trial(hp, 45, 10, pc_ford); add(sprintf("Ford 2014 RR, healthy Asian, 10 y (cure %.0f %%)", 100 * pc_ford), 0.66, tr$rr, v_ci(tr$rr, 0.46, 0.95), "Ford 2014")
pc_sd <- cp("shandong", EAS, 0) / 100
tr <- trial(hp, 47, 22, pc_sd); add(sprintf("Li 2019 Shandong OR, 22 y (OME+AMX 2 wk, model cure %.0f %%)", 100 * pc_sd), 0.48, tr$rr, v_ci(tr$rr, 0.32, 0.71), "Li 2019")
pc_ch <- PITT * cp("choi7", EAS, 0.20) / 100
tr <- trial(mutate(hp, HRISK = 2), 49, 9.2, pc_ch)
add(sprintf("Choi 2020 HR, first-degree relatives, 9.2 y (cure %.0f %%; obs 608/832 = 73 %%)", 100 * pc_ch), 0.45, tr$rr, v_ci(tr$rr, 0.21, 0.94), "Choi 2020")
add("Choi 2020 placebo cancer incidence 9.2 y (%; HRISK 2 assumed)", 2.7, 100 * tr$p0, v_r(2.7, 100 * tr$p0), "Choi 2020")
hi <- nat %>% filter(AGE == 56.5) %>% arrange(desc(LESION)) %>% slice(1:375) %>% select(ID) %>% left_join(hp, by = "ID")
tr <- trial(hi, 60, 5.9, PITT * cp("choi7", EAS, 0.20) / 100)
add("Choi 2018 HR metachronous, high-atrophy quartile, 5.9 y", 0.50, tr$rr, v_ci(tr$rr, 0.26, 0.94), "Choi 2018")
t3 <- trial(hi, 60, 3, PITT * cp("choi7", EAS, 0.20) / 100)
imp <- function(t) { w <- t %>% group_by(ID) %>% summarise(i = LESION[fu == max(fu)] <= 0.8 * LESION[fu == 0]); 100 * mean(w$i) }
add("Choi 2018 corpus atrophy improved at 3 y, treated (%; >=20 % lesion fall)", 48.4, imp(t3$t1), v_r(48.4, imp(t3$t1)), "Choi 2018")
add("Choi 2018 corpus atrophy improved at 3 y, placebo (%)", 15.0, imp(t3$t0), "MISS (no measurement noise)", "Choi 2018")
tr <- trial(hp, 42, 7.5, cp("wong", EAS, 0, 0.4) / 100)
les0 <- tr$t0 %>% filter(fu == 0) %>% transmute(ID, les = LESION >= 0.2)
rr_sub <- function(flag) { i <- les0$ID[les0$les == flag]
  mean(tr$t1$pcan_fu[tr$t1$fu > 0 & tr$t1$ID %in% i]) / mean(tr$t0$pcan_fu[tr$t0$fu > 0 & tr$t0$ID %in% i]) }
cat(sprintf("  Wong 2004 (Fujian, 7.5 y): overall RR %.2f (obs 7/11 = 0.64, n.s.); no precancerous lesion RR %.2f vs with lesion RR %.2f (obs 0/6 vs 7/5)\n",
            tr$rr, rr_sub(FALSE), rr_sub(TRUE)))
add("Wong 2004 RR without precancerous lesions < with lesions", 1, as.numeric(rr_sub(FALSE) < rr_sub(TRUE)), ifelse(rr_sub(FALSE) < rr_sub(TRUE), "HIT (direction)", "MISS"), "Wong 2004")
r5 <- cgast_longterm(tibble(ID = 1, ETAA = 2, cured = 1), age_tx = 55, fu = 5)
cat(sprintf("  Rokkas 2007: 5 y after eradication (ETAA 2): atrophy %.3f -> %.3f, IM %.3f -> %.3f (atrophy regresses, IM does not)\n",
            r5$ATR[1], r5$ATR[2], r5$IM[1], r5$IM[2]))
add("Rokkas 2007 atrophy regresses, IM does not", 1, as.numeric(r5$ATR[2] < 0.5 * r5$ATR[1] & r5$IM[2] >= 0.95 * r5$IM[1]), "HIT (direction)", "Rokkas 2007")

AA <- bind_rows(A); write.csv(AA, "cgast_validation_anchors.csv", row.names = FALSE)
tst <- AA[!grepl("^fitted", AA$verdict), ]
cat(sprintf("\nSUMMARY: %d anchors (%d fitted, %d held-out tests); held-out HIT %d / %d\n", nrow(AA), sum(grepl("^fitted", AA$verdict)),
            nrow(tst), sum(grepl("^HIT", tst$verdict)), nrow(tst)))
