## =============================================================================
## C3G QSP v2 — validation on population seeds the fit never saw (3101+)
## Run from c3-glomerulopathy/second_build/:  Rscript c3g_validation.R > c3g_validation_output.txt
## Writes c3g_calibration.csv (read by the Shiny app's Calibration tab).
## =============================================================================
source("c3g_mrgsolve_model.R"); source("c3g_trials.R")
t_start <- Sys.time()
N <- 400
rows <- list()
chk <- function(id, group, check, obs, lo, hi, model, source) {
  pass <- !is.na(model) && model >= lo && model <= hi
  rows[[length(rows) + 1]] <<- data.frame(id = id, group = group, check = check, observed = obs,
    range = sprintf("%s to %s", signif(lo, 3), signif(hi, 3)), model = signif(model, 3),
    pass = ifelse(pass, "PASS", "miss"), source = source)
  cat(sprintf("%-4s %-9s %-70s obs %-12s model %8.3f  [%s]\n", id, group, substr(check, 1, 70), obs, model, ifelse(pass, "PASS", "miss")))
}

## ---------------- structural ----------------
ref <- list(DAUT = 1.0, DGEN = 0.1, SURF = 0.5, IC = 0.1)
o <- c3g_sim(ref, days = 30, delta = 30)
drift <- max(abs(o[2, c("C3", "GD", "INF", "SC5B9")] / o[1, c("C3", "GD", "INF", "SC5B9")] - 1))
chk("S1", "structural", "Untreated presenting state: max drift of C3/deposit/activity/sC5b-9 in 30 d (%)", "~0", 0, 1, 100 * drift, "steady state by construction")
h <- c3g_sim(list(DAUT = 0, DGEN = 0, SURF = 0, IC = 0, NEPH0 = 1, FIB0 = 0), days = 3650, delta = 3650)
chk("S2", "structural", "No complement dysregulation: eGFR change over 10 y (%)", "~0", -2, 0, 100 * (h$EGFR[2] / h$EGFR[1] - 1), "healthy fixed point")
chk("S3", "structural", "No complement dysregulation: C3 deposit score at 10 y", "0", 0, 0.01, h$SCORE[2], "healthy fixed point")
nh <- trial_nathist(N * 2, 3107)
b <- nh$base; pp <- nh$pop
chk("S4", "structural", "Median C3 lower in C3NeF-positive than negative (ratio)", "< 1", 0, 0.9,
    median(b$C3[pp$NEFPOS == 1]) / median(b$C3[pp$NEFPOS == 0]), "Servais 2012; Zhang 2012")
ue <- c3g_sim(ref, "Supportive care (RAASi)", days = 365, delta = 365)
ec <- c3g_sim(ref, "Eculizumab (900 mg qw x4, 1200 mg q2w)", days = 365, delta = 365)
chk("S5", "structural", "Eculizumab: serum C3 change at 1 y (%) (upstream C3 activation persists)", "~0", -2, 2, 100 * (ec$C3[2] / ec$C3[1] - 1), "Bomback 2012; Le Quintrec 2018")
chk("S6", "structural", "Eculizumab: deposit score at 1 y vs supportive care (ratio)", "~1", 0.95, 1.05, ec$SCORE[2] / ue$SCORE[2], "Bomback 2012")
ip <- c3g_sim(ref, "Iptacopan 200 mg BID", days = 365, delta = 1)
chk("S7", "structural", "Iptacopan: proteinuria falls faster than deposits (t to half change, ratio)", "< 1", 0, 0.8,
    {  du <- (ip$UP - ip$UP[366]) / (ip$UP[1] - ip$UP[366]); dg <- (ip$GD - ip$GD[366]) / (ip$GD[1] - ip$GD[366])
       which(du < 0.5)[1] / which(dg < 0.5)[1] }, "Wong 2023 (UPCR wk 12) vs deposit scores (Nester 2024)")
chk("S8", "structural", "Untreated typical patient: eGFR slope (mL/min/yr)", "negative", -12, -1,
    ue$EGFR[2] - ue$EGFR[1], "Bomback 2018; Medjeral-Thomas 2014")

## ---------------- PK ----------------
pk <- c3g_sim(list(), "Iptacopan 200 mg BID", days = 15, delta = 1 / 48)
w <- pk[pk$time >= 14 & pk$time < 14.5, ]
chk("P1", "PK", "Iptacopan 200 mg BID: Cmax,ss (mg/L)", "4.02", 3.2, 4.8, max(w$CIPT), "label (Fabhalta)")
chk("P2", "PK", "Iptacopan 200 mg BID: AUCtau,ss (mg.h/L)", "25.5", 21, 30, sum(w$CIPT) * 0.5, "label")
chk("P3", "PK", "Iptacopan 200 mg BID: factor B blockade at trough", ">0.9", 0.9, 1, min(w$IFB), "Schubart 2019; Burmeister Getz 2025")
pg <- c3g_sim(list(), "Pegcetacoplan 1080 mg twice weekly", days = 120, delta = 0.25)
chk("P4", "PK", "Pegcetacoplan 1080 mg 2x/wk: steady-state median concentration (mg/L)", ">=600", 550, 900,
    median(pg$CPEG[pg$time >= 84]), "Crass 2024")
pg2 <- c3g_sim(list(), "Pegcetacoplan 1080 mg twice weekly", days = 160, delta = 0.25, stop_at = 112)
z <- pg2[pg2$time >= 125 & pg2$time <= 160, ]
chk("P5", "PK", "Pegcetacoplan effective half-life (d)", "8.6", 7.5, 10, log(2) / -coef(lm(log(CPEG) ~ time, z))[2], "Crass 2024")
e <- c3g_sim(list(), "Eculizumab (900 mg qw x4, 1200 mg q2w)", days = 200, delta = 0.5)
chk("P6", "PK", "Eculizumab 1200 mg q2w: steady-state trough (mg/L; complete C5 block >35)", ">35", 35, 300,
    min(e$CECU[e$time > 150]), "Legendre 2013")
r <- c3g_sim(list(WT = 75), "Ravulizumab (weight-based q8w)", days = 400, delta = 1)
chk("P7", "PK", "Ravulizumab q8w: steady-state trough (mg/L; complete C5 block >175)", ">175", 175, 800,
    min(r$CRAV[r$time > 250]), "Lee 2019 (301 study)")
m <- c3g_sim(list(), "MMF 1 g BID + prednisone taper", days = 10, delta = 1 / 48)
w <- m[m$time >= 9 & m$time < 9.5, ]
chk("P8", "PK", "MMF 1 g BID: MPA AUC0-12 (mg.h/L)", "30-60", 30, 60, sum(w$CMPA) * 0.5, "MPA therapeutic range")

## ---------------- fitted targets, new seeds ----------------
chk("H0", "held-out", "Low serum C3 (<90 mg/dL) at diagnosis (%)", "40 (53/134)", 30, 50, 100 * nh$lowc3, "Servais 2012")
chk("F2", "fitted", "eGFR <30 or ESKD by 6 years (%)", "39-42", 30, 50, 100 * nh$late6, "Bomback 2018 [C2]")
ap <- trial_appear(N, 3101)
chk("F3", "fitted", "APPEAR-C3G baseline 24-h UPCR, geometric mean (g/g)", "2.95", 2.58, 3.33, ap$ipta$gm_base, "Kavanagh 2025 [C5]")
chk("F4", "fitted", "APPEAR-C3G UPCR ratio iptacopan/placebo at 6 months", "0.649 (0.489-0.862)", 0.489, 0.862, ap$rel, "Kavanagh 2025 [C3]")
va <- trial_valiant(N, 3102)
chk("F5", "fitted", "VALIANT UPCR ratio pegcetacoplan/placebo at week 26", "0.319 (0.238-0.427)", 0.238, 0.427, va$rel, "Fakhouri 2025 [C4]")

## ---------------- held-out ----------------
chk("H1", "held-out", "APPEAR iptacopan arm: UPCR change at 6 months (%)", "-30.2 (-42.8 to -14.8)", -42.8, -14.8, 100 * (ap$ipta$gmr - 1), "Kavanagh 2025")
chk("H2", "held-out", "APPEAR placebo arm: UPCR change at 6 months (%)", "+7.6 (-11.9 to 31.3)", -11.9, 31.3, 100 * (ap$plac$gmr - 1), "Kavanagh 2025")
chk("H3", "held-out", "VALIANT pegcetacoplan arm: UPCR change at week 26 (%)", "-67.2 (-74.9 to -57.2)", -74.9, -57.2, 100 * (va$peg$gmr - 1), "Fakhouri 2025")
chk("H4", "held-out", "VALIANT placebo arm: UPCR change at week 26 (%)", "+2.9 (-8.6 to 15.9)", -8.6, 15.9, 100 * (va$plac$gmr - 1), "Fakhouri 2025")
chk("H5", "held-out", "VALIANT >=50 % UPCR reduction, pegcetacoplan (%)", "60", 48, 72, 100 * va$peg$resp50, "Fakhouri 2025")
chk("H6", "held-out", "VALIANT >=50 % UPCR reduction, placebo (%)", "5", 0, 12, 100 * va$plac$resp50, "Fakhouri 2025")
chk("H7", "held-out", "VALIANT eGFR change at week 26, pegcetacoplan", "-1.2 (-5.6 to 3.2)", -5.6, 3.2, va$peg$dgfr, "Nester 2026")
chk("H8", "held-out", "VALIANT eGFR change at week 26, placebo", "-7.9 (-11.7 to -4.2)", -11.7, -4.2, va$plac$dgfr, "Nester 2026")
chk("H9", "held-out", "VALIANT pegcetacoplan: UPCR change at week 52 (%)", "-67.2 (-75.8 to -55.4)", -75.8, -55.4, 100 * (va$peg52$gmr - 1), "Nester 2026")
chk("H10", "held-out", "VALIANT placebo-to-pegcetacoplan: UPCR change week 26-52 (%)", "-53.9 (-64.5 to -40.1)", -64.5, -40.1, 100 * (va$pl_switch - 1), "Nester 2026")
chk("H11", "held-out", "VALIANT baseline UPCR >=3 g/g (%)", "32 (26-38)", 24, 40, 100 * va$nephrotic, "Fakhouri 2025")
p2 <- trial_ipt_ph2(N, 3103)
chk("H12", "held-out", "Iptacopan phase 2 (native): UPCR change at week 12 (%)", "-45", -60, -30, 100 * (p2$wk12$gmr - 1), "Wong 2023")
chk("H13", "held-out", "Iptacopan phase 2 extension: UPCR change at 12 months (%)", "-57 (-69 to -41)", -69, -41, 100 * (p2$m12$gmr - 1), "Nester 2024")
chk("H14", "held-out", "Iptacopan phase 2 extension: eGFR change at 12 months", "+6.83 (1.25-12.40)", 1.25, 12.4, p2$m12$dgfr, "Nester 2024")
chk("F6", "fitted", "Iptacopan phase 2 extension: serum C3 GM ratio at 12 months", "3.53 (3.01-4.15)", 3.01, 4.15, p2$m12$c3_gmr, "Nester 2024 [C6]")
chk("H16", "held-out", "Iptacopan, native + graft: median deposit score change at 9-12 months", "-7 (-12 to 4)", -12, -3, p2$m12$dscore, "Nester 2024")
## pegcetacoplan phase 2 (n = 7 C3G, low C3 typical; 48 weeks)
pop <- enrol(N, 3104, "C3G", c3_max = 77)
o <- sim_pop(pop, "Pegcetacoplan 1080 mg twice weekly", 336, times = c(0, 336))
s <- upcr_summary(o, 336, 3105)
chk("H17", "held-out", "Pegcetacoplan phase 2: mean serum C3 fold-rise at 48 weeks", "6", 3, 9,
    mean(o$C3[o$time == 336] / o$C3[o$time == 0]), "Dixon 2023")
chk("H18", "held-out", "Pegcetacoplan phase 2: sC5b-9 change at 48 weeks (%)", "-57.3", -80, -35, 100 * s$dsc5b9, "Dixon 2023")
chk("H19", "held-out", "Pegcetacoplan phase 2: UPCR change at 48 weeks (%)", "-50.9 (ITT, n = 7)", -75, -30, 100 * (s$gmr - 1), "Dixon 2023")
tx <- trial_tx(nh, 3106)
chk("H20", "held-out", "Allograft recurrence within 7 years (%)", "67 (Zand), 84 (Regunathan-Shenk)", 55, 90, 100 * tx$recur, "Zand 2014; Regunathan-Shenk 2019")
chk("H21", "held-out", "Median time to recurrence (months)", "28 (Zand); 14-15", 12, 36, tx$t_rec_med, "Zand 2014; Regunathan-Shenk 2019")
chk("H22", "held-out", "Graft failure among recurrences within 7 years (%)", "50", 30, 70, 100 * tx$gf_rec, "Zand 2014")
chk("H23", "held-out", "Iptacopan in recurrent grafts: median deposit score change at day 84", "-2.5", -4, -1, tx$dscore_ipt, "Wong 2023")
ac <- trial_accolade(N, 3108)
chk("H24", "held-out", "ACCOLADE: UPCR ratio avacopan/placebo at week 26", "no difference", 0.85, 1.15, ac$rel, "Bomback 2025")
chk("H25", "held-out", "ACCOLADE: difference in activity change avacopan - placebo (points of %)", "~0 (n.s.)", -10, 10, 100 * ac$dinf, "Bomback 2025")
ecr <- trial_ecu(N, 3109)
chk("H26", "held-out", "Eculizumab: global + partial clinical response (%)", "46 (12/26)", 27, 67, 100 * ecr$resp, "Le Quintrec 2018")
mm <- trial_mmf(N, 3110)
chk("H27", "held-out", "Steroids + MMF: remission at 12 months (%)", "79", 65, 90, 100 * mm$mmf["remission"], "Caravaca-Fontan 2020")
chk("H28", "held-out", "Conservative care: remission at 12 months (%)", "18", 8, 30, 100 * mm$cons["remission"], "Caravaca-Fontan 2020")
chk("H29", "held-out", "Steroids + MMF: complete remission, C3NeF+ minus genetic (points)", "> 0 (CR mostly autoantibody forms)", 5, 100,
    100 * (mm$mmf["cr_nef"] - mm$mmf["cr_gen"]), "Caravaca-Fontan 2020")
chk("H30", "held-out", "Kidney failure by 5 y: steroids + MMF (%)", "14", 5, 25, 100 * mm$mmf["kf5"], "Caravaca-Fontan 2020")
chk("H31", "held-out", "Kidney failure by 5 y: conservative (%)", "65", 45, 80, 100 * mm$cons["kf5"], "Caravaca-Fontan 2020")
chk("H32", "held-out", "ESKD by 28 months from diagnosis (%)", "29 (20/70)", 18, 40, 100 * nh$eskd28m, "Medjeral-Thomas 2014")

## ---------------- falsifiers ----------------
chk("X1", "falsifier", "Same patients: pegcetacoplan/iptacopan UPCR ratio at 6 months (<1)", "< 1", 0, 0.99,
    { a <- sim_pop(pop, "Pegcetacoplan 1080 mg twice weekly", 182, times = c(0, 182)); b2 <- sim_pop(pop, "Iptacopan 200 mg BID", 182, times = c(0, 182))
      exp(mean(log(a$UP[a$time == 182] / b2$UP[b2$time == 182]))) }, "VALIANT vs APPEAR (indirect)")
wd <- c3g_sim(ref, "Iptacopan 200 mg BID", days = 545, delta = 1, stop_at = 365)
chk("X2", "falsifier", "Iptacopan stopped at 1 y: UPCR 6 months later / on-drug UPCR (relapse)", "> 1.5", 1.5, 20, wd$UP[546] / wd$UP[366], "Nester 2024 (withdrawal rationale)")
chk("X3", "falsifier", "Eculizumab: sC5b-9 at 1 y (ng/mL; normalised)", "< 244", 0, 244, ec$SC5B9[2], "Bomback 2012")
av <- c3g_sim(ref, "Avacopan 30 mg BID", days = 365, delta = 365)
chk("X4", "falsifier", "Avacopan UPCR fall smaller than eculizumab's (ratio of UPCR at 1 y, avacopan/eculizumab)", "> 1", 1.0, 5, av$UP[2] / ec$UP[2], "ACCOLADE vs Le Quintrec")
chk("X5", "falsifier", "Higher fluid-phase dysregulation gives lower C3 (Spearman rho, D vs C3)", "< 0", -1, -0.5,
    cor(b$DRIVE, b$C3, method = "spearman"), "mass balance")

cal <- do.call(rbind, rows)
write.csv(cal, "c3g_calibration.csv", row.names = FALSE)
tab <- table(cal$group, cal$pass)
cat("\nSummary by group:\n"); print(tab)
cat(sprintf("\nTOTAL: %d/%d checks pass\n", sum(cal$pass == "PASS"), nrow(cal)))
cat(sprintf("elapsed %.1f min\n", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
