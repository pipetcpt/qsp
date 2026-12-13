## =============================================================================
##  bex_validation.R — calibration and validation checks for bex_mrgsolve_model.R (v2.0)
##  Run from bronchiectasis/:  Rscript bex_validation.R > bex_validation_output.txt
##  Writes bex_calibration.csv (one row per check).
##  Fitted parameters come from bex_fit.R (TRAINING population seed 11, n = 80).
##  Population checks below use an independent VALIDATION population (seed 2026, n = 200).
##  Check types: structural | pk | fitted | held-out | falsifier
## =============================================================================
if (!exists("bex")) source("bex_mrgsolve_model.R")
t_start <- Sys.time()
res <- list()
add <- function(id, type, check, model, lo, hi, source) {
  ok <- is.finite(model) && model >= lo && model <= hi
  res[[length(res) + 1]] <<- data.frame(id = id, type = type, check = check, model = signif(model, 4),
    lo = lo, hi = hi, pass = ok, source = source, stringsAsFactors = FALSE)
  cat(sprintf("%-4s %-10s %-84s %9.4g [%g, %g] %s\n", id, type, substr(check, 1, 84), model, lo, hi,
              ifelse(ok, "PASS", "MISS")))
}
N <- as.integer(Sys.getenv("BEX_N", "200")); SEED <- 2026
pt <- bex_typical()
pops <- list()
P <- function(trial) { if (is.null(pops[[trial]])) pops[[trial]] <<- bex_pop(N, trial, SEED); pops[[trial]] }
one <- function(ev, end, delta = 1 / 24, pat = pt, extra = list()) {
  pl <- modifyList(bex_params(), extra)
  m <- if (length(pl)) param(bex, pl) else bex
  as.data.frame(mrgsim(m, data = cbind(ID = 1, ev), idata = pat, end = end, delta = delta, obsonly = TRUE))
}
dose <- function(cmt, amt, ii = 0, addl = 0, time = 0) data.frame(time = time, amt = amt, cmt = cmt, evid = 1, ii = ii, addl = addl)
half_life <- function(t, c, a, b) { k <- t >= a & t <= b & c > 0; as.numeric(-log(2) / coef(lm(log(c[k]) ~ t[k]))[2]) }
st <- setdiff(names(init(bex)), c("DMG", "CUMH"))

## ------------------------------------------------------------------ structural
o <- bex_run("PBO", pt, 730, 1)
add("S1", "structural", "No drug (typical patient), 2 y: max relative drift of the 23 non-cumulative states",
    max(abs(unlist(o[nrow(o), st]) - unlist(o[1, st]))), 0, 1e-8, "internal")
xp <- bex_pop(50, "ASPEN", 7); xo <- bex_sim("PBO", xp, 730, 365)
d0 <- xo[xo$time == 0, st]; d1 <- xo[xo$time == 730, st]
add("S2", "structural", "No drug, 50 heterogeneous patients, 2 y: max drift", max(abs(as.matrix(d1) - as.matrix(d0))), 0, 1e-8, "internal")
add("S3", "structural", "No drug: expected exacerbations over 1 y equal LAM0 (relative error)",
    abs(o$CUMH[o$time == 365] / pt$LAM0 - 1), 0, 1e-6, "internal")
add("S4", "structural", "No drug: FEV1 decline over 1 y equals DECL (mL, relative error)",
    abs(-1000 * o$FEV1D[o$time == 365] / pt$DECL - 1), 0, 1e-4, "internal")
ext <- data.frame(ID = 1:3, PA = c(1, 0, 1), B0L = c(9, 4, 7), NE0 = c(100, 0.5, 10), IL80 = c(100, 2, 20),
                  LAM0 = c(6, 0.3, 2), FEV10 = c(0.7, 3.2, 1.8), DECL = c(120, 26, 55), FDNA = c(1, 0, 0.2),
                  ETAAZ = c(1, -1, 0), ETABR = c(1, -1, 0))
mins <- c(); bad <- 0
for (k in bex_regimens$key) {
  r <- bex_sim(k, ext, if (grepl("^EXAC", k)) 60 else 364, 1)
  v <- as.matrix(r[, intersect(names(init(bex)), names(r))]); bad <- bad + sum(!is.finite(v)); mins <- c(mins, min(v))
}
add("S5", "structural", "16 regimens x 3 extreme patients: number of non-finite values", bad, 0, 0, "internal")
add("S6", "structural", "16 regimens x 3 extreme patients: most negative state value", min(mins), -1e-6, Inf, "internal")
r <- bex_run("AZ_BRN25", pt, 364, 1)
add("S7", "structural", "Hazard never falls below the airway-independent share HV (min HR, strongest regimen)", min(r$HRX), 0.2, 1, "internal")

## ------------------------------------------------------------------ PK
r <- one(dose("AZG", 500), 10, 1 / 48)
add("P1", "pk", "Azithromycin 500 mg single dose: plasma Cmax (mg/L)", max(r$CAZP), 0.3, 0.5, "Foulds 1990: 0.4 mg/L")
add("P2", "pk", "Azithromycin terminal half-life, days 4-10 (h)", 24 * half_life(r$time, r$CAZP, 4, 10), 50, 90, "label ~68 h")
r <- one(dose("BRG", 10, 1, 41), 42, 1 / 48)
k <- r$time >= 41 & r$time <= 42
add("P3", "pk", "Brensocatib 10 mg qd steady-state AUCtau (ng.h/mL)", 24 * sum(diff(r$time[k]) * (head(r$CBR[k], -1) + tail(r$CBR[k], -1)) / 2), 1400, 2200, "Chalmers 2022: 1760")
r <- one(dose("BRG", 25, 1, 41), 42, 1 / 48); k <- r$time >= 41 & r$time <= 42
add("P4", "pk", "Brensocatib 25 mg qd steady-state AUCtau (ng.h/mL)", 24 * sum(diff(r$time[k]) * (head(r$CBR[k], -1) + tail(r$CBR[k], -1)) / 2), 3600, 5500, "Chalmers 2022: 4540")
add("P5", "pk", "Brensocatib 25 mg qd steady-state Cmin (ng/mL)", min(r$CBR[k]), 100, 180, "Chalmers 2022: 140")
add("P6", "pk", "Brensocatib 25 mg qd steady-state Tmax (h)", 24 * (r$time[k][which.max(r$CBR[k])] - 41), 0.5, 2.5, "Chalmers 2022: 1.3 h")
tp <- param(bex, bex_reg_par("TIS28"))$FDEP
r <- one(rbind(dose("ABL", 300 * tp), dose("TOBC", 0.117 * 300)), 1, 1 / 96)
add("P7", "pk", "Tobramycin 300 mg inhaled: sputum Cmax (mg/L)", max(r$CSPU), 900, 1600, "Geller 2002: 1237 ug/g")
add("P8", "pk", "Tobramycin 300 mg inhaled: serum at 1 h (mg/L)", approx(r$time, r$CTOB, 1 / 24)$y, 0.6, 1.3, "Geller 2002: 0.95")
r <- one(dose("CPG", 500), 1, 1 / 96)
add("P9", "pk", "Ciprofloxacin 500 mg oral: Cmax (mg/L)", max(r$CCIP), 1.5, 3.2, "label ~2.4 mg/L")
add("P10", "pk", "Ciprofloxacin half-life (h)", 24 * half_life(r$time, r$CCIP, 0.3, 1), 3.5, 5, "label ~4 h")

## ------------------------------------------------------------------ fitted (reproduced on the validation population)
f <- bex_fit
g <- bex_run("PBO", pt, 600, 600, extra = list(KXB = 0.3)); g <- g[g$time == 600, ]
add("C1", "fitted", "Load-risk gradient: exacerbation risk per log10 CFU/mL (sustained clearance change)", g$HRX^(1 / (g$LOGCFU - pt$B0L)), 1.11, 1.29, "Chalmers 2012: OR 1.20 (1.11-1.29)")
t1 <- bex_trial("CMS", P("PROMIS"), 364)
t2 <- bex_trial("BRN10", P("ASPEN"), 364)
add("C2", "fitted", "ASPEN: brensocatib 10 mg rate ratio", t2$RR, 0.74, 0.84, "Chalmers 2025: 0.79")
t3 <- bex_trial("AZ500TIW", P("EMBRACE"), 182)
add("C3", "fitted", "EMBRACE: azithromycin 500 mg 3x/wk rate ratio (6 mo)", t3$RR, 0.33, 0.43, "Wong 2012: 0.38 (0.26-0.54)")
t4 <- bex_trial("TIS28", P("TIS"), 28)
add("C4", "fitted", "Tobramycin inhalation, day 28: P. aeruginosa density vs placebo (log10)", t4$dlog, -4.54, -1.74, "Barker 2000 -4.54; Guan 2023 -1.74")

## ------------------------------------------------------------------ held-out: macrolides
tb <- bex_trial("AZ250QD", P("BAT"), 364)
add("H1", "held-out", "BAT: share with >= 1 exacerbation, azithromycin 250 mg daily", 1 - tb$free_a, 0.35, 0.57, "Altenburg 2013: 46 %")
add("H2", "held-out", "BAT: share with >= 1 exacerbation, placebo", 1 - tb$free_b, 0.70, 0.88, "Altenburg 2013: 80 %")
ti <- bex_trial("AZ250QD", P("IPD"), 364)
add("H3", "held-out", "Macrolide IPD meta-analysis: rate ratio, all patients", ti$RR, 0.36, 0.66, "Chalmers 2019: 0.49")
pa <- P("IPD")$PA == 1
add("H4", "held-out", "Macrolide IPD: rate ratio, P. aeruginosa subgroup", bex_trial("AZ250QD", P("IPD"), 364, subset = pa)$RR, 0.18, 0.72, "Chalmers 2019: 0.36")
add("H5", "held-out", "Macrolide IPD: FEV1 difference at 1 y (mL)", ti$dFEV1_mL, -22, 112, "Chalmers 2019: +67 (n.s.)")
add("H6", "held-out", "Azithromycin 250 mg 3x/wk vs 250 mg daily: rate ratio relative to daily", bex_trial("AZ250TIW", P("IPD"), 364)$RR / ti$RR, 1.0, 1.6, "lower weekly dose -> smaller effect")

## ------------------------------------------------------------------ held-out: brensocatib
t25 <- bex_trial("BRN25", P("ASPEN"), 364)
add("H7", "held-out", "ASPEN: brensocatib 25 mg rate ratio", t25$RR, 0.69, 0.94, "Chalmers 2025: 0.81")
add("H8", "held-out", "ASPEN: 25 mg / 10 mg rate-ratio ratio (flat dose-response)", t25$RR / t2$RR, 0.88, 1.15, "Chalmers 2025: 0.81/0.79")
add("H9", "held-out", "ASPEN: exacerbation-free at week 52, placebo", t2$free_b, 0.35, 0.46, "Chalmers 2025: 40.3 %")
add("H10", "held-out", "ASPEN: exacerbation-free at week 52, brensocatib 10 mg", t2$free_a, 0.43, 0.54, "Chalmers 2025: 48.5 %")
add("H11", "held-out", "ASPEN: FEV1 change at week 52, placebo (mL)", t2$fev1_b_mL, -80, -45, "Chalmers 2025: -62")
add("H12", "held-out", "ASPEN: FEV1 vs placebo, 10 mg (mL)", t2$dFEV1_mL, -14, 37, "Chalmers 2025: +11 (n.s.)")
add("H13", "held-out", "ASPEN: FEV1 vs placebo, 25 mg (mL)", t25$dFEV1_mL, 11, 65, "Chalmers 2025: +38")
add("H14", "held-out", "WILLOW: brensocatib 10 mg rate ratio (24 wk)", bex_trial("BRN10", P("WILLOW"), 168)$RR, 0.42, 0.98, "Chalmers 2020: 0.64")
add("H15", "held-out", "WILLOW: brensocatib 25 mg rate ratio (24 wk)", bex_trial("BRN25", P("WILLOW"), 168)$RR, 0.50, 1.13, "Chalmers 2020: 0.75")

## ------------------------------------------------------------------ held-out: inhaled antibiotics
add("H25", "held-out", "PROMIS-I: inhaled colistimethate 1 MIU bid rate ratio", t1$RR, 0.46, 0.82, "Haworth 2024: 0.61 (0.46-0.82)")
r1 <- bex_trial("CIP14", P("RESPIRE1"), 336)$RR
add("H16", "held-out", "RESPIRE 1: ciprofloxacin DPI 14 d on/off rate ratio", r1, 0.40, 0.91, "De Soyza 2018: 0.61 (97.5 % CI 0.40-0.91)")
r2 <- bex_trial("CIP14", P("RESPIRE2"), 336)$RR
add("H17", "held-out", "RESPIRE 2: ciprofloxacin DPI 14 d on/off rate ratio", r2, 0.59, 1.17, "Aksamit 2018: 0.83")
r3 <- bex_trial("CIP28", P("RESPIRE2"), 336)$RR
add("H18", "held-out", "RESPIRE 2: ciprofloxacin DPI 28 d on/off rate ratio", r3, 0.30, 1.02, "Aksamit 2018: 0.55")
rt <- bex_trial("TIS28", P("PROMIS"), 364)$RR
add("H19", "held-out", "Inhaled-antibiotic meta-analysis: mean rate ratio of 4 regimens", mean(c(r1, r2, r3, rt, t1$RR)), 0.67, 0.97, "Laska 2019: 0.81")
dl <- c(t4$dlog, bex_trial("CMS", P("TIS"), 28)$dlog, bex_trial("CIP14", P("TIS"), 14)$dlog)
add("H20", "held-out", "Inhaled-antibiotic meta-analysis: mean change in density at end of a cycle (log10)", mean(dl), -3.2, -1.45, "Laska 2019: -2.32")

## ------------------------------------------------------------------ held-out: mucoactives
add("H21", "held-out", "Mannitol 400 mg bid: rate ratio (52 wk)", bex_trial("MANN", P("MANNITOL"), 364)$RR, 0.78, 1.05, "Bilton 2014: 0.92 (n.s.)")
td <- bex_trial("DNASE", P("RHDNASE"), 168)
add("H22", "held-out", "rhDNase in idiopathic (non-CF) bronchiectasis: rate ratio > 1", td$RR, 1.0, 2.0, "O'Donnell 1998: more exacerbations")
add("H23", "held-out", "rhDNase in non-CF bronchiectasis: FEV1 vs placebo at 24 wk (mL) < 0", td$dFEV1_mL, -200, 0, "O'Donnell 1998: greater FEV1 decline")
cf <- P("RHDNASE"); cf$FDNA <- 1
add("H24", "held-out", "Same rhDNase parameters with DNA-rich (CF-like) sputum, FDNA = 1: rate ratio", bex_trial("DNASE", cf, 168)$RR, 0.55, 0.95, "Fuchs 1994: ~0.7 (CF)")

## ------------------------------------------------------------------ held-out: biomarkers and mechanism
r <- one(dose("BRG", 40, 1, 59), 60, 0.5)
add("B1", "held-out", "Brensocatib 40 mg qd: NSP content of released neutrophils, reduction at day 28 (%)", 100 * (1 - r$T3[r$time == 28]), 50, 80, "Palmer 2018: > 50 % at 40 mg")
red <- 1 - r$T3; t90 <- r$time[which(red >= 0.9 * red[r$time == 60])[1]]
add("B2", "held-out", "Brensocatib: time to 90 % of steady NSP reduction (d)", t90, 18, 35, "Palmer 2018: ~25 d")
e0 <- bex_run("EXAC", pt, 28, 1); e1 <- bex_run("EXAC_CIP", pt, 28, 1)
add("B3", "held-out", "Exacerbation: peak rise in sputum NE (fold)", max(e0$NEA) / pt$NE0, 1.5, 6, "Chalmers 2017: NE rises at exacerbation")
add("B4", "held-out", "Exacerbation + ciprofloxacin 14 d: bacterial load at day 14 vs no antibiotic (log10)", e1$LOGCFU[e1$time == 14] - e0$LOGCFU[e0$time == 14], -4, -0.5, "Chalmers 2012: antibiotics lower load")
add("B5", "held-out", "Exacerbation + ciprofloxacin 14 d: NE ratio at day 14 vs no antibiotic", e1$NEA[e1$time == 14] / e0$NEA[e0$time == 14], 0.1, 0.8, "Chalmers 2017: NE responsive to antibiotics")
az <- bex_run("AZ250QD", pt, 364, 7)
add("B6", "held-out", "Azithromycin 250 mg daily, 12 mo: sputum NE ratio (NET/neutrophil burden down)", az$NE[az$time == 364], 0.3, 0.9, "Keir 2021: azithromycin lowers sputum NETs")

## ------------------------------------------------------------------ falsifiers
add("F1", "falsifier", "Azithromycin with EMAZ = 0: rate ratio", bex_trial("AZ250QD", P("IPD"), 364, extra = list(EMAZ = 0))$RR, 0.999, 1.001, "internal")
add("F2", "falsifier", "Inhaled antibiotic with KMAX = 0: rate ratio", bex_trial("CMS", P("PROMIS"), 364, extra = list(KMAX = 0))$RR, 0.999, 1.001, "internal")
add("F3", "falsifier", "Placebo arm: FEV1 change at 1 y equals -DECL (mL, mean abs error)",
    mean(abs(1000 * t2$b$FEV1D[t2$b$time == 364] + P("ASPEN")$DECL)), 0, 0.5, "internal")
tc <- bex_trial("AZ_TIS", P("PROMIS"), 364)$RR
add("F4", "falsifier", "Azithromycin + tobramycin is better than either alone (RR combo - min single)",
    tc - min(rt, bex_trial("AZ250QD", P("PROMIS"), 364)$RR), -1, -0.01, "additive mechanisms")

cal <- do.call(rbind, res)
write.csv(cal, "bex_calibration.csv", row.names = FALSE)
cat("\nSummary by type:\n"); print(table(cal$type, cal$pass))
cat(sprintf("\nTOTAL %d/%d checks pass   (elapsed %.1f min)\n", sum(cal$pass), nrow(cal),
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
