## CHC QSP v2 — validation: numerics, PK, calibration checks (C) and held-out trial anchors (T).
## Writes HCV_validation_output.txt and HCV_validation_anchors.csv.
## Run from the model directory: Rscript HCV_validate.R   (~10 min)
source("HCV_mrgsolve_model.R")
N <- 400
A <- list()
add <- function(id, type, qty, src, model, target, lo, hi) {
  hit <- !is.na(model) && model >= lo && model <= hi
  A[[length(A) + 1]] <<- data.frame(ID = id, Type = type, Quantity = qty, Source = src,
    Model = signif(model, 3), Target = target, Window = sprintf("%s to %s", signif(lo, 3), signif(hi, 3)),
    Result = ifelse(hit, "HIT", "MISS"))
  cat(sprintf("[%s] %-4s %-64s model %-9s target %-9s %s\n", ifelse(hit, "HIT ", "MISS"), id, qty,
              signif(model, 3), target, src))
}
## SVR window: the trial's 95 % CI widened by the model's own Monte-Carlo SE, at least +-4 points
sw <- function(t, lo = NULL, hi = NULL) {
  se <- sqrt(t * (1 - t) / N)
  c(max(0, min(if (is.null(lo)) t - 0.04 else lo, t - 0.04) - 2 * se),
    min(1, max(if (is.null(hi)) t + 0.04 else hi, t + 0.04) + 2 * se))
}
svr <- function(arm, wk, cohort, seed = 7, mod_pop = NULL) {
  p <- hcv_pop(N, cohort, seed = seed)
  if (!is.null(mod_pop)) p <- mod_pop(p)
  e <- wk * 7 + 84
  hcv_svr(hcv_run(p, hcv_regimen(arm, wk), end = e, delta = e), wk * 7)
}
S <- function(id, qty, src, arm, wk, cohort, t, lo = NULL, hi = NULL, type = "T", mod_pop = NULL) {
  w <- sw(t, lo, hi); add(id, type, qty, src, svr(arm, wk, cohort, mod_pop = mod_pop), t, w[1], w[2])
}

sink("HCV_validation_output.txt", split = TRUE)
cat("CHC QSP v2 validation —", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n")
cat("mrgsolve", as.character(packageVersion("mrgsolve")), "|", R.version.string, "| N =", N, "per arm (seed 7, not the calibration seed)\n\n")

## ---------------- Numerics ----------------
cat("== Numerics\n")
st <- c("T", "I", "W", "V", "ALT", "HSC")
u <- hcv_run(hcv_pop(60, "ion1", seed = 3), hcv_regimen("none"), end = 3650, delta = 3650)
a0 <- as.matrix(hcv_at(u, 0)[, st]); a1 <- as.matrix(hcv_at(u, 3650)[, st])
add("N1", "N", "Untreated 10-y max relative drift, 6 disease states", "exact SS",
    max(abs(a1 - a0) / (abs(a0) + 1e-9)), "<1e-5", 0, 1e-5)
p <- hcv_pop(100, "ion3", seed = 4)
o1 <- hcv_run(p, hcv_regimen("LDV/SOF", 8), end = 140, delta = 1)
o2 <- hcv_run(p, hcv_regimen("LDV/SOF", 8), end = 140, delta = 1, rtol = 1e-6, atol = 1e-4)
add("N2", "N", "Tolerance sensitivity: SVR12 difference (rtol 1e-8 vs 1e-6)", "solver",
    abs(hcv_svr(o1, 56) - hcv_svr(o2, 56)), "<=0.02", 0, 0.02)
add("N3", "N", "Hepatocyte occupancy T + I/NHEP never exceeds 1 (max)", "bounded",
    max(o1$T + o1$I / 2e11), "<=1", 0, 1)

## ---------------- PK ----------------
cat("\n== PK (steady state, day 83-84)\n")
pk <- function(arm, v) {
  o <- hcv_run(data.frame(ID = 1), hcv_regimen(arm, 12), end = 85, delta = 1 / 96)
  d <- o[o$time >= 83 - 1e-9 & o$time <= 84 + 1e-9, ]
  sum(diff(d$time) * 24 * (head(d[[v]], -1) + tail(d[[v]], -1)) / 2)
}
add("P1", "PK", "GS-331007 AUCtau (ng.h/mL)", "Kirby 2015 / label", pk("LDV/SOF", "C_GS"), 13000, 11700, 14300)
add("P2", "PK", "Ledipasvir AUCtau (ng.h/mL)", "German 2016 / label", pk("LDV/SOF", "C_LDV"), 7290, 6560, 8020)
add("P3", "PK", "Velpatasvir AUCtau (ng.h/mL)", "Mogalian 2018 / label", pk("SOF/VEL", "C_VEL"), 2970, 2670, 3270)
add("P4", "PK", "Glecaprevir AUC24 (ng.h/mL)", "Gane 2019 / label", pk("GLE/PIB", "C_GLE"), 4800, 4320, 5280)
add("P5", "PK", "Pibrentasvir AUC24 (ng.h/mL)", "Gane 2019 / label", pk("GLE/PIB", "C_PIB"), 1430, 1290, 1570)
o <- hcv_run(data.frame(ID = 1), hcv_regimen("PEG+RBV", 12), end = 84, delta = 1)
add("P6", "PK", "Ribavirin Css (ug/mL), 1100 mg/d", "Jen 2000 CL/F", tail(o$C_RBV, 1), 2.5, 2.0, 3.1)

## ---------------- Calibration checks (fitted targets, independent seed) ----------------
cat("\n== Calibration targets (re-simulated with a new seed)\n")
S("C1", "ION-3 LDV/SOF 8 wk SVR12", "Kowdley 2014", "LDV/SOF", 8, "ion3", 0.94, 0.90, 0.97, "C")
S("T0", "ELECTRON LDV/SOF+RBV 6 wk SVR12 (17/25; 95 % CI ~46-85 %)", "Gane 2014", "LDV/SOF+RBV", 6, "electron", 0.68, 0.46, 0.85, "T")
S("C3", "FISSION SOF+RBV 12 wk GT2 SVR12", "Lawitz 2013", "SOF+RBV", 12, "gt2", 0.97, type = "C")
S("C4", "FISSION SOF+RBV 12 wk GT3 SVR12", "Lawitz 2013", "SOF+RBV", 12, "gt3", 0.56, type = "C")
S("C5", "Peg-IFN-a2a + RBV 48 wk GT1 SVR", "Fried 2002", "PEG+RBV", 48, "gt1_pr", 0.46, type = "C")
S("C6", "Peg-IFN-a2a alone 48 wk GT1 SVR", "Fried 2002", "PEG", 48, "gt1_pr", 0.21, type = "C")
S("C7", "Peg-IFN + RBV 48 wk GT2/3 SVR", "Manns 2001", "PEG+RBV", 48, "gt23_pr", 0.80, type = "C")

## ---------------- Held-out trial anchors ----------------
cat("\n== Held-out SVR anchors\n")
S("T1", "ION-1 LDV/SOF 12 wk SVR12 (16 % cirrhosis)", "Afdhal 2014", "LDV/SOF", 12, "ion1", 0.99, 0.96, 1)
S("T2", "ION-3 LDV/SOF 12 wk SVR12", "Kowdley 2014", "LDV/SOF", 12, "ion3", 0.95, 0.92, 0.98)
S("T3", "ELECTRON LDV/SOF+RBV 12 wk SVR12 (25/25)", "Gane 2014", "LDV/SOF+RBV", 12, "electron", 1.00, 0.86, 1)
S("T4", "ASTRAL-1 SOF/VEL 12 wk SVR12", "Feld 2015", "SOF/VEL", 12, "astral1", 0.99, 0.98, 1)
S("T5", "ASTRAL-2 SOF/VEL 12 wk GT2 SVR12", "Foster 2015", "SOF/VEL", 12, "gt2", 0.99, 0.96, 1)
S("T6", "ASTRAL-2 SOF+RBV 12 wk GT2 SVR12", "Foster 2015", "SOF+RBV", 12, "gt2", 0.94, 0.88, 0.97)
S("T7", "ASTRAL-3 SOF/VEL 12 wk GT3 SVR12", "Foster 2015", "SOF/VEL", 12, "gt3", 0.95, 0.92, 0.98)
S("T8", "ASTRAL-3 SOF+RBV 24 wk GT3 SVR12", "Foster 2015", "SOF+RBV", 24, "gt3", 0.80, 0.75, 0.85)
S("T9", "ENDURANCE-1 G/P 8 wk GT1 SVR12", "Zeuzem 2018", "GLE/PIB", 8, "endurance1", 0.991, 0.98, 1)
S("T10", "ENDURANCE-3 G/P 12 wk GT3 SVR12", "Zeuzem 2018", "GLE/PIB", 12, "gt3_nc", 0.95, 0.93, 0.98)
S("T11", "ENDURANCE-3 G/P 8 wk GT3 SVR12", "Zeuzem 2018", "GLE/PIB", 8, "gt3_nc", 0.95, 0.91, 0.98)
S("T12", "EXPEDITION-1 G/P 12 wk, compensated cirrhosis", "Forns 2017", "GLE/PIB", 12, "astral1", 0.99, 0.98, 1,
  mod_pop = function(p) { p$GT[p$GT == 4] <- 1; p$F0 <- 4; p$CIRR <- 1; p })
S("T13", "LDV/SOF 12 wk GT3 naive SVR12 (16/25)", "Gane 2015", "LDV/SOF", 12, "gt3", 0.64, 0.43, 0.82)
S("T14", "LDV/SOF+RBV 12 wk GT3 naive SVR12 (26/26)", "Gane 2015", "LDV/SOF+RBV", 12, "gt3", 1.00, 0.87, 1)
S("T15", "NEUTRINO SOF+Peg-IFN+RBV 12 wk SVR12", "Lawitz 2013", "SOF+PEG+RBV", 12, "neutrino", 0.90, 0.87, 0.93)
S("T16", "FISSION Peg-IFN+RBV 24 wk GT2/3 SVR12", "Lawitz 2013", "PEG+RBV", 24, "gt23_pr", 0.67, 0.61, 0.73)
S("T17", "Peg-IFN-a2b + RBV 48 wk GT1 SVR", "Manns 2001", "PEG+RBV", 48, "gt1_pr", 0.42, 0.37, 0.47)
S("T18", "Peg-IFN-a2a + RBV GT1 high viral load SVR", "Fried 2002", "PEG+RBV", 48, "gt1_pr_hi", 0.41, 0.35, 0.47)
## NS5A RAS effect (GT3 Y93H) under SOF/VEL
p <- hcv_pop(N, "gt3", seed = 8); p$RAS <- rep(0:1, length.out = N)
o <- hcv_at(hcv_run(p, hcv_regimen("SOF/VEL", 12), end = 168, delta = 168), 168)
add("T19", "T", "ASTRAL-3 SOF/VEL GT3: SVR with minus without NS5A RAS (pts)", "Hezode 2018",
    mean(o$CURED[o$RAS == 1]) - mean(o$CURED[o$RAS == 0]), "-0.05", -0.15, 0)

## ---------------- Monotherapy viral kinetics ----------------
cat("\n== Monotherapy 3-day dose ranging (median maximal decline, days 0-14)\n")
mono <- function(arm, dose_arg) {
  p <- hcv_pop(200, "electron", seed = 9); p$RAS <- 0
  reg <- do.call(hcv_regimen, c(list(arm = arm, weeks = 3 / 7), dose_arg))
  o <- hcv_run(p, reg, end = 14, delta = 0.25)
  d <- o %>% group_by(ID) %>% summarise(dec = min(LOGV) - first(LOGV))
  -median(d$dec)
}
add("T20", "T", "Ledipasvir 30 mg x3 d: max HCV RNA decline (log10)", "Lawitz 2012", mono("LDV", list(ldv_mg = 30)), 3.3, 2.8, 3.8)
add("T21", "T", "Ledipasvir 1 mg x3 d: max HCV RNA decline (log10)", "Lawitz 2012", mono("LDV", list(ldv_mg = 1)), 2.3, 1.8, 2.8)
add("T22", "T", "Velpatasvir 150 mg x3 d: max decline GT1 (log10)", "Lawitz 2016", mono("VEL", list(vel_mg = 150)), ">=3.3", 3.3, 5.5)

## ---------------- Liver natural history and outcomes ----------------
cat("\n== Fibrosis and HCC\n")
pn <- hcv_pop(N, "natural", seed = 10)
on <- hcv_run(pn, hcv_regimen("none"), end = 18250, delta = 365)
f20 <- hcv_at(on, 7300); f50 <- hcv_at(on, 18250)
add("C8", "C", "Median fibrosis progression (Metavir units/y, 20 y from F0)", "Poynard 1997", median(f20$FIB / 20), 0.133, 0.125, 0.143)
add("T23", "T", "Cirrhosis (F >= 4) within 20 y of infection", "Poynard 1997", mean(f20$FIB >= 4), 0.33, 0.25, 0.41)
add("T24", "T", "No cirrhosis by 50 y", "Poynard 1997", mean(f50$FIB < 4), 0.31, 0.20, 0.42)
add("T25", "T", "Median time to cirrhosis (y)", "Poynard 1997",
    { tt <- on %>% group_by(ID) %>% summarise(t = ifelse(any(FIB >= 4), min(time[FIB >= 4]), Inf)); median(tt$t) / 365 }, 30, 25, 35)
pc <- hcv_pop(N, "gt2", seed = 11); pc$F0 <- 4; pc$CIRR <- 1
oc <- hcv_at(hcv_run(pc, hcv_regimen("SOF/VEL", 12), end = 84 + 1855, delta = 84 + 1855), 84 + 1855)
oc <- oc[oc$CURED > 0.5, ]
add("C9", "C", "Cirrhosis regression (F < 3.5) 61 months after SVR", "DAmbrosio 2012", mean(oc$FIB < 3.5), 0.61, 0.45, 0.76)
pa <- hcv_pop(N, "advanced", seed = 12)
nsv <- hcv_at(hcv_run(pa, hcv_regimen("none"), end = 3650, delta = 3650), 3650)
sv  <- hcv_at(hcv_run(pa, hcv_regimen("SOF/VEL", 12), end = 3650, delta = 3650), 3650)
sv <- sv[sv$CURED > 0.5, ]
add("C10", "C", "10-y HCC, advanced fibrosis, no SVR", "van der Meer 2012", mean(nsv$PHCC), 0.218, 0.166, 0.270)
add("T26", "T", "10-y HCC, advanced fibrosis, after SVR", "van der Meer 2012", mean(sv$PHCC), 0.051, 0.013, 0.089)
add("T27", "T", "HCC risk ratio SVR vs no SVR (10-y cumulative), advanced", "Morgan 2013", mean(sv$PHCC) / mean(nsv$PHCC), 0.23, 0.16, 0.35)

## ---------------- Scenario summary ----------------
cat("\n== Scenario summary (N = 200 each)\n")
sc <- hcv_scenarios()
tab <- do.call(rbind, lapply(names(sc), function(nm) {
  s <- sc[[nm]]; p <- hcv_pop(200, s$cohort, seed = 13); eot <- s$weeks * 7
  o <- hcv_run(p, hcv_regimen(s$arm, s$weeks), end = eot + 84, delta = 7)
  w4 <- hcv_at(o, 28); e <- hcv_at(o, eot); f <- hcv_at(o, eot + 84)
  data.frame(Scenario = nm, Cohort = s$cohort, RNA_lt15_wk4 = mean(w4$V < 15), Cured_EOT = mean(e$CURED),
             SVR12 = if (s$arm == "none") 0 else hcv_svr(o, eot), ALT_norm_EOT = mean(e$ALT < 40),
             median_ALT_wk12_post = median(f$ALT))
}))
print(tab, digits = 3, row.names = FALSE)

AN <- do.call(rbind, A)
write.csv(AN, "HCV_validation_anchors.csv", row.names = FALSE)
cat(sprintf("\nOverall %d/%d | numerics+PK %d/%d | calibration %d/%d | held-out %d/%d\n",
            sum(AN$Result == "HIT"), nrow(AN),
            sum(AN$Result == "HIT" & AN$Type %in% c("N", "PK")), sum(AN$Type %in% c("N", "PK")),
            sum(AN$Result == "HIT" & AN$Type == "C"), sum(AN$Type == "C"),
            sum(AN$Result == "HIT" & AN$Type == "T"), sum(AN$Type == "T")))
sink()
