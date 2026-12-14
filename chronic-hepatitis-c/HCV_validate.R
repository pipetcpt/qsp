## HCV QSP v2 — calibration and validation
## Run from the model directory:  Rscript HCV_validate.R
## Writes HCV_validation_output.txt and HCV_validation_anchors.csv.
## Each fitted parameter is fitted to ONE target (C rows); T rows are held out.
suppressPackageStartupMessages(source("HCV_mrgsolve_model.R"))

NPOP <- 600
options(hcv.cores = max(1, parallel::detectCores() - 0))
## Fitted values live in $PARAM of HCV_mrgsolve_model.R. Re-fit with  --fit=ALL  or  --fit=RHO,LSOF,...
fa <- grep("^--fit=", commandArgs(TRUE), value = TRUE)
FITSEL <- if (length(fa)) strsplit(sub("^--fit=", "", fa), ",")[[1]] else character(0)
fitp <- function(nm) "ALL" %in% FITSEL || nm %in% FITSEL
sink("HCV_validation_output.txt", split = TRUE)
cat("HCV QSP v2 validation —", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n")
cat("mrgsolve", as.character(packageVersion("mrgsolve")), "| N per arm =", NPOP, "\n\n")

anch <- list()
add <- function(id, type, what, model, target, lo, hi, src) {
  res <- if (model >= lo && model <= hi) "HIT" else "MISS"
  anch[[length(anch) + 1]] <<- data.frame(ID = id, Type = type, Quantity = what,
    Model = signif(model, 3), Target = target, Accept_lo = lo, Accept_hi = hi, Result = res, Source = src)
  cat(sprintf("%-4s %-3s %-62s model %8.3g  target %-8s [%g, %g]  %s\n", id, type, what, model, target, lo, hi, res))
}

## ---- cohorts (trial-like) --------------------------------------------------
coh <- function(...) hcv_pop(NPOP, ...)
svr <- function(mod, pat, drugs, wk) mean(hcv_svr(pat, drugs, wk, mod = mod)$SVR)
P_ION3   <- coh(gt = 1, cirr = 0, seed = 11)             # Kowdley 2014: no cirrhosis
P_ION1   <- coh(gt = 1, cirr = 0.16, seed = 12)          # Afdhal 2014: 16 % cirrhosis
P_FIS2   <- coh(gt = 2, cirr = 0.20, seed = 13)          # Lawitz 2013 FISSION
P_FIS3   <- coh(gt = 3, cirr = 0.20, seed = 14)
P_AST3   <- coh(gt = 3, cirr = 0.30, seed = 15)          # Foster 2015 ASTRAL-3
P_AST1   <- coh(gt = 1, cirr = 0.19, seed = 16)          # Feld 2015 ASTRAL-1
P_AST4   <- coh(gt = 1, decomp = TRUE, seed = 17)        # Curry 2015 ASTRAL-4
P_FRIED1 <- coh(gt = 1, cirr = 0.12, seed = 18)          # Fried 2002
P_FRIED23 <- coh(gt = 2, cirr = 0.12, seed = 19)
P_END1   <- coh(gt = 1, cirr = 0, seed = 20)             # Zeuzem 2018 ENDURANCE-1
P_END3   <- coh(gt = 3, cirr = 0, seed = 21)             # ENDURANCE-3
P_EXP1   <- coh(gt = 1, cirr = 1, seed = 22)             # Forns 2017 EXPEDITION-1
P_HAD1   <- coh(gt = 1, cirr = 0.12, seed = 23)          # Hadziyannis 2004

mod <- hcv_mod
fit1 <- function(par, lo, hi, f, target, tol = 0.004) {
  g <- function(x) f(param(mod, setNames(list(x), par))) - target
  glo <- g(lo); ghi <- g(hi)
  if (sign(glo) == sign(ghi)) { cat("  [fit", par, "bracket fails:", glo, ghi, "]\n"); return(param(mod)[[par]]) }
  for (k in 1:14) {
    m <- (lo + hi) / 2; gm <- g(m)
    if (abs(gm) < tol || (hi - lo) / abs(m) < 1e-3) break
    if (sign(gm) == sign(glo)) { lo <- m; glo <- gm } else { hi <- m; ghi <- gm }
  }
  cat(sprintf("  fitted %-6s = %.4g  (target %.3f, model %.3f)\n", par, m, target, gm + target))
  m
}

## ---- 1. numerics --------------------------------------------------------------
cat("== 1. Numerics ==\n")
dr <- hcv_untreated_drift(10)
add("N1", "N", "Untreated 10-y max relative drift (T, I, V, ALT, A, Hb)", max(dr), "0", 0, 1e-6, "steady state by construction")
p1 <- P_ION3[1:100, ]
s_a <- hcv_svr(p1, c("SOF", "LDV"), 8)
s_b <- hcv_svr(p1, c("SOF", "LDV"), 8, mod = update(mod, rtol = 1e-6, atol = 1e-25))
add("N2", "N", "SVR classification changes, rtol 1e-9 vs 1e-6 (100 pts)", sum(s_a$SVR != s_b$SVR), "0", 0, 1, "solver check")

## ---- 2. PK vs label --------------------------------------------------------
cat("\n== 2. PK (steady state, day 20-21) ==\n")
pk <- hcv_run(data.frame(ID = 1, LV0 = 6.4, FI0 = 0.1), c("SOF", "LDV", "GLE", "PIB", "RBV", "PEG"), 48, end = 196, delta = 1 / 48)
pv <- hcv_run(data.frame(ID = 1, LV0 = 6.4, FI0 = 0.1), "VEL", 4, end = 28, delta = 1 / 48)
ssm <- function(d, col) { x <- d[d$time >= 20 & d$time < 21, ]; c(max(x[[col]]), sum(x[[col]]) / 48 * 24) }
pkt <- rbind(GS331007 = c(ssm(pk, "C_GS7"), 707, 12000), LDV = c(ssm(pk, "C_LDV"), 323, 7290),
             VEL = c(ssm(pv, "C_VEL"), 259, 2970), GLE = c(ssm(pk, "C_GLE"), 597, 4800), PIB = c(ssm(pk, "C_PIB"), 110, 1430))
colnames(pkt) <- c("Cmax_model", "AUC24_model", "Cmax_label", "AUC24_label")
print(round(pkt))
for (d in rownames(pkt)) add(paste0("P", d), "P", paste(d, "AUC24 ng*h/mL (label, HCV patients)"), pkt[d, 2], pkt[d, 4], pkt[d, 4] * 0.8, pkt[d, 4] * 1.25 * ifelse(d == "GS331007", 1.2, 1), "US label")
add("PVEL2", "P", "VEL Cmax ng/mL (1-cpt limit)", pkt["VEL", 1], 259, 259 * 0.7, 259 * 1.3, "Epclusa label")
add("PGLE2", "P", "GLE Cmax ng/mL (1-cpt limit)", pkt["GLE", 1], 597, 597 * 0.7, 597 * 1.3, "Mavyret label")
add("PIFN", "P", "Peg-IFN-a2a first-dose Cmax ng/mL", max(pk$C_IFN[pk$time < 7]), 14, 11, 17, "Pegasys label")
add("PRBV", "P", "RBV steady-state concentration ug/mL (wk 12)", approx(pk$time, pk$C_RBV, 84)$y, "~2.5", 1.8, 3.5, "Copegus label")

## ---- 3. calibration (C) -------------------------------------------------------
cat("\n== 3. Calibration (one target per parameter) ==\n")
if (fitp("RHO"))    { v <- fit1("RHO", 0.2, 3, function(m) svr(m, P_ION3, c("SOF", "LDV"), 8), 0.94);  mod <- param(mod, RHO = v) }
if (fitp("LSOF"))   { v <- fit1("LSOF", 1.0, 4.0, function(m) svr(m, P_FIS2, c("SOF", "RBV"), 12), 0.97); mod <- param(mod, LSOF = v) }
if (fitp("G3SOF"))  { v <- fit1("G3SOF", 0.2, 1, function(m) svr(m, P_FIS3, c("SOF", "RBV"), 12), 0.56); mod <- param(mod, G3SOF = v) }
if (fitp("CRHO"))   { v <- fit1("CRHO", 0.05, 1, function(m) svr(m, P_AST4, c("SOF", "VEL"), 12), 0.83); mod <- param(mod, CRHO = v) }
if (fitp("LIFN1"))  { v <- fit1("LIFN1", 0.3, 3, function(m) svr(m, P_FRIED1, c("PEG", "RBV"), 48), 0.46); mod <- param(mod, LIFN1 = v) }
if (fitp("LIFN23")) { v <- fit1("LIFN23", 0.3, 3, function(m) svr(m, P_FIS2, c("PEG", "RBV800"), 24), 0.78); mod <- param(mod, LIFN23 = v) }
if (length(FITSEL)) cat("  -> copy the fitted values above into $PARAM of HCV_mrgsolve_model.R\n")
add("C1", "C", "ION-3 SOF/LDV 8 wk GT1 SVR12", svr(mod, P_ION3, c("SOF", "LDV"), 8), 0.94, 0.92, 0.96, "Kowdley 2014")
add("C2", "C", "FISSION SOF+RBV 12 wk GT2 SVR12", svr(mod, P_FIS2, c("SOF", "RBV"), 12), 0.97, 0.95, 0.99, "Lawitz 2013")
add("C3", "C", "FISSION SOF+RBV 12 wk GT3 SVR12", svr(mod, P_FIS3, c("SOF", "RBV"), 12), 0.56, 0.52, 0.60, "Lawitz 2013")
add("C4", "C", "ASTRAL-4 SOF/VEL 12 wk decompensated SVR12", svr(mod, P_AST4, c("SOF", "VEL"), 12), 0.83, 0.79, 0.87, "Curry 2015")
add("C5", "C", "Peg-IFN-a2a/RBV 48 wk GT1 SVR", svr(mod, P_FRIED1, c("PEG", "RBV"), 48), 0.46, 0.42, 0.50, "Fried 2002")
add("C6", "C", "FISSION Peg-IFN/RBV 24 wk GT2 SVR12", svr(mod, P_FIS2, c("PEG", "RBV800"), 24), 0.78, 0.74, 0.82, "Lawitz 2013")

## ---- 4. held-out trial tests (T) ------------------------------------------
cat("\n== 4. Held-out tests ==\n")
add("T1", "T", "ION-1 SOF/LDV 12 wk GT1 SVR12", svr(mod, P_ION1, c("SOF", "LDV"), 12), 0.99, 0.97, 1, "Afdhal 2014")
add("T2", "T", "ION-3 SOF/LDV 12 wk GT1 SVR12", svr(mod, P_ION3, c("SOF", "LDV"), 12), 0.95, 0.93, 0.99, "Kowdley 2014")
s8 <- merge(hcv_svr(P_ION3, c("SOF", "LDV"), 8, mod = mod), P_ION3[, c("ID", "LV0")])
add("T3a", "T", "ION-3 8 wk relapse, baseline RNA < 6M IU/mL", 1 - mean(s8$SVR[s8$LV0 < log10(6e6)]), 0.02, 0, 0.04, "Kowdley 2014")
add("T3b", "T", "ION-3 8 wk relapse, baseline RNA >= 6M IU/mL", 1 - mean(s8$SVR[s8$LV0 >= log10(6e6)]), 0.10, 0.06, 0.14, "Kowdley 2014")
add("T4", "T", "ASTRAL-1 SOF/VEL 12 wk SVR12", svr(mod, P_AST1, c("SOF", "VEL"), 12), 0.99, 0.97, 1, "Feld 2015")
add("T5", "T", "ASTRAL-3 SOF+RBV 24 wk GT3 SVR12", svr(mod, P_AST3, c("SOF", "RBV"), 24), 0.80, 0.75, 0.85, "Foster 2015")
add("T6", "T", "ASTRAL-3 SOF/VEL 12 wk GT3 SVR12", svr(mod, P_AST3, c("SOF", "VEL"), 12), 0.95, 0.92, 0.98, "Foster 2015")
add("T7", "T", "FISSION Peg-IFN/RBV 24 wk GT3 SVR12", svr(mod, P_FIS3, c("PEG", "RBV800"), 24), 0.63, 0.57, 0.69, "Lawitz 2013")
add("T8", "T", "ENDURANCE-1 GLE/PIB 8 wk GT1 SVR12", svr(mod, P_END1, c("GLE", "PIB"), 8), 0.99, 0.97, 1, "Zeuzem 2018")
add("T9", "T", "ENDURANCE-3 GLE/PIB 8 wk GT3 SVR12", svr(mod, P_END3, c("GLE", "PIB"), 8), 0.95, 0.92, 0.98, "Zeuzem 2018")
add("T10", "T", "EXPEDITION-1 GLE/PIB 12 wk compensated cirrhosis SVR12", svr(mod, P_EXP1, c("GLE", "PIB"), 12), 0.99, 0.96, 1, "Forns 2017")
add("T11", "T", "ASTRAL-4 SOF/VEL+RBV 12 wk SVR12", svr(mod, P_AST4, c("SOF", "VEL", "RBV"), 12), 0.94, 0.90, 0.98, "Curry 2015")
add("T12", "T", "ASTRAL-4 SOF/VEL 24 wk SVR12", svr(mod, P_AST4, c("SOF", "VEL"), 24), 0.86, 0.82, 0.90, "Curry 2015")
add("T13", "T", "Peg-IFN-a2a/RBV 48 wk GT2/3 SVR", svr(mod, P_FRIED23, c("PEG", "RBV"), 48), 0.76, 0.71, 0.81, "Fried 2002")
add("T14", "T", "Peg-IFN-a2a/RBV 24 wk GT1 SVR", svr(mod, P_HAD1, c("PEG", "RBV"), 24), 0.42, 0.36, 0.48, "Hadziyannis 2004")

## ---- 5. natural history and long-term outcomes ----------------------------------
cat("\n== 5. Fibrosis, HCC, decompensation ==\n")
nh <- function(m, pat, years, drugs = character(0), weeks = 0) {
  o <- hcv_run(pat, drugs, weeks, end = 365 * years, delta = 365 * years / 4, mod = m)
  o[o$time == 365 * years & !duplicated(o[, c("ID", "time")], fromLast = TRUE), ]
}
P_NH <- hcv_pop(NPOP, cirr = 0, seed = 31); P_NH$F0 <- 0
mf <- median(nh(mod, P_NH, 10)$F) / 10
add("C7", "C", "Median fibrosis progression (Metavir units/y, from F0)", mf, 0.133, 0.12, 0.146, "Poynard 1997 (sets KF)")
if (fitp("W_KF")) {
  g <- function(w) { HCV_POP$W_KF <<- w; P <- hcv_pop(NPOP, cirr = 0, seed = 31); P$F0 <- 0; mean(nh(mod, P, 20)$F >= 3.5) - 0.16 }
  lo <- 0.1; hi <- 1.2
  for (k in 1:14) { mid <- (lo + hi) / 2; if (g(mid) < 0) lo <- mid else hi <- mid }
  HCV_POP$W_KF <- mid; cat(sprintf("  fitted W_KF  = %.3f\n", mid))
}
P_NH <- hcv_pop(NPOP, cirr = 0, seed = 31); P_NH$F0 <- 0
add("C8", "C", "Cirrhosis 20 y after infection", mean(nh(mod, P_NH, 20)$F >= 3.5), 0.16, 0.13, 0.19, "Thein 2008")

## SVR in cirrhosis (D'Ambrosio): give SOF/VEL 12 wk to compensated cirrhotics, keep those cured.
P_CZ <- hcv_pop(NPOP, cirr = 1, seed = 32)
reg_fun <- function(m) {
  o <- nh(m, P_CZ, 5, c("SOF", "VEL"), 12); o$F < 3.5 & o$V < 15
}
if (fitp("KR")) {
  lo <- 1e-5; hi <- 2e-3
  for (k in 1:16) { mid <- sqrt(lo * hi); r <- sum(reg_fun(param(mod, KR = mid))) / sum(nh(mod, P_CZ, 5, c("SOF", "VEL"), 12)$V < 15)
    if (r < 0.61) lo <- mid else hi <- mid }
  mod <- param(mod, KR = mid); cat(sprintf("  fitted KR    = %.4g /d\n", mid))
}
o5 <- nh(mod, P_CZ, 5, c("SOF", "VEL"), 12)
add("C9", "C", "Cirrhosis regression 5 y after SVR (F < 3.5)", mean(o5$F[o5$V < 15] < 3.5), 0.61, 0.55, 0.67, "D'Ambrosio 2012")

## van der Meer 2012: Ishak 4-6 (here F3 one third, F4 two thirds); non-SVR vs SVR 10-y
P_VM <- hcv_pop(NPOP, cirr = 0.67, seed = 33); P_VM$F0[P_VM$F0 < 4] <- 3
if (fitp("HHCC")) {
  for (it in 1:2) {
    lo <- 0.002; hi <- 0.2
    for (k in 1:16) { mid <- sqrt(lo * hi); x <- mean(nh(param(mod, HHCC = mid), P_VM, 10)$P_HCC); if (x < 0.218) lo <- mid else hi <- mid }
    mod <- param(mod, HHCC = mid)
    lo <- 0.002; hi <- 0.3
    for (k in 1:16) { mid2 <- sqrt(lo * hi); x <- mean(nh(param(mod, HDEC = mid2), P_VM, 10)$P_DEC); if (x < 0.299) lo <- mid2 else hi <- mid2 }
    mod <- param(mod, HDEC = mid2)
  }
  cat(sprintf("  fitted HHCC  = %.4g /y, HDEC = %.4g /y\n", mid, mid2))
}
un <- nh(mod, P_VM, 10)
add("C10", "C", "10-y HCC, advanced fibrosis, no SVR", mean(un$P_HCC), 0.218, 0.19, 0.25, "van der Meer 2012")
add("C11", "C", "10-y liver failure, advanced fibrosis, no SVR", mean(un$P_DEC), 0.299, 0.27, 0.33, "van der Meer 2012")
sv <- nh(mod, P_VM, 10, c("SOF", "VEL"), 12); sv <- sv[sv$V < 15, ]
add("T15", "T", "10-y HCC, advanced fibrosis, with SVR", mean(sv$P_HCC), 0.051, 0.03, 0.08, "van der Meer 2012")
add("T16", "T", "10-y liver failure, advanced fibrosis, with SVR", mean(sv$P_DEC), 0.021, 0.01, 0.04, "van der Meer 2012")

## ---- 6. kinetics (structural checks) ---------------------------------------------
cat("\n== 6. Kinetics ==\n")
k1 <- hcv_run(data.frame(ID = 1, LV0 = 6.4, FI0 = 0.1), c("SOF", "LDV"), 12, end = 84, delta = 0.25, mod = mod)
add("K1", "T", "SOF/LDV day-2 log10 decline (typical patient)", k1$LOGV[1] - k1$LOGV[k1$time == 2], "~3", 2.5, 4, "Guedj 2013 class (DAA first phase)")
pp <- P_ION1[1:200, ]
oo <- hcv_run(pp, c("SOF", "LDV"), 12, end = 84, delta = 28, mod = mod)
add("K2", "T", "ALT <= 40 U/L at week 4 of SOF/LDV (baseline ALT > 40)", mean(oo$ALT[oo$time == 28 & pp$ALTB[match(oo$ID, pp$ID)] > 40] <= 40), ">0.9", 0.9, 1, "ION trials (ALT normalisation)")
k3 <- hcv_run(data.frame(ID = 1, LV0 = 6.4, FI0 = 0.1), c("PEG", "RBV"), 4, end = 28, delta = 0.25, mod = mod)
add("K3", "T", "Peg-IFN/RBV GT1 4-wk log10 decline (typical patient)", k3$LOGV[1] - k3$LOGV[k3$time == 28], "~2-3", 1.5, 3.5, "Fried 2002 / IDEAL kinetics")
hb <- hcv_run(data.frame(ID = 1, LV0 = 6.4, FI0 = 0.1), c("SOF", "RBV"), 24, end = 168, delta = 1, mod = mod)
add("K4", "T", "Hb decline on RBV (g/dL, nadir)", 14.5 - min(hb$HB), "~2-3", 1.5, 3.5, "FISSION/Fried (assumption-level)")

A <- do.call(rbind, anch)
write.csv(A, "HCV_validation_anchors.csv", row.names = FALSE)
cat("\nFitted values in use:\n"); print(unlist(param(mod)[c("RHO", "LSOF", "G3SOF", "CRHO", "LIFN1", "LIFN23", "KR", "HHCC", "HDEC")]))
cat("W_KF =", HCV_POP$W_KF, "\n")
cat(sprintf("\nSUMMARY: %d/%d anchors hit (N %d/%d, P %d/%d, C %d/%d, T %d/%d)\n", sum(A$Result == "HIT"), nrow(A),
  sum(A$Result == "HIT" & A$Type == "N"), sum(A$Type == "N"), sum(A$Result == "HIT" & A$Type == "P"), sum(A$Type == "P"),
  sum(A$Result == "HIT" & A$Type == "C"), sum(A$Type == "C"), sum(A$Result == "HIT" & A$Type == "T"), sum(A$Type == "T")))
sink()
