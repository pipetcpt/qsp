# ==============================================================================
# cd_fit.R — calibration of the celiac disease QSP model v2.0
# Run from celiac-disease/:  Rscript cd_fit.R > cd_fit_output.txt
# Writes cd_fit.csv (read by cd_mrgsolve_model.R). Each fitted parameter is tied
# to one published number; everything else in cd_validation.R is held out.
# ==============================================================================
suppressPackageStartupMessages({ library(mrgsolve); library(dplyr) })
if (file.exists("cd_fit.csv")) file.remove("cd_fit.csv")
source("cd_mrgsolve_model.R")
base <- cd_mod
cat("Celiac disease QSP v2.0 fit —", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n\n")

vhcd <- function(o, day) { i <- which.min(abs(o$time - day)); o$VHCD[i] }
at   <- function(o, v, day) { i <- which.min(abs(o$time - day)); o[[v]][i] }

# ---------------------------------------------------------------- Stage A
# natural history + gluten challenge kinetics (typical adult)
stageA_pred <- function(m) {
  dx <- cd_diagnosis(m); tr <- cd_treated(m, 5, 0.005, dx)
  lef <- cd_run(tr, c(3, 0.005, 0.005), c(14, 1e9), 14, mod = m, delta = 1)
  c3  <- lapply(c(0.005, 0.015, 0.055), function(g) cd_run(tr, c(g, g, g), c(1e9, 1e9), 90, mod = m, delta = 1))
  rel <- sapply(c3, function(o) 100 * (vhcd(o, 90) / vhcd(o, 0) - 1))
  c(unt_vhcd = dx$VH / dx$CRD, unt_iel = dx$IEL,
    lef_vhcd = vhcd(lef, 14) / vhcd(lef, 0), lef_iel = at(lef, "IEL", 14) / at(lef, "IEL", 0),
    cat50 = rel[3] - rel[1], cat10 = rel[2] - rel[1], tr_iel = tr$IEL)
}
targA <- c(unt_vhcd = 0.45, unt_iel = 55, lef_vhcd = 1.1 / 2.2, lef_iel = 51.8 / 32.6,
           cat50 = -20 - 9, cat10 = -1 - 9, tr_iel = 27)
wA    <- c(unt_vhcd = 1, unt_iel = 1, lef_vhcd = 2, lef_iel = 1, cat50 = 1.5, cat10 = 0.5, tr_iel = 1)
scaleA <- c(unt_vhcd = 0.45, unt_iel = 55, lef_vhcd = 0.5, lef_iel = 1.59, cat50 = 29, cat10 = 29, tr_iel = 27)
parA <- c("KDV", "S50", "KTMU", "KPIEL", "KDIEL", "IELMAX")

fitA <- function(m) {
  p0 <- unlist(param(m)[parA])
  obj <- function(lp) {
    p <- exp(lp); if (p["IELMAX"] < 40 || p["IELMAX"] > 150) return(1e6)
    mm <- param(m, as.list(p))
    pr <- tryCatch(stageA_pred(mm), error = function(e) NULL)
    if (is.null(pr) || any(!is.finite(pr))) return(1e6)
    sum(wA * ((pr - targA) / scaleA)^2)
  }
  o <- optim(log(p0), obj, control = list(maxit = 1500, reltol = 1e-9))
  o <- optim(o$par, obj, control = list(maxit = 1500, reltol = 1e-10))
  param(m, as.list(exp(o$par)))
}

# ---------------------------------------------------------------- Stage D
# adult mucosal recovery on a real-world GFD (virtual population)
set.seed(11)
NV <- 300
vp_eta <- data.frame(eK = rnorm(NV), eG = rnorm(NV))
VP_GMED <- 0.05; VP_GSD <- 1.3; VP_KSD <- 0.5   # [ASM] inadvertent gluten (g/d) and KRD spread
recovery_curve <- function(m, eta = vp_eta, days = c(730, 1825), gmed = VP_GMED) {
  rec <- matrix(NA, nrow(eta), length(days))
  for (i in seq_len(nrow(eta))) {
    mi <- param(m, KRD = param(m)$KRD * exp(VP_KSD * eta$eK[i]))
    dx <- cd_diagnosis(mi)
    g <- gmed * exp(VP_GSD * eta$eG[i])
    o <- cd_run(dx, c(g, g, g), c(1e9, 1e9), max(days), mod = mi, delta = 30)
    first <- suppressWarnings(min(o$time[o$VHCD >= 2.0]))
    rec[i, ] <- first <= days
  }
  colMeans(rec)
}
# fits the median KRD and the median inadvertent gluten exposure jointly
fitD <- function(m) {
  obj <- function(lp) { r <- recovery_curve(param(m, KRD = exp(lp[1])), gmed = exp(lp[2])); sum((r - c(0.34, 0.66))^2) }
  o <- optim(c(log(param(m)$KRD), log(VP_GMED)), obj, control = list(maxit = 80, reltol = 1e-4))
  VP_GMED <<- exp(o$par[2])
  param(m, KRD = exp(o$par[1]))
}

# ---------------------------------------------------------------- Stage B
# serology normalisation and anaemia recovery on strict GFD
fitB <- function(m) {
  objK <- function(lk) {
    mm <- param(m, KPCD = exp(lk)); dx <- cd_diagnosis(mm)
    o <- cd_run(dx, c(0.005, 0.005, 0.005), c(1e9, 1e9), 1500, mod = mm, delta = 5)
    tn <- suppressWarnings(min(o$time[o$ATTG < 1]))
    (tn / 365 - 1.7)^2
  }
  m <- param(m, KPCD = exp(optimize(objK, log(c(5e-4, 0.05)))$minimum))
  objF <- function(lp) {
    mm <- param(m, FEABS = exp(lp[1])); dx <- cd_diagnosis(mm)
    o <- cd_run(dx, c(0.005, 0.005, 0.005), c(1e9, 1e9), 400, mod = mm, delta = 1)
    ((at(o, "HB", 182) - 12.0) / 0.5)^2 + ((at(o, "FERRITIN", 365) - 15) / 5)^2
  }
  param(m, FEABS = exp(optimize(objF, log(c(1.6, 8)))$minimum))
}

# ---------------------------------------------------------------- Stage C
# investigational drugs (each against its own trial)
zed_diffs <- function(m, tr) {
  ch <- function(mg) { o <- cd_run(tr, c(3, 0.005, 0.005), c(42, 1e9), 42, drug = if (mg > 0) "zed1227" else "none",
                                   mg = mg, drug_days = 42, mod = m, delta = 1); vhcd(o, 42) - vhcd(o, 0) }
  pl <- ch(0); c(z10 = ch(10) - pl, z50 = ch(50) - pl, z100 = ch(100) - pl, placebo = pl)
}
amg_diffs <- function(m, tr) {
  ch <- function(mg) { o <- cd_run(tr, c(0.005, 3, 0.005), c(14, 84), 84, drug = if (mg > 0) "amg714" else "none",
                                   mg = mg, drug_days = 70, mod = m, delta = 1)
    c(iel = 100 * (at(o, "IEL", 84) / at(o, "IEL", 0) - 1), vh = 100 * (vhcd(o, 84) / vhcd(o, 0) - 1)) }
  pl <- ch(0); a <- ch(150); b <- ch(300)
  c(iel150 = a[["iel"]] - pl[["iel"]], iel300 = b[["iel"]] - pl[["iel"]],
    vh150 = a[["vh"]] - pl[["vh"]], vh300 = b[["vh"]] - pl[["vh"]], iel_pl = pl[["iel"]])
}
lara_ratio <- function(m, tr, mg = 1) {
  ch <- function(d) { o <- cd_run(tr, c(2.7, 0.005, 0.005), c(42, 1e9), 42, drug = if (d > 0) "larazotide" else "none",
                                  mg = d, drug_days = 42, mod = m, delta = 1); at(o, "ATTG", 42) / at(o, "ATTG", 0) }
  c(placebo = ch(0), drug = ch(mg), ratio = ch(mg) / ch(0))
}
fitC <- function(m) {
  tr <- cd_treated(m, 5, 0.005)
  objZ <- function(lp) { mm <- param(m, KINACT = exp(lp[1]), PHI_NAT = plogis(lp[2]))
    d <- zed_diffs(mm, tr); sum((d[1:3] - c(0.44, 0.49, 0.48))^2) }
  o <- optim(c(log(param(m)$KINACT), qlogis(param(m)$PHI_NAT)), objZ, control = list(maxit = 300))
  m <- param(m, KINACT = exp(o$par[1]), PHI_NAT = plogis(o$par[2]))
  objA <- function(lp) { mm <- param(m, EAMAX = plogis(lp[1]), EC50A = exp(lp[2]))
    d <- amg_diffs(mm, tr); ((d[["iel150"]] + 14.32) / 10)^2 + ((d[["iel300"]] + 41.24) / 10)^2 }
  o <- optim(c(qlogis(param(m)$EAMAX), log(param(m)$EC50A)), objA, control = list(maxit = 300))
  m <- param(m, EAMAX = plogis(o$par[1]), EC50A = exp(o$par[2]))
  # Larazotide is NOT fitted: at 2.7 g/d the T-cell response is antigen-saturated
  # (Leffler 2013: 3 and 7.5 g/d identical), so no paracellular block can give
  # Kelly 2013's 3-fold lower anti-tTG rise. ELMAX stays at its assumed 0.6.
  m
}

# ---------------------------------------------------------------- run
m <- base
for (round in 1:2) {
  cat("Round", round, "\n")
  m <- fitA(m); cat("  stage A done\n")
  m <- fitD(m); cat("  stage D done: KRD =", signif(param(m)$KRD, 3), "\n")
}
m <- fitB(m); cat("  stage B done\n")
m <- fitC(m); cat("  stage C done\n\n")

fitted <- c(parA, "KRD", "KPCD", "FEABS", "KINACT", "PHI_NAT", "EAMAX", "EC50A")
out <- data.frame(parameter = fitted, value = signif(unlist(param(m)[fitted]), 5),
                  target = c("A: untreated VH:CrD 0.45, untreated IEL 55, Leffler 2013 d14 VH:CrD 2.2->1.1 and IEL 32.6->51.8, Catassi 2007 50/10 mg vs placebo, treated IEL 27 (joint)",
                             rep("(joint stage A)", 5),
                             "Rubio-Tapia 2010: mucosal recovery 34 % at 2 y and 66 % at 5 y (virtual population)",
                             "Gidrewicz 2017: anti-tTG >=10x ULN normalises at ~1.7 y on GFD",
                             "Annibale 2001: Hb >= 12 g/dL by 6 mo; ferritin ~15 ug/L at 12 mo (KFE derived: balance at 300 mg)",
                             "Schuppan 2021 CEC-3: VH:CrD difference vs placebo 0.44/0.49/0.48 (10/50/100 mg)",
                             "(joint with KINACT)",
                             "Lahdeaho 2019: IEL increase vs placebo -14.3 % (150 mg) and -41.2 % (300 mg)",
                             "(joint with EAMAX)"))
write.csv(out, "cd_fit.csv", row.names = FALSE)
print(out[, 1:2], row.names = FALSE)

cat("\nStage A predictions vs targets\n"); print(round(rbind(pred = stageA_pred(m), target = targA), 3))
cat("\nVirtual-population median inadvertent gluten (fitted):", signif(VP_GMED, 3), "g/d\n")
writeLines(as.character(signif(VP_GMED, 4)), "cd_fit_vpop_gmed.txt")
cat("\nRecovery (VH:CrD >= 2) at 2 / 5 y:", round(recovery_curve(m), 3), " target 0.34 / 0.66\n")
tr <- cd_treated(m, 5, 0.005)
cat("\nZED1227 differences vs placebo:\n"); print(round(zed_diffs(m, tr), 3))
cat("\nAMG 714 differences vs placebo (% points):\n"); print(round(amg_diffs(m, tr), 2))
cat("\nLarazotide 1 mg anti-tTG fold-rise:\n"); print(round(lara_ratio(m, tr), 3))
