## =============================================================================
##  bc_fit.R — fits the 15 [FIT Cn] parameters of bc_mrgsolve_model.R (v2.0)
##  Each parameter is fitted to ONE published number on a TRAINING population
##  (seed 11, n = 300 per arm). Validation (bc_validation.R) uses seed 2026, n = 400.
##  Run from breast-cancer/:  Rscript bc_fit.R [block]   (blocks: N HR HER2 BRCA IO)
##  Writes bc_fit_<block>.rds; Rscript bc_fit.R collect  prints the bc_fit list.
## =============================================================================
source("bc_mrgsolve_model.R")
args <- commandArgs(TRUE); block <- if (length(args)) args[1] else "collect"
N <- 300; SEED <- 11
fit <- bc_fit
obj_print <- function(par, val, extra = "") cat(sprintf("%s  obj %.4f  %s\n", paste(signif(par, 4), collapse = " "), val, extra))

## grade >= 3 neutropenia (ANC < 1.0e9/L) during the first 12 months
bc_neut <- function(key, pop, fit, thr = 1.0, days = 365) {
  o <- bc_sim(key, pop, fit = fit, horizon = days, tgrid = seq(0, days, by = 1))
  100 * mean(tapply(o$ANC, o$ID, min) < thr)
}
## pCR in early TNBC: < 1 residual tumour cell at surgery (day 175); 1 cm3 = 1e9 cells
bc_pcr <- function(key, pop, fit) {
  o <- bc_sim(key, pop, fit = fit, horizon = 175, tgrid = c(0, 175))
  o <- o[o$time == 175, ]
  cells <- o$VTOT * 1e9 * (pi / 6) * (pop$SLD0[o$ID] / 10)^3
  100 * mean(cells < 1)
}
rel <- function(m, t) { if (is.na(m)) m <- 100; ((m - t) / t)^2 }  # NA median (not reached in 5 y) -> 100 mo

if (block == "N") {           # C4, C5: CDK4/6 occupancy constants from neutropenia
  p <- bc_pop(N, "HR", SEED)
  f1 <- function(kd) { fit$KDPAL <- kd; bc_neut("PAL_LET", p, fit) - 66.4 }
  r1 <- uniroot(f1, c(5, 1000), tol = 0.5); cat("KDPAL", r1$root, "neut", f1(r1$root) + 66.4, "\n")
  f2 <- function(kd) { fit$KDRIB <- kd; bc_neut("RIB_LET", p, fit) - 59.3 }
  r2 <- uniroot(f2, c(50, 10000), tol = 5); cat("KDRIB", r2$root, "neut", f2(r2$root) + 59.3, "\n")
  saveRDS(list(KDPAL = r1$root, KDRIB = r2$root), "bc_fit_N.rds")
}

if (block == "HR") {          # C1 ENDO_MU, C2 FRHR (letrozole arm), C3 CDKE (palbociclib arm)
  if (file.exists("bc_fit_N.rds")) fit <- modifyList(fit, readRDS("bc_fit_N.rds"))
  f <- function(x) {
    fit$ENDO_MU <- plogis(x[1]); fit$FRHR <- exp(x[2]); fit$CDKE <- exp(x[3])
    p <- bc_pop(N, "HR", SEED, fit)
    a <- bc_trial("LET", p, scan = 84, fit = fit); b <- bc_trial("PAL_LET", p, scan = 84, fit = fit)
    v <- rel(a$PFS, 14.5) + rel(a$ORR, 44.4) + rel(b$PFS, 24.8)
    if (!is.finite(v)) v <- 10
    obj_print(c(plogis(x[1]), exp(x[2]), exp(x[3])), v, sprintf("LET %.1f/%.1f PAL %.1f/%.1f", a$PFS, a$ORR, b$PFS, b$ORR)); v
  }
  o <- optim(c(qlogis(0.78), log(0.06), log(0.7)), f, control = list(maxit = 80, reltol = 1e-4))
  saveRDS(list(ENDO_MU = plogis(o$par[1]), FRHR = exp(o$par[2]), CDKE = exp(o$par[3])), "bc_fit_HR.rds")
}

if (block == "HER2") {        # C6 KDOC, C7 FRH, C8 HDEP_MU (M77001), C9 AP (CLEOPATRA PFS), C12 H0H (OS)
  f <- function(x) {
    fit$KDOC <- exp(x[1]); fit$FRH <- exp(x[2]); fit$HDEP_MU <- plogis(x[3])
    p <- bc_pop(N, "HER2", SEED, fit)
    a <- bc_trial("DOC100", p, scan = 63, fit = fit); b <- bc_trial("DOC100_TW", p, scan = 63, fit = fit)
    v <- rel(a$ORR, 34) + rel(a$PFS, 6.1) + rel(b$PFS, 11.7)
    if (!is.finite(v)) v <- 10
    obj_print(c(exp(x[1:2]), plogis(x[3])), v, sprintf("D %.1f/%.1f DT %.1f/%.1f", a$PFS, a$ORR, b$PFS, b$ORR)); v
  }
  o <- optim(c(log(10), log(0.05), qlogis(0.3)), f, control = list(maxit = 80, reltol = 1e-4))
  fit$KDOC <- exp(o$par[1]); fit$FRH <- exp(o$par[2]); fit$HDEP_MU <- plogis(o$par[3])
  p <- bc_pop(N, "HER2", SEED, fit)
  g <- function(ap) { fit$AP <- ap; r <- bc_trial("P_T_D", p, scan = 63, fit = fit); cat("AP", ap, "PFS", r$PFS, "\n")
    ifelse(is.na(r$PFS), 100, r$PFS) - 18.5 }
  ap <- uniroot(g, c(0.01, 0.99), tol = 0.005)$root; fit$AP <- ap
  h <- function(lh) { r <- bc_trial("T_D", p, scan = 63, fit = fit, os = TRUE, H0 = exp(lh)); cat("H0", exp(lh), "OS", r$OS, "\n")
    ifelse(is.na(r$OS), 200, r$OS) - 40.8 }
  h0 <- exp(uniroot(h, c(log(1e-5), log(1e-1)), tol = 0.02)$root)
  saveRDS(list(KDOC = fit$KDOC, FRH = fit$FRH, HDEP_MU = fit$HDEP_MU, AP = ap, H0H = h0), "bc_fit_HER2.rds")
}

if (block == "BRCA") {        # C10 KPARP, C11 FRT (olaparib arm), C13 KCH (TPC ORR)
  f <- function(x) {
    fit$KPARP <- exp(x[1]); fit$FRT <- exp(x[2])
    p <- bc_pop(N, "BRCA", SEED, fit)
    a <- bc_trial("OLA", p, scan = 42, fit = fit)
    v <- rel(a$ORR, 59.9) + rel(a$PFS, 7.0); if (!is.finite(v)) v <- 10
    obj_print(exp(x), v, sprintf("OLA %.1f/%.1f", a$PFS, a$ORR)); v
  }
  o <- optim(c(log(0.05), log(0.05)), f, control = list(maxit = 60, reltol = 1e-4))
  fit$KPARP <- exp(o$par[1]); fit$FRT <- exp(o$par[2])
  p <- bc_pop(N, "BRCA", SEED, fit)
  g <- function(lk) { fit$KCH <- exp(lk); r <- bc_trial("TPC", p, scan = 42, fit = fit); cat("KCH", exp(lk), "ORR", r$ORR, "PFS", r$PFS, "\n"); r$ORR - 28.8 }
  kch <- exp(uniroot(g, c(log(0.005), log(2)), tol = 0.01)$root)
  saveRDS(list(KPARP = fit$KPARP, FRT = fit$FRT, KCH = kch), "bc_fit_BRCA.rds")
}

if (block == "IO") {          # C13 KICI (KEYNOTE-086 B ORR), C14 SCH_EARLY (KEYNOTE-522 control pCR)
  if (file.exists("bc_fit_BRCA.rds")) fit <- modifyList(fit, readRDS("bc_fit_BRCA.rds"))
  p <- bc_pop(N, "TNBC", SEED, fit)
  g <- function(lk) { fit$KICI <- exp(lk); r <- bc_trial("PEM", p, scan = 63, fit = fit); cat("KICI", exp(lk), "ORR", r$ORR, "PFS", r$PFS, "\n"); r$ORR - 21.4 }
  kici <- exp(uniroot(g, c(log(0.001), log(1)), tol = 0.01)$root); fit$KICI <- kici
  h <- function(ls) { fit$SCH_EARLY <- exp(ls); pe <- bc_pop(N, "EARLY", SEED, fit); v <- bc_pcr("KN522_CT", pe, fit)
    cat("SCH_EARLY", exp(ls), "pCR", v, "\n"); v - 51.2 }
  sch <- exp(uniroot(h, c(log(0.2), log(50)), tol = 0.01)$root)
  saveRDS(list(KICI = kici, SCH_EARLY = sch), "bc_fit_IO.rds")
}

if (block == "collect") {
  for (b in c("N", "HR", "HER2", "BRCA", "IO")) {
    f <- paste0("bc_fit_", b, ".rds"); if (file.exists(f)) fit <- modifyList(fit, readRDS(f))
  }
  dput(lapply(fit, signif, 4))
}
