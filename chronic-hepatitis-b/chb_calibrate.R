## =====================================================================
## CHB QSP v2 — calibration of the global parameters
## Run:  Rscript chb_calibrate.R      (~30-40 min; writes chb_calibration_output.txt)
##
## Calibration anchors (fitted). Held-out anchors are NOT used here; they
## are compared in chb_validate.R.
##   Chang 2006 NEJM (PMID 16525137)  ETV HBeAg+ wk48: <300 copies 67 %, HBeAg
##        seroconversion 21 %, HBsAg loss 2 %, ALT normal 68 %, mean -6.9 log copies
##   Lai 2006 NEJM (16525138)         ETV HBeAg- wk48: <300 copies 90 %, ALT normal
##        78 %, mean -5.0 log copies
##   Lau 2005 NEJM (15987917)         Peg-IFN alfa-2a HBeAg+ wk72: HBeAg seroconversion
##        32 %, HBV DNA <1e5 copies 32 %, HBsAg seroconversion 16/542 (~3 %)
##   Zoutendijk 2011 JID (21742840)   HBsAg decline on ETV/TDF: median time to
##        HBsAg loss 39 y (HBeAg-) -> slope ~ -0.12 log10/y
##   Hou 2024 NEJM (39774313)         xalnesiran 100 mg q4w 48 wk + NA: HBsAg loss
##        24 wk after EOT 7 %; NA alone 0 %
## =====================================================================
setwd(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))))
source("chb_mrgsolve_model.R")

N <- 150
POP <- function(pp) list(ep = chb_screen(chb_vp(N, "eplus", 101, pp)),
                         en = chb_screen(chb_vp(N, "eneg", 202, pp)))

cal_metrics <- function(par, pp) {
  P <- POP(pp); ep <- P$ep; en <- P$en; m <- list()
  o <- chb_run(ep, chb_dose("ETV", 0, 336, smooth = TRUE), end = 336, par = par)
  a <- at_day(o, 336); b <- at_day(o, 0)
  m$etvp_lloq  <- pct(a$V < LLOQ_300C)
  m$etvp_eloss <- pct(a$EAG < HBEAG_LOSS)
  m$etvp_sloss <- pct(a$S < HBSAG_LOSS)
  m$etvp_alt   <- pct(a$ALT < 40)
  m$etvp_dlog  <- mean(log10(pmax(a$V, LLOQ_300C/2)) - log10(b$V))
  o <- chb_run(en, chb_dose("ETV", 0, 3*365, smooth = TRUE), end = 3*365, par = par,
               add = c(336, 365, 1095))
  a <- at_day(o, 336); b <- at_day(o, 0)
  m$etvn_lloq  <- pct(a$V < LLOQ_300C)
  m$etvn_alt   <- pct(a$ALT < 40)
  m$etvn_dlog  <- mean(log10(pmax(a$V, LLOQ_300C/2)) - log10(b$V))
  m$nuc_sslope <- median(at_day(o, 1095)$LOGS - at_day(o, 365)$LOGS)/2
  o <- chb_run(ep, chb_dose("PEG", 0, 336), end = 504, par = par); a <- at_day(o, 504)
  m$pegp_eloss <- pct(a$EAG < HBEAG_LOSS)
  m$pegp_v1e5  <- pct(a$V < 1e5/COPIES_PER_IU)
  m$pegp_sloss <- pct(a$S < HBSAG_LOSS)
  T0 <- 3*365; add <- c(T0, T0 + 336, T0 + 504)
  o <- chb_run(en, chb_dose("ETV", 0, T0 + 504, smooth = TRUE), end = T0 + 504,
               delta = 56, add = add, par = par)
  m$na_sloss <- pct(at_day(o, T0 + 504)$S < HBSAG_LOSS & at_day(o, T0)$S >= HBSAG_LOSS)
  o <- chb_run(en, list(chb_dose("ETV", 0, T0 + 504, smooth = TRUE), chb_dose("SIRNA", T0, 336)),
               end = T0 + 504, delta = 56, add = add, par = par)
  ok <- at_day(o, T0)$S >= HBSAG_LOSS
  m$xal_sloss <- pct(at_day(o, T0 + 504)$S[ok] < HBSAG_LOSS)
  unlist(m)
}

target <- c(etvp_lloq = 67, etvp_eloss = 21, etvp_sloss = 2, etvp_alt = 68, etvp_dlog = -6.9,
            etvn_lloq = 90, etvn_alt = 78, etvn_dlog = -5.0, nuc_sslope = -0.12,
            pegp_eloss = 32, pegp_v1e5 = 32, pegp_sloss = 3, na_sloss = 0, xal_sloss = 7)
scale  <- c(etvp_lloq = 5, etvp_eloss = 4, etvp_sloss = 2, etvp_alt = 6, etvp_dlog = 0.3,
            etvn_lloq = 4, etvn_alt = 6, etvn_dlog = 0.3, nuc_sslope = 0.05,
            pegp_eloss = 4, pegp_v1e5 = 6, pegp_sloss = 2, na_sloss = 1.5, xal_sloss = 3)

## theta -> (model parameters, population parameters)
th_names <- c("ks", "EM", "KA", "WZ", "THZ", "KS", "R0Gm1", "E_MED", "E_SD",
              "X_EPLUS", "X_ENEG", "PEG_IM", "PEG_TX", "KD_EC", "ALTN_SD", "LAMC",
              "KAB", "SAB", "FEC", "KZ0", "NFE")
unpack <- function(th) {
  v <- exp(th); names(v) <- th_names
  v["X_EPLUS"] <- plogis(th[10]); v["X_ENEG"] <- plogis(th[11]); v["PEG_TX"] <- plogis(th[13])
  par <- list(KK = 0.022*v[["ks"]], KC = 0.016*v[["ks"]], AALT = 9000/v[["ks"]],
              ETV_EM = v[["EM"]], TFV_EM = v[["EM"]], KA = v[["KA"]], WZ = v[["WZ"]],
              THZ = v[["THZ"]], KS = v[["KS"]], R0G = 1 + v[["R0Gm1"]],
              PEG_IM = v[["PEG_IM"]], PEG_TX = v[["PEG_TX"]], KD_EC = v[["KD_EC"]],
              LAMC = v[["LAMC"]], KAB = v[["KAB"]], SAB = v[["SAB"]], FEC = v[["FEC"]],
              KZ0 = v[["KZ0"]], NFE = v[["NFE"]])
  pp <- chb_pop_par
  pp$E_MED <- v[["E_MED"]]; pp$E_SD <- v[["E_SD"]]; pp$X_EPLUS <- v[["X_EPLUS"]]
  pp$X_ENEG <- v[["X_ENEG"]]; pp$ALTN_SD <- v[["ALTN_SD"]]
  list(par = par, pp = pp)
}
th0 <- c(log(1), log(4.3), log(0.10), log(0.05), log(0.5), log(300), log(1.0),
         log(0.8), log(0.55), qlogis(0.85), qlogis(0.85), log(1.6), qlogis(0.75),
         log(8), log(0.40), log(0.0019), log(0.5), log(100), log(2), log(3e-4), log(3))
if (file.exists("chb_theta_start.rds")) th0 <- readRDS("chb_theta_start.rds")

LOG <- file("chb_calibration_output.txt", open = "wt")
say <- function(...) { cat(..., "\n", file = LOG); cat(..., "\n"); flush(LOG) }
say("CHB QSP v2 calibration —", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"))
say("Virtual populations: N =", N, "per phenotype (seeds 101/202), stability-screened")
nev <- 0; best <- Inf
obj <- function(th) {
  u <- unpack(th)
  m <- tryCatch(cal_metrics(u$par, u$pp), error = function(e) NULL)
  if (is.null(m) || any(!is.finite(m))) return(1e6)
  f <- sum(((m[names(target)] - target)/scale)^2)
  nev <<- nev + 1
  if (f < best) { best <<- f; saveRDS(th, "chb_theta_best.rds")
    say(sprintf("eval %d  SSE %.2f", nev, f)) }
  f
}
fit <- optim(th0, obj, method = "Nelder-Mead", control = list(maxit = as.numeric(Sys.getenv("MAXIT", 500)), reltol = 1e-4))
th <- readRDS("chb_theta_best.rds"); u <- unpack(th)
m <- cal_metrics(u$par, u$pp)
say("\nFitted global parameters:")
for (k in names(u$par)) say(sprintf("  %-8s = %.5g", k, u$par[[k]]))
for (k in c("E_MED", "E_SD", "X_EPLUS", "X_ENEG", "ALTN_SD")) say(sprintf("  %-8s = %.5g (population)", k, u$pp[[k]]))
say("\nCalibration anchors (model vs target):")
for (k in names(target)) say(sprintf("  %-11s model %7.2f   target %7.2f", k, m[[k]], target[[k]]))
say(sprintf("\nFinal SSE %.2f after %d evaluations (convergence code %d)", best, nev, fit$convergence))
close(LOG)
