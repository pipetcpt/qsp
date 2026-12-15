# ============================================================================
# CML QSP v2 — calibration.   Rscript cml_calibrate.R   (~5-10 min)
# Writes cml_calibrated_params.rds (typical parameters + OMEGA).
#
# One target per parameter (or a square block), virtual population of 500
# patients with a fixed seed. Targets (all ITT-style, model = continuous drug):
#   imatinib 400 mg block (EC_IM, OMEGA, KD2, KIP, D1) — 5 targets:
#     EMR (IS <= 10 % at 3 mo) 64 %      DASISION imatinib arm (Cortes 2016)
#     MMR at 12 mo 22 %                   ENESTnd imatinib arm (Saglio 2010)
#     CCyR by 12 mo 69 % (IS <= 1 %)      IRIS (Druker 2006)
#     MMR by 5 y 60 %                     ENESTnd 5-y (Hochhaus 2016)
#     MR4.5 by 5 y 31 %                   ENESTnd 5-y (Hochhaus 2016)
#   EC_NI   nilotinib 300 BID MMR at 12 mo 44 %          (Saglio 2010)
#   EC_DA   dasatinib 100 QD MMR by 12 mo 46 %           (Kantarjian 2010)
#   EC_AS   asciminib 40 BID MMR at wk 48 67.7 %         (Hochhaus 2024)
#   KEK     EURO-SKI molecular-relapse-free survival 61 % at 6 mo (Saussele 2018)
#   FT315   asciminib 200 BID, T315I: MMR by 12 mo 28 %   (Hughes 2019)
#   HBC     untreated median chronic-phase duration 53 mo (analytic; hydroxyurea
#           median survival 58 mo, Hehlmann 1993, minus ~5 mo blast-crisis survival)
# ============================================================================
setwd(if (file.exists("cml_mrgsolve_model.R")) "." else "chronic-myeloid-leukemia/second_build")
source("cml_mrgsolve_model.R")
mod <- cml_mod()
N <- 500
IM <- list(drug = "imatinib", mg = 400, ii = 1)
NI <- list(drug = "nilotinib", mg = 300, ii = 0.5)
DA <- list(drug = "dasatinib", mg = 100, ii = 1)
AS <- list(drug = "asciminib", mg = 40, ii = 0.5)
AS200 <- list(drug = "asciminib", mg = 200, ii = 0.5)
clear_cache <- function() rm(list = ls(CML_PROFILE_CACHE), envir = CML_PROFILE_CACHE)

P <- list(EC_IM = 0.0434, KD2 = 0.0887, KIP = 0.00121, D1 = 0.0086, EC_NI = 0.0107, EC_DA = 3.38e-5,
          EC_AS = 9.6e-4, KEK = 3.2e-3, FT315 = 30, HBC = log(2) / (53 * 30.44))
OMEGA <- 1.92
m_of <- function(P) { clear_cache(); param(mod, P) }

imatinib_obj <- function(x, verbose = FALSE) {
  Q <- modifyList(P, list(EC_IM = exp(x[1]), KD2 = exp(x[3]), KIP = exp(x[4]), D1 = exp(x[5])))
  o <- cml_vp(m_of(Q), cml_vp_idata(N, exp(x[2])), IM, end = 1830)
  f <- c(frac_at(o, 91, 10), frac_at(o, 365, 0.1), frac_by(o, 365, 1), frac_by(o, 1826, 0.1), frac_by(o, 1826, 0.0032))
  tg <- c(0.64, 0.22, 0.69, 0.60, 0.31)
  lg <- function(p) qlogis(pmin(pmax(p, 0.005), 0.995))
  if (verbose) print(round(rbind(model = f, target = tg), 3))
  sum((lg(f) - lg(tg))^2)
}
fit1 <- function(name, fn, target, lo, hi) {
  g <- function(lx) { Q <- P; Q[[name]] <- exp(lx); fn(Q) - target }
  r <- uniroot(g, log(c(lo, hi)), tol = 0.01)
  P[[name]] <<- exp(r$root)
  cat(sprintf("  %-6s = %.4g  (model %.3f, target %.3f)\n", name, P[[name]], fn(P), target))
}
idN <- function() cml_vp_idata(N, OMEGA)

for (pass in 1:2) {
  cat("== pass", pass, "\n")
  x0 <- c(log(P$EC_IM), log(OMEGA), log(P$KD2), log(P$KIP), log(P$D1))
  op <- optim(x0, imatinib_obj, method = "Nelder-Mead", control = list(maxit = if (pass == 1) 250 else 150, reltol = 1e-6))
  P$EC_IM <- exp(op$par[1]); OMEGA <- exp(op$par[2]); P$KD2 <- exp(op$par[3]); P$KIP <- exp(op$par[4]); P$D1 <- exp(op$par[5])
  cat(sprintf("  imatinib block: EC_IM %.4g OMEGA %.3f KD2 %.4g KIP %.4g D1 %.4g  SSE %.4f\n",
              P$EC_IM, OMEGA, P$KD2, P$KIP, P$D1, op$value))
  imatinib_obj(op$par, verbose = TRUE)
  fit1("EC_NI", function(Q) frac_at(cml_vp(m_of(Q), idN(), NI, end = 400), 365, 0.1), 0.44, 1e-4, 1)
  fit1("EC_DA", function(Q) frac_by(cml_vp(m_of(Q), idN(), DA, end = 400), 365, 0.1), 0.46, 1e-7, 0.05)
  fit1("EC_AS", function(Q) frac_at(cml_vp(m_of(Q), idN(), AS, end = 400), 336, 0.1), 0.677, 1e-5, 0.5)
  fit1("KEK", function(Q) cml_tfr(m_of(Q), idN(), IM, years = 7.5, follow = 200)$mrfs(6), 0.61, 1e-6, 0.05)
  fit1("FT315", function(Q) frac_by(cml_vp(m_of(Q), idN(), AS200, end = 400, par = list(FR0 = 1)), 365, 0.1), 0.28, 1, 1e5)
}

typical <- P
cal <- list(typical = typical, omega = OMEGA, omega_imm = 1, n = N, seed = 2026, date = as.character(Sys.Date()))
saveRDS(cal, "cml_calibrated_params.rds")
print(unlist(typical)); cat("OMEGA", OMEGA, "\n")
