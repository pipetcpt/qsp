## =============================================================================
## C3G QSP v2 — parameter fit (training seeds 101-107; validation uses 3101+)
## Run from c3-glomerulopathy/second_build/:  Rscript c3g_fit.R > c3g_fit_output.txt
## Writes c3g_fit.csv, which c3g_mrgsolve_model.R reads.
##
##  C5 UKI   UPCR per unit activity    <- APPEAR-C3G pooled baseline 24-h UPCR, GM 2.95 g/g
##  C2 KN    nephron loss rate         <- eGFR < 30 or ESKD in 40 % by 6 years (Bomback 2018: 39-42 %)
##  C3 EL_I  glomerular iptacopan efficacy  <- APPEAR-C3G UPCR ratio vs placebo 0.649 at 6 months
##  C4 EL_P  glomerular pegcetacoplan efficacy <- VALIANT UPCR ratio vs placebo 0.319 at week 26
##  C6 DM    median fluid-phase AP dysregulation, C3NeF+ <- iptacopan phase 2: serum C3 GM ratio 3.53 at 12 months (Nester 2024)
## Low serum C3 at diagnosis (Servais 2012: 40 %) is not fitted; it is checked in c3g_validation.R.
## A fit of MPA's anti-inflammatory effect (EMI) to steroid + MMF remission (79 %, Caravaca-Fontan 2020)
## was tried and abandoned: remission reached only 50 % at EMI = 1. EMI is [ASSUMED] 0.5.
## =============================================================================
source("c3g_mrgsolve_model.R"); source("c3g_trials.R")
mod <- c3g_build(use_fit = FALSE)
cur <- list(DM = 1.5, UKI = 2.4, KN = 1.5e-4, EL_I = 0.4, EL_P = 0.76)
mk <- function(p = cur) { popset$DM <<- p$DM; param(mod, UKI = p$UKI, KN = p$KN, EL_I = p$EL_I, EL_P = p$EL_P) }

f_C5 <- function(x) { p <- cur; p$UKI <- x; m <- mk(p)
  pop <- enrol(600, 102, "C3G", c3_max = 77, m = m); b <- baseline(pop, m)
  set.seed(5); exp(mean(log(meas_u(b$UP)))) - 2.95 }
f_C2 <- function(x) { p <- cur; p$KN <- x; m <- mk(p); trial_nathist(600, 103, m)$late6 - 0.40 }
f_C3 <- function(x) { p <- cur; p$EL_I <- x; m <- mk(p); r <- trial_appear(300, 104, m)$rel; cat(sprintf("   EL_I %.3f rel %.3f\n", x, r)); r - 0.649 }
f_C6 <- function(x) { p <- cur; p$DM <- x; m <- mk(p); r <- trial_ipt_ph2(300, 106, m)$m12$c3_gmr; cat(sprintf("   DM %.3f C3 GMR %.3f\n", x, r)); r - 3.53 }
f_C4 <- function(x) { p <- cur; p$EL_P <- x; m <- mk(p); r <- trial_valiant(300, 105, m)$rel; cat(sprintf("   EL_P %.3f rel %.3f\n", x, r)); r - 0.319 }

solve1 <- function(f, lo, hi, tol) {
  flo <- f(lo); fhi <- f(hi)
  if (sign(flo) == sign(fhi)) { cat("   no sign change; boundary used\n"); return(if (abs(flo) < abs(fhi)) lo else hi) }
  uniroot(f, c(lo, hi), f.lower = flo, f.upper = fhi, tol = tol)$root
}
t0 <- Sys.time()
for (pass in 1:2) {
  cat("== pass", pass, "\n")
  cur$DM   <- solve1(f_C6, 0.2, 20, 2e-3);     cat(sprintf("C6 DM   = %.4f\n", cur$DM))
  cur$UKI  <- solve1(f_C5, 0.5, 8, 1e-3);       cat(sprintf("C5 UKI  = %.4f\n", cur$UKI))
  cur$KN   <- solve1(f_C2, 5e-5, 2e-3, 1e-6); cat(sprintf("C2 KN   = %.6f\n", cur$KN))
  cur$EL_I <- solve1(f_C3, 0, 1, 2e-3);       cat(sprintf("C3 EL_I = %.4f\n", cur$EL_I))
  cur$EL_P <- solve1(f_C4, 0, 1, 2e-3);       cat(sprintf("C4 EL_P = %.4f\n", cur$EL_P))
}
fit <- data.frame(param = names(cur), value = unlist(cur),
                  target = c("C6 iptacopan phase 2 C3 GMR 3.53 (Nester 2024)", "C5 APPEAR baseline UPCR GM 2.95 g/g",
                             "C2 eGFR<30/ESKD 40 % at 6 y (Bomback 2018)", "C3 APPEAR UPCR ratio 0.649",
                             "C4 VALIANT UPCR ratio 0.319"))
write.csv(fit, "c3g_fit.csv", row.names = FALSE)
print(fit, row.names = FALSE)
cat(sprintf("elapsed %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
