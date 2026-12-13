## =============================================================================
## C3 glomerulopathy v2 — calibration (sequential 1-D root finding, 2 passes)
## Run from c3-glomerulopathy/:  Rscript c3g_fit.R > c3g_fit_output.txt
## Training seeds 101-106 only; c3g_validation.R uses different seeds.
## Writes c3g_fit.csv, which c3g_mrgsolve_model.R reads.
## =============================================================================
if (file.exists("c3g_fit.csv")) file.remove("c3g_fit.csv")
source("c3g_trials.R")
mod <- c3g_build(use_fit = FALSE)
base <- as.list(param(mod))
fit <- list(IPT_EC = base$IPT_EC, PSC = 2, KBR = base$KBR,
            FAP0 = base$FAP0, EISI = base$EISI)
apply_fit <- function(f) {
  param(c3g_build(use_fit = FALSE),
        IPT_EC = f$IPT_EC, KN1 = base$KN1*f$PSC, KN2 = base$KN2*f$PSC, KF = base$KF*f$PSC,
        KBR = f$KBR, FAP0 = f$FAP0, EISI = f$EISI)
}
## bisection on log scale (or linear for bounded params); g(x) must be monotone
solve1 <- function(name, g, lo, hi, target, log = TRUE, it = 7, increasing = TRUE) {
  tr <- function(x) if (log) log(x) else x
  inv <- function(y) if (log) exp(y) else y
  a <- tr(lo); b <- tr(hi)
  for (k in seq_len(it)) {
    x <- inv((a + b)/2); v <- g(x)
    cat(sprintf("   %-6s = %-10.5g -> %.4f (target %.4f)\n", name, x, v, target))
    if ((v < target) == increasing) a <- tr(x) else b <- tr(x)
  }
  inv((a + b)/2)
}
t0 <- Sys.time()

## C0: iptacopan 200 mg bid, AP inhibition 24 h after the last dose = 67 % (Baltcheva 2026)
pk_inh24 <- function(ec) {
  m <- param(mod, IPT_EC = ec)
  o <- mrgsim_df(m, events = ipt_ev(14), tgrid = c(13.5 + 1), obsonly = TRUE)
  o$APINH[1]
}
fit$IPT_EC <- solve1("IPT_EC", pk_inh24, 0.2, 3, 0.67, it = 12, increasing = FALSE)

for (pass in 1:2) {
  cat("\n==== pass", pass, "====\n")
  ## C1: untreated (RAASi) 5-y renal survival 72 % (Rabasco 2015)
  fit$PSC <- solve1("PSC", function(x) { f <- fit; f$PSC <- x; mod <<- apply_fit(f)
    cohort_is(250, seed = 101)$sup$surv5 }, 0.5, 8, 0.72, increasing = FALSE)
  ## C4: MMF + steroid remission at 12 months 79 % (Caravaca-Fontan 2020)
  fit$EISI <- solve1("EISI", function(x) { f <- fit; f$EISI <- x; mod <<- apply_fit(f)
    cohort_is(250, seed = 102)$mmf$rem }, 0.05, 0.99, 0.79, log = FALSE)
  ## C2: APPEAR-C3G 6-month UPCR change on iptacopan -30.2 % (placebo +7.6 % is held out)
  fit$KBR <- solve1("KBR", function(x) { f <- fit; f$KBR <- x; mod <<- apply_fit(f)
    trial_appear(600, seed = 103, nmax = 150)$ipt6 }, 0.003, 0.2, -0.302, increasing = FALSE)
  ## C3: serum C3 geometric-mean ratio on iptacopan at 12 months 3.53 (Nester 2025)
  fit$FAP0 <- solve1("FAP0", function(x) { f <- fit; f$FAP0 <- x; mod <<- apply_fit(f)
    trial_appear(600, seed = 105, nmax = 150)$c3ratio12 }, 0.1, 0.8, 3.53, log = FALSE)
  print(unlist(fit)); print(Sys.time() - t0)
}

mod <- apply_fit(fit)
chk <- trial_appear(600, seed = 106, nmax = 200); ci <- cohort_is(300, seed = 106)
cat(sprintf("\nCheck (seed 106): APPEAR ipt %.3f pla %.3f C3 ratio %.2f | NH surv5 %.3f | MMF rem %.3f\n",
            chk$ipt6, chk$pla6, chk$c3ratio12, ci$sup$surv5, ci$mmf$rem))
out <- data.frame(param = c("IPT_EC", "KN1", "KN2", "KF", "KBR", "FAP0", "EISI"),
                  value = c(fit$IPT_EC, base$KN1*fit$PSC, base$KN2*fit$PSC, base$KF*fit$PSC,
                            fit$KBR, fit$FAP0, fit$EISI),
                  target = c("C0 AP inhibition 67% 24 h post-dose (Baltcheva 2026)",
                             rep("C1 untreated 5-y renal survival 72% (Rabasco 2015)", 3),
                             "C2 APPEAR iptacopan 6-mo UPCR -30.2%",
                             "C3 iptacopan 12-mo C3 ratio 3.53 (Nester 2025)",
                             "C4 MMF+steroid remission 79% (Caravaca-Fontan 2020)"))
write.csv(out, "c3g_fit.csv", row.names = FALSE)
print(out); print(Sys.time() - t0)
