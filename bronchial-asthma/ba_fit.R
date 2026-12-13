## =============================================================================
##  ba_fit.R — fits the [FIT Cn] parameters of ba_mrgsolve_model.R (v2.0)
##  Each parameter group is fitted to published numbers on a TRAINING population
##  (seed 11, n = 300 per trial). Validation (ba_validation.R) uses seed 2026, n = 400.
##  Run from bronchial-asthma/:  Rscript ba_fit.R > ba_fit_output.txt
##
##   C1  B5          MENSA: mepolizumab 100 mg SC, blood eosinophils -86 % vs placebo at week 32
##   C2-C5 ME MI MM MA  exacerbation rate ratios vs placebo:
##                   MENSA mepolizumab SC 0.47 (32 w), QUEST dupilumab 300 mg 0.54 (52 w),
##                   NAVIGATOR tezepelumab 0.44 (52 w), INNOVATE omalizumab 0.74 (28 w)
##   C6  PHI         QUEST: dupilumab 300 mg FEV1 +0.13 L vs placebo at week 12
##   P1  CLD         dupilumab linear clearance: 300 mg q2w steady-state trough ~70 mg/L (label)
## =============================================================================
source("ba_mrgsolve_model.R")
N <- 300; SEED <- 11
fit <- ba_fit
t0 <- Sys.time()

## ---- P1: dupilumab linear clearance -------------------------------------------
pt <- ba_typical()
f_p1 <- function(cl) { f <- fit; f$CLD <- cl; o <- ba_run("DUPI300", pt, 364, 1, fit = f); o$CDUP[o$time == 350] - 70 }
fit$CLD <- uniroot(f_p1, c(0.03, 0.4), tol = 1e-4)$root
cat(sprintf("P1  CLD = %.4f L/d   (300 mg q2w trough 70 mg/L)\n", fit$CLD))

## ---- C1: residual IL-5-independent eosinopoiesis ----------------------------------
pm <- ba_pop(N, "MENSA", SEED)
f_c1 <- function(b5) { f <- fit; f$B5 <- b5; ba_trial("MEPO100", pm, 224, fit = f)$eos_ratio - 0.14 }
fit$B5 <- uniroot(f_c1, c(0.01, 0.5), tol = 1e-4)$root
cat(sprintf("C1  B5 = %.4f   (MENSA blood eosinophil ratio 0.14 at week 32)\n", fit$B5))

## ---- C2-C5: exacerbation hazard weights (post-hoc integration of HR) ----------------
## HR depends on ME, MI, MM, MA only through the hazard; the states do not, so each arm is
## simulated once and HR is re-integrated for each trial value.
hr_int <- function(o, m) {
  re <- (1 + fit$KSE_) * (1 - o$EOT) / (fit$KSE_ + abs(1 - o$EOT))
  h <- (1 - m[4] * (1 - o$TSLPF)) * (o$FT2 * (1 - m[1] * re) * (1 - m[2] * (1 - o$IL13S)) *
       (1 - m[3] * (1 - o$FCE)) + (1 - o$FT2))
  d <- data.frame(ID = o$ID, t = o$time, h = h)
  sum(sapply(split(d, d$ID), function(x) sum(diff(x$t) * (head(x$h, -1) + tail(x$h, -1)) / 2)))
}
fit$KSE_ <- as.numeric(param(ba)$KSE)
tr <- list(list(trial = "MENSA", key = "MEPO100", days = 224, obs = 0.47),
           list(trial = "QUEST", key = "DUPI300", days = 364, obs = 0.54),
           list(trial = "NAVIGATOR", key = "TEZE210", days = 364, obs = 0.44),
           list(trial = "INNOVATE", key = "OMAL", days = 196, obs = 0.74))
sims <- lapply(tr, function(x) {
  p <- ba_pop(N, x$trial, SEED)
  list(a = ba_sim(x$key, p, x$days, delta = 2, fit = fit), b = ba_sim("PBO", p, x$days, delta = 2, fit = fit))
})
rr_all <- function(m) sapply(seq_along(tr), function(i) hr_int(sims[[i]]$a, m) / hr_int(sims[[i]]$b, m))
obj <- function(z) { m <- plogis(z); sum(((rr_all(m) - sapply(tr, `[[`, "obs")) / sapply(tr, `[[`, "obs"))^2) }
z0 <- qlogis(c(fit$ME, fit$MI, fit$MM, fit$MA))
op <- optim(z0, obj, method = "Nelder-Mead", control = list(maxit = 600, reltol = 1e-10))
m <- plogis(op$par); fit$ME <- m[1]; fit$MI <- m[2]; fit$MM <- m[3]; fit$MA <- m[4]
cat(sprintf("C2-C5  ME = %.4f  MI = %.4f  MM = %.4f  MA = %.4f   objective %.2e (%d evaluations)\n",
            m[1], m[2], m[3], m[4], op$value, op$counts[1]))
rr <- rr_all(m)
for (i in seq_along(tr)) cat(sprintf("   %-10s %-8s RR model %.3f  observed %.2f\n", tr[[i]]$trial, tr[[i]]$key, rr[i], tr[[i]]$obs))
fit$KSE_ <- NULL

## ---- C6: reversible share of lost FEV1 ------------------------------------------
pq <- ba_pop(N, "QUEST", SEED)
f_c6 <- function(phi) { f <- fit; f$PHI <- phi; ba_trial("DUPI300", pq, 84, fit = f)$dFEV1_mL - 130 }
fit$PHI <- uniroot(f_c6, c(0.02, 1), tol = 1e-4)$root
cat(sprintf("C6  PHI = %.4f   (QUEST dupilumab 300 mg FEV1 +130 mL vs placebo at week 12)\n", fit$PHI))

cat("\nba_fit <- list(", paste(sprintf("%s = %.4g", names(fit), unlist(fit)), collapse = ", "), ")\n", sep = "")
cat(sprintf("elapsed %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
