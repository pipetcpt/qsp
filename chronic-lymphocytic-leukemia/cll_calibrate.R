# ============================================================================
# CLL QSP v2 — calibration.  Rscript cll_calibrate.R   (~2-4 min)
# Writes cll_calibrated_params.rds (typical-patient parameters + population
# distributions).  Every fitted parameter has exactly one target; the targets
# are listed in cll_validation_anchors.csv (role = "fitted").
# ============================================================================
CLL_DIR <- if (file.exists("cll_mrgsolve_model.R")) "." else "chronic-lymphocytic-leukemia"
source(file.path(CLL_DIR, "cll_mrgsolve_model.R"))
CLL_CAL_FILE <- file.path(CLL_DIR, "cll_calibrated_params.rds")

base <- cll_mod()
p <- list(HI_BTK = 0.8, KAD = 0.02, GA = 0.3, KO = 1.0, ST_O = 0.01,
          KV = 0.3, ST_V = 0.5, ST_VB = 0.5, SLV = 0.25, FR0 = 1e-6)
pm <- function(...) { q <- modifyList(p, list(...)); param(base, q) }
at <- function(o, t, v) o[[v]][which.min(abs(o$time - t))]
# bounded one-parameter fits: root if the target is bracketed, else least squares
root <- function(f, lo, hi) {
  flo <- f(lo); fhi <- f(hi)
  if (sign(flo) != sign(fhi)) return(uniroot(f, c(lo, hi), f.lower = flo, f.upper = fhi, tol = 1e-7)$root)
  warning("target not bracketed in [", lo, ", ", hi, "]: least-squares fit used")
  optimize(function(x) f(x)^2, c(lo, hi), tol = 1e-7)$minimum
}
lg <- function(f, lo, hi) exp(root(function(x) f(exp(x)), log(lo), log(hi)))

# ── (a) HI_BTK: cells redistributed from tissue to blood on ibrutinib = 23 % of
#        the tissue burden (Wodarz 2014), counted over the first year
fa <- function(h) { o <- cll_sim(pm(HI_BTK = h), 2, 365, 365)
  tail(o$RED, 1) / 1000 - 0.233 }       # tissue burden T0 = 50 x 5 x (2.4 + 1.6)
# ── (b) KAD: median blood MRD after 4 years of ibrutinib = 3.8e-2 (Ahn 2018)
fb <- function(k) at(cll_sim(pm(KAD = k, FR0 = 0), 2, 1460, 7), 1456, "LOGMRD") - log10(3.8e-2)
# ── (c) GA: blood-MRD doubling time after venetoclax-obinutuzumab = 80 d
#        (Al-Sawaf 2021), measured between EOT+3 mo and EOT+15 mo
dbl <- function(q) { o <- cll_sim(param(base, q), 5, 900, 1)
  s <- (log10(at(o, 791, "MRD_PB")) - log10(at(o, 426, "MRD_PB"))) / 365
  log10(2) / s }
fc <- function(g) dbl(modifyList(p, list(GA = g))) - 80
# ── (d) obinutuzumab monotherapy: blood CLL -90 % by C1D22 ("rapid reduction in
#        all patients within cycle 1", CLL14 run-in).  ST_O (direct tissue
#        access) is NOT fitted: even at ST_O -> 0 the blood sink alone shrinks
#        nodes by >50 % over 6 cycles, so the GAGE nodal response is held out.
fd1 <- function(k) { o <- cll_sim(pm(KO = k), 4, 200, 1)
  at(o, 21, "CLL_PB") / o$CLL_PB[1] - 0.10 }
# ── (e) venetoclax potency distribution: CLL14 uMRD at EOT + 3 months
#        PB <1e-4: 76 %, PB <1e-6: 40 % (NGS) fix the median and spread of kV.
#        BM <1e-4 (57 % ITT) is NOT fitted: after the drug stops, marrow and blood
#        MRD converge in this structure (blood is fed by tissue egress), and no
#        value of a marrow-specific sensitivity ST_VB reaches 57 % while the
#        blood targets hold (ST_VB -> 0 still gives 73 %).  ST_VB = ST_V.
z76 <- qnorm(0.76); z40 <- qnorm(0.40); z57 <- qnorm(0.57)
kgrid <- exp(seq(log(1e-3), log(1e4), length.out = 61))
depth <- function(stv) {
  t(sapply(kgrid, function(k) { o <- cll_sim(pm(KV = k, ST_V = stv, ST_VB = stv), 5, 426, 426)
    c(pb = log10(max(tail(o$MRD_PB, 1), 1e-30)), bm = log10(max(tail(o$MRD_BM, 1), 1e-30))) }))
}
thr <- function(y, lev) { # smallest kV reaching log10 MRD <= lev (log-interp)
  i <- which(y <= lev)[1]
  if (is.na(i)) return(Inf)            # never reached on the grid
  if (i == 1) return(0)
  exp(approx(y[(i - 1):i], log(kgrid[(i - 1):i]), lev)$y)
}
popfit <- function(stv) {
  d <- depth(stv)
  k4 <- thr(d[, "pb"], -4); k6 <- thr(d[, "pb"], -6); kb <- thr(d[, "bm"], -4)
  om <- (log(k6) - log(k4)) / (z76 - z40)
  med <- k4 * exp(z76 * om)
  list(k4 = k4, k6 = k6, kb = kb, omega = om, med = med,
       pbm = pnorm((log(med) - log(kb)) / om))
}
# venetoclax blood kill: blood CLL count halves within the first ramp-up week
# (20 mg/day) -- "rapid reduction of lymphocytes within 24 h" at the first
# doses (Anderson 2016 Blood; Roberts 2016; the reason for the 5-week ramp).  The patient-level
# multiplier on KV is log-normal; the tissue sensitivity ST_V (= ST_VB) is then
# set so that the population median multiplier is 1.
fv <- function(k) { o <- cll_sim(pm(KV = k), 3, 8, 1); at(o, 7, "CLL_PB") / o$CLL_PB[1] - 0.5 }
# ── (f) SLV: typical neutrophil nadir on venetoclax 400 mg = 1.1 x10^9/L
#        (Roberts 2016: grade 3-4 neutropenia in 41 %)
ff <- function(s) min(cll_sim(pm(SLV = s), 3, 180, 1)$ANC) - 1.1

for (pass in 1:3) {
  p$KAD    <- lg(fb, 1e-4, 0.5)
  p$HI_BTK <- root(fa, 0.0, 0.999)
  p$KO     <- lg(fd1, 0.05, 20)
  p$KV     <- lg(fv, 0.01, 50)                       # blood kill: day-7 anchor
  p$ST_V   <- lg(function(s) popfit(s)$med / p$KV - 1, 1e-3, 2)
  p$ST_VB  <- p$ST_V
  pf <- popfit(p$ST_V)
  p$GA     <- root(fc, 0, 1.5)
  p$SLV    <- lg(ff, 0.01, 5)
  cat(sprintf("pass %d: HI %.3f KAD %.4f KO %.3f ST_V %.3f KVmed %.3f om %.2f GA %.3f SLV %.3f\n",
              pass, p$HI_BTK, p$KAD, p$KO, p$ST_V, p$KV, pf$omega, p$GA, p$SLV))
}

# ── (g) BTKi resistance: RESONATE-2 PFS 70 % at 5 y and 59 % at 7 y.
#        A fraction PR_CARRY of patients carries a BTKi-resistant subclone whose
#        size FR0 is log-normal (omega = ln 10, one decade, assumption); the rest
#        do not progress on ibrutinib.  Progression: see ttp().
ttp <- function(q, k, horizon) {
  o <- cll_sim(param(base, q), k, horizon, 14)
  nad <- which.min(o$BURDEN_REL); i <- seq_len(nrow(o))
  # iwCLL-type progression after the nadir: blood CLL >= 5 x10^9/L and >= 1.5x
  # its nadir, or total burden back to >= 50 % of baseline
  pd <- (o$CLL_PB >= 5 & o$CLL_PB >= 1.5 * min(o$CLL_PB[i >= nad]) ) | o$BURDEN_REL >= 0.5
  j <- which(pd & i > nad)[1]
  if (is.na(j)) Inf else o$time[j]
}
fgrid <- 10^seq(-9, -1, by = 0.25)
ttp_ib <- sapply(fgrid, function(f) ttp(modifyList(p, list(FR0 = f)), 2, 5000))
FR0_omega <- log(10)
pfs_ib <- function(t, med, pc) {        # P(progression-free at t)
  ok <- is.finite(ttp_ib)
  ft <- exp(approx(ttp_ib[ok], log(fgrid[ok]), t, rule = 2)$y)  # FR0 with TTP = t
  1 - pc * (1 - pnorm((log(ft) - log(med)) / FR0_omega))
}
fit_g <- optim(c(log(1e-4), qlogis(0.5)), function(x)
  (pfs_ib(5 * 365.25, exp(x[1]), plogis(x[2])) - 0.70)^2 +
  (pfs_ib(7 * 365.25, exp(x[1]), plogis(x[2])) - 0.59)^2,
  control = list(reltol = 1e-12, maxit = 2000))
FR0_med <- exp(fit_g$par[1]); PR_CARRY <- plogis(fit_g$par[2])
cat(sprintf("BTKi resistance: carriers %.3f, median FR0 %.2e (SSE %.1e)\n",
            PR_CARRY, FR0_med, fit_g$value))

typical <- p; typical$FR0 <- 0   # typical patient: no resistant subclone
saveRDS(list(typical = typical,
             population = list(KV_med = p$KV, KV_omega = pf$omega,
                               FR0_med = FR0_med, FR0_omega = FR0_omega,
                               PR_CARRY = PR_CARRY),
             grids = list(kgrid = kgrid, depth = depth(p$ST_V), fgrid = fgrid, ttp_ib = ttp_ib),
             date = Sys.time()),
        CLL_CAL_FILE)
cat("saved", CLL_CAL_FILE, "\n")
