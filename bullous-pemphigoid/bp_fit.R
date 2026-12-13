## =============================================================================
## Bullous pemphigoid v2 — parameter fit
## Writes bp_fit.csv, which bp_mrgsolve_model.R reads.
## Training populations use their own seeds (fit seeds); bp_validation.R uses
## different seeds, so every fitted target is re-checked on new patients.
##   C0  CL_U          dupilumab 300 mg q2w trough 73 mg/L (Kamal 2022)
##   C1  EC50_GC       Joly 2002 extensive: oral prednisone 1 mg/kg control d21 91 %
##                     and BLISTER prednisolone 0.5 mg/kg <=3 blisters wk6 91 %
##   C2  EMAX_TOP      Joly 2002 extensive: clobetasol 40 g/d control d21 99 %
##   C3  EMAX_DOX      BLISTER doxycycline <=3 blisters wk6 74 %
##   C5  KA            Bernard 2009: relapse within 12 mo of stopping 47 %
##   C6  HD, HGC_D     Joly 2002 extensive 1-year survival 76 % (topical) / 58 % (oral)
##   C7  S0, SGC       BLISTER related grade 3-5 AEs at 52 wk 18 % (doxy) / 36 % (pred)
## Run from bullous-pemphigoid/:  Rscript bp_fit.R > bp_fit_output.txt
## =============================================================================
if (file.exists("bp_fit.csv")) file.remove("bp_fit.csv")
source("bp_trials.R")
t_start <- Sys.time()
NFIT <- 300
fit <- list()
setp <- function(...) { p <- list(...); for (k in names(p)) fit[[k]] <<- p[[k]]; mod <<- param(mod, p) }

bisect <- function(f, lo, hi, target, tol = 0.004, it = 14, increasing = TRUE) {
  for (i in seq_len(it)) {
    mid <- (lo + hi) / 2; v <- f(mid)
    cat(sprintf("    %.5g -> %.4f\n", mid, v))
    if (abs(v - target) < tol) return(mid)
    if ((v < target) == increasing) lo <- mid else hi <- mid
  }
  (lo + hi) / 2
}

## ---- C0: dupilumab clearance ---------------------------------------------------
cat("C0 dupilumab CL\n")
tr <- function(cl) { o <- run_bp(dup_ev(32), end = 224, m = param(mod, CL_U = cl)); o$Cdup_mgL[o$time == 210] }
setp(CL_U = bisect(tr, 0.05, 0.25, 73, tol = 0.5, increasing = FALSE))

## ---- C5 first pass (drive recovery affects everything downstream) ------------------
fit_ka <- function() {
  cat("C5 KA (Bernard relapse 47 %)\n")
  f <- function(k) { mod <<- param(mod, KA = k); trial_bernard(NFIT, seed = 101, m = mod)$relapse }
  setp(KA = bisect(f, 0.0005, 0.012, 0.47, tol = 0.02, it = 10, increasing = FALSE))
}

## ---- C1/C2: systemic and topical GC potency -------------------------------------------
fit_gc <- function() {
  cat("C1 EC50_GC (Joly oral 91 %, BLISTER pred 91 %)\n")
  f1 <- function(e) {
    mod <<- param(mod, EC50_GC = e)
    j <- trial_joly2002(NFIT, seed = 102, m = mod)
    b <- trial_blister(NFIT, seed = 103, m = mod)
    cat(sprintf("      joly oral %.3f top %.3f | blister pred %.3f dox %.3f\n", j$control_oral, j$control_top, b$resp_pred, b$resp_dox))
    (j$control_oral + b$resp_pred) / 2
  }
  setp(EC50_GC = bisect(f1, 0.01, 0.3, 0.91, tol = 0.006, it = 10, increasing = FALSE))
  cat("C2 EMAX_TOP (Joly topical 99 %)\n")
  f2 <- function(e) { mod <<- param(mod, EMAX_TOP = e); trial_joly2002(NFIT, seed = 102, m = mod)$control_top }
  setp(EMAX_TOP = bisect(f2, 0.80, 0.995, 0.99, tol = 0.004, it = 9))
}

fit_dox <- function() {
  cat("C3 EMAX_DOX (BLISTER doxycycline 74 %)\n")
  f <- function(e) { mod <<- param(mod, EMAX_DOX = e); trial_blister(NFIT, seed = 103, m = mod)$resp_dox }
  setp(EMAX_DOX = bisect(f, 0.2, 0.99, 0.74, tol = 0.01, it = 10))
}

## two passes: GC potency and KA interact through relapse during taper
for (pass in 1:2) {
  cat("==== pass", pass, "\n")
  fit_gc(); fit_dox(); fit_ka()
}

## ---- C6/C7: hazards are linear in their parameters, so integrate once -------------
cat("C6/C7 hazards\n")
unit_h <- function(trial, ...) {
  ## death integrals per patient for (H0, HD, HGC_D) = unit vectors
  ints <- lapply(list(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1)), function(h) {
    m <- param(mod, H0 = h[1], HD = h[2], HGC_D = h[3], S0 = h[1], SGC = h[3])
    trial(m)
  })
  ints
}
jd <- function(m) {
  j <- function(arm) {
    pop <- enrol(NFIT, 104, function(b) b$NB > 10, m)
    fn <- if (arm == "oral") function(w, r) daily_ev("PRED_GUT", pred_schedule(1, w)) else
      function(w, r) daily_ev("TOP_SK", top_schedule(40))
    o <- sim_arm(pop, fn, m = m, keep = c("HDEATH"))
    at(o, 365, "HDEATH")
  }
  list(oral = j("oral"), top = j("top"))
}
I <- unit_h(jd)
H0v <- as.numeric(param(mod)$H0)
surv <- function(hd, hg, arm) mean(exp(-(H0v * I[[1]][[arm]] + hd * I[[2]][[arm]] + hg * I[[3]][[arm]])))
obj6 <- function(p) { p <- exp(p); (surv(p[1], p[2], "top") - 0.76)^2 + (surv(p[1], p[2], "oral") - 0.58)^2 }
o6 <- optim(log(c(3e-4, 2e-3)), obj6)
setp(HD = exp(o6$par[1]), HGC_D = exp(o6$par[2]))
cat(sprintf("  HD %.3g HGC_D %.3g -> surv top %.3f oral %.3f\n", fit$HD, fit$HGC_D,
            surv(fit$HD, fit$HGC_D, "top"), surv(fit$HD, fit$HGC_D, "oral")))

bs <- function(m) {
  pop <- enrol(NFIT, 105, function(b) b$BLISTERS >= 3, m)
  adj <- function() daily_ev("TOP_SK", rep(30 / 7, 21))
  m0 <- param(m, S0 = 0, SGC = 0)
  d42 <- sim_arm(pop, function(w, r) combine_ev(dox_ev(364), adj()), end = 42, m = m0, keep = "BLISTERS")
  resp <- at(d42, 42, "BLISTERS") <= 3
  pr <- sim_arm(pop, function(w, r) combine_ev(daily_ev("PRED_GUT", blister_pred(w)), adj()), end = 364, m = m, keep = "HSAE")
  dx <- sim_arm(pop, function(w, r) {
    e <- combine_ev(dox_ev(364), adj())
    if (!resp[r$ID]) e <- combine_ev(ev(cmt = "DOX_GUT", amt = 200, ii = 1, addl = 41, time = 0), adj(),
                                     daily_ev("PRED_GUT", blister_pred(w, horizon = 322), start = 42))
    e
  }, end = 364, m = m, keep = "HSAE")
  list(pred = at(pr, 364, "HSAE"), dox = at(dx, 364, "HSAE"))
}
J <- unit_h(bs)
psae <- function(s0, sg, arm) mean(1 - exp(-(s0 * J[[1]][[arm]] + sg * J[[3]][[arm]])))
obj7 <- function(p) { p <- exp(p); (psae(p[1], p[2], "dox") - 0.18)^2 + (psae(p[1], p[2], "pred") - 0.36)^2 }
o7 <- optim(log(c(4e-4, 4e-3)), obj7)
setp(S0 = exp(o7$par[1]), SGC = exp(o7$par[2]))
cat(sprintf("  S0 %.3g SGC %.3g -> SAE dox %.3f pred %.3f\n", fit$S0, fit$SGC,
            psae(fit$S0, fit$SGC, "dox"), psae(fit$S0, fit$SGC, "pred")))

out <- data.frame(param = names(fit), value = signif(unlist(fit), 5),
                  target = c(CL_U = "C0 dupilumab trough 73 mg/L", EC50_GC = "C1 Joly oral 91 % + BLISTER pred 91 %",
                             EMAX_TOP = "C2 Joly topical 99 %", EMAX_DOX = "C3 BLISTER doxycycline 74 %",
                             KA = "C5 Bernard relapse 47 %", HD = "C6 Joly survival 76/58 %",
                             HGC_D = "C6 Joly survival 76/58 %", S0 = "C7 BLISTER SAE 18/36 %",
                             SGC = "C7 BLISTER SAE 18/36 %")[names(fit)])
write.csv(out, "bp_fit.csv", row.names = FALSE)
print(out)
cat("fit time", format(Sys.time() - t_start), "\n")
