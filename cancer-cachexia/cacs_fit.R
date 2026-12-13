## =============================================================================
## Cancer cachexia QSP v1.1 — calibration of four parameters to four targets
## Run from cancer-cachexia/:  Rscript cacs_fit.R > cacs_fit_output.txt
## Writes cacs_fit.csv, which cacs_trials.R and the Shiny app read.
##
##  Background anticancer therapy in trial arms is DEFINED as stable disease
##  (cacs_trials.R), not fitted. A fit of a tumour kill rate to the ROMANA
##  placebo weight (-0.21 kg) needed ~0.1 /d, i.e. a complete response in every
##  patient, so the placebo arms are reported as a held-out miss instead.
##  C1 EMXANAG  anamorelin Emax on GHSR-1a signalling
##  C2 SLNW     maximal GH-driven lean body water
##              -> ROMANA 12-wk placebo-corrected BW +1.79 kg (2.06 / 1.52)
##                 and LBM +1.55 kg (1.46 / 1.63)  (Temel 2016)
##  C3 KDAPP    apparent in-vivo Kd of ponsegromab at the area postrema
##              -> phase 2, 100 mg q4w, 12-wk placebo-corrected BW +1.22 kg
##                 (Groarke 2024).  200 mg and 400 mg are held out.
##  C4 EMXESPU  espindolol Emax on proteasome flux
##              -> ACT-ONE 16-wk placebo-corrected BW: (0.54 + 0.21) kg/4 wk x 4
##                 = +3.0 kg (Stewart Coats 2016)
##
## Handgrip, fat, LBM of the other drugs, phase 1b, 200/400 mg ponsegromab,
## enobosarm, megestrol, olanzapine, dexamethasone and tocilizumab are NOT
## fitted; they are checked in cacs_validation.R.
## =============================================================================
if (file.exists("cacs_fit.csv")) file.remove("cacs_fit.csv")
source("cacs_trials.R")
t_start <- Sys.time()
set_fit <- function(k, v) FIT[[k]] <<- v

## C1 + C2 --------------------------------------------------------------------
obj12 <- function(lp) {
  set_fit("EMXANAG", exp(lp[1])); set_fit("SLNW", exp(lp[2]))
  if (any(lp < log(c(0.05, 0.05))) || any(lp > log(c(5, 15)))) return(1e3)
  d <- tryCatch(trial_diff(pat_trial, crit_romana, ev_anamorelin(84)), error = function(e) NULL)
  if (is.null(d)) return(1e3)
  ((d[["BW"]] - 1.79) / 1.79)^2 + ((d[["LBM"]] - 1.55) / 1.55)^2
}
o12 <- optim(log(c(FIT$EMXANAG, FIT$SLNW)), obj12, control = list(reltol = 1e-5, maxit = 120))
set_fit("EMXANAG", exp(o12$par[1])); set_fit("SLNW", exp(o12$par[2]))
d12 <- trial_diff(pat_trial, crit_romana, ev_anamorelin(84))
cat(sprintf("C1 EMXANAG = %.4f, C2 SLNW = %.3f kg  (ROMANA BW %+.2f / LBM %+.2f vs +1.79 / +1.55; grip %+.2f, not fitted)\n",
            FIT$EMXANAG, FIT$SLNW, d12[["BW"]], d12[["LBM"]], d12[["GRIP"]]))

## C3 -------------------------------------------------------------------------
f3 <- function(lk) {
  set_fit("KDAPP", exp(lk))
  trial_mix(MIX_PONS, crit_pons, ev_pons_p2(100))[["BW"]] - 1.22
}
r3 <- uniroot(f3, log(c(1, 5000)), tol = 1e-4)
set_fit("KDAPP", exp(r3$root))
cat(sprintf("C3 KDAPP = %.1f nM  (ponsegromab 100 mg BW %+.2f kg, target +1.22)\n",
            FIT$KDAPP, f3(r3$root) + 1.22))

## C4 -------------------------------------------------------------------------
f4 <- function(x) {
  set_fit("EMXESPU", x)
  trial_diff(pat_trial, crit_cachexia, ev_espindolol(112), weeks = 16)[["BW"]] - 3.0
}
lo <- f4(0); hi <- f4(1)
if (lo < 0 && hi > 0) {
  r4 <- uniroot(f4, c(0, 1), tol = 1e-4); set_fit("EMXESPU", r4$root)
} else {
  set_fit("EMXESPU", if (hi <= 0) 1 else 0)
  cat("C4: target not bracketed in [0, 1]; bound used\n")
}
cat(sprintf("C4 EMXESPU = %.3f  (ACT-ONE 16-wk BW %+.2f kg, target +3.0)\n",
            FIT$EMXESPU, f4(FIT$EMXESPU) + 3.0))

out <- data.frame(parameter = c("EMXANAG", "SLNW", "KDAPP", "EMXESPU"),
                  value = unlist(FIT[c("EMXANAG", "SLNW", "KDAPP", "EMXESPU")]),
                  target = c("ROMANA BW +1.79 kg", "ROMANA LBM +1.55 kg",
                             "ponsegromab 100 mg BW +1.22 kg", "ACT-ONE BW +3.0 kg at 16 wk"))
write.csv(out, "cacs_fit.csv", row.names = FALSE)
print(out, row.names = FALSE)
cat(sprintf("Fit time %.1f s\n", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
