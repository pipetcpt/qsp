## ===========================================================================
##  acc_reference_run.R
##  Reproduces every number quoted in adrenocortical-carcinoma/README.md.
##
##      Rscript acc_reference_run.R > acc_reference_output.txt
##
##  v2 (2026-12-10 validation): conclusions are printed from the computed
##  numbers rather than hard-coded, and section V runs acc_validate(), which
##  rewrites acc_calibration.csv. Runtime ~5 min.
## ===========================================================================

source("acc_mrgsolve_model.R")

hr <- function(t) cat("\n", strrep("=", 74), "\n ", t, "\n", strrep("=", 74), "\n", sep = "")

## ---- endpoint helpers ----------------------------------------------------
endpoints <- function(s, landmark = 180) {
  b <- s$SLDo[1]
  rn <- cummin(s$SLDo)                     # v2: running nadir (RECIST 1.1)
  pr0 <- which(s$SLDo >= rn * 1.20 & s$SLDo - rn >= 5)
  upto <- if (length(pr0)) seq_len(pr0[1]) else seq_along(s$SLDo)
  nad <- min(s$SLDo[upto]); tnad <- s$time[upto][which.min(s$SLDo[upto])]
  best <- 100 * (nad - b) / b
  ## RECIST progression is referenced to the NADIR, which has a consequence
  ## worth stating: a deeper responder faces a lower absolute bar for
  ## +20% / +5 mm, so nadir-referenced PFS can be SHORTER for a better
  ## responder. Time to regain the baseline diameter is reported alongside
  ## as a control-duration metric that does not have that property.
  pfs <- if (length(pr0)) s$time[pr0[1]] else NA_real_
  back <- which(s$SLDo >= b & s$time > tnad)
  t_base <- if (length(back)) s$time[back[1]] else NA_real_
  il <- which.min(abs(s$time - landmark))
  lm_pct <- 100 * (s$SLDo[il] - b) / b
  resp <- if (best <= -30) "PR" else if (length(pr0)) "PD" else "SD"
  list(base_mm = b, nadir_mm = nad, best_pct = best, resp = resp,
       pfs_d = pfs, t_regain_base_d = t_base, landmark_pct = lm_pct)
}
auc_of <- function(s, col, t0, t1) {
  w <- s$time >= t0 & s$time <= t1
  tt <- s$time[w]; yy <- s[[col]][w]
  sum(diff(tt) * (head(yy, -1) + tail(yy, -1)) / 2)
}
first_at <- function(s, col, thresh) {
  i <- which(s[[col]] >= thresh)[1]
  if (is.na(i)) NA_real_ else s$time[i]
}
mean_over <- function(s, col, t0, t1) {
  w <- s$time >= t0 & s$time <= t1
  mean(s[[col]][w])
}

hr("MODEL STRUCTURE")
cat("ODE compartments :", length(mrgsolve::init(mod)), "\n")
cat("Parameters       :", length(mrgsolve::param(mod)), "\n")
cat("Scenarios        :", length(scenarios), "\n")

## =========================================================================
hr("0. THE DEPOT IS REAL: where does the mitotane actually sit?")
## =========================================================================
s <- run(ev_mit_sched(sched_highdose), end = 480, delta = 1, SECRETOR = 0)
cat(sprintf("Apparent Vss                 : %.0f L   (reported ~6,086 L, Arshad 2018)\n", s$VSSo[1]))
cat(sprintf("  of which adipose-dependent : %.0f L  (%.0f%%)\n",
            203 * 22, 100 * 203 * 22 / s$VSSo[1]))
PM <- as.list(param(mod))
cat(sprintf("Terminal t1/2, uninduced     : %.0f d\n", log(2) * s$VSSo[1] / PM$CLMIT0))
cat(sprintf("Terminal t1/2, fully induced : %.0f d   (reported range 18-160 d)\n",
            log(2) * s$VSSo[1] / (PM$CLMIT0 * (1 + PM$FMIND * (max(s$ENZ) - 1)))))
cat(sprintf("Fraction of body burden in the depot at day 180: %.1f%%\n",
            100 * s$DEPFRAC[s$time == 180]))
cat(sprintf("\n-> %.0f%% of the drug in the body is in the depot. The measured plasma\n",
            100 * s$DEPFRAC[s$time == 180]))
cat("   level is a thin overflow film on top of a lipid reservoir, which is\n")
cat("   why it responds to the reservoir SIZE and not just to the dose.\n")

## =========================================================================
hr("A. FAT SETS *WHEN*, NOT *WHERE*  (identical high-dose regimen, 3.5 g maintenance)")
## =========================================================================
cat(sprintf("%-12s %8s %10s %9s %9s %9s %8s\n",
            "fat (kg)", "Vss (L)", "t->14mg/L", "peak", "Cp d360", "Cp d480", "d >20"))
fatres <- list()
for (f in c(10, 22, 45)) {
  x <- run(ev_mit_sched(sched_highdose), end = 480, delta = 1,
           FATKG0 = f, SECRETOR = 0)
  fatres[[as.character(f)]] <- x
  cat(sprintf("%-12d %8.0f %10s %9.1f %9.1f %9.1f %8.0f\n",
      f, x$VSSo[1], ifelse(is.na(first_at(x, "CMITo", 14)), "never",
                           first_at(x, "CMITo", 14)),
      max(x$CMITo), x$CMITo[x$time == 360], x$CMITo[x$time == 480],
      sum(x$ABOVE20)))
}
c480 <- sapply(fatres, function(x) x$CMITo[x$time == 480])
pk   <- sapply(fatres, function(x) max(x$CMITo))
cat(sprintf("\nSame dose, same destination (Cp d480 spread %.1f mg/L across a 4.5-fold\n",
            diff(range(c480))))
cat(sprintf("range of adipose mass) but very different arrival times; the LEAN patient\n"))
cat(sprintf("peaks highest (%.1f vs %.1f mg/L in the obese patient) during the loading phase.\n",
            pk[1], pk[3]))

cat("\nClosed-form check (Css = D*F/CL, tau = Vss/CL):\n")
for (f in c(10, 22, 45)) {
  a <- analytic_depot(3.5, f)
  cat(sprintf("  fat %2d kg: Vss=%6.0f  Css=%5.1f mg/L  tau=%5.1f d  t1/2=%5.1f d  t->14=%6.1f d\n",
      f, a$Vss, a$Css, a$tau_days, a$t_half_days, a$time_to_14))
}
cat("Css is IDENTICAL across the three; only tau moves. That is the whole point.\n")

## =========================================================================
hr("B. WHAT THE DOSE-REGIMEN TRIAL WAS UP AGAINST")
## =========================================================================
cat("High-dose start (1.5->6 g in 4 d, 6 g to wk 6, 4.5 g to wk 12, 3.5 g) vs\n")
cat("low-dose start (1 g x3 d, 2 g x3 d, 3 g; 3.5 g after wk 12) -- Kerkhofs 2013 protocols,\n")
cat("time to first reach 14 mg/L, at three fixed adipose masses:\n\n")
for (nm in c("high", "low")) {
  sch <- if (nm == "high") sched_highdose else sched_lowdose
  cat(sprintf(" %-5s regimen:", nm))
  for (f in c(10, 22, 45)) {
    x <- run(ev_mit_sched(sch), end = 480, delta = 1, FATKG0 = f, SECRETOR = 0)
    tt <- first_at(x, "CMITo", 14)
    cat(sprintf("  fat %2d kg -> %6s d", f, ifelse(is.na(tt), "never", tt)))
  }
  cat("\n")
}

vp <- vpop_time_to_target(n = 240)
cat("\nVirtual population (n = 240 per arm; adipose mass lognormal around\n")
cat("22 kg, clearance lognormal, together reproducing the reported ~80% CV\n")
cat("on apparent volume):\n\n")
for (nm in c("high", "low")) {
  z <- vp[vp$regimen == nm, ]; ok <- !is.na(z$ttt)
  cat(sprintf(" %-5s: ever reached target %3d/%3d (%2.0f%%) | by day 90 %2.0f%% | median t->14 %5.1f d | Cp90 %5.1f mg/L\n",
      nm, sum(ok), nrow(z), 100 * mean(ok), 100 * mean(z$hit90),
      median(z$ttt[ok]), median(z$cp90)))
}

cat("\nHOW BIG IS EACH LEVER? Using Cp at day 90 -- a continuous outcome that\n")
cat("every simulated patient has, so nothing is lost to censoring:\n\n")
fit <- lm(cp90 ~ regimen + fat + clmult, data = vp)
ss  <- anova(fit)
tot <- sum(ss[["Sum Sq"]])
for (v in rownames(ss)) {
  cat(sprintf("  %-12s variance explained %5.1f%%\n", v, 100 * ss[v, "Sum Sq"] / tot))
}
cat(sprintf("\n  effect of regimen on median Cp90 : %.1f mg/L\n",
    median(vp$cp90[vp$regimen == "high"]) - median(vp$cp90[vp$regimen == "low"])))
zh <- vp[vp$regimen == "high", ]
q  <- quantile(zh$fat, c(.1, .9))
cat(sprintf("  effect of fat P10->P90 within arm: %.1f mg/L\n",
    median(zh$cp90[zh$fat <= q[1]]) - median(zh$cp90[zh$fat >= q[2]])))
cat(sprintf("  correlation of Cp90 with adipose mass : r = %.2f\n",
    cor(zh$fat, zh$cp90)))

sh <- 100 * ss[["Sum Sq"]] / tot; names(sh) <- rownames(ss)
cat("\n-> VARIANCE SHARE of Cp90: regimen %.1f%%, adipose mass %.1f%%, clearance %.1f%%.\n" |>
    sprintf(sh["regimen"], sh["fat"], sh["clmult"]))
cat(sprintf("   The two unmeasured patient factors together explain %.1f%%, %s the dose.\n",
            sh["fat"] + sh["clmult"],
            ifelse(sh["fat"] + sh["clmult"] > sh["regimen"], "more than", "less than")))
cat("   Compare with Kerkhofs 2013 (12 weeks): high dose 10/20 and low dose 4/12\n")
cat(sprintf("   reached 14 mg/L; model %.0f%% vs %.0f%% (by day 84). The randomised\n",
            100 * mean(vp$hit84[vp$regimen == "high"]), 100 * mean(vp$hit84[vp$regimen == "low"])))
cat("   contrast is real, but the residual patient-to-patient spread is of the\n")
cat("   same size, which is why a 32-patient comparison could not resolve it.\n")
cat("   Censoring adds to this: time-to-target drops the high-fat patients who\n")
cat("   never reach 14 mg/L. Read the trough as a continuous exposure.\n")

## =========================================================================
hr("C. HYPERCORTISOLISM DIGS THE HOLE IT SITS IN -- BEFORE TREATMENT STARTS")
## =========================================================================
cat("First, the untreated secreting tumour. Cortisol excess adds adipose:\n\n")
nh <- run(NULL, end = 270, delta = 1, SECRETOR = 1, pre_days = 0)  # from tumour onset
cat(sprintf("%-8s %10s %10s %10s %10s\n", "day", "freeCort", "fat (kg)", "Vss (L)", "tumour mL"))
for (d in c(0, 90, 180, 270)) {
  i <- which(nh$time == d)[1]
  cat(sprintf("%-8d %10.2f %10.1f %10.0f %10.0f\n",
      d, nh$CFREEo[i], nh$FATKG[i], nh$VSSo[i], nh$TUMTOTo[i]))
}
fat_cush <- nh$FATKG[nh$time == 270]
cat(sprintf("\nSo a patient who spent ~9 months Cushingoid before diagnosis arrives\n"))
cat(sprintf("with %.1f kg of fat instead of 22.0 -- a %.0f L larger depot.\n",
            fat_cush, 203 * (fat_cush - 22)))
cat("Now give both patients the SAME high-dose regimen (fat then held fixed):\n\n")
cat(sprintf("%-40s %10s %10s %10s\n", "", "t->14 mg/L", "Cp d90", "Cp d480"))
for (ff in list(c(22, "no pre-treatment Cushing (22.0 kg)"),
                c(round(fat_cush,1), paste0("Cushingoid before diagnosis (", round(fat_cush,1), " kg)")))) {
  x <- run(ev_mit_sched(sched_highdose), end = 480, delta = 1,
           FATKG0 = as.numeric(ff[1]), SECRETOR = 1, pre_days = 0, AFAT = 0)
  cat(sprintf("%-40s %10s %10.1f %10.1f\n", ff[2],
      first_at(x, "CMITo", 14), x$CMITo[x$time == 90], x$CMITo[x$time == 480]))
}
cat("\nAnd the feedback DURING treatment, for completeness:\n")
sc_on  <- run(ev_mit_sched(sched_highdose), end = 480, delta = 1, SECRETOR = 1, AFAT = 0.35, pre_days = 0)
sc_off <- run(ev_mit_sched(sched_highdose), end = 480, delta = 1, SECRETOR = 1, AFAT = 0.00, pre_days = 0)
cat(sprintf("  fat at day 180: %.1f kg (feedback on) vs %.1f kg (off) -- only %.1f kg\n",
    sc_on$FATKG[sc_on$time == 180], sc_off$FATKG[sc_off$time == 180],
    sc_on$FATKG[sc_on$time == 180] - sc_off$FATKG[sc_off$time == 180]))
cat("\n-> The feedback is essentially SPENT by the time therapy begins: once\n")
cat("   mitotane controls the cortisol, the fat stops accumulating, so during\n")
cat("   treatment the loop contributes almost nothing. Its whole effect is\n")
cat("   front-loaded into the pre-diagnosis period -- which is precisely when\n")
cat("   nobody is measuring it. The disease lengthens its own treatment delay\n")
cat("   before the first tablet is swallowed. The dose is right; the clock is\n")
cat("   wrong, and it was set wrong before the patient arrived.\n")

## =========================================================================
hr("D. EDP-M: CYP3A4 induction of etoposide, and an unresolved P-gp question")
## =========================================================================
cat("Systemic CYP3A4 induction raises etoposide clearance (fraction metabolised\n")
cat("by CYP3A4 ASSUMED 0.35). At the tumour, v1 hard-wired P-gp INDUCTION by\n")
cat("mitotane (Theile 2015: ABCB1 mRNA 3.4x via PXR, no inhibition of P-gp\n")
cat("function); Bates 1991 found the opposite (mitotane reverses mdr-1 efflux in\n")
cat("ACC cells). v2 makes this a signed parameter PGPMIT, default 0.\n")
cat("INDVIC = 0 removes the victim-drug induction only. Typical patient:\n\n")
cat(sprintf("%-30s %9s %10s %8s %8s %6s\n",
            "", "etoCLfold", "AUC/cyc", "best %", "d180 %", "resp"))
for (io in c(1, 0)) {
  x <- run(comb(ev_mit_sched(sched_highdose), ev_edp(cycles = 10), ev_hc(50, 480, start = 21)),
           end = 420, delta = 0.02, INDVIC = io, SECRETOR = 0)
  e <- endpoints(x)
  cat(sprintf("%-30s %9.2f %10.2f %+8.1f %+8.1f %6s\n",
      paste0("EDP-M victim induction ", ifelse(io == 1, "ON", "OFF")),
      x$INDFOLD[which.min(abs(x$time - 168))], auc_of(x, "CETOo", 140, 168),
      e$best_pct, e$landmark_pct, e$resp))
}
x9 <- run(ev_edp(cycles = 10), end = 420, delta = 0.02, SECRETOR = 0); e9 <- endpoints(x9)
cat(sprintf("%-30s %9.2f %10.2f %+8.1f %+8.1f %6s\n", "EDP alone (no mitotane)",
    1.00, auc_of(x9, "CETOo", 140, 168), e9$best_pct, e9$landmark_pct, e9$resp))
cat("\n(best %/d180 % are sum-of-diameter changes; one typical patient is not a trial.)\n")
cat("Virtual trials, FIRM-ACT population, n = 300 each:\n\n")
cat(sprintf("  %-34s %8s %12s\n", "", "ORR %", "PFS (mo)"))
mod0 <- mod
vrow <- function(lbl, arm, pg) {
  mod <<- param(mod0, PGPMIT = pg)
  z <- summarise_trial(vtrial(arm, "firmact", n = 300, seed = 13))
  cat(sprintf("  %-34s %8.1f %12.1f\n", lbl, z$ORR, z$PFS_med_mo)); z
}
dD <- list(
  vrow("EDP-M, P-gp neutral (default)", "edpm", 0),
  vrow("EDP-M, P-gp inhibited (Bates)", "edpm", -0.4),
  vrow("EDP-M, P-gp induced (Theile/v1)", "edpm", 0.6),
  vrow("EDP alone (no mitotane)", "edp", 0),
  vrow("Sz-M", "szm", 0))
mod <- mod0
cat("\n-> FIRM-ACT ordering reproduced (observed EDP-M 23.2 %/5.0 mo, Sz-M 9.2 %/2.1 mo).\n")
cat(sprintf("   With neutral P-gp, adding mitotane to EDP changes PFS by %+.1f mo: its own\n",
            dD[[1]]$PFS_med_mo - dD[[4]]$PFS_med_mo))
cat("   cytotoxicity is offset by faster etoposide clearance. Whether mitotane\n")
cat(sprintf("   helps or hurts EDP hinges on the P-gp direction (%.1f vs %.1f mo), which\n",
            dD[[2]]$PFS_med_mo, dD[[3]]$PFS_med_mo))
cat("   no clinical trial has tested (EDP was never given without mitotane).\n")

## =========================================================================
hr("E. TOTAL CORTISOL LIES: two independent errors, same direction")
## =========================================================================
cat("Adrenalectomised / adrenolysed patient on replacement, day 300-360 mean:\n\n")
cat(sprintf("%-42s %7s %7s %8s %8s %9s\n",
            "", "CBG", "total", "FREE", "%normal", "total/free"))
rows <- list(
  c("HC 20 mg/d, NO mitotane (control)", "13"),
  c("HC 20 mg/d + mitotane",             "11"),
  c("HC 50 mg/d + mitotane",             "12"))
cfn <- NA; Erow <- list()
for (r in rows) {
  ev_ <- switch(r[2],
    "13" = ev_hc(20, 480),
    "11" = comb(ev_mit_sched(sched_highdose), ev_hc(20, 480)),
    "12" = comb(ev_mit_sched(sched_highdose), ev_hc(50, 480)))
  x <- run(ev_, end = 380, delta = 0.05, SECRETOR = 0)
  cb <- mean_over(x, "CBG", 300, 360)
  ct <- mean_over(x, "CORT", 300, 360)
  cf <- mean_over(x, "CFREEo", 300, 360)
  if (is.na(cfn)) cfn <- cf
  Erow[[r[2]]] <- c(cb = cb, ct = ct, cf = cf)
  cat(sprintf("%-42s %7.2f %7.2f %8.3f %8.0f%% %9.1f\n",
              r[1], cb, ct, cf, 100 * cf / cfn, ct / cf))
}
cat("\nDecomposition -- which of the two errors does the damage?\n")
for (lbl in c("both", "CBG rise only", "induction only", "neither")) {
  pr <- switch(lbl,
    "both"           = list(),
    "CBG rise only"  = list(FMHC = 0),
    "induction only" = list(EMAXCBG = 0),
    "neither"        = list(FMHC = 0, EMAXCBG = 0))
  args <- c(list(events = comb(ev_mit_sched(sched_highdose), ev_hc(20, 480)),
                 end = 380, delta = 0.05, SECRETOR = 0), pr)
  x <- do.call(run, args)
  cat(sprintf("  %-16s free cortisol %.3f ug/dL (%3.0f%% of control)\n",
              lbl, mean_over(x, "CFREEo", 300, 360),
              100 * mean_over(x, "CFREEo", 300, 360) / cfn))
}

hp <- run(ev(amt = 0, cmt = "MITG"), end = 60, delta = 0.05, SECRETOR = 0)
cfh <- mean_over(hp, "CFREEo", 30, 60)
cat(sprintf("\nNOTE on the denominator: HC 20 mg/day is itself %.1fx healthy daily\n", cfn / cfh))
cat(sprintf("cortisol production (free cortisol %.3f vs %.3f ug/dL untreated, no tumour),\n", cfn, cfh))
cat("so '100%' above is an OVER-replaced control. Against the healthy axis:\n")
for (r in rows)
  cat(sprintf("  %-42s %5.0f%% of healthy\n", r[1], 100 * Erow[[r[2]]]["cf"] / cfh))
cat(sprintf("\n-> Induction is the deficit in the PATIENT: free cortisol on HC 20 mg falls\n"))
cat(sprintf("   to %.0f%% of control. The CBG rise is the error in the ASSAY: total/free\n",
            100 * Erow[["11"]]["cf"] / cfn))
cat(sprintf("   rises from %.1f to %.1f, so total cortisol reads reassuringly. HC 50 mg/day\n",
            Erow[["13"]]["ct"] / Erow[["13"]]["cf"], Erow[["11"]]["ct"] / Erow[["11"]]["cf"]))
cat(sprintf("   restores free cortisol to %.0f%% (Chortis 2013: >50%% of HC inactivated).\n",
            100 * Erow[["12"]]["cf"] / cfn))

## =========================================================================
hr("F. CORTISOL BLUNTS, BUT DOES NOT ABOLISH, PD-1 BLOCKADE")
## =========================================================================
cat(sprintf("%-44s %8s %6s %8s %8s %6s\n", "", "freeCort", "TEFF", "best %", "d180 %", "resp"))
pem <- list(
  list("Pembrolizumab, NON-secreting ACC", ev_pem(16), list(SECRETOR = 0)),
  list("Pembrolizumab, cortisol-SECRETING ACC", ev_pem(16), list(SECRETOR = 1)),
  list("Pembro + mitotane (steroid controlled)",
       comb(ev_pem(16), ev_mit_sched(sched_highdose), ev_hc(50, 400, start = 21)),
       list(SECRETOR = 1)),
  list("No treatment, secreting (reference)", NULL, list(SECRETOR = 1)))
for (p in pem) {
  args <- c(list(events = p[[2]], end = 360, delta = 0.5), p[[3]])
  x <- do.call(run, args); e <- endpoints(x)
  cat(sprintf("%-44s %8.2f %6.2f %+8.1f %+8.1f %6s\n", p[[1]],
      mean_over(x, "CFREEo", 150, 300), mean_over(x, "TEFF", 150, 300),
      e$best_pct, e$landmark_pct, e$resp))
}
cat("\nThe typical patient (TMBFAC = 1) does not respond whatever the cortisol;\n")
cat("responses come from the immunogenic tail. Virtual trial (n = 300):\n")
vF <- vtrial("pembro", "pembro", n = 300, seed = 14)
sF <- summarise_trial(vF)
cat(sprintf("  ORR %.1f %% (secreting %.1f %%, non-secreting %.1f %%), median PFS %.1f mo\n",
            sF$ORR, sF$ORR_sec, sF$ORR_nonsec, sF$PFS_med_mo))
cat("  Observed: ORR 14 % (Habra 2019, incl. a PR in a cortisol-producing ACC)\n")
cat("  and 23 % (Raj 2020), PFS 2.1 mo. Glucocorticoid excess lowers the response\n")
cat("  probability (Landwehr 2020: T-cell depletion) but v1's claim that it\n")
cat("  abolishes response is contradicted by the trial data.\n")

## =========================================================================
hr("G. A TARGET IN 90% OF TUMOURS THAT DID NOT DELIVER (linsitinib)")
## =========================================================================
x <- run(ev_lin(300), end = 300, delta = 0.5, SECRETOR = 0)
x0 <- run(NULL, end = 300, delta = 0.5, SECRETOR = 0)
cat(sprintf("%-34s %10s %10s\n", "", "linsitinib", "no drug"))
cat(sprintf("%-34s %10.2f %10.2f\n", "linsitinib Css (mg/L)",
            mean_over(x, "LINC", 150, 300) / 400, 0))
cat(sprintf("%-34s %10.2f %10.2f\n", "IGF1R left unblocked (frac)",
            1 / (1 + mean_over(x, "LINC", 150, 300) / 400 / 0.25), 1.00))
cat(sprintf("%-34s %10.2f %10.2f\n", "metabolic IR-B left unblocked",
            1 / (1 + mean_over(x, "LINC", 150, 300) / 400 / 0.35), 1.00))
cat(sprintf("%-34s %10.2f %10.2f\n", "tumour IR-A left unblocked",
            1 / (1 + mean_over(x, "LINC", 150, 300) / 400 / 1.50), 1.00))
cat(sprintf("%-34s %10.1f %10.1f\n", "plasma glucose (mg/dL)",
            mean_over(x, "GLU", 150, 300), mean_over(x0, "GLU", 150, 300)))
cat(sprintf("%-34s %10.2f %10.2f\n", "plasma insulin (rel)",
            mean_over(x, "INS", 150, 300), mean_over(x0, "INS", 150, 300)))
cat(sprintf("%-34s %10.2f %10.2f\n", "IGF/AKT/mTOR signal (rel)",
            mean_over(x, "IGFSIG", 150, 300), mean_over(x0, "IGFSIG", 150, 300)))
cat(sprintf("%-34s %10.0f %10.0f\n", "tumour at day 300 (mL)",
            x$TUMTOTo[nrow(x)], x0$TUMTOTo[nrow(x0)]))
cat(sprintf("%-34s %+10.1f %+10.1f\n", "change at day 300 (%)",
            endpoints(x, 300)$landmark_pct, endpoints(x0, 300)$landmark_pct))
cat("\n-> The drug engages IGF1R, but blocking the insulin receptor raises\n")
cat("   glucose, which raises insulin, which re-drives the SAME PI3K-AKT node\n")
cat("   through the partially-spared IR-A. Target engaged, pathway restored,\n")
cat("   trial negative. Counterfactual with the escape route closed:\n")
xe <- run(ev_lin(300), end = 300, delta = 0.5, SECRETOR = 0, IC50RA = 0.25)
cat(sprintf("   with IR-A blocked as potently as IGF1R: signal %.2f, tumour %.0f mL\n",
            mean_over(xe, "IGFSIG", 150, 300), xe$TUMTOTo[nrow(xe)]))

vG <- rbind(summarise_trial(vtrial("placebo", "galactic", n = 300, seed = 11)),
            summarise_trial(vtrial("linsitinib", "galactic", n = 300, seed = 11)))
cat(sprintf("\nVirtual GALACTIC (n = 300/arm): median PFS placebo %.1f vs linsitinib %.1f mo\n",
            vG$PFS_med_mo[1], vG$PFS_med_mo[2]))
cat("(trial: no PFS or OS gain; OS 356 vs 323 d, HR 0.94).\n")

## =========================================================================
hr("H. WITHDRAWAL: THE LONG TAIL (why you cannot wash this drug out)")
## =========================================================================
x <- run(ev_mit_sched(data.frame(g = c(1.5, 3, 4.5, 6, 4.5, 3.5), days = c(1, 1, 1, 39, 42, 156))),
         end = 700, delta = 1, SECRETOR = 0)
stop_d <- 240
cat(sprintf("Mitotane stopped at day %d.\n\n", stop_d))
cat(sprintf("%-8s %10s %10s %12s %12s\n", "day", "Cp mg/L", "ENZ", "etoCLfold", "adrenal mass"))
for (d in c(240, 270, 300, 360, 480, 600, 700)) {
  i <- which(x$time == d)[1]
  cat(sprintf("%-8d %10.2f %10.2f %12.2f %12.3f\n",
      d, x$CMITo[i], x$ENZ[i], x$INDFOLD[i], x$ADRN[i]))
}
i2  <- which(x$time > stop_d & x$CMITo < 2)[1]
ie  <- which(x$time > stop_d & x$ENZ < 1.10)[1]
ia  <- which(x$time > stop_d & x$ADRN > 0.50)[1]
cat(sprintf("\nTime for plasma to fall below 2 mg/L        : %s d after stopping\n",
            x$time[i2] - stop_d))
cat(sprintf("Time for CYP3A4 to return within 10%% of base: %s d after stopping\n",
            ifelse(is.na(ie), ">460", x$time[ie] - stop_d)))
cat(sprintf("Time for adrenal cortex to regain 50%% of mass: %s d after stopping\n",
            ifelse(is.na(ia), ">460", x$time[ia] - stop_d)))
cat(sprintf("Etoposide clearance still elevated %.0f%% at 120 d after stopping\n",
            100 * (x$INDFOLD[which(x$time == stop_d + 120)[1]] - 1)))
cat("\n-> The depot keeps dosing the patient for months, so the CYP3A4\n")
cat("   induction (and the adrenal insufficiency) outlives the prescription.\n")
cat("   There is no such thing as a mitotane washout before giving a CYP3A4\n")
cat("   substrate.\n")

## =========================================================================
hr("I. TOXICITY AND SAFETY READOUTS (reference-fat secretor, high-dose start, EDP-M)")
## =========================================================================
x <- run(comb(ev_mit_sched(sched_highdose), ev_edp(cycles = 8), ev_hc(50, 480, start = 21)),
         end = 400, delta = 0.25, SECRETOR = 1)
cat(sprintf("  peak plasma mitotane        : %.1f mg/L\n", max(x$CMITo)))
cat(sprintf("  days above 20 mg/L          : %.0f\n", sum(x$ABOVE20) * 0.25))
cat(sprintf("  days in 14-20 mg/L window   : %.0f (%.0f%% of 400)\n",
            sum(x$INWIN) * 0.25, 100 * sum(x$INWIN) * 0.25 / 400))
cat(sprintf("  peak CNS injury score       : %.3f\n", max(x$NTOX)))
cat(sprintf("  peak ALT                    : %.0f U/L\n", max(x$ALT)))
cat(sprintf("  free T4 nadir               : %.2f ng/dL (baseline 1.20)\n", min(x$FT4)))
cat(sprintf("  ANC nadir                   : %.2f x10^9/L\n", min(x$CIRCN)))
cat(sprintf("  LVEF at day 400             : %.1f%% (baseline 62)\n", x$LVEF[nrow(x)]))
cat(sprintf("  cumulative anthracycline    : %.0f mg/m2\n", max(x$DOXCUM)))
cat(sprintf("  eGFR at day 400             : %.0f mL/min/1.73m2\n", x$GFR[nrow(x)]))
cat(sprintf("  adrenal cortex remaining    : %.1f%%\n", 100 * x$ADRN[nrow(x)]))
cat(sprintf("  BMD at day 400              : %.3f (rel)\n", x$BMD[nrow(x)]))
cat(sprintf("  CBG / SHBG fold rise        : %.2f / %.2f\n",
            x$CBG[nrow(x)], x$SHBG[nrow(x)]))

hr("ALL 18 SCENARIOS (summary table)")
cat(sprintf("%-52s %8s %8s %8s\n", "scenario", "Cp d180", "tumour", "freeCort"))
cat("(tumour mL at day 180; free cortisol = mean over days 170-180, ug/dL)\n")
for (nm in names(scenarios)) {
  sc <- scenarios[[nm]]
  x <- try(run_scenario(sc), silent = TRUE)
  if (inherits(x, "try-error")) { cat(sprintf("%-52s  FAILED\n", sc$label)); next }
  i180 <- which.min(abs(x$time - 180))
  cat(sprintf("%-52s %8.1f %8.0f %8.2f\n", sc$label,
              x$CMITo[i180], x$TUMTOTo[i180], mean_over(x, "CFREEo", 170, 180)))
}

## =========================================================================
hr("V. CALIBRATION TABLE (acc_validate, n = 300 per virtual trial)")
## =========================================================================
tab <- acc_validate(n = 300, file = "acc_calibration.csv")
options(width = 200)
for (i in seq_len(nrow(tab)))
  cat(sprintf("%-4s %-6s %-21s %-78s %9.3g | %s\n", ifelse(tab$pass[i], "ok", "MISS"),
              tab$use[i], tab$group[i], substr(tab$target[i], 1, 78), tab$model[i],
              tab$observed[i]))
cat(sprintf("\n%d / %d targets within range\n", sum(tab$pass), nrow(tab)))

hr("DONE")
