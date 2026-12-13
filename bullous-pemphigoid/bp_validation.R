## =============================================================================
## Bullous pemphigoid v2 — validation suite
## Uses the fitted parameters (bp_fit.csv) and NEW population seeds, so fitted
## targets are re-checked on patients the fit never saw.
## Writes bp_calibration.csv.  Run from bullous-pemphigoid/:
##   Rscript bp_validation.R > bp_validation_output.txt
## =============================================================================
source("bp_trials.R")
t0 <- Sys.time()
N <- 400
res <- list()
chk <- function(type, id, what, source, model, lo, hi, target = NA) {
  pass <- !is.na(model) && model >= lo && model <= hi
  res[[length(res) + 1]] <<- data.frame(type = type, id = id, check = what, source = source,
    target = target, range = sprintf("%g-%g", lo, hi), model = signif(model, 3), pass = pass)
  cat(sprintf("[%s] %-6s %-62s model %8.3g  range %g-%g\n", ifelse(pass, "PASS", "MISS"), id, what, model, lo, hi))
}

## ---------------- structural ----------------
o <- run_bp(NULL, end = 30, delta = 1)
chk("structural", "S1", "Untreated presenting state drift over 30 d (max rel. change)", "steady state",
    max(abs(o$NB[31] / o$NB[1] - 1), abs(o$IGG[31] / o$IGG[1] - 1)), 0, 0.05)
o <- run_bp(NULL, end = 365, A0 = 1e-6)
chk("structural", "S2", "No autoimmunity (A0 ~ 0): new blisters/day at 1 y", "healthy skin", max(o$NB), 0, 1e-3)
o <- run_bp(NULL, end = 1095)
chk("structural", "S3", "Untreated BP persists at 1 y (NB / NB0)", "chronic course (Langan 2008)", o$NB[366] / o$NB[1], 0.3, 1.2)
chk("structural", "S4", "Untreated BP remits slowly: NB(3 y) < NB(1 y)", "self-limited over years", as.numeric(o$NB[1096] < o$NB[366]), 1, 1)
o0 <- run_bp(NULL, end = 60); o1 <- run_bp(dox_ev(60), end = 60)
chk("structural", "S5", "Doxycycline does not change anti-BP180 IgG (ratio d60)", "no immunomodulation assumed",
    o1$IGG[61] / o0$IGG[61], 0.99, 1.01)
pop <- bp_population(2000, 9001); b <- baseline(pop)
chk("structural", "S6", "Presenting population: extensive (>10 new blisters/day)", "Joly 2002: 188/341", mean(b$NB > 10), 0.40, 0.70, 0.55)
chk("structural", "S7", "Of >=3 blisters, moderate-severe (>=10 blisters)", "BLISTER 68 %", mean(b$BLISTERS[b$BLISTERS >= 3] >= 10), 0.55, 0.80, 0.68)
chk("structural", "S8", "Blood eosinophilia (>0.5 x10^9/L) at presentation", "~50-60 % (Jones 2021)", mean(b$EOS > 0.5), 0.40, 0.75)
chk("structural", "S9", "Correlation anti-BP180 IgG vs activity at presentation (Spearman)", "Schmidt 2000",
    cor(b$IGG, b$BPDAI, method = "spearman"), 0.3, 1)

## ---------------- PK ----------------
o <- run_bp(ev(cmt = "PRED_GUT", amt = 20), end = 1, delta = 1 / 96)
chk("PK", "P1", "Prednisone 20 mg: prednisolone Cmax (ng/mL)", "total prednisolone", max(o$Cpred_ngmL), 200, 600)
chk("PK", "P2", "Prednisolone t1/2 (h)", "2-4 h", log(2) * as.numeric(param(mod)$V_P) / as.numeric(param(mod)$CL_P) * 24, 2, 4)
o <- run_bp(dox_ev(14), end = 14, delta = 1 / 24)
chk("PK", "P3", "Doxycycline 200 mg/d steady-state Cmax (mg/L)", "Saivin 1988", max(o$Cdox_mgL[o$time > 12]), 3, 7)
chk("PK", "P4", "Doxycycline t1/2 (h)", "Saivin 1988: 15-25 h", log(2) * as.numeric(param(mod)$V_D) / as.numeric(param(mod)$CL_D) * 24, 15, 25)
o <- run_bp(dup_ev(32), end = 224)
chk("PK", "P5", "Dupilumab 300 mg q2w trough at week 30 (mg/L) [fitted C0]", "Kamal 2022: 73", o$Cdup_mgL[o$time == 210], 60, 90, 73)
o <- run_bp(oma_ev(300, 28, 13), end = 364)
chk("PK", "P6", "Omalizumab terminal t1/2 (d)", "~26 d", log(2) * as.numeric(param(mod)$V_O) / as.numeric(param(mod)$CL_O), 19, 30)
chk("PK", "P7", "Omalizumab 300 mg q4w: free IgE suppression at steady state", "Lowe 2009: >95 %", 1 - o$FREE_IGE[o$time == 336], 0.93, 0.995)
o <- run_bp(rtx_ev(), end = 400)
chk("PK", "P8", "Rituximab 1 g x2: Cmax (mg/L)", "Ng 2005", max(o$Crtx_mgL), 250, 550)
chk("PK", "P9", "CD20+ B cells < 5 % by day 14", "complete depletion", as.numeric(o$BCELL[o$time == 14] < 0.05), 1, 1)
chk("PK", "P10", "Day B cells return to 50 %", "Thiel 2017: ~6-12 months", min(o$time[o$time > 30 & o$BCELL > 0.5]), 180, 365)

## ---------------- fitted targets on new seeds ----------------
j <- trial_joly2002(N, seed = 3101)
chk("fitted", "C1a", "Joly 2002 extensive: oral prednisone 1 mg/kg control d21", "91 %", j$control_oral, 0.86, 0.96, 0.91)
chk("fitted", "C2", "Joly 2002 extensive: clobetasol 40 g/d control d21", "99 %", j$control_top, 0.96, 1, 0.99)
chk("fitted", "C6a", "Joly 2002 extensive: 1-year survival, topical", "76 %", j$surv_top, 0.70, 0.82, 0.76)
chk("fitted", "C6b", "Joly 2002 extensive: 1-year survival, oral", "58 %", j$surv_oral, 0.52, 0.64, 0.58)
bl <- trial_blister(N, seed = 3102)
chk("fitted", "C1b", "BLISTER prednisolone: <=3 blisters at week 6", "91 %", bl$resp_pred, 0.86, 0.96, 0.91)
chk("fitted", "C3", "BLISTER doxycycline: <=3 blisters at week 6", "74 %", bl$resp_dox, 0.68, 0.80, 0.74)
chk("fitted", "C7a", "BLISTER related grade 3-5 AEs at 52 wk, prednisolone", "36 %", bl$sae_pred, 0.30, 0.42, 0.36)
chk("fitted", "C7b", "BLISTER related grade 3-5 AEs at 52 wk, doxycycline", "18 %", bl$sae_dox, 0.13, 0.23, 0.18)
be <- trial_bernard(N, seed = 3103)
chk("fitted", "C5", "Bernard 2009: relapse within 12 mo after stopping", "45/96 = 47 %", be$relapse, 0.37, 0.57, 0.47)

## ---------------- held-out ----------------
chk("held-out", "H1", "BLISTER difference pred - doxy (<=3 blisters)", "18.6 % (90 % CI 11-26)", bl$resp_pred - bl$resp_dox, 0.11, 0.26, 0.186)
chk("held-out", "H2", "Joly 2002 extensive: severe complications oral / topical ratio", "54 % / 29 % = 1.86", j$sae_oral / j$sae_top, 1.4, 2.6, 1.86)
jm <- trial_joly2002(N, seed = 3104, stratum = "moderate")
chk("held-out", "H3", "Joly 2002 moderate: control d21 difference (oral - topical)", "no significant difference", jm$control_oral - jm$control_top, -0.06, 0.06, 0)
chk("held-out", "H4", "Joly 2002 moderate: 1-y survival difference (topical - oral)", "no significant difference", jm$surv_top - jm$surv_oral, -0.08, 0.08, 0)
jd <- j$death_oral; hi <- j$igg0 >= quantile(j$igg0, 2 / 3); lo <- j$igg0 <= quantile(j$igg0, 1 / 3)
chk("held-out", "H5", "1-y mortality, top vs bottom tertile anti-BP180 IgG (ratio)", "Holtsche 2018: higher IgG, higher mortality", mean(jd[hi]) / mean(jd[lo]), 1.05, 3)
j9 <- trial_joly2009(N, seed = 3105)
chk("held-out", "H6", "Joly 2009: standard regimen control d21", "100 %", j9$control_std, 0.96, 1, 1)
chk("held-out", "H7", "Joly 2009: mild regimen control d21", "98 %", j9$control_mild, 0.93, 1, 0.98)
chk("held-out", "H8", "Joly 2009: reduction in cumulative cream, mild vs standard", "70 %", j9$cream_reduction, 0.55, 0.85, 0.70)
chk("held-out", "H9", "Bernard 2009: mean time to relapse (months)", "3.2", be$t_rel_mo, 1.5, 5, 3.2)
chk("held-out", "H10", "Bernard 2009: anti-BP180 ELISA positive (>=9 U/mL) at stop", "34/57 = 60 %", be$elisa_pos, 0.45, 0.75, 0.60)
chk("held-out", "H11", "Bernard 2009: relapse odds ratio, ELISA >=27 vs <27 U/mL", "OR 11 (1.3-94)", min(be$or_hi, 1e3), 1.3, 1e3, 11)
lb <- trial_liberty(N, seed = 3106)
chk("held-out", "H12", "LIBERTY-BP: sustained remission wk36, dupilumab", "20.0 % (sponsor)", lb$sr_dup, 0.12, 0.30, 0.20)
chk("held-out", "H13", "LIBERTY-BP: sustained remission wk36, placebo", "4.0 % (sponsor)", lb$sr_pbo, 0, 0.10, 0.04)
chk("held-out", "H14", "LIBERTY-BP: itch >=4-point reduction wk16, dupilumab", "38.3 % (sponsor)", lb$itch_dup, 0.25, 0.52, 0.383)
chk("held-out", "H15", "LIBERTY-BP: itch >=4-point reduction wk16, placebo", "10.5 % (sponsor)", lb$itch_pbo, 0, 0.22, 0.105)
chk("held-out", "H16", "Dupilumab + OCS: disease control by week 4", "Zhao 2023: 87 %", lb$dc4_dup, 0.80, 0.98, 0.87)
rp <- refractory_pop(N, seed = 3107)
sl_n <- second_line(rp, "none"); sl_o <- second_line(rp, "omalizumab"); sl_oh <- second_line(rp, "omalizumab_hi"); sl_r <- second_line(rp, "rituximab")
chk("held-out", "H17", "Refractory BP + omalizumab: CR within 12 months", "Chebani 2024: 77 %", sl_o$cr, 0.65, 0.87, 0.77)
chk("held-out", "H18", "Omalizumab: median time to CR (months)", "Chebani 2024: 3.9 (<=300 mg)", sl_o$t_cr_mo, 2, 6, 3.9)
chk("held-out", "H19", "Omalizumab >300 mg faster: median time-to-CR ratio hi/std", "2.4 / 3.9 = 0.62", sl_oh$t_cr_mo / sl_o$t_cr_mo, 0.4, 0.85, 0.62)
chk("held-out", "H20", "Refractory BP + rituximab: remission", "Polansky 2019: 75 %", sl_r$cr, 0.60, 0.90, 0.75)
chk("held-out", "H21", "Rituximab: mean time to remission (days)", "Polansky 2019: 169", sl_r$t_cr_mean_d, 100, 250, 169)

## ---------------- falsifiers ----------------
chk("falsifier", "F1", "Add-on agent beats background therapy alone (omalizumab CR - none)", "any benefit", sl_o$cr - sl_n$cr, 0.01, 1)
chk("falsifier", "F2", "Add-on agent beats background therapy alone (rituximab CR - none)", "any benefit", sl_r$cr - sl_n$cr, 0.01, 1)
chk("falsifier", "F3", "Dupilumab improves itch vs placebo", "direction", lb$itch_dup - lb$itch_pbo, 0.01, 1)
chk("falsifier", "F4", "Oral 1 mg/kg costs survival vs topical (extensive)", "direction", j$surv_top - j$surv_oral, 0.01, 1)
o1 <- run_bp(daily_ev("PRED_GUT", pred_schedule(0.5)), end = 365); o2 <- run_bp(daily_ev("PRED_GUT", pred_schedule(1)), end = 365)
chk("falsifier", "F5", "Higher prednisone dose -> more cumulative steroid and AE risk", "direction", o2$PSAE[366] - o1$PSAE[366], 1e-3, 1)

cal <- do.call(rbind, res)
write.csv(cal, "bp_calibration.csv", row.names = FALSE)
cat("\nSummary by type:\n"); print(tapply(cal$pass, cal$type, function(x) sprintf("%d/%d", sum(x), length(x))))
cat(sprintf("TOTAL %d/%d checks pass\n", sum(cal$pass), nrow(cal)))
cat(sprintf("Other: refractory fraction %.2f; refractory with background only CR %.2f; omalizumab time to control %.0f d; LIBERTY cum. OCS %.0f vs %.0f mg; Bernard remitters %d\n",
            rp$frac_refractory, sl_n$cr, sl_o$t_dc_d, lb$cum_dup, lb$cum_pbo, be$n_remit))
cat("run time", format(Sys.time() - t0), "\n")
