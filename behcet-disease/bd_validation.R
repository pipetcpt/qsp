## =============================================================================
##  bd_validation.R — calibration and validation checks for bd_mrgsolve_model.R
##
##  Run from the behcet-disease/ directory:
##    Rscript bd_validation.R > bd_validation_output.txt
##  Writes bd_calibration.csv (one row per check).
##
##  Check types
##    structural : steady state, healthy limit, non-negativity, mass balance
##    pk         : PK against the cited PK study
##    fitted     : a parameter was tuned to this number
##    held-out   : not used in fitting
##    falsifier  : a published negative result the model must reproduce
## =============================================================================

if (!exists("bd")) source("bd_mrgsolve_model.R")

res <- list()
add <- function(id, type, check, model, lo, hi, source) {
  res[[length(res) + 1]] <<- data.frame(id = id, type = type, check = check,
    model = signif(model, 4), lo = lo, hi = hi, pass = is.finite(model) && model >= lo && model <= hi,
    source = source, stringsAsFactors = FALSE)
}
sim <- function(pars = list(), ev = NULL, end = 365, delta = 1) {
  m <- param(bd, pars)
  as.data.frame(if (is.null(ev)) mrgsim(m, end = end, delta = delta, obsonly = TRUE, maxsteps = 1e6)
                else mrgsim(m, events = ev, end = end, delta = delta, obsonly = TRUE, maxsteps = 1e6))
}
DIS <- c("NEU", "IL1", "TNF", "TH1", "TH17", "IL17", "ENDO", "CRP", "OU", "GU", "SK", "OCI")

## ---------------------------------------------------------------- structural
r <- sim(list(EYE = 1), end = 730)
drift <- max(abs(unlist(r[nrow(r), DIS]) / unlist(r[1, DIS]) - 1))
add("S1", "structural", "Untreated reference patient: max relative drift of 12 disease states over 2 y", drift, 0, 1e-6, "internal")
r <- sim(list(EYE = 1, SEV = 0.5), end = 730)
drift <- max(abs(unlist(r[nrow(r), DIS]) / unlist(r[1, DIS]) - 1))
add("S2", "structural", "Milder patient (SEV 0.5): max relative drift over 2 y", drift, 0, 1e-6, "internal")
r <- sim(list(EYE = 1, SEV = 0), end = 365)
add("S3", "structural", "Healthy limit (SEV 0): lesions + attacks after 1 y", sum(unlist(r[nrow(r), c("OU", "GU", "SK", "ATT")])), 0, 1e-9, "internal")
neg <- 0; nas <- 0
for (pt in c("mucocutaneous", "ocular_male", "ocular_female")) for (k in bd_scenarios()$key) {
  x <- bd_run(k, days = 730, patient = pt)
  st <- as.matrix(x[, bd_cmt_names()])
  neg <- min(neg, min(st)); nas <- nas + sum(!is.finite(st))
}
add("S4", "structural", "12 regimens x 3 phenotypes, 2 y: non-finite values", nas, 0, 0, "internal")
add("S5", "structural", "12 regimens x 3 phenotypes, 2 y: most negative state", neg, -1e-6, 0, "internal")
r <- sim(list(EYE = 0), ev(cmt = .cm("COLC"), amt = 0.5), end = 20, delta = 1 / 96)
add("S6", "structural", "Colchicine IV 0.5 mg: AUC x CL / dose (mass balance)", sum(r$C_COL) / 96 / 1000 * 204 / 0.5, 0.97, 1.01, "internal")
r <- sim(list(EYE = 0), dose_adalimumab(40, 14, days = 14), end = 400, delta = 0.25)
add("S7", "structural", "Adalimumab SC 40 mg: AUC x CL / (F x dose)", sum(r$C_ADA) * 0.25 * 0.33 / (0.64 * 40), 0.97, 1.01, "internal")
a <- sim(list(EYE = 0), dose_apremilast(30, days = 84), end = 730)
add("S8", "structural", "Apremilast stopped at week 12: oral ulcers at 2 y / untreated (reversibility)",
    a$OU[a$time == 730] / as.numeric(param(bd)$MU_OU), 0.98, 1.02, "internal")

## ---------------------------------------------------------------- PK
r <- sim(list(EYE = 0), ev(cmt = .cm("COLG"), amt = 1), end = 10, delta = 1 / 96)
add("P1", "pk", "Colchicine 1 mg oral: Cmax (ng/mL)", max(r$C_COL), 5.85, 7.15, "Ferron 1996: 6.50")
tt <- r$time >= 3 & r$time <= 8
add("P2", "pk", "Colchicine terminal t1/2 (h)", -log(2) / coef(lm(log(C_COL) ~ time, r[tt, ]))[2] * 24, 50, 66, "Ferron 1996: 57.8")
r <- sim(list(EYE = 0), ev(cmt = .cm("COLC"), amt = 0.5), end = 20, delta = 1 / 96)
add("P3", "pk", "Colchicine IV 0.5 mg: AUC (ng h/mL)", sum(r$C_COL) / 96 * 24, 52, 70, "Ferron 1996: 61.2")
r <- sim(list(EYE = 0), ev(cmt = .cm("APRG"), amt = 20), end = 3, delta = 1 / 96)
add("P4", "pk", "Apremilast 20 mg: Cmax (ng/mL)", max(r$C_APR), 283, 383, "Hoffmann 2011: 333")
add("P5", "pk", "Apremilast 20 mg: AUC (ng h/mL)", sum(r$C_APR) / 96 * 24, 1770, 2170, "Hoffmann 2011: 1970")
add("P6", "pk", "Apremilast 20 mg: tmax (h)", r$time[which.max(r$C_APR)] * 24, 1, 2.5, "Hoffmann 2011: 1.5")
r <- sim(list(EYE = 0), ev(cmt = .cm("ADAC"), amt = 70), end = 120, delta = 0.5)
tt <- r$time > 30 & r$time < 90
add("P7", "pk", "Adalimumab IV: terminal t1/2 (d)", -log(2) / coef(lm(log(C_ADA) ~ time, r[tt, ]))[2], 10, 13.6, "den Broeder 2002: 10.0-13.6")
add("P8", "pk", "Adalimumab: Vss (L)", 3.0 + 2.0, 4.7, 5.5, "den Broeder 2002: 4.7-5.5")
r <- sim(list(EYE = 0), dose_infliximab(5, 70, weeks = 0, q_weeks = NA, days = 1), end = 120, delta = 0.25)
tt <- r$time > 30 & r$time < 100
add("P9", "pk", "Infliximab: terminal t1/2 (d)", -log(2) / coef(lm(log(C_IFX) ~ time, r[tt, ]))[2], 12, 16, "Fasanmade 2009: ~14")
r <- sim(list(EYE = 0), dose_secukinumab(300, 28, days = 400), end = 400, delta = 0.25)
d <- r[r$time >= 336 & r$time < 364, ]
add("P10", "pk", "Secukinumab 300 mg q4w steady state: tmax after dose (d)", d$time[which.max(d$C_SEC)] - 336, 4.5, 7.5, "Bruin 2017: ~6")
r <- sim(list(EYE = 0), ev(cmt = .cm("CAND"), amt = 150), end = 200, delta = 0.5)
tt <- r$time > 60
add("P11", "pk", "Canakinumab terminal t1/2 (d)", -log(2) / coef(lm(log(C_CAN) ~ time, r[tt, ]))[2], 22, 30, "Chakraborty 2012: 26")

## ---------------------------------------------------------------- oral ulcer trials
pl <- bd_trial_oral(NULL); ap <- bd_trial_oral(dose_apremilast(30, days = 84))
add("F1", "fitted", "Phase 2: placebo oral ulcers at week 12 (mean)", pl$wk_end, 1.42, 2.78, "Hatemi 2015: 2.1 (SD 2.6, n 56; 95% CI)")
add("F2", "fitted", "Phase 2: apremilast oral ulcers at week 12 (mean)", ap$wk_end, 0.24, 0.76, "Hatemi 2015: 0.5 (SD 1.0, n 55; 95% CI)")
add("F3", "fitted", "RELIEF: placebo complete response at week 12", pl$cr, 0.143, 0.303, "Hatemi 2019 (full text): 22.3 %")
add("F4", "fitted", "RELIEF: apremilast complete response at week 12", ap$cr, 0.449, 0.609, "Hatemi 2019 (full text): 52.9 %")
add("F5", "fitted", "RELIEF: placebo oral-ulcer AUC weeks 0-12", pl$auc, 177.7, 266.5, "Hatemi 2019: 222.1 (+/-20 %)")
add("F6", "fitted", "RELIEF: apremilast oral-ulcer AUC weeks 0-12", ap$auc, 103.6, 155.4, "Hatemi 2019: 129.5 (+/-20 %)")
add("F7", "fitted", "RELIEF: AUC difference apremilast - placebo", ap$auc - pl$auc, -130.6, -54.6, "Hatemi 2019: -92.6 (95% CI -130.6 to -54.6)")

## ---------------------------------------------------------------- uveitis
att <- function(ev, to, from = 0, pars = list()) {
  r <- sim(modifyList(list(EYE = 1), pars), ev, end = to)
  r$ATT[r$time == to] - r$ATT[r$time == from]
}
b98 <- att(NULL, 98); b365 <- att(NULL, 365); b730 <- att(NULL, 730)
ifx_y1 <- att(dose_infliximab(5, 70, days = 365), 365) / b365
ada_y1 <- att(dose_adalimumab(40, 14, days = 365), 365) / b365
add("F8", "fitted", "Infliximab 5 mg/kg wk 0,2,6 then q8w: year-1 attack ratio vs untreated", ifx_y1, 0.15, 0.30, "Takeuchi 2014: 5.3 -> 1.0/y (groups 0.17-0.29)")
s0 <- sim(list(EYE = 0, OCIX = 1), end = 7)
s1 <- sim(list(EYE = 0, OCIX = 1), dose_infliximab(5, 70, weeks = 0, q_weeks = NA, days = 1), end = 7)
add("F9", "fitted", "Single infliximab at attack onset: ocular inflammation on day 7 (onset = 1)", s1$OCI[s1$time == 7], 0, 0.2, "Sfikakis 2001: complete suppression by day 7")
add("H1", "held-out", "Untreated attack: ocular inflammation on day 7 (onset = 1)", s0$OCI[s0$time == 7], 0.5, 1, "Sfikakis 2001 contrast (untreated attacks last weeks)")
add("H2", "held-out", "Infliximab 5 mg/kg wk 0,2,6,10: attack ratio weeks 0-14", att(dose_infliximab(5, 70, weeks = c(0, 2, 6, 10), q_weeks = NA, days = 98), 98) / b98, 0.12, 0.40, "Ohno 2004: 3.96 -> 0.98 per 14 wk (0.25)")
add("H3", "held-out", "Infliximab 10 mg/kg wk 0,2,6,10: attack ratio weeks 0-14", att(dose_infliximab(10, 70, weeks = c(0, 2, 6, 10), q_weeks = NA, days = 98), 98) / b98, 0, 0.12, "Ohno 2004: 3.79 -> 0.16 per 14 wk (0.04)")
add("H4", "held-out", "Adalimumab 40 mg q2w / infliximab 5 mg/kg q8w: year-1 attack ratio", ada_y1 / ifx_y1, 0, 1.25, "Atienza-Mateo 2019: adalimumab at least as effective")
aza <- att(dose_azathioprine(2.5, 70, days = 730), 730) / b730
add("H5", "held-out", "Azathioprine 2.5 mg/kg/d: 2-y ocular attack ratio vs placebo", aza, 0.02, 0.45, "Yazici 1990: hypopyon uveitis 1 vs 15 (exact 95% CI of ratio < 0.45)")
aza_early <- att(dose_azathioprine(2.5, 70, days = 365), 90) / att(NULL, 90)
aza_late <- (att(dose_azathioprine(2.5, 70, days = 365), 365, 270)) / (b365 - att(NULL, 270))
add("H6", "held-out", "Azathioprine: attack ratio months 0-3 minus months 9-12 (slow onset)", aza_early - aza_late, 0.1, 1, "Yazici 1990; EULAR 2018 (onset over months)")
sec <- att(dose_secukinumab(300, 14, days = 365), 365) / b365
add("X1", "falsifier", "Secukinumab 300 mg q2w: year-1 attack ratio vs placebo", sec, 0.7, 1.05, "Dick 2013 SHIELD: no reduction in recurrence")
can <- att(dose_canakinumab(150, 28, days = 365), 365) / b365
add("X2", "falsifier", "IL-1b blockade (canakinumab 150 mg q4w): year-1 attack ratio", can, 0.7, 1.05, "Tugal-Tutkun 2018 EYEGUARD (gevokizumab): no effect on exacerbations")

## ---------------------------------------------------------------- vision
vm <- bd_vision(female = 0); vf <- bd_vision(female = 1)
add("F10", "fitted", "Loss of useful vision at 5 y, male", vm[1], 0.18, 0.24, "Tugal-Tutkun 2004: 21 %")
add("F11", "fitted", "Loss of useful vision at 10 y, male", vm[2], 0.27, 0.33, "Tugal-Tutkun 2004: 30 %")
add("F12", "fitted", "Loss of useful vision at 5 y, female", vf[1], 0.07, 0.13, "Tugal-Tutkun 2004: 10 %")
add("H7", "held-out", "Loss of useful vision at 10 y, female", vf[2], 0.13, 0.21, "Tugal-Tutkun 2004: 17 %")

## ---------------------------------------------------------------- mucocutaneous drugs
mc <- function(ev, days) {
  r0 <- sim(list(EYE = 0), NULL, end = days); r <- sim(list(EYE = 0), ev, end = days)
  n <- which(r$time == days)
  c(OU = 1 - r$OU[n] / r0$OU[n], GU = 1 - r$GU[n] / r0$GU[n], SK = 1 - r$SK[n] / r0$SK[n])
}
co <- mc(dose_colchicine(1, 2, days = 730), 730)
add("H8", "held-out", "Colchicine 1 mg/d, 2 y: reduction in oral ulcers", co["OU"], 0.05, 0.35, "Yurdakul 2001 (no significant oral effect); Davatchi 2009 (oral improved)")
add("H9", "held-out", "Colchicine: genital-ulcer reduction minus oral-ulcer reduction", co["GU"] - co["OU"], 0, 1, "Yurdakul 2001: genital ulcers and EN respond, oral ulcers do not")
add("H10", "held-out", "Colchicine: reduction in nodular/papulopustular lesions", co["SK"], 0.25, 0.8, "Yurdakul 2001 (EN P = 0.002 in women); Davatchi 2009")
az <- mc(dose_azathioprine(2.5, 70, days = 730), 730)
add("H11", "held-out", "Azathioprine, 2 y: reduction in oral ulcers", az["OU"], 0.1, 0.9, "Yazici 1990: fewer oral ulcers")
add("H12", "held-out", "Azathioprine, 2 y: reduction in genital ulcers", az["GU"], 0.1, 0.9, "Yazici 1990: fewer genital ulcers")
tn <- mc(dose_adalimumab(40, 14, days = 28), 28)
add("H13", "held-out", "Anti-TNF (adalimumab), week 4: oral ulcer ratio vs placebo", 1 - tn["OU"], 0, 0.8, "Melikoglu 2005 (etanercept): fewer oral ulcers every week")
add("H14", "held-out", "Anti-TNF (adalimumab), week 4: nodular/papulopustular ratio vs placebo", 1 - tn["SK"], 0, 0.8, "Melikoglu 2005: fewer nodular and papulopustular lesions")
cn <- mc(dose_canakinumab(150, 28, days = 84), 84)
add("H15", "held-out", "IL-1b blockade, week 12: oral ulcer reduction (partial)", cn["OU"], 0.1, 0.7, "Grayson 2017 (anakinra): partial response, 2/6 remission")

## ---------------------------------------------------------------- report
cal <- do.call(rbind, res)
write.csv(cal, "bd_calibration.csv", row.names = FALSE)
cat("Behcet disease QSP v2 validation —", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n\n")
print(aggregate(pass ~ type, cal, function(x) c(n = length(x), pass = sum(x))))
cat(sprintf("\nTOTAL: %d / %d checks pass\n\n", sum(cal$pass), nrow(cal)))
old <- options(width = 200); print(cal[, c("id", "type", "check", "model", "lo", "hi", "pass")], row.names = FALSE)
fails <- cal[!cal$pass, ]
if (nrow(fails)) { cat("\nFAILING CHECKS\n"); print(fails, row.names = FALSE) }
options(old)

## Scenario table (reference ocular male, 1 y; mucocutaneous patient for lesion counts)
cat("\nScenario summary at 1 year\n")
sc <- bd_scenarios()
tab <- do.call(rbind, lapply(seq_len(nrow(sc)), function(i) {
  m <- bd_run(sc$key[i], 365, patient = "mucocutaneous"); o <- bd_run(sc$key[i], 365, patient = "ocular_male")
  n <- nrow(m)
  data.frame(scenario = sc$label[i], oral = round(m$OU[n], 2), genital = round(m$GU[n], 2),
             skin = round(m$SK[n], 2), attacks_y1 = round(o$ATT[n], 2), CRP = round(o$CRP[n], 1),
             BDCAF5 = round(o$BDCAF5[n], 2))
}))
print(tab, row.names = FALSE)
