## =============================================================================
## Crohn's disease QSP v2 — validation check
## =============================================================================
## Sources cd_mrgsolve_model.R and asserts
##   (A) structural invariants        — must all pass (exit status 1 otherwise)
##   (B) PK against published values   — must all pass
##   (C) fitted clinical targets       — tolerance +/- 10 percentage points
##   (D) held-out clinical predictions — tolerance +/- 12 points; a miss is
##       reported as MISS and recorded in cd_validation_report.md, it does not
##       change the exit status
##
##   Rscript cd_validation_check.R            (~1 min)
## =============================================================================

CD_SOURCE_ONLY <- TRUE
source("cd_mrgsolve_model.R")

RES <- data.frame(section = character(), check = character(), value = numeric(),
                  lo = numeric(), hi = numeric(), status = character())
sect <- ""
chk <- function(label, value, lo, hi, hard = TRUE) {
  ok <- is.finite(value) && value >= lo && value <= hi
  st <- if (ok) "ok" else if (hard) "FAIL" else "MISS"
  RES[nrow(RES) + 1, ] <<- list(sect, label, value, lo, hi, st)
  invisible(ok)
}
tgt <- function(label, value, target, tol, hard = FALSE)
  chk(sprintf("%s (published %.1f %%)", label, target), 100 * value,
      target - tol, target + tol, hard)

N <- 1000
mk  <- function(type, seed) cd_enrol(cd_vpop(N, type, seed), seed + 1)
arm <- function(e, ev, day) cd_endpoints(cd_sim_pop(e$pop, ev, c(0, day)), day, e$base)
P   <- cd_reg$none(364)

## ---------------------------------------------------------------------------
sect <- "A. Structural invariants"
o <- cd_run(P, end = 728)
st <- c("BAC","APC","TNF","P40","IL6","TH1","TH17","TREG","NEUT","ULC","SYM",
        "CRP","FC","ALB","HGB")
drift <- max(sapply(st, function(v) abs(tail(o[[v]], 1) / o[[v]][1] - 1)))
chk("untreated drift over 2 years, max relative", drift, 0, 1e-8)
vp <- cd_vpop(50, "mixed", 3); vp$PBO <- 0
s <- cd_sim_pop(vp, P, c(0, 364))
d2 <- max(abs(s$CDAI[s$time == 364] / s$CDAI[s$time == 0] - 1))
chk("untreated drift, 50 random phenotypes, CDAI", d2, 0, 1e-6)
chk("number of ODE states", length(init(mod_cd)), 28, 40)
## patient-level parameters reach the states they name
oo <- cd_run(P, list(ULC0 = 0.5, CRP0 = 40, CDAI0 = 400), end = 10)
chk("ULC0 = 0.5 sets SES-CD 20", oo$SESCD[1], 19.99, 20.01)
chk("CRP0 = 40 sets CRP", oo$CRP[1], 39.99, 40.01)
chk("CDAI0 = 400 sets CDAI", oo$CDAI[1], 399.9, 400.1)
## withdrawal -> relapse (unique stable fixed point, no cure)
w <- cd_run(cd_reg$ifx(42, maint = FALSE), end = 728)
chk("IFX induction then stop: CDAI back within 5 % of baseline by 2 y",
    abs(tail(w$CDAI, 1) / 300 - 1), 0, 0.05)
chk("IFX induction then stop: nadir CDAI < 150", min(w$CDAI), 0, 150)
## loop gain < 1: halving antigen input does not collapse the network to zero
oo <- cd_run(P, list(FU = 0.9), end = 728)
chk("high translocation share (FU 0.9) still a bounded fixed point",
    max(abs(diff(tail(oo$APC, 30)))), 0, 1e-6)
## non-negativity across all scenarios
neg <- min(sapply(cd_scenarios(364), function(ev) {
  r <- cd_run(ev); min(as.matrix(r[, c(st, "IFX1","ADAC","USTC","VDZ1","UPA","PRED","TGN","ATI")]))
}))
chk("no negative state in any of the 10 scenarios", neg, -1e-6, Inf)

## ---------------------------------------------------------------------------
sect <- "B. Pharmacokinetics (typical patient, no ATI)"
o <- cd_run(cd_reg$ifx_single(), list(IMM = 0, ALB_N = 4.1, DALB = 0), end = 140)
tt <- o$time[o$time > 40 & o$time < 120]; cc <- o$C_IFX[o$time > 40 & o$time < 120]
chk("IFX terminal t1/2 (d), Fasanmade 2011 12.4 d", log(2) / -coef(lm(log(cc) ~ tt))[[2]], 10, 15)
chk("IFX 5 mg/kg Cmax (ug/mL), label ~118", max(o$C_IFX), 75, 130)
o <- cd_run(cd_reg$ifx(364), list(IMM = 0))
chk("IFX q8w trough at week 30 (ug/mL)", o$C_IFX[o$time == 210], 1.0, 5.0)
o0 <- cd_run(cd_reg$ifx(364), list(IMM = 3))
chk("ATI raises IFX clearance: w30 trough ATI+ / ATI- < 0.3",
    o0$C_IFX[o0$time == 210] / o$C_IFX[o$time == 210], 0, 0.3)
oa <- cd_run(cd_reg$ifx_single(), list(IMM = 0, ALB_N = 3.4, DALB = 0), end = 56)
ob <- cd_run(cd_reg$ifx_single(), list(IMM = 0, ALB_N = 4.4, DALB = 0), end = 56)
chk("albumin 3.4 vs 4.4 g/dL: day-56 IFX ratio < 0.7 (Fasanmade)",
    oa$C_IFX[oa$time == 56] / ob$C_IFX[ob$time == 56], 0, 0.7)
o <- cd_run(cd_reg$ada(364))
chk("ADA 40 mg q2w steady trough (ug/mL), label ~7", o$C_ADA[o$time == 364], 4, 10)
o <- cd_run(cd_reg$ust(364)); o12 <- cd_run(cd_reg$ust(364, q = 84))
chk("UST 90 mg q8w trough w48 (ug/mL)", o$C_UST[o$time == 336], 1.0, 3.5)
chk("UST trough q8w / q12w, Adedokun 2018 ~3", o$C_UST[o$time == 336] / o12$C_UST[o12$time == 308], 2.2, 4.5)
o <- cd_run(cd_reg$vdz(364))
chk("VDZ week-6 trough (ug/mL), GEMINI 2 ~27", o$C_VDZ[o$time == 42], 20, 40)
chk("VDZ q8w steady trough (ug/mL), ~10-13", o$C_VDZ[o$time == 322], 7, 16)
chk("VDZ a4b7 occupancy at q8w trough > 95 %", o$VDZ_RO[o$time == 322], 0.95, 1)
o <- cd_run(cd_reg$upa(84))
chk("UPA 45 mg QD Cavg (ng/mL)", o$C_UPA[o$time == 50], 30, 55)
o <- cd_run(cd_reg$aza(182))
chk("AZA 2.5 mg/kg: 6-TGN at steady state (pmol/8e8 RBC), target 235-450", o$TGN[o$time == 120], 235, 450)
chk("6-TGN reaches 90 % of steady state by week 3-5", which(o$TGN >= 0.9 * o$TGN[o$time == 120])[1] - 1, 14, 35)

## ---------------------------------------------------------------------------
sect <- "C. Fitted clinical targets"
e <- mk("naive", 1)
a <- arm(e, cd_reg$ifx_single(), 28); p <- arm(e, P, 28)
tgt("Targan 1997 IFX 5 mg/kg w4 remission", a["remission"], 33, 10)
tgt("Targan 1997 IFX 5 mg/kg w4 CR-70", a["cr70"], 81, 10)
tgt("Targan 1997 placebo w4 remission", p["remission"], 4, 10)
e <- mk("naive", 2)
tgt("CLASSIC-I ADA 160/80 w4 remission", arm(e, cd_reg$ada(13), 28)["remission"], 36, 10)
tgt("CLASSIC-I placebo w4 remission", arm(e, P, 28)["remission"], 12, 10)
e <- mk("naive", 3)
s1 <- cd_sim_pop(e$pop, cd_reg$ifx(210), c(0, 182, 210))
s2 <- cd_sim_pop(e$pop, cd_combine(cd_reg$ifx(210), cd_reg$aza(210)), c(0, 182, 210))
s3 <- cd_sim_pop(e$pop, cd_reg$aza(210), c(0, 182, 210))
r1 <- cd_endpoints(s1, 182, e$base); r2 <- cd_endpoints(s2, 182, e$base); r3 <- cd_endpoints(s3, 182, e$base)
tgt("SONIC w26 remission IFX + AZA", r2["remission"], 56.8, 10)
tgt("SONIC w26 remission IFX", r1["remission"], 44.4, 10)
tgt("SONIC w26 remission AZA", r3["remission"], 30.0, 10)
tgt("SONIC w26 mucosal healing IFX + AZA", r2["mh"], 43.9, 10)
tgt("SONIC w26 mucosal healing IFX", r1["mh"], 30.1, 10)
tgt("SONIC w26 mucosal healing AZA", r3["mh"], 16.5, 10)
tgt("SONIC w30 ATI-positive IFX mono", mean(s1$ATI[s1$time == 210] > 1), 14.6, 5)
tgt("SONIC w30 ATI-positive IFX + AZA", mean(s2$ATI[s2$time == 210] > 1), 0.9, 3)
chk("SONIC ordering combo > IFX > AZA (remission)",
    as.numeric(r2["remission"] > r1["remission"] & r1["remission"] > r3["remission"]), 1, 1, FALSE)
e <- mk("naive", 4)
tgt("UNITI-2 UST w6 CR-100", arm(e, cd_reg$ust(55), 42)["cr100"], 55.5, 10)
tgt("UNITI-2 placebo w6 CR-100", arm(e, P, 42)["cr100"], 28.7, 10)
tgt("UNITI-2 UST w8 remission", arm(e, cd_reg$ust(55), 56)["remission"], 40.2, 10)
tgt("UNITI-2 placebo w8 remission", arm(e, P, 56)["remission"], 19.6, 10)
e <- mk("tnf_ir", 5)
tgt("UNITI-1 UST w6 CR-100", arm(e, cd_reg$ust(55), 42)["cr100"], 33.7, 10)
tgt("UNITI-1 placebo w6 CR-100", arm(e, P, 42)["cr100"], 21.5, 10)
tgt("UNITI-1 UST w8 remission", arm(e, cd_reg$ust(55), 56)["remission"], 20.9, 10)
e <- mk("mixed", 6)
tgt("GEMINI 2 VDZ w6 remission", arm(e, cd_reg$vdz(41), 42)["remission"], 14.5, 10)
tgt("GEMINI 2 placebo w6 remission", arm(e, P, 42)["remission"], 6.8, 10)
e <- mk("mixed", 7)
a <- arm(e, cd_reg$upa(84), 84); p <- arm(e, P, 84)
tgt("U-EXCEL UPA 45 mg w12 remission", a["remission"], 49.5, 10)
tgt("U-EXCEL placebo w12 remission", p["remission"], 29.1, 10)
tgt("U-EXCEL UPA 45 mg w12 endoscopic response", a["endo_resp"], 45.5, 10)
tgt("U-EXCEL placebo w12 endoscopic response", p["endo_resp"], 13.1, 10)

## ---------------------------------------------------------------------------
sect <- "D. Held-out predictions (not used in fitting)"
## ACCENT I: single 5 mg/kg; week-2 responders randomised
e <- mk("naive", 21)
ind <- cd_reg$ifx_single()
w <- cd_withdrawal(e$pop, e$base, ind, cd_reg$ifx(210), ind, 14, 210, "cr70")
tgt("ACCENT I week-2 response to one infusion", w["responders"], 58, 12)
tgt("ACCENT I w30 remission, IFX 5 mg/kg q8w", w["drug"], 39, 12)
tgt("ACCENT I w30 remission, placebo maintenance", w["placebo"], 21, 12)
## CHARM: open ADA 80/40, week-4 responders randomised
e <- mk("mixed", 22)
ind <- .evdf(c(0, 14), c(80, 40), "ADAD")
dr <- rbind(ind, .evdf(seq(28, 392, 14), 40, "ADAD"))
w26 <- cd_withdrawal(e$pop, e$base, ind, dr, ind, 28, 182, "cr70")
w56 <- cd_withdrawal(e$pop, e$base, ind, dr, ind, 28, 392, "cr70")
tgt("CHARM week-4 response (CR-70) to 80/40 induction", w26["responders"], 58, 12)
tgt("CHARM w26 remission, ADA 40 mg q2w", w26["drug"], 40, 12)
tgt("CHARM w26 remission, placebo", w26["placebo"], 17, 12)
tgt("CHARM w56 remission, ADA 40 mg q2w", w56["drug"], 36, 12)
tgt("CHARM w56 remission, placebo", w56["placebo"], 12, 12)
## IM-UNITI: IV UST responders (CR-100 at w8) randomised; w44 of maintenance
e <- mk("mixed", 23)
ind <- cd_reg$ust(0)
dr <- rbind(ind, .evdf(seq(56, 364, 56), 90, "USTD"))
w <- cd_withdrawal(e$pop, e$base, ind, dr, ind, 56, 364, "cr100")
tgt("IM-UNITI w44 remission, UST 90 mg q8w", w["drug"], 53.1, 12)
tgt("IM-UNITI w44 remission, placebo", w["placebo"], 35.9, 12)
## GEMINI 2 maintenance
e <- mk("mixed", 24)
ind <- .evdf(c(0, 14), 300, "VDZ1", rate = 300 * 48)
dr <- rbind(ind, .evdf(seq(42, 364, 56), 300, "VDZ1", rate = 300 * 48))
w <- cd_withdrawal(e$pop, e$base, ind, dr, ind, 42, 364, "cr70")
tgt("GEMINI 2 w52 remission, VDZ q8w", w["drug"], 39.0, 12)
tgt("GEMINI 2 w52 remission, placebo", w["placebo"], 21.6, 12)
## U-EXCEED (anti-TNF failure)
e <- mk("tnf_ir", 25)
a <- arm(e, cd_reg$upa(84), 84); p <- arm(e, P, 84)
tgt("U-EXCEED UPA 45 mg w12 remission", a["remission"], 38.9, 12)
tgt("U-EXCEED placebo w12 remission", p["remission"], 21.1, 12)
tgt("U-EXCEED UPA 45 mg w12 endoscopic response", a["endo_resp"], 34.6, 12)
## U-ENDURE: 12-wk 45 mg responders (CR-100) re-randomised to 15/30/placebo
e <- mk("mixed", 26)
ind <- cd_reg$upa(84, maint = 45)
u30 <- cd_reg$upa(448, maint = 30); u15 <- cd_reg$upa(448, maint = 15)
w30 <- cd_withdrawal(e$pop, e$base, ind, u30, ind, 84, 448, "cr100")
w15 <- cd_withdrawal(e$pop, e$base, ind, u15, ind, 84, 448, "cr100")
tgt("U-ENDURE w52 remission, UPA 30 mg", w30["drug"], 47.6, 12)
tgt("U-ENDURE w52 remission, UPA 15 mg", w15["drug"], 37.3, 12)
tgt("U-ENDURE w52 remission, placebo", w30["placebo"], 15.1, 12)
## SEAVUE: biologic-naive, UST vs ADA head to head, w52
e <- mk("naive", 27)
ru <- arm(e, cd_reg$ust(364), 364); ra <- arm(e, cd_reg$ada(364), 364)
tgt("SEAVUE w52 remission, UST", ru["remission"], 65, 12)
tgt("SEAVUE w52 remission, ADA", ra["remission"], 61, 12)
chk("SEAVUE |UST - ADA| < 10 points (no significant difference)",
    abs(ru["remission"] - ra["remission"]) * 100, 0, 10, FALSE)
## Munkholm 1994: first steroid course, 30-day outcome (population cohort)
e <- mk("naive", 28)
r <- arm(e, cd_reg$pred(364), 30)
tgt("Munkholm 1994 30-day complete remission on prednisolone", r["remission"], 48, 12)
tgt("Munkholm 1994 30-day complete + partial response", r["cr70"], 80, 12)
## Steroid dependence: relapse after taper
s <- cd_sim_pop(e$pop, cd_reg$pred(364), c(0, 30, 364))
rem30 <- s$ID[s$time == 30 & s$CDAI < 150]
rel <- mean(s$CDAI[s$time == 364 & s$ID %in% rem30] >= 150)
tgt("Munkholm 1994 relapse within 1 y among steroid remitters", rel, 45, 15)
## Biomarker dynamics
o <- cd_run(cd_reg$ifx(84))
chk("IFX: CRP falls > 50 % by week 2 (Cornillie 2014 pattern)", o$CRP[o$time == 14] / o$CRP[1], 0, 0.5, FALSE)
chk("IFX: calprotectin < 250 ug/g by week 12", o$FC[o$time == 84], 0, 250, FALSE)
o <- cd_run(cd_reg$upa(84))
chk("UPA: CRP falls > 70 % by week 2 (IL-6/JAK1)", o$CRP[o$time == 14] / o$CRP[1], 0, 0.3, FALSE)
o <- cd_run(cd_reg$vdz(84))
chk("VDZ slower than IFX: week-2 CDAI fall < half of IFX's",
    (300 - o$CDAI[o$time == 14]) / (300 - cd_run(cd_reg$ifx(84))$CDAI[15]), 0, 0.5, FALSE)

## ---------------------------------------------------------------------------
RES$value <- round(RES$value, 4)
for (sc in unique(RES$section)) {
  cat("\n==", sc, "\n")
  r <- RES[RES$section == sc, ]
  for (i in seq_len(nrow(r)))
    cat(sprintf("  [%-4s] %-72s %10.3f   (%s .. %s)\n", r$status[i], r$check[i],
                r$value[i], format(r$lo[i]), format(r$hi[i])))
}
n_ok <- sum(RES$status == "ok"); n_fail <- sum(RES$status == "FAIL"); n_miss <- sum(RES$status == "MISS")
cat(sprintf("\n%d / %d checks pass  (%d hard failures, %d recorded misses)\n",
            n_ok, nrow(RES), n_fail, n_miss))
write.csv(RES, "cd_validation_results.csv", row.names = FALSE)
if (n_fail > 0) quit(status = 1)
