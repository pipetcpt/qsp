## ============================================================================
##  Anorexia Nervosa QSP v2 — validation suite
##  Rscript an_validation.R   (from anorexia-nervosa/)
##  Writes an_calibration.csv and prints a PASS/FAIL table.
## ============================================================================
source("an_sim.R")
mod <- an_load_model()

CHK <- list()
chk <- function(id, area, what, target, lo, hi, value, source, role = "held out") {
  ok <- is.finite(value) && value >= lo && value <= hi
  CHK[[length(CHK) + 1]] <<- data.frame(id = id, area = area, check = what, target = target,
    range = sprintf("%g to %g", lo, hi), value = signif(value, 4), pass = ok,
    role = role, source = source, stringsAsFactors = FALSE)
}
at  <- function(d, t, v) d[[v]][which.min(abs(d$time - t))]
sim <- function(p, e = NULL, end = 365, delta = 0.5) {
  m <- .setp(mod, p)
  o <- if (is.null(e)) mrgsim(m, end = end, delta = delta) else
    mrgsim(m, events = as.ev(e), end = end, delta = delta)
  as.data.frame(o) %>% distinct(time, .keep_all = TRUE)
}
P <- AN_PATIENTS

## ---------------------------------------------------------------- structure --
drift <- sapply(list(P$severe_adolescent, P$adult_outpatient, P$adult_bone,
                     modifyList(P$severe_adolescent, list(PURGE = 1, BASE_BMI = 15.5)),
                     modifyList(P$severe_adolescent, list(BASE_BMI = 11.5, SEV = 1))), function(p) {
  o <- sim(p, end = 3650, delta = 3650)
  st <- setdiff(names(init(mod)), "BMDR")
  max(abs(unlist(o[2, st]) - unlist(o[1, st])) / pmax(1e-6, abs(unlist(o[1, st]))))
})
chk("S1", "structure", "untreated 10-y relative drift, all states except BMD (5 patients)",
    "< 1e-6", 0, 1e-6, max(drift), "closed-form steady state", "structure")
allok <- all(sapply(names(AN_SCENARIOS), function(k) {
  d <- an_run(mod, k); all(is.finite(as.matrix(d[, sapply(d, is.numeric)])))
}))
chk("S2", "structure", "all 16 scenarios run with finite output", "TRUE", 1, 1, as.numeric(allok),
    "-", "structure")
d <- sim(modifyList(P$severe_adolescent, AN_SCENARIOS$inpatient_hcr$par), end = 120, delta = 0.02)
dFM <- diff(d$FM); dFFM <- diff(d$FFM); EBm <- head(d$EB_kcal, -1)
p <- as.list(param(mod))
stored <- ifelse(EBm >= 0, p$RHO_FM_GAIN * dFM + p$RHO_FFM_GAIN * dFFM,
                           p$RHO_FM_LOSS * dFM + p$RHO_FFM_LOSS * dFFM)
chk("S3", "structure", "energy conservation: stored tissue energy / integrated balance (inpatient, 120 d)",
    "1", 0.99, 1.01, sum(stored) / sum(EBm * 0.02), "Hall 2011", "structure")

## ---------------------------------------------------------------------- PK --
o <- sim(list(), ev_olz(10, 30), end = 30, delta = 0.05)
css <- mean(o$Cp_OLZ[o$time >= 20 & o$time < 21])
chk("P1", "PK", "olanzapine 10 mg/day Css,avg, female non-smoker (ng/mL)", "~26 (CL 16 L/h)",
    15, 35, css, "Bigos 2008; Callaghan 1999", "fitted")
chk("P2", "PK", "olanzapine half-life (h)", "33 (21-54)", 21, 54,
    log(2) * p$V_OLZ / p$CL_OLZ * 24, "Callaghan 1999", "fitted")
o2 <- sim(list(SMOKER = 1), ev_olz(10, 30), end = 30, delta = 0.05)
chk("P3", "PK", "olanzapine smoker / non-smoker exposure", "1/1.55", 0.55, 0.75,
    mean(o2$Cp_OLZ[o2$time >= 20 & o2$time < 21]) / css, "Bigos 2008", "fitted")
o <- sim(list(), ev_flx(20, 60), end = 60, delta = 0.25)
chk("P4", "PK", "fluoxetine 20 mg day 60 trough (ng/mL)", "50-250", 50, 250, at(o, 59.75, "Cp_FLX"),
    "Altamura 1994", "fitted")
chk("P5", "PK", "norfluoxetine 20 mg day 60 (ng/mL)", "70-260", 70, 260, at(o, 59.75, "Cp_NFLX"),
    "Altamura 1994", "fitted")
chk("P6", "PK", "SERT occupancy, fluoxetine 20 mg (%)", "~80 (76-85)", 70, 90, at(o, 59.75, "SERT_occ"),
    "Meyer 2004", "fitted")
o <- sim(list(), ev_e2(30), end = 30, delta = 0.25)
chk("P7", "PK", "transdermal E2 0.1 mg/day: serum increment (pg/mL)", "early follicular, ~40-110",
    40, 110, at(o, 20, "E2_total") - o$E2_total[1], "Powers 1985", "fitted")

## ------------------------------------------------- presentation (Misra 2011) --
o <- sim(P$misra_adolescent, end = 0, delta = 1)
chk("B1", "presentation", "leptin, adolescent AN at %mBMI 85 (ng/mL)", "4.6", 3.0, 6.5, o$LEP[1],
    "Misra 2011 (baseline, n = 110)")
chk("B2", "presentation", "estradiol (pg/mL)", "39.6", 25, 55, o$E2[1], "Misra 2011")
chk("B3", "presentation", "IGF-1 / control", "0.66 (239/362)", 0.55, 0.78, o$IGF1[1] / p$IGF1_NORM,
    "Misra 2011", "fitted")
chk("B4", "presentation", "P1NP / control", "0.55 (110.6/200.8)", 0.42, 0.68, o$P1NP[1], "Misra 2011", "fitted")
chk("B5", "presentation", "CTX / control (low turnover in adolescents)", "0.77 (0.78/1.01)", 0.65, 0.90,
    o$CTX[1], "Misra 2011", "fitted")
o <- sim(P$severe_adolescent, end = 0, delta = 1)
chk("B6", "presentation", "free T3 / normal, severe AN (BMI 14)", "low-T3 ~0.5-0.8", 0.45, 0.80,
    o$T3[1] / p$T3_NORM, "Croxson 1977")
chk("B7", "presentation", "resting heart rate, severe AN (bpm)", "bradycardia < 60", 40, 60, o$HR[1],
    "Sachs 2016")
o <- sim(modifyList(P$severe_adolescent, list(PURGE = 1, BASE_BMI = 15.5)), end = 0, delta = 1)
chk("B8", "presentation", "serum potassium, binge/purge subtype (mEq/L)", "hypokalaemia common", 3.0, 3.8,
    o$POT[1], "Mehler 2015")

## --------------------------------------------------------- natural history --
o <- sim(P$severe_adolescent, end = 730, delta = 365)
chk("N1", "natural history", "untreated severe adolescent: BMD Z-score change per year", "fails to accrue",
    -0.6, -0.2, (o$BMD_Z[3] - o$BMD_Z[1]) / 2, "Misra 2011; Misra & Klibanski 2014")
o <- sim(P$adult_bone, end = 365, delta = 365)
chk("N2", "natural history", "untreated adult (BMI 18): spine BMD %/year", "-1.0 %/9 mo (Grinspoon controls)",
    -2.5, -0.5, o$BMD_pct[2], "Grinspoon 2002", "fitted")

## -------------------------------------------------------------- refeeding --
hcr <- function(pt, s, e, mx = 3400, extra = list())
  modifyList(modifyList(pt, list(INPATIENT = 1, EI_START = s, EI_ESCAL = e, EI_PLAN_MAX = mx)), extra)
o <- sim(hcr(P$severe_adolescent, 2000, 200), end = 28, delta = 1)
chk("R1", "refeeding", "inpatient 2000 + 200 kcal/d: weight gain weeks 1-4 (kg/week)", "1-2 kg/wk",
    0.8, 2.0, (o$Weight[29] - o$Weight[1]) / 4, "Garber 2021; Marzola 2013")
stab <- function(o) { i <- which(o$Stable == 1); if (length(i)) o$time[i[1]] else NA }
pst <- modifyList(P$strong_adolescent, list(HR_BRADY_MAX = 90))
oH <- sim(hcr(pst, 2000, 200), end = 60, delta = 0.25)
oL <- sim(hcr(pst, 1400, 100), end = 60, delta = 0.25)
chk("R2", "refeeding", "StRONG: days earlier to medical stability (HR >= 45, %mBMI >= 75), HCR vs LCR",
    "LOS -4.0 (-6.1 to -1.9) d", 1.9, 6.1, stab(oL) - stab(oH), "Garber 2021 (StRONG)")
pg <- modifyList(P$strong_adolescent, list(BASE_BMI = 0.785 * 20.5))
oH <- sim(hcr(pg, 1557, 100), end = 14, delta = 0.25); oL <- sim(hcr(pg, 1163, 100), end = 14, delta = 0.25)
chk("R3", "refeeding", "higher (1557) vs lower (1163 kcal) start: %mBMI difference at day 10", "0 to 2.4",
    0, 2.4, at(oH, 10, "pmBMI") - at(oL, 10, "pmBMI"), "Golden 2013; O'Connor 2016")
pw <- modifyList(P$severe_adolescent, list(BASE_BMI = 0.73 * 20.5, SEV = 0.7))
o <- sim(hcr(pw, 1900, 200, 3000), end = 21, delta = 0.1)
chk("R4", "refeeding", "Whitelaw: 1900 kcal start at 73 % IBW, phosphate nadir (mg/dL)",
    "37 % mild HP, none moderate", 2.4, 3.3, min(o$PHOS), "Whitelaw 2010", "fitted")
o <- sim(hcr(pw, 1300, 150, 3000), end = 21, delta = 0.1)
chk("R5", "refeeding", "Ornstein: 1300 + 150 kcal/d at 73 % IBW, phosphate nadir (mg/dL)",
    "73 % no HP (>= 3.0)", 2.9, 3.6, min(o$PHOS), "Ornstein 2003")
pm_lo <- modifyList(pw, list(BASE_BMI = 0.62 * 20.5))
o <- sim(hcr(pm_lo, 1300, 150, 3000), end = 21, delta = 0.1)
chk("R6", "refeeding", "Ornstein: same regimen at 62 % IBW, phosphate nadir (mg/dL)",
    "moderate HP in the most malnourished (< 3.0)", 1.5, 3.0, min(o$PHOS), "Ornstein 2003")
nad <- function(pm, s, e) min(sim(hcr(modifyList(pw, list(BASE_BMI = pm * 20.5)), s, e), end = 21, delta = 0.1)$PHOS)
d_pm  <- nad(0.85, 2000, 200) - nad(0.70, 2000, 200)
d_cal <- nad(0.78, 1400, 100) - nad(0.78, 2000, 200)
chk("R7", "refeeding", "nadir depends more on %mBMI than calories: d(pm 0.70 vs 0.85) / d(HCR vs LCR)",
    "> 1", 1, 100, d_pm / max(d_cal, 1e-6), "Golden 2013; O'Connor 2016")
o4 <- an_run(mod, "steep_noproph"); o5 <- an_run(mod, "steep_proph")
chk("R8", "refeeding", "steep escalation onto severe chronic AN, no prophylaxis: phosphate fall (%)",
    "severe (> 30 % fall)", 30, 70, 100 * (1 - min(o4$PHOS) / p$PHOS_NORM), "da Silva 2020 (ASPEN)")
chk("R9", "refeeding", "same with phosphate/Mg/thiamine prophylaxis: phosphate fall (%)",
    "< 20 % (at most mild)", 0, 20, 100 * (1 - min(o5$PHOS) / p$PHOS_NORM), "da Silva 2020 (ASPEN)")
pk <- list(HT = 1.63, BASE_BMI = 15.0, MEDIAN_BMI = 21.5, FM_FRAC0 = 0.12, SEV = 0.7, ADOLESCENT = 0)
o <- sim(hcr(pk, 1200, 171, 3600), end = 150, delta = 0.5)
iend <- which(o$pmBMI >= 92)[1]; if (is.na(iend)) iend <- nrow(o)
chk("R10", "refeeding", "Krahn: fat share of weight regained (inpatient to ~92 % mBMI)", "0.48",
    0.38, 0.58, (o$FM[iend] - o$FM[1]) / (o$Weight[iend] - o$Weight[1]), "Krahn 1993", "fitted")
chk("R11", "refeeding", "Krahn: REE per kg, 3600-kcal phase / 1200-kcal phase", "1.24 (37.3/30.0)",
    1.10, 1.40, at(o, 28, "REE_kg") / at(o, 3, "REE_kg"), "Krahn 1993", "fitted")
chk("R12", "refeeding", "Krahn: body fat at restoration (%)", "19 +/- 5", 14, 24, o$FatPct[iend],
    "Krahn 1993")

## ------------------------------------------------------- virtual trials --
vp <- an_vpop(300, "lock", seed = 11)
rem <- function(par) {
  o <- an_vp_sim(mod, vp, par = par, events = ev_sessions(sess_lock()), end = 730, delta = 365)
  c(eot = mean(o$Remission[o$time == 365]), fu = mean(o$Remission[o$time == 730]))
}
rF <- rem(list(FBT = 1, EI_START = 2600)); rA <- rem(list(FBT = 0, EI_START = 2600))
chk("V1", "psychotherapy", "Lock: FBT full remission at end of treatment (12 mo, %)", "42", 30, 55,
    100 * rF[["eot"]], "Lock 2010", "fitted")
chk("V2", "psychotherapy", "Lock: AFT full remission at end of treatment (%)", "23", 12, 35,
    100 * rA[["eot"]], "Lock 2010", "fitted")
chk("V3", "psychotherapy", "Lock: FBT full remission at 12-month follow-up (%)", "49", 37, 61,
    100 * rF[["fu"]], "Lock 2010")
chk("V4", "psychotherapy", "Lock: AFT full remission at 12-month follow-up (%)", "23", 12, 35,
    100 * rA[["fu"]], "Lock 2010")
vpa <- an_vpop(300, "attia", seed = 12)
sup <- ev_sessions(sess_weekly(8, every = 14))
oP <- an_vp_sim(mod, vpa, events = sup, end = 112, delta = 112)
oO <- an_vp_sim(mod, vpa, events = .add(sup, ev_olz_attia(112)), end = 112, delta = 112)
slope <- function(o) mean(o$BMI[o$time == 112] - o$BMI[o$time == 0]) / (112 / 30.44)
chk("V5", "drugs", "Attia: placebo BMI change (kg/m2 per month)", "0.095", 0.0, 0.20, slope(oP),
    "Attia 2019", "fitted")
chk("V6", "drugs", "Attia: olanzapine - placebo BMI slope (kg/m2 per month)", "0.164 (0.259 - 0.095)",
    0.08, 0.25, slope(oO) - slope(oP), "Attia 2019", "fitted")
dE <- mean(oO$EDEQ_global[oO$time == 112] - oO$EDEQ_global[oO$time == 0]) -
      mean(oP$EDEQ_global[oP$time == 112] - oP$EDEQ_global[oP$time == 0])
chk("V7", "drugs", "Attia: olanzapine - placebo change in EDE-Q global (points)",
    "no psychological benefit", -0.3, 0.3, dE, "Attia 2019; Bissada 2008")
vpw <- an_vpop(300, "walsh", seed = 13)
wpar <- list(INPATIENT = 1, EI_START = 2000, EI_ESCAL = 150, EI_PLAN_MAX = 3400,
             DISCHARGE_DAY = 84, POST_DC_PLAN = 2200)
cbt <- ev_sessions(sess_weekly(50, start = 84))
wP <- an_vp_sim(mod, vpw, par = wpar, events = cbt, end = 448, delta = 28)
wF <- an_vp_sim(mod, vpw, par = wpar, events = .add(cbt, ev_flx(60, 364, 84)), end = 448, delta = 28)
enrolled <- wP$ID[wP$time == 84 & wP$BMI >= 18.5]
maint <- function(o) mean(o$BMI[o$time == 448 & o$ID %in% enrolled] >= 18.5)
chk("V8", "drugs", "Walsh: placebo, BMI >= 18.5 at 52 weeks after restoration (%)",
    "31.5 (incl. dropouts)", 25, 65, 100 * maint(wP), "Walsh 2006")
chk("V9", "drugs", "Walsh: fluoxetine - placebo maintenance (percentage points)", "-5 (n.s.)",
    -10, 10, 100 * (maint(wF) - maint(wP)), "Walsh 2006; Attia 1998", "fitted")
o <- an_run(mod, "cbte")
chk("V10", "psychotherapy", "Fairburn: adult CBT-E BMI gain over 40 weeks (kg/m2)",
    "2.77 in completers", 2.0, 3.6, at(o, 280, "BMI") - o$BMI[1], "Fairburn 2013", "fitted")
chk("V11", "psychotherapy", "Fairburn: BMI change over 60-week follow-up (kg/m2)", "little deterioration",
    -0.8, 1.0, at(o, 700, "BMI") - at(o, 280, "BMI"), "Fairburn 2013")

## ------------------------------------------------------------------ bone --
oE <- an_run(mod, "e2", end = 546); oN <- an_run(mod, "fbt", par = list(EI_START = 2300), end = 546)
chk("O1", "bone", "Misra: transdermal E2 - placebo spine BMD Z-score at 18 months",
    "+0.21 (0.0695 per 6-mo visit)", 0.07, 0.35, tail(oE$BMD_Z, 1) - tail(oN$BMD_Z, 1), "Misra 2011", "fitted")
oT <- an_run(mod, "tptd"); oU <- sim(P$adult_bone, end = 365, delta = 0.5)
chk("O2", "bone", "Fazeli: teriparatide spine BMD change at 6 months (%)", "+6.0 +/- 1.4", 4.5, 7.5,
    tail(oT$BMD_pct, 1), "Fazeli 2014", "fitted")
chk("O3", "bone", "Fazeli: placebo spine BMD change at 6 months (%)", "+0.2 +/- 0.7", -1.5, 1.2,
    at(oU, 182, "BMD_pct"), "Fazeli 2014")
chk("O4", "bone", "Fazeli: P1NP at 3 months on teriparatide / baseline", "rises by 3 months", 1.5, 4,
    at(oT, 91, "P1NP") / oT$P1NP[1], "Fazeli 2014")
oR <- an_run(mod, "ris")
chk("O5", "bone", "Miller: risedronate - placebo spine BMD at 12 months (%)", "+3", 2.0, 4.0,
    tail(oR$BMD_pct, 1) - at(oU, 365, "BMD_pct"), "Miller 2011", "fitted")
oC <- an_run(mod, "ocp")
chk("O6", "bone", "Grinspoon: oral contraceptive - none, spine BMD at 9 months (%)", "+1.2 (n.s.)",
    -1.0, 2.5, tail(oC$BMD_pct, 1) - at(oU, 274, "BMD_pct"), "Grinspoon 2002")

## --------------------------------------------------------- reproduction --
o <- an_run(mod, "inpatient_hcr", end = 730)
im <- which(o$Menses == 1)[1]
chk("M1", "reproduction", "months from presentation to resumption of menses (treated)", "9.4 +/- 8.2",
    3, 18, if (is.na(im)) NA else o$time[im] / 30.44, "Golden 1997")
chk("M2", "reproduction", "leptin at resumption of menses (ng/mL)", "> 1.85 threshold", 1.85, 20,
    if (is.na(im)) NA else o$LEP[im], "Kopp 1997; Audi 1998")

res <- do.call(rbind, CHK)
write.csv(res, "an_calibration.csv", row.names = FALSE)
options(width = 200)
print(res[, c("id", "check", "target", "range", "value", "pass")], row.names = FALSE, right = FALSE)
cat(sprintf("\n%d/%d checks pass\n", sum(res$pass), nrow(res)))
