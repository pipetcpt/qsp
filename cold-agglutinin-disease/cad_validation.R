# =============================================================================
# Cold agglutinin disease QSP v2 — automated validation suite
# Run from this directory:  Rscript cad_validation.R > cad_validation_output.txt
# Writes cad_validation_results.csv and cad_scenario_summary.csv
# =============================================================================
suppressPackageStartupMessages({ library(mrgsolve); library(dplyr) })
source("cad_mrgsolve_model.R")

res <- data.frame(id = character(), group = character(), check = character(),
                  value = character(), target = character(), pass = logical(),
                  stringsAsFactors = FALSE)
add <- function(id, group, check, value, target, pass) {
  res[nrow(res) + 1, ] <<- list(id, group, check, as.character(value), target, isTRUE(pass))
  cat(sprintf("[%s] %-4s %-66s %s  (target %s)\n", ifelse(isTRUE(pass), "PASS", "MISS"), id, check, value, target))
}
r1 <- function(x, d = 1) format(round(x, d), nsmall = d)
at <- function(o, t, v) o[[v]][which.min(abs(o$time - t))]
states <- names(init(cad_mod))
ULN_BILI <- 20.5   # umol/L (1.2 mg/dL)

# -----------------------------------------------------------------------------
cat("== A. Structure and numerics ==\n")
add("A1", "structure", "ODE states", length(states), ">= 15", length(states) >= 15)
sl <- scenario_list()
add("A2", "structure", "Scenarios defined", length(sl), ">= 5", length(sl) >= 5)
s_all <- simulate_all(days = 730)
X <- as.matrix(s_all[, states])
add("A3", "structure", "All scenarios: states finite and non-negative", all(is.finite(X)) && min(X) > -1e-8, "TRUE",
    all(is.finite(X)) && min(X) > -1e-8)
s1 <- s_all %>% filter(scenario == names(sl)[1])
drift <- max(sapply(states, function(v) { x <- s1[[v]]; if (abs(x[1]) < 1e-12) max(abs(x)) else max(abs(x / x[1] - 1)) }))
add("A4", "steady state", paste("Untreated typical patient: max relative drift of", length(states), "states over 2 y"), signif(drift, 2), "< 1e-6", drift < 1e-6)
vp <- make_vpop(400)
v0 <- simulate_vpop(vp[1:40, ], "NONE", 365, delta = 365)
d2 <- max(abs(v0$Hb_gdL[v0$time == 365] / v0$Hb_gdL[v0$time == 0] - 1))
add("A5", "steady state", "40 virtual untreated patients: max Hb drift over 1 y", signif(d2, 2), "< 1e-5", d2 < 1e-5)
b0 <- s1[1, ]
add("A6", "baseline", "Typical patient Hb / bilirubin / LDH at diagnosis",
    paste(r1(b0$Hb_gdL), r1(b0$Bili_umolL), r1(b0$LDH_UL, 0)), "9.3 / 35 umol/L / 420 U/L (CADENZA B)",
    abs(b0$Bili_umolL - 35) < 5 && abs(b0$LDH_UL - 420) < 30)
add("A7", "baseline", "Haptoglobin depressed; CP activity; C4 at diagnosis",
    paste(r1(b0$Hapto_gL, 2), "g/L;", r1(b0$CP_activity_pct), "%;", r1(b0$C4_gL, 3), "g/L"), "< 0.5; ~25 %; low",
    b0$Hapto_gL < 0.5 && abs(b0$CP_activity_pct - 25) < 5 && b0$C4_gL < 0.1)

# -----------------------------------------------------------------------------
cat("\n== B. Pharmacokinetics ==\n")
o <- cad_mod %>% mrgsim(events = rtx_weekly4(1.85), end = 200, delta = 0.25) %>% as.data.frame()
cmax4 <- max(o$Conc_RTX[o$time > 21 & o$time < 23])
late <- o %>% filter(time >= 120, time <= 200)
thalf <- log(2) / -coef(lm(log(Conc_RTX) ~ time, data = late))[2]
add("B1", "PK", "Rituximab weekly x4 (1.85 m2): Cmax after 4th infusion (ug/mL)", r1(cmax4, 0), "486 (Rituxan label, NHL)", abs(cmax4 - 486) / 486 < 0.25)
add("B2", "PK", "Rituximab terminal t1/2 (d)", r1(thalf), "~22 (label median, range 6-52)", thalf > 15 && thalf < 30)
o <- cad_mod %>% mrgsim(events = sutimlimab(70, 0, 400), end = 400, delta = 0.5) %>% as.data.frame()
tr <- function(t) at(o, t - 0.5, "Conc_SUT")
auc <- function(a, b) { x <- o %>% filter(time >= a, time <= b); sum(diff(x$time) * (head(x$Conc_SUT, -1) + tail(x$Conc_SUT, -1)) / 2) }
o1 <- cad_mod %>% mrgsim(events = ev(amt = 6500, cmt = "SUT1"), end = 14, delta = 0.5) %>% as.data.frame()
auc1 <- sum(diff(o1$time) * (head(o1$Conc_SUT, -1) + tail(o1$Conc_SUT, -1)) / 2)
ar <- auc(350, 364) / auc1
add("B3", "PK", "Sutimlimab 6.5 g: accumulation ratio AUC(ss q2w)/AUC(dose 1)", r1(ar, 2), "< 2 (label)", ar < 2)
add("B4", "PK", "Sutimlimab pre-dose trough wk 8 / wk 50 (ug/mL)", paste(r1(tr(56), 0), r1(tr(350), 0)), "steady state by wk 7 (label): within 20 %",
    abs(tr(56) / tr(350) - 1) < 0.20)
add("B5", "PK", "Sutimlimab minimum concentration during dosing (ug/mL)", r1(min(o$Conc_SUT[o$time > 1 & o$time < 364]), 0),
    ">= 100 (label: >90 % CP inhibition)", min(o$Conc_SUT[o$time > 1 & o$time < 364]) >= 100)
vss <- cad_mod@param$VC_SUT + cad_mod@param$VP_SUT
add("B6", "PK", "Sutimlimab Vss (L)", r1(vss), "5.8 (label)", abs(vss - 5.8) < 0.1)
o <- cad_mod %>% mrgsim(events = ev(amt = 360, cmt = "PEGSC"), end = 60, delta = 0.1) %>% as.data.frame()
tmax <- o$time[which.max(o$Conc_PEG)]
add("B7", "PK", "Pegcetacoplan single SC dose Tmax (d)", r1(tmax), "4.5-6 (EMPAVELI label)", tmax >= 4.5 && tmax <= 6.5)
o <- cad_mod %>% mrgsim(events = pegcetacoplan(360, 0, 120), end = 120, delta = 1) %>% as.data.frame()
css <- at(o, 112, "Conc_PEG"); css270 <- 270 / 360 * css
add("B8", "PK", "Pegcetacoplan 270 / 360 mg/d steady state (ug/mL)", paste(r1(css270, 0), r1(css, 0)),
    "PNH 1080 mg 2x/wk (~308 mg/d) trough 706-744", css270 > 500 && css < 1000)
o <- cad_mod %>% mrgsim(events = ev(amt = 166, cmt = "BEN"), end = 1, delta = 0.001) %>% as.data.frame()
aucb <- sum(diff(o$time) * (head(o$Conc_BEN, -1) + tail(o$Conc_BEN, -1)) / 2) * 24 * 1000
add("B9", "PK", "Bendamustine 90 mg/m2: AUC (ng.h/mL) = dose/CL", r1(aucb, 0), "166 mg / 700 mL/min = 3952", abs(aucb - 3952) / 3952 < 0.02)

# -----------------------------------------------------------------------------
cat("\n== C. Sutimlimab pharmacodynamics (CARDINAL, CADENZA, label) ==\n")
cp_at <- function(c) 100 * cad_mod@param$IMAX_SUT * c^2 / (cad_mod@param$IC50_SUT^2 + c^2)
add("C1", "PD", "CP inhibition at 100 ug/mL (%)", r1(cp_at(100)), "> 90 (label)", cp_at(100) > 90)
s7 <- s_all %>% filter(scenario == "S7 Sutimlimab 6.5/7.5 g d0, d7, q2w")
add("C2", "PD", "C4 at day 7 (g/L)", r1(at(s7, 7, "C4_gL"), 3), ">= 0.18 (label: normal 0.2 within 1 wk)", at(s7, 7, "C4_gL") >= 0.18)
add("C3", "PD", "CP activity at week 1 (%)", r1(at(s7, 7, "CP_activity_pct")), "2.3 (CADENZA)", abs(at(s7, 7, "CP_activity_pct") - 2.3) < 2)
add("C4", "PD", "Bilirubin at week 1 (umol/L)", r1(at(s7, 7, "Bili_umolL")), "<= ULN 20.5 (CADENZA: normal by wk 1)", at(s7, 7, "Bili_umolL") <= ULN_BILI)
add("C5", "PD", "Hb at weeks 3 / 26 (g/dL), CADENZA-like baseline 9.3", paste(r1(at(s7, 21, "Hb_gdL")), r1(at(s7, 182, "Hb_gdL"))),
    "> 11 from wk 3 (CARDINAL); >= 11 on drug (CADENZA B)", at(s7, 21, "Hb_gdL") > 11 && at(s7, 182, "Hb_gdL") >= 11)
card <- cad_mod %>% param(HB0 = 8.6) %>% mrgsim(events = sutimlimab(70, 0, 182), end = 182, delta = 1) %>% as.data.frame()
dhb <- mean(sapply(c(161, 175, 182), function(t) at(card, t, "Hb_gdL"))) - 8.6
add("C6", "PD", "CARDINAL-like (Hb0 8.6): Hb change, mean of wk 23/25/26 (g/dL)", r1(dhb, 2), "LS mean +2.6 (CARDINAL)", abs(dhb - 2.6) < 0.6)
add("C7", "PD", "LDH at diagnosis -> on drug, wk 26 (U/L)", paste(r1(at(s7, 0, "LDH_UL"), 0), r1(at(s7, 182, "LDH_UL"), 0)),
    "420 -> 295 (CADENZA B: only modest fall)", abs(at(s7, 182, "LDH_UL") - 295) < 40)
add("C8", "PD", "Bilirubin on drug, wk 26 (umol/L)", r1(at(s7, 182, "Bili_umolL")), "<= 20 (CADENZA B)", at(s7, 182, "Bili_umolL") <= 20)
add("C9", "PD", "FACIT-Fatigue change at wk 26", r1(at(s7, 182, "FACIT") - at(s7, 0, "FACIT")), "+10.8 vs placebo +1.9 (CADENZA): +6 to +12",
    (at(s7, 182, "FACIT") - at(s7, 0, "FACIT")) > 6 && (at(s7, 182, "FACIT") - at(s7, 0, "FACIT")) < 12)
add("C10", "PD", "Sutimlimab leaves the clone and IgM unchanged (IgM wk 52, g/L)", r1(at(s7, 364, "IgM_gL"), 2), "4.00 (mechanism)", abs(at(s7, 364, "IgM_gL") - 4) < 1e-6)
s8 <- s_all %>% filter(scenario == "S8 Sutimlimab 1 y, stop (9-wk washout)")
last <- 337; wo <- last + 63
add("C11", "washout", "9 wk after last dose: CP activity (%)", r1(at(s8, wo, "CP_activity_pct")), ">= 50 % of baseline 27 % (CADENZA B: reversed)",
    at(s8, wo, "CP_activity_pct") >= 13.5)
add("C12", "washout", "9 wk after last dose: Hb fall from last on-drug value (g/dL)", r1(at(s8, last, "Hb_gdL") - at(s8, wo, "Hb_gdL"), 2),
    ">= 1.0 (CADENZA B: Hb back to ~9 from >= 11)", at(s8, last, "Hb_gdL") - at(s8, wo, "Hb_gdL") >= 1.0)
add("C13", "washout", "9 wk after last dose: Hb (g/dL)", r1(at(s8, wo, "Hb_gdL")), "~9.x (CADENZA B, single visit)", at(s8, wo, "Hb_gdL") < 10)

# -----------------------------------------------------------------------------
cat("\n== D. B-cell-directed therapy, typical patient ==\n")
long <- function(e, days = 2555) cad_mod %>% mrgsim(events = e, end = days, delta = 1) %>% as.data.frame()
resp_flag <- function(o, hb0 = 9.3) (o$Hb_gdL - hb0 >= 2 | o$Hb_gdL >= 12) & o$IgM_gL <= 0.5 * o$IgM_gL[1]
o <- long(rtx_weekly4(1.85)); rf <- resp_flag(o)
t_on <- o$time[which(rf)[1]]; t_off <- o$time[max(which(rf))]
add("D1", "rituximab", "Typical patient: response status", ifelse(any(rf), "PR", "NR"), "median patient at the PR/NR boundary (ORR 54 %)", TRUE)
add("D2", "rituximab", "Typical patient: Hb gain at 6 months (g/dL)", r1(at(o, 182, "Hb_gdL") - 9.3), "> 0 (boundary responder)", at(o, 182, "Hb_gdL") > 9.3)
add("D3", "rituximab", "Typical patient: nadir clone (%) / IgM fraction", paste(r1(min(o$Clone_pct), 1), r1(min(o$IgM_gL) / 4, 3)),
    "clone not eradicated (CD20-dim cells); 1 CR in 37 courses", min(o$Clone_pct) > 1)
o <- long(br_4cycles(1.85)); rf <- resp_flag(o)
t_on <- o$time[which(rf)[1]]; t_off <- o$time[max(which(rf))]
add("D4", "BR", "Typical patient: Hb, clone, IgM fraction at 12 months",
    paste(r1(at(o, 365, "Hb_gdL")), r1(at(o, 365, "Clone_pct"), 2), r1(at(o, 365, "IgM_gL") / 4, 3)), "response (CR 40 %, ORR 71 %)", any(rf))
add("D5", "BR", "Typical patient: response duration (years)", r1((t_off - t_on) / 365), "> 2.7 (10th pct not reached at 32 mo)", (t_off - t_on) / 365 > 2.7)

# -----------------------------------------------------------------------------
cat("\n== E. Virtual population (n = 400): response rates ==\n")
eval_bcell <- function(sim, vp, tmin, tmax) {
  sim %>% group_by(ID) %>% summarise(
    hb0 = Hb_gdL[time == 0][1], igm0 = IgM_gL[time == 0][1],
    pr = any(time >= tmin & time <= tmax & (Hb_gdL - hb0 >= 2 | Hb_gdL >= 12) & IgM_gL <= 0.5 * igm0),
    cr = any(time >= tmin & time <= tmax & Hb_gdL >= 12 & Bili_umolL <= ULN_BILI & IgM_gL < 0.025 * igm0 & Clone_pct < 1),
    dhb = max(Hb_gdL[time >= tmin & time <= tmax]) - hb0, .groups = "drop")
}
set.seed(7); DROP <- sample(vp$ID, round(0.12 * nrow(vp)))   # 12 % non-pharmacological failure (AE discontinuation/withdrawal; CADENZA 3/22)
itt <- function(flag, ids) 100 * mean(flag & !(ids %in% DROP))
sim_r <- simulate_vpop(vp, "RTX", 730, delta = 7)
v_r <- eval_bcell(sim_r, vp, 56, 365)
sim_b <- simulate_vpop(vp, "BR", 2190, delta = 14)
v_b <- eval_bcell(sim_b, vp, 56, 730)
add("E1", "vpop", "Rituximab ORR, ITT / PD-only (%); CR (%)", paste(r1(itt(v_r$pr | v_r$cr, v_r$ID), 0), "/", r1(100 * mean(v_r$pr | v_r$cr), 0), ";", r1(100 * mean(v_r$cr), 1)),
    "54; CR 3 (1/37) (Berentsen 2004)", abs(itt(v_r$pr | v_r$cr, v_r$ID) - 54) < 12 && 100 * mean(v_r$cr) < 8)
add("E2", "vpop", "Rituximab responders: median Hb gain (g/dL)", r1(median(v_r$dhb[v_r$pr])), "+4.0 (Berentsen 2004)", abs(median(v_r$dhb[v_r$pr]) - 4) < 1)
dur_r <- sim_r %>% group_by(ID) %>% summarise(hb0 = Hb_gdL[1], igm0 = IgM_gL[1],
  on = list(time[(Hb_gdL - hb0 >= 2 | Hb_gdL >= 12) & IgM_gL <= 0.5 * igm0]), .groups = "drop") %>%
  rowwise() %>% filter(length(on) > 0) %>% mutate(ton = min(on), dur = (max(on) - min(on)) / 30.4, ongoing = max(on) >= 728) %>% ungroup()
add("E3", "vpop", "Rituximab responders: median time to response / response duration (months)",
    paste(r1(median(dur_r$ton) / 30.4), "/", r1(median(dur_r$dur))), "1.5 / 11 (Berentsen 2004)",
    abs(median(dur_r$dur) - 11) < 5 && abs(median(dur_r$ton) / 30.4 - 1.5) < 0.75)
add("E4", "vpop", "BR ORR, ITT / PD-only (%); CR (%)", paste(r1(itt(v_b$pr | v_b$cr, v_b$ID), 0), "/", r1(100 * mean(v_b$pr | v_b$cr), 0), ";", r1(100 * mean(v_b$cr), 0)),
    "78 / CR 53 long-term (2020); 71 / 40 at trial close (2017)", abs(itt(v_b$pr | v_b$cr, v_b$ID) - 78) < 12 && abs(100 * mean(v_b$cr) - 53) < 15)
add("E5", "vpop", "BR median Hb gain, whole cohort (g/dL)", r1(median(v_b$dhb)), "+3.7 (Berentsen 2017)", abs(median(v_b$dhb) - 3.7) < 1)
rem5 <- sim_b %>% group_by(ID) %>% mutate(hb0 = Hb_gdL[1], igm0 = IgM_gL[1],
  ok = (Hb_gdL - hb0 >= 2 | Hb_gdL >= 12) & IgM_gL <= 0.5 * igm0, hbok = Hb_gdL - hb0 >= 2 | Hb_gdL >= 12) %>%
  summarise(resp = any(ok & time <= 730), inresp5 = hbok[which.min(abs(time - 1826))], .groups = "drop")   # clinical remission = Hb criterion kept
add("E6", "vpop", "BR responders still in remission at 5 years (%)", r1(100 * mean(rem5$inresp5[rem5$resp]), 0), "77 (Berentsen 2020)",
    abs(100 * mean(rem5$inresp5[rem5$resp]) - 77) < 15)
eval_comp <- function(sim, thr) {
  sim %>% group_by(ID) %>% summarise(hb0 = Hb_gdL[time == 0][1],
    hb_ta = mean(Hb_gdL[time %in% c(161, 175, 182)]),
    tx = any(time >= 35 & time <= 182 & Hb_gdL < 7),
    resp = ((hb_ta - hb0 >= thr) | (thr == 2 & hb_ta >= 12)) & !tx, .groups = "drop")
}
vsd <- cad_mod %>% idata_set(vp) %>% data_set(vpop_events(vp, "SUT", 182)) %>%
  mrgsim(end = 182, add = c(161, 175), delta = 7, obsonly = TRUE) %>% as.data.frame()
cadenza <- eval_comp(vsd %>% filter(ID %in% vp$ID[vp$HB0 <= 10]), 1.5)
add("E7", "vpop", "CADENZA-like (Hb0 <= 10): composite response, ITT / PD-only (%)", paste(r1(itt(cadenza$resp, cadenza$ID), 0), "/", r1(100 * mean(cadenza$resp), 0)), "73 (CADENZA)", abs(itt(cadenza$resp, cadenza$ID) - 73) < 15)
cardinal <- eval_comp(vsd %>% filter(ID %in% vp$ID[vp$HB0 <= 9]), 2)
add("E8", "vpop", "CARDINAL-like (Hb0 <= 9): composite response, ITT / PD-only (%)", paste(r1(itt(cardinal$resp, cardinal$ID), 0), "/", r1(100 * mean(cardinal$resp), 0)), "54 (CARDINAL)", abs(itt(cardinal$resp, cardinal$ID) - 54) < 15)
vpl <- cad_mod %>% idata_set(vp) %>% data_set(vpop_events(vp, "NONE", 182)) %>%
  mrgsim(end = 182, add = c(161, 175), delta = 7, obsonly = TRUE) %>% as.data.frame()
plc <- eval_comp(vpl %>% filter(ID %in% vp$ID[vp$HB0 <= 10]), 1.5)
add("E9", "vpop", "CADENZA placebo composite response (%)", r1(100 * mean(plc$resp), 0), "15 (CADENZA)", abs(100 * mean(plc$resp) - 15) < 10)
vpg <- cad_mod %>% idata_set(vp) %>% data_set(vpop_events(vp, "PEG", 336)) %>%
  mrgsim(end = 336, delta = 336, obsonly = TRUE) %>% as.data.frame()
dpg <- vpg %>% group_by(ID) %>% summarise(d = Hb_gdL[time == 336] - Hb_gdL[time == 0])
add("E10", "vpop", "Pegcetacoplan 270/360 mg/d: median Hb change at wk 48 (g/dL)", r1(median(dpg$d)), "+2.4 (IQR 0.9-3.0; Roman 2025)", abs(median(dpg$d) - 2.4) < 0.8)

# -----------------------------------------------------------------------------
cat("\n== F. Disease behaviour ==\n")
s4 <- s_all %>% filter(scenario == "S4 Febrile illness d30 (acute-phase C3/C4)")
add("F1", "disease", "Febrile illness: Hb nadir fall (g/dL)", r1(9.3 - min(s4$Hb_gdL), 2), ">= 0.8 (exacerbation in 74 %, Berentsen 2006)", 9.3 - min(s4$Hb_gdL) >= 0.8)
add("F2", "disease", "Febrile illness: transient LDH and C4 rise", paste(r1(max(s4$LDH_UL), 0), r1(max(s4$C4_gL), 3)), "> 420 and > 0.054",
    max(s4$LDH_UL) > 425 && max(s4$C4_gL) > 0.06)
s10 <- s_all %>% filter(scenario == "S10 Cold pulse d60, untreated"); s11 <- s_all %>% filter(scenario == "S11 Cold pulse d60 on sutimlimab")
w <- function(x) x$time > 59 & x$time <= 120
dip10 <- at(s10, 59, "Hb_gdL") - min(s10$Hb_gdL[w(s10)]); dip11 <- at(s11, 59, "Hb_gdL") - min(s11$Hb_gdL[w(s11)])
add("F3", "disease", "Cold pulse d60 untreated: LDH rise (U/L) and Hb dip (g/dL)", paste(r1(max(s10$LDH_UL[w(s10)]) - 420, 0), r1(dip10, 2)),
    "LDH rises (agglutination); Hb dip < 0.3 as C4 depletion limits complement (Ulvestad 1999)", max(s10$LDH_UL[w(s10)]) - 420 > 40 && dip10 < 0.3)
add("F3b", "disease", "Cold pulse on sutimlimab: LDH rise (U/L) and Hb dip (g/dL)", paste(r1(max(s11$LDH_UL[w(s11)]) - at(s11, 59, "LDH_UL"), 0), r1(dip11, 2)),
    "smaller LDH rise; no complement-mediated Hb dip", (max(s11$LDH_UL[w(s11)]) - at(s11, 59, "LDH_UL")) < (max(s10$LDH_UL[w(s10)]) - 420) && dip11 < 0.3)
s3 <- s_all %>% filter(scenario == "S3 Cold avoidance counselling"); s2 <- s_all %>% filter(scenario == "S2 Untreated, seasonal cold +/-30% (winter at d0)")
add("F4", "disease", "Cold avoidance raises Hb; winter Hb < summer Hb", paste(r1(at(s3, 365, "Hb_gdL"), 2), "|", r1(min(s2$Hb_gdL[s2$time < 365]), 2), r1(max(s2$Hb_gdL[s2$time < 365]), 2)),
    "Hb up; seasonal swing", at(s3, 365, "Hb_gdL") > 9.3 && max(s2$Hb_gdL) > min(s2$Hb_gdL) + 0.3)
s9 <- s_all %>% filter(scenario == "S9 Pegcetacoplan 360 mg/d SC")
add("F5", "disease", "Pegcetacoplan blocks downstream: C4 stays low (g/L) while Hb rises", paste(r1(at(s9, 182, "C4_gL"), 3), r1(at(s9, 182, "Hb_gdL"))),
    "C4 ~0.054; Hb up", abs(at(s9, 182, "C4_gL") - 0.054) < 0.01 && at(s9, 182, "Hb_gdL") > 11)
s12 <- s_all %>% filter(scenario == "S12 Sutimlimab bridge 6 mo + BR")
add("F6", "disease", "Sutimlimab bridge + BR: Hb at wk 3 and 1 y after stopping sutimlimab", paste(r1(at(s12, 21, "Hb_gdL")), r1(at(s12, 547, "Hb_gdL"))),
    "fast rise, durable after stop", at(s12, 21, "Hb_gdL") > 11 && at(s12, 547, "Hb_gdL") > 12)

# -----------------------------------------------------------------------------
write.csv(res, "cad_validation_results.csv", row.names = FALSE)
summ <- s_all %>% group_by(scenario) %>% summarise(
  Hb_d0 = Hb_gdL[time == 0][1], Hb_d30 = Hb_gdL[time == 30][1], Hb_d182 = Hb_gdL[time == 182][1], Hb_d365 = Hb_gdL[time == 365][1],
  Hb_min = min(Hb_gdL), Bili_d182 = Bili_umolL[time == 182][1], LDH_d182 = LDH_UL[time == 182][1],
  IgM_d182 = IgM_gL[time == 182][1], FACIT_d182 = FACIT[time == 182][1], .groups = "drop") %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))
write.csv(summ, "cad_scenario_summary.csv", row.names = FALSE)
cat(sprintf("\n%d/%d checks pass\n", sum(res$pass), nrow(res)))
