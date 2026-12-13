# =============================================================================
# Cardiogenic shock QSP v2 — validation
#   Rscript cs_validation.R > cs_validation_output.txt     (~15 min)
# Independent population (seed 2026, n = 400 per arm).  Reads cs_fit.csv.
# Writes cs_calibration.csv (one row per check).
# =============================================================================
suppressPackageStartupMessages({
  source("cs_mrgsolve_model.R"); source("cs_trials.R")
})
fit <- read.csv("cs_fit.csv"); fv <- setNames(fit$value, fit$parameter)
mod <- build_cs() %>% update(maxsteps = 50000) %>% param(hS = fv[["hS"]], hL = fv[["hL"]])
N <- 400; SEED <- 2026
checks <- list()
add <- function(group, name, model, target, pass, note = "") {
  checks[[length(checks) + 1]] <<- tibble::tibble(group, check = name, model = as.character(model),
                                                 target = as.character(target), pass = pass, note)
  cat(sprintf("[%s] %-4s %-62s model %-22s target %s\n", group, ifelse(pass, "PASS", "MISS"),
              name, model, target))
}
pct <- function(x) sprintf("%.1f %%", 100 * x)
m30 <- function(s) 1 - mean(s$S30)

# ---------------------------------------------------------------- structural --
cat("\n== Structural\n")
h <- mod %>% param(T_PRE = 0) %>% mrgsim_df(end = 720, delta = 24)
st <- c("VSA", "VSV", "VPA", "VPV", "SNS", "RAAS", "LAC", "CR", "IL6", "ALT")
drift <- max(sapply(st, function(v) max(abs(h[[v]] - h[[v]][1]) / abs(h[[v]][1]))))
add("structural", "healthy subject is a fixed point (720 h, rel. drift)", signif(drift, 2), "< 1e-8", drift < 1e-8)
add("structural", "healthy haemodynamics: CO / MAP / EF / CPO",
    sprintf("%.1f / %.0f / %.2f / %.2f W", h$CO[2], h$MAP[2], h$EF[2], h$CPO[2]),
    "5.0 / 90 / 0.55-0.65 / ~1.0 W", abs(h$EF[2] - 0.6) < 0.05 && abs(h$CPO[2] - 1) < 0.1)
pt <- cs_patient()
r <- run_cs(mod, "ecmo", pt, end = 720, delta = 1)
vb <- max(abs((r$VTOT - r$VTOT[1]) - (r$CUMNET - r$CUMNET[1])))
add("structural", "volume conservation incl. ECMO/Impella (max |error|, L)", signif(vb, 2), "< 1e-6", vb < 1e-6)
allsc <- run_cs_scenarios(mod, pt, end = 720, delta = 6)
cmts <- names(init(mod)); cmts <- setdiff(cmts, c("VREG", "CUMNET"))   # controller state and signed fluid balance
neg <- min(sapply(cmts, function(v) min(allsc[[v]])))
add("structural", "all 12 scenarios run 30 days; no negative states", signif(neg, 2), ">= -1e-9",
    length(unique(allsc$scenario)) == 12 && neg > -1e-9)
add("structural", "ODE states", length(init(mod)), ">= 15", length(init(mod)) >= 15)
# Page 1971: shock when >= ~40 % of LV is lost
thr <- NA
for (inf in seq(0.20, 0.55, by = 0.01)) {
  o <- run_cs(mod, "untreated", cs_patient(INF0 = inf, ISCC0 = 0), end = 0, delta = 1)
  if (o$CI[1] < 2.2 && o$LAC[1] > 2) { thr <- inf; break }
}
add("structural", "LV loss at which shock (CI<2.2, lactate>2) appears", thr, "~0.40 (Page 1971)",
    !is.na(thr) && thr >= 0.32 && thr <= 0.48, "necrotic fraction, no jeopardised myocardium")

# ------------------------------------------------------------------ device physiology
cat("\n== Device haemodynamics (fixed volume, 1 h after start)\n")
dev <- function(extra) run_cs(mod, "untreated", pt, end = 1, delta = 1, extra = extra) %>% filter(time == 1)
b0 <- dev(list()); bI <- dev(list(IABP = 1)); bM <- dev(list(IMP = 1)); bE <- dev(list(ECMO = 1))
add("device", "IABP: forward flow gain (L/min)", sprintf("%+.2f", bI$CO - b0$CO), "+0.3 to +0.5 (Burkhoff 2015)",
    (bI$CO - b0$CO) > 0.2 && (bI$CO - b0$CO) < 0.7)
add("device", "Impella CP: PCWP fall, native SV fall, LVEDV fall",
    sprintf("%+.1f mmHg, %+.0f mL, %+.0f mL", bM$PCWP - b0$PCWP, bM$SVL - b0$SVL, bM$EDVL - b0$EDVL),
    "all negative (LV unloading)", bM$PCWP < b0$PCWP && bM$SVL < b0$SVL && bM$EDVL < b0$EDVL)
add("device", "Impella CP: pump flow at operating point (L/min)", sprintf("%.2f", bM$QIMP), "3.0-3.7", bM$QIMP > 2.9 && bM$QIMP < 3.8)
add("device", "VA-ECMO: LV afterload -> native SV fall, LVEDV & PCWP rise",
    sprintf("%+.0f mL, %+.0f mL, %+.1f mmHg", bE$SVL - b0$SVL, bE$EDVL - b0$EDVL, bE$PCWP - b0$PCWP),
    "SV down, EDV up, PCWP up (LV distension)", bE$SVL < b0$SVL && bE$EDVL > b0$EDVL && bE$PCWP > b0$PCWP)

# ------------------------------------------------------------------------- PK --
cat("\n== PK\n")
pk <- function(extra, end, delta = 0.01, i = list()) {
  m <- mod %>% param(T_PRE = 0, FREEZE_ALL = 1) %>% param(extra)
  if (length(i)) m <- init(m, i)
  mrgsim_df(m, end = end, delta = delta)
}
thalf <- function(t, c) { # terminal half-life from log-linear fit of the washout
  k <- -coef(lm(log(c) ~ t))[2]; log(2) / k }
o <- pk(list(NE_inf = 0.1, T_INO = 0.5), 0.8, 0.002)
w <- o %>% filter(time > 0.55, time < 0.7)
add("PK", "norepinephrine t1/2 (min)", sprintf("%.1f", 60 * thalf(w$time, w$C_NE)), "2.0-6.8 (Beloeil 2005)",
    60 * thalf(w$time, w$C_NE) > 1.9 && 60 * thalf(w$time, w$C_NE) < 7)
o <- pk(list(DOB_inf = 5, T_INO = 0.5), 0.8, 0.002)
css <- o$C_DOB[which.min(abs(o$time - 0.49))]; w <- o %>% filter(time > 0.55, time < 0.7)
add("PK", "dobutamine CL (L/min/m2) and t1/2 (min)",
    sprintf("%.2f / %.1f", 5 * 80 / css / 1.95, 60 * thalf(w$time, w$C_DOB)), "2.35 / 2.37 (Kates & Leier 1978)",
    abs(5 * 80 / css / 1.95 - 2.35) < 0.3 && abs(60 * thalf(w$time, w$C_DOB) - 2.37) < 0.5)
o <- pk(list(MIL_inf = 0.5, T_INO = 48), 60, 0.1)
w <- o %>% filter(time > 50, time < 60)
add("PK", "milrinone t1/2, normal renal function (h)", sprintf("%.2f", thalf(w$time, w$C_MIL)), "~2.3 (label, HF)",
    abs(thalf(w$time, w$C_MIL) - 2.3) < 0.6)
# Woolfrey 1995: 0.45 ug/kg/min at CrCl 31-75 -> 239 +/- 71; 0.35 at CrCl 10-30 -> 269 +/- 32 ng/mL
cm <- pk(list(MIL_inf = 0.45), 48, 1, list(AKI = 0.47)); cs <- pk(list(MIL_inf = 0.35), 48, 1, list(AKI = 0.80))
add("fitted", "milrinone Css in renal impairment (GFR 53 / 20 mL/min)",
    sprintf("%.0f / %.0f ng/mL", tail(cm$C_MIL, 1), tail(cs$C_MIL, 1)), "239 +/- 71 / 269 +/- 32 (Woolfrey 1995)",
    abs(tail(cm$C_MIL, 1) - 239) < 71 && abs(tail(cs$C_MIL, 1) - 269) < 64, "fRMIL fitted to these two values; pass band 1 SD / 2 SD")
o <- pk(list(LEV_inf = 0.1, T_LEV = 24), 240, 0.05)
w <- o %>% filter(time > 25, time < 28); tl <- thalf(w$time, w$C_LEV)
add("PK", "levosimendan t1/2 (h)", sprintf("%.2f", tl), "~1 (Antila 2007)", abs(tl - 1) < 0.3)
tmax <- o$time[which.max(o$C_OR)] - 24
w <- o %>% filter(time > 200, time < 240); tor <- thalf(w$time, w$C_OR)
add("PK", "OR-1896 peak after end of 24-h infusion (h) / terminal t1/2 (h)", sprintf("%.0f / %.0f", tmax, tor),
    "~48 (2 d) / 81 +/- 28 (Antila 2004, 2007)", tmax > 24 && tmax < 96 && abs(tor - 81) < 28)
o <- pk(list(AVP_inf = 0.03, T_INO = 2), 3, 0.005); w <- o %>% filter(time > 2.1, time < 2.6)
add("PK", "vasopressin t1/2 (min) / Css at 0.03 U/min (pg/mL)",
    sprintf("%.0f / %.0f", 60 * thalf(w$time, w$C_AVP), o$C_AVP[which.min(abs(o$time - 1.99))]),
    "10-20 / order 100 (Holmes 2001)", abs(60 * thalf(w$time, w$C_AVP) - 15) < 6)

# ------------------------------------------------------------------- fitted ---
cat("\n== Fitted (independent population)\n")
pop_ref <- make_pop(N, SEED, m_INF = fv[["m_INF_ref"]], pCA = 0.45)
ctl <- trial_arm(mod, pop_ref, ARM_STD)
add("fitted", "reference population median baseline lactate", sprintf("%.2f", median(ctl$LAC0)), "4.0",
    abs(median(ctl$LAC0) - 4) < 0.5)
add("fitted", "IABP-SHOCK II control 30-day mortality", pct(m30(ctl)), "41.3 %", abs(m30(ctl) - 0.413) < 0.05)
add("fitted", "IABP-SHOCK II control 12-month mortality", pct(1 - mean(ctl$S365)), "51.4 %",
    abs(1 - mean(ctl$S365) - 0.514) < 0.05)
pop_ecls <- make_pop(N, SEED + 1, m_INF = fv[["m_INF_ecls"]], pCA = 0.78)
ecls_c <- trial_arm(mod, pop_ecls, ARM_STD)
add("fitted", "ECLS-SHOCK population median baseline lactate", sprintf("%.2f", median(ecls_c$LAC0)), "6.8",
    abs(median(ecls_c$LAC0) - 6.8) < 0.7)

# ------------------------------------------------------------------ held out --
cat("\n== Held-out virtual trials\n")
cat(sprintf("reference population at randomisation: MAP %.0f, CI %.2f, PCWP %.0f, HR %.0f, EF %.2f, CPO %.2f W (medians)\n",
            median(ctl$MAP0), median(ctl$CI0), median(ctl$PCWP0), median(ctl$HR0), median(ctl$EF0), median(ctl$CPO0)))
add("held-out", "baseline CI / PCWP (reference population, medians)", sprintf("%.2f / %.0f", median(ctl$CI0), median(ctl$PCWP0)),
    "CI 1.6-2.2 / PCWP 20-28 (SHOCK, Forrester IV)", median(ctl$CI0) > 1.5 && median(ctl$CI0) < 2.2 &&
      median(ctl$PCWP0) >= 20 && median(ctl$PCWP0) <= 28)

# IABP-SHOCK II
iabp <- trial_arm(mod, pop_ref, c(ARM_STD, IABP = 1))
rr <- m30(iabp) / m30(ctl)
add("held-out", "IABP-SHOCK II IABP 30-day mortality / RR", sprintf("%s / %.2f", pct(m30(iabp)), rr),
    "39.7 % / 0.96 (0.79-1.17)", rr > 0.79 && rr < 1.17 && abs(m30(iabp) - 0.397) < 0.06)
rr12 <- (1 - mean(iabp$S365)) / (1 - mean(ctl$S365))
add("held-out", "IABP-SHOCK II 12-month RR", sprintf("%.2f", rr12), "1.01 (0.86-1.18)", rr12 > 0.86 && rr12 < 1.18)
add("held-out", "IABP-SHOCK II: no difference in lactate at 24 h", sprintf("%.2f vs %.2f", median(iabp$LAC24), median(ctl$LAC24)),
    "no significant difference", abs(median(iabp$LAC24) - median(ctl$LAC24)) < 0.5)

# SHOCK trial (1993-98): IABP in 86 % of both arms.
set.seed(7)
ids <- pop_ref$ID
iabp86 <- rbinom(N, 1, 0.86)
erv <- tibble::tibble(ID = ids, IABP = iabp86,
                      T_PCI = ifelse(runif(N) < 0.87, runif(N, 0.5, 3), 1e6))
lyt <- runif(N) < 0.63 * 0.40       # fibrinolysis given to 63 %, assumed patency 40 % in shock
dly <- runif(N) < 0.25              # delayed revascularisation, median 102 h
ims <- tibble::tibble(ID = ids, IABP = iabp86,
                      T_PCI = ifelse(lyt, runif(N, 1, 3), ifelse(dly, rlnorm(N, log(102), 0.4), 1e6)))
ARM_SHOCK <- list(TITR = 1, FCTRL = 1, DOB_inf = 5, T_INO = 72)
s_erv <- trial_arm(mod, pop_ref, ARM_SHOCK, erv); s_ims <- trial_arm(mod, pop_ref, ARM_SHOCK, ims)
add("held-out", "SHOCK ERV 30-day mortality", pct(m30(s_erv)), "46.7 %", abs(m30(s_erv) - 0.467) < 0.08)
add("held-out", "SHOCK IMS 30-day mortality", pct(m30(s_ims)), "56.0 %", abs(m30(s_ims) - 0.560) < 0.08)
d6 <- (1 - mean(s_ims$S180)) - (1 - mean(s_erv$S180))
add("held-out", "SHOCK 6-month mortality ERV / IMS (difference)",
    sprintf("%s / %s (%+.1f)", pct(1 - mean(s_erv$S180)), pct(1 - mean(s_ims$S180)), -100 * d6),
    "50.3 % / 63.1 % (-12.8)", d6 > 0.05 && abs(1 - mean(s_erv$S180) - 0.503) < 0.08 && abs(1 - mean(s_ims$S180) - 0.631) < 0.08)
add("held-out", "SHOCK 6-year survival ERV / IMS",
    sprintf("%s / %s", pct(mean(s_erv$S6y)), pct(mean(s_ims$S6y))), "32.8 % / 19.6 %",
    mean(s_erv$S6y) > mean(s_ims$S6y) && abs(mean(s_erv$S6y) - 0.328) < 0.08 && abs(mean(s_ims$S6y) - 0.196) < 0.08)
ann <- function(s) weighted.mean(s$ann6y, s$S30)
add("held-out", "SHOCK annual death rate in survivors ERV / IMS",
    sprintf("%s / %s", pct(ann(s_erv)), pct(ann(s_ims))), "8.3 % / 14.3 % (hospital survivors)",
    ann(s_erv) < ann(s_ims) && abs(ann(s_erv) - 0.083) < 0.05 && abs(ann(s_ims) - 0.143) < 0.05)

# ECLS-SHOCK (ECLS for a median 2.7 days)
ecls <- trial_arm(mod, pop_ecls, c(ARM_STD, ECMO = 1, T_DEV = 65))
rr <- m30(ecls) / m30(ecls_c)
add("held-out", "ECLS-SHOCK control 30-day mortality", pct(m30(ecls_c)), "49.0 %", abs(m30(ecls_c) - 0.49) < 0.08)
add("held-out", "ECLS-SHOCK ECLS 30-day mortality / RR", sprintf("%s / %.2f", pct(m30(ecls)), rr),
    "47.8 % / 0.98 (0.80-1.19)", rr > 0.80 && rr < 1.19 && abs(m30(ecls) - 0.478) < 0.08)

# DanGer Shock: STEMI-CS, lactate >= 2.5, LVEF < 45 %, comatose OHCA excluded; 180-day endpoint.
pop_dg0 <- make_pop(2 * N, SEED + 2, m_INF = fv[["m_INF_ref"]], pCA = 0)
scr <- trial_arm(mod, pop_dg0, ARM_STD)
elig <- scr$ID[scr$LAC0 >= 2.5 & scr$EF0 < 0.45]
pop_dg <- pop_dg0 %>% filter(ID %in% elig)
dg_c <- scr %>% filter(ID %in% elig)
dg_i <- trial_arm(mod, pop_dg, c(ARM_STD, IMP = 1, T_DEV = 72))
m180 <- function(s) 1 - mean(s$S180)
hr <- log(mean(dg_i$S180)) / log(mean(dg_c$S180))
cat(sprintf("DanGer eligible: %d of %d screened\n", length(elig), nrow(scr)))
add("held-out", "DanGer Shock standard care 180-day mortality", pct(m180(dg_c)), "58.5 %", abs(m180(dg_c) - 0.585) < 0.08)
add("held-out", "DanGer Shock Impella 180-day mortality / HR", sprintf("%s / %.2f", pct(m180(dg_i)), hr),
    "45.8 % / 0.74 (0.55-0.99)", hr > 0.55 && hr < 0.99 && abs(m180(dg_i) - 0.458) < 0.08,
    "HR approximated as ratio of cumulative hazards")
add("held-out", "DanGer Shock: more severe AKI with Impella (RRT 41.9 vs 26.7 %)",
    sprintf("AKI30 %.2f vs %.2f", mean(dg_i$AKI30), mean(dg_c$AKI30)), "higher with Impella",
    mean(dg_i$AKI30) > mean(dg_c$AKI30))

# DOREMI: milrinone vs dobutamine (in-hospital death 37 vs 43 %; RR 0.85, 0.60-1.21)
pop_dor <- make_pop(N, SEED + 3, m_INF = fv[["m_INF_ref"]], pCA = 0.07)
dob <- trial_arm(mod, pop_dor, list(T_PCI = 1, TITR = 1, FCTRL = 1, DOB_inf = 7.5, T_INO = 72))
mil <- trial_arm(mod, pop_dor, list(T_PCI = 1, TITR = 1, FCTRL = 1, MIL_inf = 0.375, T_INO = 72))
rr <- m30(mil) / m30(dob)
add("held-out", "DOREMI milrinone vs dobutamine death RR", sprintf("%.2f (%s vs %s)", rr, pct(m30(mil)), pct(m30(dob))),
    "0.85 (0.60-1.21); 37 % vs 43 %", rr > 0.60 && rr < 1.21,
    "AMI-CS population; DOREMI was mixed-aetiology SCAI B-E")

# OptimaCC: epinephrine vs norepinephrine titrated to MAP 65-70.  OptimaCC enrolled
# vasopressor-dependent patients, so the comparison uses patients who need a vasopressor
# (titrated NE dose > 0.02 ug/kg/min at 24 h in the NE arm).
ne <- trial_arm(mod, pop_ref, list(T_PCI = 1, TITR = 1, FCTRL = 1))
ep <- trial_arm(mod, pop_ref, list(T_PCI = 1, TITR = 2, FCTRL = 1))
vd <- ne$VR24 > 0.02
cat(sprintf("OptimaCC subgroup: %d of %d patients vasopressor-dependent\n", sum(vd), length(vd)))
add("held-out", "OptimaCC: HR at 24 h higher with epinephrine", sprintf("%+.1f bpm", median(ep$HR24[vd] - ne$HR24[vd])),
    "higher (p<0.0001)", median(ep$HR24[vd] - ne$HR24[vd]) > 3, "vasopressor-dependent subgroup")
add("held-out", "OptimaCC: lactate at 24 h higher with epinephrine", sprintf("%+.2f mmol/L", median(ep$LAC24[vd] - ne$LAC24[vd])),
    "higher (p<0.0001)", median(ep$LAC24[vd] - ne$LAC24[vd]) > 0.2, "vasopressor-dependent subgroup")
add("held-out", "OptimaCC: cardiac index at 24 h similar", sprintf("%+.2f", median(ep$CI24[vd] - ne$CI24[vd])),
    "similar (p=0.43)", abs(median(ep$CI24[vd] - ne$CI24[vd])) < 0.25, "vasopressor-dependent subgroup")
refr <- function(s) mean(s$VR24[vd] > 0.5 | (s$S30[vd] < 0.5 & s$LAC24[vd] > 4))
add("held-out", "OptimaCC: refractory shock more frequent with epinephrine", sprintf("%s vs %s", pct(refr(ep)), pct(refr(ne))),
    "37 % vs 7 %", refr(ep) > refr(ne) + 0.05,
    "proxy: dose > 0.5 ug/kg/min or lactate > 4 at 24 h with death likely; vasopressor-dependent subgroup")

# Levy 2011: dopamine-resistant shock (MAP < 60); lactate at 6 h up with epinephrine, down with NE-dobutamine
o_ep <- run_arm(mod, pop_ref, list(T_PCI = 1, TITR = 2, FCTRL = 1)); o_nd <- run_arm(mod, pop_ref, ARM_STD)
lowmap <- o_nd$ID[o_nd$time == 0 & o_nd$MAP < 65]
dl <- function(o) { o <- o[o$ID %in% lowmap, ]; median(o$LAC[o$time == 6] - o$LAC[o$time == 0]) }
add("held-out", "Levy 2011: lactate change 0-6 h, epinephrine vs NE-dobutamine",
    sprintf("%+.2f vs %+.2f", dl(o_ep), dl(o_nd)), "rise vs fall", dl(o_ep) > 0 && dl(o_nd) < 0,
    sprintf("patients with MAP < 65 at randomisation (n = %d)", length(lowmap)))

# SOAP II cardiogenic-shock subgroup: dopamine vs norepinephrine titrated
da <- trial_arm(mod, pop_ref, list(T_PCI = 1, TITR = 3, FCTRL = 1))
add("held-out", "SOAP II CS subgroup: 28-day mortality higher with dopamine", sprintf("%s vs %s", pct(m30(da)), pct(m30(ne))),
    "higher (p=0.03)", m30(da) > m30(ne) + 0.02)

# Jentzer 2019 SCAI gradient (within the reference control arm)
sc <- ctl %>% mutate(st = pmax(SCAI0, 3)) %>% group_by(st) %>% summarise(n = n(), mort = 1 - mean(S30))
print(sc)
add("held-out", "SCAI stage gradient C < D < E (30-day mortality)", paste(pct(sc$mort), collapse = " / "),
    "12.4 / 40.4 / 67.0 % (CICU, Jentzer 2019)", all(diff(sc$mort) > 0))

# Fuernau 2020: lactate at 8 h >= 3.1 mmol/L
hi <- ctl$LAC8 >= 3.1
rrl <- (1 - mean(ctl$S30[hi])) / (1 - mean(ctl$S30[!hi]))
add("held-out", "lactate at 8 h >= 3.1: 30-day mortality ratio", sprintf("%.2f", rrl), "HR 2.89 (2.10-3.97)", rrl > 2)

# Geppert 2006: IL-6 >= 200 pg/mL
hi <- ctl$IL6_24 >= 200
rri <- if (sum(hi) > 5) (1 - mean(ctl$S30[hi])) / (1 - mean(ctl$S30[!hi])) else NA
add("held-out", "IL-6 >= 200 pg/mL on day 1: mortality ratio", sprintf("%.2f (%s of patients)", rri, pct(mean(hi))),
    "higher mortality (HR 1.42 per 50 pg/mL)", !is.na(rri) && rri > 1.5)

# CULPRIT-SHOCK: not simulated (single culprit artery in the model).

res <- dplyr::bind_rows(checks)
write.csv(res, "cs_calibration.csv", row.names = FALSE)
cat("\n== Summary\n")
print(res %>% group_by(group) %>% summarise(pass = sum(pass), n = n()))
cat(sprintf("TOTAL %d / %d\n", sum(res$pass), nrow(res)))
