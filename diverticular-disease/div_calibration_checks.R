## =============================================================================
##  div_calibration_checks.R — v2.0 calibration & structural checks
##  Run:  Rscript div_calibration_checks.R          (~1-2 min)
##  Every number in div_validation_report.md §2 comes from this script.
## =============================================================================
suppressPackageStartupMessages({ library(mrgsolve); library(dplyr) })
source("div_mrgsolve_model.R")
mod <- div_model()

checks <- list()
chk <- function(area, name, obs, model, lo, hi, src, fitted = FALSE) {
  ok <- !is.na(model) && model >= lo && model <= hi
  checks[[length(checks) + 1]] <<- data.frame(
    verdict = if (ok) "PASS" else "MISS", area = area, check = name, observed = obs,
    model = signif(model, 3), band = paste0("[", lo, ", ", hi, "]"),
    fitted = if (fitted) "fit" else "", source = src, stringsAsFactors = FALSE)
}

## ---------------------------------------------------------------- A. numerics
nstate <- length(init(mod))
chk("Numerics", "ODE states", ">=15", nstate, 15, 99, "library standard")
frozen <- param(mod, kCX = 0, kD = 0)
d0 <- as.data.frame(mrgsim(frozen, end = 365, delta = 365))
lum <- c("STOOL","PRES","COMM","SCFA","PATH","BARR","CHR","VH","IL6","CRP")
drift <- max(abs(unlist(d0[2, lum]) / unlist(d0[1, lum]) - 1))
chk("Numerics", "Drug-free luminal steady state: max rel. drift / year", "0", drift, 0, 1e-6, "structural")
allsc <- bind_rows(lapply(div_scenarios, function(s) run_scenario(s, years = 1)))
st <- c(names(init(mod)))
neg <- min(as.matrix(allsc[, intersect(st, names(allsc))]))
chk("Numerics", "Most negative state over 12 scenarios", ">= -1e-6", neg, -1e-6, Inf, "structural")

## ------------------------------------------- B. diverticulosis (Peery 2016)
prev <- function(age, fiber = 15, thr = 1) {
  vp <- make_vp(2000, age = age, fiber = fiber)
  m <- param(mod, AGE0 = age, FIBER = fiber)
  d <- as.data.frame(mrgsim_i(m, idata = vp, end = 0, delta = 1))
  mean(d$DIV >= thr)
}
for (a in list(c(45, .35, .08, "<=50 y"), c(55.5, .40, .15, "51-60 y"), c(67, .58, .30, ">60 y"))) {
  age <- as.numeric(a[1])
  chk("Diverticulosis", paste("Prevalence >=1 diverticulum,", a[4]), paste0(100*as.numeric(a[2]), "%"),
      prev(age), as.numeric(a[2]) - .08, as.numeric(a[2]) + .08, "Peery 2016 PMID 26872402", TRUE)
  chk("Diverticulosis", paste("Prevalence >10 diverticula,", a[4]), paste0(100*as.numeric(a[3]), "%"),
      prev(age, thr = 10.5), as.numeric(a[3]) - .08, as.numeric(a[3]) + .08, "Peery 2016 PMID 26872402", TRUE)
}
pr_fib <- prev(55, fiber = 28) / prev(55, fiber = 12)
chk("Diverticulosis", "Prevalence ratio, high vs low fibre (28 vs 12 g/d)", "1.30 (not protective)",
    pr_fib, 0.85, 1.35, "Peery 2012 PMID 22062360")

## ----------------------------------- C. first diverticulitis (diverticulosis)
cohort <- function(age = 64, fiber = 15, nsaid = 0, years = 11, n = 600, events = NULL, prm = list()) {
  vp <- make_vp(n, age = age, fiber = fiber, nsaid = nsaid)
  d <- sim_vp(vp, end = years * 365, delta = 365 / 4, events = events, param = c(list(AGE0 = age, FIBER = fiber, NSAID = nsaid), prm))
  d
}
dv <- cohort()
base <- dv[dv$time == 0, ]; keep <- base$ID[base$DIV >= 1]
dvk <- dv[dv$ID %in% keep, ]
chk("First diverticulitis", "Incidence in diverticulosis (/1000 py)", "6", incidence_py(dvk, 0, 11*365),
    4, 8, "Shahedi 2013 PMID 23856358", TRUE)
chk("First diverticulitis", "11-y cumulative incidence in diverticulosis", "4.3%", p_event(dvk, 0, 11*365),
    0.03, 0.06, "Shahedi 2013 PMID 23856358")
# whole population, age 50-70 (EPIC-Oxford meat eaters: 4.4 % admission/death)
pop <- cohort(age = 50, years = 20, n = 600)
chk("First diverticulitis", "Cumulative risk age 50->70, whole population", "4.4% (hospitalised)",
    p_event(pop, 0, 20*365), 0.02, 0.08, "Crowe 2011 PMID 21771850")
# fibre and NSAID hazard ratios (rate ratio over 11.6 y, whole population)
hr <- function(a, b, t = 11.6*365) incidence_py(a, 0, t) / incidence_py(b, 0, t)
lowf <- cohort(age = 55, fiber = 12, years = 11.6); highf <- cohort(age = 55, fiber = 27, years = 11.6)
chk("First diverticulitis", "HR highest vs lowest fibre fifth (>=26 vs <14 g/d)", "0.59 (0.46-0.78)",
    hr(highf, lowf), 0.46, 0.78, "Crowe 2011 PMID 21771850")
nsa <- cohort(age = 55, nsaid = 1, years = 11.6); non <- cohort(age = 55, years = 11.6)
chk("First diverticulitis", "HR regular NSAID use", "1.72 (1.40-2.11)", hr(nsa, non), 1.40, 2.11,
    "Strate 2011 PMID 21320500", TRUE)

## ------------------------------------------- D. acute episode (inoculum VP)
TP <- 2   # presentation, days after micro-perforation
ep1 <- function(inoc, abx, m) {
  ev <- episode(inoc); if (abx) ev <- rbind(ev, cipro_metro(start = TP))
  d <- as.data.frame(mrgsim_d(m, as_events(ev), end = 60, delta = 0.05, obsonly = TRUE))
  ip <- which.min(abs(d$time - TP)); ipk <- which.max(d$PAIN)
  rec <- d$time[d$time > max(TP, d$time[ipk]) & d$PAIN < 2][1] - TP
  c(CRPp = d$CRP[ip], ABSp = d$ABSC[ip], ABSmax = max(d$ABSC), NEUmax = max(d$NEU),
    rec = ifelse(is.na(rec), 99, rec))
}
INOC_MED <- 0.85; INOC_OM <- 0.75
zq <- seq(-3, 3, length.out = 81); g <- INOC_MED * exp(INOC_OM * zq); w <- dnorm(zq); w <- w / sum(w)
O <- t(sapply(g, ep1, abx = FALSE, m = mod)); A <- t(sapply(g, ep1, abx = TRUE, m = mod))
wmed <- function(x, ww) { o <- order(x); x[o][which(cumsum(ww[o]) / sum(ww[o]) >= 0.5)[1]] }
clin <- O[, "NEUmax"] >= 2; comp <- O[, "ABSmax"] > 1; presU <- clin & O[, "ABSp"] < 1
chk("Acute episode", "Complicated fraction of all episodes", "12%", sum(w[clin & comp]) / sum(w[clin]),
    0.08, 0.18, "Bharucha 2015 PMID 26416187", TRUE)
chk("Acute episode", "Index CRP, uncomplicated (median, mg/L)", "80", wmed(O[clin & !comp, "CRPp"], w[clin & !comp]),
    60, 100, "Kechagias 2018 PMID 30323607", TRUE)
chk("Acute episode", "Index CRP, complicated (median, mg/L)", "236", wmed(O[clin & comp, "CRPp"], w[clin & comp]),
    173, 300, "Kechagias 2018 PMID 30323607", TRUE)
pO <- sum(w[presU & O[, "ABSmax"] > 1]) / sum(w[presU]); pA <- sum(w[presU & A[, "ABSmax"] > 1]) / sum(w[presU])
chk("Acute episode", "Progression to abscess/perforation, observation", "1.9%", pO, 0.005, 0.05, "Chabok 2012 (AVOD) PMID 22290281")
chk("Acute episode", "Progression, antibiotics", "1.0%", pA, 0, 0.015, "Chabok 2012 (AVOD) PMID 22290281")
rO <- wmed(O[presU, "rec"], w[presU]); rA <- wmed(A[presU, "rec"], w[presU])
chk("Acute episode", "Median time to recovery, observation (d)", "14", rO, 10, 18, "Daniels 2017 (DIABOLO) PMID 27686365", TRUE)
chk("Acute episode", "Median time to recovery, antibiotics (d)", "12", rA, 8, 16, "Daniels 2017 (DIABOLO) PMID 27686365")
chk("Acute episode", "Recovery gain from antibiotics (d)", "2 (HR 0.91, NS)", rO - rA, 0, 4, "Daniels 2017 (DIABOLO) PMID 27686365")

## ------------------------------- E. recurrence after a first episode
## Post-episode cohort: everyone has an index episode (median inoculum) at t = 0;
## frailty is size-biased by each patient's pre-episode hazard (who gets a first episode).
post_cohort <- function(years = 10, prm = list(), events = NULL, age = 60, scar0 = 0, n = 600) {
  vp <- make_vp(n, age = age)
  ev <- rbind(episode(INOC_MED), events)
  d <- sim_vp(vp, end = years * 365, delta = 365 / 12, events = ev,
              param = c(list(AGE0 = age, SCAR0 = scar0), prm))
  # selection weight = hazard at t = 0 (before the episode)
  m0 <- param(mod, c(list(AGE0 = age, SCAR0 = scar0), prm))
  b <- as.data.frame(mrgsim_i(m0, idata = vp, end = 1, delta = 1))
  b <- b[b$time == 1, ]
  wt <- b$CUMH - 0   # hazard over the first day ∝ hazard
  list(d = d, w = wt)
}
pc <- post_cohort(10)
rec_at <- function(pc, y) p_event(pc$d, 60, y * 365, pc$w)
chk("Recurrence", "Recurrence at 1 y", "16% (AVOD); 19% fibre arm (Lanas)", rec_at(pc, 1), 0.10, 0.22, "Chabok 2012 PMID 22290281; Lanas 2013 PMID 23092785", TRUE)
chk("Recurrence", "Recurrence at 2 y", "15% (DIABOLO) - 35% (PREVENT placebo)", rec_at(pc, 2), 0.14, 0.36, "van Dijk 2018 PMID 29700480; Raskin 2014 PMID 25038431")
chk("Recurrence", "Recurrence at 5 y", "36%", rec_at(pc, 5), 0.20, 0.40, "Hall 2011 PMID 21304297")
chk("Recurrence", "Recurrence at 10 y", "22%", rec_at(pc, 10), 0.20, 0.45, "Bharucha 2015 PMID 26416187")
# after a second episode: SCAR from the first (~1 y earlier) + a new episode; weight = hazard^2
pc2 <- post_cohort(10, scar0 = 0.6); pc2$w <- pc2$w * pc$w
chk("Recurrence", "Recurrence at 10 y after a 2nd episode", "55%", rec_at(pc2, 10), 0.40, 0.70, "Bharucha 2015 PMID 26416187")

## ------------------------------------------------------- F. treatments
mes2y <- mesalamine_daily(g_day = 2.4, days = 730, start = 60)
pcM <- post_cohort(2, events = mes2y); pcP <- post_cohort(2)
rr_mes <- p_event(pcM$d, 60, 730, pcM$w) / p_event(pcP$d, 60, 730, pcP$w)
chk("Treatment", "Mesalamine 2.4 g/d: 2-y recurrence RR vs placebo", "~1 (no benefit)", rr_mes, 0.85, 1.10,
    "Raskin 2014 PMID 25038431; Kruis 2017 PMID 28543263; Carter 2017 PMID 28973845")
rx <- rifaximin_cyclic(dose = 400, per_day = 2, days_on = 7, months = 13, start = 60)
pcR <- post_cohort(1.2, events = rx, prm = list(FIBER = 22)); pcF <- post_cohort(1.2, prm = list(FIBER = 22))
r1 <- p_event(pcR$d, 60, 425, pcR$w); f1 <- p_event(pcF$d, 60, 425, pcF$w)
chk("Treatment", "Rifaximin + fibre vs fibre: 1-y recurrence RR", "0.54 (10.4 vs 19.3%)", r1 / f1, 0.45, 0.85,
    "Lanas 2013 PMID 23092785", TRUE)
chk("Treatment", "Fibre-alone arm: 1-y recurrence", "19.3%", f1, 0.10, 0.25, "Lanas 2013 PMID 23092785")

## SUDD symptoms: observed score = model SYM + within-patient noise (SD SIG);
## enrol if observed >= 3, "symptom-free / mild" if observed < 3 at 12 months.
SIG <- 0.8
sudd <- function(events = NULL, fiber = 17, n = 1500) {
  vp <- make_vp(n, age = 65); vp$FIBER <- fiber
  d <- sim_vp(vp, end = 365, delta = 5, events = events, param = list(AGE0 = 65))
  b <- d[d$time == 0, ]
  e <- d[d$time >= 335, ] %>% group_by(ID) %>% summarise(SYM = mean(SYM)) %>% arrange(ID)  # month-12 status
  pen <- 1 - pnorm((3 - b$SYM) / SIG)          # P(enrolled)
  sum(pen * pnorm((3 - e$SYM) / SIG)) / sum(pen)
}
s_f <- sudd(); s_rx <- sudd(rifaximin_cyclic(dose = 400, per_day = 2, days_on = 7, months = 12))
chk("Treatment", "SUDD: symptom-free/mild at 12 mo, fibre + placebo", "39.5%", s_f, 0.30, 0.50, "Papi 1995 PMID 7766741", TRUE)
chk("Treatment", "SUDD: symptom-free/mild at 12 mo, fibre + rifaximin", "68.9%", s_rx, 0.55, 0.80, "Papi 1995 PMID 7766741")
chk("Treatment", "SUDD: rifaximin risk difference", "29.0% (24.5-33.6)", s_rx - s_f, 0.20, 0.38, "Bianchi 2011 PMID 21366632")
s_m <- sudd(mesalamine_daily(g_day = 1.6, days = 365, days_on = 10))
chk("Treatment", "SUDD: cyclic mesalamine 1.6 g/d 10 d/mo, risk difference", "32% fewer symptomatic recurrences (13.7 vs 46%)",
    s_m - s_f, 0.05, 0.35, "Tursi 2013 PMID 23957734")
## prevalence of symptoms among people with diverticulosis
vp <- make_vp(2000, age = 65); bb <- as.data.frame(mrgsim_i(param(mod, AGE0 = 65), idata = vp, end = 0, delta = 1))
bb <- bb[bb$DIV >= 1, ]
chk("Treatment", "Symptomatic (SUDD) fraction of diverticulosis", "20-25%", mean(1 - pnorm((3 - bb$SYM) / SIG)),
    0.15, 0.30, "Bianchi 2011 PMID 21366632")

## ------------------------------------------------------------- G. PK
pk <- function(ev, end = 4, delta = 1/96) as.data.frame(mrgsim_d(mod, as_events(ev), end = end, delta = delta, obsonly = TRUE))
c1 <- pk(data.frame(time = 0, amt = 500, cmt = "CIPD", evid = 1), end = 1)
chk("PK", "Ciprofloxacin 500 mg: Cmax (mg/L)", "~2.4", max(c1$CIPC), 1.5, 3.0, "Lettieri 1992 PMID 1510426")
m1 <- pk(cipro_metro(start = 0, days = 3), end = 3)
chk("PK", "Metronidazole 500 mg TID: steady-state Cmax (mg/L)", "~12-20", max(m1$METC[m1$time > 2]), 10, 25, "Lau 1992 PMID 1478003")
r1 <- pk(data.frame(time = c(0, 1, 2), amt = 800, cmt = "RIFG", evid = 1), end = 3, delta = 1/24)
chk("PK", "Rifaximin 800 mg/d x 3 d: stool conc. next day (ug/g)", "7961", r1$CRXstool[which.min(abs(r1$time - 3))],
    4000, 12000, "Jiang 2000 PMID 10898704", TRUE)
mm <- pk(mesalamine_daily(1.6, days = 14), end = 14, delta = 1/24)
chk("PK", "Mesalamine 1.6 g/d: mucosal 5-ASA, steady state (ng/mg)", "1-60 (rectal 1.3 oral; 56 after enema)",
    mean(mm$MESM[mm$time > 10]), 1, 60, "Frieri 2000 PMID 10940280; Pimpo 2010 PMID 21122491")

res <- bind_rows(checks)
options(width = 250)
print(res[, c("verdict","area","check","observed","model","band","fitted")], row.names = FALSE, right = FALSE)
cat(sprintf("\n%d/%d checks in band (%d of them fitted, %d independent)\n",
            sum(res$verdict == "PASS"), nrow(res), sum(res$fitted == "fit"),
            sum(res$fitted != "fit")))
write.csv(res, "div_calibration_results.csv", row.names = FALSE)
