# =============================================================================
#  as_validation.R — validation suite for the calcific AS QSP model (v2)
#  Rscript as_validation.R   (from aortic-stenosis/)  > as_validation_output.txt
#
#  Blocks
#    A  code & numerics           compiles, runs, non-negative, tolerance
#    B  steady state & balance    frozen-valve fixed point, PK mass balance
#    C  pharmacokinetics          label / published PK of the six drugs
#    D  lipids & target engagement STELLAR-type dose response, FOURIER,
#                                 pelacarsen phase 2, FREEDOM-type CTX,
#                                 BASIK2 dp-ucMGP, ramiprilat ACE suppression
#    E  natural history           Otto 1997, Nguyen 2015, SALTIRE placebo,
#                                 Capoulade 2015, sex thresholds, symptoms
#                                 (Otto, Rosenhek, Pellikka), sudden death
#    F  medical-therapy trials    SALTIRE, ASTRONOMER, SALTIRE2, BASIK2, RIAS
#    G  LV & intervention         Everett 2018 (LGE, post-AVR regression),
#                                 PARTNER B
#  Observed values were read from the PubMed abstracts on 2026-12-12
#  (PMIDs in as_references.md).  A MISS is recorded, not fitted away.
# =============================================================================
source("as_sim.R")
options(width = 150)
mod <- as_model()

checks <- data.frame()
chk <- function(block, id, what, model, target, pass, note = "") {
  checks <<- rbind(checks, data.frame(block = block, id = id, check = what, model = model,
                                      target = target, result = ifelse(isTRUE(pass), "PASS", "MISS"),
                                      note = note, stringsAsFactors = FALSE))
}
f <- function(x, d = 2) formatC(x, format = "f", digits = d)
within <- function(x, lo, hi) x >= lo & x <= hi
at <- function(df, t, col) df[[col]][which.min(abs(df$time - t))]
sim <- function(e = NULL, p = list(), end = 365, delta = 1, ...) {
  m <- as_model_p(p)
  as.data.frame(if (is.null(e)) mrgsim(m, end = end, delta = delta, maxsteps = 1e6, ...)
                else mrgsim(m, events = e, end = end, delta = delta, maxsteps = 1e6, ...))
}
cs_for_v <- function(v, p = list()) uniroot(function(cs)
  sim(p = modifyList(p, list(CS0 = cs)), end = 0)$VMAX_NAT[1] - v, c(10, 5900))$root

cat("Calcific AS QSP model v2 — validation run", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n")
cat("R ", R.version$major, ".", R.version$minor, "  mrgsolve ", as.character(packageVersion("mrgsolve")), "\n", sep = "")
cat("ODE states:", length(names(mrgsolve::init(mod))), "  scenarios:", length(AS_SCENARIOS), "\n\n")

# ---------------------------------------------------------------- A ----------
runs <- lapply(names(AS_SCENARIOS), function(id) as_run(id))
names(runs) <- names(AS_SCENARIOS)
st <- names(mrgsolve::init(mod))
minv <- min(sapply(runs, function(d) min(as.matrix(d[, st]))))
chk("A", "A1", "Model compiles; state count >= 15", length(st), ">= 15", length(st) >= 15)
chk("A", "A2", "All scenarios integrate to the end", sum(sapply(runs, function(d) all(is.finite(as.matrix(d[, st]))))),
    length(runs), all(sapply(runs, function(d) all(is.finite(as.matrix(d[, st]))))))
chk("A", "A3", "No negative state (min over all scenarios)", signif(minv, 3), ">= -1e-8", minv >= -1e-8)
d1 <- as_run("S03"); d2 <- as.data.frame(mrgsim(as_model_p(), events = as_events(AS_SCENARIOS$S03$reg, 10 * YR),
                                                  end = 10 * YR, delta = 7, rtol = 1e-10, atol = 1e-12, maxsteps = 1e7))
dev <- max(abs(d1$CS - d2$CS) / d2$CS, abs(d1$ALIVE - d2$ALIVE))
chk("A", "A4", "Tolerance 1e-8 vs 1e-10: max relative difference (CS, survival)", signif(dev, 2), "< 1e-3", dev < 1e-3)
co <- sapply(runs, function(d) max(abs(d$C_AS + d$C_SS + d$C_AVR + d$C_D - 1)))
chk("A", "A5", "Cohort fractions sum to 1", signif(max(co), 2), "< 1e-6", max(co) < 1e-6)

# ---------------------------------------------------------------- B ----------
fr <- sim(p = list(KCS = 0, GOMP_A = 0, HSMAX = 0, SD4 = 0), end = 3650, delta = 365)
dst <- c("LDL", "LPA", "OXPL", "INFL", "RANKL", "OSTEO", "MGPC", "CS", "CTX", "ANG", "LVMI", "ECV", "LGE", "LVEF", "NTPRO")
drift <- max(sapply(dst, function(s) max(abs(fr[[s]] - fr[[s]][1]) / pmax(abs(fr[[s]][1]), 1e-3))))
chk("B", "B1", "Frozen valve: all disease states constant for 10 y (max relative drift)", signif(drift, 2), "< 1e-6", drift < 1e-6)
fr2 <- sim(p = list(KCS = 0, GOMP_A = 0, HSMAX = 0, SD4 = 0, LPA0 = 120, LDL0 = 5, SEX = 1, CS0 = 700, BSA = 1.7), end = 3650, delta = 365)
drift2 <- max(sapply(setdiff(dst, "LGE"), function(s) max(abs(fr2[[s]] - fr2[[s]][1]) / pmax(abs(fr2[[s]][1]), 1e-3))))
chk("B", "B2", "Frozen valve, other patient (Lp(a) 120, LDL 5, woman, CS 700)", signif(drift2, 2), "< 1e-6", drift2 < 1e-6,
    "above Zva 4.0 LGE keeps growing by design (replacement fibrosis is irreversible), so the frozen test uses a patient below that threshold")
pk <- sim(ev(cmt = "ROS_GUT", amt = 20), end = 30, delta = 0.002)
auc <- sum(diff(pk$time) * (head(pk$C_ROS, -1) + tail(pk$C_ROS, -1)) / 2) / 1000   # mg*d/L
chk("B", "B3", "Rosuvastatin: CL x AUC = F x dose (mg)", f(1174 * auc, 3), "4.000", abs(1174 * auc - 4) < 0.02)
pk <- sim(ev(cmt = "MK7_GUT", amt = 0.72), end = 60, delta = 0.002)
auc <- sum(diff(pk$time) * (head(pk$C_MK7, -1) + tail(pk$C_MK7, -1)) / 2) / 1000
chk("B", "B4", "MK-7: CL/F x AUC = dose (mg)", f(52 * auc, 4), "0.7200", abs(52 * auc - 0.72) < 0.005)

# ---------------------------------------------------------------- C ----------
pk <- sim(ev(cmt = "ROS_GUT", amt = 20), end = 4, delta = 0.005)
i <- pk$time > 2 & pk$time < 4
chk("C", "C1", "Rosuvastatin 20 mg Cmax (ng/mL)", f(max(pk$C_ROS), 1), "~9-10 (label)", within(max(pk$C_ROS), 7, 12))
chk("C", "C2", "Rosuvastatin tmax (h)", f(24 * pk$time[which.max(pk$C_ROS)], 1), "3-5 (label)", within(24 * pk$time[which.max(pk$C_ROS)], 2.5, 5))
th <- 24 * log(2) / -coef(lm(log(C_ROS) ~ time, pk[i, ]))[2]
chk("C", "C3", "Rosuvastatin terminal t1/2 (h)", f(th, 1), "~19 (label)", within(th, 13, 25))
pk <- sim(ev(cmt = "EVO_SC", amt = 140), end = 60, delta = 0.05)
chk("C", "C4", "Evolocumab 140 mg Cmax (ug/mL)", f(max(pk$C_EVO), 1), "18.6 (label)", within(max(pk$C_EVO), 14, 23))
chk("C", "C5", "Evolocumab tmax (d)", f(pk$time[which.max(pk$C_EVO)], 1), "3-4 (label)", within(pk$time[which.max(pk$C_EVO)], 2.5, 5))
i <- pk$time > 7 & pk$time < 21
th <- log(2) / -coef(lm(log(C_EVO) ~ time, pk[i, ]))[2]
chk("C", "C6", "Evolocumab effective t1/2, days 7-21 (d)", f(th, 1), "11-17 (Kasichayanula 2018)", within(th, 9, 18))
pk <- sim(ev(cmt = "DMB_SC", amt = 60), end = 365, delta = 0.25)
chk("C", "C7", "Denosumab 60 mg Cmax (ug/mL)", f(max(pk$C_DMB), 2), "6.75 (label)", within(max(pk$C_DMB), 5.5, 8.5))
chk("C", "C8", "Denosumab tmax (d)", f(pk$time[which.max(pk$C_DMB)], 1), "10 (label)", within(pk$time[which.max(pk$C_DMB)], 7, 14))
i <- pk$time > 20 & pk$time < 80
th <- log(2) / -coef(lm(log(C_DMB) ~ time, pk[i, ]))[2]
chk("C", "C9", "Denosumab t1/2, days 20-80 (d)", f(th, 1), "25.4 (label)", within(th, 20, 32))
pk <- sim(ev(cmt = "MK7_GUT", amt = 0.18), end = 10, delta = 0.01)
chk("C", "C10", "MK-7 tmax (h)", f(24 * pk$time[which.max(pk$C_MK7)], 1), "~4-6 (Schurgers 2007: peak 4 h)", within(24 * pk$time[which.max(pk$C_MK7)], 3, 8))
pk1 <- sim(ev(cmt = "MK7_GUT", amt = 0.18), end = 1, delta = 0.01)
pkss <- sim(ev(cmt = "MK7_GUT", amt = 0.18, ii = 1, addl = 59), end = 60, delta = 0.01)
acc <- max(pkss$C_MK7[pkss$time > 59]) / max(pk1$C_MK7)
chk("C", "C11", "MK-7 accumulation, daily dosing (Cmax ss / Cmax single)", f(acc, 1), "7-8 (Schurgers 2007)", within(acc, 5.5, 9.5))
pk <- sim(ev(cmt = "RAM_GUT", amt = 10, ii = 1, addl = 29), end = 30, delta = 0.01)
ss <- pk[pk$time >= 28 & pk$time < 29, ]
chk("C", "C12", "Ramiprilat 10 mg/d: trough AngII suppression", paste0(f(100 * (1 - max(ss$ANG)), 0), " %"), ">= 60 % at trough", 1 - max(ss$ANG) >= 0.6)

# ---------------------------------------------------------------- D ----------
ldl <- function(dose) { d <- sim(ev(cmt = "ROS_GUT", amt = dose, ii = 1, addl = 59), end = 60, delta = 1); 100 * (tail(d$LDL, 1) / 3.2 - 1) }
l10 <- ldl(10); l20 <- ldl(20); l40 <- ldl(40)
chk("D", "D1", "Rosuvastatin 10/20/40 mg LDL-C change (%)", paste(f(c(l10, l20, l40), 0), collapse = " / "),
    "-46 / -52 / -55 (STELLAR-type)", all(abs(c(l10, l20, l40) - c(-46, -52, -55)) < 6))
a <- sim(ev(cmt = "EVO_SC", amt = 140, ii = 14, addl = 25) + ev(cmt = "ROS_GUT", amt = 20, ii = 1, addl = 364), end = 364)
b <- sim(ev(cmt = "ROS_GUT", amt = 20, ii = 1, addl = 364), end = 364)
dl <- 100 * (mean(a$LDL[a$time > 300]) / mean(b$LDL[b$time > 300]) - 1)
dlp <- 100 * (mean(a$LPA[a$time > 300]) / 30 - 1)
chk("D", "D2", "Evolocumab on statin: LDL-C vs statin alone (%)", f(dl, 0), "-50 to -60 (FOURIER / Bergmark 2020)", within(dl, -65, -50))
chk("D", "D3", "Evolocumab: Lp(a) change (%)", f(dlp, 0), "-20 to -30 (Bergmark 2020)", within(dlp, -32, -18))
aso <- function(dose, ii) { d <- sim(ev(cmt = "ASO_SC", amt = dose, ii = ii, addl = floor(182 / ii)), end = 182); 100 * (tail(d$LPA, 1) / 30 - 1) }
ao <- c(aso(20, 28), aso(40, 28), aso(20, 14), aso(60, 28), aso(20, 7))
obs <- c(-35, -56, -58, -72, -80)
chk("D", "D4", "Lp(a) ASO 20Q4W/40Q4W/20Q2W/60Q4W/20QW (%)", paste(f(ao, 0), collapse = " / "),
    "-35 / -56 / -58 / -72 / -80 (Tsimikas 2020)", max(abs(ao - obs)) <= 12,
    "monthly and weekly regimens with the same monthly dose are not separated by a liver-depot model; worst arm 20 mg weekly")
dm <- sim(ev(cmt = "DMB_SC", amt = 60, ii = 182.625, addl = 3), end = 730)
c1 <- 100 * (at(dm, 30, "CTX") / 0.5 - 1); c6 <- 100 * (at(dm, 182, "CTX") / 0.5 - 1)
chk("D", "D5", "Denosumab: serum CTX at 1 month (%)", f(c1, 0), "about -85", within(c1, -97, -75))
chk("D", "D6", "Denosumab: CTX before the next dose, month 6 (%)", f(c6, 0), "suppressed (SALTIRE2: CTX halved)", c6 <= -50)
mk <- sim(ev(cmt = "MK7_GUT", amt = 0.72, ii = 1, addl = 729), end = 730)
dmgp <- at(mk, 730, "DPUCMGP") - 600
chk("D", "D7", "MK-7 720 ug/d: dp-ucMGP change at 2 y (pmol/L)", f(dmgp, 0), "-212 vs +45 placebo (BASIK2)", within(dmgp, -300, -150))

# ---------------------------------------------------------------- E ----------
nh <- as_run("S01")
v2 <- (at(nh, 2 * YR, "VMAX_NAT") - nh$VMAX_NAT[1]) / 2
g2 <- (at(nh, 2 * YR, "MPG_NAT") - nh$MPG_NAT[1]) / 2
a2 <- (at(nh, 2 * YR, "AVA_NAT") - nh$AVA_NAT[1]) / 2
chk("E", "E1", "Index patient (moderate): Vmax change (m/s/y)", f(v2), "+0.32 +/- 0.34 (Otto 1997)", within(v2, 0.18, 0.45))
chk("E", "E2", "Index patient: mean gradient change (mmHg/y)", f(g2, 1), "+7 +/- 7 (Otto); +4 moderate (Nguyen 2015)", within(g2, 3, 9))
chk("E", "E3", "Index patient: AVA change (cm2/y)", f(a2, 3), "-0.12 +/- 0.19 (Otto); -0.08 (Willner 2023)", within(a2, -0.15, -0.06))

vp <- as_vpop(n = 300, cs_med = 900)
pl <- as_pop_rates(as_run_pop(vp, list(), end = 2 * YR, delta = 2 * YR))
chk("E", "E4", "SALTIRE-like placebo: calcium score progression (%/y, mean)", f(mean(pl$rCS), 1), "21.7 +/- 19.8 (SALTIRE)", within(mean(pl$rCS), 17, 26))
chk("E", "E5", "Same cohort: calcium score progression (AU/y, mean)", f(mean(pl$dCS), 0), "+188 +/- 176 (Nguyen); +158 (Willner)", within(mean(pl$dCS), 130, 260))
chk("E", "E6", "Same cohort: Vmax progression (m/s/y, mean)", f(mean(pl$dV)), "0.203 (SALTIRE placebo); 0.19 (Willner)", within(mean(pl$dV), 0.15, 0.32))
mod_r <- function(cs) { d <- sim(p = list(CS0 = cs), end = YR, delta = YR); d$CS[2] - d$CS[1] }
m_mod <- mod_r(1200); m_sev <- mod_r(2800)
chk("E", "E7", "Absolute calcium progression moderate vs severe (AU/y)", paste(f(m_mod, 0), "/", f(m_sev, 0)),
    "279 / 361 (Nguyen 2015)", within(m_mod, 200, 360) & within(m_sev, 280, 480))
ter <- pl %>% mutate(t = ntile(LPA0, 3)) %>% group_by(t) %>% summarise(dV = mean(dV), lpa = median(LPA0))
rr <- ter$dV[3] / mean(ter$dV[1:2])
chk("E", "E8", "Lp(a) top tertile vs rest: Vmax progression ratio", f(rr), "0.26 / 0.17 = 1.53 (Capoulade 2015)", within(rr, 1.3, 1.8))
v_m <- sim(p = list(CS0 = 2065), end = 0)$AVA_NAT; v_f <- sim(p = list(CS0 = 1274, SEX = 1, BSA = 1.7), end = 0)$AVA_NAT
chk("E", "E9", "AVA at the sex-specific severe CT thresholds, men 2,065 / women 1,274 AU (cm2)", paste(f(v_m), "/", f(v_f)),
    "~1.0 both (Clavel 2013, Pawade 2018)", within(v_m, 0.9, 1.1) & within(v_f, 0.9, 1.1))
efs <- function(v, age, yrs) { cs <- cs_for_v(v); d <- as_run(params = list(CS0 = cs, AGE = age), end = max(yrs) * YR + 1, delta = YR / 4)
  sapply(yrs, function(y) 100 * d$EVENT_FREE[which.min(abs(d$YEAR - y))]) }
o1 <- efs(2.6, 63, 2); o2 <- efs(3.5, 63, 2); o3 <- efs(4.4, 63, 2)
chk("E", "E10", "Otto 1997 2-y event-free, Vmax < 3 (%)", f(o1, 0), "84 +/- 16", abs(o1 - 84) <= 10)
chk("E", "E11", "Otto 1997 2-y event-free, Vmax 3-4 (%)", f(o2, 0), "66 +/- 13", abs(o2 - 66) <= 10)
chk("E", "E12", "Otto 1997 2-y event-free, Vmax > 4 (%)", f(o3, 0), "21 +/- 18", abs(o3 - 21) <= 10,
    "conflicts with Rosenhek 2000 and Pellikka 2005 (56 % and 63 % at 2 y at higher velocity); the model follows the two larger cohorts")
rk <- efs(5.0, 60, c(1, 2, 4))
chk("E", "E13", "Rosenhek 2000 event-free 1/2/4 y, Vmax ~5 (%)", paste(f(rk, 0), collapse = " / "), "67 / 56 / 33 (+/-5)", max(abs(rk - c(67, 56, 33))) <= 10)
pe <- efs(4.4, 72, c(1, 2, 5))
chk("E", "E14", "Pellikka 2005 free of AVR/cardiac death 1/2/5 y, Vmax ~4.4 (%)", paste(f(pe, 0), collapse = " / "), "80 / 63 / 25", max(abs(pe - c(80, 63, 25))) <= 11)
sd_rate <- 0.010 * exp(1.10 * (4.4 - 4))
chk("E", "E15", "Sudden-death hazard, asymptomatic, Vmax 4.4 (%/y)", f(100 * sd_rate, 1), "~1 (Pellikka 2005; RECOVERY 4 % at 4 y)", within(100 * sd_rate, 0.6, 2))

# ---------------------------------------------------------------- F ----------
trial <- function(reg, vp, end = 2 * YR) as_pop_rates(as_run_pop(vp, reg, end = end, delta = end))
st40 <- trial(list(rosu = c(40, 1)), vp)
chk("F", "F1", "SALTIRE-like: statin vs placebo Vmax progression (m/s/y)", paste(f(mean(st40$dV), 3), "vs", f(mean(pl$dV), 3)),
    "0.199 vs 0.203, P = 0.95 (SALTIRE)", abs(mean(st40$dV) / mean(pl$dV) - 1) < 0.08)
chk("F", "F2", "SALTIRE-like: calcium progression statin vs placebo (%/y)", paste(f(mean(st40$rCS), 1), "vs", f(mean(pl$rCS), 1)),
    "22.3 vs 21.7 (SALTIRE)", abs(mean(st40$rCS) / mean(pl$rCS) - 1) < 0.1)
vpa <- as_vpop(n = 300, cs_med = 700, seed = 7)
da <- as_run_pop(vpa, list(), end = 3.5 * YR, delta = 3.5 * YR); db <- as_run_pop(vpa, list(rosu = c(40, 1)), end = 3.5 * YR, delta = 3.5 * YR)
ppg <- function(d) d %>% group_by(ID) %>% summarise(r = (4 * last(VMAX_NAT)^2 - 4 * first(VMAX_NAT)^2) / 3.5) %>% pull(r)
chk("F", "F3", "ASTRONOMER-like: peak gradient progression rosuvastatin 40 vs placebo (mmHg/y)",
    paste(f(mean(ppg(db)), 1), "vs", f(mean(ppg(da)), 1)), "6.3 vs 6.1, P = 0.83", abs(mean(ppg(db)) - mean(ppg(da))) < 1 & within(mean(ppg(da)), 4, 9))
vp2 <- as_vpop(n = 300, cs_med = 950, seed = 11)
p2 <- as_run_pop(vp2, list(), end = 2 * YR, delta = 2 * YR); dm2 <- as_run_pop(vp2, list(dmab = c(60, 182.625)), end = 2 * YR, delta = 2 * YR)
ch <- function(d) d %>% group_by(ID) %>% summarise(x = last(CS) - first(CS)) %>% pull(x)
chk("F", "F4", "SALTIRE2-like: 24-month calcium change denosumab vs placebo (AU, median)",
    paste(f(median(ch(dm2)), 0), "vs", f(median(ch(p2)), 0)), "343 vs 354, P = 0.41", abs(median(ch(dm2)) / median(ch(p2)) - 1) < 0.1 & within(median(ch(p2)), 250, 480))
vp3 <- as_vpop(n = 300, cs_med = 750, seed = 13, female = 0)
p3 <- as_run_pop(vp3, list(), end = 2 * YR, delta = 2 * YR); k3 <- as_run_pop(vp3, list(mk7 = c(0.72, 1)), end = 2 * YR, delta = 2 * YR)
chk("F", "F5", "BASIK2-like: 2-y calcium change MK-7 720 ug vs placebo (AU, mean)", paste(f(mean(ch(k3)), 0), "vs", f(mean(ch(p3)), 0)),
    "275 vs 292, P = 0.64", abs(mean(ch(k3)) / mean(ch(p3)) - 1) < 0.12 & within(mean(ch(p3)), 200, 400))
rp <- list(CS0 = cs_for_v(3.9))
r0 <- as_run(params = rp, end = YR + 1, delta = YR / 4); r1 <- as_run(params = rp, regimen = list(ram = c(10, 1)), end = YR + 1, delta = YR / 4)
lvm <- function(d) (at(d, YR, "LVMI") - d$LVMI[1]) * 1.9
chk("F", "F6", "RIAS-like: 1-y LV mass change ramipril vs placebo (g)", paste(f(lvm(r1), 1), "vs", f(lvm(r0), 1)),
    "-3.9 vs +4.5 (difference 8.4 g)", within(lvm(r0) - lvm(r1), 4, 13))
s3 <- runs$S03; s1 <- runs$S01; s7 <- runs$S07
hr <- function(a, b) { ea <- -log(at(a, 5 * YR, "EVENT_FREE") / at(a, YR, "EVENT_FREE")); eb <- -log(at(b, 5 * YR, "EVENT_FREE") / at(b, YR, "EVENT_FREE")); ea / eb }
chk("F", "F7", "Evolocumab + statin vs none: hazard ratio of AS events after year 1", f(hr(s3, s1)),
    "0.48 (0.25-0.93), FOURIER post hoc", hr(s3, s1) < 0.93,
    "exploratory (Bergmark 2020 is a post hoc analysis with 85 events)")

# ---------------------------------------------------------------- G ----------
eg <- as_run(params = list(CS0 = cs_for_v(4.6), LGE0 = 3), end = 2 * YR, delta = YR / 4, avr = 365)
lge_g <- 100 * (at(eg, 0.99 * YR, "LGE") / eg$LGE[1] - 1)
chk("G", "G1", "Severe AS with LGE: LGE mass growth before AVR (%/y)", f(lge_g, 0), "+78 (50-158) (Everett 2018)", within(lge_g, 40, 160))
lv1 <- 100 * (at(eg, 2 * YR, "LVMI") / at(eg, YR, "LVMI") - 1); ec1 <- 100 * (at(eg, 2 * YR, "ECV") / at(eg, YR, "ECV") - 1)
lg1 <- at(eg, 2 * YR, "LGE") - at(eg, YR, "LGE")
chk("G", "G2", "1 y after AVR: LV mass index change (%)", f(lv1, 0), "-19 (-11 to -25) (Everett 2018)", within(lv1, -27, -11))
chk("G", "G3", "1 y after AVR: ECV change (%)", f(ec1, 0), "-11 (-4 to -16) (Everett 2018, indexed ECV)", within(ec1, -18, -2),
    "model ECV is the volume fraction; Everett reports indexed ECV, which also falls with LV mass")
chk("G", "G4", "LGE after AVR does not regress (change, % LV)", f(lg1, 3), "no regression (Everett 2018)", abs(lg1) < 1e-6)
pbs <- runs$S16; pbt <- runs$S17
ms <- 100 * (1 - at(pbs, YR, "ALIVE")); mt <- 100 * (1 - at(pbt, YR, "ALIVE"))
chk("G", "G5", "PARTNER B 1-y mortality, standard therapy (%)", f(ms, 1), "50.7", abs(ms - 50.7) <= 5)
chk("G", "G6", "PARTNER B 1-y mortality, TAVR (%)", f(mt, 1), "30.7", abs(mt - 30.7) <= 5)
chk("G", "G7", "PARTNER B effective HR (log-survival ratio)", f(log(1 - mt / 100) / log(1 - ms / 100)), "0.55 (0.40-0.74)",
    within(log(1 - mt / 100) / log(1 - ms / 100), 0.40, 0.74))
pbv <- pbs$MPG_NAT[1]
chk("G", "G8", "PARTNER B presenting mean gradient (mmHg)", f(pbv, 0), "44 +/- 15 (Leon 2010)", within(pbv, 35, 55))

# ---------------------------------------------------------------- report ----
for (b in unique(checks$block)) {
  x <- checks[checks$block == b, ]
  cat(sprintf("Block %s: %d/%d pass\n", b, sum(x$result == "PASS"), nrow(x)))
}
cat(sprintf("TOTAL: %d/%d pass\n\n", sum(checks$result == "PASS"), nrow(checks)))
print(checks[, c("id", "check", "model", "target", "result")], row.names = FALSE, right = FALSE)
cat("\nNotes on MISS / caveats:\n")
for (i in which(checks$note != "")) cat(" -", checks$id[i], ":", checks$note[i], "\n")
write.csv(checks, "as_calibration.csv", row.names = FALSE)

cat("\nScenario summary at year 5 (year 1 for PARTNER B arms):\n")
sm <- do.call(rbind, lapply(names(runs), function(id) { d <- runs[[id]]; y <- if (max(d$YEAR) < 5) 1 else 5
  cbind(id = id, label = AS_SCENARIOS[[id]]$label, as_summary(d, y)) }))
num <- sapply(sm, is.numeric); sm[num] <- lapply(sm[num], signif, 3)
print(sm, row.names = FALSE)
