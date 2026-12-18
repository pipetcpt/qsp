# =============================================================================
# Dyslipidemia QSP v2.0 — validation / calibration suite
#
#   Rscript dyslip_validation_checks.R      (from the dyslipidemia/ folder)
#
# Writes dyslip_calibration_results.csv and exits 1 if any check fails.
# Each check is labelled:
#   structural  - property of the equations (steady state, mass balance, ...)
#   fit         - the target was used to estimate a parameter (shows the fit)
#   independent - the target was NOT used in fitting (true out-of-sample test)
# Targets are quoted from the PubMed abstracts listed in dyslip_references.md.
# =============================================================================

suppressPackageStartupMessages(library(mrgsolve))
source("dyslip_mrgsolve_model.R")
mod <- dyslip_model()

RES <- list()
chk <- function(id, kind, what, value, target, lo, hi, source) {
  pass <- is.finite(value) && value >= lo && value <= hi
  RES[[length(RES) + 1]] <<- data.frame(id = id, kind = kind, check = what,
    model = signif(value, 4), target = target, accept = sprintf("[%g, %g]", lo, hi),
    pass = pass, source = source)
  cat(sprintf("%-4s %-11s %-62s %10.3f  target %-10s %s\n", id, kind, what, value,
              target, if (pass) "PASS" else "FAIL"))
}

pct <- function(a, b) 100 * (a / b - 1)
D <- 84
ldl_end <- function(sc, days = D, pheno = list(), extra = list(), col = "LDL") {
  o <- run_scenario(mod, sc, days, pheno = pheno, extra = extra)
  tail_mean(o, col, days)
}
L0 <- 160

# ---------------------------------------------------------------- structural
o <- mrgsim(mod, end = 3650, delta = 1, output = "df")
st <- c("CH", "HMGCR", "LDLR", "PCSK9M", "PCSK9", "VLDL", "IDL", "LDL", "HDL", "LPA")
drift <- max(sapply(st, function(s) abs(o[[s]][nrow(o)] / o[[s]][1] - 1)))
chk("S1", "structural", "Untreated 10-y max relative drift of 10 PD states", drift, "0", 0, 1e-6, "steady-state algebra in $MAIN")
b <- o[1, ]
# whole body: hepatic synthesis + peripheral synthesis + diet = faecal neutral sterols + bile acids
p <- as.list(param(mod))
per_eff <- with(p, ((F_CETP * FCR_LDL * LDL0 / HDL0) + J_SRBI0 / HDL0) * HDL0 * VPL)  # efflux to HDL, mg/d
per_syn <- per_eff - with(p, (1 - F_REC) * FCR_LDL * LDL0 * VPL)                     # minus NR-LDL uptake
bal <- (b$JSYNc + per_syn + b$DIETc) - (b$FECAL + b$JBAc)
chk("S2", "structural", "Whole-body sterol balance at baseline (mg/d)", bal, "0", -1e-6, 1e-6, "sterol balance")
chk("S3", "structural", "Biliary cholesterol secretion at baseline (mg/d)", b$JBILc, "800-1700", 800, 1700, "Grundy & Ahrens 1969")
chk("S4", "structural", "Whole-body synthesis at baseline (mg/d)", b$JSYNc + per_syn, "700-1300", 700, 1300, "Grundy & Ahrens 1969")
neg <- 0
for (nm in names(SCENARIOS)) for (ph in PHENOTYPES) {
  oo <- run_scenario(mod, SCENARIOS[[nm]], 365, pheno = ph, delta = 7)
  neg <- neg + sum(oo[, c(st, "CPLX")] < -1e-8)
}
chk("S5", "structural", "Negative PD values across 12 scenarios x 6 phenotypes", neg, "0", 0, 0, "-")
fh <- dyslip_init(mod, PHENOTYPES[["Heterozygous FH (LDLR 50 %)"]])
of <- mrgsim(fh, end = 365, delta = 365, output = "df")
chk("S6", "structural", "dyslip_init(): FH equilibrium drift over 1 y", abs(of$LDL[2] / of$LDL[1] - 1), "0", 0, 1e-4, "-")
chk("S7", "independent", "HeFH untreated LDL-C / reference", of$LDL[1] / L0, "2.42 (Langer)", 1.7, 2.6, "Langer 1972: 254 vs 105 mg/dL")
fcr <- function(x) with(p, F_REC * FCR_LDL * x$LDLR + (1 - F_REC) * FCR_LDL)
chk("S8", "independent", "HeFH LDL FCR / reference FCR", fcr(of[1, ]) / fcr(b), "0.51 (Langer)", 0.40, 0.70, "Langer 1972: 0.237 vs 0.462 /d")

# ---------------------------------------------------------------- statins
stellar <- list(c("atorvastatin", 10, -37), c("atorvastatin", 20, -43), c("atorvastatin", 40, -48),
                c("atorvastatin", 80, -51), c("rosuvastatin", 10, -46), c("rosuvastatin", 20, -52),
                c("rosuvastatin", 40, -55))
i <- 0
for (s in stellar) {
  i <- i + 1
  v <- pct(ldl_end(list(c(s[1], s[2]))), L0)
  chk(paste0("C", i), "fit", sprintf("STELLAR %s %s mg LDL-C %%", s[1], s[2]), v, s[3],
      as.numeric(s[3]) - 3, as.numeric(s[3]) + 3, "Jones 2003 (STELLAR) tables")
}
oa <- run_scenario(mod, list(c("atorvastatin", 40)), D)
chk("C8", "fit", "Atorvastatin 40 mg: free PCSK9 %", pct(tail_mean(oa, "PCSK9", D), 4), "+34", 25, 43, "Careskey 2008")
chk("C9", "independent", "Atorvastatin 40 mg LDL-C % (Careskey cohort)", pct(tail_mean(oa, "LDL", D), L0), "-42", -50, -36, "Careskey 2008")
chk("C10", "independent", "Atorvastatin 40 mg Lp(a) %", pct(tail_mean(oa, "LPA", D), 50), "+8.5 to +19.6", 5, 20, "Tsimikas 2020 meta-analysis")
chk("C11", "independent", "Atorvastatin 40 mg HDL-C %", pct(tail_mean(oa, "HDL", D), 45), "+3 to +10", 2, 12, "STELLAR / statin trials")
chk("C12", "independent", "Atorvastatin 40 mg TG %", pct(tail_mean(oa, "TGc", D), 150), "-15 to -30", -32, -12, "STELLAR / statin trials")
orr <- run_scenario(mod, list(c("rosuvastatin", 40)), D)
chk("C13", "independent", "Rosuvastatin 40 mg HDL-C %", pct(tail_mean(orr, "HDL", D), 45), "+14.7", 6, 18, "ASTEROID (Nissen 2006)")
pk <- mrgsim(mod, events = ev(amt = 20, cmt = "ROS_GUT"), end = 2, delta = 1 / 24, output = "df")
chk("C14", "independent", "Rosuvastatin 20 mg single-dose Cmax (ng/mL)", max(pk$CROS), "6.06", 3, 10, "Martin 2003")

# ---------------------------------------------------------------- ezetimibe / bempedoic / fenofibrate
oe <- run_scenario(mod, list(c("ezetimibe", 10)), D)
chk("D1", "fit", "Ezetimibe: inhibition of fractional absorption", 100 * tail_mean(oe, "IEZEc", D), "54", 50, 58, "Sudhop 2002")
chk("D2", "fit", "Ezetimibe monotherapy LDL-C %", pct(tail_mean(oe, "LDL", D), L0), "-18.6", -23, -14, "Pandor 2009 meta-analysis")
chk("D3", "independent", "Ezetimibe: hepatic synthesis increase %", pct(tail_mean(oe, "JSYNc", D), b$JSYNc), "+89 (whole body)", 40, 160, "Sudhop 2002")
la40 <- tail_mean(oa, "LDL", D)
ae <- ldl_end(list(c("atorvastatin", 40), c("ezetimibe", 10)))
chk("D4", "fit", "Ezetimibe added to atorvastatin 40: LDL-C %", pct(ae, la40), "-23 to -25", -28, -20, "IMPROVE-IT 69.5 -> 53.7; Ballantyne 2020 -23.2")
ob <- run_scenario(mod, list(c("bempedoic", 180)), D)
chk("D5", "fit", "Bempedoic acid monotherapy LDL-C %", pct(tail_mean(ob, "LDL", D), L0), "-21.4", -24, -18, "CLEAR Serenity (Laufs 2019)")
ab <- ldl_end(list(c("atorvastatin", 40), c("bempedoic", 180)))
chk("D6", "independent", "Bempedoic acid added to statin: LDL-C %", pct(ab, la40), "-18.1", -23, -13, "CLEAR Harmony (Ray 2019)")
chk("D7", "independent", "Bempedoic acid added to statin (Wisdom): LDL-C %", pct(ab, la40), "-17.4", -22, -12, "CLEAR Wisdom (Goldberg 2019)")
abe <- ldl_end(list(c("atorvastatin", 40), c("bempedoic", 180), c("ezetimibe", 10)))
chk("D8", "independent", "Bempedoic + ezetimibe FDC on statin: LDL-C %", pct(abe, la40), "-38.0", -44, -32, "Ballantyne 2020")
ob6 <- run_scenario(mod, list(c("bempedoic", 180)), 182)
chk("D9", "independent", "Bempedoic acid 6 months (statin intolerant): LDL-C %", pct(tail_mean(ob6, "LDL", 182), L0), "-21.1", -26, -16, "CLEAR Outcomes (Nissen 2023)")
ofe <- run_scenario(mod, list(c("fenofibrate", 145)), 120)
chk("D10", "fit", "Fenofibrate LDL-C %", pct(tail_mean(ofe, "LDL", 120), L0), "-10", -13, -7, "FIELD run-in (PMID 16111499)")
chk("D11", "fit", "Fenofibrate TG %", pct(tail_mean(ofe, "TGc", 120), 150), "-26", -30, -22, "FIELD run-in")
chk("D12", "fit", "Fenofibrate HDL-C %", pct(tail_mean(ofe, "HDL", 120), 45), "+6.5", 4, 9, "FIELD run-in")
chk("D13", "independent", "Fenofibrate free PCSK9 %", pct(tail_mean(ofe, "PCSK9", 120), 4), "-8.5", -20, 3, "Lambert 2008")

# ---------------------------------------------------------------- PCSK9 antibodies
s1 <- mrgsim(mod, events = ev(amt = 140, cmt = "MAB_SC"), end = 80, delta = 0.1, output = "df")
chk("E1", "fit", "Evolocumab 140 mg single dose Cmax (ug/mL)", max(s1$CMAB), "18.6", 16, 21, "Repatha label")
chk("E2", "fit", "Evolocumab 140 mg single dose AUC (d*ug/mL)", sum(diff(s1$time) * head(s1$CMAB, -1)), "188", 160, 215, "Repatha label")
chk("E3", "independent", "Evolocumab linear clearance (L/d)", p$CL_MAB, "0.256", 0.20, 0.32, "Gibbs 2017 TMDD model")
chk("E4", "independent", "Evolocumab Tmax (d)", s1$time[which.max(s1$CMAB)], "3-4", 2.5, 6, "Repatha label")
os <- run_scenario(mod, list(c("atorvastatin", 40)), 336)
oev <- run_scenario(mod, list(c("atorvastatin", 40), c("evolocumab_q2w", 140)), 336)
ls_ <- tail_mean(os, "LDL", 336)
chk("E5", "fit", "FOURIER: evolocumab on statin LDL-C % at 48 wk", pct(tail_mean(oev, "LDL", 336), ls_), "-59", -62, -56, "Sabatine 2017")
chk("E6", "fit", "FOURIER: Lp(a) % at 48 wk", pct(tail_mean(oev, "LPA", 336), tail_mean(os, "LPA", 336)), "-26.9", -30, -24, "O'Donoghue 2019")
chk("E7", "independent", "Evolocumab Q2W: free PCSK9 suppression % (trough window)", -pct(tail_mean(oev, "PCSK9", 336, 3), tail_mean(os, "PCSK9", 336)), ">90", 90, 100, "Gibbs 2017; FOURIER")
chk("E8", "independent", "Evolocumab: total PCSK9 fold rise", tail_mean(oev, "PCSK9_tot_ng", 336) / tail_mean(os, "PCSK9_ng", 336), "several-fold", 2, 10, "mAb-bound PCSK9 accumulates")
oqm <- run_scenario(mod, list(c("atorvastatin", 40), c("evolocumab_qm", 420)), 336)
dq <- pct(tail_mean(oqm, "LDL", 336), ls_) - pct(tail_mean(oev, "LDL", 336), ls_)
chk("E9", "independent", "420 mg QM minus 140 mg Q2W time-averaged LDL-C % (pts)", dq, "~0", -5, 5, "LAPLACE-2; Gibbs 2017")
o12 <- run_scenario(mod, list(c("atorvastatin", 40), c("evolocumab_qm", 420)), 84)
chk("E10", "independent", "LAPLACE-2: 420 QM on statin, LDL-C % at wk 10-12", pct(mean(o12$LDL[o12$time >= 70 & o12$time <= 84]), tail_mean(os, "LDL", 336)), "-63 to -75", -76, -55, "Robinson 2014")
om <- run_scenario(mod, list(c("evolocumab_q2w", 140)), 84)
oz <- run_scenario(mod, list(c("ezetimibe", 10)), 84)
chk("E11", "independent", "MENDEL-2: evolocumab monotherapy LDL-C %", pct(tail_mean(om, "LDL", 84), L0), "-55 to -57", -63, -50, "Koren 2014")
chk("E12", "independent", "MENDEL-2: evolocumab vs ezetimibe (pts)", pct(tail_mean(om, "LDL", 84), L0) - pct(tail_mean(oz, "LDL", 84), L0), "-38 to -40", -46, -32, "Koren 2014")
oal <- run_scenario(mod, list(c("atorvastatin", 40), c("alirocumab_q2w", 150)), 168)
chk("E13", "independent", "ODYSSEY LONG TERM: alirocumab 150 Q2W on statin LDL-C %", pct(tail_mean(oal, "LDL", 168), ls_), "-61", -67, -52, "Robinson 2015")
lq <- pct(tail_mean(oqm, "LPA", 336), tail_mean(os, "LPA", 336))
chk("E14", "independent", "Evolocumab 420 QM Lp(a) %", lq, "-21.7", -29, -15, "pooled phase 3 Lp(a) analysis")

# ---------------------------------------------------------------- inclisiran
oi <- run_scenario(mod, list(c("atorvastatin", 40), c("inclisiran", 284)), 540)
os5 <- run_scenario(mod, list(c("atorvastatin", 40)), 540)
li <- pct(oi$LDL[oi$time == 510], tail_mean(os5, "LDL", 540))
chk("F1", "fit", "ORION-10/11: LDL-C % at day 510", li, "-52.3 / -49.9", -56, -46, "Ray 2020")
ta <- pct(mean(oi$LDL[oi$time >= 90 & oi$time <= 540]), tail_mean(os5, "LDL", 540))
chk("F2", "fit", "ORION-10/11: time-adjusted LDL-C % d90-540", ta, "-53.8 / -49.2", -56, -44, "Ray 2020")
ev1 <- dose_regimen("atorvastatin", 40, 400)
s1i <- mrgsim(mod, events = ev1 + ev(amt = 284, cmt = "INC_SC", time = 200), end = 400, delta = 1, output = "df")
s2i <- mrgsim(mod, events = ev1 + ev(amt = 284, cmt = "INC_SC", time = c(200, 290)), end = 400, delta = 1, output = "df")
pb <- s1i$PCSK9[s1i$time == 199]; lb <- s1i$LDL[s1i$time == 199]
chk("F3", "fit", "ORION-1: single 300 mg, PCSK9 % at day 180", pct(s1i$PCSK9[s1i$time == 380], pb), "-48.3 to -58.6", -62, -45, "Wright 2020 (ORION-1)")
chk("F4", "fit", "ORION-1: two 300 mg doses, PCSK9 % at day 180", pct(s2i$PCSK9[s2i$time == 380], pb), "-67.3 to -73.0", -80, -62, "Wright 2020 (ORION-1)")
chk("F5", "independent", "ORION-1: single 300 mg, LDL-C % at day 180", pct(s1i$LDL[s1i$time == 380], lb), "-27.9 to -41.9 (all single doses)", -45, -25, "Ray 2017")
chk("F6", "independent", "ORION-1: two 300 mg doses, LDL-C % at day 180", pct(s2i$LDL[s2i$time == 380], lb), "-52.6", -58, -42, "Ray 2017")
mx <- min(s1i$PCSK9[s1i$time > 200 & s1i$time < 300])
chk("F7", "fit", "Phase 1: single 300 mg nadir PCSK9 %", pct(mx, pb), "up to -74.5", -85, -60, "Fitzgerald 2017")
fhs <- run_scenario(mod, list(c("atorvastatin", 40)), 540, pheno = list(LDLR_CAP = 0.5))
fhi <- run_scenario(mod, list(c("atorvastatin", 40), c("inclisiran", 284)), 540, pheno = list(LDLR_CAP = 0.5))
chk("F8", "independent", "ORION-9 (HeFH): inclisiran LDL-C % at day 510", pct(fhi$LDL[fhi$time == 510], tail_mean(fhs, "LDL", 540)), "-47.9", -55, -38, "Raal 2020")
o3 <- run_scenario(mod, list(c("inclisiran", 284)), 1440)
chk("F9", "fit", "ORION-3: inclisiran-only LDL-C % mean d210-1440", pct(mean(o3$LDL[o3$time >= 210]), L0), "-47.5 sustained", -55, -38, "Ray 2023 (ORION-3)")
chk("F10", "independent", "Inclisiran Lp(a) % at day 510 (on statin)", pct(oi$LPA[oi$time == 510], tail_mean(os5, "LPA", 540)), "-18 to -26", -28, -12, "ORION-10/11 secondary endpoints")

# ---------------------------------------------------------------- IVUS (PAV)
pav_trial <- function(sc, yrs, extra = list()) {
  o <- run_scenario(mod, sc, round(yrs * 365), extra = extra, delta = 7)
  c(ldl = mean(o$LDL), dpav = o$PAV[nrow(o)] - 40)
}
# Each arm: the baseline VLDL secretion is solved so that the simulated
# on-treatment mean LDL-C (after day 60) equals the arm's reported LDL-C;
# PAV is then read at the end of follow-up.
ivus <- list(
  list("GLAGOV statin arm", list(c("atorvastatin", 20)), 1.5, 93.0, 0.05, "Nicholls 2016"),
  list("GLAGOV evolocumab arm", list(c("atorvastatin", 20), c("evolocumab_q2w", 140)), 1.5, 36.6, -0.95, "Nicholls 2016"),
  list("SATURN atorvastatin 80", list(c("atorvastatin", 80)), 2, 70.2, -0.99, "Nicholls 2011"),
  list("SATURN rosuvastatin 40", list(c("rosuvastatin", 40)), 2, 62.6, -1.22, "Nicholls 2011"),
  list("ASTEROID rosuvastatin 40", list(c("rosuvastatin", 40)), 2, 60.8, -0.98, "Nissen 2006"),
  list("Pooled IVUS statin trials", list(c("atorvastatin", 10)), 2, 87.5, 0.4, "Nicholls 2007"))
ivus_run <- function(t, vm) {
  m <- dyslip_init(mod, list(VLDL_MULT = vm))
  days <- round(t[[3]] * 365)
  mrgsim(m, events = scenario_events(t[[2]], days), end = days, delta = 7, output = "df")
}
i <- 0
for (t in ivus) {
  i <- i + 1
  vm <- uniroot(function(v) { o <- ivus_run(t, v); mean(o$LDL[o$time > 60]) - t[[4]] }, c(0.3, 4), tol = 1e-3)$root
  o <- ivus_run(t, vm)
  chk(paste0("G", i), "fit", sprintf("%s (on-treatment LDL %.1f): dPAV", t[[1]], t[[4]]), o$PAV[nrow(o)] - 40,
      as.character(t[[5]]), t[[5]] - 0.6, t[[5]] + 0.6, t[[6]])
}

# ---------------------------------------------------------------- events (CTT hazard, out of sample)
hr_trial <- function(l_ctl, l_trt, yrs) {
  # two arms with constant on-treatment LDL from a common baseline LDL_ctl;
  # hazard model integrated exactly as in $ODE (1-y lag)
  tt <- seq(0, yrs * 365, by = 1)
  lagx <- l_ctl + (l_trt - l_ctl) * (1 - exp(-tt / p$TAU_X))
  h1 <- exp(p$BETA_CTT * (lagx - p$LDL_REF) / 38.67); h0 <- exp(p$BETA_CTT * (l_ctl - p$LDL_REF) / 38.67)
  sum(h1) / sum(rep(h0, length(tt)))
}
chk("H1", "structural", "CTT: hazard ratio per 1 mmol/L after full lag", exp(-p$BETA_CTT), "0.78", 0.77, 0.79, "CTT 2010")
chk("H2", "independent", "FOURIER: HR at 2.2 y (92 -> 30 mg/dL)", hr_trial(92, 30, 2.2), "0.85 (0.79-0.92)", 0.79, 0.92, "Sabatine 2017")
chk("H3", "independent", "IMPROVE-IT: HR at 7 y (69.5 -> 53.7)", hr_trial(69.5, 53.7, 7), "0.936 (0.89-0.99)", 0.89, 0.99, "Cannon 2015")
chk("H4", "independent", "TNT: HR at 4.9 y (101 -> 77)", hr_trial(101, 77, 4.9), "0.78 (0.69-0.89)", 0.69, 0.92, "LaRosa 2005")
chk("H5", "independent", "PROVE-IT: HR at 2 y (95 -> 62)", hr_trial(95, 62, 2), "0.84 (0.74-0.95)", 0.74, 0.95, "Cannon 2004")
ri <- run_scenario(mod, list(c("atorvastatin", 40), c("evolocumab_q2w", 140)), 365 * 3)
ro <- run_scenario(mod, list(c("atorvastatin", 40)), 365 * 3)
chk("H6", "structural", "ODE hazard: evolocumab vs statin cumulative-hazard ratio at 3 y", ri$CUMH[nrow(ri)] / ro$CUMH[nrow(ro)], "0.75-0.90", 0.70, 0.92, "consistency of ODE with H2")

R <- do.call(rbind, RES)
write.csv(R, "dyslip_calibration_results.csv", row.names = FALSE)
cat(sprintf("\n%d/%d checks pass (%d structural, %d fit, %d independent)\n", sum(R$pass), nrow(R),
            sum(R$kind == "structural"), sum(R$kind == "fit"), sum(R$kind == "independent")))
if (!all(R$pass)) { print(R[!R$pass, c("id", "check", "model", "target")]); quit(status = 1) }
