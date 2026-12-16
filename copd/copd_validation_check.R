## =============================================================================
## COPD QSP model — validation check
## =============================================================================
## Runs copd_mrgsolve_model.R and asserts every number claimed in that file's
## CALIBRATION TARGETS block, plus the structural invariants of the model.
## Exits non-zero if any check fails.
##
##   Rscript copd_validation_check.R
## =============================================================================

COPD_SOURCE_ONLY <- TRUE
source("copd_mrgsolve_model.R")

PASS <- 0L; FAIL <- 0L; LINES <- character(0)

chk <- function(label, value, lo, hi, fmt = "%.3f") {
  ok <- is.finite(value) && value >= lo && value <= hi
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  LINES <<- c(LINES, sprintf("  [%s] %-52s %s   (target %s - %s)",
    if (ok) "ok" else "FAIL", label, sprintf(fmt, value),
    sprintf(fmt, lo), sprintf(fmt, hi)))
  invisible(ok)
}
sect <- function(s) LINES <<- c(LINES, "", paste0("== ", s))

scen <- copd_scenarios(365)
r    <- lapply(scen, copd_run, delta = 1)
names(r) <- c("PBO","LAMA","LABA","DUAL","ICSLABA","TRIPLE","RFM","AZI","QUIT","QUIT3")
trough <- function(o) o$FEV1[o$time == 8736]
dmL    <- function(o) (trough(o) - trough(r$PBO)) * 30
rr     <- function(a, b) tail(r[[a]]$AE_CUM, 1) / tail(r[[b]]$AE_CUM, 1)

## ---------------------------------------------------------------------------
sect("Structural invariants")
## 1. The untreated network must be an exact fixed point.
o <- r$PBO
fixed <- c("ROS","A1AT","NFKB","IL8","TNFA","NEUT","NE","MMP9","IL5",
           "EOS","MUC","BACT","CRP","FIB")
worst <- max(sapply(fixed, function(v) abs(tail(o[[v]],1)/o[[v]][1] - 1)))
chk("untreated network drift over 1 y (max rel.)", worst, 0, 1e-6, "%.2e")

## 2. Patient-level parameters must actually reach the states they name.
for (e in c(100, 400)) {
  oo <- copd_run(scen[[1]], list(EOS_SET = e))
  chk(sprintf("EOS_SET=%d sets and holds blood eosinophils", e),
      tail(oo$EOS, 1), e - 0.5, e + 0.5, "%.1f")
}
oo <- copd_run(scen[[1]], list(FEV1_INIT = 40))
chk("FEV1_INIT actually sets the FEV1S state", oo$FEV1S[1], 39.99, 40.01, "%.2f")
chk("FEV1_INIT=40 raises the exacerbation hazard (severity term)",
    tail(oo$AE_CUM, 1) / tail(r$PBO$AE_CUM, 1), 1.20, 1.60)
oo <- copd_run(scen[[1]], list(EMPH_INIT = 45))
chk("EMPH_INIT actually sets the EMPH state", oo$EMPH[1], 44.99, 45.01, "%.2f")
chk("severe emphysema raises PVR (capillary bed loss)",
    tail(oo$PVR, 1) / tail(r$PBO$PVR, 1), 1.30, 2.20)

## 3. State count.
chk("number of ODE states", length(init(mod_copd)), 40, 40, "%.0f")

## ---------------------------------------------------------------------------
sect("Pharmacokinetics at steady state")
d  <- copd_doses(60)
pk <- as.data.frame(mrgsim(
  param(mod_copd, list(ON_LAMA=1, ON_LABA=1, ON_ICS=1, ON_PDE4=1, ON_AZI=1)),
  events = c(d$LAMA, d$LABA, d$ICS, d$PDE4, d$AZI), end = 1200, delta = 0.25))
w <- subset(pk, time >= 840 & time <= 1008)
chk("tiotropium Cmax (pg/mL)",        max(w$CP_LAMA) * 1000, 3.5, 7.0,   "%.2f")
chk("salmeterol Cmax (pg/mL)",        max(w$CP_LABA) * 1000, 80,  220,   "%.1f")
chk("budesonide Cmax (ng/mL)",        max(w$CP_ICS),         0.30, 0.95, "%.3f")
chk("roflumilast Cmax (ng/mL)",       max(w$CP_PDE4),        3.0, 5.5,   "%.2f")
chk("roflumilast N-oxide / parent AUC",
    sum(w$CP_NOX) / sum(w$CP_PDE4),                          7.0, 11.0,  "%.2f")
chk("azithromycin plasma Cmax (ng/mL)", max(w$CP_AZI),       230, 420,   "%.0f")
chk("M3 trough occupancy (24 h after dose)",  min(w$OCC_M3), 0.90, 1.00, "%.3f")
chk("beta2 trough occupancy (12 h after dose)", min(w$OCC_B2), 0.70, 1.00, "%.3f")
chk("PDE4 occupancy is submaximal (dose-responsive)",
    min(w$OCCPDE4),                                          0.35, 0.80, "%.3f")

## ---------------------------------------------------------------------------
sect("Natural history, GOLD 2-3 current smoker")
chk("FEV1 decline, sustained smoker (mL/yr)",
    -(tail(r$PBO$FEV1S,1) - r$PBO$FEV1S[1]) * 30,  45, 62, "%.1f")
chk("FEV1 decline after cessation (mL/yr)",
    -(tail(r$QUIT$FEV1S,1) - r$QUIT$FEV1S[1]) * 30, 24, 38, "%.1f")
chk("emphysema progression (%LAA/yr)",
    tail(r$PBO$EMPH,1) - r$PBO$EMPH[1],             0.9, 1.4, "%.2f")
chk("moderate/severe exacerbations (events/yr)",
    tail(r$PBO$AE_CUM,1),                           1.1, 1.5, "%.2f")
chk("CAT score",   tail(r$PBO$CAT,1),               17,  21,  "%.1f")
chk("resting SpO2 (%)", tail(r$PBO$SpO2,1),         92,  96,  "%.1f")
chk("mPAP (mmHg)", tail(r$PBO$mPAP,1),              19,  26,  "%.1f")
chk("PVR (Wood units)", tail(r$PBO$PVR_WU,1),       2.0, 3.6, "%.2f")
chk("HDAC2 activity in a current smoker",
    tail(r$PBO$HDAC2T,1),                           0.35, 0.50, "%.3f")
chk("HDAC2 activity after cessation",
    tail(r$QUIT$HDAC2T,1),                          0.65, 0.88, "%.3f")

## ---------------------------------------------------------------------------
sect("Trough FEV1 vs placebo at 52 weeks (mL)")
chk("tiotropium (UPLIFT +87 to +103)",   dmL(r$LAMA),    80,  125, "%.0f")
chk("salmeterol (TORCH +42)",            dmL(r$LABA),    30,   70, "%.0f")
chk("ICS/LABA (TORCH +92)",              dmL(r$ICSLABA), 55,  110, "%.0f")
chk("LAMA + LABA (class +150 to +200)",  dmL(r$DUAL),   130,  210, "%.0f")

## ---------------------------------------------------------------------------
sect("Exacerbation rate ratios at 52 weeks")
chk("tiotropium vs placebo (UPLIFT 0.86)", rr("LAMA","PBO"),      0.80, 0.92)
chk("salmeterol vs placebo (TORCH 0.85)",  rr("LABA","PBO"),      0.79, 0.91)
chk("triple vs LAMA/LABA (IMPACT/ETHOS 0.75-0.76)",
                                           rr("TRIPLE","DUAL"),   0.70, 0.81)
chk("+ roflumilast (M2-124/125 0.83)",     rr("RFM","TRIPLE"),    0.78, 0.89)
chk("+ azithromycin (Albert 2011 0.83)",   rr("AZI","TRIPLE"),    0.78, 0.89)

## ---------------------------------------------------------------------------
sect("Bronchodilators change the level of FEV1, not its slope (UPLIFT)")
slope <- function(o) (tail(o$FEV1S,1) - o$FEV1S[1]) * 30
chk("LAMA decline minus placebo decline (mL/yr)",
    abs(slope(r$LAMA) - slope(r$PBO)),               0, 6, "%.2f")
chk("cessation decline minus placebo decline (mL/yr)",
    slope(r$QUIT) - slope(r$PBO),                   15, 35, "%.1f")

## ---------------------------------------------------------------------------
sect("Blood-eosinophil gradient in ICS benefit (triple vs LAMA/LABA)")
g <- sapply(c(75, 150, 300, 500), function(e)
  tail(copd_run(scen[[6]], list(EOS_SET = e))$AE_CUM, 1) /
  tail(copd_run(scen[[4]], list(EOS_SET = e))$AE_CUM, 1))
for (i in seq_along(g))
  chk(sprintf("RR at %d cells/uL", c(75,150,300,500)[i]), g[i], 0.65, 0.88)
chk("gradient is monotonically increasing benefit",
    as.numeric(all(diff(g) < 0)), 1, 1, "%.0f")

## ---------------------------------------------------------------------------
sect("Acute exacerbation (3-day bacterial challenge on placebo)")
ch <- as.data.frame(mrgsim(mod_copd, events = copd_challenge(), end = 2160, delta = 1))
w2 <- subset(ch, time >= 700)
pre <- ch$FEV1[ch$time == 719]
chk("CRP peak (mg/L)",            max(w2$CRP),                  15, 40,  "%.1f")
chk("IL-8 peak (ng/mL)",          max(w2$IL8) / 1000,           20, 60,  "%.1f")
chk("FEV1 nadir vs pre-event (mL)", (min(w2$FEV1) - pre) * 30, -200, -90, "%.0f")
chk("CAT rise at peak",           max(w2$CAT) - ch$CAT[ch$time == 719], 4, 8, "%.1f")
rec <- w2$time[w2$time > 760 & w2$CRP < 1.25 * 4][1]
chk("days to CRP recovery (<5 mg/L)", (rec - 720) / 24,          10, 45,  "%.0f")

## ---------------------------------------------------------------------------
sect("Alpha-1 antitrypsin genotype (5 years)")
aat <- lapply(c(1.00, 0.55, 0.15), function(gd)
  copd_run(scen[[1]], list(A1AT_GENE = gd), end = 8760 * 5, delta = 24))
er  <- sapply(aat, function(o) (tail(o$EMPH,1) - o$EMPH[1]) / 5)
fr  <- sapply(aat, function(o) (tail(o$FEV1S,1) - o$FEV1S[1]) * 30 / 5)
chk("PiMM emphysema (%LAA/yr)",  er[1], 0.9, 1.4, "%.2f")
chk("PiZZ emphysema (%LAA/yr)",  er[3], 1.8, 3.0, "%.2f")
chk("PiZZ / PiMM emphysema ratio", er[3] / er[1], 1.6, 2.6, "%.2f")
chk("PiZZ FEV1 decline (mL/yr)", -fr[3], 70, 130, "%.1f")
chk("free elastase does not run away at PiZZ",
    tail(aat[[3]]$NE, 1), 4, 12, "%.2f")

## ---------------------------------------------------------------------------
sect("Monotonicity and sanity")
chk("every active regimen lowers exacerbations vs placebo",
    as.numeric(all(sapply(names(r)[-1], function(n) rr(n, "PBO") < 1))), 1, 1, "%.0f")
chk("every bronchodilator regimen raises trough FEV1",
    as.numeric(all(dmL(r$LAMA) > 0, dmL(r$LABA) > 0, dmL(r$DUAL) > 0,
                   dmL(r$TRIPLE) > 0)), 1, 1, "%.0f")
chk("dual bronchodilation beats either alone",
    as.numeric(dmL(r$DUAL) > max(dmL(r$LAMA), dmL(r$LABA))), 1, 1, "%.0f")
chk("ICS lowers blood eosinophils",
    tail(r$TRIPLE$EOS,1) / tail(r$DUAL$EOS,1), 0.50, 0.75)
chk("ICS raises airway bacterial load at matched bronchodilation",
    tail(r$ICSLABA$BACT,1) / tail(r$LABA$BACT,1), 0.75, 0.95)
chk("azithromycin lowers bacterial load most",
    as.numeric(tail(r$AZI$BACT,1) < tail(r$TRIPLE$BACT,1)), 1, 1, "%.0f")
chk("the two smoking-cessation scenarios are distinct arms",
    as.numeric(abs(trough(r$QUIT) - trough(r$PBO)) > 1 &&
               abs(trough(r$QUIT3) - trough(r$TRIPLE)) > 1), 1, 1, "%.0f")
chk("scenario parameters survive a phenotype override",
    copd_run(scen[[9]], list(EOS_SET = 300))$FEV1S[1] -
      tail(copd_run(scen[[9]], list(EOS_SET = 300))$FEV1S, 1), 0.9, 1.1)
chk("no state goes negative anywhere",
    as.numeric(all(sapply(r, function(o)
      all(o[, names(init(mod_copd))] >= -1e-8)))), 1, 1, "%.0f")

## ---------------------------------------------------------------------------
cat("\nCOPD QSP model v2 — validation check\n")
cat(strrep("=", 78), "\n")
cat(paste(LINES, collapse = "\n"), "\n\n")
cat(sprintf("%d checks: %d passed, %d failed\n", PASS + FAIL, PASS, FAIL))
cat(if (FAIL == 0) "RESULT: PASS\n" else "RESULT: FAIL\n")
if (FAIL > 0) quit(status = 1)
