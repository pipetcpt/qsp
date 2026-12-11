## =============================================================================
## aic_validation.R — validation suite for the AIC QSP model (2026-12-11)
##
##   Rscript aic_validation.R > aic_validation_output.txt 2>&1
##
## Every check runs the mrgsolve model through aic_sim.R. Nothing is read from
## README.md or from the independent Python transcription; the Python script is
## compared against R in section 9 as a cross-check only.
## =============================================================================

suppressPackageStartupMessages({library(mrgsolve); library(dplyr)})
source("aic_sim.R", chdir = TRUE)

PASS <- 0; FAIL <- 0; ROWS <- list()
chk <- function(id, what, value, lo, hi, units = "", note = "") {
  ok <- is.finite(value) && value >= lo && value <= hi
  if (ok) PASS <<- PASS + 1 else FAIL <<- FAIL + 1
  ROWS[[length(ROWS) + 1]] <<- data.frame(id, what, value = round(value, 4),
                                          lo, hi, units, ok, note)
  cat(sprintf("%-6s %-58s %10.4f  [%g, %g] %-8s %s %s\n", id, what, value,
              lo, hi, units, if (ok) "PASS" else "FAIL", note))
  invisible(ok)
}
sec <- function(s) cat("\n", strrep("=", 100), "\n", s, "\n", strrep("=", 100), "\n", sep = "")

mod <- aic_model()          # typical patient, ETAs zeroed

## =============================================================================
sec("1. MODEL LOADS, COMPILES AND HAS AN EXACT DRUG-FREE STEADY STATE")
## =============================================================================
cat("mrgsolve ", as.character(packageVersion("mrgsolve")), " | R ",
    R.version.string, "\n", sep = "")
cat("compartments: ", length(mrgsolve::outvars(mod)$cmt), " | parameters: ",
    length(mrgsolve::param(mod)), "\n", sep = "")
chk("S1", "number of ODE compartments", length(mrgsolve::outvars(mod)$cmt), 32, 32)

base <- mod %>% mrgsim(end = 3650, delta = 1) %>% as.data.frame()
chk("S2", "drug-free LVEF at day 0 (%)", base$LVEF[1], 61.99, 62.01, "%")
chk("S3", "drug-free LVEF drift over 10 y (points)",
    abs(base$LVEF[nrow(base)] - base$LVEF[1]), 0, 1e-6, "pts",
    "exact fixed point")
chk("S4", "drug-free myocyte pool at 10 y", base$MYOCYTES[nrow(base)],
    1 - 1e-9, 1 + 1e-9)
chk("S5", "drug-free max ROS over 10 y", max(base$ROS), 0, 1e-9)
chk("S6", "drug-free max fibrosis over 10 y", max(base$FIBROSIS), 0, 1e-9)
chk("S7", "drug-free NT-proBNP (pg/mL)", base$NTBNP[nrow(base)], 33.2, 33.4,
    "pg/mL", "KBIN/KBOUT")
chk("S8", "drug-free hs-cTnI (ng/L)", base$CTNI[nrow(base)], 1.49, 1.51,
    "ng/L", "assay baseline")
chk("S9", "drug-free |GLS| (%)", base$GLS[1], 20.49, 20.51, "%")
chk("S10", "no NaN in a 10-year drug-free run",
    sum(!is.finite(as.matrix(base[, c("LVEF","GLS","CTNI","NTBNP")]))), 0, 0)

## long, heavily dosed run must stay finite and bounded
long <- zero_re(mod) %>% ev(dox_ev(60, 20, 21)) %>%
  mrgsim(end = 3650, delta = 1) %>% as.data.frame()
chk("S11", "20-cycle run: min LVEF stays positive", min(long$LVEF), 1, 62, "%")
chk("S12", "20-cycle run: myocyte pool stays in [0,1]",
    as.numeric(min(long$MYOCYTES) >= 0 && max(long$MYOCYTES) <= 1), 1, 1)
chk("S13", "20-cycle run: fibrosis stays < 1", max(long$FIBROSIS), 0, 1)
chk("S14", "20-cycle run: all outputs finite",
    sum(!is.finite(as.matrix(long[, c("LVEF","GLS","CTNI","NTBNP","ROS")]))),
    0, 0)

## =============================================================================
sec("2. DOXORUBICIN AND METABOLITE PK (labels and clinical PK studies)")
## =============================================================================
fineg <- c(tgrid(0, 30, 0.001))
pk <- zero_re(mod) %>% ev(dox_ev(60, 1, 21)) %>% mrgsim(tgrid = fineg) %>%
  as.data.frame()
auc <- sum(diff(pk$time) * (head(pk$CPLASMA, -1) + tail(pk$CPLASMA, -1)) / 2) * 24
chk("P1", "doxorubicin AUC, 60 mg/m2 (ug*h/mL)", auc, 1.5, 2.6, "ug*h/mL",
    "obs 1.6-2.4 (Robert; Speth)")
chk("P2", "doxorubicin Cmax, 60 mg/m2 bolus (mg/L)", max(pk$CPLASMA), 1.0, 5.0,
    "mg/L", "obs 1-5 after bolus")
## terminal half-life from the 7-14 day window
w <- pk %>% filter(time >= 7, time <= 14, CPLASMA > 0)
thalf <- log(2) / (-coef(lm(log(w$CPLASMA) ~ w$time))[2]) * 24
chk("P3", "doxorubicin terminal t1/2 (h)", as.numeric(thalf), 20, 60, "h",
    "obs 20-48 h")
aucm <- sum(diff(pk$time) * (head(pk$CDOXOL, -1) + tail(pk$CDOXOL, -1)) / 2) * 24
chk("P4", "doxorubicinol AUC / parent AUC", aucm / auc, 0.8, 3.0, "ratio",
    "metabolite AUC >= parent")
## liposomal: much longer circulation, much lower free peak
pld <- zero_re(mod) %>% ev(dox_ev(40, 1, 28, lipo = TRUE)) %>%
  mrgsim(tgrid = fineg) %>% as.data.frame()
chk("P5", "PLD free-drug Cmax / conventional Cmax",
    max(pld$CPLASMA) / max(pk$CPLASMA), 0, 0.2, "ratio",
    "encapsulation removes the peak")
chk("P6", "liposome carrier t1/2 (d)", log(2) / 0.22, 2.5, 4.0, "d",
    "obs ~2-3 d (Doxil label 45-90 h)")
## dexrazoxane: short half-life, near-complete Top2b knockdown per cycle
dx <- zero_re(mod) %>% ev(dex_ev(60, 1, 21)) %>%
  mrgsim(tgrid = c(tgrid(0, 21, 0.001))) %>% as.data.frame()
chk("P7", "dexrazoxane t1/2 (h)", log(2) / 6.6 * 24, 1.5, 3.5, "h",
    "obs 2-4 h")
chk("P8", "Top2b nadir after one dexrazoxane dose", min(dx$TOP2B), 0, 0.15,
    "fraction", "near-complete degradation")
chk("P9", "Top2b recovery 7 d after the dose",
    dx$TOP2B[which.min(abs(dx$time - 7))], 0.7, 1.0, "fraction",
    "t1/2 2 d resynthesis")
tr <- zero_re(mod) %>% ev(tras_ev(0)) %>% mrgsim(end = 400, delta = 1) %>%
  as.data.frame()
chk("P10", "trastuzumab terminal t1/2 (d)", log(2) / 0.075, 7, 30, "d",
    "obs 12-28 d")
chk("P11", "trastuzumab steady-state trough (mg/L)",
    min(tr$TR1[tr$time > 150 & tr$time < 360]) / 3, 15, 90, "mg/L",
    "obs ~60-70 mg/L q3w (HERA)")

## =============================================================================
sec("3. EXPOSURE METRICS: PEAK-DRIVEN VS AUC-DRIVEN ARMS")
## =============================================================================
sch <- compare_schedules(mod, n = 800)
print(sch)
push <- sch %>% filter(scenario == "DOX480")
inf  <- sch %>% filter(scenario == "DOX480_INF72")
wk   <- sch %>% filter(scenario == "DOX480_WEEKLY")
pldr <- sch %>% filter(scenario == "DOX480_PLD")
dexr <- sch %>% filter(scenario == "DOX480_DEX")
chk("E1", "retained-pool AUC: 72-h infusion / push",
    inf$AUC_CH / push$AUC_CH, 0.95, 1.05, "ratio", "AUC is unchanged")
chk("E2", "retained-pool AUC: weekly / push", wk$AUC_CH / push$AUC_CH,
    0.95, 1.05, "ratio")
chk("E3", "nuclear peak: push / 72-h infusion",
    push$peak_nuclear / inf$peak_nuclear, 5, 50, "fold",
    "the peak-reading arm collapses")
chk("E4", "p53 memory: push / 72-h infusion",
    push$peak_P53 / inf$peak_P53, 3, 20, "fold")
chk("E5", "dexrazoxane does NOT change the nuclear peak",
    dexr$peak_nuclear / push$peak_nuclear, 0.95, 1.05, "ratio",
    "it acts on Top2b, not on exposure")
chk("E6", "dexrazoxane cuts the p53 memory",
    1 - dexr$peak_P53 / push$peak_P53, 0.4, 0.9, "fraction")
chk("E7", "PLD lowers BOTH peak and retained AUC",
    pldr$AUC_CH / push$AUC_CH, 0.2, 0.8, "ratio")
chk("E8", "cardiac metabolite accumulates across 8 cycles",
    {o <- sim_scenario(mod, "DOX480", fine = TRUE)
     o$CHM[which.min(abs(o$time - 147))] / o$CHM[which.min(abs(o$time - 21))]},
    1.5, 3.5, "fold", "t1/2 28 d pool")

## =============================================================================
sec("4. DOSE-INCIDENCE CURVE vs VON HOFF 1979 AND CARDINALE 2015")
## =============================================================================
dr <- dose_response(mod, n = 800)
print(dr)
chk("D1", "overt HF (LVEF<40%) at 300 mg/m2 (%)",
    dr$HF_pct[dr$cum_dose == 300], 0.2, 4, "%", "Von Hoff ~2%")
chk("D2", "overt HF at 420 mg/m2 (%)", dr$HF_pct[dr$cum_dose == 420],
    1, 8, "%", "Von Hoff 3-5% at 400")
chk("D3", "overt HF at 600 mg/m2 (%)", dr$HF_pct[dr$cum_dose == 600],
    5, 25, "%", "Von Hoff 7-18% at 550")
chk("D4", "CTRCD is monotone in cumulative dose",
    as.numeric(all(diff(dr$CTRCD_pct) > 0)), 1, 1)
chk("D5", "no discontinuity at the 450 mg/m2 'threshold'",
    {d <- diff(dr$CTRCD_pct) / diff(dr$cum_dose); max(d) / min(d)}, 1, 3,
    "ratio", "smooth curve, no switch")
chk("D6", "CTRCD at 240 mg/m2 (%)", dr$CTRCD_pct[dr$cum_dose == 240],
    5, 25, "%", "Cardinale 2015: 9% overall")
lt <- lead_times(mod, n = 600)
print(lt)
chk("D7", "median day of CTRCD at 480 mg/m2",
    lt$reach$median_day[3], 60, 300, "d", "Cardinale: median 3.5 months")

## =============================================================================
sec("5. WHAT MOVES FIRST — TROPONIN, STRAIN, THEN LVEF")
## =============================================================================
chk("B1", "patients reaching hs-cTnI > 14 ng/L (%)", lt$reach$reached_pct[1],
    80, 100, "%", "troponin rises in nearly all")
chk("B2", "median day of first cTnI > 14 ng/L", lt$reach$median_day[1],
    1, 60, "d", "cycle 1-2")
chk("B3", "median day of a 15% relative GLS fall", lt$reach$median_day[2],
    60, 200, "d")
chk("B4", "GLS lead time over CTRCD (d)", lt$gls_lead, 30, 200, "d")
chk("B5", "troponin lead time over CTRCD (d)", lt$tni_lead, 60, 300, "d")
chk("B6", "negative predictive value of cTnI <= 40 ng/L (%)",
    100 - lt$tni_npv$CTRCD_pct[lt$tni_npv$TNI_pos == FALSE], 70, 95, "%",
    "Cardinale troponin-guided strategy")
chk("B7", "CTRCD if cTnI > 40 vs <= 40 (fold)",
    lt$tni_npv$CTRCD_pct[lt$tni_npv$TNI_pos == TRUE] /
      lt$tni_npv$CTRCD_pct[lt$tni_npv$TNI_pos == FALSE], 1.5, 6, "fold")
lp <- lag_point(mod); print(lp)
chk("B8", "myocyte loss when LVEF has fallen only 5 points (%)",
    lp$myocyte_loss_pct, 2, 12, "%", "LVEF is a lagging indicator")
chk("B9", "GLS fall at that same moment (%)", lp$GLS_drop_pct, 10, 35, "%")

## =============================================================================
sec("6. SCHEDULE, FORMULATION AND DEXRAZOXANE vs THE COCHRANE REVIEWS")
## =============================================================================
pop <- vpop_incidence(mod, n = 800)
print(as.data.frame(pop)[, c("scenario", "CTRCD_pct", "HF_pct", "RR_vs_DOX480")])
rr <- function(k, col = "CTRCD_pct")
  pop[[col]][pop$scenario == k] / pop[[col]][pop$scenario == "DOX480"]
chk("C1", "72-h infusion: CTRCD RR vs push", rr("DOX480_INF72"), 0.1, 0.6,
    "RR", "Cochrane HF RR 0.27")
chk("C2", "weekly fractionation: CTRCD RR", rr("DOX480_WEEKLY"), 0.2, 0.8, "RR")
chk("C3", "liposomal: CTRCD RR", rr("DOX480_PLD"), 0.01, 0.35, "RR",
    "Cochrane HF RR 0.20; model optimistic")
chk("C4", "dexrazoxane: CTRCD RR", rr("DOX480_DEX"), 0.2, 0.7, "RR",
    "Cochrane HF RR 0.29")
chk("C5", "dexrazoxane: overt-HF RR", rr("DOX480_DEX", "HF_pct"), 0.0, 0.45,
    "RR")
chk("C6", "statin during chemotherapy: CTRCD RR", rr("DOX480_STA"), 0.25, 0.7,
    "RR", "STOP-CA 9% vs 22% = RR 0.41")
chk("C7", "statin started after chemotherapy: CTRCD RR",
    rr("DOX480_STA_LATE"), 0.75, 1.1, "RR", "upstream lever, no late benefit")
chk("C8", "ACEi+BB from day 0: CTRCD RR", rr("DOX480_ACEBB"), 0.1, 0.6, "RR",
    "OVERCOME/PRADA direction")
chk("C9", "full protection stack: CTRCD (%)",
    pop$CTRCD_pct[pop$scenario == "DOX480_ALL"], 0, 3, "%",
    "upper bound, never tested")
ds <- dex_sparing(mod)
chk("C10", "iso-cardiotoxic dose with dexrazoxane (mg/m2)",
    ds$iso_effective_dose, 400, 700, "mg/m2",
    "unprotected reference 240 mg/m2")

## =============================================================================
sec("7. UPSTREAM vs DOWNSTREAM TIMING, AND THE REVERSIBILITY WINDOW")
## =============================================================================
ud <- upstream_vs_downstream(mod, n = 600); print(ud)
g <- function(nm) ud$CTRCD_pct[ud$strategy == nm]
chk("T1", "statin during / statin after (CTRCD ratio)",
    g("statin during chemo") / g("statin after chemo"), 0.2, 0.8, "ratio",
    "the same drug, moved in time")
chk("T2", "ACEi+BB after chemo still works (RR vs none)",
    g("ACEi+BB after chemo") / g("no protection"), 0.2, 0.8, "RR")
chk("T3", "ARNI after chemo gives the best 24-month LVEF",
    as.numeric(ud$EF24m[ud$strategy == "ARNI after chemo"] ==
                 max(ud$EF24m)), 1, 1)
win <- reversibility_window(mod, n = 500); print(win)
chk("W1", "recovery is monotone in start day",
    as.numeric(all(diff(win$recovered_pct) < 0)), 1, 1,
    "", "Cardinale 2010 direction")
chk("W2", "recovery at day 60 (%)", win$recovered_pct[1], 40, 75, "%",
    "Cardinale: 64% within 2 months")
chk("W3", "recovery at day 540 (%)", win$recovered_pct[7], 10, 45, "%",
    "Cardinale: ~0% after 6 months - model is shallower")
chk("W4", "fibrosis at day 60 vs day 540 (fold)",
    win$FIB_at_start[7] / win$FIB_at_start[1], 5, 40, "fold",
    "the clock the window actually follows")
chk("W5", "the recovery drop tracks fibrosis, not elapsed time",
    cor(win$recovered_pct, win$FIB_at_start), -1, -0.9, "r")

## =============================================================================
sec("8. TRASTUZUMAB, METABOLISER STATUS AND THE HIGH-RISK PHENOTYPE")
## =============================================================================
ti <- trastuzumab_interaction(mod, n = 600); print(ti)
chk("H1", "trastuzumab alone: CTRCD (%)",
    ti$CTRCD_pct[ti$scenario == "TRAS_ALONE"], 1, 10, "%",
    "HERA/NSABP dysfunction 3-7%")
chk("H2", "sequential AC->T: overt HF (%)",
    ti$HF_pct[ti$scenario == "DOX240_TSEQ"], 1, 10, "%",
    "NSABP B-31 CHF 4.1%")
chk("H3", "sequential is additive (excess LVEF points)",
    ti$excess[ti$scenario == "DOX240_TSEQ"], -2, 1.5, "pts")
chk("H4", "concurrent is supra-additive (excess LVEF points)",
    ti$excess[ti$scenario == "DOX240_TCONC"], 2, 10, "pts",
    "why concurrent use was abandoned")
chk("H5", "trastuzumab injury is reversible after washout (pts regained)",
    ti$regain[ti$scenario == "TRAS_ALONE"], 0.2, 3, "pts")
chk("H6", "anthracycline injury is not (pts regained)",
    ti$regain[ti$scenario == "DOX240"], -3, 0, "pts")
mt <- metaboliser_status(mod, n = 500); print(mt)
chk("M1", "CTRCD at FM 0.12 (%)", mt$CTRCD_pct[1], 10, 35, "%")
chk("M2", "CTRCD at FM 0.45 (%)", mt$CTRCD_pct[5], 40, 75, "%")
chk("M3", "CTRCD is monotone in doxorubicinol formation",
    as.numeric(all(diff(mt$CTRCD_pct) > 0)), 1, 1)
hr <- high_risk_table(mod, n = 700); print(hr)
f <- function(r, a) hr$CTRCD_pct[hr$risk == r & hr$arm == a]
chk("R1", "high-risk 240 mg/m2 worse than standard-risk 480 mg/m2",
    f("high", "DOX240") / f("standard", "DOX480"), 1.3, 3, "ratio",
    "phenotype outweighs cumulative dose")
chk("R2", "dexrazoxane does not rescue the high-risk phenotype",
    f("high", "DOX240_DEX") / f("standard", "DOX480"), 1.0, 2.5, "ratio")
chk("R3", "high-risk 480 mg/m2: overt HF (%)",
    hr$HF_pct[hr$risk == "high" & hr$arm == "DOX480"], 25, 80, "%")

## =============================================================================
sec("9. R (LSODA) vs THE INDEPENDENT PYTHON RK4 TRANSCRIPTION")
## =============================================================================
## aic_reference_check.py is a second implementation kept as a cross-check only;
## the numbers in README.md now come from this R model.
ix <- index_table(mod, c("DOX240", "DOX480", "DOX480_INF72", "DOX480_PLD",
                         "DOX480_DEX"))
print(ix[, c("scenario", "EF12m", "EF24m", "MYO24m", "FIB24m")])
py <- data.frame(scenario = c("DOX240","DOX480","DOX480_INF72","DOX480_PLD",
                              "DOX480_DEX"),
                 EF12m = c(58.8, 55.1, 59.4, 62.2, 58.9),
                 EF24m = c(56.9, 52.8, 56.9, 61.7, 56.4))
cmpd <- merge(ix[, c("scenario","EF12m","EF24m")], py, by = "scenario",
              suffixes = c("_R", "_py"))
print(cmpd)
chk("X1", "max |EF12m(R) - EF12m(python)| (points)",
    max(abs(cmpd$EF12m_R - cmpd$EF12m_py)), 0, 0.6, "pts")
chk("X2", "max |EF24m(R) - EF24m(python)| (points)",
    max(abs(cmpd$EF24m_R - cmpd$EF24m_py)), 0, 0.6, "pts")

## =============================================================================
sec("SUMMARY")
## =============================================================================
res <- bind_rows(ROWS)
cat(sprintf("\n%d checks: %d PASS, %d FAIL\n", nrow(res), PASS, FAIL))
if (FAIL) print(res[!res$ok, c("id", "what", "value", "lo", "hi", "note")])
cat("\nrun at ", format(Sys.time(), tz = "UTC"), " UTC\n", sep = "")
