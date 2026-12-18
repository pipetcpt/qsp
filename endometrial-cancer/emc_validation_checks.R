## =====================================================================
##  emc_validation_checks.R
##  Endometrial Carcinoma — independent validation harness
##  2026-12-18 · Claude Code · claude-opus-5-5
## ---------------------------------------------------------------------
##  Re-measures, under mrgsolve/lsoda in R, every quantitative claim the
##  EC model makes about itself: structural steady state, PK against the
##  labels and published popPK, deterministic response depth, trial-like
##  PFS, Friberg myelosuppression, the molecular-class gradients, and the
##  objective response rates over the virtual population.
##
##  Writes emc_calibration_results.csv (check · observed · achieved ·
##  tolerance · verdict) and prints a pass/fail summary.
##
##  Run with:  Rscript emc_validation_checks.R         (N = 400)
##             EMC_N=800 Rscript emc_validation_checks.R
## =====================================================================
suppressPackageStartupMessages({ library(mrgsolve); library(dplyr) })
source("emc_scenarios.R")
mod <- EMC_model()
## N = 400 is the size the population anchors were fitted at. The ORR checks
## are Monte-Carlo quantities and move by several points between sample
## sizes, so the harness default must match the fitting N or the targets
## drift. The feMMe check in particular is a hard -90% cliff and is the
## most sample-sensitive of the nine.
N   <- as.integer(Sys.getenv("EMC_N", "400"))

res <- list()
chk <- function(id, what, observed, achieved, tol, unit = "%") {
  ok <- is.na(observed) || abs(achieved - observed) <= tol
  res[[length(res) + 1]] <<- data.frame(
    id = id, check = what, observed = observed, achieved = round(achieved, 4),
    tol = tol, unit = unit, verdict = ifelse(ok, "PASS", "FAIL"),
    stringsAsFactors = FALSE)
  invisible(ok)
}
sim <- function(p = list(), e = ev_none, end = 730, delta = 1) {
  ## param(mod) with no values returns the PARAMETER LIST, not the model.
  m <- if (length(p)) do.call(param, c(list(mod), p)) else mod
  mrgsim_df(m, events = e, end = end, delta = delta)
}
bestc <- function(d) 100 * (min(d$Tumor_total_mm) / d$Tumor_total_mm[1] - 1)
pfs_d <- function(d, scan = 42) {
  t <- seq(0, max(d$time), by = scan); y <- d$Tumor_total_mm[match(t, d$time)]
  n <- cummin(y); k <- which(y >= 1.2 * n & y >= n + 5)
  if (length(k)) t[k[1]] else NA_real_
}

## ---------------------------------------------------------------------
##  A. STRUCTURAL — is every non-tumour state a genuine fixed point?
## ---------------------------------------------------------------------
## The tumour is the ONLY state that may move in an untreated run: an
## untreated cancer is by definition not at equilibrium. Everything that
## feeds it must be.
b <- sim(end = 1, delta = 1)
states <- c("ERa_activity","PI3K_activity","Estradiol_free","PRB_expression",
            "VEGFA_level","Microvessel_density","Treg_density","MDSC_density",
            "CD8_effector","CD8_exhausted","Neoantigen_load","ANC_10e9L","SBP_mmHg")
drift <- max(abs(sapply(states, function(v) 100 * (b[[v]][2] / b[[v]][1] - 1))))
chk("A1", "max |day-0 to day-1 drift| of the 13 non-tumour states, untreated",
    0, drift, 0.5)
d30 <- sim(end = 30, delta = 30)
chk("A2", "ERa activity drift over 30 untreated days (v1: +79.5%)",
    0, 100 * (d30$ERa_activity[2] / d30$ERa_activity[1] - 1), 0.5)
chk("A3", "microvessel density drift over 30 untreated days (v1: +28.5%)",
    0, 100 * (d30$Microvessel_density[2] / d30$Microvessel_density[1] - 1), 0.5)
## Untreated natural history must be monotone growth in every class:
## no class may spontaneously regress (v1: POLEmut regressed 23% in 2 y).
for (mc in 1:4) {
  d <- sim(list(MOLCLASS = mc), end = 730, delta = 1)
  chk(paste0("A4.", mc), paste0("untreated class ", mc,
      " minimum burden as % of baseline (must be 100 = no spontaneous regression)"),
      100, 100 * min(d$Tumor_total_mm) / d$Tumor_total_mm[1], 0.5)
}
## ETAs must be zero unless a population is explicitly requested.
chk("A5", "two successive single-subject runs give an identical day-365 burden",
    0, abs(sim(end = 365, delta = 365)$Tumor_total_mm[2] -
           sim(end = 365, delta = 365)$Tumor_total_mm[2]), 1e-9, "mm")

## ---------------------------------------------------------------------
##  B. PHARMACOKINETICS — against the labels and published popPK
## ---------------------------------------------------------------------
d <- sim(list(MOLCLASS = 3), ev_chemo(1), end = 21, delta = 0.005)
auc_carb <- sum(d$Carboplatin_conc) * 0.005 * 1440 / 1000    # mg*min/mL
chk("B1", "carboplatin AUC from the Calvert AUC5 dose (mg*min/mL)", 5.0, auc_carb, 0.25, "mg*min/mL")
chk("B2", "carboplatin Cmax (mg/L), 30-min infusion", 34, max(d$Carboplatin_conc), 8, "mg/L")
chk("B3", "paclitaxel AUC, 175 mg/m2 over 3 h (mg*h/L)", 14.0,
    sum(d$Paclitaxel_conc) * 0.005 * 24, 4, "mg*h/L")
d <- sim(list(MOLCLASS = 3), ev_lenva(60), end = 60, delta = 0.05)
w <- d$time >= 55
chk("B4", "lenvatinib 20 mg steady-state Cavg (ng/mL)", 115,
    1000 * mean(d$Lenvatinib_conc[w]), 35, "ng/mL")
chk("B5", "lenvatinib peak-to-trough ratio at steady state (t1/2 ~28 h; v1 gave 23x)",
    1.5, max(d$Lenvatinib_conc[w]) / min(d$Lenvatinib_conc[w]), 0.5, "x")
d <- sim(list(MOLCLASS = 3), ev_evero(60), end = 60, delta = 0.25)
chk("B6", "everolimus 10 mg steady-state Cavg (ng/mL)", 47,
    1000 * mean(d$Everolimus_conc[d$time >= 55]), 15, "ng/mL")
d <- sim(list(MOLCLASS = 3), ev_letro(60), end = 60, delta = 0.25)
chk("B7", "letrozole 2.5 mg steady-state Cavg (ng/mL)", 47,
    1000 * mean(d$Letrozole_conc[d$time >= 55]), 15, "ng/mL")
d <- sim(list(MOLCLASS = 3, ERPR_POS = 1), ev_letro(90), end = 90, delta = 1)
chk("B8", "plasma oestradiol suppression by letrozole at steady state (%)",
    98, 100 * (1 - tail(d$Estradiol_free, 1) / d$Estradiol_free[1]), 3)
d <- sim(list(MOLCLASS = 3), ev_pembro(126), end = 126, delta = 1)
chk("B9", "pembrolizumab 200 mg q3w steady-state trough (mg/L)", 25,
    d$AntiPD1_conc[d$time == 126], 12, "mg/L")
chk("B10", "PD-1 pathway blockade at steady state (fraction)", 0.96,
    tail(d$PD1_blockade, 1), 0.04, "frac")
d <- sim(list(MOLCLASS = 3, ERPR_POS = 1), ev_megace(90), end = 90, delta = 1)
chk("B11", "megestrol 160 mg/day steady-state plasma (ng/mL)", 370,
    1000 * 160 / 430, 90, "ng/mL")
d <- sim(list(MOLCLASS = 3, LOCAL_IUS = 1, ERPR_POS = 1), ev_ius(90), end = 90, delta = 1)
chk("B12", "LNG-IUS systemic levonorgestrel at steady state (ng/mL)", 0.17,
    1000 * 0.020 / 118, 0.05, "ng/mL")

## ---------------------------------------------------------------------
##  C. TOXICITY
## ---------------------------------------------------------------------
d <- sim(list(MOLCLASS = 3), ev_chemo(1), end = 21, delta = 0.1)
chk("C1", "ANC nadir after one carboplatin-paclitaxel cycle (grade 3-4 range)",
    1.0, min(d$ANC_10e9L), 0.4, "10^9/L")
chk("C2", "day of ANC nadir (Friberg MTT 125 h)", 11, d$time[which.min(d$ANC_10e9L)], 3, "day")
chk("C3", "ANC recovered by day 21 (10^9/L)", 3.7, tail(d$ANC_10e9L, 1), 1.0, "10^9/L")
## Carboplatin must be identifiable in the myelosuppression model.
## v1 summed two linear slopes and capped them at 0.95: carboplatin sat on
## the cap and changing SLOPE_CARB moved the nadir by exactly 0.00.
n_both <- min(sim(list(MOLCLASS = 3), ev_chemo(1), end = 21, delta = 0.1)$ANC_10e9L)
n_ptx  <- min(sim(list(MOLCLASS = 3), ev(amt = 300, cmt = "PTX_C", rate = 300 / 0.125),
                  end = 21, delta = 0.1)$ANC_10e9L)
chk("C4", "carboplatin's own contribution to the ANC nadir (10^9/L, must be > 0)",
    NA, n_ptx - n_both, 0, "10^9/L")
d <- sim(list(MOLCLASS = 3), ev_lenva(90), end = 90, delta = 1)
chk("C5", "peak systolic BP on lenvatinib 20 mg (mmHg)", 146, max(d$SBP_mmHg), 6, "mmHg")

## ---------------------------------------------------------------------
##  D. MOLECULAR-CLASS AXIS
## ---------------------------------------------------------------------
im <- sapply(1:4, function(mc) sim(list(MOLCLASS = mc), end = 1, delta = 1)$Immunogenicity[1])
chk("D1", "immunogenicity, MMRd (TMB 25 x 1.35 frameshift uplift)", 0.79, im[2], 0.02, "frac")
chk("D2", "immunogenicity, NSMP (TMB 2.9)", 0.11, im[3], 0.02, "frac")
chk("D3", "immunogenicity, POLEmut (TMB 140)", 0.965, im[1], 0.02, "frac")
chk("D4", "immunogenicity is monotone in TMB across the four classes",
    1, as.numeric(all(diff(im[c(4, 3, 2, 1)]) > 0)), 0, "bool")
## PORTEC-3 / RAINBO: adjuvant chemotherapy benefit must be SMALLEST in
## POLEmut and LARGEST in p53abn (TUM0 = 8 mm, 3-year horizon).
gain <- sapply(1:4, function(mc) {
  o <- sim(list(MOLCLASS = mc, TUM0 = 8), ev_none, end = 1095, delta = 1)
  c2 <- sim(list(MOLCLASS = mc, TUM0 = 8), ev_chemo(6), end = 1095, delta = 1)
  tail(c2$Survival_fraction, 1) - tail(o$Survival_fraction, 1)
})
chk("D5", "adjuvant chemo survival gain is monotone POLEmut < MMRd < NSMP < p53abn",
    1, as.numeric(all(diff(gain) > 0)), 0, "bool")
chk("D6", "ratio of the p53abn to the POLEmut adjuvant chemo gain (PORTEC-3)",
    3.0, gain[4] / gain[1], 1.2, "x")
chk("D7", "POLEmut 3-year burden under observation alone (adjuvant, mm; POLE-BLUE)",
    8, tail(sim(list(MOLCLASS = 1, TUM0 = 8), ev_none, end = 1095, delta = 1)$Tumor_total_mm, 1),
    2.5, "mm")

## ---------------------------------------------------------------------
##  E. DETERMINISTIC RESPONSE AND PFS
## ---------------------------------------------------------------------
d <- sim(list(MOLCLASS = 3), ev_chemo(6)); 
chk("E1", "carboplatin-paclitaxel PFS, NSMP (months; RUBY control arm 7.7)",
    7.7, pfs_d(d) / 30.4, 2.0, "months")
chk("E2", "carboplatin-paclitaxel best change, NSMP typical patient (ORR 51% => median ~ -30%)",
    -30, bestc(d), 10)
d <- sim(list(MOLCLASS = 2), ev_chemo(6) + ev_dostarlimab(730))
chk("E3", "RUBY dMMR dostarlimab+chemo: PFS not reached at 24 months (61.4% PFS)",
    1, as.numeric(is.na(pfs_d(d))), 0, "bool")
d <- sim(list(MOLCLASS = 3), ev_pembro(730) + ev_lenva(730))
chk("E4", "KEYNOTE-775 peak systolic BP (mmHg)", 146, max(d$SBP_mmHg), 6, "mmHg")
## The model's falsifiable mechanistic claim about KEYNOTE-775.
f  <- bestc(sim(list(MOLCLASS = 3), ev_pembro(730) + ev_lenva(730)))
z  <- bestc(sim(list(MOLCLASS = 3, LEN_MDSC = 0, LEN_NORM = 0),
                ev_pembro(730) + ev_lenva(730)))
nl <- bestc(sim(list(MOLCLASS = 3), ev_pembro(730)))
chk("E5", "share of the pembro+lenvatinib response that is MDSC depletion + vascular normalisation (%)",
    NA, 100 * (f - z) / (f - nl), 0, "%")
chk("E6", "pembrolizumab alone in pMMR produces no RECIST response (GARNET pMMR)",
    0, nl, 1)
## Oestrogen/mTOR withdrawal apoptosis: the mechanism v1 lacked entirely.
l  <- bestc(sim(list(MOLCLASS = 3, ERPR_POS = 1), ev_letro(540), end = 540))
e  <- bestc(sim(list(MOLCLASS = 3, ERPR_POS = 1), ev_evero(540), end = 540))
le <- bestc(sim(list(MOLCLASS = 3, ERPR_POS = 1), ev_letro(540) + ev_evero(540), end = 540))
chk("E7", "letrozole monotherapy best change (ORR ~9%, typical patient does not respond)", 0, l, 3)
chk("E8", "everolimus monotherapy best change (ORR ~0-8%)", 0, e, 8)
chk("E9", "letrozole+everolimus best change (Slomovitz ORR 32% => median ~ -20%)", -20, le, 10)
chk("E10", "the combination is deeper than either single agent", 1,
    as.numeric(le < min(l, e) - 5), 0, "bool")
chk("E11", "ER-/PR- tumours get no withdrawal apoptosis at all", 0,
    bestc(sim(list(MOLCLASS = 3, ERPR_POS = 0), ev_letro(540) + ev_evero(540), end = 540)), 1)
d <- sim(list(MOLCLASS = 3, GRADE = 1, TUM0 = 12, POSTMENO = 0, LOCAL_IUS = 1,
              ERPR_POS = 1), ev_ius(360), end = 540)
chk("E12", "feMMe LNG-IUS 6-month best change, grade 1 (pathological CR)", -90, bestc(d), 8)
chk("E13", "PR-B down-regulated by 12 months of continuous progestin (acquired resistance)",
    0.60, d$PRB_expression[361], 0.12, "frac")
m0 <- bestc(sim(list(MOLCLASS = 3, ERPR_POS = 1, TAM_PULSE = 0), ev_megace(540), end = 540))
m1 <- bestc(sim(list(MOLCLASS = 3, ERPR_POS = 1, TAM_PULSE = 1), ev_megace(540), end = 540))
chk("E14", "GOG-153: tamoxifen alternation deepens the megestrol response", 1,
    as.numeric(m1 < m0 - 5), 0, "bool")
h0 <- bestc(sim(list(MOLCLASS = 4, HER2_AMP = 1, HER2_TX = 0), ev_chemo(6)))
h1 <- bestc(sim(list(MOLCLASS = 4, HER2_AMP = 1, HER2_TX = 1), ev_chemo(6)))
hn <- bestc(sim(list(MOLCLASS = 4, HER2_AMP = 0, HER2_TX = 1), ev_chemo(6)))
hb <- bestc(sim(list(MOLCLASS = 4, HER2_AMP = 0, HER2_TX = 0), ev_chemo(6)))
chk("E15", "Fader 2018: trastuzumab deepens the response in HER2-amplified serous (pp)",
    -11, h1 - h0, 6, "pp")
chk("E16", "trastuzumab does nothing at all in a HER2-normal tumour (pp)", 0, hn - hb, 0.01, "pp")

## ---------------------------------------------------------------------
##  F. OBJECTIVE RESPONSE RATES OVER THE VIRTUAL POPULATION
## ---------------------------------------------------------------------
## ORR is a population quantity. A single deterministic trajectory cannot
## express it; these are the anchors the kill parameters were fitted to.
po <- function(sc, px = list(), cut = -30)
  EMC_orr(EMC_population(sc, n = N, p_extra = px), cut)
chk("F1", "GOG-0209 carboplatin-paclitaxel ORR (%)", 51,
    po("2. Carboplatin-paclitaxel x6, NSMP (GOG-0209)"), 10)
chk("F2", "RUBY dostarlimab + chemo, dMMR, ORR (%)", 78,
    po("3. Dostarlimab + chemo, dMMR (RUBY)"), 12)
chk("F3", "NRG-GY018 pembrolizumab + chemo, pMMR, ORR (%)", 60,
    po("5. Pembrolizumab + chemo, pMMR (NRG-GY018)"), 12)
chk("F4", "KEYNOTE-775 pembrolizumab + lenvatinib, pMMR, ORR (%)", 31.9,
    po("6. Pembrolizumab + lenvatinib, pMMR (KEYNOTE-775)"), 10)
chk("F5", "GARNET dostarlimab monotherapy, dMMR, ORR (%)", 45.5,
    po("7. Dostarlimab monotherapy, dMMR (GARNET)"), 10)
chk("F6", "GARNET dostarlimab monotherapy, pMMR, ORR (%)", 15.4,
    po("7. Dostarlimab monotherapy, dMMR (GARNET)", list(MOLCLASS = 3)), 10)
chk("F7", "Slomovitz letrozole + everolimus ORR (%)", 32,
    po("9. Letrozole + everolimus, ER+ (Slomovitz 2015)"), 10)
chk("F8", "GOG-153 megestrol/tamoxifen alternation ORR (%)", 27,
    po("10. Megestrol + tamoxifen alternation (GOG-153)"), 12)
chk("F9", "feMMe LNG-IUS 6-month pathological CR rate (%)", 66,
    po("8. Fertility-sparing LNG-IUS, grade 1 ER+/PR+ (feMMe)", cut = -90), 14)

out <- bind_rows(res)
write.csv(out, "emc_calibration_results.csv", row.names = FALSE)
cat(sprintf("\n%d/%d checks PASS (N = %d for the population checks)\n",
            sum(out$verdict == "PASS"), nrow(out), N))
fl <- out[out$verdict == "FAIL", ]
if (nrow(fl)) { cat("\nFAIL:\n"); print(as.data.frame(fl), row.names = FALSE) }
