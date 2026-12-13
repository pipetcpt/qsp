## =============================================================================
##  blca_validation.R — calibration and validation checks for blca_mrgsolve_model.R (v2.0)
##  Run from bladder-cancer/:  Rscript blca_validation.R > blca_validation_output.txt
##  Writes blca_calibration.csv (one row per check).
##
##  Fitted parameters were fitted in blca_fit.R on a TRAINING population (seed 11).
##  All checks below use an independent VALIDATION population (seed 2026, n = 400).
##  Check types: structural | pk | fitted | held-out | falsifier
## =============================================================================
if (!exists("blca")) source("blca_mrgsolve_model.R")
t_start <- Sys.time()
res <- list()
add <- function(id, type, check, model, lo, hi, source) {
  res[[length(res) + 1]] <<- data.frame(id = id, type = type, check = check,
    model = signif(model, 4), lo = lo, hi = hi, pass = is.finite(model) && model >= lo && model <= hi,
    source = source, stringsAsFactors = FALSE)
  cat(sprintf("%-4s %-10s %-80s %10.4g [%g, %g] %s\n", id, type, substr(check, 1, 80), model, lo, hi,
              ifelse(is.finite(model) && model >= lo && model <= hi, "PASS", "MISS")))
}
N <- 400; SEED <- 2026
half_life <- function(t, c, from, to) { k <- t >= from & t <= to & c > 0; -log(2) / coef(lm(log(c[k]) ~ t[k]))[2] }
sim1 <- function(d, end, delta, par = list()) {
  d$ID <- 1; m <- if (length(par)) param(blca, par) else blca
  as.data.frame(mrgsim(m, data = d[order(d$time), ], end = end, delta = delta, obsonly = TRUE))
}

## ------------------------------------------------------------------ structural
r <- blca_run("none", days = 730, param = list(KG = 0))
st <- c("TS", "TR", "CTL", "IFN", "PDL1", "TSUP", "NAD", "PROL", "CIRC", "PO4")
add("S1", "structural", "No drug, KG = 0: max relative drift of 10 disease/toxicity states over 2 y",
    max(abs(unlist(r[nrow(r), st]) / unlist(r[1, st]) - 1)), 0, 1e-9, "internal")
nas <- 0; neg <- 0
for (k in blca_regimens$key) for (fg in 0:1) {
  x <- blca_run(k, days = 730, delta = 1, param = list(FGFR = fg, KG = 0.02, IMMG = 3))
  m <- as.matrix(x[, names(init(blca))]); nas <- nas + sum(!is.finite(m)); neg <- min(neg, min(m))
}
add("S2", "structural", "12 regimens x FGFR 0/1, extreme patient (KG 0.02, IMMG 3), 2 y: non-finite values", nas, 0, 0, "internal")
add("S3", "structural", "Same runs: most negative state value", neg, -1e-6, 0, "internal")
r <- sim1(blca_dose("PEM1", 200, 0, 0.5 / 24), 1500, 0.05)
add("S4", "structural", "Pembrolizumab 200 mg: AUC x CL / dose (mass balance)",
    sum(r$CPEM) * 0.05 * 0.22 / 200, 0.98, 1.02, "internal")
r <- blca_run("none", days = 365)
add("S5", "structural", "Untreated typical patient: SLD change at 12 weeks (%), progression expected",
    r$SLDCHG[r$time == 84], 15, 40, "natural history; RECIST PD = +20 %")

## ------------------------------------------------------------------ PK
r <- sim1(blca_dose("PEM1", 200, 0, 0.5 / 24), 150, 0.25)
add("P1", "pk", "Pembrolizumab terminal half-life (d)", half_life(r$time, r$CPEM, 60, 150), 20, 28,
    "Ahamadi 2017 (PMID 27863186): t1/2 ~ 22-26 d")
r <- sim1(blca_dose("PEM1", 200, seq(0, 420, 21), 0.5 / 24), 441, 0.25)
add("P2", "pk", "Pembrolizumab 200 mg q3w steady-state trough (ug/mL)", r$CPEM[r$time == 440.75], 20, 35,
    "Ahamadi 2017; KEYNOTE-045 exposure")
r <- sim1(blca_dose("ATZ1", 1200, 0, 1 / 24), 150, 0.25)
add("P3", "pk", "Atezolizumab terminal half-life (d)", half_life(r$time, r$CATZ, 60, 150), 22, 32,
    "Stroh 2017 (PMID 27981577): t1/2 27 d")
r <- sim1(blca_dose("ERDG", 8, 0:59), 60, 1 / 24); w <- r$time > 59 & r$time <= 60
add("P4", "pk", "Erdafitinib 8 mg QD steady-state AUCtau (ng.h/mL)", sum(r$CERD[w]), 23400, 35100,
    "Erdafitinib label: 29,268 ng.h/mL (+/-20 %)")
r <- sim1(blca_dose("ERDG", 8, 0), 20, 1 / 24)
add("P5", "pk", "Erdafitinib half-life (h)", 24 * half_life(r$time, r$CERD, 5, 15), 50, 68, "label: 59 h")
r <- sim1(blca_dose("EV1", 93.75, c(0, 7, 14), 0.5 / 24), 28, 1 / 48)
add("P6", "pk", "Enfortumab vedotin 1.25 mg/kg: ADC Cmax (ug/mL)", max(r$CADC[r$time < 7]), 24, 32,
    "EV label / Zuo 2024 (PMID 39039635): 28 ug/mL")
add("P7", "pk", "EV cycle 1 ADC AUC0-28d (ug.d/mL)", sum(r$CADC) / 48, 95, 125, "EV label: 110 ug.d/mL")
add("P8", "pk", "EV cycle 1 MMAE Cmax (ng/mL) [fitted VMM]", max(r$CMMAE[r$time < 7]), 4.5, 6.5, "EV label: 5.5 ng/mL")
add("P9", "pk", "EV cycle 1 MMAE AUC0-28d (ng.d/mL)", sum(r$CMMAE) / 48, 70, 100, "EV label: 85 ng.d/mL")
r1 <- sim1(blca_dose("EV1", 93.75, 0, 0.5 / 24), 28, 1 / 48)
add("P10", "pk", "EV ADC apparent terminal half-life, days 3-10 (d) [fitted QEV]", half_life(r1$time, r1$CADC, 3, 10), 3.0, 4.2, "EV label: 3.6 d")
add("P11", "pk", "Free MMAE apparent half-life, days 4-12 (d)", half_life(r1$time, r1$CMMAE, 4, 12), 2.0, 3.2, "EV label: 2.6 d")
r <- sim1(blca_dose("GEM", 1900, 0, 0.5 / 24), 0.3, 1 / 1440)
add("P12", "pk", "Gemcitabine half-life after 30-min infusion (min)", 1440 * half_life(r$time, r$CGEM, 0.03, 0.2), 42, 94,
    "Gemcitabine label: 42-94 min")
r <- sim1(blca_dose("CIS", 133, 0, 1 / 24), 0.3, 1 / 1440)
add("P13", "pk", "Ultrafilterable cisplatin half-life (min)", 1440 * half_life(r$time, r$CCIS, 0.05, 0.2), 20, 50,
    "Urien 2004 (PMID 15151521); label 20-30 min")
r <- sim1(blca_dose("PEM1", 200, 0, 0.5 / 24), 21, 0.25)
add("P14", "pk", "PD-1 occupancy at day-21 trough after the first 200 mg dose (%)", 100 * r$ROPD1[r$time == 21], 90, 100,
    "Patnaik 2015: saturation >= 1 mg/kg")

## ------------------------------------------------------------------ virtual trials (validation population)
TR <- list()
trial <- function(key, line, fgfr = 0, days = 1825) {
  nm <- paste(key, line, fgfr, sep = "_")
  if (is.null(TR[[nm]])) TR[[nm]] <<- blca_trial(key, N, line, fgfr, days, SEED)
  TR[[nm]]
}
sm <- function(...) attr(trial(...), "summary")

add("C1", "fitted", "KEYNOTE-045 pembrolizumab (2L) ORR %", sm("pembro", 2)["ORR"], 16.4, 26.5, "Bellmunt 2017 (PMID 28212060): 21.1 %")
add("C2", "fitted", "von der Maase GC q4w ORR %", sm("gc_q4w", 1)["ORR"], 44, 55, "von der Maase 2000 (PMID 11001674): 49.4 %")
add("C3", "fitted", "EV-301 enfortumab vedotin (3L) ORR %", sm("ev", 3)["ORR"], 34.8, 46.7, "Powles 2021 (PMID 33577729): 40.6 %")
add("C4", "fitted", "BLC2001 erdafitinib (FGFR-altered) ORR %", sm("erda", 2, 1)["ORR"], 31, 50, "Loriot 2019 (PMID 31340094): 40 %")
add("C5", "fitted", "EV-302 EV + pembrolizumab (1L) ORR %", sm("ev_pembro", 1)["ORR"], 63, 72, "Powles 2024 (PMID 38446675): 67.7 %")
add("C7", "fitted", "von der Maase GC median TTP (mo)", sm("gc_q4w", 1)["mPFS_mo"], 6.3, 8.5, "von der Maase 2000: 7.4 mo")
add("C9", "fitted", "von der Maase GC grade 3/4 neutropenia %", sm("gc_q4w", 1)["G34neut"], 60, 80, "von der Maase 2000: 71 %")
add("C10", "fitted", "von der Maase GC median OS (mo)", sm("gc_q4w", 1)["mOS_mo"], 12.3, 15.3, "von der Maase 2000: 13.8 mo")
add("C11", "fitted", "KEYNOTE-045 pembrolizumab median OS (mo)", sm("pembro", 2)["mOS_mo"], 8.0, 12.3, "Bellmunt 2017: 10.3 mo")

add("H1", "held-out", "IMvigor210 cohort 2 atezolizumab (2L) ORR %", sm("atezo", 2)["ORR"], 11, 20, "Rosenberg 2016 (PMID 26952546): 15 % (11-20)")
add("H2", "held-out", "IMvigor210 cohort 1 atezolizumab (1L cis-ineligible) ORR %", sm("atezo", 1)["ORR"], 16, 31, "Balar 2017 (PMID 27939400): 23 % (16-31)")
add("H3", "held-out", "IMvigor211 atezolizumab (2L) median OS (mo)", sm("atezo", 2)["mOS_mo"], 8.6, 13.0, "Powles 2018 (PMID 29268948): 11.1 mo")
add("H4", "held-out", "IMvigor210 cohort 2 atezolizumab median OS (mo)", sm("atezo", 2)["mOS_mo"], 6.6, 9.3, "Rosenberg 2016: 7.9 mo (6.6-9.3)")
add("H5", "held-out", "KEYNOTE-045 pembrolizumab CR %", sm("pembro", 2)["CR"], 4, 11, "Bellmunt 2017: 7 %")
add("H6", "held-out", "KEYNOTE-045 pembrolizumab median PFS (mo)", sm("pembro", 2)["mPFS_mo"], 1.8, 2.6, "Bellmunt 2017: 2.1 mo")
add("H7", "held-out", "von der Maase GC CR %", sm("gc_q4w", 1)["CR"], 8, 17, "von der Maase 2000: 12.2 %")
add("H8", "held-out", "GC 5-year OS %", 100 * mean(trial("gc_q4w", 1)$os > 1826), 8, 18, "von der Maase 2005 (PMID 16034041): 13.0 %")
add("H9", "held-out", "EV-301 EV median OS (mo)", sm("ev", 3)["mOS_mo"], 10.6, 15.2, "Powles 2021: 12.88 mo")
add("H10", "held-out", "EV-301 EV median PFS (mo)", sm("ev", 3)["mPFS_mo"], 4.5, 6.5, "Powles 2021: 5.55 mo")
add("H11", "held-out", "BLC2001 erdafitinib median PFS (mo)", sm("erda", 2, 1)["mPFS_mo"], 4.2, 6.0, "Loriot 2019: 5.5 mo")
add("H12", "held-out", "BLC2001 erdafitinib median OS (mo)", sm("erda", 2, 1)["mOS_mo"], 9.8, 16.4, "Loriot 2019: 13.8 mo")
add("H13", "held-out", "Erdafitinib: patients with phosphate > 4.5 mg/dL (%)", 100 * mean(trial("erda", 2, 1)$po4_max > 4.5), 65, 90,
    "Loriot 2019: hyperphosphataemia 77 %")
add("H14", "held-out", "EV-302 GC q3w (1L) ORR %", sm("gc_q3w", 1)["ORR"], 39, 50, "Powles 2024: 44.4 %")
add("H15", "held-out", "EV-302 EV + pembrolizumab median PFS (mo)", sm("ev_pembro", 1)["mPFS_mo"], 10.4, 16.6, "Powles 2024: 12.5 mo")
add("H16", "held-out", "EV-302 GC q3w median PFS (mo)", sm("gc_q3w", 1)["mPFS_mo"], 5.5, 7.5, "Powles 2024: 6.3 mo")
add("H17", "held-out", "EV-302 PFS hazard ratio EV+P vs GC", blca_hr(trial("ev_pembro", 1), trial("gc_q3w", 1), "pfs"), 0.38, 0.54, "Powles 2024: 0.45")
add("H18", "held-out", "EV-302 OS hazard ratio EV+P vs GC", blca_hr(trial("ev_pembro", 1), trial("gc_q3w", 1), "os"), 0.38, 0.58, "Powles 2024: 0.47")
add("H19", "held-out", "EV-302 EV + pembrolizumab median OS (mo)", sm("ev_pembro", 1)["mOS_mo"], 25.4, 40, "Powles 2024: 31.5 mo")
add("H20", "held-out", "EV-302 GC q3w median OS (mo)", sm("gc_q3w", 1)["mOS_mo"], 13.9, 18.3, "Powles 2024: 16.1 mo")
add("H21", "held-out", "Untreated (1L hazard) median OS (mo)", sm("none", 1)["mOS_mo"], 3, 8, "historical best supportive care, 4-6 mo")
add("H22", "held-out", "KEYNOTE-045 pembrolizumab 12-month OS %", sm("pembro", 2)["OS12"], 38, 50, "Bellmunt 2017: 43.9 %")

## NMIBC
NB <- 600
nm <- function(k, days = 3650 * 1.5) blca_nmibc_trial(k, NB, days, SEED)$t_rec
t0 <- nm("turbt_only", 730); ti <- nm("bcg_induction"); tm <- nm("bcg_maint")
add("C12", "fitted", "NMIBC TURBT alone: 1-year recurrence %", 100 * mean(t0 <= 365), 38, 61, "Sylvester 2006 (PMID 16442208): 38-61 % (intermediate/high-risk scores)")
add("C13", "fitted", "SWOG 8507 BCG induction only: median RFS from 3-month randomisation (mo)", blca_rfs_median(ti, 91), 30, 42, "Lamm 2000 (PMID 10737480): 35.7 mo")
add("H23", "held-out", "SWOG 8507 BCG induction + maintenance: median RFS (mo)", blca_rfs_median(tm, 91), 60, 95, "Lamm 2000: 76.8 mo")
add("H24", "held-out", "BCG induction vs TURBT alone: 1-year recurrence risk ratio", mean(ti <= 365) / mean(t0 <= 365), 0.3, 0.75,
    "Shelley 2000 Cochrane (PMID 11034738): BCG reduces recurrence vs TURBT alone")

## ------------------------------------------------------------------ falsifiers
add("F1", "falsifier", "Erdafitinib in FGFR-wild-type tumours: ORR %", sm("erda", 2, 0)["ORR"], 0, 3, "BLC2001 selected FGFR-altered only; no FGFR-independent kill expected")
add("F2", "falsifier", "Untreated arm: ORR %", sm("none", 2)["ORR"], 0, 0.5, "no spontaneous regression")
add("F3", "falsifier", "Pembrolizumab 400 mg q6w minus 200 mg q3w ORR (pp)", sm("pembro400q6w", 2)["ORR"] - sm("pembro", 2)["ORR"], -3, 3,
    "flat exposure-response of anti-PD-1 above saturation (Ahamadi 2017)")
add("F4", "falsifier", "Pembrolizumab (no chemo) grade 3/4 neutropenia %", sm("pembro", 2)["G34neut"], 0, 1, "KEYNOTE-045: not a myelotoxic drug")
## added by the 2026-12-13 cross-check (independent second build failed this falsifier)
add("F5", "falsifier", "KEYNOTE-361: OS HR GC+pembrolizumab vs GC (must not be strongly synergistic)",
    blca_hr(trial("gc_pembro", 1), trial("gc_q3w", 1), "os"), 0.75, 1.05, "Powles 2021 (PMID 34051178): 0.86, NS")
add("F6", "falsifier", "KEYNOTE-361: GC+pembrolizumab median PFS (mo)", sm("gc_pembro", 1)["mPFS_mo"], 5.8, 10.8,
    "Powles 2021 (PMID 34051178): 8.3 vs 7.1 mo")

out <- do.call(rbind, res)
write.csv(out, "blca_calibration.csv", row.names = FALSE)
cat("\nSummary by type:\n"); print(tapply(out$pass, out$type, function(x) sprintf("%d/%d", sum(x), length(x))))
cat(sprintf("TOTAL %d/%d checks pass\n", sum(out$pass), nrow(out)))
cat("Run time:", format(Sys.time() - t_start), "\n")
