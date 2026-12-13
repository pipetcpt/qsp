## =============================================================================
##  blca_validation.R — calibration and validation checks for
##  blca_mrgsolve_model.R (bladder cancer QSP v2.0)
##
##  Run from the bladder-cancer/ directory:
##    Rscript blca_validation.R > blca_validation_output.txt
##  Writes blca_calibration.csv (one row per check).
##
##  Check types
##    structural : fixed point, positivity, mass balance, dosing arithmetic
##    pk         : PK / target engagement against the cited source
##    fitted     : a parameter was tuned to this number (on virtual-population
##                 seed 7; this script re-evaluates on a different seed, 2026)
##    held-out   : not used in fitting
##    falsifier  : a published negative/null result the model must reproduce
##  Ranges for trial checks are the published 95 % CI where one exists,
##  otherwise the point estimate +/- a stated tolerance.
## =============================================================================

if (!exists("blca")) source("blca_mrgsolve_model.R")
suppressPackageStartupMessages(library(survival))

N    <- 400      # virtual patients per arm
SEED <- 2026     # differs from the calibration seed (7)
res  <- list()
add <- function(id, type, check, model, lo, hi, source) {
  res[[length(res) + 1]] <<- data.frame(id = id, type = type, check = check,
    model = signif(model, 4), lo = lo, hi = hi,
    pass = is.finite(model) && model >= lo && model <= hi,
    source = source, stringsAsFactors = FALSE)
  cat(sprintf("%-5s %-10s %-8s %10.4g  [%g, %g]  %s\n", id, type,
              if (is.finite(model) && model >= lo && model <= hi) "PASS" else "MISS",
              model, lo, hi, check))
}
pop_of <- function(setting, fgfr = NA, seed = SEED, n = N) blca_population(n, setting, fgfr = fgfr, seed = seed)
H <- 1825
smry <- function(e) blca_summary(e, H)
hr <- function(a, b, what = "os") blca_hr(a[[what]], b[[what]], H)
top30 <- function(pop) { x <- blca_pdl1_index(pop); x >= quantile(x, 0.7) }

## ------------------------------------------------------------------ structural
st <- c("TS", "TR", "TD", "TEFF", "IFNG", "PDL1", "TREG", "MDSC", "ANT", "CTD",
        "PHOS", "PROL", "TR1", "TR2", "TR3", "ANC", "BCGL", "BCGW", "INFL", "TH1", "FIELD")
r <- blca_run("none", list(KG = 0), days = 730)
add("S1", "structural", "No drug, KG = 0: max absolute drift of 21 disease/biomarker states over 2 y",
    max(abs(unlist(r[nrow(r), st]) - unlist(r[1, st]))), 0, 1e-9, "internal")
r <- blca_run("none", list(KG = 0.004), days = 30, delta = 0.1)
add("S2", "structural", "Untreated: initial net growth rate of SLD equals KG (ratio)",
    (log(r$SLDm[2]) - log(r$SLDm[1])) / 0.1 / 0.004, 0.99, 1.01, "internal")
neg <- 0; nas <- 0
for (setting in c("1L", "1L_inel", "2L", "3L")) {
  p0 <- pop_of(setting, n = 3, seed = 3)
  for (k in names(blca_regimens)) for (i in 1:3) {
    pr <- as.list(p0[i, .par_names]); pr$FGFR <- 1
    x <- blca_run(k, pr, days = 730, delta = 1)
    m <- as.matrix(x[, names(as.list(init(blca)))])
    neg <- min(neg, min(m)); nas <- nas + sum(!is.finite(m))
  }
}
add("S3", "structural", "12 regimens x 4 settings x 3 patients, 2 y: non-finite values", nas, 0, 0, "internal")
add("S4", "structural", "Same runs: most negative state value", neg, -1e-6, 0, "internal")
r <- blca_run(function(p, s) data.frame(time = 0, cmt = "PEMC", amt = 200, evid = 1), days = 1500, delta = 0.5)
add("S5", "structural", "Pembrolizumab 200 mg: AUC x CL / dose (mass balance)",
    sum(r$C_PEM[-1]) * 0.5 * 0.22 / 200, 0.98, 1.02, "internal")
r <- blca_run(function(p, s) data.frame(time = 0, cmt = "EVC", amt = 93.75, evid = 1), days = 200, delta = 0.01)
add("S6", "structural", "EV 93.75 mg: ADC AUC x CL / dose (mass balance)",
    sum(r$C_EV[-1]) * 0.01 * 2.64 / 93.75, 0.98, 1.02, "internal")
r <- blca_run(function(p, s) dose_gcarbo(1.9, 45, 4.5, cycles = 1), pars = list(GFR = 45), days = 5, delta = 0.001)
add("S7", "structural", "Carboplatin Calvert dose (CrCl 45, AUC 4.5): simulated AUC (mg.min/mL)",
    sum(r$C_CARB) * 0.001 * 1440 / 1000, 4.4, 4.6, "Calvert 1989 (PMID 2681557)")

## ------------------------------------------------------------------ PK
half <- function(t, c, from, to) { k <- t >= from & t <= to & c > 0; -log(2) / coef(lm(log(c[k]) ~ t[k]))[2] }
r <- blca_run("pembro", days = 400, delta = 0.25)
add("P1", "pk", "Pembrolizumab 200 mg q3w: steady-state trough (ug/mL)",
    r$C_PEM[r$time == 377.75], 15, 40, "plausibility range (assumption) for Ahamadi 2017 (PMID 27863186) parameters")
add("P2", "pk", "Pembrolizumab 200 mg q3w: tumour PD-1 occupancy at first trough (%)",
    100 * r$RO_PD1[r$time == 20.75], 75, 100, "Patnaik 2015 (PMID 25977344): blood RO saturates >= 1 mg/kg (tumour assumed 15 % of plasma)")
r <- blca_run(function(p, s) data.frame(time = 0, cmt = "PEMC", amt = 200, evid = 1), days = 300, delta = 0.5)
add("P3", "pk", "Pembrolizumab terminal t1/2 (d)", half(r$time, r$C_PEM, 100, 300), 20, 27, "Ahamadi 2017: ~22-26 d")
r <- blca_run(function(p, s) data.frame(time = 0, cmt = "ATZC", amt = 1200, evid = 1), days = 300, delta = 0.5)
add("P4", "pk", "Atezolizumab terminal t1/2 (d)", half(r$time, r$C_ATZ, 100, 300), 24, 30, "Stroh 2017 (PMID 27981577): 27 d")
add("P5", "pk", "Atezolizumab Vss (L)", 3.28 + 3.63, 6.5, 7.3, "Stroh 2017: 6.91 L")
r <- blca_run(function(p, s) data.frame(time = 0, cmt = "AVEC", amt = 800, evid = 1), days = 60, delta = 0.1)
add("P6", "pk", "Avelumab terminal t1/2 (d)", half(r$time, r$C_AVE, 20, 60), 5, 7.5, "Avelumab label / Wilkins 2019 (PMID 30980481): 6.1 d")
r <- blca_run(function(p, s) data.frame(time = 0, cmt = "EVC", amt = 1.25 * 75, evid = 1), days = 40, delta = 0.02)
add("P7", "pk", "Enfortumab vedotin 1.25 mg/kg: ADC Cmax (ug/mL)", max(r$C_EV), 24, 33, "Padcev label / Zuo 2024 (PMID 39039635): 28 ug/mL")
add("P8", "pk", "Enfortumab vedotin ADC terminal t1/2 (d)", half(r$time, r$C_EV, 10, 40), 3.0, 4.5, "Padcev label: 3.6 d")
add("P9", "pk", "Free MMAE Cmax after 1.25 mg/kg (ng/mL)", max(r$C_MMAE), 3.5, 7.5, "Padcev label: 5.5 ng/mL")
r <- blca_run("erda", days = 21, delta = 0.02)
w <- r$time >= 14 & r$time <= 15
add("P10", "pk", "Erdafitinib 8 mg QD day 14: Cmax (ng/mL)", max(r$C_ERD[w]), 1150, 1650, "Balversa label: 1,399 ng/mL")
add("P11", "pk", "Erdafitinib 8 mg QD day 14: Cmin (ng/mL)", min(r$C_ERD[w]), 750, 1150, "Balversa label: 936 ng/mL")
add("P12", "pk", "Erdafitinib day-14 serum phosphate (mg/dL) [fitted EPH]", r$PHOS[r$time == 14], 5.55, 5.75,
    "Dosne 2022 (PMID 34755484): 5.65-5.68 mg/dL on day 14")
add("P13", "pk", "Erdafitinib phosphate: day-14 value as % of day-21 value", 100 * (r$PHOS[r$time == 14] - 3.5) / (r$PHOS[r$time == 21] - 3.5),
    95, 101, "Dosne 2022: >95 % of maximal phosphate by day 14 (held out)")
add("P14", "pk", "Erdafitinib day 14: phosphate peak-to-trough fluctuation (mg/dL)", diff(range(r$PHOS[w])), 0, 0.1,
    "Dosne 2022: 5.68 vs 5.65 (held out)")
r <- blca_run(function(p, s) data.frame(time = 0, cmt = "GEM", amt = 1900, evid = 1), days = 0.5, delta = 0.001)
add("P15", "pk", "Gemcitabine t1/2 (min)", 24 * 60 * half(r$time, r$C_GEM, 0.01, 0.2), 42, 94, "Gemzar label / Abbruzzese 1991 (PMID 1999720): 42-94 min")

## neutropenia, GC q28 x 6 (daily resolution)
pop <- pop_of("1L")
d <- .build_data(pop, "gc", rep(168, N), 168)
s <- mrgsim_d(blca, d, end = 168, delta = 0.5, obsonly = TRUE, outvars = "ANC", carry_out = "ID") |> as.data.frame()
add("C1", "fitted", "GC q28: grade 3/4 neutropenia (ANC < 1.0) over 6 cycles (%)",
    100 * mean(tapply(s$ANC, s$ID, min) < 1.0), 64, 78, "von der Maase 2000 (PMID 11001674): 71 %")

## ------------------------------------------------------------------ 1L cisplatin-eligible
p1 <- pop_of("1L")
gem <- blca_trial(p1, "gem", H, 56)
add("C14", "fitted", "Single-agent gemcitabine 1L: ORR (%)", 100 * mean(gem$orr), 21, 35, "Stadler 1997 (PMID 9363871): 28 % (n = 39)")
add("H42", "held-out", "Single-agent gemcitabine 1L: median OS (mo)", smry(gem)[["mOS"]], 9, 16, "Stadler 1997: 54 weeks (12.4 mo)")
add("H43", "held-out", "Single-agent gemcitabine 1L: median PFS (mo)", smry(gem)[["mPFS"]], 3.2, 6.0, "Stadler 1997: 20 weeks (4.6 mo)")
gc  <- blca_trial(p1, "gc", H, 56)
add("C2", "fitted", "GC (q28): confirmed ORR (%)", 100 * mean(gc$orr), 44, 54, "von der Maase 2000: 49 %")
add("C3", "fitted", "GC (q28): median OS (mo)", smry(gc)[["mOS"]], 12.3, 15.3, "von der Maase 2000: 13.8 mo")
none <- blca_trial(p1, "none", H, 56)
add("H1", "held-out", "Untreated (BSC), 1L-like patients: median OS (mo)", smry(none)[["mOS"]], 4, 9,
    "historical untreated mUC ~4-6 mo (Sternberg-era BSC); assumption-level")

## EV-302 and JAVELIN Bladder 100 enrolled both cisplatin-eligible and
## -ineligible patients (~45 % received carboplatin): mix the two settings.
mixed_1L <- function(seed = SEED, frac_inel = 0.45) {
  a <- pop_of("1L", seed = seed); b <- pop_of("1L_inel", seed = seed + 1)
  set.seed(seed); k <- runif(N) < frac_inel
  a[k, setdiff(names(a), "ID")] <- b[k, setdiff(names(b), "ID")]
  a
}
## EV-302: EV+P vs platinum-gemcitabine (+ avelumab maintenance in ~32 %)
p302 <- mixed_1L()
p302$MAINT <- 0
chemo302 <- function(p, s) {
  d <- if (p$GFR >= 60) dose_gc_q21(p$BSA, stop = s) else dose_gcarbo(p$BSA, p$GFR, stop = s)
  if (p$MAINT == 1) d <- rbind(d, dose_avelumab(start = 147, stop = s))
  d
}
## first pass identifies non-progressors at the end of chemotherapy
c0 <- blca_trial(p302, chemo302, H, 63)
elig <- c0$ID[c0$pfs > 147]
set.seed(SEED); pick <- elig[runif(length(elig)) < min(1, 0.32 * N / length(elig))]
p302$MAINT[p302$ID %in% pick] <- 1
c302 <- blca_trial(p302, chemo302, H, 63)
evp  <- blca_trial(p302, "ev_pembro", H, 63)
add("H44", "held-out", "EV-302 chemotherapy arm: median PFS (mo)", smry(c302)[["mPFS"]], 5.5, 7.2, "Powles 2024 (PMID 38446675): 6.3 mo")
add("H2", "held-out", "EV-302 chemotherapy arm: median OS (mo)", smry(c302)[["mOS"]], 13.9, 18.3, "Powles 2024: 16.1 (13.9-18.3)")
add("H3", "held-out", "EV-302 EV+pembrolizumab: confirmed ORR (%)", 100 * mean(evp$orr), 63, 72, "Powles 2024: 67.7 %")
add("H4", "held-out", "EV-302 chemotherapy: confirmed ORR (%)", 100 * mean(c302$orr), 40, 49, "Powles 2024: 44.4 %")
add("H5", "held-out", "EV-302 PFS hazard ratio EV+P vs chemo", hr(evp, c302, "pfs"), 0.38, 0.54, "Powles 2024: 0.45 (0.38-0.54)")
add("H6", "held-out", "EV-302 OS hazard ratio EV+P vs chemo", hr(evp, c302, "os"), 0.38, 0.58, "Powles 2024: 0.47 (0.38-0.58)")
add("H7", "held-out", "EV-302 EV+P median PFS (mo)", smry(evp)[["mPFS"]], 10.4, 16.6, "Powles 2024: 12.5 (10.4-16.6)")
add("H8", "held-out", "EV-302 EV+P median OS (mo)", smry(evp)[["mOS"]], 25.4, 40, "Powles 2024: 31.5 (25.4-NR)")

## JAVELIN Bladder 100: avelumab maintenance after platinum (randomised day 154)
pjb <- mixed_1L(SEED + 10)
jb_ctrl <- function(p, s) if (p$GFR >= 60) dose_gc_q21(p$BSA, stop = s) else dose_gcarbo(p$BSA, p$GFR, stop = s)
jb_ave  <- function(p, s) rbind(jb_ctrl(p, s), dose_avelumab(start = 154, stop = s))
pre <- blca_trial(pjb, jb_ctrl, H, 63)
ok <- pre$ID[pre$pfs > 154]
pjb <- pjb[pjb$ID %in% ok, ]
jc <- blca_trial(pjb, jb_ctrl, H, 56, t0 = 154)
ja <- blca_trial(pjb, jb_ave,  H, 56, t0 = 154)
add("H9",  "held-out", "JAVELIN Bladder 100: OS HR avelumab vs BSC", hr(ja, jc, "os"), 0.56, 0.86, "Powles 2020 (PMID 32945632): 0.69 (0.56-0.86)")
add("H10", "held-out", "JAVELIN Bladder 100: PFS HR avelumab vs BSC", hr(ja, jc, "pfs"), 0.52, 0.75, "Powles 2020: 0.62 (0.52-0.75)")
add("H11", "held-out", "JAVELIN Bladder 100: avelumab median OS from randomisation (mo)", smry(ja)[["mOS"]], 18.9, 26.1, "Powles 2020: 21.4 (18.9-26.1)")
add("H12", "held-out", "JAVELIN Bladder 100: BSC median OS from randomisation (mo)", smry(jc)[["mOS"]], 12.9, 17.8, "Powles 2020: 14.3 (12.9-17.8)")
add("H13", "held-out", "JAVELIN Bladder 100: BSC median PFS (mo)", smry(jc)[["mPFS"]], 1.0, 3.0, "Powles 2020: 2.0 mo (scan q8w)")
add("H14", "held-out", "JAVELIN: fraction of platinum-treated patients eligible (no PD at day 154) (%)", 100 * length(ok) / N, 50, 80,
    "assumption: roughly 2/3 of patients finish 4-6 cycles without progression")

## ------------------------------------------------------------------ 1L cisplatin-ineligible
p1i <- pop_of("1L_inel")
gca <- blca_trial(p1i, "gcarbo", H, 42)
add("C5", "fitted", "EORTC 30986 gem-carbo: confirmed ORR (%)", 100 * mean(gca$orr), 31, 41, "De Santis 2012 (PMID 22162575): 36.1 % confirmed")
add("C6", "fitted", "EORTC 30986 gem-carbo: median OS (mo)", smry(gca)[["mOS"]], 8.1, 10.5, "De Santis 2012: 9.3 mo")
pi1 <- top30(p1i)
k52 <- blca_trial(p1i, "pembro", H, 63)
add("H15", "held-out", "KEYNOTE-052 pembrolizumab 1L cis-ineligible: ORR (%)", 100 * mean(k52$orr), 20, 29, "Balar 2017 (PMID 28967485): 24 % (20-29)")
add("H16", "held-out", "KEYNOTE-052 PD-L1 high (top 30 %, ~CPS >= 10): ORR (%)", 100 * mean(k52$orr[pi1]), 29, 48, "Balar 2017: 38 % (29-48)")
i210c1 <- blca_trial(p1i, "atezo", H, 63)
add("H17", "held-out", "IMvigor210 cohort 1 atezolizumab: ORR (%)", 100 * mean(i210c1$orr), 16, 31, "Balar 2017 (PMID 27939400): 23 % (16-31)")
add("H18", "held-out", "IMvigor210 cohort 1 atezolizumab: median PFS (mo)", smry(i210c1)[["mPFS"]], 2.1, 4.2, "Balar 2017: 2.7 (2.1-4.2)")
add("H19", "held-out", "IMvigor210 cohort 1 atezolizumab: median OS (mo)", smry(i210c1)[["mOS"]], 10.4, 25, "Balar 2017: 15.9 (10.4-NE)")

## ------------------------------------------------------------------ 2L post-platinum
p2 <- pop_of("2L")
pi2 <- top30(p2)
doc <- blca_trial(p2, "docetaxel", H, 63)
pem <- blca_trial(p2, "pembro", H, 63)
atz <- blca_trial(p2, "atezo", H, 63)
add("C7", "fitted", "KEYNOTE-045 chemotherapy: ORR (%)", 100 * mean(doc$orr), 8, 15, "Bellmunt 2017 (PMID 28212060): 11.4 %")
add("C8", "fitted", "KEYNOTE-045 chemotherapy: median OS (mo)", smry(doc)[["mOS"]], 6.1, 8.3, "Bellmunt 2017: 7.4 (6.1-8.3)")
add("C9", "fitted", "KEYNOTE-045 pembrolizumab: ORR (%)", 100 * mean(pem$orr), 17, 25.5, "Bellmunt 2017: 21.1 %")
add("H20", "held-out", "KEYNOTE-045 pembrolizumab: median OS (mo)", smry(pem)[["mOS"]], 8.0, 11.8, "Bellmunt 2017: 10.3 (8.0-11.8)")
add("H21", "held-out", "KEYNOTE-045 OS HR pembrolizumab vs chemo", hr(pem, doc, "os"), 0.59, 0.91, "Bellmunt 2017: 0.73 (0.59-0.91)")
add("F1",  "falsifier", "KEYNOTE-045 PFS HR pembrolizumab vs chemo (no PFS benefit despite OS benefit)", hr(pem, doc, "pfs"), 0.81, 1.19, "Bellmunt 2017: 0.98 (0.81-1.19)")
add("H22", "held-out", "KEYNOTE-045 PD-L1 high: OS HR pembrolizumab vs chemo", hr(pem[pi2, ], doc[pi2, ], "os"), 0.37, 0.88, "Bellmunt 2017: CPS >= 10, 0.57 (0.37-0.88)")
add("H23", "held-out", "IMvigor210 cohort 2 atezolizumab: ORR (%)", 100 * mean(atz$orr), 11, 20, "Rosenberg 2016 (PMID 26952546): 15 %")
add("H24", "held-out", "IMvigor210 cohort 2 PD-L1 high (top 30 %, ~IC2/3): ORR (%)", 100 * mean(atz$orr[pi2]), 18, 35, "Rosenberg 2016: 26 %")
add("F2",  "falsifier", "IMvigor211 PD-L1 high: OS HR atezolizumab vs chemo (not significant)", hr(atz[pi2, ], doc[pi2, ], "os"), 0.63, 1.21, "Powles 2018 (PMID 29268948): 0.87 (0.63-1.21)")
add("F3",  "falsifier", "IMvigor211 PD-L1 high: ORR atezolizumab minus chemo (percentage points)",
    100 * (mean(atz$orr[pi2]) - mean(doc$orr[pi2])), -8, 10, "Powles 2018: 23 % vs 22 %")
fg2 <- pop_of("2L", fgfr = 1)
erd <- blca_trial(fg2, "erda", H, 42)
add("C10", "fitted", "BLC2001 erdafitinib (FGFR+): confirmed ORR (%)", 100 * mean(erd$orr), 33, 47, "Loriot 2019 (PMID 31340094): 40 %")
add("H25", "held-out", "BLC2001 erdafitinib: median PFS (mo)", smry(erd)[["mPFS"]], 4.2, 7.0, "Loriot 2019: 5.5 mo")
add("H26", "held-out", "BLC2001 erdafitinib: median OS (mo)", smry(erd)[["mOS"]], 10.5, 17.0, "Loriot 2019: 13.8 mo")
add("H27", "held-out", "BLC2001 erdafitinib: CR (%)", 100 * mean(erd$cr), 0, 8, "Loriot 2019: 3 %")

## ------------------------------------------------------------------ 3L post-platinum and post-PD-(L)1
p3 <- pop_of("3L")
ev  <- blca_trial(p3, "ev", H, 56)
dc3 <- blca_trial(p3, "docetaxel", H, 56)
add("C11", "fitted", "EV-301 enfortumab vedotin: ORR (%)", 100 * mean(ev$orr), 35, 46, "Powles 2021 (PMID 33577729): 40.6 %")
add("H28", "held-out", "EV-301 OS HR EV vs chemo", hr(ev, dc3, "os"), 0.56, 0.89, "Powles 2021: 0.70 (0.56-0.89)")
add("H29", "held-out", "EV-301 PFS HR EV vs chemo", hr(ev, dc3, "pfs"), 0.51, 0.75, "Powles 2021: 0.62 (0.51-0.75)")
add("H30", "held-out", "EV-301 EV median OS (mo)", smry(ev)[["mOS"]], 10.6, 15.2, "Powles 2021: 12.88 (10.6-15.2)")
add("C15", "fitted", "EV-301 chemotherapy median OS (mo)", smry(dc3)[["mOS"]], 8.0, 10.7, "Powles 2021: 8.97 (8.0-10.7)")
add("H32", "held-out", "EV-301 EV median PFS (mo)", smry(ev)[["mPFS"]], 5.3, 5.8, "Powles 2021: 5.55 (5.32-5.82); scans q8w")
add("H33", "held-out", "EV-301 chemotherapy median PFS (mo)", smry(dc3)[["mPFS"]], 3.5, 3.9, "Powles 2021: 3.71 (3.53-3.86); scans q8w")
add("H34", "held-out", "EV-201 cohort 1 EV: CR (%)", 100 * mean(ev$cr), 6, 18, "Rosenberg 2019 (PMID 31356140): 12 %")
fg3 <- pop_of("3L", fgfr = 1)
th_e <- blca_trial(fg3, "erda", H, 42)
th_c <- blca_trial(fg3, "docetaxel", H, 42)
add("H35", "held-out", "THOR erdafitinib vs chemo: OS HR", hr(th_e, th_c, "os"), 0.47, 0.88, "Loriot 2023 (PMID 37870920): 0.64 (0.47-0.88)")
add("H36", "held-out", "THOR erdafitinib vs chemo: PFS HR", hr(th_e, th_c, "pfs"), 0.44, 0.78, "Loriot 2023: 0.58 (0.44-0.78)")
add("H37", "held-out", "THOR erdafitinib: median OS (mo)", smry(th_e)[["mOS"]], 9.6, 14.6, "Loriot 2023: 12.1 mo")
add("H38", "held-out", "THOR chemotherapy: median OS (mo)", smry(th_c)[["mOS"]], 6.0, 9.6, "Loriot 2023: 7.8 mo")

## ------------------------------------------------------------------ NMIBC / BCG
nb <- blca_bcg_cohort("none"); ib <- blca_bcg_cohort("induction")
mb <- blca_bcg_cohort("maintenance"); fb <- blca_bcg_cohort("maintenance_full")
add("C12", "fitted", "No BCG (high risk): 1-y recurrence (%)", 100 * (1 - nb$RFS[366]), 58, 64, "Sylvester 2006 (PMID 16442208): 61 %")
add("C13", "fitted", "SWOG 8507 induction-only BCG: median RFS (mo)", blca_rfs_median_cohort(ib), 25.1, 56.8, "Lamm 2000 (PMID 10737480): 35.7 (25.1-56.8)")
add("H39", "held-out", "SWOG 8507 maintenance BCG (16 % complete all courses): median RFS (mo)", blca_rfs_median_cohort(mb), 64.3, 93.2, "Lamm 2000: 76.8 (64.3-93.2)")
add("H40", "held-out", "SWOG 8507: maintenance prolongs median RFS (ratio maint/induction)", blca_rfs_median_cohort(mb) / blca_rfs_median_cohort(ib), 1.6, 3.0, "Lamm 2000: 2.15")
add("H41", "held-out", "No BCG (high risk): 5-y recurrence (%)", 100 * (1 - nb$RFS[1827]), 72, 84, "Sylvester 2006: 78 %")

## ------------------------------------------------------------------ output
tab <- do.call(rbind, res)
write.csv(tab, "blca_calibration.csv", row.names = FALSE)
cat("\nSummary by type:\n")
print(aggregate(pass ~ type, tab, function(x) sprintf("%d/%d", sum(x), length(x))))
cat(sprintf("\nTOTAL %d/%d checks pass\n", sum(tab$pass), nrow(tab)))
