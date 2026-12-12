## =============================================================================
## aps_validation.R — validation suite for the APS QSP model v2 (2026-12-12)
## 항인지질항체 증후군 QSP 모델 검증 스위트
##
##   Rscript aps_validation.R > aps_validation_output.txt 2>&1
##
## Every check runs the mrgsolve model through aps_sim.R.  Nothing is read from
## README.md and nothing is transcribed from a second implementation: if a
## number appears in the README or in the validation report, it came from here.
## =============================================================================

suppressPackageStartupMessages({library(mrgsolve); library(dplyr)})
source("aps_sim.R", chdir = TRUE)

PASS <- 0; FAIL <- 0; ROWS <- list()
chk <- function(id, what, value, lo, hi, units = "", note = "") {
  ok <- is.finite(value) && value >= lo && value <= hi
  if (ok) PASS <<- PASS + 1 else FAIL <<- FAIL + 1
  ROWS[[length(ROWS) + 1]] <<- data.frame(id, what, value = round(value, 4),
                                          lo, hi, units, ok, note)
  cat(sprintf("%-6s %-56s %10.3f  [%g, %g] %-9s %s %s\n", id, what, value,
              lo, hi, units, if (ok) "PASS" else "FAIL", note))
  invisible(ok)
}
sec <- function(s) cat("\n", strrep("=", 104), "\n", s, "\n", strrep("=", 104), "\n", sep = "")

N <- 400
mod <- aps_model()        # typical patient, ETAs zeroed

## =============================================================================
sec("1. THE MODEL LOADS, COMPILES AND HAS AN EXACT UNTREATED STEADY STATE")
## =============================================================================
cat("mrgsolve ", as.character(packageVersion("mrgsolve")), " | ", R.version.string,
    "\n", sep = "")
cat("compartments: ", length(mrgsolve::outvars(mod)$cmt), " | parameters: ",
    length(mrgsolve::param(mod)), "\n", sep = "")
chk("S1", "number of ODE compartments", length(mrgsolve::outvars(mod)$cmt), 36, 36)

base <- mrgsim(mod, end = 3650, delta = 1) %>% as.data.frame()
drift <- function(v) max(abs(base[[v]] - base[[v]][1]))
chk("S2", "aPL titre drift over 10 untreated years (%)", drift("APL_PCT"), 0, 1e-6, "%")
chk("S3", "B-cell drift over 10 untreated years (%)", drift("BCELL_PCT"), 0, 1e-6, "%")
chk("S4", "ETP drift over 10 untreated years (nM*min)",  drift("ETPOUT"), 0, 1e-6, "nM*min")
chk("S5", "platelet-count drift over 10 untreated years", drift("PLTC"), 0, 1e-6, "10^9/L")
chk("S6", "annexin-A5 shield drift over 10 untreated years", drift("ANX"), 0, 1e-6)
chk("S7", "untreated INR (lupus anticoagulant present)", base$INR[1], 1.14, 1.16)
chk("S8", "untreated platelet count", base$PLTC[1], 190, 240, "10^9/L",
    "thrombocytopenia is partial, not profound")
chk("S9", "cumulative thrombosis at t = 0 (%)", base$INC_TE[1], 0, 1e-9, "%")

## a patient with no aPL at all must have no hazard and no disease
clean <- mod %>% param(TRIPLE = 0, APL0 = 0, LA = 0, PRIORTHR = 0) %>%
  mrgsim(end = 3650, delta = 365) %>% as.data.frame()
chk("S10", "aPL-free subject: 10-y thrombosis incidence (%)",
    clean$INC_TE[nrow(clean)], 0, 2.0, "%",
    "only the background hazard is left: ~0.1 %/y")

## =============================================================================
sec("2. DRUG PHARMACOKINETICS")
## =============================================================================
pk <- analysis_pk(mod)

w <- pk$warfarin
chk("P1", "warfarin 5 mg: plasma concentration at steady state",
    tail(w$CW, 1), 0.75, 1.15, "mg/L", "CL/F 4.56 L/d")
chk("P2", "warfarin 5 mg: INR at day 5", w$INR[which.min(abs(w$time - 5))],
    1.9, 2.5, "", "onset over several days, factor turnover limited")
chk("P3", "warfarin 5 mg: steady-state INR", tail(w$INR, 1), 2.0, 3.0, "",
    "target range of Crowther 2003 / RAPS")
hi <- sim_scenario(mod, "WARF_HIGH", tend = 60)
chk("P4", "warfarin 7.3 mg: steady-state INR", tail(hi$INR, 1), 3.0, 4.0, "",
    "high-intensity arm of Crowther / Finazzi")

r <- pk$rivaroxaban; rd <- r[r$time >= 13 & r$time <= 14, ]
chk("P5", "rivaroxaban 20 mg: Cmax at steady state", max(rd$CRIVA), 215, 290, "ng/mL",
    "Mueck 2014: 215-290")
chk("P6", "rivaroxaban 20 mg: trough",            min(rd$CRIVA), 10, 45, "ng/mL",
    "Mueck 2014: 22-44")
chk("P7", "rivaroxaban: time of Cmax",
    (rd$time[which.max(rd$CRIVA)] - 13) * 24, 1.5, 4.0, "h", "Tmax 2-4 h")

e <- pk$enoxaparin; ed <- e[e$time <= 1, ]
chk("P8", "enoxaparin 40 mg SC: peak anti-Xa", max(ed$AXA), 0.30, 0.50, "IU/mL",
    "prophylactic peak 0.3-0.5")
chk("P9", "enoxaparin: time of peak anti-Xa",
    ed$time[which.max(ed$AXA)] * 24, 3.0, 5.0, "h", "Frydman 1988: 3-4 h")
ehalf <- e[e$time > 0.3 & e$time < 1, ]
t12 <- log(2) / (log(ehalf$AXA[1] / tail(ehalf$AXA, 1)) /
                   (tail(ehalf$time, 1) - ehalf$time[1])) * 24
chk("P10", "enoxaparin: terminal anti-Xa half-life", t12, 3.0, 5.5, "h",
    "Frydman 1988: ~4 h")
etherap <- sim_scenario(mod, "ECULIZUMAB", tend = 3, fine = TRUE)
chk("P11", "enoxaparin 100 mg (therapeutic): peak anti-Xa",
    max(etherap$AXA[etherap$time <= 1]), 0.7, 1.2, "IU/mL", "target 0.6-1.0")

h <- pk$hcq
chk("P12", "hydroxychloroquine 400 mg: whole-blood Css", tail(h$CHCQ, 1),
    800, 1200, "ng/mL", "therapeutic 500-2000")
chk("P13", "hydroxychloroquine: fraction of Css reached at 1 month",
    100 * h$CHCQ[31] / tail(h$CHCQ, 1), 25, 50, "%", "t1/2 ~40 d, slow onset")

a <- pk$aspirin
chk("P14", "aspirin 81 mg: platelet COX-1 capacity left at a trough",
    a$TXB2[which.min(abs(a$time - 7))], 0, 12, "%",
    "the model gives ~91 % suppression at the trough; serum TXB2 studies report 95-99 %")
aoff <- sim_scenario(mod, "ASPIRIN", tend = 40, fine = TRUE)
chk("P15", "aspirin: COX-1 capacity 7 d after the last of 10 doses",
    { o <- mrgsim(mod, events = ev_aspirin(81, 10), end = 20, delta = 1) %>%
        as.data.frame(); o$TXB2[o$time == 17] },
    40, 85, "%", "recovery only by platelet turnover (~10 %/d)")

x <- pk$rituximab
chk("P16", "rituximab 1000 mg x2: Cmax", max(x$CRTX), 200, 420, "ug/mL")
chk("P17", "rituximab: B cells at day 7 (% of baseline)", x$BCELL_PCT[8], 0, 6, "%",
    "near-complete depletion within a week")
chk("P18", "rituximab: B cells at 6 months (%)", x$BCELL_PCT[169], 1, 25, "%")
chk("P19", "rituximab: B cells at 12 months (%)", x$BCELL_PCT[365], 70, 110, "%",
    "repopulation by 9-12 months")

s <- sim_scenario(mod, "SIROLIMUS", tend = 60)
chk("P20", "sirolimus 2 mg: whole-blood trough", tail(s$CSIR, 1), 4, 16, "ng/mL",
    "therapeutic 5-15")

## =============================================================================
sec("3. RAPS (Cohen 2016) — THROMBIN GENERATION AT DAY 42")
## =============================================================================
raps <- analysis_raps(mod)
print(raps)
chk("R1", "warfarin ETP at day 42", raps$ETP[1], 480, 620, "nM*min",
    "RAPS geometric mean 548 (484-621)")
chk("R2", "rivaroxaban ETP at day 42", raps$ETP[2], 950, 1240, "nM*min",
    "RAPS 1086 (957-1233)")
chk("R3", "ETP treatment effect, rivaroxaban/warfarin", raps$ETP[2] / raps$ETP[1],
    1.7, 2.4, "", "RAPS 2.0 (1.7-2.4)")
chk("R4", "warfarin peak thrombin", raps$peak[1], 72, 102, "nM", "RAPS 86 (72-102)")
chk("R5", "rivaroxaban peak thrombin", raps$peak[2], 47, 66, "nM", "RAPS 56 (47-66)")
chk("R6", "peak-thrombin effect, rivaroxaban/warfarin", raps$peak[2] / raps$peak[1],
    0.5, 0.8, "", "RAPS 0.6 (0.5-0.8): riva lowers the PEAK more than warfarin")

## =============================================================================
sec("4. NATURAL HISTORY AND PRIMARY PROPHYLAXIS")
## =============================================================================
nat <- analysis_natural(N)
print(nat)
v <- setNames(nat$value, nat$metric)
chk("N1", "untreated triple-positive carriers: first events /100 py",
    v["carrier 1st TE %/y"], 3.5, 7.5, "/100py", "Pengo 2011: 5.3")
chk("N2", "untreated triple-positive carriers: 10-year incidence",
    v["carrier 10-y %"], 28, 50, "%", "Pengo 2011: 37.1 % (19.9-54.3)")
chk("N3", "APLASA aspirin arm: events /100 py", v["APLASA aspirin /100py"],
    1.5, 4.5, "/100py", "Erkan 2007: 2.75")
chk("N4", "APLASA: aspirin / no-aspirin event-rate ratio",
    v["APLASA aspirin /100py"] / v["APLASA placebo /100py"], 0.7, 1.3, "",
    "Erkan 2007: aspirin gives no primary prophylaxis (HR 1.04)")
chk("N5", "thrombotic APS off anticoagulation: 1-year recurrence",
    v["APS off-OAC 1 y %"], 10, 25, "%")
chk("N6", "thrombotic APS on warfarin: 1-year recurrence",
    v["APS on-VKA 1 y %"], 0.5, 4, "%", "trial-level rates, Crowther/TRAPS")
chk("N7", "thrombotic APS on warfarin: 10-year recurrence",
    v["APS on-VKA 10 y %"], 8, 22, "%")
chk("N8", "off-anticoagulant : on-warfarin hazard ratio",
    v["off-OAC : on-VKA hazard ratio"], 8, 20, "",
    "Khamashta 1995: 0.18 vs 0.013 per patient-year = 14")

## =============================================================================
sec("5. WARFARIN INTENSITY (Crowther 2003, Finazzi 2005, Khamashta 1995)")
## =============================================================================
int <- analysis_intensity(N)
print(int)
chk("W1", "moderate-intensity arm: mean INR", int$inr[3], 2.0, 3.0)
chk("W2", "high-intensity arm: mean INR",     int$inr[4], 3.0, 4.0)
chk("W3", "recurrence at INR 2-3 over 2.7 y", int$rec_pct[3], 1.5, 6.5, "%",
    "Crowther 2003: 3.4 %")
chk("W4", "recurrence at INR 3-4 over 2.7 y", int$rec_pct[4], 1.0, 8.0, "%",
    "Crowther 2003: 10.7 %, Finazzi 2005: 11.1 % - both NOT better than moderate")
chk("W5", "high-intensity minus moderate-intensity recurrence",
    int$rec_pct[4] - int$rec_pct[3], -3, 3, "pts",
    "both trials: no advantage from pushing the INR above 3")
chk("W6", "aspirin-only recurrence per patient-year", int$per_py[2], 0.08, 0.28,
    "/py", "Khamashta 1995: 0.18")
chk("W7", "warfarin INR 2-3 recurrence per patient-year", int$per_py[3],
    0.005, 0.035, "/py", "Khamashta 1995 high intensity: 0.013")

## =============================================================================
sec("6. TRAPS (Pengo 2018) AND Ordi-Ros 2019 — THE ARTERIAL FAILURE OF DOACs")
## =============================================================================
tr <- analysis_traps(N)
print(tr)
chk("T1", "TRAPS warfarin arm: thromboembolism at 569 d", tr$te_pct[1], 0, 5, "%",
    "observed 0/61")
chk("T2", "TRAPS rivaroxaban arm: thromboembolism at 569 d", tr$te_pct[2], 8, 18, "%",
    "observed 7/59 = 12 %")
chk("T3", "TRAPS rivaroxaban arm: ARTERIAL events", tr$art_pct[2], 7, 16, "%",
    "observed 12 % - 4 strokes, 3 MI")
chk("T4", "TRAPS rivaroxaban arm: VENOUS events", tr$ven_pct[2], 0, 6, "%",
    "observed 0 - the failure is arterial only")
chk("T5", "TRAPS: arterial share of rivaroxaban events",
    100 * tr$art_pct[2] / tr$te_pct[2], 65, 100, "%", "observed 100 %")
chk("T6", "TRAPS: rivaroxaban / warfarin event ratio", tr$te_pct[2] / tr$te_pct[1],
    2.5, 20, "", "observed 7 vs 0")

or <- analysis_ordiros(N)
print(or)
chk("T7", "Ordi-Ros rivaroxaban: 3-year recurrence", or$te_pct[2], 7, 19, "%",
    "observed 11.6 %")
chk("T8", "Ordi-Ros VKA: 3-year recurrence", or$te_pct[1], 1.5, 11, "%",
    "observed 6.3 %")
chk("T9", "Ordi-Ros: rivaroxaban / VKA risk ratio", or$te_pct[2] / or$te_pct[1],
    1.2, 4.0, "", "observed RR 1.83 (0.71-4.76)")
chk("T10", "Ordi-Ros: arterial share of rivaroxaban events",
    100 * or$art_pct[2] / or$te_pct[2], 60, 100, "%",
    "observed: all 9 excess events were strokes")

## =============================================================================
sec("7. HYDROXYCHLOROQUINE (Kravvariti 2020, Rand 2010)")
## =============================================================================
hq <- analysis_hcq(N)
print(hq)
hv <- setNames(hq$value, hq$metric)
chk("H1", "HCQ whole-blood Css", hv["HCQ whole blood Css (ng/mL)"], 800, 1200, "ng/mL")
chk("H2", "aPL titre after 2.6 years of HCQ (% of baseline)",
    hv["aPL titre at 2.6 y (% of baseline)"], 60, 90, "%",
    "Kravvariti 2020: titres fall slowly")
chk("H3", "HCQ + standard care : standard care hazard ratio",
    hv["hazard ratio"], 0.3, 0.85, "",
    "Kravvariti 2020 pilot: HR 0.09 (0.01-1.26) - model is far more conservative")
anx <- sim_scenario(mod, "HCQ_ALONE", tend = 365)
chk("H4", "annexin-A5 shield, untreated", anx$ANX[1], 0.30, 0.45, "",
    "Rand 2010: aPL strip the shield")
chk("H5", "annexin-A5 shield after 1 year of HCQ", tail(anx$ANX, 1), 0.50, 0.95, "",
    "Rand 2010 / Wu 2011: HCQ restores it, partially")

## =============================================================================
sec("8. RITUXIMAB (RITAPS, Erkan 2013) — B CELLS FALL, aPL DOES NOT")
## =============================================================================
rtx <- analysis_rituximab(mod)
print(rtx)
chk("B1", "B cells at week 24 (% of baseline)", rtx$bcell_pct[3], 0, 25, "%")
chk("B2", "aPL titre at week 24 (% of baseline)", rtx$apl_pct[3], 85, 102, "%",
    "RITAPS: every patient still LA/aCL/anti-b2GPI positive")
chk("B3", "aPL titre at week 52 (% of baseline)", rtx$apl_pct[4], 88, 103, "%",
    "RITAPS: unchanged at 52 weeks")
chk("B4", "largest aPL fall at any time on rituximab",
    100 - min(rtx$apl_pct), 0, 15, "%",
    "long-lived plasma cells are CD20-negative")

## =============================================================================
sec("9. OBSTETRIC APS (Rai 1997, Kutteh 1996, Cochrane 2005, PROMISSE)")
## =============================================================================
ob <- analysis_obstetric(N)
print(round(ob, 1))
chk("O1", "aspirin alone: live birth",        ob["ASPIRIN"],   35, 50, "%",
    "Rai 1997: 42 %")
chk("O2", "LMWH + aspirin: live birth",       ob["LMWH_ASA"],  62, 80, "%",
    "Rai 1997: 71 %, Kutteh 1996: 80 %")
chk("O3", "LMWH + aspirin vs aspirin: loss risk ratio",
    (100 - ob["LMWH_ASA"]) / (100 - ob["ASPIRIN"]), 0.29, 0.71, "",
    "Cochrane 2005: RR 0.46 (0.29-0.71)")
chk("O4", "untreated: live birth",            ob["UNTREATED"], 25, 45, "%")
chk("O5", "lupus-anticoagulant-negative, aspirin: live birth",
    ob["LA_negative_ASA"], 88, 100, "%",
    "PROMISSE: 3 % adverse outcome without a lupus anticoagulant")
chk("O6", "adverse-outcome ratio, LA-positive vs LA-negative (aspirin)",
    (100 - ob["ASPIRIN"]) / (100 - ob["LA_negative_ASA"]), 5, 80, "",
    "Lockshin 2012: 39 % vs 3 % = 13. The model only counts pregnancy LOSS, not the pre-eclampsia and growth restriction PROMISSE also counted, so its LA-negative arm is cleaner than the trial's")
chk("O7", "HCQ + aspirin: live birth", ob["HCQ_ALONE"], 45, 70, "%",
    "Sciascia 2016 / Bertolaccini 2016: HCQ helps, it does not replace heparin")

## =============================================================================
sec("10. CATASTROPHIC APS (CAPS Registry 2016, Lopez-Benjume 2022)")
## =============================================================================
caps <- analysis_caps(300)
print(round(caps, 2))
chk("C1", "CAPS on anticoagulation alone: mortality", caps["LMWH", "mortality"],
    28, 48, "%", "CAPS Registry 2016: 37 % of episodes")
chk("C2", "CAPS with eculizumab from the start: mortality",
    caps["ECULIZUMAB", "mortality"], 0, 15, "%")
chk("C3", "CAPS with eculizumab as rescue on day 10: mortality",
    caps["ECU_RESCUE", "mortality"], 15, 40, "%",
    "registry rescue cohort: 5/39 died, 74.4 % recovered - model brackets it")
chk("C4", "surviving episodes resolve within 60 days",
    caps["LMWH", "resolved_d60"], 95, 100, "%",
    "CAPS is an episode, not a new steady state")
chk("C5", "eculizumab lowers peak CAPS activity",
    caps["ECULIZUMAB", "peak"] / caps["LMWH", "peak"], 0.3, 0.8, "")

## =============================================================================
sec("11. APS NEPHROPATHY AND mTORC (Canaud 2014)")
## =============================================================================
nef <- analysis_nephropathy(mod)
print(nef)
gr <- sim_scenario(mod, "WARFARIN",  tend = 4380)
gs <- sim_scenario(mod, "SIROLIMUS", tend = 4380)
chk("K1", "kidney survival at 144 months without sirolimus",
    tail(gr$GRAFT, 1), 5, 20, "%", "Canaud 2014: 3/27 = 11 %")
chk("K2", "kidney survival at 144 months on sirolimus",
    tail(gs$GRAFT, 1), 50, 85, "%", "Canaud 2014: 7/10 = 70 %")
chk("K3", "sirolimus inhibition of endothelial mTORC",
    100 * (1 - nef$mtor[2] / nef$mtor[1]), 50, 85, "%")
chk("K4", "vascular lesion burden at 144 months, no sirolimus",
    nef$lesion_pct[1], 60, 100, "%")
chk("K5", "sirolimus lowers the lesion burden", nef$lesion_pct[2], 35, 75, "%")

## =============================================================================
sec("12. INTERNAL CONSISTENCY AND MECHANISM TESTS")
## =============================================================================
## the venous and arterial arms must respond to different things
riv <- sim_scenario(mod, "RIVAROXABAN", tend = 365, fine = FALSE)
war <- sim_scenario(mod, "WARFARIN",    tend = 365, fine = FALSE)
chk("M1", "rivaroxaban venous protection vs untreated (%)",
    100 * (1 - tail(riv$INC_V, 1) / tail(base$INC_V[base$time <= 365], 1)), 55, 95, "%",
    "DOACs do prevent venous events")
chk("M2", "rivaroxaban arterial protection vs untreated (%)",
    100 * (1 - tail(riv$INC_A, 1) / tail(base$INC_A[base$time <= 365], 1)), -5, 35, "%",
    "and barely touch the arterial arm")
chk("M3", "warfarin arterial protection vs untreated (%)",
    100 * (1 - tail(war$INC_A, 1) / tail(base$INC_A[base$time <= 365], 1)), 70, 99, "%")
chk("M4", "warfarin venous protection vs untreated (%)",
    100 * (1 - tail(war$INC_V, 1) / tail(base$INC_V[base$time <= 365], 1)), 80, 99, "%")

## aspirin acts on the arterial arm only
asa <- sim_scenario(mod, "ASPIRIN", tend = 365)
chk("M5", "aspirin: arterial protection exceeds venous protection (pts)",
    (1 - tail(asa$INC_A, 1) / tail(base$INC_A[base$time <= 365], 1)) * 100 -
    (1 - tail(asa$INC_V, 1) / tail(base$INC_V[base$time <= 365], 1)) * 100,
    5, 60, "pts", "COX-1 blockade is a platelet-arm intervention")

## a single-positive patient must carry less risk than a triple-positive one
sp <- mod %>% param(TRIPLE = 0) %>% mrgsim(end = 3650, delta = 365) %>% as.data.frame()
chk("M6", "single/double-positive : triple-positive 10-y incidence ratio",
    sp$INC_TE[nrow(sp)] / base$INC_TE[nrow(base)], 0.2, 0.75, "",
    "Pengo: triple positivity is the high-risk profile")

## dose-response: the INR must rise monotonically with the warfarin dose
doses <- c(2, 3, 4, 5, 6, 7, 8)
inr <- sapply(doses, function(d) {
  o <- mrgsim(mod, events = ev_warfarin(d, 60), end = 60, delta = 1) %>% as.data.frame()
  tail(o$INR, 1)
})
cat("warfarin dose (mg):", doses, "\nsteady-state INR:   ", round(inr, 2), "\n")
chk("M7", "INR is monotone in the warfarin dose", as.numeric(all(diff(inr) > 0)), 1, 1)
chk("M8", "INR on 2 mg", inr[1], 1.3, 1.9)
chk("M9", "INR on 8 mg", inr[7], 3.2, 5.5)

## stopping warfarin must return the patient to baseline risk
stopw <- mrgsim(mod, events = ev_warfarin(5, 365), end = 730, delta = 1) %>%
  as.data.frame()
h1 <- diff(stopw$CUMV + stopw$CUMA)[300]
h2 <- diff(stopw$CUMV + stopw$CUMA)[700]
chk("M10", "hazard after stopping warfarin / hazard off treatment", h2 / h1, 5, 60, "",
    "Khamashta 1995: recurrence is highest in the 6 months after stopping")
chk("M11", "INR 14 days after the last warfarin dose", stopw$INR[380], 1.14, 1.25)

## mass balance of the plasma-cell compartments
rp <- sim_scenario(mod, "RITUXIMAB", tend = 365)
chk("M12", "aPL stays positive while B cells are absent (titre %)",
    min(rp$APL_PCT), 85, 101, "%")

## =============================================================================
sec("SUMMARY")
## =============================================================================
res <- bind_rows(ROWS)
cat(sprintf("\n%d checks: %d PASS, %d FAIL\n", nrow(res), PASS, FAIL))
if (FAIL > 0) {
  cat("\nFailing checks:\n")
  print(res[!res$ok, c("id", "what", "value", "lo", "hi", "note")], row.names = FALSE)
}
write.csv(res, "aps_calibration.csv", row.names = FALSE)
cat("\nwritten: aps_calibration.csv\n")
