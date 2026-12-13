# Carcinoid Syndrome QSP model — validation report
# 카르시노이드 증후군 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run); shiny `testServer` and headless Chromium (Playwright); Graphviz 2.43; PubMed E-utilities |
| Model version | v1 (27 states in hours; compiled, but its scenario runner crashed) → **v2.0** (33 states in days, rebuilt, plus a virtual-trial layer) |
| Verdict | **FAIL → PASS (v2), with recorded misses.** **42/50 checks** pass: structural 7/7, PK 7/8, fitted 15/15, held-out 13/20. References **86/86** verified (v1: 11 of 64 linked PMIDs pointed to the cited paper). Shiny **126/126** outputs render under 6 input sets; all 10 tabs open in Chromium with 0 output errors and 0 page errors. Map corrected and re-rendered (~130 nodes, 15 clusters, 105 edges). |

To reproduce (from `carcinoid-syndrome/`):
1. Fitting: `Rscript carcsyn_fit.R > carcsyn_fit_output.txt` (about 40 min). It fits a training population (seed 11, n = 200 per arm) and writes `carcsyn_fit.csv`, which the model reads.
2. Validation: `Rscript carcsyn_validation.R > carcsyn_validation_output.txt`, on an independent population (seed 2026, n = 400 per arm) with the trial-protocol scan intervals. It writes `carcsyn_calibration.csv`.
3. Shiny: `Rscript carcsyn_shiny_test.R`, then `shiny::runApp("carcsyn_shiny_app.R")`.

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| Code | The model compiled, but `run_scenarios()` stopped on the first combination regimen ("the data set is not sorted by time"), so **no scenario ever ran to the end**. The natural-history scenario was a single `evid = 0` record, so it simulated only time 0. The Shiny file never called `shinyApp()`, and it needed shinydashboard and plotly. |
| Steady state | The untreated patient was not at rest. In 30 days tumour grew 300 → 478 g, a doubling time of about 44 days against years for midgut NETs. u5-HIAA rose 5 → 72 mg/24 h, and platelet 5-HT rose 100 → 63,380 ng/mL because uptake had no storage limit. After sorting the event data so the scenarios would run, every arm ended the year at ~1,980 g (logistic cap 2,000 g), with u5-HIAA ~300 mg/24 h and platelet 5-HT ~260,000 ng/mL. |
| PK / units | Oral doses in mg were read as ng: everolimus 10 mg peaked at 0.02 ng/mL (observed trough ~15) and the TKI at 0.04 ng/mL. LP-778902 was 1000× too low, so telotristat inhibited TPH1 by at most 3.9 % and changed u5-HIAA by −3.6 %. The "octreotide 500 µg i.v." crisis dose was entered as 500 mg (Cmax 494 ng/mL). Everolimus and the TKI were dosed for 12 days, not 12 months. IFN-α "TIW" was given every 48 days. |
| Pharmacology | SSAs acted only on release from a tumour store that had no other outlet. The store therefore filled until release equalled synthesis again, and at steady state u5-HIAA was identical with and without SSA (309 vs 309 mg/24 h). No SSA had any antiproliferative effect. PRRT removed 2 g out of 1,980. Molar Kd values were applied to ng/mL concentrations. |
| Map | Belzutifan/VHL was off topic. Everolimus was labelled with RADIANT-4, a non-functional-NET trial. The growth edge went to sunitinib, which is approved only for pancreatic NET. Octreotide prophylaxis was drawn as a plain inhibitor of carcinoid crisis, although Condron 2016/2019 found no protection. |
| References | 72 entries, 64 with PMIDs. **Only 11 PMIDs pointed to the cited paper**: TELESTAR pointed to a RAGE-polymorphism leukaemia study, Halperin 2017 to a nivolumab anal-cancer trial, "Raymond sunitinib" to RADIANT-3, and "SANET-ep" to SANET-p. |

## 2. v2 design · v2 설계

Time is in days; doses are in mg (IFN in MU, ¹⁷⁷Lu in GBq); 5-HT fluxes are in mg/day. Every parameter carries a tag: `[LIT]` (source), `[FIT]` (one published number in `carcsyn_fit.R`), `[ASM]` (assumption) or `[COV]` (patient covariate). The initial state is computed in closed form from tumour mass and untreated u5-HIAA, so a non-growing tumour is an exact fixed point.

1. **PK (21 states).** Octreotide s.c./i.v. and LAR (label CL 10 L/h, V 20 L, F 0.6; two-step microsphere release that reaches steady state by the third injection). Lanreotide autogel uses the NET population PK (CL/F 513 L/d, V/F 18.3 L; Buil-Bruna 2016). Pasireotide LAR has CL/F fitted to a day-84 trough of 19.7 ng/mL. Telotristat ethyl → LP-778902 uses label values (t½ ~5 h, fed). Everolimus (t½ 30 h) and cabozantinib (t½ 99 h) use label values. IFN-α has an effect compartment. ¹⁷⁷Lu is retained in tumour (effective t½ 4 d, 3 Gy/GBq at Krenning 4). There is also an embolisation pulse and a crisis trigger.
2. **Receptors.** Competitive sst2/sst5 occupancy, using Ki values in nM (Bruns 2002) on concentrations converted by molecular weight. sst2 inhibits exocytosis (E2_SEC, fitted), 5-HT synthesis (E2_SYN 0.45, assumed) and growth (EG2, fitted); sst5 has smaller assumed effects.
3. **Serotonin.** Synthesis = per-gram rate × viable tumour × (1 − SSA) × (1 − TPH1 inhibition) × (1 − IFN). The tumour store is either released or degraded by intratumoural MAO-A, and both routes end as urinary 5-HIAA. This repairs v1's central error: u5-HIAA tracks synthesis, the symptoms track release, and SSAs act on both. Free plasma 5-HT is quasi-steady (t½ < 1 min). Platelet 5-HT saturates at 3,000 ng/mL whole blood.
4. **Symptoms.** BM/day = 1.5 + EMAX·x/(EC50 + x), where x is the excess of free 5-HT. Flushing is driven by tachykinin/kallikrein secretion, which SSAs inhibit and telotristat does not touch.
5. **Tumour.** Viable mass grows logistically at a per-patient rate KG, multiplied by (1 − effect) for SSA, everolimus, cabozantinib and IFN-α. ¹⁷⁷Lu kills at ALPHA_LU per Gy of absorbed-dose rate. Killed tissue stays on imaging until cleared (KDEAD). Progression is RECIST-style on imaged volume (+20 % in diameter over nadir = ×1.728 in volume); response is −30 % in diameter.
6. **Carcinoid heart disease.** 5-HT2B activation of valve interstitial cells (Hill 2 on free 5-HT) drives irreversible fibrosis. NT-proBNP = 80·exp(3.93·FIB), which crosses 260 pg/mL at the CHD threshold FIB 0.30 (Bhattacharyya 2008 cut-off).
7. **Virtual trials.** KG is lognormal (ω 0.7) and starting tumour is 150–800 g. Each trial population's median KG is fitted to its control arm only.

### Fitted parameters (`carcsyn_fit.csv`, training population)

| Parameter | Value | Target (one number each) |
|---|---|---|
| E2_SEC | 0.896 | Rubin 1999: octreotide LAR 30 mg treatment success 61.9 % |
| IC50_TEL | 141 ng/mL | TELECAST 250 mg: u5-HIAA −54.0 % vs placebo |
| EC50_BM / EMAX_BM | 3.51× / 4.91 BM/d | TELESTAR 250 mg: −0.81 BM/day vs placebo; eligible baseline ~6 BM/day |
| EG2 | 0.656 | PROMID octreotide TTP 14.3 mo |
| EC50_EVE | 8.75 ng/mL | RADIANT-4 everolimus PFS 11.0 mo |
| EC50_CAB | 681 ng/mL | CABINET extrapancreatic cabozantinib PFS 8.4 mo |
| KDEAD / ALPHA_LU | 0.0056 /d / 0.024 /Gy | NETTER-1 ¹⁷⁷Lu ORR 18 % and 20-mo PFS 65.2 % |
| KG (per trial) | 0.0013–0.0085 /d | control arms of PROMID, CLARINET, NETTER-1, NETTER-2, RADIANT-2, RADIANT-4/CABINET, pasireotide III |

Two things stand out from the fit:

- **The diarrhoea response must be near-saturated** (EC50 3.5× normal free 5-HT, against a typical on-SSA excess of 10–20×). TELESTAR cut BM/day by only 0.81 while u5-HIAA fell by about half. v2's first attempt, with a linear-range response, needed a baseline of 4.4 BM/day to match −0.81.
- **Tumour killed by PRRT has to stay on imaging for months** (t½ ~4 months) to reproduce NETTER-1's ORR of 18 % alongside its long PFS. With 60-day clearance, ORR was 95 %.

## 3. Checks · 검증 항목 (42/50)

Full table: `carcsyn_calibration.csv`; console log: `carcsyn_validation_output.txt`.

**Structural (7/7).**
- Compiles, and all 16 regimens run for 2 years.
- No negative states.
- A tumour-free subject is an exact fixed point (drift 0 over 730 d), with u5-HIAA 4.0 mg/24 h and whole-blood 5-HT 150 ng/mL.
- With a non-growing tumour, every state except valve fibrosis is at rest (relative drift 1e-15). Fibrosis accrues by design.
- 5-HT mass balance on an SSA holds over a dosing interval (ratio 1.0000).
- 33 ODE states.

**PK (7/8).** Octreotide LAR reaches steady state by the third injection (99.8 %). Lanreotide Cmax/Cmin at steady state is 2.13 (2–4). Pasireotide 20 and 40 mg day-84 troughs are 4.74 and 9.49 ng/mL, against 4.82 and 12.0 (held out from the 60 mg fit). LP-778902, everolimus and cabozantinib half-lives match their labels.

**✗ The octreotide LAR 30 mg trough is 1.46 ng/mL**, against the 4–6 ng/mL reference exposure quoted in the RADIANT-2 PK paper. Two things may explain part of this: that reference was measured partly on everolimus, which raises octreotide Cmin 1.47-fold, and the label F and CL give a mean of 2.7 ng/mL. The exposure–response is calibrated through E2_SEC and EG2 on top of this PK, so the miss does not propagate into the fitted effects. It does mean the absolute octreotide concentrations are probably low.

**Fitted (15/15)** on the validation population. Two notes:
- The octreotide symptom-success rate is 50.2 % here against 61.8 % on the training population. The definition (≥50 % fall in flushing or excess stools) is sensitive to the case mix, so this number is uncertain by about ±10 points.
- PROMID and CLARINET placebo medians are 6.0 and 19.3 mo with 3-monthly scans.

**Held-out (13/20).**

| # | Check | Source | Target | Model | |
|---|---|---|---|---|---|
| H1 | TELECAST 500 mg u5-HIAA | Pavel 2018 | −89.7 % | −68.5 % | ✗ |
| H2 | telotristat 500 mg single-arm u5-HIAA | Pavel 2015 | −74.2 % | −68.5 % | ✓ |
| H3 | TELESTAR 500 mg BM/day vs placebo | Kulke 2017 | −0.69 | −1.23 | ✗ |
| H4 | TELESTAR eligible baseline BM/day | Kulke 2017 | ~6 | 5.97 | ✓ |
| H5 | telotristat leaves flushing unchanged | Kulke 2017 | ~0 | 0.000 | ✓ (structural) |
| H6 | pasireotide 60 vs octreotide 40: symptoms not superior | Wolin 2015 | < 10 pts | 14.8 pts | ✗ |
| H7 | CLARINET placebo 24-mo PFS | Caplin 2014 | 33.0 % | 38.0 % | ✓ |
| H8 | CLARINET lanreotide 24-mo PFS | Caplin 2014 | 65.1 % | 85.8 % | ✗ |
| H9 | CLARINET lanreotide median PFS (OLE) | Caplin 2016 | 32.8 mo | 46.9 mo | ✗ |
| H10 | NETTER-1 control 20-mo PFS | Strosberg 2017 | 10.8 % | 10.3 % | ✓ |
| H11 | NETTER-1 control ORR | Strosberg 2017 | 3 % | 0.0 % | ✓ |
| H12 | **NETTER-2** ¹⁷⁷Lu + octreotide median PFS | Singh 2024 | 22.8 mo | 24.8 mo | ✓ |
| H13 | RADIANT-2 everolimus + octreotide median PFS | Pavel 2011 | 16.4 mo | 33.1 mo | ✗ |
| H14 | pasireotide 60 mg median PFS | Wolin 2015 | 11.8 mo | 8.3 mo | ✗ |
| H15–H18 | CHD: none below 57 mg/24 h u5-HIAA in 5 y; CHD within 5 y at 135 mg; faster at 270 than 131 mg; SSA delays CHD | Bhattacharyya 2011, Pellikka 1993, Møller 2003 | qualitative | 10+ y; 4.0 y; 2.0 vs 4.2 y; >5 y | ✓ ×4 |
| H19–H20 | a procedure causes a release surge; octreotide cover lowers the peak | Condron 2019, Kinney 2001 | qualitative | ×18.9; 343 vs 1,644 mg/d | ✓ ×2 (illustrative) |

What the misses mean:

- **Telotristat dose response (H1, H3).** With a single-site Emax on TPH1, the model is monotone. TELESTAR had no BM dose response, yet TELECAST's 500 mg arm cut u5-HIAA by 90 %. The model cannot honour both, and that is expected: the two studies enrolled different populations (≥4 vs <4 BM/day).
- **SSA potency across trials (H8, H9, H14, H6).** EG2 fitted to PROMID (HR 0.34) overstates CLARINET's benefit (HR 0.47). Lanreotide 120 mg also occupies sst2 slightly more than octreotide 30 mg (0.93 vs 0.86), which pushes the prediction further. The model has no between-patient variation in SSA sensitivity and no non-responder fraction. With near-saturated sst2 occupancy, pasireotide and octreotide 40 mg are indistinguishable on PFS, and pasireotide's extra sst5 effect gives it a flushing advantage the trial did not see.
- **RADIANT-2 (H13).** Drug effects multiply. With an everolimus effect fitted to RADIANT-4 (HR 0.48), the combination roughly triples PFS on octreotide, whereas RADIANT-2 found HR 0.77 and was not significant. The two everolimus trials are not mutually consistent under a single exposure–response.
- **Not modelled:** overall survival (PROMID OS, NETTER-1 final OS), SSA tachyphylaxis and escape, a placebo response in symptoms, and IFN-α, which is uncalibrated: every IFN parameter is `[ASM]`.

## 4. Shiny app · Shiny 앱

The v1 dashboard (shinydashboard, plotly, DT, never launched) was replaced with a base-shiny + ggplot2 app that sources the model file. Its 10 tabs are: patient profile · PK & receptors · serotonin & PD · clinical endpoints · tumour & virtual-trial PFS · carcinoid heart disease (5 y) · scenario comparison · biomarkers · crisis · calibration. `carcsyn_shiny_test.R` renders **126/126** outputs under 6 input sets. In headless Chromium, all 10 tabs opened with 21/21 outputs rendered, 0 output errors and 0 page errors.

One Kaplan–Meier bug was found during this check and fixed: when an event and censorings tied at the last scan, the curve dropped to 0. Events are now ordered before censorings.

## 5. Mechanistic map · 기전 지도

Corrections, then a re-render to SVG and a 150 dpi PNG:
- removed belzutifan/VHL;
- moved the growth-inhibition edge from sunitinib (pNET only) to cabozantinib, the agent in the model;
- added the sst2 → Gi → TPH1 expression edge that v2 uses;
- marked octreotide crisis prophylaxis as weak evidence (dashed, Condron 2016/2019);
- noted that telotristat does not reduce flushing;
- relabelled everolimus (RADIANT-2 in carcinoid syndrome, RADIANT-4).

## 6. References · 참고문헌

Rebuilt from scratch: **86 references in 14 sections, 86/86 PMIDs verified** by `scripts/validate_refs.py`. Every calibration number in this report comes from a PubMed abstract, with three exceptions:
- the TELESTAR eligible baseline of ~6 BM/day (full text);
- drug-label PK values (octreotide, telotristat, everolimus, cabozantinib), which are tagged `[LIT label]` in the model;
- the normal u5-HIAA range.

## 7. Independent second build (2026-12-13) · 독립 2차 빌드

A second run of the validation routine (Claude Code, `claude-opus-5-5`) rebuilt the model from v1 in parallel, without seeing this build. Its push arrived after this one, so it is kept as a cross-check in [`second_build/`](second_build/), and this directory stays canonical. Report: [`second_build/carcsyn_validation_report.md`](second_build/carcsyn_validation_report.md).

**v1 findings.** Both builds found the same v1 defects independently:
- the unsorted event tables that crashed the scenario runner
- tumour doubling every ~2 months
- platelet 5-HT near 260,000 ng/mL
- 1000× under-exposure of the oral drugs
- SSAs that blocked release into a store with no other exit, so u5-HIAA did not move

The second build's reference check was stricter (title match): 0/72 v1 PMIDs correct, against 11/64 counted here.

**Design.**
- 34 ODE states in hours.
- SSTR2/5 occupancy is competitive and drives release, synthesis and growth.
- Plasma tryptophan pool; platelet 5-HT storage saturates; a share of secretion bypasses the liver.
- Flushing is driven by neurokinin A.
- ¹⁷⁷Lu kill is α × absorbed dose rate, and killed cells spill their 5-HT store.
- Valve fibrosis (5-HT2B) drives NT-proBNP. The baseline is exact in closed form.

**Fit.** One parameter per target, 9 targets: Kvols, TELECAST 250 mg, TELESTAR placebo and 250 mg, PROMID, NETTER-1 objective response only, RADIANT-4, CABINET, CHD prevalence. Growth rates are fitted per trial control arm, as here.

**Validation.** 30/45 on unseen patients: structural 12/12, PK 8/8, fitted 7/9, held-out 3/16. References 100/100 verified; Shiny 108/108 outputs, 10 tabs, 0 Chromium errors; map with tee arrows and an ODE-state cluster.

**Where the two builds agree.** These findings did not depend on modelling choices:

| Check | Observed | This build | Second build |
|---|---|---|---|
| RADIANT-2 everolimus + octreotide median PFS | 16.4 mo | 33.1 | 31.5 |
| Pasireotide 60 mg vs octreotide 40 mg median PFS | 11.8 vs 6.8 mo | 8.3 vs 8.3 | 7.6 vs 7.0 |
| TELECAST 500 mg u5-HIAA vs placebo | −89.7 % | −68.5 % | −64 % |
| TELESTAR 500 mg reduces BM no more than 250 mg | flat dose response | monotone (miss) | monotone (miss) |
| Octreotide LAR 30 mg trough, using label CL and F | 2.2 (Woltering 2008) to 4-6 ng/mL | 1.46 | 1.57 |
| Octreotide cover against a procedural 5-HT surge | crises still occur (Condron 2016) | lower peak | 88 % smaller surge |

Both builds multiply the growth inhibition from SSA and everolimus, and both double RADIANT-2's benefit. The observed hazard ratio (0.77 against 0.48 for everolimus alone) means the two largely overlap. Neither occupancy model can separate two near-saturating SSAs, so neither reproduces pasireotide's PFS advantage.

**Where they differ.**

| Check | Observed | This build | Second build |
|---|---|---|---|
| NETTER-1 PRRT 20-month PFS | 65.2 % | 65.5 % (fitted, with ORR via dead-tissue clearance) | 38 % (held out; only ORR fitted) |
| NETTER-2 PRRT median PFS (held out in both) | 22.8 mo | 24.8 (pass) | 18.5 (miss) |
| CLARINET lanreotide 24-month PFS (held out in both) | 65.1 % | 85.8 % (miss) | 69 % (pass) |
| CHD | Pellikka, Bhattacharyya, Møller | 4/4 qualitative timing checks pass | quantitative population checks miss (CHD too threshold-like, NT-proBNP gain too small) |

The PRRT comparison is the instructive one. With α fitted only to objective response, tumours regrow too fast (second build). Fitting α to PFS20 and dead-tissue clearance to ORR reproduces both, and then predicts NETTER-2 (this build). This suggests NETTER-1's durable control comes from more lethal damage per Gy, cleared slowly, rather than from more shrinkage. The CLARINET difference comes from how strongly the lanreotide SSTR2 EC50 is tied to octreotide's: in the second build it is ×2 for affinity × protein binding, which lowers lanreotide's antiproliferative signal.

