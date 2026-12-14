# Chagas Disease QSP model — validation report
# 샤가스병 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-14 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer`, headless Chromium (Playwright), Graphviz 2.43.0, PubMed E-utilities |
| Model version | v1 (66 ODEs, labelled "68") → **v1.1** (same 66 ODEs; 4 equations changed, 8 parameters changed, harness and app repaired) |
| Verdict | **FAIL → PASS (v1.1).** The code compiled and ran, but the healthy (uninfected) heart was not a steady state, which made the susceptibility covariate nearly meaningless and propped up two of v1's best trial fits. In v1.1, **13/15 genuine test anchors** fall within 0.67–1.5× (median abs(log10 ratio) 0.044). 5 calibrated anchors are matched by construction, and 5 rows that could never fail are now labelled `assumed`. Shiny **50/50** outputs render (2 input sets × 25 outputs), plus all 14 tabs in headless Chromium. All **115/115** PMIDs resolve to the cited titles, and 29 wrong first authors were corrected. |

To reproduce (from `chagas-disease/`):

1. Model, validation table and power block: `Rscript chg_mrgsolve_model.R > chg_validation_output.txt` (~5 s)
2. Shiny: `Rscript chg_shiny_test.R`, then `shiny::runApp("chg_shiny_app.R")`
3. References: titles were checked with PubMed esummary. `scripts/validate_refs.py` does not parse this file's two-column table format.
4. Map: `dot -Tsvg chg_qsp_model.dot -o chg_qsp_model.svg && dot -Tpng -Gdpi=150 chg_qsp_model.dot -o chg_qsp_model.png`

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| **Code** | Compiled and ran in 2 s, with no negative states and no non-finite output in any of the 28 scenarios. Results are insensitive to solver tolerance (rtol 1e-10 gives identical output). PK mass balance holds: the benznidazole AUC equals F·Dose/CL exactly. |
| **ODEs: homeostasis (blocking)** | The untreated chronic baseline was built carefully as an analytic steady state for the parasite and immune block, but **the heart was not**. (a) The myofibroblast autocrine gain `KM_AUTO` equals the deactivation rate `KDMFB`, so the loop has unit gain, and *normal* angiotensin II and aldosterone feed it. MFB therefore climbs to ~0.3 in any heart, infected or not. At SUSC = 0, MFB grew 3.6×, collagen 1.96× and MVD 13.7× over 20 years. (b) ET-1 relaxed from 1 to 0.49, and MVD converged to 0.30 independently of SUSC. (c) ANGII, ALDO, NE and BNP each had formation ≠ elimination, so they drifted to 0.83–0.89. Result: **an uninfected heart would fall from EF 66 % to ~42 %**, and the "never progresses" patient (S01, SUSC 0.15) reached **EF 39 % with 51 % mortality at 40 years**. Across SUSC 0.15 → 1.0, EF at 40 years only spans 39 → 18 %. |
| **ODEs: safety bookkeeping** | `ONDRUG` was a constant parameter. `TAUD` kept counting after the last dose and the neuropathy hazard kept accruing indefinitely: for a 2-week course, HNEU went from 1e-5 at day 14 to 0.017 at 2 years. Any course started later than day 0 (BENEFIT at year 25) met the day-16 rash window 9,131 days late. |
| **Calibration harness** | (a) The BENEFIT treated arm was simulated on the *relapsing* trajectory (`STERILE = 0`) and then weighted by P(cure), so "treated" was a copy of placebo and HR ≈ 0.98 was guaranteed. (b) Five of the 21 "comparable anchors" in the reported median were read-outs: A1 = 1 − PDET and A5 = PDET (parameters), A8 = 0.90 × indicator and 0.93 × indicator (observed value multiplied in), and the BENDITA placebo = q_false (parameter). (c) Anchors A7, A11, A16 and A17 were listed in the header and README but never computed. (d) The README and header described an "explicit virtual population over SUSC" that did not exist in the code. |
| **v1 fits that depended on the defect** | BENEFIT placebo composite 0.299 (obs 0.291) and LGE 11.5 g (obs 15.2) were both reached because every infected heart fibrosed. With homeostasis restored, the same patient gives composite 0.141 and LGE 3.1 g. The printed headline "the trial was ~30-fold too small" (PAF 0.18 at age 55) likewise came from the defect. |
| **PK** | Benznidazole: Cmax 6.5 mg/L after 300 mg, t½ 15 h, steady-state 3.0–9.1 mg/L (plausible). Posaconazole 400 mg bid: Cavg 1.29 mg/L (plausible). Amiodarone 200 mg/d: 0.57 mg/L with terminal t½ ~20 d (literature 40–55 d). Nifurtimox t½ 8.3 h (literature ~3 h). Carvedilol t½ 2.3 h (literature 6–10 h). None of these affect an anchor, so they are flagged, not changed. |
| **Shiny (blocking for 9 outputs)** | Tab 1's plot listed `AGE` both as a series and as the x axis; the pivot removed x and the plot never rendered. Ticking carvedilol or amiodarone built the events with `c(NULL, ev(...))`, which returns a plain list, so 8 outputs crashed with "no applicable method for `@`". Tab 5 ran benznidazole on the relapsing branch, contradicting its own subtitle, and plotted 9,000 days of pre-treatment history. |
| **References** | All 114 PMIDs resolve, and every title matches its citation. **29 citations named the wrong first author**: usually a senior or middle author, sometimes an author not on the paper at all, e.g. "Lewis MD, Kelly JM" for Taylor MC et al. 2021, and "Junqueira Júnior LF" for Chapadeiro E et al. 1994. CHAGASAZOL was cited through its NEJM correspondence instead of the trial report. |
| **Map** | Renders under Graphviz 2.43 (231 nodes, 30 clusters). Inhibition edges use `odiamond` consistently. It showed normal angiotensin II driving myofibroblasts unconditionally, consistent with the v1 ODE defect. |
| **Counts** | Labelled "68 ODEs" in 5 places; `$CMT` declares 66. |

## 2. Changes in v1.1 · 수정 사항

| # | Change | Why |
|---|--------|-----|
| 1 | `dMFB` is now driven by `KM_TGF·SUSC·TGFB + KM_ANG·(ANGII−1)₊ + 0.3·KM_ANG·(ALDO−1)₊ + KM_STR·STRn + KM_AUTO·MFB`; `MFB_0 = 0`; `KM_TGF` 1.5e-5 → 3.7e-5 | Healthy tone no longer fibroses. The KM_TGF increase carries the drive v1 took from normal ANGII/ALDO, so the SUSC = 1 trajectory is preserved (EF at 25 years: 39 % in v1.1 vs ~37 % in v1). |
| 2 | `dET1 = KDET1·(1 − ET1) + KET1·(0.5·TNFA + 0.5·PRHn)`; `dMVD = KMVD·SUSC·(ET1 − 1)₊·(1 − MVD) − KDMVD·MVD`; `MVD_0 = SCARH_0 = 0` | Healthy ET-1 = 1, and only the SUSC-weighted infection excess injures the microvasculature. |
| 3 | `KANG/KALD/KNE/KBNP` = 0.35/0.30/0.45/0.40 (equal to each elimination rate) | Healthy neurohormone tone = 1 exactly. |
| 4 | `dTAUD = ONDRUG·expo/(expo + 0.05)` with `expo = Σ C/EC50`; `dHNEU = KNEU·aucx·ONDRUG·CB/(CB + 0.1)`; `ONDRUG` default 1; `KNEU` 1.4e-6 → 2.4e-5 | Time on drug and the neuropathy hazard now follow exposure. KNEU was refit to STOP-CHAGAS (31.7 %) once the post-treatment accrual was gone. |
| 5 | `H0PPM`, `H0NHF`, `H0VT` × 3.78 | These hazards enter only the BENEFIT composite. They were refit to the placebo composite (0.291), and the treated arm and HR remain predictions. |
| 6 | Harness: sterilised-branch BENEFIT arm; `kind` column (test / calibrated / assumed); A7, A11, A16, A17 and A18 computed; `chg_vpop()` virtual population (SUSC lognormal, median 0.28, ω 0.8, 40 quantiles); a homeostasis row; the headline fold-difference is now computed; and the simulated HR of a sterilised patient is printed next to the `1 − f·PAF` heuristic | Section 1. |
| 7 | Shiny: tab 1 series, event combination, tab 5 branch and x range, and the tab 10 subtitle (it said nothing was fitted; three points are calibration) | Section 1. |
| 8 | References: 29 first authors corrected; CHAGASAZOL now cites PMID 24827034, with the correspondence kept as a second row (115 links) | Section 1. |
| 9 | Map: HOST_RISK = SUSC with a lognormal note, a SUSC gate on the ET-1/spasm edge, and ANGII→MFB labelled "excess over normal tone only"; SVG and 150-dpi PNG re-rendered | Keeps the map consistent with the ODEs. |

## 3. Results · 결과

The full table is in `chg_validation_output.txt` and README §3. Summary:

| Check | Result |
|-------|--------|
| Homeostasis, SUSC = 0, 40 years | EF change −0.65 points (v1: ≈ −24). Parasite and immune drift < 0.4 %. |
| Natural history by SUSC (EF at 40 y) | 0.15 → 60 % · 0.30 → 55 % · 0.55 → 44 % · 0.80 → 32 % · 1.0 → 19 % |
| A18, cardiomyopathy within 40 y (calibrated by SUSC_MED) | 0.30 / 0.30 |
| **A16, incident cardiomyopathy, years 20–30** | **11.6 vs 13.8 /1000 py (0.84)**: an untouched prediction of the virtual population |
| A17, mortality in established cardiomyopathy | 121 vs 80.9 /1000 py (1.50): miss, because the EF<50 definition skews severe |
| BENDITA duration/dose family (cure saturation) | 4 wk 0.897 vs 0.89; 150 mg 0.893 vs 0.83; 2 wk 0.835 vs 0.83 (calibrated). A 7-day course is predicted at 0.63, a falsifiable prediction. |
| STOP-CHAGAS day 180 | BZN 0.90 vs 0.867; posaconazole 0.10 vs 0.133 |
| A10, posaconazole PCR+ at day 360 | 1.00 vs 0.84. Baseline PBLD (0.595) is only 19 % above the LOD (0.5), so after posaconazole stops, the damped predator–prey rebound flips PCR status from day to day. |
| BENEFIT, treated arm / HR (sterilised branch) | 0.266 vs 0.275; HR **0.90** vs 0.93 (95 % CI 0.81–1.07) |
| A13, LGE | 3.1 vs 15.2 g (0.21): miss, because the LGE read-out is ad hoc |
| A14, severe CCC annual mortality | all-cause 0.081 vs 0.079; SCD 0.020 vs 0.026; pump failure 0.032 vs 0.035; stroke 0.0022 vs 0.004 |
| A7, BENDITA 2-wk discontinuation | 4.2 % vs 0/30 (95 % CI 0–11.6 %) |
| Shiny | 50/50 `testServer` outputs; 14/14 tabs render in headless Chromium with no output errors and no page errors |

**What changed in the model's message.** v1 said BENEFIT failed because the parasite-attributable fraction at 55 was ~0.18, which made the trial "~30-fold too small". In v1.1 the PAF at 55 is 0.32 and the shortfall at f = 0.20 is ~9-fold. A new finding sits alongside it: a patient *fully sterilised* at 55 still has a 5.4-year composite HR of 0.90, not the 0.68 that `1 − PAF` implies. Over a trial-length horizon, events are carried by substrate that is already there (scar heterogeneity, denervation, low EF). The BENEFIT null therefore follows from the model's structure even with perfect parasitological cure, so the conclusion that earlier treatment is what matters is reinforced rather than weakened.

## 4. Remaining limitations · 남은 한계

1. LGE is under-predicted 5-fold. It needs a focal replacement-fibrosis state rather than a read-out of the diffuse collagen fraction.
2. Mortality in established cardiomyopathy is over-predicted 1.5× (definition mismatch).
3. Posaconazole late-PCR anchors sit on a knife edge set by `LOD_PCR` relative to the baseline PBLD.
4. Baseline event hazards are not cardiac-specific: a healthy heart carries ~22 % 40-year "cardiac" mortality.
5. Atrial fibrillation does not emerge (stroke 0.56×). Several PK half-lives are off (Section 1). The strain scenario (STRAIN = 8) barely changes cure (0.999).
6. Five anchors (A1, A5, A8 ×2, BENDITA placebo) are model assumptions, not tests. They remain in the table, labelled `assumed`.
