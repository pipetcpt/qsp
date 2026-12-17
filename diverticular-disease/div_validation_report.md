# Diverticular Disease (DIV) — Validation Report

| | |
|---|---|
| Model | `diverticular-disease/` (abbr `div`) |
| Validated | 2026-12-17 |
| Validator | Claude Code scheduled routine · `claude-opus-5-5` (Claude Opus 5.5) |
| Version before | v1.0 (20 ODE states, 6 scenarios; never compiled) |
| Version after | **v2.0** rebuild: 25 ODE states, 12 named scenarios plus virtual-population trials, one time unit (days) |
| Verdict | **FAIL → PASS.** v1.0 did not compile. v2.0: 40/40 calibration checks in band (16 used for fitting, 24 independent), 67/67 PubMed references verified, 42/42 Shiny outputs render in three input states in `testServer`, and 8/8 tabs render in headless Chromium with no errors |
| Environment | R 4.3.3, mrgsolve 2.0.1, shiny 1.8.0, ggplot2, dplyr, tidyr, Graphviz 2.43.0, Chromium via Playwright |
| Reproduce | `Rscript div_calibration_checks.R` (≈1 min) · `Rscript div_shiny_test.R` · `Rscript div_mrgsolve_model.R` |

---

## 1. What was wrong with v1.0

**It never compiled.** There were three independent build errors:

1. `$TABLE` used `PGE2_proxy` one line before declaring it.
2. `capture a b c` lists inside `$TABLE` are not valid C++ (mrgsolve stopped with "expected initializer before 'Hinchey_stage'").
3. `$ODE` read `TIME`, which is undefined there (`'self' was not declared in this scope`). It should be `SOLVERTIME`.

The Shiny app carried a second, diverging copy of the model and failed even earlier, at `library(plotly)`.

**Forced to compile, it was not a disease model.** These numbers come from a patched copy of v1 (all three errors fixed, nothing else changed):

| Defect | Evidence (patched v1, untreated unless stated) |
|---|---|
| Untreated baseline heals itself | In 30 days NF-κB fell 8 → 0.56 (−93 %), TNF-α 5 → 0.02 pg/mL and CRP 3 → 0.25 mg/L; by 90 days CRP was 0.06 mg/L. Chronic inflammation fell 15 → 0.8 and collagen recovered 0.80 → 1.00 within a year. None of the initial values was a steady state. |
| Hours mixed with days | PK rates were written in 1/h (`kCipro_elim` 0.20, `kMetro_elim` 0.12, `kRifax_elim` 0.69) in a model whose time unit is the day, so the ciprofloxacin half-life became 3.5 days. |
| Amounts treated as concentrations | Doses in mg went into compartments labelled mg/L with no volume. Ciprofloxacin reached **4,111 "mg/L"** (≈2,000× therapeutic). Mesalamine 1.6 g/day accumulated to 5,418 "mg/L", and its effect sat at Emax from day 1. |
| Acute diverticulitis without inflammation | In scenario 5 (acute episode), CRP went 0.28 → 0.22 mg/L across the "episode", and pathogens and LPS were driven to zero. |
| Flags that did nothing | `Rifax_cycle`, `Mesa_flag`, `Cipro_flag` and `Metro_flag` appeared in no equation. Scenario 6 ("fibre + rifaximin + mesalamine") contained no rifaximin dose at all. Scenario 3 dosed only the first 100 of 252 rifaximin doses, about four months of a 12-month regimen. |
| No representation of risk | Diverticulitis, recurrence and complications were not outcomes of the model. "Recurrence risk" was the algebraic expression `0.002·DivertN + 0.003·ChronInfl/100·365`. |
| Contradicted the trials | The calibration table claimed "mesalamine ↓ recurrence ~32 %". PREVENT1/2 (Raskin 2014), Kruis 2017 and the 2017 Cochrane review all found no benefit. |
| Citations | Source labels in the calibration table were wrong. "CRP ~150 mg/L, Strate NEJM 2015" does not exist. "Bharucha, Gastroenterology 2015, 36 %" is in fact AJG, and that paper reports 22 % at 10 y; 36 % at 5 y is Hall 2011. "Chabok, BMJ Open 2012" is in fact BJS. |

## 2. v2.0 design

v2.0 runs on one time unit (the day) and three clocks:

| Clock | States | Role |
|---|---|---|
| Ageing (decades) | `COLX`, `DIV` | Wall elastosis / collagen cross-linking drives diverticulum formation. Fibre enters only weakly (`aPRES` = 0.3), because a high-fibre diet does not protect against diverticulosis (Peery 2012, 2016). |
| Luminal (days–weeks) | `STOOL`, `PRES`, `COMM`, `SCFA`, `PATH`, `BARR`, `CHR`, `VH` | Fibre → stool mass and butyrogenic commensals → SCFA → barrier at the diverticular neck. Pathobionts expand in diverticular niches. Low-grade inflammation (`CHR`, calprotectin-like) drives visceral hypersensitivity (`VH`) and SUDD symptoms. Closed-form steady state at t = 0; drift 0 per year. |
| Episode (hours–days) | `TB`, `ABSC`, `NEU`, `IL6`, `CRP`, `SCAR` | A micro-perforation is a bolus into `TB`. Resident macrophages clear small inocula (threshold). Neutrophils kill bacteria. High loads are sequestered into a **bistable** abscess (Allee threshold). Antibiotics penetrate the abscess at 25 %. Post-inflammatory damage (`SCAR`, t½ ≈ 1 y) raises later hazard and VH. |
| Hazard | `CUMH` | h = H0 · DIV/(DIV+5) · PATH · ((1−BARR)/(1−BREF))^0.7 · (1 + 45·SCAR) · 0.76^((age−60)/10) · FRAIL, and P(episode) = 1 − exp(−CUMH). |
| PK | `RIFG`, `MESD`, `MESL`, `MESM`, `CIPD`, `CIPC`, `METD`, `METC` | Rifaximin as a stool concentration; delayed-release mesalamine as lumen → mucosal 5-ASA; ciprofloxacin and metronidazole as one-compartment oral models. |

**A deliberate structural claim.** Low-grade mucosal inflammation (`CHR`) drives symptoms but is **not** a term in the diverticulitis hazard. Mesalamine lowers `CHR` and therefore symptoms, yet it cannot prevent recurrence. That is what PREVENT1/2 and Kruis 2017 found. The model reproduces the null by construction and does not claim to have predicted it.

**Virtual populations** use deterministic normal-quantile quadrature, with no Monte Carlo noise:

* SUSD: lognormal, ω 2.9, fitted to the split between ≥1 and >10 diverticula.
* FRAIL: lognormal, ω 0.5, mean 1.
* VHS: lognormal, ω 0.45.
* Episode inoculum: lognormal, median 0.85, ω 0.75.

The post-episode cohort weights each virtual patient by their pre-episode hazard (size-biased selection: the people who have a first episode are the high-hazard ones). The SUDD trials enrol on an observed symptom score (model score + within-patient noise, SD 0.8) ≥ 3, so the placebo response is regression to the mean, not a fitted constant.

## 3. Calibration — computed in R (`Rscript div_calibration_checks.R`)

| Verdict | Area | Check | Observed | Model v2.0 | Band | Fit? | Source |
|---|---|---|---|---|---|---|---|
| PASS | Numerics | ODE states | ≥15 | 25 | | | library standard |
| PASS | Numerics | Drug-free luminal steady state, max relative drift per year | 0 | 0 | ≤1e-6 | | structural |
| PASS | Numerics | Most negative state, 12 scenarios | ≥ −1e-6 | −7e-9 | | | structural |
| PASS | Diverticulosis | ≥1 diverticulum, ≤50 / 51–60 / >60 y | 35 / 40 / 58 % | 31 / 45 / 57 % | ±8 pp | fit | Peery 2016 |
| PASS | Diverticulosis | >10 diverticula, ≤50 / 51–60 / >60 y | 8 / 15 / 30 % | 10 / 18 / 27 % | ±8 pp | fit | Peery 2016 |
| PASS | Diverticulosis | Prevalence ratio, fibre 28 vs 12 g/d | 1.30 (not protective) | 0.98 | 0.85–1.35 | | Peery 2012 |
| PASS | First episode | Incidence in diverticulosis (/1000 py) | 6 | 5.25 | 4–8 | fit | Shahedi 2013 |
| PASS | First episode | 11-y cumulative incidence in diverticulosis | 4.3 % | 5.5 % | 3–6 % | | Shahedi 2013 |
| PASS | First episode | Risk age 50 → 70, whole population | 4.4 % (hospitalised) | 5.6 % | 2–8 % | | Crowe 2011 |
| PASS | First episode | HR, highest vs lowest fibre fifth | 0.59 (0.46–0.78) | 0.59 | CI | | Crowe 2011 |
| PASS | First episode | HR, regular NSAID | 1.72 (1.40–2.11) | 1.71 | CI | fit | Strate 2011 |
| PASS | Acute episode | Complicated fraction | 12 % | 11.0 % | 8–18 % | fit | Bharucha 2015 |
| PASS | Acute episode | Index CRP, uncomplicated / complicated (median) | 80 / 236 mg/L | 78 / 222 | 60–100 / 173–300 | fit | Kechagias 2018 |
| PASS | Acute episode | Progression after CT-uncomplicated presentation, observation | 1.9 % | 1.5 % | 0.5–5 % | | AVOD 2012 |
| PASS | Acute episode | Progression, antibiotics | 1.0 % | 0.0 % | 0–1.5 % | | AVOD 2012 |
| PASS | Acute episode | Median recovery, observation / antibiotics | 14 / 12 d | 14.1 / 13.1 d | 10–18 / 8–16 | fit (obs) | DIABOLO 2017 |
| PASS | Acute episode | Recovery gained with antibiotics | 2 d (HR 0.91, NS) | 1.0 d | 0–4 d | | DIABOLO 2017 |
| PASS | Recurrence | 1 y | 16 % (AVOD) | 17.3 % | 10–22 % | fit | AVOD; Lanas 2013 |
| PASS | Recurrence | 2 y | 15 % (DIABOLO) – 35 % (PREVENT placebo) | 26.4 % | 14–36 % | | van Dijk 2018; Raskin 2014 |
| PASS | Recurrence | 5 y | 36 % | 34.3 % | 20–40 % | | Hall 2011 |
| PASS | Recurrence | 10 y | 22 % | 37.3 % | 20–45 % | | Bharucha 2015 |
| PASS | Recurrence | 10 y after a second episode | 55 % | 60.8 % | 40–70 % | | Bharucha 2015 |
| PASS | Treatment | Mesalamine 2.4 g/d, 2-y recurrence RR | ≈1 | 1.00 | 0.85–1.10 | | PREVENT1/2; Kruis 2017; Cochrane 2017 |
| PASS | Treatment | Rifaximin + fibre vs fibre, 1-y recurrence RR | 0.54 (10.4 vs 19.3 %) | 0.53 | 0.45–0.85 | fit | Lanas 2013 |
| PASS | Treatment | Fibre-alone arm, 1-y recurrence | 19.3 % | 15.7 % | 10–25 % | | Lanas 2013 |
| PASS | Treatment | SUDD symptom-free / mild at 12 mo, placebo / rifaximin | 39.5 / 68.9 % | 43.6 / 77.0 % | 30–50 / 55–80 | fit (placebo) | Papi 1995 |
| PASS | Treatment | SUDD rifaximin risk difference | 29.0 % (24.5–33.6) | 33.5 % | 20–38 % | | Bianchi 2011 |
| PASS | Treatment | SUDD cyclic mesalamine risk difference | 32 % (13.7 vs 46 %) | 6.4 % | 5–35 % | | Tursi 2013 |
| PASS | Treatment | Symptomatic fraction of diverticulosis | 20–25 % | 26.9 % | 15–30 % | | Bianchi 2011 |
| PASS | PK | Ciprofloxacin 500 mg Cmax | ≈2–3 mg/L | 1.62 | 1.5–3.0 | | Lettieri 1992 |
| PASS | PK | Metronidazole 500 mg TID, steady-state Cmax | ≈12–20 mg/L | 17.2 | 10–25 | | Lau 1992 |
| PASS | PK | Rifaximin 800 mg/d × 3 d, stool concentration | 7,961 µg/g | 7,970 | 4,000–12,000 | fit | Jiang 2000 |
| PASS | PK | Mesalamine 1.6 g/d, mucosal 5-ASA | 1.3 (oral, rectum) – 56 (after enema) ng/mg | 9.9 | 1–60 | | Frieri 2000; Pimpo 2010 |

**40/40 in band; 16 fitted, 24 independent.** The table rolls several checks into single rows; the script's 40 rows are the authoritative list.

**Where "in band" hides a real gap:**

* **10-y recurrence is 37 % vs Bharucha's 22 %.** The model sits between Bharucha (22 % at 10 y) and Hall (36 % at 5 y). It cannot fit both, because they differ in case definition and setting.
* **Mesalamine's SUDD effect is 6 % vs Tursi 2013's 32 %.** The model does not reproduce Tursi's large effect. It is closer to Kruis 2013, where the primary pain endpoint was not met.
* **Progression on antibiotics is 0 % vs AVOD's 1.0 %.** The model has no way for antibiotics to fail against a small abscess.
* **Ciprofloxacin Cmax sits at the lower edge.** A one-compartment model using the measured Vss (178 L) under-predicts the peak.
* **The SUDD rifaximin effect is 4.5 pp larger than the pooled meta-analytic estimate,** at the edge of its 95 % CI.

## 4. Shiny app

v1 is replaced by `div_shiny_app.R`, which sources `div_mrgsolve_model.R` and holds no model copy. It has eight tabs:

1. Patient profile
2. Drug PK
3. Luminal PD
4. Acute episode
5. Clinical endpoints
6. Scenario comparison
7. Biomarkers
8. Calibration

* `Rscript div_shiny_test.R` renders all 14 outputs in each of three input states (default; 75-year-old NSAID user with a large inoculum and no antibiotics; 35-year-old high-fibre minimum): **42/42**.
* The app was launched with `shiny::runApp` and each tab was opened in headless Chromium: 8/8 tabs, 0 `shiny-output-error`, 0 page errors.
* Bug found while testing: `req()` is masked by `mrgsolve::req`, so the app calls `shiny::req()`.

## 5. References

v1.0 had 66 entries with DOI links and no PMIDs, so none could be checked mechanically. On reading them, at least these were off-topic or misattributed:

* #19 a depression / IBS microbiota review
* #22 an anti-inflammatory depression meta-analysis
* #40 antimalarial liver injury, with an invented "diverticular" subtitle
* #51 the Mager–Jusko citation with the wrong journal and year
* #52 a calcium–bone model
* #53 the MesoRD stochastic simulator
* #62 *L. reuteri* methane in constipation, with the wrong year

The PREVENT trials, AVOD's actual results, Lanas 2013, Kechagias 2018 and the Peery colonoscopy studies were missing.

v2.0 has **67 references, all with PMIDs; `validate_refs.py` reports 67/67 titles verified**. Year, volume and first page were also checked against PubMed esummary. Every calibration number above was checked against the abstract, or for Jiang 2000 against the PMC full text.

## 6. Mechanistic map

The DOT file was kept (it is rich: 150+ nodes) and corrected:

* `splines=curved` silently dropped every edge label in Graphviz. Now `spline`.
* 21 inhibitory edges drawn as plain arrows are now red tees (`arrowhead=tee`): drug effects, TIMP-1, IL-10, defensins and others.
* Three edges claiming that chronic inflammation drives recurrence were removed. A dashed "no effect" edge now runs from mesalamine to recurrence (PREVENT1/2).
* Pressure → mucosal herniation is dashed and labelled weak (Peery 2012/2016).
* The recurrence label was corrected (it had said "25–30 % after first episode").
* The rifaximin regimen label was corrected to 400 mg BID (Papi, Lanas).
* A new cluster gives the v2 hazard structure: micro-perforation, resident clearance, tissue bacteria, bistable abscess, neutrophils, SCAR, and the hazard node.
* A second new cluster maps all 25 ODE states.

Result: 160 nodes, 12 clusters, 232 edges. Re-rendered to SVG and 150-dpi PNG.

## 7. Limitations (kept in the model README)

* The hazard is an intensity, not an event simulator. Recurrences do not feed back into `SCAR`, so the second-episode check sets `SCAR0` by hand.
* The symptom score is phenomenological, and its weights (`wVH`, `wPA`, `wPR`) were fitted to the SUDD trials.
* Fibre is a parameter, not a time-varying input. Stepping the diet up or down mid-run means changing parameters through the data set.
* Bleeding (diverticular haemorrhage), fistula, stricture and surgery are not modelled.
* Right-sided (Asian) diverticular disease is not modelled separately.
