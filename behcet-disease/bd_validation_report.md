# Behçet's Disease QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.42, PubMed E-utilities |
| Model version | v1.0 (22 compartments, never compiled) → **v2.0** (37 ODE states, time in days; rebuilt) |
| Verdict | **FAIL → PASS (v2), 46/48 checks.** v1 did not compile: 12 compartments were listed in `$CAPTURE`, and 4 parameters (`TH1_0`, `TH17_0`, `TREG_0`, `IL6_0`) clashed with compartment initial values. Its scenarios crashed: `ev()` was called on data frames, `rate = -2` was used with no duration, and `rbind` was applied to mismatched event tables. Patched to run, it had no steady state. The untreated active patient's "BDCAF" rose from 8 to 49.5 on a 0–12 scale within 30 days, ocular inflammation went from 2 to 8, and Th17, the claimed dominant axis, fell from 2.8 to 1.45 untreated. Even with every mediator at its healthy normalised value of 1, the score settled at 14. Drug handling was also wrong. Prednisolone, adalimumab, apremilast and canakinumab were injected straight into plasma, with no absorption and no bioavailability (prednisolone 40 mg gave Cmax 1,861 ng/mL). An HLA-B51 ×1.4 multiplier on every synthesis rate has no support (the meta-analysis RR is ≤1.14). Only 11/42 PMIDs were correct. v2 passes 46/48 checks (8 structural, 11 PK, 12 fitted, 15 held-out, 2 falsifiers); the two misses are recorded below. Shiny: 69/70 renders under 5 input sets (the other is the intended "select a drug" message); all 8 tabs opened in Chromium with no output errors. References: 57/57 verified. |

---

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `source("bd_mrgsolve_model.R")` | `mcode()` failed: 12 compartments listed in `$CAPTURE`. With those removed, the build failed on 4 parameters (`TH1_0` …) that are mrgsolve's reserved compartment initial values. Once renamed, `ev(data.frame)` failed; after that, `rbind` failed on the combination arms. `rate = -2` with no duration would also have crashed. |
| ODEs | Patched v1 run for 2 years from its "active disease" initial values, and from the all-1 baseline | No steady state: BDCAF 8 → 49.5, OCI 2 → 8, EA 2 → 3.1, Th17 2.8 → 1.45, all within 30 days of no treatment. Each synthesis rate equalled its degradation rate but was multiplied by `HLAB51_factor = 1.4`, so the fixed point could never be the baseline. "BDCAF" was an ODE accumulator with 0.1/h decay, not a score. |
| PK | Patched v1 | Colchicine was the only drug dosed through a gut compartment with F. Prednisolone 40 mg was given as a bolus into plasma (Cmax 1,861 ng/mL); adalimumab, canakinumab and apremilast had no absorption or F. |
| Calibration claims | README | "RELIEF, Vitale, Hatemi meta-analysis" were cited, but nothing in the code was compared with any trial number. |
| Calibration (v2) | 48 checks in `bd_validation.R` → `bd_calibration.csv` | **46/48 pass.** |
| Shiny | All 14 outputs forced under 5 input sets in `testServer` (reference ocular male untreated; female mucocutaneous on colchicine + apremilast; severe ocular on AZA + prednisolone + infliximab, 2 y; mild female on adalimumab loading + secukinumab + canakinumab; healthy limit with every drug, 28 d); app launched and all 8 tabs opened in Chromium | v1 needed shinydashboard, plotly, DT and patchwork and embedded its own copy of the uncompilable model. v2 sources the model file and uses base shiny + ggplot2. 69/70 renders; the one non-render is the PK tab's intended message when no drug is selected. Two crashes found in testing were fixed: infliximab and secukinumab schedules shorter than the maintenance interval. 0 output errors in the browser; the one console 404 is the favicon. |
| Map | Redrawn for the v2 equations (v1: dark theme with IL-6, STAT3, tocilizumab and Treg nodes that were not in the model) | **103 nodes, 11 clusters, 159 edges.** All 37 ODE states have double borders (checked against `$CMT` with a script). Red tee arrowheads mark inhibition or neutralisation; dashed grey marks context that is not in the equations. |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`) | v1: 11/42 correct. Wrong PMIDs included both apremilast NEJM trials, Davatchi 2009 and the canakinumab case series. Two entries (an "anti-IL-17A in Behçet uveitis" paper and an ocular review) could not be found at all. Rebuilt from PubMed records: **57/57 correct**, each annotated with where it is used. |

---

## 2. Defects found in v1

1. Did not compile (compartments in `$CAPTURE`; parameter/initial-value name clashes); every scenario runner crashed.
2. No untreated steady state: the disease score ran to 6× its scale maximum within a month.
3. Even the healthy fixed point sat above the scale (BDCAF 14 of 12).
4. Biologics and prednisolone had no absorption or bioavailability.
5. HLA-B51 multiplied every synthesis rate by 1.4; the meta-analysis RRs are 1.07–1.14 and apply to the prevalence of organ involvement.
6. No comparison with any trial; 31/42 PMIDs pointed to unrelated papers.

---

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Time and structure | Days. Drug PK (22 states) → immune core (8) → manifestations (7). | — |
| Immune core | NEU, IL-1β, TNF, Th1, Th17, IL-17A, endothelium, CRP. Each mediator relaxes to h + (1−h)·S, where S is a weighted sum of drive (innate D, adaptive DA) and of the excess (above healthy) of the free, bioactive form of the other mediators. With no drug the excess equations are linear, so the untreated fixed point is exactly e = SEV for every mediator; `$MAIN` starts there (drift < 1e-12 over 2 y). | Gül 2015; Frassanito 1999; Hamzaoui 2011; Safi 2018 |
| Manifestations | Oral, genital and skin lesions as expected counts: new-lesion rate = λ0·Fm·M², first-order healing. Ocular attacks are a hazard ∝ M_EYE^1.7. Each attack adds inflammation that resolves (faster with TNF block or glucocorticoid) and accrues visual damage. BDCAF5 is the expected number of 5 BDCAF items (oral, genital, pustule, EN, eye) present over 4 weeks. | Bhakta 1999 |
| Drive weights | Mucosal drive: IL-17/neutrophil/TNF (Th1 0.10). Ocular drive: Th1 0.60 + TNF 0.35 + neutrophil 0.05, with no IL-17 or IL-1 term; IL-1β feeds TNF and Th1 only weakly. This is what makes secukinumab and IL-1 blockade fail in the eye, as in SHIELD and EYEGUARD. | Dick 2013; Tugal-Tutkun 2018 |
| Colchicine | 2-cmt + gut (F 0.47, CL 8.5 L/h, Vss 419 L; V1 and Q fitted to Cmax 6.5 ng/mL and t½ 57.8 h) + leukocyte effect compartment; inhibits neutrophil activation (Emax 0.4) and NLRP3/IL-1β. | Ferron 1996; Leung 2015 |
| Apremilast | 2-cmt (F 0.73; fitted to Cmax 333, AUC 1970, tmax 1.5 h); unbound IC50 110 nM; inhibits Th17/IL-23 fully, TNF 0.6, neutrophils 0.5, Th1 0.2; label titration. | Hoffmann 2011; Schafer 2010 |
| Prednisolone | 1-cmt (t½ 3.2 h) + genomic effect compartment; broad suppression. | Frey 1990 |
| Azathioprine | Gut → RBC 6-TGN (t½ 9 d; ~240 pmol/8e8 RBC at 2.5 mg/kg); inhibits Th1/Th17 proliferation, so onset follows effector-pool turnover (t½ 14 d). | Armstrong 2004 |
| Anti-TNF | Adalimumab SC (F 0.64, CL 0.33 L/d, Vss 5 L) and infliximab IV (Fasanmade 2009 2-cmt); neutralise free TNF with serum IC50 2 µg/mL. | den Broeder 2002; Fasanmade 2009 |
| Secukinumab, canakinumab | Bruin 2017 and Chakraborty 2012 PK; neutralise IL-17A and IL-1β. | |
| Population | Oral-ulcer trials: propensity Fm ~ lognormal (SD 0.87), Poisson counts, entry at a flare (≥ 2 ulcers), so placebo arms improve by regression to the mean. Vision: attack frailty lognormal (SD 0.8), burn-out t½ 6.4 y (Kural-Seyahi 2003 describes the waning). | Hatemi 2015, 2019; Tugal-Tutkun 2004 |

---

## 4. Key v2 results (full table: `bd_calibration.csv`)

| Target | Source | Published | Model |
|---|---|---|---|
| Colchicine 1 mg: Cmax / t½ | Ferron 1996 | 6.5 ng/mL / 57.8 h | 6.5 / 57.8 (fitted) |
| Apremilast 20 mg: Cmax / AUC | Hoffmann 2011 | 333 / 1970 | 314 / 1962 |
| Adalimumab t½; infliximab t½; canakinumab t½ | den Broeder; Fasanmade; Chakraborty | 10–13.6 d; ~14 d; 26 d | 11.8; 12.9; 23.9 d |
| Oral ulcers at week 12, placebo / apremilast | Hatemi 2015 | 2.1 / 0.5 | 2.31 / 0.66 (fitted) |
| RELIEF complete response, placebo / apremilast | Hatemi 2019 | 22.3 / 52.9 % | 21.1 / 57.1 % (fitted) |
| RELIEF oral-ulcer AUC, placebo / apremilast; difference | Hatemi 2019 | 222.1 / 129.5; −92.6 (−130.6 to −54.6) | 203.4 / **98.8**; −104.6 (fitted) |
| Infliximab 5 mg/kg q8w, year-1 attack ratio | Takeuchi 2014 | 0.19 | 0.19 (fitted) |
| Infliximab 5 / 10 mg/kg wk 0,2,6,10: attack ratio, 14 wk | Ohno 2004 | 0.25 / 0.04 | 0.23 / **0.23** |
| Adalimumab vs infliximab | Atienza-Mateo 2019 | at least as effective | ratio 1.01 |
| Azathioprine 2-y attack ratio | Yazici 1990 | 1 vs 15 hypopyon episodes (ratio CI < 0.45) | 0.38 |
| Secukinumab 300 q2w (falsifier) | Dick 2013 SHIELD | no reduction | 0.94 |
| IL-1β blockade (falsifier) | Tugal-Tutkun 2018 EYEGUARD | no reduction | 0.83 |
| Single infliximab at attack: OCI day 7 | Sfikakis 2001 | complete suppression | 0.05 vs 0.70 untreated |
| Vision loss 5 / 10 y, male; female | Tugal-Tutkun 2004 | 21 / 30 %; 10 / 17 % | 21 / 30 % (fitted); 10 (fitted) / 15 % |
| Colchicine: oral / genital / skin reduction | Yurdakul 2001; Davatchi 2009 | oral NS, genital and EN respond | 26 / 37 / 38 % |
| Anti-TNF week 4: oral / skin ratio | Melikoglu 2005 (etanercept) | both lower | 0.40 / 0.43 |
| IL-1β blockade: oral ulcers | Grayson 2017 (anakinra) | partial | −33 % |

Scenario table at 1 year (mucocutaneous patient for lesion counts; reference ocular male for attacks), from `bd_validation_output.txt`:

| Regimen | Oral | Genital | Skin | Attacks/y | BDCAF5 |
|---|---|---|---|---|---|
| Untreated | 1.26 | 0.40 | 2.00 | 4.54 | 3.84 |
| Colchicine 0.5 mg BID | 0.93 | 0.25 | 1.23 | 4.03 | 3.48 |
| Apremilast 30 mg BID | 0.34 | 0.13 | 0.66 | 2.25 | 2.61 |
| Azathioprine 2.5 mg/kg | 0.45 | 0.19 | 0.97 | 1.84 | 2.97 |
| Infliximab 5 mg/kg q8w | 0.36 | 0.12 | 0.70 | 0.87 | 2.51 |
| Infliximab + azathioprine | 0.13 | 0.07 | 0.39 | 0.36 | 1.59 |
| Adalimumab 40 mg q2w | 0.36 | 0.12 | 0.70 | 0.88 | 2.51 |
| Secukinumab 300 mg q2w | 0.44 | 0.23 | 1.11 | 4.28 | 3.24 |
| Canakinumab 150 mg q4w | 0.83 | 0.20 | 0.98 | 3.76 | 3.25 |

---

## 5. Misses and limitations

1. **RELIEF apremilast AUC 98.8 vs 129.5** (−24 %, outside ±20 %). The two apremilast trials disagree: phase 2 gave a week-12 ratio of 0.24 (0.5/2.1) and RELIEF an AUC ratio of 0.58. The joint fit sits between them. The AUC difference (−104.6) is inside RELIEF's 95 % CI.
2. **Ohno 2004 10 mg/kg arm: 0.23 vs 0.04.** In v2 TNF neutralisation is near-saturated at both doses, because adalimumab (mean ~5 µg/mL) is clinically as effective as infliximab (mean ~15 µg/mL) (Atienza-Mateo 2019, n = 177). The ~80 % ceiling comes from non-TNF Th1 drive. A higher IC50 would reproduce Ohno's dose response (n ≈ 6 per arm, open label, before–after) but would make adalimumab clearly inferior. The larger datasets were preferred.
3. Apremilast reduces ocular attacks by ~50 % in the model. No trial tests this (RELIEF excluded major organ involvement), so it is an untested prediction.
4. The CRP level (8 mg/L in reference active disease) and the healthy fraction h = 0.33 are assumptions. Intestinal, vascular and neurological Behçet's, arthritis and thalidomide are not modelled.
5. The vision calibration uses a 1980–1998 cohort, much of which received azathioprine or ciclosporin. K_DAM is therefore an effective constant, not untreated biology.
6. The RELIEF complete-response values (52.9 / 22.3 %) come from the full text, not the abstract.

---

## 6. Files

| File | Content |
|---|---|
| `bd_mrgsolve_model.R` | v2 model, dosing helpers, scenarios, trial and vision functions |
| `bd_validation.R` / `bd_validation_output.txt` / `bd_calibration.csv` | 48 checks and their results |
| `bd_shiny_app.R` | 8-tab dashboard (sources the model) |
| `bd_qsp_model.dot/.svg/.png` | Mechanistic map (redrawn for v2) |
| `bd_references.md` | 57 verified references with their use in the model |
