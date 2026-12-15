# Validation report: Cluster Headache (CH) QSP model

**Date (UTC):** 2026-12-15
**Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Position in queue:** alphabetical #105 (`cluster-headache/`)
**Environment:** R 4.3.3, mrgsolve 2.0.1, shiny 1.8, Graphviz, headless Chromium (Playwright)
**Verdict:** **FAIL → PASS** (v1 discarded, v2 rebuilt; 50/50 automated checks pass; 4 misses recorded)

---

## 1. What was checked

| Area | Method | Result |
|---|---|---|
| References | `python3 scripts/validate_refs.py`: every PMID fetched from PubMed and its title compared with the citation | v1: **33/72 correct.** 35 PMIDs pointed to unrelated papers (cardiology, Schwann cells, diabetes cost-sharing…) and were corrected. 3 cited papers could not be found and were replaced. 1 duplicate was replaced. 1 new calibration reference was added. Now **73/73** verified |
| ODEs | units, fixed point, mass balance, parameter traceability | v1 had 6 structural defects (§2). v2: the chronic-CH baseline is an exact fixed point (drift 0) and sumatriptan mass balance closes to 1.000 |
| Code | `Rscript ch_mrgsolve_model.R` | v1 **did not parse.** v2 compiles and runs all 9 preventive and 6 acute scenarios |
| Calibration | 8 RCTs (acute and preventive) | v1 could not be compared because nothing ran. v2: 20 quantitative targets met (§4) |
| Shiny | `shiny::testServer`: 21 outputs × 3 input configurations, then the app launched and every tab viewed in headless Chromium | v1 loaded `shinyWidgets`/`plotly` and called the v1 model. v2: **63/63 outputs render**, 9 tabs, 0 page errors |
| Map | direction, inhibition semantics, consistency with the ODEs | v1 had **0 inhibitory (tee) edges**: every drug "↓" edge was drawn as an activating arrow, and the PK labels contradicted the literature. Fixed and re-rendered (129 nodes, 13 clusters, 29 tee edges) |

## 2. Defects in v1

1. **Did not parse.** `$PARAM @annotated` lines such as `EMAX_TOPI : 0.35` had no description field, so mrgsolve stopped with "improper annotation format". The model, its 6 scenarios and the Shiny app had therefore never been run.
2. **No bout structure.** `BOUT_LEN`, `REMISSION` and `BOUT_TIMER` were declared and never used, and `KOUT_HYPO` was unused as well. An "episodic" bout never ended. That leaves out the main reason ECH placebo arms improve, namely spontaneous remission (−5.2 attacks/wk in Goadsby 2019).
3. **Acute drugs prevented attacks.** O2 and the triptans multiplied the *attack-generation hazard* by `(1 − acute_abort)`. Clinically, abortives end the attack in progress and have no preventive effect. As a result the model could not produce its own headline endpoint, pain relief at 15 min.
4. **Lithium unit error.** `CP_LI = LI_CENT / V_LI` gave mg/L of lithium carbonate, labelled mEq/L. 300 mg Li₂CO₃ is 8.1 mmol Li⁺, so the value was about 37× too high per mg. The 0.6-mEq/L EC50 was therefore reached at a trivial dose.
5. **Galcanezumab identical in episodic and chronic CH.** One EMAX applied to both. The phase-3 CCH trial failed (−5.4 vs −4.6; Dodick 2020), and so did the erenumab CCH RCT (Mecklenburg 2025).
6. **No steady state.** Every state started at 0, so the "untreated bout" spent about a week ramping up to its own in-bout level. The O2 "dose" was a bolus of 0.78 into an effect compartment, which made the 78 % trial result an input rather than a prediction.
7. **PK constants:** sumatriptan V 9 L / CL 18 L/h, against literature values of Vss ≈ 170 L and CL ≈ 70 L/h. Galcanezumab had no absorption lag consistent with a tmax of about 6 d.

## 3. v2 model (26 ODE states, hours)

- **PK (20):** sumatriptan SC 2-cmt; zolmitriptan IN (30 % nasal, 70 % swallowed); verapamil plus an effect site (t½ 3 d); lithium in mmol with CrCL-scaled clearance plus an effect site (t½ 7 d); topiramate; galcanezumab SC; prednisone→prednisolone plus a genomic effect site; and a suboccipital steroid depot.
- **Preventive layer:** a bout gate G(t) (logistic on/off for episodic CH, 1 for chronic) drives the hypothalamic generator GEN. GEN drives CGRP and PACAP release. The attack rate is λ = LAM·circ·(1−E_GON)·[W·CGRP_free + (1−W)·PACAP]. Verapamil, lithium, prednisolone and topiramate suppress GEN. Galcanezumab neutralises CGRP downstream. W = 0.30 in episodic CH and 0.06 in chronic CH.
- **Acute layer:** the attack in progress ends with hazard h = H0 + Hmax·E_triptan + Hmax·O2. Relief at time t is 1 − S(t). Acute drugs leave attack frequency unchanged; check E3 confirms this to 1e-9.
- **Trial context:** a single placebo/regression-to-mean fraction (0.25, onset 72 h) applies to every arm of the trial simulations. It is 0 for natural history.

## 4. Calibration results (from `ch_validation_output.txt`)

| Target | Source | Model |
|---|---|---|
| O2 relief @15 min 78 % (71–85) vs air 20 % | Cohen 2009 JAMA | 78 % vs 18 % |
| Sumatriptan 6 mg SC relief @15 min 74 % vs 26 % | SCHSG 1991 NEJM | 77 % vs 18 % |
| Zolmitriptan IN 5 / 10 mg relief @30 min 40–50 % / 62–63 % | Cittadini 2006; Rapoport 2007 | 50 % / 62 % |
| Sumatriptan Cmax 72 ng/mL, tmax ~10 min, t½ 2 h | Fowler 1991 | 74 ng/mL, 11 min, 2.0 h |
| ECH baseline 17.3–17.8/wk; Δ wk 1–3 placebo −5.2, galcanezumab −8.7 | Goadsby 2019 NEJM | 17.3; −5.0; −8.7 (difference 3.7 vs 3.5) |
| CCH Δ wk 1–12: placebo −4.6, galcanezumab −5.4 (NS) | Dodick 2020 | −4.6; difference 0.9 |
| Prednisone + verapamil wk-1 attacks 7.1 vs 9.5 (ratio 0.75) | Obermann 2021 Lancet Neurol | ratio 0.71 |
| Suboccipital cortivazol ×3: 15-d attacks 10.6 vs 30.3 (0.35) | Leroux 2011 Lancet Neurol | 0.35 |
| Lithium 800 mg/d ECH: no effect at 1 wk | Steiner 1997 | ratio 0.94 vs placebo |
| Verapamil 120 mg tid: effective by 2 wk | Leone 2000 | wk-2 ratio 0.50 |
| CCH: verapamil acts faster than lithium | Bussone 1990 | half-effect at 4 d vs 8 d |
| Lithium 900 mg/d Css 0.6–1.0 mmol/L | — | 0.63 mmol/L |

## 5. Recorded misses and limitations

1. **The placebo response is time-inconsistent across trials.** One spontaneous termination hazard gives 18 % relief at 15 min (trials 20–26 %) and 33 % at 30 min (zolmitriptan trials 21–30 %). The model sits about 3 points from each range, inside the ±5-point tolerance.
2. **Obermann 2021 absolute counts.** The model reproduces the prednisone/placebo ratio (0.71 vs 0.75). The placebo arm comes out at 13 vs 9.5 attacks in week 1, and the absolute difference at 3.8 vs 2.4 (inside the 95 % CI of 0.03–4.8). The trial's baseline frequency is not in the abstract, and the model uses the 17.3/wk baseline of the galcanezumab ECH trial.
3. **The CGRP weight in chronic CH is phenomenological.** W_CGRP_C = 0.06 was set to the failed CCH trial. It conflicts with Vollesen 2018, where CGRP infusion provoked attacks in 50 % of CCH patients. The model reproduces the trial result but does not explain it. Section F of the validation output shows that the CCH difference grows to 4.3 attacks/wk if W = 0.30.
4. **The model is deterministic and population-mean.** ≥50 % responder rates (71 % vs 53 % in Goadsby 2019) and attack-to-attack variability are not modelled. The Leone 2000 target is approximate because its abstract reports no numbers. Topiramate, melatonin, devices, octreotide, lidocaine and civamide appear on the map only, apart from topiramate, which is simulated with open-label-level evidence.

## 6. Files

| File | Status |
|---|---|
| `ch_mrgsolve_model.R` | rewritten (v2) |
| `ch_shiny_app.R` | rewritten (9 tabs, ggplot2, no plotly or shinyWidgets) |
| `ch_validation.R`, `ch_validation_output.txt`, `ch_validation_results.csv`, `ch_model_output.txt` | new |
| `ch_references.md` | 39 PMIDs corrected or replaced, 1 added (73 total) |
| `ch_qsp_model.dot/.svg/.png` | inhibition semantics, PK labels, model cluster; re-rendered at 150 dpi |
| `README.md` | updated for v2 |
