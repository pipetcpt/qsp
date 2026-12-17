# Dilated Cardiomyopathy QSP model — validation report

| | |
|---|---|
| Model | Dilated Cardiomyopathy (`dilated-cardiomyopathy/`, abbreviation `dcm`) |
| Date (UTC) | 2026-12-17 |
| Validated by | Claude Code · `claude-opus-5-5` (Claude Opus 5.5) |
| Environment | R 4.3.3, mrgsolve 2.0.1, shiny 1.16.1, ggplot2 4.0.5, DT 0.34, Graphviz 2.43, Chromium/Playwright |
| Verdict | **FAIL → PASS (v2.0)** — v1 was rebuilt from scratch |
| Files touched | `dcm_mrgsolve_model.R`, `dcm_shiny_app.R`, `dcm_calibration_checks.R` (new), `dcm_qsp_model.dot/.svg/.png`, `dcm_references.md`, `README.md` |

---

## 1. What was wrong with v1

v1 compiled only after a change, and once it ran, nothing in it was a steady
state. The findings below are reproducible from the v1 file in the git history.

| # | Defect | Evidence |
|---|--------|----------|
| 1 | **`IL6_0` was both a `$PARAM` and the initial condition of the `IL6` compartment**, so `$MAIN` contained the self-assignment `IL6_0 = IL6_0;`. | Name collision between the parameter and the mrgsolve-generated `<cmt>_0` variable. |
| 2 | **The untreated baseline was not a steady state — not even approximately.** Every production term was a constant that did not match the stated baseline. | Aldosterone: production `0.015 × AngII = 0.75` pg/mL/h against elimination `0.20 × 200 = 40` pg/mL/h, so the stated baseline of 200 pg/mL decayed towards **3.8 pg/mL**. BNP: production 0.625 against `0.04 × 800 = 32`, so 800 pg/mL decayed towards **16 pg/mL**. TGF-β 15 → 1.5; plasma volume 7.5 → 6.25 L; eGFR 55 → 106 mL/min/1.73 m²; NE 600 → 327 pg/mL. |
| 3 | **The LVEF equation destroyed the patient within a day.** `dxdt_LVEF = net × LVEF × (1 − LVEF/55)` with `net ≈ −0.165 h⁻¹` at baseline gives −2.2 LVEF points **per hour**; LVEF hit the hard floor of 5 % in under a day of simulated time. | Deterioration terms were written as per-hour rates but sized as if they were per-year effects. |
| 4 | **Fibrosis ran to its ceiling and stayed there.** The steady state of the fibrosis equation was 2.25 against a cap of 0.60, so `Fib` was pinned at `Fib_max` in every scenario and the `if (Fib > Fib_max) dxdt_Fib = 0.0;` line froze it there. | Fibrosis could therefore never respond to spironolactone, which is the mechanism the model was supposed to show. |
| 5 | **The 6-minute walk distance went negative.** Its target was `1.8 × LVEF − 5 × IL6 − 20 × (Vol − 5)`, which at the model's own baseline is about −83 m. | The only reason the printed outputs looked plausible is that the simulation never ran long enough for the state to reach its target. |
| 6 | **Valsartan had no pharmacokinetics at all.** `C_ARB = ON_SAC × DOSE_VAL / (Vd_ENA × 1.2)` — a constant computed from the dose and from *enalapril's* volume of distribution. | The ARNI arm had a fixed, non-decaying AT1-blocker concentration. |
| 7 | **Aldosterone blockade was computed and discarded.** `Aldo_MRA = E_MRA × Aldo;` was assigned and never used in any derivative. | Spironolactone acted only through two small fibrosis terms. |
| 8 | **The ARNI benefit was attributed to the wrong mechanism:** `ARNI_LVEF × E_NEP` made neprilysin inhibition improve ejection fraction directly, while the valsartan component acted through a constant. | |
| 9 | **The Shiny app carried its own copy of the model** (`mread_cache("DCM_Shiny", tempdir(), code_dcm)` with the model text duplicated inside the app) and required `plotly`, which was not listed anywhere. | App and published model could drift apart silently. |
| 10 | **20 of 52 references were wrong**: mismatched PMIDs (e.g. the heart-rate/outcomes citation pointed at a paper on Parkinson pain, the ventricular electrophysiology modelling citation was off by one digit), entries with no PMID, and at least one citation with no corresponding PubMed record. | `python3 scripts/validate_refs.py dilated-cardiomyopathy/dcm_references.md` |
| 11 | Map defects: two separate neprilysin nodes; a two-way `BNP ↔ NT-proBNP` loop (NT-proBNP does not produce BNP — both come from proBNP-108); `SERCA2a → CalciumOverload` and `LVESV → StrokeVolume` drawn as promoting edges although both are inhibitory; a node literally named `HF` that actually meant the HCN4/If channel, with a duplicated edge into the heart rate; `Enalaprilat → CV_Death` labelled "↓16 % (CONSENSUS)" when 16 % is the SOLVD-Treatment result; no loop diuretic although every regimen implies one. | |

Because defects 2, 3 and 6 are structural, v1 could not be repaired in place: a
model whose untreated patient collapses in a day cannot be calibrated against
trials that run for years. The model was rewritten.

---

## 2. What v2.0 is

35 compartments, hours throughout, written so that **the untreated patient is a
steady state by construction**: every production term is written as
`kout × (target − state)` with the target equal to the baseline when no drug is
present, and all deterioration is carried by one explicit injury state `INJ`.
Setting `PROG = 0` therefore gives an exactly stationary heart — this is the
homeostasis test (anchors H1–H4), which v1 failed by 23 LVEF points within a day.

* **PK (16 states)** — enalapril → enalaprilat, carvedilol, spironolactone →
  canrenone, sacubitril → LBQ657, valsartan, dapagliflozin, ivabradine and
  furosemide, each depot + central, parameters fitted to the published
  single-dose pharmacokinetics (anchors PK1–PK12).
* **Neurohormonal (4)** — renin with the reactive rise under every blocker and
  under diuresis, angiotensin II, aldosterone with an ACTH/potassium-driven
  escape fraction, norepinephrine driven by the baroreflex response to cardiac
  index.
* **Inflammation and fibrosis (3)** — IL-6, TGF-β, interstitial collagen
  fraction with MR- and SGLT2-dependent turnover.
* **Cardiac (5)** — end-diastolic and end-systolic volume driven by a
  remodelling drive built from AT1 signalling, β1 signalling, fibrosis,
  congestion, inflammation and intrinsic injury; a congestion index; BNP
  (neprilysin-cleared, so it **rises** under ARNI) and NT-proBNP (renally
  cleared, so it **falls**).
* **Systemic (7)** — eGFR with its structural reference, 6-minute walk
  distance, KCCQ, injury, and the two cumulative hazards from which survival
  and hospitalisation-free survival are read as `exp(−H)`.
* The hazard model is anchored to **fixed population references**, not to each
  patient's own baseline — anchoring it on the own baseline (the first v2
  draft) made every phenotype carry the same risk and reproduced CONSENSUS
  placebo mortality as 11 % instead of 44 %.

Ten treatment scenarios (`DCM_SCENARIOS`), a two-arm virtual-trial function
(`dcm_trial`, run-in then randomisation, hazard ratio as the ratio of
cumulative hazards) and a virtual population (`dcm_vpop`) are provided.

---

## 3. Calibration and test results

`Rscript dcm_calibration_checks.R` reproduces the table below:
**55 / 58 anchors within tolerance, 29 / 31 of the anchors that were not used
for fitting.** "fitted" anchors were used to set parameters; "test" anchors were
not touched during fitting.

| ID | Anchor | Target | Model | Kind | |
|----|--------|--------|-------|------|--|
| PK1 | Enalaprilat Cmax, enalapril 10 mg (mg/L) | 0.040 | 0.029 | fitted | ✓ |
| PK2 | Enalaprilat effective half-life (h) | 11 | 10.9 | fitted | ✓ |
| PK3 | Carvedilol Cmax, 25 mg (mg/L) | 0.052 | 0.040 | fitted | ✓ |
| PK4 | Carvedilol half-life (h) | 7.5 | 6.9 | fitted | ✓ |
| PK5 | Canrenone Cmax, spironolactone 25 mg (mg/L) | 0.140 | 0.119 | fitted | ✓ |
| PK6 | Canrenone half-life (h) | 16.5 | 16.5 | fitted | ✓ |
| PK7 | LBQ657 Cmax, sacubitril 97 mg (mg/L) | 4.2 | 3.76 | fitted | ✓ |
| PK8 | LBQ657 half-life (h) | 11 | 10.0 | fitted | ✓ |
| PK9 | Valsartan Cmax, 103 mg ARNI (mg/L) | 2.2 | 1.75 | fitted | ✓ |
| PK10 | Dapagliflozin Cmax, 10 mg (mg/L) | 0.120 | 0.098 | fitted | ✓ |
| PK11 | Dapagliflozin half-life (h) | 12.9 | 12.8 | fitted | ✓ |
| PK12 | Ivabradine Cmax, 7.5 mg (mg/L) | 0.022 | 0.016 | fitted | ✓ |
| H1 | LVEF drift over 10 y with `PROG = 0` (points) | 0 | 0.000 | test | ✓ |
| H2 | LVEDV drift over 10 y with `PROG = 0` (mL) | 0 | 0.000 | test | ✓ |
| H3 | NT-proBNP drift over 10 y with `PROG = 0` (pg/mL) | 0 | 0.000 | test | ✓ |
| H4 | Healthy-phenotype LVEF drift over 10 y (points) | 0 | 0.000 | test | ✓ |
| N1 | Untreated LVEF change at 1 y (points) | −2.0 | −0.81 | fitted | ✓ |
| N2 | Untreated 1-year mortality | 0.20 | 0.193 | fitted | ✓ |
| N3 | Untreated 5-year mortality | 0.60 | 0.757 | test | ✓ |
| C1 | Carvedilol heart-rate reduction at 3 months (bpm) | −11 | −11.9 | fitted | ✓ |
| C2 | Carvedilol LVEF gain at 12 months (points) | +5.3 | +5.0 | fitted | ✓ |
| C3 | Carvedilol LVEDV change at 12 months (mL) | −11 | −13.8 | test | ✓ |
| C4 | Enalapril LVEF gain at 12 months (points) | +2.5 | +2.2 | test | ✓ |
| C5 | Reactive renin rise on enalapril, week 12 (× baseline) | 2.5 | 2.43 | fitted | ✓ |
| C6 | Aldosterone escape on ACEi at 12 months (× baseline) | 0.60 | 0.60 | test | ✓ |
| C7 | Spironolactone fibrosis reduction at 12 months | −35 % | −51 % | fitted | ✓ |
| C8 | Ivabradine added heart-rate reduction at 28 d (bpm) | −10.9 | −9.0 | fitted | ✓ |
| P1 | PARADIGM-HF NT-proBNP ratio ARNI/enalapril, week 8 | 0.71 | 0.73 | fitted | ✓ |
| P2 | PARADIGM-HF BNP ratio ARNI/enalapril, week 8 | 1.22 | 1.11 | test | ✓ |
| P3 | PARADIGM-HF composite HR | 0.80 | 0.71 | fitted | ✓ |
| P4 | PARADIGM-HF all-cause mortality HR | 0.84 | 0.79 | test | ✓ |
| P5 | PARADIGM-HF HF-hospitalisation HR | 0.79 | 0.65 | test | ✓ |
| P6 | PROVE-HF LVEF gain at 12 months (points) | +9.4 | +8.4 | fitted | ✓ |
| P7 | PROVE-HF LVEDVi change at 12 months (mL/m²) | −20 | −12.4 | test | ✓ |
| P8 | PROVE-HF NT-proBNP change at 12 months | −37 % | −57 % | test | **miss** |
| S1 | DAPA-HF composite HR | 0.74 | 0.71 | fitted | ✓ |
| S2 | DAPA-HF all-cause mortality HR | 0.83 | 0.77 | test | ✓ |
| S3 | DAPA-HF KCCQ gain at 8 months (points) | +6.1 | +7.0 | fitted | ✓ |
| S4 | DAPA-HF eGFR slope difference (mL/min/1.73 m²/y) | 1.76 | 1.52 | test | ✓ |
| S5 | SGLT2i acute eGFR dip at 2 weeks (mL/min/1.73 m²) | −3.0 | −2.3 | test | ✓ |
| B1 | COPERNICUS carvedilol mortality HR | 0.65 | 0.58 | fitted | ✓ |
| B2 | CIBIS-II / MERIT-HF beta-blocker mortality HR | 0.66 | 0.58 | test | ✓ |
| R1 | RALES spironolactone mortality HR | 0.70 | 0.74 | fitted | ✓ |
| R2 | RALES HF-hospitalisation HR | 0.65 | 0.77 | test | ✓ |
| E1 | SOLVD-Treatment enalapril mortality HR | 0.84 | 0.60 | fitted | **miss** |
| E2 | SOLVD-Treatment hospitalisation HR | 0.74 | 0.44 | test | **miss** |
| E3 | CONSENSUS placebo 6-month mortality (NYHA IV) | 0.44 | 0.31 | test | ✓ |
| E4 | CONSENSUS enalapril 6-month mortality (NYHA IV) | 0.26 | 0.24 | test | ✓ |
| I1 | SHIFT ivabradine composite HR | 0.82 | 0.83 | test | ✓ |
| I2 | SHIFT HF-hospitalisation HR | 0.74 | 0.78 | test | ✓ |
| G1 | Quadruple therapy LVEF at 12 months (%) | 39 | 38.0 | test | ✓ |
| G2 | Quadruple therapy 6MWT gain at 6 months (m) | +50 | +56 | test | ✓ |
| G3 | Comprehensive vs conventional therapy, composite HR | 0.38 | 0.49 | test | ✓ |
| W1 | LVEF fall 6 months after withdrawal (points, TRED-HF) | −8 | −7.2 | test | ✓ |
| W2 | LVEDV rise 6 months after withdrawal (mL, TRED-HF) | +25 | +18.8 | test | ✓ |
| V1 | Virtual population: LVEF gain ≥ 10 points at 1 y | 0.35 | 0.51 | test | ✓ |
| V2 | Virtual population: median LVEF gain at 1 y (points) | +9.0 | +10.0 | test | ✓ |
| V3 | Virtual population: 1-year survival on quadruple therapy | 0.93 | 0.95 | test | ✓ |

### Misses, stated plainly

* **E1/E2 (SOLVD-Treatment).** The model gives an ACE inhibitor a mortality HR
  of 0.60 and a hospitalisation HR of 0.44 against an arm that receives only a
  loop diuretic, where SOLVD reported 0.84 and 0.74. Two reasons: SOLVD patients
  were less severe than this model's reference patient (mean LVEF 25 %, but on
  digoxin and diuretics with a 4-year placebo mortality of 39.7 %, against 76 %
  at 5 years here), and the model routes most of the ACE inhibitor's benefit
  through congestion and NT-proBNP, which it reduces more than the trial
  biomarker data support. **Treat any ACE-inhibitor-versus-nothing comparison
  from this model as an upper bound on the benefit.** Comparisons between active
  regimens (ARNI vs ACEi, add-on MRA, add-on SGLT2i, add-on ivabradine) are the
  ones that reproduce their trials.
* **P8 (PROVE-HF NT-proBNP).** −57 % at 12 months against the observed −37 %;
  the same over-prediction of the natriuretic-peptide response. The LVEF and
  LVEDVi arms of the same trial are reproduced (P6, P7).
* **C7, P5, B1/B2, R2** sit inside tolerance but on the generous side: the model
  gives slightly more fibrosis regression, slightly more HF-hospitalisation
  benefit from ARNI and slightly more mortality benefit from beta-blockade than
  the trials, and slightly less hospitalisation benefit from spironolactone.
* **N3** (untreated 5-year mortality 76 % vs ~60 %) and **V1** (51 % vs ~35 %
  of the virtual population gaining ≥ 10 LVEF points) both indicate that the
  virtual patients are a little too responsive in both directions.

---

## 4. Code, Shiny and map checks

| Check | Result |
|-------|--------|
| mrgsolve build | `mcode_cache` builds and runs; 10 scenarios, a 2-arm trial function and a 200-patient virtual population all run end to end (`Rscript dcm_mrgsolve_model.R`, `Rscript dcm_calibration_checks.R`). |
| Steady state | `PROG = 0` gives zero drift in LVEF, LVEDV and NT-proBNP over 10 simulated years, for both the DCM phenotype and a healthy phenotype (H1–H4). |
| Mass balance | PK compartments are closed depot→central→elimination chains; concentrations return to zero after the last dose for every drug. |
| Shiny | The app now **sources `dcm_mrgsolve_model.R`** instead of carrying a copy. 9 tabs; `shiny::testServer` rendered 122/126 outputs across 7 input sets — the 4 remaining are the intended `validate(need(...))` messages when no drug (or only a diuretic) is selected. The app was then launched on port 7788 and all 9 tabs were opened and screenshotted in headless Chromium with no `shiny-output-error` and no console error. `plotly` was dropped; the app needs only shiny, ggplot2, dplyr, tidyr, DT and mrgsolve. |
| References | 32/52 verified before, **85/85 after**. 10 entries had the wrong PMID (e.g. the SHIFT heart-rate/outcome paper pointed at a paper on Parkinson pain; Winslow's electrophysiology review was off by one digit; the Val-HeFT entry carried an invented title), 7 cited papers had no PubMed record at all and were replaced with real ones, and 1 entry had no PMID. 33 references were added, including the 19 calibration trials and 9 clinical-pharmacokinetics papers the model is fitted to. Re-checked with `python3 scripts/validate_refs.py dilated-cardiomyopathy/dcm_references.md`. |
| Map | 11 defects corrected (section 1, item 11), a loop-diuretic node and the reactive-renin edges added, a 12th cluster added listing the 35 ODE states, and the map re-rendered to SVG and 150 dpi PNG (152 nodes, 263 edges, 12 clusters). |

## 5. How to reproduce

```bash
cd dilated-cardiomyopathy
Rscript dcm_mrgsolve_model.R        # 10 scenarios, summary table
Rscript dcm_calibration_checks.R    # the anchor table in section 3
Rscript -e 'shiny::runApp("dcm_shiny_app.R")'
dot -Tsvg dcm_qsp_model.dot -o dcm_qsp_model.svg
dot -Tpng -Gdpi=150 dcm_qsp_model.dot -o dcm_qsp_model.png
```

*Educational and research use only. This model is not validated for clinical
decision-making.*
