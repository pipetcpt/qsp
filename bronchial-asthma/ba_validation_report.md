# Bronchial asthma QSP model — validation report
# 기관지 천식 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (27 "compartments", never compiled) → **v2.0** (27 ODE states in days, rebuilt, plus a virtual-trial layer) |
| Verdict | **FAIL → PASS (v2), with recorded misses.** **56/61 checks** pass: structural 7/7, PK 7/8, fitted 7/7, held-out 31/35, falsifier 4/4. References **58/58** verified (v1: 17/42). Shiny **78/78** outputs render under 6 input sets; 8/8 tabs open in Chromium with 0 output errors. Map corrected and re-rendered (211 nodes, 17 clusters, 44 inhibition edges). |

To reproduce (from `bronchial-asthma/`):
1. Fitting: `Rscript ba_fit.R > ba_fit_output.txt`, about 2 min, on a training population (seed 11, n = 300 per trial).
2. Validation: `Rscript ba_validation.R > ba_validation_output.txt`, under 1 min, on an independent population (seed 2026, n = 400 per trial). It also writes `ba_calibration.csv`.

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| Code | `mcode()` failed: every compartment was declared in both `$CMT` and `$INIT` ("Duplicated model names"). **No number in the v1 directory came from a working model.** |
| Scenario runner | Even with the model compiled, the script could not run a single scenario: the ICS/LABA events used `rate = -2` without a modelled duration (mrgsolve error), and `Vd_LABA` was used inside the helper before it was defined. Omalizumab had PK and TMDD code but no scenario. |
| Steady state | Patched to compile, the untreated patient was not at rest: blood eosinophils fell from 450 to 4.5/µL within 30 days and settled at 6.7 (production 0.18/h against exit 0.04/h × 450), IL-5 rose 2.77 → 4.15 pg/mL, mucus 1.88 → 3.19, FEV1 58 → 53 % predicted, and the exacerbation "hazard" became **negative** (0.48 → −0.003 events/yr) because it was a linear sum. |
| PK / units | Hourly constants: mepolizumab t½ was right by accident, but omalizumab doses in mg were fed into a nM compartment with kon 0.55 nM⁻¹h⁻¹, and a single 300 mg dose made LSODA fail. Bioavailabilities were written in comments but never applied. |
| Drug effects | Any biologic drove blood eosinophils to ~0.1–7 cells/µL from a baseline that was itself collapsing; dupilumab and tezepelumab "depleted" eosinophils as completely as benralizumab. The 5 scenarios differed only through these artefacts. |
| Calibration | The header and README cited MENSA, CALIMA, SIROCCO, LIBERTY AIR (QUEST) and NAVIGATOR, but no output was compared with any trial number, and one deterministic patient cannot produce a rate ratio. |
| References | **17/42 PMIDs** correct. 25 pointed to unrelated records (CALIMA → quantum chemistry, SIROCCO → baseball batting, Barnes 2002 → radon in natural gas) or were invented ("A QSP model of the eosinophil life cycle in blood", "NONMEM Users Guides" with a PubMed link). CALIMA was attributed to Wechsler. |
| Map | **No inhibition arrowheads at all**: 32 inhibitory edges ("suppresses", "blocks", "neutralizes", PKA ⊣ MLCK, FOXA2 ⊣ goblet cells) were drawn as activating arrows. `splines=ortho` dropped every edge label. Trial labels were wrong: benralizumab "−51 % (CALIMA)" is SIROCCO q8w (CALIMA was −28 %), dupilumab "−48 % (LIBERTY)" is QUEST 200 mg, and the FEV1 gains (+210, +230 mL) were changes from baseline, not vs placebo. Tezepelumab was drawn as lowering IL-33 "downstream" without support. PK labels carried the v1 hourly constants. |
| Shiny | It embedded its own second copy of the model (same defects) and needed shinydashboard and plotly. |

## 2. v2 design · v2 설계

Time unit is the day. The header of `ba_mrgsolve_model.R` lists the 27 states, and every parameter is tagged `[LIT]`, `[FIT Cn]` or `[ASSUMED]`.

1. **PK (16 states)**:
   - mepolizumab, benralizumab and tezepelumab: SC depot + 2-compartment (Smith 2011, Wang 2017, Zheng 2024 and labels);
   - dupilumab: 2-compartment with parallel linear and Michaelis-Menten (target-mediated) elimination (Kovalenko 2016);
   - omalizumab: SC depot + total drug (OT) and total IgE (ET) in rapid binding equilibrium (quasi-steady state, KD 1 nM; Hayashi 2007). Free IgE is computed in closed form, and the complex is cleared like IgG. Doses follow the label table (0.016 mg/kg per IU/mL per 4 weeks);
   - inhaled corticosteroid as a K-PD exposure (µg/day fluticasone-propionate equivalent, ED50 40 µg/d from Masoli 2004). It suppresses Th2/ILC2 output, epithelial TSLP and iNOS, each relative to the patient's own background dose, so ICS step-down and withdrawal are scenarios.
2. **Type-2 network (11 PD states)**:
   - TSLP drives Th2/ILC2 activity (TH2). TSLP is partly fed back by airway inflammation, and TH2 is partly sustained by IL-4 (STAT6); both feedbacks saturate, which keeps the loop stable;
   - the IL-5 signal = TH2 × (1 − mepolizumab occupancy) × (1 − benralizumab IL-5Rα occupancy). The IL-4/IL-13 signal = TH2 × (1 − dupilumab occupancy);
   - eosinophils: marrow output (EOP) → blood (EOB, cells/µL, exit t½ ~25 h) → airway (EOT). Recruitment into the airway depends on IL-4/IL-13 (eotaxin, VCAM-1), and survival there on IL-5. Part of the airway pool is maintained in situ. Benralizumab adds NK-cell ADCC in blood, airway and marrow;
   - FeNO (IL-13 → iNOS, suppressed by ICS); IgE class switching (slow plasma-cell turnover); mast-cell FcεRI following free IgE; mucus plugging (IL-13 + eosinophils); FEV1.
3. **Exacerbations.** The hazard is `LAM0 · HR(t)`:
   - `HR = A · [fT2 · (1 − mE·RE(EOT)) (1 − mI·(1 − S13)) (1 − mM·(1 − FcεRI)) + (1 − fT2)]` with the alarmin factor `A = 1 − mA·(1 − free TSLP)`;
   - `fT2 = EOS0² / (EOS0² + 150²)` is the patient's type-2 share of risk;
   - RE saturates in airway-eosinophil depletion (KsE 0.15), so deeper depletion than anti-IL-5 adds little — the assumption behind the flat DREAM dose-response.
4. **Virtual trials.** Each trial has its own population: eosinophil distribution and inclusion threshold, IgE range, background ICS dose and duration. The rate ratio is the paired expected-count ratio (treated / placebo) on the same virtual patients; FEV1 is the mean change vs placebo at the trial's time point.

Fitted parameters (`ba_fit.R`, training population; 7 parameters fitted to 9 published numbers):

| Tag | Parameter | Target | Value |
|-----|-----------|--------|-------|
| P1 | dupilumab linear CL | 300 mg q2w trough ≈ 70 mg/L (label) | 0.128 L/d |
| C1 | IL-5-independent eosinopoiesis B5 | MENSA eosinophils −86 % | 0.098 |
| C2–C5 | mE, mI, mM, mA (joint fit) | MENSA 0.47, QUEST 0.54, NAVIGATOR 0.44, INNOVATE 0.74 | 0.744, **0**, 0.544, 0.194 |
| C6 | reversible share of lost FEV1, PHI | QUEST FEV1 +130 mL at week 12 | 0.285 |

mI, the direct risk weight of IL-4/IL-13 blockade, went to its lower bound of 0. In this structure dupilumab's benefit in QUEST is fully explained by its indirect routes: fewer airway eosinophils through blocked recruitment, and less IgE, hence less FcεRI. The data cannot identify a separate IL-13 effect on exacerbations. No parameter was changed after the held-out results were seen.

## 3. Results · 결과 (`ba_calibration.csv`)

| Group | Model vs observed |
|-------|-------------------|
| Structural 7/7 | no-drug drift 0 over 2 y (typical and 50 heterogeneous patients); 14 regimens × 3 extreme patients: 0 non-finite values, min state −1e-10; omalizumab mass balance 1.000; ODE-integrated exacerbations = trapezoid of captured HR (1.5e-4) |
| PK 7/8 | mepolizumab t½ 20.9 d (16–22), Tmax 6 d (4–8); benralizumab t½ 14.7 d (15.5); dupilumab 200 mg q2w trough 39 mg/L (~30; nonlinearity held out); tezepelumab t½ 25.9 d (~26); omalizumab t½ 20.5 d (20–30), Tmax 7.5 d |
| Fitted 7/7 | MENSA eosinophil ratio 0.14, rate ratio 0.471; QUEST 0.516, FEV1 +130 mL; NAVIGATOR 0.436; INNOVATE 0.741; dupilumab trough 70 mg/L |
| Held-out exacerbations 10/14 | **MENSA IV 0.47 (0.53); DREAM 75 mg IV 0.53 (0.52), 750/75 mg ratio 0.99 (0.92)**; DREAM+MENSA eos ≥ 500 0.34 (~0.30), < 150 0.80 (no benefit); **QUEST eos ≥ 300 0.35 (0.33)**, < 150 0.77 (n.s.); **NAVIGATOR eos < 300 0.54 (0.59), ≥ 300 0.30 (0.30), < 150 0.64 (0.61)**; PATHWAY 70/210 mg ratio 1.01 (1.31); EXTRA FeNO-high 0.69 (0.47), eos-low minus eos-high 0.19 (0.23) |
| Held-out FEV1 5/5 | MENSA +66 mL (+98); SIROCCO +115 (+159); CALIMA +115 (+116); NAVIGATOR +119 (+130); QUEST 200 mg +128 (+140) |
| Held-out biomarkers 13/13 | benralizumab blood eos 0.08 % of baseline at day 28, airway eos −93 % (−96 %); mepolizumab airway eos −64 % (−55 %), FeNO −2 %; dupilumab eos peak ×1.37 then ×0.99 at week 52, FeNO −59 %, total IgE −78 % (~−70 %); benralizumab FeNO −3 %; tezepelumab eos −44 %, FeNO −36 %, airway eos −66 %; budesonide 400 µg/d in steroid-naive asthma FeNO −65 % at day 21 |
| Falsifiers 4/4 | mepolizumab at eos 15/µL RR 0.98; omalizumab with mM = 0 RR 1.000; placebo FEV1 change 0; ICS withdrawal HR 1.93 at week 12 |

### Misses (5/61), recorded rather than tuned away

| ID | Model | Observed | Interpretation |
|----|------:|---------:|----------------|
| H4–H7 | 0.32 (all four) | SIROCCO 0.49 / 0.55, CALIMA 0.72 / 0.64 | **Benralizumab is over-predicted.** In eosinophil ≥ 300 populations fT2 ≈ 0.87, and near-complete airway depletion gives the full eosinophil benefit (mE 0.74). Two things are not captured. (1) Benralizumab is clinically no better than mepolizumab, which suggests the eosinophil-attributable risk is reached at partial depletion, more steeply than KsE = 0.15 allows. (2) SIROCCO/CALIMA enrolled patients with more exacerbations and a large placebo response (CALIMA RR 0.72), i.e. trial-level heterogeneity that a single paired-counterfactual population ignores. q4w and q8w are identical in the model because both keep IL-5Rα occupancy saturated; the trials also found no consistent difference. |
| P9 | 93.6 % | > 96 % | Median free-IgE suppression on label dosing is slightly short. Either KD is a little high (1 nM; published estimates vary) or the 30 % between-patient variability in omalizumab clearance lets high-clearance patients escape. The exacerbation effect (C5, H16, H17) depends on FcεRI, which still falls by ≈ 85 %. |

Close calls that pass but are worth noting: PATHWAY 70 vs 210 mg is flatter than observed (1.01 vs 1.31), EXTRA FeNO-high RR sits at the upper edge (0.69 vs 0.47), and the MENSA FEV1 gain is low (66 vs 98 mL).

## 4. Other checks · 기타

- **Shiny** (`ba_shiny_app.R` sources the model and needs only shiny, ggplot2 and mrgsolve). It has 8 tabs: patient profile, pharmacokinetics, type-2 network, clinical endpoints, virtual trial (negative-binomial exacerbation counts), scenario comparison, biomarkers, and calibration.
  - `testServer` rendered 13 outputs × 6 input sets, 78/78. The sets were dupilumab/QUEST, mepolizumab/MENSA, benralizumab/SIROCCO with 2,000 µg ICS, tezepelumab in an eos-60 patient, omalizumab with IgE 700, and ICS withdrawal in an extreme patient (eos 1,500, IgE 1,500, 104 weeks).
  - Launched in headless Chromium with a 40-patient virtual trial: 8/8 tabs, 0 `.shiny-output-error`. The only console message was a favicon 404.
- **References**: rebuilt from PubMed records, 58 entries in 8 sections, each annotated with the parameter or check it supports. `scripts/validate_refs.py`: 58/58 OK.
- **Map** (`ba_qsp_model.dot`):
  - All inhibitory edges now use `arrowhead=tee` (44).
  - Drug edges corrected: omalizumab ⊣ free IgE and ⊣ FcεRI; benralizumab ⊣ IL-5Rα plus ADCC of blood and airway eosinophils; dupilumab ⊣ STAT6, ⊣ eotaxin/VCAM-1, ⊣ IgE switching, and a transient blood-eosinophil rise; ICS ⊣ FeNO.
  - The unsupported tezepelumab → IL-33 edge was removed. Trial labels now give the rate ratios and FEV1 differences vs placebo, and PK labels the v2 values.
  - `splines=ortho` was replaced by `splines=true` so edge labels render.
  - Added cluster 17, which mirrors the 27 ODE states and their couplings.
  - Re-rendered to SVG and 150 dpi PNG: 211 nodes, 283 edges.

## 5. Limitations · 한계

Educational/research model.
- **Exacerbations** are an expected-count process driven by type-2 mediators plus an alarmin factor. Viral, allergen and seasonal triggers are not explicit, and the non-type-2 risk (1 − fT2) is untouched by any drug except tezepelumab.
- **Patient type-2 share.** fT2 depends on blood eosinophils only (E50 = 150/µL assumed). FeNO and IgE enter only through the drug-response pathways.
- **Not modelled:** OCS-sparing trials (SIRIUS, ZONDA, VENTURE), remodelling and airway hyperresponsiveness (map only), LABA/LAMA/SABA bronchodilation (part of the background), paediatric dosing, and anti-drug antibodies.
- **Assumptions.** The ICS response is relative to each patient's own background dose. Severe patients on 1,000 µg/d FP sit near the top of the dose-response, so step-down changes little until the dose is low. The ICS withdrawal scenario (FeNO ×5.4, HR ×2.0 at one year in the typical patient) is exploratory and uncalibrated.
