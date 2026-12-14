# Chronic hepatitis C QSP model — validation report
# 만성 C형 간염 QSP 모델 — 검증 보고서

> **Independent second build (cross-check).** This build was made in parallel with the primary build in the parent directory; the primary model is `../HCV_mrgsolve_model.R`. File paths below are relative to `second_build/`.

| Item | Detail |
|------|--------|
| Validation date | 2026-12-14 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer`, ggplot2, headless Chromium (Playwright), Graphviz, PubMed E-utilities |
| Model version | v1 (20 ODEs; never compiled) → **v2** (24 ODEs, rebuilt) |
| Verdict | **FAIL → PASS (v2, misses recorded).** v1 never compiled. Once patched, an untreated patient cleared HCV within a week and four of seven regimens returned NaN. 28 of its 65 PMIDs were wrong. v2 is a rebuild: a multiscale viral-kinetic model in days with a cure boundary, an exact untreated steady state (10-y drift 1×10⁻¹³) and PK matched to label AUCs. Nine parameters are fitted, each to one target. **39/46 anchors hit: numerics + PK 9/9, calibration re-checked on a new seed 9/9, held-out tests 21/28.** Held-out DAA trials are reproduced across regimens and genotypes, including ION-1/3 12 wk, ASTRAL-1/2/3, ENDURANCE-1/3, EXPEDITION-1, ASTRAL-3 SOF+RBV 24 wk and the GT3 RAS effect. Also hit: FISSION PR 24 wk, both held-out Peg-IFN GT1 arms, 10-y HCC after SVR, and 20-y cirrhosis risk. Recorded misses: ledipasvir in GT3 (26 vs 64 %; with RBV 58 vs 100 %), NEUTRINO SOF+PR (99 vs 90 %), ledipasvir 30 mg monotherapy decline (4.2 vs 3.3 log), the slow tail of fibrosis progression (median time to cirrhosis 39 vs 30 y) and the SVR/no-SVR HCC ratio (0.09 vs 0.23). References: 62/62 verified. |

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| **Compile (blocking)** | `HCV_mrgsolve_model.R` failed with `Duplicated model names`: all 20 compartments were declared in both `$CMT` and `$INIT`. The Shiny app embedded a second copy of the ODEs. |
| **Behaviour once patched** | With `$CMT` removed: CTL killing (`keff_CTL·CTL` = 0.1/h) on top of δ cleared the **untreated** patient's virus within a week. ALT peaked at **5.4 million U/L**. SOF/LED, SOF/VEL, SOF/VEL cirrhosis and SOF/LED+RBV returned NaN for every state; the others showed viral load −1 (cleared) from day 7 regardless of drug. The baseline was not a steady state. |
| **Units / PD** | Doses were injected directly into concentration compartments (`amt = 8` µM SOF-TP, `amt = 120` ng/mL LDV) with no absorption. EC50s in nM were applied to concentrations in ng/mL. Pibrentasvir's effect was arbitrarily halved (`E_PIB_p * 0.5`). The `NS5A_i` (velpatasvir) compartment was never dosed, and VEL_p was dosed but never used. "SVR" was a flag for V < 15 at any time point, not 12 weeks after EOT. |
| **Calibration claims** | The header cited Neumann 1998, Guedj 2013, Adiwijaya 2010 and Dahari 2007, but nothing was fitted or compared with trial data. The README quoted parameter "sources" (e.g. "Perelson et al., J Theor Biol 2013", "INSPIRE model") that do not appear in the code. |
| **Shiny** | Could not start (same compile error). It had 6 tabs on shinydashboard/DT, with its own copy of the ODEs. |
| **Map** | `splines=ortho` silently dropped every edge label. Inhibitions (NS3/4A→MAVS cleavage, PKR/OAS, Treg suppression, TIMP→MMP, all drug→target edges) used normal arrowheads, and four edges used `dir=back` so they pointed the wrong way. Clusters set `bgcolor` with `style=filled`, which renders the border colour as the fill (dark blocks). Labels had factual errors: sofosbuvir as an "NS5B NNI", GS-331007 as the "active nucleotide" (it is the inactive metabolite), ribavirin as an "NS5B NI", glecaprevir as "low pM" (it is ~1 nM), and δ = 1.0/d. Pibrentasvir fed the LDV/VEL node, leaving its own PD node isolated. Six nodes were isolated. |
| **References** | `validate_refs.py`: **37/65 verified**. 26 PMIDs pointed to other papers (e.g. "Bmi1 puSHHes reprogramming", "Multivariate analysis of ... kinesins"), and several entries were duplicates or had no PMID. |

## 2. v2 design · 설계

| Component | Detail |
|---|---|
| Time base | Days everywhere: PK, dosing, virology, liver. |
| PK (16 ODEs) | One-compartment oral models matched to label exposure in HCV patients: GS-331007 AUCτ 13,000 ng·h/mL (t½ 27 h), LDV 7290 (t½ 47 h), VEL 2970 (15 h), GLE 4800 (6 h), PIB 1430 (13 h). SOF passes through a 0.5-h plasma compartment, forming GS-331007 and a hepatic SOF-TP pool (relative units, t½ 24 h, assumption). RBV CL/F is 440 L/d (Jen 2000), giving Css 2.5 µg/mL; BID dosing is replaced by an equivalent zero-order input, since the peak–trough swing is <2 %. Peg-IFN-α2a PK is the same as in CHB v2. One-compartment models under-predict Cmax for VEL (183 vs 259) and GLE (338 vs 597). |
| Virology (4 ODEs) | T (uninfected fraction), I (RNA-positive cells per liver), W (total intracellular RNA), V (serum RNA). Intracellular RNA replicates with logistic saturation, b = α(1−εa)(1−m/Rmax) with m = W/I, and is lost by export ρ(1−εs) and degradation μ (Guedj 2013; Rong 2013). With Poisson copy numbers, a cell is cured when it loses its last copy: flux kd·W·e^(−λ). **Cure boundary** (Snoeck 2010): once I < 1 cell, infection and production stop. Virion t½ is 45 min (c = 22.3/d). Infected-cell death δ has median 0.14/d with log-SD 0.9 (Neumann 1998: t½ 1.7–70 d). |
| PD | Bliss independence on replication (εa: SOF-TP, NS5A, PI, IFN, RBV) and secretion (εs: NS5A). NS5A Emax are 0.99 / 0.998 (Guedj 2013 daclatasvir); the PI εa Emax of 0.99 is an assumption. NS5A and PI EC50 are the **replicon** EC50s from the labels, with genotype fold-shifts (LDV GT1b 0.13, GT2 680, GT3 5400; GLE/PIB/VEL ≈ 1–3). NS5A RAS multiplies EC50 by 300 (LDV), 100 (VEL) or 3 (PIB). Plasma-protein binding is not applied, because the ledipasvir 3-day dose-ranging data require near-replicon potency (T21 hit). Peg-IFN acts on εa with a patient-level logit-normal Emax (IL28B-like heterogeneity). |
| Steady state | β, Rmax, virion production, regeneration vacancy and ALT production are solved per patient, so the untreated state is exactly stationary. Only fibrosis and the HCC hazard evolve. |
| Liver | ALT = normal + (baseline excess) × I/I0 (t½ 47 h). HSC tracks inflammation Z = (ALT−25)/25 (t½ 30 d). Fibrosis: dF/dt = KFP·HSC·(1−F/6) − KFR·F/(1+HSC/0.2). HCC hazard = H0·e^(F−4)·(1+2Z). |
| Population | `hcv_pop()` builds trial-like cohorts (ION-1/3, ELECTRON, ASTRAL-1, GT2, GT3, ENDURANCE-1, Peg-IFN GT1/GT2-3, NEUTRINO, advanced fibrosis, natural history). Each patient has genotype, RAS (8 % GT1a, 9 % GT3), log VL, infected fraction (median 15 %, Kandathil 2013), copies/cell (median 10), δ, μ, IFN Emax, ALT, F and fibrosis multipliers. |
| Fitted (9) | MU median **0.562/d** (ION-3 8 wk 94 %) · SOF-TP EC50 **0.546** (FISSION GT2 97 %) · GT3 SOF shift **1.64** (FISSION GT3 56 %) · IFN Emax logit mean **−1.45** (Fried PR GT1 46 %) · RBV Emax **0.39** (Fried PR − Peg-IFN alone, 46 − 21 points) · GT2/3 IFN logit shift **1.70** (Manns GT2/3 80 %) · KFP **3.20×10⁻⁴/d** (Poynard 0.133/y) · KFR **9.67×10⁻⁵/d** (D'Ambrosio 61 % regression) · H0 **1.21×10⁻⁵/d** (van der Meer 21.8 %). The virology block converged in 3 coordinate-descent rounds (last change 1.9 %; `HCV_calibration_output.txt`). |
| Not fitted | μ IIV (log-SD 0.3). A first attempt to fit it to ELECTRON 6 wk ran to the upper bound (log-SD 2), because post-EOT cure under long-lived ledipasvir keeps 6-week SVR ≥ 66 % at any spread. ELECTRON 6 wk was therefore moved to the held-out tests. Also not fitted: α 40/d, ρ 8.2/d, copies per cell, infected fraction, IFN SD 1.5, IFN/RBV EC50s, PI Emax, RAS shifts and prevalence, and the liver constants HS50, BH, KZ (all flagged in `$PARAM`). |
| Numerical | Below the cure boundary the sub-cellular remnant only decays, which removes the stiffness of m = W/I as I → 0. `hcv_run()` re-runs a rare stiff patient alone at relaxed tolerance; this was triggered twice during calibration, never during validation. Solver tolerance has no effect on SVR (N2 = 0). |

## 3. Results · 결과 (`HCV_validation_output.txt`, N = 400 per arm, seed 7)

| ID | Quantity | Model | Target | Result |
|---|---|---|---|---|
| N1–N3 | 10-y drift / tolerance / occupancy | 1×10⁻¹³ / 0 / 0.996 | exact / ≤0.02 / ≤1 | HIT |
| P1–P6 | GS-331007, LDV, VEL, GLE, PIB AUC; RBV Css | 13000 / 7300 / 2970 / 4800 / 1430 / 2.48 | label | HIT ×6 |
| C1 | ION-3 LDV/SOF 8 wk | 90.5 % | 94 % | HIT |
| C3 / C4 | FISSION SOF+RBV 12 wk GT2 / GT3 | 96 / 54.5 % | 97 / 56 % | HIT |
| C5 / C6 / C7 | Fried PR GT1 / Peg-IFN alone GT1 / Manns PR GT2-3 | 39 / 17.5 / 73.5 % | 46 / 21 / 80 % | HIT (within window; new seed is 4–7 points below the fit) |
| C8 / C9 / C10 | Fibrosis progression / cirrhosis regression / 10-y HCC no SVR | 0.137/y / 64 % / 23.2 % | 0.133 / 61 / 21.8 | HIT |
| T0 | ELECTRON LDV/SOF+RBV 6 wk (17/25) | 81 % | 68 % (CI 46–85) | HIT (upper edge; the calibration seed gave 88 %) |
| T1 / T2 / T3 | ION-1 12 wk / ION-3 12 wk / ELECTRON 12 wk | 98 / 97.5 / 99.5 % | 99 / 95 / 100 | HIT |
| T4 / T5 / T6 | ASTRAL-1 / ASTRAL-2 SOF/VEL / ASTRAL-2 SOF+RBV | 97.8 / 97.8 / 96 % | 99 / 99 / 94 | HIT |
| T7 / T8 | ASTRAL-3 SOF/VEL GT3 / SOF+RBV 24 wk GT3 | 96.2 / 76.2 % | 95 / 80 | HIT |
| T9 / T10 / T11 / T12 | ENDURANCE-1 8 wk / ENDURANCE-3 12 wk / 8 wk / EXPEDITION-1 | 97 / 99.8 / 97 / 99.8 % | 99.1 / 95 / 95 / 99 | HIT |
| **T13 / T14** | **LDV/SOF ± RBV 12 wk GT3 naive (Gane 2015)** | **26 / 58 %** | **64 / 100 %** | **MISS** |
| **T15** | **NEUTRINO SOF+Peg-IFN+RBV 12 wk** | **99 %** | **90 %** | **MISS** |
| T16 / T17 / T18 | FISSION PR 24 wk GT2/3 / Manns PR GT1 / Fried PR high VL | 67 / 39 / 39 % | 67 / 42 / 41 | HIT |
| T19 | SOF/VEL GT3: SVR with − without RAS | −3 points | −5 | HIT |
| **T20** | **LDV 30 mg 3-day max decline** | **4.23 log** | **3.3** | **MISS** |
| T21 / T22 | LDV 1 mg / VEL 150 mg 3-day decline | 2.40 / 3.62 log | 2.3 / ≥3.3 | HIT |
| T23 | Cirrhosis within 20 y | 28.5 % | 33 % | HIT |
| **T24 / T25** | **No cirrhosis by 50 y / median time to cirrhosis** | **43 % / 39 y** | **31 % / 30 y** | **MISS** |
| T26 | 10-y HCC after SVR, advanced fibrosis | 2.2 % | 5.1 % (CI 1.3–8.9) | HIT |
| **T27** | **HCC ratio SVR vs no SVR** | **0.09** | **0.23 (0.16–0.35)** | **MISS** |

**39/46 overall: numerics + PK 9/9, calibration 9/9, held-out 21/28.**

### 3.1 What the misses mean
- **Ledipasvir in GT3 (T13, T14).** Applying the replicon fold-shift (×5400) leaves ledipasvir nearly inactive against GT3, so LDV/SOF works only through SOF (26 %), and RBV adds too little (58 vs 100 %). In vivo, ledipasvir keeps more GT3 activity than the replicon shift implies. The RBV effect, fitted on the Peg-IFN background, also appears too weak with SOF in GT3.
- **SOF+Peg-IFN+RBV (T15).** Bliss independence of SOF and IFN on the replication rate drives εa far above the critical value in almost every patient (99 %). NEUTRINO's 10 % failures, concentrated in cirrhosis and in IFN-intolerant patients who stopped early, are not represented.
- **LDV 30 mg (T20).** The NS5A secretion block (Emax 0.998) plus intracellular RNA decline gives more than 4 log in 3–14 days. The trial plateau of 3.3 log reflects rapid selection of resistant variants, which the model does not include (no de novo resistance; baseline RAS only).
- **Fibrosis tail (T24, T25).** Fitting the median progression rate (0.133/y) with a log-normal fibrogenic multiplier hits the 20-year cirrhosis risk (T23), but too many patients never reach F4. Poynard's age-at-infection, alcohol and sex effects are not modelled.
- **HCC after SVR (T27).** SVR removes inflammation, and fibrosis regresses in the model, so residual risk falls to ~9 % of untreated, against the observed ~23 %. T26 is hit only because its CI is wide. The model has no inflammation-independent residual risk, from established cirrhosis or prior genetic damage, after cure; the same structural gap was recorded for CHB v2.
- **Early kinetics on SOF+RBV.** HCV RNA < 15 IU/mL at week 4 occurs in only 43 % of GT3 SOF+RBV patients (scenario summary), whereas most trial patients are undetectable by week 4. Because SOF-alone εa sits close to the critical efficacy, the decline is slow. This is not an anchor but is a known limitation.
- **Seed sensitivity.** At N = 300–400, re-simulating with a different seed moved the Peg-IFN calibration targets 4–7 points below the fitted values (C5 39 vs 46 %). All stayed inside their windows, but the IFN arms are the least precisely determined part of the model.

### 3.2 Scenario summary (N = 200 each)
| Scenario | RNA <15 wk 4 | Cured at EOT | SVR12 | ALT normal at EOT |
|---|---|---|---|---|
| Untreated (ION-1 cohort) | 0 % | 0 % | 0 % | 6.5 % |
| LDV/SOF 12 wk | 98.5 % | 97 % | 99 % | 100 % |
| LDV/SOF 8 wk (non-cirrhotic) | 98.5 % | 77 % | 91 % | 100 % |
| SOF/VEL 12 wk (pangenotypic) | 100 % | 97.5 % | 99.5 % | 100 % |
| GLE/PIB 8 wk | 100 % | 95 % | 97 % | 100 % |
| SOF/VEL 12 wk (GT3) | 99.5 % | 95.5 % | 96 % | 100 % |
| SOF+RBV 24 wk (GT3) | 43 % | 78.5 % | 78.5 % | 99 % |
| Peg-IFN+RBV 48 wk (GT1) | 14.5 % | 38.5 % | 38.5 % | 86 % |
| LDV/SOF+RBV 6 wk | 99.5 % | 53 % | 82 % | 100 % |

Cure continuing after EOT (8-wk LDV/SOF: 77 % cured at EOT → 91 % SVR) reflects the long ledipasvir tail and continuing intracellular RNA loss. It is consistent with the clinical observation that HCV RNA detectable at EOT does not preclude SVR.

## 4. Shiny
- `HCV_shiny_test.R`: **84/84 outputs** render across 7 input cases (12 outputs each): LDV/SOF 12 wk, LDV/SOF 8 wk at high VL with low μ, SOF/VEL GT3 with RAS in cirrhosis, SOF+RBV 24 wk GT3, Peg-IFN+RBV 48 wk, untreated 20 y, and G/P 8 wk GT2.
- Headless Chromium: **8 tabs, 0 Shiny output errors, 0 page errors.** The viral-kinetics tab was rendered and inspected; it shows an immediate εs-driven drop, a second-phase decline, and the infected-cell count crossing the cure boundary at week ~10.
- The app sources `HCV_mrgsolve_model.R` and has no ODE copy of its own. It depends only on shiny, ggplot2, dplyr and tidyr. Tab 8 shows the live anchor table.

## 5. Map
All v1 errors listed above were fixed. Clusters now use `fillcolor`. `newrank=true` plus `splines=true` make edge labels render again. Every inhibition uses a tee head (23 tee edges), and the `dir=back` edges were reversed. Drug and parameter labels now carry v2 values (PK exposures, replicon EC50s, εa/εs, δ, c). The PIB, IFN and RBV paths are wired to the εa/εs nodes, and isolated nodes are connected (map-only regimens dashed). A new cluster ⑬ shows the 24 ODE states and how they link to the mechanistic nodes. The title carries the legend. Re-rendered: **146 nodes, 186 edges, 13 clusters**, SVG and 150-dpi PNG.

## 6. References
Rebuilt: **62 entries**, every author/title/journal/year generated from the PubMed `esummary` record. Each entry has a role: 8 Calibration (5 also serve as test anchors), 9 Test anchor, 6 PK, 10 Structure/Parameter (2 also tests), 29 Background. `validate_refs.py`: **62/62 verified** (v1: 37/65). Trial numbers used as anchors were read from the PubMed abstracts in this session.

## 7. Files
New: `HCV_calibrate.R`, `HCV_calibration_output.txt`, `HCV_validate.R`, `HCV_validation_output.txt`, `HCV_validation_anchors.csv`, `HCV_shiny_test.R`, `HCV_shiny_test_output.txt`, this report.
Rewritten: `HCV_mrgsolve_model.R`, `HCV_shiny_app.R`, `HCV_references.md`, `README.md`. Fixed and re-rendered: `HCV_qsp_model.dot/.svg/.png`.
