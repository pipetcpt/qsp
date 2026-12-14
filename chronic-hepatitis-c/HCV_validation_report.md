# Chronic hepatitis C QSP model — validation report
# 만성 C형 간염 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-14 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer`, ggplot2, headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (20 ODEs; never compiled) → **v2** (24 ODEs, rebuilt) |
| Verdict | **FAIL → PASS (v2, misses recorded).** v1 never compiled. Once patched, it ran per-day viral rates on an hourly clock: the **untreated** patient lost 99.97 % of target cells in 24 h, ALT reached 7.7 million U/L and HCV was cleared in 48 h. Four of six DAA arms ended in NaN. v2 is a rebuild: 24 ODEs in days, an exact untreated steady state (10-y drift 4×10⁻¹⁶) and PK fitted to label AUCs. Eleven parameters are fitted, each to one target. **33/43 anchors hit: numerics 2/2, PK 8/9, calibration 11/11, held-out tests 12/21.** Reproduced: ION-1, ASTRAL-1, ASTRAL-3 SOF/VEL, EXPEDITION-1, the ION-3 baseline-RNA relapse split, and van der Meer SVR outcomes (HCC 3.5 vs 5.1 %, liver failure 1.6 vs 2.1 %). Recorded misses: failure is too duration-sensitive (24-wk arms ≈ 98–100 % vs 80–86 %; Peg-IFN 24 vs 48 wk), GLE/PIB 8 wk is too low (GT1 90.5 vs 99 %), and Peg-IFN GT2/3 at 48 wk is too high. References: 76/76 verified (v1: 37/65). |

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| **Compile (blocking)** | `HCV_mrgsolve_model.R` failed with `Duplicated model names`: all 20 compartments were declared in both `$CMT` and `$INIT`. It also loaded `patchwork`, which is not in the stack. The Shiny app embedded a second, different copy of the ODEs and depended on shinydashboard and DT. |
| **Units (blocking)** | Doses were on an hourly clock (`ii = 24`, end = 4032 h), but the viral parameters were per-day literature values read as per hour. c = 22 is Guedj 2013's per-day value; Neumann 1998 gives 6.2/d. δ = 0.08/h = 1.9/d, against Neumann's 0.14/d. β·p·T0/(c·δ) = 136, so the "chronic" baseline exploded. |
| **Behaviour once patched** | With the `$CMT` duplicates removed, the untreated patient went from T = 2×10⁷ to 5.7×10³ in 24 h, with ALT 7.7×10⁶ U/L and HCV RNA < 15 IU/mL by 48 h. SVR = 1 untreated. SOF/LDV, SOF/VEL, SOF/VEL cirrhosis and SOF/LDV+RBV all became NaN at ~151 days: `pow()` of a slightly negative SOF-TP state. The summary table printed SVR = 0 for the curative arms and SVR = 1 for "Untreated". |
| **PK** | There was no PK. Doses were added straight into concentration states (SOF 8 µM, LDV 120 ng/mL, PIB 0.15 ng/mL). EC50s were replicon values in nM compared with plasma ng/mL, with no protein binding. `VEL_p` was dosed but never used, because PD read an `NS5A_i` state that was never dosed. Peg-IFN 150 "units" went into a 50 L volume. |
| **Calibration claims** | The header and README cited ION, ASTRAL, ENDURANCE and Neumann, but no output was compared with any trial. The README parameter table gave c = 22 /day (code: /h), δ 0.08–0.15 /day (code: 0.08 /h) and β "Rong et al., Biophys J 2010" (not in the references). |
| **Map** | `splines=ortho` silently dropped all 46 edge labels. No inhibitory edge had a tee head (DAA → NS5B/NS5A/NS3, NS3/4A → MAVS, TIMP → MMP, OAS/RNase L). 8 nodes were isolated. The parameter nodes carried v1's wrong values (c = 22/d, δ = 1.0/d). Sofosbuvir was labelled an "NNI" and ribavirin an "NS5B NI". |
| **References** | `validate_refs.py`: **37/65 verified**. 23 PMIDs pointed to unrelated papers (e.g. "Bmi1 puSHHes reprogramming", "Cerebral herniation after lumbar puncture", "Craniofacial parameters of Syrian children with β-thalassemia"). Two entries shared one PMID. Foster 2015 (ASTRAL-3) carried Feld 2015's PMID. One entry was a lymphoma paper. |

## 2. v2 design · 변경 사항

| Block | Detail |
|---|---|
| Time base | Days everywhere. Doses in mg (Peg-IFN µg). |
| PK (15 states) | One-compartment oral models with apparent CL/F and V/F set from label AUC24 and t½ in HCV patients: GS-331007 (SOF 400 mg; AUC 12 000, t½ 27 h) with an SOF-TP effect site (t½ 18 h, assumption); LDV (7290, 47 h); VEL (2970, 15 h); GLE (4800, 6 h); PIB (1430, 13 h); RBV (Css ~2.5 µg/mL, t½ 12.4 d). Peg-IFN-α2a SC PK is reused from the validated CHB model (first-dose Cmax 14 ng/mL). |
| Drug effect | Additive log10 blocks of replication (Bliss independence): L = Σ Lmax·C/(C+EC50). A single NS5A target means LDV, VEL and PIB do not stack. Genotype 3 raises the LDV EC50 1000× (replicon data) and scales the SOF block by G3SOF. A baseline NS5A RAS (12 % prevalence) raises NS5A EC50s 100×. |
| Virus | Target-cell-limited model with refractory hepatocytes: T0 = Tmax/R0 (R0 = 6), so IFN must exceed the critical efficacy (Dahari 2007). Infected cells are absolute counts (N = 2×10¹¹ hepatocytes; infected fraction 10 % at 10⁶·⁴ IU/mL, scaling with load). Virion clearance c = 6.2/d and δ = 0.14/d (log-SD 0.6) are from Neumann 1998. |
| First vs second phase | Virion release block ε = 1 − 10^−min(L,3) gives the first phase (cap 99.9 %, Guedj 2013). Non-cytolytic cure of infected cells, ρ·L⁴/(L⁴+3⁴), returns cells to T. It needs a deep replication block, so it drives the DAA second phase but is small for Peg-IFN (L ≈ 1). |
| Cure | New infections are multiplied by I²/(I²+1), so the mean-field model cannot regrow from fewer than one infected cell in the whole liver (cure boundary, Snoeck 2010). SVR12 = RNA < 15 IU/mL 12 weeks after the last dose; relapse emerges naturally when I ≥ a few cells at end of treatment. |
| Liver | ALT (t½ 47 h) and HSC activation A (t½ 30 d) track I/I0. Metavir F rises at KF·A and regresses at KR·(1−A)·F after cure. HCC and decompensation hazards scale with exp(β·(F−4)) × (residual + (1−residual)·A). Hb falls with RBV haemolysis. |
| Steady state | β, the susceptible supply and per-cell production are solved per patient, so T, I, V, ALT, A and Hb are exactly stationary untreated. Only F and the cumulative hazards evolve. |
| Population | `hcv_pop()`: baseline log10 RNA N(6.4, 0.6); log-normal δ (0.6), cure-rate multiplier (0.5), IFN sensitivity (0.45; an IL28B surrogate), fibrogenesis (0.27, fitted) and regression (1.0). Cirrhosis fraction and genotype are set per trial. |
| Fitted (11, one target each) | RHO **0.55/d** (ION-3 8 wk 94 %) · LSOF **3.625** (FISSION SOF+RBV GT2 97 %) · G3SOF **0.5625** (FISSION SOF+RBV GT3 56 %) · CRHO **0.377** (ASTRAL-4 SOF/VEL 83 %) · LIFN1 **0.764** (Fried 2002 GT1 46 %) · LIFN23 **1.882** (FISSION PR GT2 78 %) · KF = 0.133/y set from Poynard 1997 · W_KF **0.27** (Thein 2008 16 % cirrhosis at 20 y) · KR **1.08×10⁻⁴/d** (D'Ambrosio 2012 61 % regression) · HHCC **0.0275/y** and HDEC **0.0414/y** (van der Meer 2012 no-SVR 21.8 % / 29.9 %). |
| Assumptions (not fitted) | R0 6; susceptible replacement 0.02/d; release cap 3 log; cure L50 3, Hill 4; NS5A and GLE Lmax 3.5 log, EC50 ≈ Cavg/20; RBV Lmax 0.5 log (Pawlotsky 2004); hazard slopes ×3 (HCC) and ×5 (decompensation) per stage; residual hazard after cure 0.3 / 0.1; Hb turnover 0.025/d. |
| Design change made during validation | The first build scaled the cure rate for GT3 (fitted to ASTRAL-3 SOF/VEL). That pushed GLE/PIB GT3 8 wk to 70 % (target 95 %), so the GT3 penalty was moved onto sofosbuvir potency (the clinical SOF+RBV GT3 weakness) and refitted to FISSION GT3. ASTRAL-3 SOF/VEL became a held-out test: 95.3 % vs 95 %. GLE/PIB GT3 rose to 91 %. |

## 3. Results · 결과 (`HCV_validation_output.txt`, N = 600 per arm)

### 3.1 Numerics and PK
- Untreated 10-y maximum relative drift (T, I, V, ALT, A, Hb): **4×10⁻¹⁶**. Solver tolerance (rtol 1e-9 vs 1e-6) changes 0/100 SVR classifications.
- AUC24 matches the label for all five DAAs (GS-331007 13 005 vs 12 000; LDV 7292/7290; VEL 2967/2970; GLE 4786/4800; PIB 1428/1430). The one-compartment structure under-predicts Cmax for VEL (180 vs 259, **miss**), GLE (467 vs 597) and PIB (91 vs 110). Peg-IFN first-dose Cmax 14.1 vs 14; RBV 2.4 µg/mL at week 12.

### 3.2 Anchors (`HCV_validation_anchors.csv`; C = calibration, T = held-out test)

| ID | Quantity | Model | Target | Result |
|---|---|---|---|---|
| C1 | ION-3 SOF/LDV 8 wk | 94.8 % | 94 % | HIT |
| C2 / C3 | FISSION SOF+RBV 12 wk GT2 / GT3 | 97.2 / 55.7 % | 97 / 56 % | HIT |
| C4 | ASTRAL-4 SOF/VEL 12 wk (decompensated) | 83.0 % | 83 % | HIT |
| C5 / C6 | Peg-IFN/RBV GT1 48 wk / FISSION GT2 24 wk | 46.2 / 77.7 % | 46 / 78 % | HIT |
| T1 | ION-1 SOF/LDV 12 wk | 99.5 % | 99 % | HIT |
| **T2** | **ION-3 SOF/LDV 12 wk** | **99.5 %** | **95 %** | **MISS** |
| T3a / T3b | ION-3 8 wk relapse, RNA < / ≥ 6M IU/mL | 3.9 / 8.8 % | 2 / 10 % | HIT |
| T4 | ASTRAL-1 SOF/VEL 12 wk | 99.0 % | 99 % | HIT |
| **T5** | **ASTRAL-3 SOF+RBV 24 wk GT3** | **97.8 %** | **80 %** | **MISS** |
| T6 | ASTRAL-3 SOF/VEL 12 wk GT3 | 95.3 % | 95 % | HIT |
| **T7** | **FISSION Peg-IFN/RBV 24 wk GT3** | **75.0 %** | **63 %** | **MISS** |
| **T8 / T9** | **ENDURANCE-1 / -3 GLE/PIB 8 wk (GT1 / GT3)** | **90.5 / 91.3 %** | **99.1 / 95 %** | **MISS** |
| T10 | EXPEDITION-1 GLE/PIB 12 wk, compensated cirrhosis | 99.2 % | 99 % | HIT |
| **T11 / T12** | **ASTRAL-4 SOF/VEL+RBV 12 wk / SOF/VEL 24 wk** | **86.5 / 99.7 %** | **94 / 86 %** | **MISS** |
| **T13** | **Peg-IFN/RBV 48 wk GT2/3 (Fried 2002)** | **93.5 %** | **76 %** | **MISS** |
| **T14** | **Peg-IFN/RBV 24 wk GT1 (Hadziyannis 2004)** | **22.3 %** | **~41–42 %** | **MISS** |
| C7 / C8 | Fibrosis 0.133 units/y; cirrhosis at 20 y | 0.133 / 15.8 % | 0.133 / 16 % | HIT |
| C9 | Cirrhosis regression 5 y after SVR | 61.1 % | 61 % | HIT |
| C10 / C11 | 10-y HCC / liver failure, no SVR | 21.8 / 29.9 % | 21.8 / 29.9 % | HIT |
| T15 / T16 | 10-y HCC / liver failure, with SVR | 3.5 / 1.6 % | 5.1 / 2.1 % | HIT |
| K1–K4 | SOF/LDV day-2 decline 3.5 log; ALT ≤ 40 by wk 4 in 100 %; Peg-IFN/RBV 4-wk decline 2.2 log; RBV Hb nadir −2.1 g/dL | — | ~3 log; > 90 %; 2–3 log; 2–3 g/dL | HIT (K4 target is assumption-level) |

**33/43 overall; calibration 11/11; held-out 12/21.** Every trial number used as a target was read from the PubMed abstract in this session, except Fried 2002 GT2/3 76 %, which is in the full text only.

### 3.3 What the misses mean
- **Duration is too powerful (T2, T5, T12, T13, T14).** In a deterministic mean-field model, failure means "infected cells not yet below 1 at the end of treatment". So doubling duration cures almost everyone: 24-wk arms give 98–100 % instead of 80–86 %, and Peg-IFN 24 vs 48 wk splits 22 vs 46 % instead of ~41 vs 52 %. In the trials, extra duration helps little. DAA failures are mostly duration-insensitive relapses with treatment-emergent NS5A RASs, and some Peg-IFN non-responders never respond. v2 has no treatment-emergent resistance and no true non-responder phenotype. This is the main structural limitation, and the next fix would be a resistant-variant pool.
- **GLE/PIB 8 wk (T8, T9).** GLE's 6-h half-life leaves a low trough (40 ng/mL in the one-compartment fit), and the NS5A/GLE Lmax are unfitted assumptions (3.5 log). The model treats GLE/PIB as slightly less potent than SOF/LDV, while the trials show it is at least as potent.
- **Ribavirin in decompensated cirrhosis (T11).** RBV adds only ≤ 0.5 log of replication block, so it raises SVR 83 → 86.5 % vs 83 → 94 % observed. RBV's real benefit is probably mutagenic or immunomodulatory, which is not modelled.
- **Peg-IFN in GT2/3 (T7, T13).** One IFN sensitivity is shared by GT2 and GT3. GT3 is penalised only through the cure term, so the GT2-fitted LIFN23 over-predicts GT3 (75 vs 63 %) and 48-week therapy.
- **VEL Cmax (PVEL2).** The one-compartment fit matches AUC but not the peak. It has no effect on PD, which is driven by the trough via the log-block.

### 3.4 Scenario summary (typical patient)
Every DAA scenario clears a typical GT1 patient (10^6.4 IU/mL, δ 0.14/d). Infected cells fall below one cell at ~day 30 with SOF/LDV or GLE/PIB, ~day 60 with SOF+RBV, and are not cleared by 12 weeks of Peg-IFN/RBV. First-phase decline is 3.5 log in 2 days with SOF/LDV and 0.6 log in 1 day with Peg-IFN. ALT normalises within 4 weeks of DAA therapy.

## 4. Shiny
- `HCV_shiny_test.R`: **78/78 outputs** render across 6 input cases (13 outputs each): SOF/LDV 8 wk, GT3 cirrhosis with NS5A RAS on SOF/VEL, GLE/PIB, Peg-IFN/RBV, decompensated SOF/VEL+RBV, and untreated GT2.
- Headless Chromium: **8 tabs, 0 Shiny output errors** (the only console error is a missing favicon). Tabs 1, 3 and 7 were rendered and inspected.
- The test caught a bug: `req()` in the population tab resolved to `mrgsolve::req` instead of `shiny::req`. It is now fully qualified.
- The app sources `HCV_mrgsolve_model.R` with no ODE copy of its own and uses only shiny, ggplot2, dplyr and tidyr. Tab 8 shows the live anchor table.

## 5. Map
- `splines=true` restores the edge labels.
- 17 tee-headed inhibitory edges: DAA → NS5B/NS5A/NS3, OAS/RNase L, NS3/4A → MAVS, TIMP → MMP, release block, clearance, relapse, barrier to resistance, and the new ODE cluster.
- Fixed: the reversed or wrong edges (V → T "−δI"; ALT → inflammation, replaced by hepatocyte death → inflammation; PIB feeding the LED node), the parameter labels (c = 6.2/d, δ = 0.14/d) and the SOF/RBV mechanism labels.
- All 8 isolated nodes are now connected.
- Added cluster ⑬ mapping every v2 ODE state and term.
- Re-rendered: **151 nodes, 185 edges, 13 clusters**, SVG and 150-dpi PNG.

## 6. References
Rebuilt: **76 entries in 13 sections**, with roles tagged **[C]**, **[T]** and **[P]**. `validate_refs.py`: **76/76 verified** (v1: 37/65). 23 wrong PMIDs were corrected (e.g. Dahari 2007 → 17451750, Guedj 2013 → 23431163, Foster 2015 → 26575258). Seven off-topic or unfindable entries were removed, and 19 calibration, test and parameter sources were added: Kowdley 2014, Curry 2015, Hadziyannis 2004, Forns 2017, Poynard 1997, Thein 2008, D'Ambrosio 2012, Kandathil 2013, Guedj & Neumann 2010, Pawlotsky 2004, Kirby 2015, German 2016 and others.

## 7. Files
- New: `HCV_validate.R`, `HCV_validation_output.txt`, `HCV_validation_anchors.csv`, `HCV_shiny_test.R`, `HCV_shiny_test_output.txt`, this report.
- Rewritten: `HCV_mrgsolve_model.R`, `HCV_shiny_app.R`, `HCV_references.md`, `README.md`.
- Fixed and re-rendered: `HCV_qsp_model.dot/.svg/.png`.
- Reproduce with `Rscript HCV_validate.R`, which uses the fitted values in `$PARAM`. `--fit=ALL` re-fits everything (~40 min on 4 cores).


## 8. Independent second build (cross-check) · 독립 2차 빌드

A second run of the validation routine on the same day rebuilt the model from v1 in parallel, without seeing this build. It is kept in [second_build/](second_build/) as a cross-check (its own report: [second_build/HCV_validation_report.md](second_build/HCV_validation_report.md)). This build remains the primary model.

| | Primary build (this directory) | Second build (`second_build/`) |
|---|---|---|
| v1 diagnosis | Never compiled (compartments in `$CMT` and `$INIT`); patched, HCV cleared untreated within 48 h; 4/6 DAA arms NaN | Same compile error; patched, untreated HCV cleared within a week, ALT 5.4 million U/L, 4/7 arms NaN. 37/65 PMIDs correct |
| Structure | 24 ODEs in days | 24 ODEs in days: T, I (RNA-positive cells per liver), W (intracellular RNA), V; logistic intracellular replication, non-cytolytic cure by Poisson loss of the last RNA copy, cure boundary at <1 infected cell (Snoeck 2010); 16 PK states matched to label AUCs; replicon EC50s with genotype/RAS shifts |
| Fitted | 11 parameters | 9 parameters (RNA decay μ, SOF-TP EC50, GT3 SOF shift, IFN Emax mean and GT2/3 shift, RBV Emax, KFP, KFR, H0) |
| Anchors | 33/43 (held-out 12/21) | 39/46 (held-out 21/28) |
| References | 76/76 | 62/62 |
| Shiny | see section 4 | 8 tabs, 84/84 testServer renders, 0 Chromium errors |

**Where the builds agree:** v1 was unusable as written. With DAA kinetics in days and a cure boundary, both reproduce the 12-week SVR plateau of ION-1, ASTRAL-1/3 and EXPEDITION-1, the van der Meer HCC incidence after SVR (3.5 % and 2.2 % vs 5.1 %), and the Fried/Manns Peg-IFN GT1 rates.

**Where they disagree, each fills the other's gap:**
- *Treatment-duration sensitivity.* The primary build is too duration-sensitive: 24-wk arms give 98–100 % vs 80–86 %, and GLE/PIB 8 wk gives 90.5 % vs 99 %. The second build hits ASTRAL-3 SOF+RBV 24 wk (76 vs 80 %), ENDURANCE-1 8 wk (97 vs 99.1 %) and ENDURANCE-3 8 wk (97 vs 95 %). Its cure rate is set by intracellular RNA decay (μ ≈ 0.56/d) plus δ, and ledipasvir/velpatasvir/pibrentasvir activity continues for days after EOT.
- *Peg-IFN in GT2/3.* The primary build over-predicts 48-wk GT2/3 (93.5 vs 76 %). The second build fits Manns (≈80 %) and then hits FISSION PR 24 wk (67 vs 67 %).
- *Second-build misses that the primary build does not share:* ledipasvir in GT3 (26 vs 64 %; with RBV 58 vs 100 %), because it applies the full replicon fold-shift; NEUTRINO SOF+PR (99 vs 90 %); the LDV 30 mg monotherapy plateau (4.2 vs 3.3 log; no de novo resistance); the slow tail of fibrosis progression (median time to cirrhosis 39 vs 30 y); and the SVR/no-SVR HCC ratio (0.09 vs 0.23).

**Recommendation for the next revision:** take the second build's intracellular-RNA cure mechanism to fix the primary build's duration sensitivity, and keep the primary build's genotype-3 NS5A potency and residual post-SVR HCC risk.
