# EGPA QSP model — validation report

| Item | Value |
|------|-------|
| Date (UTC) | 2026-12-18 |
| Validated by | Claude Code · `claude-opus-5-5` (Claude Opus 5.5), scheduled routine |
| Model before | v1.0 (2026-06-19), `egpa_mrgsolve_model.R`, 24 ODEs (header said 22) |
| Model after | v2.0 full rebuild, 33 ODEs, time unit = day |
| Verdict | **FAIL → PASS (v2) with 4 documented misses** |
| Checks | 34/38 pass: 5/5 structural, 3/3 input, 6/6 fit, 20/24 independent; the 4 misses are listed in §4 |
| Shiny | 90/90 outputs render in `shiny::testServer` (5 input states × 18 outputs); all 7 tabs render in headless Chromium with 0 visible output errors |
| Map | DOT rewritten to match v2.0: 186 nodes, 14 clusters, 311 edges; re-rendered SVG + 150 dpi PNG |
| References | v1: 22/60 PMIDs matched their titles (one of those, 2202311, was really the giant-cell-arteritis criteria). v2: 71/71 verified by `scripts/validate_refs.py` |
| Environment | R 4.3.3, mrgsolve 2.0.1, shiny, ggplot2, dplyr, DT, Graphviz, Chromium via Playwright |

## 1. What v1.0 did

| # | Defect | Evidence |
|---|--------|----------|
| 1 | **Did not compile.** Parameters `IL5_0` and `ANCA_0` collide with the initial-value names mrgsolve generates for compartments `IL5` and `ANCA`. | `error: redeclaration of 'const double& IL5_0'` — the script stopped at `mcode()`; none of the six scenarios or plots had ever run. The Shiny app carried a second, separate copy of the same model (same bug) and needed `shinydashboard` and `plotly`, which are not in the stack. |
| 2 | **No steady state** (forced to run by renaming the two parameters). | Untreated: blood eosinophils 5,000 → 33,000/µL in one week and 35,600/µL thereafter; serum IL-5 0.25 → 1.6 nM (≈ 40 ng/mL — physiological serum IL-5 is a few pg/mL); IgE 350 → 17 kU/L. |
| 3 | **Prednisolone unit errors.** Doses were entered in µmol, concentrations treated as µg/L, then compared with an EC50 in ng/mL. CL 0.32 L/h gave a 21-h half-life (real ≈ 3 h). | Plasma prednisolone reached 3,700 ng/mL; yet because the effect used µmol/L against EC50 = 120 ng/mL, prednisolone alone left eosinophils at 34,800/µL vs 35,600 untreated. |
| 4 | **Benralizumab had no depletion mechanism** (modelled as an IL-5 blocker with Kmax 0.9). | Eosinophils 9,500/µL at week 52 on benralizumab (real: ≈ 0 within 24 h). |
| 5 | **Rituximab and cyclophosphamide** had mismatched units; rituximab "bound CD20" with no target pool. | ANCA rose from 0.5 to 0.83 during cyclophosphamide; ANCA at week 52 was the same with or without rituximab. |
| 6 | **Calibration claims were false.** "Remission 28 % vs 3 % (MIRRA)". | No scenario ever reached the model's own remission flag (BVAS ≤ 1); the minimum BVAS anywhere was 3.1. |
| 7 | **BVAS** was a sum that credited blood eosinophils and ANCA titre, which BVAS v3 does not score. | — |
| 8 | **References**: 38/60 PMIDs pointed at unrelated papers (micafungin in infants, E. histolytica DNA probes, helveticin genes, membrane-protein folding, …). | `validate_refs.py`: 22/60 |
| 9 | **Map semantics**: all drug effects drawn as activating arrows labelled "↓"; mepolizumab complex drawn as acting on eosinophils; benralizumab drawn as an IL-5Rα blocker; several arrows ran effect → cause (apoptosis → blood eosinophils, FFS → its components). | DOT review |

## 2. v2.0 design

* **Untreated active EGPA is an exact steady state.** Every PD state is set in `$MAIN` from the algebraic fixed point (check S1: 5-y drift 1.2e-10 across five phenotypes). A healthy patient (DZ = 1) has 150 eosinophils/µL; active EGPA (DZ = 6) has 2,690/µL.
* **IL-5 axis.** Th2/ILC2 activity drives IL-5; free IL-5 drives eosinopoiesis through two marrow maturation compartments (8-d transit) with an IL-5-independent floor (F_IND = 0.3 → mepolizumab Imax 85 %), blood egress (t½ 18 h) and tissue survival.
* **Mepolizumab** binds free IL-5 (quasi-equilibrium, functional KD 0.04 nM); the complex is cleared at 0.1/d, so total IL-5 rises while free IL-5 falls. Two-compartment SC PK from Smith 2011.
* **Benralizumab** binds IL-5Rα and kills eosinophils by ADCC in marrow (E2), blood and tissue; it does not neutralise IL-5. PK from Yan 2019.
* **Glucocorticoid** is a daily-dose state (mg/d) feeding prednisolone (t½ 3.1 h, daily-average concentration) and an effect site. It inhibits Th2/ILC2 drive and eosinopoiesis, increases blood clearance and tissue apoptosis of eosinophils, and suppresses vasculitic, airway and plasmablast activity.
* **BVAS-driven taper controller.** When BVAS is 0 the dose is tapered (1.5 %/d + 0.05 mg/d per day); BVAS ≥ 3 sets a relapse flag that raises the dose toward 15 mg/d. This reproduces the investigator-driven taper of MIRRA/MANDARA and makes "remission" (BVAS 0 and prednisone ≤ 4 mg) and "relapse" emergent model outputs rather than inputs.
* **Active vs chronic phase.** The Th2 drive is DZ·(FCHR + (1 − FCHR)·PHASE); PHASE resolves under glucocorticoid (and faster with cyclophosphamide/B-cell depletion). Without it, every patient needed ~18 mg/d forever.
* **ANCA arm.** CD20+ precursors → B cells → plasmablasts → MPO-ANCA (IgG t½ 21 d). ANCA-mediated neutrophil injury needs cytokine priming from Th2 activity, so ANCA titres can persist in remission (as observed) while GC still controls ANCA+ vasculitis.
* **IL-5-independent airway disease** (IL-13/IgE) explains why anti-IL-5 cannot withdraw GC in every patient.
* **Exacerbation triggers** (infection/allergen): per-patient Poisson events (4/yr × gamma-distributed patient multiplier) that transiently raise Th2 drive.
* **Virtual population.** 1,000 newly diagnosed patients (DZ, GC EC50, IL-13 share, FCHR log-normal; 31 % MPO-ANCA+). All receive 1 mg/kg prednisone with the BVAS-driven taper for a year; patients still on 7.5–50 mg/d at one year (365/1,000) form the relapsing/refractory trial population. The same population run from diagnosis reproduces CHUSPAN and REOVAS.
* **Organ injury**: neuropathy, myocarditis → irreversible fibrosis → LVEF, ANCA-related renal injury → eGFR, airway → FEV1, VDI-like damage, cumulative GC.
* **12 scenarios, 5 phenotypes.** The Shiny app sources the model file, so the app, the demo and the check suite run the same equations.

## 3. Results (`Rscript egpa_validation_checks.R`)

| ID | Kind | Check | Model | Target | Accept | Result | Source |
|----|------|-------|-------|--------|--------|--------|--------|
| S1 | structural | Untreated 5-y max relative drift, 17 PD states x 5 phenotypes | 1.21e-10 | 0 | [0, 1e-06] | PASS | steady state solved in $MAIN |
| S2 | structural | Negative state values, 12 scenarios x 5 phenotypes | 0 | 0 | [0, 0] | PASS | - |
| S3 | structural | Mepolizumab mass balance: CL x AUC / (F x dose) | 1 | 1 | [0.999, 1.001] | PASS | - |
| S4 | structural | Healthy (DZ = 1) blood eosinophils (cells/uL) | 150 | 150 | [100, 300] | PASS | normal range |
| S5 | structural | Untreated active EGPA blood eosinophils (cells/uL) | 2687 | >1500 | [1500, 10000] | PASS | EGPA hypereosinophilia (Comarmond 2013; ACR/EULAR 2022) |
| P1 | input | Mepolizumab terminal half-life (d) | 17.65 | ~20 | [15, 25] | PASS | Smith 2011 |
| P2 | input | Benralizumab terminal half-life (d) | 14.91 | 15.5 | [13, 18] | PASS | Yan 2019 |
| P3 | independent | Benralizumab 30 mg Q8W steady-state Cavg (ug/mL) | 1.084 | 1.066 | [0.8, 1.35] | PASS | Chia 2019 |
| P4 | input | Prednisolone elimination half-life (h) | 3.119 | 2.5-3.5 | [2, 4] | PASS | Rose 1981 |
| D1 | fit | Mepolizumab maximal blood eosinophil reduction (%) | 84.46 | ~85 | [78, 90] | PASS | Smith 2011 |
| D2 | fit | Mepolizumab IC50 for blood eosinophils (ug/mL) | 0.28 | 0.45 | [0.2, 0.8] | PASS | Smith 2011 |
| D3 | independent | Benralizumab 100 mg SC q4w: blood eosinophils day 28 (% change) | -99.85 | -100 | [-100, -95] | PASS | Laviolette 2013 |
| D4 | independent | Benralizumab: IL-5Ra+ marrow eosinophils day 28 (% change) | -97.95 | undetectable | [-100, -90] | PASS | Laviolette 2013 |
| D5 | independent | Benralizumab 100 mg q4w x3: tissue eosinophils day 84 (% change) | -100 | -95.8 | [-100, -85] | PASS | Laviolette 2013 (airway mucosa) |
| M1 | fit | MIRRA placebo: remission at weeks 36 and 48 (%) | 2.466 | 3 | [0, 7] | PASS | Wechsler 2017 |
| M2 | fit | MIRRA mepolizumab 300: remission at weeks 36 and 48 (%) | 31.51 | 32 | [25, 39] | PASS | Wechsler 2017 |
| M3 | independent | MIRRA placebo: >=24 weeks accrued remission (%) | 4.658 | 3 | [0, 9] | PASS | Wechsler 2017 |
| M4 | independent | MIRRA mepolizumab: >=24 weeks accrued remission (%) | 33.42 | 28 | [20, 38] | PASS | Wechsler 2017 |
| M5 | independent | MIRRA placebo: no remission at any time (%) | 85.75 | 81 | [70, 90] | PASS | Wechsler 2017 |
| M6 | independent | MIRRA mepolizumab: no remission at any time (%) | 59.73 | 47 | [37, 57] | MISS (documented) | Wechsler 2017 |
| M7 | independent | MIRRA annualised relapse rate ratio, mepolizumab/placebo | 0.4466 | 0.50 | [0.36, 0.7] | PASS | Wechsler 2017 (95% CI) |
| M8 | independent | MIRRA placebo annualised relapse rate | 0.5644 | 2.27 | [1.6, 3] | MISS (documented) | Wechsler 2017 |
| M9 | independent | MIRRA mepolizumab annualised relapse rate | 0.2521 | 1.14 | [0.8, 1.5] | MISS (documented) | Wechsler 2017 |
| M10 | independent | MIRRA placebo: prednisone <=4 mg/d, weeks 48-52 (%) | 6.575 | 7 | [2, 14] | PASS | Wechsler 2017 |
| M11 | independent | MIRRA mepolizumab: prednisone <=4 mg/d, weeks 48-52 (%) | 34.52 | 44 | [34, 54] | PASS | Wechsler 2017 |
| B1 | independent | MANDARA: remission benralizumab - mepolizumab (points) | 0 | +3 (-13,18) | [-13, 18] | PASS | Wechsler 2024 |
| B2 | independent | MANDARA: GC withdrawal benralizumab - mepolizumab (points) | 0 | +15 | [3, 30] | MISS (documented) | Wechsler 2024 (41 vs 26 %) |
| B3 | independent | MANDARA: week-52 blood eosinophils, benralizumab (cells/uL) | 0.9707 | 32 | [0, 60] | PASS | Wechsler 2024 |
| B4 | independent | MANDARA: week-52 eosinophils, mepolizumab / benralizumab | 22.65 | 2.2 | [1.5, 50] | PASS | Wechsler 2024 (71.8 vs 32.4) |
| B5 | independent | Mepolizumab 300 - 100 mg: remission difference (points) | 0 | ~0 | [-10, 10] | PASS | Bettiol 2022 (comparable) |
| I1 | fit | Newly diagnosed, GC alone: remission (BVAS 0) by day 180 (%) | 96.9 | 93 | [85, 100] | PASS | Ribi 2008 (CHUSPAN) |
| I2 | independent | Newly diagnosed, GC alone: relapse in first year (%) | 21.5 | 35 (mostly yr 1) | [15, 40] | PASS | Ribi 2008 (CHUSPAN) |
| I3 | independent | Conventional arm: BVAS 0 and prednisone <=7.5 mg at day 180 (%) | 55 | 60.4 | [48, 72] | PASS | Terrier 2025 (REOVAS) |
| I4 | independent | Rituximab - conventional: day-180 remission (points) | 16.6 | +3.1 | [-15, 20] | PASS | Terrier 2025 (RR 1.05, 0.78-1.42) |
| I5 | independent | Rituximab - conventional: day-360 remission (points) | 10.9 | similar | [-15, 20] | PASS | Terrier 2025 |
| R1 | fit | Rituximab 1 g x2: months to B-cell repopulation (>10/uL) | 19.14 | 21 (median) | [15, 27] | PASS | Thiel 2017 (EGPA) |
| R2 | independent | Rituximab: B cells at month 6 (cells/uL) | 6.864e-06 | <10 (depleted) | [0, 10] | PASS | Thiel 2017 |
| W1 | independent | Mepolizumab stopped: rise of required prednisone (mg/d) | 10.72 | recurrence | [1, 60] | PASS | Kim 2010 |

## 4. Documented misses

| ID | Miss | Interpretation |
|----|------|----------------|
| M8, M9 | Annualised relapse rate is ~4× too low in both arms (placebo 0.56 vs 2.27; mepolizumab 0.25 vs 1.14), although the rate ratio (0.45 vs 0.50) is reproduced. | MIRRA counted any asthma or sinonasal worsening that needed more GC as a relapse. The deterministic controller sits at the lowest dose that keeps BVAS 0, and only triggers that push BVAS ≥ 3 count. Raising trigger frequency to match the absolute rate destroyed the remission calibration, so it was not forced. |
| M6 | No remission at any time on mepolizumab: 60 % vs 47 %. | The model's mepolizumab responders are either sustained responders or never reach ≤ 4 mg; it under-represents patients who are briefly in remission. |
| B2 | MANDARA complete GC withdrawal benralizumab − mepolizumab: model 0 vs observed +15 points. | In the model mepolizumab already removes the eosinophil-driven component fully (residual tissue eosinophils below healthy), so the extra tissue depletion by benralizumab changes nothing clinically. Remission equivalence (B1) is reproduced. |

Rituximab − conventional (I4) is within the REOVAS confidence interval but at the top of it (+16.6 vs +3.1 points); the model probably overstates the effect of B-cell depletion on the Th2 drive.

## 5. Demo scenarios (reference ANCA-negative patient, week 52)

| Scenario | Eos/µL | BVAS | Prednisone mg/d | Cumulative GC g |
|---|---|---|---|---|
| Untreated | 2687 | 21.1 | 0 | 0 |
| Prednisone 1 mg/kg, adaptive taper | 178 | 0.4 | 5.9 | 6.0 |
| Prednisone fixed taper to 5 mg | 168 | 0.0 | 5.1 | 5.7 |
| + mepolizumab 300 mg | 45 | 0.2 | 0.0 | 5.0 |
| + mepolizumab 100 mg | 48 | 0.2 | 0.0 | 5.0 |
| + benralizumab 30 mg | 1 | 0.2 | 0.0 | 4.9 |
| + rituximab 1 g ×2 | 244 | 1.2 | 2.3 | 5.7 |
| + cyclophosphamide ×6 | 236 | 0.7 | 1.4 | 5.5 |
| Benralizumab, GC only as rescue | 1 | 0.5 | 0.2 | 1.2 |

## 6. Limitations

* BVAS is a mapping of two continuous inflammation states, not an item score; remission uses BVAS < 1.
* Prednisolone is represented by its daily-average concentration; within-day eosinopenia is not resolved, and non-linear protein binding is folded into the Emax.
* Rituximab PK is linear (no target-mediated clearance); the long EGPA B-cell depletion (Thiel 2017) is reproduced by a fitted slow B-cell regeneration rate.
* Granulomatous inflammation, azathioprine/methotrexate maintenance, dupilumab and depemokimab are not modelled.
* The virtual population was fitted to MIRRA; MANDARA (56 % remission on mepolizumab in a less refractory population) is used only for between-arm comparisons.

## 7. How to reproduce

```bash
cd egpa
Rscript egpa_mrgsolve_model.R       # 12 demo scenarios
Rscript egpa_validation_checks.R    # 38 checks -> egpa_calibration_results.csv (~45 s)
Rscript egpa_shiny_test.R           # 90/90 Shiny outputs
python3 ../scripts/validate_refs.py egpa_references.md
```
