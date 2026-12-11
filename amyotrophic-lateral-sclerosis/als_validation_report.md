# ALS QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1.0 (2026-06; 26 compartments, hours) → **v2.0** (21 ODE states, days; rebuilt) |
| Verdict | **FAIL → PASS (v2), with documented misses.** v1 did not compile; patched, the untreated patient lost 98 % of FVC in three weeks and the solver failed on day 22. v2 passes 37/47 checks. 6 of the 10 misses are expected: they show that no single effect size for edaravone or PB-TURSO fits both the positive and the negative trials. 4 are real misses. Shiny: 42/42 renders under 3 input sets, all 8 tabs viewed in Chromium. References: 68/68 PMIDs verified (v1: 20/40). |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `source()` the shipped `.R` file, then patched until it ran. | `mcode()` failed. All 26 compartments were declared in both `$CMT` and `$INIT`. After that fix, 3 `capture` variables were declared twice and 11 parameter names (`ROS_0`, `Mito_0`, …) clashed with mrgsolve's initial-condition names. `CMT()` does not exist. |
| ODEs | Ran the patched v1. | The rates are per day but the clock was in hours, so disease ran 24× too fast. Untreated FVC fell from 100 % to 2 % and ALSFRS-R from 48 to 34 in 21 days, while both motor-neuron pools stayed at 1.000. The death rate was `k_MN_death × k_MN_death × …` ≈ 10⁻⁶. CSF NfL fell from 5 to 0.008 during that collapse. The untreated run stopped with an lsoda error on day 22. SOD1-ALS (`f_SOD1_mut = 1`) stopped on day 16 because ROS ∝ Ca/Mito with Mito → 0. |
| PK | Simulated v1 drug inputs. | Tofersen was dosed subcutaneously, but it is intrathecal. Edaravone Cmax was 0.46 µg/mL (observed ≈1.3). The riluzole, edaravone and PB clearances matched no source. The phenylbutyrate µmol/L conversion used a factor of 1000 with no molecular weight. |
| Calibration | v2: 47 checks in `als_validate()`, written to `als_calibration.csv`. | 37/47 pass (21 fitted, 25 held out, 1 structural). |
| Shiny | All 14 outputs forced under 3 input sets in `testServer`; app launched and every tab opened in Chromium. | v1 needed `shinydashboard`, `plotly` and `DT`, which are not installed. It embedded a second copy of the broken model. v2: 42/42 renders, 0 output errors, 8 tabs, sources the model file. |
| Map | Checked direction, inhibition semantics, route and consistency with the v2 ODEs. | Tofersen was drawn as SC → plasma → CSF. Drug effects were drawn as positive arrows into ALSFRS-R, with unsupported claims ("CENTAUR +3.4 pts/yr", "survival +3 mo"). Aggregates "overwhelming" the UPS, VCP disaggregation, GPx scavenging and CSF SOD1 knockdown were drawn as activations. MUNIX → MN count pointed backwards. ACh was loaded into the glutamatergic vesicle node. Dynein ⇄ dynactin was a 2-cycle. Splines were orthogonal, so no edge label was drawn. 14 dark nodes had black text. All of this is fixed, and an ODE-state cluster and a serum-NfL node were added. The map was re-rendered with 212 nodes, 11 clusters, 32 tee edges and 0 Graphviz warnings. |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | 18/40 PMIDs pointed at unrelated papers (retinal progenitor cells, fertility in Thailand, glow-discharge spectrometry, CKD variants, …). 2 entries had no PMID and appear fabricated ("Riley 2004 J Pharmacol Exp Ther", "Subramanian 2020 Drug Discov Today"). The list was rebuilt from PubMed metadata with all calibration sources: 68/68 verified. |

## 2. Defects found in v1

1. **Not runnable.** Duplicate compartment declarations, duplicate captures and parameter-name collisions.
2. **Time-unit error.** Rates per day were integrated in hours, so disease ran 24× too fast.
3. **No disease mechanism in the motor-neuron equation.** The death constant was squared, so motor neurons never died while the clinical scores collapsed on their own.
4. **Clinical scores were their own ODEs.** ALSFRS-R and FVC decayed exponentially from inflammation terms that had no link to neuron loss.
5. **Unbounded ROS.** Production ∝ Ca/Mito made the SOD1 variant crash.
6. **Wrong tofersen route** (SC) and no CSF SOD1 biomarker kinetics.
7. **No calibration.** The header cited Riley 2004, Abe 2017, Miller 2022, Paganoni 2020 and Bensimon 1994, but no output was compared with them. "Riley 2004" does not exist.
8. 18/40 references were wrong and 2 were fabricated.

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Time | Days, from first pathology (PATH0 = 0.1 %) through presymptomatic spread, onset, and death/tracheostomy/permanent ventilation (DTP). | — |
| Disease core | Logistic proteinopathy spread (TDP-43, or mutant SOD1 in SOD1-ALS). Healthy motor units are injured at `KINJ·stress·PATH·H/(H+0.2)`, a front-like loss that keeps the decline near-linear. Injured units degenerate (t½ 60 d) and keep half their function meanwhile. | Ravits 2009; Brettschneider 2013 |
| Stress | (0.65 + 0.20·GLU + 0.15·MIC) × OX × ER. Riluzole lowers GLU. Microglia follow the degeneration flux and drive 40 % of oxidative stress (NOX2). Edaravone lowers OX and PB-TURSO lowers ER; their effect sizes are the two hypotheses (§4). | Rothstein 1995; Philips 2011 |
| Clinical read-out | Function = H + 0.5·S. ALSFRS-R = 48·(1 − (1 − x)²), where x scales function between the reinnervation reserve (FC 0.62) and 5 %. This gives a slow focal start, then faster loss as regions fail (Gordon 2010). FVC is built the same way with exponent 1.5 and starts later in limb onset. DTP is when FVC falls below a patient threshold (28 ± 6 %). | Gordon 2010; PRO-ACT |
| NfL | CSF NfL rises with injury flux and serum follows (t½ ≈3 weeks). | Lu 2015; Benatar 2018 |
| SOD1 | mRNA → protein (CSF t½ 25 d). Toxicity ∝ SOD1^2.5 accounts for 90 % of injury and drives spread. Fast (A4V-like) and slower variants. | Crisp 2015; Bali 2017 |
| PK | Riluzole: 2-cmt, CL/F 45 L/h, t½ 11 h. Edaravone: 2-cmt IV, CL 35.9 L/h. Tofersen: intrathecal CSF → CNS tissue (t½ 28 d, assumed) → plasma. Sodium PB: CL/F 8.5 L/h, t½ 0.8 h. | Bruno 1997; Le Liboux 1997; Shimizu 2021 |
| Population | IIV on spread (55 %), injury (50 %), reserve and death threshold; 30 % bulbar onset (faster injury, earlier respiratory loss). Trials enrol virtual patients from simulated natural histories using each trial's duration, FVC, ALSFRS-R, lead-in and pre-slope criteria, with each trial's background-riluzole fraction. | — |
| 1990s trials | No NIV or PEG at the time, so the FVC death threshold is raised by 22 points (fitted to the Bensimon and Lacomblez placebo arms). | Chiò 2009 |
| Driver | `als_run`, `als_pop`, `als_nat`, `als_enroll`, `als_arm`, `als_pk_checks`, `als_run_scenarios` (9), `als_validate`, `main_als` | — |

## 4. Key v2 results

- **Natural history.** Median survival from onset is 23 months (Chiò 2009: 20-48). The bulbar/limb survival ratio is 0.68 (held out). The PRO-ACT-like population declines −1.14 ALSFRS-R points/month (−1.02) and −2.3 % VC/month (−2.24). The pre-slope at entry is 0.56/month (held out). Serum NfL is 4.8× controls (≈4), and the 18- vs 6-month ratio is 0.84, i.e. "relatively constant" (held out). SOD1 fast variant: median survival 1.4 y (Bali 2017 A4V: 1.2). Other SOD1 variants: 4.4 y (6.8).
- **Riluzole.** Placebo survival at 12 months is 60 % (Bensimon: 58 %) and at 18 months 43 % (Lacomblez: 50.4 %). Riluzole 100 mg/d gives 68 % and 51 % (74 %, 56.8 %; held out). The DTP hazard ratio is 0.81 (Cochrane: 0.80). The 50 and 200 mg/d gains relative to 100 mg are 0.97 and 1.08 (observed 0.76 and 1.16; held out).
- **Tofersen.** In phase 1-2, CSF SOD1 vs placebo at day 85 is −34 % at 100 mg (observed −33 %). The 20, 40 and 60 mg doses are inside their CIs (held out). In the VALOR faster subgroup the placebo arm changes −8.6 (−8.14) and the difference is +3.6 (+1.2, CI −3.2 to 5.5). The CSF SOD1 ratio is 0.63 (≈0.61). The 52-week early-minus-delayed start difference is 3.3 (3.5, held out).
- **Edaravone, consensus hypothesis.** The MCI186-16 difference is 0.36 (0.65) and the ADORE difference is 2.3 (0.78, CI −1.44 to 3.00). MCI186-19 is missed: 0.35 vs 2.49.
- **Edaravone, pivotal hypothesis.** MCI186-19 is reproduced (1.7, inside the CI) only if injury scales with the 4th power (P_OX = 3.5) of the scavengeable oxidative fraction. The same parameters then predict a 7.9-point benefit for daily oral edaravone in ADORE, which was null. Daily oral dosing gives 2.6× the time-averaged scavenging of the 10-of-28-day IV cycles (33 % vs 13 %). So a drug that worked in MCI186-19 should have worked better in ADORE.
- **PB-TURSO, consensus hypothesis** (no effect). PHOENIX passes and CENTAUR misses: slope difference 0 vs 0.42/month, and OLE survival HR 1.0 vs 0.56.
- **PB-TURSO, pivotal hypothesis.** CENTAUR is reproduced (slope difference 0.65/month, inside its CI). The same effect then predicts a 7.9-point PHOENIX benefit and an OLE survival HR of 0.03; observed were null and 0.56. The trials cannot all be explained by one effect size acting on motor-unit injury.

## 5. Remaining misses and limits

- **Placebo progression in early, selected trial populations is slow.** MCI186-19 placebo is −5.0 vs −7.5 and CENTAUR placebo −1.15 vs −1.66 points/month. MCI186-16 and ADORE are inside tolerance but also on the slow side. In these trials real patients decline 2-3 times faster after randomisation than their onset-to-entry average. The model reproduces only part of this acceleration (pre-slope 0.56 → post-slope 1.1). Faster injury rates fix the trials but cut survival from onset below 18 months.
- **Presymptomatic NfL rises too early.** Serum NfL exceeds 2× controls 30 months before onset (Benatar 2018: ~12 months). Logistic spread makes the presymptomatic phase long and gradual.
- **Tofersen lowers plasma NfL too little** (tofersen/placebo ratio 0.56 vs ≈0.33). The ALSFRS-R benefit at 28 weeks is larger than observed (3.6 vs 1.2, still inside the CI).
- **Non-A4V SOD1 survival** is 4.4 vs 6.8 years (inside the 4-10 tolerance; that group is heterogeneous).
- **Not modelled:** upper vs lower motor neurons as separate pools, cognitive/FTD involvement, nutrition, NIV/PEG as interventions (only the 1990s-era shift), C9orf72-specific biology, masitinib (map only).
- The riluzole background in multi-month virtual trials is given as a continuous input. This changes the time-averaged excitotoxic-drive reduction by less than 6 % compared with BID dosing.
- Values marked "full text" (VALOR CSF SOD1 −29 % vs +16 % and plasma NfL −60 % vs +20 %) are not in the PubMed abstract. They were taken from the published paper as remembered by the model and should be rechecked against the PDF. The PHOENIX null result is cited through a 2024 review because the trial itself had no PubMed record when checked. Edaravone CL 35.9 L/h and Vss 63 L are label values.

## 6. Files

| File | Content |
|---|---|
| `als_mrgsolve_model.R` | v2 model, driver, scenarios, validation suite (`main_als()`) |
| `als_calibration.csv` | 47 checks with observed value, model value, tolerance, source, kind and hypothesis |
| `als_validation_output.txt` | Console output of `main_als()`, including the 9-scenario table |
| `als_shiny_app.R` | 8-tab dashboard sourcing the model |
| `als_qsp_model.dot/.svg/.png` | Mechanistic map v2.0 |
| `als_references.md` | 68 verified references |

## 7. Independent second validation (same day, separate session)

A second scheduled session (Claude Code, `claude-opus-5-5`, 2026-12-11, session `01Krc5gv6e1vvCdGoL1LCRG5`) validated v1 in parallel without seeing this work. It built its own v2 and finished after this one had been pushed. Following the Alkaptonuria and Alzheimer's precedent, **the v2 model above is kept**; the second session's findings are recorded here as independent confirmation, and two crash bugs it found in the pushed v2 were fixed.

**Same diagnosis of v1, reached independently.** The build failed three times in a row (compartments in both `$CMT` and `$INIT`; 11 parameter names clashing with initial-value names; 3 captures redeclared). Once patched, per-day rates ran on an hourly clock: untreated FVC fell from 100 % to 28 % in one week with motor neurons still at 100 %, CSF NfL fell to 0.008, and lsoda failed on day 22 in every scenario. Tofersen was dosed SC. 20 of the 40 PMIDs were wrong.

**Re-run of the pushed v2.** `Rscript als_mrgsolve_model.R` from a clean copy took 298 s and gave 37/47 checks; `als_calibration.csv` matched exactly (maximum difference in model values 0).

**Bugs fixed in the pushed v2 (2026-12-11, second session).**
- `dose_edaravone()` called `seq(28, days - 1, by = 28)`, and `dose_tofersen()` called `seq(56, days, by = 28)`, which fail with "wrong sign in 'by'" when the horizon is shorter than 29 or 56 days. The Shiny PK tab (default 14 days) therefore crashed whenever edaravone IV or tofersen was selected. Both now skip the maintenance cycles for short horizons; trial and validation horizons are longer, so no calibration value changes.
- Patients with slow spread and injury (for example the SOD1 slower variant at 0.7× / 0.8×, inside the slider ranges) never reach symptom onset within the 25-year natural-history run. `t0()` was then `NA` and six outputs crashed. The app now shows an explanatory message instead.
- After the fixes, `shiny::testServer` with 3 input sets (sporadic limb, SOD1 fast bulbar with riluzole + tofersen and the pivotal hypothesis, SOD1 slow with no treatment): 36/36 outputs render or show the message (v2 as pushed: 29/36, 7 errors).

**The second session's own v2** (not merged): 34 ODE states in days, 48/51 checks, 61 verified references and an 8-tab app (59/59 renders). Its main design choices were regional pathology spread over five segments, glutamate excess driven by microglial EAAT2 loss (so riluzole's share grows with stage), cubic SOD1 toxicity, NfL release scaled by collateral sprouting, and edaravone fitted to the inverse-variance pooled relative effect of the three RCTs (15.5 %). Where the two independent models agree and differ:

| Item (observed) | Pushed v2 | Second session's v2 | Note |
|---|---|---|---|
| Lacomblez riluzole HR (0.79) | 0.81 | 0.81 | both fitted |
| Bensimon placebo 12-month survival (58 %) | 60 % | 68 % | pushed v2 closer |
| Lacomblez placebo 18-month survival (50.4 %) | 43 % | 45.5 % | both slightly low |
| MCI186-19 placebo, 24 weeks (−7.50) | −5.0 | −7.3 | second v2 fitted it |
| CENTAUR placebo slope (−1.66/month) | −1.15 | −1.70 | second v2 fitted it |
| MCI186-19 edaravone − placebo (2.49) | 0.35 (consensus) | 0.88 (pooled fit) | **both models miss it** while matching MCI186-16 and ADORE |
| ADORE edaravone − placebo (0.78, CI to 3.0) | 2.3 | 2.5 | both inside the CI |
| CENTAUR long-term HR (0.51) | 1.0 (consensus) / 0.03 (pivotal) | 0.86 | no single effect size fits; both miss |
| Tofersen 100 mg CSF SOD1 at day 85 (−33 pp) | −34 | −35 | both fitted |
| VALOR fast: tofersen − placebo week 28 (1.2, CI −3.2 to 5.5) | 3.6 | 3.6 | both inside the CI, both high |
| VALOR fast: plasma NfL, tofersen/placebo (≈0.33) | 0.56 | 0.38 | second v2 closer (cubic toxicity) |
| VALOR + OLE early − delayed start, week 52 (3.5) | 3.3 | 4.9 | both inside the CI |

**Open items for a later revision.**
1. Both independent models confirm that MCI186-19 cannot be reconciled with MCI186-16 and ADORE, and CENTAUR with its long-term extension and PHOENIX, by a single drug effect.
2. Both met the same tension between trial placebo slopes and registry survival. The pushed v2 keeps a realistic death threshold (FVC 28 %) and its selected-trial placebo arms decline too slowly. The second v2 fitted the placebo arms with faster progression, and its typical patient then falls to ALSFRS-R ~1 before death. An explicit post-entry acceleration (or NIV/gastrostomy decisions) is probably needed.
3. The pushed v2's tofersen NfL reduction is too small. In the second v2, making SOD1 toxicity cubic in SOD1 protein and scaling NfL release by motor-unit size fitted both the −60 % NfL fall and the stable placebo NfL.
