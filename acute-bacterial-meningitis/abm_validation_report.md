# Acute Bacterial Meningitis QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-09 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and executed), shiny 1.8 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (original) → **v2** (this validation) |
| Verdict | **v1: fail.** The model file did not parse in R. Once patched it compiled and most of the physiology held up — this model had already been checked numerically against a dependency-free Python RK4 re-implementation, and that check had removed 33 real defects — but three further ODE defects appeared that only running in R exposed, the Shiny app's figures were all broken by an undeclared dependency, and 92 of the 650 references were off topic. **v2 passes** the checks below; the remaining misses are in §4. |

## 1. What was checked

| Area | Method |
|------|--------|
| Code | `source()` and `mcode_cache()` in R; all 28 scenarios, the virtual cohort, and all five focused analyses run end to end |
| ODEs | Untreated baseline, healthy steady state after clearance, mass balance, unit consistency, osmotherapy floor, parameter provenance |
| Calibration | 16 targets from clinical trials, cohort studies and rabbit models, written to `abm_calibration.csv` by `abm_validate()` |
| Shiny | All 30 outputs rendered in `shiny::testServer` across 4 input combinations, in both a UTF-8 and a C locale; the app then launched and viewed in headless Chromium |
| Map | Canonicalised with `dot -Tcanon`, every edge's direction and arrowhead reviewed against the ODE model, re-rendered to SVG and 150 dpi PNG |
| References | All 650 PMIDs fetched from PubMed E-utilities and compared with the cited titles; relevance reviewed by section |

## 2. Defects found in v1

### Code

1. **The file did not parse.** Line 560 contained `the model's central claim` inside the single-quoted model string, which closes the string. The v1 provenance note says the equations were verified by a Python re-implementation because no R runtime was available; this is exactly the class of defect that substitution cannot catch.
2. **The Shiny app's figures were all errors.** `gridExtra::grid.arrange` is used in six tabs but `gridExtra` was never installed as a declared dependency; `p_pk`, `p_cyto`, `p_barrier`, `p_panel`, `p_icp`, `p_perf` and `p_pmn` all failed.
3. **The app did not parse outside a UTF-8 locale.** Korean identifiers were used as bare `data.frame()` argument names and as bare `aes()` symbols, which R only accepts when the locale can encode them.
4. **`tbl_coh` always errored.** The per-patient table and the mean row were `rbind`-ed from two data frames whose columns had been renamed differently.

### ODEs

5. **A cleared infection never returned to a normal ICP.** `dxdt_R_OUT` was driven by `hillf(PROT_CSF, 200)` on the *absolute* CSF protein, and normal CSF protein is 15–45 mg/dL, so a fully recovered patient held `R_out` at 0.55 and ICP at 17.5 mmHg for ever. With no bacteria at all the model settled at ICP 17.5 mmHg, which is above the normal range it cites. Fixed by driving the term with protein above 45 mg/dL; the clean steady state is now ICP 9.5 mmHg, matching the model's own Davson identity.
6. **Osmotherapy had no floor.** `osm_shrink` removed water at a rate proportional to the osmotic gradient regardless of how much water was left. Glycerol took brain water to −170 mL (the brain holds ~1,400 mL in all), and because the resolution term is `−k_vbr_res·VBR`, a negative `VBR` then *added* water and raised ICP. Fixed by scaling removal with the removable pool (excess water plus 15 mL of dehydratable reserve) and making the osmotic gradient two-way, which also gives the known rebound when brain osmoles outlast plasma osmoles.
7. **Bloodstream bacteria were killed by CSF drug.** `dxdt_NB` used `kill_tot`, which is computed from the CSF compartments, so bacteraemia was cleared at 2–10 % of the plasma kill rate. Fixed to use free plasma concentrations.

### Calibration

8. **Vancomycin CSF exposure was below the literature.** v1 gave a CSF/serum ratio of 0.11 and the model's own header asserted "penetration 2–13 %". Ricard 2007 (PMID 17173226) measured CSF vancomycin 7.9 mg/L (3.1–22.3) and a CSF/serum ratio of 0.30 in adults receiving adjunctive dexamethasone. `PS_van` 1.4 → 3.0 mL/h and `Eff_van` 10 → 5 mL/h; `MIC_van` 1 → 0.5 mg/L (modal pneumococcal MIC).
9. **No scenario was compared with a trial inside the model file.** The README compared the cohort with de Gans 2002, but nothing in the code reproduced a published number, and the delay, EVD, rifampin and glycerol claims had no counterpart in the literature at all. `abm_validate()` and `abm_calibration.csv` now carry 16 targets with PMIDs.

### Structure of the scenario set

10. **`zero_shift()` confounded two interventions.** Because mrgsolve never evaluates an event at t < 0, v1 shifts the whole schedule so the earliest dose sits at t = 0. A "rifampin 2 h before ceftriaxone" arm is therefore also a "ceftriaxone 2 h later" arm, and v1 reported the comparison against a *t = 0* ceftriaxone arm. S27 and S28 (ceftriaxone alone at +0.33 h and +2 h) were added as the matching controls. The rifampin claim survives: the delay alone costs AUC_lysis 22.3 → 70.0, rifampin-first brings it to 16.5.

### Mechanistic map

11. **Twelve edges had the wrong sign or direction.** The cortical, dentate and hair-cell nodes were labelled as viability (`N_cort`, `N_dg`) but every injury driver pointed at them with a T-bar, which reads as "ischaemia inhibits neuronal death". The nodes are now loss nodes, injury drivers are plain arrows, and dexamethasone's protection is the T-bar. The tight-junction node is now DISASSEMBLY (TNF, MMP-9, PMN and ROS all increase it). The host node is now host-defence IMPAIRMENT, so risk factors raise it and it lowers phagocytosis and clearance; vaccination, which does not act on host defence in the ODE model, now points at nasopharyngeal carriage of vaccine serotypes. CSF glucose → seizure burden is a T-bar.

### References

12. **92 of 650 entries were off topic.** Every PMID matched its cited title (650/650), because `fetch_refs.py` copied PubMed records verbatim — but the records came from keyword searches, and the searches pulled in a syphilis review, the GBD stroke and CKD burden papers, fluconazole and pefloxacin pharmacokinetics, tuberculous and cryptococcal meningitis, and a flow-cytometry guideline. Removed. 28 sources actually used for calibration were added as §0.

## 3. Changes made (v2)

- Model: three ODE fixes (§2.5–2.7), vancomycin recalibration, two new scenarios (S27, S28), and `abm_validate()`, which writes `abm_calibration.csv`. The file now runs as a script and writes `abm_validation_output.txt`.
- Shiny: `gridExtra` declared, all Korean column names quoted, `tbl_coh` rebuilt from one frame, a "문헌 보정 비교" table added to tab 12, and the methods tab rewritten to describe both validation passes.
- Map: 12 edges corrected and re-rendered (167 nodes, 21 clusters, 146 edges, 16,452 × 4,314 px at 150 dpi).
- References: 92 off-topic entries removed, §0 added (28 calibration sources), 576 unique PMIDs, all title-verified. `fetch_refs.py`, `abm_reference_python.py` and `abm_reference_output.txt` were removed: the Python re-implementation is now a second, un-run copy of a model that does compile in R, and keeping it invites the two to drift apart. Its findings survive as the `BUG FOUND` comments and the README's F1–F33 table.
- README: every number regenerated from the R model.

## 4. Calibration result

Full table in `abm_calibration.csv`. Matches:

- de Gans 2002 pneumococcal subgroup: cohort mortality 33.0 % without dexamethasone and 15.8 % with (observed 34 % and 14 %; RR 0.48 vs 0.41).
- Ricard 2007: CSF vancomycin 7.2 mg/L under dexamethasone (observed 7.9, range 3.1–22.3).
- Nau 2010: ceftriaxone CSF/serum 0.056 (observed 0.015–0.10).
- Kanegaye 2001: CSF sterile at 28.5 h on ceftriaxone alone (observed ≤ 24–36 h).
- Marmarou 1978: healthy steady-state ICP 9.5 mmHg; mannitol 0.5 g/kg lowers ICP 13 % at 1 h (observed 10–30 % in TBI, at the low end).
- Direction reproduced: dexamethasone delays vancomycin sterilisation (49.8 vs 39.0 h; Paris 1994, Cabellos 1995); adding rifampin restores it (9.8 vs 14.6 % mortality; Martínez-Lacasa 2002); ICP-targeted drainage helps (5.2 vs 10.0 %; Glimåker 2014).

Misses:

- **Antibiotic delay is too weak.** A 6 h delay gives an odds ratio of 2.0 for death; Proulx 2005 reports 8.4. The observed figure is an unadjusted odds ratio from an observational cohort and is confounded by severity, so the true effect is somewhere between — but the model is at the low end.
- **Glycerol is not harmful.** Ajdukiewicz 2011 stopped early for excess mortality (63 vs 49 %); the model gives 11.6 vs 10.8 %. The proposed mechanism (osmotic rebound, hyperglycaemia) is only partly represented.
- **Standard care is optimistic.** S24 gives 10 % mortality against 17–20 % reported for treated pneumococcal meningitis, because S24 is one typical patient with antibiotics at t = 0. The cohort, which carries delays and host-defence variation, lands at 15.8 %.
- **Hearing loss is bimodal.** 30 % of the cohort exceeds 25 dB (observed ~22 %), but the loss is concentrated in the late presenters; mild losses are under-represented and severe loss (> 60 dB) appears in only one patient.
- **Untreated mortality is 81 % at 14 days** where the real figure approaches 100 %. The model has no herniation or brainstem-death state. Unchanged from v1 and still an explicit limitation.
- **Dexamethasone timing is nearly flat** (10.8, 10.9, 11.2, 12.4 % at 0, +2, +4, +12 h). v1 claimed this as a falsifiable prediction and it survives v2 unchanged; the most likely missing mechanism is a threshold in the injury terms, which are all first order in their drivers.

## 5. Reproduction

```bash
Rscript abm_mrgsolve_model.R > abm_validation_output.txt   # scenarios + calibration table
python3 ../scripts/validate_refs.py abm_references.md      # PMID title check
dot -Tsvg abm_qsp_model.dot -o abm_qsp_model.svg
dot -Tpng -Gdpi=150 abm_qsp_model.dot -o abm_qsp_model.png
```

```r
shiny::runApp("abm_shiny_app.R")
```
