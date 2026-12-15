# Validation report: Cold agglutinin disease QSP model

**Date (UTC):** 2026-12-15
**Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Position in queue:** alphabetical #107 (`cold-agglutinin-disease/`)
**Environment:** R 4.3.3, mrgsolve 2.0.1, shiny, Graphviz 2.43, headless Chromium (Playwright)
**Verdict:** **FAIL → PASS (v2).** v1 was discarded and rebuilt as a 25-state model in real units. 46/51 automated checks pass; 5 misses are recorded below.

---

## 1. What was checked

| Area | Method | Result |
|---|---|---|
| References | `python3 scripts/validate_refs.py cad_references.md` | v1: **8/35** verified. 27 entries had no PMID (PubMed search links). Of these, 18 resolved to real papers, 9 could not be found and were removed, and 2 named the wrong first author (Jia MN, not "Jalink M"; Roman E, not "Gertz MA"). v2: **53/53 verified**, in 9 sections plus labels. Citation text is generated from the PubMed record, and calibration sources carry a "Calibration use" line. |
| ODEs | units, fixed point, mass balance | v1 had no fixed point and no units (§2). v2 is an exact fixed point: drift 1e-11 over 2 years for the typical patient and for 40 virtual patients. Hb, bilirubin and haptoglobin follow mass flows. |
| Code | `Rscript cad_validation.R` | v1 compiled but simulated no disease (§2). v2: 12 scenarios plus 5 virtual-population regimens (n = 400), about 2 min. |
| Calibration | 51 checks against 8 trials/cohorts and 4 labels | §4 |
| Shiny | `cad_shiny_test.R` (24 outputs × 5 input sets in `testServer`), then 9 tabs in headless Chromium | v1 could not load its model (`mread_cache("cad", project = ".")` points to a file that does not exist). v2: **120/120 outputs**, 9/9 tabs, 0 output errors, 0 page errors. |
| Map | direction, inhibition semantics, ODE consistency | 116 → 132 nodes, 14 → 15 clusters. v1 had **0 inhibitory arrowheads**: drug blocks and B-cell kill were drawn as activating arrows labelled "-". v2 has 18 tee edges. The synergy node and the 2-compartment bendamustine were removed because v2 has neither. A v2 cluster adds C4 consumption, acute phase, CD20-dim subclone, LPC, agglutination damage and the erythron states. Re-rendered as SVG and 150 dpi PNG (`newrank=true`; Graphviz 2.43 otherwise fails in init_rank). |

## 2. Defects found in v1

A. **No disease.** The initial conditions were not a fixed point, and the hemolysis signal (about 0.5) was 36× below its own half-saturation constant (18). Untreated, Hb rose from 9.0 to 14.4 g/dL in 30 days while LDH (192 U/L), bilirubin (0.63 mg/dL) and haptoglobin (89 mg/dL) all sat in the normal range.

B. **Saturated agglutination.** The agglutination signal was capped at 1 while the starting IgM gave 1.87. IgM therefore had to fall by about 50 % before hemolysis changed at all. Separately, the clone grew logistically from 65 to 99 % of capacity, so even the "untreated" arm was not a steady state.

C. **Every drug cured or did nothing.** Rituximab ×4 drove the clone to its hard floor of 0.01 for ever, which is a permanent cure in every patient (the real CR rate is 1 in 37 courses). Rituximab and BR gave identical trajectories. Sutimlimab and pegcetacoplan barely differed from no drug, because the untreated patient had already self-cured. Doses were unitless "au", and pegcetacoplan was given every two weeks, whereas the CAD trial used 270/360 mg SC daily.

D. **Hb was not a mass balance.** Hb relaxed toward HB_NORMAL × (1 − suppression) × boost. Transfusion, RBC lifespan and the reticulocyte delay could not be represented.

E. **Shiny.** The model loader was broken, so no tab ever rendered.

F. **Documentation.** The README calibration table (54 %, 73 %, 71 %, +2.4 g/dL) had never been compared with any output.

## 3. v2 structure (time in days)

- **PK.** Rituximab IV, 2-compartment, mg. Bendamustine IV, 1-compartment, CL 700 mL/min. Sutimlimab IV, 2-compartment with parallel linear and saturable clearance (Frank 2023 structure; label CL 0.14 L/d, Vss 5.8 L). Pegcetacoplan SC (EMPAVELI label CL 0.36 L/d, V 3.98 L, Tmax 5.7 d).
- **Clone.** The clone has CD20-bright cells (CB) and a CD20-dim rituximab-resistant subclone (CBR, 3 %) sharing one logistic niche. Regrowth is slowed at low density (K_ALLEE, an assumption). Both feed IgM-secreting lymphoplasmacytic cells (t½ 9 d), which secrete monoclonal IgM (4 g/L, t½ 5 d).
- **Complement.** ACT = cold exposure × Hill(IgM). C4 is consumed by the classical pathway (27 % of normal at diagnosis, so CP activity is about 25 %), and C3 is consumed as well. Febrile illness raises C3/C4 synthesis through an acute-phase state. Sutimlimab inhibits C1s (IC50 30 µg/mL, Hill 2, giving 90.8 % at 100 µg/mL), and pegcetacoplan competes for C3 (Ki 100 µg/mL).
- **Hemolysis.** Three routes: extravascular C3b clearance (dominant), intravascular MAC lysis (about 10 % at diagnosis; scales with opsonisation squared, so it grows in exacerbations), and complement-independent agglutination damage (30 %, blocked by neither drug).
- **Erythron.** EPO drives two marrow precursor transits, then circulating reticulocytes (1.5 d), then RBC with 120-d senescence. Transfusion is a dose into RBC. The presenting Hb is an input, and `$MAIN` solves by bisection for the hemolysis rate that makes it the steady state.
- **Markers.** Unconjugated bilirubin with saturable hepatic uptake, LDH (route-specific release), haptoglobin consumed by free Hb, and FACIT-Fatigue (Hb deficit plus classical-pathway flux).

## 4. Calibration and validation results (`cad_validation_output.txt`)

| Target | Source | Model | |
|---|---|---|---|
| Baseline Hb / bilirubin / LDH / CP activity | Berentsen 2020; CADENZA Part B | 9.3 / 37.5 µmol/L / 420 U/L / 27 % | PASS |
| Rituximab Cmax after 4th infusion · t½ | label 486 µg/mL · 22 d | 369 · 19.6 d | PASS (Cmax −24 %) |
| Sutimlimab accumulation · minimum concentration · Vss | label < 2 · ≥ 100 · 5.8 L | 1.71 · 520 · 5.8 | PASS |
| Pegcetacoplan Tmax · Css 270/360 mg/d | label 4.5–6 d · PNH 706–744 | 5.7 d · 569/758 | PASS |
| C4 at day 7 · CP activity at week 1 · bilirubin at week 1 | label 0.2 g/L · CADENZA 2.3 % · normal | 0.188 · 1.0 % · 15 µmol/L | PASS |
| CARDINAL Hb change, weeks 23–26 | +2.6 g/dL | +2.65 | PASS |
| LDH on sutimlimab · bilirubin on sutimlimab | CADENZA B 420 → 295 · ≤ 20 | 420 → 298 · 18.5 | PASS |
| 9-week washout: CP activity · Hb | CADENZA B: reversed · about 9 g/dL | 26.9 % · 9.8 | PASS |
| FACIT change on sutimlimab | +10.8 vs +1.9 | +7.6 | PASS |
| Rituximab ORR (ITT) · CR · responder Hb gain | 54 % · 3 % · +4.0 | 47 % · 2.8 % · +3.2 | PASS |
| BR ORR (ITT) · CR · cohort Hb gain | long-term 78 % · 53 % · +3.7 | 85 % · 54 % · +3.8 | PASS |
| CADENZA composite (ITT) | 73 % | 80 % | PASS |
| Pegcetacoplan median Hb change at week 48 | +2.4 (IQR 0.9–3.0) | +1.9 | PASS |
| Febrile illness exacerbation | 74 % of patients | Hb −1.75, LDH peak 1470 | PASS |
| **Hb at week 3 on sutimlimab** | > 11 | **11.0** | **MISS (marginal)** |
| **Rituximab time to response** | 1.5 months | **2.5** | **MISS** |
| **BR 5-year sustained remission** | 77 % | **59 %** | **MISS** |
| **CARDINAL composite (ITT)** | 54 % | **70 %** | **MISS** |
| **CADENZA placebo composite** | 15 % | **0 %** | **MISS (structural)** |

ITT = pharmacodynamic response × (1 − 12 % non-pharmacological failure). The 12 % comes from CADENZA, where 3/22 patients discontinued for adverse events. PD-only rates are printed next to each ITT rate.

## 5. Recorded misses, deviations and limitations

1. **Sutimlimab PK versus the label.** The label's CL 0.14 L/d and t½ 21 d, taken as linear constants, give an accumulation ratio of about 3.5 and concentrations still above 100 µg/mL 9 weeks after the last dose. That contradicts the label's own "accumulation < 2, steady state by week 7" and the CADENZA Part B washout. v2 keeps 0.14 L/d as the linear clearance and fits a large saturable clearance (VMAX 400 mg/d, KM 300 mg/L). This reproduces both observations. Its steady-state trough of 520 µg/mL has not been checked against measured troughs, which were not found in public sources.
2. **The rituximab response is slower than reported.** IgM t½ (5 d), LPC turnover and RBC kinetics put the median time to response at 2.5 months, against 1.5. Berentsen 2004 notes that part of the rituximab effect seems unrelated to clone elimination; that component is not modelled.
3. **BR durability versus depth.** Matching the 2020 CR rate (54 vs 53 %) leaves 5-year remission at 59 % rather than 77 %. Making the 5-year target fit pushed CR above 70 %. Long-lived plasma cells and immune control are represented by only one assumed term (K_ALLEE).
4. **CARDINAL 70 vs 54 %.** CARDINAL enrolled transfusion-dependent patients and counted any transfusion in weeks 5–26 as failure. In this deterministic model a transfusion happens only if Hb falls below 7.
5. **Placebo 0 vs 15 %.** A deterministic untreated patient does not fluctuate. Seasonal cold (S2) moves Hb only ±0.4 g/dL, because C4 depletion buffers it.
6. **Cold pulses are buffered (prediction).** Because C4 is depleted, a 1.5× cold pulse raises LDH (+58 U/L, mostly from agglutination) but lowers Hb by only 0.06 g/dL. This follows Ulvestad 1999's complement-limitation hypothesis. Exacerbations in the model come from acute-phase complement repletion (S4), not from cold alone.
7. Rituximab Cmax is 24 % under the label value (the clearance is the RA popPK value). The between-patient variabilities (ω) are assumptions tuned to response rates. Bendamustine myelotoxicity and the thrombosis risk are not modelled. Pegcetacoplan in CAD is investigational (phase 2).

## 6. Files

| File | Status |
|---|---|
| `cad_mrgsolve_model.R` | rebuilt (v2): 25 ODEs, 12 scenarios, virtual population |
| `cad_validation.R`, `cad_validation_output.txt`, `cad_validation_results.csv`, `cad_scenario_summary.csv` | new |
| `cad_shiny_app.R` · `cad_shiny_test.R` | rewritten (9 tabs) · new |
| `cad_references.md` | rewritten: 53/53 verified PMIDs + 4 labels + 1 registry entry |
| `cad_qsp_model.dot/.svg/.png` | 18 tee edges, v2 cluster, corrected nodes, re-rendered at 150 dpi |
| `README.md` | v2 description |
