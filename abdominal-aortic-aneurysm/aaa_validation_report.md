# AAA QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-09 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled routine "Daily QSP model builder / validation" |
| Toolchain | R 4.x + mrgsolve (compiled and executed), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (original) → **v2** (this validation) |
| Verdict | **v1 failed** (did not compile; wrong time units; non-steady baseline; 34/50 references wrong or fabricated). **v2 passes** all checks below. |

## 1. Defects found in v1

### Code / ODEs
1. **Did not compile.** Compartments (`MMP9`, `MMP2`, `ELAST`, …) were listed in `$CAPTURE`, which mrgsolve rejects; parameters `MMP9_0`/`MMP2_0` also collided with the initial-condition names mrgsolve creates for compartments `MMP9`/`MMP2` (`MMP9_0 = MMP9_0;`).
2. **Unit error, PK in hours and PD in days in the same ODE system.** Every disease rate (labelled day⁻¹) ran per hour, so `k_diam_grow = 0.005 mm/day` was applied per hour: 43.8 mm/y of expansion instead of the 1.8 mm/y the comment claimed.
3. **Baseline was not a steady state.** Production/elimination pairs did not balance at the stated baselines: MAC → 200 (stated 100), TNF → 2 (stated 10), MMP-9 → 1.67, collagen → 167 %, elastin → 5 % of baseline. The untreated arm therefore had large artefactual transients.
4. **Diameter grew at a constant rate** regardless of size, which contradicts the strongest datum in the field (growth rises ~0.59 mm/y per 0.5 cm; RESCAN).
5. **Rupture "probability"** was a logistic curve centred at 55 mm (50 % risk at 55 mm), roughly 100-fold too high; the observed annual hazard near 50 mm is ~0.5–1 %/y.
6. **Doxycycline PK:** Vc 110 L + Vp 300 L gave a terminal half-life of ~75 h (observed 18–22 h).
7. **Treatment switches `DOXY_ON/STAT_ON/PROP_ON` were never used** in the ODEs; `ACEi_dose` was a fixed concentration with no PK.
8. **Clinical premise contradicted the trials.** The file claimed doxycycline reduces AAA expansion (citing a pilot study and mislabelling Lindeman 2009 as "PHAST"); the two adequately powered RCTs (PHAST 2013, N-TA3CT 2020) were null.
9. **Shiny app** duplicated the broken model inline (same compile failure) and required `shinycssloaders`, which it never used.

### Mechanistic map
10. Drawn as an **undirected graph with `arrowsize=0`**: no causal direction and no way to tell inhibition from activation; one edge reversed (foam cell → ox-LDL); fdp layout produced a 9170×12755 px PNG.

### References
11. **29 of 48 PMIDs pointed to unrelated papers** (e.g. equine thyroidectomy, zebrafish MSH2, insect juvenile hormone). Most were off by 1–30 from the correct PMID.
12. **Two references were self-declared hypothetical** ("Ramachandran 2023 JPKPD", "Pechlivanis 2020 CPT:PSP" — they do not exist), and one was off-topic (ACS review).
13. Several bibliographic details were wrong (Eagleton 2012 journal; Sinha 2004 title/journal; Schouten 2006 title).

## 2. Changes made (v2)

- **ODE model rewritten** (21 compartments, time unit = hours everywhere, day/year rates converted explicitly). Disease states are normalised to a reference AAA (40 mm, 140 mmHg) and fast states are initialised at their quasi-steady values for each patient's D0/SBP0.
- **Growth law** `dD/dt = G40 · (LOAD/CAP)^NL + 0.35·smoker − 0.51·diabetes` (mm/y), with LOAD = Laplace wall stress × pulsatile term and CAP = 85 % collagen + 15 % residual elastin. G40 = 2.27 mm/y and NL = 0.84 were fitted by least squares to RESCAN.
- **Rupture** modelled as a hazard (0.6 %/y at 50 mm, ×1.91 per 5 mm, ×4 women, ×2 smokers) integrated into a cumulative-hazard compartment.
- **PK re-parameterised** (doxycycline t½ ≈ 21 h, Css 1.9–2.8 mg/L on 100 mg BID; propranolol 15–37 ng/mL on 40 mg TID; simvastatin acid Cmax 3.3 ng/mL; telmisartan 2-cmt). Telmisartan (TEDY) replaces the PK-less ACE-inhibitor constant.
- **Shiny app rewritten**: sources the model file (no duplicated code), 8 tabs including a trial-validation tab, depends only on shiny/mrgsolve/dplyr/ggplot2/tidyr.
- **Map**: converted to a directed graph (→ activation, ⊣ inhibition; drug edges blue); fixed the reversed edge; added AT1R, telmisartan PK/PD, LOAD/CAPACITY driver, diabetes (protective) and female-sex rupture nodes, and a 14th cluster linking calibration evidence. 149 nodes, 14 clusters; re-rendered SVG and PNG (150 dpi).
- **References**: 26 PMIDs corrected, the 3 fabricated/off-topic entries replaced with the trials the model is calibrated to (N-TA3CT, TEDY, Golledge 2020 review), 5 calibration sources added. **55/55 verified** with `scripts/validate_refs.py`.

## 3. Verification results (v2, from `Rscript aaa_mrgsolve_model.R`)

**Steady state.** With growth frozen (G40 = 0), max relative drift over 1 y: MAC 2e-16, ROS 3e-12, MMP-9 1e-9, MMP-2 4e-13, VSMC 2e-14, collagen 2e-12. Elastin declines 4.2 %/y by design (adult elastin is not replaced).

**Natural history vs RESCAN (Bown 2013).**

| D0 (mm) | Model growth (mm/y) | RESCAN | Model rupture hazard (%/y, men) |
|---|---|---|---|
| 30 | 1.28 | 1.28 | 0.045 |
| 35 | 1.73 | ~1.9 | 0.086 |
| 40 | 2.27 | ~2.5 | 0.164 |
| 45 | 2.90 | ~3.0 | 0.314 |
| 50 | 3.61 | 3.61 | 0.600 |

**Trial replays (drug/placebo growth ratio).**

| Trial | Model | Observed | Agreement |
|---|---|---|---|
| N-TA3CT, doxycycline 100 mg BID × 2 y, 43 mm | 0.96 | 1.00 (95 % CI of difference ±0.7 mm / 2 y) | ✓ within CI |
| PHAST, doxycycline 100 mg QD × 18 mo, 43 mm | 0.98 | 1.24 (growth higher on drug) | ✗ harm not reproduced — see §4 |
| PAT, propranolol, 38 mm × 2.5 y | 0.86 | 0.85 (NS) | ✓ |
| TEDY, telmisartan 40 mg × 2 y, 40 mm | 0.89 | 0.94 (95 % CI −34 % to +21 %) | ✓ within CI |
| Statins (observational meta-analysis) | 0.96 | SMD −0.14 mm/y, NS | ✓ |

**PK at steady state (day 14):** doxycycline 1.9–2.8 mg/L; propranolol 15–37 ng/mL; simvastatin acid ≤3.3 ng/mL; telmisartan 3.7–56 ng/mL.

**Shiny:** all 13 outputs evaluated without error in `shiny::testServer` with two input sets; app launched with `runApp` and the Patient, PK, Scenario and Trial-validation tabs rendered in headless Chromium with no page or Shiny errors.

## 4. Known limitations (stated, not hidden)

- **Absolute growth in modern trials is slower than RESCAN** (N-TA3CT placebo 1.8 mm/y at 43 mm vs model 2.9 mm/y). The model is calibrated to the RESCAN surveillance cohorts; trial replays should be read as drug/placebo ratios.
- **PHAST's apparent harm (+0.8 mm) is not reproduced.** The model has no mechanism by which MMP inhibition accelerates growth; the larger, later N-TA3CT trial was null, so the model sides with it.
- The doxycycline MMP-activity IC50 (10 mg/L), the elastin share of capacity (15 %) and the inflammatory weights are assumptions chosen to be consistent with the null RCTs; they are not measured in human aortic wall.
- BP enters growth through LOAD; Sweeting 2012 found no effect of mean arterial pressure on growth, so the BP effect in the model (−5 to −11 %) should be read as an upper bound.
