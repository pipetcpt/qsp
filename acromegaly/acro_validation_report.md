# Acromegaly QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-09 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and executed), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (original) → **v2** (this validation) |
| Verdict | **v1: fail.** The model file did not parse, the model block did not compile, and once both were patched the untreated patient's IGF-1 rose to 28,860 ng/mL and octreotide had no effect. The Shiny app embedded a second copy of the model that also did not parse. 26 of 40 PMIDs were wrong. **v2 passes** the checks below. The misses are listed in §4. |

## 1. Defects found in v1

### Code
1. **The model file did not run.** There was a syntax error in scenario 8 (`%>` instead of `%>%`), and the model block declared every compartment in both `$CMT` and `$INIT`, which mrgsolve rejects ("Duplicated model names").
2. **The Shiny app could not start.** It carried its own simplified model. Its `$PARAM` block was written as space-separated `a=1 b=2` pairs, which do not parse, and it repeated the `$CMT`/`$INIT` duplication.

### ODEs / units
3. **Doses in mg went into compartments read as ng/mL.** Octreotide 30 mg gave a "concentration" of about 0.2 and no measurable receptor occupancy, so every SSA scenario was the same as no treatment.
4. **IGF-1 production had no physical scale.** The steady state is `50 × KPROD × STAT5 / (0.5 × KCLEAR)`, which is about 12,000 ng/mL. The untreated run went from 450 to 28,860 ng/mL in a year, and glucose rose from 105 to 208 mg/dL.
5. **The baseline was not a steady state.** GH fell from 20 to 2.9 ng/mL in 24 h without treatment.
6. **Pegvisomant mass balance was wrong.** SC doses were put into the *peripheral* compartment, which lost drug through clearance and transfer but never lost the amount it gave to the central compartment. Drug was created.
7. **Surgery was coded as an initial-condition reset in `$MAIN`** with a hard-coded GH (`init(GH_ADENOM = 4.5 …)`), not as an event. Radiotherapy had no implementation (`SRS_kill_rate = 0`).
8. **Remission used a fixed IGF-1 cut-off of 250 ng/mL** at every age.
9. **The pasireotide glucose effect was an additive constant × 0.001**, about 0.015 mg/dL/h, with no mechanism.
10. **No scenario was compared with a trial.** The header cited "Gatto et al. Pituitary 2015 (PK modeling)" and "Freda et al. JCEM 2005 (GH kinetics)" without PMIDs, and neither was used.

### Mechanistic map
11. **`splines=ortho` silently dropped every edge label.** Graphviz printed the warning, so none of the 158 edge annotations were visible. The graph was also 6.3:1 wide, with white text on a near-black background.
12. **Edge-semantics errors.**
    - Somatostatin's pituitary receptor pointed to "SSTR2 (same receptor family)" instead of inhibiting GH release.
    - D2 → cAMP was drawn as stimulation.
    - β-adrenergic "may inhibit" was drawn as stimulation.
    - The AIP and MEN1 tumour suppressors were drawn as stimulating the adenoma.
    - The Ki-67 index was drawn as causing tumour volume.
    - Radiotherapy → recurrence ("prevents") was drawn as stimulation.
    - Receptor desensitisation came from the GH-exocytosis block instead of from drug exposure.
    - GHRH-R → cAMP appeared twice.
13. **Several labels disagreed with the sources.** Surgical cure was given as 85 % for microadenomas (Starnoni 2016: 78 %). Pegvisomant bioavailability was given as 60–80 % (label: 57 %). SSA IC50 values did not match Bruns 2002.

### References
14. **26 of 40 PMIDs pointed to unrelated papers.** Examples: "Pasireotide versus octreotide…" → a paper on late-onset hypogonadism, and the pegvisomant Lancet trial → a paper on depression after bypass surgery. One entry had no PMID, and three cited titles could not be found in PubMed.

## 2. Changes made (v2)

**Model — rewritten in hours, 24 ODEs:**
- **PK (12 states):**
  - octreotide LAR and pasireotide LAR as depot → transit → central;
  - lanreotide Autogel with first-order release, using CL, V and F from Trocóniz 2009;
  - pegvisomant SC with CL 0.028 L/h, V 7 L and F 0.57;
  - cabergoline (t½ 65 h).
- **SSA action:**
  - SSTR2 and SSTR5 occupancy is competitive between ligands, uses free drug, and takes receptor Ki values from Bruns 2002.
  - The ratio of receptor-site to plasma exposure (`POT`) is calibrated.
  - Pasireotide is a partial SSTR2 agonist (`EF2P` 0.9; Lesche 2009).
- **Tumour response heterogeneity:**
  - Each tumour has its own maximal SSTR2, SSTR5 and D2 responses (`S2`, `S5`, `SD2`).
  - The virtual population has densely granulated tumours (good SSTR2 response) and sparsely granulated tumours (poor SSTR2 response, SSTR5 preserved), following Fougner 2012 and Brzana 2013.
- **GH:**
  - GH is cleared with a t½ of 17 min (Lanzi 1995).
  - Adenoma secretion is proportional to the number of viable cells.
  - IGF-1 feeds back on the adenoma (exponent 0.6, calibrated to the GH rise on pegvisomant).
  - The normal pituitary contribution is suppressed by IGF-1.
- **IGF-1:**
  - GH → hepatic GHR–STAT5 signal → IGF-1 (t½ 20 h) and IGFBP-3. The relationship is log-linear and saturates (Faje 2010).
  - Pegvisomant competes with GH at the GHR.
  - Portal insulin scales hepatic GH sensitivity (Leung 2000). With this term the model reproduces C2305, where pasireotide and octreotide controlled GH equally but pasireotide normalised IGF-1 more often (38.6 vs 23.6 %).
  - The IGF-1 ULN depends on age.
- **Glucose:**
  - GH causes insulin resistance, which pegvisomant reverses.
  - SSTR5 > SSTR2 occupancy on β-cells suppresses insulin secretion (Henry 2013).
  - These two terms set fasting glucose, which sets HbA1c.
- **End organs and tumour:**
  - LV mass index and cumulative IGF-1 excess (in ULN-years) are driven by IGF-1.
  - SSAs reduce cell volume and cause slow cell loss.
  - Surgery is an `evid = 8` event that replaces the viable cell mass with the residual.
  - Radiotherapy moves a fraction of cells into a doomed pool. These cells keep secreting until they die, and the surviving cells are lost slowly afterwards.
- **Baseline:** `$MAIN` computes each individual's untreated steady state in closed form from the untreated GH (`GHB`) and adenoma volume.
- **Helpers:** `acro_dose()`, `acro_surgery()`, `acro_scenarios()` (14 scenarios), `acro_vpop()` and `acro_validate()`. The model file prints the scenario table and the trial comparison, and writes `acro_calibration.csv`.

**Shiny:** the app was rewritten to `source()` the model.
- It has 9 tabs: patient profile, PK, PD, clinical endpoints, scenario comparison, biomarkers & safety, virtual population, trial validation and about.
- The patient can be given surgery, any SSA with pegvisomant and/or cabergoline, and radiotherapy.
- It needs only shiny, mrgsolve, dplyr, tidyr and ggplot2.

**Map:**
- The 12 edge errors above were fixed, and the labels now match the sources.
- New nodes and edges:
  - portal insulin → hepatic GHR, together with SSA → β-cell inhibition;
  - pegvisomant blocking peripheral insulin resistance;
  - STAT5 → IGFBP-3/ALS transcription;
  - an 11th cluster for the ODE states.
- It was re-rendered on a light background with spline edges, so edge labels are now drawn. It has 156 nodes, 11 clusters and 176 edges, and is 2.3:1 wide.

**References:** the file was rebuilt from PubMed records. It has 56 references with 56/56 PMIDs verified. Each one notes the parameter or calibration target it supports. The 26 wrong PMIDs were corrected or replaced, and 30 calibration and mechanism sources were added.

## 3. Verification results

**Compilation and steady state:**
- The model compiles in mrgsolve 2.0.1.
- With growth switched off (`KG = 0`), every PD state of the typical patient is unchanged after 5 years.
- In a 200-patient virtual population, the maximum relative change in GH or IGF-1 over a year is 4·10⁻¹⁶.
- With the default `KG`, the adenoma grows 5 %/y by design.
- No state goes below −10⁻¹¹ in any of the 14 scenarios over 2 years.

**Trial comparisons.** Virtual population n = 500, with single-measurement noise on IGF-1 (CV 12 %) and GH (CV 25 %). Output from `Rscript acro_mrgsolve_model.R`:

| Trial | Endpoint | Observed | Model | |
|---|---|---|---|---|
| Octreotide LAR 20 mg | Css (ng/mL) | ~1.2 | 1.1 | ✓ |
| Lanreotide AG 120 mg (Trocóniz 2009) | Cavg (ng/mL) | ~3–5 | 4.8 | ✓ |
| Pegvisomant 15 mg/d | Css (µg/mL) | ~10–15 | 12.7 | ✓ |
| C2305 octreotide LAR 20→30 mg, 12 mo (Colao 2014) | GH<2.5 & IGF-1 normal / IGF-1 normal / GH<2.5 | 19.2 / 23.6 / 51.6 % | 19.6 / 20.2 / 51.0 % | ✓ |
| C2305 pasireotide LAR 40→60 mg | GH<2.5 & IGF-1 normal / IGF-1 normal / GH<2.5 | 31.3 / 38.6 / 48.3 % | 31.2 / 34.6 / 46.8 % | ✓ |
| C2305 | Hyperglycaemia, pasireotide vs octreotide | 57.3 vs 21.7 % (AEs) | 60.4 vs 13.4 % (diabetes-range glucose) | ~ (different definitions) |
| C2305 pasireotide | HbA1c change | rises ~0.5–0.7 | +0.60 | ✓ |
| PAOLA, continued SSA (Gadelha 2014) | Control at 24 wk | 0 % | 0.1 % | ✓ |
| PAOLA, pasireotide 40 / 60 mg | Control at 24 wk | 15 / 20 % | 8.0 / 8.8 % | ✗ (about half) |
| PRIMARYS lanreotide 120 mg (Caron 2014) | ≥20 % volume reduction at 12 / 48 wk | 54.1 / 62.9 % | 55.0 / 61.0 % | ✓ |
| Octreotide meta-analysis (Giustina 2012) | Mean volume reduction | 37.4 % overall (50.6 % LAR studies) | 25.1 % | ✗ low |
| Trainer 2000 pegvisomant 10 / 15 / 20 mg, 12 wk | IGF-1 fall | 26.7 / 50.1 / 62.5 % | 40.1 / 56.3 / 66.9 % | ~ (10 mg high) |
| Trainer 2000 | IGF-1 normal | 54 / 81 / 89 % | 45 / 68 / 80 % | ~ (9–13 points low) |
| van der Lely 2001 | GH on pegvisomant, then 30 d off | ×1.9, returns to baseline | ×1.96, returns to baseline | ✓ |
| van der Lely 2001, titrated to 40 mg | IGF-1 normal | 97 % | 94.4 % | ✓ |
| Sandret 2011 cabergoline alone / added to SSA | IGF-1 normal | 34 / 52 % | 38.8 / 47.9 % | ✓ |
| Starnoni 2016 surgery, micro / macro | Remission | 77.9 / 52.7 % | 78.4 / 54.4 % | ✓ (residual distribution calibrated) |
| Jenkins 2006 radiotherapy | Mean GH ratio at 2 y / 10 y | 0.39 / 0.15 | 0.46 / 0.18 | ✓ |
| Jenkins 2006 | GH<2.5 (RIA) at 2 / 10 y; IGF-1 normal at 10 y | 22 / 60 %; 63 % | 20 / 73 %; 57 % | ~ |
| Henry 2013 pasireotide 900 µg bid | Insulin secretion | −62 to −78 % | −72 % | ✓ |

**Shiny:**
- 75 output evaluations ran without error in `shiny::testServer` across 5 input sets, including the virtual-population run:
  - octreotide 30 mg;
  - pasireotide 60 mg after a residual resection in a sparsely granulated tumour;
  - pegvisomant 20 mg;
  - lanreotide + pegvisomant + cabergoline after cure, with radiotherapy and a custom phenotype;
  - radiotherapy alone over 10 years.
- The app was then launched with `runApp`. All 9 tabs rendered in headless Chromium with no Shiny output errors and no page errors.

## 4. Known limitations (stated, not hidden)

- **PAOLA is under-predicted by about half** (8–9 vs 15–20 %). The selected SSA-resistant population in the model is dominated by high GH secretors, so the extra SSTR5 effect of pasireotide rarely brings IGF-1 into range. In the trial, responders started from GH 5.1 ng/mL and IGF-1 519 ng/mL (Schmid 2016), which implies a larger rescue effect. Raising SSTR5 efficacy to fit PAOLA over-predicted GH control in the C2305 pasireotide arm, so the miss was kept.
- **Pegvisomant normalisation is 9–13 points low, while the mean IGF-1 falls match.** The baseline IGF-1 distribution of the Trainer 2000 cohort is not reported in the abstract and is assumed here. The steep dose-response (`NPEG` 3) is an empirical term that absorbs the dose-dependent clearance reported by Muto 2011.
- **Mean tumour shrinkage on octreotide (25 %) is below the meta-analysis (37–51 %).** The model was fitted to PRIMARYS, a prospective trial with central reading, rather than to the largely uncontrolled series in the meta-analysis.
- **Assumptions without direct human data:**
  - the insulin → hepatic GH-sensitivity exponent (`GHS`);
  - the IGF-1 feedback exponent on the adenoma (`GFB`);
  - the cabergoline EC50;
  - the in vivo receptor-exposure factor (`POT`);
  - the two-phenotype beta distributions.
  All are calibrated, not measured.
- **GH is the 24-h mean.** Pulsatility and the OGTT nadir are not modelled; "GH < 1 ng/mL" is used as a proxy for the 2010 cure criteria.
- **The radiotherapy comparison mixes assays.** Jenkins 2006 used RIA-era GH assays, so the GH<2.5 comparison uses 1.25 ng/mL in the model. Hypopituitarism after radiotherapy is not modelled.
- **Not calibrated to clinical data:** the LV mass index trajectory (direction only, Hradec 1999), the cumulative IGF-1 excess index, and the SMR read-out (a step function from Holdaway 2008, not a survival model).
