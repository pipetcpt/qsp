# Chronic myeloid leukaemia QSP model — validation report

> **Second, independent build (cross-check).** Two scheduled sessions validated CML on 2026-12-15 at the same time. The primary v2 is in the parent directory (`../`); this build was kept, following the repository's convention for duplicate runs, as an independent cross-check with a different structure. It shares no code with the primary build.

**Date (UTC):** 2026-12-15 · **Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Model:** `chronic-myeloid-leukemia/second_build/` · **Verdict:** FAIL → PASS (v2 rebuild, 34/44 checks, 10 misses recorded)

Reproduce with (R 4.3.3, mrgsolve 2.0.1, shiny 1.8.0, Graphviz 2.43.0):

```bash
Rscript cml_calibrate.R      # 2 passes, ~15 min -> cml_calibrated_params.rds
Rscript cml_validate.R       # 44 structural / PK / fitted / held-out checks -> cml_validation_results.csv
Rscript cml_shiny_test.R     # every Shiny output under testServer, 5 input states (110/110)
Rscript cml_mrgsolve_model.R # 8 scenarios, summary table
python3 ../../scripts/validate_refs.py cml_references.md
dot -Tsvg cml_qsp_model.dot -o cml_qsp_model.svg && dot -Tpng -Gdpi=150 cml_qsp_model.dot -o cml_qsp_model.png
```

---

## 1. Summary

v1 did not compile. Once patched, it worked in hours but described itself in
days. The sensitive clone grew to 10⁷⁶ cells within a year, the untreated run hit
NaN at day 1,436, and every TKI left BCR-ABL at 100 % — except asciminib, whose
"MMR" came from negative cell counts. 34 of 60 PMIDs pointed to the wrong paper.

v2 is a rebuild on the Michor 2005 hierarchy. It adds quiescent leukaemic stem
cells (LSC), a T315I subclone, an immune window, a transformation hazard and
the PK of four TKIs. It is calibrated with a 500-patient virtual population to
IRIS, ENESTnd, DASISION, ASC4FIRST, EURO-SKI, Hughes 2019 and Hehlmann 1993. It
passes 34 of 44 checks: structure 8/8, PK 7/7, fitted 8/11, held-out 11/18.

## 2. What was wrong with v1

### 2.1 It did not compile (four independent errors)

```
Error: improper annotation format  input: y0 = 1e4 : HSC initial count   (annotated $INIT in "=" syntax)
invalid class "mrgmod" object: Duplicated model names: y0 y1 ... Cp_asc  ($CMT and $INIT both declare the states)
error: redefinition of 'capture BCRPCT' / 'LOG_IS' / 'Resist_frac'       (declared as double and as capture)
compartments in $CAPTURE (Cp_imt, Cic_imt, ...); mod@cmts slot does not exist
```

### 2.2 Patched, every result was an artefact

- **Time units.** Time ran in hours, but every cell rate was a Michor per-day value.
- **Runaway normal compartment.** The normal HSC had net growth `ay0 − by0 − dy0 = +0.001` with no feedback: y0 went 10⁴ → 6·10⁷ in a year.
- **Runaway sensitive clone.** The sensitive LSC pool `xs` had net growth +0.019/h and reached 1.5·10⁷⁶.
- **Untreated run.** It returned NaN at day 1,436.
- **BCR-ABL readout.** BCR-ABL IS used `xsp` (sensitive-clone progenitors), which grew without bound. IS was therefore 100 % on imatinib, nilotinib and dasatinib at every time point; MMR was never reached.
- **Asciminib.** Asciminib "reached MMR" only because x3 went negative (−4.6·10⁻³⁴).
- **Dosing.** Doses were constant infusions of `mg/day ÷ 24`. Imatinib Cp was "µM" in the code, but Vd was in litres and the dose in µmol. The TFR restart passed 23 initial values through `init()`.
- **Unused states.** The immune parameters were constants with no state. The quiescent pool had no exit except death.
- **Calibration claims.** The header and README claimed calibration to IRIS, ENESTnd, DASISION and ASCEMBL, but nothing was fitted. "ASCEMBL" was cited with the title of the BFORE bosutinib paper.

### 2.3 References and map

- **References.** `validate_refs.py` confirmed 26 of 60 references; the other 34 PMIDs pointed elsewhere. Examples:
  - Roeder 2006 pointed to a CD44 AML paper.
  - Horn 2013 pointed to a cardiothoracic reply.
  - The ENESTnd 5-year paper pointed to a house-dust-mite study.
  - White 2006 (OCT-1) pointed to Hermansky-Pudlak syndrome.
  - Ilander 2017 pointed to a fruit-drying paper.
  - Entry 25 carried a title that does not match the OPTIC paper.
- **Map: drug binding.** Every TKI → BCR-ABL edge was drawn as **activation**. Nilotinib was labelled a DFG-in binder; it is type II.
- **Map: other direction errors.**
  - NK/CTL/perforin → leukaemic cells were drawn as activation.
  - AKT → FoxO3a ("inactivates") was drawn as activation.
  - The adverse-event edges ran from the AE to the drug.
  - ELN milestones were wrong ("MMR not achieved = failure at 6 mo").
- **Map: rendering.** `splines=ortho` dropped every edge label.

## 3. v2

### 3.1 Structure (22 ODEs, time in days)

- **PK (8).** Imatinib, nilotinib, dasatinib and asciminib, each a 1-compartment oral model.
  - Imatinib: CL/F 11 L/h, V/F 290 L.
  - Nilotinib: 21 L/h, 515 L.
  - Dasatinib: 250 L/h, 1,300 L.
  - Asciminib: 6.6 L/h, 60 L.
- **Leukaemic WT clone (5).** Q ⇄ P → L1 → L2 → L3, with d2 = 0.05 and d3 = 1/d from Michor 2005.
  - LSC self-renewal has niche feedback φ = 1/(1 + p_x·LSC).
  - 60 % of the empty-niche self-renewal advantage is BCR-ABL dependent (assumption).
- **TKI action.**
  - Production a_x and b_x are scaled by (1 − INH).
  - L2 apoptosis is KD2·INH.
  - Cycling-LSC kill is KIP·INH.
  - Quiescent LSCs are spared.
- **T315I clone (4).** It has the same hierarchy and neutral fitness at diagnosis. It is hit only by asciminib, at EC50 × FT315.
- **Normal haematopoiesis (3).** Y0 → Y1 → Y3. The Y0 niche is suppressed by the leukaemic precursor mass (L2 + R2).
- **Immune effector E (1).** Stimulation is 2·KE·B/(KE² + B²), which peaks at BCR-ABL ≈ MR4 (Hähnel 2020 structure). Only activity above the diagnosis level kills LSCs.
- **Cumulative AP/BC hazard (1).** It is proportional to the progenitor mass (L1 + R1).
- **Readout.** BCR-ABL IS = (L3 + R3)/(L3 + R3 + 2·Y3).
- **Steady state.** Every rate that closes the diagnosis steady state is derived in `$MAIN`, so the untreated drift over 10 years is 4·10⁻¹⁶.
- **Virtual-population runs.** These use the dosing-interval-averaged inhibition. Cell kinetics are about 100× slower than PK. Check S7 shows the averaged run is within 3·10⁻⁴ log of the full-PK run.

### 3.2 Calibration (`cml_calibrate.R`; 500 virtual patients, fixed seed, 2 passes)

| parameter | value | target |
|---|---|---|
| EC_IM, ω(POT), KD2, KIP, d1 | 0.0876 mg/L, 1.16, 0.064/d, 4.1·10⁻⁴/d, 0.017/d | imatinib: EMR 64 %, MMR at 12 mo 22 %, CCyR by 12 mo 69 %, MMR and MR4.5 by 5 y 60 / 31 % (least squares, 5 targets) |
| EC_NI | 0.0334 mg/L | ENESTnd nilotinib 300 BID MMR at 12 mo 44 % |
| EC_DA | 1.13·10⁻⁴ mg/L | DASISION dasatinib MMR by 12 mo 46 % |
| EC_AS | 0.0055 mg/L | ASC4FIRST asciminib MMR at week 48 67.7 % |
| KEK | 0.00155 /d | EURO-SKI MMR retention at 6 mo 61 % (imatinib 7.5 y, MR4 for the final year) |
| FT315 | 22 | Hughes 2019: T315I on asciminib 200 mg BID, MMR by 12 mo 28 % |
| HBC | 4.3·10⁻⁴ /d | untreated median chronic phase 53 mo (hydroxyurea median survival 58 mo, Hehlmann 1993) |

The imatinib block cannot meet all five targets at once (section 4, A3–A5).

The fitted drug potencies come out in this order: dasatinib ≫ nilotinib ≈ asciminib > imatinib. Expressed relative to plasma exposure, this agrees with O'Hare 2005 (nilotinib 20×, dasatinib 325× imatinib in cells). The EC50s are apparent values on **total** plasma concentration. They absorb protein binding and adherence, and should not be read as cellular IC50s.

## 4. Scorecard — 34 / 44

| group | pass |
|---|---|
| Structural (S1–S8) | 8 / 8 |
| PK (P1–P7) | 7 / 7 |
| Fitted anchors (A1–A11) | 8 / 11 |
| Held-out (H1–H18) | 11 / 18 |

### PK and held-out checks that pass

- **PK.**
  - Imatinib Cmin 982 ng/mL (IRIS 979), and 2,530 at 800 mg/d (TOPS median 2,690).
  - Imatinib t½ 18.3 h; nilotinib 17 h; dasatinib 3.6 h.
  - Asciminib daily AUC 12,150 ng·h/mL (popPK 12,600).
- **Early response.**
  - EMR (BCR-ABL ≤ 10 % at 3 months): nilotinib 86 % (trial 89–91 %), dasatinib 89 % (84 %).
- **5-year MMR.** Nilotinib 75 % (77 %), dasatinib 79 % (76 %).
- **12-month responses.**
  - Nilotinib CCyR-equivalent by 12 months: 79 % (80 %).
  - Imatinib MMR by 12 months: 21 % (DASISION 28 %).
- **Progression.** Freedom from AP/BC at 5 years on imatinib is 95 % (IRIS 93 %).
- **TFR.**
  - EURO-SKI MMR retention at 24 months: 59 % (50 %, band 40–60).
  - 95 % of relapses occur by 6 months (EURO-SKI 78 %, STIM 95 %).
  - ENESTfreedom (nilotinib, MR4.5 for 1 year) MMR at 48 weeks: 59 % (51.6 %).
- **WBC.** WBC falls 76 % after 15 days of nilotinib 400 mg BID (Tanaka: 82 %).

### The ten misses

1. **A3–A5: the imatinib response distribution has the wrong shape.**
   - CCyR by 12 months: 55 % vs 69 %.
   - MMR by 5 years: 51 % vs 60 %.
   - MR4.5 by 5 years: 45 % vs 31 %.

   Between-patient variability comes from one log-normal potency term. In the
   model, patients who reach MMR mostly keep going to MR4.5. In the trials, many
   plateau between MMR and MR4.5, and some switch drug (the trials report ITT on
   the randomised drug). A second source of heterogeneity, such as LSC burden or
   Sokal risk, would be needed.

2. **H6, H8: MR4.5 by 5 years is over-predicted for second-generation TKIs.**
   Nilotinib is 68 % vs 54 %, and dasatinib 71 % vs 42 %. The cause is the same
   as in point 1. The model also has no intolerance discontinuations: 39 % of
   dasatinib patients had left study therapy by 5 years.

3. **H1, H2: the BCR-ABL decline in the typical imatinib patient has the wrong slopes.**
   - First slope (months 1–3): 0.034/d vs 0.052 ± 0.018.
   - Second slope (years 1–3): 0.0014/d vs 0.0057 ± 0.0038.

   The fitted d1 (0.017/d, twice Michor's value) lets the typical patient reach
   their plateau within a year. The population rates come out right while the
   individual curve is too flat in years 1–3.

4. **H11: the imatinib dose response is too steep.** 800 mg minus 400 mg gives
   +21 points of MMR at 12 months, against +6 in TOPS. The averaged inhibition is
   close to the steep part of the (1 − INH)² plateau, so doubling exposure moves
   many patients across MMR. A Hill coefficient below 1, or saturable uptake
   (OCT-1), would flatten this curve. Neither was fitted.

5. **H12: ASC4FIRST imatinib-stratum MMR at week 48 is 40 %; the model gives 19 %.**
   The model reproduces ENESTnd's 22 %. The gap between trials (22 % vs 40 %) is
   a difference in assay and population, which one model cannot cover. It is kept
   as an honest miss.

6. **H18: longer treatment does not improve TFR in the model.** Stopping after 9
   years of imatinib gives 6-month retention 10 points lower than stopping after 4
   years; EURO-SKI shows the opposite (OR 1.14 per year). In the model, years
   spent below the immune window (deeper than MR4) let the effector pool decay. A
   memory or homeostatic floor for E would be needed.

### Limits the checks do not test

- **Late rise on continuous therapy.** Deep responders on continuous TKI drift up by about 1 log between years 5 and 10 (for example nilotinib 7.7·10⁻⁶ → 7.0·10⁻⁵ %). This happens because the net regrowth of cycling LSCs at an empty niche is not fully cancelled on drug. The drift stays below MR4.5, but it is not seen clinically.
- **No mutation process.** The T315I subclone is seeded with a fixed size. Acquisition during therapy (Leder 2011) is not simulated, and the subclone's VP prevalence is not calibrated.
- **Transformation.** The AP/BC hazard follows Hehlmann's hydroxyurea arm. Clonal evolution itself is shown in the map only.
- **Not simulated.** No adverse events and no bosutinib or ponatinib; these appear in the map only. There is no dose reduction or intolerance switching.

## 5. App, map and references

- **Shiny.** The app was rewritten in plain `shiny`. v1 needed `shinydashboard` and `plotly`, which were not installed, and carried a private, also non-compiling, copy of the model. v2 sources the model and the calibrated parameters.
  - 9 tabs: patient profile, PK, PD / target engagement, clinical endpoints, scenario comparison, biomarkers, virtual population, TFR and validation.
  - Under `testServer`, 110 of 110 outputs render in 5 input states.
  - In headless Chromium after launch, all 9 tabs show 0 output errors and 0 page errors.
- **Map semantics fixed.**
  - 6 TKI → BCR-ABL edges are now tees, with binding types (imatinib and nilotinib type II, dasatinib and bosutinib type I, asciminib STAMP).
  - NK/CTL/perforin now end in tees on leukaemic cells and LSCs.
  - AKT ⊣ FoxO3a and the SH3 auto-inhibition tee.
  - Adverse-event edges now run drug → AE.
  - ELN 2020 milestones are corrected.
  - IS is now defined as L3/(L3 + 2·Y3).
- **Map content.**
  - PK nodes carry the v2 values.
  - A v2 ODE cluster (12 nodes) was added, and two isolated nodes were connected.
  - The map has 183 nodes, 13 clusters and 232 edges.
  - The layout is `splines=spline, newrank=true`, so edge labels are drawn. It was re-rendered to SVG and 150-dpi PNG.
- **References.** Rebuilt to 67 entries, 67/67 verified against PubMed E-utilities, with year, volume and first page cross-checked. Each entry is tagged as input, fitted or held-out; see also `cml_validation_anchors.csv`.
