# Chronic Myeloid Leukemia (CML) — QSP Model (v2)

> **Second, independent build (cross-check).** Two scheduled sessions validated CML on 2026-12-15 at the same time. The primary v2 is in the parent directory (`../`); this build was kept, following the repository's convention for duplicate runs, as an independent cross-check with a different structure. It shares no code with the primary build.

[![CML QSP Model Map](cml_qsp_model.png)](cml_qsp_model.svg)

> v1 (2026-06-20) never compiled. It was rebuilt as v2 during the 2026-12-15
> validation. See [`cml_validation_report.md`](cml_validation_report.md) (this build) for what was
> wrong, what was fitted, and every check that passes or misses.

## Files

| File | Content |
|------|---------|
| `cml_mrgsolve_model.R` | v2 mrgsolve model (22 ODEs, time in days), dosing helpers, 8 scenarios, virtual-population and TFR functions |
| `cml_calibrate.R` → `cml_calibrated_params.rds` | calibration (virtual population of 500, fixed seed) |
| `cml_validate.R` → `cml_validation_results.csv` | structural, PK, fitted and held-out checks |
| `cml_validation_anchors.csv` | every input, fitting target and held-out target with its PMID |
| `cml_shiny_app.R`, `cml_shiny_test.R` | 9-tab Shiny app (sources the model) and its `testServer` smoke test |
| `cml_qsp_model.dot/.svg/.png` | mechanistic map (13 clusters) |
| `cml_references.md` | 67 references, all PMIDs verified |

```bash
Rscript cml_calibrate.R        # ~15 min
Rscript cml_validate.R         # ~15 s
Rscript cml_mrgsolve_model.R   # scenario table
Rscript cml_shiny_test.R
LC_ALL=C.UTF-8 Rscript -e 'shiny::runApp("cml_shiny_app.R")'
```

## Model structure

- **Leukaemic hierarchy.** This follows Michor 2005. Cycling (P) and quiescent (Q) leukaemic stem cells feed progenitors (L1), then differentiated precursors (L2), then mature cells (L3). Turnover rates are d2 = 0.05/d and d3 = 1/d (Michor); d1 is fitted (0.017/d, against Michor's 0.008).
- **What TKIs do.** TKIs block BCR-ABL-driven production (a_x, b_x × (1 − INH)). They also add apoptosis of L2 and kill cycling LSCs. Quiescent LSCs are spared. Part of LSC self-renewal at an empty niche is BCR-ABL dependent, so LSCs do not regrow while drug is given.
- **Normal haematopoiesis.** Normal (Ph-negative) cells, Y0 → Y1 → Y3, are suppressed by the leukaemic precursor mass and recover on TKI.
- **BCR-ABL1 readout.** IS = (L3+R3)/(L3+R3+2·Y3).
- **T315I subclone (R0–R3).** It has neutral fitness and responds only to asciminib, with its EC50 multiplied by a fitted shift.
- **Immune effector E.** E follows an immune window: stimulation peaks near MR4 (Hähnel 2020). Effectors kill LSCs. This is what makes treatment-free remission (TFR) possible.
- **Transformation to accelerated phase / blast crisis (AP/BC).** The hazard is proportional to the progenitor mass. It is fitted to the 58-month median survival on hydroxyurea.
- **PK.** Imatinib, nilotinib, dasatinib and asciminib, each as a 1-compartment oral model. Kinase inhibition is C/(C + EC50·POT). EC50 is fitted per drug to its front-line trial, and POT is a log-normal patient multiplier.
- **Steady state.** Every rate that closes the diagnosis steady state is derived in `$MAIN`, so the untreated patient sits at an exact fixed point.

## Scenarios

1. Untreated natural history
2. Imatinib 400 mg QD
3. Imatinib 400 mg BID
4. Nilotinib 300 mg BID
5. Dasatinib 100 mg QD
6. Asciminib 40 mg BID
7. Imatinib with a T315I subclone, switched to asciminib 200 mg BID at 2 years
8. Imatinib for 6 years, then stopped (TFR attempt)

## Limits

- The model has a single source of variability in response, drug potency, plus an immune-strength term.
- It does not model switching or dose changes in response to resistance or intolerance, which happened in the trials.
- No adverse events are simulated. The map shows them for orientation only.
- Bosutinib and ponatinib appear in the map only.
- Misses are listed in the validation report. They include the depth of response at 5 years, late TFR relapses, and the effect of treatment duration on TFR.
