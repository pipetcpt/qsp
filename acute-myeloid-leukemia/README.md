# Acute Myeloid Leukemia (AML) — QSP Model

Quantitative Systems Pharmacology library entry for **acute myeloid leukaemia**. It covers
leukaemic stem/progenitor self-renewal and competition with normal haematopoiesis in the marrow niche,
clonal selection of a resistant subclone, and eight drugs: cytarabine (with intracellular ara-CTP),
daunorubicin, azacitidine (DNMT1 depletion), venetoclax (with the posaconazole interaction),
gilteritinib (FLT3), enasidenib (IDH2/2-HG), and ATRA plus arsenic trioxide for APL.

## Version

**v2.0 (2026-12-10).** The model was re-validated and rewritten. v1 did not compile; once patched, its
leukaemia grew without bound, and blood counts rose as blasts reached 100 %. Its PK used per-hour
constants on a time axis in days, its Shiny app had hard-coded response probabilities, and 36 of its
50 PMIDs were wrong. v2 has an exact healthy steady state and two competing clones that share one
niche. A virtual population is calibrated against 62 targets, 55 of which fall within range.
See [`aml_validation_report.md`](aml_validation_report.md).

## Files

| File | Purpose |
| ---- | ------- |
| [`aml_qsp_model.dot`](aml_qsp_model.dot) | Mechanistic map source (179 nodes, 12 clusters, 261 edges) |
| [`aml_qsp_model.svg`](aml_qsp_model.svg) / [`aml_qsp_model.png`](aml_qsp_model.png) | Vector and 150-dpi renders |
| [`aml_mrgsolve_model.R`](aml_mrgsolve_model.R) | 35-state mrgsolve model, 17 regimens, virtual populations, `aml_validate()` |
| [`aml_calibration.csv`](aml_calibration.csv) | 62 calibration targets with model values (written by `aml_validate()`) |
| [`aml_shiny_app.R`](aml_shiny_app.R) | 9-tab Shiny dashboard that sources the model file |
| [`aml_references.md`](aml_references.md) | 60 PubMed-linked references, all verified |
| [`aml_validation_report.md`](aml_validation_report.md) | Validation report (2026-12-10) |

## Running

```bash
Rscript acute-myeloid-leukemia/aml_mrgsolve_model.R          # typical patients + calibration suite (~4 min)
Rscript -e 'shiny::runApp("acute-myeloid-leukemia/aml_shiny_app.R")'
```

Packages: mrgsolve, dplyr, tidyr, ggplot2, shiny.

## Model structure (time in days)

- **Marrow niche.** The niche signal is `s = 1/(1 + ks·X)`, where X is the normal plus leukaemic marrow mass. Normal stem/progenitor
  cells (N, self-renewal aN = 0.70) and two leukaemic clones (self-renewal aL ≈ 0.87) all divide with the
  self-renewal probability `a·s`. With `ks = 2aN − 1`, the healthy marrow is an exact steady state, and a clone with a
  higher self-renewal probability displaces it. That displacement, together with cytokine suppression of normal output, produces the cytopenias at diagnosis.
- **Clones.** There is a drug-sensitive clone (S) and a resistant subclone (R). Each has a self-renewing L pool and a
  non-self-renewing blast pool B. The R clone has reduced chemo, venetoclax and HMA sensitivity and may lack the FLT3 target.
  A clone below about one cell cannot regrow.
- **Drug actions.** Ara-CTP and daunorubicin kill cycling cells. Venetoclax causes apoptosis, potentiated by HMA and ara-CTP.
  Azacitidine, FLT3 inhibition, 2-HG removal and ATRA lower leukaemic self-renewal. IDH2 inhibition and ATRA also force
  maturation into circulating leukaemia-derived cells, which feed the differentiation-syndrome flag. Arsenic trioxide eliminates APL stem cells.
- **Blood counts.** A Friberg neutrophil chain, a platelet chain and haemoglobin are fed by N. A per-patient
  marrow-reserve factor produces the CRi/CRh responses seen in older patients.
- **Virtual populations.** Presets are `fit_young`, `fit_older`, `unfit`, `rr` and `apl`. Each sets the distributions of chemo, BCL-2 and
  differentiation sensitivity, subclone prevalence and size, and marrow reserve.

## Main calibration results

| Trial | Observed | Model |
|-------|----------|-------|
| Löwenberg 2009, cycle-1 CR, daunorubicin 45 / 90 | 35 / 52 % | 42 / 55 % |
| E1900, CR, daunorubicin 45 / 90 | 57.3 / 70.6 % | 63 / 66 % |
| VIALE-A, CR and CR+CRi, AZA | 17.9 / 28.3 % | 15.7 / 23.3 % |
| VIALE-A, CR and CR+CRi, VEN+AZA | 36.7 / 66.4 % | 37.0 / 60.7 % |
| VIALE-C, CR+CRi, LDAC / VEN+LDAC | 13 / 48 % | 12.3 / 41.7 % |
| Venetoclax monotherapy, R/R | 19 % | 18.7 % |
| ADMIRAL, gilteritinib CR/CRh and CR | 34.0 / 21.1 % | 35.0 / 26.0 % |
| Enasidenib, CR and time to CR | 19.3 %, 3.7 mo | 21.3 %, 2.8 mo |
| APL0406, ATRA + ATO CR and DS | 100 / 19 % | 100 / 20 % |

Misses: flow-MRD negativity among CRs after 7+3 (16 % vs ~60 %), enasidenib ORR (29 % vs 40 %; the model has no PR),
ATRA monotherapy CR (37 % vs 85 %), and no relapse on ATRA alone. Overall survival is not modelled.

## Disclaimer

This model is for research and education only. It is not for clinical decision-making.
