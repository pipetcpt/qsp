# Carcinoid Syndrome (Functional Midgut NET) — QSP Model v2.0

카르시노이드 증후군 (기능성 중장 신경내분비종양) QSP 모델 v2.0

Quantitative Systems Pharmacology model of **carcinoid syndrome from a
well-differentiated midgut neuroendocrine tumour with liver metastases**:
tumour serotonin synthesis, storage and release, platelet uptake and urinary
5-HIAA, tachykinin-driven flushing, serotonin-driven diarrhoea, 5-HT2B valve
fibrosis (carcinoid heart disease) and NT-proBNP, tumour growth, and the
drugs used to treat it.

> **Validated 2026-12-13** by the scheduled validation routine (Claude Code,
> `claude-opus-5-5`). v1 was rebuilt. See
> [`carcsyn_validation_report.md`](carcsyn_validation_report.md) for the
> v1 findings, the v2 design, every fitted parameter and every held-out check,
> including the ones the model misses.

## Files

| File | Purpose |
| ---- | ------- |
| [`carcsyn_qsp_model.dot`](carcsyn_qsp_model.dot) / [`.svg`](carcsyn_qsp_model.svg) / [`.png`](carcsyn_qsp_model.png) | Mechanistic map (~130 nodes, 15 clusters) |
| [`carcsyn_mrgsolve_model.R`](carcsyn_mrgsolve_model.R) | 33-state mrgsolve model (time in days), 16 regimens, virtual-trial helpers |
| [`carcsyn_fit.R`](carcsyn_fit.R) → [`carcsyn_fit.csv`](carcsyn_fit.csv), [`carcsyn_fit_output.txt`](carcsyn_fit_output.txt) | Fits one parameter per published number on a training population (seed 11) |
| [`carcsyn_validation.R`](carcsyn_validation.R) → [`carcsyn_calibration.csv`](carcsyn_calibration.csv), [`carcsyn_validation_output.txt`](carcsyn_validation_output.txt) | Structural, PK, fitted and held-out checks on an independent population (seed 2026) |
| [`carcsyn_shiny_app.R`](carcsyn_shiny_app.R), [`carcsyn_shiny_test.R`](carcsyn_shiny_test.R) | 10-tab Shiny app and its `testServer` check |
| [`carcsyn_references.md`](carcsyn_references.md) | 86 references, every PMID verified against PubMed |
| [`carcsyn_validation_report.md`](carcsyn_validation_report.md) | Validation report |

## Model structure (v2.0)

* **PK (21 states)**: octreotide s.c. and LAR (two-step microsphere release),
  lanreotide autogel (NET population PK), pasireotide LAR, telotristat ethyl →
  LP-778902, everolimus, cabozantinib, interferon-α (with an effect
  compartment), ¹⁷⁷Lu activity retained in tumour, an embolisation pulse and a
  crisis trigger.
* **Somatostatin receptors**: competitive sst2 and sst5 occupancy from
  published Ki values. sst2 inhibits exocytosis, 5-HT synthesis and tumour
  growth; sst5 adds a smaller effect.
* **Serotonin**: tumour synthesis ∝ viable tumour × (1 − SSA) × (1 − TPH1
  inhibition); a tumour store that is released or degraded intracellularly.
  Both routes end in urinary 5-HIAA, so u5-HIAA tracks synthesis and the
  symptoms track release. Free plasma 5-HT is quasi-steady; whole-blood
  (platelet) 5-HT saturates.
* **Symptoms**: bowel movements are driven by free 5-HT, with a near-saturated
  response fitted to TELESTAR. Flushing is driven by tachykinin/kallikrein
  secretion, so it responds to SSAs but not to telotristat.
* **Tumour**: viable mass grows at a per-patient rate, slowed by SSAs,
  everolimus, cabozantinib and IFN-α. ¹⁷⁷Lu kills in proportion to the absorbed
  dose rate. Killed tissue stays visible on imaging until it is cleared, and
  progression is read RECIST-style from the imaged volume.
* **Carcinoid heart disease**: 5-HT2B activation of valve interstitial cells
  drives irreversible fibrosis. NT-proBNP crosses 260 pg/mL at the CHD
  threshold.
* **Virtual trials**: PROMID, CLARINET, NETTER-1, NETTER-2, RADIANT-2/-4,
  CABINET and the pasireotide phase III trial. Each trial population's growth
  rate is fitted to its control arm, and the treatment arms are either fitted
  (one number each) or held out.

## Run

```r
# from carcinoid-syndrome/
source("carcsyn_mrgsolve_model.R")
head(cs_sim("OCT30_TEL250", days = 365))
shiny::runApp("carcsyn_shiny_app.R")
```

```bash
Rscript carcsyn_fit.R > carcsyn_fit_output.txt          # ~40 min
Rscript carcsyn_validation.R > carcsyn_validation_output.txt
Rscript carcsyn_shiny_test.R
dot -Tsvg carcsyn_qsp_model.dot -o carcsyn_qsp_model.svg
dot -Tpng -Gdpi=150 carcsyn_qsp_model.dot -o carcsyn_qsp_model.png
```

## Limits

Research and teaching use only, not for clinical decisions. The model does
not reproduce TELESTAR's flat dose response, the size of CLARINET's
lanreotide benefit, RADIANT-2's modest everolimus effect or pasireotide's PFS
advantage. The carcinoid-crisis tab is illustrative and uncalibrated. Details
are in the validation report.
