# Carcinoid Syndrome (functional midgut NET) — QSP model v2, independent second build
# 카르시노이드 증후군 (기능성 중장 신경내분비종양) — QSP 모델 v2

Well-differentiated midgut neuroendocrine tumour with liver metastases. Hepatic
metastases release serotonin (5-HT), tachykinins and other amines straight into
the hepatic veins, bypassing hepatic first-pass metabolism. This causes
flushing, secretory diarrhoea and, through 5-HT2B signalling on right-heart
valve cells, carcinoid heart disease (CHD). The model covers the
tryptophan → 5-HT → 5-HIAA pathway, somatostatin-analogue (SSA) pharmacology,
TPH1 inhibition with telotristat, tumour control with SSAs, everolimus,
cabozantinib, ¹⁷⁷Lu-DOTATATE and hepatic embolisation, and the biomarkers used
in the clinic.

간전이가 있는 잘 분화된 중장 신경내분비종양 모델입니다. 세로토닌 경로, 소마토스타틴 유사체(SSA) 약리,
텔로트리스타트에 의한 TPH1 억제, SSA·에베로리무스·카보잔티닙·¹⁷⁷Lu-DOTATATE·간동맥 색전술에 의한 종양
조절, 카르시노이드 심장병, 그리고 임상 바이오마커를 다룹니다.

> **Cross-check build.** The canonical v2 is in the parent directory ([`../`](../)). This build was written in a parallel session without seeing it, and is kept for comparison (see [`../carcsyn_validation_report.md` §7](../carcsyn_validation_report.md)). Run every script from this directory.

**Status:** validated and rebuilt on 2026-12-13. See
[carcsyn_validation_report.md](carcsyn_validation_report.md) for what v1 got
wrong, every calibration target, and every check the model misses.

## Files

| File | Purpose |
|------|---------|
| [`carcsyn_qsp_model.dot`](carcsyn_qsp_model.dot) / [`.svg`](carcsyn_qsp_model.svg) / [`.png`](carcsyn_qsp_model.png) | Mechanistic map: 155 nodes, 16 clusters, including cluster 15 for the ODE states. Inhibitory edges are drawn as tee arrows. |
| [`carcsyn_mrgsolve_model.R`](carcsyn_mrgsolve_model.R) | mrgsolve model v2 (34 ODEs, hours) with 12 scenarios |
| [`carcsyn_trials.R`](carcsyn_trials.R) | Virtual population, RECIST-like progression and virtual trials (Kvols, TELESTAR/TELECAST, PROMID, CLARINET, NETTER-1/2, RADIANT-2/4, CABINET, Wolin 2015, CHD cohorts) |
| [`carcsyn_fit.R`](carcsyn_fit.R) → [`carcsyn_fit.csv`](carcsyn_fit.csv) | Calibration. Each fitted parameter is matched to one target. |
| [`carcsyn_validation.R`](carcsyn_validation.R) → [`carcsyn_validation_output.txt`](carcsyn_validation_output.txt), [`carcsyn_calibration.csv`](carcsyn_calibration.csv) | Structural, PK, fitted and held-out checks, run on unseen virtual patients |
| [`carcsyn_shiny_app.R`](carcsyn_shiny_app.R) | Shiny dashboard with 10 tabs |
| [`carcsyn_shiny_test.R`](carcsyn_shiny_test.R) | Renders every Shiny output with `shiny::testServer` |
| [`carcsyn_references.md`](carcsyn_references.md) | 100 references, all checked against PubMed |
| [`carcsyn_validation_report.md`](carcsyn_validation_report.md) | Validation report |

## Model structure (34 ODE states, time in hours)

* **PK (19 states):**
  * octreotide s.c. and LAR: 2-compartment, with LAR release starting after a 4-day lag
  * lanreotide autogel and pasireotide LAR: slow depot release
  * telotristat ethyl → telotristat
  * everolimus: 2-compartment
  * cabozantinib
  * ¹⁷⁷Lu activity in the tumour, which sets the absorbed dose rate
  * an embolisation pulse
  * a surgical or anaesthetic secretagogue trigger
  * SSA tachyphylaxis
* **SSA receptor model:** octreotide, lanreotide and pasireotide compete for SSTR2 and SSTR5. The resulting signal is split between three effects:
  * inhibition of exocytosis (release of 5-HT and neurokinin A)
  * inhibition of 5-HT synthesis
  * antiproliferative effect
* **Tumour:** viable mass grows at a per-patient rate under logistic saturation. SSTR signalling, everolimus and cabozantinib slow growth; they do not kill cells. Radiation (α · dose rate) and embolisation move cells into a damaged pool, which is cleared with a 60-day half-life. The sum of diameters is taken as ∝ (total mass)^⅓.
* **Serotonin:**
  * Tryptophan is the TPH1 substrate. It comes from diet and is lost to kynurenine.
  * Tumour 5-HT is stored, then either released by exocytosis or degraded inside the cell.
  * Free plasma 5-HT is cleared by lung and liver MAO-A and taken up by platelets through saturable SERT.
  * The body 5-HIAA pool feeds urinary 5-HIAA.
  * The healthy gut enterochromaffin source is also blocked by telotristat.
* **Symptoms and biomarkers:**
  * diarrhoea (bowel movements/day) driven by plasma 5-HT
  * flushing driven by neurokinin A
  * placebo response for blinded trials
  * chromogranin A
* **Carcinoid heart disease:** plasma 5-HT activates valve interstitial cells through 5-HT2B. This builds irreversible valve fibrosis (0-1 score), which raises NT-proBNP.
* **Baseline:** for the tumour present at t = 0, every fast state starts at its exact steady state, computed in closed form in `$MAIN`. With growth switched off, the model is stationary.

## Scenarios (`build_scenarios()`)

| ID | Regimen |
|----|---------|
| S01 | Untreated |
| S02 | Octreotide s.c. 150 µg tid (Kvols 1986) |
| S03 | Octreotide LAR 30 mg q4w (PROMID) |
| S04 | Lanreotide autogel 120 mg q4w (CLARINET, ELECT) |
| S05 | Pasireotide LAR 60 mg q4w (Wolin 2015) |
| S06 | Octreotide LAR + telotristat 250 mg tid (TELESTAR) |
| S07 | Octreotide LAR + telotristat 500 mg tid |
| S08 | Octreotide LAR + everolimus 10 mg (RADIANT-2) |
| S09 | Octreotide LAR + cabozantinib 60 mg (CABINET) |
| S10 | Octreotide LAR + ¹⁷⁷Lu-DOTATATE 7.4 GBq × 4 (NETTER-1) |
| S11 | Hepatic embolisation + octreotide LAR |
| S12 | Lanreotide + telotristat + ¹⁷⁷Lu-DOTATATE |

## Shiny dashboard (10 tabs)

1. Patient profile
2. PK & SSTR occupancy
3. Serotonin pathway
4. Symptoms
5. Tumour & RECIST
6. Carcinoid heart disease
7. Scenario comparison
8. Biomarkers
9. Carcinoid crisis
10. Calibration table

The sidebar sets tumour mass, secretory activity, doubling time, hepatic bypass,
baseline valve score, renal function and the regimen.

## Run

```bash
Rscript carcsyn_mrgsolve_model.R          # 12 scenarios, summary table
Rscript carcsyn_validation.R              # all checks (~20 min)
Rscript -e 'shiny::runApp("carcsyn_shiny_app.R")'
dot -Tsvg carcsyn_qsp_model.dot -o carcsyn_qsp_model.svg
dot -Tpng -Gdpi=150 carcsyn_qsp_model.dot -o carcsyn_qsp_model.png
```

Requires R with mrgsolve (≥ 1.0), dplyr, tidyr, ggplot2 and shiny.

## Limitations

The full list of misses is in the validation report. In summary:

* Tumour growth rates are fitted separately to each trial's control arm. Trial populations differ (CLARINET enrolled mostly stable disease; NETTER-1 enrolled patients progressing on SSA), and the model does not predict who enters which trial.
* Telotristat PK comes from the US label, not a peer-reviewed source.
* The in vivo SSA potency is fitted. It lies below in vitro SSTR2 affinities, which suggests receptor reserve that the model lumps into one EC50.
* There is no overall survival, no new-lesion progression, no grade or Ki-67 covariate, and no niacin or pellagra endpoint beyond the tryptophan level.
