# Breast Cancer QSP Model · 유방암 정량적 시스템 약리학 모델

**v2.0 — rebuilt and validated 2026-12-13** (see [`bc_validation_report.md`](bc_validation_report.md)).
v1 (2026-06-21) is superseded. Its ODE code never compiled, and once patched every endocrine/CDK4/6 arm equalled no treatment (see the report, §1).

---

## 질환 개요 (Disease Overview)

유방암은 전 세계 여성에서 가장 흔한 악성 종양으로, 2020년 기준 연간 약 230만 명의 신규 환자가 발생합니다. 수용체 발현에 따라 호르몬 수용체 양성(HR+)/HER2 음성(약 70%), HER2 양성(15~20%), 삼중음성(TNBC, 약 15%)으로 나뉘며, 각 아형마다 표준 치료가 다릅니다. HR+ 전이성 유방암은 아로마타제 억제제(AI)와 CDK4/6 억제제 병용, HER2+는 트라스투주맙·퍼투주맙 이중 차단과 탁산, TNBC는 면역관문억제제(PD-L1 양성)와 생식세포 BRCA 변이 환자의 PARP 억제제가 핵심입니다.

Breast cancer is the most common malignancy in women (≈2.3 million new cases in 2020). It is divided by receptor status into HR+/HER2− (~70 %), HER2+ (15–20 %) and triple-negative (TNBC, ~15 %) disease, each with its own standard of care: aromatase inhibitor + CDK4/6 inhibitor for HR+ metastatic disease, dual HER2 blockade with a taxane for HER2+, and PD-1 blockade (PD-L1+) or PARP inhibition (germline BRCA) for TNBC.

---

## Model structure · 모델 구조 (v2.0)

Time unit **day**; 27 ODE states (17 PK + 10 disease). Every parameter in `bc_mrgsolve_model.R` is tagged `[LIT]`, `[FIT Cn]` or `[ASSUMED]`.

| Block | States | Source |
|-------|--------|--------|
| Letrozole, palbociclib, ribociclib, olaparib (oral, 1-cmt + depot) | 8 | product labels, Lu 2021, Zhou 2019 |
| Trastuzumab, pertuzumab, pembrolizumab, docetaxel (2-cmt) | 8 | Bruno 2005, Garg 2014, Ahamadi 2017, Bruno 1996 |
| K-PD exposure for chemotherapy without PK (TPC, paclitaxel/carboplatin, AC) | 1 | assumed |
| Plasma estradiol (aromatase inhibition) | 1 | Geisler 2002 |
| Tumour: drug-sensitive clone TS and resistant clone TR | 2 | — |
| Friberg neutrophil chain (PROL, 3 transit, CIRC) | 5 | Friberg 2002 |
| CA 15-3, cumulative death hazard | 2 | — |

Tumour growth per clone: `dV/dt = V·(prolif − death)`, with
`prolif = KP·(1 − ENDO·ESUP)·(1 − HDEP·HB)·(1 − CDKE·OCC)` and `death = PHI·KP + drug kill + immune kill`.
ESUP is the loss of ER activation caused by E2 suppression, HB the HER2-pathway block by trastuzumab ± pertuzumab, and OCC the CDK4/6 occupancy. The CDK4/6 occupancy constants of palbociclib and ribociclib come from their neutropenia rates, so the same occupancy drives marrow and tumour. The resistant clone does not respond to endocrine, cytotoxic or PARP therapy but still responds to HER2 blockade, CDK4/6 inhibition and immune killing. SLD = SLD0·V^⅓, Ki-67 = K670 × relative proliferation.

**Virtual trials.** Each subtype has a virtual population with variability in growth, resistant fraction, drug sensitivity and immune potential. Scans follow each trial's schedule, and RECIST 1.1 is applied: a confirmed response needs two consecutive scans at ≤ −30 %; progression is ≥ +20 % and ≥ +5 mm from nadir. For OS, a second pass stops therapy at progression.

## Scenarios · 치료 시나리오 (16 regimens, `bc_regimens`)

| Population | Regimens (trial) |
|-----------|------------------|
| HR+/HER2− | letrozole; palbociclib + letrozole (PALOMA-2); ribociclib + letrozole (MONALEESA-2); palbociclib alone |
| HER2+ | docetaxel ± weekly trastuzumab (M77001); trastuzumab alone (Vogel 2002); trastuzumab + docetaxel ± pertuzumab (CLEOPATRA); docetaxel 75 mg/m² |
| TNBC gBRCA | olaparib vs chemotherapy of physician's choice (OlympiAD) |
| TNBC PD-L1+ | pembrolizumab (KEYNOTE-086 B) |
| Early TNBC | neoadjuvant paclitaxel/carboplatin → AC ± pembrolizumab (KEYNOTE-522, pCR) |

## Validation summary · 검증 요약

Validated 2026-12-13 by Claude Code (`claude-opus-5-5`): **46/62 checks pass** (structural 7/7, PK 12/13, fitted 13/15, held-out 9/22, falsifier 5/5). The 15 fitted parameters were fitted on a training population; all checks use an independent one.

- **Held-out passes:**
  - MONALEESA-2: ribociclib + letrozole PFS 26.2 mo vs 25.3 observed, control 17.2 vs 16.0, HR 0.50 vs 0.57;
  - PALOMA-2 PFS HR 0.46 vs 0.58;
  - CLEOPATRA: control PFS 12.1 vs 12.4 mo, PFS HR 0.71 vs 0.62, OS HR 0.74 vs 0.68;
  - M77001 docetaxel + trastuzumab ORR 56 vs 61 %;
  - 2-week Ki-67 fall on an aromatase inhibitor 73 vs 76 %.
- **Main misses:**
  - CDK4/6 inhibitors raise the ORR too much (72 vs 55 %);
  - trastuzumab monotherapy and CLEOPATRA ORRs are too low;
  - OlympiAD chemotherapy PFS is too long (8.5 vs 4.2 mo);
  - Ki-67 complete cell-cycle arrest is under-predicted;
  - docetaxel grade-4 neutropenia is under-predicted.

Details are in [`bc_validation_report.md`](bc_validation_report.md) and `bc_calibration.csv`.

## How to run · 실행 방법

```r
# R >= 4.3, mrgsolve >= 1.0, shiny, ggplot2
source("bc_mrgsolve_model.R")                  # compiles the model, defines helpers
head(bc_run("PAL_LET", "HR", days = 365))       # typical patient
p <- bc_pop(400, "HER2", seed = 2026)            # virtual population
bc_trial("P_T_D", p, scan = 63)[c("PFS", "ORR")] # virtual CLEOPATRA arm

shiny::runApp("bc_shiny_app.R")                  # 8 tabs
```

```bash
Rscript bc_fit.R N; Rscript bc_fit.R HR; Rscript bc_fit.R HER2; Rscript bc_fit.R BRCA; Rscript bc_fit.R IO  # refit (~1.5 h)
Rscript bc_validation.R > bc_validation_output.txt                                                       # all checks (~15 min)
dot -Tsvg bc_qsp_model.dot -o bc_qsp_model.svg && dot -Tpng -Gdpi=150 bc_qsp_model.dot -o bc_qsp_model.png
```

## Files · 파일

| File | Content |
|------|---------|
| `bc_mrgsolve_model.R` | v2.0 model (27 ODEs), regimens, virtual populations, RECIST read-out, KM/HR helpers, fitted values |
| `bc_fit.R`, `bc_fit_output.txt` | fitting of the 15 `[FIT]` parameters on the training population (seed 11) |
| `bc_validation.R`, `bc_validation_output.txt`, `bc_calibration.csv` | all checks on the independent validation population (seed 2026) |
| `bc_validation_report.md` | v1 findings, v2 design, results, misses, limitations |
| `bc_shiny_app.R` | Shiny app (sources the model): patient, PK, PD drivers, tumour response, clinical endpoints (virtual trial, KM, waterfall), scenario comparison, biomarkers & toxicity, calibration |
| `bc_qsp_model.dot/.svg/.png` | mechanistic map (209 nodes, 10 clusters incl. the ODE-state cluster) |
| `bc_references.md` | 51 PubMed references, all verified |

## Limitations · 한계

Educational/research model. The tumour is one lumped lesion per patient with two clones. Organ sites, ESR1/PIK3CA evolution, subsequent therapy lines (other than a fixed post-progression growth multiplier) and cardiac toxicity are not represented. Chemotherapies without PK are K-PD exposures. ER+ HER2+ disease, CDK4/6 inhibitors after progression, ADCs (T-DXd, sacituzumab) and abemaciclib appear on the map only.

*Part of the QSP Disease Model Library — see the main [README](../README.md).*
