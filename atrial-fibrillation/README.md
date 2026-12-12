# 심방세동 (Atrial Fibrillation, AF) — QSP Model

> **Validated 2026-12-12 (v2).** v1 could not be loaded and, once patched, had no steady state. The model was rebuilt and checked against trial data: 58/70 checks pass. Details: [af_validation_report.md](af_validation_report.md).

## 개요 (Overview)

심방세동은 가장 흔한 지속성 부정맥입니다. 이 모델은 AF의 발생·유지(유발 박동 × 기질), 전기적·구조적 리모델링, 율동 조절(아미오다론·소탈롤·드로네다론·폐정맥 격리술), 맥박수 조절(메토프롤롤·딜티아젬·디곡신), 그리고 항혈전 치료(아픽사반·와파린·아스피린)에 따른 뇌졸중·출혈을 하나의 ODE 시스템으로 연결합니다.

## 모델 구조 (v2, 34 ODE states, time in hours)

| Block | States | Key idea | Calibrated to |
|---|---|---|---|
| Antiarrhythmic PK | amiodarone (4), sotalol (2), dronedarone (2) | amiodarone adipose depot, terminal t½ months | label / Holt 1983 |
| Rate-control PK | metoprolol (2), diltiazem (2), digoxin (3) | independent action at the AV node | Farshi 1999 |
| Antithrombotic PK/PD | apixaban (3), S-warfarin (2), aspirin (2), platelet COX-1, factors II/VII/X | INR from factor levels; apixaban inhibits thrombin generation | ARISTOTLE PK, Crowther 1999 |
| Rhythm | P(AF), electrical remodelling, fibrosis, LA diameter, recurrence-free | substrate index = LA × fibrosis / wavelength (ERP × CV) | SAFE-T, EURIDIS/ADONIS, CARAF, EARLY-AF |
| Outcomes | cumulative TE, ICH, major bleeding, AF time | TE ∝ burden^0.33; warfarin's extra ICH via factor VII depletion | ARISTOTLE, AVERROES, ARTESiA, Hart 2007 |

## 파일 (Files)

| File | Content |
|---|---|
| [af_mrgsolve_model.R](af_mrgsolve_model.R) | mrgsolve model, virtual-trial functions, 10 scenarios, `af_validate()` (70 checks) |
| [af_shiny_app.R](af_shiny_app.R) | Shiny app, 9 tabs (patient profile, PK, rhythm PD, rate control, anticoagulation & endpoints, scenarios, biomarkers, calibration, about); sources the model |
| [af_qsp_model.dot](af_qsp_model.dot) / [.svg](af_qsp_model.svg) / [.png](af_qsp_model.png) | Mechanistic map: 183 nodes, 13 clusters, incl. an ODE-state cluster |
| [af_references.md](af_references.md) | 72 PubMed-verified references, each with its use in the model |
| [af_calibration.csv](af_calibration.csv) · [af_scenarios.csv](af_scenarios.csv) · [af_validation_output.txt](af_validation_output.txt) | Outputs of `Rscript af_mrgsolve_model.R` |
| [af_validation_report.md](af_validation_report.md) | Validation report |

## 실행 (Run)

```bash
Rscript af_mrgsolve_model.R                       # scenarios + validation (~1 min)
Rscript -e 'shiny::runApp("af_shiny_app.R")'      # dashboard
```

## 시나리오 요약 (default patient: persistent AF, CHA2DS2-VASc 4, 3 years)

| Regimen | Stroke/SE | ICH | Major bleeding |
|---|---|---|---|
| No therapy | 11.9 % | 0.66 % | 3.0 % |
| Aspirin 81 mg | 9.3 % | 0.84 % | 3.8 % |
| Metoprolol + apixaban | 4.3 % | 0.71 % | 6.7 % |
| Metoprolol + warfarin | 5.2 % | 1.40 % | 9.6 % |
| Amiodarone + cardioversion + apixaban | 2.9 % | 0.71 % | 6.7 % |

Main limits: implanted-monitor recurrence (EARLY-AF) and fibrosis dependence after ablation (DECAAF) are not reproduced; QTc and NT-proBNP are illustrative; mortality and heart failure are not modelled.
