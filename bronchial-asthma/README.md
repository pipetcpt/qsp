# Bronchial Asthma QSP Model · 기관지 천식 정량적 시스템 약리학 모델

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 호흡기

**v2.0 — rebuilt and validated 2026-12-13** (see [`ba_validation_report.md`](ba_validation_report.md)).
v1 (2026-06-16) is superseded: its ODE code never compiled, and once patched its untreated patient was not at steady state (blood eosinophils 450 → 7/µL, a negative exacerbation hazard). See the report, §1.

[![BA QSP Model](ba_qsp_model.png)](ba_qsp_model.svg)

---

## 질환 개요 (Disease Overview)

기관지 천식은 전 세계 약 3억 명이 앓는 만성 기도 질환으로, 가역적 기도 폐쇄, 기도 과민성, 만성 기도 염증이 특징입니다. 다수의 중증 천식은 상피 알라민(TSLP)과 Th2/ILC2 세포가 IL-4·IL-5·IL-13을 통해 호산구·IgE·점액을 증가시키는 type 2 염증이 주도합니다. 고용량 흡입 코르티코스테로이드(ICS)+LABA로도 조절되지 않는 중증 천식에는 항IL-5(메폴리주맙), 항IL-5Rα(벤라리주맙), 항IL-4Rα(두필루맙), 항TSLP(테제펠루맙), 항IgE(오말리주맙) 생물학제제를 추가합니다.

Asthma affects about 300 million people. In most severe cases, airway inflammation is type-2-driven: epithelial alarmins such as TSLP activate Th2/ILC2 cells, whose IL-4, IL-5 and IL-13 raise eosinophils, IgE and mucus. Patients uncontrolled on high-dose ICS/LABA receive add-on biologics against IL-5, IL-5Rα, IL-4Rα, TSLP or IgE.

---

## Model structure · 모델 구조 (v2.0)

Time unit **day**; 27 ODE states (16 PK + 11 disease). Every parameter in `ba_mrgsolve_model.R` is tagged `[LIT]`, `[FIT Cn]` or `[ASSUMED]`.

| Block | States | Source |
|-------|--------|--------|
| Mepolizumab, benralizumab, tezepelumab (SC depot + 2-cmt) | 9 | Smith 2011, Wang 2017, Zheng 2024, labels |
| Dupilumab (2-cmt, linear + Michaelis-Menten CL) | 3 | Kovalenko 2016, label troughs |
| Omalizumab depot + total drug + total IgE (rapid binding, QSS) | 3 | Hayashi 2007, label |
| Inhaled corticosteroid exposure (K-PD, FP-equivalent) | 1 | Masoli 2004, Kharitonov 2002 |
| TSLP, Th2/ILC2 activity | 2 | Gauvreau 2014, Lambrecht 2015 |
| Eosinophils: marrow output → blood → airway | 3 | Farahi 2012, Menzies-Gow 2003, Flood-Page 2003 |
| FeNO, IgE switching, mast-cell FcεRI, mucus plugging, FEV1 | 5 | Dweik 2011, Prussin 2003, Dunican 2018 |
| Expected exacerbations (cumulative hazard) | 1 | fitted to MENSA, QUEST, NAVIGATOR, INNOVATE |

**Exacerbation hazard.** `HR = A · [fT2 · (1 − mE·RE(airway eos)) (1 − mI·ΔIL-13) (1 − mM·ΔFcεRI) + (1 − fT2)]`, with the alarmin factor `A = 1 − mA·(1 − free TSLP)` and `fT2 = EOS0²/(EOS0² + 150²)`, the patient's type-2 share of risk.
- Anti-IL-5 drugs act through airway eosinophils.
- Dupilumab acts through blocked eosinophil recruitment (blood eosinophils rise transiently) and falling IgE.
- Tezepelumab acts upstream on all mediators and on the alarmin factor, so it also helps in low-eosinophil patients.
- Omalizumab acts through free IgE → FcεRI.

**Virtual trials.** Each trial has its own population (eosinophil distribution, inclusion threshold, IgE range, background ICS dose). The rate ratio is the paired expected-count ratio vs placebo on the same patients.

## Scenarios · 치료 시나리오 (14 regimens, `ba_regimens`)

Placebo (ICS/LABA background) · mepolizumab 100 mg SC q4w (MENSA) and 75/250/750 mg IV (DREAM) · benralizumab 30 mg q4w×3 → q8w and q4w (SIROCCO, CALIMA) · dupilumab 400/200 mg and 600/300 mg q2w (QUEST) · tezepelumab 210 and 70 mg q4w (NAVIGATOR, PATHWAY) · omalizumab by the label dosing table (INNOVATE, EXTRA) · ICS step-down to 250 µg/d and ICS withdrawal (exploratory).

## Validation summary · 검증 요약

Validated 2026-12-13 by Claude Code (`claude-opus-5-5`): **56/61 checks pass** (structural 7/7, PK 7/8, fitted 7/7, held-out 31/35, falsifier 4/4). 7 parameters were fitted on a training population; all checks use an independent one.

- **Held-out passes:**
  - DREAM 75 mg IV RR 0.53 vs 0.52, and a flat 75–750 mg dose-response;
  - eosinophil-stratified effects: QUEST eos ≥ 300 RR 0.35 vs 0.33; NAVIGATOR eos < 300 0.54 vs 0.59 and ≥ 300 0.30 vs 0.30; mepolizumab eos ≥ 500 0.34 vs ~0.30;
  - all five FEV1 gains vs placebo;
  - 13/13 biomarker checks, including dupilumab's transient eosinophil rise, partial vs complete airway eosinophil depletion by mepolizumab vs benralizumab, and unchanged FeNO with anti-IL-5.
- **Misses:**
  - benralizumab is over-predicted (RR 0.32 vs 0.49–0.72 in SIROCCO/CALIMA);
  - omalizumab free-IgE suppression is 93.6 % vs > 96 %.
- **Finding:** the direct IL-13 weight on exacerbations fitted to 0. Dupilumab's QUEST effect is fully explained by eosinophil recruitment and IgE.

## Files · 파일

| File | Content |
|------|---------|
| [ba_mrgsolve_model.R](ba_mrgsolve_model.R) | mrgsolve model v2.0, regimens, virtual populations, `ba_trial()` |
| [ba_fit.R](ba_fit.R) / [ba_fit_output.txt](ba_fit_output.txt) | fitting of the 7 `[FIT]` parameters |
| [ba_validation.R](ba_validation.R) / [ba_validation_output.txt](ba_validation_output.txt) / [ba_calibration.csv](ba_calibration.csv) | 61 checks |
| [ba_validation_report.md](ba_validation_report.md) | validation report (v1 defects, v2 design, results, misses) |
| [ba_shiny_app.R](ba_shiny_app.R) | Shiny dashboard, 8 tabs (sources the model) |
| [ba_qsp_model.dot](ba_qsp_model.dot) / [.svg](ba_qsp_model.svg) / [.png](ba_qsp_model.png) | mechanistic map (211 nodes, 17 clusters) |
| [ba_references.md](ba_references.md) | 58 PubMed-verified references |

## Usage · 실행

```r
setwd("bronchial-asthma")
source("ba_mrgsolve_model.R")
out <- ba_run("DUPI300", days = 364)                     # typical patient
tr  <- ba_trial("TEZE210", ba_pop(300, "NAVIGATOR"), 364)   # virtual trial
tr$RR; tr$dFEV1_mL
shiny::runApp("ba_shiny_app.R")
```

---
*Educational/research model; not for clinical decisions. 교육·연구용 모델이며 임상 의사결정에 사용할 수 없습니다.*
