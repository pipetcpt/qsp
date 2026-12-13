# Bronchiectasis QSP Model · 기관지 확장증 정량적 시스템 약리학 모델

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 호흡기

**v2.0 — rebuilt and validated 2026-12-13** (see [`bex_validation_report.md`](bex_validation_report.md)).
v1 is superseded: its ODE code never compiled, and once patched its untreated patient was not at steady state (bacterial load ×50, airway damage −170, FEV1 3,600 % predicted), and its exacerbation state never switched on. See the report, §1.

[![BEX QSP Model](bex_qsp_model.png)](bex_qsp_model.svg)

## 개요 (Overview)
기관지 확장증은 Cole의 악순환(vicious cycle) — 감염 → 호중구성 염증 → 단백분해효소(호중구 엘라스타제, NE) → 섬모·기도 손상과 점액 정체 → 재감염 — 에 의해 기관지가 비가역적으로 확장되는 만성 기도 질환입니다. 녹농균(*P. aeruginosa*) 만성 감염, 높은 객담 NE, 잦은 급성 악화가 FEV1 감소와 사망을 예측합니다. 장기 마크로라이드, 흡입 항생제, 그리고 2025년 승인된 DPP-1 억제제 brensocatib이 악화를 줄이는 근거가 있는 치료입니다. 도르나제 알파(rhDNase)는 비낭포성 섬유증 기관지 확장증에서 오히려 악화를 늘렸습니다.

## 모델 구조 (v2.0, 25 ODE states, time in days)
| Block | States | Key sources |
|-------|--------|-------------|
| Azithromycin PK (oral, 2-cmt) | AZG, AZC, AZP | Foulds 1990 |
| Brensocatib PK (oral, 2-cmt) | BRG, BRC, BRP | Chalmers 2022 popPK |
| Inhaled antibiotic (sputum) + systemic tobramycin | ABL, TOBC | Geller 2002 |
| Oral ciprofloxacin | CPG, CPC | Begg 2000 |
| Dornase alfa, osmotic agent, exacerbation trigger | DNL, OSM, XT | Shah 1996 (assumed K-PD) |
| Bacteria: planktonic ⇄ biofilm | BP, BB | logistic growth, MCC + neutrophil clearance |
| Inflammation | IL8, NEU, NE | NE = neutrophils × NSP content |
| DPP-1 maturation lag | T1, T2, T3 | Palmér 2018 (IC50 394 nM, MTT 14.5 d) |
| Airway | CIL (cilia), MUC (mucus) | NE injury, mucin drive, MCC |
| Outcomes | DMG (FEV1 loss), CUMH (expected exacerbations) | Martínez-García 2007; trial placebo arms |

Exacerbation hazard: `HR = 0.2 + 0.8 · B^GB · NE^GN · MUC^GM`, fitted to the load–risk gradient (Chalmers 2012), ASPEN 10 mg and EMBRACE. Most of the treatment benefit passes through mucus burden.

## 치료 시나리오 (16 regimens)
위약 · 아지스로마이신 250 mg 매일(BAT) / 500 mg 주 3회(EMBRACE) / 250 mg 주 3회 · brensocatib 10 / 25 mg · 흡입 토브라마이신 28일 on/off · 흡입 콜리스티메테이트(PROMIS-I) · 흡입 시프로플록사신 DPI 14 / 28일 on/off(RESPIRE) · 도르나제 알파 · 만니톨 · AZM+토브라마이신 · AZM+brensocatib · 급성 악화 ± 경구 시프로플록사신 750 mg bid 14일.

## 검증 결과 (Validation, 53/56 checks)
- Structural 7/7, PK 10/10, fitted 4/4, held-out 28/31, falsifier 4/4 (`bex_calibration.csv`).
- Held-out passes include BAT, the macrolide IPD *P. aeruginosa* subgroup, ASPEN 25 mg and the exacerbation-free shares, ASPEN FEV1, WILLOW, PROMIS-I, the inhaled-antibiotic meta-analysis, mannitol, rhDNase harm in non-CF and benefit in CF-like sputum, and brensocatib NSP kinetics.
- Recorded misses: macrolide IPD overall RR 0.35 vs 0.49; RESPIRE 1 14-day on/off 0.92 vs 0.61; NE fall with antibiotics at exacerbation slightly short.

## 파일 (Files)
| File | Description |
|------|-------------|
| [bex_mrgsolve_model.R](bex_mrgsolve_model.R) | mrgsolve model v2.0 + regimens, virtual populations, trial helpers |
| [bex_fit.R](bex_fit.R) · [bex_fit.csv](bex_fit.csv) · [bex_fit_output.txt](bex_fit_output.txt) | 4-parameter fit on a training population |
| [bex_validation.R](bex_validation.R) · [bex_validation_output.txt](bex_validation_output.txt) · [bex_calibration.csv](bex_calibration.csv) | 56 checks on an independent population |
| [bex_shiny_app.R](bex_shiny_app.R) · [bex_shiny_test.R](bex_shiny_test.R) | 9-tab Shiny dashboard and its testServer check |
| [bex_qsp_model.dot](bex_qsp_model.dot) · [.svg](bex_qsp_model.svg) · [.png](bex_qsp_model.png) | Mechanistic map (183 nodes, 17 clusters) |
| [bex_references.md](bex_references.md) | 43 references, all PMIDs verified |
| [bex_validation_report.md](bex_validation_report.md) | Validation report |

## 실행 방법 (Usage)
```r
setwd("bronchiectasis")
source("bex_mrgsolve_model.R")             # compiles the model, reads bex_fit.csv
o <- bex_run("AZ250QD", bex_typical(), 364)  # one patient, one regimen
t <- bex_trial("BRN25", bex_pop(200, "ASPEN", 1), 364); t$RR
shiny::runApp("bex_shiny_app.R")
```

---
*본 모델은 교육·연구 목적의 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
