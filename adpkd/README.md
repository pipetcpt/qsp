# 상염색체 우성 다낭신 (Autosomal Dominant PKD, ADPKD) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 자동 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 신장·비뇨

[![ADPKD QSP Model](adpkd_qsp_model.png)](adpkd_qsp_model.svg)

## 개요 (Overview)

상염색체 우성 다낭신(ADPKD)은 PKD1(폴리시스틴-1) 또는 PKD2(폴리시스틴-2) 유전자 변이에 의해 발생하는 가장 흔한 단일유전자 신장질환으로, 출생 1,000명당 약 1명의 빈도를 보인다. 폴리시스틴 기능 소실은 세포내 Ca²⁺ 저하와 cAMP 상승을 유발하며, 이는 낭종 상피세포의 증식과 체액 분비를 촉진하여 낭종이 수십~수천 개로 증식·확장된다. 총 신장 용적(TKV)은 질환 진행의 핵심 대리지표로, 연간 약 5–6% 증가하며 TKV > 750 mL(신장 길이 > 16.5 cm)가 급속 진행자 기준이다. 무치료 시 ESRD로의 진행 중앙값은 PKD1 변이에서 58세, PKD2 변이에서 79세이다. 톨밥탄(V2 수용체 길항제)이 cAMP 경로를 억제하여 TKV 증가(TEMPO 3:4: 연 2.8 % vs 5.5 %)와 eGFR 저하(REPRISE: 연 −2.34 vs −3.61 mL/min/1.73 m²)를 늦추는 최초의 승인 약물이다.

## 검증 상태 (Validation status)

**v2 · 2026-12-10 검증 완료** — Claude Code (`claude-opus-5-5`). v1은 컴파일은 되었으나 무치료 상태가 정상상태가 아니었고(혈압 130 → 155 mmHg, mTOR 1.2 → 1.45), 톨밥탄 45 mg Cmax가 1,179 ng/mL(관찰값의 약 4배), 에베롤리무스 trough 1.05 ng/mL(목표 3–8), 옥트레오타이드 시나리오는 시뮬레이션되지 않았고, 참고문헌 53편 중 13편만 PMID가 맞았습니다. v2는 54개 목표 중 53개를 범위 내로 재현합니다. 자세한 내용: [adpkd_validation_report.md](adpkd_validation_report.md) · 목표 표: [adpkd_calibration.csv](adpkd_calibration.csv)

## 핵심 병태생리 경로 (Key Pathways)

| 경로 | 핵심 분자/기전 | 모델 v2에서의 표현 |
|------|----------------|-------------------|
| 폴리시스틴 소실 → Ca²⁺↓ | Ca²⁺에 의한 AC6 억제 소실, PDE1 활성 저하 | cAMP 상승은 환자별 무치료 낭종 성장률(GR)에 포함 |
| AVP/V2R → cAMP | V2R–Gs–AC → cAMP → PKA → CFTR 분비·B-Raf/ERK 증식 | `CAMP` (75 %가 V2R 의존), `AVP` |
| mTORC1 | PC1 꼬리–tuberin 소실, cAMP/ERK 경유 활성화 | `MTOR` (30 %가 cAMP 의존) |
| SSTR2/Gi | 소마토스타틴 유사체 → AC 억제 (신장·담관세포) | `CEN_S` → `CAMP`, `LCYST` |
| 낭종 성장 | 성장 신호 G = 0.05 + 0.60·cAMP + 0.35·mTOR, 혈압 보정 | `CYST` (지수 성장) |
| 신원 소실 | 낭종 성장 활동 × TKV², 염증(MCP-1), 혈압 | `INJ` → `NEPH` |
| RAAS·혈압 | 낭종 허혈 → 레닌 → Ang II → SBP | `ANG2`, `SBP` |
| 가역적 혈역학 | 톨밥탄·ACE 억제·혈압 강하에 의한 GFR 변화 | `HEMO` (중단 시 회복) |

## 주요 약물 (Drugs in the model)

- **톨밥탄** 45/15 · 60/30 · 90/30 mg 분할투여: 포화성 흡수 2구획 PK (Cmax 15–120 mg 재현), V2R 점유, 아쿠아레시스(24시간 소변 ~5 L/일), 코펩틴 상승, 가역적 GFR −8 %
- **에베롤리무스** 2.5 mg bid: trough ~8 ng/mL, 1년 TKV 증가 억제, eGFR 이득 없음 (Walz 2010 재현)
- **소마토스타틴 유사체** (란레오타이드 120 mg, 옥트레오타이드 LAR 40 mg, 28일 간격): TKV 성장 약 −25 % (DIPAK 1), 간 부피 감소 (LOCKCYST)
- **리시노프릴** + 저혈압 목표 (HALT-PKD A), **수분 섭취 증가** (PREVENT-ADPKD)

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [adpkd_qsp_model.dot](adpkd_qsp_model.dot) | Graphviz 기계론적 지도 소스 (202 노드 / 11 클러스터 / 252 엣지; 평평한 화살촉 = 억제) |
| [adpkd_qsp_model.svg](adpkd_qsp_model.svg) | SVG 벡터 이미지 |
| [adpkd_qsp_model.png](adpkd_qsp_model.png) | PNG 이미지 (150 dpi) |
| [adpkd_mrgsolve_model.R](adpkd_mrgsolve_model.R) | mrgsolve ODE 모델 v2 (21 ODE 상태, 시간 단위; 5 환자 원형, 11 시나리오, 10 가상 임상시험 집단, `adpkd_validate()`) |
| [adpkd_calibration.csv](adpkd_calibration.csv) | 검증 목표 54개 (53개 범위 내) |
| [adpkd_shiny_app.R](adpkd_shiny_app.R) | Shiny 대시보드 (9개 탭, 모델 파일을 source) |
| [adpkd_references.md](adpkd_references.md) | 참고문헌 48편 (모든 PMID PubMed 검증) |
| [adpkd_validation_report.md](adpkd_validation_report.md) | 검증 보고서 |

## Shiny 대시보드 (Dashboard)

1 환자 프로파일 · 2 PK · 3 PD 주요지표 · 4 임상 엔드포인트 (TKV, eGFR, 약물 중단 후 eGFR) · 5 시나리오 비교 · 6 바이오마커·안전성 (뇨삼투압·소변량·코펩틴·손상 지표·혈압·간 부피) · 7 장기 예측 (ESKD 도달 나이) · 8 가상 임상시험 · 9 검증 표

## 실행 방법 (Usage)

```bash
cd adpkd
Rscript adpkd_mrgsolve_model.R          # 검증 실행 (~4분) → adpkd_calibration.csv + 시나리오 요약
Rscript -e 'shiny::runApp("adpkd_shiny_app.R")'
dot -Tsvg adpkd_qsp_model.dot -o adpkd_qsp_model.svg
dot -Tpng -Gdpi=150 adpkd_qsp_model.dot -o adpkd_qsp_model.png
```

```r
source("adpkd_mrgsolve_model.R")
mod <- adpkd_load()
o <- adpkd_run(mod, ADPKD_PATIENTS$tempo$par, list(tlv = c(90, 30)), years = 3)
tail(o[, c("year", "TKVt", "EGFR", "EGFR_S", "UOSM24")])
```

필요 패키지: mrgsolve, shiny, ggplot2.

## 참고문헌 (References)

[adpkd_references.md](adpkd_references.md) — 48편, 10개 섹션.

---
*본 모델은 교육·연구 목적의 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
