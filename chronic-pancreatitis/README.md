# 만성 췌장염 (Chronic Pancreatitis, CP) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 자동 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 소화기·간담도

[![CP QSP Model](cp_qsp_model.png)](cp_qsp_model.svg)

## 개요 (Overview)

만성 췌장염은 반복적인 염증 손상에 의해 췌장 실질이 비가역적으로 섬유화되는 진행성 질환으로, 서구권에서는 알코올, 아시아에서는 특발성이 주요 원인이다. 전 세계 유병률은 인구 10만 명당 약 50명으로 추정되며, 통증·외분비 부전(지방변증)·내분비 부전(당뇨병)이 3대 임상 결과이다. 췌성상세포(PSC) 활성화가 섬유화의 핵심 구동 인자이며, 효소 보충요법(PERT)으로 소화 불량을 교정하고 통증 관리에는 opioid·gabapentin을 사용한다.

## 핵심 병태생리 경로 (Key Pathways)

| 경로 | 핵심 분자/기전 | 임상 결과 |
|------|----------------|-----------|
| 세포 내 트립신 조기 활성화 | 리소좀 불안정 → 자가 소화 | 반복 급성 악화 |
| 췌성상세포(PSC) 활성화 | TGF-β, IL-6 → PSC 활성 → 콜라겐 과잉 | 췌장 실질 섬유화 |
| 신경 감작 | TNF-α, IL-6 → 말초/중추 신경 과민 | 만성 내장 통증 |
| 외분비 부전 | 선세포 소실, 주췌관 협착 | 지방변증, 영양 불량 |
| 내분비 부전 | 베타세포 섬유화 침윤 | 췌장인성 당뇨병(T3cDM) |
| 산화 스트레스 | ROS 축적 → 선세포 손상 | 세포사, 염증 지속 |
| 췌관 고압·결석 | 점액 마개·췌석 → 담관 폐쇄 | 통증 악화, 감염 위험 |

## 주요 치료 (Treatments in the v2 model)

- **금주·금연**: 손상 구동력 제거 → 외분비 기능 안정화·통증 감소 (Gullo 1988, Strum 1995)
- **췌장 효소 보충(PERT) + PPI**: 내강 리파아제 보충 → 지방 흡수율(CFA) 개선; 분변 엘라스타제·통증에는 영향 없음
- **Pregabalin**: 중추 감작 이득(gain) 억제 (Olesen 2011)
- **Tramadol (+ M1 대사체)**: μ-수용체 진통, 내성 발생
- **항산화제**: 항산화 결핍 환자에서만 의미 있는 효과 (Bhardwaj 2009 vs ANTICIPATE 2012)
- **내시경(ESWL + 스텐트) / 외과적 배액(LPJ)**: 췌관 감압; 내시경은 개통성 소실(t½ ≈ 55일), 수술은 지속적 (Cahen 2007, ESCAPE 2020)
- **원위부 췌장절제**: 섬 세포가 풍부한 꼬리 제거 → 당뇨 위험 증가 (Malka 2000)
- **기저 인슐린**: 제3c형 당뇨 혈당 조절
- 항섬유화제(pirfenidone·losartan)는 **전임상 근거만 있는 가상 시나리오**로만 포함

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [cp_qsp_model.dot](cp_qsp_model.dot) | Graphviz 기계론적 지도 (194 노드 / 13 클러스터) |
| [cp_qsp_model.svg](cp_qsp_model.svg) / [cp_qsp_model.png](cp_qsp_model.png) | 렌더링 (PNG 150 dpi) |
| [cp_mrgsolve_model.R](cp_mrgsolve_model.R) | mrgsolve ODE 모델 v2 (27 구획, 일 단위, 11개 시나리오) |
| [cp_vp.R](cp_vp.R) | 가상 환자군 및 임상시험 재현 (5개 파라미터 보정) |
| [cp_validate.R](cp_validate.R) · [cp_validation_results.csv](cp_validation_results.csv) | 검증 스크립트 (37개 검사, 31 통과) |
| [cp_validation_report.md](cp_validation_report.md) | 2026-12-15 검증 보고서 |
| [cp_shiny_app.R](cp_shiny_app.R) · [cp_shiny_test.R](cp_shiny_test.R) | Shiny 대시보드 (7탭) 및 testServer 테스트 |
| [cp_references.md](cp_references.md) | 참고문헌 68편 (PubMed 검증 68/68) |

## mrgsolve 모델 v2 (ODE Model)

- **구획 (27)**: tramadol 위장관·중심, M1, pregabalin 위장관·중심, 항산화 용량, 오피오이드 내성, 내시경·수술 개통성, 절제 펄스, 잔여 췌장, ROS, 선세포 손상, 사이토카인, TGF-β, 활성 PSC, 콜라겐, 선세포량, β세포량, 석회화, 췌관 폐쇄, 췌장 신경병증, 중추 감작, 공복혈당, HbA1c, 체중, 비타민 D
- **설계**: 건강한 췌장이 정확한 고정점; 포화성 콜라겐 분해로 섬유화가 비가역적; 췌관압 = 폐쇄 × 분비이므로 말기에 통증이 "소진(burn-out)"
- **보정 (각 1개 임상 기준점)**: PERT 효율 ← Whitcomb 2010, pregabalin ← Olesen 2011, 위약 ← Olesen 2011, 내시경 개통성 소실 ← Cahen 2007, β세포 소실 ← Malka 2000
- **검증 결과**: 31/37 통과 (구조 9/9, PK 3/3, 임상 7/8, 보정 5/5, 독립 임상시험 7/12). 미달: Thorat 2012 PERT 효과 과대, ESCAPE 통증 완화율 과대, Bhardwaj "무통" 종점, 원위부 절제 후 당뇨 과대, Ammann 통증 소진 비율 — 자세한 내용은 [검증 보고서](cp_validation_report.md)

## Shiny 대시보드 (Dashboard)

7개 탭: (1) 환자 프로파일 — 원인·이환 기간·감수성·치료 선택, 25년 자연경과; (2) PK — tramadol/M1/pregabalin; (3) PD — 손상·사이토카인·PSC·콜라겐·선세포·석회화·신경병증·중추감작; (4) 임상 엔드포인트 — NRS·CFA·변 지방·혈당·HbA1c·체중; (5) 시나리오 비교 — 11개 전략; (6) 바이오마커 — FE-1·혈청 리파아제·TNF-α·IL-6·비타민 D; (7) 검증 결과 표

## 실행 방법 (Usage)

```r
source("cp_mrgsolve_model.R")
st  <- presenting_state(mod, years = 10)                 # 10년 이환 환자
out <- run_scn(param(mod, PERTU = 50000, PPI = 1), init_state = st)
options(cp.autorun = TRUE); source("cp_mrgsolve_model.R") # 11개 시나리오 요약
shiny::runApp("cp_shiny_app.R")
```
```bash
Rscript cp_validate.R
dot -Tsvg cp_qsp_model.dot -o cp_qsp_model.svg && dot -Tpng -Gdpi=150 cp_qsp_model.dot -o cp_qsp_model.png
```

## 참고문헌 (References)

자세한 인용은 [cp_references.md](cp_references.md) 참조 (68편, 2026-12-15 PubMed 검증).

---
*본 모델은 교육·연구 목적의 정성적·반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
