# 말단비대증 (Acromegaly, ACRO) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 자동 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 내분비·대사

[![ACRO QSP Model](acro_qsp_model.png)](acro_qsp_model.svg)

## 개요 (Overview)

말단비대증은 성장호르몬(GH)을 과다 분비하는 뇌하수체 선종(GH-종분비 선종)에 의해 발생하며, 인구 100만 명당 약 60명의 유병률을 보이는 희귀 내분비 질환이다. GH 과잉 분비는 간에서 IGF-1 생성을 지속적으로 촉진하여 말단 연조직·골·내장 과성장, 심혈관 합병증, 당대사 이상, 관절병증 등을 유발한다. 진단 지연이 평균 8–10년으로 길고, 치료받지 않으면 표준화 사망비가 2–3배 증가한다. 수술적 절제가 1차 치료이며, 잔존 종양에는 소마토스타틴 유사체(SSA)·페그비소만트·도파민 작용제가 약물 표적이다.

## 핵심 병태생리 경로 (Key Pathways)

| 경로 | 핵심 분자/기전 | 임상 결과 |
|------|----------------|-----------|
| GH 과잉 분비 | 뇌하수체 선종 자율 GH 분비, GHRH 과자극 | GH 기저치 및 포도당부하 최저치 상승 |
| IGF-1 축 | JAK2-STAT5b 활성화 → 간 IGF-1 합성 증가 | 연조직·장기 비대, 뼈 과성장 |
| SSTR 신호 | SSTR2/5에 SSA 결합 → cAMP 억제, GH 분비 감소 | 혈중 GH/IGF-1 정상화 |
| GHR 차단 | 페그비소만트(GHR 길항제) → IGF-1 생성 차단 | GH 상승에도 IGF-1 정상화 |
| 심혈관 리모델링 | IGF-1 수용체 → 좌심실 비대, 부정맥 | 심부전, 심혈관 사망 위험 |
| 대사 이상 | GH의 인슐린 길항 효과 | 당뇨, 고혈압, 고지혈증 |
| 종양 성장 | MAPK/PI3K/AKT → 세포 증식 | 종양 크기·침습성 결정 |

## 주요 약물 표적 (Drug Targets)

- **소마토스타틴 유사체 (Octreotide LAR, Lanreotide)**: SSTR2/5 작용 → GH·IGF-1 감소, 종양 크기 소폭 축소
- **페그비소만트 (Pegvisomant)**: GHR 길항제 → IGF-1 정상화율 약 90%; GH 상승에 의한 종양 크기 모니터링 필요
- **도파민 작용제 (Cabergoline)**: D2 수용체 작용, 단독 효과 제한적이나 SSA와 병용 시 IGF-1 추가 억제
- **수술 (경접형동 수술)**: 미세선종 치유율 약 80%; 거대선종 완치율 낮음
- **방사선 치료**: 서서히 GH 저하; 뇌하수체 기능 저하증 위험

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [acro_qsp_model.dot](acro_qsp_model.dot) | Graphviz 기계론적 지도 소스 (156 노드 / 11 클러스터, ODE 상태 클러스터 포함) |
| [acro_qsp_model.svg](acro_qsp_model.svg) | SVG 벡터 이미지 |
| [acro_qsp_model.png](acro_qsp_model.png) | PNG 이미지 (150 dpi) |
| [acro_mrgsolve_model.R](acro_mrgsolve_model.R) | mrgsolve ODE 모델 v2 (24 구획, 시간 단위, 14 시나리오, 가상환자 집단 보정) |
| [acro_calibration.csv](acro_calibration.csv) | 임상시험 대비 보정 결과 (모델 파일 실행 시 생성) |
| [acro_shiny_app.R](acro_shiny_app.R) | Shiny 대시보드 (9 탭, 모델 파일을 source) |
| [acro_references.md](acro_references.md) | 참고문헌 56편 (모든 PMID 검증) |
| [acro_validation_report.md](acro_validation_report.md) | 2026-12-09 검증 보고서 |

## mrgsolve 모델 v2 (ODE Model)

- **구획 (24)**: 옥트레오티드 LAR·란레오티드 AG·파시레오티드 LAR·페그비소만트·카베르골린 PK(12) + 선종 세포/방사선 손상 세포/세포 크기, GH, 간 GHR-STAT5 신호, IGF-1, IGFBP-3, 인슐린 감수성, 공복혈당, HbA1c, 좌심실 질량지수, 누적 IGF-1 과잉(12)
- **핵심 기전**: SSTR2/SSTR5 경쟁적 점유 × 종양별 최대 반응(S2, S5; 조밀/희소 과립형 표현형), D2, IGF-1 → 선종 되먹임, 페그비소만트-GH 경쟁, 문맥 인슐린 → 간 GH 감수성(파시레오티드의 IGF-1 우위 설명)
- **보정**: C2305(Colao 2014), PAOLA, PRIMARYS, Trainer 2000, van der Lely 2001, Sandret 2011, Starnoni 2016(수술), Jenkins 2006(방사선), Henry 2013 — 결과와 미달 항목은 [검증 보고서](acro_validation_report.md) 참조
- 모든 개인은 `$MAIN`에서 계산한 자신의 무치료 정상상태에서 시작

## Shiny 대시보드 (Dashboard)

환자 프로파일 · PK · PD(GH/IGF-1) · 임상 엔드포인트 · 시나리오 비교 · 바이오마커/안전성 · 가상환자 집단 · 임상시험 검증 · 설명의 9개 탭.

## 실행 방법 (Usage)

```bash
Rscript acro_mrgsolve_model.R            # 시나리오 + 임상시험 보정표 (약 1분)
R -e 'shiny::runApp("acro_shiny_app.R")'
dot -Tsvg acro_qsp_model.dot -o acro_qsp_model.svg
dot -Tpng -Gdpi=150 acro_qsp_model.dot -o acro_qsp_model.png
```

## 참고문헌 (References)

자세한 인용은 [acro_references.md](acro_references.md) 참조 (56편, 2026-12-09 PubMed 검증).

---
*본 모델은 교육·연구 목적의 정성적·반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
