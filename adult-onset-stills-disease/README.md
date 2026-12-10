# 성인형 스틸병 (Adult-Onset Still's Disease, AOSD) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 자가면역·류마티스
> **2026-12-10 검증 완료 (v2)** — [검증 보고서](aosd_validation_report.md) · 보정 결과 [aosd_calibration.csv](aosd_calibration.csv) (52개 목표 중 46개 범위 내)

[![AOSD QSP Model](aosd_qsp_model.png)](aosd_qsp_model.svg)

## 개요 (Overview)

성인형 스틸병은 원인 불명의 전신 자가염증 질환입니다. 소아의 전신형 소아특발성관절염(sJIA)과 같은 질환 스펙트럼으로 봅니다 (De Matteis 2024). 주요 증상은 다음과 같습니다.

- 매일 치솟는 고열
- 연어색 일과성 발진, 관절염
- 호중구 증가, 간효소 상승, 고페리틴혈증

병태생리의 중심은 다음과 같습니다.

- 인플라마솜 활성화에 따른 IL-1β·IL-18 과잉 생산
- IL-1에 의한 IL-6 유도
- 유리 IL-18 → IFN-γ 축

이 IFN-γ 축이 증폭되면 대식세포 활성화 증후군(MAS)으로 진행합니다. MAS는 AOSD 환자의 약 10–15 %에서 발생합니다 (Gerfaud-Valentin 2014: 8/57, Ruscitti 2018: 17/119).

## 모델 구조 (v2, 31개 ODE, 시간 단위 h)

| 블록 | 상태변수 | 핵심 |
|------|----------|------|
| 약물 PK (13) | 프레드니솔론(+유전체 효과), 아나킨라, 카나키누맙, 토실리주맙, 토파시티닙, 에마팔루맙 | 체중 기반 상대성장 보정. 카나키누맙–IL-1β 결합(KD 1.07 nM)으로 총 IL-1β 축적. 토실리주맙은 선형 + 표적매개 소실 |
| 선천면역 핵심 | MAC, IL1, S1, IL18, BP(IL-18BP), IFNG, CX9(CXCL9) | IL-1 자가증폭(C1). IL-18은 IL-1 차단 후에도 높게 유지. IL-18BP가 유리 IL-18 결정 |
| MAS 스위치 | H | IFN-γ 신호에 의한 쌍안정 전환. 감염 트리거 → 자기유지 MAS. 2016 MAS 분류기준 출력 |
| IL-6 축 | IL6, S6 | 토실리주맙이 수용체 매개 청소를 막아 혈청 IL-6 상승 (Nishimoto 2008) |
| 검사실 | CRP, 페리틴, WBC, 혈소판, 섬유소원, AST | 건강 수준 대비 초과 활성(EXC)으로 구동. 무치료 상태는 정확한 고정점 |
| 임상 | 활막염, 발진 → 압통/종창 관절 수, 최고체온, Pouchot 전신점수 | 관절염은 IL-1·IL-6·대식세포 신호의 기하가중 |

### 시나리오 (9)

1. 무치료
2. 프레드니솔론 1 mg/kg 감량
3. 아나킨라 + 스테로이드
4. 카나키누맙 4 mg/kg q4w
5. 토실리주맙 8 mg/kg q2w
6. 토파시티닙 5 mg bid
7. MAS: 메틸프레드니솔론 펄스
8. MAS: 펄스 + 고용량 IV 아나킨라
9. MAS: 펄스 + 에마팔루맙

### 가상 임상시험

다음 임상시험을 시험별 가상집단으로 재현합니다. 각 가상집단은 포함기준과 배경 스테로이드 run-in을 반영합니다.

- CONSIDER (카나키누맙)
- Kaneko 2018 (토실리주맙)
- Ruperto 2012 · Quartier 2011 · Yokota 2008 (sJIA)
- Nordström 2012 (아나킨라)
- ter Haar 2019 (1차 아나킨라)
- De Benedetti 2023 (에마팔루맙, MAS)
- 스테로이드 의존성 (Gerfaud-Valentin 2014)

## 파일

| 파일 | 설명 |
|------|------|
| [aosd_mrgsolve_model.R](aosd_mrgsolve_model.R) | mrgsolve 모델 v2, 시나리오, 가상집단, `aosd_validate()` |
| [aosd_calibration.csv](aosd_calibration.csv) | 52개 보정·예측 목표와 모델값 |
| [aosd_shiny_app.R](aosd_shiny_app.R) | Shiny 대시보드 9개 탭: 환자 프로파일 · PK · PD 지표 · 임상 엔드포인트 · 시나리오 비교 · 바이오마커 · MAS · 가상 임상시험 · 검증 |
| [aosd_qsp_model.dot](aosd_qsp_model.dot) / [.svg](aosd_qsp_model.svg) / [.png](aosd_qsp_model.png) | 기계론적 지도 (177 노드, 14 클러스터, ODE 상태 클러스터 포함) |
| [aosd_references.md](aosd_references.md) | 참고문헌 60편 (모두 PubMed 검증) |
| [aosd_validation_report.md](aosd_validation_report.md) | 검증 보고서 |

## 실행 방법

```r
source("adult-onset-stills-disease/aosd_mrgsolve_model.R")
mod <- aosd_load()
out <- aosd_scenario(mod, "canakinumab", weeks = 12)
aosd_validate(mod)                      # 약 5분, aosd_calibration.csv 작성
shiny::runApp("adult-onset-stills-disease/aosd_shiny_app.R")
```

```bash
Rscript adult-onset-stills-disease/aosd_mrgsolve_model.R
dot -Tsvg aosd_qsp_model.dot -o aosd_qsp_model.svg && dot -Tpng -Gdpi=150 aosd_qsp_model.dot -o aosd_qsp_model.png
```

## 한계

- 다음 약물은 지도에만 있고 시뮬레이션하지 않습니다: 메토트렉세이트, 사이클로스포린, NSAID, 바리시티닙, 타데키니그 알파(IL-18BP).
- 빈혈, ESR, AA 아밀로이드증은 모델에 없습니다.
- MAS 발생률과 사망률은 예측하지 않습니다.
- 맞추지 못한 6개 목표는 검증 보고서 §5에 정리했습니다:
  - CONSIDER 위약군 ΔDAS28
  - Kaneko 2018 전신점수 변화 (양 군)
  - Nordström 2012 8주 관해율
  - ter Haar 2019 비활성 질환 도달 속도 (12주 도달률, 중앙 도달일)

---
*교육·연구 목적의 모델이며 임상 의사결정에 사용할 수 없습니다.*
