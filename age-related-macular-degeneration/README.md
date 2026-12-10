# 노인성 황반변성 (Age-related Macular Degeneration, AMD) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 안과
> **2026-12-10 검증 완료 (v2)** — [검증 보고서](amd_validation_report.md) · 보정 결과 [amd_calibration.csv](amd_calibration.csv) (67개 목표 중 61개 범위 내)

[![AMD QSP Model](amd_qsp_model.png)](amd_qsp_model.svg)

## 개요 (Overview)

노인성 황반변성은 고소득 국가에서 50세 이상 중심시력 상실의 주요 원인입니다 (Wong 2014: 2020년 전 세계 약 1억 9600만 명).

- **초기·중기 AMD**: 드루젠, 색소 이상. 보체(CFH Y402H 등)·산화 스트레스가 진행을 이끕니다. AREDS 항산화제 + 아연은 5년 진행 위험을 줄입니다 (OR 0.72; 범주 2 제외 시 0.66).
- **신생혈관성(습성) AMD**: VEGF-A가 맥락막 신생혈관의 누출을 일으켜 망막하·망막내 액체가 생기고, 치료하지 않으면 1년에 약 10글자, 2년에 약 15글자를 잃습니다 (MARINA 위약군).
- **지도모양 위축(GA)**: RPE·광수용체 소실. 보체 C3 억제제(pegcetacoplan)와 C5 억제제(avacincaptad pegol)가 성장을 12–27 % 늦춥니다.

## 모델 구조 (v2, 19개 ODE, 시간 단위 day)

| 블록 | 상태변수 | 핵심 |
|------|----------|------|
| 유리체 약동학 (2) | VIT, CENT | 유리체 반감기: ranibizumab 7.19 d, bevacizumab 9.82 d, aflibercept 11 d, faricimab 7.5 d, brolucizumab 5.0 d(가정). aflibercept 8 mg은 2 mg의 4배 몰 용량 |
| VEGF·Ang-2 (2) | VEGF, ANG2 | 약물 과량 준평형 결합. 복합체는 약물과 함께 제거되어 총 VEGF가 쌓임. KD는 방수 VEGF 억제 기간(ranibizumab 37.8 d, aflibercept 71 d)과 faricimab VEGF·Ang-2 억제 자료로 보정 |
| 삼출·병변 (3) | ACT, FLUID, CNV | 병변 활성은 천천히 재활성화되고 빠르게 꺼짐. 액체 = VEGF 의존 부분 + Ang-2 의존 불응 부분(FR) |
| 손상·시력 (4) | PR, FIB, MA, VA | 활동성 삼출 → 외망막 손상(비가역), 섬유화(흉터), 항-VEGF 관련 황반 위축, 시력 = 가역(액체) + 비가역 성분 |
| 보체·GA (5) | CINH, C3A, C5A, ZSTR, SQGA | C3/C5 억제 → 느린 RPE 경계 스트레스 → 제곱근 면적 성장. 성장의 30 %가 보체 의존 |
| 중기 AMD (2) | DRUS, HADV | 드루젠 부하 → 후기 AMD 위험. AREDS는 산화 구동을 낮춤 |
| 진단 (1) | AUCV | 누적 유리 VEGF 노출 |

**용법 엔진**: 4주 방문마다 모델 안($TABLE + evtools)에서 OCT·시력 측정 잡음을 넣어 투여 여부를 결정합니다.
고정 간격, CATT PRN, HAWK(q12w → 활성 시 q8w), TENAYA(20·24주 평가로 q8–q16w 배정), PULSAR(q12/q16w, DRM 시 단축), 일반 treat-and-extend를 지원합니다.

## 보정 결과 요약

| 영역 | 목표 | 모델 | 관찰 |
|------|------|------|------|
| PD | ranibizumab / aflibercept VEGF 억제 기간 | 38 / 71 일 | 37.8 / 71 일 (Muether 2012, Fauser 2014) |
| MARINA | 위약 12 / 24개월 시력 변화 | −10.3 / −16.5 | −10.4 / −14.9 |
| MARINA | ranibizumab 매월 12 / 24개월 | +7.5 / +6.3 | +7.2 / +6.6 |
| CATT | 매월 / PRN 1년 (ranibizumab) | +7.8 / +6.1 | +8.5 / +6.8 |
| CATT | 2년 흉터 / 지도모양 위축 | 43 % / 19 % | 45.3 % / 18.3 % |
| HAWK | brolucizumab q12w 유지 | 50 % | 56 % |
| TENAYA/LUCERNE | faricimab q16w / q12w / q8w | 42 / 36 / 22 % | 45 / 34 / 21 % |
| OAKS/DERBY | pegcetacoplan 매월 24개월 성장 감소 | 22.7 % | 22 / 19 % |
| GATHER2 | avacincaptad pegol 12개월 | 14.4 % | 14 % |
| AREDS | 5년 진행 / OR | 27 % / 0.71 | ~28 % / 0.66 |

**범위를 벗어난 목표 6개**는 [검증 보고서 §5](amd_validation_report.md)에 정리했습니다. PIER(분기 투여 시 시력 저하 과소 예측), PULSAR 간격 유지율(과대 예측), MARINA ≥15글자 개선 비율(과소), brolucizumab/aflibercept 억제 기간 비(원숭이 자료와 불일치)입니다.

## 파일

| 파일 | 내용 |
|------|------|
| [amd_mrgsolve_model.R](amd_mrgsolve_model.R) | 19-ODE 모델, 가상 환자군, 임상시험 엔진, 보정 함수. `Rscript amd_mrgsolve_model.R` (~10초) → 시나리오 요약 + `amd_calibration.csv` |
| [amd_shiny_app.R](amd_shiny_app.R) | 9개 탭: 환자 프로파일 · PK · PD 지표 · 임상 엔드포인트 · 시나리오 비교 · 가상 임상시험 · GA/AREDS · 바이오마커 · 보정표. 모델 파일을 그대로 source |
| [amd_qsp_model.dot](amd_qsp_model.dot) / [svg](amd_qsp_model.svg) / [png](amd_qsp_model.png) | 기계론적 지도 (184 노드, 12 클러스터, 억제는 T자 화살표) |
| [amd_references.md](amd_references.md) | 66개 참고문헌, 전부 PubMed로 확인. 파라미터별 근거 표시 |
| [amd_validation_report.md](amd_validation_report.md) | 검증 보고서 |

```r
source("age-related-macular-degeneration/amd_mrgsolve_model.R")
o <- amd_run_scenario("far_te", weeks = 60)          # 전형적 환자, faricimab TENAYA 용법
res <- amd_calibrate(300)                             # 67개 보정 목표
shiny::runApp("age-related-macular-degeneration/amd_shiny_app.R")
```

## 한계

- 단일 유리체 구획 모델이며 망막·맥락막 분포와 FcRn 재순환은 포함하지 않습니다.
- 유리 VEGF 기준값은 상대 단위입니다. 방수 VEGF 정량 하한(4/90 pg/mL)을 억제 기준으로 사용했습니다.
- brolucizumab의 안내염·망막혈관염, 섬유화 아형, 망막하 과반사 물질(SHRM)은 모델에 없습니다.
- 교육·연구용 모델이며 임상 결정에 사용할 수 없습니다.
