# 무증상 고요산혈증 (Asymptomatic Hyperuricemia, AHU)
## QSP Disease Model — 정량적 시스템 약리학 모델 (v2, 2026-12-12 검증·재구축)

> **Validation status: v2 PASS (40/50 checks).** v1 (2026-06) could not be loaded or compiled, and once patched serum urate collapsed to 0.03 mg/dL in every arm. v2 was rebuilt and validated on 2026-12-12 by Claude Code (`claude-opus-5-5`). See [ahy_validation_report.md](ahy_validation_report.md) and [ahy_calibration.csv](ahy_calibration.csv).

무증상 고요산혈증은 혈청 요산이 남성 ≥7.0 mg/dL(여성 ≥6.0)이지만 통풍 발작·토파이·요산 결석이 없는 상태입니다. 이 모델은 요산의 생성(잔틴산화효소, XO)과 배설(신장 GFR × FEUA, 장관 ABCG2)의 균형, 요산강하제의 PK/PD, MSU 결정 침착과 첫 통풍 발작, 그리고 신장·혈압·심혈관에 대한 **무작위시험이 허용하는 만큼만의** 인과 효과를 시뮬레이션합니다.

## 기계론적 지도 (Mechanistic Map)

[![AHY QSP Model](ahy_qsp_model.png)](ahy_qsp_model.svg)

125 nodes, 13 clusters. 실선 = 기전, T자 화살표 = 억제, 회색 점선 = RCT·멘델 무작위화로 인과성이 지지되지 않는 연관.

## 모델 구조 (v2, 19 ODE states, 시간 단위: 시간)

| 블록 | 상태 | 핵심 |
|---|---|---|
| 약물 PK | GUT_AL, ALLO, OXY, GUT_FB, FEB, GUT_DT, DOT, GUT_EM, EMPA | 알로퓨리놀→옥시퓨리놀(신배설, URAT1 재흡수), 페북소스타트, 도티누라드, 엠파글리플로진 |
| 표적 결합 | XOX, XFB | 약물–XO 복합체(느린 해리) |
| 요산 | URATE, UURINE, UGUT | 생성 ≈750 mg/일; 기저 FEUA는 미치료 SUA로부터 계산 → 미치료 상태가 정확한 평형점 |
| 질환 | DEP, HGOUT, SBP, EGFR, HCV | MSU 침착(SUA > 6.0), 첫 통풍 위험, 수축기혈압, eGFR, MACE 누적위험 |

## 주요 결과 (5년, SUA 8.2 mg/dL, eGFR 80)

| 시나리오 | 12주 SUA | 5년 첫 통풍 % | 5년 eGFR | 5년 MACE % |
|---|---|---|---|---|
| 01 미치료 | 8.20 | 3.08 | 73.98 | 5.82 |
| 02 생활습관(음주 2잔/일 중단 + 과당 100 g/일 중단) | 7.56 | 2.65 | 74.57 | 5.81 |
| 03 알로퓨리놀 100 → 300 mg | 5.02 | 0.67 | 75.99 | 5.76 |
| 04 페북소스타트 40 mg | 5.04 | 0.63 | 76.00 | 5.76 |
| 05 페북소스타트 10 → 20 → 40 mg (FREED) | 5.04 | 0.68 | 75.99 | 5.76 |
| 06 도티누라드 0.5 → 1 → 2 mg | 4.46 | 0.62 | 75.99 | 5.75 |
| 07 엠파글리플로진 10 mg | 6.77 | 2.32 | 75.23 | 5.79 |
| 08 알로퓨리놀 300 + 도티누라드 2 mg | 3.22 | 0.53 | 76.00 | 5.73 |
| 09 중증 ABCG2 기능저하(동일 SUA) | 8.21 | 3.10 | 73.93 | 5.82 |
| 10 "인과적 심혈관 가설" + 페북소스타트 40 | 5.04 | 0.63 | 76.00 | 4.02 |

해석: 무증상 고요산혈증에서 요산강하의 명확한 이득은 **통풍 예방**(5년 NNT ≈ 40)이며, 신장(+2 mL/min/1.73 m², CI가 0을 포함하는 RCT 기반)과 심혈관(멘델 무작위화·ALL-HEART 기준 이득 없음) 효과는 작거나 없습니다. 시나리오 10은 관찰연구 연관(RR 1.12/mg/dL)이 인과적이라고 가정할 때의 예측이며, ALL-HEART가 이를 반박합니다(모델 HR 0.68 vs 관찰 1.04, 0.89–1.21). 이는 ACR 2020·EULAR 2016의 "무증상 고요산혈증은 일상적으로 치료하지 않는다"는 권고와 일치합니다.

## 보정·검증 요약

- CONFIRMS(% <6 mg/dL): 알로퓨리놀 44.5 (42), 페북소스타트 40 mg 43.3 (45), 80 mg 70.0 (67)
- 도티누라드 0.5/1/2/4 mg: −20/−33/−46/−59 % (−22/−34/−43/−61)
- Dalbeth 2018 15년 통풍 누적발생: SUA 대역별 1.2–41 % (1.1–49 %)
- FEATHER(보류 검증): eGFR 기울기 차이 +0.33 (0.70, −0.21~1.62); CKD-FIX +0.42 (−0.10, −1.18~0.97)
- 미달 항목 10개(도티누라드 Cmax, 건강인 페북소스타트 용량반응, FACT 3개 군, FACT 알로퓨리놀 토파이, FEATHER 위약 통풍률, Feig 청소년 혈압, FREED 복합결과)는 보고서 §5에 기록.

## 파일 목록

| 파일 | 설명 |
|------|------|
| [ahy_qsp_model.dot](ahy_qsp_model.dot) / [.svg](ahy_qsp_model.svg) / [.png](ahy_qsp_model.png) | 기계론적 지도 (v2) |
| [ahy_mrgsolve_model.R](ahy_mrgsolve_model.R) | mrgsolve 모델·시나리오·검증 함수 (`Rscript ahy_mrgsolve_model.R`, ~3 분) |
| [ahy_shiny_app.R](ahy_shiny_app.R) | Shiny 대시보드 8탭 (`shiny::runApp("ahy_shiny_app.R")`) |
| [ahy_calibration.csv](ahy_calibration.csv) · [ahy_scenarios.csv](ahy_scenarios.csv) · [ahy_validation_output.txt](ahy_validation_output.txt) | 검증 출력 |
| [ahy_validation_report.md](ahy_validation_report.md) | 검증 보고서 |
| [ahy_references.md](ahy_references.md) | 참고문헌 70편 (모두 PMID 검증) |

## Shiny 탭

1 환자 프로파일 · 2 PK · 3 요산 PD · 4 임상 엔드포인트 · 5 시나리오 비교 · 6 바이오마커 · 7 보정 · 8 설명

---

*생성일: 2026-06-20 (v1) · 검증·재구축: 2026-12-12 (v2), Claude Code · claude-opus-5-5*
