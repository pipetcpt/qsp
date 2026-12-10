# AL 아밀로이드증 (Immunoglobulin Light-Chain Amyloidosis, AL) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 종양(형질세포 질환)
> **2026-12-10 검증 완료 (v2)**: [검증 보고서](al_validation_report.md), 보정 결과 [al_calibration.csv](al_calibration.csv) (36개 목표 중 33개 범위 내)

[![AL QSP Model](al_qsp_model.png)](al_qsp_model.svg)

## 개요 (Overview)

AL 아밀로이드증은 작은 클론성 형질세포 집단이 만드는 단클론 자유경쇄(FLC)가 잘못 접혀 생깁니다. 이 경쇄는 아밀로이드 원섬유로 심장·신장 등에 쌓입니다. 아밀로이드 침착 외에도 순환하는 경쇄 자체가 심근세포에 독성(proteotoxicity)을 가집니다. 그래서 FLC가 빨리 떨어지면 아밀로이드가 남아 있어도 NT-proBNP가 먼저 떨어집니다.

- **예후**: 심장 침범이 생존을 결정합니다. Mayo 2012 병기(NT-proBNP ≥1800 ng/L, cTnT ≥0.025 ng/mL, dFLC ≥180 mg/L)별 중앙 생존은 94 / 40 / 14 / 5.8개월입니다.
- **치료 목표**: 클론을 빠르고 깊게 줄이는 것(dFLC <40 mg/L 또는 <10 mg/L)입니다. 장기 반응은 혈액학적 반응보다 수개월 늦게 나타납니다.
- **표준 1차 치료**: daratumumab SC + CyBorD(ANDROMEDA)입니다. 혈액학적 CR은 CyBorD 18.1 %에서 53.3 %로 올랐습니다. 6개월 심장 반응은 22.2 %에서 41.5 %로, 신장 반응은 23.9 %에서 53.0 %로 올랐습니다.

## 모델 구조 (v2, 25개 ODE, 시간 단위 day)

| 블록 | 상태변수 | 핵심 |
|------|----------|------|
| Daratumumab PK (3) | DSC, DC, DP | SC 1800 mg (F 0.69, ka 0.25/d) 또는 IV 16 mg/kg. 2구획 + 표적매개 제거. 표적 제거능은 CD38+ NK 세포 풀에 비례해 투여 중 감소합니다. C3D1 Ctrough 585 µg/mL (COLUMBA 593) |
| Bortezomib (3) | BSC, BC, PI | SC 1.3 mg/m² Cmax 22 ng/mL, AUC 155 ng·h/mL. 혈중 20S 억제 최대 63 %, 72시간에 회복 |
| 저분자 약물 (6) | CYG/CYC, DXG/DXC, MLG/MLC | cyclophosphamide, dexamethasone, melphalan 경구 1구획 (melphalan HDM은 IV) |
| 면역 (2) | NK, CD38 | daratumumab에 의한 NK 동족살해(4주에 22 %). 클론 CD38 하향조절 → 초기 빠른 살상 후 효과 감소 |
| 클론 (2) | PCS, PCR | 약물 감수성 클론과 화학요법 내성 분획. 내성 분획: 보르테조밉·CY·덱사 효력 2.4 %, 멜팔란 35 %, daratumumab 100 % |
| 경쇄 (2) | IFLC, TOX | 관련 FLC (신장 + 비신장 제거; eGFR 100에서 t½ 5 h, 무뇨 시 38 h). TOX는 순환 경쇄 독성 스트레스 |
| 장기 (6) | ACARD, AREN, NTBNP, TNT, NEPH, PROT | 심장·신장 아밀로이드 부하. 기능부전 = 아밀로이드 × (1 − w + w·TOX). 장기 손상 구동은 클론 경쇄의 포화 함수라서 깊은 반응(dFLC <10–40)에서만 회복됩니다 |
| 생존 (1) | CUMH | 위험률 ∝ NT-proBNP^1.07 (Mayo 2012 I/IV 병기 중앙 생존으로 보정) |

가상 환자군은 ANDROMEDA와 비슷하게 만들었습니다. dFLC 중앙값 190 mg/L, 심장 침범 71 %, 신장 침범 59 %, IIIb 병기는 제외했습니다. 반응은 합의 기준(Palladini 2012)에 측정 잡음을 넣어 판정합니다. CR은 dFLC <10 mg/L로 대리 정의합니다(Milani 2017).

## 보정 결과 요약

| 영역 | 목표 | 모델 | 관찰 |
|------|------|------|------|
| ANDROMEDA | 혈액학적 CR (CyBorD / Dara-CyBorD) | 22.7 / 55.7 % | 18.1 / 53.3 % |
| ANDROMEDA | ≥VGPR | 48.7 / 80.0 % | 49.2 / 78.5 % |
| ANDROMEDA | CR까지 중앙 기간 | 70 / 63 일 | 85 / 60 일 (최종 분석 67.5) |
| ANDROMEDA | 6개월 심장 반응 | 28.0 / 44.4 % | 22.2 / 41.5 % |
| ANDROMEDA | 6개월 신장 반응 | 35.8 / 58.1 % | 23.9 / 53.0 % |
| ANDROMEDA 최종 | 2년까지 CR | 21.7 / 60.3 % | 19.2 / 59.5 % |
| MDex | CR | 33 % | 33 % (GIMEMA) |
| HDM/ASCT | CR | 35 % | 35–40 % |
| 재발 AL | daratumumab 단독 ≥VGPR | 47 % | 47 % (Roussel 2020) |
| PK | dara SC Ctrough / bortezomib Cmax | 585 µg/mL / 22 ng/mL | 593 / 20.4 |
| 생존 | Mayo 2012 I / IV 병기 중앙 생존 | 93 / 6.4개월 | 94.1 / 5.8개월 |

**범위를 벗어난 목표 3개**는 [검증 보고서 §5](al_validation_report.md)에 정리했습니다. Dara-CyBorD 전체 반응률(97 % vs 91.8 %), CyBorD 6개월 신장 반응(36 % vs 24 %), MDex 전체 반응률(89 % vs 67 %, 다른 환자군)입니다.

## 파일

| 파일 | 내용 |
|------|------|
| [al_mrgsolve_model.R](al_mrgsolve_model.R) | 25-ODE 모델, 용법 생성기, 가상 환자군, 반응 판정, 보정 함수. `Rscript al_mrgsolve_model.R` (~25초) → 시나리오 요약 + `al_calibration.csv` |
| [al_shiny_app.R](al_shiny_app.R) | 9개 탭: 환자 프로파일 · PK · 클론·FLC(PD) · 임상 엔드포인트 · 시나리오 비교 · 바이오마커 · 가상 임상시험 · 보정표 · 소개. 모델 파일을 그대로 source |
| [al_qsp_model.dot](al_qsp_model.dot) / [svg](al_qsp_model.svg) / [png](al_qsp_model.png) | 기계론적 지도 (176 노드, 16 클러스터, ODE 상태 클러스터 포함, 억제는 T자 화살표) |
| [al_references.md](al_references.md) | 71개 참고문헌, 전부 PubMed로 확인. 보정 수치 표시 |
| [al_validation_report.md](al_validation_report.md) | 검증 보고서 |

```r
source("al-amyloidosis/al_mrgsolve_model.R")
o <- al_run_scenario("dcybord", days = 365)                 # 전형적 III기 환자, Dara-CyBorD
pop <- al_vpop(300); r <- al_response(al_arm(pop, "cybord", days = 336))
al_arm_summary(r)                                           # CR / VGPR / ORR / 장기 반응
res <- al_calibrate(300)                                    # 36개 보정 목표
shiny::runApp("al-amyloidosis/al_shiny_app.R")
```

시나리오: 무치료, CyBorD, Dara SC + CyBorD, daratumumab IV 단독(재발), MDex, HDM 200 mg/m² + ASCT, bortezomib-dexamethasone, IIIb 병기의 Dara-CyBorD.

## 한계

- 무치료 진행 속도(아밀로이드 증가 연 35 %, 네프론 손실)와 아밀로이드 제거 반감기(심장 2년, 신장 1년)는 가정입니다. 현대의 무치료 코호트가 없기 때문입니다.
- 클론 내성 분획, CD38 하향조절, 경쇄 독성은 반경험적 구조이며 ANDROMEDA 반응률에 맞춘 것입니다.
- 간·신경·연조직 침범과 부정맥·돌연사는 지도에만 있습니다. t(11;14)·venetoclax와 이식 관련 사망은 모델에 없습니다.
- 교육·연구용 모델이며 임상 결정에 사용할 수 없습니다.
