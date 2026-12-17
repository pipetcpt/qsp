# 게실병 (Diverticular Disease, DIV) — QSP 모델 v2.0

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 생성, 2026-12-17 재검증·재구축(v2.0).
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 소화기·간담도 · 검증 보고서 → [div_validation_report.md](div_validation_report.md)

[![DIV QSP Model](div_qsp_model.png)](div_qsp_model.svg)

## 개요 (Overview)

게실증(diverticulosis)은 나이가 들수록 흔해져, 선별 대장내시경에서 50세 이하 35 %, 60세 초과 58 %에서 발견됩니다. 그러나 게실증 환자 중 게실염으로 진행하는 비율은 11년간 약 4 %(1000인년당 6명)에 불과합니다. 첫 게실염 이후 재발은 1년 약 15–20 %, 5–10년 22–36 %이며, 게실염의 약 12 %는 농양·천공 등 합병증을 동반합니다. 증상성 비합병 게실질환(SUDD)은 게실증의 약 20–25 %에서 나타나는 만성 복통·팽만입니다.

v2.0 모델은 이 질환을 **세 개의 시계**로 표현합니다.

| 시계 (clock) | 상태변수 | 내용 |
|---|---|---|
| 노화 (수십 년) | `COLX`, `DIV` | 장벽 탄성섬유증·콜라겐 교차결합 → 게실 형성. 섬유의 효과는 약하게만 반영(Peery 2012/2016: 고섬유식은 게실증을 막지 않음) |
| 내강 (일–주) | `STOOL` `PRES` `COMM` `SCFA` `PATH` `BARR` `CHR` `VH` | 섬유 → 변량·부티레이트 생성균 → SCFA → 게실 경부 점막장벽; 게실 내 병원성균; 저등급 점막염증(칼프로텍틴) → 내장 과민 → SUDD 증상 |
| 급성 게실염 (시간–일) | `TB` `ABSC` `NEU` `IL6` `CRP` `SCAR` | 미세천공 접종량 → 조직 세균, 상주 대식세포 역치, 호중구 살균, 쌍안정 농양, IL-6→CRP(t½ 19 h), 염증 후 신경근 손상(SCAR, t½ ≈1년) |

게실염 위험은 **위험률(hazard)** 로 적분합니다(`CUMH`, P = 1 − exp(−CUMH)). 위험률은 게실 수·병원성균·장벽 결손·SCAR·나이·개인 취약성에 비례합니다. **저등급 염증(`CHR`)은 위험률에 들어가지 않습니다.** 메살라민은 `CHR`과 증상을 낮추지만 재발은 막지 못하며(PREVENT1/2, Kruis 2017), 모델은 이를 구조적으로 재현합니다.

## 약물 (Drugs)

| 약물 | 모델 표현 | 근거 |
|---|---|---|
| 리팍시민 400 mg BID × 7일/월 | 대변 농도(800 mg/일에서 ≈8,000 µg/g) → 병원성균 감소 | Jiang 2000, Papi 1995, Lanas 2013 |
| 메살라민 1.6–2.4 g/일 | 지연방출 → 대장 내강 → 점막 5-ASA(t½ ≈0.4일) → 저등급 염증 억제 | Pimpo 2010, Raskin 2014, Tursi 2013 |
| 시프로플록사신 500 mg BID + 메트로니다졸 500 mg TID | 1-구획 경구 PK → 조직 세균 살균, 농양 침투 25 % | Lettieri 1992, Lau 1992, AVOD, DIABOLO |
| 식이섬유 | 파라미터 `FIBER`(g/일) | Cummings 1992, Crowe 2011 |
| NSAID | 장벽 손상(`dNS`) | Strate 2011 |

## 보정 결과 요약 (Calibration — `Rscript div_calibration_checks.R`)

40/40 checks in band (16 fitted, 24 independent). 주요 항목:

| 항목 | 관찰값 | 모델 |
|---|---|---|
| 게실증 유병률 ≤50 / 51–60 / >60세 (Peery 2016) | 35 / 40 / 58 % | 31 / 45 / 57 % |
| 게실증에서 첫 게실염 발생률 (Shahedi 2013) | 6 /1000 인년 | 5.3 |
| 섬유 최고 vs 최저 5분위 HR (Crowe 2011) | 0.59 | 0.59 |
| NSAID HR (Strate 2011) | 1.72 | 1.71 |
| 합병 게실염 비율 (Bharucha 2015) | 12 % | 11 % |
| 내원 시 CRP 비합병 / 합병 (Kechagias 2018) | 80 / 236 mg/L | 78 / 222 |
| 회복 기간 관찰 / 항생제 (DIABOLO) | 14 / 12 일 | 14.1 / 13.1 |
| 재발 1 / 5 / 10년 | 16 / 36 / 22 % | 17 / 34 / 37 % |
| 메살라민 2년 재발 RR (PREVENT1/2) | ≈1 | 1.00 |
| 리팍시민+섬유 vs 섬유 1년 재발 RR (Lanas 2013) | 0.54 | 0.53 |
| SUDD 12개월 무증상 위약 / 리팍시민 (Papi 1995) | 39.5 / 68.9 % | 43.6 / 77.0 % |

차이가 남아 있는 항목(10년 재발 37 % vs 22 %, SUDD 메살라민 효과 6 % vs 32 %, 항생제 시 진행 0 % vs 1 %)은 [검증 보고서](div_validation_report.md) §3에 기록했습니다.

## 시나리오 (Scenarios)

`div_scenarios` / `run_scenario()`:

1. 자연경과(15 g/일)
2. 고섬유(30 g/일)
3. NSAID 상용
4. 리팍시민 주기 투여 + 섬유
5. 메살라민 1.6 g/일
6. 급성 게실염 관찰
7. 급성 게실염 + 시프로/메트로 7일
8. 대량 접종(합병) 관찰
9. 대량 접종(합병) + 항생제
10. 게실염 후 섬유 + 리팍시민
11. 게실염 후 메살라민
12. 섬유 + 리팍시민 + 메살라민 병용

이 외에 가상환자군(VP) 시험이 `div_calibration_checks.R`에 있습니다. 해당 시험은 AVOD, DIABOLO, PREVENT, Lanas, Papi, Crowe, Strate, Shahedi, Peery를 재현합니다.

## 파일 (Files)

| 파일 | 설명 |
|------|------|
| [div_mrgsolve_model.R](div_mrgsolve_model.R) | mrgsolve 모델 v2.0 (25 ODE, 시나리오·VP 함수) |
| [div_calibration_checks.R](div_calibration_checks.R) | 40개 보정·구조 점검 → `div_calibration_results.csv` |
| [div_shiny_app.R](div_shiny_app.R) | Shiny 대시보드 8탭 (환자 · PK · 내강 PD · 급성 게실염 · 임상 엔드포인트 · 시나리오 비교 · 바이오마커 · 보정) |
| [div_shiny_test.R](div_shiny_test.R) | `shiny::testServer`로 모든 출력 렌더링 확인 (42/42) |
| [div_qsp_model.dot](div_qsp_model.dot) / [svg](div_qsp_model.svg) / [png](div_qsp_model.png) | 기계론적 지도 (160 노드, 12 클러스터) |
| [div_references.md](div_references.md) | 참고문헌 67편, PubMed 67/67 검증 |
| [div_validation_report.md](div_validation_report.md) | 2026-12-17 검증 보고서 |

## 실행 방법 (Usage)

```bash
Rscript div_mrgsolve_model.R          # 12개 시나리오 요약
Rscript div_calibration_checks.R      # 40개 보정 점검 (~1분)
Rscript div_shiny_test.R              # Shiny 출력 테스트
R -e 'shiny::runApp("div_shiny_app.R")'
dot -Tsvg div_qsp_model.dot -o div_qsp_model.svg
dot -Tpng -Gdpi=150 div_qsp_model.dot -o div_qsp_model.png
```

```r
source("div_mrgsolve_model.R")
d <- run_scenario("S7  Acute episode, cipro + metro 7 d", years = 60/365)
vp <- make_vp(400, age = 60)                     # virtual population
out <- sim_vp(vp, end = 3650, delta = 30)        # 10-year hazard
p_event(out, 0, 3650)
```

## 한계 (Limitations)

- 위험률(intensity) 모델입니다. 개별 사건을 시뮬레이션하지 않으므로 재발이 다시 SCAR를 높이는 되먹임은 없습니다.
- SUDD 증상 점수는 현상학적이며, 가중치는 SUDD 시험에 맞춰 보정했습니다.
- 게실 출혈, 누공, 협착, 수술, 우측(아시아형) 게실질환은 모델에 포함하지 않았습니다.
- 섬유 섭취는 시간에 따라 변하는 입력이 아니라 파라미터입니다.

---
*본 모델은 교육·연구 목적의 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
