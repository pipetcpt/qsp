# 베타 지중해빈혈 (Beta-thalassaemia) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 혈액
> **v2.0 (2026-12-13 재검증·재구축)** — 검증 보고서: [bth_validation_report.md](bth_validation_report.md)

[![BTH QSP Model](bth_qsp_model.png)](bth_qsp_model.svg)

## 개요 (Overview)
베타 지중해빈혈은 HBB 유전자 변이로 β-글로빈 생산이 줄거나 없어져 짝을 이루지 못한 α-글로빈이
적혈모구 안에 침착하는 질환입니다. 그 결과 후기 적혈모구가 대량으로 소실되는 **비효과적
조혈(ineffective erythropoiesis)**, 적혈구당 혈색소 감소(MCH 30 → 20 pg), 적혈구 수명 단축이
동시에 일어나 빈혈이 생기고, 빈혈은 EPO 상승 → 골수 5-8배 확장 → **에리스로페론 상승 →
헵시딘 억제 → 철 과잉흡수**로 이어집니다. 수혈의존형(TDT)에서는 수혈 자체가 더 큰 철 부하원이
되어 간·심장 철 축적이 예후를 결정합니다.

## v2 모델 구조 (26 ODE, 시간 단위: 일)
| 블록 | 상태 변수 | 근거 |
|------|-----------|------|
| 적혈구 생성 (6) | 전구세포, 후기 적혈모구, 망상적혈구, 내인성 적혈구, 수혈 적혈구, 누적 수혈 단위 | Centis 2000, Libani 2008 |
| 신호 (3) | EPO, 에리스로페론, 헵시딘 | Kautz 2014·2015, Origa 2007 |
| 철 (5) | 혈장 트랜스페린철, 대식세포철, 간철, 심장철, 페리틴 | Angelucci 2000, Carpenter 2011, Porter 2017 |
| 약물 PK (12) | 루스파터셉트(SC 2구획), 데페라시록스, 데페리프론, 데페록사민, 하이드록시우레아 + HbF 효과구획 | Chen 2021, Piga 2006, Fassos 1994, Porter 2001 |

- 건강인 파라미터(SEV = 0)에서 26개 미분식이 **정확히 0**이 되도록 모든 생성 상수를 `$MAIN`에서
  유도했고, 질환 상태는 부과한 것이 아니라 EPO 되먹임에서 **창발**합니다.
- 철은 **닫힌 질량수지**입니다(흡수 + 수혈 − 기저손실 − 킬레이션 = 체내 철 변화, 오차 0.4 %).
- 수혈은 고정 일정이 아니라 **수혈 전 Hb 목표를 유지하는 제어기**이므로, 수혈량(단위/12주)이
  모델의 출력이고 루스파터셉트가 이를 줄이는 것이 BELIEVE와 같은 방식으로 재현됩니다.

치료 시나리오 11개: 건강 대조, NTDT 자연경과, NTDT + 루스파터셉트, NTDT + 하이드록시우레아,
TDT 무수혈, TDT 수혈 단독, 수혈 + 데페라시록스 / 데페리프론 / 데페록사민,
수혈 + 데페라시록스 + 루스파터셉트, 유전자 치료.

## 검증 결과 요약
- v1은 **한 번도 실행된 적이 없습니다**(`$PLUGIN autodiff` 미존재). 플러그인 줄을 제거하면
  컴파일은 되지만 혈색소가 단위 오류로 모든 시나리오에서 0.014 g/dL였고, 정상 상태가 없었으며,
  루스파터셉트 농도가 1000배 과대(Cmax 4081 µg/mL), 철 질량수지가 없었고, `ev_seq()` 때문에
  킬레이터 투여가 수혈보다 1년 뒤에 시작되어 "수혈+킬레이션" 시나리오가 실제로는 무치료였습니다.
- v2는 **67개 검사 전부 통과** (구조 8, PK 11, 보정 14, 외부 검증 28, 반증 6).
- 참고문헌 **50/50** PubMed 검증 (v1: 11/37).
- Shiny 8개 탭, `testServer` 85개 출력 전부 렌더, Chromium에서 출력 오류 0.
- 지도 재작성: 107개 노드, 14개 클러스터, 26개 ODE 상태 모두 이중 테두리 표시.

## 파일
| 파일 | 설명 |
|------|------|
| [bth_mrgsolve_model.R](bth_mrgsolve_model.R) | v2 모델, 투여·기저상태 함수, 11개 시나리오, 가상 환자군 |
| [bth_validation.R](bth_validation.R) · [bth_validation_output.txt](bth_validation_output.txt) · [bth_calibration.csv](bth_calibration.csv) | 67개 검사와 결과 |
| [bth_shiny_app.R](bth_shiny_app.R) | 8개 탭 대시보드 (모델 파일을 source) |
| [bth_qsp_model.dot](bth_qsp_model.dot) · [svg](bth_qsp_model.svg) · [png](bth_qsp_model.png) | 기계론적 지도 |
| [bth_references.md](bth_references.md) | 참고문헌 50편 (전부 PMID 검증) |
| [bth_validation_report.md](bth_validation_report.md) | 검증 보고서 |

## 실행 (How to run)
```r
# 모델과 시나리오
source("bth_mrgsolve_model.R")
head(bth_scenario("7 TDT transfusion + deferasirox 30", days = 730))

# 검증 스위트
# Rscript bth_validation.R

# Shiny 앱
shiny::runApp("bth_shiny_app.R")
```

## 주의 (Scope)
골수외 조혈, 골질환, 내분비 합병증, 혈전증, 폐고혈압, 동종면역, 간섬유화는 지도에 맥락으로만
그려져 있고 방정식에는 없습니다. 이 모델은 교육·연구용이며 임상 의사결정에 사용할 수 없습니다.
