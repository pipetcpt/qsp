# 베체트병 (Behçet's Disease, BD) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 혈관염
> **2026-12-13 재검증 · v2 재구축** (Claude Code, `claude-opus-5-5`) — 상세: [bd_validation_report.md](bd_validation_report.md)

[![BD QSP Model](bd_qsp_model.png)](bd_qsp_model.svg)

## 개요 (Overview)
베체트병은 반복성 구강 궤양, 생식기 궤양, 피부 병변(구진농포·결절홍반), 포도막염을 특징으로 하는 가변혈관 염증 질환입니다. 자가염증(호중구 과활성, IL-1β·TNF)과 적응면역(Th1·Th17) 양쪽 기전이 관여하며, HLA-B*51이 가장 강한 유전 위험인자입니다.

## 검증 결과 요약 (Validation summary)
- v1은 컴파일되지 않았고(`$CAPTURE`에 구획 포함, 초기값 이름 충돌), 패치 후에도 정상상태가 없어 무치료 "BDCAF"가 30일 만에 8 → 49.5(척도 최대 12)로 증가했습니다. 생물학적 제제·프레드니솔론은 흡수·생체이용률 없이 혈장에 직접 투여되었고, PMID는 42개 중 11개만 정확했습니다.
- v2: 37개 ODE 상태(시간 단위 일), 무치료 고정점이 정확한 정상상태, 48개 점검 중 46개 통과. 실패 2건(RELIEF 아프레밀라스트 AUC, Ohno 2004 인플릭시맙 10 mg/kg 군)은 보고서에 기록했습니다.

## 모델 구조 (v2)
| 층 | 상태 | 근거 |
|---|---|---|
| 약물 PK (22) | 콜히친(2구획+백혈구 효과구획), 아프레밀라스트(2구획), 프레드니솔론(+유전체 효과), 아자티오프린→적혈구 6-TGN, 아달리무맙 SC, 인플릭시맙 IV, 세쿠키누맙 SC, 카나키누맙 SC | Ferron 1996, Hoffmann 2011, Frey 1990, den Broeder 2002, Fasanmade 2009, Bruin 2017, Chakraborty 2012 |
| 면역 핵심 (8) | 호중구 활성, IL-1β, TNF, Th1, Th17, IL-17A, 내피 활성, CRP | 무치료 상태에서 모든 매개체 초과분 = SEV (정확한 고정점) |
| 임상 발현 (7) | 구강·생식기·피부 병변 기대 개수, 안구 염증, 누적 안구 발작, 구강궤양 AUC, 시각 손상 | Hatemi 2015/2019, Ohno 2004, Takeuchi 2014, Yazici 1990, Tugal-Tutkun 2004 |

반증 점검: 세쿠키누맙(SHIELD)과 IL-1β 차단(EYEGUARD)은 포도막염 발작을 줄이지 못해야 하며, 모델도 그렇게 재현합니다(0.94, 0.83).

## 치료 시나리오 (12)
무치료 · 콜히친 · 아프레밀라스트 · 콜히친+아프레밀라스트 · 프레드니솔론 감량 · 아자티오프린 · 아자티오프린+프레드니솔론 · 인플릭시맙 · 인플릭시맙+아자티오프린 · 아달리무맙 · 세쿠키누맙(반증) · 카나키누맙(반증)

## 파일
| 파일 | 설명 |
|------|------|
| [bd_mrgsolve_model.R](bd_mrgsolve_model.R) | v2 mrgsolve 모델, 투약 함수, 시나리오, 임상시험·시력 함수 |
| [bd_validation.R](bd_validation.R) · [bd_validation_output.txt](bd_validation_output.txt) · [bd_calibration.csv](bd_calibration.csv) | 48개 보정·검증 점검 |
| [bd_shiny_app.R](bd_shiny_app.R) | 8탭 Shiny 대시보드 (환자 프로파일 · PK · 면역 PD · 임상 엔드포인트 · 시나리오 비교 · 바이오마커 · RELIEF 시험 시뮬레이터 · 시력/검증) |
| [bd_qsp_model.dot](bd_qsp_model.dot) · [svg](bd_qsp_model.svg) · [png](bd_qsp_model.png) | 기계론적 지도 (103 노드, 11 클러스터; 이중 테두리 = ODE 상태) |
| [bd_references.md](bd_references.md) | 참고문헌 57편 (모두 PubMed 검증) |
| [bd_validation_report.md](bd_validation_report.md) | 검증 보고서 |

## 실행 방법 (Usage)
```r
setwd("behcet-disease")
source("bd_mrgsolve_model.R")
out <- bd_run("infliximab", days = 365, patient = "ocular_male")
bd_trial_oral(dose_apremilast(30, days = 84))   # RELIEF 형식 판독
source("bd_validation.R")                       # 48개 점검
shiny::runApp("bd_shiny_app.R")
```
```bash
dot -Tsvg bd_qsp_model.dot -o bd_qsp_model.svg && dot -Tpng -Gdpi=150 bd_qsp_model.dot -o bd_qsp_model.png
```

---
*교육·연구용 모델이며 임상 의사결정에 사용할 수 없습니다.*
