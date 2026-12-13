# 양성 전립선 비대증 (Benign Prostatic Hyperplasia, BPH) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 신장·비뇨
> **v2.0 (2026-12-13 재검증·재구축)** — 검증 보고서: [bph_validation_report.md](bph_validation_report.md)

[![BPH QSP Model](bph_qsp_model.png)](bph_qsp_model.svg)

## 개요 (Overview)
양성 전립선 비대증(BPH)은 이행대(transition zone)의 기질·상피 결절성 증식으로, 고환 테스토스테론이
5α-환원효소(SRD5A2 > SRD5A1)에 의해 DHT로 전환되어 안드로겐 수용체(AR)를 활성화하는 것이 성장의
전제 조건입니다. 비대한 전립선은 정적(조직 부피) 폐색과 α1A-수용체 매개 평활근 긴장(동적 폐색)으로
방광출구저항을 높이고, 방광의 2차적 재형성과 함께 하부요로증상(LUTS)을 만듭니다. 장기적으로는
급성 요폐(AUR)와 수술이 주요 진행 사건입니다.

## v2 모델 구조 (29 ODE, 시간 단위: 일)
| 블록 | 상태 변수 | 근거 |
|------|-----------|------|
| 약물 PK (12) | 탐수로신, 독사조신, 피나스테리드, 두타스테리드(2-구획, 선형+포화 소실), 타달라필 + 효과 구획 | Steiner 1996, Gisleskog 1999, Forgue 2006, 라벨 |
| 5α-환원효소 (2) | SRD5A1/2 활성 분율 — 재합성 + 비가역적 불활성화 | Gisleskog 1998 |
| 안드로겐 (4) | 혈청 T·DHT, 전립선 내 DHT·T | Clark 2004, McConnell 1992, Wurzel 2007 |
| AR 신호 (1) · 조직 (3) · PSA (1) | 증식 프로그램, 상피(안드로겐 의존), 기질 | Rhodes 1999, Marks 1997 |
| 출구·방광 (2) | 평활근 긴장, 방광 재형성 | VA 1996, Gormley 1992 |
| 위약 (2) · 사건 (2) | 위약/평균회귀 반응, AUR·수술 누적 위험 | PLESS, Marberger 2000 |

치료 시나리오 9개: 경과 관찰, 탐수로신, 독사조신, 피나스테리드, 두타스테리드, 타달라필,
두타스테리드+탐수로신, 피나스테리드+독사조신, 탐수로신+타달라필.

## 검증 결과 요약
- v1은 컴파일되지 않았고(`_init_X` 사용, `capture` 중복 선언, `ev_c` 미정의), 패치 후에도 정상 상태가 없어
  무치료 전립선이 2년 만에 40 → 913 mL, PSA 2.5 → 364 ng/mL로 증가했습니다. 피나스테리드는 혈청 DHT를 낮추지 못했습니다.
- v2는 **98개 검사 중 90개 통과** (구조 7, PK 11, 보정 23, 외부 검증 43/51, 반증 6). 놓친 8개는 모두 외부 검증 항목이며 보고서에 기록했습니다.
- 참고문헌 **60/60** PubMed 검증 (v1: 12/46).
- 같은 날 다른 세션이 독립적으로 v2를 따로 구축해 교차 검증했습니다(27 ODE, 88개 중 74개 통과). 실행 결과가 동일하게 재현되었고, v1 결함 진단과 주요 실패 항목(CombAT AUR/수술, MTOPS, Oelke와 CombAT 사이의 탐수로신 상충)도 두 모델에서 같았습니다. 그 결과 외부 검증 6개(LHRH 작용제로 인한 전립선 퇴축·재성장, 타달라필+피나스테리드)를 추가해 **104개 중 94개 통과**입니다. 보고서 §8 참조.
- Shiny 8개 탭, `testServer` 75개 출력 중 70개 렌더(나머지 5개는 "약물 선택" 안내 메시지), Chromium에서 오류 없음.

## 파일
| 파일 | 설명 |
|------|------|
| [bph_mrgsolve_model.R](bph_mrgsolve_model.R) | v2 모델, 투여 함수, 가상 환자군 임상시험 함수, 시나리오 |
| [bph_validation.R](bph_validation.R) · [bph_validation_output.txt](bph_validation_output.txt) · [bph_calibration.csv](bph_calibration.csv) | 98개 검사와 결과 |
| [bph_shiny_app.R](bph_shiny_app.R) | 8탭 대시보드 (모델 파일을 source) |
| [bph_qsp_model.dot](bph_qsp_model.dot) / [.svg](bph_qsp_model.svg) / [.png](bph_qsp_model.png) | 기계론적 지도 (103 노드, 13 클러스터, 142 엣지; 이중 테두리 = ODE 상태 29개) |
| [bph_references.md](bph_references.md) | 검증된 참고문헌 58편 |
| [bph_validation_report.md](bph_validation_report.md) | 검증 보고서 |

## 실행 방법
```r
source("bph_mrgsolve_model.R")
out <- bph_sim(list(dut = 0.5, tam = 0.4), days = 1460)     # 대표 환자
arm <- bph_trial(list(fin = 5), days = 1460, vmean = 55)      # 가상 환자군
shiny::runApp("bph_shiny_app.R")
```
```bash
Rscript bph_validation.R > bph_validation_output.txt   # 약 15분
dot -Tsvg bph_qsp_model.dot -o bph_qsp_model.svg && dot -Tpng -Gdpi=150 bph_qsp_model.dot -o bph_qsp_model.png
```

---
*교육·연구 목적의 QSP 모델이며 임상 의사결정에 직접 사용할 수 없습니다.*
