# 방광암 (Bladder Cancer / Urothelial Carcinoma, BLCA) — QSP 모델 v2.0

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 비뇨기종양
> **2026-12-13 재검증 (v2.0)**: v1은 컴파일되지 않았고(14개 구획이 `$CAPTURE`에 있음), 패치 후에도 SLD가 1년에 1.7×10⁴⁶ mm로 발산했으며 펨브롤리주맙 반감기가 ~2.5시간이었습니다. v2에서 모델을 재구축했습니다 → [blca_validation_report.md](blca_validation_report.md)

[![BLCA QSP Model](blca_qsp.png)](blca_qsp.svg)

## 개요 (Overview)

방광암(요로상피암)은 남성에서 3–4배 흔하며, 비근침습성(NMIBC: Ta/T1/CIS), 근침습성(MIBC), 전이성(mUC)으로 나뉩니다. NMIBC는 TURBT 후 BCG 방광내 주입(유도 + SWOG 유지요법)으로 재발을 줄이고, 전이성 질환은 젬시타빈+시스플라틴(GC), PD-1/PD-L1 억제제(펨브롤리주맙, 아테졸리주맙), FGFR 억제제 에르다피티닙(FGFR2/3 변이), Nectin-4 표적 ADC 엔포르투맙 베도틴(EV), 그리고 1차 EV+펨브롤리주맙으로 치료합니다.

## v2.0 모델 구조 (32 ODE states, 시간 단위: 일)

| 모듈 | 상태 | 근거 |
|------|------|------|
| PK (13) | 시스플라틴(UF), 젬시타빈, 펨브롤리주맙 2구획, 아테졸리주맙 2구획, 에르다피티닙 depot+central, EV ADC 2구획 + 유리 MMAE, BCG 방광강 + 방광벽 | Ahamadi 2017, Stroh 2017, 각 약물 라벨, Urien 2004 |
| 전이성 종양 (9) | 약물감수성 / 약물내성 / 면역회피(B2M·HLA 소실) 종양 부피, CD8 활성, IFN-γ, 적응성 PD-L1, 억제성 TME, RECIST nadir, 진행 판독 | Mariathasan 2018 면역 표현형(inflamed/excluded/desert) |
| 생존 (1) | 종양 부담 의존 누적 사망 위험 (H0·V) | Claret 2009, Bruno 2020 |
| 독성 (6) | Friberg 호중구 사슬 5개 (GC), 혈청 인 (에르다피티닙) | Friberg 2002, Dosne 2022 |
| NMIBC (3) | BCG 선천/Th1 활성, BCG 면역 기억, TURBT 후 잔존 종양 (+field 발생) | Redelman-Sidi 2014, Lamm 2000 |

가상 환자 집단(성장 속도, 내성 분획, 약물 감수성, 면역 표현형)을 시뮬레이션하고, 임상시험과 같은 방식(9주 간격 CT, 확인된 RECIST 반응, 진행 시 투약 중단)으로 ORR·PFS·OS를 계산합니다.

## 치료 시나리오 (12)

무치료 · GC q28d (von der Maase) · GC q21d (EV-302 대조군) · 펨브롤리주맙 200 mg q3w · 펨브롤리주맙 400 mg q6w · 아테졸리주맙 1200 mg q3w · 에르다피티닙 8 mg QD · EV 1.25 mg/kg d1,8,15 q28d · EV + 펨브롤리주맙 · NMIBC: TURBT 단독 · BCG 유도 · BCG 유도 + SWOG 유지

## 검증 요약 (Validation, 2026-12-13)

**43/60 checks** (structural 4/5 · PK 13/14 · fitted 10/11 · held-out 11/24 · falsifier 5/6), references 65/65 verified. Cross-checked against an independent second build ([independent_build/](independent_build/)): both builds fail the KEYNOTE-361 falsifier (GC + pembrolizumab predicted synergistic) and over-predict EV/erdafitinib PFS. A third independent build ([third_build/](third_build/), 58/82 checks) has an antigen-limited immune kill and virtual trials. It reproduces the KEYNOTE-045 OS-without-PFS benefit, but under-predicts EV-302 and the third-line PFS HRs (see report §7).

| 대표 결과 | 모델 | 임상시험 |
|-----------|-----:|--------:|
| KEYNOTE-045 펨브롤리주맙 ORR / PFS / OS | 23 % / 2.1 / 10.1 mo | 21.1 % / 2.1 / 10.3 mo |
| von der Maase GC ORR / TTP / OS / G3-4 호중구감소 | 44 % / 8.3 / 14.0 mo / 72 % | 49 % / 7.4 / 13.8 mo / 71 % |
| EV-302 EV+P ORR / PFS / OS | 69 % / 15.2 / 28.1 mo | 68 % / 12.5 / 31.5 mo |
| SWOG 8507 BCG 유지 요법 RFS (held-out) | 74.5 mo | 76.8 mo |
| 에르다피티닙 FGFR 야생형 ORR (falsifier) | 0 % | (적응증 아님) |

주요 미충족: GC 완전관해·5년 생존 과소예측, EV·에르다피티닙 PFS 과대(반응 지속이 너무 김), EV-302 HR 과도, BCG 1년 재발 과소. 자세한 내용은 [검증 보고서](blca_validation_report.md) 참조.

## 파일 (Files)

| 파일 | 설명 |
|------|------|
| [blca_qsp.dot](blca_qsp.dot) / [.svg](blca_qsp.svg) / [.png](blca_qsp.png) | 기계론적 지도 (132 노드, 12 클러스터; 클러스터 12 = ODE 상태) |
| [blca_mrgsolve_model.R](blca_mrgsolve_model.R) | mrgsolve v2.0 모델 + 가상 임상시험 함수 |
| [blca_fit.R](blca_fit.R) / [blca_fit_output.txt](blca_fit_output.txt) | 13개 파라미터 보정 (훈련 집단, seed 11) |
| [blca_validation.R](blca_validation.R) / [blca_validation_output.txt](blca_validation_output.txt) / [blca_calibration.csv](blca_calibration.csv) | 58개 검증 항목 (독립 집단, seed 2026) |
| [blca_shiny_app.R](blca_shiny_app.R) | Shiny 대시보드 (9개 탭, 모델을 source) |
| [blca_references.md](blca_references.md) | 참고문헌 65편 (PubMed 검증 완료) |
| [blca_validation_report.md](blca_validation_report.md) | 검증 보고서 |

## 실행 방법 (Usage)

```r
source("blca_mrgsolve_model.R")
blca_run("pembro", days = 365)                          # 대표 환자 1명
r <- blca_trial("ev_pembro", n = 300, line = 1)         # 가상 임상시험
attr(r, "summary")                                      # ORR, CR, mPFS, mOS ...
blca_nmibc_trial("bcg_maint", n = 400)                  # NMIBC 재발
shiny::runApp("blca_shiny_app.R")
```

```bash
Rscript blca_validation.R > blca_validation_output.txt   # ~4 min
dot -Tsvg blca_qsp.dot -o blca_qsp.svg && dot -Tpng -Gdpi=150 blca_qsp.dot -o blca_qsp.png
```

---

*교육·연구 목적의 QSP 모델이며 임상 의사결정에 사용할 수 없습니다. (Educational/research use only.)*
