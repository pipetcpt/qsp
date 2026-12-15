# 만성 신부전 (Chronic Kidney Disease, CKD) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 신장·비뇨

[![CKD QSP Model](ckd_qsp_model.png)](ckd_qsp_model.svg)

> **검증 상태 / Validation status (2026-12-15, v2):** v1은 컴파일되지 않았고(구획 10개가
> `$CAPTURE`에 중복 선언), 패치 후에도 무치료 실행이 8.8시간 만에 적분 불가(분모 특이점)였으며,
> 참고문헌 40편 중 3편만 PMID가 맞았습니다. v2는 과여과 루프를 중심으로 재구축하고
> DAPA-CKD · FIDELIO-DKD · ARTS-DN · RENAAL에 보정했습니다. 자세한 내용은
> [`ckd_validation_report.md`](ckd_validation_report.md), 재현은 `Rscript ckd_validate.R`
> (44개 점검 중 42개 통과, 놓친 2개는 보고서 §4에 기록).

## 개요 (Overview)

만성 신부전(CKD)은 전 세계 성인의 약 10 %에서 발생하며, 당뇨병성 신병증과 고혈압이 가장 흔한
원인입니다. 이 모델은 진행을 **과여과 악순환**으로 표현합니다. 네프론이 줄면 남은 네프론이
과여과하고(단일 네프론 GFR ∝ N^−0.3), 그 사구체 스트레스가 다시 네프론을 잃게 합니다.
당뇨병은 생리학적 위치에서 들어옵니다. 근위세뇨관 SGLT2 재흡수가 늘면 치밀반(macula densa)의
NaCl 전달이 줄고, 세뇨관-사구체 되먹임(TGF)이 수입세동맥을 확장시킵니다.

각 약물군은 루프의 다른 팔에 작용합니다.

| 약물 | 작용 지점 (모델) | 보정 근거 |
|------|------------------|-----------|
| 라미프릴 / 로사르탄 | 수출세동맥 Ang II 긴장, 전신 혈압, 사구체 투과성; 레닌 반응성 상승과 알도스테론 탈출 | RENAAL 단백뇨 −35 % |
| 다파글리플로진 | TGF 복원(수입세동맥 수축) + 세뇨관 O₂ 요구 감소 | DAPA-CKD T2D: 급성 −2.61, 만성 기울기 +2.26/y, UACR −35 % |
| 피네레논 | MR 매개 대식세포·TGF-β·섬유화; 작은 혈역학 성분; K⁺ 상승 | ARTS-DN 용량-반응, FIDELIO-DKD |
| 에포에틴 / 록사두스타트 | EPO 수용체 / HIF-PH 억제 → 내인성 EPO | Chen 2019 (록사두스타트 NDD) |
| 인 결합제 | 흡수 인 감소 → FGF23·PTH 부담 감소 | 기전적 (보정 없음) |

모델의 반증 가능한 핵심 주장: **사구체 스트레스를 낮추는 약물은 1–2주 내 eGFR이 급성으로
떨어지고(dip), 그 뒤 만성 기울기가 완만해진다.** 같은 기전이 두 번 보이는 것입니다.

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [ckd_qsp_model.dot](ckd_qsp_model.dot) / [.svg](ckd_qsp_model.svg) / [.png](ckd_qsp_model.png) | 기계론적 지도: 179 노드 · 10 클러스터 · 266 엣지 |
| [ckd_mrgsolve_model.R](ckd_mrgsolve_model.R) | mrgsolve ODE 모델: 34 구획, 시간 단위 = 일, 6개 치료 시나리오 + 빈혈 치료 2종 |
| [ckd_trials.R](ckd_trials.R) | 임상시험 재현 도우미 (180일 라미프릴 run-in 후 무작위배정) |
| [ckd_calibrate.R](ckd_calibrate.R) | 보정 기록: 12개 파라미터를 13개 목표에 맞춤 |
| [ckd_validate.R](ckd_validate.R) · [ckd_validation_anchors.csv](ckd_validation_anchors.csv) | 구조·PK·임상시험·횡단면 점검 44개 |
| [ckd_shiny_app.R](ckd_shiny_app.R) · [ckd_shiny_test.R](ckd_shiny_test.R) | 8탭 Shiny 대시보드와 출력 82개 렌더링 테스트 |
| [ckd_references.md](ckd_references.md) | 참고문헌 61편 (모두 PubMed로 확인) |
| [ckd_validation_report.md](ckd_validation_report.md) | 2026-12-15 검증 보고서 |

## ODE 구획 (34)

- **PK (12):** 라미프릴→라미프릴라트 (CL은 eGFR에 비례), 로사르탄→EXP3174, 피네레논 + MR
  효과 구획, 다파글리플로진, 에포에틴 SC 저장소, 록사두스타트
- **RAAS·혈압·K (4):** 레닌 활성, 알도스테론, 수축기 혈압, 혈청 칼륨
- **신장 (6):** 네프론 분율 N, 단일 네프론 GFR H, UACR, 대식세포, TGF-β, 간질 섬유화
- **CKD-MBD (6):** 인, FGF23, PTH, 칼시트리올, 신장 클로토, 관상동맥 석회화
- **빈혈 (4):** EPO, 헵시딘, 적혈구 성숙 파이프라인, 헤모글로빈
- **심장·계수기 (2):** 좌심실 질량 지수, eGFR < 15 누적 일수

eGFR = 100 × N × H. 건강한 신장(N = 1, 당뇨 없음, SBP 120)은 모든 미분값이 0인 정확한
고정점이고, 환자 기저선은 진행을 멈춘 상태에서 평형화한 뒤 시작합니다.

## 시나리오 (가상 DKD 환자: 무치료 eGFR 50, UACR 1700 mg/g, SBP 145, T2D)

`Rscript ckd_mrgsolve_model.R`의 10년 결과:

| 시나리오 | 2주 eGFR | 1년 eGFR | 10년 eGFR | 만성 기울기 (/y) | 4개월 UACR | eGFR<15 도달 |
|---|---|---|---|---|---|---|
| 무치료 | 49.7 | 44.1 | 10.4 | −3.90 | 1856 | 8.1년 |
| 라미프릴 10 mg | 46.4 | 41.8 | 15.0 | −3.08 | 1302 | 10.0년 |
| 로사르탄 100 mg | 45.8 | 41.4 | 16.0 | −2.92 | 1208 | > 10년 |
| 라미프릴 + 피네레논 20 mg | 43.6 | 39.9 | 21.0 | −2.20 | 793 | > 10년 |
| 라미프릴 + 다파글리플로진 10 mg | 43.7 | 41.6 | 28.8 | −1.45 | 842 | > 10년 |
| 3제 병용 | 41.0 | 39.3 | 30.7 | −0.98 | 517 | > 10년 |

(만성 기울기는 4개월부터 10년까지의 평균이며, 진행 후반의 감속을 포함합니다.)

## 실행 방법 (Usage)

```bash
Rscript ckd_mrgsolve_model.R                 # 시나리오 표
Rscript ckd_validate.R                       # 44개 점검
Rscript ckd_shiny_test.R                     # Shiny 출력 82개
LC_ALL=C.UTF-8 Rscript -e 'shiny::runApp("ckd_shiny_app.R")'
python3 ../scripts/validate_refs.py ckd_references.md
dot -Tsvg ckd_qsp_model.dot -o ckd_qsp_model.svg
```

Shiny 탭: 1 환자 프로파일 · 2 PK · 3 신장 PD · 4 임상 엔드포인트 · 5 시나리오 비교 ·
6 바이오마커 (CKD-MBD) · 7 빈혈 치료 · 8 임상시험 검증

## 한계 (Limitations)

- 투석·이식은 모델링하지 않습니다. eGFR < 10 이하의 결과는 해석하지 마십시오.
- 칼슘, 철 저장량, 산-염기는 상태변수가 아닙니다. 록사두스타트의 헵시딘 감소는 크게 과소예측됩니다(보고서 §4).
- (kN, wD) 쌍은 식별되지 않습니다. 만성 기울기 목표 4개에 파라미터 5개를 맞췄습니다.
- 다파글리플로진은 1구획(t½ 5.2 h)으로 단순화했습니다. 실제 말단 반감기는 12.9 h이지만, 10 mg에서 SGLT2 억제가 거의 포화되므로 PD에는 영향이 작습니다.

---
*교육·연구용 반정량적 QSP 모델이며, 실제 임상 의사결정에 사용할 수 없습니다.*
