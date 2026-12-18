# 호산구 육아종증 다발혈관염 (Eosinophilic GPA, EGPA) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 자동 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 혈관염

[![EGPA QSP Model](egpa_qsp_model.png)](egpa_qsp_model.svg)

## 개요 (Overview)

호산구 육아종증 다발혈관염(EGPA, 구 Churg-Strauss 증후군)은 천식·호산구증가증·소혈관 육아종성 염증을 3대 특징으로 하는 희귀 ANCA 연관 혈관염으로, 연간 발생률은 100만 명당 약 0.5~3명입니다. 병인은 IL-5 매개 호산구 과증식과 Th2 편향 면역 반응, 일부 환자에서 ANCA(MPO) 양성 소혈관염이 복합됩니다. 활동성 장기 손상(심장·신경·신장)이 없는 경증은 스테로이드 단독으로, 중등증 이상 또는 스테로이드 의존성은 메폴리주맙(항IL-5)이 표준 치료입니다.

## 핵심 병태생리 경로 (Key Pathways)

| 경로 | 핵심 분자/기전 | 임상 결과 |
|------|----------------|-----------|
| IL-5 경로 | IL-5 → 호산구 골수 성숙·혈중 유입·조직 침윤 | 혈중 호산구 수 급증 |
| Th2 편향 면역 | IL-4, IL-13 과발현 → IgE 생성, 점막 염증 | 천식 악화, 비용종 |
| 호산구 조직 손상 | ECP, MBP, EPO 방출 → 혈관·심근·신경 독성 | 심근염, 말초신경병 |
| ANCA(MPO) 경로 | anti-MPO ANCA → 호중구 활성화 → 소혈관 염증 | 사구체신염, 폐포출혈 |
| 육아종 형성 | 대식세포·거대세포 → 혈관 주위 육아종 | 장기 기능 손상 |
| 천식 기도 염증 | 호산구·비만세포·IgE → 기관지 과반응성 | FEV1 저하, 천식 발작 |
| 심장 침범 | 호산구성 심근염·심내막염(Löffler) | 심부전, 부정맥 위험 |

## 주요 약물 표적 (Drug Targets)

- **프레드니솔론(전신 코르티코스테로이드)**: 광범위 면역억제, 호산구 세포사 유도
- **메폴리주맙(Mepolizumab)**: 항IL-5 단일클론항체 → 호산구 감소, MIRRA 시험에서 관해율 향상
- **벤랄리주맙(Benralizumab)**: 항IL-5Rα → 호산구·호염기구 직접 고갈 (NK세포 ADCC 기전)
- **리툭시맙**: ANCA 양성 중증 EGPA에서 B세포 고갈
- **사이클로포스파마이드**: FFS ≥ 1 중증 EGPA 관해유도 (림프구 살상)
- (아자티오프린/메토트렉세이트 유지요법은 v2.0 모델에 포함되지 않음 — CHUSPAN 2에서 아자티오프린 추가 이득 없음)

> **2026-12-18 재검증 (v1.0 → v2.0):** v1.0은 컴파일조차 되지 않았고(`IL5_0`·`ANCA_0` 이름 충돌), 강제로 실행하면 무치료 호산구가 1주 만에 5,000 → 35,000/µL로 폭주했으며 단위 오류 때문에 프레드니솔론이 사실상 효과가 없었습니다. v2.0은 33-ODE 전면 재구축입니다. 상세: [egpa_validation_report.md](egpa_validation_report.md)

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [egpa_qsp_model.dot](egpa_qsp_model.dot) | Graphviz 기계론적 지도 소스 v2.0 (186 노드 / 14 클러스터, ODE 상태 표시) |
| [egpa_qsp_model.svg](egpa_qsp_model.svg) | SVG 벡터 이미지 (확대 가능) |
| [egpa_qsp_model.png](egpa_qsp_model.png) | PNG 이미지 (150 dpi) |
| [egpa_mrgsolve_model.R](egpa_mrgsolve_model.R) | mrgsolve ODE 모델 v2.0 (33 구획, 시간 단위 = 일, 12 치료 시나리오, 가상 환자군) |
| [egpa_shiny_app.R](egpa_shiny_app.R) | Shiny 대시보드 (7개 탭, 모델 파일을 직접 source) |
| [egpa_shiny_test.R](egpa_shiny_test.R) | Shiny 헤드리스 테스트 (5개 입력 상태 × 18 출력) |
| [egpa_validation_checks.R](egpa_validation_checks.R) | 검증 스위트 38개 (구조 5 · 입력 3 · 보정 6 · 독립 24) → `egpa_calibration_results.csv` |
| [egpa_validation_report.md](egpa_validation_report.md) | 2026-12-18 검증 보고서 (v1 → v2) |
| [egpa_references.md](egpa_references.md) | 참고문헌 71편 (PubMed 검증 완료) |

## mrgsolve 모델 v2.0 (ODE Model)

- **구조**: 메폴리주맙(SC·중심·말초, 유리 IL-5 준평형 결합) · 벤랄리주맙(SC·중심·말초, IL-5Rα ADCC) · 프레드니손 일일 용량 상태 + 프레드니솔론 + 효과구획 + 재발 플래그 · 사이클로포스파마이드 · 리툭시맙(2구획) / Th2·ILC2 활성, 총 IL-5, 골수 호산구 2단계, 혈중·조직 호산구, 혈관염 염증, 기도 염증, B세포 전구체·B세포·형질모세포·MPO-ANCA, IgE, 신경병증·심근염·심근섬유화·신손상, 누적 스테로이드, 악화 유발인자, 활동기 분율
- **무치료 정상상태**: 모든 PD 상태를 `$MAIN`에서 대수적 고정점으로 계산 (5년 drift 1e-10)
- **스테로이드 감량**: BVAS 0이면 감량, 재발(BVAS ≥ 3)이면 구제 용량으로 증량하는 피드백 제어기 → MIRRA/MANDARA의 연구자 주도 감량 재현
- **가상 환자군**: 신규 진단 → 1 mg/kg 1년 표준치료 → 7.5–50 mg/d 유지 환자만 등록 (재발/불응성 EGPA)
- **보정**: MIRRA 관해 32 % vs 3 %, Smith 2011 IC50/Imax, CHUSPAN 관해 93 %, Thiel 2017 B세포 재생. 독립 검증: MIRRA 부차 지표, MANDARA, REOVAS, Laviolette 2013, Chia 2019, Bettiol 2022, Kim 2010
- **알려진 한계**: 연간 재발률 절대값 과소예측(위약 0.56 vs 2.27), 메폴리주맙 무관해 60 % vs 47 %, 벤랄리주맙과 메폴리주맙의 스테로이드 중단율 차이 재현 불가

## Shiny 대시보드 (Dashboard)

7개 탭: ① 환자 프로파일, ② PK(스테로이드·사이클로포스파마이드·단클론항체), ③ 호산구·IL-5 PD, ④ 임상 엔드포인트(BVAS·관해·FEV1·LVEF·eGFR·신경병증·VDI), ⑤ 12개 시나리오 비교, ⑥ 바이오마커(ANCA·B세포·IgE·염증 상태), ⑦ 가상 임상시험(MIRRA 설계) 및 보정표.

## 실행 방법 (Usage)

```r
source("egpa_mrgsolve_model.R")
mod <- egpa_model()
out <- run_scenario(mod, SCENARIOS[["4. Prednisone + mepolizumab 300 mg q4w"]], 728, pheno = PHENOTYPES[[1]])
# 가상 MIRRA 시험
pop <- egpa_vpop(1000); summarise_trial(trial_endpoints(sim_trial(mod, pop, "mepo300")))
# Shiny 대시보드:
shiny::runApp("egpa_shiny_app.R")
```
```bash
Rscript egpa_validation_checks.R   # 검증 스위트
Rscript egpa_shiny_test.R          # 대시보드 헤드리스 테스트
dot -Tsvg egpa_qsp_model.dot -o egpa_qsp_model.svg
dot -Tpng -Gdpi=150 egpa_qsp_model.dot -o egpa_qsp_model.png
```

## 참고문헌 (References)

자세한 인용은 [egpa_references.md](egpa_references.md) 참조 (71편, 2026-12-18 PubMed 검증).

---
*본 모델은 교육·연구 목적의 반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
