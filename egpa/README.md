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
- **아자티오프린/메토트렉세이트**: 스테로이드 감량 유지요법

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [egpa_qsp_model.dot](egpa_qsp_model.dot) | Graphviz 기계론적 지도 소스 (168 노드 / 10 클러스터) |
| [egpa_qsp_model.svg](egpa_qsp_model.svg) | SVG 벡터 이미지 (확대 가능) |
| [egpa_qsp_model.png](egpa_qsp_model.png) | PNG 이미지 (150 dpi) |
| [egpa_mrgsolve_model.R](egpa_mrgsolve_model.R) | mrgsolve ODE 모델 v2.0 (31 ODE 상태 / 8 치료 시나리오 / 500명 가상 임상시험) |
| [egpa_shiny_app.R](egpa_shiny_app.R) | Shiny 대시보드 |
| [egpa_references.md](egpa_references.md) | 참고문헌 (75편, PMID 전수 검증) |
| [egpa_validation_report.md](egpa_validation_report.md) | 검증 보고서 (2026-12-18, v1 FAIL → v2 PASS) |

## mrgsolve 모델 (ODE Model) — v2.0

> v1.0(2026-06-19)은 컴파일되지 않았고 한 번도 실행된 적이 없었습니다.
> 2026-12-18 검증에서 전면 재작성되었습니다. 상세 내용은
> [검증 보고서](egpa_validation_report.md) 참조.

- **시간 단위**: 일(day). 약물량 mg, 농도 mg/L(= µg/mL).
- **31개 ODE 상태**: 메폴리주맙·벤랄리주맙·프레드니솔론·사이클로포스파마이드·리툭시맙 PK(13) +
  Th2/ILC2, IL-5, 골수 전구체·혈중·조직 호산구, B세포·형질모세포·ANCA·IgE,
  혈관염 활성도·기도 염증, 심장·신경·신장 기능장애, VDI·누적 스테로이드·누적 재발 위험·고정 FEV1 손실.
- **핵심 구조 3가지**
  1. **IL-5 비의존 호산구 생성 하한**(`F_IL5IND = 0.12`, GM-CSF·IL-3 대리).
     메폴리주맙이 혈중 호산구를 약 85 %만 줄이고 벤랄리주맙(ADCC)이 95 % 이상
     줄이는 이유이며, 이 하한이 없으면 모델은 항IL-5 치료로 완치를 예측합니다.
  2. **혈관염 구동의 3개 축**: 조직 호산구(Hill, 가중치 0.65) · ANCA 호중구 활성화
     (MPO-ANCA 양성에서만, 0.25) · 잔존 Th2/림프구 축(0.10). 항IL-5 약물은 첫 번째
     축에만 작용하므로 MIRRA의 부분적 관해율이 재현됩니다.
  3. **IL-5 중화의 준정상상태(QSS) 처리**. 결합 복합체가 항체 속도로 제거되므로
     총 IL-5는 상승하고 유리 IL-5는 붕괴합니다(관찰과 일치).
- **무치료 정상상태**: 모든 면역 상태가 `kin = kout × baseline` 형태여서 활동성
  질환 상태가 정확한 고정점입니다(1년 상대 drift 2.4 × 10⁻⁷). 손상 적분값만 증가합니다.
- **8개 치료 시나리오**: ① 무치료 ② 프레드니솔론 단독 ③ 메폴리주맙 300 mg q4w
  ④ 벤랄리주맙 30 mg ⑤ 리툭시맙 1 g ×2(ANCA 양성) ⑥ 펄스 사이클로포스파마이드(중증)
  ⑦ 메폴리주맙·ANCA 음성 호산구 표현형 ⑧ 메폴리주맙 중 스테로이드 완전 중단 시도.
- **가상 임상시험**: 6,000명 후보군에서 MIRRA 적격 기준(3 mg/day에서 관해 유지 불가)을
  시뮬레이션으로 적용해 500명 등록, ANCA 양성 31 %로 층화, 반응 적응형 스테로이드
  감량(28일 블록 13회, 재발 시 2단계 증량 후 2블록 유지)으로 3개 군 비교.
- **보정 결과**: 연간 재발률 위약 2.11 / 메폴리주맙 1.12 (발표값 2.27 / 1.14).
  검증 34개 중 27개 통과, falsifier 10개 전부 통과. 미달 항목은 보고서 §6에 기재.

## 실행 방법 (Usage)

```r
library(mrgsolve)
mod <- mread("egpa_mrgsolve_model.R")
out <- mrgsim(mod, end = 365)
plot(out)
# Shiny 대시보드:
shiny::runApp("egpa_shiny_app.R")
```
```bash
# 기계론적 지도 렌더링
dot -Tsvg egpa_qsp_model.dot -o egpa_qsp_model.svg
```

## 참고문헌 (References)

자세한 인용은 [egpa_references.md](egpa_references.md) 참조 (75편, 2026-12-18 기준 PMID 전수 검증).

---
*본 모델은 교육·연구 목적의 정성적·반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
