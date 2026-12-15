# 만성 자발성 두드러기 (Chronic Spontaneous Urticaria, CSU) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 자동 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 알레르기·면역
>
> **2026-12-15 재검증 완료 (v2)** — v1은 컴파일되지 않았고, 수동으로 고쳐 실행했을 때 모든
> 치료군이 무치료군과 동일했습니다. 전체 재작성 내역은
> [csu_validation_report.md](csu_validation_report.md) 참조.

[![CSU QSP Model](csu_qsp_model.png)](csu_qsp_model.svg)

## 개요 (Overview)

만성 자발성 두드러기(CSU)는 유병률 약 1 %의 만성 피부 질환으로, 뚜렷한 외부 유발 요인 없이
6주 이상 팽진(wheal)·홍반(flare)·소양감이 지속됩니다. 핵심은 피부 비만세포의 자발적 탈과립이며,
두 가지 자가면역 엔도타입이 같은 지점으로 수렴합니다.

- **Type I (자가알레르기)** — 자가항원(IL-24, TPO 등)에 대한 IgE가 FcεRI에 결합한 뒤
  교차결합되어 탈과립을 유발합니다. 오말리주맙에 잘 반응합니다.
- **Type IIb (자가면역)** — IgG anti-FcεRIα / anti-IgE 자가항체가 IgE 없이도 수용체를
  직접 교차결합합니다. 총 IgE가 낮고, 오말리주맙에 느리고 부분적으로만 반응하며
  비반응군의 다수를 차지합니다.

두 경로 모두 FcεRI → BTK → 탈과립으로 이어지고, 히스타민·cysLT/PAF·IL-31이
팽진과 소양감을 일으켜 ISS7 / HSS7 / UAS7로 측정됩니다.

## 핵심 병태생리 경로 (Key Pathways)

| 경로 | 핵심 분자/기전 | 임상 결과 |
|------|----------------|-----------|
| IgE/FcεRI 교차결합 (Type I) | 자가항원-IgE → FcεRI 교차결합 → 탈과립 | 히스타민·PGD2·LTC4 방출 → 팽진·홍반 |
| IgG 자가항체 (Type IIb) | Anti-FcεRIα/anti-IgE IgG → 수용체 직접 교차결합 + 보체 | IgE 비의존 활성화, 항-IgE 치료 저반응 |
| IgE 비의존 경로 | MRGPRX2(substance P), C5a/C3a, PAR1(트롬빈) | 유리 IgE를 완전히 제거해도 남는 잔여 질환 활성 |
| FcεRI 수용체 조절 | 유리 IgE가 FcεRI를 안정화 (반감기 약 7일) | 오말리주맙 반응의 "느린 축" |
| BTK 신호전달 | FcεRI → Syk → **BTK** → PLCγ → Ca²⁺ | 탈과립 핵심 단계 — 리미브루티닙 표적 |
| Type-2 사이토카인 | IL-4/IL-13 → IgE 생산, IL-31 → 소양감 | 두필루맙 표적 (느린 반응) |
| 비히스타민성 소양감 | IL-31 → OSMRβ, cysLT, PAF | 항히스타민제가 없애지 못하는 증상 성분 |

## 주요 약물 표적 (Drug Targets)

- **H1-항히스타민제 (세티리진)**: H1 **수용체** 역효현제입니다. 비만세포 탈과립을 막지
  않으며, 따라서 비히스타민성(cysLT·IL-31) 성분은 그대로 남습니다 — 증상 지표에만
  작용하도록 모델링했습니다. (v1은 항히스타민제가 탈과립을 차단한다고 잘못 구현했습니다.)
- **오말리주맙 (항-IgE)**: 유리 IgE와 1:1 결합 (KD 약 1 nM) → 유리 IgE 수일 내 급감 →
  FcεRI가 자체 교체 속도로 감소. ASTERIA I·II / GLACIAL 근거.
- **리미브루티닙 (BTK 공유결합 억제제)**: 혈중 반감기는 짧지만 점유는 오래 지속 →
  빠른 증상 반응. REMIX-1/2 근거.
- **두필루맙 (항-IL-4Rα)**: Type-2 긴장도 ↓ → IgE·IL-31이 서서히 감소. LIBERTY-CSU CUPID A/B 근거.
- **사이클로스포린**: calcineurin 억제 → 매개체 분비 직접 억제. 항히스타민 불응 중증 CSU.
- **리겔리주맙**: 고친화도 항-IgE. PEARL 3상에서 위약보다는 우월하나 **오말리주맙보다 우월하지 않음** —
  항-IgE 모델이 과도하게 예측하지 않도록 하는 중요한 제약 조건입니다.

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [csu_qsp_model.dot](csu_qsp_model.dot) | Graphviz 기계론적 지도 소스 (179 노드 / 10 클러스터 / 209 엣지) |
| [csu_qsp_model.svg](csu_qsp_model.svg) | SVG 벡터 이미지 (확대 가능) |
| [csu_qsp_model.png](csu_qsp_model.png) | PNG 이미지 (150 dpi) |
| [csu_model_code.R](csu_model_code.R) | **mrgsolve 모델 본체 (26 ODE)** — 아래 두 파일이 이것을 source |
| [csu_mrgsolve_model.R](csu_mrgsolve_model.R) | 시나리오 실행 스크립트 (9개 시나리오 + 검증 체크) |
| [csu_calibrate.R](csu_calibrate.R) | 증상 매핑·집단 분산 보정 (ASTERIA I / REMIX / PEARL) |
| [csu_calibrated_params.R](csu_calibrated_params.R) | 보정 결과 (자동 생성) |
| [csu_shiny_app.R](csu_shiny_app.R) | Shiny 대시보드 (9탭, 모델을 source) |
| [csu_reference_output.txt](csu_reference_output.txt) | 기준 출력 및 검증 체크 결과 |
| [csu_references.md](csu_references.md) | 참고문헌 (60편, 전부 PubMed 대조 확인) |
| [csu_validation_report.md](csu_validation_report.md) | 2026-12-15 검증 보고서 |

## mrgsolve 모델 (ODE Model)

- **구획 구조 (26개)** — 시간 단위는 전부 **시간(hour)**
  - *약물 PK (12개)*: 세티리진 GI·혈장, 오말리주맙 depot·중심·말초, 두필루맙 depot·중심·말초,
    리미브루티닙 GI·혈장, 사이클로스포린 GI·혈장
  - *질환 PD (14개)*: 유리 IgE, IgE-오말리주맙 복합체, FcεRI 밀도, 활성 BTK,
    비만세포 과립 함량, 피부·혈장 히스타민, cysLT/PAF, IL-31, Type-2 긴장도,
    자가반응 구동력, 팽진, 소양감, 혈중 호염기구
- **기저상태**: 모든 초기값을 파라미터로부터 **닫힌 형태로 계산** — `k_remit = 0`이면
  52주 동안 상대 drift < 1e-6의 정확한 고정점입니다.
- **치료 시나리오 (9가지)**: 무치료 / 세티리진 10 mg / 세티리진 40 mg(4배 증량) /
  오말리주맙 150 mg·300 mg q4w / 오말리주맙 24주 후 중단(재발) / 리미브루티닙 25 mg BID /
  두필루맙 300 mg q2w / 사이클로스포린 150 mg BID
- **가상 집단**: 엔도타입, 중증도, 총 IgE, 비히스타민성 소양감 비율, IgE 비의존 구동력 비율,
  자연 관해 속도, 약물 청소율에 개체간 변이를 부여하고 UAS7 ≥ 16 기준으로 선별합니다.
- **임상 보정**: ASTERIA I (PMID 25046337), ASTERIA II (PMID 23432142),
  GLACIAL (PMID 23810097), REMIX-1/2 (PMID 40043237), CUPID A/B (PMID 38431226),
  PEARL-1/2 (PMID 38008109), Hayashi 2007 오말리주맙 PopPK (PMID 17096680),
  Urien 1999 세티리진 PK/PD (PMID 10543317).

## Shiny 대시보드 (Dashboard)

9개 탭: 환자 프로파일 · 약물 PK · IgE & FcεRI · 비만세포와 매개체 ·
임상 엔드포인트 · 시나리오 비교 · 바이오마커 · 가상 집단 · About.
대시보드는 자체 모델 사본을 두지 않고 `csu_model_code.R`을 source 합니다.

## 실행 방법 (Usage)

```bash
# 시나리오 실행 + 검증 체크 (csu_reference_output.txt, csu_scenarios.png 생성)
Rscript csu_mrgsolve_model.R

# 보정 재실행 (csu_calibrated_params.R 갱신)
Rscript csu_calibrate.R

# Shiny 대시보드
Rscript -e 'shiny::runApp("csu_shiny_app.R", port = 8100)'

# 기계론적 지도 렌더링
dot -Tsvg csu_qsp_model.dot -o csu_qsp_model.svg
dot -Tpng -Gdpi=150 csu_qsp_model.dot -o csu_qsp_model.png
```

## 참고문헌 (References)

[csu_references.md](csu_references.md) — 60편, 전부 PubMed E-utilities로 제목 대조 확인
(`python3 ../scripts/validate_refs.py chronic-urticaria/csu_references.md` → 60/60).

---
*본 모델은 교육·연구 목적의 정성적·반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
