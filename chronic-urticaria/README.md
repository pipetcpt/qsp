# 만성 자발성 두드러기 (Chronic Spontaneous Urticaria, CSU) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 자동 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 알레르기·면역
>
> **모델 v2.0 (2026-12-15)** — 정기 검증 세션에서 전면 재구축되었습니다. v1 모델은
> 컴파일된 적이 없었고, 수정 후 실행해 보니 오말리주맙이 UAS7을 0.01점 바꾸고
> 두필루맙은 어디에도 연결되어 있지 않았습니다. 상세 내용은
> [csu_validation_report.md](csu_validation_report.md) 참조.

[![CSU QSP Model](csu_qsp_model.png)](csu_qsp_model.svg)

## 개요 (Overview)

만성 자발성 두드러기(CSU)는 전 세계 유병률 약 1%의 만성 피부질환으로, 명확한 외부 유발
요인 없이 6주 이상 팽진(wheal)·홍반(flare)·소양감이 지속됩니다. 핵심 발병기전은 피부
비만세포의 FcεRI 결합 IgE 또는 자가항체(anti-FcεRI, anti-IgE)에 의한 자발적 활성화로,
히스타민·프로스타글란딘·류코트리엔·IL-31을 방출하여 두드러기 삼극(Wheal·Flare·Itch)을
유도합니다. H1-항히스타민제(1차), 오말리주맙(2차), 두필루맙·레미브루티닙(3차)이 표준
치료 사다리를 구성합니다.

## 핵심 병태생리 경로 (Key Pathways)

| 경로 | 핵심 분자/기전 | 모델 내 구현 |
|------|----------------|--------------|
| IgE/FcεRI 무장 | 유리 IgE → FcεRI 점유 → 자가항원 교차결합 → 탈과립 | `IgEf`·`Rfree`·`Rarm`·`MCact` 구획 |
| IgE 비의존 활성화 | MRGPRX2, 보체, type IIb 자가항체 | `f_ind` = 0.35 (조절 가능) |
| 히스타민 → H1 | 팽진·홍반·소양감 | `Hskin`·`Hplas`, H1 차단 `E_AH` |
| H1 비의존 매개체 | PGD2, LTC4, PAF, 트립타제 | `wO_HSS`·`iO_ISS` 가중치 |
| 제2형 사이토카인 | IL-4/IL-13 → IgE 클래스 전환 + 비만세포 priming | `IL4`·`IL13`, `prime` 항 |
| 신경면역 소양감 | IL-31 → OSMRβ/IL-31RA → C 신경섬유 | `IL31` → `ISS` (H1 비의존) |
| 알라민 | IL-33 → ILC2/비만세포 priming | `IL33` 구획 |
| BTK 신호전달 | FcεRI → BTK → PLCγ → Ca²⁺ → 탈과립 | `BTKocc` (공유결합 점유) |
| 혈액학적 바이오마커 | 호염기구 감소증, 호산구, D-dimer | `Baso`·`Eos`·`Ddim` |
| 자연 관해 | 자가반응성 구동의 완만한 감쇠 | `Drive`, `kremit` |

## 주요 약물 표적 (Drug Targets)

- **H1-항히스타민제 (세티리진)**: H1R 역효현제. 모델에서는 팽진 신호의 55%, 소양감
  신호의 45%만 차단합니다 — 나머지는 H1 비의존 경로이며, 이것이 "항히스타민 불응성"의
  정량적 표현입니다. 4배 증량 시나리오 포함.
- **오말리주맙 (항-IgE)**: 유리 IgE를 격리하여 FcεRI 무장을 감소. 모델은 유리 IgE
  94% 억제, 총 IgE 3.1배 상승, FcεRI 기저 대비 13.6%를 재현합니다.
- **두필루맙 (항-IL-4Rα)**: IL-4/IL-13 신호 차단 → IgE 합성 감소 + IL-31 감소
  (소양감에 직접 작용) + 비만세포 priming 감소. 효과가 24주에 걸쳐 서서히 나타납니다.
- **레미브루티닙 (BTK 억제제)**: 혈장 반감기 1.4시간이지만 공유결합 점유(0.83)가
  유지되므로 효과가 지속됩니다 — 농도가 아니라 점유율로 모델링.
- **사이클로스포린**: 칼시뉴린 억제 → 비만세포·T세포 활성화 차단.

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [csu_qsp_model.dot](csu_qsp_model.dot) | Graphviz 기계론적 지도 소스 (163 노드 / 9 클러스터) |
| [csu_qsp_model.svg](csu_qsp_model.svg) · [csu_qsp_model.png](csu_qsp_model.png) | 렌더링된 지도 (150 dpi) |
| [csu_mrgsolve_model.R](csu_mrgsolve_model.R) | mrgsolve ODE 모델 (30 구획 / 8 시나리오) |
| [csu_shiny_app.R](csu_shiny_app.R) | Shiny 대시보드 (8탭) |
| [csu_validation.R](csu_validation.R) | 자동 검증 스위트 (42개 검사) |
| [csu_validation_report.md](csu_validation_report.md) | 2026-12-15 검증 보고서 |
| [csu_reference_output.txt](csu_reference_output.txt) | 검증 실행 결과 저장본 |
| [csu_scenarios.png](csu_scenarios.png) | 치료 시나리오 요약 그림 |
| [csu_references.md](csu_references.md) | 참고문헌 (60편, 전부 PubMed 대조 검증) |

![Treatment scenarios](csu_scenarios.png)

## mrgsolve 모델 (ODE Model)

**30개 ODE 구획**

- *PK (12)*: 세티리진 GI·중심 / 오말리주맙 SC·중심·말초 / 두필루맙 SC·중심·말초 /
  레미브루티닙 GI·중심 / 사이클로스포린 GI·중심
- *PD (18)*: 유리 IgE, IgE-오말리주맙 복합체, 비점유 FcεRI, 무장 FcεRI, BTK 점유,
  비만세포 활성화, 피부·혈장 히스타민, IL-4, IL-13, IL-31, IL-33, 호염기구,
  호산구, D-dimer, ISS(소양감), HSS(팽진), 질환 구동

**8개 치료 시나리오** — 시나리오 2~8은 4주간 항히스타민제 lead-in 후 무작위배정
시점(t = 0, UAS7 ≈ 31)에서 시험약을 시작합니다. 이는 ASTERIA·GLACIAL·CUPID·REMIX
시험의 등록 중증도와 위약군 설계를 그대로 따른 것입니다.

| # | 시나리오 | 12주 UAS7 | 24주 UAS7 |
|---|----------|-----------|-----------|
| 1 | 무치료 | 27.5 | 21.1 |
| 2 | 세티리진 10 mg QD (= 시험 위약군) | 22.2 | 16.9 |
| 3 | 항히스타민제 4배 증량 40 mg/day | 17.9 | 13.7 |
| 4 | AH + 오말리주맙 150 mg q4w | 10.0 | 8.4 |
| 5 | AH + 오말리주맙 300 mg q4w | 9.3 | 7.9 |
| 6 | AH + 두필루맙 300 mg q2w | 13.7 | 11.4 |
| 7 | AH + 레미브루티닙 25 mg BID | 10.4 | 8.3 |
| 8 | AH + 사이클로스포린 100 mg BID | 12.6 | 9.9 |

**보정 표적과의 일치** (UAS7, 0–42)

| 표적 | 문헌값 | 모델 | 출처 |
|------|--------|------|------|
| 무작위배정 시 기저 | 31.0 | 31.2 | ASTERIA/GLACIAL/CUPID/REMIX 등록기준 |
| 위약 12주 | 23.0 | 22.2 | ASTERIA II (PMID 23432142) |
| 오말리주맙 300 mg 12주 | 9.3 | 9.3 | ASTERIA II (ΔUAS7 −21.7) |
| 오말리주맙 300 mg 24주 | 8.0 | 7.9 | GLACIAL / ASTERIA I |
| 두필루맙 24주 | 10.5 | 11.4 | CUPID A (PMID 38431226) |
| 레미브루티닙 12주 | 10.5 | 10.4 | REMIX-1/2 (PMID 40043237) |
| 사이클로스포린 12주 | 12.0 | 12.6 | PMID 28916431 |

⚠️ **재현하지 못한 표적**: 오말리주맙 **150 mg** 12주 — 문헌 16.4 vs 모델 10.0.
선형 PK를 가진 평균환자 모델에서는 150 mg에서 이미 유리 IgE가 89% 억제되므로
150 mg과 300 mg을 분리할 수 없습니다. 임상에서의 150 vs 300 차이는 기저 IgE
이질성에 기인한 반응자 분율(responder fraction) 효과이며, 개체간 변이를 가진
집단 모델이 필요합니다. 숨기지 않고 기록해 둡니다.

## Shiny 대시보드 (Dashboard)

8개 탭. 모델 코드를 `csu_mrgsolve_model.R`에서 직접 읽어오므로 대시보드와 모델이
서로 어긋날 수 없습니다.

1. **환자 프로파일** — 기저 UAS7·반응, 팽진/소양감 분해
2. **약물 PK** — 항체 2종, 경구약 3종, 공유결합 BTK 점유
3. **IgE & 비만세포** — 유리/총 IgE, FcεRI 발현, 비만세포 활성화, 히스타민
4. **사이토카인 네트워크** — IL-4·IL-13·IL-31·IL-33
5. **임상 엔드포인트** — UAS7, ISS7(소양감)·HSS7(팽진), 조절 기준 UAS7 ≤ 6
6. **시나리오 비교** — 8개 치료 전략 + 엔드포인트 표
7. **바이오마커** — 호염기구, 호산구, D-dimer, 혈장 히스타민
8. **모델 & 참고문헌** — 보정 근거와 알려진 한계

사이드바 슬라이더로 기저 유리 IgE, 질환 중증도, **IgE 비의존 활성화 비율**(항-IgE
비반응자 표현형), 자연 관해 속도를 바꿀 수 있습니다.

## 실행 방법 (Usage)

```r
# 모델 실행 + 엔드포인트 표
Rscript csu_mrgsolve_model.R

# 검증 스위트 (42개 검사, 실패 시 non-zero exit)
Rscript csu_validation.R

# 대시보드
shiny::runApp("csu_shiny_app.R")
```

```bash
# 기계론적 지도 렌더링
dot -Tsvg csu_qsp_model.dot -o csu_qsp_model.svg
dot -Tpng -Gdpi=150 csu_qsp_model.dot -o csu_qsp_model.png

# 참고문헌 PMID 검증
python3 ../scripts/validate_refs.py csu_references.md
```

## 참고문헌 (References)

[csu_references.md](csu_references.md) — 60편, 13개 섹션. 모든 PMID를 PubMed
E-utilities로 조회하여 인용 제목과 대조 검증했습니다 (60/60 통과). v1 참고문헌
목록은 45편 중 34편의 PMID가 무관한 논문을 가리키고 있어 전면 재작성했습니다.

---
*본 모델은 교육·연구 목적의 반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
