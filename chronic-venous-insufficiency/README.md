# 만성 정맥 부전 (Chronic Venous Insufficiency, CVI) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 자동 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 심혈관
>
> **모델 v2.0 (2026-12-15)** — 정기 검증 세션에서 전면 재구축되었습니다. v1 모델은
> 한 번도 컴파일된 적이 없었고, 네 가지 오류를 수정해 실행해 보니 무치료 환자의
> 삶의 질(CIVIQ-20)이 일주일 만에 55 → 10으로 좋아지고, 압박 치료만으로 직립
> 정맥압이 완전 정상(45 mmHg)으로 돌아갔으며, 펜톡시필린은 궤양 면적을 3% 바꿨습니다.
> Shiny 앱은 ODE 모델을 전혀 호출하지 않았고, 지도는 렌더링에 실패했으며,
> PMID 54개 중 37개가 틀렸습니다. 상세 내용은
> [cvi_validation_report.md](cvi_validation_report.md) 참조.

[![CVI QSP Model](cvi_qsp_model.png)](cvi_qsp_model.svg)

## 개요 (Overview)

만성 정맥 부전은 성인의 약 25~40%가 하지 정맥류를 경험하고 그중 1~2%가 정맥성
궤양으로 진행하는 흔한 혈관질환입니다. 핵심 병태생리는 **판막 기능 부전에 의한
역류성 정맥 고혈압**이며, 여기서 두 갈래가 갈라집니다. 하나는 내피 활성화 →
백혈구 포획 → 사이토카인 → MMP/TIMP 불균형을 거쳐 **판막과 정맥벽을 더 망가뜨리는
느린 되먹임 고리**이고, 다른 하나는 Starling 여과 증가 → 간질 부종 → 모세혈관
주위 섬유소 커프 → 지방피부경화증 → **정맥성 궤양**으로 가는 조직 손상 경로입니다.

치료의 중심은 압박 요법이며, 정맥활성약물(MPFF)·펜톡시필린·설로덱사이드가
보조적으로 궤양 치유를 앞당깁니다. 어느 것도 망가진 판막을 되돌리지는 못합니다.

## 핵심 병태생리 경로 (Key Pathways)

| 경로 | 핵심 기전 | 모델 내 구현 |
|------|-----------|--------------|
| 판막 부전·역류 | 정맥충만지수(VFI) ↑ → 직립 정맥압(AVP) ↑ | `VFI` 구획, AVP는 대수적 Hill 함수 |
| 내피 활성화 | 압력·전단응력 → ICAM-1/VCAM-1 | `ENDO` (자극 = (AVP−25)/40) |
| 백혈구 포획 | 부착 → 활성화 → 단백분해효소 방출 | `WBC`, MPFF가 부착 단계 차단 |
| 사이토카인 | TNF-α·IL-1 복합 | `CYT`, 펜톡시필린이 생성 억제 |
| 기질 리모델링 | MMP/TIMP 불균형 → 정맥벽 파괴 | `MMP` → `VFI` 진행 (느린 고리) |
| Starling 여과 | 모세혈관압 − 조직압 − 교질삼투압 | `IFV`, 림프 배액 포화 |
| 섬유소 커프 | 피브리노겐 누출 → 중합, PAI-1로 용해 저하 | `FIBCUFF`, LMWH·설로덱사이드 작용점 |
| 지방피부경화증 | 만성 염증 → 진피 섬유화 (역치형) | `LDS`, 가파른 Hill 역치 |
| 정맥성 궤양 | 가장자리 전진에 의한 치유 | `ULCER`, `dA/dt = −2√(πA)·v_epi` |
| 삶의 질 | CIVIQ-20 | `QOL`, 임상 상태를 1차로 추종 |

## 주요 약물 표적 (Drug Targets)

- **MPFF (Daflon) 500 mg bid** — 순환 활성체는 디오스메틴(F≈8%, t½ 28 h). 백혈구
  부착과 모세혈관 여과를 줄이고 상피화를 돕습니다. 압박에 더했을 때 6개월 궤양
  치유 RR 1.36 (목표 1.32).
- **펜톡시필린 400 mg tid** — 모체 + M1 활성 모이어티로 모델링. TNF-α 생성을
  억제하고 혈액유변학을 개선합니다. 압박에 더해 RR 1.41, 압박 없이 단독으로는
  RR 2.33 (Cochrane 각각 1.56, 2.25).
- **에녹사파린 4000 IU anti-Xa/일 (피하)** — 모세혈관 주위 섬유소 침착 감소.
  혈전후증후군 사지에 사용.
- **설로덱사이드 500 LSU bid** — PAI-1을 낮춰 국소 섬유소 용해를 회복시킵니다.
- **압박 요법 (계면압 18–40 mmHg)** — 비약물 핵심 치료. AVP는 **10~15%만** 낮추고,
  실제 주작용은 조직압을 올려 모세혈관 여과를 막고 상피화를 직접 촉진하는 것입니다.

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [cvi_qsp_model.dot](cvi_qsp_model.dot) | Graphviz 기계론적 지도 소스 (144 노드 / 249 엣지 / 11 클러스터) |
| [cvi_qsp_model.svg](cvi_qsp_model.svg) | SVG 벡터 이미지 |
| [cvi_qsp_model.png](cvi_qsp_model.png) | PNG 이미지 (150 dpi) |
| [cvi_mrgsolve_model.R](cvi_mrgsolve_model.R) | mrgsolve ODE 모델 (18 구획 / 10개 시나리오 / 39개 검증 항목) |
| [cvi_shiny_app.R](cvi_shiny_app.R) | Shiny 대시보드 (8개 탭, 실제 ODE 모델 구동) |
| [cvi_references.md](cvi_references.md) | 참고문헌 63편, PMID 전부 PubMed로 검증 |
| [cvi_validation_report.md](cvi_validation_report.md) | 2026-12-15 검증 보고서 |

## mrgsolve 모델 (ODE Model)

**18개 구획** — PK 8개(MPFF·펜톡시필린·에녹사파린·설로덱사이드 각 depot/central),
질환 10개(`VFI` 역류, `ENDO` 내피 활성화, `WBC` 백혈구 포획, `CYT` 사이토카인,
`MMP` 기질 리모델링, `FIBCUFF` 섬유소 커프, `IFV` 간질액, `LDS` 지방피부경화증,
`ULCER` 궤양 면적, `QOL` CIVIQ-20).

**설계상 중요한 점**

- 시간 단위는 **일(day)**. AVP는 자세와 압박에 수 초 내 평형이므로 상태가 아니라
  VFI의 대수적 함수입니다.
- 염증 연쇄는 1차 전달의 사슬이라 **무치료 정상 상태가 정확히 압력 자극과 같습니다.**
  `cvi_baseline()`이 초기값을 추측하는 대신 고정점을 직접 풀어 반환하므로,
  무치료 시뮬레이션은 역류의 느린 진행 외에는 움직이지 않습니다.
- 궤양은 1차 감쇠가 아니라 **가장자리 전진 법칙**으로 닫히므로 치유 기간이
  √면적에 비례합니다.
- 결과는 **가상 집단**에서 읽으므로 "치유율"이 결정론적 곡선이 아니라 환자 분율입니다.

**10개 시나리오** — 모두 동일한 기저 환자에서 출발하며, 어떤 시나리오도 약물에
유리하도록 질병 파라미터를 바꾸지 않습니다: (1) C6 궤양 무치료, (2) 압박 단독,
(3) 압박+MPFF, (4) 압박+펜톡시필린, (5) 압박+설로덱사이드, (6) 압박+MPFF+펜톡시필린,
(7) C3 부종 무치료, (8) C3 MPFF 단독, (9) C3 클래스 II 스타킹,
(10) 혈전후증후군 사지에 LMWH+압박.

## Shiny 대시보드 (Dashboard)

8개 탭: (1) 환자 — CEAP 프리셋·VFI·종아리 펌프·궤양 크기·압박 등급 설정과 기저
고정점 표시; (2) 약동학 — 네 약물의 혈장 노출, 초기 3일 확대; (3) 혈역학·부종 —
AVP, 발목둘레, VFI–AVP 곡선, 압박 용량반응; (4) 바이오마커 — 내피·백혈구·사이토카인·
MMP·섬유소 커프; (5) 임상 엔드포인트 — 궤양 면적·VCSS·CIVIQ-20 및 VCSS 구성요소;
(6) 시나리오 비교 — 10개 전략; (7) 가상 임상시험 — 궤양 치유 누적곡선과 위험비;
(8) About.

## 검증 (Validation)

`cvi_run_validation()`이 **39개 중 39개 통과** (보정에 쓰지 않은 held-out 25개 전부 통과).
주요 재현 지표:

| 지표 | 목표 (출처) | 모델 |
|------|------------|------|
| 압박 단독 24주 궤양 완전 치유 | 65% (ESCHAR 2004) | 52.5% |
| 펜톡시필린 + 압박 | RR 1.56 (Jull 2012) | RR 1.41 |
| 펜톡시필린 단독 (압박 없음) | RR 2.25 (Jull 2012) | RR 2.33 |
| MPFF + 압박 (6개월) | RR 1.32 (Coleridge-Smith 2005) | RR 1.36 |
| 압박의 AVP 감소 | 10–20% (Partsch 2003) | 13.3% |
| 정상/C3/C6 AVP | 20–30 / 45–65 / 65–90 mmHg | 26.3 / 55.7 / 74.5 |
| C3/C4/C6 VCSS | 5–9 / 8–13 / 13–20 (Vasquez 2010) | 8.4 / 12.6 / 18.8 |
| 디오스메틴 Cmax, t½ | 0.1–0.3 mg/L, 26–31 h (Garner 2002) | 0.170, 28.1 h |

## 실행 방법 (Usage)

```r
# 모델 + 시나리오 + 전체 검증 수행
Rscript cvi_mrgsolve_model.R

# 라이브러리로만 불러오기 (데모 실행 없이)
options(cvi.load_only = TRUE)
source("cvi_mrgsolve_model.R")
b <- cvi_baseline(vfi = 11, pump = 0.65, ulcer = 6)   # 고정점을 직접 계산
out <- cvi_simulate(b, drugs = c("PTX"), p_int = 40, end = 365)
cvi_run_validation()

# Shiny 대시보드
shiny::runApp("cvi_shiny_app.R")
```
```bash
# 기계론적 지도 렌더링 (plain dot으로 동작합니다)
dot -Tsvg cvi_qsp_model.dot -o cvi_qsp_model.svg
dot -Tpng -Gdpi=150 cvi_qsp_model.dot -o cvi_qsp_model.png
```

## 참고문헌 (References)

[cvi_references.md](cvi_references.md) — 63편, 모든 PMID가 PubMed E-utilities로
제목 대조 검증되었습니다.

---
*본 모델은 교육·연구 목적의 정성적·반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
