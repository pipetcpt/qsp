# 만성 폐쇄성 폐질환 (Chronic Obstructive Pulmonary Disease, COPD) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 생성·검증된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 호흡기
> **검증 상태: v2 (2026-12-16 재구축) — `copd_validation_check.R` 62/62 통과**

[![COPD QSP Model](copd_qsp.png)](copd_qsp.svg)

## 개요 (Overview)

COPD는 전 세계적으로 약 3억 9,000만 명이 이환된 주요 만성 호흡기 질환이며, 흡연이 가장 흔한 원인이다.
흡연에 의한 산화 스트레스가 ① NF-κB를 통해 IL-8·TNF-α를 유도하여 호중구성 기도 염증을 일으키고,
② α1-antitrypsin의 methionine을 산화시켜 항단백분해 방어를 무너뜨리며,
③ HDAC2를 불활성화시켜 흡입 코르티코스테로이드(ICS)의 전사억제 작용을 무력화한다.
이 세 번째 경로가 이 모델의 핵심이다 — ICS의 호중구 억제 효과는 HDAC2에 의존하므로 현재 흡연자에서 약하지만,
IL-5/호산구 억제 효과는 HDAC2와 무관하므로 보존된다. 따라서 **혈중 호산구 수에 따른 ICS 반응 경사가
모델에 하드코딩되지 않고 기전으로부터 자연히 생성된다.**

## 핵심 병태생리 경로 (Key Pathways)

| 경로 | 핵심 기전 | 모델 상태변수 |
|------|-----------|---------------|
| 산화 스트레스 | 흡연 → ROS → NF-κB 활성화 | `SMK`, `ROS`, `NFKB` |
| 스테로이드 저항성 | ROS → HDAC2 불활성화 → GR 전사억제 실패 | `ROS` → HDAC2 (대수식) |
| 호중구성 염증 | NF-κB → CXCL8 → 호중구 유주 | `IL8`, `TNFA`, `NEUT` |
| 단백분해효소 불균형 | NE·MMP-9 ↑ / α1-AT 산화 불활성화 ↓ | `NE`, `MMP9`, `A1AT` |
| 폐기종 | 단백분해 부하 → 폐포벽 파괴 (비가역) | `EMPH` |
| 2형 염증 | IL-5/ILC2 → 혈중 호산구 | `IL5`, `EOS` |
| 점액 과분비·세균 집락 | MUC5AC ↑ → 세균 부하 ↑ → TLR → NF-κB (악순환) | `MUC`, `BACT` |
| 전신 염증 | IL-8/TNF → CRP·피브리노겐 | `CRP`, `FIB` |
| 폐혈관 질환 | 저산소성 혈관수축 + 모세혈관상 소실 → PVR ↑ → 우심비대 | `PVR`, `RVMI` |
| 급성 악화 | 호중구·호산구·세균·점액 4개 채널의 가중 위험도 | `AE_CUM` |

## 주요 약물 표적 (Drug Targets)

약물은 모두 **수용체 점유율**로 작용한다. 폐내 농도가 아니라 점유율로 모델링한 이유는,
티오트로피움의 24시간 지속시간이 폐 농도가 아니라 M3 수용체 해리 반감기(~27시간)에서 나오기 때문이다.

- **LAMA (티오트로피움 18 µg qd)** — M3 차단 → 기관지 확장 + 점막하선 점액 분비 ↓
- **LABA (살메테롤 50 µg bid)** — β2 자극 → 평활근 이완 + 점액섬모청소 ↑
- **ICS (부데소니드 400 µg bid)** — GR 점유 → (HDAC2 의존) NF-κB 전사억제 + (HDAC2 비의존) IL-5 억제.
  부작용으로 기도 세균 부하를 높여 폐렴 위험을 재현한다.
- **PDE4i (로플루밀라스트 500 µg qd)** — 활성 N-oxide 대사체 포함, cAMP ↑ → NF-κB ↓
- **마크로라이드 (아지트로마이신 250 mg qd)** — 세균 부하 ↓ + 항염증

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [copd_qsp.dot](copd_qsp.dot) | Graphviz 기계론적 지도 소스 (168 노드 / 13 클러스터 / 210 엣지) |
| [copd_qsp.svg](copd_qsp.svg) | SVG 벡터 이미지 |
| [copd_qsp.png](copd_qsp.png) | PNG 이미지 (150 dpi) |
| [copd_mrgsolve_model.R](copd_mrgsolve_model.R) | mrgsolve ODE 모델 (40개 구획 / 10개 치료 시나리오) |
| [copd_validation_check.R](copd_validation_check.R) | 보정 목표를 R에서 직접 검증 (62개 항목) |
| [copd_shiny_app.R](copd_shiny_app.R) | Shiny 대시보드 (8개 탭) |
| [copd_references.md](copd_references.md) | 참고문헌 77편, 전부 NCBI 대조 확인 |
| [copd_validation_report.md](copd_validation_report.md) | 2026-12-16 검증 보고서 (v1 결함 목록 포함) |

## mrgsolve 모델 (ODE Model)

- **40개 ODE 구획**: 산화/항단백분해 3 · NF-κB/사이토카인 3 · 호중구/단백분해효소 3 ·
  2형 염증 2 · 기도/미생물 2 · 전신 염증 2 · 구조와 기능 2 · 폐순환 2 · 악화 1 ·
  약물 PK/수용체 20 (LAMA 4 · LABA 4 · ICS 5 · PDE4i 4 · 마크로라이드 3)
- **10개 시나리오**: 위약 · LAMA · LABA · LAMA+LABA · ICS+LABA · 3제 ·
  3제+로플루밀라스트 · 3제+아지트로마이신 · 금연 단독 · 금연+3제
- **설계 원칙**: 무치료 네트워크는 **정확한 고정점**이다 (1년간 상대 변화 < 1e-6).
  움직이는 것은 설계상 움직이게 만든 것뿐이다 — FEV1 구조 성분, 폐기종, PVR, 우심 질량, 악화 누적.
- **보정**: UPLIFT · TORCH · TRISTAN · ISOLDE · FLAME · POET-COPD · IMPACT · ETHOS ·
  M2-124/125 · Albert 2011 · Lung Health Study. 모델 파일 상단에 목표값과 **미달 항목**을 함께 명시.

```
$ Rscript copd_validation_check.R
62 checks: 62 passed, 0 failed
RESULT: PASS
```

## Shiny 대시보드 (Dashboard)

8개 탭: ① 환자 프로파일 ② 약동학(혈장·폐상피액·수용체 점유율) ③ 폐기능
④ 염증 바이오마커 ⑤ 임상 엔드포인트 ⑥ 구조와 폐순환 ⑦ 시나리오 비교 ⑧ 악화 위험·호산구 경사.
앱은 모델을 따로 복사해 갖지 않고 `copd_mrgsolve_model.R`을 `source()` 하므로 모델과 어긋날 수 없다.

## 실행 방법 (Usage)

```r
# 모델 데모 (10개 시나리오 + 호산구 경사 + 급성 악화 + α1-AT 유전형)
source("copd_mrgsolve_model.R")

# 보정 목표 검증
# Rscript copd_validation_check.R

# 모델 객체만 불러오기
COPD_SOURCE_ONLY <- TRUE; source("copd_mrgsolve_model.R")
out <- copd_run(copd_scenarios()[[6]], list(EOS_SET = 400))

# Shiny 대시보드
shiny::runApp("copd_shiny_app.R")
```
```bash
# 기계론적 지도 렌더링
dot -Tsvg copd_qsp.dot -o copd_qsp.svg
dot -Tpng -Gdpi=150 copd_qsp.dot -o copd_qsp.png
```

필요 패키지: `mrgsolve`, `shiny`, `shinydashboard`, `plotly`, `DT` (+ 데모 그림용 `ggplot2`, `dplyr`).

## 참고문헌 (References)

[copd_references.md](copd_references.md) — 77편, 13개 섹션.
모든 PMID를 2026-12-16에 NCBI에서 재조회하여 제목·제1저자·학술지·연도를 대조했다.

---
*본 모델은 교육·연구 목적의 반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
