# 만성 림프구성 백혈병 (Chronic Lymphocytic Leukemia, CLL) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 혈액종양

[![CLL QSP Model](cll_qsp_model.png)](cll_qsp_model.svg)

> **검증 상태 / Validation status (2026-12-15, v2):** v1은 컴파일되지 않았습니다.
> 패치 후에도 무치료 질환이 약 10일마다 두 배로 늘었고(문서에는 9.7개월로 기재),
> 6개 치료 시나리오 모두 투약 이벤트가 만들어지지 않았습니다. 참고문헌 44편 중 21편은
> PMID가 틀렸습니다. v2는 중수소 표지로 측정한 생체 내 CLL 세포 동역학을 중심으로 다시
> 만들었고, RESONATE-2 · CLL14 · CLL14 MRD 추적 결과에 보정했습니다.
> 45개 점검 중 40개를 통과했습니다. 미달 5개는 모두 보정에 쓰지 않은(held-out) 점검입니다:
> CLL14 골수 uMRD, CLL14 5·6년 PFS, CAPTIVATE uMRD.
> 자세한 내용은 [cll_validation_report.md](cll_validation_report.md)를 참고하세요.

## 파일

| 파일 | 내용 |
|---|---|
| `cll_mrgsolve_model.R` | mrgsolve 모델 (24 ODE, 시간 단위 day), 투약 헬퍼, 7개 시나리오 |
| `cll_calibrate.R` → `cll_calibrated_params.rds` | 보정 스크립트 (파라미터 하나당 목표 하나) |
| `cll_validate.R` → `cll_validation_results.csv` | 구조·PK·입력·보정·held-out 점검 45개 |
| `cll_validation_anchors.csv` | 각 앵커의 역할(input / fitted / held-out)과 PMID |
| `cll_shiny_app.R`, `cll_shiny_test.R` | 8-탭 Shiny 앱과 testServer 스모크 테스트 (95/95) |
| `cll_qsp_model.dot/.svg/.png` | 기전 지도 (160 노드, 11 클러스터, 212 엣지) |
| `cll_references.md` | 참고문헌 60편 (60/60 PubMed 검증) |

## 모델 구조 (v2)

- **PK**
  - 이브루티닙: 1-구획, CL/F 593 L/h → AUC 708 ng·h/mL.
  - BTK 공유결합 점유: kinact/KI와 BTK 재합성으로 계산.
  - 베네토클락스: 2-구획 (Cmax 2.1 µg/mL, AUC 32.8 µg·h/mL).
  - 오비누투주맙: 2-구획에 종양량에 비례하는 표적 매개 청소율을 더했습니다.
- **질환**
  - 혈액 · 림프절/비장 · 골수의 3개 구획을 둡니다. 각 구획을 BTKi 감수성 클론과 BTKi 내성(C481S/PLCG2) 아클론으로 나눕니다.
  - 탄생률 0.39 %/d, 혈액 사망률 0.18 %/d (Burger 2017), 조직→혈액 이탈 0.8 %/d (Wodarz 2014).
  - 귀소율과 조직 사망률은 무치료 상태가 정확한 균형 성장이 되도록 유도한 값입니다.
- **BTKi**
  - 탄생률 −87 %, 혈액 사망 1.5 %/d, 조직 사망 2.7 %/d, 귀소 차단.
  - 과잉 사망과 귀소 차단은 적응 상태(ADP)에 따라 점차 사라집니다. 4년째 MRD 3.8×10⁻²에 맞췄습니다.
- **베네토클락스 / 오비누투주맙**
  - 베네토클락스는 Emax 살상이며, 환자별 효력은 로그정규 분포입니다. CLL14 uMRD 76 %(<10⁻⁴)와 40 %(<10⁻⁶)에 맞췄습니다.
  - 오비누투주맙은 재생되는 효과세포 풀에 의존하는 ADCC로 살상합니다.
- **숙주**
  - 정상 B세포.
  - Friberg 호중구 사슬: 베네토클락스 호중구감소.
  - 요산 지표(TLS, 정성적 지표).

## 치료 시나리오

| # | 요법 | 근거 |
|---|---|---|
| 1 | 무치료 관찰 | — |
| 2 | 이브루티닙 420 mg 지속 | RESONATE-2 |
| 3 | 베네토클락스 5주 증량 → 400 mg 지속 | M13-982 (Roberts 2016) |
| 4 | 오비누투주맙 6주기 | GAGE / CLL11 일정 |
| 5 | 베네토클락스 + 오비누투주맙 12주기 | CLL14 |
| 6 | 이브루티닙 3주기 → 이브루티닙 + 베네토클락스 12주기 | CAPTIVATE |
| 7 | 베네토클락스 400 mg 첫날부터 (증량 없음, TLS 교육용) | 라벨의 증량 근거 |

## 실행

```bash
Rscript cll_mrgsolve_model.R          # 7개 시나리오 2년 요약
Rscript cll_validate.R                # 45개 점검
LC_ALL=C.UTF-8 Rscript -e 'shiny::runApp("cll_shiny_app.R")'
```

필요 패키지: `mrgsolve`, `dplyr`, `tidyr`, `ggplot2`, `shiny`.

## 한계 (요약)

- 환자 간 변이는 베네토클락스 효력 하나뿐입니다. 그래서 고정기간 요법의 PFS와 병용 uMRD를 과대평가합니다. CLL14 5년 PFS는 모델 95 %, 시험 62.6 %입니다.
- 진행 없는 사망은 모델링하지 않았습니다.
- 요산·TLS 지표는 보정하지 않았습니다.
- 리툭시맙, 아칼라브루티닙, 자누브루티닙은 지도에만 있고 시뮬레이션하지 않습니다.
