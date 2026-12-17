# 피부근염 (Dermatomyositis, DM) — QSP 모델

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 자가면역·류마티스
>
> **v2 (2026-12-17).** 검증 과정에서 v1이 철회되었습니다. v1은 한 번도 컴파일된 적이
> 없었고, 컴파일 오류를 고치고 나니 유계해(bounded solution)가 존재하지 않았습니다
> (치료하지 않은 환자의 CK가 28일째 8천만 U/L에 도달하고 3개월째 NaN으로 발산).
> 전체 내역은 [dm_validation_report.md](dm_validation_report.md)를 참조하십시오.
>
> 같은 날 **두 세션이 독립적으로** 이 디렉토리를 검증했고 동일한 v1 진단에
> 도달했습니다. 다른 세션이 추가로 찾아낸 것 — 세 번째 컴파일 오류, 존재하지
> 않는 두 개의 임상시험("CLEAR" 바리시티닙 DM 시험, "ACTSTAR")을 v1이 보정
> 근거로 인용한 것, RIM을 양성 결과처럼 인용한 것 — 은 모두 보고서 §3.5와
> §9에 기록했고, 그쪽의 2구획 바리시티닙 PK를 가져왔습니다.

[![DM QSP Model](dm_qsp_model.png)](dm_qsp_model.svg)

## 이 모델의 구조 (What this model is)

성인 피부근염은 제1형 인터페론 신호가 **서로 다른 두 표적 조직**에 작용해 생기는
질환이며, 이 모델은 그 분리를 중심축으로 삼습니다. 그것이 피부근염을 다른 근염과
다르게 만드는 지점이기 때문입니다.

| 축 | 손상 경로 | 모델에서의 귀결 |
|----|-----------|-----------------|
| **근육** | 자가항체·보체가 근내막 모세혈관에 C5b-9(MAC)을 침착 → 모세혈관 소실 → 근속주위(perifascicular) 허혈 | 허혈성 괴사 항목이 모세혈관 소실에 대해 **역치(Hill)** 를 가집니다. 병변이 균일하지 않고 근속주위에 생기는 이유가 여기서 나옵니다. |
| **피부** | 인터페론이 직접 작용 | CDASI는 효소가 아니라 **ISG 점수**를 따라갑니다. 발진이 스테로이드에 불응하면서도 JAK 억제에는 소실되는 이유가 모델의 **출력**으로 나옵니다. |
| **폐** | 소실 가능한 폐포염 + 사실상 비가역적인 섬유화 | 항-MDA5 스위치는 근육축이 아니라 **이 축**을 움직이고 CK 유출을 낮춥니다. 따라서 MDA5 양성 환자는 임상적 무근증(amyopathic)으로 나오면서도 폐기능을 잃습니다. |

인터페론 **리간드(IFN)** 와 **전달된 신호(ISG)** 가 별개의 상태변수입니다.
글루코코르티코이드는 주로 리간드 생산과 세포 침윤에, 바리시티닙은 오직 JAK1/TYK2
전달에 작용합니다. 두 약물의 엔드포인트 프로파일이 다른 것은 이 구조의 결과이며
어디에도 직접 코딩되어 있지 않습니다.

## 파일 (Model files)

| 파일 | 설명 |
|------|------|
| [dm_qsp_model.dot](dm_qsp_model.dot) | Graphviz 기계론적 지도 소스 (172 노드 / 13 클러스터 / 205 엣지) |
| [dm_qsp_model.svg](dm_qsp_model.svg) · [.png](dm_qsp_model.png) | 렌더링된 지도 (PNG 150 dpi) |
| [dm_mrgsolve_model.R](dm_mrgsolve_model.R) | mrgsolve ODE 모델 (31 구획 / 8 시나리오 / 가상임상시험 엔진) |
| [dm_shiny_app.R](dm_shiny_app.R) | Shiny 대시보드 (8 탭) — 모델 파일을 source 하여 **같은 방정식**을 구동 |
| [dm_validation_check.R](dm_validation_check.R) | 검증 하네스 (66 checks) |
| [dm_validation_results.csv](dm_validation_results.csv) | 검증 결과 표 |
| [dm_validation_report.md](dm_validation_report.md) | 검증 보고서 |
| [dm_references.md](dm_references.md) | 참고문헌 76편, PMID 전수 검증 |

## 구획 (31 compartments)

**PK (14)** PRED_GUT · PRED_C · PRED_P · IVIG_C · IVIG_P · MTX_GUT · MTX_C ·
MTX_PG · RTX_C · RTX_P · BARI_GUT · BARI_C · BARI_P · AUC_PRED

**PD (17)** IFN · ISG · COMP · CAP · BCELL · PLASMA · AAB · CD8 · TREG · TH17 ·
MUS · CK · MMT8 · CDASI · ALV · FIB · FVC

## 치료 시나리오 (8)

1. 자연경과(무치료) 2. 프레드니손 1 mg/kg/d + 10개월 감량 3. + MTX 20 mg/주
4. + IVIG 2 g/kg q4w (ProDERM 용법) 5. + 리툭시맙 1 g ×2 (RIM 용법)
6. + 바리시티닙 4 mg/일 7. 항-MDA5 DM + 3제 8. 항-MDA5 DM + 바리시티닙 구제요법

별도로 `dm_trial_arms()` 가 **ProDERM 위약 / ProDERM IVIG / STIR / RIM** 4개
시험군을 재현합니다. 이 시험들은 표준치료에도 활동성이 남은 환자를 등록했으므로
각 군은 24주 선행치료(lead-in)를 거친 뒤 무작위배정되며, TIS의 기준선은 진단
시점이 아니라 **선행치료 종료 시점의 상태**입니다.

## 주요 보정 결과 (Calibration)

| 항목 | 문헌값 | 모델 |
|------|--------|------|
| 기저 MMT-8 (0–150) | 120.9 (ProDERM) | 120.7 |
| 기저 CK | DM 중앙값 415 U/L (Schiopu) | 464 U/L |
| 기저 CDASI 활성도 | 평균 23.4 (Pandya, n=174) | 23.4 |
| 기저 IFN 점수 (건강인 대비) | 14.6/5.0 ≈ 2.9배 (Baechler) | 2.90 |
| 항-MDA5 기저 FVC | 중앙값 66.8 %pred (Wu 2025) | 69 %pred |
| ProDERM 16주 TIS ≥ 20 | IVIG 79% / 위약 44% | 80% / 38% |
| 프레드니솔론 t½ | 4.11 h (Al-Habet) | 4.9 h |
| 리툭시맙 t½ | 17.3 d (Lioger) | 17.3 d |
| 바리시티닙 말단 t½ | 12–16 h (라벨) | 14.2 h |
| 2 g/kg 후 2주 IgG 상승 | 7.8 g/L (Kuitwaard) | 7.6 g/L |

검증 하네스: **66 PASS · 0 FAIL · 10 NOTE**. NOTE 항목(재현하지 못한 값)은
숨기지 않고 [dm_validation_report.md](dm_validation_report.md) §6에 기록했습니다.

## 실행 (Usage)

```r
# 모델 + 데모 시나리오
source("dm_mrgsolve_model.R")

# 모델 객체만
DM_SOURCE_ONLY <- TRUE
source("dm_mrgsolve_model.R")
mod_dm; dm_scenarios(); dm_run_tis(dm_scenarios()[[4]])

# 가상 임상시험
dm_trial_summary(dm_run_arm(dm_trial_arms()[["ProDERM IVIG 2 g/kg q4w"]], n = 400))

# 대시보드
shiny::runApp("dm_shiny_app.R")
```

```bash
Rscript dm_validation_check.R          # 66 checks
dot -Tsvg dm_qsp_model.dot -o dm_qsp_model.svg
dot -Tpng -Gdpi=150 dm_qsp_model.dot -o dm_qsp_model.png
```

---
*본 모델은 교육·연구 목적의 반정량적 QSP 모델이며, 실제 임상 의사결정에 직접
사용할 수 없습니다.*
