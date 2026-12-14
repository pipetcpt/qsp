# 만성 B형 간염 (Chronic Hepatitis B) — 독립 2차 빌드 (cross-check)

> **독립 2차 빌드.** 같은 날 다른 세션이 공식(canonical) v2를 먼저 푸시했습니다([../README.md](../README.md)).
> 이 빌드는 그 결과를 보지 않고 v1에서 따로 다시 만든 것이며, 교차검증용으로 보관합니다. 공식 모델은 변경하지 않았습니다.
> An independent second rebuild written in a parallel run of the validation routine without seeing the
> canonical v2; kept as a cross-check. Report: [chb_validation_report.md](chb_validation_report.md).

[![CHB QSP Model](chb_qsp_model.png)](chb_qsp_model.svg)

## 이 빌드의 특징 (What is different here)

| | 내용 |
|---|---|
| **환자별 정확한 정상상태** | 환자를 설정값(V0, I0, S0, FZ, EA0, E0, X0)으로 정의하고, 감염·생산·면역 상수(BETA, PV, AC, AZ, AE, PHIZ, KAMP, KRP, KX, KPE)를 `$MAIN`에서 **닫힌 형태로 풀어** 그 설정값이 정확한 고정점이 되게 합니다. 무치료 10년 표류 ≤ 0.03 log10. 비감염 간도 두 번째 고정점입니다. |
| **통합 DNA 유래 HBsAg 풀** | HBsAg를 cccDNA 전사분과 통합 DNA 유래 풀 `Z`로 나눕니다. HBeAg 양성에서는 FZ ≈ 0.1, 음성에서는 ≈ 0.6 (Wooddell 2017). 핵산유사체가 HBsAg를 거의 못 낮추는 이유가 구조에서 나옵니다. |
| **가역적 면역 소진** | 소진 `X`는 HBsAg가 구동하고(시그모이드) 회복 가능하며, 모든 살해는 기능적 효과세포 `FE = E(1−X)/(1−XREF)`가 담당합니다. 항원이 줄면 면역이 회복되는 되먹임이 생깁니다. |
| **4개 약물 계열** | ETV, TDF/TAF(간 내 TFV-DP 직접 적재), Peg-IFN(전사 억제·cccDNA 분해·면역 자극을 분리), 전사체 억제제(siRNA q4w 또는 ASO 주 1회). |
| **2단계 보정** | 1단계는 바이러스·면역(`chb_calibrate.R`), 2단계는 섬유화·HCC를 REVEAL 양 극단에만 적합(`chb_calibrate_nh.R`). 중간 계층은 held-out. |
| **적합값 동기화** | `chb_sync_params.R`이 적합 결과를 모델 기본값에 기록하므로, 검증 스크립트는 덮어쓰기 없이 모델 파일 그대로 돌립니다. |

## 검증 결과 (Validation)

**앵커 65개 중 52개 적중, 보정에 쓰지 않은 38개 중 27개 적중.**

| 영역 | 결과 |
|---|---|
| 수치·정상상태 | 9/9 (무치료 10년 표류 ≤ 0.03 log10, 비감염 간 표류 < 1e-6) |
| PK (전부 held-out) | 10/10 (ETV Cmax,ss 3.99 vs 4.2 ng/mL; TFV AUC 2259 vs 2290; TAF 혈장 노출 10 %; Peg-IFN 최저농도 15.5 vs ~16 ng/mL) |
| 바이러스 동역학 | 1/3 (1상·2상 기울기 불일치) |
| 핵산유사체 임상시험 | 15/16 (TDF·TAF 전부 held-out) |
| 페그인터페론 | 7/8 |
| 전사체 억제제 | 2/6 (HBsAg 소실 재현 실패) |
| 자연경과 (REVEAL) | 8/12 (중간 계층 held-out 적중) |
| 치료 중단 | 0/1 |
| 참고문헌 | 57/57 검증 (v1은 55편 중 9편) |
| Shiny | 65/65 출력 렌더 (5개 레지멘, `testServer`) |
| 지도 | 129 노드 / 11 클러스터 / 억제 엣지 43개 |

## 주요 한계 (Documented misses)

- **기능적 완치(HBsAg 소실)를 전혀 재현하지 못합니다** (모든 치료군 0 %). 전사체 억제의 최대 효과가 유한하고
  (정상상태에서 ~92 %), 통합 DNA 풀 `Z`는 도움 역치가 있는 효과세포 살해로만 제거되어 48주에 약 2 log까지만
  줄기 때문입니다. 4~5 log 감소가 필요한 임상 결과를 결정론적 구조로는 넘을 수 없습니다.
- **2상 바이러스 감소가 10배 빠릅니다** (-0.19 vs -0.017 log10/일). 그 결과 5년 치료 후 중단 시 재발이
  34.8 %(실제 ~100 %)에 그칩니다.
- Peg-IFN ALT 정상화 과대평가(76 vs 59 %), 핵산유사체의 HCC 위험 감소 과대평가(RR 0.19 vs 0.53).

전체 목록과 원인 분석은 [chb_validation_report.md](chb_validation_report.md) 4절에 있습니다.

## 파일 (Files)

| 파일 | 설명 |
|---|---|
| [chb_mrgsolve_model.R](chb_mrgsolve_model.R) | 모델(26 구획) + 가상환자 생성기 `chb_vp`/`chb_screen` + 투약 `chb_dose` + 실행 `chb_run` |
| [chb_calibrate.R](chb_calibrate.R) | 1단계 보정 (바이러스·면역) |
| [chb_calibrate_nh.R](chb_calibrate_nh.R) | 2단계 보정 (REVEAL 자연경과) |
| [chb_sync_params.R](chb_sync_params.R) | 적합값을 모델 기본값에 기록 |
| [chb_validate.R](chb_validate.R) | 검증 (출력: `chb_validation_output.txt`, `chb_validation_anchors.csv`) |
| [chb_shiny_app.R](chb_shiny_app.R) / [chb_shiny_test.R](chb_shiny_test.R) | 8탭 대시보드와 `testServer` 점검 |
| [chb_references.md](chb_references.md) | 참고문헌 57편 (전부 PubMed 확인) |
| [chb_validation_report.md](chb_validation_report.md) | v1 결함 목록과 v2 검증 결과 |

```r
source("chb_mrgsolve_model.R")
vp  <- chb_screen(chb_vp(200, "eplus"))
out <- chb_run(vp, chb_dose("ETV", 0, 336), end = 336)
shiny::runApp("chb_shiny_app.R")
```

---
*본 모델은 교육·연구 목적의 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
