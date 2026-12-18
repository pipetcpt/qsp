# 이상지질혈증 (Dyslipidemia, DYSLIP) — QSP 모델

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 내분비·대사
> **모델 버전 v2.0.0 · 2026-12-18 검증 완료** → [dyslip_validation_report.md](dyslip_validation_report.md)

[![DYSLIP QSP Model](dyslip_qsp_model.png)](dyslip_qsp_model.svg)

## 개요 (Overview)

이상지질혈증은 LDL 콜레스테롤 상승, HDL 감소, 중성지방 상승으로 정의되며 죽상동맥경화성
심혈관질환(ASCVD)의 핵심 인과적 위험인자입니다. 이 모델은 간 콜레스테롤 항상성(HMG-CoA
환원효소 · SREBP-2 · LDL 수용체 · PCSK9), 지단백 동역학(VLDL → IDL → LDL, HDL/CETP),
장관 콜레스테롤 흡수와 담즙산 장간 순환, 그리고 여덟 가지 치료제의 PK/PD를 36개 ODE로
기술합니다.

Dyslipidemia is the central causal risk factor for atherosclerotic cardiovascular
disease. This model couples hepatic cholesterol homeostasis, lipoprotein kinetics,
intestinal absorption, the enterohepatic bile-acid loop and the pharmacology of
eight lipid-lowering drugs in 36 ODEs.

## 모델의 중심 되먹임 (The central feedback)

모델의 모든 약물 상호작용은 하나의 되먹임 고리에서 나옵니다.

```
스타틴 / 벰페도산 → 간 콜레스테롤 합성 ↓ ─┐
에제티미브 → 장관 흡수 ↓ ─────────────────┼→ 조절 간 콜레스테롤 풀 ↓
콜레세벨람 → 담즙산 손실 ↑ ───────────────┘        │
                                                  ↓
                                   SREBP-2 = (CHOLH0 / CHOL_HEP)^HILL_SREBP
                                          ↙                 ↘
                              LDL 수용체 ↑              PCSK9 ↑
                                     ↓                      ↓
                              LDL-C ↓              LDL 수용체 분해 ↑ (상쇄)
```

혈장 PCSK9는 **대부분 LDL 수용체에 의해 제거**되므로, 스타틴이 수용체를 2배로 올리면
PCSK9 제거도 함께 빨라져 실제 관찰되는 **+34 %** 상승(Careskey 2008)에 머무릅니다.
남아 있는 이 PCSK9 상승분이 바로 PCSK9 항체와 인클리시란이 제거하는 대상이며,
그래서 두 약물이 스타틴 위에 각각 약 60 %, 50 %를 **추가로** 낮추게 됩니다.

## 파일 (Files)

| 파일 | 설명 |
|------|------|
| [dyslip_qsp_model.dot](dyslip_qsp_model.dot) | Graphviz 기계론적 지도 (217 노드 / 14 클러스터 / 281 엣지) |
| [dyslip_qsp_model.svg](dyslip_qsp_model.svg) · [.png](dyslip_qsp_model.png) | 렌더링된 지도 (PNG 150 dpi) |
| [dyslip_mrgsolve_model.R](dyslip_mrgsolve_model.R) | mrgsolve ODE 모델 v2.0.0 (36 구획 · 10 시나리오) |
| [dyslip_calibration_checks.R](dyslip_calibration_checks.R) | 임상 보정 검증 (결과는 `dyslip_calibration_results.csv`) |
| [dyslip_shiny_app.R](dyslip_shiny_app.R) | Shiny 대시보드 (8 탭, 모델 파일을 `source`) |
| [dyslip_shiny_test.R](dyslip_shiny_test.R) | Shiny 자동 테스트 (`testServer`) |
| [dyslip_references.md](dyslip_references.md) | 참고문헌 78편 (전부 PubMed 대조 검증) |
| [dyslip_validation_report.md](dyslip_validation_report.md) | 2026-12-18 검증 보고서 |

## ODE 구조 (36 compartments, time in hours)

| 묶음 | 상태 |
|------|------|
| 아토르바스타틴 PK (5) | `ATOR_GUT` `ATOR_LIV` `ATOR_C` `ATOR_P` `ATOR_EFF` |
| 로수바스타틴 PK (5) | `ROSU_GUT` `ROSU_LIV` `ROSU_C` `ROSU_P` `ROSU_EFF` |
| 에제티미브 (2) | `EZE_GUT` `EZE_EFF` |
| PCSK9 항체 (3) | `PMAB_SC` `PMAB_C` `PMAB_CX` |
| 인클리시란 (3) | `INCL_SC` `INCL_LIV` `RISC` |
| 벰페도산 (2) | `BEMP_GUT` `BEMP_LIV` |
| 페노피브레이트 · 콜레세벨람 (2) | `FENO_E` `COLE_E` |
| 콜레스테롤 항상성 (4) | `HMGCR` `CHOL_HEP` `CHOL_INT` `BILE` |
| 지단백 (5) | `VLDL_C` `VLDL_TG` `IDL_C` `LDL_C` `HDL_C` |
| 수용체/PCSK9 (2) | `LDLR` `PCSK9` |
| 죽상경화 (3) | `FOAM` `PAV` `LDLYR` |

스타틴은 **장 → 간세포 → 전신** 구조로 기술되어, 혈중 Cmax는 전신 구획이 담당합니다
(아토르바스타틴 절대 생체이용률 12 %). 약효는 간세포가 아니라 **간 효과구획**
(`ATOR_EFF`, `ROSU_EFF`, t½ 14~19 h)이 담당합니다. 간세포 구획 자체는 반감기가 28분이라,
효과구획이 없으면 1일 1회 복용 스타틴의 시간평균 HMG-CoA 환원효소 억제가 거의 사라집니다
(검증 과정에서 발견한 구조적 오류 — 보고서 §4.2 참조).

`$MAIN`은 환자의 기저 LDL-C로부터 **LDL 수용체 기능 배수를 이분법으로 역산**한 뒤
모든 생산 속도를 그에 맞춰 설정합니다. 따라서 무치료 기저선은 근사가 아니라
**대수적으로 정확한 정상상태**이며, 5년 시뮬레이션에서 항상성 상태의 표류는 0 %입니다.
의도적으로 진행하는 상태는 `FOAM`·`PAV`·`LDLYR` 셋뿐입니다.

## 치료 시나리오 (10 scenarios)

① 무치료 · ② 아토르바스타틴 40 mg · ③ 로수바스타틴 20 mg · ④ 스타틴 + 에제티미브 ·
⑤ 스타틴 + 에볼로쿠맙 140 mg Q2W · ⑥ 3제 병합 · ⑦ 스타틴 + 인클리시란(ORION 일정) ·
⑧ 벰페도산 + 에제티미브(스타틴 불내성) · ⑨ 페노피브레이트 145 mg · ⑩ 콜레세벨람 3.75 g

## 보정 근거 (Calibration)

`Rscript dyslip_calibration_checks.R`가 모든 수치를 다시 계산합니다.
훈련 목표와 **보류 목표(held-out)**를 구분해 표시합니다.

| 항목 | 출처 | 목표 |
|------|------|------|
| 아토르바스타틴 10/20/40/80 mg | CURVES (Jones 1998) | −37 / −43 / −49 / −55 % |
| 로수바스타틴 10/20/40 mg | STELLAR (Jones 2003) | −46 / −52 / −55 % |
| 에제티미브 단독 / 추가 | Morrone 2012 | −18.5 % / 추가 −23 % |
| 에제티미브 흡수·합성 변화 | Sudhop 2002 | 흡수 −54 %, 합성 +89 % |
| 스타틴의 PCSK9 상승 | Careskey 2008 | +34 % |
| 에볼로쿠맙 140 Q2W 추가 | LAPLACE-2 · FOURIER | 추가 −59~−64 % |
| 알리로쿠맙 75 Q2W (보류) | ODYSSEY | 추가 −45~−50 % |
| 인클리시란 (ORION 일정) | ORION-10/11 (Ray 2020) | LDL −52 %, PCSK9 −80 % |
| 벰페도산 + 에제티미브 (보류) | Ballantyne 2020 | −36 % |
| 콜레세벨람 3.75 g | Insull 2001 | −16.5 % |
| 페노피브레이트 145 mg | FIELD (Keech 2005) | TG −29~−40 %, HDL +5~10 % |
| 플라크 (PAV) | GLAGOV (Nicholls 2016) | LDL 93 → +0.05 %, LDL 36.6 → −0.95 % /78주 |
| 심혈관 위험 기울기 | CTT (Baigent 2010) | 1 mmol/L 당 RR 0.78 |

## 실행 방법 (Usage)

```bash
Rscript dyslip_mrgsolve_model.R        # 10개 시나리오 + 정상상태 점검
Rscript dyslip_calibration_checks.R    # 임상 보정 검증 표 + CSV
Rscript dyslip_shiny_test.R            # Shiny 자동 테스트
Rscript -e 'shiny::runApp("dyslip_shiny_app.R", port = 8080)'
python3 -I ../scripts/validate_refs.py dyslip_references.md
dot -Tsvg dyslip_qsp_model.dot -o dyslip_qsp_model.svg
dot -Tpng -Gdpi=150 dyslip_qsp_model.dot -o dyslip_qsp_model.png
```

```r
# 모델만 불러와 직접 쓰기
DYSLIP_RUN_SCENARIOS <- FALSE
source("dyslip_mrgsolve_model.R")
out <- dyslip_run(DYSLIP_SCENARIOS[[5]],
                  patient = list(LDL_BL = 160, TG_BL = 180, HDL_BL = 42))
```

필요 패키지: `mrgsolve`, `shiny`, `ggplot2`, `dplyr`, `tidyr`, `DT` (tidyverse 불필요).

## 알려진 한계 (Known limitations)

- Lp(a), 나이아신, 오메가-3는 **지도에는 있으나 ODE에는 없습니다**. 지도의 해당 노드는
  기전 맥락이며 모델 변수가 아닙니다.
- 가상 집단이 없는 단일 환자 모델입니다. 환자 간 변이는 기저값 슬라이더로만 표현됩니다.
- 심혈관 사건은 CTT 기울기를 이용한 상대위험 감소로만 환산되며, 사건 발생을 직접
  시뮬레이션하지 않습니다.
- 그 밖의 미달 항목은 검증 보고서의 "Recorded misses"에 모두 기록되어 있습니다.

---
*본 모델은 교육·연구 목적의 정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
