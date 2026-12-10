# 급성 췌장염 (AP) — QSP 모델 v2
## Acute Pancreatitis · Quantitative Systems Pharmacology

<p align="center">
  <a href="ap_qsp_model.svg">
    <img src="ap_qsp_model.png" width="900" alt="AP QSP mechanistic map">
  </a><br>
  <sub><a href="ap_qsp_model.svg">전체 해상도 SVG 보기</a> · 161 노드 · 218 간선 · 15 클러스터 (14 기전 + ODE 상태변수)</sub>
</p>

> **2026-12-10 검증 (v1 → v2).** v1은 mrgsolve에서 컴파일되지 않았고(18개 구획이
> `$CAPTURE`에 있음), 고쳐서 돌리면 정상 상태가 없었습니다. 수액을 늘리면 크레아티닌이
> 음수(−0.93 mg/dL)가 되었고, 수액 속도는 괴사·결과에 아무 영향이 없었으며, SOFA가 1에
> 고정되어 모든 시나리오에서 14일 사망률이 약 11 %였습니다. v2는 ODE를 다시 쓰고
> 59개 임상·약동학 목표 중 53개를 재현합니다. 자세한 내용은
> [`ap_validation_report.md`](ap_validation_report.md)와
> [`ap_calibration.csv`](ap_calibration.csv)에 있습니다.

---

## 모델이 표현하는 것

- **손상 개시** — 담석 통과(t½ 12 h)·ERCP(t½ 2 h)로 사라지는 췌장 손상 자극과, 혈청
  중성지방의 Hill 함수로 표현한 지질독성. 중성지방은 금식만으로 t½ 30.6 h로 감소하고
  (Berberich 2019), 인슐린은 이를 가속하며, 혈장교환은 계단식으로 낮춥니다.
- **세엽세포** — 세엽세포 내 트립신 활성화와 SPINK1/CTRC 불활성화. 손상의 35 %가
  트립신 의존적이며(Choi 2009에 보정), 단백분해효소 억제제는 이 부분만 줄입니다.
  손상된 세엽은 회복하거나 괴사하는데, 괴사에는 호중구 또는 **허혈**이 필요하고 허혈은
  MAP·혈장량·헤마토크릿(점도)으로 계산합니다.
- **염증** — DAMP → 대식세포/NF-κB → 호중구, TNF-α, IL-1β, IL-6(절반은 IL-1 의존,
  아나킨라 표적) → IL-10 → 단핵구 HLA-DR 감소(면역마비); IL-6 → 간 급성기 반응 → CRP.
- **순환** — 투과성에 따른 모세혈관 누출, 림프 복귀, 압력-용적 이뇨, 수액·경구 섭취.
  헤마토크릿, MAP, 간질 과잉(수액 과부하), PaO2/FiO2가 출력입니다.
- **장기** — 저관류에 의한 세뇨관 손상, 질량 보존식 크레아티닌과 BUN, 장벽 손상
  (경장영양은 보호, 5일 이상 금식은 점막 위축).
- **감염성 괴사** — 괴사가 성숙(벽형성)해야 세균이 정착하고, 성장은 괴사량에 비례하며
  면역 제거는 벽형성과 HLA-DR 감소로 약해집니다. 진단되면 경험적 항생제, 21일 이후
  step-up 배액 또는 개복 괴사제거술(수술 자체의 2차 타격 포함).
- **결과** — 수정 Marshall 점수(호흡·신장·심혈관), 지속성 장기부전(>48 h),
  개정 Atlanta 중증도, 장기부전 부담·감염성 괴사·연령에 따른 사망 위험.
- **약물 (PK 11 구획)** — 인도메타신 좌약, 옥트레오타이드 SC, 가베크세이트,
  나파모스타트, 울리나스타틴, 메로페넴, 아나킨라 SC, 펜타닐.

## 파일

| 파일 | 내용 |
|------|------|
| [`ap_mrgsolve_model.R`](ap_mrgsolve_model.R) | 42-상태 ODE 모델, 투여 사건 생성기, 16개 참조 시나리오, 가상 집단, `ap_validate()` |
| [`ap_shiny_app.R`](ap_shiny_app.R) | 9-탭 Shiny 앱 (같은 모델 파일을 source) |
| [`ap_calibration.csv`](ap_calibration.csv) | 59개 보정·검증 목표와 모델 값 |
| [`ap_qsp_model.dot`](ap_qsp_model.dot) / [`.svg`](ap_qsp_model.svg) / [`.png`](ap_qsp_model.png) | 기전 지도 |
| [`ap_references.md`](ap_references.md) | 참고문헌 97개 (모두 PubMed 대조 완료) |
| [`ap_validation_report.md`](ap_validation_report.md) | 2026-12-10 검증 보고서 |

```r
source("acute-pancreatitis/ap_mrgsolve_model.R")
mod <- ap_load()
o   <- ap_scenario(mod, "S2")                       # 중증 AP, 중등도 LR
o2  <- ap_run(mod, par = c(list(INS0 = 0.9, SNEC = 1.5), AP_FLUIDS$aggressive),
              reg = list(fen = 6, mer = 72), tend = 24 * 30)
ap_metrics(o2)                                      # 중증도, 괴사, 감염, 사망 위험
ap_validate(mod)                                    # 59개 목표 재계산 (~50 s)
```

## 구조 (42 ODE)

| 블록 | 상태변수 |
|------|----------|
| 손상·세엽 (6) | INS · TG · TRYP · INJ · NEC · HEP |
| 효소 (2) | LIP · AMY |
| 염증 (9) | DAMP · MAC · NEUT · TNF · IL1 · IL6 · IL10 · HLA · CRP |
| 순환·장기 (8) | PERM · VP · VI · LUNG · AKI · CREA · BUN · GUT |
| 감염·결과 (6) | BAC · MAT · INFT · SCT · CUMFL · HAZ |
| 약동학 (11) | INDd · INDc · OCTd · OCTc · GAB · NAF · ULI · MER · AKRd · AKRc · FEN |

시간 단위는 손상 시점부터의 **시간(h)** 입니다. 수액, 영양, 인슐린, 혈장교환, ERCP,
감염 괴사 처치는 파라미터(속도·시각)이고, PK가 있는 약물은 실제 mrgsolve 투여 사건으로
줍니다. 질병이 없으면 모든 상태가 기저값에 정확히 머뭅니다(180일 drift 0).

## 참조 시나리오 (`ap_scenarios`)

| # | 시나리오 |
|---|----------|
| S1 | 경증 간질성 AP, 중등도 LR 1.5 mL/kg/h |
| S2 / S3 | 중증 AP — WATERFALL 중등도 / 적극적 수액 |
| S4 | 중증 AP, 생리식염수 |
| S5 | 중증 AP, 정맥영양만 |
| S6 | 중증 AP + 메로페넴 예방 (Dellinger 2007) |
| S7 / S8 | 감염성 괴사 — step-up 접근 / 1차 개복 괴사제거술 (PANTER) |
| S9 / S10 / S11 | 가베크세이트 4 g/일 · 옥트레오타이드 · 아나킨라(탐색적) |
| S12 / S13 | 고중성지방혈증 AP (TG 3000) — 인슐린 / 혈장교환 |
| S14 / S15 / S16 | 고위험 ERCP — 예방 없음 / 인도메타신 / 나파모스타트 |

## 보정 요약 (53/59)

- 자연경과: 괴사성 12.9 %, 장기부전 15.5 %, 지속성 장기부전 11.5 %, 사망 2.7 %,
  감염성 괴사는 괴사성의 30 %이며 중앙 33일째 진단.
- 바이오마커: 24시간 리파아제 ≥3× ULN 82 %, 정상화 리파아제 9.4일·아밀라아제 4.9일,
  CRP 정점 63 h, 48 h CRP 중증 199 / 경증 70 mg/L, BUN 24 h의 사망 AUC 0.97.
- WATERFALL: 중등도/중증 17.0 % vs 24.3 % (시험 17.3 vs 22.1 %), 수액 과부하
  8.0 % vs 20.2 % (시험 6.3 vs 20.5 %).
- ERCP 후 췌장염: 위약 16.3 % → 인도메타신 9.3 % (Elmunzer 16.9 → 9.2 %),
  나파모스타트 2.3 %·울리나스타틴 3.5 %·가베크세이트 2.3 % (시험 3.3·2.9·2 %).
- 무효 시험 재현: 가베크세이트·옥트레오타이드(확립된 AP), 메로페넴 예방, 조기 경관영양
  (PYTHON), 긴급 ERCP (APEC, RR 0.85).
- **미달 6개**: 지속성 장기부전 후 사망 22 % (목표 25–45 %), 감염성 괴사 사망 45.5 %,
  경증 AP의 3일째 IL-6, 식염수/LR CRP 비, Dellinger 코호트의 감염률, PANTER step-up군
  사망 49 % (시험 19 %). 원인은 검증 보고서 §5 참조.

## Shiny 앱 (9 탭)

환자 프로파일 · PK · 세엽 손상(PD 핵심) · 순환과 장기 · 임상 엔드포인트 · 시나리오 비교 ·
바이오마커 · 가상 집단 · 보정표. 실행:

```bash
Rscript -e 'shiny::runApp("acute-pancreatitis/ap_shiny_app.R")'
```

필요 패키지는 shiny, mrgsolve, dplyr, tidyr, ggplot2 뿐입니다.

## 모델이 하지 않는 것

- 응고/DIC, 저칼슘혈증, 복강내압, 간·중추신경 부전, 승압제·기계환기·신대체요법이 없습니다.
- 손상 강도·괴사 감수성·염증 반응성은 잠재 변수이며 병인은 손상의 시간 경과만 바꿉니다.
- 통증은 보정되지 않은 지표입니다. 아나킨라 효과는 임상 근거가 없는 탐색적 시나리오입니다.

## 면책 (Disclaimer)

교육 및 연구 목적의 반정량적 QSP 모델입니다. 공개 문헌과 임상시험 요약 수치에
보정했으며 개별 환자 자료로 검증되지 않았습니다. **실제 임상 의사결정, 처방,
규제 제출에 사용해서는 안 됩니다.**
