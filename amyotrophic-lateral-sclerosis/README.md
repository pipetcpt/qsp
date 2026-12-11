# ALS (Amyotrophic Lateral Sclerosis) — QSP Model v2.0

[![ALS Mechanistic Map](als_qsp_model.png)](als_qsp_model.svg)

> **Validated 2026-12-11** by Claude Code (`claude-opus-5-5`). v1 did not compile and was rebuilt. See [als_validation_report.md](als_validation_report.md): 37/47 checks pass, and every miss is documented.

---

## 개요 (Overview)

**근위축성 측삭경화증 (ALS)**은 상·하위 운동신경원이 진행성으로 소실되는 치명적 신경퇴행성 질환입니다. 증상 발현 후 중앙 생존기간은 20–48개월이며, 대부분 호흡부전으로 사망합니다. 약 90%는 산발성(TDP-43 병리)이고 약 10%는 가족성(C9orf72, SOD1, FUS, TARDBP)입니다.

ALS is a fatal neurodegenerative disease with progressive loss of upper and lower motor neurons. Median survival from symptom onset is 20–48 months, and death is mostly from respiratory failure. About 90 % of cases are sporadic (TDP-43 pathology) and about 10 % familial (C9orf72, SOD1, FUS, TARDBP).

---

## 모델 구조 (Model structure, v2)

**21 ODEs · 시간 단위 day · 9 시나리오 · 47개 검증 항목**

| 구성 | 상태변수 | 내용 |
|---|---|---|
| PK (10) | R_GUT, R_C, R_P · E_C, E_P · T_CSF, T_CNS, T_PL · P_GUT, P_C | 리루졸 경구 2-구획, 에다라본 IV 2-구획, 토퍼센 척수강내(CSF → CNS 조직), 페닐부티레이트 |
| SOD1 (2) | SOD1M, SOD1P | 토퍼센이 mRNA를 분해, 단백질 t½ 25일 (CSF SOD1 바이오마커) |
| 병리 확산 (1) | PATH | TDP-43 또는 변이 SOD1 단백병증의 로지스틱 확산 |
| 스트레스 (4) | GLU, OX, ER, MIC | 흥분독성 · 산화손상 · ER/미토콘드리아 스트레스 · 미세아교세포 |
| 운동단위 (2) | MN_H, MN_S | 건강한 / 변성 중인 운동단위 |
| NfL (2) | NFLC, NFLS | CSF 및 혈청 신경미세섬유 경쇄 |

임상 지표: ALSFRS-R와 FVC는 재신경지배 예비력을 소진한 뒤의 운동단위 기능에서 계산합니다. 사망·기관절개·영구환기(DTP)는 FVC가 환자별 역치 아래로 떨어지는 시점입니다.

### 핵심 수식

```
injury  = KINJ · STR · PATH · MN_H / (MN_H + 0.2)
STR     = (0.65 + 0.20·GLU + 0.15·MIC) · OX · (OX/OX_untreated)^(P_OX−1) · ER^P_ER
          × (0.10 + 0.90·SOD1P^2.5)            (SOD1-ALS only)
ALSFRS-R = 48 · (1 − (1 − x)^2),  x = (MN_H + 0.5·MN_S − 0.05)/(FC − 0.05)
```

### 두 가지 약효 가설 (two drug-effect hypotheses)

에다라본과 PB-TURSO는 양성 시험(MCI186-19, CENTAUR)과 음성 시험(MCI186-16, ADORE, PHOENIX)의 결과가 서로 모순됩니다. 그래서 모델은 두 가설을 모두 담고 있습니다.

| `hyp` | 적합 대상 | 결과 |
|---|---|---|
| `consensus` (기본) | MCI186-16, PHOENIX | MCI186-19와 CENTAUR를 재현하지 못함 |
| `pivotal` | MCI186-19, CENTAUR | ADORE(+7.9점 예측)와 PHOENIX(+7.9점 예측)를 재현하지 못함 |

---

## 검증 결과 요약 (Validation summary)

| 영역 | 관측 | 모델 |
|---|---|---|
| 발병 후 중앙 생존 | 20–48개월 | 23개월 |
| PRO-ACT ALSFRS-R 기울기 | −1.02/월 | −1.14/월 |
| PRO-ACT VC 기울기 | −2.24 %/월 | −2.3 %/월 |
| 혈청 NfL (대조군 대비) | ≈4배 | 4.8배 |
| 리루졸 HR (Cochrane) | 0.80 | 0.81 |
| Bensimon 12개월 생존 (위약/리루졸) | 58 / 74 % | 60 / 68 % |
| 토퍼센 100 mg CSF SOD1 (day 85) | −33 % | −34 % |
| VALOR 빠른 진행군 위약 (28주) | −8.14 | −8.6 |
| VALOR+OLE 조기−지연 시작 (52주) | 3.5 | 3.3 |
| SOD1 A4V형 생존 | 1.2년 | 1.4년 |

미달 항목: 조기 선별 시험의 위약 진행 속도(MCI186-19 −5.0 vs −7.5, CENTAUR −1.15 vs −1.66/월), 증상 전 NfL 상승 시점(30 vs 12개월), 토퍼센의 혈장 NfL 감소폭(비 0.56 vs 0.33). 자세한 내용은 [검증 보고서](als_validation_report.md)를 참조하십시오.

---

## Shiny 대시보드 (8 tabs)

| 탭 | 내용 |
|---|---|
| Patient profile | 유전형·발병 부위·진행 속도 설정, 자연경과(병리 확산 → 운동단위 소실 → ALSFRS-R/FVC) |
| Pharmacokinetics | 리루졸 · 에다라본 · PB · 토퍼센 CNS 노출 |
| PD: stress pathways | GLU · OX · ER · MIC · CSF SOD1 · 총 손상 스트레스 |
| Clinical endpoints | ALSFRS-R · FVC · 운동단위 · DTP까지 기간 |
| Scenario comparison | 단독·병용 요법 비교 (SOD1-ALS에서는 토퍼센 포함) |
| Biomarkers | 혈청/CSF NfL · CSF SOD1 · 변성 flux |
| Virtual trial | MCI186-19 · CENTAUR · VALOR 가상 시험 (관측값과 비교) |
| Validation | `als_calibration.csv` 47개 항목 |

```r
shiny::runApp("amyotrophic-lateral-sclerosis/als_shiny_app.R")   # shiny, mrgsolve, dplyr, ggplot2
source("amyotrophic-lateral-sclerosis/als_mrgsolve_model.R"); main_als()   # scenarios + validation
```

---

## 파일 목록 (Files)

| 파일 | 설명 |
|------|------|
| [als_qsp_model.dot](als_qsp_model.dot) / [.svg](als_qsp_model.svg) / [.png](als_qsp_model.png) | 기계론적 지도 v2.0 (212 노드, 11 클러스터, 억제 = tee) |
| [als_mrgsolve_model.R](als_mrgsolve_model.R) | mrgsolve ODE 모델 v2.0 (21 ODE, 9 시나리오, `als_validate()`) |
| [als_shiny_app.R](als_shiny_app.R) | Shiny 대시보드 (8 탭, 모델 파일을 source) |
| [als_references.md](als_references.md) | 참고문헌 68편 (PubMed 검증 완료) |
| [als_calibration.csv](als_calibration.csv) | 47개 보정·검증 항목 |
| [als_validation_output.txt](als_validation_output.txt) | `main_als()` 실행 출력 |
| [als_validation_report.md](als_validation_report.md) | 2026-12-11 검증 보고서 |

*v1.0 2026-06-21 작성 · v2.0 2026-12-11 재구축 및 검증*
