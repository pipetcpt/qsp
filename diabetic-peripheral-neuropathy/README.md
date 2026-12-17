# Diabetic Peripheral Neuropathy (DPN) — QSP Model

> 당뇨병성 말초신경병증의 4중 대사 손상(폴리올·AGE·PKC·헥소사민) → 미세혈관/내막 저관류 → 신경섬유 손상 → 통증·감각저하 →
> 족부궤양으로 이어지는 인과 사슬을 통합한 정량적 시스템 약리학 모델.

> ⚠️ **2026-12-17 검증 결과 v1.0은 폐기되고 v1.1로 재작성되었습니다.** v1.0은 한 번도 실행된 적이 없었고
> (mrgsolve 파싱 실패 → 컴파일 후에도 발산), 모든 질환 구획이 0에서 시작했으며, "무치료" 시나리오조차 혈당이
> 목표치로 떨어지도록 코딩되어 있었습니다. 상세 내역은 [`dpn_validation_report.md`](dpn_validation_report.md).

| 항목 | 값 |
|------|-----|
| 디렉토리 | `diabetic-peripheral-neuropathy/` |
| 약어 | `dpn` |
| 분류 | 만성질환 · 신경/내분비 |
| 모델 버전 | **v1.1** (2026-12-17 검증) |
| ODE 구획 | 28 (약물 PK 11 + 질환/통증 17) |
| 파라미터 | 105 |
| 약물 시나리오 | 13 (`dpn_scenarios.R`) |
| Shiny 탭 | 8 |
| 기계론적 지도 | 147 노드 · 10 클러스터 |
| 참고문헌 | 74편 (PubMed 74/74 검증 완료) |
| 보정 앵커 | 16개 중 15개 충족, 1개 근소 미달 (기록됨) |

## 1. 산출물 (Deliverables)
| 파일 | 설명 |
|------|------|
| [`dpn_qsp_model.dot`](dpn_qsp_model.dot) / [`.svg`](dpn_qsp_model.svg) / [`.png`](dpn_qsp_model.png) | Graphviz 기계론적 지도 |
| [`dpn_mrgsolve_model.R`](dpn_mrgsolve_model.R) | mrgsolve QSP ODE 모델 (v1.1) |
| [`dpn_scenarios.R`](dpn_scenarios.R) | 13개 치료 시나리오 + `dpn_validate()` 보정 검사 |
| [`dpn_shiny_app.R`](dpn_shiny_app.R) | Shiny 대시보드 (8 탭) |
| [`dpn_references.md`](dpn_references.md) | PubMed 인용 74편 |
| [`dpn_validation_report.md`](dpn_validation_report.md) | 2026-12-17 검증 보고서 |

## 2. 병태생리 요약 (Pathophysiology)
1. **고혈당 → 세포내 포도당 축적**: 인슐린 비의존성 신경/슈반/내피세포에서 GLUT1로 유입 → 4가지 손상 경로 동시 활성화.
2. **폴리올 경로**: aldose reductase가 glucose→sorbitol→fructose 환원, NADPH 소모로 GSH 결핍 및 삼투압 스트레스.
3. **AGE/RAGE**: 비효소적 단백질 글리케이션 → RAGE → NF-κB → TNF-α·IL-6·VCAM-1.
4. **PKC-β**: DAG↑ → eNOS↓·ET-1↑·VEGF 이상.
5. **헥소사민**: GFAT를 통해 UDP-GlcNAc 생성 → O-GlcNAc 변형 → GAPDH·PAI-1 조절.
6. **미토콘드리아 과산화물·PARP**: NAD⁺ 고갈로 4 경로가 추가 증폭(Brownlee unified hypothesis).
7. **미세혈관 손상**: vasa nervorum 협착·기저막 비후·내막저혈류 → 내막 저산소증.
8. **신경섬유 손상**: 원위부 die-back, IENFD 감소, NCV 저하, NGF↓, 슈반세포/수초 손상.
9. **통증 기전**: Nav1.7/1.8 과흥분, TRPV1/TRPA1 감작, 척수후각 NMDA·미세아교세포 활성 → 중추 감작, 하행억제 저하.
10. **임상 결과**: 통증 NRS·MNSI·TCNS·BPI 악화, 수면/QoL 손상, 족부궤양 위험.

## 3. 약물 PK/PD (Drug PK/PD) — v1.1 실측 파라미터
| 약물 | 표적 | 모델링 |
|------|------|--------|
| Pregabalin | Cav α2δ-1 → 글루타메이트 방출↓ | V/F 40 L, CL/F 105.6 L/day (eGFR 지수 0.95), EC50 1.1 mg/L, Emax 0.48 |
| Duloxetine | SNRI → 하행 5-HT/NE 억제 강화 | V/F 1640 L, CL/F 2273 L/day, 흡수 지연 0.08일, CYP2D6 계수(PM 0.4 = 노출↑), EC50 0.010 mg/L |
| α-Lipoic acid | ROS 청소·GSH 재생 | 경구 F 0.30 (실제 적용), V/F 45 L, CL/F 1485 L/day, 효과구획 ke0 0.15/day, EC50 0.20 mg/L |
| Epalrestat | Aldose reductase 억제 | V/F 25 L, CL/F 180 L/day, IC50 0.60 mg/L (50 mg TID 기준 ~58% 억제) |
| Capsaicin 8% | TRPV1 defunctionalisation | 효과구획 볼루스, 진폭 0.62, τ 140일 |
| Lidocaine 5% | Nav1.7/1.8 차단 | 효과구획, 진폭 0.20, τ 0.5일 |
| 10 kHz SCS | 척수 후각 억제 | `SCS_ON` 스위치, 통증 drive 0.86 감소 |

> **시간 단위는 '일(day)'입니다.** QD = `ii = 1`, BID = `ii = 0.5`, TID = `ii = 1/3`.
> v1.0 예제가 쓰던 `ii = 12` / `ii = 24`는 12일·24일 간격을 뜻해 모든 PK 시나리오가 약 24배 과소투여였습니다.

## 4. 보정 앵커 (Calibration anchors)
`Rscript -e 'source("dpn_scenarios.R"); dpn_validate()'` 로 재현됩니다.

| 앵커 | 목표 | v1.1 |
|------|------|------|
| 무치료 비복신경 NCV 감소 | 0.4–0.6 m/s/년 | 0.46 |
| 무치료 IENFD 감소 | 0.3–0.9 fibres/mm/년 | 0.33 |
| 기저 통증 NRS (유병 10년) | 6.0–7.0 | 6.50 |
| Pregabalin 600 / 300 mg/일 12주 ΔNRS | −1.3 / −1.1 | −1.26 / −1.05 |
| Duloxetine 60 / 120 mg/일 12주 ΔNRS | −1.2 / −1.3 | −1.17 / −1.32 |
| Capsaicin 8% 패치 12주 ΔNRS | −0.9 | −0.93 |
| 10 kHz SCS 12주 ΔNRS | −3.5 ~ −4.5 | −4.44 |
| ALA 600 mg IV→PO 12주 ΔNRS | −0.5 ~ −1.0 | −0.95 |
| Epalrestat 3년 NCV 감소 | 무치료보다 느림 | 0.34 vs 0.46 |
| 집중 혈당조절 3년 NCV / IENFD 감소 둔화 | 50–60% | **47%** (근소 미달) / 52% |
| Pregabalin Css,avg (600 mg/일) | 5–7 mg/L | 6.66 |
| Duloxetine Css,avg (60 mg/일) | 0.02–0.04 mg/L | 0.0262 |
| 무치료 1년 족부궤양 발생률 | 4–7% | 4.7% |

## 5. 실행 (Usage)
```bash
# 기계론적 지도 렌더링
dot -Tsvg dpn_qsp_model.dot -o dpn_qsp_model.svg
dot -Tpng -Gdpi=150 dpn_qsp_model.dot -o dpn_qsp_model.png
```
```r
install.packages(c("mrgsolve","dplyr","tidyr","ggplot2"))

# 시나리오 + 보정 검사
source("dpn_scenarios.R")
dpn_validate()                                   # 16개 앵커 표
out <- dpn_run("S3 Pregabalin 300 mg BID", days = 365)
plot(out$time, out$NRS, type = "l")

# 직접 사용할 경우 (시간 단위 = 일)
library(mrgsolve)
mod <- mread("dpn_mrgsolve_model.R")
ev  <- ev(amt = 300, ii = 0.5, addl = 729, cmt = "GUT_PG")   # 300 mg BID
out <- mrgsim(mod, events = ev, end = 365, delta = 1)

# Shiny 대시보드
install.packages(c("shiny","shinydashboard","DT","scales"))
shiny::runApp("dpn_shiny_app.R")
```

## 6. 한계 (Limitations)
- 평균 환자 표현형 기준 — 인구 시뮬레이션(가상 환자군)은 추후 확장 필요.
- 자율신경병증(CAN), 통증 없는 대섬유 변형, 운동 요법은 정성적으로만 표현.
- 캡사이신·리도카인 패치는 단순 효과구획으로 추상화 — 국소 약동학은 표현하지 않음.
- 집중 혈당조절의 NCV 둔화 효과가 DCCT 보고치(50–60%)보다 낮은 47%이며, 이는 보정으로 억지로 맞추지 않고 기록해 두었습니다.
- Ruboxistaurin·aminoguanidine 등 3상 실패 약물은 지도에만 남겨 두었고 ODE에는 포함하지 않습니다.
- 모든 파라미터는 문헌·임상시험 평균치 기반의 출발점이며, 실데이터 적합 시 재추정 필요.

## 7. 변경 이력
- **2026-12-17** v1.1 — 정기 검증에서 전면 재작성. 파싱·발산 오류 수정, 자가 초기화, 무치료군 복원,
  일 단위 투여 간격, PK 재구축, 시나리오 13개, 보정 앵커 16개, 참고문헌 74/74 검증.
  ([검증 보고서](dpn_validation_report.md))
- **2026-06-30** v1.0 — 초기 모델 (Claude Code Routine). 실행된 적 없음, 폐기.
