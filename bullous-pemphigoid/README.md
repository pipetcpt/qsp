# 수포성 유천포창 (Bullous Pemphigoid, BP) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 자동 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 피부

[![BP QSP Model](bp_qsp_model.png)](bp_qsp_model.svg)

## 개요 (Overview)
수포성 유천포창(BP)은 표피-진피 접합부(DEJ)의 BP180(collagen XVII)과 BP230에 대한 자가항체(IgG, IgE)가 표피하 수포를 유발하는 가장 흔한 자가면역 수포 질환입니다. 주로 70세 이상 고령에서 발생하며(유병률 인구 10만 명당 약 20~40명), Th2 편향 면역과 호산구 침윤, 비만세포 활성화, 보체 C5a 매개 호중구 모집이 조직 손상의 핵심입니다. 표준 치료는 전신 코르티코스테로이드이며, 노령 부작용 감소를 위해 독시사이클린+국소 스테로이드, 두필루맙, 오말리주맙, 리툭시맙이 사용됩니다.

## 핵심 병태생리 경로 (Key Pathways)
| 경로 | 핵심 분자/기전 | 임상 결과 |
|------|----------------|-----------|
| Th2 편향 및 B세포 활성화 | IL-4/IL-13 → class switching → IgE/IgG 생성 | 항-BP180/BP230 자가항체 생성 |
| 항-BP180 IgG 보체 활성화 | C1q 활성화 → C3b → C5a 생성 | 호중구·호산구 DEJ 모집 |
| 항-BP180 IgE 비만세포 활성화 | FcεRI 교차결합 → 탈과립 → 히스타민 | 소양증, 두드러기양 전구 병변 |
| 호산구 침윤 | IL-5, eotaxin → 호산구 MBP/ECP 방출 | DEJ 추가 손상, 수포 확대 |
| 단백분해효소 매개 DEJ 손상 | MMP-9, NE → BP180 절단 | 표피하 수포 형성 |
| 장기지속 형질세포 | 골수 LLPC → 지속적 자가항체 생성 | 재발 및 불완전 관해 |

## 주요 약물 표적 (Drug Targets)
- **프레드니솔론 (0.5–1 mg/kg/d, 감량)**: 광범위 항염 → 급속 수포 억제 (Joly 2002, BLISTER)
- **독시사이클린 200 mg/d**: MMP-9·호중구 엘라스타제 억제 — 스테로이드 절약 (BLISTER: 74 % vs 91 %, 중증 이상반응 18 % vs 36 %)
- **두필루맙 (항-IL-4Rα)**: IL-4/IL-13 차단 → Th2·IgE 감소 — 생물학제제 옵션 (여러 사례 보고)
- **국소 클로베타솔 (40 g/d 또는 10–30 g/d)**: 1차 표준 치료 (Joly 2002, 2009)
- **오말리주맙 (항-IgE)**: 유리 IgE 중화 → 비만세포·호산구 활성화 억제 — IgE 고가 BP
- **리툭시맙 (항-CD20)**: B세포·형질세포 고갈 → 자가항체 감소 — 난치성/재발성 BP

## 검증 상태 (Validation status, 2026-12-13)
v1은 컴파일되지 않았고, 패치하면 치료하지 않아도 1년 안에 저절로 낫는 모델이었습니다. v2로 재구축했습니다 — 상세: [bp_validation_report.md](bp_validation_report.md).
v1 did not compile and, once patched, cured itself without treatment. v2 is a rebuild: **38/54 checks** pass on unseen virtual patients (PK 10/10, fitted 8/9, held-out 8/21, falsifiers 5/5); references 63/63 PMID-verified; Shiny 85/85 outputs.

## 모델 구성 파일 (Model Files)
| 파일 | 설명 |
|------|------|
| [bp_qsp_model.dot](bp_qsp_model.dot) / [.svg](bp_qsp_model.svg) / [.png](bp_qsp_model.png) | 기계론적 지도 (169 노드 / 14 클러스터, v2 ODE 클러스터 포함) |
| [bp_mrgsolve_model.R](bp_mrgsolve_model.R) | mrgsolve ODE 모델 v2 (30 상태, 일 단위; 10개 시나리오, 가상 집단) |
| [bp_trials.R](bp_trials.R) | 가상 임상시험: Joly 2002/2009, BLISTER, Bernard 2009, LIBERTY-BP, 난치성 BP의 오말리주맙·리툭시맙 |
| [bp_fit.R](bp_fit.R) · [bp_fit.csv](bp_fit.csv) | 9개 파라미터 보정 (C0–C7) |
| [bp_validation.R](bp_validation.R) · [bp_calibration.csv](bp_calibration.csv) | 54개 검증 항목 |
| [bp_shiny_app.R](bp_shiny_app.R) · [bp_shiny_test.R](bp_shiny_test.R) | Shiny 대시보드 (9개 탭) 및 testServer 검사 |
| [bp_references.md](bp_references.md) | 참고문헌 63편 (모두 PubMed 확인) |

## mrgsolve 모델 v2 (ODE Model)
- **약동학 (13)**: 프레드니솔론(경구, 유전체 효과 구획), 클로베타솔 국소(피부 저장소 + 전신 흡수), 독시사이클린, 두필루맙(2구획 + 표적 매개 소실), 오말리주맙(유리 IgE 결합, 비만세포 FcεRI 결합 IgE), 리툭시맙(2구획, CD20 B세포 제거)
- **질환 (17)**: 자가면역 설정점(관용 회복으로 감소) → 자가반응 구동력(스테로이드가 억제, 중단 시 재확장) → Th2(IL-4/IL-13) · CD20 B세포 · 형질모세포 · 장수명 형질세포 → 항-BP180 IgG(U/mL)·IgE → 혈중 호산구 → 병변 염증(보체–호중구, IgE–비만세포, 호산구 경로) → 신규 수포/일(Hill 4, 독시사이클린 단백분해효소 억제) · BPDAI 미란/수포 · 두드러기 · 가려움 NRS · 누적 스테로이드 · 사망·중증 이상반응 위험
- **보정**: Joly 2002 (질환 조절 91/99 %, 1년 생존 58/76 %), BLISTER (≤3 수포 91/74 %, 중증 이상반응 36/18 %), Bernard 2009 (중단 후 재발 47 %), 두필루맙 트로프 73 mg/L
- **기록된 한계**: 재발 시점이 너무 빠름(0.2 vs 3.2개월), 오말리주맙 효과 과소, 가려움 반응 과대 — 보고서 §4

## Shiny 대시보드 (Dashboard)
환자 프로파일 · 약동학 · 면역 PD · 임상 엔드포인트 · 시나리오 비교 · 바이오마커 · 안전성/생존 · 가상 임상시험 · 보정 결과의 9개 탭. 모델 파일을 직접 `source`합니다.

## 실행 방법 (Usage)
```r
setwd("bullous-pemphigoid")
source("bp_mrgsolve_model.R")                  # mod, dosing helpers, bp_scenarios()
out <- run_bp(bp_scenarios()[["Oral prednisone 0.5 mg/kg, taper"]], end = 365)
source("bp_trials.R"); trial_blister(200)      # virtual BLISTER trial
shiny::runApp("bp_shiny_app.R")
```
```bash
Rscript bp_fit.R > bp_fit_output.txt          # ~7 min (4 cores)
Rscript bp_validation.R > bp_validation_output.txt
dot -Tsvg bp_qsp_model.dot -o bp_qsp_model.svg && dot -Tpng -Gdpi=150 bp_qsp_model.dot -o bp_qsp_model.png
```

## 참고문헌 (References)
자세한 인용은 [bp_references.md](bp_references.md) 참조 (63편, PMID 확인).

---
*본 모델은 교육·연구 목적의 정성적·반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
