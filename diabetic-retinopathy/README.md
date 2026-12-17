# 당뇨병성 망막병증 (Diabetic Retinopathy) QSP 모델

> **디렉토리:** `diabetic-retinopathy/` | **약어:** DR | **날짜:** 2026-06-24 · **v2.0 재검증:** 2026-12-17  
> **분류:** 만성질환 / 안과 / 당뇨합병증

---

[![DR QSP 기계론적 지도](dr_qsp_model.png)](dr_qsp_model.svg)

---

## 질환 개요

**당뇨병성 망막병증(Diabetic Retinopathy, DR)**은 당뇨병의 가장 흔한 미세혈관 합병증으로, 전 세계 성인 실명의 주요 원인입니다.

| 항목 | 내용 |
|------|------|
| **유병률** | 전체 당뇨 환자의 약 34.6% (~1억 4,600만 명) |
| **DME** | 성인 노동 연령층 실명의 주원인; 당뇨 환자의 ~7% |
| **PDR 위험** | 중증 NPDR에서 1년 내 ~50%가 PDR로 진행 |
| **전 세계 부담** | 2045년까지 ~2억 2,400만 명 DR 환자 예상 (Teo 2021) |
| **임상 결과 지표** | ETDRS 시력 (글자수), OCT CRT (µm), DR 중증도 단계 |

---

## 주요 병태생리 경로

### 1단계: 과혈당 → 4가지 생화학 경로
| 경로 | 핵심 효소/분자 | 결과 |
|------|--------------|------|
| **폴리올 경로** | 알도스환원효소(AR) | 소르비톨↑, NADPH 고갈, 유사저산소증 |
| **헥소사민 경로** | GFAT, O-GlcNAc | Sp1 당화 → TGF-β, PAI-1 ↑ |
| **PKC 경로** | PKCβ1/β2/δ | VEGF↑, NF-κB↑, eNOS↓, ET-1↑ |
| **AGE-RAGE 경로** | 메틸글리옥살 | 단백질 교차결합, 기저막 비후, NF-κB↑ |

### 2단계: 산화-니트로화 스트레스
- 미토콘드리아 ETC 과부하 → O₂•⁻ 생성 → PARP 활성화 → GAPDH 억제 → 경로 1–4 증폭 피드백
- BH4 고갈 → eNOS 탈결합 → NO 감소 + ONOO⁻ 증가 → 세포자사

### 3단계: VEGF/신생혈관 형성
- HIF-1α(저산소) + NF-κB(염증) → VEGF-A165 과발현
- VEGFR2 신호 → PI3K/AKT(투과성↑) + ERK(증식↑) + PLCγ(PKC)
- Ang2 증가 / Tie-2 탈안정화 → 주피세포 지지 소실 → 혈관 취약

### 4단계: 혈관 구조 병변
| 병변 | 단계 | 기전 |
|------|------|------|
| 미세동맥류 | 초기 NPDR | 주피세포 소실 → 혈관 팽창 |
| 경성 삼출물 | NPDR | 지질 누출 |
| 면화반 | 중증 NPDR | 신경섬유 허혈 |
| IRMA | 중증 NPDR | 모세혈관 폐쇄 → 측부 순환 |
| 신생혈관(NVE/NVD) | PDR | VEGF 구동 혈관신생 |
| 당뇨황반부종(DME) | 모든 단계 | BRB 파괴 → 황반 내 액체 |

---

## 검증 상태 (Validation, 2026-12-17)

**FAIL → PASS (v2.0 재구축).** v1.0은 컴파일되지 않았고(`$CAPTURE`에 구획 나열), 초기조건이 무시되어 모든 시나리오가 HbA1c 0 %·시력 0 글자의 빈 눈에서 시작했으며, 의도한 초기조건을 넣으면 무치료 1년에 주피세포가 전부 소실되고 항-VEGF 치료가 시력을 오히려 28 글자 떨어뜨렸습니다. 참고문헌 57개 중 34개가 PubMed 검증 실패. 상세 내용: [`dr_validation_report.md`](dr_validation_report.md).

v2.0: 22 ODE, 건강한 눈이 정확한 고정점, 당뇨 유병기간 burn-in으로 환자 생성, 37개 임상 기준점 모두 범위 내(그중 17개는 보정에 쓰지 않은 예측), 참고문헌 76/76 검증.

## QSP 모델 파일

| 파일 | 설명 |
|------|------|
| [`dr_qsp_model.dot`](dr_qsp_model.dot) | Graphviz 기계론적 지도 (256 노드, 10 클러스터) |
| [`dr_qsp_model.svg`](dr_qsp_model.svg) | SVG 벡터 이미지 |
| [`dr_qsp_model.png`](dr_qsp_model.png) | PNG 이미지 (150 dpi) |
| [`dr_mrgsolve_model.R`](dr_mrgsolve_model.R) | mrgsolve ODE 모델 v2.0 (22 구획, 12 시나리오) |
| [`dr_calibration_checks.R`](dr_calibration_checks.R) | 37개 임상·PK 기준점 자동 검증 |
| [`dr_shiny_app.R`](dr_shiny_app.R) | Shiny 대시보드 (8탭, mrgsolve 모델 직접 사용) |
| [`dr_references.md`](dr_references.md) | 참고문헌 76개 (전부 PubMed 검증) |
| [`dr_validation_report.md`](dr_validation_report.md) | 2026-12-17 검증 보고서 |

## 모델 사양 (v2.0)

### 구획 (22 ODE, 시간 단위: 일)
| 블록 | 구획 |
|------|------|
| 항-VEGF PK | `DRUG_VIT`, `DRUG_PLAS`, `DRUG_PER`, `CPLX` (약물-VEGF 복합체) |
| 덱사메타손 임플란트 | `DEX_IMP` → `DEX_REL` → `DEX_VIT` |
| 혈당 | `A1C`, `AGE` (혈당 기억, t½ 5년) |
| 손상 네트워크 | `ROS`, `CYT`, `LEUK`, `ANG2`, `VEGF` (유리 VEGF, pM) |
| 미세혈관 | `PERI` (주피세포 피복), `CAP` (관류 모세혈관 비율) |
| 망막·시력 | `PERM` (BRB 누출), `CST`, `DRV` (VEGF 의존 DRSS), `NV`, `DEF` (비가역 시력손실), `VA` |

### 치료 시나리오 (12)
| 시나리오 | 설명 | 기준 임상시험 |
|---------|------|-------------|
| S0 | 무치료 DME | 레이저/sham 군 |
| S1 | 집중 혈당 조절 (HbA1c 6.5 %) | DCCT |
| S2 | 아플리버셉트 2 mg q4w×5 → q8w | VIVID/VISTA |
| S3 | 라니비주맙 0.5 mg q4w | RISE/RIDE |
| S4 | 파리시맙 6 mg q4w×6 → q8w | YOSEMITE/RHINE |
| S5 | 파리시맙 6 mg q4w×4 → q16w | YOSEMITE/RHINE PTI |
| S6 | 아플리버셉트 + 혈당 조절 | — |
| S7 | 덱사메타손 임플란트 0.7 mg q24w | MEAD |
| S8 | 베바시주맙 1.25 mg q4w | Protocol T |
| S9 | 중증 NPDR: 아플리버셉트 | PANORAMA |
| S10 | PDR: 아플리버셉트 | CLARITY |
| S11 | PDR: 범망막광응고술 | CLARITY / Protocol S |

### 주요 결과 (DME 표현형, 기저 BCVA 62 글자 · CST 500 µm)
| 치료 | ΔBCVA 52주 | ΔCST 52주 |
|------|-----------|-----------|
| 무치료 | −1.0 | −13 µm |
| 아플리버셉트 2q8 | +11.3 | −192 µm |
| 라니비주맙 q4w | +11.3 | −190 µm |
| 파리시맙 q8w | +11.9 | −226 µm |
| 덱사메타손 q24w | +5.8 | −126 µm |
| 베바시주맙 q4w | +8.1 | −130 µm |

### Shiny 대시보드 (8탭)
① 환자 프로파일 · ② 약물 PK · ③ VEGF/Ang-2 · ④ 질환 동인 · ⑤ 임상 엔드포인트 · ⑥ 시나리오 비교 · ⑦ 바이오마커 · ⑧ 보정 기준점

---

## 실행 방법

```bash
dot -Tsvg dr_qsp_model.dot -o dr_qsp_model.svg
dot -Tpng -Gdpi=150 dr_qsp_model.dot -o dr_qsp_model.png
```

```r
install.packages(c("mrgsolve", "dplyr", "tidyr", "ggplot2", "shiny", "shinydashboard", "DT"))
source("dr_mrgsolve_model.R")          # 함수 정의; Rscript로 실행하면 시나리오 요약 출력
source("dr_calibration_checks.R")      # 37개 기준점 PASS/MISS
shiny::runApp("dr_shiny_app.R")
```

---

## 주요 임상시험

| 시험명 | 약물 | 1차 결과 |
|--------|------|---------|
| VIVID/VISTA | 아플리버셉트 2q8 vs 레이저 | +10.7 / +10.7 글자 (52주) |
| YOSEMITE/RHINE | 파리시맙 vs 아플리버셉트 | +10.7–11.8 vs +10.3–10.9 글자 |
| RISE/RIDE | 라니비주맙 0.5 mg | ≥15 글자 개선 39–46 % (24개월) |
| Protocol T | AFL / RBZ / BEV | +13.3 / +11.2 / +9.7 글자 (1년) |
| MEAD | 덱사메타손 임플란트 | 평균 CST −111.6 µm (3년) |
| PANORAMA | 아플리버셉트 (중증 NPDR) | ≥2단계 DRSS 개선 80 % vs 15 % |
| Protocol W | 아플리버셉트 (NPDR) | 2년 PDR 13.5 % vs 33.2 % |
| CLARITY | 아플리버셉트 vs PRP (PDR) | +3.9 글자 차이 |
| DCCT | 집중 혈당 조절 | 망막병증 진행 위험 34–76 % 감소 |

참고문헌 전체: [`dr_references.md`](dr_references.md)
