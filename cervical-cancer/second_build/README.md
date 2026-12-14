# 자궁경부암 (Cervical Cancer) QSP 모델 — 독립 2차 구축 (교차 검증용)

> 이 폴더는 2026-12-14 같은 날 독립적으로 수행된 두 번째 검증 세션의 재구축 모델입니다. 라이브러리의 기본 모델은 상위 폴더 [`../`](../README.md)이며, 두 구축의 비교는 [`cc_validation_report.md`](cc_validation_report.md) §7에 있습니다.

> **분류**: 부인종양학(Gynecologic Oncology) | **약어**: CC | **작성**: 2026-07-01 | **검증·재구축 (v2)**: 2026-12-14 — [검증 보고서](cc_validation_report.md)

[![QSP 기계론적 지도](cc_qsp_model.png)](cc_qsp_model.svg)

---

## 질환 개요

자궁경부암은 전 세계 여성암 4위를 차지하며, 연간 약 66만 명이 진단되고 35만 명이 사망한다(GLOBOCAN 2020). 사실상 모든 증례가 **고위험군 인유두종바이러스(High-risk HPV, 특히 HPV16/18)**의 지속 감염에서 기인하며, 다음의 병태생리적 특징을 갖는다:

- **HPV E6/E7 종양유전자**: E6은 E6AP를 매개로 p53을 유비퀴틴-프로테아좀 경로로 분해시켜 G1 체크포인트를 소실시키고, E7은 pRb에 결합해 E2F를 방출함으로써 세포주기를 통제 불능 상태로 만든다.
- **바이러스 유전체 통합(Integration)**: 에피솜 상태에서 숙주 유전체로 통합되며 E2 억제인자가 소실되어 E6/E7이 과발현된다.
- **CIN 진행 연속체**: CIN1(경도)→CIN2(중등도)→CIN3/CIS(고도/상피내암)를 거쳐 기저막을 침범하는 침윤암으로 진행하며, p16INK4a 과발현이 대리 표지자로 활용된다.
- **선별검사로 예방 가능**: Pap도말세포검사·HPV 병행검사와 HPV 백신 접종으로 발생률을 획기적으로 낮출 수 있는 대표적 예방 가능 암종이다.
- **진단 시 병기 분포**: 선별검사 미비 지역에서는 국소진행성(FIGO IB3-IVA) 상태로 진단되는 경우가 많아 동시화학방사선(CCRT)이 표준치료의 근간이 된다.

### 치료 패러다임 전환

2014년 GOG-240(Tewari, NEJM)이 재발/전이성 질환에서 베바시주맙의 생존 이득을 입증한 이후, 2021년 KEYNOTE-826(Colombo, NEJM)이 PD-L1 CPS≥1 1차 치료에 펨브롤리주맙을 편입시켰고, 2024년 KEYNOTE-A18(Lorusso, Lancet)이 국소진행성 고위험군의 동시화학방사선에 펨브롤리주맙을 추가하여 표준치료 패러다임을 근본적으로 바꾸었다. 2차 이상 재발/전이성 질환에서는 조직인자(Tissue Factor) 표적 항체-약물 접합체 **티소투맙 베도틴**(innovaTV 204/301)이 새로운 치료 축으로 자리잡았다.

---

## 12대 기계론적 서브시스템

| # | 클러스터 | 핵심 구성요소 |
|---|---------|------------|
| **1** | **HPV 종양유전 경로** | HPV16/18 E6/E7, E6AP, p53 분해, pRb-E2F 축, 바이러스 통합, CIN1/2/3, p16INK4a, 텔로머라제 |
| **2** | **세포주기/증식/아폽토시스 회피** | Cyclin E/D1, CDK2/4/6, p21, p27, PIK3CA, AKT/mTOR, BCL-2/BAX, Survivin, 캐스파제 |
| **3** | **종양 미세환경/면역회피** | PD-L1/PD-1, CD8+T, Treg, MDSC, TAM, IDO1, MHC-I 하향조절(E7 매개), T세포 소진 |
| **4** | **혈관신생** | HIF-1α, VEGF-A, VEGFR1/2, 종양 저산소증, 베바시주맙 |
| **5** | **침습/전이/병기** | EMT, MMP-2/9, 림프혈관침범(LVSI), 골반·대동맥주위 림프절, FIGO 2018 병기 |
| **6** | **백금 기반 동시화학방사선 PK/PD** | 시스플라틴(주간 40mg/m²), 백금-DNA 부가물, NER, 방사선 증감 |
| **7** | **방사선치료** | EBRT+근접치료, LQ 모델(α/β=10Gy), TCP, 재산소화, 가속 재증식 |
| **8** | **면역관문억제제 PK/PD** | 펨브롤리주맙, PD-1 수용체 점유, T세포 재활성화, CPS 점수 |
| **9** | **항체-약물 접합체 PK/PD** | 티소투맙 베도틴, 조직인자(TF) 표적, MMAE 방출, 미세소관 붕괴, 방관자 살해 |
| **10** | **임상 엔드포인트/바이오마커** | SCC-Ag, HPV 바이러스 부하, RECIST 1.1, PFS, OS, 병리학적 완전관해 |
| **11** | **선별검사/예방(맥락)** | HPV 백신, Pap/HPV 병행검사, 콜포스코피, LEEP/원추절제술 |
| **12** | **v2 ODE 핵심 상태** | 분할 방사선 LQ, 재증식, 클론원성 세포/TCP, 손상세포, 전이 감수성/내성 클론, 혈관 수용능(Hahnfeldt), CD8·PD-L1, MMAE, 호중구 |

---

## v2 ODE 모델 (37구획, 시간 단위: 일)

v1은 mrgsolve에서 빌드되지 않았고, 수정 후에도 7일 만에 종양이 99.4 % 사라지고 100일째부터 NaN이 되었습니다 ([검증 보고서](cc_validation_report.md) §1). v2는 처음부터 다시 작성했습니다.

| 모듈 | 구획 | 내용 |
|------|------|------|
| 약동학 (14) | `CIS1/CIS2`, `CARB`, `PAC1/PAC2`, `BEV1/BEV2`, `PEM1/PEM2`, `ADC1/ADC2`, `MMAEP`, `MMT`, `ICC` | 양(mg) 기반 2구획 PK (질량 보존), 카보플라틴 Calvert 청소율, 종양 내 MMAE (조직인자 비례), 2차 화학요법 K-PD |
| DNA 손상 (1) | `PTA` | 백금-DNA 부가물 → 세포독성 + 방사선 증감 (α 최대 +28 %) |
| 방사선 (3) | `DR`, `GY`, `REP` | 분할마다 실제 날짜에 투여, 분할당 정확히 αd + βd² (α/β 10 Gy), 저산소 OER 2.5, 3–4주 후 가속 재증식 |
| 종양 (8) | `LL/LLU`, `DL`, `LMS/LMR`, `LMSU/LMRU`, `DM` | ln(생존 부피) — 바닥값(클론원성 세포 1개) 사본과 바닥값 없는 사본 → TCP = exp(−N); 손상세포 제거 (t½ ≈ 20일); 전이 감수성·내성 클론 |
| 혈관 (1) | `KVM` | 전이 병변 혈관 수용능 (Hahnfeldt 1999), 베바시주맙이 자극을 차단 |
| 면역 (2) | `TEF`, `PDL1` | 면역원성 세포사·PD-1 점유로 CD8 증식, 적응성 PD-L1 억제, 작은 병변에 대한 effector:target 이점 |
| 바이오마커 (3) | `VEGFT`, `SCC`, `HPV` | 총/유리 VEGF-A, SCC-Ag, 순환 종양 HPV DNA |
| 독성 (5) | `PROL`, `TR1–3`, `CIRC` | Friberg 호중구 모델 |

가상환자 집단 (팔당 400명, 모든 팔에 같은 환자): RTOG 90-01 유사 LACC, KEYNOTE-A18 고위험 LACC, 재발/전이 1차, 백금 치료 후 2차.

---

## 치료 시나리오 (12개) — v2 결과 (가상환자 400명)

| # | 시나리오 | 근거 | 주요 결과 (모델) | 임상시험 |
|---|---------|------|------------------|----------|
| S1 | 무치료 | 자연 경과 | 1년 PFS 0 % | — |
| S2 | 방사선 단독 (EBRT 45 Gy/25회 + HDR 7 Gy×4) | RTOG 90-01 대조군 | 국소실패 34.5 %, 5년 PFS 46.8 % | 국소실패 35 % |
| S3 | CCRT (주간 시스플라틴 40 mg/m² ×6) | GOG-120 / RTOG 90-01 | 국소실패 13.2 %, 5년 PFS 61.0 % | 18 %; CCCMAC +8 %p |
| S3b/S4b | CCRT ± 펨브롤리주맙 (A18 고위험군) | KEYNOTE-A18 | 24개월 PFS 54.8 → 68.8 %, HR 0.60 | 57 → 68 %, HR 0.70 |
| S5 | CCRT + 14일 치료 중단 | Petereit 1995 | 골반 조절 0.57 %/일 손실 | ~1 %/일 |
| S6 | 유도 카보플라틴+파클리탁셀 주간 ×6 → CCRT | INTERLACE | 5년 PFS +8.5 %p | +9 %p |
| S7 | 파클리탁셀+시스플라틴 | GOG-240 | ORR 30 %, mPFS 6.9개월 | 36 %, 5.9개월 |
| S8 | + 베바시주맙 | GOG-240 | ORR 58.5 %, HR 0.84 | 48 %, HR 0.67 (미달) |
| S9 | + 베바시주맙 + 펨브롤리주맙 | KEYNOTE-826 | 펨브롤리주맙 효과 HR 0.67 (CPS≥1), CPS<1 0.91 | 0.62 |
| S10 | 펨브롤리주맙 단독 2차 | KEYNOTE-158 | ORR 18 %, mPFS 2.1개월 | 14.3 %, 2.1개월 |
| S11 | 티소투맙 베도틴 2 mg/kg q3w | innovaTV 301 | ORR 14 %, mPFS 5.5개월 | 17.8 %, 4.2개월 |
| S12 | 연구자 선택 화학요법 | innovaTV 301 대조군 | ORR 0.5 %, mPFS 2.8개월 | 5.2 %, 2.9개월 |

검증 항목 **48/56 통과** — 전체 표는 [`cc_calibration.csv`](cc_calibration.csv), 미달 8개의 해석은 [검증 보고서](cc_validation_report.md) §3.

---

## Shiny 앱 탭 구성 (8탭)

| 탭 | 내용 |
|----|------|
| **1 Patient profile** | 병기 설정(LACC / R/M 1차 / 2차), 종양 부피·배가시간·방사선 감수성·PD-L1·조직인자·미세전이, 정상상태 기저값 |
| **2 Pharmacokinetics** | 시스플라틴·카보플라틴·파클리탁셀, 베바시주맙·펨브롤리주맙·티소투맙 베도틴, 유리 MMAE, PD-1 점유율 |
| **3 PD / mechanism** | 누적 선량·재증식, 백금-DNA 부가물, CD8·PD-L1, 전이 혈관 수용능 |
| **4 Clinical endpoints** | 국소/전이 부피, 생존 클론원성 세포·TCP, RECIST 최선반응 |
| **5 Scenario comparison** | 같은 환자에서 설정별 모든 요법 비교 |
| **6 Biomarkers** | SCC-Ag, ctHPV DNA, 유리 VEGF-A, 호중구 |
| **7 Virtual trial** | 가상환자 집단 PFS Kaplan–Meier, 팔별 요약 |
| **8 Validation** | 검증 항목 표 (`cc_calibration.csv`) |

---

## QSP 모델 파일

| 구성요소 | 파일 | 사양 |
|---------|------|------|
| 🗺️ 기계론적 지도 (DOT) | [`cc_qsp_model.dot`](cc_qsp_model.dot) | 174 노드, 260 엣지, 12 클러스터 (fdp) |
| 🖼️ 기계론적 지도 (SVG / PNG) | [`cc_qsp_model.svg`](cc_qsp_model.svg) · [`cc_qsp_model.png`](cc_qsp_model.png) | 150 dpi |
| ⚙️ mrgsolve ODE 모델 | [`cc_mrgsolve_model.R`](cc_mrgsolve_model.R) | 37구획 ODE, 12 시나리오, 가상환자 집단 |
| 📊 Shiny 대시보드 | [`cc_shiny_app.R`](cc_shiny_app.R) | 8탭, 모델 파일을 source |
| 📚 참고문헌 | [`cc_references.md`](cc_references.md) | 85개 PubMed 인용, 모두 검증 |
| ✅ 검증 | [`cc_validation.R`](cc_validation.R) · [`cc_validation_output.txt`](cc_validation_output.txt) · [`cc_calibration.csv`](cc_calibration.csv) · [`cc_shiny_test.R`](cc_shiny_test.R) · [`cc_validation_report.md`](cc_validation_report.md) | 48/56 항목, Shiny 172/172 |

---

## 실행 방법

```r
install.packages(c("mrgsolve", "dplyr", "shiny", "shinydashboard", "ggplot2", "tidyr", "DT"))
setwd("cervical-cancer/second_build")
source("cc_mrgsolve_model.R"); cc_main()      # 14개 시나리오 요약 (~1분)
shiny::runApp("cc_shiny_app.R")
```

---

*자궁경부암 QSP 모델 | Cervical Cancer (HPV-driven) QSP | 작성 2026-07-01 · v2 재구축 2026-12-14 | Claude Code Routine*
