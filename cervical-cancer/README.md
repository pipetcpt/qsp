# 자궁경부암 (Cervical Cancer) QSP 모델

> **분류**: 부인종양학(Gynecologic Oncology) | **약어**: CC | **날짜**: 2026-07-01 · **v2 재구축·검증 2026-12-14** ([검증 보고서](cc_validation_report.md))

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

## 11대 기계론적 서브시스템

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

---

## v2 (2026-12-14) — 왜 다시 만들었나

v1은 R에서 **컴파일되지 않았습니다** ($CMT와 $INIT에 구획 이중 선언, `SCCAg_0` 등 파라미터 이름이 초기값 이름과 충돌, $ODE 안에서 상태변수에 대입). 이를 고쳐 돌려 보면 시간당 PK 상수를 일 단위 시계로 사용했고, 방사선이 730일 내내 "켜진" 상태였으며, CCRT에서 종양이 1e-15 cm³로 붕괴한 뒤 NaN이 되었고, 1차 화학+베바시주맙+펨브롤리주맙 군에서 종양이 40 → 1,165 cm³로 자랐습니다. SCC-Ag 반감기(2.8일)도 문헌값(2.2시간)과 달랐고 참고문헌 63개 중 24개의 PMID가 틀렸습니다. v2는 처음부터 다시 작성했고 자세한 내용은 [cc_validation_report.md](cc_validation_report.md)에 있습니다.

## 25구획 ODE 모델 (시간 단위: 일, 종양 단위: cm³)

| # | 구획 | 설명 |
|---|------|------|
| 1–2 | `CIS`, `ADD` | 유리(초여과성) 시스플라틴 (t½ ≈ 24분) · Pt-DNA 부가물 (복구 t½ ≈ 2일) |
| 3–4 | `PAC1`, `PAC2` | 파클리탁셀 2구획 (175 mg/m² 3시간, AUC ≈ 15 mg·h/L) |
| 5–6 | `BEV1`, `BEV2` | 베바시주맙 2구획 (Lu 2008, t½ ≈ 20일) |
| 7–8 | `PEM1`, `PEM2` | 펨브롤리주맙 2구획 (Ahamadi 2017) → 종양 PD-1 점유율 |
| 9–11 | `ADC1`, `ADC2`, `MMAE` | 티소투맙 베도틴 2구획 (Gibiansky 2022, t½ ≈ 4일) + 종양내 MMAE 지연 구획 (t½ 2.56일) |
| 12 | `ICX` | 2차 연구자 선택 화학요법 (토포테칸·비노렐빈 등, 일반화) |
| 13–16 | `RTX`, `FXD`, `CUMD`, `REG` | 방사선: 분할선량 전달, 분할 내 미복구 선량 (Lea–Catcheside, 복구 t½ 1.5 h), 누적 선량, 가속 재증식 신호 (개시 ≈ 19일) |
| 17–20 | `AS`, `AR`, `AD`, `OB` | 화학 감수성 생존세포 · 화학 내성 클론 · 치사 손상(사멸 중) 세포 · 잠재 원격 미세전이 |
| 21 | `EFF` | CD8 효과기 활성 (면역원성 세포사로 증폭) |
| 22–24 | `VEGFT`, `SCC`, `CTH` | 총 VEGF-A · 혈청 SCC-Ag (t½ 2.2 h) · 순환 HPV DNA |
| 25 | `DTH` | 누적 사멸 세포 (질량보존 점검용) |

방사선은 LQ 모델로 각 분할을 순간적으로 전달하고(위험률 = Ḋ·(α + 2β·FXD)), 시스플라틴 부가물은 α를 최대 35 % 높입니다. 국소 조절은 최저 생존 클론원 수에 대한 Poisson TCP로, 원격 재발은 잠재 미세전이의 재성장으로 판정합니다. 재발/전이성(R/M) 질환에서는 구 등가 직경으로 RECIST 1.1 반응과 진행을 판정하며, 진행 시 모든 치료를 중단하고 다시 시뮬레이션해 OS를 계산합니다.

## 가상 임상시험 시나리오

| # | 시나리오 | 근거 시험 |
|---|---------|----------|
| S1 | LACC: 방사선 단독 (EBRT 45 Gy/25 + HDR 7 Gy×4) | Morris 1999, CCCMAC 2010 |
| S2 | LACC: 시스플라틴 40 mg/m² 주간×5 CCRT | KEYNOTE-A18 대조군, EMBRACE-I |
| S3 | LACC: CCRT + 펨브롤리주맙 200 mg q3w×5 → 400 mg q6w×15 | KEYNOTE-A18 |
| S4 | R/M 1차: 시스플라틴 50 + 파클리탁셀 175 q3w×6 | GOG-240 |
| S5 | R/M 1차: + 베바시주맙 15 mg/kg q3w (진행까지) | GOG-240 |
| S6 | R/M 1차: + 펨브롤리주맙 (63 % 베바시주맙 병용) | KEYNOTE-826 |
| S7 | R/M 2차: 티소투맙 베도틴 2 mg/kg q3w | innovaTV 301 / 204 |
| S8 | R/M 2차: 연구자 선택 화학요법 | innovaTV 301 대조군 |
| S9 | R/M 2차: 펨브롤리주맙 단독 (CPS ≥ 1) | KEYNOTE-158 |

## 보정과 검증

`cc_fit.R`이 13개 집단 파라미터를 단계적으로 보정하고 (`cc_fit.csv`), `cc_validation.R`이 구조·PK·보정·비보정(held-out) 점검을 수행합니다 (`cc_calibration.csv`, `cc_validation_output.txt`). 결과 요약과 미달 항목은 [cc_validation_report.md](cc_validation_report.md)를 참고하세요.

## Shiny 앱 (7탭)

| 탭 | 내용 |
|----|------|
| ① 환자 프로파일 | 치료 상황, 종양 부피·성장·내성·방사선 감수성·면역 파라미터, 투여 일정, Poisson TCP |
| ② 약물 PK | 유리 시스플라틴·Pt-DNA 부가물, 파클리탁셀, 단클론항체 3종, 누적 방사선량·재증식 신호 |
| ③ PD 주요지표 | 감수성/내성/사멸 중 세포, 내성 분획, PD-1 점유율·CD8 효과기 |
| ④ 임상 엔드포인트 | RECIST 직경비, 반응·진행·TCP 요약, 부위별 부피 |
| ⑤ 시나리오 비교 | 가상 환자 집단으로 치료군 비교 (PFS·OS Kaplan-Meier, ORR·중앙값) |
| ⑥ 바이오마커 | SCC-Ag, ctHPV, 유리/총 VEGF-A |
| ⑦ 검증 결과 | `cc_calibration.csv` 표 |

## 파일

| 구성요소 | 파일 |
|---------|------|
| 기계론적 지도 | [`cc_qsp_model.dot`](cc_qsp_model.dot) · [SVG](cc_qsp_model.svg) · [PNG](cc_qsp_model.png) |
| mrgsolve 모델 (v2) | [`cc_mrgsolve_model.R`](cc_mrgsolve_model.R) |
| 보정 | [`cc_fit.R`](cc_fit.R) → [`cc_fit.csv`](cc_fit.csv), [`cc_fit_output.txt`](cc_fit_output.txt) |
| 검증 | [`cc_validation.R`](cc_validation.R) → [`cc_calibration.csv`](cc_calibration.csv), [`cc_validation_output.txt`](cc_validation_output.txt), [`cc_validation_report.md`](cc_validation_report.md) |
| Shiny | [`cc_shiny_app.R`](cc_shiny_app.R), 테스트 [`cc_shiny_test.R`](cc_shiny_test.R) |
| 참고문헌 | [`cc_references.md`](cc_references.md) (PubMed 검증) |

## 실행

```bash
cd cervical-cancer
Rscript cc_mrgsolve_model.R            # 9개 시나리오 요약 (~1분)
Rscript cc_fit.R > cc_fit_output.txt   # 재보정 (선택, 시간 소요)
Rscript cc_validation.R > cc_validation_output.txt
LANG=C.UTF-8 Rscript cc_shiny_test.R
LANG=C.UTF-8 Rscript -e 'shiny::runApp("cc_shiny_app.R")'
```

필요 패키지: `mrgsolve`, `dplyr`, `survival`, `shiny`, `shinydashboard`.

---

*자궁경부암 QSP 모델 | v1 2026-07-01 · v2 재구축 및 검증 2026-12-14 | Claude Code Routine*
