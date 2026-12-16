# 대장암 (Colorectal Cancer) — QSP Model

> **분류**: 종양·소화기 | **약어**: CRC | **버전**: 2.0 | **날짜**: 2026-12-16
>
> ⚠️ **v1 (2026-06-23)은 한 번도 실행된 적이 없는 모델이었습니다.** 컴파일 자체가 되지 않았고,
> 강제로 고쳐 실행하면 모든 항암화학요법 시나리오가 cycle 1의 96시간에서 NaN으로 붕괴했습니다.
> 무치료 종양의 배가시간은 3.6일이었고, 참고문헌 40개 중 5개는 존재하지 않는 논문이었습니다.
> v2는 전면 재작성판입니다 — [`crc_validation_report.md`](crc_validation_report.md) 참조.

---

## 질환 개요

대장암(Colorectal Cancer, CRC)은 결장 또는 직장에서 발생하는 악성 종양으로, 전 세계에서 세 번째로 흔하고 두 번째로 사망률이 높은 암입니다 (GLOBOCAN 2020: 연간 약 193만 신규 환자, 93만 명 사망). 대부분의 CRC는 정상 상피 → 선종(adenoma) → 침윤성 암으로 진행되는 **Vogelstein 염기서열**(APC→KRAS→SMAD4→TP53)을 따르며, 약 15%는 MSI-H 경로를 통해 빠르게 진행됩니다.

---

## 병태생리 주요 경로

| 경로 | 핵심 분자 | 임상 의미 |
|------|-----------|-----------|
| **Wnt/β-catenin** | APC(mut), β-catenin, TCF/LEF | APC 돌연변이 ~80%, c-Myc/Cyclin D1 과발현 |
| **RAS/MAPK** | KRAS(40%), NRAS(5%), BRAF V600E(10%) | 항-EGFR 치료 반응 예측 |
| **PI3K/AKT** | PIK3CA(20%), PTEN 소실 | mTOR 활성화, 내성 기전 |
| **TP53** | R175H/R248W/R273H hotspot | 세포주기 정지, 아포토시스 장애 |
| **TGF-β/EMT** | SMAD4(35%), ZEB1/TWIST | 전이, 불량 예후 |
| **MSI/MMR** | MLH1/MSH2/MSH6/PMS2 결손 | 높은 종양변이부담→면역항암제 감수성 |

---

## 분자 아형 (Consensus Molecular Subtypes, CMS)

| CMS | 주요 특성 | 치료 전략 |
|-----|-----------|-----------|
| **CMS1** (MSI Immune) | MSI-H, BRAF V600E, 높은 면역활성 | 항-PD-1/PD-L1 (pembrolizumab) |
| **CMS2** (Canonical) | CIN 높음, WNT/MYC 활성화 | FOLFOX + anti-EGFR (RAS-WT) |
| **CMS3** (Metabolic) | KRAS 돌연변이, 지질대사 이상 | FOLFIRI/FOLFOX ± BEV |
| **CMS4** (Mesenchymal) | TGF-β 활성, EMT, 간질 침윤 | 항혈관신생 ± 항-EGFR |

---

## 모델 구성 (Model Architecture)

### 기계론적 지도 (Mechanistic Map)

[![CRC QSP Map](crc_qsp_model.png)](crc_qsp_model.svg)

- **노드 241개 · 엣지 363개 · 클러스터 13개 · 억제(tee) 엣지 116개**
- **클러스터**: Wnt · RAS/MAPK · PI3K/AKT · TP53/Apoptosis · Cell Cycle · TGF-β/EMT · TME ·
  Immune Checkpoints · Angiogenesis · MSI/MMR · Drug PK/PD · Clinical Endpoints · **ODE state variables (v2)**

### mrgsolve ODE 모델 — 38개 상태변수 (시간 단위: 시간)

| 구획 그룹 | 상태변수 | 모델링 내용 |
|-----------|----------|-------------|
| Fluoropyrimidine | CAPGUT, FU1, FU2, FUE | 카페시타빈 경구 depot → 5-FU 2구획 + Michaelis-Menten 소실 + 효과구획 |
| Platinum | OX1, OX2, OXADD | 초여과 백금 2구획, Pt-DNA 부가물 생성과 NER 복구 |
| Topoisomerase I | IRI1, IRI2, SN38, SN38G, SNE | 이리노테칸 2구획, SN-38 생성, UGT1A1 글루쿠론산 포합, 효과구획 |
| Antibodies | BEV1, BEV2, CPX, CTX1, CTX2, PEM1, PEM2 | 베바시주맙(VEGF 결합 복합체 포함), 세툭시맙, 펨브롤리주맙 |
| Oral agents | REGGUT, REG1, FTDGUT, FTD1 | 레고라페닙, 트리플루리딘/티피라실 |
| Tumour | TS, TR, TE | 감수성 클론 · 플루오로피리미딘/백금 내성 클론 · 항-EGFR 내성(RAS/BRAF) 클론, Gompertz 성장 |
| Vasculature | VEGF, VASC | 유리 VEGF와 혈관 지지도(Gompertz 상한을 조절) |
| Immunity | CD8 | CD8 효과세포 활성도 (PD-1 점유율과 항원성에 의해 구동) |
| Biomarkers | CEA, CTD | CEA(t½ 6.3일 질량수지), ctDNA(t½ 2시간, 종양량 + 세포사멸 flux) |
| Toxicity | PROL, TR1-3, CIRC, NEURO | Friberg 호중구 5구획 모델, 옥살리플라틴 누적 신경병증 |
| Survival | CUMHAZ | 종양 부담 의존 누적 사망 위험 |

**무치료 환자는 정확한 고정점입니다** — 1년간 비종양 상태변수의 최대 상대 drift 4.2e-7.

### 가상 임상시험 (16개 arm, arm당 250명)

| # | Arm | 근거 임상시험 |
|---|-----|--------------|
| 1 | 최선의 지지요법 (BSC) | Scheithauer 1993 |
| 2 | FOLFOX6 | de Gramont 2000 · Tournigand 2004 |
| 3 | FOLFIRI | Tournigand 2004 |
| 4 | FOLFOX + 베바시주맙 | NO16966 (Saltz 2008) |
| 5 | FOLFIRI + 베바시주맙 | — |
| 6 | FOLFOXIRI + 베바시주맙 (유도 12주기 + 유지) | TRIBE (Loupakis 2014) |
| 7 | FOLFIRI + 베바시주맙 (TRIBE 대조군 설계) | TRIBE |
| 8 | FOLFIRI + 세툭시맙 (RAS-WT) | CRYSTAL (Van Cutsem 2009/2011) |
| 9 | FOLFIRI + 세툭시맙 (RAS-변이) | CRYSTAL KRAS 하위군 |
| 10 | 펨브롤리주맙 (MSI-H) | KEYNOTE-177 (André 2020) |
| 11 | 항암화학요법 (MSI-H 대조군) | KEYNOTE-177 |
| 12 | 레고라페닙 | CORRECT (Grothey 2013) |
| 13 | 트리플루리딘/티피라실 | RECOURSE (Mayer 2015) |
| 14 | BSC (불응성) | CORRECT/RECOURSE 위약군 |
| 15 | CAPOX | Cassidy 2008 |
| 16 | FOLFIRI, UGT1A1\*28/\*28 | Hoskins 2007 |
| + | 보조요법 FOLFOX vs 관찰 | MOSAIC (André 2004/2009) |

RECIST 1.1 판정은 8주 간격 영상(측정오차 8 %, 방문 지연 포함), nadir 대비 +20 % 및 +5 mm 진행,
확인된 부분반응, 누적 위험으로부터 추출한 사망시점, Kaplan-Meier 중앙값으로 코드 안에서 계산됩니다.

### 검증 결과 — 52개 목표 중 40개 범위 내

- **PK 12/12** (레고라페닙 정상상태 AUC₀₋₂₄ 70.4 vs 라벨 70.4 mg·h/L, SN-38 AUC 비 UGT1A1\*28/\*28 1.43 vs 1.3-1.6)
- 무치료 OS 5.7개월, FOLFOX ORR 45.6 % / PFS 9.1개월, FOLFOX+bev PFS 9.4개월,
  세툭시맙 ORR 증가분 RAS-WT +15.2점 / RAS-변이 0.0점, 펨브롤리주맙 MSI-H ORR 50.8 % / PFS 20.1개월,
  MOSAIC 5년 DFS 69.6 % vs 66.0 %
- 미달 항목 12개는 [`crc_validation_report.md`](crc_validation_report.md) §5에 모두 기록되어 있습니다.
  가장 큰 미달은 TRIBE 3제 병용의 PFS 이득(+2.4개월 관찰 vs 모델 −0.1개월)으로, nadir 기준 RECIST
  진행 규칙 때문에 반응의 깊이가 시간으로 환산되지 않는 구조적 한계입니다.

### Shiny 앱 구조 (9 탭)

| 탭 | 내용 |
|----|------|
| 1 환자 프로파일 | BSA·체중·종양 부담·배가시간·RAS/MSI·UGT1A1·요법 선택과 투약 스케줄 |
| 2 PK | 세포독성 항암제와 항체/경구 표적약 농도-시간, 노출 요약 |
| 3 종양 동역학 | RECIST 표적병변 변화, 3개 클론 구성 |
| 4 임상 엔드포인트 | 8주 간격 모의 영상, 최우수반응·TTP, 생존 곡선 |
| 5 바이오마커 | CEA, ctDNA, 유리 VEGF, 혈관 지지도, EGFR/PD-1 점유율, CD8 |
| 6 독성 | 호중구(Friberg), 누적 신경병증, 등급 판정 |
| 7 시나리오 비교 | 한 환자에서 여러 요법 동시 비교 |
| 8 가상 임상시험 | 집단 waterfall plot과 무진행생존 Kaplan-Meier |
| 9 검증 & 모델 | crc_calibration.csv 표와 모델 구조 |

앱은 `crc_mrgsolve_model.R`을 **source**하며 모델 사본을 포함하지 않습니다.
사용 패키지는 shiny · mrgsolve · dplyr · tidyr · ggplot2 뿐입니다.

---

## 약물 요약

| 약물 | 기전 | 적응증 |
|------|------|--------|
| 5-FU/LV | TS 억제 → dTTP 고갈 | 모든 CRC 1차 |
| 카페시타빈 | 경구 5-FU 전구약물, 종양 내 TP 활성화 | CAPOX, 유지요법, 보조요법 |
| 옥살리플라틴 | 백금-DNA 부가물 | FOLFOX/CAPOX 백본 |
| 이리노테칸 | Top1 독 (SN-38) | FOLFIRI 백본 |
| 베바시주맙 | 항-VEGF-A | 전이성 CRC 1차 |
| 세툭시맙 | 항-EGFR (RAS-WT 한정) | CRYSTAL/OPUS |
| 펨브롤리주맙 | 항-PD-1 | MSI-H/dMMR CRC 1차 |
| 레고라페닙 | 다중-키나제 TKI | 3차 이상 |
| 트리플루리딘/티피라실 | 티미딘 유사체 DNA 삽입 | 3차 이상 |

---

## 참고 파일

| 파일 | 설명 |
|------|------|
| [`crc_qsp_model.dot`](crc_qsp_model.dot) | Graphviz 기계론적 지도 원본 (241 노드 · 13 클러스터) |
| [`crc_qsp_model.svg`](crc_qsp_model.svg) | 벡터 그래픽 (확대 가능) |
| [`crc_qsp_model.png`](crc_qsp_model.png) | 150 dpi 래스터 이미지 |
| [`crc_mrgsolve_model.R`](crc_mrgsolve_model.R) | mrgsolve ODE 모델 (38 상태변수, 16 arm 가상 임상시험) |
| [`crc_calibration.csv`](crc_calibration.csv) | 52개 검증 목표 (출처·허용범위·통과 여부) |
| [`crc_virtual_trials.csv`](crc_virtual_trials.csv) · [`crc_toxicity.csv`](crc_toxicity.csv) | arm별 유효성·독성 결과 |
| [`crc_validation_output.txt`](crc_validation_output.txt) | 검증 실행 전체 콘솔 출력 |
| [`crc_shiny_app.R`](crc_shiny_app.R) | Shiny 대화형 대시보드 (9탭) |
| [`crc_shiny_test.R`](crc_shiny_test.R) | Shiny 헤드리스 테스트 (192 렌더, 실패 0) |
| [`crc_references.md`](crc_references.md) | 참고문헌 168개 (전부 PubMed 검증 완료) |
| [`crc_validation_report.md`](crc_validation_report.md) | 2026-12-16 검증 보고서 |
