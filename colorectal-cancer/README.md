# 대장암 (Colorectal Cancer) — QSP Model

> **분류**: 종양·소화기 | **약어**: CRC | **버전**: 2.0 | **최초 작성**: 2026-06-23 | **검증·재작성**: 2026-12-16

> ⚠️ **v1.0은 검증 과정에서 폐기되었습니다.** v1 모델은 한 번도 실행된 적이 없었고,
> mrgsolve 객체조차 만들어지지 않았습니다. 강제로 컴파일시키면 이리노테칸을 포함한
> 모든 시나리오가 24시간 안에 NaN이 되었고, 무치료 종양은 100일 만에 35 mm → 93.5 mm로
> 자랐습니다. 상세 내역은 [`crc_validation_report.md`](crc_validation_report.md) 참조.

---

## 질환 개요

대장암(Colorectal Cancer, CRC)은 결장 또는 직장에서 발생하는 악성 종양으로, 전 세계에서 세 번째로 흔하고
두 번째로 사망률이 높은 암입니다 (GLOBOCAN 2020: 연간 약 193만 신규 환자, 93만 명 사망 — PMID 33538338).
대부분의 CRC는 정상 상피 → 선종(adenoma) → 침윤성 암으로 진행되는 **Vogelstein 연쇄**
(APC→KRAS→SMAD4→TP53)를 따르며, 약 15%는 MSI-H 경로를 통해 진행됩니다.

이 모델이 다루는 범위는 **전이성 대장암(mCRC)의 1차 및 후속 치료**입니다.

---

## 병태생리 주요 경로

| 경로 | 핵심 분자 | 임상 의미 |
|------|-----------|-----------|
| **Wnt/β-catenin** | APC(mut), β-catenin, TCF/LEF | APC 돌연변이 ~80%, c-Myc/Cyclin D1 과발현 |
| **RAS/MAPK** | KRAS(40%), NRAS(5%), BRAF V600E(10%) | 항-EGFR 치료 반응 예측 |
| **PI3K/AKT** | PIK3CA(20%), PTEN 소실 | mTOR 활성화, 내성 기전 |
| **TP53** | R175H/R248W/R273H hotspot | 세포주기 정지, 아포토시스 장애 |
| **TGF-β/EMT** | SMAD4(35%), ZEB1/TWIST | 전이, 불량 예후 |
| **MSI/MMR** | MLH1/MSH2/MSH6/PMS2 결손 | 높은 종양변이부담 → 면역항암제 감수성 |

---

## 모델 구성 (Model Architecture)

### 기계론적 지도 (Mechanistic Map)

[![CRC QSP Map](crc_qsp_model.png)](crc_qsp_model.svg)

- **노드 수**: 191 (15개 서브그래프 클러스터)
- **클러스터**: Wnt · RAS/MAPK · PI3K/AKT · TP53/Apoptosis · Cell Cycle · TGF-β/EMT ·
  TME · Immune Checkpoints · Angiogenesis · MSI/MMR · Drug PK/PD · Clinical Endpoints ·
  Tumour Perfusion · Myelosuppression · Tumour Cell Populations
- 억제 관계는 모두 빨간 `arrowhead=tee`로 통일했고, 마지막 세 클러스터는 ODE 상태변수와
  1:1로 대응하도록 2026-12-16 검증에서 새로 추가했습니다.

### mrgsolve ODE 모델 — 29개 상태변수

| 구획 그룹 | 상태변수 | 모델링 내용 |
|-----------|----------|-------------|
| 5-FU | FU1, FU2, FUE | 2-구획 PK + 효과구획 (TS 억제) |
| Oxaliplatin | OX1, OX2, PTDNA | 2-구획 백금 PK + Pt-DNA 부가물 형성/NER 복구 |
| Irinotecan | IRI1, IRI2, SN38, SNE | 2-구획 PK → SN-38 생성, UGT1A1 글루쿠론화, 효과구획 |
| Bevacizumab | BEV1, BEV2, VEGF, BVC | 2-구획 PK + 유리 VEGF 중화 (TMDD는 VEGF 쪽에만) |
| Cetuximab | CTX1, CTX2 | 2-구획 PK → EGFR 점유율 |
| Pembrolizumab | PEM1, PEM2 | 2-구획 PK → PD-1 점유율 |
| Tumour | TS, TR | 약물 민감/내성 세포, 획득내성 전환 |
| Perfusion | PERF | 종양 관류 — 베바시주맙의 표적 |
| Immune | TEFF | CD8 effector, 항원성(MSI)에 비례한 살상 |
| Biomarkers | CEA, CTDNA | 종양 부담 및 세포사멸 플럭스 연동 |
| Myelosuppression | PROL, TR1, TR2, TR3, CIRC | Friberg 5-구획 전이 모델 (PMID 12488418) |

**v2에서 바뀐 핵심 모델링 결정:**

1. **베바시주맙은 세포독성이 아니라 세포증식억제제입니다.** 관류 상태변수 `PERF`를 통해
   성장률만 낮추며, 살상률에는 더하지 않습니다. NO16966이 PFS는 9.4 vs 8.0개월로 늘리면서
   반응률은 47 vs 49%로 바꾸지 않았다는 사실이 이 구조를 강제합니다.
2. **세툭시맙은 RAS/BRAF 야생형에서만 작동**하며, 변이형에서는 FOLFIRI 단독과 **수치적으로 동일**합니다
   (검증 F1: 상대차 < 1e-6).
3. **펨브롤리주맙은 MSI-H에서만 작동**합니다. 살상 효율이 effector 수뿐 아니라 항원성에도
   비례하므로, MSS에서는 ORR 0%가 구조적으로 보장됩니다.
4. **엔드포인트(ORR·PFS)는 가상 환자집단에서 RECIST 1.1 규칙(8주 간격 ±7일 스캔)으로 읽습니다.**
   결정론적 곡선 하나로 ORR을 주장하지 않습니다.
5. 모든 단클론항체 청소율을 L/day → L/h로 바로잡았습니다 (v1은 24배 과대).

**치료 시나리오 (10개):** 무치료 · mFOLFOX6 · FOLFIRI · mFOLFOX6+BEV ·
FOLFIRI+CTX(RAS-WT) · FOLFIRI+CTX(RAS-MT, 음성대조) · FOLFOXIRI+BEV ·
펨브롤리주맙(MSI-H) · 펨브롤리주맙(MSS, 음성대조) · 레고라페닙

### Shiny 앱 구조 (8 탭)

| 탭 | 내용 |
|----|------|
| 환자 프로파일 | BSA·체중·기저 SLD·배가시간·RAS/MSI 상태·UGT1A1/DPYD·요법 선택 |
| PK 프로파일 | 5-FU·옥살리플라틴·SN-38·단클론항체 농도-시간 및 표적 점유율 |
| PD 주요지표 | SLD, 민감/내성 세포, 내성분율, CD8 effector, 종양 관류 |
| 임상 엔드포인트 | 최우수 반응·PFS·호중구 최저치 + 기준 임상시험 표 |
| 시나리오 비교 | 다중 요법 동시 비교 그래프 및 요약 표 |
| 바이오마커 | CEA, ctDNA, 유리 VEGF, 최저치/도달시간 표 |
| 독성 | 호중구 수 경과와 CTCAE 등급 |
| 가상 환자집단 | Waterfall plot, spaghetti plot, ORR/PFS/독성 요약 |

앱은 더 이상 모델을 복제하지 않고 `crc_mrgsolve_model.R`을 `source()` 합니다.

---

## 약물 요약

| 약물 | 기전 | 모델 내 작용 |
|------|------|-------------|
| 5-FU/LV | TS 억제 → dTTP 고갈 | 효과구획 농도에 따른 살상 + 골수억제 |
| 옥살리플라틴 | 백금-DNA 부가물 | 부가물 축적/복구에 따른 살상 + 골수억제 |
| 이리노테칸 | Top1 독 (SN-38) | SN-38 효과구획 살상 + 골수억제, UGT1A1 반영 |
| 베바시주맙 | 항-VEGF-A | 관류 저하 → 성장률 억제 (살상 아님) |
| 세툭시맙 | 항-EGFR | RAS 야생형에서만 살상 + 성장억제 |
| 펨브롤리주맙 | 항-PD-1 | CD8 effector 증식 → 항원성 비례 살상 |
| 레고라페닙 | 다중-키나제 TKI | 성장억제 위주, 살상은 거의 0 (CORRECT ORR 1%) |

---

## 검증 (Validation)

2026-12-16 검증: **66개 점검 중 62 PASS**, 4건은 기록된 miss입니다.
전체 내용은 [`crc_validation_report.md`](crc_validation_report.md)에 있습니다.

| 항목 | 결과 |
|------|------|
| 참고문헌 | 66/66 PMID가 PubMed E-utilities로 확인됨 (v1은 PMID가 하나도 없었고 2건은 날조) |
| PK | 7개 약물 모두 문헌 노출량 범위 내 |
| 기저상태 | 무치료 SLD·CEA·ANC·관류가 정확히 고정점에서 출발 |
| 임상 보정 | NO16966 · CRYSTAL · GERCOR · TRIBE · KEYNOTE-177 · CORRECT |
| 음성대조 | RAS 변이형 세툭시맙, MSS 펨브롤리주맙 모두 null |
| 수치 안정성 | 출력 격자·허용오차 변경에 불변, 5년 실행에도 유한 |

---

## 참고 파일

| 파일 | 설명 |
|------|------|
| [`crc_qsp_model.dot`](crc_qsp_model.dot) | Graphviz 기계론적 지도 원본 (191 노드 / 15 클러스터) |
| [`crc_qsp_model.svg`](crc_qsp_model.svg) | 벡터 그래픽 (확대 가능) |
| [`crc_qsp_model.png`](crc_qsp_model.png) | 150 dpi 래스터 이미지 |
| [`crc_mrgsolve_model.R`](crc_mrgsolve_model.R) | mrgsolve ODE 모델 (29 상태변수, 10 시나리오) |
| [`crc_shiny_app.R`](crc_shiny_app.R) | Shiny 대화형 대시보드 (8탭) |
| [`crc_shiny_test.R`](crc_shiny_test.R) | Shiny 앱 헤드리스 테스트 |
| [`crc_validation.R`](crc_validation.R) | 검증 스위트 (66개 점검) |
| [`crc_validation_report.md`](crc_validation_report.md) | 검증 보고서 |
| [`crc_references.md`](crc_references.md) | 참고문헌 66개 (전부 PMID 검증 완료) |
