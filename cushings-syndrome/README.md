# 쿠싱 증후군 (Cushing's Syndrome) — QSP 모델

> **디렉토리:** `cushings-syndrome/` | **약어:** CS | **최초 작성:** 2026-06-24 | **재검증·재작성:** 2026-12-16  
> **분류:** 내분비 질환 (Endocrine Disease)  
> **상태:** v2 (34-상태 재작성) · 자동 점검 90/90 PASS · 문헌 59/59 검증 — [검증 보고서](cs_validation_report.md)

[![CS QSP 기계론적 지도](cs_qsp_model.png)](cs_qsp_model.svg)

---

## 질환 개요

**쿠싱 증후군(Cushing's Syndrome)**은 내인성 또는 외인성 글루코코르티코이드 과잉에 의해 발생하는 내분비 질환입니다.

| 항목 | 내용 |
|------|------|
| 유병률 | 100만 명당 10-15명/년 (내인성) |
| 가장 흔한 원인 | 쿠싱병(뇌하수체 ACTH 선종) — 70% |
| 기타 원인 | 이소성 ACTH(10%), 부신 선종(15%), 부신암(5%) |
| 표준 치료 | 경접형동 수술 (뇌하수체 선종) / 부신절제술 (부신 원인) |
| 2차 치료 | 오실로드로스탯, 메티라폰, 케토코나졸(레보케토코나졸), 파시레오티드, 미페프리스톤, 카베르골린 |
| 핵심 생화학 지표 | UFC >50 μg/24h(정상 상한), LNSC >4 nmol/L, 1mg DST >1.8 μg/dL |

---

## 핵심 기전 (13개 클러스터, 210개 노드)

| 클러스터 | 핵심 기전 |
|---------|-----------|
| 1. 시상하부 | CLOCK/BMAL1 일주기 리듬, CRH/AVP 분비, 소마토스타틴·도파민 억제 |
| 2. 뇌하수체 전엽 | CRHR1 → Gs → PKA → CREB → POMC → ACTH; USP8 돌연변이(~50% 쿠싱병); CDK4/6-Rb 증식 |
| 3. 부신피질 생합성 | MC2R → cAMP → PKA → StAR → CYP11A1 → ... → CYP11B1 → 코르티솔 |
| 4. GR 신호 | GR-α/β, HSP90, FKBP51/52, 핵이동, GRE/nGRE, AP-1/NF-κB 접촉억제, GILZ, MKP1, SGK1 |
| 5. 대사 합병증 | PEPCK/G6Pase↑(간), GLUT4↓(말초), 인슐린저항성, 내장지방↑, 근육위축, 골다공증 |
| 6. 심혈관·신장 | RAAS 과활성(Ang II→AT1R→알도스테론), 나트륨저류, 고혈압, VTE, 이상지질혈증 |
| 7. 면역 억제 | NF-κB/AP-1 억제→사이토카인↓, 림프구감소증, NK세포↓, 감염위험↑ |
| 8. CNS 효과 | 해마위축, BDNF↓, NMDA흥분독성, 세로토닌↓, 우울증·인지기능저하 |
| 9. 파시레오티드 PK/PD | 2구획 SC; SSTR5>SSTR2; Gi→cAMP↓→ACTH억제(최대 65%) |
| 10. 스테로이드 합성 억제제 | 케토코나졸(CYP17A1+11B1), 메티라폰(CYP11B1), 오실로드로스탯(CYP11B1/B2) |
| 11. GR 길항제·카버골린 | 미페프리스톤(GR 경쟁적 길항), 카버골린(D2R→ACTH억제), 미토탄(부신독성) |
| 12. 임상 진단·평가 | UFC, LNSC, 1mg DST, 고용량 DST, CRH 자극 검사, IPSS |
| 13. 병인 분류 | 쿠싱병, 이소성 ACTH, 부신 선종/암, PBMAH, 맥쿤-올브라이트, 주기성 쿠싱 |

---

## mrgsolve ODE 모델 (34개 상태)

v1(21구획)은 컴파일되지 않았고, 강제로 실행하면 "무치료 쿠싱병"이 오히려 부신기능저하로
수렴했습니다. 2026-12-16 검증에서 전면 재작성했습니다([보고서](cs_validation_report.md)).

| 모듈 | 상태 | 핵심 동역학 |
|------|------|------------|
| HPA 축 | CRH, ACTH, PITCAP | 2-조화 일주기 구동 + 선종/이소성 ACTH 분비 + GR 피드백(Hill n=2); PITCAP은 만성 고코르티솔에 침묵하는 정상 코르티코트로프 기능(회복 t½ 144일) |
| 부신 | S11D, CORT, DHEAS, ADR, ACTHL | 전구체(11-데옥시코르티솔) → CYP11B1 → 코르티솔; 부신 질량이 ACTH^0.5로 적응(위축 t½ 23시간 / 재성장 t½ 36일) |
| 코르티솔 결합 | (대수식) | Coolens 1987 유리 코르티솔 식 — CBG 포화로 유리분율이 5%→9%로 상승, UFC가 총 코르티솔보다 가파르게 증가 |
| GR 신호 | GRACT, GRL | 유리 코르티솔 점유(미페프리스톤 경쟁적 차단) → 급성 신호(t½ 2시간) → 만성 리모델링 신호(t½ 35시간) |
| 임상 모듈 | GLU, INS, VAT, MUS, BMD, SBP, KPL | 전부 turnover 구조(지수형 효과항)로 기저값이 진짜 정상상태; 혈압은 GR + MR(유리 코르티솔) + 저칼륨혈증 |
| 배설 | UFC_ACC | 유리 코르티솔 × 신 청소율의 적분(일일 UFC = 24시간 증분) |
| 약물 PK | 13개 상태 | 파시레오티드(depot+2구획 SC), 오실로드로스탯·메티라폰·케토코나졸(depot+1구획), 미페프리스톤(depot+2구획), 카베르골린, 경구 히드로코르티손 — 모두 mg 단위 투여 |

약력학: 파시레오티드 SSTR5(Emax 0.80) + 인슐린 분비 억제(Emax 0.65), 오실로드로스탯/메티라폰/
케토코나졸의 CYP11B1 차단(Bliss 독립), 케토코나졸 CYP17A1 차단(DHEAS 감소), 미페프리스톤
경쟁적 GR 길항(Ki 0.35 µg/mL), 카베르골린 D2.

---

## 치료 시나리오와 임상 보정

모든 행은 `cs_validation_check.R`에서 자동으로 점검됩니다(기저 mUFC 125 µg/24h, 정상 상한 50).

| 시나리오 | 임상 근거 | 모델 결과 (84일) |
|---------|----------|-----------------|
| 무치료 쿠싱병 | LINC-3 기저치 | mUFC 125 (2.5×ULN), ACTH 71 pg/mL, 자정 코르티솔 20.5 µg/dL |
| 오실로드로스탯 2 mg BID | LINC-3 / LINC-4 | mUFC −60% (49.7, 정상화), ACTH 탈출 +11%, 11-데옥시코르티솔 3.1배, K⁺ −0.32 |
| 메티라폰 500 mg q6h | Daniel 2015 | mUFC −49%, 11-데옥시코르티솔 2.6배 |
| 케토코나졸 400 mg q8h | Castinetti 2014 / SONICS | mUFC −63%, DHEAS −55%, 저칼륨혈증 없음 |
| 파시레오티드 0.6 mg BID | Colao 2012 (NEJM) | mUFC −47%, ACTH −52%, 혈당 +0.68 mmol/L |
| 미페프리스톤 600 mg QD | SEISMIC (Fleseriu 2012) | 코르티솔 +17%, ACTH +63%, UFC +34%, 혈당 −1.39 mmol/L, 혈압 유지 |
| 카베르골린 3 mg/주 | Pivonello 2009 | mUFC −29% |
| 경접형동 수술 | Berr 2015 | 7일째 아침 코르티솔 4.7 µg/dL, 최저 0.75, 18개월에 HPA 회복 |

가상 집단(n=40, CV 30%, 시작용량 고정)의 생화학적 관해율: 오실로드로스탯 60%,
메티라폰 20%, 파시레오티드 15%(Colao 2012의 15%와 일치), 미페프리스톤 0%.

---

## QSP 모델 구성 파일

| 구성요소 | 파일 | 사양 |
|---------|------|-----|
| 🗺️ 기계론적 지도 (DOT) | [`cs_qsp_model.dot`](cs_qsp_model.dot) | **210 노드, 258 엣지, 13 클러스터** |
| 🖼️ SVG / PNG | [`cs_qsp_model.svg`](cs_qsp_model.svg) · [`cs_qsp_model.png`](cs_qsp_model.png) | 150 dpi |
| ⚙️ mrgsolve ODE 모델 | [`cs_mrgsolve_model.R`](cs_mrgsolve_model.R) | **34 상태, 120 파라미터, 8 시나리오** |
| 🐍 독립 참조 구현 | [`cs_reference_model.py`](cs_reference_model.py) | SciPy LSODA — mrgsolve와 1e-4 이내 일치 |
| 🧪 검증 스크립트 | [`cs_validation_check.R`](cs_validation_check.R) · [`cs_validation_results.csv`](cs_validation_results.csv) | **90개 점검 전부 PASS** |
| 📋 검증 보고서 | [`cs_validation_report.md`](cs_validation_report.md) | v1 결함·v2 보정·한계 |
| 📊 Shiny 앱 | [`cs_shiny_app.R`](cs_shiny_app.R) | **8탭** (모델은 source로 공유) |
| 📚 참고문헌 | [`cs_references.md`](cs_references.md) | **59편, PMID 전수 검증** |

---

## Shiny 앱 탭 구성 (8탭)

| 탭 | 내용 |
|----|------|
| 1. 환자 프로파일 | 병인·종양 활성도 선택, 기저 vs 치료 후 15개 지표 비교표 |
| 2. HPA 축 · 일주기 | 24시간 코르티솔/ACTH 프로파일과 정상 참고 구간 |
| 3. 약물 PK | 선택 약물의 농도-시간 곡선, 정상상태 Cmax/Cmin/평균 |
| 4. 생화학 반응 | 일별 mUFC, 11-데옥시코르티솔, DHEAS, 타액 코르티솔 |
| 5. 임상 엔드포인트 | 혈당·HOMA-IR·칼륨, 혈압·내장지방·근육량·T-score |
| 6. 시나리오 비교 | 최대 7개 요법 동시 비교, 정상화 여부 표 |
| 7. 수술과 관해 | 경접형동 수술 후 HPA 회복, 히드로코르티손 보충 용량/기간 조절 |
| 8. 가상 집단 | 개체간 변동을 준 n=20–200 집단의 mUFC 분포와 관해율 |

---

## 진단 바이오마커 참고값

| 바이오마커 | 정상 | 쿠싱 증후군 | 단위 |
|-----------|------|------------|------|
| UFC 24h | < 50 | 100–250 (2–5×ULN; 이소성에서는 더 높음) | μg/24h |
| LNSC (자정 타액) | < 4 | > 10 | nmol/L |
| 1mg DST 코르티솔 | < 1.8 | > 1.8 (미억제) | μg/dL |
| 혈장 ACTH | 10–46 | ↑(뇌하수체/이소성) / ↓(부신) | pg/mL |
| 공복혈당 | < 5.6 | 5.6–11.1+ | mmol/L |
| BMD T-score | > -1.0 | < -1.0 (흔히 < -2.5) | |
| 수축기 혈압 | < 140 | > 140 (흔히 150-180) | mmHg |

---

## 참조 문헌 (핵심 5편)

1. Colao A et al. (2012) *N Engl J Med* — 파시레오티드 Phase III [PMID 22397653]
2. Pivonello R et al. (2020) *Lancet Diabetes Endocrinol* — 오실로드로스탯 LINC-3 [PMID 32730798]
3. Nieman LK et al. (2015) *J Clin Endocrinol Metab* — 치료 가이드라인 [PMID 26222757]
4. Fleseriu M et al. (2012) *J Clin Endocrinol Metab* — 미페프리스톤 SEISMIC [PMID 22466348]
5. Coolens JL et al. (1987) *J Steroid Biochem* — 유리 코르티솔 계산식 [PMID 3560936]

전체 목록(59편, PMID 전수 검증)은 [`cs_references.md`](cs_references.md) 참조.

---

## 면책

교육·연구 목적의 기계론적 시뮬레이션이며 임상 의사결정에 사용할 수 없습니다.

---

*모델 생성: 2026-06-24 · 재검증 및 v2 재작성: 2026-12-16 | Claude Code Routine | QSP Library [pipetcpt/qsp](https://github.com/pipetcpt/qsp)*
