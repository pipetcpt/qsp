# 쿠싱 증후군 (Cushing's Syndrome) — QSP 모델 v2

> **디렉토리:** `cushings-syndrome/` | **약어:** CS | **최초 작성:** 2026-06-24 | **검증·재작성:** 2026-12-16
> **분류:** 내분비 질환 (Endocrine Disease)
> **검증 기록:** [`../validation.md`](../validation.md) · [`cs_validation_report.md`](cs_validation_report.md)

[![CS QSP 기계론적 지도](cs_qsp_model.png)](cs_qsp_model.svg)

---

## 이 모델에 대하여 (About this model)

2026-12-16 정기 검증에서 v1 모델은 **FAIL** 판정을 받고 전면 재작성되었습니다.
v1은 mrgsolve에서 **파싱조차 되지 않았고**(`[PARAM] @annotated` 블록이
`이름 = 값 : 설명` 형식을 썼으나 mrgsolve는 `이름 : 값 : 설명`을 요구),
강제로 컴파일시키면 **무치료 쿠싱병이 1주 안에 유리 코르티솔 0.18 µg/dL,
ACTH 1.8 pg/mL로 떨어져 애디슨병이 되었습니다.** 상세 결함 목록은
[`cs_validation_report.md`](cs_validation_report.md)에 있습니다.

v2는 39개 ODE 구획으로 새로 구축되었고, 모든 시나리오가 **해당 파라미터
집합의 실제 끌개(24시간 한계주기)** 에서 출발합니다 — 1년 추가 적분 시
표류는 BMD를 제외하면 10⁻⁸ %/년 수준입니다.

---

## 질환 개요

| 항목 | 내용 |
|------|------|
| 유병률 | 100만 명당 10-15명/년 (내인성) |
| 가장 흔한 원인 | 쿠싱병(뇌하수체 ACTH 선종) — 약 70 % |
| 기타 원인 | 이소성 ACTH(10 %), 부신 선종(15 %), 부신암(5 %) |
| 1차 치료 | 경접형동 선종절제술 / 부신절제술 |
| 2차 치료 | 오실로드로스탯 · 메티라폰 · 케토코나졸 · 파시레오티드 · 카버골린 · 미페프리스톤 |
| 진단 기준 | UFC > 50 µg/24 h, LNSC > 4 nmol/L, 1 mg DST > 1.8 µg/dL |

---

## mrgsolve ODE 모델 (39구획, 시간 단위 = 시간)

| 모듈 | 구획 | 핵심 동역학 |
|------|------|------------|
| 시상하부 | `CRH` | 비대칭 일주기 구동(아침 버스트) × 리간드 점유 기반 음성 피드백 |
| 뇌하수체 | `ACTH`, `CORTN`, `TUMOR` | 정상 코르티코트로프(피드백 민감) + 종양(저항 `RESIST`배). `CORTN`은 만성 고코르티솔에 의해 위축되고 t½ 60일로 회복 — **수술 후 수개월간의 부신기능저하를 만드는 기전** |
| 부신 | `ADR`, `FT`, `S11D`, `DOC`, `DHEAS` | ACTH 구동 Hill 분비 + ACTH 의존 영양성 비대(최대 2.4배); CYP11B1 차단 시 11-데옥시코르티솔·DOC 축적 |
| 코르티솔 처리 | `FT`, `UFCACC` | CBG 포화(이차방정식 해) + 알부민 선형 결합 → 유리분율이 5 %에서 15-20 %로 상승; 유리 코르티솔 기준 청소 및 신배설 |
| GR 신호 | `GRC`, `GRN`, `GRMRNA`, `GRO` | Jusko 계열 결합–핵이동–재순환–자가 하향조절; `GRO`가 말초 합병증 구동 |
| 대사 | `SI`, `GLU`, `INS`, `A1C`, `VAT`, `LBM` | 인슐린 감수성 저하, 간 당생성 증가, 내장지방 증가, 근육 소실 |
| 심혈관·골·면역 | `SBP`, `KSER`, `BMD`, `LYMPH` | MR 경로(11β-HSD2 포화 유출 + DOC) + GR 직접 경로 |
| 약물 PK | `PAS_SC/C/P`, `KET_G/C`, `MET_G/C`, `OSI_G/C`, `MIF_G/C`, `CAB_G/C`, `DEX_G/C`, `HC_G` | 흡수 구획을 갖는 실제 PK; 용량은 mg/µg 단위로 투여되고 농도는 파생 |
| 안전성 | `HEPTOX` | 케토코나졸 누적 간손상 지수 |

### v1에서 고쳐진 핵심 구조

- **상태 의존 대수식을 `$ODE`로 이동.** v1은 유리 코르티솔·약물 농도·
  피드백을 모두 `$MAIN`에서 계산했는데, mrgsolve는 `$MAIN`을 출력 레코드마다
  한 번만 실행합니다. 출력 간격이 24시간이면 유리 코르티솔이 24시간 동안
  얼어붙어 해가 발산합니다(v1 패치본에서 코르티솔이 −44,000 µg/dL까지 감).
  v2는 파생 블록을 R에서 한 번 정의해 `$ODE`와 `$TABLE`에 동시에 삽입하므로
  두 블록이 어긋날 수 없습니다.
- **PK 단위.** v1은 mg 용량을 농도 구획에 직접 투여했습니다(케토코나졸
  Cmax 513 µg/mL, 미페프리스톤 1,232 µg/mL, 파시레오티드 658 ng/mL).
  v2는 흡수 구획 + 실제 분포용적으로 라벨 PK를 재현합니다.
- **HPA 피드백을 핵 GR이 아니라 코르티코트로프 리간드 점유로 구동.**
  핵 GR 풀은 포화되어 1 mg과 8 mg 덱사메타손을 구별하지 못했습니다.
  점유 기반으로 바꾸자 고용량 DST가 쿠싱병은 억제하고 이소성 ACTH는
  억제하지 못하는 고전적 감별이 재현됩니다.
- **수술이 일회성 사건이 됨.** v1은 수술 후 종양을 영구히 고정시켜
  재발이 구조적으로 불가능했습니다.
- **UFC.** v1의 "24시간 UFC"는 리셋되지 않는 누적 적분이었습니다(15일째
  값은 15일 총량). v2는 누적 적분을 24시간 간격으로 차분해 정확한 채뇨량을
  계산합니다.

---

## 치료 시나리오 (12종)

| # | 시나리오 | 보정 근거 |
|---|---------|----------|
| 1 | 무치료 쿠싱병 3년 자연경과 | 역사적 코호트 |
| 2 | 파시레오티드 600 µg SC BID | Colao 2012 NEJM (PASPORT) |
| 3 | 케토코나졸 400 mg BID | Castinetti 2014 JCEM |
| 4 | 메티라폰 750 mg q6h | Verhelst 1991 Clin Endocrinol |
| 5 | 오실로드로스탯 2→30 mg BID 적정 | Pivonello 2020 Lancet D&E (LINC 3) |
| 6 | 미페프리스톤 600 mg QD | Fleseriu 2012 JCEM (SEISMIC) |
| 7 | 카버골린 | Pivonello 2009 JCEM |
| 8 | 경접형동 수술(완전 절제) + 1.5년 회복 | Petersenn 2015 EJE · Berr 2015 JCEM |
| 9 | 잔존 종양 → 5년 내 재발 | Petersenn 2015 EJE |
| 10 | 이소성 ACTH + 오실로드로스탯 구조요법 | Isidori 2006 JCEM |
| 11 | 부신 선종 + 부신절제술 + 하이드로코르티손 | Nieman 2015 JCEM |
| 12 | 불응성 질환의 양측 부신절제술 (ACTH 상승 = Nelson 위험) | Ritzel 2013 JCEM · Reincke 2021 EJE |

진단 검사는 별도로 `cs_dst()`가 1 mg 야간 DST와 8 mg 고용량 DST를
실제 투여–채혈 시각(23:00 투여, 익일 08:00 채혈)으로 시뮬레이션합니다.

---

## 가상 시험 (Virtual trials)

`cs_vpop()` / `cs_vtrial()` 가 질환 중증도, 표적 감수성, 약물 청소율,
그리고 **부작용에 의한 용량 상한(`MAXRUNG`)** 까지 변동시킨 가상 집단에
대해 실제 시험의 적정 프로토콜(2주 간격 재평가)을 그대로 돌립니다.

보정 집단(`seed = 20261216`)에서 **77/77** 체크가 통과하고, 한 번도 본 적 없는
집단(`seed = 77001`)에서 12개 임상시험 엔드포인트 중 **10개**가 통과합니다.
실패한 2개(파시레오티드 UFC 정상화율)는
[`cs_validation_report.md`](cs_validation_report.md)에 한계로 명시했습니다.

---

## 구성 파일

| 구성요소 | 파일 | 사양 |
|---------|------|-----|
| 🗺️ 기계론적 지도 (DOT) | [`cs_qsp_model.dot`](cs_qsp_model.dot) | 220 노드, 15 클러스터, 263 엣지, 억제 29개(`arrowhead=tee`) |
| 🖼️ SVG | [`cs_qsp_model.svg`](cs_qsp_model.svg) | 벡터 |
| 🖼️ PNG | [`cs_qsp_model.png`](cs_qsp_model.png) | 150 dpi |
| ⚙️ mrgsolve 모델 | [`cs_mrgsolve_model.R`](cs_mrgsolve_model.R) | 39 ODE, 12 시나리오, 가상 시험 엔진 |
| 📊 Shiny 앱 | [`cs_shiny_app.R`](cs_shiny_app.R) | 8탭, 모델 파일을 source (중복 모델 없음) |
| 🔬 검증 하네스 | [`cs_validation.R`](cs_validation.R) | 77개 체크, 공개 수치 대조 |
| 📋 검증 결과 | [`cs_validation_results.csv`](cs_validation_results.csv) | 체크별 값·허용범위·출처 |
| 📄 검증 보고서 | [`cs_validation_report.md`](cs_validation_report.md) | v1 결함과 v2 결과 |
| 📚 참고문헌 | [`cs_references.md`](cs_references.md) | PubMed 70편, 70/70 검증 완료 |

---

## 실행 방법

```bash
# 모델 + 12개 시나리오 + 진단 검사 리포트
Rscript cushings-syndrome/cs_mrgsolve_model.R

# 공개 수치와의 대조 검증 (인자 = 가상 시험 1군당 환자 수)
Rscript cushings-syndrome/cs_validation.R 40

# Shiny 대시보드 — UTF-8 로케일에서 실행하십시오
LANG=C.UTF-8 Rscript -e 'shiny::runApp("cushings-syndrome/cs_shiny_app.R", port = 8080)'

# 지도 재렌더링
dot -Tsvg cushings-syndrome/cs_qsp_model.dot -o cushings-syndrome/cs_qsp_model.svg
dot -Tpng -Gdpi=150 cushings-syndrome/cs_qsp_model.dot -o cushings-syndrome/cs_qsp_model.png
```

필요 패키지: `mrgsolve`, `dplyr`, `tidyr`, `ggplot2`, `shiny` (그 외 없음).

---

## 진단 바이오마커 참고값

| 바이오마커 | 정상 | 쿠싱 증후군 | 단위 |
|-----------|------|------------|------|
| UFC 24 h | < 50 | > 50 (흔히 2-5배) | µg/24 h |
| LNSC (자정 타액) | < 4 | > 4 | nmol/L |
| 1 mg DST 코르티솔 | < 1.8 | > 1.8 (비억제) | µg/dL |
| 8 mg DST 억제율 | — | 쿠싱병 > 50 %, 이소성 < 50 % | % |
| 혈장 ACTH | 10-46 | ↑(뇌하수체/이소성) / ↓(부신) | pg/mL |
| 유리 코르티솔 분율 | 4-6 | 9-20 (CBG 포화) | % |
| 혈청 칼륨 | 3.8-5.0 | ↓(특히 이소성) | mmol/L |

---

*모델 생성: 2026-06-24 · 검증 및 v2 재작성: 2026-12-16 | Claude Code Routine | QSP Library [pipetcpt/qsp](https://github.com/pipetcpt/qsp)*
