# 남성형·여성형 탈모 (Androgenetic Alopecia, AGA) — QSP Model v2.0

[![AGA Mechanistic Map](aga_qsp_model.png)](aga_qsp_model.svg)

> **Validated 2026-12-11** by Claude Code (`claude-opus-5-5`). v1 did not compile, and once patched every treatment arm started from the wrong state, so its published numbers were never produced by the R code. See [aga_validation_report.md](aga_validation_report.md): v2 passes 44/51 checks, and every miss is documented.

---

## 개요 (Overview)

**안드로겐성 탈모(AGA)** 는 모낭이 "없어지는" 병이 아니라 **작아지는(소형화)** 병입니다. 두피 DHT가 유전적으로 민감한 모유두의 안드로겐 수용체를 자극하면 DKK-1·TGF-β·PGD2가 늘고, 모낭은 주기마다 한 단계씩 종모 → 중간모 → 연모로 작아지며, 늦게야 섬유화된 흔적(stela)만 남기고 소실됩니다. 크기는 휴지기에서 새 성장기로 넘어가는 순간에만 바뀌므로, 질환은 달력이 아니라 **모발 주기 시간** 위에서 진행합니다.

AGA is follicle miniaturisation. Scalp DHT acting on androgen receptors in genetically susceptible dermal papillae raises DKK-1, TGF-β and PGD2. At each cycle a follicle can step down from terminal to intermediate to vellus, and only late is it lost. Size changes only when a follicle leaves telogen, so the disease runs on cycle time: a terminal follicle (cycle ~3 years) has few chances to shrink per decade, while a vellus follicle (cycle ~5 months) has several chances per year to re-enlarge under treatment.

---

## 모델 구조 (Model structure, v2)

**50 ODEs · 시간 단위 day · 표적면적 5.07 cm² (모낭 1268개) · 19개 시나리오 · 51개 검증 항목**

| 구성 | 상태변수 | 내용 |
|---|---|---|
| PK (12) | FING, FINC, FINSK, FINT · DUTG, DUTC, DUTP · MXSK, MXDF, MXSF, MXDC · SPIC | 경구/국소 피나스테리드, 두타스테리드 2-구획, 국소·경구 미녹시딜(모낭 SULT1A1 및 간 황산화로 활성화), 스피로노락톤(카레논) |
| 5α-환원효소 (8) | E1, EI1, E2, EI2 (전신) · E1S, EI1S, E2S, EI2S (두피) | 기전기반 준비가역 억제: 부가체 t½ 30일, 효소 재합성 t½ 2일 |
| 내분비 (4) | LH, TST, DHTS, DHTC | 생식샘 음성되먹임, 혈청 DHT(전신 59.5 % + 피부 40.5 %), 두피 DHT |
| 모유두 신호 (4) | ARN, DKK1, PGD2, WNT | AR 신호 × 유전감수성 GS → 억제 구동력 ARD |
| 전신 지표 (5) | PSA, EST, SEB, MAP, HTR | PSA, 에스트라디올, 피지, 평균동맥압, 다모증 |
| 모낭 (17) | A/C/T × {종모, 중간모, 소형중간모, 최근 연모, 고착 연모} · LOST · CSHED | 성장기·퇴행기·휴지기 × 5개 크기 등급, 소실, 누적 탈락모 |

### 핵심 수식

```
E_free,ss  = k_deg / (k_deg + <k_on · C>)                 (평균 농도가 결정)
ARD        = 0.82 · DKK1 + 0.18 · PGD2signal + ARIND       (억제 구동력)
p_down     = PDMAX · ARD                                   (휴지기 탈출 시 한 단계 축소)
p_up       = [PUMAX · (1 − ARD) + PUMX · mx] · w_class      (회복; mx = 미녹시딜 황산염 Emax)
p_loss     = PLOSS · ARD  (연모만),   p_age: 최근 연모 → 고착 연모 (일방향)
TAHC       = 종모 + 중간모 + 소형중간모   (임상시험의 표적면적 모발수)
```

기준 환자는 가정하지 않고 **키워서** 만듭니다: GS 1.1인 18세의 온전한 두피에서 무치료로 시작해 표적면적 모발수가 Kaufman 1998의 기저값 876개에 도달하는 시점(35.5세)을 치료 시작점으로 씁니다.

---

## 주요 결과 (Key v2 results)

| 지표 | 관측 | 모델 |
|---|---|---|
| 피나스테리드 1 mg − 위약, 1년 / 2년 (Kaufman 1998) | +107 / +138 | +95 / +147 |
| 위약 / 피나스테리드, 192주 모발수 변화 (Price 2006) | −13.0 % / +7.2 % | −15.7 % / +9.1 % |
| 모발 무게 순효과 / 모발수 순효과 비 (Price 2006) | 2.27 | 2.56 |
| 혈청 DHT, 피나스테리드 0.05 · 0.2 · 1 · 5 mg (Drake 1999) | −49.5 · −68.6 · −71.4 · −72.2 % | −47.5 · −63.4 · −70.6 · −75.0 % |
| 혈청 DHT, 두타스테리드 0.5 mg (Clark 2004) | −94.7 % | −97.6 % |
| 국소/경구 피나스테리드 혈청 DHT 감소비 (Piraccini 2022) | 0.62 | 0.62 |
| 국소 미녹시딜 5 % / 2 % 효과비 (Olsen 2002) | 1.45 | 1.36 |
| PSA, 피나스테리드 1 mg 48주 (D'Amico 2007) | ×0.50–0.60 | ×0.57 |
| 폐경 후 여성 피나스테리드 − 위약 (Price 2000) | 차이 없음 | +6 |

치료 시나리오 (위약 대비 표적면적 모발수, 1년): 피나스테리드 0.2 / 1 / 5 mg +83 / +95 / +101 · 두타스테리드 0.5 mg +123 · 국소 피나스테리드 스프레이 +95 · 국소 미녹시딜 5 % 반응군 +115 / 비반응군 +28 / 인구평균 +62 · 경구 미녹시딜 5 mg +85 · 피나스테리드 + 미녹시딜 +117 · 주 4회 복용 +78 · 2년 늦은 시작은 5년째 −78개 손실.

## 남은 불일치 (Known misses)

- 두타스테리드 두피 DHT −92 % (문헌 −51 ~ −79 %): 두피의 5AR-비의존 DHT 경로가 작음.
- 피나스테리드 0.01 / 0.05 mg 두피 DHT: 질량작용 결합으로는 Drake 자료의 급격한 용량반응을 재현하지 못함.
- 말단모:연모 비 6.7 (Whiting 1993 생검 1.7), 비성장기 비율 29.6 % (phototrichogram 38–40 %).
- 두타스테리드 − 피나스테리드 24주 +25 (NMA 36, CI 26–47), 모발 무게 순효과 +63 % (+46 %).
- 경구 미녹시딜 1 mg은 효과가 거의 없음(역치형 Emax, Hill 4.96) — 저용량 경구 미녹시딜의 임상 효과를 과소평가함.

---

## 파일 (Files)

| 파일 | 내용 |
|------|------|
| [`aga_mrgsolve_model.R`](aga_mrgsolve_model.R) | v2 모델, 시나리오(`aga_scenarios`), 검증(`aga_validate`), `main_aga()` |
| [`aga_calibration.csv`](aga_calibration.csv) | 51개 검증 항목: 관측값·모델값·허용범위·PMID·종류(fitted/held-out/structural) |
| [`aga_validation_output.txt`](aga_validation_output.txt) | `main_aga()` 콘솔 출력 |
| [`aga_validation_report.md`](aga_validation_report.md) | 검증 보고서 |
| [`aga_shiny_app.R`](aga_shiny_app.R) | Shiny 대시보드 — 11개 탭 |
| [`aga_qsp_model.dot`](aga_qsp_model.dot) · [SVG](aga_qsp_model.svg) · [PNG](aga_qsp_model.png) | 기계론적 지도 (162 노드, 17 클러스터) |
| [`aga_references.md`](aga_references.md) | 참고문헌 78편 (PMID 전부 검증) |

```bash
Rscript -e 'source("aga_mrgsolve_model.R"); main_aga(".")'   # 검증 + 시나리오
Rscript -e 'shiny::runApp("aga_shiny_app.R")'                # 대시보드
```
