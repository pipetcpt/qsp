# Elevated Lipoprotein(a) QSP 모델 검증 보고서
## Validation report — `elevated-lipoprotein-a/`

| | |
|---|---|
| **검증일 (Date)** | 2026-12-18 |
| **검증 모델 (Validator)** | Claude Code · `claude-opus-5-5` (Claude Opus 5.5) |
| **대상 (Target)** | `lpa_mrgsolve_model.R` (50 ODE) · `lpa_shiny_app.R` (10 tabs) · `lpa_qsp_model.dot` (152 nodes) · `lpa_references.md` (117 refs) |
| **판정 (Verdict)** | **FAIL → PASS** (v1 had three silently inert arms; v2 fixes them and passes 76/76 checks) |
| **재현 (Reproduce)** | `Rscript lpa_validation_checks.R` → `76 PASS / 0 FAIL` |

---

## 1. 요약 (Summary)

이 모델은 구조·문서화 수준이 매우 높았고 미분방정식 자체에는 오류가 없었다.
그러나 **문서가 약속한 기능 세 가지가 실제로는 전혀 작동하지 않고 있었다.**
세 가지 모두 "값이 틀렸다"가 아니라 "효과가 정확히 0이었다"는 종류의 결함이라
출력만 보아서는 드러나지 않았고, 파라미터를 흔들어 보는 76개 독립 점검을
돌려서야 나타났다.

The model was unusually well constructed and its 50 ODEs were sound. What the
76-check suite found was not a wrong number but three arms whose effect was
*identically zero* while the annotations promised otherwise.

| | 결함 (Defect) | 증상 (Symptom) | 수정 (Fix) |
|---|---|---|---|
| **(f)** | 후천적 동반질환 4개 전부 무효 | `FNEPH = 2.5` 가 전사를 3배(TRANS 0.521→1.303)로 올려도 기저 Lp(a) 는 **250.0000 nmol/L 그대로** | 기저 역산(back-solve)을 2단계로 분리 |
| **(g)** | 신기능 축 무효 (단위 오류) | `KEGFRD = 2.7e-5 /day` 는 주석의 "~1/yr" 보다 **100배 느림** → 62년에 eGFR 0.6 감소, `RENF` 가 1.000 에서 움직이지 않음 | `1.20e-3 /day` (0.44/yr) |
| **(h)** | 섬유소용해 축의 기준점 오류 | `LNHR` 이 `(LYSRES − 1.0)` 을 썼으나 비교군 자체가 1.071 | `LYSREF = 1.0714` 추가 |

문헌 쪽에서는 **117개 중 41개 항목에 문제**가 있었다 (잘못된 PMID 36개,
PMID 없음 5개). 대부분은 진짜 논문을 가리키되 PMID가 1~3 어긋난 형태였다
(예: 7961824 → 7961823). 4편은 아예 존재하지 않는 논문이었다.
수정 후 **PMID 가 달린 112개 전부가 PubMed 제목과 일치**한다.

Shiny 앱에서는 **치명적 버그 2개**를 찾아 고쳤다.

---

## 2. 결함 (f) — 후천적 동반질환 4개가 정확히 무효였던 이유

`$MAIN` 의 번역속도 역산이 다음과 같았다.

```c
MRNAS = KTX*gFIL60*FTHY*FSEX*FNEPH*FLIV/KDMR;
gKTL  = SECN*(KSEC*gSECEFF + KDEGP)/(KSEC*gSECEFF*MRNAS);
```

`FTHY·FSEX·FNEPH·FLIV` 곱이 **분자(전사)와 분모(역산) 양쪽에 동시에 등장**하므로
항등적으로 소거된다. `FNEPH` 을 2.5로 두면 `TRANS` 는 0.521 → 1.303 으로
실제로 2.5배가 되지만 `gKTL` 이 같은 비율로 내려가 기저 Lp(a) 는 소수점
넷째 자리까지 250.0000 으로 고정되었다. 즉 **문서화된 환자 공변량 4개가
아무 일도 하지 않았다.**

### 수정 — 기저를 2단계로 분리

`gKTL` 은 **기준 후천상태**(갑상선 정상·신증후군 없음·간기능 정상·`IL6EXO = 0`)
에 대해서만 역산하고, 공변량은 고정된 `gKTL` 위에서 작용하게 했다.
조립이 LDL 로 포화되어 있어 생산 사슬이 선형이므로 새 기저는
`LSS = LPA0·FCOV·FIL6(LSS)/FI6R` 의 고정점이며, `$MAIN` 에서 Picard 반복으로
푼다 (개루프 이득 0.045 이므로 즉시 수렴).

이제 `LPA0` 의 의미가 **"후천 요인이 모두 중립일 때의 유전적 Lp(a)"** 로
명확해졌고, 공변량은 기저 자체를 움직인다.

| 공변량 | 설정 | 모델 기저 Lp(a) | 문헌 | 참고문헌 |
|---|---|---|---|---|
| 신증후군 | `FNEPH = 2.5` | 250 → **635 nmol/L** (×2.54) | ×2-3 | Wanner 1993 [PMID 8328733] |
| 갑상선 기능 저하 | `FTHY = 1.25` | 250 → **314 nmol/L** (+25.6%) | +20-25% | de Bruin 1993 [PMID 8421075] |
| 호르몬 대체요법 | `FSEX = 0.80` | 250 → **199 nmol/L** (−20.4%) | ~−20% | Anagnostis 2017 [PMID 28364865] |
| 간경변 | `FLIV = 0.5` | 250 → **123 nmol/L** (−50.8%) | 합성능 저하 시 감소 | Konishi 2020 [PMID 32203743] |
| 류마티스 관절염 | `IL6EXO = 18` | 250 → **307 nmol/L** (+22.7%) | RA 에서 상승 | MEASURE |

부수적 성과가 하나 더 있다. ×2.5 가 아니라 **×2.54** 가 나오는 초과분이
Lp(a)→OxPL→IL-6→LPA 되먹임 고리의 실제 이득이다. 역산이 고리의 일부까지
상쇄하고 있었기 때문에 v1 이 보고하던 개루프 이득 0.019 는 과소평가였고,
**참값은 0.045** 다. 여전히 임계값보다 한 자릿수 이상 낮아 "고리는 실재하지만
약하다"는 모델의 결론은 유지되며, 이제 그 결론이 측정 가능한 형태로 드러난다.

RA 시나리오도 의미가 달라졌다. 이전에는 기저가 250 으로 강제된 상태에서
약효만 재현했지만, 이제 **같은 방정식이 RA 환자의 높은 기저(307)와 치료
반응(−33.0%)을 동시에** 만들어낸다.

---

## 3. 결함 (g) — 신기능 축의 단위 오류

```
KEGFRD : 2.7e-5 : eGFR decline (mL/min/1.73m2 per day; ~1/yr)
```

주석은 "연간 1" 이라고 했지만 `2.7e-5 /day × 365.25 = 0.0099 /yr` 로
**100배 느리다.** 62 모델년(18→80세) 동안 eGFR 이 90 → 89.4 로 0.6 밖에
떨어지지 않아 `RENF` 는 1.000 에서 사실상 움직이지 않았고, Lp(a) 청소율의
76% 를 차지하는 `KOTH_LPA` 가 전 생애에 걸쳐 전혀 저하되지 않았다.

`1.20e-3 /day` (0.44 mL/min/yr) 로 수정했다. 이 값은 80세 eGFR 을 62.9 로
놓아 인구 평균(~60-70)과 맞고, 다른 어떤 것도 바꾸지 않은 채 Lp(a) 가
18→80세에 250 → 276 nmol/L (**+10.3%**) 로 완만히 상승하는 관찰 소견을
LDLR-비의존 경로가 스스로 만들어내게 한다.

---

## 4. 결함 (h) — 섬유소용해 축의 기준점

`LNHR` 은 `BSLOW·(PLAQUE − PAVREF) + BFAST·(VULN − VULNREF) + WARM3·BLYS·(LYSRES − 1.0)`
였다. 앞의 두 항은 저-Lp(a) 비교군의 실제 값을 기준으로 삼는데, 세 번째 항만
1.0 을 썼다. 그러나 `LYSRES` 는 `PLGOCC` 와 PAI-1 로 구동되어 **그 비교군에서
1.071 로 안정**한다 (65세 측정값 1.0706). 비교군이 자기 자신에 대해 위험을
지고 있었던 셈이다. `OXREF·NECREF·PAVREF·VULNREF` 와 대칭이 되도록
`LYSREF = 1.0714` 를 추가했다. 보고되는 어떤 수치에도 0.01 ln-HR 미만의
영향이며, 중요해서가 아니라 틀렸기 때문에 고쳤다.

---

## 5. 검증 스위트 (76/76 PASS)

`lpa_validation_checks.R` — 각 점검은 모델 출력을 **발표된 범위**와 대조한다.
모델 파일의 주석이 주장하는 값이 아니라 문헌 값과 비교한다.

| 영역 | 개수 | 내용 |
|---|---|---|
| 구조·정상상태 (S) | 9 | 2년 표류 <0.5%, FCR 0.25/day 및 농도 불변성, LDLR 의존분율 24%/86%, 조립 포화 97.6%, 영-용량 음성대조 |
| 지질강하 약리 (D) | 8 | 스타틴 역설 +8.4%, 에제티미브 −6.3%, 에볼로쿠맙 Lp(a) −30.0% / LDL-P −59.3% / LDLR ×2.73 |
| RNA·조립 (R, A) | 10 | 펠라카르센 13주 −80.7%, 올파시란 −96.5%, 단회 투여 48주 −84%, 무발라플린 intact −84.4% / 유리 apo(a) ×4.09 |
| 기타 약물 (O, I, P) | 8 | 니아신 −19.2%, 오비세트라핍 LDL-C/HDL-C, RESCUE −26.4%/hsCRP −92.9%, MEASURE −33.0%, 성분채집술 최저점 −66.6% · 참 시간평균 −33.8% |
| 측정·화학양론 (M) | 10 | apo(a) 분자량, 환산계수 범위, 항체 편향 비, 분비효율 기울기, Lp(a)-C 분율, 입자/정체 점유율 |
| 염증 고리 (L) | 2 | 긴장성 IL-6 승수 1.33, 개루프 이득 0.045 |
| 생애·위험 (K) | 6 | 65세 HR 2.18, PAV 44.5 vs 30.0, 5년 RRR 21.2%, MR RRR 54.1%, 비율 2.55배 |
| 대동맥판막 (V) | 7 | 80세 AVC 1597 AU · AVA 0.81 · MG 61.2, 30세 시작 87% 예방 / 60세 시작 14% |
| 신기능 (N) | 2 | 80세 eGFR 62.9, 생애 Lp(a) +10.3% |
| 용량반응 (Q) | 3 | 펠라카르센·올파시란 단조성 |
| 공변량 (C) | 9 | 위 표의 다섯 가지 + 기준환자 정확성 + 선형성 + HoFH 스타틴 예측 |

**결과: 76 PASS / 0 FAIL.** `lpa_validation_results.csv` 에 전체 표가 있다.

---

## 6. Shiny 앱 (`lpa_shiny_app.R`)

### 찾은 버그

1. **모델 구동 블록이 앱 시작 때마다 실행되었다.**
   앱은 `LPA_MODEL_ONLY <- TRUE` 로 가드를 세운 뒤
   `source("lpa_mrgsolve_model.R", local = FALSE)` 를 부른다. 그런데
   `local = FALSE` 는 **전역 환경**에서 평가하는 반면 app.R 자체는 자식 환경에서
   평가되므로, 모델 파일 쪽에서 `exists("LPA_MODEL_ONLY", inherits = TRUE)` 가
   거짓이 되어 RUN 1-4 전체(62년 생애 시뮬레이션 2회 포함)가 매번 돌았다.
   `assign("LPA_MODEL_ONLY", TRUE, envir = globalenv())` 로 수정.
2. **PK 탭이 특정 선택에서 죽었다.** 약을 고르지 않거나 성분채집술만 고르면
   `filter(value > 0)` 뒤 데이터가 비어 `facet_wrap` 이
   *"Faceting variables must have at least one value"* 로 실패했다. 안내 문구로
   대체. 같은 자리에서 **니아신 혈중농도가 아예 그려지지 않던 누락**도 발견해
   `CNIA` 를 추가했다.

### 추가한 것

(f) 수정으로 공변량이 살아났으므로 사이드바에 **갑상선·성호르몬·신증후군·
간기능** 선택을 추가했다.

### 시험 결과

- `testServer` — 입력 6세트 × 출력 18개 = **108/108 통과**, 모든 세트에서
  Lp(a) 궤적이 유한.
- Chromium(Playwright) — **탭 10개 전부 렌더, 콘솔 오류 0건.**
  브라우저에서 신증후군을 선택하고 실행하면 입자농도가 250.0 → 634.7 nmol/L
  로 바뀌는 것까지 확인(공변량 수정의 end-to-end 확인).

---

## 7. 참고문헌 (`lpa_references.md`)

`scripts/validate_refs.py` 로 전수 대조.

| | 검증 전 | 검증 후 |
|---|---|---|
| 제목 일치 | 76 / 117 | **112 / 117** |
| PMID 불일치 | 36 | **0** |
| PMID 없음 | 5 | 5 (책 챕터 1편 + 참고문헌이 아닌 "미해결 질문" 4항목) |

불일치 36건 중 29건은 PMID 가 1~3 어긋난 형태였다 — 인용 자체(저자·제목·
학술지·권·쪽)는 정확한데 식별자만 틀린 경우로, 실제 논문을 확인해 교체했다.

| # | 잘못된 PMID | 올바른 PMID |
|---|---|---|
| 17 | 7961824 | 7961823 (White & Lanford, JBC 1994) |
| 18 | 8132644 | 8132643 |
| 20 | 8366118 | 8366120 (Koschinsky, JBC 1993) |
| 21 | 9601053 | 9601051 (Gabel & Koschinsky) |
| 22 | 11469568 | 11473115 (Becker, JBC 2001) |
| 38 | 8696954 | 8696952 (Kostner, ATVB 1996) |
| … | (전체 29건) | |

**나머지 7건은 서지사항 자체가 틀렸거나 존재하지 않는 논문이었다.**

| # | 문제 | 교체 |
|---|---|---|
| 30 | *Curr Opin Lipidol* 2017 "a story of dogma, extrapolation and controversy" — 존재하지 않음 | Reyes-Soffer, **"The metabolism of lipoprotein(a): an ever-evolving story"** *J Lipid Res* 2017 [PMID 28720561] |
| 35 | Nielsen, *Eur Heart J* 2019 Copenhagen AVS — 존재하지 않음 | **Kamstrup, *JACC* 2014** [PMID 24161338] |
| 37 | Kronenberg, *Am J Kidney Dis* 1996 "Lipoprotein(a) in renal disease" — 존재하지 않음 | Kronenberg, *Clin Exp Nephrol* 2014 [PMID 24129557] — `RENF` 항의 근거 |
| 81 | Nicholls, *Nat Med* 2025 BROADWAY — 권·쪽·학술지 오류 | **Nicholls, *NEJM* 2025;393(1):51-61** [PMID 40337982] |
| 90 | 제목·권·쪽 오류 | Nissen, **"Lepodisiran — a long-duration siRNA…"** *NEJM* 2025;392(17):1673-83 [PMID 40162643] |
| 107 | Burgess & Davey Smith, *Eur J Prev Cardiol* 2018 adiposity MR — 존재하지 않음 | Konishi, *Atherosclerosis* 2020 [PMID 32203743] — 비어 있던 `FLIV` 근거를 채움 |
| 113 | Nissen, *Am Heart J* 2024 OCEAN(a)-Outcomes — 존재하지 않음 | **O'Donoghue, *Am Heart J* 2022;251:61-9** [PMID 35588897] |

88번(zerlasiran)과 112번(Lp(a)HORIZON)은 논문은 실재했으나 저자·권·쪽이
틀려 함께 바로잡았다.

---

## 8. 기계론적 지도 (`lpa_qsp_model.dot`)

152 노드 · 17 클러스터 · 208 에지. 선언되지 않은 에지 종점 없음.
`dot` 로 SVG/PNG(150 dpi) 재렌더.

내용 수정:
- 클러스터 11(후천적 수정인자)의 각 노드에 **실제로 구현된 파라미터 이름과
  측정값**을 붙였다. 이전에는 서술만 있고 모델과 연결되지 않았으며, 바로 그
  단절이 결함 (f) 가 눈에 띄지 않은 이유이기도 하다.
- 클러스터 4 의 신장 노드에 `RENF = 0.6 + 0.4·eGFR/eGFR₀` 수식을 명시.
- 개루프 이득 0.019 → **0.045**, RESCUE/MEASURE 수치를 측정값으로 갱신.

---

## 9. 바뀌지 않은 것 (What survived unchanged)

검증의 결론은 "모델이 틀렸다"가 아니다. 50개 미분방정식, 화학양론, 검사
편향 논증, 아이소폼-분비효율 관계, 플라크/판막 2-시정수 구조는 전부 그대로
통과했고, 문서가 주장하던 대부분의 ACHIEVED 값은 mrgsolve 출력과 소수점
첫째 자리까지 일치했다. 이 모델의 핵심 주장 — **입자 1종, 율속단계 1개,
작용 팔 3개, 눈금 2개** — 는 검증 후에도 그대로 선다.

생애 결과는 신기능 축이 살아나면서 소폭 이동했다 (65세 HR 2.29 → 2.18,
5년 RRR 20.0% → 21.2%, MR/시험 비율 2.65 → 2.55배, 80세 AVC 1558 → 1597 AU).
방향과 결론은 모두 동일하다.

### 남은 한계 (Unchanged limitations)

- `RFREE` 기본값 1.0 에서 모델은 KRAKEN 의 검사 불일치를 **과소설명**한다
  (−80.3% vs 관찰 −70%). 표를 맞추려 3.8 로 조정하지 않고 열어 두었다.
- 성별 자체는 없다 (`FSEX` 는 성호르몬 상태 승수이지 성별 공변량이 아니다).
- 단일 발현 아이소폼, LPL/중성지방 축 없음, 플라크 기하 없음,
  aspirin-rs3798220 약물유전학 없음.
- 섬유소용해 축은 의도적으로 낮게 가중(`WARM3 = 0.25`)되어 있다 — MR 이
  Lp(a)-VTE 연관을 보이지 않기 때문이며, 모델은 시험관 생물학이 아니라
  근거를 따른다.
