# 쿠싱 증후군 QSP 모델 검증 보고서
# Cushing's Syndrome QSP Model — Validation Report

| 항목 | 내용 |
|------|------|
| 검증일 (UTC) | 2026-12-16 |
| 대상 디렉토리 | `cushings-syndrome/` |
| 검증자 | Claude Code (`claude-opus-5-5`, 세션 모델 `claude-opus-5`) · Claude Code Routine |
| 판정 | **FAIL (v1) → PASS (v2 재작성)** |
| 자동 점검 | `cs_validation_check.R` → **90 / 90 PASS** (`cs_validation_results.csv`) |
| 문헌 점검 | `python3 scripts/validate_refs.py cushings-syndrome/cs_references.md` → **59 / 59 OK** |
| Shiny | `testServer` 135 렌더 / 0 오류, headless Chromium 8탭 / 0 JS 오류 |

---

## 1. v1에서 발견된 결함 (What was wrong)

### 1.1 모델이 한 번도 컴파일된 적이 없음

`cs_mrgsolve_model.R`의 `[PARAM] @annotated` 블록이 `이름 = 값 : 설명` 형식으로 작성되어
있었습니다. mrgsolve가 요구하는 형식은 `이름 : 값 : 설명`이며, 현재 버전(2.0.1)에서는
빌드 첫 단계에서 중단됩니다.

```
Error: improper annotation format
 input: k_CRH_syn   = 0.06   : CRH synthesis rate constant (1/h)
```

`cs_shiny_app.R`에 들어 있던 두 번째(독립) 모델 사본도 같은 형식 오류를 갖고 있어,
**앱은 시작조차 할 수 없었습니다**(`mcode()`가 UI 생성 전에 실패).

형식을 고치면 다음 오류가 나타납니다.

```
Error in V1_pas_val(mod) : could not find function "V1_pas_val"
```

즉 v1 스크립트는 작성 이후 **단 한 번도 실행된 적이 없습니다.**

### 1.2 패치 후에도 "쿠싱 증후군"이 아니라 부신기능저하증

위 두 곳을 고쳐 강제로 돌린 v1의 *무치료 쿠싱병* 시나리오(15일째):

| 지표 | v1 결과 | 임상 쿠싱병 |
|------|---------|-------------|
| 유리 코르티솔 | **0.20 µg/dL** | 1.5–4 (총 코르티솔 20–30) |
| 혈장 ACTH | **1.9 pg/mL** | 40–100 |
| 수축기 혈압 | **92 mmHg** | 140–160 |
| 골격근 질량 | **1.8 kg** | 25–28 |
| T-score | −2.53 이후에도 계속 하강 | −0.5 ~ −1.5 |
| "24시간 UFC" | 5.2 µg (실제로는 누적값) | 100–250 |

원인:
* 코르티솔 합성 최대속도 `k_F_syn = 0.30 µg/dL/h`에 청소율 `k_F_pl_cl = 0.15 /h`가
  결합되어, ACTH가 아무리 높아도 정상상태 코르티솔이 **2 µg/dL를 넘을 수 없음**.
  초기값 25 µg/dL는 단순히 감쇠해 사라짐 → 기저값이 정상상태가 아님.
* 근육·골밀도 식에 합성항이 없거나(`dxdt_MUSCLE = k_musc_syn - k_musc_loss*GR*MUSCLE`에서
  GR 단위 불일치) 소실이 제한되지 않아 **근육이 1.8 kg까지, T-score가 무한정 하강**.
* 혈압 식 `k_BP_F*(F_PL - F_ss)`는 코르티솔이 정상 이하로 떨어지면 음의 구동력이 되어
  저혈압으로 수렴.

### 1.3 단위·차원 오류

* **농도 구획에 질량을 투여**: 모든 약물 구획(`A_KETO`, `A_OSILO`, `A_MIFE` 등)이 농도
  (µg/mL)로 선언되어 있는데 `ev(amt = 400)`으로 투여 → 케토코나졸 혈중 농도 **113 µg/mL**
  (임상 Cmax 4–6), 오실로드로스탯 **1.41 µg/mL**(임상 ~0.02), 파시레오티드 **58 ng/mL**
  (임상 ~10). 모든 약효는 Emax 포화 구간에 고정됨.
* `ka_pas`, `ka_keto`, `ka_mety`, `ka_osilo`, `ka_mife` 다섯 개 흡수속도상수가 선언만 되고
  **흡수 구획이 존재하지 않아 단 한 번도 사용되지 않음**(모든 투여가 중심구획 볼루스).
* GR 음성피드백 `pow(GR_eff/IC50_F_CRH, n)`에서 `GR_eff`는 GR 백분율(%), `IC50_F_CRH`는
  µg/dL — **서로 다른 단위의 비교**.
* `dxdt_ACTH_PIT`의 단위는 (pg/mL)/h²가 되어 차원이 맞지 않음.
* `UFC_ACC`는 리셋이 없는 누적 적분인데 `UFC_24h_ug`로 캡처되어 "24시간 UFC"로
  표기·도시됨.

### 1.4 참고문헌

55편 중 **39편의 PMID가 다른 논문**을 가리켰습니다(예: 7번 "The glucocorticoid receptor:
structure, function..." → PMID 20722562는 투석 환자의 동맥경직도 논문). 인용 자체가
존재하지 않거나 제목·연도·저널이 섞인 항목도 다수였습니다.

---

## 2. v2에서 한 일 (What was rebuilt)

### 2.1 구조

| 영역 | v1 | v2 |
|------|----|----|
| ODE 상태 | 21 (실행 불가) | **34** |
| 파라미터 | 70 | **120**(전부 주석·단위 명시) |
| 약물 | 5, 흡수구획 없음 | **6 + 히드로코르티손 보충**, 전부 depot→중심(필요시 말초) |
| 병인 | 스위치만 존재 | 쿠싱병·이소성 ACTH·부신 선종·정상 **4종 모두 임상 표현형 재현** |
| 코르티솔 결합 | 미사용 상수 | **Coolens(1987) 유리 코르티솔 식**(CBG 포화 → 비선형 UFC 증폭) |
| 적응 과정 | 없음 | **부신 질량**(ACTH 영양작용, 위축 t½ 23 h / 재성장 t½ 36 d),
  **정상 코르티코트로프 기능**(만성 고코르티솔에 침묵, 회복 t½ 144 d) |
| 교차검증 | 없음 | **독립 SciPy 구현**(`cs_reference_model.py`)과 전 상태 1e-4 이내 일치 |

새 상태: 11-데옥시코르티솔, DHEAS, 부신 질량, 저역통과 ACTH, 코르티코트로프 기능,
급성/만성 GR 신호, 혈청 칼륨, 내장지방·근육·BMD·혈압·혈당·인슐린, UFC 적분기.

### 2.2 임상 보정 (모두 `cs_validation_check.R`의 자동 점검)

| 목표 | 출처 | 모델 |
|------|------|------|
| 정상 08:00 코르티솔 / 자정 | Weitzman 1971, Debono 2009 | 11.9 / 2.45 µg/dL |
| 정상 ACTH 24h 평균 | — | 19.3 pg/mL |
| 코르티솔 생산량 10–20 mg/day | Esteban 1991 | 11.5 mg/day |
| 유리분율 (총 5 / 20 µg/dL) | Coolens 1987 | 4.96% / 8.90% |
| 정상 UFC 20–50 µg/24h | Nieman 2008 | 28.8 |
| 미치료 쿠싱병 mUFC 2–4×ULN | LINC-3 기저치 | 125 µg/24h (2.5×) |
| 쿠싱병 ACTH 40–100 | — | 71 pg/mL |
| 일주기 소실(자정 코르티솔 >7.5) | 진단기준 | 20.5 µg/dL, 타액 30.9 nmol/L |
| 오실로드로스탯 2 mg BID | LINC-3/LINC-4 | mUFC −60%, 49.7 µg/24h(정상화) |
| 메티라폰 500 mg q6h | Daniel 2015 | mUFC −49% |
| 케토코나졸 400 mg q8h | Castinetti·SONICS | mUFC −63%, DHEAS −55%, 저칼륨혈증 없음 |
| 파시레오티드 0.6 mg BID | Colao 2012 | mUFC −47%, ACTH −52%, 혈당 +0.68 mmol/L |
| 미페프리스톤 600 mg QD | SEISMIC | 코르티솔 +17%, ACTH +63%, UFC +34%, 혈당 −1.39, 혈압 유지, K⁺ −0.17 |
| 수술 후 이차성 부신기능저하 | Berr 2015 | 7일째 아침 코르티솔 4.7 µg/dL, 최저 0.75, 18개월에 HPA 회복 |
| 경구 HC 20 mg 최고 농도 | — | 44.9 µg/dL |

가상 집단(n=40, 개체간 CV 30%)에서 시작용량 그대로 84일 투여 시 생화학적 관해율은
오실로드로스탯 60%, 메티라폰 20%, 파시레오티드 15%, 미페프리스톤 0%로,
파시레오티드 600 µg BID의 6개월 정상화율 15%(Colao 2012)와 일치합니다.

### 2.3 모델이 "맞히는" 비자명한 현상 (emergent)

1. **스테로이드 합성 억제제의 ACTH 탈출**: 코르티솔이 떨어지면 피드백이 풀려 선종 ACTH가
   11% 상승하고 부분적으로 차단을 상쇄.
2. **11-데옥시코르티솔 축적**(메티라폰·오실로드로스탯 2.6–3.1배)과 그에 따른
   **저칼륨혈증**(−0.32 mmol/L) — 케토코나졸은 상류(CYP17A1)를 막으므로 축적도 저칼륨혈증도
   없고 대신 **DHEAS가 55% 감소**.
3. **미페프리스톤의 역설**: 코르티솔·ACTH·UFC가 모두 올라가지만 혈당은 1.4 mmol/L 떨어지고
   혈압은 MR 경로 때문에 정상화되지 않음.
4. **파시레오티드 고혈당**: 코르티솔이 내려가는 동안에도 혈당이 올라감(인슐린 분비 억제).
5. **수술 후 부신기능저하**: 종양만 제거했는데 코르티솔이 1 µg/dL 아래로 떨어지고
   9–18개월에 걸쳐 회복 — 느린 코르티코트로프/부신 적응 상태에서 자연스럽게 발생.
6. **CBG 포화**: 총 코르티솔이 2.7배가 될 때 UFC는 4.3배가 됨.

### 2.4 교차검증·수치 안정성

* `cs_reference_model.py`(SciPy LSODA)와 mrgsolve 구현을 12개 시나리오(건강·3병인·6약물·
  히드로코르티손·수술 후 540일)에서 전 상태 비교 → **최대 상대차 < 1e-4**.
* 모든 시나리오에서 음수 상태 없음, UFC 적분기 = 배설률의 적분(상대오차 < 2e-3).
* `hmax` 0.1/0.5/자동, `rtol` 1e-6~1e-10에서 결과 불변(상대차 < 1e-3).
* 4개 병인 모두 30일 동안 기저값 표류 < 1e-2% → 진짜 주기적 정상상태.

### 2.5 Shiny

앱은 더 이상 모델을 복제하지 않고 `cs_mrgsolve_model.R`을 `source`합니다(v1의 사본 drift
재발 방지). 8탭(환자 프로파일 · HPA축/일주기 · 약물 PK · 생화학 반응 · 임상 엔드포인트 ·
시나리오 비교 · 수술과 관해 · 가상 집단).
`shiny::testServer`에서 7가지 입력 조합 × 19 출력 = **135 렌더 전부 성공**,
headless Chromium에서 8탭 전부 렌더되고 **JS 오류 0건**, 가상 집단 실행도 정상.

### 2.6 지도(DOT)

210 노드 / 258 엣지 / 13 클러스터. v2 상태에 맞춰 **부신 질량 적응·코르티코트로프 기능·
DHEA-S·MR 활성화와 저칼륨혈증·히드로코르티손 보충** 노드와 17개 엣지를 추가했고,
약물 라벨을 모델 파라미터(파시레오티드 Emax 80%, 오실로드로스탯 Emax 97% 등)로 교정했습니다.
또한 `splines=ortho` 때문에 **모든 엣지 라벨이 렌더링에서 누락되던 문제**를 발견해
`splines=spline`으로 바꾸고 SVG/PNG(150 dpi)를 다시 생성했습니다.

### 2.7 참고문헌

59편을 새로 수집해 PubMed E-utilities로 제목 대조 검증(**59/59 OK**)하고, 파라미터 ↔ 근거
매핑 표를 추가했습니다. 검증 과정에서 공용 스크립트 `scripts/validate_refs.py`가
(1) 단독 저자(`Fariello RG`)와 (2) 두 단어 제목(Lancet "Cushing's syndrome.")을
오탐하던 문제를 고쳤습니다(다른 5개 질환 파일로 회귀 테스트 완료).

---

## 3. 남은 한계 (Known limitations)

1. **수술 직후 급성기**: 실제로는 24–48시간 안에 코르티솔이 <5 µg/dL로 떨어지지만, 모델은
   부신 기능 위축이 율속단계여서 1주일(4.7 µg/dL)이 걸립니다. 1일째 값은 8.2 µg/dL입니다.
2. **박동성(ultradian) 분비 없음**: CRH/ACTH의 60–90분 주기 펄스는 모델링하지 않았고
   일주기 성분만 포함합니다. 따라서 단일 측정의 변동성은 과소평가됩니다.
3. **부신 선종**에서 ACTH가 완전히 억제되지 않습니다(2.0 pg/mL, 임상에서는 측정한계 미만).
4. **알도스테론/RAAS**는 명시적 상태가 아니라 유리 코르티솔·11-데옥시코르티솔 대리변수로
   칼륨·혈압에 반영됩니다. 오실로드로스탯의 CYP11B2 억제(알도스테론 감소)는 별도로
   모델링되지 않았습니다.
5. **용량 적정(titration)** 알고리즘은 포함하지 않았습니다. 임상시험의 최종 정상화율은
   적정 후 값이므로, 고정 시작용량으로 계산한 가상 집단 관해율은 그보다 낮습니다.
6. 체중·BMI, 감염 위험, 정신증상, 혈전증은 지도에는 있으나 ODE로는 구현하지 않았습니다.

---

## 4. 재현 방법 (Reproduce)

```bash
cd cushings-syndrome
Rscript cs_mrgsolve_model.R                 # 4개 병인 + 7개 치료 시나리오 요약
Rscript cs_validation_check.R               # 90개 점검 → cs_validation_results.csv
python3 cs_reference_model.py               # 독립 SciPy 구현의 정상상태 요약
python3 ../scripts/validate_refs.py cs_references.md
LANG=C.UTF-8 Rscript -e "shiny::runApp('cs_shiny_app.R', port = 8080)"
dot -Tsvg cs_qsp_model.dot -o cs_qsp_model.svg
dot -Tpng -Gdpi=150 cs_qsp_model.dot -o cs_qsp_model.png
```

`cs_validation_check.R`는 Python 참조 구현을 먼저 실행해(약 2분) 궤적 CSV를 만든 뒤
mrgsolve 결과와 비교합니다. 이미 만들어 둔 CSV가 있으면 `CS_PY_REF=<경로>`로 건너뛸 수
있습니다.
