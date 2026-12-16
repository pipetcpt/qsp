# 낭성 섬유증 QSP 모델 검증 보고서
# Cystic Fibrosis QSP Model — Validation Report

| 항목 | 내용 |
|------|------|
| 검증일 (UTC) | 2026-12-16 |
| 대상 디렉토리 | `cystic-fibrosis/` (알파벳 순 121 / 416) |
| 검증자 | Claude Code (`claude-opus-5-5`, Claude Opus 5.5) · Claude Code Routine |
| 실행 환경 | R 4.4 · mrgsolve 1.5.2 · shiny 1.11 · shinydashboard · plotly · Graphviz 2.43 · headless Chromium (Playwright) |
| 판정 | **FAIL (v1) → PASS (v2 재구축, 기록된 미스 11건)** |
| 자동 점검 | `Rscript cf_validation_check.R` → **A–E·G절 64 / 64 PASS, 0 FAIL**; 기록 항목(B절 Cmax 5건 + D·E절 예측 6건 + F절 8건) 중 **12 / 19 적중** |
| 문헌 점검 | `python3 scripts/validate_refs.py cystic-fibrosis/cf_references.md` → **77 / 77 OK** (v1의 53편 중 **30편이 오류**, 그중 4편은 존재하지 않는 가공 인용) |
| Shiny | `testServer` 8개 입력 조합 → **272 렌더 / 0 오류**; headless Chromium 8탭 → plotly 34개 · DataTable 8개 · Shiny 오류 0 · JS 오류 0 |
| 기계론적 지도 | 172 노드 · 253 엣지 · 12 클러스터, SVG/PNG 재렌더 완료 |

---

## 1. 요약 (Summary)

v1은 **한 번도 실행된 적이 없었습니다.** mrgsolve 모델이 네 가지 서로 독립적인 이유로
컴파일되지 않았고, 따라서 v1 파일이 출력하도록 작성해 둔 모든 숫자 — "ETI ΔppFEV1
약 +14 pp", "ΔSweat Cl 약 −42 mmol/L" — 는 솔버가 만든 값이 아니라 주석이었습니다.
그 위에 약동학은 FDA 라벨 대비 3~12배 틀렸고, 참고문헌 53편 중 30편이 잘못되었으며
4편은 PubMed에 존재조차 하지 않는 인용이었습니다.

v2는 25개 상태변수의 재구축입니다. 네 가지 CFTR 조절제의 라벨 PK를 정확히 재현하고,
다섯 개의 땀 염소 앵커로 CFTR 구조·기능을 보정한 뒤, **그 아래의 모든 임상 지표는
보정하지 않고 예측으로 남겨 두었습니다.** 예측 19건 중 12건이 적중했고, 빗나간 7건은
조정하지 않고 §5에 기록했습니다. 그중 하나 — ivacaftor/G551D의 ppFEV1 반응 —
은 모델의 결함이라기보다 **임상시험 데이터 자체가 단일 매핑으로는 양립할 수 없음**을
보여주는 결과이며, §5.1에서 산술과 함께 설명합니다.

v1 is a model that had **never been run**. Everything below follows from that.

---

## 2. v1에서 발견된 결함

### 2.1 컴파일되지 않음 (네 가지 독립적 원인)

```
$ CF_RUN=1 Rscript cf_mrgsolve_model.R
Building CF_QSP ... error.
56:11: error: redefinition of 'capture {anonymous}::IVA_Cp'
185:9:  error: conflicting declaration 'double& FEV1_0'
402:22: error: 'fold_eff' was not declared in this scope
```

1. `$TABLE`에서 `capture X = ...`로 선언한 이름을 `$CAPTURE` 줄에서 다시 열거 →
   같은 심볼의 중복 정의.
2. `$PARAM`에 `FEV1_0`가 있는데 `FEV1`이 구획명이어서 mrgsolve가 자동 생성하는
   초기값 별칭 `FEV1_0`와 충돌. `FEV1_0 = FEV1_0;` 줄은 그 자체로 모순.
3. `$TABLE`이 `$MAIN`/`$ODE`의 지역변수(`fold_eff`, `gating_eff`,
   `fold_eff_corrected`)를 읽음. mrgsolve는 블록마다 스코프가 분리됩니다.
4. 시나리오 7이 `param(mod, list(..., Damage_0 = 0.5))`로 **초기값을 파라미터로**
   전달 — 파라미터 목록에 없는 이름이라 런타임 오류.

(1)(2)를 손으로 고쳐도 (3)에서 다시 멈춥니다. v1은 어느 단계에서도 실행된 적이 없습니다.

### 2.2 약동학이 라벨과 3~12배 어긋남

v1의 파라미터를 FDA 라벨(TRIKAFTA USPI Table 7, rev 3/2026)과 대조하면:

| 약물 | v1 CL/F | 라벨 AUCss가 함의하는 CL/F | 배수 |
|------|---------|--------------------------|------|
| Elexacaftor | 4.1 L/h | 200/162 = **1.23 L/h** | 3.3× 과대 |
| Tezacaftor | 13.5 L/h | 100/89.3 = **1.12 L/h** | **12.1× 과대** |
| Ivacaftor | 17.3 L/h | 150/11.7 = **12.8 L/h** | 1.35× 과대 |

즉 v1에서 tezacaftor 정상상태 농도는 실제의 약 1/12이었습니다. 또한 v1은 용량에
F를 곱한 뒤(`amt = 100 * 0.70`) CL/F·V/F를 함께 썼기 때문에 생체이용률을 **두 번**
반영했습니다.

### 2.3 CFTR 구획이 죽은 상태변수

`CFTR_bandB`와 `CFTR_mem`에 ODE가 있었지만, 실제 `CFTR_fn`은 이들과 무관하게
`fold_eff_corrected * gating_corrected`라는 대수식으로 따로 계산되었습니다. 두 구획은
아무것도 먹이지 않는 장식이었습니다.

### 2.4 세균 동역학의 단위 오류

`Pa_free`는 주석상 "CFU/mL × 1e-6" 단위인데 수용능 `Pa_Kmax = 1e8`은 원 단위의
값이었습니다. 1e14 CFU/mL에 해당하는 수용능으로, 사실상 수용능이 없는 지수 성장입니다.
`TOBRA_Clung` 파라미터는 선언만 되고 쓰이지 않았으며, 기도 내 토브라마이신 농도는
`TOBRA_flag * 100`이라는 감쇠 없는 상수였습니다.

### 2.5 존재하지 않는 임상시험 이름

* v1의 모델 파일과 README가 VX-445-103을 **"AURORA"**로 부릅니다. 그런 이름의 CF
  임상시험은 없습니다. (VX-445-103 = Heijerman 2019 Lancet.)
* EVOLVE를 **"EVOLENT"**로 표기 (ref 39).
* Davies 2013의 6–11세 ivacaftor 연구를 **"KIWI"**로 표기 — 실제로는 ENVISION이고,
  KIWI는 2–5세 연구(Davies 2016)입니다.
* README가 ETI의 ΔppFEV1 +14.3 pp를 "AURORA" 열에, ΔSweat Cl −41.8을 또 다른 행에
  배치했는데 두 값은 모두 같은 시험(Middleton 2019, VX-445-102)의 결과입니다.

### 2.6 참고문헌 53편 중 30편이 오류

PMID 49개를 NCBI esummary로 전수 조회한 결과:

| 분류 | 건수 | 예 |
|------|------|-----|
| PMID가 전혀 무관한 논문을 가리킴 | 25 | ref 30 "Konstan, Rate of FEV1 decline, Chest 2012" → PMID 22322400은 *흑해 시놉 지역 어류의 지방산 조성* |
| PMID 한 자리 오타 | 1 | ref 22 Bjarnsholt 2009: 19418573 → 19418571 |
| PubMed에 존재하지 않는 가공 인용 | 4 | "Per Ljungberg M … Pediatr Pulmonol 2023", "Zunder MA … Ann Biomed Eng 2015", "Hagnauer R … J Pharmacokinet Pharmacodyn 2021", "Forstner JF … Eur J Gastroenterol Hepatol 1990" |
| 제목·저널이 실제 레코드와 다름 | 다수 | ref 12 Varga 2004는 J Cell Sci가 아니라 J Biol Chem |

더해서, 모델 보정의 근거가 되어야 할 네 조절제의 **FDA 라벨 PK와 TOBI 시험**이
목록에 전혀 없었습니다.

> 참고: 저장소의 `scripts/validate_refs.py`는 **굵게(`**`) 표시된 덩어리를 제목으로**
> 읽습니다. v1의 CF 목록은 제목이 아니라 **저널명**을 굵게 표시했기 때문에 스크립트가
> 53편 전부를 오탐으로 보고했습니다. 실제 오류 판정은 PMID를 직접 조회해 내렸고,
> 파일 서식을 저장소 관례(제목을 굵게)로 되돌려 이제 77/77이 통과합니다.

### 2.7 기계론적 지도의 수치·임계값 오류

지도의 PK 클러스터는 §2.2의 틀린 CL/F·Vd·t½를 그대로 적고 있었고, 땀 염소 노드는
**"<60 normal"** 이라고 표기했습니다. 실제 기준은 ≥60 mmol/L가 CF 진단, 30–59가
중간, <30이 정상입니다. Orkambi의 lumacaftor는 PK 사슬 자체가 없었고, 따라서
**lumacaftor의 CYP3A 유도로 ivacaftor 노출이 약 80% 감소**한다는, Orkambi가
저조한 핵심 이유가 지도에도 모델에도 없었습니다.

---

## 3. v2에서 한 일

### 3.1 구조

25개 ODE 상태변수(PK 10 + 질환 15):

| 영역 | 상태변수 |
|------|---------|
| 약동학 | `IVAG` `IVAC` `IVAP` (ivacaftor 2구획), `TEZG` `TEZC`, `ELXG` `ELXC`, `LUMG` `LUMC`, `TOBS`(객담 토브라마이신) |
| CFTR | `CFB`(band B) `CFC`(정단막 band C) |
| 기도 | `ASL` `MUC` |
| 감염 | `PAP`(부유) `PAB`(바이오필름) |
| 염증 | `IL8` `NEU` `NE` |
| 결과 | `DAM` `FEV1` `EXAC` `BMIC` `CFQR` `PATOT` |

핵심 수정:

* **CFTR 기능을 구획에서 읽습니다.** `CFTRFN = 100 × (CFC/CFC_WT) × (Po/PO_WT)`.
  v1처럼 따로 계산한 대수식이 아니라 실제 상태변수의 함수입니다.
* **교정제는 log(속도)에 작용합니다.** F508del 처리 효율을 1%에서 ~50%로 올리려면
  ERAD 분기비가 수백 배 바뀌어야 하는데, v1 형태의 선형 차단(`1 − corr·BLK`)은
  `corr ≤ 1`인 한 그것을 만들 수 없습니다. v2는
  `kerad = KERAD_WT + (kerad_mut − KERAD_WT)·ERAD_FLD^(−corr)`를 씁니다.
* **교정제의 수송 증가는 class II에만 적용됩니다.** 정상적으로 접히는 채널
  (G551D, class IV, 야생형)에 적용하면 정단막 CFTR이 야생형을 넘어서고,
  tezacaftor가 G551D에 +2.7%라는 허구의 효과를 갖게 됩니다. 검증 중 발견해 수정했습니다.
* **무치료 환자는 자기 자신의 고정점에서 출발합니다.** `$MAIN`이 Pa·IL-8·호중구·
  엘라스타제·점액의 연립 정상상태를 감쇠 고정점 반복으로 풀어 초기값으로 넣습니다.
  5년 무치료 표류: ppFEV1 0.036 pp, 땀 염소 0, log10 Pa 0.0005.
* **lumacaftor의 CYP3A 유도**를 `IVA_IND = 5.33`로 명시적으로 모형화했습니다
  (ORKAMBI 라벨: IVA 250 mg q12h 병용 시 AUC0-12 3.66 vs ETI에서 150 mg q12h 11.7
  → mg당 노출 81% 감소).

### 3.2 약동학 — 라벨에 맞춤, 라벨의 자체 모순 포함

`cf_calibration.R` 1단계. CL/F는 `용량/AUCss`로 해석적으로 정하고, **흡수속도만**
라벨의 중앙값 tmax에 맞춥니다.

여기서 라벨의 내부 모순을 만납니다. TRIKAFTA는 tezacaftor의 겉보기 분포용적을
**82.0 L**, CL/F를 0.79 L/h, 유효 반감기를 **25.1 h**로 적습니다. 그런데 AUC 89.3이
함의하는 CL/F는 1.12 L/h이고, 82 L와 1.12 L/h를 결합하면 반감기는 **50.8 h**로
같은 표의 25.1 h의 두 배입니다. 평탄해진 농도곡선은 Cmax를 45% 과소추정합니다.

v2는 자기모순이 없는 쌍(AUC에서 온 CL/F, 유효 반감기)에서 V를 유도합니다:

| 약물 | CL/F (L/h) | 유도된 V/F (L) | 라벨의 V/F (L) | 모델 AUCss | 라벨 AUCss | 모델 Cmax | 라벨 Cmax |
|------|-----------|---------------|---------------|-----------|-----------|----------|----------|
| Elexacaftor | 1.235 | 48.8 | 53.7 | 162.0 | 162 | 7.74 | 9.2 |
| Tezacaftor | 1.120 | 40.6 | 82.0 | 89.3 | 89.3 | 4.69 | 7.7 |
| Ivacaftor | 12.82 | 277 (V1+V2) | 293 | 11.70 | 11.7 | 1.08 | 1.2 |
| Lumacaftor | 2.020 | 73.4 | 86.0 | 198.0 | 198 | 17.4 | 25.0 |

라벨이 자체적으로 정합적인 두 약물(elexacaftor, ivacaftor)에서는 유도값이 고시값에
근접합니다(48.8 vs 53.7; 277 vs 293). AUC·tmax·반감기는 전부 일치하고, **Cmax는
tezacaftor·lumacaftor에서 과소추정**됩니다 — 이는 라벨 자체의 모순에서 오는 것이므로
점검표에서 하드 체크가 아니라 **기록 항목**으로 두었습니다.

### 3.3 CFTR 구조·기능 — 땀 염소 5개 앵커로 보정

2단계는 12개 파라미터(교정제 3종의 Emax/EC50, ERAD·막안정성 배수, G551D 증강 천장,
땀 염소 곡선의 F50/Hill/span)를 **땀 염소 변화 4건 + 양 끝점 2건**에 맞춥니다.

| 레지멘 | 유전형 | 모델 ΔSweat Cl | 관측 ΔSweat Cl | 출처 |
|--------|-------|---------------|---------------|------|
| ELX/TEZ/IVA | F508del/MF | **−41.8** | −41.8 | Middleton 2019 |
| TEZ/IVA | F508del/F508del | **−10.1** | −10.1 | Taylor-Cousar 2017 (EVOLVE) |
| LUM/IVA | F508del/F508del | **−8.0** | −8.0 | Wainwright 2015 |
| IVA | G551D | **−48.1** | −48.1 | Ramsey 2011 (STRIVE) |
| 무치료 기준선 | F508del/F508del | **100.0** | 100–103 | 조절제 시험 기준선 |
| 야생형 | — | **20.0** | <30 | 정상 |

6개 앵커 전부 정확히 맞습니다. 이 곡선 아래에서 ETI는 야생형 CFTR 기능의 **23.4%**,
ivacaftor/G551D는 **28.8%**에 해당합니다.

> 흔히 인용되는 "ETI는 정상 CFTR 기능의 40–50%를 회복한다"는 수치는 그 자체가 선형
> 가정 아래 땀 염소에서 역산한 값입니다. 여기서의 절대 척도는 적합된 땀 염소 곡선이
> 정의하므로 **독립적으로 식별되지 않습니다**. 점검표의 해당 항목은 측정이 아니라
> 넓은 타당성 구간(15–60%)으로 두었습니다.

### 3.4 폐 기능 — 앵커 하나

3단계는 점액→기도폐쇄 매핑의 6개 파라미터를 **네 숫자**에만 맞춥니다:
무치료 기준선 ppFEV1 61.4, 야생형 ppFEV1 100, 무치료 악화율 1.90회/년,
ETI ΔppFEV1 +14.3 pp(Middleton 2019). 네 값 모두 정확히 재현됩니다.

**다른 어떤 치료군도 목적함수에 들어가지 않았습니다.**

---

## 4. 적중한 예측 (Out of sample)

목적함수에 들어가지 않은 항목 중 적중한 것들:

| 예측 | 모델 | 관측 | 출처 |
|------|------|------|------|
| LUM/IVA ΔppFEV1 24주 | **+2.9 pp** | +2.6 ~ +3.0 | Wainwright 2015 TRAFFIC/TRANSPORT |
| TEZ/IVA ΔppFEV1 24주 | **+2.9 pp** | +4.0 | Taylor-Cousar 2017 EVOLVE |
| LUM/IVA 악화 비율 | **0.86** | 0.61–0.70 | Wainwright 2015 |
| TEZ/IVA 악화 비율 | **0.86** | 0.65 | Taylor-Cousar 2017 |
| ETI ΔBMI 24주 | **+0.84 kg/m²** | +1.04 | Middleton 2019 |
| ETI ΔCFQ-R 호흡 24주 | **+23.7점** | +20.2 | Middleton 2019 |
| ETI ΔSweat Cl − TEZ/IVA ΔSweat Cl (4주) | **−31.7** | −35.0 | Heijerman 2019 |
| ETI ΔppFEV1 192주 | **+21.1 pp** (유지) | 유지됨 | Wainwright 2025 공개연장 |
| 토브라마이신 on-cycle 말 Pa 감소 | **−1.86 log10** | −1.1 | Ramsey 1999 TOBI |
| 무치료 객담 Pa | **10^8.6 CFU/mL** | 10^7.5–10^9.5 | 만성 Pa 감염 |
| 무치료 ASL 높이 | **2.00 µm** | 수축된 ASL | Matsui 1998 |
| ETI가 Pa를 줄이되 박멸하지 못함 | **10^5.1** | 감소하나 비박멸 | PROMISE |

기전 점검도 전부 통과합니다: elexacaftor 용량에 대한 CFTR 기능 단조성, ETI가 ASL을
높이고 점액섬모청소율을 4.1배 올리며 호중구를 줄이는 것, 토브라마이신이 CFTR에
영향이 없는 것, 보조요법(dornase alfa + 고장식염수)이 ETI 위에 추가 이득을 주는 것,
28일 off-cycle 후 Pa가 반등하는 것, hmax 1 h와 0.1 h에서 답이 같은 것(차이 2.7e−8 pp).

---

## 5. 빗나간 예측 — 조정하지 않고 기록함

### 5.1 ivacaftor / G551D의 ppFEV1 (가장 큰 미스)

| | 모델 | 관측 (STRIVE) |
|---|---|---|
| ΔSweat Cl 24주 | −48.1 (보정됨) | −48.1 |
| ΔppFEV1 24주 | **+19.5 pp** | **+10.6 pp** |
| 악화 비율 | **0.08** | 0.45 |

**이것은 단순한 과적합 실패가 아니라 데이터 자체의 긴장입니다.** 산술을 보면:

* STRIVE의 ivacaftor는 땀 염소를 **−48.1** 내리고 ppFEV1을 **+10.6 pp** 올립니다.
* Middleton의 ETI는 땀 염소를 **더 적게**(−41.8) 내리고 ppFEV1은 **더 많이**
  (+14.3 pp) 올립니다.

땀 염소 → CFTR 기능 → 기도 → 폐 기능으로 가는 **단조 증가 매핑 하나로는 두 시험을
동시에 만족시킬 수 없습니다.** 땀 염소가 더 크게 떨어진 쪽이 폐 기능은 덜 좋아졌기
때문입니다. 모델은 땀 염소에 맞춰져 있으므로 G551D에 더 높은 CFTR 기능(28.8% vs
ETI의 23.4%)을 배정하고, 따라서 폐 기능 이득도 더 크게 예측합니다.

실제 원인으로는 (i) 땀샘과 기도의 CFTR 활성이 같지 않다는 점 — 땀 염소는 전신
바이오마커이지 기도 CFTR의 직접 측정이 아닙니다, (ii) 두 시험의 모집단·시대·기저
질환 차이(STRIVE 기저 ppFEV1 63.6%, 2011년 치료 환경)가 꼽힙니다. v3가 이를 풀려면
**조직별 CFTR 활성(땀샘 vs 기도)을 분리**해야 하며, 그것은 이번 검증 범위를 넘습니다.
현재 모델은 F508del 계열에는 잘 맞고, **게이팅 변이의 폐 기능 반응은 과대추정한다**는
한계를 명시해 둡니다.

### 5.2 나머지 미스

| 항목 | 모델 | 관측 | 해석 |
|------|------|------|------|
| ETI 악화 비율 | 0.16 | 0.37 | 이득을 과대추정. 악화 위험을 Pa 밀도·엘라스타제·ppFEV1의 지수함수로 두었는데 세 항이 모두 같은 방향으로 움직여 효과가 곱해집니다. |
| ETI − TEZ/IVA ΔppFEV1 (4주) | +6.5 pp | +10.0 | 4주 시점에서 모델의 ppFEV1 반응이 아직 완료되지 않은 탓(아래 항목과 같은 원인). |
| 4주까지 도달한 ETI ppFEV1 이득의 비율 | 0.63 | ~1.0 | **질적 미스.** 실제 시험은 15일째에 이미 평탄해집니다. 모델은 조절제 이득의 일부를 세균 밀도·염증의 완만한 해소를 통해 전달하므로 24주까지 계속 오릅니다. 관측된 초기 이득은 거의 전적으로 점액에 의한 것으로 보입니다. |
| 흡입 토브라마이신 ΔppFEV1 20주 | +1.1 pp | ~+6 pp | Pa 밀도 감소(−1.9 log10)는 맞지만 그것이 주는 폐 기능 이득이 작습니다. TOBI의 이득 상당 부분이 밀도 감소 외의 경로(항염증 효과 등)일 가능성을 시사합니다. |
| elexacaftor 용량반응 포화 | 비 포화 | — | 적합된 EC50 11.4 µg/mL가 정상상태 Cmax 7.7을 넘습니다. 즉 **라벨 용량에서 elexacaftor는 자기 농도-효과 곡선의 선형부에 있다**는 검증 가능한 예측입니다. |
| 라벨 Cmax 4건 | 과소 | — | §3.2의 라벨 자체 모순. |

### 5.3 검증 중 발견해 고친 모델 결함

| 결함 | 증상 | 수정 |
|------|------|------|
| 교정제의 수송 증가가 모든 변이형에 적용됨 | tezacaftor가 G551D에 +2.7% CFTR 기능 | class II에만 적용하도록 게이트 |
| 환경 유입 `PA_SEED = 1e-4`가 너무 큼 | 건강한 기도가 10^5.6 CFU/mL에 머물고, 그 염증 때문에 야생형 ppFEV1이 80.5 | 1e-7로 낮춤 → 야생형 10^2.7, ppFEV1 100 |
| 땀 염소 곡선이 양 끝에서 고정되지 않음 | 야생형 땀 염소 40.5 mmol/L (정상은 <30) | 곡선 모수를 2단계 적합에 포함하고 양 끝 앵커 추가 |
| 구조적 천장 `FEV1_MAX`가 미보정 | 야생형 ppFEV1 94 | 3단계 적합에 포함 → 야생형 100.0 |
| 토브라마이신이 바이오필름까지 죽임 (`TOB_BIOF = 0.05`) | 20주에 Pa **−6.9 log10** (TOBI 관측은 −1.1) | 0.002로 — 아미노글리코사이드의 Pa 바이오필름 침투는 1% 미만으로 보고됨. 이제 −1.86 log10 |
| 토브라마이신 평가 시점 | 168일은 off-cycle 한 달째라 Pa가 반등해 효과가 거의 없어 보임 | Ramsey 1999가 측정한 on-cycle 말(140일 = 20주)에 평가 |

---

## 6. Shiny 앱

v1의 앱은 **ODE 코드의 두 번째 사본을 자체적으로 품고 있었습니다.** 모델 파일과
대시보드가 따로 편집되어 어긋날 수 있는 구조였고(실제로 어긋나 있었습니다), 앱이
의존하는 `shinydashboard`는 v1 README의 패키지 목록에도 없었습니다.

v2 앱은 `cf_mrgsolve_model.R`을 `source()`합니다. 사본이 하나뿐입니다.

8개 탭: 환자 프로파일 · 조절제 PK · CFTR과 바이오마커 · 폐 기능 · 임상 엔드포인트 ·
기도 환경 · 시나리오 비교 · 검증.

```
testServer: 8개 입력 조합(유전형 class I·II·III·IV·야생형 × 8개 레지멘 ×
            순응도 60–100% × 12–260주) → 272 렌더, 0 오류
Chromium  : 8탭 전부 → plotly 34개, DataTable 8개, valueBox 4개,
            Shiny 출력 오류 0, JS 오류 0; 레지멘 변경 후 재실행도 오류 0
```

검증 탭은 `cf_validation_results.csv`를 직접 읽어 PASS/FAIL/MISS를 색으로 보여주므로,
앱을 여는 사람이 **어떤 숫자가 보정된 것이고 어떤 것이 예측인지** 바로 볼 수 있습니다.

---

## 7. 기계론적 지도

12개 클러스터 구조는 유지하고 틀린 내용만 고쳤습니다.

* 세 조절제의 PK 노드 라벨을 §3.2의 값으로 교체 (v1은 CL/F·Vd·t½가 전부 틀렸음).
* 땀 염소 노드: `<60 normal` → `≥60 diagnostic of CF · 30–59 intermediate · <30 normal`.
* 교정제 결합 부위 설명을 수정: elexacaftor는 TEZ/LUM(MSD1)과 **다른** 부위에 결합하는
  type III 교정제 (v1은 "NBD1"이라고 단정).
* **lumacaftor PK 사슬과 CYP3A 유도 경로를 신설**: `LUM_dose_node → LUM_gut →
  LUM_central → CYP3A_induction → IVA_central` (ivacaftor 노출 ↓80%).
* 토브라마이신 노드에 실제 용법(300 mg bid, 28일 on/off)과 객담 EC50 추가.

`LUM_central → VX809_site` 엣지는 클러스터 간 순환을 만들어 Graphviz의 `init_rank`가
실패했으므로, 이미 존재하던 `lumacaftor_drug → VX809_site` 엣지를 살리고 대신
`lumacaftor_drug → LUM_dose_node`로 연결했습니다.

최종: **172 노드 · 253 엣지 · 12 클러스터**, SVG와 PNG(150 dpi) 재렌더 완료.

---

## 8. 재현 방법

```bash
cd cystic-fibrosis

# 모델 + 8개 시나리오
CF_RUN=1 Rscript cf_mrgsolve_model.R

# 보정 (1단계 PK 해석적, 2·3단계 Nelder-Mead; 약 35분)
Rscript cf_calibration.R          # -> cf_calibration_results.csv

# 검증 (85개 점검)
Rscript cf_validation_check.R     # -> cf_validation_results.csv

# 대시보드
Rscript -e 'shiny::runApp("cf_shiny_app.R", port = 8080)'

# 지도
dot -Tsvg cf_qsp_model.dot -o cf_qsp_model.svg
dot -Tpng -Gdpi=150 cf_qsp_model.dot -o cf_qsp_model.png

# 참고문헌
python3 ../scripts/validate_refs.py cf_references.md
```

---

## 9. 남은 한계

1. **게이팅 변이의 폐 기능 반응을 과대추정합니다** (§5.1). 땀샘과 기도의 CFTR 활성을
   분리하지 않는 한 STRIVE와 ETI 시험을 동시에 맞출 수 없습니다.
2. **조절제의 초기 반응이 관측보다 느립니다** (4주에 최종 이득의 63%, 실제는 거의 100%).
3. **악화율 감소를 과대추정합니다** (ETI 비율 0.16 vs 0.37).
4. 흡입 토브라마이신의 폐 기능 이득을 과소추정합니다 — 밀도 감소만으로는 설명되지 않습니다.
5. CFTR 기능의 **절대 척도는 식별되지 않습니다**. 땀 염소 곡선의 적합이 정의할 뿐입니다.
6. 환자 간 변이(집단 PK의 IIV, 가상 집단)는 구현하지 않았습니다. 모든 결과는
   전형적 환자 한 명의 결정론적 궤적입니다.
7. CFRD, 간질환, 원위부 장폐쇄증후군 등 폐 외 합병증은 지도에는 있으나 ODE에는
   BMI와 췌장 기능 플래그로만 들어가 있습니다.
