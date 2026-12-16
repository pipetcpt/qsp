# Congenital Adrenal Hyperplasia (CAH) – 선천성 부신증식증
## 21-Hydroxylase Deficiency QSP Model · v2 (2026-12-16 검증판)

[![Model](cah_qsp_model.png)](cah_qsp_model.svg)

> **2026-12-16 검증 완료.** 이 디렉토리의 모델은 정기 검증 루틴에서 전면
> 재작성되었습니다. v1은 R에서 아예 로드되지 않았고, 네 가지 결함을 수정한
> 뒤 실행해 보니 염손실형 CAH와 정상 효소가 같은 결과(17-OHP 0.054 nmol/L,
> ACTH 0.36 pg/mL)를 내놓았으며, 인용한 임상시험 세 개 중 두 개가 존재하지
> 않는 시험이었습니다. 자세한 내용은 [`cah_validation_report.md`](cah_validation_report.md).

---

## 개요 (Overview)

**선천성 부신증식증(CAH)**은 스테로이드 합성 효소 **CYP21A2(21-수산화효소)**의
유전적 결핍으로 생기며, 전체 CAH의 약 95 %를 차지합니다. 출생아 약
1/14,000~1/18,000.

CYP21A2가 결핍되면:
- **코르티솔 합성 차단** → HPA 축 음성 피드백 소실 → ACTH 과다 → 부신 증식
- **알도스테론 합성 감소**(염손실형) → 레닌 상승, 고칼륨혈증, 부신 위기
- **17-OHP 축적** → 안드로겐 경로로의 전환 → 안드로겐 과잉, 남성화

| 표현형 | 돌연변이 | CYP21A2 잔존 활성 (`f21`) | 모델이 재현하는 특징 |
|--------|----------|---------------------------|----------------------|
| 염손실형 (SW) | del30kb, I2G, Q318X | ~0.001 | 코르티솔 5 nmol/L, 알도스테론 12 pmol/L, PRA 29배, K⁺ 6.5 |
| 단순 남성화형 (SV) | I172N, P30L | ~0.02 | 기저 코르티솔은 유지, 17-OHP 103 nmol/L, PRA 2.5배 |
| 비전형 (NC) | V281L, R339H | ~0.30 | 17-OHP 18 nmol/L, 경도 안드로겐 과잉, 염손실 없음 |

**이 세 표현형은 스위치가 아닙니다.** 모델에서 질환 파라미터는 `f21` 하나뿐이고,
나머지는 모두 결과로 나타납니다. 다발섬유대(zona fasciculata)는 ACTH 자극과 부신
증식으로 보상할 수 있지만, 사구대(zona glomerulosa)는 안지오텐신 II와 칼륨으로
조절되므로 보상할 수 없습니다 — 염손실이 가장 심한 유전형에서만 나타나는 이유입니다.

---

## 모델 구성 (Model Architecture)

### 기계론적 지도 (Mechanistic Map)
[`cah_qsp_model.dot`](cah_qsp_model.dot) → [`cah_qsp_model.svg`](cah_qsp_model.svg) / [`cah_qsp_model.png`](cah_qsp_model.png)
**197 노드 · 15 클러스터 · 229 엣지.** 시상하부 · 뇌하수체 · 부신 구역 ·
스테로이드 생합성(CYP21A2 차단) · 11-산소화 안드로겐 · 안드로겐 효과 ·
성장/골 · 염손실 축 · 표준 약물 PK · CRF1 길항제 · GC 약력학 · 임상 엔드포인트 ·
대사 합병증 · 심리사회 · 유전학 · ODE 상태 변수.

### mrgsolve 모델 — 39 ODE 구획
[`cah_mrgsolve_model.R`](cah_mrgsolve_model.R) — mrgsolve 모델 사양 파일이며
`mread()`로 읽습니다.

| 구획 그룹 | 상태 변수 |
|-----------|-----------|
| HPA 축 | CRH, ACTH, 부신 스테로이드생성 능력(증식) |
| 부신 경로 (정규화 풀) | aPREG, aP17, aPROG, aOHP, aDOC, aCMPDS, aDHEA, aA4, a11OH |
| 혈장 바이오마커 | 코르티솔(CBG 포화 결합), 알도스테론, 17-OHP, 안드로스텐디온, DHEAS, 11-케토테스토스테론, 테스토스테론, LH |
| 염손실 축 | 혈장 레닌 활성도, 칼륨, 세포외액 결핍 |
| 장기 예후 | GC 노출 지수, 신장 SDS, 골연령 진행, 요추 BMD Z |
| 약물 PK | Hydrocortisone(코르티솔 구획으로 직접 투여), Prednisolone, Dexamethasone, Fludrocortisone, Tildacerfont(2구획), Crinecerfont(2구획) |

설계상의 네 가지 핵심:
1. **정상 부신은 구성적으로 정확한 정상상태**입니다. 각 풀의 소실 속도상수와
   유입 가중치를 `$MAIN`에서 유도해 정상 풀이 모두 1.0이 되도록 했습니다.
   10년 시뮬레이션에서 월평균의 표류는 1.38 %.
2. **질환은 파라미터 하나** (`f21`).
3. **21-수산화 반응은 Michaelis-Menten**이므로, 경증 유전형에서 전구체 축적이
   코르티솔 합성을 부분적으로 구제하는 과정이 명시적으로 나타납니다.
4. **경구 hydrocortisone은 코르티솔 구획 자체에 투여**되고 그 구획은 포화성
   CBG 결합을 가지므로, hydrocortisone PK의 비선형성이 결합 단백의 결과로
   나타납니다(고용량에서 겉보기 반감기 단축).

### 치료 시나리오 (7개)
무치료 · HC 20 mg/일 · HC 30 mg/일 · Prednisolone 5 mg/일 ·
Dexamethasone 0.5 mg/일 · Crinecerfont 100 mg BID + 감량 HC ·
Tildacerfont 400 mg QD + 감량 HC (모두 fludrocortisone 100 µg 병용)

### 임상시험 검증 (Trial Calibration)

| 시험 / 출처 | 관찰값 | 모델 |
|-------------|--------|------|
| Crinecerfont 100 mg BID 2주, 성인 ([PMID 34653252](https://pubmed.ncbi.nlm.nih.gov/34653252/)) | ACTH −66 %, 17-OHP −64 %, A4 −64 % | −70 / −65 / −65 % |
| Crinecerfont 50 mg BID 2주, 청소년 ([PMID 37216921](https://pubmed.ncbi.nlm.nih.gov/37216921/)) | −57 / −69 / −58 % | −60 / −57 / −57 % |
| Tildacerfont 400 mg QD 2주 ([PMID 34146101](https://pubmed.ncbi.nlm.nih.gov/34146101/)) | ACTH −59~−28 %, 17-OHP −38~0 %, A4 −24~−18 % | −27 / −26 / −26 % |
| CAHtalyst Adult 4주 A4 변화 ([PMID 38828955](https://pubmed.ncbi.nlm.nih.gov/38828955/)) | −299 ng/dL (crinecerfont) | −311 ng/dL (가상 집단 n=26) |
| 성인 최종 신장, 고전형 CAH ([PMID 20823467](https://pubmed.ncbi.nlm.nih.gov/20823467/)) | −1.0 ~ −1.4 SDS | −1.21 SDS (최적 용량), U자형 곡선 |
| Hydrocortisone 20 mg 경구 PK | Cmax 700–900 nmol/L, Tmax ~1 h | 812 nmol/L, 0.95 h |

맞히지 못한 것: CAHtalyst 위약군의 A4 상승(관찰 +45.5, 모델 −36 ng/dL),
가상 집단의 기저 A4(471 vs 620 ng/dL), 일주기 진폭(3.3배 vs 8–10배),
hydrocortisone 겉보기 반감기(2.55 vs ~1.7 h). 전체 목록은 검증 보고서 4절.

---

## Shiny 대시보드

[`cah_shiny_app.R`](cah_shiny_app.R) — 같은 디렉토리의 모델 파일을 `mread()`로
불러옵니다 (v1 앱은 자기 파일 안에 다른 모델을 따로 들고 있었습니다).

| 탭 | 내용 |
|----|------|
| 1. 환자 프로파일 | 유전형 → 표현형, 정상상태, 치료 목표 대비 |
| 2. 약물 PK | 총/유리 코르티솔 및 모든 약물 농도 |
| 3. 스테로이드 바이오마커 | 17-OHP, A4, 11-KT, 테스토스테론, ACTH, 코르티솔 |
| 4. 염손실 축 | 알도스테론, PRA, K⁺, 세포외액 결핍, 위기 플래그 |
| 5. 임상 엔드포인트 | 최종 신장, 골연령, BMD, GC 노출 지수 |
| 6. 시나리오 비교 | 7개 치료 전략 |
| 7. 용량 감량 (CAHtalyst) | GC 용량 대 A4 조절, crinecerfont 유무 |
| 8. 가상 집단 | CAHtalyst 4주 엔드포인트 재현 |

---

## 실행 방법 (How to Run)

```r
install.packages(c("mrgsolve", "dplyr", "ggplot2", "tidyr", "shiny"))

library(mrgsolve)
mod <- mread("cah_mrgsolve_model.R")
mod@envir$cah_report(mod)        # 정상상태 · 표현형 · PK · 시나리오 · 시험 재현

shiny::runApp("cah_shiny_app.R")
```

```bash
dot -Tsvg cah_qsp_model.dot -o cah_qsp_model.svg
dot -Tpng -Gdpi=150 cah_qsp_model.dot -o cah_qsp_model.png
```

---

## 주요 모델 통찰 (Key Model Insights)

1. **표현형 스펙트럼은 효소 활성 하나에서 나온다.** 염손실이 가장 심한
   유전형에서만 나타나는 것은 사구대에 ACTH 예비력이 없기 때문입니다.
2. **성장은 양쪽에서 손해를 본다.** 저용량에서는 안드로겐이 골연령을 앞당기고
   고용량에서는 GC가 성장을 직접 억제해, 최종 신장 곡선이 U자형(최저 −1.21 SDS)이
   됩니다. 안드로겐을 직접 겨냥하는 CRF1 길항제는 이 상충을 피해 갑니다(−0.57 SDS).
3. **CRF1 길항제의 가치는 효력이 아니라 용량 절약에 있다.** 모델에서 crinecerfont를
   병용하면 생리적 용량(5.2 mg/m²/일)까지 낮춰도 A4가 조절 범위에 남지만,
   병용하지 않으면 17.3 mg/m²/일에서도 A4가 420 ng/dL입니다.
4. **Tildacerfont와 crinecerfont는 같은 약이 아니다.** 문헌상 두 약의 반응 크기
   차이가 뚜렷하며, 모델은 이를 겉보기 생체 내 CRF1 IC₅₀(2100 vs 95 nmol/L)로
   재현합니다.
5. **글루코코르티코이드만으로는 염손실이 교정되지 않는다** — fludrocortisone이
   필수인 이유이며, 염분 섭취가 용량의 일부를 대신합니다.
6. **Hydrocortisone PK의 비선형성은 CBG 포화의 결과**입니다(10 → 40 mg에서
   겉보기 반감기 3.05 → 2.05 h).

---

## 참고문헌 (References)

[`cah_references.md`](cah_references.md) — 2026-12-16 전면 재검증.
(v1에서는 54개 링크 중 47개가 엉뚱한 논문을 가리키고 있었습니다.)

---

*v1 생성일: 2026-06-25 · v2 검증·재작성: 2026-12-16 | Claude Code Routine (CCR)*
