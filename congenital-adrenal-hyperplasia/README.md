# Congenital Adrenal Hyperplasia (CAH) – 선천성 부신증식증
## 21-Hydroxylase Deficiency QSP Model · **version 2** (2026-12-16 rebuild)

[![Model](cah_qsp_model.png)](cah_qsp_model.svg)

> **검증 이력 · Validation status.** 이 모델은 2026-12-16 검증에서 v1이
> **FAIL** 판정을 받아 전면 재작성되었습니다. v1은 컴파일조차 되지 않았고,
> 수동으로 고쳐 실행했을 때 ACTH가 오히려 감소하고 정상 유전형과 CAH 유전형이
> 구별되지 않았으며, 인용된 3개 임상시험 중 2개가 실존하지 않았습니다.
> 자세한 내용은 [`cah_validation_report.md`](cah_validation_report.md).
>
> v1 failed validation and was rebuilt. See the validation report for what was
> wrong and what was done about it.

---

## 개요 (Overview)

**선천성 부신증식증(CAH)**은 **CYP21A2(21-수산화효소)** 결핍으로 생기는 가장
흔한 부신 스테로이드 합성 장애이며, 전체 CAH의 약 95%를 차지합니다.
발생 빈도는 신생아 약 1/14,000~1/18,000입니다.

CYP21A2가 결핍되면:

- **코르티솔 합성 차단** → HPA 축 음성 피드백 소실 → ACTH 과다 → 부신 과형성
- **알도스테론 합성 감소** (염손실형) → 저나트륨혈증 · 고칼륨혈증 · 부신 위기
- **17-OHP 축적** → 안드로겐 경로로 전환 → 안드로겐 과잉 · 남성화 · 골령 조기 진행

| 표현형 | 대표 변이 | 잔류 활성 (모델값) | 주요 특징 |
|--------|----------|-------------------|-----------|
| 염손실형 (SW) | del30kb, I2G, Q318X | <1% (`0.0005`) | 신생아 위기, 알도스테론 결핍, 심한 안드로겐 과잉 |
| 단순 남성화형 (SV) | I172N | 1–2% (`0.015`) | 남성화·성장 가속, 염손실 없음 |
| 비전형적 (NC) | V281L, P30L | 20–50% (`0.15`) | 경도 고안드로겐혈증, 성인 발현 |

---

## 모델 구성 (Model Architecture)

### 기계론적 지도 (Mechanistic Map)
- [`cah_qsp_model.dot`](cah_qsp_model.dot) → [`cah_qsp_model.svg`](cah_qsp_model.svg) / [`cah_qsp_model.png`](cah_qsp_model.png)
- **187개 노드 · 14개 클러스터 · 219개 엣지**: 시상하부 · 뇌하수체 · 부신 구역 ·
  스테로이드 생합성 · 안드로겐 효과 · 성장/골격 · 염-수분 축 · 표준 약물 PK ·
  신약 PK · GC 수용체 PD · 임상 엔드포인트 · 대사 합병증 · 심리사회적 결과 · 유전학

### mrgsolve ODE 모델 — 40개 구획
[`cah_mrgsolve_model.R`](cah_mrgsolve_model.R)

| 구획 그룹 | ODEs |
|-----------|------|
| 일주기 진동자 | CIRC1, CIRC2 |
| 시상하부–뇌하수체 | CRH, ACTH, GC_AVG (24시간 노출 평균) |
| 부신 영양성 질량 | ADR |
| 다발층/망상층 (ZF/ZR) | PREG, PROG, P17PREG, OHP17, S11D, CORTISOL, DHEA, A4, TESTO, DOCF |
| 사구체층 (ZG) | PROG_ZG, DOC, CORTB, ALDOST |
| 레닌 · 나트륨 | RENIN, NADEF |
| 성장 · 골 | AGE_Y, BA_Y, HT_CM, BMD |
| PK | HC(3) · prednisolone(2) · dexamethasone(2) · fludrocortisone(2+효과구획) · crinecerfont(2) · tildacerfont(3) |

**설계상 핵심 5가지**

1. **부신을 구역으로 분리.** ZF/ZR은 ACTH 구동, ZG는 레닌/안지오텐신 구동이며
   둘은 CYP21A2 차단만을 공유합니다. 따라서 레닌이 15배 상승해도 알도스테론을
   구제하지 못합니다 — 알도스테론 합성효소가 차단 지점 **하류**에 있기 때문입니다.
   (v1은 레닌이 알도스테론을 직접 생산하게 만들어 염손실 자체가 사라졌습니다.)
2. **DOC를 구역별로 분리.** ZF 유래 DOC는 순환하지만 알도스테론 합성효소에
   접근할 수 없습니다. 그 결과 21-OHD에서 혈장 DOC가 **낮게** 나옵니다
   (0.14 vs 정상 1.54 nmol/L) — 11β-수산화효소 결핍과의 감별점.
3. **질환은 단 하나의 파라미터에서 나옵니다.** `CYP21A2_res = 1`은 정상 성인이며
   400일간 모든 지표가 10% 미만으로만 변동하는 고정점입니다.
4. **나트륨 균형이 상태변수**이므로 염손실 위기를 시뮬레이션하고 스트레스 용량으로
   구제할 수 있습니다. 손실은 GFR 감소로 자기 제한됩니다.
5. **신장 속도는 골령의 함수이며 지수가 1보다 작습니다.** 안드로겐 과잉 아동은
   실제로 또래보다 큽니다(10세에 최대 +15.5 cm). 그러나 골령으로 치른 대가가
   얻은 키보다 크기 때문에 성인 신장은 약 10 cm 작아집니다.

### 치료 시나리오 (12개)

| # | 시나리오 |
|---|----------|
| 1 | 정상 생리 (대조군, `CYP21A2_res = 1`) |
| 2 | 무치료 고전형 염손실형 |
| 3 | 무치료 단순 남성화형 / 비전형 |
| 4 | HC 25 mg/일 TID + FC 100 µg (표준 보충) |
| 5 | HC 35 mg/일 (과다 보충) |
| 6 | Prednisolone 6 mg/일 BID + FC |
| 7 | Dexamethasone 0.5 mg 취침 전 (NC-CAH) |
| 8 | Crinecerfont 100 mg BID + GC 감량 (CAHtalyst 설계) |
| 9 | Tildacerfont 400 mg QD + HC 45 mg/일 (2상 설계) |
| 10 | 염손실 위기: 치료 중단 + 병발 질환 → 스트레스 용량 구제 |
| 11 | 소아 성장: 4세부터 성인 신장까지 6개 아암 |
| 12 | 가상 집단 (n = 200), crinecerfont 유무 비교 |

### 임상시험 검증 (Trial Anchors)

| 기준 | 관찰값 | 모델 |
|------|--------|------|
| 정상 성인 코르티솔 일평균 | 150–350 nmol/L | 228 |
| 정상 17-OHP | < 6 nmol/L | 2.5 |
| 무치료 고전형 ACTH | > 200 pg/mL | 325 |
| 무치료 고전형 알도스테론 / PRA | < 60 pmol/L / ≫ 정상 | 31 pmol/L / 14.9× |
| CAHtalyst 성인 기저 안드로스텐디온 | ≈ 820 ng/dL | **815** |
| CAHtalyst crinecerfont 4주 A4 변화 | ≈ −50% | **−47.1%** |
| CAHtalyst 위약 4주 A4 변화 | 거의 변화 없음 | −1.5% |
| 고전형 CAH 성인 신장 (통상 치료) | −1 ~ −2 SD | −1.18 SD (161.7 cm) |

Tildacerfont는 2상 자료만 존재하므로 3상 결과를 주장하지 않습니다
(모델: 400 mg QD에서 A4 −27.5%, crinecerfont보다 작은 효과).

---

## 약물 PK 요약 (Drug PK Summary)

모든 청소율은 WT^0.75, 분포용적은 WT에 비례해 체중 보정되며, 체중은 주어지지
않으면 연령에서 추정됩니다(소아 용량이 소아 노출을 만들도록).

| 약물 | F (%) | 말단 t½ (h) | GC 효력 (몰비) | MC 효력 | CRF1 IC50 |
|------|-------|-------------|----------------|---------|-----------|
| Hydrocortisone | 95 | 2.1 | 1× | 0.0003 (알도스테론 대비) | — |
| Prednisolone | 82 | 2.3 | 4× | 무시 | — |
| Dexamethasone | 78 | 4.6 | 25× | 무시 | — |
| Fludrocortisone | 90 | 2.1 (효과구획 t½ ≈ 15 h) | 12× | 0.20 | — |
| Crinecerfont | 50 | 7.5 | — | — | 0.045 mg/L |
| Tildacerfont | 65 | ~11.6 | — | — | 0.18 mg/L |

CRF1 차단의 최대 효과는 90%입니다 — AVP가 구동하는 ACTH 분비는 차단되지 않습니다.

---

## Shiny 대시보드 (Shiny Dashboard)

[`cah_shiny_app.R`](cah_shiny_app.R) — **자체 모델을 갖지 않고**
`cah_mrgsolve_model.R`을 `source()` 합니다. (v1은 앱 안에 서로 다른 두 번째
모델이 들어 있었습니다.)

| 탭 | 내용 |
|----|------|
| 1. 환자 프로파일 | 유전형, 연령·체중, 병발 질환, 현재 처방 |
| 2. 약물 PK | 혈장 농도, GC 등가 노출, 하루 중 커버되는 시간 |
| 3. 스테로이드 바이오마커 | 17-OHP · A4 · T · 코르티솔 · ACTH · 알도스테론 · DOC · DHEA |
| 4. 임상 엔드포인트 | Na · K · PRA · 부신 크기 · GC 과다/부족 지표 + 목표 달성표 |
| 5. 시나리오 비교 | 현재 처방 vs 비교 처방 vs 무치료 vs 정상 |
| 6. 바이오마커 대시보드 | HC × crinecerfont 용량에 대한 A4 반응면 |
| 7. 성장과 골 | 키 · 골령 · BMD · 성인 신장 · 골단 폐쇄 연령 |
| 8. 가상 집단 | n명 두 아암 동시 시뮬레이션, 목표 달성률 분포 |

---

## 실행 방법 (How to Run)

```bash
# ODE 모델 + 12개 시나리오
Rscript cah_mrgsolve_model.R

# 96개 자동 검증 체크
Rscript cah_validation_checks.R

# Shiny 대시보드
Rscript -e 'shiny::runApp("cah_shiny_app.R")'

# 기계론적 지도
dot -Tsvg cah_qsp_model.dot -o cah_qsp_model.svg
dot -Tpng -Gdpi=150 cah_qsp_model.dot -o cah_qsp_model.png

# 참고문헌 PMID 검증
python3 ../scripts/validate_refs.py cah_references.md
```

필요 패키지: `mrgsolve`, `dplyr`, `ggplot2`, `tidyr`, `shiny`, `DT`, `patchwork`.

---

## 주요 모델 통찰 (Key Model Insights)

1. **레닌은 알도스테론을 구제할 수 없습니다.** 차단이 상류에 있기 때문이며,
   이것이 염손실의 기계론적 이유입니다. 모델에서 PRA가 14.9배로 올라도
   알도스테론은 31 pmol/L에 머뭅니다.
2. **통상적 HC 요법은 안드로겐을 정상화하지 못합니다.** 짧은 반감기 때문에
   하루 중 상당 시간이 무보충 상태이며, 이것이 서방형 HC와 CRF1 길항제가
   개발된 이유입니다. 모델은 CAHtalyst 기저값을 그대로 재현합니다.
3. **성인 신장은 U자형입니다.** GC가 부족하면 안드로겐이 골령을 앞당겨 키를
   잃고, 과다하면 성장을 직접 억제해 키를 잃습니다. 최선의 결과는 GC를 올리지
   **않고** 안드로겐을 조절할 때 나옵니다(모델: 165.4 cm vs 통상 161.7 cm).
4. **CRF1 길항제는 코르티솔을 대체하지 않습니다.** 단독 투여 시 코르티솔 결핍은
   그대로 남습니다 — 음성 대조로 명시적으로 검증됩니다.
5. **21-OHD에서 DOC는 낮습니다.** 높은 DOC와 고혈압은 11β-수산화효소 결핍의
   소견이며, 이 모델은 둘을 구분합니다.

---

## 파일 (Files)

| 파일 | 내용 |
|------|------|
| [`cah_qsp_model.dot`](cah_qsp_model.dot) | 기계론적 지도 소스 |
| [`cah_mrgsolve_model.R`](cah_mrgsolve_model.R) | 40-ODE 모델 + 12개 시나리오 |
| [`cah_validation_checks.R`](cah_validation_checks.R) | 96개 자동 검증 (96/96 통과) |
| [`cah_shiny_app.R`](cah_shiny_app.R) | 8탭 대시보드 |
| [`cah_references.md`](cah_references.md) | 96개 참고문헌 (94개 PMID 자동 검증) |
| [`cah_validation_report.md`](cah_validation_report.md) | 2026-12-16 검증 보고서 |

---

## 한계 (Limitations)

성별이 모델링되지 않으며(테스토스테론은 부신 유래만), 사춘기는 골령 의존적
성장 급등으로만 표현됩니다. 21-deoxycortisol, 서방형 HC의 별도 흡수 모델,
혈역학적 위기 모델, 산전 dexamethasone은 포함되지 않습니다. 전체 목록은
검증 보고서 §9를 참조하십시오.

**연구용 모델이며 임상 의사결정 도구가 아닙니다.**

---

*생성 2026-06-25 · v2 재작성 및 검증 2026-12-16 | Claude Code Routine (CCR)*
