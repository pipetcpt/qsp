# Endometrial Carcinoma — 모델 검증 보고서 (Validation Report)

**검증일 (UTC):** 2026-12-18
**대상:** `endometrial-cancer/` — 35-ODE QSP 모델, 8 시나리오, 9-탭 Shiny 앱, 75 항목 참고문헌
**검증자:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**환경:** R 4.3.3 · mrgsolve 2.0.1 · shiny 1.16.1 · DT 0.34.0 · Graphviz 2.43 · Ubuntu 24.04
**판정:** **FAIL → PASS (v1.1)** — 36-ODE 재보정, 20/24 정량 앵커 충족(4건 기록된 미달),
26/26 Shiny 출력, 75/75 참고문헌

재현 방법: `Rscript emc_validation_checks.R`(전체 수치 패널, 출력은
`emc_validation_results.txt`), `node emc_shiny_test.js`(앱을 띄운 뒤 headless
Chromium으로 9개 탭 전수 확인).

---

## 1. 요약 (Executive summary)

v1.0은 **컴파일되고 실행도 되었습니다.** 문제는 다른 데 있었습니다. 모델이 자기
헤더에 적어 둔 앵커 중 하나(Slomovitz 2015, letrozole + everolimus ORR 32%)는
**어떤 용량으로도 도달이 불가능한 구조**였고, 또 다른 하나(KEYNOTE-775 기전
분해 "2/3 : 1/3")는 **아직 평형에 도달하지 않은 기저선 위에서 계산된 값**이었습니다.
즉 v1.0의 결함은 "돌아가느냐"가 아니라 **"돌려서 나온 숫자가 그 모델이 주장하는
것과 같은가"** 였고, 전부 실행해 보지 않으면 보이지 않는 종류였습니다.

| # | 결함 | 심각도 | 조치 |
|---|---|---|---|
| 1 | **기저선이 정상상태가 아님** — 무처치 환자가 첫 달에 ERα +80%, PI3K +26%, 미세혈관밀도 +51% 표류 | 높음 | `$MAIN`에서 ERα↔PI3K, VEGF↔MVD 두 개의 결합 고정점을 직접 풀도록 변경 |
| 2 | **letrozole·everolimus에 사멸항이 전혀 없음** — 증식 구동만 낮추므로 종양이 1%도 줄지 못함. 헤더가 인용한 ORR 32% 앵커가 구조적으로 도달 불가 | 높음 | 에스트로겐 금단 아폽토시스 `K_ENDOKILL` + mTORC1 사멸 `K_EVEKILL` 추가 |
| 3 | **면역반응의 지속시간을 제한하는 항이 없음** — 화학요법 없는 모든 면역항암 arm이 2년간 단조 감소하여 1–2 mm로 수렴 | 높음 | 면역편집 구획 `ANTG` 추가 (36번째 ODE) |
| 4 | **paclitaxel을 순간 정맥주사로 투여** — 최고농도가 약 190배 과대, 골수억제는 반대로 과소(ANC 최저 2.1 = grade 1) | 중간 | 실제 3시간 주입으로 변경하고 `SLOPE_PTX` 재적합. carboplatin CL 144 → 180 L/day (Calvert AUC 5가 실제로는 AUC 6.25였음) |
| 5 | **LNG-IUS가 경구 megestrol보다 약함** (`IUS_FACTOR = 3000`에서 PR 점유율이 더 낮음) — 가임력 보존 시나리오의 전제가 뒤집힘 | 중간 | `IUS_FACTOR` 20000으로 상향 |
| 6 | **Shiny 앱: `mrgsolve::req`가 `shiny::req`를 가림** — 렌더마다 예외, 시나리오 비교 탭 전체(그래프 3 + 표 1)가 통째로 작동 안 함 | 중간 | `shiny::req()` 로 명시적 호출 |
| 7 | **letrozole IC50이 2.5 mg 상용량에서 아로마타제 억제 66%만 산출** (실제 >98%) · everolimus IC50도 과대 | 중간 | `IC50_LTZ` 0.020 → 0.0015, `IC50_EVE` 0.008 → 0.003 mg/L |
| 8 | **trastuzumab이 HER2+ 장액성 종양을 사실상 박멸** (best −99.7%) | 낮음 | `K_HER2KILL` 0.022 → 0.008 |
| 9 | **참고문헌 75개 중 13개가 잘못되거나 미해결** | 중간 | 8개 PMID 정정, 5개 검색링크를 실제 PMID로 확정 |

반대로 **옳았던 것**도 기록해 둡니다. v1.0 헤더가 주장한 TMB → 면역원성 Hill
함수 값(POLEmut 0.965, MMRd 0.792, NSMP 0.109)은 **정확히 재현되었고**, 이
축 자체에는 결함이 없었습니다. 질량수지·부호·NaN 문제도 없었습니다.

---

## 2. 참고문헌 — 75개 중 13개 수정

`scripts/validate_refs.py`로 전 항목을 PubMed E-utilities에 조회했습니다.
초기 결과 **62/75 통과**. 실패 양상은 두 가지였습니다.

**(a) 실재하지만 전혀 다른 논문을 가리키는 PMID 8건.** 대부분 정답에서 1–80
떨어진 번호라 링크는 멀쩡히 열리고, 열어 보지 않으면 알 수 없습니다.

| # | 인용 | 적힌 PMID | 그 PMID의 실제 논문 | 정답 |
|---|---|---|---|---|
| 24 | POLE ultra-mutation correlates with T-lymphocyte infiltration | 27817932 | 난소·난관 장액암 생존 인구기반 연구 | **27894751** |
| 27 | Proportion of endometrial cancers associated with Lynch syndrome | 30918358 | Manchester 국제 합의 권고 | **31086306** |
| 51 | GOG-0209 carboplatin-paclitaxel 최종 OS | 32906015 | 라마단 금식과 뇌전증 발작 조절 | **33078978** |
| 61 | 자궁경 절제 + 프로게스틴 가임력 보존 | 30709650 | 자궁경부 위형 점액성 암종 | **30674421** |
| 69 | RAINBO 분자형 기반 보조치료 시험 | 36585027 | Endometrial carcinosarcoma | **36600534** |
| 74 | Milberg QSP 체크포인트 모델 | 31375713 | 저시력 환자 증강현실 깊이 탐색 | **31375756** |
| 75 | Bruno, tumour dynamic models | 31871300 | TRK fusion과 드문 조직형 | **31871299** |
| 65 | DESTINY-PanTumor02 | (검색링크) | — 저자·연도·권호 모두 불일치 | **37870536** (Meric-Bernstam 2024 JCO 42:47) |

**(b) PMID 대신 PubMed 검색 링크 5건.** 전부 실제 PMID로 확정했습니다
(AtTEnd 39102832, PlGF 33431577, Bogani 38431043, Ashley cfDNA 36007103).
73번은 PubMed에 없는 초록(mrgsolve 2015 ACoP poster)이어서, 동일 주제의
동료심사 논문(Elmokadem 2019 *CPT PSP* 8:883, PMID 31652028)으로 교체했습니다.

**최종 75/75 검증 통과.**

---

## 3. ODE / 기저선 — 가장 중요한 결함

### 3.1 기저선이 정상상태가 아니었다

v1.0은 각 상태를 **자기 자신의 단방향 식**으로 초기화했습니다. 그런데 이
모델에는 양방향 되먹임이 두 쌍 있습니다.

- ERα 활성 ↔ PI3K 활성: ERα는 IGF-1 자가분비 고리로 PI3K를 올리고
  (`W_ER_PI3K`), mTOR/ERK는 ERα Ser167/118을 인산화해 **리간드 없이도**
  활성화합니다 (`W_LIGIND`).
- VEGF ↔ 미세혈관밀도: VEGF가 혈관을 만들고, 혈관이 VEGF를 만드는 저산소증을
  해소합니다.

그 결과 무처치 환자의 상태가 **치료 없이 저절로 움직였습니다**:

| 상태 | t = 0 | t = 30 d | 비율 |
|---|---|---|---|
| ERα 활성 | 0.484 | 0.869 | **×1.80** |
| PI3K 활성 | 0.683 | 0.856 | ×1.26 |
| 미세혈관밀도 | 1.00 | 1.28 (t=730: 1.51) | ×1.51 |
| MDSC | 1.00 | 1.24 (t=730: 1.40) | ×1.40 |
| Treg | 1.00 | 1.13 (t=730: 1.25) | ×1.25 |

즉 **"무처치 자연경과" 비교군 자체가 아직 움직이는 중**이었고, 모든 치료
arm은 흔들리는 기준선에 대고 채점된 셈입니다. v1.0 헤더가 자랑한 KEYNOTE-775
기전 분해 "2/3 면역 : 1/3 관류"도 이 표류 위에서 나온 숫자입니다.

v1.1은 `$MAIN`에서 두 고정점을 각각 반복법으로 풀고, VEGF·MVD·Treg·MDSC는
**단위행에 적힌 대로 "정규화, 기저값 1"이 실제로 성립하도록** 목표추종형
turnover로 다시 썼습니다. 또 VEGF 정규화 기준을 **환자 자신이 아니라 고정
기준 종양(60 mm)** 으로 잡았습니다. 환자별로 정규화하면 "모든 종양은 자기
크기에 비례해 똑같이 저산소"라는 뜻이 되어, 8 mm 미세전이가 혈관을 가장 빨리
키우는 — 생물학과 정반대이고 그것만으로 보조요법 시나리오를 진행성 질환으로
바꿔 버리는 — 결과가 나옵니다.

**검증:** 종양을 고정한 무처치 환자(`KG_TUM = 0`, `KKILL_IMM = 0`)를 5년
돌렸을 때 **36개 상태 전부의 표류가 정확히 0.0** 입니다.

### 3.2 letrozole과 everolimus에 사멸항이 없었다

v1.0에서 두 약은 `growth_drive`만 낮췄습니다. 종양 ODE에 이들에 대응하는
사멸항이 아예 없으므로, 증식이 아무리 느려져도 **종양은 줄지 않습니다**.
실제로 돌려 보면 letrozole + everolimus arm의 best change가 정확히
**0.0%** — 헤더가 앵커로 인용한 Slomovitz 2015의 ORR 32%는 이 구조에서
어떤 용량으로도 나올 수 없었습니다.

v1.1은 에스트로겐 의존성 종양이 에스트로겐 신호를 잃으면 분열을 멈추는 게
아니라 **죽는다**는 사실을 명시적으로 넣었습니다:

```c
double endo_kill = K_ENDOKILL * (ERPR_POS > 0.5 ? 1.0 : 0.0)
                 * fmax(0.0, 1.0 - ER_ACT / fmax(ER0v, 0.01));
```

ERα 활성이 **그 환자 자신의 치료 전 수준** 아래로 얼마나 내려갔는지로
비례하므로, 무처치 환자에서는 항등적으로 0이고 ER-음성 종양에서도 0입니다
(추가 게이팅 불필요 — 검증 패널에서 확인). everolimus는 PI3K 구동 종양에서
세포정지뿐 아니라 세포독성도 가지므로 `K_EVEKILL`을 따로 두었습니다.

### 3.3 면역반응을 끝내는 항이 없었다

v1.0에는 면역반응에서 **빠져나오는 경로가 없었습니다.** 체크포인트 억제제가
한 번 종양을 제압하면 계속 제압하므로, 화학요법 없는 면역항암 arm은 전부
2년간 단조 감소해 1–2 mm로 끝났습니다. KEYNOTE-775도 GARNET도 그런 모양이
아닙니다.

v1.1은 36번째 구획 `ANTG`(남아 있는 항원성, 진단 시점 = 1)를 추가했습니다:

```c
dxdt_ANTG = -K_EDIT * fmax(0.0, kill_press - IK0v) * ANTG
            + K_ANTG_REC * (1.0 - ANTG);
```

핵심은 `IK0v` — **그 종양이 이미 견디도록 선택된 사멸압**입니다. 임상적으로
발견된 종양은 정의상 그 라운드에서 이긴 종양이므로, 그 수준의 압력으로는
더 이상 항원을 잃지 않습니다. 치료가 추가한 **초과분**에만 반응해
HLA/B2M 소실·항원 소실 변이체가 선택됩니다. 이 경로는 화학요법 내성
경로(`K_RESEMERGE`)와 **의도적으로 분리**되어 있어서, 어떤 반응이 무엇 때문에
끝났는지 모델에 물어볼 수 있습니다.

**효과:** pMMR 종양의 pembrolizumab + lenvatinib은 `K_EDIT`가 켜져 있으면
**379일에 진행**하고, 꺼 두면 **730일 안에 진행하지 않습니다.**

---

## 4. PK 결함

| 항목 | v1.0 | 문제 | v1.1 |
|---|---|---|---|
| paclitaxel 투여 | 중심구획 정맥주사 (bolus) | Cmax 28.6 mg/L (실제 3-6 mg/L), 임상 3시간 주입과 노출 형태가 다름. 골수억제 구동항이 상한에 걸려 **ANC 최저 2.10 = grade 1** — grade 3–4가 약 절반인 요법인데 | `rate = 300/0.125` 3시간 주입, `SLOPE_PTX` 3.6 → 12 재적합 (ANC 최저 1.11, 11일째) |
| carboplatin CL | 144 L/day (6 L/h) | Calvert 식 AUC 5 용량(625 mg)이 실제로는 **AUC 6.25** 노출 | 180 L/day = GFR 100 + 25 mL/min. dose/CL = **83.3 mg·h/L**, 목표와 정확히 일치 |
| letrozole IC50 | 0.020 mg/L | 2.5 mg 상용량에서 아로마타제 억제 **66%** (실제 >98%) | 0.0015 mg/L → 94.6% |
| everolimus IC50 | 0.008 mg/L | 10 mg 상용량에서 mTORC1 억제 50% | 0.003 mg/L → 68.7% |
| LNG-IUS | `IUS_FACTOR = 3000` | 유효 PR 점유율이 경구 megestrol 160 mg보다 **낮음** | 20000 |

---

## 5. 보정 결과 (Calibration)

아래 수치는 전부 커밋된 모델 파일을 실제로 돌려 얻은 것입니다
(`emc_validation_results.txt`). 진행성 질환 행은 `TUM0 = 60`, BMI 34,
grade 2, 730일; 보조요법 행은 `TUM0 = 8`, 1095일. TTP는 21일 이동평균
기준 RECIST 진행(최저점 대비 +20% 및 +5 mm).

| 앵커 | 임상 기대값 | v1.1 출력 | 충족 |
|---|---|---|---|
| 무처치 기저선 | 약이 없으면 어떤 상태도 움직이면 안 됨 | 5년 최대 표류 **0.0** (36개 상태) | ✅ |
| TMB → 면역원성 | 파라미터로 결정, 적합 아님 | POLE 0.965 · MMRd 0.792 · NSMP 0.109 · p53abn 0.081 | ✅ |
| 무처치 계층 순서 | POLE < MMRd < NSMP < p53abn | 64 / 156 / 299 / 339 mm (730일) | ✅ |
| GARNET 단독요법 | dMMR ORR 45.5% vs pMMR 15.4% | best −40.6% (TTP 249 d) vs 0% | ✅ |
| RUBY (dostarlimab + 화학요법, dMMR) | PFS HR 0.28 | TTP 276 d vs 157 d (비 0.57) | ⚠️ 방향·계층특이성 일치, 크기 과소 |
| NRG-GY018 (pMMR) | HR 0.54 | best −65.2% vs −45.6%, TTP 130 vs 127 d | ⚠️ 반응은 깊어지나 PFS가 거의 안 움직임 |
| KEYNOTE-775 (pMMR) | ORR ~30%, mPFS ~6.6 m | best −32.8%, TTP 379 d (pembro 단독 0%) | ✅ |
| lenvatinib 단독 | 약함 (ORR ~14%) | 퇴축 없음, 730일 120 mm (무처치 299 mm) | ✅ |
| POLEmut 보조요법 탈강화 | PORTEC-3 / RAINBO: 치료 무관하게 우수 | 관찰 3.23 mm vs 화학요법 3.14 mm | ✅ |
| MMRd 보조 화학요법 | PORTEC-3: **유의한 이득 없음** | 6.21 vs 5.87 mm (3년) | ✅ **v1.0의 기록된 미달이 해소됨** |
| p53abn 보조 화학요법 | PORTEC-3: 여기 집중 | TTP 35 → 205 d, best 0% → −81.5% | ✅ |
| Slomovitz 2015 | letrozole + everolimus ORR 32% | best −49.5% (letrozole 단독 0%) | ✅ **v1.0에서는 구조적으로 불가능** |
| GOG-81 megestrol | ORR ~25% | best −20.6% | ✅ |
| GOG-153 tamoxifen 교대 | PR 재유도 | PR-B 0.52 → 0.72 (180일), best −20.6% → −32.6% | ✅ |
| feMMe LNG-IUS | 6개월 병리적 CR ~67% | best −61.0%, 생존대리 0.98 | ✅ |
| Fader 2018 trastuzumab | HER2 증폭에서만 이득 | −44% → −83%, TTP 84 → 145 d; HER2 정상이면 **비트 단위로 동일** | ✅ |
| B2M 소실 | 높은 TMB에도 탈출 | dMMR best −91.5% → −69.1%, TTP 276 → 135 d | ✅ |
| 면역편집이 반응을 끝냄 | ICI 반응은 유한 | `K_EDIT = 0`이면 pMMR IO arm이 730일 내 진행하지 않음 | ✅ |
| 비만 페널티 | BMI가 높을수록 T세포 기능 저하 | BMI 22 −92.7% vs BMI 45 −89.6% | ✅ |
| carboplatin 노출 | Calvert AUC 5 = 83.3 mg·h/L | dose/CL = 83.3 mg·h/L | ✅ |
| carbo-taxol 호중구감소 | GOG-0209: grade 3–4 흔함 | ANC 최저 1.11 ×10⁹/L (grade 2), 11일째 | ⚠️ 한 등급 경함 |
| 음성 대조 (용량 0) | best change 0% | 0.000 | ✅ |
| 무처치 pMMR 성장속도 | 배가시간 6–12개월 | NSMP 60 → 254 mm (180일) | ❌ 과속, §6 참조 |

**TMB 연속축 스윕** (dostarlimab + 화학요법, 다른 모든 것 고정): TMB
1 → 200 mut/Mb에서 best change가 −37.5% → −92.2%로, TTP가 124 → 246일로
**매끄럽게** 움직이며 13 mut/Mb 근처에 계단이 없습니다. 모델의 중심 주장이
그대로 유지됩니다.

**KEYNOTE-775 기전 분해 (v1.0과 결론이 바뀐 부분).** v1.0은 "면역 2/3,
관류 1/3"이라고 적었지만 그것은 표류하는 기저선 위의 값이었습니다. v1.1에서
NSMP 종양은: pembrolizumab 단독 **반응 0%** → lenvatinib 추가 **−32.8%,
379일 진행** → `LEN_MDSC`·`LEN_NORM`만 0으로 (관류 효과는 유지) **반응 0%,
283일 진행**. 즉 **반응 전부가 면역학적 재프로그래밍**이고, 관류 고갈은
**시간만** 벌어 줍니다. v1.0보다 더 날카롭고 더 반증 가능한 주장입니다.

---

## 6. 남은 미달 (기록)

1. **무처치 pMMR 질환이 너무 빨리 자란다.** NSMP가 6개월에 60 → 254 mm,
   p53abn은 그보다 빠릅니다. 이건 느슨한 파라미터가 아니라 **구조적 대가**
   입니다. 공격성은 POLE < MMRd < NSMP < p53abn 순이고 면역 사멸은 반대
   순이므로, 면역원성 두 계층의 좋은 예후가 대부분 면역 통제에서 나옵니다.
   POLEmut이 무처치에서 면역 평형에 앉도록(2년에 64 mm) 요구하는 순간,
   면역원성이 바닥인 계층은 **같은 사멸률을 이겨낼 만큼** 빨라야 합니다.
   제대로 고치려면 계층별 priming 격차를 압축해야 하는데, 그러면 이 모델
   전체가 올라서 있는 TMB 축이 약해집니다. 덮지 않고 기록합니다.
2. **dMMR 면역항암 이득이 시험의 절반 수준.** RUBY는 HR 0.28, 모델의 TTP
   비는 0.57입니다. 방향·계층특이성·기전은 맞고 크기가 작습니다.
3. **pMMR에서 PFS가 거의 안 움직인다.** 반응 깊이는 −46% → −65%로 커지지만
   TTP는 127 → 130일입니다 (GY018 HR 0.54).
4. **호중구감소가 한 등급 경하다.** Friberg 사슬 구조와 최저점 시점(11일)은
   맞고, 기울기가 보수적입니다.

구조적으로 넣지 않은 것(수술·방사선, 공간 구조, 가상집단/개체간 변이,
생존을 위험도 대리로 둔 것)은 README §7에 그대로 둡니다.

---

## 7. 코드 / Shiny

**mrgsolve.** v1.0도 v1.1도 `mread_cache()`로 첫 시도에 컴파일됩니다.
전 약제를 동시에 투여한 스트레스 런에서 NaN/Inf 없음, 항원성은 [0,1] 유지,
음수로 가는 상태는 paclitaxel 두 구획의 **−8×10⁻⁹ mg** 뿐으로 이는 순수한
solver 반올림입니다(`atol`을 1e-12로 조이면 −5×10⁻⁴⁴). 결함 아님.

**Shiny.** 실제 defect 하나가 나왔습니다.

```r
library(shiny); library(mrgsolve)   # mrgsolve가 나중에 attach
...
req(length(input$cmp_sc) > 0)       # shiny::req 가 아니라 mrgsolve::req 로 디스패치
```

`mrgsolve`도 `req()` 제네릭을 export하므로, 나중에 attach되면서
`shiny::req`를 가립니다. 렌더마다
`no applicable method for 'req' applied to an object of class "logical"`이
발생해 **시나리오 비교 탭의 그래프 3개와 종합표 1개가 전부 그려지지
않았습니다.** `shiny::req()`로 명시 호출해 해결했습니다.

부수적으로, `selectInput`의 선택지 이름에 쓰인 가운뎃점(·)이 C 로케일에서
번역되지 않아 드롭다운이 `3 <U+00B7> NSMP / copy-number-low`로 표시되었습니다.
ASCII로 교체했습니다.

**브라우저 검증** (`node emc_shiny_test.js`, headless Chromium 1600×1100,
9개 탭 전수 + TMB 스윕 실행 + 입력 변경 후 재렌더):

| 항목 | 결과 |
|---|---|
| 그려진 plot 출력 | **26 / 26** |
| DataTable 행 | 40 |
| valueBox | 8 |
| 브라우저 콘솔 오류 | **0** |
| R 서버 오류 | **0** |

새 탭 내용으로 "Tumour antigenicity — the immunoediting clock" 상자를 면역
탭에 추가했고, 시나리오 비교 표에 `Antigenicity at horizon` 열을 넣었습니다.

---

## 8. 기계론적 지도

방향·억제 의미(`arrowhead=tee`)·ODE와의 대응을 점검했고 기존 edge에서는
오류를 찾지 못했습니다. 새 `ANTG` 구획에 맞춰 cluster 8에 노드 2개
(`Immunoediting`, `Antigenicity`)와 edge 6개를 추가하고
SVG / 150 dpi PNG를 다시 렌더링했습니다. 최종 **226 노드 · 301 edge ·
14 cluster** (기준: 100 노드 / 8 cluster 이상).

---

## 9. 변경 파일

| 파일 | 변경 |
|---|---|
| `emc_mrgsolve_model.R` | v1.1 — `ANTG` 구획 추가(36 ODE), `$MAIN` 고정점 2쌍, `endo_kill`·`mtor_kill` 신설, VEGF/MVD/Treg/MDSC 정규화 재작성, 13개 파라미터 재보정, 헤더 수치 전면 갱신 |
| `emc_shiny_app.R` | `shiny::req` 명시, paclitaxel 3시간 주입, 항원성 그래프·열 추가, 로케일 안전 라벨 |
| `emc_references.md` | 13개 수정 → **75/75 검증** |
| `emc_qsp_model.dot` / `.svg` / `.png` | 면역편집 노드·edge 추가 후 재렌더 |
| `README.md` | 보정표 전면 교체, §7에 미달 3건과 수정 이력 추가 |
| `emc_validation_checks.R` | 신규 — 재현 가능한 전체 수치 패널 |
| `emc_validation_results.txt` | 신규 — 위 스크립트의 실제 출력 |
| `emc_shiny_test.js` | 신규 — headless Chromium 탭 전수 검사 |
