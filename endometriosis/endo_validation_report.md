# Endometriosis — 모델 검증 보고서 (Validation Report)

**검증일 (UTC):** 2026-12-18
**대상:** `endometriosis/` — v1.0 (2026-06-20) mrgsolve 모델, 6탭 Shiny 앱, 기계론적 지도, 참고문헌 44항목
**검증자:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**환경:** R 4.3.3 · mrgsolve 2.0.1 · shiny 1.8.0 · DT · Graphviz 2.43 · Chromium (Playwright) · Ubuntu 24.04
**판정:** **FAIL → PASS (v2.0, 기록된 미달 7건)** — 37-ODE 재구축, 52개 정량 검증 중 45개 통과
(적합값 3개 포함), Shiny 앱을 모델을 source하는 9탭으로 재작성(96개 출력 중 94개 렌더, 나머지 2개는 의도된 "약물 없음" 안내),
참고문헌 73/73 PMID 확인

재현: `Rscript endo_validation_checks.R` (결과는 `endo_validation_results.txt`),
`node endo_shiny_test.js` (앱 실행 후 headless Chromium으로 9탭 전수 확인).

---

## 1. 요약 (Executive summary)

v1.0 모델은 **컴파일되지 않았습니다.** 디렉토리 README는 "지도와 mrgsolve 모델은 추후 추가
예정"이라고 적었지만 둘 다 이미 있었습니다. Shiny 앱(6탭)은 잘 실행되었으나 mrgsolve 모델을
쓰지 않고 약물별 효과 비율을 하드코딩한 별도 계산이었습니다.

모델을 강제로 돌려 보면 결함은 컴파일 오류보다 훨씬 심각했습니다. **약을 하나도 쓰지 않은
환자가 며칠 만에 폐경 상태가 되었습니다.**

| # | v1.0 결함 (패치 후 실행 결과) | 심각도 |
|---|---|---|
| 1 | `mread_cache("endo_qsp", tempdir(), endo_code)` — 모델 코드를 **파일 이름** 인자로 넘겨 컴파일 불가. 패치해도 `ev(...) %>% param(...)`가 정의되지 않은 메서드라 다시 중단 | 치명 |
| 2 | **기저선이 정상상태가 아님** — 무처치 혈청 E2가 100 → **6.9 pg/mL**로 수일 내 붕괴, 6개월 만에 요추 BMD **−34.7%**, 병소량 **−92%** (치료 없이) | 치명 |
| 3 | 통증 점수가 **모든 시나리오에서 정확히 4.00** — NGF가 기저값 아래로 떨어지면 자극항이 0이 되어 통증이 절대 움직이지 않음 | 치명 |
| 4 | leuprolide에서 GnRH-R 활성 **−1.44**, FSH **−3.97 IU/L** (음수) — 하한 없는 감소항 | 높음 |
| 5 | elagolix 150 mg QD와 200 mg BID의 E2가 **동일**(2.04 pg/mL) — 길항 효과가 농도와 무관하게 포화 | 높음 |
| 6 | letrozole이 E2·병소에 **아무 영향 없음**; dienogest Cmax **1.7 ng/mL** (실측 ~52–57) | 높음 |
| 7 | 참고문헌 43개 PMID 중 **33개가 엉뚱한 논문** | 높음 |
| 8 | 지도: 억제 관계 ~47개가 일반 화살표로 그려짐, 중복 엣지 5개, `splines=ortho`로 엣지 라벨 미표시 | 중간 |
| 9 | Shiny 앱이 모델과 분리 — 실행은 되지만(Chromium 6탭, 오류 0) 통증·병소 효과를 약물별 고정 비율로 하드코딩(예: elagolix 150 mg 월경통 −55%), leuprolide depot은 ka 0.02/h의 1차 흡수 "경구" 약처럼 계산 | 중간 |

v2.0은 처음부터 다시 작성했습니다. 모든 질환 상태를 `dX/dt = k·(drive − X)` 꼴로 쓰고 drive를
기저값으로 정규화했기 때문에, 무처치 환자는 **정확한 고정점**에 있습니다 (5년 상대 표류 3×10⁻¹¹).

---

## 2. 참고문헌 — 43개 중 33개 PMID 오류 → 73/73 확인

`scripts/validate_refs.py`로 전 항목을 PubMed E-utilities에 조회했습니다. 초기 결과는 **10/43 통과**.
틀린 PMID 대부분은 실재하지만 무관한 논문을 가리켰고, 상당수가 정답과 1–2만큼 떨어진 번호였습니다
(번호를 조회하지 않고 추정한 흔적).

| 인용 | 적힌 PMID | 그 PMID의 실제 논문 | 정답 |
|---|---|---|---|
| Strowitzki 2010, dienogest vs leuprolide | 20188814 | 탄저균의 폐→림프절 이동 (Microb Pathog) | **20089522** |
| Taylor 2017 NEJM, elagolix | 28985706 | "A total eclipse…or a partial eclipse" (Perfusion) | **28525302** |
| Giudice & Kao 2004 Lancet | 15488215 | 난소조직 이식 후 생아 출산 | **15541453** |
| Zondervan 2020 NEJM | 31777792 | 류마티스 관절염 환자의 혈압 | **32212520** |
| Bulun 2009 NEJM | 19144943 | 같은 호의 "거미혈관종" 이미지 | **19144942** |
| Zeitoun 1998, HSD17B2 | 9851797 | Laron 증후군 GH 수용체 변이 | **9851796** |
| Ng 2017, elagolix | 28324010 | LXRβ와 글루코코르티코이드 | **28323948** |
| Bulun 2000, aromatase inhibitors | 12065431 | DNA-PK에 의한 DNA 말단 연결 | (삭제, 주제 문헌으로 대체) |

또 PCOS 리뷰(Shayya & Chang)가 주제와 무관하게 들어 있었고, "Bhattacharya 2019 HPG 축
자궁내막증 모델"은 존재가 확인되지 않아 삭제했습니다. Sampson 1927 *Am J Obstet Gynecol*은
PubMed에 없어 같은 해 색인된 *Am J Pathol* 동반 논문(PMID 19969738)으로 바꾸고 그 사실을 표기했습니다.

새 목록은 11개 섹션 73항목이며, v2.0 보정에 쓴 임상·PK 문헌(EM-I/II, Archer 2020, SPIRIT 1/2,
Duijkers 2025, Strowitzki 2010 ×2, Hornstein 1998, Surrey 2002, Periti 2002, Shin 2013, Sioufi 1997,
Abbott 2004, Guo 2009, Marjoribanks 2015, Brown 2017, Suleiman 2020, Stodtmann 2021 등)을 모두 포함합니다.
**최종 73/73 검증 통과.**

---

## 3. v2.0 모델 구조

37 ODE, 시간 단위 시간(h). 상세는 `endo_mrgsolve_model.R` 헤더와 디렉토리 README 참조.

- **PK 19:** elagolix 2-구획(겉보기 경구), leuprolide 1개월 depot을 초기 burst(7%)와 microsphere
  방출(t½ ~18일) 두 depot으로 분리, relugolix, dienogest, norethindrone(흡수량의 0.3%가 EE로 전환 —
  NETA 5 mg ≈ 경구 EE ~20 µg, Chu 2007의 1 mg ≈ 4–6 µg과 일치), EE, 경구 E2(에스트론 황산염 저장고를
  흡수 속도 0.07/h로 표현), letrozole, naproxen.
- **HPO 6:** GnRH-R 가용도(작용제 점유 시 탈감작) × (1 + flare·점유) × (1 − 길항제 점유) × (1 − 프로게스틴
  중추억제)가 LH/FSH를 구동하고, E2(EE는 되먹임에서 8배 효력)와 P4의 음성 되먹임을 받습니다.
  FSH → 난포 코호트 → E2 생산(아로마타제 억제 시 감소), 난포 × LH → 배란 분율 → 주기평균 P4.
- **자궁 1:** E2-당량이 정위 자궁내막을 키우고 프로게스틴이 위축시키며, 출혈 강도 = 내막^1.5 ×
  (배란성 철회출혈 60% + 비배란성 40%).
- **병소·복막 8:** 병소 E2 = 65% 순환 E2 + 35% 병소 아로마타제(PGE2가 유도, letrozole이 억제), PR이
  유도하는 HSD17B2 불활성화는 병소 프로게스테론 민감도(P_SENS)만큼만 작동. 병소 성장 = ER 활성 ×
  PR 효과 × 혈관밀도 × PGE2, 소실 = NK(IL-6·PGE2가 억제) + 비면역 사멸, 역행성 월경이 이식 유입.
- **통증 1 + 대수식:** 월경성 통각 = 출혈 × (자궁 프로스타글란딘 + 병소 출혈), 비월경성 통각 =
  √병소 × 신경섬유밀도 × PGE2^0.7, 두 통각이 중추 감작(t½ ~145일)을 구동. 월경통 NRS와 NMPP NRS는
  각 통각과 중추 감작의 가중합 × (1 − 위약/기대 효과).
- **뼈 2:** 흡수 = 1 + 3 × (1 − E2eq³/(E2eq³ + 15³)), 형성은 흡수 증가분의 60%를 ~4개월 지연으로 따라감.

---

## 4. 보정 결과 (`endo_validation_results.txt`)

**45 PASS / 7 MISS / 52 checks.** 적합값(fit)은 반응자 역치 2개(위약군)와 통증 구조 가중치를 맞춘
EM-I 200 mg BID 월경통 1개, 총 3개입니다. 그 외는 모두 예측입니다.

| 영역 | 주요 결과 (모델 vs 근거) |
|---|---|
| 구조 | 5년 표류 3×10⁻¹¹ · 12개 시나리오 52주간 음수 상태 없음 · elagolix 질량수지 0.9997 |
| PK 10/10 | elagolix 150 mg Cmax 533 vs 574, AUC 1244 vs 1292, 200 mg Cmax 710 vs 774; leuprolide burst 4.8 (4.6–13.1), plateau 0.31 (0.3–1.4); dienogest Cmax 46.5 vs 56.6, AUC 569 vs 613; letrozole 아로마타제 억제 98.3%; naproxen 79 µg/mL |
| HPO 12/13 | leuprolide flare 1.5× → E2 8.9 (<20–30) → 마지막 주사 16주 후 61; elagolix 150 QD E2 46(부분), 200 BID 11(거의 완전), 150 QD 배란 41% (47–57%); relugolix CT E2 36.9 (36.8–39.1), 배란 5%, 중단 후 3.3주에 배란 회복 (23.5일); dienogest E2 49, 배란 억제; letrozole 단독 FSH 1.5× (폐경 전 단독 사용 불가의 근거) |
| 뼈 8/9 | leuprolide 24주 −3.52 (−4.04), 52주 −5.76 (−6.3), +NETA 5 mg −0.42 (보존), 52주 치료 1년 뒤에도 −5.5 (미회복, Surrey 2002); dienogest −0.19 (+0.25); elagolix 150 −0.20 (−0.32), 24개월 −0.54 (모델 기반 −0.91~−1.45); relugolix CT −0.46 (−0.70/−0.78) |
| 통증 8/12 | 위약 19.8/36.5% (fit); elagolix 200 월경통 70.5% (75.8, fit); **예측:** elagolix 150 NMPP 51.5 (50.4), relugolix CT 월경통 77.8 (75), 24주 위약 월경통 20 (27/30), dienogest − leuprolide 5.2점 (≈0), naproxen 월경통 반응 50.5% (45–53) |
| 경과 4/5 | leuprolide 24주 IL-6 0.54×, 병소 0.63×(부분 퇴축), naproxen 병소 0.93×(질병 조절 없음), 중단 1년 후 병소 재성장(1.12×) |

### 기록된 미달 (7건)

| ID | 항목 | 모델 | 근거 | 해석 |
|---|---|---|---|---|
| H6 | elagolix 200 mg BID 배란 분율 | 5% | 32% (Archer 2020) | 모델의 200 BID 억제가 실제보다 깊음. 같은 이유로 B4도 미달 |
| B4 | elagolix 200 mg BID BMD 24주 | −3.94% | −2.61% (EM-I 본문) | E2 11 pg/mL에서 뼈 흡수가 leuprolide 수준. 실제 200 BID는 투약 간 E2 회복으로 평균 노출이 더 높을 것 |
| R4 | elagolix 150 mg 월경통 반응자 | 59% | 46.4% (EM-II 43.4%) | 출혈 감소가 월경통에 너무 직접 반영됨 |
| R6 | elagolix 200 mg NMPP 반응자 | 65.5% | 54.5% (EM-II 57.8%) | 강한 억제 시 NMPP 과대예측 |
| R8 | relugolix CT NMPP 반응자 (24주) | 77% | 58/66% | 동일 |
| R11 | dienogest/위약 평균 통증 감소비 (12주) | 3.1 | 1.8 (27.4 vs 15.1 mm) | 프로게스틴 효과 과대 또는 위약 효과 과소 |
| L2 | leuprolide 중단 24주 후 월경통 회복 | 기저의 55% | ≥70% (Guo 2009의 정성적 재발) | 중추 감작 반감기(~145일)가 회복을 늦춤 |

공통 원인은 **NMPP가 강한 호르몬 억제에서 포화되는 현상**(EM-I에서 150 → 200 BID로 늘려도 NMPP
반응자는 50.4 → 54.5%)을 모델이 재현하지 못한다는 점입니다. NMPP의 비호르몬성(근골격·내장 교차감작)
성분이 모델에 없기 때문으로 보이며, 다음 버전의 우선 과제입니다.

사후에 바꾼 검증 기준이 하나 있습니다. 처음 L5는 "leuprolide 중단 1년 내 병소가 기저의 80% 이상으로
재성장"이었으나 이를 뒷받침하는 정량 근거가 없었습니다(Guo 2009의 수치는 수술 후 재발). 그래서
"치료는 병소를 없애지 못하고, 중단 후 재성장한다"(중단 1년 후 병소 / 치료 종료 시 병소 > 1)로
바꿨습니다. 원래 기준으로는 미달(0.58)이었습니다.

---

## 5. Shiny 앱 — 재작성

v1.0 앱(924줄, 6탭)은 headless Chromium에서 6탭 모두 오류 없이 렌더되었습니다. 그러나 mrgsolve
모델을 전혀 호출하지 않았습니다. PK는 닫힌 해 1-구획 식이었고(leuprolide depot도 ka 0.02/h의 경구약처럼),
E2·통증·병소·BMD는 약물별 고정값(`drug_e2`, `drug_pain` 목록: 예를 들어 elagolix 150 mg 월경통 −55%,
leuprolide 병소 −55%)을 시간 곡선에 얹은 것이라, 모델을 고쳐도 앱의 숫자는 바뀌지 않는 구조였습니다.
새 `endo_shiny_app.R`은 모델 파일을 `source`하므로 항상 검증된 모델로 돌아갑니다. 탭 9개: 환자 프로파일 · PK · HPO 축 & E2 · 임상 엔드포인트 · 시나리오 비교 · 바이오마커 ·
골 안전성 · 가상 임상시험 · 정보.

- `shiny::testServer`: 6개 입력 조합 × 16개 출력 = 96개 중 **94개 렌더**. 나머지 2개는 자연경과
  시나리오의 PK 탭에서 의도적으로 띄우는 "No drug in this scenario." 안내(`validate(need())`)입니다.
- headless Chromium (`endo_shiny_test.js`): 9탭 모두 출력 오류 0, 서버 오류 0. 콘솔 오류 1건은
  favicon 404입니다.
- 이전 검증에서 반복된 `mrgsolve::req`가 `shiny::req`를 가리는 문제를 피하려고 `shiny::req()`를
  명시적으로 호출합니다.

---

## 6. 기계론적 지도

- 억제 관계 **47개**를 `arrowhead=tee`(T자, 적색)로 바꿨습니다. 예: BCL2/Survivin ⊣ 아폽토시스,
  E2 음성 되먹임 ⊣ FSH/LH, GnRH 길항제 ⊣ 수용체, AI ⊣ CYP19A1, NSAID ⊣ COX-2, IL-10 ⊣ 대식세포 활성,
  TGF-β ⊣ NK, SOD/catalase ⊣ ROS.
- 중복 엣지 5개 삭제(HIF-1α→VEGF, SF-1→CYP19A1, COX-2→PGE2 등).
- `splines=ortho` → `splines=true` (ortho에서는 엣지 라벨이 그려지지 않음), `rankdir=LR`로 바꿔
  22,923×4,663 px의 가로로 긴 그림을 12,055×13,937 px로 정리.
- v2.0 기전 추가: HSD17B2 결핍과 PR 유도 상실, relugolix CT와 E2 add-back, NETA → EE 전환, NETA 5 mg
  add-back, letrozole 단독의 FSH 반동, naproxen, 에스트로겐 역치, 37개 ODE 상태 클러스터.
- 결과: 190 노드, 281 엣지, 12 클러스터, 미정의 노드 0. SVG와 150 dpi PNG를 다시 렌더링했습니다.

---

## 7. 한계

- 주기 평균 HPO 모델이라 일별 호르몬 파동과 LH surge는 표현하지 않습니다.
- 자연경과는 고정점입니다. 가상환자 집단에 병소 진행 이질성(6개월간 진행 45% · 정체 33% · 호전 22%,
  Abbott 2004)이 아직 없습니다.
- 통증 반응자 분석은 보고 잡음(SD 0.25, 사전 고정)을 가정하며, 반응자 역치는 위약군에 적합했습니다.
- 불임, 자궁내막종, 심부 자궁내막증, 수술과 수술 후 재발은 범위 밖입니다.
