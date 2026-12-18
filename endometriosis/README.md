# 자궁내막증 (Endometriosis) QSP Model — v2.0

> **검증 상태:** 2026-12-18 재검증 · FAIL → PASS (v2.0, 기록된 미달 7건) ·
> 52개 정량 검증 중 45개 통과 · 참고문헌 73/73 PMID 확인 · Shiny 9탭 정상 동작.
> 상세: [endo_validation_report.md](endo_validation_report.md)

## Overview / 개요

Endometriosis is a chronic, estrogen-dependent inflammatory disease affecting about 10% of
reproductive-age women. Endometrial-like tissue grows outside the uterus (peritoneum, ovaries,
rectovaginal septum) and causes dysmenorrhoea, non-menstrual pelvic pain (NMPP), dyspareunia and
infertility.

자궁내막증은 가임기 여성의 약 10%에서 발생하는 에스트로겐 의존성 만성 염증성 질환입니다.
자궁내막 유사 조직이 자궁 밖(복막·난소·직장질 중격)에서 자라며 월경통, 비월경성 골반통(NMPP),
성교통, 불임을 일으킵니다.

이 모델은 **어떤 약을 쓰면 어떤 통증이 얼마나 줄고, 그 대가로 뼈가 얼마나 빠지는가**를
하나의 기전으로 설명하는 것을 목표로 합니다. 핵심 아이디어는 세 가지입니다.

1. **월경통은 대부분 "월경"에서 온다.** GnRH 억제제가 월경통을 크게(엘라골릭스 200 mg BID
   75.8%) 줄이고 NMPP는 덜(54.5%) 줄이는 이유는, 월경이 멈추면 자궁·병소의 월경성 프로스타글란딘
   통증이 바로 사라지지만 NMPP는 병소 신경섬유와 **중추 감작**(반감기 ~5개월)에 묶여 있기 때문입니다.
2. **병소는 자기 에스트로겐을 만든다.** PGE2 → 아로마타제 → 국소 E2 → COX-2 → PGE2 양성 되먹임과
   HSD17B2 결핍(프로게스테론 저항성) 때문에, 혈중 E2가 떨어져도 병소 E2는 덜 떨어집니다.
3. **에스트로겐 역치.** 뼈 흡수는 E2-당량 ~15 pg/mL에서 반최대가 되도록 보정되어, 부분 억제
   (엘라골릭스 150 mg, 렐루골릭스 병용요법의 add-back)는 통증을 줄이면서 뼈를 지킵니다.

---

## Model structure / 모델 구조 (`endo_mrgsolve_model.R`, 37 ODEs, 시간 단위 h)

| 블록 | 상태변수 | 비고 |
|---|---|---|
| PK (19) | elagolix(2-구획+흡수), leuprolide 1개월 depot(초기 burst + microsphere + 중심), relugolix, dienogest, norethindrone(0.3% → EE 전환), ethinylestradiol, 경구 E2 add-back, letrozole, naproxen | 라벨·PK 논문으로 보정 |
| HPO (6) | 뇌하수체 GnRH-R 가용도(작용제 탈감작), LH, FSH, 난포 코호트, 혈청 E2, 배란 주기 분율 | 주기 평균 모델; 기저 정상상태를 해석적으로 계산 |
| 자궁 (1) | 정위 자궁내막 지수 → 월경 출혈 강도 | 프로게스틴 위축 |
| 병소·복막 (8) | 병소량, 병소 아로마타제, 병소 E2, PGE2, 활성 대식세포, IL-6, 혈관밀도, 신경섬유밀도 | 모든 식이 `k·(drive − X)` 형태로 기저 고정점 보장 |
| 통증 (1) | 중추 감작 | 월경통·NMPP NRS는 대수식 |
| 뼈 (2) | 골형성(흡수와 결합), 요추 BMD | 형성이 흡수를 지연 추종 → 중단 후 부분 회복 |

치료 시나리오 12개: 자연경과, 위약, elagolix 150 mg QD, elagolix 200 mg BID, leuprolide depot
3.75 mg q4w, leuprolide + NETA 5 mg add-back, dienogest 2 mg, relugolix CT(40 mg + E2 1 mg +
NETA 0.5 mg), letrozole + NETA 2.5 mg, letrozole 단독(폐경 전 FSH 반동 시연), 주기적 OCP
(EE 35 µg + NET 1 mg), naproxen 500 mg BID.

가상환자 집단(`endo_vpop`)과 가상 임상시험(`endo_vtrial`)으로 반응자 비율을 계산합니다.
반응자 기준(감소율 역치)은 EM-I 위약군(19.6%/36.5%)에 맞춘 **유일한** 임계값이며, 통증 구조
가중치 2개는 EM-I 200 mg BID군에 맞췄습니다. 나머지 반응자 비율은 모두 예측값입니다.

## Validation summary / 검증 요약 (`Rscript endo_validation_checks.R`)

| 영역 | 결과 |
|---|---|
| 구조 | 무처치 5년 표류 3×10⁻¹¹, 음수 상태 없음, elagolix 질량수지 0.9997 |
| PK (10) | 10/10 — elagolix 150 mg Cmax 533 vs 574 ng/mL, AUC 1244 vs 1292; leuprolide burst 4.8, plateau 0.31 ng/mL; dienogest Cmax 46 vs 57 |
| HPO (13) | 12/13 — leuprolide flare 1.5×, E2 8.9 pg/mL; elagolix 150/200 E2 46/11; relugolix CT E2 36.9 (36.8–39.1); 미달: elagolix 200 BID 배란 5% vs 32% |
| 뼈 (9) | 8/9 — leuprolide 24주 −3.5% (−4.04), 52주 −5.8% (−6.3), +NETA −0.4%(보존); dienogest −0.19 (+0.25); relugolix CT −0.46 (−0.70); 미달: elagolix 200 BID −3.9 vs −2.6 |
| 통증 (12) | 8/12 (3개는 적합값) — 예측 적중: elagolix 150 NMPP 51.5 vs 50.4%, relugolix CT 월경통 77.8 vs 75%, naproxen 50.5% (45–53%); 미달: elagolix 150 월경통 59 vs 46%, 강한 억제 시 NMPP 과대예측, dienogest/위약 비 3.1 vs 1.8 |
| 경과 (5) | 4/5 — 미달: leuprolide 중단 24주 후 월경통 회복 55%(기준 ≥70%) |

## Files / 파일

| 파일 | 설명 |
|---|---|
| `endo_mrgsolve_model.R` | 37-ODE mrgsolve 모델 + 시나리오/가상환자 함수 (`Rscript`로 단독 실행 시 시나리오 표 출력) |
| `endo_shiny_app.R` | Shiny 대시보드 9탭 (환자 프로파일 · PK · HPO/E2 · 임상 엔드포인트 · 시나리오 비교 · 바이오마커 · 골 안전성 · 가상 임상시험 · 정보) |
| `endo_validation_checks.R` / `endo_validation_results.txt` | 52개 검증 항목과 결과 |
| `endo_shiny_test.js` | 앱 실행 후 headless Chromium으로 전 탭 확인 |
| `endo_validation_report.md` | 검증 보고서 |
| `endo_qsp_model.dot/.svg/.png` | 기계론적 지도 (190 노드, 281 엣지, 12 클러스터; 억제는 T자 화살표) |
| `endo_references.md` | 참고문헌 73개 (11개 섹션, 전부 PubMed 확인) |

실행: `shiny::runApp("endometriosis/endo_shiny_app.R")`

## Limitations / 한계

- 월경 주기는 주기 평균으로 다루며 일별 호르몬 파동은 표현하지 않습니다.
- 자연경과는 진단 시점 병소량을 고정점으로 둡니다. 실제로는 6개월 동안 45% 진행·33% 정체·22% 호전
  (Abbott 2004)으로 이질적이며, 가상환자 집단에 병소 진행 이질성은 아직 없습니다.
- 통증 반응자 비율은 강한 억제(leuprolide·dienogest·relugolix CT) 시 NMPP를 과대예측합니다.
- 불임·자궁내막종·심부 자궁내막증, 수술 후 재발은 모델링하지 않았습니다.
