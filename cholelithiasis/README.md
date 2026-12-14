# 담석증 (Cholelithiasis, CHOL) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 소화기·간담도
> **v2 (2026-12-14 검증·재작성)** — v1은 R에서 한 번도 컴파일되지 않았습니다. 상세: [chol_validation_report.md](chol_validation_report.md)

[![CHOL QSP Model](chol_qsp_model.png)](chol_qsp_model.svg)

## 개요 (Overview)

담석증은 서구 성인의 약 10~15%에서 발견되며, 대부분은 콜레스테롤 담석입니다. 발생에는 세 가지 결함이 겹칩니다. 간이 담즙으로 콜레스테롤을 과다 분비해 담즙이 과포화되고(CSI > 1), 담낭 운동이 떨어져 담즙이 정체되며, 뮤신이 결정의 핵형성과 응집을 촉진합니다. 우르소데옥시콜산(UDCA)은 담즙의 콜레스테롤 포화를 낮춰 방사선 투과성 소형 결석을 녹이고, 급속 체중감량 중 새 결석의 형성을 막습니다. 스타틴과 에제티미브는 LDL-C를 크게 낮추지만, 담즙 포화도에 미치는 효과는 그보다 작습니다.

Cholesterol gallstones form when three defects coincide: biliary cholesterol hypersecretion (supersaturated bile, CSI > 1), gallbladder stasis, and mucin-promoted crystal nucleation and aggregation. UDCA desaturates bile, which dissolves small radiolucent stones and prevents new stones during rapid weight loss. Statins and ezetimibe lower LDL-C strongly, but their effect on biliary saturation is modest.

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [chol_qsp_model.dot](chol_qsp_model.dot) / [.svg](chol_qsp_model.svg) / [.png](chol_qsp_model.png) | 기계론적 지도 (185 노드, 10 클러스터, 225 엣지; 150 dpi PNG) |
| [chol_mrgsolve_model.R](chol_mrgsolve_model.R) | mrgsolve ODE 모델 v2 (24 구획, 일 단위) + 가상환자군 + 8개 치료 시나리오 + VLCD 예방 시나리오 |
| [chol_calibrate.R](chol_calibrate.R) → [chol_calibration_output.txt](chol_calibration_output.txt) | 보정 파라미터 8개 적합 (각각 하나의 출처에 연결) |
| [chol_validate.R](chol_validate.R) → [chol_validation_output.txt](chol_validation_output.txt), [chol_validation_anchors.csv](chol_validation_anchors.csv) | 수치 검증 + 임상 앵커 비교 (~3분) |
| [chol_shiny_app.R](chol_shiny_app.R) | Shiny 대시보드 (8개 탭) |
| [chol_shiny_test.R](chol_shiny_test.R) → [chol_shiny_test_output.txt](chol_shiny_test_output.txt) | `shiny::testServer` 전체 출력 렌더링 테스트 |
| [chol_references.md](chol_references.md) | 참고문헌 63편 (PubMed 전수 확인) |
| [chol_validation_report.md](chol_validation_report.md) | 검증 보고서 |

## mrgsolve 모델 v2 (ODE Model)

All time in days. Each untreated patient starts at an exact steady state of the host subsystem, because hepatic cholesterol synthesis is solved per patient in `$MAIN` (10-year drift ~1e-15).

| 블록 | 구획 (24) | 내용 |
|------|-----------|------|
| UDCA PK | `UGUT`, `UPL`, `UPOOL` | 용해도 제한 흡수 (Michaelis-Menten) · 간 추출 0.6 · 장간순환 6회/일, 회당 재흡수 97% · 담즙산 중 UDCA 분율 |
| Simvastatin | `SGUT`, `SPL`, `SCE` | 활성 산 PK + 효과 구획 → HMGCR 억제 |
| Ezetimibe | `EGUT`, `EPL` | 총 에제티미브 (t½ 22 h) → NPC1L1 흡수 억제 |
| 담즙산·콜레스테롤 | `BAE`, `CHH`, `LDLR`, `LDL` | FXR 되먹임 · SREBP2 되먹임 (합성, LDLR) · LXR-ABCG5/8 담즙 분비 · LDL-C |
| 담즙·담낭 | `CSIG`, `GBW` | 간 담즙 CSI (PL 분율에 따른 용해도 곡선) → 담낭 담즙 CSI (회전율 = 식사 × EF) · 담낭벽 콜레스테롤 부하 → EF 저하 |
| 결정·결석 | `MUC`, `CRY`, `STN`, `CAL`, `CUMF` | 뮤신 · 핵형성 ∝ 뮤신 × SS² · 결정 성장/용해/배출/응집 · 결석 표면 성장/용해 (UDCA 액정 경로) · 미세결석 배출 · 석회화 테두리 · 신생 결석 위험 (응집 유량에 비례하는 위험률) |
| 염증·증상 | `INF`, `IL6`, `CRP`, `CUMP`, `BWT` | 담낭벽 염증 → IL-6 → CRP · 담도 통증 누적 위험 · 체중 (VLCD) |

**Scenarios:** (1) no treatment, (2–4) UDCA 5 / 10 / 15 mg/kg/d, (5) UDCA + simvastatin 40 mg, (6) UDCA + ezetimibe 10 mg, (7) simvastatin alone, (8) ezetimibe alone, plus a 16-week VLCD with UDCA 0–1200 mg/d (`chol_run_vlcd`).

## 주요 결과 (Key results, `chol_validation_output.txt`)

8 parameters were fitted, each to one named anchor. Of 31 held-out test anchors, **19 were hit** (within 1.5× or inside the published 95% CI).

| Anchor (test, not fitted) | Observed | Model |
|---|---|---|
| Biliary UDCA at 8–10 mg/kg (Hofmann 1994) | 30–60 % | 45 % |
| May 1993 meta-analysis, low-dose UDCA complete dissolution | 20.6 % | 20.7 % |
| Petroni 2001 mean volume reduction at 6 / 12 mo | 47 / 59 % | 50 / 62 % |
| Erlinger 1984, >50 % or complete dissolution at 8.4 mg/kg | 55.2 % | 59.3 % |
| Shiffman 1995 VLCD new stones, UDCA 300 / 600 / 1200 mg | 8 / 3 / 2 % | 6.0 / 3.1 / 1.7 % (all in CI) |
| Sugerman 1995 gastric bypass, placebo / UDCA 600 mg | 32 / 2 % | 34 / 2.5 % |
| Tomida 1999 biliary pain at 10 y, untreated / UDCA 600 mg | 12 / 6 % | 11.6 / 4.7 % |
| Sudhop 2002 ezetimibe LDL-C | −20.4 % | −22 % |
| Miettinen 1998 UDCA 23–25 mg/kg: absorption / LDL-C | −35 / −9 % | −34 / −13 % |

**Recorded misses:**
- **Long-term recurrence is too low** (39 % vs 61 % at 11 y), and recurrence is too concentrated in patients with low ejection fraction (Pauletzki 1996: 53 / 13 %; model 35 / 1 %).
- **24-month complete dissolution is over-predicted** (52 % vs 28 % ITT in Petroni 2001; dropouts are not modelled).
- **Erlinger's non-monotone 16.2 mg/kg arm** (14.6 %) is not reproduced; the model's dose response is monotone (42 %).
- **Statins protect too much** against new stones (RR 0.45 vs Bodmer AOR 0.64).
- **Ezetimibe raises synthesis less than observed** (+35 % vs +89 %; the model represents hepatic synthesis only).
- **Simvastatin 20 mg lowers biliary cholesterol less than in Smith 2000** (−14 % vs −41 %). Miettinen 1998 found no significant change, so the two studies disagree.

## 실행 방법 (Usage)

```r
source("chol_mrgsolve_model.R")             # defines chol_model(), chol_vpop(), chol_sim(), scenarios
pop <- chol_vpop(200, type = "dissolution")
out <- chol_sim(pop, udca_mgkg = 10, days = 365)
chol_dissolved(out, 365)                     # complete-dissolution fraction at 12 months
chol_run_scenarios(n = 150)                  # 8 treatment scenarios
chol_run_vlcd(600)                           # new stones on a 16-wk VLCD with UDCA 600 mg/d
shiny::runApp("chol_shiny_app.R")           # dashboard (8 tabs)
```
```bash
Rscript chol_validate.R > chol_validation_output.txt
dot -Tsvg chol_qsp_model.dot -o chol_qsp_model.svg && dot -Tpng -Gdpi=150 chol_qsp_model.dot -o chol_qsp_model.png
```

## Shiny 대시보드 (Dashboard)

The dashboard has 8 tabs:
1. Patient profile: lithogenicity, EF, stone size and calcification, with baseline fluxes
2. PK: UDCA, simvastatin acid and ezetimibe over 72 h; biliary UDCA fraction
3. Bile and gallbladder: CSI, EF, crystals, mucin
4. Clinical endpoints: stone diameter vs the 2 mm detection limit, biliary pain, new-stone risk
5. Scenario comparison: population dissolution at 6, 12 and 24 months
6. Prevention and recurrence: VLCD × UDCA dose against Shiffman 1995
7. Biomarkers: LDL-C, absorption, synthesis, biliary cholesterol, IL-6, CRP
8. Validation: the anchor table

## 참고문헌 (References)

[chol_references.md](chol_references.md) holds 63 PubMed-verified references in 7 sections; calibration and test-anchor sources are marked.

---
*교육·연구 목적의 반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다. / For education and research only; not for clinical decisions.*
