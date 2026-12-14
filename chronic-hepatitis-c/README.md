# 만성 C형 간염 (Chronic Hepatitis C, CHC) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 감염성/간담도
> **v2 — 2026-12-14 재검증·재구축** (Claude Code, `claude-opus-5-5`). 상세: [HCV_validation_report.md](HCV_validation_report.md)

[![HCV QSP Model](HCV_qsp_model.png)](HCV_qsp_model.svg)

## 개요 (Overview)

C형 간염 바이러스(HCV)는 전 세계 약 5,800만 명이 만성 감염 상태에 있는 RNA 바이러스입니다. 치료하지 않으면 수십 년에 걸쳐 간섬유화 → 간경변 → 간세포암(HCC)·간부전으로 진행합니다. 직접작용 항바이러스제(DAA)는 8–12주 투약으로 95–99 %의 지속바이러스반응(SVR12)을 냅니다. 이 모델은 Neumann/Dahari 바이러스 동역학에 DAA·페그인터페론·리바비린 PK/PD를 결합했습니다. "간 전체에서 감염세포가 1개 미만으로 떨어지면 완치"라는 기준으로 SVR을 계산하고, 바이러스 제거가 ALT, 섬유화, HCC·간부전 위험에 어떻게 이어지는지 보여 줍니다.

The model links DAA, peginterferon and ribavirin exposure to a two-phase viral decline. It then derives cure (fewer than one infected hepatocyte left at the end of therapy) and long-term liver outcomes.

## 모델 구조 (24 ODE states, time in days)

| Block | States | Mechanism |
|---|---|---|
| DAA PK | `SOFD SOFC SOFE` · `LDVD LDVC` · `VELD VELC` · `GLED GLEC` · `PIBD PIBC` | One-compartment oral PK fitted to label AUC24 and t½ in HCV patients. SOF → GS-331007 → SOF-TP effect site. |
| RBV / Peg-IFN PK | `RBVD RBVC` · `IFNSC IFNC` | RBV t½ 12.4 d (Css ~2.5 µg/mL). Peg-IFN-α2a 180 µg QW (Cmax1 14 ng/mL). |
| PD | — | Additive log10 replication block L = Σ Lmax·C/(C+EC50). Release block ε = 1−10^−min(L,3) (first phase). Non-cytolytic cure ρ·L⁴/(L⁴+3⁴) (second phase). Genotype 3 weakens SOF; NS5A RAS weakens NS5A inhibitors 100×. |
| Virus | `T I V` | Susceptible hepatocytes (T0 = Tmax/R0, R0 = 6), infected hepatocytes (absolute count), serum RNA (c = 6.2/d, δ = 0.14/d; Neumann 1998). New infections × I²/(I²+1), so there is no regrowth from fewer than one cell. |
| Liver | `ALT A F CHCC CDEC HB` | ALT and HSC activation track the infected-cell burden. Metavir fibrosis progresses at 0.133/y and regresses after SVR. HCC and decompensation hazards depend on stage and inflammation. Hb falls with RBV haemolysis. |

**Untreated steady state:** β, the susceptible supply and production are solved per patient, so untreated drift is 4×10⁻¹⁶. Only fibrosis and the cumulative hazards evolve.

## 보정과 검증 (Calibration and validation)

Eleven parameters are fitted, each to one target: the cure rate (ION-3), SOF potency (FISSION GT2), the GT3 SOF penalty (FISSION GT3), the decompensated-cirrhosis cure penalty (ASTRAL-4), Peg-IFN potency for GT1 (Fried 2002) and GT2/3 (FISSION), fibrosis variability (Thein 2008), regression (D'Ambrosio 2012), and the HCC and liver-failure hazards (van der Meer 2012).

**33/43 anchors hit (numerics 2/2, PK 8/9, calibration 11/11, held-out 12/21).** Reproduced: ION-1 99 %, ASTRAL-1 99 %, ASTRAL-3 SOF/VEL 95 %, EXPEDITION-1 99 %, the ION-3 8-wk relapse split by baseline RNA, and the SVR reduction in 10-y HCC and liver failure.

Recorded misses: treatment duration is too powerful (24-wk arms and 48-wk Peg-IFN over-predicted, because there is no treatment-emergent resistance or true non-response), GLE/PIB 8 wk is under-predicted (90–91 vs 95–99 %), RBV adds too little in decompensated cirrhosis, and Peg-IFN in GT3 is over-predicted. See [HCV_validation_anchors.csv](HCV_validation_anchors.csv).

## 시나리오 (9)

무치료 · SOF/LDV 12주 · SOF/LDV 8주 · SOF/VEL 12주 · GLE/PIB 8주 · SOF/VEL+RBV 12주 (비대상성) · SOF+RBV 24주 (GT3, 과거) · 페그인터페론/RBV 48주 (GT1, 과거) · 페그인터페론/RBV 24주 (GT2/3, 과거)

## 파일 (Files)

| 파일 | 설명 |
|------|------|
| [HCV_mrgsolve_model.R](HCV_mrgsolve_model.R) | mrgsolve ODE model v2 (24 states), regimens, virtual population, SVR function |
| [HCV_validate.R](HCV_validate.R) | Calibration and validation → [output](HCV_validation_output.txt), [anchors](HCV_validation_anchors.csv) |
| [HCV_shiny_app.R](HCV_shiny_app.R) | 8-tab Shiny dashboard: profile · PK · viral kinetics · clinical endpoints · population comparison · biomarkers · fibrosis/outcomes · anchors |
| [HCV_shiny_test.R](HCV_shiny_test.R) | `testServer` check of every output (78/78) |
| [HCV_qsp_model.dot](HCV_qsp_model.dot) / [.svg](HCV_qsp_model.svg) / [.png](HCV_qsp_model.png) | Mechanistic map: 151 nodes, 13 clusters, tee = inhibition, cluster ⑬ = ODE states |
| [HCV_references.md](HCV_references.md) | 76 references, all PMIDs verified |
| [HCV_validation_report.md](HCV_validation_report.md) | Validation report (v1 findings, v2 design, results) |

## 실행 방법 (Usage)

```r
source("HCV_mrgsolve_model.R")
p <- hcv_pop(200, gt = 1, cirr = 0.2)
mean(hcv_svr(p, c("SOF", "VEL"), 12)$SVR)        # SVR12
shiny::runApp("HCV_shiny_app.R")
```
```bash
Rscript HCV_validate.R            # uses fitted $PARAM values; --fit=ALL to re-fit
dot -Tsvg HCV_qsp_model.dot -o HCV_qsp_model.svg
dot -Tpng -Gdpi=150 HCV_qsp_model.dot -o HCV_qsp_model.png
```

---
*본 모델은 교육·연구 목적이며 임상 의사결정에 직접 사용할 수 없습니다.*
