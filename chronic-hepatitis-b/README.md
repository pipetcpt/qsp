# 만성 B형 간염 (Chronic Hepatitis B, CHB) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 소화기·간담도
> **v2 — 2026-12-14 재검증·재구축** (Claude Code, `claude-opus-5-5`). 상세: [chb_validation_report.md](chb_validation_report.md)

[![CHB QSP Model](chb_qsp_model.png)](chb_qsp_model.svg)

## 개요 (Overview)

만성 B형 간염은 전 세계 약 2억 5천만~3억 명이 감염된 질환으로, 간경변과 간세포암(HCC)의 주요 원인입니다. HBV는 간세포 핵 안에 cccDNA를 형성하고, 숙주 유전체에 통합(integration)되어 HBsAg를 계속 만듭니다. 뉴클레오(티)드 유사체(NUC: 엔테카비르·테노포비르)는 역전사를 막아 혈중 HBV DNA를 5~7 log 낮추지만, cccDNA는 1년에 약 1 log, HBsAg는 약 0.2 log만 줄어듭니다 (Wong 2013). 그래서 기능적 완치(HBsAg 소실)는 드뭅니다. 이 모델은 이 세 가지 반응 속도의 차이를 하나의 ODE 시스템(단위: 일)으로 재현하고, 페그인터페론과 HBV RNA 녹다운(bepirovirsen)을 추가할 때 무엇이 바뀌는지 보여 줍니다.

Chronic HBV infection persists because cccDNA and integrated HBV DNA outlast reverse-transcriptase blockade. The model reproduces the three very different response speeds on NUC therapy: serum HBV DNA falls 5–7 log, cccDNA ~1 log/y and HBsAg ~0.2 log/y. It then links viral control to ALT, fibrosis and HCC risk.

## 모델 구조 (26 ODE states, time in days)

| Block | States | Mechanism |
|---|---|---|
| NUC PK | `ETVGUT ETVC ETVP ETVE` · `TDFGUT TFVC TFVP TFVE` | Two-compartment oral PK fitted to label exposure (ETV SS Cmax 4.2 / Cmin 0.3 ng/mL; TFV Cmax 300 / Cmin 64 ng/mL), each with an effect site for the intracellular triphosphate/diphosphate. NUC effect is a log-suppression Emax: log10 block of new rcDNA synthesis = LSMAX·f(Ce). |
| Peg-IFN PK/PD | `IFNSC IFNC` | SC absorption-limited PK (single-dose Cmax 14 ng/mL at 3.5 d; SS 25/16). Inhibits cccDNA transcription (Emax 0.9) and boosts immune killing ×(1+GIFN·f). |
| ASO (bepirovirsen) | `ASOSC ASOL` | Kinetic-PD liver depot (t½ 24 d) that knocks down all HBV RNAs (Emax 2 log): pgRNA, HBsAg mRNA (cccDNA and integrant) and HBeAg mRNA. |
| Hepatocytes | `T I` | Target-cell model with regeneration (T+I ≤ 1). Infected cells are lost by turnover and immune killing. |
| Replication | `CC R1 R2 V` | cccDNA per infected cell is replenished by recycling of rcDNA. Two replicative pools (t½ 1 d and 18 d) feed virion output (virion t½ 4 h). This gives the multiphasic HBV DNA decline without an equal fall in cccDNA. |
| Antigens | `S E Z` | HBsAg = cccDNA-derived (FC 0.23 in HBeAg+, 0.10 in HBeAg−) + integrant-derived (Z cells). HBeAg comes only from cccDNA. Serum HBV RNA (pgRNA) is an output. |
| Immunity | `X` | CD8 exhaustion is driven by HBV DNA and HBsAg and recovers when antigen falls (Boni 2001). It sets both cytolytic killing and non-cytolytic cccDNA purging. |
| Liver injury | `ALT HSC FIB HCCH` | ALT = killing flux + replication-linked bystander inflammation. HSC activation drives Metavir fibrosis, which regresses when inflammation stops. HCC hazard follows the REVEAL HBV DNA gradient × exp(BF·fibrosis). |

**Untreated steady state.** Every derived rate is solved from each virtual patient's own baseline, so an untreated patient is exactly stationary (10-y drift ~10⁻⁷). Only fibrosis and the cumulative HCC hazard evolve.

**Population.** `chb_pop()` draws trial-like cohorts (HBeAg+/− from the ETV and TDF phase 3 trials, and a cirrhosis cohort). Baseline HBV DNA, HBsAg, HBeAg and fibrosis vary, as do immune killing (log-SD 1.5), NUC suppression capacity (SD 0.7 log) and fibrosis regression.

## 보정과 검증 (Calibration and validation)

Fitted parameters (each to one target; `chb_calibrate.R`, `chb_calibrate_liver.R`): LSMU (ETV 67 % <300 copies), KAPMED (cccDNA −1 log/y), FC (HBsAg −0.2 log/y), HBeAg-loss threshold THE (ETV 21 %), GIFN (Peg-IFN 32 %), KFP (REVEAL cirrhosis), KFR (long-term ETV fibrosis regression), BF (Liaw 2004 placebo HCC). Every other trial number is a held-out test in `chb_validate.R`. **Result: 28/42 anchors hit (numerics 3/3, PK 6/6, calibration 9/10, held-out tests 10/23).** NUC virology, HBsAg-loss rates and untreated HCC incidence are reproduced. The recorded misses are Peg-IFN off-treatment virological control, ALT normalisation (over-predicted), the TDF HBeAg+ response, long-term HBsAg decline (too slow) and the HCC benefit of NUCs (over-predicted). See [chb_validation_report.md](chb_validation_report.md) and [chb_validation_anchors.csv](chb_validation_anchors.csv).

## 시나리오 (8)

무치료 · 엔테카비르 0.5 mg · TDF 300 mg · 페그인터페론 48주 · ETV + 페그인터페론 · ETV + bepirovirsen 24주 · 엔테카비르 0.1 mg (용량-반응) · ETV 48주 후 중단 (재발)

## 파일 (Files)

| 파일 | 설명 |
|---|---|
| [chb_mrgsolve_model.R](chb_mrgsolve_model.R) | mrgsolve model (sourceable): `chb_mod`, `chb_pop()`, `chb_regimen()`, `chb_run()`, `chb_endpoints()`, `chb_scenarios()` |
| [chb_calibrate.R](chb_calibrate.R) · [chb_calibrate_liver.R](chb_calibrate_liver.R) | Calibration (output: [chb_calibration_output.txt](chb_calibration_output.txt)) |
| [chb_validate.R](chb_validate.R) | Numerics, PK and trial anchors → [chb_validation_output.txt](chb_validation_output.txt), [chb_validation_anchors.csv](chb_validation_anchors.csv) |
| [chb_shiny_app.R](chb_shiny_app.R) · [chb_shiny_test.R](chb_shiny_test.R) | 8-tab Shiny dashboard and its `testServer` check |
| [chb_qsp_model.dot](chb_qsp_model.dot) / .svg / .png | Mechanistic map (154 nodes, 10 clusters, tee = inhibition) |
| [chb_references.md](chb_references.md) | 46 references, all PMIDs verified, with each one's role (calibration / test / PK / background) |

## 실행 방법 (Usage)

```r
setwd("chronic-hepatitis-b")
source("chb_mrgsolve_model.R")
pop <- chb_pop(200, "eplus")
out <- chb_run(pop, chb_regimen("ETV"), end = 336)
chb_endpoints(out, 336)
shiny::runApp("chb_shiny_app.R")
```

---
*본 모델은 교육·연구 목적의 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
