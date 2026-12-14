# 만성 위염 (Chronic Gastritis, CGAST) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 소화기·간담도
> **v2 — 2026-12-14 재검증·재구축** (Claude Code, `claude-opus-5-5`). 상세: [cgast_validation_report.md](cgast_validation_report.md)

[![CGAST QSP Model](cgast_qsp_model.png)](cgast_qsp_model.svg)

## 개요 (Overview)

*H. pylori* 감염은 평생 지속되는 활동성(호중구) + 만성(단핵구) 위염을 일으키고, 수십 년에 걸쳐 위축 → 장상피화생(IM) → 위암으로 진행합니다 (Correa 연쇄). 이 모델은 (1) 제균요법의 PK/PD — PPI/보노프라잔의 위산 억제, CYP2C19 유전형, 클래리트로마이신·메트로니다졸 내성 — 와 (2) 감염의 자연경과와 제균 후 회복 — 펩시노겐·가스트린, 위축의 부분 회복, IM의 비가역성, 위암 위험 — 을 하나의 ODE 시스템(단위: 일)으로 연결합니다.

H. pylori infection causes lifelong active (neutrophilic) and chronic (mononuclear) gastritis that progresses over decades through atrophy and intestinal metaplasia to cancer. The model links eradication PK/PD (acid suppression, CYP2C19, antibiotic resistance) to the natural history and to what eradication can and cannot reverse.

## 모델 구조 (24 ODE states, time in days)

| Block | States | Mechanism |
|---|---|---|
| Acid blockers | `PPIG PPIC PUMP` · `VPZG VPZC VPZE` | PPI (omeprazole-equivalent dose; CYP2C19 CL ×1 / 0.40 / 0.12) irreversibly inactivates H⁺/K⁺-ATPase, which is resynthesised with t½ ~42 h. Vonoprazan blocks the pump reversibly through a slow effect site. Secretion S = normal glands × active pumps × (1 − vonoprazan inhibition) × (1 − IL-1β-type inhibition). pH > 4 holding time = 1/(1 + (S/S50)^nH). |
| Antibiotics | `AMXG/C CLRG/C MTZG/C TETG/C BIS` | Oral one-compartment PK. Amoxicillin kills in a time-dependent way (Hill 3), so it is more effective tid than bid. Amoxicillin and clarithromycin act only on replicating bacteria, so their effect scales with pH > 4 holding time (FMIN 0.03 at full acidity). Resistance shifts EC50 (CLR ×100, MTZ ×8). Bismuth acts topically. |
| H. pylori | `LH` | ln(load / 1e8 CFU). Logistic growth with an Allee term: below 1 CFU, host clearance wins and the bacteria go extinct (cure is an absorbing state). Atrophic mucosa is half as habitable as normal mucosa, and IM is uninhabitable. |
| Inflammation | `ACT CHR` | Neutrophilic activity t½ 7 d, mononuclear infiltrate t½ 90 d (Ohkusa: activity resolves in 1–3 mo, chronic changes in 12–15 mo). |
| Serum markers | `GAS PG1 PG2` | Gastrin rises with chronic inflammation and with low acid (feedback), so PPIs and vonoprazan raise it. PG I comes from normal corpus glands; PG II from all glands. Both rise with inflammation. Calibrated to Ohkusa 2004 Hp−/Hp+ means. |
| Correa cascade | `ATR IM` | Inflammation-driven atrophy. Atrophic glands regenerate (t½ 6 mo) once inflammation abates. IM is fed by atrophic glands with an inflammation-independent component (point of no return) and does not regress (Rokkas 2007). |
| Cancer | `CUMH` | Hazard = HC·e^{0.04(age−50)}·(0.661·inflammation·normal glands + atrophy + 3·IM) × individual risk. |

**Population layer (R).** Cure probability is computed semi-analytically: within each CYP2C19 × CLR-R × MTZ-R stratum, cure is monotone in an individual kill multiplier (log-SD 0.48), so the critical multiplier is found by bisection (`cgast_cure_table`, `cgast_cure_prob`). For long-term outcomes, virtual cohorts infected at age 5 with log-normal atrophy propensity (SD 0.9) are run through `cgast_longterm()`, with eradication applied at any age.

## 보정과 검증 (Calibration and validation)

17 calibration targets, 35 held-out tests: **23/35 HIT** (`cgast_validation_output.txt`, `cgast_validation_anchors.csv`).

- **Fitted:** pH > 4 holding time (Kagami 2016); cure by CYP2C19 (Furuta 2001); PHALCON-HP non-resistant and CLR-resistant arms (Chey 2022); bismuth-containing regimens (Zhang 2015, Malfertheiner 2011); serum markers (Ohkusa 2004); atrophy incidence (Kuipers 1995); cancer incidence (Uemura 2001) and the atrophy gradient (Ohata 2004).
- **Hit (examples):**
  - Chey 2022 vonoprazan arms in CLR-resistant infection and in all patients.
  - Malfertheiner 2011 7-day triple therapy (55 vs 54 %).
  - Zhang 2015 MTZ arm.
  - Fischbach MTZ-resistance penalty.
  - Ohkusa PG and gastrin normalisation.
  - Cancer prevention: Ford 2014 RR 0.56 (0.66, CI 0.46–0.95); Li 2019 22-y OR 0.58 (0.48, CI 0.32–0.71); Choi 2020 HR 0.65 (0.45, CI 0.21–0.94); Choi 2018 HR 0.88 (0.50, CI 0.26–0.94).
  - Atrophy improves but IM does not.
- **Missed (recorded):**
  - 7-day regimens in Japan are under-predicted (Murakami 2016: 63 vs 93 %), and the model is too sensitive to duration (Yuan persistence RR 0.31 vs 0.65).
  - Lansoprazole triple in CLR-resistant infection: 62 vs 32 %.
  - Early PG-ratio and gastrin changes are too slow (Osumi, Park).
  - Kuipers 28 % atrophy development is not attainable (max 21 %), and spontaneous regression is too common.
  - The severe-atrophy hazard ratio is too low (Ohata D).
  - Absolute cancer incidence in Korean relatives is too high.
  - Vonoprazan 40 mg in UK subjects: 99.5 vs 93 %.

The cancer hazard is scaled to a Japanese symptomatic cohort (Uemura), so absolute risks apply to high-incidence East Asian populations. Use the cancer-risk multiplier (`HRISK`) for others.

## 파일 (Files)

| File | Description |
|---|---|
| [cgast_mrgsolve_model.R](cgast_mrgsolve_model.R) | v2 mrgsolve model, regimens, virtual-population and long-term helpers; `Rscript` prints the scenario summary |
| [cgast_calibrate.R](cgast_calibrate.R) · [output](cgast_calibration_output.txt) | Re-derives every fitted parameter (3 stages) |
| [cgast_validate.R](cgast_validate.R) · [output](cgast_validation_output.txt) · [anchors](cgast_validation_anchors.csv) | Numerics, PK, acid, eradication, biomarkers, natural history, prevention trials |
| [cgast_shiny_app.R](cgast_shiny_app.R) · [test](cgast_shiny_test.R) · [output](cgast_shiny_test_output.txt) | 8-tab dashboard (sources the model) and `testServer` check (114/114 outputs) |
| [cgast_qsp_model.dot](cgast_qsp_model.dot) / [.svg](cgast_qsp_model.svg) / [.png](cgast_qsp_model.png) | Mechanistic map: 168 nodes, 10 clusters, 220 edges (23 inhibitory) |
| [cgast_references.md](cgast_references.md) | 71 references, all PMIDs verified |
| [cgast_validation_report.md](cgast_validation_report.md) | Validation report |

## 시나리오 (Scenarios; `Rscript cgast_mrgsolve_model.R`, Western population, CLR-R 20 %, MTZ-R 30 %, per protocol)

| Regimen | Cure (CLR-S / CLR-R) |
|---|---|
| PPI triple 14 d (LPZ 30 + AMX 1 g + CLR 500 bid) | 94.5 % (98.2 / 78.7) |
| PPI triple 7 d (OME 20 + AMX + CLR) | 64.8 % (74.2 / 24.0) |
| Bismuth quadruple 10 d (OME + Bi/MTZ/TET qid) | 93.8 % |
| Bismuth + LPZ + AMX + MTZ 14 d | 99.2 % |
| Vonoprazan triple 14 d | 96.5 % (99.1 / 85.3) |
| Vonoprazan dual 14 d (AMX tid) | 97.2 % |
| PPI monotherapy 8 wk | 0 % (gastrin ↑, no eradication) |

Untreated natural history from infection at age 5:

| Age | Atrophy ≥ 20 % | PG-test positive | Cumulative gastric cancer |
|---|---|---|---|
| 30 | 41 % | 17 % | 1.4 % |
| 50 | 64 % | 33 % | 4.9 % |
| 70 | 74 % | 43 % | 13.4 % |

The Shiny "Age at eradication" tab shows the age-dependent preventive effect: in an East Asian-scaled cohort, relative risk to age 85 is 0.14 when eradicated at 20 and 0.58 at 70.

An independent second build ([second_build/](second_build/), 30/49 held-out anchors) was written in a parallel session without seeing this one. It adds explicit pH-dependent antibiotic killing, a vonoprazan effect compartment and gastrin–pH feedback, and it misses the same 7-day Japanese regimens. See report §5.

## 실행 방법 (Usage)

```r
setwd("chronic-gastritis")
source("cgast_mrgsolve_model.R")
tb <- cgast_cure_table(cgast_regimens[["Vonoprazan dual 14 d (VPZ20 bid + AMX1g tid)"]])
cgast_cure_prob(tb, geno = c(0.70, 0.27, 0.03), resC = 0.2, resM = 0.35)
shiny::runApp("cgast_shiny_app.R")
```

---
*교육·연구용 QSP 모델이며 임상 의사결정에 직접 사용할 수 없습니다. For research and education only.*
