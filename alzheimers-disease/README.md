# Alzheimer's Disease (알츠하이머병, AD) — QSP Model

> Quantitative systems pharmacology model of Alzheimer's disease from age 20 to
> 100: age- and APOE-dependent Aβ42 turnover, seeded plaque growth, plaque-shed
> soluble aggregates, p-tau and tangle spread that becomes self-sustaining,
> neuronal loss behind cognitive reserve, and CDR-SB / MMSE / ADAS-Cog. Drugs:
> donepezil, memantine, lecanemab, donanemab (with its completion rule) and the
> BACE1 inhibitor verubecestat. Virtual trials enrol people from simulated
> natural histories with each trial's entry criteria.
>
> **v2.0 — rebuilt and validated 2026-12-11** (scheduled validation routine,
> Claude Code · `claude-opus-5-5`). v1 did not compile; see
> [`ad_validation_report.md`](ad_validation_report.md).

| Deliverable | File |
|---|---|
| 🗺️ Mechanistic map (DOT) | [`ad_qsp_model.dot`](ad_qsp_model.dot) |
| 🖼️ Map (SVG)             | [`ad_qsp_model.svg`](ad_qsp_model.svg) |
| 🖼️ Map (PNG, 150 dpi)    | [`ad_qsp_model.png`](ad_qsp_model.png) |
| ⚙️ mrgsolve ODE model     | [`ad_mrgsolve_model.R`](ad_mrgsolve_model.R) |
| 📊 Shiny dashboard        | [`ad_shiny_app.R`](ad_shiny_app.R) |
| 📚 References (64, verified) | [`ad_references.md`](ad_references.md) |
| ✅ Validation report      | [`ad_validation_report.md`](ad_validation_report.md) · [`ad_calibration.csv`](ad_calibration.csv) · [`ad_validation_output.txt`](ad_validation_output.txt) |

---

## 1. 질환 개요 (Disease overview)

알츠하이머병은 치매의 가장 흔한 원인으로, 아밀로이드-β(Aβ) 플라크와 타우
신경섬유엉킴이 수십 년에 걸쳐 축적되고 그 뒤에 시냅스·신경세포 손실과
인지기능 저하가 나타나는 신경퇴행성 질환이다. 나이가 들수록 뇌의 Aβ42
교체(turnover)가 느려지고(30세 대비 80세에서 반감기 약 2.5배), APOE ε4는
Aβ 청소를 더 떨어뜨려 아밀로이드 양성 시점을 10~25년 앞당긴다. 아밀로이드
양성에서 치매까지는 대략 17~25년이 걸리며, 그 사이 혈장 p-tau217이 먼저
오르고, 타우-PET 신호가 문턱을 넘으면 타우 확산이 아밀로이드와 무관하게
스스로 진행한다. 증상 치료제(도네페질·메만틴)는 질병 경과를 바꾸지 않고,
항아밀로이드 항체(레카네맙·도나네맙)는 플라크를 제거해 초기 AD에서 18개월
진행을 약 25~35% 늦추지만 ARIA-E 위험이 있으며 APOE ε4 동형접합에서 가장
높다. BACE1 억제제는 Aβ 생성을 크게 줄였지만 증상기 환자에서 효과가 없었다.

Alzheimer's disease is a decades-long cascade: slower Aβ turnover with age
(and with APOE ε4) lets plaque seed and grow; plaque sheds soluble Aβ
aggregates that raise p-tau and seed tangle spread; tangles and aggregates
destroy synapses and neurons; symptoms appear once cognitive reserve is used up.
Antibodies that remove plaque slow early disease by about a quarter to a third;
cutting Aβ production (BACE1 inhibition) does not, because the toxic soluble
species come from the existing plaque.

## 2. Model structure (21 ODE states, time in days)

| Block | States | Key relations |
|---|---|---|
| Aβ monomer | `AB_M` | production (falls slowly with age) − clearance (Bateman 8.3 %/h at 30 y, 2.5-fold slower over 50 y, × APOE) − uptake by plaque (CSF Aβ42 falls ~45 %) |
| Plaque | `AB_P` (CL) | growth ∝ M² × residence time × (P + seed), saturable; microglial clearance; antibody clearance ∝ brain occupancy × microglia × P |
| Soluble aggregates | `AB_O` | shed by plaque (t½ 3 wk); neutralised by lecanemab; barely moved by BACE1 inhibition |
| Microglia | `MG` | activated by plaque and antibody Fc engagement |
| Tau | `TAU_P`, `TAU_T` | p-tau ∝ aggregates (plasma p-tau217 ~3×); tangles grow from p-tau² plus autocatalytic spread that becomes self-sustaining above a threshold |
| Neurodegeneration | `NEUR` | rate ∝ tangles above threshold + aggregate toxicity; CDR-SB after 15 % reserve |
| PK | 14 states | donepezil, memantine (oral + effect sites), lecanemab, donanemab (2-cmt + brain effect site), verubecestat |
| Scores | algebraic | CDR-SB, MMSE, ADAS-Cog11/14 from `NEUR` with symptomatic offsets (memantine gated by severity); ARIA-E from peak antibody plaque-removal flux × APOE |

Between-person variability: Aβ clearance (ω 0.34), tau propagation (0.30),
neuronal vulnerability (0.30), plaque capacity (0.20), antibody response (0.9).

## 3. Validation summary (59/61 checks)

| Target | Observed | Model |
|---|---|---|
| Age at 15 % amyloid+ (normal cognition), e3/e3 · e3/e4 · e4/e4 (Jansen 2015) | 65 · 55 · 40 | 62 · 54 · 40 |
| Amyloid prevalence at 50 / 90 y (Jansen 2015) | 10 % / 44 % | 10 % / 43 % |
| e4/e4: amyloid+ at 65 y, symptom onset (Fortea 2024) | 75 %, 65.1 y | 71 %, 66 y |
| Clarity AD: placebo CDR-SB, lecanemab − placebo, amyloid, ADAS-Cog14 | 1.66, −0.45, −59.1 CL, −1.44 | 1.94, −0.49, −58.4 CL, −1.65 |
| TRAILBLAZER-ALZ 2: donanemab − placebo CDR-SB (combined / low-medium tau) | −0.70 / −0.67 | −0.56 / −0.60 |
| ARIA-E overall, lecanemab / donanemab | 12.6 % / 24.0 % | 12.6 % / 23.9 % |
| EPOCH: placebo ADAS-cog, verubecestat 40 mg − placebo | +7.7, +0.3 (n.s.) | +8.3, −0.2 |
| Rogers 1998: donepezil 10 mg − placebo ADAS-cog; washout | −2.88; gone at 6 wk | −2.91; 5 % left |
| Schneider 2011: memantine, mild / moderate AD | −0.17 / −1.33 | −0.26 / −1.36 |
| Re-accumulation after lecanemab (half-way to baseline) / donanemab (to 24.1 CL) | ~4 y / 3.9 y | 3.9 y / 3.8 y |

Misses: amyloid positivity (~46 CL) to dementia 14.3 y (Villemagne 2013:
17.0, 14.9-19.9); post-donanemab re-accumulation 4.4 CL/y in the first two years
(Gueorguieva 2025: 2.4-2.8). Full table: [`ad_calibration.csv`](ad_calibration.csv).

## 4. Scenarios (`ad_run_scenarios()`)

Placebo · donepezil · memantine · donepezil + memantine · lecanemab q2w ·
donanemab with completion rule · donanemab continuous · lecanemab + donepezil ·
verubecestat 40 mg · verubecestat 12 mg · lecanemab q4w · lecanemab in
preclinical AD (4 years). Results are in
[`ad_validation_output.txt`](ad_validation_output.txt).

## 5. How to run

```r
setwd("alzheimers-disease")
source("ad_mrgsolve_model.R")
main_ad(".")                       # validation suite + scenarios (~5 min)
o <- ad_run(apoe = 1)              # typical e3/e4 natural history, age 20-100
en <- ad_enroll("clarity", n = 200)
pl <- ad_trial(en, list(), 78); lec <- ad_trial(en, list(list("lecanemab")), 78)
shiny::runApp("ad_shiny_app.R")    # 8-tab dashboard
```

Requires R ≥ 4.1, mrgsolve ≥ 1.0, shiny, ggplot2.

## 6. Limits

- Scores are maps of one neuronal-loss state; ADAS-Cog, MMSE and CDR-SB
  differ in sensitivity across stages, which the model approximates linearly.
- ARIA-E is a fitted function of antibody-driven plaque removal and APOE, not a
  vascular model; ARIA-H and symptomatic ARIA are not modelled.
- Mortality is not modelled, so lifetime dementia risks are overstated.
- The early cognitive worsening seen with BACE1 inhibitors is not reproduced.

*Research and teaching use only. Not for clinical decisions.*
