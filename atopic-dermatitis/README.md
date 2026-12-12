# Atopic Dermatitis (AD) — Quantitative Systems Pharmacology Model

[![AD QSP Map](ad_qsp_model.png)](ad_qsp_model.svg)

> Click the image to open the full-resolution SVG mechanistic map.

**Status: validated v2 (2026-12-12).** v1 never compiled and, once patched, had no steady state; the model was rebuilt.
See [`ad_validation_report.md`](ad_validation_report.md) for what was found, what changed and the full check list
(50/65 checks pass; 12/13 fitted, 34/48 held-out).

---

## Disease overview · 질환 개요

Atopic dermatitis is the most common chronic inflammatory skin disease (~15-20 % of children, ~5-10 % of adults).
It combines an **epidermal barrier defect** (filaggrin loss, TEWL ↑, S. aureus colonisation), **type-2 immune
activation** (TSLP/IL-33 → ILC2 and Th2 → IL-4/IL-13 → STAT6), variable **Th22/Th17/Th1** activity, and an
**itch-scratch cycle** driven by IL-31, neuronal IL-4Rα/JAK1 signalling and nerve remodelling.
IL-4 and IL-13 share the IL-4Rα chain, the target of dupilumab; IL-13 dominates in lesional skin.

아토피 피부염은 피부 장벽 결함, 제2형 면역(IL-4/IL-13), 비제2형 축(IL-22/IL-17), 그리고 가려움-긁기 순환이 서로
증폭하는 만성 염증성 피부질환입니다.

---

## Files

| File | Content |
|------|---------|
| [`ad_qsp_model.dot`](ad_qsp_model.dot) / [`.svg`](ad_qsp_model.svg) / [`.png`](ad_qsp_model.png) | Mechanistic map: 115 nodes, 14 clusters, tee arrowheads for inhibition, ODE states outlined |
| [`ad_mrgsolve_model.R`](ad_mrgsolve_model.R) | mrgsolve model v2 (30 ODE states, days), virtual-trial functions, `ad_fit()`, `ad_validate()` |
| [`ad_shiny_app.R`](ad_shiny_app.R) | Shiny dashboard (9 tabs), sources the model file |
| [`ad_references.md`](ad_references.md) | 61 PubMed references, all PMIDs verified, with how each is used |
| [`ad_validation_report.md`](ad_validation_report.md) | Validation report (2026-12-12) |
| [`ad_calibration.csv`](ad_calibration.csv) | 65 fitted / held-out / structural checks |
| [`ad_scenarios.csv`](ad_scenarios.csv) | 12 scenarios for a typical patient |
| [`ad_validation_output.txt`](ad_validation_output.txt) | Console output of `Rscript ad_mrgsolve_model.R` |

---

## Model structure (v2)

**PK / effect site (17 states).** Dupilumab: SC depot, central, peripheral, linear + Michaelis–Menten elimination,
skin effect site (trough 71 mg/L at 300 mg Q2W; label 73). Tralokinumab, lebrikizumab, nemolizumab: SC depot,
central, effect site (label CL/V/F). Upadacitinib (CL/F 45.5 L/h) and abrocitinib (t½ 3.5 h): gut and plasma.

**Disease (13 states).** Barrier integrity, S. aureus, alarmins, ILC2, skin Th2, Th22/Th17/Th1, lesional
inflammation, itch drive, TARC, IgE plasma cells, blood eosinophils, emollient/placebo effect, TCS effect.
EASI = EASI0 × lesional inflammation; NRS = NRS0 × itch drive; TEWL, FLG, IgE, TARC, eosinophils derived.
The untreated patient is an exact fixed point; loop gains < 1, so disease relapses after withdrawal.

**Patient heterogeneity.** φ, the share of lesional drive that is IL-4/IL-13 dependent, varies between patients
(population mean 0.33). The rest is reached by JAK1 inhibitors and TCS but not by IL-4Rα or IL-13 antibodies,
which is why JAK inhibitors produce higher response rates.

**Virtual trials.** `ad_make_pop()` draws a phase 3 population (observed EASI ≥ 16 at enrolment, visit noise,
per-patient placebo effect and drug potency); `ad_trial()` returns EASI-75/90, IGA 0/1 (≈ EASI ≤ 5.95),
itch ≥4-point response and biomarker changes.

## Treatment scenarios (typical patient: EASI 30, φ 0.33)

| # | Scenario | EASI wk 16 | EASI wk 52 | NRS wk 16 |
|---|----------|-----------:|-----------:|----------:|
| 1 | Untreated | 30.0 | 30.0 | 7.3 |
| 2 | Emollient / placebo context | 19.3 | 18.6 | 5.6 |
| 3 | Topical corticosteroid | 12.5 | 12.1 | 5.4 |
| 4 | Dupilumab 300 mg Q2W | 8.6 | 8.4 | 3.7 |
| 5 | Dupilumab Q2W + TCS | 6.5 | 6.3 | 3.7 |
| 6 | Tralokinumab 300 mg Q2W | 11.8 | 11.0 | 4.9 |
| 7 | Lebrikizumab 250 mg Q2W | 10.3 | 9.7 | 4.8 |
| 8 | Nemolizumab 30 mg Q4W + TCS | 10.7 | 10.3 | 3.6 |
| 9 | Upadacitinib 15 mg QD | 6.1 | 5.5 | 3.1 |
| 10 | Upadacitinib 30 mg QD | 4.1 | 3.7 | 2.6 |
| 11 | Abrocitinib 200 mg QD | 6.1 | 5.6 | 3.1 |
| 12 | Dupilumab for 16 weeks, then stopped | 8.6 | 17.0 | 3.7 |

## Calibration highlights (virtual phase 3 trials)

| Trial | Endpoint | Model | Observed | Use |
|-------|----------|------:|---------:|-----|
| SOLO 1/2 | Dupilumab Q2W EASI-75 wk 16 | 50.8 % | 51 / 44 % | fitted |
| SOLO 1/2 | Dupilumab QW EASI-75 | 52.3 % | 52 / 48 % | held out |
| SOLO 1/2 | Dupilumab itch ≥ 4 points | 42.3 % | 41 / 36 % | held out |
| CHRONOS | Dupilumab + TCS EASI-75 | 64.2 % | 69 % | held out |
| Measure Up 1/2 | Upadacitinib 30 mg EASI-75 | 81.3 % | 80 / 73 % | held out (just above range) |
| Heads Up | Upadacitinib 30 mg EASI-75 at week 2 | 41.5 % | 43.7 % | held out |
| JADE MONO-1/2 | Abrocitinib 100 mg EASI-75 wk 12 | 48.5 % | 40 / 44.5 % | held out |
| ECZTRA 1/2 | Tralokinumab EASI-75 | 31.8 % | 25.0 / 33.2 % | fitted |
| ADvocate 1/2 | Lebrikizumab EASI-75 | 40 % | 58.8 / 52.1 % | held out — **miss** |
| SOLO-CONTINUE | EASI-75 kept 36 wk after stopping | 34.3 % | 30.4 % | held out |
| Hamilton 2021 | Dupilumab TARC change wk 16 | −77 % | −25 to −89 % | held out |

Known misses: IGA for JAK-inhibitor and TCS arms (IGA is an EASI cut-off), lebrikizumab (cannot exceed dupilumab
in the model), nemolizumab itch at 0.5-2 mg/kg (−49 vs −60 %), ARCADIA absolute rates (cross-trial placebo),
Heads Up dupilumab arm and week-1 itch, SOLO-CONTINUE Q8W. Details in the validation report.

## Shiny app — 9 tabs

Patient profile · PK (concentrations and target engagement) · Immune PD (Th2, ILC2, alarmins, barrier,
S. aureus, signals) · Clinical endpoints (EASI, NRS, TEWL, severity band) · Scenario comparison · Biomarkers
(TARC, IgE, eosinophils, FLG) · Virtual trial (active vs placebo, EASI-75/90, IGA, itch) · Calibration · About.

## Usage

```r
install.packages(c("mrgsolve", "dplyr", "ggplot2", "shiny"))
source("ad_mrgsolve_model.R")                 # defines the model and functions only
o <- ad_run(list(EASI0 = 30), list(ad_std("dup_q2w")), days = 112)
pop <- ad_make_pop(400)
ad_summ(ad_trial(pop, list(ad_std("upa15")), obs = c(0, 112)), 112)
```

```bash
Rscript ad_mrgsolve_model.R                   # scenarios + 65 checks (~30 s)
Rscript -e 'shiny::runApp("ad_shiny_app.R")'
```

*Research and teaching model; not for clinical decision making.*
