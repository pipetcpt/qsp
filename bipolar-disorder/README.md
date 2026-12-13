# Bipolar Disorder (BD-I) — QSP Model v2.0

> **Category:** Neuropsychiatric disorders · **Abbreviation:** BD · **Added:** 2026-06-25 · **Validated and rebuilt:** 2026-12-13 (v1 → v2, see [`bd_validation_report.md`](bd_validation_report.md))

Bipolar I disorder is a recurrent illness of manic and depressive episodes on a background of euthymia. This model represents both poles, their natural resolution and recurrence, and the four drugs that anchor current guidelines: lithium, valproate, quetiapine and lamotrigine. It has two parts: acute-episode trials (YMRS, MADRS) and maintenance trials (time to recurrence).

## Validation status

| | |
|---|---|
| Verdict | **FAIL → PASS (v2)**. v1 never compiled. Once patched it had no steady state, and no score in it came from a working model. |
| Checks | **58/68** pass: structural 9/9, PK 14/14, fitted 11/11, held-out 20/30, falsifier 4/4 (`bd_validation.R` → `bd_calibration.csv`) |
| References | **62/62** PMIDs verified against PubMed (`scripts/validate_refs.py`) |
| Shiny | 68/68 outputs render in `testServer` under 4 input sets; all 8 tabs open in headless Chromium |

## Mechanistic map

[![BD QSP mechanistic map](bd_qsp_model.png)](bd_qsp_model.svg)

205 nodes, 240 edges and 13 clusters. Clusters 1–12 are the original neurobiology map: neurotransmitters, signalling, ion channels, HPA/circadian, neuroplasticity, inflammation, drug MOA, PK, endpoints, genetics, circuits and gut–brain/metabolic. Cluster 13 was added at validation. It holds exactly the terms of the ODE model: the episode processes, the manic and depressive drives, the recurrence hazards, renal lithium clearance, saturable valproate binding, the valproate→lamotrigine interaction, and the lithium-lengthened circadian period. Aripiprazole nodes are labelled "map only" because the ODE model does not include it.

## mrgsolve model (`bd_mrgsolve_model.R`)

Time unit is the **hour**. Disease rates are entered per day and divided by 24. The model has 28 ODE states:

| Layer | States | Notes |
|---|---|---|
| PK (10) | lithium gut/central/peripheral; valproate gut/body; quetiapine gut/central, norquetiapine; lamotrigine gut/central | Lithium CL = 25 % of CrCl. Valproate has saturable albumin binding (unbound CL linear, total Css less than dose-proportional). Quetiapine uses apparent oral parameters (t½ 6 h). Valproate inhibits lamotrigine CL (Css ×1.95). |
| Disease core (12) | EPIM, EPID (episode processes); DA, PKC/MARCKS, GSK-3β, BDNF, monoamine tone, glutamate, IL-6, cortisol; Stuart–Landau clock x, y | Each mediator relaxes to `(1 + a·episode) × drug modulation` and is **exactly 1 with no episode and no drug**, so the euthymic state is a true fixed point. |
| Clinical (6) | YMRS, MADRS, GAF, drug weight change, cumulative manic (HM) and depressive (HD) recurrence hazards | `YMRS → 2 + 30·Mdrive`, `MADRS → 4 + 26·Ddrive`, first-order rating lags |

- **Manic drive**: `Mdrive = max(0, DA·(1 − g·occD2)·PKC − 1)/(Mfull − 1)`. Lithium and valproate act through PKC/MARCKS; quetiapine acts through D2 occupancy.
- **Depressive drive**: a weighted sum of the BDNF deficit, monoamine deficit, glutamate excess, IL-6 and cortisol. Each term is normalised so that an untreated full episode gives 1. Quetiapine acts through norquetiapine NET occupancy, lamotrigine through glutamate release, and lithium through GSK-3β→BDNF and IL-6.
- **Recurrence** (euthymic, maintenance): `hM = h0M·(DA·(1−g·occD2)·PKC)^nM` and `hD = h0D·exp(nD·Dlin)`. Hazard ratios come from the cumulative hazards.

### Calibration (fitted, 11 targets)
Placebo YMRS change at day 21 (Bowden 2005); quetiapine and lithium at day 21 (Bowden 2005); divalproex = lithium (Bowden 1994); placebo MADRS change at week 8 (BOLDER I / EMBOLDEN I); quetiapine 300 mg and lithium vs placebo in depression (BOLDER I, EMBOLDEN I); modest lamotrigine effect (Geddes 2009); lithium relapse RR for mania 0.62 and depression 0.72 (Geddes 2004); placebo median time to depression 270 days (Goodwin 2004).

### Held out (30 checks, 20 pass)
- **Pass**: Solomon 2010 episode durations; all three BALANCE HRs; Geddes 2004 overall RR; Trial 126 any-event and depression HRs; Trial 144 depression HRs and the within-trial quetiapine/lithium ratios; Goodwin 2004 polarity of lamotrigine; Allen 2006 valproate level–response; Fernandes 2015 BDNF pattern; Trial 126 weight; Kapur 2000 trough D2 occupancy.
- **Miss**, with the reasons in the report:
  - Trial-shape effects in the 12-week mania trial (day 7 placebo, day 84 LOCF with 64 % placebo dropout).
  - The add-on quetiapine effect is over-additive (−6.6 vs −3.8).
  - A flat quetiapine 300-vs-600 mg dose response is not reproduced.
  - **Mania prophylaxis by quetiapine is under-predicted**: HR 0.63 vs 0.29–0.30 in Trials 126/144. Both are enriched randomised-withdrawal designs, and lithium in Trial 144 is also stronger than in Geddes 2004.

### Regimens (`bp_regimens`, 17)
- Untreated.
- Acute mania: lithium 1200, divalproex 1500, quetiapine 600, lithium + quetiapine.
- Bipolar depression: quetiapine 300/600, lamotrigine 25→200, lithium 900, lithium + quetiapine.
- Maintenance: lithium, divalproex, lithium + divalproex, lamotrigine, quetiapine, lithium + quetiapine, lamotrigine + divalproex.

```r
source("bd_mrgsolve_model.R")
bp_trial("qtp_dep300", "depression", day = 56)      # MADRS change
bp_hr("li_vpa_maint", ref = "vpa_maint")            # BALANCE-style HR
Rscript bd_validation.R > bd_validation_output.txt  # all 68 checks
```

## Shiny app (`bd_shiny_app.R`)

`shiny::runApp("bd_shiny_app.R")` from this directory (use `LANG=C.UTF-8` in a C-locale shell). The app sources the model; it does not copy it. It has 8 tabs:

1. Patient profile
2. Pharmacokinetics, with D2 and NET occupancy
3. Mechanism (10 mediators and both drives)
4. Clinical endpoints (YMRS, MADRS, GAF, weight)
5. Scenario comparison (mania day 21 / depression week 8)
6. Maintenance (1-year HRs by pole)
7. Biomarkers and circadian cortisol rhythm
8. Calibration table

## Files

| File | Content |
|---|---|
| `bd_qsp_model.dot / .svg / .png` | Mechanistic map (150 dpi PNG) |
| `bd_mrgsolve_model.R` | v2 ODE model, dosing helpers, regimens, trial readouts |
| `bd_validation.R`, `bd_validation_output.txt`, `bd_calibration.csv` | 68 checks and their results |
| `bd_shiny_app.R` | Dashboard |
| `bd_references.md` | 62 verified references, each annotated with what the model uses it for |
| `bd_validation_report.md` | Validation report (v1 defects, v2 design, misses) |

*Research and teaching model. Not for clinical decisions.*
