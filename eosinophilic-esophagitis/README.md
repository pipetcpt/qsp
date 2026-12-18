# Eosinophilic Esophagitis (EoE) — QSP Model v2.0

[![Disease](https://img.shields.io/badge/Disease-Eosinophilic%20Esophagitis-red)](.)
[![Pathways](https://img.shields.io/badge/Pathways-Th2%20%7C%20IL--13%2FSTAT6%20%7C%20IL--5%20%7C%20Eotaxin--3-blue)](.)
[![Drugs](https://img.shields.io/badge/Drugs-Dupilumab%20%7C%20Budesonide%20%7C%20Cendakimab%20%7C%20Mepolizumab%20%7C%20PPI%20%7C%20Diet-green)](.)
[![Validation](https://img.shields.io/badge/Validated-2026--12--18%20%C2%B7%2049%2F54%20checks-brightgreen)](eoe_validation_report.md)

> **v2.0 (2026-12-18)** replaces v1.0 (2026-06-24). v1.0 did not compile, had no steady state, and dosed cendakimab (an SC antibody) as an oral tablet. See [`eoe_validation_report.md`](eoe_validation_report.md).

## Overview

EoE is a chronic, antigen-driven type 2 inflammatory disease of the oesophagus, diagnosed by symptoms of oesophageal dysfunction plus ≥15 eosinophils per high-power field (AGREE 2018). Food antigens reach a leaky epithelium and set off alarmins (TSLP, IL-33). A tissue-resident Th2/ILC2 pool then produces IL-13, IL-4 and IL-5. IL-13/IL-4 acting through IL-4Rα/STAT6 drive eotaxin-3 (CCL26), lower desmoglein-1 and recruit eosinophils. Eosinophil and mast-cell TGF-β1 lays down lamina-propria fibrosis, and untreated disease progresses to strictures over years.

## Files

| File | Content |
|------|---------|
| `eoe_mrgsolve_model.R` | mrgsolve model (25 ODEs), regimens, virtual population, virtual-trial helpers |
| `eoe_validation_checks.R` → `eoe_validation_results.txt` | 54 checks against labels, trials and natural history |
| `eoe_shiny_app.R` | 9-tab Shiny dashboard (sources the model) |
| `eoe_shiny_testserver.R`, `eoe_shiny_test.js` | `shiny::testServer` and headless-Chromium tests |
| `eoe_qsp_model.dot/.svg/.png` | Mechanistic map (113 nodes, 10 clusters; ODE states have double borders) |
| `eoe_references.md` | 62 PubMed-verified references + Dupixent label |
| `eoe_validation_report.md` | Validation report (Korean/English) |

## Model structure (time in days)

**PK (10 states):** mucosal budesonide (ODT/BOS, deposition factor), dupilumab SC depot / central / peripheral with linear + Michaelis-Menten (IL-4Rα-mediated) clearance, mepolizumab SC depot / central / peripheral, cendakimab SC depot / central (no published PK; IgG-typical, flagged), PPI effect compartment.

**Disease (15 states):** food-antigen exposure, TSLP, a self-renewing tissue-resident Th2 pool, IL-13, serum IL-5, eotaxin-3, DSG1 barrier integrity, marrow eosinophil output, blood eosinophils, peak tissue eosinophils, mast cells, TGF-β1, lamina-propria fibrosis, dysphagia state, placebo state.

Key design points:
- The untreated patient is an exact fixed point for every inflammatory state. Fibrosis is the only state that keeps progressing, along an analytic curve set by disease duration.
- Th2 cytokine output = pool × antigen restimulation × (1 − GR transrepression). Steroids deplete the pool, and after withdrawal the pool regrows logistically, which sets relapse timing (EOS-2 median 87 days).
- Dupilumab blocks IL-4Rα in the epithelium at low serum concentrations (IC50 2 mg/L). Deep-wall (dysmotility) signalling needs high exposure (IC50 160 mg/L, Hill 4), which reproduces equal histology but different symptoms with QW vs Q2W dosing in TREET.
- Virtual population (n = 400): baseline eosinophilia, STAT6-independent recruitment share, IL-5 dependence of eosinophil survival, steroid sensitivity, PPI responsiveness, trigger-food mix, fibrosis rate, antibody clearance, weight. Biopsies are sampled with log-normal patchiness (SD 0.45).

## Scenarios (15)

No treatment · placebo · budesonide ODT 1 mg and 0.5 mg BID · budesonide oral suspension 2 mg BID · dupilumab 300 mg QW and Q2W · mepolizumab 300 mg Q4W · cendakimab 360 mg and 180 mg QW · PPI · 1-food (milk), 6-food and elemental diets · dupilumab + budesonide.

## Validation summary (49/54 checks pass)

| Endpoint | Model | Observed |
|---|---|---|
| Dupilumab QW, ≤6 eos/hpf wk 24 (fit) | 61 % | 60 / 59 % (TREET) |
| Dupilumab Q2W, ≤6 eos/hpf wk 24 | 59 % | 60 % |
| Budesonide ODT, <5 eos/hpf wk 6 | 99 % | 93 % (EOS-1) |
| Cendakimab 360/180 mg ratio of eos reduction | 1.02 | 1.05 (phase 2) |
| Elemental diet, <15 eos/hpf | 95 % | 90.8 % (84.7–95.5) |
| 1FED non-responders → 6FED | 54 % | 43 % (9/21) |
| Dupilumab QW − placebo, DSQ (fit) | −9.6 | −12.3 / −9.9 |
| Budesonide suspension − placebo, DSQ | −3.7 | −3.9 (ORBIT1) |
| Cendakimab symptom ratio drug/placebo | 1.42 | 1.45 |
| Dupilumab distensibility vs placebo wk 12 | +14 % | +18 % |
| Fibrotic features after > 20 y untreated | 92 % | 87.5 % |

Recorded misses: mepolizumab ≤6 eos/hpf (17 % vs 34 %), pooled paediatric 6FED (44 % vs 72 %), EOS-2 maintenance persistent remission (100 % vs 74–75 %, because the model has no drop-outs or non-adherence), and odds ratio of stricture per year of delay (1.035 vs 1.04–1.12). Details are in the report.

## Running

```r
# from this directory
source("eoe_mrgsolve_model.R")             # or: Rscript eoe_mrgsolve_model.R
mod <- eoe_model()
d <- eoe_sim(mod, "dupqw", tx_days = 168)  # typical patient
vp <- eoe_vpop(400); v <- eoe_vtrial(mod, "dupqw", vp, 168, 168, times = c(0, 168))
eoe_rate(v, 168, 6)                         # proportion <= 6 eos/hpf
```

```bash
Rscript eoe_validation_checks.R            # writes eoe_validation_results.txt (~45 s)
Rscript -e 'shiny::runApp("eoe_shiny_app.R")'
dot -Tsvg eoe_qsp_model.dot -o eoe_qsp_model.svg && dot -Tpng -Gdpi=150 eoe_qsp_model.dot -o eoe_qsp_model.png
```

Requires R ≥ 4.3, mrgsolve ≥ 1.0, dplyr, shiny, ggplot2, DT.

## Limitations

EREFS is computed but not calibrated. Cendakimab PK is assumed. Symptom weights are partly fitted (placebo and dupilumab QW/Q2W). Paediatric dosing and weight bands are not modelled separately. Anti-Siglec-8 and fluticasone formulations are not modelled (ODT stands in for swallowed steroid). For research and teaching only.
