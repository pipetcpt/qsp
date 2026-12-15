# Cold Agglutinin Disease (CAD) — QSP Model (v2)

> **Validated and rebuilt 2026-12-15** (Claude Code · `claude-opus-5-5`). v1 simulated no disease: untreated Hb rose from 9 to 14.4 g/dL in 30 days. Rituximab cured every patient permanently, and the Shiny app could not load its model.
> v2 passes **46/51** checks against CARDINAL, CADENZA (including Part B washout), the Nordic rituximab and BR trials, the pegcetacoplan phase 2 study and the drug labels.
> Details: [`cad_validation_report.md`](cad_validation_report.md).

Monoclonal IgM from a clonal marrow B-cell lymphoproliferation binds red cells in the cold and activates the classical complement pathway. Most destruction is C3b-mediated hepatic (extravascular) hemolysis. A smaller, exacerbation-sensitive component is C5b-9 intravascular lysis. A further component is agglutination damage that is independent of complement. The disease is steroid-refractory. Therapy targets either the clone (rituximab, bendamustine-rituximab) or complement (sutimlimab, which inhibits C1s; pegcetacoplan, which inhibits C3).

| Deliverable | File |
|---|---|
| Mechanistic map | [`cad_qsp_model.dot`](cad_qsp_model.dot) · [SVG](cad_qsp_model.svg) · [PNG 150 dpi](cad_qsp_model.png) (132 nodes, 15 clusters) |
| mrgsolve model (v2) | [`cad_mrgsolve_model.R`](cad_mrgsolve_model.R) |
| Validation suite | [`cad_validation.R`](cad_validation.R) → [`cad_validation_output.txt`](cad_validation_output.txt), [`cad_validation_results.csv`](cad_validation_results.csv), [`cad_scenario_summary.csv`](cad_scenario_summary.csv) |
| Shiny dashboard | [`cad_shiny_app.R`](cad_shiny_app.R) · test: [`cad_shiny_test.R`](cad_shiny_test.R) |
| References | [`cad_references.md`](cad_references.md) (53 verified PMIDs) |

## Model (25 ODE states, time in days)

- **PK (7):** rituximab 2-compartment; bendamustine 1-compartment; sutimlimab 2-compartment with linear and saturable clearance; pegcetacoplan SC depot and central compartment. All doses are in mg, and the regimens are the labelled or trial regimens.
- **Clone (4):** CD20-bright and CD20-dim (rituximab-resistant) clonal B cells, IgM-secreting lymphoplasmacytic cells, and serum monoclonal IgM (g/L).
- **Complement (4):** acute cold pulse, acute-phase stimulus, and C4 and C3 (g/L). C4 is consumed by the classical pathway, which limits hemolysis in the steady state. Acute-phase repletion causes febrile exacerbations.
- **Erythron (5):** two marrow precursor compartments, reticulocytes, RBC (g/dL Hb) and EPO. Transfusion is a dose into RBC.
- **Markers (5):** unconjugated bilirubin (saturable uptake), LDH, haptoglobin, FACIT-Fatigue, and a transfused-units counter.

The presenting Hb is an input. The model solves for the hemolysis rate that makes it a steady state, so every untreated patient starts at a true fixed point.

### Scenarios (`scenario_list()`)

| # | Scenario | Key result (typical patient, Hb0 9.3) |
|---|---|---|
| S1 | Untreated | steady at Hb 9.3, bilirubin 37 µmol/L, LDH 420 |
| S2/S3 | Seasonal cold ±30 % / cold avoidance | Hb 8.96–9.74 / +0.45 g/dL |
| S4 | Febrile illness (acute phase) | Hb nadir 7.55 |
| S5 | Rituximab 375 mg/m² ×4 | PR, then relapse after about 1 year |
| S6 | Bendamustine-rituximab ×4 | Hb 13.5, IgM < 1 %, durable |
| S7/S8 | Sutimlimab q2w / stopped after 1 y | Hb 11.6, bilirubin normal by week 1 / CP activity and Hb back to baseline within 9 weeks |
| S9 | Pegcetacoplan 360 mg/d | Hb 11.4; C4 stays low |
| S10/S11 | Cold pulse, untreated / on sutimlimab | LDH rise, little Hb change (C4-limited) |
| S12 | Sutimlimab bridge + BR | fast Hb rise, sustained after sutimlimab stops |

A virtual population (`make_vpop()`, n = 400) gives these ITT response rates: rituximab 47 % (CR 3 %), BR 85 % (CR 54 %), CADENZA-like sutimlimab 80 %.

## How to run

```r
setwd("cold-agglutinin-disease")
source("cad_mrgsolve_model.R")
out <- run_scenario(scenario_list()[["S7 Sutimlimab 6.5/7.5 g d0, d7, q2w"]], days = 365)
plot(out$time, out$Hb_gdL, type = "l")
# full validation (~2 min):  Rscript cad_validation.R
# dashboard:                 Rscript -e 'shiny::runApp("cad_shiny_app.R")'
```

Requires `mrgsolve`, `dplyr`, `ggplot2` and `shiny`; `tidyr` is needed for one plot and `markdown` is optional.

## Limitations

These are listed in full in the validation report.

- Sutimlimab's saturable clearance was fitted to the label's accumulation ratio and to the 9-week washout. The label's linear constants alone cannot reproduce either.
- The model gives a time to rituximab response of 2.5 months, against 1.5 months reported.
- BR 5-year remission is 59 %, against 77 % reported.
- CARDINAL composite response is overestimated (70 vs 54 %), and the model produces no placebo responders.

*Research and education only; not for clinical decisions.*
