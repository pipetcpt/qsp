# Autoimmune haemolytic anaemia (AIHA) — QSP model v2.0

> **자가면역 용혈성 빈혈** · warm-antibody AIHA (IgG → splenic FcγR clearance) and cold agglutinin disease (clonal IgM → classical complement → hepatic C3b clearance), with EPO-driven marrow compensation

> 상위 라이브러리 → [../README.md](../README.md) · 분류: 혈액

[![Model](https://img.shields.io/badge/mrgsolve-33%20ODE%20states-blue)](https://mrgsolve.org)
[![Shiny](https://img.shields.io/badge/Shiny-9%20tabs-green)](https://shiny.posit.co)
[![Checks](https://img.shields.io/badge/validation-65%2F67%20pass-success)](aiha_validation_report.md)
[![References](https://img.shields.io/badge/PMIDs-46%2F46%20verified-informational)](aiha_references.md)

[![AIHA QSP Model](aiha_qsp_model.png)](aiha_qsp_model.svg)

**Validated and rebuilt on 2026-12-12** (Claude Opus 5.5). v1 could not be
compiled. Patched until it ran, its untreated warm-AIHA patient fell from Hb 7.0
to 2.4 g/dL in 90 days with anti-RBC IgG rising 900-fold, and its cold agglutinin
disease arm reached negative haemoglobin. Only 8 of its 76 PubMed links were
correct. See [`aiha_validation_report.md`](aiha_validation_report.md).

---

## The disease in one paragraph

In warm AIHA, IgG autoantibodies (mostly against Rh-complex proteins) coat red
cells, which splenic macrophages then remove through Fcγ receptors (Syk-dependent),
partly as spherocytes. About 80–87 % of patients respond to prednisone, but most
relapse during or after the taper. Rituximab added to steroids doubles the
response at 12 months and makes it more durable. Cold agglutinin disease is a
clonal B-cell lymphoproliferative disorder of older adults. Its IgM κ anti-I cold
agglutinin binds red cells in the cooler acral circulation and fixes C1, so
C1s-driven C3b deposition leads to hepatic clearance. Steroids and splenectomy do
not help. Rituximab (± bendamustine) acts on the clone over months, and the
anti-C1s antibody sutimlimab stops haemolysis within a week for as long as it is
given. In both diseases the marrow compensates through EPO, and up to 30 % of
patients compensate poorly.

## What the model is

33 ODE states in days (`aiha_mrgsolve_model.R`):

| Block | States |
|---|---|
| Erythropoiesis (8) | `P1`, `P2` marrow precursors; `RET` reticulocytes; `R1`–`R4` red-cell age classes (~115-day lifespan); `EPO` |
| Biomarkers (4) | `BIL` unconjugated bilirubin, `LDH`, `HP` haptoglobin, `C4` |
| Warm autoimmunity (5) | `BN` CD20⁺ naive B pool, `BM` autoreactive B cells (self-sustaining, bistable), `PB` plasmablasts, `LL` long-lived plasma cells, `AB` anti-RBC IgG |
| CAD clone (3) | `CL` clonal CD20⁺ cells, `CQ` clonal IgM-secreting cells, `CA` cold agglutinin IgM |
| Total IgG (2) | `IGC`/`IGP` plasma and tissue IgG with FcRn-saturable catabolism (IVIG enters here) |
| Drug PK (11) | `PG`/`PC`/`GCE` prednisone → prednisolone → genomic effect; `RTXC`/`RTXP` rituximab; `SUTC`/`SUTP` sutimlimab (linear + target-mediated); `FG`/`R406` fostamatinib; `BEN` bendamustine; `EPOD` epoetin s.c. depot |

Splenectomy is a time switch (`TSPLX`) and transfusion is a dose into `R2`.

Design choices:

1. **Healthy and untreated states are fixed points.** With no autoreactive drive and no clone nothing moves (drift < 10⁻⁴ over 10 years). A healthy subject given every immune or complement drug keeps the same Hb. Every virtual patient starts from its own untreated steady state.
2. **Warm autoimmunity is bistable.** Autoreactive B cells sustain themselves above a threshold. Steroids or rituximab that push them below it give a durable remission; otherwise the disease returns after the taper or when B cells repopulate. This reproduces the 12-month and 36-month outcomes of Birgens 2013 and Michel 2017.
3. **Mechanism decides which drug works where.** Steroids, R406, IVIG and splenectomy act on FcγR clearance, so they do nothing in CAD. Sutimlimab acts only on the classical pathway, so it does nothing in IgG-only warm AIHA. Rituximab reaches the antibody only through plasmablast, plasma-cell and IgG turnover, so its responses take weeks. All of these are falsifier checks.

## Validation (65/67 checks)

| Target | Published | Model |
|---|---|---|
| Prednisone ± rituximab, response at 12 months (Birgens 2013) | 36 % vs 75 % | 28 % vs 89 % |
| Remission at 36 months in responders (Birgens 2013) | ~45 % vs ~70 % | 45 % vs 70 % |
| CR at 2 years, rituximab 1 g ×2 vs placebo (Michel 2017) | 63 % vs 19 % | 62 % vs 24 % |
| Relapsed: fostamatinib durable response (FORWARD; phase 2) | 35.6 %; 46 % | 44 % |
| Relapsed: rituximab ORR / CR (Reynaud 2015) | 79 % / 42 % | 62 % / 45 % |
| Sutimlimab Hb rise (CARDINAL) | +2.6 g/dL | +3.0 g/dL |
| Sutimlimab: bilirubin normal by week 1, inhibition reversed after 9-week washout (CADENZA) | yes | yes |
| CAD rituximab ORR / Hb gain / duration (Berentsen 2004) | 54 % / +4.0 / 11 mo | 48 % / +3.4 / 12 mo |

Misses: the CADENZA composite (93 % vs 73 %, because the model has no
discontinuation or protocol transfusion) and the bendamustine-rituximab complete
response rate (25 % vs 40 %). Full table: [`aiha_calibration.csv`](aiha_calibration.csv).

## Files

| File | What it is |
|---|---|
| [aiha_mrgsolve_model.R](aiha_mrgsolve_model.R) | v2 model, regimens, virtual cohorts, trials, 15 scenarios, `aiha_validate()` |
| [aiha_shiny_app.R](aiha_shiny_app.R) | Shiny dashboard: Patient · PK · Haematology · Immunology & complement · Clinical endpoints · Scenario comparison · Biomarkers · Cohort & calibration · About |
| [aiha_qsp_model.dot](aiha_qsp_model.dot) / [.svg](aiha_qsp_model.svg) / [.png](aiha_qsp_model.png) | mechanistic map (114 nodes, 9 clusters; ODE states double-bordered) |
| [aiha_references.md](aiha_references.md) | 46 references, all PMIDs verified |
| [aiha_validation_report.md](aiha_validation_report.md) | validation audit of v1 and v2 |
| [aiha_calibration.csv](aiha_calibration.csv), [aiha_scenarios.csv](aiha_scenarios.csv), [aiha_validation_output.txt](aiha_validation_output.txt) | validation outputs |

## Usage

```r
source("aiha_mrgsolve_model.R")             # compiles on first use
x0  <- aiha_steady(aiha_ref_par("warm"), "warm")
out <- aiha_run(aiha_ref_par("warm"), events = aiha_pred(0, wt = 70), init = x0, end = 365)
v   <- aiha_validate(write = FALSE)           # ~2 min, two virtual cohorts
shiny::runApp("aiha_shiny_app.R")
```
```bash
Rscript aiha_mrgsolve_model.R                 # writes the calibration and scenario CSVs
dot -Tsvg aiha_qsp_model.dot -o aiha_qsp_model.svg
dot -Tpng -Gdpi=150 aiha_qsp_model.dot -o aiha_qsp_model.png
```

---
*Research and teaching model. Not for clinical decisions.*
