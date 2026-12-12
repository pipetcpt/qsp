# Atypical haemolytic uraemic syndrome (aHUS) — QSP model v2.0

> **비정형 용혈성 요독 증후군** · alternative-pathway escape → sublytic MAC on endothelium → microthrombi → thrombocytopenia, microangiopathic haemolysis and renal loss

[![Model](https://img.shields.io/badge/mrgsolve-24%20ODE%20states-blue)](https://mrgsolve.org)
[![Shiny](https://img.shields.io/badge/Shiny-9%20tabs-green)](https://shiny.posit.co)
[![Checks](https://img.shields.io/badge/validation-76%2F78%20pass-success)](ahus_validation_report.md)
[![References](https://img.shields.io/badge/PMIDs-69%2F69%20verified-informational)](ahus_references.md)

**Validated and rebuilt on 2026-12-12** (Claude Opus 5.5). v1 could not be loaded or
compiled, and once patched its untreated patients ended with platelets of
4,635 ×10⁹/L and haemoglobin of 76 g/dL, while all 55 of its PubMed links pointed
at unrelated papers. See [`ahus_validation_report.md`](ahus_validation_report.md).

---

## The disease in one paragraph

aHUS is a complement-mediated thrombotic microangiopathy. Loss-of-function
variants in the regulators *CFH*, *CFI* and *CD46*, gain-of-function variants in
*C3* and *CFB*, or acquired anti-factor-H antibodies, let the alternative
complement pathway amplify beyond the point its regulators can hold it. C5 is
cleaved continuously, the membrane attack complex deposits on endothelium that
has lost its own surface protection, ULVWF multimers are released, platelets are
consumed in microthrombi, red cells are fragmented as they pass through them,
and the kidney — where the glomerular endothelium is fenestrated and the
complement load highest — fails first. Penetrance is incomplete: most carriers
need a trigger (infection, pregnancy, transplantation) before the loop escapes.

## What the model is

24 ODE states in days (`ahus_mrgsolve_model.R`):

| Block | States |
|---|---|
| PK | `ECU` eculizumab (linear + Michaelis-Menten), `RAV` ravulizumab, `IPG`/`IPC` oral iptacopan |
| Complement | `C3`, `C3B` (AP convertase activity), `C5`, `MAC` (endothelial burden), `SC59` (plasma sC5b-9) |
| Regulation | `FHS` plasma-derived factor H/I supplied by plasma exchange, `ABF` anti-factor-H titre |
| Trigger | `TRG` |
| TMA | `ENDO`, `VWF`, `MT`, `PLT`, `TPOD`, `HGB`, `SCH`, `LDH`, `HPT` |
| Kidney | `FAC` (fast), `FAS` (slow), `FCH` (irreversible) |
| Counter | `CUMT` |

Three design choices carry the model:

1. **C5 blockade is stoichiometric, not an Emax curve.** Free C5 is solved from
   tight 1:1 binding (Kd 0.12 nM), so the ~50 mg/L threshold for complete
   blockade falls out of the molar arithmetic (395 nM C5 against a 148 kDa IgG)
   instead of being fitted.
2. **Escape is an eigenvalue condition.** The amplification loop is
   self-sustaining when `KAMP > KDEC·reg`. CFH, CFI and C3 gain-of-function
   patients cross it on their own; MCP and no-variant patients only while a
   trigger is present — which is why the first group has continuous disease and
   the second has episodes that remit.
3. **The trigger acts on the endothelium's tolerance, not on the complement
   loop alone.** It lowers the sublytic MAC threshold set by surface regulators.
   A normal subject at a maximal trigger therefore shows endothelial activation
   but never a TMA: the two-hit requirement is a property of the equations.

## Files

| File | What it is |
|---|---|
| [`ahus_mrgsolve_model.R`](ahus_mrgsolve_model.R) | The model, dosing regimens, 8 scenarios, virtual populations, trial emulation and `ahus_validate()` |
| [`ahus_shiny_app.R`](ahus_shiny_app.R) | 9-tab dashboard; sources the model (base shiny + ggplot2) |
| [`ahus_qsp_model.dot`](ahus_qsp_model.dot) / [`.svg`](ahus_qsp_model.svg) / `.png` | Mechanistic map, 105 nodes in 12 clusters |
| [`ahus_calibration.csv`](ahus_calibration.csv) | 78 checks with ranges, type and source |
| [`ahus_scenarios.csv`](ahus_scenarios.csv) | The 8 arms at day 182 and 365 |
| [`ahus_references.md`](ahus_references.md) | 69 references, every PMID verified against PubMed |
| [`ahus_validation_report.md`](ahus_validation_report.md) | What was wrong with v1 and what v2 does |

## Running it

```bash
Rscript ahus_mrgsolve_model.R                      # validation + scenarios
Rscript -e 'shiny::runApp("ahus_shiny_app.R", port = 8080)'
dot -Tsvg ahus_qsp_model.dot -o ahus_qsp_model.svg
dot -Tpng -Gdpi=150 ahus_qsp_model.dot -o ahus_qsp_model.png
```

```r
source("ahus_mrgsolve_model.R")
# one patient: CFH variant, infection trigger, eculizumab from day 10
o <- ahus_run(ahus_params("CFH"), ecu = ahus_ecu_regimen(10, 26), days = 365)

# emulate the adult eculizumab trial
pop <- ahus_trial_pop("FAKH16")
e   <- ahus_endpoints(ahus_run_trial(pop, drug = "ecu", weeks = 26))
mean(e$ctma)   # complete TMA response rate
```

## Scenarios

1. Natural history (untreated CFH aHUS) · 2. Plasma exchange only (8 weeks) ·
3. Eculizumab from day 10 · 4. Ravulizumab from day 10 · 5. Iptacopan 200 mg bd ·
6. Eculizumab started 28 days later · 7. Eculizumab stopped at 6 months (CFH) ·
8. Eculizumab stopped at 6 months (no rare variant)

## Calibration

76 of 78 checks pass: 24/25 fitted, 39/40 held-out, 9/9 structural, 4/4
falsifiers. Trials emulated: Legendre 2013 (C08-002/003), Fakhouri 2016,
Greenbaum 2016, Licht 2015, Rondeau 2020, Ariceta 2021, Fakhouri 2017 and 2021,
with natural history from Noris 2010 and Fremeaux-Bacchi 2013 and PK/PD from
Volokhina 2017, Ter Avest 2023, Le Tilly 2024 and Baltcheva 2026. The two
remaining misses and the model's assumptions are listed in §5 of the validation
report.

---

**This model is a research and teaching artefact. It is not validated for
clinical use and must not be used to make decisions about any patient.**
