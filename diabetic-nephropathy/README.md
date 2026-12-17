# Diabetic Nephropathy (DN) — QSP Model

> **당뇨병성 신병증 (Diabetic Nephropathy / Diabetic Kidney Disease)** | ICD-10: N08, E11.21
> 제2형 당뇨병의 가장 흔한 미세혈관 합병증이며 전 세계 말기 신부전(ESKD)의 가장 큰 원인

**Model version 1.1 (2026-12-17)** — rebuilt and calibrated during the
repository's validation routine. See
[`../validation.md`](../validation.md) entry #129 and
[`dn_validation_report.md`](dn_validation_report.md).

---

## Overview

Diabetic nephropathy affects roughly 40 % of people with type 2 diabetes and is
the leading cause of end-stage kidney disease worldwide. The model couples six
converging pathways:

| Pathway | Key mediators | Outcome in the model |
|---------|---------------|----------------------|
| **Metabolic** | glucose, HbA1c, AGE/RAGE | the slow AGE accumulator is the engine that makes untreated disease progress |
| **Haemodynamic** | AngII, AT1 signal, intraglomerular pressure | drives albuminuria and the acute eGFR dip |
| **Oxidative** | ROS, Nox4 | amplifies TGF-β and podocyte stress |
| **Inflammatory** | MR-sensitive renal inflammation | the route through which finerenone acts |
| **Fibrotic** | TGF-β1 → mesangial ECM, tubulointerstitial fibrosis | sets the structural eGFR slope |
| **Barrier** | podocyte density, slit diaphragm | the irreversible component of albuminuria |

---

## Mechanistic map

[![DN QSP mechanistic map](dn_qsp_model.png)](dn_qsp_model.svg)

*Click the image for the full SVG. 153 nodes, 9 subgraph clusters, four drug
PK/PD branches.*

Clusters: hyperglycaemia and glucose metabolism · AGE/RAGE and oxidative stress ·
renal haemodynamics and RAAS · TGF-β signalling and glomerulosclerosis · renal
inflammation · podocyte pathobiology and the glomerular barrier · tubular
compartment and CKD progression · drug PK/PD · clinical endpoints and
biomarkers.

---

## Files

| File | Description |
|------|-------------|
| [`dn_qsp_model.dot`](dn_qsp_model.dot) | Graphviz source for the mechanistic map |
| [`dn_qsp_model.svg`](dn_qsp_model.svg) | Vector rendering |
| [`dn_qsp_model.png`](dn_qsp_model.png) | 150 dpi raster |
| [`dn_mrgsolve_model.R`](dn_mrgsolve_model.R) | 29-compartment mrgsolve model, 8 scenarios, three diagnostics |
| [`dn_python_reference.py`](dn_python_reference.py) | Independent Python/SciPy implementation used to cross-check the R ODEs |
| [`dn_shiny_app.R`](dn_shiny_app.R) | 7-tab Shiny dashboard (sources the model file — one model, one definition) |
| [`dn_references.md`](dn_references.md) | 49 references, every PMID verified against PubMed |
| [`dn_validation_report.md`](dn_validation_report.md) | What the 2026-12-17 validation found and changed |

---

## Model structure — 29 ODE compartments

| # | Block | Compartments |
|---|-------|--------------|
| 1–12 | Drug PK | gut, central and effect site for ACEi, ARB, SGLT2i, finerenone |
| 13–15 | Metabolic | fasting glucose, HbA1c, AGE |
| 16 | RAAS | angiotensin II activity (AT1 signal is algebraic) |
| 17–19 | Injury signalling | ROS, renal inflammation, TGF-β1 |
| 20–21 | Structure | mesangial ECM, podocyte density |
| 22–24 | Tubulointerstitium | UACR, tubular integrity, interstitial fibrosis |
| 25–26 | Filtration | structural GFR, haemodynamic GFR offset |
| 27–28 | Systemic | systolic BP, serum potassium |
| 29 | Bookkeeping | cumulative treatment exposure |

**eGFR = structural GFR + haemodynamic offset.** Lowering intraglomerular
pressure moves the offset down over two to four weeks (the acute dip) and the
structural slope up (the chronic benefit). That decomposition is what lets one
model reproduce both the CREDENCE dip and the CREDENCE slope.

### Design rules enforced in v1.1

1. Every state is written as turnover (`dX/dt = k·(X_target − X)`) or as an
   explicit accumulator, so the untreated patient sits exactly at its declared
   baseline at *t* = 0. `dn_drift_test()` checks this.
2. The only positive feedback is Brenner single-nephron hyperfiltration, and it
   **saturates**: nephron loss raises P_glo toward a ceiling rather than without
   limit.
3. Albuminuria is log-multiplicative around baseline, so therapy can lower it.
   (In v1.0 it mathematically could not — see below.)
4. Drug-induced falls in P_glo saturate rather than add, so a dual-therapy
   acute dip is not the sum of two single-agent dips.
5. Time unit is days throughout: every rate constant is day⁻¹, BID is `ii = 0.5`
   and QD is `ii = 1`.

---

## Drug PK/PD

| Drug | Species modelled | Regimen | Target | Sustained engagement |
|------|------------------|---------|--------|----------------------|
| ACE inhibitor | enalaprilat (active metabolite) | enalapril 10 mg BID | ACE → ↓AngII (escape capped at 70 %) | ~92 % |
| ARB | EXP3174 (active metabolite) | losartan 100 mg QD | AT1 blockade | ~73 % |
| SGLT2 inhibitor | empagliflozin | 25 mg QD | SGLT2 → glucosuria, restored tubuloglomerular feedback, relief of tubular hypoxia | ~62 % |
| Finerenone | finerenone | 20 mg QD | MR → ↓inflammation, ↓fibrosis, ↓podocyte MR signalling | ~61 % |

Finerenone's plasma half-life is 2.5 h but its effect is modelled through a
slow-k_eo effect compartment, which is the standard explanation for 24-hour MR
blockade from a short-lived drug.

---

## Treatment scenarios

| ID | Regimen | Trial it is matched to |
|----|---------|------------------------|
| S0 | none | RENAAL placebo |
| S1 | ACEi | Lewis 1993 |
| S2 | ARB | RENAAL |
| S3 | SGLT2i alone | — |
| S4 | ACEi + SGLT2i | CREDENCE (SGLT2i on background RASi) |
| S5 | ACEi + finerenone | FIDELIO-DKD (finerenone on background RASi) |
| S6 | ARB + SGLT2i | — |
| S7 | ACEi + SGLT2i + finerenone | CONFIDENCE 2025 |

The combination arms are compared against **S1**, not against the untreated
arm, because CREDENCE, FIDELIO-DKD and CONFIDENCE all randomised on top of
RAAS blockade.

---

## Calibration anchors

`dn_validation()` compares the model against fourteen published endpoints and
prints a pass/fail table. Each is tied to a PMID in
[`dn_references.md`](dn_references.md).

| ID | Endpoint | Target | Source |
|----|----------|--------|--------|
| A1 | untreated eGFR slope | −4.4 mL/min/1.73 m²/yr | RENAAL placebo |
| A2 | losartan UACR at 6 months | −35 % | RENAAL |
| A3 | ACEi UACR at 6 months | −30 to −35 % | Lewis 1993 |
| A4 | SGLT2i-on-RASi UACR vs RASi | −31 % | CREDENCE |
| A5 | SGLT2i-on-RASi acute eGFR dip, week 3 | −3.2 mL/min | CREDENCE |
| A6 | SGLT2i-on-RASi chronic eGFR slope difference | +2.7 mL/min/yr | CREDENCE |
| A7 | finerenone UACR vs RASi alone, month 4 | −31 % | FIDELIO-DKD |
| A8 | finerenone total eGFR slope difference | +0.7 mL/min/yr | FIDELIO-DKD |
| A9 | finerenone serum K⁺ rise | +0.23 mEq/L | FIDELIO-DKD |
| A10 | empagliflozin HbA1c | −0.5 to −0.6 % | EMPA-REG |
| A11 | empagliflozin SBP | −4 mmHg | EMPA-REG |
| A12 | ACEi SBP | −9 to −12 mmHg | RENAAL/IDNT |
| A13 | triple vs RASi alone, UACR at 6 months | −52 % | CONFIDENCE 2025 |
| A14 | losartan eGFR slope difference | +0.7 mL/min/yr | RENAAL |

---

## Shiny dashboard — 7 tabs

| Tab | Content |
|-----|---------|
| 1. Patient profile | baseline eGFR/UACR/glucose/HbA1c/SBP/K⁺, KDIGO staging and risk category, drug doses. Every field is passed to the model. |
| 2. Drug PK | concentration-time curve, steady-state exposure table, target-engagement profile |
| 3. PD / biomarkers | AT1 signal, P_glo, ROS, inflammation, TGF-β, ECM, podocytes, fibrosis |
| 4. Clinical endpoints | eGFR, UACR, SBP, HbA1c, potassium, KDIGO G stage |
| 5. Scenario comparison | endpoint table with CSV download and two forest plots |
| 6. eGFR slope & ESKD | total vs chronic slope, acute dip, projected years to eGFR < 15 |
| 7. Trial anchors | runs `dn_validation()` inside the app |

```r
install.packages(c("shiny","shinydashboard","mrgsolve","dplyr","ggplot2",
                   "tidyr","DT","plotly"))
shiny::runApp("dn_shiny_app.R")
```

---

## Running the model

```r
install.packages(c("mrgsolve","dplyr","ggplot2","tidyr","patchwork"))
source("dn_mrgsolve_model.R")   # runs the diagnostics, anchors, 8 scenarios and figures
```

Cross-check the ODEs against the independent Python implementation:

```bash
DN_RUN=0 Rscript -e 'source("dn_mrgsolve_model.R");
  for (sc in dn_scenarios) write.csv(dn_simulate(sc, 1095, 7),
      paste0("/tmp/dn_R_", sc, ".csv"), row.names = FALSE)'
python3 -I dn_python_reference.py --compare /tmp
```

---

## What the 2026-06 version got wrong

The original model had never been executed. In full:

* It failed three times before reaching the solver — `$INIT` entries were not
  comma-separated, the same 19 compartments were declared in both `$CMT` and
  `$INIT`, and compartments were listed in `$CAPTURE`.
* It called `ev_c()`, which mrgsolve does not export, so every combination
  scenario errored.
* Once patched, the system had **no bounded solution**: a TGF-β → ROS → TGF-β
  loop with net gain +0.19 day⁻¹ sent TGF-β to 4.5 × 10²⁵ AU. The untreated arm
  terminated the solver and every treated arm hit the eGFR floor inside 90 days.
* The time axis mixed hours and days, so the "BID" enalapril regimen dosed once
  every twelve days.
* `dBG/dt` had its fixed point at 53 mmol/L, so glucose climbed away from its
  own stated baseline.
* AngII, TGF-β and ECM had basal steady states of 1.25, 1.33 and 6.7 AU against
  declared baselines of 1.0.
* `UACR_ss` was baseline times one-plus-positive-terms, so **no drug at any dose
  could ever lower albuminuria** — making the stated ACEi −30 % and finerenone
  −31 % targets unreachable by construction.
* The SGLT2 inhibitor entered the GFR equation as an extra decline term, the
  sign opposite to CREDENCE, DAPA-CKD and EMPA-KIDNEY.
* The Shiny app could not start, and carried a second, separately-edited copy of
  the model that had already drifted from the first.
* 20 of the 45 PubMed identifiers pointed at unrelated papers.

Each of these is fixed in v1.1 and recorded in
[`dn_validation_report.md`](dn_validation_report.md).

---

## Disease highlights

- **Prevalence** — about 40 % of people with T2DM develop DN; it is the single
  largest contributor to incident ESKD.
- **Classification** — KDIGO G1–G5 × A1–A3 (eGFR × UACR).
- **SGLT2 inhibitors** reduce kidney-failure risk by 30–40 % largely
  independently of glycaemic control.
- **Finerenone**, a non-steroidal MRA, adds renal and cardiovascular protection
  on top of RAAS blockade with less hyperkalaemia than spironolactone.
- **Combination** — CONFIDENCE (2025) showed finerenone plus empagliflozin
  lowers UACR substantially more than either agent alone.

---

*Model built 2026-06-24 by Claude Code Routine · rebuilt and validated
2026-12-17 (`claude-opus-5-5`).*
