# Diabetic Nephropathy (DN) — QSP Model

> **당뇨병성 신병증 (Diabetic Nephropathy)** | ICD-10: N08, E11.21  
> 제2형 당뇨병의 가장 흔한 미세혈관 합병증으로, 전 세계 말기 신부전(ESKD)의 주요 원인

---

## Overview

Diabetic Nephropathy (DN) affects ~40% of patients with type 2 diabetes and is the leading cause of end-stage kidney disease (ESKD) worldwide. The pathophysiology involves multiple converging pathways:

| Pathway | Key Mediators | Outcome |
|---------|--------------|---------|
| **Hemodynamic** | AngII, RAAS, intraglomerular pressure ↑ | GBM damage, hyperfiltration |
| **Metabolic** | AGE, PKC-β, polyol, hexosamine | Oxidative stress, endothelial dysfunction |
| **Fibrotic** | TGF-β1, Smad2/3, CTGF, ECM | Glomerulosclerosis, tubulointerstitial fibrosis |
| **Inflammatory** | NF-κB, TNF-α, IL-1β, MCP-1, NLRP3 | Macrophage infiltration, cytokine amplification |
| **Podocyte** | Nephrin, Podocin, slit diaphragm disruption | Albuminuria, proteinuria |
| **Tubular** | SGLT2, tubular hypoxia, EMT | GFR decline, interstitial fibrosis |

---

## Mechanistic Map

[![DN QSP Mechanistic Map](dn_qsp_model.png)](dn_qsp_model.svg)

*Click image to open full SVG. 159 nodes, 10 subclusters, complete drug PK/PD pathways.*

**Subclusters in the map:**
1. Hyperglycemia & Glucose Metabolism
2. AGE/RAGE Axis & Oxidative Stress
3. Renal Hemodynamics & RAAS
4. TGF-β Signaling & Glomerulosclerosis
5. Renal Inflammation
6. Podocyte Pathobiology & Glomerular Barrier
7. Tubular Compartment & CKD Progression
8. Drug PK/PD Mechanisms (4 drug classes)
9. Clinical Endpoints & Biomarkers
10. Legend — the 25 ODE state variables carried by the mrgsolve model

The GLP-1 receptor agonist branch is drawn with dashed outlines: it is mapped
for completeness but is **not** implemented in the ODE model.

---

## Files

| File | Description |
|------|-------------|
| [`dn_qsp_model.dot`](dn_qsp_model.dot) | Graphviz mechanistic map source |
| [`dn_qsp_model.svg`](dn_qsp_model.svg) | Vector graphic (interactive) |
| [`dn_qsp_model.png`](dn_qsp_model.png) | Rasterized thumbnail (150 dpi) |
| [`dn_mrgsolve_model.R`](dn_mrgsolve_model.R) | mrgsolve ODE model + simulation |
| [`dn_shiny_app.R`](dn_shiny_app.R) | Interactive Shiny dashboard |
| [`dn_references.md`](dn_references.md) | 45 PubMed-linked references (all verified 2026-12-17) |
| [`dn_reference_check.py`](dn_reference_check.py) | Independent pure-Python RK4 re-implementation used to cross-check the mrgsolve build |
| [`dn_validation_report.md`](dn_validation_report.md) | Validation report for v1.1 |

---

## mrgsolve Model Specifications

### Compartments (25 ODEs)

| # | Compartment | Units | Description |
|---|-------------|-------|-------------|
| 1–2 | GI_acei, CENT_acei | mg | ACEi (enalapril → enalaprilat) PK |
| 3–4 | GI_arb, CENT_arb | mg | ARB (losartan → EXP3174) PK |
| 5–6 | GI_sglt2, CENT_sglt2 | mg | SGLT2i (empagliflozin) PK |
| 7–8 | GI_fine, CENT_fine | mg | Finerenone PK |
| 9–12 | CE_acei, CE_arb, CE_sglt2, CE_fine | mg | Effect-site compartments (receptor-occupancy lag) |
| 13 | BG | mmol/L | Blood glucose |
| 14 | HbA1c | % | Glycated haemoglobin (lagged behind BG) |
| 15 | AGE_cmpt | AU | AGE accumulation |
| 16 | AngII_cmpt | AU | Angiotensin II |
| 17 | TGF_cmpt | AU | TGF-β (fibrosis driver) |
| 18 | ROS_cmpt | AU | Oxidative stress |
| 19 | ECM_cmpt | AU | ECM / glomerulosclerosis |
| 20 | Pod_cmpt | AU | Podocyte density (1 = intact, floor 0.20) |
| 21 | UACR_cmpt | mg/g | Urinary albumin-creatinine ratio |
| 22 | Tub_cmpt | AU | Tubular integrity (bounded 0–1) |
| 23 | Fib_cmpt | fraction | Cortical interstitial fibrosis (bounded 0–1) |
| 24 | GFR_cmpt | mL/min/1.73m² | Structural eGFR (nephron mass) |
| 25 | K_cmpt | mmol/L | Serum potassium |

All rates are **per day**; dosing intervals are 0.5 d (BID) or 1 d (QD).

Measured eGFR is `GFR_cmpt` minus an algebraic, fully reversible acute
haemodynamic dip, which is what produces the classic dip-then-benefit curve of
RAAS and SGLT2 blockade. The three drug classes act on one shared mechanism, so
their dips combine sub-additively rather than by addition.

### Drug PK/PD

PK is one depot plus one central compartment per agent, fitted to the published
half-life and AUC, followed by an effect-site compartment and an Emax model.

| Drug | t½ (model) | t½ (observed) | Emax | EC50 | Target |
|------|-----------|---------------|------|------|--------|
| ACEi — enalapril 10 mg BID | 11.1 h | 11 h (enalaprilat) | 0.95 | 1.5 ng/mL | ACE → ↓AngII |
| ARB — losartan 100 mg QD | 6.9 h | 6–9 h (EXP3174) | 0.90 | 25 ng/mL | AT1R blockade |
| SGLT2i — empagliflozin 25 mg QD | 12.4 h | 12.4 h | 0.90 | 30 ng/mL | SGLT2 → glucosuria, ↓tubular O₂ demand |
| Finerenone 20 mg QD | 2.5 h | 2–3 h | 0.88 | 18 ng/mL | MR → ↓fibrosis, ↑K⁺ |

An ACE inhibitor lowers circulating AngII down to a chymase-dependent escape
floor; an ARB blocks the receptor and *raises* circulating AngII. The model
therefore carries an AT1 signal, `AngII × (1 − E_arb)`, rather than a single
combined RAAS-blockade term.

### Treatment Scenarios

| ID | Regimen | Inspired by |
|----|---------|-------------|
| S0 | No treatment (natural history) | — |
| S1 | ACEi monotherapy | Lewis 1993 NEJM |
| S2 | ARB monotherapy | RENAAL / IDNT 2001 |
| S3 | SGLT2i monotherapy | CREDENCE / DAPA-CKD |
| S4 | ACEi + SGLT2i | EMPA-REG + CREDENCE combined analysis |
| S5 | SGLT2i + Finerenone | CONFIDENCE trial 2023 |
| S6 | ACEi + SGLT2i + Finerenone | Emerging triple combination |

---

## Calibration — modelled vs observed

Fitted on a 3-year horizon; chronic slope is fitted from day 90, the convention
used by CREDENCE, DAPA-CKD and FIDELIO-DKD.

| Endpoint | Observed | Model | Source |
|----------|----------|-------|--------|
| Untreated chronic eGFR slope | −4 to −6 mL/min/yr | −4.69 | RENAAL / IDNT placebo arms |
| ACEi slope benefit | +0.8 to +1.3 | +1.33 | Lewis 1993, IDNT |
| ARB slope benefit | +0.8 to +1.3 | +1.20 | RENAAL |
| SGLT2i slope benefit | +1.5 to +1.7 | +1.59 | CREDENCE, DAPA-CKD |
| Finerenone slope benefit (on SGLT2i) | +0.6 | +0.90 | FIDELIO-DKD |
| ACEi UACR reduction at 6 mo | −30 to −35 % | −33.7 % | Lewis 1993 |
| ARB UACR reduction at 6 mo | −35 % | −30.4 % | RENAAL |
| SGLT2i UACR reduction at 6 mo | −31 % | −29.8 % | CREDENCE |
| Finerenone incremental UACR reduction | −31 % | −31.1 % | FIDELIO-DKD |
| Acute haemodynamic eGFR dip | −2 to −4 mL/min | −2.1 to −2.8 | CREDENCE, FIDELIO-DKD |
| Empagliflozin HbA1c change | −0.7 % | −0.67 % | EMPA-REG |
| Finerenone serum K⁺ change | +0.23 mmol/L | +0.17 to +0.34 | FIDELIO-DKD |

### Cross-implementation check

`dn_reference_check.py` re-implements the same ODE system from scratch in pure
Python with a fixed-step RK4 integrator. The mrgsolve (LSODA) build and the
Python reference agree on every reported endpoint to the printed precision, and
halving the RK4 step changes nothing by more than 0.0001 %.

---

## Shiny App Features (8 Tabs)

| Tab | Content |
|-----|---------|
| **1. Patient Profile** | Demographics, baseline eGFR/UACR/HbA1c/SBP/K⁺, KDIGO G×A staging and risk, drug dose inputs |
| **2. Drug PK** | Plasma and effect-site concentration-time profiles, steady-state exposure table, % target inhibition |
| **3. PD / Biomarkers** | AT1 signal, TGF-β, ROS, ECM, podocyte density, interstitial fibrosis |
| **4. Clinical Endpoints** | eGFR, UACR, CKD stage, intraglomerular pressure |
| **5. Scenario Comparison** | Endpoint table with forest plots, downloadable CSV |
| **6. GFR Slope & ESKD** | Chronic slope fitted from day 90, time to eGFR < 15 |
| **7. Safety** | Serum potassium against the 5.5 mmol/L threshold, blood pressure, HbA1c |
| **8. Model & Calibration** | Compartment list, trial anchors, stated limitations |

The app does **not** carry its own copy of the model: it reads the mrgsolve code
out of `dn_mrgsolve_model.R` at startup, so the dashboard and the model cannot
drift apart.

### Running the Shiny App

```r
# Install dependencies
install.packages(c("shiny","shinydashboard","mrgsolve","dplyr",
                   "ggplot2","tidyr","DT","plotly","scales"))

# Launch
shiny::runApp("dn_shiny_app.R")
```

---

## Running the mrgsolve Simulation

```r
# Install mrgsolve
install.packages(c("mrgsolve", "dplyr", "ggplot2", "patchwork"))

# Source and run
source("dn_mrgsolve_model.R")
# Produces:
# - 3-year multi-scenario simulation (S0-S6)
# - 2-year outcome summary and chronic eGFR slope tables
# - UACR response at 6 months vs the untreated arm
# - Structural-invariant checks (bounds on every state)
# - A late-start analysis (2 y untreated, then triple therapy)
# - dn_scenarios.png and dn_pk_profiles.png
```

The independent Python reference runs with no third-party packages:

```bash
python3 -I dn_reference_check.py
```

---

## Disease Highlights

- **Prevalence**: ~40% of T2DM patients develop DN; ~100,000 new ESKD cases/year in the US attributable to DN
- **CKD Classification**: KDIGO G1-G5 × A1-A3 (eGFR × UACR matrix)
- **Breakthrough**: SGLT2 inhibitors reduce ESKD risk by ~30-40% independent of glycemic control
- **Novel MRA**: Finerenone (non-steroidal) provides renal and CV protection with lower hyperkalemia risk than spironolactone
- **Biomarker milestones**: UACR >300 mg/g = high risk; eGFR <30 = CKD G4; eGFR <15 = ESKD

---

## Known limitations

- One central PK compartment per agent, fitted to published half-life and AUC;
  simulated Cmax is therefore below the observed multi-phasic Cmax for
  empagliflozin and finerenone.
- No hard clinical outcomes (kidney failure, death) and no competing risks.
- A single deterministic average patient: no inter-individual variability, no
  virtual population, no residual error.
- Hyperkalaemia is a shift in mean serum potassium, not a probability of a
  discontinuation event.
- GLP-1 receptor agonists are on the map but not in the ODE model.

---

*Model built by Claude Code Routine (CCR) | v1.0 2026-06-24 | rebuilt and
validated as v1.1 on 2026-12-17 — see
[`dn_validation_report.md`](dn_validation_report.md)*
