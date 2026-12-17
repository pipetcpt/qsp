# Cytokine Release Syndrome (CRS) — QSP Model

[![Model](https://img.shields.io/badge/QSP-CRS-red)](.) [![Framework](https://img.shields.io/badge/mrgsolve-ODE-blue)](.) [![Shiny](https://img.shields.io/badge/Shiny-Dashboard-orange)](.)

---

## Disease Overview

**Cytokine Release Syndrome (CRS)** is a life-threatening hyperinflammatory syndrome triggered by immune effector cell therapies, characterized by:

- **Massive T cell and macrophage activation** following CAR-T cell infusion or bispecific antibody administration
- **IL-6 cytokine storm** — the central driver of fever, hypotension, and hypoxia
- **Macrophage amplification loop** — IFN-γ and GM-CSF activate macrophages → IL-6 ↑↑ → further endothelial damage
- **Multi-organ involvement** — cardiovascular (Takotsubo cardiomyopathy), hepatic, renal, coagulopathy
- **ICANS** (Immune Effector Cell-Associated Neurotoxicity Syndrome) — BBB disruption, cerebral edema

CRS occurs in **50-90% of CD19 CAR-T patients** (grade ≥ 2 in 20-30%) and **virtually all bispecific antibody patients** (grade 1-2 most common). Mortality from severe CRS/ICANS has declined from >10% to <3% with modern management.

---

## Subtypes & Triggers

| Type | Typical Trigger | Onset | CRS Grade |
|------|----------------|-------|-----------|
| **CD19 CAR-T (CD28 costim.)** | ALL, DLBCL | Day 1-5 | Grade 2-4 |
| **CD19 CAR-T (4-1BB costim.)** | ALL, DLBCL | Day 2-7 | Grade 1-3 (milder) |
| **BCMA CAR-T** | Multiple Myeloma | Day 1-7 | Grade 1-3 |
| **Bispecific Ab (CD3×CD19)** | Blinatumomab | Hours | Grade 1-2 (cyclical) |
| **BCMA Bispecific Ab** | MM | Day 1-3 | Grade 1-3 |

---

## Mechanistic Map

[![CRS QSP Mechanistic Map](crs_qsp_model.png)](crs_qsp_model.svg)

> Click image to open high-resolution SVG. Contains **11 clusters, 121 nodes, 179 edges** covering:
> immunotherapy trigger, T cell activation/expansion, T cell–derived cytokines,
> macrophage/myeloid activation, IL-6/JAK-STAT signaling network,
> endothelial/vascular response, ASTCT CRS grading, ICANS neurotoxicity,
> drug PK/PD (tocilizumab, siltuximab, DEX, ruxolitinib, anakinra), clinical outcomes,
> and a cluster mapping the map onto the 35 ODE states of `crs_mrgsolve_model.R`.

---

## Model Files

| File | Description |
|------|-------------|
| [`crs_qsp_model.dot`](crs_qsp_model.dot) | Graphviz source (11 clusters, 121 nodes, 179 edges) |
| [`crs_qsp_model.svg`](crs_qsp_model.svg) | High-resolution vector image |
| [`crs_qsp_model.png`](crs_qsp_model.png) | 150 dpi raster image |
| [`crs_mrgsolve_model.R`](crs_mrgsolve_model.R) | mrgsolve ODE model (35 states), 7 management scenarios, virtual population |
| [`crs_checks.R`](crs_checks.R) | 88-check validation suite against published numbers |
| [`crs_check_results.csv`](crs_check_results.csv) | Latest check-suite output |
| [`crs_shiny_app.R`](crs_shiny_app.R) | 9-tab interactive Shiny dashboard (sources the model file) |
| [`crs_validation_report.md`](crs_validation_report.md) | 2026-12-17 validation report |
| [`crs_references.md`](crs_references.md) | PubMed-verified references |

---

## mrgsolve ODE Model (v2, rebuilt 2026-12-17)

**35 ODE states.** Every disease state is written as a deviation from an
explicit baseline, so with no CAR-T product infused the whole system is an
**exact fixed point** (drift < 1e-8 over 60 days, asserted by
`check_steady_state()`). Every PK compartment holds an **amount in mg**;
concentrations are formed as amount/volume.

| Group | States |
|-------|--------|
| CAR-T / target (5) | `CART_E` effector, `CART_M` memory, `CART_X` exhausted, `TUMOR` burden index, `BCELL` normal CD19+ B cells |
| Cytokines (8) | `IFNG`, `IL2`, `GMCSF`, `IL6`, `IL1B`, `TNFA`, `IL10`, `SIL2R` |
| Myeloid / endothelium (4) | `MAC`, `ENDO`, `VLEAK`, `BBB` |
| Acute phase / physiology (8) | `CRP`, `FERR`, `FIB`, `TEMP`, `MAP`, `HYPOX`, `ORGAN`, `HAZ` |
| Glucocorticoid signal (1) | `GRX` — occupied receptor, lags concentration (genomic action) |
| Drug PK, amounts in mg (9) | `TOCI_C`/`TOCI_P`, `SILT_C`, `DEX_C`, `RUX_D`/`RUX_C`/`RUX_P`, `ANA_D`/`ANA_C` |

**The ASTCT grade is not a free parameter.** Core temperature, mean arterial
pressure and oxygen requirement are themselves ODE states, and the 2019
consensus grade is read off them exactly as a clinician would. The
leak-to-blood-pressure map is a Hill function with n = 3, so the patient is
compensated until the drive crosses a threshold and then decompensates.

**Three mechanisms the model gets right that v1 did not:**

1. **Serum IL-6 rises after tocilizumab.** IL-6 elimination has an
   IL-6R-mediated arm that tocilizumab blocks, so blockade raises the measured
   concentration while lowering the signal (Nishimoto 2008 Blood 112:3959).
2. **Tocilizumab is not an off-switch.** The endothelium is driven by IL-1 beta
   and TNF-alpha as well as IL-6, and IL-6R blockade does not touch those arms,
   so a minority of patients still progress on it.
3. **Anakinra does not lower serum IL-1 beta.** Receptor antagonism blocks the
   signal, not the ligand.

**7 management scenarios:**

| Scenario | Regimen |
|----------|---------|
| Supportive care only | natural history |
| Tocilizumab (grade 2) | 8 mg/kg IV, repeated at 12 h |
| Tocilizumab + dexamethasone (grade 3) | + 10 mg q6h x 4 d |
| Ruxolitinib + dexamethasone (refractory) | toci + 20 mg dex q6h + 10 mg rux BID |
| Anakinra + dexamethasone (IEC-HS) | toci + dex + 100 mg anakinra q12h |
| Siltuximab (tocilizumab-refractory) | 11 mg/kg IV + dex |
| Early pre-emptive tocilizumab (day 1) | 8 mg/kg on day 1 |

**Virtual population.** `crs_population()` puts variability on tumour burden,
engraftment, expansion capacity and the myeloid activation threshold and applies
tocilizumab as soon as grade 2 is reached (6 h recognise-order-infuse delay) —
the way ZUMA-1 was managed. Four parameters were tuned so the cohort matches the
any-CRS, grade >= 3, tocilizumab-use and neurotoxicity rates; the remaining rows
were not fitted.

| Endpoint | Model | ZUMA-1 (Neelapu 2017) |
|---|---|---|
| Any-grade CRS | 95% | 93% |
| ASTCT grade >= 3 | 7% | 13% |
| ASTCT grade 4 | 0% | 3% |
| Median onset | day 2.9 | day 2 |
| Median duration | 10.0 d | 8 d |
| Tocilizumab given | 66% | 43% |
| Any neurologic event | 63% | 64% |
| Neurologic grade >= 3 | 25% | 28% |
| CRS-attributable death | 0% | 1% |

---

## Validation

```bash
Rscript crs_checks.R      # 88/88 checks pass (36 fitted, 52 held out)
```

See [`crs_validation_report.md`](crs_validation_report.md) for what was wrong
with v1 and how v2 was built and tested.

---

## Shiny Dashboard (9 Tabs)

1. **Patient profile** — KPI tiles, ASTCT grade timeline, summary table
2. **CAR-T and tumour** — effector/total CAR-T, tumour burden, B-cell aplasia
3. **Cytokines** — eight cytokines on log axes plus myeloid activation
4. **ASTCT physiology** — temperature, MAP, oxygen requirement, grade strip
5. **Biomarkers** — CRP, ferritin, fibrinogen, sIL-2R, capillary leak, BBB
6. **Drug PK and target engagement** — all five agents plus fractional occupancy
7. **Scenario comparison** — any subset of the 7 scenarios side by side
8. **Virtual population** — cohort rates against the ZUMA-1 column
9. **Model and validation** — model structure and the full check table

The app **sources `crs_mrgsolve_model.R`**; it does not carry its own copy of
the model (v1 did, and the two copies had drifted apart).

**Run the Shiny app:**
```r
install.packages(c("shiny", "mrgsolve"))
shiny::runApp("crs_shiny_app.R")
```

---

## CRS Pathophysiology

```
CAR-T Infusion / Bispecific Ab Administration (Day 0)
         |
         v
Antigen Recognition → CAR-T Activation → IL-2 (autocrine), IFN-γ↑↑, GM-CSF↑
         |                                                     |
         v                                                     v
T Cell Expansion (peak Day 7-14)                    IFN-γ + GM-CSF →
(CD28: faster/severe)                               Macrophage M1 Activation
(4-1BB: slower/milder)                              (JAK1-STAT1 pathway)
                                                              |
                                                              v
                                                    IL-6↑↑↑ (main CRS driver)
                                                    IL-1β↑ (NLRP3 inflammasome)
                                                    TNF-α↑
                                                              |
                    ┌─────────────────────────────────────────┤
                    │                                         │
                    v                                         v
         IL-6 → Endothelial Activation              IL-1β + IL-6 → Fever
         → NO↑ → Vasodilation → HYPOTENSION         (hypothalamus PGE2)
         → VEGF/ANG2 → Vascular Leak → HYPOXIA
                    │
                    v
         BBB disruption → CNS macrophage activation
         → ICANS (encephalopathy, seizures)
                    │
                    v
         ASTCT CRS Grade 1→2→3→4
         (Fever → Hypotension/Hypoxia → Vasopressors → Vent/ECMO)

TREATMENT:
Tocilizumab → IL-6R blockade (gp130 + sIL-6R trans-signaling)  [Grade ≥2 CRS]
Siltuximab  → Direct IL-6 neutralization                        [Alternative]
DEX         → NF-κB inhibition → ↓IL-6, TNF, IFN-γ + BBB       [All ICANS grades]
Ruxolitinib → JAK1/2 inhibition → ↓pSTAT3, ↓pSTAT1             [Refractory]
Anakinra    → IL-1R blockade → ↓NLRP3 pathway                   [MAS-type/pediatric]
```

---

## Drug Target Summary

| Drug | Target | Key Effect in CRS |
|------|--------|------------------|
| **Tocilizumab** | IL-6R (gp130) | First-line CRS; blocks both cis- and trans-IL-6 signaling; FDA-approved |
| **Siltuximab** | Free IL-6 | Neutralizes IL-6 directly; does not reverse already-formed IL-6/sIL-6R complex |
| **Dexamethasone** | GR/NF-κB | Essential for ICANS (stabilizes BBB); suppresses multiple cytokines; used with TOCI |
| **Ruxolitinib** | JAK1/2 | Inhibits downstream IFN-γ/IL-6 signaling; breaks macrophage amplification feedback |
| **Anakinra** | IL-1R | Blocks NLRP3 inflammasome downstream; preferred in MAS overlap / pediatric CRS |

---

## ASTCT CRS Grading (2019 Consensus)

| Grade | Fever | Hypotension | Hypoxia | Treatment |
|-------|-------|-------------|---------|-----------|
| **1** | ≥38°C | None | None | Supportive |
| **2** | ≥38°C | IV fluids | Low-flow O₂ | **Tocilizumab** ± DEX |
| **3** | ≥38°C | 1 vasopressor | High-flow O₂ | **Toci + DEX** |
| **4** | ≥38°C | Multiple vasopressors | Mechanical ventilation / ECMO | **Toci + DEX + Ruxolitinib/Anakinra** |

Note: Any one of fever, hypotension, or hypoxia determines grade.

---

## Predictive Biomarkers for CRS Severity

| Biomarker | Timing | Significance |
|-----------|--------|-------------|
| **IFN-γ** ≥75 pg/mL Day 3 | Early | High specificity for severe CRS |
| **IL-6** >50 pg/mL | Day 2-5 | Best correlate; drives fever and hypotension |
| **CRP** >100 mg/L | Day 3-7 | Accessible clinical biomarker |
| **Ferritin** >2000 ng/mL | Day 5-10 | Macrophage activation; HLH overlap if >10,000 |
| **Fibrinogen** <2 g/L | Day 5+ | DIC risk; high CRS severity |
| **Tumor burden** (pre-infusion) | Pre-CAR-T | Higher → more antigen → more CRS |

---

## References

See [`crs_references.md`](crs_references.md). Every PMID was re-verified against
PubMed on 2026-12-17; 33 of the 55 references in the previous list pointed at an
unrelated paper and were corrected or replaced. Coverage:
- Pivotal CAR-T trials (ZUMA-1, JULIET, TRANSCEND, KymRAH Phase 3)
- Bispecific antibody studies (blinatumomab, teclistamab, glofitamab)
- CRS grading systems (Lee 2014, ASTCT 2019)
- Macrophage biology (Giavridis 2018 Nat Med, Norelli 2018 Nat Med)
- Cytokine biomarkers (Teachey 2016 Cancer Discov)
- Tocilizumab PK/PD
- Ruxolitinib + anakinra for refractory CRS/HLH

---

*Model created: 2026-06-26 · rebuilt and validated 2026-12-17 (v2) | Part of the QSP Disease Model Library*
