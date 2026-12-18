# Duchenne Muscular Dystrophy (DMD) — QSP Model

**뒤시엔 근이영양증 정량적 시스템 약리학 모델**

---

## Disease Overview

| Feature | Details |
|---------|---------|
| **Full name** | Duchenne Muscular Dystrophy (DMD) |
| **OMIM** | #310200 |
| **Gene** | DMD (Xp21.2), largest human gene (2.4 Mb, 79 exons) |
| **Protein** | Dystrophin (427 kDa, rod-shaped cytoskeletal anchor) |
| **Inheritance** | X-linked recessive |
| **Prevalence** | ~1:3,500–5,000 live male births |
| **Onset** | Early childhood (2–5 years) |
| **LoA** | Median ~12yr untreated; ~15yr with corticosteroids |
| **Life expectancy** | Historically ~20s; now ≥30–40yr with modern care |

---

## Pathophysiology Summary

```
DMD gene mutation (frameshift/deletion)
        ↓
Dystrophin absent (<0.1% of normal)
        ↓
DAPC complex destabilized (sarcoglycans, dystroglycan, nNOS lost)
        ↓
Sarcolemmal fragility → microtears during contraction
        ↓
Ca²⁺ overload → calpain activation → necrosis
        ↓
ROS ↑ → DAMP release → TLR4 → NF-κB → M1 inflammation
        ↓
M2 macrophage TGF-β → myofibroblast → fibrosis ↑
        ↓
FAP fat infiltration + satellite cell exhaustion
        ↓
Progressive muscle function loss → LoA → respiratory failure
```

---

## Mechanistic Map

[![DMD QSP Mechanistic Map](dmd_qsp_model.png)](dmd_qsp_model.svg)

*12 subgraph clusters · 213 nodes · 257 edges · 35 inhibitory edges drawn with tee arrowheads · legend included*

> The 2026-12-18 validation found that the map had used `arrowhead=tee` **zero** times: every
> inhibition, including every drug action, was drawn as an ordinary activation arrow. All 35 are
> now drawn correctly and a legend explains the edge semantics.

### Cluster Summary

| # | Cluster | Key Components |
|---|---------|---------------|
| 1 | Genetic Basis | DMD gene, 79 exons, deletion/nonsense/frameshift mutations, reading frame rule |
| 2 | DAPC Complex | Dystroglycan, sarcoglycans, syntrophins, nNOS, laminin-211 |
| 3 | Membrane Pathology | Sarcolemmal fragility, TRPC channels, Ca²⁺ influx, calpain activation |
| 4 | Oxidative Stress | ROS, mitochondrial dysfunction, Nrf2 antioxidant pathway |
| 5 | Inflammation | NF-κB, M1/M2 macrophages, TNF-α, IL-1β, IL-6, complement |
| 6 | Fibrosis | TGF-β1/Smad, CTGF, myofibroblasts, FAPs, collagen I/III |
| 7 | Regeneration | Satellite cells, Pax7/MyoD/myogenin, myostatin, IGF-1 |
| 8 | Corticosteroids | Deflazacort, prednisone, vamorolone, GR signaling, ADR profile |
| 9 | Exon-Skipping & Gene Therapy | Eteplirsen, golodirsen, casimersen, Elevidys (AAVrh74) |
| 10 | Novel Therapies | Givinostat, pamrevlumab, CRISPR, base editing, myostatin inhibitors |
| 11 | Clinical Endpoints | 6MWD, NSAA, FVC%, LVEF, CK, LoA, quality of life |
| 12 | Organ Systems | Cardiac, respiratory, GI, CNS (Dp71), bone |

*(The genetic-basis and DAPC content share a cluster, so the file contains 12 `subgraph cluster` blocks covering the 13 themes above.)*

---

## mrgsolve ODE Model

**File:** `dmd_mrgsolve_model.R` — **v2.0 (2026-12-18 rebuild)**

> v1.0 did not compile and, once patched, diverged within four simulated days.
> See [`dmd_validation_report.md`](dmd_validation_report.md) for the full account.

### Model Architecture — 29 ODE compartments

| Layer | Compartments |
|-------|-------------|
| **Glucocorticoid PK** | `GC_D`, `GC_C`, `GC_P`, `GC_B` (receptor-transduction biophase) |
| **Exon-skipping PMO PK** | `ASO_C`, `ASO_P`, `ASO_M` (myonuclear pool) |
| **AAV gene therapy** | `AAV_C`, `AAV_M` |
| **Add-on drugs** | `GIV_D`, `GIV_C` (givinostat), `IDB_D`, `IDB_C` (idebenone) |
| **Dystrophin** | `DYS_S` (exon-skipped), `DYS_M` (micro-dystrophin) |
| **Damage cascade** | `CAI`, `ROS`, `NFKB`, `M1`, `M2`, `TGFB` |
| **Tissue replacement** | `FIB`, `FAT`, `SC` |
| **Muscle mass** | `MUSL` (limb), `MUSR` (respiratory), `MUSH` (cardiac) |
| **Treatment burden** | `GCAUC`, `BWX` (glucocorticoid-induced excess weight) |
| **Total** | **29 ODE compartments, 110 parameters** |

Time runs in hours but every simulation is on an **age axis** (default age 2 → 25 years).

### Three structural rules

1. **The healthy boy is an exact fixed point.** With dystrophin at 100 % of normal, the maximum
   relative drift of the 12 disease states over 20 simulated years is 4 × 10⁻⁴. Initial conditions
   are computed from the rate constants, not typed in.
2. **No clinical endpoint is its own ODE.** 6MWD, NSAA, 4-stair climb, time-to-stand, FVC %p,
   PEF %p, LVEF and serum CK are algebraic read-outs of the three muscle-mass states in `$TABLE`,
   so a drug cannot move an endpoint without moving muscle.
3. **Every fraction is bounded by construction** — production terms carry `(1 − x)`, loss terms
   carry `x`.

### Twelve named scenarios

| # | Scenario |
|---|----------|
| 1 | Natural history, no treatment |
| 2 | Prednisone 0.75 mg/kg/d from age 5 |
| 3 | Deflazacort 0.9 mg/kg/d from age 5 |
| 4 | Vamorolone 6 mg/kg/d from age 5 |
| 5 | Intermittent prednisone, 10 days on / 10 off |
| 6 | Late deflazacort start (age 8) |
| 7 | Deflazacort + eteplirsen 30 mg/kg/wk |
| 8 | Deflazacort + viltolarsen 80 mg/kg/wk |
| 9 | Deflazacort + givinostat 53 mg BID |
| 10 | Deflazacort + idebenone 300 mg TID |
| 11 | Deflazacort + delandistrogene moxeparvovec 1.33×10¹⁴ vg/kg at age 5 |
| 12 | Deflazacort + gene therapy + givinostat |

### Calibration — 72 of 73 checks pass

`Rscript dmd_calibration_checks.R` recomputes every anchor and writes
`dmd_calibration_results.csv`. **46 of the 73 checks were not used to fit any parameter**;
45 of those pass. The one failing check (idebenone's DELOS respiratory benefit) is left failing
rather than widened.

| Source | Endpoint | Published | Model |
|--------|----------|-----------|-------|
| McDonald 2018 (CINRG DNHS) | age at loss of ambulation, untreated | 10.0 y | 10.30 y |
| McDonald 2018 (CINRG DNHS) | age at loss of ambulation, daily deflazacort | 14.5 y | 13.79 y |
| Bello 2015 / McDonald 2018 | age at loss of ambulation, daily prednisone | 12.4–13.9 y | 13.31 y |
| Mendell 2016 Ann Neurol | eteplirsen dystrophin, week 180 | 0.93 % | 0.98 % |
| Frank 2020 Neurology | golodirsen dystrophin, week 48 | 1.02 % | 1.07 % |
| Wagner 2021 / ESSENCE | casimersen dystrophin, week 48 | 1.74 % | 1.79 % |
| Clemens 2020 JAMA Neurol | viltolarsen dystrophin, week 25 | 5.9 % | 5.94 % |
| Mendell 2023 EMBARK | micro-dystrophin, week 12 | 34 % | 33.4 % |
| Desguerre 2009 | endomysial fibrosis, age 5–7 | 15–30 % | 17.7 % |
| Barnard 2018 | MRI thigh fat fraction, age 12 | ~45–60 % | 41.9 % |
| Nigro 1990 | age LVEF first < 55 %, untreated | ~10 y | 10.2 y |
| Griggs 1991 / Mendell 1989 | serum CK on a glucocorticoid vs untreated | 0.3–0.6 | 0.46 |
| Bello 2015 | prednisone-attributable excess weight at age 15 | ~8–12 kg | 10.6 kg |

## Shiny App

**File:** `dmd_shiny_app.R` — **v2.0**

The app `source()`s `dmd_mrgsolve_model.R`. It does **not** carry its own copy of the model.
(In v1.0 the app embedded a second, different model in which `dxdt_DYS = 0` and AAV was left out
of total dystrophin, so the gene-therapy controls produced no dystrophin at all.)

### 8 Tabs

| Tab | Content |
|-----|---------|
| **1. Patient & regimen** | Genotype, glucocorticoid, PMO, gene therapy, add-ons; 8 KPI tiles; muscle mass by compartment |
| **2. Pharmacokinetics** | Glucocorticoid profile zoomed to one week, PMO / givinostat / idebenone concentrations, exposure table |
| **3. Dystrophin & membrane** | Measured vs functional dystrophin, sarcolemmal protection, calcium, necrosis flux |
| **4. Inflammation** | ROS, NF-κB, M1, M2, TGF-β1, each against the untreated comparator |
| **5. Fibro-fatty replacement** | Fibrosis and fat fractions, satellite-cell pool, mechanical overload |
| **6. Clinical endpoints** | 6MWD, NSAA, FVC %p, LVEF, CK, 4-stair climb, plus a table by age |
| **7. Scenario comparison** | All 12 named regimens overlaid, with the summary table |
| **8. Model & calibration** | Model structure and the full calibration results table |

```r
# Launch the Shiny app
shiny::runApp("dmd_shiny_app.R")

# Headless render test (96/96 forced renders pass)
Rscript dmd_shiny_test.R
```

All 8 tabs render in headless Chromium with 0 output errors and 0 JavaScript errors.

## References

**File:** `dmd_references.md` — **61** PubMed-linked references, every one verified against the
live PubMed record (`python3 -I ../scripts/validate_refs.py dmd_references.md` → `61/61`).

> The 2026-12-18 validation found that **35 of the original 57 were wrong**. PMIDs resolved to a
> forensic DNA data-bank paper, a yeast-chromatin Bayesian analysis and a study of acoustic waves
> in the human skull, among others; three entries in the QSP/modelling section cited papers that do
> not exist; and a recurring set of invented surnames had been spliced into 13 otherwise real
> author lists. Every entry has been re-verified.

---

## Approved & Late-Stage Drugs (2024)

| Drug | Class | Target | Approval | Patients |
|------|-------|--------|----------|---------|
| Deflazacort (Emflaza®) | Corticosteroid | GR, NF-κB | FDA 2017 | All DMD ≥2yr |
| Vamorolone (Agamree®) | Dissociative steroid | GR (selective) | FDA 2023 | ≥2yr |
| Eteplirsen (Exondys 51®) | PMO ASO | Exon 51 splicing | FDA 2016 | ~13% (exon 51 skip) |
| Golodirsen (Vyondys 53®) | PMO ASO | Exon 53 splicing | FDA 2019 | ~8% (exon 53 skip) |
| Viltolarsen (Viltepso®) | PMO ASO | Exon 53 splicing | FDA 2020 | ~8% (exon 53 skip) |
| Casimersen (Amondys 45®) | PMO ASO | Exon 45 splicing | FDA 2021 | ~8% (exon 45 skip) |
| Delandistrogene moxeparvovec (Elevidys®) | AAV gene therapy | Micro-dystrophin | FDA 2023 | 4–5yr (SRP-9001) |
| Givinostat (Duvyzat®) | HDAC inhibitor | HDAC I/II | FDA 2024 | ≥6yr |
| Ataluren (Translarna®) | Read-through | Stop codons (PTC) | EMA 2014 | ~10–15% nonsense |

---

## File Listing

```
duchenne-muscular-dystrophy/
├── README.md                     ← This file
├── dmd_validation_report.md      ← 2026-12-18 validation report
├── dmd_qsp_model.dot             ← Graphviz mechanistic map source
├── dmd_qsp_model.svg             ← SVG map (213 nodes, 257 edges)
├── dmd_qsp_model.png             ← 150 dpi PNG
├── dmd_mrgsolve_model.R          ← 29-compartment ODE model + 12 scenarios
├── dmd_calibration_checks.R      ← 73-check calibration suite
├── dmd_calibration_results.csv   ← its output
├── dmd_shiny_app.R               ← 8-tab Shiny dashboard (sources the model)
├── dmd_shiny_test.R              ← headless render test, 96/96
└── dmd_references.md             ← 61 verified PubMed references
```

---

*Model version: **v2.0** | Created 2026-06-25 · rebuilt and validated 2026-12-18 | Part of the QSP Disease Model Library*

*Validation: [`dmd_validation_report.md`](dmd_validation_report.md) — 72/73 calibration checks (46 independent of fitting), 96/96 Shiny renders, 61/61 references.*
