# Metastatic Colorectal Cancer (mCRC) — QSP Model (v2)

> **Validated and rebuilt 2026-12-16** (Claude Code · `claude-opus-5-5`). v1 never compiled: it declared every compartment twice and captured compartments. Once patched, an untreated 35 mm lesion grew to 87 mm in 29 days, FOLFOX went to NaN on day 9, FOLFIRI and cetuximab had no effect, and none of the 40 references had a PubMed ID.
> v2 passes **58/66** checks against de Gramont 2000, Tournigand 2004, MOSAIC, NO16966, CRYSTAL, KEYNOTE-177, CORRECT and seven drug labels. The 8 misses are recorded.
> Details: [`crc_validation_report.md`](crc_validation_report.md).

Colorectal cancer is the third most common cancer worldwide. Most tumours arise through the adenoma–carcinoma sequence (APC → KRAS → SMAD4 → TP53). About 15 % of all tumours, and 4–5 % of metastatic ones, are mismatch-repair deficient (MSI-H) and carry a high neoantigen load. For metastatic disease, standard first-line care is a fluoropyrimidine doublet (FOLFOX or FOLFIRI). Bevacizumab may be added, or cetuximab/panitumumab for RAS-wild-type tumours. MSI-H tumours receive pembrolizumab, and refractory disease receives regorafenib or trifluridine/tipiracil.

| Deliverable | File |
|---|---|
| Mechanistic map | [`crc_qsp_model.dot`](crc_qsp_model.dot) · [SVG](crc_qsp_model.svg) · [PNG 150 dpi](crc_qsp_model.png) (191 nodes, 13 clusters, 47 inhibitory edges) |
| mrgsolve model (v2) | [`crc_mrgsolve_model.R`](crc_mrgsolve_model.R) |
| Validation suite | [`crc_validation.R`](crc_validation.R) → [`crc_validation_output.txt`](crc_validation_output.txt), [`crc_validation_results.csv`](crc_validation_results.csv), [`crc_scenario_summary.csv`](crc_scenario_summary.csv) |
| Shiny dashboard | [`crc_shiny_app.R`](crc_shiny_app.R) (9 tabs) · test: [`crc_shiny_test.R`](crc_shiny_test.R) |
| References | [`crc_references.md`](crc_references.md) (56 verified PMIDs + 7 labels) |

[![CRC QSP map](crc_qsp_model.png)](crc_qsp_model.svg)

## Model (32 ODE states, time in days, doses in mg)

- **Cytotoxic PK (9).**
  - 5-FU: Michaelis–Menten catabolism, plus a thymidylate-synthase effect compartment. The infusion AUC is about 20 mg·h/L.
  - Oxaliplatin: 2-compartment ultrafilterable platinum, plus a Pt-DNA adduct compartment. Fitted to the label Cmax of 0.814 µg/mL and AUC of 4.25 µg·h/mL.
  - Irinotecan: 2-compartment, forming SN-38, plus an SN-38 effect compartment. Fitted to the label values; UGT1A1\*28/\*28 doubles SN-38 AUC.
- **Biologic and TKI PK (7).**
  - Bevacizumab: 2-compartment, with VEGF-A bound at quasi-equilibrium (KD 1.1 nM).
  - Cetuximab: linear plus saturable clearance. Reproduces the label peak and trough.
  - Pembrolizumab: 2-compartment (Ahamadi 2017).
  - Regorafenib: oral 1-compartment.
- **Tumour (6).** Four clones:
  - S, chemo-sensitive.
  - R, chemo-resistant: pre-existing, plus drug-induced acquired resistance.
  - X, anti-EGFR-resistant RAS/EGFR-ECD subclone.
  - I, immune-escape clone with B2M/HLA loss.

  Killed cells pass through two damaged-cell transit stages (Simeoni). RECIST SLD = SLD0 · burden^(1/3), read on 8-weekly scans.
- **Immune (1).** A CD8 effector pool is expanded by PD-1 occupancy × antigenicity (MSI-H ≫ MSS). Memory has a half-life of 60 days.
- **Markers (3).** Total plasma VEGF-A, CEA (t½ 3 d) and ctDNA (t½ 114 min, released by dying cells).
- **Toxicity (6).** The Friberg neutropenia chain (5 states) and a cumulative oxaliplatin neuropathy index.

The untreated tumour grows in balanced exponential/logistic growth. Clone ratios, ANC and effector levels are exact invariants: drift is below 1e-15 over a year.

### Scenarios (typical patient, `crc_scenario_summary.csv`)

| # | Scenario | Best SLD change · BOR · PFS |
|---|---|---|
| S1 | Natural history | PD at month 3.7 |
| S2 | 5-FU/LV (sLV5FU2) | −18 % · SD · 7.4 mo |
| S3 | mFOLFOX6 | −35 % · PR · 7.4 mo (ANC nadir 1.29) |
| S4 | FOLFIRI | −35 % · PR · 7.4 mo |
| S5 | mFOLFOX6 + bevacizumab | −36 % · PR · 9.2 mo |
| S6 / S7 | FOLFIRI + cetuximab, RAS-WT / RAS-mutant | −39 % · PR · 11.0 mo / identical to FOLFIRI |
| S8 | Pembrolizumab, MSI-H | −41 % · PR · not progressed at 2 y |
| S9 | FOLFOX, MSI-H | −26 % · SD · 7.4 mo |
| S10 | Regorafenib, refractory | PD at the first scan |
| S11 | FOLFIRI, UGT1A1\*28/\*28 | deeper response, ANC nadir 1.06 |
| S12 | FOLFOX + bevacizumab with oxaliplatin stopped after 6 cycles | PFS 7.4 mo, neuropathy index 441 vs 1494 |

### Virtual-population calibration (n = 400 per arm)

| Trial | Observed | Model |
|---|---|---|
| de Gramont 2000: LV5FU2 / FOLFOX4 | ORR 22 / 51 %, PFS 6.2 / 9.0 mo | 22 / 54 %, 7.1 / 8.6 mo |
| Tournigand 2004: FOLFIRI | ORR 56 %, PFS 8.5 mo, G3-4 neutropenia 24 % | 52 %, 8.2 mo, 21 % |
| NO16966: + bevacizumab | PFS ratio 1.18 | 1.18 |
| CRYSTAL RAS-WT: + cetuximab | ORR +27.7 pp, PFS ratio 1.36 | +19 pp, 1.49; RAS-mutant 1.00 |
| KEYNOTE-177: pembrolizumab / chemotherapy | ORR 43.8 / 33.1 %, PFS24 48 % | 51.5 / 28 %, 46.5 % |
| CORRECT: regorafenib / placebo | DCR 41 / 15 %, OS 6.4 / 5.0 mo | 39.5 / 16 %, 6.0 / 4.8 mo |
| MOSAIC: grade 3 neuropathy after 12 cycles | 12.4 % | 13.5 % |

**Recorded misses:**
- FOLFOX PFS at 24 months is 29 % (observed about 10 %).
- FOLFIRI does not reproduce the low CRYSTAL control ORR (cross-trial difference).
- IFL + bevacizumab benefit (Hurwitz, a different backbone).
- Cetuximab monotherapy in refractory disease (ORR 2.5 vs 12.8 %).
- Pembrolizumab CR is 32 % (observed 11 %).
- PD as best response on chemotherapy is 1 % (observed 12 %).

## Running

```bash
Rscript crc_validation.R                      # ~2 min on 4 cores
Rscript crc_shiny_test.R                      # 24 outputs x 5 input sets
Rscript -e 'shiny::runApp("crc_shiny_app.R")'
```

Shiny tabs: patient profile · PK · tumour and immune PD · clinical endpoints (RECIST) · scenario comparison · biomarkers (CEA, ctDNA, VEGF) · toxicity (ANC, neuropathy) · virtual trial (Kaplan–Meier) · references.

*Research and education only. Not for clinical decision-making.*
