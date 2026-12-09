# Acute Intermittent Porphyria (AIP) — QSP model

> **QSP disease model library** · part of [../README.md](../README.md) · inborn error of heme synthesis (rare)
> Model v2, re-validated 2026-12-09 — see [aip_validation_report.md](aip_validation_report.md)

[![AIP QSP map](aip_qsp_model.png)](aip_qsp_model.svg)

## Overview

Acute intermittent porphyria (OMIM #176000) is an autosomal dominant deficiency of hydroxymethylbilane synthase (HMBS, also called porphobilinogen deaminase, PBGD), the third enzyme of heme synthesis. Carriers have about half-normal hepatic PBGD. Penetrance is about 1 % in the general population and about 20 % in affected families. Attacks happen when hepatic ALAS1 is induced, for example by porphyrinogenic drugs, fasting, luteal progesterone or infection. PBGD then saturates and the heme precursors δ-aminolevulinic acid (ALA) and porphobilinogen (PBG) spill into plasma and urine. ALA is thought to cause the neurovisceral attack: abdominal pain, autonomic dysfunction, hyponatraemia (SIADH) and neuropathy. Long-term complications are chronic kidney disease, hypertension and hepatocellular carcinoma.

## Key pathways

| Pathway | Mechanism | Clinical consequence |
|---------|-----------|----------------------|
| PBGD bottleneck | 50 % Vmax; saturates when ALAS1 is induced | PBG and ALA overflow (PBG 240–340 × ULN in recurrent attackers) |
| Heme feedback | Free hepatic heme represses ALAS1; capped heme production de-represses it | Switch-like attacks after a precipitant |
| Precipitants | CYP inducers (via PXR/CAR), fasting (via PGC-1α), progesterone, infection | Attack triggers; extra heme demand for CYP assembly |
| ALA neurotoxicity | GABA-mimetic effects, oxidative stress, axonal damage | Pain, autonomic signs, neuropathy, seizures |
| Givosiran | GalNAc-siRNA → ASGPR → RISC cleavage of ALAS1 mRNA | ALA and PBG fall by ~90 %; 74 % fewer attacks (ENVISION) |
| Hemin / heme arginate | Restores the regulatory heme pool and represses ALAS1; induces HO-1 | PBG falls to ~16 % of baseline within 4 days |

## Files

| File | Content |
|------|---------|
| [aip_qsp_model.dot](aip_qsp_model.dot) / [.svg](aip_qsp_model.svg) / [.png](aip_qsp_model.png) | Mechanistic map: 164 nodes, 12 clusters (including the ODE-state cluster), labelled edges, PNG at 150 dpi |
| [aip_mrgsolve_model.R](aip_mrgsolve_model.R) | mrgsolve ODE model v2: 23 compartments in hours, 8 deterministic scenarios, acute-attack treatment, virtual ENVISION, `aip_validate()` |
| [aip_calibration.csv](aip_calibration.csv) | Calibration table (written when the model file is run) |
| [aip_shiny_app.R](aip_shiny_app.R) | Shiny dashboard, 9 tabs; it sources the model file |
| [aip_references.md](aip_references.md) | 96 references, every PMID checked against PubMed on 2026-12-09 |
| [aip_validation_report.md](aip_validation_report.md) | Validation report for 2026-12-09 |

## mrgsolve model v2

- **Compartments (23).**
  - Givosiran: SC depot and 2 transits, plasma parent, AS(N-1)3' metabolite, hepatocyte endosome, RISC-loaded pool.
  - Hemin plasma.
  - ALAS1 mRNA and protein.
  - Hepatic ALA and PBG, regulatory heme, HO-1.
  - Plasma ALA and PBG.
  - Precipitant load, neural ALA (effect compartment), homocysteine, eGFR.
  - Cumulative urinary ALA and PBG, and ALA AUC.
- **Core mechanism.** PBGD follows Michaelis–Menten kinetics with half-normal Vmax. Heme production is capped, heme represses ALAS1 synthesis (Hill), and PBG slows ALAD throughput. An attack occurs when neural ALA exceeds the patient's threshold. Givosiran increases ALAS1 mRNA degradation (Emax). Hemin adds to the regulatory heme pool and induces HO-1.
- **Baseline.** `aip_init()` solves each patient's untreated steady state numerically. Drift over 200 days is about 1e-16.
- **Calibration.** Targets are listed below; [the report](aip_validation_report.md) gives the full results and the targets the model misses.
  - Givosiran PK from the label: Cmax 329 vs 321 ng/mL, t1/2 6.3 vs 6 h.
  - Label PD: ALA falls 84 % by day 14 (label 84 %).
  - Virtual ENVISION: AAR 12.1 vs 3.3 (trial 12.5 vs 3.2), a 73 % reduction (trial 74 %), and baseline urine ALA/PBG of 17.8/50 mmol/mol creatinine.
  - Heme arginate after 4 doses: PBG 17 % and ALA 9 % of baseline (Mustajoki 1993: 16 % and 12 %).

## Shiny dashboard

Nine tabs: patient profile · PK · PD key markers · clinical endpoints · acute attack treatment · scenario comparison · biomarkers (urine ALA/PBG × ULN, homocysteine, eGFR) · virtual ENVISION · calibration.

## Usage

```bash
Rscript aip_mrgsolve_model.R                 # scenarios + calibration table (~1 min)
R -e 'shiny::runApp("aip_shiny_app.R")'      # needs shiny, mrgsolve, dplyr, tidyr, ggplot2
dot -Tsvg aip_qsp_model.dot -o aip_qsp_model.svg
dot -Tpng -Gdpi=150 aip_qsp_model.dot -o aip_qsp_model.png
```

## References

See [aip_references.md](aip_references.md) (96 references, verified against PubMed on 2026-12-09).

---
*This model is for education and research. It is not for clinical decision-making.*
