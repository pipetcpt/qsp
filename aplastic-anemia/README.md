# Acquired Aplastic Anemia (AA) — QSP Model (v2)

> **재생불량성 빈혈** · Immune-mediated destruction of haematopoietic stem and progenitor cells
> **Directory:** `aplastic-anemia/` · **Model date:** 2026-06-25 · **Validated and rebuilt:** 2026-12-12 (v2)
> Validation report: [`aa_validation_report.md`](aa_validation_report.md) · checks: [`aa_validation_output.txt`](aa_validation_output.txt)

[![Mechanistic map](aa_qsp_model.png)](aa_qsp_model.svg)

---

## Overview

In acquired aplastic anaemia, oligoclonal cytotoxic T cells and IFN-γ destroy the haematopoietic stem and
progenitor pool (HSPC) while regulatory T cells are deficient. The result is pancytopenia, a fatty marrow and
transfusion dependence. Horse ATG plus ciclosporin (IST) restores counts in about two thirds of patients;
adding eltrombopag raises the rate, speed and depth of response; matched-sibling transplantation cures with
an early mortality cost. Rabbit ATG is unexpectedly inferior to horse ATG, and responders relapse when
ciclosporin is stopped quickly.

The v2 model makes these trial results come out of one mechanistic structure and a virtual population, and
records the results it cannot reproduce.

## Files

| File | Content |
|------|---------|
| [`aa_mrgsolve_model.R`](aa_mrgsolve_model.R) | mrgsolve model, **36 ODE states, time in days** (`source()` it, then `aa_model()`) |
| [`aa_sim.R`](aa_sim.R) | compile-once driver: dosing, equilibration, 14 scenarios, virtual populations, trial helpers |
| [`aa_validation.R`](aa_validation.R) | 54-check validation suite → [`aa_validation_output.txt`](aa_validation_output.txt), [`aa_calibration.csv`](aa_calibration.csv) |
| [`aa_shiny_app.R`](aa_shiny_app.R) | 8-tab Shiny dashboard on the same compiled model |
| [`aa_qsp_model.dot`](aa_qsp_model.dot) / [`.svg`](aa_qsp_model.svg) / [`.png`](aa_qsp_model.png) | mechanistic map (15 clusters, 158 nodes, 27 inhibition edges, ODE-state cluster, legend) |
| [`aa_references.md`](aa_references.md) | 47 references, all PMIDs checked against PubMed |
| [`aa_validation_report.md`](aa_validation_report.md) | what was wrong in v1, what v2 does, check results, limits |

## Model structure (36 states)

| Block | States | Key equation / rule |
|------|--------|---------------------|
| PK (12) | horse ATG (1-cmt), rabbit ATG (2-cmt), ciclosporin (oral 2-cmt), eltrombopag, danazol, filgrastim | label PK; concentrations in ug/mL or ng/mL |
| T cells (2) | `TEFF` autoreactive effector T, `TREG` | `dTEFF = rT·fTreg·(1−Icsa)·(1−chimerism)·T·(1−T/Tm) − dT·T − kATG·T`; Treg set point falls as TEFF rises (switch) |
| Marrow (4) | `HSPC`, `PNHH` (GPI−), `DONOR`, `COND` | `dH = rH·S·H·(1−Htot/HCAP) − kK·TEFF·H`; `S = 1 − IFN block + eltrombopag + danazol` |
| Lineages (12) | erythroid progenitor → reticulocyte → 3-stage RBC ageing chain; myeloid progenitor → post-mitotic → blood neutrophils; megakaryocyte → platelets; transfused RBC and platelets | EPO-, G-CSF- and TPO-type feedback; IFN-γ blunts myeloid and megakaryocytic output |
| Outcomes (6) | survival, cumulative RBC / platelet units, clonal evolution, telomere length, transplant toxicity | infection (ANC) and bleeding (platelet) hazards; clonal-evolution hazard scaled by telomere length and regenerative stress |

`kK` is solved from the diagnosis HSPC fraction, so the untreated, transfusion-supported patient sits on a true
fixed point (drift 3e-11 over 5 years). `aa_equilibrate()` settles the lineages and transfusion controllers before
every run.

## Main calibration results (virtual population, n = 400)

| Trial | Observed | Model |
|------|----------|-------|
| Scheinberg 2011: hATG vs rATG + CsA, response at 6 mo | 68 % vs 37 % | 66 % vs 44 % |
| Townsley 2017 cohort 1: response / CR at 6 mo | 80 % / 33 % | 83 % / 42 % |
| RACE: transfusion-free response at 6 mo, IST vs IST + eltrombopag | 41 % vs 68 % | 36 % vs 65 % |
| RACE: median time to first response | 8.8 vs 3.0 mo | 8.3 vs 4.4 mo |
| RACE 2-year: cumulative CR / overall survival | 35 vs 62 % / 86 vs 91 % | 39 vs 57 % / 82 vs 87 % |
| Olnes 2012 / Desmond 2014: refractory SAA on eltrombopag | 44 % / 40 % | 41 % |
| Sugimori 2006: response, PNH+ vs PNH− | 91 % vs 48 % | 70 % vs 47 % |
| Scheinberg 2010: clonal evolution, telomere Q1 vs Q2-4 | 24.5 % vs 8.4 % | 32 % vs 10 % |
| Tichelli 2011: G-CSF effect on response / survival | none | 0.0 / +1.3 points |
| Townsley 2016: danazol, telomere change at 24 mo | +386 bp | +400 bp |

48 of 54 checks pass. The six misses (early 3-month responses, ATG without ciclosporin, ciclosporin alone in
non-severe AA, Townsley cohort 3, RACE CR at 3 months, 1970s untreated survival) are explained in the report.

## Scenarios (`AA_SCENARIOS` in `aa_sim.R`)

S01 supportive care · S02 ciclosporin alone · S03 horse ATG alone · S04 hATG + CsA (RACE dosing) · S05 rATG + CsA ·
S06 + eltrombopag day 14-6 mo (RACE) · S07 + eltrombopag day 1-6 mo · S08 + G-CSF · S09 CsA 12-month taper ·
S10 matched-sibling HSCT · S11 East Asian, eltrombopag 75 mg · S12 danazol in short telomeres · S13 very severe AA ·
S14 non-severe AA on ciclosporin.

## Running

```r
# from aplastic-anemia/
source("aa_sim.R")
d <- aa_run("S06", end = 24 * M)                # index patient, RACE triple therapy
vp <- aa_vpop(400)                               # virtual SAA population
x <- aa_vp_run(vp, AA_SCENARIOS$S04$reg)         # virtual trial arm
aa_vp_summary(x)

shiny::runApp("aa_shiny_app.R")                  # dashboard
```

```bash
Rscript aa_validation.R > aa_validation_output.txt          # ~4 min
dot -Tsvg aa_qsp_model.dot -o aa_qsp_model.svg
dot -Tpng -Gdpi=150 aa_qsp_model.dot -o aa_qsp_model.png
```

Packages: mrgsolve, dplyr, tidyr, ggplot2, shiny.

## Calibrated assumptions

- Rabbit ATG inferiority is reproduced by two hypotheses (deeper Treg depletion and an anti-progenitor effect of
  rabbit antibodies). The real mechanism is unknown; in vitro, rabbit ATG even expands Tregs (Feng 2008).
- Eltrombopag raises HSPC self-renewal by a route that IFN-γ does not block (Alvarado 2019). Its potency varies between
  patients so that about 40 % of refractory patients respond.
- PNH-negative patients carry a lower regeneration rate in the virtual population.
- Clonal evolution is a hazard, not a model of MDS biology.

*Research and teaching use only. Not for clinical decisions.*
