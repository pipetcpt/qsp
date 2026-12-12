# Acquired Aplastic Anemia (AA / SAA) — QSP Model (v2)

> **Disease category:** Haematology · bone-marrow failure · **Abbreviation:** AA / SAA
> **Directory:** `aplastic-anemia/` · **Model date:** 2026-06-25 · **Validated and rebuilt:** 2026-12-12 (v2)
> Validation report: [`aa_validation_report.md`](aa_validation_report.md) · checks: [`aa_validation_output.txt`](aa_validation_output.txt)

[![DOT map](aa_qsp_model.png)](aa_qsp_model.svg)

---

## Overview

Acquired aplastic anemia is bone-marrow failure caused by the immune system: oligoclonal CD8+ T cells and the
IFN-γ they produce destroy haematopoietic stem cells, and the marrow empties. Treatment runs along two separate
axes. Immunosuppression — antithymocyte globulin plus cyclosporine — removes the attack. Eltrombopag does
something different: it stimulates c-MPL at a site IFN-γ does not occlude (Alvarado 2019), so it supports the
surviving stem cells *while the attack is still going on*, which is why it works in disease refractory to
immunosuppression and why adding it to first-line therapy raised the response rate in the RACE trial.

The v2 model puts exactly that distinction at its centre. The stem-cell pool is logistic with an immune death term,

```
dHSC/dt = r · HSC · (1 − HSC/100) − KILL · HSC        ⇒        HSC* = 100 · (1 − KILL/r)
```

so every untreated patient sits at an exact fixed point. **Immunosuppression lowers KILL; eltrombopag and danazol
raise r.** Response, refractory disease, the dose-response of eltrombopag, relapse after cyclosporine withdrawal
and the failure of patients with no stem-cell reserve all follow from this one relation — no response rate is
written into the code.

## Files

| File | Content |
|------|---------|
| [`aa_mrgsolve_model.R`](aa_mrgsolve_model.R) | mrgsolve model, 26 ODE states, time in **days** (`source()` it, then `aa_model()`) |
| [`aa_sim.R`](aa_sim.R) | compile-once driver: dosing, 17 scenarios, virtual populations, virtual-trial helpers |
| [`aa_validation.R`](aa_validation.R) | 63-check validation suite → [`aa_validation_output.txt`](aa_validation_output.txt), [`aa_calibration.csv`](aa_calibration.csv) |
| [`aa_shiny_app.R`](aa_shiny_app.R) | 8-tab Shiny dashboard on the same compiled model |
| [`aa_qsp_model.dot`](aa_qsp_model.dot) / [`.svg`](aa_qsp_model.svg) / [`.png`](aa_qsp_model.png) | mechanistic map (167 nodes, 16 clusters, ODE-state cluster and legend) |
| [`aa_references.md`](aa_references.md) | 56 references, every PMID checked against PubMed |
| [`aa_validation_report.md`](aa_validation_report.md) | what was wrong in v1, what v2 changed, all results |
| [`second_validation/`](second_validation/) | a second session's independent 36-state rebuild of the same v1 model (54 checks, 48 pass), kept for comparison — see section 6 of the report |

```r
setwd("aplastic-anemia"); source("aa_sim.R")
df <- aa_run("S07", years = 3)      # hATG + cyclosporine + eltrombopag
aa_summary(df)
shiny::runApp("aa_shiny_app.R")
```

## Model structure (26 ODE states, days)

| Block | States |
|-------|--------|
| PK (9) | horse/rabbit ATG (2-compartment IV), cyclosporine (oral), eltrombopag (oral, 2-compartment), danazol (oral) |
| Immunity (3) | autoreactive effector T-cell activity, Treg activity, IFN-γ |
| Marrow (9) | stem-cell pool, erythroid progenitors, reticulocytes, red-cell mass, granulocytic progenitors, neutrophils, megakaryocytes, platelets, marrow cellularity |
| Clones (2) | PNH (GPI-deficient) fraction, cumulative probability of clonal evolution |
| Outcome (3) | probability alive, red-cell units transfused, platelet units transfused |

Three structural choices carry most of the behaviour:

- **The presenting patient is a true steady state.** The immune kill rate is derived inside the model from the
  presenting stem-cell pool, and the initial red-cell and platelet values are solved (bisection) from the EPO
  feedback and the transfusion controller. An untreated run is flat for five years to machine precision.
- **Transfusion is an input, not a label.** A controller holds haemoglobin near 7.5 g/dL and platelets near
  10 ×10⁹/L and the units given are integrated, so "response" in the model means *transfusion independence*,
  the way the trials define it. An untreated severe patient needs about 12 red-cell and 31 platelet units a year.
- **The immune system is bistable.** Effector cells → IFN-γ → suppressed Treg production is a positive loop; with
  a Hill coefficient of 4 on Treg suppression it gives two stable states, active autoimmunity and restored
  tolerance. Whether Treg reconstitute before the autoreactive clone regrows decides remission versus relapse.

Platelet loss follows Hanson & Slichter 1985 exactly: a maximum lifespan of 10.5 days plus a fixed requirement of
7.1 ×10⁹/L per day, which is why platelet survival shortens as the count falls.

## What the model reproduces

| Observation | Source | Model |
|---|---|---|
| Untreated severe AA: ANC 0.30, platelets 8, reticulocytes 14 ×10⁹/L, cellularity 12 % | Camitta criteria | the presenting fixed point |
| ATG versus supportive care alone | Champlin 1983: 11/21 vs 0/21 | 42 % vs 0 % |
| IST, response at 6 and 12 months (NIH criteria) | Rosenfeld 2003: 61 %, 58 % | 70 %, 58 % |
| RACE, overall response at 6 months, IST vs IST + eltrombopag | 41 % vs 68 % | 35 % vs 72 % |
| RACE, median time to first response | 8.8 vs 3.0 months | 6.0 vs 4.8 months |
| Eltrombopag in refractory disease, platelet increment at 12 weeks | Olnes 2012: +44 ×10⁹/L | +41 ×10⁹/L |
| Relapse within 5 years of stopping cyclosporine | Scheinberg 2014: 30-40 % | 40 % |
| Eltrombopag PK (150 mg/day) | Gibiansky 2011 | Cmax 9.3 µg/mL, tmax 5.3 h, t½ 35 h |
| East Asian 75 mg ≈ standard 150 mg | CL/F 33 % lower | exposure ratio 0.75 |
| Responder vs untreated 5-year survival | Rosenfeld 2003: 86 % vs 40 % | 90 % vs 33 % |

## What it does not reproduce (recorded, not fitted away)

- **The superiority of horse over rabbit ATG** (68 % vs 37 % at six months, Scheinberg 2011). No quantified
  mechanism for it exists — rabbit ATG depletes lymphocytes *more* and does worse — so the model carries no
  fitted penalty for rabbit ATG and reproduces only the direction of the survival difference.
- **Complete responses at three and six months** are under-predicted (0 %/1 % vs 10 %/22 % in RACE; 36 % vs 58 %
  in Townsley cohort 3), because complete response requires Hgb ≥ 10 g/dL and red-cell mass in the model can only
  recover as fast as the 120-day lifespan allows. Overall response rates are reproduced.
- **Prolonged cyclosporine protects more in the model than in the trial** (18 % vs 33 % relapse). This is a direct
  consequence of the Treg/bistability hypothesis, and it is the clearest place where that hypothesis can be wrong.

## Limitations

Transplantation is represented crudely (no GVHD, graft failure or conditioning toxicity). Every arm is a
deterministic trajectory; variability lives in the virtual population rather than in a random-effects model. The
stem-cell self-renewal rate and the Treg reconstitution rate are assumptions calibrated to trial timing, not
measured quantities. ATG concentration is a proxy for total xenogeneic IgG — the active, lymphocyte-binding
fraction is far smaller and clears faster (Regan 2001). Infection and bleeding hazards depend only on the
neutrophil and platelet counts.
