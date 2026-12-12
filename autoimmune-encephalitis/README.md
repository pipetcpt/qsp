# Anti-NMDA receptor encephalitis (autoimmune encephalitis, AIE) — QSP model v2.0

> **자가면역 뇌염 (항NMDA 수용체 뇌염)** · teratoma or transient trigger → autoreactive B cells → intrathecal anti-GluN1 IgG → reversible NMDA-receptor internalisation → circuit dysfunction, slowly reversible and irreversible injury

> 상위 라이브러리 → [../README.md](../README.md) · 분류: 신경

[![Model](https://img.shields.io/badge/mrgsolve-30%20ODE%20states-blue)](https://mrgsolve.org)
[![Shiny](https://img.shields.io/badge/Shiny-8%20tabs-green)](https://shiny.posit.co)
[![Checks](https://img.shields.io/badge/validation-46%2F48%20pass-success)](aie_validation_report.md)
[![References](https://img.shields.io/badge/PMIDs-59%2F59%20verified-informational)](aie_references.md)

[![AIE QSP Model](aie_qsp_model.png)](aie_qsp_model.svg)

**Validated and rebuilt on 2026-12-12** (Claude Opus 5.5). v1 could not be parsed
or compiled, and its scenario list crashed. Once patched, its untreated patient
reached a severity score of 10,283 on a 0–10 scale with 127 seizures a week, and
its standard first-line arm ended at mRS 6. Only 12 of its 65 PubMed links were
correct. See [`aie_validation_report.md`](aie_validation_report.md).

---

## The disease in one paragraph

Anti-NMDA receptor encephalitis is the most common autoimmune encephalitis. It
mainly affects young women and children; about 40 % of women have an ovarian
teratoma containing neural tissue, and some cases follow herpes simplex
encephalitis. IgG1 antibodies against the N-terminal domain of GluN1 bind
synaptic NMDA receptors, cross-link them and cause them to be internalised. This
loss of surface receptors is titre-dependent and reversible, and there is little
neuronal death. Most CSF antibody is made inside the CNS by plasma cells that
infiltrate the brain, recruited with the help of CXCL13. Patients pass through
psychiatric symptoms, memory loss, seizures, dyskinesia, decreased consciousness
and central hypoventilation. About half improve within 4 weeks of first-line
immunotherapy (steroids, IVIG, plasma exchange) and tumour removal. Rituximab or
cyclophosphamide improve the outcome of those who do not. About 80 % reach
mRS 0–2 by 2 years, and recovery continues for up to 18 months.

## What the model is

30 ODE states in days (`aie_mrgsolve_model.R`):

| Block | States |
|---|---|
| Drug PK (12) | `GUT_P` oral prednisone, `STER` corticosteroid (MP-eq) and `GCE` its genomic effect compartment; `IGC`/`IGP` total IgG with FcRn-saturable catabolism (IVIG adds here); `RTXC`/`RTXP` rituximab; `CYC` cyclophosphamide; `TCZC`/`TCZP` tocilizumab (linear + target-mediated); `BTZ` bortezomib proteasome-inhibition pool; `PEX` plasma-exchange pulse |
| Antigen (2) | `TER` ovarian teratoma (reset to 0 at resection), `TRG` transient trigger |
| Peripheral B lineage (5) | `BN` CD20⁺ naive pool, `BA` activated/GC B, `MB` memory B, `PB` plasmablasts, `LLPC` long-lived plasma cells |
| CNS immune (4) | `BC` CNS B cells (homing + local expansion), `PCS`/`PCL` short- and long-lived CNS antibody-secreting cells, `INF` CNS inflammation (CXCL13, IL-6, pleocytosis, barrier leak) |
| Antibody (3) | `ABS`/`ABT` serum anti-GluN1 IgG (plasma, tissue), `ABC` CSF anti-GluN1 IgG |
| Brain (4) | `NR` surface NMDAR, `NDYS` circuit dysfunction, `INJ` slowly reversible injury, `INJP` irreversible injury |

Design choices:

1. **The healthy state is an exact fixed point.** Every autoimmune state is driven by antigen, so with no teratoma and no trigger nothing moves. Drift over 10 years is about 1×10⁻⁹, and a healthy subject given every drug keeps 100 % of surface NMDAR.
2. **CSF antibody is intrathecal.** B cells and plasmablasts home to the CNS in proportion to CXCL13-producing inflammation and expand locally. Passive transfer across the barrier (QIgG 1/400) contributes little. Plasma exchange therefore lowers the serum titre by 71 % but the CSF titre by 5 %, and the model reproduces the CSF:serum titre ratios of Gresa-Arribas 2014.
3. **Receptor loss is reversible, but time spent severely ill is not free.** Antibody internalises receptors with Hill kinetics, and receptors recover within days once the antibody falls (Hughes 2010; Planagumà 2015). Prolonged severe dysfunction adds slowly reversible and irreversible injury, which is why treatment delay and first-line failure predict a poor 1-year status (NEOS).

## Files

| File | What it is |
|---|---|
| [`aie_mrgsolve_model.R`](aie_mrgsolve_model.R) | The model, dosing regimens, 11 scenarios, virtual population, cohort emulation and `aie_validate()` |
| [`aie_shiny_app.R`](aie_shiny_app.R) | 8-tab dashboard (Patient · PK · Immunology & antibodies · Brain & clinical · Scenario comparison · Biomarkers · Cohort & calibration · About); sources the model, base shiny + ggplot2 |
| [`aie_qsp_model.dot`](aie_qsp_model.dot) / [`.svg`](aie_qsp_model.svg) / `.png` | Mechanistic map matching the v2 equations: 128 nodes, 11 clusters, 184 edges |
| [`aie_calibration.csv`](aie_calibration.csv) | 48 checks with ranges, type and source |
| [`aie_scenarios.csv`](aie_scenarios.csv) | The 11 reference scenarios |
| [`aie_references.md`](aie_references.md) | 59 references, every PMID verified against PubMed |
| [`aie_validation_report.md`](aie_validation_report.md) | What was wrong with v1 and what v2 does |
| [`aie_validation_output.txt`](aie_validation_output.txt) | Console output of the validation run |

## Running it

```bash
Rscript aie_mrgsolve_model.R                      # validation + scenarios (~20 s)
Rscript -e 'shiny::runApp("aie_shiny_app.R", port = 8080)'
dot -Tsvg aie_qsp_model.dot -o aie_qsp_model.svg
dot -Tpng -Gdpi=150 aie_qsp_model.dot -o aie_qsp_model.png
```

```r
source("aie_mrgsolve_model.R")
# one patient: idiopathic trigger, first-line therapy 3 weeks after onset,
# rituximab 4 weeks later
nh <- aie_run(aie_ref_patient("idiopathic"))
t0 <- aie_onset(nh) + 21
o  <- aie_run(aie_ref_patient("idiopathic"),
              .cmb(list(aie_firstline(t0), aie_rtx(t0 + 28))))

# Titulaer-2013-style cohort
res <- aie_cohort(aie_vpop(400))
aie_cohort_summary(res)
```

## Scenarios

1. Untreated · 2. IV methylprednisolone + taper · 3. Steroids + IVIG ·
4. Steroids + plasma exchange then IVIG · 5. First line + rituximab from day 7 ·
6. Rituximab at week 4 · 7. Rituximab + cyclophosphamide at week 4 ·
8. Tocilizumab at week 8 (refractory) · 9. Bortezomib at week 8 (refractory) ·
10. Teratoma, resection at day 7 · 11. Teratoma, no resection

## Calibration

46 of 48 checks pass: 5/5 structural, 9/9 fitted, 29/30 held-out and 3/4
falsifiers. The cohort emulation reproduces:
- Titulaer 2013: 45 % improved within 4 weeks vs 53 %; 73 % at mRS 0–2 at 24 months vs 81 %; relapse 11 % vs 12 %; median time to mRS ≤ 2 of 6.1 months vs 6; second-line OR 4.8, inside the published 95 % CI of 1.24–5.80.
- Balu 2019 (NEOS): the delay and early-response predictors.
- Gresa-Arribas 2014: antibody titres at diagnosis, their relation to outcome and teratoma, and persistence after recovery.
- Leypoldt 2015: CXCL13.

The PK checks use Derendorf 1985, Koleba 2006, Ng 2005, Leandro 2006, Frey 2010,
Kaplan 2013 and de Jonge 2005. Mechanism checks use Hughes 2010 and Planagumà 2015.

The two misses both come from under-represented CD20⁻ CNS plasma cells. CSF titres
fall too far by 24 months, and rituximab alone lowers the CSF titre too quickly.
The untreated natural history is probably too pessimistic, and deaths are not
modelled. See §5 of the validation report.

---

**This model is a research and teaching artefact. It is not validated for
clinical use and must not be used to make decisions about any patient.**
