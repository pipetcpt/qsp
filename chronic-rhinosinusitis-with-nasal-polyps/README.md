# Chronic Rhinosinusitis with Nasal Polyps (CRSwNP) — QSP Model

> **Status: v2 (rebuilt and validated 2026-12-15).** The v1 model in this
> directory never compiled, and once that was patched the solver failed after
> 2.4 simulated days. v2 is a complete rebuild. See
> [`crsnp_validation_report.md`](crsnp_validation_report.md) for the full
> post-mortem and the validation results.

## What this model is

A 33-compartment ODE model of type 2 chronic rhinosinusitis with nasal polyps,
written in `mrgsolve` and calibrated against the five pivotal biologic trials
in this indication. Everything runs on a single time unit (days).

The central mechanistic claim is the one the trials force on you: **nasal polyp
bulk is plasma-protein oedema, not eosinophils.** Near-total eosinophil
depletion with benralizumab moves the nasal polyp score by only −0.57 points
(OSTRO), while blocking IL-4Rα or TSLP moves it by about −2 (SINUS, WAYPOINT).
So in this model the polyp is an oedematous, fibrin-cross-linked mass whose
growth is driven mostly by IL-13/IL-4Rα-dependent vascular leak and whose
clearance is fibrinolysis — and epithelial t-PA is itself suppressed by IL-4Rα
signalling. Blocking IL-4Rα shuts the leak *and* reopens the drain; depleting
eosinophils does neither.

## The network

```
barrier insult (TRIG) ─┐
                       ├──► tight-junction loss ──► TSLP, IL-33
IL-4Rα/STAT6 signal ───┘            │
                                    ├──► ILC2 ──────────┐
                                    └──► DC licensing ──┴──► Th2
                                                              │
                                              IL-5 ◄──────────┼──────────► IL-4, IL-13
                                                │             │                │
                                  marrow progenitors          │        IL-4Rα / STAT6
                                                │             │          │       │
                                       blood eosinophils      │      CCL26   goblet/MUC5AC
                                                │             │          │       │
                                     tissue eosinophils ◄─────┴──────────┘       │
                                          │        │                             │
                                        ECP      TGF-β ──► fibrosis              │
                                          │        │            │                │
   IgE ──► (free IgE) ──► mast cells ─────┼────────┼────────────┼────────────────┤
                                          ▼        ▼            ▼                ▼
                                   ╭──────────── vascular leak ────────────╮
                                   │   plasma-protein oedema (albumin)     │
                                   │   cleared by t-PA / fibrinolysis,     │
                                   │   blocked by cross-linked fibrin      │
                                   ╰──────────────────┬────────────────────╯
                                                      ▼
                                              POLYP VOLUME (mL)
                                                      │
                     NPS · congestion · smell · SNOT-22 · Lund-Mackay · UPSIT
```

Clinical scores are **derived** in `$TABLE`, never integrated. That is what lets
smell recover within weeks (it has a fast inflammatory component) while polyp
size takes months — the dissociation that is seen in every one of these trials.

## Files

| File | What it is |
|------|------------|
| [`crsnp_mrgsolve_model.R`](crsnp_mrgsolve_model.R) | The model: 33 ODEs, back-solved steady state, five biologics + INCS + OCS. Sourceable; `crsnp_model()` returns the compiled model and `crsnp_sim()` runs an arm. |
| [`crsnp_validate.R`](crsnp_validate.R) | Validation suite (structure, PK, target engagement, calibrated efficacy, held-out endpoints, behaviour). Writes `crsnp_validation_results.csv`. |
| [`crsnp_vp.R`](crsnp_vp.R) | Virtual population: samples phenotype and PK variability, applies trial entry criteria, reports responder rates. Writes `crsnp_vp_results.csv`. |
| [`crsnp_shiny_app.R`](crsnp_shiny_app.R) | 9-tab dashboard. It **sources** the model file rather than carrying its own copy. |
| [`crsnp_shiny_test.R`](crsnp_shiny_test.R) | Headless test of every Shiny output across six input combinations, plus a Chromium screenshot pass. |
| [`crsnp_qsp_model.dot`](crsnp_qsp_model.dot) / `.svg` / `.png` | Mechanistic map. |
| [`crsnp_references.md`](crsnp_references.md) | 105 references, every PMID verified against PubMed, plus the calibration-anchor table. |
| [`crsnp_validation_report.md`](crsnp_validation_report.md) | What was wrong with v1, what v2 does, what it still misses. |

## Running it

```bash
Rscript crsnp_mrgsolve_model.R    # headline 52-week table for all arms
Rscript crsnp_validate.R          # validation suite
Rscript crsnp_vp.R 300            # virtual trial, 300 patients
Rscript -e 'shiny::runApp("crsnp_shiny_app.R", port = 8080)'
```

Requires `mrgsolve`, `dplyr`, `tidyr`, `ggplot2`, `shiny`, `DT`.

## Calibration

Fitted to the placebo-adjusted differences in nasal polyp score, nasal
congestion and the blood-eosinophil response from:

| Trial | Drug | PMID |
|-------|------|------|
| LIBERTY NP SINUS-24 / SINUS-52 | dupilumab | [31543428](https://pubmed.ncbi.nlm.nih.gov/31543428/) |
| SYNAPSE | mepolizumab | [33872587](https://pubmed.ncbi.nlm.nih.gov/33872587/) |
| OSTRO | benralizumab | [34599979](https://pubmed.ncbi.nlm.nih.gov/34599979/) |
| POLYP 1 / POLYP 2 | omalizumab | [32524991](https://pubmed.ncbi.nlm.nih.gov/32524991/) |
| WAYPOINT | tezepelumab | [40106374](https://pubmed.ncbi.nlm.nih.gov/40106374/) |

Lund-Mackay CT, SNOT-22, loss of smell, UPSIT and the withdrawal/relapse
behaviour were **not** fitted and are reported as held-out checks.

## Known limitations

The model has **no placebo response**: the untreated arm is an exact fixed
point, so model changes must be read against placebo-*adjusted* trial
differences, not against the raw within-arm changes published in the papers.
There is no AERD/aspirin-challenge arm, no surgical-revision hazard model, and
no asthma compartment, so the airway comorbidity that drives much of the
clinical decision-making in CRSwNP is out of scope. Remaining quantitative
misses are listed at the end of the validation report.

---

*Part of the [QSP Disease Model Library](../README.md). For research and
education only — not for clinical use.*
