# Cluster Headache (CH) — QSP Model

> Hypothalamic circadian generator → trigeminovascular CGRP/PACAP release → parasympathetic outflow (SPG) and partial Horner's → 15–180 min attacks of unilateral periorbital VAS 9–10/10 pain occurring in stereotyped circadian/circannual bouts. Episodic in 80–90 %, chronic in 10–20 %. Male:female ≈ 3:1.

> **Validated 2026-12-15 (Claude Opus 5.5): v1 did not parse and was rebuilt as v2.** See [`ch_validation_report.md`](ch_validation_report.md). 50/50 automated checks pass (`Rscript ch_validation.R`).

## Files
| File | Description |
|------|-------------|
| [`ch_qsp_model.dot`](ch_qsp_model.dot) | Graphviz source: 13 clusters · 129 nodes · inhibitory edges drawn as tee |
| [`ch_qsp_model.svg`](ch_qsp_model.svg) · [`ch_qsp_model.png`](ch_qsp_model.png) | Rendered mechanistic map |
| [`ch_mrgsolve_model.R`](ch_mrgsolve_model.R) | v2: 26-state ODE model (hours) with 7 drugs, O2 and suboccipital steroid |
| [`ch_shiny_app.R`](ch_shiny_app.R) | 9-tab Shiny dashboard |
| [`ch_validation.R`](ch_validation.R) | 50-check validation suite → `ch_validation_results.csv`, `ch_validation_output.txt` |
| [`ch_references.md`](ch_references.md) | 73 PubMed references, all PMIDs verified |

## ODE model v2: 26 compartments
- **PK (20):** sumatriptan SC (2-cmt), zolmitriptan IN (nasal and GI absorption), verapamil plus effect site, lithium (mmol, CrCL-scaled) plus effect site, topiramate, galcanezumab SC, prednisone→prednisolone plus effect site, suboccipital steroid depot.
- **Preventive layer:** the bout gate G(t) drives the hypothalamic generator, which drives CGRP and PACAP release. Attack rate λ = LAM·circ·(1−E_GON)·[W·CGRP_free + (1−W)·PACAP]. W = 0.30 in episodic CH and 0.06 in chronic CH, because the galcanezumab CCH trial failed.
- **Acute layer:** the attack in progress ends with hazard H0 + Hmax·E_triptan + Hmax·O2, and relief(t) = 1 − S(t). Acute drugs do not change attack frequency.

## Scenarios (12 weeks)
| ID | Scenario |
|----|----------|
| S0 | Untreated episodic bout (spontaneous remission ~wk 5–8) |
| S1 | Verapamil 120 mg tid |
| S2 | Prednisone 100 mg ×5 d then taper, plus verapamil titration (PredCH) |
| S3 | Galcanezumab 300 mg q30d, episodic |
| S4 | Suboccipital steroid ×3 plus verapamil |
| S5 | Lithium 300 mg tid, chronic CH |
| S6 | Galcanezumab 300 mg q30d, chronic CH (trial-negative) |
| S7 | Topiramate 50 mg bid |
| S8 | Untreated chronic CH |
| Acute | placebo · O2 · sumatriptan 6 mg SC · zolmitriptan 5/10 mg IN · sumatriptan + O2 |

## Calibration (selected)
O2 78 % vs air 18 % relief at 15 min (trial 78 vs 20) · sumatriptan 77 % (74) · zolmitriptan 5/10 mg 50/62 % at 30 min (40–50/62–63) · galcanezumab ECH Δ wk 1–3 −8.7 vs placebo −5.0 (−8.7 vs −5.2) · galcanezumab CCH difference 0.9/wk (trial 0.8, NS) · prednisone wk-1 ratio 0.71 (0.75) · suboccipital steroid 15-d ratio 0.35 (0.35).

## Shiny dashboard: 9 tabs
Patient · PK · Pathway PD · Clinical endpoints · Acute attack · Scenario comparison · Biomarkers · Safety · References

## Run
```bash
dot -Tsvg ch_qsp_model.dot -o ch_qsp_model.svg
dot -Tpng -Gdpi=150 ch_qsp_model.dot -o ch_qsp_model.png
Rscript ch_mrgsolve_model.R          # scenario summary
Rscript ch_validation.R              # 50 checks
Rscript -e 'shiny::runApp("ch_shiny_app.R")'
```

*Built by Claude Code Routine 2026-06-30; rebuilt (v2) and validated 2026-12-15.*
