# Chronic Hepatitis C — independent second build (cross-check)

This directory holds a second, independent rebuild of the v1 HCV model. It was made by a parallel run of the scheduled validation routine on 2026-12-14 (Claude Code, `claude-opus-5-5`) without access to the primary build in the parent directory. It is kept as a cross-check; **the primary model is `../HCV_mrgsolve_model.R`.** A comparison of the two builds is in section 8 of [../HCV_validation_report.md](../HCV_validation_report.md).

| File | Content |
|---|---|
| [HCV_validation_report.md](HCV_validation_report.md) | Full report of this build: v1 findings, design, 46 anchors, misses |
| [HCV_mrgsolve_model.R](HCV_mrgsolve_model.R) | 24-ODE model in days (16 PK + T, I, W, V, ALT, HSC, FIB, HCC hazard): multiscale intracellular-RNA kinetics with non-cytolytic cure and a cure boundary |
| [HCV_calibrate.R](HCV_calibrate.R) → [HCV_calibration_output.txt](HCV_calibration_output.txt) | 9 fitted parameters, one target each |
| [HCV_validate.R](HCV_validate.R) → [HCV_validation_output.txt](HCV_validation_output.txt), [HCV_validation_anchors.csv](HCV_validation_anchors.csv) | 39/46 anchors (calibration 9/9, held-out 21/28) |
| [HCV_shiny_app.R](HCV_shiny_app.R), [HCV_shiny_test.R](HCV_shiny_test.R) → [HCV_shiny_test_output.txt](HCV_shiny_test_output.txt) | 8-tab app sourcing the model; 84/84 renders |
| [HCV_references.md](HCV_references.md) | 62 references, 62/62 verified, each with its role |
| [HCV_qsp_model.dot](HCV_qsp_model.dot) / [.svg](HCV_qsp_model.svg) / [.png](HCV_qsp_model.png) | Map of this build (146 nodes, 13 clusters, cluster ⑬ = ODE states) |

Run from this directory: `Rscript HCV_validate.R` (~10 min), `shiny::runApp("HCV_shiny_app.R")`.
