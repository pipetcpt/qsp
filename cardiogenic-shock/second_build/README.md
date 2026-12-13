# Cardiogenic Shock after Acute MI (AMI-CS) — independent second build (cross-check)

심인성 쇼크 QSP 모델 — 독립 2차 빌드 (교차 검증)

> Two scheduled sessions validated this model independently on 2026-12-13. The primary v2 is in the parent directory ([`../README.md`](../README.md)). This folder keeps the second build, which was written without reference to the first, so that the two can be compared (see section 7 of [`../cs_validation_report.md`](../cs_validation_report.md)).

Quantitative Systems Pharmacology model of **cardiogenic shock complicating
acute myocardial infarction**. The shock develops from the infarct itself, in
a closed-loop circulation: LV and RV elastance pumps, an unstressed venous
reservoir and three stressed-volume compartments, all starting from an exact
healthy fixed point. On top of that it covers necrosis, stunning and remote
ischaemia, baroreflex and RAAS compensation, DAMP → IL-6 → NO vasoplegia,
lactate, kidney and liver injury, vasopressor/inotrope PK/PD with a
MAP-targeted titration controller, and IABP, Impella CP and VA-ECMO.

> **Validated 2026-12-13** by the scheduled validation routine (Claude Code,
> `claude-opus-5-5`). v1 did not parse, and once patched, every arm had 30-day
> survival below 1e-100, so v1 was rebuilt. See
> [`cs_validation_report.md`](cs_validation_report.md) for the v1 findings,
> the v2 design, every fitted parameter and every held-out check, including
> the ones the model misses (ECLS-SHOCK, SHOCK early revascularisation,
> SOAP II dopamine).

[![Cardiogenic Shock QSP Model](cs_qsp_model.png)](cs_qsp_model.svg)

## Files

| File | Purpose |
| ---- | ------- |
| [`cs_qsp_model.dot`](cs_qsp_model.dot) / [`.svg`](cs_qsp_model.svg) / [`.png`](cs_qsp_model.png) | Mechanistic map (120 nodes, 13 clusters; cluster ⑬ = v2 ODE core) |
| [`cs_mrgsolve_model.R`](cs_mrgsolve_model.R) | 30-state mrgsolve model (time in hours), 12 scenarios, virtual-trial helpers |
| [`cs_fit.R`](cs_fit.R) → [`cs_fit.csv`](cs_fit.csv), [`cs_fit_output.txt`](cs_fit_output.txt) | Fits one parameter per published number on a training population (seed 11) |
| [`cs_validation.R`](cs_validation.R) → [`cs_calibration.csv`](cs_calibration.csv), [`cs_validation_output.txt`](cs_validation_output.txt) | 39 structural, PK, fitted and held-out checks on independent populations |
| [`cs_shiny_app.R`](cs_shiny_app.R), [`cs_shiny_test.R`](cs_shiny_test.R) | 8-tab Shiny app and its `testServer` check |
| [`cs_references.md`](cs_references.md) | 80 references, every PMID verified against PubMed |
| [`cs_validation_report.md`](cs_validation_report.md) | Validation report |

## Model structure (v2.0)

| Block | States | Key mechanism |
|---|---|---|
| Drug PK | NE, EPI, DA, DOBU, MIL, LEVO, OR-1855, OR-1896, AVP | NE CL 1.3 L/min (Beloeil 2005), dobutamine (Kates 1978), milrinone renal CL ∝ GFR, OR-1896 t½ 81 h |
| Pressor controller | PRESS | integral controller to the MAP target (NE, epinephrine or dopamine) |
| Circulation | VSA, VSV, VP | elastance LV/RV, EDPVR, PVR; Impella H-Q curve; ECMO vein → artery flow |
| Myocardium | ISC, NECR, STUN | necrosis ∝ O₂ demand (HR × PVA); reperfusion → stunning → recovery; remote stunning when CPP is low |
| Neurohormonal | SNS, ANG | baroreflex → HR, SVR, venous tone; RAAS → SVR, urine |
| Inflammation | DAMP, IL6, NO, ISF | necrosis/hypoperfusion → IL-6 → NO (vasoplegia, myocardial depression), capillary leak |
| Organs | LAC, KINJ, CRM, LINJ, VTOT | DO₂ deficit → lactate; kidney injury → GFR, creatinine, urine; liver injury → lactate clearance, ALT |
| Outcomes | CUMHAZ, ARRH, AUCNE | hazard from lactate, organs, pressor dose, post-arrest brain injury, device complications |

## Scenarios (`run_cs_scenarios()`)

All arms share a typical patient (area at risk 0.45 of LV, prior necrosis 0.10, multivessel disease), occlusion at t = 0, care from 4 h and NE titrated to MAP 68. The 12 arms are:

1. natural history;
2. medical stabilisation without revascularisation;
3. early PCI + NE;
4. + dobutamine 5;
5. + milrinone 0.375;
6. + levosimendan 0.1 (24 h);
7. epinephrine titrated;
8. dopamine titrated;
9. + IABP;
10. + Impella CP;
11. + VA-ECMO;
12. + vasopressin 0.03 U/min.

## Calibration at a glance

Fitted to one number each:
- Karlsberg 1996: dobutamine and milrinone CI +30 %;
- IABP-SHOCK II control mortality: 41.3 % at 30 days, 51.4 % at 12 months;
- SOAP II NE arrhythmia: 12.4 %.

Held-out checks that pass:
- IABP-SHOCK II IABP RR (0.93 vs 0.96);
- DanGer Impella vs control (RR 0.77 vs HR 0.74);
- DOREMI milrinone vs dobutamine (0.81 vs 0.85);
- SHOCK IMS arm;
- Levy 2018 epinephrine HR, lactate and refractory shock;
- Fuernau 2020 8-h lactate prognosis;
- Impella unloading and ECMO LV loading.

Misses are listed in the report.

## Run

```r
setwd("cardiogenic-shock/second_build")
source("cs_mrgsolve_model.R")
mod <- cs_apply_fit(build_cs())
sim <- run_cs_scenarios(mod)            # 12 scenarios, 30 days
shiny::runApp("cs_shiny_app.R")
```

Requires R ≥ 4.1 with mrgsolve, dplyr, tibble, ggplot2 and shiny.

*This model is for research and education. It is not clinical decision support.*
