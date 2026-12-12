# Atrial Fibrillation (AF) — Quantitative Systems Pharmacology Model

[![AF QSP Map](af_qsp_model.png)](af_qsp_model.svg)

> Click the image to open the full-resolution SVG mechanistic map.

**Status: validated v2 (2026-12-12).** v1 could not be loaded, and once patched it had no stable baseline, so the model was rebuilt.
See [`af_validation_report.md`](af_validation_report.md) for what was found, what changed and the full check list
(54/67 checks pass: 23/23 fitted, 25/38 held out, 6/6 structural).

---

## Disease overview · 질환 개요

Atrial fibrillation is the most common sustained arrhythmia (about 1–2 % of adults and 5–10 % of people over 65). It raises stroke risk about five-fold and contributes to heart failure, cognitive decline and death.
AF needs a **trigger** (mostly ectopy from the pulmonary-vein sleeves) and a **substrate** that can sustain re-entry: a short wavelength (ERP × conduction velocity) relative to atrial size.
AF itself shortens the ERP within a day (**electrical remodelling**, "AF begets AF") and, over months to years, promotes fibrosis and LA dilation (**structural remodelling**).
Treatment combines **rate control** (β-blockers, non-dihydropyridine calcium-channel blockers, digoxin), **rhythm control** (cardioversion, antiarrhythmic drugs, pulmonary-vein isolation) and **stroke prevention** (DOACs, or warfarin with INR 2–3).

심방세동은 폐정맥 촉발 박동(trigger)과 재진입을 유지하는 기질(substrate: 짧은 파장, 섬유화, 심방 확장)이 만나서 생기며,
AF 자체가 불응기를 단축시켜(전기적 리모델링) 스스로를 유지합니다. 치료는 맥박수 조절, 율동 조절(전기적 동율동 전환·항부정맥제·폐정맥 격리술),
그리고 뇌졸중 예방(DOAC 또는 INR 2–3 와파린)으로 구성됩니다.

---

## Files

| File | Content |
|------|---------|
| [`af_qsp_model.dot`](af_qsp_model.dot) / [`.svg`](af_qsp_model.svg) / [`.png`](af_qsp_model.png) | Mechanistic map: 118 nodes, 15 clusters, tee arrowheads for inhibition, ODE states outlined |
| [`af_mrgsolve_model.R`](af_mrgsolve_model.R) | mrgsolve model v2 (39 ODE states, days), trial emulations, `af_fit()`, `af_validate()` |
| [`af_shiny_app.R`](af_shiny_app.R) | Shiny dashboard (9 tabs), sources the model file |
| [`af_references.md`](af_references.md) | 76 PubMed references, all PMIDs verified, with how each is used |
| [`af_validation_report.md`](af_validation_report.md) | Validation report (2026-12-12) |
| [`af_calibration.csv`](af_calibration.csv) | 67 fitted, held-out and structural checks |
| [`af_scenarios.csv`](af_scenarios.csv) | 13 scenarios for reference patients |
| [`af_validation_output.txt`](af_validation_output.txt) | Console output of `Rscript af_mrgsolve_model.R` |

---

## Model structure (v2)

**PK (25 states).**
- Metoprolol: tartrate or succinate.
- Diltiazem CD.
- Digoxin: 2 compartments, with tissue as the effect site.
- Amiodarone: 3 compartments; deep tissue is the effect site (terminal t½ ≈ 58 days). It inhibits S-warfarin and digoxin clearance.
- Flecainide.
- Apixaban: 2 compartments (Cmax/Cmin 165/104 ng/mL at 5 mg BID).
- Warfarin: Hamberg 2007 model (S-warfarin, then two transit chains, then INR).
- Aspirin: irreversible acetylation of platelet COX-1 with 10-day platelet turnover.

**Atrial substrate (8 states).**
- AF probability PAF (mean-field burden).
- Electrical remodelling ER, and ER_S for patients still in sinus rhythm since the last reset.
- Recurrence hazard HREC (freedom = e^−HREC).
- Fibrosis FIB (% LGE).
- LA volume index LAVI.
- Pulmonary-vein conduction PVC, which reconnects after ablation.
- LVEF.

The rhythm mechanism, step by step:
- Wavelength = ERP × CV.
- AF index Q = (LAVI/28)^(1/3) / wavelength.
- AF starts at trigger rate × P(sustain | Q) and stops at KOFF/(1 + e^((Q−QO)/SO)).
- Because AF shortens ERP, paroxysmal and persistent attractors coexist; cardioversion moves a patient between them.

**Outcomes (6 states).** Cumulative hazards of ischaemic stroke/SE, intracranial haemorrhage, major bleeding and death, plus cumulative days in AF.

**Virtual patients.** Trigger rate, fibrosis and LA size are drawn per patient and screened onto the attractor for the patient's AF type. Warfarin patients get an individual dose for INR 2.5 plus weekly vitamin-K/adherence noise, which reproduces ARISTOTLE's TTR of 62 %.

## Calibration and validation (summary)

| Domain | Fitted (one parameter each) | Held out (examples) |
|---|---|---|
| Rate | Farshi 1999: digoxin, diltiazem and β-blocker 24-h VR | Digoxin + diltiazem 68 (67.3), digoxin + β-blocker 65 (65.0) bpm |
| Rhythm | SAFE-T amiodarone conversion 27 % and median 809 days; Flec-SL untreated and HR; Kühlkamp HR; EARLY-AF AAD; STAR AF II; RACE 7; CARAF 5 y | Flec-SL flecainide 69 % (70.2), SAFE-T placebo conversion 0.5 % (0.8), DECAAF monotonic trend |
| PK | Apixaban Cmax/Cmin | Warfarin 4.4 mg/day for INR 2.5, amiodarone–warfarin −32 % and digoxin ×1.6, amiodarone t½ 58 days |
| Stroke and bleeding | ARISTOTLE stroke/SE, major bleeding, ICH and death, plus warfarin TTR | AVERROES HRs (stroke 0.37 vs 0.45, bleeding 1.14 vs 1.13), apixaban death 3.68 (3.52), persistent vs paroxysmal stroke ratio 1.97 (1.83) |
| LV | CAMERA-MRI LVEF +18 after ablation | Rate-control arm +0.5 (+4.4 ± 13), LA volume −19 % after ablation |

Misses are documented in the report: SAFE-T placebo vs Flec-SL/Kühlkamp/CTAF recurrence speed, EARLY-AF ablation, DECAAF absolute levels, CARAF at 1 year, and the Hylek INR curve.

## Scenarios (`af_scenarios.csv`)

1. Persistent AF, untreated
2. Metoprolol
3. Diltiazem
4. Digoxin + metoprolol
5. Metoprolol + apixaban
6. Metoprolol + warfarin
7. Cardioversion without an AAD
8. Amiodarone + cardioversion
9. Flecainide + cardioversion
10. PVI in persistent AF
11. Paroxysmal AF, untreated
12. Paroxysmal AF on flecainide + metoprolol
13. PVI in paroxysmal AF

## Shiny app

```r
shiny::runApp("af_shiny_app.R")
```

Tabs:
1. Patient profile (CHA2DS2-VASc, HAS-BLED, substrate, attractor plot)
2. PK
3. Rhythm & rate PD
4. Clinical endpoints
5. Scenario comparison
6. Biomarkers (NT-proBNP, LAVI, fibrosis, LVEF, QTc, QRS, INR, PV conduction)
7. Virtual trial (SAFE-T, EARLY-AF, ARISTOTLE, Flec-SL)
8. Calibration
9. About

## Limitations

- AF burden is a mean-field probability per patient; individual episodes are not simulated.
- AFFIRM, EAST-AFNET 4 and CABANA composite outcomes, and amiodarone organ toxicity, are not modelled.
- Sotalol, dronedarone, propafenone, dabigatran, rivaroxaban and edoxaban are not modelled.
- For research and education only; not for clinical decisions.
