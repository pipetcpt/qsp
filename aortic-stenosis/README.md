# Calcific Aortic Valve Stenosis (CAVS / AS) — QSP Model (v2)

> **Disease category:** Chronic cardiovascular disease · **Abbreviation:** AS / CAVD
> **Directory:** `aortic-stenosis/` · **Model date:** 2026-06-28 · **Validated and rebuilt:** 2026-12-12 (v2)
> Validation report: [`as_validation_report.md`](as_validation_report.md) · checks: [`as_validation_output.txt`](as_validation_output.txt)

---

## Overview

Calcific aortic stenosis is the commonest valve disease of older adults. Once calcification is established it
propagates itself ("calcification begets calcification"): CT calcium score grows by roughly a fifth per year, peak
velocity by about 0.2-0.3 m/s per year, and the left ventricle answers the pressure load with hypertrophy, diffuse
then replacement fibrosis, and eventually a falling ejection fraction. Symptoms mark a steep rise in mortality that only
valve replacement removes.

Every lipid-lowering trial (SALTIRE, SEAS, ASTRONOMER), the anti-resorptive trial SALTIRE2 (denosumab, alendronic acid)
and the vitamin K2 trial BASIK2 failed to slow progression. Lp(a), whose oxidised phospholipids the valve takes up,
is the main remaining medical hypothesis. The v2 model is built so that it **reproduces those null trials** and then
asks what an Lp(a)-lowering drug could do.

## Files

| File | Content |
|------|---------|
| [`as_mrgsolve_model.R`](as_mrgsolve_model.R) | mrgsolve model, 33 ODE states, time in **days** (`source()` it, then `as_model()`) |
| [`as_sim.R`](as_sim.R) | compile-once driver: dosing, 17 scenarios, virtual populations, virtual-trial helpers |
| [`as_validation.R`](as_validation.R) | 58-check validation suite → [`as_validation_output.txt`](as_validation_output.txt), [`as_calibration.csv`](as_calibration.csv) |
| [`as_shiny_app.R`](as_shiny_app.R) | 8-tab Shiny dashboard on the same compiled model |
| [`as_qsp_model.dot`](as_qsp_model.dot) / [`.svg`](as_qsp_model.svg) / [`.png`](as_qsp_model.png) | mechanistic map (15 clusters, ~170 nodes, ODE-state cluster and legend) |
| [`as_references.md`](as_references.md) | 72 references, all PMIDs verified against PubMed |
| [`as_validation_report.md`](as_validation_report.md) | what was wrong in v1, what v2 changed, all results |

```r
setwd("aortic-stenosis"); source("as_sim.R")
df <- as_run("S01")                  # natural history of the index patient, 10 y
as_summary(df, 5)
shiny::runApp("as_shiny_app.R")
```

## Model structure (33 ODE states)

| Block | States | Notes |
|-------|--------|-------|
| PK (13) | rosuvastatin 2-cmt oral; evolocumab and denosumab SC with linear + Michaelis-Menten (target-mediated) elimination; MK-7 oral; ramipril → ramiprilat; Lp(a) antisense SC → liver | label / published PK |
| Lipids (2) | `LDL` (statin inhibits production, PCSK9i raises clearance), `LPA` (ASO inhibits production, PCSK9i raises clearance) | |
| Valve (7) | `OXPL` → `INFL` → `RANKL`; `MGPC` (carboxylated MGP); `OSTEO` (osteogenic VIC programme); `CS` (Agatston AU); `CTX` (bone marker) | `dCS/dt = k·OSTEO·CS·(1 − CS/6000)` |
| LV (6) | `ANG`, `LVMI`, `ECV` (diffuse fibrosis), `LGE` (replacement fibrosis, irreversible), `LVEF`, `NTPRO` | driven by valvulo-arterial impedance |
| Switch (1) | `AVR` (index patient; set by a dose record) | prosthesis EOA 1.8 cm² |
| Cohort (4) | `C_AS` asymptomatic → `C_SS` symptomatic → `C_AVR` / `C_D` | hazards from the native peak velocity |

Haemodynamics are algebraic: AVA falls with calcium score with sex-specific scaling (severe CT thresholds 2,065 AU in
men and 1,274 AU in women both map to AVA ≈ 1.0 cm²); Gorlin gives the mean gradient, `Vmax = √(MPG/2.4)` and
`Zva = (SBP + MPG)/SVI`.

## Scenarios (index patient: 72-year-old man, moderate AS, CS 1,200 AU, Vmax 3.0 m/s)

| ID | Scenario | Vmax at 5 y (m/s) | Alive at 5 y |
|----|----------|------------------:|-------------:|
| S01 | Natural history, symptom-driven AVR | 4.31 | 80.6 % |
| S02 | Rosuvastatin 40 mg | 4.26 | 80.7 % |
| S03 | Rosuvastatin 20 mg + evolocumab | 4.18 | 80.9 % |
| S04 | Denosumab 60 mg Q6M | 4.27 | 80.7 % |
| S05 | MK-7 720 µg/d | 4.26 | 80.7 % |
| S06 | Ramipril 10 mg (LV mass 111 vs 117 g/m²) | 4.33 | 80.6 % |
| S07 | Lp(a) ASO 80 mg monthly (hypothetical) | 4.13 | 80.9 % |
| S08 / S09 | Lp(a) 90 mg/dL, untreated / + ASO | 4.88 / 4.44 | 78.9 / 80.0 % |
| S10 | Early TAVR when Vmax reaches 4 m/s | 4.35 native (11 mmHg across prosthesis) | 82.0 % |
| S11 | Woman, same calcium score | 5.30 | 76.4 % |
| S12 | Bicuspid valve, age 55 | 4.67 | 89.4 % |
| S13 | CKD-like mineral stress (assumption) | 4.88 | 78.9 % |
| S14 / S15 | No AVR available: maximal medical therapy / nothing | 4.02 / 4.31 | 62.7 / 60.4 % |
| S16 / S17 | PARTNER B, inoperable: standard / TAVR (1 y) | — | 52.4 / 69.5 % at 1 y |

## Validation (2026-12-12) — 56/58 checks pass

- **Code**: compiles; 17 scenarios integrate; no negative states; cohort sums to 1; tolerance-independent.
- **Steady state**: with calcification frozen, all 15 disease states are constant for 10 years.
- **PK**: rosuvastatin Cmax 9.7 ng/mL, t½ 18 h; evolocumab Cmax 19.5 µg/mL; denosumab Cmax 7.4 µg/mL, t½ 28 d; MK-7 7.6× accumulation.
- **Lipids / target engagement**: rosuvastatin −47/−52/−55 %; evolocumab −61 % LDL, −28 % Lp(a); pelacarsen phase 2 dose response; denosumab CTX −95 %; MK-7 dp-ucMGP −209 pmol/L (BASIK2 −212).
- **Natural history**: Vmax +0.27 m/s/y, calcium +21 %/y (SALTIRE 21.7 %), Lp(a) top-tertile ratio 1.63 (Capoulade 1.53); Otto, Rosenhek and Pellikka event-free survival.
- **Null trials reproduced**: SALTIRE, ASTRONOMER, SALTIRE2, BASIK2. RIAS LV mass difference 9.3 g (observed 8.4 g).
- **LV and intervention**: LGE +57 %/y, LV mass −18 % after AVR, LGE does not regress (Everett 2018); PARTNER B 1-y mortality 47.6 % vs 30.5 % (observed 50.7 % vs 30.7 %).
- **Recorded misses**: Otto's Vmax > 4 m/s group (54 % vs 21 % event-free at 2 y; it conflicts with Rosenhek and Pellikka, which the model follows), and the FOURIER post hoc evolocumab HR of 0.48 for AS events (model 0.96).

## Limitations

The cohort layer applies one deterministic trajectory to all its members (between-patient variability lives only in the
virtual-trial populations). There is no surgical-risk model, paravalvular leak, valve thrombosis or durability. Flow is
set by LVEF, so paradoxical low-flow low-gradient AS is not represented. The Lp(a)-lowering and maximal-therapy arms are
hypotheses — no outcome trial has reported (Lp(a)FRONTIERS CAVS is ongoing).

*For research and education only; not clinical guidance.*
