# COPD QSP model — validation report

**Date:** 2026-12-16
**Model validated:** Claude Code (`claude-opus-5-5`, Claude Opus 5.5)
**Directory:** `copd/`
**Verdict:** **FAIL → PASS (v2 rebuild)**
**Toolchain:** R 4.3.3, mrgsolve, shiny/shinydashboard/plotly/DT, Graphviz 2.43.0

---

## 1. Summary

The v1 COPD model had never been run. It failed to compile for two independent
reasons, and when those were patched so it could be characterised, it turned out
to have no disease in it: untreated FEV1 moved by 2 mL over a simulated year,
and blood eosinophils drifted more than threefold away from their stated
baseline because that baseline was not a steady state. 32 of its 52 references
pointed at unrelated papers.

The model, the Shiny app and the reference list were rebuilt. The mechanistic
map was kept — it was the one sound deliverable — and corrected. The new model
has 40 ODE states, an untreated network that is an exact fixed point, and a
`copd_validation_check.R` that asserts all 60 calibration targets from R alone.

---

## 2. What was wrong with v1

### 2.1 It could not compile (two fatal errors)

```
invalid class "mrgmod" object:
  1: Duplicated model names: LAMA_LUNG LAMA_C LAMA_P LABA_LUNG LABA_C LABA_P
     ICS_LUNG ICS_C ICS_P PDE4i_C IL8 NE_sput CRP Eos FEV1 Emph PVR
     AE_cum AE_rate_ann
  2: compartment should not be in $CAPTURE:
     IL8,NE_sput,CRP,Eos,FEV1,Emph,PVR,AE_cum,AE_rate_ann
```

Every one of the 19 compartments was declared twice, once in `$CMT @annotated`
and again in a free-standing `$INIT` block; and nine compartments were listed in
`$CAPTURE`, which mrgsolve rejects. Either error alone makes `mcode()` fail, so
no plot, table or number in the file had ever been produced.

### 2.2 Six parameters collided with mrgsolve's reserved initial-condition syntax

`IL8_0`, `CRP_0`, `Eos_0`, `FEV1_0`, `Emph_0` and `PVR_0` were declared as
parameters, but `<CMT>_0` is how mrgsolve names the initial condition of a
compartment, and compartments `IL8`, `CRP`, `Eos`, `FEV1`, `Emph` and `PVR` all
existed. The names were simultaneously a parameter and an initial condition.

### 2.3 Patched and run, there was no disease

A minimal patch (drop the duplicate `$INIT`, strip compartments from `$CAPTURE`,
rename the six colliding parameters) made it run. One simulated year:

| Scenario | FEV1 start | FEV1 1 y | ΔFEV1 | Eos | Emph % | PVR | mPAP | SpO2 | CAT | Exac |
|---|---|---|---|---|---|---|---|---|---|---|
| Placebo | 55 | 54.94 | −0.06 | 667 | 32.9 | 280 | 23.8 | 97.86 | 11.2 | 1.80 |
| LAMA | 55 | 56.23 | +1.23 | 667 | 32.9 | 277 | 23.6 | 97.88 | 10.8 | 1.80 |
| LAMA+LABA | 55 | 57.40 | +2.40 | 667 | 32.9 | 274 | 23.4 | 97.88 | 10.4 | 1.80 |
| ICS+LABA | 55 | 56.16 | +1.16 | 200 | 30.9 | 277 | 23.6 | 97.87 | 10.6 | 1.67 |
| Triple | 55 | 57.42 | +2.42 | 200 | 30.9 | 274 | 23.4 | 97.88 | 10.2 | 1.67 |
| Triple+PDE4i | 55 | 57.44 | +2.44 | 200 | 30.0 | 274 | 23.4 | 97.88 | 10.1 | 1.62 |

Reading down that table:

1. **No FEV1 decline.** Placebo lost 0.06 % predicted in a year, about 2 mL/yr.
   COPD loses 30–60 mL/yr. The cause is structural: the FEV1 ODE was
   `0.05*(FEV1_target − FEV1) − k_dec*FEV1 − …`, a proportional controller with
   a gain of 0.05/h pulling FEV1 back to a constant target. Its fixed point is
   54.94 regardless of the decline terms, so every disease-progression term in
   the equation — natural decline, inflammation penalty, exacerbation loss — was
   cancelled within hours of being applied. The model could not progress.

2. **Eosinophils were not at steady state.** `dEos/dt = ksyn_Eos − kout_Eos*Eos`
   with `ksyn_Eos = 2.0`, `kout_Eos = 0.003` has a fixed point of 667 cells/µL,
   but the initial condition was 200. Untreated, eosinophils rose 3.3-fold over
   the year for no biological reason. The declared parameter `Eos_0` was never
   used by any equation, so the ICS dose-response sweep that set `Eos_0 = 350`
   to model an "eosinophilic phenotype" changed nothing at all.

3. **Emphysema progressed 10–25× too fast**: 20 → 32.9 % LAA in one year.
   Reported progression is 0.9–1.4 %/yr.

4. **The pulmonary circulation was inert.** PVR moved less than 2 %. The
   declared `mPAP_0 = 26` was never used and disagreed with the 23.8 mmHg the
   `$TABLE` block actually computed.

5. **SpO2 was a constant 97.9 %** in a GOLD 2–3 patient (expected 92–95). Both
   coefficients in the SpO2 expression were roughly 100× too small, so the
   variable could not move.

6. **CAT was 11.2** where symptomatic GOLD 2–3 scores 18–20.

7. **Plasma concentrations were mislabelled by a factor of 1000.** Amounts were
   in ng and volumes in L, so `A/V` is ng/L, but every variable was documented
   and plotted as ng/mL. This mattered for roflumilast, whose `EC50_PDE4i` of
   2.5 ng/mL was compared against a value of 2950 — so the PDE4 inhibitor sat at
   100 % of its maximum effect at all times and `Emax_PDE4i` was unreachable.

8. **Exacerbation effects were far too weak**: triple therapy cut exacerbations
   by 7 % (IMPACT and ETHOS report about 25 %), and roflumilast added 3 %
   (M2-124/125 report 17 %).

9. **Dead parameters**: `k_AE` and `mPAP_0` were declared and never referenced.

### 2.4 The Shiny app carried a second, divergent model

The app did not source the model file; it embedded its own `$PARAM`/`$ODE` copy.
The two had already drifted — the app's `$TABLE` block computed `E_BD_cap` from
`E_LAMA` and `E_LABA`, which are `double`s local to `$ODE` and out of scope in
`$TABLE`. The app also repeated the `$CAPTURE`-of-compartments error. It could
not have started either.

### 2.5 32 of 52 references were wrong

Every PMID was re-fetched from NCBI. 20 resolved to the cited paper; 32 did not.
Examples:

| Cited as | PMID | What that PMID actually is |
|---|---|---|
| GOLD 2023 Report (Agustí, AJRCCM) | 36519857 | Electrocorticography-guided resection in low-grade tumours, *Neurosurgery* |
| COPD phenotypes (Han, AJRCCM 2010) | 20522795 | CPAP vs valsartan in hypertensive sleep apnoea |
| Oxidative stress/HDAC2 (Ito & Barnes, Chest 2009) | 19136406 | Critical-illness-related corticosteroid insufficiency |
| Neutrophil elastase and emphysema (Shapiro 1999) | 10556186 | Lymphoid reconstitution in murine X-linked SCID, *Blood* |
| Exacerbation frequency and decline | 23348970 | Approximate k-fold cross-validation for ridge regression, *Biom J* |
| Pulmonary vascular remodelling | 29876127 | DVT after periacetabular osteotomy |

Several were near-misses off by one or two digits from the real article
(`20522795` vs Han's `20522794`; `12324671` vs Donaldson's `12324669`), which is
consistent with identifiers being written from memory and never checked.

### 2.6 Deliverable counts in the README were wrong

Claimed ~430 map nodes (actual 168), ~26 ODE compartments (actual 19), ~52
references (52 listed, 20 correct).

---

## 3. What v2 does

40 ODE states. The design choices that address the v1 failures directly:

1. **FEV1 is split into a structural state and a reversible component.**
   `FEV1S` declines monotonically; the observed FEV1 is
   `FEV1S * (1 + E_BD − k_rev*(MUC − 1))`. Bronchodilators move the level, not
   the slope, which is the central negative result of UPLIFT and is now a
   validation check rather than an accident.

2. **The untreated network is an exact fixed point.** All 14 biochemical states
   are unchanged to 0.00e+00 relative over a simulated year. Anything that moves
   was designed to move.

3. **Phenotype parameters reach the states they name.** `EOS_SET`, `FEV1_INIT`,
   `EMPH_INIT` and `A1AT_GENE` are each asserted to change the corresponding
   state and to propagate downstream — the checks exist precisely because v1's
   `Eos_0` did neither.

4. **Drugs act through receptor occupancy.** Tiotropium's 24-hour duration comes
   from a 27-hour M3 dissociation half-life (`KOFF_M3`), not from lung
   concentration, which washes out in hours.

5. **The ICS effect is split by HDAC2.** NF-κB transrepression is multiplied by
   HDAC2 activity, which oxidative stress destroys (0.417 of normal in a current
   smoker, 0.757 after cessation); IL-5/eosinophil suppression is not. The blood
   eosinophil gradient in ICS benefit therefore emerges from the mechanism
   instead of being a hard-coded `if (Eos > 300)` switch as in v1.

6. **ICS raises bacterial load** (`FBACT_ICS`), representing the pneumonia signal
   of TORCH, IMPACT and ETHOS, and partly offsetting ICS benefit at low
   eosinophil counts.

7. **Units are consistent**: amounts in µg, volumes in L, so concentrations are
   µg/L = ng/mL throughout, and the PK checks assert them against published Cmax.

8. **Two couplings were deliberately made saturable.** An intermediate build of
   v2 had a runaway loop — NE → mucus → bacteria → NF-κB → IL-8 → neutrophils →
   NE — which at PiZZ gene dose reached 33× normal free elastase and 7.7 %LAA/yr.
   Elastase drive on MUC5AC now uses `2*NE/(1+NE)` and emphysema progression uses
   `sqrt(NE)`; both are 1 at the fixed point, so calibration is unaffected, and
   PiZZ now sits at 2.16 %LAA/yr, about twice PiMM. This is recorded because it
   was a real failure mode found by testing a phenotype, not by inspection.

---

## 4. Validation results

`Rscript copd_validation_check.R` → **62 checks, 62 passed, 0 failed.**

Selected results (full output is produced by the script):

| Quantity | Source | Target | Model |
|---|---|---|---|
| Tiotropium Cmax | inhaled 18 µg | ~5 pg/mL | 4.97 pg/mL |
| Salmeterol Cmax | inhaled 50 µg bid | 100–200 pg/mL | 95.9 pg/mL |
| Roflumilast Cmax | 500 µg qd | 3.5–5 ng/mL | 3.57 ng/mL |
| N-oxide / parent AUC | — | ~8–10× | 8.01× |
| Azithromycin Cmax | 250 mg qd | 240–400 ng/mL | 281 ng/mL |
| FEV1 decline, smoker | Lung Health Study | 54 mL/yr | 54.4 mL/yr |
| FEV1 decline, quitter | Lung Health Study | 31 mL/yr | 29.1 mL/yr |
| Emphysema progression | ECLIPSE/COPDGene | 0.9–1.4 %LAA/yr | 1.19 |
| Exacerbation rate | — | 1.1–1.4 /yr | 1.35 |
| CAT, symptomatic GOLD 2–3 | — | 18–20 | 19.0 |
| SpO2 / mPAP | — | 93–95 / 20–25 | 93.7 / 22.1 |
| HDAC2, smoker → ex-smoker | Ito 2005 | falls with oxidant load | 0.417 → 0.757 |
| Trough FEV1, tiotropium | UPLIFT | +87 to +103 mL | +105 mL |
| Trough FEV1, salmeterol | TORCH | +42 mL | +51 mL |
| Trough FEV1, LAMA+LABA | class | +150 to +200 mL | +151 mL |
| Exacerbation RR, tiotropium | UPLIFT | 0.86 | 0.869 |
| Exacerbation RR, salmeterol | TORCH | 0.85 | 0.847 |
| Triple vs LAMA/LABA | IMPACT, ETHOS | 0.75–0.76 | 0.771 |
| + roflumilast | M2-124/125 | 0.83 | 0.839 |
| + azithromycin | Albert 2011 | 0.83 | 0.834 |
| LAMA effect on decline | UPLIFT (null) | no change | 2.2 mL/yr |
| Eos gradient 75→500 /µL | IMPACT post hoc | benefit rises | 0.801 → 0.728 |
| Acute exacerbation CRP peak | — | 15–40 mg/L | 21.3 |
| Acute exacerbation FEV1 nadir | — | −100 to −200 mL | −143 mL |
| PiZZ emphysema vs PiMM | — | ~2× | 1.93× |
| PiZZ FEV1 decline | — | 80–130 mL/yr | 82.3 mL/yr |

### Misses, recorded rather than tuned away

* **ICS/LABA vs placebo exacerbation RR: TORCH 0.75, model 0.653.** The ICS
  channel is calibrated to IMPACT and ETHOS, which enrolled a more
  exacerbation-prone, higher-eosinophil population than TORCH. One ICS potency
  cannot match both; the IMPACT/ETHOS era was chosen because the model's
  eosinophil gradient is calibrated there.
* **Triple vs ICS/LABA: IMPACT 0.85, model 0.899.** The model's LAMA benefit runs
  through mucus output, which ICS/LABA has already lowered, so adding LAMA on
  that background gives diminishing returns.
* **Triple vs LAMA/LABA trough FEV1: ETHOS +44 mL, model +20 mL.**
* **Eosinophil gradient spans 0.80–0.73 where IMPACT's post hoc spans about
  0.88–0.70.** Direction and monotonicity are right; the span is narrower.

---

## 5. Shiny app

Rebuilt. It now sources `copd_mrgsolve_model.R` rather than carrying its own
copy, so the dashboard and the published model cannot diverge. Eight tabs:
patient profile, pharmacokinetics (plasma, epithelial lining fluid and receptor
occupancy), lung function, inflammatory biomarkers, clinical endpoints,
structure and pulmonary circulation, scenario comparison, exacerbation risk and
the eosinophil gradient.

Tested with `shiny::testServer` across three input states — a calibration
patient, a severe PiZZ heavy smoker who quits at day 120 with an acute
exacerbation challenge, and a mild never-smoker — forcing all 33 outputs in each:

```
SHINY testServer: 99 outputs rendered, 0 errors
```

All eight tabs were then driven in headless Chromium against a running server:
0 `shiny-output-error` nodes and 0 JavaScript errors, with 54 Plotly figures
rendered across the eight tabs.

Two bugs were found and fixed during that testing:

* `source()` evaluates in the global environment by default, so the
  `COPD_SOURCE_ONLY` guard set inside the app file was not visible and the model
  file ran its entire demonstration block on every app start.
* **The patient sliders overrode scenario parameters.** `copd_run()` gives the
  phenotype override precedence, so the sidebar's cessation-day slider replaced
  the `QUIT_DAY = 0` that scenarios 9 and 10 set for themselves. Both
  smoking-cessation arms were silently running as non-cessation arms and
  returning traces numerically identical to scenarios 1 and 6 — which is how the
  bug was caught, by reading the Plotly traces out of the live page rather than
  trusting the screenshot. Scenario parameters now win over the sliders, and two
  checks were added to `copd_validation_check.R` so the arms cannot collapse
  together again unnoticed.

---

## 6. Mechanistic map

The map was the one v1 deliverable worth keeping — the biology is broad and
largely correct. It was corrected rather than redrawn:

* **Inhibition is now drawn as inhibition.** 16 edges that represent blockade or
  suppression had been drawn with ordinary arrowheads (distinguished only by an
  undocumented dashed style); they now carry `arrowhead=tee`, and a legend
  cluster states the convention.
* **Factual corrections**: triple-therapy exacerbation reduction "≥50 %" → 15–25 %
  vs LAMA/LABA, which is what IMPACT and ETHOS report; roflumilast Cmax 7 → 4–5
  ng/mL; tiotropium clearance 235 mL/min (renal) → total ~880 mL/min with renal
  ~326; salmeterol trough FEV1 gain "120–200 mL" → 40–200 mL depending on agent.
* **The eosinophil threshold was removed.** The ICS node said "If blood Eos ≥300",
  the same hard switch that was wrong in the v1 code; it now states that benefit
  rises continuously with eosinophil count.
* **HDAC2 gating added** to the GR → NF-κB edge, with the smoker and ex-smoker
  values the model uses, and the ICS type-2 node labelled HDAC2-independent.
* The tiotropium → M3 edge now carries the dissociation half-life that the model
  actually uses.

Re-rendered: 168 nodes, 210 edges, 13 clusters (the README had claimed ~430
nodes and 12 clusters). Graphviz 2.43 refused to rank the graph when the HDAC2
gate was added as a separate node (`trouble in init_rank`), so the gating is
carried on the existing GR → NF-κB edge instead; this was isolated by bisecting
the edits against the original file, which renders cleanly.

---

## 7. References

Discarded and rebuilt. 77 references in 13 sections. Every PMID was fetched from
NCBI eSummary on 2026-12-16 and its title, first author, journal and year checked
against the citation printed in the file. **77 of 77 match.** Each entry carries
a note saying what the model takes from it, so the calibration targets can be
traced to their source.

---

## 8. Files changed

| File | Change |
|---|---|
| `copd_mrgsolve_model.R` | rebuilt (v2, 40 states, 10 scenarios, calibration block with misses) |
| `copd_validation_check.R` | new — 62 assertions run from R |
| `copd_shiny_app.R` | rebuilt — sources the model file, 8 tabs |
| `copd_references.md` | rebuilt — 77 verified references |
| `copd_qsp.dot` | corrected — inhibition arrowheads, legend, factual fixes, HDAC2 gating |
| `copd_qsp.svg` / `copd_qsp.png` | re-rendered |
| `README.md` | rewritten to match the deliverables |
| `copd_validation_report.md` | this file |
