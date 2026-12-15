# Validation report — Chronic Rhinosinusitis with Nasal Polyps (CRSwNP)

**Date (UTC):** 2026-12-15
**Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Directory:** `chronic-rhinosinusitis-with-nasal-polyps/`
**Verdict:** FAIL → PASS (v2 rebuild)
**Result:** 54 / 57 automated checks pass; 105 / 105 references verified;
90 / 90 Shiny outputs render and all 9 tabs load in headless Chromium.

---

## 1. What was wrong with v1

### 1.1 The R model had never been run

`mread()` refused to build it:

```
invalid class "mrgmod" object: compartment should not be in $CAPTURE:
EPI,TSLP,ILC2,TH2,IL4,IL5,IL13,IGE,EOSB,EOST,GOBC,TGFB,VEGF,NPS
```

All fourteen disease compartments were listed in `$CAPTURE`, which mrgsolve
rejects because compartments are already in the output. The file could not be
loaded, so none of the figures, tables or "calibration" claims in it had ever
been produced.

### 1.2 Patched, it could not be integrated past day 2.4

Deleting the offending `$CAPTURE` line was enough to compile. Running it then
failed:

```
[lsoda] warning .. internal t = 2.35679 and h_ = 1.84965e-16
[lsoda] 20000 steps taken before reaching tout
[mrgsolve] lsoda returned with negative istate: -1
Error: simulation terminated.
```

### 1.3 The declared "disease steady state" was not a steady state

`$MAIN` set initial conditions it described as the disease steady state. None
of them satisfied their own equation. Evaluating the derivatives by hand at
t = 0 with the shipped parameters:

| State | Initial value | d/dt at t = 0 | Where it was heading |
|-------|---------------|---------------|----------------------|
| `EPI` | 0.40 | −3.81 /day | barrier to 0 within hours |
| `EOSB` | 500 cells/µL | 1.9 in, 50 out | collapse to ~19 cells/µL |
| `IGE` | 300 kU/L | 0.10 in, 9.0 out | collapse to ~3 kU/L |
| `EOST` | 80 AU | 10.6 in, 16 out | falling |
| `NPS` | 5.5 | +23 /day | pinned at the ceiling of 8 within hours |

The nasal polyp score was gaining 23 points per day on an 8-point scale. The
barrier integrity term was the proximate cause of the solver failure: with
`EOST` at its stated baseline, eosinophil damage exceeded repair by 76-fold, so
`EPI` crossed zero and the alarmin feedback diverged.

A related error: `USE_INCS` defaulted to 1, and the INCS term multiplied
cytokine production by `(1 − 0.5)`, but the initial conditions were computed
without it. The model therefore contradicted its own baseline before any
treatment was given.

### 1.4 Pharmacokinetics

Dupilumab clearance was set to 0.50 L/day, which gives a steady-state average
concentration of about 27 µg/mL for 300 mg q2w — roughly a third of the
observed exposure. The dupilumab peripheral compartment mixed units: `D_C1` was
a concentration and `D_P1` an amount, and they were exchanged as if both were
amounts. Every mAb other than dupilumab was one-compartment with a clearance
and volume that together imply a half-life about half the labelled value.

### 1.5 The pharmacology contradicted the trials

v1's effect structure made eosinophil depletion the dominant mechanism of
polyp shrinkage, with each drug given a hand-tuned additive term straight onto
`dxdt_NPS`. That cannot reproduce the trial data: benralizumab removes
essentially all circulating eosinophils and moves the nasal polyp score by
−0.57 (OSTRO), while dupilumab and tezepelumab move it by around −2 (SINUS,
WAYPOINT). v1 also had omalizumab *lowering* total serum IgE, whereas
omalizumab raises total IgE several-fold while suppressing free IgE — it is
free IgE that falls.

### 1.6 The Shiny app

It carried its own second copy of the model (a different, simplified ODE set
from the model file), and required `shinydashboard` and `plotly`, neither of
which is in the project stack.

### 1.7 References

`scripts/validate_refs.py` matched **2 of 60** PMIDs to their cited titles. The
rest pointed at unrelated papers — among them a botulinum-toxin injection
technique, a sternal-measurement forensic study and a paper on HSV-1 latency,
cited as CRSwNP pharmacology.

---

## 2. What v2 is

A 37-compartment model (15 PK + 22 disease) in `mrgsolve`, one time unit
(days) throughout.

### 2.1 Exact baseline by construction

Every production constant is back-solved in `$MAIN` from its loss constant and
the stated baseline, and every driver function is written so that it equals 1
at the baseline. The untreated arm is therefore an exact fixed point: measured
relative drift over two simulated years is **0.000** across all eleven reported
quantities (check A1). Anything that moves in a treated arm is caused by target
engagement, not by the model settling.

### 2.2 The mechanistic claim that makes the trials come out right

The structure is forced by the data. Polyp bulk in this model is
**plasma-protein oedema**, with three weighted sources of vascular leak
(IL-13/IL-4Rα 0.52, mast cell 0.45, eosinophil 0.03) and — the important part —
clearance by **fibrinolysis**, where epithelial t-PA is itself suppressed by
IL-4Rα signalling. Blocking IL-4Rα both shuts the leak and reopens the drain.
Depleting eosinophils does neither, which is why anti-IL-5 moves the polyp
score so little.

Tight-junction loss is likewise made principally an IL-4Rα/STAT6 effect
(`W_DAM13` = 0.70), with eosinophil granule protein the minor term. This is
what stops anti-IL-5 from reversing the barrier defect and therefore from
switching off the alarmin loop.

Th2 priming requires both an IL-4 signal and TSLP-licensed dendritic cells
(`W_DC` = 0.80), which is how anti-TSLP reaches the adaptive arm as well as the
innate one and attains dupilumab-like efficacy.

### 2.3 Behaviours that fall out rather than being imposed

- **Total IgE rises on omalizumab while free IgE collapses.** Free IgE is
  solved from the 1:1 binding equilibrium and the two species are cleared at
  different rates (t½ 2.5 d free, 14 d complexed). Model: free IgE 3.4 % of
  baseline, total IgE 5.1-fold up at week 24.
- **Smell recovers before the polyp shrinks.** Loss of smell has a fast
  inflammatory component and a slow mechanical one; at week 4 on dupilumab the
  fractional improvement in smell is 3.4× that in polyp score (check E10).
- **Relapse on withdrawal.** Stopping dupilumab at week 52 returns the polyp
  score to within 0.23 points of baseline a year later, but it is still
  2.3 points below baseline 12 weeks after stopping.

### 2.4 Parameter estimation

Twenty-five structural parameters were fitted by L-BFGS-B against twenty-two
targets: the placebo-adjusted nasal polyp score and nasal congestion
differences from the five pivotal trials, the blood-eosinophil response of
three of them, and the baseline severity of the trial population. The objective
fell from 85.6 to 2.52. All PK parameters, all turnover rates and all binding
constants were set from the literature and **not** fitted.

---

## 3. Validation results

`Rscript crsnp_validate.R` → `crsnp_validation_results.csv`.

| Group | Pass | n | What it covers |
|-------|------|---|----------------|
| A structural | 8 | 8 | compiles, no negative states, exact steady state, baseline severity |
| B pharmacokinetics | 10 | 10 | steady-state exposure and terminal half-life of all five mAbs |
| C target engagement | 7 | 8 | free IL-5 / TSLP / IgE, eosinophil depletion, total-IgE rise |
| D calibrated efficacy | 8 | 8 | the trial differences the model was fitted to |
| E held-out endpoints | 9 | 10 | Lund-Mackay, SNOT-22, smell, UPSIT, trial ordering |
| F behaviour | 12 | 13 | withdrawal, steroid burst, INCS removal, healthy fixed point, dose-response |
| **Total** | **54** | **57** | |

### Headline efficacy, model vs trial (placebo-adjusted)

| Trial | Drug | Week | Endpoint | Trial | Model |
|-------|------|------|----------|-------|-------|
| SINUS-24 / SINUS-52 | dupilumab | 24 | ΔNPS | −2.06 / −1.80 | −1.83 |
| WAYPOINT | tezepelumab | 52 | ΔNPS | −2.07 | −2.34 |
| SYNAPSE | mepolizumab | 52 | ΔNPS | −0.73 | −0.71 |
| OSTRO | benralizumab | 40 | ΔNPS | −0.57 | −0.71 |
| POLYP 1 / POLYP 2 | omalizumab | 24 | ΔNPS | −1.14 / −0.59 | −0.66 |
| SINUS | dupilumab | 24 | Δcongestion | −0.89 / −0.87 | −0.96 |
| WAYPOINT | tezepelumab | 52 | Δcongestion | −1.03 | −0.86 |
| OSTRO | benralizumab | 40 | Δnasal blockage | −0.27 | −0.19 |

### Held out from the fit

| Trial | Endpoint | Trial | Model |
|-------|----------|-------|-------|
| WAYPOINT | ΔLund-Mackay, wk 52 | −5.72 | −6.28 |
| SINUS-24 / 52 | ΔLund-Mackay, wk 24 | −7.44 / −5.13 | −6.00 |
| WAYPOINT | ΔSNOT-22, wk 52 | −27.26 | −22.40 |
| WAYPOINT | Δloss of smell, wk 52 | −1.00 | −0.98 |
| SINUS-24 | ΔUPSIT, wk 24 | +10.56 | +12.35 |
| POLYP 1 / 2 | ΔSNOT-22, wk 24 (adjusted) | ≈ −16 / −15 | −17.0 |

---

## 4. What the model still gets wrong

These three checks fail and are left failing rather than tuned away.

**C4 — dupilumab lowers blood eosinophils far too much (−79 % at week 24;
clinically dupilumab leaves blood eosinophils roughly unchanged, often with a
transient rise).** This is the price of the structure in §2.2: the model
reaches dupilumab's polyp effect by collapsing the whole type 2 network,
including IL-5 and therefore eosinophilopoiesis. A faithful model would need an
IL-5 source that survives IL-4Rα blockade, and the eosinophil-trafficking
block that explains dupilumab's transient blood eosinophilia is absent
entirely.

**E8 — mepolizumab's SNOT-22 benefit is under-predicted (−5.7 vs about −13
adjusted in SYNAPSE).** The model's symptom score is driven by polyp bulk,
oedema, mucus and mast-cell mediators; anti-IL-5 moves little of that. The
trials say eosinophil depletion improves symptoms more than it improves polyp
size, and the model has no channel for that.

**F3 — a 14-day oral corticosteroid burst shrinks the polyp by only 0.34
points by week 3, against roughly 1 point clinically.** The polyp regression
rate is a single time constant pinned by the biologic trials' time courses, and
it is too slow to reproduce how quickly a steroid burst debulks a polyp. The
model has one polyp compartment where the biology has at least two (a rapidly
reversible oedematous fraction and a slow stromal one).

### Structural limitations recorded, not fixed

- **No placebo response.** The untreated arm is an exact fixed point, so model
  changes must be compared with placebo-*adjusted* trial differences, never
  with the raw within-arm changes in the papers.
- **Scale invariance (check F12).** Because every driver is written as
  `x / BL_x` and every production constant is back-solved as `kout * BL_x`,
  changing a patient's stated baseline *level* of a normalised state changes the
  reported biomarker and nothing else — the polyp trajectory is bit-identical.
  A type 2-high and a type 2-low patient respond the same. Response
  heterogeneity therefore has to be expressed as parameter variation, which is
  what `crsnp_vp.R` does; the sliders for IL-13, blood and tissue eosinophils
  in the Shiny app change the displayed biomarkers only. Removing this would
  require solving each patient's steady state numerically from absolute
  parameters rather than back-solving from stated baselines.
- Anti-IL-5 arms in the virtual population show a slightly *inverted* gradient
  across the fibrosis tertiles (−0.62 oedematous vs −0.77 fibrotic), the
  opposite of the IL-4Rα/TSLP/IgE arms. This is an artefact of the fibrosis
  term and is not clinically supported.
- No AERD / NSAID-exacerbated respiratory disease arm, no asthma compartment,
  no surgical-revision hazard model, and surgery itself is not implemented as
  an event (the helper stub is unused).

---

## 5. Virtual population

`Rscript crsnp_vp.R 120` samples the parameters that actually determine
response (irreversible fibrotic share, fibrinolytic recovery, polyp regression
rate, mast-cell dependence of oedema, attainable IL-4Rα blockade, mAb
clearance, total IgE, polyp burden), relaxes each patient to their own
untreated steady state, applies the trials' NPS ≥ 5 entry criterion, and
reports responder rates:

| Arm | ΔNPS mean | ≥ 1-point responders | SNOT-22 MID (8.9) met |
|-----|-----------|----------------------|------------------------|
| none | 0.00 | 0 % | 0 % |
| omalizumab | −0.65 | 12.5 % | 0 % |
| tezepelumab | −2.19 | 98.3 % | 100 % |

Response falls monotonically with the fibrotic share of the polyp for
dupilumab (−2.00 → −1.34), tezepelumab (−2.29 → −1.95) and omalizumab
(−0.80 → −0.50), and is flat across baseline blood eosinophil tertiles, as the
scale-invariance limitation above predicts.

---

## 6. References

Rebuilt from scratch. `python3 scripts/validate_refs.py` now reports
**105 / 105 verified** (was 2 / 60). Every PMID was selected by PubMed search
and the citation line generated from the E-utilities record, so titles,
journals, years, volumes and pages are byte-exact. Thirteen sections plus a
25-row calibration-anchor table in which every number was read from the
abstract it is attributed to.

Note on the checker: `scripts/validate_refs.py` strips `et al.` before
splitting the citation into author / title, which collapses the author block
into the title field and makes any citation using `et al.` fail. The file
therefore lists the first three PubMed authors without `et al.`, which is the
convention the other validated models in this library already use.

---

## 7. Shiny app

Rewritten. It now **sources** `crsnp_mrgsolve_model.R` instead of embedding a
second copy, and uses only packages in the project stack (shiny, mrgsolve,
dplyr, tidyr, ggplot2, DT). Nine tabs: patient profile, pharmacokinetics,
type 2 biology, eosinophils & IgE, clinical endpoints, scenario comparison,
trial calibration, surgery & withdrawal, biomarkers.

`crsnp_shiny_test.R` exercises every output in `shiny::testServer` across six
input combinations including extreme phenotypes and a 104-week run
(**90 / 90 outputs render**), then launches the app and screenshots all nine
tabs in headless Chromium (**9 / 9 load**, one 404 for a favicon).

All non-ASCII characters were removed from the five R files: the app title
rendered as `CRSwNP QSP Model <e2><80><94> ...` when run outside a UTF-8
locale, the same defect found in several earlier models in this library. The
model now loads and runs under `LC_ALL=C`.

---

## 8. Map

See the regenerated `crsnp_qsp_model.dot` / `.svg` / `.png`. The v1 map had
**zero inhibition arrowheads** — every drug-blockade and negative-feedback edge
was drawn with a normal arrowhead, stating the opposite of what the model does
— and used `splines=polyline`, which suppressed edge-label placement. Both were
corrected and the map redrawn against the v2 ODEs: 204 nodes, 12 clusters,
277 edges, of which **52 now carry `arrowhead=tee`**. Nodes that no longer
exist in v2 were removed (montelukast and CysLT1R, the AERD/COX arm, the
neurogenic cluster, periostin, FeNO). Twenty-three edges had their direction
or sign corrected; among them `IL4Ra -> IL4` and `IL4Ra -> IL13` pointed the
wrong way (the ligand binds the receptor), benralizumab was drawn as blocking
IL-5 signalling rather than killing eosinophils by ADCC, and a single node
conflated free with total IgE — it is now split into total, free and
complexed with their two distinct clearance paths drawn separately.

---

## 9. Files

| File | Status |
|------|--------|
| `crsnp_mrgsolve_model.R` | rewritten (v2, 37 ODEs) |
| `crsnp_validate.R` | new — 57 checks |
| `crsnp_validation_results.csv` | new |
| `crsnp_vp.R` | new — virtual population |
| `crsnp_vp_results.csv` | new |
| `crsnp_shiny_app.R` | rewritten — sources the model, 9 tabs |
| `crsnp_shiny_test.R` | new — testServer + Chromium |
| `crsnp_references.md` | rebuilt — 105/105 verified |
| `crsnp_qsp_model.dot` / `.svg` / `.png` | corrected and re-rendered |
| `README.md` | rewritten |
