# CTEPH QSP model — validation report

**Model:** Chronic Thromboembolic Pulmonary Hypertension (`chronic-thromboembolic-pulmonary-hypertension/`)
**Validated:** 2026-12-15 · Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Verdict:** **FAIL → PASS (v2 rebuild, 1 held-out miss recorded)**
**Position in the queue:** 98 / 416

---

## Summary

The v1 model **had never been run.** It did not compile, for two independent
reasons, so no number in its README, and nothing in its Shiny app, had ever been
produced by an ODE solver. Once it was patched enough to build, the equations
turned out to describe a disease in which no drug does anything: riociguat,
macitentan, treprostinil and their combination all produced *bit-identical*
trajectories to no treatment at all, while the untreated patient spontaneously
improved. The reference list named the wrong paper 49 times out of 60.

v2 is a rebuild on a parallel-bed Poiseuille resistance law with an exact fixed
point, real-unit PK, and seven parameters fitted to CHEST-1, MERIT-1 and CTREPH.
It reproduces 17 of 18 checks, 10 of 11 of them held out of the fit.

---

## 1. The v1 model did not compile

```
invalid class "mrgmod" object: 1: Duplicated model names: DEPOT_RIO C1_RIO ... sixMWD
invalid class "mrgmod" object: 2: compartment should not be in $CAPTURE:
    ET1,cGMP,cAMP,TB,PVR_fixed,PVR_var,mPAP,CO,SaO2,RV_work,BNP,sixMWD
```

All 22 compartments were declared in **both** `$CMT` and `$INIT`, which mrgsolve
counts as duplicate declarations, and 12 of them were additionally listed in
`$CAPTURE`, which mrgsolve refuses because a compartment is already an output.
`cteph_shiny_app.R` carried a **second, separately written copy** of the model
with the same two defects, so the dashboard could not start either.

The README's compartment table was also wrong on its own terms: it listed 19
compartments and omitted the three absorption depots, so the model it described
had 22.

## 2. Patched to run, the model had no pharmacology at all

Fixing only the declarations and integrating the system (independently
transcribed to Python and solved with RK4, then confirmed in R) gives:

| scenario | PVR wk52 | mPAP | CO | 6MWD | BNP |
|---|---|---|---|---|---|
| no treatment | 650 | 38.52 | 3.51 | 344.3 | 125.0 |
| anticoagulation only | 650 | 38.52 | 3.51 | 344.3 | 125.0 |
| riociguat 2.5 mg TID | 650 | 38.52 | 3.51 | 344.3 | 125.0 |
| macitentan 10 mg QD | 650 | 38.52 | 3.51 | 344.3 | 125.0 |
| riociguat + macitentan | 650 | 38.52 | 3.51 | 344.3 | 125.0 |

Five scenarios, one trajectory. The causes:

1. **A factor-1000 unit error in every drug.** Doses were given in mg into
   volumes in L, but the resulting amount/volume was read as ng/mL. Riociguat
   2.5 mg TID reached a steady-state "concentration" of **0.097 ng/mL** against
   an `EC50_RIO` of 2.5 — 3.7 % of Emax. Macitentan reached 0.233 against an
   `EC50_ERA` of 0.8; treprostinil 0.036 against 3.0. The real steady-state
   riociguat concentration is about 173 ng/mL.

2. **The variable PVR compartment collapsed in the first week, treated or not.**
   `dxdt_PVR_var = kin_PVRv*ET1_ratio - kout_PVRv*(cGMP_ratio + cAMP_ratio +
   ERA_eff)*PVR_var` is dimensionally inconsistent: at baseline the production
   term is 0.01 dyn·s/cm⁵ per hour and the loss term is 0.008 × 2 × 350 = 5.6
   per hour. PVR_var fell 350 → 100 (its floor) within days in *every* arm,
   where a derivative clamp pinned it. The entire "variable, drug-responsive"
   half of the resistance was gone before any drug could act on it, which is why
   all arms coincide.

3. **Untreated CTEPH got better.** With both of the above, "no treatment" ran
   mPAP 46 → 38.5, BNP 180 → 125 and 6MWD 342 → 344 — a disease that resolves
   on its own, in a model whose README promises a −20 m/year decline.

4. **Thrombotic burden was a dangling state.** `TB` appeared in no other
   equation. It also *fell* without anticoagulation (0.75 → 0.60, since
   `kform/(kform+kdeg)` = 0.6) and fell further with it (→ 0.375), the opposite
   of the README's "stable, no regression".

5. **PEA and BPA converged to the same answer.** `PVRf_target = PVR_fixed *
   (1-PEA_reduction) * (1-BPA_reduction)` makes the target proportional to the
   *current* state, so the equation is exponential decay to the 80 dyn·s/cm⁵
   floor regardless of the procedure. A 70 % endarterectomy and five 12 % BPA
   sessions both ended at exactly 80.

6. **Scenario 7 could never have run.** It passed `PVR_fixed`, `mPAP`, `CO`,
   `SaO2`, `BNP` and `sixMWD` to `param()`. Those are compartments, not
   parameters.

7. The M-1 and ACT-132577 metabolite equations multiplied an amount-to-amount
   transfer by a spurious volume ratio `V1/V_met`.

## 3. References

`scripts/validate_refs.py` reported **11 of 60** PMIDs pointing at the paper
they were cited as. Among the mismatches: PMID 22318663, cited as Quarck's
endothelin-1 paper, is *"Change in physical activity and weight in relation to
retirement: the French GAZEL Cohort Study"*; PMID 17376499, cited as a
pulmonary-vascular fibrosis paper, is about trichloroethene albumin adducts; and
PMID 31857787, cited as a *Eur Heart J Suppl* CTEPH reference, is a survey of
the Hydradephaga beetle fauna of Cape Breton Island. Two entries had no PMID at
all. The list also attributed MERIT-1 to "Meyer 2022" and CTREPH to 2018; MERIT-1
is Ghofrani 2017, retracted and republished in 2024, and CTREPH is 2019.

The list was rebuilt from PubMed records and now carries **81 references, 81/81
verified**.

While doing this I found a bug in `scripts/validate_refs.py` itself. A fix made
during the 2026-12-15 chronic-pyelonephritis validation stripped `", et al."`
from citations to stop the period in `al.` splitting the title — but it stripped
the period that separated the authors from the title as well, so
`Humbert M, et al. Title. Eur Heart J.` collapsed to `Humbert M Title. Eur Heart
J.` and the **journal** was read as the cited title. That flagged 20 correct
references here as mismatches. The script now replaces `", et al."` with a
period and, where the library's own `**bold**` title markers are present, reads
the title from those instead of guessing at sentence boundaries.

---

## 4. What v2 is

24 ODE compartments (10 drug PK, 14 disease and physiology), time in hours,
drug amounts in µg and volumes in L so concentrations are ng/mL.

**Resistance.** The central equation is a parallel-bed Poiseuille law:

```
PVR = 80 / (patent · radius⁴)
patent = 1 − CLOT − OBS          (fraction of the bed not obstructed)
radius = 1 − REM − TONE          (lumen of the vessels still open)
```

This is what the v1 model was missing. The fourth power is why a modest
vasodilation of the surviving bed produces a large fall in PVR, and it is why
endarterectomy (which restores *patency*) and drugs (which restore *radius*) are
not interchangeable and do not saturate each other.

**Obstruction.** Fresh thrombus `CLOT` either lyses or organises into `OBS`.
`KRES = 0`: organised, endothelialised fibrotic obstruction does not resolve
spontaneously — that is what makes CTEPH chronic. It changes only when a
procedure removes it, or when new thrombus organises into it, which
anticoagulation suppresses.

**Small vessels.** `REM` is structural narrowing driven by ET-1 signalling and
by the shear the obstructed bed imposes on the vessels that remain; it regresses
slowly, faster under sustained cGMP/cAMP signalling. `TONE` is reversible
vasoconstriction. Plasma `ET1` *rises* under an ET-receptor antagonist, because
ET-B-mediated clearance is blocked, while ET-1 *signalling* falls — v1 had this
backwards in its map.

**Right ventricle.** Stroke volume comes from an afterload-sensitive RV function
curve, `SV = SV_MAX · RVF / (1 + (PVR/PVR50)^1.6)`. Wall stress is Laplace,
relieved by hypertrophy, `mPAP / (20 · (RVH/RVH0)^0.5)`; the excess over normal
drives RV mass, interstitial fibrosis and contractile loss, all slow and only
partly reversible. That is why a procedure's haemodynamic benefit appears within
days but walk distance keeps improving for a year.

**The baseline is an exact fixed point.** Every zero-order production constant
is back-solved in `$MAIN` from the baseline state, and the RV-arterial coupling
is solved there by damped fixed-point iteration. A ten-year simulation of an
untreated, anticoagulated patient moves PVR by 0.00 dyn·s/cm⁵ and 6MWD by
1.1 × 10⁻¹³ m.

| baseline (CHEST-1 riociguat arm) | model |
|---|---|
| obstructed fraction / small-vessel narrowing | 0.620 / 0.281 |
| PVR | 790 dyn·s/cm⁵ (9.87 WU) |
| mPAP / PCWP / mRAP | 45.0 / 9.0 / 10.4 mmHg |
| cardiac output / index | 3.64 L/min / 2.02 L/min/m² |
| SaO₂ | 89.9 % |
| NT-proBNP | 1508 pg/mL |
| 6MWD | 342 m |

### Pharmacokinetics

All PK is literature-fixed, not fitted, and reproduces the labels:

| | model (steady state) | source value |
|---|---|---|
| riociguat 2.5 mg TID | Cmax 207, Cavg 173 ng/mL, AUCτ 1386 ng·h/mL, t½ 15.4 h | CL/F 1.8 L/h → AUC₀₋₂₄ 4167; model 4158 |
| M-1 | Cavg 42 ng/mL (0.24 × parent) | minor active metabolite |
| macitentan 10 mg QD | Cmax 181, Cavg 112 ng/mL, t½ 21.5 h | CL/F 3.7 L/h, Vss/F 50 L |
| ACT-132577 | Cavg 222 ng/mL (1.98 × parent), t½ 46 h | ~2 × parent exposure, t½ 48 h |
| treprostinil 30 ng/kg/min SC | Cavg 4.98 ng/mL | CL 25 L/h, 70 kg |

### Calibration

Seven parameters are fitted; everything else is literature-fixed or follows from
the fixed-point algebra. The fit **decomposes exactly** — NT-proBNP and 6MWD are
pure read-outs that nothing else depends on — so no general optimiser is needed:
each drug EC50 is found by one-dimensional root finding on one PVR anchor, and
the four read-out shape parameters are then solved in closed form.

| parameter | fitted value | anchor |
|---|---|---|
| `EC50_RIO` | 189.9 ng/mL | CHEST-1 ΔPVR wk16 = −226 |
| `EC50_ERA` | 57.2 ng/mL | MERIT-1 PVR ratio wk16 = 0.73 |
| `EC50_TRE` | 6.29 ng/mL | CTREPH ΔPVR wk24 = −206 |
| `K6_MAX`, `K6_DO2` | 722.2 m, 3.643 | CHEST-1 6MWD 342 m and Δ +39 m |
| `BNP_MIN`, `KB_BNP` | 474.5, 1.599 | CHEST-1 NT-proBNP 1508 and Δ −291 |

At the licensed doses this puts riociguat at ~48 %, macitentan at ~81 % and
treprostinil at ~44 % of maximal effect — plausible for drugs titrated to
maximum tolerated dose.

---

## 5. Results

**17 of 18 checks pass** (7 fitted anchors, 11 held out; tolerance 1.5×).

| check | observed | model | |
|---|---|---|---|
| CHEST-1 ΔPVR wk16 (dyn·s/cm⁵) | −226 | −226.00 | fitted |
| CHEST-1 Δ6MWD wk16 (m) | +39 | +37.5 | fitted |
| CHEST-1 ΔNT-proBNP wk16 | −291 | −290.4 | fitted |
| CHEST-1 baseline 6MWD / NT-proBNP | 342 / 1508 | 342 / 1508 | fitted |
| MERIT-1 PVR ratio wk16 | 0.73 | 0.730 | fitted |
| CTREPH ΔPVR wk24 | −206 | −206.0 | fitted |
| CHEST-1 ΔmPAP wk16 (mmHg) | −4 | −4.6 | held out |
| CHEST-1 ΔCI wk16 (L/min/m²) | +0.5 | +0.45 | held out |
| CHEST-2 Δ6MWD wk52 (m) | +50 | +45.0 | held out |
| MERIT-1 Δ6MWD wk24 (m) | +34 | +41.2 | held out |
| CTREPH Δ6MWD wk24 (m) | +45 | +35.0 | held out |
| Madani PEA PVR ratio | 0.35 | 0.34 | held out |
| Madani PEA mPAP (mmHg) | 26 | 26.2 | held out |
| Mizoguchi BPA mPAP (mmHg) | 24 | 28.9 | held out |
| Mizoguchi BPA PVR ratio | 0.35 | 0.35 | held out |
| RACE riociguat PVR ratio wk26 | 0.76 | 0.70 | held out |
| **RACE BPA PVR ratio wk26** | **0.60** | **0.38** | **held out — MISS** |

The post-PEA haemodynamics are worth noting because nothing in the model was
tuned to them: clearing 85 % of the organised obstruction gives PVR 0.34 × the
baseline and mPAP 26.2 mmHg, against Madani's 0.35 and 26 mmHg. That falls out
of the Poiseuille law and the RV function curve on their own.

### The recorded miss

**RACE BPA at week 26 (0.38 vs 0.60).** The model's BPA is about twice as
effective as the BPA arm of RACE at the same time point, while matching the
Japanese series (Mizoguchi) almost exactly. The two observations genuinely
disagree with each other — RACE's BPA arm used fewer sessions over a shorter
window than the Japanese refined-BPA protocol — and the model's single
`bpa_frac` per session cannot be both. It is left as a miss rather than tuned
away, and the dashboard exposes `bpa_frac` so the difference can be explored.

### Structural checks (all pass)

- no negative states anywhere in any scenario;
- obstruction never exceeds `OCC_MAX`; SaO₂ stays within 60–99 %;
- untreated disease **progresses** off anticoagulation (PVR 790 → 1178, 6MWD
  342 → 284 over two years) and is exactly stationary on it;
- PEA benefit is durable to two years (PVR ratio 0.34 at week 1, 0.24 at week
  104) — v1's obstruction regrew;
- plasma ET-1 rises on an ERA (3.80 → 5.80 pg/mL) while signalling falls;
- combination beats either monotherapy (PVR 458 vs 564 / 577);
- riociguat dose-response is monotone (673 > 623 > 595 > 576 > 564 across
  0.5–2.5 mg).

### Robustness

A sweep of **1089 virtual patients** across the full range of all four patient
sliders (obstructed fraction 0.20–0.85, small-vessel narrowing 0.02–0.40, RV
fibrosis 0.02–0.45, RV mass 25–75 g/m²) produces no non-finite value and a worst
one-year PVR drift of 2.7 × 10⁻¹². Two defects were found and fixed by that
sweep and did not exist in v1 only because v1 never ran:

- the baseline RV-arterial coupling iteration **oscillated and diverged to NaN**
  for severely obstructed patients, where the RV alternates between collapsed
  and recovered; it is now under-relaxed;
- the hypertrophy and fibrosis on-rates **divided by zero** for any patient whose
  baseline wall stress is already normal, turning every state into NaN; both are
  now guarded, and such a patient's RV mass and fibrosis simply relax to normal,
  which is the right answer.

---

## 6. Shiny app

Rewritten to `source("cteph_model_code.R")` — there is now exactly one set of
equations in the directory. Nine tabs; **38 of 38 outputs** render in
`testServer` across six input combinations (no drugs, no anticoagulation, PEA,
BPA, everything at once, extreme and mild patients), and all nine tabs load in
headless Chromium with **zero console errors** and zero output errors.

`mrgsolve` is attached before `shiny` and every guard is written `shiny::req()`,
so `mrgsolve::req()` cannot mask it — the failure mode that silently killed two
tabs in the chronic-subdural-haematoma model.

## 7. Map

Re-rendered: 164 nodes, 207 edges, 13 content clusters plus a legend. Three changes:

- `splines=ortho` → `splines=spline`; orthogonal splines hide every edge label,
  so the map's own annotations were invisible;
- an edge asserting that riociguat *lowers* plasma endothelin-1 was removed —
  it does not, and the model contains no such effect;
- a new cluster documents the implemented v2 system: the 24 compartments, the
  resistance law, the RV coupling, and the fact that PEA/BPA act on patency
  while drugs act on radius.

---

## 8. Recorded limitations

- **`BNP_MIN` = 475 pg/mL.** The NT-proBNP curve is anchored on two CHEST-1
  points, and fitting both forces the value at normal wall stress up to about
  475 pg/mL, well above a healthy adult's. NT-proBNP in CTEPH is very high but
  moves only ~19 % for a 29 % fall in PVR, and a power law through both anchors
  cannot also pass near a normal baseline. NT-proBNP should be read as a
  within-patient change, not an absolute value.
- **Heart rate is fixed at 78 bpm** and cardiac output moves only through stroke
  volume. There is no chronotropic response, so exercise cannot be simulated.
- **One average patient.** There is no inter-individual variability; `$OMEGA` is
  not used. The four patient sliders cover the phenotype range instead, and the
  1089-patient sweep above is a grid, not a sampled population.
- **BPA is a fixed fraction per session**, not lesion-level. See the RACE miss.
- **No mortality or time-to-clinical-worsening model**, so SERAPHIN- and
  CHEST-2-style event endpoints cannot be reproduced; only their haemodynamic
  and functional endpoints are checked.

---

## Files

| file | what it is |
|---|---|
| `cteph_model_code.R` | the model — sourced by everything else |
| `cteph_calibrate.R` | fits the seven parameters; writes the file below |
| `cteph_calibrated_params.R` | generated; the fitted values |
| `cteph_mrgsolve_model.R` | scenarios, anchor checks, structural checks |
| `cteph_reference_output.txt` | generated; the numbers quoted above |
| `cteph_shiny_app.R` | nine-tab dashboard |
| `cteph_references.md` | 81 references, 81/81 PMID-verified |
| `cteph_qsp_model.dot/.svg/.png` | mechanistic map |
| `cteph_scenarios.png` | generated; the eight scenarios |
