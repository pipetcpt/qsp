# Chronic hyperkalaemia QSP model — validation report

**Date (UTC):** 2026-12-14 · **Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Model:** `chronic-hyperkalemia/` · **Verdict:** FAIL → PASS (v1.1, 2 misses recorded)

Reproduce with:

```bash
Rscript hk_validate.R                     # structure, anchors, misses -> hk_validation_anchors.csv
Rscript hk_shiny_test.R                   # every Shiny output under testServer
python3 hk_reference_model.py             # the Python reference report
python3 ../scripts/validate_refs.py hk_references.md
```

---

## 1. What was wrong with v1

The directory contained a complete-looking model whose R half had **never been run**.
The README said so honestly ("이 컨테이너에는 R 이 설치되어 있지 않았습니다 …
두 구현이 일치한다는 것은 검증된 사실이 아니라 저자의 주장입니다"), and the
honesty was warranted: every number in `README.md` and `hk_model_report.txt`
came from the pure-Python `hk_reference_model.py`, which does run and does
reproduce its report exactly. This validation installed R 4.3.3 + mrgsolve
2.0.1 and ran the other half for the first time.

### 1.1 The model did not compile

```
99:10: error: redefinition of 'double {anonymous}::LAMrel'
46:10: note: 'double {anonymous}::LAMrel' previously declared here
```

mrgsolve hoists `double` declarations from `$ODE` and `$TABLE` into one
anonymous namespace, so declaring `LAMrel` in both blocks is a C++
redefinition. Nothing downstream of `mread()` had ever executed.

### 1.2 `HCO3_SET` was honoured only in the initial condition

`HCO3_SET` is the parameter the alkali scenario, the acute scenario and the DKA
patient all steer with. It appeared in `$MAIN` (seeding `HCO3A_0`) but not in
`$ODE`, where bicarbonate was driven back to its model-derived value with a
half-life of about a day. Scenario 9 therefore returned the *same row five
times*:

| HCO3 set | v1 serum K | v1.1 serum K | Python reference |
|---|---|---|---|
| 16 | 5.22 | **5.44** | 5.44 |
| 18 | 5.22 | **5.31** | 5.31 |
| 20 | 5.22 | **5.20** | 5.20 |
| 22 | 5.22 | **5.11** | 5.11 |
| 24 | 5.22 | **5.03** | 5.03 |

The model's one genuinely surprising result — that bicarbonate works on the
*kidney*, not on the cell — was unreproducible in R, and the Shiny app's HCO3
slider did nothing.

### 1.3 `$MAIN` overwrote every `init()`, so three scenarios were meaningless

An assignment to `X_0` in `$MAIN` takes precedence over `init()`. All three
scenarios that perturb the body potassium pass their perturbation through
`init()`, so all three were silently discarded:

* `scenario_ecg()` — every row of the ECG table came back **identical**
  (Em −90.67 mV, QRS 92 ms, hazard 1.00 at every serum K from 3.0 to 8.0);
* `scenario_acute()` — the patient was never loaded to K 6.8, so all six rescue
  arms started from the chronic steady state instead of the acute one;
* `scenario_two_patients()` — patient B's DKA deficit never reached the model.

Patient B was wrong in a second way: it modelled insulinopenia by lowering
`INS_BASE`, which is the *reference* the insulin effect is measured against
(`f_ins = 1` at `INS_BASE` by construction), so the patient had no insulinopenia
at all. In R, LAMrel came out 0.949 and the presenting potassium 3.26 — the
opposite of the teaching point. With insulin set as a **state** and `INS_BASE`
left at 10 µU/mL, LAMrel is 0.852 and the presenting K is 4.86, matching the
reference implementation's 0.855 / 4.82.

### 1.4 A discontinuous tracker broke the solver exactly where it mattered

`dxdt_T55 = (Ce > 5.5) ? 1.0 : 0.0` makes lsoda chatter when the steady state
*sits on* 5.5 — which is precisely where `scenario_threshold()` and
`scenario_diet()` bisect. Both failed with `excess work done on this call` at
the threshold itself (eGFR 11.33, 12.03, 20.57, 6.70). It is now a logistic
with a 0.02 mmol/L transition.

### 1.5 The Shiny app could not start, and its acute tab was wrong twice

`mread_cache("hk", "hk_mrgsolve_model.R")` reads its second argument as a
*project directory*, so the app died at load with `the model file hk.cpp does
not exist` — the same defect found in the hepatitis D model. Beyond that:

* the acute tab passed `c(p, extra)` to `param()`, leaving **two** entries named
  `SZC_RATE`; `param()` keeps the first (0 g/day), so the only arm on that tab
  that removes any potassium silently removed none — the binder curve sat flat
  on top of the "calcium" and "insulin" curves, inverting the tab's entire
  message;
* the cumulative-removal trackers (`KREM`, `T55`, `CHAZ`) were carried over from
  the 250-day run-in instead of restarting at the event;
* unchecking every box on tab 7 propagated `NULL` into `select()`.

---

## 2. What v1.1 changes

| # | Change | Where |
|---|---|---|
| 1 | `LAMrel` assigned, not re-declared, in `$TABLE` | `hk_mrgsolve_model.R` |
| 2 | `HCO3_SET > 0` clamps bicarbonate in `$ODE` and `$TABLE`, with `dxdt_HCO3A = 0` | `$ODE`, `$TABLE` |
| 3 | New parameter `SEED_IC` (default 1); `$MAIN` seeding is inside `if (SEED_IC > 0.5)` | `$MAIN` |
| 4 | New `state_of()` helper returning the complete 30-compartment state; the acute, ECG and two-patient scenarios restart from it with `SEED_IC = 0` and zeroed trackers | `$ENV` |
| 5 | `T55` tracker is a logistic, not an indicator | `$ODE` |
| 6 | Patient B's insulinopenia set as a state, not by moving `INS_BASE`; new `ktot_from_K()` / `K_from_ktot()` so the pool↔number inversion is explicit | `$ENV` |
| 7 | `sim_steady(mod)` with no parameter overrides no longer calls `param(list())` | `$ENV` |
| 8 | Shiny: `mread_cache(MODEL_FILE)`; `modifyList()` instead of `c()` for the acute arms; trackers zeroed; `validate(need(...))` on the scenario picker; `gridExtra` declared | `hk_shiny_app.R` |
| 9 | OPAL-HK described correctly (−1.01 is the **overall** change from an overall baseline of 5.58; the stratum figures are −0.65 and −1.23) | `hk_reference_model.py`, report regenerated |

Nothing in the physiology, and no fitted parameter, was changed. Every
structural number in `hk_model_report.txt` survives, and R now reproduces it.

---

## 3. Anchors

`Rscript hk_validate.R` → **31/33 hit**; held-out + external + cross-check
**19/20**. Full table in `hk_validation_anchors.csv`, raw log in
`hk_validation_output.txt`.

### 3.1 Structure (4/4)

| | Check | Result |
|---|---|---|
| 1.1 | mass balance: 0.9·intake − renal − colonic vs d(K_total)/dt | agree to 1e-4 mmol/day |
| 1.2 | 2-year drift in serum K from the run-in state | 5.5e-11 mmol/L |
| 1.3 | same, eGFR 15, diet 120, every therapy on at once | 7.8e-12 mmol/L |
| 1.4 | `init()` honoured when `SEED_IC = 0` (ECF K raised 20 %) | exact |

### 3.2 Calibration — fitted, so these are not tests (5/5)

serum K 4.20 / 5.00 / 5.30 at eGFR 100 / 20 / 12; RALES spironolactone 25 mg
**+0.30**; alkali HCO3 18→24 **−0.28** (target −0.30).

### 3.3 Held out (4/4)

| eGFR | target | model |
|---|---|---|
| 60 | 4.40 | 4.47 |
| 45 | 4.55 | 4.61 |
| 30 | 4.75 | 4.80 |

mean |error| **0.059 mmol/L**; FE_K rises monotonically 10 % → 51 % as eGFR
falls 100 → 12, which is the model's central claim about the disease.

### 3.4 External — nothing below was fitted (13/14)

| | Trial / fact | Observed | Model |
|---|---|---|---|
| 4.1 | OPAL-HK, patiromer 16.8 g/d, 4 wk | −1.01 | **−0.95** |
| 4.2 | HARMONIZE maintenance, SZC 5/10/15 g/d | 4.8 / 4.5 / 4.4 | **4.88 / 4.62 / 4.48** |
| 4.3 | HARMONIZE open label, SZC 10 g TID, 48 h | ≈ −1.1 | **−0.90** |
| 4.4 | insulin 10 U + D50, nadir | −0.6 to −1.0 at 30–60 min | **−0.93 at 50 min** |
| 4.5 | salbutamol 20 mg neb, maximum fall | −0.6 to −1.0 | **−0.72** |
| 4.6 | calcium / insulin / salbutamol: potassium removed | 0 mmol | **0.0 mmol** |
| 4.7 | calcium 1 g at K 6.8 restores excitability gap | partial, Em unchanged | **29 %, Em unchanged** |
| 4.8 | QRS, K 4.2 → 8.0 | 90 → 120–150 ms | **90 → 132 ms** |
| 4.9 | deficit nomogram at a stable K 3.0 | 200–400 mmol | **302 mmol** |
| 4.10 | acute (fast-pool) buffer capacity | ~50–70 mmol per mmol/L | **67** |
| 4.11 | ACE inhibitor alone | +0.1 to +0.4 | **+0.23** |
| 4.12 | FIDELIO-DKD finerenone 20 mg | +0.23 | **+0.12 — MISS** |

### 3.5 The two misses, carried rather than tuned away

**4.12 FIDELIO.** Finerenone 20 mg is modelled as 35 % of the spironolactone
25 mg MR load and gives +0.12 against the observed +0.23; back-solving needs
about 72 %. The model cannot separate "more occupancy" from "the same occupancy
distributed differently between tissues", which is exactly the non-steroidal MRA
claim, so this stays an identifiability problem rather than a fitted parameter.

**4.13 The MRA potassium cost is flat across eGFR** (+0.30 at eGFR 90, +0.29 at
eGFR 15) where the prior says it should steepen. What steepens is the baseline
the increment lands on. This is recorded as a disagreement with the prior, not
with data: no trial measures the increment at eGFR 15, because those patients
are excluded from MRA trials.

Two further limitations found during this validation and **not** fixed, because
fixing either would be a modelling change rather than a defect repair:

* the `days K > 5.5` column of the 5-year dilemma table is ill-conditioned for
  the arms whose controller parks them exactly on 5.5 (R 630 d vs Python 1009 d
  for the no-binder arm) — every other column of that table agrees;
* the 600-patient virtual population differs from the Python lattice by 3
  patients out of 600 (53.0 % vs 52.5 % above 5.5; 60.1 % vs 61.6 % rescued),
  the expected difference between an ODE run-in and an algebraic solve.

---

## 4. References

`python3 ../scripts/validate_refs.py hk_references.md` → **84/84 PMIDs verified**,
0 needing attention. The OPAL-HK and HARMONIZE abstracts were re-read against the
calibration targets: −1.01 mmol/L at week 4 (n = 237) and maintenance 4.8 / 4.5 /
4.4 mEq/L at 5 / 10 / 15 g confirm the two anchors verbatim. The report's
description of the OPAL-HK baseline was corrected (§2 item 9).

## 5. Shiny

`Rscript hk_shiny_test.R` → **66/66 outputs rendered** across three input states
(defaults; eGFR 14 on patiromer + furosemide + alkali + SGLT2i with a prescribed
bicarbonate; eGFR 85 with no drugs, no titration and no progression), including
both branches of `long_run()`. The app was then launched on port 7788 and all
nine tabs were clicked and screenshotted in headless Chromium: **0 JavaScript
errors** (one 404 for the absent favicon). Tab 5 now shows what it was built to
show — the binder curve separating from the insulin curve on the upper panel and
climbing to 69 mmol removed on the lower one, while calcium, insulin and
salbutamol stay flat on zero.

## 6. Map

`hk_qsp_model.dot`: **134 nodes, 15 clusters, 202 edges**, all inhibition drawn
with `arrowhead=tee`. Spot-checked against the ODEs: insulinopenia, acidosis and
hypertonicity all inhibit `lamrel` (matching `f_ins`, `f_pH`, `f_glu`), acidosis
inhibits ROMK (`g_acid`), the direct potassium drive on the zona glomerulosa is
labelled ×2 per +0.53 mmol/L (`SK_ALDO = 1.30` → ln2/1.30 = 0.533), and plasma
aldosterone is labelled 50 ng/dL at eGFR 12 (model: 50.1). No edge needed
correcting, so the SVG and PNG are unchanged. The README's edge count was
corrected from 229 to 202.
