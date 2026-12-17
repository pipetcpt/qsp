# Diabetic Nephropathy QSP model — validation report

**Date (UTC):** 2026-12-17
**Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5), under the
repository's model re-validation routine (alphabetical order, `validation.md`)
**Environment:** R 4.3.3, mrgsolve 2.0.1, Graphviz 2.43.0, Python 3.13,
headless Chromium (Playwright)
**Verdict:** FAIL → PASS — the PD core was rebuilt in place as **v1.1**.

---

## Summary

The committed model had never been executed. It did not build in mrgsolve, and
once the build errors were repaired the system turned out to be numerically
divergent — TGF-β reached 10²⁵ AU, podocyte density went negative, and under
triple therapy eGFR rose to 7 × 10⁷ mL/min. Every calibration claim in the file
header was therefore unverified, and none of them held. The Shiny app shared the
same defects plus three of its own, and 24 of the 45 PubMed identifiers pointed
at unrelated papers, 11 of which cited articles that do not exist.

The model has been rebuilt on stable turnover forms, put on a single time base,
extended from 19 to 25 compartments, and calibrated against twelve published
trial anchors. A second, independent implementation in pure Python now
cross-checks the mrgsolve build on every endpoint.

---

## What was checked

* The mrgsolve model was parsed, built and run; all seven treatment scenarios,
  the PK sub-model, the structural-invariant suite and the resume-from-state
  path were executed.
* An independent re-implementation of the same ODE system was written from
  scratch in pure Python with a fixed-step RK4 integrator
  (`dn_reference_check.py`) and compared with the mrgsolve LSODA build.
* Ten analyses (A1–A10) were run on the Python reference: drug-free stability,
  resting steady state, two-year outcomes, chronic eGFR slope, the acute
  haemodynamic dip, UACR response, steady-state drug exposure, the potassium
  safety signal, bound invariants, and solver-step convergence.
* Every Shiny output was exercised in `testServer` under four different input
  sets (defaults; advanced CKD with high albuminuria; near-normal kidney
  function over six years; and no scenarios selected with every numeric field
  cleared), then the app was launched and driven tab by tab in headless
  Chromium.
* All 45 PubMed identifiers were re-fetched from NCBI E-utilities and compared
  with the cited title, author, journal and year.
* The DOT map was re-counted against the model's compartment list, corrected
  and re-rendered.

---

## Part 1 — the model did not build

Three separate errors, each fatal, in both `dn_mrgsolve_model.R` and the copy of
the model embedded in `dn_shiny_app.R`:

1. **`$INIT` was not valid R.** mrgsolve parses `$INIT` as an R list, and the
   block was written as a space-separated list on one line
   (`GI_acei=0 CENT_acei=0 ...`). It failed at
   `parse(text = "list(GI_acei=0 CENT_acei...)")` before anything else could
   happen. Entries must be one per line or comma separated.

2. **The same compartments were declared twice.** All nineteen appeared in both
   `$CMT` and `$INIT`; mrgsolve rejects the duplicate declaration.

3. **Compartments were listed in `$CAPTURE`.** `TGF_cmpt`, `ROS_cmpt`,
   `ECM_cmpt`, `Pod_cmpt`, `Fib_cmpt`, `AngII_cmpt`, `AGE_cmpt` and `BG` were
   all captured although mrgsim already returns every compartment, which fails
   `validObject`.

A fourth defect would have appeared the moment any combination regimen was run:
both files built their multi-drug scenarios with **`ev_c()`, which does not
exist in mrgsolve 2.x**. Scenarios S4, S5 and S6 — and every combination in the
dashboard — could never have run.

---

## Part 2 — the system was divergent

With the build errors repaired, the committed equations were integrated. They do
not describe a disease; they describe a blow-up.

| State | Value at 2 years, untreated | Should be |
|-------|-----------------------------|-----------|
| TGF-β | 6.6 × 10²⁵ AU | ~1 AU |
| UACR | 5.9 × 10²⁵ mg/g | a few hundred mg/g |
| Podocyte density | −7.6 × 10²³ AU | between 0 and 1 |
| Blood glucose | 53.0 mmol/L | 8.5 mmol/L |
| eGFR, triple therapy | 7.0 × 10⁷ mL/min | ~47 mL/min |

The causes:

1. **The TGF-β ↔ ROS pair was an unstable positive feedback loop.** TGF-β drove
   ROS (`ROS_TGF = 0.10`) and ROS drove TGF-β (`TGF_ROS = 0.25`), against
   turnover rates of 0.06 and 0.10 per day. The 2 × 2 Jacobian
   `[[−0.06, 0.25], [0.10, −0.10]]` has determinant −0.019 — a saddle point, so
   the pair diverges exponentially from any perturbation. This is the defect
   that produced every other number in the table above.

2. **Glucose had the wrong steady state.** `BG_in = kBG_in × BG_base = 0.425`
   was a constant, against `BG_out = 0.008 × BG`, so the steady state was
   0.425 / 0.008 = **53 mmol/L** (955 mg/dL), not the 8.5 mmol/L the model
   declared as its baseline. An untreated patient drifted there over two years.

3. **The podocyte floor did not hold.** `Pod_eff` clamped the multiplier at
   `Pod_min` but nothing clamped the state, so once the loss rate grew the
   compartment passed through zero and kept going negative.

4. **SGLT2 inhibition made tubular integrity grow without bound.** The hypoxia
   term entered additively with a negative sign
   (`+ Tub_hypoxia * E_sglt2 * (−0.15)`), so under an SGLT2 inhibitor the total
   loss rate went negative and `dTub/dt = −Tub_loss × Tub` became exponential
   *growth*. `Tub` passed 1, `(1 − Tub)` went negative, and fibrosis followed it
   below zero.

5. **The eGFR floor only blocked decline, not growth.** With fibrosis negative,
   `GFR_decline` was negative and eGFR rose. In scenario S6 it reached
   7 × 10⁷ mL/min — the model's headline output, reported as a treatment
   benefit.

6. **Time units collided.** PK constants were per hour (`ka = 1.2 h⁻¹`,
   `CL/V = 0.22 h⁻¹`) while every disease rate was per day, and the simulation
   was run to `end = 730` labelled "730 days" with `ii = 12`/`ii = 24`. On a day
   axis that is a dose every 12 and 24 *days*; on an hour axis the "two-year"
   run is 30 days long. Neither reading is the one the file claims.

Two further errors that mattered less only because of the above:

7. **The ARB had the wrong pharmacology.** Both agents fed one `RAAS_block`
   term, `1 − (1 − E_acei)(1 − E_arb)`, which fed AngII *production*. An ARB
   does not lower angiotensin II; it blocks the AT1 receptor and raises
   circulating AngII by removing feedback.

8. **The app and the model file had silently drifted apart.** The podocyte
   mechanical-stress term was `Pod_Pglo × (AngII × kPglo_AngII − Pglo_base)` in
   the model file and `Pod_Pglo × Pglo_exc` in the app — different equations
   under the same name. The model-file version evaluated to a *negative*
   contribution at baseline (1 × 8 − 48 = −40).

Finally, `gfr_slopes` used `. %>% filter(...)` inside `summarise()`, where `.`
is not the group data; the slope table would have errored even on a working
model. Ten parameters (`kHbA1c`, `AGE_thresh`, `Pglo_max`, `GFR_0`, `ECM_base`,
`Pod_base`, `Tub_base`, `kSBP_AngII`, `kSBP_Na`, `TGF_glp1_red`) were declared
and never used — `kSBP_AngII` in particular meant blood pressure was advertised
as responding to RAAS activity while the output formula ignored it entirely.

---

## Part 3 — what v1.1 does instead

**One time base.** Everything is per day. PK constants were re-derived in day
units and fitted to published half-lives; dosing intervals are 0.5 d (BID) and
1 d (QD).

**Stable turnover forms.** The fast signalling block (BG, HbA1c, AGE, AngII,
TGF-β, ROS) is written as `dX/dt = k × (X_target − X)`, where the target is
built from deviations of the other states from the presenting patient. The
untreated patient therefore sits exactly at rest — verified: BG, AGE, AngII,
TGF-β, ROS and HbA1c are unchanged to 4 decimal places from day 0 to day 7 —
and progression comes only from the slow, genuinely irreversible compartments
(podocyte loss, tubular injury, ECM, fibrosis, nephron mass). The TGF-β ↔ ROS
loop gain is now 0.30 × 0.20 = 0.06, far below the stability limit of 1.

**Hard bounds, by construction rather than by clamping.** The podocyte state has
an absorbing floor (`dPod/dt = −loss × max(Pod − Pod_min, 0)`); tubular loss is
multiplicative and non-negative so `Tub` stays in (0, 1]; fibrosis is logistic
so it stays in [0, 1]; and `GFR_loss` is clamped non-negative so eGFR can never
rise. All four are asserted in the model script and all pass.

**Correct RAAS pharmacology.** An ACE inhibitor lowers AngII down to a
chymase-dependent escape floor (30 % of generation is ACE-independent); an ARB
raises circulating AngII by 60 % at full blockade. Downstream effects read an
AT1 signal, `AngII × (1 − E_arb)`.

**Effect-site compartments** (one per drug) give receptor occupancy its own
lag, which is what lets a once-daily agent with a 2.5-hour half-life
(finerenone) carry a sustained effect.

**Separate structural and measured eGFR.** `GFR_cmpt` carries nephron mass;
measured eGFR is that minus a fully reversible acute haemodynamic dip. This
reproduces the dip-then-benefit curve that defines these drug classes. The three
classes act through one shared mechanism, so the dips combine sub-additively —
added together, as a first attempt did, triple therapy came out worse in year
one than no treatment at all.

**New states:** HbA1c (lagged behind glucose, so it is a real output rather than
a one-line formula) and serum potassium (so finerenone's benefit can be weighed
against its hyperkalaemia risk). 19 compartments → 25.

---

## Part 4 — calibration

Chronic slopes are fitted from day 90, the convention used by CREDENCE,
DAPA-CKD and FIDELIO-DKD. Ten parameters were fitted by coordinate descent
against the six slope targets; the rest are set from the cited literature.

| Endpoint | Observed | Model | Source |
|----------|----------|-------|--------|
| Untreated chronic eGFR slope | −4 to −6 mL/min/yr | **−4.69** | RENAAL / IDNT placebo |
| ACEi slope benefit | +0.8 to +1.3 | **+1.33** | Lewis 1993, IDNT |
| ARB slope benefit | +0.8 to +1.3 | **+1.20** | RENAAL |
| SGLT2i slope benefit | +1.5 to +1.7 | **+1.59** | CREDENCE (+1.65), DAPA-CKD |
| Finerenone slope benefit on SGLT2i | +0.6 | **+0.90** | FIDELIO-DKD |
| ACEi UACR change at 6 mo | −30 to −35 % | **−33.7 %** | Lewis 1993 |
| ARB UACR change at 6 mo | −35 % | **−30.4 %** | RENAAL |
| SGLT2i UACR change at 6 mo | −31 % | **−29.8 %** | CREDENCE |
| Finerenone incremental UACR | −31 % | **−31.1 %** | FIDELIO-DKD |
| Acute haemodynamic dip | −2 to −4 mL/min | **−2.1 to −2.8** | CREDENCE, FIDELIO-DKD |
| Empagliflozin HbA1c change | −0.7 % | **−0.67 %** | EMPA-REG |
| Finerenone serum K⁺ change | +0.23 mmol/L | **+0.17 / +0.34** | FIDELIO-DKD |

PK half-lives reproduce their targets exactly: enalaprilat 11.1 h (obs. 11),
EXP3174 6.9 h (obs. 6–9), empagliflozin 12.4 h (obs. 12.4), finerenone 2.5 h
(obs. 2–3).

Two anchors are reported rather than tuned away. The ARB UACR reduction is
−30.4 % against RENAAL's −35 %, and the finerenone slope benefit is +0.90
against FIDELIO-DKD's +0.60; pulling either closer pushed the other out of
range.

### Cross-implementation agreement

`dn_reference_check.py` re-implements the system from scratch in pure Python
(fixed-step RK4, no third-party packages). The mrgsolve LSODA build and the
Python reference agree on **every** reported endpoint to the printed precision —
all seven chronic slopes, all seven six-month UACR responses, the two-year
outcome table and the potassium signal. Halving the RK4 step from 1/48 to 1/192
of a day changes no endpoint by more than 0.0001 %.

### A model property worth stating

The model has strong hysteresis. Two untreated years followed by triple therapy
leaves the patient 6.8 mL/min/1.73 m² worse off at three years than the same
patient treated from day 0, and the late-treated curve does not overtake the
untreated one until day 630 — because accumulated fibrosis, ECM and podocyte
loss keep driving filtration down whatever is prescribed, while the acute
haemodynamic dip is paid immediately. That is the right qualitative behaviour
for diabetic kidney disease, and it is reported by the model script rather than
buried.

---

## Part 5 — the Shiny app

Rewritten. Three defects beyond those it inherited from the model:

1. **It called `shinyjs::click()`** from an observer to trigger the first run,
   with `shinyjs` neither loaded, nor in the UI via `useShinyjs()`, nor listed
   in the app's own install instructions. The app errored at startup. The
   initial run now comes from `eventReactive(..., ignoreNULL = FALSE)`.
2. **Clearing any numeric field crashed three value boxes** with "argument is of
   length zero", because a cleared `numericInput` returns `NULL`. Every read now
   goes through a fallback helper.
3. **A non-integer dosing interval produced a non-integer `addl`** and an error.

It now has **8 tabs** (was 6): patient profile, drug PK, PD/biomarkers, clinical
endpoints, scenario comparison, GFR slope & ESKD, a new **Safety** tab for
potassium, blood pressure and HbA1c, and a **Model & Calibration** tab carrying
the compartment list, the trial anchors and the stated limitations.

Crucially, **the app no longer carries its own copy of the model.** It reads the
mrgsolve code out of `dn_mrgsolve_model.R` at startup, so the drift found in
v1.0 cannot recur.

**Testing:** 32 outputs × 4 input sets = **128/128 pass** in `testServer`. In
headless Chromium all 8 tabs render with 0 Shiny errors and 0 JavaScript console
errors, and the app re-runs correctly after the patient is changed to an
advanced-CKD profile (eGFR 25, UACR 1800).

---

## Part 6 — references

All 45 PubMed identifiers were re-fetched and compared with their citations.
**24 were wrong.** Of those, **11 cited papers that do not exist** and were
replaced with real articles on the same topic; the remaining 13 had the wrong
PMID, swapped attributions, or wrong metadata.

Representative findings:

* **References 6 and 7 were swapped.** The file credited Brenner with irbesartan
  and IDNT, and Lewis with losartan and RENAAL. It is the other way round:
  Brenner BM et al. is RENAAL (losartan, NEJM 2001;345:861-869) and Lewis EJ
  et al. is IDNT (irbesartan, NEJM 2001;345:851-860). Both PMIDs were also off.
* **Reference 40 cited a "CONFIDENCE trial 2023"** in *Eur Heart J* that does
  not exist, under a PMID belonging to a nursing review. The real CONFIDENCE
  trial (finerenone with empagliflozin) published in NEJM in 2025; the model
  header and the directory README both repeated the invented 2023 date.
* **References 43, 44 and 45** — the three QSP modelling papers the model leaned
  on for its own methodology — were all fabricated, with PMIDs pointing at a
  paediatric-oncology psychology paper, the Li-Fraumeni guidelines, and a
  microglia/miR-124 study.
* Reference 2 cited Perkins 2003 as "prediction of incident albuminuria"; the
  real paper is about *regression* of microalbuminuria.

After repair: **32/45 verified by the automatic checker**, and the 13 it still
flags are all the same known false positive — the citation line ends in a bold
trial-name alias (`(**CREDENCE Trial**)`) which the checker takes as the title.
In each of those 13 the fetched PubMed record matches the citation text. **No
reference is left with an unverified PMID.**

---

## Part 7 — the mechanistic map

153 nodes and 9 clusters, which already met the repository standard, but it
disagreed with the model in two ways: it had no effect-site compartments (v1.1
adds four), and it drew a full GLP-1 receptor agonist branch that the ODE model
does not implement — v1.0 carried a `TGF_glp1_red = 0.0` placeholder and nothing
else.

The map now has **159 nodes and 10 clusters**: the four effect sites are drawn
in the PK chains, serum potassium is wired to the finerenone, ACEi, SGLT2i and
eGFR terms that move it, the GLP-1 branch is drawn with dashed outlines and
carries an explicit note that it is mapped but not implemented, and a new legend
cluster lists all 25 ODE states grouped by block, so the map and the model can
be checked against each other at a glance. Re-rendered to SVG and 150 dpi PNG.

---

## Files changed

| File | Change |
|------|--------|
| `dn_mrgsolve_model.R` | Rebuilt as v1.1: 19 → 25 compartments, stable turnover forms, single day time base, effect sites, HbA1c and K⁺, recalibrated, invariant checks, late-start analysis |
| `dn_shiny_app.R` | Rewritten: 6 → 8 tabs, reads the model from the model file, NULL-safe inputs, 128/128 outputs tested |
| `dn_reference_check.py` | **New** — independent pure-Python RK4 reference with ten analyses |
| `dn_references.md` | 24 of 45 PMIDs corrected, 11 fabricated references replaced |
| `dn_qsp_model.dot/.svg/.png` | Effect sites, potassium wiring, GLP-1 marked unimplemented, ODE-state legend; re-rendered |
| `README.md` | Compartment table, PK table, calibration table, 8-tab description, limitations |

## Remaining limitations (now stated in the model, the app and the README)

* One central PK compartment per agent, fitted to published half-life and AUC;
  simulated Cmax is therefore below the observed multi-phasic Cmax for
  empagliflozin and finerenone.
* No hard clinical outcomes (kidney failure, death) and no competing risks.
* A single deterministic average patient — no inter-individual variability, no
  virtual population, no residual error.
* Hyperkalaemia is a shift in mean serum potassium, not a probability of a
  discontinuation event.
* GLP-1 receptor agonists are on the map but not in the ODE model.
