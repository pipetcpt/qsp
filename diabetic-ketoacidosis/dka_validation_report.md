# Diabetic Ketoacidosis / HHS QSP model — validation report

**Date (UTC):** 2026-12-17
**Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5), under the
repository's model re-validation routine (alphabetical order, `validation.md`)
**Environment:** R 4.3.3, mrgsolve 2.0.1, Graphviz 2.43, Python 3.13, headless
Chromium (Playwright)
**Verdict:** FAIL → PASS — repaired in place (v1.1); no rebuild was needed.

**What was checked.** The mrgsolve model was parsed, built and run; the
untreated lead-in, the standard protocol, the insulin dose-response, the renal
escape-valve sweep, the DKA/HHS phenotype panel, the euglycaemic pair and the
crystalloid comparison were each reproduced in R and compared line by line with
the committed output of the independent Python RK4 reference; all thirteen
scenario functions were executed; every Shiny output was exercised in
`testServer` under four different input sets and the app was then launched and
driven tab by tab in headless Chromium; every PubMed identifier was re-fetched
and compared with its cited title; the DOT map was re-counted, corrected and
re-rendered; and the model's claim to start from a steady state was tested
directly.

---

## Five defects were found and fixed

1. **The model had never been run.** `dka_mrgsolve_model.R` did not even parse
   in R: the model code is held in a single-quoted string and line 567 contained
   the apostrophe in *"Winter's formula"*, which closed the string. The comment
   is now *"the Winter formula"*.

2. **It did not compile once it parsed.** The Stewart bisection opened with
   `double lo = 5.60, hi = 8.30, pHm, hres;`. mrgsolve rewrites `double`
   declarations inside `$ODE` and handles only the first name in a comma list,
   so `hi`, `pHm` and `hres` reached the C++ compiler undeclared. Each is now
   declared on its own line.

3. **Every treatment scenario silently simulated a healthy subject.** This is
   the defect that mattered. `$MAIN` recomputes all 42 initial conditions on
   every call, which overrides anything passed through `init()` — and `init()`
   is how `run_protocol()`, the subcutaneous protocol, the transition scenario
   and the Shiny app's untreated counterfactual resume from the computed
   presenting state. The standard protocol therefore began at a glucose of
   90 mg/dL, a pH of 7.398 and a BHB of 0.1 mmol/L, ran the closed-loop dextrose
   branch from the first quarter-hour because the "patient" was never
   hyperglycaemic, and reported `NA` for all six resolution criteria. A `SETIC`
   parameter (default 1) now guards the block; it is set to 0 wherever a
   simulation is started from a handed-in state, in the model file and in the
   app.

4. **`cmt()` does not exist in mrgsolve 2.x.** `final_state()`, `start_from()`
   and the transition scenario all called it, so the scenario infrastructure
   failed on any current installation. They now use a small helper,
   `CMTS() = names(init(mod))`, which works in every mrgsolve version.

5. **The Shiny app had an undeclared dependency.** The phenotype-atlas plot
   called `ggrepel::geom_text_repel()` while `ggrepel` is neither loaded nor
   listed in the app's requirements, so that one output errored on a machine
   without it. The call is now guarded by `requireNamespace()` and falls back to
   `geom_text()`.

Two accounting corrections were made at the same time: the two input ledgers
`KINCUM` and `NAINCUM` that the Python reference carries were missing from the
mrgsolve model, so mass balance could not be closed in R, and they have been
added (they accumulate infusions and feed nothing, so no result moves); and the
"40 ODEs" claimed by the Python header was wrong — the system has 44 states, 42
of them dynamical.

---

## What the checks show after the fixes

| Check | Result |
|---|---|
| mrgsolve parse + build + run | passes |
| Scenario functions | 13/13 run to completion |
| R (lsoda) vs Python (RK4) | agree across A1–A8; see the table below |
| Mass balance, potassium | closes to 4.0e-4 mmol on a throughput of 139 mmol (0.0003%) |
| Electroneutrality residual | ≤ 9.4e-6 mEq/L over the 24 h lead-in |
| Anion gap reconstruction | reported value = Na − Cl − HCO₃ to 4 decimals |
| Boundedness | a 240 h untreated run stays finite; glucose plateaus at 61.7 mmol/L, ketone at 20.3 mmol/L, pH ≥ 7.07 |
| Shiny outputs | 27/27 render in `testServer` under 4 input sets; app runs in headless Chromium across all 11 tabs with 0 console errors |
| PubMed references | 129/132 verified (the 3 others are a JBDS guideline PDF, an UpToDate chapter and the mrgsolve software, none indexed) |
| DOT map | 217 nodes, 305 edges, 20 clusters; re-renders cleanly |

### R versus the Python reference

Both engines integrate the same system; R uses lsoda with the protocol
re-evaluated every 0.25 h, Python uses RK4 at h = 0.005 h, so small differences
are the integrator and the control grid, not a disagreement.

| Quantity | Python | R |
|---|---|---|
| Presentation at 24 h: glucose / pH / HCO₃ / AG / BHB | 470 / 7.132 / 7.5 / 28.7 / 14.8 | 470 / 7.132 / 7.5 / 28.7 / 14.8 |
| Presentation: Na / Na corrected / K / Cl / BUN / GFR / GCS | 137 / 146 / 5.10 / 101 / 31 / 52 / 13.3 | 137 / 146 / 5.10 / 101 / 31 / 52 / 13.3 |
| Resolution: glucose < 250 / pH > 7.30 / HCO₃ ≥ 15 / HCO₃ ≥ 18 (h) | 2.9 / 3.7 / 4.8 / 7.1 | 2.86 / 3.74 / 4.85 / 7.07 |
| First-hour fall, fluid only / insulin only / both (mg/dL) | −37 / −36 / −75 | −37 / −38 / −76 |
| t(BHB < 0.6) at 0.10 / 0.40 U/kg/h (h) | 10.7 / 8.9 | 10.6 / 9.0 |
| Escape valve, glucose at 36 h, WATER 1.0 → 0.0 (mg/dL) | 540 → 902 | 540 → 903 |
| HHS early / advanced glucose (mg/dL) | 549 / 694 | 536 / 680 |
| Euglycaemic DKA, SGLT2i on: glucose / BHB | 289 / 4.1 | 288 / 4.1 |
| t(AG < 12), saline / Plasma-Lyte / LR / saline+AKI (h) | 10.1 / 11.2 / 12.1 / 6.1 | 9.6 / 10.8 / 11.7 / 6.0 |

---

## A finding recorded rather than fixed: the baseline is not a fixed point

The model states that every scenario "begins by integrating an untreated lead-in
from a healthy steady state". Integrating a genuinely healthy control
(`BETA = 1`, `ILL0 = 0`, no treatment) for 24 h shows that the starting state is
*not* a fixed point of the equations, in three separable ways:

| Variable | t = 0 | t = 24 h | Cause |
|---|---|---|---|
| ECF volume (L) | 14.00 | 12.60 | the only oral intake is osmotic (`PO` = 0 below an effective osmolality of 292) while urine 0.081 L/h and insensible 0.040 L/h run from t = 0: there is no habitual drinking |
| BUN (mg/dL) | 9.3 | 15.9 | basal urea production ≈ 16.5 mmol/h exceeds basal excretion ≈ 10.8 mmol/h |
| potassium (mmol/L) | 4.20 | 3.27 | `INSB` = 10 µU/mL is used as the initial insulin, but the model's own secretion term at a glucose of 5 mmol/L implies a self-consistent basal of ≈ 45 µU/mL |

Over 240 h the same control reaches an ECF of 10.1 L and a BUN of 67 mg/dL, so
the drift does not self-limit.

The acid-base and substrate variables are *not* materially affected over the
24 h window that the model actually uses (glucose 5.0 → 4.7 mmol/L, pH
7.398 → 7.402, HCO₃ 24.8 → 25.6, total ketone 0.10 → 0.42 mmol/L). The effect
on the published numbers is therefore a floor on two of them: of the 5.5 L water
deficit at presentation roughly 1.4 L, and of the BUN of 31 mg/dL roughly
7 mg/dL, are baseline drift rather than disease.

It was left in place deliberately. Correcting any of the three (a habitual
intake term, a re-calibrated `PRODUREA`, a self-consistent `INSB`) re-derives
every number in `dka_reference_output.txt` and in README.md, and would trade a
presenting phenotype that matches published DKA series for one that has not been
checked against anything. The defect is now stated with its magnitude in
README.md §9 of the limitations list, so the volume and urea outputs are read
with that floor in mind.

---

## Reference corrections

Fifty-one of the 132 citations failed the title check — the characteristic
pattern of a PubMed identifier whose digits are off by a few rather than of
invented work: in all but three cases the cited paper is real and the
replacement matches its title exactly. Thirty-nine were corrected
automatically from the E-utilities title match; the other twelve were resolved
by hand, and are listed below (one of them, #59, had the right identifier and
the wrong title; three named a paper that does not exist as cited and were
replaced with real work making the same point):

| # | Citation | Was | Is |
|---|---|---|---|
| 21 | Field, *Extraction of insulin by liver* | 4267050 | 4575861 |
| 54 | Fulop, *The ventilatory response in severe metabolic acidosis* | 819308 | 6184 (journal corrected to Clin Sci Mol Med) |
| 59 | Halperin & Kamel, Kidney Int 1996 | PMID correct, **title wrong** | retitled *D-lactic acidosis: turning sugar into acids in the gastrointestinal tract* |
| 71 | Gennari & Kassirer, *Osmotic diuresis* | 4606663 | 4604866 |
| 74 | Nissim et al., glutamine tracer study | 3670093 (nonexistent as cited) | replaced with Nissim 1991, *Adaptation of renal TCA cycle metabolism to various acid-base states* (1770913) |
| 76 | "Orth & Ritz, *Adaptation of renal ammoniagenesis to metabolic acidosis*" | 8676808 (no such paper) | replaced with Tannen 1990, *Biochemical pathways and modulators of renal ammoniagenesis* (2283987) |
| 89 | Wilson et al., *Phosphate therapy in diabetic ketoacidosis* | 6802093 | 6802095 |
| 93 | Duhon et al., bicarbonate in severe DKA | 23821610 | 23737516 |
| 94 | Ohman et al., *The cerebrospinal fluid in diabetic ketoacidosis* | 4992707 | 4992715 |
| 111 | Sibai & Viteri, *Diabetic ketoacidosis in pregnancy* | 24463676 | 24463678 |
| 121 | Barrett et al., *Insulin resistance in diabetic ketoacidosis* | 6813166 | 6818069 |
| 125 | an unlocatable "Cotten & Willis" review of picrate interference | 25445815 | replaced with Greenberg et al. 2012, *Specificity characteristics of 7 commercial creatinine measurement procedures* (22166253) |

The remaining thirty-nine were straightforward identifier substitutions onto
the paper that was actually cited. Re-running
`python3 scripts/validate_refs.py diabetic-ketoacidosis/dka_references.md`
now reports 129/132 verified.

---

## Calibration findings that stand

Unchanged from the model's own list, and confirmed here: the bicarbonate is
ill-conditioned by construction and deserves less trust than the anion gap or
the ketone; the cerebral-oedema mechanism split is an inference, not a
measurement; `PORTF` carries the whole DKA/HHS distinction; the saturable and
non-saturable ketone-oxidation split is constrained only by steady-state
concentrations; the first-hour glucose fall sits at the upper edge of the ADA
band; and at 0.05 U/kg/h the model extrapolates below the range its constants
were measured in.
