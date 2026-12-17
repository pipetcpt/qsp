# Diabetic Foot Ulcer QSP model — validation report

**Date (UTC):** 2026-12-17  
**Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5), under the
repository's model re-validation routine (alphabetical order, `validation.md`)  
**Environment:** R 4.3.3, mrgsolve 1.5.2, Graphviz 12, Python 3.13, headless
Chromium (Playwright)  
**Verdict:** FAIL → PASS — repaired in place (v1.1); no rebuild was needed.

**What was checked.** The mrgsolve model was compiled and run; all 23 scenarios
were simulated in R and compared endpoint-by-endpoint with the Python reference
implementation; all 147 shared parameters were diffed between the two files;
every Shiny output was exercised; the app was launched and driven in headless
Chromium; every PMID was re-fetched from PubMed; the DOT map was re-rendered.

**Five defects were found and fixed.**

1. **The model did not load in mrgsolve at all.** `R_NOSF`, `R_CTP` and `R_OXY`
   are reserved symbols — `R_<compartment>` is mrgsolve's infusion-rate alias,
   and `NOSF`, `CTP` and `OXY` are compartments. All six input-rate parameters
   were renamed `RIN_*` (`RIN_BEC`, `RIN_NOSF`, `RIN_ESM`, `RIN_ABX`, `RIN_CTP`,
   `RIN_OXY`) in the model, the Python reference and the Shiny app.
2. **`$TABLE` used `SOLVERTIME`**, which exists only in `$ODE`; the C++ build
   failed. It is now `TIME`.
3. **The hard switch `(DEPTH > 0.05 ? 1 : 0)` made lsoda fail** (`excess work`,
   500 000 steps) in 3 of 23 scenarios at `delta = 0.25`. It is now a narrow
   logistic, `SWONW(DEPTH, 0.05, 0.004)`, in both implementations. `DEPTH` feeds
   nothing else in the system, so no other result moves — the Python scenario
   table is byte-identical before and after.
4. **`$MAIN` silently discarded `init()`**, because it recomputes every initial
   condition on every call. That broke the documented two-step
   surgical-resection recipe. A `SETIC` parameter (default 1) now guards the
   block, and the recipe sets `SETIC = 0` for the second leg — and passes only
   the events of each leg, since mrgsolve extends a simulation to its last
   event record.
5. **The Shiny app could not start**: `mread_cache("dfu", "dfu_mrgsolve_model.R")`
   read the second argument as a project directory, and `req()` resolved to
   `mrgsolve::req()` (loaded after shiny), so the scenario-comparison tab errored.
   Both are fixed; all 36 outputs now render.

**What the checks show after the fixes.**

| Check | Result |
|---|---|
| mrgsolve compile + run | passes |
| R (lsoda) vs Python (RK4), 23 scenarios | PAR₄, 12-week area and time-to-closure agree in all 23, within the 0.25-day output grid |
| Parameters, R vs Python | 147/147 identical, no extras on either side |
| Shiny outputs | 36/36 render in `testServer`; app runs in headless Chromium with no console or page errors |
| PubMed references | 95/96 verified (the 96th is the mrgsolve software abstract, which has no PubMed record) |
| DOT map | 292 nodes, 21 clusters, 421 edges (the README said 290); re-renders byte-identically, no Graphviz warnings |

**Reference corrections.** Fifteen entries were wrong. Nine were off-by-a-few
PMIDs pointing at unrelated papers (callus/pressure, Cardinal 2008, Coerper
2009, Zeller 2010, Ziyadeh 2011, Lázaro-Martínez 2019, Frykberg 2020, Menke
2010, Ziraldo 2013) and were corrected to the verified record. Four citations
did not exist as written and were replaced with real work making the same point
(Fejfarová's microcirculation paper, Gilman's surface-measure paper, the phase 3
esmolol trial, Buganza Tepole & Kuhl). One entry (#89) carried a PMID belonging
to a different paper from the one named, and is now cited as what the PMID
actually is. A modelling review (#96) was added.

**Calibration findings that stand (not fixed, by design).** The becaplermin and
TLC-NOSF effects are read out as healing-rate gains (7% and 17%) rather than as
the trials' 20-week closure proportions, because the model is deterministic and
single-patient; 3-year recurrence is over-predicted (79.4% vs ~60%) because the
post-closure hazard is constant in time-since-closure; and the model closes an
A₀ = 1 cm² wound within 12 weeks although its PAR₄ (47%) fails Sheehan's rule —
the model treats that rule as a deliberately conservative screen, which §4.1
explains.


## Scenario-by-scenario cross-check — mrgsolve (lsoda) vs the Python RK4 reference

Both engines integrate the identical 44-state system. The R run uses
`delta = 0.25`, so a 0.25-day difference in `t_close` is the output grid, not a
disagreement.

| Scenario | PAR₄ py / R | area d84 py / R (cm²) | t_close py / R (d) |
|---|---|---|---|
| S01 no offloading (dressing only) | -39.9 / -39.9 | 2.2512 / 2.2512 | never / never |
| S02 standard care (RCW 28% adherence, debride q2wk) | 39.3 / 39.3 | 0.0077 / 0.0077 | 67.50 / 67.50 |
| S03 total contact cast (irremovable) | 73.5 / 73.5 | 0.0000 / 0.0000 | 41.50 / 41.50 |
| S04 removable walker, PERFECT adherence | 73.8 / 73.8 | 0.0000 / 0.0000 | 41.35 / 41.50 |
| S05 half-shoe / therapeutic shoe | 34.3 / 34.3 | 0.0135 / 0.0135 | 72.75 / 72.75 |
| S06 TCC + weekly debridement | 75.3 / 75.3 | 0.0000 / 0.0000 | 40.50 / 40.50 |
| S07 TCC + debridement q4wk | 72.5 / 72.5 | 0.0000 / 0.0000 | 41.95 / 42.00 |
| S08 standard care + becaplermin gel | 41.9 / 41.9 | 0.0045 / 0.0045 | 62.95 / 63.00 |
| S09 standard care + TLC-NOSF dressing | 49.2 / 49.2 | 0.0011 / 0.0011 | 55.70 / 55.75 |
| S10 standard care + becaplermin + TLC-NOSF | 53.4 / 53.4 | 0.0003 / 0.0003 | 51.70 / 51.75 |
| S11 standard care + esmolol 14% gel | 45.8 / 45.8 | 0.0029 / 0.0029 | 59.65 / 59.75 |
| S12 ISCHAEMIC wound (PERF 0.32) + becaplermin | -14.5 / -14.5 | 3.1402 / 3.1402 | never / never |
| S13 ISCHAEMIC, revascularised d14, then becaplermin | -12.1 / -12.1 | 0.7672 / 0.7673 | 119.25 / 119.25 |
| S14 infected wound, 14-d antibiotic alone (no debridement) | 23.1 / 23.1 | 0.0220 / 0.0220 | 77.60 / 77.75 |
| S15 infected wound, 14-d antibiotic + weekly debridement | 32.7 / 32.7 | 0.0089 / 0.0089 | 68.80 / 69.00 |
| S16 OSTEOMYELITIS, 6-week antibiotic only | 26.3 / 26.3 | 0.0084 / 0.0084 | 67.90 / 68.00 |
| S17 OSTEOMYELITIS, resection d7 + 3-week antibiotic | 35.4 / 35.4 | 0.0082 / 0.0082 | 67.75 / 67.75 |
| S18 standard care + HBOT (daily 90 min) | 50.5 / 50.5 | 0.0033 / 0.0033 | 59.30 / 59.50 |
| S19 standard care + cellular tissue product | 84.4 / 84.4 | 0.0000 / 0.0000 | 35.40 / 35.50 |
| S20 standard care + NPWT | 43.8 / 43.8 | 0.0040 / 0.0040 | 62.40 / 62.50 |
| S21 intensive glycaemic control (A1c 9.0 -> 7.0) | 41.5 / 41.5 | 0.0036 / 0.0036 | 62.20 / 62.25 |
| S22 OPTIMAL BUNDLE (TCC + q1wk debride + NOSF + becaplermin) | 87.7 / 87.7 | 0.0000 / 0.0000 | 33.55 / 33.75 |
| S23 OPTIMAL BUNDLE + remission care (footwear+temp+education) | 89.6 / 89.6 | 0.0000 / 0.0000 | 32.55 / 32.75 |

`S17` is the resection scenario and is run in two legs in both engines, with the
same multiplicative reset (OSTEO and BEXP × 0.15, BACT − 1.5 log).

## How to reproduce this report

```bash
python3 dfu_reference_implementation.py            # the 23-scenario table
python3 dfu_reference_implementation.py --anchors  # model vs published anchors
python3 ../scripts/validate_refs.py dfu_references.md
Rscript -e 'library(mrgsolve); mod <- mread("dfu_mrgsolve_model.R")'
Rscript -e 'shiny::runApp("dfu_shiny_app.R", port = 7788, launch.browser = FALSE)'
dot -Tsvg dfu_qsp_model.dot -o dfu_qsp_model.svg
dot -Tpng -Gdpi=150 dfu_qsp_model.dot -o dfu_qsp_model.png
```
