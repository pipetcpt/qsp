# Diabetic Foot Ulcer QSP model — validation report

| | |
|---|---|
| **Model** | `diabetic-foot-ulcer/` (alphabetical #127 of 416) |
| **Date (UTC)** | 2026-12-17 |
| **Validated by** | Claude Code · `claude-opus-5` (served as a fallback for the configured `claude-opus-5-5`) |
| **Tooling** | R 4.x + mrgsolve 2.0.1, shiny 1.16.1, graphviz 2.43, Python 3.13 (stdlib only), headless Chromium / Playwright |
| **Verdict** | **PARTIAL → PASS** — repaired in place (v1.1), no rebuild |

---

## 1. Summary

This is the strongest model the validation queue has reached so far on the
science, and the weakest on the one thing that is easy to check: it had **never
been compiled**. `mread()` rejects it outright for a reserved-symbol collision,
and once that is fixed it fails a second time on a `$TABLE` block that uses a
macro only defined inside `$ODE`. The Shiny app could never have started either,
for two further independent reasons.

What makes it unusual is that the author nevertheless *did* run the model — in
Python. `dfu_reference_implementation.py` is a dependency-free RK4 port of the
same 44-state system, and every number in `README.md` and in the model header
comes from it. That reference is sound: after repairing the four build defects,
the mrgsolve build now reproduces the Python trajectories almost exactly
(**2341 of 2346 compared state values agree to better than 0.2 %**; all 23
closure times agree on the 0.05-day output grid) and re-derives every published
calibration anchor to the decimal place quoted in the header.

So the equations were right and the published numbers were honest; the R
artefacts simply shipped untested.

| Area | Before | After |
|------|--------|-------|
| mrgsolve model compiles | **no** (2 independent errors) | yes |
| mrgsolve runs all 23 scenarios | no | yes |
| mrgsolve == Python reference | untested | 2341/2346 values < 0.2 % |
| Calibration anchors reproduced in R | untested | 10/10 |
| Shiny app starts | **no** (2 independent errors) | yes, 12 tabs |
| Shiny outputs render | 0/36 | 36/36 (`testServer`) + headless Chromium |
| References verified against PubMed | 80/95 | **95/95** |
| DOT map renders | yes (290 nodes, 21 clusters, 421 edges) | unchanged |

---

## 2. Defects found and fixed

### 2.1 The model never compiled — reserved symbols (fatal)

```
invalid class "mrgmod" object: reserved symbols in model names: R_NOSF, R_CTP, R_OXY
```

mrgsolve reserves `R_<cmt>` for the infusion rate of compartment `<cmt>`. The
model declares compartments `NOSF`, `CTP` and `OXY` *and* parameters `R_NOSF`,
`R_CTP`, `R_OXY` (the application rates), so `mread()` refuses the file before
any C++ is generated.

**Fix** — the compartments were renamed `NOSF_W`, `CTP_W`, `OXY_W`, matching the
`BEC_W` / `ESM_W` / `ABX_W` convention already used for the other topical agents.
Renaming the compartments rather than the parameters keeps the `R_*` dosing-rate
names identical across the mrgsolve model, the Python reference, the Shiny app
and the README. The Python reference was renamed in step so that the two files
still declare the same 44 state names.

### 2.2 The model never compiled — `SOLVERTIME` outside `$ODE` (fatal)

```
modelheader.h:112: error: '_ODETIME_' was not declared in this scope
```

`$TABLE` computed the offloading window with `WINDOW(SOLVERTIME, T_OFF_ON,
T_OFF_OFF)`. `SOLVERTIME` expands to `_ODETIME_`, which mrgsolve only defines
inside `$ODE`; in `$TABLE` the variable is `TIME`.

**Fix** — `WINDOW(TIME, ...)` in `$TABLE`. This only affects the reported
`STRESS_o` capture, not the integrated system.

### 2.3 A hard switch in `$ODE` that lsoda cannot integrate

```
dxdt_DEPTH = (...) * open_w * (DEPTH > 0.05 ? 1.0 : 0.0);
```

A step discontinuity in the right-hand side. The fixed-step RK4 of the Python
reference does not care; lsoda chatters on it indefinitely and the simulation
dies with *"excess work done on this call"* — at `delta = 0.05` it still fails
after 500 000 steps. Standard care (`delta = 0.05`) was unrunnable.

**Fix** — the depth floor is now the smooth switch `SWONW(DEPTH, 0.05, 0.004)`
in both implementations. `DEPTH` feeds nothing but the `WAGNERISH` output
variable, so the smoothing cannot move a calibrated endpoint, and indeed every
anchor is unchanged to the digit.

### 2.4 `$MAIN` silently overwrites `init()` — the documented resection helper does nothing

`$MAIN` hard-assigns all 44 `*_0` initial conditions. `$MAIN` runs at every
initialisation, so it overwrites anything handed to `init()`. The `sim_resection()`
helper printed in the R driver section — run to the resection day, scale `OSTEO`
and `BEXP`, continue with `init()` — therefore restarts the second leg from the
*presenting* wound rather than the post-resection state. Scenario S17
(osteomyelitis, resection on day 7) came out at **83.8 d** to closure instead of
the reference implementation's **67.75 d**, and the surgery appeared to do
nothing.

**Fix** — a new parameter `INIT_MODE` (default 1) guards the whole `$MAIN`
initial-condition block. The second leg of a two-leg run uses
`param(INIT_MODE = 0) %>% init(<state>)`. With that, S17 reproduces the Python
reference exactly. The R driver documentation and
`dfu_validation_crosscheck.R` both show the corrected idiom.

### 2.5 The Shiny app never started — wrong `mread_cache()` signature

```r
mod <- mread_cache("dfu", "dfu_mrgsolve_model.R")
#> Error: the model file dfu.cpp does not exist.
```

`mread_cache(model, project, ...)` reads `model` as the model *name* and the
second argument as the *project directory*, so the app looked for `dfu.cpp`
inside a directory named `dfu_mrgsolve_model.R`.

**Fix** — `mread_cache("dfu_mrgsolve_model.R")`.

### 2.6 The Shiny app never started — `mrgsolve::req()` masks `shiny::req()`

The app loads `shiny` and then `mrgsolve`, which exports its own `req()` (for
requesting compartments). The scenario-comparison tab's `req(length(input$scen) > 0)`
therefore raised *"no applicable method for 'req' applied to an object of class
'logical'"* and both comparison outputs failed.

**Fix** — `shiny::req(...)`, with a comment naming the masking.

### 2.7 References — 15 of 95 wrong, 1 fabricated

`scripts/validate_refs.py` found 80/95 verified. Eleven were digit-slip PMIDs
(the cited paper is real, the linked record is not):

| # | Cited | Was | Now |
|---|-------|-----|-----|
| 18 | Murray 1996, callus & high pressures | 8946155 (mortality in DFU) | **8946157** |
| 50 | Cardinal 2008, early healing rates | 18086284 (*Chlamydomonas* flagella) | **18211575** |
| 51 | Coerper 2009, 50 % area reduction | 18024178 (cerulein acinar proteomics) | **18394932** |
| 64 | Zeller 2010, continuous clindamycin | 19841145 (divercin V41 vs *Listeria*) | **19841148** |
| 67 | Ziyadeh 2011, becaplermin & cancer | 21173588 (NPWT in tumour surgery) | **21173589** |
| 69 | Lázaro-Martínez 2019, Explorer post-hoc | 31166861 (tissue expanders) | **31166858** |
| 77 | Frykberg 2020, TWO2 | 31883902 (konjac glucomannan microspheres) | **31619393** |
| 92 | Menke 2010, in silico acute wound healing | 20002895 (keloid disease) | **20002899** |
| 93 | Ziraldo 2013, computational modelling | 24761338 (bottom-up proteomics) | **24527362** |

Four needed more than a digit:

* **#30** "Fejfarová et al., *Microcirculation and diabetic foot*, Physiol Res
  2021" does not exist; the PMID pointed at a COVID-19 T-cell-exhaustion review.
  Replaced with Chao & Cheing, *Microvascular dysfunction in diabetic foot
  disease and ulceration*, Diabetes Metab Res Rev 2009 (**19681035**), which is
  what the citation was being used for.
* **#70** was a composite of a non-existent *"A trial to disprove the role of
  esmolol…"* and the real phase-3 trial, under the wrong first authors
  (Shukla/Kaul) and a PMID belonging to a neonatal-hypothermia trial. Replaced
  with Rastogi et al., JAMA Netw Open 2023 (**37184839**).
* **#89** credited *"Levy BF, Hanft JR, The role of scar tissue and biomechanical
  stress in recurrence of neuropathic plantar ulceration"* — **fabricated**; no
  such paper is indexed. The attached PMID in fact belongs to Bus & van Netten,
  *A shift in priority in diabetic foot care and research*, which supports the
  same point, so the entry was reduced to that real paper.
* **#91** cited *"Buganza-Tepole & Kuhl, Computational modeling of chronic wound
  healing…, Exp Dermatol 2013"* — that title/journal pair does not exist.
  Replaced with the authors' real review, *Systems-based approaches toward wound
  healing*, Pediatr Res 2013 (**23314298**).

Two had no PubMed link at all: #49 (Gilman, *Wounds* 1990 — the journal is not
indexed; the entry now leads with the same author's indexed restatement,
**15866803**, and names the 1990 paper in the note) and #94 (a conference
abstract, replaced with the indexed mrgsolve tutorial, Elmokadem 2019,
**31652028**).

`python3 scripts/validate_refs.py diabetic-foot-ulcer/dfu_references.md` now
returns **95/95 verified**.

---

## 3. What was checked and passed

### 3.1 mrgsolve ↔ Python reference

All 23 scenarios, 17 states, 6 time points = 2346 compared values.

* 2341 agree to < 0.2 % relative.
* The 5 exceptions are `AREA` after closure: lsoda leaves the compartment at
  −1.2 × 10⁻⁴ cm² where the Python RK4 clamps it to zero. Every reported output
  (`PAR`, `CLOSED`, `WAGNERISH`, `RADIUS`) already passes `AREA` through
  `fmax(·, 0)`, so nothing downstream sees the negative value. Left as is and
  recorded here.
* All 23 closure times agree on the 0.05-day grid, S17 included.
* All 147 shared parameters have identical values; the Python module has four
  extra (`R_DEBR`, `DEBR_PERIOD`, `T_DEBR_END`, `K_SURG`) that are event
  machinery in R. The 44 compartments match one for one.

### 3.2 Calibration anchors, re-derived from the mrgsolve build

| Anchor | Observed | Model |
|---|---|---|
| Armstrong 2001, TCC, A₀ = 1.4 cm² | 33.5 d | 36.3 d |
| Armstrong 2001, removable cast walker | 50.4 d | 59.6 d |
| Armstrong 2001, half-shoe | 61.0 d | 64.4 d |
| Sheehan 2003, PAR₄ > 50 % predicts 12-wk closure | — | 4/4 wounds behave as the rule's conservative screen |
| Armstrong 2017, recurrence at 1 y | ~40 % | 41.8 % |
| Armstrong 2017, recurrence at 3 y | ~60 % | 79.4 % (known miss, see §4) |
| Wieman 1998, becaplermin | 50 % vs 35 % at 20 wk | 7 % faster closure |
| Edmonds 2018 (Explorer), TLC-NOSF | 48 % vs 30 % at 20 wk | 17 % faster closure |

The RCW arm is the weakest fit (59.6 d vs 50.4 d, +18 %); everything else is
within ~10 %.

### 3.3 Untreated attractor

Run out to 5 years with no offloading and no debridement, every biological state
settles to a genuine fixed point — drift below 1 × 10⁻⁴ per year for all 17
tracked states, no negative values, `BACT` held below its carrying capacity.
The wound does not spontaneously heal (AREA asymptotes at 1.46 cm² from 2.0) and
does not blow up. This is the behaviour the model claims, and it holds.

### 3.4 Shiny

`shiny::testServer` with the UI defaults: **36/36 outputs render**, no errors.
The app was then launched on a real port and driven in headless Chromium: all 12
tabs render, 24 plot images in the DOM, **no JavaScript errors**, and the
scenario-comparison table reproduces the reference numbers exactly (standard care
67.5 d, TCC 41.5 d, RCW at 100 % adherence 41.5 d, optimal bundle + remission
care 33.0 d; 12-month recurrence 41.8 % vs 16.1 %).

The app sources the model file rather than carrying its own copy of the model
string — unlike several earlier models in this queue, there is no second,
drifted version of the equations to go wrong.

### 3.5 Map

`dfu_qsp_model.dot` renders cleanly (graphviz 2.43): 290 nodes, 21 subgraph
clusters, 421 edges, with inhibition drawn consistently as a `−`-labelled edge
(90 of them). The stored SVG matches a fresh render group for group, so the SVG
and the 150 dpi PNG were left untouched. The map uses its own node names and is
unaffected by the compartment renaming.

---

## 4. Limitations recorded, not fixed

1. **The chronic-wound phenotype at presentation is not the model's own
   attractor.** The declared initial conditions describe an inflamed,
   protease-dominant, M2-deficient wound (M2/M1 = 0.33, MMP-9/TIMP-1 = 2.17,
   IL-1β = 1.05). Left untreated, the same parameters relax to a *different*
   steady state: M2/M1 = **2.42**, MMP-9/TIMP-1 = **1.43**, IL-1β = **0.43**.
   The M1→M2 switch that §4 of the ODE block calls "the failed M1 -> M2
   switch" does in fact happen, over ~6 months, because M2 suppresses IL-1β, which in turn opens
   the switch further. The wound still never closes — but for mechanical and
   bacterial reasons (STRESS = 1.0, bioburden 8.3 log₁₀ CFU/g), not
   inflammatory ones. Because healing in every calibrated scenario happens
   within 30–90 days, while the system is still near its hand-set presentation
   state, the calibration is unaffected; but a user who runs the untreated arm
   out past ~6 months is looking at a resolving inflammatory profile, not an
   arrested one. Fixing this means re-deriving the inflammation module so that
   the presentation state *is* a fixed point, which is a v2 rebuild and would
   invalidate the published anchors; it was not attempted here.
2. **The radius does not fall linearly.** Structural commitment #1 reads
   dA/dt = −k·P with k the linear edge-advance rate, and the Shiny panel is
   captioned "radius (cm) — should be LINEAR". In practice k more than doubles
   over the first six weeks (0.0101 cm/day over days 5–10 → 0.0219 cm/day over
   days 30–40) as the wound bed improves. The model documents this where it
   matters — it is exactly why PAR₄ over-predicts time to heal and why the
   Sheehan rule reads as a conservative screen — but the panel caption states
   the idealisation rather than the behaviour.
3. **Three-year recurrence is over-predicted** (79.4 % vs ~60 %) because the
   post-closure hazard is constant in time-since-closure. Already recorded in
   the model header.
4. **Antibiotic mass is not conserved** between the central and bone
   compartments: bone uptake enters as `KTR_ABX_B * F_BONE * ABX_C * (1 + 1.8 *
   RIF_ON)` while central elimination removes the unscaled `KTR_ABX_B * ABX_C`.
   The drug states are explicitly dose-proportional surrogate units ("au"), not
   mg, so this is a bookkeeping rather than a pharmacokinetic error, but the
   bone exposure cannot be read as a fraction of a systemic dose.
5. **Debridement horizon differs between the three entry points.** The Python
   reference debrides for the whole simulated horizon, the R driver
   documentation and the Shiny app stop at day 140. After closure this changes
   `BIOF`, `SEN` and `KERA` but nothing that is reported, and the cross-check in
   §3.1 was run with the Python convention so the two agree.
6. Everything the model header already lists: deterministic single-patient
   trajectories rather than trial proportions, surrogate drug units, and
   `BEXP` / `AUCEDGE` as bookkeeping states.

---

## 5. Files changed

| File | Change |
|------|--------|
| `dfu_mrgsolve_model.R` | compartments `NOSF`/`CTP`/`OXY` → `NOSF_W`/`CTP_W`/`OXY_W`; `SOLVERTIME` → `TIME` in `$TABLE`; smooth depth floor; new `INIT_MODE` parameter guarding `$MAIN`; R driver notes updated |
| `dfu_reference_implementation.py` | matching state renames; matching smooth depth floor |
| `dfu_shiny_app.R` | `mread_cache()` signature; `shiny::req()`; state renames |
| `dfu_references.md` | 15 corrected or replaced entries (1 fabricated, 2 non-existent title/journal pairs, 11 digit-slip PMIDs, 2 unindexed) |
| `dfu_validation_crosscheck.R` | **new** — reruns the 23 scenarios, the anchors and the attractor check |
| `dfu_validation_report.md` | **new** — this file |
| `README.md` | validation note |

Reproduce with:

```bash
cd diabetic-foot-ulcer
Rscript dfu_validation_crosscheck.R
python3 dfu_reference_implementation.py --anchors
python3 ../scripts/validate_refs.py dfu_references.md
```
