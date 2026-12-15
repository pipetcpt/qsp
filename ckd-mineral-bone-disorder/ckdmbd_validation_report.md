# CKD-MBD QSP model — validation report

**Date (UTC):** 2026-12-15
**Model directory:** `ckd-mineral-bone-disorder/`
**Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Verdict:** **FAIL → PASS** (v1 discarded, v2 rebuilt; 49/52 checks pass, 3 misses recorded)
**Alphabetical position:** 103 of 416

---

## 1. What was wrong with v1

The v1 model compiled, which is why nobody noticed. It had never been **run**.

### 1.1 The scenarios never had the patient in them

```r
sim_s1 <- mod %>% init(init_ckd) %>% ...
```

`init(mod, ...)` returns an *init object*, and piping it back into `init()` does
nothing but emit `Warning: found nothing to update: init`. Every one of the
seven scenarios therefore started from a patient whose phosphate, calcium, PTH,
FGF23, calcitriol, bone and vessels were all exactly **zero**.

### 1.2 And then the solver gave up

```
[lsoda] at t = 144 and step size h_ = 3.8e-09, the corrector convergence failed
[mrgsolve] lsoda returned with negative istate: -5
Error: simulation terminated.
```

`Rscript ckdmbd_mrgsolve_model.R` exits 1 at day 144 of the first scenario. No
figure, no summary table, no KDIGO target table was ever produced.

### 1.3 With the initial conditions forced in by hand, the physiology was worse

Patching the `init()` call and re-running gives:

| day | Pi (mg/dL) | Ca (mg/dL) | iPTH (pg/mL) | FGF23 (pg/mL) | Klotho | VC |
|----:|-----------:|-----------:|-------------:|--------------:|-------:|---:|
| 0   | 6.2  | 8.8   | 420   | 800    | 0.35  | 25  |
| 20  | 132.3| 14.9  | 0.15  | 1.25   | 4.00  | 28  |
| 60  | 316.9| 18.0  | 0.15  | 0.52   | 3.60  | 83  |
| 120 | 693.7| 123.7 | 0.15  | 0.52   | −2.35 | 439 |

* **Serum phosphate reached 132 mg/dL by day 20** and 694 mg/dL by day 120
  (normal 3.5). The dietary absorption term delivered 7.2 mg/dL/day while renal
  clearance was `0.0008 × GFR × Pi` = 0.012 /day. Nothing removed phosphate.
* **Serum calcium reached 124 mg/dL.** Lethal twenty times over.
* **FGF23 collapsed 800 → 1.3 pg/mL and PTH 420 → 0.15 pg/mL.** Both synthesis
  constants were roughly 100-fold too small for their first-order loss terms
  (`kFGF23_syn 0.02` against `kFGF23_deg 0.35`; steady state 0.06 pg/mL).
* **Soluble Klotho rose to 4× normal in CKD G5** — backwards — and then went
  **negative**, because `dxdt_Klotho = 0.04·GFR − 0.12·Klotho` has a steady
  state of 5.0 at GFR 15 and `GFR_act` itself went negative as calcification
  grew.
* **25(OH)D could not reach its own target.** Input was fixed at
  `0.08 + 0.1` with loss `0.02 × D25`, i.e. a steady state of 9 nmol/L, while
  the KDIGO check in the same file tested `s25D ≥ 50`. No arm could ever pass.

### 1.4 Units and dosing

PK rate constants were per **hour** (`Cin_ka 1.2`, `Cin_CL/Cin_V = 0.25`) while
the disease equations and `tgrid(0, 730, 1)` were per **day**. One solver clock
cannot be both. Dosing events then used `ii = 24` on that day grid, so
cinacalcet was given **once every 24 days** and paricalcitol was pushed as an
amount directly into a *concentration* compartment (4 µg → 4 ng/mL), while
etelcalcetide was multiplied by 1000 into the same kind of compartment
(5 mg → 5000 ng/mL, roughly 50× its real peak). `ev_seq()` was used to combine
the drugs of the triple-therapy arm, which places them **one after another in
time** rather than together.

### 1.5 Structural

`Sclerostin_eff` is used in `dxdt_OB` on the line above the one that declares
it. The Shiny app carried a **second, divergent copy** of the model text
(different RANKL and VC terms) — the classic way an app and its model drift
apart. 27 of 42 reference PMIDs pointed at unrelated papers (a mycorrhizal
fungus paper for "The promise of FGF23-based therapies", a spindle-cell lipoma
case report for the SLC34 review).

**Conclusion: v1 could not be repaired. It was rebuilt.**

---

## 2. What v2 is

21 → **22 ODE states**, one clock (**hours**), 10 scenarios, a virtual
population, and a 52-check validation suite in `ckdmbd_validation.R`.

### 2.1 The design rule that makes it checkable

Every regulatory term is written as a **ratio to its value in the normal
reference subject**, and every synthesis constant is *derived inside the model*
from the matching loss constant and the set point. The healthy subject is
therefore an **exact fixed point**: run it for ten years and iPTH, phosphate,
calcium, calcitriol, 25(OH)D, FGF23, Klotho and BMD move by less than 0.01 %.

CKD is then a perturbation of **GFR alone**. Nothing about the CKD-MBD
phenotype is typed in. A normal subject is given a residual GFR of
2 mL/min/1.73 m², thrice-weekly haemodialysis, reduced sun/dietary vitamin D
and a background of sevelamer 2400 mg/day, and run for six years. What comes
out is the presenting patient:

| | iPTH | Pi | corrected Ca | 1,25D | 25D | FGF23 | Klotho | BSAP | CTX | BMD |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| healthy | 40 | 3.50 | 9.50 | 45.0 | 30.0 | 45 | 1.00 | 20.0 | 0.30 | 1.000 |
| CKD G4 (GFR 20) | 261 | 4.86 | 9.9 | 24 | 20 | 648 | 0.64 | 23 | 0.9 | 0.93 |
| CKD G5D (GFR 2, HD) | 434 | 7.28 | 9.59 | 12.3 | 20.1 | 1940 | 0.32 | 23.9 | 1.13 | 0.86 |

Phosphate retention, secondary hyperparathyroidism, parathyroid hyperplasia to
5× normal, calcitriol deficiency, the 43-fold FGF23 rise, high-turnover bone
disease and progressive calcification are all **emergent**.

### 2.2 The mechanisms that do the work

1. **Phosphate and calcium are mass balances in mg/h** over a 14 L
   extracellular volume (1 mg/dL = 140 mg), with gut, renal, bone and dialyser
   fluxes — not relaxation equations toward a target. Tubular phosphate
   reabsorption starts at the value that balances a normal diet at normal GFR
   (0.857) and is then modulated by FGF23 signal and PTH.
2. **Dialysis is simulated as real sessions.** A smoothed thrice-weekly 4 h
   window drives dialyser clearance, so phosphate runs the clinical sawtooth and
   rebounds afterwards from a slowly exchangeable pool six times the size of
   the ECF (intercompartmental clearance 7 L/h, Spalding 2002). Labs are
   reported **pre-dialysis after the long interval**, which is where the clinic
   draws them; sampling anywhere else gives a systematically different number.
3. **FGF23 acts only through FGF23 × Klotho.** See §4 for what the falsifier
   says about how much that actually matters on dialysis.
4. **PTH secretion is the four-parameter sigmoid in ionised calcium** (Hill 6,
   non-suppressible fraction 5 %) with a set point that calcimimetics shift
   **left**, multiplied by VDR and phosphate terms and by gland mass, which
   grows logistically under the same stimuli and involutes when they reverse.
5. **Bone is a coupled OC → OB remodelling unit**, so over-suppressing PTH
   collapses *both* arms — adynamic bone falls out of the structure rather than
   being coded as a special case.
6. **Measured BMD = bone mass × degree of mineralisation.** Mineralisation
   rises when turnover falls, which is how an antiresorptive gains 5–9 %/yr
   without building new bone, and why an adynamic patient can have a reassuring
   DXA and brittle bone.
7. **Vascular calcification is irreversible** and is driven by the Ca × Pi
   product *and* by the absorbed calcium load from calcium-based binders —
   the variable that actually separated the two arms of Treat-to-Goal.

---

## 3. Validation results — 49 / 52

`Rscript ckdmbd_validation.R` → `ckdmbd_validation_output.txt`,
`ckdmbd_validation_results.csv`.

| group | what it tests | pass |
|-------|---------------|------|
| A | structural: fixed points, solver health, monotonicity | 12/13 |
| B | calibration targets (what the parameters were fitted to) | 17/17 |
| C | held-out behaviour nobody tuned | 15/17 |
| D | structural falsifiers (break a mechanism, check it is noticed) | 5/5 |

### 3.1 Calibration (B) — all 17 pass

| check | model | target | source |
|-------|------:|--------|--------|
| cinacalcet 90 mg/d, Δ iPTH at 1 y | −41.1 % | −55 to −33 % | Block 2004 (−43 %) |
| etelcalcetide 5 mg 3×/wk, Δ iPTH | −47.3 % | −62 to −38 % | Block 2017 (median −55 %) |
| etelcalcetide beats cinacalcet | yes | yes | Block 2017 head-to-head |
| paricalcitol 4 µg 3×/wk, Δ iPTH | −49.1 % | −58 to −32 % | Sprague 2003 (−40 to −50 %) |
| paricalcitol raises calcium | +0.32 mg/dL | +0.05 to +0.60 | Sprague 2003 |
| sevelamer 4800 vs no binder, Δ Pi | −2.65 mg/dL | −3.0 to −1.2 | Treat-to-Goal, DCOR |
| calcium-binder calcification at 1 y | +27.4 % | +15 to +40 % | Chertow 2002 (+25 %) |
| sevelamer calcification at 1 y | +4.3 % | 0 to +10 % | Chertow 2002 (flat) |
| cholecalciferol 2000 IU/d, 25D at 6 mo | 42.5 ng/mL | 30–50 | ~+10 ng/mL per 1000 IU |
| denosumab BMD gain over same regimen | +7.2 % | +3 to +9 % | Kim 2024 and others |
| G5D iPTH / Pi / Ca / 1,25D / 25D / FGF23 / Klotho | see §2.1 | all in range | KDIGO, DOPPS, Isakova |

### 3.2 Held-out (C) — 15 of 17, the two misses are the same miss

Passing without being fitted: FGF23 doubles **before** phosphate leaves the
normal range at GFR 30 (Isakova 2011); CKD G4 lands at iPTH 261, Pi 4.9,
FGF23 648; over-suppression (etelcalcetide 15 mg + paricalcitol 8 µg) drives
iPTH to 26 pg/mL and CTX to 14 % of baseline while **measured BMD rises 4.2 %** —
adynamic bone with a reassuring DXA; dialysate calcium 1.0 vs 1.5 mmol/L moves
serum calcium by 1.9 mg/dL and inverts the PTH response; restoring GFR to 60
normalises phosphate and removes 96 % of the FGF23 elevation while the
parathyroid gland stays at 4× normal (tertiary hyperparathyroidism) and the
calcification does not regress.

### 3.3 Falsifiers (D) — 5 of 5

| break this | expected | model |
|------------|----------|------:|
| restore normal FGF23 clearance | most of the elevation goes | −95.4 % |
| remove the phosphate drive on FGF23 synthesis | FGF23 stays < 5× normal | 3.1× |
| block parathyroid hyperplasia | iPTH falls > 40 % | −77.7 % |
| remove the calcium-load term from calcification | the two binders converge | 2.4 % apart |
| stop dialysis for 28 days | phosphate climbs steeply | +7.1 mg/dL |

---

## 4. Misses, recorded rather than tuned away

**1. The intradialytic phosphate fall is too shallow (32.9 %, literature 40–60 %).**
The slow pool is doing slightly too much buffering during the session. Making
the pool smaller would fix the fall and break the interdialytic rise, so it is
left alone and reported.

**2. The model is too sensitive to dietary phosphorus and to residual renal
function.** Going from 700 to 1600 mg P/day moves pre-dialysis phosphate by
5.0 mg/dL (a real dietary-restriction trial moves it by a few tenths), and
residual GFR 8 vs 0.5 mL/min moves it by 3.5 mg/dL (plausible direction, too
large a size). Both have the same cause: intestinal phosphate absorption is a
fixed fraction modulated only by calcitriol, with no saturation of NaPi-2b and
no adaptive down-regulation at high intake. This is the clearest thing to fix
next.

**3. Calcimimetics drop serum calcium further than the trials did.** Cinacalcet
90 mg/day gives −1.12 mg/dL against the −0.65 mg/dL of Block 2004, for an iPTH
fall that matches. The direction and the hypocalcaemia signal are right (and
match etelcalcetide, where −1.2 mg/dL and a floor at 8.4 are what the trials
show), but the model has no bone or soft-tissue calcium buffer that a real
patient recruits as PTH falls.

**4. Klotho is a smaller player in this model than the literature rhetoric
suggests.** The falsifier was originally written to assert that FGF23
resistance from Klotho loss drives the 40-fold elevation. It does not: holding
Klotho at normal changes steady-state FGF23 by only 11 %, because by CKD G5
tubular phosphate reabsorption is already switched off and extra FGF23 signal
has nothing left to do. The falsifier was re-pointed at clearance, which does
account for the elevation, and the claim in the model header was corrected. The
Klotho contribution is now reported as a number rather than asserted.

**5. No fracture, parathyroidectomy or mortality endpoint is simulated.** The
relative hazards in `$TABLE` are DOPPS-shaped algebraic read-outs of the state
variables, not time-to-event models, and they are labelled as such.

---

## 5. Other deliverables

* **Shiny app** (`ckdmbd_shiny_app.R`, 8 tabs). It **sources the model file**
  instead of carrying a copy, so the app and the scenario library cannot drift
  apart again. 85 forced output renders across five patient/regimen
  combinations with 0 errors, and all 8 tabs clicked through in headless
  Chromium with 0 console errors (10 plots, 2 tables).
  Two real bugs were found and fixed by that exercise: `req()` was being
  resolved to `mrgsolve::req` rather than `shiny::req` (the scenario tab threw
  on every render), and the dialysis-week plot crashed when a slider had not
  been initialised.
* **Mechanistic map** re-rendered: **312 labelled nodes, 11 clusters, 231
  edges**. An eleventh cluster was added for haemodialysis and the v2 state
  vector, and eight factual errors were corrected, including calcitriol drawn
  as *inhibiting* RANKL (it induces it), soluble Klotho drawn as *clearing*
  FGF23 (it is a co-receptor), cinacalcet bioavailability given as 35 % (it is
  20–25 %), and the Ca × Pi crystallisation threshold given as the obsolete 55.
* **References rewritten**: 49 entries, **49/49 PMIDs verified** against PubMed
  E-utilities (v1: 15 of 42). A table at the end names which reference each
  fitted parameter came from.

---

## 6. How to reproduce

```bash
Rscript ckdmbd_mrgsolve_model.R     # 10 scenarios + summary tables
Rscript ckdmbd_validation.R         # 52 checks -> csv + stdout
R -e 'shiny::runApp("ckdmbd_shiny_app.R")'
dot -Tsvg ckdmbd_qsp_model.dot -o ckdmbd_qsp_model.svg
dot -Tpng -Gdpi=150 ckdmbd_qsp_model.dot -o ckdmbd_qsp_model.png
python3 scripts/validate_refs.py ckd-mineral-bone-disorder/ckdmbd_references.md
```

Environment used: R 4.3.3, mrgsolve, shiny, dplyr, tidyr, ggplot2, Graphviz
`dot`, headless Chromium via Playwright.
