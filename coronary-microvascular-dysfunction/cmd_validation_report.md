# Coronary Microvascular Dysfunction QSP model — validation report

**Date:** 2026-12-16
**Validated by:** Claude Code (`claude-opus-5-5`, Claude Opus 5.5)
**Directory:** `coronary-microvascular-dysfunction/`
**Verdict:** **FAIL → PASS (R port repaired; equations and calibration kept)**
**Toolchain:** R 4.3.3, mrgsolve, shiny, ggplot2/tidyr; Python 3 (reference model); Graphviz 2.43.0; headless Chromium (Playwright)

---

## 1. Summary

This model was built in a session with no R runtime. Every equation was written
twice: once in a dependency-free Python reference (`cmd_reference_model.py`),
which was run and produced every number in the README, and once in mrgsolve
(`cmd_mrgsolve_model.R`), which was never executed.

- **The Python reference is sound.** It reruns byte-for-byte identical to the
  committed `cmd_reference_output.txt` (about 6 minutes). Its equations are
  unit-consistent, its calibration is solved rather than hand-tuned, and its
  seven quantitative anchors match the published abstracts.
- **The R model did not compile.** A `$PARAM` annotation was split over two
  lines, so `mcode()` failed at parse time. Once that was fixed it ran. Compared
  with the reference value by value, it turned out to contain six porting
  defects that changed published conclusions. The worst: the vasospastic
  endotype had twice the reference's angina, every Bruce test ran on an
  untreated patient, and NT-proBNP went negative.
- All six were fixed by porting the reference's algebra line for line. The R
  model now reproduces the reference: **`cmd_validation_check.R` reports 272/275
  PASS, 0 FAIL**. The 3 MISSes are calibration targets the original author had
  already declared as misses.
- **References:** 229 PMIDs were checked against PubMed and 228 matched their
  titles. The mismatch is an Italian-language edition cited under a Korean
  title, so it was relabelled. Two of the README's "falsifiable predictions"
  contradicted the model's own output and were corrected.
- **Map:** it had no inhibition arrowheads at all, so every drug blockade read
  as activation. 62 inhibitory edges now have tee heads, and the map was
  re-rendered (184 nodes, 330 edges, 19 clusters).
- **Shiny:** 27/27 outputs render in `shiny::testServer`. In headless Chromium
  all 10 tabs load with no page errors. Tab 4 now uses the corrected heart-rate
  sweep, and the PRIZE reproduction that the tab-9 header promised has been
  added.

---

## 2. What was wrong

### 2.1 The R model could not be built (V1)

```
Error: improper annotation format
 input: profile (used for provocation and sensitivity runs)
 context: parse annotated parameter block (PARAM)
```

The `WL_FIX` description was wrapped onto a second line. mrgsolve annotations are
one line each. No R output had ever existed, so the README's statement that the
fixed-point and ODE forms "agree to 1e-6" (§V of the reference output) was
measured inside Python only.

### 2.2 Spasm state ported wrongly (V2)

| | Python reference (`fast_solve(spasm=True)`) | R v1 |
|---|---|---|
| arteriolar tone during an episode | own fixed point (controller re-equilibrates in 15 s) | the **non-spasm** tone state |
| spasm constrictor tone `d_SPASM·SPASM·(1+2·ROCK)` | added | **missing** |
| epicardial pressure loss | `SPASM_PD·SPASM·(1−anti)` | multiplied by an extra ROCK factor |
| afferent drive | averaged over the two states | computed from the averaged deficit |

Effect at 24 weeks in the untreated vasospastic endotype: angina **26.8/wk vs 12.9**,
SAQ **44.7 vs 50.2**. Amlodipine (6.4 vs 4.2/wk) and diltiazem (13.3 vs 5.0/wk)
were off by the same mechanism. The CorMicA vasospastic stratum gained 14.5 U
instead of 12.2.

### 2.3 The Bruce test never tested the treated patient (V3)

`cmd_bruce()` restarted from the last state of a treated run via `init()`. But
`$MAIN` unconditionally assigned `ROS_0 … TONE_P_0`, and in mrgsolve that
overrides `init()`, so every physiological state was reset to untreated. The
test then ran for 15 minutes and read **BN**, the 24 h first-order filter of the
afferent drive. That value moves about 1 % in 15 minutes, so the "time to angina"
was in effect a function of the day-average drive, not of the stage workload.
PRIZE, the 24-scenario Bruce column and Elliott-type comparisons were therefore
not computable in R.

### 2.4 Catheter-laboratory indices at the wrong workload; ACh test without a controller (V4)

`$TABLE` evaluated CFR, MR and IMR from the **ODE tone states**, i.e. at
whatever workload the diurnal profile had reached. That combined exercise tone
with resting pressures, so CFR oscillated through the day in the Shiny app
(`delta = 1 h`). The acetylcholine test added ACh tone with the metabolic
controller switched off, which gave the structural endotype an ACh flow reserve
of **0.24**. The hazard model's CFR had the same workload mismatch.

### 2.5 NT-proBNP went negative (V5; Python and R)

`dBNP/dt = KBNP_ON·(LVEDP − LVEDP0) − KBNP_OFF·(BNP − 60)` has the steady state
`60 + 300·ΔLVEDP`. Ranolazine lowers LVEDP by 1.5 mmHg, which gives **−380 pg/mL**
in the control endotype and −200 pg/mL in the functional one. This is now
log-linear: `BNP_ss = 60·exp(0.12·ΔLVEDP)`. The slope is an assumption with no
literature anchor; it is flagged as such in `cmd_references.md` §17. BNP feeds
nothing back, and the Python reference output stays byte-identical after the
change.

### 2.6 Heart-rate sweep reported resting values (V6)

`cmd_hr_sweep()` integrated 48 h at the fixed workload with sympathetic feedback
running, then printed **resting** DPTI/SEVR from `$TABLE` alongside the 24 h
filtered deficit. At 68 bpm it gave DPTI 44.4 / SEVR 1.35 where the README table
(at workload 3.2) has 26.1 / 0.716. The "43 % time / 57 % demand" decomposition
could not be reproduced from R.

### 2.7 Text that contradicted the model

- README §7.3 and references P2 said that after 21 days of a Rho-kinase
  inhibitor "some" structural patients fall below the 2.5 cut-off. The
  reference's own §XII prints **0/40 (0 %)**. The structural archetype moves
  3.67 → 3.62. The claim was rewritten as a conditional prediction.
- References P4 said aminophylline may be harmful in the structural endotype.
  The model gives +3.4 s, i.e. almost no effect.
- The map's title said "71-ODE"; the model had 60 (64 after this validation).
- README §10 reported the virtual-population CFR<2.5 prevalence as 62 % against
  an observed 53 %. Rerunning the reference sampler with seeds 1, 2 and 3 gives
  56 %, 54 % and 53 %, so 62 % was the top of the sampling spread. R gives 52 %.

---

## 3. What was changed

### 3.1 `cmd_mrgsolve_model.R`

- **V1:** the annotation is on one line.
- `$GLOBAL` holds line-for-line ports of the reference's `systemic()`,
  `demand()`, `passive_tone()` and `fast_solve()` (`cmd_hemo`, `cmd_mvo2`,
  `cmd_tp`, `cmd_fast`, bisection with the same 26 iterations), so both
  implementations evaluate every index the same way.
- **V2:** the spasm episode has its own fast loop (`TONE_SE`, `TONE_SP`; τ = 15 s),
  with the reference's spasm tone, bed occlusion and pressure loss. The deficit
  and the afferent drive are averaged per state.
- **V4:** a resting reference loop (`TONE_RE`, `TONE_RP`) supplies the hazard
  model's CFR. `$TABLE` computes rest, hyperaemia and ACh by bisection at
  workload 1, with the controller on for ACh. Compartments: 60 → **64**.
- **V3:** a new `KEEP_INIT` parameter stops `$MAIN` overwriting `init()`. New
  captures (`NOCI_W`, `DEF_W`, `DPTI_W`, `SEVR_W`, `HR_W`, `MVO2_W`, `FDIA_W`,
  `ENDOEPI_W`, `WL`) give the instantaneous read-outs at the current workload.
  `cmd_bruce()` bisects the stage time on `NOCI_W` against
  `NOCI_THR/(1+0.55·SENS)`, exactly as `exercise_duration()` does.
- **V6:** `cmd_hr_sweep()` evaluates the untreated state at the fixed workload
  and holds demand with a new `MVO2_SCL` parameter for the "time only" column.
  `cmd_onset_wl()` was added.
- `SENS0` presets now equal the reference's initial sensitisation, and
  `cmd_endotype_table()` evaluates at t = 0 as the reference does. The 3-way
  PRIZE decomposition is `cmd_prize_summary()`. `cmd_population()` evaluates at
  baseline by default, as the reference does. `obsonly = TRUE` is set in
  `cmd_simulate()`.
- **V5:** NT-proBNP is log-linear and starts at steady state.

Integrating the two extra loops as ODEs, rather than bisecting inside `$ODE`,
keeps a 24-week run at 6–8 s.

### 3.2 Other files

| File | Change |
|---|---|
| `cmd_reference_model.py` | NT-proBNP made log-linear (V5). The output is unchanged byte for byte. |
| `cmd_validation_check.R` | **New.** Parses `cmd_reference_output.txt` and compares every corresponding R number. Also checks calibration targets, positivity and untreated drift. |
| `cmd_validation_results.csv` | **New.** The 275 checks and their results. |
| `cmd_shiny_app.R` | Tab 4 uses `cmd_hr_sweep()`. Tab 9 gains the PRIZE decomposition (action button). Tab 10 evaluates at baseline. The 24-scenario table is cached per process. |
| `cmd_qsp_model.dot/.svg/.png` | Tee arrowheads on 62 inhibitory edges, a legend line, "71-ODE" → "60-ODE". Re-rendered (PNG at 150 dpi). |
| `cmd_references.md` | Ref 4 relabelled. P2 and P4 corrected. New §17 validation notes covering assumptions and unverified parameters. |
| `README.md` | Validation banner. §7.1 and §7.3 corrected. File table, a V1–V6 bug log and limitations added. |

---

## 4. Results

### 4.1 R reproduces the reference (block A, 241 checks, all PASS)

| Block | Checks | Example |
|---|---|---|
| A1 Rahman endotype table | 25 | functional CFR 1.826 / MR_rest 4.196 / MR_hyp 2.302 (ref 1.83 / 4.20 / 2.30) |
| A2 heart-rate sweep and onset workloads | 40 | HR 68: DPTI 26.11, SEVR 0.716, deficit 2.425 (ref 26.1 / 0.716 / 2.4264); 68→55 bpm time share 42.7 % (ref 43 %) |
| A3 24 scenarios × 7 read-outs | 168 | vasospastic untreated angina 12.93 (ref 12.90); aminophylline Bruce 620 s (ref 621) |
| A4 trials | 18 | PRIZE net −4.49 s, microvascular +0.00, BP +2.42, fluid −6.97 (ref −4.53 / 0.00 / +2.41 / −6.99); RWISE +2.27 / +1.21 U (ref 2.31 / 1.22); WARRIOR HR 0.896, ΔCFR 0.158, ΔSAQ 2.38 (ref 0.897 / 0.158 / 2.39); CorMicA +5.38 U (ref 5.38) |
| A5 virtual population | 2 | CFR<2.5 52 %, functional share 51 % (reference seed spread 53–62 % and 49–56 %) |

Tolerances are stated per check in the script. The only formulation
difference left is that R samples the 24 h burden filter at midnight, while the
reference reports the daily mean. hs-cTnI follows that filter within hours, so
its tolerance is 0.4 ng/L; the largest deviation is in the diltiazem /
vasospastic arm (3.17 vs 3.5).

### 4.2 Calibration targets (block B)

| Target | Model | Observed | Status |
|---|---|---|---|
| Rahman: control hyperaemic MR | 2.20 | 2.20 | PASS (fitted) |
| Rahman: functional resting MR / CFR | 4.20 / 1.83 | 4.2±1.0 / 1.83 | PASS (fitted) |
| Rahman: structural hyperaemic MR | 3.60 | 3.6 | PASS (fitted) |
| Rahman: structural resting MR | 7.71 | 6.9±1.7 | PASS (predicted, within 1 SD) |
| Rahman: control resting MR | 7.56 | 7.3±2.2 | PASS (predicted) |
| Rahman: structural CFR | 2.14 | 1.92 | **MISS** (+12 %, declared in README) |
| Rahman: CFR<2.5 prevalence | 52 % | 53 % | PASS |
| Rahman: functional share of CFR<2.5 | 51 % | 62 % | **MISS** (declared) |
| PRIZE ΔBruce | −4.49 s | −4.26 s (−19.60 to +11.06) | PASS |
| RWISE whole cohort ≈ null | +1.21 U | null | PASS |
| WARRIOR observable HR at 80 % contamination | 0.979 | 1.13 (0.94–1.37) | PASS |
| CorMicA ΔSAQ | +5.38 U | +11.7 U (5.0–18.4) | **MISS** on the point estimate (declared); inside the CI |
| Elliott 1997 aminophylline | +140 s | +110 s (632 vs 522 s) | PASS (direction and size) |
| Kelshiker 2022 hazard slopes | input | HR 1.16 / 1.08 per −0.1 CFR | used as given, abstract confirmed |

### 4.3 Sanity (block C)

- NT-proBNP is positive in all 24 scenarios, and SAQ stays within [0, 100].
- Untreated drift from week 24 to year 3: SAQ < 0.002 U and CFR < 1e-6 in the
  functional, structural and vasospastic endotypes. The 24-week end-points are
  therefore steady states. The starting state is not: SAQ starts at 70 and
  angina at 0, as in the reference. Trial arms share that start, and the
  transient is over by week 12.
- Steady-state resting heart-rate effect in the control endotype: ivabradine
  −11.2 bpm (the literature's −10 to −12 is consistent), bisoprolol 5 mg −7.8,
  nebivolol −6.5, diltiazem −3.0, ranolazine −2.6. Bisoprolol and diltiazem sit
  at the low end of clinical experience. Ranolazine's rate effect is larger than
  usually reported: the map attributes it to RWISE, but that value is not in the
  RWISE abstract, so it is recorded as unverified.

---

## 5. Remaining limitations (recorded, not fixed)

1. **CorMicA is under-predicted by about half** (+5.4 vs +11.7 U). The author's
   explanation (an optimistic control-arm representation, no placebo or
   expectation effect in the model) is plausible and untested.
2. **The acetylcholine test is weak.** The vasospastic archetype's ACh flow
   reserve is 0.92 because the controller absorbs the ACh tone. The model does
   not reproduce a positive COVADIS ACh test, and `cmd_classify()`'s ACh rule
   (< 0.9) never fires for a preset. No reported number depends on it. It
   follows the reference, where ACh tone is not blunted by anti-spasm drugs
   either.
3. **The structural CFR is 2.14 vs 1.92**, and the virtual population's
   functional share is 51 % vs 62 %.
4. **The Rho-kinase reclassification test does nothing** at the calibrated
   87.6 % adenosine reversal. It is a conditional prediction only.
5. **Drug concentrations are apparent:** oral bioavailability is not modelled,
   so the EC50s are apparent too. The NT-proBNP slope is an assumption.
6. **R's daily burden and afferent-drive columns are midnight samples** of 24 h
   filters, not daily means.

---

## 6. How to reproduce

```bash
cd coronary-microvascular-dysfunction
python3 cmd_reference_model.py           # ~6 min; output identical to the committed file
Rscript cmd_validation_check.R           # ~10 min; 277 checks, exits 1 on any FAIL
Rscript -e 'shiny::runApp("cmd_shiny_app.R")'
dot -Tsvg cmd_qsp_model.dot -o cmd_qsp_model.svg
dot -Tpng -Gdpi=150 cmd_qsp_model.dot -o cmd_qsp_model.png
python3 ../scripts/validate_refs.py cmd_references.md
```

---

## 7. Second validation pass, same day — one surviving defect

A second scheduled session validated this model independently on 2026-12-16,
against the pre-validation `main`, and reached the same verdict by the same
route: the mrgsolve port had never compiled (the wrapped `$PARAM` annotation);
NT-proBNP was a linear, unbounded function of filling pressure and went to
−380 pg/mL on ranolazine; and the treadmill test read the 24 h filter `BN`
after a 15 min simulation, so every Bruce test returned 900 s or 5 s and
`cmd_prize()` had no working implementation. All three were already fixed by
the primary pass above, by the same mechanisms — an exponential floored
NT-proBNP set point, and a bisected test on the instantaneous drive evaluated
at the workload in force. Two independent builds agreeing on the diagnosis
*and* on the repair is the strongest evidence this file has.

**One defect the primary pass did not catch survived**, and is fixed here:

```r
par <- c(par, extra)      # cmd_simulate(), line 1205
param(cmd_mod, par)
```

`c()` on two named lists **keeps both entries** when a name collides, and
mrgsolve takes the first — the endotype preset. So `extra` could never
override a parameter the preset had already set, which is precisely the set
anyone would want to override. Nothing in the model file noticed, because
nothing in the model file passes `extra`. The Shiny app passes it for all
eight sliders of its *"Physiology (overrides the preset)"* panel, so **every
one of those sliders was silently inert** on tabs 1, 2, 3, 5, 6, 7 and 8:

```
functional preset           MR_rest 4.1838   CFR 1.8143   MR_hyp 2.3060
with AUTO_OFF set to 0.20   MR_rest 4.1838   CFR 1.8143   MR_hyp 2.3060   <- no effect
with RMIN_F  set to 1.60    MR_rest 4.1838   CFR 1.8143   MR_hyp 2.3060   <- no effect
```

Every `c()` merge of a parameter list in the model is now `modifyList()`, which
replaces rather than appends. Verified in the running app through
`Shiny.setInputValue`, in headless Chromium: dragging the controller-offset
slider to zero moves the patient from

> CMD, FUNCTIONAL endotype — CFR 1.70, resting MR 4.02

to

> no coronary microvascular dysfunction — CFR 3.23, resting MR 7.55

which is the model's own central claim — that the functional endotype is a
controller defect and not a tone state — and it was not demonstrable in the
dashboard until now. Two regression checks were added (block C4). The suite is
**277 checks: 274 PASS, 3 MISS, 0 FAIL**, with the three MISSes unchanged.
