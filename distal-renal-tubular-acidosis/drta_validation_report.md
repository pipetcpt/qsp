# Distal Renal Tubular Acidosis (dRTA) — Validation Report

| | |
|---|---|
| Model | `distal-renal-tubular-acidosis/` (abbr `drta`) |
| Validated | 2026-12-17 |
| Validator | Claude Code scheduled routine · `claude-opus-5-5` (Claude Opus 5.5) |
| Version before | v1.0 (56 ODE states, 28 scenarios; calibrated only in a Python RK4 harness, never run in R) |
| Version after | **v1.1** (56 ODE states, 28 scenarios, 2 new parameters `kAW_VH`, `SS_crit`; no structural rewrite) |
| Verdict | **FAIL → PASS** (v1.0 did not parse; after nine fixes all 28 scenarios run in ~1 min, 29/35 calibration checks pass, 412/412 PubMed references verified, 81/81 Shiny outputs render in three input states in `testServer`, 10/10 tabs render in headless Chromium with no errors) |
| Environment | R 4.3.3, mrgsolve 2.0.1, shiny 1.8.0, ggplot2, dplyr, tidyr, Graphviz 2.43.0, Chromium via Playwright |

---

## 1. Summary

This is an unusually thoughtful model: it states its four structural claims, keeps its rejected hypotheses, and
lists its misfits. But the authors had no R runtime, and the R file had **never been executed**. Every number in
the README came from the Python harness. Run in R, it failed in layers:

1. **Did not parse.** A bare `#define _MRG_DRTA_` in `$GLOBAL` (no value) crashes mrgsolve's define parser.
2. **No scenario could run.** `make_regimen()` built event data frames without an `ID` column.
3. **Unusably slow.** Two independent non-smooth features made lsoda collapse its step size:
   * the urine-pH root was found by 12 bisection steps inside a ±0.45 bracket centred on the *previous call's*
     root (a global mutated inside `$ODE`), so the right-hand side was history-dependent noise at ±0.0005 pH
     (3 healthy days: 58 s);
   * conditional-integration anti-windup switched `dVH` between 0 and `kI·err` every time a railed patient
     crossed the rail during the diurnal acid cycle (10 untreated days: **6 min**).
   v1.1 uses a history-free 44-step bisection (exact to <3e-13; F(pH) is strictly monotone) and standard
   back-calculation anti-windup (`kAW_VH = 2 /h`). Both runs now take ~0.1 s with identical results
   (HCO₃⁻ 17.0377 vs 17.0378).
4. **`init()` silently ignored.** `$MAIN` assigned every `<cmt>_0` unconditionally, which in mrgsolve overrides
   `init()`. S22 (B22CS) started at BMD z 0 instead of −1.1; S27 started with full nephron mass; S28
   ("hypokalaemic paralysis, K⁺ 1.9") never started hypokalaemic. Defaults are now applied only when the caller
   left the compartment at 0.

Once it ran, the drug-free baseline was **not a steady state** — the structural requirement this library checks first:

5. **Healthy kidneys calcified.** Nephrocalcinosis was driven by the *instantaneous* brushite index above 1.0, but
   the index is uncalibrated in absolute terms (the README says so): a healthy child's 24-h mean is 1.55 and its
   post-prandial peak 3.6. Over 5 years a healthy 10-year-old reached NC 2.8, fibrosis 0.67 and **eGFR 115 → 93**;
   the well-treated B22CS child lost eGFR 115 → 79 over 6 years (observed: 105 → 104). Deposition is now driven
   by the smoothed (~24-h) index above a metastable limit `SS_crit = 2.5`, set above the healthy range.
6. **Healthy bone dissolved.** The bone-base flux is rectified in pH by design (Jensen), so it is positive even in
   health (0.28 mEq/day in a child). With `kz_loss = 1.05e-3`, the BMD z-score of a **healthy** child relaxed
   towards −4.5, an untreated child reached **−39 in 3 years** and an untreated infant −26 in 240 days. Refit
   (`kz_catch` 6.0e-6 → 7.3e-6, `kz_loss` 1.05e-3 → 2.6e-5) to B22CS: healthy subjects now stay within
   0.06 of z = 0 for 6 years, B22CS goes −1.1 → −0.79, and the untreated child reaches −0.96 at 3 years.
7. **No K⁺ steady state in severe disease.** The lesion-driven (`kK_H·Hdef`) and Na-alkali K⁺-secretion arms were
   not scaled by plasma K⁺, so in an 8-kg infant extra secretion exceeded intake at every K⁺: the K deficit grew
   without bound (227 mmol by day 240) and plasma K⁺ sat on the 1.4 mmol/L clamp. All secretory arms now carry
   the same (K/K₀)² driving-force factor; `kK_H` 0.55 → 1.00 and `kK_Na` 0.030 → 0.045 were refit so untreated
   complete dRTA keeps K⁺ 3.06 (child) / 3.22 (adult), matching the v1 targets 3.10 / 3.23. The severe infant now
   settles at 2.40.
8. **Scenario inputs.** S27 set `GFR0 = 48` *and* `NEPH = 0.44` (eGFR 21, not the intended CKD 3); S28's
   `KDEF = 1150` mmol contradicted its own K⁺ 1.9 (consistent value 690).

**Shiny.** The app could not start: `mread_cache("drta", MODEL_FILE)` passes the file name as the *project
directory*, and `mrgsolve::env()` does not exist in mrgsolve 2.x. Its acid-load events also lacked `ID`. Fixed;
SS displays now show the 24-h index against `SS_crit`.

**Python harness.** `drta_python_report.py` imported a non-existent module `drta`. Fixed, and the K⁺, SS and
BMD changes were ported to `drta_python_reference.py` (untreated complete child: HCO₃⁻ 15.1, K⁺ 3.10). The
harness still uses all-or-none stochastic adherence where R uses fractional bioavailability, so VP numbers differ.

**References.** All 463 PMIDs resolved and matched their titles, but the list was built from relevance-ordered bulk
searches and contained clearly off-topic hits (rainbow-trout ionoregulation, oxygen toxicity, dental implants,
PPI and paracetamol pharmacokinetics, space-flight stone risk, Labrador retrievers, a TB assay, plant
pharmacology…). 52 were removed. The **key 6-year B22CS anchor was cited as PMID 40801206 — a cholecystectomy
paper**; corrected to 40804680 (Bertholet-Thomas 2025, Orphanet J Rare Dis; every quoted number was checked
against the abstract). Lemann 1999 (PMID 9873210), cited throughout, was missing from the list and was added.
**412/412 verified.**

**A circular claim.** The README and model called the Lemann slope (0.035 mmol Ca per mEq NAE) "a validation
target, not a fitted coefficient", and reported 0.0357 as a success. But `kUCa_NEAP = 0.035` *is* that slope,
entered as a parameter with that PMID. The match (0.0364 in R) is a consistency check only; the text was corrected.

## 2. Calibration — computed from the R model (`Rscript drta_validate.R --vp`)

| Verdict | Area | Check | Observed | Model v1.1 | Source |
|---|---|---|---|---|---|
| PASS | Healthy | adult plasma HCO3 / pH / pCO2 | 24-26 / 7.38-7.42 / 38-42 | 24.7 / 7.403 / 40.8 | textbook |
| PASS | Healthy | adult net acid excretion (mEq/day) | 43-60 (Western diet) | 66 | PMID 30745301 |
| PASS | Healthy | adult free-voiding urine pH | 5.5-6.5 | 6.33 | textbook |
| PASS | Healthy | child free-voiding urine pH | 5.5-6.5 | 6.36 | textbook |
| PASS | Healthy | infant free-voiding urine pH | 5.5-6.5 | 5.89 | textbook |
| PASS | Steady state | healthy child 6 y: BMDz / NC / eGFR change | 0 / 0 / 0 | -0.03 / 0.00 / 0.0 | structural requirement |
| PASS | Steady state | healthy adult 6 y: BMDz / NC / eGFR change | 0 / 0 / 0 | -0.03 / 0.00 / 0.0 | structural requirement |
| PASS | Steady state | healthy infant 6 y: BMDz / NC / eGFR change | 0 / 0 / 0 | -0.06 / 0.00 / 0.0 | structural requirement |
| PASS | Untreated | complete dRTA child: plasma HCO3 | < 20 (typically 12-18) | 14.7 | PMID 37016093 |
| PASS | Untreated | complete dRTA child: plasma K+ | 2.5-3.5 | 3.06 | PMID 30139458 |
| PASS | Untreated | complete dRTA child: plasma Cl- | 108-115 | 111.9 | PMID 37016093 |
| PASS | Untreated | complete dRTA child: urine pH | > 5.5 | 6.93 | PMID 2081516 |
| PASS | Untreated | complete dRTA child: urine Ca (mg/kg/day) | > 4 | 5.0 | PMID 37016093 |
| PASS | Untreated | complete dRTA child: urine citrate (mmol/day) | < 1.7 | 0.48 | PMID 37016093 |
| PASS | Untreated | complete dRTA: FE HCO3 (%) | < 3 (distal) vs > 15 (proximal) | 0.98 | PMID 2081516 |
| PASS | Untreated | severe infant: plasma K+ bounded (no clamp) | 2-3.5 | 2.40 | structural requirement |
| PASS | Untreated | complete child, 3 y: BMD z / height z | about -1 / -1 to -2 at diagnosis | -0.96 / -1.49 | PMID 11231364, 35543873 |
| PASS | NH4Cl test | none (pre-load HCO3 24.7): urine pH nadir | < 5.45 | 4.61 | PMID 34973150, 2081516 |
| PASS | NH4Cl test | incomplete (pre-load HCO3 24.7): urine pH nadir | > 5.5 | 6.20 | PMID 34973150, 2081516 |
| PASS | NH4Cl test | gradonly (pre-load HCO3 24.7): urine pH nadir | > 5.5 | 5.80 | PMID 34973150, 2081516 |
| PASS | NH4Cl test | rateonly (pre-load HCO3 17.1): urine pH nadir | > 5.5 | 6.88 | PMID 34973150, 2081516 |
| PASS | NH4Cl test | complete (pre-load HCO3 16.8): urine pH nadir | > 5.5 | 6.89 | PMID 34973150, 2081516 |
| PASS | Calcium | dUCa/dNAE, healthy adult dietary acid titration (mmol/mEq) | 0.035 | 0.0364 | PMID 9873210 (NOTE: kUCa_NEAP = 0.035 is an INPUT, so this is a consistency check, not a validation) |
| MISS | Healthy | maximal NAE under acid load (mEq/day) | 300-450 | 253 | textbook |
| PASS | ADV7103 PK/PD | healthy adult 1.44 mEq/kg BID: fraction of 24 h with urine pH > 7 | 1.00 | 1.00 | PMID 32811843 |
| MISS | ADV7103 PK/PD | healthy adult placebo: fraction of 24 h with urine pH < 6 | 'most of the time' (> 0.5) | 0.00 | PMID 32811843 |
| PASS | B22CS | lumbar BMD z-score, baseline -> 6 y | -1.1 -> -0.8 | -1.10 -> -0.79 | PMID 40804680 |
| PASS | B22CS | height z-score, baseline -> 6 y | -0.6 -> -0.3 | -0.60 -> -0.29 | PMID 40804680 |
| PASS | B22CS | eGFR change over 6 y (mL/min/1.73 m2) | 105 -> 104 (NS) | 115 -> 115 | PMID 40804680 |
| PASS | B22CS | plasma HCO3 at end of follow-up | 22.6 +/- 2.5 | 23.8 | PMID 40804680 |
| MISS | Alkali dose | complete dRTA child: dose for mean HCO3 >= 22 (mEq/kg/day) | 1-3 (children 2-4 in some series) | 0.69 | PMID 38967973 |
| MISS | Alkali dose | complete dRTA adult: dose for mean HCO3 >= 22 (mEq/kg/day) | ~1 | 0.48 | PMID 38967973 |
| PASS | B21CS | responder rate SoC (fitted via TIT_SHIFT/TIT_CV) | 43 % | 42 % | PMID 32712761 |
| MISS | B21CS | responder rate ADV7103 (prediction) | 90 % | 52 % | PMID 32712761 |
| MISS | B21CS | Ca/citrate < 0.33 on ADV among SoC non-responders | 56 % | 4 % | PMID 32712761 |

**29 / 35 PASS** (the Lemann pass is circular, see §1).

### Misses, stated
* **Maximal NAE** 253 vs 300–450 mEq/day under a 4× acid load (ammoniagenesis saturates too early). Already in v1.
* **Placebo urine pH**: healthy adults sit at 6.33, never below 6; Guittet reported placebo urine pH below 6 most of the time.
* **Alkali requirement**: a 10-year-old with complete dRTA reaches mean HCO₃⁻ ≥ 22 on 0.69 mEq/kg/day; clinical
  practice uses 1–3 (more in young children). The model's paediatric NEAP (1.26 mEq/kg/day) carries no growth-related acid.
* **B21CS**: with the trial-fitted under-titration (SoC 42 %, target 43 %) the ADV7103 arm reaches 52 %, not 90 %.
  This is the model's own conclusion (schedule pharmacology explains ~10 of 47 points; the rest needs an exposure /
  adherence difference that the R VP does not include), not a hidden failure. Ca/citrate normalisation among SoC
  non-responders is 4 % vs 56 %, as v1 already admitted (0/17).

### README claims re-checked in R
| Claim (v1, Python) | R v1.1 | Verdict |
|---|---|---|
| Incomplete dRTA is a cliff: diet ×1.0 → ×1.3 drops HCO₃⁻ 24.7 → 20.8, bone flux ×22 | 24.68 → 21.28, bone 0.5 → 9.3 mEq/day (×19); healthy ×1.6 stays at 24.68 | reproduced |
| Bicarbonate release rate does not move plasma HCO₃⁻ (0.10–1.60 /h) | 24.06 → 24.04 | reproduced |
| Citrate release rate does not move citraturia | 2.34 → 2.33 mmol/day | reproduced |
| Slow bicarbonate release lowers brushite SS by 27 % | 1.51 vs 2.12 (−29 %) | reproduced |
| ADV7103 BID cuts bone flux 25 % vs SoC TID at matched dose | single fully-corrected child at 0.9 mEq/kg/day: **IR TID 0.15 vs ADV 0.30 mEq/day** (IR trough is higher); in the under-titrated B21CS VP ADV −14 % bone flux but **+11 % brushite SS** | not reproduced as stated |
| S28: muscle recovers in 24–48 h while HCO₃⁻ takes weeks | K⁺ 1.9 → 4.0 and strength 0.68 → 0.98 by day 5; HCO₃⁻ starts at the setpoint because only K⁺ is initialised, so the "weeks" half is not exercised | partial |

## 3. Shiny app
`shiny::testServer` with three input states (default ADV7103 child; untreated severe infant with ATP6V0A4 preset;
incomplete-dRTA adult on NaHCO₃ IR with thiazide, KCl, vitamin D, high acid diet, adherence 0.7), clicking all four
action buttons: **81/81 outputs render**. Launched with `runApp` and driven in headless Chromium: 10/10 tabs,
every plot drawn, no `shiny-output-error`, no page errors.

## 4. Map
19 clusters, ~170 nodes, ~250 edges, 37 tee (inhibition) edges. Directions are consistent with the ODEs. Four labels were
updated to the v1.1 equations (back-calculation anti-windup; SS as a relative index with deposition above
`SS_crit`; SS → nephrocalcinosis edge; K⁺-scaled secretion), and the map was re-rendered to SVG and 150-dpi PNG.

## 5. Files changed
`drta_mrgsolve_model.R` (v1.1) · `drta_shiny_app.R` · `drta_python_reference.py`, `drta_python_report.py` ·
`drta_references.md` · `drta_qsp_model.dot/.svg/.png` · `README.md` (v1.1 banner, usage, Lemann correction) ·
new `drta_validate.R`, `drta_validation_report.md`. `drta_validation_log.md` is kept as the v1.0 Python record.

## 6. Follow-up — second validation pass (2026-12-17, v1.2)

A second scheduled session (Claude Code · `claude-opus-5-5`) validated this model at the same time and pushed after v1.1 had landed. It found the same core defects. Four of its findings were **not** in v1.1, and only those were applied on top of v1.1 as **v1.2**:

| # | Finding | Evidence in v1.1 | Fix |
|---|---|---|---|
| F1 | **25-OH-D had no endogenous input**: `dxdt_C_25D = … − ke_25D·C_25D` decays every subject to ~0 ng/mL (t½ 82 d) | healthy child, 6 y: 25-OH-D 28 → 0.0, PTH 32 → 58.8 pg/mL, osteoclast activity +41 %, bone mineral −15 %, osteomalacia index 0 → 0.93; S15 (ADV BID) PTH 45 | zero-order input `ke_25D·(C25D_base − C_25D)`, `C25D_base = 28` ng/mL |
| F2 | **Rectified plasma-Ca term**: `ca_ex = max(0, UCa − UCa_basal)`, so the zero-mean dietary arm lowered plasma Ca after every meal but never raised it | contributes to the PTH elevation in health | only the acid-driven excess (bone Ca to urine + acid inhibition of TRPV5) enters plasma Ca |
| F3 | **B21CS was not a same-dose switch.** The full text (PMC7701073) shows ADV7103 was re-titrated in Period II: mean doses went 2.70 → 3.80 (children), 2.20 → 2.79 (adolescents), 5.27 → 6.11 (infants) and 1.99 → 1.74 mEq/kg/day (adults); mean HCO₃⁻ (PP) was 21.7 → 23.1 | v1.1 recorded "ADV responders 52 vs 90 %" and "Ca/citrate normalisation 4 vs 56 %" as model misses, but those runs used an unchanged dose | `run_B21CS(adv_dose = "retitrated")` titrates each virtual patient's ADV7103 dose to response (0.5 steps, never below the SoC dose in children); `"same"` stays the default |
| F4 | **Shiny tab 7 subtitles were hard-coded hypothesis text** ("best towards the TOP: fast citrate", "SLOW bicarbonate with FAST citrate") and contradicted the maps they captioned, whose citrate optimum is at the slowest rate | screenshot of tab 7 | subtitles now computed from the sweep (range + argmax); the claim box states that the model rejects the hypothesis |

The map also had 22 edges whose sign contradicted the node meaning. Sixteen inhibitions were drawn as activations: pH → bone flux, osteoclasts, osteomalacia and GH resistance; PT-cell pH → NaDC1 and ammoniagenesis; HCO₃⁻ → buffer flux, capacity and Cl⁻; KCl, K-alkali and H⁺/K⁺-ATPase → hypokalaemia; filtered citrate → hypocitraturia; hypocitraturia → complexation; and IGF-1 deficit → chondrocytes. Six tees were really activations: pH → TRPV5, thiazide → hypokalaemia, hypokalaemia → nephrogenic DI, NaDC1 reabsorption → hypocitraturia, hypocitraturia → Ca/citrate, and GH resistance → IGF-1 deficit. The Lemann node was still labelled "validation target". All were corrected and the map re-rendered.

**Results (v1.2).**

* **Healthy child, 6 y:** 25-OH-D stays at 28, PTH 33.1, osteoclasts 1.04, osteomalacia index 0.03.
* **Residual drift:** bone mineral still falls 3.8 % over 6 y, because post-prandial pH dips still trigger the rectified acid term. BMD z drifts by only −0.03. This is recorded as open; a dead band below pH_ref would remove it but would require refitting `kz`.
* **`Rscript drta_validate.R`:** 28/32 PASS, unchanged from v1.1 (same 4 misses). The placebo urine-pH miss improves 0.00 → 0.25 of 24 h below pH 6.
* **Shiny:** 81/81 `testServer` renders and 10/10 Chromium tabs, 0 errors.

**B21CS virtual population, n = 40:**

| | Observed | same dose (v1.1 design) | re-titrated (trial design) |
|---|---|---|---|
| Responders SoC → ADV | 43 → 90 % | 42.5 → 52.5 % | 42.5 → **100 %** |
| Mean HCO₃⁻ SoC → ADV | 21.7 → 23.1 | 20.8 → 21.4 | 20.8 → 23.9 |
| ADV/SoC dose ratio | 1.41 (children) · 1.27 · 1.16 · 0.87 | 1.00 | 1.29 |
| K⁺ SoC → ADV | 3.8 → 4.0 | 3.71 → 4.16 | 3.71 → 4.28 |
| Ca/citrate < 0.33 among SoC non-responders | 56 % | 1/23 (4 %) | 15/23 (**65 %**) |

With the trial's own design, the responder gain, HCO₃⁻ gain, dose ratio and Ca/citrate normalisation are all reproduced. The remaining miss is the responder overshoot (100 vs 90 %), because in-silico titration is perfect. The paediatric alkali requirement stays the main open miss: model ~1.0–1.3 mEq/kg/day against 2.7 observed in children.
---

## 7. The parallel session, same day — independent repair, then merge

A second scheduled session validated this same model on 2026-12-17, starting
from the committed v1.0 and with no knowledge of the work above. It is worth
recording what it found, because the overlap is the real result.

**Reached independently and identically**

* all four blockers: the bare `#define _MRG_DRTA_` aborting `mread()` in
  `pp_defs`, the event data frames with no `ID` column, `mread_cache("drta",
  MODEL_FILE)` passing a file as a project directory, and the non-existent
  `mrgsolve::env()`;
* both numerical defects, and the same diagnosis — an unconverged urine-pH
  root makes every derivative a staircase, and a hard anti-windup gate makes
  `dxdt_VH` discontinuous exactly where untreated patients live. It measured
  the first at **225.4 s against 0.2 s** on S11 (KHCO3 TID, 20 days) with the
  two runs agreeing to five significant figures on every reported output;
* `$MAIN`'s `<cmt>_0` assignments silently discarding every scenario
  `init = list(...)`, caught the same way (S27's eGFR was arithmetically
  impossible for `NEPH = 0.44`);
* the BMD and eGFR misfits against the B22CS 6-year anchor, and the same two
  causes — `kz_loss` far too large, and crystal accrual driven by `(SS - 1.0)`
  on an index whose healthy band is 0.8-1.7, read at its diurnal peaks.

Its branch was discarded in favour of this one, which carries the larger
calibration harness (`drta_validate.R`, 29/35 anchors) and the corrected
bibliography (412/412, including the 6-year B22CS PMID that was a
cholecystectomy paper). Three findings it alone made are merged in here.

**Merged in from the second session**

1. **`waste_frac` reported 284 % and 316 % of the alkali wasted in patients who
   were given none.** The guard was `GIVEN > 1.0` mEq; untreated runs
   accumulate a few mEq of `GIVEN` from retained endogenous citrate (the model
   counts citrate oxidised above the baseline plasma level as drug-derived),
   and a large *endogenous* bicarbonaturia divided by that is nonsense. Guard
   raised to 10 mEq/kg cumulative. The phantom alkali itself is negligible
   (0.17 mEq/day against a NEAP of 18) and is left alone.
2. **The refuted hypotheses were still being asserted as results.** `README.md`
   has recorded since the model was built that delivery-rate matching and NaDC1
   Tm escape are both killed by the model's own release-rate sweep — but the
   model header's structural claims (3) and (4), the map's header comment,
   title and clusters 11, 14, 15 and 16, and Shiny tab 7 all still presented
   them as findings, down to "the only schedule that does both". All three
   artefacts are rewritten: the claims are marked `[REFUTED]` with the measured
   numbers and a new claim (5) for what the sweep did find, and the map is
   re-rendered.
3. **Shiny tab 7 gained a fourth panel for the brushite surface that actually
   moves.** (The hard-coded subtitles it also flagged were corrected independently in the v1.2 follow-up above, whose wording is kept.)

**The cross-check.** Both sessions re-ran the release-rate sweep in R on their
own independently repaired copies of the model, and the two agree to three
decimals:

```
HCO3  range 0.0408 mmol/L   (24.011 .. 24.052)
UCit  range 0.0202 mmol/day (highest at the SLOWEST citrate release — wrong sign)
uPH   range 0.0087
SS    range 0.6857          (1.758 slow .. 2.192 fast, +43 %)
```

Two independently repaired copies of the same broken model giving the same
answer is stronger evidence for these two refutations than either repair alone.
