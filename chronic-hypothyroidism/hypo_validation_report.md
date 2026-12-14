# Chronic hypothyroidism QSP model — validation report

**Date (UTC):** 2026-12-14 · **Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Model:** `chronic-hypothyroidism/` · **Verdict:** FAIL → PASS (v2 rebuild, 8 held-out misses recorded)

Reproduce with (R 4.3.3, mrgsolve 2.0.1, shiny 1.8.0):

```bash
Rscript hypo_validate.R        # structure, 12 fitted + 24 held-out anchors -> hypo_validation_anchors.csv
Rscript hypo_fit.R             # re-derives all 12 fitted parameters (~6 min; --skip-axis ~15 s)
Rscript hypo_shiny_test.R      # every Shiny output under testServer, 4 input states
python3 ../scripts/validate_refs.py hypo_references.md
```

---

## 1. What was wrong with v1

### 1.1 Neither the model nor the app could run

* `hypo_mrgsolve_model.R` failed at `mcode()`: all 15 compartments were declared in
  both `$CMT` and `$INIT` ("Duplicated model names"), and nine compartments were
  also listed in `$CAPTURE`.
* `hypo_shiny_app.R` carried its **own inline copy** of the equations, and that copy
  did not parse either (`$PARAM` written as `TRH0=5.0 TSH0=...` without separators).
  It also required `shinydashboard`. The dashboard could never have started.

### 1.2 Patched to run, every arm was wrong

After removing the duplicate declarations (scratch copy only), the shipped scenarios gave:

| v1 scenario | TSH | FT4 (pmol/L) | FT3 (pmol/L) | HR |
|---|---|---|---|---|
| euthyroid, no drug | 0.22 | 3.0 | 7.2 | 93 |
| LT4 100 µg, athyreotic | 0.00 | 103 | 232 | 130 (cap) |
| LT4 100 + LT3 10 µg | 0.00 | 103 | 4 424 | 130 (cap) |
| LT4 dose 25 → 200 µg | 0 at every dose | 24 → 189 | 58 → 460 | 130 at every dose |

Causes:
* **No steady state.** The healthy untreated state was not an equilibrium. TT4 fell
  from 100 to 15 nmol/L because secretion (1.4 nmol/L/h) and disposal
  (0.0103/h × 100) were independent numbers. Meanwhile T4→T3 conversion
  (0.43 nmol/L/h) into a pool cleared at 0.029/h pushed T3 far above normal.
* **Unit error.** Absorbed LT4 was converted as µg ÷ MW × 10⁶ (that gives pmol,
  not nmol) and divided by Vss = 700 L instead of the ~10 L T4 space, so oral doses
  were about 14× too potent.
* **Double-counted drug.** LT4 and LT3 had their own central/peripheral compartments
  that never touched the hormone pools. The absorbed drug was added to TT4 a second
  time, so the "LT4 concentration" output meant nothing.
* **No useful feedback.** Thyroid secretion was linear in TSH, PD targets were
  ratios to baseline FT3 with hard caps, and the "dose-response" table showed
  TSH = 0 at every dose.

### 1.3 References and map

* **10/40 PMIDs were correct.** The paper given as the primary model source,
  "Berberich AJ et al. 2017 *Thyroid* — Development and validation of a mathematical
  model of the HPT axis" (PMID 29095128), has **no PubMed match** and is treated as
  fabricated. Two other references had no PMID. The rest pointed to unrelated
  papers (milk preservation, polio in Nigeria, trimethoprim resistance, …).
* The map drew **FT4 → D2 as activation**; T4 in fact *inactivates* D2 by
  ubiquitination, which is the mechanism behind the main clinical controversy in
  LT4 monotherapy. It also drew the duplicated LT4 compartments feeding TT4, and
  showed parameter nodes (Ka, F, CL) as mass sources.
* The README claimed "~421 nodes"; the file had 173.

---

## 2. What v2 is

A full rebuild, written as an mrgsolve model file with R helpers in `$ENV`
(`state_of()`, `sim_patient()`, `run_regimen()`, `titrate()`, `h_for_tsh()`,
`dose_for_tsh()`, `natural_history()`, 9 scenarios).

**24 ODE states, time in hours.** Rates are entered per day as in the kinetic
literature and converted once.

| Block | States | Key equations / sources |
|---|---|---|
| Hypothalamus–pituitary | TRH, PSIG, TSH, **CAPT** | central T3 signal = (1−AT4)·FT3 + AT4·FT4 (central D2 is ubiquitination-resistant, Werneck de Castro 2015). TSH secretion = TRH × acute Hill inhibition × thyrotroph capacity. CAPT adapts over ~20 d (hyperplasia ↔ suppression) |
| Gland | HTHY, GHYP, TPOAB | secretion saturates in TSH (DT 2.75 mIU/L, Dietrich 2016); TSH-driven hypertrophy; anti-TPO-driven loss of thyrocytes |
| Hormone pools (nmol) | T4C, T4P, T3C, T3T, RT3, D2 | Nicoloff 1972 spaces and turnover; thyroidal T3 = 20.6 % (Pilo 1990); T4 disposal 36 % → T3, 40 % → rT3; all clearance driven by **free** hormone; peripheral D2 ubiquitinated by T4 |
| Drugs | GUT4, GUT3 | absorbed LT4/LT3 join the endogenous pools (same molecule); salt→base factors; F 0.81 (Fish 1987; Wenzel 1977 measured 79 % fasting) |
| Read-outs | HR, LDL, REE, SYM, CTX, BMD, AFCUM, WT, TSHAUC | driven by receptor occupancy (plasma T3 + 0.3·FT4 for heart/liver, tissue T3 pool for brain/muscle) |

**Steady state is exact by construction.** All production and clearance constants
are back-solved in `$MAIN` from the euthyroid reference values (TSH 1.5, FT4 16,
FT3 4.9, TT4 100, TT3 1.8, rT3 0.35). Relative drift over 2 years is 5.9 × 10⁻¹⁰,
and T4 mass balance on LT4 closes to <1 % (absorbed 127 nmol/d = disposed 127).

**Why a thyrotroph-capacity state.** The first v2 draft, without it, raised TSH above
30 mIU/L on **day 5** after LT4 withdrawal (observed 17 ± 9 d). It also reached the
new TSH steady state 15 days after a dose change, faster than the 6–8-week clinical
recheck interval. The pituitary's secretory capacity grows in hypothyroidism and
atrophies under suppression; this is why TSH stays low for weeks after
over-replacement. Adding that one slow state fixed withdrawal timing (fitted) and
independently reproduced the 32-day delay of the LT3 bridge (held-out). It also put
the dose-change equilibration at 39 days.

---

## 3. Calibration — 12 fitted parameters, one anchor each

`hypo_fit.R` fits them in dependency order. KUB, AT4 and NP are fitted jointly
because they share three anchors.

| Parameter | Anchor | Observed | v2 |
|---|---|---|---|
| KUB 0.882 (D2 ubiquitination) | Jonklaas 2008 JAMA: post-thyroidectomy LT4 raising FT4 ×1.34 | T3 ×0.98 | 0.980 |
| AT4 0.126 (T4 weight in central signal) | Fish 1987 NEJM: TT4 vs controls once TSH normal | ×1.29 | 1.29 |
| NP 10.47 (pituitary Hill) | Biondi 1993: 163 µg/d in athyreotic adults | TSH undetectable | 0.050 |
| GT3 0.632 (T3 self-induced clearance) | Nicoloff 1972: kT3 in primary hypothyroidism | 0.50 /d | 0.500 |
| KCAP 0.035 /d (thyrotroph capacity) | Leboeuf 2007: LT4 withdrawal, TSH > 30 | 17 ± 9 d | 17.0 |
| FCA 0.958 (calcium) | Singh 2000 JAMA: TSH with CaCO₃ 1200 mg | 1.6 → 2.7 | 2.70 |
| GHR 0.829 | Biondi 1993: HR on suppressive LT4 | 84 vs 70 bpm | 84.0 |
| GREE 0.639 | al-Adsani 1997: REE, TSH 10 vs 0.1 | −15 % | 0.850 |
| BAF 4.60 | Sawin 1994 NEJM: AF, TSH ≤ 0.1 | RR 3.1 | 3.10 |
| GLDL 0.590 | Danese 2000: LT4 in mild thyroid failure | LDL −0.26 mmol/L | −0.260 |
| KA3 0.605 /h | Jonklaas 2015: TT3 Tmax after 50 µg LT3 | 2.5 h | 2.50 |
| KDES 0.061 /y | Vanderpump 1995: TPOAb+ with raised TSH → overt | 4.3 %/y (0.36 at 10 y) | 0.333 |

## 4. Held-out checks — 16 / 24 hit

| # | Check | Observed | v2 | |
|---|---|---|---|---|
| 3.1 | LT4 dose normalising TSH, athyreotic 70 kg (ATA 2014) | 1.6–1.9 µg/kg | 1.83 | HIT |
| 3.2 | TT3 vs controls at normal TSH (Fish 1987) | 1.06 (n.s.) | 0.958 | HIT |
| 3.3 | At normal TSH on LT4: FT4 ↑ and FT3 ↓ (Gullo 2011, n = 1 811) | both | 20.6 / 4.69 | HIT |
| 3.4 | T3 on 163 µg suppressive LT4 vs controls (Biondi 1993) | not different | ×1.12 | MISS |
| 3.5 | Singh: TT4 with calcium | ×0.94 | 0.955 | HIT |
| 3.6 | Singh: FT4 with calcium | ×0.88 | 0.955 | MISS |
| 3.7 | Singh: T3 unchanged | ×1.00 | 0.973 | HIT |
| 3.8 | al-Adsani: T3 barely moves between TSH 0.1 and 10 | ≥ 0.90 | 0.789 | MISS |
| 3.9 | TRUST (Stott 2017): TSH at 1 y, LT4 50 µg / placebo | 0.66 | 0.449 | MISS |
| 3.10 | TRUST: symptom-score difference | 0.0 (−2.0 to 2.1) | −2.18 | MISS |
| 3.11 | LT3 50 µg: time of TSH nadir (Jonklaas 2015) | 12 h | 14.2 h | HIT |
| 3.12 | LT3 50 µg: TSH still suppressed at 48 h | 2–3 d | ×0.52 | HIT |
| 3.13 | LT3 50 µg: HR rises after the T3 peak | yes | 8.3 h vs 2.5 h | HIT |
| 3.14–16 | Bunevicius 1999: FT4 ↓, T3 ↑, TSH similar | ↓ / ↑ / ≈ | 0.58 / 1.06 / 1.03 | HIT ×3 |
| 3.17 | Bunevicius: pulse slightly higher | > 0 | −4.0 bpm | MISS |
| 3.19 | Leboeuf: LT3 bridge 3 wk, then TSH > 30 | 32 ± 4 d | 30.0 | HIT |
| 3.20 | Arafah 2001: FT4 at 12 wk of estrogen on fixed LT4 | ×0.82 | 1.02 | MISS |
| 3.21 | Arafah: TT4 rises with TBG | > 1 | 1.57 | HIT |
| 3.22 | Days to 90 % of TSH change after +25 µg (recheck 4–8 wk) | 21–56 | 39 | HIT |
| 3.23 | T3 fractional turnover when thyrotoxic, TT3 3.8 (Nicoloff 1972) | 1.10 /d | 0.96 | HIT |
| 3.24 | Vanderpump: TPOAb+ with normal TSH → overt | 2.1 %/y (0.19 at 10 y) | 0 | MISS |
| 3.25 | Sawin: AF at TSH 0.1–0.4 not significantly raised | RR < 2 | 1.95 | HIT |

Plausibility (not counted): TT4 Tmax after 600 µg LT4 = 3.25 h. KA4 is an
assumption, since no verified source in this session reports a human Tmax.

### What the misses say

* **3.4, 3.8: the model defends plasma T3 less than patients do.** Across the
  whole LT4 range, measured T3 is almost flat. The model's T3 rises ~12 % at
  suppressive doses because the D1 pathway in the fast pool grows with FT4.
  Refitting with D2 at 80 % of conversion (sensitivity run) gave an identical
  scorecard, so the miss is structural, not a parameter choice.
* **3.6: partly data.** Singh's FT4 fell 12 % while TT4 fell 6 %, which no
  constant binding can produce. The model hits TT4.
* **3.9, 3.10 (TRUST).** In a patient with residual thyroid, 50 µg LT4 lowers TSH
  more in the model (×0.45) than in TRUST (×0.66). The steep feedback that
  Biondi/Fish force on athyreotic patients carries over to residual-gland patients.
  TRUST's placebo arm also regressed from 6.4 to 5.5, which a deterministic model
  cannot do. The symptom difference misses the CI edge by 0.2 points; the symptom
  scale is an assumption.
* **3.17.** In the model, swapping 50 µg T4 for T3 lowers cardiac occupancy
  because the HR read-out credits T4 agonism (needed for Biondi's HR 84 with normal
  T3). Bunevicius saw a small pulse rise.
* **3.20.** With clearance driven by free hormone, a TBG rise only transiently lowers
  FT4: the model recovers within ~4 weeks. Arafah's patients still had FT4 −18 % and
  TSH 0.9 → 3.2 at 12 weeks, so estrogen probably also raises T4 clearance or volume,
  which v2 does not model.
* **3.24.** One deterministic destruction rate cannot give TPOAb+ women with normal
  TSH a 2 %/y progression; those cohorts need a distribution of destruction rates.

---

## 5. Scenario results (v2)

From `scenario_all()`; 7-day means at the end of each arm.

| Scenario | Result |
|---|---|
| Dose-response, athyreotic 70 kg | TSH 139 (0 µg) → 16.8 (100) → 2.0 (125) → 0.17 (150) → 0.002 (200 µg) |
| Overt Hashimoto (TSH 68, FT4 6.0) | full dose (112.5 µg) reaches TSH 2.0 and start-low-titrate 0.9 by 1 y; untreated LDL 4.6, symptoms 49 |
| TRUST-like SCH (TSH 6.4) | LT4 50 µg: TSH 2.7 vs 5.9; symptoms 15.5 vs 17.6 |
| Bunevicius swap, stable patient | TSH 1.99 → 1.91, FT4 20.1 → 11.7, FT3 4.63 → 4.92 |
| Absorption | calcium TSH 2.0 → 3.3; gastritis/PPI (F ×0.78) TSH 19; same dose once weekly 4.2 |
| TSH suppression 10 y (2.3 µg/kg) | TSH 0.054, BMD −7.0 %, 10-y AF risk 26 % (Sawin observed 28 %) |
| LT4 withdrawal | TSH > 30 at 17 d; with LT3 bridge at 30 d |
| Natural history, TPOAb 600 | TSH 2.9 → 5.8 (10 y) → 13.4 (20 y) |

## 6. Shiny app

Rebuilt as a 9-tab `navbarPage`: patient · PK · HPT axis · PD markers · clinical
endpoints · scenarios · biomarkers · titration · validation. It **sources the model
file** instead of carrying its own copy. `hypo_shiny_test.R` renders all 12 outputs
under 4 input states (48/48). The app was also launched and all 9 tabs were viewed
in headless Chromium, with no Shiny errors.

## 7. Map

`hypo_qsp_model.dot` was redrawn to mirror the ODEs: 119 nodes, 13 clusters,
141 edges, no dangling or isolated nodes. All 24 states are drawn as thick boxes,
inhibition as red tee edges, feedback signals as dashed blue, and calibration
anchors as notes. Re-rendered to SVG and 150-dpi PNG.

## 8. References

52/52 PubMed-verified (v1: 10/40). Each entry states its role: fit, held-out,
derive or context.

## 9. Limits

Calibrated to group means; no inter-individual variability apart from the
autoimmune cohort grid. Symptom, bone, weight and REE-floor parameters are
assumption-labelled. Pregnancy, central hypothyroidism, non-thyroidal illness and
amiodarone are not modelled. This is not a dosing tool.
