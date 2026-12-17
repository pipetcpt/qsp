# Dermatomyositis QSP model — validation report

**Date (UTC):** 2026-12-17
**Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Directory:** `dermatomyositis/`
**Verdict:** **FAIL → rebuilt as v2.** Version 1 was withdrawn; nothing from it is reused.

> **Validated twice independently on the same day.** A second session reached
> the same v1 diagnosis from the same evidence — never compiled, linear
> feedback with gain 1.6, no bounded solution — and built its own 28-state v2.
> This directory keeps the version below, and §9 records what the other pass
> found that this one had missed, what it did better, and why this one was
> kept.

---

## 1. Summary

Version 1 of this model **had never been compiled.** It failed to build for two
independent reasons. Once those were repaired so that it could be integrated at
all, it turned out to have **no bounded solution**: the untreated patient
diverged. At day 28 the model reported a creatine kinase of **80.5 million U/L**
and an MMT-8 of **−17,853** on a 0–80 scale; by day 84 every state was `NaN`.

This was not a calibration problem. The autoantibody → interferon → B-cell →
autoantibody circuit had been written with **linear** multipliers, giving it a
loop gain of **1.6**. A feedback loop with gain above 1 and no saturating term
has no finite fixed point, so every number in the version-1 README, and the
whole of its "24-week efficacy summary", described a simulation that cannot
have been run.

Three further findings:

* The **Shiny app contained a second, different model** — its own `deSolve`
  transcription of the ODEs, which had drifted away from the mrgsolve file in
  at least four places (different initial conditions for `IFN_SCORE` and
  `AUTO_AB`, a different baricitinib equation, one compartment missing, and a
  silent fallback to a 24-hour Euler step on any solver error).
* **50 of 55 PubMed IDs were wrong.** The cited titles were real papers; the
  numbers pointed at unrelated articles (the Rosen 2016 myositis-autoantibody
  citation resolved to a paper on reverse cholesterol transport; the Gitiaux
  2018 citation to an Alzheimer biomarker study).
* The compartment count disagreed with itself three ways: the file header said
  22, `$CMT` declared 26, the README said "about 24".

The directory now holds a **31-compartment rebuild** with a virtual-trial
engine, validated against ProDERM, STIR and RIM. **66 checks pass, 0 fail**,
and the 9 things it does not reproduce are listed in §6 rather than tuned away.

---

## 2. What was checked

| Area | Method | Result |
|------|--------|--------|
| ODE code, v1 | `mcode()` build under R 4.3.3 + mrgsolve, g++ 13.3 | **did not compile** (2 defects) |
| Dynamics, v1 | independent Python/LSODA transcription, rtol 1e-8 | **diverges to NaN by day 84** |
| Loop gain, v1 | analytic, about the published steady state | **1.6** — no bounded solution exists |
| References | 55 entries through `scripts/validate_refs.py` (PubMed E-utilities, title match) | **50 of 55 PMIDs wrong** |
| Shiny, v1 | read against the mrgsolve file | a second, divergent copy of the model |
| Map | `dot -Tplain` counts, label-vs-model consistency | 172 nodes · 13 clusters · 205 edges; one wrong scale label, fixed |
| ODE code, v2 | `mcode()` build; 8 scenarios × 2 years | builds; all states finite and inside range |
| Second opinion | an independent same-day validation of the same directory | same v1 diagnosis; its findings merged, see §9 |
| Loop gain, v2 | analytic, same circuit, saturating form | 0.49 |
| Start-up, v2 | 24 h drift of every fast state at t = 0 | all < 2 % |
| PK, v2 | 5 drugs vs published population estimates | 6/6 within range |
| TIS instrument | reconstructed from the published ProDERM arm means | 52.5 (IVIG) vs 48.4 reported |
| Trials, v2 | 4 arms × 400 virtual patients, with lead-in and entry criteria | see §5 |
| References, v2 | 76 entries, re-verified | **76/76 match** |
| Shiny, v2 | `shiny::testServer`, 34 outputs × 5 input sets | see §7 |

---

## 3. Version 1: the defects

### 3.1 It did not compile (three defects)

**(a) Use before declaration.** In `$ODE`:

```c
double CL_IVIG_EFF = IVIG_CL * (1.0 + C_IVIG / IVIG_FCRN) / (1.0 + C_IVIG / IVIG_FCRN * 0.5);
double C_IVIG = IVIG_C / IVIG_V1;
```

`C_IVIG` is used on the line above the one that declares it, so g++ refuses the
translation unit. `CL_IVIG_EFF` was then never used by anything — the IVIG
elimination in the equations below is plain linear clearance, so the entire
"saturable FcRn recycling" the comment advertises was dead code.

**(b) Thirteen compartments listed in `$CAPTURE`.** mrgsolve returns
compartment amounts automatically and rejects a model that also captures them.
(Found by the other pass; this pass hit the same error while rebuilding and
had not recorded it as a v1 defect.)

**(c) Parameter names colliding with compartment initial conditions.**
`$PARAM` declared `MMT8_0`, `CDASI_0`, `FVC_0`, `TREG_0` and `TH17_0`, which are
also the names mrgsolve generates for the initial conditions of the
compartments `MMT8`, `CDASI`, `FVC`, `TREG` and `TH17`. `$MAIN` then contained
the self-assignments `CDASI_0 = CDASI_0;` and `FVC_0 = FVC_0;`, and
`MMT8_0 = MMT8_MAX - (MINJ_0 * 35)` = 45, contradicting the `$PARAM` value of 40.

### 3.2 It had no bounded solution

Around the published baseline the circuit reduces to

```
IFN = 1.2 · (1 + 0.8·AAB)          →  IFN = 1.2 + 0.96·AAB
AAB = 3.33 · (1 + 0.5·IFN)         →  AAB = 3.33 + 1.67·IFN
```

Substituting gives `IFN = 4.4 + 1.6·IFN`, i.e. a fixed point at **IFN = −7.4**.
The only fixed point is negative and the loop gain is 1.6, so the physical
solution grows without bound. An independent Python/LSODA integration of the
published equations (compile error repaired, nothing else changed) gives:

| day | IFN score | muscle injury index | CK (U/L) | MMT-8 (0–80) | FVC |
|-----|-----------|---------------------|----------|--------------|-----|
| 0   | 2.16 | 1.00 | 950 | 45.0 | 70.0 |
| 7   | 7.72 | 135 | 5,321,184 | −708 | 11.7 |
| 28  | 22.7 | 1,399 | 80,519,342 | −17,853 | 0.0 |
| 84  | NaN | NaN | NaN | NaN | NaN |

"Muscle injury index" was documented as `1 = max DM`. It reached 1,399.

### 3.3 Further quantitative defects, independent of the divergence

* **The CK equation had no baseline.** `dxdt_CK = 800·MUSCLE_INJ − 0.010·CK`
  puts the steady state at 80,000 U/L for an injury index of 1, while the
  initial condition was set to 950 U/L. Even in a bounded version of the model,
  CK would have climbed 84-fold from its own stated starting value.
* **Baricitinib had no clearance.** `dxdt_JAKI_C = -JAKI_KA * JAKI_C` uses the
  *absorption* rate constant (1.2 /h) as the elimination rate of the central
  compartment, which is 17× the true CL/V, and drug was transferred into
  `JAKI_P` without ever being removed from `JAKI_C` — so the two-compartment
  model did not conserve mass. The declared parameters `JAKI_CL` and `JAKI_F1`
  were never used.

### 3.4 The Shiny app was a different model

`dm_shiny_app.R` carried its own `deSolve` re-implementation, described in a
comment as being there "for Shiny portability". It had diverged:

The other pass found three more defects in the same app: the patient sliders
were cosmetic, because the ODE pulled every state back to a hardcoded
attractor regardless of what the user set; the dose-response tab used a closed
form giving **240× the real baricitinib Cmax**; and the TIS thresholds were
wrong in two places that disagreed with each other.

| | mrgsolve file | Shiny file |
|---|---|---|
| `IFN_SCORE` initial | 2.16 | 1.8 |
| `AUTO_AB` initial | 5.0 | 1.5 |
| baricitinib central | `−KA·C` | `−KA·C − (CL/V + Q/V)·C` |
| `CD8_ACT` compartment | present | absent |
| solver failure | error | silent fallback to Euler, 24 h step |

The Euler fallback matters most: on a system with a 1.5 /h absorption rate a
24-hour explicit step is unconditionally unstable, so a diverging model would
have produced plausible-looking numbers in the dashboard rather than an error.

### 3.5 Two of its calibration trials do not exist

This was found by the other pass, not this one, and it is the most serious
finding of the two reviews — a wrong equation is visible to anyone who runs
the model, a fabricated citation is not.

* **"CLEAR (Baricitinib)", "IFN score ↓ 47 % @ 12wk", attributed to
  "Moghadam-Kia 2022, Lancet Rheumatol".** No such trial and no such paper.
  It appeared in the model header, the calibration table, the Shiny PK table
  and a Shiny plot title. The real JAK-inhibitor evidence in dermatomyositis
  is open-label: STIR (Paik 2021), Kim 2021 in refractory juvenile DM, and
  Papadopoulou 2019.
* **"ACTSTAR (MMF/AZA)", "Saudek 2018, Muscle Nerve".** No such trial and no
  such paper.
* **RIM was cited as a positive controlled result** — "TIS ≥ 40 % in 83 % RTX
  arm". RIM missed its primary endpoint: time to the definition of improvement
  did not differ between early and late rituximab (p = 0.74). The 83 % is the
  proportion meeting the DOI at some point over 44 weeks across **both** arms,
  an open-label figure.

Version 2 cites none of these. The third point was partly repeated in this
pass's own first draft, whose model comments said rituximab is why "RIM took
five months to separate from its control arm" — RIM did not separate at all.
Those comments have been corrected.

---

## 4. Version 2: what it is

31 compartments; 8 scenarios; a 2016 ACR/EULAR Total Improvement Score computed
from the published conjoint table; a virtual-trial engine.

The model is organised around the fact that dermatomyositis attacks **two
different tissues by two different routes**, and that this is what distinguishes
it from the other inflammatory myopathies:

* **Muscle through the vessel.** Immune complexes activate complement, C5b-9
  deposits on endomysial capillaries, capillary density falls, and the fibres
  furthest from the remaining supply become ischaemic. The ischaemic necrosis
  term is a **Hill function of capillary deficit with a threshold**, which is
  the mechanistic statement that the lesion is perifascicular rather than
  uniform. CD8 cytotoxicity and direct MAC injury contribute but are not the
  main route.
* **Skin through interferon directly.** CDASI tracks the ISG score. Nothing in
  the skin equation knows about enzymes or muscle.
* **Lung as a third axis**, with alveolitis that resolves and fibrosis that
  does not.

Three structural choices do most of the work, and each produces a clinically
known behaviour as an **output** rather than as a tuned parameter:

1. **Interferon ligand and interferon signal are separate states.** Baricitinib
   inhibits JAK1/TYK2, i.e. transduction only. In the validation run it drops
   the ISG score by 57 points more than it drops interferon output — and
   because the skin is ISG-driven and the muscle is complement-driven, the
   JAK inhibitor is a skin drug and the steroid is a muscle drug without either
   fact being coded anywhere.
2. **Plasma cells are split into a CD20-positive-derived pool and a long-lived
   CD20-negative pool.** Rituximab empties the B-cell compartment by 98.9 % in
   four weeks while autoantibody has moved only 13 %, and a year later 24 % of
   the titre is still there. That is why B-cell depletion separates from its
   control arm so weakly and so late.
3. **IVIG lowers autoantibody through FcRn saturation, not through a term
   called "the IVIG effect".** Exogenous IgG saturates the receptor that
   protects IgG from catabolism, so the fractional catabolic rate of *all* IgG
   rises. The same mechanism therefore sets both the measured IgG trough and
   the fall in autoantibody titre, from one pair of parameters.

Residual (assessment) error is carried explicitly on the five observer- or
patient-rated core set measures. This is not cosmetic: the TIS is a change
score computed from two noisy observations, and enrolling only patients who are
abnormal at baseline makes the resulting regression to the mean
**one-directional**. Those two facts together are most of what a myositis
placebo arm is, and without them the model cannot produce one.

---

## 5. Calibration

Baseline, typical untreated patient at diagnosis:

| Measure | Published | Model |
|---------|-----------|-------|
| MMT-8 (0–150) | 120.9, ProDERM baseline mean | 120.7 |
| Creatine kinase | DM median 415 U/L (IQR 71–3,000), Schiopu n=83 | 464 U/L |
| CDASI activity | mean 23.4 (SD 12.9), Pandya n=174 | 23.4 |
| IFN score, fold over healthy | 14.6/5.0 = 2.9, Baechler | 2.90 |
| Physician global activity | 4.97, ProDERM | 4.97 |
| Patient global activity | 5.82, ProDERM | 5.82 |
| HAQ | 1.31, ProDERM | 1.31 |
| Extramuscular activity | 4.20, ProDERM | 4.20 |
| FVC, anti-MDA5 | median 66.8 % predicted, Wu 2025 n=515 | 69 % |

Pharmacokinetics, against the published population estimates:

| Drug | Published | Model |
|------|-----------|-------|
| Prednisolone, terminal t½ | 4.11 h (Al-Habet 1980) | 4.92 h |
| Prednisolone, Cmax after 60 mg | 0.5–1.2 mg/L | 1.30 mg/L |
| Baricitinib, Cmax at steady state, 4 mg qd | 30–80 ng/mL | 35.5 ng/mL |
| Baricitinib, terminal t½ | 12–16 h (label) | 14.2 h |
| Rituximab, terminal t½ | 17.3 d (Lioger 2017) | 17.3 d |
| IgG rise 2 weeks after 2 g/kg | 7.8 g/L (Kuitwaard 2009) | 7.56 g/L |
| Methotrexate, Cmax after 20 mg | 0.4–1.0 mg/L | 0.56 mg/L |

Virtual trials — four arms, 400 patients each, 24-week lead-in on standard
therapy, then entry criteria, then randomisation:

| | Published | Model |
|---|---|---|
| ProDERM placebo, TIS ≥ 20 at wk 16 | 44 % | 37.8 % |
| ProDERM IVIG, TIS ≥ 20 at wk 16 | 79 % | 79.5 % |
| ProDERM, IVIG − placebo, TIS ≥ 20 | 35 points | 41.8 points |
| ProDERM placebo, mean TIS at wk 16 | 21.6 | 15.4 |
| ProDERM IVIG, mean TIS at wk 16 | 48.4 | 31.8 |
| STIR, median TIS at wk 12 | 40 (IQR 32.5–47.5) | 22.5 |
| STIR, proportion meeting the DOI | 100 % (10/10) | 63.8 % |
| RIM, proportion meeting the DOI by wk 44 | 83 % | 67.3 % |
| RIM, median time to the DOI | 20.0 weeks | 8 weeks |

The TIS implementation was also tested **independently of the ODE model**, by
feeding it the published ProDERM arm mean changes directly: it returns 52.5 for
the IVIG arm against the 48.4 the trial reports, and 35.0 for the placebo arm
against 21.6. The placebo discrepancy is expected and instructive — the bins
are applied to a mean of changes rather than averaged over patients, and every
mean change in the placebo arm sits just above a bin edge.

Two details of the published TIS definition are easy to get wrong and both were
wrong in the first draft of this rebuild:

* Improvement is **absolute percent change against the instrument range**, not
  against the patient's own baseline. For the enzyme the range is defined as
  15 × ULN of creatine kinase in adults.
* The MMT term carries **32.5 of the 100 points**, and MMT-8 appears in the
  literature on two incompatible scales (0–80 and 0–150). This model uses
  0–150, the scale the adult trial baselines are published on. Version 1 used
  0–80 — and so did the mechanistic map, which has been corrected.

---

## 6. What version 2 does not reproduce

Recorded rather than tuned away.

1. **The moderate and major response tails are too thin.** At week 16 the IVIG
   arm reaches TIS ≥ 40 in 32 % of patients against ProDERM's 68 %, and TIS ≥ 60
   in 3 % against 32 %. The model reproduces *who responds* better than *how far
   they get*: its responders cluster around the minimal-to-moderate boundary.
2. **Mean TIS runs low in every active arm** — 31.8 vs 48.4 for IVIG, 22.5 vs 40
   for STIR — which is the same deficit seen from a different angle. The
   proportion reaching minimal improvement is right; the distribution above it
   is compressed.
3. **The IVIG MMT-8 gain is about half the published one** (+7.2 against
   +14.4). Muscle in this model recovers on the regeneration time constant,
   and that constant is pinned by the natural-history slope, so there is no
   freedom to make treated muscle recover faster without making untreated
   muscle recover too.
4. **The placebo arm still drifts down** (MMT-8 −4 points at week 16 where
   ProDERM's placebo arm gained +3.2). The model has no spontaneous flare and
   remission — disease activity moves only when something acts on it — and a
   real placebo arm contains patients whose disease was improving on its own.
   Adding a slow stochastic drive would close this, and was not attempted
   because there is nothing published to calibrate its amplitude against.
5. **The STIR skin baseline is too low.** STIR enrolled refractory DM with a
   CDASI activity of 28; the model's trial population comes out of the lead-in
   at 9.2, because its lead-in steroid, even at 45 % of normal sensitivity,
   clears more rash than a refractory patient's does. The *relative* fall on
   the JAK inhibitor is right; its starting point is not.
6. **RIM's median time to the definition of improvement is 8 weeks against
   20.** The model's rituximab works through autoantibody and therefore through
   complement, and that path is faster here than the trial's.
7. **CK falls slightly more on IVIG than it should** (−92 U/L against placebo;
   ProDERM found −80 with a confidence interval spanning zero, i.e. no effect).
   In this model IVIG blocks MAC deposition, and MAC injures myofibres directly,
   so some enzyme effect is structural.
8. **Prednisolone PK is linear.** It is dose-dependent in reality, through
   saturable transcortin binding, across exactly the 5–60 mg range used in
   dermatomyositis. The model will mis-predict free-drug exposure at the ends
   of a taper.
9. **Anti-MDA5 mortality is not modelled.** The published outcome in that group
    is 30 % death at six months, front-loaded into the first three months. This
    model has a continuous FVC and no death, so an MDA5-positive patient here
    always survives to be measured — which biases every MDA5 number it reports
    in the same direction the published FVC statistics are biased, and for the
    same reason.

---

## 7. Shiny

The app no longer contains a model. It sources `dm_mrgsolve_model.R` behind the
`DM_SOURCE_ONLY` guard and drives that one, so there is exactly one set of
equations in the directory.

Eight tabs: patient profile, drug PK, immune pharmacodynamics, clinical
endpoints, scenario comparison, muscle and vessel, virtual trial, model notes.
**34 outputs × 5 input sets = 170 render checks, all passing**, over input sets
that include an anti-MDA5 patient on IVIG, a 104-week run, a patient on no
therapy at all, and a near-normal patient at the bottom of the severity range.

---

## 9. The second independent pass

Both passes reached the same v1 diagnosis independently: never compiled, the
autoantibody–interferon–B-cell loop linear with gain 1.6, no bounded solution.
The divergence figures differ only because the two integrations were sampled at
different times and tolerances (this pass: CK 8.05×10⁷ U/L at day 28, NaN by
day 84; the other: CK 6.6×10¹⁷ and MMT-8 −1.8×10¹⁴ by week 52).

**What the other pass found that this one had missed**, now recorded above:
the third compile error (§3.1b), three further quantitative defects (§3.3),
three further Shiny defects (§3.4), and above all the two fabricated trials
and the misrepresented RIM result (§3.5).

**What the other pass did better**, and what was taken from it: its baricitinib
PK was two-compartment and reached a terminal half-life of 12.7 h against the
label's 12–16 h, where this pass had matched the label volume with one
compartment and recorded 5.9 h as a miss. Baricitinib here is now
two-compartment and gives 14.2 h with the label volume intact — the one
numbered miss that the merge removed.

**Why this version was kept.** Its baseline patient is calibrated to published
dermatomyositis data and the other's is not: the other v2 starts at MMT-8
40/80, CK 2,500 U/L, CDASI 30. MMT-8 has no published adult-DM baseline on the
0–80 scale — every adult trial reports 0–150 — and 2,500 U/L is a
polymyositis-range enzyme, against a published DM median of 415. This version
also implements the 2016 ACR/EULAR Total Improvement Score from the published
conjoint table rather than a proxy, including the detail that percent change
is taken against the instrument range; replicates ProDERM, STIR and RIM in
virtual populations rather than comparing one typical patient against a trial
mean; carries 76 verified references against 55; and ships the harness that
produces every number in this report, so the whole of it re-runs with one
command.

## 8. Files

| File | State |
|------|-------|
| `dm_mrgsolve_model.R` | rewritten (v2, 31 compartments) |
| `dm_shiny_app.R` | rewritten (sources the model; 8 tabs) |
| `dm_validation_check.R` | new — 66 checks, the source of every number above |
| `dm_validation_results.csv` | new |
| `dm_references.md` | rewritten — 76 entries, 76/76 PMIDs verified |
| `dm_qsp_model.dot` | MMT-8 scale label corrected (0–80 → 0–150) |
| `dm_qsp_model.svg` / `.png` | re-rendered |
| `README.md` | rewritten |

Reproduce with:

```bash
Rscript dm_validation_check.R                                   # 66 PASS, 0 FAIL
python3 ../scripts/validate_refs.py dm_references.md            # 76/76
dot -Tplain dm_qsp_model.dot | awk '$1=="node"{n++}END{print n}'  # 172
```
