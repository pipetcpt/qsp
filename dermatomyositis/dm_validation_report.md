# Dermatomyositis QSP Model — Validation Report

**Date:** 2026-12-17
**Model:** Dermatomyositis (`dermatomyositis/`), library entry 125 of 416
**Validator:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Version validated:** v1.0 (2026-06-18) → rebuilt as **v2.0**
**Verdict:** **FAIL → PASS (v2.0)**

Environment: R 4.x on Ubuntu 24.04, mrgsolve + shiny/shinydashboard/plotly/DT
installed from CRAN, Graphviz 2.43. Every number below was produced by running
the code, not by reading it.

---

## 1. Summary

The v1 deliverables were internally consistent only on paper. The mrgsolve
model **had never been compiled**: it contained three independent, unavoidable
build errors. After those were patched, the model **ran but diverged** — the
untreated natural-history arm, the reference arm for every efficacy claim in
the README, went to infinity. The Shiny app shipped a second, hand-written copy
of the same equations that had drifted from the first and inherited the same
divergence. **50 of the 55 PubMed citations pointed at unrelated papers**, and
two of the trials used to justify the model's calibration do not exist.

| Deliverable | v1 verdict | v2 status |
|---|---|---|
| Mechanistic map (`.dot`/`.svg`/`.png`) | PASS | 280 nodes, 13 clusters; re-rendered |
| mrgsolve ODE model | **FAIL — never compiled, then diverged** | 28 compartments, 7 scenarios, stable over 5 simulated years |
| Shiny app | **FAIL — duplicate divergent ODE; sliders inert** | 162/162 outputs render across 6 patient profiles; boots and serves HTTP 200 |
| References | **FAIL — 5/55 correct** | **55/55 verified against PubMed E-utilities** |

---

## 2. mrgsolve model

### 2.1 Three compile-blocking errors (v1 never ran)

1. **`$CAPTURE` listed 13 compartments.** mrgsolve rejects the model object
   outright: `compartment should not be in $CAPTURE: IFN_SCORE, COMPLEMENT,
   AUTO_AB, B_CELL, MUSCLE_INJ, CK, MMT8, CDASI, FVC, TREG, TH17, CD8_ACT,
   CAPILLARY`. Compartments are returned automatically.
2. **Five `$PARAM` names collided with reserved initial-condition symbols.**
   `MMT8_0`, `CDASI_0`, `FVC_0`, `TREG_0`, `TH17_0` are the names mrgsolve
   generates for the initial value of compartments `MMT8`, `CDASI`, … so the
   generated C++ declared each twice:
   `error: conflicting declaration 'const double& CDASI_0'`. `$MAIN` also
   contained the no-op `CDASI_0 = CDASI_0;`.
3. **`C_IVIG` was used one line before it was declared.** `CL_IVIG_EFF` was
   computed from `C_IVIG` above `double C_IVIG = IVIG_C / IVIG_V1;` — a C++
   compile error. The variable was then never used anyway: the IVIG ODE applied
   the constant `IVIG_CL`, so the "saturable FcRn recycling" the comment
   advertised was absent.

Every README number for this model was therefore transcribed from something
other than this model.

### 2.2 The fatal structural defect: unbounded positive feedback

With the compile errors patched, the model runs — and runs away. The loop
IFN → B cell → autoantibody → IFN was **linear at every step with no
saturation**:

```
IFN  = IFN_PROD0*(1 + 0.8*AUTO_AB)/IFN_KOUT = 1.2 + 0.96*AUTO_AB
B    = 1 + 0.5*IFN
AB   = (AB_KSYN/AB_KDEG)*B = 3.333*B
  =>  IFN = 4.4 + 1.6*IFN   =>   loop gain 1.6 > 1
```

The only fixed point is IFN = −7.33, i.e. there is no physical steady state and
the system diverges exponentially. Measured, untreated arm:

| week | IFN score | CK (U/L) | MMT-8 (0–80) | capillary | FVC |
|---|---|---|---|---|---|
| 0 | 2.16 | 950 | 45.0 | 0.550 | 70.0 |
| 4 | 22.7 | 8.05e7 | −1.79e4 | 1.2e-4 | −2.5e-12 |
| 12 | 182 | 5.92e9 | −1.55e6 | 1.8e-6 | −9.2e-22 |
| 52 | **1.91e6** | **6.64e17** | **−1.78e14** | 3.0e-13 | ~0 |

A CK of 6.6×10¹⁷ U/L, a negative MMT-8 on a 0–80 scale, and a negative FVC.

### 2.3 Further quantitative defects

| # | Defect | v1 behaviour | v2 |
|---|---|---|---|
| 4 | **CK turnover had no normal value.** `dCK = 800*MUSCLE_INJ − 0.010*CK` | steady state 80,000 U/L at full disease activity | turnover form with explicit `CK_BASE`; baseline 2,500 U/L |
| 5 | **Baricitinib central compartment drained by the absorption constant.** `dxdt_JAKI_C = -JAKI_KA*JAKI_C` | `JAKI_CL` never used; peripheral compartment never returned drug; effective t½ **0.58 h** instead of ~12 h | proper oral 2-compartment model with a gut compartment; t½ 12.7 h |
| 6 | **Capillary destruction ~100× too strong.** damage term 0.15·C·AB = 0.36/h | capillary density fell to **0.014** (98.6% loss) within hours | steady state 0.55, i.e. ~45% loss (Emslie-Smith 1990, PMID 2353792) |
| 7 | **Rituximab muscle EC50 of 0.008 mg/L** against a Cmax of 345 mg/L | effect permanently pinned at Emax, including months after the last dose | EC50 5 mg/L |
| 8 | **Drug effects combined additively.** CDASI: 0.55 + 0.60 = 1.15 | the skin target clamped to exactly zero for *any* prednisone + JAK-inhibitor dose pair | multiplicative (Bliss independence) |
| 9 | **Immunosuppressants only accelerated repair**, capped at Emax 0.55 | the largest achievable CK fall was ~35%; steroids could not normalise CK | Imax on myocytotoxic *input*, which is the mechanism |
| 10 | **Instantaneous plasma concentration drove genomic steroid effects** | prednisolone t½ ~3 h means C≈0 for most of the dosing interval, so PD saw spikes rather than daily exposure | biophase/effect compartment (Jusko 1995, PMID 7482553) |
| 11 | **Scenario 2 labelled "1 mg/kg/d → taper" but dosed flat 1 mg/kg/d for 365 days** | no taper anywhere in the file | explicit 7-step taper to ~5 mg/d by month 9 |
| 12 | Header said 22 compartments, listed 11 PK names and then wrote "[11 actually]" next to a list of 13; README said 24 compartments and 5 scenarios; the file defined 7 | documentation disagreed with code in three places | 28 compartments, 7 scenarios, consistent across code and both READMEs |

### 2.4 v2 verification

**Stability.** Untreated, simulated 5 years: max |ΔIFN| per 30-day step
2.45×10⁻⁵; CK constant at 2500.0 U/L; MMT-8 constant at 40.00; all states
finite. The untreated arm is now a stable chronic-active-disease steady state.

**PK against labels/literature:**

| Drug | Metric | Model | Target | |
|---|---|---|---|---|
| Prednisolone (70 mg PO) | Cmax | 1.04 mg/L | 0.8–1.1 | ✅ |
| | t½ | 4.7 h | 2.5–3.5 h | ⚠️ (residual, §5) |
| Baricitinib (4 mg PO) | Cmax | 0.0475 mg/L | ~0.050 | ✅ |
| | AUC₀₋₂₄ | 0.351 mg·h/L | ~0.40 | ✅ |
| | t½ | 12.7 h | ~12 h | ✅ |
| Rituximab (1000 mg IV) | Cmax | 345 mg/L | 250–400 | ✅ |
| | t½ | 21.2 d | 18–22 d | ✅ |
| | peak CD20 occupancy | 99.9% | ~complete | ✅ |
| IVIG (2 g/kg IV) | peak IgG increment | 28.0 g/L | 25–30 | ✅ |
| | t½ | 27 d | 21–28 d | ✅ |

**Clinical plausibility, prednisone 1 mg/kg/d + taper:** CK 2500 → nadir
706 U/L at week 8; MMT-8 40 → peak 68.9 at week 11; CDASI 30 → nadir 13.2;
TIS proxy peaks at 58.6 (week 8) and falls back to 24.3 by week 52 as the taper
reaches maintenance — the steroid-dependent relapse pattern that is the usual
course in DM.

**Rituximab B-cell kinetics:** nadir 0.005 of baseline at week 8, 50%
repopulation at week 47 (~11 months) — within the reported 6–12 month window.
Autoantibody falls only partially because v2 adds an `AB_PC_FRAC` = 0.35
contribution from long-lived CD20-negative plasma cells.

**ILD:** untreated non-MDA5 FVC −2.0 %pred/yr; untreated anti-MDA5 −13.3 %pred
at 24 weeks.

**24-week scenario comparison (v2):**

| # | Scenario | MMT-8 | CDASI | CK | IFN | FVC | TIS |
|---|---|---|---|---|---|---|---|
| 1 | Untreated | 40.0 | 30.0 | 2500 | 4.00 | 69.1 | 0.0 |
| 2 | Prednisone + taper | 63.2 | 18.0 | 1206 | 3.45 | 69.4 | 44.6 |
| 3 | Pred + MTX | 64.2 | 17.6 | 1135 | 3.37 | 70.7 | 46.9 |
| 4 | Pred + MTX + IVIG | 68.9 | 17.1 | 849 | 3.28 | 70.8 | 55.1 |
| 5 | Pred + rituximab | 71.6 | 15.2 | 696 | 2.91 | 69.7 | 60.2 |
| 6 | Pred + baricitinib | 74.1 | 6.1 | 497 | 1.66 | 70.0 | 71.0 |
| 7 | Anti-MDA5 + pred + IVIG | 68.2 | 17.5 | 899 | 3.36 | 61.9 | 53.2 |

---

## 3. Fabricated trial attributions

Two trials that v1 used as calibration anchors **do not exist**:

- **"CLEAR trial (baricitinib)" with "IFN score ↓47% @ 12wk", attributed to
  "Moghadam-Kia 2022, Lancet Rheumatol".** There is no such trial and no such
  paper. It appeared in the model header, the calibration table, the Shiny PK
  table and the Shiny dose-response plot title. The real JAK-inhibitor evidence
  in dermatomyositis is open-label: Kim 2021 *Ann Rheum Dis* (PMID 32843325,
  refractory JDM) and Papadopoulou 2019 *Brain* (PMID 30715143). The randomised
  BARJDM trial was still in the design stage as of Papadopoulou 2024
  (PMID 39073903).
- **"ACTSTAR (MMF/AZA)" with "Saudek 2018, Muscle Nerve".** No such trial or
  paper.

A third attribution was **materially misleading**: the calibration table cited
the RIM trial as "TIS ≥ 40% in 83% RTX arm". RIM (Oddis 2013, PMID 23124935)
**did not meet its primary endpoint** — time to the definition of improvement
did not differ between early and late rituximab. The 83% is the proportion
meeting the DOI at some point over 44 weeks across both arms, which is an
open-label figure, not a controlled effect size.

v2 states all three corrections explicitly in the model header, the directory
README and the Shiny evidence column, and labels scenarios 5 and 6 as
plausibility models rather than fits to controlled trials.

---

## 4. Shiny app

v1 carried a **second, hand-written deSolve copy of the ODE system**. It had
drifted from the mrgsolve model — it dropped the `CD8_ACT` compartment entirely
(24 states vs 26) and gave baricitinib a different elimination path — and it
inherited the divergent feedback loop, so every curve the dashboard drew ran
off to infinity. Three further defects were dashboard-only:

1. **The patient sliders were cosmetic.** Baseline CK, MMT-8, CDASI and FVC set
   initial conditions only; the ODE then pulled each state back to its own
   hardcoded attractor (CK → 80,000 U/L regardless of the 1,200 U/L the user
   entered). Changing a patient's baseline had no lasting effect.
2. **The dose-response tab was not a simulation.** It used a closed form,
   `c_ss = dose*F/(CL/V)`, giving 11.4 mg/L at 4 mg — about **240× the real
   Cmax of 0.047 mg/L** — and titled the plot "CLEAR trial calibrated".
3. **The TIS thresholds were wrong and self-contradictory.** The TIS plot said
   "≥40 minimal / ≥60 major"; the biomarker table said "≥40 minimal / ≥60
   moderate / ≥80 major". IMACS (Aggarwal 2017, PMID 28385805) is **≥20
   minimal, ≥40 moderate, ≥60 major**. The PK summary table also hardcoded
   volumes and clearances that disagreed with the model's own parameters.

**v2** deletes the duplicate ODE system. The app compiles `dm_mrgsolve_model.R`
directly, so there is exactly one set of equations in the repository; PK plots
read volumes from the compiled model rather than hardcoding divisors; and the
sliders map onto model *parameters* so they move the whole trajectory.

**Testing.** All 27 reactive outputs were rendered under 6 input sets spanning
the slider ranges (45–120 kg, MMT-8 10–65, CK 400–20,000 U/L, FVC 40–95%,
12–104 weeks, every MSA type, and the all-drugs-at-maximum corner):
**162/162 outputs rendered, all simulation values finite.** The app also boots
as a server and serves HTTP 200 with all six tabs present.

---

## 5. Known residuals (declared, not fixed)

- **Prednisolone terminal t½ 4.7 h vs 2.5–3.5 h reported.** Shortening it
  further requires a Vd low enough to push Cmax above the observed range. The
  PD is driven by the biophase compartment, which tracks daily exposure, so
  this has little effect on the simulated endpoints.
- **Scenario 6 (baricitinib) is the best arm on every axis** and reaches a
  near-clear CDASI of 6.1. The supporting evidence is open-label only; this arm
  should be read as a plausibility model, as the header states.
- **The TIS output is a 5-domain surrogate**, not the published IMACS
  algorithm, and is labelled as such in the code, the dashboard and this report.
- **MTX clearance 1.8 L/h** is below the usual 5–8 L/h; it was retained from v1
  because the model uses the polyglutamate compartment, not plasma MTX, to
  drive PD.

---

## 6. References

The 2026-06-18 reference file closed with "PubMed links were verified at time
of compilation." They were not: **50 of 55 PMIDs resolved to unrelated
papers**. The failures were not random — most were near-miss digit errors
(29106062 for 29106061; 12610821 for 12610824; 20569763 for 20569766), the
signature of fabricated identifiers. Eleven entries cited titles that do not
exist in PubMed at all and had to be replaced with real papers on the same
topic.

Every reference was re-resolved against the PubMed E-utilities API by title,
first author and year, and the file regenerated from the live PubMed records so
that author list, title, journal, year, volume and pages all match the record.

```
$ python3 scripts/validate_refs.py dermatomyositis/dm_references.md
55/55 references verified; 0 need attention
```

Before: 5/55. After: **55/55**.

---

## 7. Mechanistic map

`dm_qsp_model.dot` renders cleanly (one benign Graphviz warning about
orthogonal edge labels). 280 node labels across 13 subgraph clusters covering
innate immunity/type I IFN, complement, microvasculature, MSAs, adaptive
immunity, skin, muscle, cytokines, ILD, drug PK, drug PD and clinical
endpoints — comfortably past the library standard of ≥100 nodes and ≥8
clusters. No fabricated trial names appear in the map. SVG and PNG (150 dpi)
re-rendered from source on 2026-12-17.
