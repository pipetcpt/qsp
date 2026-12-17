# Cytokine Release Syndrome QSP model — validation report

**Date (UTC):** 2026-12-17 · **Validated by:** Claude Code · `claude-opus-5-5`
(Claude Opus 5.5) · **Verdict:** FAIL → PASS (v2) · **Queue position:** 122/416

| Area | Result |
|------|--------|
| References | 87/87 PMIDs verified against PubMed (v1: 22/55) |
| ODEs | 35 states, units consistent, the no-CAR-T baseline is an exact fixed point |
| Code | model compiles and runs end to end; results independent of solver step |
| Calibration | 88/88 checks pass (36 fitted, 52 held out) |
| Shiny | 72/72 forced `testServer` renders; 9 tabs in headless Chromium, 0 JS errors |
| Map | audited, 6 mechanistic errors fixed, ODE cluster added, re-rendered (121 nodes, 179 edges, 11 clusters) |

---

## 1. What was wrong with v1

### 1.1 It had never been run

`crs_mrgsolve_model.R` v1 did not build. `mcode()` stopped at:

```
invalid class "mrgmod" object: compartment should not be in $CAPTURE:
CRS_SEV, ORGAN_DMG, CART_ACT, TUMOR, VASC_PERM, ENDO_ACT, MAC_ACT, STAT3, GMCSF, IL2
```

Ten of the twenty-eight names in `$CAPTURE` were compartments, which mrgsolve
rejects. The same model string was pasted a second time inside
`crs_shiny_app.R`, so the dashboard could not start either.

### 1.2 Patched past the build error, it contained no cytokine release syndrome

With the ten compartment names removed from `$CAPTURE` the model runs. It then
produces this, for a patient with 60% marrow blasts and no treatment at all:

| Quantity | Patched v1 | Reality |
|---|---|---|
| Peak serum IL-6 | **1.0 pg/mL** — it *fell* from 10 | 10³–10⁴ pg/mL in severe CRS |
| Peak core temperature | **37.5 °C** | ≥ 38 °C is the definition of grade 1 |
| Peak CRP | **2.8 mg/L** — it *fell* from 3 | 150–350 mg/L |
| Peak ferritin | **136 ng/mL** — it *fell* from 150 | thousands to > 10 000 ng/mL |
| Peak CRS severity score (0–4) | **0.12** | grade 3–4 at this burden |
| Peak CAR-T expansion | 0.84 (from 0.1 at t = 0) | 100–1000-fold expansion |
| Survival | 100% in every scenario | ~1% CRS mortality even on ZUMA-1 |

Three structural causes:

* **Nothing was a steady state.** Every cytokine had a constant source term
  (`+ 2.0`, `+ 3.0`, `+ 0.5` …) unrelated to its stated baseline and its
  clearance rate, so each one collapsed within hours to production/clearance.
  IL-6 settled at 3.0/3.0 = 1 pg/mL and stayed there. The declared baselines in
  `$MAIN` (IL6_0 = 10, CRP_0 = 3, FERRITIN_0 = 150) were decoration.
* **The macrophage switch could never be reached.** `EC50_IFNg_MAC` was
  50 pg/mL against an IFN-γ that never left 1.7 pg/mL.
* **The CAR-T cells never expanded.** Expansion was
  `1.8 × IL2/(20 + IL2) × CART_ACT` against losses of
  `0.25 × CART_ACT + 0.12 × CART_ACT²`; with IL-2 pinned near 0.4 pg/mL the net
  growth rate was −0.33/day from the first time step.

### 1.3 Tocilizumab made CRS worse

The severity equation was

```c
dxdt_CRS_SEV = kCRS_onset * CRS_driver * (4.0 - CRS_SEV)/4.0
             - kCRS_resolve * CRS_SEV * (1.0 - Inh_IL6_sig * 0.8);
```

Drug inhibition appears **only in the resolution term**, where it *reduces* the
rate at which CRS resolves. And since the IL-6 compartment itself was untouched
by tocilizumab, blocking IL-6R had no other path to severity at all. Simulated:

| | Peak severity | Severity at day 14 |
|---|---|---|
| No treatment | 0.120 | 0.063 |
| Tocilizumab 8 mg/kg | **0.202** | **0.200** |

Tocilizumab roughly doubled the peak and left the patient worse at two weeks.

### 1.4 Two of five drugs had the wrong half-life by more than an order of magnitude

The parameter comments stated a unit conversion that the code never performed:

| Drug | Comment in v1 | Value used | t½ implied | True t½ |
|---|---|---|---|---|
| Dexamethasone | `CL_DEX = 12.0 // L/h → 288 L/day` | 12 L/**day** | 1.44 day | ~4 h |
| Ruxolitinib | `CL_RUX = 18.0 // L/h → 432 L/day; t½~3h` | 18 L/**day** | 2.77 day | ~3 h |

Dexamethasone was 8.6× too slow and ruxolitinib 22× too slow. Separately, all
three two-compartment models were written in concentration units as
`dC1/dt = −(ke + k12)·C1 + k21·C2`, which drops the V2/V1 factor and does not
conserve mass — a 2.6× error on the dexamethasone return flux.

### 1.5 Thirty-three of fifty-five references pointed at the wrong paper

Every PMID in `crs_references.md` was fetched from PubMed and its title compared
with the cited title. 22 of 55 matched. Examples:

| Cited | PMID given | What that PMID actually is |
|---|---|---|
| Giavridis 2018, macrophages and IL-1 blockade | 29736003 | "Epidemiology is a science of high importance", Nat Commun |
| Norelli 2018, monocyte-derived IL-1 and IL-6 | 29736005 | plasmonic excitation of Au nanoparticles, Nat Chem |
| Hay 2017, kinetics of severe CRS | 28928162 | carboplatin TDM in germ-cell tumours, Clin Cancer Res |
| Gust 2017, endothelial activation and BBB | 28935703 | HDAC3 in mouse oocytes, Development |
| Locke 2020, tumour burden | 33027540 | 3D forensic facial approximation, J Forensic Sci |

Two PMIDs (33914605, 33008607) did not resolve at all. PMID 31774954 and
27076371 each appeared twice under different titles.

---

## 2. What v2 is

`crs_mrgsolve_model.R` was rewritten. 35 ODE states:

| Group | States |
|-------|--------|
| CAR-T / target (5) | `CART_E`, `CART_M`, `CART_X`, `TUMOR`, `BCELL` |
| Cytokines (8) | `IFNG`, `IL2`, `GMCSF`, `IL6`, `IL1B`, `TNFA`, `IL10`, `SIL2R` |
| Myeloid / endothelium (4) | `MAC`, `ENDO`, `VLEAK`, `BBB` |
| Acute phase / physiology (8) | `CRP`, `FERR`, `FIB`, `TEMP`, `MAP`, `HYPOX`, `ORGAN`, `HAZ` |
| Glucocorticoid signal (1) | `GRX` |
| Drug PK, amounts in mg (9) | `TOCI_C`/`TOCI_P`, `SILT_C`, `DEX_C`, `RUX_D`/`RUX_C`/`RUX_P`, `ANA_D`/`ANA_C` |

Four design rules, each aimed at a defect above.

**Every PK compartment holds an amount.** Concentrations are formed in `$TABLE`
as amount/volume, so a two-compartment model cannot silently lose V2/V1.

**Every disease state is written as a deviation from its baseline.** Production
terms are `kel·X_b + gain·(driver − driver_b)`, and activation terms are
`k_on·drive·(1 − X) − k_off·(X − X_b)` where every drive is an excess over
baseline. With `CART_DOSE = 0` the whole system is therefore an exact fixed
point: `check_steady_state()` measures a maximum drift of **0.0** over 60
simulated days in eleven readouts, and the maximum CRS grade is 0.

**The ASTCT grade is read off physiology, not off a score.** Core temperature,
mean arterial pressure and oxygen requirement are themselves ODE states, and
`$TABLE` applies the 2019 consensus definition to them exactly as a clinician
would: grade 1 fever ≥ 38 °C; grade 2 adds fluid-responsive hypotension
(MAP < 70) and/or low-flow oxygen; grade 3 adds one vasopressor (MAP < 62)
and/or high-flow oxygen; grade 4 adds multiple vasopressors (MAP < 55) and/or
positive-pressure ventilation. The leak-to-blood-pressure map is a Hill function
with n = 3, so the patient is compensated until the drive crosses the threshold
and then decompensates — which is what gives a cohort a spread of grades rather
than everyone landing on the same number.

**Drug effects act on production or on signalling, never on a resolution rate.**
This makes it structurally impossible for a drug to prolong CRS through the
severity equation. Checks G9–G12 assert it from the outside: no arm has a higher
peak grade, a larger grade-AUC, more days at grade ≥ 2, or more days at
grade ≥ 3 than supportive care alone.

### 2.1 Three mechanisms v2 captures that v1 inverted or omitted

1. **Serum IL-6 rises after tocilizumab.** IL-6 elimination carries an
   IL-6R-mediated arm (`kR_IL6`) that tocilizumab blocks, so blockade raises the
   measured concentration while lowering the signal. The model gives a 1.58-fold
   higher peak IL-6 on tocilizumab than on supportive care (Nishimoto 2008 Blood
   112:3959). Check I4 confirms the mechanism is the clearance arm and not extra
   production: with `kR_IL6 = 0` the rise disappears (ratio 0.90).
2. **Tocilizumab is not an off-switch.** The endothelium is driven by IL-1β and
   TNF-α as well as IL-6, and IL-6R blockade reaches neither. In the virtual
   cohort 7% of patients still progress to grade ≥ 3 despite tocilizumab at
   grade 2.
3. **Anakinra does not lower serum IL-1β.** Receptor antagonism blocks the
   signal, not the ligand; check I10 asserts the measured IL-1β stays up.

### 2.2 Seven management scenarios

Supportive care only · tocilizumab (grade 2) · tocilizumab + dexamethasone
(grade 3) · ruxolitinib + dexamethasone (refractory) · anakinra +
dexamethasone (IEC-HS) · siltuximab (tocilizumab-refractory) · early
pre-emptive tocilizumab (day 1).

At 85% marrow blasts, supportive care alone reaches grade 4 with 5.2 days at
grade ≥ 3 and a grade-AUC of 20.5; every active arm holds the patient at grade 1
with 0 days at grade ≥ 2 and a grade-AUC between 1.1 and 7.6.

---

## 3. Calibration and testing

`crs_checks.R` — **88 checks, 88 pass**: 36 marked FIT (the check was used to
choose a parameter) and 52 marked HELD OUT (it was not). Results are written to
`crs_check_results.csv`.

### 3.1 Drug pharmacokinetics against the labels (B1–B12)

| Drug | Quantity | Model | Label |
|---|---|---|---|
| Tocilizumab 8 mg/kg IV | Cmax | 159 µg/mL | 150–200 |
| | terminal t½ | 14.3 d | 8–16 d |
| Siltuximab 11 mg/kg IV | Cmax | 148 µg/mL | ~150 |
| | t½ | 20.6 d | 20.6 d |
| Dexamethasone 10 mg IV | Cmax | 142 ng/mL | 100–200 |
| | t½ | 4.0 h | 3–5 h |
| Ruxolitinib 10 mg PO | Cmax | 84 ng/mL | ~100–200 (low) |
| | Tmax | 1.5 h | 1–2 h |
| | t½ | 2.9 h | ~3 h |
| Anakinra 100 mg SC | Cmax | 1.21 µg/mL | 1.5–3 (low) |
| | Tmax | 4.4 h | 3–7 h |
| | apparent t½ | 5.1 h | 4–6 h |

Ruxolitinib and anakinra Cmax sit at the low edge of their reported ranges
(84 ng/mL and 1.21 µg/mL); both half-lives and both Tmax values are right, so
the discrepancy is in apparent volume rather than in the time course.
Tocilizumab clearance is linear here at 0.38 L/day; the real drug has
concentration-dependent (target-mediated) clearance, so the single linear value
is a compromise that holds at the 8 mg/kg CRS dose and would be wrong at low
concentrations. Siltuximab clearance is 0.175 L/day against a labelled
0.23 L/day, chosen so the one-compartment half-life matches the labelled 20.6
days.

### 3.2 Natural history and biomarkers (C, D, E)

Untreated, for a ZUMA-1-median tumour burden: CRS onset day 2.5, peak CAR-T
10.0 cells/µL on day 9.8, peak grade 3. At 60% marrow blasts: onset day 1.8,
peak CAR-T 29.1 cells/µL on day 7.0, peak temperature 39.7 °C, nadir MAP
55 mmHg, duration 10.1 days, peak IL-6 2167 pg/mL, peak IFN-γ 837 pg/mL, peak
CRP 255 mg/L, peak ferritin 6563 ng/mL, fibrinogen nadir 2.22 g/L. Grade is
monotone in tumour burden across 8 / 25 / 60 / 85 (check D5).

### 3.3 Trial-level rates in a virtual population (J1–J12, held out except where noted)

300 virtual patients with lognormal variability on tumour burden, engraftment,
expansion capacity and the myeloid activation threshold; tocilizumab 8 mg/kg as
soon as ASTCT grade 2 is reached, after a 6 h recognise-order-infuse delay —
the way ZUMA-1 was managed.

| Endpoint | Model | ZUMA-1 (Neelapu 2017 NEJM 377:2531) | |
|---|---|---|---|
| Any-grade CRS | 95% | 93% | fitted |
| ASTCT grade ≥ 3 | 7% | 13% | fitted |
| ASTCT grade 4 | 0% | 3% | held out |
| Median onset | day 2.9 | day 2 | held out |
| Median duration | 10.0 d | 8 d | held out |
| Tocilizumab given | 66% | 43% | fitted |
| Any neurologic event | 63% | 64% | fitted |
| Neurologic grade ≥ 3 | 25% | 28% | fitted |
| CRS-attributable death | 0% | 1/101 | held out |

The onset, duration, grade-4 and mortality rows were not used to pick any
parameter and fall inside their bounds on their own. Leaving the same cohort
untreated moves grade ≥ 3 from 7% to 58% and lengthens median CRS by 1.6 days.

### 3.4 Mechanistic sanity (I1–I10, all held out)

Switching off myeloid activation (`k_MAC_on = 0`) abolishes CRS entirely (peak
grade 0) while leaving CAR-T expansion at 100% of control — the
Giavridis/Norelli result that IL-1 and myeloid blockade spares anti-tumour
activity. Tocilizumab's CRP suppression is monotone in dose over 1–12 mg/kg and
8 mg/kg sits on the plateau (0.0% further gain at 12 mg/kg). Earlier
tocilizumab never gives a worse peak grade. Removing IL-10 raises peak myeloid
activation, confirming it acts as the counter-regulatory brake.

---

## 4. Recorded limitations

These are model behaviours that are defensible but worth stating.

* **Fever rebounds after tocilizumab.** Temperature falls 0.57 °C within 24 h of
  the first dose (check F2) and then climbs again, because the IL-1β arm of the
  pyrogen signal is untouched by IL-6R blockade. Tocilizumab-refractory fever is
  real, and the anakinra arm abolishes the rebound (check G6), but the rebound
  here reaches close to the untreated peak and is probably stronger than
  clinical experience.
* **Steroid- and JAK-inhibitor-containing arms lengthen low-grade CRS.** They
  suppress CAR-T expansion, the tumour clears more slowly, and antigen drive
  persists, so time at grade 1 goes up even though peak grade, days at
  grade ≥ 2, days at grade ≥ 3 and grade-AUC all fall. Checks G9–G12 were
  written against those four quantities rather than total duration for this
  reason.
* **Grade 4 CRS is under-predicted** (0% against ZUMA-1's 3%) and
  CRS-attributable death comes out at 0% in the ZUMA-1-like cohort against 1/101
  observed. The deterministic very-high-burden patient does reach grade 4 and an
  11.5% mortality, so the tail exists; the cohort's variability does not push
  enough patients into it.
* **Tocilizumab use is over-predicted** (66% against 43%), because the model
  treats everyone who touches grade 2 whereas trials did not.
* **A low tumour burden gives a long, smouldering grade-1 course** (22 days at
  a burden index of 8) because expansion is slow and peaks late. The grade is
  right; the duration is longer than typical.
* **Tocilizumab clearance is linear**, so the model should not be used to
  extrapolate tocilizumab exposure below the CRS dose.
* **ICANS is a one-state proxy.** Blood-brain-barrier permeability is mapped
  onto an ICE score through two fitted anchors. It reproduces the ZUMA-1
  neurotoxicity rates but carries none of the cerebral-oedema or seizure biology.

---

## 5. Files changed

| File | Change |
|---|---|
| `crs_mrgsolve_model.R` | rewritten (v2): 35 states, 7 scenarios, exact baseline fixed point, virtual population |
| `crs_checks.R` | new: 88-check suite |
| `crs_check_results.csv` | new: latest check output |
| `crs_shiny_app.R` | rewritten: 9 tabs, sources the model file instead of carrying a copy |
| `crs_references.md` | rebuilt: 87 references, 87/87 PMIDs verified (v1: 22/55) |
| `crs_qsp_model.dot` / `.svg` / `.png` | audited and re-rendered: 121 nodes, 179 edges, 11 clusters |
| `README.md` | updated to v2 |
| `crs_validation_report.md` | this file |

### Map corrections

1. ASTCT grade 3 was labelled "> 1 vasopressor" and grade 4 "life-threatening";
   corrected to one vasopressor and multiple vasopressors, and the missing
   `HYPOTENSION → CRS_G4` edge was added.
2. Fibrinogen was shown only as IL-6-induced (rising). Consumption, which
   dominates in CRS, was added as the main arm and the node relabelled to say
   the net direction is a fall.
3. Anakinra was drawn as inhibiting IL-1β itself. Retargeted to the IL-1
   receptor arms (fever, endothelium) with the ligand level explicitly called
   out as unchanged.
4. Ruxolitinib's JAK1 potency was labelled `Km = 3.3 nM`; it is an IC50.
5. The IL-6 rise after tocilizumab had no edge; added.
6. `ICE_SCORE → ICANS_G4` was missing; added. An IL-10 counter-regulatory node
   and its brake on myeloid activation were added.
7. A new cluster 11 maps the picture onto the 35 ODE states of the R model.
8. `splines=ortho` was dropping every edge label (graphviz does not draw labels
   on orthogonal edges); changed to `splines=spline` so the 179 edge labels
   render.

---

## 6. How to reproduce

```bash
cd cytokine-release-syndrome
Rscript crs_mrgsolve_model.R   # steady-state assertion + 7 scenarios + burden gradient
Rscript crs_checks.R           # 88/88
R -e 'shiny::runApp("crs_shiny_app.R")'
dot -Tsvg crs_qsp_model.dot -o crs_qsp_model.svg
dot -Tpng -Gdpi=150 crs_qsp_model.dot -o crs_qsp_model.png
```

Requires R with `mrgsolve` (2.0.1 used here) and `shiny`, plus graphviz.
