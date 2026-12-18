# EGPA QSP model — validation report

**Model**: `egpa/` — Eosinophilic granulomatosis with polyangiitis (Churg-Strauss)
**Date (UTC)**: 2026-12-18
**Validated by**: Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Verdict**: **FAIL → PASS (rebuilt as v2.0)**
**Artifacts**: 31-ODE mrgsolve model · 8 scenarios · 500-patient virtual trial ·
9-tab Shiny app · re-rendered map · 75/75 references verified

---

## 1. Summary

v1.0 was written on 2026-06-19 and, on the evidence, never executed. It does
not compile. Patched into compiling, it produces an untreated patient with
**35,556 blood eosinophils/µL**, a prednisolone dose-response so flat that
**1,000 mg/day of prednisolone still leaves 5,243 eosinophils/µL**, a
rituximab arm in which **anti-MPO rises 67 %**, and **no patient in any arm in
remission at any timepoint**, including the arms given the two drugs licensed
for this disease. Benralizumab depletes eosinophils *less* than mepolizumab,
the reverse of the clinical ordering. 39 of its 60 PMIDs pointed at unrelated
papers.

v2.0 is a complete rebuild: 31 ODE states on a day axis, with an exact
untreated fixed point, five drug PK models traceable to published population
analyses, and a response-adaptive steroid taper that reproduces the MIRRA and
MANDARA relapse rates to within 7 %. 27 of 34 checks and 10 of 10 falsifiers
pass. The seven misses are listed in §6 and are not papered over.

---

## 2. What was wrong with v1.0

### 2.1 It did not compile

```
error: redeclaration of 'const double& IL5_0'
error: redeclaration of 'const double& ANCA_0'
```

mrgsolve generates an alias `<CMT>_0` for every compartment's initial
condition. v1 declared `$PARAM IL5_0` and `$PARAM ANCA_0` alongside
compartments `IL5` and `ANCA`, so the generated C++ declared each name twice.
The model could never have been run as committed.

### 2.2 Patched to compile, it is wrong in every arm

Renaming the two clashing parameters is enough to make it run. What comes out:

| Quantity | v1 output | Reality |
|---|---|---|
| Untreated blood eosinophils, week 52 | **35,556 /µL** | 3,000–10,000 in active EGPA |
| Untreated BVAS, week 0 → 52 | 12.8 → **7.6** (improves) | untreated EGPA progresses |
| Untreated total IgE, week 0 → 52 | 350 → **17 kU/L** | elevated; EGPA is an IgE-high disease |
| Prednisolone 60 mg/day, eos at 6 months | **29,362 /µL** | < 100 within 24–48 h |
| Prednisolone **1,000 mg/day**, eos at 6 months | **5,243 /µL** | — |
| Mepolizumab alone, eos at week 52 | **7,890 /µL** (↑58 % from baseline) | ~ −85 % |
| Benralizumab alone, eos at week 52 | **5,858 /µL** | near-complete depletion |
| Rituximab, anti-MPO 0 → 52 wk | 0.50 → **0.83 IU/mL** (↑67 %) | falls |
| Rituximab C at day 28 | **12 µg/mL** | ~100–200 after 1 g ×2 |
| Remission (model's own flag), all arms, all timepoints | **0** | MIRRA: 32 % on mepolizumab |

The causes, each independently fatal:

- **No steady state.** Every PD production term was written as a free constant
  rather than `kout × baseline`. IL-5 rests at 1.6 nM against a declared
  baseline of 0.10; blood eosinophils rest at 35,556 against a declared 5,000;
  IgE rests at 17 kU/L against a declared 180. There was no untreated state to
  treat.
- **Prednisolone compared across unit systems.** `EC50_pred = 120` is
  commented "ng/mL", but `PRED_EFF` is in µmol/L. At 60 mg/day `PRED_EFF ≈ 15.6`
  against an EC50 of 120, so the effect is ~4 % of Emax. The dose-response is
  flat over a 200-fold dose range. In a disease whose cornerstone therapy is
  corticosteroid, the corticosteroid is inert.
- **Rituximab had no target.** `dxdt_RITU_C = … − kon_ritu·RITU_C` with no CD20
  species: a first-order sink giving a 12.6-hour half-life instead of ~20 days.
  `RITU_CPX` then grows toward 1,667 µg/mL with nothing to bound it. There is
  no B-cell compartment anywhere in the model, so "B-cell depletion" acts only
  through an ANCA production term — which, because prednisolone suppression
  entered the same expression, left ANCA *rising* under rituximab.
- **Mepolizumab double-counted and then clamped.** IL-5 neutralisation was
  subtracted from `dxdt_IL5` with a mass/molar mismatch that made the sink
  ~6× larger than total production, driving IL-5 to a clamped zero; the same
  effect was applied a second time through `frac_mepo_neutral`.
- **Dead and meaningless code.** `dxdt_CYCLO_M` multiplies by
  `(Vm_cyclo/Vm_cyclo)`, i.e. by 1. Tissue eosinophil influx is scaled by
  `Vc_mepo/1000` — mepolizumab's volume of distribution used as a units
  fudge factor in an untreated patient.
- **Benralizumab ranked below mepolizumab** on eosinophil depletion, because
  benralizumab acted only through a receptor-occupancy term on production
  while mepolizumab additionally zeroed IL-5.

### 2.3 Shiny app

A second, drifted copy of the same broken ODE system was pasted inline.

### 2.4 Map

The committed `.dot` **does not render**: `dot` exits with
`Error: trouble in init_rank` because of its cluster-crossing edges. The
committed SVG and PNG therefore predate the current DOT source and were never
regenerated. Separately, inhibition was indicated only by edge colour — red
arrows with ordinary arrowheads — so suppression and stimulation are
indistinguishable in print or to a colour-blind reader.

### 2.5 References

21 of 60 PMIDs were correct. 39 were wrong. Most were off by a few digits and
landed on real but unrelated papers — *Pseudomonas* in cystic fibrosis, rat
hooded-locus linkage mapping, schizophrenia and body mass index, "the
distribution of ganglioside-like moieties in peripheral nerves", CdS/ZnS
quantum dots. Five had no retrievable paper matching the citation at all. One
entry, in an EGPA reference file, was a meta-analysis of **hyperuricemia and
incident hypertension**.

---

## 3. What v2.0 is

31 ODE states, time in **days**, drug amounts in **mg**, concentrations in
mg/L (= µg/mL).

| Block | States |
|---|---|
| Mepolizumab PK (SC, 2-cmt) | `MEPO_SC`, `MEPO_C`, `MEPO_P` |
| Benralizumab PK (SC, 2-cmt) | `BENRA_SC`, `BENRA_C`, `BENRA_P` |
| Prednisolone PK + effect site | `PRED_GUT`, `PRED_C`, `PRED_E` |
| Cyclophosphamide + 4-OH-CP | `CYC_C`, `CYC_M` |
| Rituximab PK (IV, 2-cmt) | `RTX_C`, `RTX_P` |
| Th2/ILC2 axis | `TH2` |
| IL-5 (total, with antibody sink) | `IL5` |
| Eosinophil lineage | `BM`, `EOS_B`, `EOS_T` |
| Humoral axis | `BCELL`, `PLASMA`, `ANCA`, `IGE` |
| Disease activity | `VASC`, `AIRWAY` |
| Organ dysfunction | `CARD`, `NERV`, `RENAL` |
| Irreversible damage / integrals | `VDI`, `CUMPRED`, `CUMHAZ`, `FEV1LOSS` |

Three structural decisions carry the model.

**(a) An IL-5-independent floor on eosinophilopoiesis** (`F_IL5IND = 0.12`),
standing for GM-CSF and IL-3. This is why mepolizumab plateaus at ~85 %
eosinophil depletion while benralizumab — which kills the IL-5Rα-bearing cell
by ADCC rather than withdrawing its growth factor — exceeds 95 %. Without the
floor, anti-IL-5 therapy abolishes eosinophils and the model predicts a cure.

**(b) Vasculitis driven by three separable arms** — tissue eosinophil burden
(Hill, n = 2, weight 0.65), ANCA-mediated neutrophil activation in anti-MPO
positive patients only (0.25), and a residual Th2/lymphocytic arm (0.10).
Anti-IL-5 drugs act on the first only. A model in which eosinophils are the
sole driver predicts near-universal remission on mepolizumab; MIRRA reports
32 %. The ANCA arm also makes the ANCA-positive phenotype emerge with higher
BVAS (16.0 vs 12.2) and renal involvement, without that being hard-coded.

**(c) Quasi-steady-state IL-5 neutralisation** instead of an explicit TMDD
pair. Mepolizumab:IL-5 K<sub>D</sub> is ~4 pM against ~170 nM circulating
antibody — a 4–5 log molar excess with sub-minute kinetics. The QSS form is
both more accurate and non-stiff. Because the bound complex clears at the
antibody's rate rather than IL-5's, **total** IL-5 rises while **free** IL-5
collapses, which is what is observed.

Every immunological state is written `kin = kout × baseline`, so the untreated
active-disease state is an exact algebraic fixed point. Measured drift over a
simulated year: **2.4 × 10⁻⁷** (ANCA-negative and ANCA-positive alike). Only
the damage integrals move, which is what untreated EGPA does — the untreated
ANCA-positive patient accrues CARD 3.15, NERV 4.80, RENAL 2.66 and VDI 3.98
over one year, ending at LVEF 48 % and eGFR 76.

---

## 4. The virtual trial

Reproducing MIRRA needs two things that a naive population run does not have.

**The eligibility criterion is simulated, not assumed.** MIRRA enrolled
relapsing or refractory EGPA — patients who could not be held in remission on
low-dose corticosteroid. A 6,000-patient candidate pool is screened by running
each patient for 24 weeks on 3 mg/day and enrolling only those still active
(28 % qualify). This, rather than parameter tuning, is what makes the placebo
remission rate near zero. Eligibility alone enriches for ANCA positivity, so
the enrolled cohort is stratified back to MIRRA's 31 %.

**The steroid taper is response-adaptive.** MIRRA and MANDARA investigators
stepped the oral corticosteroid down while the patient stayed quiescent and
back up at a flare. The trial is simulated in thirteen 28-day blocks; at the
end of each block every patient's BVAS is read and the dose moves on a 14-rung
ladder: down one rung if quiescent, up two at a flare, then **held for two
blocks** before tapering resumes. Without that stabilisation period the taper
drives every arm back to its failure boundary each cycle, and "BVAS 0 on
≤ 4 mg" stops measuring drug effect and starts measuring where in the
oscillation weeks 36 and 48 happen to fall — which at one point made the
better-tapering arm look worse than placebo.

Carrying each patient's 31 states across blocks exposed a trap worth recording:
**mrgsolve honours per-ID initial conditions (`CMT_0` columns) supplied through
`idata_set`, but silently ignores them in a `data_set`.** The first
implementation used a data set, so every block restarted from the untreated
baseline with empty drug compartments. Nothing errored; the arms simply came
out meaningless (benralizumab finished with *more* eosinophils than placebo).
The trial now doses prednisolone through a continuous-rate parameter so that
per-subject dosing travels in the same `idata` as the state.

### Results, 500 patients per arm

| | Placebo | Mepolizumab | Benralizumab | MIRRA / MANDARA |
|---|---|---|---|---|
| Remission at wk 36 **and** 48 | 0 % | 20.6 % | 22.6 % | 3 % / 32 % |
| Accrued remission ≥ 24 wk | 11.2 % | 54.6 % | 63.0 % | 3 % / 28 % |
| Zero remission weeks | 35.4 % | 18.2 % | 17.6 % | 81 % / 47 % |
| Prednisolone 0 mg, wk 48–52 | 0 % | 0 % | 2.4 % | 3 % / 18 % |
| Mean prednisolone, wk 48–52 | 6.49 mg/d | 4.20 mg/d | 4.10 mg/d | — |
| **Annualised relapse rate** | **2.11** | **1.12** | 0.83 | **2.27 / 1.14** |
| Median blood eos, wk 52 | 340 /µL | 78 /µL | 50 /µL | — |

Relapse hazard depends on both clinical activity and the blood eosinophil
count. That second term is not decoration: under a response-adaptive taper
both arms are titrated toward BVAS 0, so the arms differ in steroid dose and
eosinophil count rather than in activity. With activity alone the two arms'
relapse rates collapsed together (1.13 vs 1.09); with the eosinophil term they
separate to 2.11 vs 1.12 against a published 2.27 vs 1.14.

---

## 5. Checks

**27 / 34 pass. 10 / 10 falsifiers pass.**

All pharmacokinetics pass: mepolizumab C<sub>max</sub> 36.1 / C<sub>trough</sub>
15.0 µg/mL; benralizumab C<sub>max</sub> 2.61, C<sub>avg</sub> 1.09; prednisolone
40 mg C<sub>max</sub> 0.79 mg/L with t½ 3.4 h; rituximab 1 g C<sub>max</sub>
375 µg/mL; cyclophosphamide 15 mg/kg C<sub>max</sub> 35 mg/L.

All biomarker checks pass: mepolizumab −85 % blood eosinophils, benralizumab
−95.7 %, prednisolone 60 mg to 135 /µL by day 7, rituximab CD19 to 0.8 /µL by
day 14 with 83 % recovery twelve months after a single course, anti-MPO −89 %
at six months.

Falsifiers — behaviour the model must *not* show — all hold: no state goes
negative or diverges; the untreated arm never enters remission and accrues
more damage than any treated arm; mepolizumab cannot zero the eosinophil count;
benralizumab depletes more than mepolizumab; rituximab does nothing in
ANCA-negative patients; BVAS falls monotonically with steroid dose across
2–60 mg; steroid withdrawal on mepolizumab raises activity; the ANCA-positive
phenotype carries higher BVAS than the ANCA-negative one.

---

## 6. Recorded misses

These are genuine and were not tuned away.

1. **Sustained remission is under-predicted and total quiescent time is
   over-predicted.** Remission at both weeks 36 and 48 is 20.6 % against a
   published 32 %, while accrued remission ≥ 24 weeks is 54.6 % against 28 %
   and "zero remission weeks" is 18.2 % against 47 %. The model's patients
   spend too much of the year quiescent at ≤ 4 mg but are less likely to be
   quiescent at both specific assessment weeks. The most likely cause is that
   BVAS here is a smooth function of two continuous activity states, whereas
   the trial counted discrete relapse events — including asthma and ENT
   relapses — that reset remission outright.
2. **Steroid withdrawal to 0 mg essentially never happens** (0 % on
   mepolizumab against 18 %; 2.4 % on benralizumab against 41 %). The
   prednisolone dose-response is too steep below ~4 mg: patients are either
   controlled at 4 mg or flare on withdrawal, with too little of the
   intermediate behaviour real cohorts show.
3. **Placebo accrued remission is too high** (11.2 % against 3 %), the same
   accounting issue as (1).
4. **Rituximab is too effective in the ANCA-positive subgroup** — 90 %
   remission at six months against REOVAS's ~60 %. The model gives the ANCA
   arm a clean 0.25 weight that rituximab removes almost entirely; in reality
   ANCA-positive EGPA retains eosinophilic and Th2 activity that rituximab
   does not touch.
5. **Total IL-5 rises 329-fold on mepolizumab.** This follows necessarily from
   the ratio of free to complexed IL-5 clearance and is directionally correct
   and qualitatively observed, but the magnitude is a model prediction, not a
   fitted or validated quantity.
6. Benralizumab's steroid-sparing advantage over mepolizumab is reproduced in
   direction (+2.4 pp for 0 mg) but is much smaller than MANDARA's +15 pp.
7. The virtual trial calibrates to MIRRA. MANDARA reports far higher absolute
   remission in **both** its arms (56–59 %) in a differently selected
   population; only the *difference* between the two drugs is checked against
   MANDARA, not the absolute rates.

One population parameter is fitted: `SCREEN_MG = 3`, the prednisolone dose
below which an enrolled patient cannot be held in remission. Everything else
is taken from the literature or fixed by the steady-state construction.

---

## 7. Other artifacts

**Map** — re-rendered to SVG and 150 dpi PNG. `newrank=true` added to the
graph attributes, which is what makes `dot` complete without
`Error: trouble in init_rank`. All 25 inhibitory edges now carry
`arrowhead=tee` so suppression is distinguishable from stimulation without
relying on colour. PK edge labels converted from hours to the v2 day-axis
values. The mepolizumab TMDD node relabelled as quasi-steady state, the
prednisolone → IL-5 edge removed (prednisolone acts on Th2), the benralizumab
edges relabelled as ADCC. Three nodes added for the IL-5-independent
eosinopoietic floor (GM-CSF, IL-3, `EosFloor`) with edges showing that
mepolizumab cannot reach it and benralizumab bypasses it. 168 nodes,
10 clusters.

**Shiny** — rewritten, 9 tabs. It no longer carries its own copy of the
equations: the `code` string is lifted out of `egpa_mrgsolve_model.R` at
start-up, so the two cannot drift. 43/43 outputs render under
`shiny::testServer`, and all 9 tabs were loaded in headless Chromium with zero
`shiny-output-error` elements, including a live virtual-trial run. One bug
found this way: `mrgsolve` exports its own `req()`, which masks `shiny::req()`
whenever mrgsolve is attached after shiny; every `req()` is now qualified.

**References** — **75/75 PMIDs verified** against PubMed E-utilities. 27
off-by-a-few-digits PMIDs corrected automatically against an exact title
match; 14 fabricated, unmatchable or off-topic entries replaced by hand; 15
new sources added for the v2 calibration (MIRRA, MANDARA, REOVAS, the MANDARA
steroid-withdrawal analyses, Comarmond's 383-patient cohort, the Five-Factor
Score, and population PK for all five drugs).

---

## 8. Reproducing

```bash
cd egpa
Rscript egpa_mrgsolve_model.R          # steady state, PK, PD, scenarios,
                                       # virtual trial, checks, falsifiers
Rscript -e 'shiny::runApp("egpa_shiny_app.R")'
dot -Tsvg egpa_qsp_model.dot -o egpa_qsp_model.svg
dot -Tpng -Gdpi=150 egpa_qsp_model.dot -o egpa_qsp_model.png
python3 ../scripts/validate_refs.py egpa_references.md
```

Requires R with `mrgsolve`, `dplyr`, `tidyr`, `ggplot2`, `shiny`, and a C++
toolchain for `mcode_cache`.
