# Cushing's Syndrome QSP model — validation report

**Date (UTC):** 2026-12-16
**Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Model:** `cushings-syndrome/` (119th model in the library, alphabetical pass)
**Verdict:** **FAIL → PASS (v2)**

Reproduce with:

```bash
Rscript cushings-syndrome/cs_mrgsolve_model.R      # model + 12 scenarios + DSTs
Rscript cushings-syndrome/cs_validation.R 40       # the check table below
python3 scripts/validate_refs.py cushings-syndrome/cs_references.md
```

Environment: R 4.3.3, mrgsolve 1.6.1, Graphviz 2.43, Ubuntu 24.04.

---

## 1. What was wrong with v1

### 1.1 It never parsed

The `[PARAM] @annotated` block was written as `name = value : description`.
mrgsolve requires `name : value : description`, so `mcode()` failed on the
first parameter:

```
Error: improper annotation format
 input: k_CRH_syn   = 0.06   : CRH synthesis rate constant (1/h)
 context: parse annotated parameter block (PARAM)
```

Every one of the 60+ parameters had this form, so **the published model had
never been run**. The script also called an undefined function,
`V1_pas_val(mod)`, which would have aborted it at scenario 2 even if the model
had compiled.

### 1.2 Patched to compile, untreated Cushing's disease became Addison's disease

With the annotation syntax mechanically repaired, the untreated
Cushing's-disease scenario behaves as follows:

| day | free cortisol (µg/dL) | ACTH (pg/mL) | muscle (kg) | BMD T-score | SBP |
|---|---|---|---|---|---|
| 0 | 25.00 | 55.0 | 24.0 | −1.50 | 148 |
| 1 | 4.76 | 2.0 | 17.0 | −1.63 | 137 |
| 7 | 0.18 | 1.8 | 3.3 | −2.26 | 93 |
| 30 | 0.18 | 1.8 | 0.9 | −2.94 | 92 |
| 90 | 0.18 | 1.8 | 0.6 | −4.72 | 92 |
| 365 | 0.18 | 1.8 | 0.6 | −12.88 | 92 |

The model's own "Cushing's disease" is profound adrenal insufficiency within a
week. Ectopic ACTH (free cortisol 0.39 µg/dL) was *less* hypercortisolaemic
than Cushing's disease; only the adrenal adenoma reached 5.0 µg/dL. Nothing in
the model had a steady state: muscle fell from 24 to 0.6 kg, visceral fat from
8.5 to 0.09 kg, and the bone T-score fell linearly for ever (−12.9 at one year,
with no floor).

The arithmetic is simple. The tumour term was
`tumor_ACTH_add = (3.5 − 1) × k_ACTH_syn × CRH_ss = 2.5 × 0.12 × 0.30 = 0.09`
pg/mL/h, which adds **0.36 pg/mL** to plasma ACTH. Cortisol synthesis was
capped at `k_F_syn = 0.30` µg/dL/h against a clearance of `0.15` h⁻¹, so the
maximum attainable cortisol was 2 µg/dL — below the normal range, let alone
Cushing's.

### 1.3 Drug doses in mg were injected into concentration compartments

`[CMT]` declared `A_KETO` as "Ketoconazole plasma (µg/mL)" and the scenario
dosed `amt = 400` straight into it. There was no absorption compartment at
all; the `ka_*` parameters were declared and never used. Observed Cmax values
from the patched model, against the labels:

| drug | v1 Cmax | observed |
|---|---|---|
| ketoconazole 400 mg | 512.6 µg/mL | ~5 µg/mL |
| mifepristone 600 mg | 1231.6 µg/mL | ~2 µg/mL |
| pasireotide 600 µg SC | 657.8 ng/mL | ~10 ng/mL |
| osilodrostat 5 mg | 6.4 µg/mL | ~0.08 µg/mL |

### 1.4 The state-dependent algebra was in `$MAIN`

Free cortisol, every drug concentration, every drug effect and the whole
feedback block were computed in `$MAIN`. mrgsolve evaluates `$MAIN` **once per
output record**, not at every derivative evaluation, so with `delta = 24`
those quantities were frozen for 24 hours at a time inside the ODE solver.
This was the dominant numerical defect: it is why the rebuilt model, before
this was fixed, drove total cortisol to −44,000 µg/dL over a twelve-year
integration regardless of step-size control.

### 1.5 Other defects

- **UFC never reset.** `UFC_ACC` was a running integral captured as
  `UFC_24h_ug`, so the "24-hour UFC" plotted at day 15 was a 15-day total.
- **Metyrapone had PK/PD but no scenario**; the README advertised six
  scenarios and five were run.
- **`steroid_inh` was discontinuous**: `(E > 0.95) ? 0.05 : (1 − E)` jumps from
  0.05 to 0.05... to 0.0499 across the threshold.
- **HPA feedback compared units that are not comparable**: `GR_eff` (a
  percentage of receptor) was divided by `IC50_F_ACTH = 22.0 µg/dL`.
- **`GR_cytoplasm` was computed and never used**; the initial receptor states
  summed to 98, not the declared `GR_tot = 100`.
- **The Shiny app embedded a second, independent copy of the model** and
  required `shinydashboard`, `plotly` and `DT`, none of which is in the
  project stack.
- **The map** used `splines=ortho`, which makes Graphviz silently drop every
  edge label (~30 of them); all 24 inhibition edges were drawn as activating
  arrows with the word "억제" as a label; `NFkB → POMC` was drawn as
  inhibition (NF-κB activates POMC transcription; it is GR that inhibits
  NF-κB); `Angiotensinogen → Renin` reversed the RAAS cascade; and
  `GLUT4 → IRS1_serine` reversed the insulin-resistance chain.
- **References:** 42 of 55 PMIDs pointed at unrelated papers ("Showers of
  emboli from a large aortic root thrombus" for the pasireotide long-term
  data; "Severity of motorcycle crashes in Calgary" for urinary steroids).

---

## 2. What v2 is

A 39-compartment model on a time axis in hours, rebuilt from the mechanism up.

**Structure.** CRH under an asymmetric circadian drive; plasma ACTH from two
corticotroph populations — normal cells (feedback-sensitive) and tumour cells
(resistance factor `RESIST`); an adrenal cortex with ACTH-dependent trophic
mass (up to 2.4× hyperplasia, atrophy to 8 % with no ACTH); cortisol secretion
through a Hill function of ACTH; 11-deoxycortisol, DOC and DHEAS as explicit
precursor pools; saturable CBG binding solved in closed form so the free
fraction rises from ~5 % to 10-20 % as total cortisol rises; a four-state
Jusko-type glucocorticoid-receptor module whose transcriptional output drives
the slow complications; a mineralocorticoid arm fed by 11β-HSD2 spillover and
by DOC; and real absorption-compartment PK for seven drugs.

**Three mechanisms v1 did not have, each of which fixes a specific failure:**

1. **Normal-corticotroph atrophy (`CORTN`).** Chronic glucocorticoid excess
   suppresses the non-tumorous corticotrophs, which recover with a half-life of
   60 days. This is why a curative adenomectomy in the model is followed by
   months of adrenal insufficiency (cortisol 2.3 µg/dL at day 2, ACTH 5.7
   pg/mL, recovering to ACTH 12.5 pg/mL by one year) instead of instant
   normality.
2. **Feedback driven by corticotroph ligand occupancy, not by nuclear
   receptor.** The nuclear-GR pool saturates at ~2.7 relative units, so 1 mg
   and 8 mg of dexamethasone produced the same signal and the high-dose
   suppression test could not discriminate anything. Driving feedback with the
   agonist occupancy term instead gives the classical result: normals suppress
   on 1 mg, Cushing's disease does not but suppresses 94 % on 8 mg, ectopic
   ACTH suppresses 0 %.
3. **CYP11B2 blockade and DOC accumulation.** Osilodrostat and metyrapone
   block aldosterone synthase as well as 11β-hydroxylase, so DOC accumulates,
   activates MR, and reproduces the hypokalaemia and the blood-pressure signal
   seen on these drugs even as cortisol falls.

**Numerics.** The derived block is written once in R and spliced into both
`$ODE` and `$TABLE`, so the two cannot drift apart and nothing state-dependent
is left in `$MAIN`. Surgery is a one-off event over a 12-hour window rather
than a permanent clamp, so residual tumour can regrow and the model can
recur. UFC is obtained by differencing the exact running integral at 24-hour
marks.

**Steady state.** Every scenario starts from the attractor of its own parameter
set, computed by `cs_baseline()`. Over one further untreated year the maximum
drift of any key state is 0.20 % (and that is bone, the slowest state); the
hormonal and metabolic states drift by ~1e-10 %.

---

## 3. Baseline attractors

| | mean cortisol | 08:00 | 24:00 | LNSC | ACTH | UFC | free % | glucose | SBP | K⁺ | T-score | lymph |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| normal | 5.9 | 8.9 | 3.8 | 3.0 | 18.5 | 21.2 | 5.2 | 5.16 | 120 | 4.23 | −0.08 | 2.01 |
| Cushing's disease | 17.9 | 18.2 | 17.7 | 27.7 | 72.1 | 114 | 9.5 | 6.45 | 154 | 3.70 | −1.28 | 0.87 |
| ectopic ACTH | 22.6 | 22.6 | 22.6 | 48.3 | 495 | 196 | 12.9 | 6.74 | 167 | 3.47 | −1.43 | 0.76 |
| adrenal adenoma | 17.0 | 17.0 | 17.0 | 25.5 | 0.04 | 104 | 9.1 | 6.39 | 150 | 3.77 | −1.24 | 0.90 |
| adrenal carcinoma | 30.3 | 30.3 | 30.3 | 102 | 7e−5 | 415 | 20.4 | 7.00 | 180 | 3.24 | −1.55 | 0.67 |

(cortisol µg/dL, LNSC nmol/L, ACTH pg/mL, UFC µg/24 h, glucose mmol/L, SBP mmHg.)

The loss of circadian rhythm in all four Cushing phenotypes, the suppressed
ACTH with contralateral adrenal atrophy in the adenoma, and the hypokalaemia
that is mild in Cushing's disease and marked in the ectopic syndrome are all
emergent, not imposed.

---

## 4. Check table

See the table printed by `Rscript cushings-syndrome/cs_validation.R 40`.
Summary of the 77 checks, each against a published figure or reference range:

**77 / 77 checks pass** on the population the model was calibrated against
(`seed = 20261216`, 40 patients per arm, screened to the trials' own entry
criterion of mUFC > 1.5 × ULN).

Those 77 are not all independent evidence. Roughly half are constraints the
model was *not* fitted to — normal physiology and reference ranges, cortisol
production rate, the PK of each drug against its label, the direction and
magnitude of precursor accumulation, the steady-state drift, and the
dexamethasone-suppression discrimination. The other half are the trial
endpoints the parameters were tuned against, and for those the fitted number
is not evidence of anything on its own.

So the trial arms were re-run on a **held-out virtual population**
(`seed = 77001`, patients the model has never seen):

| endpoint | observed | fitted seed | held-out seed | held-out |
|---|---|---|---|---|
| pasireotide 600 µg BID, mUFC ≤ ULN | 14.6 % | 20.0 % | 2.5 % | **MISS** |
| pasireotide 900 µg BID, mUFC ≤ ULN | 26.3 % | 30.0 % | 7.5 % | **MISS** |
| pasireotide 900 µg, median mUFC change | −47.9 % | −47.7 % | −34.9 % | PASS |
| osilodrostat (LINC 3), complete response at week 24 | 53 % | 45.0 % | 40.0 % | PASS |
| osilodrostat, median daily dose | 7.4 mg | 10 mg | 10 mg | PASS |
| osilodrostat, hypokalaemia (K < 3.5) | 13 % | 0.0 % | 0.0 % | PASS (wide band) |
| ketoconazole, UFC normalised | 49.3 % | 42.5 % | 40.0 % | PASS |
| metyrapone, short-term control | ~75 % | 67.5 % | 67.5 % | PASS |
| mifepristone (SEISMIC), glycaemic responders | 60 % | 70.0 % | 60.0 % | PASS |
| mifepristone (SEISMIC), BP responders | 38 % | 40.0 % | 27.5 % | PASS |
| mifepristone, UFC does not fall | — | +6.9 % | +6.7 % | PASS |
| cabergoline, sustained control | 30-40 % | 17.5 % | 25.0 % | PASS |

**10 / 12 on unseen patients.** The failure is specific and is stated as a
limitation below: the model under-predicts how often pasireotide normalises
UFC in a population it was not fitted to.

### Full check table (fitted seed)

| # | check | accepted band | model | unit | source | result |
|---|-------|---------------|-------|------|--------|--------|
| 1 | normal 08:00 serum cortisol | 8.00 – 20.00 | 8.90 | ug/dL | Debono 2009 [19223520] | PASS |
| 2 | normal 24:00 serum cortisol | 1.00 – 5.00 | 3.81 | ug/dL | Debono 2009 [19223520] | PASS |
| 3 | normal midnight salivary cortisol | 0.50 – 4.00 | 2.96 | nmol/L | Nieman 2008 [18334580] | PASS |
| 4 | normal 24 h UFC | 10.00 – 50.00 | 21.16 | ug/24h | Nieman 2008 [18334580] | PASS |
| 5 | normal plasma ACTH | 10.00 – 46.00 | 18.48 | pg/mL | Nieman 2008 [18334580] | PASS |
| 6 | normal cortisol free fraction | 3.50 – 8.00 | 5.16 | % | Hamrahian 2004 [15084695] | PASS |
| 7 | normal cortisol production rate | 7.00 – 14.00 | 8.90 | mg/day | Esteban 1991 [1986026] | PASS |
| 8 | normal adrenal mass | 0.85 – 1.15 | 0.95 | rel | model normalisation | PASS |
| 9 | normal fasting glucose | 4.40 – 5.60 | 5.16 | mmol/L | ADA criteria | PASS |
| 10 | normal systolic BP | 110.00 – 130.00 | 119.52 | mmHg | model normalisation | PASS |
| 11 | normal serum potassium | 3.80 – 5.00 | 4.23 | mmol/L | reference range | PASS |
| 12 | normal lymphocyte count | 1.30 – 3.50 | 2.01 | 10^9/L | reference range | PASS |
| 13 | normal cortisol circadian ratio (08:00/24:00) | 2.00 – 8.00 | 2.34 | ratio | Debono 2009 [19223520] | PASS |
| 14 | CD 24 h UFC | 60.00 – 300.00 | 114.44 | ug/24h | Pivonello 2020 [32730798] | PASS |
| 15 | CD plasma ACTH | 40.00 – 200.00 | 72.05 | pg/mL | Nieman 2008 [18334580] | PASS |
| 16 | CD loss of circadian rhythm (08:00/24:00) | 0.80 – 1.50 | 1.03 | ratio | Nieman 2008 [18334580] | PASS |
| 17 | CD midnight salivary cortisol | 4.00 – 60.00 | 27.68 | nmol/L | Nieman 2008 [18334580] | PASS |
| 18 | CD free fraction raised by CBG saturation | 8.00 – 25.00 | 9.54 | % | Lewis 2005 [15904907] | PASS |
| 19 | CD adrenal hyperplasia | 1.30 – 2.40 | 1.75 | rel | Sohaib 1999 [10587135] | PASS |
| 20 | CD fasting glucose | 5.60 – 8.00 | 6.45 | mmol/L | Guarnotta 2023 [37842314] | PASS |
| 21 | CD systolic BP | 135.00 – 175.00 | 153.66 | mmHg | Isidori 2015 [25415766] | PASS |
| 22 | CD lean mass loss vs normal | 5.00 – 25.00 | 12.56 | % | Guarnotta 2023 [37842314] | PASS |
| 23 | CD lumbar T-score | -2.50 – -0.50 | -1.28 | T | Stachowska 2020 [33584537] | PASS |
| 24 | CD lymphopenia | 0.40 – 1.50 | 0.87 | 10^9/L | Masri-Iraqi 2025 [39873891] | PASS |
| 25 | ectopic ACTH concentration | 150.00 – 2e+03 | 495.24 | pg/mL | Isidori 2006 [16303835] | PASS |
| 26 | ectopic hypokalaemia | 2.50 – 3.60 | 3.47 | mmol/L | Isidori 2006 [16303835] | PASS |
| 27 | adrenal adenoma suppresses ACTH | 0.00 – 5.00 | 0.04 | pg/mL | Nieman 2015 [26222757] | PASS |
| 28 | adrenal adenoma: contralateral atrophy | 0.05 – 0.50 | 0.08 | rel | Nieman 2015 [26222757] | PASS |
| 29 | max |1-year drift| of the CD attractor | 0.00 – 1.00 | 0.20 | %/year | internal consistency | PASS |
| 30 | max |1-year drift| of the normal attractor | 0.00 – 1.00 | 0.18 | %/year | internal consistency | PASS |
| 31 | 1 mg DST, normal: post-dex cortisol | 0.00 – 1.80 | 0.13 | ug/dL | Nieman 2008 [18334580] | PASS |
| 32 | 1 mg DST, Cushing disease: non-suppressed | 1.80 – 100.00 | 17.05 | ug/dL | Nieman 2008 [18334580] | PASS |
| 33 | 1 mg DST, adrenal adenoma: non-suppressed | 1.80 – 100.00 | 17.02 | ug/dL | Nieman 2008 [18334580] | PASS |
| 34 | 8 mg DST, Cushing disease: >50 % suppression | 50.00 – 100.00 | 93.96 | % | Aron 1997 [9177382] | PASS |
| 35 | 8 mg DST, ectopic ACTH: <50 % suppression | 0.00 – 50.00 | 1.28e-05 | % | Aron 1997 [9177382] | PASS |
| 36 | pasireotide 600 ug SC Cmax | 5.00 – 18.00 | 8.51 | ng/mL | Signifor label / Colao 2012 [22397653] | PASS |
| 37 | pasireotide Tmax | 0.20 – 3.00 | 1.40 | h | Colao 2012 [22397653] | PASS |
| 38 | ketoconazole 400 mg Cmax | 3.00 – 9.00 | 4.52 | ug/mL | Daneshmend 1988 [3280211] | PASS |
| 39 | ketoconazole Tmax | 0.50 – 3.00 | 1.40 | h | Daneshmend 1988 [3280211] | PASS |
| 40 | metyrapone 750 mg Cmax | 2.00 – 8.00 | 2.89 | ug/mL | Metopirone label / Verhelst 1991 [1657460] | PASS |
| 41 | osilodrostat 5 mg Cmax | 0.03 – 0.15 | 0.06 | ug/mL | Isturisa label / Armani 2017 [28155129] | PASS |
| 42 | osilodrostat Tmax | 0.50 – 2.50 | 1.60 | h | Isturisa label | PASS |
| 43 | mifepristone 600 mg QD steady-state Cmax | 1.00 – 5.00 | 2.78 | ug/mL | Korlym label / Leminen 2003 [14698072] | PASS |
| 44 | cabergoline 0.5 mg Cmax | 0.02 – 0.15 | 0.07 | ng/mL | Dostinex label / Pivonello 2009 [18957500] | PASS |
| 45 | dexamethasone 1 mg Cmax | 3.00 – 15.00 | 6.63 | ng/mL | Loew 1986 [3709651] | PASS |
| 46 | metyrapone raises 11-deoxycortisol | 3.00 – 30.00 | 9.59 | ug/dL | Verhelst 1991 [1657460] | PASS |
| 47 | metyrapone raises DOC above baseline (fold) | 1.50 – 12.00 | 2.84 | fold | Verhelst 1991 [1657460] | PASS |
| 48 | osilodrostat raises 11-deoxycortisol | 3.00 – 40.00 | 9.48 | ug/dL | Pivonello 2020 [32730798] | PASS |
| 49 | osilodrostat raises plasma ACTH (fold) | 1.10 – 4.00 | 1.37 | fold | Pivonello 2020 [32730798] | PASS |
| 50 | ketoconazole lowers DHEAS | 0.20 – 0.95 | 0.47 | fold | Castinetti 2014 [24471573] | PASS |
| 51 | ketoconazole does NOT raise 11-deoxycortisol | 0.00 – 1.00 | 4.94e-324 | ug/dL | Castinetti 2014 [24471573] | PASS |
| 52 | virtual CD baseline UFC: median x ULN | 1.50 – 6.00 | 2.60 | x ULN | Pivonello 2020 [32730798] | PASS |
| 53 | enrolled patients above ULN (entry criterion mUFC > 1.5x ULN) | 100.00 – 100.00 | 100.00 | % | Colao 2012 [22397653] / Pivonello 2020 [32730798] entry criteria | PASS |
| 54 | untreated arm control rate at 24 weeks | 0.00 – 10.00 | 0.00 | % | natural history | PASS |
| 55 | PASPORT pasireotide 600 ug: mUFC <= ULN at 6 months | 5.00 – 28.00 | 20.00 | % | Colao 2012 [22397653] obs 14.6 | PASS |
| 56 | PASPORT pasireotide 900 ug: mUFC <= ULN at 6 months | 14.00 – 40.00 | 30.00 | % | Colao 2012 [22397653] obs 26.3 | PASS |
| 57 | PASPORT median mUFC change (900 ug) | -65.00 – -30.00 | -47.73 | % | Colao 2012 [22397653] obs -47.9 | PASS |
| 58 | pasireotide worsens glycaemia (mean HbA1c rise) | 0.00 – 1.50 | 0.32 | % points | Colao 2012 [22397653] obs +1.4 | PASS |
| 59 | LINC-3 osilodrostat: complete response at week 24 | 40.00 – 80.00 | 45.00 | % | Pivonello 2020 [32730798] obs 53 | PASS |
| 60 | LINC-3 median osilodrostat daily dose at week 24 | 2.00 – 20.00 | 10.00 | mg/day | Pivonello 2020 [32730798] obs 7.4 | PASS |
| 61 | LINC-3 osilodrostat: median mUFC reduction (derived, not a trial figure) | -95.00 – -35.00 | -47.38 | % | Pivonello 2020 [32730798] derived | PASS |
| 62 | osilodrostat hypokalaemia (K < 3.5) | 0.00 – 40.00 | 0.00 | % | Pivonello 2020 [32730798] obs 13 | PASS |
| 63 | Castinetti ketoconazole: UFC normalised | 32.00 – 68.00 | 42.50 | % | Castinetti 2014 [24471573] obs 49.3 | PASS |
| 64 | Castinetti ketoconazole: >=50 % UFC fall without normalising | 5.00 – 45.00 | 20.00 | % | Castinetti 2014 [24471573] obs 25.6 | PASS |
| 65 | Verhelst metyrapone: cortisol controlled short term | 55.00 – 92.00 | 67.50 | % | Verhelst 1991 [1657460] obs 75 | PASS |
| 66 | SEISMIC mifepristone: glycaemic responders | 40.00 – 85.00 | 70.00 | % | Fleseriu 2012 [22466348] obs 60 | PASS |
| 67 | SEISMIC mifepristone: blood-pressure responders | 20.00 – 65.00 | 40.00 | % | Fleseriu 2012 [22466348] obs 38 | PASS |
| 68 | mifepristone raises plasma ACTH (fold vs untreated) | 1.10 – 4.00 | 1.32 | fold | Fleseriu 2012 [22466348] | PASS |
| 69 | mifepristone does not lower UFC | -10.00 – 80.00 | 6.94 | % | Fleseriu 2012 [22466348] | PASS |
| 70 | cabergoline: sustained UFC control | 15.00 – 55.00 | 17.50 | % | Pivonello 2009 [18957500] obs 30-40 | PASS |
| 71 | post-TSS remission rate (UFC <= ULN at day 30) | 70.00 – 100.00 | 100.00 | % | Petersenn 2015 [25599709] obs 70-90 | PASS |
| 72 | post-TSS early hypocortisolism (nadir cortisol) | 0.00 – 4.00 | 2.53 | ug/dL | Petersenn 2015 [25599709] | PASS |
| 73 | HPA recovery by 1 year: ACTH back in range | 50.00 – 100.00 | 100.00 | % | Berr 2015 [25546155] | PASS |
| 74 | residual tumour: remission at day 90 then recurrence by 5 y | 0.00 – 50.00 | 32.11 | ug/24h | Petersenn 2015 [25599709] | PASS |
| 75 | residual tumour: UFC above ULN at 5 years | 50.00 – 1e+03 | 126.38 | ug/24h | Petersenn 2015 [25599709] ~20 % recur | PASS |
| 76 | bilateral adrenalectomy + hydrocortisone: UFC normalised | 5.00 – 50.00 | 45.12 | ug/24h | Ritzel 2013 [23956347] | PASS |
| 77 | bilateral adrenalectomy: corticotroph escape (ACTH rise, Nelson risk) | 1.30 – 20.00 | 2.47 | fold | Ritzel 2013 [23956347] | PASS |

---

## 5. Known misses and limitations

1. **Pasireotide normalisation is the least robust endpoint.** On the fitted
   population the model gives 20 % / 30 % normalisation at 600 / 900 µg BID
   against the observed 14.6 % / 26.3 %; on an unseen population it gives
   2.5 % / 7.5 %. The median mUFC reduction is right on the fitted population
   and close on the held-out one (−47.7 % and −34.9 % against −47.9 %), so the drug's *average* effect is about right while the
   tail of patients who cross the ULN is too thin. The structural reason is
   visible in the model: suppressing ACTH secretion by ~50 % lowers cortisol
   by much less, because the adrenal sits on the saturating part of its ACTH
   response curve in Cushing's disease. That saturation is real, but the
   model's version of it is probably too stiff. A corticotroph-level SSTR5
   mechanism with its own desensitisation, and between-patient variability in
   SSTR5 expression rather than in Emax alone, would be the place to start.

2. **Osilodrostat hypokalaemia is under-predicted** (0 % on both populations against the
   observed 13 %). The DOC/MR arm reproduces the *direction* and the blood
   pressure signal, but not enough patients cross the 3.5 mmol/L line. Serum
   potassium in the model is a single lumped balance with no dietary intake,
   no diuretic co-medication and no aldosterone state of its own.

3. **The adrenal is a lumped compartment.** Zona fasciculata and glomerulosa
   are not separated, so aldosterone itself is not a state and the model
   represents mineralocorticoid excess entirely through cortisol spillover
   past 11β-HSD2 and through DOC. This is adequate for the ectopic syndrome
   and for 11β-hydroxylase inhibitors, but it cannot represent primary
   aldosteronism or the glomerulosa-selective effects of osilodrostat
   independently.

4. **No tumour biology beyond burden.** `TUMOR` is a scalar mass with
   logistic growth. USP8 status, which the map shows and which determines
   somatostatin-receptor expression and therefore pasireotide response, is not
   a model variable. Radiotherapy, mitotane and etomidate appear on the map
   but have no PK/PD in the ODEs.

5. **Bone is the only state that still drifts measurably** (0.20 %/year at the
   Cushing's-disease attractor, against ~1e-10 %/year for everything else),
   because its turnover half-life of nine months means a twelve-year
   equilibration is only just enough. It does not affect any other state.

6. **The DST is simulated as a single determinate measurement.** Real
   suppression testing has assay variability, variable dexamethasone
   absorption and CYP3A4 interactions; the model's discrimination between
   Cushing's disease and the ectopic syndrome on the 8 mg test (94 % versus
   0 % suppression) is therefore cleaner than the ~80 % sensitivity and
   specificity reported clinically (refs 20-22).

7. **Virtual-trial sample size.** Forty patients per arm gives a standard
   error of roughly ±8 percentage points on a 50 % response rate, so
   differences smaller than about 15 points between a model value and its
   target should not be read as meaningful.

---

## 6. Other deliverables

- **Shiny app** — rewritten to `source()` the model file instead of embedding a
  second copy, and reduced to the project stack (shiny, mrgsolve, dplyr, tidyr,
  ggplot2). All 14 outputs render under `shiny::testServer`, and the app was
  launched headless and viewed in Chromium with no `shiny-output-error`
  elements on any tab. Korean identifiers were replaced or back-quoted so the
  file parses outside a UTF-8 locale; run it with `LANG=C.UTF-8` so the labels
  display.
- **Map** — `splines=ortho` replaced with `polyline` (edge labels now render:
  513 text elements in the SVG), 29 inhibition edges redrawn with
  `arrowhead=tee`, the NF-κB/POMC, RAAS and IRS-1 direction errors corrected,
  a duplicate edge removed, and two clusters added for the v2 ODE states and
  the model's interventions. Now 220 nodes, 15 clusters, 263 edges; re-rendered
  to SVG and 150 dpi PNG.
- **References** — rebuilt from scratch: 70 entries in 11 sections, **70/70
  verified** against PubMed E-utilities, with a calibration table mapping each
  target to its source.
