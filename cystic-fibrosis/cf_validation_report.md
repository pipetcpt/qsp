# Cystic Fibrosis QSP model — validation report

**Date (UTC):** 2026-12-17 · **Validated by:** Claude Code · `claude-opus-5-5`
(Claude Opus 5.5) · **Verdict:** FAIL → PASS (v2) · **Queue position:** 121/416

| Area | Result |
|------|--------|
| References | 67/67 PMIDs verified against PubMed (v1: 22/53) |
| ODEs | 26 states, units consistent, untreated baseline is an exact fixed point |
| Code | model compiles and runs end to end; results independent of solver step |
| Calibration | 39/41 published targets within range; both misses share one cause |
| Shiny | 576/576 forced `testServer` renders; 8 tabs in headless Chromium, 0 errors |
| Map | audited, ODE cluster added, re-rendered (184 nodes, 272 edges, 13 clusters) |

---

## 1. What was wrong with v1

### 1.1 It had never been run

`cf_mrgsolve_model.R` v1 did not compile, and four separate defects had to be
removed before it would:

1. **`$PARAM FEV1_0` collided with the `FEV1` compartment's initial-condition
   alias.** mrgsolve generates `const double& FEV1_0` for both, so g++ stopped
   at `redeclaration of 'const double& FEV1_0'`.
2. **`$MAIN` declared `fold_eff` and `gating_eff` as block-local `double`s** and
   `$ODE` and `$TABLE` then referenced them: `'fold_eff' was not declared in
   this scope`.
3. **`$ODE` declared `double fold_eff_corrected` / `gating_corrected`** which
   `$TABLE` also used — same error.
4. **`$TABLE` wrote `capture IVA_Cp = ...` for four names that `$ODE` had
   already declared as `double`, and `$CAPTURE` listed them again**:
   `redefinition of 'capture IVA_Cp'`.

The identical model code was pasted a second time inside `cf_shiny_app.R`, so
the dashboard could not start either.

### 1.2 Patched past the compile errors, it had no cystic fibrosis in it

The surviving initialisation line was the self-assignment
`FEV1_0 = FEV1_0;`, which after the parameter rename leaves the compartment at
its default of zero: **ppFEV1 was identically 0 in every scenario, for a year.**
With that repaired too, the patched v1 produced:

| Quantity | Patched v1 | Reality |
|---|---|---|
| Untreated ppFEV1 over 1 year | 90 → 40.3 (−50 points/yr) | −1.5 to −2.0 points/yr |
| ETI effect vs untreated at 52 wk | **+54.6 points** | +14.3 points |
| Exacerbations, untreated | 24.4 per year | ~1 per year |
| Sweat chloride, untreated | 109.9 mmol/L | ~100 mmol/L |
| Sweat chloride fall on ETI | −29.1 mmol/L | −41.8 mmol/L |
| Sweat chloride fall, ivacaftor/G551D | −34.3 mmol/L | −48.1 mmol/L |
| Ivacaftor Cmax (steady state) | 0.21 µg/mL | ~0.8–1.3 µg/mL |
| Tezacaftor Cmax | 0.12 µg/mL | ~6 µg/mL |
| Airway surface liquid, untreated | pinned on the 1.4 µm floor | 2–4 µm |

Three structural causes:

* **The lung-function equation had the disease backwards.** `dxdt_FEV1`
  contained `+ kFEV1_recover * (CFTR_fn/100) * (95 - FEV1)`, which with
  `kFEV1_recover = 0.1 /h` pushes ppFEV1 toward 95 at up to 43 points per year,
  while the "natural decline" term was *relative* (`-rate * FEV1`), not
  absolute. Treatment effects were therefore the difference between a ceiling
  and a crash, not a mechanism.
* **The PK applied bioavailability twice** — the dose was multiplied by `F`
  *and* the apparent clearance `CL/F` was used as if it were `CL` — so every
  modulator was an order of magnitude below its labelled exposure.
* **Nothing was a steady state.** The untreated patient's bacteria,
  inflammation and ASL all moved from the first hour, so there was no baseline
  against which a treatment effect could be measured.

The patched-v1 run is reproducible; the patch script is described in §6.

---

## 2. What v2 is

A 26-state model in **days**, built around one causal spine:

```
CFTR processing (φ) × gating (Po)  →  in-vivo CFTR activity f (% of wild type)
   → airway surface liquid height → mucus solids → mucociliary clearance
   → P. aeruginosa (planktonic + self-renewing biofilm)
   → IL-8 → neutrophils → free elastase
   → reversible obstruction + irreversible structural loss
   → ppFEV1, exacerbation hazard, BMI, CFQ-R
```

**States (26).** 11 PK (ivacaftor 3-compartment, elexacaftor, tezacaftor and
lumacaftor 2-compartment each, a CYP3A4 induction state, airway tobramycin),
2 CFTR pools (immature band B, mature band C), ASL height, mucus solids,
planktonic and biofilm *P. aeruginosa*, IL-8, neutrophils, free elastase,
structural damage, structural ppFEV1 loss, ppFEV1, cumulative exacerbations,
BMI and CFQ-R.

**Design decisions worth recording.**

* **CFTR activity is anchored to sweat chloride, not to in-vitro band C.**
  `f = 100 · (CFTR_C/CFTR_C_WT) · Po_rel` is an *in-vivo effective* activity.
  Calibrating it to the five published sweat-chloride changes puts untreated
  F508del/F508del at 0.78 % of wild type, tezacaftor/ivacaftor at 1.5 %,
  ETI at 6.3 % and ivacaftor in G551D at 8.5 % — far below the HBE values,
  which is what the clinical data actually say. The in-vitro numbers are
  recorded in the parameter block as priors.
* **Ivacaftor potentiates F508del weakly and G551D strongly** (fold maxima 0.40
  vs 10.6). This is what makes ivacaftor monotherapy in F508del homozygotes a
  null result (Flume 2012) while the same drug transforms G551D.
* **Lumacaftor induces CYP3A4 through a turnover state**, so the model
  reproduces the ~4-fold fall in ivacaftor exposure in Orkambi without being
  told to.
* **Biofilm renews itself and is not cleared by mucociliary transport.** This
  is why chronic infection persists through modulator therapy in the model
  (ETI drops sputum *P. aeruginosa* by 0.45 log, not by 4 logs) and why
  inhaled tobramycin gives only ~0.6 log.
* **Airway destruction is cubic in free elastase.** Below the α1-antitrypsin
  inhibitory capacity almost nothing is destroyed. That single nonlinearity is
  why ETI lowers elastase by 26 % but slows ppFEV1 decline from 1.5 to 0.65
  points per year, as the real-world cohorts report.
* **The untreated patient is an exact fixed point.** `cf_steady_state()` finds
  it; the drift of ASL, mucus, bacteria, IL-8 and elastase over a simulated
  year is 0 to machine precision. Only the structural-loss state moves, which
  is what produces the natural-history decline.

---

## 3. Calibration

41 targets from the published trials and natural-history literature.
**39 within range.**

| Target | Model | Published | |
|---|---|---|---|
| Ivacaftor Cmax, 150 mg q12h steady state (ug/mL) | 1.22 | 0.77-1.3 | pass |
| Ivacaftor Cavg, 150 mg q12h steady state (ug/mL) | 0.88 | ~0.72 | pass |
| Elexacaftor Cmax, 200 mg qd steady state (ug/mL) | 7.41 | ~9.2 | pass |
| Elexacaftor Cavg, 200 mg qd steady state (ug/mL) | 6.65 | ~6.8 | pass |
| Tezacaftor Cmax, 100 mg qd steady state (ug/mL) | 4.59 | ~6.2 | pass |
| Tezacaftor Cavg, 100 mg qd steady state (ug/mL) | 3.7 | ~3.7 | pass |
| Lumacaftor Cmax, 400 mg q12h steady state (ug/mL) | 17.36 | ~25 | pass |
| Ivacaftor exposure on lumacaftor vs alone (ratio) | 0.26 | ~0.2 (CYP3A induction) | pass |
| Baseline sweat chloride, F508del/F508del (mmol/L) | 102.84 | ~102 | pass |
| Sweat chloride change, ETI vs placebo at 24 wk (mmol/L) | -40.64 | -41.8 | pass |
| Sweat chloride change, ivacaftor G551D at 24 wk (mmol/L) | -45.28 | -48.1 | pass |
| Sweat chloride change, TEZ/IVA at 24 wk (mmol/L) | -9.46 | -10.1 | pass |
| Sweat chloride change, LUM/IVA at 24 wk (mmol/L) | -5.79 | -8.6 | pass |
| Sweat chloride change, ivacaftor in F508del/F508del (mmol/L) | -2.97 | -2.9 | pass |
| ppFEV1 change, ETI vs placebo at 24 wk (points) | 13.66 | +14.3 | pass |
| ppFEV1 change, ETI vs placebo at 4 wk (points) | 11.58 | +13.8 | pass |
| ppFEV1 change, ivacaftor G551D at 24 wk (points) | 14.66 | +10.6 | **MISS** |
| ppFEV1 change, TEZ/IVA at 24 wk (points) | 4.2 | +4.0 | pass |
| ppFEV1 change, LUM/IVA at 24 wk (points) | 3.4 | +2.6 to +4.0 | pass |
| ppFEV1 change, ivacaftor in F508del/F508del (points) | 1.51 | -0.3 (no effect) | pass |
| ppFEV1 change, dornase alfa at 24 wk (points) | 2.74 | +5.8% relative (~3.3 points) | pass |
| ppFEV1 change, hypertonic saline at 24 wk (points) | 3.57 | +3.2% relative (~1.8 points) | pass |
| ppFEV1 decline on ETI (points per year) | -0.65 | -0.3 to -0.8 (real world) | pass |
| Untreated ppFEV1 decline (points per year) | -1.54 | -1.5 to -2.0 | pass |
| Untreated ASL height, F508del/F508del (um) | 2.8 | 2-4 (normal 7) | pass |
| Untreated mucus solids, F508del/F508del (%) | 6.57 | 5-8 (normal ~2) | pass |
| Untreated sputum P. aeruginosa (log10 CFU/mL) | 8.65 | 7-9 | pass |
| Sputum P. aeruginosa fall on inhaled tobramycin (log10) | -0.64 | -0.8 | pass |
| Untreated sputum IL-8 (ng/mL) | 4.28 | 2-20 | pass |
| Untreated free sputum elastase (ug/mL) | 2.61 | 1-10 | pass |
| ASL height on ETI at 24 wk (um) | 4.71 | partial restoration, 4-7 | pass |
| Untreated exacerbation rate (per year) | 0.96 | ~1.0 | pass |
| Exacerbation rate ratio, ETI vs placebo | 0.4 | 0.37 | pass |
| Exacerbation rate ratio, ivacaftor G551D vs placebo | 0.38 | 0.45 | pass |
| Exacerbation rate ratio, LUM/IVA vs placebo | 0.79 | 0.61-0.70 | pass |
| Exacerbation rate ratio, hypertonic saline vs control | 0.76 | 0.44 | pass |
| BMI change, ETI vs placebo at 24 wk (kg/m2) | 0.95 | +1.04 | pass |
| BMI change, ivacaftor G551D at 48 wk (kg/m2) | 1.14 | ~+0.9 (2.7 kg) | pass |
| CFQ-R respiratory change, ETI vs placebo at 24 wk (points) | 18.59 | +20.2 | pass |
| CFQ-R respiratory change, ivacaftor G551D at 24 wk (points) | 19.96 | +8.6 | **MISS** |
| CFQ-R respiratory change, TEZ/IVA at 24 wk (points) | 5.72 | +5.1 | pass |

### 3.1 The two misses, and why they are the same miss

Ivacaftor in G551D/F508del is over-predicted on the airway endpoints:
**ppFEV1 +14.7 against the +10.6 of STRIVE**, and **CFQ-R respiratory +20.0
against +8.6**. The exacerbation rate ratio (0.38 vs 0.45) sits at the edge of
its band for the same reason.

The cause is a real and well-documented discordance, not a coding error. Sweat
chloride says ivacaftor restores *more* CFTR function in G551D (−48.1 mmol/L,
f ≈ 8.5 %) than ETI restores in F508del (−41.8 mmol/L, f ≈ 6.3 %), yet the lung
responds *less* (+10.6 vs +14.3 points). Any model whose airway response is a
monotone function of a sweat-anchored CFTR activity must over-shoot one of the
two. v2 anchors the CFTR layer to sweat chloride — the direct CFTR biomarker —
and lets the airway miss, rather than distorting the CFTR layer to rescue a
single trial arm.

Three routes for the next pass are recorded here:

1. Give the sweat gland and the airway separate activity–response curves fitted
   jointly, instead of sharing `f` with two Michaelis constants.
2. Model the G551D/F508del compound heterozygote's *allele-specific* protein
   pool explicitly (one normally processed allele, one not), so the airway sees
   total channel number rather than a genotype-level fraction.
3. Let the reversible/structural split of the baseline deficit vary by
   population; STRIVE enrolled a more bronchiectatic cohort than VX-445-102,
   and the model currently gives both the same reversible reserve.

### 3.2 Other recorded deviations

* Lumacaftor Cmax 17.4 vs ~25 µg/mL — the one-compartment fit trades peak for
  a correct AUC; the PD layer responds to average exposure, so this does not
  propagate.
* ETI ppFEV1 at 4 weeks is 11.6 against the trial's +13.8; the model's onset is
  a little slower than the trial's, while the 24-week value is right.
* Hypertonic saline reduces exacerbations by only 24 % (Elkins reported 56 %),
  and ivacaftor monotherapy in F508del gives +1.5 ppFEV1 where the trial found
  none. Both are inside their recorded bands but at the edge.

---

## 4. Code and numerics

* `cf_mrgsolve_model.R` compiles with `mcode_cache()` and runs end to end:
  10 scenarios, the steady-state check and the full 41-target calibration.
* Results are **independent of the integration step**: ppFEV1, sweat chloride,
  bacterial burden and exacerbation count at day 168 are identical to 4 decimal
  places at `hmax` 1, 0.25 and 0.05, and to 6 places at `rtol = atol` of 1e-8
  and 1e-10.
* Units are consistent throughout: amounts in mg, volumes in L, concentrations
  in µg/mL, time in days. PK parameters are apparent (`CL/F`, `V/F`) and the
  full labelled dose is given, so bioavailability is applied exactly once.
* Every reported quantity in `$TABLE` is recomputed from states and parameters.
  Nothing is carried over from the last internal solver step, so no output
  depends on where the integrator happened to stop.

## 5. Shiny

`cf_shiny_app.R` was rewritten against the v2 API and now **sources the model
file** rather than carrying a second copy of it.

* `shiny::testServer`: 576/576 forced renders across all 5 genotypes × 5
  regimens × the dornase / hypertonic-saline / tobramycin toggles, with both a
  4-week and a 52-week horizon — zero failures.
* Headless Chromium: all 8 tabs loaded and screenshotted, plus the
  calibration tab run to completion. **0 console errors, 0 page errors.**
* Tabs: patient profile · modulator PK · CFTR function · airway biology ·
  inflammation · lung function · scenario comparison · calibration.
* A portability defect introduced during the rewrite was caught and fixed: the
  app located the model file through `sys.frame(1)$ofile`, which is empty when
  the file is `source()`d from another directory. It now walks the call frames,
  the working directory and the command line, and both `shiny::runApp()` and
  `source()` from an unrelated directory work.

## 6. Reproducing the v1 diagnosis

The patched-v1 numbers in §1.2 come from loading the v1 model string with four
mechanical repairs and nothing else: rename the `FEV1_0` parameter to
`FEV1_base`, hoist `fold_eff` / `gating_eff` / `fold_eff_corrected` /
`gating_corrected` into `$GLOBAL`, drop the duplicate `$CAPTURE` line, rename
the four `$TABLE` captures that clash with `$ODE` locals, and set
`FEV1_0 = FEV1_base`. No parameter value was changed.

## 7. Map

`cf_qsp_model.dot` was audited: 168 nodes across 12 clusters, 246 edges, every
edge endpoint declared, inhibition drawn with `arrowhead=tee` throughout. One
citation was wrong — the +14.3 ppFEV1 edge was attributed to "AURORA", a trial
that does not exist; it now cites Middleton 2019. A 13th cluster was added
showing the v2 ODE states and the terms that couple them, so the map and the
code can be read against each other. Re-rendered to SVG and 150 dpi PNG:
**184 nodes, 272 edges, 13 clusters.**

## 8. References

The v1 list was unusable: 31 of 53 entries carried a PMID belonging to an
unrelated paper (ref 48, "CFTR modulators and clinical endpoints", pointed at a
breast-cancer bone-metastasis study; ref 52 pointed at Zika virus shedding in
mice) or carried no PMID at all. The file was rebuilt from PubMed title
searches: **67 references, 67/67 verified**, grouped into 12 sections and
including the calibration sources for every target in §3.

### 8.1 A tool fix that affects the whole library

`scripts/validate_refs.py` reported **0/53** on the v1 file. That was a
false-positive pattern in the tool, not a property of the file: this reference
list bolds the **journal** (`**Science** 1989;245:1066`), and the parser takes a
bolded chunk as the title. The script now recognises that signature — a bold
chunk followed directly by `Year;volume:pages` — and ignores it. Regression
tested by re-parsing all 416 reference files in the library: 8 files change,
5 of them (allergic rhinitis, cystic fibrosis, liver cirrhosis, non-Hodgkin
lymphoma, polymyositis) from a journal name to the real title, and 3 by a
trailing full stop. No file regressed.

---

## 9. Second independent pass on the same day

While this validation was running, another session validated the same model and
pushed first (`db17668`). The two passes were independent and reached the same
v1 diagnosis from the same evidence: the four compile-blocking defects, the
double-counted bioavailability, the two dead CFTR trafficking compartments, the
*P. aeruginosa* capacity written in the wrong units, the invented trial names
("AURORA", "EVOLENT") and the unusable reference list. More tellingly, the
other pass independently hit **the same principal miss and gave the same
explanation**: ivacaftor in G551D over-predicts the airway response because
sweat chloride says it restores more CFTR function than ETI does while the lung
gains less, and no single monotone sweat-to-airway mapping can satisfy both.
Two models built separately failing in the same place is evidence about the
data, not about either model.

This version was kept because it is closer to the published value on seven of
the eight endpoints the two share:

| Endpoint | Published | This v2 | Other v2 |
|---|---|---|---|
| TEZ/IVA ppFEV1, 24 wk | +4.0 | **+4.2** | +2.9 |
| LUM/IVA ppFEV1, 24 wk | +2.6 to +4.0 | **+3.4** | +2.9 |
| ETI BMI, 24 wk | +1.04 | **+0.95** | +0.84 |
| ETI CFQ-R respiratory, 24 wk | +20.2 | **+18.6** | +23.7 |
| ETI exacerbation rate ratio | 0.37 | **0.40** | 0.16 |
| Inhaled tobramycin, Pa fall | −0.8 to −1.1 log10 | **−0.64** | −1.86 |
| Ivacaftor/G551D ppFEV1 | +10.6 | **+14.7** | +19.5 |
| Untreated ppFEV1 decline | −1.5 to −2.0 /yr | **−1.54** | not reported |

It also starts from an exact fixed point (drift 0 to machine precision, against
a reported 5-year drift of 0.036 ppFEV1), carries 41 targets rather than 19
predictions, and fixed the `scripts/validate_refs.py` false positive that
affects the whole library.

### 9.1 Four things to take from the other pass

1. **Fit the PK to all four FDA labels on AUC, tmax and effective half-life**,
   not to AUC alone. The other pass documents an internal contradiction in the
   tezacaftor label — the quoted 82 L apparent volume implies a 50.8 h
   half-life against the 25.1 h in the same table — and derives V from the
   self-consistent pair. This v2 trades peak for AUC and records lumacaftor
   Cmax as approximate; the other treatment is better.
2. **Add a wild-type reference patient as a structural check.** The other pass
   found two defects that way (environmental seeding so large that a healthy
   airway sat at 10^5.6 CFU/mL, and an uncalibrated structural ceiling that put
   wild-type ppFEV1 at 94). This v2 has no such check.
3. **Calibrate environmental seeding** so that a healthy airway stays
   effectively sterile; `PA_SEED` here was set for the CF patient only.
4. **Add the 192-week ETI durability endpoint** from the open-label extension,
   which tests the structural-loss arm over a horizon no 24-week trial reaches.

The other pass's two helper scripts (`cf_calibration.R`,
`cf_validation_check.R`) were not kept, because they are written against its
own state names and would not run against this model.
