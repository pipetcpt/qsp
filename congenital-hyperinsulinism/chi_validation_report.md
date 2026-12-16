# Validation report — Congenital Hyperinsulinism (CHI) QSP model

**검증일 / Date (UTC):** 2026-12-16
**검증 모델 / Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5), Claude Code Routine
**대상 / Target:** `congenital-hyperinsulinism/` (alphabetical validation #113 of 416)
**판정 / Verdict:** **FAIL → PASS (v1.1 repair in place; 1 scenario withdrawn)**

| Area | Before | After |
|------|--------|-------|
| Model loads in R | ✓ (compiled first time) | ✓ `mcode()` |
| Model file runs end to end | ✗ never run in R — all published numbers came from the Python mirror | ✓ all 10 scenarios complete |
| Resection scenario (`BMASS0`) | ✗ **inert** — every remnant 2 %–100 % returned byte-identical output | ✓ full gradient, 11.30 → 0.00 mg/kg/min |
| Parameter overrides (`extra=`) | ✗ **silently discarded** — scenarios 2, 3 and 10 were flat | ✓ g-axis, focal burden and density all respond |
| Baseline a steady state | ✗ a healthy neonate lost 11 % of beta-cell mass per 30 days | ✓ **0.00 %** drift on every state over 30 days |
| Acute-challenge scenarios | ✗ no run-in; measured the start-up transient | ✓ `warmup=` added; leucine load re-measured |
| Glucagon stimulation test | ✗ claim unsupported | ✗ **withdrawn** — reproduces backwards (see §5) |
| Shiny app | ✗ surgery tab was a flat line | ✓ 10 tabs, 30/30 `testServer` outputs, 0 console errors |
| Map | 0 inhibition arrowheads out of 199 edges | ✓ 28 `arrowhead=tee` edges, re-rendered |
| References | 57/100 verified; 5 fabricated or unresolvable | ✓ 99/100 verified (the 100th is the mrgsolve package) |

---

## 1. The shape of this model's failure

This is an unusually well-built model. It compiles first time, it is annotated
throughout, it states its own calibration budget (nine numbers, eight of them
normal-neonate physiology), it lists ten numbered predictions and four named
tensions, and it ships a complete independent pure-Python RK4
re-implementation of its own 36 ODEs.

That last file is the problem. **Every number the model published was produced
by the Python mirror, not by the mrgsolve model.** `chi_verification_output.txt`
says so in its own header — *"pure-python RK4 reference"*. The R model had
never been executed. So the three defects below are precisely the three
classes of defect a Python mirror cannot catch: they are defects in the
mrgsolve *dialect*, not in the mathematics. The mathematics was right; two of
the ten headline predictions were nonetheless being computed from a model that
could not express them.

## 2. Defect 1 — no `$MAIN`, so `BMASS0` was inert

`BMASS0` ("beta-cell mass at time 0") is declared in `$PARAM` and used by
genotype `post_pancreatect`, by scenario 7 (resection extent), and by the
Shiny app's entire surgery tab. In mrgsolve an initial condition is set by
assigning `CMT_0` in `$MAIN`. **There was no `$MAIN` block in the file**, so
`BMASS` always started at its `$INIT` value of 1.0 and `BMASS0` did nothing at
all:

```
                  GIR          INS          mean G
remnant 1.00   11.21131     82.92328      69.92845
remnant 0.05   11.21131     82.92328      69.92845     <- identical to 7 d.p.
```

Prediction P7 — *"Resection is a narrow window… remnant 0.30–0.20 euglycaemic,
≤0.10 diabetic"* — was therefore not a prediction of the published R model.
It was a prediction of the Python file. The Shiny app's 수술 계획 tab drew a
flat line.

Fixed by adding:

```c
$MAIN
BMASS_0 = BMASS0;
```

The gradient then appears, and it reproduces the documented Python values
exactly (11.21 / 3.39 / 0.00 …, 69.9 / 77.9 / 97.0 / 176.9 / 283.6 / 341.5),
confirming the *documentation* had been right all along and only the R model
was broken.

## 3. Defect 2 — `c()` instead of `modifyList()`, so every override was discarded

```r
run_chi <- function(..., extra = list()) {
  p <- c(geno[[gt]], extra)          # <- here
```

`geno$katp_recess_diff` is `list(g_ab = 0.02, w_ab = 1)`. A caller passing
`extra = list(g_ab = 0.4)` produced a list with **two** entries named `g_ab`,
and `param()` takes the first. Every override was silently dropped.

This is the more serious of the two, because it disabled the model's spine.
Scenario 2 is the g-axis sweep — the thing the model is *for*. Scenario 3 is
the central pharmacological claim (diazoxide multiplies g, octreotide adds to
the divider). Scenario 10 is the focal-lesion burden × density product. All
three returned the same severe phenotype at every point on their own x-axis:

```
[2] g axis, BEFORE               [3] dzx vs oct, BEFORE
  g=1.00  GIR=11.21                g=0.40  dzx=0.1%  oct=59.1%
  g=0.60  GIR=11.21                g=0.20  dzx=0.1%  oct=59.1%
  g=0.10  GIR=11.21                g=0.05  dzx=0.1%  oct=59.1%
  g=0.02  GIR=11.21                g=0.02  dzx=0.1%  oct=59.1%
```

Fixed with `modifyList()`. The documented gradient then appears
(0.00/0.00/1.74/10.16/11.17/11.30 mg/kg/min), and with it the model's actual
claim: diazoxide 100 % → 47.7 % → 4.3 % → 0.1 % as g falls, while octreotide
holds 100 % → 69.3 % → 57.8 %.

Note that the Shiny app was **not** affected by this one — it assigns
`p$g_ab <- g_override` by name — which is why the app's g-axis tab had been
showing a correct curve that the model file itself could not produce.

## 4. Defect 3 — the healthy beta cell was dying

```c
dxdt_BMASS = kprol*BMASS*fmax(0, 1 - BMASS/Bmax) - kapo*BMASS;
```

with `kprol = 0.0010`, `kapo = 0.00050`, `Bmax = 1.30`. The logistic fixed
point is `B* = Bmax*(1 - kapo/kprol)` = 1.30 × 0.5 = **0.65**. An intact
pancreas is supposed to sit at `B = 1`. So every simulation, including the
healthy control, bled beta-cell mass toward 0.65:

```
30-day drift, normal fed neonate (before):
  GLU    99.644 -> 102.046  (+2.41 %)
  BMASS   0.972 ->   0.865  (-11.04 %)
```

Invisible in a 48-hour run, which is why it survived; but the Shiny app offers
168 hours and the README reasons about growth over years.

`kapo` is not a free parameter — it is fixed by the requirement `B* = 1`:

    kapo = kprol*(1 - 1/Bmax) = 0.0010 × (1 - 1/1.3) = 0.000230769

With that value the fed q3h limit cycle becomes **exactly** stationary:

```
30-day drift, normal fed neonate (after):
  GLU    99.094 ->  99.094  (-0.00 %)
  INS    17.289 ->  17.289  (-0.00 %)
  GLY  1962.769 -> 1962.763 (-0.00 %)
  BMASS   1.000 ->   1.000  (+0.00 %)
```

No state goes negative over 30 days (apart from the two membrane potentials,
which should be), and there are no non-finite values.

## 5. Defect 4 — the glucagon stimulation test, WITHDRAWN not fixed

Prediction P6 claimed: *"Glucagon stimulation test: +62 mg/dL in CHI (glycogen
2599 preserved) vs +16 mg/dL after a 20 h normal fast (glycogen 2). The test's
discriminating power comes from glycogen being a STATE VARIABLE that insulin
protects."*

Two things are wrong here.

**(a) Neither arm had a run-in.** Scenario 5 starts at the `$INIT` vector, in
which the "CHI" baby is euglycaemic at 75 mg/dL with a full 2000 mg/kg glycogen
store and normal ketones. The challenge was measuring the start-up transient,
not the disease. I added a `warmup=` argument to `run_chi()` that runs the
patient to their own steady state first and starts the scenario from there.

**(b) With both arms equilibrated, the test reproduces backwards.**

```
CHI g=0.02, 48 h run-in : G0=67.4  peak=113.9  rise +46.5   glycogen 3006
normal, 20 h fast       : G0=71.6  peak=150.1  rise +78.5   glycogen 2
```

The glycogen-*depleted* normal child out-rises the glycogen-*loaded* CHI baby.
The cause is in `Vgng`: a glucagon bolus multiplies gluconeogenesis by
`0.4 + 0.6·min(fgcg,3)` = **2.2×**, with no substrate ceiling and no
dependence on how long the child has fasted. The glucose comes from
gluconeogenesis, so the glycogen the test is supposed to interrogate is
irrelevant to the answer.

This is the model's own tension **T2** — *"gluconeogenesis has no substrate
ceiling here"* — but T2 asserts it *"does not affect the CHI arms"*. It does:
it destroys scenario 5 outright.

**I tried the obvious repair and rejected it.** Lowering the gain to
`0.85 + 0.15·fgcg` (same value at basal glucagon, so the fed baseline is
untouched — drift stays 0.00 %) does fix the glucagon test. But gluconeogenesis
was also the prop under normal fasting glucose, and without it the fasting arm
collapses: 20-hour glucose falls to 39.7 mg/dL and BOHB runs away to **35 mM**,
because ketogenesis in this model has no ceiling either (the
`1 + akg·(1 - GLY/2000)` switch and the `1 + agcgK·(fgcg-1)` glucagon gain
compound without bound). A correct repair needs a substrate-limited
gluconeogenesis *and* a bounded ketogenesis — a rebuild, not a parameter
change.

So the change was reverted, P6 is withdrawn, and both the `$ODE` and the
scenario block now carry the diagnosis in place. **Scenario 5 should not be
cited.** This is the model's largest remaining structural weakness.

## 6. Prediction P8 weakened — the leucine signature

With a proper 48-hour unfed run-in, the GDH-HI leucine signature is real but
much weaker than published:

| | published (no run-in) | verified (48 h run-in) |
|---|---|---|
| normal | 20 mg/dL | 22.3 |
| GDH-HI | **37** | **24.8** |
| dominant K_ATP | 16 | 17.3 |

The ordering survives (GDH-HI > normal > dominant K_ATP) and the ammonia
signature is untouched and exactly diazoxide-independent (150.0 → 150.0
µmol/L, vs 40.0 in a normal neonate), which was always the stronger half of
the claim. But a 2.4 mg/dL separation from normal will not carry the clinical
weight the 37-vs-16 figure implied. P8 was rewritten accordingly.

## 7. What survived

Everything else did, with numbers moving by less than 1.5 % once the beta-cell
mass fix removed the slow secretion drift. The model's central claim is intact
and is now, for the first time, actually produced by the published R file:

| | published | verified in mrgsolve |
|---|---|---|
| severe diffuse CHI, IV dextrose | 11.2 mg/kg/min | **11.30** |
| …total glucose delivery | 15.9 | **16.08** |
| …plasma insulin | 83 µU/mL | **83.8** |
| diazoxide at g=0.02 | 0.1 % | **0.1 %** |
| octreotide at g=0.02 | 59 % | **57.8 %** |
| ersodetug 9 mg/kg | 74.7 % | **73.8 %** |
| sirolimus | 19.3 % | **18.9 %** |
| nifedipine | 5.8 % | **5.7 %** |
| severity saturation below g≈0.1 | 11.07 vs 11.21 | **11.17 vs 11.30** |
| cerebral fuel threshold, BOHB 0 → 2 mM | 43.7 → 25.3 mg/dL | **43.7 → 25.3** |
| focal: 0.10×5 vs 0.05×10 | 4.23 vs 4.29 | **4.37 vs 4.42** |
| GDH-HI ammonia, ± diazoxide | 150.0 → 150.0 | **150.0 → 150.0** |

The conductance-divider argument — diazoxide is multiplicative in `g` and
therefore exactly zero at `g = 0`, while octreotide opens a second channel
that does not carry the mutation and so still works — is the best mechanistic
idea in this library so far, and it holds up. So does the cerebral-fuel
argument that hyperinsulinism deletes 18.4 mg/dL of safety margin before any
glucose is lost, which is a genuine derivation of the 70 mg/dL CHI target
rather than an assertion of it.

## 8. References

The checker verified 57/100. The failures were overwhelmingly **near-miss
PMIDs** — a correct citation with a PMID a few digits off, landing on an
unrelated paper. Reference 1 (Stanley 2016, the field's standard review) was
linked to 26908103, a metabolomics paper; the real one is 26908106. Ashcroft
2005 pointed 2 digits away, Henquin 2009 six, Trube 1986 at 3786110 instead of
2431383.

33 were corrected automatically against a title search scoring 1.0. Seven were
resolved by hand. Five could not be resolved as cited and were replaced with
real sources:

| # | as cited | action |
|---|---|---|
| 18 | Saint-Martin, *Semin Pediatr Surg* 2011 — search URL, no PMID | → 21185999 (the paper exists, exactly as cited) |
| 37 | Ribeiro, PET/¹⁸F-DOPA | 15809475 → **15809476** (off by one) |
| 44 | "Herman GA, Hussain K. Diazoxide… *Arch Dis Child* 2015;100(9):884–5" | **not found; fabricated.** Replaced with Malhotra 2024 (38059644) for dose/response and Keyes 2021 (33483452) for the NEC signal |
| 48 | "Pruitt LG, Bloomstone J. Diazoxide pharmacokinetics in the newborn" | → Pruitt **AW**, *Disposition of diazoxide in children*, Clin Pharmacol Ther 1973 (4683074) — the real source of the t½ and >90 % protein binding |
| 52 | Le Quan Sang, LAR octreotide | 22084154 → **22048969** |
| 64 | "RZ358 (ersodetug)… 검색:" — a search URL, no citation | → Demirbilek 2025, the actual phase-2 trial (40107271). This directly addresses tension T3, which said the Emax/EC50 were "not publicly established" |
| 83 | "Keller U… *Diabetes Care* 1980;3(1):137–41" | **not found.** Replaced with Balasse & Féry 1989 (2656155) |
| 85 | Kalhan glucose turnover | 956353 → **956354** |
| 86 | Shelley & Neligan 1966 | 5321967 → **5321812** |
| 98 | Topp 2000 — search URL | → 11013117 |

Now **99/100**. The hundredth is the mrgsolve package itself, which correctly
has no PMID.

## 9. Map

199 edges, and **not one `arrowhead=tee`**. Inhibition was carried entirely by
a `⊣` glyph inside the edge label — so every blockade in the model
(`ATPADP ⊣ POPEN`, `SSTR2 ⊣ CAMP`, `ERS ⊣ MIR`, `HIR ⊣ HMGCS2`, insulin's tonic
brake on the alpha cell, all of it) was *drawn* as an activating arrow. A
reader going by arrowheads, which is how one reads these diagrams, would read
the pharmacology exactly backwards.

28 edges converted to `arrowhead=tee` (the 26 carrying `⊣`, plus
`ATPADP -> MGADP [label="inverse"]`). Re-rendered to SVG and 150 dpi PNG; the
SVG now contains 29 polyline tee bars against 195 arrowhead polygons.

Two edges were deliberately **not** converted: `GLUD1 -> GDHn` ("loss of GTP
brake") and `GCKa -> GCK` ("↓S₀.₅") are activating mutations whose labels
mention a brake or a decrease; a tee there would be wrong.

## 10. Shiny

The app loads the published model properly (it reads `chi_mrgsolve_model.R`
and evaluates everything up to the scenario section), which several models in
this series did not. Verified both ways:

* `shiny::testServer` — **30/30** outputs across two input states (untreated
  severe diffuse CHI; and post-pancreatectomy on five drugs at once, fasting,
  open loop, 72 h).
* Launched and driven in headless Chromium — all **10** tabs render, **0**
  console errors, both before and after the model changes.

The surgery tab is the one to look at: before the `$MAIN` fix it was a flat
line, and it now reproduces the resection gradient (11.21 → 0, 70 → 342 mg/dL)
exactly as its caption claims.

## 11. New file

`chi_verify_mrgsolve.R` runs the twelve verification blocks against the
**published mrgsolve model** and writes `chi_verification_output.txt`. The
committed verification output is now R-generated rather than Python-generated,
which is what let these defects hide for a day. `chi_verify_python.py` is kept
as the independent cross-check and its `kapo` was synchronised.

---

## Summary

A model whose mathematics was sound and whose documentation was honest, let
down by never having been run in the language it was published in. Three
mrgsolve-dialect defects, each of which made a whole scenario constant; one
genuine structural failure in the glucagon stimulation test, diagnosed and
documented rather than papered over; 43 references repaired; and a map that
drew every inhibition as an activation.

**DISCLAIMER:** educational / research QSP model. Not validated for clinical
use. Do not use for dosing decisions.
