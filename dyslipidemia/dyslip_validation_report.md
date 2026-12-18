# Dyslipidemia (DYSLIP) — Validation Report

| | |
|---|---|
| Model | `dyslipidemia/` (abbr `dyslip`) |
| Validated | 2026-12-18 |
| Validator | Claude Code scheduled routine · `claude-opus-5-5` (Claude Opus 5.5) |
| Version before | v1.0.0 (2026-06-17) — 26 compartments (the README claimed 27), 6 scenarios, time in hours |
| Version after | **v2.0.0** rebuild — 36 ODEs, 8 drugs, 10 scenarios, 12 fitted parameters |
| Verdict | **FAIL → PASS (six recorded misses).** v1.0.0 compiled but had never been run. Its untreated patient was nowhere near a steady state: over one simulated year LDL-C fell 130 → 14.6 mg/dL with no treatment at all, the bile-acid pool grew 157-fold and plaque burden grew 373-fold. Atorvastatin reached a plasma Cmax of 0.016 ng/mL (~1,700× too low), so the statin arm ended with *higher* LDL-C than no treatment, while evolocumab reached 45,651,377 ng/mL from a 10⁶-instead-of-10³ unit conversion. Rosuvastatin and fibrates were advertised in the README but not implemented. **48 of the 60 PubMed IDs were wrong**, four modelling citations were fabricated and four more were real but off-topic. v2.0.0 passes **46 of 52** calibration checks (training 33/34, held-out 13/18); all 6 failures are listed in §6. All **78** references now verify against PubMed, **55/55** Shiny outputs render in `testServer` across five input states, and all **8** tabs render in headless Chromium with 0 console errors. |
| Environment | R 4.3.3, mrgsolve 2.0.1, shiny 1.16.1, DT 0.34.0, ggplot2, dplyr, tidyr, Graphviz 2.43, Chromium via Playwright |
| Reproduce | `Rscript dyslip_mrgsolve_model.R` · `Rscript dyslip_calibration_checks.R` (≈6 min) · `Rscript dyslip_shiny_test.R` · `python3 -I ../scripts/validate_refs.py dyslip_references.md` |

---

## 1. What was wrong with v1.0.0

### 1.1 It had never been run

`Rscript dyslip_mrgsolve_model.R` fails immediately on `library(tidyverse)`, which is
not in this project's stack. The mrgsolve model itself *does* compile, so the
defects below were found by extracting the model string and running it directly.

### 1.2 The untreated patient was not a disease model

Scenario 1 is "No treatment — disease natural history". Simulating it for 52 weeks
with nothing else changed:

| State | t = 0 | day 7 | day 364 |
|---|---|---|---|
| LDL-C (mg/dL) | 130 | 41.1 | **14.6** |
| VLDL-C (mg/dL) | 30 | 1.66 | 1.68 |
| IDL (mg/dL) | 15 | 1.87 | 1.89 |
| Surface LDLR (normalised) | 0.50 | 0.046 | 0.118 |
| Free PCSK9 (ng/mL) | 250 | 524 | **0.30** |
| Bile-acid pool | 1.0 | 156 | **157** |
| Foam cells (normalised) | 0.20 | 6.84 | **80.5** |
| Plaque (normalised) | 0.15 | 0.209 | **56.0** |

An untreated dyslipidaemic patient therefore *cured their own hypercholesterolaemia*
(LDL-C −89 %) while their plaque burden grew 373-fold and their free PCSK9 first
doubled and then fell to 0.1 % of baseline. None of the declared initial conditions
was a fixed point of the equations. Hand-solving the v1 rate constants at its own
stated baseline gives, for example,

```
dxdt_CHOL_HEP = 0.6·6.25 − 0.025·150 + 0.25·40 − 0.04·150 + 0.28·0.4·130 = +18.6 /h
```

i.e. the hepatic cholesterol pool was out of balance by 18.6 units per hour at t = 0.

### 1.3 Both drug concentrations were wrong by three orders of magnitude

| Drug | v1 code | v1 result | Reality |
|---|---|---|---|
| Atorvastatin 40 mg | `Cp_ATOR = ATOR_C/V1*1000` with `CL = 625 L/h`, `V1 = 381 L` applied to an already-bioavailability-corrected input | Cmax **0.0165 ng/mL** | ~28 ng/mL (Lennernäs 2003) |
| Evolocumab 140 mg | `Cp_EVOL = EVOL_C/V1*1e6` — mg/L → ng/mL is ×10³, not ×10⁶ | Cmax **45,651,377 ng/mL** (45 g/L) | ~18.6 µg/mL (Kasichayanula 2018) |

Because `IC50_ATOR = 0.12 ng/mL` was ~7× above the atorvastatin Cmax the model ever
produced, the statin did essentially nothing. The arithmetic consequence is visible
in the output: at day 364 the **atorvastatin arm had LDL-C 39.9 mg/dL against 14.6 in
the no-treatment arm** — the drug made the simulated patient worse.

### 1.4 Further defects

| Defect | Evidence |
|---|---|
| **Rosuvastatin was advertised but never implemented.** `Cp_ROSU = 0.0;` with the comment "rosuvastatin included via separate event". Setting `USE_ROSU = 1` enabled the LDLR and PCSK9 side-effects of a statin with no HMG-CoA inhibition at all. | `$ODE` of v1 |
| **Fibrates were in the README and the map but not in the model.** No PPARα state, no `USE_FIB` switch. | v1 `$PARAM` |
| **`run_scenario()` returned an undefined object.** The function builds `mod_sc` and then `return(out_sc)`; `out_sc` does not exist in its scope. It was dead code — the script used a second, inline copy. | v1 lines 548-571 |
| **Triglycerides were a printed constant.** `capture TG = VLDL * 5.0`. There was no triglyceride state, so no drug could change TG except through VLDL-C. | `$TABLE` of v1 |
| **Inclisiran PD was driven by its SC depot.** `Cp_INCL = INCL_SC/V1_INCL*1000` — the *undelivered* dose drove PCSK9 silencing, so the effect was maximal at injection and decayed with absorption rather than building with hepatic RISC loading. | `$ODE` of v1 |
| **Two inconsistent PCSK9-binding terms.** `dxdt_EVOL_C` subtracted `KBIND·PCSK9·(EVOL_C/V1)` while `dxdt_PCSK9_PL` subtracted the same expression ×10³. Antibody and antigen were consumed at rates differing by 1000×. | `$ODE` of v1 |
| **The compartment count was wrong in three places.** The header says "25 ODEs", the list that follows numbers 26, the README says 27. The model has 26. | v1 header / README |
| **The calibration section printed targets it never checked.** The script printed "Clinical reference values: Atorvastatin 40 mg ~-49 %" next to its own computed −30.7 %, with no comparison and no pass/fail. | v1 §10 |

### 1.5 The references were almost entirely fabricated

Every PMID in `dyslip_references.md` was fetched from PubMed E-utilities and its
title compared with the citation. The cited *titles* are real papers; the *PMIDs*
were not theirs.

| | count |
|---|---|
| PMIDs that matched their citation | **12 / 60** |
| PMIDs pointing at an unrelated paper | 47 |
| PMIDs that do not resolve at all | 1 (`24144983`) |
| Citations with a fabricated title *and* PMID | 4 (refs 51, 52, 53, 56 — invented QSP modelling papers) |
| Real papers cited but off-topic | 4 (bone calcium remodelling, industrial biotechnology, the Warburg effect, generic PBPK) |

Examples: ref 1 cited "Goldstein & Brown 1990, Regulation of the mevalonate pathway"
with PMID 1969820, which is a 1990 paper on progesterone receptors in human myomas
(the correct PMID is 1967820, one digit away); ref 20 cited the Sniderman apoB
meta-analysis with a PMID belonging to a bacterial-nomenclature notice; ref 33 gave
PMID 9826316 in its text and 9808609 in its link, and only the link was right.

### 1.6 The validator could not see any of this

`scripts/validate_refs.py` reported **0 of 60 verified** before this session — but
for the wrong reason. This file writes the whole citation *inside* the PubMed link's
anchor text and leaves only an indented italic note outside it, so stripping markdown
links left the note, which was then compared with the PubMed title. Every reference,
right or wrong, was reported as a mismatch, which is indistinguishable from the file
being hopeless and easy to ignore. Two fixes were made to the shared script
(§5), after which it reads the file correctly.

### 1.7 The Shiny app and the map

- The app embedded a **second copy of the model** inside the app file and pulled in
  `tidyverse` and `patchwork`, so the dashboard and the published model could drift
  apart silently.
- The DOT map drew five catalytic or activating relations with inhibition
  arrowheads: `HMGCoA_Reductase → HMG_CoA [arrowhead=tee, label="catalyzes"]` (also
  the wrong target — HMGCR makes mevalonate *from* HMG-CoA), `ACAT → Hepatic_CE`,
  `CETP → LDL_particle "transfers CE from HDL→LDL"`, `LCAT → HDL3 "esterifies
  cholesterol"` and `SR_BI → Hepatic_CE_uptake "mediates"`.
- `dot` emitted `Error: trouble in init_rank` on every render.

---

## 2. What v2.0.0 is

36 ODEs, time in hours, lipids in mg/dL, PCSK9 and the PCSK9 antibody in nM.

| Block | States |
|---|---|
| Atorvastatin | `ATOR_GUT` `ATOR_LIV` `ATOR_C` `ATOR_P` `ATOR_EFF` |
| Rosuvastatin | `ROSU_GUT` `ROSU_LIV` `ROSU_C` `ROSU_P` `ROSU_EFF` |
| Ezetimibe | `EZE_GUT` `EZE_EFF` |
| PCSK9 antibody | `PMAB_SC` `PMAB_C` `PMAB_CX` |
| Inclisiran | `INCL_SC` `INCL_LIV` `RISC` |
| Bempedoic acid | `BEMP_GUT` `BEMP_LIV` |
| Fenofibrate, colesevelam | `FENO_E` `COLE_E` |
| Cholesterol homeostasis | `HMGCR` `CHOL_HEP` `CHOL_INT` `BILE` |
| Lipoproteins | `VLDL_C` `VLDL_TG` `IDL_C` `LDL_C` `HDL_C` |
| Receptor / PCSK9 | `LDLR` `PCSK9` |
| Atherosclerosis | `FOAM` `PAV` `LDLYR` |

### 2.1 The baseline is an exact steady state, not an assertion

`$MAIN` bisects (70 iterations) for the LDL-receptor function multiplier that
reproduces the patient's prescribed baseline LDL-C, then sets every production rate
from it:

```
KSYN_LDLR = (KDEG_LDLR + KPCDEG·PCSK9_BL)·LDLR_F
KSYN_PC   = (KDEG_PCSK9 + KCLR_PCSK9·LDLR_F)·PCSK9_BL
SYNC0     = SECV + KBIL_C·CHOLH0 + KBA·CHOLH0 − FREG·uptake0 − KABS·CINT_SS
```

Over five untreated simulated years the largest drift of any homeostatic state is
**0.0000 %**. The only states that move are `FOAM`, `PAV` and `LDLYR`, by design —
an untreated patient with LDL-C 130 mg/dL gains 2.36 percentage points of atheroma
volume in five years. This holds for any patient the sliders can produce, not just
the default one: the check "receptor function recovered for an FH patient" confirms
that a prescribed LDL-C of 230 mg/dL is reproduced by a receptor function of 0.51.

### 2.2 The central feedback

Everything the drugs do runs through one loop. Statins and bempedoic acid cut hepatic
cholesterol synthesis; ezetimibe cuts intestinal input; colesevelam raises bile-acid
loss (and the FXR term then derepresses CYP7A1). All of them lower the regulatory
hepatic pool, so SREBP-2 activity `(CHOLH0/CHOL_HEP)^HILL_SREBP` rises and raises
HMG-CoA reductase, the LDL receptor **and** PCSK9 together.

The model gets the size of the PCSK9 counter-regulation right because **plasma PCSK9
is cleared mainly by the LDL receptor**. When atorvastatin 40 mg raises receptor
activity 1.50-fold, PCSK9 clearance rises with it, and the net PCSK9 rise is
**+31.4 %** against the +34 % Careskey (2008) measured — not the roughly two-fold rise
a shared-transcription model without receptor-mediated clearance would give. That
residual PCSK9 rise is exactly what the antibody and inclisiran then remove, which is
why they add 62 % and 51 % *on top of* a statin in this model.

### 2.3 Ten scenarios

Untreated · atorvastatin 40 · rosuvastatin 20 · statin + ezetimibe · statin +
evolocumab 140 Q2W · triple therapy · statin + inclisiran (ORION schedule) ·
bempedoic acid + ezetimibe · fenofibrate 145 · colesevelam 3.75 g.

| Scenario (week 52, default patient) | LDL-C | ΔLDL-C | TG | HDL-C | PCSK9 ng/mL | LDLR | PAV |
|---|---|---|---|---|---|---|---|
| No treatment | 130.0 | 0.0 % | 0.0 % | 0.0 % | 250 | 0.95 | 36.47 |
| Atorvastatin 40 | 66.4 | −48.9 % | +0.5 % | −0.1 % | 328 | 1.43 | 35.72 |
| Rosuvastatin 20 | 64.6 | −50.3 % | +0.5 % | −0.1 % | 333 | 1.50 | 35.71 |
| Atorva + ezetimibe | 53.2 | −59.1 % | +0.7 % | −0.1 % | 346 | 1.59 | — |
| Atorva + evolocumab | 25.2 | −80.6 % | +0.4 % | −0.1 % | ~1 | 2.6 | — |
| Triple | 17.1 | −86.9 % | +0.5 % | −0.1 % | ~1 | 2.8 | — |
| Atorva + inclisiran | 33.6 | −74.1 % | +0.4 % | −0.1 % | 62 | 2.3 | — |
| Bempedoic + ezetimibe | 94.8 | −27.1 % | +0.3 % | 0.0 % | 305 | 1.15 | — |
| Fenofibrate 145 | 133.3 | +2.6 % | **−42.6 %** | **+11.1 %** | 255 | 0.97 | — |
| Colesevelam 3.75 g | 104.6 | −19.5 % | **+12.2 %** | −1.7 % | 258 | 1.11 | — |

The colesevelam triglyceride rise is not fitted: it falls out of the bile-acid/FXR
term, which is the real mechanism of that class's best-known adverse effect.

---

## 3. Calibration

`Rscript dyslip_calibration_checks.R` recomputes all 52 checks and writes
`dyslip_calibration_results.csv`. Twelve parameters were fitted by Nelder-Mead to
the 34 **training** checks; the 18 **held-out** checks were not used in the fit.

**46 / 52 pass — training 33/34, held-out 13/18.**

| Group | Passing |
|---|---|
| A Structure (steady state, non-negativity, mass balance, natural history) | 4/4 |
| B Drug PK (atorvastatin, rosuvastatin, evolocumab, free-PCSK9 suppression) | 8/8 |
| C Statin dose-response and counter-regulation | 9/11 |
| D Ezetimibe | 4/5 |
| E PCSK9 pathway (antibodies, inclisiran) | 7/9 |
| F Non-statin regimens | 6/7 |
| G Plaque and risk | 4/4 |
| H Phenotypes (FH, receptor function) | 4/4 |

Highlights, all computed and none asserted:

| Check | Target | Model |
|---|---|---|
| Atorvastatin 10 / 20 / 40 / 80 mg (CURVES) | −37 / −43 / −49 / −55 % | −35.6 / −42.1 / −48.9 / −55.8 % |
| Rosuvastatin 10 / 20 / 40 mg (STELLAR) | −46 / −52 / −55 % | −43.4 / −50.3 / −57.2 % |
| Atorvastatin 40 mg Cmax / AUC (Lennernäs) | 23-34 ng/mL, 150-190 ng·h/mL | 24.6, 167.3 |
| Evolocumab Cmax / trough (Kasichayanula) | 15-23 µg/mL, > 1 µg/mL | 21.9, 13.2 |
| Statin PCSK9 rise (Careskey 2008) | +34 % | +31.4 % |
| Evolocumab added to a statin (LAPLACE-2) | −59 to −64 % | −62.1 % |
| Evolocumab 420 monthly vs 140 Q2W (Wasserman, held-out) | within 8 points | 0.4 points |
| Inclisiran day 180 LDL-C / PCSK9 (ORION-10/11) | −52 % / −80 % | −50.8 % / −81.0 % |
| Inclisiran day 510 (held-out) | −50 to −55 % | −52.6 % |
| Colesevelam LDL-C / TG (Insull 2001) | −16.5 % / 0 to +12 % | −19.5 % / +12.2 % |
| Fenofibrate TG / HDL-C (FIELD) | −29 to −40 % / +5 to +10 % | −42.6 % / +11.1 % |
| GLAGOV PAV at LDL-C 93 / 36.6 | +0.05 % / −0.95 % | +0.05 % / −0.95 % |
| Heterozygous FH on atorvastatin 80 + evolocumab (held-out) | −70 to −82 % | −77.4 % |

---

## 4. Two structural errors found while calibrating

These are worth recording because neither is visible without running the model
against trial data.

### 4.1 PCSK9 turnover had to be slowed to be consistent with antibody dosing

With the commonly quoted plasma PCSK9 half-life of ~5 h, PCSK9 production is
≈0.6 nM/h, i.e. ≈200 nM per fortnight. Evolocumab 140 mg Q2W delivers
140 mg / 144 kDa × 0.72 / 3.9 L ≈ 180 nM per fortnight — less than the antigen it has
to bind, before any of it is lost to linear elimination. Simulated with that
turnover, the antibody was consumed stoichiometrically: trough concentration fell to
0.14 µg/mL (observed ~1-5 µg/mL) and free PCSK9 recovered to 60 % of baseline between
doses, which contradicts the measured > 85 % trough suppression. The model is only
self-consistent with a slower PCSK9 clearance (total ≈0.035 h⁻¹, half-life ≈20 h).
That is a model-level inference, not a literature value, and it is flagged as such
in the parameter block.

### 4.2 A hepatocyte compartment with a 28-minute half-life cannot carry a once-daily drug

The first v2 draft drove HMG-CoA reductase inhibition straight from the hepatocyte
compartment. With `KMET + KSYS = 1.5 h⁻¹` that pool has a 28-minute half-life, so a
once-daily statin inhibited the enzyme for about three hours a day and the
time-averaged effect nearly vanished: a scan over hepatic IC50 from 2 to 800 ng/mL
gave at most **−23 % LDL-C at atorvastatin 40 mg** (target −49 %) and a dose-response
span of only 6 points from 10 to 80 mg (observed 18). Statins in fact suppress
cholesterol synthesis across the whole dosing interval. Adding explicit hepatic
effect compartments (`ATOR_EFF`, `ROSU_EFF`, ke0 giving 14 h and 19 h half-lives)
fixed both: the fitted model now reproduces the CURVES and STELLAR dose-responses to
within 2.6 points at every dose.

---

## 5. Fixes to the shared reference validator

Two changes were made to `scripts/validate_refs.py`, both of which affect other
models in the library:

1. **Citations written inside the PubMed link.** When a reference is written as
   `[Author. Year. Title. *Journal*. PMID: n](https://pubmed…/n/)` with only an
   indented italic note outside the link, stripping markdown links left the note,
   which was compared with the PubMed title. The parser now takes the anchor text as
   the citation when it contains several words and a year. Without this fix the
   dyslipidemia file reported 0/60 verified whether its PMIDs were right or wrong.
2. **Single-sentence and colon-truncated titles.** The PubMed title is now compared
   against *every* sentence chunk of the citation, not only the one the parser
   picked. A citation such as "Defesche JC et al. 2017. Familial hypercholesterolaemia.
   *Nat Rev Dis Primers*." previously lost to the journal name and was reported as a
   mismatch although its PMID was correct.

An independent strict checker (title sequence ratio ≥ 0.80 **and** first-author
surname **and** year within one year) was written for this validation and used to
confirm the corrected file; it agrees with the repaired `validate_refs.py`.

---

## 6. Recorded misses

Six checks fail. None is hidden: each is in `dyslip_calibration_results.csv` with
`pass = FALSE`, and the first is additionally documented at the parameter that
causes it.

1. **Statins do not lower triglycerides** (target −20 to −32 %, model +0.5 %). VLDL
   secretion in this model is driven by the regulated hepatic cholesterol pool, and
   SREBP-2 holds that pool almost constant — which is precisely why `HILL_SREBP`
   had to be large. A scan of the coupling exponent `TSEC_P` over 0-1.2 reached only
   −10 % and was therefore left at 0 rather than tuned to a value it does not earn.
   The real effect comes from reduced VLDL-apoB *secretion* (Packard 1999), which
   would require the secretion term to be driven by the cholesterol **input flux**
   instead of the pool. That is the main structural change a v3 should make.
2. **Statins do not raise HDL-C** (target +2 to +8 %, model −0.1 %). Same cause: the
   only route from a statin to HDL-C in this model is CETP exchange driven by
   triglycerides, and triglycerides do not move (miss 1).
3. **The ezetimibe compensatory synthesis rise is too small** (Sudhop 2002 measured
   +89 %, model +16.6 %). Absorption supplies too small a share of hepatic cholesterol
   input for a 62 % cut in absorption to force a near-doubling of synthesis. The
   LDL-C consequences are nonetheless within range (−14.8 % monotherapy against
   −18.5 %, −19.9 % added to a statin against −23 %).
4. **FOURIER on-treatment LDL-C is 43.4 mg/dL against the observed ~30** for a patient
   started at 185 mg/dL and given atorvastatin 40 plus evolocumab. The statin arm
   lands at 106.9 mg/dL against FOURIER's median 92, so part of this miss is simply
   that the statin arm starts 15 mg/dL higher; the incremental antibody effect from
   that statin-treated baseline is −59.4 %, which matches FOURIER's −59 %. The check
   is recorded as a miss because the absolute on-treatment level is what the trial
   reports.
5. **Alirocumab 75 mg Q2W is too strong** (−61.5 % against −45 to −50 %). The antibody
   is in large stoichiometric excess over PCSK9 at every licensed dose, so this model
   cannot distinguish 75 mg from 140 mg: the 420 mg-monthly-vs-140 mg-Q2W check passes
   for the same reason it fails here. Reproducing the alirocumab dose-response needs
   incomplete PCSK9 suppression, i.e. a competing clearance route for the antibody or
   a PCSK9 pool the antibody cannot reach.
6. **Bempedoic acid plus ezetimibe is under-predicted** (−27.1 % against −36 %), which
   follows from both components being individually at the low end (−13.4 % and
   −14.8 % against −18 % and −18.5 %).

Three fitted parameters sit on a bound and are reported rather than hidden:
`HILL_SREBP = 6` (SREBP-2 sterol sensing is switch-like through Insig/SCAP, so a steep
exponent is defensible, but the fit would push it higher), `EMAX_STAT = 0.98` and
`FREG = 0.95`.

Also out of scope and stated in the directory README: Lp(a), niacin and omega-3 are on
the mechanistic map but are not ODE states; there is no virtual population; and
cardiovascular events are converted from LDL-C with the CTT slope rather than
simulated.

---

## 7. Shiny app

Rebuilt to `source()` the validated model file, so every figure comes from exactly
the model in this report. Eight tabs: patient profile, PK, lipid PD, clinical
endpoints, scenario comparison, mechanistic biomarkers, statin dose-response against
CURVES/STELLAR, and the calibration table read from
`dyslip_calibration_results.csv`. Dependencies are `shiny`, `ggplot2`, `dplyr`,
`tidyr`, `DT` and `mrgsolve` only — no tidyverse, no patchwork.

- `Rscript dyslip_shiny_test.R`: **55/55 outputs render, 0 failures**, across five
  input states (default; FH patient with all nine regimens, rosuvastatin and
  alirocumab Q4W; hypertriglyceridaemia with fibrate only; no regimen selected; all
  non-statin doses zero).
- Headless Chromium (Playwright): all **8 tabs** render, every plot image present,
  tables populated, **0 console errors and 0 page errors**.

One rendering defect was found and fixed during the Chromium pass: at 12-hour output
resolution the once-daily oral dosing turned every PD line into a filled band. The PD
panels now sample once a day at the same time of day, and the PK tab runs its own
28-day hourly simulation.

---

## 8. Map

`dyslip_qsp_model.dot` → 217 nodes, 281 edges, 14 clusters.

- Five edges that drew catalysis or activation with inhibition arrowheads were
  corrected (§1.7), including `HMGCoA_Reductase → HMG_CoA`, which was also pointing at
  the substrate instead of the product and is now
  `HMGCoA_Reductase → Mevalonate [label="catalyses the rate-limiting step"]`.
- A 14th cluster lists the 36 ODE states grouped as in the model, with the SREBP-2
  loop drawn between them, so the map and the equations can be read against each
  other. The cluster's comment states that nodes elsewhere on the map which are not
  states (niacin, omega-3, Lp(a), small dense LDL, the full mevalonate chain) are
  mechanism context, not model variables.
- `newrank=true` removes the `trouble in init_rank` error `dot` emitted on every
  render of v1.
- Re-rendered to SVG and 150 dpi PNG (28,940 × 10,598 px).

---

## 9. References

**78 / 78 verify** (`python3 -I ../scripts/validate_refs.py dyslip_references.md`),
up from 12/60 genuinely correct.

- 47 wrong PMIDs corrected and one non-resolving PMID replaced.
- Four fabricated modelling citations replaced with the real papers this model is
  actually built on: Gadkar 2014 (PCSK9 QSP), van de Pas 2012 (whole-body cholesterol
  kinetics), Lu 2014 (reverse cholesterol transport), Mc Auley 2012.
- Four real but off-topic references (bone calcium remodelling, industrial
  biotechnology, the Warburg effect, generic PBPK) replaced with Packard 2017
  (apoB kinetics under PCSK9 inhibition), Kasichayanula 2018 (evolocumab PK/PD),
  Faltaos 2006 (statin indirect-response model) and Lunven 2014 (alirocumab PK/PD).
- A new section 7 adds **18 calibration sources**, one for every target in
  `dyslip_calibration_checks.R`.
