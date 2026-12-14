# Chronic hepatitis D QSP model — validation report

**Date (UTC):** 2026-12-14 · **Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Model:** `chronic-hepatitis-d/` · **Verdict:** FAIL → PASS (v1.1, misses recorded)

Reproduce with:

```bash
Rscript hdv_validate.R        # steady state, anchors, virtual population
Rscript hdv_shiny_test.R      # every Shiny output under testServer
dot -Tsvg hdv_qsp_model.dot -o hdv_qsp_model.svg
dot -Tpng -Gdpi=150 hdv_qsp_model.dot -o hdv_qsp_model.png
python3 ../scripts/validate_refs.py hdv_references.md
```

---

## 1. What was wrong with v1

### 1.1 The R model had never been compiled

`mread()` fails on the first line it reaches:

```
invalid class "mrgmod" object: Reserved words in model names: ID
```

`ID` is reserved in mrgsolve (it is the subject identifier), so the infected-hepatocyte
compartment could not be declared. Nothing in the directory — not the README, not
`hdv_model_report.txt` — came from the R file; every number came from the Python
re-implementation `hdv_reference_model.py`. The compartment is now `IDH`.

This matters beyond the build error. The Shiny app did
`select(week, T, IB, ID)`: had the model ever loaded, that would have silently
selected mrgsolve's **subject-ID column** and plotted it as the infected-cell pool.

### 1.2 The Shiny app could not start either

`mread_cache("hdv", MODEL_FILE)` reads its second argument as a *project directory*,
so the app died at load with `the model file hdv.cpp does not exist`. A Korean
identifier was also used unquoted in `data.frame(주 = wk, ...)`, which is a parse
error outside a UTF-8 locale.

### 1.3 The bile-acid anchors — the model's headline fit — were missed by 2.3× and 7.5×

This is the substantive defect. v1 computed NTCP occupancy as an *instantaneous*
equilibrium with the plasma concentration, `OCC = C/(C+Kd)`, and fitted `Kd` and the
OATP1B residual `r` in Python against the **steady-state average** concentration
(`Css = input/CL`). The two are not the same thing when the plasma profile is spiky,
and v1's bulevirtide half-life was 1.5 h on once-daily dosing. Run as written in R:

| | v1 model | published |
|---|---|---|
| total bile acid fold-rise, 2 mg | **×1.39** | ×3.2 |
| total bile acid fold-rise, 10 mg | **×1.73** | ×13.0 |
| mean NTCP occupancy, 2 mg | **0.27** | — (0.71 claimed) |

Everything the report builds on A1 — "2 mg leaves 29 % of NTCP free", the derived
occupancies, the therapeutic-index curve — was an artefact of averaging a concave
function. Downstream, the dynamic model gave only **−0.98 log10** HDV RNA at week 48
on 2 mg where the report claimed −2.70.

### 1.4 The untreated baseline was not quite a steady state, and the back-solve lived in the wrong language

The elegant part of this model is that every parameter that *can* be pinned by
requiring d/dt = 0 at the observed chronic state *is* pinned that way. But that
back-solve ran only in Python; the R file carried the **hard-coded output** for one
median patient. Two consequences:

* a lower clip on the regeneration-locality term (`oml ≥ 0.001`) was **active** at the
  default baseline, where the balance needs 5.4e-5, so T and IB exchanged cells at
  3.5e-6/day and the untreated arm drifted −2.5 % in HDV RNA over two years;
* de-novo HBV infection of HBsAg-negative hepatocytes was left out of that balance
  altogether;
* and any attempt to build a virtual population in R would have been a population of
  patients sitting **off** their own fixed points.

---

## 2. What v1.1 changes

| # | Change | Why |
|---|--------|-----|
| 1 | `ID` → `IDH` throughout | the model now compiles |
| 2 | NTCP occupancy is a **state** (`RNTCP`), `d(OCC)/dt = kon·C·(1−OCC) − koff·OCC` | an instantaneous equilibrium with a 1.5 h plasma half-life cannot hold a receptor blocked for 24 h; a slow off-rate is also why a peptide with that half-life can be dosed once daily |
| 3 | `CLBLV` 90 → **20 L/day** (t½ ≈ 6.7 h), `KDNTCP` 0.70 → **2.944 nM**, `ROATP` 0.0333 → **0.0115**, refitted **in R against the dynamic model** | with the v1 clearance *no* (Kd, r) pair reaches ×3.2 and ×13.0 at once |
| 4 | The whole back-solve ported from `hdv_reference_model.py::back_solve()` into `$MAIN` (19 parameters now computed, not stored) | each patient's baseline is an exact steady state, so a virtual population is possible |
| 5 | de-novo HBV infection added to the locality balance; locality clip relaxed to a non-negativity guard | removes the T ↔ IB leak |
| 6 | `DLGVD` and `RGFOLD` referenced to the patient's own baseline, not to a hard-wired 5.5 log10 | they stayed wrong when the baseline was changed from the sidebar |
| 7 | The three maintenance fluxes captured by the model (`FENTRY`, `FCC`, `FDIV`) | the Shiny "floor" tab recomputed them by hand from parameters that no longer exist |
| 8 | Shiny: model loaded correctly, baseline set through the target parameters, `IDH` used, cell-to-cell slider moved to `FRACCC` | the app runs |
| 9 | `hdv_validate.R` + `hdv_shiny_test.R` added; 400-patient virtual population built **in R** | the trial endpoints can now be scored from the deliverable itself |

**Steady state after the rebuild:** worst relative d/dt at t = 0 is **0.000e+00**;
worst drift over two years is **8e-13**. Fibrosis is the one state deliberately not
stationary and progresses at **0.150 Ishak/year** (literature 0.15–0.25 for hepatitis D).

**The central structural claim survives the rebuild unchanged.** Baseline decomposition
of the inflow maintaining the infected pool, computed by the R model:

```
(E) entry / re-infection      1.925e-03   52.9 %
(C) cell-to-cell spread       4.812e-04   13.2 %
(D) division-mediated spread  1.230e-03   33.8 %     NTCP-INDEPENDENT
```

identical to the Python figures. The floor is real and it is not an artefact of the
occupancy bug.

---

## 3. Calibration

Four numbers are fitted, each to one target, and the fit was redone in R.

| Parameter | Fitted to | Model | Observed |
|---|---|---|---|
| `CLBLV`, `KDNTCP`, `ROATP` | total bile acid fold-rise, 2 mg and 10 mg | ×3.13 / ×12.72 | ×3.2 / ×13.0 |
| `DIMM` = 0.02636 /day | MYR301 virologic response, 2 mg, wk 48 | 70.3 % | 71 % |
| `ALTBASE` = 42 U/L | MYR301 ALT normalisation, 2 mg, wk 48 | 53.8 % | 51 % |

`DIMM` and `ALTBASE` kept their v1 values: once the structure was corrected, the
Python fit transferred to R without adjustment, which is a check in its own right.

Derived (not assumed): mean NTCP occupancy **0.623** at 2 mg and **0.890** at 10 mg.
Note this is *lower* than v1's claimed 0.710 / 0.954 — the receptor is not held as
tightly as the equilibrium reading implied.

## 4. Anchors — 16 / 23 (calibration 4/4, held-out 12/19)

Full table in `hdv_validation_anchors.csv`.

| Anchor | Observed | Model | |
|---|---|---|---|
| MYR301 combined response, 2 mg | 45 % | 38.0 % | HIT |
| MYR301 undetectable HDV RNA, 2 mg | 12 % | 8.3 % | HIT |
| MYR301 ALT normalisation, 10 mg | 56 % | 53.8 % | HIT |
| MYR301 combined response, 10 mg | 48 % | 50.0 % | HIT |
| MYR301 undetectable HDV RNA, 10 mg | 20 % | 24.3 % | HIT |
| MYR301 control arm, virologic response | 4 % | 0 % | HIT |
| MYR301 control arm, combined response | 2 % | 0 % | HIT |
| HBsAg fall ≥ 1 log10 on bulevirtide, wk 48 | 0 % | 0 % | HIT |
| Combined response, 2 mg, week 96 | 55 % | 55.5 % | HIT |
| HIDIT-1, undetectable 24 wk after 48 wk peg-IFN | ~27 % | 17.8 % | HIT |
| Fibrosis progression, untreated | 0.15–0.25 Ishak/y | 0.150 | HIT |
| HCC, untreated, 5 y | ~0.5–1 %/y | 4.2 % / 5 y | HIT |
| **MYR301 virologic response, 10 mg** | **76 %** | **91 %** | MISS |
| **MYR301 control arm, ALT normalisation** | **12 %** | **0.3 %** | MISS |
| **HIDIT-2, undetectable 24 wk after 96 wk peg-IFN** | **31 %** | **91 %** | MISS |
| **MYR204, undetectable 24 wk after BLV 10 + peg-IFN** | **45 %** | **64 %** | MISS |
| **LIMT-1, peg-IFN lambda, 24 wk post-treatment** | **36 %** | **17.8 %** | MISS |
| **D-LIVR, composite response, LNF/RTV** | **10 %** | **47.8 %** | MISS |
| **D-LIVR, composite response, LNF/RTV + peg-IFN** | **19 %** | **54.3 %** | MISS |

Structural predictions with no number to score against (`INFO`): bulevirtide's
week-1 slope is **0.00 log10/day** against peg-IFN's **−0.06** — the absence of a
first phase for an entry inhibitor is reproduced without being put in — and
intracellular HDV RNA rises to **1.52×** baseline on lonafarnib while serum RNA falls,
the assembly-block paradox.

### What the misses mean

* **Dose separation (10 mg).** The model still separates 2 mg from 10 mg on virology
  far more than MYR301 did (91 % vs 76 %), although it now matches the *combined*
  endpoint at both doses. This is forced by the bile-acid anchors: if 10 mg really
  raises bile acids four times as much as 2 mg, it must be blocking much more entry.
  v1 reported the same disagreement and three candidate resolutions (`hdv_model_report.txt`
  A6 i–iii); the rebuild does not settle it, and the honest reading is that bile-acid
  inhibition and HDV-entry inhibition do not saturate together.
* **Control-arm ALT normalisation (12 % observed, 0.3 % modelled).** The model has no
  spontaneous ALT flare-and-remit behaviour; its untreated ALT is flat and only visit
  noise can cross the threshold. Reproducing 12 % needs real intra-patient ALT
  fluctuation, not a wider measurement error (checked: at CV 0.5 the arm still only
  reaches 4.8 %).
* **Long interferon courses are far too curative (HIDIT-2, MYR204).** 96 weeks of a
  1.23× increase in infected-cell loss compounds to near-eradication in almost every
  patient. The model has no non-response, no resistance, no reservoir and — the point
  `hdv_model_report.txt` A13.9 already concedes — no adherence or toxicity-driven
  discontinuation, which is precisely what made the real 96-week arm underperform.
  Making interferon sensitivity vary between patients does **not** fix it (tested:
  CV 0.01 → 1.6 on `EC50IFN` moves the HIDIT-2 figure only 88 % → 83 %), because the
  weekly dose saturates ISG induction. This is a structural gap, not a tuning problem.
* **Peg-IFN lambda (LIMT-1).** Lambda and alfa share one antiviral PD block in this
  model, so they give the same number by construction; only the toxicity differs.
* **Lonafarnib composite response.** Unchanged from v1 and for the reason v1 stated:
  blocking assembly lowers ALT in the model because ALT follows the infected pool and
  the entry flux, while in D-LIVR it did not. The proposed fix — trapped genomes and
  unprenylated L-HDAg as an *added* injury term — is a real structural change and is
  not in this version.

---

## 5. References

`python3 scripts/validate_refs.py hdv_references.md` → **58 / 62 verified**.
Five references carried a PubMed *search link* instead of a PMID although the paper is
indexed; each was located and the PMID inserted after checking the title matched:

| # | Reference | PMID added |
|---|---|---|
| 4 | Ni, *Gastroenterology* 2014, species-specific entry via NTCP | 24361467 |
| 36 | Bogomolov, myrcludex B phase Ib/IIa | 27132170 |
| 45 | Wedemeyer, HIDIT-II, *Lancet Infect Dis* 2019 | 30833068 |
| 60 | Alfaiate, HDV and HCC meta-analysis | 32151618 |
| 61 | Bazinet, REP 301 / REP 301-LTF | 28964701 |

The four remaining entries have no PMID by design and say so: the EMA EPAR product
information, the D-LIVR phase 3 (conference-reported), a clinical-pharmacology
bile-acid citation that could not be resolved to an indexed record, and a
class-level note on HBsAg-directed siRNA/ASO. No fabricated or mismatched PMID was
found in this file.

---

## 6. Code, app and map

* **Model:** compiles in 0.8 s, 34 compartments, 126 parameters.
* **Shiny:** 27 outputs × 4 input cases = **108 renders, 0 failures** under
  `shiny::testServer` (`hdv_shiny_test.R`); the app was then launched and all
  **10 tabs** opened in headless Chromium with **0 console errors**. It needs a UTF-8
  locale, which the file header now says.
* **Map:** 160 node declarations in 18 clusters, 33 inhibition (tee) edges; the
  bulevirtide occupancy node was updated to show the binding ODE and the map was
  re-rendered to SVG and 150 dpi PNG (157 nodes / 228 edges in the SVG).
* **`hdv_reference_model.py`** is left as the v1 Python reference. It is **superseded**
  by the R model: its bile-acid fit uses the average-concentration occupancy that this
  validation found to be wrong, so where the two disagree the R model is authoritative.
  The same applies to the numbers in `hdv_model_report.txt`, which that script wrote.
