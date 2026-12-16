# Crohn's disease QSP model — validation report

**Date:** 2026-12-16
**Validated by:** Claude Code (`claude-opus-5-5`, Claude Opus 5.5)
**Directory:** `crohn-disease/`
**Verdict:** **FAIL → PASS (v2 rebuild), with 18 recorded misses**
**Toolchain:** R 4.3.3, mrgsolve, shiny/shinydashboard/plotly/DT, Graphviz 2.43.0, headless Chromium (Playwright)

---

## 1. Summary

The v1 model had never been run. It did not compile. Once patched so it could
run, it had no active disease in it: the untreated CDAI was exactly 150, the
remission threshold. Its baseline was not a steady state, and three of its
equation blocks were structurally unstable. 25 of its 62 PubMed links pointed
at unrelated or non-existent records. The Shiny app embedded a second copy of
the same model, so it could not compile either.

What was rebuilt:

- **Model:** rebuilt as a 28-state ODE system, in days throughout, with a
  virtual-population and virtual-trial engine.
- **Validation script:** `cd_validation_check.R` asserts 79 checks from R alone.
- **Shiny app:** rewritten to source the model file.
- **References:** regenerated from PubMed records.
- **Map:** corrected and re-rendered.

**Result: 61 / 79 checks pass.** Every structural and PK check passes. The 18
misses are listed in §5 and are not hidden. The validation script exits 0
because only structural or PK failures are hard failures.

| Section | Pass |
|---|---|
| A. Structural invariants | 10 / 10 |
| B. Pharmacokinetics | 14 / 14 |
| C. Fitted clinical targets | 21 / 28 |
| D. Held-out predictions | 16 / 27 |

---

## 2. What was wrong with v1

### 2.1 It could not compile (three independent errors)

```
invalid class "mrgmod" object: Duplicated model names: A1_IFX A2_IFX ADA_dep A_ADA
  A1_UST A2_UST A_VDZ A_TGN A_PRED A_UPA TNF IL1223 IL17 Th17 Th1 Treg Neut MI CRP FC BMD Hgb
```

1. All 22 compartments were declared in both `$CMT` and `$INIT`.
2. Once that was fixed, the C++ build failed. `C_ADA`, `C_VDZ`, `C_PRED` and
   `C_UPA` were declared as `double` in `$ODE`, and mrgsolve hoists those to
   file scope. They were declared again by `capture` in `$TABLE`.
3. Once that was fixed, the `$CAPTURE` list named variables that had never
   been declared.

Two further problems stopped the demo from running after the build succeeded:

- `rate = -2` (modelled duration) was used with no `D_` parameter.
- The ustekinumab and upadacitinib event objects were concatenated unsorted.

### 2.2 Patched and run, it was not a disease model

These results are from a minimal patch that made the file run, over 78 weeks
(`v1_out` reproduced in the session):

| Defect | Evidence |
|---|---|
| No active disease | `CDAI = 150 + (MI − MI0)·2.2`, so untreated CDAI was exactly **150**, the remission cut-off. Every treated patient "remitted" on day 1. `Response100` was algebraically always 0. |
| Baseline not a steady state | Untreated calprotectin rose from **800 to 1046 µg/g** and Hb from **10.5 to 11.4 g/dL** with no treatment. |
| Neutral-equilibrium T cells | `dTh17 = k·Th17·(…) − k·Th17` has no restoring force. Any drug drove Th17 to **1 × 10⁻⁵** (vedolizumab, 78 wk), and Treg grew **26-fold** without bound. |
| Self-amplifying azathioprine | AZA doses went into the 6-TGN compartment, and `dA_TGN = +ka·F·A_TGN − k·A_TGN` with ka·F > k. 6-TGN reached **5.3 million** pmol/8×10⁸ RBC. |
| Oral drugs never absorbed | Prednisone and upadacitinib had no depot. The `ka` term only removed drug. |
| Wrong half-lives | Vedolizumab CL 0.49 L/d with V 3.3 L gives t½ **4.7 d**, against the stated 26 d and the published 25.5 d. |
| Disconnected immunogenicity | The ATI parameters existed but `ATI_eff = 0` was a placeholder. ATI never affected clearance. |
| Shiny app | It carried its own copy of the model with the same duplicated blocks, so it could not compile. |

### 2.3 References

**37 of 62 were correct.** 25 PMIDs resolved to unrelated papers or to no
record. Examples:

- #2 (IBD burden in Europe) → a laparoscopic rectal-cancer trial
- #50 (Harvey–Bradshaw index) → a tardive-dyskinesia study
- #58 (mrgsolve tutorial) → a left-main coronary stent trial
- #19 → a hepatocyte c-fos paper that was off-topic as cited

#57 had no PMID.

### 2.4 Map

The map had 136 nodes in 10 clusters, but **no inhibitory edge used a T-bar**:
every block, neutralisation and suppression was drawn as an activating arrow.
Other problems:

- PK labels carried v1's incorrect values.
- Edges `CRP → CDAI` and `ESR → CDAI` were wrong (CDAI has no laboratory
  inflammatory-marker component apart from haematocrit).
- 6-TGN was wired to TNF transcription, which is unsupported.
- Barrier loss was drawn as an activating edge from "barrier function".

---

## 3. The v2 model

### 3.1 Structure (28 states, days)

**PK (13 states).**

| Drug | Model | Source |
|---|---|---|
| Infliximab | 2-compartment. CL 0.367 L/d × (albumin/4.1)^−1.17 × (1 + 2·ATI/(ATI+1)); V1 3.58 L, V2 1.29 L, Q 0.146 L/d | Fasanmade 2011 and 2009 |
| Antibodies to infliximab (ATI) | Titre state driven by drug presence. High-zone tolerance at high concentration; suppressed by 6-TGN (EC50 40 pmol) | — |
| Adalimumab | SC depot; F 0.64, CL 0.24 L/d, V 5.5 L | — |
| Ustekinumab | IV induction plus SC depot; F 0.79, CL 0.19 L/d, V 4.6 L | — |
| Vedolizumab | 2-compartment with linear CL 0.155 L/d plus Michaelis–Menten elimination (Vmax 0.265 mg/d, Km 0.964 µg/mL) | Rosario 2015 |
| Upadacitinib, prednisolone | Daily-average PK (1-day zero-order input) | — |
| Azathioprine | Gut → RBC 6-TGN, t½ 5 d; 2.5 mg/kg gives 6-TGN of 299 pmol/8×10⁸ RBC | — |

**Disease (15 states).** Each is normalised to 1 in the patient's untreated
active state, so that state is an exact fixed point for any phenotype:

- BAC: luminal antigen/translocation, partly ulcer-driven
- APC: activated myeloid cells
- TNF (total; free = total × (1 − anti-TNF inhibition))
- P40: IL-12/23
- IL6 (signal × remaining JAK1 activity)
- TH1, TH17 (homing via α4β7/MAdCAM-1 plus local IL-12/23-driven differentiation)
- TREG
- NEUT
- ULC: ulcer burden; SES-CD = 40 × ULC
- SYM: symptom state; CDAI = floor + (CDAI0 − floor) × SYM
- CRP, FC, ALB, HGB

**Patient phenotype.** Each virtual patient is defined by:

- WT: TNF share of injury
- W23: IL-12/23 share
- FHOME: share of effector T cells replenished by α4β7 homing
- CDAI0, functional CDAI floor, SES-CD, CRP, calprotectin, albumin, Hb
- Immunogenicity (IMM), TPMT activity, ulcer healing rate
- Placebo expectation effect
- PK clearances

The anti-TNF-failure population has a lower WT and a higher functional floor.

**Trial engine.** The virtual trials work as follows:

- Patients are enrolled if their screening CDAI is between 220 and 450.
- CDAI is measured with SD 40 and SES-CD with SD 2.
- Discontinuations unrelated to efficacy (about 10 % by week 26) are counted
  as non-responders (non-responder imputation).
- `cd_withdrawal()` re-randomises responders for ACCENT I, CHARM, IM-UNITI,
  GEMINI 2 and U-ENDURE.

### 3.2 An instability caught during the rebuild

The first v2 draft had strong TNF-autocrine and IL-12/23 → T-cell → myeloid
feedback. A structural test (`IFX induction then stop`) showed the typical
patient settling into a **second, partial-remission steady state** after
three infusions, which would be a cure. CD does not behave that way: ACCENT I
placebo-maintenance patients lost response at a median of 19 weeks.

The loop gains were lowered until no phenotype at the 2.5-SD extremes of WT,
W23, FHOME and baseline ulcer burden stays in remission after drug withdrawal
(worst residual < 1 % of baseline CDAI, tested with IFX, UST and UPA). The
changes were:

- FU 0.6 → 0.15
- WIA 0.3 → 0.05
- autocrine share KTA = 0.3
- IL-23 survival term A23 0.4

After that change, IL-12/23 was given a direct innate-injury path (ILC3/NK
IL-17, IL-22, GM-CSF). Without it, ustekinumab had no way to match
adalimumab, which SEAVUE shows it does.

### 3.3 Ten scenarios

The model file defines ten scenarios:

1. No treatment
2. Prednisolone taper
3. Azathioprine
4. Infliximab q8w
5. Infliximab + azathioprine
6. Adalimumab
7. Ustekinumab
8. Vedolizumab
9. Upadacitinib 45 → 30 mg
10. Upadacitinib 45 → 15 mg

---

## 4. Results that pass (selected)

All numbers below come from `Rscript cd_validation_check.R` with N = 1000
virtual patients per trial.

| Target | Published | Model |
|---|---|---|
| IFX terminal t½ | 12.4 d | 11.8 d |
| UST trough q8w / q12w | ≈ 3 | 3.6 |
| VDZ week-6 / q8w trough | ≈ 27 / 10–13 µg/mL | 33.0 / 10.3 |
| Targan 1997 IFX w4 remission / CR-70 | 33 % / 81 % | 39.9 / 81.7 |
| CLASSIC-I ADA 160/80 w4 remission (placebo) | 36 % (12 %) | 44.1 (12.7) |
| SONIC w26 remission combo / IFX / AZA | 56.8 / 44.4 / 30.0 % | 58.7 / 47.1 / 23.3 |
| SONIC w30 ATI+ IFX mono / combo | 14.6 / 0.9 % | 18.2 / 2.1 |
| UNITI-2 UST w8 remission | 40.2 % | 36.8 |
| GEMINI 2 VDZ w6 remission (placebo) | 14.5 % (6.8 %) | 16.7 (7.5) |
| U-EXCEL UPA w12 remission | 49.5 % | 48.1 |
| ACCENT I w30 remission IFX (held out) | 39 % | 38.5 |
| CHARM w26 / w56 remission ADA (held out) | 40 / 36 % | 42.8 / 33.6 |
| U-ENDURE w52 remission 30 / 15 mg (held out) | 47.6 / 37.3 % | 43.8 / 39.8 |
| U-EXCEED UPA w12 remission (held out) | 38.9 % | 32.6 |
| Munkholm 1994 30-day steroid remission (held out) | 48 % | 52.5 |

**Mechanistic behaviours reproduced:**

- Vedolizumab's slow onset: its week-2 CDAI fall is 22 % of infliximab's,
  because only homed effector T cells are blocked and resident cells turn
  over with t½ 14 d.
- Upadacitinib's fast CRP fall: 90 % by week 2, through IL-6/JAK1.
- Faster infliximab clearance with low albumin and with ATI.
- Azathioprine's months-long onset.
- Relapse after withdrawal of every drug.

---

## 5. Recorded misses (18)

1. **Placebo remission is under-predicted in trials with high placebo
   rates.** U-EXCEL 6.8 % vs 29.1 %, U-EXCEED 5.3 % vs 21.1 %. The model's
   placebo arm combines an expectation effect, regression to the mean and
   CDAI noise. It has no spontaneous remission and no concomitant
   corticosteroids, which the upadacitinib trials allowed.
2. **Placebo-maintenance arms are under-predicted** (2 misses): IM-UNITI
   9.8 % vs 35.9 % and GEMINI 2 8.6 % vs 21.6 %. This has the same cause as
   miss 3. The model is deliberately monostable (§3.2), so a patient never
   stays in remission off drug. Real cohorts contain patients who do.
3. **Munkholm 1994 relapse after a steroid course: 91 % vs 45 %.** Same cause
   as miss 2. A minority phenotype with self-sustaining remission would fix
   both. It was not added in this revision because it reintroduces
   bistability.
4. **Ustekinumab has the wrong time profile** (5 misses):
   - Week-6 CR-100 is too high: UNITI-2 69.7 % vs 55.5 %, UNITI-1 64.6 % vs
     33.7 %.
   - Week-44/52 remission is too low: IM-UNITI 39.6 % vs 53.1 %, SEAVUE
     39.8 % vs 65 %, and SEAVUE UST − ADA = −11 points vs +4.
   - The direct innate IL-23 path acts quickly, and the T-cell path saturates
     at a ceiling that is too low.
5. **Open-label early response is too high** (2 misses): ACCENT I 78.9 % vs
   58 %, CHARM 75.8 % vs 58 %.
6. **Endoscopy** (5 misses):
   - Upadacitinib endoscopic response is over-predicted: U-EXCEL 70.4 % vs
     45.5 %, U-EXCEED 61.2 % vs 34.6 %.
   - SONIC mucosal healing is under-predicted: combination 30.9 % vs 43.9 %,
     azathioprine 4.8 % vs 16.5 %.
   - The U-EXCEL placebo endoscopic response is 2.8 % vs 13.1 %.
   - The cause: ulcer healing has a single INF² formation law and a lognormal
     healing rate, which cannot separate "≥ 50 % fall" from "ulcer-free".
7. **GEMINI 2 week-52 vedolizumab remission: 25.3 % vs 39.0 %.**

---

## 6. Shiny app

`cd_shiny_app.R` now sources `cd_mrgsolve_model.R` instead of embedding a
copy. It has 8 tabs: patient profile, PK, immune network, clinical
endpoints, scenario comparison, biomarkers, virtual trials and about.

- **`shiny::testServer`:** all 21 outputs rendered under 6 scenario and
  setting combinations (126/126). The combinations included infliximab
  10 mg/kg q4w, added azathioprine, and the population virtual-trial tab.
- **Headless Chromium:** the app was launched in Chromium via Playwright.
  All 8 tabs displayed their plots and tables, with 0 page errors.

---

## 7. Map

`cd_qsp_model.dot` was corrected and re-rendered to SVG and to PNG at
150 dpi. It now has 154 nodes in 11 clusters.

- **Inhibition:** 30 inhibitory edges now use `arrowhead=tee`. Before this
  change there were none.
- **PK labels:** PK node and edge labels now carry v2 values. A missing
  adalimumab central compartment was added, and the ustekinumab "peripheral
  compartment" was replaced by its SC depot.
- **Edges removed or replaced:**
  - The spurious `CRP → CDAI` and `ESR → CDAI` edges were removed.
  - 6-TGN now inhibits ATI formation and acts through Rac1 → T-cell
    apoptosis, replacing the unsupported "6-TGN → TNF transcription" edge.
  - Barrier edges now read "intact barrier limits …" with a T-bar.
- **New nodes:** albumin was added, with edges inflammation ⊣ albumin and
  albumin → IFX clearance.
- **New cluster:** an "ODE states" cluster maps each of the 16 v2 states
  (15 disease states plus ATI) onto the map node it represents.
- **Layout:** `newrank=true` was needed for Graphviz 2.43 to lay out the
  cross-cluster edges.

## 8. References

`cd_references.md` was regenerated from PubMed records. It has **78
references, and 78/78 pass `scripts/validate_refs.py`**. They are grouped
into 10 sections, and each entry states what it supports in the model.

## 9. Reproduce

```bash
cd crohn-disease
Rscript cd_validation_check.R      # 79 checks, ~30 s; writes cd_validation_results.csv
Rscript cd_mrgsolve_model.R        # typical-patient table for the 10 scenarios
python3 ../scripts/validate_refs.py cd_references.md
```
