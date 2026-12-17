# Diabetic Peripheral Neuropathy (DPN) — Validation Report

| | |
|---|---|
| Model | `diabetic-peripheral-neuropathy/` (abbr `dpn`) |
| Validated | 2026-12-17 |
| Validator | Claude Code scheduled routine · `claude-opus-5-5` (Claude Opus 5.5) |
| Version before | v1.0 (2026-06-30) |
| Version after | **v1.1** |
| Verdict | **FAIL → PASS** (rebuilt; 15/16 anchors in band, 1 near-miss recorded) |
| Environment | R 4.4.x, mrgsolve 2.0.1, Graphviz 2.43, Chromium/Playwright |

---

## 1. Summary

v1.0 had never been run. It did not parse in mrgsolve; once it parsed it did
not produce a bounded solution; and the simulated subject it did produce was
not a diabetic patient but a body with no haemoglobin, no nerve fibres and no
glutathione. Every number in the v1.0 README and in the Shiny app's "untreated
baseline" was therefore unverifiable. The model has been rebuilt as v1.1,
which compiles, self-initialises, stays bounded over five years in all 13
treatment arms, and reproduces 15 of 16 published calibration anchors.

The reference list failed the PubMed check for 30 of 60 entries and has been
corrected and extended to 74 entries, all verified.

---

## 2. What was wrong with v1.0

### 2.1 It did not parse (two separate stops)

```
Error: improper annotation format
 input: drive via patch_on event
 context: parse annotated parameter block (PARAM)
```

`CAP_DOSE_FRAC` carried a two-line description inside `[ PARAM ] @annotated`.
After that was joined onto one line:

```
Error: improper annotation format
 input: /*
 context: parse annotated capture block (CAPTURE)
```

The file ended with a `/* ... */` block of example scenarios sitting inside
`[ CAPTURE ] @annotated`, which mrgsolve reads as more annotation lines.

### 2.2 Every disease compartment started at zero

`[ CMT ]` declared `HbA1c`, `GSH`, `VASA`, `NGF`, `IENFD`, `NCV`,
`DESC_TONE` and the rest, and nothing ever assigned an initial value, so
mrgsolve started them all at 0. The t = 0 "patient" had HbA1c 0 %, IENFD
0 fibres/mm, sural NCV 0 m/s, zero glutathione and zero NGF. The Shiny app
papered over this with its own `init()` list, which is why the app's
numbers and the model file's numbers could never agree.

### 2.3 Once it parsed, it diverged — ROS and GSH formed a positive loop

ROS was cleared as `kROS_clr * ROS * GSH` while GSH was consumed as
`kGSH_loss * ROS * GSH`. More ROS means less GSH, less GSH means slower ROS
clearance, so the pair runs away. The repaired-but-otherwise-unchanged v1.0
gives:

| day | ROS | GSH | NGF | IENFD (/mm) | NCV (m/s) | NRS |
|-----|-----|-----|-----|-------|------|-----|
| 0   | 0.00 | 0.00 | 0.0 | 0.00 | 0.00 | 2.69 |
| 30  | 1.27 | 0.48 | 11.6 | 4.56 | 6.50 | 9.99 |
| 100 | 12.5 | 0.077 | −18.9 | 2.46 | 14.5 | 10.0 |
| 150 | 33.4 | 0.029 | −160 | **−3470** | **−128** | 10.0 |

```
[intdy]  t = 155 illegal.  [lsoda] trouble from intdy
[mrgsolve] lsoda returned with negative istate: -3
```

Nerve growth factor went negative, intra-epidermal nerve fibre density
reached −3470 fibres/mm, sural conduction velocity −128 m/s, and the solver
aborted at day 155. Norfolk QoL was pinned at 0 and NRS at 10 from day 30
onward, so the clinical outputs carried no information at any point.

### 2.4 Defects that would have made it wrong even if it had run

| # | Defect | Consequence |
|---|--------|-------------|
| 1 | `dxdt_HbA1c = -k_HbA1c*(HbA1c - HbA1c_tgt)` with `HbA1c_tgt` 7.0 by default | **There was no untreated arm.** Every scenario, including "Untreated", drove HbA1c to the treatment target. The glycaemic-control comparison the model exists to make was impossible. |
| 2 | Example and Shiny events used `ii = 12` / `ii = 24` on a model whose time unit is days | One dose every 12 or 24 **days**. Every PK scenario was ~24-fold under-dosed; "pregabalin 300 mg BID" delivered 150 mg a fortnight. |
| 3 | `dxdt_NGF = kNGF_prod - kNGF_dec*NGF - ...` with `kNGF_prod` 1.0 and `kNGF_dec` 0.05 | NGF steady state 20, not the annotated "1 = baseline", so the IENFD regrowth term ran 20× its intended size. |
| 4 | `DLX_CL_eff = DLX_CL / DLX_CYP2D6` | **Backwards.** A poor metaboliser (0.4) got 2.5× the clearance and *less* duloxetine exposure. |
| 5 | `ALA_F_oral : 0.30` declared and never used | Oral alpha-lipoic acid was given 100 % bioavailability, erasing the IV/oral difference that separates ALADIN from NATHAN 1. |
| 6 | `(1.0 - ACEi_protect*0.0)` | The ACEi/ARB protection term was multiplied by zero — dead code with a live-looking parameter. |
| 7 | AGE cleared at 0.0008/day with formation `∝ SORB`, ROS `∝ (SORB + AGE)` | Cascade multiplied rather than saturated; AGE steady state ≈ 6× sorbitol, feeding the ROS loop above. |
| 8 | `Lidocaine_tau : 12 : "h equivalent in days"` | A 12-**day** lidocaine residence for a plaster worn 12 hours. |
| 9 | `MNSI` built as `13 - 0.9*(IENFD/IENFD0)*4 - ...` | A healthy subject scored 7.9/13 on an instrument whose normal value is near 0; the clamp at 13 then hid the error. |
| 10 | README claimed "26 ODE compartments, 8 scenarios, calibrated to DCCT/SENZA-PDN/ALADIN" | None of it had been run. |

---

## 3. What v1.1 changes

* **Parses and compiles.** Annotations are one line each; the scenario
  examples moved out of the model file into `dpn_scenarios.R`.
* **Self-initialising.** `[ MAIN ]` solves the metabolic block
  (`SORB`, `AGE`, `ROS`, `GSH`) to its fixed point for the patient's baseline
  HbA1c, derives `VASA`, `NGF` and `SCHWANN` from that, and places `IENFD`
  and `NCV` on the closed-form solution of their own ODEs after
  `DM_DURATION` years of that injury flux. There is no jump at t = 0 and no
  external init list: the app and the scenario script both rely on the model.
* **Bounded by construction.** ROS clearance is
  `kROS * ROS` toward a target divided by `(0.5 + 0.5*GSH)(1 + ALA·)`, so the
  antioxidant divisor can never fall below 0.5 and the runaway is gone.
  `VASA`, `NGF`, `SCHWANN` and `DESC_TONE` are relaxations toward bounded
  targets; `IENFD` and `NCV` relax between an explicit floor and their
  age-matched normal.
* **A real untreated arm.** `HbA1c_set` defaults to −1, meaning "hold
  baseline"; only S11/S12 set a glycaemic target.
* **Dosing in days.** QD = `ii 1`, BID = `ii 0.5`, TID = `ii 1/3`, stated at
  the top of both files.
* **PK rebuilt from the label/literature** — pregabalin V/F 40 L, CL/F
  105.6 L/d with an eGFR exponent; duloxetine V/F 1640 L, CL/F 2273 L/d with
  a lag and the CYP2D6 covariate the right way round; ALA with `F = 0.30`
  actually applied plus an effect-site compartment (its redox action outlasts
  a 30-minute plasma half-life); epalrestat V/F 25 L, CL/F 180 L/d.
* **26 → 28 compartments** (the ALA effect site is new; `SCHWANN` replaces the
  unused `kSchwann` parameter as a real state).
* **13 scenarios** in `dpn_scenarios.R`, up from 8 unrun examples, including
  dose-ranging arms for pregabalin and duloxetine and a 10 kHz SCS arm.
* **A calibration harness.** `dpn_validate()` runs the 16 anchors below on
  every load.

---

## 4. Calibration (`Rscript -e 'source("dpn_scenarios.R"); dpn_validate()'`)

| Anchor | Target | v1.1 | Source |
|---|---|---|---|
| A1 Sural NCV decline, untreated (m/s per year) | 0.4 – 0.6 | **0.46** | Dyck 1999 (PMID 10480512) |
| A2 IENFD decline, untreated (fibres/mm per year) | 0.3 – 0.9 | **0.33** | Smith 2006 (PMID 16732011) |
| A0 Baseline NRS, 10-year DPN patient | 6.0 – 7.0 | **6.50** | Freeman 2008 / Goldstein 2005 baselines |
| A3 Pregabalin 600 mg/d, 12 wk: ΔNRS | −1.3 | **−1.26** | Freeman 2008 (PMID 18356405) |
| A3b Pregabalin 300 mg/d, 12 wk: ΔNRS | −1.1 | **−1.05** | Freeman 2008 |
| A4 Duloxetine 60 mg/d, 12 wk: ΔNRS | −1.2 | **−1.17** | Goldstein 2005 (PMID 15927394) |
| A4b Duloxetine 120 mg/d, 12 wk: ΔNRS | −1.3 | **−1.32** | Goldstein 2005 (flat 60→120) |
| A5 Capsaicin 8 % patch, 12 wk: ΔNRS | −0.9 | **−0.93** | Simpson 2017 (PMID 27746370) |
| A5b 10 kHz SCS, 12 wk: ΔNRS | −3.5 to −4.5 | **−4.44** | Petersen 2021 (PMID 33818600) |
| A5c ALA 600 mg IV→PO, 12 wk: ΔNRS | −0.5 to −1.0 | **−0.95** | Ziegler 2004 meta-analysis (PMID 14984445) |
| A6 Epalrestat 3 y: NCV decline (m/s per year) | < untreated | **0.34** vs 0.46 | Hotta 2006 ADCT (PMID 16801576) |
| A7 Intensive control 3 y: % slowing of NCV decline | 50 – 60 % | **47 %** *(near-miss)* | DCCT 1993 (PMID 8366922) |
| A7b Intensive control 3 y: % slowing of IENFD decline | 50 – 60 % | **52 %** | DCCT / Callaghan 2012 |
| A8 Pregabalin Css,avg at 600 mg/d (mg/L) | 5 – 7 | **6.66** | Bockbrader 2010 (PMID 20818832) |
| A9 Duloxetine Css,avg at 60 mg/d (mg/L) | 0.02 – 0.04 | **0.0262** | Knadler 2011 (PMID 21366359) |
| A10 Foot-ulcer incidence, untreated year 1 | 4 – 7 % | **4.7 %** | Singh 2005 (PMID 15644549) |

**Recorded miss.** A7 lands at 47 % against a 50–60 % band. DCCT's 60 %
reduction came from a 1.9-point HbA1c separation in type 1 diabetes
(9.1 → 7.2); the anchor arm here separates 8.5 → 7.0, so a somewhat smaller
effect is expected, but the model is not forced onto the published figure and
the shortfall is left on the record rather than tuned away.

**Covariate directions, checked explicitly.** eGFR 90 → 45 → 15 raises
pregabalin Css from 2.84 to 7.80 to 27.8 mg/L (the dose reduction the label
requires). CYP2D6 poor / extensive / ultrarapid gives duloxetine 0.055 /
0.017 / 0.005 mg/L — the right way round, unlike v1.0.

**Boundedness.** All 13 arms simulated to 5 years, plus a severe phenotype
(HbA1c 12 %, 30 years' duration, eGFR 15, smoker, BMI 42), a mild phenotype
and a non-diabetic control: every state finite, `IENFD ≥ 0`, `NCV ≥ 0`,
`0 ≤ VASA ≤ 1`, `0 ≤ NRS ≤ 10`. The non-diabetic control holds IENFD 12,
NCV 48 and NRS 0 with no drift, and carries a 0.69 %/year foot-ulcer hazard
against the anchor patient's 4.7 %.

---

## 5. Shiny app

Rebuilt on `dpn_scenarios.R` (no hand-written init list, no day/hour dosing
bug, the scenario list shared with the model). Launched headlessly on
127.0.0.1:7788 and driven through Chromium: all 8 tabs render, 17 plots and
3 tables populate, **no `shiny-output-error` and no browser console errors**.
Tab 8 now shows the live calibration table, so a user can see what the model
is and is not calibrated against.

---

## 6. References

`python3 scripts/validate_refs.py diabetic-peripheral-neuropathy/dpn_references.md`

* Before: **30 of 60 failed.** Fabricated or unrelated PMIDs (a diabetic
  polyneuropathy review pointing at humic-acid macrophage apoptosis; a QSP
  paper pointing at crush-syndrome nitrite; the ADA Standards of Care
  pointing at testicular fine-needle aspiration), eight off-by-one PMIDs
  (Oates, Eckersley, Cameron, Üçeyler, Malik, Callaghan, Simpson, Boulton),
  one entry with no PMID at all, and several citations with no traceable
  record.
* After: **74 of 74 verified.** Each correction keeps the v1.0 PMID in a
  parenthetical note so the change is auditable. 47 entries are linked to a
  specific compartment, parameter or anchor.

---

## 7. Mechanistic map

`dpn_qsp_model.dot` renders cleanly (147 nodes, 10 clusters) and already
covers everything v1.1 simulates, including 10 kHz SCS and the topical
agents. SVG and PNG regenerated at 150 dpi; no structural edit was needed.

---

## 8. Files

| File | Status |
|---|---|
| `dpn_mrgsolve_model.R` | rebuilt (v1.1) |
| `dpn_scenarios.R` | **new** — 13 scenarios + `dpn_validate()` |
| `dpn_shiny_app.R` | rebuilt |
| `dpn_references.md` | rewritten, 74/74 verified |
| `dpn_validation_report.md` | **new** (this file) |
| `dpn_qsp_model.dot` | unchanged |
| `dpn_qsp_model.svg` / `.png` | regenerated |
| `README.md` | updated to the verified numbers |
