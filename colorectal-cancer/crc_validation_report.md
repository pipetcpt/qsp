# Colorectal Cancer QSP model — validation report

| | |
|---|---|
| **Date (UTC)** | 2026-12-16 |
| **Model** | `colorectal-cancer/` (CRC) |
| **Version before** | v1.0, 2026-06-23 |
| **Version after** | v2.0 (v1 discarded, full rebuild) |
| **Validated by** | Claude Code · `claude-opus-5-5` (Claude Opus 5.5) |
| **Environment** | R 4.3.3, mrgsolve 2.0.1, Graphviz `dot`, headless Chromium (Playwright) |
| **Verdict** | FAIL → PASS (63 of 66 checks; 3 misses recorded, all from one structural limitation) |

Reproduce with:

```bash
Rscript colorectal-cancer/crc_mrgsolve_model.R     # 10 deterministic scenarios
Rscript colorectal-cancer/crc_validation.R         # 66 checks, N = 600 virtual subjects
Rscript colorectal-cancer/crc_shiny_test.R         # 32 Shiny checks
python3 scripts/validate_refs.py colorectal-cancer/crc_references.md
```

---

## 1. What was wrong with v1

### 1.1 The model had never been run

`mcode()` refused to build the model object at all. Two independent errors:

```
invalid class "mrgmod" object: 1: Duplicated model names: FU1 FU2 FU_ic OX1 ...
invalid class "mrgmod" object: 2: compartment should not be in $CAPTURE: EGFR_occ,PD1_occ,...
```

The file declared every compartment twice, once in `$CMT` and again in `$INIT`, and then
listed five compartments in `$CAPTURE`. Neither the author nor any later session had
executed the file; everything downstream of line 326 was unexercised.

### 1.2 With those two errors patched, the model produced nonsense

The scenario block then failed again — `as_data_set()` was applied to plain data frames, a
5-FU bolus was given `rate = -2` with no `D_FU1` parameter, and the untreated arm was built
from an `evid = 0` record. After patching all of that too, the model ran and gave:

| Arm | v1 result | Reality |
|---|---|---|
| No treatment | RECIST progression at **day 6**; SLD 35 → 93.5 mm in 100 days | untreated mCRC progresses over months |
| FOLFIRI, FOLFIRI + cetuximab, FOLFIRI + bevacizumab | **NaN within 24 h** — every irinotecan-containing arm | — |
| FOLFOX | best response −30.7 % | plausible by luck |
| CEA, untreated | fell 10 → 5.8 ng/mL by day 7 while the tumour nearly doubled | CEA rises with burden |

So of seven scenarios, three produced NaN, one was meaningless and the untreated control
reached carrying capacity in about a month.

### 1.3 Root causes in the equations

| # | Defect | Consequence |
|---|---|---|
| 1 | `dxdt_SN38 = ... - CL_SN38 * SN38` — a clearance in L/h multiplying an **amount** | SN-38 elimination rate of 4 h⁻¹; the state then entered `pow(x, 1.3)` and went non-finite. This is what produced the NaN. |
| 2 | SN-38 amount (mg) compared against `IC50_SN38 = 0.015` µg/mL | effect term was off by roughly the volume of distribution |
| 3 | `CL_BEV = 0.197`, `CL_CTX = 0.384`, `CL_PEM = 0.214` entered as **L/h** from sources reporting **L/day** | all three monoclonal antibodies cleared ~24× too fast; none accumulated |
| 4 | `VEGF0 = 1.25` nM | free plasma VEGF is ~1.5 **pM**; off by a factor of ~800 |
| 5 | Bevacizumab binding subtracted an **amount** from `BEV1` while adding a **concentration** to `BEV_VEGF` | the TMDD block did not conserve anything |
| 6 | Oxaliplatin lost mass to `Q_OX` with no peripheral compartment to receive it | `V2_OX` declared and never used; effective clearance silently 48 % high |
| 7 | `dxdt_FU1` removed `Kic_FU * FU1` (amount) while `dxdt_FU_ic` gained `Kic_FU * Cp_FU` (concentration) | 5-FU mass vanished |
| 8 | `dxdt_CEA = kin_CEA0 * Ttot_norm - kout_CEA * CEA` with `kin_CEA0 = kout_CEA` | steady state 1 ng/mL against an initial value of 10, so CEA crashed regardless of the tumour |
| 9 | `BEV_TGI` added to **`kill_s`** | anti-VEGF modelled as a cytotoxic. It also gave the *untreated* arm a standing kill of 0.145 × `k_kill_s`, because the baseline VEGF term is non-zero with no drug present. |
| 10 | `kg_s = 0.008 h⁻¹` | tumour doubling time 3.6 days |
| 11 | The growth-rate expression was written out twice, in `$MAIN` and in `$ODE` | the two copies could drift apart |

### 1.4 References

The v1 reference file carried **no PubMed links at all** — 0 of 40 entries. Two entries
(39 and 40, "Würth R, et al. *NPJ Syst Biol Appl* 2023" and "Miao X, et al.
*J Pharmacokinet Pharmacodyn* 2022") have no PubMed record and appear to be fabricated.
Several others carried the wrong volume or year (for example the Gamelin 5-FU dose-adjustment
trial is cited as *J Clin Oncol* 1998;16(8):2895 but the randomised trial being described is
the 2008 paper, PMID 18445839).

### 1.5 Shiny app

The app kept a **second, abridged copy of the model** inline, so the dashboard and the model
file were free to disagree — and did. Five inputs (BRAF, PIK3CA, CMS subtype, ECOG, stage)
were wired to nothing.

---

## 2. What v2 is

A 29-state model of metastatic colorectal cancer, in hours and milligrams, with the growth
constant derived once in `$GLOBAL` and shared.

```
PK  (18)  5-FU ×3, oxaliplatin ×3, irinotecan/SN-38 ×4,
          bevacizumab ×2 + free VEGF + complex, cetuximab ×2, pembrolizumab ×2
PD  (11)  sensitive and resistant tumour, perfusion, CD8 effectors, CEA, ctDNA,
          and a 5-compartment Friberg myelosuppression chain
```

### 2.1 The four modelling decisions that the data force

1. **Bevacizumab is cytostatic, not cytotoxic.** It lowers the growth rate through a
   perfusion state with a VEGF-independent floor; it never enters the kill term. NO16966
   improved PFS (9.4 vs 8.0 months) with *no* improvement in response rate (47 vs 49 %),
   which a cytotoxic mechanism cannot reproduce.
2. **Cetuximab is gated on RAS/BRAF.** In mutant disease the arm is numerically identical to
   FOLFIRI alone (check F1: relative difference < 1e-6).
3. **Pembrolizumab is gated on antigenicity, not on a flag.** Killing efficiency scales with
   antigenicity as well as effector number, so the MSS null (ORR 0 %) is a property of the
   equations rather than an `if` statement in the interface.
4. **Endpoints come from a virtual population, not from one curve.** ORR and median PFS are
   read off 600 subjects under RECIST 1.1 with 8-weekly scans and a ±7-day window.

### 2.2 Baseline consistency

The untreated baseline is an exact fixed point by construction. `TEFF` is initialised at the
analytic solution of its own steady state, the baseline immune kill is computed from that and
added back into the gross growth rate, and `CTDNA` is initialised at the fixed point of the
baseline death flux. Untreated SLD, CEA, ANC and perfusion are therefore stationary to
machine precision at t = 0 (checks C1–C5).

---

## 3. Results

### 3.1 Check summary — 63 PASS, 3 recorded misses, of 66

| Group | Checks | Result |
|---|---|---|
| A. Structure | 3 | 3 PASS |
| B. Pharmacokinetics | 14 | 14 PASS |
| C. Baseline and conservation | 9 | 9 PASS |
| D. Virtual-population trial endpoints | 20 | 17 PASS, 3 miss |
| E. Haematological toxicity | 6 | 6 PASS |
| F. Mechanistic consistency | 11 | 11 PASS |
| G. Numerical robustness | 3 | 3 PASS |

### 3.2 Pharmacokinetics

| Analyte | Model | Literature | Source |
|---|---|---|---|
| 5-FU Css, 2400 mg/m² over 46 h | 0.53 mg/L | 0.3–0.8 | PMID 18445839, 42283826 |
| 5-FU AUC per infusion | 26.2 mg·h/L | 15–40 | PMID 18445839 |
| Oxaliplatin Pt-UF Cmax | 1.67 mg/L | 0.8–1.8 | PMID 10778943 |
| Irinotecan Cmax | 2.94 mg/L | 1.5–5 | PMID 11489791 |
| SN-38 Cmax | 17.7 ng/mL | 15–60 | PMID 11489791 |
| SN-38 AUC, 14 d | 623 ng·h/mL | 250–800 | PMID 11489791 |
| SN-38 AUC ratio, UGT1A1*28/*28 | 1.61 | 1.2–1.8 | PMID 15007088 |
| Bevacizumab trough | 83 µg/mL | 60–130 | PMID 18205003 |
| Bevacizumab t½ | 20.0 d | 15–25 | PMID 18205003 |
| Cetuximab trough | 79 µg/mL | 40–100 | PMID 17065274 |
| Pembrolizumab trough | 28.7 µg/mL | 15–40 | PMID 27863186 |
| Minimum PD-1 occupancy | 0.9998 | > 0.95 | PMID 25977344 |
| Free VEGF baseline | 1.5 pM | 1–3 | PMID 11157038 |
| Free VEGF on bevacizumab | 0.87 % of baseline | < 5 % | PMID 11157038 |

### 3.3 Trial endpoints, 600 virtual subjects per arm

| Arm | ORR model / trial | Median PFS model / trial | Trial |
|---|---|---|---|
| mFOLFOX6 | 44.5 % / 49 % | 9.3 / 8.0 mo | NO16966, PMID 18421054 |
| FOLFIRI | 35.8 % / 39.7 % | 9.3 / 8.4 mo | CRYSTAL, PMID 19339720 |
| mFOLFOX6 + bevacizumab | 50.3 % / 47 % | 10.8 / 9.4 mo | NO16966 |
| FOLFIRI + cetuximab, RAS wild type | 51.2 % / 57.3 % | 11.0 / 9.9 mo | CRYSTAL, PMID 21502544 |
| FOLFIRI + cetuximab, RAS mutant | 35.8 % (= FOLFIRI) | 9.3 (= FOLFIRI) | PMID 18316791, 24024839 |
| FOLFOXIRI + bevacizumab | 69.2 % / 65 % | 11.0 / 12.1 mo | TRIBE, PMID 25337750 |
| Pembrolizumab, MSI-H | 37.5 % / 43.8 % | 20.2 / 16.5 mo | KEYNOTE-177, PMID 33264544 |
| Pembrolizumab, MSS | 0 % / 0 % | 3.9 mo | PMID 26028255 |
| Untreated | 0 % | 3.7 mo | PMID 7683942 |
| Regorafenib, refractory | 0 % / 1.0 % | 2.0 / 1.9 mo | CORRECT, PMID 23177514 |

Bevacizumab adds **+5.8 percentage points** of ORR (trial: −2) and **+1.5 months** of PFS
(trial: +1.4). Cetuximab in RAS-mutant disease changes the response rate by **0.0** points.

### 3.4 Haematological toxicity

| Arm | Grade 3/4 neutropenia, model / trial |
|---|---|
| mFOLFOX6 | 31.5 % / 41 % (MOSAIC, PMID 15175436) |
| FOLFIRI | 16.8 % / 24–31 % (CRYSTAL) |
| FOLFOXIRI + bevacizumab | 62.0 % / 50 % (TRIBE) |
| Pembrolizumab | 0 % / 0 % |

The neutrophil nadir falls 10–11 days after a cycle and recovers before the next, as the
Friberg transit model requires (checks E5, E6).

### 3.5 Numerical robustness

Changing the output grid from 24 h to 6 h moves SLD by at most 2.4e-9 relative; tightening
the solver from the defaults to `rtol = 1e-10, atol = 1e-14` moves it by at most 2.5e-9.
A 5-year untreated run stays finite and below the carrying capacity.

### 3.6 References

**66 of 66 PMIDs verified** against PubMed E-utilities (v1: 0 of 40, with 2 fabricated).
Citation text was generated from the PubMed records themselves.

### 3.7 Shiny app

Rewritten with 8 tabs, sourcing `crc_mrgsolve_model.R` instead of duplicating it.
`crc_shiny_test.R`: **32 of 32 checks pass** — all 29 outputs render under
`shiny::testServer`, both molecular gates behave correctly through the interface, and the
app serves 34,811 bytes of HTML when launched. Viewed in headless Chromium: no console
errors.

One real bug was caught by the test: `req()` inside the server resolved to
`mrgsolve::req`, not `shiny::req`, because the sourced model file attaches mrgsolve after
shiny. Three outputs failed until it was qualified.

### 3.8 Mechanistic map

191 nodes in 15 clusters (v1: 175 in 12). Changes:

- `OS_end -> PFS_end` labelled "PFS predicts OS" pointed the wrong way; reversed.
- 22 inhibitory edges now carry a blunt head (`arrowhead=tee`) and the inhibitory colour
  consistently; v1 marked some inhibitions green and some red.
- Bevacizumab Cmax label corrected from "~200 µg/mL" to ~120, pembrolizumab PD-1 Kd from
  "~0.4 nM" to 27 pM, bevacizumab VEGF Kd to 0.5 nM — all now agreeing with the ODE model.
- Three clusters added so that every ODE state appears on the map: tumour perfusion,
  the Friberg myelosuppression chain, and the sensitive/resistant tumour populations.

Re-rendered to SVG and 150 dpi PNG.

---

## 4. Recorded misses

All three come from the **same structural limitation**: this is a lesion-sum model. RECIST
progression in trials is frequently driven by *new lesions* and non-target progression, which
a model of one diameter sum cannot produce.

| # | Check | Model | Target | Why |
|---|---|---|---|---|
| M1 | D2 — FOLFOX median PFS | 9.32 mo | 6.8–9.2 (NO16966 8.0) | The model progresses only when the lesion sum regrows past its nadir, so absolute PFS runs about 1.3 months long. The *increment* from bevacizumab (+1.5 vs +1.4 observed) is right. |
| M2 | D5 — FOLFOX + bevacizumab median PFS | 10.82 mo | 8.5–10.8 (NO16966 9.4) | Same offset as M1, carried through. Over the stated band by 0.02 months. |
| M3 | D15 — pembrolizumab, MSI-H, progression as best response | 0.7 % | 20–45 (KEYNOTE-177 29.4 %) | A patient scores PD as best response only if the diameter sum rises ≥20 % by the first 8-week scan, which needs a doubling time under about 75 days. In trials most early PD is new lesions. |

A related consequence, now within tolerance but worth stating: in this model any mechanism
that delays lesion-sum progression also deepens lesion-sum response, so reproducing
bevacizumab's "PFS gain with no ORR gain" exactly is not possible. `VFLOOR` was set to 0.88
as the compromise that keeps both the ORR delta (+5.8 pp) and the PFS gain (+1.5 mo) inside
their bands.

Adding a new-lesion hazard would address all three. That is a scope decision rather than a
defect, and is left for a future revision.

---

## 5. Files changed

| File | Change |
|---|---|
| `crc_mrgsolve_model.R` | rewritten; v1 discarded. 29 states, 10 scenarios, virtual population, RECIST helper |
| `crc_validation.R` | new; 66 checks |
| `crc_validation_output.txt`, `crc_validation_results.csv`, `crc_vpop_endpoints.csv`, `crc_scenario_summary.csv` | new; run outputs |
| `crc_shiny_app.R` | rewritten; 8 tabs, sources the model file |
| `crc_shiny_test.R` | new; 32 checks |
| `crc_references.md` | rewritten; 0/40 → 66/66 verified PMIDs |
| `crc_qsp_model.dot`, `.svg`, `.png` | direction fix, inhibition semantics, label corrections, 3 new clusters, re-rendered |
| `README.md` | rewritten for v2 |
