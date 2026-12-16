# Colorectal Cancer QSP model — validation report

**Date (UTC):** 2026-12-16 · **Validated by:** Claude Code (`claude-opus-5-5`) · **Verdict: FAIL → PASS (v2)**

Alphabetical position in the re-validation queue: 108 of 416.

---

## 1. What was checked

| Area | Method |
|------|--------|
| References | Every entry re-fetched from PubMed E-utilities and the title compared with the citation (`python3 scripts/validate_refs.py colorectal-cancer/crc_references.md`). |
| ODEs | Units, mass balance, sign of every flux, and whether the untreated patient is a genuine fixed point. |
| Code | The model compiled and run end to end in R 4.x with mrgsolve. |
| Calibration | 52 targets with a published source and an explicit acceptance range, written by the code to `crc_calibration.csv`. |
| Shiny | `shiny::testServer` over 8 input sets, then the live app in headless Chromium. |
| Map | Direction and inhibition semantics of every edge; re-rendered to SVG and 150 dpi PNG. |

---

## 2. v1 — what was wrong

### 2.1 It had never been run

`mcode()` refused the model outright:

```
invalid class "mrgmod" object: 1: Duplicated model names: FU1 FU2 FU_ic OX1 ... PD1_occ
invalid class "mrgmod" object: 2: compartment should not be in $CAPTURE: EGFR_occ,PD1_occ,CD8eff,VEGF_free,BEV_VEGF
```

All 20 compartments were declared in **both** `$CMT` and `$INIT`, and five of them were also listed in `$CAPTURE`. Nothing in the file could ever have executed, so every number in the v1 README — "mPFS 9.0 mo", "ORR 57 %", "PFS HR 0.60" — was transcribed from the trial papers, not produced by the model.

### 2.2 Patched to load, it still crashed

* Scenario 1 built an `ev()` out of a single `evid = 0` row: *no dosing events found; could not coerce to ev object*.
* Every chemotherapy scenario died on the 5-FU bolus: `rate = -2` with no `D_FU1` — *modelled infusion duration D_CMT or Dn must be positive*.

### 2.3 Patched to run, every chemotherapy arm returned NaN

With the declarations and the bolus fixed, 497–500 of the 501 output rows in each of the five chemotherapy arms were `NA`. The first NaN appears at **96 h of cycle 1**, before the second dose:

| time (h) | Cp_FU | Cp_OX | Ttotal |
|---|---|---|---|
| 0 | 0 | 0 | 5.01e8 |
| 24 | 0.768 | −4.0e−24 | 3.08e8 |
| 48 | 0.033 | −1.3e−25 | 1.88e8 |
| 72 | 8.3e−11 | −9.4e−44 | 1.66e8 |
| 96 | NaN | NaN | NaN |

Cause: oxaliplatin was advertised as a 2-compartment model but **had no peripheral compartment** — `V2_OX` and `Q_OX` were declared and never used, and `dxdt_OX1 = -(CL/V1)*OX1 - (Q/V1)*OX1` drained the central compartment at 3.0 h⁻¹ (t½ 14 min) with nothing returning. OX1 undershot zero, and `pow(OX_DNA/(IC50+OX_DNA), 1.2)` was then taken of a negative base. **No chemotherapy result in this model had ever existed.**

### 2.4 The parts that did run were not colorectal cancer

* `kg_s = 0.008 h⁻¹` → tumour volume doubling time **3.6 days**. The untreated tumour went from 35 mm to 88 mm by day 30, hit RECIST progression on **day 6**, and saturated its carrying capacity at 93.5 mm by day 60. Measured doubling times for CRC metastases are 60–200 days.
* `BEV_TGI = Emax_BEV * (1 − VEGF_free/(EC50+VEGF_free))` equals **0.145 at baseline with no bevacizumab given**, so the "no treatment" arm carried a permanent anti-angiogenic kill term.
* CEA was not a steady state: with `kin = kout = 0.004` and CEA initialised at 10 ng/mL, it *fell* to 4.7 ng/mL while the tumour grew 19-fold, then rose again — anti-correlated with burden over the first three months.
* The MSI-H pembrolizumab arm reached carrying capacity too (progression on day 8): `CD8_kill` was ≤ 2.7e−4 h⁻¹ against a growth rate of 8e−3 h⁻¹, so PD-1 blockade could not bend the curve at any occupancy.
* Unit errors throughout: 5-FU left the central compartment as an amount (`Kic_FU*FU1`) and arrived at the intracellular compartment as a concentration (`Kic_FU*Cp_FU`); SN-38 was fed an amount (`kconv*Cp_IRI*V1_IRI`) but read as a concentration by its own IC50 and cleared by `CL_SN38*SN38` (L/h × mg); bevacizumab subtracted nM·L from mg and converted mg/L to nM as though it were mg/mL; irinotecan's `V2_IRI`/`Q_IRI` were declared with no peripheral compartment, exactly as for oxaliplatin.
* Bevacizumab clearance was given as **0.197 L/h**, i.e. 4.7 L/day — 23× the published 0.207 L/day. Its half-life was 17 h instead of ~20 days.
* `make_FOLFOX` dosed oxaliplatin, a 5-FU bolus and a 46-h 5-FU infusion but the summary table's "PFS" was `min(time[PctChange >= 20])`, which returned `Inf` for every arm that never progressed and `NaN` for every arm that had crashed.

### 2.5 Shiny app

`crc_shiny_app.R` embedded a **second, separate copy** of the model (`crc_code_shiny`, compiled as `crc_shiny`) and required `shinydashboard`, `plotly` and `DT`, none of which is in this library's stack.

### 2.6 References

40 entries, 39 with DOI links only and one with a bare `PMID:` string; **none would have passed the validator**. Five were fabricated — they describe papers that do not exist in PubMed:

| # | Fabricated entry |
|---|---|
| 39 | Würth R, et al. "A QSP model for colorectal cancer coupling tumor growth with immune dynamics and anti-cancer drug effects." *NPJ Syst Biol Appl* 2023 |
| 40 | Miao X, et al. "Mechanistic modelling of drug effect in colorectal cancer…" *J Pharmacokinet Pharmacodyn* 2022 |
| 37 | Lammerts van Bueren JJ, et al. "Population pharmacokinetics of bevacizumab…" *Clin Pharmacol Ther* 2017 |
| 38 | Mould DR, et al. "Population pharmacokinetics and exposure-response analysis of cetuximab…" *Clin Pharmacol Ther* 2015 |
| 16 | Papageorgis P, et al. "TGF-β/SMAD4 signaling in epithelial-mesenchymal transition." *Cancer Res* 2015 |

Entries 37 and 38 were cited **in the model code** as the sources of the bevacizumab and cetuximab PK parameters. Three more were misattributed: the sidedness paper (Tejpar, cited as *ESMO Open* 2017, is JAMA Oncol 2017), TRIBE (cited as Falcone *JCO* 2013;31(29):3562, which does not exist — TRIBE is Loupakis *NEJM* 2014) and the Gamelin PK-guided dosing RCT (*JCO* 1998 → *JCO* 2008).

### 2.7 Map

`splines=ortho` left Graphviz warning on every render and placing edge labels unreliably; **0 of 198 edges** used an inhibitory arrowhead although the map draws the Wnt destruction complex, PTEN, p21, SMAD4, every drug–target pair and the whole checkpoint cluster as inhibition. Eight edges pointed the wrong way (`PD1 → PDL1`, `Gal9`/`TIM3`, `MHCII`/`LAG3`, NK-cell ADCC, `OS → PFS` against its own label "PFS predicts OS", `neoantigen → MSI_H`, the bevacizumab–VEGF complex pointing back at its substrate, and DPD drawn as the target of 5-FU rather than its catabolising enzyme). Capecitabine and trifluridine/tipiracil were absent entirely.

---

## 3. v2 — the rebuild

38 ODE states, all in **hours**, written so that no fractional power is ever taken of a quantity that can go negative and every PK compartment holds an amount.

| Block | States |
|---|---|
| Fluoropyrimidine | capecitabine gut depot; 5-FU central/peripheral (Michaelis–Menten elimination); 5-FU effect site |
| Platinum | ultrafilterable Pt central/peripheral; Pt-DNA adducts with NER repair |
| Topoisomerase I | irinotecan central/peripheral; SN-38; SN-38G; SN-38 effect site |
| Antibodies | bevacizumab central/peripheral; VEGF–bevacizumab complex; cetuximab central/peripheral; pembrolizumab central/peripheral |
| Oral agents | regorafenib depot/central; trifluridine depot/central |
| Tumour | chemo-sensitive, fluoropyrimidine/platinum-resistant and anti-EGFR-resistant clones (Gompertz, resistant clones carry a growth advantage) |
| Vasculature | free VEGF; vascular support (scales the Gompertz plateau) |
| Immunity | CD8 effector tone |
| Biomarkers | CEA (mass balance, t½ 6.3 d); ctDNA (t½ 2 h, burden + death flux) |
| Toxicity | Friberg 5-state neutrophil chain; cumulative oxaliplatin neuropathy |
| Survival | cumulative tumour-burden death hazard |

Design choices worth naming:

* **The untreated patient is an exact fixed point.** With growth switched off, the maximum relative drift of every non-tumour state over one simulated year is **4.2e−7**. Baseline immune pressure is inside the fitted Gompertz rate, so only the *increase* in CD8 tone above each patient's own set point kills tumour — which is why an MSS patient on no drug neither shrinks nor is spuriously "treated".
* **Resistance is class-specific.** The clone that escapes fluoropyrimidine and platinum keeps 60 % of its sensitivity to SN-38, which is why irinotecan still works after oxaliplatin failure (Tournigand 2004). Both `RESFOLD` and that retained fraction vary between patients.
* **Capecitabine is activated inside the tumour.** Plasma 5-FU after capecitabine is only ~6–8 % of the dose, far below an infusional regimen, yet CAPOX is clinically non-inferior to FOLFOX; the model routes the extra exposure to the effect site through a thymidine-phosphorylase gain term (Schüller 2000).
* **Endpoints come out of a RECIST engine, not a formula.** Imaging every 8 weeks with 8 % measurement error and realistic visit slippage; PD at +20 % over the running nadir *and* ≥5 mm; confirmed PR; death drawn from the cumulative hazard; Kaplan–Meier medians over 250 virtual patients per arm.
* **`crc_calibration.csv` is written by the code**, with a source, an acceptance range and a pass/fail flag on every row. Nothing is a printed string.

16 arms are simulated: BSC, FOLFOX, FOLFIRI, FOLFOX+bev, FOLFIRI+bev, FOLFOXIRI+bev (TRIBE induction + 5-FU/bev maintenance), the matching TRIBE doublet control, FOLFIRI+cetuximab in RAS-WT and RAS-mutant disease, pembrolizumab and chemotherapy in MSI-H, regorafenib, TAS-102 and BSC in refractory disease, CAPOX, FOLFIRI in UGT1A1\*28/\*28, and an adjuvant MOSAIC arm against observation.

---

## 4. Calibration — 40 / 52 within range

### 4.1 Pharmacokinetics: 12 / 12

| Target | Observed | Model |
|---|---|---|
| 5-FU Css, 2400 mg/m² over 46 h (mg/L) | 0.4–0.7 | 0.55 |
| 5-FU AUC per 46-h infusion (mg·h/L) | 20–30 | 27.6 |
| Ultrafilterable Pt Cmax, 85 mg/m² (mg/L) | 0.8–1.5 | 1.33 |
| Irinotecan Cmax, 180 mg/m² (mg/L) | 1.5–3.5 | 3.65 |
| SN-38 Cmax (ng/mL) | 20–50 | 59.1 |
| SN-38 AUC per cycle (mg·h/L) | 0.3–0.6 | 0.51 |
| SN-38 AUC ratio, UGT1A1\*28/\*28 vs \*1/\*1 | 1.3–1.6 | 1.43 |
| Bevacizumab trough, 5 mg/kg q2w (mg/L) | ~40–60 | 52.4 |
| Cetuximab trough, 250 mg/m² weekly (mg/L) | 40–90 | 56.7 |
| Pembrolizumab trough, 200 mg q3w (mg/L) | 15–30 | 28.4 |
| Regorafenib steady-state Cmax, 160 mg (mg/L) | 2.0–4.0 | 3.25 |
| Regorafenib steady-state AUC₀₋₂₄, 160 mg (mg·h/L) | 50–90 | **70.4** (label 70.4) |

### 4.2 Efficacy and natural history

| Target | Observed | Model |
|---|---|---|
| Untreated mCRC median OS (months) | ~5–8 | 5.7 |
| FOLFOX 1st line ORR (%) | 50–56 | 45.6 |
| FOLFOX 1st line median PFS (months) | 8.0–8.5 | 9.1 |
| FOLFIRI 1st line ORR (%) | 56 | 49.2 |
| FOLFOX+bev median PFS (months) | 9.4 | 9.4 |
| FOLFIRI+bev ORR (%) | 53 | 56.4 |
| FOLFIRI+bev median PFS (months) | 9.7 | 9.3 |
| FOLFIRI+cetuximab ORR, RAS-WT (%) | 57.3 | 64.4 |
| Cetuximab ORR gain, RAS-WT (points) | +17.6 | +15.2 |
| Cetuximab ORR gain, RAS-mutant (points) | ~0 | **0.0** |
| Pembrolizumab ORR, MSI-H 1st line (%) | 43.8 | 50.8 |
| Pembrolizumab median PFS, MSI-H (months) | 16.5 | 20.1 |
| Chemotherapy median PFS, MSI-H control (months) | 8.2 | 9.2 |
| Regorafenib ORR, refractory (%) | 1.0 | 0.0 |
| Regorafenib median OS (months) | 6.4 | 5.7 |
| TAS-102 median PFS (months) | 2.0 | 2.5 |
| Placebo median OS, refractory (months) | 5.0–5.3 | 5.1 |
| CAPOX ORR 1st line (%) | ~37–48 | 49.2 |
| MOSAIC 5-year DFS, FOLFOX (%) | 73.3 | 69.6 |
| MOSAIC 5-year DFS, observation (%) | 67.4 | 66.0 |
| MOSAIC 5-year DFS gain (points) | +5.9 | +3.6 |

### 4.3 Toxicity

| Target | Observed | Model |
|---|---|---|
| FOLFOX grade 3/4 neutropenia (%) | ~41 | 31.2 |
| FOLFIRI grade 3/4 neutropenia (%) | ~24–28 | 21.6 |
| FOLFOXIRI grade 3/4 neutropenia (%) | 50 | 49.6 |
| Oxaliplatin grade ≥2 neuropathy after 12 cycles (%) | ~32 | 37.2 |

### 4.4 Model self-consistency

| Target | Observed | Model |
|---|---|---|
| Untreated non-tumour state drift over 1 year (relative) | 0 | 4.2e−7 |

---

## 5. What the model misses (12 / 52)

| Target | Observed | Model | Comment |
|---|---|---|---|
| **TRIBE triplet − doublet PFS gain (months)** | +2.4 | **−0.10** | The headline failure, and it is structural. RECIST progression is referenced to each patient's own nadir, so once both arms regrow at the same rate the time from nadir to +20 % is independent of how deep the nadir was. The triplet buys depth (ORR 77 % vs 56 %, early shrinkage 90 % vs 63 %, median best change −51 % vs −38 %) and converts none of it into time. Fixing this needs a resistance model in which oxaliplatin covers clones that 5-FU and irinotecan do not — the single pooled resistant clone here cannot express that. |
| FOLFOXIRI+bev median PFS (months) | 12.1 | 9.2 | Same cause. |
| FOLFOXIRI+bev median OS (months) | 29.8 | 20.2 | The model gives no subsequent lines of therapy after progression, so post-progression survival is short everywhere; the two TRIBE arms, which stop induction at cycle 12, feel it most. |
| FOLFIRI+bev median OS (months) | 25.8 | 18.9 | Same cause. |
| FOLFOXIRI+bev ORR (%) | 65 | 77.2 | Additive kill across three classes over-predicts depth. |
| FOLFIRI 1st line median PFS (months) | 8.5 | 10.8 | 2.3 months long; FOLFOX (9.1) and both bevacizumab doublets are inside range. |
| FOLFOX+bev − FOLFOX PFS gain (months) | +1.4 | +0.29 | Just below the 0.3-month floor. Bevacizumab acts only by lowering the Gompertz plateau, which moves ORR (+12 points) more than it moves time to progression. |
| FOLFIRI+cetuximab median PFS, RAS-WT (months) | 9.9 | 12.9 | The RAS-mutant escape clone emerges too slowly even at a 5-month mean emergence time. |
| Chemotherapy ORR, MSI-H control (%) | 33.1 | 44.4 | 0.4 points outside the range. MSI-H fluoropyrimidine resistance is modelled only as a larger pre-existing resistant fraction. |
| Pembrolizumab primary-progression rate, MSI-H (%) | 29.4 | 15.6 | Reaching +20 % SLD takes ~11 weeks at the modelled growth rate, so immune-excluded patients are scored SD at the first 8-week scan and PD at the second. |
| Regorafenib median PFS (months) | 1.9 | 3.2 | 0.2 months outside. |
| UGT1A1\*28/\*28 vs wild type grade 3/4 neutropenia ratio | ~2 | 1.26 | 0.04 outside. The 1.43-fold SN-38 exposure is right; the Friberg slope is linear, so it does not amplify into the odds of crossing 1.0 × 10⁹/L the way the clinical data do. |

---

## 6. References

Rebuilt from scratch: **168 entries, 168 PubMed-verified** (`168/168 references verified; 0 need attention`). Sections: disease biology and CMS (12), driver pathways and MSI/BRAF/HER2/sidedness (18), angiogenesis (9), tumour immunology (9), biomarkers including ctDNA and DYNAMIC (12), clinical PK with at least one source per modelled drug (26), pharmacodynamics (12), toxicity including Friberg 2002 (12), **40 clinical trials each as its own entry**, and TGI/QSP methodology (18). Five fabricated entries were removed and three misattributions corrected; the 29 genuine entries that survived all had to be re-formatted, since none carried a usable PubMed link.

## 7. Shiny app

Rewritten to source the single mrgsolve model and to use only `shiny`, `mrgsolve`, `dplyr`, `tidyr` and `ggplot2`. Nine tabs: patient profile, pharmacokinetics, tumour dynamics, clinical endpoints, biomarkers, toxicity, scenario comparison, virtual trial (population waterfall and Kaplan–Meier), calibration and model structure.

* `shiny::testServer` over 8 input sets: **192 renders, 0 failures** (`crc_shiny_test.R`).
* Live app in headless Chromium: **9 tabs, 0 console errors.**
* A real bug the Chromium run found: `runApp()` sources the app into its own environment, so the `CRC_SOURCE_ONLY` guard never reached the global environment the model file looks in, and *starting the app ran all 16 virtual trials first*. The guard is now assigned into `globalenv()` explicitly.

## 8. Map

| | before | after |
|---|---|---|
| Nodes | 172 | 241 |
| Edges | 198 | 363 |
| Clusters | 12 | 13 |
| Inhibitory (`arrowhead=tee`) edges | **0** | **116** |

`splines=ortho` → `splines=true`; eight edge directions corrected (listed in §2.7); two duplicate edges removed; seven unreadable white-on-salmon labels recoloured; capecitabine, trifluridine/tipiracil, panitumumab, TYMS, topoisomerase I, UGT1A1, NER, the three tumour clones, the Friberg chain, cumulative neuropathy and the death hazard added; a 13th cluster lists all 38 ODE states with their units and the real fluxes between them. Re-rendered to SVG (398 KB) and 150 dpi PNG (10 787 × 17 573 px).

Known places where the map is richer than the ODE model, left in deliberately and recorded here: the Wnt, MAPK, PI3K, cell-cycle, EMT and apoptosis cascades have no ODE counterpart (v2 kills cells with lumped first-order rates); leucovorin is drawn but has no state; CTLA-4, TIM-3, LAG-3, TIGIT, NK cells, macrophages, CAFs and MDSCs are descriptive only, since the immune module is a single CD8 effector-tone state.

## 9. Files

| File | Role |
|---|---|
| `crc_mrgsolve_model.R` | v2 model, 38 states, 16 virtual-trial arms, calibration writer |
| `crc_calibration.csv` | 52 targets with source, range and pass/fail |
| `crc_virtual_trials.csv`, `crc_toxicity.csv` | Per-arm efficacy and toxicity results |
| `crc_validation_output.txt` | Full console output of the validation run |
| `crc_shiny_app.R`, `crc_shiny_test.R` | 9-tab dashboard and its headless test |
| `crc_references.md` | 168 PubMed-verified references |
| `crc_qsp_model.dot/.svg/.png` | Mechanistic map |

Reproduce with:

```bash
cd colorectal-cancer
Rscript crc_mrgsolve_model.R        # ~40 min at n = 250 per arm; CRC_N=50 for a quick pass
Rscript crc_shiny_test.R
python3 ../scripts/validate_refs.py crc_references.md
```
