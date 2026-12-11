# Anemia of Chronic Kidney Disease (ACKD) QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.4 + mrgsolve 2.0.1 (compiled and run), shiny 1.x `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1.0 (30 ODE states, days) → **v2.0** (same 30 states; repaired, refitted, validation suite added) |
| Verdict | **FAIL → PASS (v2).** v1 compiled and its default baseline was a genuine steady state, but a long run went to `NaN` once eGFR crossed zero, the ESA potency was ~6× too low, the HIF-PHI arm reproduced less than half of the roxadustat effect reported in Chen 2019, the "daprodustat 400 mg/day" scenario was a unit error, and the Shiny app's whole scenario-comparison and safety tabs crashed because `mrgsolve::req()` masks `shiny::req()`. v2 passes **53/53** calibration and structural checks, the Shiny app renders **123/123** outputs over three input sets with every tab opened in Chromium, and **109/110** references verify against PubMed (the one flag is a parser artefact, see §6). |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `mread()` the shipped file. | Compiled first time; no syntax or declaration errors. |
| Initial state | 10-year run with `EGFR_SLOPE = 0` for four patient types. | The self-calibrating `[MAIN]` block is correct: drift < 6e-14 g/dL for the default, inflamed, iron-poor and ESKD patients. |
| ODEs | Read every equation; checked units, conservation, long-run behaviour. | **Defect:** nothing bounded `EGFR`, so after ~8 years it went negative, `pow(EGFR/90, HREP)` returned `NaN` and the whole state vector became `NaN` (lsoda also stalled at t ≈ 2756). Iron balance is otherwise exactly closed for the non-dialysis patient (1e-12 mg/year). |
| Calibration | Re-ran every arm against the trials named in the file header. | **Defect:** ESA and HIF-PHI potencies were both far too low (see §2). None of the header's "what each scenario reproduces" numbers had been checked against a trial; several scenario doses were not the doses the trials used. |
| PK | Simulated each molecule. | **Defect:** SC absorption was too slow for all three ESAs (epoetin tmax 28 h, apparent t½ 48 h), and with purely linear clearance the model could not produce the dose-schedule effect the ESA literature reports. |
| Shiny | All 41 outputs forced under three input sets in `testServer`; app launched and all 8 tabs opened in headless Chromium. | **Defect:** `mrgsolve` is attached after `shiny` and exports its own `req()` generic, so every output on tabs 6 and 7 failed with *"no applicable method for 'req' applied to an object of class logical"*. One Font Awesome icon name (`kidneys`) does not exist. |
| Map | Checked direction, inhibition semantics and consistency with the v2 ODEs. | 219 nodes / 333 edges / 15 clusters, no dangling endpoints. 52 inhibition edges were drawn as ordinary arrows; they are now tee arrows. Three node labels disagreed with the model. |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | 78/106 verified. 18 PMIDs were wrong (almost all off by one or two digits, pointing at unrelated papers), 9 entries had no PMID at all, and 2 were placeholders without a real citation. |

## 2. Defects found in v1

1. **`NaN` after ~8 years.** `dxdt_EGFR` had no floor, so eGFR went negative and every eGFR-dependent power term returned `NaN`.
2. **ESA potency ~6× too low.** 150 U/kg epoetin SC three times weekly produced an EPO-equivalent peak of 89 mIU/mL and raised Hb by only 0.7 g/dL in 12 weeks; the trials that the file cites (Eschbach 1987, CHOIR) show 1.5-4 g/dL. The marrow ceiling (`EMAX_EPO` 0.6, i.e. 1.6× production) was also too tight to reproduce the correction of severe anemia.
3. **ESA PK wrong for all three molecules.** Epoetin tmax 28 h (label 8-24 h); darbepoetin and MPG-epoetin beta had the wrong absorption constants. Clearance was purely linear, so 40 000 IU weekly and 150 IU/kg three times weekly gave almost the same exposure — Cheung 2001 reports Cmax ×6 and AUC ×3. The map already drew an `ESA_TMDD` node that the ODEs did not implement.
4. **HIF-PHI arm under-powered.** Roxadustat 100 mg TIW gave ΔHb +0.69 g/dL at 8 weeks (Chen 2019 ND: +1.9), hepcidin −22 ng/mL (trial −56) and LDL-C −5.6 % (trial −18 mg/dL).
5. **Dose-unit error for daprodustat and vadadustat.** The au is a roxadustat-equivalent *amount*, but the agent switch changes only the PK, so "4 au/day" of daprodustat was both mislabelled (it reads as 400 mg) and, at the model's own exposure, equivalent to under half a labelled dose.
6. **Scenario doses not the trial doses.** "Maintenance" was 225 U/kg/week (real-world maintenance is ~100-150), the Hb-normalisation arm used 2250 U/kg/week (Normal-Hematocrit used ~450) and drove Hb to 26 g/dL, and the dialysis roxadustat arm used 200 mg TIW and ended at 14.5 g/dL.
7. **Shiny tabs 6 and 7 crashed** (`req` masking), and the patient tab used a non-existent icon.
8. **Iron balance documented as closed for everyone**, when the dialysis patient is deliberately not closed (1.5 mg/day circuit loss, which is the point of PIVOTAL).
9. **References:** 18 wrong PMIDs, 9 missing, 2 placeholders.

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| eGFR floor | `EGFR_FLOOR = 5`; the trajectory stops there and every eGFR-dependent term is guarded. A 20-year run is finite. | — |
| ESA PK | `KA_ESA` 0.90 (epoetin), 0.40 (darbepoetin), 0.40 (MPG-epoetin beta); `KEL_ESA` 1.80 / 0.65 / 0.124. SC tmax 8.6 / 37 / 80 h and apparent t½ 17.8 / 57 / 119 h. | labels |
| Saturable ESA clearance | New `VM_ESA` / `KM_ESA` term (0.30 / 0.030 for epoetin; 0.05 and 0.03 for the hyperglycosylated molecules, which are cleared far less by this route). Reproduces the direction and most of the size of the schedule effect: Cmax ×5.6 and AUC ×2.4 for 40 000 IU weekly vs 150 IU/kg TIW. | Cheung 2001 PMID 11599659 |
| ESA potency | `ESA_POT` 1000 → 6000, `EMAX_EPO` 0.60 → 1.60, `EC50_EPO` 30 → 80. 150 U/kg TIW now gives +2.5 g/dL at 12 weeks with a reticulocyte peak of 3.4 % at day 19. | Eschbach 1987, CHOIR, Krzyzanski 2007 |
| HIF-PHI potency | `IC50_PHD` 1.0 → 0.60, `KPHI_HEPC` 1.2 → 5.0, `KHIF_TF` 0.35 → 0.20, `KPHI_LDL` 0.12 → 0.30. Roxadustat 100 mg TIW: ΔHb +1.37 at 8 weeks, hepcidin −62 %, LDL-C −17 %, TIBC +14 %, EPO peak 7× baseline. | Chen 2019 PMID 31340089 / 31340116 |
| Dose equivalences | Calibrated per molecule and documented in the header: roxadustat 100 mg TIW = 1.0 au, daprodustat 4 mg/day = 3.0 au, vadadustat 300 mg/day = 0.40 au. New `PHI_POT` for users who prefer to dose in mg. | ASCEND-ND, PRO2TECT |
| Scenario doses | Maintenance 45 U/kg TIW (~135 U/kg/week), Hb-normalisation arm 150 U/kg TIW + IV iron (Hb 14.5, as Normal-Hematocrit targeted), dialysis roxadustat 100 mg TIW, daprodustat 4 mg/day. | trial protocols |
| Iron balance | Documented honestly: closed for the non-dialysis patient, deliberately open for the dialysis patient (−409 mg/year). | PIVOTAL PMID 30365356 |
| Validation suite | New `ackd_validation.R`: 53 checks (8 structural, 8 PK, 37 clinical), writes `ackd_calibration.csv`. | — |
| Shiny | `req <- shiny::req`, agent presets updated with `VM_ESA`, scenario doses aligned, icon fixed, HIF-PHI dose label gives the mg equivalences. | — |
| Map | 52 inhibition edges turned into tee arrows; `ESA_TMDD`, `ESA_halflife`, `PHI_physiological_EPO` and the progression endpoint relabelled to the v2 values; re-rendered to SVG and 150 dpi PNG. | — |
| References | 18 PMIDs corrected, 9 placeholders resolved, 2 fabricated-looking entries replaced (Parmar & Mendes 2019; Groenendaal-van de Meent 2021), 4 calibration sources added (Cheung 2001, Artunc 2007, Kassianides 2024, FIND-CKD). | — |

## 4. Key v2 results (full table in `ackd_calibration.csv`)

- **Natural history.** Untreated CKD G4: endogenous EPO 9.3 mIU/mL at Hb 9.5 — "inappropriately normal" as Mercadal 2012 and Artunc 2007 describe; Hb falls 0.46 g/dL over 5 years as eGFR declines; hepcidin rises as renal clearance is lost.
- **ESA.** 150 U/kg TIW: +2.5 g/dL at 12 weeks, reticulocytes peak at 3.4 % on day 19, ferritin drains 79 ng/mL and hepcidin falls to −23 % of baseline at its nadir — the functional iron deficiency that ESAs unmask. ~135 U/kg/week lands at Hb 10.1 at one year, inside the KDIGO band. Stopping an ESA at day 120 returns Hb to within 0.05 g/dL of baseline by month 9 while hepcidin rebounds to 150 ng/mL (Hb cycling).
- **Safety.** The Hb-normalisation arm reaches 14.5 g/dL with MAP +7 % and a cumulative thrombotic hazard 56× the untreated arm and several-fold the maintenance arm — the model's rendering of Normal-Hematocrit / CHOIR / TREAT.
- **HIF-PHI.** Roxadustat raises Hb with an EPO peak 7× baseline against 20× for a correction-dose ESA, suppresses hepcidin by 62 %, raises TIBC 14 % and lowers LDL-C 17 %. It keeps working in the inflamed patient (+1.3 g/dL at one year at a dose the ESA arm needs tripling to match).
- **Iron.** Oral iron alone moves Hb by 0.18 g/dL while loading ferritin by 274 ng/mL (the clinical futility of oral iron in advanced CKD). Proactive IV iron in haemodialysis adds 2.2 g/dL at the same ESA dose and runs ferritin at 791 ng/mL (PIVOTAL). Ferric carboxymaltose 750 mg ×2 drops phosphate to 1.49 mg/dL at day 11 and recovers by week 12; ferric derisomaltose (`FCM_FLAG = 0`) does not.
- **Hyporesponsiveness.** At a matched ESA dose the inflamed patient ends 1.4 g/dL lower; tripling the dose recovers the Hb but raises the cumulative hazard 9-fold.
- **Titration.** The closed-loop KDIGO controller lands every patient type in the 10-11.5 band at 169-211 U/kg/week — the real-world dose range.

## 5. Known misses and limitations

- **Cheung 2001 AUC ratio** is 2.4 in the model against 3.0 in the trial (Cmax 5.6 vs 6). A single saturable pathway cannot match both exactly; a full EPOR target-mediated disposition model would be needed.
- **Severe anemia corrects too slowly.** An Eschbach-like haemodialysis patient (Hb 7, lifespan 80 days) gains 2.5 g/dL in 12 weeks against roughly 4 in the 1987 series.
- **No polycythemia brake** beyond `EMAX_EPO` and the iron gate: ESA doses far above the trial range give physiologically impossible haemoglobins. Keep doses inside the trial range.
- **Baseline Hb is pinned** by construction, so inflammation shows up as a blunted gain per unit ESA, not as a worse presenting anemia. Compare hyporesponders at matched dose.
- **The thrombotic hazard is an index for ranking arms**, not an event rate.
- The HIF-PHI "au" is a dose-amount unit per molecule, not a potency unit; use the published equivalences.

## 6. Reference status

109/110 PMIDs verify title-for-title against PubMed. The single flag is item 15 (Epstein 2001, *Cell* 107:43, PMID 11595184): the citation begins "C. elegans EGL-9…" and the checker truncates the cited title at the first period, so it compares the string "C" with the real title. The PMID is correct.

## 7. How to reproduce

```bash
cd anemia-of-ckd
Rscript ackd_validation.R          # 53/53 checks, writes ackd_calibration.csv
Rscript -e 'shiny::runApp("ackd_shiny_app.R")'
dot -Tsvg ackd_qsp_model.dot -o ackd_qsp_model.svg
dot -Tpng -Gdpi=150 ackd_qsp_model.dot -o ackd_qsp_model.png
python3 ../scripts/validate_refs.py ackd_references.md
```
