# ARDS QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-10 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and executed), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026-08, 38 ODE compartments) → **v2.0** (this validation, 38 ODE states) |
| Verdict | **v1: partial / fail.** It compiled and ran, but its scenario runner silently dropped parameter overrides, so 4 of 14 published scenario results could not have come from the code. It could not represent severe ARDS (PF₀ < ~95), and its presenting state was not stationary. **v2 passes** the checks below: 35 of 41 targets fall within range, and §5 lists the 6 misses. |

## 1. What was checked

| Area | Method |
|------|--------|
| Code | v1 was compiled and every shipped scenario was run. v2 runs end to end (`Rscript ards_mrgsolve_model.R`, ~10 s) and writes `ards_calibration.csv`. |
| ODEs | Units are hours, mL/kg PBW, L, cmH₂O, mmHg, pg/mL and ng/mL. The presenting-state inversion is checked at PF₀ 60/100/150/250. Stationarity: with the insult frozen, no VILI and intake equal to the presenting urine output, the maximum relative drift of 21 disease states over 10 days is 6×10⁻¹⁰. Uncited parameters are marked `ASSUMED` or `CALIBRATED`. |
| Calibration | 41 targets: mechanics (ARMA plateau pressures, compliance, baby-lung size), ARMA, Calfee 2014 subphenotypes, Berlin severity strata, PROSEVA and the Munshi 2017 meta-analysis, ACURASYS, ROSE, DEXA-ARDS and the Chaudhuri 2021 meta-analysis, FACTT, Taylor 2004 iNO, EOLIA, LaSRS, and PK. Each trial is run as a 300-patient virtual population drawn to its inclusion criteria. |
| Shiny | All 33 outputs (31 per-patient outputs plus the 10-arm comparison plot and table) rendered in `shiny::testServer` under 4 configurations: default; PF₀ 60 hyperinflammatory with every drug, prone and deep sedation; VV-ECMO with manual 10 mL/kg; mild ARDS on 12 mL/kg with FiO₂ 1.0. The app was also launched and all 9 tabs viewed in headless Chromium, with the comparison run: 0 `shiny-output-error`, 0 page errors. |
| Map | Edge semantics reviewed; 72 inhibitory edges converted to tee arrowheads. The tocilizumab→IL-6 edge was corrected, and an ODE-state and legend cluster was added. Re-rendered: 229 nodes, 435 edges, 18 clusters, no undeclared or orphan nodes. |
| References | `python3 scripts/validate_refs.py acute-respiratory-distress-syndrome/ards_references.md`: v1 110/120 → v2 **122/122**. |

## 2. Defects found in v1

### Code
1. **Scenario overrides were silently dropped.** The scenario runner built parameter lists with `c(base, p)`. When a name appears twice, `param()` keeps the first, so every override of a base value was ignored:
   - "LTVV + PEEP 16" was identical to LTVV (28.8 %);
   - "hyperinflammatory + steroid", "hypoinflammatory + steroid" and "COVID-ARDS dexamethasone + tocilizumab" were the *same* hypoinflammatory run (23.9 % each).

   The file's validation table (32.2 %, 41.2 %, 50.7 % and 38.1 % for those arms) therefore could not have been produced by the code shipped.
2. The Shiny app needed `DT`, which is outside the repository stack. It also put the tocilizumab dose in mg straight into a state in mg/L, 4× too high (480 mg → 480 mg/L instead of 120 mg/L).
3. The app compiled the model with `mread_cache()` rather than sharing code with any validation script; there was no calibration script at all.

### ODEs
4. **Severe ARDS could not be represented.** Shunt was capped at (1 − aer)(1 − HPV). With KSH 2.7, HPV0 0.45 and the floor aer ≥ 0.05, the lowest achievable PF was ~90. Requesting PF₀ 60 started the patient at 93, and every "severe" scenario (PROSEVA, EOLIA) was a moderate patient.
5. **The presenting state was not stationary.** The barrier states were set by a permeability fixed point, but the EPI/ENDO/SURF/AT2P equations were not balanced:
   - at t = 0, epithelium repaired at +33 %/h and endothelium at +13 %/h;
   - DAMP omitted its NET term, IL-10 its M2 term, and PAI-1 its epithelial term.

   As a result every patient improved within 24 h (PF 130 → 165) whatever the treatment, and the PF₀ → mortality gradient was almost flat (PF₀ 60: 33.9 %; PF₀ 290: 22.0 %; Berlin: 45 vs 27 %).
6. The mortality hazard was multiplied by (1 − 0.85·wean), so it treated comorbidity hazard as if it ended at extubation.
7. Calibration claims in the file (for example "Cisatracurium is worth something under deep sedation") were not borne out: prone + NMBA vs prone alone differed by 0.0 points.

### References
8. 110 of 120 PMIDs matched. Fixes:
   - #5 had only a title abbreviation; it was restored to the full title.
   - Wrong PMIDs were corrected for #16 (21763677 → 21741940), #32 (→ 12626975), #51 (→ 30291378), #67 (→ 28828370), #96 (→ 12126752, with full title and journal) and #108 (→ 10789668).
   - Three entries were replaced: #60 was a "Barnes 2018" hyperoxia review whose PMID pointed to an IPF mannitol paper and which could not be found in PubMed; #119 was a mrgsolve conference abstract that is not in PubMed; #120 was a fabricated "Ramanan systems-pharmacology" citation whose PMID pointed to a preterm-daycare paper.
   - Added: Akoumianaki 2013 (reverse triggering), Forel 2006 (NMBA biotrauma), Sinha 2021 (subphenotype steroid response), Czock 2005 (glucocorticoid PK) and Munshi 2017 (prone meta-analysis). All 122 now match PubMed and are on topic.

## 3. The v2 model

- **Same 38-state structure.** The code is wrapped as `ards_code` with R helpers for loading, dosing, the 16 scenarios, virtual populations and `ards_validate()`. Parameters merge with `modifyList()`.
- **Physiology macro with explicit arguments.** It is expanded in `$MAIN`, `$ODE` and `$TABLE`. Compliance is now `CRS0·aer^0.7` (CRS0 50), and gas exchange uses KSH 3.3 with HPV0 0.30. Together these reproduce the ARMA plateau pressures (24.9 / 33.9 vs 25 / 33 cmH₂O) and allow PF₀ down to 50.
- **Stationary presenting state.** A fixed point solves the inflammatory cells (DAMP ↔ NETs ↔ neutrophils ↔ M1/M2). Production constants and per-patient barrier susceptibility factors (`EINJ_SC`, `ENJ_SC`, `L2_SC`, `SI_SC`, `KF_SC`, `KS_SC`) make every state stationary at t = 0. Ventilator injury is not scaled.
- **Deep-sedation mechanics.** Reverse triggering / breath stacking under deep sedation (`K_RT`; Akoumianaki 2013) is now in the model. `SED_DEEP_H` gives protocolised deep sedation for the first hours, as in the ROSE intervention arm.
- **Two-part hazard.** A systemic part (B_0, SOFA) continues after liberation; a ventilated-lung part (hypoxaemia, driving pressure, mechanical power, dead space, VILI, collagen, secondary infection, being ventilated) stops at liberation. Weaning readiness follows the ARDSNet criterion (PF ≈ 150 at weaning settings).
- **Recalibrated rates.** KD_EPI 0.25, KI_PATH 0.03, KSEC 0.002, prone redistribution and homogenisation, and the VILI and hazard weights. They were set first by a random search, then by hand against the `cal` rows.

## 4. Calibration results (35 / 41 within range)

Full table with sources: [`ards_calibration.csv`](ards_calibration.csv). "cal" = used to set a parameter; all other rows are predictions.

| Group | Target | Model | Published (range) | Pass |
|-------|--------|-------|-------------------|------|
| Structure | Stationary presenting state (max drift, 10 d) | 6×10⁻¹⁰ % | 0 (≤ 1 %) | yes |
| Structure | PF₀ reproduced at 60 / 100 / 150 / 250 | exact | ±1 | yes ×4 |
| Mechanics (cal) | ARMA plateau 6 / 12 mL/kg | 24.9 / 33.9 cmH₂O | 25 / 33 | yes ×2 |
| Mechanics | Compliance; aerated fraction at PF 100 | 31.4 mL/cmH₂O; 0.41 | ~30; 0.20–0.50 | yes ×2 |
| ARMA (cal) | Mortality 12 / 6 mL/kg | 42.5 / 32.7 % | 39.8 / 31.0 % | yes ×2 |
| ARMA | VFD gain | +2.6 d | +2 (0.5–4) | yes |
| Phenotype (cal) | Hyper / hypo class | 42.3 / 28.6 % | 44 / 23 % | yes ×2 |
| Berlin | Mild (cal) / moderate / severe (cal) | **19.8** / 26.4 / 47.5 % | 27 (20–35) / 32 / 45 % | **no** / yes / yes |
| PROSEVA | Supine / prone | 35.8 / **27.7 %** | 32.8 / 16.0 (11–24) % | yes / **no** |
| Prone (cal) | Mortality RR | 0.77 | 0.74 (0.56–0.99), Munshi 2017 | yes |
| Prone | PF rise at 1 h | +56 % | 15–60 % | yes |
| ACURASYS | Control / NMBA difference | 40.3 % / **−0.8** | 33.3 % / −9.6 (−15 to −3) | yes / **no** |
| ROSE | Control / NMBA + deep sedation difference | 39.2 % / −0.9 | 42.8 % / −0.3 (±4) | yes / yes |
| DEXA-ARDS | Control / difference / VFD | 27.3 % / **−3.4** / **+2.2 d** | 36 % / −15.3 (−25.9 to −4.9) / +4.8 (2.5–7) | yes / **no** / **no** |
| Corticosteroids (cal) | Mortality RR | 0.88 | 0.82 (0.72–0.95), Chaudhuri 2021 | yes |
| Subphenotype HTE | Larger steroid benefit in hyper | +2.8 points | > 0 | yes |
| FACTT | VFD (cal) / mortality / balance day 7 liberal / conservative | +2.1 d / −2.1 / +4.8 L / −1.5 L | +2.5 / −2.9 (NS) / +7.0 / −0.1 | yes ×4 |
| iNO | PF rise at 4 h (cal) / mortality | +13 % / −1.4 | +20 (10–35) % / +3 (±5) | yes ×2 |
| EOLIA | Conventional / ECMO | 47.4 / 41.0 % | 46 / 35 (26–42) % | yes ×2 |
| LaSRS | Methylprednisolone from day 14 | **−1.2 points** | harm (+2 to +30) | **no** |
| PK | Dexamethasone t½; cisatracurium block at 24 h | 3.5 h; 0.95 | 3.5 h; ≥ 0.9 | yes ×2 |

## 5. Misses

1. **ACURASYS (−0.8 vs −9.6 points).** In the model cisatracurium acts only through spontaneous effort and reverse triggering. Under deep sedation these are already small, so the drug is neutral in ACURASYS as it is (correctly) in ROSE. Reproducing both trials would need a mechanism that differs between them. The likely candidate is the different control-arm sedation and PEEP strategy, which is not represented here.
2. **PROSEVA absolute effect (27.7 vs 16.0 %) and DEXA-ARDS (−3.4 vs −15.3 points; VFD +2.2 vs +4.8).** Both effects fall inside the meta-analytic intervals (prone RR 0.77 vs 0.74; corticosteroid RR 0.88 vs 0.82). They reach about half the single-trial effects because most of the hazard comes from mechanics, organ failure and baseline risk, which neither treatment changes directly.
3. **LaSRS late-steroid harm (−1.2 points).** ICU-acquired weakness does not gate weaning in the calibrated model. Letting it do so (weakness half-point 0.8–1.0) removed the early-steroid benefit before any late harm appeared, so the gate was left non-limiting.
4. **Berlin mild mortality 19.8 % (range 20–35).** Raising the systemic hazard enough to lift mild ARDS pushed hypoinflammatory mortality above its range (30.1 vs ≤ 30 %); the trade-off was resolved in favour of the phenotype targets.

## 6. Files changed

`ards_mrgsolve_model.R` (rewritten as v2.0), `ards_calibration.csv` (new), `ards_shiny_app.R` (sources the model, no DT, tocilizumab dose fixed, 9 tabs), `ards_qsp_model.dot/.svg/.png` (edge semantics, ODE cluster, re-rendered), `ards_references.md` (122/122 verified), `README.md` (v2 sections), this report.

The PNG is rendered at 48 dpi (12,054 × 6,186 px), as in v1, rather than at the library's usual 150 dpi. The map is 18,081 pt wide, and at 150 dpi it exceeds the cairo bitmap limit (32,767 px) and produces a 33 MB file. The SVG holds full detail.

> Educational and research use only; not for clinical decision-making.
