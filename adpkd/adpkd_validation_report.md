# ADPKD QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-10 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz, PubMed E-utilities |
| Model version | v1 (2026, "19 compartments", compiled) → **v2.0** (this validation, 21 ODE states, hours) |
| Verdict | **v1: fail.** It compiled, but the untreated state was not a steady state, the tolvaptan and everolimus PK were far from the literature, two of four drugs were never effectively simulated, its calibration claims were not model outputs, and 40 of 53 references were wrong. **v2 passes**: 53 of 54 targets fall within range (28 used for calibration, 22 predictions, 4 structural). §5 lists the miss and the weak passes. |

## 1. What was checked

| Area | Method |
|------|--------|
| Code | v1 was compiled in mrgsolve and its untreated, tolvaptan and everolimus runs inspected. v2 runs with `Rscript adpkd_mrgsolve_model.R` (~4 min). The run writes `adpkd_calibration.csv` and prints a summary of the 11 scenarios. |
| ODEs | Time in hours; drug amounts in mg; concentrations in ng/mL; TKV and cyst volumes in mL; eGFR in mL/min/1.73 m². Fast signalling states are relative to the same patient untreated (= 1); untreated drift over 90 days is < 0.05 %. Slow states (cysts, nephrons, liver cysts) progress by design. Each parameter is tagged `[LIT]`, `[CAL]` or `[ASSUMED]`. |
| Calibration | 54 targets: steady state, tolvaptan PK (Liu 2025, Shoaf 2007) and PD (aquaresis, urine osmolality, reversible GFR fall), everolimus trough, lisinopril BP effect, natural history (Cornec-Le Gall 2013, Mayo classes, CRISP), and virtual trials of 300 patients per arm for TEMPO 3:4, REPRISE, HALT-PKD A, Walz 2010, SUISSE, DIPAK 1, ALADIN, LOCKCYST and PREVENT-ADPKD. |
| Shiny | All 16 per-run outputs were rendered in `shiny::testServer` under 6 input sets: (1) TEMPO-like on tolvaptan 90/30; (2) REPRISE-like on 45/15 + lisinopril; (3) PLD patient on lanreotide; (4) early disease, no drug; (5) rapid progressor on tolvaptan 60/30 + everolimus + octreotide + lisinopril + BP add-on + water, starting at year 1; (6) water intake only. Scenario comparison and the virtual trial were run for sets 1-2. Result: 0 errors. The app was then launched and all 9 tabs viewed in headless Chromium, with the scenario comparison, projection and virtual trial run: 0 `shiny-output-error`, 0 page errors. |
| Map | Checked for direction and inhibition semantics, corrected (§2), extended with an ODE-state cluster, re-rendered to SVG and to PNG at 150 dpi. |
| References | `python3 scripts/validate_refs.py adpkd/adpkd_references.md`: v1 13/53 correct → v2 **48/48**. |

## 2. Defects found in v1

### Code
1. **The calibration claims were comments, not outputs.** The header stated "Tolvaptan: TKV +4.4 % vs +8.0 % (TEMPO 3:4)"; TEMPO reported 2.8 vs 5.5 %/year. "Everolimus ~41 % reduction (SIRENA)" cites a sirolimus pilot, not the everolimus trial. "Octreotide: DIPAK-1" confuses octreotide (ALADIN) with lanreotide (DIPAK 1).
2. **Two drugs were never effectively simulated.** The octreotide LAR compartments existed but no scenario dosed them. The ACE inhibitor was dosed but its EC50 (0.5 mg/L) was rarely reached.
3. **The Shiny app embedded a second copy of the model** and required `plotly` (not installed), `dplyr`, `tidyr`, `DT` and `bslib`.

### ODEs and units
4. **The untreated state was not a steady state.**
   - mTOR started at 1.2 but relaxed to 1 + 0.3 × 1.5 = 1.45.
   - Blood pressure started at 130 mmHg but relaxed to (26 + 5)/0.2 = 155 mmHg within months.
   - TKV growth was normalised to the initial mTOR value (1.2), so the declared 5.5 %/year was not the simulated rate.
5. **Tolvaptan PK was wrong by a factor of ~4.** With V1 = 10 L, a 45 mg dose gave Cmax 1,179 ng/mL; healthy-volunteer data give 324 ng/mL after 60 mg (Liu 2025). Absorption was linear, although Cmax rises less than dose-proportionally (Shoaf 2007).
6. **Everolimus exposure was too low.** The trough on 2.5 mg/day was 1.05 ng/mL against the 3-8 ng/mL target of Walz 2010.
7. **The AVP state reused the cAMP rate constants** (`dxdt_AVP = KIN_CAMP − KOUT_CAMP·AVP`) and had no feedback from V2R blockade.
8. **eGFR declined at a fixed rate** scaled only by TKV and BP, so tolvaptan could change eGFR only through 3-year TKV differences (≈ 8 %), and there was no reversible haemodynamic component. The "functional nephron fraction" was not used by any output.
9. **Mixed state/output names** (`Ce_ever` for a central concentration; `BP` for SBP; urine osmolality relaxed to a target independent of AVP).

### References (v1: 53 entries)
10. **13 were correct.** 40 PMIDs pointed to unrelated papers, for example #40 (PROPKD score) → "Recent insights into the morphological diversity in the amniote primary and secondary palates" and #49 → "Coronapod: detecting COVID variants in sewage".
11. **Several entries look fabricated** (no matching PubMed record): #43 "Pharmacokinetic and pharmacodynamic modeling of tolvaptan in ADPKD", #45 "Quantitative systems pharmacology model of ADPKD: linking cAMP and mTOR", #52 "JAK inhibition and ADPKD", #53 "Tuberous sclerosis 2 pathway and mTOR/cAMP crosstalk in ADPKD".

### Map
12. **Inhibition was drawn as activation.** Ten inhibitory edges used normal arrowheads with only a red colour (Gi → adenylyl cyclase, Akt → TSC2, TSC → Rheb, DEPTOR, PRAS40, FKBP12-everolimus → mTORC1, lisinopril → ACE, V2R blockade). PDE4 → cAMP and PTEN → PIP3 used `dir=back`, which drew them as cAMP → PDE4 and PIP3 → PTEN.
13. **Edges ran the wrong way or to the wrong node.**
    - `PKA_BRAF → PKA_ACTIVE` (PKA activates B-Raf, not the reverse).
    - `Ca²⁺ → cAMP` drawn as activation; Ca²⁺ inhibits AC6, and its loss raises cAMP.
    - SSA cAMP reduction fed into the *tolvaptan* TKV node; liver cyst burden was drawn as a consequence of kidney volume.
    - AQP2 drawn as driving cyst fluid secretion (AQP2 mediates water reabsorption in principal cells).
    - BP → renin drawn as activation (high pressure suppresses renin).
14. **Labels contradicted the literature**: ESRD median "PKD1 = 54, PKD2 = 74" (58 and 79 in Cornec-Le Gall 2013); everolimus "−4.9 %"; tolvaptan CL "4 L/h"; lisinopril F 0.6 (0.25).

## 3. The v2 model (21 ODE states, hours)

- **PK.**
  - **Tolvaptan:** 2-compartment, apparent CL/F 15 L/h, with saturable (dissolution-limited) absorption, so AUC is dose-proportional and Cmax is not.
  - **Everolimus:** 1-compartment whole blood, CL/F 22 L/h.
  - **Somatostatin analogues:** a depot with product-specific release (octreotide LAR t½ ~12 d, lanreotide autogel ~25 d).
  - **Lisinopril:** F 0.25, renal clearance that falls with eGFR.
- **Signalling.**
  - Cyst epithelial cAMP is 75 % V2R-driven (AVP × (1 − occupancy)) and lowered up to 46 % by SSTR2/Gi.
  - AVP rises up to 1.5-fold under full V2R blockade (osmotic feedback); extra water lowers it slightly (5 % per litre).
  - mTORC1 is 30 % cAMP-dependent and inhibited up to 85 % by everolimus.
  - Urine concentration follows a saturating function of V2R activation; 24-h urine volume = solute load / osmolality + extra water.
- **Cyst growth.** d CYST/dt = k_i · G · CYST, with G = 0.05 + 0.60·cAMP + 0.35·mTOR (= 1 untreated) and +13 % per 10 mmHg SBP. k_i is the patient's untreated cyst growth (Mayo-class-like).
- **RAAS and BP.** Ang II rises with TKV^0.3 and falls with ACE inhibition; SBP follows Ang II (14 mmHg per unit) and optional add-on lowering.
- **Kidney function.**
  - An injury index (urinary MCP-1 proxy, 90-day time constant) follows (0.8·G + 0.2) × (TKV/1 L)².
  - Nephron mass declines at 0.0104 × injury per year, plus a BP term above 120 mmHg.
  - eGFR = GN(age) × nephron mass × HEMO, where HEMO is a reversible haemodynamic factor (−8.5 % at full V2R blockade, −4 % at full ACE inhibition, everolimus −6 %, ±2.5 % per 10 mmHg).
  - The model reports both measured eGFR and the off-drug ("structural") eGFR that REPRISE measured after washout.
- **Liver.** Hepatic cyst volume grows 6 %/year and shrinks under SSTR occupancy (LOCKCYST). Tolvaptan has no liver effect.
- **Virtual populations.** Ten trial-specific populations draw age, TKV, cyst growth, eGFR, SBP, urine osmolality and a nephron-loss multiplier (log-normal SD 0.35) from the published inclusion criteria and baseline characteristics.

## 4. Calibration results (53 / 54 within range)

Full table: [adpkd_calibration.csv](adpkd_calibration.csv). Selected rows (model vs observed):

| Group | Target | Model | Observed | Use |
|-------|--------|-------|----------|-----|
| PK | Tolvaptan Cmax 15 / 30 / 60 / 120 mg | 122 / 218 / 362 / 564 ng/mL | 102 / 246 / 324 / 587 (Liu 2025) | cal |
| PK | Tolvaptan AUC accumulation, 60 mg QD | 1.19 | 1.2 (Liu 2025) | cal |
| PD | 24-h urine volume, untreated / 90/30 mg | 1.7 / 6.1 L | ~1.5-2 / several L | cal |
| PD | Trough urine osmolality on 45/15 mg | 284 mOsm/kg | < 300 (Devuyst 2017) | cal |
| PD | Reversible GFR fall, 3 weeks of 90/30 mg | −8.3 % | −7.8 mL/min (Boertien 2013) | cal |
| PK | Everolimus trough, 2.5 mg bid | 7.9 ng/mL | 3-8 (Walz 2010) | cal |
| Natural history | Age at ESKD, Mayo 1D / 1C / 1E | 54 / 71 / 40 y | 55 / 67 / early (Cornec-Le Gall 2013; Irazabal 2015) | 1D cal |
| CRISP | TKV growth; eGFR slope if TKV > 1.5 L | 4.7 %/y; −5.8 | 5.27; −4.33 (Grantham 2006) | cal |
| TEMPO 3:4 | TKV growth, placebo / tolvaptan | 5.46 / 2.61 %/y | 5.5 / 2.8 | cal |
| TEMPO 3:4 | Reduction of kidney-function slope | 36 % | 31 % (1/SCr) | pred |
| REPRISE | Off-drug eGFR change, placebo / tolvaptan | −3.77 / −2.79 | −3.61 / −2.34 | cal |
| REPRISE | Difference | 0.98 | 1.27 (0.86-1.68) | pred |
| HALT-PKD A | TKV growth, standard / low BP target | 6.19 / 5.08 %/y | 6.6 / 5.6 | std cal |
| Walz 2010 | TKV increase 1 y, placebo / everolimus | 134 / 103 mL | 157 / 102 | cal |
| Walz 2010 | 2-y ratio everolimus / placebo | 0.76 | 0.76 | pred |
| SUISSE | TKV at 18 mo, low-exposure mTORi / control | 99 % | 102 % (99-105) | pred |
| DIPAK 1 | TKV growth, control / lanreotide | 5.63 / 4.15 %/y | 5.56 / 4.15 | cal |
| LOCKCYST | Liver volume, placebo / lanreotide, 24 wk | +1.6 / −2.9 % | +1.6 / −2.9 % | cal |
| PREVENT-ADPKD | Uosm difference; TKV growth difference | −102 mOsm/kg; −0.07 %/y | −91; −0.97 (n.s.) | Uosm cal |

## 5. Misses, weak passes and limitations

**Miss (1).** ALADIN 1-year octreotide effect: the model gives 74 % of placebo TKV growth, against 32 % observed (46 vs 144 mL). The model's SSA effect is calibrated to DIPAK 1 (n = 309, −25 % growth). The 3-year ALADIN ratio (0.71 vs 0.48, not significant) is within range. The early ALADIN effect may include cyst-fluid shifts and the small sample (n = 79).

**Weak passes.**
- **DIPAK 1 eGFR:** the model predicts a +0.55 mL/min/y benefit of lanreotide, at the upper edge of the 95 % CI (−0.71 to 0.56). The trial found none (−0.08). The model links slower cyst growth to slower nephron loss for every drug class.
- **REPRISE:** the tolvaptan arm (−2.79) is at the edge of its CI, and the difference (0.98) is 0.3 below the point estimate.
- **CRISP:** eGFR slope with TKV > 1.5 L is steeper than observed (−5.8 vs −4.33, SD 8.07).
- **PKD2-like (Mayo 1B):** does not reach ESKD by age 80, against a median of 79 (the target range accepts this).
- **LOCKCYST kidney volume:** the 24-week lanreotide − placebo difference is −0.4 %, against −4.9 % in the small ADPKD subgroup.
- **PREVENT-ADPKD:** the model reproduces the null result, but its predicted difference (−0.07 %/y) is smaller than the point estimate (−0.97).
- **On-treatment eGFR in the scenarios.** After 3 years of tolvaptan the measured eGFR of the TEMPO archetype is still ~3 mL/min below the untreated arm. The −8 % reversible fall (Boertien 2013) is larger than the structural benefit accrued by then; the off-drug eGFR is higher.

**Limitations.**
- Cyst growth is exponential with a constant patient-specific rate. There is no cyst initiation, no Mayo-class drift with age, and no acute TKV change from cyst fluid.
- PKD1/PKD2 genotype enters only through the growth rate, not mechanistically.
- No placebo-controlled RAAS data exist. The lisinopril benefit on growth (via SBP) rests on HALT-PKD A between-target differences.
- No ARB, no tolvaptan hepatotoxicity, no ALT/bilirubin, no kidney pain or cyst infection.
- Urine osmolality depends on AVP and tolvaptan, not on eGFR; Boertien 2015 shows smaller aquaresis at low GFR.
- The SSA product parameters (release, EC50) are order-of-magnitude values; only their combined effect is calibrated.
- Virtual-trial means vary by about ±0.2 %/y in TKV growth and ±0.2 mL/min/y in eGFR slope with the random seed (300 patients per arm).

## 6. Files changed

| File | Change |
|------|--------|
| `adpkd_mrgsolve_model.R` | Rewritten (v2): 21 ODEs, dosing helpers, 5 archetypes, 11 scenarios, 10 virtual populations, `adpkd_validate()` |
| `adpkd_calibration.csv` | New: 54 targets |
| `adpkd_shiny_app.R` | Rewritten: 9 tabs, sources the model, only shiny + mrgsolve + ggplot2 |
| `adpkd_qsp_model.dot/.svg/.png` | ~30 edge and label corrections (tee heads for inhibition, reversed edges, SSA and liver nodes), new ODE-state cluster; re-rendered (202 nodes, 11 clusters, 252 edges) |
| `adpkd_references.md` | Rebuilt from PubMed records: 48/48 verified (20 v1 works kept, 7 of them with corrected PMIDs; 28 sources added, mostly calibration trials) |
| `README.md` | Updated for v2 |
