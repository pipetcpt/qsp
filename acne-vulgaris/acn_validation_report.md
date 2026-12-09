# Acne vulgaris QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-09 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and executed), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (original) → **v2** (this validation) |
| Verdict | **v1: partial pass.** It compiled, used hours throughout, and its untreated baseline was a genuine steady state, so the ODE structure was kept. But its calibration table was self-declared: several "targets" did not match the trials, scenarios did not match the trial designs they were compared with, the IGA-success transform had no calibration, the isotretinoin cumulative-dose rule was called "emergent" although it is an input, canrenone concentrations were ~4× too high, and the Shiny app crashed on any single-drug regimen and silently gave isotretinoin patients the wrong mg/kg dose. **v2 passes** the checks below; the misses are listed in §4. |

## 1. Defects found in v1

### ODEs / parameters
1. **The calibration table was not checked against the trials.** On checking the trial abstracts in PubMed: vehicle reduced inflammatory lesions (IL) by 27 % in the model against 35–39 % in the trials (Stein Gold 2016: 39.2 %; Moore 2018: 35.1/35.4 %). The model's moderate patient had 20 IL / 30 non-inflammatory lesions (NIL), against 30–75 IL at trial entry.
2. **Scenario designs did not match their comparator trials.** Sarecycline was simulated with adapalene, but the phase 3 trials were monotherapy. Sub-antimicrobial doxycycline was simulated for 12 weeks with adapalene, but the trial (Moore 2015) was a 16-week monotherapy. Doxycycline + A/BPO was run in a moderate patient, but the trial (Del Rosso 2018) enrolled severe acne.
3. **IGA success (`P_success`) used an uncalibrated logistic of ΔIGA with a hard-coded 0.55.** It also ignored the `SIGIGA` parameter. It gave 14 % for A0.3/BPO against 33.7 % observed, and 4 % for vehicle against 11 %.
4. **Clascoterone was too potent**: 56 % IL reduction against ~46 % in Hebert 2020 (−19.3/−20.0 lesions from a mean of ~42).
5. **The isotretinoin cumulative-dose rule was called an "emergent property".** In fact it is encoded directly as a Hill function of cumulative mg/kg (`CD50` 85, `HDUR` 2.2). The literature is also contested: Layton 1993 supports < 120 mg/kg → more relapse, Rademaker 2016 found no dose effect when treatment continued 2 months past clearance, and Blasiak 2013 found less relapse ≥ 220 mg/kg.
6. **Isotretinoin follow-up scenarios kept the vehicle effect.** This is a permanent 33 % cut in lesion formation, applied for 12 months after an open-label course, so it flattered post-course counts. The same rule was not applied in `ACN_cumdose_curve()`, so the two isotretinoin read-outs were inconsistent.
7. **The food effect on isotretinoin was too large**: AUC ×2.2 against ×1.5–2 (Colburn 1983).
8. **Canrenone concentrations were ~4.5× too high**: steady-state mean 1.1 mg/L against Cmax ~0.2 mg/L after 100 mg. The AR, 17,20-lyase and K⁺ constants were scaled to the wrong concentrations.
9. **Tetracycline antimicrobial kill was too strong.** Doxycycline 100 mg gave 62 % at 16 weeks against 48 % for 40 mg MR, although Moore 2015 found them comparable.
10. **The `$INIT` values were not the steady state of the `$PARAM` defaults.** Only `acn_baseline()` produced a consistent patient.

### Shiny app
11. **Crashed with "invalid 'events' argument" whenever the first selected treatment was the only one.** The cause is that `c(NULL, ev)` drops the `ev` class.
12. **Isotretinoin and sarecycline were always dosed for 62 kg.** The severe-nodular patient weighs 72 kg, so "0.5 mg/kg" delivered 0.43 mg/kg.
13. **The phenotype sliders (SEVX, NODPROP, …) kept the moderate defaults and overrode the selected phenotype.** For example, severe-nodular SEVX 1.95 was silently replaced by 1.55.
14. Minocycline clearance gave t½ 35 h (observed 11–22 h). The app depended on `DT`. The vehicle effect was always on, even for "natural history".

### Mechanistic map
15. **Three edge-semantics errors.**
    - Insulin → "IGFBP-3 ↓" was drawn as inhibition, which made a double negative.
    - Cortisol → IL-1β was drawn as stimulation. Glucocorticoids are anti-inflammatory; the documented skin effect is local 11β-HSD1 lipogenesis.
    - Azelaic acid → RAR was wrong: its comedolytic action does not go through RAR.
16. The labels on the model-state map did not use the ODE compartment names.

### References
17. All 110 PMIDs matched their titles. However, none of the trials needed to check the calibration targets (A0.3/BPO, clascoterone, sarecycline, SAFA, doxycycline + A/BPO in severe acne) was cited.

## 2. Changes made (v2)

- **Calibration redone against trial abstracts**:
  - `PBOMAX` 0.33 → 0.45, so vehicle IL reduction is 37 %.
  - `LESX` moderate 1.00 → 1.45 (baseline 30 IL / 43 NIL, IGA 3.0).
  - IGA success is redefined as P(end IGA rounds to 0–1) = `plogis((1.5 − IGA_end)/0.55)`, with the 0.55 fitted to two arms of Stein Gold 2016 only. `IGW2` (nodule weight) 0.35 → 0.18.
  - `KICLAS` 1.1 → 3.5.
  - `EMXTET` 0.05 → 0.02 and `EC5AI` 0.35 → 0.12, so the anti-inflammatory arm dominates and 40 mg MR ≈ 100 mg.
- **Scenarios aligned with trials**:
  - S8 now runs in a new `severe_inflammatory` phenotype (49 IL, few nodules, as in Del Rosso 2018).
  - S9 is doxycycline 40 mg MR monotherapy for 16 weeks.
  - S10 is sarecycline monotherapy.
  - S14–16 run without the vehicle effect. `DURMAX` 0.62 → 0.80, so a ~120 mg/kg course leaves ~24 % of baseline lesions at 12 months.
- **PK**:
  - Canrenone V 278 L and CL 11.7 L/h (t½ 16.5 h, Cmax 0.22 mg/L). `KISPI`, `KILYA` and `KIKAL` were rescaled by the same factor (0.222), so the PD is unchanged.
  - Isotretinoin `FOODEF` 1.2 → 0.8.
- **`$INIT`** now holds the untreated steady state of the default ("moderate") parameters. Drift over 1 year is < 0.05 % for every state except the slow scar accumulator.
- **Model header** now has an observed-vs-model calibration table and states which results are assumptions.
- **Shiny app**:
  - Fixed the event-combination crash, the 62-kg dosing and the slider override.
  - Corrected minocycline PK and added a vehicle-effect toggle.
  - Removed the `DT` dependency.
  - Added tab 11, "검증 (validation)", which recomputes the trial comparison live.
- **Map**: fixed the 3 edges, relabelled the state-map cluster with ODE compartment names, and re-rendered SVG and 150 dpi PNG (18 clusters, 279 nodes, 383 edges).
- **References**: added 7 calibration and PK sources (section P), giving 117/117 PMIDs verified with `scripts/validate_refs.py`.

## 3. Verification results

**Compilation and steady state.** The model compiles in mrgsolve 2.0.1. From `$INIT` with default parameters (no vehicle), every state changes by < 4·10⁻⁴ relative over one year. The exception is `SCAR` (+21 %/y), a cumulative index by design. No state goes negative in any of the 17 scenarios.

**Trial comparisons (12 weeks unless stated).**

| Trial | Endpoint | Observed | Model | |
|---|---|---|---|---|
| Vehicle (Stein Gold 2016; Moore 2018; Hebert 2020) | IL reduction / IGA success | 35–39 % / 6–15 % | 37.1 % / 11.5 % | ✓ (calibrated) |
| A0.3/BPO2.5, Stein Gold 2016 | IL / NIL / IGA success | 68.7 % / 68.3 % / 33.7 % | 68.2 % / 73.9 % / 33.0 % | ✓ (IGA spread calibrated) |
| Clascoterone 1 %, Hebert 2020 | IL / IGA success | ~46 % / 18.4–20.3 % | 47.3 % / 15.0 % | ✓ / low |
| Sarecycline, Moore 2018 | IL / IGA success | 51.8, 49.9 % / 21.9, 22.6 % | 53.6 % / 16.2 % | ✓ / low |
| Doxycycline 40 MR vs 100 mg, Moore 2015 (16 wk, + vehicle) | IL | "comparable" | 50.1 vs 56.0 % | ✓ |
| Doxycycline + A0.3/BPO in severe acne, Del Rosso 2018 | IL / IGA success | 66.2 % / 37.1 % | 78.3 % / 26.6 % | ✗ |
| Spironolactone, SAFA 2023 | IGA success | 19 % (placebo 6 %) | 25.2 % (vehicle 11.5 %) | ~ high |
| Isotretinoin 0.75–1 mg/kg, Almond-Roesler 1998 | Parent / 4-oxo ratio | 404 ± 142 ng/mL / 1–2× | 350 ng/mL / 1.24× | ✓ |
| Isotretinoin food effect, Colburn 1983 | AUC ratio | 1.5–2× | 1.8× | ✓ |
| Isotretinoin 0.5 mg/kg | Sebum at week 12 | about −80 to −90 % | −82 % | ✓ |
| Isotretinoin 1 mg/kg | TG maximum | +30–45 % | +36 % | ✓ |
| Spironolactone 100 mg | Canrenone Cmax / ΔK⁺ | ~0.2 mg/L / +0.2–0.3 | 0.22 mg/L / +0.26 | ✓ |
| COC EE 30 µg | SHBG / FAI | SHBG ~2× | 35 → 71 nmol/L; FAI −65 % | ✓ |

**Behavioural checks.**
- Clindamycin monotherapy: the resistant fraction rises from 0.05 to 0.74 over 24 weeks, and IL reduction falls from 54 % to 51 %. With BPO the resistant fraction reaches 0.00 and the effect is held (78 → 81 %).
- Retinoid maintenance after doxycycline/BPO induction holds 59 % at week 24 (45 % without the retinoid). The adapalene maintenance trial (Thiboutot 2006) showed the same direction.

**Shiny.** 135 output evaluations ran without error in `shiny::testServer` across 5 input sets:
- adapalene/BPO;
- isotretinoin in the severe phenotype (cumulative 84 mg/kg at 72 kg, correct);
- spironolactone + COC;
- clindamycin + sarecycline in a male patient;
- trifarotene/BPO + 40 mg doxycycline in PCOS with the vehicle effect off.

The scenario tab and the validation tab were included. The app was then launched with `runApp`, and all 12 tabs rendered in headless Chromium with no Shiny output errors.

## 4. Known limitations (stated, not hidden)

- **Severe-acne combination therapy** over-predicts lesion reduction (78 vs 66 %) and under-predicts IGA success (27 vs 37 %). The deterministic single patient compounds several mechanisms, and the continuous IGA map is not trial-specific. It was not re-tuned for this one trial.
- **IGA success for single agents with modest lesion effects** (clascoterone, sarecycline) is 4–7 points low. Spironolactone is 6 points high relative to SAFA, whose population was 46 % mild.
- **The isotretinoin cumulative-dose relationship is an assumption.** `CD50`, `HDUR` and `DURMAX` encode the 120–150 mg/kg rule, which the literature disputes, and the model reports a mean lesion count, not a relapse rate.
- **The sub-antimicrobial property of 40 mg MR doxycycline is a switch (`SUBANTI`)**, not a consequence of concentration.
- **BPO "purging" the resistant fraction is phenomenological.** BPO kills susceptible and resistant cells alike; the reduction in resistant counts is observed clinically (Leyden 2008), but the mechanism is not modelled.
- **Not calibrated to clinical data**: the topical PK (follicular depots in "skin units"), the signalling states (dimensionless), PIH and scar indices, and sarecycline/minocycline PK. Lesion counts are a full-face relative scale.
- **`SCAR`** accumulates continuously, so the "baseline" scar index depends on the 4-year burn-in length.
