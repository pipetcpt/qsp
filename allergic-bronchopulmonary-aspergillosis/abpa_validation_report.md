# ABPA QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3 + mrgsolve 2.0 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz, PubMed E-utilities |
| Model version | v1 (2026-07, R file + Python twin) → **v2** (R only; same 43 ODE states, days) |
| Verdict | **FAIL → PASS (v2).** The v1 R model had never compiled, and its Shiny app could not start. Its CYP3A4 calibration used the wrong dosing regimen and the wrong study value. v2 runs end to end in about 5 s. It matches 4/4 DDI calibration anchors and 17/17 clinical checks, with 1 held-out DDI miss recorded. Shiny: 93/93 renders, 10 tabs, 0 errors. References: 99/99 verified. |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | v1 `mread()` as documented; then patched and run. | v1 failed: no `.cpp` file, malformed `@annotated` lines, and compartments listed in `$CAPTURE`. Once patched, it reproduced the v1 Python numbers. |
| ODEs | Units; mass balance of IgE; untreated fixed point with structural accrual frozen. | v1 initial conditions were set in `$MAIN`, which silently overrode every `init()` call (lavage and severity had no effect). v2 uses `$INIT` at the exact fixed point (1-year drift < 1e-15). |
| DDI | Each cited study simulated with its own design: itraconazole 200 mg once daily, victim drug dosed on day 4–5. | v1 gave 1.05× / 1.34× / 1.74× against observed 1.24× / 2.6× / 4.2×, because it had been calibrated at 200 mg BID steady state. |
| Clinical | 17 checks against Agarwal 2018/2022, Stevens 2000, Voskamp 2015, NEBULAMB, Laan 1993, TDM ranges (`abpa_validate()`). | v1: total IgE fell 21 % at 6 weeks on prednisolone (observed 47.6 %); itraconazole gave 11 % (observed ≥ 25 %). v2: 17/17 pass. |
| Shiny | All 31 outputs forced under 3 input sets in `testServer`; then the app was launched and all 10 tabs opened in Chromium. | v1 never started; once the loader was fixed, every multi-drug arm also crashed. v2: 93/93 renders, 0 errors. |
| Map | Node labels compared with v2 parameters; legend semantics checked. | 10 labels updated; SVG and 150 dpi PNG re-rendered (200 nodes, 18 clusters). |
| References | All PMIDs re-fetched; title and first author compared. | 97/97 genuine. One note misattributed: v1 gave 2.6× for oral methylprednisolone (Varis 1998), but the oral value is 3.9× and 2.6× is the IV value. 2 references added (Olkkola 1996, Laan 1993). |

## 2. Defects found in v1
1. The R model did not compile (annotation continuation lines, compartments in `$CAPTURE`, `mread()` pointed at a missing `.cpp`). The scenario builder was commented out.
2. `$MAIN` hard-set every `*_0`, so `init()` overrides were ignored. The Shiny lavage and severity controls did nothing.
3. The CYP3A4 interaction was fitted at BID steady state (I = 0.29) instead of at the study designs (I ≈ 0.27–0.66 on day 4 in v1's own PK). The oral methylprednisolone target was the IV value. The "prednisolone is a prediction" claim rested on the same mismatch.
4. Inhaled budesonide was modelled as entirely swallowed (F 0.11), with no lung route that bypasses first pass.
5. Methylprednisolone t½ was 3.6 h; the observed value is ~2.1 h.
6. IgE kinetics were too slow: plasma-cell t½ was 35 d and about half of production was steroid-insensitive, giving a 21 % IgE fall at 6 weeks against 47.6 % observed.
7. BMD recovery had a t½ of 9.5 years, so loss on prednisolone 10 mg/d accumulated linearly to −25 % at 5 years. Short-term loss was 4× too small against Laan 1993.
8. `CUMO` (cumulative steroid dose) was `dxdt = 0` and was never incremented in R.
9. Shiny: `DT` dependency; `req` masked by `mrgsolve::req`; `c(NULL, ev)` produced a plain list, so every combined arm crashed. Itraconazole was given as one daily double dose.
10. The baseline was relaxed with bronchiectasis accrual switched on, leaving the fast states about 4 % from their fixed point.

## 3. What v2 changed
| Parameter / item | v1 → v2 | Source |
|---|---|---|
| `Ki3A4_itra`, `Ki3A4_oh` | 0.0015 / 0.005 → 0.000244 / 0.000814 mg/L (one scale factor, 0.163) | Olkkola 1996 (IV midazolam CL −69 %) |
| `s3A4h_mpred`, `s3A4g_mpred`, `kel_mpred` | 0.80 / 0.15 / 4.6 → 0.833 / 0.25 / 7.9 | Varis 1999 |
| `s3A4h_pred` | 0.15 → 0.26 | Varis 2000 |
| `s3A4h_bud`, `s3A4g_bud`, new `f_lung` | 0.70 / 0.70 → 0.95 / 0.53; `f_lung` 0.28 | Raaska 2002 |
| `kpc`, `pc0`, `spc` | 0.02 / 0.0538 / 0.0372 → 0.05 / 0.0843 / 0.125 (30 % steroid-insensitive input) | Agarwal 2022 (6-week IgE fall) |
| `kbmd`, `krep_bmd` | 0.00042 / 0.0002 → 0.00275 / 0.00619 | Laan 1993 |
| `$INIT` | replaces the `$MAIN` initial conditions; set to the untreated fixed point | — |
| Driver | `abpa_baseline`, `abpa_run`, `abpa_ddi_trials`, `abpa_validate`, `abpa_ddi_decomposition`, `abpa_omalizumab_ladder`, `abpa_lavage`, `abpa_longterm`, `main_abpa` → `abpa_calibration.csv` | — |
| Python twin + numerical report | removed (stale after the re-fit) | — |

## 4. Key v2 results
- Sanctuary threshold E* = 0.940/d against 0.970/d delivered by itraconazole 200 mg BID. The knife-edge claim survives.
- Omalizumab 375 mg q2w: total IgE ×3.15, free IgE −96 %. Suppression collapses above a baseline IgE of about 2,500–3,000 IU/mL.
- DDI over one year of itraconazole BID: AUC ×1.32 (prednisolone), ×5.4 (methylprednisolone), ×11 (inhaled budesonide). Most of the FEV1 gain in each backbone comes from the interaction, not from antifungal killing. Budesonide + itraconazole: cortisol 5.4 µg/dL.
- Lavage: the sanctuary refills to half in 34 d without drug.

## 5. Remaining misses and limits
- Oral methylprednisolone DDI: 3.1× vs 3.9× (held out). Oral F is 0.85, so the first-pass gain is capped at 1.18×.
- Budesonide t½ ratio: 3.0× vs 3.9×.
- Prednisolone + itraconazole: the 6-week IgE fall is too large (55 % vs 45.5 %) and the exacerbation reduction too small (RR 0.88 vs 0.62). Both are inside their ranges.
- A single deterministic patient: responder rates are not reproduced. `g_p` (intra-plug growth) has never been measured. Inhaled steroid acts only systemically (no topical airway effect). HbA1c and the exacerbation hazard weights are uncalibrated.
- The README body still carries v1 numbers under a pointer note; v2 numbers are in `abpa_validation_output.txt` and this report.
