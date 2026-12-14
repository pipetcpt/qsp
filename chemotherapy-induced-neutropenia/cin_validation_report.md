# Chemotherapy-induced neutropenia / febrile neutropenia QSP model — validation report
# 항암화학요법 유발 호중구감소증 · 발열성 호중구감소증 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-14 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.16 `testServer`, headless Chromium (Playwright), Graphviz 2.43.0, PubMed E-utilities |
| Model version | v1 (52 ODEs in R, though the header said 53; 18 scenarios kept as comments) → **v1.1** (54 ODEs; scenarios in `cin_scenarios.R`) |
| Verdict | **FAIL → PASS with recorded misses (v1.1).** v1's R model **never parsed**. Once patched to run, it held a pre-calibration parameter set that disagreed with every README number: P(FN) on docetaxel 100 was 0.9 % (Vogel 2005: 17 %). Those README numbers came from the Python twin. v1.1 moves the R model onto the calibrated set and reproduces the Python results. It also fixes negative platelet counts, trilaciclib PK and dosing, the tumour kill (declared but never applied) and the Shiny app's divergent agent table. It hits **8/12 test anchors** within 1.5× or within the guideline band, plus 4/4 fitted anchors. |

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| **Parse / compile (blocking)** | `mread()` failed on the first multi-line `@annotated` description (`PHI_PE`), and on lines holding several parameters (`A_CL : 37.8 : L/h  A_V1 : ...`, `B_FCYC : 0.60 : B_HSC : ...`). Patched, it failed again because **`D_HSC` collides with mrgsolve's reserved `D_<cmt>` alias** (`HSC` is a compartment). The C++ step then failed on comma-separated `double` declarations (`gF, gKA, ...`, `eA = ..., eB = ...`). The R model had never been run. |
| **Parameters (blocking)** | The README states that every number came from `cin_reference_impl.py`. The R `$PARAM` held an older set: `SENS_GLOBAL` 1 vs 2, docetaxel slope 15.9 vs 108.7, `EMAX_AMP` 0.357 vs 0.10, `EMAX_KTR` 3 vs 1, `KDAM_BAR` 0.55 vs 0.011, `HFN_K` 1.3e-3 vs 7.3e-3, `KKILL_B` 0.62 vs 0.171, IL-6/CRP/temperature gains 3–5× apart. The header even said "SENS_GLOBAL = 2.0" while `$PARAM` said 1.0. Patched to run, v1 gave docetaxel 100 → P(FN) **0.009** (Vogel 2005: 0.17), DSN 2.3 d; EP DSN 0 d (Daniel 2021: 4 d); CAE P(FN) 0.049. |
| **Three agent tables** | The model file's usage block, the Shiny app and the Python twin carried different slopes. For example, carboplatin's platelet ratio was 4.42 in the model file, 0.94 in the app and 6.10 in Python; the docetaxel slope was 15.9 in the model file and 108.7 in the app. The app therefore combined Python slopes with the R file's uncalibrated globals. |
| **Platelets** | With `PHI_PE = 1` the whole platelet influx is stem-derived and does not scale with the pool, so an unclamped `(1 − E)` subtracted a **fixed** flux. GCb drove platelets to **−39 × 10⁹/L** in R. The Python report printed this as "0" in A3. |
| **Trilaciclib** | PK was CL 32 L/h, Vss 138 L. The COSELA label gives CL 158 L/h, Vss 1130 L, t½ ≈ 14 h, so v1's AUC was 5× too high and Cmax ~6× too high. The day-0 dose is given at t = −0.5 h, and **every event at t < 0 was filtered out**, in both R and Python. The cycle-1 day-0 trilaciclib dose was therefore never given, and in later cycles it was given twice when two agents shared day 0. |
| **Tumour** | `LOGKILL`, `RES_KILL` and `DOSEMULT` were declared but never used in R, so the tumour only grew and the "dose-intensity price list" tab showed the same tumour for every dose. |
| **Other code** | `CGCSF` divided by the pegfilgrastim volume even for filgrastim (1.9× high). Scenario S18 "low reserve" never set `RESERVE`, so it equalled S07. The Shiny "marrow output" panel plotted the storage-pool size (TR3), not an output flux. |
| **Drug-free steady state** | Exact, after the fixes: max drift 2.3e-8 over 60 d. |
| **References** | 114/114 PMIDs resolve to the cited paper (3 only differ by title truncation). The anchor quotes for Crawford 1991, Green 2003, Vogel 2005 and Weiss 2019 match the abstracts. Weiss 2019's abstract indeed gives no DSN numbers, as the file says. |
| **Map** | 232 nodes, 19 clusters, inhibition edges semantically correct. It had no node for the platelet mechanism that v1.1 adds. |

## 2. Changes in v1.1 · 수정 사항

| # | Change | Why |
|---|--------|-----|
| 1 | `$PARAM` rewritten: one parameter per line, `*_HSC` → `*_STEM`; declarations one per statement | Parse/compile |
| 2 | `$PARAM` = Python `CALIBRATED` set (globals, hazard, barrier, infection, stem, per-agent slopes) + new `SENS_ERY` | R now reproduces the README numbers (Section 3.4) |
| 3 | Platelet influx clamped, plus a new state **`MKD`** (megakaryocyte-progenitor damage, `KMK_DAM` 0.02, recovery t½ ≈ 11.5 d); carboplatin `slopeP` 10, gemcitabine 1.696 (fit: mono nadir 130) | v1 went negative. Killing PROLP alone floored the nadir at ~205. A self-renewing PROLP behind the TPO integrator rebounded to 2,000–10,000 × 10⁹/L. MKD is stable. |
| 4 | Trilaciclib PK from the label (CL 158, V1 150, V2 980, Q 71 → t½ 14 h; AUC 2.56 vs dose/CL 2.66 mg·h/L); `T_IC50` 0.115 → **0.008 mg/L** (~18 nM), `T_IMAX` 0.76 → 0.85, fitted to Daniel 2021 (EP + atezolizumab, DSN cycle 1 0 vs 4 d) | v1 PK was off 5×. With label PK and the v1 IC50, trilaciclib saved only 0.4 d. |
| 5 | Tumour kill implemented as a `KILLD` pulse (time integral = LOGKILL × dose multiplier) | v1 never applied a kill |
| 6 | `CGCSF` uses the selected product's volume; eflapegrastim added as `GTYPE = 3`; new captures `CTRIL` and `MOUT_REL` (marrow output flux / baseline) | Output correctness |
| 7 | New `cin_scenarios.R` (single agent/regimen library, event builder with a 12-h pre-chemo window, 21 scenarios incl. S09b Green filgrastim, S19 AC, S20 TAC, S18 with `RESERVE = 0.75`) | One source of truth for the app and the validation; trilaciclib day-0 dose now given once per day |
| 8 | New `cin_validate.R` → `cin_validation_output.txt` | Reproducible validation |
| 9 | Shiny: sources `cin_scenarios.R`; marrow-output panel plots the flux; P(FN) from the re-zeroed output; extra summary row removed; new `cin_shiny_test.R` | Section 3.5 |
| 10 | References: #115 Daniel 2021 (anchor) and #116 COSELA label added | New anchors |
| 11 | Map: `MKD` node and edges added; SVG and 150-dpi PNG re-rendered | Consistent with the ODEs |
| 12 | README: v1.1 banner, deliverables, trilaciclib table recomputed in R, usage | Section 3 |

## 3. Results · 결과

### 3.1 Code and numerics
- Compiles under mrgsolve 2.0.1; 54 compartments. All 21 scenarios run in 0.5 s with no non-finite values. Minima across all runs: ANC 0.147, PLT 116, Hb 11.7 (no negatives).
- Solver: on CAE, hmax 0.25 vs 0.05 at rtol 1e-10 gives an identical nadir (0.16939), DSN (4.6892 d) and cumulative hazard.
- Drug-free 60-d drift is 2.3e-8. The baseline hazard alone gives P(FN) 0.010 per 21-d cycle; this is the Vogel pegfilgrastim-arm floor, by construction.

### 3.2 PK checks

| Quantity | Model | Reference |
|---|---|---|
| Docetaxel 100 mg/m² 1-h Cmax | 2.3 µg/mL; AUC = dose/CL exactly | ~3–4 µg/mL reported (Bruno 1998 population); slightly low, so recorded |
| Trilaciclib AUC per 240 mg/m² dose | 2.56 mg·h/L | dose/CL 2.66 (label CL 158 L/h) |
| Pegfilgrastim 6 mg Cmax / tmax | 175 ng/mL / 29 h; < 1 ng/mL from day 8.9 | Roskos 2006: target-mediated, ANC-dependent clearance |
| Filgrastim 5 µg/kg Cmax | 8.2 ng/mL at 2.7 h | Label range 4–49 ng/mL for 3.45–11.5 µg/kg |

### 3.3 Clinical anchors (`cin_validation_output.txt`, Section 4)

| Anchor | Source | Observed | Model | Verdict |
|---|---|---|---|---|
| Docetaxel 100 q3w, P(FN) c1 | Vogel 2005 | 0.17 | 0.170 | fitted |
| Docetaxel 100 + pegfilgrastim d2, P(FN) | Vogel 2005 | 0.01 | 0.010 | fitted |
| EP + trilaciclib, DSN c1 | Daniel 2021 | 0 d | 0 d | fitted |
| Gemcitabine mono platelet nadir | ref. impl. anchor | 130 | 130 | fitted |
| CAE, DSN c1 | Crawford 1991 | 6.0 d | 4.69 d | HIT (0.78×) |
| CAE + filgrastim d4–17, DSN c1 | Crawford 1991 | 1.0 d | 1.59 d | **MISS** (1.59×) |
| CAE ×6, P(≥1 FN) placebo | Crawford 1991 | 0.77 | 0.86 | HIT |
| CAE ×6 + filgrastim, P(≥1 FN) | Crawford 1991 | 0.40 | 0.26 | **MISS** (0.64×) |
| AT + pegfilgrastim, DSN c1 | Green 2003 | 1.8 d | 0.00 d | **MISS** |
| AT + daily filgrastim, DSN c1 | Green 2003 | 1.6 d | 1.46 d | HIT |
| EP placebo, DSN c1 | Daniel 2021 | 4 d | 4.40 d | HIT |
| TAC, P(FN) c1 (> 0.20) | NCCN / BCIRG 001 | > 0.20 | 0.212 | HIT |
| AC q3w, P(FN) c1 (0.10–0.20) | NCCN | 0.10–0.20 | 0.193 | HIT (top of band) |
| Intact marrow + filgrastim ×5 d, ANC fold | Dale 2018 / Lord 1989 | ~5× | 1.9× | **MISS** |
| Carboplatin AUC5 mono, platelet nadir | ref. impl. anchor | 110 | 141 | HIT (1.28×); floor ~135 at any slope |
| CAE ×6, Hb nadir | ref. impl. soft anchor | 9.5 | 11.7 | HIT (1.23×), but shallow |

The four misses are the ones the v1 Python report already listed (A1). Moving to R does not change them:
- G-CSF timing sensitivity is too steep: peg on day 2 removes all severe neutropenia, while filgrastim from day 4 leaves too much.
- The products are ranked in the wrong order (peg better than filgrastim; Green 2003 found the reverse).
- The intact-marrow G-CSF response is about half of what is observed (`EMAX_AMP` 0.10 is a compromise).

Crawford's FN endpoint is fever with ANC < 1.0, over all cycles, so the 6-cycle comparison is only approximate.

### 3.4 Cross-check against the Python reference
`cin_validate.R` Section 6 re-runs the 11 regimens of Python analysis A3 in R:
- **8 regimens agree** to within 0.003 (nadir), 0.04 d (DSN) and 0.005 (P(FN)).
- **GCb, EP and pac175q3w differ slightly** (DSN −0.31, −0.08 and −0.16 d). The likely cause is the v1.1 clamp on the non-renewing (stem-derived) influx terms, which matters only while the drug effect exceeds 1 for long.

The README's other sections (A2–A14) therefore stand for R v1.1, except the platelet nadirs. The trilaciclib table (section 7) was recomputed: GCb 6.22 → 0 d, EP 4.40 → 0 d, topotecan 5.35 → 4.99 d, AC 4.25 → 3.65 d. The qualitative claim survives: benefit is largest near the 0.5 threshold, and topotecan gains least.

### 3.5 Shiny
- `cin_shiny_test.R` sets 5 input configurations (default CAE; docetaxel + peg × 3 cycles; EP + trilaciclib + dex + levofloxacin with a 4-way comparison; ddAC × 6 + eflapegrastim at reserve 0.6; GCb + filgrastim at GFR 40). It renders all 17 outputs each time: **85/85, 0 errors**.
- The app was also launched with `runApp` and driven in headless Chromium. All 9 tabs were opened: 0 output errors, 12 plots rendered, 0 browser console errors.

### 3.6 Remaining limitations
- **Absolute DSN.** DSN saturates in this topology (the README's stated trade-off). Dose reduction 100 → 75 % changes P(FN) only 0.170 → 0.163, which understates the clinical dose–FN relationship.
- **Fever.** The infection/fever layer is deterministic. Every untreated typical patient on CAE/EP/TAC reaches 39.8 °C, even though P(FN) is 0.2–0.3. Read the temperature as the typical-patient trajectory, not a probability.
- **Assumed parameters.** Trilaciclib V1, `KMK_DAM`/`KMK_REC`, `SENS_ERY` and the tumour layer are assumed. The trilaciclib fit rests on one arm pair, and GCb protection is an extrapolation.
