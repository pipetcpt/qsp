# Chemotherapy-induced peripheral neuropathy QSP model — validation report
# 항암화학요법 유발 말초신경병증 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-14 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8 `testServer`, headless Chromium (Playwright), Graphviz, PubMed E-utilities, DailyMed SPL (oxaliplatin label), PMC full text of IDEA |
| Model version | v1 (34 ODEs; the R file never parsed) → **v1.1** (34 ODEs, PK re-fitted, 7 parameters re-derived in R) |
| Verdict | **FAIL → PARTIAL (v1.1).** v1's R model **had never run**, so every README number came from the Python twin. That twin's PK integrator is 4.5 % off the exact solution, and it shares two PK unit errors with the R file. v1.1 runs and its baseline is exact. PK now matches the label and MMY-3021, and all 7 fits are reproduced in R. Out of sample, the model hits **5/13 test anchors** within 1.5×. Its upper tail (grade ≥ 3, long-term residual) and its schedule-spacing predictions are systematically wrong, and v1 had already listed these as known misses. 40 of 102 PMIDs were wrong. |

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| **Parse (blocking)** | `source()` failed: the model string is single-quoted and two comments in `$TABLE` contain apostrophes (`PATIENT'S`, `diabetic's`). Once patched, `mread` failed on 4 multi-line `@annotated` parameter descriptions. The header itself said the R file was unverified ("use the Python file if you do not have R"). |
| **Python twin used for every number** | The twin uses an operator-split exponential step for PK and RK4 for the biology. For one 85 mg/m² oxaliplatin dose, its deep compartment at day 14 is 6.336 mg, against 6.066 mg exact (matrix exponential; R/lsoda gives 6.0659). That is +4.5 %. Once patched, the R model gave FOLFOX 6-month peak severity 0.220 at day 159 (no coasting), against the README's 0.240 at day 187. The 7 v1 fits therefore did not hold for the model of record. |
| **Oxaliplatin PK units** | The dose was oxaliplatin **mass** (153 mg), but the model and its comments compare concentrations with **ultrafilterable platinum** (49.1 % of the mass). Vss was 950 L against the labelled 440 L. A tissue-bound Pt half-life of "273 days" was written on the map; the label gives 391 **hours**. |
| **Bortezomib PK** | CL was the first-dose value (102 L/h), giving AUC 22.9 ng·h/mL against the 151 measured on day 11 in MMY-3021. The README excused this. SC Cmax was not fitted. |
| **Symptomatic-drug PK** | Duloxetine CL and V are apparent values (CL/F, V/F). The Python twin applied F = 0.5 on top, halving the concentration that `KCS_DUL` was fitted to. The R model never applied pregabalin F. |
| **Observed values** | CAPOX grade ≥ 2 was quoted as "~15 % / ~45 %" (IDEA full text: 14.2 % / 44.9 %), CAPOX grade ≥ 3 as "~3 % / ~11 %" (Table 3: 2.6 % / 8.9 %), and FOLFOX 3-month grade ≥ 3 as 2.7 % (2.5 %). The Shiny validation table listed Bringhen 2010 as "~24 % grade ≥ 2"; the source reports grade 3/4 PN of 8 % (weekly) vs 28 % (twice weekly). The SC bortezomib arm was labelled a "PREDICTION" in `validation_table()`, but `BTZ_JH` is fitted to it. |
| **Virtual population** | The README describes covariates centred on age 60 with a diabetic `RESERVE` decrement of 0.10. The R code centred them on age 50 with a decrement of 0.18, which gives diabetic grade ≥ 2 = 100 %. |
| **README inconsistencies** | §7 gave diabetic peak CS 0.578, while the Python output gave 0.354. The map says "SC halves Cmax"; the measured ratio is 1/11. |
| **Drug-free steady state** | Exact (zero drift over 3000 d). Mass balance and dose trackers are exact. |
| **References** | 61/102 PMIDs resolved to the cited paper. 26 pointed to unrelated papers while the cited paper exists under another PMID. 14 needed manual repair: spliced "A — B" double citations, two unverifiable or non-existent papers ("Smith JA 2016 Neurotoxicology", "Ip V 2012 Anticancer Res"), and a wrong-population paper. |

## 2. Changes in v1.1 · 수정 사항

| # | Change | Why |
|---|--------|-----|
| 1 | Removed the apostrophes; multi-line annotations turned into `//` comments | Parse |
| 2 | Oxaliplatin dosed as platinum (`PT_FRAC` 0.491); PK fitted **exactly** to the label: V1 31.9 L, Q2 819 L/d, V2 220 L, Q3 8.21 L/d, V3 188 L, CL 13.3 L/h → Cmax 0.814 µg/mL, Vss 440 L, t½ 0.43 / 16.8 / 391 h, AUC0-48 4.9 mg·h/L | Unit error and wrong Vss |
| 3 | Bortezomib uses repeated-dose disposition fitted **exactly** to MMY-3021 day 11 (IV 223 ng/mL at 5 min, AUC0-72 151 ng·h/mL; t½ 75 h): V1 5.43 L, CL 14.0 L/h, Q 701 L/d, V2 1023 L (Vss 571 L/m², label 498–1884). `BTZ_KA` 24 → 10.17 /d to match SC Cmax 20.4 ng/mL (tmax 0.4 h) | AUC 6.6× low; SC Cmax 2× high |
| 4 | `F_AB_DUL = DUL_F` (= 1, since CL and V are apparent values); `F_A1_PGB = PGB_F` | F handling |
| 5 | New `cipn_calibrate.R`. The 7 fitted parameters are re-derived in R by threshold-product algebra (S enters only as KDAM × S), in 25 s: `KDAM_PT` 0.3799 → 0.7985, `SIGMA_S` 0.3664 → 0.3619, `PHI_RELIEF` 0.5009 → 0.4822, `KDAM_TAX` 0.1626 → 0.1635, `KDAM_BTZ` 147.6 → 59.06, `BTZ_JH` 1.511 → 1.902, `KCS_DUL` 0.3535 → 0.2920 | Fits must hold on the model of record |
| 6 | `validation_table()`: SC is labelled FIT; CAPOX and weekly bortezomib rows added with exact observed values | Honest labelling |
| 7 | Virtual-population covariates aligned with the README description (age-60 centred, clamped) | Code vs documentation |
| 8 | New `cipn_validate.R` → `cipn_validation_output.txt` (13 sections, ~30 s) | Reproducible numbers |
| 9 | Shiny app: calibration tab lists 7 parameters; validation tab corrected (exact IDEA values, Bringhen grade 3/4, model column); new `cipn_shiny_test.R` | Section 3.4 |
| 10 | References: 24 PMIDs swapped to the exact-title PMID, 16 entries repaired or replaced, 3 added (Bringhen 2010, oxaliplatin label, IDEA Table 3) → 102/105 verified (3 are non-PubMed by design) | Section 3.5 |
| 11 | Map: 7 PK labels corrected (Pt units, t½γ 391 h, repeated-dose bortezomib, SC Cmax ÷11); SVG and 150-dpi PNG re-rendered | Consistent with ODEs and sources |
| 12 | README §4–§9 rewritten with v1.1 R numbers; Python twin marked as historical v1 | Section 3 |

## 3. Results · 결과

### 3.1 Code and numerics
- Compiles under mrgsolve 2.0.1. 34 compartments, 109 parameters. All 18 scenarios run in 0.3 s with no non-finite values; the minimum state is −1.3e-8 (solver noise in PK compartments).
- Drug-free 3000-d drift is exactly 0.
- FOLFOX 6-month peak CS is 0.239504 at default tolerance and also at rtol 1e-11 with hmax 0.01. CUMPT = 1020.0000 mg/m².

### 3.2 PK checks (`cipn_validation_output.txt` §2)

| Quantity | Model | Source |
|---|---|---|
| Oxaliplatin UF-Pt Cmax / Vss / t½ | 0.814 µg/mL / 440 L / 0.43, 16.8, 391 h | label: identical (fitted) |
| Paclitaxel weekly 80: Cmax / AUC | 3.81 µmol/L / 9.2 µmol·h/L | ~3.4 / ~8.5 |
| Paclitaxel q3w 175: Cmax / AUC / T > 0.05 µmol/L | 3.78 / 20.7 / 40.4 h | ~4.3 / ~17.5 / 25–32 h (Cmax low, time above threshold long) |
| Bortezomib IV day 11: C(5 min) / AUC0-72 | 223 ng/mL / 151 ng·h/mL | MMY-3021 223 / 151 (fitted) |
| Bortezomib SC day 11: Cmax / AUC0-72 | 20.4 ng/mL / 154 ng·h/mL | 20.4 / 155 (Cmax fitted, AUC predicted) |
| Duloxetine 60 mg QD | Cmax 42.7, Cavg 24.5 ng/mL, t½ 11 h | CL/F 101 L/h, V/F 1640 L |

### 3.3 Clinical anchors

| Anchor | Observed | Model | Verdict |
|---|---|---|---|
| IDEA FOLFOX 6 mo grade ≥ 2 | 47.7 % | 47.7 % | fitted |
| MOSAIC grade 3 on treatment | 12.4 % | 12.4 % | fitted |
| IDEA FOLFOX 3 mo grade ≥ 2 | 16.6 % | 16.6 % | fitted |
| ECOG 1199 weekly paclitaxel grade ≥ 2 | 27 % | 27.0 % | fitted |
| MMY-3021 IV / SC grade ≥ 2 | 41 / 24 % | 41.0 / 24.0 % | fitted |
| Smith 2013 duloxetine net BPI | −0.73 | −0.73 | fitted |
| IDEA CAPOX 3 mo grade ≥ 2 | 14.2 % | 18.5 % | HIT (1.30×) |
| IDEA CAPOX 6 mo grade ≥ 2 | 44.9 % | 50.1 % | HIT (1.12×) |
| ECOG 1199 q3w paclitaxel grade ≥ 2 | 20 % | 14.5 % | HIT (0.73×) |
| Coasting (FOLFOX 6 / 3 mo) | 4–12 weeks | 4.7 / 9.3 weeks | HIT |
| Plasma NfL rise in CIPN | 3–5× | 4.1× (S = 1) | HIT (KNFL was scaled to this range) |
| IDEA CAPOX 3 mo grade ≥ 3 | 2.6 % | 0.9 % | **MISS** (0.35×) |
| IDEA CAPOX 6 mo grade ≥ 3 | 8.9 % | 13.7 % | **MISS** (1.54×) |
| IDEA FOLFOX 3 mo grade ≥ 3 | 2.5 % | 0.8 % | **MISS** (0.32×) |
| MMY-3021 IV grade ≥ 3 | 16 % | 7.1 % | **MISS** (0.44×) |
| MMY-3021 SC grade ≥ 3 | 6 % | 2.6 % | **MISS** (0.43×) |
| Bringhen 2010 once-weekly grade 3/4 | 8 % | 0.2 % | **MISS** |
| MOSAIC grade 3 at 12 months | 1.1 % | 0.0 % | **MISS** |
| MOSAIC grade 3 at 48 months | 0.7 % | 0.0 % | **MISS** |

**5/13 test anchors hit**, plus 7/7 fitted anchors. IDEA DFS is reproduced, but `ONC_N0` and `ONC_ALPHA` were set from it, so it is not counted.

The misses share two causes. v1 had already stated both (the README's §5 known misses). v1.1 confirms them in R and now reports them with the exact observed values:
1. **The upper tail is too thin, and regrowth is too complete.** A single lognormal susceptibility, with σ pinned by the 6-month grade ≥ 3 arm, makes grade ≥ 3 too rare everywhere else. Near-complete axon regrowth (DRG neuron loss only ~1 % at the median) erases the long-term residual. The parameter that would fix both, `KNEURON`, has no human data.
2. **Schedule spacing is over-rewarded.** Inter-dose recovery of mitochondria and transport is nearly complete. As a result, q3w FOLFOX at a matched 1020 mg/m² falls to 15.5 % grade ≥ 2, once-weekly bortezomib to 4.3 %, and 45 % cryotherapy to 4.4 % (trials show roughly halving).

Also recorded: `RESERVE` is over-leveraged (a 6 % reduction takes grade ≥ 2 from 47.7 to 69.2 %), and the pregabalin effect (−1.30 BPI, as large as duloxetine) is an unfitted assumption that RCT evidence does not support.

### 3.4 Shiny
- `cipn_shiny_test.R` runs `shiny::testServer` over 5 input configurations (default FOLFOX; paclitaxel q3w + duloxetine; weekly SC bortezomib; FOLFOX + cryotherapy + pregabalin + diabetic preset at S = 2; population-incidence and therapeutic-index buttons). It renders **99/99 outputs with 0 errors**.
- The app was launched with `runApp` and driven in headless Chromium (Playwright). All 12 tabs opened with **0 visible output errors**; there was one console error, most likely the missing favicon.

### 3.5 References
`scripts/validate_refs.py`: **102/105 verified**. The remaining 3 (mrgsolve website, DailyMed label, PMC full text) are not PubMed records by design. Calibration sources checked against primary text:
- IDEA (PMC full text): grade ≥ 2 and Table 3 grade ≥ 3.
- ECOG 1199 abstract: 27 % vs 20 %.
- Bringhen 2010 abstract: 8 % vs 28 %.
- Reece 2011 abstract: CL 102–112 L/h on the first dose, 15–32 L/h on repeat dosing.
- Oxaliplatin label §12.3: Cmax, Vd, half-lives, CL.

### 3.6 Map
278 nodes, 16 clusters, 369 edges. Inhibition semantics (green dashed or labelled edges) are consistent. 7 PK labels were corrected and the map re-rendered.

## 4. Files · 파일

`cipn_mrgsolve_model.R` (v1.1), `cipn_calibrate.R` (new), `cipn_validate.R` and `cipn_validation_output.txt` (new), `cipn_shiny_app.R`, `cipn_shiny_test.R` and `cipn_shiny_test_output.txt` (new), `cipn_references.md`, `cipn_qsp_model.dot/.svg/.png`, `README.md`, and `cipn_reference_model.py` (header note only, v1 kept for the record).
