# Alkaptonuria QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), `shiny::testServer` (UTF-8 locale), Graphviz 2.43, PubMed E-utilities + PMC full text |
| Model version | v1 (2026-12-09 rewrite, "60 ODEs, 24 scenarios") → **v2** (this validation, 59 ODEs) |
| Verdict | **v1: partial.** It compiled, ran and had 131/131 correct PMIDs and an unusually honest list of its own misses, but its central "Balance 3" claim rested on a mis-paired data point, it predicted 99.8% keratopathy in 4 years where SONIA 2 saw 14.5%, and the Shiny PK tab and mass-balance table crashed. **v2 passes:** 9/10 calibration anchors within ±25% and 23/24 validation targets within their ranges; the one miss is recorded in §5. |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `source("aku_mrgsolve_model.R"); main_aku()` — anchors, 24 validation targets, dose×diet grid, endpoint gap, 13-age headroom scan, 24 scenarios, writes `aku_calibration.csv` (~25 min). | v1 and v2 compile and run |
| ODEs | Units (days from birth; µmol, µmol/L, L). Mass balance of the Phe/Tyr flux (exits/intake 0.984, the remainder is the Phe side-exits). Every concentration clamped at zero before entering a Michaelis–Menten denominator. Order of `$TABLE` evaluation. | one evaluation-order bug and one mislabelled state fixed (§2) |
| Calibration | Every on-treatment anchor re-read from the source tables (Ranganath 2022 *JIMD Rep* Table 2, PMC8743340; NIH trial full text, PMC3148330; SONIA 1/2 abstracts). Re-fitted by Nelder–Mead on log parameters. | 9/10 anchors, 23/24 targets |
| Shiny | 32 outputs forced in `shiny::testServer` under 3 input sets, including the headroom, scenario and validation buttons; app launched in headless Chromium. | 84/84 renders; 0 output or page errors |
| Map | DOT checked for inhibition semantics and for the v1 numbers that v2 refutes; re-rendered to SVG and 150 dpi PNG. | 17 inhibitory edges given `arrowhead=tee`; 3 labels corrected |
| References | Every PMID fetched with `esummary`; first author, year and title compared with the citation. | 131/131 resolve to the cited paper (one StatPearls entry carries its update year) |

## 2. Defects found in v1

1. **The urine/serum divergence was built on mismatched visits.** v1 anchored serum HGA on 10 mg to 2.23 µmol/L and urinary HGA to 181 µmol/day. In the source table (Ranganath 2022, Table 2) 181 is the **12-month** urine mean, while 2.23 is the **48-month** serum mean — a visit at which adherence had drifted and the urine mean had risen to 1,542 µmol/day. Paired correctly (12 months), 10 mg lowers urine by 99.5% and serum by 97.5% (0.74 µmol/L), and 2 mg lowers urine by 94% and serum by 83%. The apparent clearance is then similar at both doses (≈245 and ≈288 L/day), so the "no single clearance model can satisfy all four numbers" argument in the v1 README disappears. To fit the mismatched pair, v1 had made the organic-anion competition term (`KI_OAT` 11.8 µmol/L) about six times too strong. Consequences:
   - v1 predicted serum HGA of 15.1 µmol/L on 2 mg (a 47% fall); the NIH 3-year trial measured a 95% fall in plasma HGA on 2 mg, with most samples below the limit of quantitation.
   - v1 predicted that **1 mg/day raises serum HGA** (28 → 33 µmol/L) and listed this as a testable clinical prediction. It was an artefact of the over-strong competition term. v2 gives a 56% fall at 1 mg.
   - v1 stated that serum HGA falls 92.6% on 10 mg and that the residual pigmentation rate is therefore 25 times what the urine suggests. The matched-visit ratio is about 5 times.
2. **Keratopathy was almost certain.** The hazard `0.02·((CORTYR−0.28)/0.28)^1.5` gave a 4-year cumulative incidence of 99.8% on 10 mg (SONIA 2: 10/69 = 14.5%). This had never been compared with data. v2 fits one scale parameter to SONIA 2 and predicts the NAC 2 mg + dietitian cohort (3/60 = 4.9%) as a held-out check: 5.0%.
3. **Untreated tyrosine was 43 µmol/L** (SONIA 2 baseline 65, NAC 54), because HPD capacity was too high relative to its Km. All fold-rises (tyrosine, HPPA) were inflated by ~1.4 as a result; this was the main cause of v1's recorded 1.7-fold HPPA miss.
4. **`$TABLE` used the pain score before computing it.** `CAKUSSI` was evaluated on a line above `PAINVAS`. Because mrgsolve hoists `$TABLE` doubles to file scope this compiled, and every cAKUSSI value used the pain score of the previous output record.
5. **A state labelled "counterfactual untreated cAKUSSI" (`CFAKC`) integrated the treated patient's domain scores.** It was not used by any output; it was removed.
6. **The untreated shadow patient under-counted pigment by 13%** (fudge factor `FHGACF` 0.83, competition term evaluated at a tyrosine of 54), so untreated scenarios reported −13% "pigment spared". v2 sets the factor from the model's own untreated urine/intake ratio (0.937); the residual bias is 2%.
7. **Validation target errors.** The SONIA 2 control cAKUSSI slope was given as 0.239 points/month; the source (Ranganath 2022, Table 4) reports 0.30. The tyrosine target "620 µmol/L on 0.7 g/kg protein" had no source in the reference list and was dropped. The serum HPPA fold-rise (14.65) could not be re-verified against the source and was removed from pass/fail.
8. **Shiny.** The PK tab plotted `TIME`, which mrgsolve does not return (`time`), so it always errored. The mass-balance table looked columns up by Korean name with `$`, which returns `NULL` outside a UTF-8 locale. Both fixed.
9. **Map.** No inhibitory edge used a tee arrowhead — NSAID → synovitis, diet → tyrosine load, HPD occupancy → HPD, tyrosine → PAH (product inhibition), OAT competition → HGA clearance and 12 others were drawn as activating arrows. Three node labels repeated the refuted −92.6% figure and the confounded keratopathy reading.

## 3. What changed in v2

- **Re-calibration (§4).** Seven pathway parameters re-fitted to ten anchors that all come from the same visit as their source study: `KI_NT` 0.0112 → 0.0159 µmol/L, `HNT` 1.45 → 1.50, `KI_OAT` 11.8 → 68.3 µmol/L, `CLHGA0` 1,968 → 1,173 L/day, `SRC_INS` 7.5 → 47.6 µmol/day, `VHPD` 424,215 → 299,700 µmol/day, `VCONJ` 11,900 → 5,588 µmol/day. The nitisinone-insensitive HGA source, which v1 reported as "rejected by the data", is needed once the anchors are matched: it sets the 0.74 µmol/L floor on 10 mg.
- **Keratopathy hazard** re-parametrised (`KKER`, `KERTH`, separate `KERVIS` for the visible-crystal flag).
- **`validate_aku()`** now returns 24 targets, each with source, acceptance range, and a FITTED / held-out / structure label; `main_aku()` writes the anchors and targets to `aku_calibration.csv` and no longer re-fits by default.
- Fixes 4–8 above; README, references notes and map updated.

The model structure — the three balances, the irreversible pigment integral, the two damage channels — was checked and kept. It is internally consistent and the v1 natural-history and trial-slope results survive re-calibration.

## 4. Calibration and validation result

**Anchors (fitted): 9/10 within ±25%.**

| Anchor | Model | Reported | Source |
|---|---|---|---|
| u-HGA24 untreated / 1 / 2 / 4 / 8 mg, 4 wk (µmol/day) | 31,302 / 3,044 / 1,206 / 471 / **199** | 31,530 / 3,260 / 1,440 / 570 / 150 | SONIA 1 |
| serum HGA, tyrosine untreated (µmol/L) | 28.0, 60.5 | 28.3, 54–65 | SONIA 2 / NAC baselines |
| serum HGA, tyrosine on 10 mg, 12 mo | 0.78, 1,064 | 0.74, 918 | SONIA 2 |
| serum HGA residual on 2 mg, 12 mo | 0.19 | 0.165 | NAC |

**Validation targets: 23/24 within range** (full table in `aku_calibration.csv`).

| Domain | Pass | Values (model vs reported) |
|---|---|---|
| Biochemistry, held out | 7/7 | urine residual 10 mg 0.50% vs 0.5%, 2 mg 3.8% vs 6%; serum residual 10 mg 2.8% vs 2.5%; serum HGA falls on 1 mg (44% of untreated); nitisinone 1.15 vs 1.26 µmol/L (2 mg) and 5.7 vs 4.3 (10 mg); tyrosine ratio 10/2 mg 1.04 vs 1.12 |
| Structure | 2/2 | mass balance 0.984; cartilage pigment does not fade |
| Natural history | 6/6 | disc calcification 33.9 y, pain onset 32.3 y, 50% joint replacement 49.7 y, aortic valve 51.6 y, stones 59.3 y (Phornphutkul 2002: ~30, ~30, 55, 54, 64); untreated cAKUSSI at 49 y 66.8 (baseline AKUSSI 73–87) |
| Trial endpoints | 7/7 | SONIA 2 slopes 0.29 vs 0.30 (control) and 0.05 vs 0.06 (10 mg); NAC 2 mg slope 0.10 vs 0.19; 48-month difference −11.4 vs −8.6 (CI −16.0 to −1.2); aortic Pmax slope difference −0.057 vs −0.0093 mmHg/y (null); keratopathy 14.5% (fitted) and 5.0% vs 4.9% (held out); ascorbate removes 2.8% of pigment |
| Pigment reversal | 0/1 | skin/ear fade over 2 years on 10 mg 0.6% vs ~20% |

## 5. Misses and limits

1. **Visible skin/ear pigment does not fade (0.6% vs ~20% in 2 years).** The visible-pigment state integrates the skin pigment stock, which itself turns over with a 6-year half-life, so it keeps rising after deposition has stopped. Fixing it means replacing the two-stage integral with a direct read-out, which changes the clinical cAKUSSI domain; left as a recorded miss.
2. **Anchor miss: 8 mg urine HGA 199 vs 150 µmol/day (+33%).** There is a trade-off: widening the tyrosine escape routes lowers 10 mg tyrosine (1,064 vs 918) but also lowers HPLA, which weakens the competition term and drops 10 mg serum HGA below its anchor.
3. **Early events are 3–4 years late and joint replacement 5 years early.** One Hill function cannot place disc calcification in the third decade and joint replacement in the sixth; unchanged from v1, but now inside the acceptance ranges.
4. **The NAC 2 mg slope is at the low end (0.10 vs 0.19).** The model's NAC arm uses 56 g protein as a stand-in for dietetic management, which lowers both tyrosine and HGA production.
5. **Long-horizon keratopathy is high.** The hazard is constant while tyrosine is high, so 40 years of 10 mg on 70 g protein gives a cumulative probability of ~0.85. Keratopathy is reversible and is managed when it appears; the cumulative-hazard read-out is a measure of exposure, not of permanent harm.
6. The model is deterministic. One random effect (mechanical load) exists and is zeroed in every comparison.

## 6. Shiny

The app sources the model file, so the dashboard and the model cannot drift. All 26 main outputs were forced in `shiny::testServer` under three input sets (10 mg from 25 y; 2 mg from 46 y with 56 g protein, 80% adherence and an NSAID; untreated with 3% residual HGD and 3× renal decline), plus the six outputs behind the headroom, scenario and validation buttons: **84/84 renders, 0 errors** (UTF-8 locale). The app was then launched and 10 of its 12 tabs opened in headless Chromium (the two button-driven tabs are covered by `testServer`): 0 `shiny-output-error`, 0 page errors. The two crashes found in v1 (PK plot, mass-balance table) are fixed, and the text on the urine/serum gap now quotes the matched-visit numbers.

## 7. Files

| File | State |
|---|---|
| `aku_mrgsolve_model.R` | v2 — 59 ODEs, re-fitted parameters, keratopathy hazard, 24 sourced validation targets, `$TABLE` order fixed |
| `aku_calibration.csv` | new — anchors and validation targets with sources, ranges and pass/fail |
| `aku_shiny_app.R` | two crashes fixed, urine/serum text corrected |
| `aku_qsp_model.dot` / `.svg` / `.png` | 17 inhibitory edges as tees, 3 labels corrected, re-rendered |
| `aku_references.md` | 131/131 verified; notes on `SRC_INS`, keratopathy and the resolved disagreements updated |
| `README.md` | sections 2–5 updated to v2 |

## 8. Disclaimer

This model is for research and teaching. It is not a clinical decision tool and does not replace specialist care for alkaptonuria or for nitisinone-associated tyrosinaemia.
