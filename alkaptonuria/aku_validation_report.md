# Alkaptonuria QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities, Europe PMC full text |
| Model version | v1 (2026-07, "60 ODEs, 24 scenarios") → **v2** (this validation; same 60 ODE states, days from birth) |
| Verdict | **v1: partial.** It compiled, ran, reproduced its own README to the digit and had a sound three-balance structure with 131 genuine references. But its serum-HGA calibration mixed a 48-month serum mean with a 12-month urine mean, which made the HGA-clearance competition term ~3× too strong (serum HGA on 2 mg 15.1 vs 4.33 µmol/L) and produced two headline claims that do not hold (a 25-fold urine/serum gap; low-dose nitisinone *raising* serum HGA). Keratopathy risk was 96 % in 4 years on 10 mg (observed 14.5 %), the untreated "counterfactual" spared 6.9 % pigment with no drug, one $TABLE line read a value before assignment, and the 24 scenarios took over 30 minutes. **v2 passes:** 11 calibration anchors (all within 0.84–1.37×), 23/23 held-out checks inside their literature ranges, full run 46 s, Shiny 96/96 renders. |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | v1 run as shipped (`main_aku(do_calibrate = FALSE)`); v2 run end to end with `Rscript aku_mrgsolve_model.R` (steady state, anchors, held-out validation, dose × diet grid, endpoint gap, headroom scan, 24 scenarios; writes `aku_calibration.csv`). | v1 compiled and reproduced its README; its scenario section was stopped after 30 min. v2 runs in 46 s. |
| ODEs | Units (days, µmol, µmol/L, L). Untreated fixed point with renal ageing switched off (age 21–25). Whole-pathway mass balance. Daily dosing vs zero-order input over 15 years. | Max drift of 7 fast states 1.4 × 10⁻⁵; mass balance 1.0002; infusion approximation changes cAKUSSI −0.07 %, cartilage pigment −0.01 %, P(joint replacement) −0.4 %, trough serum HGA −1 %. |
| Calibration | 11 anchors: SONIA 1 4-week u-HGA24 at 0/1/2/4/8 mg, untreated sHGA, and paired 12-month sHGA, u-HGA24 and sTYR for NAC 2 mg and SONIA 2 10 mg (PMID 35028273 Table 2, read in full text). Nelder–Mead on 6 log-parameters (`fit_aku()`), CLNT fixed to SONIA 2 serum nitisinone. | Objective 0.019; ratios 0.84–1.37 (8 mg at 4 weeks is the worst). |
| Held-out | 23 checks with literature range and source (`validate_aku()`): serum/urine falls at 1, 2, 10 mg, tyrosine, nitisinone level, HPPA, five natural-history ages, cAKUSSI level and three slopes, SONIA 2 difference, valve, ascorbate, ear and articular pigment. | 23/23 within range (one, ear pigment, is now a calibration because KTEAR was set from it). |
| Shiny | All 32 outputs forced in `shiny::testServer` under 3 input sets with the 4 action buttons (96 renders). Then launched in headless Chromium, all 12 tabs opened with the head-room scan, 24 scenarios and validation run. | 96/96 renders; 0 `shiny-output-error`; 0 page errors. |
| Map | Checked numbers on nodes and edges against the abstracts and v2 outputs; corrected 7 labels, added the ear-pigment reversal node, re-rendered SVG and 150 dpi PNG. | 222 nodes, 23 clusters. |
| References | All 131 PMIDs re-fetched with PubMed esummary; title and first author compared (own parser, because `scripts/validate_refs.py` does not parse this file's `*Title*` format and reported 6/136). Key numbers re-read in abstracts/full text. | 131/131 genuine and matching. 2 calibration targets had no source in the list and were dropped; 1 target misread its source and was corrected. |

## 2. Defects found in v1

### Calibration and claims
1. **Serum HGA targets came from a different visit than urine targets.** v1 fitted u-HGA24 on 10 mg to the 12-month SONIA 2 mean (181 µmol/day) but sHGA on 10 mg to the 48-month mean (2.23 µmol/L; SD 5.99, inflated by non-adherent patients whose urine mean at 48 months was 1,542 ± 6,166). The NAC 2 mg pair was likewise taken at 48 months (3.86). With same-visit 12-month values (4.33 and 0.74 µmol/L) apparent HGA clearance on treatment is 288 L/day on 2 mg and 245 L/day on 10 mg — the same — and about a quarter of untreated (~1,130). v1's README section 4.3① ("no single clearance can satisfy these four numbers; this is not a parameter problem") was an artefact of mixing visits.
2. **The competition constant was ~3× too strong.** With `KI_OAT` = 11.8 µmol/L, sHGA on 2 mg at 12 months was 14.4 (observed 4.33) and on 10 mg 1.62 (0.74). Refitted: 63.7.
3. **"Low-dose nitisinone may worsen pigmentation"** (v1 prediction 5.2-2: 1 mg raises sHGA 28 → 33) followed from defect 2. v2 gives a 58 % fall at 1 mg. Withdrawn.
4. **"Serum HGA falls only 92.6 %, a 25-fold gap from urine"** — the central Balance-3 claim, repeated in the map, the Shiny help text and the R header. At 12 months the observed and v2 figures are 97.6–97.7 % (serum) vs 99.5 % (urine): residual 2.3 % vs 0.5 %, a 4.6-fold gap. The qualitative point survives; the number did not.
5. **Two held-out targets had no source in the reference list** (tyrosine 620 µmol/L on 10 mg at 0.7 g/kg protein; SONIA 2 control slope 0.239/month). Replaced by the sourced 0.30/month (PMID 35028273) and dropped, respectively.
6. **One target misread its source.** "Skin pigment fades ~20 % in 2 years on 10 mg" cites PMID 32904992, which reports a 19.1 % fall of ear-cartilage biopsy pigment over ~4 years on 2 mg. v1's ear turnover (t½ 32 y) gave 6 %; v2 sets `KTEAR` (t½ 13 y) to give 15.8 % and records this as calibration, not validation.

### Equations and code
7. **One-record lag in cAKUSSI.** In `$TABLE`, `CAKUSSI` used `PAINVAS` one line before `PAINVAS` was assigned; mrgsolve declares captured variables globally, so it compiled and silently read the previous output record's pain score.
8. **Keratopathy hazard 25× too high.** Coefficient 0.02 gave a 96 % cumulative probability over SONIA 2's 4 years on 10 mg (observed 10/69 = 14.5 %) and 73 % for the NIH 3-year 2 mg trial. Re-scaled to 9 × 10⁻⁴ (13.8 %); the NIH arm now gives 5.8 %.
9. **The untreated counterfactual was not the untreated patient.** The shadow patient used a textbook tyrosine of 54 µmol/L and an HGA fraction of 0.83, so with no drug at all S01 reported 6.9 % "pigment spared". Re-anchored to 0.0 % (±0.05 %); still approximate when diet or genotype change (S18, S20), so the README compares scenarios by simulated pigment.
10. **`FLUXIN` omitted the 5 g/day protein floor** used in `$ODE` (mass-balance display only).
11. **Run time.** 70-year scenarios dosed once daily (≈ 16,000 dose events each) took > 30 minutes for the scenario section. v2 replaces daily dosing beyond 2 years by the same amount as a zero-order input into the gut depot (t½ 2.6 days ≫ 1-day interval; differences above), unless `daily = TRUE`.
12. **The driver re-calibrated on every run** with a coordinate search starting from values different from `$PARAM`, so the Shiny app (which used `$PARAM`) and the printed results used different parameters. v2 writes the fitted values into `$PARAM`; re-fitting is optional (`main_aku(do_calibrate = TRUE)`).

### Shiny app
13. Required `DT`, which is outside the library's stack (replaced with `renderTable`).
14. The PK tab plotted `TIME`, which mrgsolve output does not contain (`time`): the plot errored on every input.
15. The mass-balance table addressed Korean column names with `$`, which failed under a non-UTF-8 locale and blanked the table.

### Map
16. Seven labels carried the v1 numbers (−92.6 %, 782 vs 875 µmol/L, "target occupancy 96 %/99 %", "use −92.6 %, not −99.7 %").

## 3. What v2 changed

| File | Change |
|------|--------|
| `aku_mrgsolve_model.R` | Re-fitted `KI_NT` 0.0112 → 0.00888 µmol/L, `HNT` 1.45 → 1.375, `KI_OAT` 11.8 → 63.7, `CLHGA0` 1,968 → 1,081 L/day, `VRENTYR` 8,000 → 2,909, `VCONJ` 11,900 → 25,280; `CLNT` 6.07 → 5.66 L/day; `KTEAR` 6 × 10⁻⁵ → 1.5 × 10⁻⁴; new `KHZKER` (9 × 10⁻⁴) and `TYRCF` (42.6); `FHGACF` 0.83 → 0.917. `$TABLE` order fixed; `PEARo` captured. New `probe_biochem()` (adult start, no 46-year preamble), `AKU_ANCHORS` with sources, `fit_aku()`, `check_steady_state()`, `validate_aku()` with ranges and `pass`, `main_aku()` writes `aku_calibration.csv`; runs with `Rscript`. |
| `aku_calibration.csv` | New: 11 anchors + 23 held-out checks, each with source. |
| `aku_shiny_app.R` | `DT` removed; PK and mass-balance outputs fixed. 12 tabs unchanged. |
| `aku_qsp_model.dot/.svg/.png` | 7 labels corrected; ear-pigment reversal node and edges added; re-rendered. |
| `aku_references.md` | Re-verified 131/131; PMID 35028273 note carries both 12- and 48-month values; disagreement section rewritten (v1 items 1 and 4 withdrawn/corrected). |
| `README.md` | Sections 2 (Balance 1 and 3 numbers), 4, 5 and 6 rewritten with v2 outputs; v1 defect list kept as 6b. |

## 4. Calibration (v2)

| Anchor | Model | Target | Ratio |
|---|---|---|---|
| u-HGA24 untreated (µmol/day) | 31,260 | 31,530 | 0.99 |
| u-HGA24 1 / 2 / 4 / 8 mg, 4 weeks | 3,141 / 1,293 / 516 / 206 | 3,260 / 1,440 / 570 / 150 | 0.96 / 0.90 / 0.91 / 1.37 |
| sHGA untreated (µmol/L) | 27.7 | 28 | 0.99 |
| sHGA 2 mg / 10 mg, 12 months | 5.08 / 0.633 | 4.33 / 0.74 | 1.17 / 0.86 |
| u-HGA24 2 mg / 10 mg, 12 months | 1,282 / 152 | 1,249 / 181 | 1.03 / 0.84 |
| sTYR 10 mg, 12 months | 921 | 918 | 1.00 |

## 5. Held-out validation (v2) — 23/23 within range

| Check | Model | Reported (range) |
|---|---|---|
| sHGA fall, 2 mg, 12 mo | 81.8 % | 80.6–83.2 % (75–90) |
| sHGA fall, 10 mg, 12 mo | 97.7 % | 97.5–97.7 % (95–99.5) |
| sHGA fall, 1 mg | 57.7 % | falls at every dose (>0) |
| u-HGA24 fall, 2 mg / 10 mg | 95.9 % / 99.5 % | 94.0 % / 99.5 % |
| sTYR 2 mg, free diet | 889 | 707 with dietetic support (600–1,000) |
| sTYR 2 mg / 8 mg at 4 weeks | 0.97 | "less clear dose-response" (0.7–1.0) |
| Serum nitisinone 2 mg | 0.88 µmol/L | 0.92–1.26 (0.6–1.4) |
| Serum HPPA fold on 10 mg | 23.9 | 14.65, source unverified (8–25) |
| Age: disc calcification / pain / 50 % joint replacement / valve / stones | 33.3 / 31.8 / 48.9 / 50.8 / 58.4 | 30 / 30 / 55 / 54 / 64 |
| cAKUSSI at 49 y untreated | 69 | ≈ 88 (65–110) |
| cAKUSSI slope SONIA 2 control / 10 mg / NAC 2 mg | 0.293 / 0.049 / 0.107 | 0.30 / 0.06 / 0.19 |
| SONIA 2 difference at 48 mo | −11.7 | −8.6 (−16.0 to −1.2) |
| Valve Pmax slope difference | −0.055 mmHg/y | −0.0093, n.s. (±0.3) |
| Ascorbate 1 g/day pigment reduction | 2.8 % | no benefit (0–5 %) |
| Ear-cartilage pigment fall, 4 y on 2 mg | 15.8 % | 19.1 % (set via KTEAR) |
| Articular-cartilage pigment fall | 0 % (−1.6 %, still accruing) | none |

## 6. Recorded misses and limits (not fixed)

1. Serum HPPA rise 1.6× the noted value (whose primary source was not found).
2. NAC 2 mg slope 0.107 vs 0.19 — but the within-cohort ratio (0.37 vs 0.35) matches; the NAC cohort progresses faster.
3. cAKUSSI level at 49 y (69 vs ≈ 88) and 50 % joint replacement at 48.9 y (vs 55) sit at the edges of their ranges; both are tied to one embrittlement Hill function.
4. Untreated plasma tyrosine/phenylalanine 42.6/41.8 µmol/L (reported 54–65/≈ 55); no tyrosine homeostasis, so untreated tyrosine is too sensitive to protein intake.
5. SONIA 1 8 mg at 4 weeks 1.37× high; the same inhibition curve cannot fit it and the 12-month 10 mg value together.
6. Time-dependent rise of serum nitisinone in SONIA 2 (4.3 → 5.9 µmol/L) is not modelled.
7. Long-horizon keratopathy probabilities are for a deterministic mean patient and should not be read as incidences.

## 7. Repository housekeeping

`/ald_calibration.csv` at the repository root was the output of the discarded parallel ALD validation (its columns differ from `alcoholic-liver-disease/ald_calibration.csv`, which the merged model writes) and was removed.

## 8. Independent second validation (same day, separate session)

A second scheduled session (Claude Code, `claude-opus-5-5`, 2026-12-11) validated v1 in parallel without seeing this work and finished after it had been pushed. Its findings are kept here as independent confirmation; the v2 files above are unchanged except for the map.

**Same diagnosis, reached independently.** It also found that v1 paired the 48-month SONIA 2 serum HGA (2.23 µmol/L) with the 12-month urine HGA (181 µmol/day), that the OAT competition constant had to rise from 11.8 to ~64–68 µmol/L once same-visit values were used (its fit: 68.3), that the "1 mg raises serum HGA" prediction disappears (its v2: −56 %), that keratopathy was near-certain over 4 years on 10 mg (its v1 reading: 99.8 %), that `CAKUSSI` read the previous record's `PAINVAS`, that the untreated counterfactual was biased (it measured −13 % with its own probe), that the Shiny PK plot used `TIME` and the mass-balance table failed outside UTF-8, and that the SONIA 2 control slope target should be 0.30, not 0.239.

**Re-run of this v2 by the second session.** `Rscript aku_mrgsolve_model.R` from a clean copy: 59 s, 23/23 held-out checks within range, `aku_calibration.csv` byte-identical after sorting. `shiny::testServer` with the second session's own harness (26 outputs × 3 input sets + 6 button-driven outputs): 84/84 renders, 0 errors.

**Where the two differed.**

| Item | This v2 | Second session | Note |
|---|---|---|---|
| Skin/ear pigment reversal | ear biopsy −19.1 % over ~4 y on 2 mg (PMID 32904992), `KTEAR` set from it | treated "~20 % visible skin fade in 2 y" as a target and recorded a miss | the second session had kept v1's misreading of the source; this v2 is correct |
| Untreated tyrosine | 42.6 µmol/L (recorded miss) | 60.5 µmol/L by lowering `VHPD` to 299,700 | an option for a later revision; it also lowered the HPPA fold-rise from ~24 to ~19 |
| Nitisinone-insensitive HGA source | not used | `SRC_INS` 47.6 µmol/day carried the 10 mg serum floor | both fits reach objective ~0.018–0.019 |
| Run time | 46–59 s (zero-order input after 2 y) | ~25 min (daily doses) | this v2 is the practical one |
| Map inhibition edges | drawn as plain arrows | 17 converted to `arrowhead=tee` | **applied to this v2's map and re-rendered** |

**Open item.** Untreated tyrosine 42.6 vs 54–65 µmol/L remains this v2's recorded miss 4. The second session shows that it can be fixed by HPD capacity alone without loss of fit, if the model is revised again.
