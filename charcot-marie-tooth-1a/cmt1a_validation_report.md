# Charcot-Marie-Tooth disease type 1A QSP model — validation report
# 샤르코-마리-투스병 1A형 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-14 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer`, headless Chromium (Playwright), Graphviz 2.43.0, PubMed E-utilities |
| Model version | v1 (59 ODEs) → **v1.1** (same 59 ODEs; 4 equations changed, 9 parameters changed or added, harness and app repaired) |
| Verdict | **FAIL → PASS with recorded misses (v1.1).** v1 compiled and ran (13 s for all 17 diagnostics), but 3 scenarios ran from birth instead of the labelled start age, two drug inputs were off by 10–20×, a documented PK mechanism was never coded, a healthy nerve was not homeostatic, and 10/14 PMIDs in the code pointed at unrelated papers. The model also makes a "falsifiable prediction" that a paper already published in 2009 had falsified. In v1.1, **6/10 test anchors** fall within 0.67–1.5×; the 4 misses (adult progression slopes ×2, PXT3003 ×2) are mechanistic, not bugs, and are left visible. Shiny **96/96** outputs (8 input sets × 12) render and all 10 tabs render in Chromium with no errors. **159/159** PMIDs resolve to the cited paper. |

To reproduce (from `charcot-marie-tooth-1a/`):

1. Model, diagnostics D01–D17 and the validation table: `Rscript cmt1a_mrgsolve_model.R > cmt1a_validation_output.txt` (~15 s)
2. Shiny: `Rscript cmt1a_shiny_test.R` (~75 s), then `shiny::runApp("cmt1a_shiny_app.R")`
3. References: `python3 ../scripts/validate_refs.py cmt1a_references.md` (the 53 "MISMATCH" rows are abbreviation-only, e.g. "CMT" for "Charcot-Marie-Tooth"; in every case the best PubMed match is the cited PMID)
4. Map: `dot -Tsvg cmt1a_qsp_model.dot -o cmt1a_qsp_model.svg && dot -Tpng -Gdpi=150 cmt1a_qsp_model.dot -o cmt1a_qsp_model.png`

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| **Code** | Compiled under mrgsolve 2.0.1 and ran all 32 scenarios and 17 diagnostics without error or non-finite output. The healthy reference state is solved in `$MAIN`, so mRNA, gm and NCV have zero drift at CN = 2. |
| **Scenarios (blocking)** | `NT3_ON`, `KEXER` and `ONAPRI` are constant parameters, and the ODEs applied them from t = 0. So S23 "AAV1.NT-3 at age 30", S24 "exercise from age 20", S26 "onapristone from age 30" and S30 "oligo + exercise from 30" were all lifelong treatments that started at birth, inside the developmental myelination window. The headline "onapristone from age 30 → CMTNS 3.71 at 60 (untreated 20.67)" was an artefact; with the start time honoured it is 11.65 (untreated 19.11). The Shiny app had the same bug for NT-3 and exercise. |
| **PK inputs** | PXT3003: `SOR_D` 21 mg/day and `pxt_events()` hard-coded 10.5 mg sorbitol per dose. PLEO-CMT dosed 105 mg (LD) or 210 mg (HD) per dose (Attarian 2021), so sorbitol was 10× low. Baclofen: CL 12 L/day with V 60 L gives t½ 3.5 days; Wuis 1989 measured t½ 6.8 h with renal clearance equal to CrCl. Steady-state baclofen was ~1 mg/L, about 20× too high. |
| **Unimplemented mechanism** | The README (D06) and the map explained the null ascorbate trials by saturable SVCT1 absorption ("F falls from ~90% to ~30%"). `AA_D50`, `AA_HF` and `AA_NDOS` were declared but never used: every milligram was absorbed, and 4 g/day gave 88.8 µmol/L. The renal threshold alone still clamped plasma, so the conclusion held, but the stated mechanism was not in the code. |
| **ODEs: homeostasis** | Normal-ageing attrition `KAGE` = 1.1e-5/day was constant from birth. A healthy CN = 2 nerve therefore lost 14% of motor units by 40 and scored CMTNS 2.1 (3.5 at 70), and the 86% MUNE of HNPP and healthy at 40 in D02 was ageing, not disease. The D01 "drift test" looked only at mRNA, gm and NCV, which are algebraically fixed, so it could not fail. |
| **ODEs: acute limb** | The "acute" degeneration limb (meant for vincristine-style collapse) had steepness 12 and amplitude 140 × KAX. At the chronic CMT1A foot margin (0.97) it supplied ~20% of the hazard, and more at slightly lower margins. |
| **Readout** | HNPP pressure-palsy hazard 0.9/year per unit tomacula, i.e. ~40 palsies by age 45 in every carrier. Mouton 1999 found 14/99 deletion carriers asymptomatic. |
| **Calibration claims** | D05 states a *falsifiable prediction*: PMP22 mRNA in CMT1A "should correlate very tightly with severity". Katona 2009 (Brain) had already measured PMP22 mRNA and myelin protein in 20 CMT1A patients and found them highly variable and **uncorrelated** with CMTNS. The README cited calf fat-fraction progression as "~30%, +1.2 %/y"; the cited paper (Morrow 2018) reports 21.0% and +1.8 %/y. D07 compared PXT3003 only with PLEO-CMT; it did not mention the failed PREMIER trial or the positive China phase 3 trial (Liu 2026, −0.249). Scenario labels gave 1.5 g/d as "CMT-TRAUK" and 4 g/d as "CMT-TRIAAL"; both trials used 1.5 g/d, and 4 g/d was Lewis 2013. |
| **References** | All 152 PMIDs in `cmt1a_references.md` resolve to the cited titles, with first author and year correct (0 mismatches in an esummary check). But the model file's own provenance block cited **14 PMIDs, 10 of them wrong**: capsaicin patches (18541884), SCN5A/miR-24 (29457789), emotion regulation (30122359), CD20 (9169438), CSF insulin in Alzheimer's (9443474), a trypanosomatid (8636842), and others, plus a placeholder "29half". Four of these were the same errors that the references file says it had corrected. |
| **Shiny** | All 10 tabs rendered. The NT-3 and exercise branches ignored the start-age slider. Tab 9 plotted twice-daily oral PK sampled every 20 days across 70 years, which is aliasing, not a concentration profile. `gridExtra` was used without being loaded or listed. |
| **Map** | Renders (258 nodes, 25 clusters; inhibition uses `tee` consistently). It shows the unimplemented SVCT1 saturation with the wrong numbers, and says the PLEO-CMT "1.5x arm" was stopped (it was the high-dose arm). It has no node for the CMT1A dosage cliff that the model produces. |

## 2. Changes in v1.1 · 수정 사항

| # | Change | Why |
|---|--------|-----|
| 1 | New parameters `NT3_T0`, `EXER_T0`, `ONA_T0`, which gate `dNT3E`, `EXG` and `FPROG`; S23/S24/S26/S30 and the Shiny app set them | Scenario labels are now true |
| 2 | `SOR_D` 21 → 210 mg/day; `pxt_events()` reads `BAC_D`, `NTX_D`, `SOR_D` from the model (level 1 = 3/0.35/105 mg bid, level 2 = 6/0.70/210 mg bid) | Matches PLEO-CMT dosing |
| 3 | `CL_BAC` 12 → 250 L/day, `V_BAC` 60 → 100 L, `KA_BAC` 3.5 → 24 /day | t½ 6.7 h (Wuis 1989: 6.8 h) |
| 4 | `F_AAD = 1/(1 + ((AA_DTOT/AA_NDOS)/AA_D50)^AA_HF)` in `$MAIN` | Implements the documented SVCT1 saturation: F 0.95 at 200 mg and 0.49 at 1250 mg per dose (Levine 1996) |
| 5 | Ageing hazard `KAGEE = KAGE·(age/70)^4`, with `KAGE` 1.1e-5 → 4.0e-5 (rate at age 70) | Healthy MUNE 98.7% at 40 and 81.9% at 70; healthy CMTNS 0.22 at 40 |
| 6 | `PACUTE` 12 → 24 | The acute limb engages only on collapse. 2-y CMTES change rises 0.40 → 0.45 at CN = 3; vincristine in CMT1A is still catastrophic (−70% foot axons vs −0.2% in a healthy nerve) |
| 7 | Pressure-palsy coefficient 0.9 → 0.10 /y | 14/99 asymptomatic after ~20 y exposure (Mouton 1999) |
| 8 | Provenance block rewritten with verified PMIDs; D01 extended to the outcome layer; D07 prints both phase 3 results; new `cmt1a_validation()` (22 rows: test / calibrated / qualitative); `Rscript cmt1a_mrgsolve_model.R` runs everything | Section 1 |
| 9 | Shiny: start ages honoured, dedicated 21-day PK simulation at 0.02-day resolution for tab 9, `library(gridExtra)`, new `cmt1a_shiny_test.R` | Section 1 |
| 10 | References: section 16 adds 7 verified anchors (Katona 2009, Fridman 2020, Sandelius 2018, Graf 1996, Mouton 1999, Wuis 1989, Liu 2026); 159 total | Calibration and test sources |
| 11 | Map: PLEO-CMT/PREMIER/China phase 3 nodes corrected, SVCT1 numbers, ageing law, and a red note on the Katona 2009 contradiction; SVG and 150-dpi PNG re-rendered | Keeps the map consistent with the ODEs |
| 12 | README: every number re-generated from v1.1; D05 now reports the Katona contradiction; D17 added | Section 1 |

## 3. Results · 결과

Full output: `cmt1a_validation_output.txt`.

| id | Anchor | Source | Kind | Observed | v1.1 | Ratio | |
|----|--------|--------|------|----------|------|-------|---|
| A01 | Motor NCV, adult CMT1A (m/s) | Krajewski 2000 | calibrated | ~20 | 17.0 | 0.85 | |
| A02 | NCV change, age 20 → 70 | Krajewski 2000 | qualitative | flat | −0.37 m/s | | ✓ |
| A03 | CMTES 2-y change from age 41 | Fridman 2020 | test | +0.59 | +0.40 | 0.68 | PASS |
| A04 | CMTNS 2-y natural history from 37 | Lewis 2013 (historical) | test | +1.33 | +0.49 | 0.37 | **MISS** |
| A05 | Calf fat fraction, adult (%) | Morrow 2018 | test | 21.0 | 21.8 | 1.04 | PASS |
| A06 | Calf fat-fraction slope (%/y) | Morrow 2018 | test | +1.8 | +0.42 | 0.23 | **MISS** |
| A07 | NfL ratio, CMT1A / healthy | Sandelius 2018 | test | 1.78 | 2.28 | 1.28 | PASS |
| A08 | Healthy NfL (pg/mL) | Sandelius 2018 | test | 14.6 | 10.4 | 0.71 | PASS |
| A09 | Distal MUNE loss > proximal | Lewis 2003 | qualitative | yes | yes | | ✓ |
| A10 | Healthy CMTNS at 40 | construction | qualitative | ~0 | 0.22 | | ✓ (v1: 2.11) |
| A11 | HNPP NCV (m/s) | Mouton 1999 | qualitative | near-normal | 50.5 | | ✓ |
| A12 | HNPP palsy rate (/y) | Mouton 1999 | calibrated | 0.10 | 0.10 | | |
| A13 | Ascorbate 1.5 g/d × 24 mo, ΔCMTNS | Pareyson 2011 | qualitative | null | −0.10 | | ✓ |
| A14 | Ascorbate 4 g/d × 24 mo, ΔCMTNS | Lewis 2013 | qualitative | null | −0.12 | | ✓ |
| A15 | Plasma ascorbate, 1 g/d (µmol/L) | Levine 1996 | test | ~70 | 62.2 | 0.89 | PASS |
| A16 | Plasma ascorbate, 2.5 g/d | Levine 1996 | test | ~80 | 66.8 | 0.84 | PASS |
| A17 | PXT3003 HD, 15-mo ΔONLS | PLEO-CMT | test | −0.37 | −0.076 | 0.21 | **MISS** |
| A18 | PXT3003 HD, 15-mo ΔONLS | China phase 3 | test | −0.249 | −0.076 | 0.31 | **MISS** |
| A19 | PXT3003 LD/HD effect ratio | PLEO-CMT | qualitative | < 1 | 0.97 | | ✗ |
| A20 | Vincristine: foot axons, CMT1A − healthy | Graf 1996 | qualitative | severe | −70 pp | | ✓ |
| A21 | ΔCMTNS across mRNA 1.45–1.55× | Katona 2009 | qualitative | no correlation | 19 points | | **✗ contradicted** |
| A22 | Excess CMTNS over a pregnancy year | Pisciotta 2020 | qualitative | worsening in 9.3% | +0.25 | | ✓ |

**Test anchors within 0.67–1.5×: 6/10.**

### What the misses mean

- **Adult progression is too slow (A04, A06).** The model gets the adult *state* right (fat fraction 21.8% vs 21.0%, NCV, NfL ratio) but its slopes are 2.7–4× low. It adopts a lifetime of motor-unit loss front-loaded into the first three decades: MUNE 72% at 20, 34% at 40. A04 is a weak anchor, because Lewis 2013's own placebo arm improved by 0.92 over the same 2 years. A06 is a strong one: two cohorts and a stratified analysis (+2.9 %/y if FF > 10%). Trial-design outputs that depend on the placebo slope (D13) should be read with this in mind. For calf MRI they are conservative.
- **PXT3003 is under-predicted 3–5× (A17, A18), and the dose levels are not separated (A19).** In the model PXT3003 can act only by lowering PMP22 mRNA (17–20% at steady state), and 15 months is too short for that to move ONLS much (−1.24 over 15 years). Two positive phase 3 trials and one failed confirmatory trial (PREMIER) leave the true effect uncertain. The model's reading is that if the 15-month effect is real, part of it is not mediated by PMP22 dosage. This was v1's conclusion too, and it survives the dose fixes.
- **The dosage cliff contradicts Katona 2009 (A21).** At CN = 3 the model sits on a cliff: mRNA 1.45× → CMTNS 8.0, 1.55× → 27.0 at age 40. Katona found PMP22 mRNA and protein highly variable and unrelated to CMTNS. A sensitivity search showed that the steepness lives upstream (aggregate → SCD → lactate support → margin), not in the degeneration hazard. Softening it needs a structural change to the Schwann-cell block, which is beyond a validation fix. Every knockdown result (D04, D12, D15) inherits it, so their absolute CMTNS benefits are probably overstated. The *location* of the window walls (33% and 67% knockdown) is arithmetic and unaffected.
- **CN = 4 remains over-severe** (NCV 0.6 m/s, MUNE 0%). There are no homozygous-duplication data to calibrate against, as v1 already acknowledged.

### Other checks

| Check | Result |
|-------|--------|
| Healthy homeostasis | mRNA, gm and NCV drift 0 over 70 y. Outcome layer: CMTNS 0.22 at 40, MUNE 98.7% (v1: 2.11, 85.9%) |
| PK | Baclofen t½ 6.7 h, HD Cavg 0.048 mg/L. Ascorbate F = 0.95 / 0.49 at 200 / 1250 mg. Oligonucleotide nerve t½ 42 d. Vincristine plasma t½ ~0.5 d (V 200 L, CL 190 L/d plus nerve uptake). |
| Mass balance | All PK compartments are linear first-order chains, and drug amounts are non-negative across all scenarios |
| Shiny | 96/96 `testServer` outputs across 8 input sets that cover every therapy branch, CN 1–4, pregnancy and stature extremes. 10/10 tabs in headless Chromium with no output errors and no page errors |
| References | 159/159 PMIDs resolve to the cited paper (first author and year checked); the code cites only verified IDs |
| Map | 258 nodes, 25 clusters; SVG and 150-dpi PNG re-rendered |

## 4. Open items for the next revision · 다음 개정 과제

1. Rebuild the Schwann-cell block so that clinical variability does not require a ±5% mRNA band (Katona 2009). One option is a lognormal MODF virtual population fitted to the CMTNS distribution at fixed CN.
2. Re-fit adult progression to Fridman 2020 and Morrow 2018 together. This probably needs slower early motor-unit loss and a direct denervation-to-fat pathway.
3. Add a non-PMP22 (symptomatic) PXT3003 effect if the China phase 3 result is replicated.
4. CN = 4 phenotype: floor NCV at the demyelinated-conduction limit.
