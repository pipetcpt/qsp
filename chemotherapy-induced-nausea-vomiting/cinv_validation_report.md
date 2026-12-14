# Chemotherapy-induced nausea and vomiting QSP model — validation report
# 항암화학요법 유발 구역·구토 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-14 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer`, headless Chromium (Playwright), Graphviz 2.43.0, PubMed E-utilities |
| Model version | v1 (81 ODEs, 37 scenarios) → **v1.1** (same 81 ODEs and equations; 9 fitted parameters re-fitted, 4 PK/DDI parameters and 1 regimen scale corrected, 6 scenarios added, fit and validation code added) |
| Verdict | **FAIL → PASS with recorded misses (v1.1).** v1 compiled, ran all 37 scenarios in ~3 s and passed its own tonic self-test (excess drive ~1e-18). But both calibration arms were simulated with the wrong ondansetron dose (8 mg instead of Hesketh 2003's 32 mg IV), the "FITTED" values had no fitting code, and the model mis-ranked granisetron against ondansetron. v1.1 fits **11/11 calibrated anchors** and **9/14 test anchors** within ±10 percentage points (probabilities) or 1.5× (other quantities); 13/14 are within 1.5×. Shiny **208/208** outputs (8 input sets × 26) render, and all 15 tabs render in Chromium with no errors. **164/164** PMIDs resolve to the cited paper after one title correction. |

To reproduce (from `chemotherapy-induced-nausea-vomiting/`):

1. Model, all scenarios and the validation table: `Rscript cinv_mrgsolve_model.R > cinv_validation_output.txt` (~6 s)
2. Re-fit: `Rscript cinv_fit.R` (~4 min)
3. Shiny: `Rscript cinv_shiny_test.R` (~50 s), then `shiny::runApp("cinv_shiny_app.R")`
4. References: `python3 ../scripts/validate_refs.py cinv_references.md`. The script still flags #96, but it is a false positive: the parser stops the title at the first full stop ("Olanzapine."), and the PMID is correct.
5. Map: `dot -Tsvg cinv_qsp_model.dot -o cinv_qsp_model.svg && dot -Tpng -Gdpi=150 cinv_qsp_model.dot -o cinv_qsp_model.png`

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| **Code** | Compiled under mrgsolve 2.0.1 and ran all 37 scenarios with no errors or non-finite values. `tonic_selftest()` returns DRIVE 1e-18, CTX 9e-14, NAUSEA −3e-25, so a drug-free patient has zero excess drive, as the model claims. PK mass balance and the Gauss–Hermite frailty quadrature (Golub–Welsch; weights sum to 1) are correct. |
| **Calibration dose (blocking)** | The two calibration arms, S03 and S04, are labelled "Hesketh 2003 control/aprepitant", but they dosed **ondansetron 8 mg IV**. Hesketh 2003 gave **32 mg IV on day 1 in both arms**. The 32 mg dose existed only as a separate "held-out" scenario (S22). So every fitted parameter was fitted to the wrong regimen. v1's own fit table showed this as a 15–20 % under-prediction of the control arm (acute CR 0.665 vs 0.781, overall 0.421 vs 0.523). |
| **Fitting** | The model file and README report 8–9 parameters as "FITTED", but no fitting code existed. The provenance table in the Shiny app listed a different set (KRE and EDEXBS as fitted; NAP, HMAX and WAPD missing). OMEGA was labelled FITTED in `$PARAM` but described as derived in the README. |
| **Granisetron** | CL 30 L/h with Vss 180 L gives t½ 4.2 h; the label reports ~9 h in cancer patients. As a result, granisetron 1 mg + dex had an acute CR of 0.45, against 0.665 for ondansetron 8 mg + dex. Clinical trials and meta-analyses find the two drugs equivalent. |
| **DDI** | `KI3A_APR` 180 nM gave an oral dexamethasone AUC ratio of **3.16×** with aprepitant; McCrea 2003 (the paper cited for it) measured 2.2×. The README already reported this as failure ⑤. `FOSEQ` 0.77 does not match the fosaprepitant→aprepitant molecular-weight ratio (534.4/614.4 = 0.87). |
| **Regimens other than cisplatin** | The `EMETO` scales for AC, carboplatin, oxaliplatin, MEC and LEC were unconstrained priors. With AC, the triplet reached CR 0.96. The README stated this itself (failure ②). |
| **Held-out claims** | The README's held-out table compared an IV palonosetron 0.25 mg scenario with the *oral* palonosetron 0.5 mg arm of Hesketh 2014. It compared rolapitant + palonosetron with Rapoport 2015, which used granisetron. These are scenario–trial mismatches of the same kind as the calibration error. |
| **README vs code** | Several README numbers came from an earlier Python twin, not from the shipped R model. For example, it gave ΔQTcF 2.40/9.59 ms for 8/32 mg, while the R model gives 4.2/16.8 ms. |
| **References** | 161/163 PMIDs matched. #160 (PMID 20444880) carried an invented generic title; the real paper is a rat pregabalin/sildenafil PK-PD study. #96 was a parser false positive. The two PMIDs in the code (14559886, 27705262) are correct. |
| **Shiny** | All 15 tabs and 26 outputs render. The ω slider defaulted to 0.86 while the model uses 0.59, so every KPI in the dashboard disagreed with `run_all()`. The receptor-occupancy plot had 9 states but used an 8-colour palette (one state uncoloured), and `ylim(0, 1)` dropped 733 rows. |
| **Map** | 220 nodes, 25 clusters and 44 `tee` inhibition edges, with correct semantics. It said that delayed CR "caps below 80 %" even on four drugs; the model gives 93 %. The header still used the removed `DRIVE − DRIVE0` formulation. |

## 2. Changes in v1.1 · 수정 사항

| # | Change | Why |
|---|--------|-----|
| 1 | S03/S04 dose ondansetron 32 mg IV; the old S22_ond32 becomes S22_ond8_dex (8 mg) | Match Hesketh 2003 |
| 2 | New `cinv_fit.R`: Nelder–Mead on 9 parameters against the 9 v1 anchors, with a weak ridge toward v1 values. Objective 3.00 → 0.066 | Reproducible fit; the "FITTED" values now come from code |
| 3 | `CL_GRA` 30 → 18 L/h, `V2_GRA` 120 → 150 L (t½ ~8 h) | Granisetron label PK; restores equivalence with ondansetron (T14: 0.91) |
| 4 | `KI3A_APR` 180 → 450 nM | Dex AUC ratio 3.16 → 2.21 (McCrea 2003: 2.2). Netupitant stays at 1.9× (published 1.7–2.4×) |
| 5 | `FOSEQ` 0.77 → 0.87 | Molecular-weight ratio |
| 6 | AC `EMETO` × 1.56 (P 0.74 → 1.154, C 0.88 → 1.373), calibrated to the Warr 2005 AC control arm | The only AC trial anchor; the aprepitant arm of the same trial is kept as a test |
| 7 | New scenarios S05b (oral palonosetron + dex), S09r/S09c (Rapoport HEC-1 arms with granisetron 10 µg/kg), S13c (Navari control), S26w/S26c (Warr AC arms) | Each test anchor is now simulated with its trial's own regimen |
| 8 | `cinv_validation()` (11 calibrated + 14 test anchors, 1.5× and ±10 pp criteria); `Rscript cinv_mrgsolve_model.R` prints everything | Section 3 |
| 9 | `$PARAM` labels: KRE and EDEXBS marked as priors; OMEGA marked as derived; each refitted value carries its v1 value | Provenance |
| 10 | Shiny: ω default read from the model; provenance table rewritten; 9-colour occupancy palette and `coord_cartesian`; new `cinv_shiny_test.R` | Section 1 |
| 11 | References: #160 title corrected; #164 Warr 2005 JCO (AC trial) added; appendix A lists the v1.1 anchors and records the 32 mg dose | Section 1 |
| 12 | Map: header formula, delayed-floor label, ω node and granisetron node corrected; new v1.1 validation note node; SVG and 150-dpi PNG re-rendered | Keeps the map consistent with the ODEs |
| 13 | README: v1.1 banner, new calibration and test-anchor tables, scenario count, usage | Section 3 |

## 3. Results · 결과

Full output: `cinv_validation_output.txt`.

| id | Anchor | Kind | Observed | v1.1 | Error | Pass |
|----|--------|------|----------|------|-------|------|
| C01–C03 | Hesketh 2003 ond 32 + dex: CR acute / delayed / overall | calibrated | 0.781 / 0.558 / 0.523 | 0.780 / 0.574 / 0.467 | −0.1 / +1.6 / −5.6 pp | ✓ |
| C04–C06 | Hesketh 2003 + aprepitant | calibrated | 0.892 / 0.754 / 0.727 | 0.912 / 0.834 / 0.765 | +2.0 / +8.0 / +3.8 pp | ✓ |
| C07 | untreated emesis in 24 h (Cubeddu 1996) | calibrated | 6.0 | 5.84 | 0.97× | ✓ |
| C08 | untreated no-nausea | calibrated | 0.020 | 0.019 | 0.97× | ✓ |
| C09 | Navari 2016 control, no nausea | calibrated | 0.22 | 0.226 | +0.6 pp | ✓ |
| C10 | Warr 2005 AC control, CR overall | calibrated | 0.425 | 0.426 | +0.1 pp | ✓ |
| C11 | dex AUC ratio with aprepitant (McCrea 2003) | calibrated | 2.2 | 2.21 | 1.01× | ✓ |
| T01 | NEPA + dex, CR overall (Hesketh 2014) | test | 0.896 | 0.803 | −9.3 pp | ✓ |
| T02 | NEPA + dex, CR delayed | test | 0.904 | 0.884 | −2.1 pp | ✓ |
| T03 | oral palonosetron + dex, CR overall (Hesketh 2014) | test | 0.765 | 0.531 | −23.4 pp | ✗ |
| T04 | rolapitant + granisetron + dex, CR delayed (Rapoport 2015) | test | 0.727 | 0.765 | +3.8 pp | ✓ |
| T05 | granisetron + dex, CR delayed (Rapoport 2015 control) | test | 0.584 | 0.504 | −8.0 pp | ✓ |
| T06 | olanzapine 5 mg quadruplet, CR delayed (J-FORCE) | test | 0.790 | 0.919 | +12.9 pp | ✗ |
| T07 | J-FORCE placebo triplet, CR delayed | test | 0.656 | 0.881 | +22.5 pp | ✗ |
| T08 | Navari 2016 olanzapine, CR overall | test | 0.640 | 0.723 | +8.3 pp | ✓ |
| T09 | Navari 2016 olanzapine, no nausea | test | 0.370 | 0.391 | +2.1 pp | ✓ |
| T10 | Navari 2016 control, CR overall | test | 0.410 | 0.638 | +22.8 pp | ✗ |
| T11 | Warr 2005 AC + aprepitant, CR overall | test | 0.508 | 0.695 | +18.7 pp | ✗ |
| T12 | aprepitant NK1 occupancy at 24 h (PET ≥ 90 %) | test | 0.90 | 1.00 | 1.11× | ✓ |
| T13 | ondansetron 32 mg IV ΔQTcF (Zuo 2014) | test | 20 ms | 16.8 ms | 0.84× | ✓ |
| T14 | granisetron 1 mg / ondansetron 8 mg, acute CR ratio | test | 1.00 | 0.91 | 0.91× | ✓ |

**Test anchors: 9/14 within ±10 pp or 1.5× (13/14 within 1.5×).**

### What the misses mean

- **The NK1-containing triplet is over-predicted outside Hesketh 2003 (T07, T10, T11; T06 follows from T07).** The only trial with both triplet arms in the calibration set is Hesketh 2003, where the aprepitant arm reached CR 72.7 %. Later triplet arms did worse: J-FORCE placebo had delayed CR 65.6 %, Navari 2016 control had overall CR 41 % (a mixed cisplatin/AC population), and the Warr 2005 AC aprepitant arm had 50.8 %. A single-trial calibration cannot represent this between-trial heterogeneity. The model's NK1 benefit in AC is +27 pp, against +8 pp observed.
- **Oral palonosetron + dex is under-predicted by 23 pp (T03),** while the NEPA arm of the same trial (T01) is within 10 pp. So the model overstates netupitant's added benefit within that trial, and it cannot reproduce both Hesketh 2003's ondansetron control (52 %) and Hesketh 2014's palonosetron control (76.5 %) with one 5-HT3 pharmacology.
- **Carboplatin, oxaliplatin, MEC and LEC remain uncalibrated priors.** Their CR is still too high (for example, carboplatin doublet 0.93). Do not use the model for these regimens.

### Other checks

- The v1 README's failure ① ("the two nausea anchors pull in opposite directions") went away once the anchors were simulated with the real doses: both are now within 3 %.
- Log-additivity: single-agent ΔI is ondansetron 8.03 and dexamethasone 4.64, while the combination gives 8.53. That is 67 % of the sum, the same as v1.
- Fourth-agent benefit (absolute gain from adding olanzapine) by susceptibility multiplier: ×0.15 → +1.4 pp, ×1 → +7.4 pp, ×6 → +14.2 pp. Over this range the gain is still increasing, so the README's "non-monotonic" claim holds only at more extreme susceptibility multipliers.
- Shiny: `cinv_shiny_test.R` renders 208/208 outputs across 8 input sets, which cover all 16 drugs, all 6 regimens, CYP2D6 PM/UM, multi-cycle runs and ω = 1.2. In headless Chromium, all 15 tabs render with 0 output errors and 0 page errors.
