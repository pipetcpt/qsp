# Breast cancer QSP model — validation report
# 유방암 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (22 "compartments", never compiled) → **v2.0** (27 ODE states in days, rebuilt, plus a virtual-trial layer) |
| Verdict | **FAIL → PASS (v2), with recorded misses.** **46/62 checks** pass: structural 7/7, PK 12/13, fitted 13/15, held-out 9/22, falsifier 5/5. References **51/51** verified (v1: 22/50). Shiny **84/84** outputs render under 6 input sets; 8/8 tabs open in Chromium with 0 output errors. Map corrected and re-rendered (209 nodes, 10 clusters). |

To reproduce:
1. Fitting: `Rscript bc_fit.R N|HR|HER2|BRCA|IO`, about 1 h with the blocks run in parallel, on a training population (seed 11, n = 300). The log is in `bc_fit_output.txt`.
2. Validation: `Rscript bc_validation.R > bc_validation_output.txt`, about 2 min, on an independent population (seed 2026, n = 400 per arm). It also writes `bc_calibration.csv`.

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| Code | `mread()` failed: 12 compartments were listed in `$CAPTURE`. **No number in the v1 directory came from a working model.** |
| Units | Doses in mg and volumes in L give mg/L. The code labelled them "ng/mL" and compared them with EC50s in ng/mL, which is 1,000-fold off. Palbociclib peaked at 0.064 against an EC50 of 100, and letrozole at 0.044 against a KAI of 50. Once v1 was patched to compile, **letrozole, palbociclib + letrozole and ribociclib + letrozole all gave a 1-year tumour volume of 775.6, the same as no treatment (775.7)**. |
| Steady state | With no drug, plasma E2 rose from 100 to 2,000 pmol/L (production 100/h against clearance 0.05/h). Ki-67 settled at **146 %**. The tumour grew 7.8-fold in a year toward an arbitrary capacity of 1,000. |
| Drugs | Olaparib had PK but **no pharmacodynamic link**. Docetaxel, pertuzumab and pembrolizumab were never dosed: the "KEYNOTE-522 pembrolizumab + chemotherapy" scenario dosed letrozole as a "placeholder carrier" and changed four parameters. It was the only arm that shrank the tumour. Ribociclib was "palbociclib × 1.2 mg". Even after the compile error was fixed, the script would have stopped at the first scenario: `param(model, list())` errors ("all parameters must have names") for the three scenarios without overrides. The overrides `ER_SIGNAL_0` and `HER2_SIGNAL_0` are not parameters, so mrgsolve silently ignored them, and the HER2+ and TNBC "phenotypes" never applied. |
| Calibration | The header listed PALOMA-2, MONALEESA-2, CLEOPATRA, KEYNOTE-522 and OlympiAD, but the code compared no output with any trial number. One deterministic patient cannot give a PFS or an ORR. |
| References | **22/50 PMIDs** were correct. 28 pointed to unrelated or non-existent records, for example QSP for immuno-oncology → sorghum water stress, the NCCN breast guideline → myeloproliferative neoplasms, and PALOMA-2 → a liquid-biopsy review. 15 author lists were padded with one invented repeated author name. |
| Map | PARP inhibitors were drawn as inhibiting **BRCA1/2**; they inhibit and trap PARP1/2, and BRCA loss is the synthetic-lethal partner. BRCA1/2 were drawn as activating p53 instead of homologous recombination. Cyclin D was drawn as activating RB. Palbociclib was drawn as *raising* ANC, and ribociclib as lowering LVEF (its known signal is QTc prolongation). |
| README | It claimed modules that did not exist: ESR1 mutation rate, RB-loss rate, PI3K resistance and a "Simeoni backbone". |
| Shiny | It embedded its own model copy and needed shinydashboard/plotly. |

## 2. v2 design · v2 설계

Time unit is the day. The header of `bc_mrgsolve_model.R` lists all 27 states and tags every parameter `[LIT]`, `[FIT Cn]` or `[ASSUMED]`.

1. **PK from labels / popPK** (17 states):
   - letrozole, palbociclib, ribociclib and olaparib (oral, depot + central; labels, Lu 2021, Zhou 2019);
   - trastuzumab (Bruno 2005), pertuzumab (Garg 2014), pembrolizumab (Ahamadi 2017) and docetaxel (Bruno 1996), each 2-compartment;
   - a K-PD exposure for chemotherapy without PK (OlympiAD TPC; KEYNOTE-522 paclitaxel/carboplatin → AC).
2. **Pharmacological drivers**:
   - aromatase inhibition → plasma E2 → loss of ER activation (ESUP);
   - CDK4/6 occupancy (OCC), whose constants come from each drug's neutropenia rate (C4, C5), so marrow and tumour use the same occupancy. Palbociclib KD is 298 ng/mL and ribociclib KD 3,798 ng/mL; both give ≈21 % average occupancy at the labelled dose, matching their similar clinical potency;
   - HER2-pathway block `HB = 1 − (1 − 0.6·OT)(1 − AP·OP)`: trastuzumab blocks 60 % (assumed) and pertuzumab a fitted fraction of the rest;
   - PARP effect, and PD-1 occupancy.
3. **Tumour.** Two clones per patient: drug-sensitive (TS) and resistant (TR; endocrine-, cytotoxic- and PARP-resistant, still HER2-, CDK4/6- and immune-sensitive).
   - Proliferation is scaled by (1 − ENDO·ESUP), (1 − HDEP·HB) and (1 − CDKE·OCC).
   - Death is a cell-loss term plus drug and immune kill.
   - SLD = SLD0·V^⅓. Ki-67 is proportional to relative proliferation.
4. **Virtual populations** per subtype (HR+, HER2+, TNBC gBRCA, TNBC PD-L1+, early TNBC) with variability in growth rate, resistant fraction, endocrine / HER2 dependence, drug sensitivities, immune potential (40 % inflamed), baseline SLD, Ki-67, ANC and CL/F.
5. **RECIST read-out at each trial's scan interval**: confirmed ORR, PFS at +20 % and +5 mm from nadir, and the KM median interpolated between scans. pCR is < 1 residual cell at surgery (day 175). OS comes from a burden hazard `H0·V` and one Exp(1) draw per patient; a second pass stops therapy at progression and slows growth afterwards (×0.5, an assumed proxy for later lines).
6. **Toxicity**: Friberg neutrophil chain driven by docetaxel (linear effect, Friberg 2002), CDK4/6 occupancy and K-PD chemotherapy.
7. **Smooth dosing** for virtual trials: repeated oral doses are replaced by the same daily amount as a zero-order input into the depot, which is about 6× faster. Check S5/S5b shows ≤ 1.5 % SLD difference and an identical RECIST outcome in 60/60 patients.

Fifteen parameters were fitted on the training population, each to one published number (C1–C15). Two procedural notes:
- The HR+ Nelder–Mead fit was first started with CDKE bounded ≤ 1. That could not reach the PALOMA-2 PFS, so CDKE was re-parameterised as unbounded; it means tumour cells are more CDK4/6-sensitive than marrow.
- The HR+ fit was stopped after about 85 evaluations once the objective had plateaued at 0.007.

Two coding errors found by the first validation run were fixed before the final run:
- the Friberg drug effect had been capped at 0.999, which removed docetaxel myelosuppression;
- the palbociclib half-life check used the wrong time window.

No parameter was changed after the held-out results were seen.

## 3. Results · 결과 (`bc_calibration.csv`)

| Group | Model vs observed |
|-------|-------------------|
| Structural 7/7 | no-drug E2 and neutrophil states drift 0; untreated growth exactly exp(KG·t); 16 regimens × extreme patient: 0 non-finite, min state −1.6e-8; trastuzumab mass balance 0.999; smooth vs exact dosing ≤ 1.5 % |
| PK 12/13 | letrozole t½ 2.0 d (~2); palbociclib t½ 28.4 h (29 ± 5), Cmax,ss 95 ng/mL (116); ribociclib AUCss 23,520 ng·h/mL (23,800); trastuzumab Cmin,ss 49.9 µg/mL, t½ 20.7 d (28.5); pertuzumab t½ 18.0 d (18), Cmin,ss 50 µg/mL; docetaxel t½ 11.6 h (11.1); olaparib AUCss 40.4 µg·h/mL (49.2); pembrolizumab t½ 25.8 d; letrozole E2 suppression 99 % (≥ 95) |
| Fitted 13/15 | PALOMA-2 letrozole ORR 41.8 % (44.4), palbociclib + letrozole PFS 27.1 mo (24.8); neutropenia palbociclib 64.5 % (66.4), ribociclib 53.5 % (59.3); M77001 docetaxel ORR 35 % (34), TTP 6.2 (6.1), + trastuzumab TTP 11.0 (11.7); CLEOPATRA control OS 40.9 mo (40.8); OlympiAD olaparib ORR 62.8 % (59.9), PFS 7.1 (7.0), TPC ORR 31.5 % (28.8); KEYNOTE-086 B ORR 22.3 % (21.4); KEYNOTE-522 control pCR 52 % (51.2) |
| Held-out 9/22 | **MONALEESA-2 ribociclib + letrozole PFS 26.2 mo (25.3), control 17.2 (16.0), HR 0.50 (0.568)**; PALOMA-2 HR 0.46 (0.58, CI 0.46–0.72); M77001 docetaxel + trastuzumab ORR 56 % (61); CLEOPATRA control PFS 12.1 mo (12.4), PFS HR 0.71 (0.62, CI 0.51–0.75), OS HR 0.74 (0.68, CI 0.56–0.84); aromatase-inhibitor 2-week Ki-67 fall 72.6 % (76) |
| Falsifiers 5/5 | letrozole with ENDO = 0, olaparib with SPARP = 0, pembrolizumab with IMM = 0, no treatment: ORR 0; letrozole causes no neutropenia |

### Misses (16/62), recorded rather than tuned away

| ID | Model | Observed | Interpretation |
|----|------:|---------:|----------------|
| P13 | 0 % | ~65 % | **Docetaxel grade-4 neutropenia is under-predicted** (typical nadir 1.3 × 10⁹/L) with the published Friberg slope and this 2-compartment docetaxel PK. Probably a mismatch between the 3-compartment PK the slope was estimated with and the reduced PK used here. It does not affect efficacy. |
| C1 | 17.3 mo | 14.5 | Letrozole PFS was 15.6 on the training population. With the fitted ENDO/FR, letrozole PFS and ORR cannot both be matched exactly. |
| C9 | 14.5 mo | 18.5 | CLEOPATRA pertuzumab PFS was **18.6 on the training population but 14.5 on the validation population**. The HER2 resistant-fraction distribution (median 0.15, CV 1.5) is heavy-tailed, so PFS with dual blockade is sensitive to the sample. The pertuzumab effect AP is therefore poorly determined. |
| H1, H6, H7 | 72 / 72 / 45 % | 55 / 53 / 37 % | **CDK4/6 inhibitors raise the response rate too much.** The PFS gains (H2–H5) are right, but in the model CDK4/6 inhibition lowers proliferation against a fixed death rate, so it adds shrinkage. In the trials, CDK4/6 inhibition mostly turns progression into stable disease (cytostasis with less apoptosis). |
| H9 | 9 % | 26 % | Trastuzumab monotherapy is too weak. HER2 dependence was fitted to M77001 (docetaxel ± trastuzumab), where trastuzumab mainly delays the regrowth of chemo-resistant cells. ADCC kill by trastuzumab is not modelled. |
| H11, H12 | 55 / 60 % | 69 / 80 % | CLEOPATRA ORRs are too low for the same reason. Docetaxel 75 mg/m² was fitted at 100 mg/m² in M77001, and the model's dose-response for docetaxel kill is linear in concentration. |
| H14 | 47.4 mo | 56.5 | Pertuzumab OS follows from the weak PFS gain on this population (C9); the OS hazard ratio (H15) passes. |
| H17, H18 | 8 / 16 % | 59 / 90 % | **Ki-67 complete cell-cycle arrest is under-predicted.** The 2-week Ki-67 fall passes (H16), but Ki-67 ≤ 2.7 % needs near-complete suppression. Here Ki-67 is proportional to proliferation; it is not an arrested fraction. Day 98 also falls in palbociclib's off week. |
| H19, H20 | 8.5 mo / HR 1.48 | 4.2 / 0.58 | **TPC PFS is too long, and olaparib looks worse than chemotherapy.** One resistant fraction is fitted to olaparib, so chemotherapy-resistant disease from prior anthracycline/taxane exposure (OlympiAD patients were pretreated) is not represented. Weaker TPC kill also gives a higher nadir, which delays the +20 % progression call. |
| H21 | 3.1 mo | 2.1 | KEYNOTE-086 B non-responders progress after the first scan. The assumed TNBC doubling time (60 d) is too slow for this population. |
| H22 | 58.8 % | 64.8 % | KEYNOTE-522 pembrolizumab adds 6.8 pp pCR against 13.6 pp observed. The immune effect was fitted in metastatic disease (KEYNOTE-086 B), and there is no chemo–immune synergy (immunogenic cell death). |

## 4. Other checks · 기타

- **Shiny** (`bc_shiny_app.R` sources the model and needs only shiny, ggplot2 and mrgsolve). It has 8 tabs: patient profile, PK, PD drivers, tumour response, clinical endpoints (virtual trial with KM, waterfall and HR), scenario comparison, biomarkers & toxicity, and calibration.
  - `shiny::req` is called explicitly, because mrgsolve also exports `req()`.
  - `testServer` rendered 14 outputs × 6 input sets, 84/84. The sets were HR+ palbociclib, HER2+ dual blockade, BRCA olaparib, TNBC pembrolizumab, early TNBC KEYNOTE-522, and an extreme HR+ patient (doubling 20 d, FR 0.5, SLD 200 mm, ANC 1.5, 5 years).
  - Launched in headless Chromium with a 40-patient virtual trial: 8/8 tabs, 0 `.shiny-output-error`. The only console message was a favicon 404.
- **References**: rebuilt from PubMed records, 51 entries in 8 sections, each annotated with the parameter or check it supports. `scripts/validate_refs.py`: 51/51 OK.
- **Map** (`bc_qsp_model.dot`):
  - Edges corrected: PARP inhibitors → PARP1/2 (tee). Added PARP → SSB repair, BRCA1/2 → homologous recombination, and both repair routes ⊣ fork collapse/DSB → apoptosis. Cyclin D ⊣ RB. Palbociclib, ribociclib and docetaxel ⊣ ANC. Ribociclib → QTc replaces "ribociclib ⊣ LVEF".
  - Added cluster 10, which mirrors the 27 ODE states and their couplings.
  - Re-rendered to SVG and 150 dpi PNG: 209 nodes, 279 edges, 83 inhibition edges.

## 5. Limitations · 한계

Educational/research model.
- **Tumour layer.** One lumped lesion with two clones. Growth is unbounded exponential, so post-progression SLD can become unphysical in 5-year runs; this matters only for the OS hazard.
- **Missing biology.** ESR1/PIK3CA evolution, CDK4/6 resistance (RB loss, cyclin E), HR+/HER2+ co-positivity, ADCs, abemaciclib, fulvestrant and cardiac toxicity are on the map only.
- **Assumptions.** Subsequent therapy is a fixed growth multiplier after progression. The CDK4/6 tumour gain (CDKE 0.92 per unit marrow occupancy), the 60 % trastuzumab block, the TNBC immune mixture and all tumour doubling times are assumptions or fitted scale parameters without a direct measurement.
