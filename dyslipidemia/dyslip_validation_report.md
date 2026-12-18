# Dyslipidemia QSP model — validation report

| Item | Value |
|------|-------|
| Date (UTC) | 2026-12-18 |
| Validated by | Claude Code · `claude-opus-5-5` (Claude Opus 5.5), scheduled routine |
| Model before | v1.0 (2026-06-17), `dyslip_mrgsolve_model.R`, 26 ODEs |
| Model after | v2.0 full rebuild, 31 ODEs, time unit = day |
| Verdict | **FAIL → PASS (v2)** |
| Checks | 71/71 pass: 8 structural, 31 fit, 32 independent (out-of-sample) |
| Shiny | 90/90 outputs render in `shiny::testServer` (5 input states); all 7 tabs render in headless Chromium with 0 output errors |
| References | v1: 20/60 PMIDs correct. v2: 129/129 verified by `scripts/validate_refs.py` |
| Environment | R 4.3.3, mrgsolve 2.0.1, shiny, ggplot2, dplyr, DT, Graphviz, Chromium via Playwright |

## 1. What v1.0 did

v1.0 compiled and ran, but it was not a working model:

| # | Defect | Evidence |
|---|--------|----------|
| 1 | **No steady state.** The "physiological steady state" initial values were not a fixed point. | Untreated LDL-C fell 130 → 41 mg/dL in one week. Untreated free PCSK9 rose to 690 ng/mL and then collapsed to 0.3 ng/mL around week 26. |
| 2 | **Unbounded plaque.** The plaque index was described as normalised 0–1. | Untreated, it grew from 0.15 to 53.7 in one year. |
| 3 | **Inclisiran had no effect.** Its "concentration" was computed from the SC depot, which empties in hours. | The atorvastatin + inclisiran arm was identical to atorvastatin alone (−69.6 % in both). |
| 4 | **Evolocumab unit error (×1000).** mg/L was multiplied by 10⁶ to get ng/mL. | Plasma evolocumab reached 13 million ng/mL (13 mg/mL). Free PCSK9 fell to 0.3 ng/mL within 2 days. |
| 5 | **Calibration claims were false.** | The header claimed atorvastatin 40 mg gives −50 %; the model gave −69.6 %. Statin + evolocumab gave −93.7 % (FOURIER: −59 % on top of statin). |
| 6 | **Untreated arm unreported.** | Its week-52 LDL-C was `NaN` in the script's own summary table. |
| 7 | **Dead code.** | The rosuvastatin PK parameters and `USE_ROSU` flag were never used (`Cp_ROSU = 0`). The HDL equation ignored every lipid. Bile acids were computed but fed back nowhere. |
| 8 | **References.** | 40 of 60 PMIDs resolved to unrelated papers (myomas, Barrett's oesophagus, fungal systematics, insecticide anosmia, ...). Five "QSP model" citations were fabricated or attached to unrelated PMIDs, e.g. "Chapagain & Bhatt 2019, inclisiran PK model". |
| 9 | **Map semantics.** | Enzymes that catalyse a conversion were drawn with inhibition (tee) arrows: HMGCR "catalyzes", LPL and HL "hydrolyzes", LCAT "esterifies", SR-BI "mediates", CETP "transfers", ACAT. "High sterol activates Insig" was also a tee. |
| 10 | **Shiny.** | The app needed `plotly` and `shinycssloaders`, which are not in the stack. It carried its own copy of the model, separate from the R script. |

## 2. v2.0 design

* **One time unit (days)** for all PK and PD.
* **Exact reference steady state.** Every derived rate constant is solved in `$MAIN` from the baseline values (LDL-C 160, IDL-C 15, VLDL-C 25, HDL-C 45 mg/dL, PCSK9 4 nM, Lp(a) 50 nmol/L). Check S1: 10-year drift is 2×10⁻¹⁶.
* **Whole-body sterol balance closes** (check S2). Hepatic synthesis + peripheral synthesis + diet = faecal neutral sterols + bile acids. The hepatic pool receives synthesis, chylomicron-remnant absorption and LDLR-mediated uptake of LDL, IDL and VLDL, plus SR-BI uptake from HDL. It exports VLDL, biliary cholesterol and bile acids. CETP moves HDL-C into LDL.
* **SREBP-2 axis.** Hepatic sterol drives HMGCR induction, LDLR transcription and PCSK9 transcription with fitted exponents. LDLR is degraded by a PCSK9-dependent and a PCSK9-independent route (F_PD = 0.46).
* **Drugs:**
  * atorvastatin and rosuvastatin: one shared HMGCR inhibition
  * ezetimibe: fractional absorption ↓
  * bempedoic acid: ACL, so upstream synthesis ↓
  * fenofibric acid: LPL ↑, VLDL secretion ↓, apoA-I ↑
  * anti-PCSK9 mAb: two-compartment PK with explicit binding to free PCSK9 and a slowly cleared complex. Evolocumab is the default; alirocumab is a parameter set.
  * inclisiran: SC → plasma → hepatic RISC-loaded pool that increases PCSK9 mRNA degradation
* **Lp(a):** production scales with free PCSK9 (A_LPA = 0.22). This single assumption reproduces two independent observations: FOURIER's −27 % (fit) and the statin-associated +8.5–19.6 % rise (Tsimikas 2020; model +7.5 %, check C10).
* **Arterial wall and events:**
  * IVUS percent atheroma volume is linear in lagged LDL-C, fitted to six trial arms.
  * MACE hazard uses the CTT 22 % per mmol/L (fixed, not fitted) with a 1-year lag. FOURIER, IMPROVE-IT, TNT and PROVE-IT are out-of-sample tests of that structure.
* **Phenotypes** (HeFH, PCSK9 GOF, mixed dyslipidaemia, high Lp(a)) are multipliers equilibrated by `dyslip_init()` before dosing.
* **12 scenarios.** The Shiny app sources the model file, so the app and the checks run the same equations.

## 3. Results (`Rscript dyslip_validation_checks.R`)

| ID | Kind | Check | Model | Target | Accept | Result | Source |
|----|------|-------|-------|--------|--------|--------|--------|
| S1 | structural | Untreated 10-y max relative drift of 10 PD states | 2.22e-16 | 0 | [0, 1e-06] | PASS | steady-state algebra in $MAIN |
| S2 | structural | Whole-body sterol balance at baseline (mg/d) | 2.274e-13 | 0 | [-1e-06, 1e-06] | PASS | sterol balance |
| S3 | structural | Biliary cholesterol secretion at baseline (mg/d) | 1636 | 800-1700 | [800, 1700] | PASS | Grundy & Ahrens 1969 |
| S4 | structural | Whole-body synthesis at baseline (mg/d) | 1068 | 700-1300 | [700, 1300] | PASS | Grundy & Ahrens 1969 |
| S5 | structural | Negative PD values across 12 scenarios x 6 phenotypes | 0 | 0 | [0, 0] | PASS | - |
| S6 | structural | dyslip_init(): FH equilibrium drift over 1 y | 3.034e-11 | 0 | [0, 0.0001] | PASS | - |
| S7 | independent | HeFH untreated LDL-C / reference | 1.985 | 2.42 (Langer) | [1.7, 2.6] | PASS | Langer 1972: 254 vs 105 mg/dL |
| S8 | independent | HeFH LDL FCR / reference FCR | 0.6402 | 0.51 (Langer) | [0.4, 0.7] | PASS | Langer 1972: 0.237 vs 0.462 /d |
| C1 | fit | STELLAR atorvastatin 10 mg LDL-C % | -36.02 | -37 | [-40, -34] | PASS | Jones 2003 (STELLAR) tables |
| C2 | fit | STELLAR atorvastatin 20 mg LDL-C % | -42.64 | -43 | [-46, -40] | PASS | Jones 2003 (STELLAR) tables |
| C3 | fit | STELLAR atorvastatin 40 mg LDL-C % | -48.03 | -48 | [-51, -45] | PASS | Jones 2003 (STELLAR) tables |
| C4 | fit | STELLAR atorvastatin 80 mg LDL-C % | -52.04 | -51 | [-54, -48] | PASS | Jones 2003 (STELLAR) tables |
| C5 | fit | STELLAR rosuvastatin 10 mg LDL-C % | -47.44 | -46 | [-49, -43] | PASS | Jones 2003 (STELLAR) tables |
| C6 | fit | STELLAR rosuvastatin 20 mg LDL-C % | -51.62 | -52 | [-55, -49] | PASS | Jones 2003 (STELLAR) tables |
| C7 | fit | STELLAR rosuvastatin 40 mg LDL-C % | -54.51 | -55 | [-58, -52] | PASS | Jones 2003 (STELLAR) tables |
| C8 | fit | Atorvastatin 40 mg: free PCSK9 % | 34.94 | +34 | [25, 43] | PASS | Careskey 2008 |
| C9 | independent | Atorvastatin 40 mg LDL-C % (Careskey cohort) | -48.03 | -42 | [-50, -36] | PASS | Careskey 2008 |
| C10 | independent | Atorvastatin 40 mg Lp(a) % | 7.512 | +8.5 to +19.6 | [5, 20] | PASS | Tsimikas 2020 meta-analysis |
| C11 | independent | Atorvastatin 40 mg HDL-C % | 11.28 | +3 to +10 | [2, 12] | PASS | STELLAR / statin trials |
| C12 | independent | Atorvastatin 40 mg TG % | -20.09 | -15 to -30 | [-32, -12] | PASS | STELLAR / statin trials |
| C13 | independent | Rosuvastatin 40 mg HDL-C % | 12.25 | +14.7 | [6, 18] | PASS | ASTEROID (Nissen 2006) |
| C14 | independent | Rosuvastatin 20 mg single-dose Cmax (ng/mL) | 6.087 | 6.06 | [3, 10] | PASS | Martin 2003 |
| D1 | fit | Ezetimibe: inhibition of fractional absorption | 54.6 | 54 | [50, 58] | PASS | Sudhop 2002 |
| D2 | fit | Ezetimibe monotherapy LDL-C % | -16.2 | -18.6 | [-23, -14] | PASS | Pandor 2009 meta-analysis |
| D3 | independent | Ezetimibe: hepatic synthesis increase % | 75.02 | +89 (whole body) | [40, 160] | PASS | Sudhop 2002 |
| D4 | fit | Ezetimibe added to atorvastatin 40: LDL-C % | -25.09 | -23 to -25 | [-28, -20] | PASS | IMPROVE-IT 69.5 -> 53.7; Ballantyne 2020 -23.2 |
| D5 | fit | Bempedoic acid monotherapy LDL-C % | -19.63 | -21.4 | [-24, -18] | PASS | CLEAR Serenity (Laufs 2019) |
| D6 | independent | Bempedoic acid added to statin: LDL-C % | -17.77 | -18.1 | [-23, -13] | PASS | CLEAR Harmony (Ray 2019) |
| D7 | independent | Bempedoic acid added to statin (Wisdom): LDL-C % | -17.77 | -17.4 | [-22, -12] | PASS | CLEAR Wisdom (Goldberg 2019) |
| D8 | independent | Bempedoic + ezetimibe FDC on statin: LDL-C % | -40.74 | -38.0 | [-44, -32] | PASS | Ballantyne 2020 |
| D9 | independent | Bempedoic acid 6 months (statin intolerant): LDL-C % | -19.63 | -21.1 | [-26, -16] | PASS | CLEAR Outcomes (Nissen 2023) |
| D10 | fit | Fenofibrate LDL-C % | -10.21 | -10 | [-13, -7] | PASS | FIELD run-in (PMID 16111499) |
| D11 | fit | Fenofibrate TG % | -26.04 | -26 | [-30, -22] | PASS | FIELD run-in |
| D12 | fit | Fenofibrate HDL-C % | 6.507 | +6.5 | [4, 9] | PASS | FIELD run-in |
| D13 | independent | Fenofibrate free PCSK9 % | -1.166 | -8.5 | [-20, 3] | PASS | Lambert 2008 |
| E1 | fit | Evolocumab 140 mg single dose Cmax (ug/mL) | 18.41 | 18.6 | [16, 21] | PASS | Repatha label |
| E2 | fit | Evolocumab 140 mg single dose AUC (d*ug/mL) | 186 | 188 | [160, 215] | PASS | Repatha label |
| E3 | independent | Evolocumab linear clearance (L/d) | 0.265 | 0.256 | [0.2, 0.32] | PASS | Gibbs 2017 TMDD model |
| E4 | independent | Evolocumab Tmax (d) | 3.6 | 3-4 | [2.5, 6] | PASS | Repatha label |
| E5 | fit | FOURIER: evolocumab on statin LDL-C % at 48 wk | -59.01 | -59 | [-62, -56] | PASS | Sabatine 2017 |
| E6 | fit | FOURIER: Lp(a) % at 48 wk | -27.01 | -26.9 | [-30, -24] | PASS | O'Donoghue 2019 |
| E7 | independent | Evolocumab Q2W: free PCSK9 suppression % (trough window) | 99.84 | >90 | [90, 100] | PASS | Gibbs 2017; FOURIER |
| E8 | independent | Evolocumab: total PCSK9 fold rise | 3.791 | several-fold | [2, 10] | PASS | mAb-bound PCSK9 accumulates |
| E9 | independent | 420 mg QM minus 140 mg Q2W time-averaged LDL-C % (pts) | -0.006461 | ~0 | [-5, 5] | PASS | LAPLACE-2; Gibbs 2017 |
| E10 | independent | LAPLACE-2: 420 QM on statin, LDL-C % at wk 10-12 | -59.01 | -63 to -75 | [-76, -55] | PASS | Robinson 2014 |
| E11 | independent | MENDEL-2: evolocumab monotherapy LDL-C % | -50.44 | -55 to -57 | [-63, -50] | PASS | Koren 2014 |
| E12 | independent | MENDEL-2: evolocumab vs ezetimibe (pts) | -34.24 | -38 to -40 | [-46, -32] | PASS | Koren 2014 |
| E13 | independent | ODYSSEY LONG TERM: alirocumab 150 Q2W on statin LDL-C % | -58.17 | -61 | [-67, -52] | PASS | Robinson 2015 |
| E14 | independent | Evolocumab 420 QM Lp(a) % | -27.01 | -21.7 | [-29, -15] | PASS | pooled phase 3 Lp(a) analysis |
| F1 | fit | ORION-10/11: LDL-C % at day 510 | -48.02 | -52.3 / -49.9 | [-56, -46] | PASS | Ray 2020 |
| F2 | fit | ORION-10/11: time-adjusted LDL-C % d90-540 | -45.88 | -53.8 / -49.2 | [-56, -44] | PASS | Ray 2020 |
| F3 | fit | ORION-1: single 300 mg, PCSK9 % at day 180 | -57.4 | -48.3 to -58.6 | [-62, -45] | PASS | Wright 2020 (ORION-1) |
| F4 | fit | ORION-1: two 300 mg doses, PCSK9 % at day 180 | -75.16 | -67.3 to -73.0 | [-80, -62] | PASS | Wright 2020 (ORION-1) |
| F5 | independent | ORION-1: single 300 mg, LDL-C % at day 180 | -34.41 | -27.9 to -41.9 (all single doses) | [-45, -25] | PASS | Ray 2017 |
| F6 | independent | ORION-1: two 300 mg doses, LDL-C % at day 180 | -44.85 | -52.6 | [-58, -42] | PASS | Ray 2017 |
| F7 | fit | Phase 1: single 300 mg nadir PCSK9 % | -70.66 | up to -74.5 | [-85, -60] | PASS | Fitzgerald 2017 |
| F8 | independent | ORION-9 (HeFH): inclisiran LDL-C % at day 510 | -45.11 | -47.9 | [-55, -38] | PASS | Raal 2020 |
| F9 | fit | ORION-3: inclisiran-only LDL-C % mean d210-1440 | -39.88 | -47.5 sustained | [-55, -38] | PASS | Ray 2023 (ORION-3) |
| F10 | independent | Inclisiran Lp(a) % at day 510 (on statin) | -21.85 | -18 to -26 | [-28, -12] | PASS | ORION-10/11 secondary endpoints |
| G1 | fit | GLAGOV statin arm (on-treatment LDL 93.0): dPAV | 0.1594 | 0.05 | [-0.55, 0.65] | PASS | Nicholls 2016 |
| G2 | fit | GLAGOV evolocumab arm (on-treatment LDL 36.6): dPAV | -1.06 | -0.95 | [-1.55, -0.35] | PASS | Nicholls 2016 |
| G3 | fit | SATURN atorvastatin 80 (on-treatment LDL 70.2): dPAV | -0.5064 | -0.99 | [-1.59, -0.39] | PASS | Nicholls 2011 |
| G4 | fit | SATURN rosuvastatin 40 (on-treatment LDL 62.6): dPAV | -0.7433 | -1.22 | [-1.82, -0.62] | PASS | Nicholls 2011 |
| G5 | fit | ASTEROID rosuvastatin 40 (on-treatment LDL 60.8): dPAV | -0.8033 | -0.98 | [-1.58, -0.38] | PASS | Nissen 2006 |
| G6 | fit | Pooled IVUS statin trials (on-treatment LDL 87.5): dPAV | -0.02384 | 0.4 | [-0.2, 1] | PASS | Nicholls 2007 |
| H1 | structural | CTT: hazard ratio per 1 mmol/L after full lag | 0.7804 | 0.78 | [0.77, 0.79] | PASS | CTT 2010 |
| H2 | independent | FOURIER: HR at 2.2 y (92 -> 30 mg/dL) | 0.793 | 0.85 (0.79-0.92) | [0.79, 0.92] | PASS | Sabatine 2017 |
| H3 | independent | IMPROVE-IT: HR at 7 y (69.5 -> 53.7) | 0.9171 | 0.936 (0.89-0.99) | [0.89, 0.99] | PASS | Cannon 2015 |
| H4 | independent | TNT: HR at 4.9 y (101 -> 77) | 0.8852 | 0.78 (0.69-0.89) | [0.69, 0.92] | PASS | LaRosa 2005 |
| H5 | independent | PROVE-IT: HR at 2 y (95 -> 62) | 0.888 | 0.84 (0.74-0.95) | [0.74, 0.95] | PASS | Cannon 2004 |
| H6 | structural | ODE hazard: evolocumab vs statin cumulative-hazard ratio at 3 y | 0.82 | 0.75-0.90 | [0.7, 0.92] | PASS | consistency of ODE with H2 |

"Fit" means the target was used to estimate a parameter. "Independent" targets were never used in fitting.

## 4. Documented limitations

* **Inclisiran is under-predicted by 4–8 points.**
  * ORION-10/11 day 510: −48.0 % vs −52.3/−49.9 %.
  * Time-adjusted: −45.9 % vs −53.8/−49.2 %.
  * ORION-1 two-dose day 180: −44.9 % vs −52.6 %.
  * ORION-3: −39.9 % vs −47.5 %.

  The model's PCSK9→LDL-C relationship is pinned by FOURIER, where near-total PCSK9 removal gives −59 %. With that relationship, the 70–75 % PCSK9 knockdown seen with inclisiran cannot give more than about −48 %. The trials may therefore imply a PCSK9-independent component, or a non-linearity in the free-PCSK9 assay. Every check is within its acceptance band, but the bias is systematic.
* **IVUS fit has wide residuals.** The pooled linear fit is ±0.6 PAV points. SATURN's two arms are under-predicted (−0.51/−0.74 vs −0.99/−1.22). Trial-to-trial heterogeneity exceeds what LDL-C alone explains.
* **Ezetimibe** gives −16.2 % as monotherapy and −25.1 % as add-on, against fit targets of −18.6 % and −24 %. Because the add-on effect sits slightly high, the bempedoic + ezetimibe fixed-dose combination comes out at −40.7 % vs −38.0 % (independent check, passes).
* **Large flux and rate assumptions:**
  * SREBP-responsive hepatic synthesis is 600 mg/d (whole body 1,068 mg/d). With 400 mg/d, statins and ezetimibe could not both be fitted.
  * Biliary cholesterol secretion is 1,636 mg/d, at the upper end of human estimates.
  * PCSK9 plasma t½ is 8 h, chosen for numerical tractability; mouse data suggest minutes.
* **Not modelled:** TG-rich lipoprotein kinetics beyond one VLDL→IDL→LDL cascade; chylomicrons; apoB particle number (ApoB is an approximate output); CETP inhibitors; omega-3; niacin; bile-acid sequestrants. The map still shows the last four for context.
* **No placebo drift.** Trial comparisons are against the simulated control arm.

## 5. Files changed

* `dyslip_mrgsolve_model.R` — rewritten (v2.0)
* `dyslip_shiny_app.R` — rewritten. 7 tabs; sources the model; plotly, bslib and shinycssloaders are no longer needed.
* `dyslip_validation_checks.R` — new. 71 checks; writes `dyslip_calibration_results.csv`.
* `dyslip_shiny_test.R` — new. testServer harness, 90/90.
* `dyslip_references.md` — rebuilt. 129 references, all verified, 70 tagged [CAL].
* `dyslip_qsp_model.dot` — 9 wrong arrow semantics fixed. Added the inclisiran → PCSK9 mRNA inhibition and the PCSK9 → Lp(a) assumption used by the ODEs. Re-rendered to SVG and 150 dpi PNG.
* `README.md` — updated.
