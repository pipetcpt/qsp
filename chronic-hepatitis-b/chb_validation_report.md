# Chronic hepatitis B QSP model — validation report
# 만성 B형 간염 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-14 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer`, ggplot2, headless Chromium (Playwright), Graphviz, PubMed E-utilities |
| Model version | v1 (20 ODEs; never compiled) → **v2** (26 ODEs, rebuilt) |
| Verdict | **FAIL → PASS (v2, misses recorded).** v1 had never compiled, and even after patching it dosed NUCs every 24 days and cleared HBV untreated. 46 of its 55 PMIDs were wrong. v2 is a rebuild: 26 ODEs in days, an exact untreated steady state (10-y drift 3×10⁻⁹), and PK fitted to label exposure. Eight parameters are fitted, each to one target. **28/42 anchors hit: numerics 3/3, PK 6/6, calibration 9/10, held-out trial tests 10/23.** The NUC virology arms are reproduced (ETV HBeAg+ mean fall 6.94 vs 6.9 log; ETV HBeAg− 97.8 vs 90 %; TDF HBeAg− 100 vs 93 %), as are HBsAg loss rates and untreated HCC incidence. Recorded misses: Peg-IFN off-treatment virological control (2.5 vs 32 %; 7 vs 43 %), ALT normalisation (99 vs 68 %), TDF HBeAg+ (96 vs 76 %), long-term HBsAg decline (77 vs 36 y to loss), and the HCC benefit of NUCs (HR 0.09–0.12 vs 0.37–0.49). References: 46/46 verified. |

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| **Compile (blocking)** | `chb_mrgsolve_model.R` did not compile: `ETV_Cp`, `TFV_Cp` and `IFN_Cp` were declared as `double` in `$MAIN` and again as `capture` in `$TABLE` ("redefinition"). The Shiny app embedded a second copy of the same code and failed the same way. |
| **Units (blocking)** | PK rates were per hour (ka 0.9/h, CL 10.5 L/h) and dosing used `ii = 24`, but all disease rates (δ, c, cccDNA, ALT, fibrosis) were per day and the simulation ran for 1095 "days". So ETV and TDF were dosed every 24 days, and Peg-IFN (`ii = 168`) every 24 weeks. |
| **Behaviour once patched** | After removing the duplicate declarations: the **untreated** patient cleared HBV DNA to 0 within a year, and all six arms gave identical year-1 HBV DNA (0), ALT (80.0) and fibrosis (1.38). ALT never moved off baseline, and the HCC "risk" was an unbounded dimensionless integral (3.17 at 3 y). The baseline was not a steady state. |
| **Internal contradictions** | The summary printout claimed a cccDNA half-life of ~33 d from δ_ccc = 0.003/d, which actually gives 231 d. The `CTL_kill` term was computed but never used. Innate IFN, CTL and exhaustion had no data anchor. |
| **Calibration claims** | The header listed four calibration trials, but no parameter was fitted and no output was compared with them. The README said viral kinetics were calibrated to "Perelson AS et al. (Hepatology 2012)" and HCC risk to "PAGE-B score data". Neither appears anywhere in the code. |
| **Shiny** | Could not start (same compile error). It had 6 tabs on the shinydashboard/plotly/DT stack, with its own copy of the ODEs. |
| **Map** | Two edges pointed to undefined node names (`HBeAg_precursor`, `HBeAg_tolerogen`), which Graphviz silently rendered as blank ellipses. One node was isolated. Four inhibitory edges (CpG methylation, APOBEC3, ISGs, IFN on exhaustion) had no tee head. `splines=ortho` silently dropped **every** edge label, and three `lhead` attributes pointed to the wrong cluster. Drug labels carried v1's wrong PK (ETV ka 0.9/h, Vc 73 L, F 37 %; Peg-IFN "ka 0.04/h, t½ 10–20 h"). |
| **References** | `validate_refs.py`: **9/55 verified**. 44 PMIDs pointed to unrelated papers (e.g. "Cognitive impairments in adult mice with RIP140 overexpression", "Demography of reintroduced Eastern bluebirds", "Maternal diabetes and renal agenesis"), and 2 entries had no PMID. Several key trials were cited under wrong PMIDs (Chang 2006 ETV as 16672700; Marcellin 2008 TDF as 18685079). |

## 2. v2 design and changes · 변경 사항

| Change | Detail |
|---|---|
| Time base | Days everywhere: PK (ETV ka 36/d, ...), dosing (`ii = 1`, Peg-IFN `ii = 7`), virology and immunology. |
| PK | Two-compartment ETV and TFV models fitted to label exposure (ETV SS Cmax 4.2 / Cmin 0.30 ng/mL / AUC 14.7; TFV Cmax 300 / Cmin 64 / AUC 2286). Peg-IFN-α2a SC fitted to single-dose Cmax 14 ng/mL at 3.5 d and SS 25/16. Effect sites for ETV-TP (t½ 15 h) and TFV-DP (t½ 4 d, assumption). |
| NUC PD | Log-suppression Emax: log10 block of new rcDNA synthesis = LSMAX·(1−(1−f_ETV)(1−f_TDF)). TFV EC50 is set so TDF is equipotent to ETV at label doses (ETV 0.1 mg gives a lower f, for dose-response). |
| Virology | Target/infected hepatocytes with regeneration. Per-cell cccDNA is replenished by recycling. Two replicative pools (t½ 1 d, Murray 2006; 18 d, Tsiang 1999) feed virions (t½ 4 h). This reproduces the 5–7-log serum fall with only ~1 log of cccDNA loss and ~0.2 log of HBsAg loss (Wong 2013). A Tsiang-style infected-cell-loss second phase cannot do this without an equal fall in cccDNA. |
| Antigens | HBsAg from cccDNA (FC) plus integrant-bearing cells (Z; Wooddell 2017). HBeAg from cccDNA only. HBV RNA is an output. |
| Immunity | Exhaustion X is driven by HBV DNA and HBsAg (Boni 2001, 2007). Killing and an equal non-cytolytic cccDNA purge scale with (1−X) and with Peg-IFN (×(1+GIFN·f)). |
| Liver | ALT = killing flux + replication-linked bystander inflammation. Fibrogenesis is driven by ALT above the ULN through HSC. HCC hazard = REVEAL HBV DNA gradient (108 → 1152 /10⁵ py) × exp(BF·(F−1)). |
| Steady state | β, rT, krec, Z input, kX, H0 and ALT0 are solved per patient, so untreated is exactly stationary. Only fibrosis and the HCC hazard evolve. |
| Population | `chb_pop()`: trial-like cohorts (ETV and TDF HBeAg±, cirrhosis). Immune killing is log-normal (log-SD 1.5), LSMAX normal (SD 0.7). Baseline HBV DNA from the trial means (copies converted at 5.82/IU). |
| Fitted (8) | LSMU **8.04** (ETV 67 % <300 c) · KAPMED **5.7×10⁻⁴/d** (cccDNA −1 log/y) · FC **0.227** (HBsAg −0.2 log/y) · HBeAg-loss threshold THE **0.84 log** (ETV 21 %) · GIFN **2.35** (Lau 32 %) · KFP **0.216** (REVEAL cirrhosis 36 %) · KFR **6.6×10⁻⁴/d** (Chang 2010) · BF **0.388** (Liaw placebo HCC 7.4 %). The virology fit was run in two coordinate-descent rounds; round 2 moved every value by <2 %. |
| Assumptions (not fitted) | Hepatocyte turnover t½ 1.9 y; per-cell cccDNA t½ 3.8 y without recycling; KAPOM 1.5; HBsAg t½ 4 d; HBeAg t½ 7 d; X recovery t½ 90 d; Peg-IFN Emax 0.9 / EC50 5 ng/mL; ASO liver t½ 24 d, Emax 2 log, EC50 600 mg; integrant-cell immune clearance 0.3×. |
| Identifiability notes | (1) LSMU 8 log means the RT block is effectively complete; the wk-48 response is set by replicative-pool turnover (t½ 18 d) and baseline load, not by the drug's residual potency. (2) With HBeAg tied to cccDNA, a 2-log HBeAg-loss rule capped HBeAg loss at ~10 % once cccDNA fell by the observed 1 log, so the threshold was fitted (0.84 log). (3) KFP and KFR are not jointly identifiable: repeated sweeps scaled both ~3× per round at a constant ratio (~330), so one sweep (KFP→KFR→KFP) was used. (4) The Chang 2010 target was scored among patients with baseline F ≥ 1, because a 1-point Ishak fall needs measurable baseline fibrosis. |
| Structural fixes made during calibration | Bystander ALT now scales with absolute HBV DNA, not each patient's own baseline (otherwise low-viraemia carriers had spurious ALT). Fibrogenic drive is ALT above the ULN (40 U/L), not above normal (25 U/L). With the latter, ALT-normalised patients kept 20–30 % of their fibrogenic drive, and no (KFP, KFR) pair fitted both natural history and regression. |

## 3. Results · 결과 (`chb_validation_output.txt`)

### 3.1 Numerics and PK
- Untreated 10-y drift (12 states, HBeAg± cohorts): **3.3×10⁻⁹**. Solver tolerance (rtol 1e-8 vs 1e-6) changes wk-48 log HBV DNA by 8×10⁻⁷. T+I ≤ 0.998.
- PK at steady state: ETV Cmax 4.2 / AUC 14.7; TFV Cmax 300 / AUC 2290; Peg-IFN Cmax1 14.1, wk-48 trough 16.1 (all hit).

### 3.2 Anchors (`chb_validation_anchors.csv`; C = calibration, T = held-out test)

| ID | Quantity | Model | Target | Result |
|---|---|---|---|---|
| C1 | ETV HBeAg+ wk48 <300 copies (Chang 2006) | 68 % | 67 % | HIT |
| C2 | ETV HBeAg+ wk48 HBeAg loss | 20.8 % | 21 % | HIT |
| C3 / C4 | 1-y cccDNA / HBsAg change (Wong 2013) | −0.80 / −0.16 log | −1.0 / −0.2 | HIT |
| T1 | ETV HBeAg+ mean HBV DNA fall (LLOQ-censored) | 6.94 log | 6.9 | HIT |
| **T2** | **ETV HBeAg+ ALT normalisation** | **99 %** | **68 %** | **MISS** |
| **T3 / T3b** | **1-y HBV DNA fall (censored at 12 IU/mL) / <12 IU/mL (Wong, mixed-potency NUCs)** | **7.4 log / 54 %** | **5 / 75 %** | **MISS** |
| T4 / T5 | ETV HBeAg− <300 copies / mean fall (Lai 2006) | 97.8 % / 5.05 log | 90 % / 5.0 | HIT |
| **T6** | **TDF HBeAg+ <400 copies (Marcellin 2008)** | **95.5 %** | **76 %** | **MISS** |
| T7 / T8 | TDF HBeAg− <400 copies / HBeAg+ HBsAg loss | 100 % / 0.25 % | 93 % / 3 % | HIT |
| C5 | Peg-IFN HBeAg+ wk72 HBeAg loss (Lau 2005) | 30.8 % | 32 % | HIT |
| **T9** | **Peg-IFN HBeAg+ wk72 <1e5 copies** | **2.5 %** | **32 %** | **MISS** |
| T10 | Peg-IFN HBeAg+ wk72 HBsAg loss | 0.75 % | ~3 % | HIT |
| **T11 / T12** | **Peg-IFN HBeAg− wk72 <20,000 / <400 copies (Marcellin 2004)** | **7.3 % / 4.3 %** | **43 % / 19 %** | **MISS** |
| T13 | Peg-IFN HBeAg− wk72 HBsAg loss | 1.5 % | 3.4 % | HIT |
| **T14 / T15** | **Median time to HBsAg loss on NUC, HBeAg+ / − (Zoutendijk 2011)** | **77 / 99 y** | **36 / 39 y** | **MISS** |
| T16 | Bepirovirsen 24 wk on NA: sustained HBsAg + DNA loss (Yuen 2022) | 2.3 % | 9 % | HIT (weak: mean EOT HBsAg fall only 0.58 log) |
| C6 / T17 | REVEAL 11-y cirrhosis, ≥1e6 / <300 copies (Iloeje 2006) | 36 % / 9.5 % | 36.2 % / 4.5 % | HIT / HIT |
| **C7** | **REVEAL 13-y HCC, ≥1e6 copies (Chen 2006)** | **24.1 %** | **14.9 %** | **MISS (calibration)** |
| C8 | REVEAL 13-y HCC, <300 copies | 1.5 % | 1.3 % | HIT |
| C9 | ETV ~6 y fibrosis improvement, baseline F ≥ 1 (Chang 2010) | 78.6 % | 88 % | HIT |
| **T18** | **TDF 5 y cirrhosis regression (Marcellin 2013)** | **100 %** | **74 %** | **MISS** |
| C10 | Advanced fibrosis placebo HCC by 32 mo (Liaw 2004) | 7.3 % | 7.4 % | HIT |
| **T19** | **HCC HR, NUC vs placebo (Liaw 2004)** | **0.12** | **0.49** | **MISS** |
| T20 | Untreated 5-y HCC (Hosaka 2013 control) | 14.6 % | 13.7 % | HIT |
| **T21 / T22** | **ETV 5-y HCC / HR (Hosaka 2013)** | **1.5 % / 0.09** | **3.7 % / 0.37** | **MISS** |

**28/42 overall; calibration 9/10; held-out 10/23.**

### 3.3 What the misses mean
- **Peg-IFN off-treatment control (T9, T11, T12).** The model has no durable post-IFN immune memory. Once dosing stops, the transcription block and killing boost vanish and HBV DNA returns to near baseline, so sustained responses are mostly missed. HBeAg loss (C5) is hit, partly because on-treatment HBeAg suppression by the transcription block alone crosses the 0.84-log threshold (Peg-IFN wk-48 HBeAg "loss" 76 %, falling to 27 % by wk 72).
- **ALT (T2).** Normalisation is almost universal on NUC because bystander ALT tracks log HBV DNA. Persistent ALT elevation from non-viral causes (steatosis, alcohol) is not modelled.
- **TDF HBeAg+ (T6).** The TDF cohort's lower baseline (8.64 vs 9.62 log copies) moves the model more than the trials: response is too sensitive to baseline load. T3/T3b point the same way and also reflect Wong's mixed lamivudine/adefovir/telbivudine cohort.
- **HBsAg (T14, T15).** On-NUC HBsAg decline slows after year 1 (integrant pool), so median extrapolated time to loss is about 2× Zoutendijk's.
- **HCC on treatment (T19, T21, T22) and C7.** All the HCC benefit of suppression comes from the REVEAL viraemia gradient, so NUCs remove ~90 % of hazard vs the observed 50–63 %. Residual risk from integration, age and established cirrhosis is under-represented. C7 is missed because REVEAL-like high-viraemia patients progress to cirrhosis in the model, and the fibrosis multiplier then raises HCC.
- **Fibrosis regression (T18).** With ALT normalised, regression is near-universal. KFP/KFR are not separately identifiable (see Section 2).
- **Bepirovirsen (T16)** hits the window only because the window is wide. The modelled HBsAg fall at end of treatment (0.58 log) is far smaller than in B-Clear responders, and the ASO knockdown parameters are unfitted assumptions.

### 3.4 Scenario summary (HBeAg+ cohort, N = 200)
| Scenario | <300 c wk48 | HBeAg loss wk48 / wk72 | HBsAg loss wk72 | ALT normal wk48 |
|---|---|---|---|---|
| Untreated | 0 % | 0 / 0 % | 0 % | 0.5 % |
| ETV 0.5 mg | 61 % | 20 / 32 % | 0 % | 98.5 % |
| TDF 300 mg | 62 % | 20 / 32 % | 0 % | 98.5 % |
| Peg-IFN 48 wk | 1.5 % | 76 / 27 % | 0.5 % | 6 % |
| ETV + Peg-IFN | 77.5 % | 92 / 57 % | 0.5 % | 98 % |
| ETV + bepirovirsen 24 wk | 61.5 % | 20 / 32 % | 0 % | 98.5 % |
| ETV 0.1 mg | 20 % | 20 / 32 % | 0 % | 83.5 % |
| ETV 48 wk then stop | 61 % | 20 / 15 % | 0 % | 98.5 % (wk-72 <300 c: 0 %, universal relapse) |

## 4. Shiny
- `chb_shiny_test.R`: **72/72 outputs** render across 6 input cases (12 outputs each): ETV, TDF, Peg-IFN with high immune killing, ETV + bepirovirsen in a cirrhotic, untreated, and ETV stop at week 48.
- Headless Chromium: **8 tabs, 0 Shiny errors, 0 page errors.** The virology tab was rendered and inspected: multiphasic HBV DNA decline, with cccDNA and HBV RNA falling about 0.5 log/y.
- The app now sources `chb_mrgsolve_model.R` and has no ODE copy of its own. It depends only on shiny, ggplot2, dplyr and tidyr (shinydashboard, plotly and DT were dropped). Tab 8 shows the live anchor table.

## 5. Map
Fixed: the two undefined nodes were linked to the real nodes, and the isolated node was connected. Four inhibitory edges now have tee heads (28 tee edges in total), and the wrong `lhead` attributes were removed. `newrank=true` plus `splines=true` make edge labels render again. PK/PD labels were updated to the v2 fitted values. The siRNA node now represents HBV-RNA knockdown (bepirovirsen modelled, siRNA map-only), with an extra edge to pgRNA. A new integrated-DNA → HBsAg edge represents the FC split. The title carries the legend (arrow, tee, dashed = not an ODE term). Re-rendered: **154 nodes, 202 edges, 10 clusters**, SVG and 150-dpi PNG.

## 5b. References
Rebuilt: **46 entries**, every author/title/journal/year generated from the PubMed `esummary` record, each with a role (8 Calibration, 12 Test anchor, 3 PK, 23 Background). `validate_refs.py`: **46/46 verified** (v1: 9/55). Trial numbers used as anchors were read from the PubMed abstracts in this session.

## 6. Files
New: `chb_calibrate.R`, `chb_calibrate_liver.R`, `chb_calibration_output.txt`, `chb_validate.R`, `chb_validation_output.txt`, `chb_validation_anchors.csv`, `chb_shiny_test.R`, `chb_shiny_test_output.txt`, this report.
Rewritten: `chb_mrgsolve_model.R`, `chb_shiny_app.R`, `chb_references.md`, `README.md`. Fixed and re-rendered: `chb_qsp_model.dot/.svg/.png`.

## 5. Independent second build (cross-check) · 독립 2차 빌드

A second run of the validation routine on the same day rebuilt the model from v1 in parallel,
without seeing this build. It is kept in [second_build/](second_build/) as a cross-check; this
canonical model is unchanged. See
[second_build/chb_validation_report.md](second_build/chb_validation_report.md).

| | Canonical v2 (this report) | Second build |
|---|---|---|
| Structure | 26 ODEs in days; PK fitted to label exposure | 26 compartments in days; each virtual patient's chronic set point solved in closed form in `$MAIN` (exact fixed point, 10-y drift ≤ 0.03 log10) with the uninfected liver as a second fixed point; HBsAg split between cccDNA transcription and an integrated-DNA pool `Z`; HBsAg-driven reversible exhaustion with all killing by `FE = E(1−X)/(1−XREF)`; TAF loads hepatic TFV-DP directly; siRNA (q4w) and ASO (weekly) variants |
| Fitted | 8 parameters, one target each | 19 virological/immune parameters (Nelder-Mead) plus 6 natural-history parameters fitted separately to the two REVEAL extremes |
| Anchors | 28/42, held-out 10/23 | 52/65, held-out 27/38 |
| References | 46/46 | 57/57 |
| Shiny | own app | 8 tabs, 65/65 `testServer` outputs over 5 regimens |
| Map | 154 nodes, 10 clusters | 129 nodes, 11 clusters, 43 inhibition edges |

**Agreement.** Both builds independently found the same v1 failures: the model never compiled
(`capture` redefinition), PK was per hour on a day clock so nucleos(t)ides were dosed every 24 days
and Peg-IFN every 168, the untreated patient cleared HBV by himself, every arm gave identical
output, and most of the references were wrong. Both rebuilt in days, both reproduce the entecavir
and tenofovir virological arms, and both treat HBsAg as largely integrant-derived in HBeAg-negative
disease.

**Same structural miss.** Neither build reproduces functional cure. In the second build HBsAg loss
is 0 % in every arm (siRNA 0 vs 7 %, siRNA + Peg-IFN 0.5 vs 23 %, ASO 0 vs 19.5 %, TDF + Peg-IFN
0 vs 9.1 %), because transcript knock-down is bounded and the integrant-bearing pool clears by at
most ~2 logs over 48 weeks. Both builds also over-predict the HCC benefit of nucleos(t)ides and
ALT normalisation on Peg-IFN.

**Differences.** The second build hits all 10 PK anchors and the held-out TDF, TAF and REVEAL
anchors (including the middle viral-load strata, which were not fitted), but its second-phase viral
decline is about ten times too fast (-0.19 vs -0.017 log10/day), so only 34.8 % of its patients
relapse after stopping a nucleos(t)ide at 5 years, where essentially all should. This build's
long-term HBsAg decline and Peg-IFN off-treatment control are the weaker points instead.

**A further mrgsolve trap found by the second build.** When a dose is given as a rate-based
infusion, mrgsolve derives the duration as `amt × F / rate`. Any compartment with `F < 1` therefore
ends its infusion early: every TDF arm silently received drug for 38 of 336 days and looked like a
treatment failure (1 % suppression) until the rate was scaled by the same bioavailability.

