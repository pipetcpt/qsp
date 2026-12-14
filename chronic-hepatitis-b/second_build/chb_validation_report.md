# Chronic hepatitis B QSP model — validation report (independent second build)
# 만성 B형 간염 QSP 모델 — 검증 보고서 (독립 2차 빌드)

> This is the **second build**. Another session of the same routine pushed the canonical v2 first;
> this rebuild was written without seeing it and is kept as a cross-check. See
> [../chb_validation_report.md](../chb_validation_report.md) §5 for the comparison.

| Item | Detail |
|------|--------|
| Validation date | 2026-12-14 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), ggplot2, Graphviz, PubMed E-utilities |
| Model version | v1 (20 states; never compiled) → **v2** (26 compartments, rebuilt) |
| Anchors | **52/65 hit**, of which **27/38 were held out** (not used in any fit) |
| Verdict | **FAIL → PASS (v2, misses recorded).** v1 never compiled; patched, it cured untreated patients in 28 days and gave identical output in all six arms. v2 compiles and runs, has an exact chronic and an exact uninfected steady state, reproduces the PK of all four drug classes, the entecavir, tenofovir, TAF and peginterferon trials, and the REVEAL cirrhosis and HCC gradients. It does **not** reproduce functional cure (HBsAg loss is 0 % in every arm), the classical two-phase viral decay slopes, or universal relapse after stopping a nucleos(t)ide; these are listed in section 4. References went from 9/55 to 57/57 verified. |

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| **Compile (blocking)** | `mcode()` failed: `ETV_Cp`, `TFV_Cp` and `IFN_Cp` were declared as `double` in `$MAIN` and again as `capture` in `$TABLE` (`error: redefinition of 'capture ETV_Cp'`). The same model text was embedded in the Shiny app, so the app could not start either (and it additionally needed `shinydashboard`, `plotly` and `DT`). The file header said "Run this script in R with mrgsolve installed" — it never had been. |
| **Units (blocking)** | PK parameters were per hour (`ETV_ka 0.90 /h`, `ETV_CL 10.5 L/h`), disease rates per day (`c_V 0.67 /day`), and the simulation ran with `end = 1095` in days. Dosing used `ii = 24` with that day clock, so entecavir was given **once every 24 days**, not once daily. Peg-IFN used `ii = 168` → once every 168 days instead of weekly. |
| **No steady state** | The untreated patient was not at a set point and cleared the infection by itself: HBV DNA fell from 10⁷ to 1.1 IU/mL by day 28 and to below 1 IU/mL by year 1, with infected cells going to zero. |
| **Every arm identical** | Because the untreated arm already cleared HBV, the untreated, entecavir, TDF, Peg-IFN and combination arms gave the same HBV DNA, ALT (80 → 80 IU/L), fibrosis (1.50 → 1.38) and HCC output at every timepoint. Year-1 "HBV DNA <20 IU/mL" was `TRUE` in all six scenarios, including no treatment. |
| **Drug effect wrong** | `NUC_eff` was 0 at the first dose and reached 0.31 only on day 3; entecavir plasma peaked at 0.0017 ng/mL (observed ~4.2 ng/mL) because mg doses were divided by a 73 L volume on the wrong clock. Peg-IFN "plasma" reached 5.7 ng/mL units that were never defined. |
| **ALT, fibrosis, HCC** | ALT was driven by `delta_I*I*CTL_eff*k_ALT_I` with the infected-cell compartment already at zero, so ALT never moved off its initial value in any arm. `HCC_risk` was a bare accumulator reaching 3.17 (dimensionless, >1) in three years in every arm, untreated and treated alike. Fibrosis fell in the untreated arm. |
| **Scenarios** | 6 scenarios were declared; only "ETV + siRNA" produced any difference from untreated (an HBsAg offset), and the siRNA effect was applied as an increase in HBsAg *clearance* with no effect on production. |
| **Map** | 157 nodes, 10 clusters. `splines=ortho` detached many edge labels. ISG → RT inhibition and APOBEC3 → cccDNA were drawn as plain activation arrows (23 of ~199 edges carried a tee). ETV PK labels quoted the invalid v1 constants (`ka=0.9/h, Vc=73 L, F~37 %`). |
| **References** | **9 of 55** PMIDs resolved to the cited paper. 44 were real papers under wrong PMIDs (e.g. "Treatment of HCV infection by targeting microRNA" cited as a CHB immunology paper; a veterinary oryx-mortality paper; "Maternal diabetes and renal agenesis"), and 2 entries had no PMID at all. |

## 2. v2 model · v2 모델

Time unit is the **day** for every state. 26 compartments.

| Block | States | Mechanism (source) |
|---|---|---|
| Entecavir | `ETV_GUT ETV_C ETV_P ETV_E` | Two-compartment PK with a hepatocyte ETV-TP effect site (t½ 15 h). Cmax,ss 4.0 ng/mL, Cmin,ss 0.17 (label 4.2 / 0.3; Yan 2006, PMID 17050790). |
| Tenofovir | `TFV_GUT TAF_GUT TFV_C TFV_P TFV_E` | TDF 300 mg and TAF 25 mg feed the same TFV PK; TAF gives ~10 % of the plasma TFV exposure but loads TFV-DP directly in hepatocytes (Agarwal 2015, 25450717). TFV t½ 17 h; TFV-DP effect site t½ 60 h (Kearney 2004, 15217303). |
| Peg-IFN alfa-2a | `PEG_SC PEG_C` | Absorption-limited SC PK; steady-state trough ~16 ng/mL, peak:trough 1.4 (label). Three separable effects: cccDNA transcription block, cccDNA degradation (APOBEC3; Lucifora 2014), effector expansion. |
| Knock-down | `KD_SC KD_LIV` | GalNAc-siRNA q4w (xalnesiran/JNJ-3989 like) or weekly ASO (bepirovirsen like, `ASO_PAR`). Degrades transcripts from **both** cccDNA and integrated DNA, so it lowers HBsAg, HBeAg and rcDNA. |
| Hepatocytes | `H I` | Logistic regeneration; infection `BETA*V*H`; CTL cytolysis `KK*FE*I`; non-cytolytic cure `KC*FE*I` returning I to H (Guidotti 1999, 10221919; Xia 2016, 26416327). |
| Intracellular | `C R` | cccDNA per infected cell, amplified by capsid rcDNA recycling with a capacity limit, lost by slow decay, dilution on division (Allweiss 2018, 28428345) and IFN degradation. rcDNA `R` is what the nucleos(t)ides block. |
| Serum markers | `V S Z EAG` | Virion clearance t½ 1.1 d (Tsiang 1999). HBsAg from cccDNA transcription **and** from an integrated-DNA pool `Z` (Wooddell 2017, 28954926), whose weight `FZ` is ~0.1 in HBeAg-positive and ~0.6 in HBeAg-negative patients. HBeAg from precore mRNA only. |
| Immunity | `E X` | Saturable antigen-driven clonal expansion (antigen = `I*C + WZ*Z`); exhaustion `X` driven sigmoidally by HBsAg and reversible (Boni 2007, 17287266; Fisicaro 2010, 19800335). Functional effector `FE = E(1-X)/(1-XREF)` drives all killing, so antigen reduction restores function. Anti-HBs seroconversion accelerates HBsAg clearance once antigen is low and `FE` has recovered. |
| Clinical | `ALT FIB CHCC` | ALT from cytolysis. Fibrosis driven by necroinflammation and viral replication with regression under suppression (Marcellin 2013, 23234725). HCC hazard log-linear in age, fibrosis and log10 HBV DNA (REVEAL: Chen 2006, Iloeje 2006). |

### 2.1 Exact set point

Each virtual patient is specified by targets (`V0 I0 S0 FZ EA0 E0 X0`). `$MAIN` solves the
infection, production and immune constants (`BETA PV AC AZ AE PHIZ KAMP KRP KX KPE`) in closed
form so that those targets are an exact fixed point. The uninfected liver is a second exact fixed
point. v1 had neither.

## 3. Results · 결과

Full output: `chb_validation_output.txt`; machine-readable: `chb_validation_anchors.csv`
(65 anchors, each marked CAL = used in a fit, TEST = held out).

| Section | CAL | TEST | Hit |
|---|---|---|---|
| Numerics and steady state | 9 | 0 | 9/9 |
| Pharmacokinetics | 0 | 10 | 10/10 |
| Viral kinetics | 0 | 3 | 1/3 |
| Nucleos(t)ide trials | 9 | 7 | 15/16 |
| Peginterferon | 3 | 5 | 7/8 |
| Transcript knock-down | 2 | 4 | 2/6 |
| Natural history (REVEAL) | 4 | 8 | 8/12 |
| Stopping therapy | 0 | 1 | 0/1 |
| **Total** | **27** | **38** | **52/65** |

### 3.1 Numerics

Every untreated virtual patient holds its set point exactly: the largest drift over ten years is
0.03 log10 in HBV DNA and 0.02 log10 in HBsAg across the three phenotypes. The uninfected liver
does not move at all (hepatocyte mass drift < 1e-6, ALT 22.0 IU/L at 10 y). Replacing once-daily
oral dosing by the equivalent zero-order input changes week-48 HBV DNA by < 0.002 log10, which is
what makes the population runs affordable.

### 3.2 Pharmacokinetics (all held out) — 10/10

| Check | Model | Reference |
|---|---|---|
| Entecavir 0.5 mg Cmax,ss / Cmin,ss | 3.99 / 0.15 ng/mL | 4.2 / 0.3 (label; Yan 2006) |
| TDF 300 mg: TFV Cmax,ss; AUC0-24 | 260 ng/mL; 2259 ng·h/mL | ~300; ~2290 (Kearney 2004) |
| TFV terminal half-life | 21.9 h | 17 h |
| TAF 25 mg: plasma TFV AUC vs TDF | 10.0 % | ~10 % (Agarwal 2015) |
| TAF 25 mg: intrahepatic TFV-DP vs TDF | 111 % | comparable antiviral activity |
| Peg-IFN alfa-2a trough; peak:trough; tmax | 15.5 ng/mL; 1.42; 97 h | ~16; 1.5-2; 72-96 h |

### 3.3 Treatment trials

| Trial arm | Model | Target |
|---|---|---|
| ETV HBeAg+ wk48 <300 copies/mL (CAL) | 66.8 % | 67 % (Chang 2006) |
| ETV HBeAg+ wk48 mean change | -6.97 log10 | -6.9 log10 |
| ETV HBeAg+ wk48 HBeAg loss (CAL) | 24.5 % | 21-22 % |
| ETV HBeAg- wk48 <300 copies/mL (CAL) | 86.4 % | 90 % (Lai 2006) |
| **TDF HBeAg+ wk48 <400 copies/mL** (TEST) | 68.5 % | 76 % (Marcellin 2008) |
| **TDF HBeAg- wk48 <400 copies/mL** (TEST) | 89.5 % | 93 % |
| **TDF HBeAg+ wk48 ALT normal** (TEST) | 75.5 % | 68 % |
| **TAF HBeAg+ wk48 <29 IU/mL** (TEST) | 57.5 % | 64 % (Chan 2016) |
| **TAF HBeAg- wk48 <29 IU/mL** (TEST) | 81.1 % | 94 % (Buti 2016) — miss |
| **ETV 0.5 vs 0.1 mg, wk22** (TEST) | -0.28 log10 | -0.31 (Lai 2002) |
| Peg-IFN HBeAg+ wk72 HBeAg loss (CAL) | 32.8 % | 32 % (Lau 2005) |
| **Peg-IFN HBeAg- wk72 <20,000 copies/mL** (TEST) | 41.4 % | 43 % (Marcellin 2004) |
| **Peg-IFN HBeAg- wk72 <400 copies/mL** (TEST) | 19.2 % | 19 % |
| HBsAg decline on NUC, y1-y3 (CAL) | -0.08 log10/y | -0.12 (Zoutendijk 2011) |

### 3.4 Natural history (REVEAL)

Only the two extreme strata were fitted; the middle strata are held out.

| HBV DNA (copies/mL) | Cirrhosis at 11 y, model | Iloeje 2006 | HCC at 11.4 y, model | Chen 2006 |
|---|---|---|---|---|
| <300 | 11.3 % | 4.5 % (miss) | 2.3 % | 1.3 % |
| 1e4-1e5 | 16.0 % | 9.8 % | 6.6 % | 3.6 % |
| 1e5-1e6 | 28.5 % | 23.5 % | 9.7 % | 12.2 % |
| >=1e6 | 39.0 % | 36.2 % | 14.4 % | 14.9 % |

Fibrosis regression under five years of TDF is 72.6 % of patients by at least one stage
(Marcellin 2013: 51 %, held out, hit).

### 3.5 Shiny

The v1 app embedded the model text that would not compile and needed `shinydashboard`, `plotly`
and `DT`. The v2 app `source()`s the model file instead, so it cannot drift from it, and needs only
shiny, ggplot2, dplyr and mrgsolve. `chb_shiny_test.R` drives it through `testServer` under five
regimens (HBeAg-positive on entecavir, Peg-IFN alone, HBeAg-negative on TDF + siRNA, TAF + ASO +
Peg-IFN, and no treatment): **65/65 outputs render, 0 failures**.

### 3.6 References

v1: 9 of 55 PMIDs resolved to the cited paper. v2: the file was regenerated from PubMed records,
**57/57 verified** by `python3 scripts/validate_refs.py chronic-hepatitis-b/chb_references.md`.
Each entry says what it is used for, and whether it was a calibration source or a held-out anchor.

### 3.7 Map

Rewritten against the v2 ODEs: 129 nodes, 11 clusters, 197 edges of which 43 are inhibition,
killing or degradation edges drawn with `arrowhead=tee`. The 26 ODE compartments carry bold
borders and their state names. `splines=ortho` was replaced by `splines=true`, so edge labels stay
attached. Nucleos(t)ide edges now stop at reverse transcription and no longer touch cccDNA
transcription, HBsAg or HBeAg. Re-rendered to SVG and 150 dpi PNG.

## 4. Misses and limitations · 한계

| Miss | Model | Target | Why |
|---|---|---|---|
| **HBsAg loss in every arm** (siRNA 0 % vs 7 %, siRNA + Peg-IFN 0.5 % vs 23 %, ASO 0 % vs 19.5 %, TDF + Peg-IFN 0 % vs 9.1 %) | 0-0.5 % | 3-23 % | Functional cure needs HBsAg below 0.05 IU/mL. In the model HBsAg has two floors: transcript knock-down is bounded (max ~92 % at steady state, so ~8 % of production survives) and the integrant-bearing pool `Z` is cleared only by effector killing with a help threshold, which over 48 weeks removes at most ~2 logs. A deterministic model with these two floors cannot reach a 4-5 log HBsAg drop, so the all-or-none responder behaviour seen in the trials is not reproduced. Fixing this properly needs transcriptional silencing of integrants and/or a stochastic clearance step, which is left for the next validation. |
| First-phase viral slope | -0.05 log10/d | -0.26 | Entecavir reaches its hepatocyte effect site with a 15 h half-life, so on day 1 the block is not yet maximal. The week-4 drop (-4.95 vs -4.3) is still right. |
| Second-phase slope (day 7-28) | -0.19 log10/d | -0.017 | Infected cells, cccDNA and the capsid pool all fall together once replication is blocked, and reversal of exhaustion accelerates killing, so the model's second phase is an order of magnitude too fast. The endpoint rates at week 48 are unaffected (they are set by the plateau), but intermediate cccDNA and infected-cell levels are too low. |
| Relapse after stopping a NUC at 5 y | 34.8 % | ~100 % | The same over-fast intracellular decline: by year 5 many virtual patients have so little cccDNA left that stopping treatment does not lead to rebound. |
| HCC risk ratio of NUC vs untreated in advanced fibrosis | 0.19 | 0.53 | The HCC hazard is log-linear in viral load with no residual risk from prior injury or integration, so suppression removes too much of the risk. |
| Cirrhosis in the lowest REVEAL stratum | 11.3 % | 4.5 % | Fibrosis susceptibility is lognormal with a wide spread (needed for the gradient), which gives a tail of progressors at low viral load. |
| Peg-IFN HBeAg- ALT normalisation | 76 % | 59 % | ALT is driven only by immune cytolysis, so the model normalises ALT whenever the virus is controlled. |
| TAF HBeAg- wk48 <29 IU/mL | 81 % | 94 % | TAF is given the same maximal effect as TDF; the model's HBeAg-negative population is slightly more resistant than the trial's. |


## 5. Files · 파일

| File | Role |
|---|---|
| `chb_mrgsolve_model.R` | v2 model, virtual-population generator (`chb_vp`, `chb_screen`), dosing (`chb_dose`), runner (`chb_run`) |
| `chb_calibrate.R` → `chb_calibration_output.txt` | Nelder-Mead fit of the global parameters to the calibration anchors |
| `chb_validate.R` → `chb_validation_output.txt`, `chb_validation_anchors.csv` | Validation run; every anchor marked CAL (fitted) or TEST (held out) |
| `chb_shiny_app.R`, `chb_shiny_test.R` → `chb_shiny_test_output.txt` | 8-tab dashboard that sources the model file, and its `testServer` check |
| `chb_qsp_model.dot/.svg/.png` | Mechanistic map, re-rendered |
| `chb_references.md` | 57 references, all verified against PubMed |
