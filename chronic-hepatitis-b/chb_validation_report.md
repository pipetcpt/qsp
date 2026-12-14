# Chronic hepatitis B QSP model — validation report
# 만성 B형 간염 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-14 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), ggplot2, Graphviz, PubMed E-utilities |
| Model version | v1 (20 states; never compiled) → **v2** (26 compartments, rebuilt) |
| Verdict | **FAIL → PASS (v2, misses recorded).** PLACEHOLDER_VERDICT |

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

PLACEHOLDER_RESULTS

## 5. Files · 파일

| File | Role |
|---|---|
| `chb_mrgsolve_model.R` | v2 model, virtual-population generator (`chb_vp`, `chb_screen`), dosing (`chb_dose`), runner (`chb_run`) |
| `chb_calibrate.R` → `chb_calibration_output.txt` | Nelder-Mead fit of the global parameters to the calibration anchors |
| `chb_validate.R` → `chb_validation_output.txt`, `chb_validation_anchors.csv` | Validation run; every anchor marked CAL (fitted) or TEST (held out) |
| `chb_shiny_app.R`, `chb_shiny_test.R` → `chb_shiny_test_output.txt` | 8-tab dashboard that sources the model file, and its `testServer` check |
| `chb_qsp_model.dot/.svg/.png` | Mechanistic map, re-rendered |
| `chb_references.md` | 57 references, all verified against PubMed |
