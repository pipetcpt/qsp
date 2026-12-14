# Chronic gastritis QSP model — validation report
# 만성 위염 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-14 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve (compiled and run), shiny `testServer`, ggplot2, headless Chromium (Playwright), Graphviz, PubMed E-utilities |
| Model version | v1 (21 ODEs; never compiled) → **v2** (24 ODEs, rebuilt) |
| Verdict | **FAIL → PASS (v2, misses recorded).** v1 did not compile. Patched to run, it had no steady state, ran per-day rates on an hourly clock, and could not eradicate *H. pylori* under any regimen. Its Correa cascade completed in one year, and 2 of 7 scenarios were mislabelled. v2 is a new model in days. Its uninfected state has exactly zero drift, and 17 fitted or solved parameters are each tied to a named source. It hits **23/35 held-out anchors**. All 71 references verify (v1: 21/60). |

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| **Compile (blocking)** | `mcode` failed validation: all 21 compartments were declared in both `$CMT` and `$INIT` (duplicated names), 20 of them were also in `$CAPTURE`, and `F_AMX`/`F_CLR`/`F_MTZ` are reserved bioavailability symbols. |
| **Runner** | With those fixed, scenario 1 crashed (`ev()` with zero rows), and every other scenario crashed in `do.call(c, named list)`. |
| **Units** | Every rate was annotated "/day" (growth 0.08/d, atrophy 0.0003/d), but simulations ran in hours (`end = 365*24`). The Correa cascade therefore ran 24× too fast: untreated atrophy reached its maximum score of 3 within one year. |
| **Steady state** | None. Untreated IL-8 went from 50 to 600 pg/mL within a day, IL-1β from 5 to 174, and gastrin from 60 to 297 pg/mL. "Normalised 0–1" neutrophils reached 1.20, and acid output (31 mmol/h) exceeded its own maximum (15). |
| **Eradication** | The log10 load used a growth term that does not vanish at low density. Triple therapy drove it to −21.9 log10 CFU (10⁻²² bacteria) and it regrew to baseline by day 30, so **every regimen eradicated 0 %**. The "post-eradication" scenario re-infected and progressed to atrophy 3. |
| **Drugs** | Amoxicillin peaked at 90 mg/L (1 g; observed ~10–20) and clarithromycin at 27.8 mg/L (observed 2–3). The bismuth term was multiplied by 0. CLR resistance was `res_CLR * 0.0` for amoxicillin. "Bismuth quadruple" was triple therapy with a 10 % higher CLR kill. The "MTZ quadruple" contained no bismuth. Vonoprazan was the PPI with two parameters changed. |
| **Calibration** | The header cited Maastricht VI, Graham 2020, Sugano 2017, Correa 1992 and Souza 2012, but no parameter was fitted to data, and 4 of those 5 PMIDs point to unrelated papers. |
| **Shiny** | It needed `shinydashboard` and `plotly` (not installed in the reference toolchain) and embedded the same non-compiling model. |
| **Map** | 171 nodes, 10 clusters. 19 inhibitory edges were drawn as activation, including somatostatin → G cell, IL-10 → NF-κB, Treg → Th1, IL-1β → parietal cell, PPI → H⁺/K⁺-ATPase and eradication → H. pylori. There was a duplicate "H⁺/K⁺-ATPase → HCl: inhibited" edge, and TLR5 → NF-κB was labelled "TRIF". PK labels used v1's invalid constants. `splines=ortho` left edge labels floating, and clusters were filled with their dark border colour. |
| **References** | 21/60 PMIDs resolved to the cited paper. 30 were real papers under wrong PMIDs (e.g. Correa 1992 → a butyrate-enema paper; Maastricht VI → an optic-atrophy paper). 9 could not be found and are probably fabricated (e.g. "Hu 2018, a mathematical model of H. pylori eradication"; "Souza 2012"). |

## 2. v2 model · v2 모델

| Block | States | Mechanism (source) |
|---|---|---|
| PPI | `PPIG PPIC PUMP` | Omeprazole-equivalent dose (Kirchheiner 2009 potency). CL by CYP2C19: ×1 / 0.40 / 0.12 for homEM / hetEM / PM. Covalent pump inactivation ∝ concentration, with pump resynthesis t½ ~42 h. |
| Vonoprazan | `VPZG VPZC VPZE` | V/F 1000 L, t½ 7.9 h (Jenkins 2015). Slow effect site (k_e0 1/d) with reversible inhibition. |
| Acid | — | Secretion S = normal glands × active pumps × (1 − I_VPZ) × (1 − 0.15·activity). pH > 4 HTR = 1/(1 + (S/0.258)^3.64). |
| Antibiotics | `AMXG/C CLRG/C MTZG/C TETG/C BIS` | One-compartment oral PK. The kill rate is the sum of the drug effects. Amoxicillin is Hill-3 (time-dependent). AMX and CLR act only on replicating bacteria, so their effect is scaled by FMIN + (1 − FMIN)·HTR. Resistance multiplies EC50 (CLR ×100, MTZ ×8). Bismuth is topical. |
| *H. pylori* | `LH` | ln(load/10⁸ CFU): growth `RG(1 − H/K)·H/(H + A) − D0 − kill`. The Allee constant places the extinction threshold at 1 CFU, so cure is absorbing and regrowth after failure takes about a week. Carrying capacity = normal glands + 0.5·atrophic glands (IM uninhabitable). |
| Inflammation | `ACT CHR` | Driven by H/(H + 0.01). t½ 7 d and 90 d. |
| Markers | `GAS PG1 PG2` | Gastrin = G0(1 + GI·CHR)·acid feedback. PG I ∝ normal glands × (1 + PI1·inflammation). PG II ∝ (1 − 0.5·IM)(1 + PI2·inflammation). |
| Cascade | `ATR IM` | dATR = KA·η·CHR·normal − KR(1 − CHR)·ATR − KM·η(CHR + M0)·ATR. dIM = KM·η(CHR + M0)·ATR (IM does not regress). |
| Cancer | `CUMH` | HC·e^{0.04(age−50)}·HRISK·(WINF·CHR·normal + ATR + 3·IM). |
| Population | R helpers | Cure is monotone in the individual kill multiplier within each CYP2C19 × CLR-R × MTZ-R stratum. Bisection finds the critical multiplier, so population cure = Σ weights × (1 − Φ(log η*/0.48)). This is exact and smooth. Long-term cohorts are infected at age 5 with atrophy propensity η ~ logN(0, 0.9). |

### 2.1 Calibration (`cgast_calibrate.R` → `cgast_calibration_output.txt`)

| Parameter(s) | Value | Anchor |
|---|---|---|
| `KINACT VIC50 S50 NH` | 14.3 L/mg/d, 1.22 µg/L, 0.258, 3.64 | Kagami 2016 day-7 pH > 4 HTR: esomeprazole 91 / 68 %, vonoprazan 100 / 95 % (exact) |
| `EA EC EB FMIN OMK EC50A` + `cgast_PITT` | 6.44, 5.01, 0.49 /d; 0.029; 0.48; 0.86 mg/L; 0.81 | Furuta 2001 (3 genotypes), Chey 2022 (LPZ triple S and R, VPZ dual S, VPZ triple S), Zhang 2015 (CLR-S, CLR-R), Malfertheiner 2011 quadruple. 10 targets; sum of squared logit errors 2.14 |
| `GI PI1 PI2` | 0.95, 1.11, 1.98 | Solved exactly so that the median infected 50-year-old has Ohkusa's Hp+ means (gastrin 131.9, PG I 81.3, PG II 25.9) |
| `KA` | 2.52×10⁻⁵ /d | Kuipers 1995, 28 % developing atrophy in 11.5 y (2-biopsy readout). **The best attainable value is 21.5 %** (see §3.6) |
| `WINF` | 0.661 | Ohata 2004 HR (Hp+/CAG+) / (Hp+/CAG−) = 2.08 |
| `HC` | 2.59×10⁻³ /y | Uemura 2001: 2.9 % cancer in 7.8 y among infected |

The stage-2 optimum is flat: re-running the optimiser from the stored values moves EC to 4.85 and EB to 0.55 at the same objective (2.142). EM (8/d) and ET (2/d) are fixed a priori because only one MTZ/TET-containing anchor exists. Left free, EM ran away to 265/d.

**Assumptions not pinned to data:**
- Pump resynthesis rate.
- Vonoprazan k_e0.
- *H. pylori* growth rate (1.4/d) and clearance (0.05/d). RG = 3/d was tried: same 22/35 hits, worse fit.
- Amoxicillin Hill coefficient of 3.
- Resistance EC50 shifts.
- Inflammation half-lives.
- The 80/20 split of PG rise between activity and chronic inflammation.
- Gastrin acid-feedback exponent.
- IM conversion rate and inflammation-independent fraction.
- KR (t½ 6 mo, from Ohkusa's histology timing).
- IM hazard weight of 3 (Uemura RRs).
- Age gradient of 0.04/y.
- Atrophy-propensity SD of 0.9.

## 3. Results · 결과

### 3.1 Numerics
- The model compiles, and the full validation script runs in about 20 s on 4 cores.
- **Uninfected 30-year drift is exactly 0** for all host states.
- Infected fast subsystem: LH changes by 7×10⁻⁴ over 60 d (slow habitat loss), and ACT/CHR sit at 0.99.
- rtol 1e-10 does not change any critical kill multiplier.
- All states stay non-negative.

### 3.2 PK and acid

| Quantity | Model | Source / verdict |
|---|---|---|
| CLR 500 mg bid Cmax,ss / Cmin,ss | 2.95 / 0.92 mg/L | Fraschini 1993 (2–3 mg/L): **HIT** |
| MTZ t½ | 7.8 h | Mattila 1983 (~8 h): **HIT** |
| VPZ t½ | 7.9 h | Jenkins 2015 (up to 9 h): **HIT** |
| AMX 1 g Cmax | 18.3 mg/L | Not anchored |
| Esomeprazole 20 mg qd HTR by genotype | 37 / 76 / 99 % | Genotype gradient as in Kagami (qualitative) |
| VPZ 40 mg qd HTR (UK) | 99.5 % | Jenkins 2015 93.2 %: **MISS** (the model has no ethnic PK difference) |
| Gastrin after 4 wk (uninfected): none / OME 20 bid / VPZ 20 bid | 54 / 106 / 185 pg/mL | Jenkins 2015: rises with dose (ordering reproduced) |

### 3.3 Eradication (HIT = within 10 percentage points)

| Anchor | Observed | Model | Verdict |
|---|---|---|---|
| Furuta 2001 RPZ + AMX, homEM / hetEM / PM | 60.6 / 91.7 / 93.8 | 55.9 / 89.5 / 92.0 | fitted |
| Chey 2022 LPZ triple, non-resistant / CLR-R | 78.8 / 31.9 | 78.9 / 62.2 | fitted (**CLR-R not reproduced**) |
| Chey 2022 VPZ dual S / VPZ triple S | 78.5 / 84.7 | 77.4 / 80.0 | fitted |
| Chey 2022 VPZ triple CLR-R / VPZ dual CLR-R | 65.8 / 69.6 | 68.7 / 77.4 | HIT ×2 |
| Chey 2022 all patients, LPZ triple / VPZ triple / VPZ dual | 68.5 / 80.8 / 77.2 | 75.5 / 77.7 / 77.4 | HIT ×3 |
| Zhang 2015 Bi + AMX + CLR, S / R | 98.6 / 76.9 | 98.7 / 83.2 | fitted |
| Zhang 2015 Bi + AMX + MTZ (45 % MTZ-R) | 96.9 | 99.0 | HIT |
| Malfertheiner 2011 quadruple 10 d / OAC 7 d (ITT) | 80 / 55 | 73.6 / 54.4 | fitted / HIT |
| Murakami 2016 VPZ / LPZ triple 7 d (Japan) | 92.6 / 75.9 | 62.7 / 59.2 | **MISS ×2** |
| Yuan 2013 RR of persistence, 14 vs 7 d | 0.65 (0.57–0.75) | 0.31 | **MISS** |
| Fischbach 2007 MTZ-R penalty, Bi quadruple | 14 points | 20.3 | HIT |
| Savoldi 2018 OR of failure, CLR-R | 6.97 | 13.5 | **MISS** |
| Furuta 1998 OME + AMX genotype gradient | 28.6 < 60 < 100 | 15 < 86 < 97 | gradient reproduced |

### 3.4 Biomarkers after eradication (median patient, age 50)

| Anchor | Observed | Model | Verdict |
|---|---|---|---|
| Ohkusa PG I / PG II at 2 mo (Hp− level) | 52.6 / 9.2 | 44.6 / 11.0 | HIT ×2 |
| Ohkusa PG I/II / gastrin at 13.5 mo (Hp− level) | 6.0 / 53.5 | 5.06 / 60.6 | HIT ×2 |
| Osumi PG I/II rise after success / failure | +108 % / +6.8 % | +30 % / 0 % | **MISS** / HIT |
| Park gastrin change at 1 mo | −41 % | −16 % | **MISS** |

### 3.5 Natural history and cancer

| Anchor | Observed | Model | Verdict |
|---|---|---|---|
| Kuipers atrophy developed, infected / regression / uninfected | 28 / 7 / 4 % | 21.5 / 16.4 / 0 % | fitted (best) / **MISS** / **MISS** |
| Uemura cancer, 7.8 y | 2.9 % | 2.9 % | fitted |
| Ohata HR C/B / severe CAG vs B | 2.08 / 8.67 | 2.08 / 3.10 | fitted / **MISS** |
| Ford 2014 RR (ITT cure 78 %) | 0.66 (0.46–0.95) | 0.56 | HIT |
| Li 2019 Shandong OR, 22 y (OME + AMX, model cure 72 %) | 0.48 (0.32–0.71) | 0.58 | HIT |
| Choi 2020 HR, relatives, 9.2 y | 0.45 (0.21–0.94) | 0.65 | HIT |
| Choi 2020 placebo incidence (HRISK 2 assumed a priori) | 2.7 % | 6.0 % | **MISS** |
| Choi 2018 HR, high-atrophy quartile | 0.50 (0.26–0.94) | 0.88 | HIT (CI upper edge) |
| Choi 2018 atrophy improved at 3 y, treated / placebo | 48.4 / 15.0 % | 36.8 / 0 % | HIT / **MISS** |
| Wong 2004 RR without < with precancerous lesions | 0/6 vs 7/5 | 0.17 vs 0.58 | HIT (direction) |
| Rokkas 2007: atrophy regresses, IM does not | — | ATR 0.19 → 0, IM 0.30 → 0.30 | HIT |

**23/35 held-out anchors hit.** The misses fall into four groups:
1. **Duration and Japanese 7-day regimens.** A deterministic kill-to-extinction model needs ~18 ln-units of net kill, so 7-day courses fail too often. The Yuan RR and Murakami arms miss for the same reason.
2. **CLR resistance under PPI triple therapy.** PPI + AMX bid still cures 62 % of CLR-R infections in the model, against 32 % in Chey. The same issue inflates Savoldi's OR in the other direction, because CLR-S cure is near-saturated.
3. **Fast marker kinetics.** The model ties the ratio change to the chronic infiltrate (t½ 90 d), which matches Ohkusa's 12–15-month normalisation but not Osumi's or Park's early changes. The sources disagree with each other.
4. **Atrophy dynamics.** A smooth, monotone atrophy process cannot produce Kuipers' 28 % 11-year incidence, its 7 % regression, or atrophy in uninfected subjects. Severe-CAG risk (Ohata group D) is under-weighted, and the Uemura-scaled hazard over-predicts Korean screening-population incidence.

### 3.6 Shiny
- `cgast_shiny_test.R` runs `shiny::testServer` over 11 configurations: default, CLR-R, bismuth + MTZ-R, vonoprazan dual in a PM, PPI monotherapy, a custom esomeprazole/AMX tid/MTZ/bismuth regimen, no drug, an elderly high-risk patient, an invalid age, the scenario batch, and the prevention batch. It renders **114/114 outputs with 0 errors**.
- The app was launched with `runApp` and driven in headless Chromium. All 8 tabs opened (including running both batch analyses) with **0 output errors**. The one console error is the missing favicon (404).
- The app now uses only shiny and ggplot2 and sources the model file.

### 3.7 References
The list was rebuilt from PubMed records. `scripts/validate_refs.py` reports **71/71 verified**.
- 43 v1 works were kept: 19 verified as-is and 24 corrected to their real PMID.
- 17 v1 entries were dropped: the 9 unverifiable entries, plus off-topic or peripheral ones (e.g. Balmain cancer genomics, Waldum antiulcer drugs, Gasbarrini ITP, Muhsen iron stores, di Mario non-invasive tests).
- 28 entries were added, mostly calibration and test sources: Furuta 1998/2001, Chey, Murakami, Zhang, Kagami, Jenkins, Sakurai, Kirchheiner, Andersson, Furuta 2007, Fraschini, Mattila, Yuan, Fischbach, Savoldi, Kuipers, Ohkusa, Osumi, Park, Uemura, Ohata, Ford, Li, Choi 2018/2020, Wong, Rokkas, Miki, Maastricht VI and others.

Each calibration and test entry quotes the number that was used.

### 3.8 Map
- Fixed the 19 inhibition semantics, which are now red tee edges.
- Removed the duplicate ATPase edge and corrected the TLR4/TLR5 labels.
- Replaced the stale PK labels with v2 values.
- Marked the speculative cardiovascular link as dashed.
- Added the v2 mechanisms:
  - pH gating of CLR.
  - Acid → D-cell feedback.
  - Atrophy → parietal-cell loss and habitat loss.
  - Eradication → atrophy regression (not IM).
  - Lesion-weighted cancer hazards.
- Switched to `splines=spline` + `newrank` so labels sit on their edges, and gave clusters light fills.
- 168 nodes, 10 clusters, 220 edges (23 inhibitory). Re-rendered to SVG and 150-dpi PNG.

## 4. Files · 파일
- `cgast_mrgsolve_model.R` (v2): model, regimens, cure-probability and cohort helpers
- `cgast_calibrate.R` and `cgast_calibration_output.txt` (new)
- `cgast_validate.R`, `cgast_validation_output.txt` and `cgast_validation_anchors.csv` (new)
- `cgast_shiny_app.R` (rewritten), `cgast_shiny_test.R` and `cgast_shiny_test_output.txt` (new)
- `cgast_references.md` (rebuilt)
- `cgast_qsp_model.dot/.svg/.png` (fixed, re-rendered)
- `README.md` (rewritten)

## 5. Independent second build (cross-check) · 독립 2차 빌드

A second run of the validation routine on the same day rebuilt the model from v1 in parallel, without seeing this build. It is kept in [second_build/](second_build/) as a cross-check; this canonical model is unchanged. See [second_build/cgast_validation_report.md](second_build/cgast_validation_report.md).

| | Canonical v2 (this report) | Second build |
|---|---|---|
| Structure | 24 ODEs in days; per-genotype cure tables | 28 ODEs in hours; explicit PK for PPI (CYP2C19), vonoprazan effect compartment, 5 antimicrobials; pH-dependent replication with growth-dependent kill; IL-8/Th1/Treg mucosa; gastrin–pH feedback; PG I/II; age-accelerated atrophy → IM → cancer hazard |
| Fitted | 17 fitted or solved | 11, one source each (Kagami, el-Omar, Furuta 1998, PHALCON-HP, Pylera, Kuipers, Kodama, de Vries) |
| Held-out | 23/35 | 30/49 (all 7 pH-HTR tests; acid output 2.77 vs 2.75; PHALCON vonoprazan arms; PG ratio cut-offs) |
| References | 71/71 | 87/87 |
| Shiny | own app | 7 tabs, 142/142 `testServer`, 0 Chromium errors |

**Agreement.** Both builds found the same v1 failures: no compile, 0 % eradication from log-load regrowth, and a Correa cascade that completes in about a year. Both reproduce the PHALCON-HP vonoprazan arms and the 0 % PPI-monotherapy cure.

**Same structural miss.** Both under-predict 7-day Japanese regimens. In the second build, Murakami's vonoprazan arm in CLR-R infection is 41 vs 82 %, and Furuta 2001 HomEM is 36 vs 73 %. Both builds trace this to deterministic kill-to-extinction. The second build's sensitivity scan found no setting of susceptibility spread, replication floor, PHREP, effective load or background atrophy that fits both Furuta 1998 (RM 28.6 %) and ≥70 % for the 7-day regimens. Both also over-predict PPI + amoxicillin cure of CLR-R infection (PHALCON-HP LPZ triple: 62 % and 52 % vs 32 %).

**Differences.** The second build's cancer-prevention RR is stronger than observed (0.46 vs Ford 0.66; this build: 0.56, HIT). It also under-predicts Uemura's Japanese incidence (0.4 vs 2.9 %) and early atrophy regression (Choi 2018: 9 vs 48 %; this build: 37 %, HIT). It does better on intragastric pH (pH ≥4 and ≥5 HTRs from Kagami 2016, 7/7) and on acid/gastrin coupling.

