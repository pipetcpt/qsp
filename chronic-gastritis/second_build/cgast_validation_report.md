# Chronic gastritis (H. pylori) QSP model — independent second build (cross-check)
# 만성 위염 QSP 모델 — 독립 2차 빌드 검증 보고서

> A parallel run of the validation routine rebuilt this model from v1 without seeing the canonical v2 in `../` (pushed first, commit 22210f8). This build is kept as a cross-check; the canonical model is unchanged. Section 1 (v1 findings) was produced independently and agrees with the canonical report.

| Item | Detail |
|------|--------|
| Validation date | 2026-12-14 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer`, ggplot2, headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 ("22 ODEs"; never compiled) → **v2** (28 ODEs, rebuilt, time in hours) |
| Verdict | **FAIL → PASS (v2, misses recorded).** v1 did not compile. Patched to run, every eradication regimen failed, atrophy and IM saturated within 1 year, and the untreated baseline was not a steady state. v2 is a new mechanistic model with an exact per-patient baseline steady state and 11 fitted parameters, each fitted to one named source. It hits **30/49 held-out test anchors**. All 87 references verify (v1: 11/60). |

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| **Compile (blocking)** | `mcode` failed: every compartment was declared in both `$CMT` and `$INIT`; `F_AMX`, `F_CLR` and `F_MTZ` are reserved bioavailability symbols; and compartments were listed in `$CAPTURE`. The script also crashed in scenario 1 (an empty `ev()` passed to `ev`) and in `do.call(c, named list)`. Its sensitivity analysis iterated over `names()` of an unnamed vector, so it never ran. |
| **Units** | Dosing used hours (`ii = 12`, `end = 365*24`), but every disease rate was labelled "/day". Doses were divided by arbitrary factors ("rough scaling to mg/L"): amoxicillin peaked at 90 mg/L (label ~13) and clarithromycin at 28 mg/L (label ~2–3). |
| **Steady state** | None. Untreated, IL-8 went 50 → 603 pg/mL, gastrin 60 → 297 pg/mL and acid 8 → 31 mmol/h within 2 days. Acid exceeded `Acid_max` (15). The H. pylori level stayed at 6 only because `0.08·(1−6/8) − 0.02 = 0`. |
| **Correa cascade** | Atrophy reached its maximum (3/3) and IM 2.98/3 within **1 year** untreated. The "post-eradication 5-year regression" scenario started with H. pylori = 1, which regrew to 6, so atrophy and IM *progressed* to their maximum. |
| **Eradication** | Kill terms drove the log10 load to −22, but nothing stopped regrowth, so all regimens were back at 6 log by day 90: **0 % eradication for every regimen**. "Bismuth" was implemented as `kill_CLR = 0.22`. The "MTZ quadruple" contained no bismuth. Vonoprazan was modelled as a PPI. Amoxicillin had no pH dependence. |
| **Calibration** | The header cited Maastricht VI, Graham 2020, Kyoto and Souza 2012 (PMIDs wrong), but no parameter was fitted to any data. |
| **Shiny** | It embedded its own copy of the model with the same compile errors, and it required `shinydashboard` and `plotly`, which are not installed. |
| **Map** | 175 nodes and 10 clusters (the README said ~439). All ~20 inhibitory edges were drawn as activations (somatostatin ⊣ G cell, Treg ⊣ Th1, IL-10 ⊣ NF-κB, IL-1β ⊣ parietal cell, PPI/P-CAB ⊣ H⁺/K⁺-ATPase, eradication ⊣ H. pylori, resistance ⊣ drug effect, and others). Other errors: a duplicate "H⁺/K⁺-ATPase → HCl: inhibited → pH↑" edge; acid drawn as *stabilising* antibiotics; TLR5 labelled as TRIF-dependent; MALT lymphoma feeding adenocarcinoma risk; stale PK labels. `splines=ortho` detached edge labels, and cluster fills were dark, making labels unreadable. |
| **References** | 11/60 PMIDs resolved to the cited paper. 49 pointed elsewhere (e.g. butyrate enemas, phloem flow, Arctic surveys). 6 entries could not be found and are probably fabricated (Lamarque 2000, Hsu 2011 as cited, Higuchi 2022, Souza 2012, Eftimie 2016, Hu 2018). |

## 2. v2 model · v2 모델

| Block | States | Mechanism (source) |
|---|---|---|
| PPI | `PGUT PCEN PUMP` | Omeprazole-equivalent PK (ka 1.5/h, CL 15 L/h). CYP2C19 multipliers by agent (omeprazole IM ×0.40 and PM ×0.15; lansoprazole and esomeprazole less genotype-dependent; Furuta 1998/2001, Padol 2006). Irreversible inactivation of the active pump pool, with 36 h pump turnover (Shin 2002; Gedda 1995). |
| Vonoprazan | `VGUT VCEN VEFF` | CL/F 89 L/h and V/F 990 L (t½ 7.7 h; Jenkins 2015). Reversible block through a canalicular effect compartment. |
| Antibiotics | `AGUT ACEN CGUT CCEN MGUT MCEN TGUT TCEN BIS` | One-compartment PK from label-type values. Amoxicillin 1 g gives Cmax 14.9, AUC 50 and t½ 1.2 h (AlGaai 2006: 13.0, 46, 1.5). Bismuth acts as luminal mass. |
| Acid / pH | (algebraic) | Acid = AOmax × (1−ATR) × pump × (1−VPZ block) × gastrin drive × (1−IL-1β inhibition). pH is a smooth function of relative acid, steeper when acid is suppressed (buffering). The pH ≥4 and ≥5 HTRs assume a within-day SD of 1.2 pH units. |
| Bacteria | `HPL` | Log10 load per stomach, logistic to 10⁸. The replicating fraction depends on pH (Sachs 2011; Marcus 2015). Amoxicillin, clarithromycin and tetracycline kill only replicating organisms; metronidazole and bismuth kill independently of growth. Clarithromycin resistance abolishes CLR kill; metronidazole resistance multiplies its EC50 by 8. Extinction (< 1 organism) is absorbing and defines eradication. |
| Mucosa | `IL8 ACT IL1B TREG TH1 MNC` | Load × cagA drive → IL-8 → neutrophil activity (t½ 5 d). IL-1β, with IL1B-511T high producers at ×2. Treg ⊣ Th1 → mononuclear infiltrate (t½ 90 d, resolving over about a year). |
| Physiology | `GAS PGI PGII` | Gastrin rises with antral activity and with luminal pH (feedback). PG II follows activity and the mononuclear infiltrate; PG I follows chief-cell mass × the mononuclear infiltrate; both have a gastrin trophic term. |
| Correa | `ATR IM` | Atrophy grows with damage Q = Th1 × IL-1β × individual susceptibility, accelerating with age (5 %/y). Once damage stops, atrophy regenerates down to the metaplastic floor. IM forms within atrophic mucosa, partly independent of ongoing damage ("point of no return"), and regresses very slowly. |
| Cancer | `CUMGC` | Hazard ∝ e^{0.05(age−60)} × (ATR + 1.96·IM) × (1 + active inflammation). P(GC) = 1 − e^{−CUMGC}. |
| Population | `cgast_vpop()`, `cgast_nhpop()` | Trial vpop: CYP2C19 by region, clarithromycin/metronidazole resistance, cagA, load N(8, 0.5), susceptibility lognormal SD 0.45. Natural-history vpop: infected at age 5, cagA, IL1B genotype (30 % high producers), atrophy susceptibility lognormal SD 0.5. |

**Steady state.** In `$MAIN`, every patient starts at the exact steady state of the fast states for their covariates; gastrin and pH are solved by fixed-point iteration. Over 5 years, with the Correa block frozen, the maximum relative drift across 6 phenotypes is ≤ 2×10⁻¹⁶. Tightening rtol from 1e-8 to 1e-11 changes HPL by at most 4.6×10⁻⁷ log10.

### 2.1 Calibration (`cgast_calibrate.R` → `cgast_calibration_output.txt`)

| Parameter | Value | Anchor |
|---|---|---|
| `KINACT`, `IC50V` | 43.3 /h per mg/L; 0.062 ng/mL | Kagami 2016 day-7 pH ≥4 HTR: esomeprazole 20 mg bid 91 %, vonoprazan 20 mg qd 95 % |
| `GI` | 1.457 | el-Omar 1993: gastrin 129 (Hp+) vs 60 (Hp−) ng/L |
| `PHREP`, `KMA` (= `KMT`) | pH 5.27; 0.227 /h | Furuta 1998 omeprazole + amoxicillin dual: 28.6 % (RM; model 29.5) and 60 % (IM; best achievable 58.5) |
| `KMC` | 0.110 /h | PHALCON-HP lansoprazole triple, non-resistant strains: 78.8 % (mITT) |
| `KMM` | 0.136 /h | Malfertheiner 2011 Pylera + omeprazole 10 d: 93 % per protocol |
| `KATR` | 9.0×10⁻⁷ /h | Kuipers 1995: 28 % of infected adults developed atrophy/IM over 11.5 y |
| `KREG` | 1.09×10⁻⁵ /h | Kodama 2012: antral atrophy score 1.60 → 1.02 at 8.6 y after eradication |
| `HGC`, `RIM` | 1.49×10⁻⁷ /h; 1.96 | de Vries 2008: gastric cancer 0.10 %/y (atrophic gastritis) and 0.25 %/y (IM) |

`KATR` and `KREG` are coupled and were solved by fixed-point iteration; it converged in 3 rounds.

**Fixed a priori (assumptions, annotated in `$PARAM`):**
- NH = 3 (pH steepness). It is not identifiable together with `KINACT`/`IC50V`: a free fit drove IC50V to 0.003 ng/mL.
- Pump t½ 36 h.
- Vonoprazan ke0.
- All EC50s.
- Tetracycline kill = amoxicillin kill.
- Bismuth kill.
- The replication floor and slope.
- Inflammation gains and half-lives.
- PG gains.
- KIM, Q0IM, KIMR and GATR.
- RINF.
- The vpop spreads.
- ITT loss of 5 % (PHALCON) and 3 % (Murakami).

## 3. Results · 결과 (`cgast_validate.R` → `cgast_validation_output.txt`, `cgast_validation_anchors.csv`)

HIT = model/observed within 1.5×, or inside the published 95 % CI where one is given.

| Area | Anchor | Observed | Model | Verdict |
|---|---|---|---|---|
| PK | Amoxicillin 1 g Cmax / AUC / t½ | 13.0 / 46 / 1.5 | 14.9 / 50 / 1.17 | HIT ×3 |
| PK | Amoxicillin Tmax; vonoprazan Tmax ≤ 2 h | 2.0 h; ≤ 2 | 1.15; 2.5 | **MISS ×2** |
| PK | Vonoprazan t½ "up to 9 h" | ≤ 9 | 7.7 | HIT |
| pH | Esomeprazole qd pH ≥4 HTR; vonoprazan bid pH ≥4 HTR | 68; 100 % | 65; 98.6 % | HIT ×2 |
| pH | pH ≥5 HTR: VPZ bid / VPZ qd / ESO bid / ESO qd | 99 / 91 / 84 / 54 | 92 / 80 / 78 / 50 | HIT ×4 |
| pH | Vonoprazan 40 mg qd (Jenkins) | 100 % | 98.5 % | HIT |
| pH | Esomeprazole genotype-dependent, vonoprazan not | — | EM/IM/PM 52/65/91 %; VPZ 95/95 % | HIT |
| Acid | Acid output Hp+/Hp− | 2.75 | 2.77 | HIT |
| Acid | Gastrin back to Hp− level 1 month after eradication | 1.0 | 1.00 | HIT |
| Acid | Gastrin rises with vonoprazan dose | — | 162/178/187 | HIT |
| Eradication | Furuta 1998 PM (CI 66–100) | 100 % | 85 % | HIT |
| Eradication | Furuta 2001 1-wk triple HomEM / HetEM / PM | 72.7 / 92.1 / 97.8 | 36 / 68 / 79 | **MISS ×3** |
| Eradication | PHALCON-HP non-resistant: VPZ triple / VPZ dual | 84.7 / 78.5 | 87.6 / 76.2 | HIT ×2 |
| Eradication | PHALCON-HP CLR-resistant: LPZ triple / VPZ triple / VPZ dual | 31.9 / 65.8 / 69.6 | 52.5 / 65.3 / 75.5 | **MISS** / HIT / HIT |
| Eradication | Murakami 2016 CLR-resistant 7 d: LPZ / VPZ | 40.0 / 82.0 | 29.6 / 41.5 | HIT / **MISS** |
| Eradication | Malfertheiner 2011 OAC 7 d ITT | 55 % | 40 % | HIT |
| Eradication | Fischbach: MTZ-R effect on bismuth quadruple | −14 pts | −4 pts | **MISS** |
| Eradication | Fischbach: CLR-R hurts more than MTZ-R | — | −28 vs −19 pts | HIT |
| Eradication | Lansoprazole monotherapy (Kawano) | 0 % | 0 % | HIT |
| Natural history | Kuipers: new atrophy in uninfected; spontaneous regression in infected | 4 %; 7 % | 0; 0 | **MISS ×2** (no infection-independent atrophy, no stochastic regression) |
| Cancer | Uemura 2001: gastric cancer in infected / uninfected over 7.8 y | 2.9 / 0 % | 0.42 / 0 % | **MISS** / HIT |
| Cancer | Ford 2014 RR (CI 0.46–0.95) | 0.66 | 0.46 | **MISS** (just below the CI) |
| Cancer | Rokkas 2017 RR in successfully eradicated (0.48–0.66) | 0.56 | 0.33 | **MISS** |
| Cancer | Rokkas / Wong: benefit larger without IM | — | RR 0.45 vs 0.48 | HIT (weak) |
| Regression | Kodama IM change at 8.6 y | −0.17 (NS) | 0.00 | **MISS** |
| Regression | Liang/Wang atrophy decrease; IM decrease (~3 y) | 0.35; 0.18 | 0.21; 0.00 | **MISS ×2** |
| Regression | Choi 2018 atrophy grade improved, treated / placebo | 48.4 / 15.0 % | 8.8 / 0 % | **MISS ×2** |
| Biomarkers | Furuta 1997: PG I/II ratio after success (> +25 %) / failure (< +10 %) | — | +85 % / +0.2 % | HIT ×2 |
| Biomarkers | Gisbert: gastrin and PG II fall by 1 month, PG I progressive over 6 months | — | 100 % / 94 % by 1 mo; PG I 67 % by 1 mo | **MISS** (PG I falls faster than observed) |
| Biomarkers | Gisbert: histology improves by 1 month | — | activity −>80 % | HIT |

**30/49 test anchors hit; 11 fitted anchors are not counted.** The misses fall into four groups:

1. **7-day regimens in Japan are under-predicted by 25–40 points** (Furuta 2001; Murakami vonoprazan arm). The model's success depends on log-kill integrated over the treatment course, so 7 days is heavily penalised. Clinically, 7- and 14-day regimens differ by only ~10 points. A sensitivity scan found no setting that fits both Furuta 1998 (RM 28.6 %) and ≥70 % for the 7-day Japanese regimens. The scan covered susceptibility SD 0.3–1.0, replication floor 0.01–0.1, PHREP 4.5–7, effective load 10⁵–10⁸, and a background-atrophy vpop. Wide susceptibility spreads erase the CYP2C19 contrast. A host-clearance/persister structure is the likely missing mechanism. The PHALCON lansoprazole arm in CLR-resistant strains (52 vs 32 %) is the same over-prediction of amoxicillin-only killing at moderate pH.
2. **Reversibility after eradication is too slow early and absent for IM.** `KREG` is fitted to 8.6-year data. Atrophy regresses exponentially toward an IM floor, so 3-year improvement is under-predicted (0.21 vs 0.35 points; 9 vs 48 % of patients improving a grade). IM in the model never regresses, while meta-analyses report a small decrease. The placebo-arm "improvement" (15 %) reflects measurement/sampling variability, which a deterministic model cannot reproduce.
3. **Cancer prevention effect is too strong and East-Asian risk too low.** RR 0.46 (ITT) and 0.33 (eradicated) vs 0.66 and 0.56. The inflammation term (`RINF` = 1) disappears completely after eradication, and the lesion hazard was fitted to a Dutch cohort, so Uemura's Japanese cohort is under-predicted 7-fold. The East-Asian vpop differs only in cagA and CYP2C19, not in strain virulence, diet or baseline incidence.
4. **Background atrophy and stochastic regression** are absent, and the PG I fall is faster than observed.

The 7-arm scenario table (West, per protocol, CLR-R 18 %, MTZ-R 35 %):

| Regimen | Eradication |
|---|---|
| Untreated | 0 % |
| PPI monotherapy | 0 % |
| Standard triple, 14 d | 79 % |
| Bismuth quadruple, 10 d | 96 % |
| Concomitant, 14 d | 98.5 % |
| Vonoprazan triple, 14 d | 89.5 % |
| Vonoprazan dual, 14 d | 82 % |

This ordering is consistent with Maastricht VI.

### 3.1 Shiny
- `cgast_shiny_app.R` was rewritten to `source()` the model file (a single source of truth) and uses only shiny and ggplot2. It has 7 tabs: patient profile, PK, PD, clinical endpoints, scenario comparison (virtual trials), biomarkers and validation.
- `cgast_shiny_test.R` runs `testServer` over 10 configurations. It renders **142/142 outputs with 0 errors**.
- The app was also launched with `runApp` and driven in headless Chromium. All 7 tabs rendered, including the virtual-trial button, with **0 visible output errors**. The only console error is the missing favicon (404).

### 3.2 References
The list was rebuilt from PubMed records. `scripts/validate_refs.py` reports **87/87 verified**.
- 45 v1 entries were kept or corrected to their real PMID.
- 6 likely fabricated or unfindable entries and 9 off-topic entries were dropped.
- 33 calibration, test and mechanism sources were added. Among them: Kagami, Jenkins, Furuta ×3, PHALCON-HP, Murakami, Fischbach, Kuipers, Uemura, de Vries, Ford, Rokkas, Kodama, Wang, Liang, Choi 2018, Wong, el-Omar 1993, Gisbert 1999, Kawano, Shin, Gedda, Sachs, Marcus, AlGaai and Megraud 2021.

Every calibration and test entry quotes the number that was used.

### 3.3 Map
- All inhibitory edges are now red tee arrows (23).
- The duplicate and wrong-sign pump edge was removed.
- "Acid → antibiotic" is now drawn as inhibition of replication and stability.
- The TLR5 label was corrected.
- The MALT lymphoma → adenocarcinoma edge was removed.
- PK and PD labels were updated to v2 values.
- Added: the acid → somatostatin negative feedback, and a "v2 ODE states" cluster linking the map to the model.
- Switched to `splines=true` and `newrank` with light cluster fills.
- 175 nodes, 11 clusters, 224 edges. Re-rendered to SVG and 150-dpi PNG.

## 4. Files · 파일
- `cgast_mrgsolve_model.R` (v2): model, regimen builder, virtual populations, scenarios
- `cgast_calibrate.R` and `cgast_calibration_output.txt` (new)
- `cgast_validate.R`, `cgast_validation_output.txt` and `cgast_validation_anchors.csv` (new)
- `cgast_shiny_app.R` (rewritten), `cgast_shiny_test.R` and `cgast_shiny_test_output.txt` (new)
- `cgast_references.md` (rebuilt)
- `cgast_qsp_model.dot/.svg/.png` (fixed, re-rendered)
- `README.md`

All files live in `chronic-gastritis/second_build/`; run the scripts from that directory.
