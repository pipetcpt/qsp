# Cancer Anorexia-Cachexia Syndrome QSP model — validation report
# 암 식욕부진-악액질 증후군 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run); shiny `testServer` and headless Chromium (Playwright); Graphviz 2.43; PubMed E-utilities |
| Model version | v1 (78 ODEs, compiled and ran) → **v1.1**: 79 ODEs (DXTOL added), 309 parameters, targeted corrections plus a virtual-trial layer. Not a rebuild. |
| Verdict | **PARTIAL → PASS (v1.1), with recorded misses.** **23/32 checks** pass: structural 7/7, PK 6/7, fitted 3/4, held-out 7/14. References: **132/132** verified (v1: 125/125 titles matched, but 9 were the wrong paper for their stated use). Shiny: **126/126** outputs render under 6 input sets; all 11 tabs open in Chromium with 0 output errors and 0 page errors. Map: 4 labels corrected, 1 energy edge and a v1.1 legend row added, re-rendered (247 nodes, 20 clusters). |

To reproduce (from `cancer-cachexia/`):

1. **Fit:** `Rscript cacs_fit.R > cacs_fit_output.txt` (about 30 s). It writes `cacs_fit.csv`, which `cacs_trials.R` reads. The fitted values are also written into the model's `$PARAM`.
2. **Validation:** `Rscript cacs_validation.R > cacs_validation_output.txt` (about 1 min). It writes `cacs_calibration.csv`.
3. **Shiny:** `Rscript cacs_shiny_test.R`, then `LANG=C.UTF-8 R -e 'shiny::runApp("cacs_shiny_app.R")'`. Without a UTF-8 locale R escapes the Korean choice labels (`<U+C9C4>`).

---

## 1. v1 as found · v1 상태

v1 was the first model in this library to compile, run its 20 scenarios and print its own diagnostics without a patch. Its tumour-free state was an exact fixed point (0.000000 % drift over 365 days). The problems were in the units, the PK and the trial comparisons.

| Area | Finding |
|------|---------|
| Units | The concentration macros for all eight oral drugs were `amount/V*1e6`. mg/L × 1e6 is ng/L, not ng/mL. **Every oral drug ran at 1000× its real concentration**: enobosarm 3 mg gave 14,064 "ng/mL" against an EC50 of 35. Every oral PD effect therefore sat at its Emax, whatever the dose. |
| PK | Six oral volumes gave half-lives in days, not hours: anamorelin 7.0 d (published 6–7 h), megestrol 15.6 d (~34 h), olanzapine 17.9 d (21–54 h), enobosarm 20 d, celecoxib 11.5 d (~11 h) and espindolol 4.3 d. Because of the 1e6 error these had no visible effect, which is why they were never noticed. |
| Dexamethasone | Appetite tachyphylaxis was `exp(-(SOLVERTIME - 3)/16)`. It depended on the simulation clock, not on dosing. A course started on day 60 had 2 % of its appetite effect on its own first week. |
| Ponsegromab | 100 mg and 400 mg q4w gave identical results to every decimal. The serum Kd (~0.3 pM) neutralises GDF-15 completely at any dose. The phase 2 trial, however, was dose-dependent: +1.22 / +1.92 / +2.81 kg (Groarke 2024). |
| Energy | Futile lipolysis (ATGL/ZAG, ~140–155 kcal/d) removed fat but its energy was not charged to expenditure. Over 168 days, 21,300 kcal of the 80,200 kcal lost from tissue (27 %) had no energy source. |
| Survival | The tumour-free "healthy control" carried the advanced-cancer baseline hazard: 12 % mortality at 6 months. |
| Trials | Every trial patient started tumour-free and weight-stable at t = 0. ROMANA's entry criterion (≥ 5 % weight loss) and the ponsegromab criterion (GDF-15 ≥ 1.5 ng/mL) were never met at randomisation. The README table ("direction and order correct in all eight trials") came from the 1000× concentrations. The ROMANA weight gain was 3.17 vs ~1.8 kg, the handgrip was +1.12 kg vs no difference, and espindolol gave +0.53 vs +3.0 kg. |
| Claims | The "POWER 1/2: LBM met, stair-climb missed" anchor cited Dobs 2013, which is the phase 2 trial. Crawford 2016 is the POWER design paper. Neither paper reports the POWER results. |
| References | All 125 PMIDs matched their cited titles. But 9 were the wrong paper for their use. Examples: an ML stratification paper (2026) cited as Nature Reviews Disease Primers; a Sjögren ILD paper for GDF-15 biology; a heart-failure paper for the cachexia definition; an FGF21 mouse paper for GR→REDD1; a creatine paper for the Cori cycle; and a hepatic iron case for tocilizumab. The list also linked the Hsu 2017 erratum, the NEJM correspondence reply instead of the ponsegromab trial, and a commentary reprint of Nemeth 2004. Martin 2015, which the code cites for the %WL × BMI grid, was not in the list. |
| Shiny | `mrgsolve::req` masked `shiny::req`, so the scenario-comparison tab could never render. Colours given as 3-digit hex made the dissociation and hysteresis plots fail under ggplot2 3.5. |
| Map | The header said both anamorelin and enobosarm "met LBM and missed function" in phase 3. The enobosarm t½ (20 h) disagreed with the code (20 d), and the ponsegromab t½ (~3 weeks) was unsourced. |

## 2. v1.1 changes · v1.1 수정

1. **Units.** The concentration macros now use `×1e3`. Six volumes were corrected to published half-lives: anamorelin 324 L, megestrol 490 L, olanzapine 1,120 L and celecoxib 436 L. Enobosarm 144 L and espindolol 140 L are tagged ASSUMED. The resulting steady states are plausible: megestrol 800 mg/d averages 965 ng/mL, olanzapine 2.5 mg 2.4 ng/mL and dexamethasone 4 mg 14 ng/mL.
2. **Dexamethasone tolerance** is a state, `DXTOL`. It relaxes (τ 16 d) towards the current fractional receptor occupancy, and it scales the appetite effect.
3. **Ponsegromab.** On the GFRAL side, the ligand is the production-implied GDF-15 level (`GDFNA`) times `KDAPP/(KDAPP + C)`, where `KDAPP` is an apparent in-vivo Kd that is fitted. Serum binding still uses the sub-pM Kd. As a result, reported free serum GDF-15 stays below the assay LLOQ, and total GDF-15 accumulates 5-fold.
   - Development note: the first version applied `KDAPP` to total serum GDF-15. Because the antibody-bound pool accumulates, 100 mg then did worse than placebo, so the formulation was changed before fitting.
4. **Energy.** Futile-lipolysis heat is included in TEE and in measured REE (`MREE`, `RQREE`). The fat trajectory is unchanged, and energy now closes to < 0.001 %.
5. **Hazard.** A tumour-free host uses a background hazard (`HAZH`, ~1 %/y).
6. **Trial layer** (`cacs_trials.R`).
   - Each archetype is run untreated until it first meets the trial's entry criterion, and is randomised on that day.
   - All arms then receive background anticancer therapy, defined as stable disease (kill rate = Gompertz growth rate at the randomisation tumour size).
   - Ponsegromab phase 2 is weighted by its published case mix.
7. **Fit** (`cacs_fit.R`; four parameters, each tied to one published number):

| Tag | Parameter | Target | Value (v1) |
|-----|-----------|--------|-----------|
| C1 | EMXANAG, anamorelin GHSR Emax | ROMANA 1/2 BW vs placebo +1.79 kg (2.06 / 1.52) | 0.203 (0.90) |
| C2 | SLNW, GH-driven lean water | ROMANA 1/2 LBM vs placebo +1.55 kg (1.46 / 1.63) | 3.89 kg (2.8) |
| C3 | KDAPP, apparent in-vivo Kd | ponsegromab 100 mg BW vs placebo +1.22 kg | 81.2 nM (new) |
| C4 | EMXESPU, espindolol anti-proteasome Emax | ACT-ONE BW vs placebo +3.0 kg at 16 wk | 1.00, **bound hit** (0.40) |

**Disclosure.**
- A fifth fit was tried and dropped: a background tumour kill rate fitted to the ROMANA placebo weight (−0.21 kg). It needed about 0.1 /d, i.e. a complete response in every patient. Stable disease is used instead, and the placebo arms are reported as misses.
- One structural check was redefined after its first run. It originally compared the dexamethasone-induced AgRP rise at day 60 vs day 0, which mixes in the different disease state on those days. It now compares the tolerance state directly.

## 3. Results · 결과 (`cacs_calibration.csv`)

### Structural (7/7)
- The tumour-free host is a steady state: 0 % drift over 365 days.
- 6-month survival without cancer is 99.5 % (v1: 88 %).
- Energy closure error is 0.000 % (v1: 27 % unaccounted).
- Dexamethasone tolerance is identical for courses started on day 60 and on day 0 (ratio 1.000; v1 ≈ 0.02).
- Ponsegromab dose-response is monotone: 1.22 / 1.83 / 2.41 kg.
- Later curative therapy leaves a larger permanent muscle deficit: 0.35 / 2.46 / 5.83 kg for starts at days 0 / 120 / 240.
- The pancreatic archetype wastes faster than NSCLC (21.4 vs 14.4 % at 24 wk).

### PK (6/7)
| Check | Observed | Model | |
|---|---|---|---|
| Anamorelin t½ (Leese 2015) | 6–7 h | 7.0 h | pass |
| Megestrol t½ | 20–50 h | 34.1 h | pass |
| Olanzapine t½ | 21–54 h | 31.0 h | pass |
| Dexamethasone t½ | 3–5 h | 4.4 h | pass |
| Celecoxib t½ | 8–15 h | 11.0 h | pass |
| Ponsegromab 200 mg q3w: free GDF-15, day 1 to week 15 (Crawford 2024) | < 0.0424 ng/mL | max 0.0001 | pass |
| Tocilizumab: IL-6 ≥ 2× and CRP < 5 mg/L (Nishimoto 2008) | both | IL-6 ×2.2, CRP 6.6 | miss (CRP near-normal, not < 5) |

### Fitted targets (3/4)
| Check | Observed | Model | |
|---|---|---|---|
| ROMANA BW vs placebo | +1.79 | +1.78 | pass |
| ROMANA LBM vs placebo | +1.55 | +1.54 | pass |
| Ponsegromab 100 mg | +1.22 | +1.22 | pass |
| ACT-ONE espindolol 16 wk | +3.0 | +1.67 | **miss** (Emax at its bound of 1) |

### Held-out (7/14)
| Check | Observed | Model | |
|---|---|---|---|
| Ponsegromab 200 mg vs placebo | +1.92 (0.92–2.97) | +1.83 | pass |
| Ponsegromab 400 mg vs placebo | +2.81 (1.55–4.08) | +2.41 | pass |
| Ponsegromab 400 mg appetite (FAACT) | improved | +4.3 | pass |
| Enobosarm 3 mg LBM vs placebo, day 113 (Dobs 2013) | ~+1.0 | +0.95 | pass |
| ACT-ONE: LBM up, fat neutral, grip better | yes | +0.87 / +0.80 / +1.32 | pass |
| Megestrol: weight up, lean not up (Ruiz Garcia 2013) | yes | +2.55 / −0.33 | pass |
| Dexamethasone LBM below placebo at 12 wk | < 0 | −0.79 | pass |
| ROMANA handgrip vs placebo | +0.48 / −0.54 | +0.71 | miss (slightly too large) |
| ROMANA placebo BW change | +0.14 / −0.57 | −3.91 | **miss** |
| ROMANA placebo LBM change | −0.47 / −0.98 | −1.79 | **miss** |
| ROMANA placebo handgrip change | −1.58 / −0.95 | −3.19 | **miss** |
| Ponsegromab phase 1b absolute BW, 12 wk | +4.63 (SE 1.98) | −2.04 | **miss** |
| Olanzapine 2.5 mg BW vs placebo | ≥ +3 kg (derived) | +1.08 | **miss** |
| Dexamethasone intake gain wanes by week 8 | < 1/3 of week 1 | +115 → +56 kcal/d | miss |

## 4. Limitations · 한계

1. **No adaptive compensation at constant tumour burden.** This is the main finding. With the tumour held at its randomisation size, the model's patients keep losing about 4 kg per 12 weeks, whereas the ROMANA placebo arms were close to weight-stable. Intake does not rise with the energy deficit (the leptin→AgRP rescue is blocked by central inflammation by design), and REE falls only with muscle, not with fat. As a result, every placebo-arm level, and the absolute phase 1b weight gain, is too low. Placebo-corrected differences, the trials' primary comparisons, are less affected. The first structural change to try is a weight-loss-driven fall in REE and a rise in hunger that inflammation only partly blocks.
2. **Espindolol** acts in the model only by blocking the sympathetic REE component and the proteasome. Its central 5-HT1a and partial β2-agonist actions are not modelled, so ACT-ONE's +3 kg cannot be reached.
3. **Olanzapine** gives +1.1 kg vs placebo. Sandhya 2023 implies a much larger shift, but it reports proportions, not a mean, so this check carries an assumed SD.
4. **Anamorelin handgrip** is +0.71 kg vs placebo. The trials found no difference (+0.48 / −0.54). Appetite-driven muscle synthesis carries no "unloaded hypertrophy" penalty in the model.
5. **Deterministic archetypes, not a virtual population.** The trial comparisons use one patient per histology; there is no inter-individual variability.
6. **Assumed PK.** Enobosarm and espindolol half-lives, ponsegromab disposition (t½ ~18 d) and anamorelin bioavailability are not sourced from human PK papers.
7. **Untouched v1 content.** Exercise, nutrition, bimagrumab, tocilizumab-on-weight and the hysteresis scenario keep v1 parameters and are not calibrated to any trial. The v1 demonstration block in `cacs_mrgsolve_model.R` still uses healthy-start archetypes.
8. **Decision use.** This is a teaching and research model. It is not a tool for treating an individual patient.

## 5. Files changed · 변경 파일

- Modified:
  - `cacs_mrgsolve_model.R`: units, PK, DXTOL, ponsegromab, energy, hazard, fitted `$PARAM`, header.
  - `cacs_shiny_app.R`: `shiny::req`, colours, validation tab.
  - `cacs_references.md`: 9 replaced, 3 updated, 7 added.
  - `cacs_qsp_model.dot/.svg/.png`: revised and re-rendered.
  - `README.md`: v1.1 banner; §3 and §4 replaced with v1.1 values; files and usage updated.
- New:
  - `cacs_trials.R`
  - `cacs_fit.R`, `cacs_fit.csv`, `cacs_fit_output.txt`
  - `cacs_validation.R`, `cacs_validation_output.txt`, `cacs_calibration.csv`
  - `cacs_shiny_test.R`
  - this report
