# Atrial fibrillation — independent validation B · 독립 검증 B

On 2026-12-12 two scheduled sessions (both Claude Code, `claude-opus-5-5`) validated the same v1 atrial fibrillation model at the same time without knowing of each other. Both found the same v1 failures and both rebuilt the model:
- v1 could not be loaded (compartments in `$CAPTURE`, an `IL6_0` clash).
- Once patched, untreated AF burden went to ~100 % with ERP pinned at the 100 ms floor.
- 14 PMIDs were wrong.

The version that reached `main` first is the **primary model** in [`../`](../README.md) (34 ODEs in hours, 58/70 checks). This folder keeps the **other rebuild** (39 ODEs in days, 54/67 checks) as an independent second opinion. Nothing here is used by the website or by the primary model.

2026-12-12 두 개의 정기 세션이 같은 v1 모델을 동시에 독립적으로 검증·재구축했습니다. 먼저 `main`에 반영된 버전이 상위 폴더의 기본 모델이며, 이 폴더는 다른 쪽 재구축본을 비교용 독립 검증으로 보존합니다.

## How the two rebuilds differ

| | Primary (`../`) | Independent B (this folder) |
|---|---|---|
| ODE states, time unit | 34, hours | 39, days |
| Rhythm mechanism | trigger × substrate with an equilibrium solver (`af_rhythm_eq`) | wavelength = ERP × CV, AF index Q = atrial size / wavelength; electrical remodelling makes paroxysmal and persistent attractors co-exist; separate SR-only remodelling state gives time-to-first-recurrence |
| Drugs | amiodarone, sotalol, dronedarone, metoprolol, diltiazem, digoxin, apixaban, warfarin, aspirin | amiodarone, flecainide, metoprolol, diltiazem, digoxin, apixaban, warfarin (Hamberg 2007 INR), aspirin |
| Warfarin variability | share of patients with INR 2–3 | weekly AR(1) vitamin-K/adherence noise on EC50 → TTR 61 % |
| Trials | SAFE-T (3 arms), EURIDIS/ADONIS, CTAF, CARAF, EARLY-AF, DECAAF, Farshi, ARISTOTLE, AVERROES, ARTESiA | SAFE-T, Flec-SL, Kühlkamp, CTAF, RACE 7, EARLY-AF, STAR AF II, DECAAF, CARAF, CAMERA-MRI, Farshi, ARISTOTLE, AVERROES |
| Checks | 70 (32 fitted, 33 held-out, 5 structural): 58 pass | 67 (23 fitted, 38 held-out, 6 structural): 54 pass |
| References | 72/72 verified | 76/76 verified |

## Same targets, both models

| Target (observed) | Primary | B | Comment |
|---|---|---|---|
| Farshi 24-h VR, digoxin + diltiazem (67.3) / digoxin + β-blocker (65.0) | 66.7 / 63.3 ✓ | 68.0 / 65.0 ✓ | both held-out passes |
| SAFE-T placebo spontaneous conversion (0.8 %) | 2.8 (fit) | 0.5 ✓ (held out) | |
| SAFE-T placebo median days in SR after day 28 (13) | 15.9 ✓ | 64.6 % free at day 13 ✗ | B anchors its trigger rate on Flec-SL instead |
| SAFE-T amiodarone median days after day 28 (809) | 804 ✓ (held out) | 50 % at day 809 (fit) | |
| CTAF amiodarone recurrence at 16 months (35 %) | 52.5 ✗ | 46.5 ✗ | **both too high** |
| CARAF progression at 1 year (8.6 %) | 0 ✗ | 1.5 ✗ | **both back-loaded** (5 years fitted in both) |
| EARLY-AF cryoablation recurrence (42.9 %) | 12.3 ✗ | 30.8 ✗ | **both too low** (ablation too effective) |
| DECAAF stage 1/2/3/4 (15/33/46/51 %) | 0.3/5/60/78 | 34/57/81/93 | **both miss**: primary too steep, B too high overall |
| AVERROES apixaban/aspirin major-bleeding HR (1.13) | 1.80 ✗ | 1.14 ✓ | B better |
| AVERROES apixaban/aspirin stroke HR (0.45) | 0.45 (fit) | 0.37 ✓ (held out) | |
| Warfarin vs no therapy, stroke RR (0.36) | 0.45 ✓ | 0.33 ✓ | |
| Persistent vs paroxysmal untreated stroke (Vanassche 1.83) | 1.53 ✓ | 1.97 ✓ | |
| Stroke at INR 1.5 vs 2.0 (Hylek 3.3) | 1.38 | 1.82 ✗ | both well below Hylek's case-control odds |
| Amiodarone + warfarin interaction | INR 2.79 on fixed warfarin ✗ | dose −32 % (Sanoski ~30 %) ✓ | |
| Amiodarone terminal t½ after long-term therapy | 96 d | 58 d | both within the 25–110-day range |

**Reading.** The misses both rebuilds share are unlikely to be implementation quirks:
- CTAF recurrence on amiodarone too high;
- CARAF 1-year progression too low with 5-year progression right;
- EARLY-AF ablation too effective in absolute terms;
- DECAAF fibrosis gradient not reproduced.

They point to population differences between trials (paroxysmal/persistent mix, monitoring intensity, AF-type misclassification at entry) and to a fibrosis–recurrence relation that neither model captures. They are the first places to look when the model is next revised.

## Files

| File | Description |
|---|---|
| [`af_mrgsolve_model.R`](af_mrgsolve_model.R) | Model B, virtual trials, `af_fit()` and `af_validate()`. `Rscript af_mrgsolve_model.R` takes ~3 min and writes the CSV/TXT files into the working directory. |
| [`af_shiny_app.R`](af_shiny_app.R) | 9-tab Shiny app for model B: 47/48 `testServer` renders (the remaining one is an intended validation message); 9 tabs, 0 Shiny errors in Chromium |
| [`af_validation_report.md`](af_validation_report.md) | Full report for model B: defects, changes, calibration, misses |
| [`af_calibration.csv`](af_calibration.csv) · [`af_validation_output.txt`](af_validation_output.txt) · [`af_scenarios.csv`](af_scenarios.csv) | 67 checks, run log, 13 scenarios |
| [`af_qsp_model.dot`](af_qsp_model.dot) · [`af_qsp_model.svg`](af_qsp_model.svg) | Map drawn by session B (118 nodes, 15 clusters, 36 tee edges) |
| [`af_references.md`](af_references.md) | 76 references, 76/76 PMIDs verified |
