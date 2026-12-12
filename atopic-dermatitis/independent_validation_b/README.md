# Atopic dermatitis — independent validation B · 독립 검증 B

On 2026-12-12 two scheduled sessions (both Claude Code, `claude-opus-5-5`) validated the same v1 atopic dermatitis model at the same time without knowing of each other. Both found the same v1 failures (not loadable; untreated EASI 29 → 4,991; dupilumab without effect; 37/52 PMIDs wrong) and both rebuilt it. The version that reached `main` first is the **primary model** in [`../`](../README.md) (30 ODEs in days, 50/65 checks). This folder keeps the **other rebuild** (24 ODEs in hours, 76/107 checks) as an independent second opinion. Nothing here is used by the website or by the primary model.

2026-12-12 두 개의 정기 세션이 같은 v1 모델을 동시에 독립적으로 검증·재구축했습니다. 먼저 `main`에 반영된 버전이 상위 폴더의 기본 모델이며, 이 폴더는 다른 쪽 재구축본을 비교용 독립 검증으로 보존합니다.

## How the two rebuilds differ

| | Primary (`../`) | Independent B (this folder) |
|---|---|---|
| ODE states, time unit | 30, days | 24, hours (JAK inhibitors simulated hour by hour) |
| Disease loops | barrier, *S. aureus*, alarmins, ILC2/Th2, Th22/Th17, itch-scratch | Th2/Th22 pools, autocrine IL-4Rα maintenance of Th2, IL-31 and scratch-driven lesion, barrier, itch |
| Trials simulated | pooled phase 3 pairs + SOLO-CONTINUE withdrawal | 20 trials / 52 arms, each trial separately (incl. Thaçi and lebrikizumab dose-ranging, Kabashima 2020, Ruzicka 2017, JADE COMPARE, ECZTRA 3) |
| Checks | 65 (13 fitted, 48 held-out, 4 structural): 50 pass | 107 (15 fitted, 89 held-out, 3 structural): 76 pass |
| References | 61/61 verified | 54/54 verified |

## Same targets, both models

| Target (observed) | Primary | B | Comment |
|---|---|---|---|
| SOLO dupilumab Q2W EASI-75 (51/44) | 50.8 pooled (fit) | 50.3 / 46.8 | both fit SOLO |
| Dupilumab weekly no better than Q2W | yes | yes | both held-out passes |
| Lebrikizumab ADvocate EASI-75 (59/52) | 40 ✗ | 42.5 / 39.5 ✗ | **both miss** |
| ARCADIA nemolizumab + TCS EASI-75 (44/42) | 34.8 ✗ | 27.8 / 28.5 ✗ | **both miss** |
| CHRONOS placebo + TCS IGA 0/1 (12) | 19.8 ✗ | 19.5 ✗ | **both miss** |
| Ruzicka nemolizumab 0.5 / 2.0 mg/kg itch % (−60/−63) | −49 / −51 ✗ | −47 / −53 ✗ | **both miss** |
| Heads Up upadacitinib − dupilumab EASI-75 wk 16 (+9.9) | +30.5 ✗ | +22.8 (82 vs 59) ✗ | **both too large** |
| Heads Up dupilumab EASI-75 wk 2 (17.4) | 13 ✓ | 7.5 ✗ | primary better |
| Heads Up dupilumab itch wk 1 (−8.8 %) | −19.3 ✗ | −9.7 ✓ | B better |
| Measure Up upadacitinib 30 mg IGA (62/52) | 72 ✗ | 58.5 ✓ / 59.5 ✗ | B closer |
| CHRONOS dupilumab + TCS IGA (39) | 53 ✗ | 44.5 ✓ | B closer |
| JADE MONO abrocitinib 100 mg EASI-75 (40/44.5) | 48.5 ✓ (pooled) | 51 / 56.5 ✗ | primary better |
| Dupilumab TARC wk 16 | −77 % | −92 % | both fall; primary nearer SOLO ~−80 % |

**Reading.** The misses that both independent rebuilds share — anti-IL-13 phase 3 responses as high as dupilumab's, ARCADIA's EASI-75 gain from an itch-targeted drug, IGA under TCS, high-dose nemolizumab itch, and the size of the Heads Up gap — are unlikely to be implementation quirks. They point to cross-trial differences (populations, rescue handling, placebo rates) or to biology neither model represents (e.g. an IL-13-only block being as effective as IL-4Rα blockade; IL-31 acting on inflammation beyond itch). They are the first places to look when the model is next revised.

## Files

| File | Description |
|---|---|
| [`ad_mrgsolve_model.R`](ad_mrgsolve_model.R) | model B + virtual trials + validation (`Rscript ad_mrgsolve_model.R`, ~1.5 min; writes the CSV/TXT files here) |
| [`ad_shiny_app.R`](ad_shiny_app.R) | 9-tab Shiny app for model B (50/50 `testServer` renders; 9 tabs, 0 errors in Chromium) |
| [`ad_validation_report.md`](ad_validation_report.md) | full report for model B (defects, changes, calibration procedure, 31 misses by cause) |
| [`ad_calibration.csv`](ad_calibration.csv) · [`ad_validation_output.txt`](ad_validation_output.txt) · [`ad_scenarios.csv`](ad_scenarios.csv) | 107 checks, run log, 11 scenarios |
| [`ad_qsp_model.dot`](ad_qsp_model.dot) · [`ad_qsp_model.svg`](ad_qsp_model.svg) | map as corrected by session B (164 nodes, 14 clusters) |
| [`ad_references.md`](ad_references.md) | 54 references, 54/54 PMIDs verified |
