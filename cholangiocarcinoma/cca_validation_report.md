# Cholangiocarcinoma QSP model — validation report
# 담관암 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-14 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run, `$EVENT` + evtools), shiny 1.8 `testServer`, headless Chromium (Playwright), Graphviz, PubMed E-utilities, CPython 3 (v1 twin) |
| Model version | v1 (54 ODEs; R file never compiled) → **v1.1** (54 ODEs, R is the model of record) |
| Verdict | **FAIL → PARTIAL (v1.1).** v1's R model had never compiled, so every README number came from the Python twin. Its drivers also silently failed to set the delayed-drainage and resection initial conditions, and they never started second-line therapy. v1.1 runs, reproduces the twin (median OS within 0.2 mo), and fixes six defects. Two of them change the headline results: a 22-fold ivosidenib over-exposure, and ORR counted after progression. The latter had inflated FGFR-inhibitor ORR from ~16/43 % to 40/80 %. With no parameter refitted, the model reproduces 5/5 fitted anchors and hits **15/22 test anchors** within 1.5×. All 87 references verify. |

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| **Compile (blocking)** | `mread` failed. Comma-separated `double a = …, b = …;` declarations are rewritten by mrgsolve into undeclared globals (`vTP`, `g_cr`, `gem_rate`, `Cgp`, `lam_modR`, …), and `ph` was declared twice. The README said "every number came from the Python file". |
| **Drivers ignored** | `init(m, PATN = 0)` (delayed drainage) and `init(m, TS = 0.01)` (resection) were overwritten by `$MAIN`. S4 started drained and the "resected" arms started with the full 100 cm³ tumour. `run_bilcap()` did not resect at all. |
| **Events** | Stent exchange was scheduled every 240/90 d instead of on occlusion. `T_PROG` was never set, so second-line therapy (`K_2L`) never started in R. Chemotherapy was a 30-min rectangular pulse inside `$ODE`, which LSODA can step over. |
| **Ivosidenib PK** | `CL_IVO = 6.5` "L/d" is the label value in **L/h**. Css was 77 mg/L against 3.4–4.8 mg/L, a 22-fold over-exposure. |
| **Futibatinib PK** | Simulated with pemigatinib PK (CL/F 254 L/d, V/F 235 L). The label gives CL/F 20 L/h and V/F 66 L. |
| **Metastatic growth** | `TMET` grew purely exponentially (0.02/d) with no ceiling. It reached 5×10¹⁴ cm³ by day 2300 and crashed LSODA in the resection arm. The twin hid this by stopping when S < 5×10⁻⁴. Before death, the unbounded growth also cut the 24-month gem/cis tail (4.0 % instead of 7.7 %). |
| **ORR definition** | Best SLD was taken over the whole 3-year horizon, including after RECIST progression. In the twin, FGFR-inhibitor ORR of 40 % (pemigatinib) and 80 % (futibatinib) were mostly post-progression shrinkage. Measured only before progression, they are 16 % and 43 %. |
| **Virtual population** | The twin re-used one Halton dimension for unrelated covariates: CIRC0 with FHILAR, CRCL0 with KOBS, and baseline tumour volume with the hazard slope `HT_T`. This made larger tumours also carry steeper hazards. |
| **Shiny** | Not runnable: it sourced the non-compiling model and called the removed driver API. It also used bare Korean identifiers (parse error outside a UTF-8 locale) and 3-digit hex colours, which ggplot2 3.5 rejects. |
| **Text** | FOENIX-CCA2 median OS was quoted as 20.0 mo (published 21.7). The R header cited TOPAZ-1 as PMID 36406756 (a tubulinopathy review) and Goyal 2019 as 31575540 (an FGFR4/HCC paper). The README said 230 map nodes; the map has 224. |
| **References** | 86/87 resolved automatically. One entry (#83) only failed to parse because of a line wrap. |
| **Steady state** | There is no untreated steady state by design (the tumour grows). The host subsystem (ANC, platelets, CrCl, bilirubin) has zero drift. CAF, IL-6 and the suppressor pool start away from their tumour-burden quasi-steady state (IL-6 0 vs 0.60), which gives an early lean-mass/albumin transient. This is recorded, not changed. |

## 2. Changes in v1.1 · 수정 사항

| # | Change | Why |
|---|--------|-----|
| 1 | Every declaration separated; `ph` renamed | Compile |
| 2 | New parameters `PATN0`, `STENT_DAY`, `REVISE`, `RESECT`, `TMET_NEW`, `RELAPSE_VOL`, read by `$MAIN` | Initial conditions the drivers could not set |
| 3 | `$EVENT` (evtools): gated gemcitabine/cisplatin/durvalumab infusions pushed at the scheduled days; RDI from delivered vs scheduled boluses; stent placed at `STENT_DAY` and exchanged when patency < 0.25 (PS < 3); RECIST progression/relapse latched, opening second line `SL_LAG` d later | Same logic as the twin, inside the model |
| 4 | `CL_IVO` 6.5 → 146 L/d, `V_IVO` 180 → 234 L, `IC50_IVO` 0.9 → 0.15 mg/L (total plasma; 2-HG −83 %) | Unit error |
| 5 | Futibatinib: `KA_FGI` 24 /d, `CL_FGI` 480 L/d, `V_FGI` 66 L | Own label PK |
| 6 | Simeoni linear-phase ceiling (`LAM1`) on metastatic growth | Unbounded growth, solver failure |
| 7 | Best response assessed only before progression | RECIST 1.1 definition |
| 8 | Halton population ported to R; `layout = "v1"` reproduces the twin, default `"v1.1"` gives each covariate its own dimension; S8P (ClarIDHy placebo) added | Cross-check and independence |
| 9 | `cca_validate.R` → `cca_validation_output.txt` (~2 min) | Reproducible numbers |
| 10 | Shiny app ported to the v1.1 API, quoted identifiers, 6-digit colours, falsifier table updated; new `cca_shiny_test.R` | §3.4 |
| 11 | R header PMIDs fixed (38319896, 31109923); ref 83 re-wrapped; FOENIX-CCA2 endpoints added to ref 15 | §3.5 |
| 12 | Map: 8 labels updated (ivosidenib/futibatinib/pemigatinib PK, gemcitabine t½, metastatic ceiling, stent exchange, ORR before progression, progression → second line); SVG and 150-dpi PNG re-rendered | Consistent with v1.1 |
| 13 | README rewritten with v1.1 R numbers; Python twin marked historical v1; its v1 output kept as `cca_reference_output_v1.txt` | Documentation |

No calibrated parameter (`K_GEM`, `K_CIS`, `KSP0`, `ALPHA_P`, `KFGF_K`, `KIMM`, `HT_T`, `HB_CH`) was changed.

## 3. Results · 결과

### 3.1 Code and numerics
- Compiles under mrgsolve 2.0.1: 54 compartments, 169 parameters. A single patient runs in 0.07 s; all 16 arms × 120 patients run in ~2 min.
- Host drift is exactly 0 (ANC, PLT, CrCl, bilirubin). Delivered cisplatin (eliminated + in body) is 681.6 mg against 688 × RDI 0.991. The minimum state is −3×10⁻⁹. S(365) is identical at rtol 1e-10.

### 3.2 PK (`cca_validation_output.txt` §2)

| Quantity | Model | Source |
|---|---|---|
| Gemcitabine 1000 mg/m² Cmax | 20.8 mg/L | label range 3.2–45.5 µg/mL |
| Gemcitabine plasma t½ | 5.8 min | label terminal 42–94 min (**not modelled**, recorded) |
| Ivosidenib 500 mg Css | 3.42 mg/L | label Cmax,ss 4.8, Cavg ~3.6 |
| Pemigatinib 13.5 mg Cavg | 0.053 mg/L | label 0.053 (Cmax flattened: zero-order daily input) |
| Futibatinib 20 mg Cavg / covalent occupancy | 0.042 mg/L / 0.95 | label 0.033 |

### 3.3 Twin cross-check (§3)
Same population and v1 PK, n = 60: R median OS is within 0.0–0.2 mo of the twin in every advanced arm, and 1.0–1.2 mo in the resection arms. Two differences are intended: the ORR definition (FGFR arms) and the 24-month tail, which the metastatic-growth ceiling raises.

### 3.4 Clinical anchors (n = 120/arm; HIT = ratio within 1.5×)

| Anchor | Observed | Model | Verdict |
|---|---|---|---|
| ABC-02 mOS / mPFS / ORR | 11.7 / 8.0 / 26.1 % | 11.3 / 7.6 / 34.2 % | fitted, reproduced |
| TOPAZ-1 durvalumab mOS / 24-mo OS | 12.8 / 24.9 % | 13.0 / 22.0 % | fitted (`KIMM`, `PI_IMMUNE`), reproduced |
| TOPAZ-1 placebo mOS / 24-mo / mPFS | 11.5 / 10.4 % / 5.7 | 11.3 / 7.6 % / 7.6 | HIT ×3 |
| TOPAZ-1 durvalumab mPFS | 7.2 | 7.8 | HIT |
| TOPAZ-1 ORR placebo / durvalumab | 18.7 / 26.7 % | 34.2 / 46.7 % | **MISS ×2** (1.8×) |
| FIGHT-202 ORR / mPFS / mOS | 35.5 % / 6.9 / 21.1 | 15.8 % / 6.3 / 11.1 | **MISS** / HIT / **MISS** |
| FOENIX-CCA2 ORR / mPFS / mOS | 42 % / 9.0 / 21.7 | 43.3 % / 6.6 / 12.2 | HIT / HIT / **MISS** |
| ClarIDHy ORR / mPFS / mOS (ivosidenib) | 2.4 % / 2.7 / 10.3 | 0 % / 4.5 / 8.2 | HIT / **MISS** (1.67×) / HIT |
| ClarIDHy placebo mPFS / mOS (RPSFT) | 1.4 / 5.1 | 1.9 / 6.3 | HIT ×2 |
| BILCAP ITT mOS cape / obs | 51.1 / 36.4 | 32.4 / 27.9 | **MISS** / HIT |
| BILCAP RFS cape / obs | 24.4 / 17.5 | 19.6 / 14.8 | HIT ×2 |
| ABC-06 active symptom control mOS | 5.3 | 5.9 | HIT |

**15/22 test anchors hit.** The misses fall into three groups, and v1 had already named the second and third:
1. **Cytotoxic ORR is too high** (persister entry too slow relative to kill), most visibly against TOPAZ-1, where the control ORR is lower than ABC-02's.
2. **FGFR-inhibitor OS is about half the observed value.** FIGHT-202 and FOENIX-CCA2 enrolled previously treated, fit patients, who then received post-progression therapy; the model represents neither. Once ORR is measured correctly, pemigatinib ORR is also too low. The pemigatinib-vs-futibatinib gap (16 vs 43 %) comes largely from the 1-week holiday (continuous pemigatinib: 34 %).
3. **Post-relapse course is too fast** in the adjuvant setting (OS misses while RFS hits).

Falsifiers (§6) behave as v1 claimed:
- F1 removes the drainage-delay penalty (10.3 → 13.1 mo; RDI 68 → 100 %).
- F2 is the reported negative result (mPFS 6.3 → 6.3).
- F3 opens the tail (22 → 77 %).
- F4 overshoots ORR (34 → 86 %).

### 3.5 Shiny
- `cca_shiny_test.R` runs `shiny::testServer` over 10 configurations: default, immune-engaged durvalumab, delayed drainage with F1, no stent, plastic stent with F4, pemigatinib with F2, futibatinib, ivosidenib, adjuvant capecitabine, and the scenario batch. It renders **192/192 outputs with 0 errors**, in both the UTF-8 and C locales.
- The app was launched with `runApp` and driven in headless Chromium. All 13 tabs opened with **0 visible output errors**; the one console error is the missing favicon (404).

### 3.6 References
`scripts/validate_refs.py`: **87/87 verified**. Trial values were checked against PubMed abstracts: ABC-02, TOPAZ-1, FIGHT-202, FOENIX-CCA2 (OS corrected to 21.7), ClarIDHy (2020 and 2021 final OS) and BILCAP (ITT 51.1 / 36.4, RFS 24.4 / 17.5).

### 3.7 Map
224 nodes, 22 clusters, 322 edges. Inhibition is drawn as tee arrows. Labels were brought in line with v1.1 and the map re-rendered (SVG and 150-dpi PNG).

## 4. Files · 파일
- `cca_mrgsolve_model.R` (v1.1)
- `cca_validate.R` and `cca_validation_output.txt` (new)
- `cca_shiny_app.R`, `cca_shiny_test.R` and `cca_shiny_test_output.txt` (new)
- `cca_references.md`
- `cca_qsp_model.dot/.svg/.png`
- `README.md`
- `cca_reference_impl.py` (header note only) and `cca_reference_output_v1.txt` (new, v1 twin output for the record)
