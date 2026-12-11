# Alopecia Areata QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz, PubMed E-utilities |
| Model version | v1 (2026-07; 20 states, one shared PK compartment for all drugs) → **v2** (20 ODE states, hours; rebuilt) |
| Verdict | **FAIL → PASS (v2).** v1 did not build. Patched to run, the untreated patient diverged to NaN within 60 h and every baricitinib dose cleared all hair loss within one week. v2 passes 22/25 calibration and held-out checks; 3 misses are recorded. Shiny: 36/36 renders under 3 input sets, all 7 tabs viewed in Chromium. References: 54/54 PMIDs verified (v1: 6/55). |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | Sourced v1 as shipped, then patched it until it ran. | v1 failed at `mread`: all 20 compartments were declared in both `$CMT` and `$INIT`. Once that was removed, the C++ build failed because `$TABLE` used `stat1_inhib`/`stat5_inhib`, which were local to `$ODE`, and the `capture` line was malformed. |
| ODEs | Ran the patched v1 untreated, and on each drug, for 36–52 weeks. | No steady state: untreated CD8, NK, IFN-γ and inflammation grew without bound and the solver returned NaN after ~60 h. Placebo, ritlecitinib and tofacitinib arms were NaN from week 1. |
| Scenarios | Ran the 5 v1 scenarios and its dose-response. | Baricitinib 1, 2, 4 and 6 mg all took SALT from 50 to 0.6 within 7 days and to 0 by week 12 (SALT50 responder = 1 at every dose). Hair cannot regrow in a week. |
| Calibration | v2: 25 checks in `aa_validate()`, written to `aa_calibration.csv`. | 22/25 pass (12 fitted, 12 held out, 1 structural). |
| Shiny | All 12 outputs forced under 3 input sets in `testServer` (incl. SALT 100 with ritlecitinib loading and 24 weeks off drug, and placebo with SALT 50). Then launched the app and opened every tab in Chromium. | v1 embedded a separate deSolve model and needed `shinydashboard`, `plotly` and `deSolve`. v2: 36/36 renders, 0 output errors, 7 tabs. |
| Map | Checked edge direction, inhibition semantics and v1 PK values against the v2 model. | `splines=ortho` hid every edge label; drug edges were clipped to cluster borders; two wrong edges (baricitinib JAK2 → pSTAT5, TYK2 → IFN-γ signature); a stray `<->` created an empty node; "SALT20 = ≥20 % improvement" (it is an absolute score ≤20); PK labels carried the wrong v1 values. All fixed; the IFN-γ→IL-15 loop, resident-memory CD8 and a legend were added. Re-rendered (168 nodes, 12 clusters). |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | 49/55 failed: PMIDs pointing to unrelated papers (osteosarcoma, influenza, statins in COVID-19 …) and invented titles (e.g. "Bayesian population PK/PD model linking JAK inhibition to clinical endpoints in alopecia areata"). Rebuilt: 54/54 verified, author and journal fields taken from PubMed. |

## 2. Defects found in v1
1. Did not build (`$CMT` + `$INIT` duplication; `$TABLE` referenced `$ODE` locals).
2. **No steady state.** The CD8–IFN-γ–NK loop had gain > 1 and no saturation; the untreated patient reached NaN within 60 h.
3. **Impossible hair kinetics.** A term `0.1·(100 − HAIRDEN)·(ANAGEN − 0.3)` let hair density rise 10 %/h, so any drug that raised anagen above 0.3 cleared the scalp in days. All doses were equivalent.
4. **One central compartment for all drugs**, selected by a `DRUG_ARM` switch. Cp was computed as mg/L × 1000 with v1 volumes (baricitinib CL 6.2 L/h, Vc 19.3 L; ritlecitinib CL 66 L/h; tofacitinib Vc 29 L) that do not match the cited sources. The ritlecitinib covalent binding rate used Cp in ng/mL × 0.08/h, which saturated instantly.
5. A dupilumab compartment had no dosing input and no effect.
6. **Endpoint mislabelled.** The header claimed "SALT50 = 35.9 / 22.8 / 6.2 %" for BRAVE-AA; those are SALT ≤20 rates, and the code never produced them (a deterministic patient gives 0 % or 100 %).
7. 49/55 references wrong; the README cited 22 compartments and 6 scenarios that did not exist.

## 3. What v2 changed
| Item | v2 | Source |
|---|---|---|
| Structure | 20 ODE states in hours. Every immune state is `k·(target − X)` with target 1 untreated; follicle states start at the analytic steady state of the patient's baseline SALT (KD solved by bisection in `$MAIN`). 3-year untreated drift: 0. | — |
| Baricitinib | 2-cmt; CL/F 17 L/h, Vc/F 60 L, Q/F 4 L/h, Vp/F 40 L, ka 2/h → Tmax 1.1 h, Cmax,ss 47 ng/mL (4 mg), terminal t½ ~7 h. | Shi 2014 |
| Ritlecitinib | CL/F 68.3 L/h, V/F 115 L (CL 43.7 L/h, Vss 73.8 L, F 0.64) → t½ 1.2 h. Covalent JAK3 inactivation (KINACT fitted), JAK3 resynthesis t½ 24 h (assumed). | Bauman 2024; Xu 2019 |
| Tofacitinib | CL/F 26.7 L/h, V/F 125 L → t½ 3.2 h. Molar IC50 vs baricitinib: ×2 on the IFN-γ arm (weaker JAK2), ×0.5 on the IL-15 arm (JAK3) — assumed. | Ma 2018; McInnes 2019 |
| JAK-STAT loop | IFN-γ → pSTAT1 (JAK1/2) → IL-15, CXCL10, MHC-I; IL-15 → pSTAT5 (JAK1 × JAK3) → effector activation and resident-memory survival; effectors → IFN-γ. Loop gain 0.75 (exponents 0.25), which reproduces the steep ritlecitinib dose-response. Resident memory t½ 60 d sets the pace of relapse. | Xing 2014; Ito 2004; Dai 2016; de Jong 2018 |
| Follicles | Attack = effectors × MHC-I. Arrested follicles re-enter anagen at KR0/(1 + (attack/A50)^1.5), then pass two 3-week regrowth stages before counting as covered; any non-arrested follicle can be attacked again. | Paus & Cotsarelis 1999 |
| Population | `aa_pop`: SALT 50–100 (45 % ≥95), IIV on CL (ω 0.3), JAK-pathway dependence (ω 1.0, fitted), A50 (ω 0.5); 6 % spontaneous remitters (fitted to placebo). | BRAVE-AA, Tosti 2006 |
| Driver | `aa_run`, `aa_pop`, `aa_trial_sim`, `aa_trial`, `aa_withdrawal`, `aa_pk`, `aa_steady_check`, `aa_validate`, `main_aa` → `aa_calibration.csv`, `aa_validation_output.txt` | — |

## 4. Key v2 results (virtual trials, n = 400)
- BRAVE-AA1 week 36 SALT ≤20: placebo 4.0 %, 2 mg 21.0 %, 4 mg 38.0 % (fitted; observed 6.2 / 22.8 / 38.8). A second population (BRAVE-AA2) gives 6.8 / 24.3 / 41.3 % (observed 3.3 / 19.4 / 35.9).
- ALLEGRO week 24 SALT ≤20: 50 mg 23.8 % (fitted; 23). Held out: 30 mg 13.8 % (14), 200→50 mg 29.0 % (31), 200→30 mg 18.5 % (22), placebo 2.0 % (2). The 10 mg arm gives 5.0 % (not reported in the abstract, so not checked).
- 4 mg SALT ≤20 keeps rising after week 36, as reported to week 52.
- BRAVE-AA1 withdrawal of 4 mg week-52 responders: 0 % lost benefit at 4 weeks, 7.9 % at 8 weeks, 86 % by week 152 (observed 0, 10–11, 80 %). Retreatment recaptured SALT ≤20 in 99 % (observed 87.5 %).
- Typical patient (SALT 85), week 36: baricitinib 4 mg lowers effectors to 0.45, CXCL10 to 0.38 and MHC-I to 0.38 of the untreated level; resident memory falls only to 0.78.

## 5. Remaining misses and limits
- **Miss (held out): tofacitinib 5 mg bid, ≥50 % SALT improvement at 3 months = 48 % vs 32 %** (Kennedy Crispin 2016, n = 66, open-label, incl. long-standing AT/AU). The tofacitinib potency ratios are assumptions; in the model tofacitinib 5 mg bid is stronger than baricitinib 4 mg. The open-label cohort was probably also more refractory than the BRAVE population used here.
- **Miss (held out): relapse after a 3-month tofacitinib course takes 15 weeks vs 8.5.** In the model hair loss on relapse is slow (follicles are re-attacked at the baseline damage rate). The relapse definition in the source is not given in the abstract.
- **Miss (shape target): phase 2a SALT30 = 67 % vs 50 % (90 % CI 38–62).** The model has too many partial responders relative to SALT ≤20 responders. The mean SALT change vs placebo (36.2 vs 31.1 points) is within its CI.
- Responders on continuous treatment never lose response (100 % vs 90.7 % maintained at week 104), and recapture is optimistic (99 % vs 87.5 %). Escape mechanisms are not modelled.
- Ritlecitinib TEC-kinase inhibition of cytolysis is not modelled separately; it is absorbed into the fitted KINACT. JAK3 resynthesis t½ (24 h) is an assumption.
- Serum CXCL10 and the immune states are relative, not absolute concentrations. Eyebrow/eyelash scores, deuruxolitinib, dupilumab and corticosteroids appear in the map only.
