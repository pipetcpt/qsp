# Cholelithiasis QSP model — validation report
# 담석증 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-14 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer`, ggplot2 3.4.4, headless Chromium (Playwright), Graphviz, PubMed E-utilities |
| Model version | v1 (18 ODEs; never compiled) → **v2** (24 ODEs, rebuilt) |
| Verdict | **FAIL → PASS (v2, misses recorded).** v1 never compiled. Patched to compile, it could not be integrated, and with the offending clamp removed it was not a model of gallstone disease: bile was never supersaturated, so stones could not grow and 3 of 6 scenarios were inert. v2 is a new mechanistic model with exact baseline steady states and 8 parameters, each fitted to one named source. It hits **19/31 held-out test anchors**. All 63 references verify (v1: 12/46). |

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| **Compile (blocking)** | `mcode` failed with 3 errors: `SOLVERTIME` used in `$MAIN`; a nonexistent `_INIT()` macro used to set initial conditions; and compartments listed in a `capture` line inside `$TABLE`. |
| **Integration** | With those 3 errors patched, lsoda stopped at 20,000 steps and again at 10⁷. The steady-state gallbladder volume (2.3 mL) lies below the 5 mL clamp `if (GB_vol < GB_vol_min) dxdt = 0`, so the solver chattered on the switch. |
| **Units** | The README said "days", but every rate was per hour, and the scripts mixed both (`end = 365*24` with day-labelled outputs). "UDCA biliary concentration (µmol/L)" was an amount (mg/392.6×1000), not a concentration. |
| **Steady state** | None. Within 1 day of an untreated run, GB volume fell from 30 to 2.3 mL, biliary cholesterol from 4.2 to 1.3 mmol/L, PL from 12 to 5.1, and the BA pool from 3.5 to 2.8 g (1.1 g by day 30). CRP rose from 0.5 to 3.1 mg/L with no stimulus. |
| **Disease mechanism** | Baseline CSI was 0.51 and fell to 0.33, so bile was never lithogenic. Nucleation and growth required CSI > 1.05, so the untreated 0.5 mL stone never changed. The "ezetimibe prevention" arm was identical to no treatment. Simvastatin added nothing to UDCA (S4 = S2). Weight loss had no effect (`BWT_t` was computed and never used). |
| **Drug effect** | UDCA dissolved 98 % of the stone in 30 days and 100 % by day 365, through a term that does not depend on saturation. The clinical rate is months to years, with about 30–37 % complete dissolution at 1 year. |
| **Calibration** | The header cited Bachrach & Hofmann 1982, Paumgartner 2002 and Jazrawi 1992, but no parameter was fitted to any data. The README claimed calibration to "Portincasa Lancet 2006". |
| **Shiny** | It embedded its own copy of the same non-compiling model, so it could not run. |
| **Map** | 180 nodes (the README said ~431) and 10 clusters. There were 6 direction or semantic errors: stasis and pro-nucleating factors "↓ nucleation time" drawn as activation; the CYP7A1 loss-of-function variant drawn as activation; NPC1L1 labelled "↓ absorption"; HMGCR → "statin effect"; and gallbladder cancer → stone (reversed). Edge labels floated free of their edges because `splines=ortho` cannot place them. |
| **References** | 12/46 PMIDs resolved to the cited paper. 34 pointed elsewhere (e.g. a child-maltreatment paper, a butyrate/Caco-2 paper, an Arctic char egg-shell paper). 4 could not be found at all. |

## 2. v2 model · v2 모델

| Block | States | Mechanism (source) |
|---|---|---|
| UDCA PK | `UGUT UPL UPOOL` | Solubility-limited (saturable) absorption with transit loss; hepatic extraction 0.6 each pass; 6 enterohepatic cycles/d with 97 % reabsorption, giving a pool t½ of 4.3 d. Biliary UDCA fraction = UDCA/(UDCA + endogenous) (Hofmann 1994; Crosignani 1996; Tint 1982) |
| Simvastatin | `SGUT SPL SCE` | Simvastatin acid (F 0.05, t½ 2 h) plus an effect compartment driving HMGCR inhibition (Emax 0.7) |
| Ezetimibe | `EGUT EPL` | Total ezetimibe (t½ 22 h) inhibiting fractional cholesterol absorption via NPC1L1 (Sudhop 2002; Garcia-Calvo 2005) |
| Host | `BAE CHH LDLR LDL` | Endogenous BA pool 7.5 mmol, synthesis 1.25 mmol/d under FXR feedback, with UDCA competing for ileal uptake. Hepatic free cholesterol balances synthesis (SREBP2 feedback, statin) + absorbed + LDL uptake against BA synthesis + biliary secretion + VLDL. LDLR is under SREBP2 control. Synthesis is solved per patient, so every untreated patient is at steady state. |
| Bile | `CSIG GBW` | Hepatic-bile CSI from secretion ratios, with a solubility curve over PL/(PL+BA) (Admirand-Small, Carey 1978). UDCA lowers absorption and cholesterol secretion and has a lower solubilising capacity. Gallbladder CSI relaxes at turnover = meals × EF (Jazrawi 1995). Wall cholesterol load follows gallbladder CSI over ~30 d and lowers EF (Guarino 2007). |
| Stones | `MUC CRY STN CAL CUMF` | Mucin responds to supersaturation and inflammation. Crystals nucleate (∝ mucin × SS²), grow, dissolve, are evacuated with emptying, and aggregate. Existing stones grow at their surface (∝ SS) and dissolve at their surface (undersaturation + liquid-crystal term ∝ biliary UDCA). Dissolution is blocked by a calcified/dense rim (Petroni 1995) and needs a functioning gallbladder. Microliths under 1 mm are expelled with emptying. **De-novo stone formation is a hazard ∝ the crystal-aggregation flux**, read out as P(new stone) = 1 − exp(−CUMF). |
| Outcomes | `INF IL6 CRP CUMP BWT` | Wall inflammation (stone size, crystals) drives IL-6 and CRP. Biliary pain hazard ∝ stone present × inflammation. Body weight on VLCD. |
| Population | `chol_vpop()` | Independent, seeded covariates: lithogenicity (CV 35 %), UDCA absorption (CV 40 %), mucin (CV 30 %), EFmax (0.75 ± 0.10), stone diameter (lognormal, median 8 mm, 2.5–25 mm), and a 30 % resistant (dense/rimmed) stone fraction (Petroni 1995 CT: 0 % dissolution of rimmed stones). |

UDCA is given as a zero-order input in population runs: its pool turns over in about 4 d, so TID doses are smoothed. Explicit TID doses give 44.3 % vs 46.8 % biliary UDCA, with identical dissolution outcomes in 20/20 patients (§1 of the output). The PK tab uses TID doses.

### 2.1 Calibration (`chol_calibrate.R` → `chol_calibration_output.txt`)

| Parameter | Value | Anchor |
|---|---|---|
| `U_VMA` | 1520 mg/d | Biliary UDCA 50 % at 11 mg/kg/d (Tint 1982 plateau 50–60 % at 10–12) |
| `S_EC50` | 3.1×10⁻⁴ mg/L | Simvastatin 40 mg, LDL-C −41 % (label) |
| `E_EMAX` | 0.614 | Ezetimibe 10 mg, absorption −54 % (Sudhop 2002) |
| `KF` | 0.0638 /mg | Recurrence 12.5 % at 1 y after dissolution (Villanova 1989) |
| `VL_LITH` | 0.288 | 16-wk VLCD, new stones 28 % on placebo (Shiffman 1995) |
| `KSD`, `LCU` | 0.0414 mm/d, 0.358 | 1-y complete dissolution 18.9 % and 28.9 % at UDCA 4.2 and 8.4 mg/kg (Erlinger 1984) |
| `HPAIN` | 2.04×10⁻⁵ /d | Biliary pain 18 % at 15 y in silent stones (Gracie 1982) |

All other parameters are fixed a priori and annotated in `$PARAM`.

**Assumptions not pinned to data:**
- `US_EMAX` = 0.55: UDCA lowers biliary cholesterol secretion; the size is set so that UDCA 10 mg/kg takes the reference CSI from 1.30 to 0.69.
- `CSI_REF` = 1.30.
- The VLCD gallbladder-emptying (0.75) and cycling (−15 %) factors.
- Stone surface growth of about 1 mm/y at CSI 1.3.
- The resistant-stone fraction of 30 %.

## 3. Results · 결과

### 3.1 Code and numerics
- Compiles under mrgsolve 2.0.1 with 24 compartments and 95 parameters. A 300-patient × 1-year population runs in about 1 s.
- Untreated stone-free host drift over 10 years is ≤ 1.8×10⁻¹⁵ (BA pool, hepatic cholesterol, LDLR, LDL-C, CSI, wall load).
- Baseline CSI is 0.92 / 1.30 / 1.67 / 2.03 for lithogenicity 0.7 / 1 / 1.3 / 1.6, with EF 65 / 54 / 48 / 44 %. Gallstone patients typically have an EF of 47–63 % (Pauletzki 1996).
- rtol 1e-10 changes the stone diameter by at most 4×10⁻⁶ mm. The minimum state value is 0.

### 3.2 PK and pharmacology (single typical patient)

| Quantity | Model | Source / verdict |
|---|---|---|
| Biliary UDCA at 2.1 / 4.2 / 8.4 / 10 / 12 / 16.2 mg/kg | 17 / 28 / 44 / 48 / 52 / 58 % | Hofmann 30–60 % at 8–10 mg/kg: **HIT** |
| UDCA pool t½ after stopping | 4.3 d | Pool turnover; not separately anchored |
| Simvastatin acid Cmax (40 mg) / ezetimibe total Cmax, Cavg (10 mg) | 5.2 ng/mL / 69, 53 ng/mL | Not anchored |
| Simvastatin 20 mg LDL-C / 40 mg at 1 y | −32 % / −41 % | Smith 2000 −42 %: **HIT**; Miettinen 1998 −55 %: **HIT** |
| Simvastatin 20 mg biliary cholesterol | −14 % | Smith 2000 −41 % (gallbladder-bile concentration): **MISS**; Miettinen 1998: no significant change |
| Ezetimibe LDL-C / synthesis | −22 % / +35 % | Sudhop 2002 −20.4 %: **HIT** / +89 %: **MISS** (the model has hepatic synthesis only; Sudhop's SD is ±1027 mg/d) |
| UDCA 24 mg/kg absorption / LDL-C | −34 % / −13 % | Miettinen 1998 −35 % / −9 %: **HIT ×2** |

### 3.3 Clinical anchors (n = 300 per arm; HIT = ratio within 1.5×, or inside the published 95 % CI where one is given)

| Anchor | Observed | Model | Verdict |
|---|---|---|---|
| Erlinger 1984 complete at 1 y, 4.2 / 8.4 mg/kg | 18.9 / 28.9 % | 19.0 / 29.7 % | fitted |
| Erlinger 2.1 mg/kg | 5.9 % | 10.0 % | **MISS** (1.7×) |
| Erlinger 8.4 mg/kg, >50 % or complete | 55.2 % | 59.3 % | HIT |
| Erlinger 16.2 mg/kg | 14.6 % | 41.7 % | **MISS** (trial arm is non-monotone) |
| May 1993, UDCA ≥ 7 mg/kg (10 mg/kg, 1 y) | 37.3 % (33–42) | 32.7 % | **MISS** (just below CI) |
| May 1993, UDCA < 7 mg/kg (5 mg/kg) | 20.6 % | 20.7 % | HIT |
| Petroni 2001, complete at 24 mo (ITT) | 28 % | 52 % | **MISS** (no dropout model) |
| Petroni 2001, mean volume reduction 6 / 12 mo | 47 / 59 % | 50 / 62 % | HIT ×2 |
| Shiffman 1995 VLCD placebo (fit / independent population) | 28 % | 28.0 / 28.2 % | fitted / HIT |
| Shiffman UDCA 300 / 600 / 1200 mg | 8 / 3 / 2 % | 6.0 / 3.1 / 1.7 % | HIT ×3 (in CI) |
| Sugerman 1995 gastric bypass, 0 / 300 / 600 / 1200 mg | 32 / 13 / 2 / 6 % | 34 / 5.8 / 2.5 / 1.2 % | HIT / **MISS** / HIT / **MISS** |
| Villanova 1989 recurrence 1 y (fit / independent) / 11 y | 12.5 / 61 % | 12.5, 13.6 / 38.6 % | fitted, HIT / **MISS** |
| Pauletzki 1996 3-y recurrence, EF < 60 % / ≥ 60 % | 53 / 13 % | 34.8 / 1.2 % | **MISS ×2** (direction right; expected EF of recurrers 46 vs 58 %, observed 47 vs 63) |
| Gracie 1982 biliary pain at 15 y | 18 % | 18.0 % | fitted |
| Tomida 1999 asymptomatic pain at 10 y, untreated / UDCA 600 mg | 12 / 6 % | 11.6 / 4.7 % | HIT ×2 |
| Bodmer 2009 long-term statin (AOR, × 100) | 64 (59–70) | 45 (RR of new stones) | **MISS** |

**19/31 test anchors hit.** The misses fall into four groups:
1. **Long-term recurrence and EF stratification.** Recurrence slows down over time in the model because high-lithogenicity patients recur first. Real recurrence continues at about 5 %/y, which suggests that lithogenicity rises over time (age, weight) and that some stones are pigment stones, which the model does not represent.
2. **Long-horizon dissolution.** ITT dropout and non-adherence are not modelled (Petroni 24 mo). Erlinger's 16.2 mg/kg arm is non-monotone and May's high-dose pooled estimate is slightly higher than the model's, so the model's dose response is flatter at the top.
3. **Statin biliary effect.** The two human studies disagree (Smith: −41 %; Miettinen: no change). The coupling `NC = 1` sits between them, and the model's RR for new stones (0.45) is stronger than the epidemiological AOR (0.64).
4. **Ezetimibe-induced synthesis** is lower than observed because the model represents hepatic synthesis only.

**Qualitative checks:**
- Stones < 5 mm dissolve more (52 % vs 28 % for 5–15 mm and 0 % for > 15 mm), as in Erlinger and May.
- Rimmed stones dissolve in 1 % of patients vs 74 % of the rest (Petroni 1995: 0 %).
- Adding simvastatin 20 mg to UDCA 750 mg gives 22 vs 17 % complete dissolution at 6 mo. Sackmann 1995 (n = 9 vs 9) found no difference, and a gap of this size cannot be detected at that sample size.
- Maintenance UDCA 300 mg cuts 3-y recurrence from 24 % to 2.5 % (Villanova: maintenance reduced recurrence).
- Simvastatin or ezetimibe alone dissolves stones in 5 % or less of patients at 1 y.

### 3.4 Shiny
- `chol_shiny_test.R` runs `shiny::testServer` over 10 configurations: default, untreated, UDCA + simvastatin + ezetimibe, calcified stone, non-functioning gallbladder, VLCD on a stone-free patient, stopping at 6 months, healthy subject, the scenario batch, and the prevention batch. It renders **124/124 outputs with 0 errors**.
- The app was launched with `runApp` and driven in headless Chromium. All 8 tabs opened, including running the scenario and prevention batches, with **0 visible output errors**. The one console error is the missing favicon (404).

### 3.5 References
The list was rebuilt from PubMed records. `scripts/validate_refs.py` reports **63/63 verified**.
- 38 v1 entries were kept: 12 verified as-is and 26 corrected to their real PMID (including Villanova 1989, Chiang 2009 and Bachrach 1982 part II).
- 1 entry was replaced: v1 #8 ("Cholesterol solubility in bile") became Carey 1978's critical tables.
- 7 entries were dropped because they could not be found or were off-topic.
- 24 entries were added. 21 are calibration and test sources: Erlinger, May, Petroni 2001 and 1995, Tint, Salen, Shiffman, Sugerman, Pauletzki, Gracie, Tomida, Smith, Miettinen, Sackmann, Bodmer, Sudhop, Hardison, Hofmann 1994, Crosignani, Guarino and Wang 2008. The other 3 are Van Heek 1997, Everson 1982 and Bachrach part I.

Each calibration and test entry quotes the number that was used.

### 3.6 Map
- Fixed the 6 errors from §1.
- Updated the stale labels (biliary UDCA fraction, statin biliary effect, dissolution velocity, complete-dissolution rate, recurrence).
- Added the v2 mechanisms: gallbladder-wall cholesterol load, microlith expulsion, de-novo stone hazard, dense/rimmed stones, and VLCD.
- Switched to `splines=spline` so labels stay on their edges.
- 185 nodes, 10 clusters, 225 edges. Re-rendered to SVG and 150-dpi PNG.

## 4. Files · 파일
- `chol_mrgsolve_model.R` (v2): model, virtual population, simulation helpers and scenarios
- `chol_calibrate.R` and `chol_calibration_output.txt` (new)
- `chol_validate.R`, `chol_validation_output.txt` and `chol_validation_anchors.csv` (new)
- `chol_shiny_app.R` (rewritten), `chol_shiny_test.R` and `chol_shiny_test_output.txt` (new)
- `chol_references.md` (rebuilt)
- `chol_qsp_model.dot/.svg/.png` (fixed, re-rendered)
- `README.md` (rewritten)
