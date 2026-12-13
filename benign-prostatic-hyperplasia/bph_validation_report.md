# Benign Prostatic Hyperplasia QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz, PubMed E-utilities |
| Cross-check | A second session validated this model independently the same day. It reproduced the run exactly, found the same v1 defects, and added 6 held-out checks (androgen withdrawal, tadalafil + finasteride). See §8. |
| Model version | v1.0 (24 compartments, never compiled) → **v2.0** (29 ODE states, time in days; rebuilt) |
| Verdict | **FAIL → PASS (v2), 90/98 checks; 94/104 after the parallel-session cross-check (§8) added 6 held-out checks (4 pass).** v1 did not compile: it set initial values with `_init_X` (not mrgsolve syntax), redeclared 12 variables with `capture`, and its combination scenario called an undefined `ev_c()`; its plotting code referenced `PV0` outside the model. Patched to run, it had no steady state. Untreated, plasma DHT rose 5× and prostatic DHT 28× within a day, the prostate grew exponentially from 40 to 913 mL in 2 years and PSA from 2.5 to 364 ng/mL. Finasteride left plasma DHT unchanged, tadalafil drove IPSS to 0 and then back to 33, and every arm ended at the IPSS ceiling of 35 and the Qmax floor of 4 mL/s. The Shiny app ran its own deSolve copy of the model and needed `plotly`. References: 12/46 PMIDs correct, 7 untraceable. v2 passes 90/98 checks (7 structural, 11 PK, 23 fitted, 43/51 held-out, 6/6 falsifiers); the 8 misses are all held-out and listed in §5. Shiny: 70/75 renders under 5 input sets (the other 5 are intended "select a drug" messages); all 8 tabs opened in Chromium with no output errors. References: 58/58 verified. Map redrawn: 103 nodes, 13 clusters, 142 edges. |

---

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `source("bph_mrgsolve_model.R")` | Build failed on 24 `_init_X` assignments; after renaming to `X_0`, failed on 12 `capture` redeclarations; after that, `ev_c()` was undefined; after that, the plotting section stopped on `PV0`. |
| ODEs | Patched v1, 2 years, each arm | No fixed point: production terms were not balanced against elimination (e.g. testosterone production was set to a "steady-state" formula that did not match its own loss terms; prostatic DHT was fed by both local synthesis ×20 and uptake ×15). The prostate equation `dPV = k·PV·signal − …` grows exponentially whenever AR activity is above zero. IPSS, Qmax and PVR were first-order relaxations to clamped targets, so every arm hit the clamps. |
| PK | Patched v1 | Doses entered as µg into compartments read as ng/mL; dutasteride t½ ~1 day; tamsulosin F applied twice in the comments' accounting; finasteride Css 14 ng/mL with 0 % plasma DHT suppression (inhibition was computed but plasma DHT rose because conversion ran ahead of elimination). |
| Calibration claims | Code comments | "CombAT 3/6/12/24-month" targets in v1 did not match the paper (e.g. tamsulosin −4.3 placed at 24 months, Qmax values invented), and "NEPTUNE (Chapple 2014)" was cited as a tadalafil trial; NEPTUNE tested solifenacin + tamsulosin. |
| Calibration (v2) | 98 checks in `bph_validation.R` → `bph_calibration.csv` | **90/98 pass.** |
| Shiny | 15 outputs × 5 input sets in `testServer` (reference tamsulosin + dutasteride 55 mL; small gland no drug; 90 mL finasteride + doxazosin 6 y; tadalafil + tamsulosin 12 wk; all five drugs, no placebo); app launched and all 8 tabs opened in Chromium | v2 sources the model file and uses base shiny + ggplot2. 70/75 render; the 5 others are the intended messages when no drug / no dutasteride is selected. One bug found and fixed: `mrgsolve::req` masks `shiny::req`. Chromium: 0 output errors; one console 404 (favicon). |
| Map | Redrawn for the v2 equations | 103 nodes, 13 clusters, 142 edges. All 29 ODE states have double borders (checked against `init(bph_mod)` with a script). Red tee = inhibition/inactivation/relaxation; dashed grey = context not in the equations. |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`) | v1: 12/46 correct; 7 entries (a "QSP model for tadalafil in BPH", a tamsulosin population-PK paper, a GnRH testosterone model, an investigation of dutasteride's mechanism, among others) matched no PubMed record. Rebuilt: **58/58 correct**, each annotated with where it is used. |

---

## 2. Defects found in v1

1. Did not compile (three separate build errors) and the script crashed after simulation.
2. No untreated steady state: exponential prostate growth (×23 in 2 years), PSA ×146, prostatic DHT ×28.
3. Finasteride did not lower plasma DHT; no enzyme turnover, so on/off kinetics of the irreversible 5ARIs could not be represented.
4. Unit errors in PK (µg doses read as ng/mL concentrations) and a dutasteride half-life of about a day instead of ~5 weeks.
5. Symptom, flow and residual-volume equations were relaxations to clamped targets with no link to outlet physics; no placebo response, so absolute trial changes could not be compared.
6. No AUR or surgery outcome, although AUR/surgery reduction is the main reason 5ARIs are used.
7. Calibration targets were partly invented or misattributed; 34/46 PMIDs wrong.

---

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Time and structure | Days. PK (12) → 5α-reductase (2) → androgens (4) → AR (1) → tissue (3), PSA (1) → outlet and bladder (2) → placebo (2) → events (2). | — |
| Untreated baseline | Balanced exponential growth at 1.6 %/y: hormone, enzyme, AR and tissue-ratio states are constant to 2e-16 over 10 years (S2, S3). | Rhodes 1999 |
| 5α-reductase | Active fractions E1, E2 with zero-order resynthesis (t½ 2.5 d) and drug-driven irreversible inactivation. Type 2 makes 80 % of serum DHT; dutasteride is 3× finasteride on type 2 and inactivates type 1 saturably. Prostatic DHT is 94 % type 2, 6 % from serum. | Gisleskog 1998; Clark 2004; McConnell 1992 |
| Androgens | Serum T with weak DHT feedback (+17 % on dutasteride); intraprostatic T rises reciprocally (T efflux vs local reduction, κ = 9); AR signal = (DHT + T/5), saturable transduction. | Clark 2004; Wurzel 2007 |
| PK | Finasteride F 0.63, CL 165 mL/min, V 76 L. Dutasteride 2-cmt, V 511 L, saturable CL 6.2 L/h (Km 0.96 ng/mL) + linear CL refitted to Css ~40 ng/mL. Tadalafil CL/F 2.48 L/h, V/F 62.6 L. Tamsulosin CL 2.88 L/h, V 16 L, flip-flop absorption (apparent t½ 14.5 h). Doxazosin F 0.65, t½ 22 h. | Steiner 1996; Gisleskog 1999; Forgue 2006; labels |
| Tissue | Hyperplastic programme HYP grows at 1.6 %/y × ARS². Epithelium (38 %) relaxes to a set-point with an androgen-independent floor of 35 % and steep AR dependence; stroma (62 %) is 15 % androgen-dependent. Turnover t½ 45 d and 180 d. | Marks 1997 |
| PSA | 60 % from the androgen-dependent epithelium, × ARS^0.4; t½ 2.7 d; virtual patients get PSA ∝ volume^1.3. | Marks 1997; Brändle 1999; Roehrborn 1999 |
| Outlet | Resistance = non-prostatic 60 % + prostatic bulk 15.4 % × (V/40)³ + smooth muscle 24.6 % × stroma × tone. Qmax ∝ R^-0.5. Small glands therefore respond little to 5ARIs (VA trial), large ones more (Gormley). | Lepor 1996; Gormley 1992; Schäfer 2002 |
| Symptoms | IPSS = IPSS0 × [0.5 · R + 0.5 · storage] − placebo. Storage follows the static load (bladder remodelling, t½ 180 d) and is reduced by α1D blockade (26 % max) and by tadalafil (Emax 31 %, EC50 39 ng/mL, Hill 2.2, effect-site t½ 6.4 d). Tadalafil relaxes outlet tone by at most 10 %, so Qmax barely changes. | Roehrborn 2008; Oelke 2012; Chapple 2015; Schwinn 2008 |
| Placebo | −2.3 IPSS points (onset t½ 7 d; barely wanes over 4 y) and +0.8 mL/s. | Roehrborn 2008; McConnell 1998 |
| Events | AUR hazard ∝ V^1.2 · ARS^0.31 · R; surgery ∝ V^1.2 · ARS^0.69. Fitted to PLESS; the AR term represents androgen-dependent gland activity (vascularity, oedema) beyond volume, needed because volume alone cannot give both the Marberger gradient and the 57 % reduction. | McConnell 1998; Marberger 2000 |
| Population | Trial arms are virtual populations (volume lognormal, CV 0.40, truncated to inclusion range, mean fixed to the trial mean). | — |

---

## 4. Key v2 results (full table: `bph_calibration.csv`)

| Target | Source | Published | Model |
|---|---|---|---|
| Serum DHT at 24 wk: finasteride / dutasteride 0.5 / 5 mg | Clark 2004 | −70.8 / −94.7 / −98.4 % | −72.9 / −92.8 / −98.5 % (fitted) |
| Serum DHT on dutasteride at 2 wk / 24 mo | Rittmaster 2008; ARIA | −84 % / −90.2 % | −83.8 / −93.0 % |
| Intraprostatic DHT: finasteride 7 d; dutasteride 3 mo | McConnell 1992; Wurzel 2007 | ≤ 15 % of control; −94 % | 14.7 %; −96.7 % (fitted) |
| Intraprostatic T on dutasteride (below control DHT 11.1 nmol/kg) | Wurzel 2007 | lower than control DHT | 6.6 nmol/kg |
| Finasteride 6 mo: volume / epithelium / PSA | Marks 1997 | −21 / −55 / −48 % | −23.4 / −56.4 / −49.0 % (fitted) |
| Dutasteride 24 mo volume | ARIA | −25.7 % | −27.6 % |
| EPICS 12 mo volume: dutasteride / finasteride | Nickel 2011 | −26.7 / −26.3 % | −26.9 / −25.6 % |
| CombAT 4 y volume: dutasteride / combination / tamsulosin | Roehrborn 2010 | −28.0 / −27.3 / +4.6 % | −27.4 / −27.4 / +6.6 % |
| α-blocker vs placebo at 1 y: IPSS / Qmax | VA 1996 | −3.5 / +1.3 | −3.4 / +1.2 (fitted) |
| Finasteride vs placebo in 37.5 mL glands (falsifier) | VA 1996 | −0.6 / +0.2 | −1.1 / +0.6 |
| Finasteride vs placebo Qmax at 12 mo, 60 mL | Gormley 1992 | +1.4 | +1.5 (fitted) |
| PLESS 4 y symptom change: placebo / finasteride | McConnell 1998 | −1.3 / −3.3 | −1.3 (fitted) / −4.3 |
| ARIA 24 mo dutasteride: IPSS / Qmax | Roehrborn 2002 | −4.5 / +2.2 | −4.6 / +2.0 |
| Tadalafil 12 wk: placebo / 2.5 / 5 / 10 / 20 mg | Roehrborn 2008 | −2.3 / −3.9 / −4.9 / −5.2 / −5.2 | fitted, all within ±0.7 |
| Tadalafil Qmax vs placebo (falsifier) | Roehrborn 2008 | no effect | +0.10 |
| Oelke 12 wk vs placebo: tadalafil / tamsulosin; week 1 tamsulosin | Oelke 2012 | −2.1 / −1.5; −1.5 | −2.3 / −1.5 (fitted); −1.5 |
| CombAT 2 y IPSS: combination / dutasteride / tamsulosin | Roehrborn 2008 | −6.2 / −4.9 / −4.3 | −5.9 / −4.6 / **−3.3** |
| CombAT 2 y Qmax: combination / dutasteride / tamsulosin | Roehrborn 2008 | +2.4 / +1.9 / +0.9 | within ±0.6 |
| CombAT ordering: combination better than dutasteride at 3 mo, than tamsulosin at 9 mo | Roehrborn 2008 | yes | yes (−1.4, −2.0) |
| PLESS 4 y placebo AUR / surgery; finasteride risk reductions | McConnell 1998 | 7 / 10 %; 57 / 55 % | 7.1 / 10.0 %; 56.8 / 54.8 % (fitted) |
| Marberger 2 y placebo AUR, ≥ 40 / < 40 mL | Marberger 2000 | 4.2 / 1.6 % | 3.6 / 1.6 % (AEXP fitted) |
| ARIA dutasteride risk reduction: AUR / surgery | Roehrborn 2002 | 57 / 48 % | 56.5 / 58.6 % |
| MTOPS doxazosin AUR / invasive therapy (falsifiers) | McConnell 2003 | not significant | 20 / 0 % |
| MTOPS finasteride / combination AUR risk reduction | McConnell 2003 | 68 / 81 % | **51 / 62 %** |
| CombAT 4 y AUR or surgery: tamsulosin / dutasteride / combination | Roehrborn 2010 | 11.9 / 5.2 / 4.2 % | **15.7** / 6.7 / **6.4 %** |

---

## 5. Misses and limitations

1. **Dutasteride intraprostatic DHT at 2 weeks: −92.7 vs −83 %** (H10). Serum DHT at 2 weeks is right (−83.8 vs −84 %), so the miss is in the prostate: v2 has no separate tissue drug compartment, so prostatic inhibition follows systemic enzyme inactivation without the lag of dutasteride accumulating in the gland. At 1 month (−95 vs −90 %) and 3 months (−96.7 vs −94 %) it is within tolerance.
2. **Gormley 1992 volume: finasteride minus placebo −27 vs −16 points** (V5). Gormley's finasteride arm fell 19 % but its placebo arm also fell 3 %; EPICS (−26.3 %) and Marks (−21 % at 6 months) are reproduced, so the model sides with the larger, later trials.
3. **CombAT tamsulosin IPSS: −3.3 / −2.7 vs −4.3 / −3.8** (F27, F28). Tamsulosin's potency is fitted to Oelke 2012 (−1.5 vs placebo at 12 weeks). CombAT's tamsulosin arm improved more than that plus a placebo response predicts. Fitting CombAT instead would miss Oelke. The combination and dutasteride arms are reproduced.
4. **MTOPS 5ARI AUR reductions: 51 / 62 vs 68 / 81 %** (E9, E10). MTOPS glands were small (36 mL), and in v2 small glands have proportionally less volume-driven risk to remove. MTOPS had few AUR events (wide CIs), and the 68/81 % figures are from the paper's results section, not its abstract.
5. **CombAT AUR or surgery: tamsulosin 15.7 vs 11.9 %, combination 6.4 vs 4.2 %** (E13, E15). The hazards are fitted to PLESS (finasteride vs placebo, 1990s surgical practice); CombAT ran a decade later with a lower surgery rate. Relative risk combination vs tamsulosin is 59 % (published 65.8 %).
6. Tadalafil 20 mg single-dose Cmax is 290 vs 378 ng/mL (inside the ±25 % tolerance): v2 uses a one-compartment model with Forgue's Vz/F.
7. Parameters marked "assumed" in the code (enzyme turnover t½, AR potency of T vs DHT, KA_AR, tissue turnover, β = 3, WO = 0.5, NU, doxazosin EC50, DA = 1) are not identified by the data used here. Tamsulosin, doxazosin and some dutasteride PK values come from product labels, not PubMed records.
8. Not modelled: inflammation as a state, metabolic factors, PVR, nocturia, sexual side effects, other α-blockers (silodosin, alfuzosin), antimuscarinic/β3 add-on, surgery or minimally invasive therapy as interventions, and discontinuation.
9. Numbers marked "full text" (CombAT arm values, MTOPS 5ARI risk reductions, EPICS absolute volumes) were taken from the papers' results sections as widely reported; only the abstracts were re-read for this validation.

---

## 6. Scenario table

CombAT-like patients (mean 55 mL, IPSS 16.5, Qmax 10.7, PSA 4.0), virtual population n = 100, placebo response included; from `bph_validation_output.txt`.

| Regimen | Year | ΔIPSS | ΔQmax (mL/s) | ΔVolume % | ΔPSA % | AUR % | Surgery % |
|---|---|---|---|---|---|---|---|
| Watchful waiting | 1 | -2.10 | 0.69 | 1.6 | 0.9 | 1.72 | 2.55 |
| Watchful waiting | 4 | -1.25 | 0.35 | 6.6 | 3.9 | 7.07 | 10.01 |
| Tamsulosin 0.4 mg | 1 | -3.52 | 1.15 | 1.6 | 0.9 | 1.55 | 2.55 |
| Tamsulosin 0.4 mg | 4 | -2.73 | 0.80 | 6.6 | 3.9 | 6.41 | 10.01 |
| Doxazosin 8 mg | 1 | -5.69 | 1.98 | 1.6 | 0.9 | 1.36 | 2.55 |
| Doxazosin 8 mg | 4 | -4.97 | 1.60 | 6.6 | 3.9 | 5.66 | 10.01 |
| Finasteride 5 mg | 1 | -4.34 | 1.99 | -25.6 | -50.7 | 0.87 | 1.23 |
| Finasteride 5 mg | 4 | -4.49 | 1.95 | -25.7 | -50.5 | 3.08 | 4.52 |
| Dutasteride 0.5 mg | 1 | -4.43 | 2.05 | -26.9 | -54.3 | 0.82 | 1.11 |
| Dutasteride 0.5 mg | 4 | -4.63 | 2.04 | -27.4 | -54.2 | 2.86 | 4.03 |
| Tadalafil 5 mg | 1 | -4.39 | 0.79 | 1.6 | 0.9 | 1.68 | 2.55 |
| Tadalafil 5 mg | 4 | -3.60 | 0.45 | 6.6 | 3.9 | 6.94 | 10.01 |
| Dutasteride + tamsulosin | 1 | -5.75 | 2.69 | -26.9 | -54.3 | 0.72 | 1.11 |
| Dutasteride + tamsulosin | 4 | -5.92 | 2.67 | -27.4 | -54.2 | 2.53 | 4.03 |
| Finasteride + doxazosin | 1 | -7.70 | 3.77 | -25.6 | -50.7 | 0.66 | 1.23 |
| Finasteride + doxazosin | 4 | -7.78 | 3.73 | -25.7 | -50.5 | 2.32 | 4.52 |
| Tamsulosin + tadalafil | 1 | -5.57 | 1.23 | 1.6 | 0.9 | 1.53 | 2.55 |
| Tamsulosin + tadalafil | 4 | -4.83 | 0.88 | 6.6 | 3.9 | 6.34 | 10.01 |

---

## 7. Files

| File | Content |
|---|---|
| `bph_mrgsolve_model.R` | v2 model, dosing helpers, virtual-population trial function, 9 scenarios |
| `bph_validation.R` / `bph_validation_output.txt` / `bph_calibration.csv` | 98 checks and their results |
| `bph_shiny_app.R` | 8-tab dashboard (sources the model) |
| `bph_qsp_model.dot/.svg/.png` | Mechanistic map (redrawn for v2) |
| `bph_references.md` | 58 verified references with their use in the model |

---

## 8. Independent cross-check by a parallel session (2026-12-13)

| Item | Detail |
|------|--------|
| Date | 2026-12-13 (UTC), second run of the same scheduled routine |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5) |
| What was done | Diagnosed v1 and built a second v2 from scratch without seeing the model above (27 ODE states; 88 checks, 74 pass). When the push collided with this session's commit, the second model was set aside and used only as an independent cross-check. The model above was kept because it passes more checks (90/98 vs 74/88), carries the virtual-population trial layer, and already had its Shiny app, map and references done. |
| Reproducibility | `Rscript bph_validation.R` was re-run on a fresh R 4.3.3 + mrgsolve 2.0.1 install. The output was identical to the committed `bph_validation_output.txt` line for line, apart from the timestamp (90/98). |
| Shiny | App launched again after the model change below. All 8 tabs opened in headless Chromium with 0 output errors. The one console error is the favicon 404. |
| Changes made | (1) The model has a new parameter `CASTF` (testicular testosterone output multiplier, default 1, so no existing result changes). (2) Six held-out checks C1–C6, taken from data the second build had used, were added to `bph_validation.R`. (3) Two references were added (59 Peters 1987, 60 Casabé 2014). Now 60/60 PMIDs verified. |

**Diagnosis of v1: both sessions agree.** Both found the same three build errors (`_init_X`, `capture` redeclarations, `ev_c()`). Both found the same runaway when patched: prostate 40 → 913 mL and PSA 2.5 → 364 ng/mL in 2 years, finasteride with no effect on serum DHT, and tadalafil driving IPSS to 0.

**Structure: the two v2s converged independently.** Both have 5 drugs dosed in days with µg doses. Both model two 5α-reductase isozymes with turnover plus irreversible inactivation (Gisleskog 1998), and both take the same intraprostatic T/DHT anchors (McConnell 1992). Both have an AR signal that counts T at about 1/5 the potency of DHT, and an androgen-dependent epithelium (about 38 % of volume) whose floor reproduces Marks 1997 and makes finasteride equal to dutasteride on volume (EPICS). Both build outlet obstruction from static and dynamic parts and read Qmax as a power of resistance. Both fit a placebo response of about −2.3 IPSS (Roehrborn 2008). Both fit AUR and surgery hazards to PLESS. The second build also found that dynamic tone must be about 40 % of outlet resistance to give α-blocker Qmax gains (Furuya 1982).

**Shared misses are properties of the data, not of one model.** Both builds miss the same held-out targets in the same direction:

| Target | Published | This model | Second build |
|---|---|---|---|
| CombAT 4 y AUR or surgery, tamsulosin | 11.9 % | 15.7 % | 16.0 % |
| CombAT 4 y AUR or surgery, combination | 4.2 % | 6.4 % | 6.7 % |
| MTOPS finasteride AUR risk reduction | 68 % | 51 % | 57 % (AUR + invasive) |
| Casabé 2014 wk 26, tadalafil + finasteride minus finasteride | −1.0 | −2.28 (C6) | −2.25 |
| Oelke 2012 vs CombAT tamsulosin | −1.5 vs placebo at 12 wk; −4.3 at 2 y | Oelke fitted, CombAT missed (−3.3) | CombAT reproduced (−4.7), Oelke missed (−2.7) |

The hazards fitted to PLESS (1990s surgery rates) over-predict CombAT (2000s) in both builds. Both builds treat tadalafil as an add-on effect that neither wanes nor saturates, so neither reproduces Casabé's narrowing gap. And no single tamsulosin potency fits both Oelke 2012 and CombAT. Each build fitted one of the two trials and missed the other.

**Held-out results for the six new checks** (C1–C6 in `bph_calibration.csv`):

| Check | Published | Model |
|---|---|---|
| LHRH agonist (nafarelin) 6 mo, volume | 75.8 % of initial | 73.5 % |
| Plateau, month 4 → 6 | plateau after 4 months | −3.3 points (still falling) |
| 6 months after stopping | 99 % | 100.8 % |
| Casabé wk 4 / 12 / 26: tadalafil + finasteride minus finasteride | −1.7 / −1.4 / −1.0 | −2.30 / −2.32 / −2.28 |

The androgen-withdrawal behaviour (depth and full regrowth) is reproduced without any fitting. Epithelial turnover (t½ 45 d) runs slightly slower than the 4-month plateau. The Casabé gap is over-predicted from week 12, as described above.

**Possible refinements (not made, so the fitted values above stay intact).** A two-compartment tadalafil model (V1 40 L, V2 22.6 L, Q 120 L/d) reproduces Forgue's Cmax of 378 ng/mL, against 290 here. The second build's tamsulosin occupancy constant, derived from Ki/fu (1.6 ng/mL total), and the Peters 1987 regression could also be used to identify the epithelial turnover rate.
