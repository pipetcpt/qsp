# Atypical haemolytic uraemic syndrome (aHUS) QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-12 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 1.5.2 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1.0 (2026-06-27; 18 compartments, mixed day/hour rates) → **v2.0** (24 ODE states, time in days; rebuilt) |
| Verdict | **FAIL → PASS (v2).** v1 could not be loaded, did not compile once that was fixed, and when patched produced platelets of 4,635 ×10⁹/L and haemoglobin of 76 g/dL in the untreated arm. v2 passes **76/78** calibration, held-out, structural and falsifier checks; the two misses are in §5. Shiny: 112/112 renders under 4 input sets, all 9 tabs viewed in Chromium. References: 69/69 PMIDs verified (v1: **0/55**). |

---

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `Rscript ahus_mrgsolve_model.R` on v1, then patched until it ran. | `mcode()` failed on an `@annotated` `$PARAM` block broken across lines. Patched, the C++ build failed because all 18 compartments were repeated in `$CAPTURE`. Patched again, every scenario crashed (`no dosing events found` for the untreated arm, then `D_CMT must be positive when RATE is -2` because every dose was given as a modelled infusion with no duration). |
| ODEs | Ran the patched v1 for all 5 scenarios over 365 days. | No steady state and no mass balance. Platelets rose monotonically to **4,635 ×10⁹/L**, haemoglobin to **76 g/dL** and LDH fell to 0 in *every* arm including the untreated one, because production terms were constants with no feedback (`dxdt_PLT = 13 − 0.08·PLT·EI/10`). The untreated GFR returned to 90 mL/min by day 84. The PK had no elimination coupling: eculizumab, ravulizumab, "danicopan" and "iptacopan" all shared compartment 1 and differed only by a `scenario` integer that switched hard-coded inhibition constants (0.95, 0.80). Dose-response was flat from 300 to 1,800 mg and the CFH sensitivity analysis gave identical results for CFH function 0.1 and 1.0. The C5 "TMDD" block mixed mg and nM in the same expression and converted units twice in opposite directions. |
| Science | Compared v1 with the literature. | The scenario labels claimed effects the model could not produce (the README asserted "ESRD risk 50 % within first year if untreated" while the model recovered the GFR of every untreated patient). Iptacopan was represented as a fixed 95 % inhibition with no PK at all; danicopan likewise. Genotype entered only as three multiplicative "factors" with no effect on the clinical outcome. |
| Calibration | v2: 78 checks in `ahus_validate()` → `ahus_calibration.csv`. | **76/78 pass**: 24/25 fitted, 39/40 held-out, 9/9 structural, 4/4 falsifiers. |
| Shiny | All 28 outputs forced under 4 input sets in `testServer`, then the app launched and all 9 tabs opened in Chromium. | v1 embedded a second copy of the model inside the app and required `shinydashboard`, `plotly` and `DT`. v2 sources the model file and uses base shiny + ggplot2: **112/112 renders, 0 output errors, 0 page errors**, 20 plots and 6 tables across 9 tabs. |
| Map | Checked direction and inhibition semantics against the v2 equations. | Re-drawn: **105 nodes, 12 clusters, 147 edges**, tee arrowheads for every inhibition, dashed grey for supportive care, double borders for the 24 ODE states. |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | **All 55 v1 PMIDs pointed at unrelated papers** (caregiver burden in chronic mental illness, bacterial cellulose production from carob beans, olive-oil aspiration pneumonia, MUC1 in prostate cancer…). The cited titles and authors were mostly real; the digits were wrong. Rebuilt from PubMed metadata: **69/69 correct**. |

---

## 2. Defects found in v1

1. Not loadable (malformed annotated `$PARAM`), not compilable (18 compartments in `$CAPTURE`), and every scenario crashed on its dosing records.
2. No steady state: platelets, haemoglobin and the GFR all drifted to impossible values in the untreated arm.
3. No mass balance and double unit conversions in the C5–drug binding term; mg and nM mixed in one expression.
4. All drugs shared one compartment and acted through hard-coded constants selected by a `scenario` integer; dose had no effect (300 mg and 1,800 mg gave identical day-84 outputs).
5. Genotype had no effect on any clinical outcome (CFH function 0.1 vs 1.0 identical).
6. The Shiny app contained a second, different copy of the model.
7. Every one of the 55 references pointed at an unrelated paper.

---

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Time | Days throughout. | — |
| Eculizumab PK | One compartment with **parallel linear and Michaelis-Menten elimination** (CL 0.163 L/day, V 6.42 L, Vmax 29.6 mg/day, Km 37.9 mg/L), allometric in weight; label regimen by weight band. | Ter Avest 2023; Le Tilly 2024 |
| Ravulizumab PK | Linear, t½ ≈ 50 days, weight-banded loading and q8w maintenance. | Rondeau 2020 label; Sheridan 2018 |
| Iptacopan PK | Oral, first-order absorption (Tmax 1–2 h), t½ ≈ 19 h, 200 mg twice daily. | Baltcheva 2026 |
| C5 blockade | **Tight 1:1 binding solved exactly** (quadratic, Kd 0.12 nM) between the anti-C5 pool and C5. Blockade is therefore stoichiometric: 395 nM C5 needs ≈ 58 mg/L of a 148 kDa antibody, which reproduces the observed 50 mg/L threshold without being fitted to it. | Volokhina 2017; Rother 2007 |
| Alternative pathway | C3 pool with tick-over, a saturating amplification loop and regulated decay. The **escape threshold is an eigenvalue condition** (`KAMP > KDEC·reg`), so genotype determines whether the loop is self-sustaining or needs a trigger. | Pangburn 1981; Rawal 1998 |
| Regulation | Fluid-phase `reg = 0.5·FH + 0.2·MCP + 0.3·FI` and surface `sp = 0.40·FH + 0.35·MCP + 0.25·FI`; anti-FH IgG blocks FH; plasma exchange supplies FH and FI but **not** membrane-bound MCP. | Noris 2010; Caprioli 2006 |
| Two-hit requirement | A trigger lowers the **sublytic MAC threshold** of the endothelium (`thr = CF50·sp·(1 − TRGSP·TRG)`) and adds a small amplification boost. A normal subject at a maximal trigger develops endothelial activation but no TMA, because the MAC burden never rises: incomplete penetrance is a property of the equations. | Noris 2009 (falsifier check) |
| Endothelium → TMA | MAC (fold of normal) → injured endothelium → ULVWF release (cleaved by ADAMTS13) → microthrombi; platelets consumed, red cells fragmented, LDH released, haptoglobin consumed. Thrombopoietic drive follows the platelet count **with a maturation lag**, which reproduces the rebound thrombocytosis seen on treatment. | Legendre 2013; Ariceta 2021 |
| Kidney | Three components: fast loss (weeks), slow loss (months) and irreversible scarring, which only accumulates while the kidney is severely injured **and** microthrombosis continues. This is what makes early treatment protective and gives the continued eGFR gain between 6 months and 2 years. | Legendre 2013; Licht 2015 |
| Baseline | The healthy, fully regulated subject is an **exact fixed point**: every production rate is solved from the steady state and every injury term is driven by microthrombi in excess of the healthy value. 10-year drift: platelets 4×10⁻⁴ ×10⁹/L, haemoglobin 1×10⁻⁴ g/dL, GFR 1×10⁻³ mL/min. | — |
| Trials | Five trials are emulated with virtual populations matched to their published baseline characteristics, screened against the published entry criteria (platelets < 150, LDH ≥ 1.5 × ULN, creatinine above normal), then treated after each patient's own diagnostic delay. | §4 |

---

## 4. Key v2 results

| Target | Trial | Published | Model |
|---|---|---|---|
| Complete TMA response, adults | Fakhouri 2016 | 73 % (30/41) | 80 % |
| Dialysis discontinued, adults | Fakhouri 2016 | 79 % (15/19) | 74 % |
| Platelet rise at 26 w | Legendre 2013 trial 1 | +73 ×10⁹/L | +112 |
| Haematological normalisation | Legendre 2013 | 76–90 % | 75 % |
| Complete TMA response, children | Greenbaum 2016 | 64 % (14/22) | 77 % |
| Creatinine fall ≥ 25 %, children | Greenbaum 2016 | 73 % (16/22) | 77 % |
| Complete TMA response, adults | Rondeau 2020 (ravulizumab) | 53.6 % | 61 % |
| Platelet / LDH normalisation | Rondeau 2020 | 83.9 % / 76.8 % | 77 % / 77 % |
| eGFR stage improvement | Rondeau 2020 | 68.1 % | 59 % |
| Complete TMA response, children | Ariceta 2021 (ravulizumab) | 77.8 % | 93 % (miss, §5) |
| Median peak platelet rise, children | Ariceta 2021 | +246 ×10⁹/L | +198 |
| Median eGFR gain, children | Ariceta 2021 | +80 mL/min | +55 |
| Relapse after withdrawal, CFH | Fakhouri 2017 | 72 % (8/11) | 93 % |
| Relapse after withdrawal, MCP | Fakhouri 2017 | 50 % (4/8) | 57 % |
| Relapse after withdrawal, no variant | Fakhouri 2017 | 0 % (0/16) | 0 % |
| Relapse, mixed cohort | Fakhouri 2021 | 23 % (13/55) | 36 % |
| ESRD at 6 months on plasma therapy, adults | Fremeaux-Bacchi 2013 | 46 % | 40 % |
| Eculizumab trough, 70 kg | Ter Avest 2023 / Volokhina 2017 | > 100 mg/L, up to 772 observed | 288 mg/L (day 28) |
| Ravulizumab trough | Rondeau 2020 / Nunez 2026 | > 175 mg/L | 405 mg/L (80 kg), 507 (25 kg child) |
| AP inhibition 24 h after iptacopan | Baltcheva 2026 | ~67 % | 82 % |

Full list with ranges and sources: [`ahus_calibration.csv`](ahus_calibration.csv) (78 rows).

---

## 5. Remaining misses and limits

1. **Haematological normalisation at 2 years (C08 population): 75 % vs 80–100 % published (Licht 2015).** The model's non-responders are the 12 % of enrolled patients given a complement-independent (secondary) TMA; in the real extension studies those patients were largely not present by 2 years.
2. **Complete TMA response at 26 weeks in children on ravulizumab: 93 % vs 77.8 % (Ariceta 2021).** With 18 patients this is a difference of three patients; the model treats this cohort slightly too early relative to the published population.
3. **Relapse in the mixed discontinuation cohort: 36 % vs 23 % (Fakhouri 2021), at the top of the accepted range.** The genotype-specific relapse rates (Fakhouri 2017) are reproduced, so the gap comes from the mix: the 2021 cohort was selected for a low predicted relapse risk in a way the model's genotype sampling does not capture.
4. **A 12 % secondary-TMA subgroup is an assumption**, not a measurement. It is needed to reproduce the 15–25 % of trial patients who never normalise platelets or LDH on complete C5 blockade, and it is flagged `[ASSUMED]` in the code (`EXINJ`). Response rates in the model are sensitive to it.
5. **Trial populations are matched, not sampled from a registry.** Each trial's diagnostic delay and pre-existing CKD fraction were tuned so that the simulated baseline renal function matches the published baseline. Checks labelled `fitted` used the published endpoint as a target; checks labelled `held-out` did not, but the population tuning influences them, so they are weaker evidence than a true out-of-sample test.
6. **No mortality, no transplantation, no extra-renal TMA endpoint.** Deaths (3–7 % in these cohorts) are not modelled, so response rates are conditional on survival.
7. **Haemoglobin is held up by a transfusion rule** (target 7.5 g/dL) rather than by modelling transfusion events, so haemoglobin is not an independent check.
8. **The weights of FH, MCP and FI in fluid-phase and surface regulation are assumptions** chosen so that the genotype-specific natural history (MCP mild and remitting, CFH and C3 gain-of-function persistent) comes out correctly; they are not measurements.

---

## 6. Files

| File | Change |
|---|---|
| `ahus_mrgsolve_model.R` | Rebuilt (24 ODE states, trial emulation, `ahus_validate()`). |
| `ahus_shiny_app.R` | Rewritten; sources the model, 9 tabs, base shiny + ggplot2. |
| `ahus_qsp_model.dot/.svg/.png` | Re-drawn to match v2 (105 nodes, 12 clusters). |
| `ahus_references.md` | Rebuilt from PubMed; 69/69 verified. |
| `ahus_calibration.csv` | New: 78 checks with ranges and sources. |
| `ahus_scenarios.csv` | New: the 8 scenario arms at day 182 and 365. |
| `ahus_validation_output.txt` | Console output of the validation run. |
| `README.md` | Rewritten for v2. |
