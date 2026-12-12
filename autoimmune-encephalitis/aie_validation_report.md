# Anti-NMDA receptor encephalitis (autoimmune encephalitis, AIE) QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-12 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz, PubMed E-utilities |
| Model version | v1.0 (2026-06; 24 compartments, no steady state) → **v2.0** (30 ODE states, time in days; rebuilt) |
| Verdict | **FAIL → PASS (v2).** v1 did not parse, did not compile once that was fixed, and its scenario list crashed; when patched, its untreated patient reached a "clinical severity" of 10,283 on a 0–10 scale and 127 seizures/week, and its standard first-line arm ended at mRS 6. v2 passes **46/48** structural, PK, mechanistic, cohort, biomarker and falsifier checks; both misses are recorded in §5. Shiny: 64/64 renders under 4 input sets, all 8 tabs viewed in Chromium with no errors. References: 59/59 PMIDs verified (v1: 12/65). |

---

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `Rscript aie_mrgsolve_model.R` on v1, patched until it ran. | `mcode()` failed on `$SET delta=0.25 end=365 start=0` (no commas). Fixed, `mrgmod` validation failed: all 24 compartments were declared in both `$CMT` and `$INIT`, and 7 compartments were listed in `$CAPTURE`. Fixed, the scenario list crashed: `ev(ev1, ev2)` is not a valid call. With all three patched, the model ran. |
| ODEs | Ran the patched v1 for its 6 scenarios over 365 days. | **No steady state, no bounds.** Germinal-centre B cells started at 100 with logistic growth to 500 and no antigen term, so the "untreated" patient's disease never stops: serum antibody climbed to 13× its own "1 = disease peak" scale, CRS to **10,283** (scale 0–10; clamped only in `$TABLE`), psychiatric score to 60 (scale 0–10), seizures to **127/week** and the raw NMDAR state to **−40.8** (−4,075 %). |
| PK | Compared doses and concentrations with the cited sources. | Methylprednisolone clearance was written as "24 L/h" but used as 24 L/day, so the 1 g pulse gave **1,480 µg/mL** (observed ~10–15). Plasma exchange was an `amt = 0` placeholder, so "IVIG + MP + PE" was identical to "IVIG + MP". The tocilizumab peripheral compartment was the cyclophosphamide compartment (`CPX_ACT`) with mismatched volumes; that 2×2 system has a positive eigenvalue, so in the cyclophosphamide arm the "tocilizumab" concentration grew to **6.9×10⁹ µg/mL** and the BBB index to 9.8 (scale 0–1). The cyclophosphamide arm's "cure" came from that instability. IVIG was compared with an EC50 in mg/mL using a concentration in mg/L. |
| Science | Compared v1 outputs with its own calibration notes. | The notes claimed "NMDAR recovery > 70 % by week 8 under IVIG + MP" (Titulaer 2013). In the model, IVIG + MP ended at NMDAR 8 % and mRS 6 (dead) at one year. There was no intrathecal antibody synthesis, although most CSF antibody in this disease is made inside the CNS. There was no teratoma, no tumour resection and no virtual population. |
| Calibration | v2: 48 checks in `aie_validate()` → `aie_calibration.csv`. | **46/48 pass**: 5/5 structural, 9/9 fitted, 29/30 held-out, 3/4 falsifiers. |
| Shiny | All 16 outputs forced under 4 input sets in `testServer`; the app was then launched and all 8 tabs opened in Chromium. | v1 embedded a second, different deSolve copy of the model and required `shinydashboard`, `plotly`, `DT` and `deSolve`. v2 sources the model file and uses base shiny + ggplot2: **64/64 renders, 0 output errors, 0 page errors**. |
| Map | Re-drawn to match the v2 equations (old map described v1's microglia/glutamate/seizure ODEs and the shared tocilizumab/cyclophosphamide slot). | **128 nodes, 11 clusters, 184 edges**; tee arrowheads for every inhibition/kill, dashed grey for links not in the equations, double borders on all 30 ODE states (checked against `$CMT`). |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | v1: **12/65** correct. The rest had wrong digits, for example "PK/PD of IVIG in autoimmune neurological diseases" pointed at a glenoid rim fracture paper, and several entries were fabricated, for example "Quantitative systems pharmacology modeling in autoimmune encephalitis", "Mathematical modeling of blood-brain barrier disruption" and "Autoimmune encephalitis with overlapping antibodies: a review of 500 cases". Rebuilt from PubMed: **59/59 correct**. |

---

## 2. Defects found in v1

1. Not parseable (`$SET`), not compilable (compartments in `$CMT` + `$INIT`, compartments in `$CAPTURE`), and the scenario list crashed (`ev()` on event objects).
2. No steady state and no bounded variable. The B-cell expansion had no antigen term, so every arm kept rising after day 0. Scores ran far outside their scales, and the clamping lived only in `$TABLE`.
3. Units mixed: per-hour methylprednisolone clearance used per day (concentrations ~100× too high), and the IVIG EC50 in mg/mL compared with mg/L.
4. Plasma exchange was a zero-amount placeholder.
5. Tocilizumab and cyclophosphamide shared a compartment. The resulting linear system was unstable and drove the cyclophosphamide arm's apparent benefit.
6. No intrathecal antibody synthesis, no teratoma, no resection, no population variability.
7. The Shiny app contained a second, different copy of the model and needed four packages that were not installed.
8. 53 of 65 PubMed links were wrong or fabricated.

---

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Time and units | Days throughout. Antibody in "titre units" on the scale of reciprocal end-point dilutions, so model titres compare directly with published titres. | Gresa-Arribas 2014 |
| Antigen | Ovarian teratoma (persistent until resection, implemented as an `evid = 8` reset) plus a transient trigger (idiopathic/post-infectious; t½ varied in the population). Without antigen, every autoimmune state is exactly zero. | Dalmau 2008; Titulaer 2013 |
| Peripheral B lineage | CD20⁺ naive pool → antigen-driven activated/GC B (logistic expansion) → CD20⁻ plasmablasts (t½ 4 d) → long-lived plasma cells (t½ 1 y), with an autoreactive memory pool that is reactivated by antigen. | Radbruch 2006; Hiepe 2011 |
| Intrathecal compartment | Activated B cells and plasmablasts home to the CNS in proportion to CNS inflammation (CXCL13). CNS B cells expand locally (ectopic follicle) and give short-lived (t½ 5 d) and long-lived (t½ 4 mo) CNS antibody-secreting cells that make most of the CSF antibody. Passive transfer uses QIgG 0.0025 × a modest inflammatory barrier leak (≤ 2.5×). | Martinez-Hernandez 2011; Leypoldt 2015; Reiber 1994 |
| IgG and FcRn | Two-compartment total IgG (10 g/L) with FcRn-saturable catabolism. IVIG raises total IgG and accelerates catabolism of the pathogenic IgG; IVIG Fc immunomodulation is a small separate effect on CNS inflammation. | Junghans 1996; Koleba 2006 |
| Plasma exchange | An exchange-intensity pulse removes 1 − e⁻¹ (63 %) of plasma content per 1-plasma-volume session. It also removes rituximab and tocilizumab. Five sessions lower total IgG 78 %. | Kaplan 2013 |
| NMDAR | Surface NMDAR turnover t½ 2 d. Antibody-induced internalisation is a Hill function of CSF titre (bivalent cross-linking, n = 1.5) with a maximum of 2× turnover, so at a CSF titre of 1:1,000 the steady-state surface density is 34 %, and the loss is fully reversible. | Hughes 2010; Moscato 2014 |
| Circuit and injury | Circuit dysfunction follows receptor loss with a lag of a few days. This reproduces the passive-transfer course: deficits peak just after a 14-day infusion stops and resolve within about a week. Prolonged severe dysfunction adds slowly reversible (t½ 9 mo) and irreversible injury. This is what makes early treatment and early escalation matter, and why recovery continues to 18 months. | Planagumà 2015; Titulaer 2013; Finke 2016 |
| Clinical scales | Continuous mRS (0–5) and CASE (0–27) from one severity index. "Improvement within 4 weeks" = integer mRS one grade below the worst grade of those 4 weeks. | Lim 2019 |
| Drugs | MP 1 g × 5 (CL 18 L/h, V 70 L) + prednisone taper → genomic effect compartment; IVIG 2 g/kg; PE × 5; rituximab 2-compartment (CL 0.26 L/d) with CD20⁺ kill and 0.1 % CSF penetration; cyclophosphamide (t½ 6 h) on proliferating lymphocytes; tocilizumab 2-compartment + Michaelis-Menten (IL-6R occupancy: plasmablast differentiation, plasma-cell survival, CNS inflammation); bortezomib proteasome-inhibition pool (plasma-cell kill, 30 % effect in CNS); teratoma resection. | Derendorf 1985; Ng 2005; Leandro 2006; de Jonge 2005; Frey 2010; Reece 2011 |
| Population | 400 virtual patients varying trigger strength and duration, teratoma (38 %) and its load, intrathecal homing, local CNS expansion, receptor sensitivity, injury susceptibility and diagnostic delay (median 21 d after onset). Treatment follows the Titulaer 2013 pathway: steroids for all, IVIG 70 %, PE 25 %, resection for teratoma; 57 % of first-line non-improvers receive second line (rituximab, plus cyclophosphamide in 40 %) 4–12 weeks after starting treatment. | Titulaer 2013 |
| Relapse | A hazard proportional to residual autoreactive memory B cells after recovery, scaled to 12 % in 2 years. | Titulaer 2013; Gabilondo 2011 |

---

## 4. Key v2 results (full table: `aie_calibration.csv`)

| Target | Source | Published | Model |
|---|---|---|---|
| Improvement within 4 weeks of first-line therapy | Titulaer 2013 | 53 % (251/472) | 45 % |
| mRS 0–2 at 24 months | Titulaer 2013 | 81 % (203/252) | 73 % (lower edge of band) |
| Relapse within 2 years | Titulaer 2013 | 12 % | 11 % |
| Second-line vs none in first-line failures, OR for mRS 0–2 | Titulaer 2013 | 2.69 (1.24–5.80) | 4.8 (held-out) |
| Median time to mRS ≤ 2 | Titulaer 2013 | 6 mo (IQR 2–12) | 6.1 mo (2.9–12.0) (held-out) |
| Outcomes still improving 12 → 18 months | Titulaer 2013 | yes | +13 percentage points |
| Treatment delay > 4 weeks → poor 1-year status | Balu 2019 (NEOS) | predictor | risk ratio 1.9 |
| No improvement within 4 weeks → poor 1-year status | Balu 2019 (NEOS) | predictor | risk ratio 3.9 |
| Median CSF / serum titre at diagnosis | Gresa-Arribas 2014 | 129–340 / 1,243–7,370 | 244 / 6,490 |
| CSF titre, poor vs good outcome | Gresa-Arribas 2014 | 340 vs 129 (2.6×) | 2.9× |
| CSF titre, teratoma vs none | Gresa-Arribas 2014 | 395 vs 110 (3.6×) | 1.4× |
| CSF antibody still detectable after recovery | Gresa-Arribas 2014 | 24/28 (86 %) | 97 % |
| CSF CXCL13 > 7 pg/mL in early disease | Leypoldt 2015 | 70 % | 74 % |
| CXCL13 raised at 2–6 months, limited vs favourable responders | Leypoldt 2015 | 10/15 vs 0/13 | difference 66 pp |
| Surface NMDAR at a high CSF titre | Hughes 2010 | ~30–40 % | 34 % |
| Passive transfer: peak deficit / resolution | Planagumà 2015 | day 18 / within a week | day 15 / day 25 |
| Early teratoma resection better | Dalmau 2008 | yes | mRS at 12 mo 1.4 vs 5.0 |
| Methylprednisolone t½, Cmax after 1 g | Derendorf 1985 | 2–3 h | 2.7 h, 12.6 mg/L |
| IVIG 2 g/kg peak total IgG / day 28 | Koleba 2006 | 25–40 / back towards baseline | 29.8 / 13.4 g/L |
| Rituximab 1 g × 2 Cmax / t½ | Ng 2005 | 300–550 mg/L / ~20 d | 379 mg/L / 20.5 d |
| B cells at 2 weeks / repopulation | Leandro 2006 | < 5 % / 6–9 months | 0.5 % / 9.3 months |
| Tocilizumab 8 mg/kg Cmax | Frey 2010 | ~150–180 mg/L | 131 mg/L |
| PE × 5 total IgG fall | Kaplan 2013 | 60–85 % | 78 % |

**Falsifiers that pass:** plasma exchange alone lowers the serum titre by 71 % but the CSF titre by only 5 %. Without intrathecal synthesis, the CSF:serum ratio collapses to the passive value of 0.0025, against 0.039 in the full model. Both show that the CSF antibody in the model is intrathecal, as in the patients.

---

## 5. Remaining misses and limits

1. **CSF titre fall from diagnosis to 24 months: 70-fold vs 8-fold (614 → 76, Gresa-Arribas 2014).** In the model, the long-lived CNS plasma cells have a 4-month half-life, so the median CSF titre at 24 months is about 3. In patients it was still 76 at last follow-up. A longer CNS plasma-cell lifetime would fix this, but it also slows recovery beyond the Titulaer timeline. The two data sets are not from the same patients or time points, and the model cannot reconcile them with a single CNS plasma-cell population.
2. **Rituximab alone lowers the CSF titre 75 % within 2 weeks (falsifier band ≤ 50 %).** The model's short-lived CNS antibody-secreting cells (t½ 5 d) are replenished only from CD20⁺ CNS B cells, so removing the precursors empties them quickly. In patients, rituximab's effect on CSF antibody is slower. This is the same limitation as miss 1: the CD20⁻ plasma cells that persist in the brain are under-represented. Clinically, rituximab is given together with or after steroids, which also stop this replenishment, so the error is mostly confined to the "rituximab alone" counterfactual.
3. **Good outcome at 24 months sits at the lower edge of its band (73 % vs 81 %), and the second-line OR (4.8) is above the published point estimate (2.69) though inside its 95 % CI.** The OR is computed among ~200 virtual non-improvers and moves between ~4 and ~7 with small parameter changes. Treat it as qualitative.
4. **No deaths.** 30/501 died in Titulaer 2013. The model's worst outcome is mRS 5, so outcome percentages are conditional on survival.
5. **The untreated natural history is probably too pessimistic.** Without any therapy, only 21 % of the virtual population reach mRS ≤ 2 by 2 years and 26 % by 3 years. Once intrathecal inflammation is established, the CXCL13-driven local B-cell loop keeps itself going without steroids. Spontaneous slow recovery is described in untreated patients, but it has not been quantified in a cohort, so no check constrains this arm. The scenario reference patient also has a stronger-than-median CNS loop, so that the escalation therapies have something to act on.
6. **CXCL13 and IL-6 are linear read-outs of the inflammation index.** The CXCL13 scale was set so that 70 % of patients exceed 7 pg/mL at diagnosis (Leypoldt 2015). Absolute concentrations are not calibrated.
7. **Tocilizumab and bortezomib effects are assumptions** (IL-6R-dependent plasma-cell survival; proteasome-inhibition kill with 30 % CNS effect). The evidence is observational (Lee 2016) or a 5-patient case series (Scheibe 2017), so the corresponding checks only test the direction of the effect.
8. **Checks labelled `fitted` used the published value as a target; the `held-out` checks did not**, but they share the same virtual population, so they are weaker evidence than a true external test.

---

## 6. Files

| File | Change |
|---|---|
| `aie_mrgsolve_model.R` | Rebuilt (30 ODE states, regimens, virtual population, Titulaer-style cohort emulation, `aie_validate()`). |
| `aie_shiny_app.R` | Rewritten; sources the model, 8 tabs, base shiny + ggplot2. |
| `aie_qsp_model.dot/.svg/.png` | Re-drawn to match v2 (128 nodes, 11 clusters, 184 edges). |
| `aie_references.md` | Rebuilt from PubMed; 59/59 verified. |
| `aie_calibration.csv` | New: 48 checks with ranges and sources. |
| `aie_scenarios.csv` | New: 11 reference scenarios. |
| `aie_validation_output.txt` | Console output of the validation run (`Rscript aie_mrgsolve_model.R`). |
| `README.md` | Rewritten for v2. |
