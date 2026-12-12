# Type 1 autoimmune pancreatitis (AIP) QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-12 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.42, PubMed E-utilities |
| Model version | v1.0 (2026-06-19; 24 compartments, did not compile) → **v2.0** (24 ODE states, time in days; rebuilt) |
| Verdict | **FAIL → PASS (v2).** v1 could not be compiled. Patched until it ran, the untreated patient cured itself within 30 days (Th2 cells 25 → 0, plasmablasts 8 → 0), while exocrine function fell from 72 % to 0.15 % and faecal elastase to 0.4 µg/g. Its serum IgG4 of "1,200 ng/mL" is 0.12 mg/dL, below the normal range, at a stated diagnosis of active AIP. v2 passes **54/56** structural, PK, natural-history, cohort and falsifier checks; the 2 misses are recorded below. Shiny: 64/64 renders under 5 input sets plus the scenario and calibration tabs (one further output shows its intended "No drug selected" message); all 9 tabs viewed in Chromium with no output errors. References: 46/46 PMIDs verified (v1: 14/45). |

---

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `Rscript aip_mrgsolve_model.R` on v1, patched until it ran. | `mcode()` failed: all 24 compartments were declared in both `$CMT` and `$INIT`, and 15 were also in `$CAPTURE`. After removing these, the C++ build failed: `$ODE` assigned values to state variables (`if (EXO < 0) EXO = 0`). After removing those, the rituximab scenario crashed (`rate = -2` without a modelled duration). After changing that to a bolus, all 7 scenarios ran. |
| ODEs | Patched v1 run untreated for 1 year. | **No disease state.** Simulation time was in hours; some rates were per hour and others per day (thymic input divided by 24 inside the ODE). The untreated immune system collapsed: Th2 25 → 2×10⁻⁶ and plasmablasts 8 → 5×10⁻¹¹ by day 30, naive B cells 70 → 0.75. Organ function still fell: exocrine function 72 → 0.15 % and FE-1 180 → 0.36 µg/g. Collagen fell 35 → 0.12, so the untreated pancreas "healed" its fibrosis while losing its acini. The model began from labelled disease values that were not a steady state. |
| Units | Read against the code. | Serum IgG4 was in ng/mL with an initial value of 1,200 ng/mL (0.12 mg/dL). AIP diagnosis uses IgG4 > 135 mg/dL, and the median in AIP is ~660 mg/dL (Hamano 2001). Plasmablast IgG4 secretion of 150 ng/mL per cell/µL per hour had no stated source. |
| Science | Compared v1 claims with its own code. | Every arm ended with the same zero immune activity, because the untreated disease also extinguished itself. There was no relapse mechanism, but relapse is the main clinical problem in type 1 AIP. Rituximab depleted plasmablasts directly (CD20 is not on plasmablasts), inebilizumab (MITIGATE, 2025) was absent, HbA1c depended only on beta-cell mass, and glucocorticoid-induced hyperglycaemia was missing. There was no virtual population and no calibration run. |
| Calibration | v2: 56 checks in `aip_validate()` → `aip_calibration.csv`. | **54/56 pass**: 5/5 structural, 6/6 fitted, 37/39 held-out, 6/6 falsifiers. |
| Shiny | All 12 patient-level outputs forced under 5 input sets (standard Japanese regimen; relapse-prone patient with cessation, AZA and TPMT heterozygosity; rituximab maintenance with strong bile-duct involvement; inebilizumab with a short GC taper in a fibrotic, pre-diabetic patient; untreated seronegative patient), plus the scenario and calibration tabs in `testServer`. The app was then launched and all 9 tabs opened in Chromium. | v1 embedded its own copy of the equations and needed shinydashboard, plotly, DT and deSolve. v2 sources the model file and uses base shiny + ggplot2. **64/64 renders**; the only non-render is the PK tab's intended "No drug selected" message for the untreated set. 0 output errors in the browser; the one console 404 is the missing favicon. |
| Map | Redrawn to match the v2 equations. The old map (167 nodes) showed v1 states that are in no equation (IL-4/IL-10/TNF ODEs, naive T cells). | **106 nodes, 10 clusters, 138 edges.** Tee arrowheads mark inhibition or removal, dashed grey marks context that is not in the equations, and all 24 ODE states have double borders (checked against `$CMT`). |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | v1: **14/45** correct. Most had wrong digits pointing at unrelated papers (owl-wing aerodynamics, condom use in pregnancy, tricuspid annuloplasty, air pollution at labour and delivery), and 2 entries were not about AIP (chemotherapy neuropathy, an IgE mast-cell model). Rebuilt from PubMed: **46/46 correct**, each annotated with where it is used. |

---

## 2. Defects found in v1

1. Did not compile (duplicate `$CMT`/`$INIT`, compartments in `$CAPTURE`, assignment to states in `$ODE`); rituximab doses crashed (`rate = -2`).
2. Hour-based simulation with mixed per-hour and per-day rates. The untreated disease extinguished itself in a month, yet exocrine function went to zero.
3. Initial values were not a steady state; there was no healthy state either.
4. IgG4 units were wrong by four orders of magnitude for a diagnostic biomarker.
5. No relapse biology, no maintenance-vs-cessation behaviour, no virtual population. Every scenario converged to the same immune state.
6. Rituximab killed CD20-negative plasmablasts directly. Inebilizumab and glucocorticoid-induced hyperglycaemia were absent.
7. 31 of 45 PubMed links were wrong or missing.

---

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Time and units | Days. Drugs in mg and mg/L; 6-TGN in pmol/8×10⁸ RBC; IgG4 mg/dL (ULN 135); plasmablasts cells/mL; bilirubin mg/dL; FE-1 µg/g; HbA1c %; fibrosis as the fraction of parenchyma. | — |
| Autoimmunity | Autoreactive CD4 T cells (Tfh2 + cytotoxic CD4 T cells) expand autocatalytically above a threshold TH (bistable: tolerant or diseased). Expansion needs antigen presentation by B cells (share WB = 0.8, variable between patients). A memory reservoir (memory B + T cells, t½ 2 y) reseeds them. It decays only slowly on glucocorticoids, but B-cell depletion drains it because memory B cells are CD20+CD19+. This is why steroid remission relapses after withdrawal while remission after rituximab lasts. | Mattoo 2016; Mattoo 2014; Masamune 2017; Majumder 2018 |
| Humoral arm | CD20+ B cells → CD19-low CD20− plasmablasts (healthy 100/mL, active disease ~4,700/mL) → long-lived plasma cells (t½ ~8 months) → IgG4 (t½ 21 d; healthy 40 mg/dL). 55 % of excess IgG4 comes from short-lived plasmablasts. Glucocorticoids partly suppress plasmablast generation. | Wallace 2015; Hamano 2001; Carruthers 2015 |
| Pancreas and bile duct | Lymphoplasmacytic inflammation (INF) and bile-duct inflammation (BD, scaled by IgG4-SC involvement) follow the T cells with a 4-day time constant. Bile-duct inflammation above a threshold, plus fibrotic stricture, obstructs the duct and raises bilirubin. Activated stellate cells drive fibrosis and block fibrolysis. Acinar mass is lost to inflammation and capped by fibrosis. Exocrine output is also reversibly reduced by ductal compression (FE-1). | Ghazale 2008; Frulloni 2010; Hirano 2007 |
| Glucose | Beta-cell function = reserve × (1 − fibrosis loss) × (1 − reversible islet inflammation). Insulin demand rises with glucocorticoid exposure. HbA1c relaxes toward the demand/supply ratio with a 30-day half-life. | Nishimori 2006 |
| Glucocorticoids | Prednisolone (CL 10 L/h, t½ 3.5 h) with an effect compartment. A fast anti-inflammatory effect (EC50 0.02 mg/L) gives the 2-week radiological response. A slower inhibition of T-cell expansion plus a rise in T-cell loss (EC50 0.08 mg/L, fitted to Masamune 2017) gives deep remission and its loss after withdrawal. | Rose 1981; Moon 2008; Masamune 2017 |
| Thiopurines | AZA → 6-MP → HPRT/TPMT/XO partition → RBC 6-TGN (t½ 7 d; 223 pmol at 2 mg/kg). Maximal inhibition of lymphocyte expansion is 0.5 (Hart 2013: nearly half relapse on immunomodulators). | Lennard 1989; Dhaliwal 2012; Hart 2013 |
| B-cell depletion | Rituximab (2-compartment, t½ 18 d) depletes CD20+ B cells and memory. Inebilizumab (2-compartment, t½ ~18–21 d; 300 mg on days 1 and 15 and at week 26) also depletes CD19-low plasmablasts. | Ng 2005; Yan 2022; Stone 2025 |
| Population | n = 400 sampled; 284 keep active disease after burn-in and form the cohort (IgG4-SC in 65 %). Sampled: drive, threshold, B-cell dependence, steroid and 6-TGN sensitivity, IgG4 gain (seronegative tail), TPMT genotype (excluded if deficient), IgG4-SC (probability rises with drive), beta-cell reserve and fibrosis at diagnosis. Untreated states come from a 3,000-day burn-in with fibrosis held. Patients whose disease does not persist are excluded. | — |
| Regimens | Japanese prednisolone 0.6 mg/kg for 4 wk, then −5 mg every 2 wk to 5 mg maintenance. Low dose 20 mg (Buijs 2014). MITIGATE 8-week taper to zero. AZA 50 mg, then 2 mg/kg. Rituximab 1 g ×2, or 375 mg/m² ×4 then every 3 months for 2 years. Inebilizumab 300 mg on days 1 and 15 and at week 26. | Kamisawa 2009; Okazaki 2017; Stone 2025 |

---

## 4. Key v2 results (full table: `aip_calibration.csv`)

| Target | Source | Published | Model |
|---|---|---|---|
| Relapse within 3 y: cessation at 26 wk / maintenance 5 mg | Masamune 2017 RCT | 57.9 % / 23.3 % | 55.2 % / 16.7 % (fitted) |
| Maintenance / cessation relapse ratio | Kamisawa 2009; Masamune 2017 | 0.68; 0.40 | 0.30 |
| Steroid remission by 12 wk; swelling halved at 2 wk | Kamisawa 2009; Moon 2008 | 98 %; all | 95.1 %; 100 % |
| Jaundice resolved by 12 wk | Ghazale 2008 (stents out 17/18) | 94 % | 93.2 % |
| Untreated IgG4 > 135 mg/dL; median plasmablasts | Ghazale 2007; Wallace 2015 | 76 %; 4,698/mL | 89.8 %; 5,090/mL |
| IgG4 normalised at 1 y on steroids | Tabata 2011 | 46 % | 42 % |
| FE-1 at onset / after steroids; < 100 µg/g at onset | Frulloni 2010 | 107 / 237 µg/g; 62 % | 81 / 271 µg/g; 77.5 % |
| Diabetes improved at 1 y; new diabetes on steroids | Nishimori 2006 | 55 % (36 %); < 20 % | 68.5 %; 2.9 % |
| Low-dose / high-dose response at 6 mo | Buijs 2014 | comparable | ratio 0.86 |
| Relapse after stopping: with / without IgG4-SC | Hart 2013 | 56 % vs 26 % | ratio 1.40 |
| Rituximab alone: response; IgG4 fall at 6 mo | Carruthers 2015 | 97 %; −54 % | 98.6 %; −65.6 % |
| Relapse-prone: rituximab induction only / with 2-y maintenance | Majumder 2018 | 45 % / 11 % | 32.9 % / 11.4 % |
| Relapse-prone: relapse on AZA; rituximab remission | Hart 2013 (Mayo) | ~ half; 83 % | 55.7 %; 88.6 % |
| Inebilizumab + 8-wk taper: flare by wk 52 | Stone 2025 (MITIGATE) | 10 % | 2.8 % |
| Falsifiers | | no spontaneous remission of the reference patient; AZA is not an induction agent; rituximab inert if T-cell activation did not need B cells; inebilizumab clears plasmablasts faster than rituximab | all hold |

PK checks: prednisolone t½ 3.5 h, Cmax 0.59 mg/L after 40 mg; rituximab t½ 18 d, B cells 0.8 % at day 28 and back above 10 % at 7.3 months; inebilizumab t½ 21 d, B cells 6 % at week 52; 6-TGN 223 pmol at 2 mg/kg.

Reference patient (DRV 1, IgG4-SC, fibrosis 0.15): untreated IgG4 445 mg/dL, plasmablasts 4,640/mL, bilirubin 6.8 mg/dL and FE-1 79 µg/g. Untreated fibrosis reaches 0.45 by 3 years and 0.78 by 10 years. On the Japanese regimen, bilirubin is 0.6 mg/dL by week 4, remission starts on day 12 and FE-1 is 338 µg/g at 6 months. With an 8-week taper alone, the same patient relapses on day 138. Rituximab induction with maintenance keeps remission for 3 years.

---

## 5. Misses and limitations

1. **MITIGATE placebo flares: 79.2 % against 60 % (band 45–75).** With only an 8-week taper the model's T cells are still above threshold in too many patients. MITIGATE enrolled multi-organ IgG4-RD, many with recurrent disease, and counted only adjudicated, treated flares. The model counts any return of pancreatic or bile-duct inflammation above 0.5. The inebilizumab arm passes (2.8 % against 10 %) but sits at the bottom of its band.
2. **Carruthers 2015 complete remission: 81.7 % against 47 %.** Their complete remission was an IgG4-RD Responder Index of 0 across all organs in multi-organ IgG4-RD. This model has the pancreas and bile duct only, so organ involvement elsewhere and residual fibrotic lesions cannot keep the index above 0. The overall response (98.6 % vs 97 %) and the IgG4 fall pass.
3. **The maintenance arm sits low.** Relapse on 5 mg maintenance is 16.7 % against 23.3 % (band 10–37), and the maintenance/cessation ratio (0.30) is at the low end of its band. The model has no non-adherence, intercurrent triggers or dose reductions to 2.5 mg.
4. **No spontaneous remission.** Kamisawa 2009 reported remission in 74 % of patients not given steroids, mostly mild disease, some after biliary drainage or surgery. The bistable T-cell module keeps active disease active without treatment. Kamisawa's untreated arm is therefore not used, and the "no spontaneous remission" falsifier holds only by construction.
5. The relapse parameters (TH median 0.2, reseeding KMS, GC50) are fitted to Masamune 2017. The B-cell dependence WB = 0.8 and the memory-depletion rate are fitted to Majumder 2018, and the IgG4-SC link to drive is an assumption chosen to reproduce the direction in Hart 2013. These are not measured quantities.
6. Oral drugs are given as daily-average input in the disease simulations. The PK tab shows once-daily profiles.
7. Type 2 AIP, other IgG4-RD organs (salivary glands, retroperitoneum, kidney), pancreatic stones, cancer, steroid toxicity other than hyperglycaemia, infections on B-cell depletion, biliary stenting and surgery appear on the map only. Fibrosis at diagnosis is sampled, not grown from disease onset.

---

## 6. Files

| File | Content |
|---|---|
| `aip_mrgsolve_model.R` | v2 model, regimens, virtual population, trials, scenarios and `aip_validate()`; `Rscript aip_mrgsolve_model.R` reruns everything (~25 s) |
| `aip_calibration.csv` | 56 checks with model value, accepted range, type and source |
| `aip_scenarios.csv` | 10 reference-patient scenarios over 3 years |
| `aip_validation_output.txt` | console output of the validation run |
| `aip_shiny_app.R` | dashboard (9 tabs) |
| `aip_qsp_model.dot/.svg/.png` | mechanistic map v2 |
| `aip_references.md` | 46 verified references |
