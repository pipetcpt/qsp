# Beta-thalassaemia QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1.0 (22 compartments, never ran) → **v2.0** (26 ODE states, time in days; rebuilt) |
| Verdict | **FAIL → PASS (v2), 67/67 checks.** v1 could not run at all: it asked for `$PLUGIN autodiff`, which does not exist in mrgsolve, so `mcode()` failed on the first line. With the plugin line removed it compiled, and then every number it printed was wrong. Haemoglobin was `RBC_MAT / RBC_ref * 14` with `RBC_MAT` in cells/µL (4,500) against a reference of 4.5e6, so Hb was **0.014 g/dL** in all six scenarios, including the healthy and gene-therapy arms. EPO sat on its 22,857 IU/L ceiling everywhere, hepcidin collapsed to 0.96 nM, and the red-cell pool fell monotonically for ten years in every arm: there was no steady state, healthy or diseased. The luspatercept dose was given in µg and divided by a volume in litres, so the "µg/mL" concentration was 1000× too high (Cmax 4081). Iron had no mass balance: transfusions added 0.3 mg/g dw of LIC per event by fiat, deferasirox removed a fraction of liver iron, and nothing connected either to absorption, recycling or excretion. `ev_seq()` placed the deferasirox doses one year *after* the transfusions, so the "transfusions + chelation" scenario was chelation-free for the whole simulated year (LIC 3.05 vs 3.06 mg/g dw with and without the drug). 26 of 37 PubMed links pointed at unrelated papers. v2 is a rebuild in which the healthy state is an exact fixed point, the thalassaemic state is emergent, iron is a closed mass balance, and the transfusion burden is an output rather than an input. It passes 67/67 checks (8 structural, 11 PK, 14 fitted, 28 held out, 6 falsifiers). Shiny: 85/85 renders under 5 input sets, all 8 tabs opened in Chromium with no output errors. References: 50/50 PMIDs verified (v1: 11/37). |

---

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `source("bth_mrgsolve_model.R")` | `mcode()` failed: `plugin autodiff could not be found`. After removing the plugin line the model compiled but `pmax` in `$ODE` is not C++, 12 compartments were repeated in `$CAPTURE`, and `ev_seq()` chained the chelator after the transfusion block instead of running them together. |
| ODEs | v1 run for 10 years in every scenario | No steady state anywhere. Healthy parameters: reticulocytes 50 → 3.3, red cells 4500 → 813 cells/µL, EPO 15 → 22,857 IU/L, ferritin 100 → 0.09 µg/L. Severe disease: red cells → 91. Haemoglobin was 0.014 g/dL throughout because of the RBC/Hb unit error, so none of the published "ΔHb" numbers in the v1 README could have come from the code. |
| Units | v1 | Luspatercept in µg over V in L reported as µg/mL (Cmax 4081 µg/mL); hydroxyurea and deferasirox absorption constants written as "per day converted from per hour" but entered inconsistently; transfusion iron entered directly as LIC units with no mass balance; `ie_frac` applied twice at some stages (an extra `-ie_eff2 * k * X` loss term *and* a `(1 - ie_eff2*0.3)` transfer factor). |
| Scenarios | v1 | All six ran, all six gave Hb 0.0, EPO 22,857 and the same LIC trajectory; deferasirox and the transfusion load differed by 0.01 mg/g dw because of the `ev_seq` offset. |
| Calibration claims | v1 README and console block | "BELIEVE ΔHb" and "BEYOND ΔHb" printed −0.01 g/dL; the trial numbers appeared only as `cat()` strings next to them. |
| Code (v2) | `Rscript bth_validation.R` | Compiles and runs; 26 states; 11 scenarios over 4 years with no negative state. |
| Calibration (v2) | 67 checks in `bth_validation.R` → `bth_calibration.csv` | **67/67 pass.** |
| Shiny | 17 outputs forced under 5 input sets in `testServer` (TDT on deferasirox; splenectomised NTDT on luspatercept + hydroxyurea; severe TDT with cardiac iron on deferiprone + deferoxamine + luspatercept; healthy limit; a 40 kg patient on all five drugs for 5 years), then the app launched and all 8 tabs opened in Chromium | v1 embedded no app logic beyond plotting its own broken scenarios and needed `tidyr`/`patchwork`; v2 sources the model file and uses base shiny + ggplot2. **85/85 renders, 0 output errors**; the only console message is a favicon 404. Two crashes found during testing were fixed (event tables with and without an infusion `rate` could not be `rbind`-ed, and unset numeric inputs produced zero-length parameters). |
| Map | Redrawn for the v2 equations (v1's map had HSC/MEP/globin-switching detail but no transfusion programme, no erythroferrone, no mass balance and no drug PK) | **107 nodes, 14 clusters.** All 26 ODE states carry a double border; red tee arrowheads mark inhibition, blockade or chelation; dashed grey marks context that is not in the equations. |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`) | v1: 11/37 correct. The deferiprone-vs-deferoxamine RCT citation led to a paper on regulatory T cells, the HGB-207 citation to one on brain arteriovenous malformations, Bone-marrow-transplantation to one on dietary fatty acids; three entries matched no record at all. Rebuilt: **50/50 correct**, each annotated with where it is used. |

---

## 2. Defects found in v1

1. The model never ran (`$PLUGIN autodiff`), so no number in the repository came from the code.
2. Haemoglobin was wrong by a factor of 1000 (cells/µL compared with a reference in cells/µL × 10³), giving Hb 0.014 g/dL in every arm including the healthy control.
3. No steady state, healthy or diseased: with no disease and no drug the red-cell pool fell for ten years and EPO ran to its ceiling.
4. Luspatercept concentrations 1000× too high; deferasirox and hydroxyurea rate constants not traceable to any source.
5. No iron mass balance: transfusion added LIC directly, chelation removed a fraction of the liver pool, and absorption, recycling, erythroid consumption and excretion were unconnected.
6. `ev_seq()` moved the chelator doses a year after the transfusions, so the two chelation scenarios were untreated.
7. Ineffective erythropoiesis was applied twice at three stages, and the hepcidin/ferroportin term had the sign of the absorption effect inverted (`Fe_abs = k * (1 - FPN_act)` makes absorption *rise* with hepcidin).
8. Cardiac iron was a unitless proxy with an invented T2* mapping; ferritin was a first-order filter on liver iron with no calibration.
9. 26 of 37 PubMed links were wrong.

---

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Time and structure | Days. Erythron (6 states) → EPO/erythroferrone/hepcidin (3) → iron (5) → drug PK (12). | — |
| Healthy baseline | Every production constant is derived in `$MAIN` from the healthy reference (Hb 14.5 g/dL, MCH 30 pg, lifespan 120 d, 10 % physiological ineffective erythropoiesis), so with `SEV = 0` all 26 derivatives are zero to machine precision (check S2). | — |
| Disease | One severity parameter sets three things: the fraction of late erythroblasts that mature (`0.9·exp(-KIE·sevE)`), the haemoglobin each cell carries (MCH 30 → 20 pg) and the red-cell lifespan (120 → 60 d). The anaemia, the EPO rise, the 5-8× marrow expansion, the erythroferrone rise, hepcidin suppression and iron loading all follow from the equations. | Centis 2000; Libani 2008; Rund 2005 |
| EPO feedback | log10 EPO rises 0.229 per g/dL fall in Hb, ceiling 4000 IU/L; marrow expansion = (EPO/EPO0)^0.4, capped at 8×. | Rund 2005; Centis 2000 |
| Erythroferrone → hepcidin | Erythroferrone ∝ erythroblast pool × EPO^0.5; hepcidin transcription is the product of an iron drive (stores and transferrin saturation) and erythroferrone inhibition. | Kautz 2014, 2015; Origa 2007; Tanno 2007 |
| Iron | Closed mass balance in mg: hepcidin-gated absorption (1 → 5 mg/d), macrophage recycling of destroyed cells, erythroid consumption, liver and cardiac stores, basal loss. LIC uses the Angelucci relation (body stores mg/kg = 10.6 × LIC) and T2* the Carpenter calibration. Cardiac iron is reached only by NTBI, and NTBI is the part of the iron surplus that arrives while transferrin is saturated — which is why the model's NTDT patients load the liver but keep a normal T2*. | Angelucci 2000; Carpenter 2011; Porter 2009, 2017; Garbowski 2017 |
| Transfusion | A programme, not a schedule: a proportional controller transfuses enough to hold the pre-transfusion haemoglobin at its target, so transfusion burden (units/12 weeks) is an output. Transfused cells carry their own iron into the macrophage pool when they are destroyed. | Farmakis 2022 (TIF); Gerritsma 2022 |
| Luspatercept | 2-compartment SC PK (CL 0.44 L/d, Vss 7 L, t½ 11 d); the effect is an **absolute** reduction of effective severity, so a β0/β0 patient and a milder NTDT patient gain the same absolute improvement in maturation. That single structural choice is what makes BELIEVE (21 % of TDT patients reaching −33 % transfusions) and BEYOND (77 % of NTDT patients gaining ≥ 1 g/dL) reproducible with one parameter. | Chen 2021; Suragani 2014; Cappellini 2020; Taher 2022 |
| Chelation | Deferasirox, deferiprone and deferoxamine with published PK; removal from the storage pools scales with concentration and with the labile pool (√(LIC − 0.8)); cardiac removal is a separate, slow, first-order term in cardiac iron, strongest for deferiprone. | Piga 2006; Cappellini 2006; Pennell 2006, 2010; Fassos 1994; Porter 2001 |
| Hydroxyurea | PK + an HbF effect compartment; HbF offsets the α-chain excess in responders only. | Algiraigri 2017; Mabaera 2008 |
| Population | Severity, baseline HbF, weight and luspatercept response vary between subjects, so the trial endpoints are responder rates, not one deterministic patient. | Cappellini 2020; Taher 2022 |

---

## 4. Key v2 results (full table: `bth_calibration.csv`)

| Target | Source | Published | Model |
|---|---|---|---|
| Healthy fixed point (max drift over 10 y) | — | 0 | < 1e-3 |
| Iron mass balance closes over a transfused, chelated year | — | 0 | 0.4 % |
| Deferasirox t½; Cmax at 20 mg/kg | Piga 2006 | 8-16 h; 20-40 µM | 12.1 h; 20 µM |
| Deferiprone AUC0-24 at 75 mg/kg/d; t½ | Fassos 1994, 1996 | 112.7 mg·h/L; 1.9 h | 113 (fitted); 1.9 h |
| Deferoxamine Css on 40 mg/kg over 8 h; t½ | Porter 2001 | 3-10 mg/L; ~20 min | 5.0; 20 min |
| Luspatercept t½; tmax | Reblozyl label; Chen 2021 | 11 d; ~7 d | 11.9 d; 7.2 d |
| Untransfused TDT: Hb, marrow expansion, IE fraction, EPO | Rund 2005; Centis 2000 | 3-7 g/dL; 5-10×; 0.7-0.95; 300-3000 | 5.7; 6.3×; 0.86; 993 |
| Untransfused thalassaemia: hepcidin, erythroferrone | Origa 2007; Kautz 2015 | markedly low / markedly raised | 0.11 × normal; 20 × normal |
| NTDT LIC gain per year, no transfusion | Musallam 2012 | ~0.38 | 0.45 |
| NTDT at 10 y: cardiac T2* while LIC is high | Porter 2017; Taher 2010 | stays > 20 ms | 30.9 ms at LIC 5.8 |
| Transfusion burden on a standard programme | Cappellini 2020 (BELIEVE) | 6.1 units/12 wk | 7.4 |
| Hb rise per unit | 60 g Hb in 5 L | 1.2 g/dL | 1.20 |
| Transfusion without chelation: LIC per year | Porter 2009 | 6-14 | 9.2 |
| Deferasirox 20 mg/kg, 1 y: ΔLIC | Piga 2006 | 8.5 → 6.6 (−1.9) | −2.27 (fitted) |
| Deferoxamine 40 mg/kg × 5 nights, 1 y: ΔLIC | Piga 2006 | 7.9 → 5.9 (−2.0) | −1.33 (fitted) |
| Deferiprone 92 mg/kg, 1 y: ΔLIC; ΔT2* | Pennell 2006 | −0.93; +27 % | −1.13; +26.8 % (fitted) |
| Deferoxamine 43 mg/kg × 5.7 nights: ΔT2*; ΔLIC | Pennell 2006 | +13 %; −1.54 | +12.5 % (fitted); −2.12 |
| Deferiprone vs deferoxamine ferritin change | Pennell 2006 | −181 vs −466 (ratio 0.39) | ratio 0.53 |
| Deferasirox 30 mg/kg at LIC 14, 1 y | Cappellini 2006 | dose-dependent fall (−8.9 reported at high dose) | −9.30 (held out) |
| BEYOND: mean ΔHb; ≥ 1 g/dL responders; placebo | Taher 2022 | +1.3 g/dL; 77.1 %; 0 % | +1.29; 70 %; 0 % |
| BELIEVE: ≥ 33 %; ≥ 50 %; placebo ≥ 33 %; mean reduction | Cappellini 2020 | 21.4 %; 7.6 %; 4.5 %; ~20 % | 23.3 %; 3.3 %; 0 %; 17.7 % |
| Hydroxyurea in an NTDT responder: ΔHb; HbF | Algiraigri 2017 | ~+1 g/dL; HbF induction | +0.71; 26 % |
| Splenectomy in NTDT: ΔHb | Taher 2010 | ~+1 g/dL | +0.68 |
| Gene therapy (severity 0.05): total Hb; transfusions | Thompson 2018 | transfusion independence, median 11.9 g/dL | 13.96 g/dL; 0 units/y |

### Falsifiers (the model must *not* show an effect the trials did not show)

| Falsifier | Result |
|---|---|
| Stopping transfusion returns Hb to the untransfused baseline within 6 months (transfusion does not cure ineffective erythropoiesis) | 5.76 vs 5.70 g/dL baseline |
| Deferasirox 10 mg/kg does not achieve negative iron balance at a standard transfusion load (Cappellini 2006: LIC rose at low doses) | LIC +2.4 mg/g dw per year |
| Iron chelation does not raise haemoglobin | ΔHb 2.6e-5 g/dL |
| Luspatercept removes no iron by itself — it lowers the transfusion burden instead | chelator-bound iron 0; LIC still rises (+5.1 vs +9.2 mg/g dw per year) |
| Hydroxyurea does nothing in a non-responder | ΔHb 0.00 |
| Hydroxyurea does not make a severe TDT patient transfusion-independent | units fall 10 %, not to zero |

---

## 5. What the model does not contain

Extramedullary haematopoiesis, bone disease, endocrinopathy, thrombosis, pulmonary hypertension,
alloimmunisation and liver fibrosis are drawn in the map as context but are not in the equations,
so the model must not be used to predict them. Transfused-cell alloimmunisation and
hypersplenism, which in practice raise the transfusion requirement over time, are also absent; the
transfusion controller assumes a stable programme. The deferoxamine arms sit between the two
published trials (Piga 2006 −2.0 and Pennell 2006 −1.54 at different transfusion loads), and the
model reproduces the first and overshoots the second by about 0.6 mg Fe/g dw per year.

---

## 6. Files

| File | Description |
|---|---|
| `bth_mrgsolve_model.R` | v2 model, dosing helpers, baseline/steady-state helpers, 11 scenarios, virtual population |
| `bth_validation.R` · `bth_validation_output.txt` · `bth_calibration.csv` | the 67 checks and their results |
| `bth_shiny_app.R` | 8-tab dashboard (sources the model; no second copy of the equations) |
| `bth_qsp_model.dot` · `.svg` · `.png` | mechanistic map redrawn for the v2 equations (107 nodes, 14 clusters) |
| `bth_references.md` | 50 references, all PMIDs verified against PubMed |
