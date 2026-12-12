# Autoimmune haemolytic anaemia (AIHA) QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-12 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.42, PubMed E-utilities |
| Model version | v1.0 (2026-06; 27 compartments, did not compile) → **v2.0** (33 ODE states, time in days; rebuilt) |
| Verdict | **FAIL → PASS (v2).** v1 could not be compiled. Patched until it ran, its untreated warm-AIHA patient fell from Hb 7.0 to 2.4 g/dL in 90 days, and its cold agglutinin disease arm reached **negative** Hb (−8.4 g/dL at 6 months, −39.8 at 1 year) and negative LDH. v2 passes **65/67** structural, PK, physiology, cohort and falsifier checks; both misses are recorded in §5. Shiny: 50/50 renders under 4 input sets plus the scenario tab, all 9 tabs viewed in Chromium with no errors. References: 46/46 PMIDs verified (v1: 8/76). |

---

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `Rscript aiha_mrgsolve_model.R` on v1, patched until it ran. | `mcode()` stopped on `$NMEXT` (needs a NONMEM run). Removing it and `$PLUGIN nm-vars`, the model called an undefined `SUTI_Emax_eff()` and an undeclared `SUTI_C1s_inh_val`. Next: all 27 compartments were declared in both `$CMT` and `$INIT`, a `CAPTURE` statement sat inside `$TABLE` C++ code, and 6 compartments were listed in `$CAPTURE`. All IV regimens (rituximab, sutimlimab, IVIG) used `rate = -2` with no modelled duration, so every scenario containing them crashed. |
| ODEs | Patched v1 run untreated for 1 year. | **No steady state, no bounds.** Warm: Hb 7.0 → 5.0 (day 30) → 2.4 g/dL (day 90), EPO 3,011 mIU/mL, LDH 5,295 U/L, anti-RBC IgG 8 → 7,303 AU (×900), because plasma-cell differentiation had no antigen or tolerance term. CAD: Hb −8.4 g/dL at 6 months and −39.8 at 1 year, LDH −22,441 U/L. The opsonisation and haemolysis rates were computed in `$MAIN` from the initial state, so they did not follow the states during integration. |
| Units | Read against the cited sources. | Hb = RBC × 0.002 with RBC in "×10³/µL", so a normal RBC count of 5,000 gave Hb 10 g/dL and Hb 14 needed 7,000 (7×10⁶/µL). Prednisolone 70 mg gave Cmax 4.8 mg/L (V 45 L, no first-pass or protein binding; observed ~0.5–1 mg/L). C1s, rituximab and sutimlimab were in "nM" while doses were in mg. |
| Science | Compared v1 claims with its own code. | Prednisolone 1 mg/kg did not rescue the warm patient (Hb 5.8 at day 28 vs 7.0 at baseline). The `CR_Day90` column of the summary table ("55 %", "68 %", "51 % (CAD)" …) was typed in, not computed. Sutimlimab inhibited C1s with an IC50 in nM unrelated to the published IC90. There was no splenectomy, no transfusion, no relapse, no virtual population and no calibration run. |
| Calibration | v2: 67 checks in `aiha_validate()` → `aiha_calibration.csv`. | **65/67 pass**: 5/5 structural, 16/16 fitted, 39/41 held-out, 5/5 falsifiers. |
| Shiny | All 12 patient-level outputs forced under 4 input sets (warm with steroids; warm with every warm-AIHA option; CAD + sutimlimab; CAD + BR over 2 years) and the scenario tab in `testServer`; then the app was launched and all 9 tabs opened in Chromium. | v1 needed shinydashboard, plotly and DT and compiled the non-compiling model. v2 sources the model file and uses base shiny + ggplot2: **50/50 renders, 0 output errors, 0 page errors**. |
| Map | Re-drawn to match the v2 equations (the old map had 219 nodes describing v1 compartments, many with no counterpart in any equation). | **114 nodes, 9 clusters, 160 edges**; tee arrowheads for inhibition/removal, dashed grey for context not in the equations, double borders on all 33 ODE states (checked against `$CMT`). |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | v1: **8/76** correct. Most had wrong digits pointing at unrelated papers (a QSP model-qualification paper linked to a gallium-68 lung-imaging pilot; a calcium-homeostasis model linked to a study of human stance). Rebuilt from PubMed: **46/46 correct**. |

---

## 2. Defects found in v1

1. Not compilable: `$NMEXT`, `nm-vars`, undefined function and variable, compartments in `$CMT` + `$INIT` and in `$CAPTURE`, `CAPTURE` inside C++; every IV dose `rate = -2` without a duration.
2. No steady state. Warm haemolysis ran away (Hb 2.4 g/dL in 90 days) and the CAD arm went negative, with haemolysis rates frozen at their initial values in `$MAIN`.
3. Hb scale wrong by ~40 % (Hb 10 at a normal red-cell count).
4. Steroids did not work in warm AIHA, which contradicts every cohort (≈ 80–87 % initial response).
5. Calibration table values were typed in, not simulated.
6. 68 of 76 PubMed links were wrong.

---

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Time and units | Days. Red cells in 10¹²/L, Hb = 2.95 × (reticulocytes + R1–R4) g/dL; drugs in mg and mg/L; IgG in g. | — |
| Erythropoiesis | Hb → EPO feedback (log-linear, t½ 8 h; EPR < 1 = inadequate EPO); EPO-driven marrow output up to 8× normal scaled by marrow capacity MC, and **below** normal when Hb exceeds the patient's normal; 5-day marrow transit (P1–P2), 1-day circulating reticulocytes, four age classes giving a gamma-distributed ~115-day lifespan. The healthy state is an exact fixed point. | Krzyzanski 2007; Perez-Ruixo 2005; Fattizzo 2024 |
| Warm autoimmunity | CD20⁺ naive pool → autoreactive B cells with autocatalytic, thresholded expansion (bistable: a tolerant and a disease state) → plasmablasts (t½ 4 d) and long-lived plasma cells (t½ ~280 d) → anti-RBC IgG (t½ 21 d, FcRn). Deep enough suppression flips a patient back to tolerance. Relapse after rituximab depends on the threshold relative to de novo seeding. | Birgens 2013; Michel 2017; Dierickx 2015 |
| Warm haemolysis | Splenic FcγR clearance as a Hill function of IgG opsonisation (n = 2), 95 % extravascular. Steroids lower FcγR clearance (fast) and B-cell expansion/plasmablast output (slow); R406 inhibits Syk; IVIG blocks FcγR and speeds IgG catabolism through FcRn saturation; splenectomy leaves 45 % (hepatic) clearance. | Majeed 2001; Baluom 2013; Koleba 2006; Junghans 1996 |
| CAD | Clonal CD20⁺ cells (logistic regrowth) and CD20-dim secreting cells (t½ 14 d) make IgM cold agglutinin (t½ 5 d). Complement-mediated clearance is a steep function (n = 3) of cold agglutinin × classical-pathway activity × cold exposure; 85 % hepatic C3b clearance, 15 % intravascular. C4 is consumed. Steroids and splenectomy do not touch this pathway. | Berentsen 2006, 2021; Ulvestad 1999; Shi 2014 |
| Biomarkers | Unconjugated bilirubin (20 % non-erythroid haem), LDH (extravascular haemolysis releases 25 % as much LDH as intravascular), haptoglobin (saturable consumption by free Hb), C4, reticulocytes, DAT strength. | Jäger 2020; Hill 2017 |
| Drugs | Prednisone taper (1 mg/kg × 3 wk → stop at ~6 months) through a genomic effect compartment; rituximab 2-cmt (375 mg/m² ×4, 1 g ×2, 100 mg ×4); sutimlimab 2-cmt, linear + target-mediated clearance, Hill 2.4 / IC90 15.5 mg/L on classical-pathway activity; fostamatinib → R406 (t½ 15 h); IVIG into total IgG; bendamustine (log-kill on the CAD clone); epoetin alfa s.c.; splenectomy switch; transfusion into age class 2. | Rose 1981; Ng 2005; Bartko 2018; Frank 2023; Baluom 2013; Ramakrishnan 2004 |
| Populations | wAIHA n = 400 (341 with Hb < 10 at diagnosis): drive, threshold, long-lived plasma-cell share, antibody potency, splenic capacity, steroid sensitivity, normal Hb; 30 % with inadequate marrow/EPO response. CAD n = 500 (≈ 360 with Hb ≤ 10): haemolytic capacity, agglutinin threshold, rituximab sensitivity of the clone, secreting-cell share, regrowth rate, normal Hb. Untreated states come from a 4,000-day burn-in. | — |

---

## 4. Key v2 results (full table: `aiha_calibration.csv`)

| Target | Source | Published | Model |
|---|---|---|---|
| Steroid initial response | Roumier 2014 | 87 % | 83 % within 8 wk |
| Prednisone alone, response at 12 mo | Birgens 2013 / Michel 2017 | 36 % / 31 % | 28 % |
| Prednisone + rituximab, response at 12 mo | Birgens 2013 / Michel 2017 | 75 % / 75 % (47.6–92.7) | 89 % |
| Still in remission at 36 mo (responders) | Birgens 2013 | ~70 % vs ~45 % | 70 % vs 45 % |
| CR at 2 years, rituximab vs placebo | Michel 2017 | 63 % vs 19 % | 62 % vs 24 % |
| Relapsed: rituximab ORR / CR | Reynaud 2015 | 79 % (60–90) / 42 % (27–58) | 62 % / 45 % |
| Relapsed: fostamatinib durable response | Kuter 2024; Kuter 2022 | 35.6 %; 46 % | 44 % (placebo 7 %) |
| Relapsed: IVIG | Flores 1993 | 39.7 % | 32 % |
| Relapsed: splenectomy | Dierickx 2015 | ~70 % | 64 % |
| Epoetin, inadequate marrow: Hb rise 15 d / 1 mo | Fattizzo 2024 | +1.4 / +2.4 | +1.8 / +3.4 |
| Sutimlimab: Hb rise at treatment assessment | Röth 2021 | +2.6 | +3.0 |
| Sutimlimab: Hb at week 3; bilirubin at week 1; C4 | Röth 2021, 2022 | > 11; normal; normalised | 11.8; 0.27 mg/dL; 0.25 g/L |
| Sutimlimab: CP activity week 1; 9 wk after stopping | Röth 2022, 2024 | 2.3 %; reversed | 0.001 %; 55 % |
| CAD rituximab: ORR / time / Hb gain / duration | Berentsen 2004 | 54 % / 1.5 mo / +4.0 / 11 mo | 48 % / 2.3 mo / +3.4 / 12.4 mo |
| CAD bendamustine-rituximab: ORR / CR / Hb gain | Berentsen 2017 | 71 % / 40 % / +3.7 | 65 % / 25 % / +2.6 |
| Falsifiers | | steroids, splenectomy ineffective in CAD; rituximab slow in wAIHA; transfused cells destroyed; sutimlimab inert in IgG-only wAIHA | all hold |

PK checks: prednisolone t½ 3.2 h; rituximab 1 g ×2 Cmax 328 mg/L, t½ 20.5 d, B cells 0.4 % at day 14, repopulation at 9.6 months; R406 t½ 15.2 h, steady state by day 4; IVIG 2 g/kg peak IgG 27.6 g/L.

---

## 5. Misses and limitations

1. **CADENZA composite response 93 % vs 73 % (miss).** The model counts Hb rise ≥ 1.5 g/dL only. The trial endpoint also failed patients who were transfused, took prohibited therapy or stopped (3/22 stopped for adverse events), and the model has no such processes. Every simulated patient whose normal Hb is more than 1.5 g/dL above baseline reaches the threshold once complement is blocked.
2. **Bendamustine-rituximab complete response 25 % vs 40 % (miss, just below the 25–55 % band).** CR requires Hb ≥ 12 g/dL. To reproduce the sutimlimab plateau (~11.5–12 g/dL), the CAD population's normal Hb is set to 11.8 g/dL on average (elderly patients, marrow infiltration). That caps how many can reach 12. The two targets pull against each other, so neither was forced.
3. Rituximab-plus-prednisone response at 12 months is 89 % vs 75 % in both trials, at the upper edge of the accepted band. The model has no infusion reactions, deaths (6 placebo deaths in RAIHA) or loss to follow-up.
4. The prednisone-alone and prednisone-plus-rituximab arms are one simulation each, compared with both Birgens 2013 (fitted) and Michel 2017. The Michel checks are therefore not independent of the fit. The Michel steroid schedule (2 weeks at full dose) is used only for the 1 g ×2 arm.
5. The CADENZA placebo arm improves by 0 %, against 15 % in the trial. The model has no spontaneous fluctuation, seasonal cold exposure or regression to the mean. Cold exposure and febrile exacerbation exist only as a `COLD` multiplier.
6. Sutimlimab PK: the linear and target-mediated clearance values (CL 0.25 L/d, Vmax 80 mg/d, Km 40 mg/L) are assumptions. They were chosen so that classical-pathway inhibition persists through q2w dosing and reverses within the 9-week washout, as reported. The published population-PK estimates (Frank 2023) were not available in the abstract.
7. Mixed AIHA, warm IgM, DAT-negative AIHA, Evans syndrome, thrombosis and infection risk are in the map only. Secondary AIHA (CLL, SLE) is represented only through the drive parameter.

---

## 6. Files

| File | Content |
|---|---|
| `aiha_mrgsolve_model.R` | v2 model, regimens, virtual populations, trials, scenarios and `aiha_validate()`; `Rscript aiha_mrgsolve_model.R` reruns everything (~2 min) |
| `aiha_calibration.csv` | 67 checks with model value, accepted range, type and source |
| `aiha_scenarios.csv` | 15 reference-patient scenarios (Hb, bilirubin, LDH, reticulocytes over 2 years) |
| `aiha_validation_output.txt` | console output of the validation run |
| `aiha_shiny_app.R` | dashboard (9 tabs) |
| `aiha_qsp_model.dot/.svg/.png` | mechanistic map v2 |
| `aiha_references.md` | 46 verified references |
