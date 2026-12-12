# APS-1 / APECED QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-12 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.42, PubMed E-utilities |
| Model version | v1.0 (2026-06; 23 compartments, never ran) → **v2.0** (44 ODE states, time in days from birth; rebuilt) |
| Verdict | **FAIL → PASS (v2).** v1 could not be parsed, compiled or run. Patched until it ran, its healthy starting state collapsed within 7 days (calcium 9.4 → 3.2 mg/dL, glucose 90 → 22 mg/dL, free T4 1.2 → 17 ng/dL) and no gland was ever damaged in any of its 7 arms over 5 years. v2 passes **65/65** checks: 4 structural, 10 fitted, 32 held-out, 4 revised (failed first, led to a model change), 8 PK and 7 falsifiers. Shiny: 72/72 renders under 5 input sets (plus all 7 PK drugs, scenario and calibration tabs); all 9 tabs viewed in Chromium with no output errors. References: 44/44 PMIDs verified (v1: 26/60). |

---

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `Rscript aps_mrgsolve_model.R` on v1, patched until it ran. | R parse error first: the model was a single-quoted string and `// Adrenal parameters (Addison's ...` closed it. After removing the apostrophes, `mcode()` failed because all 23 compartments were declared in both `$CMT` and `$INIT`. After that, the scenario loop crashed: `sc$AIRE_sev` does not exist (the field is `AIRE_mut_sev`), so `param()` got `NULL`. Every dose used `rate = -2` without a modelled duration. With all four patched, the 7 scenarios ran. |
| ODEs | Patched v1 run for 5 years. | **No steady state and no disease.** The initial values were not a steady state of the equations: by day 7 calcium was 3.2 mg/dL, PTH 15 pg/mL, glucose 22 mg/dL, insulin 968 pmol/L and free T4 17 ng/dL (thyrotoxic), and they stayed there. Autoreactive T cells fell from 2.0 to 0.23 cells/µL and autoantibodies decayed, so adrenal, parathyroid and thyroid function stayed at 100 % in every arm, including "natural history, severe AIRE mutation". Gland attack was written as Ab × T-cell product with rate constants that could never matter. Cortisol settled at 7.5 µg/dL because `ACTH_drive = 1.5` was multiplied into a fixed production. Treatment arms differed only in drug levels: cyclosporine 1,500 ng/mL and abatacept 1,280 µg/mL (both several-fold above clinical levels). |
| Units / pharmacology | Read against the code. | Hydrocortisone went into its own compartment and was added on top of endogenous cortisol, with no ACTH feedback. Calcium input was in mg/dL/day with no gut, bone or kidney. Insulin clearance of 0.1/day gives a half-life of 7 days (real: minutes). Rituximab was given as `375 × 1.7` mg into a compartment in µg/mL. Tofacitinib, cyclosporine and abatacept are not used in APS-1; ruxolitinib (Oikonomou 2024), PTH replacement and antifungals were missing. |
| Calibration | v2: 65 checks in `aps_validate()` → `aps_calibration.csv`. | **65/65 pass.** |
| Shiny | All 12 patient-level outputs forced under 5 input sets (standard care; severe patient on palopegteriparatide with ruxolitinib from age 8; rhPTH with fluconazole and rituximab; untreated mild patient without IL-22 antibodies; AIRE-sufficient control), the PK plot for all 7 drugs, and the scenario and calibration tabs in `testServer`. The app was then launched and all 9 tabs opened in Chromium, with both action buttons pressed. | v1 embedded its own copy of the equations (same duplicate `$CMT`/`$INIT`, so it could not compile) and needed shinydashboard, plotly and DT. v2 sources the model file and uses base shiny + ggplot2. **72/72 renders**; 0 output errors in the browser; the one console 404 is the missing favicon. |
| Map | Redrawn to match the v2 equations. The old map (11 clusters, 230 edges) showed Tregs, IL-12/23, NF-κB, cyclosporine, abatacept and tofacitinib that were in no equation. | **118 nodes, 11 clusters, 158 edges.** Tee arrowheads mark inhibition or removal, dashed grey marks context that is not in the equations, and all 44 ODE states have double borders (checked against `$INIT` with a script). |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | v1: **26/60** correct. Wrong PMIDs pointed at, among others, chickpea growth habit, tubulin rigidity, purple pens in prescribing, gadolinium contrast reactions and a nurse-midwife award; the Ahonen 1990 and Husebye 2018 PMIDs were wrong, and the APECED gene paper was cited under the wrong title. Rebuilt: **44/44 correct**, each annotated with where it is used. |

---

## 2. Defects found in v1

1. Did not parse (apostrophe inside the single-quoted model string), did not compile (duplicate `$CMT`/`$INIT`), crashed on a non-existent field (`sc$AIRE_sev`), and used `rate = -2` without durations.
2. The initial state was not a steady state: calcium, glucose and free T4 jumped to lethal or thyrotoxic values within a week in every arm.
3. No gland was ever destroyed, so the model could not show the defining sequence of CMC → hypoparathyroidism → Addison disease.
4. Hydrocortisone did not enter the cortisol pool and had no effect on ACTH; calcium had no gut/bone/kidney fluxes; insulin half-life was 7 days.
5. Drugs not used in APS-1 (cyclosporine, abatacept, tofacitinib) at implausible concentrations; ruxolitinib, PTH replacement and antifungals absent.
6. No virtual population, no calibration run, and 34 of 60 PubMed links wrong or missing.

---

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Time and units | Days from birth to age 40 (or 60). Cortisol µg/dL (daily mean), ACTH pg/mL, renin ng/mL/h, PTH pg/mL, calcium and phosphate mg/dL, 1,25(OH)2D pg/mL, FT4 ng/dL, TSH mIU/L, HbA1c %. Glands, effector pools and Candida burden as fractions; autoantibodies as indices (positive > 10). | — |
| Autoimmunity | Escaped autoreactive clones (seed 1e-4 at birth) expand logistically at rate G0k · Gk · GEN · (1 − AIRE) · B-cell help · (1 − IRX), separately for adrenal cortex, parathyroid, beta cells, thyroid and the mucosal type-1 (IFN-γ) response. IFN-γ activity = E · (1 − IRX) destroys each gland. With AIRE = 1 nothing expands. | Anderson 2002; Oikonomou 2024 |
| Thyroid | Destruction is slow and most of the early hypofunction is inflammatory (output × (1 − 0.7 · activity)), with strong TSH compensation (6-fold maximum stimulation). This lets JAK inhibition restore recent thyroiditis. | Oikonomou 2024 |
| CMC | Candida grows when susceptibility = 0.05 + 0.65 · IFN-γ barrier damage (Hill n = 3) + 0.25 · IL-22 neutralisation exceeds 0.5. Fluconazole kills; CMC returns after stopping. | Break 2021; Kisand 2010; Puel 2010 |
| Autoantibodies | Markers driven by the effector pools with patient-specific propensities. NALP5 (intracellular) appears only after > 50 % chief-cell loss. GAD65 is driven 70 % by the mucosal response (intestinal dysfunction) and 30 % by the beta-cell response. Anti-IFN-ω and anti-IL-22 come mostly from long-lived plasma cells and survive rituximab. | Alimohammadi 2008; Söderbergh 2004; Meager 2006 |
| HPA axis | Cortisol production ∝ adrenal mass × ACTH/(ACTH + 60); clearance rises with concentration as CBG saturates (13.5 mg/day endogenous production at 9 µg/dL); ACTH set by cortisol feedback (cap 1,500 pg/mL). Aldosterone = adrenal mass × renin^0.7; renin falls with mineralocorticoid activity (aldosterone + fludrocortisone). Renin rises before ACTH as the cortex is lost. | Esteban 1991; Betterle 2002; Bornstein 2016 |
| Calcium | Gut absorption (8 % passive + calcitriol-dependent saturable active), net bone flux (falls below zero without PTH), urine calcium = filtered load × fractional excretion lowered by PTH and raised by calcium (CaSR). PTH secretion follows a steep CaSR curve × chief-cell mass. Phosphate rises and 1,25(OH)2D falls without PTH. | Peterson 2010; Brandi 2016 |
| Glucose | Insulin supply = 1.1 · BET/(BET + 0.1) + 0.5 · (injected U/kg)/0.6; glucose = 103 · (demand/supply)^1.3 (demand rises with cortisol); HbA1c relaxes with a 30-day half-life (ADAG). | Foster 2019 |
| Drugs | Hydrocortisone (ka 40/day, F 0.96, V 30 L), fludrocortisone, calcitriol + calcium, rhPTH(1-84) (SC F 0.53, absorption t½ 3 h), palopegteriparatide (60-h depot releasing PTH(1-34), 2.3× molar equivalence), levothyroxine, insulin, ruxolitinib (t½ ~ 3 h, IC50 30 ng/mL for IFN-γ signalling), fluconazole (t½ 30 h), rituximab (t½ 20 d). | Mah 2004; Mannstadt 2013; Khan 2023; Shi 2011; Debruyne 1993; Ng 2005 |
| Standard of care | Diagnosis latches (cortisol < 5 µg/dL, calcium < 8.4 mg/dL, TSH > 10 mIU/L, HbA1c ≥ 6.5 %, Candida burden > 0.5) start the matching replacement 15 minutes after diagnosis, ramped over one day so the solver never sees a hard switch. | — |
| Population | n = 500 from birth: shared severity GEN (lognormal sd 0.35) × organ-specific rates (sd 0.7–1.25), antibody propensities, 3 % IFN-ω non-producers and 9 % IL-22 non-producers. | Ahonen 1990; Perheentupa 2006; Bruserud 2016 |

---

## 4. Key v2 results (full table: `aps_calibration.csv`)

| Target | Source | Published | Model |
|---|---|---|---|
| Prevalence by age 40: CMC / hypoparathyroidism / adrenal insufficiency | Ahonen 1990; Bruserud 2016 | 77–100 % / 73–79 % / 63–72 % | 87.8 % / 85.4 % / 77.8 % (fitted) |
| Hypothyroidism / type 1 diabetes by 40 | Bruserud 2016 | 19 % / 8 % | 20.4 % / 18.6 % (fitted) |
| Median onset: CMC / hypoPT / PAI / hypothyroid / T1D | Bruserud 2016 | 7.5 / 9 / 13 / 22 / 33 y | 6.2 / 9.2 / 16.9 / 26.9 / 26.7 y (fitted) |
| First manifestation CMC / hypoPT / PAI | Perheentupa 2006 | 60 / 32 / 5 % | 54.0 / 32.2 / 12.2 % |
| ≥ 2 endocrine deficiencies by 40 | Ahonen 1990 | about half | 74.8 % |
| Anti-IFN-ω / anti-IL-22 positive | Bruserud 2016; Orlova 2017; Kisand 2010 | 94–99 % / 91 % | 97.2 % / 90.2 % |
| NALP5 in hypoPT / without hypoPT | Alimohammadi 2008 | 49 % / 0 % | 53.2 % / 5.5 % (revised) |
| 21-OH antibody OR for adrenal insufficiency | Söderbergh 2004 | 7.8 | 7.2 |
| GAD65 positive; GAD65 / T1D ratio | Bruserud 2016 | 42 %; 5.5 | 39.4 %; 2.1 |
| Untreated Addison: cortisol / ACTH / renin | Bornstein 2016 | < 5 / > 100 / raised | ~ 0 / 1,500 / 20× |
| Adrenal stages: renin first (40 % cortex), then ACTH (25 %) | Betterle 2002 | yes | yes |
| HC 10/5/5 mg: peak, tmax, daily mean | Mah 2004 | ~ 15–30 µg/dL, ~ 1 h | 22.5 µg/dL, 1 h, 111 % of healthy |
| Untreated hypoPT: calcium / phosphate | Brandi 2016 | low / high | 6.72 / 5.34 mg/dL |
| Conventional therapy: calcium / urine calcium / phosphate | Mitchell 2012 | 7.5–9.5 / 38 % > 300 mg / high | 8.83 / 271 mg/day / 5.74 |
| rhPTH(1-84) 100 µg with calcitriol and calcium halved | Mannstadt 2013 | Ca ≥ baseline, ≤ ULN | 10.1 mg/dL (meets) |
| Palopegteriparatide 18 µg without calcitriol | Khan 2023 | 8.3–10.6; urine Ca normalised | 9.08; 147 mg/day; phosphate 3.79 |
| Levothyroxine 1.6 µg/kg after thyroid loss: FT4 / TSH | Jonklaas 2014 | normal | 1.19 / 2.20 (revised) |
| Insulin 0.6 U/kg: HbA1c | Foster 2019 | 7.5–8 % | 8.06 % |
| Ruxolitinib 10 mg BID: CMC remission at 12 weeks | Oikonomou 2024 | all treated | 100 % (n = 413 with active CMC at age 25) |
| Ruxolitinib 15 mg BID: recent hypothyroidism, TSH normal off levothyroxine | Oikonomou 2024 (one patient) | yes | 50 % (3/6; revised) |
| Fluconazole: CMC cleared by week 4; recurs within 1 y of stopping | Perheentupa 2006; Rautemaa 2007 | yes; chronic recurrent | 100 %; 100 % |
| Falsifiers | | ruxolitinib cannot regrow a destroyed adrenal; rituximab lowers 21-OH antibody (−41 %) but not anti-IFN-ω (−15 %) and delays hypoPT by only 0.6 y; replacement does not change gland loss; untreated T1D HbA1c > 9 %; CMC does not stay in remission after ruxolitinib is stopped | all hold |

PK checks: hydrocortisone tmax 1 h; rhPTH(1-84) apparent t½ 3.25 h and peak 180 pg/mL; ruxolitinib t½ 3.5 h; fluconazole 3.3 mg/L at steady state on 100 mg/day; rituximab B cells 0.6 % at day 28 and back above 50 % at 12 months; endogenous cortisol production 13.5 mg/day.

Reference patient (all multipliers 1, AIRE null): CMC at 6.3 y, hypoparathyroidism at 11.0 y and adrenal insufficiency at 20.3 y; thyroid and beta cells are spared to age 40. Untreated, cortisol falls to zero and calcium to 6.72 mg/dL. On standard care, cortisol is 11.2 µg/dL, calcium 8.83 mg/dL with urine calcium 271 mg/day; switching hypoparathyroidism therapy to palopegteriparatide gives calcium 9.08 mg/dL with urine calcium 147 mg/day and phosphate 3.79 mg/dL. Ruxolitinib from age 6 (a hypothetical pre-emptive use, not studied) prevents CMC and adrenal insufficiency to age 40 and delays hypoparathyroidism to 18.9 y.

---

## 5. Revisions, misses and limitations

1. **Four checks are "revised", not held-out.** On the first full run, 5 checks failed. Two were bugs in my test code (overriding a named vector with `c()` kept the old value). The other failures changed the model: (a) NALP5 antibodies appeared in 27 % of patients without hypoparathyroidism, so NALP5 exposure now requires > 50 % chief-cell loss and hypoparathyroidism is diagnosed at calcium < 8.4 instead of < 7.8 mg/dL (H8); (b) levothyroxine 1.6 µg/kg left TSH at 8.7 mIU/L, so the T4-per-µg factor was raised to match ~ 85 µg/day absorbed production (H30, H31); (c) ruxolitinib never restored thyroid function because hypothyroidism was diagnosed only after most of the gland was gone, so thyroid hypofunction is now mostly inflammatory with stronger TSH compensation (H36, from one patient in Oikonomou 2024). These four are reported under type "revised".
2. **Adrenal insufficiency is late and too often first.** Median onset is 16.9 y against 13 y (Bruserud 2016; band 10–18), and it is the first manifestation in 12.2 % against 5 % (Perheentupa 2006; band 2–15). Narrowing the adrenal rate distribution to fix one worsens the other.
3. **Type 1 diabetes starts too early.** Median onset is 26.7 y against 33 y (Bruserud, n = 4; band 20–40), and the GAD65/T1D ratio (2.1) is at the low end of its band because T1D prevalence was fitted to the upper end of the 8–23 % range.
4. **Ruxolitinib checks are generous.** Oikonomou 2024 treated 5 patients with doses titrated from 5 mg BID to 10–20 mg BID. The model's IC50 for IFN-γ signalling (30 ng/mL) is an assumption chosen so that 10 mg BID gives remission; the population result (100 %) is a mechanism check, not a reproduction of a trial. Relapse after stopping ruxolitinib is a model prediction that has not been observed.
5. **Not modelled:** growth (all hormone levels and doses are adult), gonadal failure, hepatitis, enteritis, pneumonitis, alopecia and other non-endocrine components (map only), azole resistance, adrenal crises and mortality (Bruserud: median age at death 34 y), stress dosing, and cortisol's diurnal rhythm (daily means only; the PK tab shows discrete doses). REPLACE and PaTHway are checked against their response criteria in the reference patient, not as trials with a responder rate.
6. Expansion rates, gland destruction rates and antibody propensities are fitted or assumed; they are not measured quantities.

---

## 6. Files

| File | Content |
|---|---|
| `aps_mrgsolve_model.R` | v2 model, regimens, virtual population, scenarios and `aps_validate()`; `Rscript aps_mrgsolve_model.R` reruns everything (~ 18 s) |
| `aps_calibration.csv` | 65 checks with model value, accepted range, type and source |
| `aps_scenarios.csv` | 9 reference-patient scenarios from birth to age 40 |
| `aps_validation_output.txt` | console output of the validation run |
| `aps_shiny_app.R` | dashboard (9 tabs) |
| `aps_qsp_model.dot/.svg/.png` | mechanistic map v2 |
| `aps_references.md` | 44 verified references |
