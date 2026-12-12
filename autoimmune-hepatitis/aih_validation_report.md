# Autoimmune hepatitis (AIH) QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-12 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.42, PubMed E-utilities |
| Model version | v1.0 (2026-06-18; 22 compartments, did not compile) → **v2.0** (26 ODE states, time in days; rebuilt) |
| Verdict | **FAIL → PASS (v2).** v1 could not be compiled. Patched until it ran, the untreated patient's IgG rose from 17.5 to 72 g/L and its Th1 cells rose 4.8-fold **within the first 24 hours**, then everything froze, because the time base was hours while every disease rate was per day. No treatment, including prednisolone + azathioprine, ever reached biochemical remission. v2 passes **47/47** structural, PK, natural-history, cohort and falsifier checks. Shiny: 65/65 renders under 5 input sets plus the scenario and calibration tabs; all 9 tabs viewed in Chromium with no errors. References: 56/56 PMIDs verified (v1: 10/52). |

---

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `Rscript aih_mrgsolve_model.R` on v1, patched until it ran. | `mcode()` failed: the `capture` line came after C++ declarations inside `$TABLE`. After moving the captures, the rituximab scenario crashed (`rate = -2` without a modelled duration). After changing that to a bolus, all 6 scenarios ran. |
| ODEs | Patched v1 run untreated for 2 years. | **Wrong time base.** Simulation time was in hours (`end = 730*24`, `delta = 24`) and PK rates were per hour, but every immune, cytokine, damage and ALT rate was per day. Untreated: Th1 100 → 476, Treg 30 → 3.6, B cells 776 % and IgG 17.5 → 72 g/L after 1 day, then flat at IgG 133 g/L and ALT 497 U/L from day 30 to day 730. The model started from "normal" values (ALT 35 U/L) labelled as active AIH, so the baseline was not a steady state. There was no fibrosis state (the "fibrosis index" in `$TABLE` was a constant multiple of TGF-β). |
| Dosing | Read against the scenario code. | Every oral drug was a constant infusion set by a `FLAG_*` parameter. The prednisolone taper function `pred_taper_amt()` was written but never used, so "60 mg/day → taper" was 60 mg/day for 2 years. Budesonide was modelled as 5 % of a prednisolone dose with a 15-fold potency multiplier, giving 1.4 % GR occupancy (no effect). |
| Science | Compared v1 claims with its own code. | Low TPMT activity **reduced** 6-TGN formation (`k_TGN = K_6MP_TGN * TPMT_act`). TPMT diverts 6-MP away from 6-TGN, so TPMT-deficient patients have very high 6-TGN and myelotoxicity; the sign was reversed. Prednisolone concentration was multiplied by 1000/360 and labelled "µg/mL". No scenario ever met its own remission flag (ALT < 40, IgG < 16): prednisolone + azathioprine ended at ALT 77 U/L and IgG 34 g/L, and rituximab raised B cells to 342 % at day 180. There was no virtual population, no relapse, no calibration run. |
| Calibration | v2: 47 checks in `aih_validate()` → `aih_calibration.csv`. | **47/47 pass**: 4/4 structural, 8/8 fitted, 29/29 held-out, 6/6 falsifiers. |
| Shiny | All 12 patient-level outputs forced under 5 input sets (EASL standard; budesonide + MMF in a TPMT heterozygote; steroid-refractory cirrhotic patient with rituximab and shunting; withdrawal at 2 years in a relapse-prone patient; no treatment) plus the scenario and calibration tabs in `testServer`; then the app was launched and all 9 tabs opened in Chromium. | v1 embedded a different, simplified deSolve copy of the model and needed shinydashboard, plotly, DT and deSolve. v2 sources the model file and uses base shiny + ggplot2: **65/65 renders, 0 output errors, 0 page errors**. |
| Map | Redrawn to match the v2 equations. The old map (212 nodes) described v1 compartments that are not in any equation and showed TPMT promoting 6-TGN. | **102 nodes, 10 clusters, 128 edges.** Tee arrowheads mark inhibition or removal, dashed grey marks context that is not in the equations, and the 26 ODE states have double borders (checked against `$CMT`). |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | v1: **10/52** correct. Most had wrong digits pointing at unrelated papers (the MMF trial linked to a dental resin-cement study, the rituximab study to a cleft-palate paper, a TPMT paper to a cadaver study of cleft palate). 2 had no PMID. Rebuilt from PubMed: **56/56 correct**, each annotated with where it is used. |

---

## 2. Defects found in v1

1. Did not compile (`capture` after C++ in `$TABLE`); rituximab infusions crashed (`rate = -2`).
2. Hour-based simulation with per-day disease rates: the disease ran its whole course in about a day and then stayed fixed.
3. Initial values were normal labs, not the untreated disease state; no fibrosis dynamics.
4. Taper written but not used; budesonide effectively inactive.
5. TPMT effect on 6-TGN reversed.
6. No regimen reached remission, which contradicts every trial and cohort; the remission column in the summary table was always 0.
7. 42 of 52 PubMed links were wrong or missing.

---

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Time and units | Days. Drugs in mg and mg/L; 6-TGN in pmol/8×10⁸ RBC; ALT/AST U/L (ULN 40); IgG g/L (ULN 16); fibrosis on a continuous 0–4 scale; liver stiffness in kPa. | — |
| Autoimmunity | Liver-infiltrating autoreactive T cells (AT) expand autocatalytically above a threshold TH (bistable: tolerant or diseased), scaled by drive DRV and by B-cell antigen presentation (35 %). Tregs add loss and fall with inflammation. Tissue-resident memory T cells (TM, t½ 2 y) form from AT and reseed it; this is why remission is lost after withdrawal in most patients but not all. | Longhi 2004; Liberal 2015; van Gerven 2013 |
| Humoral arm | CD20⁺ B cells and T-cell help → plasma-cell activity (40 % rituximab-resistant) → IgG (t½ 21 d) and autoantibody titre. | Hennes 2008; Burak 2013 |
| Liver | Necro-inflammation follows AT (90 %) and antibody/NK injury (10 %); hepatocyte death rises with inflammation and regeneration is logistic with capacity lost to fibrosis. ALT (t½ 47 h) and AST (t½ 17 h) follow the death flux. Activated stellate cells drive fibrosis; active stellate cells block fibrolysis. Liver stiffness rises with fibrosis and with inflammation. | Hartl 2016, 2018; Czaja 2004 |
| Glucocorticoids | Prednisolone (CL 10 L/h, t½ 3.5 h). Budesonide: portal concentration during absorption plus systemic (F 12 %, ×2.5 in cirrhosis). A hepatic effect compartment drives a fast anti-inflammatory effect (EC50 0.03 mg/L), a slower inhibition of T-cell expansion (EC50 0.15 mg/L) and T-cell apoptosis; a systemic compartment gives a side-effect index. | Rose 1981; Edsbäcker 2004; Manns 2010 |
| Thiopurines | AZA → 6-MP (t½ 1.4 h) → HPRT/TPMT/XO partition → RBC 6-TGN (t½ 7 d). Wild type 2 mg/kg gives 268 pmol; heterozygotes ×1.8; deficient > 1,800 pmol. Effect EC50 200 pmol. | Lennard 1989; Dhaliwal 2012 |
| MMF, rituximab | MPA CL 17 L/h, AUC0–12 41 mg·h/L at 1 g bid; Emax inhibition of T- and B-cell proliferation. Rituximab 2-compartment (t½ 18 d), B-cell depletion and repopulation over ~8 months. | Bullingham 1998; Ng 2005 |
| Populations | n = 400 per cohort: drive, threshold, steroid/6-TGN/MPA sensitivity, TPMT genotype (10.7 % heterozygous, 0.3 % deficient; excluded from AZA trials), 6-TGN formation, MPA clearance, injury and IgG gain, fibrosis at diagnosis (non-cirrhotic cohort for Manns 2010; 30 % cirrhosis otherwise). Untreated states come from a 3,000-day burn-in with fibrosis held; patients without ALT > 2 × ULN are excluded. | Manns 2010; Snijders 2024 |
| Regimens | Prednisolone EASL taper to 5 mg; Manns 40 → 10 mg; Soloway 60 → 20 mg; budesonide 9 → 6 mg; AZA 50 mg then 1–2 mg/kg from week 2; MMF 1 → 2 g; rituximab 1 g ×2. Oral drugs are daily-average infusions for the disease simulations and once-daily doses for the PK tab. | EASL 2015; AASLD 2019 |

---

## 4. Key v2 results (full table: `aih_calibration.csv`)

| Target | Source | Published | Model |
|---|---|---|---|
| ALT and AST normal at 6 mo: budesonide + AZA / prednisone + AZA | Manns 2010 | 60 % / 38.8 % | 65.9 % / 46.6 % |
| Systemic GC exposure, budesonide vs prednisone (side effects 28 % vs 53 %) | Manns 2010 | lower | ratio 0.30 |
| ALT and IgG normal at 24 wk: MMF + pred / AZA + pred | Snijders 2024 (CAMARO) | 56.4 % / 29.0 % | 58.5 % / 41.5 % |
| Rapid AST response at 8 wk predicts normalisation at 26 wk | Pape 2020 | yes | +52 %-points |
| Prednisone 60 → 20 mg vs pred 30 → 10 mg + AZA (ALT < 2 × ULN at 1 y) | Soloway 1972; Lamers 2010 | similar | ratio 0.87 |
| Retreatment after withdrawal at 1 / 2 / 3 y | van Gerven 2013 | 59 / 73 / 81 % | 64 / 81 / 83 % |
| AZA 2 mg/kg alone keeps remission (67 mo) | Johnson 1995 | 83 % | 86 % |
| Relapse by 3 y: AZA withdrawn / continued (on prednisolone) | Stellon 1985 | 32 % / 6 % | 42 % / 0 % |
| 6-TGN, remission kept minus lost | Dhaliwal 2012 | +60 pmol | +134 pmol |
| Liver stiffness change: CBR / no CBR | Hartl 2018 | −7.5 / +1.7 %/y | −8.8 / +2.8 %/y |
| Fibrosis improved over 5 y of treatment | Czaja 2004 | 53 % | 53 % |
| Refractory + rituximab: AST / IgG fall at 24 wk | Burak 2013 | −65 % / −30 % | −57 % / −32 % |
| Falsifiers | | AZA alone slow; prednisolone fast; untreated no remission; refractory stays refractory without rituximab; rituximab inert without B-cell help; TPMT-deficient toxic 6-TGN | all hold |

PK checks: prednisolone t½ 3.5 h, Cmax 0.50 mg/L after 40 mg prednisone; MPA AUC0–12 41 mg·h/L; budesonide cirrhosis/normal AUC 2.5, hepatic/systemic exposure 7.8; rituximab t½ 18 d, B cells 0.8 % at day 28; 6-TGN 268 pmol at 2 mg/kg, 81 % of steady state at week 4.

Reference patient (DRV 1, F2): untreated ALT 240 U/L (6 × ULN), IgG 21.9 g/L, F2 → F4 in 5.7 years. On prednisolone + AZA, CBR from day 247 and fibrosis 2.0 → 1.6 at 3 years. Stopping all drugs after 2 years of remission brings ALT back to 235 U/L by year 3.

---

## 5. Misses and limitations

1. **The comparator arms sit at the upper edge.** Prednisone + AZA in Manns 2010 is 46.6 % against 38.8 %, and AZA + prednisolone in CAMARO is 41.5 % against 29.0 %. Both pass their bands, but only because the CAMARO arm includes the trial's documented 25.8 % azathioprine discontinuation (modelled as stopping at week 6). Without it the AZA arm is 48.9 %, outside the band. The model has no other adverse-event dropouts, infections or protocol deviations.
2. **Stellon 1985: relapse with combination continued is 0 % against 6 %.** The model has no non-adherence or intercurrent triggers, so patients on both drugs never relapse. The AZA-withdrawal arm is 42 % against 32 %.
3. The induction trials are fitted with the same few parameters (glucocorticoid EC50s and maximal effects, budesonide hepatic potency POTB = 25, MPA maximal effect 0.55). POTB is not a measured receptor-affinity ratio. It folds together affinity, protein binding and intrahepatic exposure, and was fitted to the budesonide arm.
4. Oral drugs are given as daily-average input in the disease simulations, so peak–trough effects of once- or twice-daily dosing are ignored for the PD. The PK tab shows the once-daily profiles.
5. Death, liver failure, transplantation, HCC, steroid toxicity, NUDT15 variants, tacrolimus/ciclosporin, infliximab, overlap syndromes and type 2 (paediatric) AIH are in the map only. Mortality from Kirk 1980 is used only as qualitative support for untreated progression to cirrhosis.
6. Rituximab efficacy is checked against small cohorts (n = 6 and 22). The 71 % flare-free rate at 2 years (Than 2019) is not modelled because the cohort mixed background regimens.
7. Fibrosis at diagnosis is sampled, not grown from disease onset; the true pre-diagnosis duration is unknown.

---

## 6. Files

| File | Content |
|---|---|
| `aih_mrgsolve_model.R` | v2 model, regimens, virtual population, trials, scenarios and `aih_validate()`; `Rscript aih_mrgsolve_model.R` reruns everything (~40 s) |
| `aih_calibration.csv` | 47 checks with model value, accepted range, type and source |
| `aih_scenarios.csv` | 10 reference-patient scenarios (ALT, IgG, CBR, 6-TGN, fibrosis, liver stiffness over 3 years) |
| `aih_validation_output.txt` | console output of the validation run |
| `aih_shiny_app.R` | dashboard (9 tabs) |
| `aih_qsp_model.dot/.svg/.png` | mechanistic map v2 |
| `aih_references.md` | 56 verified references |
