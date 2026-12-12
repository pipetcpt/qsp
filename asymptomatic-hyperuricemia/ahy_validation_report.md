# Asymptomatic hyperuricaemia QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-12 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1.0 (2026-06; 19 compartments, mixed hours/days) → **v2.0** (19 ODE states, time in hours; rebuilt) |
| Verdict | **FAIL → PASS (v2).** v1 could not be loaded or compiled; patched, serum urate collapsed from 7.5 to 0.03 mg/dL within one time unit in every arm. v2 passes 40/50 calibration, held-out and structural checks; the 10 misses are listed in §5. Shiny: 64/64 renders under 3 input sets, all 8 tabs viewed in Chromium. References: 70/70 PMIDs verified (v1: 26/45). |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `Rscript ahy_mrgsolve_model.R` on v1, then patched until it ran. | `mcode()` failed: 8 compartments listed in `$CAPTURE`. Patched, the C++ build failed: parameters `GFR_0` and `BP_0` clash with mrgsolve's compartment initial-value names. Patched again, `run_sim()` crashed on `param(model, list())`. |
| ODEs | Ran the patched v1 for all 7 scenarios and the dose-response table. | Production was in mg/h, renal and distribution constants in 1/h, and disease rates in 1/day, but the clock advanced in steps of 1 with `end = 730` labelled "days". Untreated SUA fell from 7.5 to 0.03 mg/dL after one step and to 0.007 at the end; every scenario ended at SUA 0.00–0.01 with eGFR 90, MSU 0 and identical CV scores. Drugs were constant infusions computed from a `DOSE_*` parameter, not doses. FEUA was capped at 25 %, so the uricosuric had no effect (scenario 4 = scenario 2 exactly). Febuxostat 80 mg gave 99.6 % XO inhibition at an IC50 of 0.001 mg/L. eGFR fell only while SUA > 6, i.e. never. README "expected" SUA values (e.g. 5.2 on allopurinol, 9.5 with fructose + alcohol) were not model outputs. |
| Science | Compared v1 assumptions with trials. | v1 built in direct urate → endothelium → BP, urate → GFR loss and urate → insulin resistance as established mechanisms. Mendelian randomisation (Keenan 2016; Li 2017 umbrella review) and RCTs (FEATHER, CKD-FIX, ALL-HEART, Gaffo 2021) do not support them in adults. Fructose + alcohol was claimed to raise SUA by 2 mg/dL; controlled data give +0.5 mg/dL for ~215 g/day hypercaloric fructose and −0.11 mg/dL for stopping one drink a day. |
| Calibration | v2: 50 checks in `ahy_validate()`, written to `ahy_calibration.csv`. | 40/50 pass: 21/21 fitted (incl. 1 bound), 3/3 structural, 15/21 held-out, 1/1 falsifier; 4 checks designed or labelled as expected misses all miss. |
| Shiny | All 24 outputs forced under 3 input sets in `testServer` (scenario tab once), then the app launched and every tab opened in Chromium. | v1 embedded a second, different copy of the model and needed `shinydashboard`, `plotly` and `DT`. v2 sources the model file, uses base shiny + ggplot2: 64/64 renders, 0 output errors, 0 page errors, 18 plots across 8 tabs. |
| Map | Checked direction, inhibition semantics and consistency with v2. | Drug effects were drawn as `UA_reduction -> SUA [dir=back]` (arrows pointing into the drug), excretion arrows reversed, `GoutFlare -> NLRP3` reversed, inhibition edges had normal arrowheads, oxypurinol was labelled with febuxostat's 0.6 nM Ki, dotinurad was drawn as an ABCG2 inhibitor (it is URAT1-selective), fructose and alcohol fed "GI absorption", "filtered UA ~70 %", and contested urate → CV links were drawn as solid mechanisms. Re-drawn: 125 nodes, 13 clusters, tee arrowheads for inhibition, dashed grey for links that RCT/MR evidence does not support, a cluster for the 19 ODE states. |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | 19/45 PMIDs pointed at unrelated papers (Wegener's granulomatosis, vancomycin, COVID-19 mental health, laminin…); 2 cited papers could not be found. Rebuilt from PubMed metadata with all calibration sources: 70/70 correct (the script flags #2, Campion 1987, only because its title contains a full stop; the PMID is right). |

## 2. Defects found in v1

1. Not loadable (compartments in `$CAPTURE`) and not compilable (`GFR_0`, `BP_0` name clashes); the scenario runner crashed.
2. Mixed hour/day units on a unit-less clock; no steady state (SUA 7.5 → 0.03 mg/dL in one step).
3. Drugs as constant infusions keyed to a dose parameter; no absorption, no once-daily kinetics.
4. FEUA cap of 25 % disabled uricosurics; febuxostat potency taken from the in-vitro Ki on total plasma concentration.
5. Disease consequences (eGFR, BP, IR, CV score) hard-wired to urate without trial support, and unreachable anyway because SUA collapsed.
6. Shiny app ran its own, different model; README scenario numbers were invented.
7. 19/45 references wrong, 2 not found.

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Time | Hours. PK per hour; disease rates per year ÷ 8766. | — |
| Urate pool | One miscible pool, Vd 0.34 L/kg (1190 mg at 5 mg/dL). Production P0 750 mg/day, all XO-dependent. | isotope pool studies |
| Excretion | Renal = eGFR × FEUA; intestinal = 3.3 L/day × ABCG2 function. FEUA at baseline is **solved** from the patient's untreated SUA, so the untreated patient is an exact fixed point (drift < 1e-6 mg/dL over 10 y at constant eGFR). FEUA rises as eGFR falls; intestinal excretion rises in CKD. | Ichida 2012; Perez-Ruiz 2002 |
| Allopurinol | Gut → allopurinol (CL/F 66 L/h) → oxypurinol (90 % conversion, V/F 41 L, CL = 0.19 × CLcr, raised by URAT1 block). | Day 2007 |
| Febuxostat | 1-compartment, CL/F 11 L/h, V 45 L. | Khosravan 2006 |
| XO | Explicit oxypurinol–XO and febuxostat–XO complexes with slow off-rates; production × (1 − 0.87 × occupancy). KD_OX 14.5 mg/L, KD_FB 0.147 mg/L, IMAX 0.87 fitted to CONFIRMS with a virtual population (SUA ~9.6 ± 1.2, eGFR ~75, IIV on CL and KD, 15 % non-adherence, measurement noise). | Becker 2010 |
| Dotinurad | CL/F 0.9 L/h, V 13 L; URAT1 occupancy cuts reabsorption by up to 45 %. | Liu 2025; Hosoya 2020 |
| Empagliflozin | Glycosuria-driven 3.3 % cut in urate reabsorption, scaled to zero below eGFR 45. | Zhao 2018 |
| Lifestyle | Alcohol 1.5 % and fructose 0.048 %/g of production. | Fukui 2024; Wang 2012 |
| Crystals / gout | Deposit grows ∝ (SUA − 6.0)^1.86 and dissolves ∝ (6.0 − SUA) × deposit; first-gout hazard = 7.8e-4 + 1.67e-4 × deposit + mobilisation term. | Dalbeth 2018; FACT; Perez-Ruiz 2002 |
| Kidney | eGFR decline = KG0 + 0.18 × (SUA − 6)+ mL/min/y; 0.18 is the inverse-variance pooled FEATHER + CKD-FIX effect, CI including zero. | Kimura 2018; Badve 2020 |
| BP / CV | SBP changes 0.15 mmHg per mg/dL (adult RCT ~null); MACE hazard changes only through SBP unless PHI_CV > 0. | Gaffo 2021; Keenan 2016; Ettehad 2016 |
| Driver | `ahy_run`, `ahy_regimen`, `ahy_run_pop`, `ahy_scenarios` (10), `ahy_validate`, script entry → `ahy_calibration.csv`, `ahy_scenarios.csv`, `ahy_validation_output.txt`. | — |

## 4. Key v2 results

- **Urate lowering.** CONFIRMS % < 6 mg/dL: allopurinol 44.5 (42), febuxostat 40 mg 43.3 (45), 80 mg 70.0 (67). Dotinurad 0.5/1/2/4 mg: −20.4/−32.6/−46.5/−59.2 % (−21.8/−33.8/−42.7/−61.1). Empagliflozin −0.77 mg/dL (−0.77), effect gone at eGFR 45 (held out). Allopurinol + dotinurad −60.6 %, more than either alone, despite faster oxypurinol clearance (held out). PK held-out: oxypurinol Cavg 9.9 mg/L and t½ 25 h, febuxostat Tmax 1.2 h, dotinurad Tmax 3.3 h.
- **Gout natural history (Dalbeth 2018, 15 y).** 1.2/2.4/8.0/17.4/28.9/41.2 % for SUA <6, 6–7, 7–8, 8–9, 9–10, ≥10 (1.1/2.9/7.0/15.3/28.2/49). Held out: 0.47 %/y at SUA 8 (Campion 0.5 %/y); 6.6 % at 5 y for SUA 9.5 (Campion 22 % for ≥9; the IPD cohorts are lower).
- **FEATHER (held out).** Placebo slope −0.47 (set), febuxostat − placebo +0.33 mL/min/1.73 m²/y (0.70, −0.21 to 1.62); on-treatment SUA 4.8. Gouty arthritis RR 0.40 (0.16, CI ~0.04–0.68).
- **CKD-FIX (held out).** Allopurinol − placebo +0.42 (−0.10, −1.18 to 0.97).
- **ALL-HEART.** With the default causal share 0, HR 0.99 (1.04, 0.89–1.21). If the observational association (RR 1.12 per mg/dL) were causal, the model predicts HR 0.68, outside the trial CI: **the trial refutes the causal hypothesis** (falsifier passes).
- **Scenarios (5 y, SUA 8.2, eGFR 80).** First gout 3.1 % untreated vs 0.5–0.7 % on any urate-lowering drug (NNT ~40 over 5 years); eGFR 74.0 vs 76.0; MACE 5.82 vs 5.76 %. Stopping 2 drinks/day and 100 g/day of fructose lowers SUA by only 0.64 mg/dL. Severe ABCG2 dysfunction at the same SUA raises urinary urate from 466 to 606 mg/day ("renal overload").

## 5. Remaining misses and limits

| Check | Model | Observed | Interpretation |
|---|---|---|---|
| Dotinurad 4 mg Cmax | 244 ng/mL | 365 ± 35 | A 1-compartment model with t½ 10 h cannot reach the observed Cmax/Cavg ratio; the PD was calibrated on dose, so efficacy is unaffected. |
| Febuxostat 10 mg / 120 mg, healthy volunteers | −16.5 % / −53 % | ~−27 % / 60–76 % | The model is calibrated to gout trials (CONFIRMS); healthy volunteers respond more. The same KD cannot fit both. |
| FACT % < 6 at last 3 visits (feb 120 / 80 / allo 300) | 74.8 / 62.7 / 37.5 % | 62 / 53 / 21 % | FACT responses were lower than CONFIRMS for the same drugs; FACT counted discontinuations as failures. Not reconciled. |
| FACT tophus area, allopurinol | −19 % | −50 % | Dissolution threshold 6.0 mg/dL (fitted to gout incidence) is too low for tophi at ~6.5 mg/dL; deposition and dissolution may have different effective thresholds. Labelled "expected miss" after the first run. |
| FEATHER placebo gout | 1.3 % | 5.9 % | CKD stage 3 patients (diuretics, older) have more gout than the general-population cohorts used for calibration. Labelled "expected miss" after the first run. |
| Feig 2008 adolescents, SBP | −0.3 mmHg | −4.9 vs placebo | With the adult β the adolescent effect is not reproduced; a younger "urate-sensitive" phenotype is possible (β ≈ 1.6 can be set in the app). Designed as an expected miss. |
| FREED composite | HR 0.99 | 0.75 | FREED's benefit came from "renal impairment" events that the eGFR model does not represent; the model's renal effect is bounded by FEATHER/CKD-FIX. Designed as an expected miss. |

Other limits: the deposit is a dimensionless index; the mobilisation-flare constant KMOB was reduced after seeing the FEATHER RR (KH × 1 y put the RR just outside its CI, KH × 0.25 y inside), so that check is marked "fitted (bound)"; the 15 % non-adherence and IIV magnitudes in the virtual trial are assumptions; HU_YEARS (years of hyperuricaemia before baseline) is assumed; nephrolithiasis, HLA-B*58:01 hypersensitivity, pegloticase and benzbromarone are in the map only.

## Full check list (`ahy_calibration.csv`)

| Area | Check | Model | Range | Result | Type | Source |
|---|---|---|---|---|---|---|
| Structural | Untreated SUA drift over 10 y at constant eGFR (mg/dL) | 0 | 0 – 1e-06 | PASS | structural | fixed point by construction |
| Structural | Urate mass balance error at 10 y (% of excreted) | 0 | 0 – 0.1 | PASS | structural | production = urine + gut + delta pool |
| Structural | Miscible urate pool at SUA 5 mg/dL (mg) | 1190 | 1000 – 1500 | PASS | fitted | Benedict/Scott isotope studies ~1200 mg |
| Structural | Renal share of urate excretion at baseline (%) | 67 | 60 – 75 | PASS | structural | Sorensen: ~2/3 renal |
| Structural | Baseline FEUA (%) in SUA 7.5 underexcretor | 4.898 | 3.5 – 6.5 | PASS | held-out | Perez-Ruiz 2002: FEUA <5.5-6% in underexcretors |
| Structural | Time to half of febuxostat 120 mg SUA fall (days) | 1.75 | 0.5 – 3 | PASS | held-out | urate pool turnover ~0.6/day |
| PK | Oxypurinol Cavg,ss on allopurinol 300 mg (mg/L) | 9.905 | 5 – 15 | PASS | held-out | Day 2007 / Stamp: 5-15 mg/L |
| PK | Oxypurinol t1/2 (h) | 25.085 | 17 – 30 | PASS | held-out | Day 2007: 23.3 +/- 6.0 h |
| PK | Febuxostat 80 mg Tmax (h) | 1.2 | 0.5 – 1.5 | PASS | held-out | Khosravan 2006: 0.5-1.3 h |
| PK | Dotinurad 4 mg Cmax (ng/mL) | 244.007 | 290 – 440 | MISS | held-out | Liu 2025: 365 +/- 35 |
| PK | Dotinurad 4 mg Tmax (h) | 3.3 | 2.5 – 4 | PASS | held-out | Liu 2025: 3.0-3.5 h |
| PD | Febuxostat 10 mg % SUA change, healthy (d14) | -16.547 | -33 – -21 | MISS | held-out | Khosravan 2006: 27% at lowest dose |
| PD | Febuxostat 120 mg % SUA change, healthy (d14) | -53.246 | -76 – -60 | MISS | held-out | Khosravan 2006: linear to 120 mg, 76% max at 240 |
| PD | Dotinurad 0.5 mg % SUA change (wk 12) | -20.415 | -26.81 – -16.81 | PASS | fitted | Hosoya 2020: -21.8% |
| PD | Dotinurad 1 mg % SUA change (wk 12) | -32.584 | -38.77 – -28.77 | PASS | fitted | Hosoya 2020: -33.8% |
| PD | Dotinurad 2 mg % SUA change (wk 12) | -46.471 | -47.66 – -37.66 | PASS | fitted | Hosoya 2020: -42.7% |
| PD | Dotinurad 4 mg % SUA change (wk 12) | -59.242 | -66.09 – -56.09 | PASS | fitted | Hosoya 2020: -61.1% |
| PD | Empagliflozin 10 mg SUA change (mg/dL), eGFR 85 | -0.774 | -0.9 – -0.64 | PASS | fitted | Zhao 2018: -45.8 umol/L (-0.77 mg/dL) |
| PD | Empagliflozin effect at eGFR 45 / eGFR 85 | -0.007 | -0.05 – 0.33 | PASS | held-out | Zhao 2018: abolished at eGFR <60 |
| PD | Allopurinol + dotinurad 2 mg % change (more than either alone) | -60.602 | -80 – -45.66 | PASS | held-out | Day 2007: net greater hypouricaemia |
| PD | Stopping 1 drink/day, SUA change (mg/dL) at SUA 7.5 | -0.11 | -0.154 – -0.066 | PASS | fitted | Fukui 2024: -0.110 (-0.154 to -0.066) |
| PD | +215 g/d hypercaloric fructose, SUA change (mg/dL) at SUA 5 | 0.518 | 0.26 – 0.78 | PASS | fitted | Wang 2012: +31 umol/L (15-47) |
| PD | Urinary urate, ABCG2 50% vs 100% at equal SUA (ratio) | 1.246 | 1.05 – 2 | PASS | held-out | Ichida 2012: ABCG2 dysfunction raises urinary urate |
| Trial | CONFIRMS allopurinol 300/200: % <6 mg/dL | 44.5 | 35 – 49 | PASS | fitted | Becker 2010: 42% |
| Trial | CONFIRMS febuxostat 40: % <6 mg/dL | 43.333 | 38 – 52 | PASS | fitted | Becker 2010: 45% |
| Trial | CONFIRMS febuxostat 80: % <6 mg/dL | 70 | 60 – 74 | PASS | fitted | Becker 2010: 67% |
| Trial | FACT febuxostat 120: % <6 mg/dL at last 3 monthly visits | 74.833 | 54 – 70 | MISS | held-out | Becker 2005: 62% |
| Trial | FACT febuxostat 80: % <6 mg/dL at last 3 monthly visits | 62.667 | 45 – 61 | MISS | held-out | Becker 2005: 53% |
| Trial | FACT allopurinol 300: % <6 mg/dL at last 3 monthly visits | 37.5 | 13 – 29 | MISS | held-out | Becker 2005: 21% |
| Gout | 15-y gout incidence, SUA 4-6 (%) | 1.163 | 0.6875 – 1.76 | PASS | fitted | Dalbeth 2018: 1.1% (HR-derived except ends) |
| Gout | 15-y gout incidence, SUA 6-7 (%) | 2.366 | 1.8125 – 4.64 | PASS | fitted | Dalbeth 2018: 2.9% (HR-derived except ends) |
| Gout | 15-y gout incidence, SUA 7-8 (%) | 8.037 | 4.375 – 11.2 | PASS | fitted | Dalbeth 2018: 7.0% (HR-derived except ends) |
| Gout | 15-y gout incidence, SUA 8-9 (%) | 17.378 | 9.5625 – 24.48 | PASS | fitted | Dalbeth 2018: 15.3% (HR-derived except ends) |
| Gout | 15-y gout incidence, SUA 9-10 (%) | 28.884 | 17.625 – 45.12 | PASS | fitted | Dalbeth 2018: 28.2% (HR-derived except ends) |
| Gout | 15-y gout incidence, SUA 10-11 (%) | 41.172 | 30.625 – 78.4 | PASS | fitted | Dalbeth 2018: 49.0% (HR-derived except ends) |
| Gout | 5-y gout incidence at SUA 9-10 (%) | 6.621 | 5 – 25 | PASS | held-out | Campion 1987: 22% (>=9); Dalbeth 2018 cohort lower |
| Gout | Annual gout incidence at SUA 7-8.9 (%/y) | 0.47 | 0.2 – 1.2 | PASS | held-out | Campion 1987: 0.5%/y |
| Gout | FACT febuxostat 80: tophus area reduction at 52 wk (%) | 83.047 | 70 – 92 | PASS | fitted | Becker 2005: median 83% |
| Gout | FACT allopurinol 300: tophus area reduction at 52 wk (%) | 18.967 | 30 – 70 | MISS | held-out (expected miss) | Becker 2005: median 50% |
| Kidney | FEATHER placebo eGFR slope (mL/min/1.73m2/y) | -0.472 | -0.6 – -0.35 | PASS | fitted | Kimura 2018: -0.47 (background KG0 set) |
| Kidney | FEATHER febuxostat - placebo slope difference | 0.326 | -0.21 – 1.62 | PASS | held-out | Kimura 2018: 0.70 (-0.21 to 1.62) |
| Kidney | FEATHER febuxostat on-treatment SUA (mg/dL) | 4.796 | 3.5 – 5.5 | PASS | held-out | Kimura 2018: ~4.2 |
| Kidney | FEATHER gouty arthritis risk ratio feb/placebo | 0.397 | 0.036 – 0.68 | PASS | fitted (bound on KMOB) | Kimura 2018: 2/219 vs 13/222, RR 0.16 (95% CI ~0.04-0.68) |
| Kidney | FEATHER placebo gouty arthritis over 108 wk (%) | 1.292 | 2.5 – 10 | MISS | held-out (expected miss) | Kimura 2018: 5.86% |
| Kidney | CKD-FIX allopurinol - placebo slope difference | 0.419 | -1.18 – 0.97 | PASS | held-out | Badve 2020: -0.10 (-1.18 to 0.97) |
| BP | Gaffo 2021 adults: allopurinol 300 SBP change vs placebo (mmHg) | -0.23 | -2.6 – 1.9 | PASS | fitted | Gaffo 2021: -1.39 vs -1.06 (SEM ~1.1) |
| BP | Feig 2008 adolescents: model SBP change with ADULT beta (mmHg) | -0.309 | -9.3 – -2.5 | MISS | held-out (expected miss) | Feig 2008: -6.9 vs -2.0 placebo (diff -4.9) |
| CV | ALL-HEART HR, causal share 0 (default) | 0.989 | 0.89 – 1.21 | PASS | held-out | Mackenzie 2022: HR 1.04 (0.89-1.21) |
| CV | ALL-HEART HR if observational association were causal: must fall OUTSIDE the trial CI | 0.677 | 0.89 – 1.21 | PASS | falsifier | Mackenzie 2022: HR 1.04 (0.89-1.21) |
| CV | FREED composite HR (model: CV part only, causal share 0) | 0.99 | 0.59 – 0.95 | MISS | held-out (expected miss) | Kojima 2019: HR 0.75 (0.59-0.95), driven by 'renal impairment' |
