# Atrial fibrillation QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-12 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026-06, labelled "v2.0, 24 compartments", never ran) → **v2** (34 ODE states, time in hours; rebuilt) |
| Verdict | **FAIL → PASS (v2).** v1 could not be loaded; once patched, ERP fell to its 100 ms floor and AF burden to 99.9 % in every non-amiodarone arm and the untreated arm crashed. v2 passes 58/70 checks: 32/32 fitted, 5/5 structural, 21/33 held-out. Shiny: 79/79 renders under 3 input sets; 9 tabs viewed in Chromium, 0 errors. References: 72/72 PMIDs verified (v1: 32/46). |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | Ran v1 with `Rscript`, then patched it until it ran. | `mcode()` failed: 17 compartments listed in `$CAPTURE`. After that was patched, the C++ build failed because parameter `IL6_0` clashed with the IL6 initial value and `Cp_METRO_ng` was declared twice. After those were patched it ran, but the untreated scenario crashed ("no dosing events found"). |
| ODEs | Ran patched v1 for all scenarios over 2 years. | Each ODE relaxed towards an arbitrary target and was held in by clamps. Without amiodarone, ERP fell to the 100 ms floor and AF burden reached 99.9 %. With amiodarone, ERP hit the 320 ms ceiling and QTc reached 505 ms. In every other arm QTc sat on the 380 ms floor. Doses were single records with `addl = 0` sampled every 8 h, so the reported apixaban (24.5 ng/mL) and metoprolol (5.9 ng/mL) concentrations were close to troughs. Apixaban cut stroke risk by 37 % through a fixed multiplier. Warfarin, aspirin, bleeding, and any effect of rhythm on stroke were missing. The "calibration" notes were not model outputs. |
| Science | Compared v1 with the literature. | Ivabradine was drawn as an AF rate-control drug. Digoxin's rate effect was attributed to Na/K-ATPase block instead of the vagal effect. CKD was used as a warfarin covariate. The amiodarone–warfarin and amiodarone–digoxin interactions were missing. |
| Calibration | v2: 70 checks in `af_validate()` → `af_calibration.csv`. | 58/70 pass (see §4–6). |
| Shiny | Forced all 29 outputs in `testServer` under 3 input sets, then opened every tab in Chromium. | v1 embedded a different copy of the model and needed shinydashboard, plotly and DT. v2 sources the model file and uses base shiny + ggplot2: 79/79 renders, 0 output errors, 0 page errors, 22 plots across 9 tabs. |
| Map | Checked edge direction, inhibition semantics and consistency with v2. | v1 had no inhibition arrowheads at all, so every block was drawn as an activation. Several edges pointed the wrong way (from afterdepolarisations back to channels, RAAS → renin, D-dimer → hypercoagulability, CHA2DS2-VASc drawn as a cause). It also had 11 duplicated entities, orphan nodes and an unreadable neato layout. Re-drawn: 183 nodes, 13 clusters, 307 edges (69 inhibition tees, 39 dashed-grey context links) and one cluster that wires all 34 ODE states as in `$ODE`. |
| References | Fetched every PMID with `scripts/validate_refs.py`. | 14 of 46 PMIDs were wrong or did not exist. Rebuilt from PubMed metadata with all calibration sources: 72/72 correct, each annotated with what the model uses it for. |

## 2. v2 structure

| Item | v2 | Source |
|---|---|---|
| Rhythm | Each patient has a probability of being in AF (PAF). Episodes start at λ × p_sust(SI) and stop at KT1·exp(−BT(SI−1)), capped at 24/day. Substrate index SI = (LA/40 mm) × fibrosis anchoring / wavelength, where wavelength = ERP × conduction velocity. Cardioversion resets PAF to 0, and SRF tracks freedom from recurrence. | Rensma 1988; Wijffels 1995 |
| Electrical remodelling | ER builds up while in AF (1/day) and reverses in sinus rhythm (0.35/day). Full remodelling shortens ERP by 30 %, so recurrences after cardioversion cluster early. | Wijffels 1995; Yu 1999 |
| Structural remodelling | Fibrosis grows at KFIB × (1 + 2·PAF) per year; LA size follows AF burden and fibrosis. | Kerr 2005 |
| Antiarrhythmic drugs | Amiodarone 3-cmt with an adipose depot; sotalol (renal clearance); dronedarone. All three lengthen ERP. Pulmonary-vein isolation removes a fraction of triggers. | SAFE-T; EURIDIS/ADONIS; EARLY-AF |
| Rate control | Independent action at the AV node (metoprolol, diltiazem, digoxin, plus AV effects of the antiarrhythmics). | Farshi 1999 |
| Coagulation | S-warfarin inhibits synthesis of factors II, VII and X, each turning over with its own half-life; INR is computed from factor levels. Amiodarone lowers warfarin and digoxin clearance. Apixaban: 2-cmt PK, inhibits thrombin generation; anti-Xa activity is linear in concentration. Aspirin irreversibly inhibits platelet COX-1, which recovers with platelet turnover. | Hamberg 2007; Byon 2017; Cirincione 2018 |
| Outcomes | Thrombo-embolism has a cardio-embolic part (scales with AF burden^0.33, suppressed by thrombin-generation inhibition) and a non-cardioembolic part. Bleeding and ICH rise with thrombin-generation suppression and, separately, with factor VII depletion (warfarin only). | ARISTOTLE; AVERROES; ARTESiA; Hart 2007 |
| Virtual trials | 80 patients per trial with lognormal trigger rates and spread in fibrosis and LA size. Trigger rate is 0.091/day in persistent AF (SAFE-T) and 0.534/day in paroxysmal AF (EURIDIS placebo). In the warfarin arm, a log-exposure SD of 0.43 puts 62 % of patients in INR 2–3. | — |

## 3. Key results

- **SAFE-T (fitted).** Conversion by day 28: placebo 2.8 % (observed 0.8 %), amiodarone 21.3 % (27.1 %), sotalol 18.9 % (24.2 %). ITT median days to recurrence: 8 / 398 / 62 (observed 6 / 487 / 74). Held-out treatment-received medians: placebo 16 d (13), amiodarone 804 d (809).
- **EURIDIS/ADONIS.** Placebo median 49 d (observed 41–59); dronedarone/placebo ratio of medians 2.47 (observed 2.3–2.7); ventricular rate at recurrence 102 bpm on dronedarone (observed 102.3).
- **Rate control.** Combinations were held out: digoxin + diltiazem 66.7 bpm (observed 67.3); digoxin + beta-blocker 63.3 bpm (observed 65.0).
- **Anticoagulation (held-out).** ARISTOTLE stroke/SE HR 0.80 (observed 0.79). Warfarin vs no therapy RR 0.45 (Hart CI 0.26–0.51). ARTESiA apixaban/aspirin HR 0.73 (observed 0.63; CI 0.45–0.88). Persistent vs paroxysmal AF thrombo-embolism 1.53 (Ganesan 1.38; CI 1.19–1.61). INR on day 5 of warfarin 5 mg/day: 1.95.
- **Scenarios** (persistent AF, CHA2DS2-VASc 4, 3 years): stroke/SE 11.9 % with no therapy, 9.3 % on aspirin, 4.3 % on apixaban, 5.2 % on warfarin. ICH 0.66 / 0.84 / 0.71 / 1.40 %. Amiodarone, sotalol or ablation kept this typical patient in sinus rhythm; dronedarone did not. See `af_scenarios.csv`.

## 4. Misses

| Check | Interpretation |
|---|---|
| SAFE-T sotalol treatment-received median (541 vs 209 d) | One ERP mechanism per drug cannot fit both the ITT and the treatment-received curves for sotalol. |
| CTAF 16-month recurrence (amiodarone 53 vs 35 %, sotalol 46 vs 63 %) | The CTAF population was approximated by the EURIDIS population. In that recent-AF population the model's drug ranking reverses; amiodarone's loading-dose benefit fades as plasma levels fall. |
| CARAF progression at 1 year (0 vs 8.6 %) | Progression comes from slow fibrosis growth only, so the 5-year fit gives no early progressors. The model has no early-progressor phenotype. |
| EARLY-AF absolute recurrence (ablation 12 vs 43 %, drug 23 vs 68 %) | Implanted monitors count episodes ≥ 30 s; the model counts sustained episodes. Only the ablation/drug hazard ratio was fitted. Expected miss. |
| DECAAF stages 1, 2 and 4 | Fibrosis dependence after ablation is too steep: 0.3 / 5 / 60 / 78 % vs observed 15 / 33 / 46 / 51 %. The logistic p_sust curve is too sharp for ablated atria. |
| AVERROES apixaban/aspirin major bleeding HR (1.80 vs 1.13) | Bleeding was fitted to ARTESiA (HR 1.80); the two trials disagree. |
| Amiodarone + warfarin INR (2.79, lower bound 2.8) | The size of the interaction is an assumed parameter. |
| ICH at INR 3.7 vs 2.5 (1.09 vs OR 4.6) | ICH is linear in factor VII depletion, which barely changes above INR 2.5. Expected miss. |

Other limits: rhythm outputs are probabilities for one typical patient in the app. QTc and NT-proBNP are illustrative and not calibrated. Mortality, heart failure and flecainide/propafenone are not modelled. Trial baseline rates (H0, HB, HI) were fitted per trial.

## 5. Full check list (`af_calibration.csv`)

| Area | Check | Model | Range | Result | Type | Source |
|---|---|---|---|---|---|---|
| Structural | Untreated persistent AF with fibrosis frozen: drift of P(AF) over 1 y | 0 | 0 – 0.001 | PASS | structural | fixed point by construction (af_rhythm_eq) |
| Structural | Untreated: INR, factor VII and COX-1 stay at 1 (max deviation) | 0 | 0 – 1e-09 | PASS | structural | no drug, no change |
| Structural | Apixaban: Cavg,ss x CL x tau / dose | 0.998 | 0.98 – 1.02 | PASS | structural | mass balance at steady state |
| Structural | COX-1 activity recovered 7 days after stopping aspirin (fraction) | 0.456 | 0.45 – 0.6 | PASS | structural | platelet turnover ~10 %/day |
| PK | Apixaban 5 mg BID Cmax,ss (ng/mL) | 165.752 | 150 – 190 | PASS | fitted | ARISTOTLE label median 171 (5-95 % 91-321) |
| PK | Apixaban 5 mg BID Cmin,ss (ng/mL) | 105.78 | 90 – 115 | PASS | fitted | ARISTOTLE label median 103 (41-230) |
| PK | Apixaban Tmax (h) | 3.3 | 1.5 – 4.5 | PASS | held-out | Frost 2013: median tmax 1.5-3.3 h |
| PK | Apixaban terminal t1/2 after a dose (h) | 12.968 | 8 – 15 | PASS | held-out | Frost 2013: ~11.5-12 h |
| PK | Anti-FXa activity at apixaban Cmax,ss (IU/mL) | 2.635 | 1.5 – 4.5 | PASS | held-out | Byon 2017 slope; reported 5 mg BID peaks ~2-4 IU/mL |
| PK | Amiodarone trough on 200 mg/day after 10.8 g load, day 180 (mg/L) | 0.669 | 0.5 – 2.5 | PASS | fitted | therapeutic range 0.5-2.5 mg/L (Latini 1984) |
| PK | Amiodarone terminal t1/2 after 1 y of therapy (days) | 96.008 | 25 – 100 | PASS | held-out | Holt 1983: ~40 d; Latini 1984: up to 100 d |
| PK | Sotalol 160 mg BID Cavg,ss (mg/L) | 2.166 | 1 – 3.5 | PASS | held-out | label: 1-3 mg/L at usual doses |
| PK | Digoxin 0.25 mg/day Cavg,ss at CrCl 70 (ng/mL) | 1.088 | 0.7 – 1.5 | PASS | held-out | usual 0.5-1.5 ng/mL |
| Coagulation | INR on warfarin 5 mg/day, steady state | 2.502 | 2.3 – 2.7 | PASS | fitted | typical maintenance dose gives INR ~2.5 |
| Coagulation | INR on day 5 of warfarin 5 mg/day | 1.953 | 1.7 – 3 | PASS | held-out | Crowther 1999: 66 % in range by day 4-5 on 5 mg |
| Coagulation | INR day 2 driven by factor VII (F7 / F2 on day 2) | 0.547 | 0 – 0.85 | PASS | structural | FVII t1/2 6 h vs FII 60 h |
| Coagulation | INR on warfarin 5 mg + amiodarone at day 120 | 2.79 | 2.8 – 6 | MISS | held-out | Latini 1984: amiodarone potentiates warfarin (dose cut 30-50 %) |
| Coagulation | Platelet COX-1 inhibition on aspirin 81 mg, steady state (%) | 90.505 | 90 – 100 | PASS | held-out | low-dose aspirin suppresses serum TXB2 >90 % |
| Rhythm | SAFE-T placebo: spontaneous conversion by day 28 (%) | 2.816 | 0 – 3 | PASS | fitted | Singh 2005: 0.8 % |
| Rhythm | SAFE-T amiodarone: conversion by day 28 (%) | 21.327 | 20 – 34 | PASS | fitted | Singh 2005: 27.1 % |
| Rhythm | SAFE-T sotalol: conversion by day 28 (%) | 18.887 | 17 – 31 | PASS | fitted | Singh 2005: 24.2 % |
| Rhythm | SAFE-T placebo: median days to recurrence (ITT) | 7.969 | 3 – 12 | PASS | fitted | Singh 2005: 6 d |
| Rhythm | SAFE-T amiodarone: median days to recurrence (ITT) | 398.081 | 340 – 700 | PASS | fitted | Singh 2005: 487 d |
| Rhythm | SAFE-T sotalol: median days to recurrence (ITT) | 62.376 | 50 – 110 | PASS | fitted | Singh 2005: 74 d |
| Rhythm | SAFE-T amiodarone: median days, in SR after day 28 | 803.75 | 500 – 1200 | PASS | held-out | Singh 2005 treatment received: 809 d |
| Rhythm | SAFE-T sotalol: median days, in SR after day 28 | 541.427 | 130 – 320 | MISS | held-out | Singh 2005 treatment received: 209 d |
| Rhythm | SAFE-T placebo: median days, in SR after day 28 | 15.898 | 7 – 25 | PASS | held-out | Singh 2005 treatment received: 13 d |
| Rhythm | EURIDIS/ADONIS placebo: median days to recurrence | 49.418 | 41 – 59 | PASS | fitted | Singh 2007: 41 (EU) and 59 (non-EU) d |
| Rhythm | EURIDIS/ADONIS: dronedarone/placebo ratio of median times | 2.474 | 2 – 3 | PASS | fitted | Singh 2007: 96/41 = 2.3, 158/59 = 2.7 |
| Rhythm | CTAF amiodarone: recurrence by 16 months (%) | 52.537 | 28 – 42 | MISS | held-out | Roy 2000: 35 % |
| Rhythm | CTAF sotalol (proxy for sotalol/propafenone): recurrence by 16 months (%) | 45.642 | 55 – 71 | MISS | held-out | Roy 2000: 63 % |
| Rhythm | ERP recovery after cardioversion: share of day-4 gain present at day 1 | 0.392 | 0.2 – 0.7 | PASS | held-out | Yu 1999: ERP prolonged gradually over 4 days |
| Rhythm | CARAF: progression to persistent AF by 5 y (%) | 25.352 | 20 – 30 | PASS | fitted | Kerr 2005: 24.7 % |
| Rhythm | CARAF: progression by 1 y (%) | 0 | 4 – 13 | MISS | held-out | Kerr 2005: 8.6 % |
| Rhythm | Paroxysmal AF progression in 1 y, older population (LA 44, LGE 18 %) (%) | 11.765 | 8 – 25 | PASS | held-out | de Vos 2010 Euro Heart Survey: 15 % |
| Rhythm | EARLY-AF: ablation/drug cumulative-hazard ratio, days 91-365 | 0.501 | 0.38 – 0.62 | PASS | fitted | Andrade 2021: HR 0.48 (0.35-0.66) |
| Rhythm | EARLY-AF cryoablation: recurrence days 91-365 (%) | 12.328 | 36 – 50 | MISS | held-out (expected miss) | Andrade 2021: 42.9 % (implanted monitor, episodes >= 30 s) |
| Rhythm | EARLY-AF drug arm (sotalol as proxy): recurrence days 91-365 (%) | 23.095 | 58 – 77 | MISS | held-out (expected miss) | Andrade 2021: 67.8 % (mostly flecainide) |
| Rhythm | DECAAF stage 1 (LGE 5 %): recurrence by day 325 after 90-d blanking (%) | 0.309 | 9.18 – 21.42 | MISS | held-out | Marrouche 2014: 15.3 % |
| Rhythm | DECAAF stage 2 (LGE 15 %): recurrence by day 325 after 90-d blanking (%) | 5.017 | 19.56 – 45.64 | MISS | held-out | Marrouche 2014: 32.6 % |
| Rhythm | DECAAF stage 3 (LGE 25 %): recurrence by day 325 after 90-d blanking (%) | 59.852 | 27.54 – 64.26 | PASS | held-out | Marrouche 2014: 45.9 % |
| Rhythm | DECAAF stage 4 (LGE 35 %): recurrence by day 325 after 90-d blanking (%) | 78.274 | 30.66 – 71.54 | MISS | held-out | Marrouche 2014: 51.1 % |
| Rate | 24-h ventricular rate, digoxin 0.25 mg (bpm) | 78.944 | 76 – 82 | PASS | fitted | Farshi 1999: 78.9 +/- 16.3 |
| Rate | 24-h ventricular rate, diltiazem-CD 240 mg (bpm) | 80.181 | 77 – 83 | PASS | fitted | Farshi 1999: 80.0 +/- 15.5 |
| Rate | 24-h ventricular rate, metoprolol succinate 100 mg (atenolol 50 mg) (bpm) | 76.103 | 73 – 79 | PASS | fitted | Farshi 1999: 75.9 +/- 11.7 |
| Rate | 24-h ventricular rate, digoxin + diltiazem (bpm) | 66.688 | 62.3 – 72.3 | PASS | held-out | Farshi 1999: 67.3 +/- 14.1 |
| Rate | 24-h ventricular rate, digoxin + beta-blocker (bpm) | 63.307 | 60 – 70 | PASS | held-out | Farshi 1999: 65.0 +/- 9.4 |
| Rate | Ventricular rate at AF recurrence, dronedarone vs placebo 117.5 (bpm) | 102.322 | 99 – 106 | PASS | fitted | Singh 2007: 102.3 (EU), 104.6 (non-EU) |
| Outcomes | ARISTOTLE warfarin: share of patients with INR 2-3 (TTR proxy, %) | 60 | 56 – 68 | PASS | fitted | Granger 2011: TTR 62 % |
| Outcomes | ARISTOTLE warfarin: stroke/SE (%/y) | 1.607 | 1.45 – 1.75 | PASS | fitted | Granger 2011: 1.60 |
| Outcomes | ARISTOTLE warfarin: haemorrhagic stroke (%/y) | 0.468 | 0.4 – 0.55 | PASS | fitted | Granger 2011: 0.47 |
| Outcomes | ARISTOTLE apixaban/warfarin: haemorrhagic stroke HR | 0.511 | 0.45 – 0.57 | PASS | fitted | Granger 2011: 0.51 (0.35-0.75) |
| Outcomes | ARISTOTLE apixaban/warfarin: ischaemic stroke/SE HR | 0.91 | 0.85 – 0.99 | PASS | fitted | Granger 2011: 0.92 (0.74-1.13) |
| Outcomes | ARISTOTLE apixaban: major bleeding (%/y) | 2.131 | 1.9 – 2.35 | PASS | fitted | Granger 2011: 2.13 |
| Outcomes | ARISTOTLE apixaban/warfarin: major bleeding HR | 0.693 | 0.63 – 0.75 | PASS | fitted | Granger 2011: 0.69 (0.60-0.80) |
| Outcomes | ARISTOTLE apixaban/warfarin: stroke/SE HR | 0.794 | 0.66 – 0.95 | PASS | held-out | Granger 2011: 0.79 (0.66-0.95) |
| Outcomes | Warfarin vs no therapy: stroke relative risk | 0.452 | 0.26 – 0.51 | PASS | held-out | Hart 2007: RRR 64 % (49-74 %) |
| Outcomes | Aspirin vs no therapy: stroke relative risk | 0.78 | 0.7 – 0.86 | PASS | fitted | Hart 2007: RRR 22 % (6-35 %) |
| Outcomes | AVERROES aspirin: stroke/SE (%/y) | 3.699 | 3.4 – 4 | PASS | fitted | Connolly 2011: 3.7 |
| Outcomes | AVERROES apixaban/aspirin: stroke/SE HR | 0.449 | 0.4 – 0.5 | PASS | fitted | Connolly 2011: 0.45 (0.32-0.62) |
| Outcomes | AVERROES apixaban/aspirin: ICH ratio | 0.846 | 0.6 – 1.1 | PASS | fitted | Connolly 2011: 11 vs 13 events |
| Outcomes | AVERROES apixaban/aspirin: major bleeding HR | 1.801 | 0.74 – 1.75 | MISS | held-out | Connolly 2011: 1.13 (0.74-1.75) |
| Outcomes | ARTESiA aspirin (burden ~0.2 %): stroke/SE (%/y) | 1.24 | 1.1 – 1.4 | PASS | fitted | Healey 2024: 1.24 |
| Outcomes | ARTESiA apixaban/aspirin: major bleeding HR | 1.801 | 1.6 – 2 | PASS | fitted | Healey 2024: 1.80 (1.26-2.57) |
| Outcomes | ARTESiA aspirin: major bleeding (%/y) | 0.941 | 0.8 – 1.1 | PASS | fitted | Healey 2024: 0.94 |
| Outcomes | ARTESiA apixaban/aspirin: stroke/SE HR | 0.73 | 0.45 – 0.88 | PASS | held-out | Healey 2024: 0.63 (0.45-0.88) |
| Outcomes | ARTESiA apixaban: stroke/SE (%/y) | 0.905 | 0.6 – 1 | PASS | held-out | Healey 2024: 0.78 |
| Outcomes | Thrombo-embolism, persistent (burden 1) vs paroxysmal (burden 0.15) AF, untreated | 1.534 | 1.19 – 1.61 | PASS | held-out | Ganesan 2016: adjusted HR 1.38 (1.19-1.61) |
| Outcomes | Thrombo-embolism at INR 1.5 vs INR 2.0 | 1.378 | 1.3 – 6 | PASS | held-out | Hylek 1996: adjusted OR 3.3 (2.4-4.6); steep rise below 2 |
| Outcomes | ICH at INR 3.7 vs INR 2.5 | 1.094 | 2.3 – 9.4 | MISS | held-out (expected miss) | Fang 2004: adjusted OR 4.6 (2.3-9.4) for INR 3.5-3.9 |
