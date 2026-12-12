# Atopic dermatitis QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-12 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.42, PubMed E-utilities |
| Model version | v1 (2026; 20 compartments in "days") → **v2** (30 ODE states, time in days; rebuilt) |
| Verdict | **FAIL → PASS (v2).** v1 could not be loaded; patched to run, untreated EASI rose from 29 to 4,991 (the scale stops at 72), dupilumab did not lower EASI and itch stayed at 10/10. v2 passes 50/65 checks (12/13 fitted, 34/48 held-out, 4/4 structural); the 15 misses are listed in §5. Shiny: 45/45 renders under 3 input sets, 9 tabs viewed in Chromium with no errors. References: 61/61 PMIDs verified (v1: 15/52). |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `Rscript ad_mrgsolve_model.R` on v1, then patched until it ran. | `mcode()` failed: all 20 compartments were declared in both `$CMT` and `$INIT`, and `EASI` (a compartment) was in `$CAPTURE`. Patched, the C++ build failed (`capture` re-declared `Eos_blood` and other states). Patched again, the scenario runner crashed (`c(NULL, ev)` is not an event object). |
| ODEs | Ran the patched v1 for its 6 scenarios. | No steady state: with no drug, EASI went 29 → 62 (day 7) → 1,310 (day 28) → 4,991 (day 364), TARC 3,500 → 12,500 and IgE 2,000 → 56,325, because every production term was scaled to a baseline the loss term could not hold. Dupilumab: IL-4Rα occupancy 99.99999 % after one dose (nM conversion error, Kd 0.027 nM with Cp in µg/mL×1000), yet EASI 29.2 at week 16 and NRS 10 throughout. Upadacitinib CL was 38 L/**day** instead of ~45 L/**hour** (Cavg 618 ng/mL vs ~14), so it took EASI to 0.5 in 16 weeks. Nemolizumab ran EASI up to 4,951 like the untreated arm. The README "week-16" table (e.g. dupilumab EASI-75 45 %, IGA 35 %) was not produced by the code; responder rates came from one deterministic patient (0 or 100 %). |
| Science | Compared v1 structure with trials. | No placebo response, no patient heterogeneity, no non-type-2 inflammation (so a JAK inhibitor could not outperform dupilumab for a reason), TCS as a fixed STAT6 cut, no withdrawal/relapse behaviour, no IL-13 antibodies despite listing them, and the README cited "Rising Up" for the global upadacitinib trials (those are Measure Up 1/2). |
| Calibration | v2: 65 checks in `ad_validate()` (virtual phase 3 population), written to `ad_calibration.csv`. | 50/65 pass. See §4-5 and the full list. |
| Shiny | All 15 outputs forced under 3 input sets in `testServer`, then the app launched and every tab opened in Chromium. | v1 embedded a second copy of the broken model and needed `shinydashboard`, `plotly` and `DT`. v2 sources the model file and uses base shiny + ggplot2: 45/45 renders, 0 output errors, 0 page errors across 9 tabs. (`mrgsolve::req` masks `shiny::req`; the app calls `shiny::req` explicitly.) |
| Map | Checked direction, inhibition semantics and consistency with v2. | Drug blockade was drawn with ordinary arrowheads (`Tralokinumab -> IL13Ra1 "block IL-13"`; tralokinumab binds IL-13, not IL-13Rα1), STAT6 → filaggrin suppression was an activation arrow, eosinophils flowed from tissue to blood, trial names (SOLO, ECZTRA, Rising Up) and a "TARC → EASI correlation" were drawn as causal edges, and `splines=ortho` hid edge labels. Re-drawn: 115 nodes, 14 clusters, tee arrowheads for all 33 inhibitions/blockades, dashed grey for associations not in the ODEs, every ODE state outlined. |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | 37/52 v1 entries were wrong or unverifiable (e.g. "SOLO" → no match, lebrikizumab → a PCR paper, nemolizumab → a falls-prevention trial, a "dupilumab QSP" paper → an SGLT-2 cardiology study, 1 apparently fabricated). Rebuilt from PubMed metadata with all calibration sources and a note on how each is used: 61/61 correct. |

## 2. Defects found in v1

1. Not loadable (compartments in `$CMT` and `$INIT`, compartment in `$CAPTURE`); not compilable once patched; scenario runner crashed.
2. No untreated steady state (EASI 29 → 4,991; TARC, IgE, eosinophils and SkinInfl all diverged).
3. Unit errors: upadacitinib CL per day instead of per hour (≈24× overexposure); dupilumab µg/mL → nM conversion inflated occupancy to 100 % after one dose.
4. Dupilumab had no clinical effect (EASI 29.2 at week 16, NRS 10); nemolizumab arm diverged; upadacitinib cleared every patient.
5. One deterministic patient, so "responder rates" were 0 or 100 %; no placebo, no heterogeneity, no relapse.
6. Shiny app embedded a second, different broken model; README results were not model outputs.
7. 37/52 references wrong or unverifiable; map semantics inverted for drug blockade.

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Time | Days. Oral JAK inhibitors with ka in 1/day (Tmax 3.5 h and 1.25 h). | — |
| Fixed point | Every PD state normalised to 1 at the patient's untreated baseline (barrier to B0); exogenous shares (allergen/irritant `EX_A`, intrinsic Th2 `EX_T`, intrinsic Th22/Th17 `EX_TN`) give each feedback loop a gain < 1, so the untreated patient is an exact, unique, stable fixed point (drift 0 over 10 years for any phenotype) and disease relapses after drug withdrawal. | — |
| Barrier / microbiome / alarmins | Barrier integrity B relaxes to a target lowered by IL-4/IL-13 signalling and scratching; S. aureus rises with barrier breach and IL-4/13 (AMP suppression); alarmins (TSLP/IL-33) from breach, S. aureus and scratch drive ILC2, Th2 and Th22/Th17. TEWL = 8 + 30 × (1 − B). | Howell 2009; Callewaert 2020; Kim 2013 |
| Type-2 axis | IL-4/IL-13 from Th2 (70 %) and ILC2; IL-13 carries 90 % of skin IL-4Rα signalling. Dupilumab blocks IL-4Rα (both cytokines); tralokinumab/lebrikizumab neutralise IL-13; JAK1 inhibitors block downstream. TARC, IgE plasma cells (35 % long-lived) and eosinophils (IL-5 production vs STAT6-dependent homing) follow. | Tsoi 2019; Oetjen 2017 |
| Heterogeneity | φ (type-2 share of lesional drive) ~ Beta(mean 0.33, concentration 4); the rest is JAK-sensitive but IL-4Rα-insensitive. Dupilumab still lowers it indirectly (barrier, S. aureus, alarmins). | fitted to SOLO |
| Itch | Itch = persistent neural share (54 %, halved by JAK1 block) + IL-31 (80 %, 70 % IL-4-inducible), neuronal IL-4Rα (10 %) and lesion (10 %); scratching damages barrier, feeds alarmins and adds 40 % of the lesional drive (Koebner, lichenification). | Stott 2013; Feld 2016; Oetjen 2017 |
| Dupilumab PK | 2-compartment, linear + Michaelis–Menten (target-mediated) elimination, F 64 %, ka 0.30/d; skin effect site ke0 0.12/d. Trough 71 mg/L at 300 mg Q2W (label 73), 11.5 weeks to LLOQ (label 10-13). | Kovalenko 2020; label |
| Other drugs | Tralokinumab, lebrikizumab, nemolizumab 1-compartment with label CL/V/F; upadacitinib CL/F 45.5 L/h, Vss/F 294 L; abrocitinib t½ 3.5 h. | labels; Klünder 2019; Ismail 2023; Peeva 2018 |
| Background care | Emollient/placebo-context effect (per-patient Beta, mean 0.25) on lesions and (×0.81) on itch; TCS cuts the lesional drive by 45 % with use falling as lesions clear. | fitted to placebo arms and CHRONOS |
| Virtual trials | True baseline EASI lognormal; enrolment on noisy observed EASI ≥ 16 (regression to the mean appears by itself); visit noise log-SD 0.38 on EASI, SD 0.5 on weekly-mean NRS; IGA 0/1 ≈ observed EASI ≤ 5.95. | — |
| Calibration | `ad_fit()`: coordinate-wise root finding, one parameter per named target (11 parameters, 11 targets; W31 fixed at its plausible upper bound). | see §4 |
| Driver | `ad_run`, `ad_std` (label regimens), `ad_make_pop`, `ad_trial`, `ad_summ`, `ad_scenarios` (12), `ad_fit`, `ad_validate`; script entry → `ad_scenarios.csv`, `ad_calibration.csv`, `ad_validation_output.txt`. | — |

**How "held-out" should be read.** Fitted checks each set exactly one parameter in `ad_fit()`. Held-out checks were never targets of `ad_fit()`. The assumed structural weights (loop weights, exogenous shares, rate constants) were, however, adjusted by hand over five rounds while the whole check list was visible, mainly to give the untreated state a unique fixed point, to slow dupilumab's itch onset and to speed JAK-inhibitor onset. Held-out passes are therefore weaker evidence than a prospective prediction would be.

## 4. Key v2 results

- **Dupilumab (SOLO 1/2, fitted on EASI-75, IGA and mean itch change).** EASI-75 50.8 % (pooled 47.5), IGA 0/1 39.8 % (37), itch change −47.6 % (−51/−44). Held out: QW 52.3 % (no better than Q2W, as observed), itch ≥4 42.3 % (41/36), mean EASI change −67.7 % (−72/−67), Thaçi dose ranging 300 mg Q4W −64.7 % (−64) and 200 mg Q2W −66.3 % (−65), Heads Up week-2 EASI-75 13 % (17.4).
- **Biomarkers (held out).** TARC −77 % at week 16, IgE −41 % at week 16 and −61 % at week 52 (gradual, within −25 to −77 %), eosinophils +24 % at week 4 then −17 % at week 52 (transient rise, then decline, as in Wechsler 2022).
- **TCS (CHRONOS).** Placebo + TCS EASI-75 26.3 % (fitted to 23); dupilumab + TCS 64.2 % (held out, 69).
- **IL-13 antibodies.** Tralokinumab 31.8 % (fitted, 29.1); IGA 24.5 % held out (19). Lebrikizumab 40 % held out vs 55.5 % — **miss** (see §5).
- **JAK inhibitors.** Upadacitinib 15 mg 66.7 % (fitted, 65); 30 mg 81.3 % held out (76.5; 0.3 above the upper bound). Abrocitinib 200 mg 62 % (fitted); 100 mg 48.5 % held out (42). Abrocitinib itch ≥4 57.8 % / 47.9 % held out (55.3 / 45.2). Upadacitinib week-2 EASI-75 41.5 % (43.7) and week-1 itch −37 % (−31) held out.
- **Nemolizumab.** 0.1 mg/kg itch −44 % (fitted, −44); EASI change at 0.5 mg/kg −40 % held out (−42); ARCADIA nemolizumab − placebo +8.5 points held out (+14.9/+12.5).
- **Withdrawal (SOLO-CONTINUE, held out).** EASI-75 maintained at week 36: continued Q2W 79.7 % (71.6), Q8W 67.7 % (54.9; miss), placebo 34.3 % (30.4) — relapse emerges from Th2/alarmin persistence and dupilumab washout.
- **Typical patient (EASI 30, φ 0.33), week 16.** Untreated 30 · emollient 19.3 · TCS 12.5 · dupilumab 8.6 · dupilumab + TCS 6.5 · tralokinumab 11.8 · lebrikizumab 10.3 · nemolizumab + TCS 10.7 · upadacitinib 15/30 mg 6.1/4.1 · abrocitinib 200 mg 6.1; dupilumab stopped at week 16 → EASI 17.0 at week 52.

## 5. Remaining misses and limits

| Check | Model | Observed | Interpretation |
|---|---|---|---|
| ADvocate lebrikizumab EASI-75 | 40 % | 55.5 % | Lebrikizumab blocks a subset of the pathway dupilumab blocks, so the model cannot make it better than dupilumab (50.8 %). The ADvocate − SOLO difference is cross-trial (ADvocate placebo was 17 %, different era and population). An honest structural limit; not forced. |
| vIGA/IGA 0/1 on JAK inhibitors (MU 15/30 mg, JADE 200 mg) and on TCS arms (CHRONOS) | 55/72/51 %; 20/53 % | 43.5/57/41 %; 12/39 % | IGA is approximated by an EASI cut-off fitted on dupilumab. In the trials, JAK and TCS arms reach EASI-90 more often than IGA 0/1; residual erythema/induration grading is not represented. |
| Upadacitinib 30 mg EASI-75 | 81.3 % | 76.5 % (80/73) | 0.3 points above the range; the 15 → 30 mg step (+14.7) is steeper than observed (+11.5). |
| Heads Up: upadacitinib − dupilumab at week 16 | +30.5 points | +9.9 | Model dupilumab is calibrated to SOLO (47.5 %); the Heads Up dupilumab arm reached 61 %. Cross-trial difference. |
| Heads Up: dupilumab week-1 itch | −19 % | −8.8 % | Still too fast despite the skin effect compartment; a slower ke0 would delay week-2 EASI response below the observed 17 %. |
| Nemolizumab 0.5 / 2.0 mg/kg itch | −49 / −51 % | −60 / −63 % | With 54 % of itch fitted as persistent (to match dupilumab's −48 %), IL-31RA blockade cannot exceed ~−50 % even with W31 at its bound (0.8). The phase 2 used a VAS in itch-selected patients; the conflict is not resolved. |
| ARCADIA absolute EASI-75 / IGA | 34.8 / 25.8 % | 43 / 37 % | ARCADIA placebo + TCS (29.5 % EASI-75, 25.5 % IGA) responded better than CHRONOS placebo + TCS (23 %, 12 %); the difference vs placebo is reproduced (+8.5, range 7-21). |
| SOLO-CONTINUE Q8W | 67.7 % | 54.9 % | Low troughs on Q8W still keep enough IL-4Rα blockade in the model; the effect-site EC50 is fitted only on 100 mg Q4W. |
| Placebo itch ≥4-point | 16.7 % | 11-12 % | 0.7 above the range; the placebo itch effect was fitted on the nemolizumab phase 2 VAS (−21 %). |

Other limits: φ is not a measurable biological fraction (it is the share of the lesional drive that IL-4Rα blockade does not reach directly; its fitted mean of 0.33 is low because dupilumab also lowers the rest indirectly). Antibody skin penetration is a single effect compartment. No anti-drug antibodies, weight-based PK covariates, paediatric dosing, safety endpoints (conjunctivitis, herpes zoster, lipids, platelets), infections, flares as discrete events, or long-term disease modification. Tralokinumab, lebrikizumab and nemolizumab PK are 1-compartment approximations of label values, and abrocitinib CL/F and V/F are assumptions consistent with its half-life.

## Full check list (`ad_calibration.csv`)

| Area | Check | Model | Range | Result | Type | Source |
|---|---|---|---|---|---|---|
| Structural | Untreated EASI drift over 10 y (abs) | 0 | 0 – 1e-06 | PASS | structural | exact fixed point by construction |
| Structural | Untreated drift, extreme phenotype (EASI 55, PHI 0.5, B0 0.3) | 0 | 0 – 1e-06 | PASS | structural | fixed point for any phenotype |
| Structural | Baseline TEWL (g/m2/h) at B0 0.45 | 24.5 | 20 – 30 | PASS | held-out | AD lesional TEWL ~20-40 vs ~8 healthy |
| PK | Dupilumab 300 mg Q2W steady-state trough (mg/L) | 71.441 | 55 – 95 | PASS | fitted | Label: 73.3 +/- 40.0 mg/L |
| PK | Dupilumab single 300 mg SC Tmax (days) | 5 | 3 – 7 | PASS | held-out | Label: Tmax 3-7 days |
| PK | Dupilumab: weeks from last ss dose to < LLOQ 0.078 mg/L | 11.5 | 8 – 14 | PASS | held-out | Label: 10-13 weeks |
| PK | Tralokinumab 300 mg Q2W ss trough (mg/L) | 99.077 | 70 – 130 | PASS | held-out | Label: 98.0 +/- 41.1 mg/L |
| PK | Upadacitinib 15 mg AUC24,ss (ng.h/mL) | 323.326 | 250 – 420 | PASS | structural | Klunder 2019 CL/F 53.7 L/h (healthy) +18 % AD exposure (Ismail 2023) |
| PK | Upadacitinib Tmax (h) | 3.5 | 2 – 4 | PASS | held-out | Label: Tmax 2-4 h (ER) |
| PK | Abrocitinib terminal t1/2 (h) | 3.502 | 2.8 – 5.2 | PASS | structural | Peeva 2018: 2.8-5.2 h |
| PK | Abrocitinib Tmax (h) | 1.25 | 0.3 – 1.5 | PASS | held-out | Peeva 2018: <= 1 h |
| Population | Mean observed baseline EASI (enrolled, EASI >= 16) | 31.89 | 29 – 36 | PASS | held-out | SOLO 1/2: mean 33 |
| Population | Mean baseline peak-pruritus NRS | 7.06 | 6.6 – 8 | PASS | held-out | SOLO 1/2: mean ~7.4 |
| Placebo | Placebo EASI-75 wk 16 (%) | 15.833 | 10 – 17 | PASS | fitted | SOLO 1/2 15/12; MU 16/13; JADE 12/10; ADvocate 16/18 |
| Placebo | Placebo IGA 0/1 wk 16 (%) | 11.5 | 5 – 13 | PASS | held-out | SOLO 10/8; MU 8/5; JADE 8/9 |
| Placebo | Placebo itch NRS >= 4-point improvement wk 16 (%) | 16.695 | 6 – 16 | MISS | held-out | SOLO 12/10; JADE MONO-2 11.5 |
| Dupilumab | Dupilumab Q2W EASI-75 wk 16 (%) | 50.833 | 42 – 53 | PASS | fitted | SOLO 1/2: 51/44 (pooled 47.5) |
| Dupilumab | Dupilumab Q2W IGA 0/1 wk 16 (%) | 39.833 | 33 – 41 | PASS | fitted | SOLO 1/2: 38/36 (IGA cut on EASI) |
| Dupilumab | Dupilumab QW EASI-75 wk 16 (%) | 52.333 | 44 – 55 | PASS | held-out | SOLO 1/2: 52/48 |
| Dupilumab | Dupilumab QW - Q2W EASI-75 (points) | 1.5 | -5 – 6 | PASS | held-out | SOLO: QW no better than Q2W (+2.5) |
| Dupilumab | Dupilumab Q2W itch NRS >= 4 wk 16 (%) | 42.327 | 31 – 46 | PASS | held-out | SOLO 1/2: 41/36 |
| Dupilumab | Dupilumab Q2W mean % itch NRS change wk 16 | -47.598 | -52 – -43 | PASS | fitted | SOLO 1/2 LS mean -51.0/-44.3 |
| Dupilumab | Dupilumab Q2W mean % EASI change wk 16 | -67.668 | -78 – -60 | PASS | held-out | SOLO 1/2 LS mean -72/-67; Thaci 2016 -68 |
| Dupilumab | Thaci 2016: 100 mg Q4W mean % EASI change | -45.019 | -52 – -38 | PASS | fitted | Thaci 2016: -45 (SE 5) |
| Dupilumab | Thaci 2016: 300 mg Q4W mean % EASI change | -64.683 | -72 – -56 | PASS | held-out | Thaci 2016: -64 (SE 5) |
| Dupilumab | Thaci 2016: 200 mg Q2W mean % EASI change | -66.349 | -73 – -57 | PASS | held-out | Thaci 2016: -65 (SE 5) |
| Dupilumab | Thaci 2016: placebo mean % EASI change | -27.207 | -30 – -10 | PASS | held-out | Thaci 2016: -18 (SE 5); SOLO LS mean -31/-38 |
| Biomarker | Dupilumab median % change serum TARC wk 16 | -76.649 | -89 – -60 | PASS | held-out | Hamilton 2021: AD -24.8 to -88.6 across studies; SOLO ~-80 |
| Biomarker | Dupilumab median % change IgE wk 16 (smaller than wk 52) | 20.047 | 5 – 60 | PASS | held-out | Hamilton 2021: IgE falls gradually |
| Biomarker | Dupilumab median % change IgE wk 52 | -61.4 | -77 – -25 | PASS | held-out | Hamilton 2021: -24.8 to -76.7 |
| Biomarker | Dupilumab mean eosinophil % change wk 4 (transient rise) | 24.44 | 0 – 35 | PASS | held-out | Wechsler 2022: 434-600 -> 410-710 /uL at wk 4 |
| Biomarker | Dupilumab mean eosinophil % change wk 52 (back to <= baseline) | -17.22 | -40 – 5 | PASS | held-out | Wechsler 2022 / Hamilton 2021: decline to baseline or lower; median 0 % |
| TCS | CHRONOS placebo + TCS EASI-75 wk 16 (%) | 26.333 | 19 – 27 | PASS | fitted | Blauvelt 2017: 23 |
| TCS | CHRONOS placebo + TCS IGA 0/1 wk 16 (%) | 19.833 | 8 – 17 | MISS | held-out | Blauvelt 2017: 12 |
| TCS | CHRONOS dupilumab Q2W + TCS EASI-75 wk 16 (%) | 64.167 | 60 – 75 | PASS | held-out | Blauvelt 2017: 69 (QW 64) |
| TCS | CHRONOS dupilumab Q2W + TCS IGA 0/1 wk 16 (%) | 53 | 32 – 47 | MISS | held-out | Blauvelt 2017: 39 |
| IL-13 | ECZTRA 1/2 tralokinumab EASI-75 wk 16 (%) | 31.833 | 24 – 34 | PASS | fitted | Wollenberg 2021: 25.0/33.2 |
| IL-13 | ECZTRA 1/2 tralokinumab IGA 0/1 wk 16 (%) | 24.5 | 13 – 25 | PASS | held-out | Wollenberg 2021: 15.8/22.2 |
| IL-13 | ADvocate 1/2 lebrikizumab EASI-75 wk 16 (%) | 40 | 50 – 61 | MISS | held-out | Silverberg 2023: 58.8/52.1 |
| IL-13 | ADvocate 1/2 lebrikizumab IGA 0/1 wk 16 (%) | 32 | 30 – 45 | PASS | held-out | Silverberg 2023: 43.1/33.2 |
| JAK | Measure Up 1/2 upadacitinib 15 mg EASI-75 wk 16 (%) | 66.667 | 60 – 70 | PASS | fitted | Guttman-Yassky 2021: 70/60 |
| JAK | Measure Up 1/2 upadacitinib 30 mg EASI-75 wk 16 (%) | 81.333 | 72 – 81 | MISS | held-out | Guttman-Yassky 2021: 80/73 |
| JAK | Measure Up 1/2 upadacitinib 15 mg vIGA 0/1 wk 16 (%) | 55 | 38 – 49 | MISS | held-out | Guttman-Yassky 2021: 48/39 |
| JAK | Measure Up 1/2 upadacitinib 30 mg vIGA 0/1 wk 16 (%) | 72.333 | 51 – 63 | MISS | held-out | Guttman-Yassky 2021: 62/52 |
| JAK | Heads Up: upadacitinib 30 mg EASI-75 wk 2 (%) | 41.5 | 36 – 51 | PASS | held-out | Blauvelt 2021: 43.7 |
| JAK | Heads Up: dupilumab EASI-75 wk 2 (%) | 13 | 11 – 24 | PASS | held-out | Blauvelt 2021: 17.4 |
| JAK | Heads Up: upadacitinib 30 - dupilumab EASI-75 wk 16 (points) | 30.5 | 4 – 18 | MISS | held-out | Blauvelt 2021: 71.0 - 61.1 = 9.9 |
| JAK | Heads Up: upadacitinib 30 mg % itch change wk 1 | -36.958 | -42 – -22 | PASS | held-out | Blauvelt 2021: -31.4 (SE 1.7) |
| JAK | Heads Up: dupilumab % itch change wk 1 | -19.299 | -18 – 0 | MISS | held-out | Blauvelt 2021: -8.8 (SE 1.8) |
| JAK | JADE MONO-1/2 abrocitinib 200 mg EASI-75 wk 12 (%) | 62 | 56 – 67 | PASS | fitted | Simpson 2020: 63; Silverberg 2020: 61.0 |
| JAK | JADE MONO-1/2 abrocitinib 100 mg EASI-75 wk 12 (%) | 48.5 | 36 – 49 | PASS | held-out | Simpson 2020: 40; Silverberg 2020: 44.5 |
| JAK | JADE MONO-1/2 abrocitinib 200 mg IGA 0/1 wk 12 (%) | 51 | 33 – 49 | MISS | held-out | Simpson 2020: 44; Silverberg 2020: 38.1 |
| JAK | JADE MONO-2 abrocitinib 200 mg PP-NRS >= 4 wk 12 (%) | 57.841 | 47 – 64 | PASS | held-out | Silverberg 2020: 55.3 (47.2-63.5) |
| JAK | JADE MONO-2 abrocitinib 100 mg PP-NRS >= 4 wk 12 (%) | 47.892 | 37 – 54 | PASS | held-out | Silverberg 2020: 45.2 (37.1-53.3) |
| IL-31 | Ruzicka 2017: nemolizumab 0.1 mg/kg % itch change wk 12 | -44.344 | -50 – -37 | PASS | fitted | Ruzicka 2017: pruritus VAS -43.7 |
| IL-31 | Ruzicka 2017: nemolizumab 0.5 mg/kg % itch change wk 12 | -49.152 | -66 – -53 | MISS | fitted (bound) | Ruzicka 2017: -59.8 |
| IL-31 | Ruzicka 2017: nemolizumab 2.0 mg/kg % itch change wk 12 | -50.543 | -70 – -56 | MISS | held-out | Ruzicka 2017: -63.1 |
| IL-31 | Ruzicka 2017: placebo % itch change wk 12 | -21.457 | -30 – -12 | PASS | fitted | Ruzicka 2017: -20.9 |
| IL-31 | Ruzicka 2017: nemolizumab 0.5 mg/kg % EASI change wk 12 | -40.294 | -52 – -32 | PASS | held-out | Ruzicka 2017: -42.3 (placebo -26.6) |
| IL-31 | ARCADIA 1/2 nemolizumab + TCS EASI-75 wk 16 (%) | 34.833 | 36 – 50 | MISS | held-out | Silverberg 2024: 44/42 (placebo + TCS 29/30) |
| IL-31 | ARCADIA 1/2 nemolizumab + TCS IGA success wk 16 (%) | 25.833 | 28 – 44 | MISS | held-out | Silverberg 2024: 36/38 (placebo + TCS 25/26) |
| IL-31 | ARCADIA: nemolizumab - placebo EASI-75 (points) | 8.5 | 7 – 21 | PASS | held-out | Silverberg 2024: +14.9 / +12.5 |
| Withdrawal | SOLO-CONTINUE: EASI-75 maintained at wk 36, Q2W continued (%) | 79.667 | 62 – 82 | PASS | held-out | Worm 2020: 71.6 |
| Withdrawal | SOLO-CONTINUE: EASI-75 maintained, Q8W (%) | 67.667 | 45 – 66 | MISS | held-out | Worm 2020: 54.9 |
| Withdrawal | SOLO-CONTINUE: EASI-75 maintained, placebo (%) | 34.333 | 20 – 40 | PASS | held-out | Worm 2020: 30.4 |
