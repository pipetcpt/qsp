# Atrial fibrillation QSP model: validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-12 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz, PubMed E-utilities |
| Model version | v1 (2026-06-21; 24 compartments, hours) → **v2** (39 ODE states, time in days; rebuilt) |
| Verdict | **FAIL → PASS (v2).** v1 could not be loaded. Patched to run, the untreated patient went from 60 % to 100 % AF burden within a month (ERP pinned at its 100 ms floor), metoprolol peaked at ~6 ng/mL, and the amiodarone run stopped the solver. v2 passes **54/67** checks: 23/23 fitted, 25/38 held out and 6/6 structural. The 13 misses are listed in §5. Shiny: 47/48 renders in `testServer` under 4 input sets; the one non-render is the intended "No drug selected" message. All 9 tabs were opened in Chromium with no Shiny errors. References: 76/76 PMIDs verified (v1: 32/46). |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `Rscript af_mrgsolve_model.R` on v1, then patched until it ran. | `mcode()` failed: all 17 disease compartments were listed in `$CAPTURE`. Patched, the C++ build failed twice: the `IL6_0` parameter clashed with the IL6 compartment's initial-value symbol, and `Cp_METRO_ng` was declared in both `$ODE` and `$TABLE`. Patched again, the scenario driver crashed on the no-dose arm (`could not coerce to ev object`). Initial conditions were assigned in `$MAIN` under `NEWIND <= 1`, overriding `init()`. |
| ODEs | Ran the patched v1 for its scenarios over 2 years. | **No baseline.** With no drug, AF burden went from 0.60 to 0.98 by day 30 and 0.9995 by day 365, and ERP fell from 175 ms to its 100 ms floor. Fibrosis *fell* (0.220 → 0.219) despite persistent AF. **Rate control did nothing measurable:** metoprolol 50 mg BID gave 5.9 ng/mL (central volume 290 L with an hourly ke), and HR settled at 129 vs 146 bpm untreated. **Amiodarone** stopped lsoda (20,000 steps) at default settings; with more steps, ERP climbed to its 320 ms ceiling and QTc to 505 ms. **Apixaban** acted only through a 65 % cap on a stroke "compartment" that relaxed toward an algebraic target. The CHA2DS2-VASc rate was multiplied by an AF term and a thrombin term with no calibration, giving 6.6 %/yr for a score of 4. |
| Science | Compared v1 structure with the literature. | There was no trigger/substrate distinction and no paroxysmal vs persistent behaviour; AF could only progress. There was no cardioversion, ablation, recurrence endpoint, warfarin/INR, digoxin or diltiazem model (the latter two were listed in the README and Shiny), bleeding or ICH model, or virtual population. The AFFIRM "≈50 % AF-free" and ARISTOTLE "RRR 21 %" calibration claims in comments were not produced by the code. |
| Calibration | v2: 67 checks in `af_validate()` (virtual populations of 200), written to `af_calibration.csv`. | 54/67 pass. See §4–5 and the CSV. |
| Shiny | v1: dependencies checked. v2: 12 outputs forced under 4 input sets in `testServer`, then every tab opened in Chromium. | v1 embedded a third, different copy of the model and needed `shinydashboard`, `plotly` and `shinycssloaders` (not installed, so it could not start). v2 sources the model file and uses only base shiny + ggplot2: 47/48 renders (the remaining one is the intended "No drug selected" validation message). In Chromium, 0 Shiny output errors across 9 tabs; the only console error was a 404 for a static resource. `mrgsolve::req` masks `shiny::req`, so the app calls `shiny::req`/`shiny::validate` explicitly. |
| Map | Checked direction, inhibition semantics and consistency with v2. | v1 used `layout=neato` (clusters ignored). Drug blockade was drawn as activation: `diltiazem → ICaL "ICaL block"`, `digoxin → Na/K-ATPase "inhib"`, `metoprolol → adrenergic trigger`, `ivabradine → If "block"`. Ivabradine (not indicated in AF), D-dimer → hypercoagulability and CHA2DS2-VASc → stroke were drawn as causal edges. Re-drawn: 118 nodes, 15 clusters, 175 edges, tee arrowheads for all 36 inhibitions/blockades, dashed grey for associations that are not ODE terms, and all 39 ODE states outlined. |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | 14/46 v1 entries were wrong (e.g. Latini amiodarone PK → a nomifensine paper; apixaban metabolism → a bioactive-glass paper; "Lippi, J Epidemiol Community Health" → a bronchiolitis paper; Frost apixaban PK → no record; Workman 2009 → no record). Rebuilt from PubMed metadata: 76/76 correct, each with a note on how it is used. |

## 2. Defects found in v1

1. Not loadable (compartments in `$CAPTURE`), not compilable once patched (`IL6_0` and `Cp_METRO_ng` clashes), and the scenario runner crashed.
2. No untreated steady state: burden 0.60 → 1.00 and ERP 175 → 100 ms (floor) within months; fibrosis decreased in persistent AF.
3. PK errors: metoprolol ~6 ng/mL at 100 mg/day (expected ~35); the amiodarone run stopped the solver; apixaban had no peripheral compartment and its Css comment did not match the code.
4. Rate control: HR 129 bpm on metoprolol, with no diltiazem or digoxin model despite the README and Shiny listing them.
5. No rhythm-control endpoints: no cardioversion, no ablation, no time-to-recurrence, no population.
6. Anticoagulation: no warfarin/INR model, no bleeding, and stroke risk was an uncalibrated product of AF and thrombin terms.
7. The Shiny app embedded a third model and needed three packages that are not installed.
8. 14/46 references wrong; map semantics inverted for drug blockade.

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Time | Days. Oral drugs carry ka in 1/day; outcomes are cumulative hazards. | — |
| Rhythm mechanism | Wavelength WL = ERP × CV. ERP falls by up to 30 % with electrical remodelling ER and rises with amiodarone/flecainide; CV falls with fibrosis. AF index Q = (LAVI/28)^(1/3)/WL. Initiation = trigger rate × logistic P(sustain │ Q); termination = KOFF/(1+e^((Q−QO)/SO)). dPAF/dt = lon(1−PAF) − loff·PAF, with ER driven by PAF ("AF begets AF"), gives co-existing paroxysmal and persistent attractors. | Moe 1964; Wijffels 1995; Allessie 2002 |
| Electrical remodelling | Onset 1/day in AF and reversal 0.25/day in SR. A separate ER_S tracks patients still in SR since cardioversion, so time to first recurrence (HREC, SURV = e^−HREC) has the early-recurrence window. | Wijffels 1995; Yu 1999 |
| Structural remodelling | Fibrosis grows 0.3 %/yr (+ RF_AF × burden); LA volume relaxes to LAVI_B + 10 × PAF over about 4 months. | Burstein 2008; Jeevanantham 2010 |
| Triggers and ablation | 90 % of triggers arise in the PVs. PVI sets PV conduction to 3 %, which reconnects toward 30 % (τ ≈ 45 days); antral debulking shrinks effective atrial size by ABL_DEB. | Haïssaguerre 1998; Verma 2015 |
| Rate | VR = VR0 × Π(1 − E_drug), with metoprolol (C50 30 ng/mL), diltiazem and digoxin (tissue effect site, lost with exertion) and amiodarone. Mean HR = PAF·VR + (1−PAF)·HR_SR. | Abrahamsson 1990; Farshi 1999 |
| LV function | LVEF relaxes to LVEF_INT − PAF × (DEF_AF + 0.15 × max(VR−90, 0)); NT-proBNP derived from PAF and LVEF. | Prabhu 2017 |
| PK | Metoprolol (CL 60 L/h, F 0.5); diltiazem CD; digoxin 2-cmt (CL 8 L/h); amiodarone 3-cmt with a 7,000 L deep-tissue effect site (terminal t½ 58 days); flecainide (t½ 21 h); apixaban 2-cmt (Cmax/Cmin 165/104 ng/mL); warfarin = Hamberg 2007 S-warfarin + two transit chains → INR; aspirin with irreversible platelet COX-1 and 10-day turnover. Amiodarone inhibits S-warfarin and digoxin clearance. | Latini 1984; Regårdh 1980; Conard 1984; Cirincione 2018; Hamberg 2007; Oetgen 1984; Sanoski 2002 |
| Stroke and bleeding | Ischaemic stroke/SE hazard = R_IS × (0.5 + 0.5·PAF) × (1 − E_anticoag). E_VKA = Emax-INR curve; E_apix = EM·C/(EC50+C); aspirin 22 % × COX inhibition. Major-bleeding and ICH multipliers rise with INR (log-linear), apixaban effect and aspirin. Death = background + case fatality (ischaemic stroke 0.20, ICH 0.45, other major bleed 0.05). | Hart 2007; Hylek 1994/1996; Vanassche 2015; Granger 2011 |
| Virtual patients | Trigger rate lognormal (log-SD 0.9); fibrosis SD 4 %; LAVI SD 5. Patients are screened onto the attractor that matches their AF type, as enrolment would. Warfarin uses an individual dose for INR 2.5 plus weekly AR(1) vitamin-K/adherence noise (gives TTR); apixaban CL/F and S-warfarin CL/EC50 vary between patients. | — |
| Calibration | `af_fit()`: coordinate-wise root finding, one parameter per named target (§4). | — |
| Driver | `af_run` (segments at cardioversion/ablation), `af_std`, `af_make_pop`, `af_trial`, 13 trial emulations `af_t_*`, `af_scenarios` (13), `af_fit`, `af_validate`; the script entry writes `af_scenarios.csv`, `af_calibration.csv` and `af_validation_output.txt`. | — |

**How "held-out" should be read.** Each fitted check set exactly one parameter in `af_fit()`. Held-out checks were never `af_fit()` targets. Structural choices were revised while the check list was visible:
- the persistent trigger rate was re-anchored from SAFE-T placebo to Flec-SL;
- PVC_INF was fixed at 0.30 after it ran to its 0.8 bound;
- R_IS was fixed at 3.4 %/yr and EI_W fitted instead.

Held-out passes are therefore weaker evidence than a prospective prediction. The warfarin RRR vs no therapy (67 %) is close to tautological once R_IS is fixed and EI_W is fitted to the warfarin arm.

## 4. Key v2 results

**Fitted parameters (one each):**
- KOFF 0.818/day (RACE 7)
- persistent T0 0.062/day (Flec-SL untreated)
- EE_AMI 0.369 and ET_AMI 0.463 (SAFE-T amiodarone conversion and median)
- ET_FLE 0.362 (Flec-SL HR)
- ET_MET 0.752 (Kühlkamp HR)
- paroxysmal T0 3.53/day (EARLY-AF AAD arm)
- ABL_DEB 0.109 (STAR AF II)
- RF_AF 0.01 %/yr, at its bound (CARAF 5 y)
- DEF_AF 18.1 points (CAMERA-MRI)
- sd_VKN 0.456 (ARISTOTLE TTR)
- EI_W 0.780, EC_API 52.4 ng/mL, R_MB 1.46 %/yr, BI_API 0.656, BC_W 0.743, BC_API 0.718, R_DTH 3.24 %/yr (ARISTOTLE)
- EV_MET/EV_DIL/EV_DIG 0.33/0.30/0.30 (Farshi)

**Rate control (Farshi 1999, 24-h mean VR).** Fitted: digoxin 78.2 (obs 78.9), diltiazem 80.8 (80.0), metoprolol 77.3 (atenolol 75.9). Held out: digoxin + diltiazem 68.0 (67.3), digoxin + β-blocker 65.0 (65.0), and metoprolol/placebo VR ratio after relapse 0.91 (Kühlkamp 98/107 = 0.92).

**PK (held out).**
- Warfarin dose for INR 2.5: 4.4 mg/day; INR 1.91 after 7 days of 5 mg.
- Amiodarone: warfarin dose −32 % at 200 mg/day (Sanoski ~30 %); digoxin rises ×1.63 (Oetgen ×2).
- Digoxin 0.25 mg trough 0.62 ng/mL.
- Amiodarone 0.84 mg/L at 1 year on 200 mg/day; terminal t½ 58 days.
- Flecainide trough 0.33 mg/L; t½ 21 h. Metoprolol t½ 3.4 h.

**Rhythm.**
- SAFE-T amiodarone conversion 27.5 % (fitted, 27.1) and freedom at 809 days 50.0 % (fitted). Placebo conversion 0.5 % (held out, 0.8).
- Flec-SL on flecainide 69.2 % (held out, 70.2).
- RACE 7: spontaneous conversion in 48 h 68.4 % (fitted, 69).
- EARLY-AF AAD 64.9 % (fitted, 67.8). STAR AF II 58.9 % (fitted, 59).
- DECAAF recurrence rises monotonically with fibrosis stage (held out; the absolute values miss, §5).

**LV and atrium (held out).**
- CAMERA-MRI: rate-control arm +0.5 LVEF points (obs +4.4 ± 13); post-ablation AF burden 1.1 % (1.6 %).
- LA volume −19 % one year after successful ablation.
- NT-proBNP −80 % after successful cardioversion (structural; the AF fold-rise is assumed).

**Anticoagulation.**
- ARISTOTLE (fitted), model vs observed:

  | Outcome (%/yr) | Warfarin | Apixaban |
  |---|---|---|
  | Ischaemic stroke/SE | 1.13 (1.13) | 1.03 (1.03) |
  | Major bleeding | 3.10 (3.09) | 2.13 (2.13) |
  | ICH | 0.80 (0.80) | 0.33 (0.33) |
  | Death | 3.94 (3.94) | — |

  Warfarin TTR 61 % (62.2).
- Held out:
  - Apixaban death 3.68 %/yr (3.52; HR 0.89 → model 0.93).
  - AVERROES apixaban vs aspirin HRs: stroke 0.37 (0.45, 0.32–0.62), major bleeding 1.14 (1.13), ICH 1.17 (11 vs 13 events).
  - Untreated stroke ratio, persistent vs paroxysmal: 1.97 (Vanassche HR 1.83).

**Scenarios** (reference patients, 1 year; `af_scenarios.csv`):
- Persistent AF untreated: VR 93 bpm, LVEF 50.6 %, NT-proBNP 668 pg/mL, stroke/SE 3.3 %.
- Rate control: metoprolol VR 84 bpm, digoxin + metoprolol 72 bpm.
- Apixaban cuts stroke/SE to 1.0 % and raises major bleeding from 1.45 to 2.1 %; warfarin gives 1.0 % and 2.8 %.
- Cardioversion without an AAD: the reference patient recurs. With amiodarone, 62 % are AF-free at 1 year; with flecainide, 22 %; persistent PVI, 68 %.
- Paroxysmal reference: burden 1.6 % untreated; 45 % AF-free on flecainide + metoprolol; 69 % after PVI.

## 5. Misses (held out) and limitations

| Check | Model | Observed | Interpretation |
|---|---|---|---|
| SAFE-T placebo, free at 13 days | 64.6 % | 50 % (median 13 d) | Post-cardioversion trials disagree: SAFE-T placebo recurs much faster than Flec-SL untreated, Kühlkamp placebo or CTAF. Fitting T0 to SAFE-T (first attempt) missed all three others; fitting to Flec-SL misses SAFE-T. Weekly transtelephonic monitoring in SAFE-T probably detected more early recurrences. |
| Kühlkamp placebo relapse at 6 months | 85 % | 59.9 % | Same tension; the relative metoprolol effect (HR 0.72) was fitted. |
| CTAF recurrence on amiodarone at 16 months | 46.5 % | 35 % | CTAF mixed paroxysmal and persistent AF; the emulation uses persistent only. |
| RACE 7 recurrence at 4 weeks | 22.2 % | 30 % | Just below range; the recent-onset phenotype is not fitted beyond KOFF. |
| EARLY-AF recurrence after cryoablation | 30.8 % | 42.9 % | Ablation is too effective in paroxysmal AF once the debulking term needed for STAR AF II is applied. With PVC_INF free, the fit ran to its 0.8 bound (implausible reconnection), so PVC_INF was fixed at 0.30. One debulking parameter cannot serve both populations. |
| DECAAF recurrence by stage (4 checks) | 34/57/81/93 % | 15/33/46/51 % | The monotonic rise is reproduced, but the absolute levels are too high and the fibrosis effect is too steep (C_FIB with a steep logistic sustain term). |
| CARAF progression at 1 year | 1.5 % | 8.6 % | Progression in the model is back-loaded: 5 years was fitted at 21.5 % (24.7), with RF_AF at its lower bound. Early progression in reality also reflects AF-type misclassification and heterogeneous triggers. |
| Hylek INR odds (INR 1.3/1.5/1.7 vs 2.0) | 2.3/1.8/1.4 | 6.0/3.3/2.0 | Case-control odds at low INR imply a VKA effect of more than 83 % at INR 2, but ARISTOTLE (with R_IS 3.4 %/yr) allows a maximum of 78 %. The INR curve shape (I50 0.62, steepness 2.6) is an assumption. |

**Not modelled:**
- AFFIRM / EAST-AFNET 4 / CABANA composite and mortality outcomes (no amiodarone organ toxicity, no HF hospitalisation).
- Sotalol, dronedarone, propafenone, dabigatran, rivaroxaban and edoxaban.
- Individual AF episodes: PAF is a mean-field probability per virtual patient.
- Exercise heart rate beyond the SYMP multiplier.
- Inflammation and oxidative stress (map context only).

## 6. Files

- `af_mrgsolve_model.R`: model, drivers, fit and validation
- `af_shiny_app.R`: 9-tab dashboard (sources the model)
- `af_qsp_model.dot`/`.svg`: map (the 150 dpi PNG is not kept in this folder)
- `af_references.md`: 76 references
- `af_calibration.csv`: 67 checks
- `af_scenarios.csv`: 13 scenarios
- `af_validation_output.txt`: console output

To reproduce: `Rscript af_mrgsolve_model.R` (about 3 minutes).
