# Alzheimer's disease QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1.0 (2026-06; 21 compartments, hours) → **v2.0** (19 ODE states, days; rebuilt) |
| Verdict | **FAIL → PASS (v2).** v1 did not compile; patched, untreated MMSE fell from 28 to 6 within a year and the drug arms were unphysiological. v2 passes 45/48 checks (25 fitted, 20 held-out, 3 structural); the 3 misses are recorded below. Shiny: 51/51 renders under 3 input sets, all 9 tabs viewed in Chromium with no errors. References: 61/61 PMIDs verified (v1: 30/41). |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `source()` the shipped file, then patched until it ran | Build failed: 10 compartments were listed in `$CAPTURE`. After that fix, the lecanemab events used `rate = -2` with no modelled duration, so the run aborted. The donepezil + memantine "combination" used `ev_seq`, which gives the drugs one after the other (2 years each), not together. The control arm had no `evid` column and was silently dropped from every figure and summary. |
| ODEs | Ran patched v1 | Disease rates written per hour on an hourly clock: untreated MMSE 28 → 5.9 at 1 year and synaptic integrity 0.72 → 5×10⁻⁴. Amyloid PET *fell* untreated (55 → 36 CL over 3 years), and ACh *rose* untreated (0.65 → 1.23). Donepezil: brain IC50 6.7×10⁻⁶ mg/L gave 100 % AChE inhibition, and normalised ACh rose to 1,106 (normal = 1), then NaN by year 3. Lecanemab plasma 104,000 µg/mL (≈ 400× real); 1, 2.5, 5, 10 and 20 mg/kg gave identical results. The initial state was hard-coded "MCI" rather than a steady state. |
| Calibration | v2: `ad_validate()`, 48 checks → `ad_calibration.csv` | 45/48 pass |
| Shiny | All 17 outputs forced under 3 input sets in `testServer`; app launched and every tab opened in Chromium | v1 needed `shinydashboard`/`DT` and used a local re-implementation of the model. v2 sources the model file: 51/51 renders, 0 errors, 9 tabs |
| Map | Checked direction, inhibition semantics, duplicates and consistency with v2 | All 168 edges were plain arrows (inhibition/degradation not marked); APP→BACE1, tau→CDK5/GSK3β, ACh→AChE, APP→α-secretase and C99 ran backwards; 3 duplicated edges; PK labels contradicted the model (donepezil IC50 6 nM, Kp 0.6); aducanumab still labelled "approved". Fixed: 37 inhibitory edges (red, tee), directions corrected, PK labels taken from v2, ageing/ARIA-E/ARIA-H/plasma p-tau217/GFAP/NfL/BFCN nodes added, and the 19 ODE states linked to the map nodes they represent. 153 nodes, 10 clusters, no Graphviz warnings |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`) | 11/41 v1 PMIDs pointed at unrelated papers (e.g. retinal pigment epithelial tear, upper-airway resistance syndrome, nifedipine, a work–family conflict study for "Donanemab in Early AD"). Rebuilt from PubMed metadata with all calibration sources: 61/61 verified |

## 2. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Time | Days; disease rates per year; natural history from a healthy steady state at age 30 | — |
| Aβ kinetics | FCR 1.99/day; clearance falls with age (2.5-fold over 50 y) and per APOE ε4 allele; plaque sequesters soluble Aβ42 (CSF Aβ42 output) | Bateman 2006; Patterson 2015; Mawuenyega 2010 |
| Plaque | Age-dependent primary plus plaque-catalysed secondary nucleation, saturable microglial clearance and a capacity of 174 CL; gives the sigmoid time course with an inverted-U rate | Villemagne 2013; Jack 2013 |
| Population | Clearance IIV ω 0.45 (median ETA 0.05) with APOE factors 0.85 per allele (ε4/ε4 0.50) | Jansen 2015 |
| Tau | Plaque above ~71 CL gates neocortical seeding; afterwards growth is ~75 % amyloid-independent, so antibodies barely change tau-PET within 76 weeks | Villemagne 2013; Mintun 2021 |
| Neurodegeneration | Rate ∝ tau^1.5 plus a saturable amyloid term that needs some tau, so A+T− people stay cognitively normal | Jansen 2015 (A+ cognitively normal at 90 y) |
| Symptomatic drugs | Relief is a fraction of the expressed deficit (donepezil ∝ ACh amplification inh/(1−inh); memantine ∝ NMDA occupancy), so the MMSE effect is larger in moderate-severe AD, as DOMINO showed | Birks 2018; Howard 2012 |
| Antibodies | Lecanemab: plaque removal plus protofibril neutralisation; donanemab: plaque removal with the dose-completion rule; label-based PK | van Dyck 2023; Sims 2023; Gueorguieva 2023/2025 |
| ARIA-E | Hazard ∝ (vascular amyloid stripping rate)² × APOE factor (1/1.8/6.3) | Wang 2025; Honig 2024 |
| Driver | `ad_dose`, `ad_treat`, `ad_pop`, `ad_pop_sim`, `ad_enroll`, `ad_trial`, `ad_scenarios` (12), `ad_validate`, `main_ad`; `ad_calibrate.R` | — |

## 3. Key v2 results

- **Natural history (fitted):** 18→46 CL 11.3 y (12.0), 46→118 CL 19.4 y (19.2); dementia 18.3 y after 46 CL (17.0); plaque re-accumulates at 2.8 CL/y after clearance (2.8). The DIAN timeline (amyloid PET → dementia 18 y) was held out: 18.9 y.
- **Population:** age at 15 % amyloid positivity 64/52/37 y for ε3/ε3, ε3/ε4 and ε4/ε4 (Jansen: 65/55/40). Positivity in cognitively normal people is 9.4 % at 50 y and 38.4 % at 90 y (10 % and 44 %; both held out and inside the CIs).
- **CLARITY AD:** placebo CDR-SB +1.68 (1.66), lecanemab −0.45 (−0.45), amyloid −58 CL (−59.1), ARIA-E 12.0 % (12.6 %); ε4 carriers 15.0 % and homozygotes 33.1 % (16.8 %, 34.5 %). Held out: ADAS-cog14 −1.80 (−1.44, CI −2.27 to −0.61), phase 2 amyloid −52 CL (−56), 85 % of ARIA-E within 6 months.
- **TRAILBLAZER-ALZ 2 (held out):** donanemab CDR-SB −0.83 in low/medium tau (−0.67, CI −0.95 to −0.40) and −0.81 combined (−0.70, CI −0.95 to −0.45). ARIA-E 22.3 % (24.0 %); tau-PET difference 0.025 SUVR (0.01). TRAILBLAZER-ALZ 6 (fitted): ARIA-E 22.3 % standard vs 13.1 % modified titration (23.7 %, 13.7 %).
- **Symptomatic:** donepezil MMSE +1.03 (1.05, fitted); held out: ADAS-cog −2.28 (−2.67, CI −3.31 to −2.02), 2 % of the effect left after a 6-week washout, DOMINO donepezil +2.1 SMMSE (+1.9, CI 1.3–2.5). Memantine +1.22 SMMSE (1.2, fitted).

## 4. Misses and limitations

- **TRAILBLAZER-ALZ 2 placebo progression is too slow** (held out): +1.42 (low/medium tau) and +1.66 (combined) vs +1.88 and +2.42. KN was fitted to CLARITY AD; the model does not reproduce the faster decline of a tau-PET-selected cohort, so the donanemab effect is a larger fraction of placebo decline than observed.
- **Donanemab removes too much amyloid** (held out): −115 vs −85 CL at 76 weeks. Model cohorts start at ~115 CL (trial ~105–108) and removal is first-order towards zero. Fitting the 52-week clearance share (68 % vs a "majority") and the −85 CL difference together was not possible.
- **Baseline amyloid in early AD is high** (~115 CL vs ~78 CL in CLARITY AD), because the fitted Villemagne timeline puts dementia at ~118 CL.
- **Plasma biomarkers rebound fast:** after stopping lecanemab, p-tau217 recovers within months; Eisai's PK/PD simulation (Bhagunde 2026) gives a re-accumulation half-life of 1–1.5 years. This was not a validation check because it is itself a model output.
- The CDR-SB→MMSE (30 − 1.45×CDR-SB) and CDR-SB→ADAS-cog mappings are linear assumptions. GFAP, CSF Aβ42 and p-tau217 are scaled outputs, not assay-calibrated.
- Lecanemab and donanemab PK constants come from labelling and the donanemab half-life; immunogenicity and body-weight covariates are not modelled. The lecanemab q4w maintenance and SC regimens and long-term (>18 month) benefits are extrapolations.
- Aducanumab, BACE inhibitors (verubecestat) and solanezumab appear in the map and references only.
