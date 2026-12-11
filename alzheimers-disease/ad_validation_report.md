# Alzheimer's disease QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1.0 (2026-06; 21 compartments, hours) → **v2.0** (21 ODE states, days; rebuilt) |
| Verdict | **FAIL → PASS (v2).** v1 did not compile; patched, its untreated patient lost 22 MMSE points in a year and every drug scenario was wrong. v2 passes 59/61 calibration, held-out and structural checks (2 documented misses). Shiny: 39/39 renders under 3 input sets, all 8 tabs viewed in Chromium. References: 64/64 PMIDs verified (v1: 30/41). |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `source()` the shipped `.R` file, then patched until it ran. | `mcode()` failed: 10 compartments were listed in `$CAPTURE`. After that, lecanemab dosing failed (`rate = -2` with no modelled duration). |
| ODEs | Ran the patched v1 for 3 years. | Untreated MMSE 28 → 6 in one year and 2.7 at three years; amyloid PET fell untreated (55 → 36 CL), so the baseline was neither steady nor progressing in the right direction. Donepezil drove AChE inhibition to 100 % and ACh to 1,100× baseline, and the solver returned NaN by year 3. Synaptic integrity fell to 10⁻⁹. |
| Scenarios | Ran the 7 v1 scenarios. | "Combination" used `ev_seq`, so donepezil ran for 2 years and memantine afterwards. Memantine was dosed straight into plasma for 2 of 3 years with `KA_MEM` unused. Lecanemab Cp reached 47 g/L (unit error) yet the patient still fell to MMSE 2.8: no clinical effect. APOE4 changed nothing for lecanemab. |
| Calibration | v2: 61 checks in `ad_validate()`, written to `ad_calibration.csv`. | 59/61 pass (30 fitted, 25 held out, 6 structural). |
| Shiny | All 13 outputs forced under 3 input sets in `testServer`; app launched and every tab opened in Chromium. | v1 ran its own Euler model (no mrgsolve) with different parameters and needed `shinydashboard` and `DT`. v2: 39/39 renders, 0 output errors, 8 tabs, sources the model file. |
| Map | Checked direction, inhibition semantics and consistency with the v2 ODEs. | No inhibitory edge was drawn as inhibition (44 now use a tee head); APP → BACE1, Tau → CDK5/GSK3β and ACh → AChE pointed backwards; 3 duplicate genetic edges; PK labels did not match any model (donepezil Kp 0.6, IC50 6 nM). Fixed; verubecestat, ageing, ARIA-E and an ODE-state cluster added; re-rendered (145 nodes, 11 clusters, 0 warnings). |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | 11/41 PMIDs pointed at unrelated papers (retinal pigment tear, nifedipine, upper-airway resistance, dexrazoxane, NMR taste analysis…). Rebuilt from PubMed metadata with all calibration sources: 64/64 verified. |

## 2. Defects found in v1

1. **Not runnable**: compartments in `$CAPTURE`; invalid infusion record.
2. **No valid baseline**: the disease collapsed within a year (MMSE −22/y) while plaque fell untreated.
3. **Unbounded cholinergic state**: ACh degradation × (1 − inhibition) with inhibition → 1 and no saturation.
4. **Unit errors**: AChE IC50 6.7e-6 mg/L compared with a brain amount; lecanemab amount/volume reported as µg/mL × 1000.
5. **Scenario construction**: sequential instead of concurrent combination; memantine bypassed absorption; dosing stopped after 2 of 3 simulated years.
6. **APOE4 and FAD** only scaled monomer clearance by a hand-set 40 %; no age, no natural history, no link to prevalence data.
7. **Calibration claims unverifiable**: the header cited CLARITY-AD, TRAILBLAZER-ALZ 2, Rogers 1998 and Reisberg 2003, but no output was compared with them.
8. 11/41 references wrong; the README described results that the code could not produce.

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Time | Days; `AGE0` + time. Natural history from age 20; trials start from each person's simulated state at entry. | — |
| Aβ kinetics | Clearance 8.3 %/h at 30 y, slowing 2.5-fold over 50 y; production falls with 70 % of that slowing, so monomer and residence time both rise with age. APOE e4 multiplies clearance by 0.92 / 0.72. | Bateman 2006; Patterson 2015; Castellano 2011 |
| Plaque | Seeded growth ∝ M² × residence time × (P + seed) × (1 − P/200); microglial clearance rises with plaque; uptake of monomer lowers CSF Aβ42 ~45 %. | Jansen 2015; Fortea 2024; Villemagne 2013 |
| Soluble aggregates | Shed from plaque, so BACE1 inhibition barely changes them (EPOCH null) while plaque removal and lecanemab binding do. | Egan 2018 |
| Tau | p-tau ∝ aggregates; tangles grow from p-tau² plus an autocatalytic term that is self-sustaining above ~0.3 SUVR, so tau keeps spreading after amyloid removal (anti-amyloid effect ~25-30 %). | Mattsson-Carlgren 2020 |
| Cognition | Neuronal loss from tangles and aggregate toxicity above thresholds; CDR-SB after 15 % reserve; MMSE and ADAS-Cog11/14 linear maps; symptomatic offsets for donepezil (3.75 ADAS points × AChE inhibition) and memantine (gated by severity). | Rogers 1998; Schneider 2011 |
| PK | Donepezil (t½ 79.5 h), memantine (t½ ~70 h), lecanemab (CL 0.434 L/d, V1 3.22 L), donanemab (t½ 12.1 d), verubecestat (assumed t½ ~20 h); antibody brain effect site at 0.2 % of serum. | see references |
| Donanemab completion | Switch to placebo at week 24 or 52 when amyloid < 11 CL, or < 25 CL on two consecutive scans. | Sims 2023 |
| ARIA-E | Probability = 0.437 × Hill(g × peak antibody plaque-removal flux, 26 wk), g = 1 / 1.85 / 16.6 by e4 alleles; 5 parameters fitted to 6 genotype rates. | van Dyck 2023; Sims 2023 |
| Population | IIV on clearance (truncated at ±2 SD), tau, vulnerability, plaque capacity, antibody response. Trial enrolment by APOE quota with each trial's age, MMSE, amyloid and tau criteria. | — |
| Driver | `ad_run`, `ad_pop`, `ad_nat`, `ad_enroll`, `ad_trial`, `ad_donanemab_events`, `ad_aria_prob`, `ad_run_scenarios` (12), `ad_validate`, `main_ad` | — |

## 4. Key v2 results

- **Natural history (population, from age 20):** age at 15 % amyloid positivity among cognitively normal people 62 / 54 / 40 y for e3/e3, e3/e4, e4/e4 (Jansen 2015: 65 / 55 / 40); prevalence 10 % at 50 and 43 % at 90 (10 %, 44 %). APOE e4 homozygotes: 71 % amyloid-positive at 65, median symptom onset 66 y (Fortea 2024: 75 %, 65.1 y). Mean accumulation 3.6 CL/y (Villemagne 2013 ≈ 4.0, held out); 21 y from positivity to dementia (Jansen: 20-30, held out).
- **Clarity AD (virtual, n = 400):** placebo CDR-SB +1.94 at 18 months (1.66); lecanemab − placebo −0.49 (−0.45), amyloid −58.4 CL (−59.1); ADAS-Cog14 −1.65 (−1.44, held out).
- **TRAILBLAZER-ALZ 2 (virtual, with completion rule):** donanemab − placebo CDR-SB −0.56 combined, −0.60 low/medium tau (−0.70, −0.67; both inside the 95 % CIs); amyloid −83 CL; 84 % cleared at 76 weeks (76 %).
- **ARIA-E:** 5.8 / 10.4 / 33.0 % (lecanemab) and 15.7 / 23.3 / 40.5 % (donanemab) by e4 alleles; overall 12.6 % and 23.9 % (12.6 %, 24.0 %).
- **Off treatment (held out):** lecanemab returns half-way to baseline amyloid in 3.9 y (Hayato 2022: ~4); donanemab completers re-cross 24.1 CL after 3.8 y (Shcherbinin 2022: 3.9).
- **EPOCH:** placebo ADAS-cog +8.3 (7.7); verubecestat 12 / 40 mg − placebo −0.17 / −0.20 (observed +0.2 / +0.3, both n.s.) with CSF Aβ −55 % / −76 % (57 %, 79 %).
- **Symptomatic drugs:** donepezil 5 / 10 mg − placebo ADAS-cog −2.38 / −2.91 at 24 weeks (−2.49 / −2.88), 5 % of the effect left after a 6-week washout; memantine −0.26 in mild and −1.36 in moderate AD (−0.17, −1.33); memantine adds −1.4 ADAS points on top of donepezil in moderate AD.

## 5. Remaining misses and limits

- **Positivity to dementia is short.** Years from ~46 CL to CDR-SB 4.5 are 14.3 in the population (Villemagne 2013: 17.0, 95 % CI 14.9-19.9). The typical person takes 16 y; individuals with fast tau or high vulnerability shorten the population median.
- **Post-donanemab re-accumulation is fast at first.** Completers re-accumulate 4.4 CL/y over the first two years (Gueorguieva 2025: 2.4-2.8). Growth from a small residual plaque is exponential in the model; the observed regrowth looks closer to linear. The time to re-cross 24.1 CL (3.8 y) still matches Shcherbinin 2022.
- **Placebo progression in low/medium-tau early AD is slow** (1.48 vs 1.88 CDR-SB at 76 weeks; inside the tolerance band).
- **No plaque-free steady state in adulthood.** With the fitted parameters seeds grow at a net positive rate from early adulthood, so onset is set by seed growth and by between-person clearance. The exact steady state is checked for the seed-free brain only.
- Mortality is not modelled; the early cognitive worsening seen with BACE1 inhibitors is not reproduced; ARIA-H is not modelled.
- Values marked "full text" (Clarity amyloid change and APOE-stratified ARIA, TRAILBLAZER amyloid clearance and ARIA, Rogers 1998 RBC-AChE inhibition and ADAS-cog, Kennedy 2016 CSF reductions) are not in the PubMed abstracts and were taken from the published papers as remembered by the model; they should be rechecked against the PDFs.

## 6. Files

| File | Content |
|---|---|
| `ad_mrgsolve_model.R` | v2 model, driver, scenarios, validation suite (`main_ad()`) |
| `ad_calibration.csv` | 61 checks with observed value, model value, tolerance, source PMID and kind |
| `ad_validation_output.txt` | Console output of `main_ad()` including the 12-scenario table |
| `ad_shiny_app.R` | 8-tab dashboard sourcing the model |
| `ad_qsp_model.dot/.svg/.png` | Mechanistic map v2.0 |
| `ad_references.md` | 64 verified references |

## 8. Independent second validation (same day, separate session)

A second scheduled session (Claude Code, `claude-opus-5-5`, 2026-12-11, session `01Krc5gxQEjWwYyFYeJw4Mhr`) validated v1 in parallel without seeing this work. It built its own v2 and finished minutes after this one had been pushed. Following the Alkaptonuria precedent, **the v2 files above are kept unchanged**; the second session's findings are recorded here as independent confirmation.

**Same diagnosis of v1, reached independently.** The build failed on compartments in `$CAPTURE`. Lecanemab dosing crashed (`rate = -2` with no modelled duration). `ev_seq` ran donepezil and memantine one after the other. The untreated arm had no `evid` column and was silently dropped from every figure and summary. Once patched, untreated MMSE fell from 28 to 5.9 in one year and amyloid fell untreated (55 → 36 CL). Donepezil gave 100 % AChE inhibition, and normalised ACh rose to 1,106 before turning to NaN by year 3. Lecanemab 1–20 mg/kg gave identical results. 11 of the 41 PMIDs were wrong (the same 11).

**Re-run of this v2 by the second session.** `Rscript -e 'source("ad_mrgsolve_model.R"); main_ad(".")'` from a clean copy took 277 s. It gave 59/61 checks, and `ad_calibration.csv` matched exactly (maximum difference in model values 0). The Shiny app was launched and all 8 tabs opened in headless Chromium: 0 output errors, 0 page errors.

**The second session's own v2** (not merged): 19 ODE states, 45/48 checks, 61 verified references and a 9-tab app. Where the two independent models agree and differ:

| Item | This v2 | Second session's v2 | Note |
|---|---|---|---|
| Clarity AD lecanemab − placebo CDR-SB / amyloid | −0.48 / −58.4 CL | −0.45 / −58.2 CL | both fitted |
| Clarity AD ADAS-cog14 (held out) | −1.65 | −1.80 | both inside the CI (−2.27 to −0.61) |
| TRAILBLAZER-ALZ 2 placebo, low/medium tau (obs. 1.88) | 1.48 | 1.42 | **both models under-predict**: a tau-selected cohort declines faster than either model produces once it is fitted to Clarity AD |
| TRAILBLAZER-ALZ 2 placebo, combined (obs. 2.42) | 2.15 | 1.66 | this v2 is closer |
| Donanemab − placebo CDR-SB, combined (obs. −0.70) | −0.56 (fitted) | −0.81 (held out) | both inside the CI |
| Donanemab amyloid at 76 wk | −83 CL (fitted) | −115 CL (held-out miss) | the second model's cohort started ~115 CL |
| Amyloid positivity → dementia (Villemagne: 17.0 y) | 14.3 y (miss) | 18.3 y | the second model fitted this timeline directly |
| Post-donanemab re-accumulation (2.4–2.8 CL/y) | 4.4 CL/y (miss) | 2.8 CL/y | the second model fitted re-accumulation at 78 y with age-dependent primary nucleation |
| ARIA-E, TRAILBLAZER-ALZ 6 modified vs standard titration | — | 13.1 % vs 22.3 % (obs. 13.7 % vs 23.7 %) | the second model made ARIA hazard ∝ (vascular-amyloid stripping rate)², which reproduces the titration effect at equal cumulative exposure |
| Symptomatic effect scaling | — | relief = fraction of the expressed deficit; donepezil +2.1 SMMSE in DOMINO held out (obs. +1.9) | explains why the MMSE effect is larger in moderate-severe AD |

**Open items for a later revision.** (1) Both independent models under-predict TRAILBLAZER-ALZ 2 placebo decline in the low/medium-tau stratum, so this is probably structural: tau-PET selection, not tau level alone, appears to carry faster decline. (2) This v2's two recorded misses (positivity-to-dementia interval and re-accumulation rate) were both met by the second model through age-dependent primary nucleation plus plaque-catalysed secondary nucleation and a plaque capacity. (3) An ARIA hazard that depends on the stripping rate could add the TRAILBLAZER-ALZ 6 titration result as a check.
