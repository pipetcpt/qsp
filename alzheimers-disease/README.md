# Alzheimer's Disease (AD) QSP Model

**Version 2.0 (validated 2026-12-11).** Rebuilt during scheduled validation; see [ad_validation_report.md](ad_validation_report.md) for what changed and why.

## 질환 개요 (Disease Overview)

알츠하이머병은 치매의 60–80%를 차지하는 가장 흔한 신경퇴행성 질환입니다. 아밀로이드 베타(Aβ42)가 응집해 노인반을 만들고, 이것이 문턱을 넘으면 타우가 신피질로 퍼지며, 타우 병리가 시냅스·신경세포 소실과 인지 저하를 일으킵니다. 아밀로이드 PET 양성은 치매 진단보다 약 17년 앞서 나타납니다. 치료는 증상 치료제(도네페질, 메만틴)와 아밀로이드 제거 항체(레카네맙, 도나네맙)로 나뉘며, 항체 치료는 진행을 약 25–35% 늦추지만 ARIA(아밀로이드 관련 영상 이상) 위험이 있고 APOE ε4 보유자에서 더 높습니다.

Alzheimer's disease is the commonest cause of dementia. Aβ42 aggregates into plaques over about two decades; once plaque passes a threshold, tau tangles spread through the neocortex and drive synaptic and neuronal loss. Amyloid PET becomes positive about 17 years before dementia. Symptomatic drugs (donepezil, memantine) improve cognition modestly; the anti-amyloid antibodies lecanemab and donanemab clear plaque and slow decline by roughly 25–35 % at 18 months, at the cost of ARIA (edema/microhaemorrhage), which is more common in APOE ε4 carriers.

## Model (ad_mrgsolve_model.R)

19 ODE states, time in days, disease rates per year.

| Block | States | Main mechanism |
|---|---|---|
| PK | DON_GUT, DON_C, MEM_GUT, MEM_C, LEC_C, LEC_P, DNM_C, DNM_P | donepezil and memantine oral 1-compartment; lecanemab and donanemab IV 2-compartment |
| Amyloid | ABS, ABO, PLQ | Aβ clearance slows with age and APOE ε4; age-dependent primary plus plaque-catalysed secondary nucleation; saturable microglial clearance; plaque capacity; antibody removal |
| Tau | TAU, PTAU | plaque above ~71 CL gates neocortical tau seeding; tau then self-propagates; plasma p-tau217 tracks soluble aggregates and tau |
| Glia | MIC | microglial/astrocytic activation from plaque and tau (GFAP output) |
| Neurodegeneration | NEU, BFCN | tau-driven loss (amyloid adds a saturable term); CDR-SB = 18 × (1 − NEU); MMSE and ADAS-cog derived |
| Symptomatic | CHE, NME | effect sites for cortical AChE inhibition and NMDA occupancy; symptomatic relief is a fraction of the expressed deficit |
| Safety | VASC, ARIA | antibodies strip vascular amyloid; ARIA-E hazard rises with the square of the stripping rate and with APOE ε4 dose |

Virtual populations (`ad_pop`, `ad_pop_sim`, `ad_enroll`) start from a healthy state at age 30, and trial cohorts are enrolled at a random time inside each trial's eligibility window. `ad_trial` applies the TRAILBLAZER-ALZ 2 dose-completion rule for donanemab. `ad_calibrate.R` re-runs the sequential fits.

### Validation summary

45/48 checks pass (25 fitted, 20 held-out, 3 structural); see `ad_calibration.csv` and `ad_validation_output.txt`.

- Natural history: Villemagne 2013 amyloid timeline (11.3 and 19.4 y vs 12.0 and 19.2 y), plateau (Jack 2013), APOE-specific ages of amyloid positivity (Jansen 2015), and re-accumulation after clearance of 2.8 CL/y (Gueorguieva 2025).
- CLARITY AD: CDR-SB −0.45, amyloid −58 CL and ARIA-E 12.0 % (fitted); ADAS-cog14 −1.8 (held out; observed −1.44, CI −2.27 to −0.61).
- TRAILBLAZER-ALZ 2 (held out): donanemab CDR-SB effect −0.83 (low/medium tau) and −0.81 (combined) vs −0.67 and −0.70; ARIA-E 22.3 % vs 24.0 %. Modified titration ARIA-E 13.1 % vs 13.7 %.
- Symptomatic drugs: donepezil MMSE +1.03 (fitted), ADAS-cog −2.28 and DOMINO +2.1 SMMSE (held out); memantine +1.22 SMMSE.
- Misses: TRAILBLAZER-ALZ 2 placebo progression is too slow (1.42 and 1.66 vs 1.88 and 2.42), and donanemab removes more amyloid than observed (−115 vs −85 CL), partly because the model cohort starts ~10 CL higher.

### Scenarios (APOE ε3/ε4 patient from CDR-SB 3.2 at 70.6 y, 4 years)

| Scenario | ΔCDR-SB 18 mo | ΔCDR-SB 4 y | Amyloid 4 y (CL) | ARIA-E |
|---|---|---|---|---|
| Untreated | 1.57 | 4.77 | 132 | — |
| Donepezil | 1.13 | 4.03 | 132 | — |
| Memantine | 1.31 | 4.34 | 132 | — |
| Donepezil + memantine | 0.89 | 3.64 | 132 | — |
| Lecanemab q2w | 1.06 | 2.59 | 27 | 9.6 % |
| Lecanemab q2w → q4w after 18 mo | 1.06 | 2.59 | 36 | 9.6 % |
| Donanemab (standard) | 0.66 | 2.16 | 2 | 17.5 % |
| Donanemab (modified titration) | 0.67 | 2.16 | 2 | 9.7 % |
| Lecanemab + donepezil | 0.67 | 2.05 | 27 | 9.6 % |
| Lecanemab, APOE ε4/ε4 | 1.39 | 2.89 | 39 | 42.9 % |
| Lecanemab from CDR-SB 9 | 1.78 | 3.81 | 30 | 12.9 % |
| PSEN1/APP carrier, untreated | 1.70 | 4.99 | 172 | — |

These are model predictions for a single typical patient, not clinical advice. Long-term effects beyond 18 months are extrapolations.

## Files

| File | Content |
|---|---|
| `ad_qsp_model.dot/.svg/.png` | Mechanistic map: 153 nodes, 10 clusters, inhibitory edges in red with tee heads, dashed links from the ODE states |
| `ad_mrgsolve_model.R` | mrgsolve model, dosing, virtual population, trials, scenarios, `ad_validate()`, `main_ad()` |
| `ad_calibrate.R` | Calibration script (sequential fits) |
| `ad_shiny_app.R` | 9-tab Shiny app (patient profile, PK, pathology PD, clinical endpoints, scenario comparison, biomarkers, ARIA-E risk, natural history, validation) |
| `ad_references.md` | 61 references, all PMIDs verified against PubMed |
| `ad_calibration.csv`, `ad_validation_output.txt` | Validation results |
| `ad_validation_report.md` | Validation report |

Run: `Rscript ad_mrgsolve_model.R` (validation + scenarios, ~35 s) and `shiny::runApp("ad_shiny_app.R")`.
