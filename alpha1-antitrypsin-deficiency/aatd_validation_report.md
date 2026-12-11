# Alpha-1 antitrypsin deficiency QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1.0 (2026-06; 20 `$INIT` states, one shared PK compartment) → **v2.0** (26 ODE states, days; rebuilt) |
| Verdict | **FAIL → PASS (v2).** v1 did not compile. Patched to run, augmentation changed nothing at all, every patient reached Metavir F4 within one year, and the emphysema index *improved* over time. v2 passes 30/30 calibration and held-out checks. Shiny: 45/45 renders under 3 input sets, all 8 tabs viewed in Chromium. References: 57/57 PMIDs verified (v1: 8/54). |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | Sourced v1 as shipped, then patched it until it ran. | v1 failed at `mread`: `$ODE` used `self.mtime(0)` and `TIME`, neither of which is available in `$ODE`. |
| ODEs | Ran the patched v1 untreated and on each drug for 5 years. | Everything reached a fixed point by day 364 and never moved again; the only progression left was a constant 0.25 %/yr FEV1 term that no mechanism could change. |
| Scenarios | Ran all 6 v1 scenarios. | Augmentation had **no effect on serum AAT**: `AUG_C1` accumulated to 180 mg/dL while `AAT_C1` stayed at 1.96 mg/dL, because the variable that added it (`AAT_total_input`) was computed and then never used. siRNA and the NE inhibitor did something; the dupilumab-style gene arm drove serum AAT to 30 µM from an arbitrary ×50 scaling. |
| Calibration | v2: 30 checks in `aatd_validate()`, written to `aatd_calibration.csv`. | 30/30 pass (15 fitted, 10 held out, 3 structural, 2 predictions). |
| Shiny | All 15 outputs forced under 3 input sets in `testServer` (including a current-smoking F3 patient on fazirsiran + alvelestat with no augmentation). Then launched the app and opened every tab in Chromium. | v1 embedded a *second copy* of the broken model and needed `shinydashboard`, `plotly`, `DT` and `shinycssloaders`. v2: 45/45 renders, 0 output errors, 8 tabs, sources the model file. |
| Map | Checked direction, inhibition semantics, cluster membership and every quantitative label against the v2 model. | 43 cross-cluster edges were written *inside* other clusters, so Graphviz claimed their tail nodes for the wrong cluster (15 "tail not inside tail cluster" warnings); `splines=ortho` suppressed edge labels; three nodes used `shape=star`, which hid their text; the augmentation PK labels (CL 0.22 L/h, Vd 3.76 L/kg) and the genotype mg/dL ↔ µM conversions were wrong. All fixed, a cluster for the ODE states added, re-rendered (171 nodes, 11 clusters, 0 warnings). |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | 46/54 failed: PMIDs pointing at unrelated papers (autism and ingroup favouritism, boron nitride absorption, Google Trends in COVID-19) and two fabricated titles. Rebuilt from PubMed metadata: 57/57 verified. |

## 2. Defects found in v1

1. **Did not build.** `self.mtime(0)` and `TIME` used inside `$ODE`.
2. **Augmentation therapy did nothing.** The infused drug accumulated in its own compartment and was never added to serum AAT. The entire point of the model — restoring the protease-antiprotease balance — was not connected.
3. **Serum AAT was ~10× too low.** The untreated steady state was 1.96 mg/dL (0.37 µM); PI*ZZ patients run at 20-50 mg/dL (3.8-9.6 µM).
4. **Every patient became cirrhotic within a year.** `Liver_fib` ran from 0.1 to the Metavir 4.0 ceiling in under 12 months and stuck there, in a disease where a minority of adults ever develop advanced fibrosis.
5. **Emphysema reversed.** The elastin repair term exceeded degradation, so the emphysema index fell from 8 % to 4.4 % over 5 years while the patient was untreated.
6. **No disease progression mechanism.** All states were at a fixed point from day 364; FEV1 fell only through an additive constant, so no drug could alter it except through that constant.
7. **GOLD staging was wrong** (`if (FEV1<80) GOLD=1`, and grade 4 unreachable), and the SGRQ formula was invented.
8. 46/54 references wrong; the README advertised 20 compartments and 6 scenarios that did not behave as described.

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Structure | 26 ODE states in days. Endogenous Z-AAT and infused A1PI are **separate** two-compartment pools with separate ELF pools, because the plasma-derived product has a lower anti-NE active fraction than endogenous AAT. | Wewers 1987 |
| AAT PK | CL 0.44 L/d, Vc 3.5 L, Q 1.0 L/d, Vp 3.0 L (terminal t½ ~6 d); endogenous secretion 2.55 µmol/d → 30 mg/dL (5.8 µM); active fractions 0.93 (endogenous) and 0.43 (infused). Reproduces the 126 mg/dL / 13.3 µM trough on 60 mg/kg weekly. | Wewers 1987 |
| ELF | ELF:serum 0.080, equilibration t½ ~5 h: 0.46 µM untreated, 2.1 µM six days after an infusion (observed 1.89). | Wewers 1987 |
| Protease balance | IL-8 → neutrophil → NE → IL-8 loop solved to its fixed point in `$MAIN`, so the untreated patient is a genuine steady state (5-year drift 0). Free NE 103 nM untreated, 43 nM on augmentation. | Hubbard 1991; Gadek 1981 |
| Lung destruction | Saturable in NE (`DMAX_NE` 3.46 g/L/yr, `KM_NE` 100 nM) plus an AAT-independent MMP-12 term, scaled by the tissue still left. Gives -2.18 g/L/yr untreated and -1.36 g/L/yr on A1PI. | Chapman 2015 (RAPID) |
| FEV1 | 0.018 L per g/L of density lost plus 14.6 mL/yr density-independent decline → 50 mL/yr untreated. | NHLBI Registry 1998 |
| Liver | Z-AAT monomer → polymer (globule score 0-9) with slow autophagic turnover (t½ 154 d) → ER stress → ALT, stellate cells, collagen, Metavir stage. A fraction (`IRR_FRAC` 0.40) of established fibrosis is scar that does not regress. | Strnad 2022; Teckman 2001 |
| Fazirsiran | SC depot → RISC effect site (t½ 60 d), Emax 0.93 knockdown of SERPINA1. Serum Z-AAT nadir -87 %, liver Z-AAT -75 %, globule 7.4 → 2.49, ALT 60 → 21 U/L at week 48. | Strnad 2022; Wooddell 2020 |
| Alvelestat | Oral, CL/F 600 L/d, V/F 126 L, Hill 2 inhibition (IC50 0.17 mg/L): 88 % NE suppression at 240 mg bid, clearly less at 120 mg bid, with Aα-Val360 separating the two doses. | Wells 2025 |
| Population | `aatd_pop`: IIV on clearance, Z secretion, neutrophil influx, both destruction terms, baseline density, FEV1, fibrosis stage and hepatic synthesis; optional current smokers. | RAPID entry criteria |
| Driver | `aatd_run`, `aatd_pop`, `aatd_trial`, `aatd_slopes`, `aatd_scenarios` (9 scenarios), `aatd_validate`, `main_aatd` → `aatd_calibration.csv`, `aatd_validation_output.txt` | — |

## 4. Key v2 results

- **Augmentation PK (Wewers 1987):** trough 128.6 mg/dL (observed 126 ± 1) and 13.5 µM anti-NE capacity (observed 13.3 ± 0.1); ELF AAT 0.464 µM untreated (0.46) and 2.12 µM at day 6 (1.89).
- **RAPID:** placebo -2.18 g/L/yr, A1PI -1.36 g/L/yr, difference 0.82 (observed -2.19, -1.45, 0.74 with 95 % CI 0.06-1.42).
- **Virtual RAPID (n = 60/arm, 2 y):** placebo -2.37 ± 0.77, A1PI -1.49 ± 0.53, difference 0.88 g/L/yr.
- **Held out:** Danish-Dutch 250 mg/kg q4wk -1.37 vs observed -1.5; RAPID-OLE delayed start -2.18 then -1.20 after crossover (observed -2.26 → -1.26); FEV1 decline 50 mL/yr (registry 54).
- **Fazirsiran:** serum Z-AAT nadir -87 % (observed ~-90 %), liver Z-AAT -75 % (-83 %), globule score 2.49 (2.3), ALT 21 U/L (normalised), ≥1 Metavir stage improvement in 25 % of a virtual cohort at week 48 (observed 7/15).
- **Trade-off the model predicts:** fazirsiran alone drops ELF AAT to 0.06 µM and raises free NE roughly four-fold, and over 5 years costs ~4.7 g/L of lung density relative to no treatment. Adding augmentation restores the ELF pool. This was not measured in Strnad 2022 and is a prediction, not a validated result.

## 5. Remaining misses and limits

- **AAT turnover.** Clearance was fitted to the augmentation trough (0.44 L/d, terminal t½ ~6 d). That is slower than the 4.5-5.2 d half-life usually quoted and implies a lower absolute synthesis rate than radiolabel estimates (34 mg/kg/d). Relative levels (PI*ZZ ≈ 20 % of normal) are right; absolute turnover is not independently validated.
- **Two placebo arms cannot both be matched.** The model sits at -2.18 g/L/yr, between RAPID (-2.19) and the older Danish-Dutch trial (-2.6, different scanners and cohort). The Danish-Dutch placebo check passes only on a wide tolerance.
- **Fibrosis staging is a knife-edge.** `COL_HOM` sits within 0.7 % of baseline collagen, so the direction of fibrosis change is highly sensitive to that parameter. The fazirsiran regression rate was tuned to the open-label histology of 15 patients, where biopsy sampling error is large.
- **FEV1 benefit of augmentation** is 12 mL/yr in the model; the registry found 27 mL/yr but only in the FEV1 35-49 % subgroup, and RAPID found no spirometric difference.
- **Smoking** is a 2.5× multiplier on neutrophil influx and MMP-12, giving 1.9× faster density loss; it is not calibrated to a specific cohort.
- Exacerbations, DLCO, SGRQ, hepatocellular carcinoma, the SZ/MZ genotypes, inhaled and corrector therapies (lonodelestat, brensocatib, VX-864) and AAV gene transfer beyond a generic expression term appear in the map only. The AAV scenario is off by default (`AAV_SYN = 0`); phase 1 trials reached only a few per cent of the protective level.
