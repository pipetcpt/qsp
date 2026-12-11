# Aneurysmal SAH → Delayed Cerebral Ischaemia (aSAH-DCI) QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (39 ODE states, days; numbers from a Python twin) → **v2** (same 39 states; repaired, refitted, R is the only source of numbers) |
| Verdict | **FAIL → PASS (v2).** v1 compiled and ran, but every number in its README came from a Python "transcription" that was a different model (in R, hyponatraemia < 135 mmol/L was 0 % against the quoted 30 %, and SoC DCI was 35 % against 26 %); its effectors started away from their basal steady state, so an uninjured brain drifted to 11 % calibre loss with perpetual spreading depolarisations; `$MAIN` overrode `init()`; clazosentan ran to day 21; and the Shiny lead-time table crashed. v2 passes **30/34** checks (all 7 structural and 5 PK checks), the Shiny app renders **69/69** outputs over three input sets with all 8 tabs opened in Chromium, and **94/94** references verify against PubMed. |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `mread()`/`mcode()` the shipped file; ran all 15 scenarios, 10 knockouts and the 12 analysis functions at N = 900. | Compiled and ran first time. |
| Source of numbers | Compared the R model with `sah_reference_check.py`, the "independent numpy/RK4 transcription" that produced every number in README.md. | **Defect:** the Python file was not a transcription of the R model. It had a per-patient natriuresis propensity with KNAD 6.5 (R: 1.55, no propensity), a fluid-retention propensity, a rebleed term in the outcome model, log-normal clot/IVH variability with different grade means, IVH weight 0.25 on inflammation (R: 0.50) and KHYIN 0.22 (R: 0.30). The R model therefore did not reproduce its own README: hyponatraemia < 135 mmol/L was **0 %** in R against the quoted 30.1 %. |
| Initial state | No-bleed control run for 60 days. | **Defect:** impossible in v1 because `$MAIN` overwrote `init()` (CLOT/IVH were always set from the Fisher grade). Patched, the effectors (ET-1, ROS, PAI-1, Rho-kinase, NO) started at zero although their basal production is not zero, so an uninjured brain drifted to 11 % calibre loss, TCD 61 → 80 cm/s, 2.7 % capillary occlusion and fired spreading depolarisations indefinitely (0.08/day). |
| ODEs | Read every equation; checked units, consistency of `$ODE` and `$TABLE`, scenario timing. | `$TABLE` recomputes the haemodynamics identically. **Defects:** clazosentan, labelled "d1-14" (the CONSCIOUS protocol), was infused to day 21; the DCI endpoint counted ischaemic time as `n × 0.1` days, so it was wrong at any other output step (the Shiny app uses 0.05). |
| PK | Simulated each drug and compared with published exposure. | Nimodipine (first-dose Cmax 48 vs 69 ng/mL; IV 2 mg/h ≈ oral exposure) and milrinone (253 ng/mL at 0.5 µg/kg/min) are plausible. **Defect:** cilostazol CL/F was 5.7 L/h against 0.18 L/h/kg ≈ 12.6 L/h (Bramer 1999), so Css was 2× too high. Clazosentan's absolute concentrations could not be traced to a source (only the exposure-effect is calibrated); recorded as a limitation. |
| Calibration | Re-derived every trial target from the abstracts. | **Defect:** the "clazosentan RR poor outcome ~1.05 (CONSCIOUS-2)" target was attached to the 15 mg/h arm, but CONSCIOUS-2 used 5 mg/h; the 15 mg/h outcome trial is CONSCIOUS-3. The modified Fisher literature range quoted in the README (mF1 6-12 %) is not what the cited source (Frontera 2006) reports (OR 2.2 for grade 4 vs 0-1, 33 % overall). |
| Shiny | All 23 outputs forced under three input sets in `testServer`; app launched and all 8 tabs opened in headless Chromium. | **Defects:** the lead-time table crashed ("row names contain missing values") whenever a monitoring signal never fired; the consumer-share plot divided by zero at t = 0; the PK table and outcome waterfall hard-coded EC50s and coefficients that could drift from the model. |
| Map | Checked direction, inhibition semantics and node labels against the ODEs. | 246 node statements, 23 clusters, 70 tee edges, consistent with the ODEs. Two labels were stale (clazosentan Emax, cilostazol). |
| References | Every PMID fetched from E-utilities and its title compared. | **89/89 genuine** (the repository checker mis-parses this file's bold-title format; a title-aware check found no mismatch). 5 calibration/PK sources added. |

## 2. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Pre-bleed steady state | Effectors start at their basal values; large-artery, microvascular, microthrombosis, autoregulation and SD drives use the **excess over basal**. A no-bleed control (`BLEED = 0`) now has zero drift over 60 days, zero SDs and zero calibre loss. | — |
| Overrides | New `BLEED`, `CLOT0`, `IVH0` parameters; `$MAIN` no longer silently overrides user choices. | — |
| Python features ported into R | Per-patient `NAP` (natriuresis, KNAD 6.5), `FLP` (fluid retention), `REB` (rebleed, outcome β 2.5), log-normal clot/IVH burden with the Python grade means, IVH weight 0.25 on inflammation, KHYIN 0.22. | the v1 README |
| Clazosentan window | `CLZSTOP = 14`. | CONSCIOUS-2/3 |
| Cilostazol PK | `VCIL` 90 → 200 L (V/F), `FCIL` 1 (inside CL/F); `EC50CIL` 600 → 300 so that the effect at the corrected Css is unchanged. Css 661 ng/mL. | Bramer 1999 PMID 10702882 |
| EBI → PAI-1 | New `PAIEBI = 0.5`: early brain injury drives microthrombosis independently of clot. | PMID 18628782, 22890667 |
| Refit | `KSPIN` 0.55 → 0.72 (the drives lost their basal component), `EMXCLZ_ET` 0.70 → 0.65. | CONSCIOUS-1 |
| Endpoints | DCI ischaemic time integrates the real output step; outcome coefficients in one `SAH_OUTCOME_B` list. | — |
| Validation suite | New `sah_validation.R` (34 checks) writing `sah_calibration.csv` and `sah_results_output.txt`. The Python twin and its output were removed. | — |
| Shiny | Lead-time crash and divide-by-zero fixed; EC50s and outcome coefficients read from the model; population tab runs on load; clazosentan slider labelled "to day 14". | — |
| Map | PAI-1 node records the EBI drive; clazosentan Emax and concentration labels updated; re-rendered to SVG and 150 dpi PNG. (A drawn EBI → PAI-1 edge breaks Graphviz 2.43's ranker, so the term is shown in the node label.) | — |
| References | 89 → 94: REACT, SAHaRA, Bramer 1999, Kumar 2025 (nimodipine PK), Zisowsky 2014 (clazosentan PK/PD). | — |

## 3. Key v2 results (N = 900; full output in `sah_results_output.txt`)

| Check | Target | v1 (R) | v2 |
|---|---|---|---|
| no-bleed control: drift over 60 d | 0 | not runnable; 11 % calibre loss once patched | 0 |
| moderate-severe vasospasm, SoC | 66 % | 67.3 % | 67.3 % |
| DCI, SoC | ~30 % | 35.0 % | 28.4 % |
| poor outcome, SoC | 30-35 % | 33.7 % | 30.3 % |
| hyponatraemia < 135 / < 130 | 30-50 / 10-20 % | 0 / 0 % | 30.9 / 5.3 % |
| nimodipine RR poor | 0.67 (0.55-0.81) | 0.80 | 0.81 |
| clazosentan 15 mg/h RR vasospasm / DCI / poor | 0.35 / 0.56 / 1.17 | — | 0.31 / 0.64 / 1.08 |
| clazosentan 5 mg/h RR DCI / poor | 0.83 / 1.16 | — | 0.73 / 1.01 |
| cilostazol RR DCI | ~0.47 | — | 0.55 |
| simvastatin RR poor | ~1.0 | — | 0.96 |
| lumbar drainage RR poor | 0.74 | — | 0.75 |
| transfusion Hb 10 RR poor | 0.88 (0.72-1.09) | — | 0.99 |
| cilostazol Css (100 mg bid) | ~660 ng/mL | 1323 | 661 |

The model's central claims survive the repair: clazosentan removes two-thirds of
moderate-severe vasospasm yet leaves poor outcome unchanged (RR 1.08), the gap is
redundancy (a perfect large-artery block gives poor-outcome RR 0.63) plus the harm
channel (harm off: RR 0.66), and eliminating all DCI lowers poor outcome only to 40 %
of baseline. Oral and IV nimodipine reach the same exposure but IV lowers CPP by 6 mmHg
and loses part of the benefit.

## 4. Known misses and limitations

1. **Modified Fisher gradient far too steep** (mF1 2.5 %, OR mF4 vs 1 ≈ 35 against 2.2 in Frontera 2006). DCI is a threshold function of clot burden; the new clot-independent EBI → PAI-1 term barely flattens it. Structural; not tuned away. The v1 README's "literature mF1 6-12 %" did not match its cited source and was corrected.
2. **DCI without moderate-severe spasm 11 %** against 20-30 % (same cause).
3. **Hyponatraemia < 130 mmol/L 5.3 %** against 10-20 %.
4. **Clazosentan 5 mg/h DCI effect too strong** (RR 0.73 vs 0.83-0.89); 15 mg/h DCI RR 0.64 lies between CONSCIOUS-3 (0.56) and REACT (0.92).
5. **Nimodipine benefit at the edge** of the Cochrane interval (RR 0.81).
6. **Clazosentan concentrations are on a model scale** (Css 2160 ng/mL at 15 mg/h, EC50 400); no absolute plasma concentration could be traced to a source, only the exposure-effect is calibrated.
7. **Induced-hypertension autoregulation hypothesis not supported**: DCI RR 0.76 (impaired) vs 0.80 (intact).
8. The fluid-retention harm term is calibrated to the null outcome, not to pulmonary-complication rates.

## 5. Reference status

89/89 v1 PMIDs are genuine and match their cited titles (`scripts/validate_refs.py` reports false mismatches on this file because it reads the italic journal as the title; a bold-title-aware check found none). Five sources were added: REACT (PMID 39126720), SAHaRA (39655786), Bramer 1999 cilostazol PK (10702882), Kumar 2025 nimodipine PK (41359540), Zisowsky 2014 clazosentan PK/PD (24458541). 94/94 verified.

## 6. How to reproduce

```bash
cd aneurysmal-subarachnoid-hemorrhage
Rscript sah_validation.R          # 34 checks (30 pass), writes sah_calibration.csv and sah_results_output.txt
Rscript -e 'shiny::runApp("sah_shiny_app.R")'
dot -Tsvg sah_qsp_model.dot -o sah_qsp_model.svg && dot -Tpng -Gdpi=150 sah_qsp_model.dot -o sah_qsp_model.png
```

