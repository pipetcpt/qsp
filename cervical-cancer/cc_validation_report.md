# Cervical Cancer QSP model — validation report
# 자궁경부암 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-14 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), survival, shiny 1.8 `testServer`, headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (19 ODEs; **did not compile**) → **v2** (25 ODEs, rebuilt; virtual-population trials) |
| Verdict | **FAIL → PARTIAL (v2).** v1 did not compile. v2 compiles and runs every scenario; **41/60 checks** pass (structural/PK 20/20, fitted 9/15, held-out 22/35 — misses listed below, none tuned away). References **75/75** PMIDs verified (v1: 39/63). Shiny 216/216 outputs over 9 input sets, 7 tabs clean in headless Chromium. Map corrected (9 edge semantics) and re-rendered: 164 nodes, 12 clusters. |

To reproduce (from `cervical-cancer/`):

1. Model + 9 scenarios: `Rscript cc_mrgsolve_model.R` (~1 min)
2. Calibration (optional, writes `cc_fit.csv`): `Rscript cc_fit.R > cc_fit_output.txt` (~1.5 h)
3. Checks: `Rscript cc_validation.R > cc_validation_output.txt` (writes `cc_calibration.csv`)
4. Shiny: `LANG=C.UTF-8 Rscript cc_shiny_test.R`, then `shiny::runApp("cc_shiny_app.R")`
5. References: `python3 ../scripts/validate_refs.py cc_references.md`
6. Map: `dot -Tsvg cc_qsp_model.dot -o cc_qsp_model.svg && dot -Tpng -Gdpi=150 cc_qsp_model.dot -o cc_qsp_model.png`

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| **Code (blocking)** | `mcode()` fails: every compartment is declared twice (`$CMT @annotated` **and** `$INIT`), so mrgsolve stops with "Duplicated model names". Removing `$CMT` exposes two more compile errors: the parameters `SCCAg_0`, `HPVload_0`, `CD8T_0` collide with the initial-condition aliases mrgsolve creates for compartments `SCCAg`, `HPVload`, `CD8T`; and nine `if (X < 0) X = 0;` statements assign to read-only state variables inside `$ODE`. **v1 never compiled**, so none of its stated results can have come from this code. The Shiny app embeds a second copy of the model and fails the same way. |
| **Units** | Cisplatin and paclitaxel clearances are in L/h (`CL_CIS = 30 L/h`) but the simulation clock is in days (bevacizumab and pembrolizumab are in L/day), so small-molecule PK ran 24× too slowly relative to the antibodies. Doses were entered as concentrations (`amt = 68/V1`) with no infusion. |
| **Radiotherapy** | `RT_flag` is a scenario-wide constant, so "2 Gy per day" was delivered every day for **730 days** (1,460 Gy). The "LQ" term was a continuous damage pool decaying with a "reoxygenation" rate, not a surviving fraction. |
| **Dynamics once patched** | With the compile errors removed: under CCRT the tumour fell from 40 cm³ to 8×10⁻¹⁵ cm³ by day 49 and the solver then returned **NaN** for every state (log of a vanishing volume in the Gompertz term). The 1L chemo + bevacizumab + pembrolizumab scenario grew **40 → 1,165 cm³** over two years — the chemotherapy kill terms were negligible — and `ev_seq()` delayed bevacizumab until after all chemotherapy had finished (first dose ~day 365). |
| **Baseline** | Not a steady state: SCC-Ag production (0.1 × 40 / 0.25 = 16 ng/mL) disagreed with its initial value (8), the HPV pool relaxed from 5 to 1.6, PD-L1 drifted to its ceiling, CD8 drifted to 1.09 — all without treatment. |
| **Parameters** | SCC-Ag half-life 2.8 days attributed to Gaarenstroom 2000; the measured serum half-life is **2.2 hours** (Yoshimasu 1999). Bevacizumab "binding" removed 45 × 360 × 0.2 ≈ 3,240 ng/mL/day of VEGF from a 0.2 ng/mL pool. None of the trial calibrations stated in the header (GOG-240, KEYNOTE-826/A18, innovaTV 301) was actually fitted or compared. |
| References | 63 entries, **39/63 PMIDs correct**. 18 PMIDs pointed to unrelated papers (e.g. KEYNOTE-A18 → a periprosthetic-joint-infection review; innovaTV 301 → a nephrin autoantibody paper). One citation was fabricated (a "Monk BJ, Toita T, Wu X" KEYNOTE-A18 paper that does not exist; the trial's primary paper is Lorusso 2024). Four more had no verifiable PubMed record or were off-topic (a lapatinib "value meal" editorial cited for mAb PK; a cryptosporidiosis PMID for SCC-Ag surveillance). |
| Map | Renders, but nine edges had the wrong arrow semantics: every "reduce / kill tumour" edge (apoptosis, chemo, ICI, ADC, CD8, TCP) used a normal activating arrow; "hypoxia increases SF" and "repopulation counteracts kill" used inhibition heads the wrong way round; NER "repair adducts" was drawn as activation. SCC-Ag was driven by IL-6 ("acute phase-like") rather than by tumour mass. |

## 2. v2 model · v2 모델

v2 is a new model written from scratch (time in days, tumour in cm³). Full equations are in `cc_mrgsolve_model.R`; the main design choices:

- **PK** from population analyses: free cisplatin (CL 35 L/h, V 20 L, 1-h infusion) driving Pt–DNA adducts (repair t½ 2 d); paclitaxel 2-compartment (3-h infusion); bevacizumab (Lu 2008), pembrolizumab (Ahamadi 2017), tisotumab vedotin (Gibiansky 2022) as 2-compartment antibodies, with an MMAE delay compartment (t½ 2.56 d).
- **Radiotherapy** as discrete fractions (EBRT 1.8 Gy × 25 Mon–Fri + HDR 7 Gy × 4). Kill hazard = Ḋ·(α + 2β·FXD), where `FXD` is the within-fraction dose not yet repaired (repair t½ 1.5 h). This reproduces the acute LQ surviving fraction exactly and the Lea–Catcheside dose-rate effect. Cisplatin adducts raise α by up to 35 %. Accelerated repopulation (0.6 Gy/day dose-equivalent, Withers 1988) switches on through a dose-driven signal with onset ~17–19 days (Huang 2012).
- **Tumour**: chemo-sensitive (`AS`) and chemo-resistant (`AR`, 10 % chemo sensitivity) viable cells, lethally damaged cells (`AD`, cleared with first-order kinetics and still counted in the measured volume), and occult distant micrometastases (`OB`, not irradiated) in locally advanced disease. Growth is Gompertz above 50 cm³ and exponential below it. Bevacizumab reduces growth in proportion to VEGF-A neutralisation; pembrolizumab adds an immune kill proportional to PD-1 occupancy × effector activity, saturating with tumour burden; effector activity is boosted by immunogenic cell death.
- **Biomarkers**: SCC-Ag (t½ 2.2 h, proportional to tumour mass), circulating HPV DNA (released by viable turnover and by clearance of dying cells, t½ ~2 h), free and total VEGF-A.
- **Virtual trials**: lognormal/logit-normal inter-patient variability in growth rate, resistant fraction, immune kill, clearance of dying cells, radiosensitivity α and occult burden. R/M arms are scored by RECIST 1.1 on the sphere-equivalent diameter at each trial's scan interval (q6w or q9w, ±7-day visit window, confirmation where the trial required it); all therapy stops at progression, and death occurs when burden reaches a patient-specific multiple of baseline. LACC arms use Poisson tumour-control probability on the nadir clonogen count (10⁸ clonogens/cm³) for local control and micrometastatic regrowth (> 0.5 cm³) for distant failure, assessed q12w then q24w; LACC overall survival adds an exponential post-recurrence survival with the model's own R/M first-line median.

## 3. Calibration · 보정

`cc_fit.R` (log in `cc_fit_output.txt`, values in `cc_fit.csv`, N = 300 virtual patients per arm, fixed seeds). Medians enter the loss as the fraction event-free at the published median, because KM medians on scan-based event times jump by whole visit intervals.

| Parameter | Value | Fitted to |
|---|---|---|
| `G_med` net growth (≤ 50 cm³) | 0.0122 /d (doubling 57 d) | GOG-240 chemo / chemo+bev, KEYNOTE-826 placebo (joint) |
| `R1L` median resistant fraction, 1L | 0.22 | same |
| chemo potency `K_PT`, `K_PAC` | 0.234, 0.134 /d | same |
| `I_BEV` max growth inhibition | 0.41 | same |
| `KCLR_med` dying-cell clearance | 0.056 /d (t½ 12 d) | same (Huang 2010 reports t½ split at 22 d) |
| `R2L`, `K_ICXK` (2L chemo) | 0.66, 0.32 /d | innovaTV 301 investigator-choice arm |
| `KICI_med` immune kill | 0.0054 /d | KEYNOTE-826 pembrolizumab arm |
| `K_TV` MMAE kill | 0.014 /d | innovaTV 301 tisotumab vedotin arm |
| `FDEATH` lethal burden multiple | 6.4 × baseline | GOG-240 chemo-alone OS |
| `ALPHA_mu` radiosensitivity | 0.34 /Gy (SF2 ≈ 0.45) | EMBRACE-I 5-y local control 92 % |
| `OB_med` occult distant burden | 8 × 10⁻³ cm³ (median, lognormal σ 3) | KEYNOTE-A18 placebo-CCRT 24-mo PFS 57 % |

The first LACC stage was run jointly and drifted to α ≈ 0.57 with 100 % local control (the PFS target was met by inflating the occult burden instead); since local control depends on α alone, stage 7 was re-run sequentially (α from local control, then occult burden from PFS). Both runs are in `cc_fit_output.txt`.

## 4. Checks · 검증 항목 (41/60)

Full table: `cc_calibration.csv`; console log: `cc_validation_output.txt`. Validation populations use different seeds from the fit (N = 500 per arm).

| Group | Pass | Notes |
|---|---|---|
| Structure / code (S1–S10) | 10/10 | Untreated, non-growing patient is an exact fixed point (drift 0); cell mass conserved to 1e-14 under every therapy at once; no negative states; single 2 Gy and 7 Gy fractions match the analytic LQ surviving fraction (1.002, 1.028); protracted delivery kills less (Lea–Catcheside); 73 Gy physical / 84 Gy EQD2; repopulation onset day 17; doses stop at progression. |
| PK (P1–P10) | 10/10 | Bevacizumab t½ 20.8 d, pembrolizumab 25.8 d, tisotumab vedotin 4.2 d, free cisplatin 24 min, paclitaxel AUC 16.5 mg·h/L, pembrolizumab Cmin,ss 29.5 mg/L with 98 % PD-1 occupancy, free VEGF-A 2 % of baseline at bevacizumab trough. |
| Fitted (F1–F15) | 9/15 | All fitted PFS/OS medians within ±0.1 of 50 % event-free. Response rates fall 5–9 points when the population is redrawn (fit vs validation seeds): GOG-240 chemo 29.6 % (36), chemo+bev 41.6 % (48), KEYNOTE-826 pembro 57.4 % (68.1), KEYNOTE-826 placebo 30 % (50.2), investigator-choice chemo 0 % (5.2). |
| Held-out (H3–H27) | 22/35 | KEYNOTE-826 pembro 24-mo OS 52 % (53), GOG-240 bev OS (fraction alive at 16.8 mo 0.52), innovaTV 301 TV OS, KEYNOTE-158 ORR 18 % (14.6), KEYNOTE-A18 PFS HR 0.59 (0.70; CI 0.55–0.89), pembro-CCRT 36-mo OS 82 % (82.6), OS HR 0.60 (0.67), CCRT vs RT alone OS HR 0.77 (CCCMAC 0.81), ctHPV peak in week 1 (Seo 2025), SCC-Ag normal at 3 months in 98 % of progression-free patients. |

### Misses · 미달 항목

| Check | Model | Target | Interpretation |
|---|---|---|---|
| F14 KEYNOTE-826 placebo confirmed ORR | 30 % | 50.2 % | The model cannot give a confirmed (q9w) ORR in KEYNOTE-826 above the unconfirmed (q6w) GOG-240 ORR. Real KEYNOTE-826 controls (mostly carboplatin, 2018–2020, 63 % bevacizumab) responded better than GOG-240 controls; the model has one chemotherapy-sensitivity distribution for both eras. |
| F1, F4, F6, F10 ORR | 0–57 % | 5–68 % | Sampling: the fitted ORR moved 5–9 points between N = 300 and N = 500 populations. ORR is sensitive to the tail of the logit-normal resistant fraction. |
| F5 GOG-240 bev PFS | 0.40 at 8.2 mo | 0.50 | Same compromise as ORR: bevacizumab slows growth during chemotherapy (raising ORR) as much as after it (prolonging PFS). |
| H3, H5, H6 KEYNOTE-826 PFS HR, control OS | HR 0.29; 24-mo OS 26 % | 0.62; 41.7 % | Consequence of F14: the control arm is too weak while the pembrolizumab arm is on target, so hazard ratios are exaggerated. |
| H8, H11, H12 GOG-240 and innovaTV 301 HRs | 0.62, 0.51, 0.42 | 0.77, 0.70, 0.67 | Deterministic tumours make every patient benefit in the same direction; trial HRs are diluted by patients in whom the added drug does nothing. Medians are right, hazard ratios too strong. |
| H10 innovaTV 301 IC chemo OS | 0.39 alive at 9.5 mo | 0.50 | The lethal-burden rule has no post-progression therapy; 2L patients in the trial received further lines. |
| H14 innovaTV 204 ORR | 13 % | 24 % | One TV potency cannot fit both 204 (24 %) and 301 (17.8 %); the model sits below both. |
| H15, H17 KEYNOTE-A18 pembro 24-mo PFS, placebo 36-mo OS | 74.8 %, 63.8 % | 68 %, 74.8 % | Pembrolizumab PFS benefit is slightly too large (HR 0.59 still inside the trial CI); LACC OS uses a single 13.3-month post-recurrence survival, but many pelvic recurrences after CCRT are salvaged. |
| H22 OTT effect | 0.21 %/day | 0.7 %/day | Repopulation at 0.6 Gy/day only costs 0.2 %/day of local control because most patients are far from the TCP threshold. A real OTT effect implies more patients near the edge (wider radiosensitivity spread or hypoxia), which the model does not have. |
| H23 regression vs local control | LC 86 % if ≥ 20 % residual | 53 % | In v2 the dying-cell clearance rate and radiosensitivity are independent, so mid-RT volume barely predicts control. Mayr 2010 and Huang 2010 show they are linked (slow regression = radioresistant tumour). |
| H26 ctHPV after CRT | 15-point PFS gap | 58-point gap | At 3 months ctHPV in the model is still dominated by clearance of dead cells, not by viable residual disease. |

## 5. Findings worth keeping · 주요 발견

- **v1 had never been run.** It failed at `mcode()`, and its Shiny app embedded a second, equally broken copy of the model, so every number in the old README was unsupported. "Compiles" was not checked at authoring time.
- **The SCC-Ag half-life was off by ~30×** (2.8 days vs 2.2 hours). With the correct value SCC-Ag is an instantaneous read-out of tumour mass; it cannot lag treatment by days.
- **Medians are not enough.** The fitted arms reproduce published median PFS and OS, but hazard ratios come out too strong in four held-out comparisons. A deterministic tumour model with lognormal variability gives every patient a shifted curve; trials include non-responders whose curves do not move. Future work: a mixture (responder / non-responder) layer for each drug class.
- **Radiotherapy can be modelled per fraction inside an ODE.** Dose given as a fast bolus plus a repair compartment reproduces the LQ surviving fraction to 0.2 % (2 Gy) and 2.8 % (7 Gy HDR, real Lea–Catcheside loss over a ~1-minute delivery), without switching flags on and off.
- **Population size matters for response-rate calibration.** Response rates moved 5–9 points between N = 300 fit and N = 500 validation populations; fits of ORR should use ≥ 1,000 patients or common random numbers across fit and check.

## 6. Shiny and map

- `cc_shiny_app.R` now `source()`s `cc_mrgsolve_model.R` (one model, not two). 7 tabs: patient profile, PK, PD, clinical endpoints (RECIST diameter ratio, TCP), virtual-trial comparison (KM curves), biomarkers, validation table. `cc_shiny_test.R` renders **216/216** outputs over 9 input sets (all 9 regimens); launched with `runApp` and opened in headless Chromium, all 7 tabs render their plots (14/14 images) with no output errors and no page errors. The first commit attempt found that the app did not even parse under the POSIX locale (Korean column names used as bare identifiers); they are now backtick-quoted, so it parses in any locale. Run under `LANG=C.UTF-8` so the Korean labels display correctly.
- `cc_qsp_model.dot`: kill/reduce edges now use inhibition heads; hypoxia and repopulation now raise the surviving fraction; NER repair inhibits adducts; cisplatin PK relabelled (free vs protein-bound); SCC-Ag driven by tumour mass (t½ 2.2 h) instead of IL-6; new cluster ⑫ for v2 states (resistant clone, dying cells, occult micrometastases, repair and repopulation states, bevacizumab PK, total VEGF, 2L chemo). Re-rendered to SVG and 150 dpi PNG.

## 7. Limitations

Typical-era trial populations are pooled into one 1L and one 2L distribution; carboplatin is treated as cisplatin; topotecan-paclitaxel (half of GOG-240) is treated as cisplatin-paclitaxel; investigator-choice chemotherapy is one generic agent; there is no toxicity, dose reduction or neutropenia model; new lesions are not modelled in R/M disease (progression is by target-lesion growth only); post-progression therapy is not modelled; PD-L1 CPS enters only as a fixed multiplier. Inter-patient variability parameters (σ) were fixed, not estimated.

## 8. Independent second build · 독립 2차 구축

A second scheduled session validated this model on the same day without seeing this report. Its rebuild is kept in [`second_build/`](second_build/cc_validation_report.md): 37 ODEs, hand-calibrated, **48/56** of its own checks, 85/85 references, Shiny 172/172.

- **It independently confirmed every v1 defect listed in §1**: build errors, RT on for 730 days, NaN under CCRT, sequential `ev_seq()` combinations, unit mixing, the fabricated KEYNOTE-A18 citation and inverted map edges.
- **It hit the same three walls**: a KEYNOTE-826 control arm that is too weak (36 % ORR vs 50.8), a bevacizumab effect that cannot match GOG-240's ORR and PFS at once (it tried a Hahnfeldt vascular-capacity state as well), and hazard ratios that are too strong (KEYNOTE-A18 0.60, innovaTV 301 0.48). Two differently built models failing the same way points at the shared assumptions (one chemotherapy-sensitivity distribution across eras, deterministic responders), not at either implementation.
- **It reproduces the overall-treatment-time effect that this build misses** (H22). It gets 0.57 %/day against Petereit's ~1 %/day by combining a wider radiosensitivity spread with a hypoxic fraction that grows with tumour volume (OER 2.5). That is the structural change suggested in the H22 interpretation above.
- **It adopted this build's SCC-Ag half-life (2.2 h)** after comparison; its draft had used 2 days.
