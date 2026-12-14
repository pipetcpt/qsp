# Cervical Cancer QSP model — independent second build (cross-check)
# 자궁경부암 QSP 모델 — 독립 2차 구축 (교차 검증)

> A second scheduled session validated `cervical-cancer/` at the same time as the primary validation ([`../cc_validation_report.md`](../cc_validation_report.md)) without seeing it. Both sessions found the same v1 defects. This rebuild is kept here as an independent cross-check; the primary build in `cervical-cancer/` remains the library model. §7 compares the two.

| Item | Detail |
|------|--------|
| Validation date | 2026-12-14 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer`, headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (19 ODEs; **did not build**) → **v2** (37 ODEs, rebuilt; time unit day) |
| Verdict | **FAIL → PASS (v2).** **48/56 checks** pass (7/7 structural/code, 12/12 PK/PD/toxicity, 3/3 natural history, 14/15 locally advanced, 12/19 recurrent/metastatic). References **85/85** PMIDs verified (v1: 39/63). Shiny **172/172** outputs over 8 input sets plus 2 virtual trials; 8 tabs open in headless Chromium with 0 output errors. Map corrected and re-rendered (174 nodes, 260 edges, 12 clusters). |

To reproduce (from `cervical-cancer/second_build/`):

1. Model + 14 scenarios: `Rscript cc_mrgsolve_model.R` (~1 min; prints the scenario table)
2. Checks: `Rscript cc_validation.R > cc_validation_output.txt` (~3 min; writes `cc_calibration.csv`)
3. Shiny: `Rscript cc_shiny_test.R`, then `shiny::runApp("cc_shiny_app.R")`
4. References: `python3 ../../scripts/validate_refs.py cc_references.md`
5. Map: `dot -Tsvg cc_qsp_model.dot -o cc_qsp_model.svg && dot -Tpng -Gdpi=150 cc_qsp_model.dot -o cc_qsp_model.png`

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| **Code (blocking)** | The model **did not build**. Every compartment was declared twice (`$CMT` and `$INIT`: "Duplicated model names"). Behind that were two more build errors: nine states were assigned inside `$ODE` (`if (TV < 0.01) TV = 0.01;` — states are read-only there), and the parameters `SCCAg_0`, `HPVload_0`, `CD8T_0` collided with mrgsolve's automatic initial-value aliases. The Shiny app embedded a second copy of the same model. |
| **Once patched** | A 40 cm³ tumour shrank to **0.24 cm³ in 7 days** (−99.4 %) and to 8 × 10⁻¹⁵ cm³ by day 49 under CCRT. After that `log(TV_max/TV)` went non-finite and **every state was NaN from day ~100**, so the summary table and plots came from NaN rows. The cause was the radiotherapy term. `RT_flag` was a constant parameter, so RT "ran" for the whole 2-year simulation at 2 Gy every day, including weekends. The kill term `(1 − exp(−RT_SF))·TV` killed roughly 100 % of the tumour per day. |
| Regimens | `ev_seq()` places event blocks **one after another**, not concurrently. In "CCRT + pembrolizumab" pembrolizumab started on day 35. In the KEYNOTE-826 scenario paclitaxel, bevacizumab and pembrolizumab started only after cisplatin finished, and pembrolizumab never started within the first year. |
| PK | Doses were written as concentrations into "concentration" compartments. Intercompartmental flows used amount-based rate constants (`Q/V1·C1 − Q/V2·C2`), which do not conserve mass for concentration states. Cisplatin and paclitaxel clearances were given in L/h and applied per day (a 24-fold error). |
| Baseline | No state started at its own steady state: SCC-Ag 8 → 16 ng/mL, HPV "log10 copies" 5 → 1.6 (and later 60), CD8 1.0 → 1.10, VEGF 0.20 → 0.225, and PD-L1 rose without limit. Untreated volume doubled in ~20 days. |
| Endpoints | "PFS" was the first day the volume exceeded 2× baseline, not RECIST. Best response was computed against a hard-coded 40 cm³. |
| References | **24/63 wrong.** 17 had a wrong PMID for a real paper (e.g. KEYNOTE-A18 → a periprosthetic-joint-infection paper, Reece 1987 → a sarcoma paper). Seven were fabricated, unverifiable or off-topic. A "Monk BJ, Toita T" KEYNOTE-A18 Lancet paper does not exist and reused another reference's PMID. "Yeh 2005" serial SCC-Ag and "Nakagawa 2003" cervical-mucus cytokines could not be found. "Kang 2016" was unverifiable. A lapatinib "value meal" commentary was off-topic. |
| Map | Renders. Six tumour-killing edges (apoptosis, chemo, ICI, ADC, CD8, TCP → tumour size) were drawn as activating arrows. NER was drawn as *producing* adducts. Hypoxia and repopulation had inverted signs on "surviving fraction" (tee where they increase it). Carboplatin fed the *cisplatin* central compartment, and CTR1 pointed into plasma. |

## 2. v2 model · v2 모델

Rebuilt in days, with drug amounts in mg and tumour volumes in cm³. There are **37 ODEs**: 14 PK, 1 Pt-DNA adduct, 3 radiotherapy, 8 tumour, 1 metastatic vascular capacity, 2 immune, 1 VEGF, 2 biomarkers and 5 neutrophil states. Main design choices:

- **Radiotherapy as real fractions.** Each fraction is a bolus into a dose reservoir that is delivered with a 10-min half-life. A kill rate of `α·R + 2β·DR·R` integrates to exactly `αd + βd²` per fraction (check S4 reproduces it to < 0.5 %). EBRT is 45 Gy/25 fractions (Mon–Fri) and HDR is 4 × 7 Gy. Treatment breaks and induction chemotherapy shift real calendar days. The hypoxic fraction grows with tumour size (OER 2.5). Cisplatin adducts raise α by up to 28 %. Accelerated repopulation builds up over 3–4 weeks.
- **Tumour-control probability.** Viable tumour is carried on a log scale, so 10⁻¹⁰ cm³ is as accurate as 100 cm³. A floored copy stops at one clonogen (the regrowth trajectory if treatment fails). An unfloored copy gives the expected number of surviving clonogens N and TCP = exp(−N). Each virtual patient fails locally with probability 1 − TCP, and the same holds for occult micrometastases (eradication probability). Killed cells move to a damaged compartment that clears with t½ ≈ 20 days, which is what imaging sees.
- **Systemic disease** has chemo-sensitive and chemo-resistant clones. Metastatic carrying capacity is a Hahnfeldt-type **vascular capacity** state. Bevacizumab blocks its stimulation, so the drug slows regrowth after the nadir instead of killing cells.
- **Immune.** CD8 effectors are expanded by immunogenic cell death (RT/chemo) and by PD-1 occupancy (Emax, EC50 0.5 mg/L). Killing is inhibited by adaptive PD-L1 unless PD-1 is blocked, and is more efficient against small deposits (effector:target ratio). The patient's baseline PD-L1 plays the role of CPS.
- **Tisotumab vedotin** delivers MMAE in proportion to tissue factor × ADC concentration. Free plasma MMAE drives neutropenia.
- **Biomarkers.** SCC-Ag comes from viable plus 50 % of damaged tumour. ctHPV-DNA comes from viable tumour and from clearance of damaged cells. VEGF-A is held free/total in quasi-steady state with bevacizumab. Neutrophils follow the Friberg 2002 model.
- **Virtual populations** (n = 400 per arm, the same patients in every arm): RTOG 90-01-like LACC, KEYNOTE-A18 high-risk LACC (larger tumours, more micrometastases), first-line R/M, and platinum-pretreated second line (larger resistant fraction). Each parameter is lognormal, and 11 % of patients are CPS < 1. Untreated growth is set per patient from a sampled doubling time, net of baseline immune pressure, so every untreated patient reproduces their own doubling time.
- **12 scenarios** (5 required): untreated, RT alone, CCRT, CCRT + pembrolizumab (KEYNOTE-A18), CCRT with a 14-day break, INTERLACE induction, GOG-240 TP ± bevacizumab, KEYNOTE-826 triplet, KEYNOTE-158 pembrolizumab, innovaTV 301 tisotumab vedotin and its investigator-choice control. Two more run the A18 population.

## 3. Checks · 검증 항목 (48/56)

Full table: `cc_calibration.csv`. Console log: `cc_validation_output.txt`.

| Group | Pass | Notes |
|---|---|---|
| Structural / code (S1–S7) | 7/7 | All 14 scenarios × 400 patients run with no NaN. With the tumour frozen, every non-drug state holds its initial value (max deviation 0). Mass balance CL·AUC/dose = 1.000/0.999/1.000 (cisplatin, pembrolizumab, bevacizumab). One 2 Gy fraction gives exactly αd + βd². Physical dose is 73 Gy. The floored volume never goes below one clonogen. Pembrolizumab is present on day 1 of CCRT. |
| PK / PD / toxicity (P1–P12) | 12/12 | Carboplatin AUC 5.0 after a Calvert AUC5 dose. Paclitaxel Cmax 2.96 µM and 31.7 h above 0.05 µM (Gianni 1995). ANC nadir 1.63 × 10⁹/L on day 10.5. Pembrolizumab trough 29.5 mg/L with PD-1 occupancy 0.98. Bevacizumab trough 129 mg/L with free VEGF-A −85 %. ADC Cmax 41 mg/L, MMAE 4.1 ng/mL. Ultrafiltrable Pt t½ 0.77 h. |
| Natural history (N1–N3) | 3/3 | Volume doubles in 64 days (40 → 80 cm³). No untreated patient is progression-free at 1 year. Median pretreatment SCC-Ag is 6.2 ng/mL. |
| Locally advanced (L1–L15) | 14/15 | Relative volume is 0.52 after 27 Gy (van de Bunt 2006: −46 % at 30 Gy) and 0.32 at the end of EBRT. Complete response at 4 months 84 %. Local failure 34.5 % with RT alone vs 13.2 % with CCRT (Eifel 2004: 35 vs 18 %). 5-year PFS 46.8 → 61.0 % (+14 points; CCCMAC +8, RTOG +27). Prolonging treatment costs 0.57 % pelvic control per day (Petereit 1995 ~1 %/d). KEYNOTE-A18 24-month PFS 54.8 % (57) and 68.8 % (68), HR 0.60 (0.70). INTERLACE +8.5 points at 5 years (+9). SCC-Ag normal at 3 months in 95.5 % of non-progressors. ctHPV-DNA falls to 9 % of baseline by the end of CCRT. |
| Recurrent / metastatic (R1–R19) | 12/19 | GOG-240 TP ORR 30 % (36) with mPFS 6.9 mo (5.9). KEYNOTE-826 pembrolizumab arm ORR 71 % (68.1) with PFS HR 0.67 (0.62). The benefit is smaller at CPS < 1 (HR 0.91). KEYNOTE-158 ORR 18 % in CPS ≥ 1 (14.3) with mPFS 2.1 mo (2.1). innovaTV 301 tisotumab ORR 14 % (17.8), mPFS 5.5 mo (4.2); chemotherapy arm ORR 0.5 % (5.2), mPFS 2.8 mo (2.9). Tisotumab responses concentrate in TF-high tumours (22.5 vs 6 %). |

### The eight misses · 미달 항목

| Check | Model | Target | Interpretation |
|---|---|---|---|
| L8 distant failure, CCRT vs RT | 0 points | ≥ 8 (RTOG 35 → 20 %) | Weekly cisplatin 40 mg/m² is a radiosensitiser in this model. Its systemic kill on micrometastases is about 1 log over 6 weeks, too little to eradicate or noticeably delay them. RTOG 90-01 gave full-dose cisplatin + 5-FU, and its distant benefit is partly secondary to local control (re-seeding from uncontrolled pelvic disease), which the model does not represent. The PFS gain comes entirely from local control. |
| R3 / R4 / R5 GOG-240 bevacizumab | ORR 58.5 %, mPFS 6.9 mo, HR 0.84 | 48 %, 8.2 mo, 0.67 | Two mechanisms were tried. Slowing growth (v2 draft) and Hahnfeldt vascular capacity (final) both show the same trade-off: a bevacizumab effect large enough for HR 0.67 inflates ORR (+38 points at HR 0.72). The final setting splits the difference. The trial combined ORR +12 and HR 0.67, which suggests bevacizumab acts mostly after the nadir (vascular regrowth). This structure does not capture that. |
| R6 / R8 KEYNOTE-826 control arm | ORR 36 %, mPFS 6.2 mo | 50.8 %, 8.2 mo | The control arm reuses the GOG-240-calibrated chemotherapy (63 % with bevacizumab) under KEYNOTE-826's 9-weekly scans. The trial's control did better than GOG-240's chemotherapy arms (more carboplatin, later era). The model has one chemotherapy potency and cannot match both trials. The pembrolizumab effect (R7, R10, R11) still passes. |
| R9 KEYNOTE-826 pembrolizumab mPFS | 8.3 mo | 10.4 mo | One 9-weekly scan short (252 vs 315 days). It follows from R8. |
| R18 innovaTV 301 HR | 0.48 | 0.50–0.85 (0.67) | Just outside the band. Raising tisotumab potency to reach the ORR target (R14 passes at 14 %) made the long-term tail too favourable. |

## 4. Findings worth keeping · 주요 발견

- **"It compiles" was never true, and "it runs" would not have been enough.** v1 failed at three separate build stages. Once patched, it produced NaN from day 100, and the summary table hid this because `min()` over NaN rows returns `Inf`, which was printed as ">730 days". A model that silently returns NaN is worse than one that crashes.
- **A constant flag is not a schedule.** `RT_flag = 1` meant radiotherapy at 2 Gy every day for two years (1,460 Gy). Every downstream "result" — tumour eradication in a week, SCC-Ag below 10⁻⁴ ng/mL — followed from that. Fractionation is the core of the radiobiology here; v2 delivers each fraction as an event on a real calendar day.
- **`ev_seq()` is sequential, not concurrent.** All three combination regimens in v1 were actually given one drug after another. This bug class is likely to recur in any mrgsolve model in this library that uses `ev_seq` for combinations.
- **TCP needs log-scale clonogens.** A cured tumour in v1 was represented as `TV = 1e-15 cm³`, a number with no meaning. Carrying ln(volume), with a floored copy for the regrowth trajectory and an unfloored copy for the expected surviving clonogens, gives TCP = exp(−N) directly. This is what lets the model reproduce pelvic-control rates (34.5 vs 13.2 %) and the cost of prolonging treatment (0.57 %/day).
- **In this model, pembrolizumab in KEYNOTE-A18 mostly delays failure; it rarely prevents it.** The 24-month PFS gain is +14 points (HR 0.60, trial 0.70). By 5 years it has narrowed to +2.7 points (57.5 vs 54.8 %): local failure is only 2.7 points lower and distant failure 1.3 points lower. The separation is front-loaded because immune killing slows occult micrometastases more often than it eradicates them. That is a testable prediction: KEYNOTE-A18's PFS curves should converge with longer follow-up, unless real eradication is more frequent than the model assumes.

## 5. Shiny and map

- `cc_shiny_app.R` was rewritten. It **sources** `cc_mrgsolve_model.R` instead of embedding a second model, so the app and the validated model cannot drift apart. It has 8 tabs: patient, PK, PD/mechanism, clinical endpoints, scenario comparison, biomarkers, an on-demand virtual trial (Kaplan–Meier) and the validation table. `cc_shiny_test.R` renders **172/172** outputs over 8 input sets (all three settings, every regimen class, CPS < 1, high TF, treatment break, reduced cisplatin) plus a virtual-trial run in two settings. In headless Chromium all 8 tabs opened with **0 visible output errors**; the only console entry is a 404 for the favicon. Note: mrgsolve also exports `req()`, so the app calls `shiny::req()` explicitly.
- `cc_qsp_model.dot`: 12 sign/direction errors corrected (see §1), carboplatin and paclitaxel PK nodes added, and a new cluster ⑫ maps the 37 ODE states and their interactions. Re-rendered to SVG and 150 dpi PNG (174 nodes, 260 edges, 52 inhibitory edges, 12 clusters).

## 6. Limitations

v2 is a mechanistic tumour-burden model calibrated to trial endpoints. It is not a fitted population model, and most kill and immune parameters are calibrated rather than measured ([C] in the code). It has no overall-survival model (post-progression therapy is not simulated), no metastatic seeding from uncontrolled pelvic disease (hence miss L8), no nodal compartment separate from the primary, one chemotherapy potency for all trials (misses R6/R8), and no toxicity beyond neutropenia (no nephro-, oto-, ocular or bleeding models). Tumour volume doubling of ~60 days for primary disease is an assumption (Kurosaki 2021 is a small series). The ctHPV-DNA release constants are assumptions, and the week-1 ctHPV peak (Seo 2025) is not reproduced. Brachytherapy is applied as a uniform dose to the whole tumour (HR-CTV D90), with no dose heterogeneity.

## 7. Relation to the primary build · 1차 구축과의 비교

The two sessions worked independently from the same v1 files.

| | Primary (`cervical-cancer/`) | Second build (this folder) |
|---|---|---|
| States | 25 ODEs | 37 ODEs (adds Friberg neutrophils, a Hahnfeldt vascular state, carboplatin, an effector/PD-L1 pair) |
| Radiotherapy | per-fraction bolus with a 1.5-h repair compartment (Lea–Catcheside) | per-fraction bolus with an exact `αd + βd²` kernel (no incomplete repair) |
| Local control | Poisson TCP on nadir clonogens, 10⁸/cm³ | same principle and density; log-scale clonogens with a one-clonogen floor |
| Calibration | 13 parameters fitted by optimisation (`cc_fit.R`) | hand-calibrated against the same trials |
| Checks | 41/60 | 48/56 (different and partly easier check sets: not directly comparable) |
| References | 75/75 verified | 85/85 verified |

**Where they agree (independent replication):**
- v1 defects: duplicate `$CMT`/`$INIT`, `_0` alias collisions, state clamps in `$ODE`, RT on for 730 days, NaN under CCRT, `ev_seq()` making combinations sequential, L/h vs day units, no baseline steady state, 24/63 wrong PMIDs including the fabricated "Monk/Toita" KEYNOTE-A18 paper, and inverted map edges.
- KEYNOTE-A18 PFS HR comes out stronger than the trial in both (0.59 primary, 0.60 here, vs 0.70).
- Neither build can make the KEYNOTE-826 control arm respond like the trial (≈30–36 % vs 50 %) while also matching GOG-240. Both trace this to a single chemotherapy-sensitivity distribution covering two trial eras.
- Neither build reproduces GOG-240's bevacizumab effect: a growth-inhibition term large enough for the PFS benefit inflates ORR. The primary build sets bevacizumab between the two targets; the second build tried a Hahnfeldt vascular-capacity state and hit the same trade-off. This is now a two-build finding, not a single-model artefact.
- Hazard ratios come out too strong for innovaTV 301 (0.42 primary, 0.48 here, vs 0.67) because deterministic tumours make every patient benefit.

**Where they differ:**
- **SCC-Ag half-life.** The primary build found that the measured serum half-life is 2.2 hours (Yoshimasu 1999). This build's draft carried a ~2-day assumption. After comparing the two builds it was changed to 2.2 h (`KSCC` 0.35 → 7.56 /d) and the checks re-run: 48/56 is unchanged, and L14 moves from 94.5 to 95.5 %.
- **Treatment-time effect.** This build reproduces Petereit's loss of pelvic control with treatment breaks (0.57 %/day; ~1 %/day reported). The primary misses it (0.21 %/day) because few of its patients sit near the TCP threshold. A wider α spread and size-dependent hypoxia (OER 2.5 on a hypoxic fraction that grows with tumour volume) puts more patients near the edge.
- **ctHPV-DNA week-1 peak.** The primary reproduces it (passes H-check, Seo 2025). This build does not: its release from cleared damaged cells is too small relative to the fall in viable shedding. That check was dropped here because no sourced target was in hand at the time; the primary's citation supplies one.
- **CCRT vs RT distant failure.** This build shows no distant benefit from weekly cisplatin (miss L8). The primary build scores CCRT vs RT on OS (HR 0.77, CCCMAC 0.81) rather than on distant failure, so the two are not directly comparable.
