# Celiac Disease QSP model — validation report
# 셀리악병 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run); shiny `testServer` and headless Chromium (Playwright); Graphviz 2.43; PubMed E-utilities |
| Model version | v1 (20 states in hours; did not compile) → **v2.0** (24 states in days, rebuilt, with a virtual-population layer for mucosal recovery) |
| Verdict | **FAIL → PASS (v2), with recorded misses.** **35/41 checks** pass: structural 6/6, fitted 17/17, held-out 12/18. References **66/66** verified (v1: 20 of 50 PMIDs pointed to the cited paper). Shiny **96/96** outputs render under 6 input sets; all 7 tabs open in Chromium with 0 output errors and 0 page errors. Map corrected and re-rendered (130 nodes, 10 clusters). It also failed to render under Graphviz 2.43 before the fix. |

To reproduce (from `celiac-disease/`):
1. Fitting: `Rscript cd_fit.R > cd_fit_output.txt` (~4 min). It writes `cd_fit.csv`, which the model reads, and `cd_fit_vpop_gmed.txt`. The training virtual population uses seed 11, n = 300.
2. Validation: `Rscript cd_validation.R > cd_validation_output.txt` (~5 s). It uses an independent virtual population (seed 2026, n = 400) and writes `cd_calibration.csv`.
3. Shiny: `Rscript cd_shiny_test.R`, then `shiny::runApp("cd_shiny_app.R")`.

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| Code | `mcode()` failed: 4 compartments (AntiTTG, VH, CrD, AbsArea) were listed in `$CAPTURE`. The scenario runner used `rate = -2` with no duration, and the doses in `Drug_dose` were never passed to the model as parameters. The Shiny app needed shinydashboard, shinycssloaders and plotly, and it embedded a second copy of the model. |
| Steady state | Once patched, the gluten-free "healthy" subject was not at rest. Iron stores rose by 238 mg/year and BMD by 22 %/year without limit, and tTG2 drifted from 1.0 to 1.28. Untreated, the B-cell pool grew exponentially: anti-tTG reached 2,178 U/mL at 1 year and 2 × 10⁷ U/mL at 2 years. CD4 T cells grew 100-fold. |
| Scenarios | Every arm started from a healthy mucosa (VH = 1, CrD = 1), so no arm could show recovery on a GFD. Strict GFD and the three drug arms were therefore indistinguishable (Hb 15.4, BMD 1.22 in each). In the untreated arm, Hb was 15.1 and BMD rose 12 % despite villous atrophy. |
| Scale | "Normal" VH:CrD was defined as 1.0 (true ~3). The Marsh score therefore read 1 for a healthy gut and 3 only below 0.3. |
| PK | AMG 714, an IgG1 given SC every 2 weeks, was dosed into the oral gut compartment and cleared with a half-life of 0.5 h (concentration ~0 by 24 h). ZED1227 was given at 300 mg (CEC-3 used 10–100 mg). Larazotide was modelled as a systemic drug, although it acts in the lumen. The EC50 values had no source. |
| References | 50 entries; only 20 PMIDs pointed to the cited paper. Examples: ZED1227 NEJM → a voriconazole case report; Stefanolo 2021 → a spinal haemangioma; Mention 2003 IL-15 → a duodenal cytochrome b paper. 8 entries were off-topic or could not be found. |
| Map | Graphviz 2.43 aborted with `trouble in init_rank`, so the committed PNG/SVG could not be regenerated from the committed DOT. All 21 inhibitory drug edges were drawn with normal arrowheads. Labels carried unsourced EC50s ("~50 nM", "~5 μM"), a 300 mg ZED1227 dose, and "Phase III" for larazotide, whose phase 3 was stopped. |

## 2. v2 design · v2 설계

Time is in days, gluten in g/day and doses in mg. Every parameter is tagged `[LIT]`, `[FIT]`, `[ASM]` or `[COV]`. The untreated diagnosis state is the drug-free fixed point at the pre-diagnosis diet (check S1: relative drift 4 × 10⁻¹³ over 10 years). The treated trial baseline is diagnosis followed by 5 years of strict GFD (5 mg/day background).

1. **Antigen.** Luminal immunogenic peptide → paracellular uptake (× permeability, × (1 − larazotide block)) → native peptide in the lamina propria → TG2 deamidation → DGP. The T-cell signal is S = DGP + φ·native peptide, scaled so that S equals the gluten intake in g/day at baseline permeability and TG2.
2. **T cells.** A gluten-specific memory pool expands quickly on antigen and contracts slowly on GFD (t½ ~6 months). It never falls below a floor (Risnes 2018: clonotypes persist for decades). Effector CD4 cells = f(S)·memory. f(S) is a Hill function with S50 = 0.14 g/day and n = 2. This saturation is why 3 and 7.5 g/day give identical injury (Leffler 2013).
3. **Innate.** IFN-γ and luminal gliadin induce epithelial IL-15. IL-15 excess drives IEL proliferation (logistic, up to ~55/100 EC), and IEL contraction is slow. AMG 714 neutralises a fraction of IL-15.
4. **Tissue.** Villus height relaxes towards VH0·(1 − RM) and is lost at a rate proportional to injury (IFN-γ plus IL-15-licensed IEL cytotoxicity). Crypt depth follows villus loss. RM is a slow chronic-remodelling state. It builds up during untreated disease, resolves over years on a GFD, and leaves a residual 0.14 (Lanzini 2009: complete recovery is rare in adults). RM is what makes adult healing take years while challenge injury takes days.
5. **Serology.** TG2-specific B-cell help ∝ effector T cells × TG2. Long-lived plasma cells (t½ ~5 months) plus a short-lived share produce serum anti-TG2 IgA (IgA t½ 6 days), expressed as × ULN.
6. **Sequelae.** Absorptive capacity = 0.3 + 0.7·VH/VH0. Iron absorption is regulated by stores, and iron is conserved between stores and haemoglobin (check S3). Hb follows red-cell turnover. The lumbar T-score relaxes slowly towards a target set by absorptive capacity. A GI symptom score tracks effector activity.
7. **Drugs.** Larazotide acts in the lumen (TID; it blocks paracellular uptake). ZED1227 acts in the mucosa (QD; covalent TG2 inactivation, with TG2 resynthesis at t½ ~1.4 days). AMG 714 is given SC (depot → serum; IgG1 t½ ~17 days).
8. **Virtual population.** Inadvertent gluten exposure on a GFD is lognormal (ω 1.3) and the remodelling resolution rate is lognormal (ω 0.5). Recovery means VH:CrD ≥ 2.0 (Taavela 2013 morphometry).

### Fitted parameters (`cd_fit.csv`)

| Parameter | Value | Target |
|---|---|---|
| KDV, S50, KTMU, KPIEL, KDIEL, IELMAX (joint) | 0.50, 0.141 g/d, 0.057/d, 0.19/d, 0.0010/d, 55 | Untreated VH:CrD 0.45 and IEL 55 (anchors); Leffler 2013 day-14 VH:CrD 2.2 → 1.1 and IEL 32.6 → 51.8; Catassi 2007 50 mg and 10 mg vs placebo; treated IEL 27 |
| KRD + median inadvertent gluten | 0.0046/d; **9 mg/d** | Rubio-Tapia 2010: mucosal recovery 34 % at 2 y and 66 % at 5 y |
| KPCD | 0.0044/d (t½ 158 d) | Gidrewicz 2017: a high titre normalises in 1–2 years |
| FEABS | 3.46 mg/d | Annibale 2001: Hb ≥ 12 by 6 months; ferritin ~15 µg/L at 12 months |
| KINACT, PHI_NAT | 6966 /(mg·d), ~0 | CEC-3: VH:CrD vs placebo 0.44 / 0.49 / 0.48 |
| EAMAX, EC50A | 0.71, 5.2 µg/mL | Lähdeaho 2019: IEL rise vs placebo −14.3 % (150 mg) and −41.2 % (300 mg) |

KR (villus restitution) is fixed at 0.5/day: only KDV/KR is identifiable, and a free fit drifted along that ridge to 4.6/day.

## 3. Checks · 검증 항목 (35/41)

Full table: `cd_calibration.csv`; console log: `cd_validation_output.txt`.

| Group | Pass | Notes |
|---|---|---|
| Structural (S1–S6) | 6/6 | Exact untreated fixed point; a gluten-free healthy mucosa stays healthy for 10 years (v1 drifted); iron mass balance holds to < 0.01 %; all 9 scenarios run with no negative state; AMG 714 t½ 17.3 days; the untreated patient is Marsh 3, seropositive, anaemic (Hb 11.5) and osteopenic (T −1.5). |
| Fitted (F1–F17) | 17/17 | Recomputed in the validation script. Recovery is checked on a new virtual population (seed 2026): 37 % at 2 y, 68 % at 5 y. |
| Held-out (H1–H18) | 12/18 | Passed: treated VH:CrD 2.14 after 5 y strict GFD (Catassi/Leffler baseline 2.2); 3 vs 7.5 g/day identical; anti-tTG rises slightly at day 14 and more at day 28; symptoms peak at day 3 and resolve by day 28; low-titre serology normalises in < 1 y; ferritin at 24 months; BMD +0.29 SD in year 1; AMG 714 VH:CrD and anti-tTG not different from placebo; the placebo anti-tTG rise in Kelly is 12.1× (observed 19× as a mean of ratios); memory persists; T-score at diagnosis. |

### Misses · 미달 항목

| Check | Model | Observed | Interpretation |
|---|---|---|---|
| H2 Catassi placebo arm, 90 d | +0.2 % | +9 % (3–15) | After ≥ 2 years of GFD the model has largely finished healing. The observed continued improvement implies slower or later remodelling resolution than Rubio-Tapia's recovery curve allows. |
| H6/H7 Wahab 2002 adult remission | 37 % / 68 % | 65 % / 85 % | The two cohorts disagree with each other (Mayo vs Dutch; their definitions of remission differ). The model was fitted to Rubio-Tapia, so it cannot match Wahab as well. |
| H8 Wahab 2002 children | 32 % at 2 y | 95 % | Remodelling saturates within a year of untreated disease, so a short disease duration does not explain faster healing in children. The model has no age-dependent repair. **Do not use v2 for paediatric healing.** |
| H14 CEC-3 IEL vs placebo | −0.5 / −1.3 / −2.0 | −2.7 / −4.2 / −9.6 | ZED1227 protects villi in the model through the adaptive arm, but IEL expansion is driven mostly by IL-15 and saturates within 6 weeks. The dose-dependent IEL effect is under-predicted. |
| H15 Kelly 2013 larazotide | fold-rise ratio 1.00 | 0.30 | At 2.7 g/day the T-cell response is antigen-saturated (as Leffler 2013 found for 3 vs 7.5 g), so blocking up to 60 % of paracellular uptake changes nothing. The model cannot reproduce Kelly's anti-tTG effect with a barrier mechanism. This is consistent with the unchanged LAMA in Kelly 2013, the non-monotonic dose response (1 mg > 8 mg) and the phase 3 (CedLara) stop for futility in 2022 (company announcement; not a PubMed source). |

## 4. Findings worth keeping · 주요 발견

- **The typical inadvertent exposure on a GFD must be low, ~9 mg/day, to reproduce Rubio-Tapia's healing curve.** The model's response to 50 mg/day (Catassi: −20 % VH:CrD in 90 days) is real, so the 100–150 mg/day median from stool and urine GIP (Syage 2018) would prevent healing in most adults (scenario S3: VH:CrD 0.51 after 3 years). Either the GIP-based estimates are high for the general GFD population (Syage's cohorts were symptomatic trial entrants), or the sensitivity varies more between patients than the model allows.
- **TG2 inhibition plateaus because native peptides are almost inert.** The fit drove φ (native/deamidated T-cell potency) to ~0. Even 10 mg ZED1227 inactivates 92 % of TG2, and the model reproduces the flat 10/50/100 mg dose response in VH:CrD (0.28 / 0.48 / 0.59 vs 0.44 / 0.49 / 0.48).
- **The CEC-3 placebo fall at 6 weeks is −1.47 VH:CrD in the model.** The CEC-3 abstract reports only differences from placebo, so the absolute placebo change was not checked.
- **IL-15 blockade dissociates IEL from villus injury.** This matches Lähdeaho 2019: fitting the IEL effect leaves VH:CrD within ±3 % of placebo.

## 5. Shiny and map

- `cd_shiny_app.R` was rewritten to source the single model file and to use shiny, mrgsolve, dplyr, tidyr and ggplot2 only. It has 7 tabs: patient profile, PK, immune PD, clinical endpoints, scenario comparison, biomarkers, and trials & calibration. `cd_shiny_test.R` renders all 16 outputs under 6 input sets (96/96). In headless Chromium all 7 tabs opened with 0 visible output errors and 0 page errors.
- `cd_qsp_model.dot`:
  - `newrank=true` and `splines=true` added (the map did not render under Graphviz 2.43 before).
  - 21 inhibitory edges now use tee heads.
  - Drug labels corrected: ZED1227 10–100 mg QD; AMG 714 150/300 mg SC q2w, IEL rise ↓ but VH:CrD n.s.; larazotide 0.5 mg TID with phase 3 stopped; Nexvax2 phase 2 stopped.
  - Unsourced EC50s removed.
  - The drug PK block now matches v2's local-exposure design.
  - Re-rendered to SVG and 150 dpi PNG.

## 6. Limitations

v2 is a typical-patient model with a small virtual population. It has no age-dependent repair, no refractory celiac disease (RCD-II) clonal IEL, and no dermatitis herpetiformis or extraintestinal autoimmunity. The anti-tTG scale (× ULN) is assay-dependent. Symptom scores are not calibrated to CeD-GSRS. Larazotide has no calibrated effect.
