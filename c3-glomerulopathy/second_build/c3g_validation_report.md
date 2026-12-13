# C3 Glomerulopathy QSP model — validation report (independent second build)
# C3 신병증 QSP 모델 — 검증 보고서 (독립 두 번째 빌드)

This build was written by a second run of the validation routine on the same day, in parallel with the canonical build in the parent directory and without seeing it. The canonical build was pushed first, so this one is kept as a cross-check (`c3-glomerulopathy/second_build/`). The comparison is in the canonical report, [§6](../c3g_validation_report.md).

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run); shiny `testServer` and headless Chromium (Playwright); Graphviz 2.43; PubMed E-utilities |
| Model version | v1 (21 "compartments", never compiled) → **v2.0**: 23 ODE states in days (14 PK + 9 disease), rebuilt, plus a virtual-population and virtual-trial layer |
| Verdict | **FAIL → PASS (v2), with recorded misses.** **41/58 checks** pass on population seeds the fit never saw: structural 8/8, PK 8/8, fitted 5/5, held-out 16/32, falsifiers 4/5. References: **54/54** verified (v1: 20/32). Shiny: **99/99** outputs render under 8 input sets; all 9 tabs open in Chromium with 0 output errors and 0 page errors. Map: inhibition semantics and wrong edges fixed, three clusters added (avacopan, supportive care/immunosuppression, v2 ODE states), re-rendered (138 nodes, 19 clusters, 171 edges). |

To reproduce (from `c3-glomerulopathy/second_build/`):

1. **Fit:** `Rscript c3g_fit.R > c3g_fit_output.txt` (about 9 min on 4 cores). It writes `c3g_fit.csv`, which the model reads.
2. **Validation:** `Rscript c3g_validation.R > c3g_validation_output.txt` (about 3 min). It writes `c3g_calibration.csv`.
3. **Shiny:** `Rscript c3g_shiny_test.R`, then `shiny::runApp("c3g_shiny_app.R")`.
4. **Model alone:** `Rscript c3g_mrgsolve_model.R` prints the 10 example scenarios.

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| Code | `mcode()` failed: all 21 compartments were declared in both `$CMT` and `$INIT`. With `$CMT` removed, `$ODE` assigned to a state (`if (FIBROSIS > 1.0) FIBROSIS = 1.0;`). v1's own README said the model had never been compiled or integrated. The Shiny app called `mread("c3g_mrgsolve_model.R")` on an R script, which cannot work, and needed `tidyr`, `ggplot2` and `DT`. |
| Baseline | Patched to run, the "reference" patient was not at any steady state. AP activity went from 0.05 to 1.55 within days, eGFR fell from 95 to 2 within one year, viable podocytes fell to 4 %, and UPCR sat at its 6,000 mg/g cap from year 1. Podocytes had no repair term, so every patient reached ESKD. |
| Drugs | Because the untreated course reached ESKD in a year, no drug changed any outcome. Iptacopan 200 mg BID gave only 42 % "AP blockade" and eGFR was still 2 at every year. Pegcetacoplan 1080 mg twice weekly reached 31 mg/L (observed ≥600 mg/L; 21× too low). Iptacopan Cmax was 6.6 mg/L (label 4.02). C5 inhibitors acted only on sC5b-9 and a 15 % podocyte term. Danicopan was an add-on extrapolated from PNH, although danicopan was tested in C3G phase 2 and gave incomplete AP inhibition (Nester 2022). |
| Endpoints | There was no virtual population and no trial. The calibration table (APPEAR-C3G, Dixon 2023, Zand 2014 and so on) was a list of citations, not simulations. |
| References | **20/32 PMIDs matched.** 8 pointed at unrelated papers (a stool-DNA screening trial, a hybridoma glycosylation study, a circadian-clock review, a finerenone reply and others) and 4 had no PMID; one ("Wiebe 2023, WCN abstract") could not be traced. v1's README nevertheless stated that every PMID had been verified. |
| Map | Inhibitions (factor H, factor I, MCP, DAF, and all five drugs) were drawn as ordinary green arrows. "Lytic MAC → mesangial C3 deposition" reversed cause and effect; infection risk came from a "regulatory reserve" node instead of low C3. Iptacopan was labelled CYP3A4 (it is metabolised mainly by CYP2C8), pegcetacoplan was labelled TMDD, and C5 inhibitors acted on C9 polymerisation instead of C5 cleavage. Supportive care, MMF/steroids and avacopan were missing. |

## 2. v2 design · v2 설계

The time unit is the day. Every parameter in `c3g_mrgsolve_model.R` is tagged `[LIT]`, `[LIT label]`, `[FIT Cn]` or `[ASSUMED]`.

1. **PK (14 states).**
   - Iptacopan: 2-compartment, CL/F 7.96 L/h, Vss 288 L (label); Cmax,ss 4.1 mg/L. Factor B occupancy is a Hill function of total plasma concentration; its EC50 (0.25 mg/L) is set from the factor B molar concentration (~2 µM), because iptacopan PK is target-mediated (Burmeister Getz 2025).
   - Pegcetacoplan: SC depot, 1-compartment, CL 0.36 L/d, V 4.5 L (Crass 2024: Css ≥600 mg/L, effective t½ 8.6 d).
   - Eculizumab (V 6.14 L, CL 0.35 L/d) and ravulizumab (V 5.3 L, CL 0.075 L/d), with free-C5 blockade thresholds of 35 and 175 mg/L.
   - Avacopan (C5aR1); MMF → MPA (AUC12 ~42 mg·h/L at 1 g BID); prednisone → prednisolone with a genomic effect site.
2. **Autoantibody arm.** Autoreactive B-cell/plasmablast activity (`PB`) produces C3NeF (`NEF`, IgG t½ 21 d). MPA and glucocorticoids suppress `PB`.
3. **Fluid phase.** AP dysregulation is D = DG (genetic, constant) + DA·NEF. Serum C3 is a mass balance: synthesis is K3·C3REF and catabolism is K3·C3·(1 + KA3·A), where A = D·(1 − factor B blockade)·(1 − C3 blockade). K3 is 0.45/d (~1.9 %/h; Charlesworth 1974). sC5b-9 follows the fluid-phase flux, scaled by a patient C5-nephritic-factor multiplier, and is blocked by C5 inhibitors.
4. **Glomerulus.** The local C3 activation flux J has four terms:
   - fluid-phase fragments, (C3/C3REF)·A;
   - surface AP dysregulation, (C3/C3REF)·(SURF + KSN·DA·NEF);
   - amplification on existing deposits, LOC·GD;
   - classical/lectin cleavage, IC.

   Iptacopan's glomerular efficacy (EL_I) scales the surface and deposit terms, and the classical/lectin term is not blocked by iptacopan. Pegcetacoplan (EL_P) blocks all three. Deposits (`GD`) accrue from J and clear with t½ ~200 d, the value implied by the iptacopan phase 2 deposit scores. Activity (`INF`, t½ 7 d) follows J through two paths:
   - a C5-independent path (C3 fragments, C3a, CR3 leukocytes), with share W3 = 0.65;
   - a C5 path, split into MAC (70 %) and C5a (30 %).

   C5 inhibitors block the whole C5 path; avacopan blocks only C5aR1.
5. **Kidney.**
   - UPCR = (normal + UKI·activity + IF/TA) / √(nephron fraction), × (1 − 0.3) on RAAS blockade.
   - Nephron loss is driven by activity, IF/TA and proteinuria.
   - eGFR = GFRM·NEPH^0.8 (hyperfiltration), with a reversible component of up to 15 % at high activity.
6. **Initial state.** At time 0, every disease state is set to its analytic steady state for the patient's drive and background therapy (`CMT_0` in `$MAIN`). The untreated presenting state is exactly stationary apart from slow nephron loss. With no dysregulation the kidney is stable (−1.1 % eGFR in 10 years from the proteinuria floor).
7. **Virtual populations** (`c3g_trials.R`).
   - 49 % are C3NeF-positive (Servais 2012). Their fluid-phase D is log-normal around the fitted median (log-SD 0.6), with 80 % carried by C3NeF. C3NeF-negative patients have a low D (median 0.05).
   - Patient-level surface dysregulation, classical-pathway load, C5-path share, proteinuria scale, progression rate, nephron reserve and C5N vary between patients.
   - 45 % are on stable background MMF/steroid at enrolment.
   - IC-MPGN patients (23 % of VALIANT) have a 10-fold classical-pathway load and half the AP drive.
   - Screening uses noisy measurements: 24-h UPCR log-SD 0.30, which gives VALIANT's 5 % placebo ≥50 % responders; C3 CV 8 %; eGFR CV 8 %. Each trial applies its own inclusion criteria.

### Fitted parameters (`c3g_fit.R`, training seeds 101-106, n = 300-600 per arm, two passes)

| Tag | Parameter | Target | Value |
|-----|-----------|--------|-------|
| C6 | DM, median fluid-phase dysregulation in C3NeF+ patients | Iptacopan phase 2 extension: serum C3 GM ratio 3.53 at 12 months (Nester 2024) | 1.77 |
| C5 | UKI, UPCR per unit glomerular activity | APPEAR-C3G pooled baseline 24-h UPCR, GM 2.95 g/g | 2.24 g/g |
| C2 | KN, nephron-loss rate | eGFR < 30 or ESKD in 40 % by 6 years (Bomback 2018: 39 % C3GN, 42 % DDD) | 1.46 × 10⁻⁴ /d |
| C3 | EL_I, glomerular efficacy of iptacopan | APPEAR-C3G UPCR ratio vs placebo 0.649 at 6 months | 0.46 |
| C4 | EL_P, glomerular efficacy of pegcetacoplan | VALIANT UPCR ratio vs placebo 0.319 at week 26 | 0.79 |

### Development history: disclosure

1. **One drive could not do everything.** The first structure drove glomerular disease only through fluid-phase C3 consumption. It could not give both normal serum C3 in ~60 % of patients and proteinuric disease in all of them: the fit pushed the median drive to 0.1, and UPCR collapsed. A glomerular-surface dysregulation term (SURF; for example factor H surface defects and FHR proteins) was added, independent of serum C3.
2. **The C3 distribution was restructured.** With one wide log-normal for D, the enrolled trial patients had C3 ~55 mg/dL, and iptacopan raised C3 only 2-fold (phase 2: 3.5-fold). C3NeF-positive and -negative patients now have separate distributions. The C3 rise became fitted target C6. Low-C3 prevalence became a held-out check, and it is now missed (61 % vs 40 %; §3).
3. **The MMF fit was abandoned.** A fit of MPA's anti-inflammatory effect (EMI) to steroid + MMF remission (79 %, Caravaca-Fontán 2020) was tried: remission reached only 50 % even at EMI = 1. The fit was dropped and EMI fixed at 0.5 [ASSUMED]; the remission check is recorded as a miss.
4. **Two of my own errors were found and fixed before the final validation.**
   - The scenario helper returned dose rows mixed with observation rows, so four validation checks read the wrong rows.
   - Virtual-trial runs whose first output time was not 0 began integrating at that time, from the initial state. This set allograft deposits to zero in the transplant-iptacopan check.

   Neither error affected the fit, whose runs all include t = 0.

## 3. Results · 결과 (`c3g_calibration.csv`, validation seeds 3101-3110, n = 400 per arm)

### Fitted targets on new patients (5/5)

| Check | Observed | Model |
|------|---------|-------|
| eGFR < 30 or ESKD by 6 years | 39-42 % | 41.9 % |
| APPEAR-C3G baseline 24-h UPCR (GM) | 2.95 g/g | 3.05 g/g |
| APPEAR-C3G UPCR ratio iptacopan/placebo, 6 months | 0.649 (0.489-0.862) | 0.622 |
| VALIANT UPCR ratio pegcetacoplan/placebo, week 26 | 0.319 (0.238-0.427) | 0.333 |
| Iptacopan phase 2: serum C3 GM ratio at 12 months | 3.53 (3.01-4.15) | 3.56 |

### Held-out (16/32)

| Check | Observed | Model | |
|------|---------|-------|--|
| APPEAR iptacopan / placebo UPCR change at 6 months | −30.2 % / +7.6 % | −33.1 % / +7.7 % | pass, pass |
| VALIANT pegcetacoplan / placebo UPCR change at week 26 | −67.2 % / +2.9 % | −64.7 % / +6.3 % | pass, pass |
| VALIANT ≥50 % UPCR fall, placebo | 5 % | 4 % | pass |
| VALIANT eGFR change at week 26, pegcetacoplan | −1.2 (−5.6 to 3.2) | +2.5 | pass |
| VALIANT pegcetacoplan at week 52 | −67.2 % | −68.2 % | pass |
| VALIANT placebo → pegcetacoplan, weeks 26-52 | −53.9 % | −61.7 % | pass |
| Iptacopan phase 2, UPCR at week 12 | −45 % | −30.6 % | pass (range edge) |
| Iptacopan phase 2/extension: median deposit score change at 9-12 months | −7 (−12 to 4) | −3.0 | pass |
| Pegcetacoplan phase 2 (48 wk): C3 fold-rise / sC5b-9 / UPCR | ×6 / −57 % / −51 % | ×3.2 / −40 % / −63 % | pass ×3 |
| Allograft recurrence, median time | 14-28 months | 13.8 months | pass |
| ACCOLADE: UPCR ratio avacopan/placebo; activity difference | n.s.; n.s. | 0.90; −9 points | pass, pass |
| Steroid + MMF kidney failure by 5 y | 14 % | 2.5 % | miss (too few failures) |
| VALIANT ≥50 % UPCR fall, pegcetacoplan | 60 % | 79 % | **miss**: response too uniform |
| VALIANT eGFR change at week 26, placebo | −7.9 (−11.7 to −4.2) | −4.1 | miss (just outside) |
| VALIANT baseline UPCR ≥3 g/g | 32 % | 48 % | miss: the population is calibrated to APPEAR |
| Iptacopan phase 2 extension at 12 months: UPCR / eGFR | −57 % / +6.8 | −33 % / −3.3 | **miss** ×2; see §4.1 |
| Low serum C3 at diagnosis | 40 % (Servais 2012) | 61 % | miss; see §4.2 |
| Allograft recurrence within 7 years; graft failure among recurrences | 67-84 %; 50 % | 100 %; 15 % | miss ×2 |
| Iptacopan in recurrent grafts: deposit score change at day 84 | −2.5 | −0.7 | miss |
| Eculizumab global + partial response | 46 % (12/26) | 19 % | **miss**; see §4.3 |
| Steroid + MMF / conservative remission at 12 months | 79 % / 18 % | 17.5 % / 2.3 % | **miss** ×2; see §4.4 |
| Complete remission on steroid + MMF, C3NeF+ minus genetic | > 0 | −1 point | miss |
| Kidney failure by 5 y, conservative care | 65 % | 9 % | miss |
| ESKD by 28 months from diagnosis | 29 % | 0.4 % | **miss**; see §4.5 |

### Structural (8/8), PK (8/8), falsifiers (4/5)

- **Structural.** Presenting-state drift is 0.000 % over 30 days. With no dysregulation the kidney is stable and no deposits form. C3 is lower in C3NeF-positive patients (median ratio 0.29). Eculizumab leaves C3 and deposits unchanged. Iptacopan lowers proteinuria faster than deposits (time ratio 0.16). The untreated slope is −6.7 mL/min/yr.
- **PK.** Iptacopan Cmax,ss 4.12 mg/L and AUCτ 24.8 mg·h/L (label 4.02 and 25.5), with factor B blockade 0.92 at trough. Pegcetacoplan median Css 653 mg/L, t½ 8.7 d. Eculizumab trough 160 mg/L; ravulizumab trough 513 mg/L; MPA AUC12 42 mg·h/L.
- **Falsifiers.**
  - Passes: pegcetacoplan beats iptacopan in the same patients (UPCR ratio 0.57); eculizumab normalises sC5b-9 (150 ng/mL); avacopan does less than eculizumab; higher D gives lower C3.
  - Miss: after iptacopan stops, UPCR rises 1.50-fold in 6 months, just short of the pre-set > 1.5 threshold.

## 4. Limitations · 한계

1. **Phase 2 vs phase 3 iptacopan.** The model is fitted to APPEAR-C3G, where iptacopan lowered UPCR 35 % vs placebo. It cannot also reproduce the open-label phase 2 extension (−57 % and +6.8 mL/min at 12 months). The fitted glomerular efficacy of iptacopan (0.46) is lower than that of pegcetacoplan (0.79). This difference absorbs everything that separates the two phase 3 trials: populations, IC-MPGN in VALIANT, and pegcetacoplan's block of classical-pathway C3 cleavage. It is a fitted contrast, not a resolved mechanism. Possible mechanisms are local factor B synthesis, properdin-stabilised surface convertases, and incomplete trough occupancy in tissue.
2. **Serum C3 distribution.** Making C3NeF-positive patients deeply hypocomplementaemic (as the 3.5-fold rise on iptacopan requires) puts low C3 at 61 % of patients at diagnosis, against 40 % in Servais 2012. That cohort also included MPGN type I; other cohorts report higher proportions in DDD. In the model 49 % of patients are C3NeF-positive, and almost all of them have low C3.
3. **C5 path.** ACCOLADE (avacopan null) and the C5-path share W3 = 0.65 together allow eculizumab only a ~30 % fall in activity. As a result, 19 % of patients respond, against 46 % in the French series. Responders there were mostly rapidly progressive, crescentic cases, which this model does not represent (it has no crescent/RPGN state).
4. **Immunosuppression and spontaneous remission.** The model has no spontaneous waning of C3NeF and no transient post-infectious disease. Untreated disease therefore never remits (2 % vs 18 %), and all transplant patients recur (100 % vs 67-84 %). MMF/steroid remission is 17.5 % against 79 % in an observational, selection-biased cohort. A tolerance (set-point decay) term on the autoantibody arm is the first candidate for the next pass.
5. **Fast progressors.** Nephron loss is deterministic and moderate (eGFR −6.7 mL/min/yr in the typical patient). The model misses the early ESKD of the UK cohort (29 % at 28 months) and the 65 % kidney failure in conservatively managed Spanish patients. Crescentic disease and presentation with advanced CKD are not represented.
6. **Response heterogeneity.** In the model, 79 % of pegcetacoplan patients have a ≥50 % UPCR fall, against 60 % in VALIANT. Between-patient variability in drug response is too small.
7. **Danicopan** is shown on the map but not modelled. Its phase 2 C3G studies showed incomplete AP inhibition and no sustained benefit.
8. **Decision use.** This is a population-level teaching and research model, not a tool for treating an individual patient.

## 5. Files changed · 변경 파일

`c3g_mrgsolve_model.R` (rewritten), `c3g_trials.R` (new), `c3g_fit.R` / `c3g_fit.csv` / `c3g_fit_output.txt` (new), `c3g_validation.R` / `c3g_validation_output.txt` / `c3g_calibration.csv` (new), `c3g_shiny_app.R` (rewritten; sources the model), `c3g_shiny_test.R` (new), `c3g_references.md` (rewritten, 54 verified PMIDs), `c3g_qsp_model.dot/.svg/.png` (revised and re-rendered), `README.md`, this report — all in `second_build/`. The canonical files in the parent directory were not changed, apart from a cross-reference section in its report and README.
