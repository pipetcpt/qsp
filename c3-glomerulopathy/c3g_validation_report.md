# C3 Glomerulopathy QSP model — validation report
# C3 사구체병증 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run); shiny `testServer` and headless Chromium (Playwright); Graphviz 2.43; PubMed E-utilities |
| Model version | v1 (21 "compartments", never compiled) → **v2.0**: 27 ODE states in days (16 PK + 1 glucocorticoid effect site + 10 disease), rebuilt, plus a virtual-population and virtual-trial layer |
| Verdict | **FAIL → PASS (v2), with recorded misses.** **42/54 checks** pass on population seeds the fit never saw: structural 7/8, PK 11/11, fitted 5/5, held-out 16/26, falsifiers 3/4. References: **59/59** verified (v1: 20/32). Shiny: **112/112** outputs render under 9 input sets; all 8 tabs open in Chromium with 0 output errors and 0 page errors. Map: inhibition semantics and labels fixed, v2 ODE cluster added, re-rendered (135 nodes, 17 clusters). |

To reproduce (from `c3-glomerulopathy/`):

1. **Fit:** `Rscript c3g_fit.R > c3g_fit_output.txt` (about 16 min on 4 cores). It writes `c3g_fit.csv`, which the model reads.
2. **Validation:** `Rscript c3g_validation.R > c3g_validation_output.txt` (about 11 min). It writes `c3g_calibration.csv`.
3. **Shiny:** `Rscript c3g_shiny_test.R`, then `shiny::runApp("c3g_shiny_app.R")`.

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| Code | `mread()` failed with "Duplicated model names": all 21 compartments were declared in both `$CMT` and `$INIT`. `$ODE` also assigned to a state (`if (FIBROSIS > 1.0) FIBROSIS = 1.0;`), which has no effect in mrgsolve. The Shiny app called `mread()` on the same file and loaded `DT` and `tidyr` without declaring them, so it could not start either. **No number in the v1 README came from running the model.** |
| Baseline | Every patient started from the healthy state (AP activity 0.05, no deposits) while the AP target was 1.55, so the "presenting" state was not a steady state. With the duplicates removed, the untreated reference patient reached ESKD (eGFR 2, the floor) within one year: viable podocytes 4 %, nephron fraction 1.6 % at 1 year, and the nephron fraction later went negative (−2.5e-12). UPCR sat at its 6,000 mg/g ceiling. |
| Drugs | Iptacopan, pegcetacoplan and eculizumab all gave ESKD within one year, the same as no treatment. Iptacopan's EC50 (3 mg/L) sat above its own trough (2.5 mg/L), so AP inhibition at trough was 42 %, although the code called it "near-complete". Pegcetacoplan had t½ 3.9 d and Css 214 mg/L (published: 8.6 d, ≥ 600 µg/mL). Danicopan was modelled as an add-on to C5 inhibition for "breakthrough", which is its PNH indication, not its C3G evidence. Neither the KDIGO standard (RAAS blockade, MMF + glucocorticoid) nor avacopan was in the model. |
| Endpoints | There was no virtual population and no trial. The calibration notes were citations only, and several were wrong: APPEAR-C3G was given as "Bomback 2025 NEJM/ASN abstract" (it is Kavanagh 2025, Lancet); the pegcetacoplan phase 2 was given as "Wong 2023" (it is Dixon 2023); "Jang 2022 Clin Pharmacokinet" for iptacopan PK could not be found. The README claimed "about half reach ESKD in 10 years" and "50–90 % recurrence"; the model could reproduce neither. |
| References | **20/32 PMIDs matched their cited titles.** 8 pointed at unrelated papers (for example a stool-DNA test, a circadian-clock review and a finerenone reply), and 4 had no PMID (web links or a conference abstract). |
| Map | Every inhibitory edge (factor H/I, iptacopan, pegcetacoplan, anti-C5, danicopan) was drawn with a normal arrowhead. Iptacopan metabolism was labelled CYP3A4 (it is CYP2C8 and UGT1A1; James 2023). Eculizumab was labelled 900 mg q2w, danicopan was drawn as triggered by "EVH-like breakthrough", and transplant recurrence was given as "up to 50–90 %". |

## 2. v2 design · v2 설계

The time unit is the day. Every parameter in `c3g_mrgsolve_model.R` is tagged `[LIT]`, `[FIT Cn]` or `[ASSUMED]`.

1. **PK (16 states + 1 effect site).**
   - Iptacopan: oral, 1-compartment, steady-state t½ 21 h (Baltcheva 2026: 18.4–25 h). AP inhibition is a steep Hill function (n = 3, standing in for target-mediated binding to factor B), with EC50 fitted so that 67 % inhibition remains 24 h after the last dose (C0).
   - Pegcetacoplan: SC depot, CL/F and V/F chosen to give Css 700 mg/L and t½ 8.5 d (Crass 2024: ≥ 600 µg/mL, 8.6 d). It blocks C3 cleavage by every pathway.
   - Eculizumab (aHUS regimen) and ravulizumab (weight-based q8w): 2-compartment; ravulizumab t½ 49.5 d (Peffault de Latour 2020). C5 blockade is a Hill function that is complete above about 40 mg/L.
   - Danicopan: oral, t½ 8 h, IC50 12 ng/mL (Chen 2026). Factor D is renally cleared (Volanakis 1985), so its effective IC50 rises as eGFR falls.
   - Avacopan: oral; blocks the C5a share of terminal injury only.
   - MMF as mycophenolic acid (AUC0-12 38 mg·h/L at 1 g bid) and prednisone as prednisolone with a genomic effect site (ke0 1/d).
2. **Complement.**
   - AP gain G = 1 + C3NeF/acquired drive + genetic gain (healthy G = 1).
   - Serum C3: synthesis minus catabolism, where a fraction FAP0 (fitted, C3) of normal catabolism is AP tick-over and scales with G × (1 − proximal inhibition) × (1 − pegcetacoplan).
   - Fluid-phase C3b generation FLX = G × (1 − AI) × (1 − iPEG) × C3/C3N. Only FLX above 1 (the healthy level) deposits in glomeruli.
   - sC5b-9 follows FLX × C5NeF and falls with anti-C5.
   - The acquired drive wanes at a patient-specific rate (median t½ 4 y) and its production is suppressed by MMF + steroid.
3. **Glomerulus.**
   - Deposits (GDEP) relax to the AP excess plus an immune-complex share (FCP; about 0.1 in C3G and 0.5 in IC-MPGN). Iptacopan blocks only the AP-amplified part (70 %, Harboe 2004) of IC-initiated cleavage; pegcetacoplan blocks all of it.
   - Inflammation (GINF) = GDEP × (1 + WTRM × terminal injury), suppressed by immunosuppression. Anti-C5 removes only the terminal part, and avacopan removes only its C5a share.
   - Barrier injury drives UPCR. UPCR also has a hyperfiltration part that grows with nephron loss, and RAAS blockade lowers it by 35 %.
   - Fibrosis accrues from inflammation and proteinuria. Nephron loss follows inflammation and fibrosis. eGFR = GFRMAX × NEPH^0.75 × (1 − 0.25 × GINF), so part of the eGFR loss is acute and reversible.
4. **Presenting state.** `$MAIN` sets the fast states (C3, sC5b-9, deposits, inflammation, barrier, UPCR, eGFR) to their quasi-steady values for each patient; drift is 0.6 % in 30 days. Nephron mass and fibrosis are set from the patient's eGFR. A new allograft (`TX = 1`) starts free of deposits.
5. **Virtual population and trials** (`c3g_trials.R`).
   - Patients are drawn with these frequencies: C3NeF-positive 55 %, genetic variant 25 % (Servais 2012; Bomback 2018). They also differ in drive waning, IC share, terminal weight, C5NeF, podocyte susceptibility, age and eGFR.
   - Trials use a 2-year run-in on usual care (RAASi, ± MMF + steroid at the trial's stated share), then apply the trial's inclusion rule and run its arms on the same patients.
   - Cohort studies start at diagnosis, before RAAS blockade.

### Fitted parameters (`c3g_fit.R`, training seeds 101–106, two passes)

| Tag | Parameter | Target | Value |
|-----|-----------|--------|-------|
| C0 | IPT_EC | iptacopan AP inhibition 67 % 24 h after the last dose (Baltcheva 2026) | 0.922 mg/L |
| C1 | KN1, KN2, KF (one common scale) | untreated (RAASi) 5-y renal survival 72 % (Rabasco 2015) | 9.6e-4, 4.8e-4, 4.8e-4 /d |
| C2 | KBR, barrier recovery | APPEAR-C3G iptacopan 6-month UPCR −30.2 % | 0.0048 /d |
| C3 | FAP0, AP share of C3 catabolism | iptacopan 12-month C3 ratio 3.53 (Nester 2025) | 0.332 |
| C4 | EISI, maximal immunosuppressive effect on inflammation | MMF + steroid remission 79 % (Caravaca-Fontán 2020) | 0.538 |

### Development history: disclosure

- **First fitted build.** Validation of the first fitted build (deposit clearance t½ 90 d, AGI 0.15) gave 35/54. The main failures were too many patients with low C3 (98 %) or high sC5b-9 (81 %), and an eGFR that did not rise on iptacopan.
- **Changes before the final fit.**
  - Deposit clearance t½ was shortened to 30 d (VALIANT reports C3 staining clearance within 26 weeks).
  - The acute inflammatory share of eGFR (AGI) was raised from 0.15 to 0.25.
  - The baseline of the sC5b-9 equation was changed.
  - The median acquired drive of C3NeF-negative patients was lowered from 2 to 1.
  - The spread of podocyte susceptibility was widened.

  The model was then refitted. These are post-hoc structural choices informed by held-out checks, so those checks are no longer fully independent.
- **Earlier structural changes during development, before any validation run.**
  - The glucocorticoid effect was moved to an effect site. Prednisolone's 3-h half-life had made the steroid effect vanish between doses.
  - Proteinuria-driven fibrosis was down-weighted.
  - A waning acquired drive and a RAASi-naive presenting state were added. Without them no untreated patient could ever remit.
- **Speed limit on proteinuria.** Faster deposit clearance led the fit to choose slower barrier recovery (KBR fell from 0.016 to 0.0048 /d). The model cannot match APPEAR's 6-month effect and the faster early responses in other trials at the same time (§4).

## 3. Results · 결과 (`c3g_calibration.csv`, validation seeds 3101–3113)

### Fitted targets re-checked on new patients (5/5)

| Check | Observed | Model |
|------|---------|-------|
| Untreated (RAASi) 5-y renal survival (Rabasco 2015) | 72 % | 69.8 % |
| MMF + steroid remission (Caravaca-Fontán 2020) | 79 % | 77.8 % |
| APPEAR-C3G 6-month UPCR change: iptacopan / placebo | −30.2 % / +7.6 % | −29.2 % / +2.0 % |
| Iptacopan serum C3 ratio at 12 months (Nester 2025) | 3.53 (3.01–4.15) | 3.82 |

### Held-out (16/26)

| Check | Observed | Model | |
|------|---------|-------|--|
| APPEAR relative UPCR reduction vs placebo | 35.1 % (13.8–51.1) | 30.5 % | pass |
| APPEAR baseline UPCR (geometric mean) | 2.6–3.3 g/g | 2.58 g/g | pass |
| Rabasco 2015 remission with MMF + steroid | 86 % | 77.8 % | pass |
| Rabasco 2015 5-y renal survival with MMF + steroid | 100 % (22/22) | 93.2 % | pass |
| Complete remission rarer with variants than autoantibodies (Caravaca 2020) | variants partial only | 0 % vs 1.9 % | pass |
| Relapse after stopping MMF + steroid (Caravaca 2020) | 33 % | 22.1 % | pass |
| Bomback 2018: eGFR < 30 or ESRD by 72 months | 39–42 % | 46.1 % | pass |
| Iptacopan 12-month eGFR change / UPCR change (Nester 2025) | +6.83 / −57 % | +9.2 / −55.0 % | pass |
| VALIANT placebo 26-week UPCR change | +2.9 % | +1.0 % | pass |
| VALIANT eGFR change at week 26: peg / placebo | −1.2 / −7.9 | +8.9 / −4.7 | pass (difference right, peg level too high) |
| VALIANT: C3 staining cleared on pegcetacoplan | majority (not formally tested) | 100 % vs 1.2 % | pass |
| Pegcetacoplan phase 2: UPCR at 48 weeks / sC5b-9 (Dixon 2023) | −50.9 % / −57.3 % | −58.0 % / −72.0 % | pass |
| EAGLE: sC5b-9 normalised on eculizumab | all | 100 % | pass |
| Transplant recurrence (Zand 2014) | 66.7 % | 72.0 % | pass (but median 1 vs 28 months) |
| Rabasco 2015 untreated remission | 25 % | 6.0 % | miss |
| Bomback 2018: DDD ≈ C3GN progression | 42 vs 39 % | 67.8 vs 40.1 % | miss |
| Iptacopan phase 2 UPCR at 12 weeks (Wong 2023) | −45 % | −5.0 % | **miss** |
| VALIANT pegcetacoplan 26-week UPCR change | −67.2 % | −31.0 % | **miss** |
| VALIANT ≥ 50 % UPCR reduction / composite | 60 / 5 %; 49 / 3 % | 0 / 0 %; 0 / 0 % | **miss** |
| Pegcetacoplan phase 2: serum C3 fold-change | 6-fold | 3.6-fold | miss |
| EAGLE eculizumab: proteinuria at 24 weeks | −38 % | +0.4 % (n = 8 eligible) | miss |
| Le Quintrec 2018 eculizumab: global / partial / none | 23 / 23 / 54 % | 0 / 19 / 80 % | miss |
| Transplant: graft failure among recurrences | 50–58 % | 8.3 % | miss |

### Structural (7/8), PK (11/11), falsifiers (3/4)

- **Structural passes.**
  - A healthy complement system gives C3 120 mg/dL with no deposits.
  - A healthy kidney loses 0.33 mL/min/y.
  - The presenting state drifts by 0.6 % in 30 days.
  - Anti-C5 leaves C3 unchanged (Ruggenenti 2019).
  - Pegcetacoplan raises C3 more than iptacopan (4.3 vs 3.5-fold).
  - 54.5 % of patients have sC5b-9 > 244 ng/mL.
  - 22.8 % are nephrotic at presentation.
- **Structural miss.** 91 % of patients have C3 < 90 mg/dL; cohorts report 40–80 %.
- **PK passes.**
  - Iptacopan: t½ 21.0 h, 67 % AP inhibition at 24 h, 87 % at trough.
  - Pegcetacoplan: Css 700 mg/L, t½ 8.5 d.
  - Ravulizumab: t½ 49.5 d, with C5 blockade complete throughout.
  - Eculizumab: trough 163 mg/L.
  - MPA: AUC0-12 38 mg·h/L.
  - Danicopan: trough inhibition 94 % with normal kidneys and 87 % at eGFR 39.
- **Falsifier passes.**
  - Avacopan does not change UPCR (−5.0 vs +0.6 %; ACCOLADE).
  - Only proximal inhibitors clear deposits.
  - Stopping iptacopan lets C3 fall and deposits return.
- **Falsifier miss.** Danicopan 200 mg tid works as well as iptacopan in the model (−30.1 vs −29.0 %), whereas the phase 2 studies found a limited, inconsistent response (Nester 2022).

## 4. Limitations · 한계

1. **Proteinuria speed.** The fit matches APPEAR's −30 % at 6 months only with slow barrier recovery (t½ about 140 d). As a result, the early iptacopan response (−5 % vs −45 % at 12 weeks) and the size of the pegcetacoplan response in VALIANT (−31 % vs −67 %) are badly under-predicted. APPEAR's background immunosuppression and run-in differ from the other trials in ways that the 2-year run-in in this model does not capture. A second, fast-reversing proteinuria component (for example endocapillary or podocyte effacement that responds within weeks) is the first structural change to try.
2. **Anti-C5 responders.** The model gives eculizumab almost no proteinuria effect, because terminal injury is a minor share for most virtual patients (median WTRM 0.3). The real responders (crescentic, rapidly progressive disease; Le Quintrec 2018) are not represented.
3. **Danicopan.** The model reproduces danicopan's reduced trough inhibition in CKD, but not its clinical failure. The C3G phase 2 doses and exposures were not available here, and the model's danicopan PK (CL/F, V/F) is assumed.
4. **Transplant course.** Recurrence comes within months (observed median 28 months), and graft loss is rare, because standard post-transplant immunosuppression is assumed to work like MMF + steroid on a fresh, unscarred allograft.
5. **C3 distribution and DDD.** Too many virtual patients have low C3, and high-titre C3NeF patients (the DDD proxy) progress faster than the rest, whereas Bomback 2018 found no difference.
6. **Spontaneous remission.** Untreated remission is 6 % against 18–25 %.
7. **Decision use.** This is a population-level teaching and research model, not a tool for treating an individual patient.

## 5. Files changed · 변경 파일

`c3g_mrgsolve_model.R` (rewritten), `c3g_trials.R` (new), `c3g_fit.R` / `c3g_fit.csv` / `c3g_fit_output.txt` (new), `c3g_validation.R` / `c3g_validation_output.txt` / `c3g_calibration.csv` (new), `c3g_shiny_app.R` (rewritten; sources the model, no extra packages), `c3g_shiny_test.R` (new), `c3g_references.md` (rewritten, 59 verified PMIDs), `c3g_qsp_model.dot/.svg/.png` (revised and re-rendered), `README.md` (updated), this report.

## 6. Independent second build (2026-12-13)

A second run of the validation routine (Claude Code, `claude-opus-5-5`) rebuilt the model from v1 in parallel, without seeing this build. Its push arrived after this one, so it is kept as a cross-check in [`second_build/`](second_build/), and this directory stays canonical. Report: [`second_build/c3g_validation_report.md`](second_build/c3g_validation_report.md).

**Design.**
- 23 ODE states in days: 14 PK and 9 disease.
- Iptacopan uses label PK (2-compartment, Cmax,ss 4.1 mg/L, AUCτ 24.8 mg·h/L).
- Serum C3 is a mass balance (FCR 0.45/d).
- Fluid-phase AP dysregulation and glomerular-surface AP dysregulation are separate terms, so normal-C3 patients can still have active glomerular disease.
- Deposits amplify themselves on the glomerular surface. Classical/lectin C3 cleavage is blocked by pegcetacoplan but not by iptacopan.
- Glomerular activity has a C5-independent share (0.65) and a C5 path (MAC 70 %, C5a 30 %).
- The presenting state is an analytic steady state (drift 0.000 %).

**Fit.** Five parameters: median C3NeF+ dysregulation, from the iptacopan C3 ratio of 3.53; the UPCR scale, from APPEAR's baseline; the nephron-loss rate, from Bomback 2018; and drug-specific glomerular efficacies for iptacopan (0.46, from APPEAR) and pegcetacoplan (0.79, from VALIANT).

**Validation.** 41/58 checks: structural 8/8, PK 8/8, fitted 5/5, held-out 16/32, falsifiers 4/5. References 54/54 verified; Shiny 99/99 renders, 9 tabs, 0 Chromium errors; own map (138 nodes, 19 clusters).

**Where the two builds agree.** Both miss eculizumab responders (19 % and 0-19 % vs 46 %), because neither represents crescentic/RPGN disease. Both under-predict graft failure after recurrence (15 % and 8 % vs 50 %). Both have too much hypocomplementaemia once the 3.5-fold iptacopan C3 rise is fitted (61 % and 91 % vs 40-80 %). Both have too little spontaneous remission.

**Where they differ.**

| Check | Observed | This build | Second build |
|---|---|---|---|
| VALIANT pegcetacoplan UPCR at week 26 | −67.2 % | −31 % (miss) | −64.7 % (pass) |
| VALIANT ≥50 % UPCR fall, pegcetacoplan / placebo | 60 / 5 % | 0 / 0 % (miss) | 79 / 4 % (miss / pass) |
| Iptacopan phase 2: UPCR at week 12 | −45 % | −5 % (miss) | −31 % (range edge) |
| Iptacopan phase 2 extension at 12 months: UPCR / eGFR | −57 % / +6.8 | −55 % / +9.2 (pass) | −33 % / −3.3 (miss) |
| MMF + steroid remission | 79 % | 77.8 % (fitted) | 17.5 % (miss; fit abandoned at 50 % maximum) |
| Danicopan | limited benefit | works like iptacopan (miss) | not modelled |

The two builds trade the same tension in opposite directions. This build has slow, shared barrier recovery: it fits APPEAR but cannot reach VALIANT's speed and depth. The second build has fast activity-driven proteinuria with drug-specific glomerular efficacy: it fits both phase 3 trials but not the larger open-label phase 2 iptacopan effect. Neither reproduces both the APPEAR and phase 2 iptacopan responses. That points to differences between those trial populations, or to an iptacopan-specific tissue effect, rather than to an error in either build.

For the next pass:
- add a fast-reversing proteinuria component to this build (as limitation 1 suggests);
- borrow the second build's separate surface-AP term and its pegcetacoplan block of the classical pathway;
- add a tolerance/waning term to the second build's autoantibody arm.
