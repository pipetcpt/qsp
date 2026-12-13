# Bullous Pemphigoid QSP model — validation report
# 수포성 유천포창 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run); shiny `testServer` and headless Chromium (Playwright); Graphviz 2.43; PubMed E-utilities |
| Model version | v1 (23 "compartments", never compiled) → **v2.0**: 30 ODE states in days (13 PK + 17 disease), rebuilt, plus a virtual-trial layer |
| Verdict | **FAIL → PASS (v2), with recorded misses.** **38/54 checks** pass on population seeds the fit never saw: structural 7/9, PK 10/10, fitted 8/9, held-out 8/21, falsifiers 5/5. References: **63/63** verified (v1: 5/65). Shiny: **85/85** outputs render under 7 input sets; all 9 tabs open in Chromium with 0 output errors and 0 page errors. Map: labels and inhibition semantics fixed, v2 ODE cluster added, re-rendered (169 nodes, 14 clusters). |

To reproduce (from `bullous-pemphigoid/`):

1. **Fit:** `Rscript bp_fit.R > bp_fit_output.txt` (about 7 min on 4 cores). It writes `bp_fit.csv`, which the model reads.
2. **Validation:** `Rscript bp_validation.R > bp_validation_output.txt` (about 1.5 min). It writes `bp_calibration.csv`.
3. **Shiny:** `Rscript bp_shiny_test.R`, then `shiny::runApp("bp_shiny_app.R")`.

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| Code | `mread_cache()` failed: all 23 compartments were declared in both `$CMT` and `$INIT`, and 9 of them were also listed in `$CAPTURE`. With those removed, the C++ build failed because the parameter `DEJ_0` collides with mrgsolve's initial-value name for compartment `DEJ`. With that renamed, the script stopped in `pred_dose_events()`: a local vector named `ev` shadowed the function, so `do.call(ev, ev)` failed. **No number in v1's README came from running the model.** |
| Baseline | The presenting state was not a steady state, and the disease cured itself: untreated, BPDAI fell 10 → 0.4 in a year, anti-BP180 IgG fell 91 %, Th2 cells fell from 80 to 0.1, and itch went from 6 to 0. The starting BPDAI was 10, not the 30 the code's own `BPDAI_0` implied. |
| Drugs | Because the untreated course already resolved, no drug mattered. Prednisolone 0.75 mg/kg/d gave DEJ integrity 0.755 at week 12, against 0.761 untreated. Prednisolone used a 6.5 L/h clearance and an EC50 of 0.015 mg/L, so any dose gave a near-maximal effect. Rituximab was declared 2-compartment but coded 1-compartment. Doxycycline was reported in "µg/mL" after a ×1000 conversion (3,785 "µg/mL"). Topical clobetasol, the first-line treatment, was not modelled at all. |
| Endpoints | There was no virtual population and no trial. Remission was "fewer than 0.3 new blisters per day" on one deterministic patient. The README's calibration claims (BLISTER, Joly 2002/2009, Amber 2018) were citations without simulations. The comment "doxycycline + niacinamide NEJM 2002" names a trial that does not exist. |
| References | **5/65 PMIDs matched their cited titles.** Most of the rest pointed at unrelated papers (for example, colitis, fungal allergens, spaceflight optics), and several cited titles do not exist on PubMed (for example, a "rozanolixizumab BOLD study" and an "avacopan in BP" paper). |
| Map | `splines=ortho`, so most edge labels were not drawn. The glucocorticoid → eosinophil edge was labelled "reduces apoptosis ↑" (glucocorticoids induce eosinophil apoptosis). Checkpoint-inhibitor blockade of PD-1 was drawn as activation. The relapse node said "≥3 new blisters/day" (the consensus definition is ≥3 new lesions a month). B-cell recovery after rituximab was given as 12–18 months. |
| Shiny | It embedded a second copy of the model (with the same `$CMT`/`$INIT` duplication) and needed plotly, DT and bslib, which it did not declare. It failed at `library(plotly)` here. |

## 2. v2 design · v2 설계

The time unit is the day. Every parameter in `bp_mrgsolve_model.R` is tagged `[LIT]`, `[FIT Cn]` or `[ASSUMED]`.

1. **PK (13 states).** Oral prednisone as prednisolone (F 0.8, CL 9 L/h, t½ 3.2 h) with a genomic effect site (`GCE`, ke0 1/d). Topical clobetasol is a skin depot in grams of cream; it has a local effect, and a systemic fraction of about 10 mg prednisolone-equivalent per day at 40 g/d (van Velsen 2012: adrenal suppression). Doxycycline uses Saivin 1988 parameters. Dupilumab is 2-compartment with Michaelis–Menten clearance (Kovalenko 2020 structure), and its linear clearance is fitted to the 73 mg/L trough (C0). Omalizumab binds IgE through an effective KD; free IgE drives FcεRI-bound autoreactive IgE on mast cells (t½ about 2 weeks). Rituximab is 2-compartment (Ng 2005) and kills CD20+ B cells.
2. **Autoimmune drive.** `AUTO` relaxes (KR 0.02/d) toward a set-point `ASET`. The set-point decays at the fitted tolerance rate KA, because BP is self-limited over years. Glucocorticoids (systemic, plus 60 % of the topical effect through skin-draining nodes) hold `AUTO` below the set-point. CD20+ B cells supply half of the drive through antigen presentation.
3. **Immune layer.**
   - Th2 output follows AUTO and is suppressed by glucocorticoids. Dupilumab blocks it at IL-4Rα, giving the effective signal S4.
   - Plasmablasts follow B cells × (½ drive + ½ Th2 help) and give rise to long-lived plasma cells.
   - Anti-BP180 IgG (U/mL) comes 85 % from plasmablasts and 15 % from LLPC (t½ 21 d).
   - Anti-BP180 IgE follows plasmablasts × S4.
   - Blood eosinophils follow Th2 and fall with glucocorticoids.
4. **Tissue layer.**
   - Lesional inflammation is the sum of three paths:
     - complement–neutrophil, saturating in IgG;
     - IgE–mast cell (FcεRI-bound IgE);
     - eosinophil, scaled by S4 and by mast-cell eotaxin/IL-5.
   - Systemic and topical glucocorticoids suppress the sum.
   - New blisters per day are a Hill-4 function of inflammation × (1 − doxycycline protease inhibition). The steep Hill reflects the threshold IgG dose in passive transfer (Liu 1993).
   - BPDAI erosion/blister and urticaria scores, and itch, follow with day-scale lags.
5. **Outcomes.**
   - The death hazard is background (Persson 2021) + activity + systemic prednisolone-equivalent dose (mg/kg/d), scaled for age.
   - The related grade 3–5 AE hazard is background + steroid dose.
6. **Virtual trials** (`bp_trials.R`). Each trial has its own population (log-normal drive, IgG scale, IgE weight, eosinophil scale, glucocorticoid sensitivity, tolerance rate, age and weight) and its inclusion rule. Arms run on the same patients. The endpoints follow the consensus definitions (Murrell 2012):
   - control: < 1 new blister/day;
   - complete remission (CR): < 1 new lesion/month, urticaria < 5, itch < 3;
   - relapse: ≥ 3 new lesions/month.

   The protocols are coded as published: the Joly 2002 15 %/3-week prednisone taper; the Joly 2009 standard (40→20→10 g/d → every 2 days → twice weekly → weekly to month 12) and mild (4-month) clobetasol regimens; BLISTER doxycycline with week-1–3 adjuvant topical steroid and a switch of non-responders to prednisolone; and the LIBERTY-BP OCS taper (off by week 16).

### Fitted parameters (`bp_fit.R`, training seeds 101–105, n = 300 per arm, two passes)

| Tag | Parameter | Target | Value |
|-----|-----------|--------|-------|
| C0 | CL_U, dupilumab linear CL | trough 73 mg/L at 300 mg q2w (Kamal 2022) | 0.122 L/d |
| C1 | EC50_GC | Joly 2002 oral 91 % + BLISTER prednisolone 91 % | 0.078 mg/L |
| C2 | EMAX_TOP | Joly 2002 clobetasol 99 % | 0.898 |
| C3 | EMAX_DOX | BLISTER doxycycline 74 % | 0.694 |
| C5 | KA, tolerance (set-point decay) | Bernard 2009 relapse after stopping 47 % | 0.00198 /d (t½ 350 d) |
| C6 | HD, HGC_D | Joly 2002 extensive 1-y survival 76 / 58 % | 0.00187, 0.00218 per mg/kg/d |
| C7 | S0, SGC | BLISTER grade 3–5 AEs 18 / 36 % | 0.00026 /d, 0.0053 per mg/kg/d |

### Development history: disclosure

The first structure kept the drive alive by self-amplification through blister antigen release (epitope spreading). That gave an all-or-none split: patients either never remitted or never relapsed. It could not produce Bernard's 47 % relapse, so it was replaced by the set-point structure before the fit. Two of my own early protocol coding errors were found and fixed before the fit: the topical taper had left patients on 5.7 g/d at "stop", and the population's tolerance rate was drawn from the global model rather than the trial's. The solver tolerances were loosened to rtol 1e-5 / atol 1e-6; this changes new blisters/day by < 1e-4.

## 3. Results · 결과 (`bp_calibration.csv`, validation seeds 3101–3107, n = 400)

### Fitted targets re-checked on new patients (8/9)

| Check | Observed | Model |
|------|---------|-------|
| Joly 2002 extensive, control d21: prednisone 1 mg/kg / clobetasol 40 g | 91 / 99 % | 90.0 / 98.0 % |
| Joly 2002 extensive, 1-y survival: topical / oral | 76 / 58 % | 77.1 / 58.9 % |
| BLISTER ≤3 blisters wk 6: prednisolone / doxycycline | 91 / 74 % | 93.5 / **66.5 %** (miss; range 68–80) |
| BLISTER related grade 3–5 AEs 52 wk: prednisolone / doxycycline | 36 / 18 % | 36.0 / 17.7 % |
| Bernard 2009 relapse within 12 months of stopping | 47 % | 46.8 % |

### Held-out (8/21)

| Check | Observed | Model | |
|------|---------|-------|--|
| Joly 2002 moderate: control difference oral − topical | n.s. | −2.5 points | pass |
| Joly 2009 control d21: standard / mild | 100 / 98 % | 98.5 / 97.0 % | pass |
| Bernard 2009: relapse OR, ELISA ≥ 27 U/mL at stop | 11 (1.3–94) | 30 | pass |
| LIBERTY-BP sustained remission wk 36: dupilumab / placebo | 20.0 / 4.0 % | 21.0 / 0 % | pass |
| Dupilumab + OCS: disease control by week 4 (Zhao 2023) | 87 % | 92.7 % | pass |
| Refractory BP + rituximab: remission (Polansky 2019) | 75 % | 80.7 % | pass |
| BLISTER difference prednisolone − doxycycline | 18.6 % (11–26) | 27 % | miss |
| Joly 2002 extensive: severe complications, oral/topical ratio | 1.86 | 3.7 | miss |
| Joly 2002 moderate: 1-y survival difference | n.s. | +14 points for topical | miss |
| Mortality higher with higher anti-BP180 IgG (Holtsche 2018) | yes | ratio 1.00 | miss: the activity hazard is relative to each patient's own baseline |
| Joly 2009: cumulative cream reduction, mild regimen | 70 % | 45 % | miss: the published dose rules are only approximated |
| Bernard 2009: mean time to relapse | 3.2 months | 0.2 months | **miss**; see §4 |
| Bernard 2009: ELISA positive at stop | 60 % | 99 % | miss |
| LIBERTY-BP itch ≥ 4-point response: dupilumab / placebo | 38.3 / 10.5 % | 96 / 30.5 % | miss (both too high) |
| Refractory BP + omalizumab: CR in 12 months; median time; dose effect | 77 %; 3.9 mo; > 300 mg faster | 21.7 %; 0.6 mo; none | miss |
| Rituximab: mean time to remission | 169 d | 47 d | miss |

### Structural (7/9), PK (10/10), falsifiers (5/5)

- **Structural passes.**
  - The presenting state drifts by 1.9 % in 30 days.
  - With no autoimmunity, the skin stays clear (new blisters/day < 1e-22).
  - Untreated disease remits slowly over years.
  - Doxycycline leaves IgG unchanged.
  - 55.5 % of patients are extensive (Joly 2002: 55 %).
  - 64 % have eosinophilia.
  - IgG and activity correlate (ρ 0.64; Schmidt 2000).
- **Structural misses.**
  - Untreated new blisters/day fall to 8 % of baseline within one year. Tolerance fitted to Bernard also makes the untreated course short.
  - 80.6 % of patients with ≥3 blisters have ≥10 (BLISTER: 68 %).
- **PK.** Prednisolone Cmax 275 ng/mL after 20 mg (t½ 3.2 h); doxycycline Cmax 5.1 mg/L (t½ 20.8 h); dupilumab trough 73 mg/L; omalizumab t½ 22.7 d with 97 % free-IgE suppression; rituximab Cmax 304 mg/L, B cells < 5 % by day 14 and back to 50 % at day 256.
- **Falsifiers.** Every add-on beats background therapy, dupilumab improves itch, oral high-dose steroid costs survival, and a higher dose raises AE risk.

## 4. Limitations · 한계

1. **Relapse timing.** Relapse after stopping happens within days in the model; Bernard 2009 reports a mean of 3.2 months. In the model, the patients who relapse are those whose minimal therapy (10 g/week clobetasol) was still holding the lesional threshold. Real relapse involves slower immune re-expansion, and scheduled follow-up visits also lengthen the observed interval. A slower re-expansion (KR) did not fix this alone.
2. **IgE/omalizumab path.** Omalizumab adds only 11 points of CR over background therapy in refractory patients. The complement–IgG path dominates the lesional drive, and free IgE is already > 95 % suppressed at 300 mg q4w, so a higher dose cannot act faster. Chebani 2024 is a retrospective series with selection bias, but the gap is large. The IgE weight (WE) is `[ASSUMED]` and is the first candidate for re-estimation.
3. **Itch.** Itch falls too much in both LIBERTY-BP arms. The model lets glucocorticoid and dupilumab effects on itch act within days, and it has no slow neural sensitisation (IL-31).
4. **Steroid harm.** The steroid hazard fitted to the extensive stratum transfers poorly. It over-predicts the moderate-stratum survival gap and the complication ratio.
5. **ELISA after remission.** The LLPC share (15 %) keeps anti-BP180 IgG above 9 U/mL in almost every remitter.
6. **LIBERTY-BP figures.** The results (20.0 vs 4.0 %; 38.3 vs 10.5 %) come from the sponsor's 2025 reports and the US label. They are not PubMed-indexed and could not be checked in this session.
7. **Decision use.** This is a population-level teaching and research model, not a tool for treating an individual patient.

## 5. Files changed · 변경 파일

`bp_mrgsolve_model.R` (rewritten), `bp_trials.R` (new), `bp_fit.R` / `bp_fit.csv` / `bp_fit_output.txt` (new), `bp_validation.R` / `bp_validation_output.txt` / `bp_calibration.csv` (new), `bp_shiny_app.R` (rewritten; sources the model), `bp_shiny_test.R` (new), `bp_references.md` (rewritten, 63 verified PMIDs), `bp_qsp_model.dot/.svg/.png` (revised and re-rendered), `README.md` (updated), this report.
