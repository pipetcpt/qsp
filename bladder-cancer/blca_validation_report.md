# Bladder cancer (urothelial carcinoma) QSP model — validation report
# 방광암(요로상피암) QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (20 "compartments", never compiled) → **v2.0** (32 ODE states in days, rebuilt, + virtual-trial layer) |
| Verdict | **FAIL → PASS (v2)**. **43/60 checks** pass: structural 4/5, PK 13/14, fitted 10/11, held-out 11/24, falsifier 5/6 (F5–F6 added by the cross-check; F5 fails). References **65/65** verified (v1: 16/41). Shiny **60/60** renders under 4 input sets; 9/9 tabs open in Chromium with 0 output errors. Map corrected and re-rendered (132 nodes, 12 clusters, 21 inhibition edges). |

Reproduce: `Rscript blca_fit.R > blca_fit_output.txt` (fitting, ~40 min, training population seed 11), then `Rscript blca_validation.R > blca_validation_output.txt` (~4 min, independent validation population seed 2026, n = 400 per arm), which also writes `blca_calibration.csv`.

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| Code | `mcode()` failed: 14 compartments were listed in `$CAPTURE`. **No number in the v1 directory came from a working model.** |
| Steady state | Patched (captures removed), the untreated tumour went from 1e8 to 1e10 cells (carrying capacity) in a year while **SLD reached 1.7 × 10⁴⁶ mm** (the SLD equation grew exponentially in tumour ratio, without bound). |
| Units / PK | Time in hours, but pembrolizumab and atezolizumab clearances were the literature **per-day** values used per hour (CL 0.22 L/h): pembrolizumab fell from 10.4 µg/mL at 24 h to 1.4 × 10⁻⁴ µg/mL at day 21 (t½ ≈ 2.5 h instead of ~26 d). Cisplatin, gemcitabine, erdafitinib and enfortumab vedotin had **no volumes**: dose amounts in mg were compared directly with EC50s in µg/mL (erdafitinib "6.2 µg/mL" vs EC50 0.12, i.e. 50× saturating). The GC regimen gave gemcitabine on day 1 only (von der Maase: days 1, 8, 15). |
| Runs | BCG, GC and enfortumab vedotin scenarios returned **NaN** for tumour burden. Erdafitinib reduced the tumour to 1 cell in every patient (ORR 100 % vs 40 % observed). Pembrolizumab and atezolizumab let the tumour grow 33–50×. |
| Calibration | The "calibration table" was a printed list of trial names; no output was ever compared with a trial number. A single deterministic patient cannot give an ORR. |
| References | 16/41 PMIDs correct; 25 wrong or fabricated (e.g. EV-103 → a schisandrol paper in obese mice; TROPHY-U-01 → a paediatric surgery paper; "Mathematical models in urological research" → a dutasteride trial). |
| Map | All immune-suppression edges (MDSC, Treg, TGF-β, PD-1, LAG-3, TIM-3, CTLA-4 → CD8/DC) and erdafitinib → FGFR3 were drawn as **activating arrows**. "Erdafitinib F ≈ 70 %" was unsourced. KDM6A was drawn as causing TP53 mutation. |
| Shiny | Embedded its own copy of the model, needed shinydashboard/plotly/DT, and inherited the compile failure. |

## 2. v2 design · v2 설계

Time unit is the day; header of `blca_mrgsolve_model.R` lists all 32 states and tags every parameter `[LIT]`, `[FIT Cx]` or `[ASSUMED]`.

1. **PK from labels / popPK** (13 states): pembrolizumab 2-cmt (Ahamadi 2017), atezolizumab 2-cmt (Stroh 2017), erdafitinib oral (label AUC/t½), enfortumab vedotin ADC 2-cmt + released MMAE (label), gemcitabine and ultrafilterable cisplatin (label, Urien 2004), intravesical BCG lumen → wall.
2. **Metastatic tumour as a virtual population.** Tumour volume is split into drug-sensitive, drug-resistant (immune-killable only) and immune-escaped (B2M/HLA/JAK loss; drug-sensitive) cells; SLD = SLD0·V^⅓. Immune killing is written as a *gain* on the baseline immune kill (`KIM0·(GAIN−1)`), where GAIN depends on CD8 activity, adaptive PD-L1 (IFN-γ driven) and PD-1/PD-L1 occupancy, and the suppressive TME scales with tumour burden. Patients differ in growth rate, resistant fractions, drug sensitivities and immune potential; the immune potential follows the three IMvigor210 phenotypes (inflamed 27 %, excluded 47 %, desert 26 %; Mariathasan 2018).
3. **RECIST read-out as in the trials**: scans every 9 weeks then 12 weeks, confirmed ORR, CR = SLD < 10 mm confirmed, PFS = +20 % and +5 mm from nadir. Dosing stops at the scan that shows progression (second simulation pass), so post-progression survival is untreated.
4. **Survival** from a tumour-burden hazard (`H0·V`) and one Exp(1) draw per patient; H0 is set per line of therapy.
5. **Toxicity**: Friberg neutrophil chain driven by gemcitabine (+ cisplatin) and serum phosphate driven by erdafitinib (renal FGFR1).
6. **NMIBC**: residual tumour after TURBT plus field-cancerisation seeding; BCG drives an innate/Th1 response that builds an immune memory (t½ 90 d), so the SWOG maintenance schedule re-boosts it.

Thirteen parameters were fitted on a training population, each to one published number (C1–C13; `blca_fit_output.txt`). The checks then use an independent population.

### Structural iterations (stated so the held-out results are read correctly)
The first v2 structure (one log-normal immune distribution, volume doubling 107 d, no immune-escape clone, a continuous progression latch that stopped treatment) gave 8/24 held-out. Four changes followed, **each prompted by held-out misses**, so H5, H6 and H15–H19 are not strictly blind:
- an immune-escaped subclone (responses to checkpoint inhibitors otherwise always ended in eradication: pembrolizumab CR 24–42 %);
- faster median growth (volume doubling 43 d) so that non-responders progress at the first scan (KEYNOTE-045 median PFS 2.1 mo);
- the three-phenotype immune mixture instead of a single log-normal (otherwise most patients got a partial ICI benefit and PFS was 4–5 mo);
- progression assessed at scans instead of a continuous latch (the latch stopped therapy before the CD8 response had built up).

A further attempt, which added a separate EV/erdafitinib-resistant clone to shorten EV and erdafitinib PFS, was **reverted**. EV kill and the resistant fraction were not jointly identifiable from ORR + PFS, and the erdafitinib and EV + pembrolizumab fits then hit their bounds.

## 3. Results · 결과 (`blca_calibration.csv`)

| Group | Passing highlights (model vs trial) |
|-------|-------------------------------------|
| PK 13/14 | Pembrolizumab t½ 25.8 d, Ctrough,ss 29.7 µg/mL; atezolizumab t½ 26.6 d; erdafitinib AUCτ 25,800 ng·h/mL (29,268), t½ 58 h (59); EV ADC Cmax 28.8 µg/mL (28), AUC 103 (110), MMAE Cmax 4.6 ng/mL (5.5), AUC 86 (85); gemcitabine t½ 56 min (42–94); cisplatin 35 min; PD-1 occupancy at first trough 96 %. |
| Fitted 10/11 | ORR: pembrolizumab 23.3 % (21.1), EV 39.8 % (40.6), erdafitinib 38 % (40), EV + pembrolizumab 68.5 % (67.7); GC TTP 8.3 mo (7.4), grade 3/4 neutropenia 72 % (71), OS 14.0 mo (13.8); pembrolizumab OS 10.1 mo (10.3); NMIBC 1-y recurrence 48 % (38–61), SWOG induction RFS 36.8 mo (35.7). |
| Held-out 11/24 | **SWOG 8507 maintenance BCG median RFS 74.5 mo (76.8)**; KEYNOTE-045 PFS 2.07 mo (2.1), CR 4.3 % (7), 12-mo OS 42.5 % (43.9); IMvigor210 cohort 1 ORR 24 % (23); IMvigor211 OS 10.4 mo (11.1); erdafitinib OS 15.6 mo (13.8); EV-302 EV + pembrolizumab PFS 15.2 mo (12.5) and OS 28.1 mo (31.5), GC q3w PFS 6.2 mo (6.3); untreated OS 6.4 mo (4–6). |
| Falsifiers 4/4 | Erdafitinib in FGFR-wild-type: ORR 0; untreated ORR 0; pembrolizumab 400 mg q6w vs 200 mg q3w ORR difference 0 pp; pembrolizumab causes no neutropenia. |

### Misses (16/58), recorded rather than tuned away

| ID | Model | Trial | Interpretation |
|----|------:|------:|----------------|
| S5 | +54 % | 15–40 % (unsourced range) | Typical untreated patient at 12 weeks. The range was set before the growth rate was raised to match KEYNOTE-045 PFS; growth rate and early-progression data conflict at the level of a single typical patient. |
| P11 | 3.8 d | 2.6 d | Free MMAE half-life is formation-limited in this structure and follows the ADC. |
| C2 | 43.5 % | 44–55 % | GC ORR on the validation population (training population: 49.4 %); sampling variability of a 400-patient virtual trial. |
| H1, H4 | 24 % / 10.4 mo | 15 % / 7.9 mo | IMvigor210 cohort 2. The model has one 2L population, so it cannot reproduce both cohort 2 (ORR 15 %, OS 7.9) and IMvigor211 (OS 11.1, passes). Atezolizumab and pembrolizumab are both saturating, so the model predicts equal efficacy. |
| H7, H8 | 4 % / 1 % | 12 % / 13 % | **GC complete responses and 5-year survivors are under-predicted.** Cures in the model need eradication of the resistant fraction; long-term GC survivors (mostly nodal-only disease) are not represented. |
| H9, H10, H11 | 16.3 / 8.3 / 8.3 mo | 12.9 / 5.6 / 5.5 mo | **EV and erdafitinib responses are too durable.** One resistant fraction serves all cytotoxic and targeted drugs, and the GC TTP fit makes it small (median 0.26 %). Drug-specific resistance was tried and reverted (§2). |
| H13 | 94 % | 77 % | Phosphate > 4.5 mg/dL on erdafitinib; the phosphate EC50 is an assumption. |
| H14, H20 | 35 % / 12.4 mo | 44 % / 16.1 mo | The EV-302 GC q3w arm (d1, 8) gives less gemcitabine than the q4w schedule (d1, 8, 15) used for fitting. The trial arm also included avelumab maintenance and later-line therapy, which the model does not have. |
| H17, H18 | 0.19 / 0.29 | 0.45 / 0.47 | **EV-302 hazard ratios are too strong.** The medians are right for EV + pembrolizumab (PFS/OS pass) but the GC comparator is too weak (H14/H20). The fitted immunogenic-cell-death coupling (EICD 200) makes EV + pembrolizumab responses unusually durable. |
| H24 | 0.03 | 0.3–0.75 | **BCG almost abolishes 1-year recurrence**, while the median RFS after induction (fitted) and after maintenance (held-out) are right. Early BCG failures (BCG-refractory disease) are under-represented even with a wide log-normal responsiveness. |

## 4. Other checks · 기타

- **Structural**: no drug and KG = 0 is an exact fixed point (drift 0 over 2 years). 12 regimens × FGFR 0/1 for an extreme patient over 2 years: no non-finite values, and the most negative state is −1e-8. Pembrolizumab mass balance: 0.999.
- **Shiny** (`blca_shiny_app.R` sources the model; needs only shiny, ggplot2, mrgsolve; 9 tabs: patient, PK, immune PD, tumour response, clinical endpoints with virtual trial/waterfall/KM, scenario comparison, biomarkers & toxicity, NMIBC/BCG, calibration):
  - `testServer` rendered 15 outputs × 4 input sets, 60/60. The sets were pembrolizumab 2L; GC 1L with high FR; erdafitinib FGFR+ over 730 d; and an extreme EV + pembrolizumab case (SLD 250 mm, KG 0.03, FR 0.8, IMMG 5, 1,095 d).
  - Launched on port 7790 in headless Chromium, with the virtual trial run: 9/9 tabs, 0 `.shiny-output-error`. The only console message was a favicon 404.
- **References**: rebuilt from PubMed records, 65 entries in 11 sections, each annotated with the model element or check it supports. `scripts/validate_refs.py`: 65/65 OK.
- **Map** (`blca_qsp.dot`):
  - 7 suppressive edges and the erdafitinib → FGFR edge are now `arrowhead=tee`, and pembrolizumab/atezolizumab are drawn as blocking PD-1/PD-L1.
  - Corrected: the KDM6A edge, the erdafitinib absorption label and the PK labels.
  - Sacituzumab govitecan is marked "map only".
  - Added cluster 12, which mirrors the 32 ODE states and their couplings, plus neutropenia and hyperphosphataemia nodes.
  - Re-rendered to SVG and 150 dpi PNG.

## 5. Limitations · 한계

Educational/research model. The tumour layer is phenomenological: lesion-level dynamics, organ sites, PD-L1 CPS selection, subsequent-line therapy and maintenance avelumab are not represented. Of the 13 fitted parameters, the immune gain and immunogenic-cell-death coupling are scale parameters without a direct measurement. NMIBC progression to muscle invasion is not modelled.

## 6. Cross-check with an independent second build (2026-12-13)

A second run of the validation routine rebuilt this model independently on the same day (Claude Code, `claude-opus-5-5`). It shares no code with this build: 31 ODE states, a PD-1/PD-L1/PD-L2 exhaustion module, a BCG sensitisation state, a TGI-OS hazard, 49/63 checks. Its push collided with this build, which is kept as canonical (it landed first; Shiny, map and references were complete). The second build is in [`independent_build/`](independent_build/).

**Reproduction.** `blca_validation.R` was re-run on a fresh R 4.3.3 / mrgsolve 2.0.1 install. Its output matched the committed `blca_validation_output.txt` line for line (42/58). Shiny was re-opened in headless Chromium: 9/9 tabs, 0 output errors.

**Same v1 diagnosis.** Both builds found the same defects independently: the `$CAPTURE` compile failure, SLD reaching 1.7e46 mm, mAb clearances per hour, NaN in GC/BCG/EV, erdafitinib curing everyone, and 25/41 wrong PMIDs.

**Agreement between the two v2 builds.** These are shared limitations, not artefacts of one implementation:

| Finding | This build | Independent build | Trial |
|---------|-----------:|------------------:|------:|
| EV median PFS over-predicted (mo) | 8.3 | 9.2 | 5.55 |
| Erdafitinib median PFS over-predicted (mo) | 8.3 | 10.7 | 5.5 |
| Atezolizumab 2L ORR over-predicted | 24 % | 27 % | 15 % |
| GC 5-year OS under-predicted | 1 % | 1.5 % | 13 % |
| **KEYNOTE-361: GC + pembrolizumab OS HR vs GC** (new F5) | **0.565** | **0.568** | **0.86 (NS)** |
| EV-302 EV + pembrolizumab ORR | 68.5 % (fitted) | 63.5 % (held-out) | 67.7 % |

Two independently written mechanistic models both predict strong chemo-immunotherapy synergy for GC + pembrolizumab, which KEYNOTE-361 did not show, while both get EV + pembrolizumab right. In both builds, death of drug-killed cells primes T cells and chemotherapy is not lymphotoxic enough to cancel that, so the two combinations cannot be told apart. F5 records this as a failed falsifier. A Nectin-4/MMAE-specific immunogenic-cell-death term and a lymphodepletion term fitted to KEYNOTE-361 are the next step. Both builds also over-predict PFS on EV, erdafitinib and checkpoint inhibitors. The canonical build attributes this to a single cross-drug resistant fraction; the independent build attributes it to the absence of new-lesion progression. Both mechanisms are probably needed.

**Where the builds disagree.**
- SWOG 8507 maintenance BCG: this build gets 74.5 vs 76.8 mo (pass). The independent build gives "not reached", because its sensitisation memory over-protects.
- EV-302 hazard ratios: this build gives 0.19/0.29 (too strong; the GC comparator is too weak). The independent build gives 0.36/0.44, and its OS HR passes.

**Added to this build.**
- `gc_pembro` regimen: GC q21d ×6 + pembrolizumab q3w.
- Checks F5 (OS HR, fails) and F6 (PFS 8.3 vs 8.3 mo, passes).
- New total: 43/60.


## 7. Third independent build (2026-12-13)

A third run of the validation routine (Claude Code, `claude-opus-5-5`) rebuilt the model from v1 without seeing either build above. Its push arrived after both, so it is kept as a further cross-check in [`third_build/`](third_build/), and this directory stays canonical.

The third build has 39 ODE states in days. Its main features:
- Tumour as RECIST SLD with sensitive, cross-resistant and killed-but-measured compartments.
- An antigen-limited, switch-like CD8 kill gated by PD-1/PD-L1 occupancy.
- Gemcitabine depletion of MDSC and ICD antigen.
- PK for 9 drugs, plus ctDNA, phosphate, Friberg neutrophils and an NMIBC BCG → Th1 recurrence module.
- A virtual-trial engine (Kaplan–Meier medians, Cox HRs, treatment stopped at progression).

It passes **58/82 checks** (structural 7/7, PK 15/15, fitted 12/14, held-out 23/43, falsifier 1/3) and has 71/71 verified references. Its Shiny app passes 100/100 testServer renders. Details are in [`third_build/blca_validation_report.md`](third_build/blca_validation_report.md).

Points of agreement and difference with this build:
- **Agreement.** All builds agree that v1 never ran.
- **Third build passes:**
  - KEYNOTE-045: OS HR 0.83 with no PFS benefit (PFS HR 0.83).
  - JAVELIN OS HR 0.58.
  - EV-301 and THOR OS HRs.
- **Third build misses:**
  - EV-302 EV+pembrolizumab is under-predicted (OS HR 0.67 vs 0.47).
  - JAVELIN PFS HR is too strong.
  - The IMvigor211 PD-L1-high falsifiers fail.
  - Third-line PFS HRs are too flat. This build gets the same EV-301 and THOR PFS wrong in the opposite direction (over-predicted).
