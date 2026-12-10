# ACC QSP model — validation report
# 부신피질암 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-10 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine. **Two sessions validated this model independently and in parallel** (`session_01Krc5guBtVgwXQn9iZknG4D` and `session_01Krc5gwhYkhCnTeb8wXRWgR`); this report is the merge. The two agreed on the central defect (an uncalibrated tumour arm) and on both reference errors, and each found defects the other missed — §2 marks which. |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026-08, 52 compartments, compiled and ran) → **v2.0** (this validation, same 52 states, recalibrated, + virtual-trial layer) |
| Verdict | **v1: partial.** It compiled, ran end to end, and its PK/steroid physiology was sound, but its oncology arm was not calibrated to any trial: a single deterministic patient was labelled "PR" and the kill slopes made EDP-M an 88 % ORR regimen against 23.2 % observed; cortisol-secreting tumours were given zero chance of responding to pembrolizumab, which the trials contradict; mitotane was modelled as *inducing* tumour P-gp although the cited source reports the opposite; cortisol-secreting patients started at a normal hormonal state; and 2 of 46 references were wrong, one of them inverting its paper's conclusion. **v2 passes**: 36 of 36 calibration targets fall within range. §5 lists what remains uncertain. |

## 1. What was checked · 검증 항목

| Area | Method |
|------|--------|
| Code | v1 was compiled and all 18 scenarios run (they did run: v1 was not broken). v2 runs with `Rscript acc_reference_run.R` (~9 min), which regenerates `acc_reference_output.txt` **and** `acc_calibration.csv`. |
| ODEs | Time in days; mitotane in mg and mg/L; cortisol in µg/dL with volumes in dL; tumour in mL. The untreated non-secretor is a genuine fixed point (max drift of any hormonal/metabolic/immune state over 1 year: **0.30 %**). Every parameter is tagged `[LIT]`, `[CAL]` or `[ASSUMED]` in its annotation. |
| Calibration | 36 targets in `acc_calibration.csv`: steady state, mitotane PK (Arshad 2018, Kerkhofs 2013, Corso 2021), virtual PK population (Kerkhofs 2013, Mauclère-Denost 2012), steroids and induction (Chortis 2013, Nader 2006, van Erp 2011), and **virtual trials of 300 patients per arm** for Megerle 2018, FIRM-ACT, the two pembrolizumab phase 2 studies and GALACTIC. |
| Shiny | All 39 outputs rendered in `shiny::testServer` under 4 input sets (**0 errors**), then the app was launched and all 12 tabs viewed in headless Chromium with the virtual population and virtual trial executed: **0 `shiny-output-error`, 0 page errors**. |
| Map | Checked for ODE-state labels, edge direction and inhibition semantics; corrected (§2); re-rendered to SVG and 150 dpi PNG (203 labelled nodes, 20 clusters, 301 edges). |
| References | `python3 scripts/validate_refs.py adrenocortical-carcinoma/acc_references.md`: v1 **44/46** → v2 **50/50** (4 calibration sources added). |

## 2. Defects found in v1 · v1 에서 발견한 결함

### Oncology calibration — the main failure
1. **No response rate was ever compared with a trial.** v1 judged efficacy from one deterministic patient per scenario and printed a RECIST label. A single curve cannot be compared with an ORR. Re-running v1's parameters through a virtual trial gives **EDP-M ORR 88 %** against the observed 23.2 % (FIRM-ACT), and mitotane monotherapy well above Megerle 2018's 20.5 %. The kill slopes (`SLPETO` 0.35, `SLPDOX` 0.55, `SLPCIS` 0.60) were roughly 8-fold too steep.
2. **Cortisol-secreting tumours could not respond to pembrolizumab at all** (`GCIC50` 0.55 drove the immune term to a level where no secretor ever responded). Habra 2019 reports a partial response in a cortisol-producing ACC, and three more secreting tumours with stable disease. The mechanism (Landwehr 2020: glucocorticoid excess depletes TILs) lowers the response probability; it does not abolish it.
3. **`EMAXPD1` = 2.2 was fitted to the typical patient**, so the model had one uniform response instead of a responding minority. Responses in ACC come from an immunogenic tail (MSI-H/MMR-D, high TMB), which v2 represents with a heavy-tailed `TMBFAC`.

### Mechanism
3b. **Tumour cortisol and IGF2 output were normalised to each patient's own baseline volume** (`TFRAC = 2·TUM/(TUM + TUM0)`), so a 50 mL and a 1,500 mL secreting tumour produced identical cortisol on day 0 — harmless for one fixed patient, wrong as soon as baseline burden varies across a virtual population. v2 normalises to a fixed reference volume `TUMREF`; the 1,500 mL / 50 mL presenting free-cortisol ratio is now 3.0. *(Found by the parallel session.)*
4. **Mitotane was modelled as inducing tumour P-gp** (`FPGPIND` = 0.25), reducing intratumoural drug delivery. The reference cited at that node, Bates 1991, reports the **opposite**: clinically achievable mitotane concentrations *reverse* mdr-1-mediated efflux and raise cytotoxicity. Theile 2015 does find ABCB1 induction *in vitro* via PXR but also that o,p'-DDD does not inhibit P-gp *function*. The literature conflicts; v1 silently picked one direction. v2 makes it a signed parameter `PGPMIT`, **default 0 (neutral)**, and reports both directions.
5. **Glucocorticoid deficiency boosted anti-tumour immunity above normal.** The immunosuppression term was normalised at normal cortisol but not capped, so an under-replaced adrenolysed patient got a supra-normal effector-cell drive — i.e. *lowering* the hydrocortisone dose shrank the tumour. Capped at 1 in v2.
6. **A "cortisol-secreting" patient started with normal cortisol, normal ACTH and an intact contralateral adrenal**, then became Cushingoid over the first weeks of the simulation. Patients present after months of autonomous secretion. v2 adds `presenting_init()`, which runs the untreated secretor with the tumour frozen and uses the result as the day-0 state (free cortisol ratio day 30 / day 0 = 1.000). This required `$MAIN` to stop overwriting `init()` (states are now assigned only when not supplied).

### PK
7. **Mitotane exposure was ~20 % too high.** With `CLMIT0` = 48 L/day the typical high-dose start gave AUC₀₋₈₄ 1,338 mg/L·d against 1,013 ± 494 observed, and a 12-week maximum of 22.6 mg/L against a median 14.3 (Kerkhofs 2013). v2 uses 60 L/day (1,134 and 16.6).
8. **Neither dose regimen matched the trial they claimed to reproduce.** v1's "low-dose ramp" took 4 weeks to reach 3 g/day; Kerkhofs 2013 reached it on day 7. Its high-dose arm started at 6 g with no titration and had no TDM-style maintenance. Both now follow the published protocols (cumulative 432 g and 243 g by day 84; trial means 440 and 272 g).
9. **The virtual PK population hard-coded `CLMIT0 = 48`**, so it silently ignored any clearance change — including this recalibration — and `analytic_depot()` carried a stale clearance in its default argument.
10. **`SECRETOR` defaulted to 1**, so every scenario that did not say otherwise was a cortisol-secreting patient, including the ones described as plain PK runs.
11. **Scenarios 01-04 and 18 gave mitotane without hydrocortisone replacement**, i.e. simulated adrenolysis to 5 % of adrenal mass with no cover, which is not how the drug is given.

### Endpoint definition
11b. **The free-cortisol result was reported against an over-replaced control.** Hydrocortisone 20 mg/day gives ~2.2× healthy daily cortisol production, so "100 % of control" in result E is not "normal". v2 prints both denominators. *(Found by the parallel session.)*
12. **Progression was judged against the global minimum sum of diameters**, which can hide an early progression behind a later, deeper nadir. v2 uses the running nadir (RECIST 1.1) in the model, the reference run and the Shiny app.

### References (v1: 46 entries, 44 correct)
13. **#16 inverted its source.** It was cited as "**Decreased** Plasma Mitotane Levels Are Associated with **Improved** Recurrence-Free Survival"; PMID 31684071 is "Mitotane Concentrations Influence the Risk of Recurrence in Adrenocortical Carcinoma Patients on Adjuvant Treatment", whose finding is that *reaching* 14 mg/L lowers recurrence — the opposite claim, and the opposite of what the model encodes.
14. **#29 (SIRAC sunitinib) carried PMID 22851488**, which is "Vasomotor symptoms and insulin resistance in the study of women's health across the nation". Corrected to 22837187.

## 3. What changed in v2 · v2 의 변경

- **Virtual-trial layer** (`draw_patients`, `vtrial`, `RECIST_score`, `km_median`, `summarise_trial`): patients vary in growth rate, mitotane sensitivity, cytotoxic sensitivity, immunogenicity, baseline burden, adipose mass and clearance; four trial populations (Megerle, FIRM-ACT, GALACTIC, pembrolizumab) differ in baseline burden, secretor fraction, prior mitotane exposure and growth. Endpoints are scored as the trials scored them.
- **`acc_validate()`** writes `acc_calibration.csv`: 35 targets, each marked `cal` (used in fitting), `pred` (not used) or `struct` (structural).
- **Presenting state** for secretors; **`$MAIN` no longer overwrites `init()`**.
- **Secretion scaled to a fixed reference volume** (`TUMREF`) instead of the patient's own baseline.
- **Recalibrated**: `CLMIT0` 48 → 60; `KGROW` 0.0047 → 0.0036; `SLPMIT` 0.010 → 0.011 with log-SD 1.4 between patients; `SLPETO` 0.35 → 0.042; `SLPDOX` 0.55 → 0.066; `SLPCIS` 0.60 → 0.053; `SLPSZ` 0.030 → 0.004; `EMAXPD1` 2.2 → 0.2 with a heavy-tailed `TMBFAC`; `GCIC50` 0.55 → 1.0; `ATREG` 0.80 → 0.40.
- **`FPGPIND` → `PGPMIT`** (signed, default neutral); immunosuppression capped at 1; `SECRETOR` defaults to 0; hydrocortisone added to the mitotane scenarios from day 21.
- **Shiny**: clearance read from `$PARAM` instead of a hard-coded 48 in three places; patient-sensitivity sliders; a virtual-trial runner and the full `acc_calibration.csv` in tab 11; the RECIST fix.
- **Map**: six `[ODE: X]` labels corrected (`CEST`, `FCHOL`, `HCC`, `MITCNS`, `NEUT`, `cortisol-driven` are not states of that name), the ACTH → contralateral-atrophy edge was drawn as inhibition when the mechanism is loss of a trophic signal, the P-gp edges relabelled as directionally uncertain, and the header's results A, B, D and F rewritten to the v2 numbers.

## 4. Calibration results (36 / 36 within range)

Full table: [`acc_calibration.csv`](acc_calibration.csv). Selected rows (model vs observed):

| Group | Target | Model | Observed | Use |
|-------|--------|-------|----------|-----|
| Steady state | Max drift, untreated non-secretor, 1 y | 0.30 % | 0 | struct |
| Steady state | Presenting free cortisol, 1,500 mL vs 50 mL secretor | 3.01× | > 1 | struct |
| Mitotane PK | Apparent Vss | 5,966 L | 6,086 (CV 81.5 %, Arshad 2018) | cal |
| Mitotane PK | Max level by week 12, high / low dose | 16.6 / 10.7 mg/L | 14.3 / 11.3 (Kerkhofs 2013) | cal |
| Mitotane PK | AUC₀₋₈₄, high / low dose | 1,134 / 637 mg/L·d | 1,013 ± 494 / 555 ± 168 | cal |
| Mitotane PK | Terminal t½, uninduced / induced | 69 / 33 d | 18-160 (Corso 2021) | struct |
| PK vpop | Reached ≥ 14 mg/L by week 12, high / low | 63 / 15 % | 50 % (10/20) / 33 % (4/12) | pred |
| PK vpop | Reached ≥ 14 mg/L within 1 month, high dose | 21.5 % | 27 % (6/22, Mauclère-Denost 2012) | pred |
| Steroids | Hydrocortisone inactivated by the induced pathway | 57 % | > 50 % (Chortis 2013) | cal |
| Steroids | Free cortisol, HC 20 / HC 50 mg + mitotane | 36 / 87 % of control | deficient / restored by doubling | pred |
| Induction | CYP3A4 fold at steady state | 4.1 | strong, durable (van Erp 2011) | cal |
| Megerle 2018 | Mitotane monotherapy ORR / PFS | 16.0 % / 3.9 mo | 20.5 % / 4.1 mo | cal |
| FIRM-ACT | EDP-M ORR / PFS | 21.3 % / 4.5 mo | 23.2 % / 5.0 mo | cal |
| FIRM-ACT | Sz-M ORR / PFS | 8.7 % / 2.3 mo | 9.2 % / 2.1 mo | cal |
| FIRM-ACT | PFS ratio EDP-M / Sz-M | 1.92 | 2.4 (HR 0.55) | pred |
| Pembrolizumab | ORR / PFS / PF at 27 weeks | 17.3 % / 3.0 mo / 39 % | 14-23 % / 2.1 mo / 36 % | cal, pred |
| Pembrolizumab | ORR secreting vs non-secreting | 5.5 % vs 26.0 % | > 0, lower in secretors | pred |
| GALACTIC | PFS ratio linsitinib / placebo | 1.13 | no benefit (HR 0.94 for OS) | pred |

## 5. Misses, weak passes and limitations · 미흡한 점

**No target is currently missed**, but several passes are weak or rest on assumptions:

- **Mitotane monotherapy PFS (3.9 mo vs 4.1 observed)** sits in the lower half of its range, and the model's PFS is scored on daily assessment while trials scanned every 8-12 weeks, which shortens model PFS relative to the trials across every arm.
- **The virtual populations are reconstructions**, not the trial datasets: baseline burden, secretor fraction, prior-mitotane fraction and the growth multipliers are assumed. Median PFS moves by a few weeks with the random seed at n = 300.
- **The P-gp direction is unresolved** (§2.4). With `PGPMIT` = −0.4 (Bates) EDP-M gives 25.7 % / 6.0 mo; neutral, 22.0 % / 4.5 mo; with +0.6 (Theile/v1), 18.7 % / 4.2 mo. Whether adding mitotane to EDP helps or hurts in this model hinges on a parameter no trial can settle, because EDP has never been given without mitotane.
- **`FM3A4ETO` = 0.35 is still assumed.** No mitotane-etoposide interaction study was found; the 2-fold clearance increase follows from the CYP3A4 induction magnitude and etoposide's metabolised fraction. It sets the size of result D.
- **`KPFAT` = 203 L/kg is back-calculated** from the reported apparent Vss, not a measured partition coefficient. Yin 2021 independently supports fat mass as a covariate on the central volume.
- **No circadian rhythm**; cortisol is a daily mean with TID hydrocortisone, so instantaneous values in the scenario table are inter-dose troughs and should be read as daily means.
- **Single Gompertz growth** with no cyst/necrosis structure, no radiotherapy, no resection status (R0/R1/R2) and no later lines (cabozantinib, temozolomide).
- **Overall survival is not modelled**, so FIRM-ACT's OS result (14.8 vs 12.0 months, not significant) and GALACTIC's OS endpoint are only addressed through PFS.

## 6. Files changed · 변경된 파일

| File | Change |
|------|--------|
| `acc_mrgsolve_model.R` | Presenting state, `$MAIN`/`init()` fix, P-gp sign parameter, immunosuppression cap, recalibrated PK and kill slopes, Kerkhofs regimens, virtual-trial layer, `acc_validate()` |
| `acc_calibration.csv` | New: 36 targets with model value, observed value, range, use and source |
| `acc_reference_run.R` | Conclusions computed instead of hard-coded; RECIST fix; sections D, F and G extended with virtual trials; section V prints the calibration table |
| `acc_reference_output.txt` | Regenerated |
| `acc_shiny_app.R` | Clearance from `$PARAM`, patient-sensitivity sliders, virtual-trial tab, calibration CSV table, RECIST fix, v2 text |
| `acc_qsp_model.dot/.svg/.png` | Six ODE labels, ACTH edge, P-gp edges, header results A/B/D/F; re-rendered (203 nodes, 20 clusters, 301 edges) |
| `acc_references.md` | #16 title corrected (it inverted the paper), #29 PMID corrected, #28 annotation rewritten for the P-gp conflict, 4 calibration sources added, ASSUMED table updated: **50/50 verified** |
| `README.md` | Rewritten for v2 |
