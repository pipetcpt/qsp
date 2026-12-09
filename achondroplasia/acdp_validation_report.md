# Achondroplasia QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-09 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3 + mrgsolve 2.0.1 (compiled and executed), shiny `testServer` + headless Chromium (Playwright), Graphviz, PubMed E-utilities |
| Model version | v1 (original, 2026-07-01) → **v2** (this validation) |
| Verdict | **v1 failed**: it did not compile in mrgsolve 2.0.1, and as written it mixed time units, had no age dependence and was never calibrated (its run block was commented out). **v2 passes** the checks below, with the misses listed in §4. References were already correct (50/50) and have been extended to 62/62. |

## 1. Defects found in v1

### Code / ODEs
1. **Did not compile.** Two build errors: compartments were listed in `$CAPTURE` ("compartment should not be in $CAPTURE"), and states were assigned in `$MAIN` (`PERK = PERK_BASE`, `HEIGHT_CM = HEIGHT0`, …; C++ "assignment of read-only reference"). Initial values must be set through `PERK_0` etc. Defects 2–6 are therefore read from the code as written.
2. **Mixed time units.** Doses and PK were in hours, but the structural rates were described as slow (years) and applied per hour (`K_FM` 0.015/h → t½ 46 h, `K_SPCANAL` 0.010/h → t½ 69 h, `K_OTITIS` 0.05/h → t½ 14 h). The "slow remodelling" of the foramen magnum and spinal canal would have equilibrated within days, and the otitis rate would have fallen from 4.5 to ~1 per year within 2 days.
3. **No age dependence.** Untreated growth velocity was a constant 3.9 cm/y at every age, so infant growth and growth-plate closure were missing. Height z used an ad-hoc relaxation term that did not relate to height.
4. **Drug effects not calibrated.** No simulation was run (the run block was commented out); the claimed +1.57 cm/y for vosoritide was not reproduced or checked. Vosoritide t½ was 15 min against the observed 24–28 min.
5. **Scenarios 8–10 were not implemented.** "Growth hormone" set a flag giving a fixed 6 % AGV boost. "Vosoritide + FMD surgery" was identical to vosoritide alone. "60 % adherence" ran all doses (the drop-dose code was a stub).
6. **Infigratinib** PK used a fixed 480 L volume regardless of body size, and the phosphate term had no exposure basis.

### Shiny app
7. Depended on `bslib`, `plotly` and `DT`, used inputs (baseline height, z-score, FM area) that the model ignored, and showed static numbers for trial outcomes.

### Mechanistic map
8. Nodes without an explicit fill rendered as dark boxes with unreadable text (default fill = border colour).
9. Inhibitory edges were drawn as activations: PKGII → RAF1 "inhibits", MAPK counter-inhibition → ERK, ERK → chondrocyte proliferation "inhibits", SOX9 → RUNX2 "represses", infigratinib → FGFR3 autophosphorylation "blocks".
10. Wrong directions: incidence → G380R (epidemiology drawn as a cause), systemic cGMP → growth-plate cGMP, spinal canal → infant kyphosis, and TransCon CNP release fed the vosoritide compartment. Labels gave vosoritide t½ 15–20 min and infigratinib t½ ~20 h.

### References
11. All 50 PMIDs matched their titles. Two narrative notes contained regulatory statements that needed updating (PROPEL 3 publication, navepegritide approval date and pathway).

## 2. Changes made (v2)

- **ODE model rewritten**: 21 compartments in hours, with steady-state `*_0` initial values. Untreated height and sitting height at any start age are obtained by integrating from birth (47 cm).
- **Growth**: `AGV = AGV_ACH(age) + GAIN(age)·(1 − DHYP) + GH term`. `AGV_ACH` (a two-exponential curve with a closure sigmoid at 14.8 y) was fitted to ACH height references (65 cm at 1 y, 90 cm at 5 y, 105 cm at 8.7 y, adult 127.5 cm) and to placebo AGVs (4.41 at ~6 y, 3.94 at ~8.7 y). `GAIN(age)` is a Hill function of age (A50 2.26 y, n 2.6, max 1.9 cm/y). It is needed because the same CNP pathway rescue gave +0.92 cm/y in infants and +1.57 cm/y at 8–9 y.
- **Mechanistic chain**: CNP → NPR-B activation (EC50 1.5 ng/mL, the Cmax-AGV EC50 from Chan 2022) → PKGII signal (t½ 11 h) → inhibition of RAF1→ERK flux; infigratinib inhibits the FGFR3 kinase (Hill 2.5). pERK → proliferative deficit (t½ 7 d) → hypertrophic deficit (t½ 14 d) → AGV.
- **PK** from published data: vosoritide (Chan 2022), navepegritide as prodrug → CNP-38 (release fraction calibrated to ApproaCH), infigratinib (adult label PK scaled allometrically), somatropin with IGF-1 and desensitisation.
- **Biomarkers / safety**: urinary cGMP (Chan 2022 Emax/EC50/Hill), transient MAP fall, serum phosphate via FGFR1 (illustrative magnitudes).
- **Virtual population** (`acdp_vpop`, IIV on untreated velocity and growth-plate responsiveness) and **trial replay** (`acdp_trial`), with ages drawn over each trial's range.
- **Shiny app rewritten**: sources the model file, 8 tabs, depends only on shiny/mrgsolve/dplyr/ggplot2/tidyr; the trial-validation tab runs a virtual trial live.
- **Map**: white default fill; 9 edge semantics fixed (red tees for inhibition, corrected directions); PK/PD labels updated; new nodes for released CNP-38 and IGF-1; new cluster ⑯ mapping each ODE state to biology; legend. 16 clusters, 169 nodes (+6 legend nodes). SVG and 150 dpi PNG re-rendered.
- **References**: 12 calibration/PK/regulatory sources added (§9), giving 62/62 verified, each note saying which parameter or target the paper supports.

## 3. Verification results (`Rscript acdp_mrgsolve_model.R`)

**Steady state.** Untreated, all PD states (PERK, DPROL, DHYP, IGF1, UCGMP, MAP, PHOS) show zero drift over 2 years.

**Natural history** (sex-averaged): 65.2 cm at 1 y, 90.1 cm at 5 y, 105.4 cm at 8.7 y, adult 127.5 cm (references: males ~131 cm, females ~124 cm). AGV is 4.41 cm/y at 5 y and 3.92 cm/y at 8.7 y.

**Vosoritide PK** (15 µg/kg): Cmax 4.72 ng/mL at 15 min, AUC 4.60 ng·h/mL (observed 4.75–5.8 ng/mL, 15 min, 4.6 ng·h/mL).

**Dose response at 8.7 y.** The 2.5/7.5/15/30 µg/kg doses give ΔAGV +0.60/+1.34/+1.57/+1.65 cm/y. Relative to 15 µg/kg this is 0.38/0.85/1/1.05, against 0.36/0.80/1/1.13 from Chan's phase 2 E-R model, with the plateau above 15 µg/kg reproduced. Infigratinib 0.016–0.064 mg/kg gives +0.04 to +0.73 (observed combined cohorts 1–3: +0.22). 0.128 mg/kg gives +1.36 (observed +1.52 from baseline), and 0.25 mg/kg gives +1.62.

**Virtual-trial replays (n = 60 per arm).**

| Trial | Observed | Model | |
|---|---|---|---|
| Vosoritide phase 3, ΔAGV / Δz | +1.57 [1.22–1.93] / +0.28 | +1.63 / +0.27 | ✓ |
| Vosoritide infants, ΔAGV / Δz | +0.92 [0.24–1.59] / +0.25–0.30 | +0.92 / +0.23 | ✓ (age-gain fitted to it) |
| Navepegritide ApproaCH, ΔAGV | +1.49 [1.05–1.93] | +1.49 | ✓ (release fraction fitted) |
| Infigratinib PROPEL 3, ΔAHV / Δz / ΔU/L | +1.74 [1.31–2.17] / +0.32 / −0.02 | +1.61 / +0.28 / −0.02 | ✓ (low end) |
| Vosoritide extra height over 3 y | +5.75 cm (Med 2025) | +4.86 cm (from age 5) | ~ 15 % low |
| Vosoritide durability | sustained up to 6 y | sustained, rises slightly with age | ✓ |
| Somatropin, height SDS gain over 2 y | ≈ +1.0 (Miccoli) | +0.78 | ~ low |
| Somatropin ΔAGV by year | large in year 1, waning | +3.0 / +1.1 / +0.5 / +0.3 | ✓ shape |
| Stopping vosoritide after 1 y | — | ΔAGV +1.56 → +0.15 → 0 | (prediction) |

**Shiny.** 13 outputs evaluated without error in `shiny::testServer` with five input sets (all four drugs plus untreated; ages 1–8; adherence 0.8; treatment stop at 1 y). The app was launched with `runApp`, and all 8 tabs, including a live virtual trial, rendered in headless Chromium with no Shiny or page errors.

## 4. Known limitations (stated, not hidden)

- **Untreated height z** at 8 y is −4.4 on the built-in, sex-averaged CDC approximation, against about −5 reported at trial baseline. Δz values agree because they depend on the reference SD, not the median.
- **The age dependence of GAIN** is empirical: three trials fix it, with no mechanism (e.g. growth-plate FGFR3 expression or zone kinetics by age) behind it.
- **Adult height is an extrapolation.** Lifelong vosoritide from age 3 gives adult height 147.7 vs 127.5 cm untreated (+20 cm). No final-height data exist for CNP analogues or infigratinib. The model holds the rescue gain through puberty and does not include earlier closure, so this figure is probably optimistic.
- **Somatropin long term**: started at age 4, the model gives +6.5 cm adult height, against +2.8 to +3.5 cm observed (Harada 2017). The model does not include GH-induced bone-age advance.
- **Infigratinib PK in children** has not been published. Adult label PK scaled by weight was used, and IC50 was chosen to match the PROPEL 2 cohort pattern. The PROPEL 3 effect sits at the lower end of its CI.
- **Navepegritide release kinetics** (absorption t½ 24 h, release t½ 100 h, released fraction 0.35) are assumptions constrained only by "continuous exposure ≥ 7 days" and the ApproaCH effect size.
- **Urinary cGMP peak** at 15 µg/kg is ~6,750 pmol/mg, below the ~9,800 that Chan's E-R model gives at an observed Cmax of 5.8 ng/mL, because the simulated Cmax is 4.7 ng/mL and urinary appearance is lagged.
- **Illustrative, not calibrated**: the foramen magnum diameter, the U/L split of rescued growth (leg share 0.55), the blood-pressure fall, and the size of the phosphate rise. OSA, otitis, BMI and spinal-canal states from v1 were removed: no treatment data exist to calibrate them, and v1 had them equilibrating within days.
