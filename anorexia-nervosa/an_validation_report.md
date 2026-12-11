# Anorexia Nervosa (AN) QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.42, PubMed E-utilities |
| Model version | v1 (31 compartments, "au" drug exposures) → **v2** (32 ODE compartments, days, real PK units, rebuilt) |
| Verdict | **FAIL → PASS (v2).** v1 compiled and ran, but its presenting patient had no steady state, so untreated BMI fell from 14 to 11.3 and the BMD Z-score fell from −1.6 to −12.6 over 10 years. Every outpatient arm, adult CBT-E included, reached full weight restoration within a year. Olanzapine overshot to BMI 23.9, and the fluoxetine "nutritional gate" predicted a relapse-prevention benefit that Walsh 2006 refutes. v2 passes **51/51** checks: 3 structural, 23 fitted, 25 held out. The Shiny app renders **62/62** outputs in `testServer`, and all 10 tabs open in Chromium with no output errors. |

## 1. What was checked in v1

| Area | Finding |
|------|---------|
| Code | Compiled (`mread`) and ran. The file was a raw mrgsolve spec saved as `.R`, and its 10 scenarios existed only as R comments. The Shiny app needed `shinydashboard` and `DT`. |
| Steady state | None. The untreated patient ate a fixed fraction below requirement until a "restriction capacity" floor at 55 %mBMI stopped weight loss, so BMI drifted from 14.0 to 11.3. Phosphate, thiamine and the phosphate-depletion index drifted from their initial values. The BMD equation had no bound: −1.07 Z per year, reaching −12.6 at 10 years. |
| Outcomes | All outpatient arms (adolescent FBT, adult CBT-E, olanzapine, fluoxetine) reached BMI 21.3 within a year, against observed remission of 23-49 % (Lock 2010) and +2.8 BMI over 40 weeks in CBT-E completers (Fairburn 2013). Olanzapine multiplied intake after the plan had tapered, so BMI overshot to 23.9. |
| Drugs | All drug compartments were unitless "exposure" amounts, so no PK could be checked. Fluoxetine was given a 30 % drive reduction once the nutritional gate opened, but Walsh 2006 (26.5 vs 31.5 % maintained, HR 1.12) and Attia 1998 found no benefit. |
| Bone | CTX was set to double in every patient. Misra 2011 shows adolescents with AN have low turnover (CTX 0.77 × controls). No drug arm was calibrated to its trial. |
| Map | 200 nodes, 21 clusters, mostly correct semantics (72 tee edges). 3 decreasing relationships were drawn as plain arrows, the fluoxetine and olanzapine nodes claimed benefits the trials do not show, and the PK label for olanzapine was generic. |
| References | 69/71 PMIDs matched their titles; the other 2 are a book and the mrgsolve software. Two annotations were wrong: the 1.85 ng/mL leptin threshold was credited to Audi 1998 (it is Kopp 1997), and ref 66 is a bulimia-nervosa trial. |

## 2. What v2 changed

| Item | v2 |
|---|---|
| Steady state | The presenting BMI is the weight the patient defends at the untreated drive, and every initial value is closed-form: 10-year relative drift ≤ 1.1e-7 for 5 patient types, including purging and BMI 11.5. BMD is the only cumulative state. |
| Intake | Self-chosen intake corrects toward a defended %mBMI that rises as drive falls. A meal plan acts through the share of its excess that is eaten: inpatient 0.95, FBT 0.35, individual 0.30 × (1 − drive). Inpatients eat the plan, also when it is below their usual intake, and bed rest lowers activity. |
| Cognition | Drive = severity × (1 + starvation gain) × direct therapy effect × consolidated change (`COG`, new compartment) × drug terms. Consolidated change persists after therapy ends. |
| Energy | Cunningham REE (500 + 22 × FFM), adaptive thermogenesis, saturating refeeding hypermetabolism, Forbes partition. The energy balance closes to 0.03 % (check S3). |
| PK | Olanzapine (CL/F 16 L/h, V 1000 L, smokers × 1.5), fluoxetine + norfluoxetine (t½ 2.6 and 9 d) with SERT occupancy, zero-order transdermal estradiol (0.1 mg/day → +77 pg/mL), teriparatide effect compartment, and risedronate dose to bone (F 0.63 %, 50 % to bone). |
| Bone | Formation: IGF-1, cortisol, marrow fat. Resorption: growth turnover (adolescent exponent 1.2, adult 0.8), oestrogen deficit, cortisol. Adolescents keep up with peer accrual (3 %/y × oestrogen adequacy). Z-score is computed against accruing peers. |
| Refeeding | Shift = saturating insulin surge × deficit², offset 60 % by prophylaxis. The occult deficit tracks %mBMI and illness duration at a steady state. |
| Code layout | Pure mrgsolve spec, plus `an_sim.R` (16 scenarios, regimens, 3 virtual populations) and `an_validation.R` (51 checks → `an_calibration.csv`). The Shiny app sources the same files. |
| Shiny | Rewritten, 10 tabs, plain `shiny` + `ggplot2`. |
| Map | Tee arrowheads on the 3 missing inhibitory edges. Fluoxetine and olanzapine nodes now state the null trial results. P1NP/CTX labels carry Misra 2011 values. New cluster 22 "v2 ODE model core". Re-rendered: 206 nodes, 295 edges, 22 clusters, 81 tee edges. |
| References | 71 → 80; 9 calibration sources added (PK, BMR, Golden 1997, Ornstein 2003, EDE-Q norms); annotations rewritten to name the checks each source feeds. |

## 3. Key v2 results (full table in `an_calibration.csv`)

| Check | Target | v2 | Role |
|---|---|---|---|
| untreated 10-y drift (5 patients) | < 1e-6 | 1.1e-7 | structure |
| energy conservation (inpatient, 120 d) | 1 | 1.000 | structure |
| olanzapine 10 mg Css / t½ | ~26 ng/mL / 21-54 h | 26.3 / 43.8 h | fitted |
| fluoxetine / norfluoxetine 20 mg, SERT occupancy | 50-250 / 70-260 ng/mL, ~80 % | 98 / 219, 79.9 % | fitted |
| Misra 2011 baseline leptin, E2, IGF-1, P1NP, CTX | 4.6, 39.6, 0.66, 0.55, 0.77 | 5.3, 47.9, 0.65, 0.56, 0.74 | 3 fitted, 2 held out |
| untreated severe adolescent BMD Z / year | −0.2 to −0.6 | −0.35 | held out |
| inpatient 2000 + 200 kcal: kg/week, weeks 1-4 | 1-2 | 1.51 | held out |
| StRONG: days earlier to medical stability | 4.0 (1.9-6.1) | 2.5 | held out |
| Whitelaw / Ornstein phosphate nadir at 73 % IBW | mild HP / mostly none | 3.24 / 3.24 mg/dL | 1 fitted, 1 held out |
| Ornstein at 62 % IBW | moderate HP | 2.63 mg/dL | held out |
| nadir depends more on %mBMI than calories | ratio > 1 | 13.0 | held out |
| steep escalation, no / with prophylaxis | > 30 % / < 20 % fall | 58 % / 9.7 % | held out |
| Krahn: fat share of regained weight, REE/kg rise | 0.48, 1.24 | 0.40, 1.14 | fitted |
| Lock FBT / AFT remission, end of treatment | 42 / 23 % | 52 / 30 % | fitted |
| Lock FBT / AFT remission, 12-month follow-up | 49 / 23 % | 56 / 28 % | held out |
| Attia placebo BMI slope; olanzapine − placebo | 0.095; 0.164 /month | 0.187; 0.158 | fitted |
| Attia olanzapine − placebo EDE-Q | no benefit | −0.08 | held out |
| Walsh placebo maintained; fluoxetine − placebo | 31.5 % (incl. dropouts); −5 | 55 %; +0.7 | 1 held out, 1 fitted |
| Fairburn CBT-E BMI gain 40 wk; follow-up change | +2.77; little loss | +2.40; −0.23 | 1 fitted, 1 held out |
| Misra E2 − placebo Z at 18 months | +0.21 | +0.11 | fitted |
| Fazeli teriparatide / placebo spine BMD 6 months | +6.0 / +0.2 % | +5.5 / −0.9 % | 1 fitted, 1 held out |
| Miller risedronate − placebo 12 months | +3 % | +2.9 % | fitted |
| Grinspoon OCP − none 9 months | +1.2 % n.s. | +0.6 % | held out |
| Golden 1997 months to menses; leptin at menses | 9.4 ± 8.2; > 1.85 | 5.9; 5.0 ng/mL | held out |

## 4. Known misses and limitations

1. **Attia 2019 placebo slope is twice the observed value** (0.19 vs 0.095 BMI/month; the band is 0-0.2). The supportive-care arm gains weight through the set point as soon as therapy lowers drive. The olanzapine − placebo difference is right.
2. **Weak passes at band edges:** Lock FBT remission 52 % (observed 42 %, band to 55 %); Misra E2 effect +0.11 Z (observed +0.21, band from 0.07); StRONG 2.5 days (observed 4.0, band 1.9-6.1); Krahn REE rise 1.14 (observed 1.24).
3. **Walsh 2006 maintenance cannot be compared directly.** The trial counted dropouts as failures (31.5 %); the model has no dropout, so its 55 % is checked against a wide 25-65 % band. The fitted quantity is the null fluoxetine effect.
4. The presenting patient is assumed weight-stable. At BMI 14 this needs ~2,000 kcal/day of intake to cover compulsive exercise, which is higher than many intake reports. Patients losing weight at admission are not represented.
5. Many endocrine and behavioural gains are fitted to group means (the 23 "fitted" checks). The virtual populations vary 4 factors only (severity, presenting %mBMI, therapy responsiveness, adherence).
6. Not modelled: dropout, mortality, length of stay as an outcome, separate obsessionality/anxiety, growth in height, male-specific physiology (testosterone appears in the map only), and rhIGF-1.

## 5. Reference status

`python3 scripts/validate_refs.py anorexia-nervosa/an_references.md` reports 78/78 PMIDs matching their cited titles, plus #16 (Keys 1950, a book) and #71 (mrgsolve, software), which have no PMID. v1's 69 linked PMIDs were all genuine. Corrections were to annotations: the leptin threshold now cites Kopp 1997 (#32), Audi 1998 (#33) is described as "necessary but not sufficient", and #66 is marked as a bulimia-nervosa trial not used for calibration. Nine sources were added (#72-80): Callaghan 1999, Bigos 2008, Altamura 1994, Meyer 2004, Powers 1985, Cunningham 1980, Golden 1997, Ornstein 2003, Mond 2006. Section 14 and the evidence table mark the ★ calibration sources and name the checks they feed.

## 6. Shiny and map checks

* `shiny::testServer`: 15 outputs × 3 input sets (including all add-on drugs, purging, adult, smoker), the main outputs for all 16 scenarios, and the virtual-trial button: **62/62** render.
* Headless Chromium (Playwright): all 10 tabs open; plots and tables are present, with 0 `.shiny-output-error` elements. The only console message is a 404 for the missing favicon.
* `dot -Tsvg` and `dot -Tpng -Gdpi=150` re-rendered without warnings.
