# Adenomyosis QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-10 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026, "23 ODE compartments", did not parse) → **v2.0** (this validation, 40 ODE states) |
| Verdict | **v1: fail.** It did not parse. Once patched it had no steady state: the untreated patient's JZ reached 949 mm and Hb fell to 6 g/dL in a year. Its scenarios were comments that could not run, and none of its 80 references carried a PubMed link. **v2 passes**: 70 of 75 targets fall within range (17 were used for calibration, 58 are predictions). §5 lists the 5 misses and the weak passes. |

## 1. What was checked

| Area | Method |
|------|--------|
| Code | v1 was parsed and compiled in mrgsolve, and its scenario block was read. v2 runs end to end with `Rscript adeno_mrgsolve_model.R` (~15 s). The run writes `adeno_calibration.csv` and prints a summary of the 20 scenarios. |
| ODEs | Time is in days; doses are in mg (LNG-IUS release in µg/day). Concentrations are mg/L, except E2 (pg/mL), volumes (mL), blood loss (mL), iron (mg), Hb (g/dL) and BMD (% change). The untreated presenting state was checked as a steady state: over 2 years the drift of E2, uterine volume, both pain scores, CA125, EHP-30 and BMD is 0.000 %. Hb oscillates by 0.25 g/dL with menses and has a cycle-mean drift of −0.007 g/dL. Iron and Hb satisfy a mass balance: absorption − basal loss − iron lost with menstrual Hb, with recycling of senescent red cells. Every parameter is tagged `[LIT]`, `[CAL]` or `[ASSUMED]`. |
| Calibration | 75 targets in these groups: structure; iron and Hb; PK; E2 suppression by 8 regimens; BMD for 8 regimens; uterine and adenomyotic volume for 13 regimens; bleeding; pain; natural menopause; two virtual trials (Che 2023 mifepristone vs placebo, and the LIBERTY adenomyosis subgroup), each with 150 virtual patients. |
| Shiny | All 18 per-run outputs were rendered in `shiny::testServer` under 5 input sets: (1) default dienogest; (2) 330-mL uterus on leuprolide + NETA 5 mg add-back + ibuprofen + iron for 52 wk; (3) untreated, then UAE at week 4; (4) relugolix-CT followed by hysterectomy at week 30; (5) LNG-IUS after HIFU over 2 years. The scenario comparison was also run with all 20 scenarios. Result: 0 errors. The app was then launched and all 8 tabs viewed in headless Chromium, with the comparison run: 0 `shiny-output-error`, 0 page errors. |
| Map | Checked for direction and inhibition semantics, and corrected (§2). A 17th cluster was added for the v2 ODE states. The map has 138 nodes and 175 edges; 35 inhibitory edges have tee heads. It was re-rendered to SVG and to PNG at 150 dpi. |
| References | `python3 scripts/validate_refs.py adenomyosis/adeno_references.md`: v1 0/80 linked (23 of the printed PMIDs matched their titles) → v2 **75/75**. |

## 2. Defects found in v1

### Code
1. **The model did not parse.**
   - 64 `$PARAM @annotated` lines had no description field (`F_ELA : 0.50`), which gives "improper annotation format".
   - The file mixed R comments and model blocks; the scenario functions were commented out.
2. **The scenarios could not run.**
   - `ADENO_simulate_scenarios()` existed only as `##` comments and needed `purrr`.
   - "Continuous COC" was a placeholder `ev(amt = 0)`.
   - `ev(...) %>% mutate(ADDBACK_ON = 1)` adds a data column to the event object, not a parameter, so add-back was never switched on.
3. **The Shiny app could not load the model.** It called `mread_cache("adeno", project = ".")`, but there is no `adeno.cpp` file. It also needed `shinydashboard`, `dplyr`, `tidyr` and `DT`, which are outside the repository stack.

### ODEs and units (after patching the annotations)
4. **The untreated patient had no steady state.** Over 365 days with no drug:

   | Output | Start | Day 365 |
   |---|---|---|
   | JZ thickness | 12 mm | 949 mm |
   | PBAC | 250 | 19,348 |
   | Intralesional E2 | 194 pg/mL | 4,490 pg/mL |
   | Fibrosis index | 0.6 | 114 |
   | Hb | 11.0 g/dL | 6.0 g/dL |
   | BMD | 1.050 | 0.954 g/cm² |
   | Dysmenorrhoea VAS | — | pinned at its cap of 10 |

   The causes:
   - The JZ equation's drive term (`LE2 − 80`) was never zero at baseline.
   - Intralesional E2 had an input of 0.05·(0.6·E2 + 112·AROM) against a loss of 0.05·LE2.
   - The BMD loss term was non-zero at normal E2.
5. **PK constants were inconsistent with their comments.**
   - The LNG-IUS release constant 2.8×10⁻⁵/day releases 1.5 µg/day from 52 mg, not the 20 µg/day stated.
   - Relugolix CL 226 L/day with V 3,700 L gives t½ 11 days; the label gives an effective t½ of about 25 h.
   - Elagolix gives t½ 10.5 h; Ng 2017 reports 4–6 h.
6. **Leuprolide desensitisation was timed from t = 0, not from the first dose.** It used `exp(−KDESENS·SOLVERTIME)`, so a depot started at week 12 would have had no flare and full desensitisation.
7. **Unit errors in progesterone.** Dienogest and LNG concentrations (mg/L) were added directly to progesterone in ng/mL (`+ 1.0*CDNG + 5.0*CLNG`).
8. **Drug effects switched on with any trace of drug.**
   - `if (CIBU > 0) VAS_TARGET *= 0.5` halved pain while any ibuprofen remained.
   - The LNG atrophy effect was a fixed −0.3 mm/day whenever plasma LNG was above zero.
   - Hysterectomy was coded as `dxdt_JZ = −2·JZ`.
9. **There were no menses.** Tranexamic acid and NSAIDs acted continuously on a "PBAC" state, so a 5-day-per-cycle regimen could not be represented, and Hb was not a mass balance.
10. **The calibration notes could not be traced.**
    - "KIM-ADENO" is not a trial name.
    - "Kim 2013 Reprod Sci" (letrozole in adenomyosis) could not be found; the letrozole RCT is Badawy 2012.
    - The numbers quoted ("VAS 6.5 → 1.6, JZ 11 → 8 mm", "PBAC 270 → 55") were not produced by any code.

### References
11. **None of the 80 references had a PubMed link.** Of the printed PMIDs, only 23 matched their titles.
    - Examples of wrong PMIDs: "Vannuccini 2017 Pathogenesis of adenomyosis" pointed to a butyrylcholinesterase paper, and "Practice report: management of uterine adenomyosis (2023)" pointed to a SARS-CoV-2 study.
    - Some entries could not be found in PubMed: Kunz 1996, "Pharmacokinetics and pharmacodynamics of dienogest", and "NICE HMB 2021".

    The file was rebuilt from 75 PubMed records, 23 of them calibration sources. Each entry now ends with a line saying how the model uses it.

### Map
12. **Six edges had the wrong sign or direction.**
    - `PA → Plasmin` was drawn as inhibition.
    - `NF-κB → PR-A` appeared both as repression and as activation.
    - Relugolix, elagolix and leuprolide were each drawn as *inhibiting* the hypoestrogenic state they cause.
    - 17β-HSD2 (which inactivates E2) was drawn as raising lesional E2.
    - Hysterectomy was drawn as *causing* uterine enlargement.
13. **Several node citations were wrong.** "Mifepristone 25–50 mg [Che 2020]" (the trial used 10 mg and was published in 2023), "Pierce 1999", "Kim 2013", "Bulun 1994" and "Khan 2015" were replaced with references in the file.

## 3. The v2 model (40 ODE states, days)

| Block | States | Key mechanism |
|-------|--------|---------------|
| A PK | 23 | One-compartment oral models with apparent CL/F and V/F. Leuprolide depot = burst (20 %, 1/24 day) + sustained release (0.045/day). LNG-IUS = a 52 mg reservoir releasing 0.0385 %/day (20 → 10 µg/day over 5 years) into the uterus and the plasma. Oral E2/EE and NETA-equivalent progestin pools carry add-back and COC. |
| B HPO | RGN, LH, FSH, E2, OVU | Antagonists: drive = RGN·(1 − Imax·Cʰ/(Cʰ + IC50ʰ)). Agonist: drive = RGN·(1 + 4·occ), with receptor availability lost at 1.5·occ per day (flare, then suppression). LH/FSH targets = drive × (E2B/E2)^0.45 ÷ (1 + 1.6·central progestin). E2 = 5 + 105·Hill(FSH; 1.0, 2) × (1 − ovarian aromatase inhibition). The ovulatory fraction falls with LH and with dienogest, NETA, systemic LNG and mifepristone. |
| C Uterus | ENDO, UTN, LES, HYP | The endometrium follows E2/(E2 + 45) and is suppressed by progestins (including local LNG) and mifepristone. The lesion grows logistically: dLES/dt = kd·LES·[κ/(κ−1)·P·(1 − LES/κLES0) − A]. Proliferation P = Hill(intralesional E2; 37 pg/mL, 5.9)/baseline × (1 − 0.67·PR signal × (1 − PRRES)). Apoptosis A = 1 + mifepristone + progestin terms. Hypertrophy follows the lesion and E2. UV = UTN + LES + HYP. |
| D Lesion biology | AROM, PG, NFD, CS | PGE2 induces aromatase; local aromatase adds 22 pg/mL-eq to serum E2 (letrozole blocks it); E2 and lesion size drive COX-2. Nerve fibre density follows PGE2 and E2 (τ 83 days). Central sensitisation follows nociceptive input (τ 167 days). Dysmenorrhoea = DYS0 × (eutopic shedding + lesional cyclic activity + progestin breakthrough bleeding) × PGE2^0.8 × NFD^0.5 × CS^0.5. |
| E Bleeding & iron | BLC, FE, HB | Blood loss occurs on cycle days 0–5 only. It scales with ENDO^1.6, ovulation, lesion size and PGE2, and is reduced by tranexamic acid and NSAIDs; progestins add low-volume breakthrough spotting. Iron absorption is regulated by stores (hepcidin-like). Erythropoiesis depends on iron stores and on EPO (Hb deficit). Iron and Hb are mass-balanced. |
| F Bone | BMD | dBMD/dt = −0.0201·(Ψ(E2) − Ψ(110)) − 0.0012·BMD, where Ψ = 1/(1 + (E2/34)^6.9). Add-back E2 and NETA (25 pg/mL-eq per mg/day) protect. |

Surgery is applied by stopping the run and changing the state:

- **Hysterectomy** sets uterine tissue to 0 and switches off bleeding and menstrual pain.
- **UAE** removes 55 % of the lesion and 25 % of the hypertrophy, with persistent devascularisation of 0.5.
- **HIFU** removes 55 % of the lesion and 10 % of the hypertrophy, with devascularisation of 0.3.

The virtual population varies uterine volume, MBL, pain, progesterone resistance, endometrial E2 sensitivity, lesion turnover, antagonist and mifepristone potency, add-back E2 exposure and iron absorption.

## 4. Calibration results (70 / 75 within range)

Full table with sources: [`adeno_calibration.csv`](adeno_calibration.csv). "cal" = used to set a parameter; all other rows are predictions.

| Group | Target | Model | Published (range) | Pass |
|-------|--------|-------|-------------------|------|
| Structure | 2-year drift; Hb swing; MBL reproduced | 0.000 %; 0.25 g/dL; 140 mL | ≤ 0.1 %; ≤ 0.5; 140 | yes ×4 |
| Iron | Healthy Hb (cal); stores; HMB Hb | 13.0; 267 mg; 10.3 g/dL | 13.3; 200–500; 9.5–12 | yes ×3 |
| PK | Elagolix tmax / t½ (cal); relugolix AUC; leuprolide Cmax (cal) / plateau; dienogest Cmax; LNG-IUS release 0 / 5 y (cal), plasma LNG | 1.5 h / 4.8 h; 200; 16.6 / 0.36 ng/mL; 40 ng/mL; 20 / 9.9 µg/d; 180 pg/mL | 1–1.5 / 4–6; ~200; ~20 / 0.4; 47; 20 / 10; 180 | yes ×9 |
| E2 | Relugolix (cal); relugolix-CT | 6.3; 27 pg/mL | 6.2; 31.5 (Lukes 2023) | yes ×2 |
| E2 | Elagolix 150 QD (cal) / 200 BID | 49 / 11 | 42 / 12 (label, Ng 2017) | yes ×2 |
| E2 | Linzagolix 200 (cal) / 100 | 18 / 38 | < 20 / < 60 (Donnez 2021) | yes ×2 |
| E2 | Leuprolide flare; days 21–28 (cal); wk 12 | 1.45×; 30; 19 | > 1.3×; < 40; < 25 | yes ×3 |
| E2 | Dienogest E2 (cal) / ovulation; LNG-IUS ovulation; mifepristone ovulation / E2; letrozole FSH | 56 / 8 %; 74 %; 4 % / 110; 1.7× | follicular / < 10 %; > 60 %; < 15 % / follicular; raised | yes ×6 |
| BMD | Leuprolide 52 wk (cal); + NETA 5 mg | −5.8; −0.04 % | −6.3; preserved (Hornstein 1998) | yes ×2 |
| BMD | Relugolix-CT 24 wk; delayed CT (cal) | −1.08; −2.01 % | −0.74; −1.95 (Giudice 2022) | yes ×2 |
| BMD | Elagolix 150 / 200 BID 6 mo | −0.29 / −3.27 % | −0.32 / −2.49 (Taylor 2017) | yes ×2 |
| BMD | Linzagolix 200→100; 100 | −1.96; −0.99 % | −2.4 (Donnez 2021); −1.3 (Pohl 2022) | yes ×2 |
| Volume | Linzagolix wk 12 (cal) / wk 24; regrowth after stop | −41 / −29 %; 97 % | −55 / −32 %; regrows | yes ×3 (wk 12 weak) |
| Volume | GnRH agonist wk 4 / 8 / 12 (cal); letrozole wk 12 | −14 / −30 / −43 %; −42 % | −6 / −35 / −49; −41 (Badawy 2012) | yes ×4 |
| Volume | LNG-IUS 6 mo (cal) / 12 mo | −14 / −18 % | −17 / −23 (Sheng 2009) | yes ×2 |
| Volume | **LNG-IUS 36 mo vs 12-mo nadir** | **−2 mL** | rose slightly (Sheng 2009) | **no** |
| Volume | Relugolix-CT wk 24; mifepristone wk 12; UAE 6 mo | −29 %; −30 mL; −32 % | −22 (Catherino 2025); −29 (Che 2023); −18 (Refaat 2026) | yes ×3 |
| Volume | **Dienogest 6 mo** | **−20.5 %** | −7.3 (−20 to −3), Refaat 2026 | **no** |
| Bleeding | TXA (cal); NSAID; LNG-IUS MBL | −41 %; −19 %; 10 mL | −40.4 (Lukes 2010); −15 to −40; 71–96 % reduction | yes ×3 |
| Hb | LNG-IUS / hysterectomy Hb gain; hysterectomy 12 mo | 0.90; 12.5 g/dL | comparable (Ozdegirmenci 2011); 12.3–13.8 | yes ×2 |
| Hb | **Mifepristone, anaemic** | **+0.86 g/dL** | +2.13 (Che 2023) | **no** |
| Pain | LNG-IUS 36 mo (cal); 6 mo; COC 6 mo | −84 %; 2.0; 3.0 | −85 (Sheng); 1.68 / 3.90 (Shaaban 2015) | yes ×3 |
| Pain | UAE 6 mo; dienogest 6 mo; dienogest − LNG 3 mo; hysterectomy | 1.1; 1.0; −1.8; 0 | 1.27 / 2.10 (Refaat 2026); −3.05 (Etrusco 2025); 0 | yes ×4 (dienogest weak) |
| Natural history | Menopause uterine volume 12 mo | −65 % | regression | yes |
| VP Che 2023 | Mifepristone VAS change (cal); placebo; remission mif / placebo | −6.60; −0.72; 89 / 0 % | −6.63; −0.95; 88.5 / 6.2 % | yes ×4 |
| VP LIBERTY | Relugolix-CT amenorrhoea; uterine volume | 63 %; −29 % | 64.9 %; −22.2 % | yes ×2 |
| VP LIBERTY | **Relugolix-CT responders; placebo responders** | **100 %; 0 %** | 83.8 %; 27.6 % | **no ×2** |

## 5. Misses, weak passes and limitations

1. **LNG-IUS volume after 12 months (miss).** Sheng 2009 saw the uterus regrow slightly between 12 and 36 months. The model's local LNG effect is near saturation (EC50 2.6 µg/day against a release that falls from 20 to 13 µg/day), so the lesion keeps shrinking slowly. A less saturated local effect would weaken the 6- and 12-month reductions.
2. **Dienogest uterine volume (near miss).** The model gives −20.5 % at 6 months; Refaat 2026 found −7.3 %. The Akhigbe 2024 meta-analysis found dienogest shrank the uterus more than the LNG-IUS, so the true value is uncertain. The dienogest pain prediction (1.0 vs 2.1 VAS) is also on the optimistic side.
3. **Hb recovery in anaemic women (miss).** Che 2023 reported +2.13 g/dL in 12 weeks; the model gives +0.86. Achieving +2.1 g/dL requires about 4 mg/day of net iron absorption, above the dietary ceiling in the model, and the abstract does not say whether iron was prescribed. With 7 mg/day of absorbed supplemental iron (the app's "oral iron supplement" input), the model gives +3.0 g/dL instead.
4. **Relugolix-CT responder rate and placebo response (2 misses).**
   - The LIBERTY adenomyosis subgroup had 16 % non-responders on active drug and 27.6 % responders on placebo.
   - The deterministic bleeding model has no non-adherence, no regression to the mean and no measurement error in alkaline-haematin MBL. So active treatment always halves MBL, and placebo never does.
   - The amenorrhoea rate (63 vs 64.9 %) is reproduced through inter-individual variability in E2 exposure and endometrial progestin response.
5. **Weak passes.**
   - Linzagolix week-12 volume (−41 %, range ends at −40 %) is below the −55 % reported in an 8-patient pilot.
   - Relugolix-CT BMD (−1.08 %) and uterine volume (−29 %) are at the strong end of their ranges.
   - Hysterectomy Hb at 12 months (12.5 g/dL) is at the low end.
6. **Assumptions.**
   - The split of the excess uterine volume into lesion (40 %) and hypertrophy (60 %) is calibrated, not measured.
   - The local aromatase contribution (22 pg/mL-eq) is calibrated.
   - Ovarian letrozole inhibition (Imax 0.86, because FSH-driven follicle recruitment compensates) was set to the Badawy volume result.
   - The UAE/HIFU devascularisation factors are assumptions.
   - COC EE is represented as an E2-equivalent dose.
   - Several PK parameters (relugolix, elagolix V/F, linzagolix V/F, mifepristone) are approximations from labels and are tagged `[ASSUMED]`.
   - Elagolix Cmax is under-predicted because the model has one compartment.
7. **Daily-mean hormones.** E2 and LH are cycle means; there is no explicit follicular/luteal phase, LH surge or progesterone peak. Menses are a fixed 5-day window every 28 days.
8. **Not modelled.** Fertility and obstetric outcomes, ulipristal, dyspareunia, hot flushes and lipids are on the map but not in the ODEs. There is no mortality and no surgical complications.

## 6. Files changed

- `adeno_mrgsolve_model.R`: rewritten (v2). Contains the model, dosing helpers, 20 scenarios, the virtual population, and the `adeno_validate()` and `adeno_scenario_summary()` functions.
- `adeno_calibration.csv`: new; 75 targets.
- `adeno_shiny_app.R`: rewritten with 8 tabs. It sources the model file.
- `adeno_qsp_model.dot/.svg/.png`: 6 edges corrected, node citations fixed, ODE-state cluster added, re-rendered.
- `adeno_references.md`: rebuilt; 75/75 verified.
- `README.md`: rewritten.
- `adeno_validation_report.md`: this file.
