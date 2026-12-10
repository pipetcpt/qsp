# Age-related macular degeneration (AMD) QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-10 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026, "20 ODE compartments, 6 scenarios") → **v2.0** (this validation, 19 ODE states, days) |
| Verdict | **v1: fail.** It did not compile, and its Shiny app crashed on start-up. Patched to run, the untreated eye gained 18 letters, all four anti-VEGF drugs gave an identical +28 letters, and photoreceptor fraction went negative. 30 of 55 PMIDs were wrong. **v2 passes with recorded misses:** 61 of 67 calibration targets fall within range; §5 lists the 6 misses. |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | v1 compiled as shipped, then patched step by step to run. v2 runs with `Rscript amd_mrgsolve_model.R` (~10 s): typical-patient scenario table, 67-target calibration, `amd_calibration.csv`. | v1: build failure. v2: runs end to end. |
| ODEs | Units checked (days; nmol; um; letters). Healthy eye (DRV = 0, FMAX = 0) and untreated nAMD (lesion growth off) simulated for 26 weeks to test the fixed points. | Drift 0 in both. |
| Calibration | 67 targets: structural (2), ocular/systemic PK-PD (17), nAMD virtual trials (39; 300 patients per arm), GA (7), AREDS (2). Trials are run with their own dosing and disease-activity rules on noisy simulated OCT/BCVA. | 61/67 within range |
| Shiny | 20 outputs forced in `shiny::testServer` under 7 input sets (140 renders), plus all 6 virtual-trial presets. Then the app was launched and all 9 tabs opened in headless Chromium, and the virtual-trial button clicked. | 0 errors (2 intended `validate()` messages when no drug is given); 0 visible `shiny-output-error`; 0 page errors |
| Map | Checked for direction, inhibition semantics, drug identity, numeric labels and consistency with the ODEs; corrected, extended and re-rendered (SVG + 150 dpi PNG). | §2, §6 |
| References | `python3 scripts/validate_refs.py age-related-macular-degeneration/amd_references.md` | v1 25/55 correct → v2 **66/66** |

## 2. Defects found in v1

### Code
1. **It did not compile.** All 20 compartments were declared in both `$CMT` and `$INIT` ("Duplicated model names"). After removing `$CMT`, `$ODE` assigned to the read-only states `FLUID_EX` and `PR_FRAC` (`if(FLUID_EX < 0) FLUID_EX = 0;`).
2. **The dry-AMD scenario could not run.** Initial values (`CNV_AREA`, `FLUID_EX`, `GA_AREA`) were passed through `param()` ("not a model parameter").
3. **The Shiny app was a separate, broken model.** It embedded an "abbreviated" copy of the ODEs whose `$PARAM` block was written without commas, so `mcode()` failed to parse it and no output could render. It also depended on `shinydashboard`.
4. **Unused or inconsistent parameters.** `BCVA0` was never used (BCVA always started at 55 and `BCVA_change` subtracted a hard-coded 55, so the dry-AMD "BCVA0 = 70" scenario started at 55). `Dose_vit`, `Fabs_ret`, `kon_VEGF`, `koff_VEGF` and `kon_eff` were never used; per-drug koff values were hard-coded in `$ODE`.

### ODEs and units (v1 patched to compile)
5. **No steady state; the untreated eye improved.** Within 4 weeks free VEGF rose 2.5 → 3.6 nM, VEGFR2 activity 0.30 → 0.92 and CST fell 400 → 361 um, and untreated BCVA rose from 55 to 79.5 letters at week 13 and 72.8 at 1 year. MARINA sham lost 10.4 letters.
6. **All drugs were identical.** Ranibizumab, aflibercept, faricimab and brolucizumab all gave +28.1 letters at 1 year (trials: +6 to +9). A 1000-fold change in ranibizumab KD (0.001–1 nM) changed 1-year BCVA by 0.3 letters, so drug potency had no effect.
7. **Treatment did not affect atrophy.** RPE fell to 0.60 at 1 year and GA reached 0.45 mm² in every wet-AMD arm, treated or not.
8. **Photoreceptor fraction went negative** (−0.22 at 2 years untreated).
9. **Mass balance broken in systemic PK.** `DRUG_SYS` received `ktr_vit2sys*DRUG_VIT*V_vit` (nmol) plus `ktr_ret2sys*DRUG_RET` (nM).
10. **Calibration claims were not outputs.** The header listed VIEW, HARBOR, HAWK and TENAYA as calibration sources, but the script contained no comparison with any trial result.

### References (v1: 55 entries)
11. **25 were correct; 30 PMIDs pointed to unrelated papers.** Examples: "Anti-VEGF agents in the eye: a clinical-pharmacological overview" → an ADHD drug-register paper; bevacizumab intraocular PK → a pancreatic-cancer platelet-lymphocyte ratio paper; HAWK/HARRIER → a hip-arthroplasty approach; TENAYA/LUCERNE → a mitochondrial PGAM5 paper; PULSAR → a Lancet Infect Dis correction notice. Three cited titles (e.g. De & Sakmar 2002 "Interaction of A2E with model membranes") have no matching PubMed record.

### Map
12. **Wrong drug.** "Avacopan (C5aR1 inhibitor)" was drawn as the GA complement drug; avacopan is an oral C5aR1 antagonist for ANCA vasculitis. The approved GA drug is avacincaptad pegol, an intravitreal C5 inhibitor.
13. **Inhibitions drawn as activation.** CFH → C3b and CFI → C3b (green arrows), Ang-2 → Tie2 ("competitive inhibition", normal arrowhead).
14. **Wrong numeric labels.** Vitreous half-lives "ranibizumab ~3 d, aflibercept ~7 d, brolucizumab ~4 d" (measured 7.19 d, 11 d); faricimab VEGF "Kd ~0.3 pM" and Ang-2 "~0.9 pM"; AMD progression "~12 %/yr" and "~18 %/yr" and CNV → BCVA "R² ~0.6", none sourced.
15. **Non-causal or wrong edges.** VEGF → HIF-1α "autocrine loop"; drug–VEGF complexes "block VEGFR2" instead of sequestering VEGF.
16. **Rendering.** `splines=ortho` drops edge labels; 10 `lhead` attributes pointed at the wrong cluster (15 Graphviz warnings). Faricimab and brolucizumab had no systemic route. No link to the ODE model.

## 3. The v2 model (19 ODE states, days)

- **Ocular PK.** One vitreous compartment per injection, first-order elimination to plasma.
  - Vitreous t½: ranibizumab 7.19 d (Krohne 2012), bevacizumab 9.82 d (Krohne 2008), aflibercept 11 d (Do 2020), faricimab 7.5 d (label; Diack 2024), brolucizumab 5.0 d (assumption, hydrodynamic-radius rule of Caruso 2020).
  - Doses in nmol (mg / kDa); aflibercept 8 mg = 4× the molar dose of 2 mg.
  - Plasma: apparent 1-compartment free drug; CL fitted to label Cmax and the Avery 2014 AUC ratios. Plasma free VEGF from the in vitro KD (Papadopoulos 2012).
- **VEGF binding.** Drug is in vast molar excess, so free VEGF = total VEGF × KD/(KD + C). The complex leaves with the drug (kv), free VEGF turns over fast (2/d), so total VEGF accumulates on treatment (Hutton-Smith 2016).
  - KD is fitted to the aqueous VEGF suppression time (free VEGF < 4/90 of baseline): ranibizumab 0.135 nM → 38 d (37.8 ± 4.8, Muether 2012); aflibercept 0.064 nM → 71 d (Fauser 2014). Because total VEGF accumulates, the fitted ranibizumab KD is near the Biacore value (46 pM).
  - Faricimab: VEGF KD fitted to 9.5 wk of >50 % VEGF suppression and Ang-2 KD to ~80–95 % Ang-2 suppression at 8 wk (Diack 2024). Bevacizumab = ranibizumab × 58/46.
- **Lesion activity (ACT).** Driven by a Hill function of free VEGF (S50 = 0.25 of the untreated level) weighted by free Ang-2 (0.35). Activity shuts down fast (0.30/d) and re-activates slowly (0.03/d), which reproduces dry periods well beyond the suppression time.
- **Fluid.** Excess CST = FMAX × [(1 − FR) × ACT + FR × Ang-2 term]. FR is a per-patient VEGF-refractory share (Beta(0.7, 3), mean 0.19); faricimab lowers it through Ang-2.
- **Damage and vision.**
  - Active exudation damages the outer retina (irreversible, AD 17 letters).
  - Fibrosis has a VEGF-independent share (45 %), so scar rates do not depend on drug or regimen (Daniel 2014).
  - Macular atrophy grows faster under deep VEGF suppression (the hypothesis behind the CATT monthly-dosing association).
  - BCVA = potential − reversible fluid term − damage − scar − atrophy, with slow recovery (0.025/d) and fast decline (0.10/d).
- **Regimen engine inside the model.** At 4-weekly visits `$TABLE` draws noisy CST (SD 12 um), fluid detection (SD 10 um) and BCVA (SD 4.5 letters) and applies the trial's rule. Rules: fixed, CATT PRN, HAWK (DAA at weeks 16, 20 and q12 dosing visits), TENAYA (week-20/24 assignment), PULSAR (DRM at weeks 16, 20, 24 and dosing visits), and generic treat-and-extend. Doses are pushed with `evt::bolus`.
- **Virtual population.** Per-patient VEGF drive (CV 80 %), vitreous clearance (CV 20 %), baseline fluid (CV 45 %), refractory fluid share, damage, fibrosis and atrophy rates, reversible fluid–VA slope (CV 80 %), and an unexplained BCVA drift (SD 8 letters/yr). Baseline BCVA comes from each trial's mean and inclusion range.
- **GA.** C3 and C5 activation (relative) feed a slow RPE-border stress (t ≈ 170 d) that sets 30 % of square-root GA growth. Pegcetacoplan inhibits C3 (and everything downstream); avacincaptad pegol inhibits C5 only. Complement-inhibitor vitreous t½ 10 d and the IC50s are assumptions fitted to OAKS/DERBY and GATHER.
- **Intermediate AMD.** Drusen load grows with oxidative × complement drive; late-AMD hazard ∝ load²; AREDS halves the oxidative drive.

## 4. Calibration results (61 / 67 within range)

Use: `cal` = used to fit a parameter, `pred` = not fitted, `lit` = literature input reproduced, `structural` = design check. Full table: [amd_calibration.csv](amd_calibration.csv).

| Group | Target | Model | Observed | Range | Within | Use |
|-------|--------|-------|----------|-------|--------|-----|
| structural | Healthy eye (DRV = 0, FMAX = 0): max drift of nAMD states over 26 wk | 0 | 0 (fixed point) | 0–1e-08 | yes | structural |
| structural | Untreated nAMD: relative drift of VEGF, Ang-2, activity, fluid (26 wk) | 0 | 0 (steady state) | 0–1e-06 | yes | structural |
| PK | Ranibizumab vitreous t1/2 (d) | 7.19 | 7.19 (aqueous) | 6.5–8 | yes | lit |
| PK | Aflibercept 2 mg vitreous t1/2 (d) | 11 | 11 (aqueous, median) | 9–13 | yes | lit |
| PK | Bevacizumab vitreous t1/2 (d) | 9.82 | 9.82 (aqueous) | 8.5–11 | yes | lit |
| PD | Ranibizumab: aqueous VEGF suppression time (d) | 38 | 37.8 +/- 4.8 (26-49) | 33–43 | yes | cal |
| PD | Aflibercept 2 mg: aqueous VEGF suppression time (d) | 71 | 71 +/- 18 (>55) | 60–85 | yes | cal |
| PD | Aflibercept/ranibizumab suppression-time ratio | 1.87 | ~2 | 1.6–2.4 | yes | pred |
| PD | Brolucizumab/aflibercept suppression-time ratio | 1.11 | 0.72 (macaque, 4.9 vs 6.8 wk) | 0.5–0.95 | **no** | pred |
| PD | Faricimab: duration of >50 % VEGF suppression (wk) | 9.5 | 9-10 | 8.5–10.5 | yes | cal |
| PD | Faricimab: Ang-2 suppression at 8 wk (%) | 94.5 | ~80 | 65–95 | yes | cal |
| PD | Faricimab: Ang-2 still >50 % suppressed at 12 wk | 54.6 | >50 | 50–100 | yes | pred |
| PD | Ranibizumab: OCT recurrence after a single injection (d) | 66.5 | 93.7 +/- 69.9 (57-368) | 57–160 | yes | pred |
| PK | Ranibizumab plasma Cmax (ng/mL) | 2.06 | 1.5 (0.79-2.90) | 0.79–2.9 | yes | cal |
| PK | Aflibercept free plasma Cmax (ng/mL) | 11.9 | 20 (0-54) | 10–54 | yes | cal |
| PK | Plasma AUC ratio aflibercept / ranibizumab | 9.2 | 9 | 5–14 | yes | cal |
| PK | Plasma AUC ratio bevacizumab / ranibizumab | 38.2 | 35 | 20–50 | yes | cal |
| PD | Plasma free VEGF, aflibercept, day 7 (fraction of baseline) | 0.00664 | <LLOQ (<0.59) | 0–0.59 | yes | pred |
| PD | Plasma free VEGF, ranibizumab, day 28 (fraction of baseline) | 0.937 | 0.85 (14.4/17 pg/mL) | 0.7–1 | yes | pred |
| MARINA | Sham: dBCVA month 12 | -10.3 | -10.4 | -12.9–-7.9 | yes | cal |
| MARINA | Sham: dBCVA month 24 | -16.5 | -14.9 | -17.4–-12.4 | yes | cal |
| MARINA | Sham: lost <15 letters month 12 (%) | 69 | 62.2 | 52–72 | yes | pred |
| MARINA | Ranibizumab q4w: dBCVA month 12 | 7.54 | +7.2 | 4.7–9.7 | yes | cal |
| MARINA | Ranibizumab q4w: dBCVA month 24 | 6.28 | +6.6 | 4.1–9.1 | yes | pred |
| MARINA | Ranibizumab q4w: gained >=15 letters month 12 (%) | 23.3 | 33.8 | 24–44 | **no** | pred |
| MARINA | Ranibizumab q4w: lost <15 letters month 12 (%) | 97 | 94.6 | 90–100 | yes | pred |
| PIER | Ranibizumab 3 x q4w then q12w: dBCVA month 3 | 7.6 | +4.3 | 1.8–6.8 | **no** | pred |
| PIER | Ranibizumab 3 x q4w then q12w: dBCVA month 12 | 5.83 | -0.2 | -2.7–2.3 | **no** | pred |
| VIEW 1/2 | Ranibizumab q4w: dBCVA week 52 | 7.11 | +8.7 (8.1 / 9.4) | 6.2–11.2 | yes | pred |
| VIEW 1/2 | Aflibercept 2 mg q4w: dBCVA week 52 | 7.12 | +9.3 (10.9 / 7.6) | 6.8–11.8 | yes | pred |
| VIEW 1/2 | Aflibercept 2 mg q8w: dBCVA week 52 | 7.11 | +8.4 (7.9 / 8.9) | 5.9–10.9 | yes | pred |
| CATT | Ranibizumab monthly: dBCVA year 1 | 7.84 | +8.5 | 6–11 | yes | pred |
| CATT | Bevacizumab monthly: dBCVA year 1 | 7.84 | +8.0 | 5.5–10.5 | yes | pred |
| CATT | Ranibizumab PRN: dBCVA year 1 | 6.12 | +6.8 | 4.3–9.3 | yes | pred |
| CATT | Bevacizumab PRN: dBCVA year 1 | 6.31 | +5.9 | 3.4–8.4 | yes | pred |
| CATT | Ranibizumab PRN: injections in year 1 | 7.32 | 6.9 | 5.9–7.9 | yes | cal |
| CATT | Bevacizumab PRN: injections in year 1 | 7.05 | 7.7 | 6.7–8.7 | yes | pred |
| CATT | Ranibizumab monthly: CST change year 1 (um) | -124 | -196 (CRT, time-domain OCT) | -220–-120 | yes | pred |
| CATT | Scar by year 2, all arms (%) | 43.2 | 45.3 | 35–55 | yes | cal |
| CATT | Geographic atrophy by year 2, all arms (%) | 19.2 | 18.3 | 13–24 | yes | cal |
| CATT | Geographic atrophy, monthly vs PRN (risk ratio) | 1.25 | aHR 1.59 (1.17-2.16) | 1.17–2.16 | yes | pred |
| HAWK | Brolucizumab 6 mg: dBCVA week 48 | 7.87 | +6.6 | 4.1–9.1 | yes | pred |
| HAWK | Aflibercept 2 mg q8w: dBCVA week 48 | 7.9 | +6.8 | 4.3–9.3 | yes | pred |
| HAWK | Brolucizumab: maintained on q12w through week 48 (%) | 49.7 | 56 (HARRIER 51) | 46–66 | yes | cal |
| HAWK | Brolucizumab: disease activity at week 16 (%) | 31 | 24.0 | 16–32 | yes | pred |
| HAWK | Aflibercept: disease activity at week 16 (%) | 31 | 34.5 | 26–43 | yes | pred |
| TENAYA/LUCERNE | Faricimab: dBCVA week 48 | 5.64 | +6.2 (5.8 / 6.6) | 3.7–8.7 | yes | pred |
| TENAYA/LUCERNE | Aflibercept q8w: dBCVA week 48 | 7.8 | +5.9 (5.1 / 6.6) | 3.4–8.4 | yes | pred |
| TENAYA/LUCERNE | Faricimab: on q16w at week 48 (%) | 42.3 | 45.3 (45.7 / 44.9) | 35–55 | yes | cal |
| TENAYA/LUCERNE | Faricimab: on q12w at week 48 (%) | 36 | 33.5 (34.0 / 32.9) | 24–44 | yes | cal |
| TENAYA/LUCERNE | Faricimab: on q8w at week 48 (%) | 21.7 | 21.3 (20.3 / 22.2) | 13–30 | yes | cal |
| TENAYA/LUCERNE | Faricimab: CST change week 48 (um) | -118 | -137 | -160–-115 | yes | pred |
| TENAYA/LUCERNE | Aflibercept: CST change week 48 (um) | -128 | -130 | -153–-108 | yes | pred |
| PULSAR | Aflibercept 8 mg q12w: dBCVA week 48 | 7.37 | +6.7 | 4.2–9.2 | yes | pred |
| PULSAR | Aflibercept 8 mg q16w: dBCVA week 48 | 7.23 | +6.2 | 3.7–8.7 | yes | pred |
| PULSAR | Aflibercept 2 mg q8w: dBCVA week 48 | 7.38 | +7.6 | 5.1–10.1 | yes | pred |
| PULSAR | 8 mg q12w: interval maintained through week 48 (%) | 92.7 | 79 | 70–88 | **no** | pred |
| PULSAR | 8 mg q16w: interval maintained through week 48 (%) | 89.7 | 77 | 68–86 | **no** | pred |
| GA | Sham GA growth over 12 months (mm^2), baseline 8.2 mm^2 | 1.99 | ~1.9-2.0 | 1.6–2.3 | yes | cal |
| GA | Pegcetacoplan monthly: growth reduction month 12 (%) | 16.7 | 21 / 12 (OAKS / DERBY) | 12–21 | yes | cal |
| GA | Pegcetacoplan every other month: reduction month 12 (%) | 13.8 | 16 / 11 | 11–16 | yes | cal |
| GA | Pegcetacoplan monthly: reduction month 24 (%) | 22.7 | 22 / 19 | 19–23 | yes | cal |
| GA | Pegcetacoplan every other month: reduction month 24 (%) | 18.6 | 18 / 16 | 15–19 | yes | cal |
| GA | Avacincaptad pegol monthly: sqrt-area growth reduction month 12 (%) | 14.4 | 14 (GATHER2); 27.4 (GATHER1) | 14–27.4 | yes | cal |
| GA | Sham sqrt-area growth (mm/yr) | 0.389 | 0.392 | 0.33–0.45 | yes | cal |
| AREDS | Placebo: 5-year progression to advanced AMD, categories 3-4 (%) | 27.4 | ~28 | 23–33 | yes | cal |
| AREDS | Antioxidants + zinc vs placebo, odds ratio | 0.71 | 0.66 (99 % CI 0.47-0.91) | 0.47–0.91 | yes | cal |

Sources are listed in the CSV and in [amd_references.md](amd_references.md).

## 5. Misses and limitations

**Misses (6).**
1. **PIER (2 targets):** month-3 gain +7.6 vs +4.3 and month-12 +5.8 vs −0.2 with ranibizumab quarterly. The model's recurrence kinetics were fitted to the modern treat-and-extend trials (TENAYA, HAWK) and to the 94-day OCT recurrence after ranibizumab (Muether 2012). With those kinetics, quarterly dosing allows only brief recurrences. PIER (2004–2006, time-domain OCT, more classic lesions) lost vision steadily on quarterly dosing; EXCITE and SAILOR showed the same. The model therefore under-predicts the harm of fixed long intervals for ranibizumab.
2. **PULSAR interval maintenance (2 targets):** 93 % (8q12) and 90 % (8q16) vs 79 % and 77 %. In PULSAR the shortening rate was almost the same in both arms, so most shortenings were not driven by drug wash-out. The model's DRM events come mostly from wash-out plus measurement noise. Events such as new foveal haemorrhage or BCVA loss from other causes are not modelled.
3. **MARINA gained ≥15 letters:** 23 % vs 33.8 %. The mean change is right (+7.5 vs +7.2) but the spread of response is narrower than observed.
4. **Brolucizumab/aflibercept suppression-time ratio:** 1.11 vs 0.72. The 0.72 comes from macaques (Obata 2023). Brolucizumab's KD was fitted to the human HAWK result (50 % vs 56 % maintained on q12w). With a 5-day vitreous half-life this requires a very low in vivo KD (0.003 nM), so the human suppression time is predicted to equal aflibercept's. Either the brolucizumab half-life assumption is too short or the macaque ratio does not transfer; human aqueous data are needed.

**Weak passes.**
- HAWK disease activity at week 16 is 31 % in both arms (observed 24 % brolucizumab, 34.5 % aflibercept). Activity at week 16 comes mostly from VEGF-refractory fluid, which the model does not let molar dose reduce.
- Faricimab 1-year BCVA gain (+5.6) is lower than aflibercept q8w (+7.8) in the same population. Both are within range; in the trials the arms were equal (+6.2 vs +5.9).
- Faricimab Ang-2 suppression is 94 % at 8 weeks (observed ~80 %) and 55 % at 12 weeks (observed >50 %).
- CATT monthly-vs-PRN atrophy risk ratio 1.26 (observed aHR 1.59, CI 1.17–2.16).
- CST reductions are ~120–130 um against 196 um (CATT, time-domain total retinal thickness), because v2 uses one dry-retina CST.

**Limitations.**
- One well-mixed vitreous compartment: no retina/choroid distribution, no FcRn recycling of IgG and Fc-fusion drugs in plasma.
- Free VEGF is relative. Intra-ocular VEGF production is not split into RPE, inflammatory and hypoxic sources.
- No brolucizumab intra-ocular inflammation or retinal vasculitis, no lesion subtypes, no SHRM, no PDT/laser or port-delivery/gene-therapy simulation (they appear on the map only).
- The complement-inhibitor ocular half-lives and IC50s are assumptions fitted to clinical growth reductions. Pegcetacoplan-associated exudation (6–13 %) is shown on the map but not simulated.
- The AREDS module is a hazard model fitted to two numbers (5-year risk and odds ratio).

## 6. Map changes

- Avacopan replaced by avacincaptad pegol acting on C5; pegcetacoplan dose and schedule added.
- All inhibitory edges use red tee arrowheads:
  - CFH → C3 convertase, CFI → C3b
  - Ang-2 → Tie2
  - drug–VEGF complexes now sequester VEGF-A rather than "block VEGFR2"
  - aflibercept also traps PlGF and VEGF-B
  - AREDS, PEDF and SOD edges changed from green to red tee
- Vitreous half-life and KD labels replaced with the measured / model values.
- Unsupported labels removed (progression %/yr, R² ~0.6) or replaced with the AREDS and CATT figures; the VEGF → HIF-1α loop was removed.
- Added:
  - aflibercept 8 mg dose node
  - systemic routes for faricimab and brolucizumab, and plasma free VEGF
  - choriocapillaris hypoxia, macular atrophy under anti-VEGF, GA-drug effect sizes, C3/C5-inhibitor exudation
  - a 12th cluster listing the 19 ODE states, the regimen engine and their couplings
- `splines=true` (labels visible); invalid `lhead` attributes removed (0 Graphviz warnings).
- Result: 184 nodes, 12 clusters, 207 edges; re-rendered to SVG and 150 dpi PNG.

## 7. Reproduce

```bash
Rscript age-related-macular-degeneration/amd_mrgsolve_model.R            # scenarios + calibration (~10 s)
python3 scripts/validate_refs.py age-related-macular-degeneration/amd_references.md
dot -Tsvg age-related-macular-degeneration/amd_qsp_model.dot -o age-related-macular-degeneration/amd_qsp_model.svg
dot -Tpng -Gdpi=150 age-related-macular-degeneration/amd_qsp_model.dot -o age-related-macular-degeneration/amd_qsp_model.png
R -e 'shiny::runApp("age-related-macular-degeneration/amd_shiny_app.R")'
```
