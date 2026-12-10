# Addison's disease QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-10 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026, "20 compartments", did not compile) → **v2.0** (this validation, 35 ODE states) |
| Verdict | **v1: fail.** It did not compile, its units were inconsistent, its scenarios could not run, and 39 of 50 PMIDs were wrong. **v2 passes**: 70 of 73 targets fall within range (19 were used for calibration, 54 are predictions). §5 lists the 3 misses and the weak passes. |

## 1. What was checked

| Area | Method |
|------|--------|
| Code | v1 was parsed and compiled in mrgsolve. v2 runs end to end with `Rscript add_mrgsolve_model.R` (~30 s). The run writes `add_calibration.csv` and prints a summary of the 18 scenarios. |
| ODEs | Units are hours, mg/µg doses, nmol/L cortisol, pg/mL ACTH, mU/L renin, pmol/L aldosterone, mmol and litres for body fluids. The healthy circadian state was checked as a periodic steady state: day 19 vs day 20 drift across 13 states is 1×10⁻⁴ %. The reference constants (EGC0, MRE0, GC0) were checked for self-consistency (0.007 %). Mass balance holds for cortisol (absorption + secretion − clearance of free cortisol), sodium, water and potassium. Every parameter is tagged `[LIT]`, `[CAL]` or `[ASSUMED]`. |
| Calibration | 73 targets: healthy HPA axis, hydrocortisone PK, diagnostic criteria, a 200-patient presenting population, mineralocorticoid replacement, dual-release HC, s.c. pump, stress dosing, DHEA, bone, adrenal-crisis incidence, a 300-subject natural-history population, residual function, and regenerative therapy. |
| Shiny | All 21 per-run outputs and the 2 comparison outputs were rendered in `shiny::testServer` under 4 input sets: (1) default; (2) untreated male on a pump, with severe illness, vomiting, sick-day rule, i.m. HC and DHEA; (3) dual-release HC without FC, with surgery on 6-hourly boluses, rituximab and tetracosactide over 40 days; (4) no GC, FC 300 µg, no residual cortex, 110 kg, surgery on an infusion. Result: 0 errors. The app was also launched and all 9 tabs viewed in headless Chromium, with the comparison run: 0 `shiny-output-error`, 0 page errors. |
| Map | Redrawn to match the v2 ODEs. It has 119 nodes, 156 edges (31 inhibitory edges drawn with red tee heads) and 12 clusters, including an ODE-state legend. Rendered to SVG and to PNG at 150 dpi. |
| References | `python3 scripts/validate_refs.py addisons-disease/add_references.md`: v1 11/50 → v2 **54/54**. |

## 2. Defects found in v1

### Code
1. **The model did not compile.**
   - `FC_PERI` is used in `$ODE` but is not a compartment.
   - `DHEA_IN_FLAG` is used but never declared.
   - `Vp_FC` is set in `param()` but has no effect.
2. **The DHEA "dose" did nothing.** It was an event into `DHEA_CENT`, while the ODE drove DHEA by a 0/1 flag times `Ka_DHEA` (0.8 units/h), whatever the dose.
3. **The Shiny app embedded a second, different model.** It had no `FC_PERI` and used different flags. It also required `plotly`, `shinydashboard` and `DT`, which are outside the repository stack.
4. **The analysis code needed `purrr`** (`map_dfr`), which is not declared in the stack.

### ODEs and units (by code inspection, since v1 never ran)
5. **Doses were in µg, but concentrations were treated inconsistently.**
   - HC 10 000 µg in 15 L gave 667 µg/L, which is 1,840 nmol/L total. The code then multiplied by fu 0.05 and called the result nmol/L. It also added `HC_Cp/2.76` as "µg/dL" to endogenous cortisol, but µg/L → µg/dL is ÷10, so exogenous cortisol was overstated 3.6×.
   - The `$TABLE` cortisol used yet another conversion.
6. **The PK parameters did not match the literature cited.** v1 used CL 90 L/h and V 15 L (t½ 0.12 h). Derendorf 1991 reports CL 18 L/h, t½ 1.7 h and V 34 L.
7. **There was no protein-binding nonlinearity.** Free fraction was fixed at 5 %. The well-known dose-dependent clearance of HC (Toothaker 1982) could not appear.
8. **Electrolytes were not a body balance.** `dNa/dt = k_in(1+FC) − k_out·Na/140` meant fludrocortisone *raised* serum Na without limit, and K fell in proportion. There was no water, volume, AVP, renin or aldosterone. So hyponatraemia, hyperkalaemia and hypotension in untreated PAI could not arise.
9. **Untreated disease made no difference.** With `AR0 = 0.05` and a feedback loop driven by HC only, the "no treatment" arm had MAP and Na set by unrelated constants. The circadian rhythm drove CRH, but cortisol never fed back onto it at the right scale: `GC_IC50` 15 nmol/L was applied to free HC computed in µg/L.
10. **The crisis variable was not a risk.** It accumulated at 0.001/h whenever "total cortisol" was below 5 µg/dL. It was clamped at 1 with a derivative switch, which is not a hazard, and it was never calibrated against crisis incidence.
11. **The bone and glucose equations had arbitrary rates.** Their baseline was not the initial condition (glucose started at 70 with a set point of ~90), so every arm drifted on day 1.
12. **The calibration notes could not be traced.**
    - "Forss 2012 JCEM 97:473" is actually Johannsson 2012.
    - The numbers attributed to Johannsson 2009, Bleicken 2010 and Reisch 2012 were not used by any code.
    - None of those citations carried a PMID that resolved to the paper.

### References
13. **Only 11 of 50 PMIDs matched.**
    - 37 PMIDs pointed to unrelated papers, for example a tramadol study, nectar yeasts and BCR/ABL FISH.
    - 3 entries could not be found in PubMed at all ("Estrogen vs testosterone in CAD", "DHEA QoL 2006", "Reduction in HC improves bone in hypopituitary adults").
    - 1 entry had no PMID.

    The file was rebuilt from 54 verified records. Each entry now ends with a line saying how the model uses it.

## 3. The v2 model (35 ODE states, hours, t = 0 midnight)

| Block | States | Key mechanism |
|-------|--------|---------------|
| A HC PK | HC_GUT, HC_MR, HC_SC, HC_IM, CORT | Total body cortisol is split between a bound pool (6 L) and tissue free cortisol (150 L). CBG binding is saturable (600 nmol/L, Kd 25) and albumin binding is linear (ratio 1.2). Free cortisol is solved in closed form from a quadratic, and clearance acts on free cortisol only (135 L/h). As a result, total CL and V both rise with concentration, and t½ is nearly constant. Clearance and volumes scale allometrically with weight (Mah 2004). |
| B HPA | CRH, ACTH, GRP, CE | A gamma-shaped morning drive (onset 04:30) acts on CRH, then ACTH (t½ 15 min), then cortisol secretion = PMAX·ZF·Hill(ACTH). Hypothalamic and pituitary feedback come from a delayed free-cortisol site. In illness the drive rises and the feedback set point resets. CE is a tissue effect site for GR action. |
| C Cortex & autoimmunity | ZF, ZG, TEFF, BC, AB, RTX, TCS_D, TCS | Cortical mass regenerates under trophic drive (ACTH for ZF, renin/angiotensin for ZG) and is killed by 21-OH-specific effector T cells. ZG is killed 2.4× faster. T cells expand on antigen (= cortical mass) with B-cell help (70 %) and contract otherwise. Each person therefore has an antigen floor Ag* = KAG·KTD/(KTP−KTD), which sets residual function. Rituximab PK drives B-cell depletion. Tetracosactide (short test and depot) adds ACTH-equivalent drive. |
| D Mineralocorticoid | FC_GUT, FC_C, ALDO, PRC, MRE | Fludrocortisone PK follows Hamitouche 2017 (t½ 1.4 h, CL 41 L/h). Aldosterone = ZG × renin^0.9 × K³ × (ACTH term). Renal MR occupancy is shared by aldosterone, fludrocortisone and free cortisol (after 11β-HSD2) and feeds a genomic effect state (t½ 14 h). Renin responds to ECF volume, MAP and MR. |
| E Fluids | NAE, TBW, KS | Exchangeable Na and total body water give serum Na via the Edelman equation. Na intake includes salt appetite. Natriuresis depends on pressure/volume and MR. Water excretion is osmolar load ÷ urine osmolality, which depends on AVP. AVP rises with osmolality, hypovolaemia and glucocorticoid deficit. Serum K has a buffered distribution volume and MR-dependent kaliuresis. |
| F Metabolism/tissue | GLU, HBA1C, BMDZ, MEL | GR effect drives glucose and, through it, HbA1c. BMD Z-score relaxes (τ 1 y) toward a set point that falls with chronic GR excess. Pigmentation follows log ACTH excess (τ 3 weeks). |
| G Androgens | DHEA_GUT, DHEA, DHEAS | Adrenal DHEA(S) secretion scales with ZF and ACTH. Oral DHEA undergoes saturable first-pass sulfation. |
| H Illness/crisis | STRESS, GAVG, HCRIS | Illness has a 12-h onset and raises central drive and glucocorticoid demand (1 + 0.75·S); vomiting adds gut loss. GAVG is the 12-h mean protection. Crisis hazard is a Hill function of the deficit below 0.75 × demand. Per-episode probabilities are combined over an assumed illness mix to give crises per 100 patient-years. |

The healthy reference constants (EGC0, MRE0, GC0) are 24-h means of the healthy periodic state, found by iteration. `add_validate()` recomputes them and checks them. `INIT_MAIN` lets burn-in states pass through `init()`; in v1-style code, `$MAIN` silently overwrote them.

## 4. Calibration results (70 / 73 within range)

Full table with sources: [`add_calibration.csv`](add_calibration.csv). "cal" = used to set a parameter; all other rows are predictions.

| Group | Target | Model | Published (range) | Pass |
|-------|--------|-------|-------------------|------|
| Structure | Healthy periodic drift; reference self-consistency | 1×10⁻⁴ %; 0.007 % | ≤ 0.1 %; ≤ 1 % | yes ×2 |
| HPA (cal) | Cortisol production | 9.4 mg/d | 9.9 (7.2–12.6), Esteban 1991 | yes |
| HPA (cal) | Cortisol 08:00 / 00:00; ACTH 08:00 | 305 / 73 nmol/L; 31 pg/mL | 250–500 / 20–100; 10–50 | yes ×3 |
| HPA | Peak clock time | 07:24 | 06:30–09:00 | yes |
| HPA (cal) | Healthy Synacthen 30 min | 534 nmol/L | > 500 | yes (low edge) |
| HC PK (cal) | i.v. 20 mg CL / t½; oral 20 mg Cmax | 17.9 L/h / 1.70 h; 845 nmol/L | 18 / 1.7; 828, Derendorf 1991 | yes ×3 |
| HC PK | V, tmax, CL(40)/CL(20), time to < 100 nmol/L | 44 L, 0.9 h, 1.38, 6.2 h | 44, 1 h, > 1 (Toothaker), 4.8 (2.3–9) h | yes ×4 |
| HC PK | Free fraction at 400 / 1000 nmol/L | 7.7 / 21 % | 4–10 / 15–35 % | yes ×2 |
| HC PK | **CL(20 mg)/CL(5 mg)** | **1.90** | ~1 (0.8–1.3), Toothaker 1982 | **no** |
| Untreated PAI | 08:00 cortisol; ACTH (cal); Synacthen | 58 nmol/L; 460 pg/mL; 76 nmol/L | < 140; > 92; < 500 | yes ×3 |
| Untreated PAI | Renin; aldosterone; MAP; glucose | 6.3×; 28 pmol/L; 71 mmHg; −6.7 mg/dL | raised; low; low; low | yes ×4 |
| Untreated PAI | VP (n = 200): Na < 135; K > 5.0 | 75 %; 40 % | 70–80 %; 30–40 % | yes ×2 |
| Replacement (cal) | Renin on HC 20 + FC 0.1; HC 40 / FC 0.1 MR effect | 1.07×; 0.83 | upper-normal; ~1 | yes ×2 |
| Replacement | K on standard; renin without FC; FC 0.2 K fall / MAP rise; FC 0.05 renin; pre-dose ACTH | 4.24; 2.9×; −0.12 / +4.2; 1.28×; 372 pg/mL | normal; raised; down / up; raised; raised | yes ×6 |
| Dual-release | AUC0–24 OD/TID (cal); AUC 0–4 h; 16–20 h | 0.81; 1.01; 0.40 | 0.81 (≈ −19 %); ~1; reduced | yes ×3 |
| Dual-release | 12-wk SBP; HbA1c | −3.1 mmHg; −0.05 % | −5.5; −0.1 (Johannsson 2012) | yes ×2 |
| s.c. pump | 07:00 ACTH; 08:00 cortisol | 9.7 pg/mL; 389 nmol/L | 7–63 (normalised); physiological | yes ×2 |
| Stress dosing | Continuous 200 mg/24 h trough/peak; q6h bolus trough/peak; median | 0.99; 0.10; 905 nmol/L | stable; deep troughs; 800–3000 | yes ×3 |
| DHEA (cal) | 50 mg DHEAS / DHEA AUC; 100 mg DHEAS AUC | 140 / 243; 214 | 139.6 / 241; 213.3, Arlt 1998 | yes ×3 |
| DHEA | Baseline DHEAS AUC; 100 mg DHEA AUC; PAI on 50 mg; PAI off | 94; 422; 8.5; 0.21 µmol/L | 89; 383; normal; < 1 | yes ×4 |
| Bone | 30.8 → 21.4 mg (cal); 18.7 → 25.9 mg; Z at 30.8 mg | +0.29; −0.27; −0.99 | +0.28; −0.22; −0.93, Schulz 2016 | yes ×3 |
| Crisis (cal) | Crises/100 PY, 50 % sick-day adherence | 8.2 | 8.3, Hahner 2015 | yes |
| Crisis | Full / no adherence; healthy severe illness; i.m. vs oral in vomiting; untreated 30 d | 3.5 / 13.0; 1×10⁻⁶; 0; 100 % | lower / higher; ~0; lower; high | yes ×5 |
| Natural history (cal) | AD within 10 y: normal at entry / subclinical | 25 % / 99 % | 30.1 / 87.4 %, Coco 2006 | yes ×2 |
| Natural history | Renin rises before overt AD | 100 % | Betterle staging | yes |
| Residual function | GC / MC production in long-standing AD | 37 / 12 % | 30.2 / 13.5 %, Sævik 2020 | yes ×2 |
| Regeneration | Tetracosactide 20 wk > 400 nmol/L; RTX + TCS > 550 by wk 48 | 0 %; 0 % | 2/13; 0/13 | yes ×2 (first weak) |
| Regeneration | **RTX + TCS: any rise; residual at wk 72** | **15 %; 0 %** | 7/13; 4/13, Napier 2020 | **no ×2** |
| Pigmentation | Excess left after 3 months | 25 % | fades over months | yes |

## 5. Misses, weak passes and limitations

1. **HC clearance from 5 to 20 mg (miss).** With saturable CBG binding, clearance already rises 1.9× between 5 and 20 mg i.v. Toothaker 1982 found it constant up to 20 mg and rising only at 40 mg. A higher CBG capacity would fix this but would break the physiological clearance at 10 mg/day; the trade-off is left as is.
2. **Rituximab + tetracosactide (2 misses).** Under HC replacement, ACTH is suppressed for most of the day (mean trophic drive 0.2). The model therefore predicts that residual cortex collapses within a year in new-onset patients. B-cell depletion and depot tetracosactide slow this collapse but rarely reverse it: 15 % vs 54 % show a rise, and none keep detectable function at week 72 vs 4/13. That treatment-accelerated loss agrees with the decline after diagnosis that Napier et al. (2020, J Clin Endocrinol Metab, PMID 32300791) describe, but it is too fast.
3. **Weak passes.**
   - Tetracosactide in established AD gives 0/40 responders vs 2/13 observed. This passes only because the range starts at 0.
   - The healthy Synacthen response (534 nmol/L) sits at the bottom of its range.
   - The SBP and HbA1c effects of dual-release HC point the right way but are about half the trial size.
   - Coco's subclinical progression is too high (99 vs 87 %).
4. **Assumptions behind the crisis rate.** The rate depends on an assumed illness mix: 2 episodes per year (Smans 2013 reports 0.6 per year treated with antimicrobials), a severity distribution, one third with vomiting, and 50 % sick-day adherence. Only the total (8.3/100 PY) is calibrated.
5. **No inter-individual variability in the treatment scenarios.** Populations are used only for presentation, natural history and regeneration. Weight scales PK, but there is no IIV in clearance or absorption.
6. **Natural-history runs replace the circadian drive with its daily mean** (`NOCIRC = 1`). This makes 20-year runs 170× faster; trophic drive is averaged over the day.
7. **Not modelled:** QoL and fatigue (on the map but not in the ODEs), thyroid or diabetes comorbidity, pregnancy, drug interactions (CYP3A4 inducers), mortality.
8. **Sources of some ranges.** The 70–80 % / 30–40 % frequencies of hyponatraemia and hyperkalaemia, and the healthy cortisol and ACTH ranges, are textbook ranges as cited in the reviews. The model figures are compared with those ranges, not with a single cohort.

## 6. Files changed

- `add_mrgsolve_model.R`: rewritten (v2). Contains the model, dosing helpers, 18 scenarios, and the `add_validate()` and `add_scenario_summary()` functions.
- `add_calibration.csv`: new; 73 targets.
- `add_shiny_app.R`: rewritten with 9 tabs. It sources the model file.
- `add_qsp_model.dot/.svg/.png`: redrawn.
- `add_references.md`: rebuilt; 54/54 verified.
- `README.md`: updated.
- `add_validation_report.md`: this file.
