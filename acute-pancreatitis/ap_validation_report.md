# Acute Pancreatitis QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-10 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and executed), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026-08, "25 compartments") → **v2.0** (this validation, 42 ODE states) |
| Verdict | **v1: fail.** It did not compile; once patched it had no steady state, its creatinine went negative under fluids, fluids had no effect on necrosis or outcome, and every scenario carried ~11 % mortality from a SOFA score pinned at 1. **v2 passes** the checks below: 53 of 59 calibration targets fall within range, and §5 lists the 6 misses. |

## 1. What was checked

| Area | Method |
|------|--------|
| Code | v1 was compiled as shipped, then with each blocking error patched, and every defect below was reproduced with a diagnostic script. v2 runs end to end (`Rscript ap_mrgsolve_model.R`, ~50 s) and writes `ap_calibration.csv`. |
| ODEs | Healthy steady state: with no insult and normal intake every state stays exactly at its baseline (TNF 5, IL-6 3, CRP 2, creatinine 0.9, BUN 14, plasma volume 3.0 L; drift 0 over 180 days). Units: hours; L; mg, mg/L; pg/mL; U/L; mg/dL. Acinar fractions are bounded (healthy + injured + necrotic = 1). Creatinine and BUN are mass balances (generation − GFR × concentration). Uncited parameters are marked `ASSUMED` or `CALIBRATED`. |
| Calibration | 59 targets from natural-history cohorts, biomarker studies, PK labels and 15 randomised trials (WATERFALL, Elmunzer 2012, Levenick 2016, Choi 2009, Tsujino 2005, Cavallini 1996, Büchler 1993, Uhl 1999, Dellinger 2007, PANTER, APEC, PYTHON, the Al-Omran meta-analysis, Wu 2011, Gubensek 2022). Virtual populations of 600 patients; "diagnosed AP" = lipase ≥3× ULN. |
| Shiny | All 15 outputs rendered in `shiny::testServer` under four configurations (gallstone default; severe + aggressive saline + open necrosectomy + five drugs; HTG + insulin + plasma exchange + TPN; post-ERCP with three prophylactic drugs), including the scenario and virtual-population buttons. The app was launched and all 9 tabs were viewed in headless Chromium: no `shiny-output-error`, no page errors. |
| Map | Edges were reviewed against the v2 ODEs and the trial evidence; about 30 edges were changed, added or removed, inhibition got tee arrowheads, a cluster for the 42 ODE states was added, and the map was re-rendered to SVG and a 150-dpi PNG (161 nodes, 218 edges, 15 clusters). |
| References | `python3 scripts/validate_refs.py acute-pancreatitis/ap_references.md`: v1 56/82 → v2 **97/97**. |

## 2. Defects found in v1

### Code
1. **It did not compile.** 18 compartments (TRYP, TNF, IL1, IL6, IL8, CRP, NEC, PERM, GUT, BT, PF, Cr, BIL, MAP, GCS, SOFA, VAS, MORT_HAZ) were listed in `$CAPTURE`, which mrgsolve rejects.
2. **The scenario runner crashed.** `rbind()` was used on mrgsolve `ev` objects (`rbind(ev_fentanyl_PCA(), ev_indomethacin_PR())`), which fails with "no method for coercing this S4 class".
3. The protease-inhibitor term in the activation rate was multiplied by `0.0`, and `ev_lactated_ringer()` returned an empty data frame; fluids existed only as a parameter that entered creatinine and MAP algebraically.
4. The Shiny app sourced the non-compiling model and needed `DT`, outside the repository stack.

### ODEs and units
5. **No steady state.** Cytokines and CRP had no basal production: TNF fell 10 → 0.004 pg/mL, IL-6 5 → 0.005 and CRP 3 → 0.02 mg/L during the run, so the "baseline" was never a baseline.
6. **Creatinine was not a mass balance.** Its drive contained `−0.5 × LR_RATE/5`: fluids *removed* creatinine. At LR 5 mL/kg/h creatinine fell from 1.0 to 0.04 mg/dL; at 10 mL/kg/h it reached **−0.93 mg/dL**.
7. **Every scenario carried ~11 % mortality.** PaO2/FiO2 started at 400, which the respiratory SOFA mapping scored as 1, so SOFA sat at 1 and the cumulative hazard reached 11 % at day 14 in every run, including the "supportive only" arm.
8. **Fluids did nothing to the disease.** Final necrosis was identical (1.07 %) at LR 1, 5 and 10 mL/kg/h; fluid rate changed only creatinine and MAP. The WATERFALL finding (aggressive fluids harmful through overload) could not arise.
9. Mixed units: fluid loss and intake in L/day inside an hourly system; trypsin as 0.04 % of a 100-unit pool; the gallstone insult never resolved (constant 0.5 after 4 h).
10. There was no infection compartment for necrosis, no fluid overload, no haematocrit, and no organ-failure duration, so revised-Atlanta severity (persistent organ failure > 48 h) could not be computed.

### Claims
11. The file described WATERFALL as 10 vs 5 mL/kg/h; the trial compared a 20 mL/kg bolus + 3 mL/kg/h with 1.5 mL/kg/h.
12. It cited an "AISP/EXP anakinra RCT (Akinosoglou 2024)" for severe AP; the PMID pointed to a dental paper and no such trial could be found. Dellinger 2007 was labelled "PROCAP".
13. The calibration notes (e.g. "SPINK1 N34S doubles peak trypsin", "60 % trypsin inhibition at therapeutic exposure") were not checked anywhere in the code.

### Map
14. Lactated Ringer and saline were drawn as *inhibiting capillary permeability*; inhibition edges used ordinary arrowheads; lipase and amylase were drawn as made by trypsin; revised-Atlanta moderate/severe grades were derived from APACHE-II; octreotide was drawn as inhibiting TNF; one edge used an undeclared node (`in_il10`) and two nodes were orphans.

### References
15. 56 of 82 PMIDs matched their titles. 18 were wrong but the cited paper exists (corrected); 7 were removed: an aortic smooth-muscle paper (#39, later retracted), an off-topic circadian-ferroptosis paper (#41), three citations that could not be found in PubMed (#44, #54, #74), an anaesthesia abstract without PMID (#73), and the anakinra trial above (#78).

## 3. The v2 model

42 ODE states in hours from the insult (onset of pain, or the end of the ERCP).

- **Insult.** A decaying insult (gallstone passage t½ 12 h, ERCP 2 h; urgent ERCP accelerates its clearance) plus a lipotoxic term that is a Hill function of serum triglyceride. Triglyceride falls with t½ 30.6 h on fasting (Berberich 2019), faster with insulin, and in steps with plasma exchange.
- **Acinar cell.** Intra-acinar trypsin is activated in proportion to the insult and inactivated by SPINK1/CTRC; protease inhibitors accelerate inactivation. 35 % of acinar injury is trypsin-dependent (Dawra 2011; calibrated on Choi 2009). Injured acini recover or become necrotic; necrosis needs neutrophils or **ischaemia**, and ischaemia is computed from MAP, plasma volume and haematocrit (viscosity).
- **Inflammation.** DAMP → macrophage/NF-κB → neutrophils, TNF, IL-1β, IL-6 (half IL-1-dependent, the anakinra target) → IL-10 → monocyte HLA-DR loss; IL-6 → hepatic drive → CRP (t½ 19 h). Every cytokine is written as `k × (baseline × (1 + gain × drive) − X)`, so the healthy state is exact.
- **Circulation.** Starling filtration with a permeability term, lymph return, urine (pressure–volume natriuresis), insensible loss and IV/oral intake. Haematocrit, MAP, fluid overload (interstitial excess) and PaO2/FiO2 (lung injury × extravascular water) are outputs.
- **Organs.** Tubular injury from hypoperfusion; creatinine and BUN as mass balances (BUN with catabolism and prerenal urea reabsorption); gut-barrier failure from splanchnic hypoperfusion and IL-6, reduced by enteral feeding and increased by mucosal atrophy after 5 days without it.
- **Infected necrosis.** Bacteria seed the necrosis (gut-dependent and gut-independent routes) only as it matures (walls off); growth needs necrotic substrate and is opposed by saturable immune clearance that falls with walling-off and HLA-DR loss. This makes infection late (median day 33; Besselink 2009: day 26) and bistable. Diagnosed infection triggers empirical antibiotics; source control (step-up drainage or open necrosectomy) starts after day 21; open necrosectomy adds a surgical DAMP burst proportional to the necrosis removed.
- **Outcome.** Modified Marshall scores (respiratory, renal, cardiovascular), persistent organ failure (> 48 h in week 1), revised-Atlanta grade, and a mortality hazard driven by organ-failure burden, infected necrosis and age.
- **PK (11 states).** Indomethacin PR, octreotide SC, gabexate, nafamostat, ulinastatin and meropenem IV, anakinra SC, fentanyl IV, all dosed with real mrgsolve events.

## 4. Calibration results (53 / 59 within range)

Full table with sources: [`ap_calibration.csv`](ap_calibration.csv). "cal" = used to set a parameter; all other rows are predictions.

| Group | Target | Model | Published (range) | Pass |
|-------|--------|-------|-------------------|------|
| PK | Octreotide 100 µg SC Cmax / Tmax | 4.7 ng/mL / 0.6 h | 5.2 (3.5–7) / 0.4 (0.2–0.7) | yes / yes |
| PK | Indomethacin 100 mg PR t½ / Cmax | 3.5 h / 2.1 mg/L | 4.5 (2.6–11.2) / 2.5 (1–5) | yes / yes |
| PK | Meropenem 1 g Cmax; anakinra Tmax | 46.6 mg/L; 3.4 h | 49 (35–65); 3–7 h | yes / yes |
| TG (cal) | Fall at 48 h fasting / 24 h insulin / 24 h plasma exchange | 64 / 52 / 67 % | 70 / 53 / 67 % | yes ×3 |
| Natural history (cal) | Necrotising / any OF / persistent OF / mortality | 12.9 / 15.5 / 11.5 / 2.7 % | 12 / 16 / 7.5 / 3 % | yes ×4 |
| Natural history (cal) | Mortality after persistent OF | **21.7 %** | 35 % (25–45) | **no** |
| Natural history | Mortality after transient OF; with any OF | 2.8 %; 16.7 % | 1.4 % (0–5); 30 % (15–40) | yes / yes |
| Natural history (cal) | Infected necrosis among necrotising; median day | 30.2 %; day 33 | 30 %; day 26 (14–35) | yes / yes |
| Natural history | Mortality with infected necrosis | **45.5 %** | 32 % (20–45) | **no** |
| Biomarkers | Lipase ≥3× ULN at 24 h; lipase/amylase normal by day | 82 %; 9.4 / 4.9 d | 79–100 %; 8–14 / 3–5 d | yes ×3 |
| Biomarkers | CRP peak hour; CRP 48 h severe / mild | 63 h; 199 / 70 mg/L | 36–96 h; >150 / <150 | yes ×3 |
| Biomarkers | IL-6 day 3 severe / mild | 100 / **9.8** pg/mL | 146 (90–250) / 91 (40–150) | yes / **no** |
| Biomarkers | BUN at 24 h AUC for death; Hct rule sens. / positive in interstitial | 0.97; 95 / 44 % | 0.89 (0.75–0.97); 94 / 31 % | yes ×3 |
| WATERFALL | Moderately severe or severe AP: moderate / aggressive | 17.0 / 24.3 % | 17.3 / 22.1 % | yes / yes |
| WATERFALL | Fluid overload: moderate (cal) / aggressive | 8.0 / 20.2 % | 6.3 / 20.5 % | yes / yes |
| Fluid type (cal) | CRP 24 h after admission, saline / LR | **1.01** | 2.0 (1.2–3.0) | **no** |
| Nutrition | Enteral vs parenteral RR infected necrosis (cal) / death | 0.37 / 0.76 | 0.39 / 0.50 (0.25–0.95) | yes / yes |
| Nutrition | PYTHON early tube − oral at 72 h: infection / death | +0.2 / −0.1 points | −1 / +4 points (null) | yes / yes |
| Severe AP | Predicted-severe placebo mortality | 19.8 % | 16 % (8–25) | yes |
| Severe AP | Gabexate 4 g/d; octreotide: mortality difference | −3.3; −0.3 points | null (±5) | yes / yes |
| Severe AP | APEC urgent ERCP: RR complications or death | 0.85 | 0.87 (0.64–1.18) | yes |
| Severe AP | Necrotising, placebo: infected necrosis | **37.9 %** | 12 % (5–35) | **no** |
| Severe AP | Meropenem prophylaxis − placebo: infection / mortality | 0.0 / −0.7 points | +6 / +2 (null) | yes / yes |
| PANTER | New-onset MOF: step-up / open (cal) | 13.6 / 39.5 % | 12 / 40 % | yes / yes |
| PANTER | Step-up arm mortality | **48.6 %** | 19 % (10–30) | **no** |
| PANTER | Step-up − open mortality | −0.1 points | +3 (−10 to 15) | yes |
| PEP (cal) | High-risk placebo / indomethacin | 16.3 / 9.3 % | 16.9 / 9.2 % | yes / yes |
| PEP | Average-risk placebo (cal) / hyperenzymaemia | 6.2 / 62 % | 7.4 / 66 % | yes / yes |
| PEP | Nafamostat (cal) / ulinastatin / gabexate | 2.3 / 3.5 / 2.3 % | 3.3 / 2.9 / 2 % | yes ×3 |
| PEP | Consecutive patients: indomethacin − placebo | −1.3 points | +2.3 (−1.5 to 6) | yes |

## 5. Misses

1. **Mortality after persistent organ failure is 22 % (target 25–45 %).** The model's persistent-OF group includes many patients whose PaO2/FiO2 sits just under 300 for more than 48 h with little other organ involvement; raising the organ-failure hazard enough to reach 35 % pushes infected-necrosis and PANTER mortality further out of range.
2. **Mortality with infected necrosis is 45.5 % (target 20–45 %) and the PANTER step-up arm loses 49 % (trial 19 %).** Infection in the model arises mostly in patients with large necrosis who already have organ failure, and the sepsis "second hit" acts through the same inflammatory pathway; the model does not separate the sterile-organ-failure and infection components of death as cleanly as Petrov 2010 does, and the PANTER population (selected, stable enough for randomisation) is healthier than the model's infected subgroup.
3. **IL-6 on day 3 in mild AP is 10 pg/mL (target 40–150).** Sathyanarayan's "mild" group was a referral cohort with substantial inflammation; in the model, mild AP resolves its cytokine response within 2 days.
4. **Saline vs Lactated Ringer CRP ratio 1.01 (target 2.0).** Saline acts only through a modest acidosis term on macrophage activation (`NSACID`, assumed), and CRP lags IL-6 by about a day, so a two-fold CRP difference 24 h after admission cannot arise. The Wu 2011 result (n = 40) is a large effect for a single small trial; the model does not try to reproduce it.
5. **Infected necrosis in the necrotising predicted-severe cohort is 38 % (Dellinger 12 %, Isenmann 9 %).** Both trials reported unusually low infection rates for necrotising AP; the model matches the cohort-level 30 % (Werner 2005, Besselink 2009) instead.

Also noted (within range but structural): indomethacin still lowers PEP by 1.3 points in average-risk consecutive patients, while Levenick 2016 found a non-significant +2.3; gabexate given from day 1 lowers mortality by 3.3 points (Büchler: no difference); anakinra has no clinical calibration and its effect in scenario S11 is exploratory.

## 6. Limitations

- Insult intensity, necrosis susceptibility and inflammatory responsiveness are latent variables with assumed log-normal spreads; aetiology changes only the insult time course.
- No coagulation/DIC, hypocalcaemia, abdominal compartment pressure, hepatic or CNS failure, vasopressors, mechanical ventilation, renal replacement or bleeding.
- Fluid overload is the interstitial excess above a threshold (2.6 L) that was set on the WATERFALL moderate arm; the aggressive arm is a prediction.
- Pain is an algebraic index, not a calibrated VAS.

## 7. Reproduce

```bash
Rscript acute-pancreatitis/ap_mrgsolve_model.R            # writes ap_calibration.csv (~50 s)
Rscript -e 'shiny::runApp("acute-pancreatitis/ap_shiny_app.R")'
python3 scripts/validate_refs.py acute-pancreatitis/ap_references.md
dot -Tsvg acute-pancreatitis/ap_qsp_model.dot -o acute-pancreatitis/ap_qsp_model.svg
dot -Tpng -Gdpi=150 acute-pancreatitis/ap_qsp_model.dot -o acute-pancreatitis/ap_qsp_model.png
```
