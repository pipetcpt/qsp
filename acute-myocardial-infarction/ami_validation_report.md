# Acute Myocardial Infarction (STEMI) QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-10 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and executed), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026-06, "82 ODEs", Python re-implementation declared the "source of truth") → **v2.0** (this validation, 91 ODEs) |
| Verdict | **v1: fail.** It did not compile in mrgsolve; once patched, the R model did not reproduce its own README and its remodelling loop diverged under guideline therapy. **v2 passes** the checks below: 48 of 54 calibration targets fall within range, and §4 lists the 6 misses. |

## 1. What was checked

| Area | Method |
|------|--------|
| Code | v1 was compiled as shipped, then with each blocking error patched; every defect below was reproduced with a diagnostic script. v2 runs end to end (`Rscript ami_mrgsolve_model.R`, ~1 min) and writes `ami_calibration.csv`. |
| ODEs | Healthy steady state over 365 days (EDV drift exactly 0). Units: hours; mg, L, mg/L; mL, g, mmHg; pg/mL IL-6 and NT-proBNP; mg/L CRP; ng/mL cTnI and CK-MB. Bounded states (necrosis, MVO ≤ infarct, thrombus 0–1). Non-measured parameters are marked `ASSUMED`. |
| Calibration | 54 targets: Reimer 1977/1979, Francone 2009, de Waha 2017, TIMI 10B, CLARITY-TIMI 28, METOCARD-CNIC, EARLY-BAMI, CIRCUS/CYCLE/Piot 2008, COVERT-MI, VCU-ART3, Pfeffer 1988, CAPRICORN-Echo, EMMY, Bolognese 2002, product labels and published PK. Virtual populations of 200 patients for fibrinolysis and primary PCI. |
| Shiny | All 16 outputs rendered in `shiny::testServer` under four configurations (primary PCI, lysis + cardioprotection, no reperfusion + anti-inflammatories, 7-day horizon), including the scenario and sweep buttons. The app was launched and all 11 tabs were viewed in headless Chromium: no `shiny-output-error` and no page errors. |
| Map | Edges were reviewed against the v2 ODEs; 9 edges were changed or added, a cluster for the 91 ODE states was added, and the map was re-rendered to SVG and a 150-dpi PNG. |
| References | `python3 scripts/validate_refs.py acute-myocardial-infarction/ami_references.md`: v1 81/105 → v2 **112/112**. |

## 2. Defects found in v1

### Code
1. **It did not compile.** Two `$ODE` lines declared several initialised variables at once (`double contr_ar = 0.0, ca_avg = 0.0;` and `double dNI_tot = 0.0, dNR_tot = 0.0, reox_flux = 0.0, mvo_endo = 0.0;`). mrgsolve hoists only the first name, so `ca_avg`, `dNR_tot`, `reox_flux` and `mvo_endo` were undeclared.
2. **The R model did not reproduce its own README.** The README and the 1,716-line `ami_reference_check.py` (declared "the numerical source of truth") reported, for primary PCI at 90 min + full GDMT, 6-month EF 44.0 % and EDV 114 mL. The patched R model gave **EF 0.7 % and EDV 681 mL**; the same happened for the lysis, cardioprotection and large-AAR scenarios (EDV 672–733 mL). The R file and the Python file were therefore different models.
3. The Shiny app sourced the non-compiling model and depended on `bslib`, `bsicons`, `scales` and `DT`, outside the repository stack.

### ODEs and units
4. **Remodelling diverged.** PCI at 90 min without GDMT reached EDV 326 mL at 6 months; beta-blocker monotherapy reached EF 0.4 % and EDV 1,146 mL — above the 450-mL "numerical ceiling", because the observed EDV multiplied the capped structural volume by an unbounded filling-pressure term.
5. **Fibrinolysis did not behave like fibrinolysis.** With aspirin + heparin, 24-h patency was 24 %, MVO reached 25.5 % of the LV (larger than the 21 % infarct) and EDV reached 1,255 mL. Even with aspirin + heparin + ticagrelor, 60 % of lysed arteries had reoccluded at 24 h (clinical in-hospital reocclusion 5–15 %): thrombus regrowth was not autocatalytic, so every artery drifted back to its occluded fixed point.
6. **MVO was not bounded by the infarct.** Reperfusion at 15 min gave an infarct of 0.05 % LV with 5.0 % LV of MVO; MVO fed back onto the flow of viable myocytes.
7. **Stunning never recovered.** After PCI at 90 min stunning was still 47 % at day 60 (the declared recovery half-life was 3.5 days), because residual anaerobic flux in MVO-throttled layers kept a small oxidant and Ca²⁺ signal alive.
8. **Biomarkers peaked too early.** cTnI peaked 3.5 h after onset with PCI at 90 min (clinical 12–24 h): release went straight to plasma with no interstitial pool.
9. **No real dosing.** Every oral drug was a continuous infusion (`dose/24` mg/h), heparin was never stopped, and eplerenone, empagliflozin, colchicine, canakinumab and cyclosporine were "effect compartments" in mg with half-maximal constants in mg, so no concentration could be compared with a label.

### References and map
10. 24 of 105 PMIDs pointed to unrelated papers (e.g. Christian 1992, Steg 2003 CAPTIM, Ohman 1990 TAMI, EMPACT-MI, Tanswell 2002); one entry (#105, a bone–vascular model) was off topic.
11. The map drew patency as `1 − THR` and an MVO → flow → necrosis loop that v2 removes (MVO sits inside necrotic tissue).

## 3. What v2 changes

- **Kept:** the 5-layer wavefront and reperfusion-injury block (energy, glycogen, acid, Ca²⁺, mPTP, succinate, two necrosis states), which reproduces Reimer's permanent-occlusion infarct (80 % of AAR) and the CMR salvage gradient.
- **Coronary:** steep Hill relation between thrombus burden and patency; autocatalytic regrowth; saturating endogenous lysis (bistable artery); plaque passivation (τ 72 h) and stenting; patient-level clot lysability and thrombogenicity.
- **MVO:** new state `ENDO` (capillary bed dying inside the ischaemic necrotic core) converted to MVO by real reflow; MVO + ENDO ≤ infarct; MVO throttles wash-out and leukocyte entry, not viable-myocyte supply.
- **Neutrophils:** new state `NST` — neutrophils exposed to β1 blockade at reflow are "stunned" (García-Prieto 2017) and cause less border-zone injury.
- **Mechanics:** elastance scales with mass/volume (pure dilation does not change EF); filling pressure rises with ejection impairment, not absolute ESV; structural volume relaxes (t½ ~10 weeks) toward a saturating wall-stress target anchored on an expansion-accumulated base `EDVB`; border-zone dysfunction is larger while the scar is immature.
- **Neurohormones:** stroke volume is the sensor; the infarct-size drive decays as the scar heals; β1 blockade suppresses renin.
- **Biomarkers:** cTnI and CK-MB go through an interstitial pool washed out by tissue flow. IL-6 in pg/mL and CRP in mg/L.
- **PK:** real `ev()` dosing (`ami_events()`) with depot/central compartments and concentration-based Emax models for tenecteplase, ticagrelor, metoprolol (IV and oral), ramiprilat, eplerenone, empagliflozin, colchicine, anakinra (replacing the never-acute canakinumab) and cyclosporine. ARNI was removed (PARADISE-MI neutral, no distinguishing mechanism).
- **Removed:** `ami_reference_check.py` and `ami_reference_output.txt` (they implemented v1 and no longer describe the model).

## 4. Calibration results (`ami_calibration.csv`)

| Group | Target | Model | Reference value (range) | Pass | Source |
|---|---|---:|---|:-:|---|
| Steady state | EDV drift over 1 y (%) | 0.00 | 0 (0 to 0.5) | yes | internal |
| Steady state | EF at baseline (%) | 58.3 | 58 (55 to 62) | yes | normal LV |
| Wavefront | Permanent occlusion: infarct / AAR at 96 h (%) | 80.0 | 80 (65 to 95) | yes | Reimer 1977/1979; Christian 1992 |
| Wavefront | Fraction of final infarct complete at 3 h (%) | 77.6 | 76 (60 to 90) | yes | Reimer 1977 (dog: 57 % of AAR at 3 h vs 75 % at 24 h) |
| Wavefront | Subepicardial layer necrosis, permanent (%) | 0.05 | 10 (0 to 40) | yes | Reimer 1979 (surviving rim) |
| Salvage | MSI, reperfusion <=90 min (%) | 65.5 | 52 (30 to 75) | yes | Francone 2009 (CMR) |
| Salvage | MVO, reperfusion <=90 min (% LV) | 0.09 | 0.5 (0 to 2.5) | yes | Francone 2009 (CMR) |
| Salvage | MSI, reperfusion 90-150 min (%) | 51.4 | 21 (10 to 50) | **no** | Francone 2009 (CMR) |
| Salvage | MVO, reperfusion 90-150 min (% LV) | 0.29 | 1.5 (0.2 to 4) | yes | Francone 2009 (CMR) |
| Salvage | MSI, reperfusion 150-360 min (%) | 26.1 | 16 (5 to 40) | yes | Francone 2009 (CMR) |
| Salvage | MVO, reperfusion 150-360 min (% LV) | 1.1 | 3.7 (0.8 to 7) | yes | Francone 2009 (CMR) |
| Salvage | MSI, reperfusion >360 min (%) | 20.6 | 10 (0 to 30) | yes | Francone 2009 (CMR) |
| Salvage | MVO, reperfusion >360 min (% LV) | 2.2 | 6.6 (1.5 to 12) | yes | Francone 2009 (CMR) |
| Primary PCI | IS, anterior AAR 0.35, PCI 3 h (% LV) | 24.0 | 18 (12 to 26) | yes | METOCARD-CNIC control 32 g; EARLY-BAMI 15 % |
| Primary PCI | MVO day 3 (% LV) | 1.3 | 2.5 (0.4 to 5) | yes | de Waha 2017 (median 0.47, IQR 0-2.5; anterior higher) |
| Primary PCI | cTnI time to peak (h from onset) | 12.6 | 14 (8 to 24) | yes | reperfused STEMI, Katus 1991 |
| Primary PCI | CK-MB time to peak (h from onset) | 10.8 | 12 (7 to 20) | yes | reperfused STEMI |
| Primary PCI | EF day 3 (%) | 48.2 | 50 (43 to 56) | yes | EARLY-BAMI CMR 51 % |
| Primary PCI | EF change day 3 -> 6 mo (points) | 3.8 | 4 (1 to 8) | yes | stunning recovery; VCU-ART3 +2.7 |
| Primary PCI | EDV change day 3 -> 6 mo, GDMT (%) | -3.1 | 2 (-6 to 10) | yes | COVERT-MI placebo -1.1 % (3 mo) |
| Primary PCI | NT-proBNP day 2 (pg/mL) | 2208.3 | 1200 (400 to 3000) | yes | EMMY baseline ~1300 |
| Primary PCI | CRP AUC 0-14 d (mg*day/L) | 187.7 | 214 (131 to 394) | yes | VCU-ART3 placebo median 214 (IQR 131-394) |
| Biomarkers | cTnI time to peak, no reperfusion (h) | 27.1 | 30 (20 to 48) | yes | non-reperfused STEMI |
| Biomarkers | CK-MB time to peak, no reperfusion (h) | 21.6 | 24 (16 to 36) | yes | non-reperfused STEMI |
| Inflammation | Anakinra: CRP AUC 14 d relative to placebo (%) | -61.2 | -69 (-85 to -45) | yes | VCU-ART3 67 vs 214 mg*day/L |
| Inflammation | Anakinra: change in IS (%) | 0.00 | 0 (-5 to 5) | yes | VCU-ART3 (no IS effect) |
| Cardioprotection | IV metoprolol before PCI: change in IS (%) | -2.5 | -20 (-30 to -8) | **no** | METOCARD-CNIC 25.6 vs 32.0 g |
| Cardioprotection | IV metoprolol: change in EF (points) | 0.39 | 2.7 (0 to 5) | yes | METOCARD-CNIC +2.7 |
| Cardioprotection | IV metoprolol 2 x 5 mg 30 min before PCI, AAR 0.25: change in IS (%) | -6.7 | 2.7 (-10 to 5) | yes | EARLY-BAMI 15.3 vs 14.9 % (null) |
| Cardioprotection | Cyclosporine before PCI: change in IS (%) | -0.57 | 0 (-12 to 3) | yes | CIRCUS/CYCLE null; Piot 2008 -20 % (n=27) |
| Cardioprotection | Colchicine: change in IS (%) | 0.00 | -8 (-10 to 5) | yes | COVERT-MI 26 vs 28.4 g, P=0.87 |
| Cardioprotection | Colchicine: EDV change at 3 mo vs placebo (points) | 0.00 | 3.5 (-4 to 6) | yes | COVERT-MI +2.4 vs -1.1 % |
| Remodelling | Pfeffer 1988 placebo: EDV change day 20 -> 1 y (mL) | 36.4 | 21 (8 to 40) | yes | Pfeffer 1988 +21 +/- 8 mL |
| Remodelling | Pfeffer 1988 ACE inhibitor: EDV change (mL) | 17.6 | 10 (-2 to 18) | yes | Pfeffer 1988 captopril +10 +/- 6 mL |
| Remodelling | Pfeffer 1988 cohort EF at day 20 (%) | 35.5 | 35 (25 to 45) | yes | entry EF <= 45 % |
| Remodelling | CAPRICORN cohort EF at day 7 (%) | 40.2 | 33 (25 to 42) | yes | entry EF <= 40 % |
| Remodelling | Beta-blocker on ACEi: ESV difference at 6 mo (mL) | -4.1 | -9.2 (-20 to -2) | yes | CAPRICORN-Echo -9.2 mL |
| Remodelling | Beta-blocker on ACEi: EF difference at 6 mo (points) | 0.92 | 3.9 (1 to 8) | **no** | CAPRICORN-Echo +3.9 |
| Remodelling | Empagliflozin: NT-proBNP at 26 wk relative to placebo (%) | -15.5 | -15 (-30 to -5) | yes | EMMY -15 % |
| Remodelling | Empagliflozin: EF difference at 26 wk (points) | -0.70 | 1.5 (0 to 3.5) | **no** | EMMY +1.5 |
| Fibrinolysis | TNK 40 mg + ASA + heparin: TIMI-3 at 90 min (%) | 54.0 | 62.8 (50 to 75) | yes | TIMI 10B 62.8 % |
| Fibrinolysis | TNK 30 mg: TIMI-3 at 90 min (%) | 48.0 | 54.3 (40 to 62) | yes | TIMI 10B 54.3 % |
| Fibrinolysis | Lysis + ASA + heparin: occluded IRA at day 3 (%) | 22.0 | 21.7 (12 to 32) | yes | CLARITY placebo 21.7 % (composite) |
| Fibrinolysis | Lysis + clopidogrel-strength P2Y12 inhibitor (IPA ~40 %): occluded IRA at day 3 (%) | 9.5 | 15 (6 to 20) | yes | CLARITY clopidogrel 15.0 % |
| Remodelling | Primary PCI cohort: LV dilation > 20 % at 6 mo (%) | 0.00 | 30 (15 to 40) | **no** | Bolognese 2002 30 % |
| Remodelling | Primary PCI cohort: mean IS (% LV) | 20.2 | 18 (12 to 24) | yes | CMR trials 15-20 % |
| Remodelling | Primary PCI cohort: MVO detectable (> 0.3 % LV, ~0.5 g) (%) | 88.5 | 57 (40 to 75) | **no** | de Waha 2017 56.9 % |
| Remodelling | Primary PCI cohort: median MVO (% LV) | 1.1 | 0.47 (0.1 to 1.5) | yes | de Waha 2017 median 0.47 (IQR 0-2.54) |
| PK | Tenecteplase concentration at 30 min after 40 mg (ug/mL) | 3.8 | 3.5 (2 to 6) | yes | Tanswell 2002 (Cmax ~ 10 ug/mL, alpha t1/2 20-24 min) |
| PK | Ticagrelor Cmax after 180 mg (ng/mL) | 544.7 | 700 (450 to 1100) | yes | Teng 2010 |
| PK | Ticagrelor platelet inhibition at 2 h (%) | 80.3 | 88 (75 to 95) | yes | ONSET/OFFSET 88 % |
| PK | Empagliflozin 10 mg Cmax at steady state (nmol/L) | 233.6 | 259 (180 to 340) | yes | label 259 nmol/L |
| PK | Colchicine 0.5 mg/day trough at steady state (ng/mL) | 0.59 | 0.8 (0.4 to 1.5) | yes | label ~0.5-1 ng/mL |
| PK | Anakinra 100 mg SC Cmax (ug/mL) | 0.79 | 0.7 (0.4 to 1.2) | yes | label 0.65-1.0 ug/mL |

### The six misses

1. **Salvage at 90–150 min (51 vs 21 %).** The wavefront is slower than the small Francone 2009 group (n = 17); the other three time groups are in range but all on the high side. The wavefront constants are the v1 dog-calibrated values.
2. **IV metoprolol before PCI (−2.5 vs −20 %).** Diastolic collateral gain plus neutrophil stunning give a small effect. Raising neutrophil-mediated injury to METOCARD size would inflate baseline infarcts and contradict the neutral anti-CD18 trials; EARLY-BAMI (−7 %, in range) is reproduced.
3. **Beta-blocker EF on ACEi (+0.9 vs +3.9 points).** The ESV reduction is in range (−4 mL), but there is no β-receptor recovery or direct anti-remodelling term.
4. **Empagliflozin EF (−0.7 vs +1.5 points).** Volume unloading lowers preload; the model has no myocardial energetic effect. The NT-proBNP reduction (−16 %) is in range.
5. **Adverse remodelling prevalence after primary PCI (0 vs 30 %).** Under ACEi + beta-blocker the model's remodelling is graded by infarct size with a narrow between-patient spread (residual SD ~3 %). Pfeffer 1988 (no GDMT, 1 year) and COVERT-MI (GDMT, 3 months) are reproduced, but not the PCI-era adverse-remodelling subgroup. The hypothesis switch `KEXP_MVO` (MVO/haemorrhage-driven expansion, default 0) moves toward Bolognese but breaks Pfeffer.
6. **Detectable MVO (89 vs 57 %).** The median (1.1 vs 0.47 % LV) is in range, but almost every patient with >1.5 h of ischaemia gets a small MVO.

## 5. Shiny app

`ami_shiny_app.R` sources the model file and uses only shiny, mrgsolve, dplyr, tidyr and ggplot2. Tabs: patient profile (KPI tiles), PK (9 drugs + 7 PD effects), wavefront, coronary & MVO, inflammation & healing, remodelling (PD key), clinical endpoints with reference ranges, scenario comparison (S1–S8), biomarkers, salvage curve (reperfusion-time sweep) and calibration table.

## 6. Limitations that remain

No event rates (death, heart-failure hospitalisation); no coronary anatomy, right-ventricular infarction, arrhythmia or mechanical complications; no comorbidity or age effect; between-patient variability limited to AAR, collateral flow, clot lysability, plaque thrombogenicity, remodelling susceptibility and reperfusion time.
