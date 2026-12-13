# Cardiogenic Shock QSP model — validation report
# 심인성 쇼크 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run); shiny `testServer` and headless Chromium (Playwright); Graphviz 2.43; PubMed E-utilities |
| Model version | v1 (26 states, did not parse) → **v2.0** (31 states in hours, rebuilt) with a virtual-population / virtual-trial layer |
| Verdict | **FAIL → PARTIAL (v2), with recorded misses.** **31/45 checks** pass: structural 6/6, device physiology 4/4, PK 6/6, fitted 5/5, held-out **10/24**. References **74/74** verified (v1: 40/63). Shiny **102/102** outputs render under 6 input sets, and all 10 tabs open in Chromium with 0 output errors and 0 page errors. Map: 14 edge signs/directions and 4 trial numbers corrected, ODE-state cluster added, re-rendered (119 nodes, 13 clusters). |

To reproduce (from `cardiogenic-shock/`):
1. Fitting: `Rscript cs_fit.R > cs_fit_output.txt` (~10 min). Training population is seed 11, n = 300. The script writes `cs_fit.csv`; the fitted values are also hard-coded in the model file.
2. Validation: `Rscript cs_validation.R > cs_validation_output.txt` (~6 min). Uses an independent population (seed 2026, n = 400 per arm) and writes `cs_calibration.csv`.
3. Shiny: `Rscript cs_shiny_test.R`, then `shiny::runApp("cs_shiny_app.R")`.

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| Code | **Did not parse.** Seven `$PARAM @annotated` lines had no description field. Once patched, it did not build: 14 compartments were listed in `$CAPTURE`. The "Baseline" scenario then crashed on `param(list())`. The Shiny app sourced this file and needed DT/scales/tibble/tidyr. |
| Steady state / units | Once patched, the untreated patient was not at rest: MAP fell 62 → 12 mmHg in 72 h. The perfusion equation `MAP = CO·SVR/80` gave 37.5 mmHg at the stated baseline (CO 2.0, SVR 1500), not 62. CO was `EF·100·HR/1000`, which has no physical meaning. DO2 left out the ×10 (mL/dL → mL/L), so DO2 was always < 600 and lactate rose to ~9.5 mmol/L in **every** arm, including Impella and ECMO at CO 5.8 L/min. |
| PK/PD | Drug effects were driven by infusion rates, not concentrations, so the PK compartments were unused except for milrinone and levosimendan. NE was dosed in µg/min with EC50 0.04 µg/min, so the "0.1" in the scenarios was ~1/75 of a clinical dose. OR-1896 had t½ 28 h, not 80 h. |
| Devices | Impella and ECMO added 3.5–4 L/min on top of native output with no pressure–volume interaction. MAP reached 110–129 mmHg. ECMO did not raise PCWP, because its "LV distension" term had the wrong sign. |
| Mortality | Hazard was ~100× too high: 24-h survival was 1e-4 in every arm, so no scenario could be compared. |
| Map | The edge signs did not follow the node semantics. For example, `Ca_handling → "LV contractility ↓"` was labelled "inotropy↑", and Impella/IABP/ECMO → "CO ↓" were drawn as plain arrows. The Impella label said "6-month mortality 26 → 18 %"; DanGer Shock was 58.5 → 45.8 % at 180 days. The SHOCK label said "30 % RRR at 6 y"; the trial reported 13.2 % absolute. |
| References | 63 entries; **23 PMIDs pointed to unrelated papers** (e.g. a cyanobacteria paper, Chinese ammonia water criteria, a tibialis reflex study). #7 duplicated #2 with no PMID. Three entries (Kaul 2009, Bauer 2010, Adamo 2019) could not be found in PubMed. |

## 2. v2 design · v2 설계

Time is in hours. Every parameter is tagged `[LIT]`, `[DER]`, `[FIT]`, `[ASM]` or `[COV]` in `cs_mrgsolve_model.R`.

1. **Circulation (4 volume states + algebraic ventricles).** Stressed volumes in the systemic arteries, systemic veins, pulmonary arteries and pulmonary veins/LA give MAP, CVP, mPAP and PCWP. LV and RV output come from the end-systolic and end-diastolic pressure–volume relations (Suga 1973): SV = EDV(filling pressure) − ESV(afterload, Ees). A healthy reference (HR 70, CO 5.0, MAP 90, CVP 4, PCWP 8, mPAP 14, LVEDV 125) fixes Ees, SVR, PVR and the initial volumes in closed form, so the healthy subject is an exact fixed point. Volume is conserved to 2e-11 L over 30 days, including device flows.
2. **Myocardium (5 states).** Necrosis, occluded-territory ischaemia, remote supply/demand ischaemia, stunning and necrotic load. Jeopardised myocardium necroses while the artery is occluded and becomes stunned when PCI opens it; stunning recovers with t½ 2.4 d. Remote ischaemia follows ρ = demand (HR × end-systolic pressure × cAMP cost) / supply (coronary perfusion pressure × flow reserve), which gives the CS downward spiral. LV elastance is Ees ∝ (functional fraction)² × (1 + inotropy); with this exponent shock appears at 45 % LV loss (Page 1971: ≥40 %).
3. **Reflexes and inflammation.** Baroreflex sympathetic tone drives β1/α1 tone and venoconstriction. RAAS raises SVR and retains Na/water. β1 desensitisation produces dobutamine tolerance at ~72 h (Unverferth 1980). IL-6 (from necrosis and hypoperfusion) drives iNOS/NO, which lowers SVR.
4. **Organs.** Lactate production depends on the O2 extraction ratio plus a β2 (epinephrine) term, and lactate clearance falls with low flow and liver injury. Renal autoregulation sets GFR; AKI injury and creatinine follow a mass balance. Shock-liver injury drives ALT. ICU fluid management steers PCWP toward 18.
5. **PK (9 states).** NE (Beloeil 2005), epinephrine, dobutamine (Kates & Leier 1978), dopamine, milrinone (renal clearance fraction), levosimendan → OR-1855 (gut) → OR-1896 (Antila 2004/2007), and vasopressin. The vasopressor (NE, EPI or dopamine) is titrated to a MAP target by a smooth controller state.
6. **Devices.**
   - IABP: lowers systolic afterload and adds diastolic augmentation to coronary perfusion pressure.
   - Impella CP: HQ curve (3.3 L/min at the operating point), with suction and haemolysis-driven AKI.
   - VA-ECMO: venous-to-arterial bypass of 3.5 L/min. LV afterload, LV distension and PCWP rise emerge from the pressure–volume relations.
7. **Mortality.** Hazard = background + hS × shock index (lactate excess, AKI, liver injury, MAP deficit) + late pump-failure hazard hL × (1 − LV function)², which decays after day 30 toward 25 % with τ = 90 d [ASM]. Two further terms are assumed: excess device mortality (ECMO 7 %, Impella 4.5 %, scaled from the trials' bleeding and vascular-complication excesses) and anoxic brain-injury death (30 %) in comatose cardiac-arrest patients.
8. **Virtual trials** (`cs_trials.R`). Covariates are necrotic fraction, salvageable myocardium, extra volume, remote flow reserve, Hb, RV infarct, comatose cardiac arrest and weight. Each patient settles for 6 h with the myocardium frozen before randomisation.

### Fitted parameters (`cs_fit.csv`)

| Parameter | Value | Target |
|---|---|---|
| m_INF_ref | 0.396 | reference-population median baseline lactate 4.0 mmol/L [assumed typical of IABP-SHOCK II] |
| hS | 4.91e-4 /h | IABP-SHOCK II control 30-day mortality 41.3 % |
| hL | 9.97e-5 /h | IABP-SHOCK II control 12-month mortality 51.4 % |
| m_INF_ecls | 0.426 | ECLS-SHOCK median baseline lactate 6.8 mmol/L |
| fRMIL | 0.50 | milrinone Css in renal impairment, 239 / 269 ng/mL (Woolfrey 1995) |

## 3. Checks · 검증 항목 (31/45)

Full table: `cs_calibration.csv`. Console log: `cs_validation_output.txt`.

**Structural (6/6):**
- The healthy subject is an exact fixed point (drift 0 over 720 h); healthy CO / MAP / EF / CPO are 5.0 / 90 / 0.57 / 1.00 W.
- Volume is conserved to 2e-11 L.
- All 12 scenarios run 30 days with no negative states.
- 31 ODE states.
- Shock threshold at 45 % LV loss.

**Device physiology (4/4):**
- IABP adds +0.30 L/min.
- Impella: PCWP −7 mmHg, native SV −28 mL, LVEDV −9 mL; pump flow 3.27 L/min.
- VA-ECMO: native SV −22 mL, LVEDV +4 mL, PCWP +3.9 mmHg (LV distension).

**PK (6/6):**
- NE t½ 2.4 min.
- Dobutamine CL 2.35 L/min/m², t½ 2.4 min.
- Milrinone t½ 2.0 h.
- Levosimendan t½ 0.96 h.
- OR-1896 peaks 33 h after a 24-h infusion (reported ~2 d), terminal t½ 81 h.
- Vasopressin t½ 12 min, Css ~100 pg/mL at 0.03 U/min.

**Fitted (5/5).**

**Held-out — passes (10):**
- IABP-SHOCK II 12-month RR 0.87 (0.86–1.18).
- SHOCK ERV 30-day mortality 41.9 % (46.7 %).
- SHOCK 6-month ERV/IMS 48.0 / 69.3 % (50.3 / 63.1 %): early revascularisation helps, but the effect is about 1.7× the observed one.
- DanGer Shock Impella 180-day mortality 43.0 %, HR 0.82 (0.74, 0.55–0.99).
- DOREMI milrinone vs dobutamine RR 0.88 (0.85, 0.60–1.21).
- OptimaCC: HR +7 bpm with epinephrine, cardiac index similar.
- SCAI gradient C/D/E 26 / 41 / 74 % (12 / 40 / 67 %).
- Lactate at 8 h ≥ 3.1 mmol/L: mortality ratio 3.4 (HR 2.89).
- IL-6 ≥ 200 pg/mL: mortality ratio 3.8 (Geppert 2006).

**Held-out — recorded misses (14):**

| Miss | Model | Observed | Interpretation |
|---|---|---|---|
| Baseline CI (reference population) | 1.44 | 1.6–2.2 | The population needs very low output to reach lactate 4; the lactate–flow relation is probably too flat at moderate CI. |
| IABP-SHOCK II IABP arm | 33.4 %, RR 0.81 | 39.7 %, RR 0.96 | Afterload reduction plus diastolic augmentation relieves remote ischaemia too well in the model, so the IABP benefit is overstated. The 24-h lactate also differs (1.2 vs 2.2), while the trial found no difference. |
| SHOCK IMS 30-day | 65.3 % | 56.0 % | Without revascularisation the remote-ischaemia spiral is too lethal. The same cause gives 6-year survival 24 / 13 % (33 / 20 %) and annual death rates in survivors 14.0 / 15.0 % (8.3 / 14.3 %); the late hazard does not separate the arms enough. |
| ECLS-SHOCK both arms | 62.3 / 60.0 % | 49.0 / 47.8 % | The RR (0.96) is right, but fitting severity to lactate 6.8 with more necrosis overstates death. In ECLS-SHOCK much of the lactate is post-arrest washout (78 % CPR), and the model has no such source. |
| DanGer Shock control 180-day | 49.8 % | 58.5 % | Inclusion criteria alone (lactate ≥ 2.5, LVEF < 45 %, no coma) select a population that is less severe than the trial's. |
| DanGer AKI with Impella | lower | higher (RRT 41.9 vs 26.7 %) | The assumed haemolysis term is smaller than the perfusion benefit. |
| OptimaCC lactate, refractory shock; Levy 2011 | epi lactate −0.7; refractory 89 vs 87 % | higher with epi; 37 vs 7 % | Virtual vasopressor-dependent patients are mostly in an irreversible spiral (lactate +7 mmol/L by 6 h in both arms), which hides epinephrine's β2-lactate and O2-cost penalties. |
| SOAP II dopamine | 42.1 vs 42.4 % | higher with dopamine | Arrhythmias are not modelled. |

**Bottom line.** v2 is a working, mass-conserving and physiologically interpretable CS model. Its haemodynamic and PK behaviour passes every check. It reproduces the directions of revascularisation, Impella, DOREMI and the prognostic markers. Its main weakness is the severity–mortality mapping: the spiral is too steep in the sickest patients, which overstates IMS/ECLS mortality and blunts drug differences in vasopressor-dependent shock. The next calibration step would be a time-limited lactate source after resuscitated arrest and a softer remote-ischaemia gain.

## 4. Shiny, map, references

- **Shiny** (`cs_shiny_app.R`, 10 tabs): patient profile/SCAI, PK, haemodynamics, PV relations, clinical endpoints, myocardium, 12-scenario comparison, biomarkers, on-demand virtual trial and validation tables. `cs_shiny_test.R` renders 102/102 outputs; in Chromium all tabs open with 0 errors.
- **Map**: 14 edges re-signed as inhibitions (`arrowhead=tee`), plus the trial-number fixes above. Two edges were re-targeted to the correct node (H⁺ → α1 receptor; cooling → encephalopathy). An ODE-state cluster ⑬ was added, and `newrank=true` lets Graphviz 2.43 render the file.
- **References**: 23 wrong PMIDs corrected or replaced, 3 untraceable entries replaced, 11 physiology/PK/calibration sources added: 74/74 verified by `scripts/validate_refs.py`.

## 7. Independent second build (cross-check) · 독립 2차 빌드 비교

A second scheduled session validated this model on the same day without seeing this build. Its rebuild is kept in [`second_build/`](second_build/), with its own fit, validation, Shiny app (8 tabs, 78/78 outputs, 0 Chromium errors), map and 80 verified references; see [`second_build/cs_validation_report.md`](second_build/cs_validation_report.md). It scores **33/39** (structural 6/6, PK 8/8, fitted 3/3, held-out 16/22).

**Both sessions found the same v1 defects independently:**
- v1 did not parse or build;
- its perfusion law gave 37.5 mmHg at a stated MAP of 62;
- infusion-rate-driven drug effects;
- devices that added flow without unloading;
- universal death within a day;
- 23/63 wrong PMIDs.

**They also converged on the same v2 architecture:**
- an exact healthy fixed point;
- a closed-loop stressed-volume circulation with ESPVR/EDPVR ventricles;
- necrosis/stunning/remote-ischaemia myocardium;
- a MAP-titrated pressor controller;
- Impella on its H-Q curve and ECMO as venous→arterial flow;
- fitting the shock hazard to the IABP-SHOCK II control arm (41.3 % at 30 days, 51.4 % at 12 months).

| Held-out check | Target | Primary (this folder) | Second build |
|---|---|---|---|
| IABP-SHOCK II IABP RR (30 d) | 0.96 (0.79–1.17) | 0.81 ✗ | **0.93 ✓** |
| SHOCK ERV 30-d mortality | 46.7 % | **41.9 % ✓** | 34.9 % ✗ |
| SHOCK IMS 30-d mortality | 56.0 % | 65.3 % ✗ | **53.8 % ✓** |
| DanGer Impella vs control | HR 0.74 (0.55–0.99) | HR 0.82 ✓ | RR 0.77 ✓ |
| DanGer control 180-d mortality | 58.5 % | 49.8 % ✗ | 51.3 % ✓ (±8 pts) |
| ECLS-SHOCK ECLS vs control RR | 0.98 (0.80–1.18) | **0.96 ✓** | 0.73 ✗ |
| ECLS-SHOCK control 30-d mortality | 49.0 % | 62.3 % ✗ | 66.2 % ✗ |
| DOREMI milrinone vs dobutamine RR | 0.85 (0.60–1.21) | 0.88 ✓ | 0.81 ✓ |
| Levy 2018: epinephrine lactate ↑, refractory shock ↑ | EPI > NE; 37 vs 7 % | ✗ (spiral masks it) | **✓** (2.77 vs 2.15; 16 vs 7 %) |
| SOAP II dopamine harm | arrhythmia 24 %, mortality ≥ NE | ✗ (no arrhythmia state) | ✗ (arrhythmia 14 %) |
| Lactate at 8 h ≥ 3.1 mmol/L | HR 2.89 | 3.4 ✓ | 2.56 ✓ |

**What the comparison shows:**
- **Robust across both builds:** Impella's 180-day benefit, milrinone ≈ dobutamine, lactate at 8 h as a prognostic marker, the device haemodynamics (Impella unloads, ECMO loads the LV), and both builds' failure to reproduce SOAP II's dopamine harm. These conclusions do not depend on one implementation.
- **Implementation-dependent:**
  - the IABP null result: it holds in the second build because the IABP effect there is set deliberately small, following the null IABP-SHOCK haemodynamic RCT;
  - the ECMO null result: it holds in the primary build because its device-mortality term is larger (7 % vs ~4.5 % excess) and its arrest population has a 30 % brain-death fraction;
  - the size of the revascularisation effect.

  Each build reproduces one of the two device trials and misses the other. **Neither build captures IABP-SHOCK II and ECLS-SHOCK at the same time.** This points to the device-complication and post-arrest terms, which are `[ASM]` in both, as the least constrained part of AMI-CS QSP modelling.
- **Common miss:** ECLS-SHOCK control mortality is too high in both builds (62–66 % vs 49 %). A high-arrest, high-lactate population is over-penalised in both. As the primary report notes, a time-limited post-arrest lactate source is the most likely missing mechanism.
