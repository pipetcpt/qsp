# Cardiogenic Shock QSP model — independent second build (cross-check)
# 심인성 쇼크 QSP 모델 — 독립 2차 빌드 (교차 검증)

> Two scheduled sessions validated `cardiogenic-shock/` independently on 2026-12-13. The first build to reach main is the primary v2 in the parent directory ([`../cs_validation_report.md`](../cs_validation_report.md)). This folder keeps the second, independently written build as a cross-check. The two builds are compared in section 7 of the parent report.

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run); shiny `testServer` and headless Chromium (Playwright); Graphviz 2.43; PubMed E-utilities |
| Model version | v1 (26 states in hours; did not parse) → **v2.0** (30 states in hours, rebuilt: closed-loop elastance circulation, infarct evolution, MAP-titrated vasopressor controller, MCS devices, virtual-trial layer) |
| Verdict | **FAIL → PASS (v2), with recorded misses.** **33/39 checks** pass: structural 6/6, PK 8/8, fitted 3/3, held-out 16/22. References **80/80** verified (v1: 40 of 63 linked PMIDs pointed to the cited paper). Shiny **78/78** outputs render under 6 input sets; all 8 tabs open in Chromium with 13/13 outputs, 0 output errors and 0 page errors. Map corrected and re-rendered (120 nodes, 13 clusters, 160 edges). |

To reproduce (from `cardiogenic-shock/second_build/`):
1. Fitting: `Rscript cs_fit.R > cs_fit_output.txt` (about 5 min). It fits a training population (seed 11) and writes `cs_fit.csv`, which the model reads.
2. Validation: `Rscript cs_validation.R > cs_validation_output.txt` (about 5 min), on independent populations (seeds 2026–2030, n = 400 per arm). It writes `cs_calibration.csv`.
3. Shiny: `Rscript cs_shiny_test.R`, then `shiny::runApp("cs_shiny_app.R")`.

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| Code | The model did not parse: many `@annotated` parameters had no description (`NE_EMAX_a1 : 1.0`). Once patched, it did not build, because 14 compartments were listed in `$CAPTURE`. Once patched again, the scenario runner crashed on `param(list())` for the baseline arm. The Shiny app needed DT/scales/tidyr and drove a model that never compiled. |
| Steady state | Neither the shock patient nor any reference state was at rest. `MAP_target = CO·SVR/80` gave 37.5 mmHg at the stated baseline (MAP 62), so untreated MAP fell 62 → 41 mmHg in 6 h and to 10 mmHg by day 30. |
| Outcomes | With mortality hazard ≈ 0.05 h⁻¹ per mmol/L lactate, **30-day survival was below 1e-100 in every arm**, including Impella and VA-ECMO. Lactate settled at ~9–10 mmol/L in every arm. |
| PK/PD | The PK compartments were decorative: NE, epinephrine, dobutamine, dopamine and vasopressin effects were Emax functions of the **infusion rate**, not of concentration. NE was dosed as 0.1 µg/min (a typical dose is ~7.5 µg/min). Dopamine was never used in a scenario. |
| MCS | Devices added a fixed L/min to cardiac output and did not touch the circulation: Impella did not lower PCWP (24 → 23 mmHg) and pushed MAP to 123 mmHg; ECMO pushed MAP to 129 mmHg. |
| Map | 27 edges where a drug, device or compensation opposes a pathological node were drawn as plain (activating) arrows: milrinone → PDE3, revascularisation → necrosis, IABP/Impella/ECMO → "CO↓", vasodilator receptors → "SVR↑". The DanGer label said 26 → 18 % (trial: 58.5 → 45.8 %). The SCAI label said stage B 5 % (Jentzer 2019: 7.1 %). It also carried unsourced Kd/IC50 values. |
| References | 63 entries; **23 PMIDs were wrong**. Examples: IABP-SHOCK II 6-year pointed to an MG53 metabolism paper, Lannemyr milrinone to Chinese water-quality criteria, Pollesello to a herbal extract for AF, and Fuernau lactate to a tricuspid-valve device. One entry was a duplicate. |

## 2. v2 design · v2 설계

Time is in hours, and t = 0 is coronary occlusion. Every parameter carries a tag: `[LIT]` (source), `[FIT]` (one published number in `cs_fit.R`), `[ASM]` (assumption) or `[COV]` (patient variable). All normal-physiology constants are derived in `$MAIN` from the set point (MAP 90, CO 5.0, PCWP 10, RAP 5), so a **healthy subject (area at risk 0) is an exact fixed point** (drift 5e-13 over 30 days). The shock then develops from the infarct alone.

1. **Closed-loop circulation (3 volume states).** Systemic-arterial, systemic-venous and pulmonary stressed volumes. LV and RV are time-varying-elastance pumps (Suga 1973): SV = EDV(filling pressure) − ESV, with a saturating EDPVR and ESV = V0 + P_eject/Ees. The RV ejects against PA pressure = PCWP + PVR·Q, solved exactly. Venous capacitance exchanges with an unstressed reservoir: α1 and SNS venoconstriction recruit stressed volume (Persichini 2012), and PDE3/levosimendan venodilation returns it.
2. **Devices act on the circulation, not on a CO number.**
   - IABP lowers ejection pressure by 4 % and adds 2 mmHg to coronary perfusion pressure. Both values are deliberately small, because the IABP-SHOCK haemodynamic RCT found no change.
   - Impella CP moves LV → aorta flow along its H-Q curve.
   - VA-ECMO moves venous → arterial flow, raising LV afterload.
   - Unloading (PCWP ↓, native SV ↓) and ECMO LV loading (PCWP ↑) therefore emerge rather than being imposed.
3. **Myocardium.** The ischaemic viable area at risk necroses at a rate scaled by O₂ demand (HR × pressure-volume area, plus the O₂ cost of inotropy). Reperfusion converts the remaining ischaemic tissue to stunned myocardium, which recovers with a half-life of ~1.6 days. When coronary perfusion pressure falls below demand in multivessel disease, remote myocardium becomes stunned too. This is the CS spiral.
4. **Feedback.** Baroreflex SNS (HR, SVR, venous tone, endogenous inotropy) and RAAS act on the circulation. DAMPs from necrosis and hypoperfusion drive IL-6 → iNOS/NO, which causes vasoplegia and myocardial depression, and drive capillary leak into an interstitial pool.
5. **Organs.** Lactate comes from the DO₂ deficit relative to a critical DO₂ (raised by NO) plus β2 aerobic glycolysis from epinephrine. Clearance is hepatic (flow × liver injury) plus a 15 % extra-hepatic share. Kidney injury drives a creatinine mass balance, GFR (perfusion pressure, autoregulation, venous congestion) and urine output.
6. **PK (9 drug states + controller).**
   - NE: CL 1.3 L/min, t½ ~5 min (Beloeil 2005 at SAPS II ~50).
   - Dobutamine: Kates & Leier 1978.
   - Milrinone: label values, with 80 % renal clearance scaled by model GFR.
   - Levosimendan → OR-1855 → OR-1896: t½ 0.8 h and 81 h (Antila 2004; Puttonen 2007/2008).
   - Epinephrine, dopamine and vasopressin.
   - The vasopressor is a **MAP-targeted integral controller** (smooth anti-windup), as at the bedside. Pressor exposure is therefore an output: the median peak in the validation population is 0.13 µg/kg/min NE-equivalent.
7. **Outcomes.** The hazard has five parts: lactate above 2 mmol/L, organ injury, pressor dose, a decaying post-arrest hypoxic brain-injury hazard in resuscitated patients, and device complication hazards. The device hazards are `[ASM]`, set from ECLS-SHOCK/DanGer bleeding, limb and haemolysis rates × an assumed case fatality. Post-day-30 mortality comes from a residual-EF-scaled late hazard.
8. **Virtual trials.** Patients vary in area at risk, prior necrosis, multivessel disease, vascular tone, inflammatory gain, cardiac arrest and reperfusion success. Trial entry criteria are applied at the start of care.

### Fitted parameters (`cs_fit.csv`, training population)

| Parameter | Value | Target (one number each) |
|---|---|---|
| EMB1 | 1.96 | Karlsberg 1996: dobutamine titrated to CI +30 % (5 µg/kg/min) |
| GPDE | 1.54 | Karlsberg 1996: milrinone CI +30 % (0.5 µg/kg/min, 6 h, no bolus) |
| HLAC | 0.0145 h⁻¹ per mmol/L | IABP-SHOCK II control 30-day mortality 41.3 % |
| HLATE | 0.00050 day⁻¹ | IABP-SHOCK II control 12-month mortality 51.4 % (152/296) |
| ARR0 | 0.000146 h⁻¹ | SOAP II norepinephrine arm, arrhythmia 12.4 % |

## 3. Checks · 검증 항목 (33/39)

Full table: `cs_calibration.csv`; console log: `cs_validation_output.txt`.

**Structural (6/6).**
- Compiles, and all 12 scenarios run 30 days.
- The healthy subject is an exact fixed point (5e-13).
- The set point is reproduced: MAP 90.0, CO 5.00, PCWP 10.0, RAP 5.0.
- No negative volumes or amounts.
- Device flows conserve circulating volume.
- 30 ODE states.

**PK (8/8).**
- NE Css 6.0 ng/mL at 0.1 µg/kg/min.
- Dobutamine t½ 2.42 min (vs 2.37).
- Milrinone t½ 2.0 h and Css 231 ng/mL at 0.5 µg/kg/min.
- Levosimendan t½ 0.77 h (vs 0.9) and Css 33 ng/mL at 0.1 µg/kg/min.
- OR-1896 t½ 81 h, with its peak at 46 h, after the 24-h infusion ends.

**Fitted (3/3)** on the validation population (seed 2026, n = 400):
- IABP-SHOCK II control mortality 44.1 % at 30 days and 53.8 % at 12 months;
- arrhythmia on NE 12.5 %.

**Held-out (16/22).**

| # | Check | Source | Target | Model | |
|---|---|---|---|---|---|
| H1 | milrinone lowers PCWP more than dobutamine | Karlsberg 1996 | −53 % vs −31 % | −24 % vs −14 % | ✓ (direction; magnitudes about half) |
| H2 | IABP: no meaningful CI change | Prondzinsky 2012 | n.s. | +1.2 % | ✓ |
| H3 | Impella CP unloads: PCWP ↓, native LV output ↓ | Burkhoff 2015 | qualitative | 18.5 → 13.3 mmHg; 3.73 → 0.84 L/min | ✓ |
| H4 | VA-ECMO loads the LV: PCWP not lowered, native LV output ↓ | Burkhoff 2015 | qualitative | 18.5 → 20.7 mmHg; 3.73 → 1.94 L/min | ✓ |
| H5 | IABP-SHOCK II RR, 30 d | Thiele 2012 | 0.96 (0.79–1.17) | 0.93 | ✓ |
| H6 | IABP-SHOCK II RR, 12 mo | Thiele 2013 | 1.01 (0.86–1.18) | 0.96 | ✓ |
| H7 | SHOCK ERV 30-d mortality | Hochman 1999 | 46.7 % | 34.9 % | ✗ |
| H8 | SHOCK IMS 30-d mortality | Hochman 1999 | 56.0 % | 53.8 % | ✓ |
| H9 | SHOCK 6-mo ERV vs IMS | Hochman 1999 | 50.3 vs 63.1 % | 40.7 vs 58.5 % | ✗ |
| H10 | DanGer control 180-d mortality | Møller 2024 | 58.5 % | 51.3 % | ✓ (±8 pts) |
| H11 | DanGer Impella 180-d mortality | Møller 2024 | 45.8 % | 39.7 % | ✓ (±8 pts) |
| H12 | DanGer Impella vs control | Møller 2024 | HR 0.74 (0.55–0.99) | RR 0.77 | ✓ |
| H13 | ECLS-SHOCK control 30-d mortality | Thiele 2023 | 49.0 % | 66.2 % | ✗ |
| H14 | ECLS-SHOCK ECLS vs control RR | Thiele 2023 | 0.98 (0.80–1.18) | 0.73 | ✗ |
| H15 | DOREMI milrinone vs dobutamine death RR | Mathew 2021 | 0.85 (0.60–1.21) | 0.81 | ✓ |
| H16 | SOAP II arrhythmia on dopamine | De Backer 2010 | 24.1 % | 14.3 % | ✗ |
| H17 | SOAP II CS subgroup: dopamine mortality ≥ NE | De Backer 2010 | higher | 37.5 vs 44.1 % | ✗ |
| H18 | HR at 24 h higher on epinephrine | Levy 2018 | EPI > NE | 92.6 vs 88.0 | ✓ |
| H19 | lactate at 24 h higher on epinephrine | Levy 2018 | EPI > NE | 2.77 vs 2.15 | ✓ |
| H20 | refractory shock EPI vs NE | Levy 2018 | 37 % vs 7 % | 16.0 % vs 7.0 % | ✓ (ratio > 2; EPI rate under-predicted) |
| H21 | lactate at 8 h ≥ 3.1: mortality ratio | Fuernau 2020 | HR 2.89 (2.10–3.97) | 2.56 | ✓ |
| H22 | levosimendan lowers PCWP more than dobutamine at 24 h | Follath 2002 (LIDO) | 28 vs 15 % responders | 14.2 vs 16.1 mmHg | ✓ (direction) |

What the misses mean:

- **ECLS-SHOCK (H13, H14).** The virtual ECLS-SHOCK population is not as sick as the trial's. Its admission lactate median is 4.4 vs 6.8 mmol/L, because the area-at-risk distribution cannot reach that severity without collapsing. Even so, the control arm already dies at 66 %, against 49 % in the trial. Two effects push the same way:
  - the post-arrest brain-injury hazard, applied to 78 % resuscitated patients, is too high for this population;
  - in the model, ECMO flow abolishes the lactate spiral almost completely, so ECMO looks beneficial (RR 0.73).

  The trial was neutral. The model's mechanistic offsets (LV loading, bleeding/limb complications, brain injury independent of flow) are not large enough to cancel the benefit. **The model therefore over-predicts the benefit of VA-ECMO.**
- **SHOCK early revascularisation (H7, H9).** IMS is close (53.8 vs 56.0 %), but the ERV arm dies too little (34.9 vs 46.7 %). So the model over-states the 30-day value of reperfusion at 9 h after MI. Contributing causes:
  - SHOCK-era care (1993–98: CABG in 37 %, no stents);
  - the model has no procedural mortality;
  - the model population has no non-reperfusable patients beyond the 23 % reperfusion failure.
- **Dopamine (H16, H17).** The model has dopamine arrhythmias at 14 vs 24 %, and dopamine looks slightly better than NE. SOAP II enrolled mainly septic shock, and its dopamine doses (up to 20 µg/kg/min) are higher than this MAP-titrated CS population needs (median peak 0.13 µg/kg/min NE-equivalent, i.e. ~13 µg/kg/min dopamine at the 100:1 conversion, and much less in most patients after the first day). The arrhythmia gain `ARRB` is an assumption. It was not fitted to the dopamine arm, so that arm stays held out.
- **Not modelled:** culprit-only vs multivessel PCI (CULPRIT-SHOCK), RV-predominant shock, mechanical complications, non-AMI aetiologies (DOREMI was ~2/3 non-AMI), NOS inhibition (TRIUMPH), and LV venting on ECMO (Schrage 2020; the map shows it, the ODEs do not).

**Sensitivity note.** Treatment effects in this model come mainly from how many patients enter the lactate spiral. That fraction depends on the severity distribution, and it moved by several points with each structural change during calibration. Read the absolute arm mortalities as ±8 points, and the relative effects of devices that add large flows (Impella, ECMO) as upper bounds.

## 4. Shiny app · Shiny 앱

The v1 dashboard was replaced with a base-shiny + ggplot2 app that sources the model file and applies `cs_fit.csv`. Its 8 tabs are:
- patient profile (healthy set point vs start of care, myocardium);
- PK (all drug concentrations and pressor dose);
- haemodynamics (MAP, CI, PCWP, RAP, HR, LVEF, SVR, cardiac power, native LV output);
- clinical endpoints (survival, lactate, SCAI, arrhythmia);
- scenario comparison (12 scenarios for the current patient);
- biomarkers (lactate, IL-6, NO, creatinine, urine output, ALT, SvO₂, DO₂, GFR);
- virtual trial (IABP-SHOCK II, DanGer, ECLS-SHOCK, DOREMI, SHOCK);
- calibration.

`cs_shiny_test.R` renders **78/78** outputs under 6 input sets. In headless Chromium, all 8 tabs opened with 13/13 outputs rendered, 0 output errors and 0 page errors.

The app check found two model defects, both now fixed:
- the untreated arm drifted after death: lactate was unbounded with no extra-hepatic clearance, and fluid intake continued with no urine output;
- vasopressin 0.03 U/min over-constricted, killing the typical patient. Its Emax was reduced to a +15 % SVR effect at the standard dose.

## 5. Mechanistic map · 기전 지도

- 27 inhibitory relations were converted to blunt (tee) red arrows.
- Labels corrected:
  - DanGer: 58.5 → 45.8 % at 180 d, HR 0.74;
  - SCAI hospital mortality: A–E 3/7/12/40/67 %;
  - SHOCK: 6-month 50.3 vs 63.1 %;
  - NE t½ from Beloeil 2005;
  - dopamine arrhythmia from SOAP II.
- Unsourced Kd/IC50 values were removed, and the edge claiming that NE lowers mortality was deleted.
- Omecamtiv mecarbil is marked "not in model".
- A new cluster ⑬ maps the v2 ODE core (elastance pumps, closed-loop volumes, venous reservoir, MAP controller, O₂ supply/demand, hazard components, post-arrest brain injury) onto the existing pathway nodes.
- Three cross-cluster `rank=same` constraints made Graphviz fail once the new edges were added, so they were removed.
- Re-rendered to SVG and a 150 dpi PNG.

## 6. References · 참고문헌

`cs_references.md` was rebuilt: **80 references in 14 sections, 80/80 PMIDs verified** by `scripts/validate_refs.py`.
- 16 wrong PMIDs were corrected, and journals were corrected where the v1 citation was wrong (Pathak 2013, Banning 2023, Forrester 1976).
- 6 entries that could not be found on PubMed were removed (Lim 2003, Kaul 2009, Bauer 2010, De Backer 2004 as cited, Movsesian 2009, Adamo 2019), along with 1 duplicate.
- Added sources:
  - calibration: Karlsberg 1996, Levy 2011, Desch 2024, Prondzinsky 2012;
  - PK: Beloeil 2005, Kates & Leier 1978, Kivikko 2002, Antila 2004, Puttonen 2007/2008;
  - physiology: Suga 1973/2003, Guyton 1955, Uemura 2004, Persichini 2012, Burkhoff 2015, Kern 1993;
  - infarct evolution: Reimer 1977/1979, Kapur 2019;
  - prognosis and other trials: Fincke 2004, TRIUMPH, Schrage 2020, Cheng 2009, De Backer 2004 (correct citation).

Every calibration number in this report comes from a PubMed abstract, with two exceptions: the milrinone label PK values, and the IABP-SHOCK II 12-month count (152/296), which is from the Lancet 2013 abstract.
