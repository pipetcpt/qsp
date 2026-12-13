# Bipolar disorder QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1.0 (22 "ODEs", never compiled) → **v2.0** (28 ODE states, rebuilt) |
| Verdict | **FAIL → PASS (v2)**. **58/68 checks** pass: structural 9/9, PK 14/14, fitted 11/11, held-out 20/30, falsifier 4/4. References **62/62** verified (v1: 21/46). Shiny **68/68** renders under 4 input sets; 8/8 tabs open in Chromium with no output errors. Map re-rendered (205 nodes, 13 clusters). |

---

## 1. v1 as found

| Area | Finding |
|------|---------|
| Code | `mcode()` failed: 10 compartments listed in `$CAPTURE`. After that was removed, the build failed again on `SOLVERTIME` used in `$MAIN`. **No number in the v1 directory came from a working model.** |
| Initial conditions | `YMRS_score` and `MADRS_score` were never initialised. Every scenario started at 0, so every arm reported "response" and "remission" (patched run: day-21 YMRS 0.0 on lithium, day-56 MADRS 0.0 on quetiapine). |
| Steady state | Patched and started at YMRS 25 / MADRS 30 with no drug: MADRS reached **345 in one week and 127,668 by week 12** (scale maximum 60), and GAF fell to 0.3. Untreated YMRS fell from 25 to 4.7 in one week. |
| Pharmacology | `GSK_total_inh = 1 − (1 − (1 − I_Li)(1 − I_VPA))` reduces to 1 when no drug is present, so **GSK-3β was 95 % inhibited (capped) without any drug**. Quetiapine applied the 9 % absolute bioavailability to an apparent-clearance model and divided the volume by 1000, giving a **peak of 0.04 ng/mL after 300 mg** (real: a few hundred). The Li+QTP "synergy" was a hard-coded 4-point bonus switched on by threshold flags. |
| Units | Hour PK and hour PD rates, but disease and "natural improvement" rates had no traceable source. |
| Shiny | Carried its own copy of a different model ("no external mrgsolve dep"), so the dashboard and the R file disagreed by construction. |
| References | 21/46 PMIDs correct. 13 pointed to unrelated papers that had a correct neighbouring PMID (e.g. Castrén 2010 cited as 20186710 instead of 20186711). 10 were wrong with no recoverable record (e.g. "Lithium pharmacokinetics: current status" → a renal hypertension case series). 2 were off-topic schizophrenia papers. None of the calibration trials the code claimed (BOLDER, EMBOLDEN, Bowden 2005, BALANCE, Geddes 2004, Goodwin 2004) carried a working citation except EMBOLDEN I and BALANCE. |
| Map | Lithium drawn as **lowering TSH** (it raises it). "Weight gain → CK" edge with no basis. No PKC/MARCKS target for lithium or valproate, no renal clearance, and no VPA→LTG interaction. |

## 2. v2 design

The structural decisions are listed in the header of `bd_mrgsolve_model.R`. The main points:

1. **True euthymic fixed point.** Every mediator relaxes to `(1 + a·episode)·(drug term)`, which equals 1 with no episode and no drug. S1/S2: the drift over 2 years is exactly 0.
2. **Episodes as decaying processes** (EPIM, EPID), so the untreated course is the natural history. The decay rates are fitted to placebo arms, and Solomon 2010 durations are then reproduced as a held-out check (mania 11.3 weeks to YMRS ≤ 12; depression 1.39× longer).
3. **Drug actions at their targets.** Lithium acts on PKC/MARCKS, GSK-3β, IL-6 and the circadian period. Valproate (unbound) acts on PKC/MARCKS, GSK-3β and HDAC→BDNF. Quetiapine acts on D2 (Kapur 2000 peak/trough occupancy, both reproduced). Norquetiapine acts on NET. Lamotrigine acts on glutamate release. There are no per-drug "YMRS Emax" terms: every drug reaches the scales through the same two drives.
4. **Recurrence as hazards** computed from the same mediator states. This lets one structure give both acute-trial and maintenance-trial readouts.
5. **PK rebuilt from sources**:
   - Lithium t½ 29.7 h; 900 mg/d gives a 0.53 mmol/L trough; CrCl 40 → 1.97 (toxic).
   - Valproate: 1000 mg/d → 64 µg/mL trough; 1500/1000 ratio 1.20; free fraction 10.7 % at 100 µg/mL.
   - Quetiapine t½ 6.0 h; lamotrigine t½ 32.6 h, with Css ×1.95 when valproate is added.

Eleven parameters were fitted, each to one published number (C1–C11). Everything else is either from a PK source or flagged as an assumption in `$PARAM`.

## 3. Misses (10/68), recorded rather than tuned away

| ID | Model | Trial | Interpretation |
|----|------:|------:|----------------|
| H1 | −1.5 | −4.9 | Placebo YMRS change at day 7. The trial's early non-specific improvement (admission, rescue benzodiazepines) is not modelled. |
| H3 / H4 | −26.4 / −20.8 | −20.3 / −9.0 | Day 84 of the Bowden 2005 extension, analysed by LOCF with 64 % placebo and 33 % quetiapine dropout. The model gives completer-like trajectories. |
| H5 | −6.6 | −3.8 | Quetiapine added to lithium in mania. The multiplicative manic drive makes the combination slightly over-additive. |
| H6 | −2.3 | −0.3 to −0.7 | Quetiapine 600 vs 300 mg in depression. NET occupancy keeps rising between the doses. Gefvert 2001 shows 5-HT2A occupancy also rises (57 → 74 % from 450 to 750 mg), so no single measured receptor explains the flat clinical dose response. Left as an open question. |
| H14m, H15m | 0.63 | 0.30 / 0.29 | **Mania prophylaxis by quetiapine is under-predicted.** The D2 gain fitted to acute mania (g = 0.34) gives a weak maintenance effect. |
| H15a, H16a, H16m | 0.38 / 0.69 / 0.62 | 0.29 / 0.46 / 0.37 | Trial 144 is a randomised-withdrawal design. Its placebo arm stopped quetiapine abruptly, and lithium also beat its non-enriched estimate (Geddes 2004: 0.62 for mania). The within-trial ratios, where this design effect cancels, all pass (H22a/m/d). |

## 4. Other checks

- **Shiny**: 17 outputs × 4 input sets, all rendered (68/68). The 4 sets were mania on lithium; depression on lithium + quetiapine; euthymic at CrCl 40 on lithium + valproate + lamotrigine for 365 days; and an extreme set (all four drugs at maximum, CrCl 20, intensity 1.3, 14 days). The app was then launched on port 7790 and all 8 tabs opened in headless Chromium: 0 `.shiny-output-error` elements, and the only console message was a favicon 404.
- **References**: rebuilt from PubMed records, 62 entries in 15 sections. Each entry is annotated with the model element or check it supports. `scripts/validate_refs.py`: 62/62 OK.
- **Map**:
  - Fixed: lithium→TSH sign, and the spurious weight→CK edge.
  - Added cluster 13, which mirrors the ODE terms (14 nodes are new or re-linked).
  - Aripiprazole marked "map only".
  - Re-rendered to SVG and 150 dpi PNG.

## 5. Reproduce

```bash
cd bipolar-disorder
Rscript bd_mrgsolve_model.R                          # console summary
Rscript bd_validation.R > bd_validation_output.txt   # 68 checks -> bd_calibration.csv
LANG=C.UTF-8 Rscript -e 'shiny::runApp("bd_shiny_app.R")'
python3 ../scripts/validate_refs.py bd_references.md
```
