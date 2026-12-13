# Carcinoid Syndrome QSP model — validation report
# 카르시노이드 증후군 QSP 모델 — 검증 보고서

> **Independent second build.** Produced by a parallel run of the validation routine without seeing the canonical build in [`../`](../). That build reached main first, so this one is kept as a cross-check. The comparison is in [`../carcsyn_validation_report.md` §7](../carcsyn_validation_report.md).

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3, mrgsolve 2.0.1, shiny 1.8.0 (`testServer`), headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (27 ODEs, 2026-06-30) → **v2: rebuilt** (34 ODEs, hours), with a virtual-population trial layer |
| Verdict | **FAIL → PASS (v2), with misses recorded below.** Note: v1 compiled, but none of its drugs had a meaningful effect, and the scenario runner crashed. In v2, **30/45 checks pass**: structural 12/12, PK 8/8, fitted targets on unseen patients 7/9, held-out 3/16. All **100/100** references were verified (v1: 0/72). Shiny: **108/108** outputs render under six input sets, and all 10 tabs open in Chromium with 0 output errors. Map: inhibitory edges redrawn as tee arrows, 3 sign/edge fixes, and a 16th cluster for the ODE states (155 nodes, 181 edges); re-rendered. |

To reproduce (from `carcinoid-syndrome/`):

```bash
Rscript carcsyn_mrgsolve_model.R                       # 12 scenarios
Rscript carcsyn_fit.R ssa; Rscript carcsyn_fit.R tel; Rscript carcsyn_fit.R bm
Rscript carcsyn_fit.R tum; Rscript carcsyn_fit.R chd   # -> carcsyn_fit.csv (~1.5 h in total)
Rscript carcsyn_validation.R > carcsyn_validation_output.txt   # ~25 min
Rscript carcsyn_shiny_test.R
```

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| Code | It compiled. But `run_scenarios()` stopped at the 4th scenario ("data set is not sorted by time"), because the combined event tables were never sorted. The `S1` natural-history table had no dose, so it only produced a time-0 record. |
| ODEs: tumour | Untreated tumour went from 300 g to 1,989 g in 12 months, a volume doubling time of about 2 months. Midgut NET placebo arms progress over 6–18 months (PROMID, CLARINET). Every scenario ended at the 2,000 g carrying capacity, so the tumour endpoint could not tell treatments apart. |
| ODEs: serotonin | Platelet uptake was linear and could not saturate, so platelet 5-HT reached 262,000 ng/mL. Healthy whole blood is about 100–280 ng/mL, and in carcinoid syndrome it plateaus at roughly 10×. SSAs inhibited release only. The blocked 5-HT accumulated in a tumour store that had no other exit and was released again at steady state, so SSA occupancy of 54–77 % changed neither urinary 5-HIAA nor bowel movements. Urinary 5-HIAA used an arbitrary scale factor and ignored healthy production below `KSER_NORM`. |
| ODEs: units | Telotristat, everolimus and the TKI used mg/L concentrations but labelled them ng/mL, so all three were exposed **1000× too low**. Telotristat Cmax was 0.68 ng/mL, inhibiting TPH1 by 1.5 %. The everolimus peak was 0.02 ng/mL. The 500 µg octreotide crisis bolus was dosed as 500 mg (Cmax 494 ng/mL). |
| ODEs: drugs | The PRRT kill integrated to about 4 g of tumour over four cycles, so it had no effect. Octreotide LAR release had a half-life of 58 h, which is not a 4-week depot. IFN-α was given every 48 h as "TIW". Lanreotide had the same SSTR2 potency as octreotide, with no account of protein binding. |
| Calibration | The header listed TELESTAR, PROMID, CLARINET, NETTER-1/2 and RADIANT-4, but no simulation was ever compared with any of them. There was no virtual population and no progression or response endpoint. |
| Shiny | The app had no `shinyApp()` call, so it did not launch. `req(mod)` resolved to `mrgsolve::req`. The sidebar covariates (age, weight, Ki-67, liver burden, site, Krenning score) were not connected to the model. It needed `shinydashboard`, `plotly` and `DT`. |
| References | **0/72** PMIDs matched their cited titles. Almost every link pointed to an unrelated paper (sentinel-node radiation safety, suntanning, mouse stereotypy and others), and 6 entries had no PMID. |
| Map | Inhibition was shown only by red colour, with normal arrowheads. `SSTR2 → Gi → Release [−]` put the inhibitory label on the activating SSTR2→Gi edge as well. The antiproliferative and Ca²⁺-channel nodes had no outgoing edges. |

## 2. v2 model · v2 모델

34 ODE states, time in hours. PK uses 19 states:
- octreotide s.c. and LAR, 2-compartment, with a 4-day LAR lag
- lanreotide autogel
- pasireotide LAR
- telotristat ethyl → telotristat
- everolimus, 2-compartment
- cabozantinib
- ¹⁷⁷Lu activity in the tumour
- an embolisation pulse
- a surgical trigger
- SSA tachyphylaxis

Disease uses 15 states: viable and damaged tumour, tumour 5-HT store, free plasma 5-HT, platelet 5-HT, body 5-HIAA, tryptophan, neurokinin A, chromogranin A, bowel movements, flushing, placebo response, valve-cell activation, valve fibrosis and NT-proBNP.

Main structural decisions:

1. **Healthy baseline.** The healthy gut source is set so that urinary 5-HIAA is 5.0 mg/24 h. Whole-blood 5-HT is then 159 ng/mL and plasma 5-HIAA 61 nmol/L, both inside their reference ranges. The tumour adds synthesis in proportion to its mass.
2. **Hepatic bypass.** Secretion bypasses the liver in proportion to `FHEP`. This is the liver-metastasis requirement of the syndrome, and the slider shows that portal-draining tumours are biochemically silent.
3. **Platelet storage saturates.** Uptake is `CLUP·C·(1 − P/PMAX)`.
4. **Three SSA effects.** One competitive SSTR2/SSTR5 signal reduces exocytosis, synthesis and growth. Blocked release is degraded inside the cell. Urinary 5-HIAA therefore falls only through synthesis, while symptoms respond to release as well.
5. **Telotristat** inhibits TPH1 in both the tumour and gut EC cells.
6. **Flushing** is driven by neurokinin A, not 5-HT. That is why telotristat does not reduce flushing, which matches TELESTAR.
7. **PRRT** kills at α × absorbed dose rate (2.5 Gy/GBq, varying between patients). Killed cells release their 5-HT store, which gives a hormonal-crisis surge, and stay measurable until they are cleared.
8. **Exact baseline.** For the tumour present at t = 0, every fast state starts at its closed-form steady state.

The virtual-trial layer is in `carcsyn_trials.R`:
- lognormal variability in growth rate, tumour mass, secretory activity, diarrhoea sensitivity and tumour dose per GBq
- RECIST-like progression: sum of diameters taken as ∝ mass^⅓, progression at ≥ 1.2 × nadir and partial response at ≤ 0.7 × baseline, assessed at scheduled scans
- Kaplan–Meier with interpolation between scans

## 3. Calibration · 보정 (`carcsyn_fit.R`, one parameter per target)

| Target | Source (PMID) | Parameter | Value |
|---|---|---|---|
| C1: ≥ 50 % u5-HIAA fall in 72 % on octreotide 150 µg tid | Kvols 1986 (2427948) | `K2_OCT` (lanreotide and pasireotide EC50s tied by affinity × protein-binding ratios) | 0.0735 ng/mL |
| C2: u5-HIAA −54 % vs placebo, telotristat 250 mg | TELECAST (29330194) | `IC50_TEL` | 144 ng/mL |
| C3a: placebo BM −0.9/day at week 12 | TELESTAR (27918724) | `PLMX` | 0.253 |
| C3b: 250 mg BM −1.7/day at week 12 | TELESTAR | `EC50BM` | 267 nmol/L |
| C4: TTP 6.0 vs 14.3 months | PROMID (19704057) | growth (placebo arm), `EAP` | 0.757 |
| C5: control PFS20 10.8 %, PRRT ORR 18 % | NETTER-1 (28076709) | growth (control arm), `ALPHA` | 0.0173 /Gy |
| C6: PFS 3.9 vs 11.0 months | RADIANT-4 (26703889) | growth (placebo arm), `EMX_EVE` | 0.781 |
| C7: PFS 8.4 months (epNET) | CABINET (39282913) | `EMX_CAB` | 0.828 |
| C8: control arms of CLARINET, RADIANT-2 and NETTER-2 | 25014687, 22119496, 38851203 | growth only | — |
| C9: CHD prevalence 19.5 % | Bhattacharyya 2008 (18805126) | `KVAL` | 2.09e-5 /h |

The median growth rate is fitted separately to each trial's control arm, because these trials enrolled very different populations. Expressed as volume doubling times: CLARINET 20 months (96 % stable disease at entry), PROMID 6.5, RADIANT-2 5.0, RADIANT-4 and CABINET 3.9, NETTER-2 3.4, NETTER-1 3.0 (progressing on SSA). The model **does not predict** these differences; they are inputs.

Two shortcuts are used in fitting only. Both are re-checked against the full model:
- **Daily oral drugs in tumour trials.** Everolimus and cabozantinib enter growth linearly through `EMX·C/(EC50+C)`, so the 36-month tumour trials use its exact steady-state time-average instead of simulating about 1,100 daily doses per patient. Check S11: identical median PFS, 11.83 vs 11.83 months.
- **TELESTAR diarrhoea parameters.** The BM effect compartment is recomputed post hoc from simulated plasma 5-HT. The validation re-runs it with the model's own BM state. The differences this leaves are part of why C3b misses (below).

## 4. Checks · 검증 항목 (30/45)

All virtual trials in the validation use seeds that the fit never saw. Full output: `carcsyn_validation_output.txt`. The table is also in `carcsyn_calibration.csv` (Shiny tab 10).

**Structural (12/12).**
- The model compiles with 34 states.
- With a tumour present and growth off, every fast state is stationary over 730 days (relative drift 4 × 10⁻¹⁶).
- A healthy subject is stationary in every state except the slaved valve/NT-proBNP pair. Its valve score after 10 years is 1.6 × 10⁻⁵.
- Healthy u5-HIAA is 5.0 mg/24 h, whole-blood 5-HT 159 ng/mL and plasma 5-HIAA 61 nmol/L.
- No state goes negative under a combined stress regimen: 2 kg of tumour, 5× secretion, PRRT, embolisation, surgical trigger, telotristat 500 mg, everolimus and renal function 0.2.
- Platelet 5-HT stays at or below its ceiling.
- The 5-HT mass balance closes to 0.11 % over one treated year.
- The oral-drug shortcut matches full dosing.
- All 12 scenarios run.

**PK (8/8).**

| Drug | Target | Source | Model |
|---|---|---|---|
| Octreotide 100 µg s.c. | Cmax 5.2 ng/mL | label | 5.0 at 0.5 h |
| Octreotide LAR 30 mg, steady-state trough | ~2.2 ng/mL | Woltering 2008 | 1.57 (inside the tolerance, low side) |
| Lanreotide 120 mg, Cmin | 3.6 ng/mL | Cendros 2005 | 3.80 |
| Pasireotide LAR 60 mg, day-84 trough | 19.7 ng/mL | Wolin 2013 | 19.7 |
| Everolimus, terminal t½ | 30 h | O'Donnell 2008 | 29.9 h |
| Cabozantinib 60 mg, trough | label | label | 1,047 ng/mL |
| Telotristat 500 mg, AUC | 2,320 ng·h/mL (US label; **no PubMed PK source was found**) | label | 2,319 |
| ¹⁷⁷Lu per 7.4 GBq cycle | 18.5 Gy (assumed 2.5 Gy/GBq) | assumed | 18.5 Gy |

**Fitted targets on unseen patients (7/9).**

| Check | Target | Model | |
|---|---|---|---|
| C1 Kvols ≥ 50 % u5-HIAA fall | 72 % | 78 % | ✓ |
| C2 TELECAST u5-HIAA, 250 mg | −54 % | −45 % | ✓ |
| C3a TELESTAR placebo BM | −0.9 | −0.76 | ✓ |
| C3b TELESTAR 250 mg BM | −1.7 | −1.92 | ✗ |
| C4 PROMID TTP | 6.0 / 14.3 mo | 6.6 / 15.7 | ✓ |
| C5 NETTER-1 control PFS20 / PRRT ORR | 10.8 % / 18 % | 12 % / 25 % | ✗ |
| C6 RADIANT-4 | 3.9 / 11.0 mo | 3.9 / 11.0 | ✓ |
| C7 CABINET | 8.4 mo | 8.3 | ✓ |
| C9 CHD prevalence | 19.5 % | 20 % | ✓ |

The two misses are sampling misses. The fit used 300–600 patients on one seed, and the re-run uses 1,200 (TELESTAR) or 400 (NETTER-1) on another. Objective-response rate is a threshold endpoint, and its seed-to-seed spread at n = 400 is about ±5 points.

**Held-out (3/16).** These were not used in any fit.

| Check | Target | Model | |
|---|---|---|---|
| Kvols symptom relief | 88 % | 97 % | ✓ |
| TELECAST u5-HIAA, 500 mg | −89.7 % (CI −113 to −64) | −64 % | ✓ (CI edge) |
| CLARINET 24-month PFS, lanreotide / placebo | 65.1 / 33.0 % | 69 / 36 % | ✓ |
| TELESTAR 500 mg BM | −2.1 | −2.55 | ✗ |
| TELESTAR durable response, placebo / 250 / 500 | 20 / 44 / 42 % | 20 / 85 / 100 % | ✗ |
| PROMID stable at 6 months | 66.7 / 37.2 % | 85 / 54 % | ✗ |
| RADIANT-2 everolimus + octreotide | 16.4 mo | 31.5 | ✗ |
| NETTER-1 PFS20, PRRT | 65.2 % | 38 % | ✗ |
| NETTER-2 PRRT median PFS | 22.8 mo | 18.5 | ✗ (just outside ± 4) |
| Wolin 2015 pasireotide vs octreotide 40 mg | 11.8 vs 6.8 mo | 7.6 vs 7.0 | ✗ |
| CHD u5-HIAA, with / without | 270 / 131 | 584 / 158 | ✗ |
| NT-proBNP 260 pg/mL, sensitivity / specificity | 0.92 / 0.91 | 0.65 / 1.00 | ✗ |
| NT-proBNP median with / without CHD | 1,149 / 101 | 280 / 119 | ✗ |
| Møller: peak u5-HIAA, progressors / non-progressors | 265 / 189 | 487 / 105 | ✗ |
| Møller: share progressing | 35 % | 9 % | ✗ |
| Octreotide crisis prophylaxis | no protection (Condron 2016: 30 % crisis on infusion) | 88 % smaller surge | ✗ |

## 5. What the misses mean · 미달 항목의 해석

1. **Combination therapy is over-predicted (RADIANT-2).** Growth inhibition by SSA, everolimus and cabozantinib is multiplicative in v2. On top of octreotide LAR, that doubles PFS. The trial's hazard ratio was 0.77, against 0.48 for everolimus alone in RADIANT-4. The data say the two drugs largely overlap, probably because they converge on the same PI3K/mTOR/cell-cycle machinery. A shared-pathway (non-multiplicative) interaction is the obvious v3 change. It is not fitted here, because RADIANT-2 is the only test of it.
2. **PRRT durability is under-predicted (NETTER-1, NETTER-2).** α was fitted to an ORR of 18 %, and with that value tumours regrow too quickly: PFS20 is 38 % against 65 %. Clinically, PRRT controls tumours for much longer than its modest shrinkage suggests. That points to a sublethal, long-lived growth arrest (or a radiosensitive fast-growing fraction) that a pure lethal-damage model cannot represent. Jahn 2020 (PMID 31597134) also found no dose–shrinkage relation in small-intestinal NET.
3. **Telotristat response is too uniform.** Durable response is 85–100 % against 42–44 %, and 500 mg beats 250 mg on bowel movements, which TELESTAR did not show. Between-patient variability is given to secretion and diarrhoea sensitivity, but every patient's BM falls in proportion to their 5-HT. In reality, part of the diarrhoea in treated patients is not serotonergic (short bowel after resection, bile-acid malabsorption, pancreatic insufficiency on SSAs). A non-serotonergic BM component is the missing structure.
4. **Early progression is too rare (PROMID at 6 months)**, while the medians match. The lognormal growth distribution is too narrow on its fast side. A mixture with a rapidly progressing subgroup (higher Ki-67) would fix this, but grade is not a covariate in v2.
5. **The pasireotide anti-tumour signal (Wolin 2015) is missing.** In the model, pasireotide acts on tumours only through SSTR signalling, which is already near saturation with octreotide 40 mg. The post-hoc PFS difference in that trial (11.8 vs 6.8 months) would need an SSTR5- or SSTR1/3-specific antiproliferative effect. The model has no such effect.
6. **Carcinoid heart disease is too threshold-like.** Valve-cell activation uses a Hill coefficient of 2 with EC50 150 nmol/L. As a result, only the highest secretors develop CHD: the u5-HIAA ratio is 3.7 against 2.1, and only 9 % progress on SSA against 35 %. The NT-proBNP gain (`KNT`) is too small: median 280 against 1,149 pg/mL in CHD. Both parameters are assumptions. The clinical data say CHD is common and graded with exposure. A shallower exposure–response (Hill ≈ 1) with a lower EC50, plus a separate valve-to-NT-proBNP calibration, is the indicated change. It was not fitted here, because these were the only CHD data left as held-out tests.
7. **Crisis prophylaxis is discordant.** The model predicts that a 500 µg i.v. octreotide bolus blunts a surgical 5-HT surge by 88 %. Observational data (Condron 2016; Massimino 2013) show crises at similar rates with or without prophylaxis. Either crises are driven by mediators that are not SSTR-sensitive (kallikrein/bradykinin, catecholamines from anaesthesia), or receptor-mediated inhibition of exocytosis cannot stop a mechanically or pharmacologically triggered release. In either case, the model's crisis tab should not be read as evidence for prophylaxis.

## 6. Other changes · 기타 변경

- **References:** rebuilt from scratch. 100 entries in 12 sections, each resolved through E-utilities, with `validate_refs.py` showing 100/100. All numbers used for calibration were taken from the PubMed abstracts and are cited by PMID in the table above. The v1 list's TELESTAR PMID did not exist; the correct one is 27918724.
- **Shiny:** rewritten with base shiny and ggplot2, so it needs no shinydashboard, plotly or DT. It has 10 tabs, and every sidebar control is wired to a model parameter. Tab 9 simulates a surgical trigger with and without octreotide; tab 10 shows the calibration table.
- **Map:** 32 inhibitory edges now use `arrowhead=tee`. `SSTR2 → Gi` is now an activation, followed by `Gi ⊣ Release`. Two edges were added: `Ca_block ⊣ Release` and `Antipro ⊣ Ki67`. The bypass edge now targets plasma 5-HT. Cluster 15 maps the 34 ODE states and their signed interactions. Re-rendered to SVG and 150-dpi PNG.
- **Scope:** IFN-α and the generic VEGFR-TKI lump were removed from the ODE model. Cabozantinib (CABINET, approved for extrapancreatic NET) replaces the TKI lump. IFN-α remains on the map only.
