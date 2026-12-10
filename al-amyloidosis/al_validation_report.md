# AL amyloidosis QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-10 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026, "20 ODE compartments, 7 scenarios") → **v2.0** (this validation, 25 ODE states, days) |
| Verdict | **v1: fail.** It did not compile. Patched to run, its untreated dFLC rose from 150 to 11,000 mg/L in a year and every treatment raised dFLC fivefold. 36 of 50 references were wrong or fabricated. **v2 passes with recorded misses:** 33 of 36 calibration targets fall within range; §5 lists the 3 misses. |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | v1 compiled as shipped, then patched step by step to run. v2 runs with `Rscript al_mrgsolve_model.R` (~25 s): typical-patient table for 8 scenarios, 36-target calibration, `al_calibration.csv`. | v1: build failure. v2: runs end to end. |
| ODEs | Units checked (days; mg, mg/L, ng/mL; relative organ loads). Fixed points tested: the cured state (no clone, no amyloid) for 1 year, and the untreated clone with renal decline switched off for 26 weeks. Mass balance of the daratumumab and small-molecule PK checked against dose and AUC. | Drift 0 in both fixed points. |
| Calibration | 36 targets: structural (2), natural history (2), PK/PD (8), ANDROMEDA virtual trial (14 at the primary analysis, 2 at the final analysis; 300 patients per arm), other regimens (5), survival by stage (3). Responses are judged by the consensus criteria on noisy simulated FLC, NT-proBNP and proteinuria, with confirmation at the next visit. | 33/36 within range |
| Shiny | 16 outputs forced in `shiny::testServer` under 7 input sets (112 renders), plus the virtual-trial button. Then the app was launched in headless Chromium, all 9 tabs were opened, and a 60-patient virtual trial was run. | 102 renders ok + 10 intended `validate()` messages ("no daratumumab in this regimen" etc.); 0 visible `shiny-output-error`; 0 page errors |
| Map | Checked for direction, inhibition semantics, numeric labels, definitions and consistency with the ODEs. Then corrected, extended and re-rendered to SVG and 150 dpi PNG. | §2, §6 |
| References | `python3 scripts/validate_refs.py al-amyloidosis/al_references.md` | v1 14/50 correct → v2 **71/71** |

## 2. Defects found in v1

### Code
1. **It did not compile.** All 20 compartments were declared in both `$CMT` and `$INIT` ("Duplicated model names"), and five compartments (`NTproBNP`, `TnT`, `eGFR`, `PC`, `NK_CMT`) were listed in `$CAPTURE`.
2. **The daratumumab scenarios crashed** once it compiled: doses used `rate = -2` (modelled duration) but the model defined no duration ("D_CMT must be positive").
3. **The "CYP2C19 poor metaboliser" scenario was identical to Dara-CyBorD.** It lowered `CL_BTZ`, which no equation used. Bortezomib elimination used `kel_BTZ` instead.
4. **Many parameters were unused or mislabelled.** Examples: `CL_BTZ`, `V1_BTZ`, `BW`, `WT_expon`, `Rss`, `NK_base` and `kFLC_prod` "(1/day * mg/L)". `ksyn_R` was hard-coded rather than derived.
5. **The Shiny app was a separate model.** It was a hand-written daily Euler loop in plain R, with its own parameter values, and needed `shinydashboard`, `plotly` and `DT`. It did not run the mrgsolve model, so nothing shown in the app had been checked.

### ODEs and units (v1 patched to compile and run)
6. **Hours and days were mixed in one system.** The time grid was in days. Bortezomib, cyclophosphamide, dexamethasone and melphalan rate constants were per hour (for example `ka_CY = 1.2 /h`, `CL/V`), so every small molecule was cleared 24 times too slowly. Daratumumab used mL/day/kg with V1 56 mL/kg: CL 3.1 mL/d/kg ÷ V1 gives t½ ≈ 12.5 d.
7. **Doses were entered as concentrations, with the wrong molar arithmetic.** Bortezomib 2.2 mg went into a 498 L "plasma" as 7 nM. Cyclophosphamide mg then had F/V applied again inside the ODE. The dexamethasone dose was converted to nM before it entered a mg depot.
8. **There was no steady state; the untreated disease exploded.** With no treatment, dFLC rose from 150 to 5,506 mg/L at 6 months and 11,056 mg/L at 1 year. The FLC elimination constant was 0.0013/d (t½ 520 d instead of hours). NT-proBNP reached 470 million ng/L, cTnT 141 ng/mL and cardiac amyloid 1,475× baseline. eGFR fell from 35 to 0 by day 90 and then went negative.
9. **Treatment made the disease worse.** In every arm dFLC rose. CyBorD and Dara-CyBorD ended at about 800 mg/L, five times baseline, even though the clone was killed to 10⁻⁴. FLC production was `kFLC_prod * PC * FLC_base` (0.2/d × 150), which needs 150× more clearance than the model had.
10. **Daratumumab added almost nothing.** The Dara-CyBorD clone was 3.6 × 10⁻⁴ of baseline at day 180, against 3.8 × 10⁻⁴ for CyBorD. Its Emax EC50 was 0.15 µg/mL against concentrations of 60–400 µg/mL, so it was saturated at every dose. Its effect was multiplied by an NK pool that daratumumab itself depleted.
11. **The response flags did not match the consensus criteria.** "CR" was defined as dFLC < 40 mg/L, which is VGPR. The cardiac flag ignored the ≥300 ng/L rule. The Mayo 2012 stage added an eGFR < 50 risk factor that is not part of the Mayo 2012 score.
12. **Calibration claims were not outputs.** The header and notes quoted ANDROMEDA, MDex and CyBorD response rates, but the script compared nothing with them. It simulated one deterministic patient, so a response *rate* could not be computed at all.

### References (v1: 50 entries)
13. **14 were correct, 36 were not.** Several PMIDs pointed to unrelated papers: "Daratumumab TMDD model (Lin 2017)" → a primary-care teaching paper; "IMWG guidelines (Dispenzieri 2015)" → a *C. elegans* genome paper; "Daratumumab in AL: a call to action" → a hypouricaemia paper. Five citations are fabricated and have no PubMed record (Lin 2017, Maas 2022, Hwa 2018, Shen 2021, Milani 2020). ANDROMEDA was cited as *Lancet* 2021;397:1541; it is *N Engl J Med* 2021;385:46–58. The daratumumab phase 2 study in relapsed AL was attributed to "Gertz 2020"; it is Roussel 2020.

### Map
14. **The definitions and numbers were wrong.**
    - CR was labelled "dFLC < 40 mg/L".
    - The Mayo 2012 stage labels gave median OS "> ~10 y / ~6 y / ~4 y / ~1 y". The published values are 94, 40, 14 and 5.8 months.
    - Stage IV was "3–4 risk factors", with eGFR as a fourth Mayo factor.
    - Daratumumab was drawn as "16 mg/kg IV" with "Vd central ~56 mL/kg". ANDROMEDA used 1,800 mg SC.
    - Bortezomib was "t½ ~9–15 h".
    - The infusion-reaction rate (~48 %) was the IV figure, not the SC one used in ANDROMEDA.
    - "~60 % ↓ mortality with CR" had no source.
15. **The rendering and semantics were broken.** `6MWT` is not a valid DOT identifier, so Graphviz split it into the nodes "6" and "MWT" (2 warnings). These edges had the wrong arrowhead:
    - glomerular amyloid → eGFR and tubular injury → eGFR were drawn as activations
    - cardiac death → OS used an `inv` arrowhead

    The map also had an `ECOG_PS → ECOG_PS` self-loop. The AL clone was drawn as passing through smouldering myeloma. There was no link to the ODE model.

## 3. The v2 model (25 ODE states, days)

- **Daratumumab** (DSC, DC, DP).
  - Dosing: SC 1,800 mg (F 0.69, ka 0.25/d) on the ANDROMEDA schedule (weekly in cycles 1–2, every 2 weeks in cycles 3–6, then every 4 weeks to 24 cycles), or IV 16 mg/kg.
  - Disposition: two compartments (CL 0.171 L/d, V1 4.7 L, V2 4.4 L, Q 0.833 L/d) plus Michaelis–Menten target-mediated elimination (Vmax 60 mg/d, Km 25 mg/L). The target sink shrinks as CD38+ NK cells are depleted, so clearance falls and exposure accumulates over the first cycles. This mirrors the time-dependent clearance in the published population PK (Yan 2018).
  - Result: Ctrough before C3D1 is 585 µg/mL (COLUMBA 593).
- **Bortezomib** (BSC, BC, PI).
  - SC depot → plasma (CL 362 L/d, V 75 L), giving Cmax 22 ng/mL and AUC 155 ng·h/mL. These values are from the full text of Moreau 2011; the abstract does not report them.
  - Blood 20S inhibition: on-rate 0.26 mL/ng/d, recovery 0.9/d. Peak 63 %, 7.6 % left at 72 h (Reece 2011: 70–84 % at higher IV doses).
  - The long terminal phase seen after repeated doses is not modelled.
- **Cyclophosphamide, dexamethasone, melphalan.** One compartment each with oral absorption.
  - t½: CY 5.4 h, dex 3.5 h (Bashir 2020: ~4 h), melphalan 1.5 h (F 0.60; Alberts 1979).
  - HDM is given IV as 2 × 100 mg/m².
- **Clone** (PCS, PCR).
  - The clone sits at a logistic plateau (regrowth 0.0025/d), so the untreated clone is a true steady state.
  - Chemo kill hazards: bortezomib 0.509 × PI; CY 0.339 × Emax (EC50 5 mg/L); dex 0.254 × Emax (EC50 150 ng/mL); melphalan 8 × C (mg/L), which makes it AUC-driven. All are scaled by an individual sensitivity.
  - The tolerant fraction PCR is killed at 2.4 % of that potency by bortezomib, CY and dex, and at 35 % by melphalan, an alkylator that does not depend on the cell cycle.
  - Daratumumab kills both fractions: 0.30 × Emax (EC50 60 mg/L) × clonal CD38 × (0.7 + 0.3 × NK).
- **CD38 and NK.**
  - Daratumumab removes CD38 from the clone at 0.40/d. CD38 returns at 0.008/d (t½ ~3 months; Nijhof 2016).
  - The result is the observed pattern: a fast early response (median time to ≥PR 1 week, Roussel 2020), then a slower tail.
  - NK cells fall to 22 % of baseline by week 4 (Casneuf 2017).
- **Light chains** (IFLC, TOX).
  - Involved FLC is cleared non-renally (0.35/d) and renally (3.0/d × eGFR/100): t½ 5 h with normal kidneys, 38 h at eGFR 3.
  - dFLC = involved − uninvolved. A 5 mg/L polyclonal excess remains with no clone, so the CR surrogate (dFLC < 10) needs a near-complete clonal response (Milani 2017).
  - Renal decline raises clonal FLC by slowing its clearance.
  - The organ-injury drive is a saturating function of clonal light chain (EC50 = 0.159 of the diagnostic level, Hill 1.5). It is 1 at diagnosis, so partial responses relieve organs little and deep responses relieve them strongly. This reproduces the 1.9–2.2-fold organ-response gap between the ANDROMEDA arms with a 1.6-fold gap in ≥VGPR.
  - TOX is circulating light-chain proteotoxic stress. It relaxes to the drive at 0.0267/d (t½ 26 d).
- **Organs.**
  - Cardiac and renal amyloid load: deposition proportional to the drive, removal t½ 2 y (heart) and 1 y (kidney). Untreated net growth is 35 %/y. These rates are assumptions.
  - Cardiac dysfunction = ACARD × (1 − 0.405 + 0.405 × TOX). NT-proBNP and cTnT follow it; NT-proBNP clearance is 60 % renal.
  - Proteinuria follows AREN × (1 − 0.568 + 0.568 × TOX) with t½ 43 d.
  - Nephrons are lost in nephrotic patients in proportion to renal dysfunction.
- **Survival.** Hazard = 5.2 × 10⁻⁴ × (NT-proBNP/1000)^1.07 + background 5 × 10⁻⁵ per day. Fitted to the Mayo 2012 stage I and IV medians; the stage IIIb median is predicted.
- **Virtual population** (ANDROMEDA-like, IIIb excluded):
  - dFLC log-normal, median 190 mg/L
  - cardiac involvement 71 % (NT-proBNP median 2,500 ng/L); renal involvement 59 % (proteinuria median 5 g/d, eGFR median 60)
  - tolerant fraction log-normal, median 0.309 (SD 1.91 on the log scale)
  - chemo sensitivity SD 0.8; daratumumab sensitivity SD 1.26
- **Response engine.** Consensus criteria (Palladini 2012; Comenzo 2012):
  - Hematologic: PR is a dFLC fall > 50 %, VGPR dFLC < 40, CR (surrogate) dFLC < 10. Each needs confirmation at the next visit.
  - Organ, at 6 months: cardiac is an NT-proBNP fall ≥ 30 % and ≥ 300 ng/L from ≥ 650; renal is a proteinuria fall ≥ 30 % or to < 0.5 g/d without an eGFR loss ≥ 25 %.
  - Assay and biological noise: CV 15 % (FLC), 25 % (NT-proBNP), 20 % (proteinuria).
  - Visits weekly for 8 weeks, then every 4 weeks.
- **Fitting.** Two Nelder–Mead fits on 200–300 virtual patients:
  - Hematologic fit, 7 parameters, to the 6 ANDROMEDA response rates and 4 response times.
  - Organ fit, 5 parameters, to the 4 organ-response rates.
  - Then a manual adjustment of the daratumumab burst (K_DARA, K_C38D, K_C38R) and melphalan potency against the monotherapy, MDex and HDM targets, which were held out of the formal fits.

### Scenarios (typical stage III patient: dFLC 190 mg/L, NT-proBNP 2,500 ng/L, cTnT 0.035, proteinuria 5 g/d, eGFR 60)

| Scenario | dFLC day 28 | dFLC day 182 | NT-proBNP day 182 | Proteinuria day 182 | eGFR 1 y | Survival 1 y (%) |
|---|---|---|---|---|---|---|
| Untreated (natural history) | 192 | 203 | 3,029 | 5.52 | 50.8 | 52.7 |
| CyBorD × 6 cycles (ANDROMEDA control) | 34.3 | 25.6 | 1,930 | 3.35 | 54.5 | 65.1 |
| Dara SC + CyBorD (ANDROMEDA) | 23.7 | 12.3 | 1,575 | 2.71 | 55.9 | 70.4 |
| Daratumumab IV monotherapy (relapsed AL; chemo sensitivity 0.5, tolerant fraction 0.3) | 103 | 61.1 | 2,668 | 4.89 | 52.2 | 57.3 |
| Melphalan–dexamethasone × 9 (MDex) | 109 | 19.0 | 1,987 | 3.80 | 54.4 | 64.9 |
| HDM 200 mg/m² + ASCT (eligible patient: NT-proBNP 600, eGFR 80) | 16.6 | 22.2 | 443 | 2.83 | 73.8 | 90.3 |
| Bortezomib–dexamethasone × 6 | 40.7 | 27.2 | 1,972 | 3.44 | 54.3 | 64.5 |
| Dara SC + CyBorD, stage IIIb (NT-proBNP 12,000) | 23.7 | 12.3 | 7,405 | 2.71 | 55.9 | 17.1 |

The typical patient has a tolerant fraction of 0.11, below the population median of 0.31. It therefore reaches VGPR with CyBorD and approaches CR with Dara-CyBorD.

## 4. Calibration (al_calibration.csv)

`use`: cal = fitted to this target, pred = not fitted (prediction), lit = literature-fixed parameter check, assumption = design choice checked for plausibility, structural = fixed-point test.

| Group | Target | Model | Observed | Range | Within | Use |
|---|---|---|---|---|---|---|
| structural | Cured / healthy state (no clone, no amyloid): max drift of 12 disease states over 1 y | 0 | 0 (fixed point) | 0–1e-06 | yes | structural |
| structural | Untreated, renal decline off: relative drift of clone, FLC and proteotoxic stress over 26 wk | 0 | 0 (clone at its plateau) | 0–1e-06 | yes | structural |
| natural history | Untreated typical stage III: NT-proBNP rise over 1 y (%) | 42.4 | progressive; >=30 % and >=300 ng/L = cardiac progression | 30–80 | yes | assumption |
| natural history | Untreated typical stage III: 1-year survival (%) | 52.7 | median OS ~10-14 mo before effective therapy (stage III) | 30–60 | yes | pred |
| PK | Bortezomib SC 1.3 mg/m2: plasma Cmax (ng/mL) | 22 | 20.4 (SC) | 15–26 | yes | cal |
| PK | Bortezomib SC: AUC0-inf (ng.h/mL) | 155 | 155 | 120–190 | yes | cal |
| PD | Bortezomib SC: peak blood 20S inhibition (%) | 63.3 | ~60-70 (SC ~ IV) | 55–75 | yes | cal |
| PD | Bortezomib: 20S activity recovered by 72 h (% inhibition left) | 7.58 | near baseline by 72 h | 0–15 | yes | cal |
| PK | Daratumumab SC 1800 mg: Ctrough before C3D1 (ug/mL) | 585 | 593 (COLUMBA, MM); range 400-800 | 400–800 | yes | cal |
| PD | Daratumumab: NK cells at week 4 (% of baseline) | 21.8 | ~25 (median drop ~75 %) | 10–40 | yes | cal |
| PK | Serum FLC half-life, eGFR 100 (h) | 4.97 | 2-6 (monomer/dimer) | 2–6.5 | yes | lit |
| PK | Serum FLC half-life, eGFR <5 (h) | 37.8 | 2-3 d | 36–72 | yes | lit |
| ANDROMEDA | CyBorD: hematologic CR (%) | 22.7 | 18.1 | 13–23 | yes | cal |
| ANDROMEDA | Dara-CyBorD: hematologic CR (%) | 55.7 | 53.3 | 48–59 | yes | cal |
| ANDROMEDA | CyBorD: >=VGPR (%) | 48.7 | 49.2 | 43–55 | yes | cal |
| ANDROMEDA | Dara-CyBorD: >=VGPR (%) | 80 | 78.5 | 73–84 | yes | cal |
| ANDROMEDA | CyBorD: overall hematologic response (%) | 75 | 77.1 | 71–83 | yes | cal |
| ANDROMEDA | Dara-CyBorD: overall hematologic response (%) | 97 | 91.8 | 87–96 | **no** | cal |
| ANDROMEDA | Dara-CyBorD: median time to CR among CR (d) | 63 | 60 (primary); 67.5 (final) | 40–85 | yes | pred |
| ANDROMEDA | CyBorD: median time to CR among CR (d) | 70 | 85 (primary and final) | 60–120 | yes | pred |
| ANDROMEDA | Dara-CyBorD: median time to >=VGPR (d) | 14 | 17 | 8–30 | yes | pred |
| ANDROMEDA | CyBorD: median time to >=VGPR (d) | 21 | 25 | 14–40 | yes | pred |
| ANDROMEDA | Dara-CyBorD: cardiac response at 6 months (%) | 44.4 | 41.5 | 34–49 | yes | cal |
| ANDROMEDA | CyBorD: cardiac response at 6 months (%) | 28 | 22.2 | 15–30 | yes | cal |
| ANDROMEDA | Dara-CyBorD: renal response at 6 months (%) | 58.1 | 53.0 | 44–62 | yes | cal |
| ANDROMEDA | CyBorD: renal response at 6 months (%) | 35.8 | 23.9 | 16–32 | **no** | cal |
| ANDROMEDA final | CyBorD: hematologic CR by 2 years (%) | 21.7 | 19.2 | 14–25 | yes | pred |
| ANDROMEDA final | Dara-CyBorD: hematologic CR by 2 years (%) | 60.3 | 59.5 | 53–66 | yes | pred |
| MDex | MDex: overall hematologic response (%) | 88.7 | 67 (GIMEMA, n = 46) | 52–80 | **no** | pred |
| MDex | MDex: hematologic CR (%) | 33.3 | 33 | 20–46 | yes | pred |
| HDM/ASCT | HDM 200 mg/m2 + ASCT (eligible patients): hematologic CR (%) | 35.3 | ~35-40 | 30–50 | yes | pred |
| Relapsed | Daratumumab IV monotherapy, previously treated: >=VGPR (%) | 46.7 | 47 (Roussel); 86 incl. CR 41 (Sanchorawala) | 40–70 | yes | pred |
| Relapsed | Daratumumab IV monotherapy: median time to first response >=PR (d) | 17.5 | 7 (1 week) | 7–28 | yes | pred |
| Survival | Median OS, Mayo 2012 stage I profile (months; NT-proBNP 400) | 93 | 94.1 | 60–130 | yes | cal |
| Survival | Median OS, Mayo 2012 stage IV profile (months; NT-proBNP 6000) | 6.41 | 5.8 | 4–9 | yes | cal |
| Survival | Median OS, NT-proBNP 10,000 (stage IIIb, months) | 3.78 | ~3-7 | 3–7 | yes | pred |

Sources are listed in [al_references.md](al_references.md): Kastritis 2021 (ANDROMEDA, PMID 34192431) and 2026 (final analysis, PMID 42118698); Palladini 2004; Skinner 2004; Cibeira 2011; Roussel 2020; Mateos 2020; Moreau 2011; Reece 2011; Casneuf 2017; Nijhof 2016; Kumar 2012; Wechalekar 2013; Kyle 1997.

## 5. Misses and limitations

**Misses (3).**
1. **Dara-CyBorD overall hematologic response: 97 % vs 91.8 %** (range 87–96). The non-responders in ANDROMEDA include patients who stopped early or died. The model has no early discontinuation, and once daratumumab is added almost every simulated patient reaches a 50 % dFLC fall.
2. **CyBorD renal response at 6 months: 36 % vs 23.9 %.** The Dara-CyBorD renal response (58 % vs 53 %) and both cardiac responses are within range. With the depth-dependent organ drive, the gap between arms is 1.6-fold against 2.2-fold observed. The CyBorD arm's VGPR-but-not-CR patients still lower proteinuria by ≥ 30 % in the model. In the trial this needed deeper and more durable responses, or longer than 6 months.
3. **MDex overall hematologic response: 89 % vs 67 %** (GIMEMA, n = 46; CR matches, 33 % vs 33 %). The GIMEMA cohort was older, ASCT-ineligible and assessed under the 2004 criteria. The virtual population carries ANDROMEDA's sensitivity distribution, so non-response to MDex is under-represented.

**Weak passes.**
- CyBorD CR is 22.7 % (18.1 %) and CyBorD cardiac response 28 % (22.2 %), both at the upper edge.
- CyBorD median time to CR is 70 days (observed 85).
- Daratumumab monotherapy median time to first response is 17.5 days (observed 7). The model's visit grid is weekly, and the relapsed population is simulated by halving chemo sensitivity and raising the tolerant fraction, which is an assumption.
- The ≥VGPR rates (49.2 / 78.5 %) are from the NEJM full text; the PubMed abstract does not state them.
- The bortezomib Cmax and AUC are from the full text of Moreau 2011.

**Limitations.**
- No modern untreated cohort exists. The untreated growth of amyloid load (35 %/y), its removal half-lives (heart 2 y, kidney 1 y) and the nephron-loss rate are assumptions, checked only for plausibility: untreated NT-proBNP +42 % in 1 year, 1-year survival 53 %.
- The tolerant fraction, CD38 down-regulation and light-chain proteotoxicity are semi-mechanistic structures fitted to ANDROMEDA response rates. They are not measured quantities in AL.
- The CR surrogate is dFLC < 10 mg/L; immunofixation is not modelled.
- Not simulated:
  - liver, nerve and soft-tissue involvement
  - arrhythmia and sudden death (survival is a smooth NT-proBNP hazard)
  - treatment-related mortality of ASCT
  - t(11;14) and venetoclax, isatuximab
  - early deaths that censor response
- Daratumumab disposition uses myeloma population-PK values. No AL-specific population PK is available in PubMed.

## 6. Map changes

- Fixed definitions and numbers:
  - CR (normal FLC + negative IFE; model dFLC < 10), VGPR and PR
  - Mayo 2012 stages and medians: 94, 40, 14, 5.8 months, 3 risk factors
  - the eGFR/proteinuria node moved to the separate Palladini 2014 renal staging
  - daratumumab SC 1,800 mg and the ANDROMEDA schedule, popPK volumes and Ctrough
  - bortezomib Cmax and 20S inhibition kinetics
  - SC vs IV injection-reaction rates
  - ANDROMEDA hematologic and organ-response figures
- Removed: the unsourced "~60 % ↓ mortality with CR" label, the `ECOG_PS` self-loop, and the MGUS → SMM → AL main path (SMM is now a dashed side branch).
- Inhibition semantics: glomerular amyloid → eGFR, tubular injury → eGFR and cardiac death → OS now use red tee arrowheads. Daratumumab → CD38 down-regulation was added.
- `6MWT` renamed `SixMWT`, so the 2 Graphviz warnings are gone. `newrank=true` was added because the larger graph failed in Graphviz's rank initialisation ("trouble in init_rank").
- Added a 15th content cluster listing the 25 ODE states and their couplings: TMDD through the NK pool, CD38 down-regulation, sensitive and tolerant clone, renal FLC clearance, the proteotoxic stress and organ loads, and the hazard. It is linked to the pathway nodes.
- Result: 176 nodes, 16 clusters (15 + legend), 219 edges; re-rendered to SVG and 150 dpi PNG.

## 7. Reproduce

```bash
Rscript al-amyloidosis/al_mrgsolve_model.R            # scenarios + calibration (~25 s)
python3 scripts/validate_refs.py al-amyloidosis/al_references.md
dot -Tsvg al-amyloidosis/al_qsp_model.dot -o al-amyloidosis/al_qsp_model.svg
dot -Tpng -Gdpi=150 al-amyloidosis/al_qsp_model.dot -o al-amyloidosis/al_qsp_model.png
R -e 'shiny::runApp("al-amyloidosis/al_shiny_app.R")'
```
