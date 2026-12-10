# Adult-onset Still's disease (AOSD) QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-10 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026-06-17, "20 compartments") → **v2.0** (this validation, 31 ODE states, hours) |
| Verdict | **v1: fail.** It did not compile. When patched just enough to run, it had no steady state, its activity score was pinned at the cap of 20 under every drug, and none of its calibration claims were model outputs. 50 of 67 PMIDs pointed to unrelated papers. **v2 passes with recorded misses:** 46 of 52 targets fall within range. §5 lists the 6 misses. |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | v1 compiled as shipped, then patched to run. v2 runs with `Rscript aosd_mrgsolve_model.R` (~5 min); this writes `aosd_calibration.csv` and prints the 9-scenario summary. | v1: build failure. v2: runs end to end. |
| ODEs | Units checked against the header. 26-week no-drug run tests the fixed point; a run with the disease drive removed tests the healthy state. | v2 untreated drift **0** (exact fixed point). Removing the drive returns CRP 1 mg/L, ferritin 100 ng/mL and Tmax 36.9 °C. |
| Calibration | 52 targets: structural (5), PK (11), biomarker/mechanism (6), MAS (6), virtual trials (24). Trials have 300 enrolled patients per arm, with inclusion criteria applied to noisy baseline assessments. | 46/52 within range |
| Shiny | 17 per-run outputs forced in `shiny::testServer` under 6 input sets, plus scenario comparison and virtual trial for 2 sets (112 forced renders). The app was then launched in headless Chromium, all 9 tabs opened, and both action buttons clicked. | 0 errors (one intended `validate()` message when no small-molecule drug is given); 0 `shiny-output-error`; 0 page errors |
| Map | Checked for direction, inhibition semantics, non-causal edges and consistency with the ODEs; corrected, extended and re-rendered. | §2, §6 |
| References | `python3 scripts/validate_refs.py adult-onset-stills-disease/aosd_references.md` | v1 17/67 correct → v2 **60/60** |

## 2. Defects found in v1

### Code
1. **It did not compile.** `$PARAM` declared `IL1B_0 … NK_ACT_0`, the names mrgsolve reserves for compartment initial values, which gave conflicting C++ declarations. `capture A B C` in `$TABLE` is not valid syntax.
2. **The Shiny app was a separate model.** It ran its own Euler integrator with different PK; canakinumab had t½ "140 days" against 26 days in the R model.

### ODEs and units (v1 patched to compile)
3. **No steady state.** The untreated run drifted: IL-6 rose 30 → 166 pg/mL and ferritin 2,250 → 12,558 ng/mL within weeks. Untreated AOSD therefore sat in MAS-range ferritin.
4. **The SC depot doubled as the peripheral compartment.** `ANAP` and `CANAP` were absorption depots, yet `+Q/V2·ANAP` returned drug to the central compartment.
5. **Anakinra exposure was ~6× too high.** Cmax after 100 mg was 6.0 mg/L against ~1 mg/L (Chang 2004: 687 ng/mL at 1 mg/kg).
6. **Activity and MAS were relaxed composites, not mechanism.** The activity score is a weighted sum of cytokines with an arbitrary cap. It sat at the cap (20) under every drug at week 12, so RESP50 was 0 % for all six scenarios.
7. **Calibration claims were not outputs.**
   - "CONSIDER-AOSD → ACR50 ~71 %": CONSIDER is Kedor 2020, ACR50 50 %. The v1 model gave 0 %.
   - "Nordström 2012 → ACR50 ~68 %": that trial reported remission, not ACR50.
   - "Kedor et al. 2021 ACR abstract" for tofacitinib does not exist.
8. **NK "biphasic" activity was inverted.** It rose under treatment from 0.5 to 0.9 and lowered MAS risk by an arbitrary −2.0·NK.

### References (v1: 67 entries, not numbered)
9. **17 were correct.** 50 PMIDs pointed to unrelated papers. Examples: Fautrel 2002 criteria → a muscarinic-receptor paper; "Population pharmacokinetics of anakinra in AOSD" → arboviruses in primates. Several entries appear fabricated, for example "PK/PD modeling of IL-6 inhibition to support dose selection of sarilumab" and "Population pharmacokinetics of anakinra in adult-onset Still's disease".

### Map
10. **No inhibition used a tee arrowhead.** All 43 edges with an inhibitory label ("inhibits / blocks / neutralizes / suppresses / reduces") were drawn as activation arrows.
11. **Wrong or non-causal edges.**
    - Anakinra → caspase-1 and canakinumab → caspase-1 ("downstream blockade"): neither drug acts on caspase-1.
    - IL-1Ra → IL-1β: IL-1Ra blocks IL-1R1, not the ligand.
    - Ferritin → fever ("marker, not causal"), CXCL9 → NK failure, WBC → pharyngitis.
    - Ferritin → hepatitis via "iron overload": AOSD hyperferritinaemia is not iron overload.
    - IL-6 → IL-1β "amplifies".
    - Calcineurin → NFAT "cannot dephosphorylate": the drug effect was written into a physiological edge.
12. **IL-18 binding protein and emapalumab were missing.** Both are central to the IL-18/IFN-γ/MAS axis.
13. **Label errors.** Canakinumab "sc q8w" (the AOSD/sJIA dose is 4 mg/kg q4w); "PRF1/HAVC2" (typo; the HLH genes are PRF1/UNC13D).

## 3. The v2 model (31 ODE states, hours)

- **PK (13 states), allometrically scaled by weight.**
  - Prednisolone: oral/IV, plus a genomic-effect compartment.
  - Anakinra: SC 1-cpt, CL 8.2 L/h, F 0.8 (Yang 2003).
  - Canakinumab: SC/IV 2-cpt, CL 0.174 L/d, Vss 6 L, F 0.7. Quasi-equilibrium IL-1β binding with the in vivo KD of 1.07 nM (Chakraborty 2012), so total IL-1β (complex) accumulates and free IL-1β falls.
  - Tocilizumab: IV 2-cpt with linear + Michaelis-Menten (IL-6R-mediated) elimination.
  - Tofacitinib: oral 1-cpt.
  - Emapalumab: IV, linear CL (Brossard 2024).
- **Normalisation.** Every disease state is relative to the same patient's untreated active state (= 1). Downstream drivers use activation *in excess of the healthy level* (`EXC()`), so the untreated state is an exact fixed point and removing the drive returns normal labs.
- **Innate core.**
  - Macrophage/inflammasome activation MAC is sustained by the disease drive and IL-1 autoamplification (share C1) plus IFN-γ (CG).
  - IL-1R signalling S1 = free IL-1β × (1 − anakinra occupancy).
  - Total IL-18 is largely IL-1-independent, so it stays raised on IL-1 blockade (Weiss 2018).
  - IL-18BP is IFN-γ-inducible and sets free IL-18, which drives IFN-γ production with macrophage IL-12.
  - CXCL9 reads out IFN-γ activity.
- **IL-6 axis.** IL-6 is 80 % IL-1-driven. Its receptor-mediated clearance is blocked by tocilizumab, so serum IL-6 rises ~4× (Nishimoto 2008). S6 (IL-6R/STAT3) drives CRP (t½ 19 h), fibrinogen and platelets.
- **MAS.** A bistable haemophagocytic switch H is recruited by IFN-γ signalling (Hill, KH 3.5×, n 4) and feeds back on IFN-γ production and macrophage activation.
  - An infection trigger (drive ×2.5 for 5 days) flips a high-free-IL-18 patient into self-sustaining MAS: ferritin ~50,000, platelets < 100, AST ~400, TG ~340, fibrinogen < 2.5 g/L.
  - Platelets and fibrinogen are consumed. The 2016 MAS classification criteria are evaluated as an output.
- **Clinical outputs.**
  - Daily peak temperature: IL-6-dominated pyrogen signal, antipyretic glucocorticoid effect.
  - Synovitis: geometric weighting of IL-1, IL-6 and macrophage signals, so blocking either IL-1 or IL-6 controls arthritis.
  - Also rash, Pouchot systemic score (0-12), tender/swollen joint counts.
- **Virtual trials.**
  - Phenotypes are drawn by trial (systemic vs chronic articular: C1, A6, PA/PB, residual synovitis), with glucocorticoid sensitivity, self-limiting course (KDEC), slow polycyclic fluctuation and PK variability.
  - Background glucocorticoids run in for 8 weeks before randomisation.
  - Patients are enrolled only if their noisy baseline assessment meets the trial's inclusion criteria.
  - ACR, adapted JIA ACR, DAS28-CRP, remission and inactive-disease criteria are computed from per-visit assessments with item and shared-visit noise.

## 4. Calibration results (46 / 52 within range)

Full table: [aosd_calibration.csv](aosd_calibration.csv). Selected rows:

| Group | Target | Model | Observed | Use |
|-------|--------|-------|----------|-----|
| PK | Anakinra 1 mg/kg SC Cmax / Tmax / t½ | 782 ng/mL / 2.8 h / 3.5 h | 687 / 2-6 / 3.76 (Chang 2004) | cal |
| PK | Canakinumab t½ | 25.4 d | 26 (Chakraborty 2012) | lit |
| PK | Tocilizumab 8 mg/kg q4w SS Cmax / Ctrough | 160 / 9.7 µg/mL | 183 / 9.7 (Frey 2010; label) | cal |
| PK | Emapalumab t½ | 24 d | 24 (Brossard 2024) | cal |
| Mechanism | Serum IL-6 on tocilizumab, week 2 | 3.8× | marked rise (Nishimoto 2008) | cal |
| Mechanism | CRP fall after IL-6R blockade, t½ | 19 h | 19 h (Vigushin 1993) | pred |
| MAS | Emapalumab: CXCL9 at 72 h | 2 % of pre-dose | synthesis −98 % (Brossard 2025) | pred |
| MAS | Emapalumab + GC: days to MAS remission | 15 | median 25 (De Benedetti 2023) | cal |
| Ruperto 2012 | Canakinumab / placebo aACR30, day 15 | 78 / 5 % | 84 / 10 % | cal |
| Quartier 2011 | Anakinra / placebo responders, month 1 | 68 / 1 % | 67 / 8 % | cal |
| CONSIDER | Canakinumab ACR30/50/70, week 12 | 76 / 55 / 25 % | 61 / 50 / 28 % | cal |
| CONSIDER | Placebo ACR30/50/70, week 12 | 12 / 0.7 / 0 % | 20 / 6.7 / 0 % | cal |
| CONSIDER | Canakinumab ΔDAS28 > 1.2 | 77 % | 67 % | pred |
| Kaneko 2018 | Tocilizumab / placebo ACR50, week 4 | 74 / 5 % | 61.5 / 30.8 % | cal / pred |
| Yokota 2008 | Tocilizumab ACR Pedi 30 / 70, week 6 | 89 / 62 % | 91 / 68 % | pred |
| Nordström 2012 | Anakinra remission, week 24 | 28 % | 50 % (6/12) | pred |
| Glucocorticoids | 1 mg/kg response at week 4; flare during taper | 73 %; 37 % | ~60-70 %; 45 % GC-dependent (Gerfaud-Valentin 2014) | cal |

## 5. Misses and limitations

**Misses (6).**
1. **CONSIDER placebo ΔDAS28 > 1.2:** 11 % vs 41 %. The model's placebo arm improves only through regression to the mean, measurement noise and a self-limiting course. CONSIDER used DAS28-ESR; ESR is not modelled, so DAS28-CRP is used.
2. **Kaneko 2018 systemic feature score change:** −2.4 vs −4.1 on tocilizumab and −0.3 vs −2.3 on placebo. The model's systemic score has 4 thresholded items and a continuous remainder, and after the 8-week glucocorticoid run-in few items remain positive at baseline. The trial's score definition differs.
3. **Nordström 2012 remission at week 8:** 28 % vs 58 %. The week-24 rate (28 % vs 50 %) is inside its range. The remission definition used (afebrile, CRP < 10, SJC ≤ 1, TJC ≤ 2) is stricter than the trial's, which is not given in the abstract. Refractory adult patients keep residual joint counts in the model.
4. **ter Haar 2019:** 45 % inactive by week 12, so the median time to inactive disease is not reached by week 12; the trial reports 33 days. The trial used treat-to-target escalation (4 mg/kg anakinra or added prednisolone), which the model does not simulate. The model's inactive-disease definition requires zero swollen joints with no noise allowance.

**Weak passes.**
- Kaneko placebo ACR50 is 5.4 % (range 5-61; observed 30.8 %, n = 13).
- CONSIDER canakinumab ACR30 is 76 % against 61 % (range upper limit 78).
- Emapalumab remission comes in 15 days against a median of 25.
- MAS onset ferritin is 10,800 at day 9 against 15,300 in the emapalumab cohort.

**Limitations.**
- Prednisolone PK is linear (no concentration-dependent protein binding).
- Methotrexate, ciclosporin, NSAIDs, baricitinib and tadekinig alfa (IL-18BP; Gabay 2018) are drawn on the map but not simulated.
- Anaemia, ESR, AA amyloidosis and macrophage/hepatocyte ferritin glycosylation are not modelled.
- MAS triggers are deterministic pulses of the drive. The model gives no MAS incidence and no mortality.
- sJIA trials (Ruperto, Quartier, Yokota, ter Haar) are used as AOSD calibration targets; this rests on the single-disease evidence (De Matteis 2024). Paediatric patients get allometric PK only.
- Virtual-trial results move by about ±3-5 percentage points with the random seed (300 patients per arm).

## 6. Files changed

| File | Change |
|------|--------|
| `aosd_mrgsolve_model.R` | Rewritten (v2): 31 ODEs, dosing helpers, 3 archetypes, 9 scenarios, trial-specific virtual populations with enrolment, response criteria, `aosd_validate()` |
| `aosd_calibration.csv` | New: 52 targets |
| `aosd_shiny_app.R` | Rewritten: 9 tabs, sources the model, only shiny + mrgsolve + ggplot2 |
| `aosd_qsp_model.dot/.svg/.png` | Inhibition now uses tee heads (49 tee edges in v2, including the new nodes and the ODE cluster). 7 wrong or non-causal edges removed and 6 corrected. IL-18BP, free IL-18, emapalumab and tadekinig nodes added, plus a 14th cluster mapping the ODE states. Re-rendered with `newrank=true`: 177 nodes, 14 clusters, 265 edges (v1: 159 / 13 / 237). |
| `aosd_references.md` | Rebuilt from PubMed records: 60/60 verified (16 correctly cited v1 entries kept; 44 new or re-linked, mostly calibration trials, PK and MAS sources) |
| `README.md` | Updated for v2 |
