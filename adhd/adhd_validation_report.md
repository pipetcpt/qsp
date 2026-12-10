# ADHD QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-10 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026-06-26, "25 compartments", did not compile) → **v2.0** (this validation, 25 ODE states, hours) |
| Verdict | **v1: fail.** It did not compile, its untreated state was not a steady state, doses entered the gut without bioavailability, two scenarios called functions that do not exist for event objects, and 29 of 53 references were wrong (19) or unlinked (10). **v2 passes**: 74 of 75 targets fall within range (26 used for calibration, 44 predictions, 5 structural). §5 lists the miss and the weak passes. |

## 1. What was checked

| Area | Method |
|------|--------|
| Code | v1 was compiled in mrgsolve and its script run end to end. v2 runs with `Rscript adhd_mrgsolve_model.R` (~2.5 min). The run writes `adhd_calibration.csv` and prints a summary of the 12 scenarios. |
| ODEs | Time in hours; doses in mg; plasma concentrations in ng/mL (viloxazine µg/mL); synaptic DA/NE relative to the untreated Val/Val reference. Untreated drift over 60 days is 0 in every output. Each parameter is tagged `[LIT]`, `[CAL]` or `[ASSUMED]`. |
| Calibration | 75 targets: structure, PK (5 drugs), PET occupancy, lab-school within-day PD, and virtual trials of 400 children or adults per arm (Biederman 2008, Newcorn 2008, Cortese 2018 NMA, Michelson 2001/2007, Adler 2008, Nasser 2022, Wilens 2006), plus onset and cardiovascular effects (Hennissen 2017, Sallee 2009). |
| Shiny | All 17 per-run outputs were rendered in `shiny::testServer` under 6 input sets: (1) child OROS titration; (2) adult LDX 70 mg + guanfacine 2 mg from day 14; (3) CYP2D6-PM child on atomoxetine; (4) no drug; (5) adolescent COMT Met/Met on viloxazine 600 mg; (6) MPH IR 5 mg TID + atomoxetine, expectation off. Scenario comparison (all 12 scenarios) and the virtual trial were run for sets 1-2. Result: 0 errors. The app was then launched and all 9 tabs viewed in headless Chromium, with the comparison and virtual trial run: 0 `shiny-output-error`, 0 page errors. |
| Map | Checked for direction and inhibition semantics, corrected (§2), extended with two clusters, re-rendered to SVG and to PNG at 150 dpi. |
| References | `python3 scripts/validate_refs.py adhd/adhd_references.md`: v1 24/53 correct → v2 **56/56**. |

## 2. Defects found in v1

### Code
1. **The model did not compile.** All 11 disease compartments were also listed in `$CAPTURE` ("compartment should not be in $CAPTURE"; "duplicated model names").
2. **Scenarios could not run as written.** `ev(...) %>% param(ka1 = 0.4)` calls `param()` on an event object. `ev(..., F1 = 0.22)` adds a data column that the model never reads.
3. **The Shiny app embedded a second copy of the model** and needed `shinydashboard`, `dplyr`, `tidyr`, `DT` and `plotly`, which are outside the repository stack.

### ODEs and units
4. **The untreated state was not a steady state.**
   - Synaptic DA relaxed to krel·DA_base/kel = 0.25, not 1.0, and NE to 0.18, not 0.8.
   - Symptoms therefore worsened with no treatment.
5. **Bioavailability was never applied.** The `F1`-`F5` parameters were not used, so the full dose entered the gut. The PK constants were not those of the cited drugs:
   - MPH CL 31.5 L/h against a reported CL/F of ~550 L/h.
   - Guanfacine CL 3.5 L/h against ~30-50 L/h.
6. **Weight scaling was inconsistent.** Concentration used V·WT/70, but the elimination rate used the unscaled V.
7. **A unit was mislabelled.** `Cp_*_nM` outputs were in µM.
8. **Drug mechanisms were reduced to single multipliers.**
   - Amphetamine efflux used plasma rather than brain concentration.
   - Atomoxetine raised only NE: PFC DA clearance by NET was missing.
   - Guanfacine's postsynaptic α2A effect was a fixed `1 + 0.5·occupancy` cap.
9. **There was no time structure to the clinical response.**
   - The ADHD-RS state followed instantaneous PFC tone with a 7-h time constant.
   - Atomoxetine and guanfacine therefore acted within hours, not weeks.
   - There was no placebo response, no waking-hours rating and no acute tolerance.
10. **The calibration claims were hard-coded `cat()` strings** ("MPH ... ~10 pts (MTA trial)"), not model outputs. Several were misattributed: Biederman 2002 is an adolescent MAS-XR trial, and Sallee 2009 was not a 4-mg-only study.

### References (v1: 53 entries)
11. **24 were correct.** 19 PMIDs pointed to unrelated papers, for example #1 → "Development of aerobic fitness in young team sport athletes" and #22 → "Cytochrome P450 3A ontogeny".
12. **10 had no PMID.** Three were likely fabricated: #49 "A systems pharmacology model for drug delivery in ADHD", #50 and #51.
13. **Some entries were off topic or misattributed.** #28 (cocaine reinforcement in animals) and #19 (preterm brain microstructure) were off topic, and #25 was misattributed.

### Map
14. **`splines=ortho` dropped every edge label.**
15. **Inhibition was drawn as activation, or on the wrong edge.**
    - Chained edges applied the tee to the wrong hop: `NE_syn -> A2B_auto -> NE_rel [tee]` drew NE as *inhibiting* the autoreceptor, and `PV_int -> GABA_PFC -> Pyr5 [inhibit]` had the same problem.
    - Gi-coupled D2 and D4 receptors were drawn as activating cAMP.
16. **Six edges ran the wrong way.**
    - `DA_pool → VTA` and `NE_synth → LC` (the neurons make the transmitter, not the reverse).
    - `ADHD_RS → Inattention/Hyperactivity/Impulsivity`, which formed cycles with the correct reverse edges.
    - `CGI_I → EF_deficit` and `BRIEF → EF_deficit`.
    - `DA_syn → DAT_PET` (DAT PET measures transporter occupancy, not DA).
17. **PK and PD labels contradicted the code and the literature.** Examples: MPH Vc 6.4 L/kg; guanfacine "Ki = 1.0 nM"; atomoxetine Vc 0.85 L/kg; β2 "Gli-coupled".

## 3. The v2 model (25 ODE states, hours)

- **PK.** One-compartment oral models with apparent CL/F and V/F, scaled allometrically to weight.
  - **OROS:** 22 % overcoat plus 78 % zero-order release over 6 h.
  - **Lisdexamfetamine:** PEPT1 absorption, then red-cell hydrolysis giving 0.2948 mg of d-amphetamine per mg.
  - **Atomoxetine:** CL/F 0.03 + 0.32·(CYP2D6 activity) L/h/kg, and V/F interpolated between the PM and EM values.
- **Synapse.** Each transmitter is release over clearance, relaxing quickly (KNT 6 h⁻¹), with D2/α2 autoreceptor feedback.
  - Striatal DA is cleared by DAT (95 %).
  - PFC DA is cleared by NET (60 %), COMT (30 %, genotype-scaled) and DAT (10 %).
  - PFC NE is cleared by NET (90 %).
  - d-Amphetamine blocks uptake partially (max 70 %) and drives efflux.
- **PFC gain.**
  - D1 follows an inverted U in log PFC DA.
  - The α2A gain combines high-affinity α2A activation by NE (K = 1× baseline) with selective guanfacine agonism, minus an α1 penalty from low-affinity activation by high NE (K = 5×).
  - This is why guanfacine can outperform atomoxetine at equal PFC efficacy, and why very high NE (CYP2D6 PMs) is self-limiting.
- **Striatal gain.** A saturating function of the striatal DA rise.
- **Acute tolerance** (TOL, t½ 2.3 h) attenuates the stimulant-driven DA and NE rises within the day.
- **Consolidation.** Use-dependent PFC network consolidation (ADP, t½ 9.6 d) controls the share of PFC gain expressed (20 % before consolidation, 100 % after). Night-time loss of a stimulant still removes its effect, but continuous NET block or α2A agonism produces a weeks-long onset.
- **Rated ADHD-RS** relaxes towards the momentary symptom level only in waking hours. This is why short-acting regimens rate worse than full-day ones.
- **Virtual population.**
  - Weight from age; baseline ADHD-RS N(40, 6.5) in children and N(38, 6.5) in adults.
  - Drug-response multiplier log-normal (SD 0.55); placebo response N(0.21, 0.20).
  - CYP2D6 7 % PM and 10 % IM; COMT genotype frequencies.
  - Rating noise SD 7 points.

## 4. Calibration results (74 / 75 within range)

Full table: [adhd_calibration.csv](adhd_calibration.csv). Selected rows (model vs observed):

| Group | Target | Model | Observed | Use |
|-------|--------|-------|----------|-----|
| PK | OROS 18 mg AUC | 32.7 ng·h/mL | 32.9 (Modi 2000) | cal |
| PK | OROS Tmax | 7.75 h | 6-8 h | pred |
| PET | DAT occupancy, MPH 10 / 20 / 40 mg | 35 / 49 / 61 % | 40 / 54 / 72 % (Volkow 1998) | cal |
| PET | NET ED50 | 0.10 mg/kg | 0.14 (Hannestad 2010) | cal |
| PK | LDX 30/50/70 mg d-amph Cmax | 64 / 106 / 149 ng/mL | 53 / 93 / 134 (Boellner 2010) | cal |
| PK | ATX PM/EM Cavg | 11.7× | ~10× (Sauer 2005) | pred |
| PET | ATX 1.2 mg/kg NET occupancy | 90 % | > 90 % (Ding 2014) | pred |
| PK | GXR 4 mg child Cmax,ss | 7.8 ng/mL | 10.1 ± 7.1 (Boellner 2007) | pred |
| PK | VLX 200 mg child Cmax / AUC | 2.84 / 36.0 | 2.83 / 34.7 (Nasser 2021) | cal |
| Lab school | Flat MPH: effect 8 h / 2 h | 0.84 | declines (Swanson 1999) | cal |
| Lab school | LDX effect at 13 h | 90 % of peak | significant (Wigal 2009) | pred |
| Lab school | OROS QD vs IR TID | 1.05 | equal (Wolraich 2001) | pred |
| Trial | GXR 2/3/4 mg vs placebo | −14.7 / −16.1 / −17.1 vs −8.8 | −16.2 / −16.4 / −18.9 vs −8.5 | cal (2, 4 mg) |
| Trial | Newcorn responders OROS / ATX / PBO | 53 / 44 / 23 % | 56 / 45 / 24 % | cal (OROS, PBO) |
| Trial | Cortese SMD AMP / MPH / ATX | 0.88 / 0.72 / 0.56 | 1.02 / 0.78 / 0.56 | cal (MPH) |
| Trial | ATX 0.5 vs 1.2 mg/kg | 0.83 of effect | intermediate (Michelson 2001) | pred |
| Onset | ATX week-1 share of week-8 effect | 43 % | grows to wk 6-8 | pred |
| Trial | Adult LDX 30/50/70 vs placebo | −15.4 / −16.3 / −16.8 vs −8.1 | −16.2 / −17.4 / −18.6 vs −8.2 (Adler 2008) | pred |
| Trial | Adult VLX minus placebo | −2.9 | −3.8 (Nasser 2022) | pred |
| CV | HR: ATX / LDX / OROS / GXR | +4.0 / +4.0 / +2.8 / −4.8 bpm | +5 / +4.4 / n.s. / decrease | ATX cal |
| Trial | Wilens 2006 CGI-I proxy, OROS − PBO | +26 pp | +21 pp | pred |

## 5. Misses, weak passes and limitations

**Miss (1).** CYP2D6 poor vs extensive metabolisers on atomoxetine: the model gives PMs a 0.4-point greater reduction, against the "markedly greater" reduction in Michelson 2007. The direction and the greater HR rise (+3.3 bpm) are right. In the model, the α1 penalty from very high NE offsets most of the PM's 24-h NET coverage.

**Weak passes.**
- **DAT occupancy curve too flat.** It is 10 points high at 5 mg and 11 points low at 40-60 mg. An Emax model with a single EC50 cannot reproduce both the steep rise and the 74 % plateau.
- **NET ED50 is at the lower bound** (0.10 vs 0.14 mg/kg).
- **LDX 30 mg d-amph Cmax is at the upper bound** (+20 %).
- **Amphetamine SMD is at the lower bound** (0.88 vs 1.02). The model under-separates amphetamine from MPH; the NMA gap is 0.24.
- **Guanfacine is 1.5-1.8 points short of Biederman 2008** at every dose.
- **The viloxazine adolescent Cmax is at the lower bound.**
- **Virtual-trial results move by ±5 percentage points with the sample.** A 120-patient population gave 55 % OROS responders against 53 % at 400, which is why validation uses 400 per arm.

**Limitations.**
- The synapse is a relative index, not microdialysis concentrations.
- EC50 values for d-amphetamine and viloxazine are calibrated to clinical effect, not measured occupancy.
- The PFC consolidation state is a phenomenological explanation of delayed onset.
- There are no ADHD-RS subscales, no weight or appetite and no sleep dynamics.
- Clonidine, mixed amphetamine salts and dexmethylphenidate are absent.
- The placebo response is a single exponential.
- CGI-S/CGI-I are mapped linearly from ADHD-RS.
- Adherence and long-term (> 16 week) outcomes are not modelled.

## 6. Files changed

| File | Change |
|------|--------|
| `adhd_mrgsolve_model.R` | Rewritten (v2): 25 ODEs, dosing helpers, 5 archetypes, 12 scenarios, virtual population, `adhd_validate()` |
| `adhd_calibration.csv` | New: 75 targets |
| `adhd_shiny_app.R` | Rewritten: 9 tabs, sources the model, only shiny + mrgsolve + ggplot2 |
| `adhd_qsp_model.dot/.svg/.png` | 20 edge/label corrections, LDX prodrug step, two new clusters (adaptation/CV, ODE states), `splines=true`; re-rendered (154 nodes, 11 clusters, 194 edges) |
| `adhd_references.md` | Rebuilt from PubMed records: 56/56 verified (23 v1 works kept, 6 of them with corrected PMIDs; 33 sources added, mostly calibration trials) |
| `README.md` | Rewritten for v2 |
