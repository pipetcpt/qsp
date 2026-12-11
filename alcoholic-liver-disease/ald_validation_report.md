# Alcohol-related liver disease QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), `shiny::testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026-06-26, "22 ODE compartments, 7 scenarios") → **v2.0** (this validation, 34 ODE states, hours) |
| Verdict | **v1: fail.** It did not compile; once patched it had no steady state, every one of its seven scenarios produced the identical trajectory, and 42 of 61 PMIDs were wrong. **v2 passes with three recorded misses:** 47 of 50 calibration targets fall within range; §5 lists the misses. |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `Rscript ald_mrgsolve_model.R` as shipped. v2 runs end to end in ~25 min: steady state, ethanol PK, 10-year natural history, generated alcohol-associated hepatitis, 11 scenarios, a 60-patient virtual STOPAH trial, a 50-target calibration, 3 figures, `ald_calibration.csv`. | v1 failed to build; v2 runs |
| ODEs | Units (hours; g, g/L, µM, pg/mL, U/L, mg/dL). Fixed point: all 34 drug- and alcohol-free states held for 365 days. Mass balance of the ethanol chain. Every disease term written as a deviation from its own baseline. | drift 0.000 % |
| Calibration | 50 targets from named sources with acceptance ranges: structure (1), ethanol PK (5), drug PK (8), drug PD (2), natural history (5), the presenting laboratory picture (12), trial endpoints (17). | 47/50 within range |
| Shiny | 16 outputs forced in `shiny::testServer` under 3 input sets (48 renders), then the app launched and all 9 tabs opened in headless Chromium. | 48/48 renders; 0 `shiny-output-error`; 0 page errors |
| Map | DOT checked against the v2 ODEs for direction and inhibition semantics; inhibition edges corrected; an ODE/loop cluster added; re-rendered to SVG and 150 dpi PNG. | 11 clusters, 523 labelled elements |
| References | `python3 scripts/validate_refs.py alcoholic-liver-disease/ald_references.md`, plus a title/author/year/journal re-fetch for every entry. | v1: 19/61 → v2: **102/102** verified |

## 2. The defects found in v1

**v1 did not compile.** Fourteen `if (X < 0) X = 0;` statements assigned to compartment references inside `$ODE`, which mrgsolve exposes read-only, and `prob_d90` was declared both as a `double` and as a `capture`. The model as committed could not be loaded at all, so nothing in the directory had ever been run.

Once those were patched, the behaviour was worse than the build error suggested:

1. **All seven "treatment scenarios" were the same simulation.** The scenario runner never gave a dose: `build_events()` was written and then never called, and the drugs were applied by setting `Emax_*` parameters and typing steady-state concentrations into `init()`. Because the PD terms were multiplied by concentrations that stayed at their initial values while the drug compartments had no elimination (no `dxdt_` for any of the nine PK states), day-90 output was identical to three significant figures in all seven arms: MELD 46.9, bilirubin 5.96, INR 20.0, viable hepatocytes 5.0 % — including the untreated control and "abstinence".
2. **There was no steady state, and no healthy state at all.** Hepatocyte viability collapsed from 55 % to 5 % within a week in every arm, INR rose without bound (20 at day 90, and the simulation failed with a solver error when run past 120 days), and the Kupffer-cell and TNF equations had an unbounded IL-1β amplification loop. The untreated 10-year drinker reached TNF 4.6 × 10¹⁰ pg/mL before the solver gave up.
3. **Severe alcohol-associated hepatitis was typed in, not generated.** `init()` set bilirubin 10, INR 1.8, ALT 180 and hepatocytes 0.55 by hand; the model could not produce a patient, so nothing connected drinking to disease.
4. **Abstinence was implemented as a change in ethanol clearance.** `k_etoh_elim` was raised from 0.05 to 0.30 /h to represent "stopping drinking" — the patient drank the same amount and metabolised it faster.
5. **The outcome model was arbitrary.** `logit = −3.5 + 0.18·MELD` with no source, and the MELD formula hard-coded creatinine as 1.0 inside `$TABLE` while a separate `MELD_calc` macro referenced an undefined `CREA`. The Maddrey DF, ABIC and Lille formulas in the file were placeholders (`ABIC = 40·0.1 + bili·0.08 + …`, with the age term replaced by the constant 40).
6. **The Shiny app contained a second, different model.** It embedded its own copy of the ODEs rather than sourcing the R file, so the dashboard and the model file could diverge silently — and both were broken.
7. **42 of 61 references were wrong.** 2 pointed at papers on unrelated subjects (a colonoscopy water-exchange trial for the Garg G-CSF study; a COVID-19 post-transplant case report for the anakinra study), and many PMIDs were one or two digits away from the intended paper (Spahr 18537178 for 18537187, Petrasek 22945621 for 22945633, Mathurin 21068131 for 20940288). Two of the three trials the model claimed to be calibrated against were cited by the wrong PMID.

## 3. What v2 is

34 ODE states in hours. The alcohol-free liver is an exact fixed point (drift 0.000 % over a year): every disease term is a deviation from its own baseline, so with no ethanol and no drug the derivative vector is identically zero.

**Alcohol is drunk, not assumed.** `drink_events()` emits one `ev()` per drink, in grams, at the hour it is drunk. Ethanol clears by ADH (Michaelis-Menten) plus an inducible CYP2E1/MEOS pathway, with acetaldehyde formed from the oxidative flux and cleared by an ALDH2 activity parameter.

**The disease is generated.** Ten years at 140 g/day produces a compensated heavy drinker: 52 % hepatic fat, AST 113 U/L with an AST/ALT ratio of 2.1, bilirubin 2.2 mg/dL, fibrosis stage 3.6. Four months at 320 g/day followed by the week of abstinence with which these patients reach hospital produces severe alcohol-associated hepatitis: bilirubin 16.2 mg/dL, INR 1.74, MELD 23, Maddrey DF 57, AST 405, ALT 146, albumin 22 g/L, neutrophils 9.9 × 10⁹/L.

**Three loops carry the clinical behaviour.**

- *The flare switch.* Hepatocyte death feeds back on Kupffer cells through a Hill-4 DAMP term. Below threshold the drinker is compensated; above it the system jumps to a self-sustaining inflammatory state that **does not resolve when drinking stops** — which is why the model's patient still has bilirubin 19 mg/dL at day 28 on abstinence alone, and why treatment has something to act on.
- *Cytokine cholestasis.* Bilirubin excretion is divided by a TNF-driven term (Hill 2), so jaundice develops with 67 % of hepatocytes still viable instead of requiring an implausible loss of parenchyma.
- *Competing hazards.* A survival ODE carries a liver-failure hazard that rises exponentially with MELD and an infection hazard that rises with an immune-paresis state. That state builds during corticosteroid exposure and decays over weeks afterwards, so infection deaths accrue after the treatment course.

**Drugs are given at label doses as events:** prednisolone 40 mg daily × 28 days; pentoxifylline 400 mg three times daily; N-acetylcysteine on the Nguyen-Khac schedule (150 mg/kg over 30 min, 50 mg/kg/4 h, 100 mg/kg/16 h, then 100 mg/kg/day × 4); filgrastim 5 µg/kg every 12 h × 5 days (Singh 2014); anakinra 100 mg daily × 14 days with zinc (Gawrieh 2024). Each has its own absorption, distribution and elimination.

**Scores use their published formulas** on model-generated laboratory values: MELD, Maddrey's DF from the simulated INR, the Glasgow score, and the Lille model (with the patient's own age, day-0 and day-7 bilirubin, albumin, INR and renal status).

**A 60-patient virtual trial** gives each patient their own drinking history, flare intensity, regenerative capacity, corticosteroid sensitivity, age and creatinine, simulates their presentation from those parameters, and then runs placebo, prednisolone and pentoxifylline from that patient's own presenting state — analysed, as in STOPAH, in those with Maddrey DF ≥ 32 (36 of 60).

## 4. Calibration result — 47/50

| Domain | Within range | Notes |
|---|---|---|
| Structure | 1/1 | drug- and alcohol-free drift 0.000 % over 365 days |
| Ethanol PK | 5/5 | after 0.6 g/kg: Cmax 0.089 g/dL at 1.2 h, elimination 0.0132 g/dL/h, peak acetaldehyde 4.8 µM, and 60 µM in an ALDH2\*2 heterozygote |
| Drug PK | 8/8 | prednisolone 623 ng/mL with t½ 2.6 h; pentoxifylline 138 ng/mL; NAC 300 mg/L at the end of the loading infusion; filgrastim 15.5 ng/mL at 3.8 h; anakinra 1145 ng/mL at 4.1 h |
| Drug PD | 2/2 | filgrastim raises the neutrophil count 3.9-fold; prednisolone suppresses TNF by 42 % at day 7 |
| Natural history | 5/5 | 52 % hepatic fat after a year at 140 g/day, fibrosis stage 3.6 after ten years, AST/ALT 2.1 while drinking; on abstinence fat falls to 3.7 % and ALT to 25 U/L by six weeks |
| Presentation | 11/12 | bilirubin 16.2, INR 1.74, DF 57, MELD 23, ALT 146, AST/ALT 2.8, albumin 22 g/L, neutrophils 9.9, TNF 52 pg/mL, CXCL8 1172 pg/mL, endotoxin 5.9× normal |
| Trial endpoints | 15/17 | 28-day mortality 16.6 % on prednisolone vs 18.9 % on placebo (OR 0.85); 90-day 31.2 % vs 31.0 %, i.e. the benefit is gone; pentoxifylline 30.6 % at 90 days; 39 % Lille non-responders, whose 6-month survival is 49 % against 74 % for responders; bilirubin falls 54 % by day 7 on prednisolone; anakinra + zinc is not different from prednisolone at 90 days (+0.7 points); G-CSF adds nothing to abstinence (+0.9 points); continued drinking costs 23 points of 180-day mortality |

The full table, with the source and range for every target, is written to `ald_calibration.csv` on each run.

## 5. The misses

1. **N-acetylcysteine adds almost nothing to prednisolone (−0.4 points of 28-day mortality, where Nguyen-Khac 2011 reported 8 % vs 24 %).** In the model NAC acts only on glutathione synthesis, and by the time the flare is established the oxidative term is a minor contributor to hepatocyte death compared with TNF and neutrophils. The published effect would require NAC to act on something the model does not represent — and the same trial found no 6-month benefit, which the model does reproduce. Left as a recorded miss rather than fitted away, because fitting it would mean inventing a mechanism.
2. **AST at presentation 405 U/L against a ceiling of 400.** One percent over a range taken from the AASLD guidance that AST is usually below 400 in alcohol-associated hepatitis. The ratio to ALT (2.8) and every other presenting value are in range.
3. **Serious infection on prednisolone is 3.02 times the placebo rate, against a ceiling of 3.0** (Vergis 2017: 13 % vs 7 %, a ratio of 1.9). The absolute rates in the model (23 % vs 8 %) are higher than Vergis because the model counts an infection whenever the infection hazard fires, with a case fatality of 0.75 — so the model's "serious infection" is a more severe event than the trial's. The ratio, which is what the calibration tests, is just outside its range.

Two further limits are worth stating. The model is deterministic: every "mortality" number is an expected value from the survival ODE, not a count of simulated deaths, and the virtual trial averages those expectations rather than sampling them. And the index patient's corticosteroid benefit depends on severity — at MELD 21 the model gives no 28-day benefit, and the benefit only appears across the trial population. That is a property of the competing-hazard structure, and it is the mechanism by which the model reproduces STOPAH's neutral 90-day result.

## 5b. Independent second validation on the same day

A second scheduled session validated this model independently on 2026-12-11, without
seeing this report, and built its own v2 (41 ODE states in days, 60 calibration targets,
88 verified references). Both sessions were merged; **this version is the one that is
kept**, and the reasons are recorded here together with what the other session found.

**The two sessions agreed on v1 completely.** Working from the same file they reached the
same diagnosis in the same order: the build failure from assigning to compartment
references inside `$ODE`; the absence of any steady state; `build_events()` written and
never called, using functions that are not part of mrgsolve; abstinence implemented as a
change in the ethanol *elimination* rate constant, which does nothing when blood ethanol
is zero; the unsourced mortality logit; ABIC computed with the patient's age replaced by
a constant; creatinine missing as a state so that MELD carried no renal term; the Lille
score named in the documentation and never implemented; the Shiny app carrying a second,
different copy of the model; and 19 of 61 PMIDs resolving to the cited paper. Two
independent runs converging on that list is the strongest statement this log can make
about v1.

**What the second session verified on this version.** The model was run end to end from a
clean checkout (exit 0, 47/50 targets, the same three misses listed in §5), the reference
list was re-checked with `scripts/validate_refs.py` (102/102), and the Shiny app was
re-tested in `testServer` across three input sets (48/48 renders, no errors). The
STOPAH figures quoted in §4 reproduced exactly: 28-day mortality 16.6 % on prednisolone
against 18.9 % on placebo, 90-day 31.2 % against 31.0 %, serious infection 23.3 % against
7.7 %, 38.9 % Lille non-responders, and six-month survival 74.0 % against 49.4 % by
responder status.

**One defect was found and fixed.** The output paths were hard-coded as
`alcoholic-liver-disease/...`, so running `Rscript ald_mrgsolve_model.R` from inside the
model's own directory aborted with a file-connection error after the full run had
completed — twenty-five minutes of computation, and the calibration table never written.
The paths now resolve relative to wherever the script is run from, and the run was
repeated from both locations.

**Why this version was kept.** The other session's v2 missed, by its own calibration, the
three results this one reproduces: 90-day mortality (23.5 % against about 29 %), the
proportion of Lille non-responders (13 % against about 40 %), and their six-month
survival (77 % against 25 %). Its patients recovered too completely once they stopped
drinking, so deaths concentrated in the first four weeks. The flare switch and the
competing-hazard structure in this version are what carry those results, and they are the
reason it stays.

**What the other session had that this one does not, for the next pass.** Four
mechanisms are worth importing, and one of them bears directly on the first miss in §5:

- *Regenerative capacity as a slow state gated by the fibrosis stage*, so a scarred liver
  has no reserve and suppressing inflammation for four weeks does not restore it
  (Dubuquoy 2015). This is what makes hepatitis on established cirrhosis the lethal
  phenotype rather than a more severe version of the same thing.
- *Hepatocellular function separate from hepatocyte mass* — the TGF-β1-driven HNF4α P2
  switch (Argemi 2019) — driving bilirubin excretion, clotting factor and albumin
  synthesis, and the hepatocyte ALT content, so the rising AST/ALT ratio emerges instead
  of being a target to hit.
- *The albumin-bound delta bilirubin fraction* (Weiss 1983), which sets the slow tail of
  jaundice resolution and therefore the shape of the day-7 Lille signal.
- *An established renal injury state* giving an explicit hepatorenal mode of death. This
  is the obvious place for N-acetylcysteine to act — Nguyen-Khac 2011 reported fewer
  hepatorenal deaths (9 % against 22 %) alongside the one-month survival difference — and
  the absence of any renal mechanism is why NAC does nothing in this model (§5, miss 1).

A note on cost: the other session's day-scale model with a separate hour-scale ethanol
sub-model runs a twenty-year natural history in seconds, where this one takes about
twenty-five minutes for its full script. If the mechanisms above are imported, that
separation is worth importing with them.

## 6. Map changes

- All 20 inhibition edges were drawn with `dir=back`, which reverses the arrow so that the map showed the target acting on the inhibitor. They now use `arrowhead=tee` in the correct direction, in red.
- A new cluster ⑪ documents the 34 ODE states of v2 grouped by subsystem, and draws the three loops — the DAMP flare switch, the cytokine cholestasis term and the competing hazards — with the equations that implement them.
- Drug annotations corrected to the v2 pharmacokinetics (filgrastim ka 0.22/h; anakinra CL 7.6 L/h, t½ 3.3 h).
- Re-rendered to SVG and 150 dpi PNG.

## 7. References

The v1 list had 61 entries of which 19 resolved to the paper cited. It was rebuilt from scratch: every candidate was found by title search on PubMed E-utilities, and the citation (first author, year, journal, volume, pages) was generated from the fetched record rather than typed. The result is **102 references in 13 sections, 102/102 verified**, covering epidemiology and natural history, guidelines, ethanol metabolism, oxidative stress and cell death, the gut-liver axis, the inflammasome, neutrophils, fibrosis, prognostic scores, the corticosteroid trials and meta-analyses, the other treatment trials, the infection literature, and the pharmacokinetic sources for all five drugs.

## 8. Files

| File | State |
|---|---|
| `ald_mrgsolve_model.R` | v2.0 — 34 ODE states, 11 scenarios, virtual trial, 50 calibration targets |
| `ald_calibration.csv` | new — one row per target with source, range, model value, pass/fail |
| `ald_shiny_app.R` | rewritten — 9 tabs, reads the model out of the R file instead of embedding a copy |
| `ald_scenarios.png`, `ald_natural_history.png`, `ald_calibration.png` | new figures |
| `ald_qsp_model.dot` / `.svg` / `.png` | corrected and re-rendered |
| `ald_references.md` | rebuilt — 102/102 verified |
| `README.md` | rewritten for v2 |

## 9. Disclaimer

This model is for research and teaching. It is not a clinical decision tool, and nothing in it is advice about alcohol consumption or about treating liver disease. Severe alcohol-associated hepatitis is a life-threatening illness managed by clinicians.
