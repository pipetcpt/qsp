# Allergic Rhinitis QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8 `testServer` + headless Chromium (Playwright), Graphviz, PubMed E-utilities |
| Model version | v1 (2026-07; 25 states, days/hours mixed) → **v2** (23 ODE states, hours; rebuilt) |
| Verdict | **FAIL → PASS (v2).** v1 did not parse or compile. Once patched to run it had no steady state, and three of its four drugs had no effect on symptoms. v2 passes 26/27 calibration and held-out checks; 1 held-out miss is recorded. Shiny: 36/36 renders under 3 input sets, all 7 tabs viewed in Chromium. References: 86/86 PMIDs verified (v1: 16/60). |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | Sourced v1 as shipped, then patched it until it ran. | v1 failed in the `$INIT @annotated` parser (`name = value : text`). Once that was fixed, the C++ build failed on `capture` lines in `$TABLE` that also listed compartments. |
| ODEs | Ran the patched v1 for 84 days with no drug; checked units against the cited drug labels. | No fixed point: blood eosinophils went from 300 to 0.37 /µL and free IgE from 50 to 80 with no drug, and mast-cell-bound IgE saturated at 1.0. See §2 for the PK unit errors. |
| Scenarios | Ran all 7 v1 scenarios. | The allergen was a single pulse on day 28, so every arm had the same week-12 TNSS (0.99). Fluticasone changed peak TNSS by 0.00001. Omalizumab lowered free IgE but not TNSS. |
| Calibration | v2: 27 checks in `ar_validate()` (16 fitted, 10 held out, 1 structural), written to `ar_calibration.csv`. | 26/27 pass. |
| Shiny | All 12 outputs forced under 3 input sets in `testServer`, including all four drugs together, no drug, a 14-day season and extreme IgE/eosinophil inputs. Then launched the app and opened every tab in Chromium. | v1 embedded a second copy of the v1 model (did not compile) and needed `shinydashboard`/`DT`. v2: 36/36 renders, 0 errors, 7 tabs. |
| Map | Checked edge direction and inhibition semantics; checked labels against the v2 model. | One reversed drug edge (PAF receptor → rupatadine). The INCS → mucosal mast-cell inhibition was missing. Edge labels were invisible (`splines=ortho`) and there was no legend. All fixed; SVG and 150 dpi PNG re-rendered (167 nodes, 13 clusters). |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | 44/60 failed: wrong PMIDs, papers that do not exist as cited, an entry with no PMID, and off-topic entries (adaptive trial design, p53 in cancer, COPD anticholinergics). All were corrected or replaced, and 25 calibration sources were added: 86/86 verified. |

## 2. Defects found in v1
1. The model did not parse (`$INIT` annotation format) or compile (`capture` syntax in `$TABLE`; compartments captured).
2. **No steady state.** Blood eosinophils fell from 300 to 0.37 /µL, nasal eosinophils from 10 to 0.32, and free IgE rose from 50 to 80, all with no allergen or drug.
3. **Fluticasone ignored its dose.** The ODE added a constant `KA_FP × 200` term at all times, so FP was "on" in every arm. Dosing events added 450 "nM" per day on top. Local FP reached 600, and the GR effect only touched cytokines that barely fed into symptoms.
4. **PK unit errors.**
   - Montelukast CL was 45 L/h with V 10 L (t½ 9 min). The label value is 45 mL/min.
   - Omalizumab CL was 0.14 mL/h; the observed value is about 7 mL/h (Hayashi 2007). As a result its concentration climbed without plateau.
   - Cetirizine V was 70 L and CL 7 L/h, against observed V/F of about 35 L and CL/F of about 2.7 L/h.
5. **One allergen pulse** on day 28 instead of a pollen season, so all 7 arms ended week 12 at the same TNSS (0.99).
6. Montelukast, fluticasone and omalizumab had no effect on TNSS. The calibration claims in the header ("FP −35–40 %", "montelukast −20–25 %") were never produced by the code.
7. The Shiny app ran its own embedded copy of the model and required `shinydashboard` and `DT`.
8. 44/60 references were wrong. Several key-evidence citations in the README pointed to papers that do not exist (e.g. "Meltzer 2000 omalizumab PAR", "Bernstein dupilumab NEJM 2019").

## 3. What v2 changed
| Item | v2 | Source |
|---|---|---|
| Structure | 23 ODE states in hours. Daytime pollen exposure (07:00–19:00) over a 56-day season. Every turnover is written as k·(target − X), so the off-season state is an exact fixed point (1-year drift 0). | — |
| Cetirizine | ka 3/h, CL/F 2.7 L/h, V/F 35 L. Competitive H1 antagonism by unbound drug (fu 0.07, Ki 6.3 nM). | Lefebvre 1988; Horsmans 1993; Gillard 2002 |
| Montelukast | ka 0.9/h with a 1 h lag, CL/F 4.1 L/h, V/F 17 L. Apparent CysLT1 Kb 8 ng/mL on total plasma concentration (fitted). | Cheng 1996; Zhao 1997 |
| Fluticasone | Mucosal amount (t½ 7 h) → GR occupancy → GR genomic effect (t½ 7 h). This suppresses nasal Th2 cytokines, mucosal mast-cell recruitment (priming) and tissue eosinophil survival. | Bascom 1988; LaForce 1994 |
| Omalizumab | SC depot (F 0.62); 1:1 binding with KD 1.07 nM; drug CL 7.32 mL/h; IgE CL 71 mL/h; complex CL 13.2 mL/h; V 5.9 L. Mast-cell FcεRI-IgE follows free IgE (t½ 10 d, assumed). | Hayashi 2007; MacGlashan 1997 |
| Symptoms | Four items (0–3). Each is driven by four inputs: an H1 share; a non-H1 mast-cell mediator share (PGD2, kinins, neuropeptides, which antihistamines cannot block); a CysLT1 share; and a late-phase eosinophil share. Nasal hyper-responsiveness scales the drive. Mapping is 3·tanh(d/3). | Naclerio 1983/1985; Connell 1969 |
| Trial layer | Placebo (expectation) response, max 30 % with t½ 3 d. Run-in on days 7–14, randomisation on day 14, comparison on days 14–28. Omalizumab and its own placebo arm start 4 weeks before the season. | Carr 2012; Casale 2001 |
| Driver | `ar_run`, `ar_trials`, `ar_components`, `ar_onset`, `ar_pk`, `ar_steady_check`, `ar_validate`, `main_ar` → `ar_calibration.csv`, `ar_validation_output.txt` | — |

## 4. Key v2 results (placebo-adjusted TNSS, 0–12, weeks 1–2)
- Cetirizine −0.91, fluticasone −1.94, montelukast −0.58. Wilson 2004 reports, as % of the maximum score: LTRA 5 %, antihistamine 7 %, INCS 17 %. The model gives 4.8 %, 7.6 % and 16 %.
- Omalizumab 300 mg q4w: −22.8 % over the season (Casale 2001: −23 %). Free IgE nadir is 1.2 % of baseline, total IgE rises 4.3-fold, and mast-cell FcεRI-IgE is 3 % of baseline at 12 weeks.
- Profiles by class: cetirizine acts on sneezing, itch and rhinorrhoea, with almost no effect on congestion (ratio 0.03). Montelukast acts only on rhinorrhoea and congestion. FP beats cetirizine on sneezing (1.4×), consistent with Weiner 1998.
- FP onset: −0.45 on the first full post-dose day, rising to −2.2 by day 7. Cetirizine works from day 1.
- Untreated peak-season TNSS is 8.4. Blood eosinophils rise 1.75× in season, and FP lowers nasal eosinophils to 44 % of placebo.

## 5. Remaining misses and limits
- **Miss (held out): AH + INCS vs INCS alone = −0.82.** Ratner 1998 found no significant difference, and in Carr 2012 adding azelastine to FP gained −0.3. In the model, FP cuts the daytime H1 drive (histamine × nasal hyper-responsiveness) by about 60 %. Cetirizine still removes almost as much sneezing on FP as it does alone (−0.34 vs −0.38). The reason is that on placebo the daytime item scores peak near the 0–3 ceiling, where the soft cap compresses the antihistamine effect. A deterministic single patient cannot reproduce both the trial effect sizes and sub-additivity. Making FP's upstream effect large enough pushed FP alone to about −3.7, outside every trial estimate. The combination results (cet+FP −2.76, triple −3.33) are therefore probably optimistic.
- One deterministic patient: responder rates and between-patient variability are not modelled. The trial effect sizes are reproduced as mean differences only.
- Cetirizine Cmax is 259 ng/mL against 337 observed: the 1-compartment model trades Cmax for t½. Montelukast t½ is 2.9 h against an apparent 4.9 h.
- The mast-cell FcεRI t½ (10 d) is an assumption; the basophil value is about 3 d. Allergen-specific IgE does not rise in season. Unbound fractions are label values that could not be checked against an abstract.
- Perennial AR, allergen immunotherapy, dupilumab and decongestants appear in the map only; they are not simulated.
