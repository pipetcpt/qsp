# Acute Kidney Injury QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-10 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and executed), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026-06-28) → **v2** (this validation) |
| Verdict | **v1: fail.** The model object could not even be created (compartments listed in `$CAPTURE`). Once that was patched it compiled, but the model had no steady state at all: with *no insult*, ATP grew without bound, ROS rose above 10⁴, glutathione collapsed and tubular viability fell to 0 within a day, so every scenario — including the untreated control — ended in total loss of kidney function. All seven scenarios gave the same trajectory, so no treatment had any effect. The Shiny app embedded a second, different copy of the model and required undeclared packages. None of the 55 references carried a PubMed link, and spot checks found wrong PMIDs. **v2 passes** the checks below; §4 lists the targets it still misses. |

## 1. What was checked

| Area | Method |
|------|--------|
| Code | v1 was run as shipped, then patched step by step to expose the downstream defects. v2 runs end to end with `Rscript aki_mrgsolve_model.R`: 12 scenarios plus the calibration suite. |
| ODEs | Untreated steady state over 180 days, mass balance of the tubular pools (TUB + INJ + DEAD), unit consistency (hours; mg, µg; mg/L, ng/mL, pg/mL), and parameter provenance — every parameter is either sourced or marked `ASSUMED`. |
| Calibration | 37 targets from KDIGO, cardiac-surgery AKI, sepsis trials, the biomarker literature and the furosemide, NAC, vasopressor, CRRT and cisplatin trials. `aki_validate()` writes them to `aki_calibration.csv`. |
| Shiny | All 16 outputs rendered in `shiny::testServer` across four treatment settings, then the app was launched and all 8 tabs viewed in headless Chromium (no `shiny-output-error`, no page errors). |
| Map | Every edge reviewed for direction, inhibition semantics and agreement with the ODE model, then re-rendered to SVG and 150 dpi PNG. |
| References | `python3 scripts/validate_refs.py acute-kidney-injury/aki_references.md`: each PMID fetched from PubMed and compared with its cited title. |

## 2. Defects found in v1

### Code

1. **The model object could not be created.** 17 compartments were listed in `$CAPTURE`: *"invalid class mrgmod object: compartment should not be in $CAPTURE"*. `source("aki_mrgsolve_model.R")` failed on line 1 of the simulation block, so the file had never been run.
2. **`Init(mod)` does not exist** in mrgsolve (the function is `init`), so the "compartments" banner would have failed as well.
3. **The parameter `KA_FUR` was never declared**; the script worked around it by `gsub()`-ing the absorption rate into the model text before compiling.
4. **Simulations did not finish.** With the stiff, diverging right-hand side, lsoda hit its step limit; even at `maxsteps = 1e6` the 14-day scenarios terminated with *"excess work done on this call"*.

### ODEs

5. **The baseline was not a steady state — there was no steady state at all.** With `isch_sev = 0`, `dxdt_ATP = k_atp_prod*(1) - k_atp_dep*(1)` is a positive constant that does not depend on ATP, so ATP grew linearly for ever. GSH had the same structure and also grew. With an insult, ATP went to −31 by 24 h and −424 by day 14 — a physically impossible negative energy state that then drove the rest of the system.
6. **The redox pair was unstable by construction.** `dxdt_GSH = k_gsh_prod - k_gsh_dep*ROS*GSH` with a constant synthesis term collapses to GSH = 0 as soon as ROS production rises about 33 % above baseline; ROS clearance was proportional to GSH, so clearance then vanished and ROS diverged (118 at 24 h, 15,166 at day 14).
7. **Tubular viability had no lower bound and no mass balance.** TCV fell to 1×10⁻²⁸ within a day of a moderate insult and to the smallest representable double by day 7. There was no injured-cell pool and no regeneration from lost mass, so recovery was impossible.
8. **Serum creatinine fell during AKI.** `CR_elim = (GFR_norm*0.08 + ...)*SCR` with a production term of 0.005 mg/dL/h gave sCr = 0.45 mg/dL at 24 h — half the baseline — while GFR was 10 mL/min. The constants were not tied to a creatinine mass balance (generation ÷ clearance), so the model's central clinical output moved the wrong way.
9. **Every scenario gave the same answer.** In the summary table printed by v1, "IRI alone", "IRI + furosemide", "IRI + NE" and "IRI + NAC" all gave peak sCr 1.04 mg/dL, nadir GFR 0 and min TCV 0. The drug effects were algebraically present but irrelevant once the disease model had destroyed the kidney.
10. **Furosemide dosing was wrong in the scenarios.** The "40 mg IV q12h" arms dosed into `FUR_GUT` (the oral depot) with 60 % bioavailability, and the noradrenaline event `ev(amt=0.1, rate=0.1)` delivered a 1-hour infusion, not continuous support.
11. **Reported units were inconsistent.** `UO_mLkgh` was computed from a dimensionless "diuresis" factor and never from filtered volume; `FE_Na = 100*(1 - TCV*0.9)` gives 10 % fractional sodium excretion in a *normal* kidney (true value ~1 %).

### Shiny app

12. **The app embedded a second, different copy of the model** (different rate constants) instead of sourcing the model file, so the dashboard and the model file could not agree.
13. **It required `shinydashboard` and `DT`**, which are not in the repository's declared stack and were not installed; the app could not start.

### Mechanistic map

14. **Edge labels were never drawn.** `splines=curved` is incompatible with edge labels in `dot`, which warns *"edge labels with splines=curved not supported"*. Every one of the ~180 labels was silently dropped from the published SVG and PNG.
15. **Edge errors.** `sepsis -> RBF "vasodilation → hypoperfusion"` contradicts the measured preservation of renal blood flow in hyperdynamic sepsis (Langenberg 2006, Prowle 2010); `backleak -> sCr "falsely elevated"` (backleak lowers effective clearance, so the rise is real); `GPx4 -> ferroptosis` drawn as an activation when GPx4 restrains it; the glutathione and catalase nodes were labelled "depletion/↓" yet received activating edges from Nrf2; `crrt -> maladaptive repair "early CRRT may limit"` is not supported by AKIKI, ELAIN or STARRT-AKI; `rbf -> peritubular rarefaction` reversed cause and effect.
16. **Nothing connected the map to the ODE model.**

### References

17. **0 of 55 references were verifiable.** None carried a PubMed link (the file used plain `PMID: nnnn` text), and of those checked by title, several PMIDs were wrong — for example Zuk & Bonventre *Annu Rev Med* 2016 was cited as 26768245 (correct: 26768243) and Kashani 2013 as 23388507 (correct: 23388612). Four entries had no identifier at all, and two cited journals that do not match the article (a "Kidney Int 2012; 81:S-133" resveratrol paper; "Woodruff, Nat Rev Nephrol 2019, mathematical modeling of the kidney").

## 3. Changes made (v2)

**Model rewritten: 27 compartments, time in hours, every state starting at its own steady state.**

- **Insults** enter as smooth (tanh) time windows: ischaemia severity and duration, a sepsis signal that decays with a 2-day half-life, and hypovolaemia; cisplatin enters as a dose.
- **Haemodynamics:** MAP from sepsis, hypovolaemia and the noradrenaline effect; renal blood flow from pressure autoregulation below 75 mmHg; oxygen delivery additionally reduced by microvascular shunting in sepsis, which reproduces AKI with preserved renal blood flow.
- **Energy and redox:** ATP equilibrates with oxygen delivery; a hypoxanthine pool accumulates during ischaemia and is oxidised at reperfusion, producing the ROS burst. ROS removal now has a GSH-independent arm (SOD/catalase/peroxiredoxin), and GSH is restored by synthesis and recycling toward normal, so the redox system is bounded instead of collapsing.
- **Tubular mass as three pools** — viable (TUB), injured/dedifferentiated (INJ) and lost (DEAD) — with TUB + INJ + DEAD conserved at 1 to 1×10⁻¹² over a severe insult. Injury has a fast necrotic arm driven by ATP depletion and a slow arm driven by oxidative, inflammatory and toxic stress; injured cells either redifferentiate or die; lost mass regenerates only where it has not been replaced by scar, which is how the model produces a permanent deficit after severe AKI.
- **GFR** from renal blood flow × filtering mass (TUB + 0.2 INJ) × a tubuloglomerular-feedback/backleak term.
- **Creatinine as a mass balance:** generation = baseline sCr × clearance at baseline GFR (≈1.3 g/day), eliminated by GFR plus CRRT, in a volume of 0.6 L/kg — so creatinine now lags GFR instead of falling during AKI. Cystatin C is filtered and additionally raised by inflammation.
- **Urine output** from filtered volume × fractional excretion, where fractional excretion rises with tubular damage and with luminal furosemide delivery; the 6-hourly window function implements the KDIGO urine criterion.
- **Biomarkers:** NGAL induced in injured cells with fast plasma kinetics (peaks within hours), KIM-1 shed more slowly (peaks at 24–48 h).
- **Inflammation:** TNF and IL-6 driven by sepsis, by the cell-death (DAMP) flux and by standing damage, entering the injury and repair terms only through saturating functions, so septic cytokine levels cannot drive the injury terms to arbitrary values.
- **Repair and fibrosis:** repair capacity suppressed by IL-6 and by fibrosis; TGF-β1 → myofibroblasts → interstitial fibrosis, with fibrosis capping regeneration.
- **Drugs:** furosemide (2-compartment, oral or IV, renal clearance and luminal delivery both falling with renal function), noradrenaline (t½ ≈ 2.5 min, Emax on MAP), NAC (IV protocol, raises GSH synthesis), cisplatin (free platinum, kidney uptake and a slow injury-signal transduction state), and CRRT as an effluent-dose clearance for creatinine and cytokines.
- **Helpers:** `aki_sim()`, `fur_ev()`, `nac_ev()`, `ne_inf()`, `cis_ev()`, `uo_window()`, `kdigo_stage()`, `aki_scenarios()` (12 scenarios) and `aki_validate()` (37 targets → `aki_calibration.csv`).

**Shiny app rewritten.** It sources the model file — there is now exactly one model in the directory — and has 8 tabs: patient profile · drug PK · tubular biology · clinical endpoints · biomarkers · scenario comparison · AKI-to-CKD · calibration. It uses only shiny, mrgsolve, ggplot2, dplyr and tidyr. All outputs were exercised in `testServer` and in a browser.

**Map.** `splines=true` so the labels are actually drawn; the 16 defects above corrected; new nodes for the three tubular pools, the hypoxanthine/XO pool and microvascular shunting; inhibition drawn with tee arrows; unsupported treatment claims redrawn as dotted "not modelled / no effect in RCTs" edges; and a 13th cluster that maps the 27 ODE states onto the mechanism nodes. 269 labelled nodes, 13 clusters, 199 edges; 11,233 × 8,004 px at 150 dpi.

**References rebuilt:** 88 entries in 14 sections, 88/88 verified against PubMed, each annotated with the parameter or calibration target it supports.

## 4. Calibration result

Full table in `aki_calibration.csv` (37 targets).

Matches:

- **Model self-consistency:** zero drift over 180 days with no insult; tubular mass conserved at 1 within 1×10⁻¹² through a severe insult.
- **Baseline:** sCr 0.90 mg/dL, eGFR 100, urine output 0.86 mL/kg/h, cystatin C 0.80 mg/L, NGAL 8 ng/mL.
- **Cardiac-surgery AKI** (35 min of ischaemia): peak sCr 1.52× baseline (KDIGO stage 1), back within 10 % of baseline at day 7.1, eGFR fully recovered at 90 days, fibrosis <1 %.
- **Biomarker ordering:** NGAL peaks 5.5 h after the insult at 18× baseline (observed 2–6 h, 10–25×), KIM-1 peaks at 42 h (24–48 h), both well before creatinine.
- **Furosemide:** 40 mg IV gives C0 4.2 mg/L and a terminal half-life of 2.0 h; 1,230 mL of urine in the first 4 h; in established AKI it changes peak sCr by 0.0 % while raising urine output — the null renal effect reported by Cantarovich 2004 and Ho 2010.
- **NAC:** peak plasma 313 mg/L after 150 mg/kg over 1 h; no effect on peak sCr, consistent with ACT and PRESERVE.
- **Sepsis:** nadir MAP 61 mmHg untreated and 75 mmHg on noradrenaline 0.2 µg/kg/min; renal blood flow at the AKI nadir 82 % of normal (AKI without global ischaemia); peak IL-6 389 pg/mL; moderate sepsis gives a 2.5× creatinine rise (KDIGO 2) and noradrenaline lowers peak sCr by 47 %.
- **CRRT:** 25 mL/kg/h effluent lowers sCr to 66 % of the no-CRRT value within 24 h; raising the dose to 40 mL/kg/h leaves tubular damage unchanged (20.5 % vs 20.5 %), as in RENAL and ATN.
- **Cisplatin:** free platinum half-life 0.5 h; peak sCr at day 7.1 at 1.36× baseline after 75 mg/m², in the range reported for a single cycle.
- **Severe AKI:** KDIGO stage 3 by both criteria (urine output 0.49 mL/kg/h at the nadir), eGFR 58 mL/min/1.73 m² and 17 % interstitial fibrosis at 90 days — the AKI-to-CKD transition.

Misses and limitations:

- **Creatinine peaks too early.** In the cardiac-surgery scenario sCr peaks at 25 h against the reported 36–72 h. The injured-cell pool starts to redifferentiate before creatinine has equilibrated; matching both the peak time and a 5–7-day recovery would need a slower, separately parameterised recovery phase.
- **Furosemide raises urine output by 1.6×, not the 2–3× usually reported.** Luminal delivery falls with damage in the model, so diuretic resistance is probably over-stated at this dose. The direction (more urine, no change in recovery) is right.
- **Cisplatin over three cycles loses only 5 % of GFR at 9 weeks**, against the 10–30 % cumulative fall reported by Latcha 2016. Platinum efflux from the kidney may be too fast, or the carry-over of damage between cycles too small.
- **CRRT lowers sCr to 66 % rather than about half at 24 h.** The effluent-to-clearance conversion assumes a sieving coefficient of 1 and ignores access recirculation and downtime.
- **Septic shock at full severity gives a 5.4× creatinine rise**, higher than the 2–3× of typical SA-AKI series; the moderate-sepsis scenario (2.5×) is the one calibrated against them. The model has no dialysis trigger, so very severe cases are not truncated by RRT as they are in the trials.
- **There is no virtual population.** Every scenario is a single deterministic patient, so the model cannot reproduce incidence statistics (for example "20–30 % develop AKI after cisplatin" or "<60 mL/min in 15–30 % of survivors"); it reproduces the trajectory of a representative affected patient instead.
- **Fibrosis is weakly constrained.** No human time course anchors the TGF-β → myofibroblast → fibrosis parameters; they are calibrated only to the qualitative endpoint that severe AKI leaves a permanent deficit and mild AKI does not.
- **Several parameters are assumptions** (marked `ASSUMED` in the model file): the ATP equilibration rate, hypoxanthine accumulation and oxidation rates, the ROS production weights, the injury Hill parameters and the luminal furosemide index. They are calibrated, not measured.
- **Not modelled:** potassium, acid-base, fluid overload, contrast nephropathy, rhabdomyolysis, drug dosing adjustment in renal failure, and mortality.
