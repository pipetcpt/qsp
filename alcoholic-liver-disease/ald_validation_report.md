# Alcohol-associated liver disease QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026-12-09, "22 ODE compartments, 7 scenarios") → **v2.0** (this validation, 41 ODE states, days) |
| Verdict | **v1: fail.** It did not compile at all, and when the compile errors were patched away nothing underneath them worked: no state was at a steady state, the 7 "scenarios" differed only by fixed drug concentrations assigned as initial conditions, the event-building code was dead and referred to undefined objects, and the mortality read-out was an invented logistic curve. **v2 passes with seven recorded misses** (§5): 53 of 60 targets are within range. |

---

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | v1 run as shipped (`Rscript ald_mrgsolve_model.R`). v2 runs the same way (~8 s, ~25 s at `ALD_POP_N=30`): structural checks, ethanol PK, natural history, a virtual population with 13 treatment arms, drug PK, a 60-target calibration table written to `ald_calibration.csv`, and a scenario table. | v1 **did not build**; v2 runs end to end |
| ODEs | Units (days throughout; g, g/L, mg/dL, U/L, pg/mL, EU/mL, mmHg, %). Fixed point of the healthy liver held for 5 years. Every rate constant traceable to a source or labelled as an assumption in the `@annotated` block. | healthy drift 1.3 × 10⁻⁹ (§3) |
| Calibration | 60 targets: structural (4), ethanol PK and CYP2E1 (5), natural history (9), trial baseline (3), STOPAH (9), meta-analyses (2), the Lille model (5), N-acetylcysteine (4), pentoxifylline (2), IL-1 blockade (5), G-CSF (2), transplantation (2), continued drinking (1), prognostic scores (2), drug PK (4). Trial baselines are model output, not inputs. | **53/60** within range |
| Shiny | 13 outputs forced in `shiny::testServer` under 3 input sets plus the two action buttons (44 renders). The app was then launched and all 10 tabs opened in headless Chromium. | 44/44 renders; 0 `shiny-output-error`; 0 page errors |
| Map | DOT read against the v2 ODEs; three clusters added for the v2 state variables, the feedback loops and the two mechanisms v1 did not have; re-rendered to SVG and 150 dpi PNG. | 294 nodes, 13 clusters |
| References | `python3 scripts/validate_refs.py alcoholic-liver-disease/ald_references.md`, then every entry read for topical relevance. | v1 **19/61**; v2 **88/88** |

---

## 2. What was wrong with v1

### It did not run

`Rscript ald_mrgsolve_model.R` failed at the build step with 13 compiler errors of the
form `error: assignment of read-only reference 'KC'`: the model clamped its own
compartments inside `$ODE` (`if (KC < 0.1) KC = 0.1;`), which mrgsolve does not allow.
Nothing downstream of the build had ever been executed.

### Underneath the build errors

1. **No state was at a steady state, and the declared baselines were not the model's
   baselines.** With no alcohol the ROS equation settles at 0.26 (declared 1.0),
   glutathione at 14.4 mM (declared 5.0), endotoxin at 0.13 (declared 1.0), Kupffer
   activation at 0.37 (declared 1.0) and bilirubin at 0.3 mg/dL (declared 1.2). Every
   simulation therefore began with a transient that had nothing to do with the disease.
2. **Dosing did not exist.** `build_events()` was never called by anything. It used
   functions that are not part of mrgsolve (`eventd()`, `add()`, `evd()`) and referred to
   an undefined object `Vc_GCSF_dose`. In the code that actually ran, the "treatments"
   were constant drug concentrations assigned as initial conditions to PK compartments
   that then decayed away — a 40 mg daily prednisolone course was represented as a single
   starting value of 200 ng/mL.
3. **The scenarios were not the scenarios they were labelled.** Abstinence was encoded by
   changing `k_etoh_elim`, the *elimination* rate constant, which does nothing at all when
   blood ethanol is zero — so S2 through S7 differed only by which `Emax` was non-zero.
   S6 (G-CSF) set `Emax_GCSF = 1.8`, but the effect expression was
   `1 + Emax_GCSF·GCSF_C/(EC50+GCSF_C)` with `GCSF_C` fixed at 0, so S6 was numerically
   identical to S4. The regeneration term then divided by `Emax_GCSF`, so the parameter
   appeared in a denominator in the arm where it was meant to act.
4. **The mortality read-out was invented.** `prob_d90 = 1/(1+exp(3.5 − 0.18·MELD))` appears
   nowhere in the literature; at the model's own baseline MELD of 24 it returns 69 %
   90-day mortality where the reported figure is about 30 %. `ABIC` was computed as
   `40·0.1 + BILI·0.08 + INR·0.8 + 1.0·0.3`, i.e. with the patient's age replaced by the
   constant 40 and creatinine by the constant 1. Creatinine was not a state at all, so
   MELD was evaluated with `log(1.01)` in the renal term: a model of a syndrome whose
   commonest mode of death is hepatorenal failure had no kidney in it.
5. **The Lille score, named in the README and in the map, was not implemented anywhere.**
6. **A `$GLOBAL` macro referenced an undefined symbol** (`CREA`), and the fibrosis
   equation regressed collagen at a constant rate even at zero fibrosis, held back only
   by the clamps that stopped the model compiling.
7. **The Shiny app carried a second, silently different copy of the model** (14 states
   instead of 22, different initial conditions), so the dashboard and the model file did
   not agree about the patient.

### References

19 of 61 PMIDs resolved to the cited paper. The MELD citation pointed to a rat
fatty-liver paper, the Garg G-CSF citation to a trial of water exchange during
colonoscopy, the anakinra citation to a COVID-19 case report, and the Spahr G-CSF
citation to an HLA association study (the correct PMID differs from the cited one by a
single digit). Two citations had trial names appended to the title field
(`... (STOPAH)`, `... (NAC group)`), and one "GALA trial" entry conflated a G-CSF trial in
acute-on-chronic liver failure with a rifaximin trial of the same acronym.

---

## 3. What v2 is

41 ODE states in days. Within-day ethanol kinetics are handled by a separate hour-scale
sub-model (`etoh_mod`, Michaelis–Menten elimination) whose results enter the day-scale
model as explicit daily exposure metrics, so hours and days are never mixed inside one
ODE system.

| Layer | States |
|---|---|
| Exposure and metabolism | CYP2E1 induction, glutathione, gut permeability, portal endotoxin |
| Innate immunity | activated macrophages, TNF-α, IL-1β, CXCL8, hepatic neutrophils, blood neutrophils, immune paresis |
| Parenchyma | viable hepatocyte mass, progenitor/ductular index, regenerative capacity, hepatocellular function, steatosis, TGF-β1 |
| Fibrosis and portal pressure | activated stellate cells, collagen proportionate area, HVPG |
| Laboratory | ALT, AST, bilirubin, delta (albumin-bound) bilirubin, clotting factor activity → INR, albumin, creatinine, established renal injury |
| Drug PK/PD | prednisolone (gut, central, peripheral, effect site), cumulative glucocorticoid exposure, N-acetylcysteine, pentoxifylline (gut, central), anakinra (depot, central), filgrastim (depot, central), canakinumab |
| Outcome | cumulative hazards for liver failure, serious infection and infection-related death |

Five things in v2 do the work that v1 could not do:

1. **Hepatocellular function is separate from hepatocyte mass.** TGF-β1 drives a loss of
   HNF4α-dependent synthetic function independently of cell death (Argemi 2019), and it is
   the product of the two — mass × function — that sets bilirubin excretion, clotting
   factor synthesis, albumin synthesis and the hepatocyte ALT content. That last link is
   why the AST/ALT ratio rises as the syndrome becomes severe instead of being imposed.
2. **Regenerative capacity is a slow state, not an instantaneous function of the current
   signal.** It is held down by TGF-β1 and by the fibrosis stage, so a scarred liver has no
   reserve and suppressing inflammation for four weeks does not restore it (Dubuquoy 2015).
3. **Jaundice has a fast and a slow component.** Cytokines downregulate the canalicular
   export pumps — reversible within days — on top of the loss of functional liver mass,
   which is not. The fast component is what falls in the first week of treatment and what
   the day-7 Lille score reads; the albumin-bound delta fraction (Weiss 1983) is why total
   bilirubin then falls slowly.
4. **Retained bile pigment feeds back.** Above 8 mg/dL it is hepatotoxic and
   pro-inflammatory (saturating, so the loop gain is bounded). This is what keeps the
   syndrome going in a patient who has already stopped drinking — in v1, stopping alcohol
   removed every driver at once.
5. **Glucocorticoids carry a cost with a different time course from their benefit.**
   A cumulative exposure index downregulates receptor signalling, so the
   anti-inflammatory effect of a 28-day course wanes, while the immunosuppression it
   produces outlasts the course — which is why serious infections in treated patients
   cluster after treatment has finished (Vergis 2017).

Every patient is generated by simulating a drinking history (`run_course`), never by
typing laboratory values into `$INIT`; admission values are model output. Drugs are given
as real `ev()` records at their licensed or trial regimens.

### Structural checks

| Check | Result |
|---|---|
| Healthy liver, 5 years, maximum relative drift of 38 non-hazard states | 1.3 × 10⁻⁹ |
| Healthy liver: ALT 25 U/L, MELD 6.43, 5-year liver-related survival 100 % | exact |
| Ethanol: peak 106 mg/dL after 0.8 g/kg; elimination 14.8 mg/dL/h, 26 mg/dL/h at 2.5-fold CYP2E1 induction | within the reported ranges (Jones 2010) |

---

## 4. Calibration

Full table in `ald_calibration.csv` (one row per target, with the source and the accepted
range). **53 of 60 targets are within range.** Highlights:

| Target | Observed | Model |
|---|---|---|
| Median MELD at admission | 23.5 (IQR 20.5–27.8) | 21.2 |
| 28-day mortality, no glucocorticoid | 16.7 % | 20.6 % |
| 28-day mortality, prednisolone | 14.3 % | 17.6 % |
| Odds ratio for 28-day death, prednisolone | 0.72 (0.52–1.01) | 0.82 |
| Hazard ratio for 28-day death, corticosteroids (meta-analysis) | 0.64 (0.48–0.86) | 0.84 |
| 6-month mortality difference, corticosteroids vs control | no significant difference | −3.8 points |
| Serious infection, no glucocorticoid / with prednisolone | 7 % / 13 % | 6.7 % / 11.4 % |
| Odds ratio for 28-day death, pentoxifylline | 1.07 (0.77–1.49) | 0.95 |
| 90-day mortality, anakinra + zinc | 30 % | 23.4 % |
| Difference vs prednisolone with the Lille stopping rule | +20 points | +3.5 points |
| 28-day mortality difference, canakinumab vs placebo | no clinical benefit | −0.4 points |
| Odds ratio for 90-day death with G-CSF (European trials) | 1.89 (0.90–3.98) | 1.03 |
| Steatosis after 20 years at 40 / 120 g/day | most drinkers steatotic | 22 % / 61 % |
| Fibrosis after 20 years at 40 g/day, typical susceptibility | no significant fibrosis | 3.7 % CPA |
| Portal endotoxin at 120 g/day | about 5-fold | 3.6-fold |
| AST/ALT ratio at admission | above 2 | 1.96 |
| Prednisolone peak after 40 mg orally / half-life | 600–900 ng/mL (accepted 450–1100) / 2.5–3.5 h (accepted 2.0–4.5) | 501 ng/mL / 3.8 h |
| Anakinra peak after 100 mg subcutaneously | 1500–3000 ng/mL | 1494 ng/mL |

The treatment ordering the model produces — glucocorticoid better than nothing at 28 days
with the benefit fading and infections rising; pentoxifylline, anakinra, canakinumab and
G-CSF all close to null; early transplantation much better than any drug — is the ordering
the trials report, and in v2 it comes from the mechanisms rather than from an assigned
effect size per arm.

---

## 5. What the model does not reproduce

Seven targets are outside range, and they share one cause: **the model's patients recover
too completely once they stop drinking, so deaths are concentrated in the first four weeks
and almost nobody stays ill for months.**

1. **90-day mortality without glucocorticoid: 23.5 % against about 29 %.** The model's
   28-day figure is right; the extra deaths between day 28 and day 90 are missing.
2. **Day-7 Lille score above 0.45 in 13 % of treated patients against about 40 %**, and
3. **6-month survival in those non-responders 77 % against 25 %.** Non-response in the
   model is a milder phenomenon than it is in patients: a model non-responder is simply
   slower, not someone on a different trajectory. The Lille score still ranks the patients
   correctly (Spearman 0.57 against 6-month death), so the score is informative in the
   model, but its prognostic separation is far too narrow.
4. **Early transplantation gains 4.8 survival points in non-responders against the
   reported +54.** This is item 3 restated: the comparator does not die.
5. **Prednisolone + N-acetylcysteine is indistinguishable from prednisolone alone**
   (−0.2 points at 1 month, against the reported −16). NAC acts in the model only through
   glutathione and the oxidative arm of hepatocyte death, which is a small share of the
   killing once the patient is abstinent. The reported effect is large, was not durable in
   the trial itself, and the model gives no mechanism for it.
6. **180-day mortality on anakinra + pentoxifylline + zinc: 22.5 % against 32.1 %** — the
   same shortfall as item 1, since this arm is close to supportive care in the model.

Two further limits are worth stating. The model is deterministic: a virtual trial arm is
the mean of per-patient survival probabilities, not a simulated event count, so it has no
sampling variation and no confidence intervals. And zinc is carried in the scenario names
but has no quantified effect anywhere in the model; the anakinra-plus-zinc arms are
anakinra arms.

What the next validation of this model should do is make non-recovery a real state rather
than a slow one — a patient whose established renal injury, immune paresis and arrested
regeneration keep them on the high branch for months — and re-check items 1–4 together,
because they are one defect seen four ways.

---

## 6. Map changes

- Cluster ⑪ lists the 41 ODE states of the model file, so the map can be read against the
  code.
- Cluster ⑫ names the feedback loops that carry the treatment effects: the cholestatic
  loop, the necrosis/DAMP loop, the gut–liver loop, regeneration arrest, hepatocellular
  failure, the glucocorticoid trade-off, the hepatorenal loop and the reversible transport
  block.
- Cluster ⑬ holds what v2 added: canakinumab, the prednisolone effect site, early
  transplantation, and zinc marked as an adjunct with no quantified effect.
- The prednisolone, G-CSF, pentoxifylline and anakinra PK nodes were checked against the
  v2 parameter block; the existing labels agreed with the code and were left alone.
- Re-rendered: 294 nodes, 13 clusters.

---

## 7. References

88 entries in 18 sections. The list was rebuilt rather than repaired: each intended paper
was found through PubMed E-utilities and the citation generated from the returned record,
so the title, authors, journal, year and pagination cannot drift from the PMID. All 88
were then re-verified with `scripts/validate_refs.py` (88/88) and read for relevance.
Every source named in the calibration table is in the list.

---

## 8. Files

| File | State |
|---|---|
| `ald_mrgsolve_model.R` | v2.0 — 41 ODE states, 2 models (hour-scale ethanol PK and the day-scale disease model), 14 scenarios, 60 calibration targets |
| `ald_calibration.csv` | new — the calibration table, one row per target |
| `ald_shiny_app.R` | 10 tabs, sources the model file so there is only one copy of the equations |
| `ald_qsp_model.dot` / `.svg` / `.png` | updated and re-rendered (150 dpi) |
| `ald_references.md` | rebuilt, 88/88 verified |
| `README.md` | updated for v2 |

---

## 9. Disclaimer

This model is for research and teaching. It is not a clinical decision tool, and nothing
in it is medical advice or advice about alcohol consumption. Severe alcohol-associated
hepatitis is a life-threatening illness that is managed by clinicians.
