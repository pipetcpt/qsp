# CIDP QSP Model — Validation Report

**Disease:** Chronic Inflammatory Demyelinating Polyradiculoneuropathy (CIDP)
**Directory:** `cidp/`
**Validation date:** 2026-12-15
**Validator:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Verdict:** **FAIL (v1) → PASS (v2 rebuild)**

Tooling used: R 4.4 with mrgsolve 2.0.1 (ODE compile + simulation), Graphviz `dot`
(map rendering), Chromium/Playwright (Shiny rendering), PubMed E-utilities via
`scripts/validate_refs.py` (reference verification).

---

## 1. Summary

The original CIDP model could not be used at all: **it never compiled**. Four
symbols were referenced in `$ODE` but declared nowhere, and a `$TABLE` capture
clashed with a `$MAIN` local. Once those were patched by hand so that it would
build, the model's central behaviour was wrong in the one way that matters most
for a chronic autoimmune disease — **the untreated patient recovered
spontaneously**, remyelinating to near-normal within six months. Separately, the
Shiny dashboard **administered no drug in any scenario**, so all six of its
"treatment arms" were numerically identical to the untreated run, and **51 of 55
PubMed identifiers in the reference file were wrong**.

All four deliverables have been rebuilt. The v2 model compiles, is initialised
exactly on its own chronic disease fixed point, reproduces the defining
behaviours of CIDP (no spontaneous remission; rapid IVIG response; relapse on
withdrawal; drug-free remission after sustained corticosteroid exposure;
rituximab effective in IgG4 nodopathy but not in classic CIDP), and matches a
majority of the quantitative trial anchors.

---

## 2. v1 defects found

### 2.1 The model did not compile (blocking)

```
66:11: error: redefinition of 'capture {anonymous}::IgG_conc'
30:10: note: 'double {anonymous}::IgG_conc' previously declared here
391:40: error: 'SCIG_dose_rate' was not declared in this scope
392:18: error: 'ka_IVIG_rate'   was not declared in this scope
425:15: error: 'PLEX_Comp_rm'   was not declared in this scope
428:16: error: 'IVIG_AntiIg_rate' was not declared in this scope
make: *** [v1test-mread-source.o] Error 1
```

Nothing in `cidp_mrgsolve_model.R` had ever been executed. The scenario tables,
the dose–response analysis and the six ggplot figures below the model block
could not have been produced.

### 2.2 Untreated CIDP cured itself

After patching the compile errors, the whole inflammatory cascade
self-extinguished. The initial conditions were written as severity-scaled
constants (`Th1_0 = 1.0 + 0.8 * CIDP_SEVERITY`, etc.) that were **not fixed
points of their own equations**. For `Th1` the production term evaluated to
≈0.047/day against a loss of 0.176/day, so Th1 collapsed from 2.2 toward 0.6
regardless of severity, dragging macrophages, complement and antibody down with
it. The result was an untreated patient whose demyelination reversed and whose
disability normalised — the opposite of the disease being modelled. There was no
self-sustaining autoreactive loop anywhere in the model, so chronicity was
structurally impossible.

### 2.3 The Shiny app never administered a drug

`run_ode()` accepted an `extra_events` argument, never used it, and called
`deSolve::ode()` with no `events`. All drug compartments were initialised to
zero and had only elimination terms, so they stayed at zero forever; the
treatment flags multiplied zero concentrations. Scenarios 1–6 on the "Scenario
Comparison" tab were therefore the same curve drawn six times. The app also
duplicated the ODE system in a second language, so it carried every v1 modelling
defect independently.

### 2.4 Pharmacokinetic and mass-balance errors

| Problem | Consequence |
|---|---|
| `dxdt_IVIG_C2 = IgG_dist - Q_IgG*(IVIG_C2-IVIG_C1)/Vd_IgG2` | Double-counted distribution with inverted sign; the two-compartment IgG system was not mass-balanced, and the flux leaving the central compartment was never divided by its volume. |
| `CL_CS/24.0 * CS_PLASMA` used as an elimination rate constant | Prednisolone half-life ≈3 **days** instead of ≈3 hours. |
| `rate = -2` on every `ev()` without a corresponding `D_` duration in `$MAIN` | Modelled-duration infusions with no duration: a runtime error. |
| IVIG dosed as `2 g/kg × 70 kg / 3.5 L` straight into a g/L state | Peak total IgG ≈52 g/L against a realistic 25–35 g/L. |
| `FcRn_Km = 12.0` g/L with baseline IgG 12 g/L | The "normal" patient sat at half-maximal FcRn saturation, so baseline catabolism was already inflated 2.25-fold. |
| Rituximab depleted B cells only by blocking production | B cells recovered with a 7-day half-life as soon as drug cleared; no memory of depletion, and plasma cells tracked B cells directly. Real CD19 repopulation takes 6–9 months. |

### 2.5 References: 51 of 55 PMIDs wrong

`scripts/validate_refs.py` resolved every PMID against PubMed and compared
titles. Only 4 of 55 matched. The rest pointed at unrelated papers —
`28637183`, cited as Delmont's neurofascin autoantibody paper, is *"NucliTrack:
an integrated nuclei tracking application"*; `18314889`, cited for blood–nerve
barrier disruption, is a 2008 stress-echocardiography appropriateness criteria
document. Several citations in the model's own calibration notes were also
misattributed (PATH credited to "Bril et al., NEJM 2023" rather than van Schaik,
*Lancet Neurol* 2018; the ICE trial credited to "Merkies 2010" rather than
Hughes, *Lancet Neurol* 2008).

### 2.6 Mechanistic map

189 nodes and 12 clusters met the repository's structural standard, and the file
rendered. However **no edge in the file carried `arrowhead=tee`** while 18
carried inhibition semantics in their labels, so every inhibitory interaction
was drawn as an activating arrow.

---

## 3. The v2 rebuild

34 ODE states, time in days, 13 scenarios, plus a 300-patient virtual population
used to emulate the randomised trials.

### 3.1 Three structural decisions

**Chronicity by construction.** The autoreactive T-cell clone sits in a bistable
antigen-release feedback loop: nerve damage releases neo-epitope, which drives
clonal expansion, which drives more damage. The clone has Hill self-amplification
(coefficient 2.4) and density-dependent death. Critically, the patient is
initialised *exactly on the chronic fixed point*: everything downstream of the
clone set point is solved algebraically in `$MAIN`, the barrier/complement/
macrophage triangle by fixed-point iteration, and the clonal gain `kTp` is then
chosen so that the set point is a fixed point of its own equation. An untreated
run is therefore stationary apart from slow axonal attrition.

Placing that fixed point correctly took three attempts and is the single most
delicate part of the model. The first version put it on the unstable middle
branch, so untreated disease fell to the healthy attractor. The second put it on
the upper branch but within a few percent of a saddle-node fold, so any
downstream therapy annihilated the disease state and *every* treatment cured the
patient. Only when the amplification was placed on its saturated branch
(`KT_self = 0.25` against a set point of 0.80) did the fixed point acquire a
restoring force strong enough to be perturbed gradually rather than destroyed. A
constitutive autoantigen supply (`Ag_const`) was also needed: without it, any
therapy that healed the nerve removed the clone's antigen drive and so cured the
autoimmunity, which is not how IVIG behaves.

**Two independent humoral axes.** Complement-fixing IgG1/IgG3 anti-myelin
antibody drives classic CIDP through MAC deposition and macrophage-mediated
internodal demyelination. Non-complement-fixing IgG4 anti-nodal antibody
(anti-NF155/CNTN1/Caspr1) drives paranodal detachment without macrophage-rich
inflammation. They are produced by different plasma-cell compartments: IgG1/IgG3
predominantly by CD20-negative long-lived bone-marrow plasma cells (half-life
~1 year, rituximab-resistant), IgG4 predominantly by CD20-positive short-lived
plasmablasts. This one structural fact is what makes anti-CD20 work in IgG4
nodopathy and disappoint in classic CIDP, and the model reproduces that contrast
rather than being told it.

**Fast reversible vs slow irreversible disability.** Conduction block has two
sources: structural disruption of myelin and node, and a directly reversible
component driven by complement and macrophage attack on the node. The reversible
component has a ~3-day time constant and carries the rapid IVIG and plasma
exchange response — and the rapid relapse on withdrawal. Axon density changes
over months to years and sets the disability floor that no therapy recovers. v1
had a single lumped demyelination state and could not express this distinction.

### 3.2 Scenario results (severity 2, classic CIDP unless stated)

| Scenario | INCAT 0 | INCAT 24 wk | Δ | INCAT 52 wk | CB % | Axon % | CMAP mV | MCV m/s | NfL | Clone |
|---|---|---|---|---|---|---|---|---|---|---|
| 01 Untreated classic | 4.76 | 4.83 | +0.07 | 4.89 | 56.3 | 83.3 | 3.10 | 38.8 | 46.7 | 0.80 |
| 02 IVIG 2 g/kg → 1 g/kg q3w, continued | 4.76 | 3.16 | −1.61 | 3.15 | 23.0 | 85.7 | 5.63 | 47.9 | 22.7 | 0.68 |
| 03 IVIG withdrawn at week 24 | 4.76 | 3.16 | −1.61 | **4.73** | 23.0 | 85.7 | 5.63 | 47.9 | 22.7 | 0.68 |
| 04 SCIG 0.4 g/kg weekly | 4.76 | 3.23 | −1.54 | 3.10 | 23.2 | 85.6 | 5.58 | 47.7 | 23.4 | 0.68 |
| 05 SCIG 0.2 g/kg weekly | 4.76 | 3.70 | −1.06 | 3.65 | 31.5 | 85.2 | 4.96 | 46.4 | 28.2 | 0.71 |
| 06 Prednisolone 60 mg taper | 4.76 | 1.94 | −2.83 | 1.49 | 5.4 | 86.1 | 6.91 | 50.4 | 14.1 | **0.04** |
| 07 Pulsed dexamethasone ×6 | 4.76 | 1.80 | −2.96 | 1.47 | 4.5 | 86.6 | 7.03 | 51.3 | 13.2 | **0.04** |
| 08 PLEX ×5 then IVIG q3w | 4.76 | 3.19 | −1.57 | 4.74 | 23.4 | 85.4 | 5.59 | 47.6 | 22.9 | 0.68 |
| 09 Efgartigimod PH20 SC weekly | 4.76 | 3.66 | −1.11 | 3.59 | 30.1 | 84.8 | 5.03 | 47.2 | 28.2 | 0.74 |
| 10 Azathioprine + prednisolone | 4.76 | 1.69 | −3.08 | 1.39 | 3.5 | 87.0 | 7.13 | 51.5 | 12.9 | **0.04** |
| 11 Rituximab, anti-NF155 nodopathy | 3.90 | 3.14 | −0.76 | 3.66 | 21.6 | 85.3 | 5.69 | 47.6 | 23.1 | 0.73 |
| 12 Rituximab, classic CIDP | 4.76 | 4.43 | −0.33 | 4.52 | 45.9 | 83.7 | 3.85 | 44.0 | 38.7 | 0.76 |
| 13 Untreated nodopathy | 3.90 | 3.91 | +0.01 | 3.91 | 35.3 | 85.0 | 4.67 | 36.1 | 29.4 | 0.80 |

Rows 02 and 03 are the same regimen through week 24 and diverge only on
withdrawal: continued treatment holds at INCAT 3.15, withdrawal returns to 4.73,
within 0.16 points of the untreated trajectory. Rows 06, 07 and 10 reach the
tolerant attractor (clone 0.04) and stay improved after the taper ends — the
model's representation of drug-free remission. Row 12 shows anti-CD20 largely
failing in classic CIDP while row 11 shows it working in IgG4 nodopathy.

### 3.3 Checks against published trials

A 300-patient virtual population carries lognormal variability on severity,
symptom duration, immunotherapy responsiveness and an individual tolerance
drive. Randomised-withdrawal endpoints are scored on patients who met the
trial's own open-label run-in response criterion, as the trials did.

| # | Check | Reported | Model | Result |
|---|---|---|---|---|
| 1 | Model compiles and simulates | — | 34 states, no error | PASS |
| 2 | Baseline total IgG | 7–16 g/L | 9.1 g/L | PASS |
| 3 | Total IgG half-life | ~23 d | 23 d | PASS |
| 4 | IVIG 2 g/kg peak total IgG | 25–35 g/L | 32.5 g/L | PASS |
| 5 | Efgartigimod total IgG nadir | −61 to −65 % | −64 % | PASS |
| 6 | Rituximab CD20+ B cells at 1 month | <10 % | 8.4 % | PASS |
| 7 | Plasma exchange IgG removal per course | 60–80 % | 74 % | PASS |
| 8 | Prednisolone half-life | 3–4 h | 4 h | PASS |
| 9 | Untreated disease does not remit | chronic | +0.07 INCAT/24 wk | PASS |
| 10 | Untreated axonal attrition | ~2–5 %/yr | 3.5 %/yr | PASS |
| 11 | Untreated motor conduction velocity | demyelinating range | 38.8 m/s | PASS |
| 12 | Untreated distal CMAP | reduced | 3.10 mV | PASS |
| 13 | Serum NfL, untreated CIDP | 30–60 pg/mL | 46.7 | PASS |
| 14 | Serum NfL falls with response | yes | 46.7 → 22.7 | PASS |
| 15 | Nodopathy: nodal damage, myelin spared | yes | Nodal 49 %, Myelin 94 % | PASS |
| 16 | Classic: myelin damage dominant | yes | Myelin 73 %, Nodal 82 % | PASS |
| 17 | Drug-free remission is attainable | yes | clone → 0.04 on steroids | PASS |
| 18 | IVIG withdrawal relapses | yes | 3.16 → 4.73 | PASS |
| 19 | Continued IVIG does not relapse | yes | 3.16 → 3.15 | PASS |
| 20 | SCIG dose–response (0.4 > 0.2) | yes | −1.54 vs −1.06 | PASS |
| 21 | ICE responders, IGIV-C @24 wk | 54 % | 63.0 % | PARTIAL |
| 22 | ICE responders, placebo | 21 % | 16.7 % | PASS |
| 23 | ICE relapse after withdrawal | 45 % | 51.9 % | PASS |
| 24 | ICE relapse on continued IGIV-C | 13 % | 0.0 % | **FAIL** |
| 25 | PATH relapse, placebo | 63 % | 47.8 % | PARTIAL |
| 26 | PATH relapse, IgPro20 0.2 g/kg | 39 % | 0.0 % | **FAIL** |
| 27 | PATH relapse, IgPro20 0.4 g/kg | 33 % | 0.0 % | **FAIL** |
| 28 | ADHERE stage B relapse, placebo | 53.6 % | 28.8 % | PARTIAL |
| 29 | ADHERE stage B relapse, efgartigimod | 27.9 % | 0.0 % | **FAIL** |
| 30 | PREDICT remission, pulsed dexamethasone | 40 % | 48.7 % | PASS |
| 31 | PREDICT remission, daily prednisolone | 24 % | 40.3 % | PARTIAL |
| 32 | Plasma exchange short-term response | ~80 % | 51.3 % | PARTIAL |
| 33 | Rituximab response, classic CIDP | ~30 % | 27.7 % | PASS |
| 34 | Rituximab response, IgG4 nodopathy | ~75 % | 35.0 % | **FAIL** |
| 35 | Rituximab works better in nodopathy than classic | yes | 35.0 % vs 27.7 % | PASS |

**24 PASS, 6 PARTIAL, 5 FAIL.**

### 3.4 What the model still gets wrong

**Relapse on active treatment is always zero (checks 24, 26, 27, 29).** This is
one systematic defect, not four. The model is fully deterministic: once a
virtual patient is stabilised on continuing therapy, nothing can destabilise
them. In the trials, relapses on active treatment arise from intercurrent
infection, imperfect adherence, between-occasion pharmacokinetic variability and
measurement noise on an ordinal scale — none of which the model represents. The
model does reproduce end-of-dose wearing-off on q3w IVIG (visible as a sawtooth
in the Shiny comparison tab), but its amplitude stays below the 1-point relapse
threshold. Adding between-occasion variability would be the principled fix and is
left for a future revision rather than patched over with a tuned noise term.

**Rituximab in IgG4 nodopathy is under-powered (check 34).** The model's
nodopathy patient improves by ~1.1 INCAT points after two rituximab cycles,
putting roughly a third of the population over the 1-point threshold against a
reported ~75 %. The direction and the mechanism are right — IgG4 falls because
its CD20-positive source is depleted, and the paranode reassembles — but the
magnitude is short. The reported figure comes from small open-label series in
refractory patients using looser response definitions, so part of the gap is
likely definitional, but the model is conservative here and should be read that
way.

**Corticosteroid remission is too generous (check 31).** Daily prednisolone
produces drug-free remission in 40 % of the virtual population against PREDICT's
24 %. The pulsed-dexamethasone arm is well calibrated; the daily arm is not, so
the model understates the advantage of pulsed dosing.

**Plasma exchange response is under-called (check 32).** 51 % reach a 1-point
improvement at three weeks against a reported ~80 %. The model's PLEX removes
circulating antibody effectively but the residual T-cell-driven macrophage
recruitment keeps conduction block from falling as far as the sham-controlled
crossover data suggest.

### 3.5 Other deliverables

**Mechanistic map** (`cidp_qsp_model.dot/.svg/.png`): 205 nodes, 14 clusters.
50 inhibitory edges now carry `arrowhead=tee` in red rather than being drawn as
activation; a legend states the convention; a new cluster lays out the v2 ODE
structure (bistable clone, dual isotype axes, conduction block vs axonal loss,
rituximab selectivity, FcRn handling). Renders clean under `dot` at 150 dpi.

**Shiny dashboard** (`cidp_shiny_app.R`): rebuilt to source the single mrgsolve
model definition and administer every regimen as real dosing events, so the app
and the model can no longer diverge. 8 tabs. Verified in headless Chromium: all
8 tabs render, 7 plots and 5 tables produced, **0 `shiny-output-error` elements**
and no page errors, and changing the regimen control re-runs the simulation
without error.

**References** (`cidp_references.md`): rebuilt from scratch against PubMed
E-utilities, with every title, author, journal, year and page range taken from
the API response rather than written from memory. 61 references in 11 sections.
`python3 scripts/validate_refs.py cidp/cidp_references.md` reports
**61/61 references verified; 0 need attention** (was 4/55). Several v1 citations
turned out not to exist as described — there is no "ADHERE, *N Engl J Med* 2023"
and no "Mendell 2001 *Arch Neurol* ICE study"; the real records (Allen 2024
*Lancet Neurol* 23:1013-1024 and Mendell 2001 *Neurology* 56:445-9) replace
them.

---

## 4. Files changed

| File | Change |
|---|---|
| `cidp_mrgsolve_model.R` | Full v2 rewrite: 34 ODEs, self-consistent fixed-point initialisation, bistable autoreactive core, dual humoral axes, 13 scenarios, 300-patient trial emulation |
| `cidp_shiny_app.R` | Full rewrite: sources the mrgsolve model, 10 real dosing regimens, 8 tabs |
| `cidp_qsp_model.dot` | Inhibitory edge semantics, legend, v2 model-structure cluster |
| `cidp_qsp_model.svg`, `.png` | Re-rendered |
| `cidp_references.md` | Rebuilt with PubMed-verified identifiers |
| `cidp_validation_report.md` | This report (new) |
| `validation.md` | Row added |
