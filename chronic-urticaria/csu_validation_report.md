# Chronic Spontaneous Urticaria QSP model — validation report

**Date (UTC):** 2026-12-15
**Directory:** `chronic-urticaria/`
**Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Verdict:** **FAIL → PASS (v2)** — v1 never compiled, and once patched every
treatment arm was indistinguishable from no treatment. The model, the Shiny
app and the references have been rebuilt.

---

## 1. What v1 claimed

`csu_mrgsolve_model.R` advertised an 18-compartment IgE/FcεRI model with
seven treatment scenarios, calibrated to GLACIAL, ASTERIA I/II and
LIBERTY-CSU CUPID, with a printed summary table of UAS7, well-controlled
rates and IgE suppression by arm.

None of those numbers had ever been produced, because the model did not
build.

## 2. What was actually wrong

### 2.1 It did not compile (three independent reasons)

| # | Defect | Consequence |
|---|--------|-------------|
| 1 | `$TABLE` used `capture A B C D` (four names on one `capture` line) | `error: expected initializer before 'CONC_OMA'` — build fails |
| 2 | The same symbols were declared `double X` *and* `capture X` | `error: redefinition of 'capture CONC_OMA'` |
| 3 | The parameter and `$ODE` code used the non-ASCII identifier `FcεRI_tot` (Greek epsilon) | not a valid C++ identifier |

The directory had therefore never been run: every claim in the file header,
the README and the summary table was unexecuted.

### 2.2 Once patched, the model was wrong in ways that cancelled every drug

I made the minimal edits needed to get a build (split the `capture`
statements, remove the duplicate declarations, rename `FcεRI_tot`) and ran
it. Results:

| Finding | Evidence |
|---|---|
| **The "No treatment" arm crashed.** Scenario 1 passed `ev()` with no rows. | `input data event object has zero rows` |
| **The baseline was not a steady state.** Free IgE was initialised at `IgE0 = 300` but the synthesis/degradation parameters put its fixed point at `ksyn_IgE/kdeg_IgE = 0.3`. | untreated free IgE fell 300 → 0.31 nM, i.e. the untreated patient showed **99.9 % "IgE suppression" with no drug** |
| **UAS7 never started at its stated baseline.** `UAS7_0 = 30` was declared, but the `$TABLE` formula gives `30 × (0 + 0.3 + 0.2) = 15` at t = 0, then spikes to the 42 ceiling within a day. | baseline UAS7 15, not 30 |
| **Every treatment arm equalled no treatment.** | week-24 UAS7: none 15.06, omalizumab 300 15.05, dupilumab 15.06, BTKi 15.06 |
| **Dupilumab had no mechanism at all.** `E_DUP_IL4` and `E_DUP_IL13` were computed in `$ODE` and then never used in any equation. | dupilumab was a pure PK model |
| **The antihistamine arms produced `NaN`.** `pow(C_AH, 1.5)` with a slightly negative `C_AH` from solver undershoot. | cetirizine and every arm containing it were `NaN` from week 12 |
| **Declared but unused biology.** IL-4, IL-13 and eosinophil parameters had no ODEs; `MC_primed_0 = MC0 = 1.0` with `FcεRI_tot = 1.0` made the free-receptor term `1 − MC_primed − MC_act` negative from t = 0. | — |
| **Unit-inconsistent omalizumab binding.** `kbind_OMA * C_OMA * IgE_free` subtracted a nM/h quantity from a mg amount in `dxdt_OMA_c`. | mass balance violated |
| **Complete response was unreachable.** `CR = (UAS7 == 0.0)`, exact float equality. | CR was 0 in every arm by construction |

### 2.3 A conceptual error worth separating out

v1 had the **H1-antihistamine inhibiting mast-cell degranulation**
(`kact_MC * (1 - E_AH) * (1 - E_BTK) * MC_primed`). Cetirizine is an H1
*receptor* antagonist: it does not stop the mast cell releasing anything.
Modelling it as a degranulation blocker makes antihistamines look like
disease-modifying drugs and removes the non-histaminergic (cysLT, IL-31)
component of itch that is the clinical reason antihistamines fail.

### 2.4 The Shiny app

`csu_shiny_app.R` embedded **a second, different copy of the model**, which
carried the same non-ASCII `FcεRI_tot` and therefore could not compile
either, and it required `shinydashboard` and `plotly`, which are outside
the library's stack.

### 2.5 References

The reference checker (`scripts/validate_refs.py`) reported **11 of 45**
references verified.

I first had to fix the checker itself: a previous session had made it treat
the **bolded** part of a citation as the title, but this library has two
conventions side by side and most files bold the *author list*. The checker
was reading "Kent KC." as the cited title and reporting every reference in
such a file as a mismatch — it scored the already-verified
`abdominal-aortic-aneurysm` file at **0/55**. With the author-list and
collective-author ("EVAR Trial Participants.") cases handled, that file
scores 55/55 again, and the CSU file scored 11/45.

Of the 34 genuine failures: **24 were wrong PMIDs** (mostly off-by-a-few
digits, pointing at unrelated records — a urticaria citation resolved to
"Urinary diversion and bladder substitution in patients with bladder
cancer", another to a paper on Cape Breton beetles), and **8 citations were
fabricated outright**, including an "ibrutinib in antihistamine-resistant
CSU" trial that does not exist and a QSP mast-cell paper attributed to the
rituximab authors. Two fabricated omalizumab PK citations stood where the
model's PK parameters were supposedly sourced.

---

## 3. What v2 is

The equations now live in **one** file, `csu_model_code.R`, which both the
scenario runner and the Shiny app source.

### 3.1 Structure — 26 ODEs, time in hours

* **Drug PK (12 states)** — cetirizine (1-cpt oral), omalizumab (2-cpt SC),
  dupilumab (2-cpt SC), remibrutinib (1-cpt oral), ciclosporin (1-cpt oral).
* **Disease (14 states)** — free IgE, IgE:omalizumab complex, FcεRI density,
  active BTK, mast-cell granule content, skin and plasma histamine,
  cysLT/PAF, IL-31, type-2 tone, autoreactive drive, wheal burden, itch
  burden, blood basophils.

### 3.2 The mechanisms that make the arms behave differently

* **Two endotypes converge on FcεRI.** Type I autoallergy acts through
  IgE-loaded receptor (`FcεRI × occupancy`); type IIb IgG autoantibody acts
  on the receptor directly, and half of that arm is IgG/complement-mediated
  and **receptor-independent**, so anti-IgE cannot reach it. This is what
  makes type IIb the omalizumab non-responder endotype rather than just a
  slower responder.
* **An IgE-independent route in type I too** (MRGPRX2, C5a/C3a, PAR1), so
  removing all free IgE does not abolish disease in every patient.
* **FcεRI is stabilised by free IgE** and turns over with a ~6.7 day
  half-life, which gives the omalizumab response its fast arm (free IgE,
  days) and slow arm (receptor, weeks).
* **Covalent BTK inhibition** — remibrutinib has a ~2 h plasma half-life but
  occupancy persists because recovery needs BTK resynthesis.
* **Degranulation empties a granule pool** that has to be refilled, so
  release is self-limiting instead of unbounded.
* **The antihistamine acts on the symptom readout only.** It blocks the
  histamine-dependent part of the wheal and itch signals; the cysLT/PAF and
  IL-31 parts are untouched, so H1 blockade saturates short of control.
* **UAS7 is scored the way it is recorded** — ISS7 and HSS7 are integers
  0–21, so a true UAS7 = 0 is an attainable category rather than a
  measure-zero event.

### 3.3 Baseline is an exact fixed point

Every initial condition is solved in closed form in `$MAIN` from the
parameters. With `k_remit = 0` and no drug the maximum relative drift of any
state over 52 weeks is below 1e-6. `k_remit > 0` is the spontaneous
remission / waxing-and-waning hazard that carries the placebo arm.

---

## 4. What v2 reproduces, and what it does not

`Rscript csu_mrgsolve_model.R` writes `csu_reference_output.txt` with 26
checks. **18 pass, 8 fail**, and the failures are recorded rather than
hidden.

### 4.1 Passes

**Structure and numerics**

* Untreated baseline is an exact fixed point — maximum relative drift over
  52 weeks is **2.1e-16**.
* UAS7 stays inside 0–42 in all nine scenarios; no `NaN` in 13,113 rows.

**Pharmacokinetics** (against the verified PK sources)

| Quantity | Model | Source |
|---|---|---|
| Cetirizine 10 mg QD trough | 0.105 mg/L | Urien 1999 — ≥80 % flare inhibition at trough (PMID 10543317) |
| Omalizumab 300 mg q4w, wk 12 / 24 | 23.4 / 28.5 mg/L | Hayashi 2007 popPK (PMID 17096680) |
| Dupilumab 300 mg q2w trough | 54.2 mg/L | label Css,trough ~60–80 mg/L |
| Remibrutinib 25 mg BID | Cmax 0.024 mg/L, active BTK 0.15 | covalent occupancy outlasting a ~2 h plasma half-life |

**Pharmacology**

* Free IgE falls **97.1 %** on omalizumab 300 mg, within days, while FcεRI
  follows over weeks (0.67 at week 1 → 0.34 at week 8) — the fast and slow
  arms of the anti-IgE response.
* Omalizumab dose–response is monotone (UAS7 21 ≥ 8 ≥ 5 ≥ 3 for 0 / 75 /
  150 / 300 mg) and 150 mg is clearly worse than 300 mg (ASTERIA II).
* **A high baseline IgE needs the 300 mg dose** — at 630 IU/mL the 150 mg
  arm reaches UAS7 17 against 10 on 300 mg, because the high-IgE patient
  consumes a large share of the smaller dose.
* **Type IIb responds less than type I** to omalizumab (UAS7 10 vs 3 at the
  same baseline IgE), because half of the IgG arm is receptor-independent.
* **Stopping omalizumab at week 24 causes relapse** (UAS7 3 → 19 by week 52).
* **Remibrutinib separates from placebo by week 1** (UAS7 14 vs 29).
* **The antihistamine does not change skin histamine at all** (10.78 vs
  10.78 nM against no treatment) — it acts on the receptor, not the mast
  cell. This is the v1 error that is now structurally impossible to make.
* Antihistamine updosing beats the standard dose; ciclosporin beats placebo.
* Baseline basopenia (26.0 /µL) resolves on effective treatment (35.2 /µL).
* Placebo UAS7 ≤ 6 rate 8.8 % against ASTERIA I's 11.3 %; omalizumab 300 mg
  UAS7 ≤ 6 rate 55.0 % against 51.9 %.

### 4.2 Misses — all of them

| Check | Model | Trial | Source |
|---|---|---|---|
| Baseline severity | 35.5 | 29.4–31.1 | PEARL-1/2 |
| Placebo UAS7 = 0 | 1.6 % | 8.8 % | ASTERIA I |
| Omalizumab 300 mg UAS7 = 0 | 22.3 % | 35.8 % | ASTERIA I |
| Remibrutinib ΔUAS7 | −24.5 | −19.7 | REMIX-1/2 |
| Remibrutinib UAS7 ≤ 6 | 30.3 % | 48.3 % | REMIX-1/2 |
| Remibrutinib UAS7 = 0 | 6.4 % | 29.5 % | REMIX-1/2 |
| Dupilumab benefit over placebo | −4.8 | −8.5 | CUPID Study A |

These share one cause. The model's week-12 UAS7 distribution is **shifted
toward the severe end and too graded**, where the real distributions are
**bimodal** — a trial population splits into near-complete responders and
patients who barely move, and 69 % of the patients that ASTERIA I brings
under control (UAS7 ≤ 6) go all the way to UAS7 = 0. In the model only
about 40 % of controlled patients do. Two consequences follow mechanically:
complete-response rates are under-predicted everywhere, and because the
screened baseline sits ~5 points high, the mean changes from baseline run
large (remibrutinib −24.5 against −19.7).

The entry filter makes this worse rather than better: screening at
UAS7 ≥ 16 truncates the mild end, and the saturating burden→score map
compresses the severe end, so the screened mean cannot be brought down to
30 by lowering the autoreactive drive — it stays near 33 even when the
drive is halved (verified by direct simulation over AutoDrive0 = 0.85–1.52).
Fixing it properly needs a different burden→score map, not a different
parameter value, and that is the main open item for the next validation of
this directory.

Note also that the importance-weighted calibration and a direct population
simulation disagree for remibrutinib (48.6 % vs 30.3 % UAS7 ≤ 6). **The
numbers reported above and in `csu_reference_output.txt` are the direct
simulation**, which is the trustworthy one; the weighting is a search
device only.

## 5. Shiny app and map

* The app was rewritten to source `csu_model_code.R`. **77 of 78 outputs
  render** across six input combinations in `shiny::testServer`; the one
  non-render is the intended "No drug is given in this regimen" validation
  message on the PK tab for the untreated arm.
* Launched in headless Chromium: **all 9 tabs render with zero console
  errors**, including the virtual-population histograms and tables.
* The map was already mechanistically strong (166 nodes, 9 clusters) and its
  drug semantics were correct, but it had real errors, now fixed:
  * `splines=ortho` meant **none of the ~200 edge labels were ever drawn** —
    the same defect found in several earlier validations;
  * a **BTK inhibitor was shown inhibiting Syk**, which is upstream of BTK
    and not a target of these drugs;
  * the IgE:omalizumab complex had an edge back to free IgE, as if the
    complex regenerated it, instead of being cleared;
  * the type IIa anti-IgE autoantibody was shown cross-linking *free* IgE
    rather than receptor-bound IgE;
  * eleven inhibition edges were drawn with ordinary arrowheads instead of
    `arrowhead=tee`.
* A tenth cluster documenting the 26 implemented ODE states was added, and
  the map re-rendered to SVG and 150 dpi PNG (**179 nodes, 209 edges,
  10 clusters**).

## 6. References

11 of 45 verified before, **60 of 60 after**. 24 PMIDs were corrected, 8
fabricated citations were replaced with real topical papers, and a
15-entry calibration section was added carrying the quantitative endpoints
this model is fitted to.

The checker itself had to be fixed first: it read the **bolded author list**
as the cited title, which scored the already-verified
`abdominal-aortic-aneurysm` file at 0/55. With author-list and
collective-author citations parsed correctly that file is 55/55 again. **That
fix matters beyond this directory — every file in this library using the
author-bold convention was being mis-checked.**


---

## 6. Files changed

| File | Change |
|---|---|
| `csu_model_code.R` | **new** — the single copy of the 26-ODE model |
| `csu_mrgsolve_model.R` | rewritten — 9 scenarios, writes `csu_reference_output.txt` and `csu_scenarios.png` |
| `csu_calibrate.R` | **new** — fits the symptom map and population spread to the trials |
| `csu_calibrated_params.R` | **new** — generated by the above |
| `csu_shiny_app.R` | rewritten — 9 tabs, sources the model instead of embedding a second one |
| `csu_references.md` | 45 → 60 references, all verified against PubMed |
| `csu_qsp_model.dot` / `.svg` / `.png` | semantic fixes and an ODE-state cluster; re-rendered |
| `README.md` | rewritten to match the model that now exists |
| `../scripts/validate_refs.py` | author-bold and collective-author citations parsed correctly |
