# Chronic lymphocytic leukaemia QSP model — validation report

**Date (UTC):** 2026-12-15 · **Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Model:** `chronic-lymphocytic-leukemia/` · **Verdict:** FAIL → PASS (v2 rebuild, 40/45 checks, 5 held-out misses recorded)

Reproduce with (R 4.3.3, mrgsolve 2.0.1, shiny 1.8.0, Graphviz 2.43.0):

```bash
Rscript cll_calibrate.R      # re-derives the fitted parameters (~3 min) -> cll_calibrated_params.rds
Rscript cll_validate.R       # 45 structural / PK / input / fitted / held-out checks -> cll_validation_results.csv
Rscript cll_shiny_test.R     # every Shiny output under testServer, 5 input states (95/95)
Rscript cll_mrgsolve_model.R # 7 scenarios, 2-year summary table
LC_ALL=C.UTF-8 Rscript -e 'shiny::runApp("cll_shiny_app.R")'
python3 ../scripts/validate_refs.py cll_references.md
dot -Tsvg cll_qsp_model.dot -o cll_qsp_model.svg && dot -Tpng -Gdpi=150 cll_qsp_model.dot -o cll_qsp_model.png
```

---

## 1. Summary

v1 did not compile. After three patches it ran, but the untreated leukaemia
doubled every 10 days instead of every ~10 months, and none of the six treatment
scenarios ever received a dose. The README's response figures were therefore
never produced by the model. 21 of 44 references were wrong. v2 is a rebuild
around the in-vivo CLL cell kinetics measured by deuterium labelling. It is
calibrated to RESONATE-2, CLL14 and its MRD follow-up. It passes 40 of 45 checks;
all five misses are held-out, and section 4 explains each one.

## 2. What was wrong with v1

### 2.1 It did not compile (three independent errors)

```
Error: improper annotation format   input: DEPOT_IB = 0   (parse annotated init block)
invalid class "mrgmod" object: compartment should not be in $CAPTURE: ALC,BM_CLL,LN_CLL,MCL1_ADAPT,NK_ACT
error: redeclaration of 'const double& ALC_0'   (parameter ALC_0 vs compartment ALC's initial value)
```

Compartments were declared in both `$CMT` and `$INIT`, with an `@annotated`
`$INIT` written in plain `=` syntax.

### 2.2 Patched, no scenario was ever dosed

`dose_events()` combined the regimens with `do.call(c, ev_list)` on a named list.
That returns a list, not an event object. `mrgsim(mod, ev = e)` was also the wrong
argument name. All six scenarios failed with `invalid 'events' argument`, and the
`tryCatch` printed a message and returned `NULL`. The script then crashed on the
first plot. The `use_IB/use_VEN/use_OBI` flags were declared but never read.

The event builder had further errors:

- The venetoclax ramp overlapped a second 400 mg schedule, giving 800 mg/day from week 5. Its `addl` was `end_days*24` doses on a 24-h interval, which is 24 years.
- The "triplet" scenario contained no ibrutinib, so it was identical to CLL14.
- `C_OBI_ugmL` multiplied mg/L by 1000, although mg/L already equals µg/mL.

### 2.3 The disease ran 30× too fast

The model used `kprol_CLL = 0.003 /h` and claimed "doubling ~9.7 months". At
0.003 /h the doubling time is 9.6 **days**. Untreated, ALC went 50 → 190 in
one month and reached the carrying capacity of 300 by month 3.

### 2.4 Other issues

- The ibrutinib bioavailability was applied on top of an apparent (CL/F) clearance. AUC was ~110 ng·h/mL against the label's 708, and Cmax was 8 ng/mL.
- Venetoclax CL was 65 L/h against the label's ~12 L/h (AUC-derived), giving Cmax,ss 0.31 against 2.1 µg/mL.
- The obinutuzumab "TMDD" had dimensionally inconsistent terms.
- The redistribution switch was a hard threshold, `BTK_OCC > 20 ? 1 : 0`.
- Clamps such as `if (ALC < 0.001) dxdt_ALC = 0` were present.
- No parameter traced to a source, although the header claimed calibration to four trials.

### 2.5 References and map

- `validate_refs.py` verified 23 of 44 references. The wrong PMIDs pointed to unrelated papers: SEQUOIA to a *Monascus* pigment study, MURANO to autoimmune polyendocrine syndromes, ALPINE to laboratory job satisfaction. Five entries (#32, 39, 41, 42, 44) matched no real paper at the cited title.
- The map drew BH3-only proteins (BIM, PUMA, NOXA, BAD, HRK) as **activating** BCL-2/MCL-1/BCL-XL. Several edges were labelled "-|" but drawn with normal arrowheads, and "AKT → BAD inactivates" was drawn as activation. tBID pointed at BCL-2 instead of BAX/BAK.
- Under `splines=ortho`, Graphviz dropped every edge label in the published PNG.

## 3. v2

### 3.1 Structure (24 ODEs, time in days)

- **PK.** Ibrutinib 1-compartment with oral depot. Covalent BTK occupancy uses kinact/KI on unbound drug, with BTK resynthesis (t½ ~4 d, assumption). Venetoclax 2-compartment. Obinutuzumab 2-compartment with linear clearance plus target-mediated clearance proportional to total CLL burden, after the Gibiansky time-varying-clearance model.
- **Disease.** CLL cells sit in blood, LN/spleen and marrow. Each compartment holds a BTKi-sensitive clone and a BTKi-resistant (C481S/PLCG2-type) subclone, so there are 6 states. Proliferation happens in tissue. Egress from tissue is 0.8 %/d. Homing rates and untreated tissue death are **derived** in `$MAIN`, so the untreated patient starts on an exact balanced-growth trajectory with the chosen doubling time (S3: growth-rate spread 1·10⁻⁷ /d). Birth is density dependent: +25 % per log₁₀ of tumour reduction. This produces the fast MRD regrowth seen after fixed-duration therapy.
- **BTKi pharmacodynamics.** All of the following come directly from labelling studies:
  - birth −87 % (0.39 → 0.05 %/d)
  - blood death 0.18 → 1.5 %/d
  - tissue death → 2.7 %/d
  - loss of homing

  The excess death and the homing block fade with an adaptation state, ADP. Without it, the labelling rates would eradicate the clone within 2 years, which contradicts the 3.8·10⁻² median MRD after 4 years (Ahn 2018).
- **Venetoclax.** Emax kill in blood with a tissue factor `ST_V`. The patient-level potency is log-normal.
- **Obinutuzumab.** ADCC kill in blood, scaled by a regenerating effector pool. Tissue access is small.
- **Host.** Normal B cells, a Friberg neutrophil chain with a venetoclax effect on proliferation, and a urate index of lysis. The urate index is qualitative and uncalibrated.

### 3.2 Calibration (`cll_calibrate.R`, 3 passes, converged)

| parameter | value | target |
|---|---|---|
| HI_BTK | 0.532 | 23.3 % of tissue burden redistributed to blood, year 1 (Wodarz 2014) |
| KAD | 0.0060 /d | median blood MRD 3.8·10⁻² after 4 y ibrutinib (Ahn 2018) |
| KO | 0.316 /d | blood CLL −90 % by C1D22 of obinutuzumab (qualitative, CLL14 run-in) |
| KV | 0.491 /d | blood CLL −50 % by day 7 of the venetoclax ramp (qualitative, Anderson 2016) |
| ST_V, ω(KV) | 0.098, 0.448 | CLL14 blood uMRD 76 % (<10⁻⁴) and 40 % (<10⁻⁶) |
| GA | 0.253 | MRD doubling time 80 d after VenO (Al-Sawaf 2021) |
| SLV | 0.128 L/mg | typical ANC nadir 1.1 on venetoclax (41 % grade 3-4) |
| PR_CARRY, FR0 median | 42 %, 7·10⁻⁴ | RESONATE-2 PFS 70 % at 5 y and 59 % at 7 y |

These are one-target-per-parameter fits, so they are exact by construction. The
qualitative anchors (KO, KV) are the weakest. `ST_O` (obinutuzumab tissue access,
0.01) is **not identified**: even at ST_O → 0, the blood sink alone shrinks nodes
by > 50 % over six cycles. A marrow-specific venetoclax sensitivity was also not
identifiable (section 4, H4).

## 4. Scorecard — 40 / 45

| group | pass |
|---|---|
| Structural (S1–S8) | 8 / 8 |
| PK (P1–P10) | 10 / 10 |
| Kinetic inputs reproduced (I1–I3) | 3 / 3 |
| Fitted anchors (A1–A10) | 10 / 10 |
| Held-out (H1–H14) | 9 / 14 |

Highlights of the PK checks:

- Ibrutinib AUC24 708 ng·h/mL and t½ 5 h. Trough BTK occupancy is 98 %.
- Venetoclax Cmax,ss 1.75 µg/mL (label 2.1), AUC 32.8, tmax 5.8 h, terminal t½ 20 h.
- Obinutuzumab C6 Cmax 581 µg/mL (label 466, band ±25 %), AUC 9989 µg·d/mL (label 8961), t½ 32 d. These are evaluated in the VenO regimen, because the label's CLL popPK comes from deep responders in CLL11.

Held-out checks that pass:

- Ibrutinib nodal burden is 7 % of baseline at 6 months.
- Lymphocytosis has resolved by 8 months.
- GAGE: LN burden 0.34 at the end of obinutuzumab 1000 mg, and 2000 mg is deeper.
- RESONATE-2 PFS at 8.9 y is 58 % (trial median 8.9 y, band 40–60).
- Starting venetoclax at 400 mg without the ramp raises urate more than the ramp does.
- The VenO neutrophil nadir is 1.1.
- B cells are at 7 % of baseline 6 months after the last obinutuzumab.

### The five misses

1. **H4 — CLL14 marrow uMRD: model 81 % vs 57 %.** Once drug stops, marrow and
   blood MRD converge in this structure, because blood is fed by tissue egress.
   No marrow-specific sensitivity reaches 57 % while the blood targets hold:
   ST_VB → 0 still gives 73 %. The trial figure is ITT, and patients without a
   marrow sample count as MRD-positive, so part of the gap is missing data.
2. **H5/H6 — CLL14 PFS: model 95 % / 82 % vs 62.6 % / 53.1 % at 5 / 6 y.** The
   model PFS counts progression only. It does not count the deaths without
   progression in this elderly, comorbid population. The only between-patient
   variability is venetoclax potency (ω = 0.45). Its spread is fixed by the
   narrow gap between the 10⁻⁴ and 10⁻⁶ uMRD rates. Regrowth rate, burden and
   genetics (del17p/TP53, IGHV) do not vary. **The model therefore overstates
   the durability of fixed-duration therapy, and its PFS should not be used
   quantitatively.**
3. **H7/H8 — CAPTIVATE uMRD: model 99.6 % / 99.8 % vs 75 % / 68 %.** This has the
   same cause. Ibrutinib lead-in adds 1–2 logs of depth to every virtual
   patient. With a narrow potency distribution, that pushes almost everyone past
   10⁻⁴. Heterogeneity in ibrutinib response is not represented.

Limits the checks do not test:

- The typical patient's lymphocytosis on ibrutinib is negligible (ALC +0.7 % at day 4). Wodarz's slow egress (0.8 %/d) caps how fast blood can refill. Patients with bulky nodes and a low ALC show more lymphocytosis; set the tissue/blood ratio higher in the app to see it.
- The urate/TLS index is uncalibrated and qualitative.
- Neutropenia variability is not modelled; the grade 3-4 percentages are compared only through the typical nadir.
- The BTKi-resistant subclone is pre-existing with an *effective* size: 42 % carriers, median 7·10⁻⁴. Mutation acquisition during therapy is not modelled. Venetoclax resistance (BCL2 G101V, MCL-1) is in the map only.
- Rituximab (MURANO), acalabrutinib and zanubrutinib are not simulated.

## 5. App, map and references

- **Shiny.** Rewritten to `source()` the model and the calibrated parameters; v1 carried a private copy of the model. It has 8 tabs: patient profile, PK, PD / target engagement, clinical endpoints, scenario comparison, biomarkers and safety, virtual population, and validation. All 95 outputs render under `testServer` in 5 input states. In headless Chromium after launch, all 8 tabs show 0 output errors and 0 page errors. One fix was needed: `mrgsolve::req` masks `shiny::req`, so the app calls `shiny::req` explicitly.
- **Map.** These semantic errors are fixed:
  - 8 BH3-only edges now end in tees.
  - AKT ⊣ BAD.
  - tBID → BAX/BAK.
  - BTK occupancy ⊣ NF-κB / PI3K, and loss of ATM ⊣ p53 activation.
  - Ramp-up ⊣ TLS.

  PK labels now match the label values. An undeclared node was removed and two isolated nodes were connected. A v2 ODE-model cluster (13 nodes) was added. The layout changed to `splines=spline, newrank=true` so edge labels are drawn. The map has 160 nodes, 11 clusters and 212 edges, re-rendered to SVG and 150-dpi PNG.
- **References.** Rebuilt to 60 entries, 60/60 verified against PubMed E-utilities. Each entry is tagged as an input, fitted or held-out source; see also `cll_validation_anchors.csv`.
