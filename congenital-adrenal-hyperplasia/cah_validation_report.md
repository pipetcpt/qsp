# Validation report — Congenital Adrenal Hyperplasia (21-hydroxylase deficiency) QSP model

**검증일 / Date (UTC):** 2026-12-16
**검증 모델 / Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5), Claude Code Routine
**대상 / Target:** `congenital-adrenal-hyperplasia/` (alphabetical validation #112 of 416)
**판정 / Verdict:** **FAIL → PASS (v2 rebuild)**

| Area | Before | After |
|------|--------|-------|
| Model loads in R | ✗ (4 separate defects) | ✓ `mread()` |
| Simulates the disease | ✗ (CAH indistinguishable from a normal enzyme) | ✓ phenotype spectrum emerges from one parameter |
| Baseline a steady state | ✗ (every state collapsed within 7 days) | ✓ 1.4 % drift of the monthly mean over 10 simulated years |
| Trial calibration | ✗ (two of the three cited trials do not exist) | ✓ 5 real trials reproduced, 2 endpoints missed |
| Shiny app | ✗ (contained a second, different model) | ✓ loads the published model, 8 tabs, 17/17 outputs, 0 console errors |
| Map | labels never drawn (`splines=ortho`) | ✓ 229 edges with labels, 15 clusters, re-rendered |
| References | 7/54 correct (47 PMIDs pointed at unrelated papers; 4 citations fabricated) | 99/99 verified against PubMed |

---

## 1. What version 1 did

### 1.1 It could not be loaded at all

`cah_mrgsolve_model.R` had never been run. Four defects, each fatal, had to be
patched in sequence before the model would even compile:

1. `$SET delta=0.1 end=8760` — missing comma. mrgsolve parses `$SET` as an R
   argument list, so this is a syntax error before any C++ is generated.
2. `$INIT @annotated` written with `=` instead of `:` (`CRH = 1.0 : CRH
   (normalized)`), which is not the annotated-block format → *"improper
   annotation format"*.
3. All 31 compartments declared in **both** `$CMT` and `$INIT` → *"Duplicated
   model names: CRH ACTH PREG PROG OHP17 …"*.
4. `double TILD_occ = 0.0, CRINE_occ = 0.0;` — mrgsolve hoists only the first
   name of a multi-variable declaration, so the compiler reported
   *"'CRINE_occ' was not declared in this scope"*.

The Shiny app did not load the model either: it carried **a second, different
and much smaller model** pasted into the app file (`cah_model_code` at
`cah_shiny_app.R:24`, compiled at line 199). Nothing the dashboard displayed
came from the published model file.

### 1.2 Once patched, it simulated no disease

With all four defects patched, the v1 model ran. These are its own outputs:

| | v1 untreated salt-wasting CAH (day 365) | v1 with a **normal** enzyme (`CYP21A2_res = 1.0`) |
|---|---|---|
| 17-OHP | 0.054 nmol/L | 0.012 nmol/L |
| ACTH | 0.36 pg/mL | 0.36 pg/mL |
| cortisol | 0.0004 nmol/L | 0.013 nmol/L |
| aldosterone | 91 pmol/L | 91 pmol/L |
| PRA | 0.91 | 0.91 |

Salt-wasting CAH and a healthy adrenal gland produced the same numbers, and
both were biologically empty: no cortisol, no ACTH, no 17-OHP. The initial
conditions were written as a CAH patient (17-OHP 120 nmol/L, ACTH 50 pmol/L)
but the equations had no steady state anywhere near them — 17-OHP went
120 → 166 (day 1) → 0.054 (day 7) and stayed there.

The causes were structural, not numerical:

* **The ACTH equation could not reach its own stated baseline.** CRH settled at
  `k_CRH_prod·CRH_ss/k_CRH_deg` = 0.3/7 = 0.043, far below `EC50_CRH_ACTH` =
  0.5, so the Hill term was 0.007 and ACTH settled at 0.016 pmol/L against a
  declared `ACTH_ss` of 15. Since every steroidogenic flux was scaled by
  `ACTH/ACTH_ss`, the whole adrenal gland ran at ~0.1 % of normal.
* **Aldosterone did not depend on 21-hydroxylase at all.** Its production term
  was `EC50_RENIN_ALD · RENIN · 50`, a renin-driven constant, so a patient with
  zero CYP21A2 made the same aldosterone as a healthy one. Salt wasting — the
  feature that defines the severe phenotype — did not exist in the model.
* **Growth was integrated in hours with per-year constants.** Height SDS
  reached −179 and bone age +416 years after one simulated year.
* **The CRF1 antagonists shut the organism down.** `CRF1_block` could reach
  1.0, so crinecerfont 100 mg BID drove 17-OHP to 1.0 × 10⁻⁹ nmol/L, ACTH to
  1.6 × 10⁻⁹ pg/mL and androstenedione to 2.2 × 10⁻¹⁰ nmol/L.
* **ACTH unit conversion wrong**: `ACTH * 22.0` for pmol/L → pg/mL. ACTH is
  4541 Da, so the factor is 4.541; v1 overstated ACTH by 4.8-fold.
* The 2-compartment PK was not mass-balanced: the central compartment was a
  concentration, the peripheral an amount, and the transfer term
  `HC_Q/HC_V1 * HC_CENT` moved concentration units into an amount state.

### 1.3 Two of its three "validated" trials do not exist

The v1 header, README and in-code validation table cite:

| v1 citation | Reality |
|---|---|
| "CAH2301 (Tildacerfont Phase 3): Sarafoglou K et al., NEJM 2023" | **Does not exist.** CAH2301 is the *crinecerfont* paediatric phase 3 trial — CAHtalyst Pediatric, Sarafoglou et al., *N Engl J Med* 2024;391:493-503 (PMID 38828945). Tildacerfont has never reported a positive phase 3. |
| "CARES (Crinecerfont Phase 3): Merke DP et al., NEJM 2024" | **Does not exist.** The adult crinecerfont phase 3 trial is CAHtalyst Adult, Auchus et al., *N Engl J Med* 2024;391:504-514 (PMID 38828955). Merke is a co-author, not the first author, and "CARES" is not its name. |
| "Tildacerfont 17-OHP −58 %" | The actual tildacerfont phase 2 result (PMID 34146101) is 17-OHP **−38.3 % to +0.3 %** with no clear dose response. |

The in-code "validation table" was also self-referential: the row for
hydrocortisone printed `ifelse(model_HC_17OHP < 36, 100, 50)` — a hard-coded
pair of numbers — next to the observed 53 %, and the "% change" rows compared
the model against the model.

---

## 2. Version 2

A full rebuild, `cah_mrgsolve_model.R`, now an mrgsolve specification file read
with `mread()`; the Shiny app and all analyses load it instead of carrying
their own copy.

**39 ODE states, time in hours.** CRH · ACTH · adrenal steroidogenic capacity;
nine normalised intra-adrenal pools (pregnenolone, 17OH-pregnenolone,
progesterone, 17-OHP, DOC, 11-deoxycortisol, DHEA, androstenedione,
11OH-androstenedione); eight plasma biomarkers (cortisol with saturable CBG
binding, aldosterone, 17-OHP, androstenedione, DHEAS, 11-ketotestosterone,
testosterone, LH); the salt-wasting axis (plasma renin activity, potassium, ECF
volume deficit); four long-term outcome states (glucocorticoid exposure, height
SDS, bone-age advance, BMD Z); and PK for hydrocortisone, prednisolone,
dexamethasone, fludrocortisone, tildacerfont and crinecerfont.

Four structural decisions carry the model:

1. **The wild-type gland is an exact steady state by construction.** The
   adrenal pathway is written in normalised pool units in which a normal gland
   sits at 1.0 for every pool; each pool's disposal rate constant and inflow
   weights are derived in `$MAIN` so that this holds identically, rather than
   being tuned. The model is a 24-hour limit cycle, not a fixed point, so drift
   is measured between the first and the last simulated month: **1.38 % over
   ten years**, in `GCEXP`.
2. **The disease is one parameter.** `f21`, residual CYP21A2 activity. Nothing
   else differs between a healthy adrenal and a salt-wasting one. The
   phenotypes are not switches — they emerge because the zona fasciculata can
   compensate through ACTH drive and adrenal hyperplasia while the zona
   glomerulosa, which is driven by angiotensin II and potassium rather than
   ACTH, cannot.
3. **21-hydroxylation is Michaelis-Menten**, so the precursor accumulation that
   partially rescues cortisol synthesis in milder genotypes is explicit. In the
   zona glomerulosa the same branch point is solved in closed form
   (`branch_pool()` in `$GLOBAL`).
4. **Oral hydrocortisone is dosed into the cortisol compartment itself**, which
   carries saturable CBG binding, so the non-linearity of hydrocortisone PK is
   a consequence of the binding protein rather than an empirical term. Free
   cortisol is obtained from total by solving the binding quadratic at every
   derivative evaluation.

11-oxygenated androgens (11OH-androstenedione, 11-ketotestosterone) are carried
explicitly — they are adrenal-specific and stay elevated after gonadal
suppression — and the gonadal axis (LH, testosterone) is closed, so the
androstenedione/testosterone ratio behaves as it does in men with CAH.

---

## 3. Calibration

Every target below is a published number; none comes from the model.

### 3.1 Normal physiology (`f21 = 1`)

| | model | observed |
|---|---|---|
| 24 h mean cortisol | 157 nmol/L | ~150-200 |
| cortisol peak / nadir | 240 at 08:00 / 72 at 22:00 | peak 08:00, nadir around midnight |
| ACTH | 24.1 pg/mL | 10-50 |
| 17-OHP (morning) | 5.2 nmol/L | < 6 |
| androstenedione | 4.7 nmol/L (morning 8.2) | 1.5-10 |
| aldosterone | 250 pmol/L | 100-400 |
| PRA | 1.00 ng/mL/h | 0.5-3 |
| potassium | 4.20 mmol/L | 3.5-5.0 |

### 3.2 The untreated phenotype spectrum

`f21` is the only difference between these four rows.

| | `f21` | cortisol | ACTH | 17-OHP | A4 | 11-KT | aldosterone | PRA | K⁺ | adrenal size |
|---|---|---|---|---|---|---|---|---|---|---|
| wild type | 1.0 | 157 | 24 | 5.2 | 8.2 | 1.7 | 250 | 1.0 | 4.20 | 1.00 |
| non-classical | 0.30 | 149 | 27 | 18.3 | 11.6 | 2.4 | 243 | 1.05 | 4.23 | 1.02 |
| simple virilising | 0.02 | 67 | 69 | 103 | 32 | 6.0 | 143 | 2.45 | 4.78 | 1.25 |
| salt wasting | 0.001 | 5.0 | 108 | 154 | 46 | 8.8 | 12 | 29.5 | 6.46 | 1.40 |

(cortisol nmol/L, ACTH pg/mL, 17-OHP and A4 and 11-KT nmol/L, aldosterone
pmol/L, PRA ng/mL/h, K⁺ mmol/L.) The salt-wasting row additionally carries a
12 % ECF volume deficit and 1.4-fold adrenal hyperplasia; the simple-virilising
row reproduces the clinically characteristic combination of adequate basal
cortisol with marked androgen excess and a modestly raised renin.

### 3.3 Hydrocortisone PK (Derendorf 1991; Mah 2004)

| dose | model Cmax | model Tmax | model apparent t½ | observed |
|---|---|---|---|---|
| 10 mg | 434 nmol/L | 1.05 h | 3.05 h | — |
| 20 mg | **812 nmol/L** | **0.95 h** | 2.55 h | Cmax 700-900 nmol/L at ~1 h, t½ ~1.7 h |
| 40 mg | 1493 nmol/L | 0.80 h | 2.05 h | — |

The dose-dependence of the apparent half-life (3.05 → 2.05 h) is emergent: CBG
saturates at high concentrations, the free fraction rises, and clearance —
which acts on free cortisol — accelerates.

### 3.4 CRF1 antagonists, 14 days, glucocorticoid dose unchanged

Model baseline on hydrocortisone 20 mg/day: ACTH 182 pg/mL, 17-OHP
76 nmol/L, androstenedione 22.8 nmol/L.

| regimen | model ACTH / 17-OHP / A4 | observed | source |
|---|---|---|---|
| crinecerfont 100 mg BID | **−70 / −65 / −65 %** | −66 / −64 / −64 % | PMID 34653252 (adults) |
| crinecerfont 50 mg BID | **−60 / −57 / −57 %** | −57 / −69 / −58 % | PMID 37216921 (adolescents) |
| tildacerfont 400 mg QD | **−27 / −26 / −26 %** | −59 to −28 / −38 to 0 / −24 to −18 % | PMID 34146101 |

The separation between the two drugs is the point: tildacerfont's weaker and
dose-insensitive effect is reproduced by a fitted apparent in-vivo CRF1 IC₅₀ of
2100 nmol/L against 95 nmol/L for crinecerfont. These are fitted potencies, not
binding constants, and the model file says so.

### 3.5 CAHtalyst Adult week 4 (PMID 38828955), virtual population

30 virtual patients varying in residual enzyme activity, adrenal trophic gain,
glucocorticoid sensitivity, CYP17A1 lyase activity, adrenal ACTH
responsiveness and crinecerfont clearance; all on 17.6 mg/m²/day hydrocortisone
equivalent, as in the trial. The trial required androstenedione above the
reference range at entry, so the same criterion is applied.

| | model (trial-entry population, n = 26) | observed |
|---|---|---|
| baseline androstenedione | 471 ng/dL | 620 ng/dL |
| week-4 change, crinecerfont | **−311 ng/dL** | −299 ng/dL |
| week-4 change, placebo | −36 ng/dL | +45.5 ng/dL |

### 3.6 Glucocorticoid dose reduction (CAHtalyst primary endpoint)

| hydrocortisone | A4, glucocorticoid alone | A4, + crinecerfont 100 mg BID |
|---|---|---|
| 17.3 mg/m²/d | 420 ng/dL | 135 |
| 11.6 mg/m²/d | 520 | 168 |
| 8.7 mg/m²/d | 603 | 197 |
| 5.2 mg/m²/d (physiological) | 762 | **251** |

With crinecerfont the dose can be taken all the way down to a physiological
5.2 mg/m²/day while androstenedione stays at the control threshold (≤ 250 ng/dL
or ≤ 120 % of baseline); without it, even 17.3 mg/m²/day leaves androstenedione
at 420 ng/dL. This is the mechanism behind the trial's headline result —
a physiological dose with androstenedione control in 63 % of crinecerfont
patients vs 18 % on placebo.

### 3.7 Growth from age 4 to 18, salt-wasting boy

| hydrocortisone | GC exposure index | bone-age advance | height SDS at 18 | BMD Z |
|---|---|---|---|---|
| 8 mg/m²/d | 0.64 | +2.46 y | **−1.47** | 0.00 |
| 11 | 0.85 | +2.19 | −1.32 | 0.00 |
| 13 | 0.98 | +2.04 | −1.23 | 0.00 |
| 15 | 1.12 | +1.91 | **−1.21** | −0.02 |
| 18 | 1.33 | +1.74 | −1.29 | −0.08 |
| 25 | 1.81 | +1.46 | **−1.70** | −0.27 |
| 9 + crinecerfont 50 mg BID | 0.66 | +0.95 | **−0.57** | 0.00 |

The curve is U-shaped and its minimum (−1.21 SDS at 15 mg/m²/day) sits inside
the observed adult-height range for classic CAH, −1.0 to −1.4 SDS (PMID
20823467). Under-treatment costs height through bone-age advance,
over-treatment through direct growth suppression, and the two arms of the
U are different mechanisms in the code rather than one fitted curve. The
androgen-directed arm escapes the trade-off, which is the argument for CRF1
antagonism in children.

### 3.8 Salt-wasting axis and the male gonadal axis

| regimen | K⁺ | PRA | ECF deficit | hours flagged as crisis |
|---|---|---|---|---|
| nothing at all | 6.46 | 29.5 | 11.9 % | 721 of 721 |
| HC 20 mg/d, no fludrocortisone | 6.46 | 29.5 | 11.9 % | 154 |
| + fludrocortisone 50 µg | 4.89 | 7.02 | 5.1 % | 9 |
| + fludrocortisone 100 µg | 4.42 | 4.44 | 3.7 % | 9 |
| + fludrocortisone 200 µg | 3.98 | 2.52 | 2.5 % | 9 |
| + 100 µg and double salt intake | 4.42 | 3.93 | 1.9 % | 9 |

Glucocorticoid alone does not correct the mineralocorticoid deficit — the
clinical reason fludrocortisone is mandatory in the salt-wasting form — and
salt intake substitutes for part of the dose.

Men (PMID 37284216): on hydrocortisone 20 mg/day the model gives A4/T 1.38 with
LH 1.80 IU/L; tildacerfont 400 mg QD moves this to 0.86 and 2.47, crinecerfont
100 mg BID to 0.30 and 4.03. The direction and the ordering match the observed
A4/T 2.44 → 0.68 with LH 0.44 → 0.87, but the model's gonadal axis is less
suppressed at baseline than the published cohort.

---

## 4. What the model still misses

1. **Placebo arm drifts the wrong way.** CAHtalyst placebo androstenedione rose
   45.5 ng/dL over four weeks; the model falls 36. The model has no adherence,
   no measurement error and no regression to the mean, so a stable regimen
   produces a stable or slowly improving biomarker.
2. **Baseline androstenedione in the virtual trial is 471 ng/dL against the
   observed 620.** The model's patients are better controlled on the same dose
   than the trial's were.
3. **Circadian amplitude is too shallow**: cortisol peak/nadir 3.3-fold against
   roughly 8-10-fold in vivo. ACTH and 17-OHP peak 2-4 hours later than
   observed because the plasma pools smooth the adrenal signal.
4. **Hydrocortisone apparent t½ is 2.55 h at 20 mg against ~1.7 h observed.**
   Cortisol clearance in the model is pinned by the normal production rate and
   free fraction, which constrains how fast the terminal phase can be.
5. **The baseline male gonadal axis is less suppressed than observed** (LH 1.80
   vs 0.44 IU/L), so the fractional LH recovery on treatment is smaller.
6. **Untreated androstenedione (46 nmol/L, 1310 ng/dL) is at the high end** of
   what is reported; genuinely untreated classic adults are rare, so this is
   weakly constrained.
7. **No pregnancy, no prenatal dexamethasone, no testicular adrenal rest
   tumours, no bilateral adrenalectomy**, and no 46,XX genital virilisation
   score — the map shows these, the ODE model does not.
8. The modified-release hydrocortisone preparations (Chronocort, Plenadren) are
   on the map but have no PK model.
9. **The dose-height relationship the model predicts has not been demonstrated
   clinically.** The meta-analysis the height target comes from (PMID 20823467,
   final height −1.38 SDS, corrected −1.03) explicitly found adult height *not*
   significantly associated with the type or dose of steroid. The model's
   U-shaped curve is therefore mechanistically motivated and consistent with
   the mean, but its spread across doses is a prediction, not a reproduction.
   The one thing the meta-analysis did find — better height in
   mineralocorticoid users — is not in the model either, since
   fludrocortisone enters the growth equations only through its small
   glucocorticoid activity.
10. `kappa_PRED`, `kappa_DEX`, `kappa_FC`, `FC_MC`, `TILD_IC50` and `CRINE_IC50`
    are fitted to clinical equivalences and trial endpoints, not measured — each
    is labelled as fitted in `$PARAM`.

---

## 4b. References

`cah_references.md` was rebuilt from scratch and every PMID re-fetched from
PubMed. The original file had **7 of 54 entries correct**. The failure was not
random: most citations named a real paper but carried a PMID a few digits away
that lands on something unrelated — the Endocrine Society 2018 guideline linked
to a qualitative study of medical errors among Iranian paediatric nurses,
New's PNAS genotype-phenotype paper to a study of molar eruption in wild
chimpanzees, Pang's newborn-screening paper to a *Kluyvera* urinary-tract
infection case report, Charmandari's hydrocortisone bioavailability study to an
article on dementia caregiving.

Four entries were **fabricated**: a "QSP model of the HPA axis to predict
biomarker trajectories in congenital adrenal hyperplasia patients treated with
CRF1 antagonist" (AAPS J 2024), a tildacerfont phase 3 trial in NEJM 2023, a
crinecerfont phase 3 paper in JCEM 2024, and a clinical-pharmacology paper
attributing the compound SHR-1314 to tildacerfont. None of them exist.

The rebuilt file has **99 references in 14 sections, 99/99 verified**
(`python3 scripts/validate_refs.py congenital-adrenal-hyperplasia/cah_references.md`
→ `99/99 references verified; 0 need attention`), including every calibration
source this model depends on. Of the original 54: 5 kept unchanged, 13 kept
with a corrected PMID, 36 removed, 81 new entries added.

## 5. Shiny app

`cah_shiny_app.R` was rewritten. It now reads `cah_mrgsolve_model.R` from its
own directory with `mread()` and uses that file's `$ENV` helpers, so the
dashboard and the published model can no longer disagree.

* 8 tabs: patient profile · drug PK · steroid biomarkers · salt-wasting axis ·
  clinical endpoints (growth, bone age, BMD) · scenario comparison ·
  CAHtalyst dose reduction · virtual population.
* **17 of 17 outputs render** under `shiny::testServer`.
* Launched on a local port and opened in headless Chromium: 8 tabs present,
  Korean labels render correctly, **0 console errors**.
* Korean labels are stored as `\uXXXX` escapes and the choice lists are built
  with `setNames()`, so the app renders identically in a C/POSIX-locale
  container.

## 6. Map

`cah_qsp_model.dot` was sound in structure (tee arrowheads for inhibition,
correct feedback directions) but carried `splines=ortho`, and Graphviz does not
draw edge labels with orthogonal splines — *"Warning: Orthogonal edges do not
currently handle edge labels"* — so all 213 edge labels were invisible in the
published SVG and PNG. Changed to `splines=true` and re-rendered; the SVG now
carries 777 text elements.

Added: the 11-oxygenated androgen branch (11OH-androstenedione,
11-ketotestosterone) that the v2 model now carries, and a 15th cluster showing
how the map maps onto the 39 ODE states, with `f21` marked as the single
disease parameter. **197 nodes, 15 clusters, 229 edges.** Re-rendered to SVG
and to PNG at 150 dpi.

## 7. Reproducing this validation

```r
library(mrgsolve)
mod <- mread("cah_mrgsolve_model.R")
mod@envir$cah_report(mod)      # every table in section 3

library(shiny)
runApp("cah_shiny_app.R")
```

```bash
python3 ../scripts/validate_refs.py cah_references.md
dot -Tsvg cah_qsp_model.dot -o cah_qsp_model.svg
dot -Tpng -Gdpi=150 cah_qsp_model.dot -o cah_qsp_model.png
```
