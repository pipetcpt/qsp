# CAH QSP 모델 검증 보고서 · Validation Report

**Model:** `congenital-adrenal-hyperplasia/` (Congenital Adrenal Hyperplasia, 21-hydroxylase deficiency)
**Date (UTC):** 2026-12-16
**Validated by:** Claude Code · `claude-opus-5-5` (session configured for Claude Opus 5.5)
**Verdict:** **FAIL → PASS** (v1 discarded, v2 rebuilt; 30 → 40 ODE states)
**Check suite:** 96/96 pass (`cah_validation_checks.R`)
**References:** 54 → 96, of which 94 are PMID-verified against PubMed

---

## 0. 요약 · Summary

v1 had never been run. It contained four independent fatal errors, any one of
which stops the model from building, so no simulation in the repository had
ever been produced by it. When those errors were patched by hand so that the
model would run at all, every clinically meaningful prediction was wrong, and
the errors were not small: in a disease whose defining feature is ACTH excess,
v1's ACTH **fell** from 50 to 0.016 pmol/L; the hallmark biomarker 17-OHP fell
from 120 to 0.055 nmol/L; cortisol reached 2 × 10⁻⁴ nmol/L for the CAH genotype
**and 0.013 nmol/L for the normal genotype**, so the model could not tell CAH
from health; aldosterone was 91 pmol/L in salt-wasting CAH, with no salt
wasting; and one simulated year produced a height of −181 SDS and a bone age
421 years ahead of chronological, because growth was written with per-year
coefficients inside a per-hour ODE.

Two of its three cited pivotal trials do not exist. 47 of its 54 references
pointed at the wrong PubMed record, and several cited papers were fabricated.
The Shiny app carried a second, *different* model inside it.

Nothing was salvageable, so v2 is a rebuild. It is a 40-state model in which
the entire disease is produced by one parameter — residual 21-hydroxylase
activity — and in which the salt-wasting phenotype, the androgen excess, the
adrenal hyperplasia, the early epiphyseal fusion and the adult height deficit
all emerge rather than being imposed. It reproduces normal adult endocrine
reference ranges, the untreated classic and non-classic phenotypes, the
CAHtalyst crinecerfont phase 3 result and published adult-height outcomes.

Two further bugs were found in **v2 itself** during validation and are
documented in §5, because they are the kind of error that is invisible unless
you look for it: the model's answer depended on the *output grid*.

---

## 1. v1: what was actually wrong

### 1.1 It did not compile — four separate fatal errors

| # | Error | Effect |
|---|-------|--------|
| 1 | `$SET delta=0.1 end=8760` — no comma | `parse(text=...)` fails before the model is built |
| 2 | `$INIT @annotated` written as `CRH = 1.0 : CRH (normalized)` instead of `CRH : 1.0 : ...` | "improper annotation format" |
| 3 | `$CMT @annotated` **and** `$INIT @annotated` both declaring the same 30 names | "Duplicated model names" × 30 |
| 4 | `double TILD_occ = 0.0, CRINE_occ = 0.0;` — two declarators in one statement | mrgsolve hoists only the first name; C++ error `'CRINE_occ' was not declared in this scope` |

Each had to be fixed before the next became visible. Every number in the file's
header — "17-OHP 13 nmol/L", "ACTH < 100 pg/mL", the whole clinical-trial
calibration table — had therefore never been computed.

### 1.2 Patched and run, it simulated the wrong disease

Untreated classic salt-wasting CAH, `CYP21A2_res = 0.005`, one simulated year:

| Quantity | v1 initial condition | v1 after 1 year | Reality (untreated classic CAH) |
|---|---|---|---|
| ACTH | 50 pmol/L (≈227 pg/mL) | 0.016 pmol/L (**0.36 pg/mL**) | > 200 pg/mL |
| Cortisol | 50 nmol/L | **0.0002 nmol/L** | low but measurable |
| 17-OHP | 120 nmol/L | **0.055 nmol/L** | > 150 nmol/L |
| Androstenedione | 25 nmol/L | **0.013 nmol/L** | > 25 nmol/L |
| Aldosterone | 50 pmol/L | **91 pmol/L** (normal) | < 60 pmol/L |
| Height SDS | 1.5 | **−181** | — |
| Bone age advance | 2.0 yr | **+421 years** | 2–5 yr |

The causes:

1. **The HPA axis had no fixed point.** `dxdt_CRH = k_CRH_prod*CRH_ss − k_CRH_deg*CRH`
   with `k_CRH_prod = 0.30` and `k_CRH_deg = 7.0` relaxes to 0.043, not to the
   stated baseline of 1.0. With `EC50_CRH_ACTH = 0.5` the Hill term collapsed to
   0.007, so ACTH collapsed with it, and every downstream steroid followed.
2. **Disease and health were indistinguishable.** Setting `CYP21A2_res = 1.0`
   (a normal enzyme) gave cortisol 0.013 nmol/L, 17-OHP 0.012 nmol/L and
   aldosterone 91 pmol/L — essentially the same broken state as CAH.
3. **Renin bypassed the enzyme block.** `dxdt_ALDOST` contained
   `EC50_RENIN_ALD * RENIN * 50.0`, an EC50 used as a zero-order production
   rate, so renin manufactured aldosterone directly. This is precisely the
   mechanism that must *not* exist: in 21-hydroxylase deficiency renin rises and
   cannot rescue aldosterone, because CYP11B2 acts downstream of the block.
   That is why patients salt-waste.
4. **Hours and years in the same equations.** `dxdt_BONE_AGE = k_BA_advance *
   (A4_excess + 2*T_excess)` with per-year coefficients, integrated per hour.
5. **The two-compartment PK did not conserve drug.** `dxdt_HC_PERI = HC_Q/HC_V1
   * HC_CENT − HC_Q/HC_V2 * HC_PERI` mixes a concentration and an amount.

### 1.3 Two of the three cited pivotal trials do not exist

The header and the "clinical trial validation" table cited:

* *"CAH2301 (Tildacerfont Phase 3): Sarafoglou K et al., NEJM 2023"* — **there
  is no phase 3 tildacerfont trial.** Tildacerfont has phase 2 data only
  (Sarafoglou 2021 *JCEM*, PMID 34146101, plus its 2022 correction).
* *"CARES (Crinecerfont Phase 3): Merke DP et al., NEJM 2024"* — the acronym and
  the expansion ("Crinecerfont Adults with CAH for Enzyme Steroid Suppression")
  are invented. The real phase 3 programme is **CAHtalyst**: Auchus RJ et al.,
  *NEJM* 2024;391(6):504-514 (adults, PMID 38828955) and Sarafoglou K et al.,
  *NEJM* 2024;391(6):493-503 (paediatric, PMID 38828945).

v1 then reported "model vs observed" differences against these numbers,
computed from a model that had never run.

### 1.4 References: 7 of 54 correct

`scripts/validate_refs.py` matched the cited title against the PubMed record for
each PMID. Seven matched. The rest were wrong PMIDs — usually a digit or two
away from the correct record (`15355458` for Mah 2004 instead of `15355454`,
`11701738` for Veldhuis 2001 instead of `11701735`, `24578004` for Bonfig 2014
instead of `24818525`) — or papers that do not exist at all, including an
invented clinical-pharmacology paper for *"tildacerfont (SHR-1314)"* (SHR-1314
is an unrelated antibody; tildacerfont is SPR001), an invented CPT:PSP cortisol
model and an invented AAPS J HPA-axis QSP model. One entry was about autoimmune
Addison disease and had nothing to do with this model.

### 1.5 The Shiny app contained a different model

`cah_shiny_app.R` embedded its own `cah_model_code` string with a smaller,
differently parameterised model (`k_21OH`, `IC50_GC`, `n_CRH` instead of the
published names). The dashboard and the published model could not agree, and
the app's model had never been run either.

---

## 2. v2: what was built

40 ODE states, all rates per hour.

| Block | States |
|---|---|
| Circadian oscillator | CIRC1, CIRC2 |
| Hypothalamic-pituitary | CRH, ACTH, GC_AVG (24 h exposure average) |
| Adrenal trophic mass | ADR |
| Zona fasciculata / reticularis | PREG, PROG, P17PREG, OHP17, S11D, CORTISOL, DHEA, A4, TESTO, DOCF |
| Zona glomerulosa | PROG_ZG, DOC, CORTB, ALDOST |
| Renin / sodium | RENIN, NADEF |
| Growth and bone | AGE_Y, BA_Y, HT_CM, BMD |
| PK | HC (3), prednisolone (2), dexamethasone (2), fludrocortisone (2 + effect site), crinecerfont (2), tildacerfont (3) |

### The five structural decisions that matter

1. **The adrenal is zonal.** The zona fasciculata/reticularis is ACTH-driven; the
   zona glomerulosa is renin/angiotensin-driven. They share only the CYP21A2
   block. Renin therefore rises in salt-wasting disease and *cannot* rescue
   aldosterone, because aldosterone synthase sits downstream of the block. A
   dedicated check asserts this (`PRA 14.9 ×, aldosterone 30.6 pmol/L`).
2. **DOC is split by zone.** Aldosterone synthase exists only in the zona
   glomerulosa, so zona fasciculata DOC circulates and is 11β-hydroxylated but
   cannot become aldosterone. Without this split the model produced a normal
   aldosterone in salt-wasting CAH — the same failure as v1, arrived at a
   different way. With it, plasma DOC comes out **low** in 21-OHD
   (0.14 vs 1.54 nmol/L normal), which is the correct contrast with
   11β-hydroxylase deficiency.
3. **One parameter produces the disease.** `CYP21A2_res = 1` is a normal adult
   and is a fixed point: cortisol, 17-OHP, androstenedione, aldosterone and ACTH
   all drift less than 10 % over 400 simulated days. Lowering it to 0.15, 0.015
   and 0.0005 gives non-classic, simple-virilizing and classic salt-wasting
   disease. Nothing else is changed.
4. **Sodium balance is a state**, so a salt-wasting crisis can be simulated and
   rescued rather than asserted, and the loss is self-limiting (falling GFR)
   so the model cannot produce sodium concentrations incompatible with life.
5. **Height velocity is a function of bone age, raised to a power below one.**
   Linear growth and skeletal maturation accelerate together, but growth
   accelerates sub-proportionally. A child with androgen excess is therefore
   genuinely tall for age — the model child is up to 15.5 cm taller than normal
   at age 10 — and ends up 10 cm shorter as an adult, because the height gained
   per year of bone age is less than the bone age spent getting it. Setting the
   exponent to 1 would make adult height independent of control, which is the
   test that this is a mechanism and not a fitted curve.

---

## 3. Calibration and anchors

### 3.1 Normal physiology (`CYP21A2_res = 1`)

| Quantity | Model | Reference |
|---|---|---|
| Cortisol, daily mean | 228 nmol/L | 150–350 |
| Cortisol peak / trough | 316 / 128 nmol/L at 07:00 | morning peak, ~2.5× |
| ACTH | 29 pg/mL | 10–60 |
| 17-OHP | 2.5 nmol/L | < 6 (< 200 ng/dL) |
| Androstenedione | 3.8 nmol/L | 1–10 |
| Aldosterone | 234 pmol/L | 100–400 |
| PRA index | 0.89 | 1.0 by definition |
| Na / K | 140.0 / 4.10 mmol/L | 135–145 / 3.5–5.2 |
| Adult height from age 4 | 170.7 cm (+0.10 SD) | 170 ± 7 cm reference |
| Age at epiphyseal fusion | 15.2 yr | 15–16 |
| BMD over 16 years | 1.0000 (no loss) | no loss expected |

### 3.2 The genotype gradient

| | ACTH pg/mL | Cortisol nmol/L | 17-OHP nmol/L | A4 nmol/L | Aldo pmol/L | PRA × | Na | K |
|---|---|---|---|---|---|---|---|---|
| Normal (res 1) | 29 | 228 | 2.5 | 3.8 | 234 | 0.89 | 140.0 | 4.10 |
| Non-classic (0.15) | 31 | 221 | 16.2 | 5.6 | 225 | 0.98 | 140.0 | 4.10 |
| Simple-virilizing (0.015) | 53 | 174 | 127 | 19.9 | 166 | 1.78 | 138.9 | 4.52 |
| Classic salt-wasting (0.0005) | 325 | 33 | 729 | 100 | 31 | 14.9 | 133.8 | 6.44 |

Untreated classic disease therefore reproduces the full textbook picture:
ACTH > 200 pg/mL, cortisol deficiency, 17-OHP ≈ 24,000 ng/dL, androgen excess,
aldosterone deficiency *despite* a 15-fold rise in renin, hyponatraemia,
hyperkalaemia, and adrenal hyperplasia of 2.8 × normal. Simple-virilizing
disease virilises without salt wasting; non-classic disease has normal cortisol
and aldosterone with 17-OHP of 16 nmol/L (535 ng/dL).

### 3.3 CAHtalyst (crinecerfont phase 3)

The trial population was on a supraphysiologic glucocorticoid dose, reported as
hydrocortisone-equivalent **mg/m²/day** (mean ≈ 30), which is about 50 mg/day
for an adult. The model run-in uses 45 mg/day.

| Endpoint | CAHtalyst Adult (Auchus 2024) | Model |
|---|---|---|
| Baseline androstenedione | ≈ 820 ng/dL | **815 ng/dL** |
| Androstenedione, week 4, crinecerfont 100 mg BID | ≈ −50 % | **−47.1 %** |
| Androstenedione, week 4, placebo | essentially unchanged | **−1.5 %** |
| Glucocorticoid dose reduction achievable | ≈ −27 % while androgens stay controlled | **−42 % with androstenedione lower than placebo** (16.8 vs 28.0 nmol/L) |

Tildacerfont 400 mg QD gives −27.5 %, i.e. a real but smaller effect than
crinecerfont, consistent with its phase 2 data; the model does **not** claim a
phase 3 result for it.

A deliberate negative control: a CRF1 antagonist given without glucocorticoid
leaves cortisol deficient. These drugs reduce ACTH drive; they do not replace
cortisol.

### 3.4 Adult height

Classic salt-wasting CAH followed from age 4 to adult height:

| Arm | Adult height | SDS | Age at fusion | Final BMD | Mean A4 |
|---|---|---|---|---|---|
| Normal physiology | 170.7 cm | +0.10 | 15.2 | 1.000 | 3.2 |
| Untreated | 159.2 cm | −1.55 | 11.1 | 1.000 | 99.3 |
| Under-treated (HC 5 mg/d) | 160.6 cm | −1.35 | 11.5 | 1.000 | 70.1 |
| Conventional (HC 12 mg/d) | 161.7 cm | −1.18 | 12.1 | 0.998 | 49.9 |
| HC 10 mg/d + crinecerfont | **165.4 cm** | −0.65 | 13.2 | 1.000 | 24.8 |
| Over-treated (HC 22 mg/d) | **157.4 cm** | −1.80 | 12.7 | 0.950 | 36.7 |

The conventional arm lands at −1.2 SD, within the −1 to −2 SD range reported in
the adult-height literature for classic CAH (Muthusamy 2010), and the curve is
U-shaped: too little glucocorticoid costs height through androgen-driven bone
age, too much costs it through direct growth suppression and bone loss, and the
best outcome comes from controlling androgens *without* raising the
glucocorticoid dose. That U-shape was not fitted; it falls out of the two
competing mechanisms.

### 3.5 Salt-wasting crisis

A stable treated patient (Na 139.7, K 4.21, PRA 0.99) who stops all medication
during an intercurrent illness reaches Na 130.7, K 7.59 and cortisol
14.7 nmol/L within 7 days and trips the crisis flag; stress-dose hydrocortisone
60 mg/day with fludrocortisone 150 µg restores Na to 139.9 and K to 4.12 and
clears the flag. A normal subject exposed to the same illness never develops a
crisis.

### 3.6 Virtual population

200 virtual adults with between-subject variability on residual enzyme
activity, hydrocortisone clearance and adherence, on hydrocortisone 25 mg/day
with fludrocortisone, simulated with and without crinecerfont 100 mg BID:
median androstenedione 44.6 → 20.2 nmol/L, and the proportion at or below about
twice the upper limit of normal rises from 4 % to 48 %. Every one of the 200
subjects improved.

---

## 4. Check suite

`Rscript cah_validation_checks.R` → **96/96 pass**, written to
`cah_validation_checks.csv`.

| Section | Checks | What it asserts |
|---|---|---|
| Structure | 4 | compiles, ≥ 15 states, PK and PD both present, no non-finite parameters |
| Normal physiology | 18 | normal control is a fixed point; every reference range; circadian rhythm with a morning peak |
| Genotype gradient | 15 | monotone 17-OHP and cortisol across genotypes; every feature of untreated classic disease; salt wasting is absent in simple-virilizing disease; DOC is low; renin cannot rescue aldosterone |
| Pharmacokinetics | 8 | dose proportionality, Tmax, terminal half-life, no accumulation, allometric scaling, the fludrocortisone effect compartment, CRF1 saturation below 100 % |
| GC dose-response | 4 | monotone in androstenedione, ACTH and exposure; conventional therapy does not normalise androgens |
| CAHtalyst anchors | 8 | baseline, week-4 effect, placebo, drug-vs-placebo gap, tildacerfont ranked below crinecerfont, the glucocorticoid-sparing claim, and the negative control |
| Mineralocorticoid | 5 | monotone in fludrocortisone dose; 100 µg normalises PRA; prednisolone needs more fludrocortisone than hydrocortisone |
| Adrenal crisis | 8 | no false positives on treatment or in normals; crisis on withdrawal plus illness; electrolytes stay survivable; rescue works |
| Growth and bone | 13 | normal child reaches reference height and fuses on time; untreated disease advances bone age and fuses early; tall as a child, short as an adult; conventional outcome −1 to −2 SD; over-treatment lowers BMD; nothing grows after fusion |
| Numerical | 6 | no NaN, no negative physical state, oscillator amplitude conserved over 16 years, **output grid independence**, `res = 0` integrates, horizon independence |
| Virtual population | 5 | 200 distinct subjects, real variability, all finite, drug effect |
| Reproducibility | 2 | byte-identical repeat runs; seeded population reproducible |

---

## 5. Two bugs found in v2 itself

These are recorded because both produce a model that *looks* fine.

**5.1 Captures computed in `$MAIN` are reported one output record late.**
mrgsolve evaluates `$MAIN` before the integration step of the record being
written, so `capture HC_mgL = HCc` with `HCc` defined in `$MAIN` reports the
previous time point. On a 1 h grid every drug concentration, every exposure
metric and the crisis flag were an hour stale; on a 4 h grid, four hours. Fixed
by recomputing every derived quantity in `$TABLE` from the current state. The
hydrocortisone Tmax check moved from 0.70 h to 0.65 h when this was fixed —
a small number that was the only visible symptom.

**5.2 State-dependent feedback in `$MAIN` made the answer depend on the output
grid.** `$MAIN` is evaluated once per output record, so putting the glucocorticoid
feedback, the mineralocorticoid occupancy, the zona glomerulosa drive and the
androgen index there froze them between records. The same patient on the same
regimen gave **androstenedione 77 nmol/L on a 15-minute output grid and
143 nmol/L on a 4-hour grid** — an 85 % difference produced by nothing but the
reporting interval, and stable against every solver tolerance, so it could not
be mistaken for an integration error. Fixed by moving all state-dependent
computation into `$ODE`. A related problem — the circadian driver written as
`cos(SOLVERTIME)`, refreshed only once per record — was fixed by replacing it
with an exact harmonic oscillator pair of states, whose amplitude is now
asserted to be conserved to 1 × 10⁻⁴ over 16 simulated years. After both fixes
the 15-minute and 4-hour grids agree to 2.9 × 10⁻⁷.

A check for grid independence is now part of the suite. Any model in this
library that keeps feedback terms in `$MAIN` has the same defect.

---

## 6. 문헌 · References

Rebuilt from 54 to **96 references**, every one of them constructed directly
from the live NCBI E-utilities record, so PMID, authors, title, journal, year,
volume and pages come from PubMed rather than from memory. 94 of 96 verify
automatically; the remaining two are single-author citations that the
validator's author/title heuristic cannot parse (PMID 16912124 New MI 2006 and
PMID 31450227 Miller WL 2019), and both were confirmed by hand.

Fabricated entries removed and replaced with the real literature:

| Fabricated in v1 | Replaced by |
|---|---|
| "Phase 3 trial of tildacerfont", NEJM 2023 | removed; the file now states explicitly that tildacerfont has phase 2 data only |
| "CARES" crinecerfont phase 3, Merke NEJM 2024 | CAHtalyst Adult, Auchus RJ, *NEJM* 2024;391(6):504-514 (38828955) |
| "Crinecerfont lowers adrenal androgen precursors", JCEM 2024 | CAHtalyst Pediatric, Sarafoglou K, *NEJM* 2024;391(6):493-503 (38828945) |
| "Clinical pharmacology of tildacerfont (SHR-1314)" | Sarafoglou K, *JCEM* 2021;106(11):e4666-e4679 (34146101) + 2022 correction (35522202) |
| "Single-dose PK/PD of crinecerfont (NBI-74788)", JCEM 2021 | Auchus RJ, *JCEM* 2022;107(3):801-812 (34653252) |
| "QSP model of the HPA axis", AAPS J 2024 | Bindellini D, *J Pharmacokinet Pharmacodyn* 2024;51(6):809-824 (38977635) |
| "A minimal mathematical model for cortisol feedback", CPT:PSP 2022 | Hosseinichimeh N, *Math Biosci* 2015 (26277048) |
| "OPTI-gro study" (growth hormone, not CAH) | Muthusamy K, *JCEM* 2010 (20823467); Eugster EA, *J Pediatr* 2001 (11148508) |

---

## 7. 지도 · Mechanistic map

187 nodes in 14 clusters, 219 edges, re-rendered to SVG and 150 dpi PNG.
Four corrections were made for consistency with the model:

* `angiotensin II → aldosterone` was redirected to `angiotensin II → CYP11B2`,
  the same error in diagram form that v1 had in its ODEs.
* A zona fasciculata DOC node was added, showing that it is 11β-hydroxylated
  and has no route to aldosterone synthase.
* The "DOC excess → hypertension" node was relabelled: DOC is **low** in
  21-hydroxylase deficiency; DOC excess with hypertension is 11β-hydroxylase
  deficiency, which is the differential diagnosis.
* A sodium/volume deficit node was added with its mineralocorticoid control and
  its links to serum sodium, potassium, renin and dehydration.
* A duplicated aldosterone ⊣ renin edge was removed.

Graphviz aborts routing orthogonal edges once these were added, so the four new
cross-cluster edges carry `constraint=false`; the layout is otherwise unchanged
and no pre-existing node or edge was lost (verified by comparing node titles in
the old and new SVG).

---

## 8. Shiny app

Rewritten. It now `source()`s `cah_mrgsolve_model.R` with
`options(cah.model.only = TRUE)` and has no model of its own, so the dashboard
cannot disagree with the published model. Eight tabs: patient profile,
drug PK, steroid biomarkers, clinical endpoints with target attainment,
regimen comparison, an androstenedione response surface over hydrocortisone ×
crinecerfont dose, growth and bone, and a virtual population.

All 21 reactive outputs were exercised with `shiny::testServer` (21/21 render
without error, including after switching genotype and regimen), and the app was
started and served over HTTP (200, 24.7 kB page) to confirm it runs as an
application and not only as a set of reactives.

---

## 9. 한계 · Limitations

1. **Sex is not modelled.** Testosterone is adrenal-only; `GONADAL_T` is a
   parameter left at zero. The model represents a female or prepubertal patient.
   Virilisation of the external genitalia, the testicular adrenal rest tumours
   and the fertility endpoints drawn on the map are not in the ODEs.
2. **Puberty is a fixed bone-age-dependent growth spurt**, not a modelled
   gonadal axis, so precocious puberty secondary to androgen excess is captured
   only through bone age.
3. **The adult-height reference is sex-averaged** (170 ± 7 cm), so adult-height
   SDS should be read as a relative comparison between arms, not as a
   sex-specific z-score.
4. **17-OHP is modelled, 21-deoxycortisol is not.** 21-deoxycortisol is the more
   specific marker of 21-hydroxylase deficiency and would be a natural addition.
5. **Conventional glucocorticoid therapy may be pessimistic.** The model gives
   hydrocortisone a 2.1 h terminal half-life and so leaves most of the day
   uncovered on three-times-daily dosing, which reproduces the CAHtalyst
   baseline well but may understate the control achieved by the better-managed
   patients seen in routine practice. Modified-release hydrocortisone is drawn
   on the map but is not implemented as a separate absorption model.
6. **The crisis flag is a composite threshold**, not a haemodynamic model; there
   is no blood pressure, cardiac output or acid-base compartment.
7. **Prenatal dexamethasone, newborn screening and the psychosocial outcomes**
   appear on the mechanistic map but are outside the ODE system.

---

## 10. 재현 · Reproduction

```bash
cd congenital-adrenal-hyperplasia
Rscript cah_mrgsolve_model.R      # 12 scenarios + the calibration report
Rscript cah_validation_checks.R   # 96 checks, writes cah_validation_checks.csv
Rscript -e 'shiny::runApp("cah_shiny_app.R")'
dot -Tsvg cah_qsp_model.dot -o cah_qsp_model.svg
dot -Tpng -Gdpi=150 cah_qsp_model.dot -o cah_qsp_model.png
python3 ../scripts/validate_refs.py cah_references.md
```

Environment: R 4.4 with mrgsolve 2.0.1, dplyr 1.2.1, ggplot2 4.0.5,
shiny 1.16.0, DT 0.34.0, patchwork 1.3.2; Graphviz 2.43.
