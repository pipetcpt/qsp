# Diabetes Insipidus — Arginine Vasopressin Disorders (AVP-D / AVP-R)

> Quantitative Systems Pharmacology model of central (AVP-deficiency, AVP-D)
> and nephrogenic (AVP-resistance, AVP-R) diabetes insipidus.
> Includes hypothalamic AVP secretion, V2-receptor / cAMP / AQP2 trafficking,
> renal water handling, thirst-driven drinking, and PK/PD for desmopressin
> (SC · intranasal · oral · sublingual lyophilisate), thiazide, amiloride,
> indomethacin, tolvaptan (comparator) and lithium (NDI inducer).

| Artifact | File |
|----------|------|
| 🗺️ Mechanistic map (Graphviz)   | [`di_qsp_model.dot`](di_qsp_model.dot) → [SVG](di_qsp_model.svg) · [PNG](di_qsp_model.png) |
| ⚙️ mrgsolve ODE model            | [`di_mrgsolve_model.R`](di_mrgsolve_model.R) |
| 📊 Shiny dashboard               | [`di_shiny_app.R`](di_shiny_app.R) |
| 📚 References                    | [`di_references.md`](di_references.md) |
| ✅ Validation report             | [`di_validation_report.md`](di_validation_report.md) |

> **Version 2.0 (2026-12-17).** Rebuilt during scheduled validation: v1 compiled
> but every scenario crashed, and patched to run it had no water homeostasis —
> a healthy simulated subject lost 25 L of body water in ten days. See the
> validation report for the full list of defects and the v2 verification.

## Disease overview

The 2022 international working group renamed *central diabetes insipidus* to
**Arginine Vasopressin Deficiency (AVP-D)** and *nephrogenic diabetes
insipidus* to **Arginine Vasopressin Resistance (AVP-R)** to prevent confusion
with diabetes mellitus. Both share the phenotype of hypotonic polyuria
(>50 mL/kg/day, urine osmolality <300 mOsm/kg) and compensatory polydipsia.

* **AVP-D**: loss of magnocellular AVP neurons in SON/PVN (autoimmune,
  craniopharyngioma/germinoma, transsphenoidal surgery, traumatic brain
  injury, infiltrative disease, *AVP* gene mutations) → low or absent
  copeptin.
* **AVP-R**: collecting-duct unresponsiveness — *AVPR2* (X-linked, V2R) or
  *AQP2* mutations, plus acquired forms (lithium >10 y use, hypercalcaemia,
  hypokalaemia, post-obstructive).
* **Gestational DI**: placental vasopressinase degrades native AVP but
  spares desmopressin.
* **Primary polydipsia**: behavioural excess water intake without AVP
  defect; differentiated by hypertonic-saline or arginine-stimulated
  copeptin.

## Mechanistic map (149 nodes, 12 clusters)

Cluster layout: ① Etiology / genetics, ② Hypothalamic-neurohypophyseal axis,
③ Osmolality & volume sensing, ④ V2R / cAMP / PKA signalling, ⑤ AQP2
trafficking and long-term regulation, ⑥ Renal tubular water handling,
⑦ Thirst behaviour & volume status, ⑧ Drug PK/PD (desmopressin, thiazide,
amiloride, indomethacin, tolvaptan, lithium), ⑨ Co-existing pituitary
dysfunction, ⑩ Diagnostic biomarkers (copeptin, water deprivation), ⑪
Complications, ⑫ Special populations.

Render with:

```bash
dot -Tsvg di_qsp_model.dot -o di_qsp_model.svg
dot -Tpng -Gdpi=150 di_qsp_model.dot -o di_qsp_model.png
```

## mrgsolve model (27 ODE compartments)

| Compartment | Meaning |
|-------------|---------|
| `GUT_H2O` | Ingested water awaiting absorption (L) |
| `DEPOT_SC/IN/PO/SL` | Desmopressin depots, four routes (ng) |
| `CENT_DD`, `PERI_DD` | 2-compartment desmopressin disposition (ng, so ng/L = pg/mL) |
| `HCTZ_D/C`, `AMI_D/C`, `IND_D/C`, `TOL_D/C`, `LI_D/C` | Concomitant agents, gut and plasma |
| `AVP_E` | Plasma AVP (pmol/L), osmotically and baroreceptor driven |
| `COPEP` | Plasma copeptin (pmol/L), driven by AVP *secretion* so it stays diagnostic under placental vasopressinase |
| `AQP2_M`, `AQP2_A` | AQP2 abundance and apical fraction (long-term transcription + short-term shuttling, with vasopressin escape) |
| `MED_GRAD` | Inner-medullary osmotic gradient: washes out in sustained polyuria, recovers over days |
| `TBW`, `NA_E` | Total body water (L) and exchangeable Na+ (mmol); plasma Na+ follows Edelman, ECF volume follows from Na+ |
| `NDI_LI` | Lithium-induced AVP resistance, slow accrual and slow reversal |
| `CUM_URINE`, `CUM_HAZ` | Cumulative urine output and hyponatraemia hazard |

### How urine volume is produced

Not by fitted drug multipliers (v1) but by the clearance identity:

```
Uosm  = UOSM_DIL + (UOSM_MED * MED_GRAD - UOSM_DIL) * Pw
V_osm = S / Posm                       (obligatory isosmotic volume)
CH2O  = S/Uosm - V_osm                 (free water clearance)
V_u   = V_osm + CH2O * DDF             (DDF applied only when CH2O > 0)
```

with `S` the dietary solute excretion rate, `Pw` the AQP2-dependent collecting
duct water permeability and `DDF` a distal-delivery factor reduced by ECF
contraction and by NCC blockade. This is what makes the thiazide paradox a
mechanism rather than a fitted number: thiazide blocks the diluting segment and
contracts the ECF, cutting free water clearance while leaving the obligatory
volume alone.

### Key calibrations (all re-checked by `di_check()`; sources in `di_references.md`)

* AVP rises ~0.4 pmol/L per mOsm/kg above a threshold of 280; at Posm 287
  AVP is 2.7 pmol/L (Robertson 1976).
* Desmopressin is approximately **equipotent with AVP on a molar basis at V2R**;
  its clinical advantage is resistance to degradation, not receptor affinity.
  (v1 applied Vavra's 12x *in vivo* antidiuretic potency at the receptor.)
* Bioavailability: SC 100 %, intranasal 4.0 %, oral 0.16 %, sublingual melt
  0.25 % (Fjellestad-Paulsen 1993); 2 µg IV gives Cmax 222 pg/mL, t½ 3.07 h.
* Untreated complete AVP-D with free water access: 12.1 L/d, Uosm 66,
  plasma Na+ 145 — high-normal, not hypernatraemic, because thirst closes the gap.
* Basal copeptin 0.30 pmol/L in AVP-D (cut-off < 2.6) against 7.9 pmol/L in
  AVP-R; after hypertonic saline, 0.30 vs 11.4 against the 4.9 cut-off
  (Fenske 2018).
* Thiazide reduces urine volume 30 % and indomethacin 49 % in AVP-R.
* Two years of lithium at a 0.95 mmol/L trough gives resistance 0.76 and
  urine 4.3 L/d; amiloride raises Uosm 57 % in established lithium NDI
  (Batlle 1985).
* Water deprivation then desmopressin: Uosm +378 % in AVP-D, +2 % in AVP-R
  (Miller 1970).

Water mass balance over 10 days of 12 L/d turnover: error 0.000 L. Untreated
AVP-D is stable over 5 simulated years.

### Pre-built scenarios (`run_scenario()`)

Every scenario first solves *that patient's* own untreated steady state
(`di_baseline()`, 60 simulated days) and starts from it, so an untreated arm is
flat because it is a fixed point.

| Key | Description |
|-----|-------------|
| `normal_physiology` | No AVP disorder (reference arm) |
| `untreated_AVPD` | Complete central AVP deficiency |
| `partial_AVPD` | 60 % deficiency |
| `DDAVP_SC_1ug_BID` | Desmopressin 1 µg SC q12h |
| `DDAVP_IN_10ug_BID` | Desmopressin 10 µg intranasal q12h |
| `DDAVP_PO_200ug_TID` | Desmopressin 200 µg oral q8h |
| `DDAVP_SL_120ug_TID` | Sublingual lyophilisate 120 µg q8h |
| `DDAVP_overdose_polydipsia` | Full replacement with no water break: Na+ 126 by day 10 |
| `untreated_AVPR` | Congenital nephrogenic DI |
| `AVPR_HCTZ` | AVP-R on hydrochlorothiazide 25 mg/d |
| `AVPR_HCTZ_amiloride` | AVP-R on HCTZ + amiloride |
| `AVPR_indomethacin` | AVP-R on indomethacin 50 mg q8h |
| `lithium_induction_2yr` | Lithium 20 mmol BID for 2 years |
| `lithium_amiloride_protection_2yr` | The same with amiloride from day 0 |
| `lithium_established_NDI` | Established lithium NDI, lithium continued |
| `lithium_established_NDI_amiloride` | The Batlle 1985 design |
| `tolvaptan_comparator` | Tolvaptan 15 mg/d, competitive V2 antagonist |
| `primary_polydipsia` | Behavioural +6 L/d intake, intact AVP axis |
| `gestational_DI_DDAVP` | Pregnancy with vasopressinase + desmopressin IN |
| `pediatric_DDAVP_SC` | 20 kg child, weight-scaled solute load and clearances |
| `water_deprivation_test_AVPD` / `_AVPR` | 8 h deprivation then desmopressin |
| `hypertonic_saline_test_AVPD` / `_polydipsia` | 3 % saline to a Na+ target of 150, with copeptin |

Run the full calibration harness with `di_check()` — 46 targets, all passing.

## Shiny app (8 tabs)

1. **Patient profile** — demographics & disease phenotype assignment
2. **Disease severity** — AVP-osmolality response curve and predicted basal labs
3. **Desmopressin PK** — plasma trajectory across the chosen route
4. **AQP2 / V2R PD** — V2 occupancy, apical AQP2, medullary gradient
5. **Electrolytes & osmolality** — plasma Na+, osmolality, total body water
6. **Urine & thirst endpoints** — urine flow, osmolality, cumulative turnover, thirst
7. **Scenario comparison** — the chosen scenario against untreated AVP-D and
   normal physiology, for the same patient
8. **Biomarkers & safety** — copeptin against the 2.6 (basal) and 4.9
   (stimulated) cut-offs, and the hyponatraemia hazard integral

The sidebar inputs drive the simulation: weight, age, sex and eGFR always apply,
and the phenotype sliders apply to free-simulation scenarios (scenarios that
define their own phenotype say so). The app sources `di_mrgsolve_model.R` —
there is one set of equations in this directory, not two.

Launch with:

```r
shiny::runApp("diabetes-insipidus/di_shiny_app.R")
```

## Highlighted endpoints

* **Urine output (L/d)** — primary efficacy endpoint; target ≤2.5 L/d on therapy.
* **Plasma Na+ (135-145 mmol/L)** — safety; hyponatraemia hazard accumulates
  below 130 mmol/L.
* **Urinary osmolality (mOsm/kg)** — concentration target ≥300 indicates
  V2/AQP2 response.
* **Stimulated copeptin (pmol/L)** — the 4.9 cut-off separates AVP-D from
  primary polydipsia (Fenske 2018 NEJM; Refardt 2023 NEJM).
* **V2 occupancy** — derived from total V2 agonist (AVP + DDAVP-equivalent).

## Caveats

* The model is *educational* — not validated for individual dosing decisions.
* AVP plasma kinetics use a single lumped compartment; copeptin's elimination
  half-life is an assumption.
* Lithium NDI accrual and reversal are phenomenological: the rate constants
  reproduce the clinical timescale but are not identified from kinetic data.
* Inter-route desmopressin equivalence follows from bioavailability alone, so
  low-end nasal and oral doses under-replace relative to low-end SC doses
  compared with published equivalence tables.
* Voluntary intake is suppressed below plasma Na+ ~127 to stand in for nausea
  and obtundation; **the model is not validated below Na+ ≈ 120**.
* See `di_validation_report.md` 6 for the full list of residual limitations.
