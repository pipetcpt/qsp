# Diabetes Insipidus (AVP-D / AVP-R) QSP Model — Validation Report

**Date:** 2026-12-17
**Model:** Diabetes Insipidus (`diabetes-insipidus/`), library entry 126 of 416
**Validator:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Version validated:** v1.0 (2026-06-21) → rebuilt as **v2.0**
**Verdict:** **FAIL → PASS (v2.0)**

Environment: R 4.4 on Ubuntu 24.04, mrgsolve 2.0.1, shiny/ggplot2 from CRAN,
Graphviz 2.43, headless Chromium via Playwright. Every number in this report was
produced by running the code, not by reading it.

---

## 1. Summary

v1 compiled. That is the most that can be said for it. **Every one of its twelve
scenarios crashed on the first line that mattered**, and when the crash was
patched the model turned out to have no water homeostasis of any kind: a
*healthy* simulated subject — no diabetes insipidus at all — lost 25 L of body
water in ten days and kept going, and the untreated central-DI arm, the
reference arm for every efficacy claim in the README, produced `NaN` from hour
12 onward.

| Deliverable | v1 verdict | v2 status |
|---|---|---|
| Mechanistic map (`.dot`/`.svg`/`.png`) | PARTIAL — 4 wrong/missing semantics | 149 nodes, 12 clusters, inhibition edges corrected, re-rendered |
| mrgsolve ODE model | **FAIL — every scenario crashed; no steady state; NaN** | 27 compartments, 24 scenarios, **46/46 calibration targets**, stable over 5 simulated years |
| Shiny app | **FAIL — model never loaded; sliders discarded** | 8 tabs, 192/192 outputs over 8 patient profiles, boots and serves HTTP 200 |
| References | **FAIL — 26/70 correct** | **76/76 verified against PubMed E-utilities** |

---

## 2. mrgsolve model

### 2.1 Every scenario crashed (v1 had never been run)

`run_scenario()` ended with

```r
if (length(param_update)) mod <- param(mod, .list = param_update)
```

`param()` has no `.list` argument, so mrgsolve took `.list` to be the name of a
parameter and refused:

```
Error : [param-update] not a model parameter
  --|  .list
```

This fires for all twelve scenarios, including the untreated control. Two
further errors sat behind it:

2. **`untreated_CDI` and `primary_polydipsia` passed an empty `ev()`** to
   `mrgsim()` → `Error : input data event object has zero rows`. Both are the
   no-drug arms, i.e. the two scenarios a reader would run first.
3. **Four of the desmopressin arms killed the solver outright** — `lsoda`
   returned `istate = -3` and the simulation terminated at t ≈ 123 h.

So every number in the v1 README was transcribed from something other than this
model.

### 2.2 The fatal defect: no water homeostasis

Patched past the crashes, the model has no mechanism that returns body water to
a set point. Measured, with the disease switches **off** (a normal subject):

| time (h) | plasma Na+ | Uosm | urine (L/d) | TBW (L) |
|---|---|---|---|---|
| 0 | 140.0 | 625 | 1.44 | 42.0 |
| 6 | 141.3 | 154 | 5.83 | 41.2 |
| 24 | 145.8 | 181 | 4.96 | 38.3 |
| 120 | 146.6 | 160 | 5.63 | 28.9 |
| 240 | 146.6 | 160 | 5.63 | **17.0** |

A healthy person passing 5.6 L/d of dilute urine on a fixed 1.8 L/d intake,
reaching a total body water of 17 L — not survivable — and still falling. The
untreated complete-AVP-D arm did worse: `NaN` from hour 12, and the
lithium/thiazide arm reached **TBW −60 L and plasma Na+ 45.7 mmol/L**.

Four independent causes, all structural:

1. **`Posm = 2 × Na+` with an AVP threshold of 280.** At a normal Na+ of 140
   this gives Posm 280.0 — exactly at threshold — so a healthy subject has
   *zero* osmotic AVP drive. (The file even declares `P_OSM0 : 287` and then
   never uses it.) v2 adds the non-electrolyte osmoles explicitly
   (`Posm = 2·Na+ + OSM_GAP`, 10 mOsm/kg), so Posm 290 at Na+ 140 and AVP sits
   at ~2.7 pmol/L, on the Robertson line.
2. **AQP2 could never reach normal abundance.** `dAQP2_M` drove the mRNA pool
   to 0.34 at normal AVP, which capped the apical pool at ~0.10 and urine
   osmolality at ~160 mOsm/kg. The model could not concentrate urine *at all*,
   in anyone.
3. **Thirst could not close the gap.** 0.6 L/d per mOsm/kg against a 4 L/d
   deficit needs a 7 mOsm/kg rise that the broken Na+ balance never delivered.
4. **Urinary sodium was invented.** `Na_loss = UrineFlow × (0.4·P_Na + 30)`
   excreted ~480 mmol/d against a 150 mmol/d intake, so plasma Na+ collapsed
   independently of water. There was no regulation of sodium excretion at all.

v2 replaces all four with a closed loop: Edelman's relation for plasma Na+
(`(NA_E + K_E)/TBW`), pressure natriuresis that matches excretion to intake at
the reference ECF volume, osmotic thirst with a gain calibrated so that an
untreated AVP-D patient with free access to water sits at the observed
high-normal Na+ of 145 rather than becoming hypernatraemic, and urine volume
from the clearance identity rather than from fitted multipliers.

### 2.3 Further defects found and fixed

| # | Defect in v1 | v2 |
|---|---|---|
| 5 | **Desmopressin concentrations 1000× too high.** `DDAVP_pg = (µg/L) × 1e6`; 1 µg/L is 1000 pg/mL, not 10⁶. Reported Cmax was 15,360 pg/mL for a 10 µg nasal dose (real: single digits to tens). The PD path used a different, correct conversion, so the plotted PK and the simulated effect disagreed by three orders of magnitude. | amounts carried in ng so that ng/L ≡ pg/mL; 2 µg IV gives Cmax 222 pg/mL, t½ 3.07 h |
| 6 | **"DDAVP is 12× more potent than AVP" applied at the receptor.** Vavra's 12× is an *in vivo* antidiuretic potency that reflects metabolic stability; at V2R the two are approximately equipotent on a molar basis. With `DDAVP_POT = 12` on top of a 1000× concentration error, every desmopressin dose was supramaximal for days. | `DD_POT = 1.0` (molar basis), the clinical advantage arising from the PK, as the map now also states |
| 7 | **Tolvaptan modelled as a multiplicative block** `(1 − Ctol/(Ctol+Ki))`, which no agonist can overcome. Tolvaptan is a competitive antagonist. | competitive: `EC50_eff = EC50·(1 + C/Ki)`, surmountable by desmopressin |
| 8 | **Thiazide was a fitted multiplier** — `urine × (1 − 0.45·eff·NDI)` — with the "paradoxical antidiuresis" named in a comment but not modelled. | NCC blockade causes natriuresis → ECF contraction → reduced distal delivery and diluting capacity → reduced *free water* clearance, leaving the obligatory isosmotic volume untouched. Measured reduction in AVP-R: 30 % |
| 9 | **Amiloride was a urine multiplier gated on `(NDI_LI > 0)`** — a boolean, so an infinitesimal lithium effect produced the full 30 % benefit, and the drug acted on urine volume rather than on lithium entry. | amiloride blocks ENaC and therefore the *induction* of lithium NDI; in the Batlle design (established NDI, lithium continued) it raises Uosm by 57 % at 6 months |
| 10 | **Lithium NDI was numerically inert.** `KLI_NDI_ON = 1e-4` with an off-rate of 5e-4 gives a steady-state severity of 0.04 at therapeutic lithium — no nephrogenic DI, ever. | calibrated accrual/reversal; 2 years at a trough of 0.95 mmol/L gives severity 0.76 and urine 4.3 L/d |
| 11 | **Indomethacin boosted V2 occupancy**, which is already maximal in AVP-R — the one condition it is prescribed for. Effect measured in the AVP-R arm: 6.5 %. | PGE2 blockade acts downstream (AQP2 retrieval) and partly relieves the resistance itself; measured reduction 49 %, within the reported 25–50 % |
| 12 | **eGFR multiplied urine volume**, so halving eGFR halved urine output. Urine volume is set by solute excretion and concentrating ability, not by GFR. | eGFR scales the achievable medullary gradient and lithium clearance; solute excretion follows intake |
| 13 | **Copeptin was `(1 − AVP_D_sev)·(2 + AVP_E)`** — a formula, not a state, and one that reports *plasma AVP*. In gestational DI, where vasopressinase destroys AVP but not its co-peptide, this is exactly backwards. | copeptin is a compartment driven by AVP *secretion*, so it stays diagnostic under vasopressinase; basal 0.30 in AVP-D vs 7.9 in AVP-R, matching the clinical contrast |
| 14 | **No medullary washout and no vasopressin escape.** Both are central to this disease: the first is why desmopressin response improves over days and why long-standing polydipsia cannot concentrate; the second is why desmopressin-treated patients who keep drinking stop at Na+ ~125 rather than diluting without limit. | both added as states (`MED_GRAD`, escape term on AQP2 abundance) |
| 15 | **Paediatric scaling absent.** A 20 kg child was given a 70 kg adult's 900 mOsm/d solute load, 1.8 L/d basal intake and adult clearances. | weight scaling (linear for volumes and loads, allometric for clearances) |
| 16 | Scenario `NDI_lithium_HCTZ` set `AVP_R_sev = 0.8` and **gave no lithium at all**; `pediatric_DDAVP_SC` changed weight but not solute load | both corrected; 24 scenarios, each dosed for the period it claims |

### 2.4 v2 verification

**Structure.** 27 ODE compartments, 24 scenarios, one source file. The Shiny app
sources it; there is exactly one set of equations in the repository.

**Steady state by construction.** Every scenario calls `di_baseline()`, which
runs *that patient* untreated for 60 simulated days and uses the resulting state
as the initial condition. The untreated arm is therefore a flat line because it
is a fixed point, not because it was asserted to be one. Over 5 simulated years
of untreated complete AVP-D: Na+ 141.8–145.5, Uosm 65.7–73.2, urine
10.6–12.9 L/d, all states finite.

**Mass balance.** Water balance, integrated independently from the captured
fluxes over 10 days of 12 L/d turnover in the AVP-D arm: error **0.000 L**.

**46/46 calibration targets pass** (`di_check()` in the model file re-runs all of
them). Selected:

| Target | Model | Reference |
|---|---|---|
| Normal urine output | 1.20 L/d | 1.0–2.0 |
| Normal Uosm | 708 mOsm/kg | 500–800 |
| Normal plasma AVP at Posm 287 | 2.67 pmol/L | ~2–3 (Robertson 1976) |
| Untreated complete AVP-D urine | 12.1 L/d | 8–15 |
| Untreated AVP-D plasma Na+ | 145.2 | high-normal, not hypernatraemic |
| Basal copeptin, AVP-D | 0.30 pmol/L | < 2.6 confirms AVP-D |
| Basal copeptin, AVP-R | 7.9 pmol/L | elevated (axis intact) |
| DDAVP 2 µg IV Cmax / t½ | 222 pg/mL / 3.07 h | 2.5–3.5 h |
| Intranasal / oral bioavailability | 4.0 % / 0.16 % | 3–5 % / ~0.16 % |
| Water deprivation + DDAVP, AVP-D | Uosm +378 % | > 50 % rise |
| Water deprivation + DDAVP, AVP-R | Uosm +2 % | < 10 % rise |
| Hypertonic saline copeptin, AVP-D | 0.30 pmol/L | below the 4.9 cut-off |
| Hypertonic saline copeptin, polydipsia | 11.4 pmol/L | above the 4.9 cut-off |
| HCTZ urine reduction in AVP-R | 30 % | 30–50 % |
| Indomethacin urine reduction in AVP-R | 49 % | 25–50 % |
| Lithium NDI at 2 years | severity 0.76, urine 4.3 L/d | moderate–severe concentrating defect |
| Amiloride in established lithium NDI | Uosm ×1.57 at 6 months | improvement (Batlle 1985) |
| DDAVP overdose + 4 L/d intake | Na+ 125.8 at day 10 | the clinical range of desmopressin hyponatraemia |

**10-day scenario comparison (v2):**

| Scenario | Urine (L/d) | Uosm | Na+ | Copeptin | Med. gradient |
|---|---|---|---|---|---|
| Normal physiology | 1.20 | 708 | 138.3 | 2.97 | 1.00 |
| Untreated AVP-D | 12.09 | 66 | 145.2 | 0.30 | 0.35 |
| Partial AVP-D | 1.46 | 582 | 141.1 | 2.35 | 0.98 |
| DDAVP 1 µg SC q12h | 1.83 | 463 | 140.8 | 0.30 | 0.97 |
| DDAVP 200 µg PO q8h | 1.88 | 451 | 141.1 | 0.30 | 0.95 |
| DDAVP 120 µg melt q8h | 2.19 | 389 | 141.2 | 0.30 | 0.92 |
| DDAVP 10 µg IN q12h | 5.32 (trough) | 156 | 142.1 | 0.30 | 0.65 |
| DDAVP overdose + 4 L/d | 1.86 | 457 | **125.8** | 0.30 | 0.92 |
| Untreated AVP-R | 7.47 | 110 | 143.4 | 7.85 | 0.52 |
| AVP-R + HCTZ 25 mg | 5.64 | 121 | 142.8 | 12.47 | 0.58 |
| AVP-R + indomethacin | 3.87 | 203 | 141.9 | 6.27 | 0.67 |
| Primary polydipsia | 7.01 | 121 | 135.9 | 1.01 | 0.41 |
| Gestational DI + DDAVP IN | 2.13 | 398 | 141.2 | 2.86 | 0.93 |
| Paediatric 20 kg + DDAVP SC | 1.08 | 223 | 141.5 | 0.30 | 0.82 |
| Tolvaptan 15 mg (comparator) | 6.35 | 130 | 143.1 | 7.59 | 0.41 |

---

## 3. Shiny app

v1's app never loaded the model. It sourced it inside a function:

```r
source_local <- function() { ...; source(here, local = TRUE) }
source_local()
```

`local = TRUE` evaluates the file in the function's own environment, which is
discarded on return, so `di_mod` and `run_scenario` never reached the app.
Behind that, `simulate()` built a patient-specific model from every slider and
then **discarded it**, calling `run_scenario()` — which simulates the library
defaults. Weight, sex, eGFR, both severity sliders, the polydipsia drive and the
pregnancy switch were decorative.

v2 sources the model into the app's own environment and threads the patient
through `run_scenario(..., extra_param = patient())`, applied *before* the
baseline steady state is solved, so the patient the user describes is the
patient whose baseline is simulated. Scenarios that define their own phenotype
say so in the sidebar instead of silently ignoring the sliders.

Verification: 8 tabs, **192/192 outputs rendered across 8 patient profiles** in
`shiny::testServer` (adult AVP-D, untreated AVP-D, 20 kg child, AVP-R on
thiazide, free-phenotype, water-deprivation test, saline test, overdose arm);
the app was then launched and driven in headless Chromium — HTTP 200, all eight
tabs screenshotted, 0 page errors.

---

## 4. References

`python3 scripts/validate_refs.py diabetes-insipidus/di_references.md`

* **v1: 26 of 70 verified.** 42 PMIDs pointed at unrelated papers — almost all
  off by one or two digits, so the citation text was plausible and the link was
  not (e.g. "Disorders of water and salt metabolism associated with pituitary
  disease" linked to a paper on hypopituitarism; Robertson's 1976
  osmoregulation paper linked to "The pharmacology of agents used in outpatient
  anesthesia"). Two further entries carried no PMID at all.
* **Eight citations describe papers that do not exist**, among them
  "Lottermoser K et al. *Pharmacokinetics and pharmacodynamics of intranasal and
  oral desmopressin…* Clin Endocrinol 1997" and "Garrahy A, Thompson CJ.
  *Diabetes insipidus: a clinical guide.* Eur J Endocrinol 2024". These were
  replaced with real sources for the same points — for desmopressin
  bioavailability, Fjellestad-Paulsen's actual route-comparison work.
* Seven **calibration sources added** for structures v2 introduces: Edelman 1958
  (plasma Na+ relation), Harrington & Valtin 1968 (medullary washout and its
  gradual correction), Ecelbarger 1998/2001 (vasopressin escape), Knoers 1990
  (amiloride–HCTZ vs indomethacin–HCTZ in nephrogenic DI), Fenske 2018 (the
  copeptin test and its 4.9 pmol/L cut-off), Jakobsson 1994 (urine-volume
  targets for the AVP-R treatment arms).
* **v2: 76/76 verified, 0 need attention.** Software and tools are now listed
  separately as unnumbered entries, since they have no PubMed record.

---

## 5. Mechanistic map

Re-rendered after four corrections:

1. **Inhibition had no notation.** Tolvaptan→V2R, amiloride→ENaC,
   thiazide→NCC, lithium→AQP2 gene and the desensitisation and
   trafficking-defect edges were plain arrowheads, which read as activation.
   All now carry `arrowhead=tee`.
2. **The desmopressin node claimed "EC50 ~0.4 pmol/L" and "~10× V1a sparing"**,
   neither of which matched the model. Replaced with the molar-equipotency
   statement the v2 model implements and the measured t½.
3. **The hypertonic-saline copeptin test was attributed to "Christ-Crain 2019
   NEJM".** That paper is Fenske 2018 NEJM; Christ-Crain 2019 is the Nature
   Reviews primer. Corrected, with the 4.9 pmol/L cut-off added.
4. **Medullary washout and vasopressin escape were absent** although both are
   now states in the model. Added as nodes and wired in.

Checked for stray nodes (edges referencing undeclared names, which Graphviz
silently creates outside every cluster): none. 149 declared nodes, 12 clusters.

---

## 6. Residual limitations and misses

Recorded rather than tuned away:

1. **Inter-route equivalence is driven purely by bioavailability.** 10 µg
   intranasal q12h under-replaces relative to 1 µg SC q12h in the model (trough
   urine 5.3 vs 1.8 L/d), because F × dose delivers 400 ng/d against 2000 ng/d.
   Published equivalence tables treat these doses as comparable, which implies
   either a higher effective nasal bioavailability or a steeper concentration–
   response relation than the model uses. Both are plausible; neither is
   resolved here. The route-spread check is therefore a loose band (≤ 2.5×).
2. **Amiloride's prevention of lithium NDI is an extrapolation.** The human
   evidence (Batlle 1985) is for amiloride added to *established* lithium NDI,
   which the model reproduces directly. The 2-year prevention arm has no human
   controlled data behind it and its target band is deliberately wide
   (severity ratio ≤ 0.85; model 0.77).
3. **Amiloride adds nothing to thiazide in congenital AVP-R** in this model,
   because its only mechanism here is blocking lithium entry. Clinically the
   amiloride–thiazide combination is used (Knoers 1990), with potassium sparing
   as the main rationale. The scenario is kept and the absence of an additional
   volume benefit is a known gap, not a claim.
4. **Symptomatic water aversion is a phenomenological guard.** Voluntary intake
   is suppressed as plasma Na+ falls below ~127 so that the overdose arm
   plateaus in the clinically observed low 120s instead of diluting without
   limit. This stands in for nausea and obtundation and is not a measured
   relation. **The model is not validated below Na+ ≈ 120.**
5. **The water deprivation test reaches Na+ 153 by 8 h** in complete AVP-D, and
   the hypertonic saline arm reaches 155 even with the infusion stopped at the
   Na+ 150 target, because an untreated AVP-D patient denied water keeps losing
   free water after the infusion ends. This is why the real protocols are
   stopped on weight loss or sodium rather than run to a fixed clock; the model
   reproduces the reason for the stopping rule rather than the stopping rule.
6. **Copeptin's elimination half-life is an assumption** (`KCP_DEG = 0.6/h`).
   The assay is well characterised; the plasma kinetics of the peptide are not.
7. **Lithium NDI timescale is phenomenological.** Accrual and reversal rate
   constants were fitted to give a moderate-to-severe defect after ~2 years and
   partial reversal over ~1 year, consistent with the clinical literature, but
   they are not identified from kinetic data.
8. **Long-term adaptation is out of scope**: nephron loss from chronic lithium,
   chronic hyponatraemia-related osmolyte adaptation, and the osmotic
   demyelination risk of rapid correction are represented only as a hazard
   integral, not as mechanisms.

---

## 7. Files changed

| File | Change |
|---|---|
| `di_mrgsolve_model.R` | rebuilt as v2.0: 27 compartments, 24 scenarios, `di_baseline()`, `di_check()` with 46 targets |
| `di_shiny_app.R` | rebuilt on the single mrgsolve source; patient inputs now drive the simulation |
| `di_references.md` | 42 PMIDs corrected, 8 non-existent citations replaced, 7 calibration sources added; 76/76 verified |
| `di_qsp_model.dot` / `.svg` / `.png` | inhibition semantics, desmopressin pharmacology label, copeptin-test attribution, washout and escape nodes; re-rendered at 150 dpi |
| `README.md` | rewritten to describe what the model now does |
| `di_validation_report.md` | this report |
