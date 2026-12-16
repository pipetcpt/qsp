# Crohn's Disease QSP model — validation report

**Date:** 2026-12-16
**Validated by:** Claude Code (`claude-opus-5`, Claude Opus 5)
**Directory:** `crohn-disease/` (model 117 of 416)
**Verdict:** **FAIL → PASS (v2 rebuild; 61/61 linked references verified)**
**Toolchain:** R 4.3.3, mrgsolve 2.0.1, shiny 1.16.1, ggplot2/plotly/DT;
Graphviz 2.42.2; Python 3.13 (PubMed E-utilities)

---

## 1. Summary

The v1 model had never been run. It failed to compile for **four independent
reasons**, and it is not possible to have produced any of the numbers in the
v1 README from it.

Once patched enough to build, the behaviour was worse than the compile errors
suggested. The untreated patient sat at CDAI exactly 150.00 — the remission
threshold itself — forever; 6-thioguanine nucleotides grew exponentially to
5.3 × 10⁶ pmol/8×10⁸ RBC (therapeutic range 235–450); every intravenous
regimen aborted at runtime; and prednisone was cleared with a half-life of
1.4 h because its absorption rate constant had been written into the ODE as a
second elimination term.

The equations were not repairable in place: the defects were structural, not
arithmetic. **v2 is a 30-state rebuild** in which the disease is one
parameter and every baseline is a solved fixed point. It is calibrated to the
maintenance endpoints of ACCENT I, CHARM, IM-UNITI, GEMINI 2, U-ENDURE and
SONIC, reproducing each trial's own enrichment design, and it is checked
against the induction trials, the published trough concentrations and a set of
mechanism tests that were not used in fitting.

`cd_validation_check.R` reports **70 PASS, 5 MISS, 0 FAIL** across 75 checks.
The 5 MISSes are documented in §6. The Shiny app renders **36/36** outputs.
References: **61 of 61** PubMed-linked citations now resolve to the cited
paper; 26 of them did not before.

---

## 2. What was wrong with v1

### 2.1 It could not be compiled — four separate blocking errors

```
Error: invalid class "mrgmod" object:
  Duplicated model names: A1_IFX A2_IFX ADA_dep A_ADA ... Hgb
```

All 22 compartments were declared twice, once in `$CMT` and again in `$INIT`.
Removing the duplicate exposed three more:

```
82:11: error: redefinition of 'capture C_ADA'      (also C_VDZ, VDZ_RO, C_PRED, C_UPA)
425:19: error: assignment of read-only reference 'MI'   (also CRP, FC, Hgb)
```

`capture C_ADA = C_ADA_c;` collided with the `double C_ADA` declared in
`$ODE` — mrgsolve hoists both into one scope. And the five state clamps
(`if(MI > 100) MI = 100;`) cannot compile at all, because mrgsolve passes
states to `$ODE` as read-only references. A model with five clamps of a kind
that has never compiled is a model nobody ever built.

The Shiny app carried its own condensed copy of the same `$CMT` + `$INIT`
duplication, so it had never run either, and the driver's `mread()` usage in
the README would not have worked regardless (the file is a script, not a
model spec).

### 2.2 Patched into running, the model had no disease

With the four errors fixed, the untreated arm reads:

| week | CDAI | MI | CRP | calprotectin | Hgb | BMD |
|---|---|---|---|---|---|---|
| 0 | 150.000 | 65 | 25.0 | 800 | 10.50 | 1.000 |
| 26 | 150.000 | 65 | 25.0 | 1046 | 11.14 | 0.985 |
| 52 | 150.000 | 65 | 25.0 | 1046 | 11.32 | 0.970 |
| 78 | 150.000 | 65 | 25.0 | 1046 | 11.37 | 0.955 |

Three things are wrong at once:

- **The patient starts exactly on the remission threshold.** `CDAI = 150 +
  (MI − MI0) × 2.2` with `MI(0) = MI0 = 65` makes the baseline CDAI exactly
  150.000, and remission is `CDAI < 150`. Every treated arm therefore
  "remits" on the first integration step, and the untreated arm never does.
  No remission number this model could print would mean anything.
- **Calprotectin rose 31 % and haemoglobin rose 0.8 g/dL with no treatment
  and no change in disease**, because neither production constant had been
  solved for its own steady state. The anaemia of chronic disease resolved
  spontaneously.
- **BMD was the only thing that moved**, and it fell even in a patient with
  no inflammation at all, because `kform_BMD` (0.000195) was set below
  `kresorb_BMD` (0.000200).

### 2.3 Every intravenous regimen aborted

```
[mrgsolve] modeled infusion duration D_CMT or Dn must be positive
           when dosing record RATE is set to -2.
```

The dosing helpers passed `rate = -2` with the comment `# rate=-2 => bolus`.
In mrgsolve `rate = -2` means *duration modelled by `D_CMT`*; with no `D_`
set, the run dies. That is infliximab, ustekinumab induction and vedolizumab —
three of the seven scenarios — plus the population simulation.

### 2.4 6-TGN was an exponential, and prednisone was cleared in 90 minutes

```
dxdt_A_TGN = ka_TGN * F_AZA * (A_TGN > 0 ? A_TGN : 0) - (CL_TGN / V_TGN) * A_TGN;
```

The compartment feeds itself: net +1.18 %/day, compounded on top of daily
dosing. Measured:

| week | 6-TGN (pmol/8×10⁸ RBC) |
|---|---|
| 1 | 834 |
| 8 | 8 082 |
| 26 | 64 580 |
| 52 | 616 800 |
| 78 | 5 347 000 |

against a therapeutic window of 235–450.

Prednisone and upadacitinib had their absorption rate constants written as
*elimination* terms (`dxdt_A_PRED = -ka_PRED*A_PRED - (CL/V)*A_PRED`) while
being dosed straight into the central compartment. Prednisone's total
elimination rate became 12.16/day. `F_PRED`, `ka_PRED` and `F_UPA` did
nothing, and measured prednisolone was 0.000 mg/L at every trough.

### 2.5 Dead parameters and a runaway Treg

Eight `$PARAM` entries were never referenced: `kATI`, `kATI_cl`, `EC50_ATI`
(immunogenicity was `double ATI_eff = 0; // placeholder`, though the map
drew ATI accelerating infliximab clearance), `ka_UST`, `F_UST` (ustekinumab's
subcutaneous maintenance doses went straight into the central compartment),
`ka_PRED`, `F_PRED`, `F_UPA`.

Treg had no bound: `dxdt_Treg = kprol*Treg*(1 + 0.15*E) − kdeg*Treg` grows
exponentially whenever any drug is present. On infliximab, Treg reached 23.2
by week 78 — and because Treg suppresses the MI drive, the resulting
oscillation, not pharmacology, drove the model's apparent "loss of response".

### 2.6 The mechanistic map

- **No inhibitory arrowheads anywhere.** All 217 edges were plain arrows, so
  every drug blockade (`IFX_C1 → TNFa "neutralize"`, `PRED_C → NF_kB "block"`,
  `IL10 → Th17 "suppress"`) read as activation.
- **The `.dot` file did not render.** `dot` aborts with
  `Error: trouble in init_rank` on graphviz 2.42+; the committed SVG and PNG
  had been produced elsewhere and could not be regenerated.
- Node labels carried v1 parameter values (`Vc=4.0 L`, `ka=0.38/day`,
  `V=85 L`), and the README claimed 392 nodes against an actual 136.

### 2.7 References: 26 of 62 PMIDs pointed at the wrong paper

The citations were real; the links were not. A representative sample:

| # | cited | the PMID actually resolved to |
|---|---|---|
| 50 | Harvey & Bradshaw, *A simple index of Crohn's-disease activity* | Bromocriptine and CF 25-397 in tardive dyskinesia |
| 62 | Schulte, *Reduced bone mineral density … in IBD* | Cost-conscious cough control |
| 2 | Burisch, *The burden of IBD in Europe* | Laparoscopic vs open surgery for rectal cancer (COLOR II) |
| 40 | Sandborn, *Upadacitinib in Crohn's disease* | Deferiprone and retinal ganglion cells |
| 54 | Achuthan, *GM-CSF induces CCL17 via IRF4* | Dasatinib and pulmonary hypertension |

Reference 19 was not a Crohn's paper at all — a 1989 study of TGF-α in rat
hepatocytes, sitting in the pathogenesis section.

---

## 3. What v2 is

30 ODE states: 15 drug PK and 15 disease.

**PK.** Infliximab (2-compartment, with a real anti-drug-antibody compartment
whose formation is suppressed by drug cover and which accelerates clearance),
adalimumab (SC depot → central), ustekinumab (SC depot → 2 compartments),
vedolizumab, azathioprine depot → 6-TGN in erythrocytes, prednisone depot →
prednisolone, upadacitinib depot → central.

**Disease.** Epithelial barrier, TNF-α, IL-12/23 p40, IL-17A, IL-6, Th1, Th17,
Treg, mucosal neutrophils, mucosal inflammation, CRP, calprotectin,
haemoglobin, bone mineral density, and a slowly waning placebo/natural-history
term.

Four design rules, each answering a v1 defect:

1. **The disease is one parameter.** `AGL`, the luminal antigenic drive, is the
   only thing separating a healthy mucosa from severe Crohn's. Every baseline
   — CDAI, CRP, calprotectin, haemoglobin, SES-CD — is the steady state the
   network settles into at that drive. The validation battery checks that the
   untreated arm is flat to 1 part in 10¹¹ over 78 weeks, and that it is flat
   *because the derivatives vanish*, not because initial conditions assert it.
2. **Nothing is clamped.** MI is bounded in [0, 100) by a logistic production
   term; the thiopurine, steroid and JAK effects are bounded by Emax forms;
   every feed-forward arm in the cytokine network is saturable. Without the
   last of these the Th1 → p40 → Th1 loop has a pole: at `AGL ≈ 3.5` the first
   draft of v2 diverged to 10⁴⁶ instead of describing a sick bowel.
3. **No compartment feeds itself.** Every orally or subcutaneously dosed drug
   has its own depot.
4. **Neutralisation is neutralisation.** Infliximab and adalimumab partition
   mucosal TNF into bound and free; ustekinumab does the same for p40. They do
   not switch off transcription.

The reference patient (`AGL = 5.0`) solves to CDAI 293, SES-CD 16.4,
CRP 21.3 mg/L, calprotectin 970 µg/g, Hgb 10.3 g/dL, BMD 0.913 — inside the
enrolment window of every trial it is compared against. The healthy control
(`AGL = 1.0`) solves to CDAI 73, calprotectin 45 µg/g, Hgb 14.5, BMD 1.000.

---

## 4. Calibration

A deterministic patient gives one trajectory; a trial reports the fraction of
patients crossing a threshold. The two are only comparable through a
population, so all remission rates come from a 500-subject virtual population
with between-subject variability in clearance, immunogenicity, TPMT activity,
disease severity, and — the part that produces primary non-responders —
how much of a given patient's disease each mechanism can reach.

**Six parameters were fitted, each to one trial endpoint:**

| Parameter | Fitted to | Design reproduced |
|---|---|---|
| `Kd_IFX` = 10.48 | ACCENT I, 28 % at week 54 | w2 CDAI-70 responders |
| `Kd_ADA` = 7.95 | CHARM, 36 % at week 56 | w4 CDAI-70 responders |
| `Kd_UST` = 1.87 | IM-UNITI, 53 % at week 44 | w8 CDAI-100 responders |
| `Kd_VDZ` = 14.94 | GEMINI 2, 39 % at week 52 | w6 CDAI-70 responders |
| `Emax_UPA` = 0.688 | U-ENDURE, 47.6 % at week 52 | w12 CDAI-100 responders |
| `aTGN_apop` = 0.164 | SONIC azathioprine arm, 30.0 % at week 26 | ITT |

Each of those trials re-randomised only its induction responders, so a
published maintenance rate is **not** comparable to an unenriched arm.
`cd_enrich()` reproduces each design exactly — which visit, which response
criterion — and the battery compares like with like. The placebo magnitude was
solved separately against the ACCENT I placebo arm (14 % at week 54).

The four `Kd_*` constants are **apparent, population-level constants, not
binding affinities** — infliximab binds soluble TNF with a Kd near 0.1 nM.
They absorb mucosal drug penetration, the local membrane-bound and
matrix-sequestered target pool, and the share of disease each mechanism cannot
reach. The model code says so at the point of definition, and the Shiny app
says so on its model tab. The one place where a true binding constant is
needed — the α4β7 receptor occupancy that Rosario 2015 measured — now has its
own parameter, so the model reports 99.3 % occupancy and 39 % *functional*
homing blockade as the two different quantities they are.

---

## 5. What passes

**Everything below was held out of fitting.**

*Pharmacokinetics* — infliximab week-14 trough 4.45 and week-54 trough
2.99 µg/mL (ACCENT I ≈ 3.5); peak 98.5 µg/mL after 5 mg/kg; adalimumab trough
6.03 µg/mL at 40 mg EOW; ustekinumab 2.16 µg/mL at 90 mg q8w (IM-UNITI ≈ 2.0);
vedolizumab 12.49 µg/mL (GEMINI ≈ 11–12); 6-TGN 316 pmol/8×10⁸ RBC at
2.5 mg/kg/day; prednisolone peak 0.43 mg/L; upadacitinib trough 16.3 ng/mL.

*Trial endpoints not used in fitting* — all three SONIC arms ordered
correctly with infliximab monotherapy at 53.0 % (trial 44.4 %); infliximab
induction remission 40.4 % at week 4 (Targan 33 %); ustekinumab 47.0 % at
week 8 (UNITI-2 40.2 %); upadacitinib 48.8 % at week 12 (U-EXCEL 49.5 %);
vedolizumab 11.6 % at week 6 (GEMINI 2 14.5 %); both placebo arms inside the
published 6.8–36 % spread; every active arm beating placebo at its primary
visit; vedolizumab gaining more than infliximab between weeks 6 and 26, which
is the known difference in onset.

*Mechanism* — CRP falls 64 % by week 12 and into single figures by week 52;
calprotectin falls 75 % by week 26; haemoglobin rises 1.3 g/dL by week 52;
epithelial barrier integrity recovers 0.134; anti-TNF stabilises bone while
the prednisone taper costs 3.4 % of it; a fourfold immunogenicity raises the
week-52 CDAI and halves the trough; TPMT-deficient patients accumulate exactly
4× the 6-TGN; infliximab dose-response is monotone from 100 to 700 mg; and
newly active disease loses 1.06 %/year of bone.

*Numerical* — the healthy fixed point is exact to 10⁻¹⁶ for every cytokine and
cell state; no state goes negative in any arm; nothing diverges; MI stays
below 100 with no clamping anywhere; and every one of the 125 declared
parameters is used by the equations.

---

## 6. Recorded misses

Five checks do not meet their tolerance. They are counted as MISS, not
hidden, and the battery exits 0 only because none of them is a FAIL.

1. **Combination therapy is over-predicted (three checks).** SONIC's
   combination arm reached 56.8 %; the model gives 88.8 %. Infliximab and
   azathioprine act on independent arms here — TNF neutralisation versus
   T-cell commitment and apoptosis — and independent inhibitions multiply. The
   real benefit is closer to additive, and a large part of it runs through
   azathioprine suppressing anti-infliximab antibodies. The model *has* an ATI
   compartment but does not couple the thiopurine to it. Ordering and
   direction are right; the magnitude is not. Coupling 6-TGN to ATI formation
   is the obvious next change.
2. **Infliximab CDAI-70 response at week 4 is 99 % against a trial 81 %.**
   The model has no primary mechanical non-response: every subject gets at
   least a partial fall from the induction peak, so a 70-point bar is cleared
   by almost everyone. The 100-point bar, which does discriminate, is
   reproduced.
3. **Adalimumab induction at week 4 is 21.8 % against CLASSIC-I's 36 %** — a
   near miss, 0.2 points outside the band. Adalimumab was fitted to CHARM
   maintenance, and at week 4 its subcutaneous depot has not yet delivered
   what a single infliximab infusion gives on day 1.

Two further limitations are not expressible as a single check. Placebo
remission across these trials ranges from 6.8 % (GEMINI 2, week 6) to 29.1 %
(U-EXCEL, week 12); one virtual placebo arm cannot match them all, which is
why each drug was fitted to its trial's effect over placebo. And fistulising
and stricturing disease, surgery, and the extraintestinal manifestations drawn
on the mechanistic map are not in the ODE model.

---

## 7. Everything else in the directory

**Map.** The `.dot` now renders (`newrank=true` works around the graphviz
2.42+ `init_rank` abort, with a comment saying why). 32 inhibitory edges carry
tee heads. The drug cluster was rebuilt to match v2: adalimumab, ustekinumab,
azathioprine, upadacitinib and prednisone now have the depot compartments the
model gives them, and every label carries a v2 parameter value. Re-rendered at
**141 nodes, 223 edges, 10 clusters**.

**References.** 26 wrong PMIDs corrected, reference 19 replaced with a
Crohn's fibrosis paper, reference 36's title corrected to the record its PMID
identifies. `scripts/validate_refs.py` now reports **61/62 verified**; the
remaining one is Hindmarsh's ODEPACK book chapter, which has no PubMed record
and never did. A bug in that shared script is also fixed: it assumed a bolded
chunk was the title, and this file bolds the *journal*, so it had flagged all
62 correct-and-incorrect references alike and would have done the same to any
other file in this format.

**Shiny.** Rebuilt as 8 tabs and now sources the simulation driver, so the
dashboard, the scenarios and the validation battery run the same equations.
36/36 outputs render under `shiny::testServer`, across two different patients
and two different arms.

**Figures.** `cd_scenarios.png` regenerated from the running model: the q8w
infliximab sawtooth in free TNF, the week-10 relapse when the steroid taper
ends, and the bone cost of that taper are all visible and all emergent.

---

## 8. Files

| File | Status |
|---|---|
| `cd_model_code.R` | **new** — the single model spec all three consumers source |
| `cd_mrgsolve_model.R` | rewritten — driver, patient construction, population, enrichment |
| `cd_validation_check.R` | **new** — 75 checks, 70 PASS / 5 MISS / 0 FAIL |
| `cd_validation_results.csv` | **new** — machine-readable results |
| `cd_shiny_app.R` | rewritten — 8 tabs, sources the driver |
| `cd_qsp_model.dot/.svg/.png` | inhibition arrowheads, v2 PK, re-rendered |
| `cd_references.md` | 26 PMIDs corrected, 1 reference replaced |
| `cd_scenarios.png` | **new** — regenerated from the running model |
| `README.md` | corrected against what the files actually contain |
| `scripts/validate_refs.py` | bug fix: a bolded journal is not a title |
