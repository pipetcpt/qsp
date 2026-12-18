# Dyslipidemia QSP Model — Validation Report

| | |
|---|---|
| **Date (UTC)** | 2026-12-18 |
| **Directory** | `dyslipidemia/` |
| **Validated by** | Claude Code · `claude-opus-5-5` (Claude Opus 5.5) |
| **Model before** | v1.0.0 (2026-06-17) |
| **Model after** | v2.0.0 |
| **Verdict** | **FAIL → PASS (v2)** |

---

## 1. Summary

v1.0 compiled and ran, which no previous failing model in this library had
managed, and that made its failure harder to see: the script printed a
calibration table and a set of plots that looked plausible. Running it
revealed that the **untreated patient did not stay at baseline for even one
day**. With no drug of any kind, LDL-C fell from 130 to 47 mg/dL in 24 hours
and settled at 14.6 mg/dL — lower than any trial has achieved with triple
therapy. Bile acids rose 157-fold, foam cells 490-fold, plaque 374-fold, a
state variable went negative, and the integrator eventually broke, dropping
free PCSK9 from 690 to 0.3 ng/mL with no antibody present. Against that
moving baseline every efficacy number in the file was meaningless, and
indeed atorvastatin 40 mg reported −70 % (target −49 %) and triple therapy
reported an LDL-C of 3.7 mg/dL.

Three further defects were structural rather than numerical. **Inclisiran
was inert** — its only compartment was an SC depot emptied at 0.30 h⁻¹, so
the ORION arm was numerically identical to statin alone and the entire point
of a twice-yearly siRNA was absent. **Rosuvastatin was dead code**, its
plasma concentration hard-coded to zero. And the **statin had no
dose-response**: with an IC50 of 0.12 ng/mL against a 40 mg Cmax of ~28
ng/mL, the Hill term was saturated at every dose, so 10 mg and 80 mg were
identical.

Separately, the **Shiny app never used the model**. It carried its own
hard-coded table of percent reductions per drug and dose, so the dashboard
and the ODE system could not disagree because they were never connected. Its
Pooled Cohort Equations used −29.799 as the mean for white women — that is
the ln(age) coefficient, not the group mean (−29.18) — inflating every
woman's 10-year ASCVD risk by about 90 %.

The **mechanistic map could not be rendered at all**: plain `dot` failed
with `trouble in init_rank` and wrote no file, so the committed SVG and PNG
were stale artefacts of an older revision of the DOT source.

Finally, the **references were almost entirely mis-linked**. The titles,
authors, journals and years were genuine, but the PMIDs pointed at unrelated
papers. Reference 1 (Goldstein & Brown on the mevalonate pathway) linked to
an article on progesterone receptors in uterine myomas; IMPROVE-IT linked to
a study of enteric pathogens in poultry; the ESC/EAS guideline linked to a
paper on pharmacy services. Four cited systems-pharmacology papers do not
appear to exist, and three more padded the list with modelling papers on
bone remodelling, industrial biotechnology and the Warburg effect.

v2.0 is a 35-ODE rebuild whose untreated baseline is an **exact fixed point
by construction**, calibrated against 43 published targets, of which 41 are
met.

---

## 2. What was checked, and what was found

### 2.1 ODEs — the baseline was not a steady state

Simulating v1 with no treatment at all:

| State | Day 0 | Day 1 | Day 365 |
|---|---|---|---|
| LDL-C (mg/dL) | 130 | 47.3 | 14.6 |
| VLDL (mg/dL) | 30 | 1.81 | 1.68 |
| IDL (mg/dL) | 15 | 2.06 | 1.89 |
| Surface LDLR (norm.) | 0.5 | 0.062 | 0.118 |
| **Internalised LDLR** | 0.5 | 0.053 | **−0.0087** |
| Free PCSK9 (ng/mL) | 250 | 307 | **0.3** |
| Bile acid pool | 1.0 | 107 | 157 |
| Foam cells | 0.20 | 1.11 | 80.5 |
| Plaque | 0.15 | 0.151 | 56.1 |

Every one of these is a defect:

- **`LDLR_INT` goes negative.** A physical pool below zero.
- **The LDL-receptor cycle lost mass.** `dxdt_LDLR_INT` carried a term
  `−KRECYC_LDLR * LDLR_INT` for recycling, but that flux appeared in no
  other equation. Receptors left the endosome and entered nothing. The
  declared parameter `LDLR_TOT = 1.0` was never used.
- **The declared initial conditions were not solutions.** `CHOL_HEP_0` was
  derived from the synthesis and degradation terms only, ignoring the
  intestinal-absorption, bile-acid and LDL-recapture terms that the ODE
  actually contains, so `dCHOL_HEP/dt` was +18.6 mg/dL/h at t = 0.
  `BILE_0` was set to a ratio of two rate constants (1.0) when the
  equation's own steady state was 150. `PCSK9_PL_0` was 250 ng/mL while the
  comment two lines above states the steady state is 690.
- **`CHOL_INT` mixed units.** `CHOL_DIET` was documented as a *daily*
  dietary input but used as an hourly rate, making absorption 24× too fast.
- **The integrator broke.** With foam cells and plaque growing without
  bound the system became stiff, and free PCSK9 collapsed from 690 to
  0.3 ng/mL between days 90 and 180 in a run containing no antibody.

### 2.2 Drug mechanisms

- **Inclisiran did nothing.** `dxdt_INCL_SC = −KA_INCL*INCL_SC −
  KOUT_INCL*INCL_SC` with `KA_INCL = 0.30 h⁻¹` emptied the depot within a
  day, and the "plasma concentration" driving the effect was the depot
  itself. The scenario table confirms it: *Atorvastatin + Inclisiran* and
  *Atorvastatin alone* both reported exactly −69.6 %.
- **Rosuvastatin was dead code.** `Cp_ROSU = 0.0;` with the comment
  "rosuvastatin included via separate event". Its six PK parameters were
  never read; `USE_ROSU = 1` with `USE_ATOR = 0` gives `inh_HMGCOA = 0`, so
  a rosuvastatin scenario is an untreated scenario.
- **No statin dose-response.** `IC50_ATOR = 0.12 ng/mL`. Atorvastatin 40 mg
  reaches ~28 ng/mL, so the Hill term sat at its `EMAX_STAT` of 0.85 at
  every dose and at every trough.
- **Unit mismatch in the PCSK9–antibody binding.** The same binding flux was
  written twice with different scaling — `KBIND*PCSK9_PL*(EVOL_C/V1_EVOL)`
  in `dxdt_EVOL_C` and the same expression times `1e3` in `dxdt_PCSK9_PL` —
  so antibody mass and PCSK9 mass were removed at rates differing by 1000×.
- **Triglycerides were not modelled**: `TG = VLDL * 5.0`, an algebraic proxy
  on a VLDL pool that had itself collapsed to 1.7 mg/dL.

### 2.3 Code

The script runs, but `run_scenario()` (lines 550–567) assigns `mod_sc` and
then returns an undefined `out_sc`; it would error if called. It is dead
code — the `lapply` below re-implements it.

The shipped run prints `NaN` for the natural-history arm's week-52 LDL-C.

### 2.4 Calibration — v1 against its own stated targets

| Scenario | v1 model | v1's own stated target |
|---|---|---|
| No treatment | **NaN** | baseline |
| Atorvastatin 40 mg | −69.6 % | −49 % |
| + Ezetimibe | −86.2 % | −67 % |
| + Evolocumab | −93.7 % | −73 % |
| Triple therapy | −97.2 % (LDL-C 3.7 mg/dL) | ~−80 % |
| + Inclisiran | −69.6 % (identical to statin alone) | ~−50 % |

### 2.5 Shiny app

- Never loaded the model. No `mread`, no `mcode`, no `source` of the model
  file; `drug_pd_ldl_reduction` was a hard-coded list of percent changes.
- Pooled Cohort Equations used `mean_coef = -29.799` for women instead of
  −29.18, overstating women's 10-year risk by a factor of ~1.9.
- Inclisiran's plasma half-life was entered as `t_half = 9.4` and used as
  **days**; it is about 9 **hours**. The long action of inclisiran comes
  from hepatic RISC residence, not from plasma persistence.

### 2.6 Map

`dot -Tsvg dyslip_qsp_model.dot` exited with `Error: trouble in init_rank`
and produced **no output file**. The committed SVG and PNG therefore did not
correspond to the committed DOT source. The graph renders only with the
non-default `-Gnewrank=true`.

### 2.7 References

`python3 scripts/validate_refs.py` initially reported `0/60 verified`. That
turned out to be two separate problems:

1. **A gap in the shared checker.** This file is the only one in the library
   that writes the entire citation *inside* the markdown link text. The
   script strips `[...](...)` before parsing, which left only the italic
   annotation, so it compared an annotation against a PubMed title and
   flagged all 60 without the citations ever being checked.
   `scripts/validate_refs.py` was fixed to use the link text as the citation
   when the link text itself names a PMID — this benefits every future
   validation.
2. **The PMIDs really were wrong.** With the parser fixed, only 15 of 60
   verified. The rest pointed at unrelated papers while the cited titles
   were real, and the checker could usually find the correct PMID at a
   similarity of 1.00.

Examples:

| # | Cited | PMID pointed to |
|---|---|---|
| 1 | Goldstein & Brown, Regulation of the mevalonate pathway | Progestin interactions with progesterone receptors in human myomas |
| 37 | IMPROVE-IT (Cannon 2015 NEJM) | Organic labeling and recovery of enteric pathogens in poultry |
| 47 | 2019 ESC/EAS dyslipidaemia guidelines | Enhancing pharmacy services in a primary care setting |
| 55 | Kinetic models in industrial biotechnology | Systematics of fungi in attine ant gardens |
| 58 | Dose selection based on PBPK approaches | Anosmia after exposure to a pyrethrin-based insecticide |
| 60 | SPIRE / bococizumab (Ridker 2017) | Ticagrelor vs clopidogrel in peripheral artery disease |

Four entries (51, 52, 53, 56) cited systems-pharmacology papers that could
not be found in PubMed under any PMID. Three more (54, 55, 57) were
modelling papers on bone remodelling, industrial biotechnology and the
Warburg effect — real papers, but with no connection to lipid metabolism.

---

## 3. What v2.0 is

### 3.1 An exact fixed point

Every synthesis and secretion constant is solved in `$MAIN` from the chosen
baseline state, so `d/dt = 0` identically at `t = 0`. Nothing is tuned by
hand to "look steady". The untreated 365-day run drifts by **9.9 × 10⁻⁹ %**
at most across all 14 non-plaque state variables.

Because the constants are solved from the baseline rather than fixed, *any*
phenotype is a fixed point: setting `LDL_BL = 260` for heterozygous familial
hypercholesterolaemia holds LDL-C at 260.0 mg/dL untreated, and the drug
responses are then computed from there.

Plaque is deliberately *not* a fixed point — untreated atheroma should
progress, and it does, at +0.49 percentage points of atheroma volume per
year.

### 3.2 One node for every PCSK9 drug

The central structure is that PCSK9 does not block LDL uptake; it raises the
fraction φ of *internalised* receptors diverted to the lysosome instead of
recycling (Zhang 2007 JBC, PMID 17452316). At steady state this gives

> surface LDLR ∝ SREBP-2 activity / φ(PCSK9)

so a statin (which raises SREBP-2 *and*, through the same SREBP-2 node,
raises PCSK9 and hence φ) and a PCSK9 inhibitor (which lowers φ) act on the
same quantity through different terms. The LDL-receptor cycle is closed and
mass-balanced: synthesis → surface → endosome → (1−φ) recycled / φ degraded,
with the degraded flux as the only loss.

A consequence that was *not* fitted: because statins raise PCSK9 through
SREBP-2, the model independently reproduces why PCSK9 inhibition is more
effective on a statin background (−65.5 %) than as monotherapy (−53.3 %).

### 3.3 Inclisiran modelled as it actually works

Three compartments: SC depot → plasma (half-life ~9 h, Cmax 494 ng/mL at
Tmax 1.6 h) → a GalNAc/ASGPR-delivered hepatic RISC-loaded pool with a
half-life of about 70 days. That last compartment is what makes twice-yearly
dosing work: the LDL-C trough immediately before the next dose is −52.8 %,
and the peak-to-trough swing across a whole six-month interval is 0.2
percentage points.

### 3.4 Mechanisms v1 lacked entirely

- **Triglycerides** are a real state (`VLDL_TG`) secreted on the same
  particles as VLDL-C, so a statin lowers TG by 19 % without any direct
  action on triglyceride metabolism.
- **HDL** responds through CETP: fewer apoB particles means slower HDL
  catabolism, which is why every LDL-lowering drug raises HDL-C modestly.
- **Bile acid sequestrants** work through FXR/SHP de-repression of CYP7A1
  (Chiang 2009). Without that feedback a resin does nothing at all; with it,
  colesevelam gives −14.4 % LDL-C and the characteristic **rise** in
  triglycerides (+6.1 %).
- **Rosuvastatin, simvastatin and pravastatin** are real, parameterised PK
  sets rather than dead code, and **bempedoic acid** (ACL, upstream of
  HMG-CoA reductase) and **fenofibrate** (PPAR-α) are added.

---

## 4. Calibration results

`Rscript dyslip_calibration_checks.R` → **41 / 43 checks within range (95 %)**,
written to `dyslip_calibration_results.csv`.

### 4.1 Fitted targets

| Target | Model | Observed | Source |
|---|---|---|---|
| Atorvastatin 10 / 20 / 40 / 80 mg, LDL-C | −36.2 / −42.7 / −49.1 / −55.5 % | −37 / −43 / −49 / −55 % | CURVES |
| Rosuvastatin 10 / 20 / 40 mg, LDL-C | −45.0 / −51.9 / −58.5 % | −46 / −52 / −58 % | STELLAR |
| Ezetimibe monotherapy | −17.3 % | −18 % | Dujovne 2002 |
| Ezetimibe added to statin | −23.1 % | −24 % | IMPROVE-IT |
| Evolocumab 140 mg Q2W monotherapy | −53.3 % | −57 % | MENDEL-2 |
| Evolocumab added to statin | −65.5 % | −67 % | LAPLACE-2 |
| Alirocumab 150 mg Q2W added to statin | −61.2 % | −58 % | ODYSSEY LONG TERM |
| Inclisiran on statin, LDL-C (day 510) | −53.6 % | −52 % | ORION-10 |
| Inclisiran on statin, PCSK9 (day 510) | −65.5 % | −70 % | ORION-10 |
| Bempedoic acid monotherapy / add-on | −20.8 / −20.1 % | −21 / −18 % | CLEAR Serenity / Harmony |
| Evolocumab, free PCSK9 | −99.9 % | > −95 % | Gibbs 2017 |
| Colesevelam monotherapy | −14.4 % | −16 % | Insull 2006 |

### 4.2 Independent checks that were not fitted

| Check | Model | Expected | Source |
|---|---|---|---|
| Untreated baseline drift over 1 year | 9.9e−9 % | ≈ 0 | model requirement |
| Atorvastatin 40 mg, triglycerides | −19.3 % | −28 to −12 % | CURVES / STELLAR |
| Atorvastatin 40 mg, HDL-C | +5.5 % | +2 to +10 % | STELLAR |
| Atorvastatin 40 mg, apoB | −47.1 % | −50 to −36 % | STELLAR |
| Fenofibrate, TG / HDL-C | −47.5 % / +8.6 % | −40 % / +9 % | FIELD |
| Colesevelam, triglycerides | **+6.1 %** | +2 to +22 % | Insull 2006 |
| Alirocumab 75 mg added to statin | −39.9 % | −45 % | ODYSSEY COMBO I |
| Evolocumab 420 mg QM vs 140 mg Q2W | 0.0 pp difference | equivalent | DESCARTES |
| Evolocumab added to statin, Lp(a) | −18.5 % | −15 to −35 % | Raal 2014 |
| Atorvastatin 40 mg SS Cmax | 43.6 ng/mL | 18–50 ng/mL | Lennernäs |
| Evolocumab SS Cmax | 21.7 µg/mL | 11–26 µg/mL | Gibbs 2017 |
| Inclisiran plasma Cmax / Tmax | 494 ng/mL / 1.6 h | ~509 ng/mL / 1–8 h | Wright 2020 |
| Inclisiran trough before next dose | −52.8 % | sustained | ORION-3 |
| Inclisiran peak-to-trough swing | 0.2 pp | small | ORION-3 |
| GLAGOV PAV, statin alone | +0.0 pp | +0.05 pp | GLAGOV |
| GLAGOV PAV, statin + evolocumab | −1.0 pp | −0.95 pp | GLAGOV |
| Untreated PAV progression | +0.5 pp/yr | +0.1 to +1.2 pp/yr | natural history |
| Statin effect reached by 4 weeks | 91 % | plateau by 4 wk | class knowledge |
| HeFH baseline held at phenotype | 260.0 mg/dL | 260 | model requirement |
| HeFH on atorvastatin + evolocumab | −82.5 % | −70 to −88 % | RUTHERFORD-2 |

### 4.3 Documented misses

Two checks remain outside their band, both marginally, and both are recorded
rather than hidden:

1. **Atorvastatin 40 mg raises PCSK9 by 25.6 %**, against an observed 29–45 %
   (Careskey 2008). Closing this would require a steeper SREBP-2 response,
   which pushes the statin dose-response and the PCSK9-inhibitor add-on
   effect out of range. The direction and order of magnitude are right; the
   coupling is slightly weak.
2. **Triple therapy gives −88.6 %**, 0.6 percentage points beyond the top of
   the −76 to −88 % band. This is the same structural tension: the model is
   very slightly super-multiplicative when three mechanisms that all
   converge on LDL-receptor number are combined.

A third limitation worth recording is that **alirocumab's free-PCSK9
suppression is incomplete at trough** (−48.7 % at day 365 on the 150 mg Q2W
arm) because its clearance was raised to separate the 75 mg and 150 mg doses.
The LDL-C endpoints for both doses are in range, but the PCSK9 time course
for alirocumab is less faithful than evolocumab's.

---

## 5. Shiny app

Rewritten to `source("dyslip_mrgsolve_model.R")`. Every number on every tab
is a read-out of the simulated ODE system; there are no hard-coded efficacy
tables. Eight tabs: patient profile, pharmacokinetics, lipid response,
mechanism, clinical endpoints, scenario comparison, atherosclerosis,
calibration.

The Pooled Cohort Equations now use the correct group mean for women
(−29.18).

Testing:

- `Rscript dyslip_shiny_test.R` — **20 input sets × 20 outputs = 400 renders,
  400 succeeded, 0 failed.** The input sets cover every drug, both sexes,
  the no-drug path, an FH-level baseline, a 600-day horizon for inclisiran
  and an all-drugs-at-once regimen. Two deliberate `validate()` notices
  (the PK tab when the only selected agent has no PK compartment) are
  classified as notices, not failures.
- Headless Chromium — **all 8 tabs rendered, 0 Shiny error boxes.** One
  console 404 remains, for `strftime-0.9.2/strftime-min.js`; this is a
  packaging gap in the container's bundled DT/shiny assets, not app code,
  and nothing on the page depends on it.

---

## 6. Map

Rewritten so that every node is declared inside its cluster before any edge
is drawn and the graph stays connected, which is what the v1 source
violated. It now renders with stock `dot`, no flags:

- 129 nodes, 14 clusters, 170 edges
- 26 inhibition edges drawn with `arrowhead=tee`
- 35 nodes drawn with a double border, one for each ODE state, matching the
  model exactly
- SVG and 150 dpi PNG regenerated from the current source

---

## 7. References

Rebuilt to **74 references, 74/74 verified against PubMed** (`0/60` before).
Every PMID was fetched and its title compared with the citation. Calibration
sources are cited at the targets they support, and the four fabricated and
three off-topic modelling entries were replaced with two genuine
systems-pharmacology models of this pathway (Gadkar 2014 CPT:PSP; van de Pas
2012 J Lipid Res) and the mechanism papers the v2 structure rests on
(Zhang 2007 on PCSK9/EGF-A, Lagace 2006, Chiang 2009 on CYP7A1/FXR,
Kesäniemi 1983 on the receptor-dependent share of LDL clearance).

A fix was also made to the shared checker `scripts/validate_refs.py` so that
a citation written entirely inside the markdown link text is parsed
correctly. Before this, such a file silently reported every reference as a
mismatch without ever comparing a citation.

---

## 8. Files changed

| File | Change |
|---|---|
| `dyslip_mrgsolve_model.R` | Rewritten, v1.0 → v2.0 (35 ODEs, 16 scenarios) |
| `dyslip_calibration_checks.R` | New — 43 checks against trial data, optional re-fit |
| `dyslip_calibration_results.csv` | New — generated calibration table |
| `dyslip_shiny_app.R` | Rewritten — now driven by the ODE model, 8 tabs |
| `dyslip_shiny_test.R` | New — 400 forced renders via `testServer` |
| `dyslip_qsp_model.dot` | Rewritten — renders with stock `dot` |
| `dyslip_qsp_model.svg` / `.png` | Regenerated from the current source |
| `dyslip_references.md` | Rebuilt — 74 references, all verified |
| `README.md` | Rewritten for v2 |
| `../scripts/validate_refs.py` | Parser fixed for citations inside link text |

---

*Validation performed by Claude Code Routine on 2026-12-18.*
