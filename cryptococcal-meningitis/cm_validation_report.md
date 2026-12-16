# Validation report — HIV-associated Cryptococcal Meningitis QSP model

| | |
|---|---|
| **Date (UTC)** | 2026-12-16 |
| **Model directory** | `cryptococcal-meningitis/` |
| **Validated by** | Claude Code · `claude-opus-5-5` (Claude Opus 5.5) |
| **Verdict** | **PARTIAL → PASS** (v1.1; no rebuild needed) |
| **Harness** | `cm_validation_check.R` → `cm_validation_results.csv` (49 checks) |
| **Environment** | R 4.3.3, mrgsolve, shiny, DT, ggplot2; Graphviz 2.43; Python 3 (stdlib only) |

---

## 0. Summary

This is the first model in the validation queue that **did not need to be
rebuilt**. It compiled on the first attempt, its untreated presenting state
was its own construction rather than a hand-set vector, its 53-state ODE
system reproduced the independent pure-Python RK4 reference to three or four
significant figures in every scenario, and its calibration table matched the
published trials it claims to match. Every quantitative claim in the file
headers and in `README.md` was re-measured here and all but four reproduced
exactly.

Five defects were found and fixed. One of them is material:

1. **The therapeutic lumbar puncture was solver-dependent** (the only
   substantive defect). The LP is a 30-minute (0.0208 d) drainage window
   driving a stiff proportional drain. LSODA steps over a window that narrow
   and interpolates back, so the answer depended entirely on the `hmax`
   argument that happened to be hard-coded in the drivers. The same regimen
   drained **137.8 mL at `hmax = 0.02`, 66.1 mL at `hmax = 0.05`, and 68.5 mL
   at mrgsolve's own default** (no step limit) — 10-week mortality 19.7 %,
   22.2 % and 22.9 %, and a pressure–time integral above 250 mmH₂O of 0.5,
   37.6 and 69.0 mmH₂O·day. Anyone calling `mrgsim()` on this model without
   copying the driver's `hmax` silently got the wrong answer for the model's
   own headline intervention, and the Shiny app's ART-timing panel already
   did exactly that (it used `hmax = 0.05`).
2. **The Shiny ART-timing sweep used different solver settings from every
   other panel** (`hmax = 0.05` against 0.02), so with lumbar punctures
   selected it contradicted the rest of the dashboard.
3. **Three references cited two papers under one PMID link**, leaving the
   lead paper of each entry unverifiable.
4. **Flucytosine concentrations were labelled "peak"** when the model gives
   5FC as a continuous daily-average input, so they are daily averages.
5. Four documented numbers had drifted from what the model actually produces,
   and `cur_data_all()` (deprecated in dplyr 1.1) was still in the Shiny app.

After the fixes, **49/49 checks pass, all 16 scenarios are solver-independent,
47/47 PMIDs verify against PubMed, and all 175 Shiny renders and 9 browser
tabs are clean.**

---

## 1. References

`python3 scripts/validate_refs.py cryptococcal-meningitis/cm_references.md`

| | before | after |
|---|---|---|
| entries | 44 | 47 |
| PMIDs verified against PubMed title | 41 | **47** |
| needing attention | 3 | **0** |

The three failures were all the same defect: an entry that cites **two**
papers but carries only **one** PMID link, which belongs to the *second*
paper. The lead paper — the one the entry is indexed under and the one the
model actually leans on — had no link at all and had never been checked.

| # | lead paper with no link | PMID the entry carried | correct PMID, now added |
|---|---|---|---|
| 12 | Ngan NTT, Flower B, Day JN. *Treatment of cryptococcal meningitis: how have we got here and where are we going?* Drugs 2022;82(12):1237-49 | 31584146 (Rhein, sertraline PK-PD) | **36112342** |
| 32 | Stone NR, Bicanic T, Salim R, Hope W. *Liposomal amphotericin B (AmBisome®): a review…* Drugs 2016;76(4):485-500 | 30688656 (Rhodes, ploidy/azole resistance) | **26818726** |
| 38 | Yang C, Huang Y, Zhou Y, Zang X. *Cryptococcus escapes host immunity: what do we know?* Front Cell Infect Microbiol 2022;12:1041036 | 30670549 (Sabbatini, GXM epitope) | **36310879** |

Entry 32 is not a cosmetic case: Stone 2016 is the stated source of the
liposomal amphotericin PK structure (Cmax ≈ 120 µg/mL after 10 mg/kg,
terminal t½ ≈ 10 d) on which the entire AMBITION arm rests, and it was the
one reference in the file that nothing pointed at.

Each was split into two numbered entries with its own link and annotation,
the list was renumbered (44 → 47), and the single internal cross-reference
that moved (`#16` → `#17`, Rolfes 2014 on therapeutic lumbar puncture) was
updated.

---

## 2. ODEs, units and mass balance

| check | result |
|---|---|
| compiles and loads | yes, first attempt, 0.8 s |
| compartments | 53 |
| parameters | 204 (172 physiological + 32 regimen switches) |
| untreated presenting state | the model's own 70-day clamped relaxation, not a hand-set vector |
| negative or non-finite states, 16 scenarios × 182 days | none |
| AmB-d mass balance over an 840 mg course | residual **0.066 mg** (0.008 %) |
| units | time days throughout; drug amounts mg, concentrations µg/mL; CSF pressure held in cmH₂O internally and converted once (×10) for read-out — consistent everywhere checked |

`Vex` (excess CSF volume) does go mildly negative — to −3.9 mL by day 182 on
treated arms, i.e. an opening pressure of ~104 mmH₂O. That is **not** a
defect: `Vex` is a deviation variable whose zero is the healthy CSF volume
(at `Vex = 0`, formation 504 mL/day exactly balances absorption `Pel0/Rout0`),
so negative values are sub-baseline pressure, which is within the normal
range of 100–200 mmH₂O. The harness excludes `Vex` from the non-negativity
assertion and records why.

### 2.1 The defect: a drainage window narrower than the solver step

`$ODE` detects a therapeutic lumbar puncture with
`tt >= tlp && tt < tlp + LP_WIN`, with `LP_WIN = 0.0208 d` (30 minutes), and
inside that window applies a drain of gain 900 mL/day per cmH₂O — a
relaxation with a time constant of about 0.0013 d. Nothing in LSODA's error
estimate can warn it that the right-hand side changed inside a step it has
already taken, so with a step longer than the window the puncture is simply
not seen. Adding output times does not help, because LSODA integrates past
`tout` and interpolates back.

Measured, same regimen (`ambition_lp`, 7 punctures), only `hmax` changed:

| `hmax` | CSF drained | GXM removed | ∫(ICP−250)⁺ | 10-week mortality |
|---|---|---|---|---|
| default (no limit) | 68.5 mL | 5.9 mg | 69.0 mmH₂O·d | 22.9 % |
| 0.05 | 66.1 mL | 6.0 mg | 37.6 mmH₂O·d | 22.2 % |
| **0.02** (what the drivers hard-coded) | 137.8 mL | 10.7 mg | 0.5 mmH₂O·d | 19.7 % |
| 0.005 | 137.8 mL | 10.7 mg | 0.5 mmH₂O·d | 19.7 % |
| 0.001 | 137.8 mL | 10.7 mg | 0.5 mmH₂O·d | 19.7 % |

The converged answer is the 0.02 one, so every published number in this model
is correct — but only because the two drivers (`cm_run()` and the Shiny
`sim()`) both passed `hmax = 0.02`. The model was one argument away from
reporting that the single intervention it calls "the model's largest effect
and it involves no new drug" was half the size.

**Fix.** `$MAIN` now registers the window edges with `self.mtime()`, which
forces genuine solver stops rather than interpolated ones:

```c
if (LP_N > 0.5) {
  for (int jlp = 0; jlp < (int)LP_N; jlp++) {
    double tlp0 = LP_T0 + LP_EVERY * jlp;
    self.mtime(tlp0);
    self.mtime(tlp0 + 0.25 * LP_WIN);
    ...
    self.mtime(tlp0 + LP_WIN);
  }
}
```

After the fix the LP arm returns 137.84 mL, 10.69 mg and 19.67 % at
`hmax` = default, 0.1, 0.05, 0.02, 0.005 and 0.001 — identical to four
significant figures. A sweep over **all 16 scenarios × 5 solver settings**
now finds **zero** scenarios whose EFA, 10-week mortality or drained volume
moves at all; before the fix, `ambition_lp` was the only one that did, so the
defect was isolated to the LP mechanism and no calibrated number changed
(the calibration table is byte-identical before and after).

Dose–response in LP count is now monotone and sensible: 0 / 1 / 3 / 7 / 14
punctures drain 0 / 21.5 / 63.4 / 137.8 / 190.5 mL for 26.1 / 23.4 / 21.0 /
19.7 / 18.8 % 10-week mortality.

### 2.2 Flucytosine is a daily average, not a peak

5FC enters the gut depot as a continuous rate `FC_MGKG × WT`, not as the four
6-hourly doses it is given in, so its plasma profile is flat
(Cmax = Cmin = 33.5 µg/mL on the all-oral arm). Everything that called this a
"peak" was wrong, and the comparison a reader would make — therapeutic
monitoring targets a *peak* of 30–80 µg/mL and a trough below 25 — is not the
comparison the number supports.

A q6h variant was built and run to size the error:

| regimen | continuous (current) | q6h, same daily dose |
|---|---|---|
| all-oral, GFR 92 | 33.5 / 32.3 µg/mL | **40.5 / 23.9** |
| AmB-d + 5FC, GFR 42 | 51.9 / 32.7 µg/mL | **58.6 / 24.5** |
| EFA (both arms) | −0.2746 / −0.4502 | −0.2745 / −0.4502 |
| ANC nadir | 1.68 / 0.89 | 1.67 / 0.90 |
| 10-week mortality | 34.60 / 31.73 % | 34.35 / 31.48 % |

The true peak is ~20 % higher and the trough ~25 % lower, but nothing the
model concludes moves: EFA is unchanged to four decimals, the neutrophil
nadir by 0.01 × 10⁹/L and mortality by 0.25 points. Rebuilding the dosing
would also break the exact agreement with the Python reference, which uses
the same continuous input. **The approximation is therefore kept and the
labels corrected** — "mean"/"highest daily-average plasma 5FC" in the model
header, `README.md` and both Shiny safety tables — with the measurement above
recorded in the model header so the next reader does not have to redo it.

---

## 3. Code

The model compiles and runs end to end in R, and the two independent
implementations agree. Representative values, mrgsolve (LSODA) against
`cm_reference_model.py` (pure-Python fixed-step RK4, standard library only),
both re-executed in this session:

| quantity | mrgsolve | python |
|---|---|---|
| presenting CSF GXM (µg/mL) | 91.52 | 91.78 |
| presenting opening pressure (mmH₂O) | 250.0 | 250.1 |
| presenting outflow resistance (cmH₂O/(mL/min)) | 62.30 | 62.4 |
| EFA, AmB-d 1 mg/kg alone | −0.3133 | −0.313 |
| EFA, AMBITION | −0.4016 | −0.402 |
| EFA, AmB-d 1 mg/kg + 5FC | −0.4482 | −0.448 |
| 10-week mortality, AMBITION | 26.09 % | 26.1 % |
| day of first negative culture | 13.50 | 13.5 |
| free brain sertraline (ng/mL) | 33.85 | 33.8 |
| 26-week mortality, ART day 7 / day 35 | 61.6 / 45.6 % | 61.6 / 45.6 % |
| high-burden phenotype GXM (µg/mL) | 955.9 | 958 |

All 9 calibration arms agree to three or four significant figures. The one
acknowledged structural difference between the two (proportional drain over a
window in R, instantaneous pressure reset in Python) remains, and it is the
source of the 137.8 vs 140.0 mL and 19.7 vs 19.4 % LP numbers.

### 3.1 PK against the literature

| quantity | model | literature |
|---|---|---|
| L-AmB 10 mg/kg Cmax | 114 µg/mL | ~120 (Stone 2016) |
| L-AmB terminal t½ | 11.7 d | ~10 d |
| AmB-d 1 mg/kg Cmax / Cmin | 2.32 / 0.56 µg/mL | 1.5–3.0 / 0.2–0.5 |
| fluconazole 1200 mg steady state | 43 µg/mL | 30–50 |
| fluconazole CSF:plasma | 0.800 | ~0.8 |
| 5FC daily-average plasma, normal GFR | 33.5 µg/mL | q6h peak 30–80, trough <25 |
| AmB-d 2-week GFR nadir / K nadir | 45 mL/min / 3.33 mmol/L | consistent with the trials' renal and potassium toxicity rates |

Dexamethasone is the one exception worth stating: `VDX`/`CLDX` imply a
~59 h half-life, which is the *biological* half-life of the glucocorticoid
effect (36–54 h), not the ~4 h plasma half-life. Since `KDX` is declared as
"concentration for 50 % glucocorticoid effect", `DXc` is an effect-site
surrogate rather than a plasma concentration; this is defensible but the
compartment is named like a plasma compartment and is flagged here.

---

## 4. Calibration

Re-run in this session from a clean build; all 9 arms reproduce.

| scenario | EFA model | EFA published | 10-wk model | 10-wk published | source |
|---|---|---|---|---|---|
| flu800 | −0.101 | −0.07 | 57.7 % | 60.0 % | Longley 2008 |
| flu1200 | −0.125 | −0.11 | 53.7 % | 56.0 % | Nussbaum 2010 |
| oral_acta | −0.273 | −0.28 | 34.6 % | 35.1 % | Nussbaum 2010 / ACTA 2018 |
| ambd_alone | −0.313 | −0.31 | 40.7 % | 43.6 % | Day 2013 group 1 |
| ambd_flu | −0.318 | −0.32 | 36.3 % | 32.6 % | Day 2013 group 3 |
| ambd_5fc07 | −0.384 | −0.40 | — | — | Bicanic 2008 group 1 |
| ambd_5fc | −0.448 | −0.49 | 31.7 % | 30.0 % | Day 2013 group 2 / Bicanic |
| ambd_5fc_1wk | −0.357 | −0.42 | 30.6 % | 27.0 % | ACTA / AMBITION control |
| ambition | −0.402 | −0.40 | 26.1 % | 24.8 % | AMBITION 2022 |

Mean |EFA residual| **0.020** log₁₀/day over 9 arms; mean |10-week residual|
**2.29** percentage points over 8 arms. Three of the nine EFA values were
used to solve the three CNS-delivery parameters (`CLbrD`, `aERG`, `CLbrL`);
the other six are predictions.

**Misses recorded, all of them already declared by the model itself:**

- `ambd_5fc_1wk` EFA −0.357 against −0.42 — the worst residual, and the model
  names it.
- 2-week mortality is over-predicted by 3–4 points on every arm, with the
  cause identified in the header (the burden hazard is instantaneous rather
  than integrated over the preceding days) and deliberately not fixed.
- The partner-drug hazard ratio is 0.85 against ACTA's 0.62, so ergosterol
  antagonism recovers the direction but about half the magnitude.
- The ART-timing gap is 13.8 points against COAT's 15, with no optimum,
  because the model carries no competing risk from leaving HIV untreated; the
  header, the references file and the Shiny caveats all say so.

The references file's §10 ("what the model could not calibrate") is unusually
honest and was checked rather than taken on trust: the pressure and perfusion
hazard coefficients really are fixed rather than fitted, the 13-day antigen
half-life really is inferred rather than measured, and the CNS amphotericin
concentrations really are solved backwards from effect.

---

## 5. Shiny

`shiny::testServer`, all 35 outputs forced under 5 input configurations —
defaults; 7 lumbar punctures + dexamethasone + sertraline + IFN-γ + ART day
14; a custom AmB-d regimen on the 45 kg high-burden phenotype; no antifungal,
never ART, 182-day horizon; and all 16 scenarios compared at once.

**175/175 renders, 0 failures.** Then launched for real and driven in
headless Chromium: **9 tabs, 26 plots, 8 tables, 0 console errors and 0 page
errors.**

Three fixes:

- `output$artSweep` integrated with `hmax = 0.05` while every other panel
  used 0.02. Before the ODE fix above, that made the ART-timing panel
  silently disagree with the rest of the dashboard whenever lumbar punctures
  were selected; it is now 0.02 everywhere, and with the `self.mtime()` fix
  the two would agree regardless.
- `cur_data_all()` has been deprecated since dplyr 1.1.0 and warns on every
  render of the comparison table; replaced with `pick(everything())`.
- Clearing every checkbox in the comparison tab crashed four outputs with
  `Column 'scenario' is not found`. Guarded with
  `validate(need(length(input$cmpSel) > 0, …))`.

---

## 6. Map

`cm_qsp_model.dot` renders cleanly and the committed SVG is byte-identical to
a fresh render, so the map was already current and **was not regenerated**.

| | |
|---|---|
| nodes | 132 (requirement: ≥ 100) |
| clusters | 18 (requirement: ≥ 8) |
| inhibition edges | 36, all drawn `arrowhead=tee` |
| PNG | 16879 × 6645 px from 8103 × 3190 pt = exactly 150 dpi |

Edge semantics were checked against the ODE rather than eyeballed. The one
construction that commonly hides a bug here — `SHED->GXM; LYSIS->GXM;
GSAT->GXM [style=dashed,arrowhead=tee];`, where DOT applies the attribute
list only to the *last* edge — is correct: shedding and lysis feed GXM with
plain arrows and only the saturation term `GSAT` carries the T-bar, which is
what `$ODE` does (`gsat = 1/(1 + GXM/KGsat)` multiplies the production term).
The clusters match the model's own structure, including the two clusters that
carry its thesis (clock 1 vs clock 2) and the two shared oppositely-signed
nodes (ergosterol, GFR).

---

## 7. Documentation corrections

Four numbers in the headers and `README.md` no longer matched the model:

| claim | was | measured here |
|---|---|---|
| parameters | 173 | 204 (172 physiological + 32 regimen switches) |
| ICP stays above 250 mmH₂O until | day 19 | day 17.8 |
| 7 LPs remove | 140 mL, 11 mg GXM | 137.8 mL, 10.7 mg (140.0 is the Python figure) |
| ∫(ICP−250)⁺ with LPs, mortality | 1 → 173, 19.4 % | 0.5 → 172, 19.7 % (R); 19.4 % is Python |

All corrected, with the R/Python split stated where the two implementations
genuinely differ.

---

## 8. What the next pass should look at

1. **Integrate the burden hazard.** The model names this as the cause of its
   one systematic calibration miss (2-week mortality over-predicted by 3–4
   points on every arm) and declines to fix it. Replacing the instantaneous
   `hB · (log₁₀CFU − 3)⁺` with an exposure integrated over the preceding few
   days is a contained change and would test the diagnosis.
2. **The partner-drug gap.** Ergosterol antagonism delivers HR 0.85 against
   ACTA's 0.62. The header says "the rest must lie in the reservoir
   dynamics"; `kSeed`/`kShed`/`Fpmax` are unidentified and nothing in the
   calibration set constrains them, so this is where to look.
3. **Sertraline's half-life.** `VSR`/`CLSR` give ~17 h against a literature
   ~26 h. It does not matter for the model's conclusion (the free brain
   concentration is 0.56 % of the in-vitro EC50, so nothing is close), but it
   is the loosest PK parameter in the file.
4. **The 70-day burn-in clamp** is a documented modelling choice rather than
   an equilibrium, worth 6 mmH₂O of presenting pressure. Making the clamp
   length a phenotype axis would turn an acknowledged approximation into the
   result the header already says it is ("how much presenting pressure
   depends on how long the patient has been ill").
5. **Dexamethasone PK labelling**, as noted in §3.1.
