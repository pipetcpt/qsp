# Chronic kidney disease QSP model — validation report

**Date (UTC):** 2026-12-15 · **Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Model:** `chronic-kidney-disease/` · **Verdict:** FAIL → PASS (v2 rebuild, 2 held-out misses recorded)

Reproduce with (R 4.3.3, mrgsolve 2.0.1, shiny 1.8.0, Graphviz 2.43.0):

```bash
Rscript ckd_validate.R                       # 44 structural / PK / trial / cross-sectional checks
Rscript ckd_calibrate.R                      # re-derives the 12 fitted parameters (~15 min)
Rscript ckd_shiny_test.R                     # every Shiny output under testServer (82/82)
LC_ALL=C.UTF-8 Rscript -e 'shiny::runApp("ckd_shiny_app.R")'
python3 ../scripts/validate_refs.py ckd_references.md
dot -Tsvg ckd_qsp_model.dot -o ckd_qsp_model.svg
```

---

## 1. Summary

v1 never compiled, and once patched it could not be integrated for more than nine
simulated hours. Its stated steady states were off by about 100-fold. Its README
numbers had therefore never been produced by the model, and 37 of its 40
references were wrong. Nothing in v1 could be kept except the map and the
general disease scope. v2 is a rebuild around the hyperfiltration loop,
calibrated to four trials, and passes 42 of 44 checks.

## 2. What was wrong with v1

### 2.1 It did not compile

```
invalid class "mrgmod" object: compartment should not be in $CAPTURE:
VC_idx,AngII,Aldo,IL6,TNFa,TGFb,Klotho,VitD,EPO,Hepcidin
```

The scenario code would also have failed: it called `mrgsolve::ev_c()`, which
does not exist in mrgsolve.

### 2.2 Patched, the untreated patient could not be integrated past t = 8.8 h

With the capture list fixed, the untreated run stopped at t = 8.79 h with
`h = 7.5e-16` and `istate = -1`. The cause was in the production terms. Every
one of them was about 100× too small for the steady state written next to it,
so all states collapsed from their initial values. Two examples:

| state | stated baseline | implied steady state (prod/deg) |
|---|---|---|
| FGF23 | 100 pg/mL | ≈ 1 pg/mL |
| PTH | 65 pg/mL | ≈ 0.6 pg/mL |
| EPO | 12 mIU/mL | 4 mIU/mL |
| hepcidin | 25 ng/mL | 4 ng/mL |

As FGF23 fell below 50, the calcitriol term `30·(eGFR/eGFR0) / (1 + 0.02·(FGF23 − 100))`
crossed its pole and went singular. That is where lsoda stopped.

### 2.3 Units and structure

- Rates labelled `/day` (nephron loss, fibrosis, Hb turnover, LVH) were run on an
  hourly clock (`end = 3*365*24`), so every disease process ran 24× too fast. PK
  rates were per hour. The two were mixed in one system.
- eGFR was not derived from nephrons. It relaxed toward `eGFR0·Nephron·(1 + 0.12·E_SGLT2 + 0.08·E_RAS)`,
  so drugs **raised** eGFR acutely. That is the opposite of the hemodynamic dip
  that every RAS blocker, SGLT2 inhibitor and finerenone trial reports.
- Dapagliflozin's renoprotection was hard-coded as `−0.3·E_SGLT2` on a pressure
  term. Finerenone's was a set of fixed fractional cuts. No parameter was traceable
  to a trial, despite the header's claim of DAPA-CKD/FIDELIO calibration.
- `CKD_stage` mapped G3a and G3b to the same value.
- The roxadustat and epoetin scenarios used `addl` counts computed in days with
  `ii` in hours.

### 2.4 References: 3 of 40 correct

`validate_refs.py` matched 3 of 40 PMIDs. The others pointed to unrelated papers:
DOLOMITES to a COVID-19 modelling paper, OLYMPUS to brain-tumour deep learning,
a ramipril PK review to a spinal fixator, and a mycophenolate entry to a
vascular-surgery mortality model. Two entries had no PMID at all.

### 2.5 Map

The map rendered, but under `splines=ortho` Graphviz drops every edge label,
so all 65 labelled edges ("inhibits ACE", "1α-hydroxylation", "degrades") were
invisible in the published PNG. There were also four semantic errors:

- TIMP-1 → MMP was drawn as activation.
- FGF23 → Klotho was drawn as a forward "co-receptor" edge.
- Endothelial dysfunction → eNOS was drawn as activation.
- "SGLT2i → ↓TGF" had the direction of tubuloglomerular feedback backwards. SGLT2
  inhibition *restores* TGF.

The README claimed 484 nodes. The file has 176.

## 3. v2

### 3.1 Structure (34 ODEs, time in days)

```
eGFR = 100 · N · H
H   → N^−0.3 · (1 + 0.15·DM) · (1 − dTGF·E_SGLT2) · AT1^gE · (1 − gMh·B_MR) · (SBP/120)^gP   (ceiling 4×)
dN/dt = −kN · N · [ (H − 1)^nG + wD·DM ] · MAC^wI · (1 + FIB) · (1 − dHyp·E_SGLT2)
```

- **Healthy fixed point.** N = 1, DM = 0 and SBP 120 make H = 1 and injury
  exactly 0, and the other states sit at their normal values. Over 10 years the
  maximum relative drift is 5·10⁻⁷ (check S1).
- **Patient baseline.** `ckd_patient()` solves N₀ analytically for the requested
  untreated eGFR and UACR. `ckd_equilibrate()` then freezes nephron loss and lets
  every other state settle. The maximum drift over a frozen year is 1.4·10⁻⁹ (S3).
  The only thing that then moves is the disease itself.
- **RAAS.** Renin is under AT1 negative feedback, so ACE inhibition produces the
  reactive renin rise. 15 % of Ang II comes from chymase (ACE escape). The AT1
  drive of aldosterone is weak (exponent 0.25), which represents aldosterone escape.
  Section 3.3 explains why this mattered for calibration.
- **Finerenone** has an MR effect site (ke0 2.4 /d). Without it, the 2-h plasma
  half-life left the MR unblocked for most of each day and the K⁺ rise could not
  reach FIDELIO's +0.23 mmol/L.
- **CKD-MBD.** Phosphate excretion = GFR × [P] × FE. FE depends on FGF23 ×
  klotho *per nephron* and on PTH. FGF23 senses the phosphate load per filtered
  volume, which is why it rises first and phosphate rises last (Isakova 2011).
- **Anemia.** Renal EPO production is O₂-sensed and scaled by nephron mass.
  Hepcidin is driven by inflammation and reduced clearance, and suppressed by
  EPO (erythroferrone). RBC lifespan shortens with uremia, and Hb is fed through
  a 5-day maturation pipeline.

### 3.2 Calibration (`ckd_calibrate.R`)

Stage 1 fits one parameter per target by root finding. IC50 and uM are fitted
jointly to the four ARTS-DN dose arms. Two passes are run.

| parameter | value | target |
|---|---|---|
| dTGF | 0.0806 | DAPA-CKD T2D acute dip −2.61 |
| gMh | 0.159 | FIDELIO month-4 dip −2.45 vs placebo |
| uS | 0.242 | DAPA-CKD T2D UACR −35.1 % (Jongs 2021) |
| uA | 0.117 | RENAAL proteinuria −35 % |
| gKm | 0.832 | FIDELIO ΔK +0.23 |
| IC50FIN, uM | 0.0385 mg/L, 0.689 | ARTS-DN ratios 0.79/0.76/0.67/0.62 |

Stage 2 fits kN, mMR, dHyp, wI and wD by Nelder–Mead to four chronic slopes:
untreated −5.0, placebo-on-ramipril −3.97, dapagliflozin +2.26 and finerenone
+1.31 mL/min/1.73 m²/y. The SSE is 0.084. **(kN, wD) is not identified:** the
fit
moved wD from 1.9 to 5.1 between passes with no change in fit. The slopes fix
the *share* of hemodynamic versus metabolic injury only loosely.

### 3.3 What calibration taught us

The first structure could not reproduce the trials. Ramipril alone flattened the
chronic slope by 60–70 %, because Ang II drove macrophages, TGF-β and aldosterone
all at once. Through aldosterone, ACE inhibition also cut MR activation by a
third, about as much as finerenone. The model then had no room to give finerenone
its own effect. Weakening Ang II's direct drive of TGF-β (0.4 → 0.15) and of
aldosterone (0.5 → 0.25, aldosterone escape) separated the two drug classes. The
fitted model gives RAS blockade a 25 % slope reduction (held-out H2, band
10–35 %), which matches RENAAL's 25 % fall in creatinine doubling.

## 4. Scorecard — 42 / 44

| group | pass |
|---|---|
| Structural (S1–S8) | 8 / 8 |
| PK (P1–P7) | 7 / 7 |
| Fitted trial anchors (A1–A13) | 13 / 13 |
| Held-out (H1–H16) | 14 / 16 |

Held-out checks that pass include the following:

- Losartan dip −7.9 %.
- Dapagliflozin SBP −2.7 mmHg and finerenone SBP −1.8 mmHg.
- Roxadustat in a Hb-8.9 patient: Hb +2.8 g/dL vs placebo at week 8 (trial +2.3, band 1.6–3.0).
- The FGF23-before-PTH order.
- Phosphate 3.76 mg/dL at eGFR 45 and 4.19 at eGFR 12.
- PTH 64 and 128 pg/mL.
- Calcitriol 21.5 pg/mL at eGFR 20.
- Hb 12.3 and 11.3 g/dL at eGFR 45 and 20.
- Baseline K 4.46 mmol/L on ramipril (FIDELIO 4.37).

### The two misses

1. **H1 — FIDELIO UACR at month 4: model ratio 0.61 vs trial 0.69.** The model
   gives finerenone 20 mg from day 0. FIDELIO started most patients on 10 mg
   (eGFR < 60) and titrated up; the model's own 10 mg ratio at day 90 (0.74) brackets
   the trial value. The fit is to ARTS-DN fixed doses, and it reproduces those.
   The miss is the dosing schedule, not the dose–response.
2. **H7 — roxadustat hepcidin: −2.7 vs −41 ng/mL placebo-corrected.** Hepcidin
   is suppressed only through plasma EPO, and roxadustat raises EPO modestly
   (peak ≈ 41 mIU/mL). Iron stores, iron mobilisation and erythroferrone kinetics
   are not modelled. The Hb response is right for the wrong reason: the model
   gets there through EPO alone.

Further noted limits that the checks pass but do not test:

- Finerenone 20 mg Cmax is 116 ng/mL, below the labelled ~160 ng/mL. The fitted
  effect-site IC50 absorbs this.
- Dapagliflozin is one-compartment with t½ 5.2 h, against a terminal 12.9 h.
  SGLT2 inhibition stays above 0.85 at trough, so the PD impact is small.
- No dialysis or transplant: outputs below eGFR ≈ 10 should not be interpreted.

## 5. App, map and references

- **Shiny.** Rewritten to `source()` the model, where v1 carried its own copy.
  It has 8 tabs: patient profile, PK, kidney PD, endpoints, scenario comparison,
  CKD-MBD biomarkers, anemia therapy, and trial validation. All 82 outputs render
  under `testServer` across 4 input states. Each of the 8 tabs was opened in headless
  Chromium after launch, with 0 output errors and 0 page errors.
- **Map.** The semantic errors in §2.5 are fixed. A v2 hyperfiltration and
  potassium layer was added: SNGFR node, MD → TGF → afferent tone, SGLT2 → ↓MD
  NaCl in diabetes, MR → K⁺ → aldosterone, MR → macrophages, hepcidin ⊣
  erythropoiesis, and fibrosis ⊣ EPO production. Finerenone's
  "peripheral compartment" is now the MR effect site. Layout changed to
  `rankdir=TB, newrank=true, splines=spline`, because Graphviz 2.43's ortho
  router fails (`trouble in init_rank`) on the extended graph and drops labels.
  The map has 179 nodes, 10 clusters and 266 edges, re-rendered to SVG and 150-dpi PNG.
- **References.** Rebuilt: 61 entries, 61/61 verified against PubMed E-utilities,
  with fitted and held-out sources marked.
