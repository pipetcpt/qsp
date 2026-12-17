# Diabetic Nephropathy QSP model — validation report

**Date (UTC):** 2026-12-17
**Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5), under the
repository's model re-validation routine (alphabetical order, `validation.md`)
**Environment:** R 4.5.x, mrgsolve 2.0.1, Graphviz 2.42.2, Python 3.13 +
SciPy 1.18, headless Chromium (Playwright)
**Verdict:** FAIL → PASS — **rebuilt** as v1.1. The 2026-06 model could not be
repaired in place, because after the compile errors were patched it had no
bounded solution.

---

## Summary

`dn_mrgsolve_model.R` had never been executed. It failed three times before
reaching the solver, called a function mrgsolve does not export, and once those
were patched the ODE system diverged: a TGF-β → ROS → TGF-β loop with net gain
+0.19 day⁻¹ drove TGF-β to 4.5 × 10²⁵ AU, the untreated arm terminated the
solver outright, and every treated arm hit the eGFR floor of 5 mL/min within
90 days. Behind the numerical failure were four structural errors that would
have made the model wrong even if it had run — most importantly, **no drug at
any dose could ever lower albuminuria**, because the UACR target was written as
baseline × (1 + non-negative terms). That made the model's own headline
calibration targets (ACEi −30 %, finerenone −31 %) unreachable by construction.

The Shiny app could not start either, and carried a second, separately-edited
copy of the whole ODE system.

20 of the 45 PubMed identifiers pointed at unrelated papers.

v1.1 is a 29-compartment rebuild with fourteen calibration anchors, three
structural diagnostics, an independent Python implementation, and a Shiny app
that sources the model file instead of duplicating it.

---

## 1. The model never ran

In order, each failure found by actually executing the file:

| # | Failure | Detail |
|---|---------|--------|
| 1 | **Does not parse** | `$INIT` entries were space-separated across lines. mrgsolve wraps the block in `list(...)` and evaluates it, so `list(GI_acei=0 CENT_acei=0 ...)` is a syntax error: *"unexpected symbol"*. |
| 2 | **Does not validate** | The same 19 compartments were declared in **both** `$CMT` and `$INIT` → *"Duplicated model names"*. |
| 3 | **Does not validate** | Eight compartments (`TGF_cmpt`, `ROS_cmpt`, `ECM_cmpt`, `Pod_cmpt`, `Fib_cmpt`, `AngII_cmpt`, `BG`, `AGE_cmpt`) were listed in `$CAPTURE` → *"compartment should not be in $CAPTURE"*. |
| 4 | **Missing function** | `build_events()` combined regimens with `ev_c()`. mrgsolve 2.0.1 exports `ev`, `ev_seq`, `ev_rep`, `ev_rx`, `ev_days` — not `ev_c`. Scenarios S4, S5 and S6 therefore errored, as did every multi-drug scenario in the app. |
| 5 | **Broken dplyr** | `gfr_slopes` called `lm(eGFR ~ time_yr, data = .)` inside `summarise()`, where `.` is not the group data. |
| 6 | **Nonexistent slot** | `length(mod@cmtL)` — not how compartments are counted in mrgsolve 2.x. |

After patching 1–4, the model runs, and this is what it produces:

```
S0   solver terminated (lsoda: excess work, istate -1)
S1   eGFR 55 → 5 by day 90;  UACR at 2 yr = 4.0e25 mg/g;  TGF-β max 4.5e25
S2   solver terminated
S3   eGFR 55 → 5 by day 90;  UACR at 2 yr = 23,288 mg/g
S4   eGFR 55 → 5 by day 365; UACR at 2 yr = 19,679 mg/g
S5   eGFR 55 → 5 by day 90
S6   eGFR 55 → 5 by day 365
```

---

## 2. Six structural errors behind the divergence

**2.1 An unbounded positive feedback loop.** TGF-β drove ROS (`ROS_TGF = 0.10`
into a pool cleared at `kROS_out = 0.10`, so quasi-steady-state gain 1.0) and
ROS drove TGF-β (`TGF_ROS = 0.25`) against `kTGF_out = 0.06`. Net
d(TGF)/dt ≈ +0.19·TGF per day — exponential growth with a 3.6-day doubling
time. Nothing in the model bounded it.

**2.2 Blood glucose could not stay at its own baseline.**
`dBG/dt = kBG_in·BG_base − kBG_out·BG = 0.425 − 0.008·BG` has its fixed point at
**53.1 mmol/L** (956 mg/dL). The declared baseline was 8.5. The simulated
patient's glucose climbed away from baseline from the first step, feeding AGE
and ROS.

**2.3 Three states had basal steady states that contradicted their declared
baselines.**

| State | Declared baseline | Actual algebraic steady state |
|-------|-------------------|-------------------------------|
| AngII | 1.0 AU | `kAngII_in/kAngII_out` = 0.15/0.12 = **1.25** |
| TGF-β | 1.0 AU | `kTGF_in/kTGF_out` = 0.08/0.06 = **1.33** |
| ECM | 1.0 AU | `kECM_in·TGF·AngII/kECM_out` = 4·1.33·1.25 = **6.7** |

With ECM at 6.7 the eGFR term `kGFR_ECM·(ECM − 1)` alone removes
0.04 × 5.7 = 0.23 mL/min **per day** — 83 mL/min/year — before any disease
progression. There was no untreated resting state to progress *from*.

**2.4 Albuminuria could only rise.** The target was

```
UACR_ss = UACR_base * (1 + kUACR_Pod*Pod_damage/UACR_base
                         + kUACR_Pglo*Pglo_excess/UACR_base)
```

Both added terms are non-negative, so `UACR_ss ≥ UACR_base` always and
`Pglo_excess` was clamped at zero from below. No drug, at any dose, in any
combination, could reduce UACR below 300 mg/g. The file's own calibration notes
("ACEi reduces UACR ~30-35 %", "Finerenone reduces UACR ~31 %") were therefore
unreachable by construction — the model could not have been checked against
them.

**2.5 The SGLT2 inhibitor made kidney function worse.** The drug entered the
GFR equation as an **additional decline term**:

```
GFR_out = GFR_decline + E_sglt2 * SGLT2_GFR_dip * 0.05;
dxdt_GFR_cmpt = -(GFR_out * GFR_floor);
```

At full effect that is +0.128 mL/min/day = **−47 mL/min/year of extra loss** —
the opposite sign to CREDENCE, DAPA-CKD and EMPA-KIDNEY, which the file cites as
its calibration sources.

**2.6 The time axis mixed hours and days.** PK constants were documented in h⁻¹
and L·h⁻¹ (`ka_acei = 1.2 h-1`, `CL_acei = 5.5 L/h`), but the simulation ran
`end = 730` and divided by 365 to label the x-axis in years, so the integration
variable is days and every disease rate constant is day⁻¹. Consequences: the
enalapril half-life became 3.1 days, and because `ii = 12` was written for a
q12h regimen, **"enalapril 10 mg BID" was dosed once every twelve days**. The
Shiny PK tab labelled its x-axis "Time (h)" while integrating days.

---

## 3. The Shiny app could not start

* The embedded `$PARAM` block was space-separated (`ka_acei=1.2  Vd_acei=25`),
  so `mcode()` threw a parse error at source time, before `shinyApp()` was
  reached.
* The same `$CMT`/`$INIT` duplication and `$CAPTURE`-of-compartments as the
  model file.
* `do.call(ev_c, evl)` for every multi-drug scenario.
* `observe({ if (is.null(sim_data())) shinyjs::click("run_btn") })` with
  `shinyjs` neither loaded nor listed as a dependency.
* The Patient Profile tab collected baseline SBP, HbA1c and potassium, but
  `run_sim()` passed only `BG`, `GFR_cmpt` and `UACR_cmpt` through `init()` —
  those three inputs did nothing.
* It carried a **second copy of the whole ODE system**, already divergent from
  the model file (different `$TABLE` variable names, a different `$CAPTURE`
  list).

---

## 4. References — 20 of 45 PMIDs were wrong

Every PMID was re-fetched from PubMed E-utilities and compared with its citation.
Twenty resolved to unrelated papers, including:

| Cited as | PMID | What that PMID actually is |
|----------|------|----------------------------|
| Perkins 2003 *NEJM*, natural-history GFR decline | 12773580 | "Perirhinal cortex lesions impair context aversion learning" |
| Parving 2001 *NEJM* (IRMA-2) | 11565520 | "Medical treatment for neurocysticercosis" |
| Thomson & Vallon 2023 *Annu Rev Physiol* | 36270300 | "Migraine research comes of age in the 21st century" |
| Meng 2015, TGF-β in renal fibrosis | 26458759 | *Allium* subgenus *Cyathophora* phylogenetics |
| Wanner 2016 *NEJM* | 27468792 | A periodontitis antimicrobial trial |
| von Scholten 2019, liraglutide and renal function | 31286155 | "Beer? Over here! Examining attentional bias towards alcoholic stimuli" |
| Tuttle 2022 *Nat Rev Nephrol* | 35914952 | "Insights from analyses of low complexity regions" |
| Corrigan 2022, SGLT2i mechanistic model | 34633580 | Li-Fraumeni syndrome guidelines |
| Kolkhof & Bärfacker 2017 | 28389574 | **No PubMed record at all** |

Beyond those, the three NEJM 2001 ARB trials were cross-wired — IDNT, RENAAL and
IRMA-2 each carried one of the other two's PMID, and IDNT's true PMID
(11565517) appeared nowhere — Lan 2008 was off by one digit (18508562 for
18508563), Sell & Monnier 1989 was 2480931 for 2513322, and the three
"QSP / mathematical modelling" entries (Neves 2023 *CPT:PSP*, Corrigan 2022
*JPKPD*, Sharma 2022 *Front Pharmacol*) could not be found in PubMed under those
authors, journals or titles.

The CONFIDENCE trial was dated to 2023 and described as canagliflozin plus
finerenone. It is finerenone plus **empagliflozin** and reported in **2025**
(Agarwal et al., *NEJM* 393:851, PMID 40470996).

`dn_references.md` now holds 49 references and
`python3 scripts/validate_refs.py diabetic-nephropathy/dn_references.md`
reports **49/49 verified**.

---

## 5. What v1.1 is

29 ODE compartments: 12 PK (gut, central and effect site for four drugs),
3 metabolic (glucose, HbA1c, AGE), 1 RAAS, 3 injury signals (ROS,
inflammation, TGF-β), 2 structural (ECM, podocytes), 3 tubulointerstitial
(UACR, tubular integrity, fibrosis), 2 filtration (structural GFR,
haemodynamic offset), 2 systemic (SBP, K⁺), 1 bookkeeping.

Four design rules close the v1.0 failure modes:

1. **Turnover form.** Every state is `dX/dt = k·(X_target − X)` or an explicit
   accumulator, so the untreated patient starts at rest. `dn_drift_test()`
   verifies this and distinguishes algebraically fixed states (which must not
   move at all) from the states the AGE accumulator is *designed* to drive.
2. **Bounded feedback.** `dn_loop_gain()` reports the TGF-β → ROS → TGF-β open
   loop gain: 0.075 directly plus 0.044 via inflammation, total **0.119**
   (v1.0: a net exponential rate of +0.19 day⁻¹). `dn_bounded_test()` runs
   20 untreated years and checks that eGFR stays finite, monotone, inside
   [0, baseline] and that P_glo stays below 90 mmHg.
3. **Log-multiplicative albuminuria** around baseline, with a saturating
   nephrotic ceiling, so therapy can lower UACR and untreated disease cannot
   send it to 10²⁰ mg/g.
4. **eGFR = structural + haemodynamic.** Lowering P_glo moves the haemodynamic
   offset down over 2–4 weeks (the acute dip) and the structural slope up (the
   chronic benefit). One decomposition reproduces both the CREDENCE dip and the
   CREDENCE slope.

### Two bugs found in v1.1 itself, by its own diagnostics

* **Unsaturated hyperfiltration.** The first draft used a linear Brenner term,
  `kP_hyper·(GFR₀/GFR_str − 1)`. As structural GFR approached its floor this
  sent P_glo to 230 mmHg, and because the haemodynamic offset is proportional
  to P_glo, the *reported* eGFR rose to 195 mL/min at end stage.
  `dn_bounded_test()` caught it. The term now saturates, and the haemodynamic
  offset is scaled by surviving filtration capacity.
* **Additive drug haemodynamics.** In draft 2 the P_glo falls from RAAS
  blockade and SGLT2 inhibition simply added, giving the ACEi + SGLT2i arm a
  9.5 mL/min acute dip and leaving it with a *worse* three-year eGFR than
  SGLT2i alone — an artefact, not a finding. Drug-induced P_glo reduction now
  passes through a saturating function.

---

## 6. Calibration

`dn_validation()` checks fourteen endpoints against seven published trials.
All parameters were fitted by bounded Nelder-Mead over a physically constrained
parameter space (logistic transforms onto explicit [lo, hi] intervals); an
earlier unbounded fit was discarded because it returned fractions greater than
1 (`sg_tgf = 2.11` for a quantity multiplying `(1 − sg_tgf·E)`).

```
  id                                      endpoint   model       target pass
  A1              untreated eGFR slope (mL/min/yr)  -4.605         -4.4 TRUE
  A2              losartan UACR change at 6 mo (%) -31.450          -35 TRUE
  A3                  ACEi UACR change at 6 mo (%) -34.078   -30 to -35 TRUE
  A4         SGLT2i-on-RASi UACR vs RASi, 6 mo (%) -32.117          -31 TRUE
  A5  SGLT2i-on-RASi acute eGFR dip, wk 3 (mL/min)  -3.015         -3.2 TRUE
  A6 SGLT2i-on-RASi chronic slope diff (mL/min/yr)   1.607         +2.7 TRUE
  A7       finerenone UACR vs RASi alone, mo 4 (%) -30.752          -31 TRUE
  A8  finerenone total eGFR slope diff (mL/min/yr)   0.703         +0.7 TRUE
  A9              finerenone serum K+ rise (mEq/L)   0.231        +0.23 TRUE
 A10                empagliflozin HbA1c change (%)  -0.512 -0.5 to -0.6 TRUE
 A11               empagliflozin SBP change (mmHg)  -3.997           -4 TRUE
 A12                        ACEi SBP change (mmHg) -11.094    -9 to -12 TRUE
 A13        triple vs RASi alone, UACR at 6 mo (%) -52.865          -52 TRUE
 A14          losartan eGFR slope diff (mL/min/yr)   1.091         +0.7 TRUE

PASS 14 / 14
```

A deliberate change from v1.0: the SGLT2i and finerenone anchors are evaluated
as **add-on contrasts on a RAAS-blockade background** (S4 vs S1, S5 vs S1,
S7 vs S1), because CREDENCE, FIDELIO-DKD and CONFIDENCE all randomised on top of
RASi. v1.0 compared against the untreated arm, which inflates the apparent
effect of every add-on.

### Residual misses, recorded rather than tuned away

* **A6 is the weakest anchor: +1.61 vs CREDENCE's +2.74 mL/min/yr** — the model
  reproduces only about 60 % of the chronic eGFR-slope benefit of an SGLT2
  inhibitor added to RASi, even though it matches the UACR effect and the acute
  dip. Pushing it higher cost accuracy on A1 and A14 at every setting tried.
* **A14 over-predicts: +1.09 vs RENAAL's +0.7 mL/min/yr** — the model gives
  losartan a somewhat larger slope benefit than RENAAL measured.
* **Albuminuria does not reach the nephrotic range in untreated disease.** Over
  20 untreated years UACR rises only from 300 to about 420 mg/g while eGFR
  reaches the ESKD floor. The fit pushed the podocyte→UACR gain `bPod` to its
  lower bound, so albuminuria in v1.1 is driven almost entirely by
  intraglomerular pressure and TGF-β, with little irreversible component.
  Progressive macroalbuminuria is therefore *not* reproduced.
* The fit also pinned `sg_tgf` and `hyp_sglt2` at their upper bounds and
  `aP_Pglo`, `aP_ROS` at their lower bounds, which is a sign that the SGLT2i
  arm is working as hard as the structure allows and that the podocyte route is
  near-inert. Both are listed here so the next validation does not mistake them
  for free parameters.
* `kP_AT1 = 4.03 mmHg/AU` sits at its lower bound — the model needs AT1
  signalling to move P_glo less than first assumed in order to keep A14 near
  RENAAL.

---

## 7. Independent cross-check

`dn_python_reference.py` implements the same system in Python/SciPy from the
model documentation rather than by transcribing the C++. Across all 8 scenarios,
1095 days, and 9 outputs (eGFR, UACR, SBP, K⁺, HbA1c, TGF-β, fibrosis,
podocytes, ECM):

```
worst relative R-vs-Python difference: 2.648e-08
```

---

## 8. Shiny app

Rebuilt as 7 tabs. It now **sources `dn_mrgsolve_model.R`** (which skips its own
demo block when `DN_RUN=0`), so there is one model definition instead of two.
Every baseline field on the Patient Profile tab is passed through
`param_override`, including the SBP, HbA1c and potassium that were inert in
v1.0.

* `shiny::testServer`: **28 / 28 outputs render**, with no error, under a full
  input set including the anchor-check tab.
* Launched headless on 127.0.0.1 and driven tab by tab in Chromium
  (Playwright): all seven tabs render, **0 page errors and 0 console errors**.

One cosmetic fix found in the screenshots: S0 (`#E53935`) and S7 (`#F4511E`)
were nearly the same red in every legend; S7 is now `#C2185B`. One label fix:
the slope table's "acute_dip_d90" column is change from baseline at day 90,
which for a treated arm is the dip **plus** 90 days of progression — it is now
named `dGFR_d90`.

---

## 9. Mechanistic map

153 nodes across 9 subgraph clusters — above the repository's 100-node /
8-cluster standard. Direction and inhibition semantics were checked against the
ODE system and no contradiction was found, so the DOT source is unchanged. SVG
and 150 dpi PNG were re-rendered.

---

## 10. Files changed

| File | Change |
|------|--------|
| `dn_mrgsolve_model.R` | rebuilt: 19 → 29 compartments, 7 → 8 scenarios, 3 diagnostics, 14 anchors |
| `dn_shiny_app.R` | rebuilt: 6 → 7 tabs, sources the model instead of duplicating it |
| `dn_python_reference.py` | **new** — independent Python/SciPy implementation |
| `dn_references.md` | 45 → 49 references, 20 wrong PMIDs replaced, 49/49 verified |
| `dn_qsp_model.svg`, `.png` | re-rendered |
| `README.md` | rewritten for v1.1 |
| `dn_validation_report.md` | **new** — this file |
