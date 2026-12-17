# Disseminated Intravascular Coagulation (DIC) — Validation Report

| | |
|---|---|
| Model | `disseminated-intravascular-coagulation/` (abbr `dic`) |
| Validated | 2026-12-17 |
| Validator | Claude Code scheduled routine · `claude-opus-5-5` (Claude Opus 5.5) |
| Version before | v1.0 (49 ODE states, 16 scenarios) |
| Version after | **v1.1** (50 ODE states — one added ATRA effect compartment; no structural rewrite) |
| Verdict | **FAIL → PASS** (the file did not compile; after four code fixes 16/16 scenarios run, 34/38 calibration checks in band, 79/79 PubMed references verified, 31/31 Shiny outputs render in five input states, 10/10 tabs render in headless Chromium) |
| Environment | R 4.3.3, mrgsolve 2.0.1, shiny 1.8.0, ggplot2, DT, dplyr, tidyr, Graphviz 2.43.0, Chromium via Playwright |

---

## 1. Summary

This is the best-written model the validation routine has met so far, and it
still had never been run in this form. Four defects stood between the file and
a working simulation; none of them was in the biology.

* The `$ODE` block used a **two-line `#define` with a backslash continuation**.
  mrgsolve rewrites the model block line by line, so the continuation was lost
  and the macro body referred to undeclared symbols. The C++ build failed with
  eleven errors.
* A local `double FREETPA` in `$ODE` **collided with a `capture FREETPA`** in
  `$TABLE`; mrgsolve declares both in the same anonymous namespace.
* `run_dic()` called `param(mod, list())` for the two aetiologies that set no
  parameters (`healthy`, and any scenario whose preset is empty), and mrgsolve
  rejects an unnamed empty parameter list. The healthy reference arm — the one
  the file's own thesis rests on — could never be simulated.
* The segment-wise infusion driver called `mrgsolve::cmt()`, which does not
  exist in mrgsolve 2.x (`cmtn()` exists but takes a tag). **Seven of the
  sixteen scenarios** — every infusion arm, i.e. UFH, AT+UFH, argatroban, both
  drotrecogin arms, TXA, and the APC timing sweep — aborted. Separately,
  `ev_c()` concatenated event tables without sorting, so the one scenario that
  combines two dose series (`R_APL_ATRA_platelets`) failed with
  "the data set is not sorted by time".

Once those four were repaired, something unusual happened: **the numbers in the
file's CALIBRATION NOTES reproduced exactly** — septic DIC at 48 h (platelets
78, fibrinogen 245, INR 1.39, D-dimer 10.3, AT 60 %, protein C 33 %, ISTH 5,
SIC 5, SOFA 8.3), the 28-day mortality of twelve arms to one decimal place, and
the eight-point drotrecogin start-time sweep digit for digit. The author's
calibration was real work on a working model; what reached the repository was a
copy that had been edited afterwards and never re-run.

The exceptions were the three ATRA arms, and they were wrong for a reason worth
recording (§3).

---

## 2. What was wrong, in order

### 2.1 The model did not compile

```
590:24: error: 'APMUL' was not declared in this scope
590:62: error: 'X' was not declared in this scope; did you mean 'FX'?
make: *** [dic_qsp-mread-source.o] Error 1
```

from

```c
#define ZYM(X, TH, W, APMUL, EXTRA) \
  ( (0.693147/(TH)) * (APMUL) * LIVF - ... )
```

Fixed by writing the macro on one line. **A multi-line `#define` is not
portable into an mrgsolve `$ODE` block** — this is now the second mrgsolve
preprocessing trap recorded by this routine, after `$TABLE` `capture` names
colliding with `$ODE` locals, which this model also had.

### 2.2 `capture` / local name collision

`double FREETPA` in `$ODE` and `capture FREETPA` in `$TABLE` → *redefinition
of 'capture FREETPA'*. The `$ODE` local is now `FREETPAv`; the captured output
keeps its name, so nothing downstream changed.

### 2.3 The healthy arm could not be simulated

```r
m <- mod %>% param(modifyList(A$par, par))   # list() for aetiology "healthy"
Error: [param-update] all parameters must have names.
```

Now guarded with `if (length(pp))`.

### 2.4 Seven scenarios never ran

`mrgsolve::cmt()` does not exist (now `names(as.list(init(mod)))`), and
`ev_c()` did not sort by time (now sorted). After both fixes all sixteen
scenarios and the timing sweep complete.

### 2.5 The Shiny app: `mrgsolve::req()` masked `shiny::req()`

`dic_shiny_app.R` loads `shiny` and then `mrgsolve`, and mrgsolve exports its
own `req()` (requested outputs). The scenario-comparison tab's two outputs
therefore died with *no applicable method for 'req' applied to an object of
class "data.frame"* — the comparison tab, the one the README points at, was
blank for every user. Fixed with an explicit `shiny::req()`.

---

## 3. The ATRA arms: a pharmacology error, not a coding error

Three scenarios did not reproduce their documented values:

| Arm | File claimed | Re-run of v1.0 | After the fix |
|---|---|---|---|
| O · APL + ATRA | 7.5 % | **23.1 %** | 4.6 % |
| Q · APL + ATRA + fibrinogen + TXA | 21.8 % | 35.5 % | 18.9 % |
| R · APL + ATRA + platelets | 6.7 % | 22.2 % | 4.1 % |

In v1.0 the differentiation drive was

```c
ATRAE = EMAXATRA * (ATRAC/VATR) / (EC50ATRA + ATRAC/VATR);
```

i.e. driven by the **instantaneous plasma concentration** of a drug with a
1.4 h half-life dosed every 12 h. Simulated plasma ATRA peaks at 231 ng/mL and
falls to 1.5 ng/mL at trough, while `EC50ATRA` is 50 ng/mL, so the drug was
above its EC50 for roughly three hours in twelve and the time-averaged drive
was ~0.03 of maximal. Blasts fell from 30 to 25 ×10⁹/L in 28 days, fibrinogen
stayed at 91 mg/dL, platelets at 32 ×10⁹/L, and the patient still died at
23 %. That contradicts both the clinical record (ATRA clears the APL
coagulopathy within days) and this repository's own mechanistic map, which
already said "coagulopathy resolves in 2–5 d".

ATRA acts through nuclear retinoid-receptor signalling and transcriptional
reprogramming, which does not track the plasma peak. v1.1 adds one state:

```c
dxdt_ATRAE = KE0ATRA * (ATRAC/VATR - ATRAE);        // KE0ATRA 0.06 /h
ATRAEF     = EMAXATRA * ATRAE / (EC50ATRA + ATRAE); // drives differentiation
```

`KE0ATRA` 0.06 /h (effect-site half-life ~11.5 h) makes the effect site track
the average exposure rather than the peak; the simulated effect-site
concentration settles at 52–76 ng/mL and the drive at 0.52 of maximal.
`KDIFF` was raised from 0.020 to 0.050 /h so that at that drive the blast
burden halves every ~36 h. **No other parameter was changed**, and because
`RATE_ATRA` is zero in every non-APL arm, every septic and obstetric result in
the file is bit-for-bit unchanged.

Resulting APL trajectory on ATRA: blasts 30 → 8.9 (d3) → 1.5 (d7) → 0.06
(d14); fibrinogen 110 → 115 (d5) → 139 (d7) → 235 (d14); D-dimer 22 → 2.0 by
d7; platelets 35 → 50 (d7) → 80 (d14); bleeding index 0.79 → 0.20.

---

## 4. Calibration against the literature

38 checks; 34 in band. Sources are the numbered entries of
`dic_references.md`.

### 4.1 Septic DIC natural history — all in band

| Anchor | Literature | Simulated (arm C) |
|---|---|---|
| Platelet nadir in overt DIC | 50–100 ×10⁹/L | 70 (nadir), 78 at 48 h |
| Fibrinogen in septic DIC | normal or raised; <100 mg/dL in a minority | 245 at 48 h, never below 206 |
| ISTH overt-DIC score at 48 h | ≥5 defines overt | 5 |
| SIC score positive earlier than ISTH | SIC's rationale | SIC 4 at 24 h while ISTH is 2 |
| Antithrombin activity | 50–70 % | 60 % at 48 h |
| Protein C activity | 30–50 % | 33 % at 48 h |
| Surface thrombomodulin | ↓50–80 % | 32 % of normal |
| D-dimer | ≫5 mg/L FEU | 10.3 mg/L at 48 h |
| 28-d mortality, septic DIC vs DIC-free sepsis | ~40–50 % vs ~25–30 % | 43.3 % vs 28.4 % |
| Peak INR | 1.3–1.6 | 1.39 (48 h), 1.53 (96 h) |

### 4.2 The two clocks — the model's structural claim, confirmed numerically

| | healthy | septic DIC | APL |
|---|---|---|---|
| t-PA (ng/mL) | 5.0 | 20.2 | 20.9 |
| PAI-1 (ng/mL) | 20.0 | 563.8 | 53.4 |
| PAI-1 : t-PA (molar) | 6.0 : 1 | 42.1 : 1 | 3.9 : 1 |
| Free t-PA (nM) | 0.0336 | **0.0222** | **0.2882** |

Total t-PA rises four-fold in sepsis and free t-PA still falls to 0.66× of
healthy; the APL value is 13× the septic one. The four-term APC product
(TM × EPCR × PC) is 0.9998 in health and 0.059 at 48 h of septic DIC, so APC
generated per unit thrombin falls 17-fold.

### 4.3 Trials

| Trial | Reported | Simulated | Verdict |
|---|---|---|---|
| PROWESS (drotrecogin, early) | −6.1 points absolute | −5.9 (43.3 → 37.4) | in band |
| SCARLET (thrombomodulin alfa) | no benefit | +0.5 (43.3 → 43.8) | in band |
| KyberSept, no-heparin subgroup | −5.8 points | −7.3 (43.3 → 36.0) | in band |
| APL early death, supportive only | ~20–30 % | 32.8 % | just above band |
| APL early death on ATRA | ~5–10 % | 4.6 % | just below band |
| Antifibrinolytic + ATRA in APL | thrombotic harm | +14.3 points (4.6 → 18.9) | direction right, size untested |
| TXA in fibrinolytic shutdown | harm | +7.8 points (43.3 → 51.1) | direction right, size untested |
| **UFH in sepsis** | ≤ a few points, DIC subgroup only | **−15.0 points** | **MISS** |
| **AT concentrate + heparin** | benefit lost, bleeding up | **−20.3 points** | **MISS** |
| **PROWESS-SHOCK** | null | −5.9 at every start time 0–48 h | **MISS** |

The first two misses were already declared by the author in §15 of
`dic_references.md` and are kept. The third is recorded here for the first
time: the model has no mechanism that makes drotrecogin fail in the shock
population, and its own start-time sweep (37.8 / 37.4 / 36.9 / 36.1 / 35.8 /
35.9 / 37.3 / 39.1 % for starts at 0/6/12/24/30/48/72/96 h) refutes the
"given too late" explanation that the mechanistic map used to assert.

### 4.4 Drug exposure — in band except rTM

| Drug | Regimen | Target | Simulated |
|---|---|---|---|
| UFH | 18 U/kg/h | anti-Xa 0.3–0.7 IU/mL | 0.51 |
| Enoxaparin | 1 mg/kg q12h | peak 1.0–1.3, trough 0.3–0.5 | 1.24 / 0.60 (trough high; renal accumulation is modelled) |
| Drotrecogin alfa | 24 µg/kg/h | ~45–50 ng/mL | 45 |
| Argatroban | 2 µg/kg/min | 0.5–1.0 µg/mL | 0.53 |
| Tranexamic acid | 1 g + 125 mg/h | 50–100 µg/mL | 83 |
| ATRA | 45 mg/m²/d split q12h | Cmax 300–400 ng/mL | 231 (low) |
| **Thrombomodulin alfa** | 0.06 mg/kg/d | Cmax ~0.7–1.0 µg/mL | **2.11 (high)** |
| AT concentrate | KyberSept 6000 IU + 6000 IU/d | activity ~180–200 % | **285 % (high)** |
| Half-lives | UFH 1 h, enoxaparin 4.5 h, rTM 20 h, drotrecogin 11 min, TXA 1.2 h, ATRA 1.4 h, argatroban 31 min, D-dimer 8 h, TAFIa 10 min | — | all as specified |

The two high exposures are recorded, not refitted: the rTM arm is already
neutral, and the AT dose is the trial's own protocol, so the overshoot points
at the AT distribution volume rather than at the scenario.

### 4.5 Steady state and mass balance

Over 28 drug-free simulated days no state drifts by more than **1.1 %**
(worst: platelets 250 → 247.2; fibrinogen 300 → 297.8). The residual is the
deliberate constitutive tissue-factor tone `TFB`, which holds basal thrombin at
1.04 pM and a fibrin stock of 1.3 × 10⁻³ AU. Simulated 28-day mortality of the
healthy arm is 0.5 %, exactly the background hazard `HZ0` integrated over
672 h. The file's claim that this was verified in an independent Python
re-implementation is consistent with what the R model now does.

---

## 5. Shiny app

* `testServer`: **31/31 outputs render in each of five input states**
  (default sepsis; APL with ATRA + platelets + TXA; sepsis with all seven drugs
  on and all sixteen arms selected; healthy; obstetric with TXA) — 155/155.
  Before the `shiny::req()` fix it was 29/31 in every state.
* Headless Chromium at 1500 × 1100: **10/10 tabs render**, 24 plot panels and
  7 tables, no `shiny-output-error` anywhere. Tab 9 ("scenario comparison")
  was additionally driven through its *Run all arms* button, which simulates
  all sixteen arms; plot and both tables render.
* `summarise_dic()` now keeps one record per (scenario, time): dosing times
  carry a pre- and a post-dose row, and the comparison table was showing both.

---

## 6. Mechanistic map

204 labelled nodes in 17 subgraph clusters, left-to-right, inhibition drawn
with tee arrowheads. Three statements contradicted the equations they
annotate and were corrected before re-rendering:

1. `D_hepEff` and legend note 1 gave the heparin effect as
   `AT_frac × (1 + Emax·C/(EC50+C))` and claimed "at AT 40 % the ceiling is
   40 % of normal". The ODE is catalytic and saturating in AT
   (`AT + (AMP−1)·ATcat`), and the simulated ceiling at AT 40 % is 72 %, not
   40 % — which is the whole point of the model's first "product". Both now
   carry the real expression and the simulated ceilings (17.7 / 12.8 / 22.3 per
   hour at AT 100 / 40 / 220 %).
2. Legend note 3 asserted that a rate-acting drug given after the stock exists
   cannot work, "which is exactly the PROWESS → PROWESS-SHOCK difference". The
   model's own timing sweep refutes this, as the author recorded in the
   references but not on the map. The note now states the sweep.
3. The clock-2 note gave free t-PA as `max(0, [tPA] − [PAI-1])` and claimed
   free t-PA ≈ 0 in sepsis. The ODE uses saturable binding with a
   fibrin-protected fraction, and free t-PA falls to 0.66× of healthy rather
   than to zero. Corrected, with the simulated 48 h values.

A note listing all 50 ODE states by cluster was added. Re-rendered to SVG and
to PNG with `-Gdpi=150 -Gsize="80,40!"` (12000 × 5836 px, 6.8 MB — the
convention the committed PNG already followed).

---

## 7. References

`python3 scripts/validate_refs.py` fetched every linked PMID from PubMed and
compared titles. **21 of 80 PMIDs were wrong** — almost all off by one to five
digits from the correct record, which is the signature of a remembered rather
than a looked-up identifier. Examples: the glycocalyx review pointed at a stem
cell transplant paper for mycosis fungoides; the annexin-II/APL paper at a
trial of variceal band ligation; the heparin-resistance review at an essay
titled "The Patient as Knowledge".

* 17 were corrected automatically to the unique exact-title match
  (e.g. 10099140 → 10099141 for Menell, *N Engl J Med* 1999).
* 2 were resolved by hand after the automatic suggestion was itself wrong
  (#38 Falanga → 22119391; #74 Levi → 19285279).
* 2 cited papers **do not exist on PubMed under the given title** — "Chelle
  P, *Evaluation and calibration of a mechanistic evolutionary model of blood
  coagulation*, PLoS One 2018" and "Gulati A, *Application of a systems model
  of coagulation to the prediction of the effect of warfarin*, CPT:PSP 2014".
  Both were replaced with real, closely related QSP-coagulation papers
  (Gulati 2014, PMID 24402117; Hartmann 2016, PMID 27647667).
* 1 textbook chapter with no PMID (Bachmann, plasminogen-plasmin system) was
  replaced by a citable review carrying the same reference concentrations
  (Chapin & Hajjar, *Blood Rev* 2015, PMID 25294122).
* 1 entry is a software citation (mrgsolve) and now says so instead of
  carrying a journal-style reference with no identifier.

Final: **79/79 PubMed-linked references verified against E-utilities**, plus
one declared software citation.

---

## 8. Files changed

| File | Change |
|---|---|
| `dic_mrgsolve_model.R` | 4 code fixes; ATRA effect compartment (`ATRAE`, `KE0ATRA`), `KDIFF` 0.020 → 0.050; `summarise_dic()` de-duplication; calibration notes updated to the re-run values |
| `dic_shiny_app.R` | `shiny::req()` masking fix; "49 equations" → 50 |
| `dic_references.md` | 21 PMIDs corrected, 3 non-existent/unciteable entries replaced |
| `dic_qsp_model.dot` / `.svg` / `.png` | 3 statements corrected to match the ODEs, 50-state note added, re-rendered |
| `README.md` | state and scenario counts, the three ATRA rows, reference count |
| `dic_validation_report.md` | this file |

## 9. Open items for the next pass

1. UFH and AT+UFH remain far more effective in the model than in any trial.
   The author's two candidate mechanisms (heparin-induced bleeding into
   injured organs; real-world under-dosing) are still not in the equations.
2. Nothing in the model distinguishes PROWESS from PROWESS-SHOCK. A shock
   state with an anticoagulant-independent hazard — the `HZI` term is present
   but not severity-graded — is the obvious place to look.
3. APL supportive-care mortality (32.8 %) accrues mostly between day 14 and
   day 28, whereas APL early deaths are concentrated in the first week. The
   bleeding hazard is a function of a slowly accumulating burden state
   (`BLEEDC`) and has no catastrophic-event component.
4. Thrombomodulin alfa exposure is ~2× the reported Cmax, and antithrombin
   concentrate reaches 285 % activity where KyberSept reported ~200 %; both
   suggest the protein distribution volumes are too small.
5. Simulated resolution of the APL coagulopathy (fibrinogen 139 mg/dL at day
   7) is still slower than the 2–5 days usually reported.
